// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Шмирко Константин Александрович <kshmirko@dvo.ru>
#include "service.hpp"

#include <cmath>
#include <cstdint>
#include <filesystem>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "common.hpp"
#include "console.hpp"
#include "depol.hpp"
#include "kernels.hpp"
#include "mixture.hpp"
#include "plot.hpp"
#include "prepare.hpp"
#include "report.hpp"
#include "report_doc.hpp"
#include "spectra.hpp"

namespace csolve {

namespace {

constexpr double kMEps = 1e-6;

int mIndex(const std::vector<double>& mre, const std::vector<double>& mim,
           double re, double im) {
  for (std::size_t i = 0; i < mre.size(); ++i)
    if (std::abs(mre[i] - re) <= kMEps && std::abs(mim[i] - im) <= kMEps)
      return static_cast<int>(i);
  return -1;
}

struct XorShift {
  std::uint64_t state;
  explicit XorShift(int seed)
      : state(seed == 0 ? 88172645463325252ULL
                        : static_cast<std::uint64_t>(seed) * 6364136223846793005ULL +
                              1442695040888963407ULL) {}
  std::uint64_t next() {
    state ^= state >> 12;
    state ^= state << 25;
    state ^= state >> 27;
    return state * 2685821657736338717ULL;
  }
  double uniform() {
    return static_cast<double>(next() >> 11) * (1.0 / 9007199254740992.0);
  }
  double normal() {
    double u1 = uniform();
    const double u2 = uniform();
    if (u1 <= 0) u1 = 1e-300;
    return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * kPi * u2);
  }
};

std::vector<double> forwardMeasurements(const KTable& kt,
                                        const std::vector<double>& rGrid,
                                        int order, double span) {
  const auto [nodes, weights] = quadratureGrid(rGrid, order, span);
  std::vector<double> out(static_cast<std::size_t>(kt.nch), 0.0);
  for (int j = 0; j < kt.nch; ++j) {
    double s = 0.0;
    for (std::size_t k = 0; k < nodes.size(); ++k) {
      const double r = nodes[k];
      s += weights[k] * ktableKernel(kt, j, r) * qDvol(r) *
           demoTrueDistribution(r);
    }
    out[static_cast<std::size_t>(j)] = s;
  }
  return out;
}

std::string resolveOutPath(const std::string& dir, const std::string& path) {
  if (dir.empty() || path.empty() || std::filesystem::path(path).is_absolute())
    return path;
  return (std::filesystem::path(dir) / path).string();
}

void ensureParentDir(const std::string& path) {
  const auto parent = std::filesystem::path(path).parent_path();
  if (!parent.empty()) {
    std::error_code ec;
    std::filesystem::create_directories(parent, ec);
  }
}

ReportDoc singleReportDoc(const Args& a, const RunResult& r,
                          const std::vector<ReportFigure>& figures,
                          const std::string& consoleOut,
                          const std::string& warnings) {
  ReportDoc doc;
  doc.title = "csolve: результат восстановления";
  doc.meta = "Дата: " + reportTimestamp() +
             "; входные данные: " +
             (r.demo ? "демо-данные"
                     : (a.data.empty() ? "редактор измерений" : a.data));
  doc.options = appliedOptionLines(a);
  doc.text = consoleOut;
  doc.warnings = warnings;

  if (r.profile.sfracMix) {
    std::string nonType = r.nonType;
    if (nonType.empty()) splitMixType(a.type, nonType);
    ReportTable t;
    t.title = "Доля сфер (смесь sphere + " + nonType + ")";
    t.headers = {"величина", "значение"};
    t.rows = {
        {"доля сфер по концентрации (среднее)",
         reportNum(r.profile.sfracNum)},
        {"доля сфер по концентрации (диапазон)",
         reportNum(r.profile.sfracNumLow) + " … " +
             reportNum(r.profile.sfracNumHigh)},
        {"доля сфер по объёму (среднее)", reportNum(r.profile.sfracVol)},
        {"доля сфер по объёму (диапазон)",
         reportNum(r.profile.sfracVolLow) + " … " +
             reportNum(r.profile.sfracVolHigh)},
    };
    doc.tables.push_back(t);
  }
  if (!figures.empty()) doc.sections.push_back({"", figures});
  return doc;
}

}  // namespace

RunResult computeRun(const RunRequest& req, Console& c,
                     const CancelToken* cancel,
                     const ProgressFn& progress) {
  const Args& a = req.args;
  throwIfCancelled(cancel);
  RunResult r;
  r.demo = req.demo;
  MeasurementInput in = req.input;

  reportProgress(progress, Stage::Prepare, 0.0);
  double trueRe = 1.45, trueIm = -0.005;

  if (r.demo) {
    if (a.hasMReal) trueRe = a.mReal;
    if (a.hasMImag) trueIm = a.mImag;
    in.channels.clear();
    in.g1.clear();
    in.depWl.clear();
    in.depVal.clear();
    for (double wl : {355.0, 532.0, 1064.0}) {
      Channel ch;
      ch.kind = ChKind::Beta;
      ch.wlUm = wl * 1e-3;
      ch.refWlUm = kTableRefWlUm;
      in.channels.push_back(ch);
    }
    for (double wl : {355.0, 532.0}) {
      Channel ch;
      ch.kind = ChKind::Alpha;
      ch.wlUm = wl * 1e-3;
      ch.refWlUm = kTableRefWlUm;
      in.channels.push_back(ch);
    }
    c.printf("demo on synthetic data\n");
  } else {
    if (in.channels.empty())
      throw std::runtime_error("no channels in input data");
    if (in.hasMRe) trueRe = in.mRe;
    if (in.hasMIm) trueIm = in.mIm;
    c.printf("data: %s; channels: %d\n",
             a.data.empty() ? "<editor>" : a.data.c_str(),
             static_cast<int>(in.channels.size()));
  }
  for (const Channel& ch : in.channels)
    c.printf("  channel: %s\n", ch.name().c_str());
  c.printf("input units: beta [1/(m sr)], alpha [1/m]\n");
  c.printf("kernel order: %d (%s; result converted to dV/dln r)\n",
           normalizeKernelOrder(a.kernelOrder),
           kernelOrderLabel(a.kernelOrder).c_str());
  if (a.method == Method::Monotone)
    c.printf("method: monotone functions (V(r) from non-negative bin "
             "increments)\n");
  else
    c.printf("method: B-splines (degree %d)\n", a.degree);
  c.printf("smoothing of the mean: %s (rel-lam=%g)\n",
           a.noSmooth ? "disabled" : "enabled", a.smoothLam);

  if (a.depolRatioCons && in.depWl.empty() && a.depolRatioExplicit)
    throw std::runtime_error(
        "option --depol-ratio-cons requires measured depolarization: add a "
        "\"depolarization\" group to the input JSON (or a dep<nm> column in "
        "batch mode)");

  const double tPrepare = nowSec();
  RunSetup st = prepareRun(a, c, in.channels, r.demo, trueRe, trueIm,
                           in.depWl);
  r.tPrepare = nowSec() - tPrepare;
  throwIfCancelled(cancel);
  reportProgress(progress, Stage::Prepare, 0.15);

  if (r.demo) {
    if (st.mix) {
      const KTable* kt = st.mix->demoKernel(st.trueRe, st.trueIm, st.trueSfrac);
      if (kt == nullptr)
        throw std::runtime_error("demo: no combined kernel for the true m");
      in.g1 = forwardMeasurements(*kt, {a.r0Min, st.r1MaxEff}, 24, 0.05);
    } else {
      const int idx = mIndex(st.mRe, st.mIm, st.trueRe, st.trueIm);
      if (idx < 0) throw std::runtime_error("demo: m index not found");
      in.g1 = forwardMeasurements(st.kts[static_cast<std::size_t>(idx)],
                                  {a.r0Min, st.r1MaxEff}, 24, 0.05);
    }
    if (a.noise > 0) {
      XorShift rng(a.seed);
      for (double& g : in.g1) g *= 1.0 + a.noise * rng.normal();
    }
    std::string line = "measured coefficients g1: [";
    for (std::size_t j = 0; j < in.g1.size(); ++j) {
      if (j) line += ' ';
      line += formatG6(in.g1[j]);
    }
    line += "]\n";
    c.print(line);
  }

  const std::vector<double> r0Grid = geomspace(a.r0Min, a.r0Max, a.nr0);
  const std::vector<double> r1Grid = geomspace(a.r1Min, st.r1MaxEff, a.nr1);

  DesignSpec spec;
  spec.monotone = (a.method == Method::Monotone);
  spec.degrees = {a.degree};
  spec.nBasis = a.nBasis;
  spec.bins = a.vBins;
  spec.zeroBoundary = !a.noZeroBoundary;
  spec.quadOrder = a.quadOrder;
  spec.maxLogSpan = a.logSpan;
  spec.regOrder = a.regOrder;
  spec.kernelOrder = a.kernelOrder;
  spec.sfrac = st.sfrac;

  c.printf("scan (m, r0, r1, degree)...\n");
  const double tDesign = nowSec();
  Design design = designBuild(
      static_cast<int>(in.channels.size()), st.kts, st.mRe, st.mIm, r0Grid,
      r1Grid, a.minRatio, spec, cancel, [&](double f) {
        reportProgress(progress, Stage::Design, 0.15 + 0.45 * f);
      });
  r.tDesign = nowSec() - tDesign;
  c.phase("design", tDesign);
  throwIfCancelled(cancel);
  reportCondition(design, c);

  // Depolarization constraint setup.
  std::optional<DepolProj> depProj;
  std::vector<double> depTargets;
  std::optional<DepolCons> dc;
  if (a.depolRatioCons && !in.depWl.empty()) {
    if (!depolSetAvailable(&st.ds)) {
      c.warnf(
          "[warning] --depol-ratio-cons: tables have no valid S11/S22 "
          "columns; constraint is not applied\n");
    } else {
      std::vector<int> iw, col;
      depolColumnMatch(st.ds, in.depWl, "input data", c, iw, col);
      if (iw.empty()) {
        c.warnf(
            "[warning] --depol-ratio-cons: no measured depolarization "
            "matching S11/S22 wavelengths; constraint is not applied\n");
      } else if (!(a.depolRatioW > 0)) {
        c.printf("depolarization ratio constraint delta_l: disabled "
                 "(--depol-ratio-w 0)\n");
      } else {
        depProj = depolProjBuild(st.ds, design, iw);
        if (depProj) {
          depTargets.resize(col.size());
          for (std::size_t k = 0; k < col.size(); ++k)
            depTargets[k] = in.depVal[static_cast<std::size_t>(col[k])];
          c.printf("depolarization ratio constraint delta_l: enabled (weight "
                   "%g, mode %s)\n",
                   a.depolRatioW,
                   a.depolRatioMode == DepolMode::Func ? "func" : "rank");
          if (a.depolRatioMode == DepolMode::Func) {
            DepolCons cons;
            cons.proj = &*depProj;
            cons.w = a.depolRatioW;
            cons.targets = depTargets;
            dc = cons;
          }
        }
      }
    }
  }

  const double tScan = nowSec();
  Solutions sols = scanVariants(
      design, in.g1, a.gammaSelect, a.gammaRel, a.gammaMin, a.gammaMax,
      a.ngamma, a.nonneg, !a.absolute, c, dc ? &*dc : nullptr, cancel,
      [&](double f) { reportProgress(progress, Stage::Scan, 0.60 + 0.35 * f); });
  r.tScan = nowSec() - tScan;
  c.phase("scan", tScan);
  throwIfCancelled(cancel);
  if (sols.n == 0)
    throw std::runtime_error(
        "no valid window [r0, r1] - check the bounds and min-ratio");
  reportEnsembleSize(a, sols.n, c);
  if (depProj && a.depolRatioMode == DepolMode::Rank)
    rankByDepol(sols, *depProj, depTargets, a.depolRatioW);

  reportProgress(progress, Stage::Output, 0.95);
  const double tOut = nowSec();
  Profile prof =
      profileFinalize(a, in.channels, st.kts, sols, design.geom, a.r0Min,
                      st.r1MaxEff, in.g1, &st.ds, st.src.get(), st.mix.get(),
                      &in.depWl, &in.depVal, &c);
  r.tOutput = nowSec() - tOut;
  c.phase("output", tOut);

  reportSummary(a, sols, in.g1, in.channels, prof, c);
  reportMoments(prof.moments, c);
  reportDepolarization(prof, c);
  reportModes(prof.modes, a.rSplit, a.modes, c);

  if (isMixedType(a.type)) splitMixType(a.type, r.nonType);

  r.r1MaxEff = st.r1MaxEff;
  r.channels = in.channels;
  r.g1 = std::move(in.g1);
  r.depWl = in.depWl;
  r.depVal = in.depVal;
  if (r.demo) {
    r.nTrue.resize(static_cast<std::size_t>(prof.nr));
    for (int i = 0; i < prof.nr; ++i)
      r.nTrue[static_cast<std::size_t>(i)] =
          demoTrueDistribution(prof.rGrid[static_cast<std::size_t>(i)]);
  }
  r.profile = std::move(prof);
  r.sols = std::move(sols);
  r.design = std::move(design);
  reportProgress(progress, Stage::Done, 1.0);
  return r;
}

void exportJson(const RunResult& r, const Args& a, Console& c) {
  if (a.json.empty()) return;
  const std::string path = resolveOutPath(a.outDir, a.json);
  ensureParentDir(path);
  writeJsonResult(path, r.sols, r.profile, r.channels, r.g1, r.nonType,
                  a.sphereFracSet);
  c.printf("results saved: %s\n", path.c_str());
}

std::vector<ReportFigure> exportPlots(const RunResult& r, const Args& a,
                                      Console& c) {
  std::vector<ReportFigure> figures;
  if (a.noPlot) return figures;

  const std::string ext = plotFormatExt(a.plotFormat);
  std::string plotPath = a.out;
  if (plotPath.empty()) plotPath = "result." + ext;
  plotPath = resolveOutPath(a.outDir, plotPath);
  ensureParentDir(plotPath);
  PlotOptions po;
  po.format = a.plotFormat;
  po.dpi = a.plotDpi;
  po.fontSize = a.plotFontSize;
  po.bestLimit = a.plotBestLimit;
  po.keepFiles = a.keepPlotTmp;
  po.backend =
      (a.plotting == "internal") ? PlotBackend::Internal : PlotBackend::Gnuplot;
  po.con = &c;

  if (plotResults(po, plotPath, r.profile.rGrid, r.nTrue, r.profile.nAvg,
                  r.profile.nAvgRaw, r.profile.nLow, r.profile.nHigh,
                  r.profile.vCum, r.profile.nBest, r.profile.nBestCount,
                  r.channels, r.g1, r.profile.gFit, r.profile.mRe,
                  r.profile.mIm) &&
      !a.report.empty()) {
    figures.push_back(
        {plotPath,
         "Результат восстановления: dV/dln r, V(r) и сравнение "
         "коэффициентов"});
  }
  if (r.profile.spectra) {
    for (const auto& panel : spectrumPanels(*r.profile.spectra)) {
      const std::string sp = spectrumPlotPath(plotPath, panel.suffix, ext);
      if (plotSpectrumPanel(po, sp, r.profile.spectra->wlNm, panel,
                            std::numeric_limits<double>::quiet_NaN()) &&
          !a.report.empty()) {
        figures.push_back({sp, panel.title});
      }
    }
  }
  return figures;
}

void exportReport(const RunResult& r, const Args& a, Console& c,
                  const std::vector<ReportFigure>& figures,
                  const std::string& consoleOut,
                  const std::string& warnings) {
  if (a.report.empty()) return;
  const ReportDoc doc =
      singleReportDoc(a, r, figures, consoleOut, warnings);
  writeReportDoc(a.outDir, a.report, doc, c);
}

}  // namespace csolve
