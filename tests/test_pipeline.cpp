// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Шмирко Константин Александрович <kshmirko@dvo.ru>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "args.hpp"
#include "batch.hpp"
#include "common.hpp"
#include "design.hpp"
#include "embedded.hpp"
#include "inverse.hpp"
#include "json.hpp"
#include "kernels.hpp"
#include "mixture.hpp"
#include "monotone.hpp"
#include "plot.hpp"
#include "profile.hpp"
#include "run.hpp"
#include "spectra.hpp"
#include "tables.hpp"
#include "test_util.hpp"

using namespace csolve;
namespace fs = std::filesystem;

namespace {

fs::path makeTempDir() {
  static int counter = 0;
  const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
  const fs::path p = fs::temp_directory_path() /
                     ("csolve_test_" + std::to_string(stamp) + "_" +
                      std::to_string(counter++));
  fs::create_directories(p);
  return p;
}

// Synthetic mkbase table with Cext = x, Cback = x/2, S11 = x, S22 = 1.
fs::path writeSyntheticTables(const fs::path& root) {
  const fs::path dir = root / mTableDirname(1.45, -0.005);
  fs::create_directories(dir);
  std::ofstream out(dir / "data.txt");
  out << "# x Cext Cback S11 S22\n";
  const int n = 1000;
  for (int i = 0; i < n; ++i) {
    const double x = 0.1 * std::pow(1000.0, static_cast<double>(i) / (n - 1));
    out << x << ' ' << x << ' ' << std::sqrt(x) << ' ' << x << " 1\n";
  }
  return root;
}

fs::path writeInputJson(const fs::path& root) {
  const fs::path p = root / "input.json";
  std::ofstream out(p);
  out << R"({
  "m": {"real": 1.45, "imag": -0.005},
  "backscatter": {"wavelengths_nm": [532], "coefficients": [1.0e-4]},
  "extinction": {"wavelengths_nm": [532], "coefficients": [3.0e-4]}
})";
  return p;
}

struct CoreResult {
  Solutions sols;
  Profile prof;
};

CoreResult runCore(const Args& a, const std::string& tables,
                   const std::string& jsonPath) {
  const MeasurementInput mi = loadJsonInput(jsonPath);
  TableSource src(tables, tables, false);
  const auto avail = src.collectAvailable();
  CHECK(!avail.empty());
  std::vector<double> mre, mim;
  for (const auto& v : avail) {
    mre.push_back(v.first);
    mim.push_back(v.second);
  }

  const double cbackScale = a.tableCback4pi ? 1.0 / (4.0 * kPi) : 1.0;
  double capmin = std::numeric_limits<double>::infinity();
  for (std::size_t i = 0; i < mre.size(); ++i) {
    const Channels chs = loadTableChannels(src, mre[i], mim[i], mi.channels,
                                           a.tableExtrapolate, a.tableRefWl,
                                           cbackScale);
    capmin = std::min(capmin, chs.cap);
  }
  const double r1MaxEff = std::min(a.r1Max, capmin);
  CHECK(r1MaxEff >= a.r1Min);

  std::vector<KTable> kts;
  for (std::size_t i = 0; i < mre.size(); ++i) {
    const Channels chs = loadTableChannels(src, mre[i], mim[i], mi.channels,
                                           a.tableExtrapolate, a.tableRefWl,
                                           cbackScale);
    kts.push_back(ktableBuild(chs, a.r0Min, r1MaxEff, a.dxMax));
  }

  const std::vector<double> r0Grid = geomspace(a.r0Min, a.r0Max, a.nr0);
  const std::vector<double> r1Grid = geomspace(a.r1Min, r1MaxEff, a.nr1);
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

  const Design design = designBuild(static_cast<int>(mi.channels.size()), kts,
                                    mre, mim, r0Grid, r1Grid, a.minRatio, spec);
  std::ostringstream sinkOut, sinkErr;
  Console con(sinkOut, sinkErr, false);
  std::vector<double> depWls;
  for (const Channel& c : mi.channels) depWls.push_back(c.wlUm);
  depWls.insert(depWls.end(), mi.depWl.begin(), mi.depWl.end());
  const DepolSet ds = depolSetBuild(src, mre, mim, depWls, a.tableRefWl,
                                    a.r0Min, r1MaxEff, a.dxMax,
                                    a.tableExtrapolate, con);
  CoreResult result;
  result.sols = scanVariants(design, mi.g1, a.gammaSelect, a.gammaRel,
                             a.gammaMin, a.gammaMax, a.ngamma, a.nonneg,
                             !a.absolute, con);
  result.prof = profileFinalize(a, mi.channels, kts, result.sols, design.geom,
                                a.r0Min, r1MaxEff, mi.g1, &ds, &src, nullptr,
                                &mi.depWl, &mi.depVal, &con);
  return result;
}

}  // namespace

TEST(JsonInput) {
  const fs::path dir = makeTempDir();
  const fs::path json = writeInputJson(dir);
  const MeasurementInput mi = loadJsonInput(json.string());
  CHECK(mi.channels.size() == 2);
  CHECK(mi.hasMRe && mi.hasMIm);
  CHECK_CLOSE("json m real", mi.mRe, 1.45, 1e-15);
  CHECK_CLOSE("json m imag", mi.mIm, -0.005, 1e-15);
  CHECK(mi.channels[0].kind == ChKind::Beta);
  CHECK(mi.channels[1].kind == ChKind::Alpha);
  CHECK_CLOSE("json beta wl", mi.channels[0].wlUm, 0.532, 1e-15);
  CHECK_CLOSE("json beta g", mi.g1[0], 1e-4, 1e-18);
  CHECK_CLOSE("json alpha g", mi.g1[1], 3e-4, 1e-18);
  CHECK(mi.depWl.empty() && mi.depVal.empty());
}

TEST(EndToEndMonotone) {
  const fs::path dir = makeTempDir();
  writeSyntheticTables(dir);
  const fs::path json = writeInputJson(dir);

  const Args a = parseArgs({"--tables", dir.string(), "--data", json.string(),
                            "--v-bins", "6", "--r0-min", "0.05", "--r0-max",
                            "0.05", "--nr0", "1", "--r1-min", "3",
                            "--r1-max", "3", "--nr1", "1", "--nr-out",
                            "200", "--gamma-rel", "0", "--no-smooth"});
  const CoreResult r = runCore(a, dir.string(), json.string());

  CHECK(r.sols.n > 0);
  CHECK(r.sols.monotone);
  CHECK_CLOSE("best solution err", r.sols.sol[0].err, 0.0, 1e-6);

  for (const Solution& s : r.sols.sol)
    for (double c : s.C) CHECK(c >= 0.0);

  const int nch = static_cast<int>(r.prof.gFit.size());
  CHECK(nch == 2);
  const std::vector<double> g1 = {1e-4, 3e-4};
  for (int j = 0; j < nch; ++j)
    CHECK_CLOSE("gFit relative",
                std::abs(r.prof.gFit[static_cast<std::size_t>(j)] -
                         g1[static_cast<std::size_t>(j)]) /
                    g1[static_cast<std::size_t>(j)],
                0.0, 0.02);

  int finite = 0;
  for (double v : r.prof.nAvg)
    if (isFinite(v)) {
      ++finite;
      CHECK(v >= 0.0);
    }
  CHECK(finite > 3);

  const auto [step, viol] = monotoneCheck(r.prof.vCum);
  (void)step;
  CHECK(viol == 0);
  CHECK(volumeTotal(r.prof.vCum) > 0);

  CHECK(isFinite(r.prof.moments.NCm3));
  CHECK(r.prof.moments.NCm3 > 0);
  CHECK(r.prof.moments.VolConcUm3PerCm3 > 0);
  CHECK(r.prof.moments.CovFrac > 0.9);

  // Depolarization and spectra are computed when tables have S11/S22.
  CHECK(!r.prof.deltaLwl.empty());
  CHECK(!r.prof.deltaL.empty());
  CHECK(isFinite(r.prof.deltaL[0]));
  CHECK(r.prof.spectra.has_value());
  CHECK(!spectrumPanels(*r.prof.spectra).empty());

  const fs::path out = dir / "result.json";
  writeJsonResult(out.string(), r.sols, r.prof, {}, g1);
  std::ifstream in(out);
  CHECK(in.good());
  std::ostringstream ss;
  ss << in.rdbuf();
  const std::string text = ss.str();
  CHECK(text.find("\"n_avg\"") != std::string::npos);
  CHECK(text.find("\"v_cum_um3_per_cm3\"") != std::string::npos);
  CHECK(text.find("\"best_solutions\"") != std::string::npos);
  CHECK(text.find("\"model\"") != std::string::npos);
  CHECK(text.find("\"spectra\"") != std::string::npos);
  CHECK(text.find("\"depolarization\"") != std::string::npos);
}

TEST(CliJsonIntegration) {
  const fs::path dir = makeTempDir();
  writeSyntheticTables(dir);
  const fs::path json = writeInputJson(dir);
  const fs::path out = dir / "cli.json";

  const int rc = runMain({"--tables", dir.string(), "--data", json.string(),
                          "--json", out.string(), "--v-bins", "6", "--nr0",
                          "3", "--nr1", "3", "--gamma-rel", "0",
                          "--no-plot"});
  CHECK(rc == 0);

  std::ifstream in(out);
  CHECK(in.good());
  std::ostringstream ss;
  ss << in.rdbuf();
  const std::string text = ss.str();
  CHECK(text.find("\"channels\"") != std::string::npos);
  CHECK(text.find("\"r_um\"") != std::string::npos);
  CHECK(text.find("\"moments\"") != std::string::npos);
}

TEST(CliReportNoPlot) {
  const fs::path dir = makeTempDir();
  writeSyntheticTables(dir);
  const fs::path json = writeInputJson(dir);
  const fs::path report = dir / "report.docx";

  const int rc = runMain({"--tables", dir.string(), "--data", json.string(),
                          "--report", report.string(), "--v-bins", "6",
                          "--r0-min", "0.05", "--r0-max", "0.05", "--nr0",
                          "1", "--r1-min", "3", "--r1-max", "3", "--nr1",
                          "1", "--gamma-rel", "0", "--no-plot"});
  CHECK(rc == 0);

  std::ifstream in(report, std::ios::binary);
  CHECK(in.good());
  std::ostringstream ss;
  ss << in.rdbuf();
  const std::string data = ss.str();
  CHECK(data.compare(0, 4, "PK\x03\x04") == 0);
  CHECK(data.find("Solution ensemble") != std::string::npos);
  CHECK(data.find("word/document.xml") != std::string::npos);
}

TEST(SplineEndToEnd) {
  const fs::path dir = makeTempDir();
  writeSyntheticTables(dir);
  const fs::path json = writeInputJson(dir);

  const Args a = parseArgs({"--tables", dir.string(), "--data", json.string(),
                            "--method", "spline", "--degree", "1", "--n-basis",
                            "6", "--nr0", "3", "--nr1", "3", "--gamma-rel",
                            "1e-6", "--best", "1000"});
  const CoreResult r = runCore(a, dir.string(), json.string());
  CHECK(r.sols.n > 0);
  CHECK(!r.sols.monotone);
  int finite = 0;
  for (double v : r.prof.nAvg)
    if (isFinite(v)) ++finite;
  CHECK(finite > 3);
  CHECK(r.prof.moments.CovFrac > 0.9);
}

TEST(BatchEndToEnd) {
  const fs::path dir = makeTempDir();
  writeSyntheticTables(dir);
  const fs::path batchPath = dir / "batch.txt";
  {
    std::ofstream out(batchPath);
    out << "Altitude b532 a532 dep532\n"
           "500 1.0e-4 3.0e-4 18\n"
           "700 1.1e-4 3.1e-4 nan\n";
  }
  const fs::path outDir = dir / "out";
  const Args a = parseArgs({"--tables", dir.string(), "--batch",
                            batchPath.string(), "--batch-out-dir",
                            outDir.string(), "--no-plot", "--v-bins", "6",
                            "--r0-min", "0.05", "--r0-max", "0.05", "--nr0",
                            "1", "--r1-min", "3", "--r1-max", "3", "--nr1",
                            "1", "--gamma-rel", "0", "--lidar-ratio-cons",
                            "--batch-thin", "100"});
  std::ostringstream so, se;
  Console con(so, se, false);
  runBatch(a, con);

  CHECK(fs::exists(outDir / "moments.txt"));
  CHECK(fs::exists(outDir / "errors.txt"));
  CHECK(fs::exists(outDir / "delpol.txt"));
  CHECK(fs::exists(outDir / "lidar_ratios.txt"));
  CHECK(fs::exists(outDir / "dist_550.txt"));
  CHECK(fs::exists(outDir / "dist_650.txt"));
  CHECK(fs::exists(outDir / "spectrum_550.txt"));

  auto rows = [&](const fs::path& p) {
    std::ifstream in(p);
    std::string line;
    int n = 0;
    while (std::getline(in, line))
      if (!line.empty() && line[0] != '#') ++n;
    return n;
  };
  CHECK(rows(outDir / "moments.txt") == 2);
  CHECK(rows(outDir / "errors.txt") == 2);
  CHECK(rows(outDir / "lidar_ratios.txt") == 2);

  std::ifstream din(outDir / "delpol.txt");
  std::string line;
  while (std::getline(din, line))
    if (!line.empty() && line[0] != '#') {
      std::istringstream ss(line);
      std::string tok;
      int cols = 0;
      while (ss >> tok) ++cols;
      CHECK(cols == 3);  // H + delta_calc_532 + delta_meas_532
      break;
    }
  CHECK(!fs::exists(outDir / "sphere_fraction.txt"));
}

TEST(StyledProfilesSvgIsSingleDocument) {
  if (!gnuplotAvailable()) {
    std::printf("SKIP StyledProfilesSvgIsSingleDocument: gnuplot not found\n");
    return;
  }
  const fs::path dir = makeTempDir();
  const fs::path out = dir / "styled.svg";
  PlotOptions po;
  po.format = "svg";
  const std::vector<double> alt = {100.0, 200.0, 300.0, 400.0};
  const std::vector<std::vector<double>> vals = {
      {1.0, 2.0, 3.0, 4.0},
      {4.0, 3.0, 2.0, 1.0},
      {1.0, 1.5, 2.0, 2.5},
  };
  const std::vector<std::string> names = {"a", "b", "c"};
  const std::vector<bool> dashed = {false, true, false};
  CHECK(plotProfilesStyled(po, out.string(), "T", "X", 3, alt, vals, names,
                           dashed, false));

  std::ifstream in(out, std::ios::binary);
  std::ostringstream ss;
  ss << in.rdbuf();
  const std::string svg = ss.str();
  auto count = [&](const std::string& needle) {
    std::size_t n = 0;
    for (std::size_t pos = 0;
         (pos = svg.find(needle, pos)) != std::string::npos;
         pos += needle.size())
      ++n;
    return n;
  };
  // `replot` used to append a whole new SVG document per series; browsers
  // then reject the file with "XML declaration allowed only at the start".
  CHECK(count("<?xml") == 1);
  CHECK(count("<svg") == 1);
  CHECK(count("</svg>") == 1);
}

TEST(MixtureKernels) {
  if (embedded::tables().empty()) {
    std::printf("SKIP MixtureKernels: no embedded data\n");
    return;
  }
  Args a;
  a.type = "sphere+agglomerate";
  a.sphereFracSet = true;
  a.sphereFrac = 0.5;
  a.r0Min = 0.05;
  a.r1Min = 0.45;
  a.r1Max = 1.0;
  std::vector<Channel> ch(1);
  ch[0].kind = ChKind::Beta;
  ch[0].wlUm = 0.532;
  ch[0].refWlUm = kTableRefWlUm;
  ch[0].cbackScale = 1.0;
  std::ostringstream so, se;
  Console con(so, se, false);
  const auto md = buildMixtureKernels(a, con, ch);
  CHECK(md != nullptr);
  CHECK(md->nM() > 0);
  for (double s : md->sfrac) CHECK_CLOSE("mixture sfrac", s, 0.5, 1e-12);
  CHECK(ktableKernel(md->kts[0], 0, 0.5) > 0);
  CHECK(ktableKernel(md->ktsSph[0], 0, 0.5) > 0);
}

TEST(EndToEndEmbedded) {
  if (embedded::tables().empty()) {
    std::printf("SKIP EndToEndEmbedded: no embedded data\n");
    return;
  }
  const fs::path dir = makeTempDir();
  const fs::path json = writeInputJson(dir);
  const fs::path out = dir / "embedded.json";

  const int rc = runMain({"--type", "agglomerate", "--data", json.string(),
                          "--json", out.string(), "--v-bins", "6",
                          "--r0-min", "0.05", "--r0-max", "0.05", "--nr0",
                          "1", "--r1-min", "2", "--r1-max", "2", "--nr1",
                          "1", "--nr-out", "200", "--gamma-rel", "0",
                          "--no-smooth", "--no-plot"});
  CHECK(rc == 0);
  CHECK(fs::exists(out));
}
