// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Шмирко Константин Александрович <kshmirko@dvo.ru>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include "args.hpp"
#include "basis.hpp"
#include "common.hpp"
#include "depol.hpp"
#include "design.hpp"
#include "embedded.hpp"
#include "inverse.hpp"
#include "kernels.hpp"
#include "linalg.hpp"
#include "mixture.hpp"
#include "monotone.hpp"
#include "plot.hpp"
#include "smoothing.hpp"
#include "spectra.hpp"
#include "spline.hpp"
#include "stats.hpp"
#include "tables.hpp"
#include "test_util.hpp"

using namespace csolve;

TEST(SplineNotAKnot) {
  Spline s({0.1, 0.5, 1.0, 2.0, 3.0}, {1.0, 2.0, 4.0, 16.0, 9.0});
  const std::vector<double> pts = {0.2, 0.7, 1.5, 2.5, 3.5};
  const std::vector<double> want = {1.3600000000000003, 2.46, 9.8125, 17.4375,
                                    -14.4375};
  for (std::size_t i = 0; i < pts.size(); ++i)
    CHECK_CLOSE("spline not-a-knot", s.eval(pts[i]), want[i], 1e-12);

  Spline s3({0.1, 0.5, 1.0}, {1.0, 2.0, 4.0});
  const std::vector<double> p3 = {0.2, 0.7, 1.5};
  const std::vector<double> w3 = {1.2, 2.6999999999999997, 6.833333333333333};
  for (std::size_t i = 0; i < p3.size(); ++i)
    CHECK_CLOSE("spline n=3", s3.eval(p3[i]), w3[i], 1e-12);
}

TEST(GaussLegendre) {
  const int order = 24;
  const auto [x, w] = glNodesWeights(order);
  double s8 = 0.0, s2 = 0.0;
  for (int i = 0; i < order; ++i) {
    s8 += w[static_cast<std::size_t>(i)] * std::pow(x[static_cast<std::size_t>(i)], 8);
    s2 += w[static_cast<std::size_t>(i)] * x[static_cast<std::size_t>(i)] *
          x[static_cast<std::size_t>(i)];
  }
  CHECK_CLOSE("GL int x^8", s8, 2.0 / 9.0, 1e-14);
  CHECK_CLOSE("GL int x^2", s2, 2.0 / 3.0, 1e-14);
  for (int i = 1; i < order; ++i)
    CHECK(x[static_cast<std::size_t>(i)] > x[static_cast<std::size_t>(i - 1)]);
}

TEST(Quadrature) {
  const auto [nodes, weights] = quadratureGrid({1.0, 2.0}, 24, 0.1);
  double s = 0.0;
  for (std::size_t i = 0; i < nodes.size(); ++i) s += weights[i] / nodes[i];
  CHECK_CLOSE("quadrature int_1^2 dx/x", s, std::log(2.0), 1e-12);
}

TEST(BSplinePartition) {
  const Geom g = geomBuild(0.1, 10.0, 3, 6, false, 24, 0.1);
  for (int k = 0; k < 25; ++k) {
    const double t = 0.1 * std::pow(100.0, static_cast<double>(k) / 24.0);
    const std::vector<double> full = bsplineValues(g.knots, g.degree, t);
    double s = 0.0;
    for (double v : full) {
      s += v;
      CHECK(!(v < -1e-14));
    }
    CHECK_CLOSE("B-spline partition of unity", s, 1.0, 1e-12);
  }
  for (int q = 0; q < g.nNodes(); ++q) {
    double s = 0.0;
    for (int i = 0; i < g.nUnknown; ++i)
      s += g.values[static_cast<std::size_t>(q * g.nUnknown + i)];
    CHECK_CLOSE("basis partition at node", s, 1.0, 1e-12);
  }
}

TEST(BandCholesky) {
  const int n = 4, kb = 1;
  const int bw = 2 * kb + 1;
  const double M[4][4] = {{4, 1, 0, 0}, {1, 4, 1, 0}, {0, 1, 4, 1}, {0, 0, 1, 4}};
  const std::vector<double> xt = {1, 2, 3, 4};
  std::vector<double> b(static_cast<std::size_t>(n), 0.0);
  std::vector<double> band(static_cast<std::size_t>(n * bw), 0.0);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j) {
      b[static_cast<std::size_t>(i)] += M[i][j] * xt[static_cast<std::size_t>(j)];
      if (std::abs(i - j) <= kb)
        band[static_cast<std::size_t>(i * bw + (j - i + kb))] = M[i][j];
    }
  const std::vector<double> x = bandCholSolve(band, n, kb, b);
  for (int i = 0; i < n; ++i)
    CHECK_CLOSE("banded Cholesky", x[static_cast<std::size_t>(i)],
                xt[static_cast<std::size_t>(i)], 1e-12);
}

TEST(Nnls) {
  Mat a = Mat::Zero(3, 2);
  a << 1, 0, 0, 1, 1, 1;
  Vec b(3);
  b << 1.0, -1.0, 0.0;
  const Vec x = nnls(a, b);
  CHECK_CLOSE("NNLS x[1] boundary", x(1), 0.0, 1e-10);
  CHECK_CLOSE("NNLS x[0]", x(0), 0.5, 1e-10);
}

TEST(MTablenames) {
  CHECK(mTableDirname(1.45, -0.005) == "mre_1.45_mim_-0.00500");
  CHECK(mTableDirname(1.45, -0.0) == "mre_1.45_mim_0.00000");
  double re = 0, im = 0;
  CHECK(parseMDirname("mre_1.45_mim_-0.00500", re, im));
  CHECK_CLOSE("dirname Re", re, 1.45, 1e-15);
  CHECK_CLOSE("dirname Im", im, -0.005, 1e-15);
  CHECK(!parseMDirname("average", re, im));
}

TEST(TableParse) {
  const std::string content =
      "# Units: x (dimless), C (um^2)\n"
      "# x Cback Cext Qext n\n"
      "0.1 7.0 1.0 0.5 5\n"
      "0.5 8.0 2.0 0.6 5\n"
      "1.0 9.0 4.0 0.7 5\n"
      "2.0 10.0 16.0 0.8 5\n";
  const ParsedTable pt = parseTable(content, "table.txt", false);
  const Table& t = pt.table;
  CHECK(t.hasCext && t.hasCback);
  CHECK(!t.hasS11 && !t.hasS22);
  CHECK_CLOSE("table x_min", t.xMin, 0.1, 1e-15);
  CHECK_CLOSE("table x_max", t.xMax, 2.0, 1e-15);
  CHECK_CLOSE("Cext at node", tableCrossSection(t, false, 0.5), 2.0, 1e-12);
  CHECK_CLOSE("Cback at node", tableCrossSection(t, true, 1.0), 9.0, 1e-12);
  CHECK_CLOSE("table interpolation", tableCrossSection(t, false, 0.25), 1.5,
              0.2);
}

TEST(TableParseS11S22) {
  const std::string content =
      "# x Cext Cabs Cback Qext Qabs Qback S11 S22 n\n"
      "0.1 1.0 0.1 7.0 0.5 0.1 3.5 7.0 3.5 5\n"
      "0.5 2.0 0.1 8.0 0.6 0.1 3.8 8.0 2.0 5\n"
      "1.0 4.0 0.1 9.0 0.7 0.1 4.0 9.0 1.0 5\n"
      "2.0 16.0 0.1 10.0 0.8 0.1 4.2 10.0 0.5 5\n";
  const ParsedTable pt = parseTable(content, "data.txt", false);
  CHECK(pt.table.hasS11 && pt.table.hasS22);
  CHECK_CLOSE("S11 at node",
              std::exp(pt.table.spS11.eval(std::log(1.0))), 9.0, 1e-12);
  CHECK_CLOSE("S22 at node",
              std::exp(pt.table.spS22.eval(std::log(1.0))), 1.0, 1e-12);

  std::string bad = content;
  const std::string from = "7.0 3.5 5";
  bad.replace(bad.find(from), from.size(), "7.0 nan 5");
  const ParsedTable ptNaN = parseTable(bad, "data.txt", false);
  CHECK(!ptNaN.table.hasS22 && ptNaN.table.hasS11);
}

TEST(GeomBins) {
  const double r0 = 0.1, r1 = 2.0;
  const int bins = 5;
  const Geom g = geomBuildBins(r0, r1, bins, 16, 0.1);
  CHECK(g.nUnknown == bins);
  CHECK(static_cast<int>(g.invBinW.size()) == bins);
  CHECK(static_cast<int>(g.binEdges.size()) == bins + 1);
  CHECK_CLOSE("left edge", g.binEdges[0], r0, 1e-15);
  CHECK_CLOSE("right edge", g.binEdges[static_cast<std::size_t>(bins)], r1, 1e-15);

  const double wantW = std::log(r1 / r0) / bins;
  std::vector<bool> seen(static_cast<std::size_t>(bins), false);
  for (int k = 0; k < bins; ++k) {
    const double dln = std::log(g.binEdges[static_cast<std::size_t>(k + 1)] /
                                g.binEdges[static_cast<std::size_t>(k)]);
    CHECK_CLOSE("bin width", dln, wantW, 1e-12);
    CHECK_CLOSE("invBinW", g.invBinW[static_cast<std::size_t>(k)], 1.0 / dln,
                1e-12);
  }
  for (int q = 0; q < g.nNodes(); ++q) {
    const int b = g.nodeBin[static_cast<std::size_t>(q)];
    CHECK(b >= 0 && b < bins);
    seen[static_cast<std::size_t>(b)] = true;
    CHECK(g.nodes[static_cast<std::size_t>(q)] >= g.binEdges[static_cast<std::size_t>(b)]);
    CHECK(g.nodes[static_cast<std::size_t>(q)] <= g.binEdges[static_cast<std::size_t>(b + 1)]);
  }
  for (int k = 0; k < bins; ++k) {
    double s = 0.0;
    for (int q = 0; q < g.nNodes(); ++q)
      if (g.nodeBin[static_cast<std::size_t>(q)] == k)
        s += g.weights[static_cast<std::size_t>(q)];
    CHECK_CLOSE("bin quadrature sum", s,
                g.binEdges[static_cast<std::size_t>(k + 1)] -
                    g.binEdges[static_cast<std::size_t>(k)],
                1e-12);
    CHECK(seen[static_cast<std::size_t>(k)]);
  }
}

TEST(CumulativeVolumeTest) {
  const std::vector<double> r = {0.1, 0.2, 0.4, 0.8};
  const std::vector<double> n = {1, 3, 2, 0};
  const std::vector<double> v = cumulativeVolume(r, n);
  CHECK_CLOSE("V(r0)", v[0], 0, 0);
  for (std::size_t i = 1; i < v.size(); ++i) CHECK(v[i] >= v[i - 1]);
  const double want = 0.5 * std::log(2) * (1 + 3) +
                      0.5 * std::log(2) * (3 + 2) + 0.5 * std::log(2) * (2 + 0);
  CHECK_CLOSE("V total", v[3], want, 1e-12);
  CHECK_CLOSE("volumeTotal", volumeTotal(v), v[3], 1e-15);

  const double nan = std::numeric_limits<double>::quiet_NaN();
  const std::vector<double> n2 = {nan, 1, nan, 2};
  const std::vector<double> v2 = cumulativeVolume(r, n2);
  CHECK(std::isnan(v2[0]) && std::isnan(v2[2]) && std::isnan(v2[3]));
  CHECK_CLOSE("V first covered", v2[1], 0, 0);
  CHECK(std::isnan(volumeTotal({nan, nan})));
}

TEST(MonotoneCheckTest) {
  const auto [step, viol] = monotoneCheck({0, 1, 2, 3});
  CHECK(viol == 0 && step == 0);
  const auto [step2, viol2] = monotoneCheck({0, 1, 0.5, 2});
  CHECK(viol2 == 1);
  CHECK_CLOSE("worst step", step2, -0.5 / 2, 1e-12);
}

TEST(RegRows) {
  Vec row = Vec::Zero(4);
  regRowInto(row, 1, 0, 2.0);
  const std::vector<double> w0 = {0, 2, 0, 0};
  for (int i = 0; i < 4; ++i)
    CHECK_CLOSE("reg order 0", row(i), w0[static_cast<std::size_t>(i)], 0);
  regRowInto(row, 1, 1, 2.0);
  const std::vector<double> w1 = {0, 2, -2, 0};
  for (int i = 0; i < 4; ++i)
    CHECK_CLOSE("reg order 1", row(i), w1[static_cast<std::size_t>(i)], 0);
  regRowInto(row, 1, 2, 2.0);
  const std::vector<double> w2 = {0, 2, -4, 2};
  for (int i = 0; i < 4; ++i)
    CHECK_CLOSE("reg order 2", row(i), w2[static_cast<std::size_t>(i)], 0);

  CHECK(nLrows(5, 0) == 5);
  CHECK(nLrows(5, 1) == 4);
  CHECK(nLrows(5, 2) == 3);
}

TEST(BinsForTest) {
  CHECK(binsFor(0, 5) == 10);
  CHECK(binsFor(0, 2) == 8);
  CHECK(binsFor(0, 40) == vBinsMax);
  CHECK(binsFor(12, 5) == 12);
}

TEST(NnlsRecovery) {
  const int nu = 4;
  const std::vector<double> vTrue = {1, 2, 0.5, 1.5};
  Mat a = Mat::Zero(nu, nu);
  for (int j = 0; j < nu; ++j)
    for (int k = 0; k < nu; ++k)
      a(j, k) = std::exp(-static_cast<double>(std::abs(j - k))) +
                0.1 * static_cast<double>(k + 1);
  Vec g = Vec::Zero(nu);
  for (int j = 0; j < nu; ++j)
    for (int k = 0; k < nu; ++k) g(j) += a(j, k) * vTrue[static_cast<std::size_t>(k)];
  Vec weights = Vec::Ones(nu);
  const Vec c = solveGamma(a, 1e-12, weights, g, true, 2);
  for (int k = 0; k < nu; ++k)
    CHECK_CLOSE("recovered bin volume", c(k), vTrue[static_cast<std::size_t>(k)],
                1e-6 * vTrue[static_cast<std::size_t>(k)]);
}

TEST(KernelIdentities) {
  for (double r : {0.05, 0.1, 0.37, 1.0, 2.5})
    CHECK(kernelWeight(kKernelVolume, r) == qDvol(r));
  for (int order = 1; order <= 4; ++order)
    for (double r : {0.05, 0.2, 1.0, 3.0})
      CHECK_CLOSE("w*r*g = 1", kernelWeight(order, r) * r * kernelScale(order, r),
                  1.0, 1e-12);
  for (double r : {0.05, 0.2, 1.0, 3.0}) {
    const double y1 = 2.5;
    const double want = kernelScale(kKernelVolume, r) * y1;
    for (int order = 1; order <= 4; ++order) {
      const double yk = kernelScale(order, r) * y1;
      CHECK_CLOSE("kernel to volume", kernelToVolumeRatio(order, r) * yk, want,
                  1e-12);
    }
  }
  std::vector<double> v = {1.0, 2.0, 3.0};
  const std::vector<double> base = v;
  const std::vector<double> rr = {0.1, 0.5, 1.0};
  applyKernelToVolume(kKernelVolume, rr, v);
  CHECK(v == base);
}

TEST(SvdNormCondTest) {
  Mat d = Mat::Zero(2, 2);
  d << 3, 0, 0, 1;
  auto nc = svdNormCond(d);
  CHECK_CLOSE("norm diag", nc.norm, 3, 1e-12);
  CHECK_CLOSE("cond diag", nc.cond, 3, 1e-12);
  Mat id = Mat::Identity(2, 2);
  nc = svdNormCond(id);
  CHECK_CLOSE("norm identity", nc.norm, 1, 1e-12);
  CHECK_CLOSE("cond identity", nc.cond, 1, 1e-12);
  Mat rd = Mat::Zero(2, 2);
  rd << 1, 0, 1, 0;
  CHECK(std::isinf(svdNormCond(rd).cond));
  CHECK(std::isinf(svdNormCond(Mat::Zero(2, 2)).cond));
}

namespace {
KTable constantKernelTable(double rMin, double rMax, int n, double K, int nch) {
  KTable kt;
  kt.r = geomspace(rMin, rMax, n);
  kt.rMin = rMin;
  kt.rMax = rMax;
  kt.nch = nch;
  std::vector<double> lr(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) lr[static_cast<std::size_t>(i)] = std::log(kt.r[static_cast<std::size_t>(i)]);
  for (int j = 0; j < nch; ++j) {
    std::vector<double> val(static_cast<std::size_t>(n), std::log(K));
    kt.sp.emplace_back(lr, val);
  }
  return kt;
}
}  // namespace

TEST(DesignConstantKernel) {
  const double r0 = 0.1, r1 = 1.5;
  const int bins = 4;
  const double K = 2.5;
  const KTable kt = constantKernelTable(r0 * 0.9, r1 * 1.1, 400, K, 2);
  DesignSpec spec;
  spec.monotone = true;
  spec.bins = bins;
  spec.quadOrder = 24;
  spec.maxLogSpan = 0.1;
  spec.regOrder = 2;
  const Design d =
      designBuild(2, {kt}, {1.5}, {0.0}, {r0}, {r1}, 0.0, spec);
  CHECK(d.nW == 1 && d.nu == bins);
  const Geom& g = d.geom[0];
  for (int k = 0; k < bins; ++k) {
    const double a = g.binEdges[static_cast<std::size_t>(k)];
    const double b = g.binEdges[static_cast<std::size_t>(k + 1)];
    const auto [nodes, wts] = quadratureGrid({a, b}, 64, 0.02);
    double want = 0.0;
    for (std::size_t q = 0; q < nodes.size(); ++q)
      want += wts[q] * K * qDvol(nodes[q]);
    want /= std::log(b / a);
    for (int j = 0; j < 2; ++j) {
      const double got = d.block(0, 0)[j * bins + k];
      CHECK(got > 0);
      CHECK_CLOSE("A from bins", got, want, 1e-8);
    }
  }
}

TEST(DesignKernelOrders) {
  const double r0 = 0.1, r1 = 1.5;
  const int bins = 4;
  const double K = 2.5;
  const KTable kt = constantKernelTable(r0 * 0.9, r1 * 1.1, 400, K, 2);
  for (int order = 1; order <= 4; ++order) {
    DesignSpec spec;
    spec.monotone = true;
    spec.bins = bins;
    spec.quadOrder = 24;
    spec.maxLogSpan = 0.1;
    spec.regOrder = 2;
    spec.kernelOrder = order;
    const Design d = designBuild(2, {kt}, {1.5}, {0.0}, {r0}, {r1}, 0.0, spec);
    const Geom& g = d.geom[0];
    for (int k = 0; k < bins; ++k) {
      const double a = g.binEdges[static_cast<std::size_t>(k)];
      const double b = g.binEdges[static_cast<std::size_t>(k + 1)];
      const auto [nodes, wts] = quadratureGrid({a, b}, 64, 0.02);
      double want = 0.0;
      for (std::size_t q = 0; q < nodes.size(); ++q)
        want += wts[q] * K * kernelWeight(order, nodes[q]);
      want /= std::log(b / a);
      for (int j = 0; j < 2; ++j)
        CHECK_CLOSE("A kernel order", d.block(0, 0)[j * bins + k], want, 1e-8);
    }
  }
}

TEST(SmoothingConstant) {
  const std::vector<double> x = {0.0, 0.25, 0.5, 0.75, 1.0};
  const std::vector<double> y = {2.0, 2.0, 2.0, 2.0, 2.0};
  const std::vector<double> fit = smoothingSplineFit(x, y, nullptr, 0.0, x);
  for (std::size_t i = 0; i < x.size(); ++i)
    CHECK_CLOSE("smoothing constant", fit[i], 2.0, 1e-6);
}

TEST(ArgsDefaults) {
  const Args a = parseArgs({"--tables", "dir"});
  CHECK(a.method == Method::Monotone);
  CHECK(a.regOrder == 2 && a.vBins == 0);
  CHECK(a.kernelOrder == kDefaultKernelOrder);

  const Args b = parseArgs({"--tables", "dir", "--method", "spline", "--degree",
                            "2", "--v-bins", "12", "--reg-order", "1"});
  CHECK(b.method == Method::Spline && b.degree == 2 && b.vBins == 12 &&
        b.regOrder == 1);
}

TEST(ArgsRejections) {
  bool threw = false;
  try {
    (void)parseArgs({"--tables", "dir", "--method", "bad"});
  } catch (const std::exception&) {
    threw = true;
  }
  CHECK(threw);
  threw = false;
  try {
    (void)parseArgs({"--tables", "dir", "--v-bins", "1000"});
  } catch (const std::exception&) {
    threw = true;
  }
  CHECK(threw);
  threw = false;
  try {
    (void)parseArgs({"--tables", "dir", "--reg-order", "3"});
  } catch (const std::exception&) {
    threw = true;
  }
  CHECK(threw);
  threw = false;
  try {
    (void)parseArgs({"--tables", "dir", "--kernel-order", "1", "--kernel-order",
                     "2"});
  } catch (const std::exception&) {
    threw = true;
  }
  CHECK(threw);
  threw = false;
  try {
    (void)parseArgs({"--tables", "dir", "--no-nonneg"});
  } catch (const std::exception&) {
    threw = true;
  }
  CHECK(threw);
}

TEST(PlotNaming) {
  CHECK(plotFormatExt("pdf") == "pdf");
  CHECK(plotFormatExt("png") == "png");
  CHECK(plotFormatExt("svg") == "svg");
  CHECK(plotFormatExt("weird") == "png");
  CHECK(spectrumPlotPath("result.pdf", "alpha", "pdf") == "result_alpha.pdf");
  CHECK(spectrumPlotPath("out", "beta", "png") == "out_beta.png");
}

TEST(MixtureHelpers) {
  std::string non;
  CHECK(splitMixType("sphere+agglomerate", non) && non == "agglomerate");
  CHECK(splitMixType("sphere+spheroid", non) && non == "spheroid");
  CHECK(!splitMixType("sphere", non));
  CHECK(!splitMixType("agglomerate", non));
  CHECK(!splitMixType("sphere+agglomerate-cs", non));
  CHECK_CLOSE("spheroid cback", nonCbackScale("spheroid"), 1.0 / (4.0 * kPi),
              1e-15);
  CHECK_CLOSE("agglomerate cback", nonCbackScale("agglomerate"), 1.0, 1e-15);
  CHECK_CLOSE("agglomerate-cs cback", nonCbackScale("agglomerate-cs"), 1.0,
              1e-15);
  MixtureData md;
  CHECK_CLOSE("sphere cback", md.cbackSph, 1.0 / (4.0 * kPi), 1e-15);
  CHECK_CLOSE("default non cback", md.cbackNon, 1.0, 1e-15);
  CHECK_CLOSE("volume fraction", volumeFraction(0.25), 0.25, 1e-15);
  CHECK(std::isnan(volumeFraction(std::numeric_limits<double>::quiet_NaN())));
}

TEST(ArgsRejectUnsupportedMixture) {
  bool rejected = false;
  try {
    (void)parseArgs({"--type", "sphere+agglomerate-cs"});
  } catch (const std::exception&) {
    rejected = true;
  }
  CHECK(rejected);

  const Args ok = parseArgs({"--type", "sphere+agglomerate"});
  CHECK(ok.type == "sphere+agglomerate");
}

TEST(SpectrumGrid) {
  Args a;
  a.spectrumPoints = 40;
  std::vector<Channel> ch(2);
  ch[0].kind = ChKind::Beta;
  ch[0].wlUm = 0.532;
  ch[1].kind = ChKind::Alpha;
  ch[1].wlUm = 0.355;
  const auto wl = spectrumWavelengths(a, ch, {0.532}, nullptr);
  CHECK(wl.has_value());
  bool has355 = false, has532 = false;
  for (std::size_t i = 0; i < wl->size(); ++i) {
    if (std::abs((*wl)[i] - 355.0) < 1e-9) has355 = true;
    if (std::abs((*wl)[i] - 532.0) < 1e-9) has532 = true;
    if (i) CHECK((*wl)[i] > (*wl)[i - 1]);
  }
  CHECK(has355 && has532);

  a.spectrumWlMin = 400;
  a.spectrumWlMax = 600;
  a.spectrumPoints = 3;
  const auto wl2 = spectrumWavelengths(a, ch, {}, nullptr);
  CHECK(wl2.has_value());
  bool has400 = false, has600 = false;
  for (double v : *wl2) {
    if (std::abs(v - 400.0) < 1e-9) has400 = true;
    if (std::abs(v - 600.0) < 1e-9) has600 = true;
  }
  CHECK(has400 && has600);
}

TEST(DepolAnalytic) {
  std::ostringstream sb;
  sb << "# x Cext Cabs Cback Qext Qabs Qback S11 S22\n";
  const int n = 60;
  for (int i = 0; i < n; ++i) {
    const double x = 0.05 * std::pow(1200.0, static_cast<double>(i) / (n - 1));
    sb << x << ' ' << x << " 0 1 0 0 0 " << x << " 1\n";
  }
  const ParsedTable pt = parseTable(sb.str(), "data.txt", false);
  CHECK(pt.table.hasS11 && pt.table.hasS22);

  std::ostringstream so, se;
  Console con(so, se, false);
  const std::vector<double> r = {1.0};
  DepolSet ds;
  ds.wl = {0.355, 0.532};
  ds.kt.resize(1);
  ds.kt[0].resize(2);
  auto k355 = depolKtableBuild(pt.table, 0.355, kTableRefWlUm, r, con);
  auto k532 = depolKtableBuild(pt.table, 0.532, kTableRefWlUm, r, con);
  CHECK(k355.has_value() && k532.has_value());
  ds.kt[0][0] = std::move(k355);
  ds.kt[0][1] = std::move(k532);
  ds.nOK = 1;

  std::vector<double> d11, d22, delta;
  depolFromProfile(&ds, {0}, {1.0}, {1.0}, {1.0}, d11, d22, delta);
  for (std::size_t iw = 0; iw < ds.wl.size(); ++iw) {
    const double x = 2.0 * kPi / ds.wl[iw];
    const double want = (x - 1.0) / (x + 1.0) * 100.0;
    CHECK_CLOSE("delta_l analytic", delta[iw], want, 1e-9);
  }
  CHECK(delta[0] > delta[1]);
}

TEST(EmbeddedTablesAvailable) {
  if (embedded::tables().empty()) {
    std::printf("SKIP EmbeddedTablesAvailable: no embedded data\n");
    return;
  }
  TableSource src = TableSource::embeddedType("sphere");
  CHECK(src.isBuiltin());
  CHECK(src.isEmbedded());

  const auto avail = src.collectAvailable();
  CHECK(!avail.empty());
  bool found = false;
  for (const auto& v : avail)
    if (std::abs(v.first - 1.45) < 1e-9 && std::abs(v.second - 0.00589) < 1e-9)
      found = true;
  CHECK(found);

  const Table& t = src.get(1.45, 0.00589, false);
  CHECK(t.hasCext && t.hasCback && t.hasS11 && t.hasS22);
  CHECK(t.x.size() >= 3);
}

namespace {

void checkSameColumn(const std::vector<double>& got,
                     const std::vector<double>& want) {
  CHECK(got.size() == want.size());
  const std::size_t n = std::min(got.size(), want.size());
  for (std::size_t i = 0; i < n; ++i) {
    const double rounded = static_cast<double>(static_cast<float>(want[i]));
    CHECK(got[i] == rounded);
  }
}

void checkSameParsedTable(const ParsedTable& got, const ParsedTable& want) {
  CHECK(got.table.x.size() == want.table.x.size());
  const std::size_t n = std::min(got.table.x.size(), want.table.x.size());
  for (std::size_t i = 0; i < n; ++i) CHECK(got.table.x[i] == want.table.x[i]);
  CHECK(got.table.hasCext == want.table.hasCext);
  CHECK(got.table.hasCback == want.table.hasCback);
  CHECK(got.table.hasS11 == want.table.hasS11);
  CHECK(got.table.hasS22 == want.table.hasS22);
  if (got.table.hasCext) checkSameColumn(got.table.cext, want.table.cext);
  if (got.table.hasCback) checkSameColumn(got.table.cback, want.table.cback);
  if (got.table.hasS11) checkSameColumn(got.table.s11, want.table.s11);
  if (got.table.hasS22) checkSameColumn(got.table.s22, want.table.s22);
  CHECK_CLOSE("dxMax", got.dxMax, want.dxMax, 1e-12);
}

}  // namespace

TEST(EmbeddedMatchesFile) {
  const auto entry =
      embedded::find("base_sph_25/average/mre_1.45_mim_0.00589/data.txt");
  if (!entry) {
    std::printf("SKIP EmbeddedMatchesFile: table is not embedded\n");
    return;
  }
#ifdef CSOLVE_SOURCE_DIR
  const std::filesystem::path p = std::filesystem::path(CSOLVE_SOURCE_DIR) /
                                  "bases" / std::string(entry->name);
  if (!std::filesystem::is_regular_file(p)) {
    std::printf("SKIP EmbeddedMatchesFile: %s not found\n",
                p.string().c_str());
    return;
  }
  std::ifstream in(p, std::ios::binary);
  std::ostringstream ss;
  ss << in.rdbuf();
  const ParsedTable want = parseTable(ss.str(), p.string(), false);
  const ParsedTable got = parseEmbeddedTable(*entry, false);
  checkSameParsedTable(got, want);
#else
  std::printf("SKIP EmbeddedMatchesFile: CSOLVE_SOURCE_DIR is not defined\n");
#endif
}

TEST(EmbeddedMatchesAllSources) {
  if (embedded::tables().empty()) {
    std::printf("SKIP EmbeddedMatchesAllSources: no embedded data\n");
    return;
  }
#ifdef CSOLVE_SOURCE_DIR
  const std::filesystem::path root = CSOLVE_SOURCE_DIR;
  int checked = 0;
  for (const embedded::Entry& e : embedded::tables()) {
    const std::filesystem::path p = root / "bases" / std::string(e.name);
    if (!std::filesystem::is_regular_file(p)) continue;
    std::ifstream in(p, std::ios::binary);
    std::ostringstream ss;
    ss << in.rdbuf();
    const ParsedTable want = parseTable(ss.str(), p.string(), false);
    const ParsedTable got = parseEmbeddedTable(e, false);
    const int before = test::failures;
    checkSameParsedTable(got, want);
    if (test::failures != before)
      std::printf("  mismatch in %s\n", std::string(e.name).c_str());
    ++checked;
  }
  CHECK(checked > 0);
  std::printf("checked %d embedded tables against sources\n", checked);
#else
  std::printf(
      "SKIP EmbeddedMatchesAllSources: CSOLVE_SOURCE_DIR is not defined\n");
#endif
}
