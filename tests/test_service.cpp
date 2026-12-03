// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Шмирко Константин Александрович <kshmirko@dvo.ru>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "args.hpp"
#include "batch.hpp"
#include "console.hpp"
#include "json.hpp"
#include "plot.hpp"
#include "progress.hpp"
#include "service.hpp"
#include "test_util.hpp"

using namespace csolve;

TEST(JsonMeasurementRoundTrip) {
  MeasurementInput in;
  Channel beta;
  beta.kind = ChKind::Beta;
  beta.wlUm = 0.532;
  in.channels.push_back(beta);
  in.g1.push_back(1.25e-4);
  Channel alpha;
  alpha.kind = ChKind::Alpha;
  alpha.wlUm = 0.355;
  in.channels.push_back(alpha);
  in.g1.push_back(3.0e-4);
  in.hasMRe = true;
  in.mRe = 1.45;
  in.hasMIm = true;
  in.mIm = -0.005;
  in.depWl = {0.532};
  in.depVal = {18.3};

  const MeasurementInput out =
      parseJsonInput(measurementJsonText(in), "<roundtrip>");
  CHECK(out.channels.size() == 2);
  CHECK(out.g1.size() == 2);
  CHECK(out.channels[0].kind == ChKind::Beta);
  CHECK(out.channels[1].kind == ChKind::Alpha);
  CHECK_CLOSE("beta wl", out.channels[0].wlUm, 0.532, 1e-15);
  CHECK_CLOSE("alpha wl", out.channels[1].wlUm, 0.355, 1e-15);
  CHECK_CLOSE("beta coef", out.g1[0], 1.25e-4, 1e-15);
  CHECK_CLOSE("alpha coef", out.g1[1], 3.0e-4, 1e-15);
  CHECK(out.hasMRe && out.hasMIm);
  CHECK_CLOSE("m real", out.mRe, 1.45, 1e-15);
  CHECK_CLOSE("m imag", out.mIm, -0.005, 1e-15);
  CHECK(out.depWl.size() == 1 && out.depVal.size() == 1);
  CHECK_CLOSE("dep wl", out.depWl[0], 0.532, 1e-15);
  CHECK_CLOSE("dep value", out.depVal[0], 18.3, 1e-15);
}

TEST(BatchTextRoundTrip) {
  BatchInput b;
  b.nAlt = 2;
  b.nch = 2;
  b.ndep = 1;
  b.ch = {{ChKind::Beta, 0.355, "b355"}, {ChKind::Alpha, 0.532, "a532"}};
  b.depWl = {0.532};
  b.alt = {500.0, 700.0};
  b.data = {7.8e-6, 4.9e-4, 7.0e-6, 4.5e-4};
  b.dep = {17.0, 18.0};

  const BatchInput c = parseBatchText(batchText(b), "<roundtrip>");
  CHECK(c.nAlt == 2);
  CHECK(c.nch == 2);
  CHECK(c.ndep == 1);
  CHECK(c.ch.size() == 2);
  CHECK(c.ch[0].kind == ChKind::Beta);
  CHECK(c.ch[1].kind == ChKind::Alpha);
  CHECK_CLOSE("alt 0", c.alt[0], 500.0, 1e-12);
  CHECK_CLOSE("alt 1", c.alt[1], 700.0, 1e-12);
  CHECK_CLOSE("data 0", c.data[0], 7.8e-6, 1e-9);
  CHECK_CLOSE("data 3", c.data[3], 4.5e-4, 1e-9);
  CHECK_CLOSE("dep 1", c.dep[1], 18.0, 1e-9);
}

TEST(ComputeRunDemoAndProgress) {
  Args a;
  a.type = "agglomerate";
  a.nr0 = 2;
  a.nr1 = 2;
  a.ngamma = 1;
  a.nrOut = 5;
  a.spectra = false;
  a.noPlot = true;

  RunRequest req;
  req.args = a;
  req.demo = true;

  std::ostringstream out, err;
  Console con(out, err, false);
  std::vector<Stage> stages;
  const RunResult r = computeRun(req, con, nullptr,
                                 [&](const Progress& p) {
                                   stages.push_back(p.stage);
                                 });

  CHECK(!r.sols.sol.empty());
  CHECK(r.sols.n > 0);
  CHECK(r.profile.nr > 0);
  CHECK(r.design.nM > 0);
  CHECK(r.design.nW > 0);
  CHECK(!r.g1.empty());
  CHECK(r.channels.size() == r.g1.size());
  CHECK(!r.nTrue.empty());
  CHECK(!stages.empty());
  CHECK(stages.back() == Stage::Done);
}

TEST(BatchResultInMemory) {
  namespace fs = std::filesystem;
  static int counter = 0;
  const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
  const fs::path dir = fs::temp_directory_path() /
                       ("csolve_service_" + std::to_string(stamp) + "_" +
                        std::to_string(counter++));
  fs::create_directories(dir);
  const fs::path batch = dir / "profile.txt";
  {
    std::ofstream out(batch);
    out << "Altitude b532 a532\n"
           "500 5.5e-6 3.0e-4\n"
           "700 5.0e-6 2.8e-4\n";
  }

  Args a;
  a.type = "sphere";
  a.batch = batch.string();
  a.batchOutDir = (dir / "out").string();
  a.noPlot = true;
  a.ngamma = 1;
  a.nr0 = 2;
  a.nr1 = 2;
  a.spectra = false;
  a.batchThin = 0.0;

  std::ostringstream out, err;
  Console con(out, err, false);
  std::vector<Stage> stages;
  BatchResult br;
  runBatch(a, con, &br, nullptr, [&](const Progress& p) {
    stages.push_back(p.stage);
  });

  CHECK(br.nAlt == 2);
  CHECK(br.nch == 2);
  CHECK(br.profiles.size() == 2);
  CHECK(br.alt.size() == 2);
  CHECK(br.err.size() == 2);
  CHECK(!br.profiles[0].profile.rGrid.empty());
  CHECK(!stages.empty());
  CHECK(stages.back() == Stage::Done);
  CHECK(fs::exists(dir / "out" / "moments.txt"));
  CHECK(fs::exists(dir / "out" / "dist_500.txt"));
  fs::remove_all(dir);
}

TEST(SingleExportToOutputDir) {
  if (!internalPlottingAvailable()) return;
  namespace fs = std::filesystem;
  static int counter = 0;
  const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
  const fs::path dir = fs::temp_directory_path() /
                       ("csolve_export_" + std::to_string(stamp) + "_" +
                        std::to_string(counter++));
  fs::create_directories(dir);

  Args a;
  a.type = "agglomerate";
  a.nr0 = 2;
  a.nr1 = 2;
  a.ngamma = 1;
  a.nrOut = 5;
  a.spectra = false;

  RunRequest req;
  req.args = a;
  req.demo = true;
  std::ostringstream out, err;
  Console con(out, err, false);
  const RunResult r = computeRun(req, con);

  Args exportArgs = a;
  exportArgs.outDir = dir.string();
  exportArgs.json = "result.json";
  exportArgs.out = "result.svg";
  exportArgs.plotting = "internal";
  exportArgs.plotFormat = "svg";
  exportArgs.noPlot = false;
  exportArgs.report.clear();

  exportJson(r, exportArgs, con);
  exportPlots(r, exportArgs, con);
  CHECK(fs::exists(dir / "result.json"));
  CHECK(fs::exists(dir / "result.svg"));
  fs::remove_all(dir);
}

TEST(ComputeRunCancellation) {
  Args a;
  a.type = "agglomerate";
  a.nr0 = 2;
  a.nr1 = 2;
  a.ngamma = 1;
  a.nrOut = 5;
  a.spectra = false;
  a.noPlot = true;

  RunRequest req;
  req.args = a;
  req.demo = true;

  std::ostringstream out, err;
  Console con(out, err, false);
  CancelToken token;
  token.cancel();

  bool cancelled = false;
  try {
    (void)computeRun(req, con, &token);
  } catch (const RunCancelled&) {
    cancelled = true;
  }
  CHECK(cancelled);
}
