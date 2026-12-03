// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Шмирко Константин Александрович <kshmirko@dvo.ru>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <limits>
#include <string>

#include "settings.hpp"
#include "test_util.hpp"

using namespace csolve;
using gui::GuiSettings;
using gui::loadSettings;
using gui::saveSettings;

namespace {

void setConfigDir(const std::string& path) {
#if defined(_WIN32)
  _putenv_s("CSOLVE_GUI_CONFIG", path.c_str());
#else
  setenv("CSOLVE_GUI_CONFIG", path.c_str(), 1);
#endif
}

}  // namespace

TEST(SettingsRoundTrip) {
  namespace fs = std::filesystem;
  static int counter = 0;
  const auto stamp =
      std::chrono::steady_clock::now().time_since_epoch().count();
  const fs::path dir =
      fs::temp_directory_path() /
      ("csolve_settings_" + std::to_string(stamp) + "_" +
       std::to_string(counter++));
  fs::create_directories(dir);
  setConfigDir(dir.string());

  GuiSettings s;
  s.args.type = "sphere+agglomerate";
  s.args.tables = "/tmp/tables dir";
  s.args.nr0 = 4;
  s.args.nr1 = 5;
  s.args.method = Method::Spline;
  s.args.gammaSelect = GammaSelect::CV;
  s.args.modes = ModesKind::Fit;
  s.args.depolRatioMode = DepolMode::Rank;
  s.args.sphereFrac = std::numeric_limits<double>::quiet_NaN();
  s.args.sphereFracSet = true;
  s.args.tableRefWl = 6.5;
  s.args.outDir = "/tmp/out dir";
  s.args.noPlot = true;
  s.args.plotting = "internal";
  s.args.plotFormat = "svg";
  s.args.spectrumWlMin = 300.0;
  s.args.spectrumWlMax = 1100.0;
  s.args.batchThin = 25.0;
  s.args.lidarRatioCons = true;
  s.args.lidarRatioW = 0.75;

  s.demo = false;
  s.batchMode = true;
  s.jsonPath = "/tmp/измерения 1.json";
  s.batchPath = "/tmp/профиль 1.txt";
  s.distLogY = true;
  s.coefLogY = false;
  s.showBest = false;
  s.showCond = false;
  s.logAutoScroll = false;
  s.maxBest = 7;
  s.selectedSolution = 3;
  s.selectedAlt = 2;
  s.selectedM = 1;

  Channel beta;
  beta.kind = ChKind::Beta;
  beta.wlUm = 0.532;
  s.input.channels.push_back(beta);
  s.input.g1.push_back(1.25e-4);
  Channel alpha;
  alpha.kind = ChKind::Alpha;
  alpha.wlUm = 0.355;
  s.input.channels.push_back(alpha);
  s.input.g1.push_back(3.0e-4);
  s.input.hasMRe = true;
  s.input.mRe = 1.45;
  s.input.hasMIm = true;
  s.input.mIm = -0.005;
  s.input.depWl = {0.532};
  s.input.depVal = {18.3};

  std::string error;
  CHECK(saveSettings(s, &error));
  CHECK(error.empty());

  GuiSettings t;
  CHECK(loadSettings(t, &error));
  CHECK(error.empty());

  CHECK(t.args.type == s.args.type);
  CHECK(t.args.tables == s.args.tables);
  CHECK(t.args.nr0 == 4);
  CHECK(t.args.nr1 == 5);
  CHECK(t.args.method == Method::Spline);
  CHECK(t.args.gammaSelect == GammaSelect::CV);
  CHECK(t.args.modes == ModesKind::Fit);
  CHECK(t.args.depolRatioMode == DepolMode::Rank);
  CHECK(t.args.sphereFracSet);
  CHECK(std::isnan(t.args.sphereFrac));
  CHECK_CLOSE("table ref", t.args.tableRefWl, 6.5, 1e-15);
  CHECK(t.args.outDir == s.args.outDir);
  CHECK(t.args.noPlot);
  CHECK(t.args.plotting == "internal");
  CHECK(t.args.plotFormat == "svg");
  CHECK_CLOSE("wl min", t.args.spectrumWlMin, 300.0, 1e-15);
  CHECK_CLOSE("wl max", t.args.spectrumWlMax, 1100.0, 1e-15);
  CHECK_CLOSE("thin", t.args.batchThin, 25.0, 1e-15);
  CHECK(t.args.lidarRatioCons);
  CHECK_CLOSE("lidar w", t.args.lidarRatioW, 0.75, 1e-15);

  CHECK(!t.demo);
  CHECK(t.batchMode);
  CHECK(t.jsonPath == s.jsonPath);
  CHECK(t.batchPath == s.batchPath);
  CHECK(t.distLogY);
  CHECK(!t.coefLogY);
  CHECK(!t.showBest);
  CHECK(!t.showCond);
  CHECK(!t.logAutoScroll);
  CHECK(t.maxBest == 7);
  CHECK(t.selectedSolution == 3);
  CHECK(t.selectedAlt == 2);
  CHECK(t.selectedM == 1);

  CHECK(t.input.channels.size() == 2);
  CHECK(t.input.g1.size() == 2);
  CHECK(t.input.channels[0].kind == ChKind::Beta);
  CHECK(t.input.channels[1].kind == ChKind::Alpha);
  CHECK_CLOSE("input wl 0", t.input.channels[0].wlUm, 0.532, 1e-15);
  CHECK_CLOSE("input wl 1", t.input.channels[1].wlUm, 0.355, 1e-15);
  CHECK_CLOSE("input g1 0", t.input.g1[0], 1.25e-4, 1e-15);
  CHECK_CLOSE("input g1 1", t.input.g1[1], 3.0e-4, 1e-15);
  CHECK(t.input.hasMRe && t.input.hasMIm);
  CHECK_CLOSE("input m real", t.input.mRe, 1.45, 1e-15);
  CHECK_CLOSE("input m imag", t.input.mIm, -0.005, 1e-15);
  CHECK(t.input.depWl.size() == 1 && t.input.depVal.size() == 1);
  CHECK_CLOSE("input dep wl", t.input.depWl[0], 0.532, 1e-15);
  CHECK_CLOSE("input dep value", t.input.depVal[0], 18.3, 1e-15);

  fs::remove_all(dir);
}
