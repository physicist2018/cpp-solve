// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Шмирко Константин Александрович <kshmirko@dvo.ru>
#pragma once

#include <limits>
#include <string>
#include <vector>

#include "depol.hpp"
#include "inverse.hpp"
#include "monotone.hpp"
#include "stats.hpp"

namespace csolve {

struct Args {
  std::string data;
  std::string tables;
  std::string type = "agglomerate";
  bool tableExtrapolate = false;
  double tableRefWl = kTableRefWlUm;
  bool tableCback4pi = false;

  Method method = Method::Monotone;
  int degree = 1;
  int nBasis = 7;
  int vBins = 0;
  int regOrder = 2;

  double r0Min = 0.05, r0Max = 0.3;
  int nr0 = 7;
  double r1Min = 0.45, r1Max = 3.0;
  int nr1 = 7;
  double minRatio = 4.0;
  double best = 0.05;

  double gammaMin = -7.0, gammaMax = 5.0;
  int ngamma = 41;
  GammaSelect gammaSelect = GammaSelect::Fixed;
  double gammaRel = 0.1;

  bool nonneg = true;
  bool noZeroBoundary = false;
  bool noSmooth = false;
  double smoothLam = 1e-4;
  double rSplit = 0.5;
  ModesKind modes = ModesKind::Stat;
  bool absolute = false;

  double dxMax = 0.1;
  int nrOut = 25;
  int quadOrder = 24;
  double logSpan = 0.1;
  int kernelOrder = kDefaultKernelOrder;
  int jobs = 0;

  bool hasMReal = false, hasMImag = false;
  double mReal = 0.0, mImag = 0.0;

  double noise = 0.0;
  int seed = 1;

  std::string outDir;
  std::string out;
  std::string json;
  std::string report;

  // Plotting (gnuplot backend).
  std::string plotting = "gnuplot";
  std::string plotFormat = "pdf";
  double plotDpi = 150.0;
  double plotFontSize = 12.0;
  int plotBestLimit = 0;
  bool noPlot = false;
  bool keepPlotTmp = false;

  // Spectra alpha(lambda), beta(lambda), S(lambda), delta_l(lambda).
  bool spectra = true;
  int spectrumPoints = 40;
  double spectrumWlMin = 0.0;
  double spectrumWlMax = 0.0;

  // Measured depolarization constraint.
  bool depolRatioCons = true;
  bool depolRatioExplicit = false;
  double depolRatioW = 1.0;
  DepolMode depolRatioMode = DepolMode::Func;

  // Batch processing.
  std::string batch;
  std::string batchOutDir;
  double batchThin = 0.0;
  bool lidarRatioCons = false;
  double lidarRatioW = 1.0;
  int lidarRatioIter = 5;

  // Mixture sphere fraction.
  double sphereFrac = std::numeric_limits<double>::quiet_NaN();
  bool sphereFracSet = false;
  double sfracMin = 0.0, sfracMax = 1.0;
  int nSfrac = 11;

  bool help = false;
  bool version = false;
  std::vector<std::string> argv;

  [[nodiscard]] int bestCount(int nTot) const;
};

// Throws std::runtime_error on invalid arguments.
Args parseArgs(const std::vector<std::string>& argv);

// Validates option values shared by the CLI and the GUI. `tablesExplicit`
// means an external --tables directory was chosen (the built-in type check is
// then skipped); `mixtureOptionsExplicit` means the user asked for sphere
// fraction options. Returns human-readable warnings (already prefixed).
std::vector<std::string> validateArgs(Args& a, bool tablesExplicit,
                                      bool mixtureOptionsExplicit);

std::string usageText();

}  // namespace csolve
