// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Шмирко Константин Александрович <kshmirko@dvo.ru>
#pragma once

#include <string>
#include <vector>

#include "console.hpp"
#include "spectra.hpp"
#include "tables.hpp"

namespace csolve {

enum class PlotBackend { Gnuplot, Internal };

struct PlotOptions {
  std::string format = "pdf";
  double dpi = 150.0;
  double fontSize = 12.0;
  int bestLimit = 0;
  bool keepFiles = false;
  PlotBackend backend = PlotBackend::Gnuplot;
  Console* con = nullptr;
};

std::string plotFormatExt(const std::string& fmt);
std::string spectrumPlotPath(const std::string& base, const std::string& suffix,
                             const std::string& fmt);

bool plotResults(const PlotOptions& po, const std::string& outPath,
                 const std::vector<double>& rGrid,
                 const std::vector<double>& nTrue,
                 const std::vector<double>& nAvg,
                 const std::vector<double>& nAvgRaw,
                 const std::vector<double>& nLow,
                 const std::vector<double>& nHigh,
                 const std::vector<double>& vCum,
                 const std::vector<std::vector<double>>& nBest,
                 int nBestCount, const std::vector<Channel>& ch,
                 const std::vector<double>& g1,
                 const std::vector<double>& gFit, double mRe, double mIm);

bool plotProfile(const PlotOptions& po, const std::string& outPath,
                 const std::vector<double>& rGrid,
                 const std::vector<double>& nAvg,
                 const std::vector<double>& nLow,
                 const std::vector<double>& nHigh,
                 const std::vector<double>& vCum,
                 const std::vector<std::vector<double>>& nBest,
                 int nBestCount, const std::vector<Channel>& ch,
                 const std::vector<double>& g1,
                 const std::vector<double>& gFit, double h);

bool plotSpectraPanels(const PlotOptions& po, const std::string& outPath,
                       const Spectra& sp, double h);

bool plotSpectrumPanel(const PlotOptions& po, const std::string& outPath,
                       const std::vector<double>& wlNm,
                       const SpectrumPanelRef& panel, double h);

bool plotRefractiveProfile(const PlotOptions& po, const std::string& outPath,
                           const std::vector<double>& alt,
                           const std::vector<double>& mRe,
                           const std::vector<double>& mIm);

bool plotProfilesStyled(const PlotOptions& po, const std::string& outPath,
                        const std::string& title, const std::string& xlabel,
                        int nSeries, const std::vector<double>& alt,
                        const std::vector<std::vector<double>>& vals,
                        const std::vector<std::string>& names,
                        const std::vector<bool>& dashed, bool logAuto);

bool gnuplotAvailable();

// True when this build includes the native SVG backend.
bool internalPlottingAvailable();

}  // namespace csolve
