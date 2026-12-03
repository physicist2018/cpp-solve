// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Шмирко Константин Александрович <kshmirko@dvo.ru>
#pragma once

#include <string>
#include <vector>

#include "args.hpp"
#include "design.hpp"
#include "inverse.hpp"
#include "json.hpp"
#include "profile.hpp"
#include "progress.hpp"
#include "report_doc.hpp"

namespace csolve {

// Input for a single (non-batch) run. `input` is ignored in demo mode, where
// synthetic channels/coefficients are generated from args.
struct RunRequest {
  Args args;
  MeasurementInput input;
  bool demo = false;
};

// Everything the GUI needs to display and export a single run. The design is
// kept so that per-solution curves and conditioning maps remain available.
struct RunResult {
  Solutions sols;
  Profile profile;
  Design design;
  std::vector<Channel> channels;
  std::vector<double> g1;
  std::vector<double> nTrue;  // demo truth, empty for measured input
  std::vector<double> depWl;
  std::vector<double> depVal;
  bool demo = false;
  std::string nonType;
  double r1MaxEff = 0.0;
  double tPrepare = 0.0, tDesign = 0.0, tScan = 0.0, tOutput = 0.0;
};

// Runs the inversion pipeline without writing files. Throws on invalid input;
// throws RunCancelled when `cancel` is triggered.
RunResult computeRun(const RunRequest& req, Console& con,
                     const CancelToken* cancel = nullptr,
                     const ProgressFn& progress = {});

// Side effects, decoupled from the computation. `exportPlots` returns the
// figures it produced so a report can embed them.
void exportJson(const RunResult& r, const Args& a, Console& c);
std::vector<ReportFigure> exportPlots(const RunResult& r, const Args& a,
                                      Console& c);
void exportReport(const RunResult& r, const Args& a, Console& c,
                  const std::vector<ReportFigure>& figures,
                  const std::string& consoleOut, const std::string& warnings);

}  // namespace csolve
