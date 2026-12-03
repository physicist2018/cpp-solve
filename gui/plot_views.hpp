// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include <string>
#include <vector>

#include "batch.hpp"
#include "service.hpp"

namespace gui {

void drawDistribution(const csolve::RunResult& r, bool logY, bool showBest,
                      int maxBest);
void drawCoefficients(const csolve::RunResult& r, bool logY);
void drawMoments(const csolve::RunResult& r);
void drawDepolarization(const csolve::RunResult& r);
void drawSpectra(const csolve::RunResult& r);
void drawEnsemble(const csolve::RunResult& r, int& selected);
void drawDiagnostics(const csolve::RunResult& r, int& selectedM,
                     bool showCond);

void drawBatchSummary(const csolve::BatchResult& b);
void drawBatchTable(const csolve::BatchResult& b, int& selectedAlt);
void drawBatchAltitude(const csolve::BatchResult& b, int index,
                       bool distLogY, bool coefLogY, bool showBest,
                       int maxBest);

}  // namespace gui
