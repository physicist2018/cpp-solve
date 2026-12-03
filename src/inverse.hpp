// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Шмирко Константин Александрович <kshmirko@dvo.ru>
#pragma once

#include <vector>

#include "common.hpp"
#include "console.hpp"
#include "design.hpp"
#include "progress.hpp"

namespace csolve {

enum class GammaSelect { Fixed, CV, Err };

struct Solution {
  double mRe = 0.0, mIm = 0.0;
  int degree = 0;
  int bins = 0;
  double r0 = 0.0, r1 = 0.0;
  double gamma = 0.0;
  std::vector<double> C;
  int nu = 0;
  int geomIndex = 0;
  int mIdx = 0;
  double err = 0.0;
  std::vector<double> gFit;
  int id = 0;
  double sfrac = std::numeric_limits<double>::quiet_NaN();
};

struct Solutions {
  std::vector<Solution> sol;
  int n = 0;
  double scale = 1.0;
  bool monotone = true;
  int bins = 0;
  int regOrder = 2;
  int kernelOrder = kDefaultKernelOrder;
};

int nLrows(int nu, int order);
void regRowInto(Vec& row, int k, int order, double gamma);

// Solves [W A; gamma D] c = [W g; 0]. Non-negative constrained via NNLS when
// nonneg is true, otherwise SVD least squares.
Vec solveGamma(const Mat& a, double gamma, const Vec& weights, const Vec& g1n,
               bool nonneg, int order);

// Same, with nExtra additional constraint rows (nExtra x nu, zero RHS).
Vec solveGammaRows(const Mat& a, double gamma, const Vec& weights,
                   const Vec& g1n, bool nonneg,
                   const std::vector<double>& extra, int nExtra, int order);

struct DepolCons;

Solutions scanVariants(const Design& d, const std::vector<double>& g1,
                       GammaSelect gammaSel, double gammaRel, double gammaMin,
                       double gammaMax, int nGamma, bool nonneg, bool relative,
                       Console& con, const DepolCons* dc = nullptr,
                       const CancelToken* cancel = nullptr,
                       const FractionFn& progress = {});

}  // namespace csolve
