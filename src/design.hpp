// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Шмирко Константин Александрович <kshmirko@dvo.ru>
#pragma once

#include <vector>

#include "basis.hpp"
#include "kernels.hpp"
#include "progress.hpp"

namespace csolve {

struct DesignSpec {
  bool monotone = true;
  std::vector<int> degrees{1};
  int nBasis = 7;
  int bins = 0;          // 0 = automatic
  bool zeroBoundary = true;
  int quadOrder = 24;
  double maxLogSpan = 0.1;
  int regOrder = 2;
  int kernelOrder = kDefaultKernelOrder;
  // Sphere fraction (by concentration) per scanned model; empty outside mix.
  std::vector<double> sfrac;
};

// Design matrices A for all (m, window):
// A[j,i] = integral K_j(r) w_k(r) B_i(r) dr.
struct Design {
  int nM = 0, nW = 0, nch = 0, nu = 0;
  std::vector<double> A;      // [nM][nW][nch][nu], row-major inside a block
  std::vector<double> s0;     // [nM][nW], spectral norm
  std::vector<double> cond;   // [nM][nW]
  std::vector<int> degree;
  std::vector<double> r0, r1;
  std::vector<double> mRe, mIm;
  std::vector<double> sfrac;
  std::vector<Geom> geom;
  bool monotone = true;
  int bins = 0;
  int regOrder = 2;
  int kernelOrder = kDefaultKernelOrder;

  [[nodiscard]] const double* block(int im, int iw) const {
    return A.data() + static_cast<std::size_t>((im * nW + iw) * nch * nu);
  }
};

Design designBuild(int nch, const std::vector<KTable>& kts,
                   const std::vector<double>& mRe,
                   const std::vector<double>& mIm,
                   const std::vector<double>& r0Grid,
                   const std::vector<double>& r1Grid, double minRatio,
                   const DesignSpec& spec,
                   const CancelToken* cancel = nullptr,
                   const FractionFn& progress = {});

}  // namespace csolve
