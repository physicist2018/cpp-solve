// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Шмирко Константин Александрович <kshmirko@dvo.ru>
#include "design.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "common.hpp"
#include "linalg.hpp"
#include "monotone.hpp"

namespace csolve {

Design designBuild(int nch, const std::vector<KTable>& kts,
                   const std::vector<double>& mRe,
                   const std::vector<double>& mIm,
                   const std::vector<double>& r0Grid,
                   const std::vector<double>& r1Grid, double minRatio,
                   const DesignSpec& spec, const CancelToken* cancel,
                   const FractionFn& progress) {
  Design d;
  d.nch = nch;
  d.monotone = spec.monotone;
  d.kernelOrder = normalizeKernelOrder(spec.kernelOrder);
  if (d.monotone) {
    d.bins = binsFor(spec.bins, nch);
    d.regOrder = (spec.regOrder < 0 || spec.regOrder > 2) ? 2 : spec.regOrder;
  } else {
    d.regOrder = 2;
  }

  std::vector<int> deg;
  std::vector<double> r0s, r1s;
  for (double r0 : r0Grid) {
    for (double r1 : r1Grid) {
      if (r1 < minRatio * r0) continue;
      if (d.monotone) {
        deg.push_back(0);
        r0s.push_back(r0);
        r1s.push_back(r1);
        continue;
      }
      for (int dg : spec.degrees) {
        deg.push_back(dg);
        r0s.push_back(r0);
        r1s.push_back(r1);
      }
    }
  }
  d.nW = static_cast<int>(deg.size());
  d.nM = static_cast<int>(mRe.size());
  d.degree = deg;
  d.r0 = r0s;
  d.r1 = r1s;
  d.mRe = mRe;
  d.mIm = mIm;
  if (static_cast<int>(spec.sfrac.size()) == d.nM) d.sfrac = spec.sfrac;

  d.geom.resize(static_cast<std::size_t>(d.nW));
  for (int w = 0; w < d.nW; ++w) {
    if (d.monotone) {
      d.geom[static_cast<std::size_t>(w)] =
          geomBuildBins(r0s[static_cast<std::size_t>(w)],
                        r1s[static_cast<std::size_t>(w)], d.bins,
                        spec.quadOrder, spec.maxLogSpan);
    } else {
      d.geom[static_cast<std::size_t>(w)] =
          geomBuild(r0s[static_cast<std::size_t>(w)],
                    r1s[static_cast<std::size_t>(w)],
                    deg[static_cast<std::size_t>(w)], spec.nBasis,
                    spec.zeroBoundary, spec.quadOrder, spec.maxLogSpan);
    }
  }
  d.nu = (d.nW > 0) ? d.geom[0].nUnknown : 0;

  const std::size_t total =
      static_cast<std::size_t>(d.nM) * d.nW * nch * std::max(d.nu, 0);
  d.A.assign(total, 0.0);
  d.s0.assign(static_cast<std::size_t>(d.nM * d.nW), 0.0);
  d.cond.assign(static_cast<std::size_t>(d.nM * d.nW), 0.0);

  const int totalVariants = std::max(1, d.nM * d.nW);
  for (int im = 0; im < d.nM; ++im) {
    for (int w = 0; w < d.nW; ++w) {
      throwIfCancelled(cancel);
      reportFraction(progress,
                     static_cast<double>(im * d.nW + w) / totalVariants);
      const Geom& g = d.geom[static_cast<std::size_t>(w)];
      const int nn = g.nNodes();
      const int nunk = g.nUnknown;
      Mat Ab = Mat::Zero(nch, nunk);

      std::vector<double> logr(static_cast<std::size_t>(nn));
      for (int q = 0; q < nn; ++q) {
        double rc = g.nodes[static_cast<std::size_t>(q)];
        rc = std::clamp(rc, kts[static_cast<std::size_t>(im)].rMin,
                        kts[static_cast<std::size_t>(im)].rMax);
        logr[static_cast<std::size_t>(q)] = std::log(rc);
      }
      for (int j = 0; j < nch; ++j) {
        int hint = -1;
        for (int q = 0; q < nn; ++q) {
          const double kk = std::exp(
              kts[static_cast<std::size_t>(im)].sp[static_cast<std::size_t>(j)].evalHint(
                  logr[static_cast<std::size_t>(q)], hint));
          const double wgt = kk * kernelWeight(d.kernelOrder,
                                               g.nodes[static_cast<std::size_t>(q)]) *
                             g.weights[static_cast<std::size_t>(q)];
          if (g.kind == BasisKind::Bins) {
            const int b = g.nodeBin[static_cast<std::size_t>(q)];
            Ab(j, b) += wgt * g.invBinW[static_cast<std::size_t>(b)];
          } else {
            for (int i = 0; i < nunk; ++i)
              Ab(j, i) += wgt * g.values[static_cast<std::size_t>(q * nunk + i)];
          }
        }
      }
      const NormCond nc = svdNormCond(Ab);
      d.s0[static_cast<std::size_t>(im * d.nW + w)] = nc.norm;
      d.cond[static_cast<std::size_t>(im * d.nW + w)] = nc.cond;

      const std::size_t off =
          static_cast<std::size_t>((im * d.nW + w) * nch * nunk);
      for (int j = 0; j < nch; ++j)
        for (int i = 0; i < nunk; ++i)
          d.A[off + static_cast<std::size_t>(j * nunk + i)] = Ab(j, i);
    }
  }
  reportFraction(progress, 1.0);
  return d;
}

}  // namespace csolve
