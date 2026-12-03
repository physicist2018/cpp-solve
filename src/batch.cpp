// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Шмирко Константин Александрович <kshmirko@dvo.ru>
#include "batch.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>

#include "common.hpp"
#include "depol.hpp"
#include "design.hpp"
#include "inverse.hpp"
#include "json.hpp"
#include "kernels.hpp"
#include "mixture.hpp"
#include "plot.hpp"
#include "prepare.hpp"
#include "profile.hpp"
#include "report.hpp"
#include "report_doc.hpp"
#include "smoothing.hpp"
#include "stats.hpp"

namespace csolve {

namespace fs = std::filesystem;

namespace {

std::string trim(const std::string& s) {
  const auto b = s.find_first_not_of(" \t\r\n\v\f");
  if (b == std::string::npos) return {};
  const auto e = s.find_last_not_of(" \t\r\n\v\f");
  return s.substr(b, e - b + 1);
}

std::vector<std::string> fields(const std::string& s) {
  std::vector<std::string> out;
  std::size_t i = 0;
  while (i < s.size()) {
    while (i < s.size() && std::isspace(static_cast<unsigned char>(s[i]))) ++i;
    if (i >= s.size()) break;
    const std::size_t j = i;
    while (i < s.size() && !std::isspace(static_cast<unsigned char>(s[i]))) ++i;
    out.push_back(s.substr(j, i - j));
  }
  return out;
}

bool parseDouble(const std::string& s, double& out) {
  if (s.empty()) return false;
  char* end = nullptr;
  const double v = std::strtod(s.c_str(), &end);
  if (end != s.c_str() + s.size()) return false;
  out = v;
  return true;
}

struct ColSpec {
  bool dep = false;
  ChKind kind = ChKind::Alpha;
  double wlUm = 0.0;
  std::string name;
};

bool parseBatchColumnName(const std::string& nm, ColSpec& spec) {
  if (nm.size() < 2) return false;
  std::string low = nm;
  std::transform(low.begin(), low.end(), low.begin(),
                 [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  if (low.rfind("dep", 0) == 0) {
    const std::string digits = nm.substr(3);
    if (digits.empty()) return false;
    char* end = nullptr;
    const long wl = std::strtol(digits.c_str(), &end, 10);
    if (end != digits.c_str() + digits.size() || wl <= 0) return false;
    spec.dep = true;
    spec.wlUm = wl * 1e-3;
    spec.name = nm;
    return true;
  }
  if (low[0] != 'b' && low[0] != 'a') return false;
  for (std::size_t k = 1; k < nm.size(); ++k)
    if (nm[k] < '0' || nm[k] > '9') return false;
  char* end = nullptr;
  const long wl = std::strtol(nm.c_str() + 1, &end, 10);
  if (end != nm.c_str() + nm.size() || wl <= 0) return false;
  spec.kind = low[0] == 'b' ? ChKind::Beta : ChKind::Alpha;
  spec.wlUm = wl * 1e-3;
  spec.name = nm;
  return true;
}

double nanmedian(std::vector<double> v) {
  v.erase(std::remove_if(v.begin(), v.end(), [](double x) { return !isFinite(x); }),
          v.end());
  if (v.empty()) return std::numeric_limits<double>::quiet_NaN();
  std::sort(v.begin(), v.end());
  const std::size_t m = v.size();
  if (m % 2 == 1) return v[m / 2];
  return 0.5 * (v[m / 2 - 1] + v[m / 2]);
}

std::vector<double> windowedMedian(const std::vector<double>& s, int nAlt,
                                   int nl) {
  std::vector<double> out(static_cast<std::size_t>(nAlt * nl),
                          std::numeric_limits<double>::quiet_NaN());
  std::vector<double> col;
  for (int h = 0; h < nAlt; ++h) {
    const int lo = h > 0 ? h - 1 : 0;
    const int hi = std::min(h + 2, nAlt);
    for (int li = 0; li < nl; ++li) {
      col.clear();
      for (int k = lo; k < hi; ++k)
        col.push_back(s[static_cast<std::size_t>(k * nl + li)]);
      out[static_cast<std::size_t>(h * nl + li)] = nanmedian(col);
    }
  }
  return out;
}

constexpr double kNpFloor = 1e-300;

double npMaxFloor(double v) {
  if (std::isnan(v)) return std::numeric_limits<double>::quiet_NaN();
  return v > kNpFloor ? v : kNpFloor;
}

std::vector<double> smoothRefProfile(const std::vector<double>& alt,
                                     const std::vector<double>& s, int nAlt,
                                     int nl) {
  std::vector<double> out(static_cast<std::size_t>(nAlt * nl),
                          std::numeric_limits<double>::quiet_NaN());
  if (nAlt < 5) return windowedMedian(s, nAlt, nl);
  std::vector<double> t(static_cast<std::size_t>(nAlt));
  for (int i = 0; i < nAlt; ++i) t[static_cast<std::size_t>(i)] = alt[static_cast<std::size_t>(i)] - alt[0];
  const double span = t[static_cast<std::size_t>(nAlt - 1)] - t[0];
  if (!(span > 0)) return windowedMedian(s, nAlt, nl);
  for (int i = 0; i < nAlt; ++i) t[static_cast<std::size_t>(i)] /= span;

  for (int li = 0; li < nl; ++li) {
    std::vector<int> ok;
    for (int h = 0; h < nAlt; ++h)
      if (isFinite(s[static_cast<std::size_t>(h * nl + li)])) ok.push_back(h);
    const int cnt = static_cast<int>(ok.size());
    if (cnt < 5) {
      const std::vector<double> med = windowedMedian(s, nAlt, nl);
      for (int h = 0; h < nAlt; ++h)
        out[static_cast<std::size_t>(h * nl + li)] =
            med[static_cast<std::size_t>(h * nl + li)];
      continue;
    }
    double scale = 0.0;
    for (int k : ok)
      scale = std::max(scale, std::abs(s[static_cast<std::size_t>(k * nl + li)]));
    if (!(scale > 0) || !isFinite(scale)) {
      const std::vector<double> med = windowedMedian(s, nAlt, nl);
      for (int h = 0; h < nAlt; ++h)
        out[static_cast<std::size_t>(h * nl + li)] =
            med[static_cast<std::size_t>(h * nl + li)];
      continue;
    }
    std::vector<double> xv(static_cast<std::size_t>(cnt)), yv(static_cast<std::size_t>(cnt));
    for (int idx = 0; idx < cnt; ++idx) {
      const int k = ok[static_cast<std::size_t>(idx)];
      xv[static_cast<std::size_t>(idx)] = t[static_cast<std::size_t>(k)];
      yv[static_cast<std::size_t>(idx)] =
          s[static_cast<std::size_t>(k * nl + li)] / scale;
    }
    const std::vector<double> fit = smoothingSplineFit(xv, yv, nullptr, 1.0, xv);
    for (int idx = 0; idx < cnt; ++idx) {
      const int k = ok[static_cast<std::size_t>(idx)];
      out[static_cast<std::size_t>(k * nl + li)] =
          fit[static_cast<std::size_t>(idx)] * scale;
    }
  }
  return out;
}

bool topIDsEqual(const Solutions& sols, int g, const std::vector<int>& prev,
                 int off) {
  for (int k = 0; k < g; ++k)
    if (sols.sol[static_cast<std::size_t>(k)].id != prev[static_cast<std::size_t>(off + k)])
      return false;
  return true;
}

void storeTopIDs(const Solutions& sols, int g, std::vector<int>& prev, int off) {
  for (int k = 0; k < g; ++k)
    prev[static_cast<std::size_t>(off + k)] = sols.sol[static_cast<std::size_t>(k)].id;
}

void lidarEffCounts(const Args& a, const std::vector<Solutions>& per,
                    std::vector<int>& gEff, std::vector<int>& kEff, int& gmax) {
  const int nAlt = static_cast<int>(per.size());
  gEff.assign(static_cast<std::size_t>(nAlt), 1);
  kEff.assign(static_cast<std::size_t>(nAlt), 1);
  gmax = 1;
  for (int h = 0; h < nAlt; ++h) {
    const int g = a.bestCount(per[static_cast<std::size_t>(h)].n);
    gEff[static_cast<std::size_t>(h)] = g;
    int k = 3 * g;
    if (k < 9) k = 9;
    if (k > per[static_cast<std::size_t>(h)].n) k = per[static_cast<std::size_t>(h)].n;
    kEff[static_cast<std::size_t>(h)] = k;
    gmax = std::max(gmax, g);
  }
}

std::vector<double> lidarReference(const std::vector<double>& alt,
                                   const std::vector<std::vector<double>>& ratios,
                                   const std::vector<Solutions>& per,
                                   const std::vector<int>& kEff, int nAlt,
                                   int nl) {
  int maxK = 1;
  for (int k : kEff) maxK = std::max(maxK, k);
  std::vector<double> est(static_cast<std::size_t>(nAlt * nl),
                          std::numeric_limits<double>::quiet_NaN());
  std::vector<double> pool(static_cast<std::size_t>(std::max(maxK, nAlt)));
  for (int h = 0; h < nAlt; ++h) {
    const int k = kEff[static_cast<std::size_t>(h)];
    for (int li = 0; li < nl; ++li) {
      for (int t = 0; t < k; ++t)
        pool[static_cast<std::size_t>(t)] =
            ratios[static_cast<std::size_t>(h)]
                  [static_cast<std::size_t>(per[static_cast<std::size_t>(h)]
                                                .sol[static_cast<std::size_t>(t)]
                                                .id * nl + li)];
      est[static_cast<std::size_t>(h * nl + li)] =
          nanmedian(std::vector<double>(pool.begin(), pool.begin() + k));
    }
  }
  std::vector<double> ref = smoothRefProfile(alt, est, nAlt, nl);
  for (int li = 0; li < nl; ++li) {
    std::vector<double> col(static_cast<std::size_t>(nAlt));
    for (int h = 0; h < nAlt; ++h)
      col[static_cast<std::size_t>(h)] = ref[static_cast<std::size_t>(h * nl + li)];
    const double fill = nanmedian(col);
    if (isFinite(fill))
      for (int h = 0; h < nAlt; ++h)
        if (!isFinite(ref[static_cast<std::size_t>(h * nl + li)]))
          ref[static_cast<std::size_t>(h * nl + li)] = fill;
  }
  return ref;
}

std::vector<double> lidarScore(const Solutions& per,
                               const std::vector<double>& ratios,
                               const std::vector<double>& refRow,
                               const std::vector<double>& penalty, int nl,
                               double w) {
  std::vector<double> score(static_cast<std::size_t>(per.n), 0.0);
  for (int t = 0; t < per.n; ++t) {
    const Solution& s = per.sol[static_cast<std::size_t>(t)];
    double sum = 0.0;
    int cnt = 0;
    for (int li = 0; li < nl; ++li) {
      const double sv = ratios[static_cast<std::size_t>(s.id * nl + li)];
      const double d = std::abs(std::log(npMaxFloor(sv)) -
                                std::log(npMaxFloor(refRow[static_cast<std::size_t>(li)])));
      if (isFinite(d)) {
        sum += d;
        ++cnt;
      }
    }
    const double dev = cnt > 0 ? sum / cnt : 0.0;
    score[static_cast<std::size_t>(t)] = s.err + w * dev;
    if (s.id >= 0 && s.id < static_cast<int>(penalty.size()))
      score[static_cast<std::size_t>(t)] += penalty[static_cast<std::size_t>(s.id)];
  }
  return score;
}

void applyLidarConstraint(const Args& a, std::vector<Solutions>& per,
                          const std::vector<double>& alt, int nl, double w,
                          int maxIter,
                          const std::vector<std::vector<double>>& ratios,
                          const std::vector<std::vector<double>>& pen) {
  const int nAlt = static_cast<int>(per.size());
  std::vector<int> gEff, kEff;
  int gmax = 1;
  lidarEffCounts(a, per, gEff, kEff, gmax);
  std::vector<int> prev(static_cast<std::size_t>(nAlt * gmax), 0);
  bool havePrev = false;
  const int iter = std::max(maxIter, 1);
  for (int it = 0; it < iter; ++it) {
    const std::vector<double> ref = lidarReference(alt, ratios, per, kEff, nAlt, nl);
    for (int h = 0; h < nAlt; ++h) {
      std::vector<double> penalty;
      if (h < static_cast<int>(pen.size())) penalty = pen[static_cast<std::size_t>(h)];
      const std::vector<double> row(
          ref.begin() + static_cast<std::ptrdiff_t>(h * nl),
          ref.begin() + static_cast<std::ptrdiff_t>((h + 1) * nl));
      const std::vector<double> score =
          lidarScore(per[static_cast<std::size_t>(h)], ratios[static_cast<std::size_t>(h)],
                     row, penalty, nl, w);
      reorderByScore(per[static_cast<std::size_t>(h)], score);
    }
    bool changed = !havePrev;
    int off = 0;
    for (int h = 0; h < nAlt; ++h) {
      if (havePrev &&
          !topIDsEqual(per[static_cast<std::size_t>(h)], gEff[static_cast<std::size_t>(h)],
                       prev, off))
        changed = true;
      off += gmax;
    }
    if (!changed) break;
    off = 0;
    for (int h = 0; h < nAlt; ++h) {
      storeTopIDs(per[static_cast<std::size_t>(h)], gEff[static_cast<std::size_t>(h)],
                  prev, off);
      off += gmax;
    }
    havePrev = true;
  }
}

void writeText(const std::string& path, const std::string& text) {
  std::ofstream out(path, std::ios::binary);
  if (!out) throw std::runtime_error("failed to open file for writing: " + path);
  out << text;
}

void appendText(const std::string& path, const std::string& text) {
  std::ofstream out(path, std::ios::app | std::ios::binary);
  if (!out) throw std::runtime_error("failed to open file for writing: " + path);
  out << text;
}

std::string join(const std::vector<std::string>& v, const char* sep) {
  std::string out;
  for (std::size_t i = 0; i < v.size(); ++i) {
    if (i) out += sep;
    out += v[i];
  }
  return out;
}

struct Metrics {
  std::vector<double> err, V, Vc, Vf, rmf, rmc, rmo, reff, Nc, sgf, sgc, sgo,
      mRe, mIm;
  std::vector<double> S;  // nl * nAlt
  std::vector<std::vector<double>> dpol, dpolMeas;
  std::vector<double> dpolWl, dpolMeasWl;
  std::vector<double> sfNumMean, sfNumLow, sfNumHigh, sfVolMean, sfVolLow,
      sfVolHigh;
  int nAlt = 0, nl = 0;
};

Metrics newMetrics(const BatchInput& b, const DepolSet& ds, int nl,
                   const MixtureData* mix) {
  Metrics m;
  m.nAlt = b.nAlt;
  m.nl = nl;
  m.err.assign(static_cast<std::size_t>(b.nAlt), std::numeric_limits<double>::quiet_NaN());
  m.V = m.Vc = m.Vf = m.rmf = m.rmc = m.rmo = m.reff = m.Nc = m.sgf = m.sgc =
      m.sgo = m.mRe = m.mIm = m.err;
  m.S.assign(static_cast<std::size_t>(b.nAlt * std::max(nl, 1)),
             std::numeric_limits<double>::quiet_NaN());
  if (depolSetAvailable(&ds)) {
    m.dpolWl = ds.wl;
    m.dpol.assign(ds.wl.size(), m.err);
  }
  if (b.ndep > 0) {
    m.dpolMeasWl = b.depWl;
    m.dpolMeas.assign(static_cast<std::size_t>(b.ndep), m.err);
    for (int k = 0; k < b.ndep; ++k)
      for (int h = 0; h < b.nAlt; ++h)
        m.dpolMeas[static_cast<std::size_t>(k)][static_cast<std::size_t>(h)] =
            b.dep[static_cast<std::size_t>(h * b.ndep + k)];
  }
  if (mix != nullptr) {
    m.sfNumMean = m.sfNumLow = m.sfNumHigh = m.sfVolMean = m.sfVolLow =
        m.sfVolHigh = m.err;
  }
  return m;
}

std::string batchOutDir(const Args& a) {
  if (!a.batchOutDir.empty()) return a.batchOutDir;
  if (!a.outDir.empty()) return a.outDir;
  std::error_code ec;
  const fs::path p = fs::absolute(a.batch, ec);
  if (ec) return fs::path(a.batch).parent_path().string();
  return p.parent_path().string();
}

void writeBatchHeaders(const std::string& outDir, const BatchInput& b,
                       const DepolSet& ds, const std::vector<CommonWl>& common,
                       bool writeLidar, const MixtureData* mix) {
  writeText((fs::path(outDir) / "moments.txt").string(),
            "# H  Vf  Vc  V  rmf  rmc  rm  reff  N  sigma_f  sigma_c  sigma\n"
            "# V - um3/cm3; rm/reff - um; N - cm^-3; sigma - dimensionless.\n");
  writeText((fs::path(outDir) / "refractive.txt").string(), "# H  Re(m)  Im(m)\n");
  {
    std::vector<std::string> names;
    for (const auto& ch : b.ch) names.push_back(ch.name);
    writeText((fs::path(outDir) / "errors.txt").string(),
              "# H  " + join(names, "  ") +
                  "  Err\n# relative errors |g_fit-g1|/g1 (Err = mean)\n");
  }
  {
    std::string h = "# H";
    for (double wl : ds.wl) h += "  delta_l_" + formatG6(wl * 1e3);
    for (double wl : b.depWl) h += "  delta_l_meas_" + formatG6(wl * 1e3);
    h += "\n# linear depolarization at 180 deg, % (delta_l = "
         "(S11-S22)/(S11+S22)*100)\n";
    if (!depolSetAvailable(&ds))
      h += "# nan: tables have no valid S11/S22 columns\n";
    writeText((fs::path(outDir) / "delpol.txt").string(), h);
  }
  if (writeLidar) {
    std::string h = "# H  ";
    for (std::size_t k = 0; k < common.size(); ++k) {
      if (k) h += "  ";
      h += "S_" + formatG6(common[k].wl * 1e3);
    }
    h += "\n# retrieved lidar ratio S = alpha/beta at common wavelengths\n";
    writeText((fs::path(outDir) / "lidar_ratios.txt").string(), h);
  }
  if (mix != nullptr) {
    writeText((fs::path(outDir) / "sphere_fraction.txt").string(),
              "# H  sf_num_mean  sf_num_low  sf_num_high  sf_vol_mean  "
              "sf_vol_low  sf_vol_high\n# sphere fraction in the mixture "
              "sphere+" +
                  mix->nonType +
                  ": num - by concentration, vol - by volume\n");
  }
}

void writeSpectrumFile(const std::string& outDir, double h, const Spectra& sp) {
  std::ostringstream sb;
  sb << "# altitude H = " << formatG6(h) << " m\n";
  sb << "# alpha [1/m], beta [1/(m sr)], lidar_ratio [sr], delta_l [%]\n";
  sb << "# measured:";
  auto writeMeas = [&](const char* prefix, const std::vector<WlPoint>& pts) {
    for (const auto& p : pts)
      sb << ' ' << prefix << formatG6(p.wlNm) << '=' << formatG6(p.value);
  };
  if (sp.alpha) writeMeas("a", sp.alpha->meas);
  if (sp.beta) writeMeas("b", sp.beta->meas);
  if (sp.lidar) writeMeas("S", sp.lidar->meas);
  if (sp.delta) writeMeas("dep", sp.delta->meas);
  sb << "\n# lambda_nm alpha_mean alpha_low alpha_high beta_mean beta_low "
        "beta_high delta_mean delta_low delta_high lidar_mean lidar_low "
        "lidar_high\n";
  auto val = [](const std::optional<SpectrumSet>& s, std::size_t i) {
    return s && i < s->mean.size() ? s->mean[i]
                                   : std::numeric_limits<double>::quiet_NaN();
  };
  auto lo = [](const std::optional<SpectrumSet>& s, std::size_t i) {
    return s && i < s->low.size() ? s->low[i]
                                  : std::numeric_limits<double>::quiet_NaN();
  };
  auto hi = [](const std::optional<SpectrumSet>& s, std::size_t i) {
    return s && i < s->high.size() ? s->high[i]
                                   : std::numeric_limits<double>::quiet_NaN();
  };
  for (std::size_t i = 0; i < sp.wlNm.size(); ++i) {
    sb << formatG6(sp.wlNm[i]) << "  " << formatG6(val(sp.alpha, i)) << "  "
       << formatG6(lo(sp.alpha, i)) << "  " << formatG6(hi(sp.alpha, i)) << "  "
       << formatG6(val(sp.beta, i)) << "  " << formatG6(lo(sp.beta, i)) << "  "
       << formatG6(hi(sp.beta, i)) << "  " << formatG6(val(sp.delta, i)) << "  "
       << formatG6(lo(sp.delta, i)) << "  " << formatG6(hi(sp.delta, i)) << "  "
       << formatG6(val(sp.lidar, i)) << "  " << formatG6(lo(sp.lidar, i)) << "  "
       << formatG6(hi(sp.lidar, i)) << '\n';
  }
  writeText((fs::path(outDir) / ("spectrum_" + formatG6(h) + ".txt")).string(),
            sb.str());
}

// Writes dist_<h>.txt and appends the summary rows; returns the mean error.
double writeProfileFile(const std::string& outDir, double h, const BatchInput& b,
                        const std::vector<double>& g1, int rawCount,
                        const Profile& p, const std::vector<double>& calcWl,
                        const std::vector<double>& calcVals,
                        const std::vector<double>& measVals) {
  std::ostringstream sb;
  sb << "# altitude H = " << formatG6(h) << " m\n";
  if (b.thinWindow > 0)
    sb << "# altitude averaging: window " << formatG6(b.thinWindow) << " m, "
       << rawCount << " input rows\n";
  sb << "# input data (beta [1/(m sr)], alpha [1/m]):";
  for (int j = 0; j < b.nch; ++j)
    sb << ' ' << b.ch[static_cast<std::size_t>(j)].name << '='
       << formatG6(g1[static_cast<std::size_t>(j)]);
  sb << "\n# r, um  dV/dln r, um3/cm3  V, um3/cm3";
  for (double wl : calcWl) sb << "  depol_calc_" << formatG6(wl * 1e3);
  for (double wl : b.depWl) sb << "  depol_meas_" << formatG6(wl * 1e3);
  sb << "  n_low  n_high\n";
  sb << "# V - cumulative volume (monotone)\n";
  sb << "# depol - linear depolarization, % (nan if no S11/S22 or "
        "measurement)\n";
  sb << "# n_low/n_high - min/max over the best solutions, before smoothing\n";
  for (int i = 0; i < p.nr; ++i) {
    const double nv = p.nAvg[static_cast<std::size_t>(i)] / kCm3PerM3;
    if (!isFinite(nv)) continue;
    const double vv = i < static_cast<int>(p.vCum.size())
                          ? p.vCum[static_cast<std::size_t>(i)] / kCm3PerM3
                          : std::numeric_limits<double>::quiet_NaN();
    sb << formatG6(p.rGrid[static_cast<std::size_t>(i)]) << "  " << formatG6(nv)
       << "  " << formatG6(vv);
    for (double v : calcVals) sb << "  " << formatG6(v);
    for (double v : measVals) sb << "  " << formatG6(v);
    const double lowv =
        i < static_cast<int>(p.nLow.size())
            ? p.nLow[static_cast<std::size_t>(i)] / kCm3PerM3
            : std::numeric_limits<double>::quiet_NaN();
    const double highv =
        i < static_cast<int>(p.nHigh.size())
            ? p.nHigh[static_cast<std::size_t>(i)] / kCm3PerM3
            : std::numeric_limits<double>::quiet_NaN();
    sb << "  " << formatG6(lowv) << "  " << formatG6(highv) << '\n';
  }
  writeText((fs::path(outDir) / ("dist_" + formatG6(h) + ".txt")).string(),
            sb.str());

  std::ostringstream mf;
  mf << formatG6(h) << "  " << formatG6(p.modes.fine.V / kCm3PerM3) << "  "
     << formatG6(p.modes.coarse.V / kCm3PerM3) << "  "
     << formatG6(p.moments.VolConcUm3PerCm3) << "  "
     << formatG6(p.modes.fine.Rm) << "  " << formatG6(p.modes.coarse.Rm) << "  "
     << formatG6(p.modes.overall.Rm) << "  " << formatG6(p.moments.REffUm)
     << "  " << formatG6(p.moments.NCm3) << "  "
     << formatG6(p.modes.fine.Sigma) << "  "
     << formatG6(p.modes.coarse.Sigma) << "  "
     << formatG6(p.modes.overall.Sigma) << '\n';
  appendText((fs::path(outDir) / "moments.txt").string(), mf.str());

  std::ostringstream rf;
  rf << formatG6(h) << "  " << formatG6(p.mRe) << "  " << formatG6(p.mIm)
     << '\n';
  appendText((fs::path(outDir) / "refractive.txt").string(), rf.str());

  std::ostringstream ef;
  ef << formatG6(h);
  double errSum = 0.0;
  for (int j = 0; j < b.nch; ++j) {
    const double rel =
        std::abs(p.gFit[static_cast<std::size_t>(j)] -
                 g1[static_cast<std::size_t>(j)]) /
        g1[static_cast<std::size_t>(j)];
    ef << "  " << formatG6(rel);
    errSum += rel;
  }
  errSum /= b.nch;
  ef << "  " << formatG6(errSum) << '\n';
  appendText((fs::path(outDir) / "errors.txt").string(), ef.str());
  return errSum;
}

struct BatchDepol {
  const BatchInput* b = nullptr;
  std::optional<DepolProj> proj;
  std::vector<int> cols;
  double w = 0.0;
  DepolMode mode = DepolMode::Func;

  std::vector<double> targets(int h) const {
    std::vector<double> out(cols.size());
    for (std::size_t k = 0; k < cols.size(); ++k)
      out[k] = b->dep[static_cast<std::size_t>(h * b->ndep + cols[k])];
    return out;
  }
  std::optional<DepolCons> cons(int h) const {
    if (!proj || mode != DepolMode::Func || !(w > 0)) return std::nullopt;
    DepolCons dc;
    dc.proj = &*proj;
    dc.w = w;
    dc.targets = targets(h);
    return dc;
  }
};

}  // namespace

BatchInput parseBatchTxt(const std::string& path) {
  std::ifstream in(path, std::ios::binary);
  if (!in) throw std::runtime_error("failed to open file: " + path);
  std::ostringstream ss;
  ss << in.rdbuf();
  return parseBatchText(ss.str(), path);
}

BatchInput parseBatchText(const std::string& text, const std::string& disp) {
  std::istringstream in(text);
  BatchInput b;
  std::vector<ColSpec> specs;
  bool haveHeader = false, haveRow = false;
  std::string line;
  while (std::getline(in, line)) {
    const std::string s = trim(line);
    if (s.empty() || s[0] == '#') continue;
    const std::vector<std::string> toks = fields(s);
    if (toks.empty()) continue;
    if (!haveHeader) {
      std::string low = toks[0];
      std::transform(low.begin(), low.end(), low.begin(),
                     [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
      if (low != "altitude" && low != "alt" && low != "h")
        throw std::runtime_error("first header field must be 'Altitude', got '" +
                                 toks[0] + "'");
      for (std::size_t i = 1; i < toks.size(); ++i) {
        ColSpec spec;
        if (!parseBatchColumnName(toks[i], spec))
          throw std::runtime_error(
              "unknown column name '" + toks[i] +
              "' (expected b<nm>, a<nm> or dep<nm>)");
        if (spec.dep) {
          for (const ColSpec& prev : specs)
            if (prev.dep && prev.wlUm == spec.wlUm)
              throw std::runtime_error("duplicate depolarization column '" +
                                       toks[i] + "'");
          b.depWl.push_back(spec.wlUm);
        } else {
          b.ch.push_back({spec.kind, spec.wlUm, spec.name});
        }
        specs.push_back(spec);
      }
      b.nch = static_cast<int>(b.ch.size());
      b.ndep = static_cast<int>(b.depWl.size());
      if (b.nch <= 0)
        throw std::runtime_error("no channels in header (expected b/a<nm>)");
      haveHeader = true;
      continue;
    }
    if (toks.size() != specs.size() + 1)
      throw std::runtime_error("expected " + std::to_string(specs.size()) +
                               " values per row, got " +
                               std::to_string(toks.size() - 1) + ": '" + s + "'");
    double hv = 0.0;
    if (!parseDouble(toks[0], hv))
      throw std::runtime_error("failed to parse line '" + s + "'");
    b.alt.push_back(hv);
    for (std::size_t i = 0; i < specs.size(); ++i) {
      double v = 0.0;
      if (!parseDouble(toks[i + 1], v))
        throw std::runtime_error("failed to parse line '" + s + "'");
      if (specs[i].dep)
        b.dep.push_back(v);
      else
        b.data.push_back(v);
    }
    haveRow = true;
  }
  if (!haveHeader) throw std::runtime_error("file " + disp + " is empty");
  if (!haveRow)
    throw std::runtime_error("no altitude rows in file " + disp);
  b.nAlt = static_cast<int>(b.alt.size());
  return b;
}

std::string batchText(const BatchInput& b) {
  std::ostringstream o;
  o << "Altitude";
  for (const BatchChannel& ch : b.ch) {
    if (!ch.name.empty()) {
      o << ' ' << ch.name;
    } else {
      o << ' ' << (ch.kind == ChKind::Beta ? 'b' : 'a')
        << formatG6(ch.wlUm * 1e3);
    }
  }
  for (double wl : b.depWl) o << " dep" << formatG6(wl * 1e3);
  o << '\n';
  for (int i = 0; i < b.nAlt; ++i) {
    o << formatG6(b.alt[static_cast<std::size_t>(i)]);
    for (int j = 0; j < b.nch; ++j)
      o << ' '
        << formatG6(b.data[static_cast<std::size_t>(i * b.nch + j)]);
    for (int j = 0; j < b.ndep; ++j)
      o << ' '
        << formatG6(b.dep[static_cast<std::size_t>(i * b.ndep + j)]);
    o << '\n';
  }
  return o.str();
}

BatchInput thinBatchAltitudes(const BatchInput& b, double w, Console& c) {
  if (!isFinite(w) || !(w > 0))
    throw std::runtime_error("altitude thinning window must be a finite number > 0");
  if (b.nAlt == 0) throw std::runtime_error("no altitude rows to thin");
  double hmin = b.alt[0], hmax = b.alt[0];
  for (double h : b.alt) {
    if (!isFinite(h)) throw std::runtime_error("altitude values must be finite");
    hmin = std::min(hmin, h);
    hmax = std::max(hmax, h);
  }
  const double span = hmax - hmin;
  int nWin = 1;
  if (span > 0) {
    const double nf = std::ceil(span / w);
    if (nf > 1e7)
      throw std::runtime_error("too many altitude windows; increase --batch-thin");
    nWin = static_cast<int>(nf);
  }
  struct Acc {
    int rows = 0;
    std::vector<double> sum, depSum;
    std::vector<int> cnt, depCnt;
  };
  std::map<int, Acc> bins;
  for (int i = 0; i < b.nAlt; ++i) {
    const double h = b.alt[static_cast<std::size_t>(i)];
    int k = span > 0 ? static_cast<int>(std::floor((h - hmin) / w)) : 0;
    if (k < 0) k = 0;
    if (k >= nWin) k = nWin - 1;
    auto& a = bins[k];
    if (a.sum.empty()) {
      a.sum.assign(static_cast<std::size_t>(b.nch), 0.0);
      a.cnt.assign(static_cast<std::size_t>(b.nch), 0);
      a.depSum.assign(static_cast<std::size_t>(b.ndep), 0.0);
      a.depCnt.assign(static_cast<std::size_t>(b.ndep), 0);
    }
    ++a.rows;
    for (int j = 0; j < b.nch; ++j) {
      const double v = b.data[static_cast<std::size_t>(i * b.nch + j)];
      if (isFinite(v)) {
        a.sum[static_cast<std::size_t>(j)] += v;
        ++a.cnt[static_cast<std::size_t>(j)];
      }
    }
    for (int j = 0; j < b.ndep; ++j) {
      const double v = b.dep[static_cast<std::size_t>(i * b.ndep + j)];
      if (isFinite(v)) {
        a.depSum[static_cast<std::size_t>(j)] += v;
        ++a.depCnt[static_cast<std::size_t>(j)];
      }
    }
  }

  BatchInput out;
  out.ch = b.ch;
  out.nch = b.nch;
  out.depWl = b.depWl;
  out.ndep = b.ndep;
  out.thinWindow = w;
  int skipped = 0;
  for (const auto& [k, a] : bins) {
    double lo = hmin + k * w;
    double hi = lo + w;
    if (hi > hmax) hi = hmax;
    if (!(hi > lo)) hi = hmax;
    std::vector<double> vals(static_cast<std::size_t>(b.nch), 0.0);
    bool valid = true;
    for (int j = 0; j < b.nch; ++j) {
      if (a.cnt[static_cast<std::size_t>(j)] == 0) {
        valid = false;
        break;
      }
      vals[static_cast<std::size_t>(j)] =
          a.sum[static_cast<std::size_t>(j)] / a.cnt[static_cast<std::size_t>(j)];
      if (!(vals[static_cast<std::size_t>(j)] > 0)) {
        valid = false;
        break;
      }
    }
    if (!valid) {
      ++skipped;
      continue;
    }
    out.alt.push_back((lo + hi) / 2);
    out.data.insert(out.data.end(), vals.begin(), vals.end());
    for (int j = 0; j < b.ndep; ++j) {
      const double v = a.depCnt[static_cast<std::size_t>(j)] > 0
                           ? a.depSum[static_cast<std::size_t>(j)] /
                                 a.depCnt[static_cast<std::size_t>(j)]
                           : std::numeric_limits<double>::quiet_NaN();
      out.dep.push_back(v);
    }
    out.thinCounts.push_back(a.rows);
  }
  if (out.alt.empty())
    throw std::runtime_error("altitude thinning left no valid windows");
  out.nAlt = static_cast<int>(out.alt.size());
  c.printf("altitude thinning: window %g m, H = %g..%g m\n", w, hmin, hmax);
  c.printf("  %d input rows -> %d averaged profiles; skipped %d invalid "
           "windows\n",
           b.nAlt, out.nAlt, skipped);
  return out;
}

std::vector<CommonWl> commonWavelengths(const BatchInput& b) {
  std::vector<double> wls;
  std::vector<int> ibs, ias;
  for (int j = 0; j < b.nch; ++j) {
    const double wl = b.ch[static_cast<std::size_t>(j)].wlUm;
    int k = -1;
    for (std::size_t i = 0; i < wls.size(); ++i)
      if (wls[i] == wl) {
        k = static_cast<int>(i);
        break;
      }
    if (k < 0) {
      k = static_cast<int>(wls.size());
      wls.push_back(wl);
      ibs.push_back(-1);
      ias.push_back(-1);
    }
    if (b.ch[static_cast<std::size_t>(j)].kind == ChKind::Beta)
      ibs[static_cast<std::size_t>(k)] = j;
    else
      ias[static_cast<std::size_t>(k)] = j;
  }
  std::vector<CommonWl> out;
  for (std::size_t i = 0; i < wls.size(); ++i)
    if (ibs[i] >= 0 && ias[i] >= 0) out.push_back({wls[i], ibs[i], ias[i]});
  std::stable_sort(out.begin(), out.end(), [](const CommonWl& a, const CommonWl& b) {
    return compareFloats(a.wl, b.wl) < 0;
  });
  return out;
}

double lidarRatioValue(const std::vector<double>& gFit,
                       const std::vector<CommonWl>& common, int k) {
  const double b = gFit[static_cast<std::size_t>(common[static_cast<std::size_t>(k)].ib)];
  const double a = gFit[static_cast<std::size_t>(common[static_cast<std::size_t>(k)].ia)];
  if (b > 0 && a > 0) return a / b;
  return std::numeric_limits<double>::quiet_NaN();
}

namespace {

void emitProfile(const Args& a, const std::string& outDir, double h,
                 const BatchInput& b, const std::vector<Channel>& solveCh,
                 const std::vector<double>& g1, const Solutions& sols,
                 const std::vector<KTable>& kts,
                 const std::vector<double>& mre,
                 const std::vector<double>& mim,
                 const std::vector<Geom>& geom, double r1Max,
                 const std::vector<CommonWl>& common, int nl, bool writeLidar,
                 Metrics& met, int hi, const DepolSet& ds, TableSource& src,
                 const MixtureData* mix,
                 std::vector<ReportFigure>* reportFigures, BatchResult* out,
                 Console& c) {
  (void)mre;
  (void)mim;
  std::vector<double> measVals;
  if (b.ndep > 0)
    for (int k = 0; k < b.ndep; ++k)
      measVals.push_back(b.dep[static_cast<std::size_t>(hi * b.ndep + k)]);
  const Profile prof = profileFinalize(a, solveCh, kts, sols, geom, a.r0Min,
                                       r1Max, g1, &ds, &src, mix, &b.depWl,
                                       &measVals, &c);

  std::vector<double> calcWl = ds.wl;
  std::vector<double> calcVals(calcWl.size(),
                               std::numeric_limits<double>::quiet_NaN());
  for (std::size_t i = 0; i < calcWl.size(); ++i) {
    const int j = depolWlIndex(prof.deltaLwl, calcWl[i]);
    if (j >= 0 && j < static_cast<int>(prof.deltaL.size()))
      calcVals[i] = prof.deltaL[static_cast<std::size_t>(j)];
  }
  for (std::size_t i = 0; i < met.dpol.size() && i < calcVals.size(); ++i)
    if (hi >= 0 && hi < static_cast<int>(met.dpol[i].size()))
      met.dpol[i][static_cast<std::size_t>(hi)] = calcVals[i];
  const int rawCount =
      (b.thinWindow > 0 && hi < static_cast<int>(b.thinCounts.size()))
          ? b.thinCounts[static_cast<std::size_t>(hi)]
          : 0;
  const double errSum = writeProfileFile(outDir, h, b, g1, rawCount, prof,
                                         calcWl, calcVals, measVals);

  if (!ds.wl.empty()) {
    std::ostringstream fd;
    fd << formatG6(h);
    for (std::size_t i = 0; i < ds.wl.size(); ++i) {
      const double v = i < prof.deltaL.size()
                           ? prof.deltaL[i]
                           : std::numeric_limits<double>::quiet_NaN();
      fd << "  " << formatG6(v);
    }
    for (int k = 0; k < b.ndep; ++k)
      fd << "  " << formatG6(b.dep[static_cast<std::size_t>(hi * b.ndep + k)]);
    fd << '\n';
    appendText((fs::path(outDir) / "delpol.txt").string(), fd.str());
  }

  met.err[static_cast<std::size_t>(hi)] = errSum;
  met.V[static_cast<std::size_t>(hi)] = prof.moments.VolConcUm3PerCm3;
  met.Vc[static_cast<std::size_t>(hi)] = prof.modes.coarse.V / kCm3PerM3;
  met.Vf[static_cast<std::size_t>(hi)] = prof.modes.fine.V / kCm3PerM3;
  met.rmf[static_cast<std::size_t>(hi)] = prof.modes.fine.Rm;
  met.rmc[static_cast<std::size_t>(hi)] = prof.modes.coarse.Rm;
  met.rmo[static_cast<std::size_t>(hi)] = prof.modes.overall.Rm;
  met.reff[static_cast<std::size_t>(hi)] = prof.moments.REffUm;
  met.Nc[static_cast<std::size_t>(hi)] = prof.moments.NCm3;
  met.sgf[static_cast<std::size_t>(hi)] = prof.modes.fine.Sigma;
  met.sgc[static_cast<std::size_t>(hi)] = prof.modes.coarse.Sigma;
  met.sgo[static_cast<std::size_t>(hi)] = prof.modes.overall.Sigma;
  met.mRe[static_cast<std::size_t>(hi)] = prof.mRe;
  met.mIm[static_cast<std::size_t>(hi)] = prof.mIm;
  for (int k = 0; k < nl && met.nl > 0; ++k)
    met.S[static_cast<std::size_t>(k * met.nAlt + hi)] =
        lidarRatioValue(prof.gFit, common, k);
  if (mix != nullptr && met.sfVolMean.size() == static_cast<std::size_t>(b.nAlt)) {
    met.sfNumMean[static_cast<std::size_t>(hi)] = prof.sfracNum;
    met.sfNumLow[static_cast<std::size_t>(hi)] = prof.sfracNumLow;
    met.sfNumHigh[static_cast<std::size_t>(hi)] = prof.sfracNumHigh;
    met.sfVolMean[static_cast<std::size_t>(hi)] = prof.sfracVol;
    met.sfVolLow[static_cast<std::size_t>(hi)] = prof.sfracVolLow;
    met.sfVolHigh[static_cast<std::size_t>(hi)] = prof.sfracVolHigh;
  }
  if (mix != nullptr) {
    std::ostringstream fsf;
    fsf << formatG6(h) << "  " << formatG6(prof.sfracNum) << "  "
        << formatG6(prof.sfracNumLow) << "  " << formatG6(prof.sfracNumHigh)
        << "  " << formatG6(prof.sfracVol) << "  "
        << formatG6(prof.sfracVolLow) << "  " << formatG6(prof.sfracVolHigh)
        << '\n';
    appendText((fs::path(outDir) / "sphere_fraction.txt").string(), fsf.str());
  }

  const std::string ext = plotFormatExt(a.plotFormat);
  const std::string profilePath =
      (fs::path(outDir) / ("plot_" + formatG6(h) + "." + ext)).string();
  const std::string spectrumPath =
      (fs::path(outDir) / ("spectrum_" + formatG6(h) + "." + ext)).string();
  if (!a.noPlot) {
    PlotOptions po;
    po.format = a.plotFormat;
    po.dpi = a.plotDpi;
    po.fontSize = a.plotFontSize;
    po.bestLimit = a.plotBestLimit;
    po.keepFiles = a.keepPlotTmp;
    po.backend = (a.plotting == "internal") ? PlotBackend::Internal
                                            : PlotBackend::Gnuplot;
    po.con = &c;
    if (plotProfile(po, profilePath, prof.rGrid, prof.nAvg, prof.nLow,
                    prof.nHigh, prof.vCum, prof.nBest, prof.nBestCount,
                    solveCh, g1, prof.gFit, h) &&
        reportFigures != nullptr) {
      reportFigures->push_back(
          {profilePath, "H = " + formatG6(h) +
                            " м — распределение dV/dln r, V(r) и "
                            "коэффициенты"});
    }
    if (prof.spectra &&
        plotSpectraPanels(po, spectrumPath, *prof.spectra, h) &&
        reportFigures != nullptr) {
      reportFigures->push_back(
          {spectrumPath, "H = " + formatG6(h) +
                             " м — спектры α(λ), β(λ), S(λ), δ_l(λ)"});
    }
  }

  if (prof.spectra) writeSpectrumFile(outDir, h, *prof.spectra);

  std::string sStr;
  if (writeLidar) {
    std::ostringstream fl;
    fl << formatG6(h);
    for (int k = 0; k < nl; ++k) fl << "  " << formatG6(lidarRatioValue(prof.gFit, common, k));
    fl << '\n';
    appendText((fs::path(outDir) / "lidar_ratios.txt").string(), fl.str());
    std::ostringstream acc;
    acc << "  S = ";
    for (int k = 0; k < nl; ++k) {
      if (k) acc << ", ";
      const double v = lidarRatioValue(prof.gFit, common, k);
      acc << (isFinite(v) ? formatG6(v) : "nan");
    }
    sStr = acc.str();
  }
  std::string dStr;
  if (!prof.deltaL.empty()) {
    std::ostringstream acc;
    acc << "  delta_l = ";
    for (std::size_t i = 0; i < prof.deltaL.size(); ++i) {
      if (i) acc << "/";
      acc << (isFinite(prof.deltaL[i]) ? formatG6(prof.deltaL[i]) : "nan");
    }
    acc << " %";
    dStr = acc.str();
  }
  c.printf("  altitude %s m: <m> = %.3f%+.3fj, N = %.3g cm^-3%s%s\n",
           formatG6(h).c_str(), prof.mRe, prof.mIm, prof.moments.NCm3,
           sStr.c_str(), dStr.c_str());

  if (out != nullptr) {
    BatchProfileResult bp;
    bp.alt = h;
    bp.g1 = g1;
    bp.rawCount = rawCount;
    bp.profile = prof;
    bp.calcWl = calcWl;
    bp.calcVals = calcVals;
    bp.measVals = measVals;
    out->profiles.push_back(std::move(bp));
  }
}

bool anyFinite(const std::vector<std::vector<double>>& vals) {
  for (const auto& s : vals)
    for (double v : s)
      if (isFinite(v)) return true;
  return false;
}

double reportAt(const std::vector<double>& v, int i) {
  return i >= 0 && i < static_cast<int>(v.size())
             ? v[static_cast<std::size_t>(i)]
             : std::numeric_limits<double>::quiet_NaN();
}

// Tables of the batch report: microphysics/optics, log-normal modes and
// linear depolarization (the latter only when finite values exist).
std::vector<ReportTable> batchReportTables(const BatchInput& b,
                                           const Metrics& met) {
  std::vector<ReportTable> tables;
  ReportTable micro;
  micro.title =
      "Микрофизика и оптика по высотам (V — µm³/cm³; r — µm; N — cm⁻³; "
      "Err — %)";
  micro.headers = {"H, м", "V", "Vc", "Vf", "N", "reff", "Re(m)",
                   "Im(m)", "Err"};
  const bool withSfrac =
      static_cast<int>(met.sfVolMean.size()) == b.nAlt && b.nAlt > 0;
  if (withSfrac) micro.headers.push_back("sfrac (объём)");

  ReportTable modes;
  modes.title = "Параметры логнормальных мод";
  modes.headers = {"H, м", "rmf", "rmc", "rm", "σf", "σc", "σ"};

  for (int i = 0; i < b.nAlt; ++i) {
    std::vector<std::string> row = {
        formatG6(b.alt[static_cast<std::size_t>(i)]),
        reportNum(reportAt(met.V, i)),
        reportNum(reportAt(met.Vc, i)),
        reportNum(reportAt(met.Vf, i)),
        reportNum(reportAt(met.Nc, i)),
        reportNum(reportAt(met.reff, i)),
        reportNum(reportAt(met.mRe, i)),
        reportNum(reportAt(met.mIm, i)),
        reportNum(reportAt(met.err, i) * 100.0),
    };
    if (withSfrac) row.push_back(reportNum(reportAt(met.sfVolMean, i)));
    micro.rows.push_back(row);
    modes.rows.push_back({
        formatG6(b.alt[static_cast<std::size_t>(i)]),
        reportNum(reportAt(met.rmf, i)),
        reportNum(reportAt(met.rmc, i)),
        reportNum(reportAt(met.rmo, i)),
        reportNum(reportAt(met.sgf, i)),
        reportNum(reportAt(met.sgc, i)),
        reportNum(reportAt(met.sgo, i)),
    });
  }
  tables.push_back(micro);
  tables.push_back(modes);

  if (!anyFinite(met.dpol) && !anyFinite(met.dpolMeas)) return tables;

  ReportTable dep;
  dep.title = "Линейная деполяризация δ_l, %";
  dep.headers.push_back("H, м");
  for (double wl : met.dpolWl)
    dep.headers.push_back("δ_l(" + formatG6(wl * 1e3) + ")");
  for (double wl : met.dpolMeasWl)
    dep.headers.push_back("δ_l^meas(" + formatG6(wl * 1e3) + ")");
  for (int i = 0; i < b.nAlt; ++i) {
    std::vector<std::string> row;
    row.push_back(formatG6(b.alt[static_cast<std::size_t>(i)]));
    for (const auto& v : met.dpol) row.push_back(reportNum(reportAt(v, i)));
    for (const auto& v : met.dpolMeas)
      row.push_back(reportNum(reportAt(v, i)));
    dep.rows.push_back(row);
  }
  tables.push_back(dep);
  return tables;
}

}  // namespace

void runBatch(const Args& a, Console& c, BatchResult* out,
              const CancelToken* cancel, const ProgressFn& progress) {
  throwIfCancelled(cancel);
  reportProgress(progress, Stage::Prepare, 0.0);
  BatchInput b = parseBatchTxt(a.batch);
  c.printf("batch processing: %s\n", a.batch.c_str());
  if (a.batchThin > 0) b = thinBatchAltitudes(b, a.batchThin, c);
  if (out != nullptr) {
    out->input = b;
    out->alt = b.alt;
    out->nAlt = b.nAlt;
    out->nch = b.nch;
    out->ndep = b.ndep;
  }
  if (a.depolRatioCons && b.ndep == 0 && a.depolRatioExplicit)
    throw std::runtime_error(
        "option --depol-ratio-cons requires a dep<nm> column in the batch "
        "file");

  std::vector<Channel> solveCh;
  solveCh.reserve(static_cast<std::size_t>(b.nch));
  for (const auto& bc : b.ch) {
    Channel ch;
    ch.kind = bc.kind;
    ch.wlUm = bc.wlUm;
    ch.refWlUm = kTableRefWlUm;
    ch.cbackScale = 1.0;
    solveCh.push_back(ch);
  }
  c.printf("  altitudes: %d; channels: %d\n", b.nAlt, b.nch);
  for (const auto& bc : b.ch)
    c.printf("  channel: %s (%s, %g nm)\n", bc.name.c_str(),
             bc.kind == ChKind::Beta ? "beta" : "alpha", bc.wlUm * 1e3);
  for (std::size_t k = 0; k < b.depWl.size(); ++k)
    c.printf("  measured delta_l column %d: %.6g nm, %%\n", static_cast<int>(k) + 1,
             b.depWl[k] * 1e3);
  c.printf("lidar ratio S=alpha/beta smoothness constraint along altitude: %s\n",
           a.lidarRatioCons ? "enabled" : "disabled");

  RunSetup st = prepareRun(a, c, solveCh, false, 1.45, -0.005, b.depWl);

  const std::vector<double> r0Grid = geomspace(a.r0Min, a.r0Max, a.nr0);
  const std::vector<double> r1Grid = geomspace(a.r1Min, st.r1MaxEff, a.nr1);
  DesignSpec spec;
  spec.monotone = (a.method == Method::Monotone);
  spec.degrees = {a.degree};
  spec.nBasis = a.nBasis;
  spec.bins = a.vBins;
  spec.zeroBoundary = !a.noZeroBoundary;
  spec.quadOrder = a.quadOrder;
  spec.maxLogSpan = a.logSpan;
  spec.regOrder = a.regOrder;
  spec.kernelOrder = a.kernelOrder;
  spec.sfrac = st.sfrac;
  const Design design = designBuild(
      b.nch, st.kts, st.mRe, st.mIm, r0Grid, r1Grid, a.minRatio, spec, cancel,
      [&](double f) { reportProgress(progress, Stage::Design, 0.55 * f); });
  throwIfCancelled(cancel);
  reportProgress(progress, Stage::Design, 0.55);
  c.printf("  matrices A precomputed: %d windows x %d m\n", design.nW,
           design.nM);
  reportCondition(design, c);
  c.printf("  kernel order: %d (%s); result converted to dV/dln r\n",
           design.kernelOrder, kernelOrderLabel(design.kernelOrder).c_str());
  reportEnsembleSize(a, design.nW * design.nM, c);

  const std::string outDir = batchOutDir(a);
  std::error_code ec;
  fs::create_directories(outDir, ec);

  const std::vector<CommonWl> common = commonWavelengths(b);
  const int nl = static_cast<int>(common.size());
  const bool writeLidar = a.lidarRatioCons && nl > 0;
  writeBatchHeaders(outDir, b, st.ds, common, writeLidar,
                    st.mix.get());
  Metrics met = newMetrics(b, st.ds, nl, st.mix.get());
  std::vector<ReportFigure> summaryFigures;
  std::vector<ReportFigure> altitudeFigures;
  std::vector<ReportFigure>* altitudeOut =
      a.report.empty() ? nullptr : &altitudeFigures;

  BatchDepol bd;
  bd.b = &b;
  bd.w = a.depolRatioW;
  bd.mode = a.depolRatioMode;
  if (a.depolRatioCons && b.ndep > 0 && depolSetAvailable(&st.ds) && a.depolRatioW > 0) {
    std::vector<int> iw;
    depolColumnMatch(st.ds, b.depWl, a.batch, c, iw, bd.cols);
    if (iw.empty()) {
      c.warnf(
          "[warning] --depol-ratio-cons: no measured depolarization matching "
          "S11/S22 wavelengths; constraint is not applied\n");
    } else if (const auto proj = depolProjBuild(st.ds, design, iw)) {
      bd.proj = proj;
      c.printf("depolarization ratio constraint delta_l: enabled (weight %g, "
               "mode %s)\n",
               a.depolRatioW,
               a.depolRatioMode == DepolMode::Func ? "func" : "rank");
    }
  }

  const bool retain = a.lidarRatioCons && b.nAlt >= 2 && nl > 0;
  if (retain) {
    std::vector<Solutions> per(static_cast<std::size_t>(b.nAlt));
    std::vector<std::vector<double>> depPen(static_cast<std::size_t>(b.nAlt));
    for (int h = 0; h < b.nAlt; ++h) {
      throwIfCancelled(cancel);
      reportProgress(progress, Stage::Scan,
                     0.55 + 0.25 * (static_cast<double>(h) / std::max(1, b.nAlt)),
                     "altitude " + formatG6(b.alt[static_cast<std::size_t>(h)]));
      const std::vector<double> g1(
          b.data.begin() + static_cast<std::ptrdiff_t>(h * b.nch),
          b.data.begin() + static_cast<std::ptrdiff_t>((h + 1) * b.nch));
      c.printf("  scanning altitude %g m...\n", b.alt[static_cast<std::size_t>(h)]);
      const auto cons = bd.cons(h);
      per[static_cast<std::size_t>(h)] =
          scanVariants(design, g1, a.gammaSelect, a.gammaRel, a.gammaMin,
                       a.gammaMax, a.ngamma, a.nonneg, !a.absolute, c,
                       cons ? &*cons : nullptr, cancel);
      if (per[static_cast<std::size_t>(h)].n == 0)
        throw std::runtime_error("no valid [r0, r1] window");
      if (bd.proj && bd.mode == DepolMode::Rank) {
        depPen[static_cast<std::size_t>(h)] = depolPenaltyVector(
            per[static_cast<std::size_t>(h)], *bd.proj, bd.targets(h), bd.w);
        rankByDepol(per[static_cast<std::size_t>(h)], *bd.proj, bd.targets(h),
                    bd.w);
      }
    }
    c.printf("  applying lidar-ratio constraint at %d common wavelength(s)\n",
             nl);
    std::vector<std::vector<double>> S(static_cast<std::size_t>(b.nAlt));
    for (int h = 0; h < b.nAlt; ++h) {
      const int n = per[static_cast<std::size_t>(h)].n;
      S[static_cast<std::size_t>(h)].assign(
          static_cast<std::size_t>(n * std::max(nl, 1)),
          std::numeric_limits<double>::quiet_NaN());
      for (int t = 0; t < n; ++t) {
        const int id = per[static_cast<std::size_t>(h)].sol[static_cast<std::size_t>(t)].id;
        for (int k = 0; k < nl; ++k)
          S[static_cast<std::size_t>(h)][static_cast<std::size_t>(id * nl + k)] =
              lidarRatioValue(
                  per[static_cast<std::size_t>(h)].sol[static_cast<std::size_t>(t)].gFit,
                  common, k);
      }
    }
    applyLidarConstraint(a, per, b.alt, nl, a.lidarRatioW, a.lidarRatioIter, S,
                         depPen);
    for (int h = 0; h < b.nAlt; ++h) {
      throwIfCancelled(cancel);
      reportProgress(progress, Stage::Output,
                     0.80 + 0.18 * (static_cast<double>(h) / std::max(1, b.nAlt)),
                     "altitude " + formatG6(b.alt[static_cast<std::size_t>(h)]));
      const std::vector<double> g1(
          b.data.begin() + static_cast<std::ptrdiff_t>(h * b.nch),
          b.data.begin() + static_cast<std::ptrdiff_t>((h + 1) * b.nch));
      emitProfile(a, outDir, b.alt[static_cast<std::size_t>(h)], b, solveCh, g1,
                  per[static_cast<std::size_t>(h)], st.kts, st.mRe, st.mIm,
                  design.geom, st.r1MaxEff, common, nl, writeLidar, met, h,
                  st.ds, *st.src, st.mix.get(), altitudeOut, out, c);
    }
  } else {
    if (a.lidarRatioCons && b.nAlt < 2)
      c.printf("  [warning] --lidar-ratio-cons: at least 2 altitudes required\n");
    for (int h = 0; h < b.nAlt; ++h) {
      throwIfCancelled(cancel);
      reportProgress(progress, Stage::Scan,
                     0.55 + 0.25 * (static_cast<double>(h) / std::max(1, b.nAlt)),
                     "altitude " + formatG6(b.alt[static_cast<std::size_t>(h)]));
      const std::vector<double> g1(
          b.data.begin() + static_cast<std::ptrdiff_t>(h * b.nch),
          b.data.begin() + static_cast<std::ptrdiff_t>((h + 1) * b.nch));
      c.printf("  scanning altitude %g m...\n", b.alt[static_cast<std::size_t>(h)]);
      const auto cons = bd.cons(h);
      Solutions sols =
          scanVariants(design, g1, a.gammaSelect, a.gammaRel, a.gammaMin,
                       a.gammaMax, a.ngamma, a.nonneg, !a.absolute, c,
                       cons ? &*cons : nullptr, cancel);
      if (sols.n == 0) throw std::runtime_error("no valid [r0, r1] window");
      if (bd.proj && bd.mode == DepolMode::Rank)
        rankByDepol(sols, *bd.proj, bd.targets(h), bd.w);
      reportProgress(progress, Stage::Output,
                     0.80 + 0.18 * (static_cast<double>(h) / std::max(1, b.nAlt)),
                     "altitude " + formatG6(b.alt[static_cast<std::size_t>(h)]));
      emitProfile(a, outDir, b.alt[static_cast<std::size_t>(h)], b, solveCh, g1,
                  sols, st.kts, st.mRe, st.mIm, design.geom, st.r1MaxEff,
                  common, nl, writeLidar, met, h, st.ds, *st.src,
                  st.mix.get(), altitudeOut, out, c);
    }
  }

  if (!a.noPlot) {
    PlotOptions po;
    po.format = a.plotFormat;
    po.dpi = a.plotDpi;
    po.fontSize = a.plotFontSize;
    po.bestLimit = a.plotBestLimit;
    po.keepFiles = a.keepPlotTmp;
    po.backend = (a.plotting == "internal") ? PlotBackend::Internal
                                            : PlotBackend::Gnuplot;
    po.con = &c;
    const std::string ext = plotFormatExt(a.plotFormat);

    const std::string refractivePath =
        (fs::path(outDir) / ("refractive." + ext)).string();
    if (plotRefractiveProfile(po, refractivePath, b.alt, met.mRe, met.mIm) &&
        !a.report.empty())
      summaryFigures.push_back(
          {refractivePath, "Показатель преломления по высотам"});

    auto seriesPlot = [&](const std::string& name, const std::string& title,
                          const std::string& xlabel,
                          const std::vector<std::vector<double>>& vals,
                          const std::vector<std::string>& names,
                          const std::vector<bool>& dashed, bool logAuto,
                          const std::string& caption) {
      if (!anyFinite(vals)) return;
      const std::string path =
          (fs::path(outDir) / (name + "." + ext)).string();
      if (plotProfilesStyled(po, path, title, xlabel,
                             static_cast<int>(vals.size()), b.alt, vals, names,
                             dashed, logAuto) &&
          !a.report.empty())
        summaryFigures.push_back({path, caption});
    };
    std::vector<double> errPct(static_cast<std::size_t>(b.nAlt));
    for (int i = 0; i < b.nAlt; ++i)
      errPct[static_cast<std::size_t>(i)] = met.err[static_cast<std::size_t>(i)] * 100.0;
    seriesPlot("error", "Mean relative retrieval error, %", "Err, %", {errPct},
               {"Err"}, {}, true,
               "Средняя относительная ошибка восстановления");
    seriesPlot("volumes", "Volume concentration of modes", "V, um^{3}/cm^{3}",
               {met.V, met.Vc, met.Vf}, {"V", "V_{c}", "V_{f}"}, {}, true,
               "Объёмная концентрация мод");
    seriesPlot("radii", "Mode radii", "r, um", {met.rmf, met.rmc, met.reff},
               {"r_{mf}", "r_{mc}", "r_{eff}"}, {}, true, "Радиусы мод");
    seriesPlot("concentration", "Number concentration", "N, cm^{-3}", {met.Nc},
               {"N"}, {}, true, "Счётная концентрация");
    seriesPlot("sigma", "Lognormal mode widths", "sigma",
               {met.sgf, met.sgc, met.sgo},
               {"sigma_{f}", "sigma_{c}", "sigma"}, {}, true,
               "Ширины логнормальных мод");
    if (nl > 0) {
      std::vector<std::vector<double>> sv;
      std::vector<std::string> sn;
      for (int k = 0; k < std::min(nl, 32); ++k) {
        sv.emplace_back(met.S.begin() + static_cast<std::ptrdiff_t>(k * b.nAlt),
                        met.S.begin() + static_cast<std::ptrdiff_t>((k + 1) * b.nAlt));
        sn.push_back("S_{" + formatG6(common[static_cast<std::size_t>(k)].wl * 1e3) +
                     "}");
      }
      seriesPlot("lidar_ratios", "Lidar ratio S = α/β", "S = α/β, sr",
                 sv, sn, {}, true, "Лидарное отношение S = α/β");
    }
    if (!met.dpol.empty() || !met.dpolMeas.empty()) {
      std::vector<std::vector<double>> dv = met.dpol;
      dv.insert(dv.end(), met.dpolMeas.begin(), met.dpolMeas.end());
      std::vector<std::string> dn;
      std::vector<bool> dashed;
      for (double wl : met.dpolWl) {
        dn.push_back("δ_{l,calc}(" + formatG6(wl * 1e3) + " nm)");
        dashed.push_back(true);
      }
      for (double wl : met.dpolMeasWl) {
        dn.push_back("δ_{l,meas}(" + formatG6(wl * 1e3) + " nm)");
        dashed.push_back(false);
      }
      seriesPlot("delpol", "Linear depolarization ratio δ_{l}", "δ_{l}, %", dv,
                 dn, dashed, false, "Линейная деполяризация δ_l");
    }
    if (!met.sfVolMean.empty())
      seriesPlot("sphere_fraction", "Sphere fraction (by volume)",
                 "sfrac (volume), 0..1",
                 {met.sfVolMean, met.sfVolLow, met.sfVolHigh},
                 {"sfrac_{vol}", "lower", "upper"}, {}, false,
                 "Доля сфер по объёму (смесь)");
  }

  c.printf("batch processing finished; results: %s\n", outDir.c_str());

  if (!a.report.empty()) {
    ReportDoc doc;
    doc.title = "csolve: пакетный отчёт по высотам";
    const std::string srcLabel =
        st.src ? st.src->label() : std::string("встроенные таблицы");
    doc.meta = "Дата: " + reportTimestamp() +
               "; входные данные: " + a.batch +
               "; высот: " + std::to_string(b.nAlt) +
               "; таблицы: " + srcLabel;
    if (b.thinWindow > 0)
      doc.meta += "; усреднение по высоте: окно " + formatG6(b.thinWindow) +
                  " м";
    doc.meta += "; метод: ";
    doc.meta += (a.method == Method::Monotone) ? "monotone" : "spline";
    doc.options = appliedOptionLines(a);
    doc.text = c.capturedOut();
    doc.warnings = c.capturedWarnings();
    doc.tables = batchReportTables(b, met);
    if (!summaryFigures.empty())
      doc.sections.push_back({"Сводные графики по высотам", summaryFigures});
    if (!altitudeFigures.empty())
      doc.sections.push_back({"Графики по высотам", altitudeFigures});
    writeReportDoc(outDir, a.report, doc, c);
  }

  if (out != nullptr) {
    out->nl = nl;
    out->err = met.err;
    out->V = met.V;
    out->Vc = met.Vc;
    out->Vf = met.Vf;
    out->rmf = met.rmf;
    out->rmc = met.rmc;
    out->rmo = met.rmo;
    out->reff = met.reff;
    out->Nc = met.Nc;
    out->sgf = met.sgf;
    out->sgc = met.sgc;
    out->sgo = met.sgo;
    out->mRe = met.mRe;
    out->mIm = met.mIm;
    out->S = met.S;
    out->dpol = met.dpol;
    out->dpolMeas = met.dpolMeas;
    out->dpolWl = met.dpolWl;
    out->dpolMeasWl = met.dpolMeasWl;
    out->commonWlNm.resize(static_cast<std::size_t>(nl));
    for (int k = 0; k < nl; ++k)
      out->commonWlNm[static_cast<std::size_t>(k)] =
          common[static_cast<std::size_t>(k)].wl * 1e3;
    out->sfNumMean = met.sfNumMean;
    out->sfNumLow = met.sfNumLow;
    out->sfNumHigh = met.sfNumHigh;
    out->sfVolMean = met.sfVolMean;
    out->sfVolLow = met.sfVolLow;
    out->sfVolHigh = met.sfVolHigh;
  }
  reportProgress(progress, Stage::Done, 1.0);
}

}  // namespace csolve
