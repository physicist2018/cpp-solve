// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Шмирко Константин Александрович <kshmirko@dvo.ru>
#include "args.hpp"

#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <set>
#include <stdexcept>

#include "common.hpp"
#include "mixture.hpp"

namespace csolve {

int Args::bestCount(int nTot) const {
  int g = static_cast<int>(std::lround(best));
  if (best < 1) g = static_cast<int>(std::lround(static_cast<double>(nTot) * best));
  if (g < 1) g = 1;
  if (g > nTot) g = nTot;
  return g;
}

std::string usageText() {
  return R"(csolve - lidar size-distribution inversion (C++/Eigen port)

Usage: csolve [options]

Input:
  --data FILE                  measurements JSON (backscatter/extinction)
  --tables DIR                 external tables: DIR/mre_*_mim_*/data.txt
  --type NAME                  builtin set: sphere|spheroid|agglomerate|
                               agglomerate-cs|sphere+spheroid|
                               sphere+agglomerate
  --table-ref-lambda-um V      table reference wavelength (default 2*pi)
  --table-cback dsigma|4pi     Cback convention (default dsigma)
  --table-extrapolate          allow x outside the table range

Method:
  --method monotone|spline     inversion method (default monotone)
  --degree N                   B-spline degree (spline, 1..4)
  --n-basis N                  basis functions per window (spline, default 7)
  --v-bins N                   monotone bins per window, 0 = auto
  --reg-order N                smoothness penalty order 0..2 (default 2)
  --kernel-order N             solve for dN/dS/dV/d(r^4N) per dln r (1..4)
  --r0-min/--r0-max V          window start scan (um)
  --nr0 N
  --r1-min/--r1-max V          window end scan (um)
  --nr1 N
  --min-ratio V                require r1 >= min-ratio * r0 (default 4)
  --best V                     number (or fraction if <1) of best solutions

Regularization:
  --gamma-select fixed|cv|err  gamma selection (default fixed)
  --gamma-rel V                gamma = gamma-rel * ||A|| (default 0.1)
  --gamma-min/--gamma-max E    log10 gamma scan range
  --ngamma N
  --nonneg / --no-nonneg       non-negative solution
  --absolute                   absolute (unweighted) residuals

Depolarization and spectra:
  --depol-ratio-cons           use measured delta_l (default on)
  --no-depol-ratio-cons
  --depol-ratio-w V            constraint weight (default 1)
  --depol-ratio-mode func|rank constraint in the functional or ranking
  --spectra / --no-spectra     compute alpha(lambda), beta(lambda), S, delta_l
  --spectrum-points N          spectrum grid points (default 40)
  --spectrum-wl-min/--spectrum-wl-max NM  spectrum range

Mixture (--type sphere+...):
  --sphere-frac V              fixed sphere fraction (by concentration)
  --sfrac-min/--sfrac-max V    scanned sphere fraction range
  --n-sfrac N                  number of scanned fractions

Batch:
  --batch FILE                 batch TXT profile
  --batch-out-dir DIR          output directory (default: batch file dir)
  --batch-thin V               altitude averaging window, m (0 = off)
  --lidar-ratio-cons           smooth S = alpha/beta along altitude
  --lidar-ratio-w V            weight (default 1)
  --lidar-ratio-iter N         iterations (default 5)

Output:
  --json FILE                  write JSON result
  --out FILE                   plot output (default result.<ext>)
  --out-dir DIR                directory for relative output paths
  --plotting gnuplot|internal   plotting backend (internal = native SVG)
  --plot-format pdf|png|svg    plot format (default pdf)
  --plot-dpi V                 accepted for compatibility
  --plot-font-size V           plot font size (default 12)
  --plot-best-limit N          max best-solution curves (0 = all)
  --no-plot                    disable plots
  --keep-plot-tmp              keep temporary plot files (<exe dir>/tmp)
  --report FILE                write a .docx/.odt report (plots become svg)
  --nr-out N                   output radius points (default 25)
  --smooth-lam V               smoothing spline lambda (default 1e-4)
  --no-smooth                  disable smoothing
  --r-split V                  fine/coarse mode boundary (default 0.5)
  --modes auto|fit|stat        log-normal mode estimation
  --quad-order N               Gauss-Legendre order (default 24)
  --log-span V                 max ln r sub-interval (default 0.1)
  --dx-max V                   kernel grid step in x (default 0.1)

Other:
  --m-real/--m-imag V          demo true refractive index
  --noise V --seed N           demo measurement noise
  --jobs N                     accepted for compatibility
  --help, --version
)";
}

namespace {

[[noreturn]] void bad(const std::string& msg) { throw std::runtime_error(msg); }

int parseInt(const std::string& s, const std::string& name) {
  if (s.empty()) bad("invalid integer for --" + name);
  errno = 0;
  char* end = nullptr;
  const long v = std::strtol(s.c_str(), &end, 10);
  if (errno != 0 || end != s.c_str() + s.size())
    bad("invalid integer '" + s + "' for --" + name);
  return static_cast<int>(v);
}

double parseDoubleFlag(const std::string& s, const std::string& name) {
  if (s.empty()) bad("invalid number for --" + name);
  errno = 0;
  char* end = nullptr;
  const double v = std::strtod(s.c_str(), &end);
  if (end != s.c_str() + s.size())
    bad("invalid number '" + s + "' for --" + name);
  return v;
}

bool parseBoolFlag(const std::string& s, const std::string& name) {
  if (s == "true" || s == "1") return true;
  if (s == "false" || s == "0") return false;
  bad("invalid boolean '" + s + "' for --" + name);
}

}  // namespace

std::vector<std::string> validateArgs(Args& a, bool tablesExplicit,
                                      bool mixtureOptionsExplicit) {
  std::vector<std::string> warnings;
  if (a.method == Method::Monotone && !a.nonneg)
    bad("option --no-nonneg is incompatible with --method monotone");
  if (a.nr0 < 1) bad("option --nr0 must be >= 1");
  if (a.nr1 < 1) bad("option --nr1 must be >= 1");
  if (a.nrOut < 2) bad("option --nr-out must be >= 2");
  if (a.quadOrder < 1) bad("option --quad-order must be >= 1");
  if (a.ngamma < 1) bad("option --ngamma must be >= 1");
  if (!(a.r0Min > 0)) bad("option --r0-min must be > 0");
  if (!(a.dxMax > 0)) bad("option --dx-max must be > 0");
  if (!(a.logSpan > 0)) bad("option --log-span must be > 0");
  if (!(a.gammaRel >= 0)) bad("option --gamma-rel must be >= 0");
  if (!isFinite(a.best) || !(a.best > 0))
    bad("option --best must be a finite number > 0");
  if (a.best > 1 && a.best != std::trunc(a.best)) {
    const double rounded = std::round(a.best);
    char buf[160];
    std::snprintf(buf, sizeof(buf),
                  "[warning] --best=%g is not an integer; rounding to %g\n",
                  a.best, rounded);
    warnings.emplace_back(buf);
    a.best = rounded;
  }
  if (a.nBasis < 1) bad("option --n-basis must be >= 1");

  static const std::set<std::string> types = {
      "sphere", "spheroid", "agglomerate", "agglomerate-cs",
      "sphere+spheroid", "sphere+agglomerate"};
  if (a.type.rfind("sphere+", 0) == 0 && !isMixedType(a.type))
    bad("unsupported mixture --type '" + a.type +
        "' (allowed: sphere+spheroid, sphere+agglomerate)");
  if (!tablesExplicit && !types.count(a.type))
    bad("unknown built-in table set '" + a.type + "'");

  const bool mixed = isMixedType(a.type);
  if (!mixed && mixtureOptionsExplicit)
    bad("options --sphere-frac/--sfrac-min/--sfrac-max/--n-sfrac require a "
        "mixture --type (sphere+...)");
  if (a.sphereFracSet && !(a.sphereFrac >= 0 && a.sphereFrac <= 1))
    bad("option --sphere-frac must be between 0 and 1");
  if (!(a.sfracMin >= 0 && a.sfracMin <= 1))
    bad("option --sfrac-min must be between 0 and 1");
  if (!(a.sfracMax >= 0 && a.sfracMax <= 1))
    bad("option --sfrac-max must be between 0 and 1");
  if (a.sfracMax < a.sfracMin)
    bad("option --sfrac-max must be >= --sfrac-min");
  if (!(a.batchThin >= 0) || !isFinite(a.batchThin))
    bad("option --batch-thin must be finite and >= 0");
  if (a.lidarRatioIter < 1) bad("option --lidar-ratio-iter must be >= 1");
  if (!(a.lidarRatioW >= 0)) bad("option --lidar-ratio-w must be >= 0");
  if (!(a.depolRatioW >= 0)) bad("option --depol-ratio-w must be >= 0");
  if (!(a.plotDpi > 0)) bad("option --plot-dpi must be > 0");
  if (a.plotFontSize != 0 && !(a.plotFontSize >= 4 && a.plotFontSize <= 72))
    bad("option --plot-font-size must be 0 or between 4 and 72");
  if (a.plotBestLimit < 0)
    bad("option --plot-best-limit must be >= 0");
  if (a.spectrumWlMin < 0 || a.spectrumWlMax < 0)
    bad("options --spectrum-wl-min/--spectrum-wl-max must be >= 0");
  if (a.spectrumWlMin > 0 && a.spectrumWlMax > 0 &&
      !(a.spectrumWlMax > a.spectrumWlMin))
    bad("option --spectrum-wl-max must be greater than --spectrum-wl-min");
  return warnings;
}

Args parseArgs(const std::vector<std::string>& argv) {
  Args a;
  a.argv = argv;
  std::set<std::string> seen;
  std::set<std::string> single;

  auto hasValue = [&](const std::string& name, const std::string& val, bool has) {
    if (!has) bad("option --" + name + " requires a value");
    return val;
  };

  for (std::size_t i = 0; i < argv.size(); ++i) {
    std::string tok = argv[i];
    if (tok == "-h") tok = "--help";
    if (tok.rfind("--", 0) != 0) bad("unexpected argument: " + tok);

    std::string name = tok.substr(2);
    std::string val;
    bool has = false;
    if (const std::size_t eq = name.find('='); eq != std::string::npos) {
      val = name.substr(eq + 1);
      name = name.substr(0, eq);
      has = true;
    }
    auto takeValue = [&]() -> std::string {
      if (!has) {
        if (i + 1 >= argv.size()) bad("option --" + name + " requires a value");
        val = argv[++i];
      }
      return hasValue(name, val, true);
    };
    auto takeBool = [&]() -> bool {
      return has ? parseBoolFlag(val, name) : true;
    };
    auto once = [&]() {
      if (seen.count(name)) bad("option --" + name + " may be given only once");
      seen.insert(name);
    };
    auto onceSingle = [&]() {
      if (single.count(name)) bad("option --" + name + " may be given only once");
      single.insert(name);
      seen.insert(name);
    };

    if (name == "help") {
      a.help = true;
      continue;
    }
    if (name == "version") {
      a.version = true;
      continue;
    }
    if (name == "data") {
      once();
      a.data = takeValue();
    } else if (name == "tables") {
      once();
      a.tables = takeValue();
    } else if (name == "type") {
      once();
      a.type = takeValue();
    } else if (name == "table-extrapolate") {
      once();
      a.tableExtrapolate = takeBool();
    } else if (name == "table-ref-lambda-um") {
      once();
      a.tableRefWl = parseDoubleFlag(takeValue(), name);
    } else if (name == "table-cback") {
      once();
      const std::string v = takeValue();
      if (v == "4pi")
        a.tableCback4pi = true;
      else if (v == "dsigma")
        a.tableCback4pi = false;
      else
        bad("option --table-cback must be dsigma or 4pi");
    } else if (name == "method") {
      once();
      const std::string v = takeValue();
      if (v == "monotone")
        a.method = Method::Monotone;
      else if (v == "spline")
        a.method = Method::Spline;
      else
        bad("option --method must be monotone or spline");
    } else if (name == "degree") {
      onceSingle();
      a.degree = parseInt(takeValue(), name);
      if (a.degree < 1 || a.degree > 4)
        bad("option --degree must be between 1 and 4");
    } else if (name == "n-basis") {
      once();
      a.nBasis = parseInt(takeValue(), name);
    } else if (name == "v-bins") {
      onceSingle();
      a.vBins = parseInt(takeValue(), name);
      if (a.vBins < 0 || a.vBins > vBinsMax)
        bad("option --v-bins must be between 0 and " + std::to_string(vBinsMax));
    } else if (name == "reg-order") {
      onceSingle();
      a.regOrder = parseInt(takeValue(), name);
      if (a.regOrder < 0 || a.regOrder > 2)
        bad("option --reg-order must be between 0 and 2");
    } else if (name == "kernel-order") {
      onceSingle();
      a.kernelOrder = parseInt(takeValue(), name);
      if (a.kernelOrder < 1 || a.kernelOrder > 4)
        bad("option --kernel-order must be between 1 and 4");
    } else if (name == "r0-min") {
      once();
      a.r0Min = parseDoubleFlag(takeValue(), name);
    } else if (name == "r0-max") {
      once();
      a.r0Max = parseDoubleFlag(takeValue(), name);
    } else if (name == "nr0") {
      once();
      a.nr0 = parseInt(takeValue(), name);
    } else if (name == "r1-min") {
      once();
      a.r1Min = parseDoubleFlag(takeValue(), name);
    } else if (name == "r1-max") {
      once();
      a.r1Max = parseDoubleFlag(takeValue(), name);
    } else if (name == "nr1") {
      once();
      a.nr1 = parseInt(takeValue(), name);
    } else if (name == "min-ratio") {
      once();
      a.minRatio = parseDoubleFlag(takeValue(), name);
    } else if (name == "best") {
      once();
      a.best = parseDoubleFlag(takeValue(), name);
    } else if (name == "gamma-select") {
      once();
      const std::string v = takeValue();
      if (v == "fixed")
        a.gammaSelect = GammaSelect::Fixed;
      else if (v == "cv")
        a.gammaSelect = GammaSelect::CV;
      else if (v == "err")
        a.gammaSelect = GammaSelect::Err;
      else
        bad("option --gamma-select must be fixed, cv or err");
    } else if (name == "gamma-rel") {
      once();
      a.gammaRel = parseDoubleFlag(takeValue(), name);
    } else if (name == "gamma-min") {
      once();
      a.gammaMin = parseDoubleFlag(takeValue(), name);
    } else if (name == "gamma-max") {
      once();
      a.gammaMax = parseDoubleFlag(takeValue(), name);
    } else if (name == "ngamma") {
      once();
      a.ngamma = parseInt(takeValue(), name);
    } else if (name == "nonneg") {
      once();
      a.nonneg = takeBool();
    } else if (name == "no-nonneg") {
      once();
      a.nonneg = false;
    } else if (name == "no-zero-boundary") {
      once();
      a.noZeroBoundary = true;
    } else if (name == "no-smooth") {
      once();
      a.noSmooth = true;
    } else if (name == "smooth-lam") {
      once();
      a.smoothLam = parseDoubleFlag(takeValue(), name);
    } else if (name == "r-split") {
      once();
      a.rSplit = parseDoubleFlag(takeValue(), name);
    } else if (name == "modes") {
      once();
      const std::string v = takeValue();
      if (v == "auto")
        a.modes = ModesKind::Auto;
      else if (v == "fit")
        a.modes = ModesKind::Fit;
      else if (v == "stat")
        a.modes = ModesKind::Stat;
      else
        bad("option --modes must be auto, fit or stat");
    } else if (name == "absolute") {
      once();
      a.absolute = takeBool();
    } else if (name == "dx-max") {
      once();
      a.dxMax = parseDoubleFlag(takeValue(), name);
    } else if (name == "nr-out") {
      once();
      a.nrOut = parseInt(takeValue(), name);
    } else if (name == "quad-order") {
      once();
      a.quadOrder = parseInt(takeValue(), name);
    } else if (name == "log-span") {
      once();
      a.logSpan = parseDoubleFlag(takeValue(), name);
    } else if (name == "jobs" || name == "j") {
      onceSingle();
      a.jobs = parseInt(takeValue(), name);
    } else if (name == "m-real") {
      once();
      a.hasMReal = true;
      a.mReal = parseDoubleFlag(takeValue(), name);
    } else if (name == "m-imag") {
      once();
      a.hasMImag = true;
      a.mImag = parseDoubleFlag(takeValue(), name);
    } else if (name == "noise") {
      once();
      a.noise = parseDoubleFlag(takeValue(), name);
    } else if (name == "seed") {
      once();
      a.seed = parseInt(takeValue(), name);
    } else if (name == "out-dir") {
      once();
      a.outDir = takeValue();
    } else if (name == "out") {
      once();
      a.out = takeValue();
    } else if (name == "json") {
      once();
      a.json = takeValue();
    } else if (name == "report") {
      once();
      a.report = takeValue();
    } else if (name == "no-plot") {
      once();
      a.noPlot = takeBool();
    } else if (name == "keep-plot-tmp") {
      once();
      a.keepPlotTmp = takeBool();
    } else if (name == "plot-format") {
      once();
      const std::string v = takeValue();
      if (v != "pdf" && v != "png" && v != "svg")
        bad("option --plot-format must be pdf, png or svg");
      a.plotFormat = v;
    } else if (name == "plotting") {
      once();
      const std::string v = takeValue();
      if (v != "gnuplot" && v != "internal")
        bad("option --plotting must be gnuplot or internal");
      a.plotting = v;
    } else if (name == "plot-dpi") {
      once();
      a.plotDpi = parseDoubleFlag(takeValue(), name);
    } else if (name == "plot-font-size") {
      once();
      a.plotFontSize = parseDoubleFlag(takeValue(), name);
    } else if (name == "plot-best-limit") {
      once();
      a.plotBestLimit = parseInt(takeValue(), name);
    } else if (name == "spectra") {
      once();
      a.spectra = takeBool();
    } else if (name == "no-spectra") {
      once();
      a.spectra = false;
    } else if (name == "spectrum-points") {
      onceSingle();
      a.spectrumPoints = parseInt(takeValue(), name);
      if (a.spectrumPoints < 2 || a.spectrumPoints > 512)
        bad("option --spectrum-points must be between 2 and 512");
    } else if (name == "spectrum-wl-min") {
      once();
      a.spectrumWlMin = parseDoubleFlag(takeValue(), name);
    } else if (name == "spectrum-wl-max") {
      once();
      a.spectrumWlMax = parseDoubleFlag(takeValue(), name);
    } else if (name == "depol-ratio-cons") {
      once();
      a.depolRatioCons = takeBool();
      a.depolRatioExplicit = true;
    } else if (name == "no-depol-ratio-cons") {
      once();
      a.depolRatioCons = false;
    } else if (name == "depol-ratio-w") {
      once();
      a.depolRatioW = parseDoubleFlag(takeValue(), name);
    } else if (name == "depol-ratio-mode") {
      once();
      const std::string v = takeValue();
      if (v == "func")
        a.depolRatioMode = DepolMode::Func;
      else if (v == "rank")
        a.depolRatioMode = DepolMode::Rank;
      else
        bad("option --depol-ratio-mode must be func or rank");
    } else if (name == "batch") {
      once();
      a.batch = takeValue();
    } else if (name == "batch-out-dir") {
      once();
      a.batchOutDir = takeValue();
    } else if (name == "batch-thin") {
      once();
      a.batchThin = parseDoubleFlag(takeValue(), name);
    } else if (name == "lidar-ratio-cons") {
      once();
      a.lidarRatioCons = takeBool();
    } else if (name == "lidar-ratio-w") {
      once();
      a.lidarRatioW = parseDoubleFlag(takeValue(), name);
    } else if (name == "lidar-ratio-iter") {
      once();
      a.lidarRatioIter = parseInt(takeValue(), name);
    } else if (name == "sphere-frac") {
      once();
      a.sphereFrac = parseDoubleFlag(takeValue(), name);
      a.sphereFracSet = true;
    } else if (name == "sfrac-min") {
      once();
      a.sfracMin = parseDoubleFlag(takeValue(), name);
    } else if (name == "sfrac-max") {
      once();
      a.sfracMax = parseDoubleFlag(takeValue(), name);
    } else if (name == "n-sfrac") {
      onceSingle();
      a.nSfrac = parseInt(takeValue(), name);
      if (a.nSfrac < 1 || a.nSfrac > 1001)
        bad("option --n-sfrac must be between 1 and 1001");
    } else {
      bad("unknown option --" + name);
    }
  }

  if (a.help || a.version) return a;

  if (seen.count("tables") && seen.count("type"))
    bad("options --tables and --type are mutually exclusive");
  const bool mixtureOpts = a.sphereFracSet || seen.count("sfrac-min") ||
                          seen.count("sfrac-max") || seen.count("n-sfrac");
  for (const std::string& warning :
       validateArgs(a, seen.count("tables") > 0, mixtureOpts))
    std::fputs(warning.c_str(), stderr);
  return a;
}

}  // namespace csolve
