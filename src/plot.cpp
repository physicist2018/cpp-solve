// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Шмирко Константин Александрович <kshmirko@dvo.ru>
#include "plot.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>

#if defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#elif defined(__APPLE__)
#include <mach-o/dyld.h>
#elif defined(__linux__)
#include <unistd.h>
#endif

#include "common.hpp"
#include "plot_internal.hpp"

namespace csolve {

namespace fs = std::filesystem;

namespace {

std::atomic<int> gPlotSeq{0};

// Directory of the running executable. argv[0] is not used because it may be
// a bare name resolved through PATH, so the platform APIs are queried instead.
fs::path executableDir() {
#if defined(_WIN32)
  std::wstring buf(MAX_PATH, L'\0');
  for (;;) {
    const DWORD n =
        GetModuleFileNameW(nullptr, buf.data(), static_cast<DWORD>(buf.size()));
    if (n == 0) return {};
    if (n < buf.size()) {
      buf.resize(n);
      return fs::path(buf).parent_path();
    }
    buf.resize(buf.size() * 2);
  }
#elif defined(__APPLE__)
  uint32_t size = 0;
  _NSGetExecutablePath(nullptr, &size);
  std::string buf(size, '\0');
  if (_NSGetExecutablePath(buf.data(), &size) != 0) return {};
  buf.resize(size);
  std::error_code ec;
  const fs::path resolved = fs::canonical(fs::path(buf), ec);
  return (ec ? fs::path(buf) : resolved).parent_path();
#elif defined(__linux__)
  std::error_code ec;
  const fs::path exe = fs::read_symlink("/proc/self/exe", ec);
  return ec ? fs::path{} : exe.parent_path();
#else
  return {};
#endif
}

// Base directory for temporary plot files: <exe_dir>/tmp when it can be
// created, otherwise the system temp directory (e.g. when the binary lives in
// a read-only location). `dedicated` reports whether the path is our own
// <exe_dir>/tmp, which may be removed when it becomes empty.
fs::path plotScratchBaseDir(bool* dedicated) {
  if (dedicated) *dedicated = false;
  fs::path base = executableDir();
  if (!base.empty()) {
    base /= "tmp";
    std::error_code ec;
    fs::create_directories(base, ec);
    if (!ec && fs::is_directory(base, ec)) {
      if (dedicated) *dedicated = true;
      return base;
    }
  }
  std::error_code ec;
  const fs::path sys = fs::temp_directory_path(ec);
  return ec ? fs::path(".") : sys;
}

struct PlotRun {
  fs::path dir;
  fs::path base;
  bool removeBase = false;
  std::vector<std::string> files;
  bool keepFiles = false;

  explicit PlotRun(bool keep) : keepFiles(keep) {
    base = plotScratchBaseDir(&removeBase);
    // The stamp keeps runs from reusing a directory left behind by an earlier
    // --keep-plot-tmp invocation of the same binary.
    const auto stamp =
        std::chrono::steady_clock::now().time_since_epoch().count();
    dir = base /
          ("csolve_plot_" + std::to_string(stamp) + "_" +
           std::to_string(gPlotSeq.fetch_add(1)));
    std::error_code ec;
    fs::create_directories(dir, ec);
  }
  ~PlotRun() {
    if (keepFiles) return;
    std::error_code ec;
    fs::remove_all(dir, ec);
    if (removeBase) {
      // Removes <exe>/tmp only when this run left it empty. Kept files and
      // concurrent runs keep the directory alive.
      std::error_code ecBase;
      fs::remove(base, ecBase);
    }
  }

  std::string path(const std::string& name) const {
    return (dir / name).generic_string();
  }
  // Writes the file into the scratch directory but returns the bare file
  // name. Generated scripts `cd` into that directory before plotting, which
  // keeps `plot` lines short on Windows where gnuplot has a small input line
  // buffer.
  std::string write(const std::string& name, const std::string& content) {
    const std::string p = path(name);
    std::ofstream out(p, std::ios::binary);
    out << content;
    return name;
  }
};

std::string num(double v) { return formatG6(v); }

// Greyscale line color with an alpha byte, supported by the cairo (pdf/png)
// and svg terminals. Gnuplot expects the alpha as the first two hex digits
// ('#AARRGGBB') and treats it as transparency (255 = fully transparent), so
// the opacity is inverted here. Overlapping solutions accumulate, hence the
// opacity is reduced when many of them are drawn.
std::string grayAlpha(int opacity) {
  static const char kHex[] = "0123456789abcdef";
  const int t = 255 - std::max(0, std::min(255, opacity));
  std::string s = "#";
  s.push_back(kHex[(t >> 4) & 0xf]);
  s.push_back(kHex[t & 0xf]);
  s += "808080";
  return s;
}

int bestLineAlpha(int nbest) {
  if (nbest <= 0) return 255;
  const int v = static_cast<int>(std::lround(255.0 * 3.0 / nbest));
  return std::max(10, std::min(140, v));
}

// Consistent publication-quality palette shared by all figures.
constexpr const char* kColData = "#1f4e79";   // primary model curve
constexpr const char* kColBand = "#8fb0cc";   // min/max envelope
constexpr const char* kColMeas = "#c0392b";   // measured points
constexpr const char* kColComp = "#2c3e50";   // computed points
constexpr const char* kColAux = "#2e7d32";    // secondary model curve

const char* seriesColor(int i) {
  static const char* kPalette[] = {"#1f4e79", "#c0392b", "#2e7d32",
                                   "#8e44ad", "#e67e22", "#16a085"};
  constexpr int n = static_cast<int>(sizeof(kPalette) / sizeof(kPalette[0]));
  return kPalette[((i % n) + n) % n];
}

int seriesPoint(int i) {
  static const int kPts[] = {7, 5, 9, 6, 8, 4};
  constexpr int n = static_cast<int>(sizeof(kPts) / sizeof(kPts[0]));
  return kPts[((i % n) + n) % n];
}

// Channel tick label as a Greek symbol with a subscript wavelength, e.g.
// beta at 355 nm -> "β_{355}" (enhanced-text subscript, no units).
std::string channelLabel(const Channel& c) {
  const std::string sym = (c.kind == ChKind::Beta) ? "β" : "α";
  return sym + "_{" + formatG6(c.wlUm * 1e3) + "}";
}

int fontSizePx(const PlotOptions& po) {
  const double fs = po.fontSize > 0 ? po.fontSize : 12.0;
  return std::max(6, static_cast<int>(std::lround(fs)));
}

std::string terminal(const PlotOptions& po) {
  const int fs = fontSizePx(po);
  std::ostringstream o;
  if (po.format == "png") {
    const int w = static_cast<int>(1100);
    const int h = static_cast<int>(800);
    o << "set terminal pngcairo size " << w << ',' << h << " font '," << fs
      << "' enhanced";
  } else if (po.format == "svg") {
    o << "set terminal svg size 1100,800 font '," << fs
      << "' background rgb 'white' enhanced";
  } else {
    o << "set terminal pdfcairo size 11,8 font '," << fs << "' enhanced";
  }
  return o.str();
}

// Aesthetic defaults applied to every figure: light grid, inward tics, a
// readable border and fonts scaled relative to the requested base size.
void applyStyle(std::ostringstream& sc, const PlotOptions& po) {
  const int fs = fontSizePx(po);
  const int ts = std::max(6, fs - 1);
  sc << "set border linewidth 1.1\n";
  sc << "set tics in\nset tics scale 0.6\n";
  sc << "set xtics font '," << ts << "'\n";
  sc << "set ytics font '," << ts << "'\n";
  sc << "set xlabel font '," << fs << "'\n";
  sc << "set ylabel font '," << fs << "'\n";
  sc << "set title font '," << (fs + 2) << "'\n";
  sc << "set grid xtics ytics lc rgb '#666666' lw 1.2\n";
  sc << "set key opaque box lw 0.4 font '," << ts
     << "' spacing 1.05 samplen 2.2\n";
}

std::string quote(const std::string& s);

bool runGnuplot(PlotRun& pr, const std::string& script, const PlotOptions& po,
                const std::string& outPath) {
  // gnuplot's input-line buffer is small (about 2 KB on Windows), so overly
  // long `plot` lines are split even inside quoted file names. The script
  // therefore changes into the scratch directory and references data files by
  // bare name.
  const std::string fullScript =
      "cd " + quote(pr.dir.generic_string()) + "\n" + script;
  pr.write("plot.gp", fullScript);
  const std::string scriptPath = pr.path("plot.gp");
  const std::string cmd = "gnuplot \"" + scriptPath + "\"";
  const int rc = std::system(cmd.c_str());
  if (rc != 0) {
    if (po.con)
      po.con->warnf(
          "[warning] gnuplot failed (is it installed?); plot not written: %s\n",
          outPath.c_str());
    return false;
  }
  std::error_code ec;
  if (!fs::exists(outPath, ec)) {
    if (po.con)
      po.con->warnf("[warning] gnuplot did not create %s\n", outPath.c_str());
    return false;
  }
  if (po.con) po.con->printf("plot saved: %s\n", outPath.c_str());
  if (po.keepFiles && po.con)
    po.con->printf("plot files kept: %s\n", pr.dir.string().c_str());
  return true;
}

// Gnuplot treats backslashes inside quoted strings as escape characters, so
// Windows paths are converted to forward slashes (gnuplot accepts them on all
// platforms). POSIX file names may legitimately contain backslashes and are
// left untouched.
std::string quote(const std::string& s) {
#if defined(_WIN32)
  std::string p = s;
  std::replace(p.begin(), p.end(), '\\', '/');
  return "\"" + p + "\"";
#else
  return "\"" + s + "\"";
#endif
}

// Output paths are made absolute because the generated script changes into
// the scratch directory before plotting (see runGnuplot).
std::string quoteOutput(const std::string& path) {
  std::error_code ec;
  const fs::path abs = fs::absolute(path, ec);
  return quote(ec ? path : abs.generic_string());
}

// Data files backing one spectrum panel.
struct SpectrumFiles {
  std::string spec;
  std::string meas;
  std::string comp;
  std::string curves;
  int ncurves = 0;
};

SpectrumFiles writeSpectrumFiles(PlotRun& pr, const std::string& prefix,
                                 const std::vector<double>& wlNm,
                                 const SpectrumSet& set) {
  SpectrumFiles f;
  const std::size_t nw = wlNm.size();
  const int nc = static_cast<int>(set.curves.size());
  std::ostringstream dat, cur, meas, comp;
  for (std::size_t i = 0; i < nw; ++i) {
    const double m = i < set.mean.size() ? set.mean[i] : std::nan("");
    const double lo = i < set.low.size() ? set.low[i] : std::nan("");
    const double hi = i < set.high.size() ? set.high[i] : std::nan("");
    dat << num(wlNm[i]) << ' ' << num(m) << ' ' << num(lo) << ' ' << num(hi)
        << '\n';
    cur << num(wlNm[i]);
    for (int t = 0; t < nc; ++t) {
      const auto& c = set.curves[static_cast<std::size_t>(t)];
      cur << ' ' << num(i < c.size() ? c[i] : std::nan(""));
    }
    cur << '\n';
  }
  for (const auto& q : set.meas) meas << num(q.wlNm) << ' ' << num(q.value) << '\n';
  for (const auto& q : set.computed)
    comp << num(q.wlNm) << ' ' << num(q.value) << '\n';
  f.spec = pr.write(prefix + "_spec.dat", dat.str());
  f.curves = pr.write(prefix + "_curves.dat", cur.str());
  f.meas = pr.write(prefix + "_meas.dat", meas.str());
  f.comp = pr.write(prefix + "_comp.dat", comp.str());
  f.ncurves = nc;
  return f;
}

// Elementary solutions are drawn first (semi-transparent) so the ensemble
// mean and envelope appear on top of them, matching the size-distribution plot.
void appendSpectrumParts(std::vector<std::string>& parts,
                         const SpectrumFiles& f, const SpectrumSet& set) {
  const std::string sol = grayAlpha(bestLineAlpha(f.ncurves));
  // One `for` clause instead of one per curve keeps the generated `plot`
  // command short (see the note in plotResults about Windows line limits).
  if (f.ncurves > 0)
    parts.push_back("for [i=2:" + std::to_string(f.ncurves + 1) + "] " +
                    quote(f.curves) +
                    " u 1:i w l lw 0.9 lc rgb '" + sol + "' notitle");
  parts.push_back(quote(f.spec) + " u 1:2 w l lw 2.4 lc rgb '" + kColData +
                  "' t 'mean'");
  parts.push_back(std::string("'' u 1:3 w l dt 2 lw 1.3 lc rgb '") + kColBand +
                  "' t 'low'");
  parts.push_back(std::string("'' u 1:4 w l dt 2 lw 1.3 lc rgb '") + kColBand +
                  "' t 'high'");
  if (!set.meas.empty())
    parts.push_back(quote(f.meas) + " u 1:2 w p pt 7 ps 1.25 lc rgb '" + kColMeas +
                    "' t 'measured'");
  if (!set.computed.empty())
    parts.push_back(quote(f.comp) + " u 1:2 w p pt 6 ps 1.25 lc rgb '" + kColComp +
                    "' t 'computed'");
}

// Y-axis configuration for spectrum panels. alpha/beta span orders of
// magnitude, so they use a log axis with scientific tick labels in the form
// 2.0x10^{-4}; the other panels keep plain numeric labels.
void applySpectrumYAxis(std::ostringstream& sc, bool sciY) {
  if (sciY) {
    sc << "set logscale y\n";
    sc << "set format y \"%.1tx10^{%T}\"\n";
  } else {
    sc << "unset logscale y\n";
    sc << "set format y \"%g\"\n";
  }
}

}  // namespace

std::string plotFormatExt(const std::string& fmt) {
  if (fmt == "pdf") return "pdf";
  if (fmt == "svg") return "svg";
  return "png";
}

std::string spectrumPlotPath(const std::string& base,
                             const std::string& suffix,
                             const std::string& fmt) {
  fs::path p(base);
  std::string ext = p.extension().string();
  fs::path stem = p;
  if (!ext.empty()) stem.replace_extension();
  std::string out = stem.string() + "_" + suffix;
  if (ext.empty()) ext = "." + plotFormatExt(fmt);
  return out + ext;
}

bool internalPlottingAvailable() {
#ifdef CSOLVE_PLOT_INTERNAL
  return true;
#else
  return false;
#endif
}

bool gnuplotAvailable() {
  const int rc = std::system("gnuplot --version >/dev/null 2>&1");
  return rc == 0;
}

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
                 const std::vector<double>& gFit, double mRe, double mIm) {
#ifdef CSOLVE_PLOT_INTERNAL
  if (po.backend == PlotBackend::Internal)
    return plotResultsInternal(po, outPath, rGrid, nTrue, nAvg, nAvgRaw, nLow,
                               nHigh, vCum, nBest, nBestCount, ch, g1, gFit,
                               mRe, mIm);
#endif
  PlotRun pr(po.keepFiles);
  (void)nTrue;
  (void)nAvgRaw;
  std::ostringstream dist, best, vol, chan;
  const std::size_t nr = rGrid.size();
  for (std::size_t i = 0; i < nr; ++i) {
    const double r = rGrid[i];
    const double mean = i < nAvg.size() ? nAvg[i] : std::nan("");
    const double lo = i < nLow.size() ? nLow[i] : std::nan("");
    const double hi = i < nHigh.size() ? nHigh[i] : std::nan("");
    if (!(r > 0)) continue;
    dist << num(r) << ' ' << num(mean / kCm3PerM3) << ' '
         << num(lo / kCm3PerM3) << ' ' << num(hi / kCm3PerM3) << '\n';
    const double v = i < vCum.size() ? vCum[i] : std::nan("");
    vol << num(r) << ' ' << num(v / kCm3PerM3) << '\n';
  }
  int nbest = 0;
  for (const auto& s : nBest) {
    if (nBestCount > 0 && nbest >= nBestCount) break;
    ++nbest;
    (void)s;
  }
  if (po.bestLimit > 0 && nbest > po.bestLimit) nbest = po.bestLimit;
  for (std::size_t i = 0; i < nr; ++i) {
    if (!(rGrid[i] > 0)) continue;
    best << num(rGrid[i]);
    for (int t = 0; t < nbest; ++t) {
      const auto& s = nBest[static_cast<std::size_t>(t)];
      const double v = i < s.size() ? s[i] : std::nan("");
      best << ' ' << num(v / kCm3PerM3);
    }
    best << '\n';
  }
  for (std::size_t j = 0; j < ch.size(); ++j)
    chan << (j + 1) << ' ' << num(g1[j]) << ' ' << num(gFit[j]) << '\n';

  const std::string fDist = pr.write("dist.dat", dist.str());
  const std::string fBest = pr.write("best.dat", best.str());
  const std::string fVol = pr.write("vol.dat", vol.str());
  const std::string fChan = pr.write("chan.dat", chan.str());

  std::ostringstream sc;
  sc << "set encoding utf8\n";
  sc << "set datafile commentschars '#!'\n";
  sc << terminal(po) << '\n';
  sc << "set output " << quoteOutput(outPath) << '\n';
  applyStyle(sc, po);
  sc << "set multiplot layout 1,3 title '";
  if (isFinite(mRe) || isFinite(mIm))
    sc << "m = " << num(mRe) << (mIm >= 0 ? "+" : "") << num(mIm) << "j";
  else
    sc << "size distribution";
  sc << "'\n";
  // Equal top/bottom margins keep the plotting areas of all three panels at
  // the same height regardless of their (differently sized) tick labels.
  sc << "set tmargin 2.5\nset bmargin 7\n";
  sc << "set logscale x\nset xlabel 'r, um'\n";
  sc << "set ylabel 'dV/dln r, um3/cm3'\n";
  const std::string bestColor = grayAlpha(bestLineAlpha(nbest));
  sc << "plot ";
  // Individual solutions first (semi-transparent), so the mean and the
  // envelopes are drawn on top of them. A single `for` clause replaces one
  // clause per solution: on Windows gnuplot rejects overly long input lines,
  // and repeating the full data path for every solution exceeds that limit.
  bool wrote = false;
  if (nbest > 0) {
    wrote = true;
    sc << "for [i=2:" << (nbest + 1) << "] " << quote(fBest)
       << " u 1:i w l lw 1 lc rgb '" << bestColor << "' notitle";
  }
  if (wrote) sc << ", ";
  sc << quote(fDist) << " u 1:2 w lp lw 2.4 pt 7 ps 0.9 lc rgb '" << kColData
     << "' t 'mean', ";
  // '' reuses the previous data file, keeping the command line short.
  sc << "'' u 1:3 w lp dt 2 lw 1.3 pt 6 ps 0.6 lc rgb '" << kColBand
     << "' t 'lower', ";
  sc << "'' u 1:4 w lp dt 2 lw 1.3 pt 4 ps 0.6 lc rgb '" << kColBand
     << "' t 'upper'";
  sc << '\n';
  sc << "unset logscale x\nset xlabel 'r, um'\n";
  sc << "set ylabel 'V(r), um3/cm3'\n";
  sc << "plot " << quote(fVol) << " u 1:2 w lp lw 2.4 pt 7 ps 0.9 lc rgb '"
     << kColData << "' t 'V(r)'\n";
  sc << "set xlabel 'channel'\nset ylabel 'coefficient'\n";
  sc << "unset logscale x\nset xtics (";
  for (std::size_t j = 0; j < ch.size(); ++j) {
    if (j) sc << ", ";
    sc << "'" << channelLabel(ch[j]) << "' " << (j + 1);
  }
  sc << ") rotate by -30\n";
  sc << "plot " << quote(fChan) << " u 1:2 w p pt 7 ps 1.2 lc rgb '" << kColMeas
     << "' t 'g1', " << quote(fChan) << " u 1:3 w p pt 5 ps 1.2 lc rgb '"
     << kColData << "' t 'g fit'\n";
  sc << "unset multiplot\n";
  return runGnuplot(pr, sc.str(), po, outPath);
}

bool plotProfile(const PlotOptions& po, const std::string& outPath,
                 const std::vector<double>& rGrid,
                 const std::vector<double>& nAvg,
                 const std::vector<double>& nLow,
                 const std::vector<double>& nHigh,
                 const std::vector<double>& vCum,
                 const std::vector<std::vector<double>>& nBest,
                 int nBestCount, const std::vector<Channel>& ch,
                 const std::vector<double>& g1,
                 const std::vector<double>& gFit, double h) {
  // Reuse plotResults with an empty "true" curve; the altitude is encoded in
  // the channel panel title via mRe/mIm (title line above).
  (void)h;
  return plotResults(po, outPath, rGrid, {}, nAvg, nAvg, nLow, nHigh, vCum,
                     nBest, nBestCount, ch, g1, gFit,
                     std::numeric_limits<double>::quiet_NaN(),
                     std::numeric_limits<double>::quiet_NaN());
}

bool plotSpectraPanels(const PlotOptions& po, const std::string& outPath,
                       const Spectra& sp, double h) {
#ifdef CSOLVE_PLOT_INTERNAL
  if (po.backend == PlotBackend::Internal)
    return plotSpectraPanelsInternal(po, outPath, sp, h);
#endif
  const auto panels = spectrumPanels(sp);
  if (panels.empty()) return false;
  PlotRun pr(po.keepFiles);
  std::ostringstream sc;
  sc << "set encoding utf8\n";
  sc << "set datafile commentschars '#!'\n";
  sc << terminal(po) << '\n';
  sc << "set output " << quoteOutput(outPath) << '\n';
  applyStyle(sc, po);
  sc << "set multiplot layout 2,2 title 'spectra, H = " << num(h) << " m'\n";
  for (const auto& p : panels) {
    const SpectrumFiles f =
        writeSpectrumFiles(pr, "spec_" + p.suffix, sp.wlNm, *p.set);

    sc << "set xlabel 'λ, nm'\nset ylabel '" << p.ylabel << "'\n";
    applySpectrumYAxis(sc, p.sciY);
    std::vector<std::string> parts;
    appendSpectrumParts(parts, f, *p.set);
    sc << "plot ";
    for (std::size_t k = 0; k < parts.size(); ++k) {
      if (k) sc << ", ";
      sc << parts[k];
    }
    sc << '\n';
  }
  sc << "unset multiplot\n";
  return runGnuplot(pr, sc.str(), po, outPath);
}

bool plotSpectrumPanel(const PlotOptions& po, const std::string& outPath,
                       const std::vector<double>& wlNm,
                       const SpectrumPanelRef& p, double h) {
#ifdef CSOLVE_PLOT_INTERNAL
  if (po.backend == PlotBackend::Internal)
    return plotSpectrumPanelInternal(po, outPath, wlNm, p, h);
#endif
  if (p.set == nullptr) return false;
  PlotRun pr(po.keepFiles);
  const SpectrumFiles f = writeSpectrumFiles(pr, "spec", wlNm, *p.set);

  std::ostringstream sc;
  sc << "set encoding utf8\n";
  sc << "set datafile commentschars '#!'\n";
  sc << terminal(po) << '\n';
  sc << "set output " << quoteOutput(outPath) << '\n';
  applyStyle(sc, po);
  sc << "set title '" << p.title;
  if (isFinite(h)) sc << ", H = " << num(h) << " m";
  sc << "'\n";
  sc << "set xlabel 'λ, nm'\nset ylabel '" << p.ylabel << "'\n";
  applySpectrumYAxis(sc, p.sciY);
  std::vector<std::string> parts;
  appendSpectrumParts(parts, f, *p.set);
  sc << "plot ";
  for (std::size_t k = 0; k < parts.size(); ++k) {
    if (k) sc << ", ";
    sc << parts[k];
  }
  sc << '\n';
  return runGnuplot(pr, sc.str(), po, outPath);
}

bool plotRefractiveProfile(const PlotOptions& po, const std::string& outPath,
                           const std::vector<double>& alt,
                           const std::vector<double>& mRe,
                           const std::vector<double>& mIm) {
#ifdef CSOLVE_PLOT_INTERNAL
  if (po.backend == PlotBackend::Internal)
    return plotRefractiveProfileInternal(po, outPath, alt, mRe, mIm);
#endif
  PlotRun pr(po.keepFiles);
  std::ostringstream dat;
  for (std::size_t i = 0; i < alt.size(); ++i) {
    const double re = i < mRe.size() ? mRe[i] : std::nan("");
    const double im = i < mIm.size() ? mIm[i] : std::nan("");
    dat << num(alt[i]) << ' ' << num(re) << ' ' << num(im) << '\n';
  }
  const std::string f = pr.write("refr.dat", dat.str());
  std::ostringstream sc;
  sc << "set encoding utf8\n";
  sc << "set datafile commentschars '#!'\n";
  sc << terminal(po) << '\n';
  sc << "set output " << quoteOutput(outPath) << '\n';
  applyStyle(sc, po);
  sc << "set multiplot layout 1,2 title 'refractive index vs altitude'\n";
  // Altitude is the vertical axis in both panels so this figure reads like the
  // other vertical profiles; the refractive index runs along x.
  sc << "set ylabel 'H, m'\nset xlabel 'Re(m)'\n";
  sc << "plot " << quote(f) << " u 2:1 w lp lw 2.2 pt 7 ps 0.9 lc rgb '" << kColData
     << "' t 'Re(m)'\n";
  sc << "set xlabel 'Im(m)'\nunset ylabel\n";
  sc << "plot " << quote(f) << " u 3:1 w lp lw 2.2 pt 5 ps 0.9 lc rgb '" << kColAux
     << "' t 'Im(m)'\n";
  sc << "unset multiplot\n";
  return runGnuplot(pr, sc.str(), po, outPath);
}

bool plotProfilesStyled(const PlotOptions& po, const std::string& outPath,
                        const std::string& title, const std::string& xlabel,
                        int nSeries, const std::vector<double>& alt,
                        const std::vector<std::vector<double>>& vals,
                        const std::vector<std::string>& names,
                        const std::vector<bool>& dashed, bool logAuto) {
#ifdef CSOLVE_PLOT_INTERNAL
  if (po.backend == PlotBackend::Internal)
    return plotProfilesStyledInternal(po, outPath, title, xlabel, nSeries, alt,
                                      vals, names, dashed, logAuto);
#endif
  if (nSeries <= 0) return false;
  PlotRun pr(po.keepFiles);
  std::ostringstream dat;
  for (std::size_t i = 0; i < alt.size(); ++i) {
    dat << num(alt[i]);
    for (int s = 0; s < nSeries; ++s) {
      const auto& v = vals[static_cast<std::size_t>(s)];
      const double x = i < v.size() ? v[i] : std::nan("");
      dat << ' ' << num(x);
    }
    dat << '\n';
  }
  const std::string f = pr.write("series.dat", dat.str());
  std::ostringstream sc;
  sc << "set encoding utf8\n";
  sc << "set datafile commentschars '#!'\n";
  sc << terminal(po) << '\n';
  sc << "set output " << quoteOutput(outPath) << '\n';
  applyStyle(sc, po);
  sc << "set title '" << title << "'\n";
  sc << "set ylabel 'H, m'\nset xlabel '" << xlabel << "'\n";
  if (logAuto)
    sc << "set logscale x\n";
  else
    sc << "unset logscale x\n";
  // A single `plot` command keeps the SVG output to one document: gnuplot's
  // `replot` appends a fresh XML declaration and <svg> root to the file, which
  // browsers reject. To stay within gnuplot's small input-line buffer on
  // Windows (~2 KB), per-series style goes into separate `set linetype` lines
  // and `''` reuses the data file, so every plot clause stays short.
  for (int s = 0; s < nSeries; ++s) {
    sc << "set linetype " << (s + 1) << " lw 2.2 pt " << seriesPoint(s)
       << " ps 1.0 lc rgb '" << seriesColor(s) << "'";
    if (s < static_cast<int>(dashed.size()) &&
        dashed[static_cast<std::size_t>(s)])
      sc << " dt 2";
    sc << '\n';
  }
  sc << "plot ";
  for (int s = 0; s < nSeries; ++s) {
    if (s) sc << ", ";
    sc << (s == 0 ? quote(f) : std::string("''")) << " u " << (s + 2)
       << ":1 w lp lt " << (s + 1);
    const std::string nm =
        s < static_cast<int>(names.size()) ? names[static_cast<std::size_t>(s)]
                                           : "s" + std::to_string(s);
    sc << " t '" << nm << "'";
  }
  sc << '\n';
  return runGnuplot(pr, sc.str(), po, outPath);
}

}  // namespace csolve
