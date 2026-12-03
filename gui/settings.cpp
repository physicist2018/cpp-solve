// SPDX-License-Identifier: GPL-3.0-or-later
#include "settings.hpp"

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <system_error>
#include <utility>

#if defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#elif defined(__APPLE__)
#include <mach-o/dyld.h>
#elif defined(__linux__)
#include <unistd.h>
#endif

#include "common.hpp"

namespace gui {

namespace {

namespace fs = std::filesystem;

std::string toUtf8(const fs::path& p) {
#if defined(__cpp_lib_char8_t)
  const auto u8 = p.u8string();
  return std::string(reinterpret_cast<const char*>(u8.data()), u8.size());
#else
  return p.u8string();
#endif
}

// Directory of the running executable; configuration lives next to it.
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

std::string oneLine(std::string value) {
  for (char& c : value)
    if (c == '\n' || c == '\r') c = ' ';
  return value;
}

std::string numStr(double value) {
  std::ostringstream out;
  out << std::setprecision(17) << value;
  return out.str();
}

std::string trim(const std::string& s) {
  const auto b = s.find_first_not_of(" \t\r\n");
  if (b == std::string::npos) return {};
  const auto e = s.find_last_not_of(" \t\r\n");
  return s.substr(b, e - b + 1);
}

bool parseBool(const std::string& s, bool fallback) {
  const std::string v = trim(s);
  if (v == "1" || v == "true" || v == "True" || v == "yes" || v == "on")
    return true;
  if (v == "0" || v == "false" || v == "False" || v == "no" || v == "off")
    return false;
  return fallback;
}

double parseNum(const std::string& s, double fallback) {
  const std::string v = trim(s);
  if (v.empty()) return fallback;
  errno = 0;
  char* end = nullptr;
  const double value = std::strtod(v.c_str(), &end);
  if (end != v.c_str() + v.size()) return fallback;
  return value;
}

int parseInt(const std::string& s, int fallback) {
  const std::string v = trim(s);
  if (v.empty()) return fallback;
  errno = 0;
  char* end = nullptr;
  const long value = std::strtol(v.c_str(), &end, 10);
  if (end != v.c_str() + v.size()) return fallback;
  return static_cast<int>(value);
}

bool split3(const std::string& text, std::string& a, std::string& b,
            std::string& c) {
  std::stringstream ss(text);
  return std::getline(ss, a, ',') && std::getline(ss, b, ',') &&
         std::getline(ss, c);
}

bool split2(const std::string& text, std::string& a, std::string& b) {
  std::stringstream ss(text);
  return std::getline(ss, a, ',') && std::getline(ss, b);
}

}  // namespace

fs::path configDir() {
  static const fs::path dir = [] {
    if (const char* override = std::getenv("CSOLVE_GUI_CONFIG");
        override != nullptr && *override != '\0')
      return fs::path(override);
    const fs::path exe = executableDir();
    if (!exe.empty()) return exe;
    std::error_code ec;
    const fs::path cwd = fs::current_path(ec);
    return ec ? fs::path(".") : cwd;
  }();
  return dir;
}

fs::path settingsPath() { return configDir() / "settings.ini"; }

std::string imguiIniPath() {
  return toUtf8(configDir() / "imgui.ini");
}

bool saveSettings(const GuiSettings& s, std::string* error) {
  std::error_code ec;
  fs::create_directories(configDir(), ec);
  if (ec) {
    if (error != nullptr)
      *error = "не удалось создать каталог настроек: " + ec.message();
    return false;
  }

  std::ostringstream out;
  auto put = [&](const std::string& key, const std::string& value) {
    out << key << '=' << oneLine(value) << '\n';
  };
  auto putB = [&](const char* key, bool value) {
    put(key, value ? "1" : "0");
  };
  auto putI = [&](const char* key, int value) {
    put(key, std::to_string(value));
  };
  auto putD = [&](const char* key, double value) {
    put(key, numStr(value));
  };

  putI("version", 1);
  const csolve::Args& a = s.args;
  put("data", a.data);
  put("tables", a.tables);
  put("type", a.type);
  putB("table_extrapolate", a.tableExtrapolate);
  putD("table_ref_wl", a.tableRefWl);
  putB("table_cback4pi", a.tableCback4pi);

  putI("method", static_cast<int>(a.method));
  putI("degree", a.degree);
  putI("n_basis", a.nBasis);
  putI("v_bins", a.vBins);
  putI("reg_order", a.regOrder);

  putD("r0_min", a.r0Min);
  putD("r0_max", a.r0Max);
  putI("nr0", a.nr0);
  putD("r1_min", a.r1Min);
  putD("r1_max", a.r1Max);
  putI("nr1", a.nr1);
  putD("min_ratio", a.minRatio);
  putD("best", a.best);

  putD("gamma_min", a.gammaMin);
  putD("gamma_max", a.gammaMax);
  putI("ngamma", a.ngamma);
  putI("gamma_select", static_cast<int>(a.gammaSelect));
  putD("gamma_rel", a.gammaRel);

  putB("nonneg", a.nonneg);
  putB("no_zero_boundary", a.noZeroBoundary);
  putB("no_smooth", a.noSmooth);
  putD("smooth_lam", a.smoothLam);
  putD("r_split", a.rSplit);
  putI("modes", static_cast<int>(a.modes));
  putB("absolute", a.absolute);

  putD("dx_max", a.dxMax);
  putI("nr_out", a.nrOut);
  putI("quad_order", a.quadOrder);
  putD("log_span", a.logSpan);
  putI("kernel_order", a.kernelOrder);
  putI("jobs", a.jobs);

  putB("has_m_real", a.hasMReal);
  putD("m_real", a.mReal);
  putB("has_m_imag", a.hasMImag);
  putD("m_imag", a.mImag);
  putD("noise", a.noise);
  putI("seed", a.seed);

  put("out_dir", a.outDir);
  put("out", a.out);
  put("json", a.json);
  put("report", a.report);
  put("plotting", a.plotting);
  put("plot_format", a.plotFormat);
  putD("plot_dpi", a.plotDpi);
  putD("plot_font_size", a.plotFontSize);
  putI("plot_best_limit", a.plotBestLimit);
  putB("no_plot", a.noPlot);
  putB("keep_plot_tmp", a.keepPlotTmp);

  putB("spectra", a.spectra);
  putI("spectrum_points", a.spectrumPoints);
  putD("spectrum_wl_min", a.spectrumWlMin);
  putD("spectrum_wl_max", a.spectrumWlMax);

  putB("depol_ratio_cons", a.depolRatioCons);
  putB("depol_ratio_explicit", a.depolRatioExplicit);
  putD("depol_ratio_w", a.depolRatioW);
  putI("depol_ratio_mode", static_cast<int>(a.depolRatioMode));

  put("batch", a.batch);
  put("batch_out_dir", a.batchOutDir);
  putD("batch_thin", a.batchThin);
  putB("lidar_ratio_cons", a.lidarRatioCons);
  putD("lidar_ratio_w", a.lidarRatioW);
  putI("lidar_ratio_iter", a.lidarRatioIter);

  putD("sphere_frac", a.sphereFrac);
  putB("sphere_frac_set", a.sphereFracSet);
  putD("sfrac_min", a.sfracMin);
  putD("sfrac_max", a.sfracMax);
  putI("n_sfrac", a.nSfrac);

  putB("demo", s.demo);
  putB("batch_mode", s.batchMode);
  put("json_path", s.jsonPath);
  put("batch_path", s.batchPath);
  putB("dist_log_y", s.distLogY);
  putB("coef_log_y", s.coefLogY);
  putB("show_best", s.showBest);
  putB("show_cond", s.showCond);
  putB("log_auto_scroll", s.logAutoScroll);
  putI("max_best", s.maxBest);
  putI("selected_solution", s.selectedSolution);
  putI("selected_alt", s.selectedAlt);
  putI("selected_m", s.selectedM);

  putB("input_has_m_re", s.input.hasMRe);
  putD("input_m_re", s.input.mRe);
  putB("input_has_m_imag", s.input.hasMIm);
  putD("input_m_imag", s.input.mIm);
  putI("input_channels", static_cast<int>(s.input.channels.size()));
  for (std::size_t i = 0; i < s.input.channels.size(); ++i) {
    const csolve::Channel& ch = s.input.channels[i];
    const double g1 = i < s.input.g1.size()
                          ? s.input.g1[i]
                          : std::numeric_limits<double>::quiet_NaN();
    put("input_channel_" + std::to_string(i),
        std::to_string(static_cast<int>(ch.kind)) + "," + numStr(ch.wlUm) +
            "," + numStr(g1));
  }
  putI("input_dep", static_cast<int>(s.input.depWl.size()));
  for (std::size_t i = 0; i < s.input.depWl.size(); ++i) {
    const double value = i < s.input.depVal.size()
                             ? s.input.depVal[i]
                             : std::numeric_limits<double>::quiet_NaN();
    put("input_dep_" + std::to_string(i),
        numStr(s.input.depWl[i]) + "," + numStr(value));
  }

  std::ofstream file(settingsPath(), std::ios::binary | std::ios::trunc);
  if (!file) {
    if (error != nullptr)
      *error = "не удалось открыть файл настроек: " +
               toUtf8(settingsPath());
    return false;
  }
  file << out.str();
  if (!file) {
    if (error != nullptr)
      *error = "не удалось записать файл настроек: " +
               toUtf8(settingsPath());
    return false;
  }
  return true;
}

bool loadSettings(GuiSettings& s, std::string* error) {
  std::ifstream file(settingsPath(), std::ios::binary);
  if (!file) return false;

  std::map<std::string, std::string> kv;
  std::string line;
  while (std::getline(file, line)) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    if (line.empty() || line[0] == '#') continue;
    const std::size_t pos = line.find('=');
    if (pos == std::string::npos) continue;
    kv[line.substr(0, pos)] = line.substr(pos + 1);
  }

  auto has = [&](const char* key) { return kv.find(key) != kv.end(); };
  auto get = [&](const char* key, const std::string& fallback) {
    const auto it = kv.find(key);
    return it == kv.end() ? fallback : it->second;
  };
  auto getB = [&](const char* key, bool fallback) {
    return has(key) ? parseBool(get(key, ""), fallback) : fallback;
  };
  auto getI = [&](const char* key, int fallback) {
    return has(key) ? parseInt(get(key, ""), fallback) : fallback;
  };
  auto getD = [&](const char* key, double fallback) {
    return has(key) ? parseNum(get(key, ""), fallback) : fallback;
  };
  auto getS = [&](const char* key, const std::string& fallback) {
    return get(key, fallback);
  };

  csolve::Args a = s.args;
  a.data = getS("data", a.data);
  a.tables = getS("tables", a.tables);
  a.type = getS("type", a.type);
  a.tableExtrapolate = getB("table_extrapolate", a.tableExtrapolate);
  a.tableRefWl = getD("table_ref_wl", a.tableRefWl);
  a.tableCback4pi = getB("table_cback4pi", a.tableCback4pi);

  const int method = getI("method", static_cast<int>(a.method));
  a.method = method == 1 ? csolve::Method::Spline : csolve::Method::Monotone;
  a.degree = getI("degree", a.degree);
  a.nBasis = getI("n_basis", a.nBasis);
  a.vBins = getI("v_bins", a.vBins);
  a.regOrder = getI("reg_order", a.regOrder);

  a.r0Min = getD("r0_min", a.r0Min);
  a.r0Max = getD("r0_max", a.r0Max);
  a.nr0 = getI("nr0", a.nr0);
  a.r1Min = getD("r1_min", a.r1Min);
  a.r1Max = getD("r1_max", a.r1Max);
  a.nr1 = getI("nr1", a.nr1);
  a.minRatio = getD("min_ratio", a.minRatio);
  a.best = getD("best", a.best);

  a.gammaMin = getD("gamma_min", a.gammaMin);
  a.gammaMax = getD("gamma_max", a.gammaMax);
  a.ngamma = getI("ngamma", a.ngamma);
  a.gammaSelect = static_cast<csolve::GammaSelect>(std::clamp(
      getI("gamma_select", static_cast<int>(a.gammaSelect)), 0, 2));
  a.gammaRel = getD("gamma_rel", a.gammaRel);

  a.nonneg = getB("nonneg", a.nonneg);
  a.noZeroBoundary = getB("no_zero_boundary", a.noZeroBoundary);
  a.noSmooth = getB("no_smooth", a.noSmooth);
  a.smoothLam = getD("smooth_lam", a.smoothLam);
  a.rSplit = getD("r_split", a.rSplit);
  a.modes = static_cast<csolve::ModesKind>(std::clamp(
      getI("modes", static_cast<int>(a.modes)), 0, 2));
  a.absolute = getB("absolute", a.absolute);

  a.dxMax = getD("dx_max", a.dxMax);
  a.nrOut = getI("nr_out", a.nrOut);
  a.quadOrder = getI("quad_order", a.quadOrder);
  a.logSpan = getD("log_span", a.logSpan);
  a.kernelOrder = getI("kernel_order", a.kernelOrder);
  a.jobs = getI("jobs", a.jobs);

  a.hasMReal = getB("has_m_real", a.hasMReal);
  a.mReal = getD("m_real", a.mReal);
  a.hasMImag = getB("has_m_imag", a.hasMImag);
  a.mImag = getD("m_imag", a.mImag);
  a.noise = getD("noise", a.noise);
  a.seed = getI("seed", a.seed);

  a.outDir = getS("out_dir", a.outDir);
  a.out = getS("out", a.out);
  a.json = getS("json", a.json);
  a.report = getS("report", a.report);
  a.plotting = getS("plotting", a.plotting);
  a.plotFormat = getS("plot_format", a.plotFormat);
  a.plotDpi = getD("plot_dpi", a.plotDpi);
  a.plotFontSize = getD("plot_font_size", a.plotFontSize);
  a.plotBestLimit = getI("plot_best_limit", a.plotBestLimit);
  a.noPlot = getB("no_plot", a.noPlot);
  a.keepPlotTmp = getB("keep_plot_tmp", a.keepPlotTmp);

  a.spectra = getB("spectra", a.spectra);
  a.spectrumPoints = getI("spectrum_points", a.spectrumPoints);
  a.spectrumWlMin = getD("spectrum_wl_min", a.spectrumWlMin);
  a.spectrumWlMax = getD("spectrum_wl_max", a.spectrumWlMax);

  a.depolRatioCons = getB("depol_ratio_cons", a.depolRatioCons);
  a.depolRatioExplicit = getB("depol_ratio_explicit", a.depolRatioExplicit);
  a.depolRatioW = getD("depol_ratio_w", a.depolRatioW);
  a.depolRatioMode = static_cast<csolve::DepolMode>(std::clamp(
      getI("depol_ratio_mode", static_cast<int>(a.depolRatioMode)), 0, 1));

  a.batch = getS("batch", a.batch);
  a.batchOutDir = getS("batch_out_dir", a.batchOutDir);
  a.batchThin = getD("batch_thin", a.batchThin);
  a.lidarRatioCons = getB("lidar_ratio_cons", a.lidarRatioCons);
  a.lidarRatioW = getD("lidar_ratio_w", a.lidarRatioW);
  a.lidarRatioIter = getI("lidar_ratio_iter", a.lidarRatioIter);

  a.sphereFrac = getD("sphere_frac", a.sphereFrac);
  a.sphereFracSet = getB("sphere_frac_set", a.sphereFracSet);
  a.sfracMin = getD("sfrac_min", a.sfracMin);
  a.sfracMax = getD("sfrac_max", a.sfracMax);
  a.nSfrac = getI("n_sfrac", a.nSfrac);

  s.demo = getB("demo", s.demo);
  s.batchMode = getB("batch_mode", s.batchMode);
  s.jsonPath = getS("json_path", s.jsonPath);
  s.batchPath = getS("batch_path", s.batchPath);
  s.distLogY = getB("dist_log_y", s.distLogY);
  s.coefLogY = getB("coef_log_y", s.coefLogY);
  s.showBest = getB("show_best", s.showBest);
  s.showCond = getB("show_cond", s.showCond);
  s.logAutoScroll = getB("log_auto_scroll", s.logAutoScroll);
  s.maxBest = std::clamp(getI("max_best", s.maxBest), 0, 100);
  s.selectedSolution = std::max(0, getI("selected_solution", 0));
  s.selectedAlt = std::max(0, getI("selected_alt", 0));
  s.selectedM = std::max(0, getI("selected_m", 0));

  s.input = csolve::MeasurementInput{};
  s.input.hasMRe = getB("input_has_m_re", false);
  s.input.mRe = getD("input_m_re", 0.0);
  s.input.hasMIm = getB("input_has_m_imag", false);
  s.input.mIm = getD("input_m_imag", 0.0);
  const int channels = std::clamp(getI("input_channels", 0), 0,
                                  csolve::kMaxChannels);
  for (int i = 0; i < channels; ++i) {
    const std::string key = "input_channel_" + std::to_string(i);
    std::string kind, wl, g1;
    if (!split3(get(key.c_str(), ""), kind, wl, g1)) continue;
    csolve::Channel ch;
    ch.kind = parseInt(kind, 0) == 0 ? csolve::ChKind::Alpha
                                     : csolve::ChKind::Beta;
    ch.wlUm = parseNum(wl, 0.0);
    ch.refWlUm = csolve::kTableRefWlUm;
    ch.cbackScale = 1.0;
    s.input.channels.push_back(ch);
    s.input.g1.push_back(parseNum(g1, 0.0));
  }
  const int dep = std::clamp(getI("input_dep", 0), 0, 64);
  for (int i = 0; i < dep; ++i) {
    const std::string key = "input_dep_" + std::to_string(i);
    std::string wl, value;
    if (!split2(get(key.c_str(), ""), wl, value)) continue;
    s.input.depWl.push_back(parseNum(wl, 0.0));
    s.input.depVal.push_back(parseNum(value, 0.0));
  }

  s.args = a;
  if (error != nullptr) error->clear();
  return true;
}

}  // namespace gui
