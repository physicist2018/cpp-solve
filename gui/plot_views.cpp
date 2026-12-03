// SPDX-License-Identifier: GPL-3.0-or-later
#include "plot_views.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include <imgui.h>
#include <implot.h>

#include "common.hpp"
#include "ensemble.hpp"
#include "report_doc.hpp"
#include "spectra.hpp"

namespace gui {

namespace {

constexpr double kPerM3 = 1e6;

std::vector<double> toCm3(const std::vector<double>& v) {
  std::vector<double> out(v.size());
  for (std::size_t i = 0; i < v.size(); ++i) out[i] = v[i] / kPerM3;
  return out;
}

std::vector<double> maskNonPositive(const std::vector<double>& v) {
  std::vector<double> out = v;
  for (double& x : out)
    if (!(x > 0.0) || !std::isfinite(x))
      x = std::numeric_limits<double>::quiet_NaN();
  return out;
}

bool anyFinite(const std::vector<double>& v) {
  for (double x : v)
    if (std::isfinite(x)) return true;
  return false;
}

bool anyFinite(const std::vector<std::vector<double>>& v) {
  for (const auto& s : v)
    if (anyFinite(s)) return true;
  return false;
}

// Labeled minor ticks for logarithmic X axes. ImPlot draws log minor grid
// lines but hides their labels; adding custom minor ticks with labels and
// keeping the default major ticks gives both.
struct LogTicks {
  std::vector<double> values;
  std::vector<std::string> labels;
  std::vector<const char*> ptrs;
  [[nodiscard]] bool empty() const { return values.empty(); }
};

LogTicks makeLogMinorTicks(double lo, double hi) {
  LogTicks out;
  if (!std::isfinite(lo) || !std::isfinite(hi) || !(lo > 0.0) ||
      !(hi > lo))
    return out;

  auto build = [&](bool sparse) {
    out.values.clear();
    out.labels.clear();
    out.ptrs.clear();
    const int eLo = static_cast<int>(std::floor(std::log10(lo)));
    const int eHi = static_cast<int>(std::ceil(std::log10(hi)));
    static const int mantissas[] = {2, 3, 4, 5, 6, 7, 8, 9};
    for (int e = eLo; e <= eHi; ++e) {
      for (int m : mantissas) {
        if (sparse && m != 2 && m != 5) continue;
        const double v = m * std::pow(10.0, e);
        if (v < lo * (1.0 - 1e-9) || v > hi * (1.0 + 1e-9)) continue;
        out.values.push_back(v);
        out.labels.push_back(csolve::formatG6(v));
      }
    }
    out.ptrs.reserve(out.labels.size());
    for (const std::string& s : out.labels) out.ptrs.push_back(s.c_str());
  };

  build(false);
  // Dense decades would overlap; fall back to the conventional 2 and 5.
  if (out.values.size() > 28) build(true);
  return out;
}

void applyLogMinorX(const LogTicks& ticks) {
  if (ticks.empty()) return;
  ImPlot::SetupAxisTicks(ImAxis_X1, ticks.values.data(),
                         static_cast<int>(ticks.values.size()),
                         ticks.ptrs.data(), true);
}

struct PosRange {
  double lo = std::numeric_limits<double>::infinity();
  double hi = -std::numeric_limits<double>::infinity();
  void add(double v) {
    if (!std::isfinite(v) || !(v > 0.0)) return;
    lo = std::min(lo, v);
    hi = std::max(hi, v);
  }
  [[nodiscard]] LogTicks ticks() const { return makeLogMinorTicks(lo, hi); }
};

const ImVec4 kMeanColor{0.12f, 0.31f, 0.47f, 1.0f};
const ImVec4 kBandColor{0.56f, 0.69f, 0.80f, 0.45f};
const ImVec4 kBandLineColor{0.33f, 0.52f, 0.71f, 1.0f};
const ImVec4 kMeasColor{0.75f, 0.22f, 0.17f, 1.0f};
const ImVec4 kFitColor{0.18f, 0.49f, 0.20f, 1.0f};
const ImVec4 kBestColor{0.45f, 0.45f, 0.45f, 0.18f};
const ImVec4 kTruthColor{0.55f, 0.25f, 0.60f, 1.0f};
const ImVec4 kCompColor{0.17f, 0.24f, 0.31f, 1.0f};
const ImVec4 kSummaryColors[] = {
    {0.12f, 0.31f, 0.47f, 1.0f}, {0.75f, 0.22f, 0.17f, 1.0f},
    {0.18f, 0.49f, 0.20f, 1.0f}, {0.17f, 0.24f, 0.31f, 1.0f},
    {0.55f, 0.25f, 0.60f, 1.0f}, {0.90f, 0.49f, 0.13f, 1.0f},
    {0.09f, 0.63f, 0.52f, 1.0f}, {0.45f, 0.45f, 0.45f, 1.0f}};

void drawProfileDistribution(const csolve::Profile& p,
                             const std::vector<double>& truth, bool logY,
                             bool showBest, int maxBest) {
  const int n = static_cast<int>(
      std::min({p.rGrid.size(), p.nAvg.size(), p.nLow.size(),
                p.nHigh.size()}));
  if (n <= 0) {
    ImGui::TextUnformatted("Нет данных распределения");
    return;
  }
  PosRange xr;
  for (double x : p.rGrid) xr.add(x);
  const LogTicks xTicks = xr.ticks();
  std::vector<double> y = toCm3(p.nAvg);
  std::vector<double> low = toCm3(p.nLow);
  std::vector<double> high = toCm3(p.nHigh);
  if (logY) {
    y = maskNonPositive(y);
    low = maskNonPositive(low);
    high = maskNonPositive(high);
  }

  // ImPlot keeps pointers to the data until EndPlot(), so every temporary
  // buffer must stay alive for the whole plot block.
  std::vector<std::vector<double>> bestCurves;
  if (showBest) {
    int count = static_cast<int>(p.nBest.size());
    if (maxBest > 0) count = std::min(count, maxBest);
    bestCurves.reserve(static_cast<std::size_t>(count));
    for (int k = 0; k < count; ++k) {
      const auto& curve = p.nBest[static_cast<std::size_t>(k)];
      if (static_cast<int>(curve.size()) < n) {
        bestCurves.emplace_back();
        continue;
      }
      std::vector<double> yy = toCm3(curve);
      if (logY) yy = maskNonPositive(yy);
      bestCurves.push_back(std::move(yy));
    }
  }
  std::vector<double> truthCm3;
  if (static_cast<int>(truth.size()) >= n && anyFinite(truth)) {
    truthCm3 = toCm3(truth);
    if (logY) truthCm3 = maskNonPositive(truthCm3);
  }
  std::vector<double> vcum;
  if (static_cast<int>(p.vCum.size()) >= n) vcum = toCm3(p.vCum);

  ImGui::TextUnformatted("Распределение dV/dln r");
  if (ImPlot::BeginPlot("##distribution", ImVec2(-1, 380))) {
    ImPlot::SetupAxes("r, µm", "dV/dln r, µm³/cm³");
    ImPlot::SetupAxisScale(ImAxis_X1, ImPlotScale_Log10);
    applyLogMinorX(xTicks);
    if (logY) ImPlot::SetupAxisScale(ImAxis_Y1, ImPlotScale_Log10);
    ImPlot::SetupLegend(ImPlotLocation_East, ImPlotLegendFlags_Outside);

    if (low.size() >= static_cast<std::size_t>(n) &&
        high.size() >= static_cast<std::size_t>(n)) {
      ImPlot::SetNextFillStyle(kBandColor);
      ImPlot::PlotShaded("##envelope", p.rGrid.data(), low.data(),
                         high.data(), n);
    }

    for (const auto& curve : bestCurves) {
      if (curve.empty()) continue;
      ImPlot::SetNextLineStyle(kBestColor, 1.0f);
      ImPlot::PlotLine("##best", p.rGrid.data(), curve.data(), n);
    }

    ImPlot::SetNextLineStyle(kMeanColor, 2.2f);
    ImPlot::PlotLine("Среднее", p.rGrid.data(), y.data(), n);

    if (!truthCm3.empty()) {
      ImPlot::SetNextLineStyle(kTruthColor, 2.0f);
      ImPlot::PlotLine("Истинное (демо)", p.rGrid.data(), truthCm3.data(), n);
    }
    ImPlot::EndPlot();
  }

  if (!vcum.empty()) {
    ImGui::TextUnformatted("Кумулятивный объём V(r)");
    if (ImPlot::BeginPlot("##vcum", ImVec2(-1, 260))) {
      ImPlot::SetupAxes("r, µm", "V(r), µm³/cm³");
      ImPlot::SetupAxisScale(ImAxis_X1, ImPlotScale_Log10);
      applyLogMinorX(xTicks);
      ImPlot::SetNextLineStyle(kFitColor, 2.0f);
      ImPlot::PlotLine("V(r)", p.rGrid.data(), vcum.data(), n);
      ImPlot::EndPlot();
    }
  }
}

void drawCoefficientsPlot(const csolve::Profile& p,
                          const std::vector<double>& g1,
                          const std::vector<std::string>& labels,
                          bool logY) {
  const int n = static_cast<int>(std::min(g1.size(), p.gFit.size()));
  if (n <= 0) {
    ImGui::TextUnformatted("Нет данных по каналам");
    return;
  }
  std::vector<double> x(static_cast<std::size_t>(n));
  std::vector<double> meas(static_cast<std::size_t>(n));
  std::vector<double> fit(static_cast<std::size_t>(n));
  std::vector<double> ticks(static_cast<std::size_t>(n));
  std::vector<std::string> labelStore(static_cast<std::size_t>(n));
  std::vector<const char*> cstr(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    x[static_cast<std::size_t>(i)] = i;
    ticks[static_cast<std::size_t>(i)] = i;
    meas[static_cast<std::size_t>(i)] = g1[static_cast<std::size_t>(i)];
    fit[static_cast<std::size_t>(i)] = p.gFit[static_cast<std::size_t>(i)];
    labelStore[static_cast<std::size_t>(i)] =
        i < static_cast<int>(labels.size()) ? labels[static_cast<std::size_t>(i)]
                                           : std::to_string(i + 1);
    cstr[static_cast<std::size_t>(i)] = labelStore[static_cast<std::size_t>(i)].c_str();
  }
  if (logY) {
    meas = maskNonPositive(meas);
    fit = maskNonPositive(fit);
  }

  ImGui::TextUnformatted("Измеренные и восстановленные коэффициенты");
  if (ImPlot::BeginPlot("##coefficients", ImVec2(-1, 360))) {
    ImPlot::SetupAxes("Канал", "Коэффициент");
    if (logY) ImPlot::SetupAxisScale(ImAxis_Y1, ImPlotScale_Log10);
    ImPlot::SetupAxisTicks(ImAxis_X1, ticks.data(), n, cstr.data(), false);
    ImPlot::SetupLegend(ImPlotLocation_East, ImPlotLegendFlags_Outside);
    ImPlot::SetNextLineStyle(kMeasColor, 2.0f);
    ImPlot::PlotLine("Измерено", x.data(), meas.data(), n);
    ImPlot::SetNextMarkerStyle(ImPlotMarker_Circle, 4.0f, kMeasColor);
    ImPlot::PlotScatter("##meas_points", x.data(), meas.data(), n);
    ImPlot::SetNextLineStyle(kFitColor, 2.0f);
    ImPlot::PlotLine("Восстановлено", x.data(), fit.data(), n);
    ImPlot::SetNextMarkerStyle(ImPlotMarker_Square, 4.0f, kFitColor);
    ImPlot::PlotScatter("##fit_points", x.data(), fit.data(), n);
    ImPlot::EndPlot();
  }

  if (ImGui::BeginTable("##coef_table", 4,
                        ImGuiTableFlags_Borders | ImGuiTableFlags_RowBg |
                            ImGuiTableFlags_SizingStretchProp)) {
    ImGui::TableSetupColumn("Канал");
    ImGui::TableSetupColumn("Измерено");
    ImGui::TableSetupColumn("Восстановлено");
    ImGui::TableSetupColumn("Отн. ошибка, %");
    ImGui::TableHeadersRow();
    for (int i = 0; i < n; ++i) {
      ImGui::TableNextRow();
      ImGui::TableNextColumn();
      ImGui::TextUnformatted(labelStore[static_cast<std::size_t>(i)].c_str());
      ImGui::TableNextColumn();
      ImGui::TextUnformatted(csolve::formatG6(meas[static_cast<std::size_t>(i)]).c_str());
      ImGui::TableNextColumn();
      ImGui::TextUnformatted(csolve::formatG6(fit[static_cast<std::size_t>(i)]).c_str());
      ImGui::TableNextColumn();
      const double m = g1[static_cast<std::size_t>(i)];
      const double f = p.gFit[static_cast<std::size_t>(i)];
      const double rel = (m != 0.0) ? 100.0 * std::abs(f - m) / std::abs(m)
                                    : std::numeric_limits<double>::quiet_NaN();
      ImGui::TextUnformatted(csolve::formatG6(rel).c_str());
    }
    ImGui::EndTable();
  }
}

void modeRow(const char* name, const csolve::CsMode& m) {
  ImGui::TableNextRow();
  ImGui::TableNextColumn();
  ImGui::TextUnformatted(name);
  ImGui::TableNextColumn();
  ImGui::Text("%s", csolve::formatG6(m.V / csolve::kCm3PerM3).c_str());
  ImGui::TableNextColumn();
  ImGui::Text("%s", csolve::formatG6(m.Rm).c_str());
  ImGui::TableNextColumn();
  ImGui::Text("%s", csolve::formatG6(m.Sigma).c_str());
  ImGui::TableNextColumn();
  ImGui::TextUnformatted(m.ok ? m.method.c_str() : "—");
}

void drawProfileSpectra(const csolve::Profile& p) {
  if (!p.spectra) {
    ImGui::TextUnformatted("Спектры не рассчитывались");
    return;
  }
  const csolve::Spectra& sp = *p.spectra;
  if (ImGui::BeginChild("##spectra_scroll")) {
    for (const csolve::SpectrumPanelRef& panel : csolve::spectrumPanels(sp)) {
      if (panel.set == nullptr || !panel.set->usable()) continue;
      ImGui::TextUnformatted(panel.title.c_str());
      const int n = static_cast<int>(
          std::min(sp.wlNm.size(), panel.set->mean.size()));
      std::vector<double> mean = panel.set->mean;
      std::vector<double> low = panel.set->low;
      std::vector<double> high = panel.set->high;
      std::vector<double> mx, my, cx, cy;
      for (const auto& pt : panel.set->meas) {
        if (!std::isfinite(pt.wlNm) || !std::isfinite(pt.value)) continue;
        if (panel.sciY && !(pt.value > 0.0)) continue;
        mx.push_back(pt.wlNm);
        my.push_back(pt.value);
      }
      for (const auto& pt : panel.set->computed) {
        if (!std::isfinite(pt.wlNm) || !std::isfinite(pt.value)) continue;
        if (panel.sciY && !(pt.value > 0.0)) continue;
        cx.push_back(pt.wlNm);
        cy.push_back(pt.value);
      }
      if (panel.sciY) {
        mean = maskNonPositive(mean);
        low = maskNonPositive(low);
        high = maskNonPositive(high);
      }
      if (ImPlot::BeginPlot(panel.suffix.empty() ? "##spectrum" : panel.suffix.c_str(),
                            ImVec2(-1, 260))) {
        ImPlot::SetupAxes("λ, нм", panel.ylabel.c_str());
        if (panel.sciY) ImPlot::SetupAxisScale(ImAxis_Y1, ImPlotScale_Log10);
        ImPlot::SetupLegend(ImPlotLocation_East, ImPlotLegendFlags_Outside);
        if (n > 0) {
          if (low.size() >= static_cast<std::size_t>(n) &&
              high.size() >= static_cast<std::size_t>(n)) {
            ImPlot::SetNextFillStyle(kBandColor);
            ImPlot::PlotShaded("##band", sp.wlNm.data(), low.data(),
                               high.data(), n);
            ImPlot::SetNextLineStyle(kBandLineColor, 1.2f);
            ImPlot::PlotLine("Нижняя огибающая", sp.wlNm.data(), low.data(), n);
            ImPlot::SetNextLineStyle(kBandLineColor, 1.2f);
            ImPlot::PlotLine("Верхняя огибающая", sp.wlNm.data(), high.data(),
                             n);
          }
          ImPlot::SetNextLineStyle(kMeanColor, 2.0f);
          ImPlot::PlotLine("Среднее", sp.wlNm.data(), mean.data(), n);
        }
        if (!mx.empty()) {
          ImPlot::SetNextMarkerStyle(ImPlotMarker_Circle, 5.0f, kMeasColor);
          ImPlot::PlotScatter("Измерено", mx.data(), my.data(),
                              static_cast<int>(mx.size()));
        }
        if (!cx.empty()) {
          ImPlot::SetNextMarkerStyle(ImPlotMarker_Square, 5.0f, kCompColor);
          ImPlot::PlotScatter("Расчёт по распределению", cx.data(), cy.data(),
                              static_cast<int>(cx.size()));
        }
        ImPlot::EndPlot();
      }
    }
  }
  ImGui::EndChild();
}

void drawProfileDepol(const csolve::Profile& p,
                      const std::vector<double>& depWl,
                      const std::vector<double>& depVal) {
  if (p.deltaL.empty() && depVal.empty()) {
    ImGui::TextUnformatted("Нет данных деполяризации");
    return;
  }
  std::vector<double> calcWl, measWl;
  calcWl.reserve(p.deltaLwl.size());
  for (double x : p.deltaLwl) calcWl.push_back(x * 1e3);
  measWl.reserve(depWl.size());
  for (double x : depWl) measWl.push_back(x * 1e3);
  const int nc = static_cast<int>(std::min(calcWl.size(), p.deltaL.size()));
  const int nm = static_cast<int>(std::min(measWl.size(), depVal.size()));

  ImGui::TextUnformatted("Линейная деполяризация δ_l");
  if (ImPlot::BeginPlot("##depol", ImVec2(-1, 360))) {
    ImPlot::SetupAxes("λ, нм", "δ_l, %");
    ImPlot::SetupLegend(ImPlotLocation_East, ImPlotLegendFlags_Outside);
    if (nc > 0) {
      ImPlot::SetNextLineStyle(kFitColor, 2.0f);
      ImPlot::PlotLine("Расчёт", calcWl.data(), p.deltaL.data(), nc);
      ImPlot::SetNextMarkerStyle(ImPlotMarker_Square, 4.0f, kFitColor);
      ImPlot::PlotScatter("##depol_calc_points", calcWl.data(), p.deltaL.data(),
                          nc);
    }
    if (nm > 0) {
      ImPlot::SetNextMarkerStyle(ImPlotMarker_Circle, 5.0f, kMeasColor);
      ImPlot::PlotScatter("Измерено", measWl.data(), depVal.data(), nm);
    }
    ImPlot::EndPlot();
  }
}

void plotVerticalSeries(const char* id, const char* title, const char* xlabel,
                        const std::vector<double>& alt,
                        const std::vector<std::vector<double>>& series,
                        const std::vector<std::string>& names, bool logX) {
  if (alt.empty() || !anyFinite(series)) return;
  const int n = static_cast<int>(alt.size());
  std::vector<std::vector<double>> display(series.size());
  PosRange xr;
  for (std::size_t k = 0; k < series.size(); ++k) {
    if (static_cast<int>(series[k].size()) < n || !anyFinite(series[k]))
      continue;
    display[k] = series[k];
    if (logX) display[k] = maskNonPositive(display[k]);
    if (logX)
      for (double v : display[k]) xr.add(v);
  }
  const LogTicks xTicks = logX ? xr.ticks() : LogTicks{};
  ImGui::TextUnformatted(title);
  if (ImPlot::BeginPlot(id, ImVec2(-1, 300))) {
    ImPlot::SetupAxes(xlabel, "H, м");
    if (logX) ImPlot::SetupAxisScale(ImAxis_X1, ImPlotScale_Log10);
    if (logX) applyLogMinorX(xTicks);
    ImPlot::SetupLegend(ImPlotLocation_East, ImPlotLegendFlags_Outside);
    const int nColors =
        static_cast<int>(sizeof(kSummaryColors) / sizeof(kSummaryColors[0]));
    int colorIndex = 0;
    for (std::size_t k = 0; k < display.size(); ++k) {
      if (display[k].empty()) continue;
      const std::string name =
          k < names.size() ? names[k] : std::to_string(k);
      const ImVec4 color =
          kSummaryColors[colorIndex % nColors];
      ++colorIndex;
      ImPlot::SetNextLineStyle(color, 1.8f);
      ImPlot::PlotLine(name.c_str(), display[k].data(), alt.data(), n);
      const std::string markerId = "##markers" + std::to_string(k);
      ImPlot::SetNextMarkerStyle(ImPlotMarker_Circle, 4.0f, color);
      ImPlot::PlotScatter(markerId.c_str(), display[k].data(), alt.data(), n);
    }
    ImPlot::EndPlot();
  }
}

std::vector<std::string> batchChannelLabels(const csolve::BatchResult& b) {
  std::vector<std::string> labels;
  labels.reserve(b.input.ch.size());
  for (const auto& ch : b.input.ch) {
    if (!ch.name.empty()) {
      labels.push_back(ch.name);
    } else {
      labels.push_back(std::string(ch.kind == csolve::ChKind::Beta ? "β " : "α ") +
                       csolve::formatG6(ch.wlUm * 1e3) + " нм");
    }
  }
  return labels;
}

}  // namespace

void drawDistribution(const csolve::RunResult& r, bool logY, bool showBest,
                      int maxBest) {
  drawProfileDistribution(r.profile, r.nTrue, logY, showBest, maxBest);
}

void drawCoefficients(const csolve::RunResult& r, bool logY) {
  std::vector<std::string> labels;
  labels.reserve(r.channels.size());
  for (const csolve::Channel& ch : r.channels) labels.push_back(ch.name());
  drawCoefficientsPlot(r.profile, r.g1, labels, logY);
}

void drawMoments(const csolve::RunResult& r) {
  const csolve::Profile& p = r.profile;
  if (ImGui::BeginTable("##moments", 2,
                        ImGuiTableFlags_Borders | ImGuiTableFlags_RowBg)) {
    ImGui::TableSetupColumn("Величина");
    ImGui::TableSetupColumn("Значение");
    ImGui::TableHeadersRow();
    auto row = [](const char* name, const std::string& value) {
      ImGui::TableNextRow();
      ImGui::TableNextColumn();
      ImGui::TextUnformatted(name);
      ImGui::TableNextColumn();
      ImGui::TextUnformatted(value.c_str());
    };
    row("Концентрация N, см⁻³", csolve::formatG6(p.moments.NCm3));
    row("Средний объём, µm³", csolve::formatG6(p.moments.VolMeanUm3));
    row("Объёмная концентрация, µm³/см³",
        csolve::formatG6(p.moments.VolConcUm3PerCm3));
    row("Эффективный радиус, µm", csolve::formatG6(p.moments.REffUm));
    row("Покрытие, µm",
        csolve::formatG6(p.moments.RCovMinUm) + " … " +
            csolve::formatG6(p.moments.RCovMaxUm));
    row("Доля покрытия", csolve::formatG6(p.moments.CovFrac));
    row("Средний m", csolve::formatG6(p.mRe) + " " +
                         (p.mIm >= 0 ? "+" : "") + csolve::formatG6(p.mIm) +
                         "j");
    ImGui::EndTable();
  }

  ImGui::Spacing();
  ImGui::TextUnformatted("Логнормальные моды");
  if (ImGui::BeginTable("##modes", 5,
                        ImGuiTableFlags_Borders | ImGuiTableFlags_RowBg)) {
    ImGui::TableSetupColumn("Мода");
    ImGui::TableSetupColumn("V, µm³/см³");
    ImGui::TableSetupColumn("r, µm");
    ImGui::TableSetupColumn("σ");
    ImGui::TableSetupColumn("Метод");
    ImGui::TableHeadersRow();
    modeRow("fine", p.modes.fine);
    modeRow("coarse", p.modes.coarse);
    modeRow("overall", p.modes.overall);
    ImGui::EndTable();
  }
}

void drawDepolarization(const csolve::RunResult& r) {
  drawProfileDepol(r.profile, r.depWl, r.depVal);
}

void drawSpectra(const csolve::RunResult& r) { drawProfileSpectra(r.profile); }

void drawEnsemble(const csolve::RunResult& r, int& selected) {
  const csolve::Solutions& s = r.sols;
  if (s.n == 0) {
    ImGui::TextUnformatted("Нет решений");
    return;
  }
  ImGui::Text("Решений в ансамбле: %d; окон: %d; m: %d", s.n, r.design.nW,
              r.design.nM);
  if (ImGui::BeginTable("##ensemble", 8,
                        ImGuiTableFlags_Borders | ImGuiTableFlags_RowBg |
                            ImGuiTableFlags_ScrollY |
                            ImGuiTableFlags_SizingStretchProp,
                        ImVec2(0, 320))) {
    ImGui::TableSetupScrollFreeze(0, 1);
    ImGui::TableSetupColumn("#");
    ImGui::TableSetupColumn("m");
    ImGui::TableSetupColumn("r0");
    ImGui::TableSetupColumn("r1");
    ImGui::TableSetupColumn("deg/bins");
    ImGui::TableSetupColumn("γ");
    ImGui::TableSetupColumn("err");
    ImGui::TableSetupColumn("sfrac");
    ImGui::TableHeadersRow();
    ImGuiListClipper clipper;
    clipper.Begin(s.n);
    while (clipper.Step()) {
      for (int i = clipper.DisplayStart; i < clipper.DisplayEnd; ++i) {
        const csolve::Solution& sol = s.sol[static_cast<std::size_t>(i)];
        ImGui::TableNextRow();
        ImGui::TableNextColumn();
        char id[32];
        std::snprintf(id, sizeof(id), "%d##sol%d", i + 1, i);
        if (ImGui::Selectable(id, selected == i)) selected = i;
        ImGui::TableNextColumn();
        ImGui::Text("%s%+.4gj", csolve::formatG6(sol.mRe).c_str(), sol.mIm);
        ImGui::TableNextColumn();
        ImGui::TextUnformatted(csolve::formatG6(sol.r0).c_str());
        ImGui::TableNextColumn();
        ImGui::TextUnformatted(csolve::formatG6(sol.r1).c_str());
        ImGui::TableNextColumn();
        ImGui::Text("%d / %d", sol.degree, sol.bins);
        ImGui::TableNextColumn();
        ImGui::TextUnformatted(csolve::formatG6(sol.gamma).c_str());
        ImGui::TableNextColumn();
        ImGui::TextUnformatted(csolve::formatG6(sol.err).c_str());
        ImGui::TableNextColumn();
        ImGui::TextUnformatted(csolve::formatG6(sol.sfrac).c_str());
      }
    }
    ImGui::EndTable();
  }

  if (selected < 0) selected = 0;
  if (selected >= s.n) selected = s.n - 1;
  const csolve::Solution& sol = s.sol[static_cast<std::size_t>(selected)];
  if (sol.geomIndex < 0 ||
      sol.geomIndex >= static_cast<int>(r.design.geom.size())) {
    return;
  }
  const csolve::Geom& g = r.design.geom[static_cast<std::size_t>(sol.geomIndex)];
  const int n = r.profile.nr;
  std::vector<double> curve(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i)
    curve[static_cast<std::size_t>(i)] =
        csolve::distAt(sol, g, r.profile.rGrid[static_cast<std::size_t>(i)]) /
        kPerM3;

  PosRange xr;
  for (double x : r.profile.rGrid) xr.add(x);
  const LogTicks xTicks = xr.ticks();
  ImGui::Text("Выбранное решение: r0 = %s, r1 = %s, γ = %s, err = %s",
              csolve::formatG6(sol.r0).c_str(),
              csolve::formatG6(sol.r1).c_str(),
              csolve::formatG6(sol.gamma).c_str(),
              csolve::formatG6(sol.err).c_str());
  if (ImPlot::BeginPlot("##selected_solution", ImVec2(-1, 300))) {
    ImPlot::SetupAxes("r, µm", "dV/dln r, µm³/cm³");
    ImPlot::SetupAxisScale(ImAxis_X1, ImPlotScale_Log10);
    applyLogMinorX(xTicks);
    ImPlot::SetupLegend(ImPlotLocation_East, ImPlotLegendFlags_Outside);
    const std::vector<double> mean = toCm3(r.profile.nAvg);
    ImPlot::SetNextLineStyle(kMeanColor, 2.0f);
    ImPlot::PlotLine("Среднее", r.profile.rGrid.data(), mean.data(), n);
    ImPlot::SetNextLineStyle(kMeasColor, 1.8f);
    ImPlot::PlotLine("Решение", r.profile.rGrid.data(), curve.data(), n);
    ImPlot::EndPlot();
  }
}

void drawDiagnostics(const csolve::RunResult& r, int& selectedM,
                     bool showCond) {
  const csolve::Design& d = r.design;
  if (d.nM == 0 || d.nW == 0) {
    ImGui::TextUnformatted("Нет данных диагностики");
    return;
  }
  if (selectedM < 0) selectedM = 0;
  if (selectedM >= d.nM) selectedM = d.nM - 1;
  if (d.nM > 1 && ImGui::BeginCombo("Модель m",
                                    (csolve::formatG6(d.mRe[static_cast<std::size_t>(selectedM)]) +
                                     " " +
                                     (d.mIm[static_cast<std::size_t>(selectedM)] >= 0 ? "+" : "") +
                                     csolve::formatG6(d.mIm[static_cast<std::size_t>(selectedM)]) +
                                     "j")
                                        .c_str())) {
    for (int i = 0; i < d.nM; ++i) {
      const std::string label =
          csolve::formatG6(d.mRe[static_cast<std::size_t>(i)]) + " " +
          (d.mIm[static_cast<std::size_t>(i)] >= 0 ? "+" : "") +
          csolve::formatG6(d.mIm[static_cast<std::size_t>(i)]) + "j";
      if (ImGui::Selectable(label.c_str(), i == selectedM)) selectedM = i;
    }
    ImGui::EndCombo();
  }

  std::set<double> r0set(d.r0.begin(), d.r0.end());
  std::set<double> r1set(d.r1.begin(), d.r1.end());
  std::vector<double> r0s(r0set.begin(), r0set.end());
  std::vector<double> r1s(r1set.begin(), r1set.end());
  const int n0 = static_cast<int>(r0s.size());
  const int n1 = static_cast<int>(r1s.size());
  if (n0 == 0 || n1 == 0) return;
  PosRange xr;
  for (double x : r0s) xr.add(x);
  const LogTicks xTicks = xr.ticks();

  std::map<double, int> r0idx, r1idx;
  for (int i = 0; i < n0; ++i) r0idx[r0s[static_cast<std::size_t>(i)]] = i;
  for (int i = 0; i < n1; ++i) r1idx[r1s[static_cast<std::size_t>(i)]] = i;

  std::vector<double> grid(static_cast<std::size_t>(n0 * n1),
                           std::numeric_limits<double>::quiet_NaN());
  for (int w = 0; w < d.nW; ++w) {
    const double r0 = d.r0[static_cast<std::size_t>(w)];
    const double r1 = d.r1[static_cast<std::size_t>(w)];
    const auto i0 = r0idx.find(r0);
    const auto i1 = r1idx.find(r1);
    if (i0 == r0idx.end() || i1 == r1idx.end()) continue;
    const double v = showCond
                         ? d.cond[static_cast<std::size_t>(selectedM * d.nW + w)]
                         : d.s0[static_cast<std::size_t>(selectedM * d.nW + w)];
    double plotv = v;
    if (showCond) {
      plotv = (v > 0 && std::isfinite(v)) ? std::log10(v)
                                          : std::numeric_limits<double>::quiet_NaN();
    }
    grid[static_cast<std::size_t>(i1->second * n0 + i0->second)] = plotv;
  }

  double lo = std::numeric_limits<double>::infinity();
  double hi = -std::numeric_limits<double>::infinity();
  for (double v : grid) {
    if (!std::isfinite(v)) continue;
    lo = std::min(lo, v);
    hi = std::max(hi, v);
  }
  if (!(hi >= lo)) {
    ImGui::TextUnformatted("Нет конечных значений");
    return;
  }

  std::vector<std::string> labelStore0, labelStore1;
  std::vector<const char*> ticks0, ticks1;
  for (double v : r0s) labelStore0.push_back(csolve::formatG6(v));
  for (double v : r1s) labelStore1.push_back(csolve::formatG6(v));
  for (const auto& s : labelStore0) ticks0.push_back(s.c_str());
  for (const auto& s : labelStore1) ticks1.push_back(s.c_str());

  ImGui::TextUnformatted(showCond ? "Обусловленность cond (log10)"
                                  : "Норма ||A|| (s0)");
  if (ImPlot::BeginPlot("##diag_heatmap", ImVec2(-1, 420))) {
    ImPlot::SetupAxes("r0, µm", "r1, µm");
    ImPlot::SetupAxisScale(ImAxis_X1, ImPlotScale_Log10);
    applyLogMinorX(xTicks);
    ImPlot::SetupAxisScale(ImAxis_Y1, ImPlotScale_Log10);
    ImPlot::SetupAxisTicks(ImAxis_X1, r0s.data(), n0, ticks0.data(), false);
    ImPlot::SetupAxisTicks(ImAxis_Y1, r1s.data(), n1, ticks1.data(), false);
    ImPlot::PlotHeatmap("##matrix", grid.data(), n1, n0, lo, hi, "%.2f",
                        ImPlotPoint(r0s.front(), r1s.front()),
                        ImPlotPoint(r0s.back(), r1s.back()));
    ImPlot::EndPlot();
  }
}

void drawBatchSummary(const csolve::BatchResult& b) {
  if (b.nAlt <= 0 || b.alt.empty()) {
    ImGui::TextUnformatted("Нет результатов batch");
    return;
  }
  std::vector<double> errPct(static_cast<std::size_t>(b.nAlt));
  for (int i = 0; i < b.nAlt; ++i)
    errPct[static_cast<std::size_t>(i)] =
        b.err[static_cast<std::size_t>(i)] * 100.0;

  if (ImGui::BeginChild("##batch_plots")) {
    plotVerticalSeries("##b_err", "Средняя относительная ошибка, %", "Err, %",
                       b.alt, {errPct}, {"Err"}, true);
    plotVerticalSeries("##b_vol", "Объёмная концентрация мод", "V, µm³/см³",
                       b.alt, {b.V, b.Vc, b.Vf}, {"V", "Vc", "Vf"}, true);
    plotVerticalSeries("##b_radii", "Радиусы мод", "r, µm", b.alt,
                       {b.rmf, b.rmc, b.reff}, {"rmf", "rmc", "reff"}, true);
    plotVerticalSeries("##b_N", "Счётная концентрация", "N, см⁻³", b.alt,
                       {b.Nc}, {"N"}, true);
    plotVerticalSeries("##b_sigma", "Ширины логнормальных мод", "σ", b.alt,
                       {b.sgf, b.sgc, b.sgo}, {"σf", "σc", "σ"}, false);

    if (b.nl > 0 && b.S.size() >= static_cast<std::size_t>(b.nl * b.nAlt)) {
      std::vector<std::vector<double>> series;
      std::vector<std::string> names;
      const int kmax = std::min(b.nl, 8);
      for (int k = 0; k < kmax; ++k) {
        std::vector<double> col(static_cast<std::size_t>(b.nAlt));
        for (int i = 0; i < b.nAlt; ++i)
          col[static_cast<std::size_t>(i)] =
              b.S[static_cast<std::size_t>(k * b.nAlt + i)];
        series.push_back(std::move(col));
        const std::string wl =
            k < static_cast<int>(b.commonWlNm.size())
                ? csolve::formatG6(b.commonWlNm[static_cast<std::size_t>(k)])
                : std::to_string(k + 1);
        names.push_back("S(" + wl + " нм)");
      }
      plotVerticalSeries("##b_S", "Лидарное отношение S = α/β", "S, ср", b.alt,
                         series, names, true);
    }

    if (!b.dpol.empty() || !b.dpolMeas.empty()) {
      std::vector<std::vector<double>> series = b.dpol;
      std::vector<std::string> names;
      for (double wl : b.dpolWl)
        names.push_back("δ расч " + csolve::formatG6(wl * 1e3) + " нм");
      for (const auto& s : b.dpolMeas) {
        series.push_back(s);
      }
      for (double wl : b.dpolMeasWl)
        names.push_back("δ изм " + csolve::formatG6(wl * 1e3) + " нм");
      plotVerticalSeries("##b_dpol", "Линейная деполяризация δ_l", "δ_l, %",
                         b.alt, series, names, false);
    }

    if (static_cast<int>(b.sfVolMean.size()) == b.nAlt) {
      plotVerticalSeries("##b_sfrac", "Доля сфер по объёму", "sfrac", b.alt,
                         {b.sfVolMean, b.sfVolLow, b.sfVolHigh},
                         {"sfrac", "низ", "верх"}, false);
    }
  }
  ImGui::EndChild();
}

void drawBatchTable(const csolve::BatchResult& b, int& selectedAlt) {
  if (b.nAlt <= 0) return;
  if (selectedAlt < 0) selectedAlt = 0;
  if (selectedAlt >= b.nAlt) selectedAlt = b.nAlt - 1;
  const bool withSfrac = static_cast<int>(b.sfVolMean.size()) == b.nAlt;
  const int columns = withSfrac ? 9 : 8;
  if (ImGui::BeginTable("##batch_table", columns,
                        ImGuiTableFlags_Borders | ImGuiTableFlags_RowBg |
                            ImGuiTableFlags_ScrollY |
                            ImGuiTableFlags_SizingStretchProp,
                        ImVec2(0, 300))) {
    ImGui::TableSetupScrollFreeze(0, 1);
    ImGui::TableSetupColumn("H, м");
    ImGui::TableSetupColumn("Err, %");
    ImGui::TableSetupColumn("V");
    ImGui::TableSetupColumn("Vc");
    ImGui::TableSetupColumn("Vf");
    ImGui::TableSetupColumn("N, см⁻³");
    ImGui::TableSetupColumn("reff, µm");
    ImGui::TableSetupColumn("m");
    if (withSfrac) ImGui::TableSetupColumn("sfrac");
    ImGui::TableHeadersRow();
    for (int i = 0; i < b.nAlt; ++i) {
      ImGui::TableNextRow();
      ImGui::TableNextColumn();
      char label[64];
      std::snprintf(label, sizeof(label), "%s##row%d",
                    csolve::formatG6(b.alt[static_cast<std::size_t>(i)]).c_str(),
                    i);
      if (ImGui::Selectable(label, selectedAlt == i)) selectedAlt = i;
      auto cell = [&](const std::vector<double>& v) {
        ImGui::TableNextColumn();
        const double x = i < static_cast<int>(v.size())
                             ? v[static_cast<std::size_t>(i)]
                             : std::numeric_limits<double>::quiet_NaN();
        ImGui::TextUnformatted(csolve::formatG6(x).c_str());
      };
      ImGui::TableNextColumn();
      {
        const double x = i < static_cast<int>(b.err.size())
                             ? b.err[static_cast<std::size_t>(i)] * 100.0
                             : std::numeric_limits<double>::quiet_NaN();
        ImGui::TextUnformatted(csolve::formatG6(x).c_str());
      }
      cell(b.V);
      cell(b.Vc);
      cell(b.Vf);
      cell(b.Nc);
      cell(b.reff);
      ImGui::TableNextColumn();
      const double re = i < static_cast<int>(b.mRe.size())
                            ? b.mRe[static_cast<std::size_t>(i)]
                            : std::numeric_limits<double>::quiet_NaN();
      const double im = i < static_cast<int>(b.mIm.size())
                            ? b.mIm[static_cast<std::size_t>(i)]
                            : std::numeric_limits<double>::quiet_NaN();
      ImGui::Text("%s%+.4gj", csolve::formatG6(re).c_str(), im);
      if (withSfrac) {
        ImGui::TableNextColumn();
        ImGui::TextUnformatted(
            csolve::formatG6(b.sfVolMean[static_cast<std::size_t>(i)]).c_str());
      }
    }
    ImGui::EndTable();
  }
}

void drawBatchAltitude(const csolve::BatchResult& b, int index,
                       bool distLogY, bool coefLogY, bool showBest,
                       int maxBest) {
  if (index < 0 || index >= static_cast<int>(b.profiles.size())) {
    ImGui::TextUnformatted("Выберите высоту в таблице");
    return;
  }
  const csolve::BatchProfileResult& bp =
      b.profiles[static_cast<std::size_t>(index)];
  ImGui::Text("Высота %s м", csolve::formatG6(bp.alt).c_str());
  drawProfileDistribution(bp.profile, {}, distLogY, showBest, maxBest);
  drawCoefficientsPlot(bp.profile, bp.g1, batchChannelLabels(b), coefLogY);
  // alpha, beta, lidar ratio and delta_l(lambda), with the same legend series.
  drawProfileSpectra(bp.profile);
}

}  // namespace gui
