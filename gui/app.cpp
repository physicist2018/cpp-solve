// SPDX-License-Identifier: GPL-3.0-or-later
#include "app.hpp"

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <imgui.h>
#include <imgui_stdlib.h>

#include "common.hpp"
#include "console.hpp"
#include "mixture.hpp"
#include "plot.hpp"
#include "plot_views.hpp"
#include "settings.hpp"

namespace gui {

namespace {

namespace fs = std::filesystem;

const char* stageName(csolve::Stage s) {
  switch (s) {
    case csolve::Stage::Prepare:
      return "Подготовка таблиц";
    case csolve::Stage::Design:
      return "Построение матриц";
    case csolve::Stage::Scan:
      return "Сканирование решений";
    case csolve::Stage::Output:
      return "Расчёт результатов";
    case csolve::Stage::Spectra:
      return "Спектры";
    case csolve::Stage::Done:
      return "Готово";
  }
  return "";
}

std::string readTextFile(const std::string& path) {
  std::ifstream in(pathFromUtf8(path), std::ios::binary);
  if (!in) throw std::runtime_error("failed to open file: " + path);
  std::ostringstream ss;
  ss << in.rdbuf();
  return ss.str();
}

void writeTextFile(const std::string& path, const std::string& text) {
  std::ofstream out(pathFromUtf8(path), std::ios::binary | std::ios::trunc);
  if (!out) throw std::runtime_error("failed to open file for writing: " + path);
  out << text;
}

int typeIndex(const std::string& type) {
  static const char* types[] = {"sphere",          "spheroid",
                                "agglomerate",     "agglomerate-cs",
                                "sphere+spheroid", "sphere+agglomerate"};
  for (int i = 0; i < IM_ARRAYSIZE(types); ++i)
    if (type == types[i]) return i;
  return 2;
}

std::string batchColumnName(const csolve::BatchChannel& ch) {
  if (!ch.name.empty()) return ch.name;
  return std::string(ch.kind == csolve::ChKind::Beta ? "b" : "a") +
         csolve::formatG6(ch.wlUm * 1e3);
}

}  // namespace

App::App(bool loadSettings) {
  args_.noPlot = true;  // the GUI draws plots itself; batch file plots opt-in
  args_.plotting = "internal";
  args_.plotFormat = "svg";
  jsonText_ = csolve::measurementJsonText(input_);
  if (loadSettings) loadSettingsFromDisk();
}

void App::shutdown() {
  job_.join();
  saveSettingsToDisk();
}

void App::loadSettingsFromDisk() {
  GuiSettings s;
  s.args = args_;
  s.input = input_;
  s.demo = demo_;
  s.batchMode = batchMode_;
  s.jsonPath = jsonPath_;
  s.batchPath = batchPath_;
  s.distLogY = distLogY_;
  s.coefLogY = coefLogY_;
  s.showBest = showBest_;
  s.showCond = showCond_;
  s.logAutoScroll = logAutoScroll_;
  s.maxBest = maxBest_;
  s.selectedSolution = selectedSolution_;
  s.selectedAlt = selectedAlt_;
  s.selectedM = selectedM_;

  std::string error;
  if (!loadSettings(s, &error)) {
    if (!error.empty())
      addLog("Не удалось загрузить настройки: " + error, true);
    return;
  }

  args_ = s.args;
  input_ = s.input;
  for (csolve::Channel& ch : input_.channels) {
    ch.tab = nullptr;
    if (!(ch.refWlUm > 0.0)) ch.refWlUm = csolve::kTableRefWlUm;
    if (!(ch.cbackScale > 0.0)) ch.cbackScale = 1.0;
  }
  if (input_.g1.size() < input_.channels.size())
    input_.g1.resize(input_.channels.size(), 0.0);
  if (input_.depVal.size() < input_.depWl.size())
    input_.depVal.resize(input_.depWl.size(),
                         std::numeric_limits<double>::quiet_NaN());

  demo_ = s.demo;
  batchMode_ = s.batchMode;
  jsonPath_ = s.jsonPath;
  batchPath_ = s.batchPath;
  if (jsonPath_.empty()) jsonPath_ = args_.data;
  if (batchPath_.empty()) batchPath_ = args_.batch;
  args_.data = jsonPath_;
  args_.batch = batchPath_;

  distLogY_ = s.distLogY;
  coefLogY_ = s.coefLogY;
  showBest_ = s.showBest;
  showCond_ = s.showCond;
  logAutoScroll_ = s.logAutoScroll;
  maxBest_ = s.maxBest;
  selectedSolution_ = s.selectedSolution;
  selectedAlt_ = s.selectedAlt;
  selectedM_ = s.selectedM;

  jsonText_ = csolve::measurementJsonText(input_);

  if (!batchPath_.empty()) {
    try {
      const std::string text = readTextFile(batchPath_);
      batchInput_ = csolve::parseBatchText(text, batchPath_);
      batchLoaded_ = true;
      batchText_ = text;
    } catch (const std::exception& e) {
      addLog("Не удалось восстановить batch-профиль: " +
                 std::string(e.what()),
             true);
    }
  }

  if (!demo_ && input_.channels.empty() && !jsonPath_.empty()) {
    try {
      const std::string text = readTextFile(jsonPath_);
      input_ = csolve::parseJsonInput(text, jsonPath_);
      jsonText_ = csolve::measurementJsonText(input_);
    } catch (const std::exception& e) {
      addLog("Не удалось восстановить JSON измерений: " +
                 std::string(e.what()),
             true);
    }
  }

  addLog("Настройки восстановлены");
}

void App::saveSettingsToDisk() {
  if (selfTest_) return;
  GuiSettings s;
  s.args = args_;
  s.input = input_;
  s.demo = demo_;
  s.batchMode = batchMode_;
  s.jsonPath = jsonPath_;
  s.batchPath = batchPath_;
  s.distLogY = distLogY_;
  s.coefLogY = coefLogY_;
  s.showBest = showBest_;
  s.showCond = showCond_;
  s.logAutoScroll = logAutoScroll_;
  s.maxBest = maxBest_;
  s.selectedSolution = selectedSolution_;
  s.selectedAlt = selectedAlt_;
  s.selectedM = selectedM_;
  s.args.data = jsonPath_;
  s.args.batch = batchPath_;

  std::string error;
  if (!saveSettings(s, &error)) {
    if (!settingsErrorLogged_) {
      addLog("Не удалось сохранить настройки: " + error, true);
      settingsErrorLogged_ = true;
    }
  } else {
    settingsErrorLogged_ = false;
  }
}

void App::startSelfTest() {
  selfTest_ = true;
  batchMode_ = false;
  demo_ = true;
  args_.type = "agglomerate";
  args_.nr0 = 2;
  args_.nr1 = 2;
  args_.ngamma = 1;
  args_.nrOut = 5;
  args_.spectra = false;
  args_.noPlot = true;
  startSingle();
}

bool App::selfTestFinished() const {
  return selfTest_ && !job_.running() && jobDrained_ &&
         (result_.has_value() || !error_.empty());
}

void App::setFontWarning(const std::string& text) {
  if (!text.empty()) addLog(text, true);
}

void App::addLog(std::string text, bool warning) {
  log_.push_back(LogLine{std::move(text), warning});
  while (log_.size() > 5000) log_.pop_front();
}

void App::setError(const std::string& text) {
  error_ = text;
  errorPopup_ = true;
  status_ = "Ошибка";
  addLog("error: " + text, true);
}

void App::drainJob() {
  for (LogLine& line : job_.takeLog()) log_.push_back(std::move(line));
  while (log_.size() > 5000) log_.pop_front();

  if (!job_.finished() || jobDrained_) return;
  job_.joinIfDone();
  bool got = false;
  if (auto r = job_.takeResult()) {
    result_ = std::move(r);
    batchResult_.reset();
    selectedSolution_ = 0;
    status_ = "Расчёт завершён";
    got = true;
    if (!selfTest_) saveSingleResult();
  }
  if (auto b = job_.takeBatchResult()) {
    batchResult_ = std::move(b);
    result_.reset();
    selectedAlt_ = 0;
    status_ = "Batch завершён";
    got = true;
  }
  const std::string err = job_.error();
  if (!err.empty()) setError(err);
  if (!got && err.empty()) status_ = "Остановлено";
  jobDrained_ = true;
}

void App::draw() {
  drainJob();

  // Periodic save protects against Cmd+Q / forced termination, where the
  // shutdown path may not run. A normal exit still saves in shutdown().
  const double now = csolve::nowSec();
  if (now - lastSettingsSave_ >= 2.0) {
    saveSettingsToDisk();
    lastSettingsSave_ = now;
  }

  if (!ImGui::GetIO().WantTextInput) {
    if (ImGui::IsKeyPressed(ImGuiKey_F5) && !job_.running()) {
      if (batchMode_)
        startBatch();
      else
        startSingle();
    }
    if (ImGui::IsKeyPressed(ImGuiKey_Escape) && job_.running()) job_.cancel();
  }

  drawParameters();
  drawResults();
  drawLog();
}

void App::drawMenuBar() {
  if (!ImGui::BeginMainMenuBar()) return;

  if (ImGui::BeginMenu("Файл")) {
    if (ImGui::MenuItem("Открыть JSON измерений…")) {
      pending_ = PendingDialog::OpenJson;
      dialog_.open(FileDialog::Mode::OpenFile, "Открыть JSON измерений",
                   {".json"}, jsonPath_);
    }
    if (ImGui::MenuItem("Сохранить JSON измерений…")) {
      pending_ = PendingDialog::SaveJson;
      dialog_.open(FileDialog::Mode::SaveFile, "Сохранить JSON измерений",
                   {".json"},
                   jsonPath_.empty() ? "measurements.json" : jsonPath_);
    }
    ImGui::Separator();
    if (ImGui::MenuItem("Открыть batch-профиль…")) {
      pending_ = PendingDialog::OpenBatch;
      dialog_.open(FileDialog::Mode::OpenFile, "Открыть batch-профиль",
                   {".txt"}, batchPath_);
    }
    if (ImGui::MenuItem("Сохранить batch-профиль…")) {
      pending_ = PendingDialog::SaveBatch;
      dialog_.open(FileDialog::Mode::SaveFile, "Сохранить batch-профиль",
                   {".txt"},
                   batchPath_.empty() ? "profile.txt" : batchPath_);
    }
    ImGui::Separator();
    if (ImGui::MenuItem("Экспорт результата JSON…", nullptr, false,
                        result_.has_value())) {
      pending_ = PendingDialog::ExportJson;
      dialog_.open(FileDialog::Mode::SaveFile, "Экспорт результата JSON",
                   {".json"}, "result.json");
    }
    if (ImGui::MenuItem("Экспорт графиков SVG…", nullptr, false,
                        result_.has_value())) {
      pending_ = PendingDialog::ExportPlots;
      dialog_.open(FileDialog::Mode::SaveFile, "Экспорт графиков SVG",
                   {".svg"}, "result.svg");
    }
    if (ImGui::MenuItem("Экспорт отчёта .docx/.odt…", nullptr, false,
                        result_.has_value())) {
      pending_ = PendingDialog::ExportReport;
      dialog_.open(FileDialog::Mode::SaveFile, "Экспорт отчёта",
                   {".docx", ".odt"}, "report.docx");
    }
    ImGui::Separator();
    if (ImGui::MenuItem("Выход")) quit_ = true;
    ImGui::EndMenu();
  }

  if (ImGui::BeginMenu("Расчёт")) {
    if (ImGui::MenuItem("Одиночный расчёт", "F5", !batchMode_, !job_.running())) {
      batchMode_ = false;
      startSingle();
    }
    if (ImGui::MenuItem("Batch-расчёт", nullptr, batchMode_, !job_.running())) {
      batchMode_ = true;
      startBatch();
    }
    if (ImGui::MenuItem("Отмена", "Esc", false, job_.running())) job_.cancel();
    ImGui::EndMenu();
  }

  if (ImGui::BeginMenu("Вид")) {
    if (ImGui::MenuItem("Сбросить раскладку")) resetLayout_ = true;
    ImGui::EndMenu();
  }

  if (ImGui::BeginMenu("Справка")) {
    if (ImGui::MenuItem("О программе")) aboutPopup_ = true;
    ImGui::EndMenu();
  }

  ImGui::EndMainMenuBar();
}

void App::drawParameters() {
  ImGui::Begin("Параметры");

  int mode = batchMode_ ? 1 : 0;
  const char* modes[] = {"Одиночный", "Batch"};
  if (ImGui::Combo("Режим", &mode, modes, IM_ARRAYSIZE(modes)))
    batchMode_ = (mode == 1);

  if (batchMode_) {
    ImGui::SeparatorText("Batch-профиль");
    ImGui::SetNextItemWidth(-60.0f);
    ImGui::InputText("Файл", &batchPath_);
    ImGui::SameLine();
    if (ImGui::Button("…##batch")) {
      pending_ = PendingDialog::OpenBatch;
      dialog_.open(FileDialog::Mode::OpenFile, "Открыть batch-профиль",
                   {".txt"}, batchPath_);
    }
    ImGui::TextDisabled("Результаты: %s",
                        args_.outDir.empty() ? "текущий каталог"
                                             : args_.outDir.c_str());
    ImGui::InputDouble("Сглаживание по высоте, м", &args_.batchThin, 0.0, 0.0,
                       "%.6g");
    ImGui::Checkbox("Ограничение S = α/β по высоте", &args_.lidarRatioCons);
    if (args_.lidarRatioCons) {
      ImGui::InputDouble("Вес ограничения S", &args_.lidarRatioW, 0.0, 0.0,
                         "%.6g");
      ImGui::InputInt("Итераций S", &args_.lidarRatioIter);
    }
    bool writePlots = !args_.noPlot;
    ImGui::Checkbox("Писать графики в файлы", &writePlots);
      args_.noPlot = !writePlots;
    if (batchLoaded_) {
      ImGui::Text("Высот: %d; каналов: %d; δ_l: %d", batchInput_.nAlt,
                  batchInput_.nch, batchInput_.ndep);
    } else {
      ImGui::TextDisabled("Профиль не загружен");
    }
  } else {
    ImGui::SeparatorText("Измерения");
    if (ImGui::RadioButton("Демо-данные", demo_)) demo_ = true;
    ImGui::SameLine();
    if (ImGui::RadioButton("Измерения", !demo_)) demo_ = false;
    if (!demo_) {
      ImGui::Text("JSON: %s",
                  jsonPath_.empty() ? "<редактор>" : jsonPath_.c_str());
      ImGui::Text("Каналов: %d", static_cast<int>(input_.channels.size()));
      if (ImGui::Button("Загрузить JSON…")) {
        pending_ = PendingDialog::OpenJson;
        dialog_.open(FileDialog::Mode::OpenFile, "Открыть JSON измерений",
                     {".json"}, jsonPath_);
      }
    }
  }

  ImGui::SeparatorText("Таблицы");
  int ti = typeIndex(args_.type);
  static const char* types[] = {"sphere",          "spheroid",
                                "agglomerate",     "agglomerate-cs",
                                "sphere+spheroid", "sphere+agglomerate"};
  if (ImGui::Combo("Набор", &ti, types, IM_ARRAYSIZE(types))) {
    args_.type = types[ti];
    if (!csolve::isMixedType(args_.type)) args_.sphereFracSet = false;
  }
  ImGui::SetNextItemWidth(-60.0f);
  ImGui::InputText("Каталог таблиц", &args_.tables);
  ImGui::SameLine();
  if (ImGui::Button("…##tables")) {
    pending_ = PendingDialog::TablesDir;
    dialog_.open(FileDialog::Mode::SelectDirectory, "Каталог таблиц", {},
                 args_.tables);
  }
  ImGui::Checkbox("Экстраполяция таблиц", &args_.tableExtrapolate);
  ImGui::InputDouble("Опорная λ таблиц, µm", &args_.tableRefWl, 0.0, 0.0,
                     "%.6g");
  ImGui::Checkbox("Cback = 4π", &args_.tableCback4pi);

  ImGui::SeparatorText("Метод");
  int mi = args_.method == csolve::Method::Monotone ? 0 : 1;
  const char* methods[] = {"monotone", "spline"};
  if (ImGui::Combo("Метод решения", &mi, methods, IM_ARRAYSIZE(methods)))
    args_.method = mi == 0 ? csolve::Method::Monotone : csolve::Method::Spline;
  if (args_.method == csolve::Method::Spline) {
    ImGui::InputInt("Степень B-сплайна", &args_.degree);
    ImGui::InputInt("Базисных функций", &args_.nBasis);
    bool zero = !args_.noZeroBoundary;
    if (ImGui::Checkbox("Нулевые границы", &zero)) args_.noZeroBoundary = !zero;
  } else {
    ImGui::InputInt("Бинов (0 = авто)", &args_.vBins);
  }
  ImGui::InputInt("Порядок регуляризации", &args_.regOrder);
  ImGui::InputInt("Порядок ядра", &args_.kernelOrder);

  ImGui::SeparatorText("Окна и γ");
  ImGui::InputDouble("r0 min, µm", &args_.r0Min, 0.0, 0.0, "%.6g");
  ImGui::InputDouble("r0 max, µm", &args_.r0Max, 0.0, 0.0, "%.6g");
  ImGui::InputInt("nr0", &args_.nr0);
  ImGui::InputDouble("r1 min, µm", &args_.r1Min, 0.0, 0.0, "%.6g");
  ImGui::InputDouble("r1 max, µm", &args_.r1Max, 0.0, 0.0, "%.6g");
  ImGui::InputInt("nr1", &args_.nr1);
  ImGui::InputDouble("min r1/r0", &args_.minRatio, 0.0, 0.0, "%.6g");
  ImGui::InputDouble("best (число или доля)", &args_.best, 0.0, 0.0, "%.6g");
  int gs = static_cast<int>(args_.gammaSelect);
  const char* gammas[] = {"fixed", "cv", "err"};
  if (ImGui::Combo("Выбор γ", &gs, gammas, IM_ARRAYSIZE(gammas)))
    args_.gammaSelect = static_cast<csolve::GammaSelect>(gs);
  if (args_.gammaSelect == csolve::GammaSelect::Fixed) {
    ImGui::InputDouble("γ rel", &args_.gammaRel, 0.0, 0.0, "%.6g");
  } else {
    ImGui::InputDouble("log10 γ min", &args_.gammaMin, 0.0, 0.0, "%.6g");
    ImGui::InputDouble("log10 γ max", &args_.gammaMax, 0.0, 0.0, "%.6g");
    ImGui::InputInt("ngamma", &args_.ngamma);
  }
  if (args_.method == csolve::Method::Monotone) {
    args_.nonneg = true;
    ImGui::BeginDisabled();
    bool v = true;
    ImGui::Checkbox("Неотрицательность (monotone)", &v);
    ImGui::EndDisabled();
  } else {
    ImGui::Checkbox("Неотрицательность", &args_.nonneg);
  }
  ImGui::Checkbox("Абсолютные остатки", &args_.absolute);

  ImGui::SeparatorText("Ограничения и спектры");
  ImGui::Checkbox("Сглаживание среднего", &args_.noSmooth);
  ImGui::InputDouble("λ сглаживания", &args_.smoothLam, 0.0, 0.0, "%.6g");
  ImGui::InputDouble("r split, µm", &args_.rSplit, 0.0, 0.0, "%.6g");
  int mk = static_cast<int>(args_.modes);
  const char* mks[] = {"auto", "fit", "stat"};
  if (ImGui::Combo("Моды", &mk, mks, IM_ARRAYSIZE(mks)))
    args_.modes = static_cast<csolve::ModesKind>(mk);
  ImGui::Checkbox("Ограничение δ_l", &args_.depolRatioCons);
  if (args_.depolRatioCons) {
    ImGui::InputDouble("Вес δ_l", &args_.depolRatioW, 0.0, 0.0, "%.6g");
    int dm = static_cast<int>(args_.depolRatioMode);
    const char* dms[] = {"func", "rank"};
    if (ImGui::Combo("Режим δ_l", &dm, dms, IM_ARRAYSIZE(dms)))
      args_.depolRatioMode = static_cast<csolve::DepolMode>(dm);
  }
  ImGui::Checkbox("Спектры", &args_.spectra);
  if (args_.spectra) {
    ImGui::InputInt("Точек спектра", &args_.spectrumPoints);
    ImGui::InputDouble("λ min, нм", &args_.spectrumWlMin, 0.0, 0.0, "%.6g");
    ImGui::InputDouble("λ max, нм", &args_.spectrumWlMax, 0.0, 0.0, "%.6g");
  }

  if (csolve::isMixedType(args_.type)) {
    ImGui::SeparatorText("Смесь sphere + X");
    if (ImGui::Checkbox("Фиксировать долю сфер", &args_.sphereFracSet) &&
        args_.sphereFracSet && !std::isfinite(args_.sphereFrac))
      args_.sphereFrac = 0.5;
    if (args_.sphereFracSet)
      ImGui::InputDouble("Доля сфер", &args_.sphereFrac, 0.0, 0.0, "%.6g");
    ImGui::InputDouble("sfrac min", &args_.sfracMin, 0.0, 0.0, "%.6g");
    ImGui::InputDouble("sfrac max", &args_.sfracMax, 0.0, 0.0, "%.6g");
    ImGui::InputInt("n sfrac", &args_.nSfrac);
  }

  ImGui::SeparatorText("Выход");
  ImGui::SetNextItemWidth(-60.0f);
  ImGui::InputText("Каталог результатов", &args_.outDir);
  ImGui::SameLine();
  if (ImGui::Button("…##outdir")) {
    pending_ = PendingDialog::OutDir;
    dialog_.open(FileDialog::Mode::SelectDirectory, "Каталог результатов", {},
                 args_.outDir);
  }
  ImGui::TextDisabled("Пусто — текущий каталог; используется в одиночном и batch режимах");
  int pl = args_.plotting == "internal" ? 1 : 0;
  const char* pls[] = {"gnuplot", "internal"};
  if (ImGui::Combo("Графики", &pl, pls, IM_ARRAYSIZE(pls)))
    args_.plotting = pls[pl];
  int pf = args_.plotFormat == "pdf" ? 0 : (args_.plotFormat == "png" ? 1 : 2);
  const char* pfs[] = {"pdf", "png", "svg"};
  if (ImGui::Combo("Формат", &pf, pfs, IM_ARRAYSIZE(pfs)))
    args_.plotFormat = pfs[pf];
  ImGui::InputInt("Макс. кривых best", &args_.plotBestLimit);

  ImGui::SeparatorText("Дополнительно");
  ImGui::InputDouble("dx max", &args_.dxMax, 0.0, 0.0, "%.6g");
  ImGui::InputInt("Точек r на выходе", &args_.nrOut);
  ImGui::InputInt("Порядок квадратуры", &args_.quadOrder);
  ImGui::InputDouble("log span", &args_.logSpan, 0.0, 0.0, "%.6g");
  if (demo_) {
    ImGui::Checkbox("Истинное m.real", &args_.hasMReal);
    if (args_.hasMReal)
      ImGui::InputDouble("m.real", &args_.mReal, 0.0, 0.0, "%.6g");
    ImGui::Checkbox("Истинное m.imag", &args_.hasMImag);
    if (args_.hasMImag)
      ImGui::InputDouble("m.imag", &args_.mImag, 0.0, 0.0, "%.6g");
    ImGui::InputDouble("Шум", &args_.noise, 0.0, 0.0, "%.6g");
    ImGui::InputInt("Seed", &args_.seed);
  }

  ImGui::Separator();
  ImGui::BeginDisabled(job_.running());
  if (ImGui::Button(batchMode_ ? "Запустить batch" : "Запустить расчёт",
                    ImVec2(-1, 0))) {
    if (batchMode_)
      startBatch();
    else
      startSingle();
  }
  ImGui::EndDisabled();
  if (job_.running() && ImGui::Button("Отмена", ImVec2(-1, 0))) job_.cancel();
  ImGui::TextWrapped("%s", status_.c_str());

  ImGui::End();
}

void App::drawLog() {
  ImGui::Begin("Лог");
  const csolve::Progress p = job_.progress();
  if (job_.running()) {
    ImGui::Text("Стадия: %s", stageName(p.stage));
    char overlay[64];
    if (p.fraction >= 0.0)
      std::snprintf(overlay, sizeof(overlay), "%.0f%%", p.fraction * 100.0);
    else
      std::snprintf(overlay, sizeof(overlay), "…");
    ImGui::ProgressBar(static_cast<float>(p.fraction >= 0.0 ? p.fraction : 0.0f),
                       ImVec2(-1, 0), overlay);
    if (!p.message.empty()) ImGui::TextDisabled("%s", p.message.c_str());
    if (ImGui::Button("Отменить")) job_.cancel();
  } else {
    ImGui::Text("Статус: %s", status_.c_str());
  }
  ImGui::SameLine();
  ImGui::Checkbox("Автопрокрутка", &logAutoScroll_);
  ImGui::SameLine();
  if (ImGui::Button("Очистить")) log_.clear();

  ImGui::Separator();
  if (ImGui::BeginChild("##log_scroll", ImVec2(0, 0), false,
                        ImGuiWindowFlags_HorizontalScrollbar)) {
    ImGuiListClipper clipper;
    clipper.Begin(static_cast<int>(log_.size()));
    while (clipper.Step()) {
      for (int i = clipper.DisplayStart; i < clipper.DisplayEnd; ++i) {
        const LogLine& line = log_[static_cast<std::size_t>(i)];
        if (line.text.empty()) {
          ImGui::TextUnformatted(" ");
        } else if (line.warning) {
          ImGui::TextColored(ImVec4(1.0f, 0.68f, 0.25f, 1.0f), "%s",
                             line.text.c_str());
        } else {
          ImGui::TextUnformatted(line.text.c_str());
        }
      }
    }
    if (logAutoScroll_) ImGui::SetScrollHereY(1.0f);
  }
  ImGui::EndChild();
  ImGui::End();
}

void App::drawResults() {
  ImGui::Begin("Результаты");
  if (ImGui::BeginTabBar("##result_tabs")) {
    if (ImGui::BeginTabItem("Распределение")) {
      ImGui::Checkbox("Лог. шкала Y##dist", &distLogY_);
      ImGui::SameLine();
      ImGui::Checkbox("Показывать решения", &showBest_);
      ImGui::SameLine();
      ImGui::SetNextItemWidth(140.0f);
      ImGui::SliderInt("Макс. кривых", &maxBest_, 0, 100);
      if (result_)
        drawDistribution(*result_, distLogY_, showBest_, maxBest_);
      else
        ImGui::TextDisabled("Нет результата");
      ImGui::EndTabItem();
    }
    if (ImGui::BeginTabItem("Коэффициенты")) {
      ImGui::Checkbox("Лог. шкала Y##coef", &coefLogY_);
      if (result_)
        drawCoefficients(*result_, coefLogY_);
      else
        ImGui::TextDisabled("Нет результата");
      ImGui::EndTabItem();
    }
    if (ImGui::BeginTabItem("Моменты")) {
      if (result_)
        drawMoments(*result_);
      else
        ImGui::TextDisabled("Нет результата");
      ImGui::EndTabItem();
    }
    if (ImGui::BeginTabItem("δ_l")) {
      if (result_)
        drawDepolarization(*result_);
      else
        ImGui::TextDisabled("Нет результата");
      ImGui::EndTabItem();
    }
    if (ImGui::BeginTabItem("Спектры")) {
      if (result_)
        drawSpectra(*result_);
      else
        ImGui::TextDisabled("Нет результата");
      ImGui::EndTabItem();
    }
    if (ImGui::BeginTabItem("Ансамбль")) {
      if (result_)
        drawEnsemble(*result_, selectedSolution_);
      else
        ImGui::TextDisabled("Нет результата");
      ImGui::EndTabItem();
    }
    if (ImGui::BeginTabItem("Диагностика")) {
      if (result_) {
        ImGui::Checkbox("cond (иначе ||A||)", &showCond_);
        drawDiagnostics(*result_, selectedM_, showCond_);
      } else {
        ImGui::TextDisabled("Нет результата");
      }
      ImGui::EndTabItem();
    }
    if (ImGui::BeginTabItem("Batch")) {
      if (batchResult_) {
        ImGui::Checkbox("Лог. шкала распределения##batch", &distLogY_);
        ImGui::SameLine();
        ImGui::Checkbox("Лог. шкала коэффициентов##batch", &coefLogY_);
        ImGui::SameLine();
        ImGui::Checkbox("Решения", &showBest_);
        ImGui::SameLine();
        ImGui::SetNextItemWidth(140.0f);
        ImGui::SliderInt("Макс. кривых##batch", &maxBest_, 0, 100);
        drawBatchTable(*batchResult_, selectedAlt_);
        ImGui::Separator();
        drawBatchAltitude(*batchResult_, selectedAlt_, distLogY_, coefLogY_,
                          showBest_, maxBest_);
        ImGui::Separator();
        if (ImGui::CollapsingHeader("Сводные профили"))
          drawBatchSummary(*batchResult_);
      } else {
        ImGui::TextDisabled("Нет результата batch");
      }
      ImGui::EndTabItem();
    }
    if (ImGui::BeginTabItem("JSON измерений")) {
      drawJsonEditor();
      ImGui::EndTabItem();
    }
    if (ImGui::BeginTabItem("Batch-файл")) {
      drawBatchEditor();
      ImGui::EndTabItem();
    }
    ImGui::EndTabBar();
  }
  drawModals();
  ImGui::End();
}

void App::drawModals() {
  if (aboutPopup_) {
    ImGui::OpenPopup("О программе");
    aboutPopup_ = false;
  }
  if (ImGui::BeginPopupModal("О программе", nullptr,
                             ImGuiWindowFlags_AlwaysAutoResize)) {
    ImGui::TextUnformatted("csolve — восстановление распределения частиц");
    ImGui::Separator();
    ImGui::TextUnformatted("GUI на Dear ImGui / ImPlot.");
    ImGui::TextUnformatted("Ядро: csolve_core.");
    if (ImGui::Button("Ок")) ImGui::CloseCurrentPopup();
    ImGui::EndPopup();
  }
  drawErrorPopup();
  handleDialogResult();
}

void App::drawJsonEditor() {
  if (ImGui::Button("Загрузить JSON…")) {
    pending_ = PendingDialog::OpenJson;
    dialog_.open(FileDialog::Mode::OpenFile, "Открыть JSON измерений",
                 {".json"}, jsonPath_);
  }
  ImGui::SameLine();
  if (ImGui::Button("Сохранить JSON…")) {
    pending_ = PendingDialog::SaveJson;
    dialog_.open(FileDialog::Mode::SaveFile, "Сохранить JSON измерений",
                 {".json"},
                 jsonPath_.empty() ? "measurements.json" : jsonPath_);
  }
  ImGui::SameLine();
  if (ImGui::Checkbox("Текстовый режим", &jsonRaw_)) {
    if (jsonRaw_)
      refreshJsonText();
    else
      applyJsonText();
  }
  if (jsonRaw_) {
    if (ImGui::Button("Обновить из таблицы")) refreshJsonText();
    ImGui::SameLine();
    if (ImGui::Button("Применить текст")) applyJsonText();
    ImGui::InputTextMultiline("##json_text", &jsonText_, ImVec2(-1, 360));
    ImGui::TextDisabled("Формат: m, backscatter, extinction, depolarization");
    return;
  }

  ImGui::TextUnformatted("Истинный показатель преломления (для демо/справки)");
  ImGui::Checkbox("m.real", &input_.hasMRe);
  ImGui::SameLine();
  ImGui::SetNextItemWidth(160.0f);
  ImGui::InputDouble("##mreal", &input_.mRe, 0.0, 0.0, "%.6g");
  ImGui::Checkbox("m.imag", &input_.hasMIm);
  ImGui::SameLine();
  ImGui::SetNextItemWidth(160.0f);
  ImGui::InputDouble("##mimag", &input_.mIm, 0.0, 0.0, "%.6g");

  input_.g1.resize(input_.channels.size(), 0.0);
  ImGui::SeparatorText("Каналы");
  int removeChannel = -1;
  if (ImGui::BeginTable("##channels", 4,
                        ImGuiTableFlags_Borders | ImGuiTableFlags_RowBg |
                            ImGuiTableFlags_SizingStretchProp)) {
    ImGui::TableSetupColumn("Тип");
    ImGui::TableSetupColumn("λ, нм");
    ImGui::TableSetupColumn("Коэффициент");
    ImGui::TableSetupColumn("");
    ImGui::TableHeadersRow();
    for (int i = 0; i < static_cast<int>(input_.channels.size()); ++i) {
      csolve::Channel& ch = input_.channels[static_cast<std::size_t>(i)];
      ImGui::TableNextRow();
      ImGui::TableNextColumn();
      int kind = ch.kind == csolve::ChKind::Beta ? 0 : 1;
      const char* kinds[] = {"β", "α"};
      ImGui::SetNextItemWidth(-FLT_MIN);
      if (ImGui::Combo("##kind", &kind, kinds, IM_ARRAYSIZE(kinds)))
        ch.kind = kind == 0 ? csolve::ChKind::Beta : csolve::ChKind::Alpha;
      ImGui::TableNextColumn();
      double wlNm = ch.wlUm * 1e3;
      ImGui::SetNextItemWidth(-FLT_MIN);
      if (ImGui::InputDouble("##wl", &wlNm, 1.0, 10.0, "%.5g"))
        ch.wlUm = wlNm * 1e-3;
      ImGui::TableNextColumn();
      double coef = input_.g1[static_cast<std::size_t>(i)];
      ImGui::SetNextItemWidth(-FLT_MIN);
      if (ImGui::InputDouble("##coef", &coef, 0.0, 0.0, "%.6g"))
        input_.g1[static_cast<std::size_t>(i)] = coef;
      ImGui::TableNextColumn();
      if (ImGui::Button(("×##rmch" + std::to_string(i)).c_str())) removeChannel = i;
    }
    ImGui::EndTable();
  }
  auto addChannel = [&](csolve::ChKind kind) {
    if (static_cast<int>(input_.channels.size()) >= csolve::kMaxChannels) return;
    csolve::Channel ch;
    ch.kind = kind;
    ch.wlUm = 0.532;
    ch.refWlUm = csolve::kTableRefWlUm;
    input_.channels.push_back(ch);
    input_.g1.push_back(kind == csolve::ChKind::Beta ? 1e-4 : 3e-4);
    demo_ = false;
  };
  if (ImGui::Button("+ β")) addChannel(csolve::ChKind::Beta);
  ImGui::SameLine();
  if (ImGui::Button("+ α")) addChannel(csolve::ChKind::Alpha);
  if (removeChannel >= 0) {
    input_.channels.erase(input_.channels.begin() + removeChannel);
    input_.g1.erase(input_.g1.begin() + removeChannel);
  }

  ImGui::SeparatorText("Деполяризация");
  int removeDep = -1;
  if (ImGui::BeginTable("##depol", 3,
                        ImGuiTableFlags_Borders | ImGuiTableFlags_RowBg |
                            ImGuiTableFlags_SizingStretchProp)) {
    ImGui::TableSetupColumn("λ, нм");
    ImGui::TableSetupColumn("δ_l, %");
    ImGui::TableSetupColumn("");
    ImGui::TableHeadersRow();
    for (int i = 0; i < static_cast<int>(input_.depWl.size()); ++i) {
      ImGui::TableNextRow();
      ImGui::TableNextColumn();
      double wlNm = input_.depWl[static_cast<std::size_t>(i)] * 1e3;
      ImGui::SetNextItemWidth(-FLT_MIN);
      if (ImGui::InputDouble(("##depwl" + std::to_string(i)).c_str(), &wlNm,
                             1.0, 10.0, "%.5g"))
        input_.depWl[static_cast<std::size_t>(i)] = wlNm * 1e-3;
      ImGui::TableNextColumn();
      double v = i < static_cast<int>(input_.depVal.size())
                     ? input_.depVal[static_cast<std::size_t>(i)]
                     : 0.0;
      ImGui::SetNextItemWidth(-FLT_MIN);
      if (ImGui::InputDouble(("##depv" + std::to_string(i)).c_str(), &v, 0.0,
                             0.0, "%.6g")) {
        input_.depVal.resize(input_.depWl.size(), 0.0);
        input_.depVal[static_cast<std::size_t>(i)] = v;
      }
      ImGui::TableNextColumn();
      if (ImGui::Button(("×##rmdep" + std::to_string(i)).c_str())) removeDep = i;
    }
    ImGui::EndTable();
  }
  if (ImGui::Button("+ δ_l")) {
    input_.depWl.push_back(0.532);
    input_.depVal.push_back(0.0);
  }
  if (removeDep >= 0) {
    input_.depWl.erase(input_.depWl.begin() + removeDep);
    if (removeDep < static_cast<int>(input_.depVal.size()))
      input_.depVal.erase(input_.depVal.begin() + removeDep);
  }
  if (!input_.channels.empty()) demo_ = false;
}

void App::drawBatchEditor() {
  if (ImGui::Button("Загрузить batch…")) {
    pending_ = PendingDialog::OpenBatch;
    dialog_.open(FileDialog::Mode::OpenFile, "Открыть batch-профиль", {".txt"},
                 batchPath_);
  }
  ImGui::SameLine();
  if (ImGui::Button("Сохранить batch…")) {
    pending_ = PendingDialog::SaveBatch;
    dialog_.open(FileDialog::Mode::SaveFile, "Сохранить batch-профиль",
                 {".txt"},
                 batchPath_.empty() ? "profile.txt" : batchPath_);
  }
  ImGui::SameLine();
  if (ImGui::Checkbox("Текстовый режим", &batchRaw_)) {
    if (batchRaw_)
      refreshBatchText();
    else
      applyBatchText();
  }
  if (batchRaw_) {
    if (ImGui::Button("Обновить из таблицы")) refreshBatchText();
    ImGui::SameLine();
    if (ImGui::Button("Применить текст")) applyBatchText();
    ImGui::InputTextMultiline("##batch_text", &batchText_, ImVec2(-1, 360));
    return;
  }

  if (!batchLoaded_) {
    ImGui::TextDisabled("Загрузите batch-профиль или примените текст");
    return;
  }
  ImGui::Text("Высот: %d; каналов: %d; δ_l: %d", batchInput_.nAlt,
              batchInput_.nch, batchInput_.ndep);
  if (batchDirty_)
    ImGui::TextColored(ImVec4(1.0f, 0.7f, 0.2f, 1.0f),
                       "Изменения будут использованы при запуске");

  const int nch = batchInput_.nch;
  const int ndep = batchInput_.ndep;
  const std::size_t need =
      static_cast<std::size_t>(std::max(batchInput_.nAlt, 0)) *
      static_cast<std::size_t>(std::max(nch, 0));
  if (batchInput_.data.size() < need) batchInput_.data.resize(need, 0.0);
  const std::size_t needDep =
      static_cast<std::size_t>(std::max(batchInput_.nAlt, 0)) *
      static_cast<std::size_t>(std::max(ndep, 0));
  if (batchInput_.dep.size() < needDep) batchInput_.dep.resize(needDep, 0.0);
  const int columns = 1 + nch + ndep;
  // ImGui keeps the header label pointers until EndTable().
  std::vector<std::string> headers;
  headers.reserve(static_cast<std::size_t>(columns));
  headers.emplace_back("H, м");
  for (const auto& ch : batchInput_.ch)
    headers.push_back(batchColumnName(ch));
  for (double wl : batchInput_.depWl)
    headers.push_back("dep" + csolve::formatG6(wl * 1e3));
  if (ImGui::BeginTable("##batch_edit", columns,
                        ImGuiTableFlags_Borders | ImGuiTableFlags_RowBg |
                            ImGuiTableFlags_ScrollX | ImGuiTableFlags_ScrollY |
                            ImGuiTableFlags_SizingFixedFit,
                        ImVec2(0, 320))) {
    ImGui::TableSetupScrollFreeze(1, 1);
    for (const std::string& h : headers)
      ImGui::TableSetupColumn(h.c_str());
    ImGui::TableHeadersRow();
    for (int i = 0; i < batchInput_.nAlt; ++i) {
      ImGui::TableNextRow();
      ImGui::TableNextColumn();
      ImGui::SetNextItemWidth(90.0f);
      if (ImGui::InputDouble(("##alt" + std::to_string(i)).c_str(),
                            &batchInput_.alt[static_cast<std::size_t>(i)], 0.0,
                            0.0, "%.6g"))
        batchDirty_ = true;
      for (int j = 0; j < nch; ++j) {
        ImGui::TableNextColumn();
        ImGui::SetNextItemWidth(110.0f);
        double& v = batchInput_.data[static_cast<std::size_t>(i * nch + j)];
        if (ImGui::InputDouble(("##d" + std::to_string(i) + "_" +
                                std::to_string(j))
                                   .c_str(),
                              &v, 0.0, 0.0, "%.6g"))
          batchDirty_ = true;
      }
      for (int j = 0; j < ndep; ++j) {
        ImGui::TableNextColumn();
        ImGui::SetNextItemWidth(90.0f);
        double& v = batchInput_.dep[static_cast<std::size_t>(i * ndep + j)];
        if (ImGui::InputDouble(("##p" + std::to_string(i) + "_" +
                                std::to_string(j))
                                   .c_str(),
                              &v, 0.0, 0.0, "%.6g"))
          batchDirty_ = true;
      }
    }
    ImGui::EndTable();
  }
  if (ImGui::Button("+ высота")) {
    batchInput_.alt.push_back(0.0);
    for (int j = 0; j < nch; ++j) batchInput_.data.push_back(0.0);
    for (int j = 0; j < ndep; ++j) batchInput_.dep.push_back(0.0);
    ++batchInput_.nAlt;
    batchDirty_ = true;
  }
  ImGui::SameLine();
  if (ImGui::Button("- высота") && !batchInput_.alt.empty()) {
    batchInput_.alt.pop_back();
    batchInput_.data.resize(batchInput_.data.size() - nch);
    batchInput_.dep.resize(batchInput_.dep.size() - ndep);
    --batchInput_.nAlt;
    batchDirty_ = true;
  }
}

void App::drawErrorPopup() {
  if (errorPopup_) {
    ImGui::OpenPopup("Ошибка");
    errorPopup_ = false;
  }
  if (ImGui::BeginPopupModal("Ошибка", nullptr,
                             ImGuiWindowFlags_AlwaysAutoResize)) {
    ImGui::TextWrapped("%s", error_.c_str());
    if (ImGui::Button("Ок")) ImGui::CloseCurrentPopup();
    ImGui::EndPopup();
  }
}

void App::startSingle() {
  if (job_.running()) return;
  csolve::Args a = args_;
  try {
    for (const std::string& warning :
         csolve::validateArgs(a, !a.tables.empty(), a.sphereFracSet))
      addLog(warning, true);
  } catch (const std::exception& e) {
    setError(e.what());
    return;
  }
  if (!a.tables.empty() && csolve::isMixedType(a.type)) {
    setError("Смесь sphere+... несовместима с внешним каталогом таблиц");
    return;
  }
  if (!demo_ && input_.channels.empty()) {
    setError("Нет измеренных каналов: заполните редактор JSON");
    return;
  }
  args_ = a;
  jobDrained_ = false;
  status_ = "Расчёт запущен";
  job_.startSingle(args_, input_, demo_);
}

void App::startBatch() {
  if (job_.running()) return;
  csolve::Args a = args_;
  try {
    for (const std::string& warning :
         csolve::validateArgs(a, !a.tables.empty(), a.sphereFracSet))
      addLog(warning, true);
  } catch (const std::exception& e) {
    setError(e.what());
    return;
  }
  if (!a.tables.empty() && csolve::isMixedType(a.type)) {
    setError("Смесь sphere+... несовместима с внешним каталогом таблиц");
    return;
  }

  bool haveText = batchLoaded_ || !batchText_.empty();
  if (!haveText && batchPath_.empty()) {
    setError("Не выбран batch-профиль");
    return;
  }
  if (haveText) {
    std::string text = (batchRaw_ || !batchLoaded_)
                           ? batchText_
                           : csolve::batchText(batchInput_);
    try {
      const fs::path tmp = fs::temp_directory_path() / "csolve_gui_batch.txt";
      writeTextFile(pathToUtf8(tmp), text);
      a.batch = pathToUtf8(tmp);
    } catch (const std::exception& e) {
      setError(e.what());
      return;
    }
  } else {
    a.batch = batchPath_;
  }

  if (a.outDir.empty()) {
    std::error_code ec;
    fs::path cwd = fs::current_path(ec);
    if (ec) cwd = ".";
    a.batchOutDir = pathToUtf8(cwd);
  } else {
    a.batchOutDir = a.outDir;
  }
  if (a.plotFormat.empty()) a.plotFormat = "svg";
  if (!a.noPlot && a.plotting == "internal" && a.plotFormat != "svg") {
    addLog("[warning] внутренний бэкенд сохраняет SVG; формат переключён на svg",
           true);
    a.plotFormat = "svg";
  }
  a.report.clear();

  args_ = a;
  jobDrained_ = false;
  status_ = "Batch запущен";
  job_.startBatch(args_);
}

void App::loadJsonFile(const std::string& path) {
  try {
    const std::string text = readTextFile(path);
    input_ = csolve::parseJsonInput(text, path);
    demo_ = false;
    jsonPath_ = path;
    args_.data = path;
    jsonText_ = csolve::measurementJsonText(input_);
    status_ = "JSON загружен";
    addLog("JSON загружен: " + path);
  } catch (const std::exception& e) {
    setError(e.what());
  }
}

void App::saveJsonFile(const std::string& path) {
  try {
    const std::string text =
        jsonRaw_ ? jsonText_ : csolve::measurementJsonText(input_);
    writeTextFile(path, text);
    jsonPath_ = path;
    args_.data = path;
    status_ = "JSON сохранён";
    addLog("JSON сохранён: " + path);
  } catch (const std::exception& e) {
    setError(e.what());
  }
}

void App::loadBatchFile(const std::string& path) {
  try {
    const std::string text = readTextFile(path);
    batchInput_ = csolve::parseBatchText(text, path);
    batchLoaded_ = true;
    batchDirty_ = false;
    batchRaw_ = false;
    batchPath_ = path;
    batchText_ = text;
    args_.batch = path;
    status_ = "Batch-профиль загружен";
    addLog("Batch загружен: " + path);
  } catch (const std::exception& e) {
    setError(e.what());
  }
}

void App::saveBatchFile(const std::string& path) {
  try {
    const std::string text = (batchRaw_ || !batchLoaded_)
                                 ? batchText_
                                 : csolve::batchText(batchInput_);
    writeTextFile(path, text);
    batchPath_ = path;
    args_.batch = path;
    status_ = "Batch-профиль сохранён";
    addLog("Batch сохранён: " + path);
  } catch (const std::exception& e) {
    setError(e.what());
  }
}

void App::applyJsonText() {
  try {
    input_ = csolve::parseJsonInput(jsonText_, "редактор JSON");
    demo_ = false;
    status_ = "JSON применён";
    addLog("JSON применён из текстового редактора");
  } catch (const std::exception& e) {
    setError(e.what());
  }
}

void App::applyBatchText() {
  try {
    batchInput_ = csolve::parseBatchText(batchText_, "редактор batch");
    batchLoaded_ = true;
    batchDirty_ = false;
    status_ = "Batch-текст применён";
    addLog("Batch-текст применён");
  } catch (const std::exception& e) {
    setError(e.what());
  }
}

void App::refreshJsonText() {
  jsonText_ = csolve::measurementJsonText(input_);
}

void App::refreshBatchText() {
  try {
    batchText_ = csolve::batchText(batchInput_);
  } catch (const std::exception& e) {
    setError(e.what());
  }
}

void App::saveSingleResult() {
  if (!result_ || selfTest_) return;

  csolve::Args a = args_;
  if (a.plotting.empty()) a.plotting = "internal";
  if (a.plotFormat.empty()) a.plotFormat = "svg";
  if (a.plotting == "internal" && a.plotFormat != "svg") {
    addLog(
        "[warning] внутренний бэкенд сохраняет SVG; формат переключён на svg",
        true);
    a.plotFormat = "svg";
    args_.plotFormat = "svg";
  }
  a.json = "result.json";
  a.out = "result." + csolve::plotFormatExt(a.plotFormat);
  a.report.clear();
  a.noPlot = false;

  std::ostringstream out, err;
  csolve::Console con(out, err, false);
  try {
    csolve::exportJson(*result_, a, con);
    csolve::exportPlots(*result_, a, con);
  } catch (const std::exception& e) {
    addLog("Не удалось сохранить результат: " + std::string(e.what()), true);
    return;
  }
  if (!out.str().empty()) addLog(out.str());
  if (!err.str().empty()) addLog(err.str(), true);
  status_ = "Результат сохранён";
}

void App::exportJsonResult(const std::string& path) {
  if (!result_) return;
  try {
    csolve::writeJsonResult(path, result_->sols, result_->profile,
                            result_->channels, result_->g1, result_->nonType,
                            args_.sphereFracSet);
    status_ = "JSON результата сохранён";
    addLog("Результат JSON: " + path);
  } catch (const std::exception& e) {
    setError(e.what());
  }
}

void App::exportPlotsResult(const std::string& path) {
  if (!result_) return;
  try {
    std::ostringstream out, err;
    csolve::Console con(out, err, false);
    csolve::Args a = args_;
    a.noPlot = false;
    a.out = path;
    a.out.clear();
    a.plotFormat = "svg";
    a.plotting =
        csolve::internalPlottingAvailable() ? "internal" : "gnuplot";
    if (!csolve::internalPlottingAvailable())
      addLog("[warning] внутренний SVG-бэкенд недоступен; используется gnuplot",
             true);
    a.report.clear();
    csolve::exportPlots(*result_, a, con);
    addLog(out.str());
    status_ = "Графики сохранены";
  } catch (const std::exception& e) {
    setError(e.what());
  }
}

void App::exportReportResult(const std::string& path) {
  if (!result_) return;
  try {
    std::ostringstream out, err;
    csolve::Console con(out, err, false);
    csolve::Args a = args_;
    a.noPlot = false;
    a.report = path;
    a.out.clear();
    a.plotFormat = "svg";
    a.plotting =
        csolve::internalPlottingAvailable() ? "internal" : "gnuplot";
    if (!csolve::internalPlottingAvailable())
      addLog("[warning] внутренний SVG-бэкенд недоступен; используется gnuplot",
             true);
    a.outDir.clear();
    const fs::path parent = pathFromUtf8(path).parent_path();
    a.out = pathToUtf8(parent.empty() ? fs::path("csolve_result.svg")
                                      : parent / "csolve_result.svg");
    const std::vector<csolve::ReportFigure> figures =
        csolve::exportPlots(*result_, a, con);
    std::string logText, warnText;
    for (const LogLine& line : log_) {
      std::string& dst = line.warning ? warnText : logText;
      dst += line.text;
      dst += '\n';
    }
    if (!err.str().empty()) {
      warnText += err.str();
      if (warnText.back() != '\n') warnText += '\n';
    }
    csolve::exportReport(*result_, a, con, figures, logText, warnText);
    addLog(out.str());
    status_ = "Отчёт сохранён";
  } catch (const std::exception& e) {
    setError(e.what());
  }
}

void App::handleDialogResult() {
  if (pending_ != PendingDialog::None && !dialog_.isOpen())
    pending_ = PendingDialog::None;
  if (!dialog_.draw()) return;
  const std::string path = dialog_.path();
  switch (pending_) {
    case PendingDialog::OpenJson:
      loadJsonFile(path);
      break;
    case PendingDialog::SaveJson:
      saveJsonFile(path);
      break;
    case PendingDialog::OpenBatch:
      loadBatchFile(path);
      break;
    case PendingDialog::SaveBatch:
      saveBatchFile(path);
      break;
    case PendingDialog::TablesDir:
      args_.tables = path;
      break;
    case PendingDialog::OutDir:
      args_.outDir = path;
      break;
    case PendingDialog::ExportJson:
      exportJsonResult(path);
      break;
    case PendingDialog::ExportPlots:
      exportPlotsResult(path);
      break;
    case PendingDialog::ExportReport:
      exportReportResult(path);
      break;
    case PendingDialog::None:
      break;
  }
  pending_ = PendingDialog::None;
}

}  // namespace gui
