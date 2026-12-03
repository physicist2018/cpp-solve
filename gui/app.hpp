// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include <deque>
#include <optional>
#include <string>
#include <vector>

#include "args.hpp"
#include "batch.hpp"
#include "file_dialog.hpp"
#include "job.hpp"
#include "json.hpp"
#include "service.hpp"

namespace gui {

class App {
 public:
  explicit App(bool loadSettings = true);

  void draw();
  void drawMenuBar();
  void shutdown();

  // Smoke test for CI: start a small demo run and let main exit when done.
  void startSelfTest();
  [[nodiscard]] bool selfTestFinished() const;
  [[nodiscard]] bool selfTestOk() const {
    return selfTest_ && result_.has_value() && error_.empty();
  }

  [[nodiscard]] bool quitRequested() const { return quit_; }
  bool consumeResetLayout() {
    const bool r = resetLayout_;
    resetLayout_ = false;
    return r;
  }
  void setFontWarning(const std::string& text);

 private:
  enum class PendingDialog {
    None,
    OpenJson,
    SaveJson,
    OpenBatch,
    SaveBatch,
    TablesDir,
    OutDir,
    ExportJson,
    ExportPlots,
    ExportReport
  };

  void drawParameters();
  void drawLog();
  void drawResults();
  void drawModals();
  void loadSettingsFromDisk();
  void saveSettingsToDisk();
  void drawJsonEditor();
  void drawBatchEditor();
  void drawErrorPopup();

  void startSingle();
  void startBatch();
  void loadJsonFile(const std::string& path);
  void saveJsonFile(const std::string& path);
  void loadBatchFile(const std::string& path);
  void saveBatchFile(const std::string& path);
  void applyJsonText();
  void applyBatchText();
  void refreshJsonText();
  void refreshBatchText();

  void saveSingleResult();
  void exportJsonResult(const std::string& path);
  void exportPlotsResult(const std::string& path);
  void exportReportResult(const std::string& path);

  void handleDialogResult();
  void addLog(std::string text, bool warning = false);
  void setError(const std::string& text);
  void drainJob();

  csolve::Args args_;
  csolve::MeasurementInput input_;
  bool demo_ = true;
  bool batchMode_ = false;

  std::string jsonPath_;
  std::string batchPath_;
  std::string jsonText_;
  std::string batchText_;
  bool jsonRaw_ = false;
  bool batchRaw_ = false;
  bool batchLoaded_ = false;
  bool batchDirty_ = false;
  csolve::BatchInput batchInput_;

  Job job_;
  bool jobDrained_ = true;
  std::optional<csolve::RunResult> result_;
  std::optional<csolve::BatchResult> batchResult_;

  std::deque<LogLine> log_;
  bool logAutoScroll_ = true;

  int selectedSolution_ = 0;
  int selectedAlt_ = 0;
  int selectedM_ = 0;
  bool distLogY_ = false;  // dV/dln r: linear OY by default
  bool coefLogY_ = true;   // coefficients often span orders of magnitude
  bool showBest_ = true;
  int maxBest_ = 20;
  bool showCond_ = true;

  std::string status_ = "Готово";
  std::string error_;
  bool errorPopup_ = false;
  bool quit_ = false;
  double lastSettingsSave_ = 0.0;
  bool settingsErrorLogged_ = false;
  bool resetLayout_ = false;
  bool aboutPopup_ = false;
  bool selfTest_ = false;

  FileDialog dialog_;
  PendingDialog pending_ = PendingDialog::None;
};

}  // namespace gui
