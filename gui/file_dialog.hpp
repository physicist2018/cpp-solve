// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include <filesystem>
#include <string>
#include <vector>

namespace gui {

std::string pathToUtf8(const std::filesystem::path& p);
std::filesystem::path pathFromUtf8(const std::string& s);

// Minimal in-app file browser: no native dialogs and no extra dependencies.
class FileDialog {
 public:
  enum class Mode { OpenFile, SaveFile, SelectDirectory };

  void open(Mode mode, std::string title,
            std::vector<std::string> extensions = {},
            std::string initialPath = {});
  [[nodiscard]] bool isOpen() const { return open_; }
  // Draws the modal. Returns true once, on the frame the user accepts.
  bool draw();
  [[nodiscard]] const std::string& path() const { return result_; }

 private:
  struct Entry {
    bool dir = false;
    std::string name;
    std::filesystem::path path;
  };

  void refresh();
  void navigate(const std::filesystem::path& p);
  bool accept();

  bool open_ = false;
  bool justOpened_ = false;
  Mode mode_ = Mode::OpenFile;
  std::string title_;
  std::string result_;
  std::string error_;
  std::filesystem::path dir_;
  std::string filename_;
  std::vector<Entry> entries_;
  std::vector<std::string> extensions_;
};

}  // namespace gui
