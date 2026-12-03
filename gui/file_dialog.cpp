// SPDX-License-Identifier: GPL-3.0-or-later
#include "file_dialog.hpp"

#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstring>
#include <utility>

#include <imgui.h>

namespace gui {

std::string pathToUtf8(const std::filesystem::path& p) {
#if defined(__cpp_lib_char8_t)
  const auto u8 = p.u8string();
  return std::string(reinterpret_cast<const char*>(u8.data()), u8.size());
#else
  return p.u8string();
#endif
}

std::filesystem::path pathFromUtf8(const std::string& s) {
#if defined(__cpp_lib_char8_t)
  return std::filesystem::path(
      std::u8string(reinterpret_cast<const char8_t*>(s.data()), s.size()));
#else
  return std::filesystem::path(s);
#endif
}

namespace {

std::string lower(std::string s) {
  for (char& c : s)
    c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
  return s;
}

bool matchesAny(const std::string& name,
                const std::vector<std::string>& extensions) {
  if (extensions.empty()) return true;
  const std::string low = lower(name);
  for (const std::string& e : extensions) {
    const std::string le = lower(e);
    if (low.size() >= le.size() &&
        low.compare(low.size() - le.size(), le.size(), le) == 0)
      return true;
  }
  return false;
}

std::string withDefaultExtension(const std::string& name,
                                 const std::vector<std::string>& extensions) {
  if (extensions.empty()) return name;
  const std::filesystem::path p(name);
  if (!p.extension().empty()) return name;
  return name + extensions.front();
}

}  // namespace

void FileDialog::open(Mode mode, std::string title,
                      std::vector<std::string> extensions,
                      std::string initialPath) {
  mode_ = mode;
  title_ = std::move(title);
  extensions_ = std::move(extensions);
  result_.clear();
  error_.clear();
  filename_.clear();
  open_ = true;
  justOpened_ = true;

  std::error_code ec;
  std::filesystem::path start;
  if (!initialPath.empty()) {
    start = pathFromUtf8(initialPath);
    if (std::filesystem::is_directory(start, ec)) {
      dir_ = start;
    } else {
      dir_ = start.parent_path();
      filename_ = pathToUtf8(start.filename());
    }
  }
  if (dir_.empty() || !std::filesystem::is_directory(dir_, ec))
    dir_ = std::filesystem::current_path(ec);
  if (dir_.empty()) dir_ = ".";
  refresh();
}

void FileDialog::navigate(const std::filesystem::path& p) {
  std::error_code ec;
  if (std::filesystem::is_directory(p, ec)) {
    dir_ = p;
    filename_.clear();
    error_.clear();
    refresh();
  }
}

void FileDialog::refresh() {
  entries_.clear();
  std::error_code ec;
  std::filesystem::directory_iterator it(dir_, ec);
  if (ec) {
    error_ = "Не удалось прочитать каталог";
    return;
  }
  for (const auto& e : it) {
    std::error_code ec2;
    const bool isDir = e.is_directory(ec2);
    if (ec2) continue;
    const std::string name = pathToUtf8(e.path().filename());
    if (name.empty() || name[0] == '.') continue;
    if (!isDir && !matchesAny(name, extensions_)) continue;
    entries_.push_back(Entry{isDir, name, e.path()});
  }
  std::sort(entries_.begin(), entries_.end(),
            [](const Entry& a, const Entry& b) {
              if (a.dir != b.dir) return a.dir;
              return lower(a.name) < lower(b.name);
            });
}

bool FileDialog::accept() {
  std::error_code ec;
  if (mode_ == Mode::SelectDirectory) {
    result_ = pathToUtf8(dir_);
    open_ = false;
    ImGui::CloseCurrentPopup();
    return true;
  }
  if (filename_.empty()) {
    error_ = "Укажите имя файла";
    return false;
  }
  std::string name = filename_;
  if (mode_ == Mode::SaveFile) name = withDefaultExtension(name, extensions_);
  const std::filesystem::path p = dir_ / pathFromUtf8(name);
  if (mode_ == Mode::OpenFile && !std::filesystem::is_regular_file(p, ec)) {
    error_ = "Файл не найден";
    return false;
  }
  result_ = pathToUtf8(p);
  open_ = false;
  ImGui::CloseCurrentPopup();
  return true;
}

bool FileDialog::draw() {
  if (!open_) return false;
  if (justOpened_) {
    ImGui::OpenPopup("##csolve_file_dialog");
    justOpened_ = false;
  }
  ImGui::SetNextWindowSize(ImVec2(720, 520), ImGuiCond_Appearing);
  bool acceptedNow = false;
  if (ImGui::BeginPopupModal("##csolve_file_dialog", nullptr,
                             ImGuiWindowFlags_NoSavedSettings)) {
    ImGui::TextUnformatted(title_.c_str());
    ImGui::Separator();

    char pathBuf[4096];
    std::snprintf(pathBuf, sizeof(pathBuf), "%s", pathToUtf8(dir_).c_str());
    ImGui::SetNextItemWidth(-120.0f);
    if (ImGui::InputText("Каталог", pathBuf, sizeof(pathBuf),
                         ImGuiInputTextFlags_EnterReturnsTrue)) {
      navigate(pathFromUtf8(pathBuf));
    }
    ImGui::SameLine();
    if (ImGui::Button("Вверх")) {
      const auto parent = dir_.parent_path();
      if (!parent.empty()) navigate(parent);
    }
    ImGui::SameLine();
    if (ImGui::Button("Обновить")) refresh();

    if (!error_.empty()) {
      ImGui::TextColored(ImVec4(0.9f, 0.3f, 0.3f, 1.0f), "%s",
                         error_.c_str());
    }

    if (ImGui::BeginChild("##files", ImVec2(0, 320), true)) {
      for (const Entry& e : entries_) {
        const std::string label = e.name + (e.dir ? "/" : "");
        const bool selected = !e.dir && e.name == filename_;
        if (ImGui::Selectable(label.c_str(), selected,
                              ImGuiSelectableFlags_AllowDoubleClick)) {
          if (e.dir) {
            if (ImGui::IsMouseDoubleClicked(ImGuiMouseButton_Left)) {
              navigate(e.path);
            } else {
              filename_.clear();
            }
          } else {
            filename_ = e.name;
            if (ImGui::IsMouseDoubleClicked(ImGuiMouseButton_Left) &&
                mode_ == Mode::OpenFile) {
              acceptedNow = accept();
            }
          }
        }
      }
    }
    ImGui::EndChild();

    if (mode_ != Mode::SelectDirectory) {
      char nameBuf[1024];
      std::snprintf(nameBuf, sizeof(nameBuf), "%s", filename_.c_str());
      ImGui::SetNextItemWidth(-120.0f);
      if (ImGui::InputText("Файл", nameBuf, sizeof(nameBuf),
                           ImGuiInputTextFlags_EnterReturnsTrue)) {
        filename_ = nameBuf;
        acceptedNow = accept();
      }
      if (nameBuf != filename_) filename_ = nameBuf;
    }

    ImGui::Separator();
    if (ImGui::Button("Отмена", ImVec2(120, 0))) {
      open_ = false;
      ImGui::CloseCurrentPopup();
    }
    ImGui::SameLine();
    const char* okLabel =
        mode_ == Mode::SelectDirectory
            ? "Выбрать папку"
            : (mode_ == Mode::SaveFile ? "Сохранить" : "Открыть");
    if (ImGui::Button(okLabel, ImVec2(160, 0))) acceptedNow = accept();

    ImGui::EndPopup();
  } else {
    open_ = false;
  }
  return acceptedNow;
}

}  // namespace gui
