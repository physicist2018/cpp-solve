// SPDX-License-Identifier: GPL-3.0-or-later
#include "fonts.hpp"

#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <string>
#include <vector>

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

#include <imgui.h>

#include "file_dialog.hpp"

namespace gui {

namespace {

namespace fs = std::filesystem;

std::string envFont() {
  const char* p = std::getenv("CSOLVE_GUI_FONT");
  return p != nullptr ? std::string(p) : std::string();
}

// Directory of the running executable, used to find the bundled font next to
// the binary (e.g. <build>/gui/fonts/NotoSans-Regular.ttf).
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

std::vector<std::string> candidateFonts() {
  std::vector<std::string> out;
  const std::string env = envFont();
  if (!env.empty()) out.push_back(env);

  const fs::path exe = executableDir();
  if (!exe.empty()) {
    // CMake copies the bundled font to <target dir>/fonts/.
    out.push_back(pathToUtf8(exe / "fonts" / "NotoSans-Regular.ttf"));
    out.push_back(pathToUtf8(exe / "NotoSans-Regular.ttf"));
    out.push_back(pathToUtf8(exe / ".." / "fonts" / "NotoSans-Regular.ttf"));
    out.push_back(pathToUtf8(exe / ".." / ".." / "third_party" / "fonts" /
                             "NotoSans-Regular.ttf"));
    out.push_back(pathToUtf8(exe / ".." / "third_party" / "fonts" /
                             "NotoSans-Regular.ttf"));
  }
#if defined(_WIN32)
  out.push_back("C:/Windows/Fonts/segoeui.ttf");
  out.push_back("C:/Windows/Fonts/arial.ttf");
  out.push_back("C:/Windows/Fonts/tahoma.ttf");
#elif defined(__APPLE__)
  out.push_back("/System/Library/Fonts/Supplemental/Arial Unicode.ttf");
  out.push_back("/System/Library/Fonts/Supplemental/Arial.ttf");
  out.push_back("/Library/Fonts/Arial.ttf");
  out.push_back("/System/Library/Fonts/Supplemental/Verdana.ttf");
#else
  out.push_back("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf");
  out.push_back("/usr/share/fonts/TTF/DejaVuSans.ttf");
  out.push_back("/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf");
  out.push_back("/usr/share/fonts/truetype/noto/NotoSans-Regular.ttf");
#endif
  return out;
}

}  // namespace

bool loadFonts(float scale, std::string* loadedPath, std::string* error) {
  ImGuiIO& io = ImGui::GetIO();
  const float density = scale > 0.5f ? scale : 1.0f;

  ImFontGlyphRangesBuilder builder;
  builder.AddRanges(io.Fonts->GetGlyphRangesDefault());
  builder.AddRanges(io.Fonts->GetGlyphRangesCyrillic());
  builder.AddRanges(io.Fonts->GetGlyphRangesGreek());
  static const ImWchar superscripts[] = {0x2070, 0x209F, 0};  // ⁻, ⁺, ...
  builder.AddRanges(superscripts);
  builder.AddText("µ…—αβγδλσπ×");

  // ImGui stores this pointer in ImFontConfig and reads it when the atlas is
  // built (on the first frame). A local buffer here would be a dangling
  // pointer, which silently drops Cyrillic and renders '?' fallbacks.
  static ImVector<ImWchar> ranges;
  ranges.clear();
  builder.BuildRanges(&ranges);

  io.FontDefault = nullptr;
  for (const std::string& path : candidateFonts()) {
    std::error_code ec;
    if (!fs::is_regular_file(pathFromUtf8(path), ec)) continue;
    io.Fonts->Clear();
    ImFont* font = io.Fonts->AddFontFromFileTTF(
        path.c_str(), 16.0f * density, nullptr, ranges.Data);
    if (font == nullptr) continue;
    // Build here, while `ranges` is alive, and verify that the font really
    // contains the characters used by the UI (otherwise ImGui renders '?'
    // fallbacks). These are the non-ASCII characters actually used by the UI:
    // Cyrillic, α/β/γ/δ/λ/σ/π, µ/³/⁻, ellipsis, em dash and multiplication.
    static const ImWchar required[] = {
        0x0410, 0x0439, 0x044A, 0x044B, 0x044D, 0x044E, 0x044F, 0x0451,
        0x03B1, 0x03B2, 0x03B3, 0x03B4, 0x03BB, 0x03C0, 0x03C3,
        0x00B5, 0x00B3, 0x207B, 0x2026, 0x2014, 0x00D7,
        0};
    if (!io.Fonts->Build()) continue;
    bool missing = false;
    for (const ImWchar* c = required; *c != 0; ++c)
      if (font->FindGlyphNoFallback(*c) == nullptr) {
        std::fprintf(stderr, "GUI font %s lacks U+%04X\n", path.c_str(),
                     static_cast<unsigned>(*c));
        missing = true;
        break;
      }
    if (missing) continue;
    io.FontDefault = font;
    io.FontGlobalScale = 1.0f / density;
    if (loadedPath != nullptr) *loadedPath = path;
    if (error != nullptr) error->clear();
    return true;
  }

  io.Fonts->Clear();
  io.FontDefault = nullptr;
  io.Fonts->AddFontDefault();
  io.Fonts->Build();
  io.FontGlobalScale = 1.0f;
  if (loadedPath != nullptr) loadedPath->clear();
  if (error != nullptr) {
    *error =
        "No font with Cyrillic glyphs found. Set CSOLVE_GUI_FONT=/path/to/font.ttf";
  }
  return false;
}

}  // namespace gui
