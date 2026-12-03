// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include <string>

namespace gui {

// Loads a system font with Latin/Cyrillic/Greek glyphs at `scale`x density.
// Returns false and fills `error` when no usable font was found (the default
// ImGui font is installed as a fallback).
bool loadFonts(float scale, std::string* loadedPath, std::string* error);

}  // namespace gui
