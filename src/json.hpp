// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Шмирко Константин Александрович <kshmirko@dvo.ru>
#pragma once

#include <string>
#include <vector>

#include "args.hpp"
#include "inverse.hpp"
#include "profile.hpp"
#include "tables.hpp"

namespace csolve {

struct MeasurementInput {
  std::vector<Channel> channels;
  std::vector<double> g1;
  std::vector<double> depWl;
  std::vector<double> depVal;
  bool hasMRe = false, hasMIm = false;
  double mRe = 0.0, mIm = 0.0;
};

// Reads the Python/Go-compatible measurement JSON.
MeasurementInput loadJsonInput(const std::string& path);

// Same, from an in-memory document (`disp` is used in error messages).
MeasurementInput parseJsonInput(const std::string& text,
                                const std::string& disp);

// Serializes an edited measurement input back to the documented JSON format.
std::string measurementJsonText(const MeasurementInput& in);

void writeJsonResult(const std::string& path, const Solutions& sols,
                     const Profile& p, const std::vector<Channel>& ch,
                     const std::vector<double>& g1,
                     const std::string& nonType = "", bool sfFixed = false);

// Shortest round-trip representation; "null" for NaN/Inf.
std::string jnum(double v);

}  // namespace csolve
