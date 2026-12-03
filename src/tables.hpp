// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Шмирко Константин Александрович <kshmirko@dvo.ru>
#pragma once

#include <limits>
#include <map>
#include <optional>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "spline.hpp"

namespace csolve::embedded {
struct Entry;
}

namespace csolve {

enum class ChKind { Alpha, Beta };

// Cross-section table in mkbase / mkbase_spheres format.
struct Table {
  std::vector<double> x, cext, cback, s11, s22;
  bool hasCext = false, hasCback = false, hasS11 = false, hasS22 = false;
  Spline spCext, spCback, spS11, spS22;
  double xMin = 0.0, xMax = 0.0;
  bool extrapolate = false;
  mutable bool sClampWarned = false;
  mutable bool specClampWarned = false;
  std::string path;
};

struct Channel {
  ChKind kind = ChKind::Beta;
  double wlUm = 0.0;
  const Table* tab = nullptr;
  double refWlUm = 0.0;
  double cbackScale = 1.0;

  [[nodiscard]] std::string name() const;
};

struct Channels {
  std::vector<Channel> ch;
  double cap = std::numeric_limits<double>::infinity();
};

struct ParsedTable {
  Table table;
  double dxMax = 0.0;
};

std::string mTableDirname(double re, double im);
bool parseMDirname(const std::string& name, double& re, double& im);
ParsedTable parseTable(const std::string& data, const std::string& disp,
                       bool extrapolate);
ParsedTable parseEmbeddedTable(const embedded::Entry& entry, bool extrapolate);
double tableCrossSection(const Table& t, bool useCback, double x);

// Directory with mre_<re>_mim_<im>/data.txt subdirectories.
class TableSource {
 public:
  TableSource(std::string dir, std::string label, bool builtin);

  // Maps a built-in --type value to bases/<dir> (honours CSOLVE_BASES),
  // falling back to the tables embedded in the binary.
  static TableSource builtinType(const std::string& type);

  // Embedded source for a built-in type, ignoring CSOLVE_BASES.
  static TableSource embeddedType(const std::string& type);

  [[nodiscard]] const std::string& label() const { return label_; }
  [[nodiscard]] bool isBuiltin() const { return builtin_; }
  [[nodiscard]] bool isEmbedded() const { return backing_ == Backing::Embedded; }
  [[nodiscard]] std::string describe() const;

  std::vector<std::pair<double, double>> collectAvailable() const;
  const Table& get(double re, double im, bool extrapolate);

 private:
  enum class Backing { Files, Embedded };

  TableSource(std::string label, bool builtin, Backing backing,
              std::string embedPrefix);

  std::optional<std::string> locate(double re, double im) const;
  std::string dir_;
  std::string label_;
  bool builtin_ = false;
  bool warnedDx_ = false;
  Backing backing_ = Backing::Files;
  std::string embedPrefix_;
  std::map<std::tuple<double, double, bool>, Table> cache_;
};

Channels loadTableChannels(TableSource& src, double mre, double mim,
                           const std::vector<Channel>& base, bool extrapolate,
                           double refWl, double cbackScale);

}  // namespace csolve
