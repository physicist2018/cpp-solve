// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Шмирко Константин Александрович <kshmirko@dvo.ru>
//
// Build-time generator: packs bases/*/average/*/data.txt into a compact
// CSB1 blob and emits it as a base64 string literal that is compiled into the
// csolve binary. No external dependencies.
//
// Only the columns used by the solver are kept (x, Cext, Cback, S11, S22),
// values are stored as little-endian float32, and identical x grids are
// shared between tables. The blob layout is documented in src/embedded.cpp.
//
// Usage: csolve_embed_gen --root <bases> --out <embedded_bases.cpp>

#include <algorithm>
#include <array>
#include <bit>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <map>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace fs = std::filesystem;

namespace {

using Bytes = std::vector<std::uint8_t>;

constexpr std::uint16_t kFormatVersion = 1;
constexpr std::array<char, 4> kMagic = {'C', 'S', 'B', '1'};
constexpr std::array<const char*, 4> kColumnNames = {"Cext", "Cback", "S11",
                                                     "S22"};

bool readFile(const fs::path& path, std::string& out) {
  std::ifstream in(path, std::ios::binary);
  if (!in) return false;
  std::ostringstream ss;
  ss << in.rdbuf();
  out = ss.str();
  return true;
}

std::string trimLeft(const std::string& s) {
  std::size_t i = 0;
  while (i < s.size() && std::isspace(static_cast<unsigned char>(s[i]))) ++i;
  return s.substr(i);
}

std::string trimRight(const std::string& s) {
  std::size_t i = s.size();
  while (i > 0 && std::isspace(static_cast<unsigned char>(s[i - 1]))) --i;
  return s.substr(0, i);
}

std::vector<std::string> fields(const std::string& s) {
  std::vector<std::string> out;
  std::size_t i = 0;
  while (i < s.size()) {
    while (i < s.size() && std::isspace(static_cast<unsigned char>(s[i]))) ++i;
    if (i >= s.size()) break;
    const std::size_t j = i;
    while (i < s.size() && !std::isspace(static_cast<unsigned char>(s[i]))) ++i;
    out.push_back(s.substr(j, i - j));
  }
  return out;
}

std::vector<std::string> splitLines(const std::string& data) {
  std::vector<std::string> out;
  std::size_t i = 0;
  while (i <= data.size()) {
    const std::size_t j = data.find('\n', i);
    if (j == std::string::npos) {
      out.push_back(data.substr(i));
      break;
    }
    out.push_back(data.substr(i, j - i));
    i = j + 1;
  }
  return out;
}

std::optional<double> parseDouble(const std::string& s) {
  if (s.empty()) return std::nullopt;
  char* end = nullptr;
  const double v = std::strtod(s.c_str(), &end);
  if (end != s.c_str() + s.size()) return std::nullopt;
  return v;
}

int tokenIndex(const std::vector<std::string>& toks, const std::string& name) {
  for (std::size_t i = 0; i < toks.size(); ++i)
    if (toks[i] == name) return static_cast<int>(i);
  return -1;
}

bool parseMDirname(const std::string& name, double& re, double& im) {
  const std::string prefix = "mre_";
  if (name.rfind(prefix, 0) != 0) return false;
  const std::string rest = name.substr(prefix.size());
  const std::size_t p = rest.find("_mim_");
  if (p == std::string::npos) return false;
  const auto r = parseDouble(trimLeft(rest.substr(0, p)));
  const auto m = parseDouble(trimLeft(rest.substr(p + 5)));
  if (!r || !m) return false;
  re = *r;
  im = *m;
  return true;
}

struct ParsedText {
  std::vector<double> x;
  std::array<std::vector<double>, 4> cols;
  std::uint8_t mask = 0;
};

// Mirrors parseTable() in src/tables.cpp: header columns are selected by name,
// missing S11/S22 (or non-positive / non-finite ones) are dropped.
ParsedText parseDataTxt(const std::string& data, const std::string& disp) {
  std::array<int, 4> ics = {-1, -1, -1, -1};
  std::array<int, 4> ixs = {-1, -1, -1, -1};
  for (const std::string& raw : splitLines(data)) {
    const std::string s = trimLeft(raw);
    if (s.empty() || s[0] != '#') continue;
    const std::vector<std::string> toks = fields(s.substr(1));
    if (toks.empty() || toks[0] != "x") continue;
    const int ix = tokenIndex(toks, "x");
    for (std::size_t j = 0; j < kColumnNames.size(); ++j) {
      if (ics[j] >= 0) continue;
      const int ic = tokenIndex(toks, kColumnNames[j]);
      if (ic >= 0) {
        ics[j] = ic;
        ixs[j] = ix;
      }
    }
  }

  if (ics[0] < 0 && ics[1] < 0)
    throw std::runtime_error(
        disp + ": mkbase-format header with columns 'x' and 'Cext' not found");

  int sharedIx = -1;
  int need = 0;
  for (std::size_t j = 0; j < kColumnNames.size(); ++j) {
    if (ics[j] < 0) continue;
    if (sharedIx < 0)
      sharedIx = ixs[j];
    else if (ixs[j] != sharedIx)
      throw std::runtime_error(
          disp +
          ": Cext/Cback/S11/S22 come from headers with different x "
          "positions - ambiguous table format");
    need = std::max(need, ics[j] + 1);
  }
  need = std::max(need, sharedIx + 1);

  std::vector<double> xs;
  std::array<std::vector<double>, 4> cols;
  for (const std::string& raw : splitLines(data)) {
    const std::string s0 = trimLeft(raw);
    if (s0.empty() || s0[0] == '#') continue;
    const std::string s = trimRight(s0);
    const std::vector<std::string> toks = fields(s);
    if (static_cast<int>(toks.size()) < need)
      throw std::runtime_error(disp + ": no required column in row: '" + s +
                               "'");
    const auto xv = parseDouble(toks[static_cast<std::size_t>(sharedIx)]);
    if (!xv)
      throw std::runtime_error(disp + ": failed to parse column x in row: '" +
                               s + "'");
    xs.push_back(*xv);
    for (std::size_t j = 0; j < kColumnNames.size(); ++j) {
      if (ics[j] < 0) continue;
      const auto v = parseDouble(toks[static_cast<std::size_t>(ics[j])]);
      if (!v)
        throw std::runtime_error(disp + ": failed to parse " +
                                 kColumnNames[j] + " in row: '" + s + "'");
      cols[j].push_back(*v);
    }
  }

  const std::size_t n = xs.size();
  if (n < 3)
    throw std::runtime_error(disp + ": insufficient points (>= 3), found " +
                             std::to_string(n));
  for (std::size_t i = 1; i < n; ++i)
    if (!(xs[i] > xs[i - 1]))
      throw std::runtime_error(disp + ": x must be strictly increasing");
  for (std::size_t j = 0; j < 2; ++j) {
    if (ics[j] < 0) continue;
    for (double v : cols[j])
      if (!(v > 0) || !std::isfinite(v))
        throw std::runtime_error(disp + ": " + kColumnNames[j] +
                                 " cross sections must be > 0 and finite");
  }

  auto validS = [&](std::size_t j) {
    if (ics[j] < 0) return false;
    for (double v : cols[j])
      if (!(v > 0) || !std::isfinite(v)) return false;
    return true;
  };

  ParsedText out;
  out.x = std::move(xs);
  for (std::size_t j = 0; j < kColumnNames.size(); ++j) {
    const bool keep = (j < 2) ? (ics[j] >= 0) : validS(j);
    if (!keep) continue;
    out.mask |= static_cast<std::uint8_t>(1u << j);
    out.cols[j] = std::move(cols[j]);
  }

  // The runtime reads these values back as float32; reject silent overflow or
  // underflow instead of embedding corrupted numbers.
  for (std::size_t j = 0; j < kColumnNames.size(); ++j) {
    if ((out.mask & (1u << j)) == 0) continue;
    for (double v : out.cols[j]) {
      const float f = static_cast<float>(v);
      if (!std::isfinite(f) || (v != 0.0 && f == 0.0f))
        throw std::runtime_error(disp + ": " + kColumnNames[j] +
                                 " value does not fit float32");
    }
  }
  return out;
}

struct Item {
  std::string name;
  double re = 0.0;
  double im = 0.0;
  std::uint16_t gridIdx = 0;
  std::uint8_t mask = 0;
  std::vector<double> x;
  std::array<std::vector<double>, 4> cols;
};

void putU8(Bytes& out, std::uint8_t v) { out.push_back(v); }

void putU16(Bytes& out, std::uint16_t v) {
  out.push_back(static_cast<std::uint8_t>(v & 0xFFu));
  out.push_back(static_cast<std::uint8_t>((v >> 8) & 0xFFu));
}

void putU32(Bytes& out, std::uint32_t v) {
  for (int i = 0; i < 4; ++i)
    out.push_back(static_cast<std::uint8_t>((v >> (8 * i)) & 0xFFu));
}

void putU64(Bytes& out, std::uint64_t v) {
  for (int i = 0; i < 8; ++i)
    out.push_back(static_cast<std::uint8_t>((v >> (8 * i)) & 0xFFu));
}

void putF32(Bytes& out, float v) {
  putU32(out, std::bit_cast<std::uint32_t>(v));
}

void putF64(Bytes& out, double v) {
  putU64(out, std::bit_cast<std::uint64_t>(v));
}

std::uint32_t crc32(const std::uint8_t* data, std::size_t len) {
  std::uint32_t crc = 0xFFFFFFFFu;
  for (std::size_t i = 0; i < len; ++i) {
    crc ^= data[i];
    for (int k = 0; k < 8; ++k)
      crc = (crc & 1u) ? (crc >> 1) ^ 0xEDB88320u : (crc >> 1);
  }
  return ~crc;
}

std::string base64Encode(const Bytes& in) {
  static constexpr char kAlpha[] =
      "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
  std::string out;
  out.reserve(((in.size() + 2) / 3) * 4);
  for (std::size_t i = 0; i < in.size(); i += 3) {
    const std::uint32_t b0 = in[i];
    const std::uint32_t b1 = (i + 1 < in.size()) ? in[i + 1] : 0u;
    const std::uint32_t b2 = (i + 2 < in.size()) ? in[i + 2] : 0u;
    const std::uint32_t v = (b0 << 16) | (b1 << 8) | b2;
    out.push_back(kAlpha[(v >> 18) & 63u]);
    out.push_back(kAlpha[(v >> 12) & 63u]);
    out.push_back((i + 1 < in.size()) ? kAlpha[(v >> 6) & 63u] : '=');
    out.push_back((i + 2 < in.size()) ? kAlpha[v & 63u] : '=');
  }
  return out;
}

Bytes buildBlob(const std::vector<std::vector<double>>& grids,
                const std::vector<Item>& items) {
  if (grids.size() > 0xFFFFu)
    throw std::runtime_error("too many distinct x grids");
  if (items.size() > 0xFFFFu)
    throw std::runtime_error("too many tables to embed");

  Bytes out;
  out.insert(out.end(), kMagic.begin(), kMagic.end());
  putU16(out, kFormatVersion);

  putU16(out, static_cast<std::uint16_t>(grids.size()));
  for (const auto& grid : grids) {
    if (grid.size() > 0xFFFFu)
      throw std::runtime_error("x grid has too many rows");
    putU16(out, static_cast<std::uint16_t>(grid.size()));
    for (double v : grid) putF64(out, v);
  }

  putU16(out, static_cast<std::uint16_t>(items.size()));
  for (const Item& item : items) {
    if (item.name.size() > 0xFFFFu)
      throw std::runtime_error("table name is too long: " + item.name);
    putU16(out, static_cast<std::uint16_t>(item.name.size()));
    out.insert(out.end(), item.name.begin(), item.name.end());
    putF64(out, item.re);
    putF64(out, item.im);
    putU16(out, item.gridIdx);
    putU8(out, item.mask);
    for (std::size_t j = 0; j < kColumnNames.size(); ++j) {
      if ((item.mask & (1u << j)) == 0) continue;
      for (double v : item.cols[j]) putF32(out, static_cast<float>(v));
    }
  }

  const std::uint32_t crc = crc32(out.data(), out.size());
  putU32(out, crc);
  return out;
}

void emitBase64Chunks(std::ostream& os, std::string_view b64) {
  // Each chunk is a separate string literal (MSVC rejects literals above
  // 64 KiB). The chunk size is a multiple of 4 so every chunk decodes on its
  // own.
  constexpr std::size_t kChunk = 12000;
  static_assert(kChunk % 4 == 0);
  if (b64.empty()) {
    os << "    {\"\", 0},\n";
    return;
  }
  for (std::size_t off = 0; off < b64.size(); off += kChunk) {
    const std::size_t len = std::min(kChunk, b64.size() - off);
    os << "    {\"" << b64.substr(off, len) << "\", " << len << "},\n";
  }
}

int usage(const char* prog) {
  std::fprintf(stderr,
               "usage: %s --root <bases-dir> --out <embedded_bases.cpp>\n",
               prog);
  return 2;
}

}  // namespace

int main(int argc, char** argv) {
  std::string root;
  std::string outPath;
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    if (arg == "--root" && i + 1 < argc) {
      root = argv[++i];
    } else if (arg == "--out" && i + 1 < argc) {
      outPath = argv[++i];
    } else {
      return usage(argv[0]);
    }
  }
  if (root.empty() || outPath.empty()) return usage(argv[0]);

  std::vector<Item> items;
  std::vector<std::vector<double>> grids;
  std::error_code ec;
  try {
    for (const auto& setEnt : fs::directory_iterator(root, ec)) {
      if (!setEnt.is_directory()) continue;
      const fs::path avg = setEnt.path() / "average";
      if (!fs::is_directory(avg, ec)) continue;
      for (const auto& mEnt : fs::directory_iterator(avg, ec)) {
        if (!mEnt.is_directory()) continue;
        const fs::path file = mEnt.path() / "data.txt";
        if (!fs::is_regular_file(file, ec)) continue;

        const std::string dirName = mEnt.path().filename().string();
        const std::string name = setEnt.path().filename().string() +
                                 "/average/" + dirName + "/data.txt";
        std::string bytes;
        if (!readFile(file, bytes))
          throw std::runtime_error("cannot read " + file.string());

        ParsedText parsed = parseDataTxt(bytes, name);

        Item item;
        item.name = name;
        if (!parseMDirname(dirName, item.re, item.im))
          throw std::runtime_error(name +
                                   ": directory name is not mre_<re>_mim_<im>");
        item.mask = parsed.mask;
        item.x = std::move(parsed.x);
        item.cols = std::move(parsed.cols);

        std::uint16_t gridIdx = 0xFFFFu;
        for (std::size_t i = 0; i < grids.size(); ++i) {
          if (grids[i] == item.x) {
            gridIdx = static_cast<std::uint16_t>(i);
            break;
          }
        }
        if (gridIdx == 0xFFFFu) {
          if (grids.size() >= 0xFFFFu)
            throw std::runtime_error("too many distinct x grids");
          gridIdx = static_cast<std::uint16_t>(grids.size());
          grids.push_back(item.x);
        }
        item.gridIdx = gridIdx;
        items.push_back(std::move(item));
      }
    }
  } catch (const std::exception& e) {
    std::fprintf(stderr, "embed_tables: %s\n", e.what());
    return 1;
  }
  if (ec) {
    std::fprintf(stderr, "cannot scan %s: %s\n", root.c_str(),
                 ec.message().c_str());
    return 1;
  }

  std::sort(items.begin(), items.end(),
            [](const Item& a, const Item& b) { return a.name < b.name; });

  Bytes blob;
  try {
    blob = buildBlob(grids, items);
  } catch (const std::exception& e) {
    std::fprintf(stderr, "embed_tables: %s\n", e.what());
    return 1;
  }
  const std::string b64 = base64Encode(blob);

  std::ofstream os(outPath, std::ios::binary | std::ios::trunc);
  if (!os) {
    std::fprintf(stderr, "cannot write %s\n", outPath.c_str());
    return 1;
  }

  os << "// Generated by tools/embed_tables.cpp. Do not edit.\n";
  os << "#include \"embedded_detail.hpp\"\n\n";
  os << "namespace csolve::embedded::detail {\n\n";
  os << "extern const Chunk kBlobChunks[] = {\n";
  emitBase64Chunks(os, b64);
  os << "};\n";
  os << "extern const std::size_t kBlobChunkCount =\n";
  os << "    sizeof(kBlobChunks) / sizeof(kBlobChunks[0]);\n";
  os << "\n}  // namespace csolve::embedded::detail\n";
  if (!os) {
    std::fprintf(stderr, "write failed: %s\n", outPath.c_str());
    return 1;
  }

  std::fprintf(stderr,
               "embedded %zu tables, %zu x grids, blob %zu bytes "
               "(base64 %zu)\n",
               items.size(), grids.size(), blob.size(), b64.size());
  return 0;
}
