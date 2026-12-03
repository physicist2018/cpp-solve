// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Шмирко Константин Александрович <kshmirko@dvo.ru>
#include "embedded.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#ifndef CSOLVE_NO_EMBEDDED_TABLES
#include "embedded_detail.hpp"
#endif

namespace csolve::embedded {

namespace {

static_assert(sizeof(float) == 4, "CSB1 requires 32-bit float");
static_assert(sizeof(double) == 8, "CSB1 requires 64-bit double");
static_assert(std::numeric_limits<float>::is_iec559,
              "CSB1 requires IEEE-754 float");
static_assert(std::numeric_limits<double>::is_iec559,
              "CSB1 requires IEEE-754 double");

#ifndef CSOLVE_NO_EMBEDDED_TABLES

constexpr std::array<char, 4> kMagic = {'C', 'S', 'B', '1'};
constexpr std::uint16_t kFormatVersion = 1;

int base64Value(char c) {
  if (c >= 'A' && c <= 'Z') return c - 'A';
  if (c >= 'a' && c <= 'z') return c - 'a' + 26;
  if (c >= '0' && c <= '9') return c - '0' + 52;
  if (c == '+') return 62;
  if (c == '/') return 63;
  return -1;
}

std::vector<std::uint8_t> base64Decode(std::string_view in) {
  std::vector<std::uint8_t> out;
  out.reserve((in.size() / 4) * 3);
  std::array<int, 4> quad{};
  int qn = 0;
  int pad = 0;
  for (char c : in) {
    if (c == '=') {
      quad[qn++] = 0;
      ++pad;
    } else {
      if (pad != 0)
        throw std::runtime_error("embedded tables: invalid base64 padding");
      const int v = base64Value(c);
      if (v < 0) throw std::runtime_error("embedded tables: invalid base64");
      quad[qn++] = v;
    }
    if (qn == 4) {
      const std::uint32_t v = (static_cast<std::uint32_t>(quad[0]) << 18) |
                              (static_cast<std::uint32_t>(quad[1]) << 12) |
                              (static_cast<std::uint32_t>(quad[2]) << 6) |
                              static_cast<std::uint32_t>(quad[3]);
      out.push_back(static_cast<std::uint8_t>(v >> 16));
      if (pad < 2) out.push_back(static_cast<std::uint8_t>(v >> 8));
      if (pad < 1) out.push_back(static_cast<std::uint8_t>(v));
      qn = 0;
      pad = 0;
    }
  }
  if (qn != 0)
    throw std::runtime_error("embedded tables: truncated base64 data");
  return out;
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

class Reader {
 public:
  Reader(const std::uint8_t* data, std::size_t size)
      : p_(data), end_(data + size) {}

  std::uint8_t u8() {
    require(1);
    return *p_++;
  }

  std::uint16_t u16() {
    require(2);
    const std::uint16_t v = static_cast<std::uint16_t>(p_[0]) |
                            (static_cast<std::uint16_t>(p_[1]) << 8);
    p_ += 2;
    return v;
  }

  std::uint32_t u32() {
    require(4);
    const std::uint32_t v = readLE32(p_);
    p_ += 4;
    return v;
  }

  const std::uint8_t* take(std::size_t n) {
    require(n);
    const std::uint8_t* q = p_;
    p_ += n;
    return q;
  }

  [[nodiscard]] std::size_t remaining() const {
    return static_cast<std::size_t>(end_ - p_);
  }

 private:
  void require(std::size_t n) const {
    if (remaining() < n)
      throw std::runtime_error("embedded tables: truncated blob");
  }

  const std::uint8_t* p_;
  const std::uint8_t* end_;
};

std::vector<Entry> parseBlob(const std::vector<std::uint8_t>& blob) {
  // magic + version + grid_count + table_count + crc32
  if (blob.size() < 14)
    throw std::runtime_error("embedded tables: blob is too small");

  const std::uint32_t storedCrc = readLE32(blob.data() + blob.size() - 4);
  const std::uint32_t actualCrc = crc32(blob.data(), blob.size() - 4);
  if (storedCrc != actualCrc)
    throw std::runtime_error("embedded tables: CRC mismatch");

  Reader r(blob.data(), blob.size() - 4);
  const std::uint8_t* magic = r.take(4);
  if (std::memcmp(magic, kMagic.data(), kMagic.size()) != 0)
    throw std::runtime_error("embedded tables: bad magic");
  if (r.u16() != kFormatVersion)
    throw std::runtime_error("embedded tables: unsupported format version");

  struct Grid {
    std::uint16_t rows;
    const std::uint8_t* data;
  };

  const std::uint16_t gridCount = r.u16();
  std::vector<Grid> grids;
  grids.reserve(gridCount);
  for (std::uint16_t i = 0; i < gridCount; ++i) {
    const std::uint16_t rows = r.u16();
    if (rows == 0)
      throw std::runtime_error("embedded tables: empty x grid");
    const std::uint8_t* data = r.take(static_cast<std::size_t>(rows) * 8);
    grids.push_back(Grid{rows, data});
  }

  const std::uint16_t tableCount = r.u16();
  std::vector<Entry> out;
  out.reserve(tableCount);
  for (std::uint16_t i = 0; i < tableCount; ++i) {
    const std::uint16_t nameLen = r.u16();
    if (nameLen == 0)
      throw std::runtime_error("embedded tables: empty table name");
    const std::uint8_t* name = r.take(nameLen);
    const std::uint8_t* re = r.take(8);
    const std::uint8_t* im = r.take(8);
    const std::uint16_t gridIdx = r.u16();
    if (gridIdx >= grids.size())
      throw std::runtime_error("embedded tables: bad x grid index");
    const std::uint8_t mask = r.u8();
    if ((mask & static_cast<std::uint8_t>(~kColAll)) != 0)
      throw std::runtime_error("embedded tables: unknown column mask");

    const Grid& grid = grids[gridIdx];
    unsigned columns = 0;
    for (int b = 0; b < 4; ++b)
      if ((mask & (1u << b)) != 0) ++columns;
    const std::size_t valueBytes =
        static_cast<std::size_t>(columns) * grid.rows * 4;
    const std::uint8_t* values = r.take(valueBytes);

    Entry e;
    e.name = std::string_view(reinterpret_cast<const char*>(name), nameLen);
    e.re = decodeF64(re);
    e.im = decodeF64(im);
    e.table.rows = grid.rows;
    e.table.mask = mask;
    e.table.grid = grid.data;
    e.table.values = values;
    out.push_back(e);
  }

  if (r.remaining() != 0)
    throw std::runtime_error("embedded tables: trailing bytes in blob");

  std::sort(out.begin(), out.end(),
            [](const Entry& a, const Entry& b) { return a.name < b.name; });
  return out;
}

const std::vector<std::uint8_t>& blobBytes() {
  static const std::vector<std::uint8_t> kBlob = [] {
    std::vector<std::uint8_t> out;
    for (std::size_t i = 0; i < detail::kBlobChunkCount; ++i) {
      const detail::Chunk& chunk = detail::kBlobChunks[i];
      auto part = base64Decode(std::string_view(chunk.data, chunk.size));
      out.insert(out.end(), part.begin(), part.end());
    }
    return out;
  }();
  return kBlob;
}
#endif

std::vector<Entry> buildEntries() {
#ifdef CSOLVE_NO_EMBEDDED_TABLES
  return {};
#else
  return parseBlob(blobBytes());
#endif
}

}  // namespace

const std::vector<Entry>& tables() {
  static const std::vector<Entry> kTables = buildEntries();
  return kTables;
}

std::optional<Entry> find(std::string_view name) {
  const auto& all = tables();
  const auto it = std::lower_bound(
      all.begin(), all.end(), name,
      [](const Entry& e, std::string_view n) { return e.name < n; });
  if (it != all.end() && it->name == name) return *it;
  return std::nullopt;
}

bool hasPrefix(std::string_view prefix) {
  if (prefix.empty()) return false;
  const auto& all = tables();
  auto it = std::lower_bound(
      all.begin(), all.end(), prefix,
      [](const Entry& e, std::string_view p) { return e.name < p; });
  // A table name may be exactly the prefix; the next one is under "<prefix>/".
  while (it != all.end() && it->name == prefix) ++it;
  if (it == all.end()) return false;
  return it->name.size() > prefix.size() &&
         it->name.compare(0, prefix.size(), prefix) == 0 &&
         it->name[prefix.size()] == '/';
}

}  // namespace csolve::embedded
