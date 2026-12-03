// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Шмирко Константин Александрович <kshmirko@dvo.ru>
#pragma once

#include <bit>
#include <cstdint>
#include <optional>
#include <string_view>
#include <vector>

namespace csolve::embedded {

// Column bits used in TableData::mask and in the serialized value stream.
inline constexpr std::uint8_t kColCext = 1u << 0;
inline constexpr std::uint8_t kColCback = 1u << 1;
inline constexpr std::uint8_t kColS11 = 1u << 2;
inline constexpr std::uint8_t kColS22 = 1u << 3;
inline constexpr std::uint8_t kColAll = 0x0Fu;

// Read-only view of one table inside the embedded blob. Values are stored
// column-major (in ascending mask-bit order), each column has `rows` entries.
struct TableData {
  std::uint16_t rows = 0;
  std::uint8_t mask = 0;
  const std::uint8_t* grid = nullptr;    // rows little-endian float64
  const std::uint8_t* values = nullptr;  // popcount(mask) * rows LE float32
};

// One cross-section table compiled into the binary.
struct Entry {
  std::string_view name;  // relative to bases/, e.g. base_sph_25/average/.../data.txt
  double re = 0.0;
  double im = 0.0;
  TableData table;
};

// Decode little-endian IEEE-754 values from the embedded blob.
inline std::uint32_t readLE32(const std::uint8_t* p) {
  return static_cast<std::uint32_t>(p[0]) |
         (static_cast<std::uint32_t>(p[1]) << 8) |
         (static_cast<std::uint32_t>(p[2]) << 16) |
         (static_cast<std::uint32_t>(p[3]) << 24);
}

inline std::uint64_t readLE64(const std::uint8_t* p) {
  return static_cast<std::uint64_t>(readLE32(p)) |
         (static_cast<std::uint64_t>(readLE32(p + 4)) << 32);
}

inline float decodeF32(const std::uint8_t* p) {
  return std::bit_cast<float>(readLE32(p));
}

inline double decodeF64(const std::uint8_t* p) {
  return std::bit_cast<double>(readLE64(p));
}

// All embedded tables, sorted by name. Empty when the build has no embedded
// data (CSOLVE_EMBED_BASES=OFF).
const std::vector<Entry>& tables();

// Exact lookup by relative name.
std::optional<Entry> find(std::string_view name);

// True if at least one embedded table lives under "<prefix>/".
bool hasPrefix(std::string_view prefix);

}  // namespace csolve::embedded
