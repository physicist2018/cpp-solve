// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Шмирко Константин Александрович <kshmirko@dvo.ru>
#pragma once

#include <cstddef>

// Definitions produced by tools/embed_tables.cpp. The generated translation
// unit (embedded_bases.cpp) includes this header and defines these symbols.
// kBlobChunks holds the base64-encoded CSB1 container split into
// independently decodable chunks; the layout is parsed in src/embedded.cpp.
namespace csolve::embedded::detail {

struct Chunk {
  const char* data;
  std::size_t size;
};

extern const Chunk kBlobChunks[];
extern const std::size_t kBlobChunkCount;

}  // namespace csolve::embedded::detail
