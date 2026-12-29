// The values src/runner/engine_info.cmake computes at build time reach this file as the macros
// MQM_ENGINE_DIGEST_BYTES and MQM_COMMIT_BYTES, through a compiler response file, so no generated source file exists.
#include "runner/engine_info.h"

#include <array>
#include <cstdint>

#include "exact/sha256.h"
#include "runner/store.h"

namespace mqm::runner {

namespace {
constexpr std::array<std::uint8_t, 32> kDigestBytes = {MQM_ENGINE_DIGEST_BYTES};
constexpr std::array<std::uint8_t, 20> kCommitBytes = {MQM_COMMIT_BYTES};
}  // namespace

exact::Digest engine_digest() {
  exact::Digest d;
  d.bytes = kDigestBytes;
  return d;
}

std::string build_commit() {
  static const char hex[] = "0123456789abcdef";
  std::string out;
  for (const std::uint8_t b : kCommitBytes) {
    out.push_back(hex[b >> 4]);
    out.push_back(hex[b & 15]);
  }
  return out;
}

}  // namespace mqm::runner
