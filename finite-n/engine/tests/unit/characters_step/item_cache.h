#pragma once
// MQM_ITEM_CACHE=DIR for the benches: per-item results reused across levels (the keys step's sectors), under
// DIR/<engine digest> (runner::engine_digest: the SHA-256 of every engine source file under src/), so every binary built
// from the same sources shares the entries and any source change starts a new directory.
// Returns "" when the variable is unset (no cache: the timings of a stage are always measured without it).
// 2026-11-25: DIR/<engine digest>.alias, a file holding another digest, sends this build to that digest's
// directory -- for a change checked to leave every item unchanged (speed only), so that builds running side by side share
// their entries and claims (MQM_ROWS_FILL). This header is outside src/: the alias does not change the digest.
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <string>

#include "runner/store.h"

namespace mqm::bench_cache {

inline std::string item_cache_dir() {
  const char* root = std::getenv("MQM_ITEM_CACHE");
  if (!root) return "";
  std::string digest = runner::engine_digest().hex();
  {
    std::ifstream alias(std::string(root) + "/" + digest + ".alias");
    std::string target;
    if (alias >> target && target.size() == digest.size() && target.find_first_not_of("0123456789abcdef") == std::string::npos)
      digest = target;
  }
  const std::string dir = std::string(root) + "/" + digest;
  std::filesystem::create_directories(dir);
  return dir;
}

}  // namespace mqm::bench_cache
