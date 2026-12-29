#pragma once
// The keys step, version "one" (docs/KEYS.md; docs/DESIGN.md §7 "keys", with the KEYS.md departure): per listed sector,
// a basis of the invariant functionals certified by rank modulo a prime at random dense points, its size equal to the
// sector's character count. A basis member is stored as the seed of its random family draw, so it is regenerated
// exactly (plan/sectors.h: SectorBasis); no per-term objects are stored. Payload: docs/FILE_FORMATS.md §11.5.
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

#include "plan/sectors.h"

namespace mqm::steps::keys {

inline constexpr const char* kStep = "keys";
inline constexpr const char* kVersion = "one";

class NotImplemented : public std::runtime_error {
 public:
  using std::runtime_error::runtime_error;
};

struct Input {
  std::vector<std::byte> plan_payload;        // docs/FILE_FORMATS.md §11.2
  std::vector<std::byte> characters_payload;  // docs/FILE_FORMATS.md §11.3
  int threads = 1;
  std::uint64_t seed = 0x6B657973;            // "keys"
  bool permutation_sum = false;               // the reference evaluator (sum over fermion permutations), for tests
  // How sectors are read (docs/KEYS.md "Probes"): "auto" chooses per sector from deterministic work counts; "points"
  // and "pivots" force one method (tests and measurements). The permutation-sum evaluator implies "points".
  std::string method = "auto";
  // A directory of per-sector results reused across levels (empty: none). A sector's keys depend on the plan's factors,
  // letters, restrictions and symmetries, its own row and the seed and method, never on the level: an entry is keyed by
  // those, so a level L build reuses every sector level L - 1 certified. The caller names a directory per engine (its
  // digest or its binary's hash), so a code change never reads an older entry.
  std::string cache_dir;
};

struct Output {
  std::uint64_t prime = 0;
  std::vector<plan::SectorKeys> sectors;      // in the characters step's order
  std::vector<std::byte> payload;
  std::int64_t sectors_cached = 0;            // sectors read from Input::cache_dir (not certified here)
};

// Throws NotImplemented for a plan with subgroup restrictions or a factor / representation kind the families do not
// cover yet, and std::runtime_error when a sector does not reach its character count (an incomplete family).
Output run(const Input& in);

}  // namespace mqm::steps::keys
