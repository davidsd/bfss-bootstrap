#pragma once
// The Gram step, version "one" (docs/GRAM.md §4, docs/SDP.md §1): the operator census, the units of every block (one
// per conjugate pair, split by every applied symmetry) and their EXACT Gram entries (plan::gram_entries_exact: primes
// until every key coefficient is final, a rational or i times one), as vectors over the rows' keys.
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "model/expand.h"

namespace mqm::steps::gram {

inline constexpr const char* kStep = "gram";
inline constexpr const char* kVersion = "one";

struct Input {
  std::string model_name;                    // as the plan step's input
  std::string model_text;
  model::Settings settings;
  std::vector<std::byte> plan_payload;       // docs/FILE_FORMATS.md §11.2
  std::vector<std::byte> keys_payload;       // §11.5
  std::vector<std::byte> rows_payload;       // §11.6: its `coordinates` section (the keys' probes)
  int threads = 1;
  // A directory of per-item results reused across levels (empty: none): each landed sector's probes and each block's
  // content pairs (plan::gram_entries' cache). The caller names a directory per engine digest.
  std::string cache_dir;
  // TEMP (2026-11-23): the elimination step's payload (sections `free`, `solved`) of the same rows, or empty.
  // Given, every exact entry is written PROJECTED onto the free keys (each pivot key replaced by its solved combination;
  // a key the map does not solve stays itself): the same SDP once the solve step applies the map, without the Gram in
  // key coordinates ever held whole; the blocks are valued in batches (MQM_GRAM_BATCH, below). MQM_VALLEY=CUT2 also
  // drops every unit content whose diagonal entry has 2g = 2 (2 #X + #Pi) >= CUT2 (an entry <O_i^dagger O_j> has growth
  // g_i + g_j: exactly the entries the prepare step's valley filter removes, never valued here).
  std::vector<std::byte> elimination_payload;
};

struct Output {
  std::int64_t blocks = 0, sectors = 0, units = 0, real_sectors = 0;
  std::int64_t coefficients = 0, imaginary = 0;  // nonzero exact key coefficients; those i times a rational
  int primes = 0;
  double seconds_units = 0;                      // the first prime's units (the census, selection)
  double seconds_gram = 0;                       // the exact entries (later primes' units excluded)
  double seconds_more_units = 0;                 // later primes' units
  std::int64_t batches = 1, contents_dropped = 0;  // TEMP : block batches; unit contents the valley cut dropped
  std::int64_t key_coefficients = 0;             // TEMP : with a projection, the coefficients before it
  bool parts_only = false;                       // TEMP : MQM_GRAM_PART / MQM_GRAM_LIST_BATCHES: no payload
  std::vector<std::byte> payload;
};

// Throws std::runtime_error for malformed payloads or a unit selection that fails.
Output run(const Input& in);

}  // namespace mqm::steps::gram
