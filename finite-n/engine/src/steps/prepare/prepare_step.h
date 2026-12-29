#pragma once
// The prepare step, version "one" (docs/SDP.md §1): the SDP in KEY coordinates -- the Gram step's blocks as they are
// (each SDP block's lower-triangle entries as exact key vectors), the rows step's exact independent rows and the unit
// moment <1> = 1 as equality constraints, the objective and every observable as exact key vectors. No substitution of
// the solved map (its heights would enter every entry).
#include <cstddef>
#include <cstdint>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "exact/qi.h"
#include "model/expand.h"

namespace mqm::steps::prepare {

inline constexpr const char* kStep = "prepare";
inline constexpr const char* kVersion = "one";

struct Input {
  std::string model_name;                    // as the plan step's input
  std::string model_text;
  model::Settings settings;
  std::vector<std::byte> plan_payload;       // docs/FILE_FORMATS.md §11.2
  std::vector<std::byte> keys_payload;       // §11.5
  std::vector<std::byte> rows_payload;       // §11.6: `exact` (the equality rows) and `coordinates` (the keys' probes)
  std::vector<std::byte> gram_payload;       // §11.8: `blocks` and `entries`, copied as they are
  std::string objective;                     // an observable's name (empty: none)
  std::string sense = "min";                 // min or max
  int threads = 1;
};

struct Output {
  std::int64_t variables = 0;                // the keys
  std::int64_t equalities = 0;               // exact rows, plus the unit row
  std::int64_t blocks = 0, records = 0, largest = 0;
  double sum_cubes = 0;                      // sum of the blocks' sizes cubed (the solvers' dense work)
  std::int64_t unit_key = -1;                // the moment <1>
  int primes = 0;                            // primes the observables' key vectors needed
  std::map<std::string, std::vector<std::pair<std::int64_t, exact::QI>>> observables;
  double seconds_observables = 0;
  std::vector<std::byte> payload;
};

// Throws std::runtime_error for malformed payloads, an unknown objective, or observables not reconstructed.
Output run(const Input& in);

}  // namespace mqm::steps::prepare
