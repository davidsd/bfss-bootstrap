#pragma once
// The rows step, version "one" (docs/ROWS.md; docs/DESIGN.md §6.2, §7 "rows"). The state's clauses license row
// families, each a generator X of the model (the Hamiltonian, a supercharge, a gauge generator) with a side:
// <O * X> = 0, <X * O> = 0 or <[X, O]> = 0. Each family runs over its complete multiplier space: for every letter content
// c with weight(c) + weight(X) <= 2 * level and the fermion parity that makes O X even, the invariant networks on c's
// letters and X's open indices (their number counted by characters, with X's open indices as one-copy letters; a basis
// certified by rank like the keys, cheapest first). A row is the Moyal product of the multiplier's Weyl symbol with X's
// (plan/operators.h), split by sector, evaluated at each sector's points and solved for its keys (plan/sectors.h).
// Everything is modulo the keys prime; exact rows come from several primes later (docs/ROWS.md "Exactness").
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "exact/qi.h"
#include "exact/rational.h"
#include "model/expand.h"

namespace mqm::steps::rows {

inline constexpr const char* kStep = "rows";
inline constexpr const char* kVersion = "one";

class NotImplemented : public std::runtime_error {
 public:
  using std::runtime_error::runtime_error;
};

struct Input {
  std::string model_name;                    // as the plan step's input
  std::string model_text;
  model::Settings settings;
  std::vector<std::byte> plan_payload;       // docs/FILE_FORMATS.md §11.2
  std::vector<std::byte> keys_payload;       // docs/FILE_FORMATS.md §11.5
  int threads = 1;
  std::uint64_t seed = 0x726F7773;           // "rows": the multipliers' draws and points
  // A directory of per-item results reused across levels (empty: none): the multiplier spaces' certified bases (per
  // generator and content: they never depend on the level). The caller names a directory per engine digest.
  std::string cache_dir;
};

// One family (docs/DESIGN.md §6.2) and what it gave.
struct Family {
  std::string name;                          // stationarity, annihilation, gauss, one_sided, global_one_sided
  std::string generator;                     // the operator X
  int side = 1;                              // +1: <O * X>; -1: <X * O>; 0: <[X, O]>
  std::int64_t contents = 0;                 // multiplier contents with a nonzero multiplier space
  std::int64_t multipliers = 0;              // certified multipliers = rows generated
  std::int64_t rank_gain = 0;                // the rank the family added to the families before it
  std::int64_t terms = 0;                    // product terms evaluated (profiling)
};

struct Output {
  std::uint64_t prime = 0;
  std::int64_t keys = 0;                     // columns: every key of every sector, in the keys step's order
  std::int64_t imaginary_keys = 0;           // keys whose moments are imaginary (plan::imaginary_keys), coefficients times i
  std::int64_t rows_generated = 0;
  std::int64_t rank = 0;                     // of all rows, modulo the prime
  std::vector<Family> families;
  // wall time of the phases (profiling): the sectors read at their probes, the multiplier bases certified (every space
  // at once), the rows evaluated (every family at once) and offered in order
  double context_seconds = 0, certify_seconds = 0, evaluate_seconds = 0;
  std::int64_t spaces_cached = 0;            // multiplier spaces read from Input::cache_dir (not certified here)
  std::int64_t jobs_cached = 0;              // jobs whose rows were read from Input::cache_dir (not evaluated here)
  std::int64_t exact_cached = 0;             // exact rows read from Input::cache_dir (no further primes for them)
  std::int64_t contexts_cached = 0;          // sectors whose pivots were read from Input::cache_dir (no search)
  // A basis of the row space modulo the prime: the independent rows in the order found, sparse (key, value).
  std::vector<std::vector<std::pair<std::int64_t, std::uint64_t>>> rows;
  // The same rows exactly (reconstructed over several primes, stable under one more): sparse (key, value), the values
  // Gaussian rationals when a generator has coefficients of both phases (rows over Q(i)), else rationals.
  std::vector<std::vector<std::pair<std::int64_t, exact::QI>>> exact_rows;
  int exact_primes = 0;                      // primes used
  int exact_bits = 0;                        // the largest numerator or denominator, in bits
  double exact_seconds = 0;
  std::vector<std::byte> payload;
};

// Throws NotImplemented for a state clause or plan feature not covered yet (naming it), std::runtime_error when a
// multiplier space does not reach its count or a row is not invariant (a bug), model::ModelError from step 1.
Output run(const Input& in);

}  // namespace mqm::steps::rows
