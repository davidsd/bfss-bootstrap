#pragma once
// The elimination step, version "one" (docs/ROWS.md "Elimination"; docs/DESIGN.md §7 "elimination"): the exact rows of
// the rows step reduced to row echelon form over Q, by reduced echelon forms modulo several primes (FLINT's
// asymptotically fast nmod_mat_rref) whose free-column entries are reconstructed as rationals, stable under one more
// prime. Output: the free keys and the solved map, every pivot key as a combination of free keys.
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

#include "exact/qi.h"
#include "exact/rational.h"

namespace mqm::steps::elimination {

inline constexpr const char* kStep = "elimination";
inline constexpr const char* kVersion = "one";

struct Input {
  std::vector<std::byte> rows_payload;       // the rows step's output (sections "exact", "rows", "coordinates")
  int threads = 1;                           // primes reduced at once, one per thread
  // A directory of results reused across levels (empty: none): the output for exactly these exact rows and this many
  // keys (an odd level repeats the level below's rows). The caller names a directory per engine digest.
  std::string cache_dir;
  // Per key, how many SDP block entries use it (empty: unknown). Given, the columns are ordered by it, least used first
  // (eliminated first; the most used stay free), point keys still last unless `points_anywhere` -- the old engine's
  // free form (tools/su3_runs/l10_scan/prep_scan_data.py: SU(3) L10 a 552-bit denominator).
  std::vector<std::int64_t> usage;
  bool points_anywhere = false;
  // The pivots chosen by Householder QR with column pivoting of the rows in doubles (a maximal-volume choice: the solved
  // map's entries of order 1, a well-conditioned free basis); the unit key free
  bool numerical_pivots = false;
};

struct Output {
  std::int64_t keys = 0;
  std::int64_t rank = 0;
  std::vector<std::int64_t> free_keys;       // ascending
  // per pivot key (ascending): the key and its value as a combination of free keys (free key, coefficient); the
  // coefficients Gaussian rationals when the rows are (rows over Q(i)), else rationals
  std::vector<std::pair<std::int64_t, std::vector<std::pair<std::int64_t, exact::QI>>>> solved;
  bool inconsistent = false;                 // the rows solve the unit moment <1> to zero: no state satisfies them
  int primes = 0;
  int bits = 0;                              // the largest numerator or denominator of the solved map
  bool cached = false;                       // read from Input::cache_dir (not reduced here)
  std::vector<std::byte> payload;
};

// Throws std::runtime_error for a malformed payload or when the reconstruction does not stabilise.
Output run(const Input& in);

// The exact check of a solved map against the exact rows it came from (key space, rational or Gaussian values): two
// random integer combinations of the rows (Freivalds; a wrong map passes with probability at most 2^-60 over the
// weights). run() applies it to its own output; exposed for tests.
bool verify_solved(const std::vector<std::vector<std::pair<std::int64_t, exact::QI>>>& rows, const Output& out,
                   int threads = 1);

}  // namespace mqm::steps::elimination
