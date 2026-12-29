#pragma once
// The inverse of a square matrix modulo a prime by Gauss-Jordan, the row updates of each column on the caller and the
// pool's idle workers (exact::parallel_leaf). 2026-11-25: at SU(3) L12 the rows stage's sector read spent
// ~4 h per process in such inverses (PivotBasis::invert, SectorBasis's pivot block; 8,224 x 8,224 the largest), each on
// one thread while 60 of 64 threads idled. The pivot of a column is the first nonzero entry at or below the diagonal, as
// in the serial loops this replaces; the inverse does not depend on it, so the result is the same matrix.
// MQM_INVERT_SERIAL=1: every update on the caller.
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <utility>
#include <vector>

#include <flint/nmod_mat.h>
#include "exact/parallel.h"
#include "tensor/modp.h"

namespace mqm::plan {

// inv = m^-1 modulo f.p (m: r rows of r entries); false (inv untouched) when m is singular modulo f.p
inline bool invert_mod(const modp::Fp& f, const std::vector<std::vector<std::uint64_t>>& m,
                       std::vector<std::vector<std::uint64_t>>& inv) {
  const std::size_t r = m.size();
  // 2026-12-01: r >= 64 by FLINT's nmod_mat_inv (the inverse is unique, so the same matrix; the Gauss-
  // Jordan below took most of the rows stage's ~40-70 s sector read at SU(4) L11: 1,728 x 1,728 and 1,055 x 1,055).
  // MQM_INVERT_OLD=1: the loops below for every size.
  static const bool old_way = std::getenv("MQM_INVERT_OLD") != nullptr;
  if (!old_way && r >= 64) {
    nmod_mat_t A, B;
    nmod_mat_init(A, static_cast<slong>(r), static_cast<slong>(r), f.p);
    nmod_mat_init(B, static_cast<slong>(r), static_cast<slong>(r), f.p);
    for (std::size_t i = 0; i < r; ++i)
      for (std::size_t j = 0; j < r; ++j) nmod_mat_entry(A, static_cast<slong>(i), static_cast<slong>(j)) = m[i][j] % f.p;
    const int ok = nmod_mat_inv(B, A);
    if (ok) {
      inv.assign(r, std::vector<std::uint64_t>(r));
      for (std::size_t i = 0; i < r; ++i)
        for (std::size_t j = 0; j < r; ++j) inv[i][j] = nmod_mat_entry(B, static_cast<slong>(i), static_cast<slong>(j));
    }
    nmod_mat_clear(A);
    nmod_mat_clear(B);
    return ok != 0;
  }
  std::vector<std::vector<std::uint64_t>> a(r, std::vector<std::uint64_t>(2 * r, 0));
  for (std::size_t i = 0; i < r; ++i) {
    for (std::size_t j = 0; j < r; ++j) a[i][j] = m[i][j];
    a[i][r + i] = 1;
  }
  static const bool serial = std::getenv("MQM_INVERT_SERIAL") != nullptr;
  constexpr std::size_t kBlock = 16;  // rows per task
  const std::size_t tasks = (r + kBlock - 1) / kBlock;
  for (std::size_t col = 0; col < r; ++col) {
    std::size_t piv = col;
    while (piv < r && a[piv][col] == 0) ++piv;
    if (piv == r) return false;
    std::swap(a[piv], a[col]);
    // the pivot row's entries left of col are zero (every earlier column is cleared outside its own row)
    const std::uint64_t iv = f.inv(a[col][col]);
    for (std::size_t j = col; j < 2 * r; ++j) a[col][j] = f.mul(a[col][j], iv);
    const std::vector<std::uint64_t>& pr = a[col];
    const auto update = [&](std::size_t t) {
      const std::size_t lo = t * kBlock, hi = std::min(r, lo + kBlock);
      for (std::size_t i = lo; i < hi; ++i) {
        if (i == col) continue;
        std::vector<std::uint64_t>& row = a[i];
        const std::uint64_t c = row[col];
        if (!c) continue;
        for (std::size_t j = col; j < 2 * r; ++j) row[j] = f.sub(row[j], f.mul(c, pr[j]));
      }
    };
    if (serial || r < 64) {
      for (std::size_t t = 0; t < tasks; ++t) update(t);
    } else {
      exact::parallel_leaf(tasks, update);
    }
  }
  inv.assign(r, std::vector<std::uint64_t>(r));
  for (std::size_t i = 0; i < r; ++i)
    for (std::size_t j = 0; j < r; ++j) inv[i][j] = a[i][r + j];
  return true;
}

}  // namespace mqm::plan
