#pragma once
// Sparse exact linear algebra over Q (docs/DESIGN.md §3.7): the symmetry audit (§5.3) now, elimination later.
#include <cstdint>
#include <utility>
#include <vector>

#include "exact/rational.h"

namespace mqm::exact {

// One sparse row: (column, value) pairs, columns strictly increasing, no zero values.
using SparseRow = std::vector<std::pair<std::uint32_t, Rational>>;

class SparseMatrix {
 public:
  explicit SparseMatrix(std::uint32_t columns);
  // Appends a row. Entries may come in any order and may repeat a column (repeats are summed); zeros are dropped.
  // Throws std::out_of_range for a column >= columns().
  void add_row(std::vector<std::pair<std::uint32_t, Rational>> entries);
  std::uint32_t rows() const noexcept;
  std::uint32_t columns() const noexcept;
  const SparseRow& row(std::uint32_t i) const;

 private:
  std::uint32_t columns_;
  std::vector<SparseRow> rows_;
};

// The rank of the matrix reduced modulo the prime p (2 < p < 2^63). Throws std::domain_error when p divides a
// denominator. The rank modulo p is at most the rank over Q, with equality for all but finitely many p, so
// columns() - rank_mod_p(...) bounds the dimension of the null space over Q from above.
// Deterministic; threads changes only the wall time.
std::uint32_t rank_mod_p(const SparseMatrix& m, std::uint64_t p, int threads = 1);

// An exact basis of the right null space {v in Q^columns : m v = 0}, in reduced form: each vector has the entry 1 at
// its own pivot column and 0 at the pivot columns of the others; vectors sorted by pivot column. Deterministic; threads
// changes only the wall time.
std::vector<std::vector<Rational>> nullspace(const SparseMatrix& m, int threads = 1);

}  // namespace mqm::exact
