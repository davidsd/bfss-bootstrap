#pragma once
// Internal to the tensor layer: sparse exact matrices over Q(i), stored by rows. The representation bases and the
// Clifford matrices are very sparse (a Clifford matrix has one nonzero entry per row), so products and the exact
// verifications run in time proportional to the nonzero entries instead of the cube of the size.
#include <cstddef>
#include <utility>
#include <vector>

#include "exact/dense.h"
#include "exact/qi.h"
#include "tensor/clifford.h"

namespace mqm::tensor::detail {

struct SparseQI {
  int rows = 0;
  int cols = 0;
  // row[r]: (column, value) pairs, columns strictly increasing, no zero values.
  std::vector<std::vector<std::pair<int, exact::QI>>> row;

  SparseQI() = default;
  SparseQI(int r, int c) : rows(r), cols(c), row(static_cast<std::size_t>(r)) {}
  static SparseQI identity(int n);
};

SparseQI to_sparse(const exact::DenseMatrix& m);
exact::DenseMatrix to_dense(const SparseQI& m);

// Each throws std::invalid_argument when the sizes do not fit.
SparseQI multiply(const SparseQI& x, const SparseQI& y);
SparseQI add(const SparseQI& x, const SparseQI& y, const exact::QI& c = exact::QI(1));  // x + c y
SparseQI scale(const exact::QI& s, const SparseQI& x);
SparseQI transpose(const SparseQI& x);
SparseQI conjugate_transpose(const SparseQI& x);
SparseQI commutator(const SparseQI& x, const SparseQI& y);  // x y - y x
exact::QI trace_of_product(const SparseQI& x, const SparseQI& y);  // Tr(x y)
bool is_zero(const SparseQI& x);
bool equal(const SparseQI& x, const SparseQI& y);
// The entry (r, c), zero when absent.
exact::QI entry(const SparseQI& x, int r, int c);
// The submatrix on the given rows and columns, in the given order.
SparseQI restrict(const SparseQI& x, const std::vector<int>& rows, const std::vector<int>& cols);

// The gamma matrices of a module, sparse; throws std::invalid_argument when the module does not hold d matrices of
// size n x n.
std::vector<SparseQI> sparse_gammas(const CliffordModule& m);
// The ordered product g[I1] ... g[Ik]; the n x n identity for no index.
SparseQI gamma_product(const std::vector<SparseQI>& g, int n, const std::vector<int>& indices);

}  // namespace mqm::tensor::detail
