#pragma once
// Small dense exact matrices over Q(i): representation bases, Clifford matrices, metrics (docs/DESIGN.md §4).
#include <cstddef>
#include <vector>

#include "exact/qi.h"

namespace mqm::exact {

// A rows x cols matrix, row-major.
struct DenseMatrix {
  int rows = 0;
  int cols = 0;
  std::vector<QI> a;  // a[r * cols + c]

  DenseMatrix() = default;
  DenseMatrix(int r, int c) : rows(r), cols(c), a(static_cast<std::size_t>(r) * static_cast<std::size_t>(c)) {}
  static DenseMatrix identity(int n);

  QI& at(int r, int c) { return a[static_cast<std::size_t>(r) * static_cast<std::size_t>(cols) + static_cast<std::size_t>(c)]; }
  const QI& at(int r, int c) const { return a[static_cast<std::size_t>(r) * static_cast<std::size_t>(cols) + static_cast<std::size_t>(c)]; }
};

// Each throws std::invalid_argument when the sizes do not fit.
DenseMatrix operator*(const DenseMatrix& x, const DenseMatrix& y);
DenseMatrix operator+(const DenseMatrix& x, const DenseMatrix& y);
DenseMatrix operator-(const DenseMatrix& x, const DenseMatrix& y);
DenseMatrix scale(const QI& s, const DenseMatrix& x);
DenseMatrix transpose(const DenseMatrix& x);
DenseMatrix conjugate_transpose(const DenseMatrix& x);
DenseMatrix commutator(const DenseMatrix& x, const DenseMatrix& y);       // x y - y x
DenseMatrix inverse(const DenseMatrix& x);                                // throws std::domain_error if singular
QI trace(const DenseMatrix& x);
bool operator==(const DenseMatrix& x, const DenseMatrix& y);
bool is_zero(const DenseMatrix& x);

}  // namespace mqm::exact
