// Small dense exact matrices over Q(i) (docs/DESIGN.md §4).
#include "exact/dense.h"

#include <stdexcept>
#include <utility>

namespace mqm::exact {

namespace {

std::size_t index(int r, int c, int cols) {
  return static_cast<std::size_t>(r) * static_cast<std::size_t>(cols) + static_cast<std::size_t>(c);
}

void check_shape(const DenseMatrix& x) {
  if (x.rows < 0 || x.cols < 0 || x.a.size() != static_cast<std::size_t>(x.rows) * static_cast<std::size_t>(x.cols)) {
    throw std::invalid_argument("DenseMatrix: entries do not match rows x cols");
  }
}

void check_same(const DenseMatrix& x, const DenseMatrix& y) {
  check_shape(x);
  check_shape(y);
  if (x.rows != y.rows || x.cols != y.cols) throw std::invalid_argument("DenseMatrix: sizes differ");
}

void check_square(const DenseMatrix& x) {
  check_shape(x);
  if (x.rows != x.cols) throw std::invalid_argument("DenseMatrix: not square");
}

}  // namespace

DenseMatrix DenseMatrix::identity(int n) {
  if (n < 0) throw std::invalid_argument("DenseMatrix::identity: negative size");
  DenseMatrix m(n, n);
  for (int k = 0; k < n; ++k) m.at(k, k) = QI(1);
  return m;
}

DenseMatrix operator*(const DenseMatrix& x, const DenseMatrix& y) {
  check_shape(x);
  check_shape(y);
  if (x.cols != y.rows) throw std::invalid_argument("DenseMatrix: product sizes do not fit");
  DenseMatrix out(x.rows, y.cols);
  for (int r = 0; r < x.rows; ++r) {
    for (int k = 0; k < x.cols; ++k) {
      const QI& left = x.a[index(r, k, x.cols)];
      if (left.is_zero()) continue;
      for (int c = 0; c < y.cols; ++c) {
        const QI& right = y.a[index(k, c, y.cols)];
        if (right.is_zero()) continue;
        out.a[index(r, c, out.cols)] += left * right;
      }
    }
  }
  return out;
}

DenseMatrix operator+(const DenseMatrix& x, const DenseMatrix& y) {
  check_same(x, y);
  DenseMatrix out = x;
  for (std::size_t k = 0; k < out.a.size(); ++k) {
    if (!y.a[k].is_zero()) out.a[k] += y.a[k];
  }
  return out;
}

DenseMatrix operator-(const DenseMatrix& x, const DenseMatrix& y) {
  check_same(x, y);
  DenseMatrix out = x;
  for (std::size_t k = 0; k < out.a.size(); ++k) {
    if (!y.a[k].is_zero()) out.a[k] -= y.a[k];
  }
  return out;
}

DenseMatrix scale(const QI& s, const DenseMatrix& x) {
  check_shape(x);
  DenseMatrix out(x.rows, x.cols);
  if (s.is_zero()) return out;
  for (std::size_t k = 0; k < x.a.size(); ++k) {
    if (!x.a[k].is_zero()) out.a[k] = s * x.a[k];
  }
  return out;
}

DenseMatrix transpose(const DenseMatrix& x) {
  check_shape(x);
  DenseMatrix out(x.cols, x.rows);
  for (int r = 0; r < x.rows; ++r) {
    for (int c = 0; c < x.cols; ++c) out.a[index(c, r, out.cols)] = x.a[index(r, c, x.cols)];
  }
  return out;
}

DenseMatrix conjugate_transpose(const DenseMatrix& x) {
  check_shape(x);
  DenseMatrix out(x.cols, x.rows);
  for (int r = 0; r < x.rows; ++r) {
    for (int c = 0; c < x.cols; ++c) {
      const QI& v = x.a[index(r, c, x.cols)];
      out.a[index(c, r, out.cols)] = v.is_real() ? v : v.conj();
    }
  }
  return out;
}

DenseMatrix commutator(const DenseMatrix& x, const DenseMatrix& y) {
  check_square(x);
  check_same(x, y);
  return x * y - y * x;
}

DenseMatrix inverse(const DenseMatrix& x) {
  check_square(x);
  const int n = x.rows;
  DenseMatrix work = x;
  DenseMatrix out = DenseMatrix::identity(n);
  // Gauss-Jordan elimination with the first nonzero pivot in each column.
  for (int col = 0; col < n; ++col) {
    int pivot = -1;
    for (int r = col; r < n; ++r) {
      if (!work.a[index(r, col, n)].is_zero()) {
        pivot = r;
        break;
      }
    }
    if (pivot < 0) throw std::domain_error("DenseMatrix::inverse: singular matrix");
    if (pivot != col) {
      for (int c = 0; c < n; ++c) {
        std::swap(work.a[index(pivot, c, n)], work.a[index(col, c, n)]);
        std::swap(out.a[index(pivot, c, n)], out.a[index(col, c, n)]);
      }
    }
    const QI scale_by = QI(1) / work.a[index(col, col, n)];
    if (!scale_by.is_one()) {
      for (int c = 0; c < n; ++c) {
        if (!work.a[index(col, c, n)].is_zero()) work.a[index(col, c, n)] *= scale_by;
        if (!out.a[index(col, c, n)].is_zero()) out.a[index(col, c, n)] *= scale_by;
      }
    }
    for (int r = 0; r < n; ++r) {
      if (r == col) continue;
      const QI f = work.a[index(r, col, n)];
      if (f.is_zero()) continue;
      for (int c = 0; c < n; ++c) {
        const QI& wv = work.a[index(col, c, n)];
        if (!wv.is_zero()) work.a[index(r, c, n)] -= f * wv;
        const QI& ov = out.a[index(col, c, n)];
        if (!ov.is_zero()) out.a[index(r, c, n)] -= f * ov;
      }
    }
  }
  return out;
}

QI trace(const DenseMatrix& x) {
  check_square(x);
  QI sum;
  for (int k = 0; k < x.rows; ++k) sum += x.a[index(k, k, x.cols)];
  return sum;
}

bool operator==(const DenseMatrix& x, const DenseMatrix& y) {
  return x.rows == y.rows && x.cols == y.cols && x.a == y.a;
}

bool is_zero(const DenseMatrix& x) {
  for (const QI& v : x.a) {
    if (!v.is_zero()) return false;
  }
  return true;
}

}  // namespace mqm::exact
