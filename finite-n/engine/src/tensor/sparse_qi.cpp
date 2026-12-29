// Sparse exact matrices over Q(i) for the tensor layer (see sparse_qi.h).
#include "tensor/sparse_qi.h"

#include <algorithm>
#include <stdexcept>

namespace mqm::tensor::detail {

using exact::QI;

SparseQI SparseQI::identity(int n) {
  SparseQI m(n, n);
  for (int i = 0; i < n; ++i) m.row[static_cast<std::size_t>(i)].emplace_back(i, QI(1));
  return m;
}

SparseQI to_sparse(const exact::DenseMatrix& m) {
  SparseQI s(m.rows, m.cols);
  for (int r = 0; r < m.rows; ++r) {
    auto& out = s.row[static_cast<std::size_t>(r)];
    for (int c = 0; c < m.cols; ++c) {
      const QI& v = m.at(r, c);
      if (!v.is_zero()) out.emplace_back(c, v);
    }
  }
  return s;
}

exact::DenseMatrix to_dense(const SparseQI& m) {
  exact::DenseMatrix d(m.rows, m.cols);
  for (int r = 0; r < m.rows; ++r) {
    for (const auto& [c, v] : m.row[static_cast<std::size_t>(r)]) d.at(r, c) = v;
  }
  return d;
}

SparseQI multiply(const SparseQI& x, const SparseQI& y) {
  if (x.cols != y.rows) throw std::invalid_argument("tensor: sparse product of mismatched sizes");
  SparseQI out(x.rows, y.cols);
  std::vector<QI> acc(static_cast<std::size_t>(y.cols));
  std::vector<char> used(static_cast<std::size_t>(y.cols), 0);
  std::vector<int> touched;
  for (int r = 0; r < x.rows; ++r) {
    touched.clear();
    for (const auto& [k, a] : x.row[static_cast<std::size_t>(r)]) {
      for (const auto& [c, b] : y.row[static_cast<std::size_t>(k)]) {
        const auto cc = static_cast<std::size_t>(c);
        if (!used[cc]) {
          used[cc] = 1;
          acc[cc] = a * b;
          touched.push_back(c);
        } else {
          acc[cc] += a * b;
        }
      }
    }
    std::sort(touched.begin(), touched.end());
    auto& o = out.row[static_cast<std::size_t>(r)];
    for (int c : touched) {
      const auto cc = static_cast<std::size_t>(c);
      if (!acc[cc].is_zero()) o.emplace_back(c, acc[cc]);
      used[cc] = 0;
    }
  }
  return out;
}

SparseQI add(const SparseQI& x, const SparseQI& y, const QI& c) {
  if (x.rows != y.rows || x.cols != y.cols) throw std::invalid_argument("tensor: sparse sum of mismatched sizes");
  SparseQI out(x.rows, x.cols);
  for (int r = 0; r < x.rows; ++r) {
    const auto& a = x.row[static_cast<std::size_t>(r)];
    const auto& b = y.row[static_cast<std::size_t>(r)];
    auto& o = out.row[static_cast<std::size_t>(r)];
    std::size_t i = 0, j = 0;
    while (i < a.size() || j < b.size()) {
      if (j == b.size() || (i < a.size() && a[i].first < b[j].first)) {
        o.push_back(a[i]);
        ++i;
      } else if (i == a.size() || b[j].first < a[i].first) {
        QI v = c * b[j].second;
        if (!v.is_zero()) o.emplace_back(b[j].first, std::move(v));
        ++j;
      } else {
        QI v = a[i].second + c * b[j].second;
        if (!v.is_zero()) o.emplace_back(a[i].first, std::move(v));
        ++i;
        ++j;
      }
    }
  }
  return out;
}

SparseQI scale(const QI& s, const SparseQI& x) {
  SparseQI out(x.rows, x.cols);
  if (s.is_zero()) return out;
  for (int r = 0; r < x.rows; ++r) {
    auto& o = out.row[static_cast<std::size_t>(r)];
    for (const auto& [c, v] : x.row[static_cast<std::size_t>(r)]) o.emplace_back(c, s * v);
  }
  return out;
}

namespace {

SparseQI transpose_impl(const SparseQI& x, bool conj) {
  SparseQI out(x.cols, x.rows);
  for (int r = 0; r < x.rows; ++r) {
    for (const auto& [c, v] : x.row[static_cast<std::size_t>(r)]) {
      out.row[static_cast<std::size_t>(c)].emplace_back(r, conj ? v.conj() : v);
    }
  }
  return out;  // rows visited in increasing order, so every output row is sorted
}

}  // namespace

SparseQI transpose(const SparseQI& x) { return transpose_impl(x, false); }

SparseQI conjugate_transpose(const SparseQI& x) { return transpose_impl(x, true); }

SparseQI commutator(const SparseQI& x, const SparseQI& y) { return add(multiply(x, y), multiply(y, x), QI(-1)); }

QI trace_of_product(const SparseQI& x, const SparseQI& y) {
  if (x.cols != y.rows || x.rows != y.cols) throw std::invalid_argument("tensor: trace of a product of mismatched sizes");
  QI t;
  for (int r = 0; r < x.rows; ++r) {
    for (const auto& [k, a] : x.row[static_cast<std::size_t>(r)]) {
      const auto& yr = y.row[static_cast<std::size_t>(k)];
      const auto it = std::lower_bound(yr.begin(), yr.end(), r, [](const auto& e, int col) { return e.first < col; });
      if (it != yr.end() && it->first == r) t += a * it->second;
    }
  }
  return t;
}

bool is_zero(const SparseQI& x) {
  for (const auto& r : x.row) {
    if (!r.empty()) return false;
  }
  return true;
}

bool equal(const SparseQI& x, const SparseQI& y) {
  if (x.rows != y.rows || x.cols != y.cols) return false;
  for (std::size_t r = 0; r < x.row.size(); ++r) {
    const auto& a = x.row[r];
    const auto& b = y.row[r];
    if (a.size() != b.size()) return false;
    for (std::size_t i = 0; i < a.size(); ++i) {
      if (a[i].first != b[i].first || !(a[i].second == b[i].second)) return false;
    }
  }
  return true;
}

QI entry(const SparseQI& x, int r, int c) {
  const auto& xr = x.row[static_cast<std::size_t>(r)];
  const auto it = std::lower_bound(xr.begin(), xr.end(), c, [](const auto& e, int col) { return e.first < col; });
  if (it != xr.end() && it->first == c) return it->second;
  return QI();
}

SparseQI restrict(const SparseQI& x, const std::vector<int>& rows, const std::vector<int>& cols) {
  std::vector<int> new_col(static_cast<std::size_t>(x.cols), -1);
  for (std::size_t j = 0; j < cols.size(); ++j) new_col[static_cast<std::size_t>(cols[j])] = static_cast<int>(j);
  SparseQI out(static_cast<int>(rows.size()), static_cast<int>(cols.size()));
  for (std::size_t i = 0; i < rows.size(); ++i) {
    auto& o = out.row[i];
    for (const auto& [c, v] : x.row[static_cast<std::size_t>(rows[i])]) {
      const int nc = new_col[static_cast<std::size_t>(c)];
      if (nc >= 0) o.emplace_back(nc, v);
    }
    std::sort(o.begin(), o.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
  }
  return out;
}

}  // namespace mqm::tensor::detail
