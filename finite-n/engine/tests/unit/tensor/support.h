#pragma once
// Support for the tensor-layer unit tests: minimal checks (each failure prints its location and the test exits
// nonzero) and a small sparse exact matrix over Q(i), written independently of the library, so that checks on
// matrices of size up to 256 stay fast.
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <utility>
#include <vector>

#include "exact/dense.h"
#include "exact/qi.h"

namespace tensor_test {

inline int& failures() {
  static int count = 0;
  return count;
}

inline int& checks() {
  static int count = 0;
  return count;
}

inline int finish(const char* name) {
  if (failures() == 0) {
    std::printf("%s: %d checks passed\n", name, checks());
    return EXIT_SUCCESS;
  }
  std::printf("%s: %d of %d checks FAILED\n", name, failures(), checks());
  return EXIT_FAILURE;
}

using mqm::exact::DenseMatrix;
using mqm::exact::QI;

// Rows of (column, value), columns increasing, no zeros.
struct SM {
  int rows = 0;
  int cols = 0;
  std::vector<std::vector<std::pair<int, QI>>> r;
  SM() = default;
  SM(int nr, int nc) : rows(nr), cols(nc), r(static_cast<std::size_t>(nr)) {}
};

inline SM eye(int n) {
  SM m(n, n);
  for (int i = 0; i < n; ++i) m.r[static_cast<std::size_t>(i)].emplace_back(i, QI(1));
  return m;
}

inline SM sparse(const DenseMatrix& d) {
  SM m(d.rows, d.cols);
  for (int i = 0; i < d.rows; ++i) {
    for (int j = 0; j < d.cols; ++j) {
      if (!d.at(i, j).is_zero()) m.r[static_cast<std::size_t>(i)].emplace_back(j, d.at(i, j));
    }
  }
  return m;
}

inline SM mul(const SM& x, const SM& y) {
  SM out(x.rows, y.cols);
  std::vector<QI> acc(static_cast<std::size_t>(y.cols));
  std::vector<int> mark(static_cast<std::size_t>(y.cols), -1);
  for (int i = 0; i < x.rows; ++i) {
    std::vector<int> cols;
    for (const auto& [k, a] : x.r[static_cast<std::size_t>(i)]) {
      for (const auto& [j, b] : y.r[static_cast<std::size_t>(k)]) {
        const auto jj = static_cast<std::size_t>(j);
        if (mark[jj] != i) {
          mark[jj] = i;
          acc[jj] = QI();
          cols.push_back(j);
        }
        acc[jj] += a * b;
      }
    }
    std::sort(cols.begin(), cols.end());
    for (int j : cols) {
      if (!acc[static_cast<std::size_t>(j)].is_zero()) out.r[static_cast<std::size_t>(i)].emplace_back(j, acc[static_cast<std::size_t>(j)]);
    }
  }
  return out;
}

// a x + b y
inline SM lin(const QI& a, const SM& x, const QI& b, const SM& y) {
  SM out(x.rows, x.cols);
  for (int i = 0; i < x.rows; ++i) {
    std::vector<std::pair<int, QI>> all;
    for (const auto& [j, v] : x.r[static_cast<std::size_t>(i)]) all.emplace_back(j, a * v);
    for (const auto& [j, v] : y.r[static_cast<std::size_t>(i)]) all.emplace_back(j, b * v);
    std::stable_sort(all.begin(), all.end(), [](const auto& p, const auto& q) { return p.first < q.first; });
    for (std::size_t k = 0; k < all.size();) {
      QI s;
      const int j = all[k].first;
      while (k < all.size() && all[k].first == j) s += all[k++].second;
      if (!s.is_zero()) out.r[static_cast<std::size_t>(i)].emplace_back(j, s);
    }
  }
  return out;
}

inline SM plus(const SM& x, const SM& y) { return lin(QI(1), x, QI(1), y); }
inline SM minus(const SM& x, const SM& y) { return lin(QI(1), x, QI(-1), y); }
inline SM times(const QI& a, const SM& x) { return lin(a, x, QI(0), SM(x.rows, x.cols)); }
inline SM comm(const SM& x, const SM& y) { return minus(mul(x, y), mul(y, x)); }

inline SM tr(const SM& x, bool conjugate = false) {
  SM out(x.cols, x.rows);
  for (int i = 0; i < x.rows; ++i) {
    for (const auto& [j, v] : x.r[static_cast<std::size_t>(i)]) out.r[static_cast<std::size_t>(j)].emplace_back(i, conjugate ? v.conj() : v);
  }
  return out;
}

inline bool zero(const SM& x) {
  for (const auto& row : x.r) {
    if (!row.empty()) return false;
  }
  return true;
}

inline bool same(const SM& x, const SM& y) {
  return x.rows == y.rows && x.cols == y.cols && zero(minus(x, y));
}

inline QI trace(const SM& x) {
  QI t;
  for (int i = 0; i < x.rows; ++i) {
    for (const auto& [j, v] : x.r[static_cast<std::size_t>(i)]) {
      if (j == i) t += v;
    }
  }
  return t;
}

inline QI at(const SM& x, int i, int j) {
  for (const auto& [c, v] : x.r[static_cast<std::size_t>(i)]) {
    if (c == j) return v;
  }
  return QI();
}

}  // namespace tensor_test

#define CHECK(cond)                                                                 \
  do {                                                                              \
    ++tensor_test::checks();                                                        \
    if (!(cond)) {                                                                  \
      ++tensor_test::failures();                                                    \
      std::printf("FAILED %s:%d: %s\n", __FILE__, __LINE__, #cond);                 \
    }                                                                               \
  } while (0)

// Checks that the statement throws the given exception type (or one derived from it).
#define CHECK_THROWS(stmt, type)                                                    \
  do {                                                                              \
    ++tensor_test::checks();                                                        \
    bool thrown_ = false;                                                           \
    try {                                                                           \
      stmt;                                                                         \
    } catch (const type&) {                                                         \
      thrown_ = true;                                                               \
    } catch (...) {                                                                 \
    }                                                                               \
    if (!thrown_) {                                                                 \
      ++tensor_test::failures();                                                    \
      std::printf("FAILED %s:%d: %s does not throw %s\n", __FILE__, __LINE__, #stmt, #type); \
    }                                                                               \
  } while (0)
