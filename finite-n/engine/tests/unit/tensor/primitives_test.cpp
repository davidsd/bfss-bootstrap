// Unit tests for the primitive tensors (tensor/primitives.h) against their definitions.
#include <algorithm>
#include <stdexcept>
#include <vector>

#include "exact/dense.h"
#include "exact/rational.h"
#include "group/group.h"
#include "support.h"
#include "tensor/basis.h"
#include "tensor/clifford.h"
#include "tensor/primitives.h"

using mqm::exact::DenseMatrix;
using mqm::exact::QI;
using mqm::exact::Rational;
using mqm::group::GroupFactor;
using mqm::group::GroupType;
using mqm::group::RepKind;
using mqm::group::Role;
using mqm::tensor::SparseTensor;
using namespace tensor_test;

namespace {

GroupFactor make(GroupType t, int n) { return GroupFactor{"g", t, n, Role::global}; }

// Indices within dims, strictly increasing lexicographically, no zero values.
bool well_formed(const SparseTensor& t) {
  for (std::size_t e = 0; e < t.entries.size(); ++e) {
    const auto& idx = t.entries[e].first;
    if (idx.size() != t.dims.size() || t.entries[e].second.is_zero()) return false;
    for (std::size_t k = 0; k < idx.size(); ++k) {
      if (idx[k] < 0 || idx[k] >= t.dims[k]) return false;
    }
    if (e > 0 && !(t.entries[e - 1].first < idx)) return false;
  }
  return true;
}

// The value at an index tuple (zero when absent).
QI value(const SparseTensor& t, const std::vector<int>& idx) {
  const auto it = std::lower_bound(t.entries.begin(), t.entries.end(), idx,
                                   [](const auto& e, const std::vector<int>& i) { return e.first < i; });
  if (it != t.entries.end() && it->first == idx) return it->second;
  return QI();
}

// The tensor equals a matrix (dims {rows, cols}).
bool equals_matrix(const SparseTensor& t, const DenseMatrix& m) {
  if (t.dims != std::vector<int>{m.rows, m.cols} || !well_formed(t)) return false;
  std::size_t nonzero = 0;
  for (int r = 0; r < m.rows; ++r) {
    for (int c = 0; c < m.cols; ++c) {
      if (!(value(t, {r, c}) == m.at(r, c))) return false;
      if (!m.at(r, c).is_zero()) ++nonzero;
    }
  }
  return nonzero == t.entries.size();
}

// The Levi-Civita sign by cycle decomposition: (-1)^(n - number of cycles); 0 unless a permutation of 0..n-1.
int levi_civita(const std::vector<int>& p) {
  const int n = static_cast<int>(p.size());
  std::vector<int> seen(p.size(), 0);
  for (int v : p) {
    if (v < 0 || v >= n || seen[static_cast<std::size_t>(v)]) return 0;
    seen[static_cast<std::size_t>(v)] = 1;
  }
  std::fill(seen.begin(), seen.end(), 0);
  int cycles = 0;
  for (int i = 0; i < n; ++i) {
    if (seen[static_cast<std::size_t>(i)]) continue;
    ++cycles;
    for (int j = i; !seen[static_cast<std::size_t>(j)]; j = p[static_cast<std::size_t>(j)]) seen[static_cast<std::size_t>(j)] = 1;
  }
  return (n - cycles) % 2 == 0 ? 1 : -1;
}

void epsilon() {
  for (int n = 1; n <= 6; ++n) {
    const SparseTensor t = mqm::tensor::epsilon_tensor(n);
    CHECK(t.dims == std::vector<int>(static_cast<std::size_t>(n), n));
    CHECK(well_formed(t));
    std::size_t factorial = 1;
    for (int k = 2; k <= n; ++k) factorial *= static_cast<std::size_t>(k);
    CHECK(t.entries.size() == factorial);
    std::vector<int> id(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) id[static_cast<std::size_t>(i)] = i;
    CHECK(value(t, id) == QI(1));
    bool ok = true;
    for (const auto& [idx, v] : t.entries) ok = ok && v == QI(levi_civita(idx));
    CHECK(ok);
  }
  CHECK_THROWS(mqm::tensor::epsilon_tensor(0), std::invalid_argument);
  const SparseTensor h = mqm::tensor::epshat_tensor();
  const SparseTensor e = mqm::tensor::epsilon_tensor(3);
  CHECK(h.dims == std::vector<int>({3, 3, 3}));
  CHECK(well_formed(h));
  CHECK(h.entries.size() == 6);
  bool ok = true;
  for (int a = 0; a < 3; ++a) {
    for (int b = 0; b < 3; ++b) {
      for (int c = 0; c < 3; ++c) ok = ok && value(h, {a, b, c}) == QI::i() * QI(levi_civita({a, b, c}));
    }
  }
  CHECK(ok);
  CHECK(value(h, {0, 1, 2}) == QI::i());
  CHECK(value(e, {1, 0, 2}) == QI(-1));
}

void metrics() {
  const auto& su3 = mqm::tensor::rep_basis(make(GroupType::su, 3), RepKind::adjoint);
  CHECK(equals_matrix(mqm::tensor::metric_tensor(su3), su3.metric));
  const auto& v9 = mqm::tensor::rep_basis(make(GroupType::spin, 9), RepKind::vector);
  CHECK(equals_matrix(mqm::tensor::metric_tensor(v9), v9.metric));
  const auto& s5 = mqm::tensor::rep_basis(make(GroupType::spin, 5), RepKind::spinor);
  CHECK(equals_matrix(mqm::tensor::metric_tensor(s5), s5.metric));
  const auto& sp2 = mqm::tensor::rep_basis(make(GroupType::sp, 2), RepKind::fundamental);
  CHECK(equals_matrix(mqm::tensor::metric_tensor(sp2), sp2.metric));
  const auto& q = mqm::tensor::rep_basis(make(GroupType::u1, 0), RepKind::charge, Rational(2));
  CHECK(equals_matrix(mqm::tensor::metric_tensor(q), q.metric));
}

void omega() {
  for (int n = 1; n <= 3; ++n) {
    for (RepKind k : {RepKind::fundamental, RepKind::antifundamental}) {
      const auto& r = mqm::tensor::rep_basis(make(GroupType::sp, n), k);
      const SparseTensor w = mqm::tensor::omega_tensor(r);
      CHECK(equals_matrix(w, r.metric));
      CHECK(w.entries.size() == static_cast<std::size_t>(2 * n));
      // Omega[k, n+k] = 1, Omega[n+k, k] = -1.
      for (int a = 0; a < n; ++a) {
        CHECK(value(w, {a, n + a}) == QI(1));
        CHECK(value(w, {n + a, a}) == QI(-1));
      }
    }
  }
  CHECK_THROWS(mqm::tensor::omega_tensor(mqm::tensor::rep_basis(make(GroupType::su, 2), RepKind::fundamental)),
               std::invalid_argument);
  CHECK_THROWS(mqm::tensor::omega_tensor(mqm::tensor::rep_basis(make(GroupType::spin, 5), RepKind::spinor)),
               std::invalid_argument);
  CHECK_THROWS(mqm::tensor::omega_tensor(mqm::tensor::rep_basis(make(GroupType::sp, 1), RepKind::adjoint)),
               std::invalid_argument);
}

void clifford_tensors(int d) {
  const auto& m = mqm::tensor::real_clifford_module(d);
  const int n = m.n;
  const SparseTensor g = mqm::tensor::gamma_tensor(m);
  CHECK(g.dims == std::vector<int>({d, n, n}));
  CHECK(well_formed(g));
  std::size_t nonzero = 0;
  bool ok = true;
  for (int i = 0; i < d; ++i) {
    for (int p = 0; p < n; ++p) {
      for (int q = 0; q < n; ++q) {
        const QI& v = m.gamma[static_cast<std::size_t>(i)].at(p, q);
        ok = ok && value(g, {i, p, q}) == v;
        if (!v.is_zero()) ++nonzero;
      }
    }
  }
  CHECK(ok);
  CHECK(nonzero == g.entries.size());
  // GammaAS[I1..Ik](p, q) = gamma_antisymmetrized(m, {I1..Ik})(p, q), for every tuple.
  for (int k = 0; k <= std::min(d + 1, d > 9 ? 2 : 3); ++k) {
    const SparseTensor t = mqm::tensor::gamma_as_tensor(m, k);
    std::vector<int> dims(static_cast<std::size_t>(k), d);
    dims.push_back(n);
    dims.push_back(n);
    CHECK(t.dims == dims);
    CHECK(well_formed(t));
    // Both sides in lexicographic order: walk the entries alongside the tuples.
    std::size_t next = 0;
    bool match = true;
    std::vector<int> idx(static_cast<std::size_t>(k), 0);
    while (true) {
      const DenseMatrix as = mqm::tensor::gamma_antisymmetrized(m, idx);
      for (int p = 0; p < n; ++p) {
        for (int q = 0; q < n; ++q) {
          if (as.at(p, q).is_zero()) continue;
          std::vector<int> full = idx;
          full.push_back(p);
          full.push_back(q);
          match = match && next < t.entries.size() && t.entries[next].first == full && t.entries[next].second == as.at(p, q);
          ++next;
        }
      }
      int pos = k - 1;
      while (pos >= 0 && idx[static_cast<std::size_t>(pos)] == d - 1) idx[static_cast<std::size_t>(pos--)] = 0;
      if (pos < 0) break;
      ++idx[static_cast<std::size_t>(pos)];
    }
    CHECK(match);
    CHECK(next == t.entries.size());
    if (k > d) CHECK(t.entries.empty());
  }
  CHECK_THROWS(mqm::tensor::gamma_as_tensor(m, -1), std::invalid_argument);
  // Commutant[r](p, q).
  const SparseTensor c = mqm::tensor::commutant_tensor(m);
  const int k = static_cast<int>(m.commutant.size());
  CHECK(c.dims == std::vector<int>({k, n, n}));
  CHECK(well_formed(c));
  nonzero = 0;
  ok = true;
  for (int r = 0; r < k; ++r) {
    for (int p = 0; p < n; ++p) {
      for (int q = 0; q < n; ++q) {
        const QI& v = m.commutant[static_cast<std::size_t>(r)].at(p, q);
        ok = ok && value(c, {r, p, q}) == v;
        if (!v.is_zero()) ++nonzero;
      }
    }
  }
  CHECK(ok);
  CHECK(nonzero == c.entries.size());
}

}  // namespace

int main() {
  epsilon();
  metrics();
  omega();
  for (int d = 1; d <= 16; ++d) clifford_tensors(d);
  return tensor_test::finish("tensor_primitives");
}
