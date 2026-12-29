// The primitive tensors of docs/MODEL_FORMAT.md §5 in the bases of tensor/basis.h and tensor/clifford.h.
#include "tensor/primitives.h"

#include <algorithm>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "tensor/sparse_qi.h"

namespace mqm::tensor {

namespace {

using detail::SparseQI;
using exact::QI;

// Larger tensors are refused rather than filling memory: about 16 million entries.
constexpr std::uint64_t kMaxEntries = std::uint64_t{1} << 24;

SparseTensor matrix_tensor(const exact::DenseMatrix& m) {
  SparseTensor t;
  t.dims = {m.rows, m.cols};
  for (int r = 0; r < m.rows; ++r) {
    for (int c = 0; c < m.cols; ++c) {
      if (!m.at(r, c).is_zero()) t.entries.emplace_back(std::vector<int>{r, c}, m.at(r, c));
    }
  }
  return t;
}

// Appends the entries of the sparse matrix x with the index prefix in front of (p, q); rows of x are sorted, so the
// entries come in lexicographic order.
void append_matrix(SparseTensor& t, const std::vector<int>& prefix, const SparseQI& x) {
  for (int p = 0; p < x.rows; ++p) {
    for (const auto& [q, v] : x.row[static_cast<std::size_t>(p)]) {
      std::vector<int> idx = prefix;
      idx.push_back(p);
      idx.push_back(q);
      t.entries.emplace_back(std::move(idx), v);
    }
  }
}

// The sign of a permutation of distinct integers (by counting inversions).
int permutation_sign(const std::vector<int>& p) {
  int inversions = 0;
  for (std::size_t a = 0; a < p.size(); ++a) {
    for (std::size_t b = a + 1; b < p.size(); ++b) {
      if (p[a] > p[b]) ++inversions;
    }
  }
  return inversions % 2 == 0 ? 1 : -1;
}

}  // namespace

SparseTensor metric_tensor(const RepBasis& r) { return matrix_tensor(r.metric); }

SparseTensor epsilon_tensor(int n) {
  if (n < 1) throw std::invalid_argument("primitives: eps needs at least one index");
  std::uint64_t count = 1;
  for (int k = 2; k <= n; ++k) {
    count *= static_cast<std::uint64_t>(k);
    if (count > kMaxEntries) {
      throw std::invalid_argument("primitives: eps over " + std::to_string(n) + " indices has too many entries");
    }
  }
  SparseTensor t;
  t.dims.assign(static_cast<std::size_t>(n), n);
  std::vector<int> p(static_cast<std::size_t>(n));
  std::iota(p.begin(), p.end(), 0);
  do {  // std::next_permutation visits the permutations in lexicographic order
    t.entries.emplace_back(p, QI(permutation_sign(p)));
  } while (std::next_permutation(p.begin(), p.end()));
  return t;
}

SparseTensor epshat_tensor() {
  SparseTensor t = epsilon_tensor(3);
  for (auto& e : t.entries) e.second = QI::i() * e.second;
  return t;
}

SparseTensor gamma_tensor(const CliffordModule& m) {
  const std::vector<SparseQI> g = detail::sparse_gammas(m);
  SparseTensor t;
  t.dims = {m.d, m.n, m.n};
  for (int i = 0; i < m.d; ++i) append_matrix(t, {i}, g[static_cast<std::size_t>(i)]);
  return t;
}

SparseTensor gamma_as_tensor(const CliffordModule& m, int k) {
  if (k < 0) throw std::invalid_argument("primitives: GammaAS needs k >= 0");
  const std::vector<SparseQI> g = detail::sparse_gammas(m);
  // Entries: one per row of each product, for each ordered k-tuple of distinct indices.
  std::uint64_t count = static_cast<std::uint64_t>(m.n);
  for (int j = 0; j < k; ++j) {
    count *= static_cast<std::uint64_t>(std::max(m.d - j, 0));
    if (count > kMaxEntries) {
      throw std::invalid_argument("primitives: GammaAS with " + std::to_string(k) + " indices has too many entries");
    }
  }
  SparseTensor t;
  t.dims.assign(static_cast<std::size_t>(k), m.d);
  t.dims.push_back(m.n);
  t.dims.push_back(m.n);
  if (k > m.d) return t;
  // Every k-tuple in lexicographic order; tuples with a repeated index give zero. For distinct indices the
  // antisymmetrised product equals the ordered product (tensor/clifford.h).
  std::vector<int> idx(static_cast<std::size_t>(k), 0);
  while (true) {
    std::vector<int> sorted = idx;
    std::sort(sorted.begin(), sorted.end());
    if (std::adjacent_find(sorted.begin(), sorted.end()) == sorted.end()) {
      append_matrix(t, idx, detail::gamma_product(g, m.n, idx));
    }
    int pos = k - 1;
    while (pos >= 0 && idx[static_cast<std::size_t>(pos)] == m.d - 1) {
      idx[static_cast<std::size_t>(pos)] = 0;
      --pos;
    }
    if (pos < 0) break;
    ++idx[static_cast<std::size_t>(pos)];
  }
  return t;
}

SparseTensor omega_tensor(const RepBasis& r) {
  const bool symplectic = r.group.type == group::GroupType::sp &&
                          (r.kind == group::RepKind::fundamental || r.kind == group::RepKind::antifundamental);
  if (!symplectic) {
    throw std::invalid_argument("primitives: Omega exists only on the fundamental and antifundamental of Sp(n), not on " +
                                group::display_name(r.group));
  }
  return matrix_tensor(r.metric);  // the metric of these representations is Omega (tensor/basis.h)
}

SparseTensor commutant_tensor(const CliffordModule& m) {
  SparseTensor t;
  const int k = static_cast<int>(m.commutant.size());
  t.dims = {k, m.n, m.n};
  for (int r = 0; r < k; ++r) {
    const auto& c = m.commutant[static_cast<std::size_t>(r)];
    if (c.rows != m.n || c.cols != m.n) throw std::invalid_argument("primitives: commutant matrix of the wrong size");
    append_matrix(t, {r}, detail::to_sparse(c));
  }
  return t;
}

}  // namespace mqm::tensor
