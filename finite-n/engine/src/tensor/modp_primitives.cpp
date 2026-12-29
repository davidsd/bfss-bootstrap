#include "tensor/modp_primitives.h"

#include <algorithm>
#include <bit>
#include <map>
#include <mutex>
#include <stdexcept>
#include <string>
#include <tuple>

#include "tensor/basis.h"
#include "tensor/clifford.h"
#include "tensor/primitives.h"

namespace mqm::modp {

namespace {
// Primitive tensors depend only on the prime and the factor: built once per process (a lock around the cache: steps start
// threads per batch of work, and a per-thread cache rebuilt them per thread, measured 5% of SU(3) L8 rows), then copied
// and relabelled.
std::mutex cache_lock;
// keyed by the prime AND the field's square root of -1: a primitive with entries in Q(i) differs between the two
// embeddings (the conjugate field, modp::conjugate, builds the complex conjugate networks: the dagger)
using Key = std::tuple<std::uint64_t, std::uint64_t, int, int, int, std::string>;
Tensor relabel(Tensor t, std::vector<int> labels) {
  t.labels = std::move(labels);
  return t;
}
}  // namespace

static Tensor metric_build(const Fp& f, const group::GroupFactor& g, group::RepKind kind, const exact::Rational& charge);

Tensor metric(const Fp& f, const group::GroupFactor& g, group::RepKind kind, const exact::Rational& charge, int la,
              int lb) {
  static std::map<Key, Tensor> cache;
  const Key key{f.p, f.i, static_cast<int>(g.type), g.n, static_cast<int>(kind), charge.str()};
  const std::lock_guard<std::mutex> lock(cache_lock);
  auto it = cache.find(key);
  if (it == cache.end()) it = cache.emplace(key, metric_build(f, g, kind, charge)).first;
  return relabel(it->second, {la, lb});
}

static Tensor metric_build(const Fp& f, const group::GroupFactor& g, group::RepKind kind, const exact::Rational& charge) {
  const int la = 0, lb = 1;
  const tensor::RepBasis& b = tensor::rep_basis(g, kind, charge);
  Tensor t{{la, lb}, {b.dim, b.dim}, {}};
  t.data.resize(t.size());
  for (int r = 0; r < b.dim; ++r)
    for (int c = 0; c < b.dim; ++c) t.data[static_cast<std::size_t>(r) * b.dim + c] = f.from_qi(b.metric.at(r, c));
  return t;
}

static Tensor gamma_build(const Fp& f, int d);

Tensor gamma(const Fp& f, int d, int lI, int la, int lb) {
  static std::map<std::tuple<std::uint64_t, std::uint64_t, int>, Tensor> cache;
  const std::lock_guard<std::mutex> lock(cache_lock);
  auto it = cache.find({f.p, f.i, d});
  if (it == cache.end()) it = cache.emplace(std::make_tuple(f.p, f.i, d), gamma_build(f, d)).first;
  return relabel(it->second, {lI, la, lb});
}

static Tensor gamma_build(const Fp& f, int d) {
  const int lI = 0, la = 1, lb = 2;
  const tensor::CliffordModule& m = tensor::real_clifford_module(d);
  Tensor t{{lI, la, lb}, {d, m.n, m.n}, {}};
  t.data.resize(t.size());
  for (int I = 0; I < d; ++I)
    for (int a = 0; a < m.n; ++a)
      for (int b = 0; b < m.n; ++b)
        t.data[(static_cast<std::size_t>(I) * m.n + a) * m.n + b] = f.from_qi(m.gamma[I].at(a, b));
  return t;
}


static Tensor commutant_build(const Fp& f, int d);

Tensor commutant(const Fp& f, int d, int lr, int la, int lb) {
  static std::map<std::tuple<std::uint64_t, std::uint64_t, int>, Tensor> cache;
  const std::lock_guard<std::mutex> lock(cache_lock);
  auto it = cache.find({f.p, f.i, d});
  if (it == cache.end()) it = cache.emplace(std::make_tuple(f.p, f.i, d), commutant_build(f, d)).first;
  return relabel(it->second, {lr, la, lb});
}

static Tensor commutant_build(const Fp& f, int d) {
  const tensor::SparseTensor s = tensor::commutant_tensor(tensor::real_clifford_module(d));  // dims {k, n, n}
  if (s.dims.size() != 3 || s.dims[0] == 0)
    throw std::invalid_argument("modp::commutant: the spinor module of Spin(" + std::to_string(d) +
                                ") has no commutant matrix");
  Tensor t{{0, 1, 2}, s.dims, {}};
  t.data.assign(t.size(), 0);
  for (const auto& [idx, v] : s.entries)
    t.data[(static_cast<std::size_t>(idx[0]) * s.dims[1] + idx[1]) * s.dims[2] + idx[2]] = f.from_qi(v);
  return t;
}

namespace {

// A signed permutation matrix: the column of each row's only nonzero entry and its sign (+1 or -1).
struct SignedPermutation {
  std::vector<int> col_of_row, sign_of_row, row_of_col, sign_of_col;
};

SignedPermutation signed_permutation(const exact::DenseMatrix& m, int d) {
  SignedPermutation s;
  s.col_of_row.assign(static_cast<std::size_t>(m.rows), -1);
  s.sign_of_row.assign(static_cast<std::size_t>(m.rows), 0);
  s.row_of_col.assign(static_cast<std::size_t>(m.cols), -1);
  s.sign_of_col.assign(static_cast<std::size_t>(m.cols), 0);
  for (int r = 0; r < m.rows; ++r)
    for (int c = 0; c < m.cols; ++c) {
      const exact::QI& v = m.at(r, c);
      if (v.is_zero()) continue;
      const int sg = v == exact::QI(1) ? 1 : (v == exact::QI(-1) ? -1 : 0);
      if (!sg || s.col_of_row[static_cast<std::size_t>(r)] >= 0 || s.row_of_col[static_cast<std::size_t>(c)] >= 0)
        throw std::logic_error("modp::spin_commutant: a gamma matrix of Spin(" + std::to_string(d) +
                               ") is not a signed permutation");
      s.col_of_row[static_cast<std::size_t>(r)] = c, s.sign_of_row[static_cast<std::size_t>(r)] = sg;
      s.row_of_col[static_cast<std::size_t>(c)] = r, s.sign_of_col[static_cast<std::size_t>(c)] = sg;
    }
  for (int r = 0; r < m.rows; ++r)
    if (s.col_of_row[static_cast<std::size_t>(r)] < 0)
      throw std::logic_error("modp::spin_commutant: a gamma matrix of Spin(" + std::to_string(d) + ") is singular");
  return s;
}

// The solutions M of M = e Gamma[I] M Gamma[I] for every I (e = +1: M commutes with every gamma; e = -1: it
// anticommutes), as matrices of entries 0, +1, -1 with disjoint supports: (Gamma M Gamma)(a, b) =
// Gamma(a, c_a) M(c_a, r_b) Gamma(r_b, b) ties M(a, b) to M(c_a, r_b) by a sign; a component of these ties is one basis
// matrix unless its ties contradict (then its entries vanish).
std::vector<std::vector<int>> sign_solutions(const std::vector<SignedPermutation>& g, int n, int e) {
  const std::size_t N = static_cast<std::size_t>(n) * static_cast<std::size_t>(n);
  std::vector<std::size_t> parent(N);
  std::vector<int> sign(N, 1);  // M_v = sign[v] M_parent[v]
  std::vector<char> bad(N, 0);
  for (std::size_t v = 0; v < N; ++v) parent[v] = v;
  const auto find = [&](std::size_t v) {
    int s = 1;
    std::size_t r = v;
    while (parent[r] != r) s *= sign[r], r = parent[r];
    std::size_t cur = v;
    int cs = s;
    while (parent[cur] != cur) {  // path compression
      const std::size_t next = parent[cur];
      const int ns = cs * sign[cur];
      parent[cur] = r, sign[cur] = cs;
      cur = next, cs = ns;
    }
    return std::make_pair(r, s);
  };
  for (const SignedPermutation& G : g)
    for (int a = 0; a < n; ++a)
      for (int b = 0; b < n; ++b) {
        const int ca = G.col_of_row[static_cast<std::size_t>(a)], rb = G.row_of_col[static_cast<std::size_t>(b)];
        const int s = e * G.sign_of_row[static_cast<std::size_t>(a)] * G.sign_of_col[static_cast<std::size_t>(b)];
        const std::size_t u = static_cast<std::size_t>(a) * n + b, w = static_cast<std::size_t>(ca) * n + rb;
        // M_u = s M_w
        const auto [ru, su] = find(u);
        const auto [rw, sw] = find(w);
        if (ru == rw) {
          if (su != s * sw) bad[ru] = 1;
          continue;
        }
        // su M_ru = s sw M_rw
        parent[ru] = rw, sign[ru] = su * s * sw;
        if (bad[ru]) bad[rw] = 1;
      }
  std::vector<std::vector<int>> out;
  std::vector<std::size_t> slot(N, static_cast<std::size_t>(-1));
  for (std::size_t v = 0; v < N; ++v) {
    const auto [r, s] = find(v);
    if (bad[r]) continue;
    if (slot[r] == static_cast<std::size_t>(-1)) slot[r] = out.size(), out.emplace_back(N, 0);
    out[slot[r]][v] = s;
  }
  for (auto& m : out) {  // the first nonzero entry +1
    std::size_t v = 0;
    while (m[v] == 0) ++v;
    if (m[v] < 0)
      for (int& x : m) x = -x;
  }
  return out;
}

}  // namespace

static const std::vector<std::vector<int>>& spin_commutant_matrices(int d);

int spin_commutant_size(int d) {
  const std::lock_guard<std::mutex> lock(cache_lock);
  return static_cast<int>(spin_commutant_matrices(d).size());
}

Tensor spin_commutant(const Fp& f, int d, int element, int la, int lb) {
  static std::map<std::tuple<std::uint64_t, int, int>, Tensor> cache;
  const std::lock_guard<std::mutex> lock(cache_lock);
  const auto key = std::make_tuple(f.p, d, element);
  auto it = cache.find(key);
  if (it == cache.end()) {
    const std::vector<std::vector<int>>& all = spin_commutant_matrices(d);
    if (element < 0 || element >= static_cast<int>(all.size()))
      throw std::invalid_argument("modp::spin_commutant: no element " + std::to_string(element) + " for Spin(" +
                                  std::to_string(d) + ")");
    const int n = tensor::real_clifford_module(d).n;
    Tensor t{{0, 1}, {n, n}, {}};
    t.data.resize(t.size());
    const std::vector<int>& m = all[static_cast<std::size_t>(element)];
    for (std::size_t v = 0; v < m.size(); ++v) t.data[v] = f.from_int(m[v]);
    it = cache.emplace(key, std::move(t)).first;
  }
  return relabel(it->second, {la, lb});
}

// Called under cache_lock.
static const std::vector<std::vector<int>>& spin_commutant_matrices(int d) {
  static std::map<int, std::vector<std::vector<int>>> cache;
  auto it = cache.find(d);
  if (it != cache.end()) return it->second;
  const tensor::CliffordModule& m = tensor::real_clifford_module(d);
  const int n = m.n;
  std::vector<SignedPermutation> g;
  for (const exact::DenseMatrix& G : m.gamma) g.push_back(signed_permutation(G, d));
  std::vector<std::vector<int>> plus = sign_solutions(g, n, 1), minus = sign_solutions(g, n, -1);
  // the identity first: it is one of the matrices when the gammas move every diagonal entry to every other; otherwise it
  // replaces the first matrix on the diagonal (a sum of the diagonal ones, so the span is unchanged)
  std::vector<int> one(static_cast<std::size_t>(n) * n, 0);
  for (int a = 0; a < n; ++a) one[static_cast<std::size_t>(a) * n + a] = 1;
  std::size_t at = plus.size();
  for (std::size_t k = 0; k < plus.size() && at == plus.size(); ++k)
    if (plus[k] == one) at = k;
  for (std::size_t k = 0; k < plus.size() && at == plus.size(); ++k)
    if (plus[k][0] != 0) at = k, plus[k] = one;
  if (at == plus.size()) throw std::logic_error("modp::spin_commutant: the identity is not in the commutant");
  std::rotate(plus.begin(), plus.begin() + static_cast<std::ptrdiff_t>(at), plus.begin() + static_cast<std::ptrdiff_t>(at) + 1);
  // verification: M Gamma[I] = e Gamma[I] M exactly, entry by entry (signed permutations: one term each side)
  for (int e : {1, -1})
    for (const std::vector<int>& M : e > 0 ? plus : minus)
      for (const SignedPermutation& G : g)
        for (int a = 0; a < n; ++a)
          for (int b = 0; b < n; ++b) {
            // (M G)(a, b) = M(a, r_b) G(r_b, b); (G M)(a, b) = G(a, c_a) M(c_a, b)
            const int rb = G.row_of_col[static_cast<std::size_t>(b)], ca = G.col_of_row[static_cast<std::size_t>(a)];
            const int mg = M[static_cast<std::size_t>(a) * n + rb] * G.sign_of_col[static_cast<std::size_t>(b)];
            const int gm = G.sign_of_row[static_cast<std::size_t>(a)] * M[static_cast<std::size_t>(ca) * n + b];
            if (mg != e * gm) throw std::logic_error("modp::spin_commutant: verification failed");
          }
  plus.insert(plus.end(), minus.begin(), minus.end());
  return cache.emplace(d, std::move(plus)).first->second;
}

static Tensor spinor_half_build(int d, int sign);

Tensor spinor_half(const Fp& f, int d, int sign, int lh, int la) {
  static std::map<std::tuple<std::uint64_t, int, int>, Tensor> cache;
  const std::lock_guard<std::mutex> lock(cache_lock);
  const auto key = std::make_tuple(f.p, d, sign);
  auto it = cache.find(key);
  if (it == cache.end()) it = cache.emplace(key, spinor_half_build(d, sign)).first;
  return relabel(it->second, {lh, la});
}

static Tensor spinor_half_build(int d, int sign) {
  const tensor::CliffordModule& m = tensor::real_clifford_module(d);
  std::vector<int> idx;
  for (int a = 0; a < m.n; ++a) {
    for (int b = 0; b < m.n; ++b)
      if (a != b && !m.orientation.at(a, b).is_zero())
        throw std::invalid_argument("modp::spinor_half: the orientation of Spin(" + std::to_string(d) + ") is not diagonal");
    const exact::QI& o = m.orientation.at(a, a);
    if (o == exact::QI(sign)) idx.push_back(a);
    else if (!(o == exact::QI(-sign)))
      throw std::invalid_argument("modp::spinor_half: Spin(" + std::to_string(d) + ") has no real spinor halves");
  }
  if (2 * static_cast<int>(idx.size()) != m.n)
    throw std::invalid_argument("modp::spinor_half: the halves of the spinor module of Spin(" + std::to_string(d) +
                                ") differ in size");
  const int h = m.n / 2;
  Tensor t{{0, 1}, {h, m.n}, {}};
  t.data.assign(t.size(), 0);
  for (int k = 0; k < h; ++k) t.data[static_cast<std::size_t>(k) * m.n + idx[static_cast<std::size_t>(k)]] = 1;
  return t;
}

namespace {

constexpr std::uint64_t kMaxEpsilonEntries = std::uint64_t{1} << 24;

std::uint64_t binomial(int n, int k) {
  if (k < 0 || k > n) return 0;
  std::uint64_t c = 1;
  for (int j = 1; j <= k; ++j) c = c * static_cast<std::uint64_t>(n - k + j) / static_cast<std::uint64_t>(j);
  return c;
}

// Entries of the dense node (d^d, capped) and of the chain.
std::uint64_t dense_entries(int d) {
  std::uint64_t e = 1;
  for (int k = 0; k < d; ++k) {
    e *= static_cast<std::uint64_t>(d);
    if (e > kMaxEpsilonEntries) return kMaxEpsilonEntries + 1;
  }
  return e;
}
std::uint64_t chain_entries(int d) {
  std::uint64_t e = 0;
  for (int k = 1; k <= d; ++k) e += binomial(d, k - 1) * static_cast<std::uint64_t>(d) * binomial(d, k);
  return e;
}

// The nodes with labels 0..d-1 for the legs and d.. for the bonds; `sign` false: every sign +1 (the permanent).
std::vector<Tensor> epsilon_build(const Fp& f, int d, bool sign) {
  if (d < 1) throw std::invalid_argument("modp::epsilon: no epsilon for d < 1");
  const std::uint64_t dense = dense_entries(d), chain = d <= 30 ? chain_entries(d) : kMaxEpsilonEntries + 1;
  if (std::min(dense, chain) > kMaxEpsilonEntries)
    throw std::invalid_argument("modp::epsilon: epsilon over " + std::to_string(d) + " indices is too large to build");
  if (dense <= chain) {
    Tensor t;
    for (int k = 0; k < d; ++k) t.labels.push_back(k), t.dims.push_back(d);
    t.data.assign(t.size(), 0);
    std::vector<int> p(static_cast<std::size_t>(d));
    for (int k = 0; k < d; ++k) p[static_cast<std::size_t>(k)] = k;
    do {
      int inversions = 0;
      std::size_t lin = 0;
      for (int a = 0; a < d; ++a) {
        lin = lin * static_cast<std::size_t>(d) + static_cast<std::size_t>(p[static_cast<std::size_t>(a)]);
        for (int b = a + 1; b < d; ++b) inversions += p[static_cast<std::size_t>(a)] > p[static_cast<std::size_t>(b)];
      }
      t.data[lin] = sign && inversions % 2 ? f.p - 1 : 1;
    } while (std::next_permutation(p.begin(), p.end()));
    return {t};
  }
  // subsets as bit masks, each ranked among the subsets of its size in increasing order of the mask
  const std::uint32_t full = (std::uint32_t{1} << d) - 1;
  std::vector<std::uint32_t> rank(static_cast<std::size_t>(full) + 1);
  std::vector<std::uint32_t> count(static_cast<std::size_t>(d) + 1, 0);
  for (std::uint32_t s = 0; s <= full; ++s) rank[s] = count[static_cast<std::size_t>(std::popcount(s))]++;
  std::vector<Tensor> out;
  for (int k = 1; k <= d; ++k) {
    Tensor t;
    const int in = static_cast<int>(binomial(d, k - 1)), outdim = static_cast<int>(binomial(d, k));
    if (k > 1) t.labels.push_back(d + k - 2), t.dims.push_back(in);
    t.labels.push_back(k - 1), t.dims.push_back(d);
    if (k < d) t.labels.push_back(d + k - 1), t.dims.push_back(outdim);
    t.data.assign(t.size(), 0);
    for (std::uint32_t s = 0; s <= full; ++s) {
      if (std::popcount(s) != k - 1) continue;
      for (int I = 0; I < d; ++I) {
        if (s >> I & 1u) continue;
        const std::uint32_t u = s | (std::uint32_t{1} << I);
        const bool odd = std::popcount(s >> (I + 1)) % 2;
        std::size_t lin = 0;
        if (k > 1) lin = rank[s];
        lin = lin * static_cast<std::size_t>(d) + static_cast<std::size_t>(I);
        if (k < d) lin = lin * static_cast<std::size_t>(outdim) + rank[u];
        t.data[lin] = sign && odd ? f.p - 1 : 1;
      }
    }
    out.push_back(std::move(t));
  }
  return out;
}

std::vector<Tensor> epsilon_nodes(const Fp& f, int d, bool sign, const std::vector<int>& legs, int& next_label) {
  if (static_cast<int>(legs.size()) != d) throw std::invalid_argument("modp::epsilon: d legs are needed");
  static std::map<std::tuple<std::uint64_t, std::uint64_t, int, bool>, std::vector<Tensor>> cache;
  std::vector<Tensor> nodes;
  {
    const std::lock_guard<std::mutex> lock(cache_lock);
    auto it = cache.find({f.p, f.i, d, sign});
    if (it == cache.end()) it = cache.emplace(std::make_tuple(f.p, f.i, d, sign), epsilon_build(f, d, sign)).first;
    nodes = it->second;
  }
  const int bonds = next_label;
  next_label += d;
  for (Tensor& t : nodes)
    for (int& l : t.labels) l = l < d ? legs[static_cast<std::size_t>(l)] : bonds + (l - d);
  return nodes;
}

}  // namespace

std::vector<Tensor> epsilon(const Fp& f, int d, const std::vector<int>& legs, int& next_label) {
  return epsilon_nodes(f, d, true, legs, next_label);
}

std::vector<Tensor> permanent(const Fp& f, int d, const std::vector<int>& legs, int& next_label) {
  return epsilon_nodes(f, d, false, legs, next_label);
}

static Tensor adjoint_build(const Fp& f, const group::GroupFactor& g);

Tensor adjoint_in_defining(const Fp& f, const group::GroupFactor& g, int lA, int li, int lj) {
  static std::map<std::tuple<std::uint64_t, std::uint64_t, int, int>, Tensor> cache;
  const auto key = std::make_tuple(f.p, f.i, static_cast<int>(g.type), g.n);
  const std::lock_guard<std::mutex> lock(cache_lock);
  auto it = cache.find(key);
  if (it == cache.end()) it = cache.emplace(key, adjoint_build(f, g)).first;
  return relabel(it->second, {lA, li, lj});
}

static Tensor adjoint_build(const Fp& f, const group::GroupFactor& g) {
  const int lA = 0, li = 1, lj = 2;
  const tensor::RepBasis& b = tensor::rep_basis(g, group::RepKind::adjoint);
  if (b.adjoint_matrices.empty())
    throw std::invalid_argument("modp::adjoint_in_defining: no adjoint matrices for " + group::display_name(g));
  const int nA = static_cast<int>(b.adjoint_matrices.size());
  const int n = b.adjoint_matrices[0].rows;
  Tensor t{{lA, li, lj}, {nA, n, n}, {}};
  t.data.resize(t.size());
  for (int A = 0; A < nA; ++A)
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < n; ++j)
        t.data[(static_cast<std::size_t>(A) * n + i) * n + j] = f.from_qi(b.adjoint_matrices[A].at(i, j));
  return t;
}

}  // namespace mqm::modp
