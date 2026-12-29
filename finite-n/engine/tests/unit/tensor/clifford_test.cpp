// Unit tests for the general Clifford core (tensor/clifford.h), d = 1..16.
#include <cstdint>
#include <stdexcept>
#include <vector>

#include "exact/dense.h"
#include "exact/rational.h"
#include "exact/sparse.h"
#include "group/group.h"
#include "support.h"
#include "tensor/basis.h"
#include "tensor/clifford.h"

using mqm::exact::DenseMatrix;
using mqm::exact::QI;
using mqm::exact::Rational;
using mqm::tensor::CliffordModule;
using namespace tensor_test;

namespace {

// The minimal real Clifford module dimension, and the commutant dimension the classification gives
// (R, C or H by d mod 8: 0, 0, 1, 3, 3, 3, 1, 0, 0 for d = 1..9, then periodic).
const int kModule[17] = {0, 1, 2, 4, 8, 8, 16, 16, 16, 16, 32, 64, 128, 128, 256, 256, 256};
const int kCommutant[17] = {0, 0, 0, 1, 3, 3, 3, 1, 0, 0, 0, 1, 3, 3, 3, 1, 0};

mqm::group::GroupFactor spin(int d) {
  return mqm::group::GroupFactor{"spin", mqm::group::GroupType::spin, d, mqm::group::Role::global};
}

// A signed permutation matrix in integers: row i holds sign[i] at column col[i].
struct Mono {
  std::vector<int> col, sign;
};

bool to_mono(const DenseMatrix& m, Mono& out) {
  out.col.assign(static_cast<std::size_t>(m.rows), -1);
  out.sign.assign(static_cast<std::size_t>(m.rows), 0);
  std::vector<int> used(static_cast<std::size_t>(m.cols), 0);
  for (int i = 0; i < m.rows; ++i) {
    for (int j = 0; j < m.cols; ++j) {
      const QI& v = m.at(i, j);
      if (v.is_zero()) continue;
      if (out.col[static_cast<std::size_t>(i)] >= 0 || used[static_cast<std::size_t>(j)]) return false;
      if (v == QI(1)) out.sign[static_cast<std::size_t>(i)] = 1;
      else if (v == QI(-1)) out.sign[static_cast<std::size_t>(i)] = -1;
      else return false;
      out.col[static_cast<std::size_t>(i)] = j;
      used[static_cast<std::size_t>(j)] = 1;
    }
    if (out.col[static_cast<std::size_t>(i)] < 0) return false;
  }
  return true;
}

Mono mono_mul(const Mono& a, const Mono& b) {
  Mono p{std::vector<int>(a.col.size()), std::vector<int>(a.col.size())};
  for (std::size_t i = 0; i < a.col.size(); ++i) {
    const auto k = static_cast<std::size_t>(a.col[i]);
    p.col[i] = b.col[k];
    p.sign[i] = a.sign[i] * b.sign[k];
  }
  return p;
}

long long mono_trace(const Mono& a) {
  long long t = 0;
  for (std::size_t i = 0; i < a.col.size(); ++i) {
    if (a.col[i] == static_cast<int>(i)) t += a.sign[i];
  }
  return t;
}

// Character theory: the gammas generate (with -1) a group of 2^(d+1) elements +-Gamma_S, S a subset of the indices
// (as an image of the abstract Clifford group of that order). The antisymmetric matrices commuting with every gamma
// are the invariants of that group in Lambda^2 V, of dimension
//   (1 / 2^(d+1)) sum over g of (chi(g)^2 - chi(g^2)) / 2 = (1 / 2^(d+1)) sum over S of (Tr(G_S)^2 - Tr(G_S^2)).
void subsets(const std::vector<Mono>& g, const Mono& cur, std::size_t next, long long& total) {
  const long long t = mono_trace(cur);
  total += t * t - mono_trace(mono_mul(cur, cur));
  for (std::size_t i = next; i < g.size(); ++i) subsets(g, mono_mul(cur, g[i]), i + 1, total);
}

long long antisymmetric_commutant_by_characters(const std::vector<Mono>& g, int n, bool& integral) {
  Mono id{std::vector<int>(static_cast<std::size_t>(n)), std::vector<int>(static_cast<std::size_t>(n), 1)};
  for (int i = 0; i < n; ++i) id.col[static_cast<std::size_t>(i)] = i;
  long long total = 0;
  subsets(g, id, 0, total);
  const long long order = 2LL << g.size();
  integral = total % order == 0;
  return total / order;
}

// An upper bound on the dimension of {R antisymmetric : R gamma_I = gamma_I R} over Q: the number of unknowns minus
// the rank of the linear system modulo a prime (exact::rank_mod_p), with nothing assumed about the gammas.
std::uint32_t commutant_upper_bound(const CliffordModule& m) {
  const int n = m.n;
  std::vector<int> var(static_cast<std::size_t>(n) * static_cast<std::size_t>(n), -1);
  std::uint32_t cols = 0;
  for (int a = 0; a < n; ++a) {
    for (int b = a + 1; b < n; ++b) var[static_cast<std::size_t>(a * n + b)] = static_cast<int>(cols++);
  }
  auto ref = [&](int a, int b, Rational coef, std::vector<std::pair<std::uint32_t, Rational>>& row) {
    if (a == b) return;
    if (a < b) row.emplace_back(static_cast<std::uint32_t>(var[static_cast<std::size_t>(a * n + b)]), coef);
    else row.emplace_back(static_cast<std::uint32_t>(var[static_cast<std::size_t>(b * n + a)]), -coef);
  };
  mqm::exact::SparseMatrix sys(cols);
  for (const auto& gd : m.gamma) {
    const SM g = sparse(gd);
    const SM gt = tr(g);
    for (int i = 0; i < n; ++i) {
      for (int j = 0; j < n; ++j) {
        std::vector<std::pair<std::uint32_t, Rational>> row;
        // (R g)_ij = sum_k R_ik g_kj
        for (const auto& [k, v] : gt.r[static_cast<std::size_t>(j)]) ref(i, k, v.re(), row);
        // - (g R)_ij = - sum_k g_ik R_kj
        for (const auto& [k, v] : g.r[static_cast<std::size_t>(i)]) ref(k, j, -v.re(), row);
        if (!row.empty()) sys.add_row(std::move(row));
      }
    }
  }
  const std::uint64_t p = 2305843009213693951ULL;  // 2^61 - 1, prime
  return cols - mqm::exact::rank_mod_p(sys, p);
}

void module(int d) {
  const CliffordModule& m = mqm::tensor::real_clifford_module(d);
  CHECK(&m == &mqm::tensor::real_clifford_module(d));  // cached
  CHECK(m.d == d);
  CHECK(m.n == kModule[d]);
  CHECK(m.n == mqm::group::dimension(spin(d), mqm::group::RepKind::spinor));
  CHECK(static_cast<int>(m.gamma.size()) == d);
  const int n = m.n;
  std::vector<SM> g;
  std::vector<Mono> mono;
  for (const auto& x : m.gamma) {
    CHECK(x.rows == n && x.cols == n);
    // Entries -1, 0 or 1; real symmetric.
    bool entries = true;
    for (const auto& v : x.a) entries = entries && (v.is_zero() || v == QI(1) || v == QI(-1));
    CHECK(entries);
    g.push_back(sparse(x));
    CHECK(same(g.back(), tr(g.back())));
    Mono mo;
    CHECK(to_mono(x, mo));  // symmetric, squares to 1 and integral: a signed permutation
    mono.push_back(mo);
  }
  // Clifford relations.
  bool clifford = true;
  for (int i = 0; i < d; ++i) {
    for (int j = 0; j < d; ++j) {
      const SM ac = plus(mul(g[static_cast<std::size_t>(i)], g[static_cast<std::size_t>(j)]),
                         mul(g[static_cast<std::size_t>(j)], g[static_cast<std::size_t>(i)]));
      clifford = clifford && (i == j ? same(ac, times(QI(2), eye(n))) : zero(ac));
    }
  }
  CHECK(clifford);
  // Orientation: the ordered product; it squares to (-1)^(d(d-1)/2); it commutes with every gamma for odd d and
  // anticommutes for even d.
  SM w = eye(n);
  for (const auto& x : g) w = mul(w, x);
  CHECK(same(w, sparse(m.orientation)));
  const long long sq_sign = ((d * (d - 1) / 2) % 2 == 0) ? 1 : -1;
  CHECK(same(mul(w, w), times(QI(sq_sign), eye(n))));
  for (const auto& x : g) {
    if (d % 2 == 1) CHECK(zero(comm(w, x)));
    else CHECK(zero(plus(mul(w, x), mul(x, w))));
  }
  if (d % 4 == 0) {
    CHECK(same(tr(w), w));            // symmetric with square 1: two real eigenspaces
    CHECK(trace(w) == QI(0));         // of equal dimension n/2
  }
  // Commutant: the count the classification gives, computed here by characters.
  CHECK(static_cast<int>(m.commutant.size()) == kCommutant[d]);
  CHECK(static_cast<int>(m.commutant.size()) == mqm::group::dimension(spin(d), mqm::group::RepKind::commutant));
  bool integral = false;
  const long long by_characters = antisymmetric_commutant_by_characters(mono, n, integral);
  CHECK(integral);
  CHECK(by_characters == kCommutant[d]);
  // Defining property.
  std::vector<SM> r;
  for (const auto& x : m.commutant) {
    CHECK(x.rows == n && x.cols == n);
    bool real = true;
    for (const auto& v : x.a) real = real && v.is_real();
    CHECK(real);
    r.push_back(sparse(x));
    CHECK(same(tr(r.back()), times(QI(-1), r.back())));
    bool commutes = true;
    for (const auto& y : g) commutes = commutes && zero(comm(r.back(), y));
    CHECK(commutes);
  }
  // Linear independence (invertible Gram matrix of Tr(R_a^T R_b)), so with the dimension above they span it all.
  if (!r.empty()) {
    DenseMatrix gram(static_cast<int>(r.size()), static_cast<int>(r.size()));
    for (std::size_t a = 0; a < r.size(); ++a) {
      for (std::size_t b = 0; b < r.size(); ++b) gram.at(static_cast<int>(a), static_cast<int>(b)) = trace(mul(tr(r[a]), r[b]));
    }
    bool invertible = true;
    try {
      (void)mqm::exact::inverse(gram);
    } catch (const std::domain_error&) {
      invertible = false;
    }
    CHECK(invertible);
  }
  // With three: quaternion units, R_0 R_1 = R_2 and each squares to -1. With one: a complex structure.
  for (const auto& x : r) {
    if (r.size() == 1 || r.size() == 3) CHECK(same(mul(x, x), times(QI(-1), eye(n))));
  }
  if (r.size() == 3) CHECK(same(mul(r[0], r[1]), r[2]));
  // A second, independent bound on the dimension of the whole commutant, from exact linear algebra modulo a prime.
  if (n <= 32) CHECK(commutant_upper_bound(m) == m.commutant.size());
}

// gamma_antisymmetrized against its definition (1/k!) sum_s sign(s) gamma[I_s(1)] ... gamma[I_s(k)].
void antisymmetrized_by_definition(int d) {
  const CliffordModule& m = mqm::tensor::real_clifford_module(d);
  const int n = m.n;
  std::vector<SM> g;
  for (const auto& x : m.gamma) g.push_back(sparse(x));
  const std::vector<std::vector<int>> perms2 = {{0, 1}, {1, 0}};
  const std::vector<int> sign2 = {1, -1};
  const std::vector<std::vector<int>> perms3 = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
  const std::vector<int> sign3 = {1, -1, -1, 1, 1, -1};
  bool ok = true;
  for (int k = 1; k <= 3; ++k) {
    std::vector<int> idx(static_cast<std::size_t>(k), 0);
    while (true) {
      SM def(n, n);
      if (k == 1) {
        def = g[static_cast<std::size_t>(idx[0])];
      } else {
        const auto& perms = k == 2 ? perms2 : perms3;
        const auto& signs = k == 2 ? sign2 : sign3;
        for (std::size_t s = 0; s < perms.size(); ++s) {
          SM p = eye(n);
          for (int t : perms[s]) p = mul(p, g[static_cast<std::size_t>(idx[static_cast<std::size_t>(t)])]);
          def = plus(def, times(QI(signs[s]), p));
        }
        def = times(QI(Rational(1, k == 2 ? 2 : 6)), def);
      }
      ok = ok && same(def, sparse(mqm::tensor::gamma_antisymmetrized(m, idx)));
      int pos = k - 1;
      while (pos >= 0 && idx[static_cast<std::size_t>(pos)] == d - 1) idx[static_cast<std::size_t>(pos--)] = 0;
      if (pos < 0) break;
      ++idx[static_cast<std::size_t>(pos)];
    }
  }
  CHECK(ok);
}

void antisymmetrized(int d) {
  const CliffordModule& m = mqm::tensor::real_clifford_module(d);
  const int n = m.n;
  std::vector<SM> g;
  for (const auto& x : m.gamma) g.push_back(sparse(x));
  CHECK(same(sparse(mqm::tensor::gamma_antisymmetrized(m, {})), eye(n)));
  CHECK(zero(sparse(mqm::tensor::gamma_antisymmetrized(m, {0, 0}))));
  CHECK(mqm::tensor::gamma_antisymmetrized(m, {0, 0}).rows == n);
  CHECK(same(sparse(mqm::tensor::gamma_antisymmetrized(m, {d - 1})), g[static_cast<std::size_t>(d - 1)]));
  if (d >= 2) {
    CHECK(zero(sparse(mqm::tensor::gamma_antisymmetrized(m, {1, 0, 1}))));
    const SM ab = sparse(mqm::tensor::gamma_antisymmetrized(m, {0, d - 1}));
    CHECK(same(ab, mul(g[0], g[static_cast<std::size_t>(d - 1)])));
    CHECK(same(sparse(mqm::tensor::gamma_antisymmetrized(m, {d - 1, 0})), times(QI(-1), ab)));
  }
  if (d >= 4) {
    const std::vector<int> idx = {3, 0, d >= 5 ? d - 1 : 2, 1};  // distinct indices
    SM p = eye(n);
    for (int i : idx) p = mul(p, g[static_cast<std::size_t>(i)]);
    const SM as = sparse(mqm::tensor::gamma_antisymmetrized(m, idx));
    CHECK(same(as, p));
    // Antisymmetry under each transposition of two positions.
    for (std::size_t a = 0; a < idx.size(); ++a) {
      for (std::size_t b = a + 1; b < idx.size(); ++b) {
        std::vector<int> sw = idx;
        std::swap(sw[a], sw[b]);
        CHECK(same(sparse(mqm::tensor::gamma_antisymmetrized(m, sw)), times(QI(-1), as)));
      }
    }
    CHECK(zero(sparse(mqm::tensor::gamma_antisymmetrized(m, {3, 0, 3, 1}))));
  }
  // All d indices: the orientation.
  std::vector<int> all;
  for (int i = 0; i < d; ++i) all.push_back(i);
  CHECK(same(sparse(mqm::tensor::gamma_antisymmetrized(m, all)), sparse(m.orientation)));
  CHECK_THROWS(mqm::tensor::gamma_antisymmetrized(m, {d}), std::logic_error);
  CHECK_THROWS(mqm::tensor::gamma_antisymmetrized(m, {-1}), std::logic_error);
}

void generators(int d) {
  const CliffordModule& m = mqm::tensor::real_clifford_module(d);
  const int n = m.n;
  std::vector<SM> g;
  for (const auto& x : m.gamma) g.push_back(sparse(x));
  const std::vector<DenseMatrix> sigma = mqm::tensor::spin_generators(m);
  CHECK(static_cast<int>(sigma.size()) == d * (d - 1) / 2);
  // The vector generators M^{IJ} = E_IJ - E_JI of tensor/basis.h, in the same order.
  const auto& vec = mqm::tensor::rep_basis(spin(d), mqm::group::RepKind::vector);
  CHECK(vec.generators.size() == sigma.size());
  std::size_t a = 0;
  bool order = true, antisym = true, covariant = true;
  for (int i = 0; i < d; ++i) {
    for (int j = i + 1; j < d; ++j, ++a) {
      const SM s = sparse(sigma[a]);
      order = order && same(s, times(QI(Rational(1, 2)), mul(g[static_cast<std::size_t>(i)], g[static_cast<std::size_t>(j)])));
      bool real = true;
      for (const auto& v : sigma[a].a) real = real && v.is_real();
      antisym = antisym && real && same(tr(s), times(QI(-1), s));
      // M^{IJ} = E_IJ - E_JI.
      SM mij(d, d);
      mij.r[static_cast<std::size_t>(i)].emplace_back(j, QI(1));
      mij.r[static_cast<std::size_t>(j)].emplace_back(i, QI(-1));
      order = order && same(sparse(vec.generators[a]), mij);
      // Sigma^{IJ} gamma[K] - gamma[K] Sigma^{IJ} = sum_L (M^{IJ})_{LK} gamma[L].
      const SM mv = sparse(vec.generators[a]);
      for (int k = 0; k < d; ++k) {
        SM rhs(n, n);
        for (int l = 0; l < d; ++l) {
          const QI c = at(mv, l, k);
          if (!c.is_zero()) rhs = plus(rhs, times(c, g[static_cast<std::size_t>(l)]));
        }
        covariant = covariant && same(comm(s, g[static_cast<std::size_t>(k)]), rhs);
      }
    }
  }
  CHECK(order);
  CHECK(antisym);
  CHECK(covariant);
}

}  // namespace

int main() {
  CHECK_THROWS(mqm::tensor::real_clifford_module(0), std::invalid_argument);
  CHECK_THROWS(mqm::tensor::real_clifford_module(17), std::invalid_argument);
  for (int d = 1; d <= 16; ++d) {
    module(d);
    antisymmetrized(d);
    generators(d);
    if (d <= 6) antisymmetrized_by_definition(d);
  }
  return tensor_test::finish("tensor_clifford");
}
