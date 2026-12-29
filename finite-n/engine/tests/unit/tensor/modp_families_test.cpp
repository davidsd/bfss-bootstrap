// The orthogonal families and their primitives modulo p (tensor/modp_families.h, tensor/modp_primitives.h), against
// independent counts:
//   - the Spin(d) commutant: element 0 the identity, each element commuting or anticommuting with every gamma, its size
//     the invariant count of S x S from the characters (group/characters.h), and with the gamma products it spans
//     End(S) (n^2 independent matrices), for d = 1..9;
//   - Commutant[r](a, b) equal to the exact tensor::commutant_tensor, commuting with every gamma;
//   - epsilon (dense and chain forms) contracted with d vectors equal to their determinant, for d = 1..7;
//   - completeness: on small slot lists (vectors, spinors, spinor halves, commutant indices, epsilon contractions) of
//     Spin(d) for d = 2..9 and of SO(d), random members contracted with independent random vectors per slot reach
//     exactly the number of invariants of the tensor product that the characters count.
// No model is hardcoded: every case loops over d and slot kinds.
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "group/characters.h"
#include "group/group.h"
#include "tensor/clifford.h"
#include "tensor/modp_families.h"
#include "tensor/modp_primitives.h"
#include "tensor/primitives.h"

using namespace mqm;
using namespace mqm::modp;
using group::RepKind;

static int failures = 0, checks = 0;
#define CHECK(c)                                                                \
  do {                                                                          \
    ++checks;                                                                   \
    if (!(c)) {                                                                 \
      std::fprintf(stderr, "%s:%d: FAILED: %s\n", __FILE__, __LINE__, #c);      \
      ++failures;                                                               \
    }                                                                           \
  } while (0)

namespace {

group::GroupFactor spin(int d) { return group::GroupFactor{"spin", group::GroupType::spin, d, group::Role::global}; }
group::GroupFactor so(int d) { return group::GroupFactor{"rot", group::GroupType::so, d, group::Role::global}; }

// n x n matrix (row-major) of a two-label node
std::vector<std::uint64_t> matrix_of(const Tensor& t) { return t.data; }

std::vector<std::uint64_t> matmul(const Fp& f, const std::vector<std::uint64_t>& a, const std::vector<std::uint64_t>& b,
                                  int n) {
  std::vector<std::uint64_t> c(static_cast<std::size_t>(n) * n, 0);
  for (int i = 0; i < n; ++i)
    for (int k = 0; k < n; ++k) {
      const std::uint64_t x = a[static_cast<std::size_t>(i) * n + k];
      if (!x) continue;
      for (int j = 0; j < n; ++j)
        c[static_cast<std::size_t>(i) * n + j] = f.add(c[static_cast<std::size_t>(i) * n + j], f.mul(x, b[static_cast<std::size_t>(k) * n + j]));
    }
  return c;
}

std::vector<std::uint64_t> gamma_matrix(const Fp& f, int d, int I) {
  const Tensor g = gamma(f, d, 0, 1, 2);
  const std::size_t nn = g.data.size() / static_cast<std::size_t>(d);
  return std::vector<std::uint64_t>(g.data.begin() + static_cast<std::ptrdiff_t>(I * nn),
                                    g.data.begin() + static_cast<std::ptrdiff_t>((I + 1) * nn));
}

// The number of invariants of the tensor product of the slots' representations (one letter per slot).
std::int64_t invariant_count(const group::GroupFactor& g, const std::vector<RepKind>& kinds) {
  std::vector<group::LetterRep> letters;
  for (RepKind k : kinds) {
    group::LetterRep l;
    l.parts.push_back(group::LetterRep::Part{0, k, exact::Rational(0)});
    letters.push_back(l);
  }
  group::SectorSpaces sp({g}, letters);
  return sp.invariants(std::vector<int>(kinds.size(), 1));
}

void spin_commutant_checks(const Fp& f) {
  for (int d = 1; d <= 9; ++d) {
    const tensor::CliffordModule& m = tensor::real_clifford_module(d);
    const int n = m.n, k = spin_commutant_size(d);
    CHECK(k == invariant_count(spin(d), {RepKind::spinor, RepKind::spinor}));
    std::vector<std::vector<std::uint64_t>> el;
    for (int e = 0; e < k; ++e) el.push_back(matrix_of(spin_commutant(f, d, e, 0, 1)));
    std::vector<std::uint64_t> one(static_cast<std::size_t>(n) * n, 0);
    for (int a = 0; a < n; ++a) one[static_cast<std::size_t>(a) * n + a] = 1;
    CHECK(el[0] == one);
    for (const auto& M : el) {
      int sign = 0;  // +1 commutes with every gamma, -1 anticommutes with every gamma
      for (int I = 0; I < d; ++I) {
        const auto G = gamma_matrix(f, d, I);
        const auto mg = matmul(f, M, G, n), gm = matmul(f, G, M, n);
        std::vector<std::uint64_t> neg(gm.size());
        for (std::size_t x = 0; x < gm.size(); ++x) neg[x] = f.neg(gm[x]);
        const int s = mg == gm ? 1 : (mg == neg ? -1 : 0);
        CHECK(s != 0);
        if (I == 0) sign = s;
        CHECK(s == sign);
      }
    }
    // span of the products Gamma[I_1] ... Gamma[I_j] M (I_1 < ... < I_j) over every subset and element: all of End(S)
    Echelon ech{&f, static_cast<std::size_t>(n) * n, {}, {}};
    for (std::uint32_t s = 0; s < (std::uint32_t{1} << d) && static_cast<int>(ech.rows.size()) < n * n; ++s) {
      std::vector<std::uint64_t> p = one;
      for (int I = 0; I < d; ++I)
        if (s >> I & 1u) p = matmul(f, p, gamma_matrix(f, d, I), n);
      for (const auto& M : el) ech.offer(matmul(f, p, M, n));
    }
    CHECK(static_cast<int>(ech.rows.size()) == n * n);
    std::printf("Spin(%d): spinor module %d, commutant of Spin(d) %d (the invariants of S x S), gamma products times it "
                "span %zu of %d\n", d, n, k, ech.rows.size(), n * n);
  }
}

void clifford_commutant_checks(const Fp& f) {
  for (int d = 1; d <= 9; ++d) {
    const tensor::CliffordModule& m = tensor::real_clifford_module(d);
    const int k = static_cast<int>(m.commutant.size()), n = m.n;
    if (k == 0) {
      bool threw = false;
      try {
        commutant(f, d, 0, 1, 2);
      } catch (const std::invalid_argument&) {
        threw = true;
      }
      CHECK(threw);
      continue;
    }
    const Tensor t = commutant(f, d, 0, 1, 2);
    CHECK((t.dims == std::vector<int>{k, n, n}));
    const tensor::SparseTensor s = tensor::commutant_tensor(m);
    std::vector<std::uint64_t> want(t.data.size(), 0);
    for (const auto& [idx, v] : s.entries)
      want[(static_cast<std::size_t>(idx[0]) * n + idx[1]) * n + idx[2]] = f.from_qi(v);
    CHECK(t.data == want);
    for (int r = 0; r < k; ++r) {
      const std::vector<std::uint64_t> R(t.data.begin() + static_cast<std::ptrdiff_t>(r) * n * n,
                                         t.data.begin() + static_cast<std::ptrdiff_t>(r + 1) * n * n);
      for (int I = 0; I < d; ++I) {
        const auto G = gamma_matrix(f, d, I);
        CHECK(matmul(f, R, G, n) == matmul(f, G, R, n));
      }
    }
  }
}

// det of the d x d matrix whose columns are the vectors
std::uint64_t determinant(const Fp& f, std::vector<std::vector<std::uint64_t>> a) {
  const std::size_t d = a.size();
  std::uint64_t det = 1;
  for (std::size_t c = 0; c < d; ++c) {
    std::size_t p = c;
    while (p < d && a[p][c] == 0) ++p;
    if (p == d) return 0;
    if (p != c) std::swap(a[p], a[c]), det = f.neg(det);
    det = f.mul(det, a[c][c]);
    const std::uint64_t iv = f.inv(a[c][c]);
    for (std::size_t r = c + 1; r < d; ++r) {
      const std::uint64_t m = f.mul(a[r][c], iv);
      for (std::size_t j = c; j < d; ++j) a[r][j] = f.sub(a[r][j], f.mul(m, a[c][j]));
    }
  }
  return det;
}

void epsilon_checks(const Fp& f) {
  Rng rng(17);
  for (int d = 1; d <= 7; ++d) {
    std::vector<int> legs;
    for (int k = 0; k < d; ++k) legs.push_back(100 + k);
    int next = 1000;
    const std::vector<Tensor> eps = epsilon(f, d, legs, next);
    for (int trial = 0; trial < 3; ++trial) {
      std::vector<Tensor> net = eps;
      std::vector<std::vector<std::uint64_t>> a(static_cast<std::size_t>(d), std::vector<std::uint64_t>(static_cast<std::size_t>(d)));
      for (int k = 0; k < d; ++k) {
        Tensor v{{legs[static_cast<std::size_t>(k)]}, {d}, {}};
        for (int i = 0; i < d; ++i) v.data.push_back(rng.below(f.p)), a[static_cast<std::size_t>(i)][static_cast<std::size_t>(k)] = v.data.back();
        net.push_back(std::move(v));
      }
      CHECK(contract_all(f, net) == determinant(f, a));
    }
    std::printf("epsilon over %d indices: %zu node(s), determinant checked\n", d, eps.size());
  }
}

// rank of random members on `kinds`, each slot contracted with an independent random vector, at `points` points
int family_rank(const Fp& f, const group::GroupFactor& g, const std::vector<RepKind>& kinds, std::int64_t target,
                int& members, int& draws) {
  std::vector<Slot> slots;
  for (std::size_t k = 0; k < kinds.size(); ++k) slots.push_back(Slot{static_cast<int>(k), kinds[k], exact::Rational(0)});
  const int npoints = static_cast<int>(target) + 6;
  Rng prng(4242);
  std::vector<std::vector<Tensor>> points(static_cast<std::size_t>(npoints));
  for (auto& pt : points)
    for (std::size_t k = 0; k < kinds.size(); ++k) {
      const int dim = group::dimension(g, kinds[k]);
      Tensor v{{static_cast<int>(k)}, {dim}, {}};
      for (int i = 0; i < dim; ++i) v.data.push_back(prng.below(f.p));
      pt.push_back(std::move(v));
    }
  Echelon ech{&f, static_cast<std::size_t>(npoints), {}, {}};
  Rng rng(99);
  members = 0;
  draws = 0;
  const int max_draws = 400 + 60 * static_cast<int>(target);
  int reached = 0;
  while (draws < max_draws && static_cast<std::int64_t>(ech.rows.size()) < target + 1) {
    ++draws;
    std::vector<Tensor> nodes;
    int next_label = static_cast<int>(kinds.size());
    Rng crng(rng.next());
    if (!random_member(f, g, slots, crng, next_label, nodes)) continue;
    ++members;
    std::vector<std::uint64_t> row;
    for (const auto& pt : points) {
      std::vector<Tensor> net = nodes;
      net.insert(net.end(), pt.begin(), pt.end());
      row.push_back(contract_all(f, net));
    }
    ech.offer(std::move(row));
    // at the count, 64 more draws: none may pass it (a member that is not invariant would)
    if (static_cast<std::int64_t>(ech.rows.size()) < target) reached = draws;
    else if (draws - reached >= 64) break;
  }
  return static_cast<int>(ech.rows.size());
}

std::string text(const std::vector<RepKind>& kinds) {
  std::string s;
  for (RepKind k : kinds) {
    if (!s.empty()) s += ' ';
    switch (k) {
      case RepKind::vector: s += 'V'; break;
      case RepKind::spinor: s += 'S'; break;
      case RepKind::spinor_plus: s += "S+"; break;
      case RepKind::spinor_minus: s += "S-"; break;
      case RepKind::commutant: s += 'C'; break;
      default: s += '?';
    }
  }
  return s;
}

void completeness(const Fp& f, const group::GroupFactor& g, const std::vector<RepKind>& kinds) {
  const std::int64_t want = invariant_count(g, kinds);
  int members = 0, draws = 0;
  const int got = family_rank(f, g, kinds, want, members, draws);
  CHECK(got == want);
  std::printf("%s on %s: %d invariants of %lld (%d members of %d draws)\n", group::display_name(g).c_str(),
              text(kinds).c_str(), got, static_cast<long long>(want), members, draws);
}

}  // namespace

int main() {
  const Fp f = make_field();
  spin_commutant_checks(f);
  clifford_commutant_checks(f);
  epsilon_checks(f);
  const RepKind V = RepKind::vector, S = RepKind::spinor, C = RepKind::commutant;
  for (int d = 2; d <= 9; ++d) {
    const group::GroupFactor g = spin(d);
    completeness(f, g, {S, S});
    completeness(f, g, {V, S, S});
    if (d <= 8) completeness(f, g, {V, V, S, S});
    if (d <= 6) completeness(f, g, {V, V, V, S, S});
    completeness(f, g, {S, S, S, S});
    if (d <= 5) completeness(f, g, {V, S, S, S, S});
    if (d <= 5) {
      std::vector<RepKind> vd(static_cast<std::size_t>(d), V);
      completeness(f, g, vd);  // epsilon over the vector slots
      vd.push_back(S), vd.push_back(S);
      if (d <= 4) completeness(f, g, vd);  // epsilon with a spinor pair
    }
    if (group::dimension(g, C) > 0) {
      completeness(f, g, {C, S, S});
      completeness(f, g, {C, V, S, S});
    }
    if (d % 4 == 0) {
      const RepKind P = RepKind::spinor_plus, M = RepKind::spinor_minus;
      completeness(f, g, {P, P});
      completeness(f, g, {P, M});
      completeness(f, g, {V, P, M});
      completeness(f, g, {V, V, P, P});
      completeness(f, g, {P, P, M, M});
    }
  }
  for (int d = 2; d <= 5; ++d) {
    completeness(f, so(d), std::vector<RepKind>(static_cast<std::size_t>(d), V));
    completeness(f, so(d), std::vector<RepKind>(static_cast<std::size_t>(d) + 2, V));
  }
  if (failures) std::fprintf(stderr, "tensor_modp_families: %d of %d checks failed\n", failures, checks);
  else std::printf("tensor_modp_families: %d checks passed\n", checks);
  return failures ? EXIT_FAILURE : EXIT_SUCCESS;
}
