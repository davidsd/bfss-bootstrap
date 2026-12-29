// The convention checks of weyl.h, the harmonic oscillator in this convention, and Weyl constants of ordered products.
#include <cstdint>
#include <vector>

#include "check.h"
#include "fixtures.h"

using namespace algebra_test;

namespace {

Symbol monomial_symbol(std::vector<std::pair<std::uint32_t, std::uint32_t>> bosons, std::vector<std::uint32_t> fermions,
                       const QI& c) {
  std::vector<std::pair<Monomial, ParamPoly>> t;
  Monomial m;
  m.bosons = std::move(bosons);
  m.fermions = std::move(fermions);
  t.emplace_back(std::move(m), ParamPoly(c));
  return Symbol::from_terms(std::move(t));
}

// x * p - p * x = omega(x, p) for bosons; theta_a * theta_b + theta_b * theta_a = omega(a, b) for fermions; on every
// pair of components of the table, complex letters and their conjugates included.
void convention_checks() {
  Rich r;
  for (int threads : {1, 3}) {
    WeylAlgebra alg(r.table, threads);
    for (std::uint32_t a = 0; a < r.table.size(); ++a) {
      for (std::uint32_t b = 0; b < r.table.size(); ++b) {
        const Symbol ca = alg.component(a), cb = alg.component(b);
        const Symbol omega = constant(r.table.bracket(a, b));
        if (r.table.fermion(a) && r.table.fermion(b)) {
          CHECK(alg.product(ca, cb) + alg.product(cb, ca) == omega);
        } else if (!r.table.fermion(a) && !r.table.fermion(b)) {
          CHECK(alg.product(ca, cb) - alg.product(cb, ca) == omega);
        } else {
          CHECK(alg.product(ca, cb) - alg.product(cb, ca) == Symbol());
        }
        CHECK(alg.graded_commutator(ca, cb) == omega);
      }
    }
  }
  WeylAlgebra alg(r.table);
  // Named instances of the two checks, with complex letters and their conjugates.
  const Symbol z = alg.component(r.Z[0]), zb = alg.component(r.Zb[0]);
  CHECK(alg.product(z, zb) - alg.product(zb, z) == constant(QI(1)));
  CHECK(alg.product(zb, z) - alg.product(z, zb) == constant(QI(-1)));
  const Symbol c = alg.component(r.chi[1]), cb = alg.component(r.chib[1]);
  CHECK(alg.product(c, cb) + alg.product(cb, c) == constant(QI(1)));
  CHECK(alg.product(c, c).is_zero());   // no bracket of chi_1 with itself: chi_1 chi_1 = 0
  const Symbol c0 = alg.component(r.chi[0]), c1 = alg.component(r.chi[1]);
  CHECK(alg.product(c0, c1) + alg.product(c1, c0) == constant(q(0, 1, 1, 2)));
  const Symbol p0 = alg.component(r.psi[0]);
  CHECK(alg.product(p0, p0) == constant(q(1, 2)));   // psi_0^2 = 1/2
  // The fixture's brackets agree with the dagger signs: conj(omega(a, b)) = s_a s_b omega(conj b, conj a).
  for (std::uint32_t a = 0; a < r.table.size(); ++a) {
    for (std::uint32_t b = 0; b < r.table.size(); ++b) {
      QI rhs = r.table.bracket(r.table.conjugate(b), r.table.conjugate(a));
      if (r.table.dagger_sign(a) * r.table.dagger_sign(b) < 0) rhs = -rhs;
      CHECK(r.table.bracket(a, b).conj() == rhs);
    }
  }
}

// One degree of freedom: X (dagger +1), Pi (dagger -1), [X, Pi] = 1, so Pi = -i p and H = 1/2 p^2 + 1/2 x^2.
void harmonic_oscillator() {
  ComponentTable t({letter("X", false, false, 1, 0, {}), letter("Pi", false, false, -1, 1, {})});
  const std::uint32_t X = 0, P = 1;
  t.set_bracket(X, P, QI(1));
  WeylAlgebra alg(t);
  const Symbol x = alg.component(X), p = alg.component(P);
  CHECK(alg.product(x, p) - alg.product(p, x) == constant(QI(1)));

  const Symbol H = ParamPoly(QI(Rational(-1, 2))) * alg.ordered_product({P, P}) +
                   ParamPoly(QI(Rational(1, 2))) * alg.ordered_product({X, X});
  CHECK(H == monomial_symbol({{P, 2}}, {}, q(-1, 2)) + monomial_symbol({{X, 2}}, {}, q(1, 2)));
  CHECK(alg.graded_commutator(H, x) == p);
  CHECK(alg.graded_commutator(H, p) == x);
  CHECK(alg.product(H, x) - alg.product(x, H) == p);
  CHECK(alg.product(H, p) - alg.product(p, H) == x);
  CHECK(alg.dagger(H) == H);
  CHECK(alg.dagger(p) == -p);
  CHECK(alg.dagger(x) == x);

  // Weyl constants of ordered products.
  const Symbol xp = monomial_symbol({{X, 1}, {P, 1}}, {}, QI(1));
  const Symbol x2p2 = monomial_symbol({{X, 2}, {P, 2}}, {}, QI(1));
  CHECK(alg.ordered_product({X, P}) == xp + constant(q(1, 2)));
  CHECK(alg.ordered_product({P, X}) == xp + constant(q(-1, 2)));
  CHECK(alg.ordered_product({X, P, X}) == monomial_symbol({{X, 2}, {P, 1}}, {}, QI(1)));
  CHECK(alg.ordered_product({X, X, P, P}) == x2p2 + ParamPoly(2) * xp + constant(q(1, 2)));
  CHECK(alg.ordered_product({P, P, X, X}) == x2p2 + ParamPoly(-2) * xp + constant(q(1, 2)));
  CHECK(alg.ordered_product({P, X, X, P}) == x2p2 + constant(q(-1, 2)));
  CHECK(alg.ordered_product({X, P, P, X}) == x2p2 + constant(q(-1, 2)));
  // The same through the product.
  CHECK(alg.product(alg.ordered_product({X, X}), alg.ordered_product({P, P})) == alg.ordered_product({X, X, P, P}));
  CHECK(alg.product(alg.ordered_product({P, X}), alg.ordered_product({X, P})) == alg.ordered_product({P, X, X, P}));
  // H = a^dagger a + 1/2 with a = (x + i p)/sqrt 2 = (X - Pi)/sqrt 2: 2 a^dagger a = (X + Pi)(X - Pi).
  const Symbol plus = x + p, minus = x - p;
  CHECK(ParamPoly(QI(Rational(1, 2))) * alg.product(plus, minus) + constant(q(1, 2)) == H);
  // [H, a} = -a: [H, X - Pi] = Pi - X.
  CHECK(alg.graded_commutator(H, minus) == -minus);
}

// Complex letters: a and its conjugate adag, [a, adag] = 1, both dagger +1.
void complex_oscillator() {
  ComponentTable t({letter("a", false, true, 1, 1, {}), letter("adag", false, true, 1, 0, {})});
  t.set_bracket(0, 1, QI(1));
  WeylAlgebra alg(t);
  const Symbol a = alg.component(0), ad = alg.component(1);
  CHECK(alg.product(a, ad) - alg.product(ad, a) == constant(QI(1)));
  CHECK(alg.dagger(a) == ad);
  CHECK(alg.dagger(ad) == a);
  const Symbol aad = monomial_symbol({{0, 1}, {1, 1}}, {}, QI(1));
  CHECK(alg.ordered_product({1, 0}) == aad + constant(q(-1, 2)));   // N = a^dagger a = |a|^2 - 1/2
  CHECK(alg.ordered_product({0, 1}) == aad + constant(q(1, 2)));
  const Symbol N = alg.ordered_product({1, 0});
  CHECK(alg.dagger(N) == N);
  CHECK(alg.graded_commutator(N, a) == -a);
  CHECK(alg.graded_commutator(N, ad) == ad);
  // N^2 = a^dagger a a^dagger a = a^dagger (a^dagger a + 1) a = a^dagger a^dagger a a + N.
  CHECK(alg.product(N, N) == alg.ordered_product({1, 1, 0, 0}) + N);
}

// Fermions: a complex pair c, cdag with {c, cdag} = 1, and real Majoranas.
void fermions() {
  ComponentTable t({letter("c", true, true, 1, 1, {}), letter("cdag", true, true, 1, 0, {}),
                    letter("g", true, false, 1, 2, {2})});
  t.set_bracket(0, 1, QI(1));
  t.set_bracket(2, 2, QI(1));
  t.set_bracket(3, 3, QI(1));
  WeylAlgebra alg(t);
  const Symbol c = alg.component(0), cd = alg.component(1);
  CHECK(alg.product(c, cd) + alg.product(cd, c) == constant(QI(1)));
  CHECK(alg.product(c, c).is_zero());
  // cdag c = (cdag c - c cdag)/2 + 1/2: the symbol theta_cdag theta_c plus the ordering constant 1/2.
  const Symbol n = alg.ordered_product({1, 0});
  CHECK(n == monomial_symbol({}, {1, 0}, QI(1)) + constant(q(1, 2)));
  CHECK(alg.ordered_product({0, 1}) == monomial_symbol({}, {0, 1}, QI(1)) + constant(q(1, 2)));
  CHECK(alg.product(n, n) == n);   // a projector
  CHECK(alg.dagger(n) == n);
  CHECK(alg.graded_commutator(n, c) == -c);
  CHECK(alg.graded_commutator(n, cd) == cd);
  // Majoranas g_1 g_2 g_1 g_2 = -1/4, and (g_1 g_2)^dagger = g_2 g_1 = -g_1 g_2.
  const Symbol g12 = alg.ordered_product({2, 3});
  CHECK(g12 == monomial_symbol({}, {2, 3}, QI(1)));
  CHECK(alg.product(g12, g12) == constant(q(-1, 4)));
  CHECK(alg.ordered_product({2, 3, 2, 3}) == constant(q(-1, 4)));
  CHECK(alg.product(alg.product(g12, alg.component(2)), alg.component(3)) == constant(q(-1, 4)));
  CHECK(alg.dagger(g12) == -g12);
  CHECK(alg.ordered_product({2, 2}) == constant(q(1, 2)));
}

}  // namespace

int main() {
  convention_checks();
  harmonic_oscillator();
  complex_oscillator();
  fermions();
  return finish("algebra_conventions");
}
