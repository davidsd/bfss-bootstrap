// Symbol: canonical form, arithmetic and parity; WeylAlgebra::component; rejected inputs (src/algebra/weyl.h).
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

#include "check.h"
#include "fixtures.h"

using namespace algebra_test;

namespace {

Monomial mono(std::vector<std::pair<std::uint32_t, std::uint32_t>> bosons, std::vector<std::uint32_t> fermions) {
  Monomial m;
  m.bosons = std::move(bosons);
  m.fermions = std::move(fermions);
  return m;
}

Symbol one_term(Monomial m, const QI& c) {
  std::vector<std::pair<Monomial, ParamPoly>> t;
  t.emplace_back(std::move(m), ParamPoly(c));
  return Symbol::from_terms(std::move(t));
}

void canonical_form() {
  // Fermions are reordered with the sign of the permutation.
  const Symbol a = one_term(mono({}, {5, 3}), QI(2));
  CHECK(a.terms().size() == 1);
  CHECK(a.terms()[0].first.fermions == (std::vector<std::uint32_t>{3, 5}));
  CHECK(a.terms()[0].second == ParamPoly(-2));
  const Symbol b = one_term(mono({}, {7, 3, 5}), QI(1));   // 7 3 5 -> 3 5 7: two transpositions
  CHECK(b.terms()[0].second == ParamPoly(1));
  CHECK(b.terms()[0].first.fermions == (std::vector<std::uint32_t>{3, 5, 7}));
  // A repeated fermion vanishes.
  CHECK(one_term(mono({}, {3, 4, 3}), QI(1)).is_zero());
  // Bosons are sorted, equal components merged and zero exponents dropped.
  const Symbol c = one_term(mono({{4, 1}, {1, 2}, {4, 2}, {2, 0}}, {}), QI(1));
  CHECK(c.terms()[0].first.bosons == (std::vector<std::pair<std::uint32_t, std::uint32_t>>{{1, 2}, {4, 3}}));
  CHECK(c.terms()[0].first.degree() == 5);
  // Equal monomials are summed, zero coefficients dropped, terms sorted.
  std::vector<std::pair<Monomial, ParamPoly>> t;
  t.emplace_back(mono({{2, 1}}, {}), ParamPoly(3));
  t.emplace_back(mono({{1, 1}}, {}), ParamPoly(1));
  t.emplace_back(mono({{2, 1}}, {}), ParamPoly(-3));
  t.emplace_back(mono({}, {6, 5}), ParamPoly(1));
  t.emplace_back(mono({}, {5, 6}), ParamPoly(1));   // cancels the previous one
  t.emplace_back(mono({{0, 1}}, {}), ParamPoly(0));
  t.emplace_back(mono({}, {}), ParamPoly(QI(Rational(1, 2))));
  const Symbol d = Symbol::from_terms(std::move(t));
  CHECK(d.terms().size() == 2);
  CHECK(d.terms()[0].first == Monomial{});
  CHECK(d.terms()[0].second == ParamPoly(QI(Rational(1, 2))));
  CHECK(d.terms()[1].first == mono({{1, 1}}, {}));
  for (std::size_t k = 1; k < d.terms().size(); ++k) CHECK(d.terms()[k - 1].first < d.terms()[k].first);
  // Monomial helpers.
  CHECK(mono({{1, 2}, {3, 1}}, {4, 5, 6}).degree() == 6);
  CHECK(mono({}, {4, 5, 6}).odd());
  CHECK(!mono({{1, 3}}, {4, 5}).odd());
}

void arithmetic() {
  const Symbol zero;
  CHECK(zero.is_zero());
  CHECK(zero.parity() == 1);
  CHECK(Symbol::constant(ParamPoly(0)).is_zero());
  const Symbol two = Symbol::constant(ParamPoly(2));
  CHECK(two.terms().size() == 1 && two.terms()[0].first == Monomial{});
  CHECK(two.parity() == 1);

  const Symbol x = one_term(mono({{0, 1}}, {}), QI(1));
  const Symbol f = one_term(mono({}, {4}), QI(1));
  const Symbol ff = one_term(mono({}, {4, 5}), QI(1));
  CHECK(x.parity() == 1);
  CHECK(f.parity() == -1);
  CHECK(ff.parity() == 1);
  CHECK((x + f).parity() == 0);
  CHECK((ff + x + two).parity() == 1);

  Symbol s = x + f;
  s -= f;
  CHECK(s == x);
  s += s;
  CHECK(s == ParamPoly(2) * x);
  s -= s;
  CHECK(s.is_zero());
  CHECK(-(x - f) == f - x);
  CHECK((x - x).is_zero());
  Symbol m = x + f;
  m *= ParamPoly(0);
  CHECK(m.is_zero());
  const ParamPoly c = ParamPoly::parameter(0) * ParamPoly(QI(Rational(0), Rational(1)));   // i c
  Symbol n = x + two;
  n *= c;
  CHECK(n.terms().size() == 2);
  CHECK(n.terms()[1].second == c);
  CHECK(n.terms()[0].second == ParamPoly(2) * c);
  CHECK(!(x == f));
  CHECK(x + f == f + x);
}

void components() {
  Rich r;
  WeylAlgebra alg(r.table);
  const Symbol x = alg.component(r.X[1]);
  CHECK(x.terms().size() == 1);
  CHECK(x.terms()[0].first.bosons == (std::vector<std::pair<std::uint32_t, std::uint32_t>>{{r.X[1], 1}}));
  CHECK(x.terms()[0].first.fermions.empty());
  CHECK(x.terms()[0].second == ParamPoly(1));
  const Symbol p = alg.component(r.chib[0]);
  CHECK(p.terms()[0].first.bosons.empty());
  CHECK(p.terms()[0].first.fermions == (std::vector<std::uint32_t>{r.chib[0]}));
  CHECK(p.parity() == -1);
  for (std::uint32_t c = 0; c < r.table.size(); ++c) CHECK(alg.component(c) == alg.ordered_product({c}));
  CHECK(alg.ordered_product({}) == Symbol::constant(ParamPoly(1)));
  CHECK_THROWS(alg.component(r.table.size()), std::out_of_range);
  CHECK_THROWS(alg.ordered_product({0, r.table.size()}), std::out_of_range);
}

void rejected_inputs() {
  Rich r;
  WeylAlgebra alg(r.table);
  const Symbol x = alg.component(r.X[0]);
  const Symbol f = alg.component(r.psi[0]);
  // A fermion component written as a boson symbol, and the reverse.
  const Symbol wrong_boson = one_term(mono({{r.psi[1], 1}}, {}), QI(1));
  const Symbol wrong_fermion = one_term(mono({}, {r.X[1]}), QI(1));
  const Symbol outside = one_term(mono({{r.table.size(), 1}}, {}), QI(1));
  CHECK_THROWS(alg.product(x, wrong_boson), std::invalid_argument);
  CHECK_THROWS(alg.product(wrong_fermion, x), std::invalid_argument);
  CHECK_THROWS(alg.product(x, outside), std::out_of_range);
  CHECK_THROWS(alg.graded_commutator(x, wrong_boson), std::invalid_argument);
  CHECK_THROWS(alg.dagger(wrong_fermion), std::invalid_argument);
  CHECK_THROWS(alg.dagger(outside), std::out_of_range);
  // The graded commutator needs a definite parity on both sides; zero counts as even.
  CHECK_THROWS(alg.graded_commutator(x + f, x), std::invalid_argument);
  CHECK_THROWS(alg.graded_commutator(x, x + f), std::invalid_argument);
  CHECK(alg.graded_commutator(Symbol(), f).is_zero());
  CHECK(alg.graded_commutator(f, Symbol()).is_zero());
  CHECK(alg.product(Symbol(), f).is_zero());
  CHECK(alg.product(f, Symbol()).is_zero());
  CHECK(alg.dagger(Symbol()).is_zero());
  // Threads below one are treated as one.
  WeylAlgebra none(r.table, 0);
  CHECK(none.product(x, x) == alg.product(x, x));
}

}  // namespace

int main() {
  canonical_form();
  arithmetic();
  components();
  rejected_inputs();
  return finish("algebra_symbol");
}
