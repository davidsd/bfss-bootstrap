// Exact identities of the Moyal product on random symbols (bosons, fermions, complex letters, parameters):
// associativity, the dagger as an anti-involution, the graded Jacobi identity, the graded commutator against the
// product, ordered products against repeated products, and results independent of the thread count.
#include <cstdint>
#include <cstdio>
#include <vector>

#include "check.h"
#include "fixtures.h"

using namespace algebra_test;

namespace {

// (-1)^{|f||g|} for symbols of definite parity (parity() is +1 even, -1 odd).
ParamPoly grading_sign(const Symbol& f, const Symbol& g) { return ParamPoly(f.parity() < 0 && g.parity() < 0 ? -1 : 1); }

void report(bool ok, const char* what, const Symbol& a, const Symbol& b) {
  if (!ok) std::printf("  %s:\n    %s\n    %s\n", what, show(a).c_str(), show(b).c_str());
}

void associativity(Random& rnd, const Rich& r) {
  WeylAlgebra alg(r.table);
  for (int trial = 0; trial < 40; ++trial) {
    const int params = trial % 3;
    const Symbol f = rnd.symbol(r.bosons, r.fermions, rnd.uniform(1, 5), 3, 3, 0, params);
    const Symbol g = rnd.symbol(r.bosons, r.fermions, rnd.uniform(1, 5), 3, 3, 0, params);
    const Symbol h = rnd.symbol(r.bosons, r.fermions, rnd.uniform(1, 5), 3, 3, 0, params);
    const Symbol left = alg.product(alg.product(f, g), h);
    const Symbol right = alg.product(f, alg.product(g, h));
    CHECK(left == right);
    report(left == right, "associativity", left, right);
    // Distributivity and constants.
    CHECK(alg.product(f, g + h) == alg.product(f, g) + alg.product(f, h));
    const ParamPoly c = rnd.param_coefficient(params);
    CHECK(alg.product(Symbol::constant(c), f) == c * f);
    CHECK(alg.product(f, Symbol::constant(c)) == c * f);
  }
  // Higher powers of single letters, where the series runs deep: (X_0 Pi_0 Z_0 Zb_0)^2 cubed both ways.
  const Symbol u = alg.ordered_product({r.X[0], r.Pi[0], r.Z[0], r.Zb[0], r.X[1], r.psi[0], r.psi[1]});
  const Symbol u2 = alg.product(u, u);
  CHECK(alg.product(u2, u) == alg.product(u, u2));
}

void dagger(Random& rnd, const Rich& r) {
  WeylAlgebra alg(r.table);
  for (int trial = 0; trial < 40; ++trial) {
    const int params = trial % 3;
    const Symbol f = rnd.symbol(r.bosons, r.fermions, rnd.uniform(1, 6), 3, 4, 0, params);
    const Symbol g = rnd.symbol(r.bosons, r.fermions, rnd.uniform(1, 6), 3, 4, 0, params);
    CHECK(alg.dagger(alg.dagger(f)) == f);
    const Symbol left = alg.dagger(alg.product(f, g));
    const Symbol right = alg.product(alg.dagger(g), alg.dagger(f));
    CHECK(left == right);
    report(left == right, "dagger(f * g) = dagger(g) * dagger(f)", left, right);
    CHECK(alg.dagger(f + g) == alg.dagger(f) + alg.dagger(g));
  }
  // Single components: c^dagger = s_c conj(c); coefficients are conjugated, parameters are real.
  for (std::uint32_t c = 0; c < r.table.size(); ++c) {
    const Symbol expect = ParamPoly(r.table.dagger_sign(c)) * alg.component(r.table.conjugate(c));
    CHECK(alg.dagger(alg.component(c)) == expect);
  }
  const ParamPoly ic = ParamPoly::parameter(0) * ParamPoly(QI::i());
  CHECK(alg.dagger(ic * alg.component(r.X[0])) == (-ic) * alg.component(r.X[0]));
  // Fermions in reverse order: (psi_0 chi_1 psi_2)^dagger = psi_2 chib_1 psi_0, as symbols (theta products).
  const Symbol w = alg.ordered_product({r.psi[0], r.chi[1], r.psi[2]});
  const Symbol w_dagger = alg.ordered_product({r.psi[2], r.chib[1], r.psi[0]});
  CHECK(alg.dagger(w) == w_dagger);
  CHECK(alg.dagger(alg.ordered_product({r.Pi[0], r.Z[1], r.chi[0], r.chi[1]})) ==
        ParamPoly(-1) * alg.ordered_product({r.chib[1], r.chib[0], r.Zb[1], r.Pi[0]}));
}

void graded_identities(Random& rnd, const Rich& r) {
  WeylAlgebra alg(r.table);
  for (int trial = 0; trial < 40; ++trial) {
    const int params = trial % 3;
    const int pf = rnd.uniform(0, 1) == 0 ? 1 : -1;
    const int pg = rnd.uniform(0, 1) == 0 ? 1 : -1;
    const int ph = rnd.uniform(0, 1) == 0 ? 1 : -1;
    const Symbol f = rnd.symbol(r.bosons, r.fermions, rnd.uniform(1, 4), 2, 3, pf, params);
    const Symbol g = rnd.symbol(r.bosons, r.fermions, rnd.uniform(1, 4), 2, 3, pg, params);
    const Symbol h = rnd.symbol(r.bosons, r.fermions, rnd.uniform(1, 4), 2, 3, ph, params);
    if (f.parity() == 0 || g.parity() == 0 || h.parity() == 0) {
      CHECK(false);   // the generator must give definite parities
      continue;
    }
    // [f, g} against the product.
    const Symbol fg = alg.graded_commutator(f, g);
    const Symbol by_product = alg.product(f, g) - grading_sign(f, g) * alg.product(g, f);
    CHECK(fg == by_product);
    report(fg == by_product, "[f, g} = f * g - (-1)^{|f||g|} g * f", fg, by_product);
    // Graded antisymmetry: [g, f} = -(-1)^{|f||g|} [f, g}.
    CHECK(alg.graded_commutator(g, f) == -(grading_sign(f, g) * fg));
    // Graded Jacobi: [f, [g, h}} = [[f, g}, h} + (-1)^{|f||g|} [g, [f, h}}.
    const Symbol left = alg.graded_commutator(f, alg.graded_commutator(g, h));
    const Symbol right = alg.graded_commutator(fg, h) + grading_sign(f, g) * alg.graded_commutator(g, alg.graded_commutator(f, h));
    CHECK(left == right);
    report(left == right, "graded Jacobi", left, right);
    // Graded Leibniz: [f, g * h} = [f, g} * h + (-1)^{|f||g|} g * [f, h}.
    const Symbol leibniz = alg.product(fg, h) + grading_sign(f, g) * alg.product(g, alg.graded_commutator(f, h));
    CHECK(alg.graded_commutator(f, alg.product(g, h)) == leibniz);
  }
}

void ordered_products(Random& rnd, const Rich& r) {
  WeylAlgebra alg(r.table);
  for (int trial = 0; trial < 60; ++trial) {
    const int n = rnd.uniform(0, 6);
    std::vector<std::uint32_t> word;
    for (int k = 0; k < n; ++k) word.push_back(static_cast<std::uint32_t>(rnd.uniform(0, static_cast<int>(r.table.size()) - 1)));
    Symbol repeated = Symbol::constant(ParamPoly(1));
    for (std::uint32_t c : word) repeated = alg.product(repeated, alg.component(c));
    const Symbol ordered = alg.ordered_product(word);
    CHECK(ordered == repeated);
    report(ordered == repeated, "ordered product", ordered, repeated);
    // Splitting the word anywhere gives the same product.
    const std::size_t cut = static_cast<std::size_t>(rnd.uniform(0, n));
    const std::vector<std::uint32_t> head(word.begin(), word.begin() + static_cast<long>(cut));
    const std::vector<std::uint32_t> tail(word.begin() + static_cast<long>(cut), word.end());
    CHECK(alg.product(alg.ordered_product(head), alg.ordered_product(tail)) == ordered);
  }
}

void threads(Random& rnd, const Rich& r) {
  WeylAlgebra one(r.table, 1);
  WeylAlgebra four(r.table, 4);
  for (int trial = 0; trial < 3; ++trial) {
    const int params = trial;
    const Symbol f = rnd.symbol(r.bosons, r.fermions, 150, 3, 3, -1, params);
    const Symbol g = rnd.symbol(r.bosons, r.fermions, 150, 3, 3, -1, params);
    const Symbol p1 = one.product(f, g);
    const Symbol p4 = four.product(f, g);
    CHECK(p1 == p4);
    CHECK(!p1.is_zero());
    const Symbol c1 = one.graded_commutator(f, g);
    const Symbol c4 = four.graded_commutator(f, g);
    CHECK(c1 == c4);
    CHECK(c1 == p1 + one.product(g, f));   // both odd: the anticommutator
  }
}

}  // namespace

int main() {
  Rich r;
  Random rnd(20261004);
  associativity(rnd, r);
  dagger(rnd, r);
  graded_identities(rnd, r);
  ordered_products(rnd, r);
  threads(rnd, r);
  return finish("algebra_properties");
}
