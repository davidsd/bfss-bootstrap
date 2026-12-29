#pragma once
// Shared fixtures of the algebra unit tests: a component table with every kind of letter, random symbols, and printing.
#include <algorithm>
#include <cstdint>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include "algebra/components.h"
#include "algebra/weyl.h"
#include "exact/param_poly.h"
#include "exact/qi.h"
#include "exact/rational.h"

namespace algebra_test {

using mqm::algebra::ComponentTable;
using mqm::algebra::LetterInfo;
using mqm::algebra::Monomial;
using mqm::algebra::Symbol;
using mqm::algebra::WeylAlgebra;
using mqm::exact::ParamPoly;
using mqm::exact::QI;
using mqm::exact::Rational;

inline LetterInfo letter(std::string name, bool fermion, bool complex, int dagger_sign, int conjugate,
                         std::vector<int> dims) {
  LetterInfo l;
  l.name = std::move(name);
  l.fermion = fermion;
  l.complex = complex;
  l.dagger_sign = dagger_sign;
  l.conjugate = conjugate;
  l.dims = std::move(dims);
  return l;
}

inline QI q(long re, long den = 1) { return QI(Rational(re, den)); }
inline QI q(long re, long re_den, long im, long im_den) { return QI(Rational(re, re_den), Rational(im, im_den)); }

// Letters (index: name, statistics, reality, dagger sign, slots):
//   0 X   boson   real    +1 [2]       1 Pi  boson   real    -1 [2]
//   2 Z   boson   complex +1 [2] (3)   3 Zb  boson   complex +1 [2] (2)
//   4 psi fermion real    +1 [3]       5 chi fermion complex +1 [2] (6)   6 chib fermion complex +1 [2] (5)
//   7 Y   boson   real    +1 []  (no brackets: commutes with everything)
// Brackets, chosen to agree with the dagger signs, conj(omega(a, b)) = s_a s_b omega(conj b, conj a), and with complex
// values among them:
//   [X_i, Pi_j] = delta_ij, [X_0, X_1] = i/3, [Z_i, Zb_j] = delta_ij, [Z_0, Z_1] = 1/2 + i, [Zb_0, Zb_1] = -1/2 + i,
//   [X_0, Z_0] = 1/5 + 2/5 i, [X_0, Zb_0] = -1/5 + 2/5 i,
//   {psi_a, psi_b} = delta_ab, {psi_0, psi_1} = 1/2, {chi_i, chib_j} = delta_ij, {chi_0, chi_1} = i/2,
//   {chib_0, chib_1} = -i/2, {psi_2, chi_0} = 1/3 + i/3, {psi_2, chib_0} = 1/3 - i/3.
struct Rich {
  ComponentTable table;
  std::uint32_t X[2], Pi[2], Z[2], Zb[2], psi[3], chi[2], chib[2], Y;
  std::vector<std::uint32_t> bosons, fermions;

  Rich()
      : table({letter("X", false, false, 1, 0, {2}), letter("Pi", false, false, -1, 1, {2}),
               letter("Z", false, true, 1, 3, {2}), letter("Zb", false, true, 1, 2, {2}),
               letter("psi", true, false, 1, 4, {3}), letter("chi", true, true, 1, 6, {2}),
               letter("chib", true, true, 1, 5, {2}), letter("Y", false, false, 1, 7, {})}) {
    for (int i = 0; i < 2; ++i) {
      X[i] = table.component(0, {i});
      Pi[i] = table.component(1, {i});
      Z[i] = table.component(2, {i});
      Zb[i] = table.component(3, {i});
      chi[i] = table.component(5, {i});
      chib[i] = table.component(6, {i});
    }
    for (int i = 0; i < 3; ++i) psi[i] = table.component(4, {i});
    Y = table.component(7, {});
    for (int i = 0; i < 2; ++i) {
      table.set_bracket(X[i], Pi[i], q(1));
      table.set_bracket(Z[i], Zb[i], q(1));
      table.set_bracket(chi[i], chib[i], q(1));
    }
    table.set_bracket(X[0], X[1], q(0, 1, 1, 3));
    table.set_bracket(Z[0], Z[1], q(1, 2, 1, 1));
    table.set_bracket(Zb[0], Zb[1], q(-1, 2, 1, 1));
    table.set_bracket(X[0], Z[0], q(1, 5, 2, 5));
    table.set_bracket(X[0], Zb[0], q(-1, 5, 2, 5));
    for (int i = 0; i < 3; ++i) table.set_bracket(psi[i], psi[i], q(1));
    table.set_bracket(psi[0], psi[1], q(1, 2));
    table.set_bracket(chi[0], chi[1], q(0, 1, 1, 2));
    table.set_bracket(chib[0], chib[1], q(0, 1, -1, 2));
    table.set_bracket(psi[2], chi[0], q(1, 3, 1, 3));
    table.set_bracket(psi[2], chib[0], q(1, 3, -1, 3));
    for (std::uint32_t c = 0; c < table.size(); ++c) (table.fermion(c) ? fermions : bosons).push_back(c);
  }
};

// Random symbols: small Gaussian rational coefficients, optionally times Laurent monomials in up to two parameters.
class Random {
 public:
  explicit Random(std::uint64_t seed) : gen_(seed) {}

  int uniform(int lo, int hi) { return std::uniform_int_distribution<int>(lo, hi)(gen_); }

  QI coefficient() {
    const long re = uniform(-4, 4), im = uniform(0, 2) == 0 ? uniform(-3, 3) : 0;
    const long d1 = uniform(1, 3), d2 = uniform(1, 3);
    QI c(Rational(re, d1), Rational(im, d2));
    if (c.is_zero()) c = QI(1);
    return c;
  }

  ParamPoly param_coefficient(int params) {
    ParamPoly p;
    const int n = params == 0 ? 1 : uniform(1, 2);
    for (int t = 0; t < n; ++t) {
      std::vector<int> e;
      for (int k = 0; k < params; ++k) e.push_back(uniform(-1, 2));
      p += ParamPoly::monomial(e, coefficient());
    }
    if (p.is_zero()) p = ParamPoly(1);
    return p;
  }

  // parity: +1 even, -1 odd, 0 either.
  Monomial monomial(const std::vector<std::uint32_t>& bosons, const std::vector<std::uint32_t>& fermions,
                    int max_bosons, int max_fermions, int parity) {
    Monomial m;
    const int nb = uniform(0, max_bosons);
    for (int t = 0; t < nb; ++t) {
      m.bosons.emplace_back(bosons[static_cast<std::size_t>(uniform(0, static_cast<int>(bosons.size()) - 1))],
                            static_cast<std::uint32_t>(uniform(1, 2)));
    }
    int nf = uniform(0, max_fermions);
    if (parity == 1 && nf % 2 == 1) nf = nf > 0 ? nf - 1 : 0;
    if (parity == -1 && nf % 2 == 0) nf = nf + 1 <= max_fermions ? nf + 1 : nf - 1;
    std::vector<std::uint32_t> pool = fermions;
    std::shuffle(pool.begin(), pool.end(), gen_);
    for (int t = 0; t < nf && t < static_cast<int>(pool.size()); ++t) m.fermions.push_back(pool[static_cast<std::size_t>(t)]);
    return m;   // unsorted: Symbol::from_terms brings it to canonical form with its sign
  }

  Symbol symbol(const std::vector<std::uint32_t>& bosons, const std::vector<std::uint32_t>& fermions, int terms,
                int max_bosons, int max_fermions, int parity, int params) {
    std::vector<std::pair<Monomial, ParamPoly>> t;
    for (int k = 0; k < terms; ++k) {
      t.emplace_back(monomial(bosons, fermions, max_bosons, max_fermions, parity), param_coefficient(params));
    }
    return Symbol::from_terms(std::move(t));
  }

 private:
  std::mt19937_64 gen_;
};

inline std::string show(const Symbol& s) {
  if (s.is_zero()) return "0";
  mqm::exact::ParamSpace space{{"c", "m"}};
  std::string out;
  for (const auto& [m, p] : s.terms()) {
    if (!out.empty()) out += " + ";
    out += "(" + p.str(space) + ")";
    for (const auto& [c, e] : m.bosons) out += " b" + std::to_string(c) + "^" + std::to_string(e);
    for (std::uint32_t c : m.fermions) out += " f" + std::to_string(c);
  }
  return out;
}

inline Symbol constant(const QI& c) { return Symbol::constant(ParamPoly(c)); }

}  // namespace algebra_test
