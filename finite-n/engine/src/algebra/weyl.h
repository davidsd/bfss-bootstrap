#pragma once
// Graded Weyl symbols and the Moyal product (docs/DESIGN.md §3.1 algebra). This is the old engine's convention: every
// operator is represented by its graded Weyl symbol.
//
// The symbol is a polynomial in commuting symbols (one per boson component) and anticommuting symbols (one per fermion
// component), with coefficients in Q(i)[parameters] (exact::ParamPoly). A monomial stands for the totally
// graded-symmetrised product of its components, so every operator has exactly one symbol and two operators are equal
// exactly when their symbols are.
//
// The Moyal product is
//   f * g = sum_{n >= 0} (1/n!) (1/2)^n omega(a1, b1) ... omega(an, bn) (f d<_{a1} ... d<_{an}) (d>_{bn} ... d>_{b1} g),
// so a_r and b_r are paired at the same depth (the form that is associative; the old engine's moyal.py does the same),
// with omega(a, b) = [c_a, c_b} from the component table, derivatives acting from the right on f and from the left on
// g, and the signs of anticommuting symbols. For polynomials the sum is finite. Two checks of the convention:
//   x * p - p * x = omega(x, p) for bosons; theta_a * theta_b + theta_b * theta_a = omega(a, b) for fermions.
#include <compare>
#include <cstdint>
#include <utility>
#include <vector>

#include "algebra/components.h"
#include "exact/param_poly.h"

namespace mqm::algebra {

// A monomial: boson components with their exponents (sorted by component, exponents >= 1), and fermion components
// (strictly increasing; the symbol is theta_{f1} theta_{f2} ... in that order).
struct Monomial {
  std::vector<std::pair<std::uint32_t, std::uint32_t>> bosons;
  std::vector<std::uint32_t> fermions;
  int degree() const;
  bool odd() const { return fermions.size() % 2 == 1; }
  friend bool operator==(const Monomial&, const Monomial&) = default;
  friend auto operator<=>(const Monomial&, const Monomial&) = default;  // the canonical order of terms
};

class Symbol {
 public:
  Symbol() = default;                                    // zero
  static Symbol constant(exact::ParamPoly c);

  // Terms sorted by monomial, no zero coefficients.
  const std::vector<std::pair<Monomial, exact::ParamPoly>>& terms() const noexcept { return terms_; }
  bool is_zero() const noexcept { return terms_.empty(); }
  // +1 if every term is even, -1 if every term is odd, 0 if the symbol mixes both; +1 for zero.
  int parity() const;

  Symbol& operator+=(const Symbol& b);
  Symbol& operator-=(const Symbol& b);
  Symbol& operator*=(const exact::ParamPoly& c);         // times a c-number
  Symbol operator-() const;
  friend Symbol operator+(Symbol a, const Symbol& b) { a += b; return a; }
  friend Symbol operator-(Symbol a, const Symbol& b) { a -= b; return a; }
  friend Symbol operator*(const exact::ParamPoly& c, Symbol a) { a *= c; return a; }
  friend bool operator==(const Symbol& a, const Symbol& b);

  // Builds a symbol from terms in any order; equal monomials are summed and zero coefficients dropped.
  static Symbol from_terms(std::vector<std::pair<Monomial, exact::ParamPoly>> terms);

 private:
  std::vector<std::pair<Monomial, exact::ParamPoly>> terms_;
};

class WeylAlgebra {
 public:
  // Keeps a reference to the table, which must outlive the algebra.
  explicit WeylAlgebra(const ComponentTable& table, int threads = 1);

  // The symbol of one letter component (a boson or a fermion symbol, as the table says).
  Symbol component(std::uint32_t c) const;
  // The Moyal product f * g: the symbol of the operator product f g, in this order.
  Symbol product(const Symbol& f, const Symbol& g) const;
  // The symbol of a product of single components in the written order, as in X[I,a] X[J,c] psi[b,e]: equal to the
  // repeated product, provided because expansion builds every term this way.
  Symbol ordered_product(const std::vector<std::uint32_t>& components) const;
  // The graded commutator [f, g} = f * g - (-1)^{|f||g|} g * f. Throws std::invalid_argument unless f and g each have
  // a definite parity (zero counts as even).
  Symbol graded_commutator(const Symbol& f, const Symbol& g) const;
  // The symbol of the Hermitian conjugate: coefficients conjugated, each component c replaced by
  // dagger_sign(c) * conjugate(c), and the fermion symbols of each monomial taken in reverse order (a sign
  // (-1)^{k(k-1)/2} for k of them) before reordering.
  Symbol dagger(const Symbol& f) const;

  const ComponentTable& table() const noexcept { return table_; }

 private:
  const ComponentTable& table_;
  int threads_ = 1;   // changes only the wall time, never a result
};

}  // namespace mqm::algebra
