#pragma once
// Laurent polynomials over Q(i) in the symbolic parameters of a model (docs/DESIGN.md §3.6; docs/MODEL_FORMAT.md §2,
// §8, §10.1). Parameters are real. A parameter is identified by its index 0..P-1 in a ParamSpace.
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include "exact/qi.h"

namespace mqm::exact {

// The names of the symbolic parameters, in a fixed order, shared by every ParamPoly of one expanded model.
struct ParamSpace {
  std::vector<std::string> names;
};

// An exponent vector, canonical: trailing zeros removed (the constant monomial is empty). Entries may be negative
// (Laurent monomials such as 1/c), since model files may divide by a parameter (docs/MODEL_FORMAT.md §2).
using Exponents = std::vector<int>;

class ParamPoly {
 public:
  ParamPoly() = default;          // zero
  ParamPoly(QI constant);         // NOLINT(google-explicit-constructor)
  ParamPoly(long constant);       // NOLINT(google-explicit-constructor)
  static ParamPoly parameter(int index);                    // the parameter itself, to the power 1
  static ParamPoly monomial(Exponents exponents, QI coefficient);

  bool is_zero() const noexcept;
  bool is_constant() const noexcept;   // zero, or only the empty monomial
  QI constant_term() const;            // the coefficient of the empty monomial (zero when absent)

  // Terms sorted by exponent vector (lexicographic on the canonical vectors, shorter first when one is a prefix of
  // the other), no zero coefficients. Equal polynomials have equal term lists.
  const std::vector<std::pair<Exponents, QI>>& terms() const noexcept { return terms_; }

  ParamPoly& operator+=(const ParamPoly& b);
  ParamPoly& operator-=(const ParamPoly& b);
  ParamPoly& operator*=(const ParamPoly& b);
  // Division by a single nonzero monomial only; throws std::domain_error otherwise.
  ParamPoly& operator/=(const ParamPoly& monomial);
  ParamPoly operator-() const;

  friend ParamPoly operator+(ParamPoly a, const ParamPoly& b) { a += b; return a; }
  friend ParamPoly operator-(ParamPoly a, const ParamPoly& b) { a -= b; return a; }
  friend ParamPoly operator*(ParamPoly a, const ParamPoly& b) { a *= b; return a; }
  friend ParamPoly operator/(ParamPoly a, const ParamPoly& b) { a /= b; return a; }
  friend bool operator==(const ParamPoly& a, const ParamPoly& b) noexcept;

  // Integer power; a negative power only for a single monomial (throws std::domain_error otherwise).
  ParamPoly pow(long exponent) const;
  // Conjugates every coefficient (parameters are real).
  ParamPoly conj() const;

  // Substitutes a value for every parameter; values.size() must exceed the largest parameter index present. Throws
  // std::domain_error when a negative power meets a zero value, std::invalid_argument when a value is missing.
  QI evaluate(std::span<const Rational> values) const;
  // Substitutes the engaged values only; the result keeps the other parameters (same indices).
  ParamPoly substitute(std::span<const std::optional<Rational>> values) const;

  // Deterministic text, e.g. "3/2*c^2*mu^-1+i" or "0", for messages and digests.
  std::string str(const ParamSpace& space) const;

 private:
  std::vector<std::pair<Exponents, QI>> terms_;
};

}  // namespace mqm::exact
