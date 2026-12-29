#pragma once
// Gaussian rationals a + b i: the coefficient field of model files (docs/MODEL_FORMAT.md §1, §2: rational numbers with
// an optional phase i; square roots never appear).
#include <string>

#include "exact/rational.h"

namespace mqm::exact {

class QI {
 public:
  QI() = default;                // zero
  QI(long re);                   // NOLINT(google-explicit-constructor)
  QI(Rational re);               // NOLINT(google-explicit-constructor)
  QI(Rational re, Rational im);
  static QI i();                 // the imaginary unit

  const Rational& re() const noexcept { return re_; }
  const Rational& im() const noexcept { return im_; }
  bool is_zero() const noexcept;
  bool is_one() const noexcept;
  bool is_real() const noexcept;
  QI conj() const;

  QI& operator+=(const QI& b);
  QI& operator-=(const QI& b);
  QI& operator*=(const QI& b);
  QI& operator/=(const QI& b);   // throws std::domain_error on division by zero
  QI operator-() const;

  friend QI operator+(QI a, const QI& b) { a += b; return a; }
  friend QI operator-(QI a, const QI& b) { a -= b; return a; }
  friend QI operator*(QI a, const QI& b) { a *= b; return a; }
  friend QI operator/(QI a, const QI& b) { a /= b; return a; }
  friend bool operator==(const QI& a, const QI& b) noexcept;

  // Integer power; throws std::domain_error for zero to a negative power.
  QI pow(long exponent) const;

  // Deterministic text for messages and digests: "0", "a", "i", "-i", "bi", "a+bi", "a-bi", with a and b written as by
  // Rational::str(); for example "1/2-3/4i", "-i", "2+i".
  std::string str() const;
  // The inverse of str(): exactly the texts it writes. Throws std::invalid_argument otherwise.
  static QI parse(const std::string& text);

 private:
  Rational re_, im_;
};

}  // namespace mqm::exact
