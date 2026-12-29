#pragma once
// Exact rational numbers (docs/DESIGN.md §3.7): a value type over FLINT's fmpq.
//
// Construction and arithmetic allocate (FLINT), so this type is never used inside src/kernels/.
#include <compare>
#include <string>
#include <string_view>

#include <flint/fmpq.h>

namespace mqm::exact {

// An exact rational number, always canonical: lowest terms, positive denominator. Copyable, movable, totally ordered.
class Rational {
 public:
  Rational() noexcept;                         // zero
  Rational(long value) noexcept;               // NOLINT(google-explicit-constructor): integers convert implicitly
  Rational(long numerator, long denominator);  // throws std::domain_error if denominator == 0

  // Parses "p" or "p/q" (docs/FILE_FORMATS.md §1): an optional '-', decimal digits, and for p/q a '/' and decimal
  // digits with q > 0. No spaces, no '+', no decimal point, no exponent. Non-canonical input such as "2/4" is accepted
  // and canonicalised. Throws std::invalid_argument on anything else, including q = 0.
  static Rational parse(std::string_view text);

  Rational(const Rational& other);
  Rational(Rational&& other) noexcept;
  Rational& operator=(const Rational& other);
  Rational& operator=(Rational&& other) noexcept;
  ~Rational();

  bool is_zero() const noexcept;
  bool is_one() const noexcept;
  bool is_integer() const noexcept;
  int sign() const noexcept;  // -1, 0 or +1

  Rational& operator+=(const Rational& b);
  Rational& operator-=(const Rational& b);
  Rational& operator*=(const Rational& b);
  Rational& operator/=(const Rational& b);  // throws std::domain_error on division by zero
  Rational operator-() const;

  friend Rational operator+(Rational a, const Rational& b) { a += b; return a; }
  friend Rational operator-(Rational a, const Rational& b) { a -= b; return a; }
  friend Rational operator*(Rational a, const Rational& b) { a *= b; return a; }
  friend Rational operator/(Rational a, const Rational& b) { a /= b; return a; }
  friend bool operator==(const Rational& a, const Rational& b) noexcept;
  friend std::strong_ordering operator<=>(const Rational& a, const Rational& b) noexcept;

  // Integer power; any exponent for a nonzero base, throws std::domain_error for zero to a negative power.
  Rational pow(long exponent) const;

  // The numerator and denominator in decimal.
  std::string numerator_str() const;
  std::string denominator_str() const;

  // "p/q" in lowest terms with q > 0, or "p" when q = 1 (docs/FILE_FORMATS.md §1). Exactly what parse() reads back.
  std::string str() const;

  const fmpq* get() const noexcept { return value_; }
  fmpq* get() noexcept { return value_; }

 private:
  fmpq_t value_;
};

}  // namespace mqm::exact
