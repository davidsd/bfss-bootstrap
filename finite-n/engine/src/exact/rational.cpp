// Exact rational numbers over FLINT's fmpq (docs/DESIGN.md §3.7; docs/FILE_FORMATS.md §1).
#include "exact/rational.h"

#include <charconv>
#include <climits>
#include <cstdint>
#include <stdexcept>
#include <string>

#include <flint/fmpz.h>

namespace mqm::exact {

namespace {

// Decimal text of an fmpz. Small values go through std::to_chars; large ones through FLINT.
std::string fmpz_text(const fmpz_t x) {
  if (fmpz_fits_si(x)) {
    char buffer[24];
    const auto result = std::to_chars(buffer, buffer + sizeof(buffer), fmpz_get_si(x));
    return std::string(buffer, result.ptr);
  }
  char* text = fmpz_get_str(nullptr, 10, x);
  std::string out(text);
  flint_free(text);
  return out;
}

bool all_digits(std::string_view s) noexcept {
  if (s.empty()) return false;
  for (const char c : s) {
    if (c < '0' || c > '9') return false;
  }
  return true;
}

// Sets x to the value of a nonempty string of decimal digits.
void set_digits(fmpz_t x, std::string_view digits) {
  if (digits.size() <= 18) {
    std::int64_t v = 0;
    for (const char c : digits) v = v * 10 + (c - '0');
    fmpz_set_si(x, static_cast<slong>(v));
    return;
  }
  const std::string copy(digits);
  if (fmpz_set_str(x, copy.c_str(), 10) != 0) throw std::invalid_argument("Rational::parse: bad digits");
}

}  // namespace

Rational::Rational() noexcept { fmpq_init(value_); }

Rational::Rational(long value) noexcept {
  fmpq_init(value_);
  fmpz_set_si(fmpq_numref(value_), value);
}

Rational::Rational(long numerator, long denominator) {
  if (denominator == 0) throw std::domain_error("Rational: zero denominator");
  fmpq_init(value_);
  fmpz_set_si(fmpq_numref(value_), numerator);
  fmpz_set_si(fmpq_denref(value_), denominator);
  fmpq_canonicalise(value_);
}

Rational Rational::parse(std::string_view text) {
  std::string_view body = text;
  const bool negative = !body.empty() && body.front() == '-';
  if (negative) body.remove_prefix(1);
  const std::size_t slash = body.find('/');
  const std::string_view num = body.substr(0, slash);
  const std::string_view den = slash == std::string_view::npos ? std::string_view() : body.substr(slash + 1);
  if (!all_digits(num) || (slash != std::string_view::npos && !all_digits(den))) {
    throw std::invalid_argument("Rational::parse: not an exact number: " + std::string(text));
  }
  Rational r;
  set_digits(fmpq_numref(r.value_), num);
  if (negative) fmpz_neg(fmpq_numref(r.value_), fmpq_numref(r.value_));
  if (slash != std::string_view::npos) {
    set_digits(fmpq_denref(r.value_), den);
    if (fmpz_is_zero(fmpq_denref(r.value_))) {
      throw std::invalid_argument("Rational::parse: zero denominator: " + std::string(text));
    }
    fmpq_canonicalise(r.value_);
  }
  return r;
}

Rational::Rational(const Rational& other) {
  fmpq_init(value_);
  fmpq_set(value_, other.value_);
}

Rational::Rational(Rational&& other) noexcept {
  // Takes over the limbs; the source is left as zero (0/1), which owns nothing.
  *value_ = *other.value_;
  fmpq_init(other.value_);
}

Rational& Rational::operator=(const Rational& other) {
  if (this != &other) fmpq_set(value_, other.value_);
  return *this;
}

Rational& Rational::operator=(Rational&& other) noexcept {
  fmpq_swap(value_, other.value_);
  return *this;
}

Rational::~Rational() { fmpq_clear(value_); }

bool Rational::is_zero() const noexcept { return fmpq_is_zero(value_) != 0; }
bool Rational::is_one() const noexcept { return fmpq_is_one(value_) != 0; }
bool Rational::is_integer() const noexcept { return fmpz_is_one(fmpq_denref(value_)) != 0; }
int Rational::sign() const noexcept { return fmpq_sgn(value_); }

Rational& Rational::operator+=(const Rational& b) {
  fmpq_add(value_, value_, b.value_);
  return *this;
}

Rational& Rational::operator-=(const Rational& b) {
  fmpq_sub(value_, value_, b.value_);
  return *this;
}

Rational& Rational::operator*=(const Rational& b) {
  fmpq_mul(value_, value_, b.value_);
  return *this;
}

Rational& Rational::operator/=(const Rational& b) {
  if (b.is_zero()) throw std::domain_error("Rational: division by zero");
  fmpq_div(value_, value_, b.value_);
  return *this;
}

Rational Rational::operator-() const {
  Rational r;
  fmpq_neg(r.value_, value_);
  return r;
}

bool operator==(const Rational& a, const Rational& b) noexcept { return fmpq_equal(a.value_, b.value_) != 0; }

std::strong_ordering operator<=>(const Rational& a, const Rational& b) noexcept {
  const int c = fmpq_cmp(a.value_, b.value_);
  if (c < 0) return std::strong_ordering::less;
  if (c > 0) return std::strong_ordering::greater;
  return std::strong_ordering::equal;
}

Rational Rational::pow(long exponent) const {
  if (exponent < 0 && is_zero()) throw std::domain_error("Rational::pow: zero to a negative power");
  if (exponent == LONG_MIN) {  // -LONG_MIN does not fit in a long
    const Rational half = pow(exponent / 2);
    return half * half;
  }
  Rational r;
  fmpq_pow_si(r.value_, value_, exponent);
  return r;
}

std::string Rational::numerator_str() const { return fmpz_text(fmpq_numref(value_)); }
std::string Rational::denominator_str() const { return fmpz_text(fmpq_denref(value_)); }

std::string Rational::str() const {
  std::string out = numerator_str();
  if (!is_integer()) {
    out += '/';
    out += denominator_str();
  }
  return out;
}

}  // namespace mqm::exact
