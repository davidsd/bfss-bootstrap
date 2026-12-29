// Gaussian rationals a + b i (docs/MODEL_FORMAT.md §1, §2).
#include "exact/qi.h"

#include <climits>
#include <stdexcept>
#include <utility>

namespace mqm::exact {

QI::QI(long re) : re_(re) {}
QI::QI(Rational re) : re_(std::move(re)) {}
QI::QI(Rational re, Rational im) : re_(std::move(re)), im_(std::move(im)) {}

QI QI::i() { return QI(Rational(0), Rational(1)); }

bool QI::is_zero() const noexcept { return re_.is_zero() && im_.is_zero(); }
bool QI::is_one() const noexcept { return re_.is_one() && im_.is_zero(); }
bool QI::is_real() const noexcept { return im_.is_zero(); }

QI QI::conj() const { return QI(re_, -im_); }

QI& QI::operator+=(const QI& b) {
  re_ += b.re_;
  if (!b.im_.is_zero()) im_ += b.im_;
  return *this;
}

QI& QI::operator-=(const QI& b) {
  re_ -= b.re_;
  if (!b.im_.is_zero()) im_ -= b.im_;
  return *this;
}

QI& QI::operator*=(const QI& b) {
  if (b.im_.is_zero()) {  // real factor
    re_ *= b.re_;
    if (!im_.is_zero()) im_ *= b.re_;
    return *this;
  }
  if (im_.is_zero()) {  // real times complex
    im_ = re_ * b.im_;
    re_ *= b.re_;
    return *this;
  }
  // (a + b i)(c + d i) = (ac - bd) + (ad + bc) i
  Rational re = re_ * b.re_;
  re -= im_ * b.im_;
  Rational im = re_ * b.im_;
  im += im_ * b.re_;
  re_ = std::move(re);
  im_ = std::move(im);
  return *this;
}

QI& QI::operator/=(const QI& b) {
  if (b.is_zero()) throw std::domain_error("QI: division by zero");
  if (b.im_.is_zero()) {
    re_ /= b.re_;
    if (!im_.is_zero()) im_ /= b.re_;
    return *this;
  }
  // x / (c + d i) = x (c - d i) / (c^2 + d^2)
  Rational norm = b.re_ * b.re_;
  norm += b.im_ * b.im_;
  *this *= b.conj();
  re_ /= norm;
  im_ /= norm;
  return *this;
}

QI QI::operator-() const { return QI(-re_, -im_); }

bool operator==(const QI& a, const QI& b) noexcept { return a.re_ == b.re_ && a.im_ == b.im_; }

QI QI::pow(long exponent) const {
  if (exponent < 0) {
    if (is_zero()) throw std::domain_error("QI::pow: zero to a negative power");
    const QI inverse = QI(1) / *this;
    if (exponent == LONG_MIN) {  // -LONG_MIN does not fit in a long
      const QI half = inverse.pow(-(exponent / 2));
      return half * half;
    }
    return inverse.pow(-exponent);
  }
  if (im_.is_zero()) return QI(re_.pow(exponent));
  QI result(1);
  QI base = *this;
  unsigned long e = static_cast<unsigned long>(exponent);
  while (e != 0) {
    if (e & 1UL) result *= base;
    e >>= 1;
    if (e != 0) base *= base;
  }
  return result;
}

std::string QI::str() const {
  if (im_.is_zero()) return re_.str();
  std::string out;
  if (!re_.is_zero()) out = re_.str();
  if (im_.is_one()) {
    if (!out.empty()) out += '+';
  } else if (im_ == Rational(-1)) {
    out += '-';
  } else {
    if (!out.empty() && im_.sign() > 0) out += '+';
    out += im_.str();
  }
  out += 'i';
  return out;
}

}  // namespace mqm::exact

namespace mqm::exact {

QI QI::parse(const std::string& text) {
  if (text.empty()) throw std::invalid_argument("QI::parse: empty text");
  if (text.back() != 'i') return QI(Rational::parse(text));
  const std::string body = text.substr(0, text.size() - 1);  // without the trailing i
  // the imaginary part starts at the last sign after the first character (a rational has a sign only in front)
  std::size_t k = std::string::npos;
  for (std::size_t j = body.size(); j-- > 1;)
    if (body[j] == '+' || body[j] == '-') {
      k = j;
      break;
    }
  const std::string re = k == std::string::npos ? std::string() : body.substr(0, k);
  std::string im = k == std::string::npos ? body : body.substr(k);
  if (!im.empty() && im.front() == '+') im.erase(im.begin());
  const Rational b = im.empty() ? Rational(1) : im == "-" ? Rational(-1) : Rational::parse(im);
  if (b.is_zero()) throw std::invalid_argument("QI::parse: a zero imaginary part is written without i");
  return QI(re.empty() ? Rational(0) : Rational::parse(re), b);
}

}  // namespace mqm::exact
