// Laurent polynomials over Q(i) in the symbolic parameters (docs/DESIGN.md §3.6; docs/MODEL_FORMAT.md §10.1).
#include "exact/param_poly.h"

#include <algorithm>
#include <climits>
#include <stdexcept>

namespace mqm::exact {

namespace {

using Term = std::pair<Exponents, QI>;

void strip_trailing_zeros(Exponents& e) {
  while (!e.empty() && e.back() == 0) e.pop_back();
}

int checked_add(int a, int b) {
  int r = 0;
  if (__builtin_add_overflow(a, b, &r)) throw std::overflow_error("ParamPoly: exponent overflow");
  return r;
}

int checked_mul(int a, long b) {
  long r = 0;
  if (__builtin_mul_overflow(static_cast<long>(a), b, &r) || r < INT_MIN || r > INT_MAX) {
    throw std::overflow_error("ParamPoly: exponent overflow");
  }
  return static_cast<int>(r);
}

// The exponent vector of a product of two monomials, canonical.
Exponents add_exponents(const Exponents& a, const Exponents& b) {
  Exponents r(std::max(a.size(), b.size()), 0);
  for (std::size_t k = 0; k < a.size(); ++k) r[k] = a[k];
  for (std::size_t k = 0; k < b.size(); ++k) r[k] = checked_add(r[k], b[k]);
  strip_trailing_zeros(r);
  return r;
}

// Sorts terms by exponent vector, sums equal monomials and drops zero coefficients.
void normalize(std::vector<Term>& terms) {
  if (terms.size() > 1) {
    std::sort(terms.begin(), terms.end(), [](const Term& x, const Term& y) { return x.first < y.first; });
  }
  std::size_t out = 0;
  for (std::size_t k = 0; k < terms.size();) {
    std::size_t j = k + 1;
    while (j < terms.size() && terms[j].first == terms[k].first) {
      terms[k].second += terms[j].second;
      ++j;
    }
    if (!terms[k].second.is_zero()) {
      if (out != k) terms[out] = std::move(terms[k]);
      ++out;
    }
    k = j;
  }
  terms.resize(out);
}

// Merges b (times sign) into the sorted term list a.
void merge_into(std::vector<Term>& a, const std::vector<Term>& b, bool subtract) {
  std::vector<Term> out;
  out.reserve(a.size() + b.size());
  std::size_t i = 0, j = 0;
  while (i < a.size() || j < b.size()) {
    if (j == b.size() || (i < a.size() && a[i].first < b[j].first)) {
      out.push_back(std::move(a[i++]));
    } else if (i == a.size() || b[j].first < a[i].first) {
      out.emplace_back(b[j].first, subtract ? -b[j].second : b[j].second);
      ++j;
    } else {
      if (subtract) {
        a[i].second -= b[j].second;
      } else {
        a[i].second += b[j].second;
      }
      if (!a[i].second.is_zero()) out.push_back(std::move(a[i]));
      ++i;
      ++j;
    }
  }
  a = std::move(out);
}

const std::string& parameter_name(const ParamSpace& space, std::size_t index) {
  if (index >= space.names.size()) throw std::invalid_argument("ParamPoly::str: parameter index outside the space");
  return space.names[index];
}

}  // namespace

ParamPoly::ParamPoly(QI constant) {
  if (!constant.is_zero()) terms_.emplace_back(Exponents{}, std::move(constant));
}

ParamPoly::ParamPoly(long constant) {
  if (constant != 0) terms_.emplace_back(Exponents{}, QI(constant));
}

ParamPoly ParamPoly::parameter(int index) {
  if (index < 0) throw std::invalid_argument("ParamPoly::parameter: negative index");
  Exponents e(static_cast<std::size_t>(index) + 1, 0);
  e.back() = 1;
  ParamPoly p;
  p.terms_.emplace_back(std::move(e), QI(1));
  return p;
}

ParamPoly ParamPoly::monomial(Exponents exponents, QI coefficient) {
  ParamPoly p;
  if (coefficient.is_zero()) return p;
  strip_trailing_zeros(exponents);
  p.terms_.emplace_back(std::move(exponents), std::move(coefficient));
  return p;
}

bool ParamPoly::is_zero() const noexcept { return terms_.empty(); }

bool ParamPoly::is_constant() const noexcept {
  return terms_.empty() || (terms_.size() == 1 && terms_.front().first.empty());
}

QI ParamPoly::constant_term() const {
  if (!terms_.empty() && terms_.front().first.empty()) return terms_.front().second;
  return QI();
}

ParamPoly& ParamPoly::operator+=(const ParamPoly& b) {
  if (b.terms_.empty()) return *this;
  if (this == &b) {
    const ParamPoly copy = b;
    return *this += copy;
  }
  if (terms_.empty()) {
    terms_ = b.terms_;
    return *this;
  }
  if (terms_.size() == 1 && b.terms_.size() == 1 && terms_[0].first == b.terms_[0].first) {
    terms_[0].second += b.terms_[0].second;
    if (terms_[0].second.is_zero()) terms_.clear();
    return *this;
  }
  merge_into(terms_, b.terms_, false);
  return *this;
}

ParamPoly& ParamPoly::operator-=(const ParamPoly& b) {
  if (b.terms_.empty()) return *this;
  if (this == &b) {
    terms_.clear();
    return *this;
  }
  if (terms_.size() == 1 && b.terms_.size() == 1 && terms_[0].first == b.terms_[0].first) {
    terms_[0].second -= b.terms_[0].second;
    if (terms_[0].second.is_zero()) terms_.clear();
    return *this;
  }
  merge_into(terms_, b.terms_, true);
  return *this;
}

ParamPoly& ParamPoly::operator*=(const ParamPoly& b) {
  if (terms_.empty()) return *this;
  if (b.terms_.empty()) {
    terms_.clear();
    return *this;
  }
  if (b.terms_.size() == 1 && b.terms_[0].first.empty()) {  // times a constant: the order is unchanged
    const QI c = b.terms_[0].second;
    for (Term& t : terms_) t.second *= c;
    return *this;
  }
  if (terms_.size() == 1 && terms_[0].first.empty()) {  // a constant times b
    const QI c = std::move(terms_[0].second);
    terms_ = b.terms_;
    for (Term& t : terms_) t.second = c * t.second;
    return *this;
  }
  std::vector<Term> out;
  out.reserve(terms_.size() * b.terms_.size());
  for (const Term& x : terms_) {
    for (const Term& y : b.terms_) out.emplace_back(add_exponents(x.first, y.first), x.second * y.second);
  }
  normalize(out);
  terms_ = std::move(out);
  return *this;
}

ParamPoly& ParamPoly::operator/=(const ParamPoly& monomial) {
  if (monomial.terms_.size() != 1) throw std::domain_error("ParamPoly: division by a polynomial that is not a monomial");
  const Term& m = monomial.terms_[0];
  Exponents inverse = m.first;
  for (int& e : inverse) e = checked_mul(e, -1);
  const QI c = QI(1) / m.second;
  if (inverse.empty()) {
    for (Term& t : terms_) t.second *= c;
    return *this;
  }
  for (Term& t : terms_) {
    t.first = add_exponents(t.first, inverse);
    t.second *= c;
  }
  normalize(terms_);
  return *this;
}

ParamPoly ParamPoly::operator-() const {
  ParamPoly r = *this;
  for (Term& t : r.terms_) t.second = -t.second;
  return r;
}

bool operator==(const ParamPoly& a, const ParamPoly& b) noexcept {
  if (a.terms_.size() != b.terms_.size()) return false;
  for (std::size_t k = 0; k < a.terms_.size(); ++k) {
    if (a.terms_[k].first != b.terms_[k].first || !(a.terms_[k].second == b.terms_[k].second)) return false;
  }
  return true;
}

ParamPoly ParamPoly::pow(long exponent) const {
  if (terms_.size() == 1) {  // a monomial: any exponent
    const Term& t = terms_[0];
    Exponents e = t.first;
    for (int& x : e) x = checked_mul(x, exponent);
    strip_trailing_zeros(e);
    return monomial(std::move(e), t.second.pow(exponent));
  }
  if (exponent < 0) throw std::domain_error("ParamPoly::pow: negative power of a polynomial that is not a monomial");
  if (exponent == 0) return ParamPoly(1);
  if (terms_.empty()) return ParamPoly();
  ParamPoly result(1);
  ParamPoly base = *this;
  unsigned long e = static_cast<unsigned long>(exponent);
  while (e != 0) {
    if (e & 1UL) result *= base;
    e >>= 1;
    if (e != 0) base *= base;
  }
  return result;
}

ParamPoly ParamPoly::conj() const {
  ParamPoly r = *this;
  for (Term& t : r.terms_) {
    if (!t.second.is_real()) t.second = t.second.conj();
  }
  return r;
}

QI ParamPoly::evaluate(std::span<const Rational> values) const {
  QI sum;
  for (const Term& t : terms_) {
    if (t.first.size() > values.size()) throw std::invalid_argument("ParamPoly::evaluate: a parameter has no value");
    Rational factor(1);
    for (std::size_t k = 0; k < t.first.size(); ++k) {
      const int e = t.first[k];
      if (e == 0) continue;
      if (e < 0 && values[k].is_zero()) throw std::domain_error("ParamPoly::evaluate: negative power of zero");
      factor *= values[k].pow(e);
    }
    sum += t.second * QI(std::move(factor));
  }
  return sum;
}

ParamPoly ParamPoly::substitute(std::span<const std::optional<Rational>> values) const {
  std::vector<Term> out;
  out.reserve(terms_.size());
  bool changed = false;
  for (const Term& t : terms_) {
    Exponents e = t.first;
    Rational factor(1);
    const std::size_t n = std::min(e.size(), values.size());
    for (std::size_t k = 0; k < n; ++k) {
      if (e[k] == 0 || !values[k].has_value()) continue;
      const Rational& v = *values[k];
      if (e[k] < 0 && v.is_zero()) throw std::domain_error("ParamPoly::substitute: negative power of zero");
      factor *= v.pow(e[k]);
      e[k] = 0;
      changed = true;
    }
    strip_trailing_zeros(e);
    QI c = t.second;
    if (!factor.is_one()) c *= QI(std::move(factor));
    out.emplace_back(std::move(e), std::move(c));
  }
  ParamPoly r;
  if (changed) normalize(out);
  r.terms_ = std::move(out);
  return r;
}

std::string ParamPoly::str(const ParamSpace& space) const {
  if (terms_.empty()) return "0";
  std::string out;
  // Highest monomial first, the constant term last: the reverse of the canonical term order.
  for (auto it = terms_.rbegin(); it != terms_.rend(); ++it) {
    const Exponents& e = it->first;
    const QI& c = it->second;
    std::string term;
    std::string monomial;
    for (std::size_t k = 0; k < e.size(); ++k) {
      if (e[k] == 0) continue;
      if (!monomial.empty()) monomial += '*';
      monomial += parameter_name(space, k);
      if (e[k] != 1) {
        monomial += '^';
        monomial += std::to_string(e[k]);
      }
    }
    if (monomial.empty()) {
      term = c.str();
    } else if (c.is_one()) {
      term = monomial;
    } else if (c == QI(-1)) {
      term = "-" + monomial;
    } else if (!c.re().is_zero() && !c.im().is_zero()) {
      term = "(" + c.str() + ")*" + monomial;
    } else {
      term = c.str() + "*" + monomial;
    }
    if (!out.empty() && term.front() != '-') out += '+';
    out += term;
  }
  return out;
}

}  // namespace mqm::exact
