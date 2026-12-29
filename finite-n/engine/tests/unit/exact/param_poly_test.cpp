// Unit tests for exact::ParamPoly (docs/MODEL_FORMAT.md §10.1).
#include <optional>
#include <random>
#include <stdexcept>
#include <vector>

#include "check.h"
#include "exact/param_poly.h"

using mqm::exact::Exponents;
using mqm::exact::ParamPoly;
using mqm::exact::ParamSpace;
using mqm::exact::QI;
using mqm::exact::Rational;

namespace {

const ParamPoly c = ParamPoly::parameter(0);
const ParamPoly mu = ParamPoly::parameter(1);
const ParamPoly g = ParamPoly::parameter(2);
const ParamSpace space{{"c", "mu", "g"}};

bool canonical(const ParamPoly& p) {
  const auto& t = p.terms();
  for (std::size_t k = 0; k < t.size(); ++k) {
    if (t[k].second.is_zero()) return false;
    if (!t[k].first.empty() && t[k].first.back() == 0) return false;
    if (k > 0 && !(t[k - 1].first < t[k].first)) return false;
  }
  return true;
}

void arithmetic() {
  const ParamPoly a = c + mu;
  CHECK(a * a == c * c + ParamPoly(2) * c * mu + mu * mu);
  CHECK(a.pow(2) == a * a);
  CHECK(a.pow(3) == a * a * a);
  CHECK((a - a).is_zero());
  CHECK(a - c == mu);
  CHECK(c * mu == mu * c);
  CHECK((c + mu) + g == c + (mu + g));
  CHECK(c * (mu + g) == c * mu + c * g);
  CHECK(-(-a) == a);
  CHECK((c + ParamPoly(1)) * (c - ParamPoly(1)) == c * c - ParamPoly(1));
  ParamPoly x = a;
  x += x;  // aliasing
  CHECK(x == ParamPoly(2) * a);
  x -= x;
  CHECK(x.is_zero());
  ParamPoly y = a;
  y *= y;
  CHECK(y == a * a);
  CHECK(canonical(y));
  CHECK(ParamPoly(QI(Rational(1, 2))) + ParamPoly(QI(Rational(1, 2))) == ParamPoly(1));
  CHECK(ParamPoly(0).is_zero());
  CHECK(ParamPoly(QI()).is_zero());
  CHECK(ParamPoly(3).is_constant());
  CHECK(ParamPoly().is_constant());
  CHECK(!c.is_constant());
  CHECK((c + ParamPoly(5)).constant_term() == QI(5));
  CHECK(c.constant_term().is_zero());
  CHECK(ParamPoly::monomial({0, 0}, QI(4)).constant_term() == QI(4));
  CHECK_THROWS(ParamPoly::parameter(-1), std::invalid_argument);

  // Random sums of products: canonical, and ring identities hold.
  std::mt19937_64 rng(99);
  std::uniform_int_distribution<int> expo(-2, 3), coef(-4, 4), npar(0, 3);
  auto random_poly = [&]() {
    ParamPoly p;
    for (int k = 0; k < 5; ++k) {
      Exponents e(static_cast<std::size_t>(npar(rng)));
      for (int& v : e) v = expo(rng);
      p += ParamPoly::monomial(e, QI(Rational(coef(rng)), Rational(coef(rng), 3)));
    }
    return p;
  };
  for (int trial = 0; trial < 60; ++trial) {
    const ParamPoly p = random_poly(), q = random_poly(), r = random_poly();
    CHECK(canonical(p) && canonical(q) && canonical(p * q) && canonical(p - q));
    CHECK(p * q == q * p);
    CHECK(p * (q + r) == p * q + p * r);
    CHECK((p * q) * r == p * (q * r));
    CHECK((p + q) - q == p);
    CHECK((p * q).conj() == p.conj() * q.conj());
  }
}

void laurent() {
  const ParamPoly inv_c = ParamPoly::monomial({-1}, QI(1));
  CHECK(c * inv_c == ParamPoly(1));
  CHECK((c * inv_c).is_constant());
  CHECK((c * inv_c).terms().size() == 1 && (c * inv_c).terms()[0].first.empty());
  CHECK(c.pow(-2) * c.pow(3) == c);
  CHECK(ParamPoly::monomial({1, 0, 0}, QI(2)).terms()[0].first == Exponents({1}));
  CHECK(ParamPoly::monomial({0, -1}, QI(3)) == ParamPoly(3) / mu);
  CHECK(ParamPoly::monomial({2}, QI()).is_zero());
  // c * mu^-1 times mu: the exponent of mu cancels and the vector shrinks.
  const ParamPoly ratio = c / mu;
  CHECK((ratio * mu).terms()[0].first == Exponents({1}));
  CHECK((ratio * mu) == c);
  const ParamPoly mixed = (c + mu.pow(-1)) * mu;
  CHECK(mixed == c * mu + ParamPoly(1));
  CHECK(canonical(mixed));
}

void division() {
  const ParamPoly p = ParamPoly(3) * c * c + mu;
  CHECK(p / c == ParamPoly(3) * c + mu / c);
  CHECK((p / c) * c == p);
  CHECK(p / ParamPoly(QI(Rational(1, 2))) == ParamPoly(6) * c * c + ParamPoly(2) * mu);
  CHECK(p / (ParamPoly(2) * c * mu) == ParamPoly(QI(Rational(3, 2))) * c / mu + ParamPoly(QI(Rational(1, 2))) / c);
  CHECK(p / QI::i() == -QI::i() * p);
  CHECK_THROWS(p / (c + ParamPoly(1)), std::domain_error);
  CHECK_THROWS(p / ParamPoly(), std::domain_error);
  CHECK_THROWS(p / (c + mu), std::domain_error);
  ParamPoly q = c * mu;
  q /= q;  // aliasing
  CHECK(q == ParamPoly(1));
  CHECK_THROWS((c + mu).pow(-1), std::domain_error);
  CHECK_THROWS(ParamPoly().pow(-1), std::domain_error);
  CHECK(ParamPoly().pow(0) == ParamPoly(1));
  CHECK(ParamPoly().pow(3).is_zero());
  CHECK((ParamPoly(2) * c).pow(-2) == ParamPoly(QI(Rational(1, 4))) * c.pow(-2));
  CHECK(QI::i() * c == ParamPoly::monomial({1}, QI::i()));
}

void evaluate_and_substitute() {
  const ParamPoly p = ParamPoly(QI(Rational(3, 2))) * c * c / mu + QI::i();
  const std::vector<Rational> at = {Rational(2), Rational(1, 3), Rational(5)};
  CHECK(p.evaluate(at) == QI(Rational(18), Rational(1)));  // 3/2 * 4 * 3 + i
  CHECK(ParamPoly().evaluate(at).is_zero());
  CHECK(ParamPoly(7).evaluate(std::vector<Rational>{}) == QI(7));
  CHECK(g.evaluate(at) == QI(5));
  CHECK_THROWS(p.evaluate(std::vector<Rational>{Rational(2)}), std::invalid_argument);
  CHECK_THROWS(p.evaluate(std::vector<Rational>{Rational(2), Rational(0)}), std::domain_error);
  CHECK((c * mu).evaluate(std::vector<Rational>{Rational(0), Rational(4)}).is_zero());

  // Partial substitution keeps the other parameters, at the same indices.
  const std::vector<std::optional<Rational>> only_mu = {std::nullopt, Rational(1, 3)};
  const ParamPoly q = p.substitute(only_mu);
  CHECK(q == ParamPoly(QI(Rational(9, 2))) * c * c + QI::i());
  CHECK(canonical(q));
  CHECK(q.evaluate(at) == p.evaluate(at));
  const std::vector<std::optional<Rational>> only_c = {Rational(2)};
  CHECK(p.substitute(only_c) == ParamPoly(6) / mu + QI::i());
  const std::vector<std::optional<Rational>> none;
  CHECK(p.substitute(none) == p);
  const std::vector<std::optional<Rational>> all = {Rational(2), Rational(1, 3), Rational(5)};
  CHECK(p.substitute(all) == ParamPoly(p.evaluate(at)));
  CHECK(p.substitute(all).is_constant());
  const std::vector<std::optional<Rational>> zero_mu = {std::nullopt, Rational(0)};
  CHECK_THROWS(p.substitute(zero_mu), std::domain_error);
  // Substitution can merge terms and cancel them.
  const ParamPoly r = c * mu - ParamPoly(2) * c;
  const std::vector<std::optional<Rational>> mu_two = {std::nullopt, Rational(2)};
  CHECK(r.substitute(mu_two).is_zero());
}

void conjugate() {
  const ParamPoly p = QI::i() * c + QI(Rational(1), Rational(-2)) * mu * mu + ParamPoly(3);
  const ParamPoly pc = p.conj();
  CHECK(pc == -QI::i() * c + QI(Rational(1), Rational(2)) * mu * mu + ParamPoly(3));
  CHECK(pc.conj() == p);
  CHECK(c.conj() == c);
}

void term_order() {
  // Canonical order: lexicographic on the canonical exponent vectors, shorter first when one is a prefix.
  const ParamPoly p = g + mu + c + ParamPoly(1) + c * c + c.pow(-1) + c * mu + mu.pow(-1);
  CHECK(canonical(p));
  const std::vector<Exponents> expected = {{}, {-1}, {0, -1}, {0, 0, 1}, {0, 1}, {1}, {1, 1}, {2}};
  CHECK(p.terms().size() == expected.size());
  for (std::size_t k = 0; k < expected.size() && k < p.terms().size(); ++k) CHECK(p.terms()[k].first == expected[k]);
  // The same polynomial built in another order has the same term list.
  const ParamPoly q = mu.pow(-1) + c * mu + c.pow(-1) + c * c + ParamPoly(1) + c + mu + g;
  CHECK(q.terms() == p.terms());
  CHECK(q == p);
}

void text() {
  const ParamSpace two{{"c", "mu"}};
  const ParamPoly p = ParamPoly(QI(Rational(3, 2))) * c * c / mu + QI::i();
  CHECK(p.str(two) == "3/2*c^2*mu^-1+i");
  CHECK(ParamPoly().str(two) == "0");
  CHECK(ParamPoly(QI(Rational(-1, 2))).str(two) == "-1/2");
  CHECK((-c).str(two) == "-c");
  CHECK((c - ParamPoly(1)).str(two) == "c-1");
  CHECK((c * c + c).str(two) == "c^2+c");
  CHECK((c + mu).str(two) == "c+mu");
  CHECK((QI(Rational(1), Rational(2)) * c).str(two) == "(1+2i)*c");
  CHECK((QI::i() * c * mu - QI::i()).str(two) == "i*c*mu-i");
  CHECK((ParamPoly(QI(Rational(0), Rational(-3, 4))) * mu.pow(2)).str(two) == "-3/4i*mu^2");
  CHECK((c - ParamPoly(QI(Rational(1), Rational(1)))).str(two) == "c-1-i");
  CHECK(g.str(space) == "g");
  CHECK_THROWS(g.str(two), std::invalid_argument);
}

}  // namespace

int main() {
  arithmetic();
  laurent();
  division();
  evaluate_and_substitute();
  conjugate();
  term_order();
  text();
  return exact_test::finish("exact_param_poly");
}
