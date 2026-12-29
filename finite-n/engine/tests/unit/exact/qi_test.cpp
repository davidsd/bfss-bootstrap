// Unit tests for exact::QI, the Gaussian rationals.
#include <climits>
#include <random>
#include <stdexcept>
#include <vector>

#include "check.h"
#include "exact/qi.h"

using mqm::exact::QI;
using mqm::exact::Rational;

namespace {

std::vector<QI> samples() {
  std::vector<QI> out = {QI(), QI(1), QI(-1), QI::i(), -QI::i(), QI(Rational(1, 2), Rational(-3, 4)),
                         QI(Rational(2), Rational(1)), QI(Rational(0), Rational(5, 3)),
                         QI(Rational::parse("123456789012345678901234567890"), Rational(-1, 7))};
  std::mt19937_64 rng(2024);
  std::uniform_int_distribution<long> num(-50, 50), den(1, 20);
  for (int k = 0; k < 25; ++k) out.emplace_back(Rational(num(rng), den(rng)), Rational(num(rng), den(rng)));
  return out;
}

void field_axioms() {
  const std::vector<QI> xs = samples();
  const QI zero, one(1);
  for (const QI& a : xs) {
    CHECK(a + zero == a);
    CHECK(a * one == a);
    CHECK(a + (-a) == zero);
    CHECK(a - a == zero);
    if (!a.is_zero()) {
      CHECK(a * (one / a) == one);
      CHECK(a / a == one);
    }
    CHECK_THROWS(a / zero, std::domain_error);
    for (const QI& b : xs) {
      CHECK(a + b == b + a);
      CHECK(a * b == b * a);
      if (!b.is_zero()) CHECK((a / b) * b == a);
      for (std::size_t k = 0; k < 8; ++k) {
        const QI& c = xs[k];
        CHECK((a + b) + c == a + (b + c));
        CHECK((a * b) * c == a * (b * c));
        CHECK(a * (b + c) == a * b + a * c);
      }
    }
  }
}

void conjugation() {
  const std::vector<QI> xs = samples();
  for (const QI& a : xs) {
    CHECK(a.conj().conj() == a);
    const QI norm = a * a.conj();
    CHECK(norm.is_real());
    CHECK(norm.re().sign() >= 0);
    CHECK((a + a.conj()).is_real());
    for (const QI& b : xs) {
      CHECK((a * b).conj() == a.conj() * b.conj());
      CHECK((a + b).conj() == a.conj() + b.conj());
    }
  }
  CHECK(QI::i().conj() == -QI::i());
  CHECK(QI(3).conj() == QI(3));
}

void division() {
  const QI a(Rational(1), Rational(2));    // 1 + 2i
  const QI b(Rational(3), Rational(-4));   // 3 - 4i
  CHECK(a / b == QI(Rational(-1, 5), Rational(2, 5)));  // (1+2i)(3+4i)/25 = (-5+10i)/25
  CHECK(QI(1) / QI::i() == -QI::i());
  CHECK(QI(2) / QI(4) == QI(Rational(1, 2)));
  CHECK_THROWS(QI(1) / QI(), std::domain_error);
  QI x = a;
  x /= x;  // aliasing
  CHECK(x.is_one());
}

void products_and_powers() {
  CHECK(QI::i() * QI::i() == QI(-1));
  CHECK(QI::i().pow(2) == QI(-1));
  CHECK(QI::i().pow(4) == QI(1));
  CHECK(QI::i().pow(-1) == -QI::i());
  CHECK(QI::i().pow(LONG_MIN) == QI(1));
  CHECK(QI(Rational(1), Rational(1)).pow(2) == QI(Rational(0), Rational(2)));
  CHECK(QI(Rational(1), Rational(1)).pow(-2) == QI(Rational(0), Rational(-1, 2)));
  CHECK(QI(Rational(1), Rational(1)).pow(8) == QI(16));
  CHECK(QI().pow(0) == QI(1));
  CHECK_THROWS(QI().pow(-1), std::domain_error);
  QI y(Rational(1), Rational(1));
  y *= y;  // aliasing
  CHECK(y == QI(Rational(0), Rational(2)));
  CHECK(QI(1).is_one());
  CHECK(!QI::i().is_one());
  CHECK(!QI::i().is_real());
  CHECK(QI(Rational(5, 2)).is_real());
  CHECK(QI().is_zero());
  CHECK(!QI::i().is_zero());
}

void text() {
  CHECK(QI().str() == "0");
  CHECK(QI(Rational(3, 2)).str() == "3/2");
  CHECK(QI(-7).str() == "-7");
  CHECK(QI::i().str() == "i");
  CHECK((-QI::i()).str() == "-i");
  CHECK(QI(Rational(0), Rational(3, 2)).str() == "3/2i");
  CHECK(QI(Rational(0), Rational(-2)).str() == "-2i");
  CHECK(QI(Rational(1, 2), Rational(-3, 4)).str() == "1/2-3/4i");
  CHECK(QI(Rational(2), Rational(1)).str() == "2+i");
  CHECK(QI(Rational(2), Rational(-1)).str() == "2-i");
  CHECK(QI(Rational(-2), Rational(5)).str() == "-2+5i");
  CHECK(QI(Rational(-1, 3), Rational(-1, 3)).str() == "-1/3-1/3i");
}

}  // namespace

int main() {
  field_axioms();
  conjugation();
  division();
  products_and_powers();
  text();
  return exact_test::finish("exact_qi");
}
