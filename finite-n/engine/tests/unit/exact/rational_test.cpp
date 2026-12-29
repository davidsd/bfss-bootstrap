// Unit tests for exact::Rational (docs/FILE_FORMATS.md §1).
#include <algorithm>
#include <climits>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "check.h"
#include "exact/rational.h"

using mqm::exact::Rational;

namespace {

void parse_and_str() {
  // Canonical text reads back to itself.
  const char* canonical[] = {"0", "1", "-1", "7", "3/4", "-3/4", "1/1000000007", "-22/7",
                             "123456789012345678901234567890", "-98765432109876543210987654321/2",
                             "9223372036854775807", "-9223372036854775808", "18446744073709551616",
                             "1/340282366920938463463374607431768211456"};
  for (const char* text : canonical) {
    const Rational r = Rational::parse(text);
    CHECK(r.str() == text);
    CHECK(Rational::parse(r.str()) == r);
  }
  // Non-canonical input is accepted and canonicalised.
  CHECK(Rational::parse("2/4").str() == "1/2");
  CHECK(Rational::parse("-6/4").str() == "-3/2");
  CHECK(Rational::parse("6/3").str() == "2");
  CHECK(Rational::parse("0/5").str() == "0");
  CHECK(Rational::parse("-0").str() == "0");
  CHECK(Rational::parse("007").str() == "7");
  CHECK(Rational::parse("-0010/0004").str() == "-5/2");
  CHECK(Rational::parse("100000000000000000000/300000000000000000000").str() == "1/3");
  // Every rejected input of docs/FILE_FORMATS.md §1: decimals, exponents, zero denominators, spaces, '+'.
  const char* rejected[] = {"",     "-",     "1.5",  "0.5",  ".5",   "5.",    "1e3",   "1E3",  "1/0",
                            "0/0",  "-1/0",  "1/00", " 1",   "1 ",   "1 /2",  "1/ 2",  "1/2 ", "+1",
                            "+1/2", "1/+2",  "1/-2", "--1",  "- 1",  "1//2",  "1/2/3", "/2",   "1/",
                            "abc",  "0x10",  "1,5",  "1_000", "\t1", "1\n",   "inf",   "nan",  "1.0/2"};
  for (const char* text : rejected) CHECK_THROWS(Rational::parse(text), std::invalid_argument);
  CHECK_THROWS(Rational::parse(std::string("1\0", 2)), std::invalid_argument);
}

void canonical_forms() {
  CHECK(Rational(2, 4) == Rational(1, 2));
  CHECK(Rational(1, -2).str() == "-1/2");
  CHECK(Rational(-1, -2).str() == "1/2");
  CHECK(Rational(0, -5).str() == "0");
  CHECK(Rational(LONG_MIN, 1).str() == "-9223372036854775808");
  CHECK(Rational(LONG_MIN, -1).str() == "9223372036854775808");
  CHECK(Rational(1, LONG_MIN).str() == "-1/9223372036854775808");
  CHECK_THROWS(Rational(1, 0), std::domain_error);
  CHECK(Rational().is_zero());
  CHECK(Rational(1).is_one());
  CHECK(Rational(4, 2).is_integer());
  CHECK(!Rational(1, 2).is_integer());
  CHECK(Rational(-3, 7).sign() == -1);
  CHECK(Rational(0).sign() == 0);
  CHECK(Rational(3, 7).sign() == 1);
  CHECK(Rational(-3, 7).numerator_str() == "-3");
  CHECK(Rational(-3, 7).denominator_str() == "7");
}

std::vector<Rational> samples() {
  std::vector<Rational> out = {Rational(0),     Rational(1),       Rational(-1),
                               Rational(1, 2),  Rational(-7, 3),   Rational(22, 7),
                               Rational::parse("123456789012345678901234567890/7"),
                               Rational::parse("-1/98765432109876543210")};
  std::mt19937_64 rng(12345);
  std::uniform_int_distribution<long> num(-1000000, 1000000), den(1, 1000000);
  for (int k = 0; k < 40; ++k) out.emplace_back(num(rng), den(rng));
  return out;
}

void arithmetic() {
  const std::vector<Rational> xs = samples();
  for (const Rational& a : xs) {
    CHECK(a + Rational(0) == a);
    CHECK(a * Rational(1) == a);
    CHECK(a - a == Rational(0));
    CHECK(-(-a) == a);
    CHECK(a + (-a) == Rational(0));
    if (!a.is_zero()) {
      CHECK(a / a == Rational(1));
      CHECK(a * (Rational(1) / a) == Rational(1));
    }
    CHECK_THROWS(a / Rational(0), std::domain_error);
    for (const Rational& b : xs) {
      CHECK(a + b == b + a);
      CHECK(a * b == b * a);
      CHECK((a + b) - b == a);
      if (!b.is_zero()) CHECK((a / b) * b == a);
      for (std::size_t k = 0; k < 6; ++k) {
        const Rational& c = xs[k];
        CHECK(a * (b + c) == a * b + a * c);
        CHECK((a + b) + c == a + (b + c));
        CHECK((a * b) * c == a * (b * c));
      }
    }
  }
  CHECK(Rational(1, 2) + Rational(1, 3) == Rational(5, 6));
  CHECK(Rational(1, 2) * Rational(2, 3) == Rational(1, 3));
  CHECK(Rational(1, 2) / Rational(3, 4) == Rational(2, 3));
  CHECK(Rational(1, 2) - Rational(3, 4) == Rational(-1, 4));
  Rational acc(1);
  acc += acc;  // aliasing
  CHECK(acc == Rational(2));
  acc *= acc;
  CHECK(acc == Rational(4));
  acc /= acc;
  CHECK(acc == Rational(1));
  acc -= acc;
  CHECK(acc.is_zero());
}

void ordering() {
  std::vector<Rational> sorted = {Rational(-5),   Rational(-1, 2), Rational(-1, 3), Rational(0),
                                  Rational(1, 3), Rational(1, 2),  Rational(1),     Rational::parse("18446744073709551617")};
  std::vector<Rational> shuffled = sorted;
  std::mt19937 rng(7);
  std::shuffle(shuffled.begin(), shuffled.end(), rng);
  std::sort(shuffled.begin(), shuffled.end());
  CHECK(shuffled == sorted);
  for (std::size_t i = 0; i < sorted.size(); ++i) {
    for (std::size_t j = 0; j < sorted.size(); ++j) {
      CHECK((sorted[i] < sorted[j]) == (i < j));
      CHECK((sorted[i] == sorted[j]) == (i == j));
      CHECK(((sorted[i] <=> sorted[j]) == 0) == (i == j));
    }
  }
  CHECK(Rational(2, 4) <= Rational(1, 2));
  CHECK(Rational(2, 4) >= Rational(1, 2));
}

void powers() {
  CHECK(Rational(2, 3).pow(3) == Rational(8, 27));
  CHECK(Rational(2, 3).pow(-2) == Rational(9, 4));
  CHECK(Rational(-2, 3).pow(-3) == Rational(-27, 8));
  CHECK(Rational(5).pow(0) == Rational(1));
  CHECK(Rational(0).pow(0) == Rational(1));
  CHECK(Rational(0).pow(5) == Rational(0));
  CHECK_THROWS(Rational(0).pow(-1), std::domain_error);
  CHECK_THROWS(Rational(0).pow(LONG_MIN), std::domain_error);
  CHECK(Rational(-1).pow(LONG_MIN) == Rational(1));
  CHECK(Rational(-1).pow(LONG_MAX) == Rational(-1));
  CHECK(Rational(1).pow(LONG_MIN) == Rational(1));
  CHECK(Rational(2).pow(64).str() == "18446744073709551616");
  CHECK(Rational(2).pow(-64).str() == "1/18446744073709551616");
  CHECK(Rational(10).pow(40) == Rational::parse("10000000000000000000000000000000000000000"));
}

void huge_values() {
  const Rational two64 = Rational::parse("18446744073709551616");
  CHECK(two64 == Rational(2).pow(64));
  CHECK(two64 - Rational(1) == Rational::parse("18446744073709551615"));
  CHECK(two64 * two64 == Rational(2).pow(128));
  CHECK((two64 * two64).str() == "340282366920938463463374607431768211456");
  const Rational big = Rational::parse("-123456789012345678901234567890123456789/98765432109876543210987654321");
  CHECK(Rational::parse(big.str()) == big);
  CHECK(big.sign() == -1);
  CHECK(!big.is_integer());
  CHECK(big / big == Rational(1));
  CHECK((big + two64) - two64 == big);
  CHECK(big < Rational(-1));
  CHECK(Rational(LONG_MAX) + Rational(1) == Rational::parse("9223372036854775808"));
  CHECK(Rational(LONG_MIN) - Rational(1) == Rational::parse("-9223372036854775809"));
  CHECK(Rational(LONG_MAX) * Rational(LONG_MAX) == Rational::parse("85070591730234615847396907784232501249"));
  // A value parsed from 19 or more digits (the slow path) equals the same value built arithmetically.
  CHECK(Rational::parse("1000000000000000000") == Rational(10).pow(18));
  CHECK(Rational::parse("999999999999999999") == Rational(10).pow(18) - Rational(1));
}

void value_semantics() {
  Rational a = Rational::parse("123456789012345678901234567890/7");
  Rational b = a;
  CHECK(b == a);
  Rational c = std::move(b);
  CHECK(c == a);
  CHECK(b.is_zero());  // NOLINT(bugprone-use-after-move): the moved-from value is zero
  b = c;
  CHECK(b == a);
  Rational d;
  d = std::move(c);
  CHECK(d == a);
  Rational& self = d;
  d = self;
  CHECK(d == a);
  std::vector<Rational> grow;
  for (int k = 0; k < 1000; ++k) grow.push_back(a + Rational(k));
  CHECK(grow[999] == a + Rational(999));
}

}  // namespace

int main() {
  parse_and_str();
  canonical_forms();
  arithmetic();
  ordering();
  powers();
  huge_values();
  value_semantics();
  return exact_test::finish("exact_rational");
}
