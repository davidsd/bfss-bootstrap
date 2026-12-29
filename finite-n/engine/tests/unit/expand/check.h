#pragma once
// Shared helpers of the expansion tests: checks, symbols built by hand, and small model texts.
#include <cstdio>
#include <string>
#include <utility>
#include <vector>

#include "algebra/weyl.h"
#include "exact/param_poly.h"
#include "exact/qi.h"
#include "model/expand.h"
#include "model/parse.h"

namespace mqm::expand_test {

inline int& failures() {
  static int n = 0;
  return n;
}

#define CHECK(cond)                                                                 \
  do {                                                                              \
    if (!(cond)) {                                                                  \
      std::fprintf(stderr, "%s:%d: CHECK failed: %s\n", __FILE__, __LINE__, #cond); \
      ++mqm::expand_test::failures();                                               \
    }                                                                               \
  } while (0)

// Checks that the statement throws the exception type E.
#define CHECK_THROWS(E, stmt)                                                                    \
  do {                                                                                           \
    bool thrown_ = false;                                                                        \
    try {                                                                                        \
      stmt;                                                                                      \
    } catch (const E&) {                                                                         \
      thrown_ = true;                                                                            \
    }                                                                                            \
    if (!thrown_) {                                                                              \
      std::fprintf(stderr, "%s:%d: expected %s from: %s\n", __FILE__, __LINE__, #E, #stmt);      \
      ++mqm::expand_test::failures();                                                            \
    }                                                                                            \
  } while (0)

inline int finish(const char* name) {
  if (failures() == 0) {
    std::printf("%s: all checks passed\n", name);
    return 0;
  }
  std::printf("%s: %d checks failed\n", name, failures());
  return 1;
}

using algebra::Monomial;
using algebra::Symbol;
using exact::ParamPoly;
using exact::QI;
using exact::Rational;

// A monomial from boson components (each listed once per power) and fermion components in the given order; the
// symbol term built by from_terms carries the sign of reordering the fermions.
struct Mono {
  std::vector<std::uint32_t> bosons;
  std::vector<std::uint32_t> fermions;
};

inline std::pair<Monomial, ParamPoly> term(const Mono& m, const ParamPoly& c) {
  Monomial out;
  for (std::uint32_t b : m.bosons) {
    bool found = false;
    for (auto& e : out.bosons) {
      if (e.first == b) {
        ++e.second;
        found = true;
      }
    }
    if (!found) out.bosons.emplace_back(b, 1);
  }
  out.fermions = m.fermions;
  return {out, c};
}

inline Symbol symbol(const std::vector<std::pair<Monomial, ParamPoly>>& terms) { return Symbol::from_terms(terms); }

inline QI q(long n, long d = 1) { return QI(Rational(n, d)); }
inline QI qi(long n, long d = 1) { return QI(Rational(0), Rational(n, d)); }   // i n/d

inline std::string show(const Symbol& s, const algebra::ComponentTable& t, const exact::ParamSpace& space) {
  std::string out;
  for (const auto& [m, c] : s.terms()) {
    out += "  (" + c.str(space) + ")";
    for (const auto& [b, e] : m.bosons) out += " " + t.describe(b) + (e > 1 ? "^" + std::to_string(e) : std::string());
    for (std::uint32_t f : m.fermions) out += " " + t.describe(f);
    out += "\n";
  }
  return out.empty() ? std::string("  0\n") : out;
}

// Checks two symbols for equality, printing both on failure.
#define CHECK_SYM(got, want, table, space)                                                                    \
  do {                                                                                                        \
    const auto& g_ = (got);                                                                                   \
    const auto& w_ = (want);                                                                                  \
    if (!(g_ == w_)) {                                                                                        \
      std::fprintf(stderr, "%s:%d: symbols differ: %s\n  got:\n%s  want:\n%s", __FILE__, __LINE__, #got,      \
                   mqm::expand_test::show(g_, table, space).c_str(), mqm::expand_test::show(w_, table, space).c_str()); \
      ++mqm::expand_test::failures();                                                                         \
    }                                                                                                         \
  } while (0)

inline model::Model parse(const std::string& text, const std::string& name) {
  return model::parse_model(text, name + ".model", name);
}

inline std::uint32_t comp(const model::ExpandedModel& e, const std::string& letter, const std::vector<int>& index) {
  const auto& letters = e.components.letters();
  for (std::size_t i = 0; i < letters.size(); ++i) {
    if (letters[i].name == letter) return e.components.component(static_cast<int>(i), index);
  }
  std::fprintf(stderr, "no letter %s\n", letter.c_str());
  ++failures();
  return 0;
}

inline std::size_t count_terms(const model::ExpandedOperator& o) {
  std::size_t n = 0;
  for (const Symbol& s : o.components) n += s.terms().size();
  return n;
}

}  // namespace mqm::expand_test
