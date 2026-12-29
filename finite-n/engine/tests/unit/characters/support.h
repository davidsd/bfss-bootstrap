#pragma once
// Shared helpers of the characters tests: checks, factor and letter constructors, and the independent reference that
// computes sector characters on the joint torus of the whole group by direct enumeration (no cycle types, no factor
// by factor products, no Klimyk rule).
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <numeric>
#include <vector>

#include "exact/rational.h"
#include "group/characters.h"
#include "group/group.h"

namespace characters_test {

inline int& failures() {
  static int count = 0;
  return count;
}
inline int& checks() {
  static int count = 0;
  return count;
}
inline int finish(const char* name) {
  if (failures() == 0) {
    std::printf("%s: %d checks passed\n", name, checks());
    return EXIT_SUCCESS;
  }
  std::printf("%s: %d of %d checks FAILED\n", name, failures(), checks());
  return EXIT_FAILURE;
}

}  // namespace characters_test

#define CHECK(cond)                                                                \
  do {                                                                             \
    ++characters_test::checks();                                                   \
    if (!(cond)) {                                                                 \
      ++characters_test::failures();                                               \
      std::printf("FAILED %s:%d: %s\n", __FILE__, __LINE__, #cond);                \
    }                                                                              \
  } while (0)

#define CHECK_THROWS(stmt, type)                                                                         \
  do {                                                                                                   \
    ++characters_test::checks();                                                                         \
    bool thrown_ = false;                                                                                \
    try {                                                                                                \
      stmt;                                                                                              \
    } catch (const type&) {                                                                              \
      thrown_ = true;                                                                                    \
    } catch (...) {                                                                                      \
    }                                                                                                    \
    if (!thrown_) {                                                                                      \
      ++characters_test::failures();                                                                     \
      std::printf("FAILED %s:%d: %s does not throw %s\n", __FILE__, __LINE__, #stmt, #type);             \
    }                                                                                                    \
  } while (0)

namespace characters_test {

using mqm::exact::Rational;
using namespace mqm::group;

inline GroupFactor fac(GroupType t, int n, const char* name = "g", Role role = Role::global) {
  return GroupFactor{name, t, n, role};
}

inline LetterRep letter(std::vector<LetterRep::Part> parts, bool fermion) {
  LetterRep l;
  l.parts = std::move(parts);
  l.fermion = fermion;
  return l;
}

inline LetterRep::Part part(int factor, RepKind kind, Rational charge = Rational(0)) {
  LetterRep::Part p;
  p.factor = factor;
  p.kind = kind;
  p.charge = std::move(charge);
  return p;
}

inline std::int64_t binomial(std::int64_t n, std::int64_t k) {
  if (k < 0 || k > n) return 0;
  std::int64_t r = 1;
  for (std::int64_t i = 1; i <= k; ++i) r = r * (n - k + i) / i;
  return r;
}

// The complex dimension of V_n, from binomial coefficients: the product over letters of C(d + n - 1, n) for a boson
// and C(d, n) for a fermion, with d the product of the dimensions of the letter's parts.
inline std::int64_t sector_dimension(const std::vector<GroupFactor>& factors, const std::vector<LetterRep>& letters,
                                     const std::vector<int>& counts) {
  std::int64_t total = 1;
  for (std::size_t l = 0; l < letters.size(); ++l) {
    std::int64_t d = 1;
    for (const auto& p : letters[l].parts) d *= dimension(factors[static_cast<std::size_t>(p.factor)], p.kind);
    total *= letters[l].fermion ? binomial(d, counts[l]) : binomial(d + counts[l] - 1, counts[l]);
  }
  return total;
}

// ---- The joint-torus reference ------------------------------------------------------------------------------------

using Wt = std::vector<std::int64_t>;       // joint weight: per factor, Dynkin labels then scaled abelian coordinates
using Character = std::map<Wt, std::int64_t>;

struct Reference {
  std::vector<GroupFactor> factors;
  std::vector<LetterRep> letters;
  std::vector<int> width;                   // per factor: rank + abelian
  std::vector<int> rank;
  std::vector<std::int64_t> scale;          // per factor: common abelian scale
  std::vector<std::vector<Wt>> basis;       // per letter: the weights of a basis of its representation

  Reference(std::vector<GroupFactor> f, std::vector<LetterRep> l) : factors(std::move(f)), letters(std::move(l)) {
    for (const auto& g : factors) {
      const FactorLie lie = lie_data(g);
      rank.push_back(lie.rank);
      width.push_back(lie.rank + lie.abelian);
      scale.push_back(1);
    }
    for (const auto& let : letters) {
      for (const auto& p : let.parts) {
        const Weights w = weights(factors[static_cast<std::size_t>(p.factor)], p.kind, p.charge);
        auto& s = scale[static_cast<std::size_t>(p.factor)];
        s = std::lcm(s, w.abelian_scale);
      }
    }
    for (const auto& let : letters) {
      // Tensor product of the parts: start with the zero weight of the whole torus.
      Wt zero;
      for (const int w : width) zero.insert(zero.end(), static_cast<std::size_t>(w), 0);
      std::vector<Wt> cur{zero};
      for (const auto& p : let.parts) {
        const std::size_t f = static_cast<std::size_t>(p.factor);
        const Weights w = weights(factors[f], p.kind, p.charge);
        std::size_t offset = 0;
        for (std::size_t g = 0; g < f; ++g) offset += static_cast<std::size_t>(width[g]);
        std::vector<Wt> next;
        for (const Wt& base : cur) {
          for (std::size_t k = 0; k < w.multiplicity.size(); ++k) {
            for (std::int64_t copy = 0; copy < w.multiplicity[k]; ++copy) {
              Wt x = base;
              for (int j = 0; j < w.width; ++j) {
                std::int64_t v = w.coords[k * static_cast<std::size_t>(w.width) + static_cast<std::size_t>(j)];
                if (j >= rank[f]) v *= scale[f] / w.abelian_scale;
                x[offset + static_cast<std::size_t>(j)] += v;
              }
              next.push_back(std::move(x));
            }
          }
        }
        cur = std::move(next);
      }
      basis.push_back(std::move(cur));
    }
  }

  // The character of Sym^n (boson) or Lambda^n (fermion) of the letter, by dynamic programming over its basis weights.
  Character power(std::size_t letter, int n) const {
    std::vector<Character> dp(static_cast<std::size_t>(n) + 1);
    Wt zero;
    for (const int w : width) zero.insert(zero.end(), static_cast<std::size_t>(w), 0);
    dp[0][zero] = 1;
    for (const Wt& b : basis[letter]) {
      for (int k = n; k >= 0; --k) {
        // add j copies of this basis vector to a state with k - j chosen
        Character add;
        const int max_j = letters[letter].fermion ? std::min(1, k) : k;
        for (int j = 1; j <= max_j; ++j) {
          for (const auto& [w, m] : dp[static_cast<std::size_t>(k - j)]) {
            Wt x = w;
            for (std::size_t i = 0; i < x.size(); ++i) x[i] += b[i] * j;
            add[x] += m;
          }
        }
        for (const auto& [w, m] : add) dp[static_cast<std::size_t>(k)][w] += m;
      }
    }
    return dp[static_cast<std::size_t>(n)];
  }

  Character sector(const std::vector<int>& counts) const {
    Wt zero;
    for (const int w : width) zero.insert(zero.end(), static_cast<std::size_t>(w), 0);
    Character cur{{zero, 1}};
    for (std::size_t l = 0; l < letters.size(); ++l) {
      if (counts[l] == 0) continue;
      const Character p = power(l, counts[l]);
      Character next;
      for (const auto& [a, ma] : cur) {
        for (const auto& [b, mb] : p) {
          Wt x = a;
          for (std::size_t i = 0; i < x.size(); ++i) x[i] += b[i];
          next[x] += ma * mb;
        }
      }
      cur = std::move(next);
    }
    return cur;
  }

  // The Weyl group of one factor as (rho - w rho, sign), from the Cartan matrix, by reflecting rho.
  std::vector<std::pair<std::vector<int>, int>> weyl(std::size_t f) const {
    const FactorLie lie = lie_data(factors[f]);
    const int r = lie.rank;
    std::vector<std::pair<std::vector<int>, int>> out;
    std::map<std::vector<int>, int> seen;
    std::vector<int> rho(static_cast<std::size_t>(r), 1);
    seen[rho] = 1;
    std::vector<std::vector<int>> frontier{rho};
    while (!frontier.empty()) {
      std::vector<std::vector<int>> next;
      for (const auto& mu : frontier) {
        for (int i = 0; i < r; ++i) {
          std::vector<int> s = mu;
          for (int j = 0; j < r; ++j) s[static_cast<std::size_t>(j)] -= mu[static_cast<std::size_t>(i)] * lie.cartan[static_cast<std::size_t>(i * r + j)];
          if (seen.count(s) == 0) {
            seen[s] = -seen[mu];
            next.push_back(s);
          }
        }
      }
      frontier = std::move(next);
    }
    for (const auto& [wr, sign] : seen) {
      std::vector<int> shift(static_cast<std::size_t>(r));
      for (int j = 0; j < r; ++j) shift[static_cast<std::size_t>(j)] = 1 - wr[static_cast<std::size_t>(j)];
      out.emplace_back(shift, sign);
    }
    return out;
  }

  // The multiplicity of lambda in a character: the alternating sum over the Weyl group of the whole group.
  std::int64_t multiplicity(const Character& ch, const Irrep& lambda) const {
    std::vector<std::vector<std::pair<std::vector<int>, int>>> groups;
    for (std::size_t f = 0; f < factors.size(); ++f) groups.push_back(weyl(f));
    // The joint weight of lambda.
    Wt base;
    for (std::size_t f = 0; f < factors.size(); ++f) {
      for (const int a : lambda.dynkin[f]) base.push_back(a);
      for (const Rational& q : lambda.charge[f]) {
        const Rational v = q * Rational(scale[f]);
        base.push_back(std::stoll(v.numerator_str()));
      }
    }
    std::int64_t total = 0;
    std::vector<std::size_t> pick(factors.size(), 0);
    while (true) {
      Wt w = base;
      int sign = 1;
      std::size_t offset = 0;
      for (std::size_t f = 0; f < factors.size(); ++f) {
        const auto& [shift, s] = groups[f][pick[f]];
        for (int j = 0; j < rank[f]; ++j) w[offset + static_cast<std::size_t>(j)] += shift[static_cast<std::size_t>(j)];
        sign *= s;
        offset += static_cast<std::size_t>(width[f]);
      }
      const auto it = ch.find(w);
      if (it != ch.end()) total += sign * it->second;
      std::size_t f = 0;
      while (f < factors.size()) {
        if (++pick[f] < groups[f].size()) break;
        pick[f] = 0;
        ++f;
      }
      if (f == factors.size()) break;
    }
    return total;
  }
};

inline Irrep trivial_irrep(const std::vector<GroupFactor>& group) {
  Irrep ir;
  for (const auto& g : group) {
    const FactorLie lie = lie_data(g);
    ir.dynkin.emplace_back(static_cast<std::size_t>(lie.rank), 0);
    ir.charge.emplace_back(static_cast<std::size_t>(lie.abelian), Rational(0));
  }
  return ir;
}

// All count vectors with each entry in 0..max and total at most `total`.
inline void all_counts(std::size_t letters, int max, int total, std::vector<std::vector<int>>& out, std::vector<int> cur = {}) {
  if (cur.size() == letters) {
    out.push_back(cur);
    return;
  }
  int used = 0;
  for (const int c : cur) used += c;
  for (int c = 0; c <= max && used + c <= total; ++c) {
    cur.push_back(c);
    all_counts(letters, max, total, out, cur);
    cur.pop_back();
  }
}

}  // namespace characters_test
