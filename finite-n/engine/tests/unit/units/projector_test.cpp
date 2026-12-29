// plan::OpenProjector on every block of every model at small and medium levels (one block per conjugate pair), per plan
// factor with open letters: on open contents of at most 1500 monomials (all of them read), P^2 = P on every column, the
// trace of P is the dimension of lambda's part of the open letters (lambda-bar's as well in a real form, and the
// irreps no Casimir or Pfaffian separates, which are reported), and D P is self-adjoint for the invariant form (its
// transpose is the conjugate: P built over the conjugate field); on larger ones P^2 = P on 12 columns.
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <functional>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

#include "census.h"
#include "plan/casimirs.h"
#include "plan/open_content.h"
#include "plan/open_projector.h"
#include "plan/units.h"
#include "support.h"

using namespace mqm;
using namespace mqm::characters_step_test;

int main() {
  struct Case {
    const char* model;
    const char* settings;
    int level;
  };
  const std::vector<Case> cases = {
      {"bfss", "N=2", 8},         {"bfss", "N=3", 7}, {"ym", "N=2,d=3", 6},
      {"bfss_deformed", "N=2,theta=0", 6}, {"sym_qm_d3", "N=2", 6}, {"sym_qm_d4", "N=2", 6}, {"sym_qm_d6", "N=2", 6},
  };
  const modp::Fp f = modp::make_field(), g = modp::conjugate(f);
  int failed = 0;
  for (const Case& c : cases) {
    if (const char* only = std::getenv("MQM_PROJECTOR_ONLY"); only && std::string(c.model) + " " + c.settings != only) continue;
    const steps::plan::Output p = plan_of(model_text(c.model), c.model, c.settings, c.level, plan::SymmetryMode::all);
    const plan::Plan pl = plan::decode(p.payload);
    plan::OpenContents open(pl);
    const plan::Casimirs cas(pl);
    plan::UnitsContext ctx(f, pl, cas, 0x756E697473ull);
    int built = 0, full = 0, identity = 0, unseparated = 0;
    std::set<std::string> seen;
    for (const auto& [key, b] : units_test::census(pl)) {
      if (!ctx.representative(b.irrep)) continue;
      plan::OpenContent R;
      bool real_form = false;
      try {
        R = open.of(b.irrep);
        real_form = plan::BlockUnits(ctx, R, b.irrep).real_form();
      } catch (const std::exception& e) {
        std::printf("%s %s L%d %s: no block (%s)\n", c.model, c.settings, c.level, key.c_str(), e.what());
        ++failed;
        continue;
      }
      std::map<int, std::vector<plan::OpenLetter>> by_factor;
      for (const auto& l : R.letters) by_factor[l.part.factor].push_back(l);
      for (const auto& [factor, letters] : by_factor) {
        std::string pkey = std::to_string(factor) + (real_form ? "r" : "c");
        for (const auto& l : letters) pkey += "|" + std::to_string(static_cast<int>(l.part.kind)) + std::to_string(l.count) + (l.fermion ? "f" : "b");
        for (std::size_t cc = 0; cc < cas.census().size(); ++cc)
          if (cas.parent(cc) == factor)
            for (int v : b.irrep.dynkin[cc]) pkey += " " + std::to_string(v);
        if (!seen.insert(pkey).second) continue;
        ++built;
        plan::OpenProjector P(f, pl, cas, factor, letters, b.irrep, real_form);
        plan::OpenProjector Pc(g, pl, cas, factor, letters, b.irrep, real_form);
        if (P.identity()) ++identity;
        unseparated += P.unseparated() ? 1 : 0;
        // every monomial of the open letters (per letter: a multiset, or a set for a fermion, of `count` components)
        std::vector<int> dims;
        double total = 1;
        for (std::size_t l = 0; l < letters.size(); ++l) {
          plan::OpenContent one;
          one.letters = letters;
          const plan::Plan aug = plan::augmented_plan(pl, one);
          int d = 1;
          for (int x : plan::letter_dims(aug, static_cast<int>(pl.letters.size() + l))) d *= x;
          dims.push_back(d);
          double n = 1;
          const int k = letters[l].count;
          for (int i = 1; i <= k; ++i) n = n * (letters[l].fermion ? d - k + i : d + i - 1) / i;
          total *= n;
        }
        std::vector<plan::OpenProjector::Open> monos;
        if (total <= 1500) {
          plan::OpenProjector::Open cur(letters.size());
          std::function<void(std::size_t, int, int)> rec = [&](std::size_t l, int from, int left) {
            if (l == letters.size()) {
              monos.push_back(cur);
              return;
            }
            if (left == 0) {
              rec(l + 1, 0, l + 1 < letters.size() ? letters[l + 1].count : 0);
              return;
            }
            for (int x = from; x < dims[l]; ++x) {
              cur[l].push_back(x);
              rec(l, letters[l].fermion ? x + 1 : x, left - 1);
              cur[l].pop_back();
            }
          };
          rec(0, 0, letters[0].count);
          ++full;
        } else {  // 12 columns: the first monomials of each letter
          plan::OpenProjector::Open cur(letters.size());
          for (int t = 0; t < 12; ++t) {
            for (std::size_t l = 0; l < letters.size(); ++l) {
              cur[l].clear();
              for (int i = 0; i < letters[l].count; ++i) cur[l].push_back(letters[l].fermion ? (t + i) % dims[l] : (t + i / 2) % dims[l]);
              std::sort(cur[l].begin(), cur[l].end());
              if (letters[l].fermion) cur[l].erase(std::unique(cur[l].begin(), cur[l].end()), cur[l].end());
            }
            bool ok = true;
            for (std::size_t l = 0; l < letters.size(); ++l) ok = ok && static_cast<int>(cur[l].size()) == letters[l].count;
            if (ok) monos.push_back(cur);
          }
        }
        std::uint64_t trace = 0;
        std::string why;
        for (const auto& beta : monos) {
          const auto col = P.column(beta);
          // P^2 = P: sum_gamma P(gamma, beta) P e_gamma
          std::map<plan::OpenProjector::Open, std::uint64_t> sq;
          for (const auto& [gamma, x] : *col) {
            if (gamma == beta) trace = f.add(trace, x);
            for (const auto& [a, y] : *P.column(gamma)) {
              auto& s = sq[a];
              s = f.add(s, f.mul(x, y));
            }
          }
          std::map<plan::OpenProjector::Open, std::uint64_t> one(col->begin(), col->end());
          for (auto it = sq.begin(); it != sq.end();) it = it->second ? std::next(it) : sq.erase(it);
          if (sq != one && why.empty()) why = "P^2 != P";
          // D P self-adjoint: D_a P(a, beta) = D_beta conj(P)(beta, a)
          if (total <= 1500 && why.empty())
            for (const auto& [a, x] : *col) {
              std::uint64_t back = 0;
              for (const auto& [b2, y] : *Pc.column(a))
                if (b2 == beta) back = y;
              if (f.mul(P.weight(a), x) != f.mul(P.weight(beta), back)) {
                why = "D P not self-adjoint";
                break;
              }
            }
        }
        if (total <= 1500 && why.empty()) {
          // lambda's part: mult x dim on the factor's census factors (lambda-bar's too in a real form)
          std::vector<group::LetterRep> reps;
          plan::OpenContent one;
          one.letters = letters;
          const plan::Plan aug = plan::augmented_plan(pl, one);
          for (const auto& l : aug.letters) reps.push_back(l.rep);
          group::SectorSpaces spaces(aug.factors, reps, aug.restrictions);
          std::vector<int> all(aug.letters.size(), 0);
          for (std::size_t l = 0; l < letters.size(); ++l) all[pl.letters.size() + l] = letters[l].count;
          const group::Irrep bar = plan::conjugate(cas.census(), b.irrep);
          std::int64_t expect = 0;
          for (const auto& [sigma, mult] : spaces.decompose(all)) {
            bool is_l = true, is_b = true;
            for (std::size_t cc = 0; cc < cas.census().size(); ++cc) {
              if (cas.parent(cc) != factor) continue;
              is_l = is_l && sigma.dynkin[cc] == b.irrep.dynkin[cc];
              is_b = is_b && sigma.dynkin[cc] == bar.dynkin[cc];
            }
            if (is_l || (real_form && is_b)) {
              std::int64_t dim = 1;
              for (std::size_t cc = 0; cc < cas.census().size(); ++cc)
                if (cas.parent(cc) == factor) dim *= group::irrep_dimension(cas.census()[cc], sigma.dynkin[cc]);
              expect += mult * dim;
            }
          }
          if (trace != f.from_int(expect) && !P.unseparated())
            why = "trace " + std::to_string(trace) + " != " + std::to_string(expect);
        }
        if (!why.empty()) {
          std::printf("%s %s L%d %s factor %d (%s): %s\n", c.model, c.settings, c.level, key.c_str(), factor, pkey.c_str(), why.c_str());
          ++failed;
        }
      }
    }
    std::printf("%s %s L%d: %d projectors (%d read whole, %d identity, %d with irreps left unseparated)\n", c.model,
                c.settings, c.level, built, full, identity, unseparated);
  }
  if (failed) std::printf("%d FAILED\n", failed);
  return failed ? 1 : 0;
}
