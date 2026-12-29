// plan::BlockUnits on every block of small levels of every model (one block per conjugate pair): the images of every
// content reach the characters' count (mult(lambda, V_n) times lambda's multiplicity in R, plus lambda-bar's share for
// the real form) and eight further products do not raise it, so the open contents, the weight bases, the factors'
// functionals, the generators of every census factor (restricted blocks included) and their calibration agree with the
// characters, and the functionals see lambda's part only.
#include <cstdio>
#include <exception>
#include <stdexcept>
#include <string>
#include <vector>

#include "census.h"
#include "plan/casimirs.h"
#include "plan/open_content.h"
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
      {"bfss", "N=2", 4},      {"bfss", "N=2", 6},  {"bfss", "N=3", 4}, {"bfss", "N=3", 6}, {"ym", "N=2,d=3", 4},
      {"bfss_deformed", "N=2,theta=0", 4}, {"sym_qm_d3", "N=2", 4}, {"sym_qm_d4", "N=2", 4}, {"sym_qm_d6", "N=2", 4},
  };
  const modp::Fp f = modp::make_field();
  int failed = 0;
  for (const Case& c : cases) {
    const steps::plan::Output p = plan_of(model_text(c.model), c.model, c.settings, c.level, plan::SymmetryMode::all);
    const plan::Plan pl = plan::decode(p.payload);
    plan::OpenContents open(pl);
    const plan::Casimirs cas(pl);
    plan::UnitsContext ctx(f, pl, cas, 0x756E697473ull);
    {  // every discrete symmetry of the model that acts on units by more than a sign
      const model::Model mdl = model::parse_model(model_text(c.model), std::string(c.model) + ".model", c.model);
      const model::ExpandedModel ex = model::expand(mdl, model::Settings::parse(c.settings), 1);
      ctx.symmetries = plan::unit_symmetries(mdl, ex, pl);
    }
    std::int64_t blocks = 0, units = 0;
    for (const auto& [key, b] : units_test::census(pl)) {
      if (!ctx.representative(b.irrep)) continue;
      try {
        const plan::BlockUnits bu(ctx, open.of(b.irrep), b.irrep);
        if (!bu.extremal())  // lambda's functionals sit at its extremal norm (SlotWeights::irrep_norm), no fallback scan
          throw std::runtime_error("a functional was not found at lambda's extremal norm");
        for (const auto& [counts, mult] : b.contents) {
          (void)mult;
          const plan::UnitBasis u = bu.select(counts, 0x756E697473ull, 8);
          units += static_cast<std::int64_t>(u.members.size());
          bool trivial = true;
          for (const auto& d : b.irrep.dynkin)
            for (int v : d) trivial = trivial && v == 0;
          for (const auto& a : u.actions) {
            // every fixing symmetry: a linear one an involution, an antilinear one of square +-1
            if (a.square == 0) throw std::runtime_error(a.name + " squares to neither +1 nor -1 on the units");
            if (!trivial || !ctx.twisted() || a.name != ctx.twisted()->name || a.plus < 0) continue;
            std::vector<std::int64_t> sign;  // the twisted C's even invariants: (invariants + trace) / 2
            for (const auto& q : ctx.twisted()->factor) sign.push_back(q == exact::QI(-1) ? -1 : 1);
            const std::int64_t trace = ctx.spaces().twisted_invariants(counts, ctx.twisted()->twist, sign);
            if (2 * a.plus != static_cast<std::int64_t>(u.members.size()) + trace)
              throw std::runtime_error("C-even units " + std::to_string(a.plus) + " of " + std::to_string(u.members.size()) +
                                       ", characters " + std::to_string((static_cast<std::int64_t>(u.members.size()) + trace) / 2));
          }
        }
        ++blocks;
      } catch (const std::exception& e) {
        ++failed;
        std::fprintf(stderr, "%s %s L%d block %s: %s\n", c.model, c.settings, c.level, key.c_str(), e.what());
      }
    }
    std::printf("%s %s L%d: %lld blocks, %lld units\n", c.model, c.settings, c.level, static_cast<long long>(blocks),
                static_cast<long long>(units));
  }
  if (failed) {
    std::fprintf(stderr, "units: %d block(s) failed\n", failed);
    return 1;
  }
  std::printf("units: all checks passed\n");
  return 0;
}
