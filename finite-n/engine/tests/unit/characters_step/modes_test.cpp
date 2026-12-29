// --symmetries old against all, and how the characters step counts each kind of symmetry.
//
// At SU(2), charge conjugation is the scalar +1 per letter (X^T = -sigma_2 X sigma_2, so `X: -transpose` is (-1)(-1)), so it
// removes no sector: --symmetries all lists what --symmetries old lists. At SU(3) theta(M) = -M^T is outer: the step
// counts each sector's C-even invariants, (characters + trace) / 2 by the twisted character, as the sector's keys. The
// old engine certified exactly those (reference/bfss_su3/sectors.tsv, its `keys` column; checked here at level 6).
#include "support.h"

using namespace mqm;
using namespace mqm::characters_step_test;

namespace {

void su2_all_equals_old() {
  for (const int level : {4, 6}) {
    const auto old = counts_of(run(model_text("bfss"), "bfss", "N=2", level, plan::SymmetryMode::old));
    const auto all = counts_of(run(model_text("bfss"), "bfss", "N=2", level, plan::SymmetryMode::all));
    CHECK(old == all);
    CHECK(!old.empty());
  }
}

void su3_conjugation() {
  const auto old = run(model_text("bfss"), "bfss", "N=3", 6, plan::SymmetryMode::old);
  const auto all = run(model_text("bfss"), "bfss", "N=3", 6, plan::SymmetryMode::all);
  CHECK(!old.sectors.empty());
  // the old engine's level-6 sectors: label -> (characters, C-even keys)
  const std::map<std::string, std::pair<long, long>> expected = {
      {"", {1, 1}},          {"X:2", {1, 1}},        {"Pi:2", {1, 1}},          {"X:1,psi:2", {1, 1}},
      {"X:4", {3, 3}},       {"psi:4", {4, 4}},      {"Pi:1,X:1,psi:2", {8, 5}}, {"Pi:2,X:2", {9, 8}},
      {"X:3,psi:2", {11, 8}}, {"X:6", {8, 8}}};
  std::map<std::string, std::pair<long, long>> got;
  long keys = 0;
  for (const steps::characters::SectorCount& s : all.sectors) {
    got[s.label] = {static_cast<long>(s.characters), static_cast<long>(s.keys)};
    keys += static_cast<long>(s.keys);
    CHECK(s.keys == (s.characters + s.trace) / 2);
  }
  CHECK(got == expected);
  CHECK(keys == 40);
  // without C (old) every invariant is a key, and the same sectors carry them
  for (const steps::characters::SectorCount& s : old.sectors) CHECK(s.keys == s.characters);
  CHECK(counts_of(old).size() == got.size());
}

}  // namespace

int main() {
  su2_all_equals_old();
  su3_conjugation();
  return finish("characters_step_modes");
}
