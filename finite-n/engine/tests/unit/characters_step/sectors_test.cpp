// The selection rule of the characters step (src/steps/characters/characters_step.h) on sectors checked by hand.
//
// SU(2) BFSS, level 4 (weights X 2, Pi 4, psi 3; cutoff 8), --symmetries old: fermion parity, the gradings (none beyond
// parity) and K0 with J = K o dagger. By hand, with Spin(9) vectors I, spinors alpha (16) and SU(2) adjoint indices a:
//   - "" (the constant): 1.
//   - X^2: X^I_a X^I_a is the only invariant of Sym^2(9 x 3): 1. J = (-1)^2 = +1.
//   - Pi^2: the same, 1. J = (+1)^2.
//   - X Pi: X^I_a Pi^I_a is the only invariant: 1, but J = (-1)(+1) = -1, so its moments vanish and it is not listed.
//   - X psi^2: Spin(9) has one invariant in V x S x S (Gamma^I_{alpha beta}, symmetric) and SU(2) one in 3 x 3 x 3 (eps_abc,
//     antisymmetric): their product is antisymmetric in (alpha a) <-> (beta b), as Lambda^2 requires: 1. J = (-1)(+1)^2
//     (-1)^{2 * 1 / 2} = +1.
//   - X^4: (X^I.X^I)^2 and X^I_a X^J_a X^I_b X^J_b: 2. J = +1.
//   - psi^2: the only invariant of S x S is symmetric (S x S contains the singlet once), so is delta_ab: their product is
//     symmetric, which Lambda^2 kills: 0. X^3: eps_abc needs three different vectors contracted with an invariant of
//     Spin(9) in V^3, which has none: 0. Odd fermion numbers: fermion parity.
// Level 9 (cutoff 18) lists 18 sectors whose invariants add up to 79 (the old engine's key count at level 9, which equals
// the sum of the characters there, docs/DESIGN.md §12.1).
#include "support.h"

using namespace mqm;
using namespace mqm::characters_step_test;

namespace {

void level_four_by_hand() {
  const steps::characters::Output out = run(model_text("bfss"), "bfss", "N=2", 4, plan::SymmetryMode::old);
  const std::map<std::string, long> expected = {{"", 1}, {"X:2", 1}, {"Pi:2", 1}, {"X:1,psi:2", 1}, {"X:4", 2}};
  CHECK(counts_of(out) == expected);
  CHECK(out.sectors.size() == 5);
  // Ordered by weight, then label in byte order: "" (0), X:2 (4), then weight 8: "Pi:2" < "X:1,psi:2" < "X:4".
  const std::vector<std::string> order = {"", "X:2", "Pi:2", "X:1,psi:2", "X:4"};
  for (std::size_t i = 0; i < order.size() && i < out.sectors.size(); ++i) CHECK(out.sectors[i].label == order[i]);
  for (const steps::characters::SectorCount& s : out.sectors) {
    CHECK(s.counts.size() == 3);
    CHECK(s.weight == exact::Rational(2 * s.counts[0] + 4 * s.counts[1] + 3 * s.counts[2]));
    CHECK(s.weight <= exact::Rational(8));
  }
  CHECK(out.gate_rows.size() == 5);
  CHECK((out.gate_rows[0] == std::array<std::string, 3>{"characters@", "exact", "1"}));
  CHECK((out.gate_rows[3] == std::array<std::string, 3>{"characters@X:1,psi:2", "exact", "1"}));
  CHECK((out.gate_rows[4] == std::array<std::string, 3>{"characters@X:4", "exact", "2"}));
}

void k0_removes_x_pi() {
  const steps::plan::Output p = plan_of(model_text("bfss"), "bfss", "N=2", 4, plan::SymmetryMode::old);
  const plan::Plan plan = plan::decode(p.payload);
  const plan::PlanSymmetry* k0 = nullptr;
  for (const plan::PlanSymmetry& s : plan.symmetries)
    if (s.name == "K0") k0 = &s;
  CHECK(k0 != nullptr);
  if (k0 == nullptr) return;
  CHECK(k0->applied);
  CHECK(plan.scalar(*k0, {1, 1, 0}) == exact::QI(-1));   // X Pi: J = -1
  CHECK(plan.scalar(*k0, {0, 0, 2}) == exact::QI(-1));   // psi^2: (-1)^{2 * 1 / 2}
  CHECK(plan.scalar(*k0, {3, 0, 0}) == exact::QI(-1));   // X^3
  CHECK(counts_of(characters_of(p.payload)).count("Pi:1,X:1") == 0);

  // Without K0 (Hermiticity alone) the sector X Pi comes back with its one invariant, and nothing else does.
  std::string text = model_text("bfss");
  const std::size_t at = text.find("symmetry antiunitary K0 old");
  CHECK(at != std::string::npos);
  text.erase(at, text.find('\n', at) - at + 1);
  const std::map<std::string, long> without = counts_of(run(text, "bfss", "N=2", 4, plan::SymmetryMode::old));
  const std::map<std::string, long> expected = {{"", 1}, {"X:2", 1}, {"Pi:1,X:1", 1}, {"Pi:2", 1}, {"X:1,psi:2", 1}, {"X:4", 2}};
  CHECK(without == expected);
}

void level_nine() {
  const steps::characters::Output out = run(model_text("bfss"), "bfss", "N=2", 9, plan::SymmetryMode::old);
  long total = 0;
  for (const steps::characters::SectorCount& s : out.sectors) total += s.characters;
  CHECK(out.sectors.size() == 18);
  CHECK(total == 79);
  for (const steps::characters::SectorCount& s : out.sectors) CHECK(s.weight <= exact::Rational(18) && s.characters > 0);
  CHECK(out.gate_rows.size() == out.sectors.size());
  // The weights are non-decreasing, and labels increase within a weight.
  for (std::size_t i = 1; i < out.sectors.size(); ++i) {
    const auto& a = out.sectors[i - 1];
    const auto& b = out.sectors[i];
    CHECK(a.weight < b.weight || (a.weight == b.weight && a.label < b.label));
  }
}

}  // namespace

int main() {
  level_four_by_hand();
  k0_removes_x_pi();
  level_nine();
  return finish("characters_step_sectors");
}
