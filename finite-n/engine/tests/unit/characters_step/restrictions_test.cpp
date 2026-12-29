// Block restrictions from the state's subgroup, through the plan to the characters step (docs/DESIGN.md §6.3). A model with
// Spin(9), a vector letter X and a spinor letter psi, and three states: no subgroup, the unit vector n (blocks 1 and 8) and
// the projector P of rank 3 (blocks 3 and 6). By hand, with x = (y, t) the split of a vector:
//   - X^2: |x|^2 alone for no subgroup: 1; with n, |y|^2 and t^2: 2; with P, |a|^2 and |b|^2: 2.
//   - X^3: no cubic invariant of Spin(9), of Spin(3) x Spin(6) (no epsilon on a single vector): 0; with n, t^3 and t |y|^2: 2.
//   - X^4: no subgroup 1; with n, t^4, t^2 |y|^2, |y|^4: 3; with P, |a|^4, |a|^2 |b|^2, |b|^4: 3.
//   - psi^2 (Lambda^2 of the 16): none for Spin(9) (the only invariant of S x S is symmetric); under Spin(3) x Spin(6) =
//     SU(2) x SU(4) the 16 is (2,4) + (2,4bar), and (2,4) x (2,4bar) holds one singlet: 1; under Spin(8), 16 = 8s + 8c with
//     no singlet in Lambda^2: 0.
#include "support.h"

using namespace mqm;
using namespace mqm::characters_step_test;

namespace {

const char* const kBase = R"(model sub
group spin : Spin(9) role=global
rep V = spin.vector
rep S = spin.spinor
letter X : boson real rep=(V) weight=2 dagger=+1
letter Pi : boson real rep=(V) weight=4 dagger=-1
letter psi : fermion real rep=(S) weight=3 dagger=+1
bracket X Pi = 1
bracket Pi X = -1
bracket psi psi = 1
tensor n[I: V] = { [1]: 1 }
tensor P[I: V, J: V] = { [1, 1]: 1, [2, 2]: 1, [3, 3]: 1 }
operator H even hermitian = - 1/2 Pi[I] Pi[I] + 1/2 X[I] X[I]
hamiltonian H
STATE
)";

std::map<std::string, long> counts_with(const std::string& state_body) {
  std::string text = kBase;
  text.replace(text.find("STATE"), 5, "state s {\n" + state_body + "\n}\n");
  return counts_of(run(text, "sub", "", 4, plan::SymmetryMode::old));
}

long count_of(const std::map<std::string, long>& m, const std::string& label) {
  const auto it = m.find(label);
  return it == m.end() ? 0 : it->second;
}

void blocks() {
  const auto none = counts_with("  energy free");
  CHECK(count_of(none, "X:2") == 1 && count_of(none, "X:3") == 0 && count_of(none, "X:4") == 1 && count_of(none, "psi:2") == 0);
  const auto unit = counts_with("  subgroup H = stabilizer(n)");
  CHECK(count_of(unit, "X:2") == 2 && count_of(unit, "X:3") == 2 && count_of(unit, "X:4") == 3 && count_of(unit, "psi:2") == 0);
  const auto projector = counts_with("  subgroup H = stabilizer(P)");
  CHECK(count_of(projector, "X:2") == 2 && count_of(projector, "X:3") == 0 && count_of(projector, "X:4") == 3 &&
        count_of(projector, "psi:2") == 1);
}

}  // namespace

int main() {
  blocks();
  return finish("characters_step_restrictions");
}
