// The state's subgroup (docs/DESIGN.md §6.3): block restrictions of the global Spin(d) factor from the common eigenspaces
// of the fixed tensors. A projector of rank k gives the blocks k and d - k, a unit vector gives 1 and d - 1, two tensors
// refine each other when they commute, and a tensor must be invariant under the rotations of every block.
#include "support.h"

using namespace mqm;
using namespace mqm::plan_test;

namespace {

// A model with one global Spin(9) and the tensors the tests name; STATE is replaced by a state block.
const char* const kBase = R"(model sub
group spin : Spin(9) role=global
rep V = spin.vector
letter X : boson real rep=(V) weight=2 dagger=+1
letter Pi : boson real rep=(V) weight=4 dagger=-1
bracket X Pi = 1
bracket Pi X = -1
tensor n[I: V] = { [1]: 1 }
tensor P[I: V, J: V] = { [1, 1]: 1, [2, 2]: 1, [3, 3]: 1 }
tensor Q2[I: V, J: V] = { [4, 4]: 1, [5, 5]: 1, [6, 6]: 1, [7, 7]: 1, [8, 8]: 1, [9, 9]: 1 }
tensor R[I: V, J: V] = { [1, 1]: 1, [2, 2]: 1, [3, 3]: -1, [4, 4]: -1, [5, 5]: 1, [6, 6]: 1, [7, 7]: 1, [8, 8]: 1, [9, 9]: 1 }
tensor E[I: V, J: V, K: V] = { [1, 2, 3]: 1, [2, 3, 1]: 1, [3, 1, 2]: 1, [1, 3, 2]: -1, [3, 2, 1]: -1, [2, 1, 3]: -1 }
tensor E4[I: V, J: V, K: V] = { [4, 5, 6]: 1, [5, 6, 4]: 1, [6, 4, 5]: 1, [4, 6, 5]: -1, [6, 5, 4]: -1, [5, 4, 6]: -1 }
tensor m[I: V] = { [3]: 1, [4]: 1 }
tensor Q5[I: V, J: V] = { [4, 4]: 1, [5, 5]: 1 }
tensor a1[I: V, J: V] = { [1, 1]: 1 }
tensor a2[I: V, J: V] = { [2, 2]: 1 }
operator H even hermitian = - 1/2 Pi[I] Pi[I] + 1/2 X[I] X[I]
hamiltonian H
STATE
)";

std::vector<group::Restriction> blocks_of(const std::string& clause) {
  std::string text = kBase;
  text.replace(text.find("STATE"), 5, "state s {\n  subgroup H = stabilizer(" + clause + ")\n}\n");
  return make(text, "sub", "", 2, plan::SymmetryMode::old).restrictions;
}

void projector_and_vector() {
  // P = diag(1,1,1,0,...,0): rank 3, blocks 3 and 6 (ascending).
  const std::vector<group::Restriction> p = blocks_of("P");
  CHECK(p.size() == 1 && p[0].factor == 0 && p[0].blocks == std::vector<int>({3, 6}));
  // The unit vector n = e_1: blocks 1 and 8.
  const std::vector<group::Restriction> n = blocks_of("n");
  CHECK(n.size() == 1 && n[0].factor == 0 && n[0].blocks == std::vector<int>({1, 8}));
  // A symmetric matrix with eigenvalues +1 (rank 7) and -1 (rank 2): blocks 2 and 7.
  const std::vector<group::Restriction> r = blocks_of("R");
  CHECK(r.size() == 1 && r[0].blocks == std::vector<int>({2, 7}));
  // P with the alternating tensor on its block: still 3 and 6, and E is invariant under SO(3) x SO(6).
  const std::vector<group::Restriction> pe = blocks_of("P, E");
  CHECK(pe.size() == 1 && pe[0].blocks == std::vector<int>({3, 6}));
  // E alone splits the vector by its Gram matrix, 2 on indices 1 to 3 and 0 elsewhere: blocks 3 and 6 again.
  CHECK(blocks_of("E")[0].blocks == std::vector<int>({3, 6}));
  // Commuting tensors refine each other: P (indices 1 to 3) and Q2 (4 to 9) are complementary, so they give 3 and 6.
  CHECK(blocks_of("P, Q2")[0].blocks == std::vector<int>({3, 6}));
  // P (indices 1 to 3) and Q5 (4, 5) give the common eigenspaces of dimensions 3, 2 and 4, with one odd block.
  CHECK(blocks_of("P, Q5")[0].blocks == std::vector<int>({2, 3, 4}));
}

void invalid_subgroups_are_rejected() {
  // Three odd blocks (1, 1 and 7) do not keep the rank of Spin(9).
  CHECK_THROWS(blocks_of("a1, a2"), model::ModelError);
  // A vector that is not an eigenvector of P: the tensors do not commute, so there is no common eigenspace split.
  CHECK_THROWS(blocks_of("P, m"), model::ModelError);
  // E4 lives on indices 4 to 6 but P splits 3 and 6: E4 is not invariant under the rotations of the 6-block.
  CHECK_THROWS(blocks_of("P, E4"), model::ModelError);
  // No subgroup clause: no restriction.
  std::string text = kBase;
  text.replace(text.find("STATE"), 5, "state s {\n  energy free\n}\n");
  CHECK(make(text, "sub", "", 2, plan::SymmetryMode::old).restrictions.empty());
}

void model_files() {
  // The deformed BFSS: stabilizer(n), Spin(8) of Spin(9); BFSS: none.
  const plan::Plan deformed = make(model_text("bfss_deformed"), "bfss_deformed", "N=2", 4, plan::SymmetryMode::old);
  CHECK(deformed.restrictions.size() == 1 && deformed.restrictions[0].blocks == std::vector<int>({1, 8}));
  CHECK(make(model_text("bfss"), "bfss", "N=2", 4, plan::SymmetryMode::old).restrictions.empty());
}

}  // namespace

int main() {
  projector_and_vector();
  invalid_subgroups_are_rejected();
  model_files();
  return finish("plan_subgroup");
}
