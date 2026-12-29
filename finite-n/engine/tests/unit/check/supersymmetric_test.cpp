// The checks on supersymmetric quantum mechanics with two real fermions, whose closure is verified by hand.
//
// With [x, p] = 1 (p = -i p_phys), {psi_a, psi_b} = delta_ab and W = g x^2, the supercharges
//   Q_a = i p psi_a + W eps_ab psi_b      (Q_1 = p_phys psi_1 + W psi_2, Q_2 = p_phys psi_2 - W psi_1)
// give Q_1^2 = Q_2^2 = (p_phys^2 + W^2)/2 + [p_phys, W] psi_1 psi_2 = H and {Q_1, Q_2} = 0, with
//   H = - 1/2 p p + 1/2 g^2 x^4 - 2 i g x psi_1 psi_2 = - 1/2 p p + 1/2 g^2 x x x x - i g x eps_cd psi_c psi_d,
// so {Q_a, Q_b} = 2 delta_ab H. The fermion rotation SO(2) maps Q into its span and fixes H; nothing else does.
// The right side is written with `one`, a declared copy of delta: expand_expression reads the representation of a free
// index from its use in the expression, and delta alone does not fix it.
#include "check.h"

using namespace mqm;
using namespace mqm::check_test;

namespace {

const char* const kSusy = R"(model susy
parameter g : rational
group rot : SO(2) role=global
rep V = rot.vector
tensor one[a: V, b: V] = delta[a, b]
letter x : boson real rep=() weight=2 dagger=+1
letter p : boson real rep=() weight=4 dagger=-1
letter psi : fermion real rep=(V) weight=3 dagger=+1
bracket x p = 1
bracket psi psi = 1
operator Q[a: V] odd hermitian = i p psi[a] + g x x eps[a, b] psi[b]
operator H even hermitian = - 1/2 p p + 1/2 g^2 x x x x - i g x eps[c, d] psi[c] psi[d]
hamiltonian H
supercharges Q
closure {Q[a], Q[b]} = 2 one[a, b] H
symmetry fermion_parity
symmetry gradings solve
)";

void closure_by_hand() {
  const model::CheckReport r = run(kSusy, "susy", "");
  CHECK(all_pass(r, "the supersymmetric model"));
  const model::Finding* f = find(r.closure, "closure {Q[a], Q[b]}");
  CHECK(f != nullptr && f->ok && contains(f->detail, "3 value(s)"));   // the pairs a <= b of two supercharges
  CHECK(ok(r.closure, "planted"));
  CHECK(ok(r.symmetries, "fermion parity"));
  CHECK(ok(r.symmetries, "wrong fermion parity"));
  CHECK(ok(r.symmetries, "global factor rot SO(2)"));
  CHECK(r.audit.declared_dimension == 1);
  CHECK(r.audit.upper_bound == 1);
  CHECK(r.audit.point.size() == 1 && r.audit.point[0] == exact::Rational(7, 3));
  // The same at a numeric coupling.
  CHECK(all_pass(run(kSusy, "susy", "g=5/2"), "the supersymmetric model at g = 5/2"));
}

void wrong_supercharge_fails() {
  // A Yukawa term twice too large: {Q_a, Q_b} no longer closes on H; the first failing pair is a = b = 1.
  const model::CheckReport r = run(replaced(kSusy, "- i g x eps[c, d]", "- 2 i g x eps[c, d]"), "susy", "");
  CHECK(!r.closure_verified());
  const model::Finding* f = find(r.closure, "closure {Q[a], Q[b]}");
  CHECK(f != nullptr && !f->ok && contains(f->detail, "(a=1, b=1)") && contains(f->detail, "psi[1] psi[2]"));
  // A supercharge with a wrong sign between its terms: {Q_1, Q_2} = 0 fails.
  const model::CheckReport r2 = run(replaced(kSusy, "i p psi[a] + g x x", "i p psi[a] - g x x"), "susy", "");
  CHECK(!r2.closure_verified());
  // A closure with the wrong right side.
  const model::CheckReport r3 = run(replaced(kSusy, "= 2 one[a, b] H", "= one[a, b] H"), "susy", "");
  CHECK(failed(r3.closure, "closure {Q[a], Q[b]}"));
  // Supercharges without a closure relation.
  const model::CheckReport r4 = run(replaced(kSusy, "closure {Q[a], Q[b]} = 2 one[a, b] H\n", ""), "susy", "");
  CHECK(failed(r4.closure, "every pair of supercharge operators"));
  // A supercharge declared even.
  const model::CheckReport r5 = run(replaced(kSusy, "operator Q[a: V] odd", "operator Q[a: V] even"), "susy", "");
  CHECK(failed(r5.closure, "operator parities as declared"));
}

}  // namespace

int main() {
  closure_by_hand();
  wrong_supercharge_fails();
  return finish("check_supersymmetric");
}
