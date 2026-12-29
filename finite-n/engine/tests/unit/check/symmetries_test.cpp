// Every symmetry kind (docs/MODEL_FORMAT.md §6, §10.6, §10.8, §10.10) is certified, and its deliberately wrong version
// is rejected; declarations that are not symmetries fail, also when they preserve the brackets and only H breaks.
#include "check.h"

using namespace mqm;
using namespace mqm::check_test;

namespace {

int count_prefix(const std::vector<model::Finding>& f, const std::string& prefix) {
  int n = 0;
  for (const model::Finding& x : f) n += x.what.compare(0, prefix.size(), prefix) == 0 ? 1 : 0;
  return n;
}

void every_kind_with_its_wrong_version() {
  // Fermion parity, solved gradings, an antiunitary with identity maps, charge conjugation (transpose), an explicit
  // grading, the global and gauge factors, gauge generators by commutators.
  const std::string text = model_text("bfss") + "symmetry grading g1 signs=(psi:-1)\n";
  const model::CheckReport r = run(text, "bfss", "N=2");
  CHECK(all_pass(r, "bfss with an explicit grading"));
  for (const char* what : {"fermion parity", "gradings solved", "antiunitary K0", "charge conjugation", "grading g1",
                           "global factor spin Spin(9)", "gauge factor gauge SU(2)", "gauge generators G"}) {
    CHECK(ok(r.symmetries, what));
  }
  for (const char* what : {"wrong fermion parity", "wrong solved grading", "wrong antiunitary K0", "wrong charge conjugation",
                           "wrong grading g1"}) {
    const model::Finding* f = find(r.symmetries, what);
    CHECK(f != nullptr && f->ok && contains(f->detail, "rejected:"));
  }
  CHECK(count_prefix(r.symmetries, "wrong ") == 5);   // one per symmetry statement
  // A global factor broken by a fixed tensor to its certified subalgebra Spin(8).
  const model::CheckReport d = run(model_text("bfss_deformed"), "bfss_deformed", "N=2");
  const model::Finding* spin8 = find(d.symmetries, "global factor spin Spin(9)");
  CHECK(spin8 != nullptr && spin8->ok && contains(spin8->detail, "dimension 28 of 36"));
  // Global generators named by an operator (the R-symmetry written with Commutant).
  const model::CheckReport q = run(model_text("sym_qm_d6"), "sym_qm_d6", "N=2");
  CHECK(ok(q.symmetries, "global generators R"));
}

void declarations_that_are_not_symmetries() {
  const std::string bfss = model_text("bfss");
  // A grading that preserves the brackets (X and Pi together) but makes the Yukawa term odd.
  {
    const model::CheckReport r = run(bfss + "symmetry grading bad signs=(X:-1, Pi:-1)\n", "bfss", "N=2");
    const model::Finding* f = find(r.symmetries, "grading bad");
    CHECK(f != nullptr && !f->ok && contains(f->detail, "H is not mapped to itself"));
    CHECK(!r.symmetries_certified());
  }
  // An antiunitary that preserves the brackets but conjugates the imaginary Yukawa coefficients.
  {
    const model::CheckReport r = run(replaced(bfss, "{ X: -1 * delta(V), Pi: -1 * delta(V), psi: +1 * identity(S) }",
                                              "{ X: +1 * delta(V), Pi: +1 * delta(V), psi: +1 * identity(S) }"),
                                     "bfss", "N=2");
    const model::Finding* f = find(r.symmetries, "antiunitary K0");
    CHECK(f != nullptr && !f->ok && contains(f->detail, "H is not mapped to itself"));
  }
  // A gauge factor broken by a fixed tensor fails; a broken global factor gives its exact subalgebra (here none).
  const char* const broken = R"(model gb
group rot : SO(2) role=global
group gauge : SO(3) role=gauge
rep V = rot.vector
rep A = gauge.vector
tensor e1[a: A] = { [1]: 1 }
tensor n1[I: V] = { [1]: 1 }
letter X : boson real rep=(V, A) weight=2 dagger=+1
letter Pi : boson real rep=(V, A) weight=4 dagger=-1
bracket X Pi = 1
operator H even hermitian = - 1/2 Pi[I, a] Pi[I, a] + 1/2 X[I, a] X[I, a] + e1[a] e1[b] n1[I] n1[J] X[I, a] X[J, b]
hamiltonian H
)";
  const model::CheckReport g = run(broken, "gb", "");
  const model::Finding* gauge = find(g.symmetries, "gauge factor gauge SO(3)");
  CHECK(gauge != nullptr && !gauge->ok && contains(gauge->detail, "is not annihilated"));
  const model::Finding* rot = find(g.symmetries, "global factor rot SO(2)");
  CHECK(rot != nullptr && rot->ok && contains(rot->detail, "dimension 0 of 1"));
  // Without the breaking term both factors are certified whole.
  const model::CheckReport whole =
      run(replaced(broken, " + e1[a] e1[b] n1[I] n1[J] X[I, a] X[J, b]", ""), "gb", "");
  CHECK(ok(whole.symmetries, "global factor rot SO(2)"));
  CHECK(ok(whole.symmetries, "gauge factor gauge SO(3)"));
}

void gate_rows_and_text() {
  const model::CheckReport r = run(model_text("sym_qm_d3"), "sym_qm_d3", "N=2");
  const auto rows = r.gate_rows();
  CHECK(rows.size() == 4);
  CHECK(rows[0][0] == "check@closure" && rows[0][1] == "exact" && rows[0][2] == "verified");
  CHECK(rows[1][0] == "check@hermiticity" && rows[1][1] == "exact" && rows[1][2] == "verified");
  CHECK(rows[2][0] == "check@symmetries" && rows[2][1] == "exact" && rows[2][2] == "certified");
  CHECK(rows[3][0] == "check@symmetry_audit" && rows[3][1] == "exact" && rows[3][2] == "complete");
  const std::string text = r.text();
  CHECK(contains(text, "closure: ok: closure {Q[al], Q[be]}"));
  CHECK(contains(text, "symmetry_audit: ok: complete"));
  CHECK(!contains(text, "FAILED"));
  // A failed symmetry gives the failed row.
  const model::CheckReport bad =
      run(model_text("sym_qm_d3") + "symmetry grading bad signs=(X:-1, Pi:-1)\n", "sym_qm_d3", "N=2");
  CHECK(bad.gate_rows()[2][2] == "failed");
  CHECK(contains(bad.text(), "symmetries: FAILED: grading bad"));
}

}  // namespace

int main() {
  every_kind_with_its_wrong_version();
  declarations_that_are_not_symmetries();
  gate_rows_and_text();
  return finish("check_symmetries");
}
