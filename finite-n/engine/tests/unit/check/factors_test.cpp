// The checks see every factor kind of the expansion (docs/MODEL_FORMAT.md §4, §10): letters, declared tensors (explicit
// components and closed forms), traces, open lines, operator references, Dual and Commutant. For each, a model that
// uses it passes, and a change inside that factor kind makes a check fail.
#include "check.h"

using namespace mqm;
using namespace mqm::check_test;

namespace {

// Two complex fundamental bosons with their momenta: an isotropic oscillator written with open lines. With
// [Phi_i, P_j] = delta_ij, J = - P_i Phi_i + Phib_i Pb_i gives [J, Phi_k] = Phi_k by hand, and J commutes with H.
const char* const kLines = R"(model iso
group gauge : SU(2) role=gauge
rep F = gauge.fundamental
rep Fb = gauge.antifundamental
letter Phi : boson complex rep=(F) weight=1 dagger=+1 conjugate=Phib
letter Phib : boson complex rep=(Fb) weight=1 dagger=+1 conjugate=Phi
letter P : boson complex rep=(Fb) weight=1 dagger=-1 conjugate=Pb
letter Pb : boson complex rep=(F) weight=1 dagger=-1 conjugate=P
bracket Phi P = 1
bracket Phib Pb = 1
operator H even hermitian = - Line(P Pb) + Line(Phib Phi)
operator J even hermitian = - Line(P Phi) + Line(Phib Pb)
operator A[i: F] even none = Phi[i]
hamiltonian H
closure [J, A[i]] = A[i]
closure [J, H] = 0
symmetry gradings solve
symmetry u1 U charges=(Phi:1, Phib:-1, P:-1, Pb:1)
)";

void lines_and_letters() {
  const model::CheckReport r = run(kLines, "iso", "");
  CHECK(r.closure_verified());
  CHECK(ok(r.closure, "closure [J, A[i]]"));
  CHECK(ok(r.closure, "closure [J, H]"));
  CHECK(r.hermiticity_verified());
  CHECK(r.symmetries_certified());
  CHECK(ok(r.symmetries, "u1 U"));
  CHECK(ok(r.symmetries, "gauge factor gauge SU(2)"));
  // A change inside a line: J no longer commutes with H.
  const model::CheckReport bad = run(replaced(kLines, "+ Line(Phib Pb)", "+ 2 Line(Phib Pb)"), "iso", "");
  CHECK(failed(bad.closure, "closure [J, H]"));
}

// A model of the file collection passes; the same model with one change fails the named findings.
void file_and_change(const std::string& file, const std::string& set, const std::string& from, const std::string& to,
                     bool closure_fails, const std::string& symmetry_fails = std::string()) {
  const std::string text = model_text(file);
  CHECK(all_pass(run(text, file, set), file + " " + set));
  const model::CheckReport r = run(replaced(text, from, to), file, set);
  if (closure_fails) CHECK(!r.closure_verified());
  if (!symmetry_fails.empty()) CHECK(failed(r.symmetries, symmetry_fails));
  CHECK(!r.passed());
}

void tensors_traces_dual_references_commutant() {
  // Declared tensors: explicit components (n) and closed forms (Pminus); traces in every operator.
  file_and_change("bfss_deformed", "N=2", "tensor n[I: V] = { [1]: 1 }", "tensor n[I: V] = { [1]: 2 }", true);
  {
    const std::string text = model_text("bfss_deformed");
    const model::CheckReport r = run(replaced(text, "= 1/2 delta[al, be] - 1/2 n[I] Gamma[I](al, be)",
                                              "= 1/2 delta[al, be] - n[I] Gamma[I](al, be)"),
                                     "bfss_deformed", "N=2");
    CHECK(!r.closure_verified());
  }
  // Traces: one quartic term of H changed.
  file_and_change("bfss", "N=2", "- 1/16 Tr(X[I] X[J] X[I] X[J])", "- 1/8 Tr(X[I] X[J] X[I] X[J])", true);
  // Dual: the fermion part of the gauge generators changed; they no longer generate the gauge group.
  file_and_change("bfss", "N=2", "- 1/2 Tr(psi[ga] psi[ga] Dual[a])", "- Tr(psi[ga] psi[ga] Dual[a])", true,
                  "gauge generators G");
  // Operator references: a closure whose right side names the wrong operator.
  {
    const std::string text = model_text("bfss_deformed");
    const model::CheckReport r =
        run(replaced(text, "= -2 Pminus[al, be] Hprime", "= -2 Pminus[al, be] H"), "bfss_deformed", "N=2");
    CHECK(ok(r.closure, "closure {Q[al], Q[be]}"));
    CHECK(failed(r.closure, "closure {Qm[al], Qm[be]}"));
  }
  // Commutant: the R generators with a gamma matrix inserted are no longer symmetries.
  {
    const std::string text = model_text("sym_qm_d6") + "tensor e1[I: V] = { [1]: 1 }\n";
    CHECK(all_pass(run(text, "sym_qm_d6", "N=2"), "sym_qm_d6 with an unused tensor"));
    const model::CheckReport r = run(replaced(text, "Commutant[r](al, be) Tr(psi[al] psi[be])",
                                              "Commutant[r](al, ga) e1[K] Gamma[K](ga, be) Tr(psi[al] psi[be])"),
                                     "sym_qm_d6", "N=2");
    CHECK(failed(r.symmetries, "global generators R"));
    CHECK(r.closure_verified());
  }
}

}  // namespace

int main() {
  lines_and_letters();
  tensors_traces_dual_references_commutant();
  return finish("check_factors");
}
