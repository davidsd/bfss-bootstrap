// The symmetry audit (docs/DESIGN.md §5.3): it finds planted undeclared symmetries, with their exact generators, and is
// complete when everything is declared.
#include "check.h"

using namespace mqm;
using namespace mqm::check_test;

namespace {

void declared_models_are_complete() {
  struct Case {
    const char* file;
    const char* set;
    int declared;   // the certified continuous symmetries, counted once
  };
  // Spin(9) + SU(2) = 39; Spin(8) + SU(2) = 31; Spin(5) + SU(2) + SU(2)_R = 16.
  for (const Case& c : {Case{"bfss", "N=2", 39}, Case{"bfss_deformed", "N=2", 31}, Case{"sym_qm_d6", "N=2", 16}}) {
    const model::CheckReport r = run(model_text(c.file), c.file, c.set);
    CHECK(r.audit_complete());
    CHECK(r.audit.declared_dimension == c.declared);
    CHECK(r.audit.upper_bound == c.declared);
    CHECK(r.audit.extra.empty());
  }
}

void undeclared_r_symmetry_is_found() {
  // Without its R generators, the 8-supercharge model has an undeclared SU(2) acting on the fermions only.
  const std::string text = replaced(model_text("sym_qm_d6"), "global_generators R\n", "");
  const model::CheckReport r = run(text, "sym_qm_d6", "N=2");
  CHECK(r.symmetries_certified());
  CHECK(!r.audit_complete());
  CHECK(r.audit.declared_dimension == 13);
  CHECK(r.audit.upper_bound == 16);
  CHECK(r.audit.extra.size() == 3);
  for (const std::string& e : r.audit.extra) {
    CHECK(contains(e, "psi["));
    CHECK(!contains(e, "X[") && !contains(e, "Pi["));
  }
  CHECK(r.gate_rows()[3][2] == "extra:3");
  // The 4-supercharge model without its U(1)_R: one extra.
  const model::CheckReport r4 = run(replaced(model_text("sym_qm_d4"), "global_generators R\n", ""), "sym_qm_d4", "N=2");
  CHECK(r4.audit.extra.size() == 1);
  CHECK(r4.gate_rows()[3][2] == "extra:1");
}

void planted_decoupled_fermions_are_found() {
  // Two fermions that appear nowhere: their rotation is a symmetry nobody declared.
  const std::string text = model_text("sym_qm_d4") +
                           "letter chi1 : fermion real rep=() weight=3 dagger=+1\n"
                           "letter chi2 : fermion real rep=() weight=3 dagger=+1\n"
                           "bracket chi1 chi1 = 1\n"
                           "bracket chi2 chi2 = 1\n";
  const model::CheckReport r = run(text, "sym_qm_d4", "N=2");
  CHECK(r.audit.declared_dimension == 7);
  CHECK(r.audit.extra.size() == 1);
  CHECK(r.audit.extra.size() == 1 && contains(r.audit.extra[0], "chi1 ->") && contains(r.audit.extra[0], "chi2"));
}

void isotropic_oscillator() {
  // Two complex bosons with H = |P|^2 + |Phi|^2: the symmetry is U(4), dimension 16, of which SU(2) x U(1) is declared.
  const char* const text = R"(model iso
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
hamiltonian H
symmetry u1 U charges=(Phi:1, Phib:-1, P:-1, Pb:1)
)";
  const model::CheckReport r = run(text, "iso", "");
  CHECK(r.symmetries_certified());
  CHECK(r.audit.declared_dimension == 4);
  CHECK(r.audit.upper_bound == 16);
  CHECK(r.audit.extra.size() == 12);
}

void audit_point() {
  // The point of the audit: the generic default (7/3 for one parameter), or the one given.
  const model::Model m = model::parse_model(model_text("bfss_deformed"), "bfss_deformed.model", "bfss_deformed");
  const model::CheckReport r = model::check_model(m, model::Settings::parse("N=2"));
  CHECK(r.audit.point.size() == 1 && r.audit.point[0] == exact::Rational(7, 3));
  model::CheckOptions o;
  o.audit_point = {exact::Rational(3)};
  const model::CheckReport r2 = model::check_model(m, model::Settings::parse("N=2"), o);
  CHECK(r2.audit.point == o.audit_point);
  CHECK(r2.audit_complete());
}

}  // namespace

int main() {
  declared_models_are_complete();
  undeclared_r_symmetry_is_found();
  planted_decoupled_fermions_are_found();
  isotropic_oscillator();
  audit_point();
  return finish("check_audit");
}
