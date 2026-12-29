// The symmetries of the plan (docs/DESIGN.md §5.4, §5.5; src/plan/plan.h), checked by hand on the model files.
//
// Hand derivations used below:
//   - K0 on BFSS acts on a real letter L as the scalar k_L d_L (its coefficient times the dagger sign) on the sector, and
//     J = K o dagger reverses fermions: X: (-1)(+1) = -1, Pi: (-1)(-1) = +1, psi: (+1)(+1) = +1. So J on X Pi is -1, on X X
//     it is +1, and on psi psi it is (+1)^2 (-1)^{2 * 1 / 2} = -1.
//   - The transpose of the SU(2) adjoint is minus a gauge rotation, X^T = -sigma_2 X sigma_2, so `L: -transpose` is the
//     scalar (-1)(-1) = +1 per letter at N = 2; at N = 3 it is not a number.
//   - Fermion parity is -1 on each fermion.
#include "support.h"

using namespace mqm;
using namespace mqm::plan_test;

namespace {

void bfss_su2() {
  const plan::Plan old = make(model_text("bfss"), "bfss", "N=2", 4, plan::SymmetryMode::old);
  CHECK(old.symmetries.size() == 3);   // fermion parity, K0, charge conjugation (no gradings: see plan_gradings)
  const plan::PlanSymmetry* parity = symmetry(old, "fermion_parity");
  const plan::PlanSymmetry* k0 = symmetry(old, "K0");
  const plan::PlanSymmetry* c = symmetry(old, "charge_conjugation");
  CHECK(parity != nullptr && k0 != nullptr && c != nullptr);
  if (parity == nullptr || k0 == nullptr || c == nullptr) return;
  CHECK(old.symmetries[0].name == "fermion_parity");
  CHECK(parity->applied && parity->action == plan::SectorAction::scalar);
  CHECK(k0->applied && k0->action == plan::SectorAction::scalar && k0->reverses_fermions);
  CHECK(!c->applied);   // not marked old
  CHECK(c->action == plan::SectorAction::scalar && !c->reverses_fermions);
  CHECK(c->reason.find("old") != std::string::npos);

  const int x = letter_index(old, "X"), pi = letter_index(old, "Pi"), psi = letter_index(old, "psi");
  CHECK(x == 0 && pi == 1 && psi == 2);
  CHECK(k0->factor[static_cast<std::size_t>(x)] == exact::QI(-1));
  CHECK(k0->factor[static_cast<std::size_t>(pi)] == exact::QI(1));
  CHECK(k0->factor[static_cast<std::size_t>(psi)] == exact::QI(1));
  for (const exact::QI& f : c->factor) CHECK(f == exact::QI(1));
  CHECK(old.scalar(*k0, content(old, {{"X", 1}, {"Pi", 1}})) == exact::QI(-1));
  CHECK(old.scalar(*k0, content(old, {{"X", 2}, {"Pi", 2}})) == exact::QI(1));
  CHECK(old.scalar(*k0, content(old, {{"psi", 2}})) == exact::QI(-1));
  CHECK(old.scalar(*k0, content(old, {{"psi", 2}, {"X", 1}})) == exact::QI(1) * exact::QI(-1) * exact::QI(-1));
  CHECK(old.scalar(*parity, content(old, {{"psi", 1}})) == exact::QI(-1));
  CHECK(old.scalar(*parity, content(old, {{"psi", 2}, {"X", 3}})) == exact::QI(1));

  const plan::Plan all = make(model_text("bfss"), "bfss", "N=2", 4, plan::SymmetryMode::all);
  CHECK(symmetry(all, "charge_conjugation")->applied && symmetry(all, "K0")->applied);
  CHECK(all.max_key_weight == exact::Rational(8));
  CHECK(all.model_name == "bfss" && all.state == "vacuum" && all.level == 4);
  CHECK(all.restrictions.empty());
  CHECK(all.factors.size() == 2 && all.factors[0].name == "spin" && all.factors[0].n == 9 &&
        all.factors[1].name == "gauge" && all.factors[1].n == 2 && all.factors[1].type == group::GroupType::su);
  CHECK(all.letters.size() == 3 && all.letters[1].weight == exact::Rational(4) && all.letters[1].dagger_sign == -1 &&
        all.letters[2].fermion && all.letters[0].rep.parts.size() == 2 &&
        all.letters[2].rep.parts[0].kind == group::RepKind::spinor && all.letters[2].rep.parts[1].kind == group::RepKind::adjoint);
}

void bfss_su3() {
  const plan::Plan old = make(model_text("bfss"), "bfss", "N=3", 4, plan::SymmetryMode::old);
  CHECK(symmetry(old, "K0")->applied && symmetry(old, "K0")->action == plan::SectorAction::scalar);
  // C is not a number on the invariants of SU(3), applied or not: the plan decides from the factor.
  CHECK(symmetry(old, "charge_conjugation")->action == plan::SectorAction::other);
  CHECK(!symmetry(old, "charge_conjugation")->applied);
  const plan::Plan all = make(model_text("bfss"), "bfss", "N=3", 4, plan::SymmetryMode::all);
  CHECK(symmetry(all, "charge_conjugation")->action == plan::SectorAction::other && symmetry(all, "charge_conjugation")->applied);
}

void options_are_checked() {
  CHECK_THROWS(make(model_text("bfss"), "bfss", "N=2", 4, plan::SymmetryMode::old, "nosuch"), model::ModelError);
  CHECK_THROWS(make(model_text("bfss"), "bfss", "N=2", 0, plan::SymmetryMode::old), model::ModelError);
  // The first state is the default; another one is chosen by its name.
  const std::string deformed = model_text("bfss_deformed");
  CHECK(make(deformed, "bfss_deformed", "N=2", 4, plan::SymmetryMode::old).state == "bps_adjoint");
  CHECK(make(deformed, "bfss_deformed", "N=2", 4, plan::SymmetryMode::old, "vacuum").state == "vacuum");
}

void relabelled_letters_give_relabelled_plans() {
  // Rename X, Pi, psi: the letters, factors and symmetries follow, in the new declaration order.
  std::string text = model_text("bfss");
  std::string out;
  for (std::size_t i = 0; i < text.size();) {
    const auto word_char = [](char ch) { return std::isalnum(static_cast<unsigned char>(ch)) || ch == '_'; };
    if (word_char(text[i])) {
      std::size_t j = i;
      while (j < text.size() && word_char(text[j])) ++j;
      const std::string word = text.substr(i, j - i);
      out += word == "X" ? "Zeta" : word == "Pi" ? "Yota" : word == "psi" ? "Aleph" : word;
      i = j;
    } else {
      out += text[i++];
    }
  }
  const plan::Plan a = make(text, "bfss", "N=2", 4, plan::SymmetryMode::old);
  const plan::Plan b = make(out, "bfss", "N=2", 4, plan::SymmetryMode::old);
  CHECK(a.letters.size() == b.letters.size());
  CHECK(b.letters[0].name == "Zeta" && b.letters[1].name == "Yota" && b.letters[2].name == "Aleph");
  const plan::PlanSymmetry* ka = symmetry(a, "K0");
  const plan::PlanSymmetry* kb = symmetry(b, "K0");
  CHECK(ka != nullptr && kb != nullptr);
  if (ka != nullptr && kb != nullptr) {
    for (std::size_t l = 0; l < 3; ++l) CHECK(ka->factor[l] == kb->factor[l]);
  }
}

}  // namespace

int main() {
  bfss_su2();
  bfss_su3();
  options_are_checked();
  relabelled_letters_give_relabelled_plans();
  return finish("plan_symmetries");
}
