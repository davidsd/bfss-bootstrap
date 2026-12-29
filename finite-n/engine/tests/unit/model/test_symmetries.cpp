// Every symmetry form of section 6 and section 10.6.
#include "rich.h"
#include "test_util.h"

using namespace mqm::model;
using namespace mqm::model::test;

int main() {
  const Model m = parse_model(kRich, "rich.model", "rich");
  CHECK_EQ(m.symmetries.size(), 6UL);

  CHECK(m.symmetries[0].kind == Symmetry::Kind::fermion_parity);
  CHECK(m.symmetries[1].kind == Symmetry::Kind::gradings_solve);

  const Symmetry& g = m.symmetries[2];
  CHECK(g.kind == Symmetry::Kind::grading);
  CHECK_EQ(g.name, "g1");
  CHECK_EQ(g.signs.size(), 3UL);
  CHECK_EQ(g.signs[0].first, "X");
  CHECK_EQ(g.signs[0].second, 1);
  CHECK_EQ(g.signs[2].first, "psi");
  CHECK_EQ(g.signs[2].second, -1);
  CHECK_EQ(g.at.line, 53);

  const Symmetry& k = m.symmetries[3];
  CHECK(k.kind == Symmetry::Kind::antiunitary);
  CHECK_EQ(k.name, "K0");
  CHECK_EQ(k.actions.size(), 3UL);
  CHECK_EQ(k.actions[0].letter, "X");
  CHECK_EQ(dump(k.actions[0].coefficient), "-1");
  CHECK_EQ(k.actions[0].maps.size(), 1UL);
  CHECK_EQ(k.actions[0].maps[0].map, "delta");
  CHECK_EQ(k.actions[0].maps[0].rep, "V");
  CHECK_EQ(k.actions[2].letter, "psi");
  CHECK_EQ(dump(k.actions[2].coefficient), "1");
  CHECK_EQ(k.actions[2].maps[0].map, "identity");
  CHECK_EQ(k.actions[2].maps[0].rep, "S");

  const Symmetry& c = m.symmetries[4];
  CHECK(c.kind == Symmetry::Kind::charge_conjugation);
  CHECK_EQ(c.actions.size(), 3UL);
  for (const auto& a : c.actions) {
    CHECK_EQ(dump(a.coefficient), "-1");
    CHECK_EQ(a.maps.size(), 1UL);
    CHECK_EQ(a.maps[0].map, "transpose");
  }

  const Symmetry& u = m.symmetries[5];
  CHECK(u.kind == Symmetry::Kind::u1);
  CHECK_EQ(u.name, "M");
  CHECK_EQ(u.charges.size(), 4UL);
  CHECK_EQ(u.charges[0].first, "Z");
  CHECK_EQ(u.charges[0].second.str(), "2");
  CHECK_EQ(u.charges[1].second.str(), "-2");
  CHECK_EQ(u.charges[2].second.str(), "1/2");
  CHECK_EQ(u.charges[3].second.str(), "-1/2");

  // actions with a declared tensor, several maps, a complex coefficient, a block over several lines
  const Model t = parse(
      "model t\ngroup spin : Spin(3) role=global\nrep V = spin.vector\nrep S = spin.spinor\n"
      "group gauge : SO(3) role=gauge\nrep A = gauge.vector\n"
      "letter X : boson real rep=(V, A) weight=1 dagger=+1\n"
      "letter psi : fermion real rep=(S, A) weight=1 dagger=+1\n"
      "tensor R[I: V, J: V] = { [1, 1]: 1, [2, 2]: -1, [3, 3]: 1 }\n"
      "tensor Pm[p: S, q: S] = delta[p, q]\n"
      "symmetry antiunitary K1 {\n"
      "  X: R(V) * identity(A),\n"
      "  psi: i * Pm(S)\n"
      "}\n"
      "symmetry antiunitary K2 { psi: -1/2 * Omega(S) }\n"
      "symmetry u1 U charges=()\n");
  CHECK_EQ(t.symmetries.size(), 3UL);
  CHECK_EQ(t.symmetries[0].actions.size(), 2UL);
  CHECK_EQ(t.symmetries[0].actions[0].maps.size(), 2UL);
  CHECK_EQ(t.symmetries[0].actions[0].maps[0].map, "R");
  CHECK_EQ(t.symmetries[0].actions[0].maps[1].rep, "A");
  CHECK_EQ(dump(t.symmetries[0].actions[0].coefficient), "1");
  CHECK_EQ(dump(t.symmetries[0].actions[1].coefficient), "i");
  CHECK_EQ(t.symmetries[0].actions[1].maps[0].map, "Pm");
  CHECK_EQ(dump(t.symmetries[1].actions[0].coefficient), "-1/2");
  CHECK_EQ(t.symmetries[1].actions[0].maps[0].map, "Omega");
  CHECK(t.symmetries[2].charges.empty());
  // `old` after a symmetry statement of any kind (section 10.12); a u1 symmetry named like its operator; bare letters
  // in matrix notation; a sign glued to a word ends a statement (section 10.13)
  const Model o = parse(
      "model t\ngroup spin : Spin(3) role=global\nrep V = spin.vector\nrep Sm = spin.spinor-\nrep Sp = spin.spinor+\n"
      "group gauge : SU(3) role=gauge\nrep A = gauge.adjoint\nrep F = gauge.fundamental\nrep Fb = gauge.antifundamental\n"
      "letter X : boson real rep=(V, A) weight=1 dagger=+1\n"
      "letter Z : boson complex rep=(A) weight=1 dagger=+1 conjugate=Zbar\n"
      "letter Zbar : boson complex rep=(A) weight=1 dagger=+1 conjugate=Z\n"
      "letter Phi : boson complex rep=(F) weight=1 dagger=+1 conjugate=Phibar\n"
      "letter Phibar : boson complex rep=(Fb) weight=1 dagger=+1 conjugate=Phi\n"
      "operator M even hermitian = Tr(Z Zbar)\n"
      "operator Wl even none = Line(Phibar Phi) + Line(Phibar Z Phi)\n"
      "symmetry u1 M charges=(Z:+1, Zbar:-1) old\n"
      "symmetry fermion_parity old\n"
      "symmetry gradings solve old\n"
      "symmetry grading g signs=(X:+1, Z:+1, Zbar:+1) old\n"
      "symmetry antiunitary K0 old { X: -1 * delta(V) }\n"
      "symmetry charge_conjugation old {\n  X: -transpose\n}\n"
      "symmetry antiunitary K1 { X: 1 }\n");
  CHECK_EQ(o.symmetries.size(), 7UL);
  for (std::size_t k = 0; k < 6; ++k) CHECK(o.symmetries[k].old);
  CHECK(!o.symmetries[6].old);
  CHECK_EQ(o.symmetries[0].name, "M");
  CHECK_EQ(o.symmetries[0].charges.size(), 2UL);
  CHECK_EQ(o.symmetries[4].actions.size(), 1UL);
  CHECK_EQ(o.symmetries[5].actions[0].maps[0].map, "transpose");
  CHECK(o.operators[0].name == "M");
  CHECK_EQ(dump(o.operators[0].body, {}), "<1 Tr(Z[] Zbar[] )>");
  CHECK_EQ(dump(o.operators[1].body, {}), "<1 Line(Phibar[] Phi[] )><1 Line(Phibar[] Z[] Phi[] )>");
  CHECK(o.reps[1].kind == mqm::group::RepKind::spinor_minus);
  CHECK(o.reps[2].kind == mqm::group::RepKind::spinor_plus);
  // the other symmetries of the rich model are not old
  for (const auto& s : m.symmetries) CHECK(!s.old);
  return finish("model_parse_symmetries");
}
