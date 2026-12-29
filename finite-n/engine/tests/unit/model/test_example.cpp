// The SU(2) example of docs/MODEL_FORMAT.md section 9.1: every field of the result.
#include "example.h"
#include "test_util.h"

using namespace mqm::model;
using namespace mqm::model::test;
using mqm::group::GroupType;
using mqm::group::RepKind;
using mqm::group::Role;

int main() {
  const Model m = parse_model(kSu2Example, "bfss_su2.model", "bfss_su2");
  CHECK_EQ(m.name, "bfss_su2");
  CHECK(m.parameters.empty());

  CHECK_EQ(m.groups.size(), 2UL);
  CHECK_EQ(m.groups[0].factor.name, "spin");
  CHECK(m.groups[0].factor.type == GroupType::spin);
  CHECK_EQ(m.groups[0].factor.n, 9);
  CHECK(m.groups[0].factor.role == Role::global);
  CHECK(m.groups[0].argument_parameter.empty());
  CHECK_EQ(m.groups[0].at.line, 2);
  CHECK_EQ(m.groups[1].factor.name, "gauge");
  CHECK(m.groups[1].factor.type == GroupType::so);
  CHECK_EQ(m.groups[1].factor.n, 3);
  CHECK(m.groups[1].factor.role == Role::gauge);

  CHECK_EQ(m.reps.size(), 3UL);
  CHECK_EQ(m.reps[0].name, "V");
  CHECK_EQ(m.reps[0].group, "spin");
  CHECK(m.reps[0].kind == RepKind::vector);
  CHECK_EQ(m.reps[1].name, "S");
  CHECK(m.reps[1].kind == RepKind::spinor);
  CHECK_EQ(m.reps[2].name, "A");
  CHECK_EQ(m.reps[2].group, "gauge");
  CHECK(m.reps[2].kind == RepKind::vector);
  CHECK(!m.reps[0].charge);

  CHECK_EQ(m.letters.size(), 3UL);
  const char* lname[] = {"X", "Pi", "psi"};
  const bool lferm[] = {false, false, true};
  const char* lw[] = {"2", "4", "3"};
  const int ldag[] = {1, -1, 1};
  const char* lrep0[] = {"V", "V", "S"};
  for (int k = 0; k < 3; ++k) {
    CHECK_EQ(m.letters[k].name, lname[k]);
    CHECK_EQ(m.letters[k].fermion, lferm[k]);
    CHECK(!m.letters[k].complex);
    CHECK_EQ(m.letters[k].weight.str(), lw[k]);
    CHECK_EQ(m.letters[k].dagger_sign, ldag[k]);
    CHECK_EQ(m.letters[k].reps.size(), 2UL);
    CHECK_EQ(m.letters[k].reps[0], lrep0[k]);
    CHECK_EQ(m.letters[k].reps[1], "A");
    CHECK(m.letters[k].conjugate.empty());
    CHECK_EQ(m.letters[k].at.line, 7 + k);
    CHECK_EQ(m.letters[k].at.column, 8);
  }

  CHECK_EQ(m.brackets.size(), 3UL);
  CHECK_EQ(m.brackets[0].a, "X");
  CHECK_EQ(m.brackets[0].b, "Pi");
  CHECK_EQ(dump(m.brackets[0].value), "1");
  CHECK_EQ(m.brackets[1].a, "Pi");
  CHECK_EQ(m.brackets[1].b, "X");
  CHECK_EQ(dump(m.brackets[1].value), "-1");
  CHECK_EQ(m.brackets[2].a, "psi");
  CHECK_EQ(m.brackets[2].b, "psi");
  CHECK_EQ(dump(m.brackets[2].value), "1");

  CHECK(m.tensors.empty());

  CHECK_EQ(m.operators.size(), 3UL);
  const Operator& Q = m.operators[0];
  CHECK_EQ(Q.name, "Q");
  CHECK_EQ(Q.open.size(), 1UL);
  CHECK_EQ(Q.open[0].index, "q");
  CHECK_EQ(Q.open[0].rep, "S");
  CHECK(Q.parity == Parity::odd);
  CHECK(Q.hermiticity == Hermiticity::antihermitian);
  CHECK_EQ(Q.at.line, 13);
  CHECK_EQ(Q.body.terms.size(), 2UL);
  CHECK_EQ(dump(Q.body, {}),
           "<-1 T:Gamma[I](q,b) L:Pi[I,a] L:psi[b,a]>"
           "<1/2 T:GammaAS[I,J](q,b) T:epshat[a,c,e] L:X[I,a] L:X[J,c] L:psi[b,e]>");
  CHECK_EQ(Q.body.terms[0].at.line, 14);
  CHECK_EQ(Q.body.terms[1].at.line, 15);
  CHECK(Q.body.terms[0].factors[0].kind == Factor::Kind::tensor);
  CHECK_EQ(Q.body.terms[0].factors[0].spinor_indices.size(), 2UL);
  CHECK_EQ(Q.body.terms[0].factors[0].at.column, 7);

  const Operator& H = m.operators[1];
  CHECK_EQ(H.name, "H");
  CHECK(H.open.empty());
  CHECK(H.parity == Parity::even);
  CHECK(H.hermiticity == Hermiticity::hermitian);
  CHECK_EQ(dump(H.body, {}),
           "<-1/2 L:Pi[I,a] L:Pi[I,a]>"
           "<1/4 L:X[I,a] L:X[I,a] L:X[J,b] L:X[J,b]>"
           "<-1/4 L:X[I,a] L:X[I,b] L:X[J,a] L:X[J,b]>"
           "<-1/2 T:Gamma[I](p,q) T:epshat[a,b,c] L:psi[p,a] L:X[I,b] L:psi[q,c]>");

  const Operator& G = m.operators[2];
  CHECK_EQ(G.name, "G");
  CHECK_EQ(G.open.size(), 1UL);
  CHECK_EQ(G.open[0].index, "a");
  CHECK_EQ(G.open[0].rep, "A");
  CHECK_EQ(dump(G.body, {}),
           "<1 T:epshat[a,b,c] L:X[J,b] L:Pi[J,c]>"
           "<-1/2 T:epshat[a,b,c] L:psi[g,b] L:psi[g,c]>");

  CHECK_EQ(m.hamiltonian, "H");
  CHECK_EQ(join(m.supercharges), "Q");
  CHECK_EQ(join(m.gauge_generators), "G");
  CHECK(m.global_generators.empty());
  CHECK(m.flavour_generators.empty());

  CHECK_EQ(m.closures.size(), 1UL);
  const Closure& cl = m.closures[0];
  CHECK(cl.anticommutator);
  CHECK_EQ(cl.a, "Q");
  CHECK_EQ(cl.b, "Q");
  CHECK_EQ(join(cl.a_indices), "p");
  CHECK_EQ(join(cl.b_indices), "q");
  CHECK_EQ(dump(cl.rhs, {}), "<-2 T:delta[p,q] O:H[]><-2 T:Gamma[K](p,q) L:X[K,a] O:G[a]>");
  CHECK(cl.rhs.terms[0].factors[1].kind == Factor::Kind::op);
  CHECK(cl.rhs.terms[1].factors[2].kind == Factor::Kind::op);

  CHECK_EQ(m.symmetries.size(), 2UL);
  CHECK(m.symmetries[0].kind == Symmetry::Kind::fermion_parity);
  CHECK(m.symmetries[1].kind == Symmetry::Kind::gradings_solve);

  CHECK_EQ(m.observables.size(), 5UL);
  CHECK_EQ(m.observables[0].name, "x2");
  CHECK_EQ(dump(m.observables[0].body, {}), "<1/36 L:X[I,a] L:X[I,a]>");
  CHECK_EQ(m.observables[1].name, "p");
  CHECK_EQ(dump(m.observables[1].body, {}), "<1/36 L:Pi[I,a] L:Pi[I,a]>");
  CHECK_EQ(m.observables[2].name, "kinetic_per_component");
  CHECK_EQ(dump(m.observables[2].body, {}), "<-1/72 L:Pi[I,a] L:Pi[I,a]>");
  CHECK_EQ(m.observables[3].name, "x4");
  CHECK_EQ(dump(m.observables[3].body, {}), "<1/1296 L:X[I,a] L:X[I,a] L:X[J,b] L:X[J,b]>");
  CHECK_EQ(m.observables[4].name, "energy");
  CHECK_EQ(dump(m.observables[4].body, {}), "<1 O:H[]>");

  CHECK_EQ(m.states.size(), 1UL);
  CHECK_EQ(m.states[0].name, "vacuum");
  CHECK_EQ(m.states[0].clauses.size(), 4UL);
  CHECK_EQ(m.states[0].clauses[0].first, "gauge");
  CHECK_EQ(m.states[0].clauses[0].second, "singlet");
  CHECK_EQ(m.states[0].clauses[1].first, "support");
  CHECK_EQ(m.states[0].clauses[1].second, "singlet");
  CHECK_EQ(m.states[0].clauses[2].first, "preserved");
  CHECK_EQ(m.states[0].clauses[2].second, "Q");
  CHECK_EQ(m.states[0].clauses[3].first, "energy");
  CHECK_EQ(m.states[0].clauses[3].second, "zero");
  CHECK(m.scaling.empty());
  return finish("model_parse_example");
}
