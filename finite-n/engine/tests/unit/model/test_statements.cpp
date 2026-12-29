// Every statement of docs/MODEL_FORMAT.md section 3, tensors in both forms (section 10.5), states (section 7),
// statement order and layout (section 2).
#include "example.h"
#include "test_util.h"

using namespace mqm::model;
using namespace mqm::model::test;
using mqm::group::GroupType;
using mqm::group::RepKind;
using mqm::group::Role;

static const char* kHeader =
    "model t\n"
    "parameter N : integer = 3\n"
    "parameter mu : rational\n"
    "parameter c : rational = -2/3\n"
    "group spin : Spin(5) role=global\n"
    "group gauge : SU(N) role=gauge\n"
    "group fl : U(N) role=flavour\n"
    "group ch : U(1) role=global\n"
    "group sp : Sp(2) role=global\n"
    "rep V = spin.vector\n"
    "rep S = spin.spinor\n"
    "rep Sp5 = spin.spinor+\n"
    "rep Sm5 = spin.spinor-\n"
    "rep C = spin.commutant\n"
    "rep A = gauge.adjoint\n"
    "rep F = gauge.fundamental\n"
    "rep Fb = gauge.antifundamental\n"
    "rep Q2 = ch.charge(2)\n"
    "rep Qm = ch.charge(-mu)\n";

int main() {
  // declarations
  {
    const Model m = parse(std::string(kHeader) +
                          "letter Z : boson complex rep=(V, A) weight=1 dagger=+1 conjugate=Zb\n"
                          "letter Zb : boson complex rep=(V, A) weight=1 dagger=+1 conjugate=Z\n"
                          "letter Phi : fermion complex rep=(S, F) weight=3/2 dagger=-1 conjugate=Phib\n"
                          "letter Phib : fermion complex rep=(S, Fb) weight=3/2 dagger=-1 conjugate=Phi\n"
                          "letter X : boson real rep=(V, A) weight=2 dagger=-1\n"
                          "bracket Z Zb = 1\n"
                          "bracket Zb Z = -1\n"
                          "operator H even hermitian = 1/2 X[I, a] X[I, a]\n"
                          "hamiltonian H\n");
    CHECK_EQ(m.parameters.size(), 3UL);
    CHECK_EQ(m.parameters[0].name, "N");
    CHECK(m.parameters[0].integer);
    CHECK(m.parameters[0].default_value && m.parameters[0].default_value->str() == "3");
    CHECK(!m.parameters[1].integer);
    CHECK(!m.parameters[1].default_value);
    CHECK(m.parameters[2].default_value && m.parameters[2].default_value->str() == "-2/3");
    CHECK_EQ(m.parameters[2].at.line, 4);
    CHECK_EQ(m.groups.size(), 5UL);
    CHECK(m.groups[1].factor.type == GroupType::su);
    CHECK_EQ(m.groups[1].argument_parameter, "N");
    CHECK_EQ(m.groups[1].factor.n, 0);
    CHECK(m.groups[1].factor.role == Role::gauge);
    CHECK(m.groups[2].factor.type == GroupType::u);
    CHECK(m.groups[2].factor.role == Role::flavour);
    CHECK(m.groups[3].factor.type == GroupType::u1);
    CHECK_EQ(m.groups[3].factor.n, 0);
    CHECK(m.groups[4].factor.type == GroupType::sp);
    CHECK_EQ(m.groups[4].factor.n, 2);
    CHECK(m.reps[0].kind == RepKind::vector);
    CHECK(m.reps[2].kind == RepKind::spinor_plus);
    CHECK(m.reps[3].kind == RepKind::spinor_minus);
    CHECK(m.reps[4].kind == RepKind::commutant);
    CHECK(m.reps[5].kind == RepKind::adjoint);
    CHECK(m.reps[6].kind == RepKind::fundamental);
    CHECK(m.reps[7].kind == RepKind::antifundamental);
    CHECK(m.reps[8].kind == RepKind::charge);
    CHECK(m.reps[8].charge && dump(*m.reps[8].charge) == "2");
    CHECK(m.reps[9].charge && dump(*m.reps[9].charge) == "(-mu)");
    CHECK(m.letters[0].complex);
    CHECK_EQ(m.letters[0].conjugate, "Zb");
    CHECK_EQ(m.letters[2].weight.str(), "3/2");
    CHECK_EQ(m.letters[2].dagger_sign, -1);
    CHECK(m.letters[2].fermion);
    CHECK_EQ(m.brackets.size(), 2UL);
  }
  // letter attributes in any order
  {
    const Model m = parse(std::string(kHeader) + "letter X : boson real dagger=+1 weight=2 rep=(V, A)\n");
    CHECK_EQ(m.letters[0].weight.str(), "2");
    CHECK_EQ(m.letters[0].dagger_sign, 1);
  }
  // operators, roles, closures in both forms, observables, scaling
  {
    const Model m = parse(std::string(kHeader) +
                          "letter X : boson real rep=(V, A) weight=2 dagger=+1\n"
                          "letter psi : fermion real rep=(S, A) weight=3 dagger=+1\n"
                          "operator H even hermitian = 1/2 X[I, a] X[I, a]\n"
                          "operator Q[q: S] odd antihermitian = Gamma[I](q, b) X[I, a] psi[b, a]\n"
                          "operator Qd[q: S] odd none = Gamma[I](q, b) X[I, a] psi[b, a]\n"
                          "operator J[r: C] even hermitian = Commutant[r](a, b) psi[a, x] psi[b, x]\n"
                          "operator G[a: A] even hermitian = 0\n"
                          "hamiltonian H\n"
                          "supercharges Q, Qd\n"
                          "gauge_generators G\n"
                          "global_generators J\n"
                          "flavour_generators G\n"
                          "closure {Q[p], Qd[q]} = 2 delta[p, q] H\n"
                          "closure [H, Q[p]] = 0\n"
                          "closure [G[a], G[b]] = epshat[a, b, d] G[d]\n"
                          "observable e = H\n"
                          "scaling (c, mu) -> (1, mu/c^(2/3)) # a relation, kept as written\n");
    CHECK_EQ(m.operators.size(), 5UL);
    CHECK(m.operators[2].hermiticity == Hermiticity::none);
    CHECK(m.operators[3].open[0].rep == "C");
    CHECK_EQ(dump(m.operators[3].body, {}), "<1 T:Commutant[r](a,b) L:psi[a,x] L:psi[b,x]>");
    CHECK_EQ(dump(m.operators[4].body, {}), "<0>");
    CHECK_EQ(join(m.supercharges), "Q,Qd");
    CHECK_EQ(join(m.gauge_generators), "G");
    CHECK_EQ(join(m.global_generators), "J");
    CHECK_EQ(join(m.flavour_generators), "G");
    CHECK_EQ(m.closures.size(), 3UL);
    CHECK(m.closures[0].anticommutator);
    CHECK_EQ(m.closures[0].b, "Qd");
    CHECK(!m.closures[1].anticommutator);
    CHECK_EQ(m.closures[1].a, "H");
    CHECK(m.closures[1].a_indices.empty());
    CHECK_EQ(join(m.closures[1].b_indices), "p");
    CHECK_EQ(dump(m.closures[1].rhs, {}), "<0>");
    CHECK_EQ(m.closures[2].rhs.terms.size(), 1UL);
    CHECK_EQ(m.observables.size(), 1UL);
    CHECK_EQ(m.scaling.size(), 1UL);
    CHECK_EQ(m.scaling[0], "(c, mu) -> (1, mu/c^(2/3))");
  }
  // tensors in both forms
  {
    const Model m = parse(std::string(kHeader) +
                          "tensor P[I: V, J: V] = { [1, 1]: 1, [2, 2]: 1, [3, 3]: 1 }\n"
                          "tensor E[I: V, J: V, K: V] = {\n"
                          "  [1, 2, 3]: 1, [2, 3, 1]: 1,\n"
                          "  [3, 1, 2]: 1/2 mu,\n"
                          "}\n"
                          "tensor n[I: V] = { [1]: 1 }\n"
                          "tensor Pminus[p: S, q: S] = 1/2 delta[p, q] - 1/2 n[I] Gamma[I](p, q)\n");
    CHECK_EQ(m.tensors.size(), 4UL);
    CHECK_EQ(m.tensors[0].components.size(), 3UL);
    CHECK_EQ(m.tensors[0].components[2].first.size(), 2UL);
    CHECK_EQ(m.tensors[0].components[2].first[0], 3);
    CHECK_EQ(dump(m.tensors[0].components[2].second), "1");
    CHECK(!m.tensors[0].closed_form);
    CHECK_EQ(m.tensors[1].components.size(), 3UL);
    CHECK_EQ(dump(m.tensors[1].components[2].second), "(1/2*mu)");
    CHECK_EQ(m.tensors[3].components.size(), 0UL);
    CHECK(m.tensors[3].closed_form.has_value());
    CHECK_EQ(dump(*m.tensors[3].closed_form, {}), "<1/2 T:delta[p,q]><-1/2 T:n[I] T:Gamma[I](p,q)>");
  }
  // states
  {
    const Model m = parse(std::string(kHeader) +
                          "tensor n[I: V] = { [1]: 1 }\n"
                          "tensor Pminus[p: S, q: S] = delta[p, q]\n"
                          "letter X : boson real rep=(V, A) weight=2 dagger=+1\n"
                          "operator Q[q: S] odd antihermitian = 0\n"
                          "operator H even hermitian = 0\n"
                          "state defo {\n"
                          "  gauge spin 1                # a comment\n"
                          "  subgroup H = stabilizer(n)\n"
                          "  support invariant\n"
                          "  preserved Pminus Q\n"
                          "  energy eigen E\n"
                          "  charge M = 0\n"
                          "}\n"
                          "state one { gauge irrep (1, 0) }\n");
    CHECK_EQ(m.states.size(), 2UL);
    CHECK_EQ(m.states[0].clauses.size(), 6UL);
    CHECK_EQ(m.states[0].clauses[0].second, "spin 1");
    CHECK_EQ(m.states[0].clauses[1].first, "subgroup");
    CHECK_EQ(m.states[0].clauses[1].second, "H = stabilizer(n)");
    CHECK_EQ(m.states[0].clauses[3].second, "Pminus Q");
    CHECK_EQ(m.states[0].clauses[4].second, "eigen E");
    CHECK_EQ(m.states[0].clauses[5].second, "M = 0");
    CHECK_EQ(m.states[1].clauses.size(), 1UL);
    CHECK_EQ(m.states[1].clauses[0].second, "irrep (1, 0)");
  }
  // statement order: shuffling the statements of the example gives the same model
  {
    const std::string shuffled =
        "state vacuum {\n  gauge singlet\n  support singlet\n  preserved Q\n  energy zero\n}\n"
        "observable energy = H\n"
        "closure {Q[p], Q[q]} = -2 delta[p, q] H - 2 Gamma[K](p, q) X[K, a] G[a]\n"
        "observable x4 = 1/1296 X[I, a] X[I, a] X[J, b] X[J, b]\n"
        "operator G[a: A] even hermitian =\n    epshat[a, b, c] X[J, b] Pi[J, c]\n    - 1/2 epshat[a, b, c] psi[g, b] psi[g, c]\n"
        "gauge_generators G\n"
        "letter psi : fermion real rep=(S, A) weight=3 dagger=+1\n"
        "letter Pi  : boson   real rep=(V, A) weight=4 dagger=-1\n"
        "bracket psi psi = 1\n"
        "rep A = gauge.vector\n"
        "model bfss_su2\n"
        "operator H even hermitian =\n    - 1/2 Pi[I, a] Pi[I, a]\n    + 1/4 X[I, a] X[I, a] X[J, b] X[J, b]\n"
        "    - 1/4 X[I, a] X[I, b] X[J, a] X[J, b]\n"
        "    - 1/2 Gamma[I](p, q) epshat[a, b, c] psi[p, a] X[I, b] psi[q, c]\n"
        "hamiltonian H\n"
        "symmetry gradings solve\n"
        "group gauge : SO(3)   role=gauge\n"
        "letter X   : boson   real rep=(V, A) weight=2 dagger=+1\n"
        "observable x2 = 1/36 X[I, a] X[I, a]\n"
        "observable p = 1/36 Pi[I, a] Pi[I, a]\n"
        "observable kinetic_per_component = -1/72 Pi[I, a] Pi[I, a]\n"
        "supercharges Q\n"
        "bracket X Pi = 1\n"
        "rep S = spin.spinor\n"
        "rep V = spin.vector\n"
        "group spin  : Spin(9) role=global\n"
        "symmetry fermion_parity\n"
        "bracket Pi X = -1\n"
        "operator Q[q: S] odd antihermitian =\n    - Gamma[I](q, b) Pi[I, a] psi[b, a]\n"
        "    + 1/2 GammaAS[I, J](q, b) epshat[a, c, e] X[I, a] X[J, c] psi[b, e]\n";
    CHECK_EQ(dump(parse(shuffled, "bfss_su2")), dump(parse(kSu2Example, "bfss_su2")));
  }
  // layout: comments, blank lines, continuation by a trailing operator, a leading sign and open brackets
  {
    const Model m = parse(std::string(kHeader) +
                          "letter X : boson real rep=(V, A) weight=2 dagger=+1  # trailing comment\n"
                          "\n"
                          "# a comment line\n"
                          "operator H even hermitian =   # the body starts on the next line\n"
                          "  1/2 X[I, a] X[I, a]\n"
                          "  + 1/4 X[I, a] *\n"
                          "    X[I, a]\n"
                          "  - 1/4 X[I,\n"
                          "      a] X[I, a]\n"
                          "\n"
                          "hamiltonian H\n");
    CHECK_EQ(m.operators.size(), 1UL);
    CHECK_EQ(dump(m.operators[0].body, {}), "<1/2 L:X[I,a] L:X[I,a]><1/4 L:X[I,a] L:X[I,a]><-1/4 L:X[I,a] L:X[I,a]>");
    CHECK_EQ(m.hamiltonian, "H");
    CHECK_EQ(m.operators[0].body.terms[2].at.line, 27);
  }
  return finish("model_parse_statements");
}
