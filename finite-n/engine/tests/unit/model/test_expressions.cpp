// Expressions (section 4, section 10.1, section 10.7, section 10.9): coefficients, constant terms, matrix notation,
// Line, Dual, groups, operator references.
#include "rich.h"
#include "test_util.h"

using namespace mqm::model;
using namespace mqm::model::test;

static const Observable& obs(const Model& m, const std::string& n) {
  for (const Observable& o : m.observables)
    if (o.name == n) return o;
  std::fprintf(stderr, "no observable %s\n", n.c_str());
  ++failures();
  return m.observables[0];
}

int main() {
  const Model m = parse_model(kRich, "rich.model", "rich");

  // coefficients
  CHECK_EQ(dump(obs(m, "k1").body, {}), "<((1/2*i)*mu) L:X[I,a] L:X[I,a]>");
  CHECK_EQ(dump(obs(m, "k2").body, {}), "<(mu^-1) L:X[I,a] L:X[I,a]>");
  CHECK_EQ(dump(obs(m, "k3").body, {}), "<(c/3) L:X[I,a] L:X[I,a]>");
  CHECK_EQ(dump(obs(m, "k4").body, {}), "<(1/N) L:X[I,a] L:X[I,a]>");
  CHECK_EQ(dump(obs(m, "k5").body, {}), "<(c+mu) L:X[I,a] L:X[I,a]>");
  CHECK_EQ(dump(obs(m, "k6").body, {}), "<(2*(N^2)) L:X[I,a] L:X[I,a]>");
  CHECK_EQ(dump(obs(m, "k8").body, {}), "<2 L:X[I,a] L:X[I,a]>");
  CHECK_EQ(dump(obs(m, "k9").body, {}), "<1/2 L:X[I,a] L:X[I,a]><(-(1-mu)) L:Pi[I,a] L:Pi[I,a]>");
  CHECK(obs(m, "k1").body.terms[0].coefficient.op == Coefficient::Op::mul);
  CHECK(obs(m, "k2").body.terms[0].coefficient.op == Coefficient::Op::pow);
  CHECK_EQ(obs(m, "k2").body.terms[0].coefficient.exponent, -1L);
  CHECK(obs(m, "k4").body.terms[0].coefficient.op == Coefficient::Op::div);

  // a constant term
  CHECK_EQ(obs(m, "k7").body.terms.size(), 1UL);
  CHECK(obs(m, "k7").body.terms[0].factors.empty());
  CHECK_EQ(dump(obs(m, "k7").body, {}), "<(-(3/4*mu))>");

  // groups and operator references
  CHECK_EQ(dump(obs(m, "w").body, {}), "<1 G{<1 L:X[I,a]><1 L:Pi[I,a]>} G{<1 L:X[I,a]><1 L:Pi[I,a]>}>");
  CHECK(obs(m, "w").body.terms[0].factors[0].kind == Factor::Kind::group);
  CHECK_EQ(dump(obs(m, "e").body, {}), "<1 O:H[]>");
  CHECK(obs(m, "e").body.terms[0].factors[0].kind == Factor::Kind::op);

  // matrix notation: Tr, commutators, Dual
  const Operator& H = m.operators[0];
  CHECK_EQ(H.name, "H");
  CHECK_EQ(H.body.terms.size(), 5UL);
  CHECK_EQ(dump(H.body.terms[0].coefficient), "-1/2");
  CHECK(H.body.terms[0].factors[0].kind == Factor::Kind::trace);
  CHECK_EQ(dump(H.body, {}),
           "<-1/2 Tr(Pi[I] Pi[I] )>"
           "<-1/4 Tr([X[I] ,X[J] ] [X[I] ,X[J] ] )>"
           "<((1/2*i)*c) T:Gamma[I](p,q) Tr(psi[p] [X[I] ,psi[q] ] )>"
           "<(-(3/4*mu))>"
           "<1 Tr(Zb[m] Z[m] )>");
  const MatrixProduct& p1 = *H.body.terms[1].factors[0].product;
  CHECK_EQ(p1.factors.size(), 2UL);
  CHECK(p1.factors[0].kind == MatrixFactor::Kind::commutator);
  CHECK_EQ(p1.factors[0].left->factors[0].letter, "X");
  CHECK_EQ(p1.factors[0].right->factors[0].indices[0], "J");

  const Operator& G = m.operators[2];
  CHECK_EQ(G.name, "G");
  CHECK_EQ(dump(G.body, {}),
           "<1 Tr([X[J] ,Pi[J] ] Dual[a] )><-1/2 Tr(psi[r] psi[r] Dual[a] )>");
  const MatrixProduct& pd = *G.body.terms[0].factors[0].product;
  CHECK(pd.factors[1].kind == MatrixFactor::Kind::dual);
  CHECK_EQ(pd.factors[1].indices[0], "a");

  // an open line
  const Operator& W = m.operators[3];
  CHECK_EQ(W.name, "W");
  CHECK(W.body.terms[0].factors[0].kind == Factor::Kind::line);
  CHECK_EQ(dump(W.body, {}), "<1 Line(Phib[f] X[I] X[I] Phi[g] )>");

  // Commutant, closed-form tensors, the gamma family
  CHECK_EQ(dump(*m.tensors[2].closed_form, {}), "<1/2 T:delta[p,q]><-1/2 T:n[I] T:Gamma[I](p,q)>");
  CHECK_EQ(dump(m.operators[1].body, {}),
           "<-1 T:Gamma[I](q,b) Tr(Pi[I] psi[b] )><1/2 T:GammaAS[I,J](q,b) Tr([X[I] ,X[J] ] psi[b] )>");

  // a zero term needs no indices; sums inside parentheses; '*' between factors; unary signs
  const Model z = parse(
      "model t\ngroup spin : Spin(3) role=global\nrep V = spin.vector\nletter X : boson real rep=(V) weight=1 dagger=+1\n"
      "parameter mu : rational\n"
      "operator O[I: V] even none = 0\n"
      "operator P[I: V] even none = 2 * X[I] + mu^(2) X[I] - (mu + 1) X[I]\n"
      "operator R even none = X[J] * X[J] + (X[J] + 2 X[J]) X[J]\n");
  CHECK_EQ(dump(z.operators[0].body, {}), "<0>");
  CHECK_EQ(dump(z.operators[1].body, {}), "<2 L:X[I]><(mu^2) L:X[I]><(-(mu+1)) L:X[I]>");
  CHECK_EQ(dump(z.operators[2].body, {}), "<1 L:X[J] L:X[J]><1 G{<1 L:X[J]><2 L:X[J]>} L:X[J]>");
  return finish("model_parse_expressions");
}
