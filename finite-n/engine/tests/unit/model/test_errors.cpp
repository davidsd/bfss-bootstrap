// Each validation error gives a ModelError with the right line and column.
#include "test_util.h"

using namespace mqm::model;
using namespace mqm::model::test;

static const std::string kBase =
    "model t\n"
    "parameter N : integer = 2\n"
    "group spin : Spin(3) role=global\n"
    "group gauge : SU(N) role=gauge\n"
    "rep V = spin.vector\n"
    "rep S = spin.spinor\n"
    "rep A = gauge.adjoint\n"
    "letter X : boson real rep=(V, A) weight=2 dagger=+1\n"
    "letter psi : fermion real rep=(S, A) weight=3 dagger=+1\n"
    "operator Q[q: S] odd none = Gamma[I](q, b) Tr(X[I] psi[b])\n";

int main() {
  // the base itself is a valid model
  (void)parse(kBase);

  // the model name
  expect_error(kBase, 1, 7, "expected here", "other");
  expect_error("group g : U(1) role=global\n", 1, 1, "no `model", "t");
  expect_error("model t\nmodel t\n", 2, 7, "second `model`");

  // unknown statements, unknown names
  expect_at(kBase + "foo bar\n", "foo", "unknown statement");
  expect_at(kBase + "rep Z = nogroup.vector\n", "Z = nogroup", "unknown group", 1);
  {
    const std::string t = kBase + "letter Y : boson real rep=(V, Zq) weight=1 dagger=+1\n";
    expect_at(t, "Zq", "unknown representation");
  }
  expect_at(kBase + "bracket X Nope = 1\n", "Nope", "unknown letter");
  expect_at(kBase + "hamiltonian Zq\n", "Zq", "unknown operator");
  expect_at(kBase + "supercharges Q, Zq\n", "Zq", "unknown operator");
  expect_at(kBase + "observable o = X[I, a] X[I, a] foo\n", "foo", "unknown name");
  expect_at(kBase + "observable o = foo[I]\n", "foo", "unknown name");
  expect_at(kBase + "observable o = X[I, a] Nope[I, a]\n", "Nope", "unknown name");
  expect_at(kBase + "operator W[a: Rr] even none = 0\n", "Rr", "unknown representation");
  expect_at(kBase + "symmetry grading g signs=(Zq:+1)\n", "Zq", "unknown letter");
  expect_at(kBase + "closure {Q[p], Q[q]} = 2 delta[p, q] Zq\n", "Zq", "unknown name");
  expect_at(kBase + "state s {\n  preserved Zq\n}\n", "Zq", "not a declared operator");

  // repeated names
  expect_at(kBase + "letter X : boson real rep=(V, A) weight=1 dagger=+1\n", "X : boson real rep=(V, A) weight=1", "already used");
  expect_at(kBase + "rep X = spin.vector\n", "X = spin.vector", "already used");
  expect_at(kBase + "parameter N : integer\n", "N : integer\n", "already used", 1);
  expect_at(kBase + "operator Q even none = 0\n", "Q even none", "already used");
  expect_at(kBase + "observable psi = 0\n", "psi = 0", "already used");
  expect_at(kBase + "hamiltonian Q\nhamiltonian Q\n", "Q\n", "declared twice", 2);
  expect_at(kBase + "supercharges Q, Q\n", "Q\n", "listed twice", 1);
  expect_at(kBase + "symmetry grading g signs=(X:+1)\nsymmetry grading g signs=(X:-1)\n", "g signs=(X:-1)", "used twice");
  expect_at(kBase + "symmetry u1 g charges=(X:1, X:2)\n", "X:2", "listed twice");
  expect_at(kBase + "operator W[a: A, a: A] even none = 0\n", "a: A] even", "declared twice");
  expect_at(kBase + "operator Cc even none = 0\nsymmetry fermion_parity\nsymmetry fermion_parity\n", "fermion_parity", "used twice", 2);

  // index names are distinct from other names (section 2)
  expect_at(kBase + "operator W[X: A] even none = 0\n", "X: A", "also the name of a letter");
  expect_at(kBase + "observable o = X[N, a] X[N, a]\n", "N, a", "also the name of a parameter");
  expect_at(kBase + "operator W[Q: A] even none = 0\n", "Q: A", "also the name of an operator");

  // an index used once outside the open indices
  expect_at(kBase + "observable o = X[I, a] X[J, a]\n", "I, a", "appears once");
  expect_at(kBase + "operator W[a: A] even none = X[I, a] X[I, b]\n", "X[I, b]", "appears once", 1, 5);
  expect_at(kBase + "closure {Q[p], Q[q]} = 2 delta[p, r]\n", "r]", "appears once");
  expect_at(kBase + "operator W[a: A] even none = X[I, b] X[I, b]\n", "X[I, b]", "does not appear");
  expect_at(kBase + "operator W[a: A] even none = X[I, a] X[I, a]\n", "a]\n", "also contracted");
  expect_at(kBase + "observable o = X[I, a] X[I, a] X[I, a]\n", "X[I, a]\n", "three times", 1, 2);

  // contractions across different representations
  expect_at(kBase + "observable o = X[I, a] X[a, I]\n", "a, I", "cannot be contracted");

  // closures
  expect_at(kBase + "closure {Foo[p], Q[q]} = 0\n", "Foo", "unknown operator");
  expect_at(kBase + "closure {Q[p], Q} = 0\n", "Q}", "open indices");
  expect_at(kBase + "closure {Q[p], Q[q]] = 0\n", "q]] = 0", "'}'", 1, 2);

  // conjugate pairs
  const std::string cx = "letter Z : boson complex rep=(V, A) weight=1 dagger=+1 conjugate=Zb\n"
                         "letter Zb : boson complex rep=(V, A) weight=1 dagger=+1 conjugate=";
  (void)parse(kBase + cx + "Z\n");
  expect_at(kBase + cx + "W\nletter W : boson complex rep=(V, A) weight=1 dagger=+1 conjugate=Zb\n", "Zb\nletter Zb", "not mutual");
  expect_at(kBase + cx + "X\n", "Zb\nletter Zb", "not mutual");
  expect_at(kBase + "letter Z : boson complex rep=(V, A) weight=1 dagger=+1\n", "Z : boson", "no conjugate");
  expect_at(kBase + "letter Z : boson real rep=(V, A) weight=1 dagger=+1 conjugate=X\n", "X\n", "cannot have a conjugate");
  expect_at(kBase + "letter Z : boson complex rep=(V, A) weight=1 dagger=+1 conjugate=Z\n", "Z\n", "own conjugate");
  expect_at(kBase + "letter Z : boson complex rep=(V, A) weight=1 dagger=+1 conjugate=Q\n", "Q\n", "unknown conjugate");

  // brackets
  expect_at(kBase + "bracket X X = 1\n", "bracket", "antisymmetry");
  expect_at(kBase + "letter Y : boson real rep=(A, A) weight=1 dagger=+1\nbracket X Y = 1\n", "bracket", "different groups");
  expect_at(kBase + "bracket psi psi = 1\nbracket psi psi = 1\n", "bracket", "twice", 2);
  expect_at(kBase + "letter Y : boson real rep=(V, A) weight=1 dagger=+1\nbracket X Y = 1\nbracket Y X = 1\n", "bracket", "contradict", 2);

  // coefficients
  expect_at(kBase + "observable o = 1/(N + 1) X[I, a] X[I, a]\n", "(N + 1)", "monomial");
  expect_at(kBase + "observable o = N^-1 X[I, a] X[I, a]\nobservable p = (N + 1)^-1 X[I, a] X[I, a]\n", "^-1", "monomial", 2);
  expect_at(kBase + "observable o = 1/0 X[I, a] X[I, a]\n", "/0", "division by zero");
  expect_at(kBase + "observable o = X[I, a] X[I, a] N\n", "N\n", "before the factors");
  expect_at(kBase + "observable o = X[I, a] X[I, a] +\n", "+\n", "expected a term", 1, 1);

  // declarations
  expect_at(kBase + "parameter M : integer = 1/2\n", "1/2", "integer");
  expect_at(kBase + "group g2 : SU(Nope) role=gauge\n", "g2", "not a declared parameter");
  expect_at(kBase + "parameter R : rational\ngroup g2 : SU(R) role=gauge\n", "g2 :", "integer parameter");
  expect_at(kBase + "rep Z = gauge.spinor\n", "Z =", "no representation");
  expect_at(kBase + "letter Y : boson real rep=(V, A) weight=0 dagger=+1\n", "0 dagger", "positive");
  expect_at(kBase + "letter Y : boson real rep=(V, A) weight=1\n", "Y :", "no dagger");
  expect_at(kBase + "tensor T[I: A, J: A] = { [1, 1]: 1 }\n", "T[", "closed form");
  expect_at(kBase + "tensor T[I: V, J: V] = { [1, 1, 1]: 1 }\n", "[1, 1, 1]", "3 indices");
  expect_at(kBase + "tensor T[I: V, J: V] = { [1, 1]: 1, [1, 1]: 2 }\n", "[1, 1]: 2", "twice");
  expect_at(kBase + "tensor T[I: V, J: V] = T[I, J]\n", "T[I: V", "itself");
  expect_at(kBase + "operator W even none = W\n", "W even", "itself");
  expect_at(kBase + "operator W even none = Tr(Q[q])\n", "Q[q]", "not a letter");
  expect_at(kBase + "operator W even none = Tr(Dual[a])\n", "a])", "appears once");
  return finish("model_parse_errors");
}
