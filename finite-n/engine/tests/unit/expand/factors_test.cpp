// Each factor kind of docs/MODEL_FORMAT.md §4, §5 and §10 against symbols computed by hand on small models: a harmonic
// oscillator (bare letters, parameters, constant terms, Weyl ordering), an SO(3) vector model (eps, delta, explicit and
// closed-form tensors, a parenthesised group, operators as factors), SU(2) and SU(3) adjoints in matrix notation (Tr,
// commutators, Dual, contraction with the trace form, 1/N), a fundamental line, Gamma and Commutant of Spin(3), and
// expand_expression.
#include <string>
#include <vector>

#include "check.h"
#include "tensor/clifford.h"

using namespace mqm;
using namespace mqm::expand_test;

namespace {

const exact::ParamSpace kNone;

// The coefficient of one monomial in a symbol (zero when absent).
ParamPoly coefficient(const Symbol& s, const Monomial& m) {
  for (const auto& [x, c] : s.terms()) {
    if (x == m) return c;
  }
  return ParamPoly();
}

Monomial mono(std::vector<std::uint32_t> bosons, std::vector<std::uint32_t> fermions = {}) {
  return term(Mono{std::move(bosons), std::move(fermions)}, ParamPoly(1)).first;
}

// ---------------------------------------------------------------------------------------------------------------------

void oscillator() {
  const char* text = R"(model ho
parameter w : rational
letter x : boson real rep=() weight=1 dagger=+1
letter p : boson real rep=() weight=1 dagger=-1
bracket x p = 1
operator H even hermitian = - 1/2 p p + 1/2 w^2 x x
operator D even none = x p
operator E even none = p x
operator K even none = x p - 1/2
operator C even none = 3/4
)";
  const model::Model m = parse(text, "ho");
  const model::ExpandedModel e = model::expand(m, model::Settings::parse(""), 1);
  CHECK(e.symbolic.names == std::vector<std::string>{"w"});
  CHECK(e.bound.empty());
  const std::uint32_t x = comp(e, "x", {}), p = comp(e, "p", {});
  CHECK(e.components.bracket(x, p) == q(1));
  CHECK(e.components.bracket(p, x) == q(-1));
  const ParamPoly w2 = ParamPoly::monomial({2}, q(1, 2));
  CHECK_SYM(e.op("H").components[0], symbol({term({{p, p}, {}}, q(-1, 2)), term({{x, x}, {}}, w2)}), e.components, e.symbolic);
  // x p = Weyl(x p) + 1/2 [x, p], p x = Weyl(x p) - 1/2 [x, p].
  CHECK_SYM(e.op("D").components[0], symbol({term({{x, p}, {}}, q(1)), term({{}, {}}, q(1, 2))}), e.components, kNone);
  CHECK_SYM(e.op("E").components[0], symbol({term({{x, p}, {}}, q(1)), term({{}, {}}, q(-1, 2))}), e.components, kNone);
  // A constant term (§10.1) cancels the ordering constant.
  CHECK_SYM(e.op("K").components[0], symbol({term({{x, p}, {}}, q(1))}), e.components, kNone);
  CHECK_SYM(e.op("C").components[0], symbol({term({{}, {}}, q(3, 4))}), e.components, kNone);
  CHECK(e.op("H").parity == model::Parity::even);
  CHECK(e.op("H").hermiticity == model::Hermiticity::hermitian);
  // A rational parameter given in the settings becomes a number.
  const model::ExpandedModel e2 = model::expand(m, model::Settings::parse("w=2"), 1);
  CHECK(e2.symbolic.names.empty());
  CHECK(e2.bound.size() == 1 && e2.bound[0].first == "w" && e2.bound[0].second == Rational(2));
  CHECK_SYM(e2.op("H").components[0], symbol({term({{p, p}, {}}, q(-1, 2)), term({{x, x}, {}}, q(2))}), e2.components, kNone);
}

// ---------------------------------------------------------------------------------------------------------------------

void vector_model() {
  const char* text = R"(model vec
group rot : SO(3) role=global
rep V = rot.vector
letter X : boson real rep=(V) weight=1 dagger=+1
letter P : boson real rep=(V) weight=1 dagger=-1
bracket X P = 1
tensor n[I: V] = { [3]: 2 }
tensor nn[I: V, J: V] = n[I] n[J] - delta[I, J]
operator L[K: V] even antihermitian = eps[K, I, J] X[I] P[J]
operator T even none = delta[I, J] X[I] X[J]
operator Y even none = nn[I, J] X[I] X[J]
operator A[I: V] even none = X[I]
operator B even none = A[I] P[I]
operator S[I: V] even none = (X[I] + P[I]) X[J] X[J]
operator U even none = n[I] A[I]
)";
  const model::Model m = parse(text, "vec");
  const model::ExpandedModel e = model::expand(m, model::Settings::parse(""), 1);
  std::uint32_t X[3], P[3];
  for (int i = 0; i < 3; ++i) {
    X[i] = comp(e, "X", {i});
    P[i] = comp(e, "P", {i});
  }
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) CHECK(e.components.bracket(X[i], P[j]) == q(i == j ? 1 : 0));
  }
  // eps: L_K = eps_KIJ X_I P_J; the components commute, so there is no ordering term.
  const model::ExpandedOperator& L = e.op("L");
  CHECK(L.open_dims == std::vector<int>{3});
  CHECK_SYM(L.components[0], symbol({term({{X[1], P[2]}, {}}, q(1)), term({{X[2], P[1]}, {}}, q(-1))}), e.components, kNone);
  CHECK_SYM(L.components[1], symbol({term({{X[2], P[0]}, {}}, q(1)), term({{X[0], P[2]}, {}}, q(-1))}), e.components, kNone);
  CHECK_SYM(L.components[2], symbol({term({{X[0], P[1]}, {}}, q(1)), term({{X[1], P[0]}, {}}, q(-1))}), e.components, kNone);
  // delta is the vector metric.
  CHECK_SYM(e.op("T").components[0],
            symbol({term({{X[0], X[0]}, {}}, q(1)), term({{X[1], X[1]}, {}}, q(1)), term({{X[2], X[2]}, {}}, q(1))}),
            e.components, kNone);
  // nn = n n - delta = diag(-1, -1, 3) with n = (0, 0, 2).
  CHECK_SYM(e.op("Y").components[0],
            symbol({term({{X[0], X[0]}, {}}, q(-1)), term({{X[1], X[1]}, {}}, q(-1)), term({{X[2], X[2]}, {}}, q(3))}),
            e.components, kNone);
  // Operators as factors multiply as symbols: A_I * P_I = x_I p_I + 1/2 for each I.
  CHECK_SYM(e.op("B").components[0],
            symbol({term({{X[0], P[0]}, {}}, q(1)), term({{X[1], P[1]}, {}}, q(1)), term({{X[2], P[2]}, {}}, q(1)),
                    term({{}, {}}, q(3, 2))}),
            e.components, kNone);
  // (X_I + P_I) X_J X_J: P_I X_J X_J = X_J X_J P_I - 2 delta_IJ X_J, whose symbol is x_J^2 p_I - delta_IJ x_J.
  for (int i = 0; i < 3; ++i) {
    std::vector<std::pair<Monomial, ParamPoly>> want;
    for (int j = 0; j < 3; ++j) {
      want.push_back(term({{X[i], X[j], X[j]}, {}}, q(1)));
      want.push_back(term({{P[i], X[j], X[j]}, {}}, q(1)));
    }
    want.push_back(term({{X[i]}, {}}, q(-1)));
    CHECK_SYM(e.op("S").components[static_cast<std::size_t>(i)], symbol(want), e.components, kNone);
  }
  CHECK_SYM(e.op("U").components[0], symbol({term({{X[2]}, {}}, q(2))}), e.components, kNone);
  // expand_expression: the free index K is read from eps, whose other indices are vectors.
  for (int k = 0; k < 3; ++k) {
    CHECK(model::expand_expression(m, e, m.operators[0].body, {{"K", k}}) == L.components[static_cast<std::size_t>(k)]);
  }
  CHECK_THROWS(model::ModelError, model::expand_expression(m, e, m.operators[0].body, {}));
  CHECK_THROWS(model::ModelError, model::expand_expression(m, e, m.operators[0].body, {{"K", 3}}));
}

// ---------------------------------------------------------------------------------------------------------------------

void su2_matrices() {
  const char* text = R"(model su2m
parameter N : integer = 2
group gauge : SU(N) role=gauge
rep A = gauge.adjoint
letter X : boson real rep=(A) weight=1 dagger=+1
letter Y : boson real rep=(A) weight=1 dagger=+1
letter Z : boson real rep=(A) weight=1 dagger=+1
letter Pi : boson real rep=(A) weight=1 dagger=-1
bracket X Pi = 1
operator K even none = Tr(X X)
operator Kn even none = 1/N Tr(X X)
operator C even none = Tr(X Y Z)
operator G[a: A] even hermitian = Tr([X, Pi] Dual[a])
operator YG even none = Y[a] G[a]
)";
  const model::Model m = parse(text, "su2m");
  const model::ExpandedModel e = model::expand(m, model::Settings::parse(""), 1);
  CHECK(e.bound.size() == 1 && e.bound[0].second == Rational(2));
  std::uint32_t X[3], Y[3], Z[3], P[3];
  for (int a = 0; a < 3; ++a) {
    X[a] = comp(e, "X", {a});
    Y[a] = comp(e, "Y", {a});
    Z[a] = comp(e, "Z", {a});
    P[a] = comp(e, "Pi", {a});
  }
  // The basis is the Pauli matrices: trace form 2 delta, so [X_a, Pi_b] = 1/2 delta_ab.
  CHECK(e.components.bracket(X[0], P[0]) == q(1, 2));
  CHECK(e.components.bracket(X[0], P[1]) == q(0));
  // Tr(X X) = 2 sum x_a^2, and 1/N times it.
  std::vector<std::pair<Monomial, ParamPoly>> k, kn;
  for (int a = 0; a < 3; ++a) {
    k.push_back(term({{X[a], X[a]}, {}}, q(2)));
    kn.push_back(term({{X[a], X[a]}, {}}, q(1)));
  }
  CHECK_SYM(e.op("K").components[0], symbol(k), e.components, kNone);
  CHECK_SYM(e.op("Kn").components[0], symbol(kn), e.components, kNone);
  // Tr(s_a s_b s_c) = 2 i eps_abc.
  const int eps[6][4] = {{0, 1, 2, 1}, {1, 2, 0, 1}, {2, 0, 1, 1}, {0, 2, 1, -1}, {2, 1, 0, -1}, {1, 0, 2, -1}};
  std::vector<std::pair<Monomial, ParamPoly>> c;
  for (const auto& t : eps) c.push_back(term({{X[t[0]], Y[t[1]], Z[t[2]]}, {}}, qi(2 * t[3])));
  CHECK_SYM(e.op("C").components[0], symbol(c), e.components, kNone);
  // G^a = Tr([X, Pi] s_a / 2) = i eps_abc (X_b Pi_c + Pi_c X_b), symbol 2 i eps_abc x_b pi_c.
  for (int a = 0; a < 3; ++a) {
    std::vector<std::pair<Monomial, ParamPoly>> g;
    for (const auto& t : eps) {
      if (t[0] == a) g.push_back(term({{X[t[1]], P[t[2]]}, {}}, qi(2 * t[3])));
    }
    CHECK_SYM(e.op("G").components[static_cast<std::size_t>(a)], symbol(g), e.components, kNone);
  }
  // A repeated adjoint index contracts with the trace form: Y[a] G[a] = 2 sum_a y_a G^a = 4 i eps_abc y_a x_b pi_c.
  std::vector<std::pair<Monomial, ParamPoly>> yg;
  for (const auto& t : eps) yg.push_back(term({{Y[t[0]], X[t[1]], P[t[2]]}, {}}, qi(4 * t[3])));
  CHECK_SYM(e.op("YG").components[0], symbol(yg), e.components, kNone);

  // Another N: SU(3), eight components, 1/N.
  const model::ExpandedModel e3 = model::expand(m, model::Settings::parse("N=3"), 1);
  CHECK(e3.components.size() == 32);
  CHECK(e3.op("G").components.size() == 8);
  std::vector<std::pair<Monomial, ParamPoly>> k3;
  for (int a = 0; a < 8; ++a) {
    const std::uint32_t xa = comp(e3, "X", {a});
    k3.push_back(term({{xa, xa}, {}}, a == 7 ? q(2) : q(2, 3)));
  }
  CHECK_SYM(e3.op("Kn").components[0], symbol(k3), e3.components, kNone);
}

// ---------------------------------------------------------------------------------------------------------------------

void su3_matrices() {
  const char* text = R"(model su3m
group gauge : SU(3) role=gauge
rep A = gauge.adjoint
letter X : boson real rep=(A) weight=1 dagger=+1
letter Y : boson real rep=(A) weight=1 dagger=+1
letter Z : boson real rep=(A) weight=1 dagger=+1
letter Pi : boson real rep=(A) weight=1 dagger=-1
bracket X Pi = 1
operator K even none = Tr(X X)
operator C even none = Tr(X Y Z)
operator G[a: A] even hermitian = Tr([X, Pi] Dual[a])
)";
  const model::Model m = parse(text, "su3m");
  const model::ExpandedModel e = model::expand(m, model::Settings::parse(""), 1);
  auto X = [&](int a) { return comp(e, "X", {a}); };
  auto Y = [&](int a) { return comp(e, "Y", {a}); };
  auto Z = [&](int a) { return comp(e, "Z", {a}); };
  auto P = [&](int a) { return comp(e, "Pi", {a}); };
  // The basis (tensor/basis.h): T0, T1 on the pair (0,1), T2, T3 on (0,2), T4, T5 on (1,2), T6 = diag(1,-1,0),
  // T7 = diag(1,1,-2); trace form diag(2, ..., 2, 6), so [X_A, Pi_B] = diag(1/2, ..., 1/2, 1/6).
  CHECK(e.components.bracket(X(0), P(0)) == q(1, 2));
  CHECK(e.components.bracket(X(7), P(7)) == q(1, 6));
  std::vector<std::pair<Monomial, ParamPoly>> k;
  for (int a = 0; a < 8; ++a) k.push_back(term({{X(a), X(a)}, {}}, q(a == 7 ? 6 : 2)));
  CHECK_SYM(e.op("K").components[0], symbol(k), e.components, kNone);
  // Tr(X Y Z) at chosen components:
  //   Tr(T0 T1 T6) = Tr(s_x s_y s_z) on the block (0,1) = 2i;   Tr(T0 T1 T7) = Tr(s_x s_y) = 0;
  //   T0 T2 = E_12, so Tr(T0 T2 T5) = (T5)_21 = i;               Tr(T7 T7 T7) = 1 + 1 - 8 = -6;
  //   Tr(T6 T6 T7) = Tr(diag(1,1,0) diag(1,1,-2)) = 2.
  const Symbol& c = e.op("C").components[0];
  CHECK(coefficient(c, mono({X(0), Y(1), Z(6)})) == ParamPoly(qi(2)));
  CHECK(coefficient(c, mono({X(0), Y(1), Z(7)})) == ParamPoly());
  CHECK(coefficient(c, mono({X(0), Y(2), Z(5)})) == ParamPoly(qi(1)));
  CHECK(coefficient(c, mono({X(7), Y(7), Z(7)})) == ParamPoly(q(-6)));
  CHECK(coefficient(c, mono({X(6), Y(6), Z(7)})) == ParamPoly(q(2)));
  // G^6 = Tr([X, Pi] T6 / 2): [T0, T1] = 2i T6 and Tr(T6 T6) = 2, so x0 pi1 has 2i and x1 pi0 has -2i; the
  // ordering constants cancel (the Casimir is a multiple of 1 and Dual is traceless).
  const Symbol& g6 = e.op("G").components[6];
  CHECK(coefficient(g6, mono({X(0), P(1)})) == ParamPoly(qi(2)));
  CHECK(coefficient(g6, mono({X(1), P(0)})) == ParamPoly(qi(-2)));
  CHECK(coefficient(g6, Monomial{}) == ParamPoly());
  for (const auto& [x, v] : g6.terms()) CHECK(x.degree() == 2);
}

// ---------------------------------------------------------------------------------------------------------------------

void fundamental_line() {
  const char* text = R"(model line
group gauge : SU(2) role=gauge
rep F = gauge.fundamental
rep Fb = gauge.antifundamental
rep A = gauge.adjoint
letter Phi : boson complex rep=(F) weight=1 dagger=+1 conjugate=Phibar
letter Phibar : boson complex rep=(Fb) weight=1 dagger=+1 conjugate=Phi
letter X : boson real rep=(A) weight=1 dagger=+1
operator J even none = Line(Phibar X Phi)
operator J2 even none = Line(Phibar X X Phi)
operator Nm even none = Line(Phibar Phi)
)";
  const model::Model m = parse(text, "line");
  const model::ExpandedModel e = model::expand(m, model::Settings::parse(""), 1);
  auto f = [&](int i) { return comp(e, "Phi", {i}); };
  auto fb = [&](int i) { return comp(e, "Phibar", {i}); };
  auto x = [&](int a) { return comp(e, "X", {a}); };
  // Line(Phibar X Phi) = sum Phibar_i X_a (s_a)_ij Phi_j with the Pauli matrices.
  const Symbol want = symbol({
      term({{fb(0), x(0), f(1)}, {}}, q(1)), term({{fb(1), x(0), f(0)}, {}}, q(1)),     // s_x
      term({{fb(0), x(1), f(1)}, {}}, qi(-1)), term({{fb(1), x(1), f(0)}, {}}, qi(1)),  // s_y
      term({{fb(0), x(2), f(0)}, {}}, q(1)), term({{fb(1), x(2), f(1)}, {}}, q(-1)),    // s_z
  });
  CHECK_SYM(e.op("J").components[0], want, e.components, kNone);
  // Line(Phibar X X Phi) = Phibar (sum x_a^2) Phi, since s_a s_b + s_b s_a = 2 delta_ab and the x commute.
  std::vector<std::pair<Monomial, ParamPoly>> j2;
  for (int i = 0; i < 2; ++i) {
    for (int a = 0; a < 3; ++a) j2.push_back(term({{fb(i), x(a), x(a), f(i)}, {}}, q(1)));
  }
  CHECK_SYM(e.op("J2").components[0], symbol(j2), e.components, kNone);
  CHECK_SYM(e.op("Nm").components[0], symbol({term({{fb(0), f(0)}, {}}, q(1)), term({{fb(1), f(1)}, {}}, q(1))}), e.components,
            kNone);
}

// ---------------------------------------------------------------------------------------------------------------------

void spinors() {
  const char* text = R"(model spin3
group spin : Spin(3) role=global
rep V = spin.vector
rep S = spin.spinor
rep C = spin.commutant
letter X : boson real rep=(V) weight=1 dagger=+1
letter P : boson real rep=(V) weight=1 dagger=-1
letter psi : fermion real rep=(S) weight=1 dagger=+1
bracket X P = 1
bracket psi psi = 1
operator Q[a: S] odd none = Gamma[I](a, b) P[I] psi[b]
operator R[r: C] even hermitian = - 1/4 i Commutant[r](a, b) psi[a] psi[b]
operator H even hermitian = 1/2 P[I] P[I]
closure {Q[p], Q[q]} = delta[p, q] H + Gamma[I](p, q) X[I]
)";
  // The module of tensor/clifford.h for d = 3 (4 components):
  //   gamma0 = [[0,1,0,0],[1,0,0,0],[0,0,0,1],[0,0,1,0]], gamma1 = [[0,0,0,1],[0,0,-1,0],[0,-1,0,0],[1,0,0,0]],
  //   gamma2 = diag(1,-1,1,-1), commutant J = [[0,0,1,0],[0,0,0,1],[-1,0,0,0],[0,-1,0,0]].
  const tensor::CliffordModule& mod = tensor::real_clifford_module(3);
  const int g[3][4][4] = {{{0, 1, 0, 0}, {1, 0, 0, 0}, {0, 0, 0, 1}, {0, 0, 1, 0}},
                          {{0, 0, 0, 1}, {0, 0, -1, 0}, {0, -1, 0, 0}, {1, 0, 0, 0}},
                          {{1, 0, 0, 0}, {0, -1, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, -1}}};
  const int J[4][4] = {{0, 0, 1, 0}, {0, 0, 0, 1}, {-1, 0, 0, 0}, {0, -1, 0, 0}};
  for (int i = 0; i < 3; ++i) {
    for (int r = 0; r < 4; ++r) {
      for (int c = 0; c < 4; ++c) {
        CHECK(mod.gamma[static_cast<std::size_t>(i)].at(r, c) == q(g[i][r][c]));
        CHECK(mod.commutant[0].at(r, c) == q(J[r][c]));
      }
    }
  }
  const model::Model m = parse(text, "spin3");
  const model::ExpandedModel e = model::expand(m, model::Settings::parse(""), 1);
  auto X = [&](int i) { return comp(e, "X", {i}); };
  auto P = [&](int i) { return comp(e, "P", {i}); };
  auto th = [&](int a) { return comp(e, "psi", {a}); };
  CHECK(e.components.bracket(th(0), th(0)) == q(1));
  CHECK(e.components.bracket(th(0), th(1)) == q(0));
  // Q_a = gamma^I_ab p_I theta_b; P and psi commute.
  CHECK_SYM(e.op("Q").components[0],
            symbol({term({{P(0)}, {th(1)}}, q(1)), term({{P(1)}, {th(3)}}, q(1)), term({{P(2)}, {th(0)}}, q(1))}),
            e.components, kNone);
  CHECK_SYM(e.op("Q").components[1],
            symbol({term({{P(0)}, {th(0)}}, q(1)), term({{P(1)}, {th(2)}}, q(-1)), term({{P(2)}, {th(1)}}, q(-1))}),
            e.components, kNone);
  CHECK(e.op("Q").parity == model::Parity::odd);
  // R = -1/4 i J_ab psi_a psi_b, with psi_a psi_b = theta_a theta_b + 1/2 delta_ab and J antisymmetric:
  // R = -1/2 i (theta0 theta2 + theta1 theta3).
  CHECK_SYM(e.op("R").components[0], symbol({term({{}, {th(0), th(2)}}, qi(-1, 2)), term({{}, {th(1), th(3)}}, qi(-1, 2))}),
            e.components, kNone);
  // expand_expression of the closure's right side: the representation of p and q is read from Gamma in the second term.
  const model::Expression& rhs = m.closures[0].rhs;
  const Symbol h = e.op("H").components[0];
  const Symbol s00 = model::expand_expression(m, e, rhs, {{"p", 0}, {"q", 0}});
  CHECK_SYM(s00, h + symbol({term({{X(2)}, {}}, q(1))}), e.components, kNone);
  const Symbol s01 = model::expand_expression(m, e, rhs, {{"p", 0}, {"q", 1}});
  CHECK_SYM(s01, symbol({term({{X(0)}, {}}, q(1))}), e.components, kNone);
  const Symbol s13 = model::expand_expression(m, e, rhs, {{"q", 3}, {"p", 1}});
  CHECK_SYM(s13, Symbol(), e.components, kNone);
  CHECK_THROWS(model::ModelError, model::expand_expression(m, e, rhs, {{"p", 0}}));
}

}  // namespace

int main() {
  oscillator();
  vector_model();
  su2_matrices();
  su3_matrices();
  fundamental_line();
  spinors();
  return finish("expand_factors");
}
