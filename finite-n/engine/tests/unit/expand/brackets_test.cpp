// The canonical brackets set by expand from the bracket statements and the inverse metrics (docs/MODEL_FORMAT.md
// §10.3): real vector letters, real spinor fermions, complex fundamental and charged letters (index i pairs with
// index i), Sp(1) fundamentals (the inverse of Omega), and adjoint letters of SU(N), whose trace form gives the old
// convention [X_ij, Pi_kl] = delta_il delta_jk - delta_ij delta_kl / N.
#include <string>
#include <vector>

#include "check.h"
#include "tensor/basis.h"

using namespace mqm;
using namespace mqm::expand_test;

namespace {

void real_letters() {
  const char* text = R"(model real
group spin : Spin(3) role=global
rep V = spin.vector
rep S = spin.spinor
letter X : boson real rep=(V) weight=1 dagger=+1
letter P : boson real rep=(V) weight=1 dagger=-1
letter psi : fermion real rep=(S) weight=1 dagger=+1
letter chi : fermion real rep=(S) weight=1 dagger=+1
bracket X P = 1
bracket psi psi = 2
bracket chi psi = 1/3
)";
  const model::ExpandedModel e = model::expand(parse(text, "real"), model::Settings::parse(""), 1);
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      const std::uint32_t x = comp(e, "X", {i}), p = comp(e, "P", {j});
      CHECK(e.components.bracket(x, p) == q(i == j ? 1 : 0));
      CHECK(e.components.bracket(p, x) == q(i == j ? -1 : 0));   // the missing order, by antisymmetry
      CHECK(e.components.bracket(x, comp(e, "X", {j})) == q(0));
    }
  }
  for (int a = 0; a < 4; ++a) {
    for (int b = 0; b < 4; ++b) {
      const std::uint32_t pa = comp(e, "psi", {a}), pb = comp(e, "psi", {b}), cb = comp(e, "chi", {b});
      CHECK(e.components.bracket(pa, pb) == q(a == b ? 2 : 0));
      CHECK(e.components.bracket(cb, pa) == q(a == b ? 1 : 0, 3));
      CHECK(e.components.bracket(pa, cb) == q(a == b ? 1 : 0, 3));   // symmetric for fermions
    }
  }
  CHECK(e.components.bracket(comp(e, "X", {0}), comp(e, "psi", {0})) == q(0));
}

void complex_letters() {
  const char* text = R"(model cplx
group gauge : SU(3) role=gauge
group u : U(1) role=global
rep F = gauge.fundamental
rep Fb = gauge.antifundamental
rep Qp = u.charge(1)
rep Qm = u.charge(-1)
letter Phi : boson complex rep=(F, Qp) weight=1 dagger=+1 conjugate=Phibar
letter Phibar : boson complex rep=(Fb, Qm) weight=1 dagger=+1 conjugate=Phi
letter Pphi : boson complex rep=(Fb, Qm) weight=1 dagger=-1 conjugate=Pphibar
letter Pphibar : boson complex rep=(F, Qp) weight=1 dagger=-1 conjugate=Pphi
bracket Phi Pphi = 1
bracket Phibar Pphibar = 1
)";
  const model::ExpandedModel e = model::expand(parse(text, "cplx"), model::Settings::parse(""), 1);
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      const std::uint32_t f = comp(e, "Phi", {i, 0}), p = comp(e, "Pphi", {j, 0});
      const std::uint32_t fb = comp(e, "Phibar", {i, 0}), pb = comp(e, "Pphibar", {j, 0});
      CHECK(e.components.bracket(f, p) == q(i == j ? 1 : 0));
      CHECK(e.components.bracket(fb, pb) == q(i == j ? 1 : 0));
      CHECK(e.components.bracket(p, f) == q(i == j ? -1 : 0));
      CHECK(e.components.bracket(f, fb) == q(0));
      CHECK(e.components.bracket(f, pb) == q(0));
    }
  }
  // The conjugates: (Phi_i)^dagger = Phibar_i.
  CHECK(e.components.conjugate(comp(e, "Phi", {2, 0})) == comp(e, "Phibar", {2, 0}));
  CHECK(e.components.dagger_sign(comp(e, "Pphi", {1, 0})) == -1);
}

void symplectic_letters() {
  const char* text = R"(model symp
group sp : Sp(1) role=global
rep F = sp.fundamental
letter Y : boson real rep=(F) weight=1 dagger=+1
letter W : boson real rep=(F) weight=1 dagger=+1
bracket Y W = 1
)";
  const model::ExpandedModel e = model::expand(parse(text, "symp"), model::Settings::parse(""), 1);
  // Omega = [[0, 1], [-1, 0]], so its inverse is [[0, -1], [1, 0]].
  const std::uint32_t y0 = comp(e, "Y", {0}), y1 = comp(e, "Y", {1}), w0 = comp(e, "W", {0}), w1 = comp(e, "W", {1});
  CHECK(e.components.bracket(y0, w1) == q(-1));
  CHECK(e.components.bracket(y1, w0) == q(1));
  CHECK(e.components.bracket(y0, w0) == q(0));
  CHECK(e.components.bracket(w1, y0) == q(1));
}

// [X_A, Pi_B] = c g^{AB}; summed against the defining-representation matrices it must give
// c (delta_il delta_jk - delta_ij delta_kl / N).
void adjoint_letters(int n) {
  const std::string text = R"(model adj
parameter N : integer
group gauge : SU(N) role=gauge
rep A = gauge.adjoint
letter X : boson real rep=(A) weight=1 dagger=+1
letter Pi : boson real rep=(A) weight=1 dagger=-1
letter psi : fermion real rep=(A) weight=1 dagger=+1
bracket X Pi = 1
bracket Pi X = -1
bracket psi psi = 2
)";
  const model::ExpandedModel e = model::expand(parse(text, "adj"), model::Settings::parse("N=" + std::to_string(n)), 1);
  const tensor::RepBasis& adj = tensor::rep_basis(e.groups.at(0), group::RepKind::adjoint);
  const int dim = n * n - 1;
  CHECK(adj.dim == dim);
  for (int a = 0; a < dim; ++a) {
    for (int b = 0; b < dim; ++b) {
      CHECK(e.components.bracket(comp(e, "X", {a}), comp(e, "Pi", {b})) == adj.inverse_metric.at(a, b));
      CHECK(e.components.bracket(comp(e, "psi", {a}), comp(e, "psi", {b})) == QI(2) * adj.inverse_metric.at(a, b));
    }
  }
  // The trace form: diagonal 2, ..., 2, then k(k+1) for the k-th diagonal generator.
  for (int a = 0; a < dim; ++a) {
    const int k = a - (n * n - n) + 1;
    const long want = a < n * n - n ? 2 : static_cast<long>(k) * (k + 1);
    CHECK(adj.metric.at(a, a) == q(want));
  }
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < n; ++j) {
      for (int k = 0; k < n; ++k) {
        for (int l = 0; l < n; ++l) {
          QI sum, fsum;
          for (int a = 0; a < dim; ++a) {
            for (int b = 0; b < dim; ++b) {
              const QI t = adj.adjoint_matrices[static_cast<std::size_t>(a)].at(i, j) *
                           adj.adjoint_matrices[static_cast<std::size_t>(b)].at(k, l);
              sum += e.components.bracket(comp(e, "X", {a}), comp(e, "Pi", {b})) * t;
              fsum += e.components.bracket(comp(e, "psi", {a}), comp(e, "psi", {b})) * t;
            }
          }
          const QI want = QI((i == l && j == k) ? 1 : 0) - QI((i == j && k == l) ? Rational(1, n) : Rational(0));
          CHECK(sum == want);
          CHECK(fsum == QI(2) * want);
        }
      }
    }
  }
}

void contradictions() {
  // Graded antisymmetry is checked once the parameter is known: [X, P] = c and [P, X] = c contradict for c != 0.
  const char* text = R"(model contra
parameter c : rational
letter X : boson real rep=() weight=1 dagger=+1
letter P : boson real rep=() weight=1 dagger=-1
bracket X P = c
bracket P X = c
)";
  const model::Model m = parse(text, "contra");
  CHECK_THROWS(model::ModelError, model::expand(m, model::Settings::parse("c=1"), 1));
  CHECK_THROWS(model::ModelError, model::expand(m, model::Settings::parse(""), 1));   // a symbolic bracket
  const model::ExpandedModel e = model::expand(m, model::Settings::parse("c=0"), 1);
  CHECK(e.components.bracket(0, 1) == q(0));
}

}  // namespace

int main() {
  real_letters();
  complex_letters();
  symplectic_letters();
  adjoint_letters(2);
  adjoint_letters(3);
  adjoint_letters(4);
  contradictions();
  return finish("expand_brackets");
}
