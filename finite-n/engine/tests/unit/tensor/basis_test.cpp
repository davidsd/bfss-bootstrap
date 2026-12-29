// Unit tests for the representation bases (tensor/basis.h).
#include <stdexcept>
#include <vector>

#include "exact/dense.h"
#include "exact/rational.h"
#include "group/group.h"
#include "support.h"
#include "tensor/basis.h"
#include "tensor/clifford.h"

using mqm::exact::DenseMatrix;
using mqm::exact::QI;
using mqm::exact::Rational;
using mqm::group::GroupFactor;
using mqm::group::GroupType;
using mqm::group::RepKind;
using mqm::group::Role;
using mqm::tensor::rep_basis;
using mqm::tensor::RepBasis;
using namespace tensor_test;

namespace {

GroupFactor make(GroupType t, int n, const char* name = "g", Role role = Role::global) {
  return GroupFactor{name, t, n, role};
}

SM unit(int n, int r, int c, const QI& v) {
  SM m(n, n);
  m.r[static_cast<std::size_t>(r)].emplace_back(c, v);
  return m;
}

SM diag(const std::vector<QI>& v) {
  SM m(static_cast<int>(v.size()), static_cast<int>(v.size()));
  for (std::size_t i = 0; i < v.size(); ++i) {
    if (!v[i].is_zero()) m.r[i].emplace_back(static_cast<int>(i), v[i]);
  }
  return m;
}

// The checks every representation basis must pass, with the structure constants read off the adjoint of the same
// factor: [X_A, X_B] = sum_C f_AB^C X_C with f_AB^C = (G^adjoint_A)_CB.
void check_rep(const RepBasis& r, const RepBasis& adj) {
  const int dim = r.dim;
  const int lie = mqm::group::lie_algebra_dimension(r.group);
  CHECK(dim == mqm::group::dimension(r.group, r.kind));
  CHECK(r.metric.rows == dim && r.metric.cols == dim);
  const SM g = sparse(r.metric);
  const SM ginv = sparse(r.inverse_metric);
  CHECK(same(mul(g, ginv), eye(dim)));
  CHECK(same(mul(ginv, g), eye(dim)));
  bool rational = true;
  for (const auto& v : r.metric.a) rational = rational && v.is_real();
  CHECK(rational);
  CHECK(static_cast<int>(r.generators.size()) == lie);
  std::vector<SM> x;
  bool preserve = true;
  for (const auto& gd : r.generators) {
    CHECK(gd.rows == dim && gd.cols == dim);
    x.push_back(sparse(gd));
    const SM lhs = mul(tr(x.back(), r.complex), g);
    preserve = preserve && zero(plus(lhs, mul(g, x.back())));
  }
  CHECK(preserve);
  CHECK(static_cast<int>(adj.generators.size()) == lie);
  std::vector<SM> f;
  for (const auto& a : adj.generators) f.push_back(sparse(a));
  bool closes = true;
  for (int a = 0; a < lie; ++a) {
    for (int b = a + 1; b < lie; ++b) {
      SM rhs(dim, dim);
      for (int c = 0; c < lie; ++c) {
        const QI fc = at(f[static_cast<std::size_t>(a)], c, b);
        if (!fc.is_zero()) rhs = plus(rhs, times(fc, x[static_cast<std::size_t>(c)]));
      }
      closes = closes && same(comm(x[static_cast<std::size_t>(a)], x[static_cast<std::size_t>(b)]), rhs);
    }
  }
  CHECK(closes);
  if (r.kind != RepKind::adjoint) CHECK(r.adjoint_matrices.empty());
}

void spin_factor(int d) {
  const GroupFactor g = make(GroupType::spin, d, "spin");
  const RepBasis& adj = rep_basis(g, RepKind::adjoint);
  CHECK(&adj == &rep_basis(g, RepKind::adjoint));  // cached
  check_rep(adj, adj);
  const RepBasis& vec = rep_basis(g, RepKind::vector);
  check_rep(vec, adj);
  CHECK(same(sparse(vec.metric), eye(d)));
  CHECK(!vec.complex && !adj.complex);
  CHECK(same(sparse(adj.metric), eye(d * (d - 1) / 2)));
  // The adjoint matrices are the vector generators M^{IJ}.
  CHECK(adj.adjoint_matrices.size() == vec.generators.size());
  for (std::size_t a = 0; a < vec.generators.size(); ++a) CHECK(adj.adjoint_matrices[a] == vec.generators[a]);
  const RepBasis& sp = rep_basis(g, RepKind::spinor);
  check_rep(sp, adj);
  CHECK(same(sparse(sp.metric), eye(sp.dim)));
  CHECK(!sp.complex);
  const auto& m = mqm::tensor::real_clifford_module(d);
  const std::vector<DenseMatrix> sigma = mqm::tensor::spin_generators(m);
  CHECK(sigma.size() == sp.generators.size());
  for (std::size_t a = 0; a < sigma.size(); ++a) CHECK(sigma[a] == sp.generators[a]);
  const RepBasis& cm = rep_basis(g, RepKind::commutant);
  check_rep(cm, adj);
  CHECK(cm.dim == static_cast<int>(m.commutant.size()));
  CHECK(same(sparse(cm.metric), eye(cm.dim)));
  for (const auto& z : cm.generators) CHECK(zero(sparse(z)));
  if (d % 4 == 0) {
    // The halves: on spinor+, 2^(d/2) Sigma^{01} Sigma^{23} ... Sigma^{d-2,d-1} (the orientation) is +1; on spinor-, -1.
    for (int s : {1, -1}) {
      const RepBasis& h = rep_basis(g, s == 1 ? RepKind::spinor_plus : RepKind::spinor_minus);
      check_rep(h, adj);
      CHECK(h.dim == m.n / 2);
      CHECK(same(sparse(h.metric), eye(h.dim)));
      SM w = eye(h.dim);
      for (int i = 0; i + 1 < d; i += 2) {
        const int pair = i * d - i * (i + 1) / 2;  // the index of (i, i+1) in the order (0,1), (0,2), ...
        w = mul(w, times(QI(2), sparse(h.generators[static_cast<std::size_t>(pair)])));
      }
      CHECK(same(w, times(QI(s), eye(h.dim))));
    }
  } else {
    CHECK_THROWS(rep_basis(g, RepKind::spinor_plus), std::invalid_argument);
    CHECK_THROWS(rep_basis(g, RepKind::spinor_minus), std::invalid_argument);
  }
  CHECK_THROWS(rep_basis(g, RepKind::fundamental), std::invalid_argument);
  CHECK_THROWS(rep_basis(g, RepKind::charge, Rational(1)), std::invalid_argument);
}

void so_factor(int n) {
  const GroupFactor g = make(GroupType::so, n, "gauge", Role::gauge);
  const RepBasis& adj = rep_basis(g, RepKind::adjoint);
  check_rep(adj, adj);
  CHECK(same(sparse(adj.metric), eye(adj.dim)));
  for (RepKind k : {RepKind::vector, RepKind::fundamental, RepKind::antifundamental}) {
    const RepBasis& r = rep_basis(g, k);
    check_rep(r, adj);
    CHECK(same(sparse(r.metric), eye(n)));
    CHECK(!r.complex);
  }
  // SO(n) adjoint basis: E_ij - E_ji for i < j.
  std::size_t a = 0;
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j, ++a) {
      CHECK(same(sparse(adj.adjoint_matrices[a]), plus(unit(n, i, j, QI(1)), unit(n, j, i, QI(-1)))));
    }
  }
  CHECK_THROWS(rep_basis(g, RepKind::spinor), std::invalid_argument);
}

// The SU(n) basis of tensor/basis.h: pairs i < j, E_ij + E_ji then -i (E_ij - E_ji); then diag(1, ..., 1, -k, 0, ...).
std::vector<SM> expected_su(int n) {
  const QI i = QI::i();
  std::vector<SM> t;
  for (int a = 0; a < n; ++a) {
    for (int b = a + 1; b < n; ++b) {
      t.push_back(plus(unit(n, a, b, QI(1)), unit(n, b, a, QI(1))));
      t.push_back(plus(unit(n, a, b, -i), unit(n, b, a, i)));
    }
  }
  for (int k = 1; k < n; ++k) {
    std::vector<QI> v(static_cast<std::size_t>(n));
    for (int a = 0; a < k; ++a) v[static_cast<std::size_t>(a)] = QI(1);
    v[static_cast<std::size_t>(k)] = QI(-k);
    t.push_back(diag(v));
  }
  return t;
}

void unitary_factor(GroupType type, int n) {
  const bool u = type == GroupType::u;
  const GroupFactor g = make(type, n, "gauge", Role::gauge);
  const RepBasis& adj = rep_basis(g, RepKind::adjoint);
  check_rep(adj, adj);
  CHECK(!adj.complex);
  std::vector<SM> t = expected_su(n);
  std::vector<QI> form(static_cast<std::size_t>(n * (n - 1)), QI(2));
  for (int k = 1; k < n; ++k) form.push_back(QI(k * (k + 1)));
  if (u) {
    t.push_back(eye(n));
    form.push_back(QI(n));
  }
  CHECK(adj.adjoint_matrices.size() == t.size());
  for (std::size_t a = 0; a < t.size() && a < adj.adjoint_matrices.size(); ++a) {
    CHECK(same(sparse(adj.adjoint_matrices[a]), t[a]));
  }
  // The trace form Tr(T_A T_B), diagonal (2, ..., 2, k(k+1), [n]), is the metric.
  CHECK(same(sparse(adj.metric), diag(form)));
  for (std::size_t a = 0; a < t.size(); ++a) {
    for (std::size_t b = 0; b < t.size(); ++b) CHECK(trace(mul(t[a], t[b])) == (a == b ? form[a] : QI(0)));
  }
  const RepBasis& f = rep_basis(g, RepKind::fundamental);
  const RepBasis& fb = rep_basis(g, RepKind::antifundamental);
  check_rep(f, adj);
  check_rep(fb, adj);
  CHECK(f.complex && fb.complex);
  CHECK(same(sparse(f.metric), eye(n)) && same(sparse(fb.metric), eye(n)));
  // i T_A on the fundamental, -(i T_A)^T on the antifundamental.
  for (std::size_t a = 0; a < t.size() && a < f.generators.size(); ++a) {
    CHECK(same(sparse(f.generators[a]), times(QI::i(), t[a])));
    CHECK(same(sparse(fb.generators[a]), times(-QI::i(), tr(t[a]))));
  }
  CHECK_THROWS(rep_basis(g, RepKind::vector), std::invalid_argument);
  CHECK_THROWS(rep_basis(g, RepKind::spinor), std::invalid_argument);
  CHECK_THROWS(rep_basis(g, RepKind::charge, Rational(1)), std::invalid_argument);
}

void symplectic_factor(int n) {
  const GroupFactor g = make(GroupType::sp, n, "flavour", Role::flavour);
  const RepBasis& adj = rep_basis(g, RepKind::adjoint);
  check_rep(adj, adj);
  CHECK(adj.dim == n * (2 * n + 1));
  const RepBasis& f = rep_basis(g, RepKind::fundamental);
  const RepBasis& fb = rep_basis(g, RepKind::antifundamental);
  check_rep(f, adj);
  check_rep(fb, adj);
  CHECK(f.dim == 2 * n && fb.dim == 2 * n);
  CHECK(!f.complex && !fb.complex);
  const SM omega = sparse(f.metric);
  CHECK(same(tr(omega), times(QI(-1), omega)));
  CHECK(same(mul(omega, omega), times(QI(-1), eye(2 * n))));
  // Each adjoint matrix: Hermitian, with X^T Omega + Omega X = 0; trace form diagonal and invertible.
  for (const auto& xd : adj.adjoint_matrices) {
    const SM x = sparse(xd);
    CHECK(same(tr(x, true), x));
    CHECK(zero(plus(mul(tr(x), omega), mul(omega, x))));
  }
  const auto& t = adj.adjoint_matrices;
  for (std::size_t a = 0; a < t.size(); ++a) {
    for (std::size_t b = 0; b < t.size(); ++b) {
      CHECK(trace(mul(sparse(t[a]), sparse(t[b]))) == adj.metric.at(static_cast<int>(a), static_cast<int>(b)));
    }
  }
  for (std::size_t a = 0; a < t.size(); ++a) {
    CHECK(!adj.metric.at(static_cast<int>(a), static_cast<int>(a)).is_zero());
    CHECK(same(sparse(f.generators[a]), times(QI::i(), sparse(t[a]))));
  }
  if (n == 1) {
    // Sp(1) = SU(2): the same basis.
    const RepBasis& su2 = rep_basis(make(GroupType::su, 2), RepKind::adjoint);
    for (std::size_t a = 0; a < 3; ++a) CHECK(adj.adjoint_matrices[a] == su2.adjoint_matrices[a]);
  }
}

void u1_factor() {
  const GroupFactor g = make(GroupType::u1, 0, "charge", Role::global);
  const RepBasis& adj = rep_basis(g, RepKind::adjoint);
  check_rep(adj, adj);
  CHECK(adj.dim == 1);
  for (const Rational& q : {Rational(0), Rational(1), Rational(-2), Rational(1, 3)}) {
    const RepBasis& r = rep_basis(g, RepKind::charge, q);
    check_rep(r, adj);
    CHECK(r.dim == 1);
    CHECK(r.charge == q);
    CHECK(r.complex == !q.is_zero());
    CHECK(same(sparse(r.metric), eye(1)));
    CHECK(r.generators.size() == 1 && r.generators[0].at(0, 0) == QI(Rational(0), q));
  }
  CHECK(&rep_basis(g, RepKind::charge, Rational(2)) == &rep_basis(g, RepKind::charge, Rational(4, 2)));
  CHECK(&rep_basis(g, RepKind::charge, Rational(2)) != &rep_basis(g, RepKind::charge, Rational(3)));
  CHECK_THROWS(rep_basis(g, RepKind::fundamental), std::invalid_argument);
  CHECK_THROWS(rep_basis(g, RepKind::vector), std::invalid_argument);
}

}  // namespace

int main() {
  for (int d = 1; d <= 16; ++d) spin_factor(d);
  for (int n = 1; n <= 6; ++n) so_factor(n);
  for (int n = 1; n <= 5; ++n) {
    unitary_factor(GroupType::su, n);
    unitary_factor(GroupType::u, n);
  }
  for (int n = 1; n <= 3; ++n) symplectic_factor(n);
  u1_factor();
  // A charge only with the charge kind; the name and role of a factor are part of its identity.
  CHECK_THROWS(rep_basis(make(GroupType::su, 2), RepKind::fundamental, Rational(1)), std::invalid_argument);
  const RepBasis& a = rep_basis(make(GroupType::so, 3, "first"), RepKind::vector);
  const RepBasis& b = rep_basis(make(GroupType::so, 3, "second"), RepKind::vector);
  CHECK(a.group.name == "first" && b.group.name == "second");
  CHECK(a.generators.size() == b.generators.size());
  CHECK_THROWS(rep_basis(make(GroupType::spin, 17), RepKind::spinor), std::invalid_argument);
  return tensor_test::finish("tensor_basis");
}
