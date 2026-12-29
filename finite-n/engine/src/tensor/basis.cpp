// Exact bases of the primitive representations (docs/MODEL_FORMAT.md §4, §10.3, §10.4).
//
// The adjoint bases, as matrices of the defining representation:
//   - SO(n) and Spin(n): M^{IJ} = E_IJ - E_JI for I < J in the order (0,1), (0,2), ..., (n-2,n-1). Trace form
//     Tr(M_A M_B) = -2 delta_AB; the contraction metric of the adjoint is delta (tensor/basis.h).
//   - SU(n): for each pair i < j in that order, E_ij + E_ji and then -i (E_ij - E_ji); after all pairs,
//     diag(1, ..., 1, -k, 0, ..., 0) with k ones, for k = 1..n-1. U(n): the same, then the identity.
//   - Sp(n), the compact symplectic group USp(2n), with the symplectic form
//       Omega = [[0, 1_n], [-1_n, 0]]   (Omega_{k, n+k} = 1, Omega_{n+k, k} = -1).
//     Its Lie algebra is {X Hermitian, X^T Omega + Omega X = 0} = {[[A, B], [conj(B), -A^T]] : A Hermitian, B complex
//     symmetric}, of dimension n(2n+1). The basis, in this order:
//       1. for k = 0..n-1, on the coordinates (k, n+k), the Pauli matrices sigma_1, sigma_2, sigma_3:
//            E_{k,n+k} + E_{n+k,k},   -i E_{k,n+k} + i E_{n+k,k},   E_{k,k} - E_{n+k,n+k};
//       2. for each pair i < j in the order (0,1), (0,2), ..., (n-2,n-1), with S = E_ij + E_ji and D = E_ij - E_ji:
//            A = S:          S (+) -S                     (upper-left block S, lower-right block -S),
//            A = -i D:       -i D (+) -i D,
//            B = S:          off-diagonal blocks S and S,
//            B = -i S:       upper-right block -i S, lower-left block i S.
//     The trace form Tr(T_A T_B) is diagonal: 2 for the 3n matrices of part 1, 4 for those of part 2. For n = 1 the
//     basis is sigma_1, sigma_2, sigma_3: the SU(2) basis above, as Sp(1) = SU(2).
//     The fundamental and the antifundamental of Sp(n) both contract with Omega (for T in the algebra,
//     T Omega + Omega T^T = 0 as well, since Omega^2 = -1).
//   - U(1): the 1 x 1 matrix 1, so that i T is the generator i q of charge(q) at q = 1.
//
// The generators of a factor are one fixed basis X_A of its Lie algebra: X_A = M_A for SO(n) and Spin(n), X_A = i T_A
// for SU(n), U(n), Sp(n) and U(1). On the adjoint, X_A acts by the commutator: [X_A, T_B] = sum_C (G_A)_CB T_C, the
// coefficients found with the inverse of the trace form and then checked exactly.
//
// Every basis is verified exactly before it is returned: sizes, the metric times its inverse, the defining properties
// of the adjoint matrices, and the invariance of the metric under every generator.
#include "tensor/basis.h"

#include <map>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "tensor/clifford.h"
#include "tensor/sparse_qi.h"

namespace mqm::tensor {

namespace {

using detail::SparseQI;
using exact::DenseMatrix;
using exact::QI;
using exact::Rational;
using group::GroupType;
using group::RepKind;

[[noreturn]] void fail(const group::GroupFactor& g, const std::string& what) {
  throw std::logic_error("basis: " + group::display_name(g) + " fails verification: " + what);
}

SparseQI unit(int n, int r, int c, const QI& v) {
  SparseQI m(n, n);
  m.row[static_cast<std::size_t>(r)].emplace_back(c, v);
  return m;
}

SparseQI sum(const SparseQI& a, const SparseQI& b) { return detail::add(a, b); }

std::vector<SparseQI> so_basis(int n) {
  std::vector<SparseQI> out;
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) out.push_back(sum(unit(n, i, j, QI(1)), unit(n, j, i, QI(-1))));
  }
  return out;
}

std::vector<SparseQI> su_basis(int n, bool with_identity) {
  const QI i = QI::i();
  std::vector<SparseQI> out;
  for (int a = 0; a < n; ++a) {
    for (int b = a + 1; b < n; ++b) {
      out.push_back(sum(unit(n, a, b, QI(1)), unit(n, b, a, QI(1))));
      out.push_back(sum(unit(n, a, b, -i), unit(n, b, a, i)));
    }
  }
  for (int k = 1; k < n; ++k) {
    SparseQI h(n, n);
    for (int a = 0; a < k; ++a) h.row[static_cast<std::size_t>(a)].emplace_back(a, QI(1));
    h.row[static_cast<std::size_t>(k)].emplace_back(k, QI(-k));
    out.push_back(std::move(h));
  }
  if (with_identity) out.push_back(SparseQI::identity(n));
  return out;
}

SparseQI omega_matrix(int n) {
  SparseQI w(2 * n, 2 * n);
  for (int k = 0; k < n; ++k) {
    w.row[static_cast<std::size_t>(k)].emplace_back(n + k, QI(1));
    w.row[static_cast<std::size_t>(n + k)].emplace_back(k, QI(-1));
  }
  return w;
}

std::vector<SparseQI> sp_basis(int n) {
  const int m = 2 * n;
  const QI i = QI::i();
  std::vector<SparseQI> out;
  for (int k = 0; k < n; ++k) {
    out.push_back(sum(unit(m, k, n + k, QI(1)), unit(m, n + k, k, QI(1))));
    out.push_back(sum(unit(m, k, n + k, -i), unit(m, n + k, k, i)));
    out.push_back(sum(unit(m, k, k, QI(1)), unit(m, n + k, n + k, QI(-1))));
  }
  for (int a = 0; a < n; ++a) {
    for (int b = a + 1; b < n; ++b) {
      // A = S: S (+) -S.
      out.push_back(sum(sum(unit(m, a, b, QI(1)), unit(m, b, a, QI(1))),
                        sum(unit(m, n + a, n + b, QI(-1)), unit(m, n + b, n + a, QI(-1)))));
      // A = -i D: -i D (+) -i D.
      out.push_back(sum(sum(unit(m, a, b, -i), unit(m, b, a, i)), sum(unit(m, n + a, n + b, -i), unit(m, n + b, n + a, i))));
      // B = S.
      out.push_back(sum(sum(unit(m, a, n + b, QI(1)), unit(m, b, n + a, QI(1))),
                        sum(unit(m, n + a, b, QI(1)), unit(m, n + b, a, QI(1)))));
      // B = -i S: upper-right -i S, lower-left i S.
      out.push_back(sum(sum(unit(m, a, n + b, -i), unit(m, b, n + a, -i)), sum(unit(m, n + a, b, i), unit(m, n + b, a, i))));
    }
  }
  return out;
}

// The adjoint basis T_A of the factor (as defining-representation matrices) and the generators X_A there.
struct Algebra {
  std::vector<SparseQI> basis;       // T_A
  std::vector<SparseQI> generators;  // X_A
};

Algebra algebra_of(const group::GroupFactor& g) {
  Algebra a;
  switch (g.type) {
    case GroupType::spin:
    case GroupType::so:
      a.basis = so_basis(g.n);
      a.generators = a.basis;
      return a;
    case GroupType::su:
    case GroupType::u:
      a.basis = su_basis(g.n, g.type == GroupType::u);
      break;
    case GroupType::sp:
      a.basis = sp_basis(g.n);
      break;
    case GroupType::u1:
      a.basis = {SparseQI::identity(1)};
      break;
  }
  for (const auto& t : a.basis) a.generators.push_back(detail::scale(QI::i(), t));
  return a;
}

DenseMatrix trace_form(const std::vector<SparseQI>& t) {
  const int dim = static_cast<int>(t.size());
  DenseMatrix k(dim, dim);
  for (int a = 0; a < dim; ++a) {
    for (int b = 0; b < dim; ++b) {
      k.at(a, b) = detail::trace_of_product(t[static_cast<std::size_t>(a)], t[static_cast<std::size_t>(b)]);
    }
  }
  return k;
}

bool is_diagonal(const DenseMatrix& m) {
  for (int r = 0; r < m.rows; ++r) {
    for (int c = 0; c < m.cols; ++c) {
      if (r != c && !m.at(r, c).is_zero()) return false;
    }
  }
  return true;
}

// The inverse, directly for a diagonal matrix; throws std::logic_error if singular.
DenseMatrix inverse_of(const DenseMatrix& m, const group::GroupFactor& g) {
  if (is_diagonal(m)) {
    DenseMatrix out(m.rows, m.cols);
    for (int r = 0; r < m.rows; ++r) {
      if (m.at(r, r).is_zero()) fail(g, "singular metric");
      out.at(r, r) = QI(1) / m.at(r, r);
    }
    return out;
  }
  try {
    return exact::inverse(m);
  } catch (const std::domain_error&) {
    fail(g, "singular metric");
  }
}

// The commutator action of the generators on the adjoint basis: (G_A)_CB = coefficient of T_C in [X_A, T_B].
std::vector<SparseQI> adjoint_action(const Algebra& alg, const group::GroupFactor& g) {
  const int dim = static_cast<int>(alg.basis.size());
  if (dim == 0) return {};
  const int n = alg.basis.front().rows;
  const DenseMatrix k = trace_form(alg.basis);
  const DenseMatrix kinv = inverse_of(k, g);
  const bool diagonal = is_diagonal(kinv);
  // For each position (r, c) of the defining matrices, the basis elements with a nonzero entry (c, r): then
  // Tr(Y T_D) = sum over the nonzero Y_rc of Y_rc (T_D)_cr.
  std::vector<std::vector<std::pair<int, QI>>> at_position(static_cast<std::size_t>(n) * static_cast<std::size_t>(n));
  for (int d = 0; d < dim; ++d) {
    const auto& t = alg.basis[static_cast<std::size_t>(d)];
    for (int c = 0; c < n; ++c) {
      for (const auto& [r, v] : t.row[static_cast<std::size_t>(c)]) {
        at_position[static_cast<std::size_t>(r) * static_cast<std::size_t>(n) + static_cast<std::size_t>(c)]
            .emplace_back(d, v);
      }
    }
  }
  std::vector<SparseQI> out(static_cast<std::size_t>(dim), SparseQI(dim, dim));
  std::vector<QI> tr(static_cast<std::size_t>(dim));
  for (int a = 0; a < dim; ++a) {
    // Column b of G_A, collected as rows of its transpose and transposed at the end.
    SparseQI transposed(dim, dim);
    for (int b = 0; b < dim; ++b) {
      const SparseQI y = detail::commutator(alg.generators[static_cast<std::size_t>(a)], alg.basis[static_cast<std::size_t>(b)]);
      for (auto& v : tr) v = QI();
      for (int r = 0; r < n; ++r) {
        for (const auto& [c, v] : y.row[static_cast<std::size_t>(r)]) {
          for (const auto& [d, tv] : at_position[static_cast<std::size_t>(r) * static_cast<std::size_t>(n) + static_cast<std::size_t>(c)]) {
            tr[static_cast<std::size_t>(d)] += v * tv;
          }
        }
      }
      auto& col = transposed.row[static_cast<std::size_t>(b)];
      SparseQI expansion(n, n);
      for (int c = 0; c < dim; ++c) {
        QI coef;
        if (diagonal) {
          coef = kinv.at(c, c) * tr[static_cast<std::size_t>(c)];
        } else {
          for (int d = 0; d < dim; ++d) coef += kinv.at(c, d) * tr[static_cast<std::size_t>(d)];
        }
        if (coef.is_zero()) continue;
        col.emplace_back(c, coef);
        expansion = detail::add(expansion, alg.basis[static_cast<std::size_t>(c)], coef);
      }
      if (!detail::equal(expansion, y)) fail(g, "a commutator leaves the span of the adjoint basis");
    }
    out[static_cast<std::size_t>(a)] = detail::transpose(transposed);
  }
  return out;
}

std::vector<DenseMatrix> dense_all(const std::vector<SparseQI>& v) {
  std::vector<DenseMatrix> out;
  out.reserve(v.size());
  for (const auto& x : v) out.push_back(detail::to_dense(x));
  return out;
}

std::vector<SparseQI> negative_transposes(const std::vector<SparseQI>& v) {
  std::vector<SparseQI> out;
  for (const auto& x : v) out.push_back(detail::scale(QI(-1), detail::transpose(x)));
  return out;
}

// The rows and columns of a spinor half: the indices where the (diagonal) orientation equals sign.
std::vector<int> half_indices(const CliffordModule& m, int sign, const group::GroupFactor& g) {
  const SparseQI w = detail::to_sparse(m.orientation);
  std::vector<int> idx;
  for (int p = 0; p < m.n; ++p) {
    const auto& row = w.row[static_cast<std::size_t>(p)];
    if (row.size() != 1 || row.front().first != p) fail(g, "the orientation is not diagonal");
    if (row.front().second == QI(sign)) idx.push_back(p);
    else if (!(row.front().second == QI(-sign))) fail(g, "the orientation has an entry other than +1 or -1");
  }
  if (2 * static_cast<int>(idx.size()) != m.n) fail(g, "the halves of the spinor module differ in size");
  return idx;
}

void verify(const RepBasis& r, const std::vector<SparseQI>& adjoint_basis) {
  const auto& g = r.group;
  const int dim = r.dim;
  if (r.metric.rows != dim || r.metric.cols != dim || r.inverse_metric.rows != dim || r.inverse_metric.cols != dim) {
    fail(g, "metric size");
  }
  const SparseQI metric = detail::to_sparse(r.metric);
  const SparseQI inv = detail::to_sparse(r.inverse_metric);
  if (!detail::equal(detail::multiply(metric, inv), SparseQI::identity(dim))) fail(g, "metric times its inverse");
  for (const auto& v : r.metric.a) {
    if (!v.is_real()) fail(g, "a metric entry is not rational");
  }
  if (static_cast<int>(r.generators.size()) != group::lie_algebra_dimension(g)) fail(g, "number of generators");
  for (const auto& x : r.generators) {
    if (x.rows != dim || x.cols != dim) fail(g, "generator size");
    const SparseQI s = detail::to_sparse(x);
    // Real representations: G^T g + g G = 0. Complex ones: the pairing with the conjugate, G^dagger g + g G = 0.
    const SparseQI left = detail::multiply(r.complex ? detail::conjugate_transpose(s) : detail::transpose(s), metric);
    if (!detail::is_zero(detail::add(left, detail::multiply(metric, s)))) fail(g, "a generator does not preserve the metric");
  }
  if (r.kind == RepKind::adjoint) {
    if (static_cast<int>(r.adjoint_matrices.size()) != dim) fail(g, "number of adjoint matrices");
    const bool hermitian = g.type == GroupType::su || g.type == GroupType::u || g.type == GroupType::sp ||
                           g.type == GroupType::u1;
    const SparseQI omega = g.type == GroupType::sp ? omega_matrix(g.n) : SparseQI();
    for (const auto& t : adjoint_basis) {
      if (hermitian) {
        if (!detail::equal(detail::conjugate_transpose(t), t)) fail(g, "an adjoint matrix is not Hermitian");
      } else if (!detail::equal(detail::transpose(t), detail::scale(QI(-1), t))) {
        fail(g, "an adjoint matrix is not real antisymmetric");
      }
      if (g.type == GroupType::su) {
        QI tr;
        for (int i = 0; i < t.rows; ++i) tr += detail::entry(t, i, i);
        if (!tr.is_zero()) fail(g, "an adjoint matrix is not traceless");
      }
      if (g.type == GroupType::sp) {
        const SparseQI cond = detail::add(detail::multiply(detail::transpose(t), omega), detail::multiply(omega, t));
        if (!detail::is_zero(cond)) fail(g, "an adjoint matrix is not in the symplectic algebra");
      }
    }
  } else if (!r.adjoint_matrices.empty()) {
    fail(g, "adjoint matrices outside the adjoint");
  }
}

std::unique_ptr<RepBasis> build(const group::GroupFactor& g, RepKind kind, const Rational& charge) {
  auto r = std::make_unique<RepBasis>();
  r->group = g;
  r->kind = kind;
  r->dim = group::dimension(g, kind);  // throws std::invalid_argument for a kind the group does not have
  if (kind == RepKind::charge) r->charge = charge;
  const int dim = r->dim;
  SparseQI metric = SparseQI::identity(dim);
  std::vector<SparseQI> adjoint_basis;
  std::vector<SparseQI> generators;
  switch (kind) {
    case RepKind::vector:
      generators = algebra_of(g).generators;
      break;
    case RepKind::spinor:
    case RepKind::spinor_plus:
    case RepKind::spinor_minus: {
      const CliffordModule& m = real_clifford_module(g.n);
      std::vector<DenseMatrix> sigma = spin_generators(m);
      if (kind == RepKind::spinor) {
        r->generators = std::move(sigma);
      } else {
        const std::vector<int> idx = half_indices(m, kind == RepKind::spinor_plus ? 1 : -1, g);
        for (const auto& s : sigma) generators.push_back(detail::restrict(detail::to_sparse(s), idx, idx));
      }
      break;
    }
    case RepKind::adjoint: {
      const Algebra alg = algebra_of(g);
      adjoint_basis = alg.basis;
      generators = adjoint_action(alg, g);
      if (g.type == GroupType::su || g.type == GroupType::u || g.type == GroupType::sp || g.type == GroupType::u1) {
        metric = detail::to_sparse(trace_form(alg.basis));
      }
      r->adjoint_matrices = dense_all(alg.basis);
      break;
    }
    case RepKind::fundamental:
    case RepKind::antifundamental: {
      const Algebra alg = algebra_of(g);
      generators = kind == RepKind::fundamental ? alg.generators : negative_transposes(alg.generators);
      r->complex = g.type == GroupType::su || g.type == GroupType::u;
      if (g.type == GroupType::sp) metric = omega_matrix(g.n);
      break;
    }
    case RepKind::charge:
      generators = {unit(1, 0, 0, QI(Rational(0), charge))};
      r->complex = !charge.is_zero();
      break;
    case RepKind::commutant:
      generators.assign(static_cast<std::size_t>(group::lie_algebra_dimension(g)), SparseQI(dim, dim));
      break;
  }
  if (kind != RepKind::spinor) r->generators = dense_all(generators);
  r->metric = detail::to_dense(metric);
  r->inverse_metric = inverse_of(r->metric, g);
  verify(*r, adjoint_basis);
  return r;
}

struct Key {
  std::string name;
  int type;
  int n;
  int role;
  int kind;
  Rational charge;
  bool operator<(const Key& o) const {
    if (std::tie(name, type, n, role, kind) != std::tie(o.name, o.type, o.n, o.role, o.kind)) {
      return std::tie(name, type, n, role, kind) < std::tie(o.name, o.type, o.n, o.role, o.kind);
    }
    return charge < o.charge;
  }
};

}  // namespace

const RepBasis& rep_basis(const group::GroupFactor& g, group::RepKind kind, const exact::Rational& charge) {
  if (kind != RepKind::charge && !charge.is_zero()) {
    throw std::invalid_argument("basis: a charge is given only with the charge kind");
  }
  const Key key{g.name, static_cast<int>(g.type), g.n, static_cast<int>(g.role), static_cast<int>(kind), charge};
  static std::mutex mutex;
  static std::map<Key, std::unique_ptr<RepBasis>> cache;
  {
    const std::lock_guard<std::mutex> lock(mutex);
    const auto it = cache.find(key);
    if (it != cache.end()) return *it->second;
  }
  std::unique_ptr<RepBasis> built = build(g, kind, charge);  // outside the lock: building may take a while
  const std::lock_guard<std::mutex> lock(mutex);
  const auto [it, inserted] = cache.emplace(key, std::move(built));
  (void)inserted;  // another thread may have built the same basis first; both are identical
  return *it->second;
}

}  // namespace mqm::tensor
