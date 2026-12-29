#pragma once
// Explicit exact bases of the primitive representations, the "planner's basis" of docs/MODEL_FORMAT.md §4 and §10.
// Every number is exact (Q(i)); no basis needs a square root.
#include <vector>

#include "exact/dense.h"
#include "exact/rational.h"
#include "group/group.h"

namespace mqm::tensor {

struct RepBasis {
  group::GroupFactor group;
  group::RepKind kind = group::RepKind::vector;
  exact::Rational charge;  // RepKind::charge only
  int dim = 0;             // group::dimension(group, kind)
  // True for the fundamental and antifundamental of SU(n) and U(n) and for charge(q) with q != 0: a letter in such a
  // representation is complex and names its conjugate letter (docs/MODEL_FORMAT.md §3, conjugate=), whose matching
  // component is the same index of the conjugate representation.
  bool complex = false;

  // The metric g that contracts two indices of this representation (docs/MODEL_FORMAT.md §4, "Contraction", and §10.3),
  // in this basis; invertible, entries rational:
  //   - vector of SO(n) and Spin(d), the real spinor module, the adjoint of SO(n), the fundamental of SO(n): delta;
  //   - adjoint of SU(n), U(n) and Sp(n): the trace form g_AB = Tr(T_A T_B) of adjoint_matrices;
  //   - fundamental of Sp(n): the symplectic form Omega (as tensor/primitives.h omega_tensor);
  //   - fundamental and antifundamental of SU(n) and U(n), and charge(q): delta, pairing an index with the same index
  //     of the conjugate representation.
  //   - the commutant index of Spin(d) (group::RepKind::commutant): delta.
  exact::DenseMatrix metric;
  exact::DenseMatrix inverse_metric;

  // The adjoint only: the basis T_0 ... T_{dim-1} as matrices of the defining representation.
  //   - SU(n): for each pair i < j in the order (0,1), (0,2), ..., (n-2,n-1), first E_ij + E_ji, then
  //     -i (E_ij - E_ji); after all pairs, diag(1, ..., 1, -k, 0, ..., 0) with k ones, for k = 1..n-1. All Hermitian
  //     and traceless; the trace form is diagonal with entries 2, 2, ..., k(k+1).
  //   - U(n): the same, then the identity (trace form entry n).
  //   - SO(n): E_ij - E_ji for i < j in the same order (real antisymmetric).
  //   - Sp(n): a fixed rational basis of the Hermitian 2n x 2n matrices X with X^T Omega + Omega X = 0, with its trace
  //     form, documented in the implementation.
  // (A model may instead write SU(2) as an SO(3) vector, as the old engine did; docs/MODEL_FORMAT.md §9.1.)
  std::vector<exact::DenseMatrix> adjoint_matrices;

  // The factor's Lie algebra acting on this representation: lie_algebra_dimension(group) matrices of size dim x dim,
  // in one fixed basis of the algebra per factor, so that the same index is the same generator in every
  // representation of that factor:
  //   - Spin(d) and SO(d): M^{IJ} = E_IJ - E_JI on the vector, Sigma^{IJ} of tensor/clifford.h on the spinor module and
  //     its halves, and the commutator action on the adjoint, for I < J in the order of spin_generators;
  //   - SU(n), U(n), Sp(n): i T_A on the fundamental, -(i T_A)^T on the antifundamental, and the commutator action on
  //     the adjoint, in the order of adjoint_matrices;
  //   - U(1): the 1 x 1 matrix i q on charge(q);
  //   - the commutant index of Spin(d): zero matrices, since the commutant commutes with every gamma.
  // Each generator G preserves the metric: G^T g + g G = 0 for the real representations, and the conjugate pairing for
  // the complex ones.
  std::vector<exact::DenseMatrix> generators;
};

// The basis of one primitive representation. Deterministic; built once per (group, kind, charge) and cached; the
// reference stays valid for the life of the program. Throws std::invalid_argument for a kind the group does not have.
const RepBasis& rep_basis(const group::GroupFactor& g, group::RepKind kind,
                          const exact::Rational& charge = exact::Rational(0));

}  // namespace mqm::tensor
