#pragma once
// The planner's primitive invariant tensors reduced modulo p, as network nodes (docs/KEYS.md; tensor/basis.h,
// tensor/clifford.h). Every key, row and Gram network is built from these and from letter tensors. Model-independent:
// the group factor and representation kinds come from the plan.
#include <vector>

#include "group/group.h"
#include "tensor/modp_network.h"

namespace mqm::modp {

// g(a, b): the metric that contracts two indices of the representation (tensor::RepBasis::metric), labels (la, lb).
Tensor metric(const Fp& f, const group::GroupFactor& g, group::RepKind kind, const exact::Rational& charge, int la,
              int lb);

// Gamma[I](a, b) of the real Clifford module of Spin(d) (tensor::real_clifford_module), labels (lI, la, lb).
Tensor gamma(const Fp& f, int d, int lI, int la, int lb);

// Commutant[r](a, b): the r-th commutant matrix of the real Clifford module of Spin(d) (tensor::commutant_tensor), labels
// (lr, la, lb), dims (k, n, n) with k = group::dimension(Spin(d), commutant). Throws std::invalid_argument when the
// module has no commutant matrix (k = 0).
Tensor commutant(const Fp& f, int d, int lr, int la, int lb);

// The commutant of Spin(d) on its real spinor module: the real n x n matrices that commute with every generator
// Sigma^{IJ} = Gamma[I] Gamma[J] / 2. They are the matrices that commute with every Gamma[I] (the identity and the
// Clifford commutant, Commutant[r]; the orientation for odd d) together with those that anticommute with every Gamma[I]
// (the orientation for even d; the extra complex structures of a complex module, e.g. two for d = 3, where the Spin(3)
// commutant is the quaternions and the Clifford commutant only C). Computed from the exact module, whose matrices are
// signed permutations: each condition M = +-Gamma[I] M Gamma[I] ties two entries of M by a sign, so a signed union-find
// over the entries gives a basis of matrices with entries 0, 1, -1 (each verified modulo p before it is returned).
// Element 0 is the identity. With the gamma chains it spans End(S): every Spin(d)-invariant tensor on spinor pairs and
// vectors is a contraction of chains Gamma[I_1] ... Gamma[I_k] M with deltas and at most one epsilon.
int spin_commutant_size(int d);
Tensor spin_commutant(const Fp& f, int d, int element, int la, int lb);

// The inclusion of a half of the spinor module of Spin(d) (d a multiple of 4; sign +1 for spinor_plus, -1 for
// spinor_minus) into the whole module: E(h, a) = 1 when component h of the half is component a of the module (the
// components where the diagonal orientation is `sign`, in increasing order, as tensor/basis.h), labels (lh, la).
Tensor spinor_half(const Fp& f, int d, int sign, int lh, int la);

// eps over the d vector indices of SO(d) or Spin(d) (eps[0, 1, ..., d-1] = 1; the vector metric is delta), as network
// nodes whose open labels are `legs` in order; internal labels are taken from `next_label`. One dense node of d^d entries
// when that is smallest, else a chain of d nodes through the subsets of indices used so far (node k maps a subset S of
// size k - 1 and an index I outside it to S + {I}, with the sign (-1)^#{J in S : J > I}), whose entries number
// sum_k C(d, k-1) d C(d, k). Throws std::invalid_argument when both forms exceed 2^24 entries.
std::vector<Tensor> epsilon(const Fp& f, int d, const std::vector<int>& legs, int& next_label);

// The same nodes with every sign +1: perm[i_1, ..., i_d] = 1 when (i_1, ..., i_d) is a permutation of 0..d-1 (the sum
// over the orderings of d legs, as epsilon is the signed sum).
std::vector<Tensor> permanent(const Fp& f, int d, const std::vector<int>& legs, int& next_label);

// (T_A)(i, j): the adjoint basis of SU(n) / U(n) / Sp(n) as matrices of the defining representation
// (tensor::RepBasis::adjoint_matrices), labels (lA, li, lj).
Tensor adjoint_in_defining(const Fp& f, const group::GroupFactor& g, int lA, int li, int lj);

}  // namespace mqm::modp
