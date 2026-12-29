#pragma once
// The census factors' quadratic Casimirs on open slots (docs/GRAM.md §2): what cuts a block's operators out of the
// candidates of its open content. Per census factor (group::SectorSpaces::group(): the plan's factors, a restricted one
// replaced by its blocks), its generators on each kind of its parent plan factor (tensor::rep_basis generators; a
// restricted block's are combinations of the parent's through the block's basis vectors), the inverse of their trace form
// on the parent's defining kind, and an irrep's Casimir eigenvalue in that normalization: kappa (lambda, lambda + 2 rho)
// plus kappa' |q|^2 for abelian coordinates, kappa calibrated on the defining kind's highest weight. Model-independent.
#include <cstddef>
#include <map>
#include <utility>
#include <vector>

#include "exact/dense.h"
#include "exact/rational.h"
#include "group/characters.h"
#include "plan/plan.h"
#include "tensor/modp.h"
#include "tensor/modp_network.h"

namespace mqm::plan {

class Casimirs {
 public:
  // Throws std::invalid_argument for a factor type without Casimirs here yet (U(n), U(1)).
  explicit Casimirs(const Plan& plan);

  const std::vector<group::GroupFactor>& census() const { return census_; }
  // the plan factor census factor c comes from
  int parent(std::size_t c) const { return parent_[c]; }
  // the number of generators of census factor c (0 for a trivial block)
  int generator_count(std::size_t c) const;
  // census factor c's generators on one slot of `kind` of its parent factor, as dim x dim exact matrices (G_A acting on
  // the slot's components), and g^{AB} of their trace form
  std::vector<exact::DenseMatrix> generators(std::size_t c, group::RepKind kind) const;
  const exact::DenseMatrix& inverse_form(std::size_t c) const { return inverse_form_[c]; }
  // lambda's Casimir eigenvalue on census factor c (lambda an irrep of the census group)
  exact::Rational eigenvalue(std::size_t c, const group::Irrep& lambda) const;

  // Spin(2r) census factors with r even (Spin(4), Spin(8), ...): the two chiral spinors, and every irrep and its image
  // under the outer automorphism, are distinct real irreps with one quadratic Casimir; the Pfaffian Casimir
  // Pf = (1 / (2^r r!)) eps_{a_1 ... a_2r} M_{a_1 a_2} ... M_{a_2r-1 a_2r} separates them. (For r odd the two are complex
  // conjugates, which a real form keeps together.) Needs the parent's spinor kind, where it is calibrated.
  int pfaffian_rank(std::size_t c) const { return pf_rank_[c]; }  // r, or 0 when the factor has none here
  // lambda's Pfaffian eigenvalue modulo f: kappa prod_i (lambda + rho)_i in the factor's orthogonal coordinates, kappa
  // calibrated on the parent's spinor kind at the weight (1/2, ..., 1/2) of the factor's planes (u_1, u_2), (u_3, u_4), ...
  std::uint64_t pfaffian_eigenvalue(const modp::Fp& f, std::size_t c, const group::Irrep& lambda) const;
  // census factor c's generator for the plane (a, b) of its basis, a < b (its index among generators(c, kind))
  static int pair_index(int d, int a, int b) { return a * d - a * (a + 1) / 2 + (b - a - 1); }

  // 2026-12-02, build n24: the cubic Casimir of an SU(n >= 3) census factor (not a restricted block),
  // C3 = sum_{A,B,C} d^{ABC} G_A G_B G_C with d^{ABC} = g^{AA'} g^{BB'} g^{CC'} tr(G_A' (G_B' G_C' + G_C' G_B')) on the
  // defining kind: totally symmetric and invariant, so C3 is central. Its value on an irrep is kappa3 p3(l), p3 the sum
  // of the cubes of the shifted traceless row lengths l_i = m_i - |m| / n + (n + 1) / 2 - i (C3 is odd under the
  // conjugation automorphism, p2 and constants are even: no such terms); kappa3 calibrated on the defining kind.
  // The SQUARE of C3 is what the open operators use (plan/open_operators.h): it separates irreps with one quadratic
  // Casimir value ((1 2 1) from (4 0 0) and (0 0 4) at SU(4): p2 = 29 for the three, p3 = 0, 72, -72) and, like the
  // quadratic Casimir, takes one value on an irrep and its conjugate (no sign convention of the slots' action enters).
  bool cubic(std::size_t c) const { return !cubic_form_[c].empty(); }
  const std::vector<exact::QI>& cubic_form(std::size_t c) const { return cubic_form_[c]; }  // d^{ABC} at (A n + B) n + C
  exact::Rational cubic_square_eigenvalue(std::size_t c, const group::Irrep& lambda) const;

 private:
  const Plan* plan_;
  std::vector<group::GroupFactor> census_;
  std::vector<int> parent_;
  std::vector<int> block_;                                      // the block of a restricted parent, else -1
  std::vector<std::vector<std::vector<exact::Rational>>> combo_;  // per census factor: generator -> parent coefficients
  std::vector<exact::DenseMatrix> inverse_form_;
  std::vector<exact::Rational> kappa_, kappa_abelian_;
  std::vector<int> pf_rank_;
  std::vector<std::vector<exact::QI>> cubic_form_;  // per census factor: d^{ABC}, empty without a cubic Casimir here
  std::vector<exact::QI> kappa3_;
  mutable std::map<std::pair<std::uint64_t, std::uint64_t>, std::vector<std::uint64_t>> pf_kappa_;  // per field, per factor
};

// The census factor c's Casimir acting on the open slots `slots` (labels of a network's open slots, each with its kind)
// of a network: the terms sum_{A,B} g^{AB} G_A^(r) G_B^(s) over slot pairs (r, s), each the network with generator nodes
// inserted (the slots' dual action: the network is an invariant on letters of those kinds), as networks over f.
struct OpenSlot {
  int label = 0;
  group::RepKind kind = group::RepKind::vector;
};
std::vector<std::vector<modp::Tensor>> casimir_terms(const modp::Fp& f, const Casimirs& cas, std::size_t c,
                                                     const std::vector<OpenSlot>& slots,
                                                     const std::vector<modp::Tensor>& nodes, int& next_label);

// The Pfaffian of census factor c (Casimirs::pfaffian_rank r > 0) acting on the open slots: per sequence (s_1, ..., s_r)
// of slots, the network with eps over the factor's 2r plane indices and M_{a_2k-1 a_2k} inserted on slot s_k (the
// slots' dual action, as casimir_terms), scaled by 1 / (2^r r!).
std::vector<std::vector<modp::Tensor>> pfaffian_terms(const modp::Fp& f, const Casimirs& cas, std::size_t c,
                                                      const std::vector<OpenSlot>& slots,
                                                      const std::vector<modp::Tensor>& nodes, int& next_label);

}  // namespace mqm::plan
