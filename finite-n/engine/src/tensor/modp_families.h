#pragma once
// Spanning families of each group factor's invariant tensors on a sector's slots (docs/KEYS.md, "families";
// docs/DESIGN.md §4.2). A member is a list of network nodes (tensor/modp_primitives.h) whose open labels are exactly the slots'
// labels. Members are drawn from a seeded generator, so a run is reproducible; the step certifies the rank they reach.
//
// Calculi, chosen from the factor's type and the slots' representation kinds (never from a model name):
//   - Spin(d), SO(d): spinor slots (whole, or a half through its inclusion into the module) paired into gamma chains
//     (each chain a product of Gamma[I] between the pair times one element of the Spin(d) commutant, the matrices
//     commuting or anticommuting with every gamma: modp::spin_commutant; its vector indices either vector slots or
//     internal indices shared with another chain); the remaining vector slots paired by the metric, with at most one
//     epsilon over d of them. This spans every invariant for any d and any spinor type (real, complex, quaternionic):
//     an epsilon with legs on chain indices is a chain times the orientation, an element of that commutant (see
//     member_orthogonal). A commutant index (Spin(d) acts trivially on it) takes a unit vector.
//   - SU(n), U(n): adjoint slots in trace cycles of the defining representation (the unitary calculus that the old
//     SU(N) builder used; measured faster than the SO(3) route for SU(2), 2026-10-05); fundamental slots paired with
//     antifundamental slots by the metric.
//   - U(1): a charge slot is one complex component; the member is its unit node (neutrality comes from the sector).
#include <vector>

#include "exact/rational.h"
#include "group/characters.h"
#include "group/group.h"
#include "tensor/modp.h"
#include "tensor/modp_network.h"

namespace mqm::modp {

struct Slot {
  int label = 0;                       // the letter tensor's index label for this factor
  group::RepKind kind = group::RepKind::vector;
  exact::Rational charge;              // RepKind::charge only
};

// One random member of the factor's family on `slots`, as network nodes with fresh internal labels taken from
// `next_label` (incremented). Returns false when the factor has no member on these slots (an odd number of spinors, a
// lone SU(n) adjoint, unmatched fundamentals) or when the kinds are not supported yet (throws std::invalid_argument for
// those, naming them). With `restriction` (a subgroup state on a Spin(d) or SO(d) factor) the member may carry the
// blocks' projectors and volume forms, so that the family spans the subgroup's invariants.
// `tail_shapes`: the Spin(d) / SO(d) chains drawn with more gamma indices (a vector line joins a chain 3 times in 4, up to
// two links per chain on average), for the last directions of a sector whose ordinary draws stall: measured 2026-10-08,
// SU(2) L14 X^2 psi^8 (rank 111), ordinary draws stall at rank 100 after ~190 draws, these reach 111 in 143 draws; drawn
// always they cost 36-72x on ordinary fermion sectors (Pi X psi^6: 0.2 -> 14.4 s), so only after a stall.
bool random_member(const Fp& f, const group::GroupFactor& g, const std::vector<Slot>& slots, Rng& rng, int& next_label,
                   std::vector<Tensor>& nodes, const group::Restriction* restriction = nullptr, bool tail_shapes = false);

}  // namespace mqm::modp
