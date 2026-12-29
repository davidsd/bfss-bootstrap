#pragma once
// A block's middle form on one plan factor's open letters in WEIGHT COORDINATES (docs/GRAM.md §4.2, revised 2026-10-07):
// the pairing < x, D P y > = sum_a x_a D_a (P y)_a of a bra half vector x (an open polynomial's coefficients at real
// monomials, computed over the conjugate field: the bra's conjugate) and a ket half vector y through the projector P
// onto lambda's part, computed as (U' T' x)^T H (U T y), never as P's real columns (dense on spinor letters: measured 948
// entries at 12 ms each on V x Lambda^4 S).
// - T re-expresses the ket's open polynomial in the weight variables of plan::SlotWeights over the field: x_c = sum_w
//   Winv[w][c] y_w per letter (a fermion letter's Grassmann product gives minors); a real monomial becomes about 2 weight
//   monomials per vector slot and 4 per spinor slot. T' does the same for the bra over the conjugate field (its weight
//   basis there: the same Cartan generators), so that the bra side is the ket side's complex conjugate.
// - Per weight space of either side (built on first touch, exact, thread safe): U the reduced left joint kernel of
//   (Z_o - e_o(lambda)), Z the factor's Casimirs and Pfaffians in that side's weight basis (plan::OpenOperators over its
//   field), V the right kernel normalized to U V = 1; a real form keeps lambda-bar as well; irreps no operator separates
//   from lambda stay, as in plan::OpenProjector.
// - D P = U'^T H U with H = V'^T D_m V, D_m the form D between the two sides' weight variables (per letter the permanent,
//   or for a fermion letter the determinant, of W'^T g W on the components; it maps each ket weight space into one bra
//   weight space).
// A real monomial's coordinates on either side (its column) are cached up to a bound. The Casimir-product projector
// (plan::OpenProjector) is the independent reference. Model-independent.
#include <cstdint>
#include <memory>
#include <utility>
#include <vector>

#include "group/characters.h"
#include "plan/casimirs.h"
#include "plan/open_content.h"
#include "plan/plan.h"
#include "plan/slot_weights.h"
#include "tensor/modp.h"

namespace mqm::plan {

class OpenCoordinates {
 public:
  // Packed real monomials as plan::OpenProjector::pack: component k (letters in order, each letter's components
  // ascending) in bits [5k, 5k + 5).
  using Key = unsigned __int128;
  using Column = std::vector<std::pair<std::uint32_t, std::uint64_t>>;  // (coordinate, value), ascending coordinates

  // `letters`: the open letters of plan factor `factor`; lambda an irrep of the census group (its labels on the factor's
  // census factors matter); real_form: lambda-bar's part as well. sw over f and swc over fc = modp::conjugate(f) (the
  // same plan). Throws std::invalid_argument when lambda does not occur in the open letters, a letter has more than 32
  // components, the monomials pack into more than 25 slots, or there are more than 2^24 of them.
  OpenCoordinates(const modp::Fp& f, const modp::Fp& fc, const Plan& plan, const Casimirs& cas, const SlotWeights& sw,
                  const SlotWeights& swc, int factor, const std::vector<OpenLetter>& letters, const group::Irrep& lambda,
                  bool real_form);
  ~OpenCoordinates();

  std::size_t slots() const;   // components per monomial
  bool identity() const;       // P = 1 (lambda's part is all of the open letters): pair raw vectors through D
  // a separating operator is a Pfaffian (no root-basis form for its rows: a projector of real columns pairs these instead)
  bool pfaffian() const;
  // the coordinates span lambda alone (every other irrep of the open letters separated by an operator, and no real form):
  // then an invariant pairing is a scalar on them (Schur), as closed contractions use
  bool pure() const;
  std::uint64_t weight(Key a) const;  // D at a real monomial (Fischer weights: alpha! per bosonic letter, the metric)
  // The coordinates of real monomial a: side 0 (a ket) H U T e_a, side 1 (a bra) U' T' e_a, so that
  // < x, D P y > = sum_c X_c Z_c with X = sum_a x_a column(1, a) and Z = sum_b y_b column(0, b). Thread safe.
  std::shared_ptr<const Column> column(int side, Key a);
  // The same for a WEIGHT monomial m of that side (its weight basis: f's on side 0, the conjugate field's on side 1; packed
  // as the real ones): side 0 H U e_m, side 1 U' e_m, one weight space's kernel block, no expansion. Not cached here (a
  // column is at most that space's coordinates). Thread safe.
  std::shared_ptr<const Column> wcolumn(int side, Key m);
  // The weight monomials (packed) of the weight space holding weight monomial m on a side; and for a ket weight monomial,
  // those of the bra space its D-partners lie in (where that ket space's H block lands). Empty when m is no monomial.
  std::vector<Key> space_monomials(int side, Key m) const;
  std::vector<Key> partner_monomials(Key ket_m) const;
  std::uint32_t coordinates() const;  // coordinate ids handed out so far (every column's ids are below it)

  // work counters
  std::size_t spaces() const;         // weight spaces of the open letters (one side)
  std::size_t spaces_built() const;   // both sides
  double seconds_spaces() const;      // building them (kernels, H)
  double column_entries() const;      // entries of the columns built (both sides)
  std::size_t columns_built() const;
  std::size_t columns_refused() const;  // built while the cache budget was full (not kept: built again at the next use)
  std::size_t columns_kept() const;     // entries in the column caches now
  void clear_columns();  // empties the column caches and their budget (the Gram: at each landed sector)
  // Drops every weight space built (kernels, V, H) and their coordinate ids, the columns too: the next use builds them
  // again, with new ids. Only while no thread uses the coordinates, and nothing kept may hold their ids or columns (the
  // Gram: at each landed sector, its thread caches dropped there as well).
  void clear_spaces();
  double space_bytes() const;  // bytes held by the weight spaces built (U, V, H)
  double monomials() const;           // of the open letters
  double kernel_cube() const;         // sum over one side's weight spaces of n_w^3

 private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

}  // namespace mqm::plan
