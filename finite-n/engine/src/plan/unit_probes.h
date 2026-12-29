#pragma once
// A sector's keys certified by the units' products (the operators are known, so their products can stand in for random
// draws). A sector's keys are the coefficients of r probe monomials (the dual reading, plan/moments.h); they
// must be independent on the sector's invariants. The leading parts of the products <u_a^dagger ._R u_b> of the units
// whose contents add up to the sector span those invariants (measured: SU(2) L12 and L13 every key of all 45 sectors,
// tests/unit/units/gram_span; L14 X^2 psi^8 all 111), so r candidate monomials on which the products' values have rank r
// are certified with no family draw: no draw tail (L14 X^2 psi^8: 1,235 s of draws stalled at rank 100 of 111).
// The candidates are phased monomials (monomial_phase >= 0) from the supports of family draws, which only propose
// monomials here and certify nothing; the products are valued by plan::gram_entries over a reader holding this sector
// alone (its terms landing elsewhere are not valued).
#include <cstdint>
#include <string>
#include <vector>

#include "model/ast.h"
#include "model/expand.h"
#include "plan/casimirs.h"
#include "plan/gram.h"
#include "plan/monomials.h"
#include "plan/plan.h"

namespace mqm::plan {

struct UnitProbes {
  std::vector<Monomial> probes;       // `target` monomials, cheapest first by arrangements (empty: not certified)
  std::int64_t rank = 0;              // the products' rank on the candidates
  std::int64_t candidates = 0;        // candidate monomials valued
  std::int64_t products = 0;          // product entries landing in the sector
  double seconds = 0, gram_seconds = 0;
};

// `blocks`: every block's units (GramBlock, as the Gram step builds them); `counts` and `label`: the sector; `target`:
// its key count (the characters'). Candidates come in rounds (2 x target + 16 more each, at most `rounds`) until the
// products' rank reaches `target`; the probes are then the pivot columns of the products' values, columns in
// increasing arrangements. Returns rank < target when the products or the candidates fall short.
UnitProbes certify_probes_by_units(const modp::Fp& f, const model::Model& model, const model::ExpandedModel& ex,
                                   const Plan& plan, const Casimirs& cas, const std::vector<GramBlock>& blocks,
                                   const std::vector<int>& counts, const std::string& label, std::int64_t target,
                                   std::uint64_t seed, int threads, int rounds = 4);

}  // namespace mqm::plan
