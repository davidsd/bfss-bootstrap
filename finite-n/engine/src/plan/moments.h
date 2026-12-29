#pragma once
// Operators read into key coordinates (docs/ROWS.md "Key coordinates"; docs/GRAM.md §4): every sector read at its
// probes as the rows step read it, in dual coordinates (a probe's value, twisted by i^-e(q)) or member coordinates
// (E^-1 v, intrinsic to the members), then reduced onto the keys the state's non-scalar symmetries keep. Shared by the
// rows step and every later step that evaluates operators (quotient, Gram), which rebuild the reading from the rows
// payload's `coordinates` section. Model-independent.
#include <cstddef>
#include <cstdint>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "exact/rational.h"
#include "plan/monomials.h"
#include "plan/operators.h"
#include "plan/plan.h"
#include "plan/sectors.h"
#include "plan/symmetries.h"
#include "tensor/modp.h"

namespace mqm::plan {

struct SectorReading {
  const Plan* plan = nullptr;
  std::map<std::string, std::size_t> index;     // label -> sector, for the sectors with keys
  std::vector<std::int64_t> offset;             // first key of each sector
  std::vector<std::unique_ptr<SectorBasis>> bases;
  std::vector<std::unique_ptr<PivotBasis>> pivots;  // each sector's probes
  // per sector, the basis U (r x r') of the keys fixed by the state's non-scalar symmetries, empty when there is none:
  // a vector c on the sector's full keys reads U^T c on its reduced keys
  std::vector<std::vector<std::vector<std::uint64_t>>> reduce;
  std::vector<int> reduced;                     // per sector: its number of reduced keys
  // per sector: keys in the dual basis of its probes (monomials with a phase, rational points), twist[s][q] = i^-e(q)
  std::vector<char> dual;
  std::vector<std::vector<std::uint64_t>> twist;
  exact::Rational max_weight;
};

// The label of the sector of letter counts `counts` (docs/FILE_FORMATS.md §6).
std::string sector_label(const Plan& plan, const std::vector<int>& counts);

// A term's letters onto a sector layout: the k-th written occurrence of letter L takes L's k-th position (its labels
// mapped into `relabel`). True when the permutation of the fermion occurrences from written to position order is odd
// (the term, a graded-symmetric product in written order, is then minus its position-order reading).
bool place_letters(const Plan& plan, const SectorLayout& lay, const CompiledTerm& t, std::map<int, int>& relabel);

// A vector's coordinates on sector s's (unreduced) keys from its values v at the sector's probes.
std::vector<std::uint64_t> sector_coords(const modp::Fp& f, const SectorReading& S, std::size_t s,
                                         const std::vector<std::uint64_t>& v);

// The key coordinates (sparse, ascending keys) of an invariant operator given as terms (Weyl symbols: letters in
// written order, read graded-symmetric), each term's sector part read at its sector's probes; terms in sectors without
// keys vanish. Throws std::logic_error for a term heavier than the sectors' cutoff.
std::vector<std::pair<std::int64_t, std::uint64_t>> evaluate_terms(const modp::Fp& f, const SectorReading& S,
                                                                   const std::vector<CompiledTerm>& terms);

// The sectors as the rows payload's `coordinates` section records them (docs/FILE_FORMATS.md §11.6), over field `f`:
// dual sectors at their recorded probes, member sectors at the keys' probes (or found from the members), the keys
// reduced by `actions` (plan::nonscalar_actions). Throws std::runtime_error when the section disagrees with the keys
// (a label, or a reduced count).
SectorReading read_sectors(const modp::Fp& f, const Plan& plan, const KeysRecord& keys, const std::string& coordinates,
                           const std::vector<SymmetryAction>& actions, int threads);

}  // namespace mqm::plan
