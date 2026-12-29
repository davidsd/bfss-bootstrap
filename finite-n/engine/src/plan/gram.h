#pragma once
// Gram entries (docs/GRAM.md §4): G(a, b) = < u_a^dagger ._R u_b > for the units of every block at once, as vectors over
// the keys of the sectors their Moyal terms land in, read at the rows' probes (plan::SectorReading).
//
// A term of the Moyal product of the bra (u_a daggered: letters to their daggers, coefficients conjugated, the fermions'
// order reversed) and the ket u_b is a set of contracted cross pairs (plan::cross_pairs). Its value at a monomial probe
// q of the sector it lands in factorizes over the plan's factors except through q's arrangements: with the grid split
// of that sector (plan/factored.h grid_pivot: the factor `a` with the most slots, a-tuples, b-tuples, the signed counts
// C_q), it is sum_{u, v} A(u) C_q(u, v) B(v), where A is factor a's value and B the product of the others'. A factor's
// value at a tuple t is the pairing of two HALF VECTORS: the bra's part valued at its free positions' values in t, with
// its contracted positions' factor legs and its open letters (as monomials) left free, and the ket's likewise, through
// the block's projector and the invariant form on the open letters (plan::OpenProjector) and the bracket's slot forms
// on the contracted legs. Parts are those of the units' shared factor bases (UnitBasis::factor_keys, parts_of), so a
// factor's values are computed once for every block of its factor key, and combined per block over its unit pairs.
// Model-independent.
#include <cstdint>
#include <functional>
#include <map>
#include <set>
#include <tuple>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "exact/qi.h"
#include "model/ast.h"
#include "model/expand.h"
#include "plan/casimirs.h"
#include "plan/moments.h"
#include "plan/monomials.h"
#include "plan/plan.h"
#include "plan/units.h"
#include "tensor/modp.h"

namespace mqm::plan {

// One SDP block key: an irrep's block (one per conjugate pair) and its contents of one scalar-sign key, in a fixed
// order (the entries' content indices).
struct GramBlock {
  const BlockUnits* units = nullptr;
  OpenContent R;
  group::Irrep lambda;
  std::vector<const UnitBasis*> contents;
};

// A block's entries per sector of its units' adapted bases (UnitBasis::sectors: the eigenspaces of the linear involutions
// fixing the block; real where an antiunitary fixes the rows). Different sectors pair to zero (the state is invariant) and
// are never valued. Per sector: per content its rows there; per content pair i <= j, per row pair (a, b) at
// a * rows[j] + b (only a <= b when i == j), the key vector (sparse, ascending keys) of < row_(i,a)^dagger ._R row_(j,b) >.
// split false: the rows were not single units' images; one sector "" of every unit (rows = units), the block unsplit.
struct GramValues {
  struct Pair {
    int i = 0, j = 0;
    std::vector<std::vector<std::pair<std::int64_t, std::uint64_t>>> entries;
  };
  struct Sector {
    std::string label;
    bool real = false;
    std::vector<int> rows;
    std::vector<Pair> pairs;
  };
  std::vector<Sector> sectors;
  bool split = true;
};

struct GramStats {
  std::int64_t tasks = 0, probes = 0, points = 0;             // (block, contents, Moyal term) landing in a keyed sector
  std::int64_t confirmed_entries = 0, reevaluated_entries = 0;  // a later prime: entries confirmed by probes, valued again
  std::int64_t half_vectors = 0, factor_values = 0, combines = 0;
  std::int64_t projectors = 0, projector_columns = 0;
  // landed sectors read at the rows' own probes, at weight-basis probes of their own, at real-basis probes of their own
  std::int64_t sectors_rows = 0, sectors_weight = 0, sectors_real = 0;
  std::int64_t sectors_cached = 0;  // sectors whose probes came from the per-item cache (no search)
  std::int64_t pairs_cached = 0;    // block content pairs whose entries came from the per-item cache (not valued)
  // Gram unit pairs valued (within a sector), unit pairs of the unsplit blocks' count, blocks left unsplit
  std::int64_t pairs = 0, pairs_unsplit = 0, blocks_unsplit = 0;
  double seconds_setup = 0, seconds_probes = 0, seconds_points = 0, seconds_coords = 0;
  // inside the probes (summed over threads): grid pivots, bra half vectors, projected kets (with the projector's
  // columns), the combine
  double seconds_pivots = 0, seconds_bras = 0, seconds_kets = 0, seconds_combine = 0;
  // finer (summed over threads): half vectors, coordinate transforms, the ket forms (images), the collection pass
  // (includes half vectors and transforms), the dots
  double seconds_half = 0, seconds_transform = 0, seconds_images = 0, seconds_collect = 0, seconds_dots = 0;
};

// The probe sets the searches found, independent of the prime (their monomials, their images' places, the basis read):
// shared by gram_entries over several primes of one stage, a later prime rebuilds their matrices only (no search).
struct GramProbeBook {
  struct Entry {
    std::vector<Monomial> q;
    std::vector<std::int64_t> image;
    bool weighty = false;
  };
  std::map<std::size_t, Entry> sectors;  // by landed sector (its SectorReading index: the same at every prime)
};
// The entries of every block at once over field f (S read over f too). With `book`, a landed sector it holds reads those
// probes (else searched, then recorded there). With `only`, only the tasks of its (block, pair index, landed sector)
// triples are valued (pair index: pairs i <= j in GramValues order); the other keys of the entries stay absent.
// A later prime's candidates (gram_entries_exact): per (block, pair index, landed sector, unit sector, entry) the entry's
// coefficients in that landed sector as the earlier primes reconstruct them (final or not), modulo this prime, by key; and
// the keys whose coefficients are not final.
struct GramCandidate {
  std::vector<std::pair<std::int64_t, std::uint64_t>> values;
  std::vector<std::int64_t> open;
  // of those, the keys whose candidate is likely not the coefficient (none, or a height within 8 bits of the earlier
  // primes' product): solved from probes of their own instead of checked
  std::vector<std::int64_t> tall;
};
using GramCandidates = std::map<std::tuple<int, std::size_t, std::size_t, std::size_t, std::size_t>, GramCandidate>;

std::vector<GramValues> gram_entries(const modp::Fp& f, const model::Model& model, const model::ExpandedModel& ex,
                                     const Plan& plan, const Casimirs& cas, const SectorReading& S,
                                     const std::vector<GramBlock>& blocks, int threads, GramStats* stats = nullptr,
                                     const std::string& cache_dir = {},  // per-item cache: each sector's probes (level-free)
                                     GramProbeBook* book = nullptr,
                                     const std::set<std::tuple<int, std::size_t, std::size_t>>* only = nullptr,
                                     // with `only`, the unit pairs to value: (block, pair index, landed sector, unit sector, entry in it)
                                     const std::set<std::tuple<int, std::size_t, std::size_t, std::size_t, std::size_t>>* only_entries = nullptr,
                                     // with `only_entries`, the coefficients the earlier primes reconstruct (GramCandidates): sectors
                                     // whose probes determine their keys value some probes only and confirm them there
                                     const GramCandidates* cands = nullptr);

// Exact entries: GramValues' shape, each key coefficient a value of Q(i) (measured on every model: a rational or i times
// one, at most 30 bits).
struct GramExact {
  struct Pair {
    int i = 0, j = 0;
    std::vector<std::vector<std::pair<std::int64_t, exact::QI>>> entries;
  };
  struct Sector {
    std::string label;
    bool real = false;
    std::vector<int> rows;
    std::vector<Pair> pairs;
  };
  std::vector<Sector> sectors;
  bool split = true;
};
struct GramExactStats {
  int primes = 0;                                  // primes valued (a complex sector's conjugate passes not counted)
  std::int64_t coefficients = 0, imaginary = 0;    // key coefficients; those i times a rational
  std::vector<std::int64_t> open_pairs;            // per prime: content pairs valued there
  std::vector<double> seconds;                     // per prime: wall time of its passes
  std::vector<double> seconds_settle;              // per prime: of those, the reconstruction of the open coefficients
  GramStats first;                                 // the first prime's statistics (searches included)
};
// The units and sectors of one prime: what gram_entries reads over f (units are selected over a field; the same seeds
// give the same members at every prime).
struct GramPrimeInputs {
  const SectorReading* S = nullptr;
  std::vector<GramBlock> blocks;
};
// Exact entries: gram_entries over primes p1 > p2 > ... (modp::make_field's sequence) until every key coefficient is final
// -- its reconstruction from the primes so far (CRT, then rational reconstruction, as a rational or i times one) left
// unchanged by one more prime; a prime after the second values only the content pairs still open, and every prime reads
// the probe sets the first one found. A sector that is not real is valued over both square roots of -1 of each prime.
// The k-th field of gram_entries_exact's sequence (its primes, largest first): a caller building the first prime's units
// ahead (the units step) builds them over field 0.
modp::Fp gram_exact_field(std::size_t k);
std::vector<GramExact> gram_entries_exact(const model::Model& model, const model::ExpandedModel& ex, const Plan& plan,
                                          const Casimirs& cas,
                                          const std::function<GramPrimeInputs(const modp::Fp&)>& inputs, int threads,
                                          GramExactStats* stats = nullptr, const std::string& cache_dir = {});

// The same entry by the generic path, for checks: the bra's and the ket's whole networks (every factor's part) with
// their open letters read at each pair of open monomials, through the projectors and the invariant form, multiplied by
// plan::moyal_product and read by plan::evaluate_terms. Slow; small levels only.
std::vector<std::pair<std::int64_t, std::uint64_t>> gram_entry_reference(
    const modp::Fp& f, const model::Model& model, const model::ExpandedModel& ex, const Plan& plan, const Casimirs& cas,
    const SectorReading& S, const GramBlock& block, int i, int r, int j, int s);

}  // namespace mqm::plan
