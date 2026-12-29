#pragma once
// Certified sector bases (docs/KEYS.md, docs/ROWS.md): the layout of a sector's letter positions, its random points and
// family draws (from seeds, so every step regenerates them exactly), network values at the points, and the bases read
// back from the keys step's output (docs/FILE_FORMATS.md §11.5). Shared by the keys step, which certifies the bases,
// and the steps that use them (rows, Gram). Model-independent: everything comes from the plan.
#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "plan/plan.h"
#include "tensor/modp.h"
#include "tensor/modp_families.h"
#include "tensor/modp_graded.h"
#include "tensor/modp_network.h"

namespace mqm::plan {

struct LetterAction;  // plan/symmetries.h

// The positions of a sector's letters (counts[L] copies of letter L, in letter order), each with one label per
// representation part, and per group factor the slots the invariant families join.
struct SectorLayout {
  struct Position {
    int letter = 0;
    std::vector<int> labels;  // one per part of the letter's representation, in the plan's part order
  };
  std::vector<Position> positions;
  std::vector<std::vector<modp::Slot>> slots;  // per factor
  int next_label = 0;                          // the first label not used by a position
};
SectorLayout sector_layout(const Plan& plan, const std::vector<int>& counts);

// The dimensions of letter L's tensor, one per representation part (a U(1) charge part has dimension 1).
std::vector<int> letter_dims(const Plan& plan, int L);

// The phase of every flat component of every letter (phases[L][c] in 0..3, -1 when undefined): the number, modulo 4, of
// its parts on adjoint basis matrices with only imaginary entries (SU(n): -i (E_ij - E_ji)); -1 on a complex
// representation or a basis matrix of mixed entries. A network of the plan's real primitives (real Clifford module,
// rational metrics, adjoint_in_defining) has at a monomial q the coefficient i^e(q) times a rational, e(q) the sum of
// q's component phases (contracted internal indices give i^2 = -1): so i^-e(q) times the coefficient is rational.
std::vector<std::vector<int>> component_phases(const Plan& plan);
// e(q) modulo 4, or -1 when a component of q has no phase.
struct Monomial;
int monomial_phase(const std::vector<std::vector<int>>& phases, const Monomial& q);

// A random point: per letter one tensor (a boson) or one per copy (a fermion: the vectors of its Grassmann point).
struct SectorPoint {
  std::vector<std::vector<modp::Tensor>> letters;  // letters[L][k]
};

// The seed of one sector's draws and points, from the run's seed and the sector label.
std::uint64_t sector_seed(std::uint64_t base, const std::string& label);

// The sector's first `count` points from its seed (the same on every machine and in every step).
std::vector<SectorPoint> sector_points(const modp::Fp& f, const Plan& plan, const std::vector<int>& counts, int count,
                                       std::uint64_t seed);

// Points the same over every prime: entries small integers (|s| <= kRationalPointRange, from the seed alone) times
// i^-phase(c) (component_phases). A network of the plan's real primitives takes a rational value there (each monomial's
// coefficient, i^e(q) times a rational, meets i^-e(q)), so values at these points reconstruct like monomial
// coefficients: probes of the keys' dual coordinates where monomials miss a direction. Throws when a component of the
// sector's letters has no phase.
constexpr int kRationalPointRange = 2;
std::vector<SectorPoint> rational_points(const modp::Fp& f, const Plan& plan, const std::vector<int>& counts, int count,
                                         std::uint64_t seed, const std::vector<std::vector<int>>& phases);

// A draw seed of the tail shapes (modp::random_member's tail_shapes): drawn after a stalled round
// (plan::certify_basis_pivots) and recognised from the seed wherever a member is rebuilt; a 32-bit tag, so an ordinary
// seed carries it with probability 2^-32.
constexpr std::uint64_t kTailSeedMask = 0xFFFFFFFF00000000ull, kTailSeedTag = 0x7A115EED00000000ull;
inline std::uint64_t tail_seed(std::uint64_t s) { return kTailSeedTag | (s & ~kTailSeedMask); }
inline bool is_tail_seed(std::uint64_t s) { return (s & kTailSeedMask) == kTailSeedTag; }

// One family draw on the sector's slots from its draw seed: the member's network nodes (internal labels from the
// layout's next_label). False when some factor has no member on these slots. A tail seed draws the tail shapes.
bool draw_member(const modp::Fp& f, const Plan& plan, const SectorLayout& lay, std::uint64_t member_seed,
                 std::vector<modp::Tensor>& nodes);

// The fermion thetas of a sector: one per fermion letter copy.
int sector_fermions(const Plan& plan, const std::vector<int>& counts);

// The values of a network (nodes on the layout's labels) at the points, with the canonical fermion sign (tensor/modp_graded.h):
// one graded contraction per block of 16 points (the batch index multiplies every intermediate, so memory stays
// bounded by the block). `sub` covers sector_fermions thetas.
// on_pool (build n39): the blocks of points as a loop on the pool (the same values)
std::vector<std::uint64_t> sector_values(const modp::Fp& f, const Plan& plan, const SectorLayout& lay,
                                         const std::vector<modp::Tensor>& nodes,
                                         const std::vector<SectorPoint>& points, const modp::Subsets& sub, bool on_pool = false);

// The planned multiply-adds of evaluating the network (nodes on the layout's labels) at `batch` points in one graded
// contraction (modp::planned_macs on shapes; no arithmetic): the price of a candidate before it is evaluated.
double sector_cost(const Plan& plan, const SectorLayout& lay, const std::vector<modp::Tensor>& nodes, int batch,
                   const modp::Subsets& sub);

// The reference evaluator at one point: the sum over the permutations of each fermion letter's copies, with their
// signs, of the plain contraction (cost M!; for tests). Equal to sector_values.
std::uint64_t sector_value_by_permutations(const modp::Fp& f, const Plan& plan, const SectorLayout& lay,
                                           const std::vector<modp::Tensor>& nodes, const SectorPoint& point);

// A certified basis of the invariant family on the sector `counts`: `target` members whose values at target + 4 points
// (from `seed`) have rank `target` modulo p, which certifies their independence over Q. Draws are priced by their
// planned contraction work and evaluated cheapest-first (in parallel chunks of `threads`, offered in price order, so
// the members do not depend on the thread count); `graded` false uses the permutation-sum evaluator (tests). A member
// is its draw seed. With `symmetry` (an involution C on the letters, plan/symmetries.h) the basis is of the C-even
// part: a draw T stands for T+ = (T + T o C) / 2, whose value at a point x is (T(x) + T(Cx)) / 2, and `target` counts
// the even invariants. Throws std::runtime_error when the draws run out below `target` (an incomplete family).
// The dense method's cost model, measured on the keys bench (2026-10-06): ns per planned multiply-add, and per pairwise
// contraction of a block of 16 points.
constexpr double kMacNs = 0.3, kPairNs = 8000.0;

// The wall time (ns) certify_basis is expected to take on a sector: the planned work of its first 16 draws, corrected by
// the executed-to-planned ratio of its first `sample` draws evaluated at 4 points (deterministic counts), over (target +
// 4) points in blocks of 16, both images under a `symmetric` plan, and about 1.5 draws per key. The machine constants are the
// measured cost of one multiply-add (0.3 ns) and of one pairwise contraction of a block (8 us). For choosing between
// evaluation methods.
double dense_estimate(const modp::Fp& f, const Plan& plan, const std::vector<int>& counts, std::int64_t target,
                      std::uint64_t seed, bool symmetric, int sample = 2);

struct CertifiedBasis {
  std::vector<std::uint64_t> members;
  std::vector<std::vector<std::uint64_t>> values;  // per member, its values at the points (the columns of E)
  std::int64_t candidates = 0;  // draws evaluated
  std::int64_t points = 0;
};
CertifiedBasis certify_basis(const modp::Fp& f, const Plan& plan, const std::vector<int>& counts, std::int64_t target,
                             std::uint64_t seed, int threads, bool graded = true,
                             const std::vector<LetterAction>* symmetry = nullptr);

// One sector of the keys step's output.
struct SectorKeys {
  std::string label;
  std::vector<int> counts;
  std::int64_t characters = 0;                // the target rank
  std::vector<std::uint64_t> members;         // the certified basis: one family-draw seed per key
  std::int64_t candidates = 0;                // draws evaluated
  std::int64_t points = 0;                    // random points per draw
  double seconds = 0;                         // wall time of this sector
  std::vector<std::vector<std::uint64_t>> values;  // per member, its values at the points modulo the keys prime (E's
                                                 // columns); empty when not stored
  // How the sector is read (docs/KEYS.md "Probes"): 0 at `points` random points, 1 at monomial pivots (`pivots`, one per
  // member: per letter its components, ascending), where `values` are the members' coefficients at the pivots.
  int method = 0;
  std::vector<std::vector<std::vector<int>>> pivots;
  std::vector<int> pivot_points;  // method 1: further probes at these of the sector's random points (after the pivots)
  // A sector certified by a grid (plan/factored.h): members are product ids of the grid `grid_seed` split at factor
  // `grid_a` (draw_product); -1 for family-draw seeds (draw_member).
  int grid_a = -1;
  std::uint64_t grid_seed = 0;
};

// The keys step's output read back (docs/FILE_FORMATS.md §11.5): the prime, the run seed and every sector. Throws
// std::runtime_error for a malformed payload.
struct KeysRecord {
  std::uint64_t prime = 0;
  std::uint64_t seed = 0;
  std::vector<SectorKeys> sectors;
};
KeysRecord read_keys(const std::vector<std::byte>& payload, const Plan& plan);

// The sign d with N^dagger = d N for every real network N of the sector `counts`: each letter's dagger sign per copy,
// the reversal of the fermions ((-1)^(f(f-1)/2)), and the conjugation of the monomial phases i^e(q) ((-1)^e, e the
// number of SU(2) adjoint letters modulo 2: an SU(2) invariant of n adjoints is real for n even, deltas only, and i times
// real for n odd, one epsilon, which meets sigma_2's imaginary components once). <N> = d conj<N>: a key of a sector with
// d = -1 has an imaginary moment. Throws std::invalid_argument for a complex letter or an adjoint of another group
// (whose invariants of one count mix both phases, SU(3)'s d and f).
int sector_dagger(const Plan& plan, const std::vector<int>& counts);

// Per key (the sectors in keys order, `reduced[s]` keys each): 1 when its moment is imaginary (sector_dagger -1). Every
// key is a real variable downstream (the solve step), so such a key is read as i times a real one: its coefficients in
// rows, Gram entries and observables are multiplied by i. A scalar antiunitary such as BFSS's K0 keeps only sectors with
// d = +1 (on its even sectors d = prod_L c_L^n_L (-1)^(adjoints), +1 for K0); a non-scalar one (K0 o R(pi), a subgroup
// state) keeps networks of sectors with d = -1, e.g. eps12 Tr(X Pi), whose moment is the imaginary <L12>; and without
// an antiunitary every sector keeps its keys, d = -1 ones included. All zero where d is not computable (complex letters,
// SU(3)) unless a non-scalar antiunitary is applied (then it throws).
std::vector<char> imaginary_keys(const Plan& plan, const KeysRecord& keys, const std::vector<int>& reduced);

// A certified sector basis regenerated from its keys (points from the sector seed, members from their draw seeds): the
// values of any network on the sector's letters at its points, and the coordinates of an invariant operator in the
// basis (E c = v modulo p). E comes from the keys' stored values when they were taken modulo this field's prime, and
// is evaluated otherwise. Keeps a reference to `plan`, which must outlive it.
class SectorBasis {
 public:
  SectorBasis(const Plan& plan, const SectorKeys& keys, std::uint64_t base_seed, std::uint64_t values_prime = 0);
  // The members alone over another field (no points, no E: values() and coords() refuse): for reading the sector through
  // monomial pivots (plan/monomials.h) modulo a further prime.
  SectorBasis(const Plan& plan, const SectorKeys& keys, const modp::Fp& field);
  ~SectorBasis();
  SectorBasis(SectorBasis&&) noexcept;
  const SectorLayout& layout() const;
  int rank() const;
  const modp::Fp& field() const;
  // the network (nodes on the layout's labels) at every point of the sector; when the plan's twisted symmetry C applies
  // (the keys are C-even), (N(x) + N(Cx)) / 2
  std::vector<std::uint64_t> values(const std::vector<modp::Tensor>& nodes) const;
  // the network of basis member j, regenerated from its draw seed on first use (nodes on the layout's labels)
  const std::vector<modp::Tensor>& member_nodes(int j) const;
  // A sector read at points (method 0): r of its points where the members' values form an invertible square.
  const std::vector<int>& point_rows() const;
  // The members as stored (draw seeds, or product ids of a grid: grid_a() >= 0, plan/factored.h).
  const std::vector<std::uint64_t>& member_ids() const;
  int grid_a() const;
  std::uint64_t grid_seed() const;
  // A sector read at probes whose values the keys step stored modulo this basis's prime: E (probe x member), else empty.
  const std::vector<std::vector<std::uint64_t>>& stored_probe_values() const;
  // c with E c = v; throws std::runtime_error when v is not in the span of the basis (a non-invariant operator)
  std::vector<std::uint64_t> coords(const std::vector<std::uint64_t>& v) const;

 private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

}  // namespace mqm::plan
