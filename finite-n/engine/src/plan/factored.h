#pragma once
// Factored evaluation (docs/ROWS.md "Factored evaluation"): every network the steps build is a product over the plan's
// group factors (each primitive tensor lives on one factor; a bracket contraction is a product of per-factor forms).
// Split the factors into one factor `a` and the rest: a network N = N_a N_b, and at a monomial q
//
//     coef_q(N) = sum over the distinct arrangements s of q's components onto the positions of e(s) N_a(s_a) N_b(s_b),
//
// with e(s) the fermion sign, s_a the a-parts of the arranged components (the a-tuple) and s_b the rest (the b-tuple).
// For a grid of products A_i B_j this is A C_q B^T, C_q(g, h) the signed count of arrangements with tuples (g, h):
// one enumeration of q's arrangements, each factor network valued once per distinct tuple, one product of small
// matrices, where evaluating the products one by one sums every arrangement for every product.
//
// Uses: certifying a sector's basis by grids of product draws (certify_basis_grid), and the rows of a multiplier space
// for every product at once (steps/rows). Model-independent: the split and the draws come from the plan.
#include <cstdint>
#include <memory>
#include <vector>

#include "plan/monomials.h"
#include "plan/plan.h"
#include "plan/sectors.h"
#include "tensor/modp.h"

namespace mqm::plan {

// The factor a grid splits off on a sector: the factor with the most slots there (the lowest index on ties), or -1 when
// fewer than two factors have slots (nothing to factor).
int grid_factor(const Plan& plan, const SectorLayout& lay);

// One part of a product member on the sector's slots: factor `a`'s member (part_a), or every other factor's member in
// plan order, from its own seed. Internal labels from next_label (advanced). False when the part has no member on
// these slots.
bool draw_part(const modp::Fp& f, const Plan& plan, const SectorLayout& lay, int a, bool part_a, std::uint64_t seed,
               int& next_label, std::vector<modp::Tensor>& nodes);

// The seed of part i of a grid (part_a) or part j (otherwise), from the space's seed.
std::uint64_t part_seed(std::uint64_t space_seed, bool part_a, std::uint32_t index);

// A product member of a grid space as one number: i in the high and j in the low 32 bits.
inline std::uint64_t product_id(std::uint32_t i, std::uint32_t j) { return (std::uint64_t{i} << 32) | j; }

// The nodes of product member `id` (part a, then part b), internal labels from lay.next_label. False when a part has no
// member.
bool draw_product(const modp::Fp& f, const Plan& plan, const SectorLayout& lay, int a, std::uint64_t space_seed,
                  std::uint64_t id, std::vector<modp::Tensor>& nodes);

// A monomial's arrangements on a sector, reduced for grids: the distinct a-tuples and b-tuples (each by a
// representative full component vector, P entries per tuple) and C_q as (a index, b index, signed count). Nothing in
// it depends on the prime (the counts are reduced where they are used), so one serves every prime.
struct GridPivot {
  int P = 0;                                  // positions
  std::vector<int> a_rep, b_rep;              // flat: P components per distinct tuple
  std::vector<std::uint32_t> pair_a, pair_b;  // C_q's nonzero entries
  std::vector<std::int64_t> pair_c;
  std::size_t arrangements = 0;               // enumerated
  std::size_t na = 0, nb = 0;                 // distinct tuples (one empty tuple each on a sector of no positions)
  std::size_t a_tuples() const { return na; }
  std::size_t b_tuples() const { return nb; }
  // The tuples by classes (2026-11-24), for valuing a part only where it is nonzero
  // (MonomialNetwork::nonzero_arrangements) instead of at every tuple. Per letter, q's components fall into classes of
  // equal a-code (b-code): a representative component and the number of q's components in it. A tuple is one class per
  // position; its key is the classes' mixed-radix number over the positions (radix: the classes of the position's
  // letter), and (key, tuple index) is sorted by key. `keyed` is false when a key does not fit 64 bits (then the dense
  // way).
  struct Classes {
    std::vector<std::vector<int>> rep, mult;                      // per letter, per class
    std::vector<std::uint64_t> weight;                            // per position: its place value in a key
    std::vector<std::pair<std::uint64_t, std::uint32_t>> index;   // (key, tuple), by key
    bool keyed = false;
    std::uint64_t key(const int* cls) const {
      std::uint64_t k = 0;
      for (std::size_t p = 0; p < weight.size(); ++p) k += static_cast<std::uint64_t>(cls[p]) * weight[p];
      return k;
    }
    // the same as an open-addressing table : key -> tuple, empty slots ~0
    std::vector<std::uint64_t> hkey;
    std::vector<std::uint32_t> hval;
    std::size_t hmask = 0;
    // the tuple of a key (it is one of the pivot's tuples)
    std::uint32_t tuple(std::uint64_t k) const {
      if (!hkey.empty()) {
        for (std::size_t i = static_cast<std::size_t>((k * 0x9E3779B97F4A7C15ull) >> 17) & hmask;; i = (i + 1) & hmask) {
          if (hkey[i] == k) return hval[i];
          if (hkey[i] == ~std::uint64_t{0}) break;  // not in the table (not expected): the search below
        }
      }
      std::size_t lo = 0, hi = index.size();
      while (hi - lo > 1) {
        const std::size_t mid = (lo + hi) / 2;
        if (index[mid].first <= k) lo = mid;
        else hi = mid;
      }
      return index[lo].second;
    }
  };
  Classes ca, cb;
};
GridPivot grid_pivot(const Plan& plan, const SectorLayout& lay, int a, const Monomial& q);

// The values of the part networks `parts` (networks on factor a alone when side_a, on the other factors otherwise) at the
// pivot's tuples of that side: out[i * tuples + u], zero where a part vanishes. By classes (GridPivot::Classes) each part
// is valued only at its nonzero arrangements; without keys, or with MQM_GRID_SPARSE=0, at every tuple's representative
// (then only at the tuples `need` marks, when given). MQM_GRID_SPARSE=check: both ways, compared (a difference aborts).
void grid_part_values(const GridPivot& g, bool side_a, const std::vector<std::unique_ptr<MonomialNetwork>>& parts,
                      std::vector<std::uint64_t>& out, const std::vector<char>* need = nullptr);

// The distinct a-tuples plus b-tuples of q's arrangements (the part valuations a grid pays at q), from the multiplicities
// of its components' codes per letter, without enumerating: a monomial of thousands of arrangements can have few tuples
// (repeated components on one factor).
double grid_tuples(const Plan& plan, int a, const Monomial& q);

// M (m x n, row-major) = A C B^T for the values Av (m x |a-tuples|, row-major) of the a-networks and Bv (n x
// |b-tuples|) of the b-networks at the pivot's tuples.
void grid_matrix(const modp::Fp& f, const GridPivot& g, const std::vector<std::uint64_t>& Av, std::size_t m,
                 const std::vector<std::uint64_t>& Bv, std::size_t n, std::vector<std::uint64_t>& M);

// rows[q][k]: member k's coefficient at qs[q], for members that are product ids of the grid `seed` split at `a`: each
// distinct part valued once per tuple, every member's value a dot product (the probe matrix of a grid sector at a new
// prime, without valuing any member whole).
std::vector<std::vector<std::uint64_t>> grid_member_values(const modp::Fp& f, const Plan& plan, const SectorLayout& lay,
                                                           int a, std::uint64_t seed,
                                                           const std::vector<std::uint64_t>& members,
                                                           const std::vector<Monomial>& qs);

// The most arrangements a grid pivot may have: grid_pivot keeps up to one pair (16 bytes, and its map slot) and new
// tuples (P components each) per arrangement, about 100 bytes, so 2^20 bound a pivot near 100 MB per thread. A bosonic
// monomial of many equal letters has far more (SU(2) L12: hundreds of millions; the keys past the 6 GiB cap, measured
// 2026-10-06); certify_basis_grid draws no such pivot (dense points cover those directions).
constexpr double kGridPivotMaxArrangements = double(1 << 20);
// The arrangements a sector's monomial probes may have together: rows keep every target probe's grid pivot (a pair per
// arrangement), so 2^22 bound a sector near 160 MB; a probe has at most this over the sector's rank (measured SU(3) L10
// X^10: 50 probes of 1.56 million arrangements on average went past the 6 GiB cap, 2026-10-06).
constexpr double kGridProbeArrangements = double(1 << 22);

// A certified basis of the sector by grids (the contract of certify_basis, plan/sectors.h): members are product ids of
// the grid space `seed` (draw_product), found by the rank of the grid's values at monomial pivots drawn from the
// products' supports (even ones under `symmetry`, as certify_basis_pivots). The grid grows until the rank reaches
// `target`. Returns an empty basis (no members) when the sector has nothing to factor (grid_factor -1) or the grid
// stalls below target within `max_rounds` grid sizes (a grid that does not span at its first size explores fewer
// part structures than independent draws do: measured on subgroup states, 38 x 38 products for 14 keys); callers then
// certify the sector another way.
//
// With `probes`, also the probes later steps read the sector at (docs/KEYS.md "Probes"): the members' cheapest
// independent functionals, chosen greedily by their grid cost (the distinct tuples of a monomial: the work of valuing
// any grid there) among every monomial valued and low-entropy ones drawn for the purpose, then points of `point_seed`
// (the sector's points, sector_points) for any direction no monomial separates. matrix[j][i] is member j's value at
// probe i (monomials first, then points).
struct GridCertificate {
  CertifiedBasis basis;
  int a = -1;                     // the split factor
  std::size_t m = 0, n = 0;       // the grid's final size
  std::size_t pivots = 0;         // probes valued (monomials and points)
  std::size_t arrangements = 0;   // enumerated over all monomials
  std::vector<Monomial> probe_pivots;
  std::vector<int> probe_points;
  std::vector<std::vector<std::uint64_t>> matrix;
  double probe_cost = 0;          // the chosen monomials' grid cost (sum of distinct tuples)
};
GridCertificate certify_basis_grid(const modp::Fp& f, const Plan& plan, const std::vector<int>& counts,
                                   std::int64_t target, std::uint64_t seed, int threads,
                                   const std::vector<LetterAction>* symmetry, bool probes = false,
                                   std::uint64_t point_seed = 0, int max_rounds = 4, double accept_short = 0);
// accept_short (2026-11-24): a round that ends short of target by at most this fraction returns its
// independent products at once, as the last round does (for the rows step's MQM_ROWS_ACCEPT_PARTIAL: measured SU(2)
// L16, a space of 9,580 multipliers at 9,574 after the first grid (981 s) went on to grids of 215^2 and 323^2 columns,
// each from scratch and several times dearer, for five more members).

// The rows of a matrix over F_p that are independent of the rows before them, offered in chunks (
// 2026-11-24). The same choice as offering them one by one to a modp::Echelon, which costs rank x columns field
// operations a row on one thread: at SU(2) L16 (25,038 keys, some 10^5 relations) hours. Here the reduced row echelon
// form of the accepted rows is kept (FLINT), a chunk is reduced against it by one matrix product over the columns that
// are not pivots yet, the chunk's independent rows are the pivot columns of the transposed remainder's echelon form,
// and the kept form takes them in by a second product. The products are FLINT's (threaded: flint_set_num_threads).
class RowSelector {
 public:
  using SparseRow = std::vector<std::pair<std::int64_t, std::uint64_t>>;
  RowSelector(const modp::Fp& f, std::size_t columns);
  ~RowSelector();
  RowSelector(const RowSelector&) = delete;
  RowSelector& operator=(const RowSelector&) = delete;
  // accept[i] = 1 when chunk[i] is independent of the accepted rows and of chunk[0..i)
  std::vector<char> offer(const std::vector<const SparseRow*>& chunk, int threads);
  std::size_t rank() const;

 private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

}  // namespace mqm::plan
