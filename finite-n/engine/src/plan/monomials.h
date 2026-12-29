#pragma once
// Monomial coefficients of networks (docs/ROWS.md "Pivots"; the old engine's evaluation at monomial pivots, done for any
// group). Every network the steps evaluate is a product over group factors joined only at letter positions: with
// every position fixed to one component, its value is the product of its pieces' values, each piece a connected set of
// nodes. So a network is compiled once into its pieces, each contracted to a small dense tensor over the position
// slots it touches, and the coefficient of a monomial is a sum over the arrangements of the monomial's components onto
// the positions of products of entries of those tensors: lookups, no contraction per evaluation, and an arrangement is
// abandoned as soon as a completed piece gives zero (the primitive tensors are sparse). Model-independent.
#include <array>
#include <atomic>
#include <cstdint>
#include <functional>
#include <map>
#include <mutex>
#include <memory>
#include <optional>
#include <unordered_map>
#include <string>
#include <vector>

#include "plan/plan.h"
#include "plan/sectors.h"
#include "tensor/modp.h"
#include "tensor/modp_graded.h"
#include "tensor/modp_network.h"

namespace mqm::plan {

// A monomial of a sector: per letter (plan order), its components as flat indices into the letter's tensor (row-major
// over the letter's parts), ascending; a boson's may repeat, a fermion's are distinct. Its symbol is the product of the
// letters' components in that order (fermions as Grassmann generators in that order).
struct Monomial {
  std::vector<std::vector<int>> comps;
  friend bool operator==(const Monomial&, const Monomial&) = default;
  friend auto operator<=>(const Monomial&, const Monomial&) = default;
};

// The number of distinct arrangements of the monomial's components onto the positions (the work of one coefficient
// before pruning): per letter the multinomial of its multiplicities.
double arrangements(const Monomial& m);

// Nodes that read q's coefficient off the slots of the letters given (every position of each): per letter of count k,
// a selector onto q's k components at each position (legs: the position's labels and a fresh one of size k; for k = 1
// the component's indicator), joined by the k-index epsilon (a fermion: the sign of the permutation from position order
// to component order) or the permanent over the multiplicities' factorials (a boson: each distinct arrangement once).
// Added to a network on the layout, they replace those letters' slots by q's coefficient there, as
// MonomialNetwork::coefficient sums it. Internal labels from `next` (incremented).
void monomial_caps(const modp::Fp& f, const Plan& plan, const SectorLayout& lay, const std::vector<int>& letters,
                   const Monomial& q, int& next, std::vector<modp::Tensor>& nodes);

// A network on a sector layout (nodes on the layout's labels and internal labels, every position slot on exactly one
// node) compiled into pieces. The coefficient of a monomial is that of the network's symbol: the sum over the distinct
// arrangements of the components onto the positions (positions in layout order; a fermion letter's arrangement with the
// sign of its permutation) of the product of the pieces' entries. Throws std::invalid_argument when a slot is on no
// node or a piece's tensor would exceed `max_entries` entries.
class MonomialNetwork {
 public:
  // `partial`: the nodes may leave slots of the layout unused (a network on some group factors only, plan/factored.h);
  // such a network is read by value_at, never by coefficient.
  // `dense_limit` (2026-12-01): pieces of up to this many entries are contracted up front (the rest are
  // evaluated entry by entry through their sparse join and remembered in a bounded memo); a speed parameter only.
  MonomialNetwork(const modp::Fp& f, const Plan& plan, const SectorLayout& lay, const std::vector<modp::Tensor>& nodes,
                  std::size_t max_entries = std::size_t{1} << 24, bool partial = false, std::size_t dense_limit = 4096);
  // The most slot assignments a large piece remembers (default 2^14); a speed parameter only .
  void set_memo_cap(std::size_t cap) { memo_cap_ = cap; }
  // 2026-12-01: nonzero_arrangements by the node walk (build_walk; coefficient()'s MQM_COEFF=nodes walk):
  // positions placed and a large piece's nodes joined in one depth-first walk, so the arrangements that share a prefix
  // share its joins (nonzero_arrangements joins a large piece afresh at every arrangement once its last slot is set).
  // Additive: emit_add(cls, v) may come several times for one arrangement (once per path of the internal labels set
  // before its last position); the arrangement's value is the sum. enable_walk compiles the walk (lay: the layout the
  // network was built on); has_walk tells whether it was.
  void enable_walk(const SectorLayout& lay) {
    if (walk_.empty()) build_walk(lay);
  }
  bool has_walk() const { return !walk_.empty(); }
  // The same walk with the internal labels summed out as soon as no later node reads them (n15): the walk
  // carries, between steps, a state over the live internal labels' values (a vector of at most max_states sums), so an
  // arrangement is emitted once with its whole value (nonzero_arrangements' contract) and the arrangements that share a
  // prefix share its work. enable_states compiles it (false, and nothing compiled, when a state would pass max_states);
  // has_states tells whether it was.
  bool enable_states(const SectorLayout& lay, std::size_t max_states);
  bool has_states() const { return states_ok_; }
  void nonzero_states(const std::vector<std::vector<int>>& rep, const std::vector<std::vector<int>>& mult,
                      const std::function<void(const int*, std::uint64_t)>& emit) const;
  void nonzero_walk(const std::vector<std::vector<int>>& rep, const std::vector<std::vector<int>>& mult,
                    const std::function<void(const int*, std::uint64_t)>& emit_add) const;
  const modp::Fp& field() const { return *f_; }
  // the entries of the largest piece evaluated entry by entry (0: none)
  std::size_t max_lazy_entries() const {
    std::size_t m = 0;
    for (const Piece& p : pieces_)
      if (!p.dense) m = std::max(m, p.entries);
    return m;
  }
  // The pieces' sizes: (entries, dense) per piece with slots (diagnostics).
  std::vector<std::pair<std::size_t, bool>> piece_sizes() const {
    std::vector<std::pair<std::size_t, bool>> v;
    for (const Piece& p : pieces_) v.emplace_back(p.entries, p.dense);
    return v;
  }

  std::uint64_t coefficient(const Monomial& m) const;

  // The network's value at one assignment of components to the positions (comp: per position its flat component):
  // the product of its pieces there, no sum over arrangements (plan/factored.h).
  std::uint64_t value_at(const std::vector<int>& comp) const;

  // Every assignment of the positions `free` (in that order; every other position as in `comp`) where the network is
  // nonzero: emit(comp, value) with comp completed. Free position free[k] varies the part part[k] of its letter (the
  // other parts as in comp; -1: every component). A piece is valued as soon as its last free slot is set (pruning), a
  // piece on fixed slots only once.
  void enumerate(std::vector<int> comp, const std::vector<int>& free, const std::vector<int>& part,
                 const std::function<void(const std::vector<int>&, std::uint64_t)>& emit) const;

  // The nonzero assignments of the slots at the positions `free`, the network's other slots as in `comp`, piece by
  // piece: a free slot is set by the nodes of its piece as a sparse join does (no trial values), a piece without free
  // slots is valued at comp. Per piece with free slots: its free slots (position, part) and its nonzero entries (the
  // slots' values, then the value). Returns the product of the other pieces (and the constant), 0 when one vanishes.
  struct OpenPiece {
    std::vector<std::pair<int, int>> slots;   // (position, part)
    std::vector<int> values;                  // per entry: one value per slot
    std::vector<std::uint64_t> weights;       // per entry
  };
  std::uint64_t open_entries(const std::vector<int>& comp, const std::vector<int>& free, std::vector<OpenPiece>& out) const;

  // Every distinct arrangement of classes onto the positions where the network is nonzero (2026-11-24).
  // Per letter its classes: a representative component each (the network must read nothing the class does not fix: a
  // network on some factors, classes of equal codes there) and a multiplicity (a letter's multiplicities sum to its
  // positions). emit(cls, value): cls[p] is position p's class (its index within the letter). The walk goes through the
  // positions in the pieces' order and leaves a branch at the first zero piece, so its work follows the nonzero
  // arrangements, not all of them (a grid values every part at every tuple of a pivot otherwise).
  void nonzero_arrangements(const std::vector<std::vector<int>>& rep, const std::vector<std::vector<int>>& mult,
                            const std::function<void(const int*, std::uint64_t)>& emit) const;

  // The work this network's pieces cost per arrangement in later evaluations: the entries of its pieces too large to
  // contract up front (evaluated lazily, entry by entry), plus one. For preferring cheap networks (plan/factored.h).
  double lazy_cost() const;
  // TEMP diagnostics: per piece its slots (position, part) and whether it is contracted up front
  std::string describe_pieces() const;

  // Several threads evaluating this network at once (2026-11-25: a round's draws split by columns, where one
  // thread a draw left 4 of 9 threads idle on SU(3) L12 X^6 psi^4). Between begin_shared(slots) and end_shared(), a
  // thread whose memo slot (set_memo_slot, thread-local) is s in [0, slots) keeps the lazy pieces' values in its own
  // memos; end_shared() keeps, per piece, the fullest of them as the network's memo. A memo is a cache: no value depends
  // on it. Not for networks read through open_entries meanwhile.
  void begin_shared(int slots) const;
  void end_shared() const;
  static void set_memo_slot(int slot);

  // A monomial in the support of one nonzero arrangement, drawn with `rng` (components tried in random order, depth
  // first, abandoned after `budget` steps); false when none was found.
  bool sample_support(modp::Rng& rng, Monomial& out, std::int64_t budget = 1 << 16, bool prefer_repeats = false) const;

 private:
  // A large piece's values by slot index, remembered: open addressing, grown by doubling up to a cap, then cleared.
  struct Memo {
    std::vector<std::uint64_t> keys, values;   // an empty slot has key kEmpty
    std::size_t used = 0;
    static constexpr std::uint64_t kEmpty = ~std::uint64_t{0};
    bool find(std::uint64_t key, std::uint64_t& value) const;
    void put(std::uint64_t key, std::uint64_t value, std::size_t cap);
  };
  struct Piece {
    std::vector<std::pair<int, int>> slots;    // (position, part), sorted
    std::vector<int> labels;                   // the slots' labels on the nodes
    std::vector<std::size_t> strides;          // row-major over the slots
    std::vector<int> slot_div, slot_dim;       // a slot's value: (component / div) % dim of its position's component
    std::vector<std::size_t> slot_off;         // the same value from part_tab_[slot_off + component] (no division)
    std::vector<modp::Tensor> nodes;           // a large piece: evaluated at the slot values an arrangement asks for
    // its sparse join: nodes in visiting order, each with its nonzero entries grouped by the values of the labels known
    // on arrival (the key, row-major over known_dims): entries [offset[key], offset[key + 1]) of `fresh` (fresh_at.size()
    // values each) and `value`
    struct Step {
      std::vector<int> known_at;               // slots of the assignment known on arrival
      std::vector<int> known_dims;             // their dimensions (the key's radix)
      std::vector<int> fresh_at;               // slots of the assignment this node sets
      std::vector<std::uint32_t> offset;
      std::vector<int> fresh;
      std::vector<std::uint64_t> value;
    };
    std::vector<Step> steps;
    // a dense piece with some slots free, by the mask of known slots: its nonzero entries grouped by the known slots'
    // values (row-major over them): entries [offset[key], offset[key + 1]) of `free` (one value per free slot) and `weight`
    struct DenseOpen {
      std::vector<std::uint32_t> offset;
      std::vector<int> free;
      std::vector<std::uint64_t> weight;
    };
    mutable std::map<std::uint64_t, DenseOpen> dense_opens;
    // a lazy piece's results by (mask, the known slots' values): the free values and weights (bounded: cleared past
    // 2^16 entries)
    struct OpenResult {
      std::vector<int> free;
      std::vector<std::uint64_t> weight;
    };
    // 2026-12-02, build n32: in kOpenShards maps by the key's hash, each with its own lock and its share
    // of the 2^16-entry bound, the results held by shared pointers (a hit copies its vectors outside the lock). One map
    // under open_lock before: every open_entries call of every thread sharing the network took that lock for the
    // lookup AND the copy (stack samples, SU(4) L10 on 64 threads: up to 21 threads at a time waiting on it in sector
    // X:7,psi:2; 81 thread-samples of the run).
    static constexpr std::size_t kOpenShards = 16;
    struct OpenShard {
      std::mutex lock;
      std::map<std::pair<std::uint64_t, std::uint64_t>, std::shared_ptr<const OpenResult>> memo;
      std::size_t entries = 0;
    };
    std::shared_ptr<std::array<OpenShard, kOpenShards>> open_shards = std::make_shared<std::array<OpenShard, kOpenShards>>();
    static std::size_t open_shard_of(std::uint64_t mask, std::uint64_t key) {
      std::uint64_t h = (key ^ (mask * 0x9E3779B97F4A7C15ull)) * 0xBF58476D1CE4E5B9ull;
      return static_cast<std::size_t>((h ^ (h >> 31)) % kOpenShards);
    }
    // sparse joins with some slots free (set by the nodes), by the mask of known slots: their steps and label order
    mutable std::map<std::uint64_t, std::pair<std::vector<Step>, std::vector<int>>> open_joins;
    std::shared_ptr<std::mutex> open_lock = std::make_shared<std::mutex>();
    std::vector<int> all_labels;               // every label of the piece (slots first)
    mutable modp::Tensor values;               // a small piece: contracted once over its slots
    mutable bool dense = false;
    std::size_t entries = 0;                   // the product of the slot dimensions
    mutable Memo memo;                         // a large piece's values by slot index
  };
  const modp::Fp* f_ = nullptr;
  std::vector<int> letter_of_;                 // per position
  std::vector<std::vector<int>> part_dims_;    // per letter: its parts' dimensions
  std::vector<int> fermion_;                   // per letter
  std::vector<int> letter_size_;               // per letter: its number of components
  // per (letter, part), a block of letter_size entries: the part's value of each component. A slot's value was two
  // integer divisions per slot per lookup in entry() (2026-11-24).
  std::vector<int> part_tab_;
  std::vector<Piece> pieces_;
  mutable std::vector<std::vector<Memo>> slot_memos_;  // begin_shared: [slot][piece]
  std::vector<std::vector<int>> completes_at_; // per position: the pieces whose last slot is at that position
  // coefficient()'s walk with MQM_COEFF_ORDER=pieces (2026-11-24; default: layout order, order_ = 0..P-1):
  // the positions in an order that completes pieces as early as possible
  // (greedily the piece with the fewest positions still unset, its positions next), and per step of that order the pieces
  // complete once its position is set. The sum is the same as in layout order; a zero piece prunes the walk sooner.
  std::vector<int> order_;
  std::vector<std::vector<int>> completes_after_;
  // the same in the pieces' order always (nonzero_arrangements)
  std::vector<int> porder_;
  std::vector<std::vector<int>> pcompletes_;
  // coefficient()'s node walk (2026-11-24; only with MQM_COEFF=nodes, see the constructor). A piece
  // too large to contract up front was valued only once every one of its positions was set, so nothing pruned the
  // arrangements before that (the spin part of a draw is often one connected piece on every position). Here the units
  // are the nodes themselves (a contracted piece counts as one node): a step either places a position (a remaining
  // component of its letter: its slots become known) or runs a node over its nonzero entries consistent with the labels
  // known so far (they set its other labels; none: the branch ends). The steps are ordered greedily by the least
  // expected growth of the search (the components to try for the positions a node still needs, times its consistent
  // entries per known key). The sum is the same: every arrangement and every value of the internal labels once.
  struct WalkStep {
    int place = -1;      // >= 0: place this position; else a node step
    Piece::Step node;
  };
  std::vector<WalkStep> walk_;
  std::vector<std::vector<int>> slot_at_;     // per position, per part: its slot's place in the walk's assignment
  std::vector<std::vector<int>> part_value_;  // per letter: [component * parts + part] the part's value
  std::size_t walk_labels_ = 0;               // the assignment's size (slots first, then internal labels)
  std::vector<int> walk_label_dims_;          // per place of the assignment: an internal label's dimension 
  struct StateStep {                          // enable_states: per node step, the live internal labels before and after
    std::vector<int> live_in, live_out;
    std::size_t size_in = 1, size_out = 1;
  };
  std::vector<StateStep> states_;
  bool states_ok_ = false;
  void build_walk(const SectorLayout& lay);
  std::uint64_t coefficient_walk(const Monomial& m) const;
  std::uint64_t coefficient_pieces(const Monomial& m) const;  // the walk over pieces (before 2026-11-24; MQM_COEFF=pieces)
  std::uint64_t constant_ = 1;                 // the product of the pieces without slots

  // `shared`: the network is read by several threads at once (open_entries): the memo under the piece's lock
  std::uint64_t entry(const Piece& piece, const std::vector<int>& comp, bool shared = false) const;  // comp: per position
  std::size_t dense_limit_ = 4096;             // pieces up to this many entries are contracted up front
  std::size_t memo_cap_ = std::size_t{1} << 14;  // set_memo_cap
};

// certify_basis (plan/sectors.h) through monomials instead of points: candidates are drawn in order and kept while their
// coefficient vectors over a pool of monomials (grown from each candidate's own support) stay independent, which
// certifies independence of the polynomials. Members are draw seeds, as there. Throws std::runtime_error below target.
CertifiedBasis certify_basis_monomial(const modp::Fp& f, const Plan& plan, const std::vector<int>& counts,
                                      std::int64_t target, std::uint64_t seed);

// The monomials fixed by the plan's twisted symmetry C (plan/symmetries.h), when C is diagonal on the planner's
// components: a monomial's eigenvalue is the product of its components' eigenvalues. With no twisted symmetry every
// monomial is accepted. Throws std::invalid_argument for a twisted symmetry that is not diagonal on the components.
class EvenMonomials {
 public:
  EvenMonomials(const modp::Fp& f, const Plan& plan);
  // The monomials fixed by the given letter actions (nullptr: every monomial).
  EvenMonomials(const modp::Fp& f, const Plan& plan, const std::vector<LetterAction>* symmetry);
  bool active() const { return !eigen_.empty(); }
  bool accepts(const Monomial& q) const;

 private:
  const modp::Fp* f_ = nullptr;
  std::vector<std::vector<std::uint64_t>> eigen_;  // per letter, per flat component: its eigenvalue modulo p
};

// certify_basis (plan/sectors.h) by monomial pivots, the method of choice where a coefficient costs fewer steps than a
// contraction at a point (fermion-heavy sectors): draws, priced and offered cheapest first as there, are kept while
// their coefficient vectors over a growing pool of monomials stay independent; the pool grows by monomials of each
// draw's own support (a low-entropy one and a random one, C-even ones under the plan's twisted symmetry, where a member
// T stands for T+ = (T + T o C) / 2), and the echelon's pivot columns give `target` monomials whose coefficient matrix
// on the members is invertible: the sector's pivots. Rounds of a fixed number of draws are evaluated with `threads`
// threads and offered in order, so nothing depends on the thread count. Throws std::runtime_error below target.
struct PivotCertificate {
  CertifiedBasis basis;            // members (draw seeds), candidates; `points` is the final pool size
  std::vector<Monomial> pivots;    // the monomial probes, in the order the echelon chose them
  std::vector<int> points;         // the dense-point probes (indices of the sector's points from its seed), after them
  std::vector<std::vector<std::uint64_t>> matrix;  // matrix[j][i]: member j's coefficient at pivot i (E's columns)
  bool complete = false;           // reached `target` (false only when stopped by `max_rounds` or `step_budget`)
  bool over_budget = false;        // the steps passed `step_budget` (then finished: `finish`)
  int finish = 0;                  // past the budget: 1 the pivots went on, 2 points for the remaining rank
  double finish_pivots_ns = 0, finish_points_ns = 0;  // the two routes' estimates from the measured work
  std::int64_t tail_from = -1;     // the draws offered when a draw stall switched to the tail shapes (-1: never)
  std::uint64_t steps = 0;         // work: arrangement steps of every coefficient evaluated
  std::uint64_t setup_macs = 0;    // work: multiply-adds of compiling the draws into pieces
  std::int64_t rounds = 0;
  std::int64_t tail_monomials = 0; // monomials the targeted search of stalled rounds added
  std::uint64_t tail_steps = 0;    // its work (steps, included in `steps`)
};
PivotCertificate certify_basis_pivots(const modp::Fp& f, const Plan& plan, const std::vector<int>& counts,
                                      std::int64_t target, std::uint64_t seed, int threads, int max_rounds = -1,
                                      double step_budget = -1, const std::vector<LetterAction>* symmetry = nullptr);
// 2026-12-04, build n51: the file of the next certify_basis_pivots call's checkpoint (empty: none). When
// set, a search without a round limit or step budget saves its whole state there every MQM_KEYS_CKPT_SECONDS (3600)
// seconds of wall time, between rounds (written to <file>.tmp, then renamed), and a search that finds the file at its
// start resumes from it: the same members, probes and values as a search never stopped, on any thread count. The
// caller sets it (the keys step's fill mode, MQM_KEYS_CKPT=1) and removes the file once the sector is saved.
std::string& pivot_checkpoint_path();

// The keys step's choice of method for a sector, for every basis the steps certify (keys; the multiplier spaces of
// rows): the pivot method (mixed probes) within a step budget of half plan::dense_estimate, else certify_basis at
// points. `symmetry` (nullptr: the full space) asks for the even part under those letter actions. `pivots` is set when
// the pivot method certified it (its probes are then in `certificate`).
struct AutoBasis {
  CertifiedBasis basis;
  bool pivots = false;
  PivotCertificate certificate;
};
AutoBasis certify_basis_auto(const modp::Fp& f, const Plan& plan, const std::vector<int>& counts, std::int64_t target,
                             std::uint64_t seed, int threads, const std::vector<LetterAction>* symmetry);

// One arrangement step of the pivot method in ns (measured on the keys bench, 2026-10-06): the unit of its budget.
constexpr double kPivotStepNs = 100.0;

// The arrangement steps of MonomialNetwork::coefficient on this thread since the last reset (a work counter for
// choosing between evaluation methods; deterministic).
std::uint64_t& monomial_steps();

// A sector basis read through monomial pivots: r monomials whose coefficients on the certified members form an
// invertible matrix P, found among monomials drawn from the members' own supports (independent polynomials always
// have independent coefficient functionals there). coords(v) solves P c = v for the coefficients v of an invariant
// operator at the pivots. Throws std::runtime_error when the draws do not reach rank r.
class PivotBasis {
 public:
  // With `point_seed`, the directions the monomials miss (a search that stalls: measured SU(3) L10, 259 of 260) are read
  // at the sector's points from that seed (the keys step's points), as mixed probes; without it they throw.
  // With `start`, those pivots are kept first and only the directions they miss are searched (the keys step's
  // monomials of a sector it read at mixed probes: its points cost every grid row term member by member).
  // With `phases` (component_phases), the points are rational_points of `point_seed`: values there are rational, as
  // monomial coefficients are, so the sector can take the probes' dual coordinates.
  // With `step_budget` >= 0, the search for the directions `start` misses stops past that many steps (they are then read
  // at points, or throw without `point_seed`).
  // With `own_share`, the search for those directions may take monomials of up to kGridPivotMaxArrangements arrangements
  // whatever the sector's probes already took (a consumer that builds one probe's grid at a time: the Gram).
  PivotBasis(const modp::Fp& f, const Plan& plan, const SectorBasis& basis, std::uint64_t seed,
             std::optional<std::uint64_t> point_seed = std::nullopt, const std::vector<Monomial>* start = nullptr,
             const std::vector<std::vector<int>>* phases = nullptr, double step_budget = -1, bool own_share = false);
  // The given pivots (found over another prime: P is invertible over Q, so modulo almost every prime); falls back to a
  // fresh search from `seed` when P is singular modulo this prime.
  PivotBasis(const modp::Fp& f, const Plan& plan, const SectorBasis& basis, const std::vector<Monomial>& pivots,
             std::uint64_t seed);
  // The keys step's probes of a sector (plan/sectors.h, SectorKeys method 1): its monomial pivots, then its random points
  // `points` (indices into the points of `point_seed`, the sector's seed), valued (N(x) + N(Cx)) / 2 under the plan's
  // twisted symmetry. Falls back to a fresh monomial search from `seed` when P is singular modulo this prime.
  PivotBasis(const modp::Fp& f, const Plan& plan, const SectorBasis& basis, const std::vector<Monomial>& pivots,
             const std::vector<int>& points, std::uint64_t point_seed, std::uint64_t seed);
  // Fixed probes with no members behind them (keys in the probes' dual basis, where a network's coordinates are its
  // phase-corrected values: values() alone, coords() is not defined): the same monomials and the same rational points
  // (indices into rational_points of `point_seed`) modulo every prime.
  static PivotBasis probes_only(const modp::Fp& f, const Plan& plan, const SectorLayout& lay, std::vector<Monomial> pivots,
                                const std::vector<int>& points, std::uint64_t point_seed,
                                const std::vector<std::vector<int>>* phases);
  // Probes a search chose earlier for these same members (a per-item cache): the monomials `pivots`, then the points
  // `points` of `point_seed` (rational_points under `phases`, as the search took them, else sector_points), valued from
  // the members (never the keys step's stored values: these probes may be others). Throws std::runtime_error when they
  // are not r independent probes modulo this prime.
  static PivotBasis rebuilt(const modp::Fp& f, const Plan& plan, const SectorBasis& basis, const std::vector<Monomial>& pivots,
                            const std::vector<int>& points, std::uint64_t point_seed,
                            const std::vector<std::vector<int>>* phases);
  bool rational() const { return rational_; }
  const std::vector<Monomial>& pivots() const { return pivots_; }
  const std::vector<int>& point_indices() const { return point_index_; }
  // a network's values at the probes: its coefficients at the pivots, then its values at the points
  std::vector<std::uint64_t> values(const SectorLayout& lay, const std::vector<modp::Tensor>& nodes) const;
  // a network's values at the point probes alone (after the pivots in values()' order)
  std::vector<std::uint64_t> point_values(const SectorLayout& lay, const std::vector<modp::Tensor>& nodes) const;
  std::vector<std::uint64_t> coords(const std::vector<std::uint64_t>& v) const;
  const std::vector<std::vector<std::uint64_t>>& inverse() const { return inv_; }  // P^-1: coords(v) = P^-1 v
  // The expected wall time (ns) of values() on a network, from the work it counts there (deterministic): arrangement
  // steps at kPivotStepNs, multiply-adds and pairwise contractions by the dense cost model (plan/sectors.h). For
  // choosing how to read a sector that many networks are evaluated on.
  double cost_ns(const SectorLayout& lay, const std::vector<modp::Tensor>& nodes) const;
  // the same for point_values() alone
  double point_cost_ns(const SectorLayout& lay, const std::vector<modp::Tensor>& nodes) const;

 private:
  PivotBasis() = default;
  bool invert(const std::vector<std::vector<std::uint64_t>>& rows);  // P^-1 from P's rows; false when singular
  const modp::Fp* f_ = nullptr;
  const Plan* plan_ = nullptr;
  std::vector<Monomial> pivots_;
  std::vector<int> point_index_;
  std::vector<SectorPoint> points_, images_;   // the probe points and, under a twisted symmetry, their images
  std::shared_ptr<modp::Subsets> sub_;
  std::vector<std::vector<std::uint64_t>> inv_;  // P^-1
  bool rational_ = false;                        // the points are rational_points (dual coordinates possible)

 public:
  // profiling (MQM_DEBUG_ROWS): calls and nanoseconds spent compiling, at the pivots and at the points
  struct Profile {
    std::atomic<std::uint64_t> calls{0}, compile_ns{0}, pivot_ns{0}, point_ns{0};
    Profile() = default;
    Profile(const Profile&) {}
    Profile& operator=(const Profile&) { return *this; }
  };
  mutable Profile prof;
};

}  // namespace mqm::plan
