#pragma once
// Units (docs/GRAM.md §2): a block's operators in one content. Block lambda has an open content R (open letters, as the
// rows step's multiplier spaces) with lambda in R; a candidate B is an invariant of the content n plus R, and its unit is
// its lambda part P B, P the central idempotent of lambda in End_G(R). The units of a content are `expected` images P B_i,
// certified independent by rank. Discrete symmetries first: one block per conjugate pair {lambda, lambda-bar} (the
// lambda-bar block's Gram matrix is the conjugate of lambda's), and for a complex lambda only lambda's part when R does
// not hold lambda-bar (the complex Hermitian block whose realification the real SDP takes); otherwise the real form.
//
// P is never built on R. Every slot is written in a weight basis (plan/slot_weights.h), where the census factors'
// Casimirs and Pfaffians preserve the weight of every open monomial; per plan factor, on the smallest weight space of its
// open letters at the norm of lambda's extremal weights where lambda's part shows, the left joint eigenvectors u_f of
// (Z - e_Z(lambda)) vanish on every other irrep's part. Their product u = (x)_f u_f, read off a candidate's open slots,
// B -> sum_s u(s) B(., s), sees exactly B's lambda part (a polynomial in the content's letters) and is injective on lambda
// parts. The functionals depend on the factor's irrep and open letters only, so blocks share them (UnitsContext). An
// irrep of R the Casimirs and Pfaffians cannot tell from lambda must not occur in V_n: checked per content by characters.
//
// Candidates are products of one family part per plan factor (plan/factored.h draw_part). A product's lambda part is
// linear in each factor's raw tensor (the part read at the factor's support monomials under u_f), so each factor keeps
// a basis of parts, independent by their raw values at random vectors, and the products are the tuples of basis parts:
// a structure rare in one factor's draws joins once and meets every part of the others. Lambda parts are read at random
// points of the content (sector_values), rank certifying independence. Model-independent.
#include <cstdint>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "group/characters.h"
#include "model/ast.h"
#include "model/expand.h"
#include "plan/casimirs.h"
#include "plan/monomials.h"
#include "plan/open_content.h"
#include "plan/plan.h"
#include "plan/slot_weights.h"
#include "plan/symmetries.h"
#include "tensor/modp.h"

namespace mqm::plan {

// The plan with an open content's letters appended (weight 0, named "#open<k>", in the content's order); its twisted
// symmetries are not applied (the candidates are every invariant).
Plan augmented_plan(const Plan& plan, const OpenContent& R);

// A discrete symmetry on the units: per plan letter its action (x' = M x on each part, times a coefficient), antilinear
// (an antiunitary K itself: complex conjugation, on networks of the plan's real primitives the sign (-1)^phase of each
// real component and a complex kind exchanged with its conjugate) or not, and the plan factors where it acts by theta (a
// twisted charge conjugation: fundamental and antifundamental exchanged).
struct UnitSymmetry {
  std::string name;
  bool antilinear = false;
  std::vector<LetterAction> letters;
  std::vector<int> twist;
};

// The plan's symmetries that act on units by more than a sign per content: the twisted charge conjugation, every applied
// antiunitary (K's own maps: letter_actions' J = K o dagger without the dagger signs) and every applied non-scalar,
// non-twisted charge conjugation, and the products of the twisted one with each antiunitary. The scalar ones (fermion
// parity, gradings, scalar charge conjugations, charges) are a sign per content: block keys, no work on units.
std::vector<UnitSymmetry> unit_symmetries(const model::Model& model, const model::ExpandedModel& ex, const Plan& plan);

// A unit symmetry on one content's units: S u_i = sum_j matrix[i][j] u_j (for an antilinear S on the basis vectors).
struct UnitAction {
  std::string name;
  bool antilinear = false;
  std::vector<std::vector<std::uint64_t>> matrix;
  std::int64_t plus = -1, minus = -1;  // a linear involution: the dimensions of its +1 and -1 eigenspaces (else -1)
  int square = 0;                      // S^2 = +1 or -1 on the units (0: neither): an antilinear one's real or quaternionic type
};

// One plan factor's lambda functionals on its open letters (a weight space of their monomials, smallest first).
struct FactorFunctional {
  std::vector<std::vector<std::vector<int>>> support;  // monomials of the factor's open letters (per letter: components)
  std::vector<std::vector<std::uint64_t>> rows;         // functionals x support
  std::size_t monomials = 0, weight_space = 0, tried = 0;
  bool extremal = false;  // found at lambda's extremal norm (else by the fallback scan)
};

// A plan factor's basis of parts shared by every block of one factor key (units.cpp).
struct FactorBasisState;

// Per plan: the weight bases, the factors' functionals (cached by factor, open letters, irrep and sign of the weight),
// the plan's sector spaces. Not thread safe, except weights() and multiplicity() (BlockUnits::select calls only those, so
// the contents of constructed blocks may be selected in parallel).
class UnitsContext {
 public:
  UnitsContext(const modp::Fp& f, const Plan& plan, const Casimirs& cas, std::uint64_t seed);
  const modp::Fp& field() const { return *f_; }
  const Plan& plan() const { return *plan_; }
  const Casimirs& casimirs() const { return *cas_; }
  const SlotWeights& weights() const { return weights_; }
  group::SectorSpaces& spaces() { return *spaces_; }  // not thread safe: multiplicity is
  std::int64_t multiplicity(const std::vector<int>& counts, const group::Irrep& lambda);
  std::uint64_t seed() const { return seed_; }
  // lambda's functionals on the open letters `letters` of plan factor `factor` (negate: at the negated weight)
  const FactorFunctional& functional(int factor, const std::vector<OpenLetter>& letters, const group::Irrep& lambda,
                                     bool negate);
  // whether lambda is the block computed for its conjugate pair (always for a self-conjugate lambda)
  bool representative(const group::Irrep& lambda) const;
  const PlanSymmetry* twisted() const { return twisted_; }
  // the shared basis of parts of one factor key (created empty on first use); thread safe
  std::shared_ptr<FactorBasisState> factor_basis(const std::string& key);
  // the symmetries acting on units by more than a sign per content (unit_symmetries; set by the caller)
  std::vector<UnitSymmetry> symmetries;
  double functional_seconds = 0;

 private:
  const modp::Fp* f_;
  const Plan* plan_;
  const Casimirs* cas_;
  std::uint64_t seed_;
  SlotWeights weights_;
  std::unique_ptr<group::SectorSpaces> spaces_;
  std::mutex spaces_lock_;
  std::map<std::string, FactorFunctional> functionals_;
  const PlanSymmetry* twisted_ = nullptr;            // the applied twisted charge conjugation, if any
  bool pair_conjugates_ = true;                      // one block per conjugate pair (representative)
  std::mutex bases_lock_;
  std::map<std::string, std::shared_ptr<FactorBasisState>> bases_;
};

struct UnitBasis {
  std::vector<int> counts;                     // content n, then R's counts
  std::string label;                           // the augmented sector
  std::int64_t expected = 0;                   // the characters' count of units
  // per unit: its parts' draw seeds, one per plan factor with slots (draw_part on the augmented layout)
  std::vector<std::vector<std::uint64_t>> members;
  // the plan factors with slots (the members' order), each factor's shared basis key (UnitsContext::factor_basis: the
  // factor, its open letters, lambda there, the functionals' signs, the content), and per unit its parts' indices there
  std::vector<int> factors;
  std::vector<std::string> factor_keys;
  std::vector<std::vector<std::uint32_t>> parts_of;
  int points = 0;  // the content's first `points` sector_points (open letters' counts 0) from the sector seed
  // values[i][j * F + k]: unit i's lambda part under functional k at point j (F functionals); rank = members
  std::vector<std::vector<std::uint64_t>> values;
  std::int64_t candidates = 0, parts = 0, reads = 0;  // reads: point values computed
  // every unit symmetry mapping the block to itself, on the units (checked: S u_i in their span)
  std::vector<UnitAction> actions;
  // the units in the symmetries' adapted bases: per sector (a linear involution's eigenspace; one sector "" when none acts)
  // its basis as rows of coefficients over the units, real when an antilinear symmetry of square +1 fixes every row
  // (the Gram matrix of a real sector is real: an m x m real block instead of a realified 2m x 2m one)
  struct Sector {
    std::string label;
    bool real = false;
    std::vector<std::vector<std::uint64_t>> rows;
    // per row, when it is a multiple of ONE unit's image under the sector's projections (1 + s J) / 2 (an antiunitary
    // diagonal on the units makes every row such a multiple): that unit and the multiple (unit -1: a combination). The Gram
    // evaluates such a row as the unit with each splitting involution's sign imposed on its components (docs/GRAM.md §4.5 A)
    std::vector<int> unit;
    std::vector<std::uint64_t> scale;
    std::vector<std::pair<int, int>> signs;  // the splitting involutions: (index in UnitsContext::symmetries, +1 or -1)
  };
  std::vector<Sector> sectors;
  double seconds = 0;
  double filter_seconds = 0, eval_seconds = 0;  // parts of seconds: the part filter, the products' values
  // TEMP (2026-11-23; MQM_GRAM_NULLFREE): null leading terms drawn and found independent, sector rows dropped
  std::int64_t null_draws = 0, null_rank = 0, null_dropped = 0;
};

// A content's units over another field from two selections over different primes (u1 over f1, u2 over f2; the same seeds
// select the same members at every prime): the members, parts and structure as selected, every value (sector rows and
// scales, action matrices) lifted to the exact number both primes agree on -- a Gaussian integer with |re|, |im| <= 4, a
// rational or i times one (reconstructed from f1, confirmed at f2) -- and reduced over f; no point is evaluated. Empty when
// the two selections differ or a value does not lift (the caller selects afresh). `values` is left empty.
std::optional<UnitBasis> replay_units(const UnitBasis& u1, const modp::Fp& f1, const UnitBasis& u2, const modp::Fp& f2,
                                      const modp::Fp& f);
// The same from one selection over a wide prime (>= 48 bits): each value lifted when it is a Gaussian integer with |re|,
// |im| <= 4 or a rational 40 bits below the prime (the margin), else empty. u2 / f2 null: this form.
std::optional<UnitBasis> replay_units(const UnitBasis& u1, const modp::Fp& f1, const UnitBasis* u2, const modp::Fp* f2,
                                      const modp::Fp& f);

class BlockUnits {
 public:
  BlockUnits(UnitsContext& ctx, const OpenContent& R, const group::Irrep& lambda);

  // lambda's units in content n (the plan's letter counts). Throws std::runtime_error below the expected count after
  // the draw budget, or, with saturation > 0, when one of that many further products raises the rank (a functional
  // seeing more than lambda).
  UnitBasis select(const std::vector<int>& content, std::uint64_t seed, int saturation = 0) const;

  const Plan& aug() const { return aug_; }
  UnitsContext& context() const { return *ctx_; }
  bool real_form() const { return real_form_; }       // both lambda's and lambda-bar's parts
  std::size_t symmetries_fixing() const { return fixing_.size(); }  // the unit symmetries mapping the block to itself
  // A fixing symmetry's action on the open letters (by its index in UnitsContext::symmetries; null when it does not fix
  // the block): per open letter its image letter and matrix X on the planner's components (the units' legs take X^T).
  const std::vector<std::pair<std::size_t, SlotWeights::Matrix>>* open_action(std::size_t symmetry) const {
    for (const auto& b : fixing_)
      if (b.index == symmetry) return &b.open;
    return nullptr;
  }
  std::size_t support() const { return support_.size(); }
  std::size_t functionals() const { return U_.size(); }
  std::size_t open_monomials() const { return open_monomials_; }  // the factors' open monomials, summed
  std::size_t weight_space() const { return weight_space_; }
  std::size_t weight_spaces_tried() const { return tried_; }
  bool extremal() const { return extremal_; }  // every factor's functional found at lambda's extremal norm

 private:
  UnitsContext* ctx_;
  OpenContent R_;
  group::Irrep lambda_, bar_;
  Plan aug_;
  std::size_t first_open_ = 0;
  std::vector<int> open_counts_;
  bool real_form_ = false;
  bool separates_bar_ = false;  // a complex lambda whose functionals see lambda's part and not lambda-bar's
  // the twisted symmetry C on the block (lambda and R fixed by it): per open letter, its image letter and the matrix on
  // components (x' = M x)
  // per unit symmetry fixing the block (lambda and R): its index in the context's list, its map of each open letter
  // (image letter, matrix on components, x' = M x, conjugation signs included for an antilinear one)
  struct BlockSymmetry {
    std::size_t index = 0;
    std::vector<std::pair<std::size_t, SlotWeights::Matrix>> open;
  };
  std::vector<BlockSymmetry> fixing_;
  std::vector<std::string> not_fixing_;                 // symmetries mapping the block elsewhere (or not decided)
  std::vector<std::vector<std::vector<int>>> support_;  // open parts read at a probe (per open letter: components)
  std::vector<std::vector<std::uint64_t>> U_;           // functionals x support
  std::map<int, std::vector<const FactorFunctional*>> factor_functionals_;  // per plan factor with open letters (per sign)
  // irreps of R with lambda's Casimir and Pfaffian values, found on select()'s first call (a later prime's replayed units
  // never select: measured 2026-10-08, most of a replayed field's block construction at SU(2) L7 / L9)
  const std::vector<group::Irrep>& degenerate() const;
  mutable std::once_flag degenerate_once_;
  mutable std::vector<group::Irrep> degenerate_;
  std::size_t open_monomials_ = 0, weight_space_ = 0, tried_ = 0;
  bool extremal_ = true;
};

// The operator census of a plan (docs/GRAM.md §1): every letter content of weight <= the level decomposed into
// irreducible representations of the census group (group::SectorSpaces::decompose), grouped by irrep (keyed by
// irrep_key): per irrep, the contents where it occurs with their multiplicities.
struct IrrepCensus {
  group::Irrep irrep;
  std::vector<std::pair<std::vector<int>, std::int64_t>> contents;  // (letter counts, multiplicity)
  std::int64_t operators = 0;
};
std::string irrep_key(const group::Irrep& x);
std::map<std::string, IrrepCensus> operator_census(const Plan& plan);

}  // namespace mqm::plan
