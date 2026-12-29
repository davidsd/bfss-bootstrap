#pragma once
// The plan (docs/DESIGN.md §3.4): model + state + run options -> the flat tables that every later step reads, so that no
// step re-decides structure. This first version holds what step 2 (characters) needs; later steps extend it with their
// own interfaces (the calculus of each factor, §4.2, comes with step 3).
#include <cstddef>
#include <string>
#include <vector>

#include "exact/qi.h"
#include "exact/rational.h"
#include "group/characters.h"
#include "group/group.h"
#include "model/ast.h"
#include "model/check.h"
#include "model/expand.h"

namespace mqm::plan {

// --symmetries (docs/FILE_FORMATS.md §6; docs/MODEL_FORMAT.md §10.12): `old` applies the symmetries marked `old`,
// fermion parity and Hermiticity; `all` applies every declared symmetry that the state allows (docs/DESIGN.md §5.4).
enum class SymmetryMode { old, all };

struct PlanOptions {
  int level = 0;                         // --level, >= 1
  SymmetryMode mode = SymmetryMode::old;
  std::string state;                     // the state to plan for; empty: the first state of the model file
  // the sign gradings as the check step solved and certified them (its output's `gradings` section); null: solved here,
  // which needs every operator of the expansion
  const std::vector<std::vector<int>>* gradings = nullptr;
  // the observables' parity patterns as the check step records them (its output's `observables` section); null: read
  // from the expanded observables
  const std::vector<model::ObservableParities>* observables = nullptr;
};

// One letter, in declaration order.
struct PlanLetter {
  std::string name;
  bool fermion = false;
  exact::Rational weight;
  int dagger_sign = 1;                   // L^dagger = dagger_sign L for a real letter
  int conjugate = -1;                    // a complex letter: the index of its conjugate letter; -1 for a real letter
  group::LetterRep rep;                  // its representation on Plan::factors (group::SectorSpaces reads it)
};

// How a symmetry acts on the sector of letter content n = (n_L).
enum class SectorAction {
  scalar,     // the number prod_L factor_L^{n_L}, times (-1)^{n_f (n_f - 1) / 2} when reverses_fermions
  charge,     // a U(1): the sector's charge sum_L charge_L n_L
  other       // anything else: a non-scalar map on the sector's invariants (twisted characters, a later interface)
};

// A symmetry of the run: every declared symmetry, plus fermion parity, applied or not, with the reason (DESIGN §5.4).
// A moment odd under an applied symmetry vanishes (§5.5). For an antiunitary K the plan records the linear map
// J = K o dagger instead of K: on a key <W> = <J W>, so the moments of a sector where J is a scalar other than 1
// vanish. J is a scalar on every sector when K's slot maps are all `identity` or `delta` and every letter it involves
// is real; then factor_L = (K's coefficient for L) * dagger_sign_L and reverses_fermions is true.
struct PlanSymmetry {
  std::string name;                      // as declared; "fermion_parity" for the centre element
  model::Symmetry::Kind kind = model::Symmetry::Kind::fermion_parity;
  bool applied = false;
  std::string reason;                    // one line: why it is applied or not
  SectorAction action = SectorAction::other;
  std::vector<exact::QI> factor;         // scalar: one per letter, in letter order
  bool reverses_fermions = false;        // scalar
  std::vector<exact::Rational> charge;   // charge: one per letter, in letter order
  // other, a charge conjugation on SU(n >= 3): the gauge factors whose adjoint it maps by theta(M) = -M^T (an outer
  // automorphism, so no scalar on the invariants); `factor` then holds, per letter, its scalar next to theta (the
  // declared coefficient, negated where the letter is transposed). Empty otherwise.
  std::vector<int> twist;
};

struct Plan {
  std::string model_name;
  std::string state;                     // the planned state
  int level = 0;
  SymmetryMode mode = SymmetryMode::old;
  std::vector<group::GroupFactor> factors;        // every group factor, arguments bound, in declaration order
  // The state's subgroup (docs/MODEL_FORMAT.md §7, `subgroup H = stabilizer(...)`; docs/DESIGN.md §6.3), as block
  // restrictions of the global Spin(d) or SO(d) factor that its fixed tensors break: the orthogonal decomposition of
  // the vector into the common eigenspaces of the fixed tensors. Empty when the state declares no subgroup.
  std::vector<group::Restriction> restrictions;
  std::vector<PlanLetter> letters;
  exact::Rational max_key_weight;                 // moments and keys of weight <= this: 2 * level
  std::vector<PlanSymmetry> symmetries;           // fermion parity first, then the declared ones in file order

  // The scalar of symmetry `s` on the sector `counts` (one count per letter); s.action must be scalar.
  exact::QI scalar(const PlanSymmetry& s, const std::vector<int>& counts) const;
};

// Builds the plan. The model must have passed step 1 at the same settings. The solved sign gradings come from
// model::sign_gradings, each generator becoming one symmetry named "gradings#1", "gradings#2", ... Throws
// model::ModelError for a state that does not exist, a subgroup whose fixed tensors do not split the vector orthogonally
// into blocks with at most one odd block (docs/DESIGN.md §6.3; group::Restriction), or a level < 1.
Plan make_plan(const model::Model& model, const model::ExpandedModel& expanded, const PlanOptions& options);

// The plan step's payload (docs/FILE_FORMATS.md §11.2), and back. decode(encode(p)) equals p field by field; decode
// throws std::runtime_error on a malformed payload. Later steps read the plan through decode, never through the plan
// step's code (docs/DESIGN.md §3.2).
std::vector<std::byte> encode(const Plan& plan);
Plan decode(const std::vector<std::byte>& payload);

}  // namespace mqm::plan
