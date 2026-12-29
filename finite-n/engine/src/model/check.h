#pragma once
// The checks of step 1 (docs/DESIGN.md §5.2, §5.3, §14 step 1; docs/MODEL_FORMAT.md §6).
#include <array>
#include <optional>
#include <string>
#include <vector>

#include "exact/rational.h"
#include "model/ast.h"
#include "model/expand.h"

namespace mqm::model {

struct CheckOptions {
  int threads = 1;
  // The parameter point of the symmetry audit, one value per symbolic parameter. Empty: the fixed generic values 7/3,
  // 11/5, 13/7, 17/11, 19/13, ... (ratios of consecutive primes) in the order of the symbolic space.
  std::vector<exact::Rational> audit_point;
};

// One line of the check report.
struct Finding {
  std::string what;     // e.g. "closure {Q[p], Q[q]}, all 136 pairs", "antiunitary K0", "wrong K0 rejected"
  bool ok = false;
  std::string detail;   // the first failure, or the counts checked
};

struct AuditResult {
  int declared_dimension = 0;     // the certified continuous symmetries, counted once
  int upper_bound = 0;            // columns minus the rank modulo a prime of the audit system (exact::rank_mod_p)
  bool complete = false;          // upper_bound == declared_dimension: no undeclared continuous symmetry, exactly
  std::vector<std::string> extra; // when not complete: each extra generator, from the exact null space
  std::vector<exact::Rational> point;
};

// Each observable's sign pattern: the distinct letter-parity rows of its terms (per letter, the term's count of it modulo
// 2, 0 or 1, in declaration order), sorted. A sign symmetry (one sign per letter) fixes the observable exactly when every
// row has an even number of -1 letters. The check step records them (its output's `observables` section) so that the
// plan step decides the sign symmetries without expanding the observables.
struct ObservableParities {
  std::string name;
  std::vector<std::vector<int>> rows;
};

struct CheckReport {
  std::vector<Finding> closure;       // each closure relation, plus the planted wrong supercharge (must be detected)
  std::vector<Finding> hermiticity;   // each operator and observable, and the brackets against the dagger signs
  std::vector<Finding> symmetries;    // each declared symmetry, plus its deliberately wrong version (must be rejected)
  AuditResult audit;
  // The sign gradings `symmetry gradings solve` stands for (sign_gradings), as solved and certified here, when the model
  // declares it (absent otherwise): the plan step reads them from the check output instead of solving them again.
  std::optional<std::vector<std::vector<int>>> gradings;
  std::vector<ObservableParities> observables;   // every observable's parity patterns (observable_parities)

  bool closure_verified() const;
  bool hermiticity_verified() const;
  bool symmetries_certified() const;
  bool audit_complete() const;
  bool passed() const;   // all four
  // The rows of docs/FILE_FORMATS.md §6 for step 1, kind exact, in this order:
  //   check@closure        verified | failed
  //   check@hermiticity    verified | failed
  //   check@symmetries     certified | failed
  //   check@symmetry_audit complete | extra:<k> | failed
  std::vector<std::array<std::string, 3>> gate_rows() const;
  // Every finding, one per line, for the log and the step output.
  std::string text() const;
};

// Runs every check of step 1 on the model at the given settings:
//   - closure: each `closure` relation holds exactly, identically in the symbolic parameters, for every value of the
//     operators' open indices (for {Q[p], Q[q]} with symmetric sides, the pairs p <= q). A copy of the model with the
//     first term of the first operator named in a closure doubled must fail its relation; otherwise the check itself
//     is broken and closure fails;
//   - hermiticity: each operator declared hermitian or antihermitian equals plus or minus its Hermitian conjugate; each
//     observable is Hermitian; each bracket agrees with the dagger signs; a copy with one hermitian operator's first
//     coefficient multiplied by i must fail;
//   - symmetries: each declared symmetry (fermion parity, each grading, the gradings solved over GF(2), antiunitaries,
//     charge conjugation, U(1) charges, the operators named by gauge_generators, global_generators and
//     flavour_generators (by commutators, docs/MODEL_FORMAT.md §10.10), and the generators of every group factor acting
//     on the letters through their
//     representations) preserves the brackets, maps H to itself, each supercharge into the span of the supercharges and
//     each gauge generator into the span of the gauge generators. For a global factor whose invariance is broken by
//     fixed tensors (spectators), the certified symmetry is the subalgebra that preserves H, the supercharges and the
//     gauge generators, computed exactly, and its dimension is reported. A deliberately wrong version of each discrete
//     symmetry (one letter's action changed) must be rejected;
//   - audit: every linear map of the letter components (bosons to bosons, fermions to fermions) that preserves the
//     brackets, annihilates H and maps the supercharges and gauge generators into their spans, at the audit point
//     (docs/DESIGN.md §5.3). The certified continuous symmetries are exact solutions, so if the bound from the rank
//     modulo a prime equals their dimension there is no other; otherwise the exact null space names the extra ones.
// A malformed file is reported by throwing ModelError (from parsing or expansion).
CheckReport check_model(const Model& model, const Settings& settings, const CheckOptions& options = {});

// The sign gradings that `symmetry gradings solve` stands for (docs/MODEL_FORMAT.md §6), as check_model solves and
// certifies them: generators over GF(2), modulo fermion parity (which the plan applies on its own), of the assignments
// of a sign to each letter that preserve the brackets, H, the supercharges as a set and the gauge generators. Each
// grading is one sign (+1 or -1) per letter, in declaration order; the generators come in a fixed order (step 2 names
// them "gradings#1", "gradings#2", ...). Added with the step 2 interfaces.
std::vector<std::vector<int>> sign_gradings(const Model& model, const ExpandedModel& expanded);

// The gradings as the check output's `gradings` section stores them (docs/FILE_FORMATS.md §11.1): the header
// "name<TAB>signs", then per generator "gradings#k<TAB>" and its signs (1 or -1, one per letter, joined by ','), each line
// ending in LF; and back. parse_gradings_table throws std::runtime_error for a malformed table.
std::string gradings_table(const std::vector<std::vector<int>>& gradings);
std::vector<std::vector<int>> parse_gradings_table(const std::string& text);

// The observables' parity patterns, from their expansion.
std::vector<ObservableParities> observable_parities(const ExpandedModel& expanded);
// The table: the header "name<TAB>parities", then per observable its name and its rows (each a string of 0 and 1, one per
// letter) joined by ','; and back (throws std::runtime_error for a malformed table).
std::string observables_table(const std::vector<ObservableParities>& observables);
std::vector<ObservableParities> parse_observables_table(const std::string& text);

}  // namespace mqm::model
