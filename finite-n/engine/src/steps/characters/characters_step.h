#pragma once
// The characters step, version "one" (docs/DESIGN.md §7: plan -> counts per sector; §5.5; §14 step 2).
//
// A step is a pure function of its inputs. It includes only the library layers (docs/DESIGN.md §3.2); the runner
// stores its output and writes its record (§3.3).
#include <array>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

#include "exact/rational.h"
#include "plan/plan.h"

namespace mqm::steps::characters {

inline constexpr const char* kStep = "characters";
inline constexpr const char* kVersion = "one";

// Thrown when the applied symmetries act on sectors by maps this version cannot count together (two charge conjugations
// that act by no scalar: their joint fixed space needs the trace of their product). The runner reports it as "step not
// implemented" (exit 3), never as a count.
class NotImplemented : public std::runtime_error {
 public:
  using std::runtime_error::runtime_error;
};

struct Input {
  std::vector<std::byte> plan_payload;   // the plan step's output (docs/FILE_FORMATS.md §11.2)
  int threads = 1;
};

struct SectorCount {
  std::vector<int> counts;               // one per plan letter
  std::string label;                     // docs/FILE_FORMATS.md §6, "Sector labels" (empty for the empty sector)
  exact::Rational weight;                // sum_L counts[L] * weight_L
  std::int64_t characters = 0;           // the number of invariants of the plan's group (after its restrictions)
  // The sector's keys: its invariants even under the applied charge conjugation that acts on them by no scalar
  // (SU(n >= 3); plan::PlanSymmetry::twist), (characters + trace) / 2 by the twisted character; else `characters`.
  std::int64_t keys = 0;
  std::int64_t trace = 0;                // that symmetry's trace on the invariants (0 when none applies)
};

struct Output {
  // The listed sectors, ordered by weight, then by label in byte order. A sector of letter content n is listed when its
  // weight is at most plan.max_key_weight, its number of keys is positive, every applied symmetry whose action is scalar
  // takes the value 1 on it, and every applied U(1) gives it charge 0 (docs/DESIGN.md §5.5: moments odd under a symmetry
  // vanish; charges select neutral moments). A charge conjugation acting by no scalar (SU(n >= 3)) keeps the invariants
  // even under it: the keys. Other applied symmetries acting by no scalar are reduced by the later steps.
  std::vector<SectorCount> sectors;
  // One row per listed sector: characters@<label>  exact  <characters> (docs/FILE_FORMATS.md §6, §11.4).
  std::vector<std::array<std::string, 3>> gate_rows;
  std::vector<std::byte> payload;        // docs/FILE_FORMATS.md §11.3
};

// Counts with group::SectorSpaces over the plan's factors, letters and restrictions (twisted_invariants for a charge
// conjugation). Throws NotImplemented for two such conjugations, and std::runtime_error for a malformed plan payload
// or an impossible trace. The output depends
// only on the plan: never on the thread count, the time or the machine.
Output run(const Input& in);

}  // namespace mqm::steps::characters
