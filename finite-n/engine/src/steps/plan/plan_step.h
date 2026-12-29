#pragma once
// The plan step, version "one" (docs/DESIGN.md §3.4, §7: model, state, recipe -> plan tables).
//
// A step is a pure function of its inputs. It includes only the library layers (docs/DESIGN.md §3.2); the runner
// stores its output and writes its record (§3.3).
#include <cstddef>
#include <optional>
#include <string>
#include <vector>

#include "model/check.h"
#include "model/expand.h"
#include "plan/plan.h"

namespace mqm::steps::plan {

inline constexpr const char* kStep = "plan";
inline constexpr const char* kVersion = "one";

struct Input {
  std::string model_name;              // the --model name
  std::string model_text;              // the model file's bytes, as the check step stored them (FILE_FORMATS §11.1)
  model::Settings settings;
  mqm::plan::PlanOptions options;      // --level, --symmetries, and the state (options.gradings: set by run)
  // the sign gradings from the check output's `gradings` section (docs/FILE_FORMATS.md §11.1), when the model solves
  // them: the plan then expands only the observables; absent, the plan solves them from the whole expansion
  std::optional<std::vector<std::vector<int>>> gradings;
  // the observables' parity patterns from the check output's `observables` section: with them (and the gradings when
  // the model solves them) the plan expands neither operators nor observables
  std::optional<std::vector<model::ObservableParities>> observables;
  int threads = 1;
};

struct Output {
  mqm::plan::Plan plan;
  std::vector<std::byte> payload;      // mqm::plan::encode(plan): docs/FILE_FORMATS.md §11.2
};

// Parses and expands the model (a malformed file throws model::ModelError), then builds and encodes the plan. The
// payload depends only on the inputs: never on the thread count, the time or the machine.
Output run(const Input& in);

}  // namespace mqm::steps::plan
