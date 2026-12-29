#pragma once
// The registered step versions (docs/DESIGN.md §3.3) and what the commands share. Private to the runner; the tests of
// the runner include it.
#include <string>
#include <string_view>
#include <vector>

#include "runner/commands.h"

namespace mqm::runner {

struct StepVersion {
  std::string_view step;
  std::string_view version;
  bool is_default = false;
};

// Every registered version, in the order of the engine steps (step_names.h).
const std::vector<StepVersion>& registered_versions();

// The lines of mqm versions: "step<TAB>version<TAB>default|other", each ending in LF.
std::string versions_text();

// True when some version of the step is registered.
bool is_implemented(std::string_view step);

// The first problem with the --version choices of the options (an unknown step, or a version the step does not have),
// or an empty string.
std::string version_problem(const CommonOptions& options);

// The version the options choose for a step: the named one, else the default. Empty when the step has no version.
std::string chosen_version(const CommonOptions& options, std::string_view step);

// The check step (gate_check.cpp). gate_check is `mqm gate --step 1`; run_check is `mqm run` of the step alone, which
// always recomputes. Both return the exit codes of commands.h.
int gate_check(const GateOptions& options);
int run_check(const CommonOptions& options);

}  // namespace mqm::runner
