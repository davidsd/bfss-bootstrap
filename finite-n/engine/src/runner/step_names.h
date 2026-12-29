#pragma once
// The engine steps in pipeline order (docs/FILE_FORMATS.md §6) and the check on a step name. Private to runner and cli.
#include <array>
#include <cstddef>
#include <string_view>

namespace mqm::runner {

inline constexpr std::array<std::string_view, 15> kEngineSteps = {
    "check",  "plan",  "characters", "keys",  "rows",   "specialize", "elimination", "operator_set",
    "units",  "quotient", "gram",    "prepare", "reduce", "solve",      "certify"};

// The position of a step in kEngineSteps, or kEngineSteps.size() for a name that is no engine step.
constexpr std::size_t engine_step_index(std::string_view name) {
  for (std::size_t i = 0; i < kEngineSteps.size(); ++i)
    if (kEngineSteps[i] == name) return i;
  return kEngineSteps.size();
}

}  // namespace mqm::runner
