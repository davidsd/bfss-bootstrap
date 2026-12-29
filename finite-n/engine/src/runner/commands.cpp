// The program's commands (docs/FILE_FORMATS.md §6, §11.0): mqm gate, mqm run and mqm versions.
#include "runner/commands.h"

#include <cstdio>
#include <string>

#include "runner/registry.h"
#include "runner/step_names.h"

namespace mqm::runner {

// The glue of the plan and characters steps (gate_step2.cpp): mqm gate --step 2 and mqm run of each step.
int gate_characters(const GateOptions& options);
int run_plan(const CommonOptions& options);
int run_characters(const CommonOptions& options);

namespace {

constexpr int kFirstGateStep = 1;
constexpr int kLastGateStep = 8;

int complain(const std::string& message, int code) {
  std::fprintf(stderr, "mqm: %s\n", message.c_str());
  return code;
}

}  // namespace

const std::vector<StepVersion>& registered_versions() {
  static const std::vector<StepVersion> table = {{"check", "one", true}, {"plan", "one", true}, {"characters", "one", true}};
  return table;
}

std::string versions_text() {
  std::string text;
  // In the order of the engine steps, whatever the order of the table.
  for (const std::string_view step : kEngineSteps)
    for (const StepVersion& v : registered_versions())
      if (v.step == step) {
        text += std::string(v.step) + "\t" + std::string(v.version) + "\t" + (v.is_default ? "default" : "other") + "\n";
      }
  return text;
}

bool is_implemented(std::string_view step) {
  for (const StepVersion& v : registered_versions())
    if (v.step == step) return true;
  return false;
}

std::string chosen_version(const CommonOptions& options, std::string_view step) {
  for (const auto& [name, version] : options.versions)
    if (name == step) return version;
  for (const StepVersion& v : registered_versions())
    if (v.step == step && v.is_default) return std::string(v.version);
  return std::string();
}

std::string version_problem(const CommonOptions& options) {
  for (const auto& [step, version] : options.versions) {
    if (engine_step_index(step) == kEngineSteps.size()) return "--version names " + step + ", which is no engine step";
    if (!is_implemented(step)) continue;
    bool known = false;
    for (const StepVersion& v : registered_versions())
      if (v.step == step && v.version == version) known = true;
    if (!known) return "step " + step + " has no version " + version + " (see mqm versions)";
  }
  return std::string();
}

int gate_command(const GateOptions& options) {
  if (options.step < kFirstGateStep || options.step > kLastGateStep)
    return complain("--step must be from 1 to 8", kFailure);
  if (const std::string problem = version_problem(options); !problem.empty()) return complain(problem, kFailure);
  if (options.step == 1) return gate_check(options);
  if (options.step == 2) return gate_characters(options);
  return complain("step " + std::to_string(options.step) + " is not implemented", kNotImplemented);
}

int run_command(const RunOptions& options) {
  if (!options.steps.empty() && !options.through.empty())
    return complain("--steps and --through are exclusive", kFailure);
  std::vector<std::string> steps;
  if (!options.through.empty()) {
    const std::size_t last = engine_step_index(options.through);
    if (last == kEngineSteps.size()) return complain(options.through + " is no engine step", kFailure);
    for (std::size_t i = 0; i <= last; ++i) steps.emplace_back(kEngineSteps[i]);
  } else {
    steps = options.steps;
  }
  if (steps.empty()) return complain("name the steps to run with --steps or --through", kFailure);
  for (const std::string& step : steps)
    if (engine_step_index(step) == kEngineSteps.size()) return complain(step + " is no engine step", kFailure);
  if (const std::string problem = version_problem(options); !problem.empty()) return complain(problem, kFailure);

  for (const std::string& step : steps) {
    if (!is_implemented(step)) return complain("step " + step + " is not implemented", kNotImplemented);
    int code = kFailure;
    if (step == "check") code = run_check(options);
    if (step == "plan") code = run_plan(options);
    if (step == "characters") code = run_characters(options);
    if (code != kDone) return code;
  }
  return kDone;
}

int versions_command() {
  const std::string text = versions_text();
  std::fwrite(text.data(), 1, text.size(), stdout);
  std::fflush(stdout);
  return kDone;
}

}  // namespace mqm::runner
