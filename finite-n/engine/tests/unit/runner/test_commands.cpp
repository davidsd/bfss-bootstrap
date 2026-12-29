// The commands (docs/FILE_FORMATS.md §6, §11.0): mqm versions, exit code 3 for steps not implemented, and what the
// commands refuse. Steps that need the model layer are not run here.
#include <fcntl.h>
#include <unistd.h>

#include <cstdio>
#include <fstream>
#include <iterator>
#include <string>
#include <vector>

#include "runner/commands.h"
#include "runner/registry.h"
#include "runner/step_names.h"
#include "testing.h"

using namespace mqm;
namespace fs = std::filesystem;

namespace {

// Runs f with standard output and standard error redirected to files, and returns what went to standard output.
template <class F>
std::string capture(const fs::path& dir, F f) {
  std::fflush(stdout);
  std::fflush(stderr);
  const int saved_out = ::dup(1);
  const int saved_err = ::dup(2);
  const int out = ::open((dir / "out.txt").c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
  const int err = ::open((dir / "err.txt").c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
  ::dup2(out, 1);
  ::dup2(err, 2);
  f();
  std::fflush(stdout);
  std::fflush(stderr);
  ::dup2(saved_out, 1);
  ::dup2(saved_err, 2);
  ::close(saved_out);
  ::close(saved_err);
  ::close(out);
  ::close(err);
  std::ifstream in(dir / "out.txt");
  return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
}

runner::GateOptions gate_options(int step) {
  runner::GateOptions g;
  g.model = "some_model";
  g.step = step;
  g.out = "unused.tsv";
  return g;
}

}  // namespace

int main(int argc, char** argv) {
  const fs::path work = testing::fresh_directory(argc, argv);

  // The engine steps, in the order of docs/FILE_FORMATS.md §6.
  const std::vector<std::string> names = {"check",   "plan",         "characters", "keys",     "rows",
                                          "specialize", "elimination", "operator_set", "units",    "quotient",
                                          "gram",    "prepare",      "reduce",     "solve",    "certify"};
  CHECK_EQ(runner::kEngineSteps.size(), names.size());
  for (std::size_t i = 0; i < names.size() && i < runner::kEngineSteps.size(); ++i) {
    CHECK_EQ(std::string(runner::kEngineSteps[i]), names[i]);
    CHECK_EQ(runner::engine_step_index(names[i]), i);
  }
  CHECK_EQ(runner::engine_step_index("nosuch"), runner::kEngineSteps.size());
  CHECK_EQ(runner::engine_step_index(""), runner::kEngineSteps.size());

  // mqm versions: "step<TAB>version<TAB>default|other", one line per registered version.
  const std::string versions = "check\tone\tdefault\nplan\tone\tdefault\ncharacters\tone\tdefault\n";
  CHECK_EQ(runner::versions_text(), versions);
  CHECK_EQ(capture(work, [] { CHECK_EQ(runner::versions_command(), runner::kDone); }), versions);
  {
    const std::string text = runner::versions_text();
    std::size_t lines = 0, begin = 0;
    for (const auto& v : runner::registered_versions()) {
      const std::size_t end = text.find('\n', begin);
      const std::string line = text.substr(begin, end - begin);
      CHECK_EQ(line, std::string(v.step) + "\t" + std::string(v.version) + "\t" + (v.is_default ? "default" : "other"));
      begin = end + 1;
      ++lines;
    }
    CHECK_EQ(lines, runner::registered_versions().size());
    for (const auto& v : runner::registered_versions()) CHECK(runner::engine_step_index(v.step) < runner::kEngineSteps.size());
    // Exactly one default per registered step.
    for (const auto& v : runner::registered_versions()) {
      int defaults = 0;
      for (const auto& w : runner::registered_versions())
        if (w.step == v.step && w.is_default) ++defaults;
      CHECK_EQ(defaults, 1);
    }
  }
  // implemented: check (step 1), plan and characters (step 2); every later step is not yet
  for (std::size_t i = 0; i < names.size(); ++i) CHECK_EQ(runner::is_implemented(names[i]), i <= 2);

  // mqm gate: steps 3 to 8 are not implemented, exit code 3; steps outside 1..8 are failures.
  for (int step = 3; step <= 8; ++step) CHECK_EQ(runner::gate_command(gate_options(step)), runner::kNotImplemented);
  CHECK_EQ(runner::gate_command(gate_options(0)), runner::kFailure);
  CHECK_EQ(runner::gate_command(gate_options(9)), runner::kFailure);
  CHECK_EQ(runner::gate_command(gate_options(-1)), runner::kFailure);
  CHECK_EQ(runner::kDone, 0);
  CHECK_EQ(runner::kNotImplemented, 3);
  CHECK_EQ(runner::kCheckFailed, 4);

  // --version: a version of a step that exists must exist; a step that does not exist is refused; versions of steps not
  // implemented are accepted.
  {
    runner::GateOptions g = gate_options(3);
    g.versions = {{"gram", "split"}, {"solve", "mosek"}};
    CHECK_EQ(runner::gate_command(g), runner::kNotImplemented);
    g.versions = {{"check", "two"}};
    CHECK_EQ(runner::gate_command(g), runner::kFailure);
    g.versions = {{"nosuch", "one"}};
    CHECK_EQ(runner::gate_command(g), runner::kFailure);
    CHECK(runner::version_problem(g).find("nosuch") != std::string::npos);
    g.versions = {{"check", "one"}};
    CHECK(runner::version_problem(g).empty());
    CHECK_EQ(runner::chosen_version(g, "check"), std::string("one"));
    g.versions.clear();
    CHECK_EQ(runner::chosen_version(g, "check"), std::string("one"));   // the default
    CHECK(runner::chosen_version(g, "gram").empty());
  }

  // mqm run: steps not implemented give 3, unknown steps and bad combinations fail.
  {
    runner::RunOptions r;
    r.model = "some_model";
    r.steps = {"gram"};
    CHECK_EQ(runner::run_command(r), runner::kNotImplemented);
    r.steps = {"rows", "specialize", "elimination"};
    CHECK_EQ(runner::run_command(r), runner::kNotImplemented);
    r.steps = {"operator_set", "units", "quotient", "gram"};
    CHECK_EQ(runner::run_command(r), runner::kNotImplemented);
    r.steps = {"nosuch"};
    CHECK_EQ(runner::run_command(r), runner::kFailure);
    r.steps = {"gram", "nosuch"};
    CHECK_EQ(runner::run_command(r), runner::kFailure);
    r.steps.clear();
    CHECK_EQ(runner::run_command(r), runner::kFailure);   // neither --steps nor --through
    r.through = "nosuch";
    CHECK_EQ(runner::run_command(r), runner::kFailure);
    r.steps = {"gram"};
    r.through = "gram";
    CHECK_EQ(runner::run_command(r), runner::kFailure);   // both
    r.through.clear();
    r.versions = {{"check", "two"}};
    CHECK_EQ(runner::run_command(r), runner::kFailure);
  }
  return testing::finish("runner_commands");
}
