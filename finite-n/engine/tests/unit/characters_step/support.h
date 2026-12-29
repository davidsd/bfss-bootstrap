#pragma once
// Shared helpers of the tests of the plan and characters steps: checks, model texts and the two steps run in order.
#include <cstdio>
#include <fstream>
#include <iterator>
#include <map>
#include <optional>
#include <string>
#include <vector>

#include "model/check.h"
#include "model/expand.h"
#include "model/parse.h"
#include "steps/characters/characters_step.h"
#include "steps/plan/plan_step.h"

namespace mqm::characters_step_test {

inline int& failures() {
  static int n = 0;
  return n;
}

#define CHECK(cond)                                                                 \
  do {                                                                              \
    if (!(cond)) {                                                                  \
      std::fprintf(stderr, "%s:%d: CHECK failed: %s\n", __FILE__, __LINE__, #cond); \
      ++mqm::characters_step_test::failures();                                      \
    }                                                                               \
  } while (0)

#define CHECK_THROWS(stmt, type)                                                                   \
  do {                                                                                             \
    bool thrown_ = false;                                                                          \
    try {                                                                                          \
      stmt;                                                                                        \
    } catch (const type&) {                                                                        \
      thrown_ = true;                                                                              \
    } catch (...) {                                                                                \
    }                                                                                              \
    if (!thrown_) {                                                                                \
      std::fprintf(stderr, "%s:%d: CHECK failed: %s does not throw %s\n", __FILE__, __LINE__, #stmt, #type); \
      ++mqm::characters_step_test::failures();                                                     \
    }                                                                                              \
  } while (0)

inline int finish(const char* name) {
  if (failures() == 0) {
    std::printf("%s: all checks passed\n", name);
    return 0;
  }
  std::fprintf(stderr, "%s: %d check(s) failed\n", name, failures());
  return 1;
}

inline std::string read_file(const std::string& path) {
  std::ifstream in(path, std::ios::binary);
  return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
}

inline std::string model_text(const std::string& file) { return read_file(std::string(MQM_MODELS_DIR) + "/" + file + ".model"); }

struct Run {
  steps::plan::Output plan;
  steps::characters::Output characters;
};

// What the check step records for the plan step (its output's `gradings` and `observables` sections): the sign gradings
// when the model solves them (model::sign_gradings) and the observables' parity patterns, from the whole expansion.
// Benches compute them before their timers, as the check step does before the plan step in a run.
struct CheckFacts {
  std::optional<std::vector<std::vector<int>>> gradings;
  std::vector<model::ObservableParities> observables;
};
inline CheckFacts check_facts(const std::string& text, const std::string& name, const std::string& set) {
  const model::Model m = model::parse_model(text, name + ".model", name);
  const model::ExpandedModel e = model::expand(m, model::Settings::parse(set), 1);
  CheckFacts out;
  for (const model::Symmetry& s : m.symmetries)
    if (s.kind == model::Symmetry::Kind::gradings_solve) out.gradings = model::sign_gradings(m, e);
  out.observables = model::observable_parities(e);
  return out;
}

inline steps::plan::Output plan_of(const std::string& text, const std::string& name, const std::string& set, int level,
                                   plan::SymmetryMode mode, int threads = 1, const std::string& state = "",
                                   const CheckFacts* facts = nullptr) {
  steps::plan::Input in;
  in.model_name = name;
  in.model_text = text;
  in.settings = model::Settings::parse(set);
  in.options.level = level;
  in.options.mode = mode;
  in.options.state = state;
  in.threads = threads;
  if (facts) in.gradings = facts->gradings, in.observables = facts->observables;
  return steps::plan::run(in);
}

inline steps::characters::Output characters_of(const std::vector<std::byte>& plan_payload, int threads = 1) {
  steps::characters::Input in;
  in.plan_payload = plan_payload;
  in.threads = threads;
  return steps::characters::run(in);
}

inline steps::characters::Output run(const std::string& text, const std::string& name, const std::string& set, int level,
                                     plan::SymmetryMode mode, int threads = 1) {
  return characters_of(plan_of(text, name, set, level, mode, threads).payload, threads);
}

// label -> count, for comparisons.
inline std::map<std::string, long> counts_of(const steps::characters::Output& out) {
  std::map<std::string, long> m;
  for (const steps::characters::SectorCount& s : out.sectors) m[s.label] = s.characters;
  return m;
}

}  // namespace mqm::characters_step_test
