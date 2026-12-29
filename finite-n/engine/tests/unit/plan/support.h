#pragma once
// Shared helpers of the plan tests (src/plan): checks, model texts, and plans built from them.
#include <cstdio>
#include <fstream>
#include <iterator>
#include <string>
#include <vector>

#include "model/expand.h"
#include "model/parse.h"
#include "plan/plan.h"

namespace mqm::plan_test {

inline int& failures() {
  static int n = 0;
  return n;
}

#define CHECK(cond)                                                                 \
  do {                                                                              \
    if (!(cond)) {                                                                  \
      std::fprintf(stderr, "%s:%d: CHECK failed: %s\n", __FILE__, __LINE__, #cond); \
      ++mqm::plan_test::failures();                                                 \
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
      ++mqm::plan_test::failures();                                                                \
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

// The plan of a model text (its name is the `model` statement's) at the given settings, level, mode and state.
inline plan::Plan make(const std::string& text, const std::string& name, const std::string& set, int level,
                       plan::SymmetryMode mode, const std::string& state = "") {
  const model::Model m = model::parse_model(text, name + ".model", name);
  const model::Settings settings = model::Settings::parse(set);
  const model::ExpandedModel e = model::expand(m, settings, 1);
  plan::PlanOptions options;
  options.level = level;
  options.mode = mode;
  options.state = state;
  return plan::make_plan(m, e, options);
}

inline const plan::PlanSymmetry* symmetry(const plan::Plan& p, const std::string& name) {
  for (const plan::PlanSymmetry& s : p.symmetries)
    if (s.name == name) return &s;
  return nullptr;
}

inline int letter_index(const plan::Plan& p, const std::string& name) {
  for (std::size_t i = 0; i < p.letters.size(); ++i)
    if (p.letters[i].name == name) return static_cast<int>(i);
  return -1;
}

// Counts with the named letters set and every other letter zero.
inline std::vector<int> content(const plan::Plan& p, const std::vector<std::pair<std::string, int>>& named) {
  std::vector<int> counts(p.letters.size(), 0);
  for (const auto& [name, n] : named) counts[static_cast<std::size_t>(letter_index(p, name))] = n;
  return counts;
}

// Two plans equal field by field.
inline bool same(const plan::Plan& a, const plan::Plan& b) {
  if (a.model_name != b.model_name || a.state != b.state || a.level != b.level || a.mode != b.mode ||
      !(a.max_key_weight == b.max_key_weight) || a.factors.size() != b.factors.size() ||
      a.restrictions.size() != b.restrictions.size() || a.letters.size() != b.letters.size() ||
      a.symmetries.size() != b.symmetries.size())
    return false;
  for (std::size_t i = 0; i < a.factors.size(); ++i) {
    const group::GroupFactor &x = a.factors[i], &y = b.factors[i];
    if (x.name != y.name || x.type != y.type || x.n != y.n || x.role != y.role) return false;
  }
  for (std::size_t i = 0; i < a.restrictions.size(); ++i)
    if (a.restrictions[i].factor != b.restrictions[i].factor || a.restrictions[i].blocks != b.restrictions[i].blocks) return false;
  for (std::size_t i = 0; i < a.letters.size(); ++i) {
    const plan::PlanLetter &x = a.letters[i], &y = b.letters[i];
    if (x.name != y.name || x.fermion != y.fermion || !(x.weight == y.weight) || x.dagger_sign != y.dagger_sign ||
        x.conjugate != y.conjugate || x.rep.fermion != y.rep.fermion || x.rep.parts.size() != y.rep.parts.size())
      return false;
    for (std::size_t k = 0; k < x.rep.parts.size(); ++k)
      if (x.rep.parts[k].factor != y.rep.parts[k].factor || x.rep.parts[k].kind != y.rep.parts[k].kind ||
          !(x.rep.parts[k].charge == y.rep.parts[k].charge))
        return false;
  }
  for (std::size_t i = 0; i < a.symmetries.size(); ++i) {
    const plan::PlanSymmetry &x = a.symmetries[i], &y = b.symmetries[i];
    if (x.name != y.name || x.kind != y.kind || x.applied != y.applied || x.reason != y.reason || x.action != y.action ||
        x.factor.size() != y.factor.size() || x.reverses_fermions != y.reverses_fermions || x.charge.size() != y.charge.size())
      return false;
    for (std::size_t k = 0; k < x.factor.size(); ++k)
      if (!(x.factor[k] == y.factor[k])) return false;
    for (std::size_t k = 0; k < x.charge.size(); ++k)
      if (!(x.charge[k] == y.charge[k])) return false;
  }
  return true;
}

}  // namespace mqm::plan_test
