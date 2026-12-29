// model::sign_gradings and the gradings in the plan (docs/MODEL_FORMAT.md §6; docs/DESIGN.md §5.4).
//
// Hand derivation for BFSS: a sign per letter must keep the brackets, so s_X s_Pi = 1; Q contains Pi psi and X X psi, so
// s_Pi = s_X^2 = 1, hence s_X = s_Pi = 1; only s_psi is free, and s_psi = -1 is fermion parity itself. Modulo fermion
// parity, no generator remains, at every N.
#include "support.h"

#include "model/check.h"

using namespace mqm;
using namespace mqm::plan_test;

namespace {

std::vector<std::vector<int>> gradings_of(const std::string& text, const std::string& name, const std::string& set) {
  const model::Model m = model::parse_model(text, name + ".model", name);
  const model::ExpandedModel e = model::expand(m, model::Settings::parse(set), 1);
  return model::sign_gradings(m, e);
}

void bfss_has_none() {
  CHECK(gradings_of(model_text("bfss"), "bfss", "N=2").empty());
  CHECK(gradings_of(model_text("bfss"), "bfss", "N=3").empty());
}

// Two decoupled oscillators: x1 p1 and x2 p2 flip together, separately: two generators.
const char* const kTwoOscillators = R"(model two
letter x1 : boson real rep=() weight=2 dagger=+1
letter p1 : boson real rep=() weight=4 dagger=-1
letter x2 : boson real rep=() weight=2 dagger=+1
letter p2 : boson real rep=() weight=4 dagger=-1
bracket x1 p1 = 1
bracket x2 p2 = 1
operator H even hermitian = - 1/2 p1 p1 + 1/2 x1 x1 - 1/2 p2 p2 + 1/2 x2 x2
hamiltonian H
symmetry gradings solve OLD
observable n = x1 x1 + x2 x2
observable m = p1 p2 x1 x2
state s {
  energy free
}
)";

std::string two(const std::string& old_mark, const std::string& extra_observable = "") {
  std::string text = kTwoOscillators;
  const std::size_t at = text.find("OLD");
  text.replace(at, 3, old_mark);
  if (!extra_observable.empty()) {
    const std::size_t obs = text.find("state s");
    text.insert(obs, extra_observable);
  }
  return text;
}

void two_oscillators() {
  const std::vector<std::vector<int>> g = gradings_of(two(""), "two", "");
  // The solution space is {s : s_x1 = s_p1, s_x2 = s_p2}: two generators, reduced echelon.
  CHECK(g.size() == 2);
  if (g.size() == 2) {
    CHECK((g[0] == std::vector<int>{-1, -1, 1, 1} && g[1] == std::vector<int>{1, 1, -1, -1}) ||
          (g[1] == std::vector<int>{-1, -1, 1, 1} && g[0] == std::vector<int>{1, 1, -1, -1}));
  }
  // In the plan: fermion parity first, then gradings#1 and gradings#2, each a scalar with the signs as factors.
  const plan::Plan old_unmarked = make(two(""), "two", "", 3, plan::SymmetryMode::old);
  CHECK(old_unmarked.symmetries.size() == 3);
  CHECK(old_unmarked.symmetries[0].name == "fermion_parity" && old_unmarked.symmetries[0].applied);
  CHECK(old_unmarked.symmetries[1].name == "gradings#1" && old_unmarked.symmetries[2].name == "gradings#2");
  CHECK(!old_unmarked.symmetries[1].applied && !old_unmarked.symmetries[2].applied);   // not marked old
  const plan::Plan old_marked = make(two("old"), "two", "", 3, plan::SymmetryMode::old);
  CHECK(old_marked.symmetries[1].applied && old_marked.symmetries[2].applied);
  const plan::Plan all = make(two(""), "two", "", 3, plan::SymmetryMode::all);
  CHECK(all.symmetries[1].applied && all.symmetries[2].applied);   // both observables are even
  for (const plan::PlanSymmetry& s : all.symmetries) {
    CHECK(s.action == plan::SectorAction::scalar);
    if (s.name == "gradings#1") {
      // scalar of x1^2: the sign of x1 squared; of x1 alone: the sign itself.
      const exact::QI one = all.scalar(s, content(all, {{"x1", 1}}));
      const exact::QI two_ = all.scalar(s, content(all, {{"x1", 2}, {"p2", 1}}));
      CHECK(one == s.factor[0]);
      CHECK(two_ == s.factor[3]);
    }
  }
  // An odd observable keeps the grading out of --symmetries all, with the observable named in the reason.
  const plan::Plan odd = make(two("", "observable odd = x1 x2\n"), "two", "", 3, plan::SymmetryMode::all);
  bool found_unapplied = false;
  for (const plan::PlanSymmetry& s : odd.symmetries)
    if (s.name.rfind("gradings#", 0) == 0 && !s.applied) {
      found_unapplied = true;
      CHECK(s.reason.find("odd") != std::string::npos);
    }
  CHECK(found_unapplied);
}

}  // namespace

int main() {
  bfss_has_none();
  two_oscillators();
  return finish("plan_gradings");
}
