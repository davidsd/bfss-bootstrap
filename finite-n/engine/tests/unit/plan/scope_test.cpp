// The plan step with what the check step records (the sign gradings and the observables' parity patterns) expands only
// the model's setup (model::ExpandScope::setup), or only the observables with the gradings alone: the plans built that way
// are byte for byte the plan built from the full expansion, on every model and both symmetry modes; the tables round-trip.
#include "model/check.h"
#include "model/expand.h"
#include "model/parse.h"
#include "plan/plan.h"
#include "support.h"

using namespace mqm;
using namespace mqm::plan_test;

int main() {
  struct Case {
    const char* model;
    const char* settings;
  };
  const Case cases[] = {{"bfss", "N=2"}, {"bfss", "N=3"}, {"ym", "N=2,d=3"}, {"bfss_deformed", "N=2,theta=0"},
                        {"sym_qm_d3", "N=2"}, {"sym_qm_d4", "N=2"}, {"sym_qm_d6", "N=2"}};
  for (const Case& c : cases) {
    const model::Model m = model::parse_model(model_text(c.model), std::string(c.model) + ".model", c.model);
    const model::Settings s = model::Settings::parse(c.settings);
    const model::ExpandedModel full = model::expand(m, s, 1);
    const model::ExpandedModel obs = model::expand(m, s, 1, model::ExpandScope::observables);
    const model::ExpandedModel setup = model::expand(m, s, 1, model::ExpandScope::setup);
    CHECK(obs.operators.empty() && setup.operators.empty() && setup.observables.empty());
    // the check output's tables, written and read back
    const std::vector<std::vector<int>> g = model::parse_gradings_table(model::gradings_table(model::sign_gradings(m, full)));
    CHECK(g == model::sign_gradings(m, full));
    const std::vector<model::ObservableParities> parities =
        model::parse_observables_table(model::observables_table(model::observable_parities(full)));
    CHECK(parities.size() == full.observables.size());
    for (const plan::SymmetryMode mode : {plan::SymmetryMode::all, plan::SymmetryMode::old}) {
      plan::PlanOptions o;
      o.level = 6;
      o.mode = mode;
      const std::vector<std::byte> a = plan::encode(plan::make_plan(m, full, o));
      o.gradings = &g;
      CHECK(a == plan::encode(plan::make_plan(m, obs, o)));
      o.observables = &parities;
      CHECK(a == plan::encode(plan::make_plan(m, setup, o)));
    }
  }
  return finish("plan_scope");
}
