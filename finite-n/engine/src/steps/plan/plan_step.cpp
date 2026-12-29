// The plan step, version "one" (docs/DESIGN.md §3.4, §7; docs/FILE_FORMATS.md §11.2).
#include "steps/plan/plan_step.h"

#include "model/parse.h"
#include "plan/plan.h"

namespace mqm::steps::plan {

Output run(const Input& in) {
  const model::Model parsed = model::parse_model(in.model_text, in.model_name + ".model", in.model_name);
  // The plan reads the factors, components and parameters; the operators only to solve the sign gradings and the
  // observables only for their parity patterns, both of which the check step records (in.gradings, in.observables).
  // Measured with an SU(3) gauge factor: expanding the operators and observables was 0.32 s of the 0.33 s plan step.
  bool solves = false;
  for (const model::Symmetry& s : parsed.symmetries) solves = solves || s.kind == model::Symmetry::Kind::gradings_solve;
  const bool operators_known = !solves || in.gradings.has_value();
  const model::ExpandScope scope = !operators_known       ? model::ExpandScope::all
                                   : in.observables.has_value() ? model::ExpandScope::setup
                                                                : model::ExpandScope::observables;
  const model::ExpandedModel expanded = model::expand(parsed, in.settings, in.threads, scope);
  mqm::plan::PlanOptions options = in.options;
  if (in.gradings) options.gradings = &*in.gradings;
  if (in.observables) options.observables = &*in.observables;
  Output out;
  out.plan = mqm::plan::make_plan(parsed, expanded, options);
  out.payload = mqm::plan::encode(out.plan);
  return out;
}

}  // namespace mqm::steps::plan
