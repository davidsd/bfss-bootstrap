// The check step, version "one" (docs/DESIGN.md §7; docs/FILE_FORMATS.md §11.1).
#include "steps/check/check_step.h"

#include "model/parse.h"
#include "steps/check/payload.h"

namespace mqm::steps::check {

Output run(const Input& in) {
  const model::Model parsed = model::parse_model(in.model_text, in.model_name + ".model", in.model_name);
  model::CheckOptions options;
  options.threads = in.threads;

  Output out;
  out.report = model::check_model(parsed, in.settings, options);
  const std::string gradings = out.report.gradings ? model::gradings_table(*out.report.gradings) : std::string();
  const std::string observables = model::observables_table(out.report.observables);
  out.payload = encode_payload(in.model_text, canonical_settings(in.settings), rows_table(out.report.gate_rows()),
                               out.report.text(), out.report.gradings ? &gradings : nullptr, &observables);
  return out;
}

}  // namespace mqm::steps::check
