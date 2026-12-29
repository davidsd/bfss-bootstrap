// The rows step against the old engine's exported sizes (reference/<model>/sizes.tsv): keys_total and rows_rank per
// level, for the models and levels the families cover so far. Nothing is special-cased: one pipeline per case.
#include <cstdio>
#include <cstdlib>

#include "steps/keys/keys_step.h"
#include "steps/rows/rows_step.h"
#include "support.h"

using namespace mqm;
using namespace mqm::characters_step_test;

namespace {

int differing = 0;

void reference(const char* file, const char* set, int level, long long keys, long long rank) {
  const steps::plan::Output p = plan_of(model_text(file), file, set, level, plan::SymmetryMode::old);
  const steps::characters::Output c = characters_of(p.payload);
  steps::keys::Input ki;
  ki.plan_payload = p.payload;
  ki.characters_payload = c.payload;
  ki.threads = 4;
  const steps::keys::Output k = steps::keys::run(ki);
  steps::rows::Input ri;
  ri.model_name = file;
  ri.model_text = model_text(file);
  ri.settings = model::Settings::parse(set);
  ri.plan_payload = p.payload;
  ri.keys_payload = k.payload;
  ri.threads = 4;
  const steps::rows::Output r = steps::rows::run(ri);
  const bool ok = r.keys == keys && r.rank == rank;
  std::printf("%s %s L%d: keys %lld (reference %lld), rows rank %lld (reference %lld) %s\n", file, set, level,
              static_cast<long long>(r.keys), keys, static_cast<long long>(r.rank), rank, ok ? "ok" : "DIFFERS");
  if (!ok) ++differing;
}

}  // namespace

int main() {
  reference("bfss", "N=2", 4, 6, 2);
  reference("bfss", "N=2", 6, 22, 15);
  reference("bfss", "N=2", 8, 79, 67);
  reference("bfss", "N=3", 4, 7, 2);
  if (differing) std::fprintf(stderr, "rows_step: %d cases differ from the reference\n", differing);
  return differing ? EXIT_FAILURE : EXIT_SUCCESS;
}
