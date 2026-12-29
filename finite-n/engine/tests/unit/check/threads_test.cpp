// The thread count changes only the wall time: every finding, the audit and the rows are identical.
#include "check.h"

using namespace mqm;
using namespace mqm::check_test;

int main() {
  struct Case {
    const char* file;
    const char* set;
    const char* drop;   // a line removed, so that the audit has extra generators to name; empty for none
  };
  for (const Case& c : {Case{"bfss", "N=2", ""}, Case{"sym_qm_d6", "N=2", "global_generators R\n"}}) {
    std::string text = model_text(c.file);
    if (*c.drop != '\0') text = replaced(text, c.drop, "");
    const model::CheckReport one = run(text, c.file, c.set, 1);
    for (const int threads : {2, 4}) {
      const model::CheckReport many = run(text, c.file, c.set, threads);
      CHECK(many.text() == one.text());
      CHECK(many.gate_rows() == one.gate_rows());
      CHECK(many.audit.upper_bound == one.audit.upper_bound);
      CHECK(many.audit.extra == one.audit.extra);
    }
  }
  return finish("check_threads");
}
