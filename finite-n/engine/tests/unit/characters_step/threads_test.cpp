// The thread count changes only the wall time: the plan payload and the characters payload are byte-identical.
#include "support.h"

using namespace mqm;
using namespace mqm::characters_step_test;

int main() {
  struct Case {
    const char* file;
    const char* set;
    int level;
  };
  for (const Case& c : {Case{"bfss", "N=2", 6}, Case{"bfss_deformed", "N=2", 4}}) {
    for (const plan::SymmetryMode mode : {plan::SymmetryMode::old, plan::SymmetryMode::all}) {
      const steps::plan::Output p1 = plan_of(model_text(c.file), c.file, c.set, c.level, mode, 1);
      for (const int threads : {2, 4}) {
        const steps::plan::Output pn = plan_of(model_text(c.file), c.file, c.set, c.level, mode, threads);
        CHECK(pn.payload == p1.payload);
      }
      steps::characters::Output c1;
      bool implemented = true;
      try {
        c1 = characters_of(p1.payload, 1);
      } catch (const steps::characters::NotImplemented&) {
        implemented = false;
      }
      for (const int threads : {2, 4}) {
        if (!implemented) {
          CHECK_THROWS(characters_of(p1.payload, threads), steps::characters::NotImplemented);
          continue;
        }
        const steps::characters::Output cn = characters_of(p1.payload, threads);
        CHECK(cn.payload == c1.payload);
        CHECK(cn.gate_rows == c1.gate_rows);
      }
    }
  }
  return finish("characters_step_threads");
}
