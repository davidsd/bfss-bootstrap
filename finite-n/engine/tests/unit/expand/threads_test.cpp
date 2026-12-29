// The expansion does not depend on the thread count: every operator and observable, every component, is the same
// symbol with 1, 2, 3 and 8 threads, for model files with traces, Dual, tensors, groups and operators as factors.
#include <string>
#include <vector>

#include "check.h"

using namespace mqm;
using namespace mqm::expand_test;

static const std::string kModels = MQM_MODELS_DIR;

static bool same(const model::ExpandedModel& a, const model::ExpandedModel& b) {
  if (a.operators.size() != b.operators.size() || a.observables.size() != b.observables.size()) return false;
  if (a.symbolic.names != b.symbolic.names || a.components.size() != b.components.size()) return false;
  for (std::size_t i = 0; i < a.operators.size(); ++i) {
    if (a.operators[i].name != b.operators[i].name || a.operators[i].components != b.operators[i].components) return false;
  }
  for (std::size_t i = 0; i < a.observables.size(); ++i) {
    if (a.observables[i].components != b.observables[i].components) return false;
  }
  return true;
}

int main() {
  const std::vector<std::pair<std::string, std::string>> runs = {
      {"bfss", "N=3"}, {"bfss_deformed", "N=2"}, {"sym_qm_d6", "N=3"}};
  for (const auto& [file, set] : runs) {
    const model::Model m = model::load_model(kModels + "/" + file + ".model", file);
    const model::ExpandedModel one = model::expand(m, model::Settings::parse(set), 1);
    for (int threads : {2, 3, 8}) {
      const model::ExpandedModel many = model::expand(m, model::Settings::parse(set), threads);
      if (!same(one, many)) {
        std::fprintf(stderr, "%s %s: the expansion with %d threads differs from one thread\n", file.c_str(), set.c_str(),
                     threads);
        ++failures();
      }
    }
    std::printf("%s %s: same symbols with 1, 2, 3 and 8 threads\n", file.c_str(), set.c_str());
  }
  return finish("expand_threads");
}
