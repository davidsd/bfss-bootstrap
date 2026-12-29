// keys_bench MODEL SETTINGS LEVEL: plan -> characters -> keys on one model, with per-stage and per-sector wall times.
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <string>

#include "steps/keys/keys_step.h"
#include "item_cache.h"
#include "support.h"

using namespace mqm;
using namespace mqm::characters_step_test;

int main(int argc, char** argv) {
  if (argc < 4) {
    std::fprintf(stderr, "usage: keys_bench MODEL SETTINGS LEVEL [THREADS [all|old [STATE]]]\n");
    return 2;
  }
  const CheckFacts facts = check_facts(model_text(argv[1]), argv[1], argv[2]);  // the check step's, before the timer
  const auto t0 = std::chrono::steady_clock::now();
  const plan::SymmetryMode mode = argc > 5 && std::string(argv[5]) == "old" ? plan::SymmetryMode::old : plan::SymmetryMode::all;
  const std::string state = argc > 6 ? argv[6] : "";
  const steps::plan::Output p = plan_of(model_text(argv[1]), argv[1], argv[2], std::atoi(argv[3]), mode, 1, state, &facts);
  const steps::characters::Output c = characters_of(p.payload);
  const auto t1 = std::chrono::steady_clock::now();
  steps::keys::Input in;
  in.plan_payload = p.payload;
  in.characters_payload = c.payload;
  in.threads = argc > 4 ? std::atoi(argv[4]) : 1;
  in.cache_dir = bench_cache::item_cache_dir();  // MQM_ITEM_CACHE: sectors reused across levels (never when timing keys)
  const steps::keys::Output k = steps::keys::run(in);
  const auto t2 = std::chrono::steady_clock::now();
  std::int64_t keys = 0;
  for (const auto& s : k.sectors) {
    keys += static_cast<std::int64_t>(s.members.size());
    if (s.seconds > 0.5) std::printf("  sector %s: rank %zu, %lld draws, %.2f s\n", s.label.c_str(), s.members.size(),
                                     static_cast<long long>(s.candidates), s.seconds);
  }
  std::printf("%s %s L%s: plan+characters %.3f s, keys %.3f s: %zu sectors, %lld keys\n", argv[1], argv[2], argv[3],
              std::chrono::duration<double>(t1 - t0).count(), std::chrono::duration<double>(t2 - t1).count(),
              k.sectors.size(), static_cast<long long>(keys));
  if (!in.cache_dir.empty())
    std::printf("keys cache: %lld of %zu sectors reused, %zu certified\n", static_cast<long long>(k.sectors_cached), k.sectors.size(),
                k.sectors.size() - static_cast<std::size_t>(k.sectors_cached));
  return 0;
}
