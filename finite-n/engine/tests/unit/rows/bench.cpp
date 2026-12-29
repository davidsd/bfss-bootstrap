// rows_bench MODEL SETTINGS LEVEL [THREADS]: plan -> characters -> keys -> rows on one model, with wall times, the row
// families and the rank (to compare with reference/<model>/sizes.tsv).
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <string>

#include "steps/elimination/elimination_step.h"
#include "steps/keys/keys_step.h"
#include "steps/rows/rows_step.h"
#include "item_cache.h"
#include "support.h"

using namespace mqm;
using namespace mqm::characters_step_test;

int main(int argc, char** argv) {
  std::setvbuf(stdout, nullptr, _IOLBF, 0);  // lines reach a log even when the run is stopped
  if (argc >= 3 && std::string(argv[1]) == "elim") {
    // rows_bench elim PAYLOAD: the elimination alone, on a rows payload saved by MQM_SAVE_ROWS=PAYLOAD
    std::ifstream in(argv[2], std::ios::binary);
    const std::vector<char> bytes((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    steps::elimination::Input ei;
    ei.rows_payload.resize(bytes.size());
    for (std::size_t i = 0; i < bytes.size(); ++i) ei.rows_payload[i] = static_cast<std::byte>(bytes[i]);
    ei.threads = argc > 3 ? std::atoi(argv[3]) : 1;
    const auto te = std::chrono::steady_clock::now();
    const steps::elimination::Output e = steps::elimination::run(ei);
    std::printf("elimination: rank %lld, %zu free keys, %d primes, largest %d bits, %.3f s\n", static_cast<long long>(e.rank),
                e.free_keys.size(), e.primes, e.bits, std::chrono::duration<double>(std::chrono::steady_clock::now() - te).count());
    return 0;
  }
  if (argc < 4) {
    std::fprintf(stderr, "usage: rows_bench MODEL SETTINGS LEVEL [THREADS [all|old]] | rows_bench elim PAYLOAD\n");
    return 2;
  }
  const int threads = argc > 4 ? std::atoi(argv[4]) : 1;
  const CheckFacts facts = check_facts(model_text(argv[1]), argv[1], argv[2]);  // the check step's, before the timer
  const auto t0 = std::chrono::steady_clock::now();
  // the 5th argument chooses the symmetries: "all" (every certified one; the default) or "old" (those the old engine applied)
  const plan::SymmetryMode mode = argc > 5 && std::string(argv[5]) == "old" ? plan::SymmetryMode::old : plan::SymmetryMode::all;
  const steps::plan::Output p = plan_of(model_text(argv[1]), argv[1], argv[2], std::atoi(argv[3]), mode, 1, "", &facts);
  const steps::characters::Output c = characters_of(p.payload);
  steps::keys::Input ki;
  ki.plan_payload = p.payload;
  ki.characters_payload = c.payload;
  ki.threads = threads;
  ki.cache_dir = bench_cache::item_cache_dir();  // MQM_ITEM_CACHE: sectors reused across levels
  const steps::keys::Output k = steps::keys::run(ki);
  const auto t1 = std::chrono::steady_clock::now();
  steps::rows::Input ri;
  ri.model_name = argv[1];
  ri.model_text = model_text(argv[1]);
  ri.settings = model::Settings::parse(argv[2]);
  ri.plan_payload = p.payload;
  ri.keys_payload = k.payload;
  ri.threads = threads;
  ri.cache_dir = bench_cache::item_cache_dir();  // MQM_ITEM_CACHE: multiplier spaces reused across levels
  const steps::rows::Output r = steps::rows::run(ri);
  if (const char* save = std::getenv("MQM_SAVE_ROWS")) {  // the rows payload, for `rows_bench elim`
    std::ofstream o(save, std::ios::binary);
    o.write(reinterpret_cast<const char*>(r.payload.data()), static_cast<std::streamsize>(r.payload.size()));
  }
  if (std::getenv("MQM_ROWS_ONLY")) {  // stop before the elimination (it can be run alone on the saved payload)
    std::printf("rows %.3f s (rows only)\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count());
    return 0;
  }
  const auto t2 = std::chrono::steady_clock::now();
  for (const auto& fa : r.families)
    std::printf("  %s %s side %d: %lld contents, %lld rows, rank +%lld, %lld terms\n", fa.name.c_str(), fa.generator.c_str(),
                fa.side, static_cast<long long>(fa.contents), static_cast<long long>(fa.multipliers),
                static_cast<long long>(fa.rank_gain), static_cast<long long>(fa.terms));
  std::printf("  phases: context %.3f s, certify %.3f s, evaluate %.3f s\n", r.context_seconds, r.certify_seconds,
              r.evaluate_seconds);
  if (!ri.cache_dir.empty())
    std::printf("  item cache: keys %lld of %zu sectors reused, rows %lld sector probes, %lld multiplier spaces, %lld jobs, %lld exact rows reused\n",
                static_cast<long long>(k.sectors_cached), k.sectors.size(), static_cast<long long>(r.contexts_cached),
                static_cast<long long>(r.spaces_cached), static_cast<long long>(r.jobs_cached), static_cast<long long>(r.exact_cached));
  std::printf("  exact rows: %d primes, largest %d bits, %.3f s\n", r.exact_primes, r.exact_bits, r.exact_seconds);
  const auto t3 = std::chrono::steady_clock::now();
  steps::elimination::Input ei;
  ei.rows_payload = r.payload;
  ei.threads = threads;
  ei.cache_dir = ri.cache_dir;  // MQM_ITEM_CACHE: the output for exactly these rows reused (odd levels)
  const steps::elimination::Output e = steps::elimination::run(ei);
  std::printf("  elimination%s: rank %lld, %zu free keys, %d primes, largest %d bits, %.3f s\n", e.cached ? " (cached)" : "", static_cast<long long>(e.rank),
              e.free_keys.size(), e.primes, e.bits, std::chrono::duration<double>(std::chrono::steady_clock::now() - t3).count());
  const auto t4 = std::chrono::steady_clock::now();
  // the last number is the old engine's "rows" stage: rows and elimination (wall)
  std::printf("%s %s L%s: keys %lld (%.3f s), rows generated %lld, rank %lld, free %lld (%.3f s), rows+elimination %.3f s\n",
              argv[1], argv[2], argv[3], static_cast<long long>(r.keys), std::chrono::duration<double>(t1 - t0).count(),
              static_cast<long long>(r.rows_generated), static_cast<long long>(r.rank),
              static_cast<long long>(r.keys - r.rank), std::chrono::duration<double>(t2 - t1).count(),
              std::chrono::duration<double>((t2 - t1) + (t4 - t3)).count());
  return 0;
}
