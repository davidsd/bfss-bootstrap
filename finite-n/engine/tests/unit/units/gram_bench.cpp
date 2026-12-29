// gram_bench MODEL SETTINGS LEVEL [THREADS [STATE]]: plan -> keys -> the rows' coordinates (MQM_STAGE_CACHE=DIR: keys and
// rows payloads cached there for debugging later stages; MQM_LOAD_ROWS=PAYLOAD: a
// rows payload saved by MQM_SAVE_ROWS) -> units -> Gram entries (plan::gram_entries, every block at once; one prime, or MQM_GRAM_PRIMES=k with every coefficient reconstructed).
// Prints the stages' wall times, the Gram's work counts, and with MQM_GRAM_CHECK=n compares n entries per block (the
// first unit pairs of each content pair) with plan::gram_entry_reference (exact equality modulo the prime).
#include <unistd.h>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <climits>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <sstream>
#include <vector>

#include <flint/fmpq.h>
#include <flint/fmpz.h>
#include <flint/thread_support.h>

#include "census.h"
#include "exact/parallel.h"
#include "model/parse.h"
#include "plan/casimirs.h"
#include "plan/gram.h"
#include "plan/moments.h"
#include "plan/open_content.h"
#include "plan/payload.h"
#include "plan/unit_probes.h"
#include "plan/symmetries.h"
#include "plan/units.h"
#include "plan/valley.h"
#include "steps/gram/gram_step.h"
#include "steps/prepare/prepare_step.h"
#include "steps/solve/solve_step.h"
#include "steps/elimination/elimination_step.h"
#include "steps/keys/keys_step.h"
#include "steps/rows/rows_step.h"
#include "item_cache.h"
#include "support.h"

using namespace mqm;
using namespace mqm::characters_step_test;

namespace {
double since(std::chrono::steady_clock::time_point t) {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count();
}
// The stage cache's keys: a 64-bit FNV-1a hash of the bytes a stage is computed from
std::uint64_t hash_of(const std::string& s) {
  std::uint64_t h = 1469598103934665603ull;
  for (const char x : s) h = (h ^ static_cast<unsigned char>(x)) * 1099511628211ull;
  return h;
}
std::string bytes_of(const std::vector<std::byte>& b) { return std::string(reinterpret_cast<const char*>(b.data()), b.size()); }
std::string hex_of(std::uint64_t h) {
  char buf[17];
  std::snprintf(buf, sizeof buf, "%016llx", static_cast<unsigned long long>(h));
  return buf;
}
bool read_file(const std::string& path, std::vector<std::byte>& out) {
  std::ifstream in(path, std::ios::binary);
  if (!in) return false;
  const std::vector<char> bytes((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
  out.resize(bytes.size());
  for (std::size_t i = 0; i < bytes.size(); ++i) out[i] = static_cast<std::byte>(bytes[i]);
  return true;
}
void write_file(const std::string& path, const std::vector<std::byte>& b) {  // whole or not at all (rename)
  const std::string tmp = path + ".tmp." + std::to_string(::getpid());  // own temporary: processes may share the stage cache
  {
    std::ofstream o(tmp, std::ios::binary);
    o.write(reinterpret_cast<const char*>(b.data()), static_cast<std::streamsize>(b.size()));
  }
  std::rename(tmp.c_str(), path.c_str());
}
}  // namespace

int main(int argc, char** argv) {
  std::setvbuf(stdout, nullptr, _IOLBF, 0);
  if (argc < 4) {
    std::fprintf(stderr, "usage: gram_bench MODEL SETTINGS LEVEL [THREADS [STATE]]\n");
    return 2;
  }
  const int threads = argc > 4 ? std::atoi(argv[4]) : 1;
  // TEMP (2026-11-24): MQM_FLINT_THREADS=N: FLINT's own threads, used by its modular matrix products and so
  // by the dense RREF of a grid certification (plan/factored.cpp rank()), which is one thread otherwise: at L15 the rows
  // stage sat there with the other threads idle (job 7624)
  if (const char* ft = std::getenv("MQM_FLINT_THREADS")) flint_set_num_threads(std::max(1, std::atoi(ft)));
  const std::string state = argc > 5 ? argv[5] : "";
  const int check = std::getenv("MQM_GRAM_CHECK") ? std::atoi(std::getenv("MQM_GRAM_CHECK")) : 0;
  const CheckFacts facts = check_facts(model_text(argv[1]), argv[1], argv[2]);
  const auto t0 = std::chrono::steady_clock::now();
  // TEMP diagnosis (2026-10-08, SU(3) L10): MQM_SYMMETRY_MODE=old plans with the old engine's symmetries only (no C split)
  const char* smode = std::getenv("MQM_SYMMETRY_MODE");
  const plan::SymmetryMode sym_mode = smode && std::string(smode) == "old" ? plan::SymmetryMode::old : plan::SymmetryMode::all;
  const steps::plan::Output p =
      plan_of(model_text(argv[1]), argv[1], argv[2], std::atoi(argv[3]), sym_mode, 1, state, &facts);
  const steps::characters::Output c = characters_of(p.payload);
  steps::keys::Input ki;
  ki.plan_payload = p.payload;
  ki.characters_payload = c.payload;
  ki.threads = threads;
  ki.cache_dir = bench_cache::item_cache_dir();
  // TEMP diagnosis (2026-10-08, SU(3) L10 no interior): MQM_KEYS_METHOD=points|pivots|grid|auto (every sector read the
  // same way; points first appear in SU(3) at L10)
  if (const char* km = std::getenv("MQM_KEYS_METHOD")) ki.method = km;
  // MQM_STAGE_CACHE=DIR (debugging a later stage; never when timing a cached one): the keys and rows payloads read from
  // DIR when present, else computed and written there, each keyed by hashes of everything it is computed from (the
  // plan and characters payloads; the keys and plan payloads, model text and settings). Says so on stderr whenever it
  // reads.
  const char* cache = std::getenv("MQM_STAGE_CACHE");
  const std::string model_key = hex_of(hash_of(model_text(argv[1]) + "|" + argv[2]));
  steps::keys::Output k;
  // 2026-11-30: a read-method choice (MQM_KEYS_METHOD, MQM_KEYS_METHOD_FOR) changes sectors' bases, so it
  // joins the stage-cache key (unset: the path as before)
  std::string method_tag;
  if (std::getenv("MQM_KEYS_METHOD") || std::getenv("MQM_KEYS_METHOD_FOR"))
    method_tag = "_m" + hex_of(hash_of(std::string(std::getenv("MQM_KEYS_METHOD") ? std::getenv("MQM_KEYS_METHOD") : "") + "|" +
                                       (std::getenv("MQM_KEYS_METHOD_FOR") ? std::getenv("MQM_KEYS_METHOD_FOR") : "")));
  const std::string kpath = cache ? std::string(cache) + "/keys_" + hex_of(hash_of(bytes_of(p.payload))) + "_" + hex_of(hash_of(bytes_of(c.payload))) + method_tag + ".bin" : "";
  if (cache && read_file(kpath, k.payload)) {
    std::fprintf(stderr, "stage cache: keys READ (%s): the keys stage was not run\n", kpath.c_str());
  } else {
    k = steps::keys::run(ki);
    // 2026-11-25: MQM_KEYS_FILL (keys_step.cpp) fills the item cache only: no payload to keep
    if (std::getenv("MQM_KEYS_FILL")) {
      std::fprintf(stderr, "MQM_KEYS_FILL=%s: item cache filled, stopping, %.1f s\n", std::getenv("MQM_KEYS_FILL"), since(t0));
      return 0;
    }
    if (cache) write_file(kpath, k.payload);
  }
  // TEMP (2026-11-23): MQM_STOP_AFTER=keys|rows ends the run once that stage is computed and cached (long
  // levels: the keys and rows stages fill MQM_STAGE_CACHE / MQM_ITEM_CACHE in their own job, the Gram in a later one)
  const char* stop_after = std::getenv("MQM_STOP_AFTER");
  if (stop_after && std::string(stop_after) == "keys") {
    std::fprintf(stderr, "MQM_STOP_AFTER=keys: stopping after the keys stage, %.1f s\n", since(t0));
    return 0;
  }
  std::vector<std::byte> rows_payload;
  // the rows depend on the plan (the level's families) as well as the keys: SU(2) L12 and L13 have byte-identical keys
  // payloads, and a key without the plan's hash handed L13 the L12 rows (2026-10-08)
  // the valley cut drops relations, so a run with it has its own rows file (build n55; before, a run with the cut read a
  // file without it, and the reverse, without a message). Without the cut: the path as before
  const plan::ValleyCut valley = plan::valley_cut();
  std::string valley_tag;
  if (valley.cut2 > 0 && !std::getenv("MQM_VALLEY_GRAM_ONLY"))
    valley_tag = "_v" + std::to_string(valley.cut2) + "-" + std::to_string(valley.q2) + "-" + std::to_string(valley.h2) + (valley.all_sides ? "a" : "");
  const std::string rpath = cache ? std::string(cache) + "/rows_" + hex_of(hash_of(bytes_of(k.payload))) + "_" +
                                        hex_of(hash_of(bytes_of(p.payload))) + "_" + model_key + valley_tag + ".bin"
                                  : "";
  // TEMP experiment (2026-10-08, keys from unit products): MQM_COORDS_FROM_KEYS=1 reads every sector through its keys'
  // members (coordinates built from the keys record below), no rows computed
  const bool coords_from_keys = std::getenv("MQM_COORDS_FROM_KEYS") != nullptr;
  if (coords_from_keys) {
  } else if (const char* load = std::getenv("MQM_LOAD_ROWS")) {
    std::ifstream in(load, std::ios::binary);
    const std::vector<char> bytes((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    rows_payload.resize(bytes.size());
    for (std::size_t i = 0; i < bytes.size(); ++i) rows_payload[i] = static_cast<std::byte>(bytes[i]);
  } else if (cache && read_file(rpath, rows_payload)) {
    std::fprintf(stderr, "stage cache: rows READ (%s): the rows stage was not run\n", rpath.c_str());
  } else {
    steps::rows::Input ri;
    ri.model_name = argv[1];
    ri.model_text = model_text(argv[1]);
    ri.settings = model::Settings::parse(argv[2]);
    ri.plan_payload = p.payload;
    ri.keys_payload = k.payload;
    ri.threads = threads;
    ri.cache_dir = bench_cache::item_cache_dir();
    rows_payload = steps::rows::run(ri).payload;
    // 2026-11-25: MQM_ROWS_FILL (rows_step.cpp) fills the item cache with this process's share of the
    // multiplier spaces and row jobs: no payload to keep
    if (std::getenv("MQM_ROWS_FILL")) {
      std::fprintf(stderr, "MQM_ROWS_FILL: fill pass done, stopping, %.1f s\n", since(t0));
      return 0;
    }
    if (cache) write_file(rpath, rows_payload);
    if (const char* save = std::getenv("MQM_SAVE_ROWS")) {
      std::ofstream o(save, std::ios::binary);
      o.write(reinterpret_cast<const char*>(rows_payload.data()), static_cast<std::streamsize>(rows_payload.size()));
    }
  }
  const double t_pipeline = since(t0);
  if (stop_after && std::string(stop_after) == "rows") {
    std::fprintf(stderr, "MQM_STOP_AFTER=rows: stopping after the rows stage, %.1f s\n", t_pipeline);
    return 0;
  }
  // MQM_GRAM_STEP=1: the Gram STEP (steps::gram::run: census, units, exact entries, its payload), timed as a stage
  if (std::getenv("MQM_GRAM_STEP")) {
    steps::gram::Input gi;
    gi.model_name = argv[1];
    gi.model_text = model_text(argv[1]);
    gi.settings = model::Settings::parse(argv[2]);
    gi.plan_payload = p.payload, gi.keys_payload = k.payload, gi.rows_payload = rows_payload;
    gi.threads = threads;
    gi.cache_dir = bench_cache::item_cache_dir();
    const auto ts = std::chrono::steady_clock::now();
    // TEMP (2026-11-23): MQM_GRAM_PROJECT=1: the elimination first (or MQM_LOAD_ELIM), its solved map handed
    // to the Gram step (entries projected onto the free keys, blocks in batches: MQM_GRAM_BATCH) and reused by the solve
    // below (MQM_ELIM_ORDER is not applied to it)
    std::optional<steps::elimination::Output> early_elim;
    if (std::getenv("MQM_GRAM_PROJECT") && !std::getenv("MQM_LOAD_GRAM")) {
      const auto te0 = std::chrono::steady_clock::now();
      steps::elimination::Output eo0;
      if (const char* le = std::getenv("MQM_LOAD_ELIM")) {
        if (!read_file(le, eo0.payload)) throw std::runtime_error("cannot read the elimination payload");
      } else {
        steps::elimination::Input ei0;
        ei0.rows_payload = rows_payload;
        ei0.threads = threads;
        eo0 = steps::elimination::run(ei0);
      }
      std::fprintf(stderr, "elimination before the Gram: %zu free keys, rank %lld, %.3f s\n", eo0.free_keys.size(),
                   static_cast<long long>(eo0.rank), since(te0));
      // TEMP (2026-11-24): the solved map saved for the runs of the single batches (MQM_LOAD_ELIM there);
      // MQM_ELIM_ONLY stops here
      if (const char* se = std::getenv("MQM_SAVE_ELIM"); se && !std::getenv("MQM_LOAD_ELIM")) write_file(se, eo0.payload);
      if (std::getenv("MQM_ELIM_ONLY")) return 0;
      gi.elimination_payload = eo0.payload;
      early_elim = std::move(eo0);
    }
    // MQM_LOAD_GRAM=PAYLOAD: the Gram payload saved by MQM_SAVE_GRAM instead of the step (later steps alone)
    steps::gram::Output g;
    if (const char* lg = std::getenv("MQM_LOAD_GRAM")) {
      if (!read_file(lg, g.payload)) throw std::runtime_error("cannot read the Gram payload");
    } else {
      g = steps::gram::run(gi);
    }
    // TEMP (2026-11-24): MQM_GRAM_PART / MQM_GRAM_LIST_BATCHES: this run wrote parts (or listed the
    // batches) and has no Gram payload; the run that assembles them goes on
    if (g.parts_only) {
      std::fprintf(stderr, "gram: parts only (MQM_GRAM_PART or MQM_GRAM_LIST_BATCHES): stopping after the Gram step, %.1f s\n", since(ts));
      return 0;
    }
    const double t_step = since(ts);
    std::printf("%s %s L%s: gram step %.3f s (%d threads): units %.3f s (%lld blocks, %lld units), exact entries %.3f s "
                "(%d primes; later primes' units %.3f s); %lld sectors (%lld real), %lld coefficients (%lld i times a "
                "rational), payload %.1f MB\n",
                argv[1], argv[2], argv[3], t_step, threads, g.seconds_units, static_cast<long long>(g.blocks),
                static_cast<long long>(g.units), g.seconds_gram, g.primes, g.seconds_more_units,
                static_cast<long long>(g.sectors), static_cast<long long>(g.real_sectors),
                static_cast<long long>(g.coefficients), static_cast<long long>(g.imaginary),
                static_cast<double>(g.payload.size()) / 1048576.0);
    if (g.batches > 1 || g.key_coefficients != g.coefficients || g.contents_dropped > 0)
      std::printf("  gram (TEMP su2): %lld batches, %lld key coefficients before the projection, %lld unit contents dropped by the valley cut\n",
                  static_cast<long long>(g.batches), static_cast<long long>(g.key_coefficients), static_cast<long long>(g.contents_dropped));
    if (const char* save = std::getenv("MQM_SAVE_GRAM")) write_file(save, g.payload);
    // 2026-12-01: MQM_STOP_AFTER=gram ends the run after the Gram step (and its MQM_SAVE_GRAM)
    if (stop_after && std::string(stop_after) == "gram") {
      std::fprintf(stderr, "MQM_STOP_AFTER=gram: stopping after the Gram step, %.1f s\n", t_step);
      std::fflush(stdout);
      return 0;
    }
    // MQM_PREPARE=OBSERVABLE:SENSE: the prepare step on that payload (the SDP in key coordinates), timed as a stage
    if (const char* prep = std::getenv("MQM_PREPARE")) {
      const std::string spec = prep;
      steps::prepare::Input pi;
      pi.model_name = gi.model_name, pi.model_text = gi.model_text, pi.settings = gi.settings;
      pi.plan_payload = gi.plan_payload, pi.keys_payload = gi.keys_payload, pi.rows_payload = gi.rows_payload;
      pi.gram_payload = g.payload;
      pi.objective = spec.substr(0, spec.find(':'));
      pi.sense = spec.find(':') == std::string::npos ? std::string("min") : spec.substr(spec.find(':') + 1);
      pi.threads = threads;
      const auto tp = std::chrono::steady_clock::now();
      const steps::prepare::Output po = steps::prepare::run(pi);
      std::printf("prepare %.3f s (observables %.3f s, %d primes): %lld variables (unit key %lld), %lld equalities, %lld "
                  "blocks (largest %lld, sum d^3 %.3g), %lld records, payload %.1f MB\n",
                  since(tp), po.seconds_observables, po.primes, static_cast<long long>(po.variables),
                  static_cast<long long>(po.unit_key), static_cast<long long>(po.equalities),
                  static_cast<long long>(po.blocks), static_cast<long long>(po.largest), po.sum_cubes,
                  static_cast<long long>(po.records), static_cast<double>(po.payload.size()) / 1048576.0);
      for (const auto& [name, vec] : po.observables) {
        std::string s;
        for (std::size_t q = 0; q < vec.size() && q < 4; ++q) s += ' ' + std::to_string(vec[q].first) + ':' + vec[q].second.str();
        std::printf("  observable %s: %zu keys%s%s\n", name.c_str(), vec.size(), s.c_str(), vec.size() > 4 ? " ..." : ".");
      }
      if (const char* save = std::getenv("MQM_SAVE_SDP")) write_file(save, po.payload);
      // MQM_SOLVE=1: the elimination (the solved map of the same rows), then the solve step (SDPA-DD, free form)
      if (std::getenv("MQM_SOLVE")) {
        steps::elimination::Input ei;
        ei.rows_payload = gi.rows_payload;
        ei.threads = threads;
        // MQM_ELIM_ORDER=usage (point keys last) or usage_any: the columns by how many SDP block entries use each key
        if (const char* eo_order = std::getenv("MQM_ELIM_ORDER")) {
          std::istringstream es(plan::get_section(po.payload, "entries", "bench"));
          std::string line;
          std::getline(es, line);
          while (std::getline(es, line)) {
            std::istringstream ls(line);
            std::string b0, r0, c0, key;
            if (!(ls >> b0 >> r0 >> c0 >> key)) continue;
            const std::size_t k = static_cast<std::size_t>(std::stoll(key));
            if (ei.usage.size() <= k) ei.usage.resize(k + 1, 0);
            ++ei.usage[k];
          }
          ei.usage.resize(static_cast<std::size_t>(po.variables), 0);
          ei.points_anywhere = std::string(eo_order) == "usage_any";
          ei.numerical_pivots = std::string(eo_order) == "numerical";
        }
        const auto te = std::chrono::steady_clock::now();
        // MQM_LOAD_ELIM=PAYLOAD: the elimination payload saved by MQM_SAVE_ELIM instead of the step
        steps::elimination::Output eo;
        if (early_elim) {
          eo = std::move(*early_elim);
        } else if (const char* le = std::getenv("MQM_LOAD_ELIM")) {
          if (!read_file(le, eo.payload)) throw std::runtime_error("cannot read the elimination payload");
        } else {
          eo = steps::elimination::run(ei);
        }
        if (const char* se = std::getenv("MQM_SAVE_ELIM")) write_file(se, eo.payload);  // the elimination payload (later steps alone)
        std::printf("elimination: %lld free keys, rank %lld, %d primes, %d bits, %.3f s\n", static_cast<long long>(eo.free_keys.size()), static_cast<long long>(eo.rank), eo.primes, eo.bits, since(te));
        if (std::getenv("MQM_ELIM_ONLY")) return 0;
        const double t_elim = since(te);
        steps::solve::Input si;
        si.prepare_payload = po.payload, si.elimination_payload = eo.payload, si.threads = threads;
        // TEMP (2026-11-24): the keys' weights for the graded probes (MQM_PROBE_GRADED): per sector of the
        // rows' coordinates (key order), the sum of its letters' weights
        try {
          const plan::Plan plw = plan::decode(p.payload);
          std::map<std::string, int> lw;
          for (const auto& L : plw.letters) lw[L.name] = static_cast<int>(fmpq_get_d(L.weight.get()) + 0.5);
          std::istringstream cs(plan::get_section(rows_payload, "coordinates", "bench"));
          std::string line;
          std::getline(cs, line);
          if (line.rfind("label\tkeys\t", 0) == 0) {
            std::vector<int> kw, kg;
            while (std::getline(cs, line)) {
              if (line.empty()) continue;
              const std::size_t t1 = line.find('\t'), t2 = line.find('\t', t1 + 1);
              const std::string label = line.substr(0, t1);
              const long cnt = std::stol(line.substr(t1 + 1, t2 - t1 - 1));
              int w = 0, g2 = 0;
              std::stringstream ls(label);
              for (std::string part; std::getline(ls, part, ',');) {
                const std::size_t c = part.find(':');
                if (c == std::string::npos) continue;
                const std::string name = part.substr(0, c);
                const int n = std::stoi(part.substr(c + 1));
                w += lw.at(name) * n;
                g2 += name == "X" ? 2 * n : name == "Pi" ? n : 0;  // the valley growth doubled (bfss letters)
              }
              kw.insert(kw.end(), static_cast<std::size_t>(cnt), w);
              kg.insert(kg.end(), static_cast<std::size_t>(cnt), g2);
            }
            si.key_weight = std::move(kw);
            si.key_growth2 = std::move(kg);
          }
        } catch (const std::exception& e) {
          std::fprintf(stderr, "key weights: not read (%s)\n", e.what());
          si.key_weight.clear();
        }
        if (const char* wd = std::getenv("MQM_SOLVE_DIR")) si.workdir = wd;
        // MQM_SOLVE_BINARY=PATH: another SDPA build (2026-10-09: SU(2) L14 x8 max stalled in SDPA-DD at a 1.4e-3 gap;
        // SDPA-QD, the old engine's OpenMP sdpa-qd-omp, converges)
        // the probes (recession / face detection) stay on SDPA-DD unless MQM_SOLVE_PROBE_BINARY says otherwise: the
        // reductions were validated with it (L14: a QD probe returned pdFEAS 3.4e-8 and missed the 2 recession variables
        // the DD probe found and the exact checks accepted)
        if (const char* sb = std::getenv("MQM_SOLVE_BINARY")) {
          si.binary = sb;
          si.probe_binary = std::getenv("MQM_SOLVE_PROBE_BINARY") ? std::string(std::getenv("MQM_SOLVE_PROBE_BINARY"))
                                                                  : std::string(std::getenv("HOME") ? std::getenv("HOME") : ".") + "/.local/bin/sdpa_dd";
        }
        si.kernels_only = std::getenv("MQM_SOLVE_KERNELS_ONLY") != nullptr;
        // MQM_SCAN=X,Y,ANGLES[,WORKERS]: a support scan of observables X and Y (max cos(t) X / sx + sin(t) Y / sy), the SDP
        // built once and each angle an SDPA run (steps::solve::Input::scan); MQM_SCAN_SCALES=sx,sy (default 1,1);
        // MQM_SCAN_CACHE=FILE: each angle's JSON line appended when solved, angles there not solved again
        if (const char* sc = std::getenv("MQM_SCAN")) {
          std::vector<std::string> parts;
          for (std::string s = sc; !s.empty();) {
            const std::size_t c = s.find(',');
            parts.push_back(s.substr(0, c));
            s = c == std::string::npos ? std::string() : s.substr(c + 1);
          }
          if (parts.size() < 3) throw std::runtime_error("MQM_SCAN=X,Y,ANGLES[,WORKERS]");
          const auto obs = [&](const std::string& name) {
            const auto it = po.observables.find(name);
            if (it == po.observables.end()) throw std::runtime_error("MQM_SCAN: no observable " + name);
            std::vector<std::pair<std::int64_t, std::string>> v;
            for (const auto& [key, q] : it->second) v.emplace_back(key, q.str());
            return v;
          };
          si.scan.x_name = parts[0], si.scan.y_name = parts[1];
          si.scan.x = obs(parts[0]), si.scan.y = obs(parts[1]);
          si.scan.angles = std::stoi(parts[2]);
          si.scan.workers = parts.size() > 3 ? std::stoi(parts[3]) : 1;
          if (const char* ss = std::getenv("MQM_SCAN_SCALES")) {
            const std::string s = ss;
            si.scan.sx = std::strtod(s.c_str(), nullptr);
            si.scan.sy = std::strtod(s.substr(s.find(',') + 1).c_str(), nullptr);
          }
          if (const char* cf = std::getenv("MQM_SCAN_CACHE")) si.scan.cache = cf;
          // MQM_SCAN_FALLBACK=PATH: an angle without a result after MQM_SCAN_DD_RUNGS (default 2) rungs goes to that build
          if (const char* fb = std::getenv("MQM_SCAN_FALLBACK")) si.scan.fallback_binary = fb;
          if (const char* dr = std::getenv("MQM_SCAN_DD_RUNGS")) si.scan.dd_rungs = std::atoi(dr);
          if (const char* fe = std::getenv("MQM_SCAN_FALLBACK_EPS")) si.scan.fallback_eps = std::strtod(fe, nullptr);
          // MQM_SCAN_REFINE=ROUNDS[,GAP,LEN[,DEPTH]]: adaptive refinement after the uniform angles (Scan::refine_*)
          if (const char* rf = std::getenv("MQM_SCAN_REFINE")) {
            std::vector<std::string> v;
            std::stringstream ss(rf);
            for (std::string t; std::getline(ss, t, ',');) v.push_back(t);
            si.scan.refine_rounds = std::stoi(v.at(0));
            if (v.size() > 2) si.scan.refine_gap = std::strtod(v[1].c_str(), nullptr), si.scan.refine_len = std::strtod(v[2].c_str(), nullptr);
            if (v.size() > 3) si.scan.refine_depth = std::stoi(v[3]);
          }
          // MQM_SCAN_KS=k1,k2,...: only these of the uniform angles (a test of a few directions)
          if (const char* ko = std::getenv("MQM_SCAN_KS")) {
            std::stringstream ss(ko);
            for (std::string t; std::getline(ss, t, ',');) si.scan.only.push_back(std::stol(t));
          }
          // MQM_SCAN_REFINE_BOX=x0,x1,y0,y1: refine only pieces meeting this window (the observables' units)
          if (const char* rb = std::getenv("MQM_SCAN_REFINE_BOX")) {
            std::stringstream ss(rb);
            int i = 0;
            for (std::string t; i < 4 && std::getline(ss, t, ','); ++i) si.scan.refine_box[i] = std::strtod(t.c_str(), nullptr);
          }
        }
        const auto t_solve0 = std::chrono::steady_clock::now();
        si.progress = [&](const std::string& s) { std::fprintf(stderr, "[%8.1f s] %s\n", since(t_solve0), s.c_str()); };
        const steps::solve::Output so = steps::solve::run(si);
        if (!so.scan.empty()) {  // a support scan: its angles by phase, the solve's own line has no meaning
          std::map<std::string, int> by;
          for (const auto& pt : so.scan) ++by[pt.phase];
          std::string tally;
          for (const auto& [ph, c] : by) tally += ' ' + ph + ' ' + std::to_string(c);
          std::printf("scan %s,%s: %zu angles (%s), form %.3f s, solves %.3f s wall; free variables %lld, blocks %lld\n", si.scan.x_name.c_str(),
                      si.scan.y_name.c_str(), so.scan.size(), tally.c_str(), so.seconds_form, so.seconds_solve, static_cast<long long>(so.variables),
                      static_cast<long long>(so.blocks));
          return 0;
        }
        std::string ladder;
        for (const auto& a : so.attempts) {
          char eb[32];
          std::snprintf(eb, sizeof eb, "%g", a.epsilon_star);
          ladder += ' ' + a.phase + '@' + eb;
        }
        std::fputs(so.probe_log.c_str(), stdout);
        std::printf("solve stages: read %.3f s, images %.3f s, reduce %.3f s (probes %.3f s), write %.3f s\n", so.seconds_read, so.seconds_images, so.seconds_reduce, so.seconds_probes, so.seconds_write);
        std::printf("solve: %s (%s), bound %.12g; primal %s dual %s; %lld free variables, %lld blocks, %lld triplets; form "
                    "%.3f s, sdpa_dd %.3f s (ladder:%s); elimination %.3f s; common kernels: %lld rows, %lld blocks dropped; recession: %lld variables, %lld rows; probes %lld (%lld directions); lineality %lld\n",
                    so.status.c_str(), so.phase.c_str(), so.bound, so.primal.c_str(), so.dual.c_str(),
                    static_cast<long long>(so.variables), static_cast<long long>(so.blocks),
                    static_cast<long long>(so.triplets), so.seconds_form, so.seconds_solve, ladder.c_str(), t_elim, static_cast<long long>(so.kernel_dropped), static_cast<long long>(so.blocks_dropped), static_cast<long long>(so.recession_variables), static_cast<long long>(so.recession_rows), static_cast<long long>(so.probes), static_cast<long long>(so.probe_directions), static_cast<long long>(so.lineality_variables));
      }
    }
    return 0;
  }
  const plan::Plan pl = plan::decode(p.payload);
  const plan::KeysRecord rec = plan::read_keys(k.payload, pl);
  std::string coords;
  if (coords_from_keys) {  // (TEMP, above) every sector read through its members, its reduced count as computed
    coords = "label\tkeys\tread\tprobes\tpoints\tseed\n";
    for (const auto& sk : rec.sectors)
      coords += sk.label + "\t-1\tmembers\t\t\t" + std::to_string(plan::sector_seed(rec.seed, sk.label)) + '\n';
  } else {
    coords = plan::get_section(rows_payload, "coordinates", "gram_bench");
  }
  const model::Model mdl = model::parse_model(model_text(argv[1]), std::string(argv[1]) + ".model", argv[1]);
  const model::ExpandedModel ex = model::expand(mdl, model::Settings::parse(argv[2]), 1);
  // Everything modulo one prime: the sectors read over it, the units selected over it (the same seeds, so the same members
  // at every prime) and the Gram entries. Built in place (units and blocks point into it), so held by pointer.
  struct Run {
    std::string key;
    std::unique_ptr<plan::BlockUnits> bu;
    plan::OpenContent R;
    group::Irrep lambda;
  };
  struct Job {
    std::size_t run = 0;
    std::vector<int> counts;
    plan::UnitBasis u;
    std::string error;
  };
  struct PrimeRun {
    modp::Fp f;
    std::unique_ptr<plan::SectorReading> S;
    std::unique_ptr<plan::UnitsContext> ctx;
    std::vector<Run> runs;
    std::vector<Job> jobs;
    std::vector<plan::GramBlock> blocks;
    std::vector<std::string> names;
    std::vector<plan::GramValues> G;
    plan::GramStats gs;
    std::int64_t units = 0;
    double t_read = 0, t_units = 0, t_gram = 0;
    std::string error;
    // from the third prime on: two earlier primes' runs (over different primes) whose selections are replayed
    const PrimeRun* replay_a = nullptr;
    const PrimeRun* replay_b = nullptr;
    std::int64_t replayed = 0, selected = 0;
  };
  plan::OpenContents open(pl);
  const plan::Casimirs cas(pl);
  const auto signs_of = [&](const std::vector<int>& counts) {
    std::string s;
    for (const auto& sym : pl.symmetries)
      if (sym.applied && sym.action == plan::SectorAction::scalar && sym.kind != model::Symmetry::Kind::antiunitary)
        s += sym.name + "=" + pl.scalar(sym, counts).str() + ",";
      else if (sym.applied && sym.action == plan::SectorAction::charge) {
        exact::Rational q(0);
        for (std::size_t l = 0; l < counts.size(); ++l) q += sym.charge[l] * exact::Rational(counts[l]);
        s += sym.name + "=" + q.str() + ",";
      }
    return s;
  };
  // the sectors read over the prime and its units (with `gram`, its entries too)
  const auto run_prime = [&](PrimeRun& P, bool gram = true) {
    const auto tr = std::chrono::steady_clock::now();
    P.S = std::make_unique<plan::SectorReading>(
        plan::read_sectors(P.f, pl, rec, coords, plan::nonscalar_actions(mdl, ex, pl), threads));
    P.t_read = since(tr);
    // units: every block (one per conjugate pair), contents in parallel (as units_bench)
    const auto tu = std::chrono::steady_clock::now();
    P.ctx = std::make_unique<plan::UnitsContext>(P.f, pl, cas, 0x756E697473ull);
    P.ctx->symmetries = plan::unit_symmetries(mdl, ex, pl);
    const double t_context = since(tu);
    for (const auto& [key, b] : units_test::census(pl)) {
      if (!P.ctx->representative(b.irrep)) continue;
      Run r;
      r.key = key;
      r.R = open.of(b.irrep);
      r.lambda = b.irrep;
      r.bu = std::make_unique<plan::BlockUnits>(*P.ctx, r.R, b.irrep);
      for (const auto& [counts, mult] : b.contents) P.jobs.push_back(Job{P.runs.size(), counts, {}, {}});
      P.runs.push_back(std::move(r));
    }
    const double t_blocks = since(tu);
    std::vector<char> replayed(P.jobs.size(), 0);
    exact::parallel_for(P.jobs.size(), threads, [&](std::size_t j) {
      try {
        // a later prime: the first two primes' selections replayed (plan::replay_units), else selected afresh
        if (P.replay_a && j < P.replay_a->jobs.size() && P.replay_a->jobs[j].counts == P.jobs[j].counts &&
            (!P.replay_b || (j < P.replay_b->jobs.size() && P.replay_b->jobs[j].counts == P.jobs[j].counts))) {
          std::optional<plan::UnitBasis> u =
              plan::replay_units(P.replay_a->jobs[j].u, P.replay_a->f, P.replay_b ? &P.replay_b->jobs[j].u : nullptr, P.replay_b ? &P.replay_b->f : nullptr, P.f);
          if (u) {
            P.jobs[j].u = std::move(*u), replayed[j] = 1;
            return;
          }
        }
        P.jobs[j].u = P.runs[P.jobs[j].run].bu->select(P.jobs[j].counts, 0x756E697473ull, 0);
      } catch (const std::exception& e) {
        P.jobs[j].error = e.what();
      }
    });
    for (const char r : replayed) ++(r ? P.replayed : P.selected);
    std::map<std::string, plan::GramBlock> keyed;  // block key -> block
    for (const Job& job : P.jobs) {
      if (!job.error.empty()) {
        P.error = job.error;
        return;
      }
      if (job.u.members.empty()) continue;
      const Run& r = P.runs[job.run];
      plan::GramBlock& g = keyed[r.key + "|" + signs_of(job.counts)];
      g.units = r.bu.get(), g.R = r.R, g.lambda = r.lambda;
      g.contents.push_back(&job.u);
      P.units += static_cast<std::int64_t>(job.u.members.size());
    }
    for (auto& [key, g] : keyed) P.blocks.push_back(g), P.names.push_back(key);
    // TEMP diagnosis (2026-10-09, Spin(8) model): MQM_PRINT_BLOCKS=1 lists each block's contents and unit counts
    if (std::getenv("MQM_PRINT_BLOCKS"))
      for (std::size_t q = 0; q < P.blocks.size(); ++q) {
        std::string line = "block " + P.names[q] + ":";
        for (const plan::UnitBasis* u : P.blocks[q].contents) {
          line += " [" + u->label + " x" + std::to_string(u->members.size());
          for (const auto& sc : u->sectors) line += " " + sc.label + ":" + std::to_string(sc.rows.size());
          line += "]";
        }
        std::fprintf(stderr, "%s\n", line.c_str());
      }
    // TEMP diagnosis (2026-10-08): MQM_GRAM_CHECK_BLOCK=TEXT keeps only the blocks whose name contains TEXT, so the Gram
    // values those alone (a check of one block reuses the cached keys and rows and computes seconds, not the whole Gram)
    if (const char* cb = std::getenv("MQM_GRAM_CHECK_BLOCK")) {
      std::vector<plan::GramBlock> kb;
      std::vector<std::string> kn;
      for (std::size_t q = 0; q < P.blocks.size(); ++q)
        if (P.names[q].find(cb) != std::string::npos) kb.push_back(P.blocks[q]), kn.push_back(P.names[q]);
      P.blocks.swap(kb), P.names.swap(kn);
    }
    // TEMP experiment (2026-10-08, keys from unit products): MQM_GRAM_ONLY_CONTENT=n1,n2,... keeps in every block only the
    // units of that letter content (so the Gram values those units' products alone), blocks without it dropped
    if (const char* oc = std::getenv("MQM_GRAM_ONLY_CONTENT")) {
      std::vector<int> want;
      for (const char* c = oc; *c;) {
        want.push_back(std::atoi(c));
        while (*c && *c != ',') ++c;
        if (*c == ',') ++c;
      }
      std::vector<plan::GramBlock> kb;
      std::vector<std::string> kn;
      for (std::size_t q = 0; q < P.blocks.size(); ++q) {
        plan::GramBlock g = P.blocks[q];
        g.contents.erase(std::remove_if(g.contents.begin(), g.contents.end(), [&](const plan::UnitBasis* u) {
          return !std::equal(want.begin(), want.end(), u->counts.begin(), u->counts.begin() + static_cast<std::ptrdiff_t>(std::min(want.size(), u->counts.size())));
        }), g.contents.end());
        if (!g.contents.empty()) kb.push_back(std::move(g)), kn.push_back(P.names[q]);
      }
      P.blocks.swap(kb), P.names.swap(kn);
      std::int64_t nu = 0;
      for (const auto& g : P.blocks)
        for (const auto* u : g.contents) nu += static_cast<std::int64_t>(u->members.size());
      std::fprintf(stderr, "only content %s: %zu blocks, %lld units\n", oc, P.blocks.size(), static_cast<long long>(nu));
    }
    P.t_units = since(tu);
    if (std::getenv("MQM_UNITS_TIMES"))  // diagnosis: a field's units -- context and blocks, then selections or replays
      std::fprintf(stderr, "units over p %llu: context %.4f s (functionals %.4f s), blocks %.4f s, contents %.4f s (%lld replayed)\n",
                   static_cast<unsigned long long>(P.f.p), t_context, P.ctx->functional_seconds, t_blocks - t_context, P.t_units - t_blocks,
                   static_cast<long long>(P.replayed));
    // MQM_UNIT_PROBES=LABEL|all (the unit-based keys, step 1): each sector's probes certified by the units' products
    // (plan::certify_probes_by_units) instead of family draws; prints the rank against the keys' count and the times
    if (const char* up = std::getenv("MQM_UNIT_PROBES")) {
      const auto tall = std::chrono::steady_clock::now();
      std::int64_t ok = 0, short_ = 0;
      for (const auto& sk : rec.sectors) {
        if (std::string(up) != "all" && sk.label != up) continue;
        if (sk.characters <= 0) continue;
        const plan::UnitProbes u = plan::certify_probes_by_units(P.f, mdl, ex, pl, cas, P.blocks, sk.counts, sk.label, sk.characters,
                                                                 plan::sector_seed(rec.seed ^ 0x756E6974ull, sk.label), threads);
        (u.rank == sk.characters ? ok : short_) += 1;
        std::printf("unit probes %s: rank %lld of %lld, %lld candidates, %lld products, %.2f s (gram %.2f s)\n", sk.label.c_str(),
                    static_cast<long long>(u.rank), static_cast<long long>(sk.characters), static_cast<long long>(u.candidates),
                    static_cast<long long>(u.products), u.seconds, u.gram_seconds);
      }
      std::printf("unit probes: %lld sectors certified, %lld short, %.1f s\n", static_cast<long long>(ok), static_cast<long long>(short_), since(tall));
      return;
    }
    if (!gram) return;
    const auto tg = std::chrono::steady_clock::now();
    P.G = plan::gram_entries(P.f, mdl, ex, pl, cas, *P.S, P.blocks, threads, &P.gs, bench_cache::item_cache_dir());
    P.t_gram = since(tg);
    // TEMP experiment (2026-10-08, keys from unit products): MQM_SPAN_SECTOR=LABEL: the rank of the entries' parts on that
    // sector's keys (do the units' products span its keys?), with the times
    if (const char* ss = std::getenv("MQM_SPAN_SECTOR")) {
      const auto it = P.S->index.find(ss);
      if (it == P.S->index.end()) {
        std::fprintf(stderr, "span: no sector %s\n", ss);
      } else {
        const std::size_t s = it->second;
        const std::int64_t k0 = P.S->offset[s], n = P.S->reduced[s];
        modp::Echelon ech{&P.f, static_cast<std::size_t>(n), {}, {}};
        std::int64_t seen = 0;
        std::vector<std::vector<std::uint64_t>> basis;
        std::vector<std::int64_t> piv;
        for (const auto& gv : P.G)
          for (const auto& sec : gv.sectors)
            for (const auto& pr : sec.pairs)
              for (const auto& e : pr.entries) {
                std::vector<std::uint64_t> v(static_cast<std::size_t>(n), 0);
                bool any = false;
                for (const auto& [k, x] : e)
                  if (k >= k0 && k < k0 + n) v[static_cast<std::size_t>(k - k0)] = x, any = any || x != 0;
                if (!any) continue;
                ++seen;
                if (static_cast<std::int64_t>(basis.size()) == n) continue;
                for (std::size_t b = 0; b < basis.size(); ++b) {
                  const std::uint64_t c = v[static_cast<std::size_t>(piv[b])];
                  if (c)
                    for (std::int64_t j = 0; j < n; ++j) v[static_cast<std::size_t>(j)] = P.f.sub(v[static_cast<std::size_t>(j)], P.f.mul(c, basis[b][static_cast<std::size_t>(j)]));
                }
                std::int64_t p = -1;
                for (std::int64_t j = 0; j < n && p < 0; ++j)
                  if (v[static_cast<std::size_t>(j)]) p = j;
                if (p < 0) continue;
                const std::uint64_t iv = P.f.inv(v[static_cast<std::size_t>(p)]);
                for (auto& x : v) x = P.f.mul(x, iv);
                basis.push_back(std::move(v)), piv.push_back(p);
              }
        std::printf("span %s: %lld keys; %lld entries touch it; rank %zu; units %.1f s, gram %.1f s\n", ss, static_cast<long long>(n),
                    static_cast<long long>(seen), basis.size(), P.t_units, P.t_gram);
      }
    }
  };
  // MQM_GRAM_EXACT=1: the EXACT entries (plan::gram_entries_exact: primes until every key coefficient is final, the probe
  // searches once); each later prime's sectors and units built when the driver asks (timed apart: units are a stage of
  // their own); prints the primes, the pairs valued per prime, the time per prime and a checksum of the exact values
  if (std::getenv("MQM_GRAM_EXACT")) {
    std::vector<std::unique_ptr<PrimeRun>> runs_exact;
    struct FieldStat {  // per field, kept when its run is released
      std::uint64_t p = 0;
      double t_read = 0, t_units = 0;
      std::int64_t replayed = 0, selected = 0;
    };
    std::vector<FieldStat> field_stats;
    const bool keep_first = std::getenv("MQM_GRAM_EXACT_TOP") != nullptr;  // its diagnosis reads the first prime's sectors after the run
    double t_more_units = 0;
    const auto inputs = [&](const modp::Fp& fk) -> plan::GramPrimeInputs {
      for (const auto& R : runs_exact)
        if (R->f.p == fk.p && R->f.i == fk.i) return {R->S.get(), R->blocks};
      runs_exact.push_back(std::make_unique<PrimeRun>());
      PrimeRun& R = *runs_exact.back();
      R.f = fk;
      // the first two primes select; later ones replay those selections (MQM_UNITS_REPLAY=0: select at every prime)
      const char* rp = std::getenv("MQM_UNITS_REPLAY");
      if ((!rp || std::string(rp) != "0") && runs_exact.size() > 1) {
        // the latest earlier field over a wide prime, this prime's other square root of -1 included: its selection alone
        // (plan::replay_units' margin; as steps/gram)
        for (std::size_t q = 0; q + 1 < runs_exact.size(); ++q)
          if (runs_exact[q]->f.wide()) R.replay_a = runs_exact[q].get();
        if (!R.replay_a) {  // else two selections over different primes
          R.replay_a = nullptr;
          for (std::size_t q = 1; q + 1 < runs_exact.size(); ++q)
            if (runs_exact[q]->f.p != runs_exact[0]->f.p && runs_exact[q]->f.p != fk.p) {
              R.replay_a = runs_exact[0].get(), R.replay_b = runs_exact[q].get();
              break;
            }
        }
      }
      run_prime(R, false);
      if (!R.error.empty()) throw std::runtime_error("units failed: " + R.error);
      if (runs_exact.size() > 1) t_more_units += R.t_read + R.t_units;
      field_stats.push_back({R.f.p, R.t_read, R.t_units, R.replayed, R.selected});
      // the driver reads a field during its own prime only: the fields of earlier primes are released once this one's units
      // are built (as steps/gram; the first kept when MQM_GRAM_EXACT_TOP reads its sectors after the run). Measured
      // 2026-10-08 SU(3) L11: every prime's sectors and units kept, ~1.8 GB each, past 10 GiB at the second prime.
      for (std::size_t q = runs_exact.size(); q-- > 0;)
        if (runs_exact[q]->f.p != fk.p && !(q == 0 && keep_first)) runs_exact.erase(runs_exact.begin() + static_cast<std::ptrdiff_t>(q));
      return {R.S.get(), R.blocks};
    };
    inputs(plan::gram_exact_field(0));  // the first prime's units (the exact driver's first field): timed as the units stage
    struct FirstRun {  // the first prime's figures, kept: its run is released at the second prime
      double t_read = 0, t_units = 0;
      std::size_t blocks = 0;
      std::int64_t units = 0;
    } R0{runs_exact[0]->t_read, runs_exact[0]->t_units, runs_exact[0]->blocks.size(), runs_exact[0]->units};
    const PrimeRun* first_run = runs_exact[0].get();  // valid after the run only with keep_first (MQM_GRAM_EXACT_TOP)
    const auto tx = std::chrono::steady_clock::now();
    plan::GramExactStats xst;
    const std::vector<plan::GramExact> X = plan::gram_entries_exact(mdl, ex, pl, cas, inputs, threads, &xst, bench_cache::item_cache_dir());
    const double t_exact = since(tx) - t_more_units;
    std::uint64_t xsum = 1469598103934665603ull;
    for (std::size_t b = 0; b < X.size(); ++b)
      for (std::size_t sc = 0; sc < X[b].sectors.size(); ++sc)
        for (const auto& pr : X[b].sectors[sc].pairs)
          for (std::size_t e = 0; e < pr.entries.size(); ++e)
            for (const auto& [kk, vv] : pr.entries[e]) {
              const std::string s = std::to_string(b) + ',' + std::to_string(sc) + ',' + std::to_string(pr.i) + ',' + std::to_string(pr.j) + ',' +
                                    std::to_string(e) + ',' + std::to_string(kk) + ':' + vv.re().str() + '+' + vv.im().str() + 'i';
              for (const char x : s) xsum = (xsum ^ static_cast<unsigned char>(x)) * 1099511628211ull;
            }
    std::string per;
    for (std::size_t k = 0; k < xst.seconds.size(); ++k)
      per += (k ? ", " : "") + std::to_string(xst.open_pairs[k]) + " pairs " + std::to_string(xst.seconds[k]).substr(0, 7) + " s" +
             (k < xst.seconds_settle.size() ? " (settle " + std::to_string(xst.seconds_settle[k]).substr(0, 5) + ")" : std::string());
    std::printf("%s %s L%s: pipeline %.3f s, read %.3f s, units %.3f s (%zu blocks, %lld units), gram exact %.3f s (%d threads; "
                "later primes' units %.3f s apart)\n",
                argv[1], argv[2], argv[3], t_pipeline, R0.t_read, R0.t_units, R0.blocks, static_cast<long long>(R0.units),
                t_exact, threads, t_more_units);
    std::printf("exact: %d primes (%s); %lld coefficients, %lld i times a rational; first prime: %lld probes, searches and "
                "probes %.3f s\n", xst.primes, per.c_str(), static_cast<long long>(xst.coefficients),
                static_cast<long long>(xst.imaginary), static_cast<long long>(xst.first.probes), xst.first.seconds_points);
    {
      std::int64_t rep = 0, sel = 0;
      for (std::size_t q = 1; q < field_stats.size(); ++q) rep += field_stats[q].replayed, sel += field_stats[q].selected;
      std::printf("units at later fields: %lld contents replayed, %lld selected\n", static_cast<long long>(rep), static_cast<long long>(sel));
      for (const FieldStat& fs2 : field_stats)
        std::printf("  field p %llu: read %.3f s, units %.3f s\n", static_cast<unsigned long long>(fs2.p), fs2.t_read, fs2.t_units);
    }
    std::printf("exact checksum %016llx\n", static_cast<unsigned long long>(xsum));
    if (const char* top = std::getenv("MQM_GRAM_EXACT_TOP")) {  // diagnosis: the n tallest coefficients (their heights' source)
      std::vector<std::tuple<long, std::string, std::string>> all;  // (bits, value, where)
      std::map<std::string, std::int64_t> dens;                     // every denominator's count
      const std::vector<std::int64_t>& off = first_run->S->offset;
      std::map<std::size_t, std::pair<long, std::int64_t>> by_landed;  // landed sector -> (max bits, coefficients)
      const auto landed_of = [&](std::int64_t key) {
        return static_cast<std::size_t>(std::upper_bound(off.begin(), off.end(), key) - off.begin() - 1);
      };
      for (std::size_t b = 0; b < X.size(); ++b)
        for (std::size_t sc = 0; sc < X[b].sectors.size(); ++sc)
          for (const auto& pr : X[b].sectors[sc].pairs)
            for (std::size_t e = 0; e < pr.entries.size(); ++e)
              for (const auto& [kk, vv] : pr.entries[e]) {
                const exact::Rational& q = vv.is_real() ? vv.re() : vv.im();
                const long bits = static_cast<long>(std::max(fmpz_bits(fmpq_numref(q.get())), fmpz_bits(fmpq_denref(q.get()))));
                char* ds = fmpz_get_str(nullptr, 10, fmpq_denref(q.get()));
                ++dens[ds];
                flint_free(ds);
                auto& bl = by_landed[landed_of(kk)];
                bl.first = std::max(bl.first, bits), ++bl.second;
                all.emplace_back(bits, q.str() + (vv.is_real() ? "" : " i"),
                                 first_run->names[b].substr(0, 40) + " sector " + X[b].sectors[sc].label + " (" + std::to_string(pr.i) + "," +
                                     std::to_string(pr.j) + ") entry " + std::to_string(e) + " key " + std::to_string(kk));
              }
      std::sort(all.begin(), all.end(), [](const auto& x, const auto& y) { return std::get<0>(x) > std::get<0>(y); });
      for (std::size_t i = 0; i < all.size() && i < static_cast<std::size_t>(std::atoi(top)); ++i)
        std::printf("  tall %ld bits: %s at %s\n", std::get<0>(all[i]), std::get<1>(all[i]).c_str(), std::get<2>(all[i]).c_str());
      std::vector<std::pair<std::int64_t, std::string>> dl;
      for (const auto& [d, n] : dens) dl.emplace_back(n, d);
      std::sort(dl.rbegin(), dl.rend());
      std::string ds;
      for (std::size_t i = 0; i < dl.size() && i < 25; ++i) ds += dl[i].second + ":" + std::to_string(dl[i].first) + " ";
      std::printf("  denominators (value:count, most common first; %zu distinct): %s\n", dl.size(), ds.c_str());
      for (const auto& [s, mb] : by_landed)
        std::printf("  landed sector %zu (%s keys, rank %d): max %ld bits over %lld coefficients\n", s,
                    first_run->S->dual[s] ? "dual" : "member", first_run->S->bases[s]->rank(), mb.first, static_cast<long long>(mb.second));
    }
    // MQM_GRAM_EXACT_CHECK=j: the stage valued afresh at the j-th prime (not one the driver used), against the exact
    // entries reduced modulo it, coefficient by coefficient
    if (const char* chk = std::getenv("MQM_GRAM_EXACT_CHECK")) {
      PrimeRun R;
      R.f = modp::make_field();
      for (int j = std::atoi(chk); j > 1; --j) R.f = modp::make_field(R.f.p);
      run_prime(R, true);
      std::int64_t compared = 0, differ = 0;
      for (std::size_t b = 0; b < X.size(); ++b)
        for (std::size_t sc = 0; sc < X[b].sectors.size(); ++sc)
          for (std::size_t pi = 0; pi < X[b].sectors[sc].pairs.size(); ++pi) {
            const auto& xp = X[b].sectors[sc].pairs[pi];
            const auto& gp = R.G[b].sectors[sc].pairs[pi];
            for (std::size_t e = 0; e < xp.entries.size(); ++e) {
              std::map<std::int64_t, std::uint64_t> want;
              for (const auto& [kk, vv] : xp.entries[e]) {
                const std::uint64_t v = R.f.from_qi(vv);
                if (v) want[kk] = v;
              }
              std::map<std::int64_t, std::uint64_t> got(gp.entries[e].begin(), gp.entries[e].end());
              ++compared;
              if (want != got) ++differ;
            }
          }
      std::printf("exact check at prime %s (p = %llu): %lld entries compared, %lld differ\n", chk,
                  static_cast<unsigned long long>(R.f.p), static_cast<long long>(compared), static_cast<long long>(differ));
      return differ ? 1 : 0;
    }
    return 0;
  }
  // MQM_GRAM_PRIME_INDEX=j: start at the j-th prime of make_field's sequence (a fresh process at a later prime, to check
  // that a second prime in one process reads nothing left over from the first)
  std::vector<std::unique_ptr<PrimeRun>> primes;
  primes.push_back(std::make_unique<PrimeRun>());
  primes[0]->f = modp::make_field();
  for (int j = std::getenv("MQM_GRAM_PRIME_INDEX") ? std::atoi(std::getenv("MQM_GRAM_PRIME_INDEX")) : 1; j > 1; --j)
    primes[0]->f = modp::make_field(primes[0]->f.p);
  run_prime(*primes[0]);
  if (!primes[0]->error.empty()) {
    std::printf("units FAILED: %s\n", primes[0]->error.c_str());
    return 1;
  }
  const PrimeRun& P0 = *primes[0];
  const modp::Fp& f = P0.f;
  const plan::SectorReading& S = *P0.S;
  const std::vector<plan::GramBlock>& blocks = P0.blocks;
  const std::vector<std::string>& names = P0.names;
  const std::vector<plan::GramValues>& G = P0.G;
  const plan::GramStats& gs = P0.gs;
  const double t_read = P0.t_read, t_units = P0.t_units, t_gram = P0.t_gram;
  const std::int64_t units = P0.units;
  std::int64_t entries = 0, nonzero = 0;
  std::uint64_t checksum = 1469598103934665603ull;  // FNV-1a over every entry (thread counts must not change it)
  std::int64_t sectors = 0, unsplit = 0;
  for (std::size_t b = 0; b < G.size(); ++b) {
    unsplit += G[b].split ? 0 : 1;
    for (std::size_t sc = 0; sc < G[b].sectors.size(); ++sc, ++sectors)
      for (const auto& pr : G[b].sectors[sc].pairs)
        for (std::size_t e = 0; e < pr.entries.size(); ++e) {
          ++entries;
          if (!pr.entries[e].empty()) ++nonzero;
          for (const auto& [kk, vv] : pr.entries[e])
            for (std::uint64_t w : {static_cast<std::uint64_t>(b), static_cast<std::uint64_t>(sc), static_cast<std::uint64_t>(pr.i), static_cast<std::uint64_t>(pr.j), static_cast<std::uint64_t>(e), static_cast<std::uint64_t>(kk), vv})
              checksum = (checksum ^ w) * 1099511628211ull;
        }
  }
  std::int64_t real_sectors = 0, rows_real = 0, rows_all = 0;
  for (const auto& gv : G)
    for (const auto& sec : gv.sectors) {
      std::int64_t n = 0;
      for (int r : sec.rows) n += r;
      rows_all += n;
      if (sec.real) ++real_sectors, rows_real += n;
    }
  std::printf("blocks: %lld sectors (%lld blocks unsplit); unit pairs valued %lld of %lld unsplit; real sectors %lld of %lld (rows %lld of %lld)\n",
              static_cast<long long>(sectors), static_cast<long long>(unsplit), static_cast<long long>(gs.pairs), static_cast<long long>(gs.pairs_unsplit),
              static_cast<long long>(real_sectors), static_cast<long long>(sectors), static_cast<long long>(rows_real), static_cast<long long>(rows_all));
  std::printf("%s %s L%s: pipeline %.3f s, read %.3f s, units %.3f s (%zu blocks, %lld units), gram %.3f s (%d threads)\n",
              argv[1], argv[2], argv[3], t_pipeline, t_read, t_units, blocks.size(), static_cast<long long>(units), t_gram,
              threads);
  std::printf("gram: %lld tasks, %lld probes, %lld half vectors, %lld factor values, %lld combines, %lld projectors (%lld columns); "
              "setup %.3f s, probes %.3f s (pivots %.3f, bras %.3f, kets %.3f), points %.3f s (%lld evaluations), coordinates %.3f s; %lld nonzero entries\n",
              static_cast<long long>(gs.tasks), static_cast<long long>(gs.probes), static_cast<long long>(gs.half_vectors),
              static_cast<long long>(gs.factor_values), static_cast<long long>(gs.combines), static_cast<long long>(gs.projectors),
              static_cast<long long>(gs.projector_columns), gs.seconds_setup, gs.seconds_probes, gs.seconds_pivots, gs.seconds_bras, gs.seconds_kets, gs.seconds_points, static_cast<long long>(gs.points), gs.seconds_coords,
              static_cast<long long>(nonzero));
  std::printf("landed sectors: %lld at the rows' probes, %lld weight-basis, %lld real-basis probes of their own (%lld from the item cache; %lld block pairs cached)\n",
              static_cast<long long>(gs.sectors_rows), static_cast<long long>(gs.sectors_weight), static_cast<long long>(gs.sectors_real),
              static_cast<long long>(gs.sectors_cached), static_cast<long long>(gs.pairs_cached));
  std::printf("checksum %016llx\n", static_cast<unsigned long long>(checksum));
  if (std::getenv("MQM_GRAM_PHASES"))
    std::printf("phases (summed over threads): half vectors %.3f s, transforms %.3f s, ket forms %.3f s, collection %.3f s, dots %.3f s, combine %.3f s\n",
                gs.seconds_half, gs.seconds_transform, gs.seconds_images, gs.seconds_collect, gs.seconds_dots, gs.seconds_combine);
  // MQM_GRAM_PRIMES=k: the stage again at k - 1 more primes (each from scratch: its own sectors, units, probes and
  // entries), then every key coefficient of every entry reconstructed from the first j primes (CRT, then rational
  // reconstruction) for j = 1..k: how many primes the exact entries need ("settled from j": every reconstruction from j
  // primes on equals the k-prime one, so j + 1 primes confirm it) and their heights. Real sectors only (a complex
  // sector's values need both embeddings of i).
  const int nprimes = std::getenv("MQM_GRAM_PRIMES") ? std::max(1, std::atoi(std::getenv("MQM_GRAM_PRIMES"))) : 1;
  const auto checksum_of = [](const std::vector<plan::GramValues>& V) {
    std::uint64_t h = 1469598103934665603ull;
    for (std::size_t b = 0; b < V.size(); ++b)
      for (std::size_t sc = 0; sc < V[b].sectors.size(); ++sc)
        for (const auto& pr : V[b].sectors[sc].pairs)
          for (std::size_t e = 0; e < pr.entries.size(); ++e)
            for (const auto& [kk, vv] : pr.entries[e])
              for (std::uint64_t w : {static_cast<std::uint64_t>(b), static_cast<std::uint64_t>(sc), static_cast<std::uint64_t>(pr.i),
                                      static_cast<std::uint64_t>(pr.j), static_cast<std::uint64_t>(e), static_cast<std::uint64_t>(kk), vv})
                h = (h ^ w) * 1099511628211ull;
    return h;
  };
  for (int j = 1; j < nprimes; ++j) {
    primes.push_back(std::make_unique<PrimeRun>());
    primes[static_cast<std::size_t>(j)]->f = modp::make_field(primes[static_cast<std::size_t>(j) - 1]->f.p);
    PrimeRun& Pj = *primes[static_cast<std::size_t>(j)];
    run_prime(Pj);
    if (!Pj.error.empty()) {
      std::printf("units FAILED at prime %d: %s\n", j + 1, Pj.error.c_str());
      return 1;
    }
    std::printf("prime %d (p = %llu): read %.3f s, units %.3f s, gram %.3f s, checksum %016llx\n", j + 1,
                static_cast<unsigned long long>(Pj.f.p), Pj.t_read, Pj.t_units, Pj.t_gram,
                static_cast<unsigned long long>(checksum_of(Pj.G)));
  }
  if (nprimes > 1) {
    const std::size_t k = static_cast<std::size_t>(nprimes);
    std::int64_t coefs = 0, failed = 0, imaginary = 0, complex_coefs = 0, mismatched = 0, max_bits = 0;
    std::vector<std::int64_t> settled(k + 1, 0);
    std::int64_t hist[8] = {0, 0, 0, 0, 0, 0, 0, 0};  // max(numerator, denominator) bits: 8, 16, 24, 32, 48, 64, 96, more
    std::vector<fmpq> rq(k + 1);
    for (fmpq& q : rq) fmpq_init(&q);
    std::vector<int> got(k + 1, 0);
    fmpz_t x, y, M;
    fmpz_init(x), fmpz_init(y), fmpz_init(M);
    for (std::size_t b = 0; b < G.size(); ++b) {
      bool same = true;  // the same blocks and units at every prime (the members are seeds)
      for (std::size_t j = 1; j < k && same; ++j) {
        const PrimeRun& Pj = *primes[j];
        same = Pj.names.size() == names.size() && Pj.names[b] == names[b] && Pj.G[b].sectors.size() == G[b].sectors.size() &&
               Pj.blocks[b].contents.size() == blocks[b].contents.size();
        for (std::size_t c = 0; same && c < blocks[b].contents.size(); ++c)
          same = Pj.blocks[b].contents[c]->members == blocks[b].contents[c]->members;
      }
      if (!same) {
        ++mismatched;
        continue;
      }
      for (std::size_t sc = 0; sc < G[b].sectors.size(); ++sc) {
        const auto& sec = G[b].sectors[sc];
        bool ok = true;
        for (std::size_t j = 1; j < k && ok; ++j) {
          const auto& sj = primes[j]->G[b].sectors[sc];
          ok = sj.label == sec.label && sj.rows == sec.rows && sj.real == sec.real && sj.pairs.size() == sec.pairs.size();
          for (std::size_t pi = 0; ok && pi < sec.pairs.size(); ++pi)
            ok = sj.pairs[pi].i == sec.pairs[pi].i && sj.pairs[pi].j == sec.pairs[pi].j &&
                 sj.pairs[pi].entries.size() == sec.pairs[pi].entries.size();
        }
        if (!ok) {
          ++mismatched;
          continue;
        }
        for (std::size_t pi = 0; pi < sec.pairs.size(); ++pi)
          for (std::size_t e = 0; e < sec.pairs[pi].entries.size(); ++e) {
            std::vector<std::size_t> at(k, 0);
            std::vector<std::uint64_t> r(k, 0);
            while (true) {  // the union of the primes' keys, ascending (a key absent at a prime is 0 there)
              std::int64_t key = INT64_MAX;
              for (std::size_t j = 0; j < k; ++j) {
                const auto& ent = primes[j]->G[b].sectors[sc].pairs[pi].entries[e];
                if (at[j] < ent.size()) key = std::min(key, ent[at[j]].first);
              }
              if (key == INT64_MAX) break;
              for (std::size_t j = 0; j < k; ++j) {
                const auto& ent = primes[j]->G[b].sectors[sc].pairs[pi].entries[e];
                r[j] = at[j] < ent.size() && ent[at[j]].first == key ? ent[at[j]++].second : 0;
              }
              if (!sec.real) {
                ++complex_coefs;
                continue;
              }
              ++coefs;
              // the first j from which every reconstruction equals the k-prime one (k: not confirmed), 0 when none
              const auto settle = [&](const std::vector<std::uint64_t>& res) -> std::size_t {
                fmpz_set_ui(x, res[0]);
                fmpz_set_ui(M, primes[0]->f.p);
                got[1] = fmpq_reconstruct_fmpz(&rq[1], x, M);
                for (std::size_t j = 1; j < k; ++j) {
                  fmpz_CRT_ui(y, x, M, res[j], primes[j]->f.p, 0);
                  fmpz_swap(x, y);
                  fmpz_mul_ui(M, M, primes[j]->f.p);
                  got[j + 1] = fmpq_reconstruct_fmpz(&rq[j + 1], x, M);
                }
                if (!got[k]) return 0;
                std::size_t from = k;
                while (from > 1 && got[from - 1] && fmpq_equal(&rq[from - 1], &rq[k])) --from;
                return from;
              };
              std::size_t from = settle(r);
              if (from == 0 || from == k) {  // not a rational: i times one? (the residue over each prime's sqrt(-1))
                std::vector<std::uint64_t> ri(k);
                for (std::size_t j = 0; j < k; ++j) ri[j] = primes[j]->f.mul(r[j], primes[j]->f.inv(primes[j]->f.i));
                const std::size_t fi = settle(ri);
                if (fi > 0 && fi < k) {
                  ++imaginary, from = fi;
                } else {
                  ++failed;
                  continue;
                }
              }
              ++settled[from];
              const std::int64_t bits = std::max<std::int64_t>(static_cast<std::int64_t>(fmpz_bits(fmpq_numref(&rq[k]))),
                                                              static_cast<std::int64_t>(fmpz_bits(fmpq_denref(&rq[k]))));
              max_bits = std::max(max_bits, bits);
              ++hist[bits <= 8 ? 0 : bits <= 16 ? 1 : bits <= 24 ? 2 : bits <= 32 ? 3 : bits <= 48 ? 4 : bits <= 64 ? 5 : bits <= 96 ? 6 : 7];
            }
          }
      }
    }
    fmpz_clear(x), fmpz_clear(y), fmpz_clear(M);
    for (fmpq& q : rq) fmpq_clear(&q);
    std::printf("exact entries (%zu primes): %lld real coefficients (%lld complex not reconstructed, %lld blocks/sectors "
                "differing between primes), %lld i times a rational, %lld neither within %zu primes; settled from j primes:",
                k, static_cast<long long>(coefs), static_cast<long long>(complex_coefs), static_cast<long long>(mismatched),
                static_cast<long long>(imaginary), static_cast<long long>(failed), k);
    for (std::size_t j = 1; j <= k; ++j) std::printf(" %zu:%lld", j, static_cast<long long>(settled[j]));
    std::printf("; max %lld bits; bits <=8 %lld, <=16 %lld, <=24 %lld, <=32 %lld, <=48 %lld, <=64 %lld, <=96 %lld, more %lld\n",
                static_cast<long long>(max_bits), static_cast<long long>(hist[0]), static_cast<long long>(hist[1]),
                static_cast<long long>(hist[2]), static_cast<long long>(hist[3]), static_cast<long long>(hist[4]),
                static_cast<long long>(hist[5]), static_cast<long long>(hist[6]), static_cast<long long>(hist[7]));
  }
  if (check > 0) {
    // A sector entry against the reference's unit entries: row (c, u, sector) = c P u with P = prod_J (1 + s J) / 2 the
    // sector's projections, and < (c_a P u_a)^dagger c_b P u_b > = conj(c_a) c_b sum_l (P)_{u_b l} < u_a^dagger u_l > (the
    // state is invariant: the bra's projection moves to the ket). conj of the small Gaussian integers c only.
    const auto conj_small = [&](std::uint64_t x) -> std::uint64_t {
      for (int a = -4; a <= 4; ++a)
        for (int b2 = -4; b2 <= 4; ++b2)
          if (f.add(f.from_int(a), f.mul(f.from_int(b2), f.i)) == x) return f.sub(f.from_int(a), f.mul(f.from_int(b2), f.i));
      throw std::logic_error("gram_bench: a row's scale is not a small Gaussian integer");
    };
    std::int64_t checked = 0, differ = 0, skipped = 0;
    for (std::size_t b = 0; b < blocks.size(); ++b) {
      int done = 0;
      // TEMP diagnosis (2026-10-08 SU(3) L10): MQM_GRAM_CHECK_BLOCK=TEXT checks only the blocks whose name contains TEXT
      if (const char* cb = std::getenv("MQM_GRAM_CHECK_BLOCK"))
        if (names[b].find(cb) == std::string::npos) continue;
      const plan::UnitsContext& ctx = blocks[b].units->context();
      for (const auto& gsec : G[b].sectors)
        for (const auto& pr : gsec.pairs) {
          const plan::UnitBasis& ui = *blocks[b].contents[static_cast<std::size_t>(pr.i)];
          const plan::UnitBasis& uj = *blocks[b].contents[static_cast<std::size_t>(pr.j)];
          const plan::UnitBasis::Sector* si = nullptr;
          const plan::UnitBasis::Sector* sj = nullptr;
          for (const auto& s2 : ui.sectors)
            if (s2.label == gsec.label) si = &s2;
          for (const auto& s2 : uj.sectors)
            if (s2.label == gsec.label) sj = &s2;
          const std::size_t ri = static_cast<std::size_t>(gsec.rows[static_cast<std::size_t>(pr.i)]);
          const std::size_t rj = static_cast<std::size_t>(gsec.rows[static_cast<std::size_t>(pr.j)]);
          for (std::size_t r = 0; r < ri && done < check; ++r)
            for (std::size_t s = (pr.i == pr.j ? r : 0); s < rj && done < check; ++s, ++done) {
              // the bra's unit and conj(c_a); the ket's projected row over the units, times c_b
              int ua = static_cast<int>(r);
              std::uint64_t scale = 1;
              std::vector<std::uint64_t> v(uj.members.size(), 0);
              if (G[b].split) {
                ua = si->unit[r];
                const int ub = sj->unit[s];
                scale = f.mul(conj_small(si->scale[r]), sj->scale[s]);
                v[static_cast<std::size_t>(ub)] = 1;
                for (const auto& [sym, sign] : sj->signs) {
                  const plan::UnitAction* A = nullptr;
                  for (const auto& a : uj.actions)
                    if (a.name == ctx.symmetries[static_cast<std::size_t>(sym)].name) A = &a;
                  std::vector<std::uint64_t> w(v.size(), 0);  // (v + sign v J) / 2
                  for (std::size_t k = 0; k < v.size(); ++k)
                    if (v[k])
                      for (std::size_t l = 0; l < v.size(); ++l) w[l] = f.add(w[l], f.mul(v[k], A->matrix[k][l]));
                  for (std::size_t l = 0; l < v.size(); ++l) v[l] = f.mul(f.inv(2), sign > 0 ? f.add(v[l], w[l]) : f.sub(v[l], w[l]));
                }
              } else {
                v[s] = 1;
              }
              std::map<std::int64_t, std::uint64_t> acc;
              bool skip = false;
              for (std::size_t l = 0; l < v.size() && !skip; ++l) {
                if (!v[l]) continue;
                try {
                  for (const auto& [kk, vv] : plan::gram_entry_reference(f, mdl, ex, pl, cas, S, blocks[b], pr.i, ua, pr.j, static_cast<int>(l)))
                    acc[kk] = f.add(acc[kk], f.mul(f.mul(scale, v[l]), vv));
                } catch (const std::invalid_argument&) {  // an open content too large for the reference's enumeration
                  skip = true;
                }
              }
              if (skip) {
                ++skipped;
                continue;
              }
              std::vector<std::pair<std::int64_t, std::uint64_t>> ref;
              for (const auto& [kk, vv] : acc)
                if (vv) ref.emplace_back(kk, vv);
              ++checked;
              const auto& got = pr.entries[r * rj + s];
              if (ref != got) {
                ++differ;
                if (differ <= 5) {
                  std::printf("  DIFFER %s sector '%s' (%d,%zu)x(%d,%zu): gram %zu keys, reference %zu keys\n", names[b].c_str(),
                              gsec.label.c_str(), pr.i, r, pr.j, s, got.size(), ref.size());
                  for (std::size_t q = 0; q < std::max(ref.size(), got.size()) && q < 6; ++q)
                    std::printf("    %s | %s\n", q < got.size() ? (std::to_string(got[q].first) + ":" + std::to_string(got[q].second)).c_str() : "-",
                                q < ref.size() ? (std::to_string(ref[q].first) + ":" + std::to_string(ref[q].second)).c_str() : "-");
                }
              }
            }
        }
    }
    std::printf("check: %lld entries against the reference, %lld differ (%lld skipped: open contents too large for the reference)\n",
                static_cast<long long>(checked), static_cast<long long>(differ), static_cast<long long>(skipped));
    return differ ? 1 : 0;
  }
  return 0;
}
