// units_bench MODEL SETTINGS LEVEL [THREADS [STATE]]: every block's units in every content (plan::BlockUnits), one
// block per conjugate pair,
// with every discrete symmetry of the model applied (plan::unit_symmetries): blocks keyed by the irrep and the scalar
// symmetries' signs; per block the symmetries fixing it, a linear involution's eigenspaces, an antilinear one's square
// (+1: a real form). Prints per-model totals, the sum of squared SDP block sizes after each reduction, and every block
// that fails (MQM_UNITS_ALL=1: every block; MQM_UNITS_PROFILE=1: every content over 50 ms; MQM_UNITS_SATURATION=k: k
// further products per content must not raise the rank; MQM_UNITS_ONLY=s: the blocks whose key contains s). Exits 1 when a trivial block's C-even count differs from the
// twisted characters.
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>

#include "census.h"
#include "exact/parallel.h"
#include "plan/casimirs.h"
#include "plan/open_content.h"
#include "plan/units.h"
#include "support.h"

using namespace mqm;
using namespace mqm::characters_step_test;

int main(int argc, char** argv) {
  if (argc < 4) {
    std::fprintf(stderr, "usage: units_bench MODEL SETTINGS LEVEL [THREADS [STATE]]\n");
    return 2;
  }
  const int threads = argc > 4 ? std::atoi(argv[4]) : 1;
  const int saturation = std::getenv("MQM_UNITS_SATURATION") ? std::atoi(std::getenv("MQM_UNITS_SATURATION")) : 0;
  const CheckFacts facts = check_facts(model_text(argv[1]), argv[1], argv[2]);  // the check step's, before the timer
  const model::Model mdl = model::parse_model(model_text(argv[1]), std::string(argv[1]) + ".model", argv[1]);
  const model::ExpandedModel ex = model::expand(mdl, model::Settings::parse(argv[2]), 1);
  const auto t0 = std::chrono::steady_clock::now();
  const steps::plan::Output p =
      plan_of(model_text(argv[1]), argv[1], argv[2], std::atoi(argv[3]), plan::SymmetryMode::all, 1,
              argc > 5 ? argv[5] : "", &facts);
  const plan::Plan pl = plan::decode(p.payload);
  const auto blocks = units_test::census(pl);
  plan::OpenContents open(pl);
  const plan::Casimirs cas(pl);
  const modp::Fp f = modp::make_field();
  plan::UnitsContext ctx(f, pl, cas, 0x756E697473ull);
  try {
    ctx.symmetries = plan::unit_symmetries(mdl, ex, pl);
  } catch (const std::exception& e) {
    std::printf("symmetries: %s\n", e.what());
  }
  std::string names;
  for (const auto& s : ctx.symmetries) names += " " + s.name + (s.antilinear ? "(antilinear)" : "(linear)");
  std::printf("symmetries on units:%s\n", names.empty() ? " none" : names.c_str());
  // the twisted C's signs per letter (the trivial blocks' check)
  std::vector<std::int64_t> twist_sign;
  if (ctx.twisted())
    for (const auto& q : ctx.twisted()->factor) twist_sign.push_back(q == exact::QI(-1) ? -1 : 1);
  // a content's scalar signs: every applied scalar linear symmetry's value (an antiunitary splits nothing) and charges
  const auto signs_of = [&](const std::vector<int>& counts) {
    std::string s;
    for (const auto& sym : pl.symmetries)
      if (sym.applied && sym.action == plan::SectorAction::scalar && sym.kind != model::Symmetry::Kind::antiunitary)
        s += sym.name + "=" + pl.scalar(sym, counts).str() + ",";
    return s;
  };
  struct Block {
    std::int64_t m = 0, plus = 0, minus = 0;
    bool complex = false, split = false, real = false;
    std::map<std::string, std::pair<std::int64_t, bool>> sectors;  // label -> (size, every content real)
  };
  std::map<std::string, Block> sdp;  // per (irrep, signs)
  std::map<std::string, std::int64_t> fixed_blocks;  // per symmetry: blocks it fixes
  std::int64_t done = 0, contents = 0, units = 0, real_size = 0, candidates = 0, parts = 0, reads = 0, failures = 0;
  std::int64_t checked = 0, wrong = 0;
  double selection = 0, t_filter = 0, t_eval = 0;
  // the blocks first, in order (their functionals fill the context's cache), then every (block, content) in parallel,
  // the largest contents first
  struct Run {
    std::string key;
    const units_test::IrrepCensus* census = nullptr;
    std::unique_ptr<plan::BlockUnits> bu;
    std::string info, error;
    bool complex = false, trivial = true;
  };
  struct Job {
    std::size_t run = 0;
    std::vector<int> counts;
    plan::UnitBasis u;
    std::string error;
  };
  std::vector<Run> runs;
  std::vector<Job> jobs;
  const auto tb = std::chrono::steady_clock::now();
  for (const auto& [key, b] : blocks) {
    if (!ctx.representative(b.irrep)) continue;  // its conjugate's block stands for it
    if (const char* only = std::getenv("MQM_UNITS_ONLY"); only && key.find(only) == std::string::npos) continue;
    Run r;
    r.key = key;
    r.census = &b;
    for (const auto& d : b.irrep.dynkin)
      for (int v : d) r.trivial = r.trivial && v == 0;
    try {
      const plan::OpenContent R = open.of(b.irrep);
      r.bu = std::make_unique<plan::BlockUnits>(ctx, R, b.irrep);
      const plan::BlockUnits& bu = *r.bu;
      r.complex = plan::real_type(cas.census(), b.irrep) == plan::RealType::complex && !bu.real_form();
      std::int64_t dim = 1;  // lambda's dimension over the census group
      for (std::size_t c = 0; c < cas.census().size(); ++c) dim *= group::irrep_dimension(cas.census()[c], b.irrep.dynkin[c]);
      r.info = "K " + std::to_string(R.commutant) + ", dim " + std::to_string(dim) + ", R " + std::to_string(bu.open_monomials()) + " monomials, weight space " + std::to_string(bu.weight_space()) + " (" + std::to_string(bu.weight_spaces_tried()) + " tried" + (bu.extremal() ? "" : ", NOT EXTREMAL") + ")" +
               ", support " + std::to_string(bu.support()) + ", " + std::to_string(bu.functionals()) + " functionals, " +
               std::to_string(bu.symmetries_fixing()) + " symmetries fix it" + (bu.real_form() ? ", real form" : r.complex ? ", complex" : "");
      for (const auto& [counts, mult] : b.contents) jobs.push_back(Job{runs.size(), counts, {}, {}});
    } catch (const std::exception& e) {
      r.error = e.what();
    }
    runs.push_back(std::move(r));
  }
  const double t_blocks = std::chrono::duration<double>(std::chrono::steady_clock::now() - tb).count();
  std::vector<std::size_t> order(jobs.size());
  for (std::size_t j = 0; j < jobs.size(); ++j) order[j] = j;
  const auto size_of = [&](std::size_t j) {
    int s = 0;
    for (int c : jobs[j].counts) s += c;
    return s;
  };
  std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return size_of(a) > size_of(b); });
  const auto tsel = std::chrono::steady_clock::now();
  exact::parallel_for(order.size(), threads, [&](std::size_t k) {
    Job& job = jobs[order[k]];
    try {
      job.u = runs[job.run].bu->select(job.counts, 0x756E697473ull, saturation);
    } catch (const std::exception& e) {
      job.error = e.what();
    }
  });
  const double t_select = std::chrono::duration<double>(std::chrono::steady_clock::now() - tsel).count();
  std::size_t next_job = 0;
  for (std::size_t ri = 0; ri < runs.size(); ++ri) {
    const Run& r = runs[ri];
    const std::string& key = r.key;
    ++done;
    std::int64_t n = 0, cand = 0;
    double ts = 0;
    bool ok = r.error.empty();
    if (!ok) {
      ++failures;
      std::printf("  FAILED %s: %s\n", key.c_str(), r.error.c_str());
    }
    for (; next_job < jobs.size() && jobs[next_job].run == ri; ++next_job) {
      const Job& job = jobs[next_job];
      const std::vector<int>& counts = job.counts;
      if (!job.error.empty()) {
        ok = false;
        ++failures;
        std::printf("  FAILED %s: %s\n", key.c_str(), job.error.c_str());
        continue;
      }
      const plan::UnitBasis& u = job.u;
      ++contents;
      const auto mm = static_cast<std::int64_t>(u.members.size());
      n += mm;
      real_size += mm * (r.complex ? 2 : 1);
      cand += u.candidates;
      parts += u.parts;
      reads += u.reads;
      selection += u.seconds;
      ts += u.seconds;
      t_filter += u.filter_seconds, t_eval += u.eval_seconds;
      Block& blk = sdp[key + "|" + signs_of(counts)];
      blk.m += mm;
      blk.complex = r.complex;
      for (const auto& sec : u.sectors) {
        auto& e = blk.sectors.try_emplace(sec.label, 0, true).first->second;
        e.first += static_cast<std::int64_t>(sec.rows.size());
        e.second = e.second && sec.real;
      }
      for (const auto& a : u.actions) {
        if (!a.antilinear && a.plus >= 0) blk.split = true, blk.plus += a.plus, blk.minus += a.minus;
        if (a.antilinear && a.square == 1) blk.real = true;
        if (r.trivial && ctx.twisted() && a.name == ctx.twisted()->name && a.plus >= 0) {  // (invariants + trace) / 2
          ++checked;
          const std::int64_t trace = ctx.spaces().twisted_invariants(counts, ctx.twisted()->twist, twist_sign);
          if (2 * a.plus != mm + trace) {
            ++wrong;
            std::printf("  C SPLIT WRONG %s: %lld even of %lld, characters %lld\n", u.label.c_str(),
                        static_cast<long long>(a.plus), static_cast<long long>(mm), static_cast<long long>((mm + trace) / 2));
          }
        }
      }
      if (std::getenv("MQM_UNITS_PROFILE") && u.seconds > 0.05)
        std::printf("    %s: %lld units, %lld products of %lld parts, %lld point values, %.3f s\n", u.label.c_str(),
                    static_cast<long long>(mm), static_cast<long long>(u.candidates), static_cast<long long>(u.parts),
                    static_cast<long long>(u.reads), u.seconds);
    }
    units += n, candidates += cand;
    if (std::getenv("MQM_UNITS_ALL"))
      std::printf("  %s: %zu contents, %lld units of %lld products, %.3f s; %s%s\n", key.c_str(), r.census->contents.size(),
                  static_cast<long long>(n), static_cast<long long>(cand), ts, r.info.c_str(), ok ? "" : " FAILED");
  }
  // SDP block sizes: (1) by irrep, complex ones realified; (2) by irrep and scalar signs; (3) the linear involutions'
  // eigenspaces; (4) an antilinear symmetry of square +1 makes a complex block real (m instead of 2m)
  std::map<std::string, std::int64_t> by_irrep;
  std::int64_t s1 = 0, s2 = 0, s3 = 0, s4 = 0, s5 = 0, nsplit = 0, nreal = 0;
  for (const auto& [k, blk] : sdp) by_irrep[k.substr(0, k.find('|'))] += blk.m * (blk.complex ? 2 : 1);
  for (const auto& [k, v] : by_irrep) s1 += v * v;
  for (const auto& [k, blk] : sdp) {
    const std::int64_t w = blk.complex ? 2 : 1;
    s2 += (w * blk.m) * (w * blk.m);
    const std::int64_t a = blk.split ? blk.plus : blk.m, c = blk.split ? blk.minus : 0;
    s3 += (w * a) * (w * a) + (w * c) * (w * c);
    const std::int64_t w4 = blk.complex && blk.real ? 1 : w;
    s4 += (w4 * a) * (w4 * a) + (w4 * c) * (w4 * c);
    nsplit += blk.split ? 1 : 0;
    nreal += blk.complex && blk.real ? 1 : 0;
    // from the units' adapted bases: each sector a block, realified unless real or of a real-type irrep
    if (blk.sectors.empty()) s5 += (w * blk.m) * (w * blk.m);
    for (const auto& [label, e] : blk.sectors) {
      const std::int64_t ws = blk.complex && !e.second ? 2 : 1;
      s5 += (ws * e.first) * (ws * e.first);
    }
  }
  // wall times only: the parts of the selection (summed over contents) are printed on one thread
  char split[160] = "";
  if (threads == 1) std::snprintf(split, sizeof split, " (part filter %.3f, values %.3f)", t_filter, t_eval);
  (void)selection;
  std::printf("%s %s L%s: %lld of %zu irreps (one per conjugate pair), %lld contents, %lld units (real size %lld), %lld "
              "products of %lld parts, %lld point values; %d threads: blocks %.3f s (functionals %.3f), selection %.3f s%s, "
              "total %.3f s (wall), %lld failed\n", argv[1], argv[2], argv[3], static_cast<long long>(done),
              blocks.size(), static_cast<long long>(contents), static_cast<long long>(units), static_cast<long long>(real_size),
              static_cast<long long>(candidates), static_cast<long long>(parts), static_cast<long long>(reads), threads,
              t_blocks, ctx.functional_seconds, t_select, split,
              std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(), static_cast<long long>(failures));
  std::printf("SDP blocks: %zu by (irrep, scalar signs); squared sizes: by irrep %lld, + scalar signs %lld, + linear "
              "splits %lld (%lld blocks), + real forms %lld (%lld complex blocks real); from the adapted bases %lld; trivial C-even "
              "checked %lld, wrong %lld\n",
              sdp.size(), static_cast<long long>(s1), static_cast<long long>(s2), static_cast<long long>(s3),
              static_cast<long long>(nsplit), static_cast<long long>(s4), static_cast<long long>(nreal), static_cast<long long>(s5),
              static_cast<long long>(checked), static_cast<long long>(wrong));
  return failures || wrong ? 1 : 0;
}
