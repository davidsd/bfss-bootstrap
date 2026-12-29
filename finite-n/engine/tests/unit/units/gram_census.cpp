// gram_census MODEL SETTINGS LEVEL [THREADS [STATE]]: the Gram stage's work COUNTED, no entry computed (HANDOVER §0
// steps 2-3 for the Gram: measure the problem on every model x level before designing). Pipeline: plan -> keys -> the
// rows' coordinates (MQM_LOAD_ROWS=PAYLOAD reads a rows payload saved by `MQM_SAVE_ROWS=PAYLOAD MQM_ROWS_ONLY=1
// rows_bench`; otherwise the rows run here) -> every block's units (one block per conjugate pair, every unit symmetry).
// Then per block key (irrep and the contents' scalar signs) and pair of its contents n <= n': every Moyal template class
// (the number of contracted pairs per bracketed pair of letters, bra letters daggered), the sector it lands in and that
// sector's probes (monomial pivots: arrangements, and the grid split's distinct a- and b-tuples; points).
// Work measures, per number k of contracted pairs (docs/GRAM.md §4):
//   pairs     unit pairs x position matchings (glued networks if every pair is glued separately)
//   walk      pairs x the probes' arrangements (every glued network summed over every arrangement)
//   grid_a/b  per factor split: part pairs x matchings x the probes' a-tuples (b-tuples): part networks valued per tuple
//   points    pairs x the probes' points (dense contractions)
// and the symmetry measures: unit pairs inside the adapted sectors (UnitBasis::sectors) against all unit pairs.
// MQM_CENSUS_TOP=n prints the n largest (block, contents, class) contributors to `walk` and to grid_a.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <tuple>

#include "census.h"
#include "exact/parallel.h"
#include "model/parse.h"
#include "plan/casimirs.h"
#include "plan/factored.h"
#include "plan/moments.h"
#include "plan/open_content.h"
#include "plan/payload.h"
#include "plan/symmetries.h"
#include "plan/units.h"
#include "steps/keys/keys_step.h"
#include "steps/rows/rows_step.h"
#include "support.h"

using namespace mqm;
using namespace mqm::characters_step_test;

namespace {

double seconds_since(std::chrono::steady_clock::time_point t) {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count();
}

double binomial(int n, int k) {
  if (k < 0 || k > n) return 0;
  double v = 1;
  for (int i = 1; i <= k; ++i) v = v * (n - k + i) / i;
  return v;
}

double factorial(int n) {
  double v = 1;
  for (int i = 2; i <= n; ++i) v *= i;
  return v;
}

// the distinct a-tuples and b-tuples of a monomial's arrangements for the split at factor a (plan::grid_tuples, apart)
std::pair<double, double> tuples(const plan::Plan& plan, int a, const plan::Monomial& q) {
  double ta = 1, tb = 1;
  for (std::size_t l = 0; l < q.comps.size(); ++l) {
    const std::vector<int>& comps = q.comps[l];
    if (comps.empty()) continue;
    const std::vector<int> dims = plan::letter_dims(plan, static_cast<int>(l));
    const auto& parts = plan.letters[l].rep.parts;
    std::map<int, int> am, bm;
    for (int c : comps) {
      int rest = c, ac = 0, bc = 0, ar = 1, br = 1;
      for (int k = static_cast<int>(dims.size()) - 1; k >= 0; --k) {
        const int v = rest % dims[static_cast<std::size_t>(k)];
        rest /= dims[static_cast<std::size_t>(k)];
        if (parts[static_cast<std::size_t>(k)].factor == a) ac += v * ar, ar *= dims[static_cast<std::size_t>(k)];
        else bc += v * br, br *= dims[static_cast<std::size_t>(k)];
      }
      ++am[ac], ++bm[bc];
    }
    const auto multinomial = [](const std::map<int, int>& mult) {
      double v = 1;
      int n = 0;
      for (const auto& [code, k] : mult)
        for (int i = 1; i <= k; ++i) v = v * (++n) / i;
      return v;
    };
    ta *= multinomial(am), tb *= multinomial(bm);
  }
  return {ta, tb};
}

struct Landed {  // a sector with keys, as the Gram reads it
  std::int64_t keys = 0;
  int a = -1;               // the grid split's factor on this sector
  double monomials = 0, arrangements = 0, max_arrangements = 0, ta = 0, tb = 0, points = 0;
  std::vector<plan::Monomial> probes;  // the monomial probes
};

// the sub-monomials of q with the given letter counts (per letter a sub-multiset of its components)
void sub_monomials(const plan::Monomial& q, const std::vector<int>& counts, std::vector<plan::Monomial>& out) {
  out.clear();
  plan::Monomial cur;
  cur.comps.resize(q.comps.size());
  std::function<void(std::size_t)> letter = [&](std::size_t l) {
    if (l == q.comps.size()) {
      out.push_back(cur);
      return;
    }
    // distinct components of letter l and their multiplicities
    std::vector<std::pair<int, int>> d;
    for (int c : q.comps[l])
      if (d.empty() || d.back().first != c) d.emplace_back(c, 1);
      else ++d.back().second;
    const int need = l < counts.size() ? counts[l] : 0;
    std::function<void(std::size_t, int)> pick = [&](std::size_t i, int left) {
      if (i == d.size()) {
        if (!left) letter(l + 1);
        return;
      }
      for (int t = 0; t <= d[i].second && t <= left; ++t) {
        for (int x = 0; x < t; ++x) cur.comps[l].push_back(d[i].first);
        pick(i + 1, left - t);
        cur.comps[l].resize(cur.comps[l].size() - static_cast<std::size_t>(t));
      }
    };
    pick(0, need);
  };
  letter(0);
}

struct Measure {
  double classes = 0, matchings = 0, pairs = 0, walk = 0, grid_a = 0, grid_b = 0, points = 0, probes = 0, pairs_k = 0, half_tables = 0, half_pairs = 0;
  double glued_a = 0, glued_b = 0, shared_a = 0, shared_b = 0, shared_glued_a = 0, shared_glued_b = 0, combine = 0;
  void add(const Measure& o) {
    glued_a += o.glued_a, glued_b += o.glued_b, shared_a += o.shared_a, shared_b += o.shared_b;
    shared_glued_a += o.shared_glued_a, shared_glued_b += o.shared_glued_b, combine += o.combine;
    pairs_k += o.pairs_k, half_tables += o.half_tables, half_pairs += o.half_pairs;
    classes += o.classes, matchings += o.matchings, pairs += o.pairs, walk += o.walk, grid_a += o.grid_a;
    grid_b += o.grid_b, points += o.points, probes += o.probes;
  }
};

}  // namespace

int main(int argc, char** argv) {
  std::setvbuf(stdout, nullptr, _IOLBF, 0);
  if (argc < 4) {
    std::fprintf(stderr, "usage: gram_census MODEL SETTINGS LEVEL [THREADS [STATE]]\n");
    return 2;
  }
  const int threads = argc > 4 ? std::atoi(argv[4]) : 1;
  const std::string state = argc > 5 ? argv[5] : "";
  const int top = std::getenv("MQM_CENSUS_TOP") ? std::atoi(std::getenv("MQM_CENSUS_TOP")) : 8;
  const CheckFacts facts = check_facts(model_text(argv[1]), argv[1], argv[2]);
  const auto t0 = std::chrono::steady_clock::now();
  const steps::plan::Output p =
      plan_of(model_text(argv[1]), argv[1], argv[2], std::atoi(argv[3]), plan::SymmetryMode::all, 1, state, &facts);
  const steps::characters::Output c = characters_of(p.payload);
  steps::keys::Input ki;
  ki.plan_payload = p.payload;
  ki.characters_payload = c.payload;
  ki.threads = threads;
  const steps::keys::Output k = steps::keys::run(ki);
  const double t_keys = seconds_since(t0);
  std::vector<std::byte> rows_payload;
  const auto tr = std::chrono::steady_clock::now();
  if (const char* load = std::getenv("MQM_LOAD_ROWS")) {
    std::ifstream in(load, std::ios::binary);
    const std::vector<char> bytes((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    if (bytes.empty()) {
      std::fprintf(stderr, "gram_census: no rows payload at %s\n", load);
      return 2;
    }
    rows_payload.resize(bytes.size());
    for (std::size_t i = 0; i < bytes.size(); ++i) rows_payload[i] = static_cast<std::byte>(bytes[i]);
  } else {
    steps::rows::Input ri;
    ri.model_name = argv[1];
    ri.model_text = model_text(argv[1]);
    ri.settings = model::Settings::parse(argv[2]);
    ri.plan_payload = p.payload;
    ri.keys_payload = k.payload;
    ri.threads = threads;
    rows_payload = steps::rows::run(ri).payload;
    if (const char* save = std::getenv("MQM_SAVE_ROWS")) {
      std::ofstream o(save, std::ios::binary);
      o.write(reinterpret_cast<const char*>(rows_payload.data()), static_cast<std::streamsize>(rows_payload.size()));
    }
  }
  const double t_rows = seconds_since(tr);
  const plan::Plan pl = plan::decode(p.payload);
  const plan::KeysRecord rec = plan::read_keys(k.payload, pl);
  const std::string coords = plan::get_section(rows_payload, "coordinates", "gram_census");
  const model::Model mdl = model::parse_model(model_text(argv[1]), std::string(argv[1]) + ".model", argv[1]);
  const model::ExpandedModel ex = model::expand(mdl, model::Settings::parse(argv[2]), 1);
  const modp::Fp f = modp::make_field();
  const auto ts = std::chrono::steady_clock::now();
  const plan::SectorReading S = plan::read_sectors(f, pl, rec, coords, plan::nonscalar_actions(mdl, ex, pl), threads);
  const double t_read = seconds_since(ts);

  // the units, as units_bench selects them (blocks serially, contents in parallel)
  const auto tu = std::chrono::steady_clock::now();
  const auto blocks = units_test::census(pl);
  plan::OpenContents open(pl);
  const plan::Casimirs cas(pl);
  plan::UnitsContext ctx(f, pl, cas, 0x756E697473ull);
  ctx.symmetries = plan::unit_symmetries(mdl, ex, pl);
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
  struct Run {
    std::string key;
    std::unique_ptr<plan::BlockUnits> bu;
    plan::OpenContent R;
    std::string error;
    std::map<int, double> plain, sym;  // per plan factor: R's dimension as plain open slots, and (anti)symmetrized
    std::vector<std::string> factor_irrep;  // per census factor: lambda's labels there (the blocks a factor's work serves)
    std::map<int, std::int64_t> Kf;         // per plan factor: dim End(R_f) = sum_sigma mult(sigma, R_f)^2
    std::map<int, std::string> group_key;   // per plan factor: its census factors' irreps and its open letters
  };
  struct Job {
    std::size_t run = 0;
    std::vector<int> counts;
    plan::UnitBasis u;
    std::string error;
  };
  std::vector<Run> runs;
  std::vector<Job> jobs;
  for (const auto& [key, b] : blocks) {
    if (!ctx.representative(b.irrep)) continue;
    Run r;
    r.key = key;
    try {
      r.R = open.of(b.irrep);
      r.bu = std::make_unique<plan::BlockUnits>(ctx, r.R, b.irrep);
      for (std::size_t l = 0; l < r.R.letters.size(); ++l) {
        const plan::OpenLetter& ol = r.R.letters[l];
        const int d = plan::letter_dims(r.bu->aug(), static_cast<int>(pl.letters.size() + l))[0];
        auto& pd = r.plain.try_emplace(ol.part.factor, 1.0).first->second;
        auto& sd = r.sym.try_emplace(ol.part.factor, 1.0).first->second;
        for (int k = 0; k < ol.count; ++k) pd *= d;
        sd *= ol.fermion ? binomial(d, ol.count) : binomial(d + ol.count - 1, ol.count);
      }
      for (std::size_t fc = 0; fc < b.irrep.dynkin.size(); ++fc) {
        std::string s;
        for (int v : b.irrep.dynkin[fc]) s += std::to_string(v) + ' ';
        if (fc < b.irrep.charge.size())
          for (const auto& q : b.irrep.charge[fc]) s += "q" + q.str();
        r.factor_irrep.push_back(s);
      }
      // per plan factor: K_f from the characters of R_f alone, and the key of the work this factor's parts could share
      // with every block of the same factor irrep and open letters
      {
        std::vector<group::LetterRep> reps;
        for (const auto& l : r.bu->aug().letters) reps.push_back(l.rep);
        group::SectorSpaces sp(r.bu->aug().factors, reps, r.bu->aug().restrictions);
        for (std::size_t fi = 0; fi < pl.factors.size(); ++fi) {
          std::vector<int> counts(r.bu->aug().letters.size(), 0);
          std::string key = std::to_string(fi) + ":";
          for (std::size_t l = 0; l < r.R.letters.size(); ++l)
            if (r.R.letters[l].part.factor == static_cast<int>(fi)) {
              counts[pl.letters.size() + l] = r.R.letters[l].count;
              key += std::to_string(static_cast<int>(r.R.letters[l].part.kind)) + "x" + std::to_string(r.R.letters[l].count) +
                     (r.R.letters[l].fermion ? "f" : "b") + r.R.letters[l].part.charge.str() + ",";
            }
          std::int64_t K = 0;
          for (const auto& [irrep, mult] : sp.decompose(counts)) K += mult * mult;
          r.Kf[static_cast<int>(fi)] = K;
          for (std::size_t c = 0; c < r.factor_irrep.size(); ++c)
            if (cas.parent(c) == static_cast<int>(fi)) key += "|" + r.factor_irrep[c];
          r.group_key[static_cast<int>(fi)] = key;
        }
      }
      for (const auto& [counts, mult] : b.contents) jobs.push_back(Job{runs.size(), counts, {}, {}});
    } catch (const std::exception& e) {
      r.error = e.what();
    }
    runs.push_back(std::move(r));
  }
  exact::parallel_for(jobs.size(), threads, [&](std::size_t j) {
    try {
      jobs[j].u = runs[jobs[j].run].bu->select(jobs[j].counts, 0x756E697473ull, 0);
    } catch (const std::exception& e) {
      jobs[j].error = e.what();
    }
  });
  const double t_units = seconds_since(tu);

  // letters: the dagger's image and the bracketed pairs (bra letter, ket letter)
  const std::size_t NL = pl.letters.size();
  std::vector<int> dagger(NL);
  for (std::size_t l = 0; l < NL; ++l) dagger[l] = pl.letters[l].conjugate >= 0 ? pl.letters[l].conjugate : static_cast<int>(l);
  std::vector<std::pair<int, int>> brackets;  // (bra letter, ket letter)
  for (std::size_t a = 0; a < NL; ++a)
    for (std::size_t b = 0; b < NL; ++b)
      for (const model::Bracket& br : mdl.brackets)
        if ((br.a == pl.letters[a].name && br.b == pl.letters[b].name) || (br.b == pl.letters[a].name && br.a == pl.letters[b].name)) {
          brackets.emplace_back(static_cast<int>(a), static_cast<int>(b));
          break;
        }

  // the landed sectors, read once
  std::map<std::vector<int>, Landed> landed;
  const auto land = [&](const std::vector<int>& counts) -> const Landed* {
    auto it = landed.find(counts);
    if (it != landed.end()) return it->second.keys ? &it->second : nullptr;
    Landed L;
    const auto si = S.index.find(plan::sector_label(pl, counts));
    if (si != S.index.end()) {
      const std::size_t s = si->second;
      L.keys = S.reduced[s];
      const plan::SectorLayout lay = plan::sector_layout(pl, counts);
      L.a = plan::grid_factor(pl, lay);
      for (const plan::Monomial& q : S.pivots[s]->pivots()) {
        const double arr = plan::arrangements(q);
        L.probes.push_back(q);
        L.monomials += 1, L.arrangements += arr, L.max_arrangements = std::max(L.max_arrangements, arr);
        if (L.a >= 0) {
          const auto [ta, tb] = tuples(pl, L.a, q);
          L.ta += ta, L.tb += tb;
        } else {
          L.ta += arr;
        }
      }
      L.points = static_cast<double>(S.pivots[s]->point_indices().size());
    }
    return landed.emplace(counts, L).first->second.keys ? &landed[counts] : nullptr;
  };

  // per block key: its contents' unit bases
  struct ContentUnits {
    const plan::UnitBasis* u = nullptr;
    std::vector<int> counts;               // the plan's letters only
    std::vector<int> fs;                   // the augmented plan's factors with slots (the members' seed order)
    std::map<int, std::int64_t> parts;     // per factor: distinct parts
    std::map<int, std::int64_t> rest;      // per factor a: distinct tuples of the other factors' parts
    std::int64_t m = 0;
    const Run* run = nullptr;
  };
  std::map<std::string, std::vector<ContentUnits>> keyed;
  std::int64_t failures = 0, units = 0;
  double sector_pairs = 0, all_pairs = 0, complex_blocks = 0, real_sectors = 0;
  for (const Job& job : jobs) {
    const Run& r = runs[job.run];
    if (!r.error.empty() || !job.error.empty()) {
      ++failures;
      std::printf("  FAILED %s: %s\n", r.key.c_str(), (r.error.empty() ? job.error : r.error).c_str());
      continue;
    }
    if (job.u.members.empty()) continue;
    ContentUnits cu;
    cu.u = &job.u;
    cu.run = &r;
    cu.counts = job.counts;
    cu.m = static_cast<std::int64_t>(job.u.members.size());
    const plan::SectorLayout lay = plan::sector_layout(r.bu->aug(), job.u.counts);
    for (std::size_t fi = 0; fi < r.bu->aug().factors.size(); ++fi)
      if (!lay.slots[fi].empty()) cu.fs.push_back(static_cast<int>(fi));
    for (std::size_t kf = 0; kf < cu.fs.size(); ++kf) {
      std::set<std::uint64_t> seen;
      std::set<std::vector<std::uint64_t>> others;
      for (const auto& seeds : job.u.members) {
        seen.insert(seeds[kf]);
        std::vector<std::uint64_t> o;
        for (std::size_t j = 0; j < seeds.size(); ++j)
          if (j != kf) o.push_back(seeds[j]);
        others.insert(o);
      }
      cu.parts[cu.fs[kf]] = static_cast<std::int64_t>(seen.size());
      cu.rest[cu.fs[kf]] = static_cast<std::int64_t>(others.size());
    }
    units += cu.m;
    keyed[r.key + "|" + signs_of(job.counts)].push_back(cu);
  }
  // the symmetry measure: unit pairs (lower triangle) inside the adapted sectors against all, per block key; and how each
  // unit symmetry acts on the units: per action, units mapped to a multiple of themselves (diagonal row), to a multiple of
  // one other unit (monomial row), or to a combination of several (general row)
  std::map<std::string, std::array<std::int64_t, 3>> rows_by_action;
  for (const auto& [key, cus] : keyed) {
    std::int64_t m = 0;
    std::map<std::string, std::int64_t> sec;
    for (const ContentUnits& cu : cus) {
      for (const auto& a : cu.u->actions) {
        auto& tally = rows_by_action[a.name + (a.antilinear ? " (antilinear)" : " (linear)")];
        for (std::size_t i = 0; i < a.matrix.size(); ++i) {
          int nz = 0;
          bool diag = true;
          for (std::size_t j = 0; j < a.matrix[i].size(); ++j)
            if (a.matrix[i][j]) ++nz, diag = diag && i == j;
          ++tally[nz <= 1 && diag ? 0 : nz <= 1 ? 1 : 2];
        }
      }
      m += cu.m;
      for (const auto& s : cu.u->sectors) {
        sec[s.label] += static_cast<std::int64_t>(s.rows.size());
        if (s.real) ++real_sectors;
      }
    }
    all_pairs += 0.5 * static_cast<double>(m) * static_cast<double>(m + 1);
    for (const auto& [label, n] : sec) sector_pairs += 0.5 * static_cast<double>(n) * static_cast<double>(n + 1);
  }

  // the templates of every content pair
  std::map<int, Measure> by_k;
  struct Top {
    double walk = 0, grid = 0;
    std::string what;
  };
  std::vector<Top> tops;
  std::set<std::string> shared_seen;  // the factor-work keys counted once
  struct BlockWork {
    double walk = 0, half = 0, grid = 0, units = 0;
    const Run* run = nullptr;
  };
  std::map<std::string, BlockWork> block_work;  // per block key
  for (const auto& [key, cus] : keyed) {
    for (std::size_t i = 0; i < cus.size(); ++i)
      for (std::size_t j = i; j < cus.size(); ++j) {
        const ContentUnits& A = cus[i];  // bra (daggered)
        const ContentUnits& B = cus[j];  // ket
        std::vector<int> bra(NL, 0);
        for (std::size_t l = 0; l < NL; ++l) bra[static_cast<std::size_t>(dagger[l])] += A.counts[l];
        const double unit_pairs = i == j ? 0.5 * static_cast<double>(A.m) * static_cast<double>(A.m + 1)
                                         : static_cast<double>(A.m) * static_cast<double>(B.m);
        // every class: k[b] contracted pairs of bracket b, bra letters and ket letters within their counts
        std::vector<int> kk(brackets.size(), 0);
        std::vector<int> used_bra(NL, 0), used_ket(NL, 0);
        std::function<void(std::size_t)> walk_classes = [&](std::size_t b) {
          if (b == brackets.size()) {
            std::vector<int> counts(NL, 0);
            int kt = 0;
            double matchings = 1;
            for (std::size_t l = 0; l < NL; ++l) {
              counts[l] = bra[l] - used_bra[l] + B.counts[l] - used_ket[l];
              // positions chosen: which bra (ket) positions of letter l are contracted, then grouped per bracket
              matchings *= binomial(bra[l], used_bra[l]) * factorial(used_bra[l]);
              matchings *= binomial(B.counts[l], used_ket[l]) * factorial(used_ket[l]);
            }
            for (std::size_t x = 0; x < brackets.size(); ++x) {
              kt += kk[x];
              matchings /= factorial(kk[x]);  // the chosen positions of one bracket pair matched in k! ways, counted twice
            }
            const Landed* L = land(counts);
            if (!L) return;
            Measure M;
            M.classes = 1;
            M.matchings = matchings;
            M.pairs = unit_pairs * matchings;
            M.pairs_k = M.pairs * static_cast<double>(A.run->R.commutant);
            M.walk = M.pairs * L->arrangements;
            M.points = M.pairs * L->points;
            M.probes = L->monomials + L->points;
            if (L->a >= 0) {
              const auto pa = A.parts.count(L->a) ? A.parts.at(L->a) : 1, pb = B.parts.count(L->a) ? B.parts.at(L->a) : 1;
              const auto ra = A.rest.count(L->a) ? A.rest.at(L->a) : A.m, rb = B.rest.count(L->a) ? B.rest.at(L->a) : B.m;
              M.grid_a = matchings * static_cast<double>(pa * pb) * L->ta;
              M.grid_b = matchings * static_cast<double>(ra * rb) * L->tb;
              // the projector terms per side (K of factor a; the product of the others'), the factor work shared by the
              // blocks of one factor irrep and open letters (one key per side, contents and class), the combine
              const double Ka = static_cast<double>(A.run->Kf.count(L->a) ? A.run->Kf.at(L->a) : 1);
              double Kb = 1;
              std::string key_a = A.run->group_key.count(L->a) ? A.run->group_key.at(L->a) : "", key_b;
              for (const auto& [fi, K] : A.run->Kf)
                if (fi != L->a) Kb *= static_cast<double>(K), key_b += A.run->group_key.at(fi) + "/";
              std::string cls;
              for (int x : kk) cls += std::to_string(x) + ',';
              for (std::size_t l = 0; l < NL; ++l) cls += ' ' + std::to_string(A.counts[l]) + ':' + std::to_string(B.counts[l]);
              M.glued_a = matchings * static_cast<double>(pa * pb) * Ka;
              M.glued_b = matchings * static_cast<double>(ra * rb) * Kb;
              if (shared_seen.insert("a" + key_a + cls).second)
                M.shared_a = M.grid_a, M.shared_glued_a = M.glued_a;
              if (shared_seen.insert("b" + key_b + cls).second)
                M.shared_b = M.grid_b, M.shared_glued_b = M.glued_b;
              M.combine = unit_pairs * matchings * std::min(L->ta, L->tb);
            } else {
              M.grid_a = M.walk;
            }
            if (kt == 0) {  // the plain product: per-unit tables at the sub-monomials, pair dots per split
              std::set<plan::Monomial> q1s, q2s;
              std::vector<plan::Monomial> subs;
              for (const plan::Monomial& q : L->probes) {
                sub_monomials(q, bra, subs);
                M.half_pairs += unit_pairs * static_cast<double>(subs.size());
                for (const plan::Monomial& q1 : subs) {
                  plan::Monomial q2 = q;
                  for (std::size_t l = 0; l < NL; ++l) {
                    std::vector<int> rest;
                    std::multiset<int> take(q1.comps[l].begin(), q1.comps[l].end());
                    for (int c : q.comps[l]) {
                      auto it = take.find(c);
                      if (it != take.end()) take.erase(it);
                      else rest.push_back(c);
                    }
                    q2.comps[l] = rest;
                  }
                  q1s.insert(q1), q2s.insert(q2);
                }
              }
              for (const auto& x : q1s) M.half_tables += static_cast<double>(A.m) * plan::arrangements(x);
              for (const auto& x : q2s) M.half_tables += static_cast<double>(B.m) * plan::arrangements(x);
            }
            by_k[kt].add(M);
            {
              BlockWork& bw = block_work[key];
              bw.walk += M.walk, bw.half += M.half_tables + M.half_pairs, bw.grid += M.grid_a + M.grid_b, bw.run = A.run;
            }
            char buf[512];
            std::string ca, cb, cl;
            for (std::size_t l = 0; l < NL; ++l) {
              ca += std::to_string(A.counts[l]) + (l + 1 < NL ? "," : "");
              cb += std::to_string(B.counts[l]) + (l + 1 < NL ? "," : "");
              cl += std::to_string(counts[l]) + (l + 1 < NL ? "," : "");
            }
            std::snprintf(buf, sizeof buf, "%s (%s)x(%s) k=%d -> (%s) keys %lld: m %lld x %lld, matchings %.0f, probes %.0f mono %.0f pts, arr %.3g (max %.3g), ta %.3g tb %.3g",
                          key.c_str(), ca.c_str(), cb.c_str(), kt, cl.c_str(), static_cast<long long>(L->keys),
                          static_cast<long long>(A.m), static_cast<long long>(B.m), matchings, L->monomials, L->points,
                          L->arrangements, L->max_arrangements, L->ta, L->tb);
            tops.push_back(Top{M.walk, M.grid_a + M.grid_b, buf});
            return;
          }
          const auto [x, y] = brackets[b];
          for (int n = 0;; ++n) {
            if (used_bra[static_cast<std::size_t>(x)] + n > bra[static_cast<std::size_t>(x)] ||
                used_ket[static_cast<std::size_t>(y)] + n > B.counts[static_cast<std::size_t>(y)])
              break;
            kk[b] = n;
            used_bra[static_cast<std::size_t>(x)] += n, used_ket[static_cast<std::size_t>(y)] += n;
            walk_classes(b + 1);
            used_bra[static_cast<std::size_t>(x)] -= n, used_ket[static_cast<std::size_t>(y)] -= n;
          }
          kk[b] = 0;
        };
        walk_classes(0);
      }
  }

  std::printf("%s %s L%s: keys %.3f s, rows %.3f s%s, read %.3f s, units %.3f s (%d threads); %zu block keys, %lld units, %lld failed\n",
              argv[1], argv[2], argv[3], t_keys, t_rows, std::getenv("MQM_LOAD_ROWS") ? " (loaded)" : "", t_read, t_units,
              threads, keyed.size(), static_cast<long long>(units), static_cast<long long>(failures));
  std::printf("symmetry: unit pairs %.0f, inside adapted sectors %.0f (%.2fx fewer), real sectors %.0f\n", all_pairs,
              sector_pairs, sector_pairs > 0 ? all_pairs / sector_pairs : 0.0, real_sectors);
  for (const auto& [name, t] : rows_by_action)
    std::printf("symmetry action %s on units: diagonal rows %lld, monomial rows %lld, general rows %lld\n", name.c_str(),
                static_cast<long long>(t[0]), static_cast<long long>(t[1]), static_cast<long long>(t[2]));
  double ls = 0, lk = 0, lm = 0, la = 0, lmax = 0, lp = 0;
  for (const auto& [counts, L] : landed)
    if (L.keys) ls += 1, lk += static_cast<double>(L.keys), lm += L.monomials, la += L.arrangements, lmax = std::max(lmax, L.max_arrangements), lp += L.points;
  std::printf("landed sectors with keys %.0f: keys %.0f, monomial probes %.0f (arrangements %.4g, max %.4g), point probes %.0f\n",
              ls, lk, lm, la, lmax, lp);
  // the projector's size per block (K = dim End_G(R); R per plan factor, plain and (anti)symmetrized) and how many blocks
  // share each census factor's irrep (the blocks one factor's work could serve)
  {
    std::vector<double> Ks;
    std::map<int, std::vector<double>> plains, syms;
    std::vector<std::map<std::string, int>> per_factor;
    for (const Run& r : runs) {
      if (!r.error.empty()) continue;
      Ks.push_back(static_cast<double>(r.R.commutant));
      for (const auto& [fi, d] : r.plain) plains[fi].push_back(d);
      for (const auto& [fi, d] : r.sym) syms[fi].push_back(d);
      if (per_factor.size() < r.factor_irrep.size()) per_factor.resize(r.factor_irrep.size());
      for (std::size_t fc = 0; fc < r.factor_irrep.size(); ++fc) ++per_factor[fc][r.factor_irrep[fc]];
    }
    const auto stats = [](std::vector<double> v) {
      if (v.empty()) return std::string("-");
      std::sort(v.begin(), v.end());
      char b[96];
      std::snprintf(b, sizeof b, "median %.0f, 90%% %.0f, max %.0f", v[v.size() / 2], v[v.size() * 9 / 10], v.back());
      return std::string(b);
    };
    std::printf("projector: %zu blocks, K %s\n", Ks.size(), stats(Ks).c_str());
    for (const auto& [fi, v] : plains)
      std::printf("  factor %d (%s): R plain %s; R symmetrized %s\n", fi, pl.factors[static_cast<std::size_t>(fi)].name.c_str(),
                  stats(v).c_str(), stats(syms[fi]).c_str());
    for (std::size_t fc = 0; fc < per_factor.size(); ++fc)
      std::printf("  census factor %zu: %zu distinct irreps over %zu blocks\n", fc, per_factor[fc].size(), Ks.size());
  }
  Measure total;
  for (const auto& [kt, M] : by_k) {
    std::printf("k=%d: half tables %.4g, half pairs %.4g; classes %.0f, matchings %.4g, pairs %.4g, walk %.4g, grid_a %.4g, grid_b %.4g, points %.4g, class probes %.4g\n",
                kt, M.half_tables, M.half_pairs, M.classes, M.matchings, M.pairs, M.walk, M.grid_a, M.grid_b, M.points, M.probes);
    total.add(M);
  }
  if (std::getenv("MQM_CENSUS_BLOCKS")) {  // the blocks by their share of the per-pair walk, with R and K per factor
    for (const auto& [key, cus] : keyed)
      for (const ContentUnits& cu : cus) block_work[key].units += static_cast<double>(cu.m);
    std::vector<std::pair<double, std::string>> order;
    for (const auto& [key, bw] : block_work) order.emplace_back(bw.walk, key);
    std::sort(order.rbegin(), order.rend());
    const bool all_blocks = std::string(std::getenv("MQM_CENSUS_BLOCKS")) == "all";
    for (std::size_t i = 0; i < order.size() && (all_blocks || i < 25); ++i) {
      const BlockWork& bw = block_work[order[i].second];
      std::string rk;
      for (const auto& [fi, K] : bw.run->Kf) {
        const double sd = bw.run->sym.count(fi) ? bw.run->sym.at(fi) : 1;
        rk += " [" + bw.run->group_key.at(fi) + " K" + std::to_string(K) + " Rsym " + std::to_string(static_cast<long long>(sd)) + "]";
      }
      std::printf("  block %s: units %.0f, walk %.4g, half %.4g, grid %.4g,%s\n", order[i].second.c_str(), bw.units, bw.walk, bw.half, bw.grid, rk.c_str());
    }
  }
  std::printf("factor work: glued a %.4g, b %.4g; shared over blocks: glued a %.4g, b %.4g; tuples a %.4g, b %.4g; combine %.4g\n",
              total.glued_a, total.glued_b, total.shared_glued_a, total.shared_glued_b, total.shared_a, total.shared_b, total.combine);
  std::printf("total: classes %.0f, pairs x K %.4g, pairs %.4g, walk %.4g, grid_a %.4g, grid_b %.4g, points %.4g\n", total.classes, total.pairs_k,
              total.pairs, total.walk, total.grid_a, total.grid_b, total.points);
  std::sort(tops.begin(), tops.end(), [](const Top& x, const Top& y) { return x.walk > y.walk; });
  for (int i = 0; i < top && i < static_cast<int>(tops.size()); ++i) std::printf("  walk top: %.4g %s\n", tops[static_cast<std::size_t>(i)].walk, tops[static_cast<std::size_t>(i)].what.c_str());
  std::sort(tops.begin(), tops.end(), [](const Top& x, const Top& y) { return x.grid > y.grid; });
  for (int i = 0; i < top && i < static_cast<int>(tops.size()); ++i) std::printf("  grid top: %.4g %s\n", tops[static_cast<std::size_t>(i)].grid, tops[static_cast<std::size_t>(i)].what.c_str());
  return failures ? 1 : 0;
}
