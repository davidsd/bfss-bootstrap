#include "plan/unit_probes.h"

#include <algorithm>
#include <chrono>
#include <memory>
#include <set>

#include "plan/moments.h"
#include "plan/sectors.h"

namespace mqm::plan {

namespace {

// `want` new phased monomials of the sector from family draws' supports (a low-entropy one and a generic one per draw),
// none of them in `seen`
void propose(const modp::Fp& f, const Plan& plan, const SectorLayout& lay, const std::vector<std::vector<int>>& phases,
             modp::Rng& draws, std::size_t want, std::set<Monomial>& seen, std::vector<Monomial>& out) {
  std::size_t added = 0;
  for (std::size_t attempt = 0; added < want && attempt < 64 * want + 256; ++attempt) {
    const std::uint64_t s = draws.next();
    std::vector<modp::Tensor> nodes;
    if (!draw_member(f, plan, lay, s, nodes)) continue;
    const MonomialNetwork net(f, plan, lay, nodes);
    modp::Rng rng(s ^ 0x756E6974706Full);
    for (int kind = 0; kind < 2 && added < want; ++kind) {
      Monomial q;
      if (!net.sample_support(rng, q, 1 << 16, kind == 0)) continue;
      if (monomial_phase(phases, q) < 0 || !seen.insert(q).second) continue;
      out.push_back(std::move(q));
      ++added;
    }
  }
}

}  // namespace

UnitProbes certify_probes_by_units(const modp::Fp& f, const model::Model& model, const model::ExpandedModel& ex,
                                   const Plan& plan, const Casimirs& cas, const std::vector<GramBlock>& blocks,
                                   const std::vector<int>& counts, const std::string& label, std::int64_t target,
                                   std::uint64_t seed, int threads, int rounds) {
  const auto t0 = std::chrono::steady_clock::now();
  UnitProbes out;
  if (target <= 0) return out;
  const std::size_t NL = plan.letters.size();
  // the blocks' contents that pair (bra daggered: the same letter counts) into this sector
  std::vector<GramBlock> pairing;
  for (const GramBlock& B : blocks) {
    GramBlock g = B;
    g.contents.clear();
    for (const UnitBasis* a : B.contents) {
      bool pairs = false;
      for (const UnitBasis* b : B.contents) {
        bool sum = true;
        for (std::size_t l = 0; l < NL && sum; ++l) sum = a->counts[l] + b->counts[l] == counts[l];
        pairs = pairs || sum;
      }
      if (pairs) g.contents.push_back(a);
    }
    if (!g.contents.empty()) pairing.push_back(std::move(g));
  }
  const std::vector<std::vector<int>> phases = component_phases(plan);
  const std::uint64_t ipow[4] = {1, f.i, f.p - 1, f.p - f.i};  // i^0 .. i^3
  SectorKeys sk;
  sk.label = label, sk.counts = counts, sk.characters = target;
  const SectorBasis layout_basis(plan, sk, f);
  const SectorLayout& lay = layout_basis.layout();
  modp::Rng draws(seed);
  std::set<Monomial> seen;
  std::vector<Monomial> cands;
  for (int round = 0; round < rounds; ++round) {
    propose(f, plan, lay, phases, draws, static_cast<std::size_t>(2 * target + 16), seen, cands);
    // the columns cheapest first, so the echelon's pivot columns are the cheapest independent probes
    std::stable_sort(cands.begin(), cands.end(), [](const Monomial& a, const Monomial& b) { return arrangements(a) < arrangements(b); });
    const std::size_t K = cands.size();
    // a reader holding this sector alone, read at the candidates (dual: a network's coordinates are its phase-corrected
    // values there)
    SectorReading S;
    S.plan = &plan;
    S.max_weight = plan.max_key_weight;
    S.index[label] = 0;
    S.offset = {0};
    S.bases.push_back(std::make_unique<SectorBasis>(plan, sk, f));
    S.pivots.push_back(std::make_unique<PivotBasis>(PivotBasis::probes_only(f, plan, lay, cands, {}, 0, &phases)));
    S.reduce.resize(1);
    S.reduced = {static_cast<int>(K)};
    S.dual = {1};
    std::vector<std::uint64_t> tw;
    for (const Monomial& q : cands) tw.push_back(ipow[(4 - monomial_phase(phases, q)) % 4]);
    S.twist = {tw};
    const auto tg = std::chrono::steady_clock::now();
    const std::vector<GramValues> G = gram_entries(f, model, ex, plan, cas, S, pairing, threads);
    out.gram_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - tg).count();
    // the products' values: rows over the candidate columns, reduced in turn (each accepted row's pivot: its first
    // nonzero column, i.e. the cheapest candidate it is nonzero on after the reduction)
    std::vector<std::vector<std::uint64_t>> basis;
    std::vector<std::size_t> pivot;
    out.products = 0;
    for (const GramValues& gv : G)
      for (const auto& sec : gv.sectors)
        for (const auto& pr : sec.pairs)
          for (const auto& e : pr.entries) {
            if (e.empty()) continue;
            ++out.products;
            if (static_cast<std::int64_t>(basis.size()) == target) continue;
            std::vector<std::uint64_t> v(K, 0);
            for (const auto& [k, x] : e)
              if (k >= 0 && static_cast<std::size_t>(k) < K) v[static_cast<std::size_t>(k)] = f.add(v[static_cast<std::size_t>(k)], x);
            for (std::size_t b = 0; b < basis.size(); ++b) {
              const std::uint64_t c = v[pivot[b]];
              if (c)
                for (std::size_t j = 0; j < K; ++j)
                  if (basis[b][j]) v[j] = f.sub(v[j], f.mul(c, basis[b][j]));
            }
            std::size_t p = K;
            for (std::size_t j = 0; j < K && p == K; ++j)
              if (v[j]) p = j;
            if (p == K) continue;
            const std::uint64_t iv = f.inv(v[p]);
            for (auto& x : v) x = f.mul(x, iv);
            basis.push_back(std::move(v));
            pivot.push_back(p);
          }
    out.rank = static_cast<std::int64_t>(basis.size());
    out.candidates = static_cast<std::int64_t>(K);
    if (out.rank == target) {
      std::sort(pivot.begin(), pivot.end());
      for (const std::size_t p : pivot) out.probes.push_back(cands[p]);
      break;
    }
  }
  out.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  return out;
}

}  // namespace mqm::plan
