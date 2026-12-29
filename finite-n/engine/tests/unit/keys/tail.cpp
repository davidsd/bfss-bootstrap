// keys_tail MODEL SETTINGS LEVEL [THREADS] [SAMPLES] [K]: an experiment on the keys step's probes, sector by sector.
// (1) For every sector read with point probes besides its monomial pivots: the directions the pivots miss (the null
//     space of the members' coefficients there) and how often a monomial drawn from a member's support separates one of
//     them (low-entropy and random draws, SAMPLES of each).
// (2) For every sector: the arrangements of its pivots, and of the cheapest pivot set (greedy over columns by cost)
//     among its pivots and K low-entropy monomials drawn from each member's support.
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <set>

#include "plan/monomials.h"
#include "plan/sectors.h"
#include "plan/symmetries.h"
#include "steps/keys/keys_step.h"
#include "support.h"

using namespace mqm;
using namespace mqm::characters_step_test;

namespace {

// the null space of A (m x r) modulo p: vectors z with A z = 0
std::vector<std::vector<std::uint64_t>> null_space(const modp::Fp& f, std::vector<std::vector<std::uint64_t>> A, std::size_t r) {
  std::vector<std::size_t> piv;
  std::size_t row = 0;
  for (std::size_t c = 0; c < r && row < A.size(); ++c) {
    std::size_t s = row;
    while (s < A.size() && !A[s][c]) ++s;
    if (s == A.size()) continue;
    std::swap(A[s], A[row]);
    const std::uint64_t inv = f.inv(A[row][c]);
    for (auto& x : A[row]) x = f.mul(x, inv);
    for (std::size_t i = 0; i < A.size(); ++i)
      if (i != row && A[i][c]) {
        const std::uint64_t t = A[i][c];
        for (std::size_t j = 0; j < r; ++j) A[i][j] = f.sub(A[i][j], f.mul(t, A[row][j]));
      }
    piv.push_back(c);
    ++row;
  }
  std::vector<std::vector<std::uint64_t>> out;
  for (std::size_t c = 0; c < r; ++c) {
    if (std::find(piv.begin(), piv.end(), c) != piv.end()) continue;
    std::vector<std::uint64_t> z(r, 0);
    z[c] = 1;
    for (std::size_t i = 0; i < piv.size(); ++i) z[piv[i]] = f.neg(A[i][c]);
    out.push_back(std::move(z));
  }
  return out;
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 4) {
    std::fprintf(stderr, "usage: keys_tail MODEL SETTINGS LEVEL [THREADS] [SAMPLES] [K]\n");
    return 2;
  }
  const int threads = argc > 4 ? std::atoi(argv[4]) : 4;
  const int samples = argc > 5 ? std::atoi(argv[5]) : 2000;
  const int K = argc > 6 ? std::atoi(argv[6]) : 4;
  const steps::plan::Output p = plan_of(model_text(argv[1]), argv[1], argv[2], std::atoi(argv[3]), plan::SymmetryMode::all);
  const steps::characters::Output c = characters_of(p.payload);
  steps::keys::Input ki;
  ki.plan_payload = p.payload;
  ki.characters_payload = c.payload;
  ki.threads = threads;
  const steps::keys::Output k = steps::keys::run(ki);
  const plan::Plan pl = plan::decode(p.payload);
  const plan::KeysRecord rec = plan::read_keys(k.payload, pl);
  const modp::Fp f = modp::make_field(rec.prime + 1);
  const plan::EvenMonomials even(f, pl);
  for (const plan::SectorKeys& sk : rec.sectors) {
    if (sk.method != 1 || sk.members.empty()) continue;
    const plan::SectorBasis b(pl, sk, rec.seed, rec.prime);
    const int r = b.rank();
    const plan::SectorLayout& lay = b.layout();
    std::vector<std::unique_ptr<plan::MonomialNetwork>> nets;
    for (int j = 0; j < r; ++j) nets.push_back(std::make_unique<plan::MonomialNetwork>(f, pl, lay, b.member_nodes(j)));
    std::vector<plan::Monomial> pivots;
    for (const auto& q : sk.pivots) pivots.push_back(plan::Monomial{q});
    const auto column = [&](const plan::Monomial& q) {
      std::vector<std::uint64_t> v(static_cast<std::size_t>(r));
      for (int j = 0; j < r; ++j) v[static_cast<std::size_t>(j)] = nets[static_cast<std::size_t>(j)]->coefficient(q);
      return v;
    };
    double before = 0;
    for (const auto& q : pivots) before += plan::arrangements(q);
    // (1) the missed directions of a mixed sector
    if (!sk.pivot_points.empty()) {
      std::vector<std::vector<std::uint64_t>> A;
      for (const auto& q : pivots) A.push_back(column(q));
      const auto Z = null_space(f, A, static_cast<std::size_t>(r));
      for (int kind = 0; kind < 2; ++kind) {
        const auto t0 = std::chrono::steady_clock::now();
        int drawn = 0, even_ok = 0, hits = 0;
        double hit_arr = 0;
        std::vector<int> hit_dirs(Z.size(), 0);
        modp::Rng rng(0x7461696Cull + static_cast<std::uint64_t>(kind));
        for (int t = 0; t < samples; ++t) {
          plan::Monomial q;
          ++drawn;
          if (!nets[static_cast<std::size_t>(t % r)]->sample_support(rng, q, 1 << 16, kind == 0)) continue;
          if (!even.accepts(q)) continue;
          ++even_ok;
          const auto v = column(q);
          bool hit = false;
          for (std::size_t z = 0; z < Z.size(); ++z) {
            std::uint64_t s = 0;
            for (int j = 0; j < r; ++j) s = f.add(s, f.mul(Z[z][static_cast<std::size_t>(j)], v[static_cast<std::size_t>(j)]));
            if (s) hit = true, ++hit_dirs[z];
          }
          if (hit) ++hits, hit_arr += plan::arrangements(q);
        }
        const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::printf("tail %s: r %d, pivots %zu, points %zu, missed %zu; %s draws %d, even %d, hits %d (mean arrangements %.0f), per direction",
                    sk.label.c_str(), r, pivots.size(), sk.pivot_points.size(), Z.size(), kind == 0 ? "low-entropy" : "random",
                    drawn, even_ok, hits, hits ? hit_arr / hits : 0.0);
        for (int h : hit_dirs) std::printf(" %d", h);
        std::printf(", %.3f s\n", secs);
      }
    }
    // (2) the cheapest pivot set among the pivots and K low-entropy support monomials per member
    std::set<plan::Monomial> seen(pivots.begin(), pivots.end());
    std::vector<plan::Monomial> cand = pivots;
    modp::Rng rng(0x63686561ull);
    const auto t0 = std::chrono::steady_clock::now();
    for (int j = 0; j < r; ++j)
      for (int t = 0, got = 0; t < 4 * K && got < K; ++t) {
        plan::Monomial q;
        if (!nets[static_cast<std::size_t>(j)]->sample_support(rng, q, 1 << 16, true)) break;
        if (!even.accepts(q) || !seen.insert(q).second) continue;
        cand.push_back(q);
        ++got;
      }
    std::stable_sort(cand.begin(), cand.end(), [](const plan::Monomial& a, const plan::Monomial& b) {
      return plan::arrangements(a) < plan::arrangements(b);
    });
    modp::Echelon ech{&f, static_cast<std::size_t>(r), {}, {}};
    double after = 0;
    std::size_t chosen = 0, evaluated = 0;
    for (const auto& q : cand) {
      if (static_cast<int>(chosen) == r) break;
      ++evaluated;
      if (ech.offer(column(q))) after += plan::arrangements(q), ++chosen;
    }
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("cheap %s: r %d, pivots %zu (+%zu points), arrangements %.0f -> %.0f (%zu of r chosen, %zu candidates, %zu evaluated), %.3f s\n",
                sk.label.c_str(), r, pivots.size(), sk.pivot_points.size(), before, after, chosen, cand.size(), evaluated, secs);
  }
  return 0;
}
