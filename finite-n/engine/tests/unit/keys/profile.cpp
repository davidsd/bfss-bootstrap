// keys_profile MODEL SETTINGS LEVEL SECTOR [DRAWS]: the graded contraction work of one sector's candidate draws (the
// keys step's points and draw seeds): per draw the wall time, pairwise contractions, multiply-adds and the largest
// intermediate (tensor/modp_graded.h GradedStats). For finding where a sector's time goes.
#include <chrono>
#include <cstdio>
#include <algorithm>
#include <cstdlib>
#include <sstream>

#include "plan/monomials.h"
#include "plan/payload.h"
#include "plan/sectors.h"
#include "plan/symmetries.h"
#include "steps/keys/keys_step.h"
#include "support.h"

using namespace mqm;
using namespace mqm::characters_step_test;

int main(int argc, char** argv) {
  if (argc < 5) {
    std::fprintf(stderr, "usage: keys_profile MODEL SETTINGS LEVEL SECTOR [DRAWS]\n");
    return 2;
  }
  const int draws = argc > 5 ? std::atoi(argv[5]) : 5;
  const steps::plan::Output p = plan_of(model_text(argv[1]), argv[1], argv[2], std::atoi(argv[3]), argc > 7 && std::string(argv[7]) == "old" ? plan::SymmetryMode::old : plan::SymmetryMode::all);
  const steps::characters::Output c = characters_of(p.payload);
  const plan::Plan pl = plan::decode(p.payload);
  // the sector's counts and character count from the characters payload
  std::istringstream in(plan::get_section(c.payload, "sectors", "profile"));
  std::string line;
  std::getline(in, line);
  std::vector<int> counts;
  long long characters = -1;
  while (std::getline(in, line)) {
    std::vector<std::string> f;
    std::size_t s = 0;
    for (std::size_t e; (e = line.find('\t', s)) != std::string::npos; s = e + 1) f.push_back(line.substr(s, e - s));
    f.push_back(line.substr(s));
    if (f.size() == 5 && f[0] == argv[4]) {
      std::size_t a = 0;
      for (std::size_t e; (e = f[1].find(',', a)) != std::string::npos; a = e + 1) counts.push_back(std::stoi(f[1].substr(a, e - a)));
      counts.push_back(std::stoi(f[1].substr(a)));
      characters = std::stoll(f[4]);
    }
  }
  if (std::string(argv[4]) == "symmetries") {  // the plan's symmetry table: what is applied, and how
    std::printf("%s", plan::get_section(p.payload, "symmetries", "profile").c_str());
    return 0;
  }
  if (std::string(argv[4]) == "list") {  // every sector: rank (characters), fermions, positions; largest ranks last
    std::istringstream all(plan::get_section(c.payload, "sectors", "profile"));
    std::getline(all, line);
    long long total = 0, rmax = 0;
    std::vector<std::pair<long long, std::string>> rows;
    while (std::getline(all, line)) {
      std::vector<std::string> f;
      std::size_t s = 0;
      for (std::size_t e; (e = line.find('\t', s)) != std::string::npos; s = e + 1) f.push_back(line.substr(s, e - s));
      f.push_back(line.substr(s));
      if (f.size() != 5) continue;
      const long long r = std::stoll(f[4]);
      total += r;
      rmax = std::max(rmax, r);
      rows.emplace_back(r, f[0]);
    }
    std::sort(rows.begin(), rows.end());
    for (std::size_t i = rows.size() > 8 ? rows.size() - 8 : 0; i < rows.size(); ++i)
      std::printf("  %s: rank %lld\n", rows[i].second.c_str(), rows[i].first);
    std::printf("%s %s L%s: %zu sectors, %lld keys, largest rank %lld\n", argv[1], argv[2], argv[3], rows.size(), total, rmax);
    return 0;
  }
  if (characters < 0) {
    std::fprintf(stderr, "no sector %s\n", argv[4]);
    return 2;
  }
  if (argc > 5 && std::string(argv[5]) == "dense") {  // the dense certification of this sector, with its acceptance curve
    setenv("MQM_DEBUG_CURVE", "1", 1);
    const modp::Fp f0 = modp::make_field();
    std::vector<plan::LetterAction> tw;
    if (const plan::PlanSymmetry* s = plan::twisted_symmetry(pl)) tw = plan::twisted_actions(pl, *s);
    const auto t0 = std::chrono::steady_clock::now();
    const plan::CertifiedBasis cb = plan::certify_basis(f0, pl, counts, characters, plan::sector_seed(steps::keys::Input{}.seed, argv[4]), argc > 6 ? std::atoi(argv[6]) : 4, true, tw.empty() ? nullptr : &tw);
    std::printf("dense %s: rank %zu, %lld draws, %.2f s\n", argv[4], cb.members.size(), static_cast<long long>(cb.candidates), std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    return 0;
  }
  if (argc > 5 && std::string(argv[5]) == "auto") {  // the keys step's own choice (plan::certify_basis_auto), with its line
    setenv("MQM_DEBUG_CHOICE", "1", 1);
    const modp::Fp f0 = modp::make_field();
    std::vector<plan::LetterAction> tw;
    if (const plan::PlanSymmetry* s = plan::twisted_symmetry(pl)) tw = plan::twisted_actions(pl, *s);
    const auto t0 = std::chrono::steady_clock::now();
    const plan::AutoBasis a = plan::certify_basis_auto(f0, pl, counts, characters, plan::sector_seed(steps::keys::Input{}.seed, argv[4]), argc > 6 ? std::atoi(argv[6]) : 4, tw.empty() ? nullptr : &tw);
    std::printf("auto %s: rank %zu, %s, %.2f s\n", argv[4], a.pivots ? a.certificate.basis.members.size() : a.basis.members.size(),
                a.pivots ? "pivots" : "points", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    return 0;
  }
  if (argc > 5 && std::string(argv[5]) == "pivots") {  // the pivot certification of this sector, with its acceptance curve
    setenv("MQM_DEBUG_CURVE", "1", 1);
    const modp::Fp f0 = modp::make_field();
    const auto t0 = std::chrono::steady_clock::now();
    const plan::PivotCertificate pc = plan::certify_basis_pivots(f0, pl, counts, characters, plan::sector_seed(steps::keys::Input{}.seed, argv[4]), argc > 6 ? std::atoi(argv[6]) : 4);
    std::printf("pivots %s: rank %zu, %lld draws, pool %lld, %.2f s\n", argv[4], pc.basis.members.size(), static_cast<long long>(pc.basis.candidates), static_cast<long long>(pc.basis.points), std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    return 0;
  }
  const modp::Fp f = modp::make_field();
  const std::uint64_t seed = plan::sector_seed(steps::keys::Input{}.seed, argv[4]);
  const plan::SectorLayout lay = plan::sector_layout(pl, counts);
  const int npoints = static_cast<int>(characters) + 4;
  const std::vector<plan::SectorPoint> points = plan::sector_points(f, pl, counts, npoints, seed);
  const modp::Subsets sub(plan::sector_fermions(pl, counts));
  modp::Rng rng(seed);
  std::printf("sector %s: rank %lld, %d points, %zu positions\n", argv[4], characters, npoints, lay.positions.size());
  for (int d = 0, shown = 0; shown < draws && d < 1000; ++d) {
    std::vector<modp::Tensor> nodes;
    if (!plan::draw_member(f, pl, lay, rng.next(), nodes)) continue;
    ++shown;
    modp::graded_stats() = {};
    const auto t0 = std::chrono::steady_clock::now();
    (void)plan::sector_values(f, pl, lay, nodes, points, sub);
    const double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    const modp::GradedStats st = modp::graded_stats();
    std::printf("  draw %d: %zu nodes, %.2f ms, %llu pairs, %.2f M multiply-adds, largest %llu\n", d, nodes.size(),
                dt * 1e3, static_cast<unsigned long long>(st.pairs), st.macs / 1e6,
                static_cast<unsigned long long>(st.largest));
  }
  return 0;
}
