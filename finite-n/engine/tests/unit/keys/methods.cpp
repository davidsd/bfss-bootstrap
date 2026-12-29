// keys_methods MODEL SETTINGS LEVEL [all|old]: per sector, the wall time of certifying its keys by dense random points
// (plan::certify_basis) and by monomial pivots (plan::certify_basis_pivots), one thread each, with the sector's rank,
// fermions and positions: the structure a per-sector choice of evaluation is decided from. With `all`, both certify
// the C-even keys of a twisted plan.
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <sstream>
#include <string>

#include "plan/monomials.h"
#include "plan/payload.h"
#include "plan/sectors.h"
#include "plan/symmetries.h"
#include "steps/keys/keys_step.h"
#include "support.h"

using namespace mqm;
using namespace mqm::characters_step_test;

int main(int argc, char** argv) {
  if (argc < 4) {
    std::fprintf(stderr, "usage: keys_methods MODEL SETTINGS LEVEL [all|old]\n");
    return 2;
  }
  const plan::SymmetryMode mode = argc > 4 && std::string(argv[4]) == "all" ? plan::SymmetryMode::all : plan::SymmetryMode::old;
  const steps::plan::Output p = plan_of(model_text(argv[1]), argv[1], argv[2], std::atoi(argv[3]), mode);
  const steps::characters::Output c = characters_of(p.payload);
  const plan::Plan pl = plan::decode(p.payload);
  std::vector<plan::LetterAction> twisted;
  if (const plan::PlanSymmetry* s = plan::twisted_symmetry(pl)) twisted = plan::twisted_actions(pl, *s);
  const modp::Fp f = modp::make_field();
  double dense_total = 0, mono_total = 0, best_total = 0;
  std::printf("sector\trank\tfermions\tpositions\tdense_s\tdense_draws\tmonomial_s\tmonomial_draws\tdense_macs\tsteps\tsetup_macs\n");
  for (const steps::characters::SectorCount& s : c.sectors) {
    const std::uint64_t seed = plan::sector_seed(steps::keys::Input{}.seed, s.label);
    int fermions = plan::sector_fermions(pl, s.counts), positions = 0;
    for (int n : s.counts) positions += n;
    const std::uint64_t mac0 = modp::graded_stats().macs;
    const auto t0 = std::chrono::steady_clock::now();
    const plan::CertifiedBasis d =
        plan::certify_basis(f, pl, s.counts, s.keys, seed, 1, true, twisted.empty() ? nullptr : &twisted);
    const double td = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    const std::uint64_t dense_macs = modp::graded_stats().macs - mac0;
    const std::uint64_t mac1 = modp::graded_stats().macs;
    const auto t1 = std::chrono::steady_clock::now();
    const plan::PivotCertificate m = plan::certify_basis_pivots(f, pl, s.counts, s.keys, seed, 1);
    const std::uint64_t setup_macs = modp::graded_stats().macs - mac1;
    const double tm = std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count();
    const long long mdraws = m.basis.candidates;
    dense_total += td;
    if (tm >= 0) mono_total += tm, best_total += std::min(td, tm);
    std::printf("%s\t%lld\t%d\t%d\t%.4f\t%lld\t%.4f\t%lld\t%.4g\t%.4g\t%.4g\n", s.label.c_str(), static_cast<long long>(s.keys),
                fermions, positions, td, static_cast<long long>(d.candidates), tm, mdraws, static_cast<double>(dense_macs),
                static_cast<double>(m.steps), static_cast<double>(setup_macs));
  }
  std::printf("total\tdense %.3f s\tmonomial %.3f s\tper-sector best %.3f s\n", dense_total, mono_total, best_total);
  return 0;
}
