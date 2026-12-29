// Monomial pivots (plan/monomials.h) against the dense graded evaluation (plan/sectors.h): for every sector of a run, a
// fresh random invariant network (a family draw that is not a member) has the same coordinates on the certified basis
// read through pivots (coefficients of monomials) as through the sector's random points.
#include <cstdio>
#include <cstdlib>

#include "plan/monomials.h"
#include "plan/sectors.h"
#include "steps/keys/keys_step.h"
#include "../characters_step/support.h"

using namespace mqm;
using namespace mqm::characters_step_test;

namespace {

int bad = 0;

void check(const char* file, const char* set, int level) {
  const steps::plan::Output p = plan_of(model_text(file), file, set, level, plan::SymmetryMode::old);
  const steps::characters::Output c = characters_of(p.payload);
  steps::keys::Input in;
  in.plan_payload = p.payload;
  in.characters_payload = c.payload;
  const steps::keys::Output k = steps::keys::run(in);
  const plan::Plan pl = plan::decode(p.payload);
  const plan::KeysRecord rec = plan::read_keys(k.payload, pl);
  const modp::Fp f = modp::make_field();
  int sectors = 0, checked = 0, differ = 0;
  for (const auto& s : rec.sectors) {
    if (s.members.empty()) continue;
    const plan::SectorBasis b(pl, s, rec.seed, rec.prime);
    const plan::PivotBasis pv(f, pl, b, 0x7069766F7473ull ^ plan::sector_seed(rec.seed, s.label));
    ++sectors;
    modp::Rng rng(12345);
    for (int t = 0; t < 3; ++t) {
      std::vector<modp::Tensor> nodes;
      if (!plan::draw_member(f, pl, b.layout(), rng.next(), nodes)) continue;
      const std::vector<std::uint64_t> dense = b.coords(b.values(nodes));
      const plan::MonomialNetwork net(f, pl, b.layout(), nodes);
      std::vector<std::uint64_t> v;
      for (const plan::Monomial& q : pv.pivots()) v.push_back(net.coefficient(q));
      const std::vector<std::uint64_t> sparse = pv.coords(v);
      ++checked;
      if (dense != sparse) ++differ;
    }
  }
  std::printf("%s %s L%d: %d sectors, %d networks, %d differ\n", file, set, level, sectors, checked, differ);
  if (differ || !checked) ++bad;
}

}  // namespace

int main() {
  check("bfss", "N=2", 4);
  check("bfss", "N=2", 6);
  check("bfss", "N=3", 4);
  check("bfss", "N=2", 8);
  if (bad) std::fprintf(stderr, "plan_monomials: %d cases differ\n", bad);
  return bad ? EXIT_FAILURE : EXIT_SUCCESS;
}
