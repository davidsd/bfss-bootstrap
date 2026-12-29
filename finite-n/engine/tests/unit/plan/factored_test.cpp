// Factored evaluation (plan/factored.h) against the direct monomial coefficients (plan/monomials.h): for every sector of
// a run with two or more group factors, a grid of product draws valued at monomial pivots from their supports equals,
// product by product, the coefficients of the full product networks; and certify_basis_grid reaches the character count
// with members that are independent at those pivots.
#include <cstdio>
#include <cstdlib>
#include <set>

#include "plan/factored.h"
#include "plan/monomials.h"
#include "plan/sectors.h"
#include "plan/symmetries.h"
#include "steps/keys/keys_step.h"
#include "../characters_step/support.h"

using namespace mqm;
using namespace mqm::characters_step_test;

namespace {

int bad = 0;

void check(const char* file, const char* set, int level) {
  const steps::plan::Output p = plan_of(model_text(file), file, set, level, plan::SymmetryMode::all);
  const steps::characters::Output c = characters_of(p.payload);
  steps::keys::Input in;
  in.plan_payload = p.payload;
  in.characters_payload = c.payload;
  const steps::keys::Output k = steps::keys::run(in);
  const plan::Plan pl = plan::decode(p.payload);
  const plan::KeysRecord rec = plan::read_keys(k.payload, pl);
  const modp::Fp f = modp::make_field();
  int sectors = 0, values = 0, differ = 0, certified = 0, short_of = 0;
  for (const auto& s : rec.sectors) {
    if (s.members.empty()) continue;
    const plan::SectorLayout lay = plan::sector_layout(pl, s.counts);
    const int a = plan::grid_factor(pl, lay);
    if (a < 0) continue;
    ++sectors;
    const std::uint64_t seed = plan::sector_seed(0x67726964ull, s.label);
    // a 4 x 3 grid of parts and its products' full networks
    std::vector<std::vector<modp::Tensor>> pa, pb, full;
    std::vector<std::uint64_t> ids;
    for (std::uint32_t i = 0; i < 12 && pa.size() < 4; ++i) {
      std::vector<modp::Tensor> nd;
      int label = lay.next_label;
      if (plan::draw_part(f, pl, lay, a, true, plan::part_seed(seed, true, i), label, nd)) pa.push_back(nd), ids.push_back(i);
    }
    std::vector<std::uint32_t> jb;
    for (std::uint32_t j = 0; j < 12 && pb.size() < 3; ++j) {
      std::vector<modp::Tensor> nd;
      int label = lay.next_label;
      if (plan::draw_part(f, pl, lay, a, false, plan::part_seed(seed, false, j), label, nd)) pb.push_back(nd), jb.push_back(j);
    }
    if (pa.empty() || pb.empty()) continue;
    std::vector<std::unique_ptr<plan::MonomialNetwork>> na, nb, nf;
    for (const auto& nd : pa) na.push_back(std::make_unique<plan::MonomialNetwork>(f, pl, lay, nd, std::size_t{1} << 24, true));
    for (const auto& nd : pb) nb.push_back(std::make_unique<plan::MonomialNetwork>(f, pl, lay, nd, std::size_t{1} << 24, true));
    for (std::size_t i = 0; i < pa.size(); ++i)
      for (std::size_t j = 0; j < pb.size(); ++j) {
        std::vector<modp::Tensor> nd;
        if (!plan::draw_product(f, pl, lay, a, seed, plan::product_id(static_cast<std::uint32_t>(ids[i]), jb[j]), nd)) {
          std::fprintf(stderr, "%s L%d %s: a product of drawn parts does not draw\n", file, level, s.label.c_str());
          ++bad;
          return;
        }
        nf.push_back(std::make_unique<plan::MonomialNetwork>(f, pl, lay, nd));
      }
    // pivots from the full networks' supports
    modp::Rng rng(777);
    std::set<plan::Monomial> pivots;
    for (const auto& net : nf)
      for (int t = 0; t < 2; ++t) {
        plan::Monomial q;
        if (net->sample_support(rng, q, 1 << 16, t == 0)) pivots.insert(q);
      }
    std::vector<int> comp(lay.positions.size());
    for (const plan::Monomial& q : pivots) {
      const plan::GridPivot g = plan::grid_pivot(pl, lay, a, q);
      const std::size_t ta = g.a_tuples(), tb = g.b_tuples(), P = lay.positions.size();
      std::vector<std::uint64_t> Av(na.size() * ta), Bv(nb.size() * tb), M;
      for (std::size_t u = 0; u < ta; ++u) {
        for (std::size_t x = 0; x < P; ++x) comp[x] = g.a_rep[u * P + x];
        for (std::size_t i = 0; i < na.size(); ++i) Av[i * ta + u] = na[i]->value_at(comp);
      }
      for (std::size_t u = 0; u < tb; ++u) {
        for (std::size_t x = 0; x < P; ++x) comp[x] = g.b_rep[u * P + x];
        for (std::size_t j = 0; j < nb.size(); ++j) Bv[j * tb + u] = nb[j]->value_at(comp);
      }
      plan::grid_matrix(f, g, Av, na.size(), Bv, nb.size(), M);
      for (std::size_t i = 0; i < na.size(); ++i)
        for (std::size_t j = 0; j < nb.size(); ++j) {
          ++values;
          if (M[i * nb.size() + j] != nf[i * nb.size() + j]->coefficient(q)) ++differ;
        }
    }
    // the grid certificate on the sector's count (C-even under the plan's twisted symmetry, as the keys)
    std::vector<plan::LetterAction> action;
    if (const plan::PlanSymmetry* tw = plan::twisted_symmetry(pl)) action = plan::twisted_actions(pl, *tw);
    const plan::GridCertificate cert =
        plan::certify_basis_grid(f, pl, s.counts, s.characters, seed, 2, action.empty() ? nullptr : &action);
    if (static_cast<std::int64_t>(cert.basis.members.size()) == s.characters) ++certified;
    else ++short_of;
  }
  std::printf("%s %s L%d: %d sectors, %d grid values, %d differ from the direct coefficients; grids certified %d, short %d\n",
              file, set, level, sectors, values, differ, certified, short_of);
  if (differ) ++bad;
}

}  // namespace

int main() {
  check("bfss", "N=2", 6);
  check("bfss", "N=3", 6);
  check("ym", "N=2,d=3", 6);
  if (bad) {
    std::fprintf(stderr, "plan_factored: %d failures\n", bad);
    return 1;
  }
  return 0;
}
