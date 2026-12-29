// Open contents (src/plan/open_content): the real types of irreps from the Cartan data, and the contents chosen for
// irreps whose open content is known: contents without epsilon first, so SU(3) (p, q) balanced, SU(2) spin j
// from Sym^j of the adjoint, the quaternionic spinor of Spin(5) from its real module (multiplicity 2).
#include "plan/open_content.h"

#include "support.h"

using namespace mqm;
using namespace mqm::plan_test;

namespace {

group::Irrep irrep(const std::vector<group::GroupFactor>& census, const std::vector<std::vector<int>>& dynkin) {
  group::Irrep x;
  x.dynkin = dynkin;
  x.charge.resize(census.size());
  for (std::size_t c = 0; c < census.size(); ++c)
    x.charge[c].assign(static_cast<std::size_t>(group::lie_data(census[c]).abelian), exact::Rational(0));
  return x;
}

plan::RealType type_of(const group::GroupFactor& g, const std::vector<int>& labels) {
  return plan::real_type({g}, irrep({g}, {labels}));
}

}  // namespace

int main() {
  using plan::RealType;
  const group::GroupFactor su2{"g", group::GroupType::su, 2, group::Role::gauge};
  const group::GroupFactor su3{"g", group::GroupType::su, 3, group::Role::gauge};
  const group::GroupFactor spin5{"s", group::GroupType::spin, 5, group::Role::global};
  const group::GroupFactor spin6{"s", group::GroupType::spin, 6, group::Role::global};
  const group::GroupFactor spin9{"s", group::GroupType::spin, 9, group::Role::global};
  CHECK(type_of(su2, {1}) == RealType::quaternionic);   // spin 1/2
  CHECK(type_of(su2, {2}) == RealType::real);           // spin 1
  CHECK(type_of(su2, {5}) == RealType::quaternionic);   // spin 5/2
  CHECK(type_of(su3, {1, 0}) == RealType::complex);
  CHECK(type_of(su3, {2, 2}) == RealType::real);
  CHECK(plan::conjugate({su3}, irrep({su3}, {{3, 1}})).dynkin[0] == (std::vector<int>{1, 3}));
  CHECK(type_of(spin5, {0, 1}) == RealType::quaternionic);  // the spinor of Spin(5) = Sp(2)
  CHECK(type_of(spin5, {1, 0}) == RealType::real);
  CHECK(type_of(spin5, {0, 2}) == RealType::real);
  CHECK(type_of(spin9, {0, 0, 0, 1}) == RealType::real);     // Spin(9)'s spinor is real
  CHECK(type_of(spin6, {0, 0, 1}) == RealType::complex);     // Spin(6) = SU(4): 4 and 4-bar
  CHECK(type_of(spin6, {1, 0, 0}) == RealType::real);

  {  // SU(3) BFSS: contents without epsilon first (as many fundamentals as antifundamentals), then the smallest K:
     // (5, 5) from Sym^5 F x Sym^5 Fbar (K = 6) or smaller; the complex (4, 1) once, balanced
    const plan::Plan p = make(model_text("bfss"), "bfss", "N=3", 10, plan::SymmetryMode::all);
    plan::OpenContents open(p);
    const auto& census = open.census();
    CHECK(census.size() == 2);
    const auto balanced = [](const plan::OpenContent& c) {
      int net = 0;
      for (const auto& l : c.letters) {
        if (l.part.kind == group::RepKind::fundamental) net += l.count;
        if (l.part.kind == group::RepKind::antifundamental) net -= l.count;
      }
      return net == 0;
    };
    // (5, 5) is fixed by the twisted C: a content C maps letter by letter (no F / Fbar letters, which C swaps) comes
    // first, so the Gram splits the block by C (open_content.cpp best_k: moved, epsilon, K x plain dimension, K, size)
    const plan::OpenContent a = open.of(irrep(census, {{0, 0, 0, 0}, {5, 5}}));
    bool swapped = false;
    for (const auto& l : a.letters)
      swapped = swapped || l.part.kind == group::RepKind::fundamental || l.part.kind == group::RepKind::antifundamental;
    CHECK(!swapped);
    std::printf("SU(3) L10 (5, 5): commutant %lld, %zu open letters\n", static_cast<long long>(a.commutant), a.letters.size());
    CHECK(a.multiplicity == 1);
    CHECK(balanced(a));
    const plan::OpenContent b = open.of(irrep(census, {{0, 0, 0, 0}, {4, 1}}));
    CHECK(b.multiplicity == 1);
    CHECK(balanced(b));
    CHECK(b.conjugate_multiplicity == 0);  // (1, 4) is not in it: the block is the complex one
  }
  {  // SU(2) BFSS: gauge spin 2 from Sym^2 of the adjoint (no epsilon; K = 2: spin 2 and spin 0)
    const plan::Plan p = make(model_text("bfss"), "bfss", "N=2", 8, plan::SymmetryMode::all);
    plan::OpenContents open(p);
    const plan::OpenContent a = open.of(irrep(open.census(), {{0, 0, 0, 0}, {4}}));
    CHECK(a.commutant == 2);
    CHECK(a.letters.size() == 1 && a.letters[0].part.kind == group::RepKind::adjoint && a.letters[0].count == 2 &&
          !a.letters[0].fermion);
  }
  {  // the D = 6 model: the Spin(5) spinor is quaternionic, held twice by the real module (End_G = quaternions, K = 4)
    const plan::Plan p = make(model_text("sym_qm_d6"), "sym_qm_d6", "N=2", 6, plan::SymmetryMode::all);
    plan::OpenContents open(p);
    const auto& census = open.census();
    std::vector<std::vector<int>> d;
    for (const auto& g : census) d.emplace_back(static_cast<std::size_t>(group::lie_data(g).rank), 0);
    for (std::size_t c = 0; c < census.size(); ++c)
      if (census[c].type == group::GroupType::spin && census[c].n == 5) d[c] = {0, 1};
    const plan::OpenContent a = open.of(irrep(census, d));
    CHECK(a.multiplicity == 2);
    CHECK(a.commutant == 4);
  }
  return finish("plan_open_content");
}
