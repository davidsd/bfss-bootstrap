// Unit tests of block restrictions of Spin(d) and SO(d) factors (docs/DESIGN.md §6.3).
#include <map>
#include <stdexcept>

#include "support.h"

using namespace characters_test;

namespace {

using Flat = std::vector<int>;

Flat labels(const Irrep& ir) {
  Flat out;
  for (const auto& d : ir.dynkin) {
    out.insert(out.end(), d.begin(), d.end());
    out.push_back(-1);  // separator between factors
  }
  return out;
}

std::map<Flat, std::int64_t> decomposition(SectorSpaces& s, const std::vector<int>& counts) {
  std::map<Flat, std::int64_t> out;
  for (const auto& [ir, m] : s.decompose(counts)) out[labels(ir)] += m;
  return out;
}

void branching_of_primitives() {
  // Spin(9) to {3, 6}: 9 = (3,1) + (1,6); 16 = (2,4) + (2,4bar).
  {
    const std::vector<GroupFactor> f{fac(GroupType::spin, 9, "spin")};
    SectorSpaces v(f, {letter({part(0, RepKind::vector)}, false)}, {Restriction{0, {3, 6}}});
    CHECK(v.group().size() == 2 && v.group()[0].n == 3 && v.group()[1].n == 6);
    const auto dv = decomposition(v, {1});
    CHECK(dv.size() == 2);
    CHECK((dv.at({2, -1, 0, 0, 0, -1}) == 1));   // (3, 1)
    CHECK((dv.at({0, -1, 1, 0, 0, -1}) == 1));   // (1, 6)
    SectorSpaces s(f, {letter({part(0, RepKind::spinor)}, false)}, {Restriction{0, {3, 6}}});
    const auto ds = decomposition(s, {1});
    CHECK(ds.size() == 2);
    CHECK((ds.at({1, -1, 0, 0, 1, -1}) == 1));   // (2, 4)
    CHECK((ds.at({1, -1, 0, 1, 0, -1}) == 1));   // (2, 4bar)
  }
  // Spin(9) to {8, 1}: 9 = 8_v + 1; 16 = 8_s + 8_c.
  {
    const std::vector<GroupFactor> f{fac(GroupType::spin, 9, "spin")};
    SectorSpaces v(f, {letter({part(0, RepKind::vector)}, false)}, {Restriction{0, {8, 1}}});
    CHECK(v.group().size() == 2 && v.group()[0].n == 8 && v.group()[1].n == 1);
    const auto dv = decomposition(v, {1});
    CHECK(dv.size() == 2);
    CHECK((dv.at({1, 0, 0, 0, -1, -1}) == 1));
    CHECK((dv.at({0, 0, 0, 0, -1, -1}) == 1));
    SectorSpaces s(f, {letter({part(0, RepKind::spinor)}, false)}, {Restriction{0, {8, 1}}});
    const auto ds = decomposition(s, {1});
    CHECK(ds.size() == 2);
    CHECK((ds.at({0, 0, 0, 1, -1, -1}) == 1));
    CHECK((ds.at({0, 0, 1, 0, -1, -1}) == 1));
  }
  // Spin(9) to {2, 7}: 9 = 2 + 7, with the rotation charge of the plane +-1.
  {
    const std::vector<GroupFactor> f{fac(GroupType::spin, 9, "spin")};
    SectorSpaces v(f, {letter({part(0, RepKind::vector)}, false)}, {Restriction{0, {2, 7}}});
    const auto dec = v.decompose({1});
    CHECK(dec.size() == 3);  // charge -1, charge +1 (trivial for Spin(7)), and charge 0 with the 7
    for (const auto& [ir, m] : dec) {
      CHECK(m == 1);
      CHECK(ir.charge[0].size() == 1 && ir.charge[1].empty());
    }
  }
  // Spin(4) to {2, 2} and {1, 3}... : the vector 4 = 2 + 2.
  {
    SectorSpaces v({fac(GroupType::spin, 4)}, {letter({part(0, RepKind::vector)}, false)}, {Restriction{0, {2, 2}}});
    CHECK(v.group().size() == 2);
    CHECK(v.decompose({1}).size() == 4);
  }
  // SO(d) factors restrict the same way.
  {
    SectorSpaces v({fac(GroupType::so, 7)}, {letter({part(0, RepKind::vector)}, false)}, {Restriction{0, {3, 4}}});
    CHECK(v.group()[0].type == GroupType::so && v.group()[0].n == 3 && v.group()[1].n == 4);
    const auto dv = decomposition(v, {1});
    CHECK(dv.size() == 2);
  }
}

// The restricted sector against the same sector built from the blocks' own letters: Sym^n of the vector of
// Spin(9) under Spin(3) x Spin(6) is the sum over i + j = n of Sym^i(3) (x) Sym^j(6), and the spinor 16 under
// SU(2) x SU(4) is (2,4) + (2,4bar), so Lambda^n of it is a sum of products of exterior powers.
void branching_of_sectors() {
  const auto relabel = [](const Irrep& ir) {  // (Spin(3) [a], D_3 [a1, a2, a3]) as (SU(2) [a], SU(4) [a2, a1, a3])
    return Flat{ir.dynkin[0][0], ir.dynkin[1][1], ir.dynkin[1][0], ir.dynkin[1][2]};
  };
  {
    SectorSpaces res({fac(GroupType::spin, 9)}, {letter({part(0, RepKind::vector)}, false)}, {Restriction{0, {3, 6}}});
    SectorSpaces blocks({fac(GroupType::spin, 3), fac(GroupType::spin, 6)},
                        {letter({part(0, RepKind::vector)}, false), letter({part(1, RepKind::vector)}, false)});
    for (int n = 0; n <= 5; ++n) {
      std::map<Flat, std::int64_t> expect;
      for (int i = 0; i <= n; ++i)
        for (const auto& [ir, m] : blocks.decompose({i, n - i})) expect[labels(ir)] += m;
      CHECK(decomposition(res, {n}) == expect);
    }
  }
  {
    SectorSpaces res({fac(GroupType::spin, 9)}, {letter({part(0, RepKind::spinor)}, true)}, {Restriction{0, {3, 6}}});
    SectorSpaces blocks({fac(GroupType::su, 2), fac(GroupType::su, 4)},
                        {letter({part(0, RepKind::fundamental), part(1, RepKind::fundamental)}, true),
                         letter({part(0, RepKind::fundamental), part(1, RepKind::antifundamental)}, true)});
    for (int n = 0; n <= 6; ++n) {
      std::map<Flat, std::int64_t> expect;
      for (int i = 0; i <= n; ++i)
        for (const auto& [ir, m] : blocks.decompose({i, n - i})) expect[Flat{ir.dynkin[0][0], ir.dynkin[1][0], ir.dynkin[1][1], ir.dynkin[1][2]}] += m;
      std::map<Flat, std::int64_t> got;
      for (const auto& [ir, m] : res.decompose({n})) got[relabel(ir)] += m;
      CHECK(got == expect);
    }
  }
  {
    SectorSpaces res({fac(GroupType::spin, 9)}, {letter({part(0, RepKind::vector)}, false)}, {Restriction{0, {8, 1}}});
    SectorSpaces blocks({fac(GroupType::spin, 8), fac(GroupType::spin, 1)},
                        {letter({part(0, RepKind::vector)}, false), letter({part(1, RepKind::vector)}, false)});
    for (int n = 0; n <= 5; ++n) {
      std::map<Flat, std::int64_t> expect;
      for (int i = 0; i <= n; ++i)
        for (const auto& [ir, m] : blocks.decompose({i, n - i})) expect[labels(ir)] += m;
      CHECK(decomposition(res, {n}) == expect);
    }
  }
  {
    SectorSpaces res({fac(GroupType::spin, 9)}, {letter({part(0, RepKind::spinor)}, true)}, {Restriction{0, {8, 1}}});
    SectorSpaces blocks({fac(GroupType::spin, 8)},
                        {letter({part(0, RepKind::spinor_plus)}, true), letter({part(0, RepKind::spinor_minus)}, true)});
    for (int n = 0; n <= 6; ++n) {
      std::map<Flat, std::int64_t> expect;
      for (int i = 0; i <= n; ++i)
        for (const auto& [ir, m] : blocks.decompose({i, n - i})) expect[Flat{ir.dynkin[0][0], ir.dynkin[0][1], ir.dynkin[0][2], ir.dynkin[0][3], -1, -1}] += m;
      CHECK(decomposition(res, {n}) == expect);
    }
  }
}

// Counts under a subgroup are never below the counts under the group; the dimensions add up under the subgroup.
void subgroup_counts() {
  const std::vector<GroupFactor> f{fac(GroupType::spin, 9, "spin"), fac(GroupType::su, 2, "gauge")};
  const std::vector<LetterRep> l{letter({part(0, RepKind::vector), part(1, RepKind::adjoint)}, false),
                                 letter({part(0, RepKind::spinor), part(1, RepKind::adjoint)}, true)};
  SectorSpaces whole(f, l);
  const std::vector<std::vector<int>> blocks_list{{9}, {3, 6}, {8, 1}, {2, 7}, {4, 5}, {1, 8}, {5, 4}, {2, 2, 5}, {2, 2, 2, 3}, {1, 2, 2, 4}};
  std::vector<std::vector<int>> counts;
  all_counts(2, 5, 5, counts);
  for (const auto& blocks : blocks_list) {
    SectorSpaces sub(f, l, {Restriction{0, blocks}});
    CHECK(sub.group().size() == blocks.size() + 1);
    for (std::size_t i = 0; i < blocks.size(); ++i) CHECK(sub.group()[i].n == blocks[i]);
    CHECK(sub.group().back().type == GroupType::su);
    for (const auto& c : counts) {
      CHECK(sub.invariants(c) >= whole.invariants(c));
      if (blocks.size() == 1) CHECK(sub.invariants(c) == whole.invariants(c));
    }
    // Dimensions add up under the subgroup too.
    for (const auto& c : std::vector<std::vector<int>>{{2, 1}, {1, 2}, {3, 0}, {0, 3}}) {
      std::int64_t total = 0;
      for (const auto& [ir, m] : sub.decompose(c)) {
        std::int64_t dim = 1;
        for (std::size_t k = 0; k < sub.group().size(); ++k) dim *= irrep_dimension(sub.group()[k], ir.dynkin[k]);
        total += m * dim;
      }
      CHECK(total == sector_dimension(f, l, c));
    }
  }
  // A gauge factor on the other side of the restricted one, and a restriction of an SO factor next to a Spin factor.
  const std::vector<GroupFactor> g{fac(GroupType::su, 3, "gauge"), fac(GroupType::so, 6, "so"), fac(GroupType::spin, 5, "spin")};
  const std::vector<LetterRep> m{letter({part(0, RepKind::adjoint), part(1, RepKind::vector), part(2, RepKind::spinor)}, true),
                                 letter({part(1, RepKind::vector)}, false)};
  SectorSpaces w(g, m);
  SectorSpaces r(g, m, {Restriction{1, {2, 4}}, Restriction{2, {3, 2}}});
  CHECK(r.group().size() == 1 + 2 + 2);
  CHECK(r.group()[0].type == GroupType::su && r.group()[1].type == GroupType::so && r.group()[3].type == GroupType::spin);
  for (const auto& c : std::vector<std::vector<int>>{{1, 2}, {2, 2}, {2, 3}, {3, 0}}) CHECK(r.invariants(c) >= w.invariants(c));
}

void errors() {
  const std::vector<GroupFactor> f{fac(GroupType::spin, 9), fac(GroupType::su, 2)};
  const std::vector<LetterRep> l{letter({part(0, RepKind::vector)}, false)};
  CHECK_THROWS(SectorSpaces(f, l, {Restriction{0, {3, 5}}}), std::invalid_argument);      // does not sum to 9
  CHECK_THROWS(SectorSpaces(f, l, {Restriction{0, {3, 3, 3}}}), std::invalid_argument);   // three odd blocks
  CHECK_THROWS(SectorSpaces(f, l, {Restriction{0, {1, 3, 5}}}), std::invalid_argument);
  CHECK_THROWS(SectorSpaces(f, l, {Restriction{0, {9, 0}}}), std::invalid_argument);      // empty block
  CHECK_THROWS(SectorSpaces(f, l, {Restriction{0, {}}}), std::invalid_argument);
  CHECK_THROWS(SectorSpaces(f, l, {Restriction{1, {1, 1}}}), std::invalid_argument);      // not Spin or SO
  CHECK_THROWS(SectorSpaces(f, l, {Restriction{2, {9}}}), std::invalid_argument);         // missing factor
  CHECK_THROWS(SectorSpaces(f, l, {Restriction{0, {4, 5}}, Restriction{0, {5, 4}}}), std::invalid_argument);
  const std::vector<GroupFactor> even{fac(GroupType::spin, 8)};
  CHECK_THROWS(SectorSpaces(even, {letter({part(0, RepKind::vector)}, false)}, {Restriction{0, {3, 5}}}), std::invalid_argument);
  CHECK_THROWS(SectorSpaces(even, {letter({part(0, RepKind::vector)}, false)}, {Restriction{0, {1, 7}}}), std::invalid_argument);
}

}  // namespace

int main() {
  branching_of_primitives();
  branching_of_sectors();
  subgroup_counts();
  errors();
  return finish("characters_restrictions");
}
