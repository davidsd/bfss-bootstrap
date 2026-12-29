// Unit tests of SectorSpaces: known invariant counts, decompositions against binomial dimensions, the joint-torus
// reference, the isomorphisms of docs/DESIGN.md §4.2, exactness beyond 64 bits, independence of call order and thread.
#include <functional>
#include <map>
#include <stdexcept>
#include <thread>

#include "support.h"

using namespace characters_test;

namespace {

// The multiplicities of V_n times the dimensions of the irreducible representations add up to the dimension of V_n,
// and every reported irreducible representation has a positive multiplicity, in the documented order.
void check_decomposition(const std::vector<GroupFactor>& factors, const std::vector<LetterRep>& letters, SectorSpaces& spaces,
                         const std::vector<int>& counts) {
  const auto dec = spaces.decompose(counts);
  std::int64_t total = 0;
  for (const auto& [irrep, mult] : dec) {
    CHECK(mult > 0);
    std::int64_t dim = 1;
    for (std::size_t f = 0; f < spaces.group().size(); ++f) dim *= irrep_dimension(spaces.group()[f], irrep.dynkin[f]);
    total += mult * dim;
  }
  CHECK(total == sector_dimension(factors, letters, counts));
  for (std::size_t i = 1; i < dec.size(); ++i) {
    const Irrep& a = dec[i - 1].first;
    const Irrep& b = dec[i].first;
    CHECK(a.dynkin < b.dynkin || (a.dynkin == b.dynkin && a.charge < b.charge));
  }
  // invariants() is the multiplicity of the trivial representation, and multiplicity() agrees with decompose().
  std::int64_t trivial = 0;
  const Irrep zero = trivial_irrep(spaces.group());
  for (const auto& [irrep, mult] : dec) {
    if (irrep == zero) trivial = mult;
    CHECK(spaces.multiplicity(counts, irrep) == mult);
  }
  CHECK(spaces.invariants(counts) == trivial);
  CHECK(spaces.multiplicity(counts, zero) == trivial);
}

// The decomposition against the joint-torus reference, for every content with entries at most `max` and total at most
// `total`.
void against_reference(const std::vector<GroupFactor>& factors, const std::vector<LetterRep>& letters, int max, int total) {
  SectorSpaces spaces(factors, letters);
  const Reference ref(factors, letters);
  std::vector<std::vector<int>> all;
  all_counts(letters.size(), max, total, all);
  for (const auto& counts : all) {
    const Character ch = ref.sector(counts);
    const auto dec = spaces.decompose(counts);
    for (const auto& [irrep, mult] : dec) CHECK(ref.multiplicity(ch, irrep) == mult);
    check_decomposition(factors, letters, spaces, counts);
    CHECK(ref.multiplicity(ch, trivial_irrep(spaces.group())) == spaces.invariants(counts));
  }
}

void known_counts() {
  // Sym^n of the SU(2) adjoint: one invariant for even n, none for odd n.
  {
    SectorSpaces s({fac(GroupType::su, 2)}, {letter({part(0, RepKind::adjoint)}, false)});
    for (int n = 0; n <= 14; ++n) CHECK(s.invariants({n}) == (n % 2 == 0 ? 1 : 0));
  }
  // Sym^n of the SU(3) adjoint follows 1/((1-t^2)(1-t^3)).
  {
    SectorSpaces s({fac(GroupType::su, 3)}, {letter({part(0, RepKind::adjoint)}, false)});
    for (int n = 0; n <= 16; ++n) {
      std::int64_t expect = 0;
      for (int a = 0; 2 * a <= n; ++a) expect += (n - 2 * a) % 3 == 0 ? 1 : 0;
      CHECK(s.invariants({n}) == expect);
    }
  }
  // Sym^n of the SU(4) adjoint: partitions of n into parts 2, 3, 4 (the invariants tr X^k).
  {
    SectorSpaces s({fac(GroupType::su, 4)}, {letter({part(0, RepKind::adjoint)}, false)});
    for (int n = 0; n <= 12; ++n) {
      std::int64_t expect = 0;
      for (int a = 0; 2 * a <= n; ++a)
        for (int b = 0; 2 * a + 3 * b <= n; ++b) expect += (n - 2 * a - 3 * b) % 4 == 0 ? 1 : 0;
      CHECK(s.invariants({n}) == expect);
    }
  }
  // Lambda^n of the SU(2) adjoint has one invariant for n = 0 and 3; of the SU(3) adjoint for n = 0, 3, 5, 8
  // (the exterior algebra on the primitive generators of degrees 3 and 5).
  {
    SectorSpaces s2({fac(GroupType::su, 2)}, {letter({part(0, RepKind::adjoint)}, true)});
    for (int n = 0; n <= 4; ++n) CHECK(s2.invariants({n}) == (n == 0 || n == 3 ? 1 : 0));
    SectorSpaces s3({fac(GroupType::su, 3)}, {letter({part(0, RepKind::adjoint)}, true)});
    for (int n = 0; n <= 9; ++n) CHECK(s3.invariants({n}) == (n == 0 || n == 3 || n == 5 || n == 8 ? 1 : 0));
  }
  // Spin(9): Sym^2 of the spinor has one invariant and Lambda^2 of it none; Sym^n of the vector has one invariant for even n.
  {
    SectorSpaces boson({fac(GroupType::spin, 9)}, {letter({part(0, RepKind::spinor)}, false)});
    SectorSpaces fermion({fac(GroupType::spin, 9)}, {letter({part(0, RepKind::spinor)}, true)});
    CHECK(boson.invariants({2}) == 1);
    CHECK(fermion.invariants({2}) == 0);
    SectorSpaces vec({fac(GroupType::spin, 9)}, {letter({part(0, RepKind::vector)}, false)});
    for (int n = 0; n <= 8; ++n) CHECK(vec.invariants({n}) == (n % 2 == 0 ? 1 : 0));
  }
  // The empty sector.
  {
    SectorSpaces s({fac(GroupType::spin, 9), fac(GroupType::su, 3)}, {letter({part(0, RepKind::vector), part(1, RepKind::adjoint)}, false)});
    CHECK(s.invariants({0}) == 1);
    CHECK(s.decompose({0}).size() == 1);
  }
  // A fermion letter with too few components: Lambda^n of a 3-dimensional representation vanishes for n > 3.
  {
    SectorSpaces s({fac(GroupType::su, 2)}, {letter({part(0, RepKind::adjoint)}, true)});
    CHECK(s.decompose({4}).empty());
    CHECK(s.invariants({7}) == 0);
  }
  // A letter that carries no factor: the sector is a trivial space of the dimension of the Sym^n of one component.
  {
    SectorSpaces s({fac(GroupType::su, 2)}, {letter({}, false)});
    CHECK(s.invariants({5}) == 1);
  }
}

void decompositions() {
  {
    const std::vector<GroupFactor> f{fac(GroupType::spin, 9, "spin"), fac(GroupType::su, 2, "gauge")};
    const std::vector<LetterRep> l{letter({part(0, RepKind::vector), part(1, RepKind::adjoint)}, false),
                                   letter({part(0, RepKind::spinor), part(1, RepKind::adjoint)}, true)};
    SectorSpaces s(f, l);
    for (const auto& c : std::vector<std::vector<int>>{{1, 0}, {2, 0}, {0, 2}, {3, 0}, {1, 2}, {0, 3}, {2, 2}, {4, 0}, {1, 1}})
      check_decomposition(f, l, s, c);
  }
  {
    const std::vector<GroupFactor> f{fac(GroupType::spin, 5, "spin"), fac(GroupType::su, 3, "gauge"), fac(GroupType::u1, 0, "u")};
    const std::vector<LetterRep> l{letter({part(0, RepKind::vector), part(1, RepKind::adjoint)}, false),
                                   letter({part(0, RepKind::spinor), part(1, RepKind::fundamental), part(2, RepKind::charge, Rational(1, 2))}, true)};
    SectorSpaces s(f, l);
    for (const auto& c : std::vector<std::vector<int>>{{1, 1}, {2, 1}, {1, 2}, {0, 3}, {2, 2}}) check_decomposition(f, l, s, c);
  }
  {
    const std::vector<GroupFactor> f{fac(GroupType::spin, 10, "spin")};
    const std::vector<LetterRep> l{letter({part(0, RepKind::vector)}, false), letter({part(0, RepKind::spinor)}, true)};
    SectorSpaces s(f, l);
    for (const auto& c : std::vector<std::vector<int>>{{3, 0}, {0, 2}, {1, 2}, {2, 3}}) check_decomposition(f, l, s, c);
  }
}

void against_reference_counts(const std::vector<GroupFactor>& factors, const std::vector<LetterRep>& letters,
                              const std::vector<std::vector<int>>& list) {
  SectorSpaces spaces(factors, letters);
  const Reference ref(factors, letters);
  for (const auto& counts : list) {
    const Character ch = ref.sector(counts);
    for (const auto& [irrep, mult] : spaces.decompose(counts)) CHECK(ref.multiplicity(ch, irrep) == mult);
    check_decomposition(factors, letters, spaces, counts);
    CHECK(ref.multiplicity(ch, trivial_irrep(spaces.group())) == spaces.invariants(counts));
  }
}

void joint_torus_reference() {
  // Larger sectors of the same shape as the speed workload: Spin(9) x SU(2) with a vector-adjoint boson and a
  // spinor-adjoint fermion.
  against_reference_counts({fac(GroupType::spin, 9), fac(GroupType::su, 2)},
                           {letter({part(0, RepKind::vector), part(1, RepKind::adjoint)}, false),
                            letter({part(0, RepKind::spinor), part(1, RepKind::adjoint)}, true)},
                           {{3, 2}, {4, 1}, {2, 3}, {5, 0}});
  // Spin(5) x SU(2): a vector-adjoint boson and a spinor-adjoint fermion.
  against_reference({fac(GroupType::spin, 5), fac(GroupType::su, 2)},
                    {letter({part(0, RepKind::vector), part(1, RepKind::adjoint)}, false),
                     letter({part(0, RepKind::spinor), part(1, RepKind::adjoint)}, true)},
                    3, 4);
  // Spin(3) x U(1): a spinor of charge 1/2 (boson and fermion) and a vector of charge -1.
  against_reference({fac(GroupType::spin, 3), fac(GroupType::u1, 0)},
                    {letter({part(0, RepKind::spinor), part(1, RepKind::charge, Rational(1, 2))}, false),
                     letter({part(0, RepKind::spinor), part(1, RepKind::charge, Rational(1, 3))}, true),
                     letter({part(0, RepKind::vector), part(1, RepKind::charge, Rational(-1))}, false)},
                    3, 4);
  // SU(3) x U(1): fundamental, antifundamental and adjoint letters with charges.
  against_reference({fac(GroupType::su, 3), fac(GroupType::u1, 0)},
                    {letter({part(0, RepKind::fundamental), part(1, RepKind::charge, Rational(1))}, false),
                     letter({part(0, RepKind::antifundamental), part(1, RepKind::charge, Rational(-1))}, false),
                     letter({part(0, RepKind::adjoint)}, true)},
                    3, 4);
  // Spin(9): a vector boson and a spinor fermion.
  against_reference({fac(GroupType::spin, 9)}, {letter({part(0, RepKind::vector)}, false), letter({part(0, RepKind::spinor)}, true)}, 3, 3);
  // Sp(2) x SU(2): fundamental-fundamental boson, adjoint fermion.
  against_reference({fac(GroupType::sp, 2), fac(GroupType::su, 2)},
                    {letter({part(0, RepKind::fundamental), part(1, RepKind::fundamental)}, false),
                     letter({part(0, RepKind::adjoint)}, true)},
                    3, 4);
  // Spin(8): the two halves of the spinor and the vector.
  against_reference({fac(GroupType::spin, 8)},
                    {letter({part(0, RepKind::spinor_plus)}, true), letter({part(0, RepKind::spinor_minus)}, false),
                     letter({part(0, RepKind::vector)}, false)},
                    3, 4);
  // Spin(4) x SU(2): a spinor half and a vector, with the commutant as a flavour space.
  against_reference({fac(GroupType::spin, 4), fac(GroupType::su, 2)},
                    {letter({part(0, RepKind::spinor_plus), part(1, RepKind::fundamental)}, true),
                     letter({part(0, RepKind::vector), part(1, RepKind::adjoint)}, false)},
                    3, 4);
  // U(2) adjoint and a charge letter; SO(5) fundamental; Spin(2) x Spin(3).
  against_reference({fac(GroupType::u, 2), fac(GroupType::so, 5)},
                    {letter({part(0, RepKind::adjoint), part(1, RepKind::fundamental)}, false),
                     letter({part(0, RepKind::fundamental)}, true)},
                    3, 4);
  against_reference({fac(GroupType::spin, 2), fac(GroupType::spin, 3)},
                    {letter({part(0, RepKind::spinor), part(1, RepKind::vector)}, false),
                     letter({part(0, RepKind::vector), part(1, RepKind::spinor)}, true)},
                    3, 4);
  // Spin(6) x SU(3) with a spinor and an adjoint.
  against_reference({fac(GroupType::spin, 6), fac(GroupType::su, 3)},
                    {letter({part(0, RepKind::spinor), part(1, RepKind::adjoint)}, true), letter({part(0, RepKind::vector)}, false)},
                    2, 3);
  // A commutant (flavour) letter of Spin(4).
  against_reference({fac(GroupType::spin, 4), fac(GroupType::su, 2)},
                    {letter({part(0, RepKind::commutant), part(1, RepKind::adjoint)}, false)}, 4, 4);
}

// ---- The isomorphisms of docs/DESIGN.md §4.2 -----------------------------------------------------------------------

using Flat = std::vector<int>;
using Aggregate = std::map<Flat, std::int64_t>;

Flat flatten(const Irrep& ir, const std::function<Flat(const Irrep&)>& relabel) { return relabel(ir); }

// The decomposition of the sum over `counts_list` of the sectors of `spaces`, keyed by the relabelled irreps.
Aggregate aggregate(SectorSpaces& spaces, const std::vector<std::vector<int>>& counts_list, const std::function<Flat(const Irrep&)>& relabel) {
  Aggregate out;
  for (const auto& counts : counts_list) {
    for (const auto& [irrep, m] : spaces.decompose(counts)) out[flatten(irrep, relabel)] += m;
  }
  return out;
}

Flat all_labels(const Irrep& ir) {
  Flat out;
  for (const auto& d : ir.dynkin) out.insert(out.end(), d.begin(), d.end());
  return out;
}

void isomorphisms() {
  // Spin(3) = SU(2): the vector is the adjoint, labels agree. Spin(3) spinor: two copies of the fundamental.
  {
    SectorSpaces so3({fac(GroupType::spin, 3)}, {letter({part(0, RepKind::vector)}, false), letter({part(0, RepKind::spinor)}, true)});
    SectorSpaces su2({fac(GroupType::su, 2)},
                     {letter({part(0, RepKind::adjoint)}, false), letter({part(0, RepKind::fundamental)}, true),
                      letter({part(0, RepKind::fundamental)}, true)});
    for (int a = 0; a <= 5; ++a) {
      for (int b = 0; b <= 4; ++b) {
        std::vector<std::vector<int>> comps;
        for (int i = 0; i <= b; ++i) comps.push_back({a, i, b - i});
        CHECK(aggregate(so3, {{a, b}}, all_labels) == aggregate(su2, comps, all_labels));
        std::int64_t invariants = 0;
        for (const auto& c : comps) invariants += su2.invariants(c);
        CHECK(so3.invariants({a, b}) == invariants);
      }
    }
  }
  // Spin(4) = SU(2) x SU(2): the vector is (2,2); the spinor halves are (2,1) and (1,2), each twice.
  {
    SectorSpaces so4({fac(GroupType::spin, 4)},
                     {letter({part(0, RepKind::vector)}, false), letter({part(0, RepKind::spinor_plus)}, true),
                      letter({part(0, RepKind::spinor_minus)}, false)});
    SectorSpaces su22({fac(GroupType::su, 2, "a"), fac(GroupType::su, 2, "b")},
                      {letter({part(0, RepKind::fundamental), part(1, RepKind::fundamental)}, false),
                       letter({part(0, RepKind::fundamental)}, true), letter({part(0, RepKind::fundamental)}, true),
                       letter({part(1, RepKind::fundamental)}, false), letter({part(1, RepKind::fundamental)}, false)});
    for (int a = 0; a <= 3; ++a) {
      for (int b = 0; b <= 3; ++b) {
        for (int c = 0; c <= 3; ++c) {
          std::vector<std::vector<int>> comps;
          for (int i = 0; i <= b; ++i)
            for (int j = 0; j <= c; ++j) comps.push_back({a, i, b - i, j, c - j});
          CHECK(aggregate(so4, {{a, b, c}}, all_labels) == aggregate(su22, comps, all_labels));
        }
      }
    }
  }
  // Spin(5) = Sp(2): the adjoints agree with the labels of the two nodes exchanged; the spinor is two copies of the
  // fundamental.
  {
    SectorSpaces so5({fac(GroupType::spin, 5)}, {letter({part(0, RepKind::adjoint)}, false), letter({part(0, RepKind::spinor)}, true)});
    SectorSpaces sp2({fac(GroupType::sp, 2)},
                     {letter({part(0, RepKind::adjoint)}, false), letter({part(0, RepKind::fundamental)}, true),
                      letter({part(0, RepKind::fundamental)}, true)});
    const auto swap = [](const Irrep& ir) { return Flat{ir.dynkin[0][1], ir.dynkin[0][0]}; };
    for (int a = 0; a <= 4; ++a) {
      for (int b = 0; b <= 4; ++b) {
        std::vector<std::vector<int>> comps;
        for (int i = 0; i <= b; ++i) comps.push_back({a, i, b - i});
        CHECK(aggregate(so5, {{a, b}}, swap) == aggregate(sp2, comps, all_labels));
      }
    }
  }
  // Spin(6) = SU(4): the adjoints agree (D_3 labels (a1, a2, a3) are SU(4) labels (a2, a1, a3)); the spinor is two
  // copies of the 4 and two of the 4bar.
  {
    SectorSpaces so6({fac(GroupType::spin, 6)}, {letter({part(0, RepKind::adjoint)}, false), letter({part(0, RepKind::spinor)}, true),
                                                 letter({part(0, RepKind::vector)}, false)});
    SectorSpaces su4({fac(GroupType::su, 4)},
                     {letter({part(0, RepKind::adjoint)}, false), letter({part(0, RepKind::fundamental)}, true),
                      letter({part(0, RepKind::fundamental)}, true), letter({part(0, RepKind::antifundamental)}, true),
                      letter({part(0, RepKind::antifundamental)}, true), letter({part(0, RepKind::fundamental)}, false),
                      letter({part(0, RepKind::antifundamental)}, false)});
    const auto relabel = [](const Irrep& ir) { return Flat{ir.dynkin[0][1], ir.dynkin[0][0], ir.dynkin[0][2]}; };
    for (int a = 0; a <= 3; ++a) {
      for (int b = 0; b <= 3; ++b) {
        // The vector (6) is Lambda^2 of the 4: not a primitive of SU(4), so it is left out of the comparison.
        std::vector<std::vector<int>> comps;
        for (int i = 0; i <= b; ++i)
          for (int j = 0; i + j <= b; ++j)
            for (int k = 0; i + j + k <= b; ++k) comps.push_back({a, i, j, k, b - i - j - k, 0, 0});
        CHECK(aggregate(so6, {{a, b, 0}}, relabel) == aggregate(su4, comps, all_labels));
      }
    }
  }
}

// ---- Exactness beyond 64 bits, call order and threads --------------------------------------------------------------

void beyond_64_bits() {
  // Coefficients of 3^40 > 2^63: 40 copies of a space of dimension 3 that Spin(4) leaves alone; the invariants of its
  // Sym^40 number C(42, 2).
  {
    SectorSpaces s({fac(GroupType::spin, 4)}, {letter({part(0, RepKind::commutant)}, false)});
    CHECK(s.invariants({40}) == 41 * 42 / 2);
    CHECK(s.invariants({3}) == 10);  // still right after the exact fallback
  }
  // Sums beyond 128 bits: 40! cycle-type weights on a neutral U(1) letter; Sym^40 of a neutral line is one-dimensional.
  {
    SectorSpaces s({fac(GroupType::u1, 0)}, {letter({part(0, RepKind::charge, Rational(0))}, false)});
    CHECK(s.invariants({40}) == 1);
    CHECK(s.invariants({2}) == 1);
    SectorSpaces c({fac(GroupType::u1, 0)}, {letter({part(0, RepKind::charge, Rational(1))}, false)});
    CHECK(c.invariants({40}) == 0);
  }
}

std::vector<std::int64_t> everything(SectorSpaces& s, const std::vector<std::vector<int>>& counts) {
  std::vector<std::int64_t> out;
  for (const auto& c : counts) out.push_back(s.invariants(c));
  return out;
}

SectorSpaces make_spaces() {
  return SectorSpaces({fac(GroupType::spin, 9, "spin"), fac(GroupType::su, 2, "gauge")},
                      {letter({part(0, RepKind::vector), part(1, RepKind::adjoint)}, false),
                       letter({part(0, RepKind::vector), part(1, RepKind::adjoint)}, false),
                       letter({part(0, RepKind::spinor), part(1, RepKind::adjoint)}, true)});
}

void order_and_threads() {
  std::vector<std::vector<int>> counts;
  all_counts(3, 6, 8, counts);
  SectorSpaces forward = make_spaces();
  const std::vector<std::int64_t> a = everything(forward, counts);
  std::vector<std::vector<int>> reversed(counts.rbegin(), counts.rend());
  SectorSpaces backward = make_spaces();
  std::vector<std::int64_t> b = everything(backward, reversed);
  std::reverse(b.begin(), b.end());
  CHECK(a == b);
  // The same object again, after everything is memoised.
  CHECK(everything(forward, counts) == a);
  // Two objects in two threads.
  std::vector<std::int64_t> t1, t2;
  std::thread th1([&] {
    SectorSpaces s = make_spaces();
    t1 = everything(s, counts);
  });
  std::thread th2([&] {
    SectorSpaces s = make_spaces();
    std::vector<std::vector<int>> rev(counts.rbegin(), counts.rend());
    t2 = everything(s, rev);
    std::reverse(t2.begin(), t2.end());
  });
  th1.join();
  th2.join();
  CHECK(t1 == a && t2 == a);
  // Letters that share their parts share a count: the two vector letters are interchangeable.
  for (const auto& c : counts) {
    if (c.size() == 3) CHECK(forward.invariants({c[0], c[1], c[2]}) == forward.invariants({c[1], c[0], c[2]}));
  }
}

void errors() {
  const std::vector<GroupFactor> f{fac(GroupType::su, 3)};
  CHECK_THROWS(SectorSpaces(f, {letter({part(1, RepKind::adjoint)}, false)}), std::invalid_argument);
  CHECK_THROWS(SectorSpaces(f, {letter({part(0, RepKind::vector)}, false)}), std::invalid_argument);
  CHECK_THROWS(SectorSpaces(f, {letter({part(0, RepKind::adjoint), part(0, RepKind::fundamental)}, false)}), std::invalid_argument);
  CHECK_THROWS(SectorSpaces(f, {letter({part(0, RepKind::spinor)}, false)}), std::invalid_argument);
  SectorSpaces s(f, {letter({part(0, RepKind::adjoint)}, false)});
  CHECK_THROWS(s.invariants({1, 2}), std::invalid_argument);
  CHECK_THROWS(s.invariants({-1}), std::invalid_argument);
  Irrep bad;
  bad.dynkin = {{0}};
  bad.charge = {{}};
  CHECK_THROWS(s.multiplicity({1}, bad), std::invalid_argument);
  CHECK_THROWS(s.multiplicity({1}, Irrep{}), std::invalid_argument);
  CHECK(s.group().size() == 1);
}

}  // namespace

int main() {
  known_counts();
  decompositions();
  joint_torus_reference();
  isomorphisms();
  beyond_64_bits();
  order_and_threads();
  errors();
  return finish("characters_sectors");
}
