// ComponentTable: numbering, conjugates, bracket symmetry and rejections (src/algebra/components.h).
#include <cstdint>
#include <stdexcept>
#include <vector>

#include "check.h"
#include "fixtures.h"

using namespace algebra_test;

namespace {

void numbering() {
  // A: 2 x 3 slots, B: no slots, C: 3, a fermion.
  ComponentTable t({letter("A", false, false, 1, 0, {2, 3}), letter("B", false, false, -1, 1, {}),
                    letter("C", true, false, 1, 2, {3})});
  CHECK(t.size() == 10);
  CHECK(t.letters().size() == 3);
  CHECK(t.letters()[0].first == 0 && t.letters()[0].count == 6);
  CHECK(t.letters()[1].first == 6 && t.letters()[1].count == 1);
  CHECK(t.letters()[2].first == 7 && t.letters()[2].count == 3);
  // Row-major over the slots, the last slot fastest.
  CHECK(t.component(0, {0, 0}) == 0);
  CHECK(t.component(0, {0, 2}) == 2);
  CHECK(t.component(0, {1, 0}) == 3);
  CHECK(t.component(0, {1, 2}) == 5);
  CHECK(t.component(1, {}) == 6);
  CHECK(t.component(2, {2}) == 9);
  for (std::uint32_t c = 0; c < t.size(); ++c) {
    const int l = t.letter_of(c);
    CHECK(t.component(l, t.index_of(c)) == c);
  }
  CHECK(t.index_of(5) == (std::vector<int>{1, 2}));
  CHECK(t.index_of(6).empty());
  CHECK(t.letter_of(0) == 0 && t.letter_of(5) == 0 && t.letter_of(6) == 1 && t.letter_of(9) == 2);
  CHECK(!t.fermion(0) && !t.fermion(6) && t.fermion(7) && t.fermion(9));
  CHECK(t.dagger_sign(2) == 1 && t.dagger_sign(6) == -1 && t.dagger_sign(8) == 1);
  CHECK(t.describe(5) == "A[2,3]");
  CHECK(t.describe(0) == "A[1,1]");
  CHECK(t.describe(6) == "B");
  CHECK(t.describe(8) == "C[2]");
  // Out of range.
  CHECK_THROWS(t.component(-1, {}), std::out_of_range);
  CHECK_THROWS(t.component(3, {}), std::out_of_range);
  CHECK_THROWS(t.component(0, {1}), std::out_of_range);
  CHECK_THROWS(t.component(0, {1, 2, 0}), std::out_of_range);
  CHECK_THROWS(t.component(0, {2, 0}), std::out_of_range);
  CHECK_THROWS(t.component(0, {0, -1}), std::out_of_range);
  CHECK_THROWS(t.component(1, {0}), std::out_of_range);
  CHECK_THROWS(t.letter_of(10), std::out_of_range);
  CHECK_THROWS(t.index_of(10), std::out_of_range);
  CHECK_THROWS(t.fermion(10), std::out_of_range);
  CHECK_THROWS(t.describe(10), std::out_of_range);
  CHECK_THROWS(t.bracket_row(10), std::out_of_range);
  CHECK_THROWS(t.bracket(0, 10), std::out_of_range);
  CHECK_THROWS(t.set_bracket(0, 10, QI(1)), std::out_of_range);

  ComponentTable empty;
  CHECK(empty.size() == 0);
  CHECK(empty.letters().empty());
  ComponentTable none(std::vector<LetterInfo>{});
  CHECK(none.size() == 0);
}

void conjugates() {
  Rich r;
  const ComponentTable& t = r.table;
  for (int i = 0; i < 2; ++i) {
    CHECK(t.conjugate(r.Z[i]) == r.Zb[i]);
    CHECK(t.conjugate(r.Zb[i]) == r.Z[i]);
    CHECK(t.conjugate(r.chi[i]) == r.chib[i]);
    CHECK(t.conjugate(r.chib[i]) == r.chi[i]);
    CHECK(t.conjugate(r.X[i]) == r.X[i]);
    CHECK(t.conjugate(r.Pi[i]) == r.Pi[i]);
  }
  for (int i = 0; i < 3; ++i) CHECK(t.conjugate(r.psi[i]) == r.psi[i]);
  CHECK(t.conjugate(r.Y) == r.Y);
  for (std::uint32_t c = 0; c < t.size(); ++c) {
    CHECK(t.conjugate(t.conjugate(c)) == c);
    CHECK(t.fermion(t.conjugate(c)) == t.fermion(c));
    CHECK(t.dagger_sign(t.conjugate(c)) == t.dagger_sign(c));
    CHECK(t.index_of(t.conjugate(c)) == t.index_of(c));
  }
  CHECK(t.dagger_sign(r.Pi[1]) == -1);
  CHECK(t.dagger_sign(r.X[1]) == 1);
  // The complex flag is not checked against the conjugate.
  CHECK_NOTHROW(ComponentTable({letter("W", false, true, 1, 0, {2})}));
  CHECK_NOTHROW(ComponentTable({letter("U", false, false, 1, 1, {2}), letter("V", false, false, 1, 0, {2})}));
}

void brackets() {
  ComponentTable t({letter("X", false, false, 1, 0, {2}), letter("P", false, false, -1, 1, {2}),
                    letter("f", true, false, 1, 2, {3})});
  const std::uint32_t x0 = 0, x1 = 1, p0 = 2, p1 = 3, f0 = 4, f1 = 5, f2 = 6;
  t.set_bracket(x0, p0, QI(1));
  CHECK(t.bracket(x0, p0) == QI(1));
  CHECK(t.bracket(p0, x0) == QI(-1));
  CHECK(t.bracket(x0, p1).is_zero());
  CHECK(t.bracket(x1, x0).is_zero());
  // The same value again, and the other order, are consistent.
  CHECK_NOTHROW(t.set_bracket(x0, p0, QI(1)));
  CHECK_NOTHROW(t.set_bracket(p0, x0, QI(-1)));
  CHECK(t.bracket_row(x0).size() == 1);
  CHECK(t.bracket_row(p0).size() == 1);
  // Contradictions leave the table unchanged.
  CHECK_THROWS(t.set_bracket(p0, x0, QI(1)), std::invalid_argument);
  CHECK_THROWS(t.set_bracket(x0, p0, QI(2)), std::invalid_argument);
  CHECK(t.bracket(x0, p0) == QI(1));
  CHECK(t.bracket(p0, x0) == QI(-1));
  // A boson with itself: only zero.
  CHECK_THROWS(t.set_bracket(x1, x1, QI(1)), std::invalid_argument);
  CHECK_NOTHROW(t.set_bracket(x1, x1, QI(0)));
  CHECK(t.bracket_row(x1).empty());
  // Complex values: antisymmetric for bosons.
  t.set_bracket(x0, x1, q(0, 1, 1, 3));
  CHECK(t.bracket(x1, x0) == q(0, 1, -1, 3));
  // Fermions: symmetric, including a fermion with itself.
  t.set_bracket(f1, f0, q(1, 2));
  CHECK(t.bracket(f0, f1) == q(1, 2));
  CHECK(t.bracket(f1, f0) == q(1, 2));
  CHECK_THROWS(t.set_bracket(f0, f1, q(-1, 2)), std::invalid_argument);
  t.set_bracket(f2, f2, QI(1));
  CHECK(t.bracket(f2, f2) == QI(1));
  CHECK(t.bracket_row(f2).size() == 1);
  CHECK_THROWS(t.set_bracket(f2, f2, QI(2)), std::invalid_argument);
  // Bosons and fermions never pair, whatever the value.
  CHECK_THROWS(t.set_bracket(x0, f0, QI(1)), std::invalid_argument);
  CHECK_THROWS(t.set_bracket(f0, p1, QI(1)), std::invalid_argument);
  CHECK_THROWS(t.set_bracket(f0, p1, QI(0)), std::invalid_argument);
  // Zero values are checked against a set value and stored nowhere.
  CHECK_NOTHROW(t.set_bracket(x1, p1, QI(0)));
  CHECK(t.bracket_row(x1).size() == 1);   // only [x1, x0}
  CHECK(t.bracket(x1, p1).is_zero());
  CHECK_THROWS(t.set_bracket(x0, p0, QI(0)), std::invalid_argument);
  CHECK_THROWS(t.set_bracket(p0, x0, QI(0)), std::invalid_argument);
  // Rows are sorted by the second component and hold only nonzero values.
  t.set_bracket(x1, p1, QI(1));
  t.set_bracket(x0, p1, q(2, 3));
  const auto& row = t.bracket_row(x0);
  CHECK(row.size() == 3);
  for (std::size_t k = 1; k < row.size(); ++k) CHECK(row[k - 1].first < row[k].first);
  for (const auto& e : row) CHECK(!e.second.is_zero());
  CHECK(row[0].first == x1 && row[1].first == p0 && row[2].first == p1);
  // Symmetry over the whole table.
  for (std::uint32_t a = 0; a < t.size(); ++a) {
    for (std::uint32_t b = 0; b < t.size(); ++b) {
      const QI ab = t.bracket(a, b), ba = t.bracket(b, a);
      CHECK(t.fermion(a) && t.fermion(b) ? ab == ba : ab == -ba);
    }
  }
}

void rejections() {
  // Conjugate index out of range; a real letter must name itself.
  CHECK_THROWS(ComponentTable({letter("X", false, false, 1, -1, {2})}), std::invalid_argument);
  CHECK_THROWS(ComponentTable({letter("X", false, false, 1, 1, {2})}), std::invalid_argument);
  CHECK_THROWS(ComponentTable({letter("X", false, false, 1, 0, {2}), letter("Y", false, false, 1, 5, {2})}),
               std::invalid_argument);
  // Not mutual.
  CHECK_THROWS(ComponentTable({letter("A", false, true, 1, 1, {2}), letter("B", false, true, 1, 2, {2}),
                               letter("C", false, true, 1, 0, {2})}),
               std::invalid_argument);
  CHECK_THROWS(ComponentTable({letter("A", false, true, 1, 1, {2}), letter("B", false, true, 1, 1, {2})}),
               std::invalid_argument);
  // Statistics, dimensions or dagger signs of a pair differ.
  CHECK_THROWS(ComponentTable({letter("A", false, true, 1, 1, {2}), letter("B", true, true, 1, 0, {2})}),
               std::invalid_argument);
  CHECK_THROWS(ComponentTable({letter("A", false, true, 1, 1, {2}), letter("B", false, true, 1, 0, {3})}),
               std::invalid_argument);
  CHECK_THROWS(ComponentTable({letter("A", false, true, 1, 1, {2, 3}), letter("B", false, true, 1, 0, {3, 2})}),
               std::invalid_argument);
  CHECK_THROWS(ComponentTable({letter("A", false, true, 1, 1, {2}), letter("B", false, true, -1, 0, {2})}),
               std::invalid_argument);
  // Dagger sign not +1 or -1.
  CHECK_THROWS(ComponentTable({letter("A", false, false, 0, 0, {2})}), std::invalid_argument);
  CHECK_THROWS(ComponentTable({letter("A", false, false, 2, 0, {2})}), std::invalid_argument);
  CHECK_THROWS(ComponentTable({letter("A", false, false, -2, 0, {2})}), std::invalid_argument);
  // Dimensions below 1.
  CHECK_THROWS(ComponentTable({letter("A", false, false, 1, 0, {2, 0})}), std::invalid_argument);
  CHECK_THROWS(ComponentTable({letter("A", false, false, 1, 0, {-3})}), std::invalid_argument);
  // 2^32 or more components, in one letter or in total (rejected before anything is allocated).
  CHECK_THROWS(ComponentTable({letter("A", false, false, 1, 0, {65536, 65536})}), std::invalid_argument);
  CHECK_THROWS(ComponentTable({letter("A", false, false, 1, 0, {65536, 32768}),
                               letter("B", false, false, 1, 1, {65536, 32768})}),
               std::invalid_argument);
  // Accepted: a complex pair that agrees in everything.
  CHECK_NOTHROW(ComponentTable({letter("A", true, true, -1, 1, {2, 3}), letter("B", true, true, -1, 0, {2, 3})}));
}

}  // namespace

int main() {
  numbering();
  conjugates();
  brackets();
  rejections();
  return finish("algebra_components");
}
