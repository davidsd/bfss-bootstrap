// Unit tests for group::lie_algebra_dimension, group::dimension and group::display_name.
#include <stdexcept>
#include <string>

#include "check.h"
#include "group/group.h"

using mqm::group::dimension;
using mqm::group::display_name;
using mqm::group::GroupFactor;
using mqm::group::GroupType;
using mqm::group::lie_algebra_dimension;
using mqm::group::RepKind;
using mqm::group::Role;

namespace {

GroupFactor make(GroupType t, int n, Role role = Role::global) { return GroupFactor{"g", t, n, role}; }

const RepKind kAllKinds[] = {RepKind::vector,      RepKind::spinor,          RepKind::spinor_plus,
                             RepKind::spinor_minus, RepKind::adjoint,        RepKind::fundamental,
                             RepKind::antifundamental, RepKind::charge,      RepKind::commutant};

void lie_dimensions() {
  for (int n = 1; n <= 20; ++n) {
    CHECK(lie_algebra_dimension(make(GroupType::spin, n)) == n * (n - 1) / 2);
    CHECK(lie_algebra_dimension(make(GroupType::so, n)) == n * (n - 1) / 2);
    CHECK(lie_algebra_dimension(make(GroupType::su, n)) == n * n - 1);
    CHECK(lie_algebra_dimension(make(GroupType::u, n)) == n * n);
    CHECK(lie_algebra_dimension(make(GroupType::sp, n)) == n * (2 * n + 1));
  }
  CHECK(lie_algebra_dimension(make(GroupType::spin, 9)) == 36);
  CHECK(lie_algebra_dimension(make(GroupType::su, 2)) == 3);
  CHECK(lie_algebra_dimension(make(GroupType::su, 3)) == 8);
  CHECK(lie_algebra_dimension(make(GroupType::u, 1)) == 1);
  CHECK(lie_algebra_dimension(make(GroupType::sp, 1)) == 3);   // Sp(1) = SU(2)
  CHECK(lie_algebra_dimension(make(GroupType::sp, 2)) == 10);  // Sp(2) = Spin(5)
  CHECK(lie_algebra_dimension(make(GroupType::u1, 0)) == 1);
  // The isomorphisms of docs/DESIGN.md §4.2, at the level of dimensions.
  CHECK(lie_algebra_dimension(make(GroupType::spin, 3)) == lie_algebra_dimension(make(GroupType::su, 2)));
  CHECK(lie_algebra_dimension(make(GroupType::spin, 4)) == 2 * lie_algebra_dimension(make(GroupType::su, 2)));
  CHECK(lie_algebra_dimension(make(GroupType::spin, 5)) == lie_algebra_dimension(make(GroupType::sp, 2)));
  CHECK(lie_algebra_dimension(make(GroupType::spin, 6)) == lie_algebra_dimension(make(GroupType::su, 4)));
  // Invalid ranks.
  CHECK_THROWS(lie_algebra_dimension(make(GroupType::su, 0)), std::invalid_argument);
  CHECK_THROWS(lie_algebra_dimension(make(GroupType::spin, -1)), std::invalid_argument);
}

void representation_dimensions() {
  // The minimal real Clifford module: 1, 2, 4, 8, 8, 16, 16, 16, 16 for d = 1..9, then 16 times that of d - 8.
  const int spinor[] = {0, 1, 2, 4, 8, 8, 16, 16, 16, 16, 32, 64, 128, 128, 256, 256, 256, 256};
  // Commutant (antisymmetric part of R, C or H by d mod 8): 0, 0, 1, 3, 3, 3, 1, 0, 0 for d = 1..9, periodic.
  const int commutant[] = {0, 0, 0, 1, 3, 3, 3, 1, 0, 0, 0, 1, 3, 3, 3, 1, 0, 0};
  for (int d = 1; d <= 17; ++d) {
    const GroupFactor g = make(GroupType::spin, d);
    CHECK(dimension(g, RepKind::vector) == d);
    CHECK(dimension(g, RepKind::spinor) == spinor[d]);
    CHECK(dimension(g, RepKind::adjoint) == d * (d - 1) / 2);
    CHECK(dimension(g, RepKind::commutant) == commutant[d]);
    if (d % 4 == 0) {
      CHECK(dimension(g, RepKind::spinor_plus) == spinor[d] / 2);
      CHECK(dimension(g, RepKind::spinor_minus) == spinor[d] / 2);
    } else {
      CHECK_THROWS(dimension(g, RepKind::spinor_plus), std::invalid_argument);
      CHECK_THROWS(dimension(g, RepKind::spinor_minus), std::invalid_argument);
    }
    CHECK_THROWS(dimension(g, RepKind::fundamental), std::invalid_argument);
    CHECK_THROWS(dimension(g, RepKind::antifundamental), std::invalid_argument);
    CHECK_THROWS(dimension(g, RepKind::charge), std::invalid_argument);
  }
  // Bott periodicity well beyond 16.
  CHECK(dimension(make(GroupType::spin, 25), RepKind::spinor) == 16 * 16 * 16);
  for (int n = 1; n <= 8; ++n) {
    const GroupFactor so = make(GroupType::so, n);
    CHECK(dimension(so, RepKind::vector) == n);
    CHECK(dimension(so, RepKind::fundamental) == n);
    CHECK(dimension(so, RepKind::antifundamental) == n);
    CHECK(dimension(so, RepKind::adjoint) == n * (n - 1) / 2);
    CHECK_THROWS(dimension(so, RepKind::spinor), std::invalid_argument);
    CHECK_THROWS(dimension(so, RepKind::commutant), std::invalid_argument);
    CHECK_THROWS(dimension(so, RepKind::charge), std::invalid_argument);
    for (GroupType t : {GroupType::su, GroupType::u}) {
      const GroupFactor g = make(t, n, Role::gauge);
      CHECK(dimension(g, RepKind::fundamental) == n);
      CHECK(dimension(g, RepKind::antifundamental) == n);
      CHECK(dimension(g, RepKind::adjoint) == (t == GroupType::su ? n * n - 1 : n * n));
      CHECK_THROWS(dimension(g, RepKind::vector), std::invalid_argument);
      CHECK_THROWS(dimension(g, RepKind::spinor), std::invalid_argument);
      CHECK_THROWS(dimension(g, RepKind::charge), std::invalid_argument);
      CHECK_THROWS(dimension(g, RepKind::commutant), std::invalid_argument);
    }
    const GroupFactor sp = make(GroupType::sp, n);
    CHECK(dimension(sp, RepKind::fundamental) == 2 * n);
    CHECK(dimension(sp, RepKind::antifundamental) == 2 * n);
    CHECK(dimension(sp, RepKind::adjoint) == n * (2 * n + 1));
    CHECK_THROWS(dimension(sp, RepKind::vector), std::invalid_argument);
    CHECK_THROWS(dimension(sp, RepKind::spinor), std::invalid_argument);
  }
  CHECK(dimension(make(GroupType::sp, 1), RepKind::fundamental) == 2);
  CHECK(dimension(make(GroupType::sp, 2), RepKind::fundamental) == 4);
  CHECK(dimension(make(GroupType::sp, 2), RepKind::adjoint) == 10);
  const GroupFactor u1 = make(GroupType::u1, 0, Role::flavour);
  CHECK(dimension(u1, RepKind::charge) == 1);
  CHECK(dimension(u1, RepKind::adjoint) == 1);
  for (RepKind k : {RepKind::vector, RepKind::spinor, RepKind::spinor_plus, RepKind::spinor_minus, RepKind::fundamental,
                    RepKind::antifundamental, RepKind::commutant}) {
    CHECK_THROWS(dimension(u1, k), std::invalid_argument);
  }
  // Every kind of every group has a nonnegative dimension or throws std::invalid_argument, never anything else.
  for (GroupType t : {GroupType::spin, GroupType::so, GroupType::su, GroupType::u, GroupType::sp, GroupType::u1}) {
    for (RepKind k : kAllKinds) {
      bool ok = true;
      try {
        ok = dimension(make(t, 4), k) >= 0;
      } catch (const std::invalid_argument&) {
      } catch (...) {
        ok = false;
      }
      CHECK(ok);
    }
  }
  CHECK_THROWS(dimension(make(GroupType::su, 0), RepKind::fundamental), std::invalid_argument);
  CHECK_THROWS(dimension(make(GroupType::spin, 0), RepKind::spinor), std::invalid_argument);
}

void names() {
  CHECK(display_name(make(GroupType::spin, 9)) == "Spin(9)");
  CHECK(display_name(make(GroupType::so, 3)) == "SO(3)");
  CHECK(display_name(make(GroupType::su, 3)) == "SU(3)");
  CHECK(display_name(make(GroupType::u, 2)) == "U(2)");
  CHECK(display_name(make(GroupType::sp, 2)) == "Sp(2)");
  CHECK(display_name(make(GroupType::u1, 0)) == "U(1)");
}

}  // namespace

int main() {
  lie_dimensions();
  representation_dimensions();
  names();
  return group_test::finish("group_dimensions");
}
