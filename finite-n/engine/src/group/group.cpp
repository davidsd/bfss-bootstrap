// Group factors and representation kinds (docs/DESIGN.md §2, §4, §5; docs/MODEL_FORMAT.md §3).
#include "group/group.h"

#include <climits>
#include <stdexcept>
#include <string>

namespace mqm::group {

namespace {

// The rank argument must be positive for every factor except U(1), whose n is not used.
void require_positive_rank(const GroupFactor& g) {
  if (g.type != GroupType::u1 && g.n < 1) {
    throw std::invalid_argument("group: " + display_name(g) + " needs a positive integer argument");
  }
}

// Real dimension of the minimal real Clifford module of Spin(d), gamma matrices squaring to +1:
// 1, 2, 4, 8, 8, 16, 16, 16 for d = 1..8, then 16 times the value for d - 8 (Bott periodicity).
int minimal_real_module_dimension(int d) {
  static constexpr int base[9] = {0, 1, 2, 4, 8, 8, 16, 16, 16};
  int factor = 1;
  while (d > 8) {
    if (factor > INT_MAX / 16 / 16) throw std::invalid_argument("group: spinor of Spin(d) too large for d = " + std::to_string(d));
    factor *= 16;
    d -= 8;
  }
  return factor * base[d];
}

// The number of linearly independent real antisymmetric matrices commuting with every gamma matrix of that module.
// The commutant of the minimal real module of Cl(d, 0) is R, C or H by d mod 8 (R for 0, 1, 2; C for 3, 7; H for 4,
// 5, 6); its antisymmetric part is spanned by the imaginary units: 0, 1 or 3 of them.
int commutant_dimension(int d) {
  static constexpr int by_residue[8] = {0, 0, 0, 1, 3, 3, 3, 1};
  return by_residue[d % 8];
}

int checked_square(int n) {
  if (n > 46340) throw std::invalid_argument("group: rank too large");
  return n * n;
}

}  // namespace

int lie_algebra_dimension(const GroupFactor& g) {
  require_positive_rank(g);
  switch (g.type) {
    case GroupType::spin:
    case GroupType::so:
      return (checked_square(g.n) - g.n) / 2;
    case GroupType::su:
      return checked_square(g.n) - 1;
    case GroupType::u:
      return checked_square(g.n);
    case GroupType::sp:
      if (g.n > 23170) throw std::invalid_argument("group: rank too large");
      return g.n * (2 * g.n + 1);
    case GroupType::u1:
      return 1;
  }
  throw std::invalid_argument("group: unknown group type");
}

int dimension(const GroupFactor& g, RepKind kind) {
  require_positive_rank(g);
  const auto missing = [&]() -> int {
    static constexpr const char* kinds[] = {"vector",          "spinor", "spinor+",  "spinor-", "adjoint", "fundamental",
                                            "antifundamental", "charge", "commutant"};
    throw std::invalid_argument("group: " + display_name(g) + " has no " + kinds[static_cast<int>(kind)] +
                                " representation");
  };
  switch (kind) {
    case RepKind::vector:
      if (g.type == GroupType::spin || g.type == GroupType::so) return g.n;
      return missing();
    case RepKind::spinor:
      if (g.type == GroupType::spin) return minimal_real_module_dimension(g.n);
      return missing();
    case RepKind::spinor_plus:
    case RepKind::spinor_minus:
      if (g.type == GroupType::spin && g.n % 4 == 0) return minimal_real_module_dimension(g.n) / 2;
      return missing();
    case RepKind::adjoint:
      return lie_algebra_dimension(g);
    case RepKind::fundamental:
    case RepKind::antifundamental:
      switch (g.type) {
        case GroupType::su:
        case GroupType::u:
        case GroupType::so:
          return g.n;
        case GroupType::sp:
          return 2 * g.n;
        default:
          return missing();
      }
    case RepKind::charge:
      if (g.type == GroupType::u1) return 1;
      return missing();
    case RepKind::commutant:
      if (g.type == GroupType::spin) return commutant_dimension(g.n);
      return missing();
  }
  return missing();
}

std::string display_name(const GroupFactor& g) {
  const std::string arg = "(" + std::to_string(g.n) + ")";
  switch (g.type) {
    case GroupType::spin:
      return "Spin" + arg;
    case GroupType::so:
      return "SO" + arg;
    case GroupType::su:
      return "SU" + arg;
    case GroupType::u:
      return "U" + arg;
    case GroupType::sp:
      return "Sp" + arg;
    case GroupType::u1:
      return "U(1)";
  }
  return "?";
}

}  // namespace mqm::group
