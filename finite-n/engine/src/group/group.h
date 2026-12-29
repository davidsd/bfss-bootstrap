#pragma once
// Group factors and representation kinds (docs/DESIGN.md §2, §4, §5; docs/MODEL_FORMAT.md §3).
// Characters and branching come here at step 2; step 1 needs only the factors, their dimensions and their names.
#include <string>

namespace mqm::group {

// Spin(d), SO(n), SU(n), U(n), Sp(n) and U(1). Sp(n) is the compact symplectic group USp(2n): rank n, defining
// representation of dimension 2n, so Sp(1) = SU(2) and Sp(2) = Spin(5) (docs/DESIGN.md §4.2).
enum class GroupType { spin, so, su, u, sp, u1 };
enum class Role { global, gauge, flavour };
enum class RepKind { vector, spinor, spinor_plus, spinor_minus, adjoint, fundamental, antifundamental, charge, commutant };

struct GroupFactor {
  std::string name;           // as declared, e.g. "spin", "gauge"
  GroupType type = GroupType::u1;
  int n = 0;                  // d of Spin(d); n of SO(n), SU(n), U(n), Sp(n); 0 for U(1)
  Role role = Role::global;
};

// The dimension of the Lie algebra: d(d-1)/2 for Spin(d) and SO(d), n^2-1 for SU(n), n^2 for U(n), n(2n+1) for
// Sp(n), 1 for U(1).
int lie_algebra_dimension(const GroupFactor& g);

// The number of components of a primitive representation, as tensor/basis.h builds it:
//   - vector: d for Spin(d) and SO(d);
//   - spinor: the minimal real Clifford module of Spin(d) (tensor/clifford.h), whose real dimension is
//     1, 2, 4, 8, 8, 16, 16, 16, 16 for d = 1..9 and 16 times that of d - 8 beyond;
//   - spinor_plus, spinor_minus: the two halves of that module under the orientation Gamma^1 ... Gamma^d, which exist as
//     real representations only when d is a multiple of 4 (throws std::invalid_argument otherwise);
//   - adjoint: lie_algebra_dimension;
//   - fundamental, antifundamental: n for SU(n) and U(n), 2n for Sp(n), n for SO(n);
//   - charge: 1 (one complex component);
//   - commutant: the number of commutant matrices of the spinor module of Spin(d) (tensor/clifford.h), an index that
//     labels them (0, 0, 1, 3, 3, 3, 1, 0, 0 for d = 1..9); Spin(d) acts trivially on it.
// Throws std::invalid_argument for a kind the group does not have (a spinor of SU(n), a charge of SU(n), ...).
int dimension(const GroupFactor& g, RepKind kind);

// "Spin(9)", "SU(3)", "U(1)", ... as written in model files.
std::string display_name(const GroupFactor& g);

}  // namespace mqm::group
