#pragma once
// Open contents (docs/GRAM.md §2): the open slots R of a block's operator bases. A block's operators are images P o B of
// candidate networks B on a content's letters plus R, with P the idempotent of the commutant End_G(R) onto the block's
// irreducible representation lambda. R is an open content: open letters of weight 0, each one part of a kind of a plan
// factor (vector, spinor, fundamental, antifundamental, charge) with statistics and a count, so that a bosonic open
// letter of count k is Sym^k of its kind and a fermionic one Lambda^k. It is chosen on characters alone (the
// multiplicities of SectorSpaces over the plan's factors and restrictions, with the open letters as letters): R holds
// lambda's real form exactly once (blocks are real forms, cut out by rational idempotents) and K = dim End_G(R) =
// sum_sigma mult(sigma, R)^2 is smallest. Model-independent.
#include <cstdint>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "group/characters.h"
#include "plan/plan.h"

namespace mqm::plan {

// How an irreducible representation sits over the reals: real (Frobenius-Schur indicator +1), complex (not isomorphic to
// its conjugate) or quaternionic (indicator -1). Its real form U has U x C = lambda, lambda + lambda-bar, or 2 lambda.
enum class RealType { real, complex, quaternionic };

// The conjugate of an irrep of the factors `census` (per factor: -w0 on the Dynkin labels, minus the abelian coordinates).
group::Irrep conjugate(const std::vector<group::GroupFactor>& census, const group::Irrep& lambda);
// lambda's type: complex when lambda != conjugate(lambda), else (-1)^<lambda, 2 rho-vee> per factor, multiplied.
RealType real_type(const std::vector<group::GroupFactor>& census, const group::Irrep& lambda);

// One open letter: a part of one plan factor, its statistics and its count.
struct OpenLetter {
  group::LetterRep::Part part;
  bool fermion = false;
  int count = 1;
};

// The open content of one irrep lambda: its letters, the complex multiplicity of lambda in R (1, or 2 when lambda is
// quaternionic), and K = dim End_G(R).
struct OpenContent {
  std::vector<OpenLetter> letters;
  std::int64_t multiplicity = 1;
  std::int64_t commutant = 1;
  // lambda-bar's multiplicity in R when lambda is complex (0 otherwise): the Casimirs cannot tell lambda-bar from lambda,
  // so the joint eigenspace holds both parts
  std::int64_t conjugate_multiplicity = 0;
};

// The open contents of one plan, searched factor by factor: the contents of each factor's open kinds (both statistics),
// by total count, decomposed once and shared by every irrep asked for. Not thread safe.
class OpenContents {
 public:
  explicit OpenContents(const Plan& plan);
  ~OpenContents();
  OpenContents(OpenContents&&) noexcept;

  // the census group (SectorSpaces::group() of the plan's factors and restrictions)
  const std::vector<group::GroupFactor>& census() const;
  // lambda's open content. Throws std::invalid_argument when no content of a factor's kinds up to 16 open letters holds
  // lambda's part there once (twice when quaternionic), or when lambda's real form needs one R across factors whose parts
  // are of different non-real types (a quaternionic part and a complex or second quaternionic one: not supported yet).
  OpenContent of(const group::Irrep& lambda);
  // contents decomposed so far (work counter)
  std::int64_t contents_decomposed() const;

 private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

}  // namespace mqm::plan
