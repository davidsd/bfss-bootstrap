#pragma once
// The operator census of a plan, shared by the units benches and tests: every letter content of weight <= the level,
// decomposed into irreducible representations of the census group (group::SectorSpaces::decompose), grouped by irrep:
// per irrep, the contents where it occurs with their multiplicities.
#include <cstdint>
#include <functional>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "group/characters.h"
#include "plan/open_content.h"
#include "plan/plan.h"
#include "plan/units.h"

namespace mqm::units_test {

// the engine's census (plan/units.h operator_census), under the names the tests use
using IrrepCensus = plan::IrrepCensus;
inline std::string irrep_key(const group::Irrep& x) { return plan::irrep_key(x); }
inline std::map<std::string, IrrepCensus> census(const plan::Plan& pl) { return plan::operator_census(pl); }

}  // namespace mqm::units_test

namespace mqm::units_test {

// The joint eigenspace's dimension in content n: mult(lambda, V_n) mult(lambda, R), plus mult(lambda-bar, V_n)
// mult(lambda-bar, R) for a complex lambda (the Casimirs cannot tell the two apart).
inline std::int64_t expected(group::SectorSpaces& spaces, const plan::OpenContent& R, const group::Irrep& bar,
                             const std::vector<int>& counts, std::int64_t mult) {
  std::int64_t e = mult * R.multiplicity;
  if (R.conjugate_multiplicity) e += spaces.multiplicity(counts, bar) * R.conjugate_multiplicity;
  return e;
}

}  // namespace mqm::units_test
