// plan::read_sectors: the later steps' reading of the sectors from the rows payload's `coordinates` section. For each
// case, the rows step runs, the reading is rebuilt modulo three primes, and the Hamiltonian's Weyl symbol (an invariant
// operator) is read into key coordinates at each: the coordinates must reconstruct as the same rationals (stable under
// the third prime) and be nonzero; the reading's key count must equal the rows step's.
#include <cstdio>
#include <cstdlib>
#include <map>

#include "exact/multimodular.h"
#include "model/parse.h"
#include "plan/moments.h"
#include "plan/operators.h"
#include "plan/payload.h"
#include "plan/symmetries.h"
#include "steps/keys/keys_step.h"
#include "steps/rows/rows_step.h"
#include "support.h"

using namespace mqm;
using namespace mqm::characters_step_test;

namespace {

int failed_cases = 0;

void reading(const char* file, const char* set, int level) {
  const steps::plan::Output p = plan_of(model_text(file), file, set, level, plan::SymmetryMode::all);
  const steps::characters::Output c = characters_of(p.payload);
  steps::keys::Input ki;
  ki.plan_payload = p.payload;
  ki.characters_payload = c.payload;
  ki.threads = 4;
  const steps::keys::Output k = steps::keys::run(ki);
  steps::rows::Input ri;
  ri.model_name = file;
  ri.model_text = model_text(file);
  ri.settings = model::Settings::parse(set);
  ri.plan_payload = p.payload;
  ri.keys_payload = k.payload;
  ri.threads = 4;
  const steps::rows::Output r = steps::rows::run(ri);
  const plan::Plan pl = plan::decode(p.payload);
  const plan::KeysRecord rec = plan::read_keys(k.payload, pl);
  const std::string coords = plan::get_section(r.payload, "coordinates", "moments_test");
  const model::Model m = model::parse_model(model_text(file), file, file);
  const model::ExpandedModel ex = model::expand(m, model::Settings::parse(set));
  const std::vector<plan::SymmetryAction> actions = plan::nonscalar_actions(m, ex, pl);
  // H = H0 + i H1 (rational coefficients; a mass-deformed H has both parts): each part reconstructs as rationals
  std::map<std::int64_t, std::vector<std::uint64_t>> residues[2];  // per part: key -> residue per prime
  std::vector<std::uint64_t> primes;
  std::uint64_t below = 0;
  std::int64_t keys = -1;
  for (int round = 0; round < 3; ++round) {
    const modp::Fp f = round == 0 ? modp::make_field() : modp::make_field(below);
    below = f.p;
    const plan::SectorReading S = plan::read_sectors(f, pl, rec, coords, actions, 4);
    keys = S.offset.empty() ? 0 : S.offset.back() + S.reduced.back();
    const std::vector<plan::CompiledTerm> h =
        plan::weyl_expand(f, m, ex, pl, plan::compile_operator(f, m, ex, pl, m.hamiltonian));
    for (int part = 0; part < 2; ++part) {
      std::vector<plan::CompiledTerm> hp;
      for (plan::CompiledTerm t : h) {
        const exact::Rational v = part == 0 ? t.coefficient.re() : t.coefficient.im();
        if (v.is_zero()) continue;
        t.coefficient = exact::QI(v);
        hp.push_back(std::move(t));
      }
      for (auto& [key, rs] : residues[part]) rs.push_back(0);
      for (const auto& [key, v] : plan::evaluate_terms(f, S, hp)) {
        auto& rs = residues[part][key];
        rs.resize(primes.size() + 1, 0);
        rs.back() = v;
      }
    }
    primes.push_back(f.p);
  }
  bool stable = true;
  for (int part = 0; part < 2; ++part) {
    if (residues[part].empty()) continue;
    exact::Multimodular mm(residues[part].size());
    for (std::size_t q = 0; q < primes.size(); ++q) {
      std::vector<std::uint64_t> v;
      for (const auto& [key, rs] : residues[part]) v.push_back(q < rs.size() ? rs[q] : 0);
      mm.add(primes[q], v);
    }
    stable = stable && mm.stable();
  }
  const bool ok = keys == r.keys && !residues[0].empty() && stable;
  std::printf("%s %s L%d: %lld keys (rows %lld), H on %zu keys, %s\n", file, set, level, static_cast<long long>(keys),
              static_cast<long long>(r.keys), residues[0].size() + residues[1].size(), ok ? "stable rationals" : "FAILED");
  if (!ok) ++failed_cases;
}

}  // namespace

int main() {
  reading("bfss", "N=2", 6);
  reading("bfss", "N=3", 6);                       // C-even keys (a twisted symmetry), dual coordinates
  if (failed_cases) std::fprintf(stderr, "moments_test: %d cases failed\n", failed_cases);
  return failed_cases ? EXIT_FAILURE : EXIT_SUCCESS;
}
