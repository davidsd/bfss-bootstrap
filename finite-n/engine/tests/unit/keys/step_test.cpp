// The keys step end to end from model files: plan -> characters -> keys. Every listed sector must reach its character
// count (the family spans and the dense-point certificate holds). No model is special-cased: the cases loop over model
// files and parameters.
#include <chrono>
#include <cstdio>

#include "steps/keys/keys_step.h"
#include "support.h"

using namespace mqm;
using namespace mqm::characters_step_test;

namespace {

void case_of(const char* file, const char* name, const char* set, int level, const char* method = "auto") {
  const auto t0 = std::chrono::steady_clock::now();
  const steps::plan::Output p = plan_of(model_text(file), name, set, level, plan::SymmetryMode::old);
  const steps::characters::Output c = characters_of(p.payload);
  steps::keys::Input in;
  in.plan_payload = p.payload;
  in.characters_payload = c.payload;
  in.method = method;  // `grid` falls back to auto per sector where nothing factors (the unit sector) or a grid stalls
  try {
    const steps::keys::Output k = steps::keys::run(in);
    CHECK(k.sectors.size() == c.sectors.size());
    std::int64_t keys = 0, draws = 0;
    for (std::size_t s = 0; s < k.sectors.size() && s < c.sectors.size(); ++s) {
      CHECK(static_cast<std::int64_t>(k.sectors[s].members.size()) == c.sectors[s].characters);
      keys += static_cast<std::int64_t>(k.sectors[s].members.size());
      draws += k.sectors[s].candidates;
    }
    const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("%s %s L%d %s: %zu sectors, %lld keys, %lld draws, %.3f s wall\n", name, set, level, method, k.sectors.size(),
                static_cast<long long>(keys), static_cast<long long>(draws), wall);
  } catch (const std::exception& e) {
    std::fprintf(stderr, "%s %s L%d: %s\n", name, set, level, e.what());
    CHECK(false);
  }
}

// The graded evaluator selects exactly the members the permutation sum selects (values equal up to one sign per member).
void graded_equals_permutations(const char* file, const char* name, const char* set, int level) {
  const steps::plan::Output p = plan_of(model_text(file), name, set, level, plan::SymmetryMode::old);
  const steps::characters::Output c = characters_of(p.payload);
  steps::keys::Input in;
  in.plan_payload = p.payload;
  in.characters_payload = c.payload;
  in.method = "points";  // the graded evaluator at points against the permutation sum (which reads points only)
  const auto t0 = std::chrono::steady_clock::now();
  const steps::keys::Output g = steps::keys::run(in);
  const auto t1 = std::chrono::steady_clock::now();
  in.permutation_sum = true;
  const steps::keys::Output s = steps::keys::run(in);
  const auto t2 = std::chrono::steady_clock::now();
  CHECK(g.sectors.size() == s.sectors.size());
  for (std::size_t k = 0; k < g.sectors.size() && k < s.sectors.size(); ++k) CHECK(g.sectors[k].members == s.sectors[k].members);
  std::printf("%s %s L%d graded %.3f s, permutation sum %.3f s\n", name, set, level,
              std::chrono::duration<double>(t1 - t0).count(), std::chrono::duration<double>(t2 - t1).count());
}

// SectorBasis: a member's own values have unit coordinates; a combination of members has those coordinates; a vector
// outside the span (one point changed) is refused.
void sector_basis(const char* file, const char* name, const char* set, int level) {
  const steps::plan::Output p = plan_of(model_text(file), name, set, level, plan::SymmetryMode::old);
  const steps::characters::Output c = characters_of(p.payload);
  steps::keys::Input in;
  in.plan_payload = p.payload;
  in.characters_payload = c.payload;
  const steps::keys::Output k = steps::keys::run(in);
  const plan::Plan pl = plan::decode(p.payload);
  // the payload read back (what the later steps see) equals the step's own sectors
  const plan::KeysRecord rec = plan::read_keys(k.payload, pl);
  CHECK(rec.prime == k.prime && rec.seed == in.seed && rec.sectors.size() == k.sectors.size());
  for (std::size_t j = 0; j < rec.sectors.size() && j < k.sectors.size(); ++j)
    CHECK(rec.sectors[j].label == k.sectors[j].label && rec.sectors[j].counts == k.sectors[j].counts &&
          rec.sectors[j].members == k.sectors[j].members && rec.sectors[j].points == k.sectors[j].points);
  for (const auto& s : rec.sectors) {
    const plan::SectorBasis b(pl, s, rec.seed, rec.prime);  // E from the stored values
    const plan::SectorBasis fresh(pl, s, rec.seed);         // E evaluated from the regenerated members
    CHECK(b.rank() == static_cast<int>(s.members.size()));
    for (int j = 0; j < fresh.rank(); ++j) {
      const std::vector<std::uint64_t> c = b.coords(fresh.values(fresh.member_nodes(j)));
      bool unit = true;
      for (int i = 0; i < b.rank(); ++i) unit = unit && c[i] == (i == j ? 1u : 0u);
      CHECK(unit);
    }
    if (b.rank() < 2) continue;
    // coordinates of e_0 + 2 e_1 from the members' values, rebuilt through the public interface
    const std::uint64_t P = b.field().p;
    // member j's own values -> e_j; 3 * member 0 + 5 * member 1 -> (3, 5, 0, ...)
    for (int j = 0; j < b.rank(); ++j) {
      const std::vector<std::uint64_t> c = b.coords(b.values(b.member_nodes(j)));
      bool unit = true;
      for (int i = 0; i < b.rank(); ++i) unit = unit && c[i] == (i == j ? 1u : 0u);
      CHECK(unit);
    }
    {
      const auto v0 = b.values(b.member_nodes(0)), v1 = b.values(b.member_nodes(1));
      std::vector<std::uint64_t> w(v0.size());
      for (std::size_t q = 0; q < w.size(); ++q) w[q] = (3 * v0[q] + 5 * v1[q]) % P;
      const auto c = b.coords(w);
      CHECK(c[0] == 3 && c[1] == 5);
    }
    // a random vector is (almost surely) outside the span when there are more points than members (a sector read at
    // monomial pivots has exactly one per member: every vector is in its span)
    if (s.points <= static_cast<std::int64_t>(s.members.size())) continue;
    std::vector<std::uint64_t> junk(static_cast<std::size_t>(s.points));
    for (std::size_t q = 0; q < junk.size(); ++q) junk[q] = (q * 7919 + 13) % P;
    bool refused = false;
    try { (void)b.coords(junk); } catch (const std::runtime_error&) { refused = true; }
    CHECK(refused);
  }
}

}  // namespace

int main() {
  sector_basis("bfss", "bfss", "N=2", 6);
  sector_basis("ym", "ym", "N=2,d=3", 6);
  // a level whose largest four-spinor sector is read at monomial pivots plus dense points (mixed probes): the payload
  // must carry every probe (a probe count without the points once broke every later step)
  sector_basis("bfss", "bfss", "N=2", 10);
  graded_equals_permutations("bfss", "bfss", "N=2", 6);
  graded_equals_permutations("bfss", "bfss", "N=3", 4);
  case_of("ym", "ym", "N=2,d=3", 4);
  case_of("ym", "ym", "N=3,d=3", 4);
  case_of("bfss", "bfss", "N=2", 4);
  case_of("bfss", "bfss", "N=2", 6);
  case_of("bfss", "bfss", "N=3", 4);
  case_of("bfss", "bfss", "N=2", 6, "grid");
  case_of("bfss", "bfss", "N=3", 6, "grid");
  case_of("ym", "ym", "N=2,d=3", 6, "grid");
  for (const char* n : {"N=4", "N=5"}) case_of("bfss", "bfss", n, 4);
  for (const char* s : {"N=2,d=5", "N=2,d=7", "N=2,d=9", "N=4,d=3"}) case_of("ym", "ym", s, 4);
  case_of("ym", "ym", "N=2,d=3", 6);
  return finish("keys_step");
}
