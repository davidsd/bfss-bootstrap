// The characters step, version "one" (docs/DESIGN.md §5.5, §7, §14 step 2; docs/FILE_FORMATS.md §11.3).
#include "steps/characters/characters_step.h"

#include <algorithm>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <utility>

#include "exact/qi.h"
#include "group/characters.h"
#include "plan/payload.h"
#include "plan/plan.h"

namespace mqm::steps::characters {

namespace {

using mqm::plan::Plan;
using mqm::plan::put_section;
using mqm::plan::PlanSymmetry;
using mqm::plan::SectorAction;

// The sector label of docs/FILE_FORMATS.md §6: letter:count pairs for the nonzero counts, by letter name in byte order.
std::string label_of(const Plan& plan, const std::vector<int>& counts, const std::vector<std::size_t>& by_name) {
  std::string label;
  for (const std::size_t l : by_name) {
    if (counts[l] == 0) continue;
    if (!label.empty()) label += ",";
    label += plan.letters[l].name + ":" + std::to_string(counts[l]);
  }
  return label;
}

struct Enumerator {
  const Plan& plan;
  std::vector<const PlanSymmetry*> scalars, charges;
  const PlanSymmetry* twisted = nullptr;   // the applied charge conjugation acting by no scalar, if any
  std::vector<std::int64_t> twist_sign;    // its scalar next to theta, per letter
  std::vector<std::size_t> by_name;
  group::SectorSpaces& spaces;
  std::vector<SectorCount>& found;
  std::vector<int> counts;

  void visit(const exact::Rational& weight) {
    for (const PlanSymmetry* s : scalars)
      if (!plan.scalar(*s, counts).is_one()) return;
    for (const PlanSymmetry* s : charges) {
      exact::Rational q;
      for (std::size_t l = 0; l < counts.size(); ++l)
        if (counts[l] > 0) q += s->charge[l] * exact::Rational(counts[l]);
      if (!q.is_zero()) return;
    }
    const std::int64_t invariants = spaces.invariants(counts);
    if (invariants <= 0) return;
    SectorCount sector;
    sector.counts = counts;
    sector.label = label_of(plan, counts, by_name);
    sector.weight = weight;
    sector.characters = invariants;
    sector.keys = invariants;
    if (twisted != nullptr) {
      // C is an involution on the invariants: r = r_+ + r_- and tr C = r_+ - r_-
      const std::int64_t trace = spaces.twisted_invariants(counts, twisted->twist, twist_sign);
      if (trace > invariants || trace < -invariants || (invariants + trace) % 2 != 0)
        throw std::runtime_error("characters: the trace " + std::to_string(trace) + " of " + twisted->name + " on sector " +
                                 sector.label + " is impossible for " + std::to_string(invariants) + " invariants");
      sector.trace = trace;
      sector.keys = (invariants + trace) / 2;
      if (sector.keys == 0) return;  // every invariant is odd: the sector's moments vanish
    }
    found.push_back(std::move(sector));
  }

  // Every content with the letters from `letter` on, whose weight stays within the cutoff.
  void descend(std::size_t letter, const exact::Rational& weight) {
    if (letter == counts.size()) {
      visit(weight);
      return;
    }
    exact::Rational w = weight;
    for (int n = 0;; ++n) {
      if (w > plan.max_key_weight) break;
      counts[letter] = n;
      descend(letter + 1, w);
      w += plan.letters[letter].weight;
    }
    counts[letter] = 0;
  }
};

}  // namespace

Output run(const Input& in) {
  const Plan plan = mqm::plan::decode(in.plan_payload);
  // A charge conjugation acting on a sector by no scalar (theta outer on SU(n >= 3)) is counted by its twisted
  // character: the sector's keys are its even invariants. Any other symmetry acting by no scalar is listed with the full
  // count, and the later steps reduce its keys to that symmetry's fixed subspace (plan/symmetries.h).
  for (const mqm::plan::PlanLetter& l : plan.letters)
    if (l.weight.sign() <= 0) throw std::runtime_error("the characters step needs positive letter weights; " + l.name + " has none");

  std::vector<group::LetterRep> reps;
  for (const mqm::plan::PlanLetter& l : plan.letters) reps.push_back(l.rep);
  group::SectorSpaces spaces(plan.factors, std::move(reps), plan.restrictions);

  Output out;
  Enumerator e{plan, {}, {}, nullptr, {}, {}, spaces, out.sectors, std::vector<int>(plan.letters.size(), 0)};
  for (const PlanSymmetry& s : plan.symmetries) {
    if (!s.applied) continue;
    if (s.action == SectorAction::scalar) e.scalars.push_back(&s);
    if (s.action == SectorAction::charge) e.charges.push_back(&s);
    if (s.action == SectorAction::other && !s.twist.empty()) {
      if (e.twisted != nullptr)
        throw NotImplemented("characters: two charge conjugations acting by no scalar (" + e.twisted->name + ", " + s.name +
                             "): their joint fixed space needs the trace of their product");
      e.twisted = &s;
      for (const exact::QI& q : s.factor) {
        if (q == exact::QI(1)) e.twist_sign.push_back(1);
        else if (q == exact::QI(-1)) e.twist_sign.push_back(-1);
        else throw std::runtime_error("characters: " + s.name + " scales a letter by " + q.str() + ", not by +-1");
      }
    }
  }
  e.by_name.resize(plan.letters.size());
  std::iota(e.by_name.begin(), e.by_name.end(), std::size_t{0});
  std::sort(e.by_name.begin(), e.by_name.end(),
            [&](std::size_t a, std::size_t b) { return plan.letters[a].name < plan.letters[b].name; });
  e.descend(0, exact::Rational(0));

  std::sort(out.sectors.begin(), out.sectors.end(), [](const SectorCount& a, const SectorCount& b) {
    if (a.weight != b.weight) return a.weight < b.weight;
    return a.label < b.label;
  });

  std::string sectors = "label\tcounts\tweight\tcharacters\tkeys\n";
  std::string twisted = "label\tcharacters\ttrace\tkeys\n";
  std::string rows = "quantity\tkind\tvalue\n";
  for (const SectorCount& s : out.sectors) {
    std::string counts;
    for (std::size_t l = 0; l < s.counts.size(); ++l) {
      if (l > 0) counts += ',';
      counts += std::to_string(s.counts[l]);
    }
    sectors += s.label + "\t" + counts + "\t" + s.weight.str() + "\t" + std::to_string(s.characters) + "\t" +
               std::to_string(s.keys) + "\n";
    if (e.twisted != nullptr)
      twisted += s.label + "\t" + std::to_string(s.characters) + "\t" + std::to_string(s.trace) + "\t" + std::to_string(s.keys) + "\n";
    rows += "characters@" + s.label + "\texact\t" + std::to_string(s.characters) + "\n";
    out.gate_rows.push_back({"characters@" + s.label, "exact", std::to_string(s.characters)});
  }
  put_section(out.payload, "sectors", sectors);
  if (e.twisted != nullptr) put_section(out.payload, "twisted", twisted);
  put_section(out.payload, "rows", rows);
  return out;
}

}  // namespace mqm::steps::characters
