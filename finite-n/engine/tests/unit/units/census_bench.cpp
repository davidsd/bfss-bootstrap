// census_bench MODEL SETTINGS LEVEL [all|old]: the operator census of a level (an experiment toward the operator-set
// step): every letter content of weight <= LEVEL, its irreducible representations of the plan's group with their
// multiplicities (group::SectorSpaces::decompose), grouped into blocks by (irrep, the applied scalar symmetries' values
// on the content). Prints the number of blocks, of operators, the largest block and the sum of squared sizes.
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <map>
#include <string>
#include <vector>

#include "group/characters.h"
#include "plan/open_content.h"
#include "plan/plan.h"
#include "support.h"

using namespace mqm;
using namespace mqm::characters_step_test;

int main(int argc, char** argv) {
  if (argc < 4) {
    std::fprintf(stderr, "usage: census_bench MODEL SETTINGS LEVEL [all|old]\n");
    return 2;
  }
  const plan::SymmetryMode mode = argc > 4 && std::string(argv[4]) == "old" ? plan::SymmetryMode::old : plan::SymmetryMode::all;
  const CheckFacts facts = check_facts(model_text(argv[1]), argv[1], argv[2]);  // the check step's, before the timer
  const auto t0 = std::chrono::steady_clock::now();
  const steps::plan::Output p = plan_of(model_text(argv[1]), argv[1], argv[2], std::atoi(argv[3]), mode, 1, "", &facts);
  const plan::Plan pl = plan::decode(p.payload);
  std::vector<group::LetterRep> reps;
  for (const auto& l : pl.letters) reps.push_back(l.rep);
  group::SectorSpaces spaces(pl.factors, reps, pl.restrictions);
  const exact::Rational L(pl.level);
  // block key: the irrep's labels and charges, then the scalar symmetries' values (as text)
  std::map<std::string, std::int64_t> blocks;
  std::map<std::string, group::Irrep> irreps;  // each distinct irrep (its labels and charges as text)
  std::map<std::string, std::vector<std::pair<std::vector<int>, std::int64_t>>> contents_of;  // its contents
  std::int64_t contents = 0;
  std::vector<int> counts(pl.letters.size(), 0);
  const auto visit = [&] {
    ++contents;
    std::string signs;
    for (const auto& s : pl.symmetries)
      // linear symmetries only: an antiunitary makes a moment real or imaginary, it never forces <O_i^dagger O_j> = 0
      if (s.applied && s.action == plan::SectorAction::scalar && s.kind != model::Symmetry::Kind::antiunitary)
        signs += s.name + "=" + pl.scalar(s, counts).str() + ",";
    for (const auto& s : pl.symmetries)  // an applied U(1): its charge on the content (a linear symmetry)
      if (s.applied && s.action == plan::SectorAction::charge) {
        exact::Rational q(0);
        for (std::size_t l = 0; l < counts.size(); ++l) q += s.charge[l] * exact::Rational(counts[l]);
        signs += s.name + "=" + q.str() + ",";
      }
    for (const auto& [irrep, mult] : spaces.decompose(counts)) {
      std::string key;
      for (const auto& d : irrep.dynkin) {
        key += "(";
        for (int x : d) key += std::to_string(x) + " ";
        key += ")";
      }
      for (const auto& c : irrep.charge)
        for (const auto& q : c) key += "q" + q.str();
      irreps.emplace(key, irrep);
      contents_of[key].emplace_back(counts, mult);
      key += " " + signs;
      blocks[key] += mult;
    }
  };
  std::function<void(std::size_t, exact::Rational)> descend = [&](std::size_t letter, exact::Rational w) {
    if (letter == counts.size()) {
      visit();
      return;
    }
    for (int n = 0;; ++n) {
      if (w > L) break;
      counts[letter] = n;
      descend(letter + 1, w);
      w += pl.letters[letter].weight;
    }
    counts[letter] = 0;
  };
  descend(0, exact::Rational(0));
  std::int64_t ops = 0, largest = 0, squares = 0;
  for (const auto& [k, n] : blocks) ops += n, largest = std::max(largest, n), squares += n * n;
  std::printf("%s %s L%s: %lld contents, %zu blocks, %lld operators, largest %lld, sum of squares %lld, %.3f s\n", argv[1],
              argv[2], argv[3], static_cast<long long>(contents), blocks.size(), static_cast<long long>(ops),
              static_cast<long long>(largest), static_cast<long long>(squares),
              std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
  if (std::getenv("MQM_CENSUS_SYMMETRIES"))  // the plan's symmetries: kind, action, applied and why
    for (const auto& s : pl.symmetries)
      std::printf("  symmetry %s: kind %d, action %d, applied %d, twist %zu, %s\n", s.name.c_str(), static_cast<int>(s.kind),
                  static_cast<int>(s.action), s.applied ? 1 : 0, s.twist.size(), s.reason.c_str());
  if (std::getenv("MQM_CENSUS_BLOCKS"))
    for (const auto& [k, n] : blocks) std::printf("  %s: %lld\n", k.c_str(), static_cast<long long>(n));
  if (std::getenv("MQM_CENSUS_OPEN")) {  // every distinct irrep's open content (plan::OpenContents): K and its letters
    const auto t1 = std::chrono::steady_clock::now();
    plan::OpenContents open(pl);
    std::int64_t worst = 0, sum = 0, mult2 = 0;
    std::string worst_irrep, worst_letters;
    for (const auto& [k, ir] : irreps) {
      const plan::OpenContent oc = open.of(ir);
      sum += oc.commutant;
      mult2 += oc.multiplicity == 2;
      std::string letters;
      for (const auto& l : oc.letters)
        letters += pl.factors[static_cast<std::size_t>(l.part.factor)].name + ":" +
                   std::to_string(static_cast<int>(l.part.kind)) + (l.fermion ? "f" : "b") + "x" + std::to_string(l.count) + " ";
      if (std::getenv("MQM_CENSUS_OPEN_ALL"))
        std::printf("  %s: K %lld, mult %lld, %s\n", k.c_str(), static_cast<long long>(oc.commutant),
                    static_cast<long long>(oc.multiplicity), letters.c_str());
      if (oc.commutant > worst) worst = oc.commutant, worst_irrep = k, worst_letters = letters;
    }
    // per (irrep, content): the irreps of R other than lambda (and lambda-bar) that the content also holds; a content
    // with none needs no projection (every candidate lies in lambda's block)
    {
      std::vector<group::LetterRep> open_reps;
      std::int64_t pure = 0, impure = 0, ops_pure = 0, ops_impure = 0;
      std::vector<group::LetterRep> reps;
      for (const auto& l : pl.letters) reps.push_back(l.rep);
      group::SectorSpaces sp(pl.factors, reps, pl.restrictions);
      for (const auto& [k, ir] : irreps) {
        const plan::OpenContent oc = open.of(ir);
        std::vector<group::LetterRep> rr;
        std::vector<int> rc;
        for (const auto& l : oc.letters) {
          group::LetterRep r;
          r.parts = {l.part};
          r.fermion = l.fermion;
          rr.push_back(r);
          rc.push_back(l.count);
        }
        group::SectorSpaces rs(pl.factors, rr, pl.restrictions);
        const auto rdec = rc.empty() ? std::vector<std::pair<group::Irrep, std::int64_t>>{} : rs.decompose(rc);
        const group::Irrep bar = plan::conjugate(open.census(), ir);
        for (const auto& [counts, m] : contents_of[k]) {
          bool clean = true;
          for (const auto& [sigma, mult] : rdec) {
            (void)mult;
            if (sigma == ir || sigma == bar) continue;
            if (sp.multiplicity(counts, sigma) > 0) clean = false;
          }
          (clean ? pure : impure) += 1;
          (clean ? ops_pure : ops_impure) += m;
        }
      }
      std::printf("purity: %lld contents pure (%lld operators), %lld need projection (%lld operators)\n",
                  static_cast<long long>(pure), static_cast<long long>(ops_pure), static_cast<long long>(impure),
                  static_cast<long long>(ops_impure));
    }
    std::printf("open contents: %zu irreps, K max %lld (%s: %s), K sum %lld, %lld quaternionic, %lld contents "
                "decomposed, %.3f s\n", irreps.size(), static_cast<long long>(worst), worst_irrep.c_str(),
                worst_letters.c_str(), static_cast<long long>(sum), static_cast<long long>(mult2),
                static_cast<long long>(open.contents_decomposed()),
                std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count());
  }
  return 0;
}
