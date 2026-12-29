// Observables taken from their words (model/expand.h, ExpandedOperator::from_words) against their full expansion: for
// every row of tools/required_models.tsv, every observable on the word path has the parity rows and the Hermiticity of
// its component symbol (expand_expression), and every observable off it (an operator, a tensor, a non-Hermitian letter)
// keeps its components. A trace of more than 4 letters is expanded only for small component tables: an 8-letter trace
// has of order 1e8 components at SU(3).
#include <algorithm>
#include <cstdio>
#include <fstream>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "check.h"

using namespace mqm;
using namespace mqm::expand_test;

static const std::string kTools = MQM_TOOLS_DIR;
static const std::string kModels = MQM_MODELS_DIR;

struct Row {
  std::string model, file, set;
};

static std::vector<Row> read_rows() {
  std::vector<Row> rows;
  std::ifstream in(kTools + "/required_models.tsv");
  std::string line;
  bool header = true;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    if (header) {
      header = false;
      continue;
    }
    std::istringstream ss(line);
    Row r;
    std::getline(ss, r.model, '\t');
    std::getline(ss, r.file, '\t');
    std::getline(ss, r.set, '\t');
    rows.push_back(r);
  }
  return rows;
}

// A symbol's parity rows: per monomial, each letter's count modulo 2 (model/check.cpp, observable_parities).
static std::vector<std::vector<int>> rows_of(const algebra::ComponentTable& t, const algebra::Symbol& s) {
  std::set<std::vector<int>> rows;
  for (const auto& [m, coefficient] : s.terms()) {
    (void)coefficient;
    std::vector<int> r(t.letters().size(), 0);
    for (const auto& [c, e] : m.bosons) r[static_cast<std::size_t>(t.letter_of(c))] ^= static_cast<int>(e & 1U);
    for (const std::uint32_t c : m.fermions) r[static_cast<std::size_t>(t.letter_of(c))] ^= 1;
    rows.insert(std::move(r));
  }
  return std::vector<std::vector<int>>(rows.begin(), rows.end());
}

// The letters of an observable's longest trace word.
static std::size_t longest_word(const model::Observable& o) {
  std::size_t n = 0;
  for (const model::Term& t : o.body.terms)
    for (const model::Factor& f : t.factors)
      if (f.product) n = std::max(n, f.product->factors.size());
  return n;
}

int main() {
  int on_words = 0, compared = 0;
  for (const Row& r : read_rows()) {
    const model::Model parsed = model::load_model(kModels + "/" + r.file + ".model", r.file);
    const model::ExpandedModel e = model::expand(parsed, model::Settings::parse(r.set), 1);
    const algebra::WeylAlgebra W(e.components, 1);
    CHECK(e.observables.size() == parsed.observables.size());
    for (std::size_t i = 0; i < e.observables.size() && i < parsed.observables.size(); ++i) {
      const model::ExpandedOperator& o = e.observables[i];
      if (!o.from_words) {
        CHECK(!o.components.empty() && o.parity_rows.empty());   // off the word path: expanded as before
        continue;
      }
      ++on_words;
      CHECK(o.components.empty());
      if (longest_word(parsed.observables[i]) > 4 && e.components.size() > 150) {
        std::printf("%s %s: %s from its words (%zu parity rows), too large to expand here\n", r.model.c_str(), r.set.c_str(),
                    o.name.c_str(), o.parity_rows.size());
        continue;
      }
      const algebra::Symbol full = model::expand_expression(parsed, e, parsed.observables[i].body, {});
      CHECK(!full.is_zero());
      CHECK(rows_of(e.components, full) == o.parity_rows);
      CHECK(W.dagger(full) == full);
      ++compared;
      std::printf("%s %s: %s from its words: %zu parity rows and Hermitian, as its %zu-term expansion\n", r.model.c_str(),
                  r.set.c_str(), o.name.c_str(), o.parity_rows.size(), full.terms().size());
    }
  }
  CHECK(on_words > 0 && compared > 0);
  std::printf("%d observables on the word path, %d compared with their expansion\n", on_words, compared);
  return finish("expand_words");
}
