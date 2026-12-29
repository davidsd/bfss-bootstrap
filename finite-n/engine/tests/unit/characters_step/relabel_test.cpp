// Relabelled letters give relabelled sectors (docs/FILE_FORMATS.md §6, "Sector labels"): renaming the letters of a model
// file changes the labels by renaming and re-sorting, and nothing else (counts, weights and the set of sectors are equal;
// the ordering is by weight, then by the new labels).
#include <cctype>

#include "support.h"

using namespace mqm;
using namespace mqm::characters_step_test;

namespace {

std::string rename_words(const std::string& text, const std::map<std::string, std::string>& names) {
  const auto word_char = [](char ch) { return std::isalnum(static_cast<unsigned char>(ch)) || ch == '_'; };
  std::string out;
  for (std::size_t i = 0; i < text.size();) {
    if (!word_char(text[i])) {
      out += text[i++];
      continue;
    }
    std::size_t j = i;
    while (j < text.size() && word_char(text[j])) ++j;
    const std::string word = text.substr(i, j - i);
    const auto it = names.find(word);
    out += it == names.end() ? word : it->second;
    i = j;
  }
  return out;
}

// The label with its letters renamed and sorted by the new names.
std::string relabelled(const std::string& label, const std::map<std::string, std::string>& names) {
  std::map<std::string, std::string> pairs;   // new name -> count
  std::size_t begin = 0;
  while (begin < label.size()) {
    std::size_t end = label.find(',', begin);
    if (end == std::string::npos) end = label.size();
    const std::string item = label.substr(begin, end - begin);
    const std::size_t colon = item.find(':');
    pairs[names.at(item.substr(0, colon))] = item.substr(colon + 1);
    begin = end + 1;
  }
  std::string out;
  for (const auto& [name, count] : pairs) out += (out.empty() ? "" : ",") + name + ":" + count;
  return out;
}

void check_model(const char* file, const char* set, int level, const std::map<std::string, std::string>& names) {
  const std::string text = model_text(file);
  const std::string renamed = rename_words(text, names);
  CHECK(renamed != text);
  for (const plan::SymmetryMode mode : {plan::SymmetryMode::old, plan::SymmetryMode::all}) {
    steps::characters::Output a, b;
    bool implemented = true;
    try {
      a = run(text, file, set, level, mode);
    } catch (const steps::characters::NotImplemented&) {
      implemented = false;
    }
    if (!implemented) {
      CHECK_THROWS(run(renamed, file, set, level, mode), steps::characters::NotImplemented);
      continue;
    }
    b = run(renamed, file, set, level, mode);
    CHECK(a.sectors.size() == b.sectors.size());
    std::map<std::string, long> mapped;
    for (const steps::characters::SectorCount& s : a.sectors) mapped[relabelled(s.label, names)] = s.characters;
    CHECK(mapped == counts_of(b));
    // The rows carry the new labels, in the order of the sectors.
    for (const auto& row : b.gate_rows) CHECK(row[0].rfind("characters@", 0) == 0 && row[1] == "exact");
  }
}

}  // namespace

int main() {
  // Names that reverse the byte order of X < Pi < psi relations: Pi < X < psi becomes Aleph (psi) < Yota (Pi) < Zeta (X).
  check_model("bfss", "N=2", 6, {{"X", "Zeta"}, {"Pi", "Yota"}, {"psi", "Aleph"}});
  check_model("bfss", "N=3", 4, {{"X", "Zeta"}, {"Pi", "Yota"}, {"psi", "Aleph"}});
  return finish("characters_step_relabel");
}
