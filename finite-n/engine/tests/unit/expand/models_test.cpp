// Every model file of models/ expands at the settings of tools/required_models.tsv, with the number of terms of each
// operator and observable printed. A copy relabelled by tools/relabel_model.awk (new letter names in reverse order,
// statements shuffled) gives the same symbols up to the renaming of the components, so the same term counts.
//
// Usage: expand_models_test                  every row of the table, with the relabelled copies
//        expand_models_test FILE SETTINGS    one model only (FILE without .model), e.g. for timing
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <dirent.h>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "check.h"

using namespace mqm;
using namespace mqm::expand_test;

static const std::string kTools = MQM_TOOLS_DIR;
static const std::string kModels = MQM_MODELS_DIR;
static const std::string kScratch = MQM_SCRATCH_DIR;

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

static double seconds_since(std::chrono::steady_clock::time_point t0) {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

static model::ExpandedModel expand_file(const std::string& path, const std::string& name, const std::string& set,
                                        model::Model& parsed, double& wall) {
  parsed = model::load_model(path, name);
  const auto t0 = std::chrono::steady_clock::now();
  model::ExpandedModel e = model::expand(parsed, model::Settings::parse(set), 1);
  wall = seconds_since(t0);
  return e;
}

static void print(const std::string& label, const model::ExpandedModel& e, double wall) {
  std::printf("%s: %u components, %zu symbolic parameters, expanded in %.3f s wall\n", label.c_str(), e.components.size(),
              e.symbolic.names.size(), wall);
  for (const auto& o : e.operators) {
    std::string dims;
    for (int d : o.open_dims) dims += (dims.empty() ? "" : "x") + std::to_string(d);
    std::printf("  operator   %-24s [%s] %zu components, %zu terms\n", o.name.c_str(), dims.c_str(), o.components.size(),
                count_terms(o));
  }
  for (const auto& o : e.observables) {
    std::printf("  observable %-24s %zu terms\n", o.name.c_str(), count_terms(o));
  }
}

static std::map<std::string, std::string> read_map(const std::string& path) {
  std::map<std::string, std::string> r;
  std::ifstream in(path);
  std::string line;
  while (std::getline(in, line)) {
    const std::size_t tab = line.find('\t');
    if (tab != std::string::npos) r[line.substr(0, tab)] = line.substr(tab + 1);
  }
  return r;
}

// The symbol with every component of a renamed via the letter map into b's numbering.
static Symbol renamed(const Symbol& s, const model::ExpandedModel& a, const model::ExpandedModel& b,
                      const std::map<std::string, std::string>& names) {
  std::vector<std::uint32_t> to(a.components.size());
  const auto& la = a.components.letters();
  const auto& lb = b.components.letters();
  for (const auto& l : la) {
    const std::string target = names.count(l.name) ? names.at(l.name) : l.name;
    for (const auto& m : lb) {
      if (m.name != target) continue;
      for (std::uint32_t k = 0; k < l.count; ++k) to[l.first + k] = m.first + k;
    }
  }
  std::vector<std::pair<Monomial, ParamPoly>> terms;
  for (const auto& [m, c] : s.terms()) {
    Monomial r;
    for (const auto& [x, e] : m.bosons) r.bosons.emplace_back(to[x], e);
    for (std::uint32_t f : m.fermions) r.fermions.push_back(to[f]);
    // The symbolic parameters by name: their order follows the declarations, which the relabelling shuffles.
    ParamPoly p;
    for (const auto& [ex, v] : c.terms()) {
      exact::Exponents e2(b.symbolic.names.size(), 0);
      for (std::size_t k = 0; k < ex.size(); ++k) {
        for (std::size_t j = 0; j < b.symbolic.names.size(); ++j) {
          if (b.symbolic.names[j] == a.symbolic.names[k]) e2[j] = ex[k];
        }
      }
      while (!e2.empty() && e2.back() == 0) e2.pop_back();
      p += ParamPoly::monomial(e2, v);
    }
    terms.emplace_back(r, p);
  }
  return Symbol::from_terms(terms);
}

static void same_up_to_renaming(const model::ExpandedModel& a, const model::ExpandedModel& b,
                                const std::map<std::string, std::string>& names, const std::string& label) {
  CHECK(a.components.size() == b.components.size());
  CHECK(a.operators.size() == b.operators.size());
  CHECK(a.observables.size() == b.observables.size());
  CHECK(std::set<std::string>(a.symbolic.names.begin(), a.symbolic.names.end()) ==
        std::set<std::string>(b.symbolic.names.begin(), b.symbolic.names.end()));
  auto compare = [&](const std::vector<model::ExpandedOperator>& xs, const char* what) {
    for (const auto& x : xs) {
      const model::ExpandedOperator& y = b.op(x.name);
      const bool counts_equal = count_terms(x) == count_terms(y) && x.open_dims == y.open_dims;
      bool symbols_equal = counts_equal && x.components.size() == y.components.size();
      for (std::size_t k = 0; symbols_equal && k < x.components.size(); ++k) {
        symbols_equal = renamed(x.components[k], a, b, names) == y.components[k];
      }
      if (!counts_equal || !symbols_equal) {
        std::fprintf(stderr, "%s: %s %s differs in the relabelled copy (%zu and %zu terms)\n", label.c_str(), what,
                     x.name.c_str(), count_terms(x), count_terms(y));
        ++failures();
      }
    }
  };
  compare(a.operators, "operator");
  compare(a.observables, "observable");
  std::printf("%s: relabelled copy gives the same symbols and term counts\n", label.c_str());
}

static std::vector<std::string> model_files() {
  std::vector<std::string> out;
  if (DIR* d = opendir(kModels.c_str())) {
    while (dirent* e = readdir(d)) {
      const std::string n = e->d_name;
      if (n.size() > 6 && n.substr(n.size() - 6) == ".model") out.push_back(n.substr(0, n.size() - 6));
    }
    closedir(d);
  }
  return out;
}

int main(int argc, char** argv) {
  if (argc == 3) {
    model::Model parsed;
    double wall = 0;
    const model::ExpandedModel e = expand_file(kModels + "/" + argv[1] + ".model", argv[1], argv[2], parsed, wall);
    print(std::string(argv[1]) + " " + argv[2], e, wall);
    return 0;
  }
  const std::vector<Row> rows = read_rows();
  CHECK(!rows.empty());
  std::set<std::string> covered;
  int seed = 11;
  for (const Row& r : rows) {
    covered.insert(r.file);
    const std::string label = r.model + " (" + r.file + ", " + r.set + ")";
    const std::string path = kModels + "/" + r.file + ".model";
    model::Model parsed;
    double wall = 0;
    try {
      const model::ExpandedModel e = expand_file(path, r.file, r.set, parsed, wall);
      print(label, e, wall);
      CHECK(e.operators.size() == parsed.operators.size());
      CHECK(e.observables.size() == parsed.observables.size());
      for (const auto& o : e.operators) CHECK(count_terms(o) > 0);
      // The relabelled copy.
      const std::string out = kScratch + "/relabelled_" + r.model + ".model";
      const std::string map = kScratch + "/relabelled_" + r.model + ".tsv";
      const std::string cmd = "LC_ALL=C awk -f '" + kTools + "/relabel_model.awk' -v seed=" + std::to_string(seed++) +
                              " -v mapfile='" + map + "' '" + path + "' > '" + out + "'";
      CHECK(std::system(cmd.c_str()) == 0);
      const std::map<std::string, std::string> names = read_map(map);
      CHECK(!names.empty());
      model::Model parsed2;
      double wall2 = 0;
      const model::ExpandedModel e2 = expand_file(out, r.file, r.set, parsed2, wall2);
      same_up_to_renaming(e, e2, names, label);
    } catch (const std::exception& ex) {
      std::fprintf(stderr, "%s: %s\n", label.c_str(), ex.what());
      ++failures();
    }
  }
  // bfss also at N = 3: the table must have that row.
  bool bfss3 = false;
  for (const Row& r : rows) bfss3 = bfss3 || (r.file == "bfss" && r.set == "N=3");
  CHECK(bfss3);
  for (const std::string& f : model_files()) {
    if (!covered.count(f)) {
      std::fprintf(stderr, "model file %s.model has no row\n", f.c_str());
      ++failures();
    }
  }
  return finish("expand_models");
}
