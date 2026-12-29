// Every model of tools/required_models.tsv at its settings passes all four checks; the copy broken by
// tools/mutate_model.awk fails its closure; the copy relabelled by tools/relabel_model.awk gives the same rows.
//
// Usage: check_models_test                  every row of the table
//        check_models_test FILE SETTINGS    one model only (FILE without .model), with its report
#include <cstdlib>
#include <sstream>

#include "check.h"

using namespace mqm;
using namespace mqm::check_test;

namespace {

struct Row {
  std::string model, file, set;
};

std::vector<Row> read_rows() {
  std::vector<Row> rows;
  std::istringstream in(read_file(kTools + "/required_models.tsv"));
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

void one_row(const Row& row, int seed) {
  const std::string label = row.model + " (" + row.file + ", " + row.set + ")";
  const std::string path = kModels + "/" + row.file + ".model";
  const model::CheckReport base = run(read_file(path), row.file, row.set);
  CHECK(all_pass(base, label));
  std::printf("%s: %s", label.c_str(), rows_text(base).c_str());
  // The negative control of the gate.
  const std::string mutated = kScratch + "/mutated_" + row.model + ".model";
  CHECK(std::system(("awk -f '" + kTools + "/mutate_model.awk' '" + path + "' > '" + mutated + "' 2> /dev/null").c_str()) == 0);
  const model::CheckReport broken = run(read_file(mutated), row.file, row.set);
  CHECK(!broken.closure_verified());
  CHECK(!broken.passed());
  // The relabelled copy.
  const std::string relabelled = kScratch + "/relabelled_" + row.model + ".model";
  CHECK(std::system(("LC_ALL=C awk -f '" + kTools + "/relabel_model.awk' -v seed=" + std::to_string(seed) +
                     " -v mapfile=/dev/null '" + path + "' > '" + relabelled + "'").c_str()) == 0);
  const model::CheckReport again = run(read_file(relabelled), row.file, row.set);
  CHECK(again.gate_rows() == base.gate_rows());
  CHECK(again.audit.declared_dimension == base.audit.declared_dimension);
  CHECK(again.audit.upper_bound == base.audit.upper_bound);
}

}  // namespace

int main(int argc, char** argv) {
  if (argc == 3) {
    const model::CheckReport r = run(model_text(argv[1]), argv[1], argv[2]);
    std::printf("%s%s", rows_text(r).c_str(), r.text().c_str());
    return r.passed() ? 0 : 4;
  }
  const std::vector<Row> rows = read_rows();
  CHECK(!rows.empty());
  int seed = 12345;
  for (const Row& row : rows) one_row(row, seed++);
  return finish("check_models");
}
