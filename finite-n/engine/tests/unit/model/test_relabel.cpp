// A file relabelled by tools/relabel_model.awk parses to the same model up to the renaming; one broken by
// tools/mutate_model.awk still parses.
#include <cstdlib>
#include <fstream>
#include <sstream>

#include "example.h"
#include "rich.h"
#include "test_util.h"

using namespace mqm::model;
using namespace mqm::model::test;

static const std::string kTools = MQM_TOOLS_DIR;
static const std::string kScratch = MQM_SCRATCH_DIR;

static std::string slurp(const std::string& path) {
  std::ifstream in(path);
  std::ostringstream ss;
  ss << in.rdbuf();
  return ss.str();
}

static void write(const std::string& path, const std::string& text) {
  std::ofstream out(path);
  out << text;
}

static Rename read_map(const std::string& path) {
  Rename r;
  std::ifstream in(path);
  std::string line;
  while (std::getline(in, line)) {
    const std::size_t tab = line.find('\t');
    if (tab != std::string::npos) r[line.substr(0, tab)] = line.substr(tab + 1);
  }
  return r;
}

static void relabel_check(const char* text, const std::string& name, int seed) {
  const std::string in = kScratch + "/relabel_in_" + name + ".model";
  const std::string out = kScratch + "/relabel_out_" + name + ".model";
  const std::string map = kScratch + "/relabel_map_" + name + ".tsv";
  write(in, text);
  const std::string cmd = "LC_ALL=C awk -f '" + kTools + "/relabel_model.awk' -v seed=" + std::to_string(seed) + " -v mapfile='" + map +
                          "' '" + in + "' > '" + out + "'";
  CHECK_EQ(std::system(cmd.c_str()), 0);
  const Rename r = read_map(map);
  CHECK(!r.empty());
  const Model a = parse_model(text, in, name);
  const Model b = load_model(out, name);
  CHECK_EQ(dump(a, r), dump(b));
  // a different seed, a different file
  CHECK(slurp(out) != std::string(text));
}

static void mutate_check(const char* text, const std::string& name) {
  const std::string in = kScratch + "/mutate_in_" + name + ".model";
  const std::string out = kScratch + "/mutate_out_" + name + ".model";
  write(in, text);
  const std::string cmd = "awk -f '" + kTools + "/mutate_model.awk' '" + in + "' > '" + out + "' 2> /dev/null";
  CHECK_EQ(std::system(cmd.c_str()), 0);
  const Model a = parse_model(text, in, name);
  const Model b = load_model(out, name);
  // it still parses, and differs from the original
  CHECK(dump(a) != dump(b));
  CHECK_EQ(a.closures.size(), b.closures.size());
}

int main() {
  for (int seed : {1, 2, 17, 12345}) {
    relabel_check(kSu2Example, "bfss_su2", seed);
    relabel_check(kRich, "rich", seed);
  }
  mutate_check(kSu2Example, "bfss_su2");
  mutate_check(kRich, "rich");
  return finish("model_parse_relabel");
}
