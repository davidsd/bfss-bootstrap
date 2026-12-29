// The engine digest (docs/FILE_FORMATS.md §3): the SHA-256 of the sorted list of the files of src/ and their contents,
// recomputed here independently of the CMake script that built it into the program.
#include <algorithm>
#include <fstream>
#include <iterator>
#include <string>
#include <vector>

#include "exact/sha256.h"
#include "runner/store.h"
#include "testing.h"

using namespace mqm;
namespace fs = std::filesystem;

namespace {

bool hidden(const fs::path& relative) {
  for (const fs::path& part : relative)
    if (!part.string().empty() && part.string()[0] == '.') return true;
  return false;
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 3) return 2;
  const fs::path src = argv[2];

  std::vector<std::string> names;
  for (const auto& entry : fs::recursive_directory_iterator(src)) {
    if (!entry.is_regular_file()) continue;
    const fs::path relative = fs::relative(entry.path(), src);
    if (hidden(relative)) continue;
    names.push_back(relative.generic_string());
  }
  std::sort(names.begin(), names.end());
  CHECK(names.size() > 10);

  std::string manifest;
  for (const std::string& name : names) {
    std::ifstream in(src / name, std::ios::binary);
    const std::string content((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    manifest += name + "\t" + exact::sha256(content).hex() + "\n";
  }
  const exact::Digest expected = exact::sha256(manifest);
  const exact::Digest actual = runner::engine_digest();
  CHECK_EQ(actual.hex(), expected.hex());
  CHECK_EQ(actual.hex().size(), 64u);
  CHECK(actual == runner::engine_digest());
  CHECK(!(actual == exact::Digest{}));
  return testing::finish("runner_engine_digest");
}
