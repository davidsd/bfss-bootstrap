// The whole program entry point (docs/FILE_FORMATS.md §6): exit codes for the commands that do not need the model layer.
#include <cstdio>
#include <string>
#include <vector>

#include "cli/args.h"
#include "testing.h"

using namespace mqm;

namespace {

int run(std::vector<std::string> arguments) {
  std::vector<char*> argv;
  std::string program = "mqm";
  argv.push_back(program.data());
  for (std::string& a : arguments) argv.push_back(a.data());
  std::fflush(stderr);
  return cli::run(static_cast<int>(argv.size()), argv.data());
}

}  // namespace

int main() {
  // Steps 3 to 8 are not implemented: exit code 3.
  for (int step = 3; step <= 8; ++step)
    CHECK_EQ(run({"gate", "--step", std::to_string(step), "--model", "m", "--level", "4", "--threads", "1", "--symmetries", "old",
                  "--store", "s", "--certificates", "c", "--out", "o.tsv"}),
             3);
  // Not a usage error, not a failure.
  CHECK_EQ(run({"gate", "--step", "0", "--model", "m", "--out", "o"}), cli::kUsageError);
  CHECK_EQ(run({"gate", "--step", "9", "--model", "m", "--out", "o"}), cli::kUsageError);
  CHECK_EQ(run({"gate", "--step", "2", "--model", "m", "--out", "o", "--wat", "1"}), cli::kUsageError);
  CHECK_EQ(run({"gate", "--step", "2", "--model", "m", "--out", "o", "--version", "check=two"}), 1);
  CHECK_EQ(run({"run", "--steps", "gram", "--model", "m", "--level", "4", "--threads", "1", "--store", "s"}), 3);
  CHECK_EQ(run({"run", "--steps", "keys,rows", "--model", "m"}), 3);
  CHECK_EQ(run({}), cli::kUsageError);
  CHECK_EQ(run({"nosuch"}), cli::kUsageError);
  CHECK_EQ(run({"versions"}), 0);
  CHECK_EQ(run({"help"}), 0);
  return testing::finish("cli_run");
}
