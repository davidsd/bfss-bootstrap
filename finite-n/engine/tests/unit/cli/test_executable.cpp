// The program mqm as built (docs/FILE_FORMATS.md §6): its exit codes and the lines of `mqm versions`, through the shell.
#include <sys/wait.h>

#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <string>

#include "testing.h"

namespace fs = std::filesystem;

namespace {

fs::path work;
std::string program;

// Runs the program with the arguments, standard output to out.txt and standard error to err.txt; returns the exit code.
int run(const std::string& arguments) {
  const std::string command = "'" + program + "' " + arguments + " > '" + (work / "out.txt").string() + "' 2> '" +
                              (work / "err.txt").string() + "'";
  const int status = std::system(command.c_str());
  return WIFEXITED(status) ? WEXITSTATUS(status) : -1;
}

std::string output() {
  std::ifstream in(work / "out.txt");
  return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 3) return 2;
  work = testing::fresh_directory(argc, argv);
  program = argv[2];

  CHECK_EQ(run("versions"), 0);
  CHECK_EQ(output(), std::string("check\tone\tdefault\nplan\tone\tdefault\ncharacters\tone\tdefault\n"));
  for (int step = 3; step <= 8; ++step) {
    CHECK_EQ(run("gate --step " + std::to_string(step) + " --model m --level 4 --threads 1 --symmetries old --store '" +
                 (work / "store").string() + "' --certificates c --out '" + (work / "o.tsv").string() + "'"),
             3);
  }
  CHECK_EQ(run("gate --step 2 --model m --out o --unknown-option 1"), 2);
  CHECK_EQ(run("gate --step 9 --model m --out o"), 2);
  CHECK_EQ(run("run --steps solve --model m"), 3);
  CHECK_EQ(run(""), 2);
  CHECK_EQ(run("help"), 0);
  return testing::finish("cli_executable");
}
