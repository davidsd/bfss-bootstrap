// The program mqm: runs the command that args.cpp parsed (docs/FILE_FORMATS.md §6).
#include <cstdio>
#include <string>
#include <vector>

#include "cli/args.h"

namespace mqm::cli {

int run(int argc, char** argv) {
  std::vector<std::string> arguments;
  for (int i = 1; i < argc; ++i) arguments.emplace_back(argv[i]);
  std::string error;
  const std::optional<Parsed> parsed = parse_arguments(arguments, error);
  if (!parsed) {
    std::fprintf(stderr, "mqm: %s\n\n%s", error.c_str(), usage().c_str());
    return kUsageError;
  }
  switch (parsed->command) {
    case Command::gate:
      return runner::gate_command(parsed->gate);
    case Command::run:
      return runner::run_command(parsed->run);
    case Command::versions:
      return runner::versions_command();
    case Command::help:
      std::fputs(usage().c_str(), stdout);
      return runner::kDone;
  }
  return runner::kFailure;
}

}  // namespace mqm::cli
