#pragma once
// The command line of mqm (docs/FILE_FORMATS.md §6, §11.0): arguments in, the runner's options out. Nothing here runs a
// step.
#include <optional>
#include <string>
#include <vector>

#include "runner/commands.h"

namespace mqm::cli {

inline constexpr int kUsageError = 2;

enum class Command { gate, run, versions, help };

struct Parsed {
  Command command = Command::help;
  runner::GateOptions gate;   // Command::gate
  runner::RunOptions run;     // Command::run
};

// Parses the arguments after the program name. Unknown options, missing or repeated options and malformed values are
// errors: the result is empty and `error` says what is wrong.
std::optional<Parsed> parse_arguments(const std::vector<std::string>& arguments, std::string& error);

// The text printed by `mqm help` and after a usage error.
std::string usage();

// The whole program: parses, runs the command and returns the exit code (docs/FILE_FORMATS.md §6).
int run(int argc, char** argv);

}  // namespace mqm::cli
