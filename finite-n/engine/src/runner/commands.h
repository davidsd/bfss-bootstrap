#pragma once
// The program's commands (docs/FILE_FORMATS.md §6): mqm gate, mqm run and mqm versions. The runner registers every
// step version and calls the steps; src/cli/ only parses the command line into these options.
#include <filesystem>
#include <string>
#include <utility>
#include <vector>

namespace mqm::runner {

// Exit codes (docs/FILE_FORMATS.md §6).
inline constexpr int kDone = 0;
inline constexpr int kFailure = 1;
inline constexpr int kNotImplemented = 3;
inline constexpr int kCheckFailed = 4;

struct CommonOptions {
  std::string model;                    // --model: the name of a model file of models/
  std::filesystem::path model_file;     // --model-file: the file to read instead (empty: models/<model>.model)
  std::string set;                      // --set key=value,...
  int level = 0;                        // --level
  int threads = 1;                      // --threads
  std::string symmetries = "old";       // --symmetries old|all
  std::filesystem::path store;          // --store
  std::vector<std::pair<std::string, std::string>> versions;   // --version step=name,...
};

struct GateOptions : CommonOptions {
  int step = 0;                         // --step S (1..8)
  std::filesystem::path certificates;   // --certificates DIR
  std::filesystem::path out;            // --out FILE: the table "quantity kind value"
  std::filesystem::path points;         // --points FILE (steps 6-8)
};

struct RunOptions : CommonOptions {
  std::vector<std::string> steps;       // --steps a,b,...: run these engine steps, recomputing their outputs
  std::string through;                  // --through name: run every engine step up to name
};

// Builds every step up to options.step into the store and writes the table (docs/FILE_FORMATS.md §6). Step 1 writes the
// four rows of model::CheckReport::gate_rows and returns kCheckFailed when any of them fails or the model file is
// malformed (the reason goes to standard error). Steps not yet implemented return kNotImplemented.
int gate_command(const GateOptions& options);

// docs/FILE_FORMATS.md §6, mqm run. Engine steps not yet implemented return kNotImplemented.
int run_command(const RunOptions& options);

// Prints one line per registered step version, "step<TAB>version<TAB>default|other", in the order of the engine steps
// (docs/FILE_FORMATS.md §6). The gate reads it to know which steps exist and which versions to judge.
int versions_command();

}  // namespace mqm::runner
