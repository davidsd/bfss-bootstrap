#pragma once
// The check step, version "one" (docs/DESIGN.md §7: model file -> certified model, symmetry audit).
//
// A step is a pure function of its inputs. It includes only the library layers (docs/DESIGN.md §3.2); the runner
// stores its output and writes its record (§3.3).
#include <cstddef>
#include <string>
#include <vector>

#include "model/check.h"
#include "model/expand.h"

namespace mqm::steps::check {

inline constexpr const char* kStep = "check";
inline constexpr const char* kVersion = "one";

struct Input {
  std::string model_name;   // the --model name; the model statement must give it
  std::string model_text;   // the model file's bytes
  model::Settings settings;
  int threads = 1;
};

struct Output {
  model::CheckReport report;
  std::vector<std::byte> payload;   // docs/FILE_FORMATS.md §11.1
};

// Parses the model (a malformed file throws model::ModelError), runs model::check_model, and encodes the payload. The
// payload depends only on the inputs: never on the thread count, the time or the machine.
Output run(const Input& in);

}  // namespace mqm::steps::check
