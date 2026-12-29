#pragma once
// The model-file parser (docs/MODEL_FORMAT.md).
#include <stdexcept>
#include <string>
#include <string_view>

#include "model/ast.h"

namespace mqm::model {

// A malformed or inconsistent model file, with the place of the first problem.
class ModelError : public std::runtime_error {
 public:
  ModelError(std::string file, Location at, const std::string& message);
  const std::string& file() const noexcept { return file_; }
  const Location& at() const noexcept { return at_; }

 private:
  std::string file_;
  Location at_;
};

// Parses and validates a model file (docs/MODEL_FORMAT.md §2-§10). Validation covers everything that does not need
// parameter values: syntax; distinct names (§2); every name resolved after the whole file is read; every repeated index
// contracting two slots of the same representation (or a representation and its conjugate), every single index an open
// index of its operator (§4); letter, bracket, operator-role, closure and symmetry references; conjugate pairs. Throws
// ModelError at the first problem.
// expected_name: the `model` statement must give it. It is the file's base name without ".model" for files of
// models/, or the --model name when the gate supplies a file with --model-file (docs/FILE_FORMATS.md §6).
Model parse_model(std::string_view text, const std::string& file, const std::string& expected_name);
// Reads the file, then parse_model.
Model load_model(const std::string& path, const std::string& expected_name);

}  // namespace mqm::model
