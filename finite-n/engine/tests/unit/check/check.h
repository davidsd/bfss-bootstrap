#pragma once
// Shared helpers of the tests of the step 1 checks (src/model/check.cpp): checks, model texts, and lookups in a report.
#include <cstdio>
#include <fstream>
#include <iterator>
#include <sstream>
#include <string>
#include <vector>

#include "model/check.h"
#include "model/expand.h"
#include "model/parse.h"

namespace mqm::check_test {

inline int& failures() {
  static int n = 0;
  return n;
}

#define CHECK(cond)                                                                 \
  do {                                                                              \
    if (!(cond)) {                                                                  \
      std::fprintf(stderr, "%s:%d: CHECK failed: %s\n", __FILE__, __LINE__, #cond); \
      ++mqm::check_test::failures();                                                \
    }                                                                               \
  } while (0)

inline int finish(const char* name) {
  if (failures() == 0) {
    std::printf("%s: all checks passed\n", name);
    return 0;
  }
  std::fprintf(stderr, "%s: %d check(s) failed\n", name, failures());
  return 1;
}

inline const std::string kModels = MQM_MODELS_DIR;
inline const std::string kTools = MQM_TOOLS_DIR;
inline const std::string kScratch = MQM_SCRATCH_DIR;

inline std::string read_file(const std::string& path) {
  std::ifstream in(path, std::ios::binary);
  return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
}

inline std::string model_text(const std::string& file) { return read_file(kModels + "/" + file + ".model"); }

// The text with the first occurrence of `from` replaced; a missing `from` is a failed check.
inline std::string replaced(std::string text, const std::string& from, const std::string& to) {
  const std::size_t at = text.find(from);
  CHECK(at != std::string::npos);
  if (at != std::string::npos) text.replace(at, from.size(), to);
  return text;
}

inline model::CheckReport run(const std::string& text, const std::string& name, const std::string& set, int threads = 1) {
  const model::Model m = model::parse_model(text, name + ".model", name);
  model::CheckOptions options;
  options.threads = threads;
  return model::check_model(m, model::Settings::parse(set), options);
}

// The first finding whose description starts with `what`, or nullptr.
inline const model::Finding* find(const std::vector<model::Finding>& findings, const std::string& what) {
  for (const model::Finding& f : findings) {
    if (f.what.compare(0, what.size(), what) == 0) return &f;
  }
  return nullptr;
}

inline bool ok(const std::vector<model::Finding>& findings, const std::string& what) {
  const model::Finding* f = find(findings, what);
  if (f == nullptr) std::fprintf(stderr, "no finding '%s'\n", what.c_str());
  return f != nullptr && f->ok;
}

inline bool failed(const std::vector<model::Finding>& findings, const std::string& what) {
  const model::Finding* f = find(findings, what);
  if (f == nullptr) std::fprintf(stderr, "no finding '%s'\n", what.c_str());
  return f != nullptr && !f->ok;
}

inline bool contains(const std::string& s, const std::string& part) { return s.find(part) != std::string::npos; }

inline std::string rows_text(const model::CheckReport& r) {
  std::string s;
  for (const auto& row : r.gate_rows()) s += row[0] + "\t" + row[1] + "\t" + row[2] + "\n";
  return s;
}

inline bool all_pass(const model::CheckReport& r, const std::string& label) {
  if (r.passed()) return true;
  std::fprintf(stderr, "%s does not pass:\n%s%s", label.c_str(), rows_text(r).c_str(), r.text().c_str());
  return false;
}

}  // namespace mqm::check_test
