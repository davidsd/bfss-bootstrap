#pragma once
// A minimal test harness for the runner and command-line tests: CHECK records a failure and goes on; finish() reports.
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <sstream>
#include <string>
#include <system_error>

namespace testing {

inline int failures = 0;
inline int checks = 0;

inline void report(const char* file, int line, const std::string& what) {
  std::fprintf(stderr, "%s:%d: FAILED: %s\n", file, line, what.c_str());
  ++failures;
}

template <class T>
std::string show(const T& v) {
  std::ostringstream s;
  s << v;
  return s.str();
}

inline int finish(const char* name) {
  if (failures == 0) {
    std::printf("%s: %d checks passed\n", name, checks);
    return 0;
  }
  std::printf("%s: %d of %d checks failed\n", name, failures, checks);
  return 1;
}

// An empty directory for one test, from the first command-line argument.
inline std::filesystem::path fresh_directory(int argc, char** argv) {
  if (argc < 2) {
    std::fprintf(stderr, "usage: test WORKDIR [SRCDIR]\n");
    std::exit(2);
  }
  std::filesystem::path dir = argv[1];
  std::error_code ec;
  std::filesystem::remove_all(dir, ec);
  std::filesystem::create_directories(dir);
  return dir;
}

}  // namespace testing

#define CHECK(cond)                                                    \
  do {                                                                 \
    ++testing::checks;                                                 \
    if (!(cond)) testing::report(__FILE__, __LINE__, #cond);          \
  } while (0)

#define CHECK_EQ(a, b)                                                                                    \
  do {                                                                                                    \
    ++testing::checks;                                                                                    \
    const auto& va_ = (a);                                                                                \
    const auto& vb_ = (b);                                                                                \
    if (!(va_ == vb_))                                                                                    \
      testing::report(__FILE__, __LINE__,                                                                 \
                      std::string(#a) + " == " + #b + " (got " + testing::show(va_) + " and " + testing::show(vb_) + ")"); \
  } while (0)

#define CHECK_THROWS(expr)                                           \
  do {                                                               \
    ++testing::checks;                                               \
    bool threw_ = false;                                             \
    try {                                                            \
      (void)(expr);                                                  \
    } catch (const std::exception&) {                                \
      threw_ = true;                                                 \
    }                                                                \
    if (!threw_) testing::report(__FILE__, __LINE__, std::string("expected an exception from ") + #expr); \
  } while (0)
