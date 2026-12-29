#pragma once
// Minimal checks for the algebra unit tests: each failure prints its location and the test exits nonzero.
#include <cstdio>
#include <cstdlib>

namespace algebra_test {

inline int& failures() {
  static int count = 0;
  return count;
}

inline int& checks() {
  static int count = 0;
  return count;
}

inline int finish(const char* name) {
  if (failures() == 0) {
    std::printf("%s: %d checks passed\n", name, checks());
    return EXIT_SUCCESS;
  }
  std::printf("%s: %d of %d checks FAILED\n", name, failures(), checks());
  return EXIT_FAILURE;
}

}  // namespace algebra_test

#define CHECK(cond)                                                     \
  do {                                                                  \
    ++algebra_test::checks();                                           \
    if (!(cond)) {                                                      \
      ++algebra_test::failures();                                       \
      std::printf("FAILED %s:%d: %s\n", __FILE__, __LINE__, #cond);     \
    }                                                                   \
  } while (0)

// Checks that the statement throws exactly the given exception type (or one derived from it).
#define CHECK_THROWS(stmt, type)                                                         \
  do {                                                                                   \
    ++algebra_test::checks();                                                            \
    bool caught_ = false;                                                                \
    try {                                                                                \
      stmt;                                                                              \
    } catch (const type&) {                                                              \
      caught_ = true;                                                                    \
    } catch (...) {                                                                      \
    }                                                                                    \
    if (!caught_) {                                                                      \
      ++algebra_test::failures();                                                        \
      std::printf("FAILED %s:%d: %s does not throw %s\n", __FILE__, __LINE__, #stmt, #type); \
    }                                                                                    \
  } while (0)

#define CHECK_NOTHROW(stmt)                                                              \
  do {                                                                                   \
    ++algebra_test::checks();                                                            \
    try {                                                                                \
      stmt;                                                                              \
    } catch (...) {                                                                      \
      ++algebra_test::failures();                                                        \
      std::printf("FAILED %s:%d: %s throws\n", __FILE__, __LINE__, #stmt);               \
    }                                                                                    \
  } while (0)
