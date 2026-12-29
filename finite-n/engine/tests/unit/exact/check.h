#pragma once
// Minimal checks for the exact-layer unit tests: each failure prints its location and the test exits nonzero.
#include <cstdio>
#include <cstdlib>

namespace exact_test {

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

}  // namespace exact_test

#define CHECK(cond)                                                                 \
  do {                                                                              \
    ++exact_test::checks();                                                         \
    if (!(cond)) {                                                                  \
      ++exact_test::failures();                                                     \
      std::printf("FAILED %s:%d: %s\n", __FILE__, __LINE__, #cond);                 \
    }                                                                               \
  } while (0)

// Checks that the statement throws exactly the given exception type (or one derived from it).
#define CHECK_THROWS(stmt, type)                                                    \
  do {                                                                              \
    ++exact_test::checks();                                                         \
    bool thrown_ = false;                                                           \
    try {                                                                           \
      stmt;                                                                         \
    } catch (const type&) {                                                         \
      thrown_ = true;                                                               \
    } catch (...) {                                                                 \
    }                                                                               \
    if (!thrown_) {                                                                 \
      ++exact_test::failures();                                                     \
      std::printf("FAILED %s:%d: %s does not throw %s\n", __FILE__, __LINE__, #stmt, #type); \
    }                                                                               \
  } while (0)
