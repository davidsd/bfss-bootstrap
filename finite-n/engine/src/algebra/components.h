#pragma once
// The letter components of an expanded model and their canonical brackets (docs/DESIGN.md §3.1 algebra;
// docs/MODEL_FORMAT.md §3, §10.3).
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "exact/qi.h"

namespace mqm::algebra {

struct LetterInfo {
  std::string name;
  bool fermion = false;
  bool complex = false;      // has a separate conjugate letter
  // The Hermitian conjugate of a component: (L[i])^dagger = dagger_sign * conjugate[i], where conjugate is the letter
  // itself for a real letter (docs/MODEL_FORMAT.md §3, dagger= and conjugate=).
  int dagger_sign = 1;
  int conjugate = -1;        // letter index of the conjugate letter; the letter's own index for a real letter
  std::vector<int> dims;     // the dimension of each representation slot, in the order of rep=(...)
  std::uint32_t first = 0;   // set by ComponentTable: index of the letter's first component
  std::uint32_t count = 0;   // set by ComponentTable: the product of dims
};

class ComponentTable {
 public:
  ComponentTable() = default;
  // Letters in model order. Components are numbered letter by letter, and within a letter row-major over its slots
  // (the last slot fastest). Throws std::invalid_argument when a conjugate index is out of range (a real letter names
  // itself), a conjugate pair is not mutual or its letters differ in statistics, dimensions or dagger sign, a dagger
  // sign is not +1 or -1, a dimension is below 1, or there are 2^32 or more components. The complex flag is not
  // checked against conjugate.
  explicit ComponentTable(std::vector<LetterInfo> letters);

  std::uint32_t size() const noexcept;
  const std::vector<LetterInfo>& letters() const noexcept;
  std::uint32_t component(int letter, const std::vector<int>& index) const;   // throws std::out_of_range
  int letter_of(std::uint32_t c) const;
  std::vector<int> index_of(std::uint32_t c) const;
  bool fermion(std::uint32_t c) const;
  std::uint32_t conjugate(std::uint32_t c) const;   // the same index in the conjugate letter; c itself for a real letter
  int dagger_sign(std::uint32_t c) const;

  // The canonical graded brackets [c_a, c_b} = omega(a, b), a c-number (docs/MODEL_FORMAT.md §10.3). Setting (a, b)
  // also sets (b, a): omega(b, a) = -omega(a, b) unless both are fermions, then omega(b, a) = omega(a, b). Throws
  // std::invalid_argument when a boson is paired with a fermion, or when a value contradicts one already set. Only
  // nonzero values are stored: setting zero checks that no nonzero value was set for the pair, and stores nothing.
  void set_bracket(std::uint32_t a, std::uint32_t b, const exact::QI& value);
  // The nonzero entries of row a of omega, sorted by b.
  const std::vector<std::pair<std::uint32_t, exact::QI>>& bracket_row(std::uint32_t a) const;
  exact::QI bracket(std::uint32_t a, std::uint32_t b) const;

  // For messages: the letter name and its 1-based index, e.g. "X[3,1]".
  std::string describe(std::uint32_t c) const;

 private:
  std::vector<LetterInfo> letters_;
  std::vector<int> letter_of_;
  std::vector<std::vector<std::pair<std::uint32_t, exact::QI>>> omega_;
};

}  // namespace mqm::algebra
