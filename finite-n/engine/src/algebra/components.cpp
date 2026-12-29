// The component table and its canonical brackets (components.h).
#include "algebra/components.h"

#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace mqm::algebra {

namespace {

constexpr std::uint64_t kComponentLimit = std::uint64_t{1} << 32;   // components are numbered by std::uint32_t

std::string letter_label(const std::vector<LetterInfo>& letters, std::size_t i) {
  return "letter " + std::to_string(i) + " (" + letters[i].name + ")";
}

}  // namespace

ComponentTable::ComponentTable(std::vector<LetterInfo> letters) : letters_(std::move(letters)) {
  const std::size_t n = letters_.size();
  std::uint64_t total = 0;
  for (std::size_t i = 0; i < n; ++i) {
    LetterInfo& letter = letters_[i];
    if (letter.dagger_sign != 1 && letter.dagger_sign != -1) {
      throw std::invalid_argument("component table: " + letter_label(letters_, i) + " has dagger sign " +
                                  std::to_string(letter.dagger_sign) + ", not +1 or -1");
    }
    std::uint64_t count = 1;
    for (int d : letter.dims) {
      if (d < 1) {
        throw std::invalid_argument("component table: " + letter_label(letters_, i) + " has a slot of dimension " +
                                    std::to_string(d));
      }
      count *= static_cast<std::uint64_t>(d);
      if (count >= kComponentLimit) {
        throw std::invalid_argument("component table: " + letter_label(letters_, i) + " has 2^32 or more components");
      }
    }
    letter.first = static_cast<std::uint32_t>(total);
    letter.count = static_cast<std::uint32_t>(count);
    total += count;
    if (total >= kComponentLimit) {
      throw std::invalid_argument("component table: 2^32 or more components");
    }
  }
  for (std::size_t i = 0; i < n; ++i) {
    const LetterInfo& letter = letters_[i];
    if (letter.conjugate < 0 || static_cast<std::size_t>(letter.conjugate) >= n) {
      throw std::invalid_argument("component table: " + letter_label(letters_, i) + " names conjugate letter " +
                                  std::to_string(letter.conjugate) + ", out of range (a real letter names itself)");
    }
    const std::size_t j = static_cast<std::size_t>(letter.conjugate);
    if (j == i) continue;
    const LetterInfo& partner = letters_[j];
    if (partner.conjugate != static_cast<int>(i)) {
      throw std::invalid_argument("component table: conjugate pair " + letter_label(letters_, i) + " -> " +
                                  letter_label(letters_, j) + " is not mutual");
    }
    if (partner.fermion != letter.fermion) {
      throw std::invalid_argument("component table: conjugate letters " + letter_label(letters_, i) + " and " +
                                  letter_label(letters_, j) + " differ in statistics");
    }
    if (partner.dims != letter.dims) {
      throw std::invalid_argument("component table: conjugate letters " + letter_label(letters_, i) + " and " +
                                  letter_label(letters_, j) + " differ in dimensions");
    }
    if (partner.dagger_sign != letter.dagger_sign) {
      throw std::invalid_argument("component table: conjugate letters " + letter_label(letters_, i) + " and " +
                                  letter_label(letters_, j) + " differ in dagger sign");
    }
  }
  letter_of_.resize(static_cast<std::size_t>(total));
  for (std::size_t i = 0; i < n; ++i) {
    std::fill_n(letter_of_.begin() + letters_[i].first, letters_[i].count, static_cast<int>(i));
  }
  omega_.resize(static_cast<std::size_t>(total));
}

std::uint32_t ComponentTable::size() const noexcept { return static_cast<std::uint32_t>(letter_of_.size()); }

const std::vector<LetterInfo>& ComponentTable::letters() const noexcept { return letters_; }

std::uint32_t ComponentTable::component(int letter, const std::vector<int>& index) const {
  if (letter < 0 || static_cast<std::size_t>(letter) >= letters_.size()) {
    throw std::out_of_range("component table: letter " + std::to_string(letter) + " out of range");
  }
  const LetterInfo& info = letters_[static_cast<std::size_t>(letter)];
  if (index.size() != info.dims.size()) {
    throw std::out_of_range("component table: " + info.name + " takes " + std::to_string(info.dims.size()) +
                            " indices, got " + std::to_string(index.size()));
  }
  std::uint32_t offset = 0;
  for (std::size_t k = 0; k < index.size(); ++k) {
    if (index[k] < 0 || index[k] >= info.dims[k]) {
      throw std::out_of_range("component table: index " + std::to_string(index[k]) + " out of range for slot " +
                              std::to_string(k) + " of " + info.name);
    }
    offset = offset * static_cast<std::uint32_t>(info.dims[k]) + static_cast<std::uint32_t>(index[k]);
  }
  return info.first + offset;
}

int ComponentTable::letter_of(std::uint32_t c) const {
  if (c >= letter_of_.size()) {
    throw std::out_of_range("component table: component " + std::to_string(c) + " out of range");
  }
  return letter_of_[c];
}

std::vector<int> ComponentTable::index_of(std::uint32_t c) const {
  const LetterInfo& info = letters_[static_cast<std::size_t>(letter_of(c))];
  std::uint32_t offset = c - info.first;
  std::vector<int> index(info.dims.size());
  for (std::size_t k = info.dims.size(); k-- > 0;) {
    const auto d = static_cast<std::uint32_t>(info.dims[k]);
    index[k] = static_cast<int>(offset % d);
    offset /= d;
  }
  return index;
}

bool ComponentTable::fermion(std::uint32_t c) const {
  return letters_[static_cast<std::size_t>(letter_of(c))].fermion;
}

std::uint32_t ComponentTable::conjugate(std::uint32_t c) const {
  const LetterInfo& info = letters_[static_cast<std::size_t>(letter_of(c))];
  return letters_[static_cast<std::size_t>(info.conjugate)].first + (c - info.first);
}

int ComponentTable::dagger_sign(std::uint32_t c) const {
  return letters_[static_cast<std::size_t>(letter_of(c))].dagger_sign;
}

namespace {

using Row = std::vector<std::pair<std::uint32_t, exact::QI>>;

Row::iterator find_in_row(Row& row, std::uint32_t b) {
  return std::lower_bound(row.begin(), row.end(), b,
                          [](const std::pair<std::uint32_t, exact::QI>& e, std::uint32_t key) { return e.first < key; });
}

Row::const_iterator find_in_row(const Row& row, std::uint32_t b) {
  return std::lower_bound(row.begin(), row.end(), b,
                          [](const std::pair<std::uint32_t, exact::QI>& e, std::uint32_t key) { return e.first < key; });
}

}  // namespace

void ComponentTable::set_bracket(std::uint32_t a, std::uint32_t b, const exact::QI& value) {
  const bool fa = fermion(a);   // throws std::out_of_range
  const bool fb = fermion(b);
  if (fa != fb) {
    throw std::invalid_argument("component table: bracket of boson and fermion components " + describe(a) + ", " +
                                describe(b));
  }
  const exact::QI reverse = fa ? value : -value;
  if (a == b && !(reverse == value)) {
    throw std::invalid_argument("component table: bracket [" + describe(a) + ", " + describe(a) + "] = " +
                                value.str() + " contradicts antisymmetry");
  }
  Row& row_a = omega_[a];
  Row& row_b = omega_[b];
  auto it_a = find_in_row(row_a, b);
  auto it_b = find_in_row(row_b, a);
  const bool has_a = it_a != row_a.end() && it_a->first == b;
  const bool has_b = it_b != row_b.end() && it_b->first == a;
  if (has_a && !(it_a->second == value)) {
    throw std::invalid_argument("component table: bracket [" + describe(a) + ", " + describe(b) + "} = " +
                                value.str() + " contradicts " + it_a->second.str());
  }
  if (has_b && !(it_b->second == reverse)) {
    throw std::invalid_argument("component table: bracket [" + describe(a) + ", " + describe(b) + "} = " +
                                value.str() + " contradicts [" + describe(b) + ", " + describe(a) + "} = " +
                                it_b->second.str());
  }
  if (value.is_zero()) return;   // only nonzero values are stored; none was set for this pair
  if (!has_a) row_a.insert(it_a, {b, value});
  if (a != b && !has_b) row_b.insert(it_b, {a, reverse});   // a different row: it_b is still valid
}

const std::vector<std::pair<std::uint32_t, exact::QI>>& ComponentTable::bracket_row(std::uint32_t a) const {
  if (a >= omega_.size()) {
    throw std::out_of_range("component table: component " + std::to_string(a) + " out of range");
  }
  return omega_[a];
}

exact::QI ComponentTable::bracket(std::uint32_t a, std::uint32_t b) const {
  const Row& row = bracket_row(a);
  if (b >= omega_.size()) {
    throw std::out_of_range("component table: component " + std::to_string(b) + " out of range");
  }
  auto it = find_in_row(row, b);
  if (it != row.end() && it->first == b) return it->second;
  return exact::QI();
}

std::string ComponentTable::describe(std::uint32_t c) const {
  const LetterInfo& info = letters_[static_cast<std::size_t>(letter_of(c))];
  if (info.dims.empty()) return info.name;
  const std::vector<int> index = index_of(c);
  std::string out = info.name + "[";
  for (std::size_t k = 0; k < index.size(); ++k) {
    if (k > 0) out += ',';
    out += std::to_string(index[k] + 1);
  }
  out += ']';
  return out;
}

}  // namespace mqm::algebra
