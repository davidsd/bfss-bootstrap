#pragma once
// Multimodular reconstruction (docs/ROWS.md "Exactness"): residues of a vector of rationals modulo several primes are
// combined by the Chinese remainder theorem, and every entry is recovered by rational reconstruction. A vector counts
// as reconstructed only when one more prime leaves every entry unchanged (the caller adds primes until stable()).
#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

#include "exact/rational.h"

namespace mqm::exact {

class Multimodular {
 public:
  explicit Multimodular(std::size_t n);
  ~Multimodular();
  Multimodular(Multimodular&&) noexcept;
  Multimodular& operator=(Multimodular&&) noexcept;

  // Adds the residues of every entry modulo the prime p (distinct from the primes added before).
  void add(std::uint64_t p, const std::vector<std::uint64_t>& residues);
  // True when every entry reconstructs and the reconstruction did not change with the last prime added.
  bool stable() const;
  // The reconstructed entries (valid when stable()).
  const std::vector<Rational>& values() const;
  std::size_t primes() const;
  // The largest numerator or denominator size in bits of the current reconstruction.
  std::size_t max_bits() const;

 private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

}  // namespace mqm::exact
