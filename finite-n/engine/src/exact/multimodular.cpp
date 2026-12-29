#include "exact/multimodular.h"

#include <flint/fmpq.h>
#include <flint/fmpz.h>

#include <stdexcept>

namespace mqm::exact {

struct Multimodular::Impl {
  std::size_t n = 0;
  std::vector<fmpz> acc;         // CRT residues modulo `modulus` (FLINT integers, used through pointers)
  fmpz_t modulus;
  std::vector<Rational> values;  // the last reconstruction
  std::vector<char> ok;          // the last reconstruction succeeded for the entry
  bool changed = true;
  std::size_t primes = 0;
  explicit Impl(std::size_t size) : n(size), acc(size), values(size), ok(size, 0) {
    for (auto& a : acc) fmpz_init(&a);
    fmpz_init_set_ui(modulus, 1);
  }
  ~Impl() {
    for (auto& a : acc) fmpz_clear(&a);
    fmpz_clear(modulus);
  }
};

Multimodular::Multimodular(std::size_t n) : impl_(std::make_unique<Impl>(n)) {}
Multimodular::~Multimodular() = default;
Multimodular::Multimodular(Multimodular&&) noexcept = default;
Multimodular& Multimodular::operator=(Multimodular&&) noexcept = default;

void Multimodular::add(std::uint64_t p, const std::vector<std::uint64_t>& residues) {
  Impl& m = *impl_;
  if (residues.size() != m.n) throw std::invalid_argument("Multimodular::add: one residue per entry");
  fmpz_t r, out, num, den;
  fmpz_init(r);
  fmpz_init(out);
  fmpz_init(num);
  fmpz_init(den);
  fmpq_t q;
  fmpq_init(q);
  bool changed = false;
  for (std::size_t i = 0; i < m.n; ++i) {
    fmpz_CRT_ui(out, &m.acc[i], m.modulus, residues[i], p, 1);  // symmetric residue
    fmpz_set(&m.acc[i], out);
  }
  fmpz_mul_ui(m.modulus, m.modulus, p);
  ++m.primes;
  for (std::size_t i = 0; i < m.n; ++i) {
    fmpz_mod(r, &m.acc[i], m.modulus);
    const int good = fmpq_reconstruct_fmpz(q, r, m.modulus);
    if (!good) {
      changed = changed || m.ok[i];
      m.ok[i] = 0;
      changed = true;
      continue;
    }
    Rational v;
    fmpq_set(v.get(), q);
    if (!m.ok[i] || !(v == m.values[i])) changed = true;
    m.values[i] = std::move(v);
    m.ok[i] = 1;
  }
  m.changed = changed || m.primes < 2;
  fmpq_clear(q);
  fmpz_clear(r);
  fmpz_clear(out);
  fmpz_clear(num);
  fmpz_clear(den);
}

bool Multimodular::stable() const {
  const Impl& m = *impl_;
  if (m.changed) return false;
  for (char o : m.ok)
    if (!o) return false;
  return true;
}

const std::vector<Rational>& Multimodular::values() const { return impl_->values; }
std::size_t Multimodular::primes() const { return impl_->primes; }

std::size_t Multimodular::max_bits() const {
  std::size_t b = 0;
  for (const Rational& v : impl_->values) {
    b = std::max<std::size_t>(b, fmpz_bits(fmpq_numref(v.get())));
    b = std::max<std::size_t>(b, fmpz_bits(fmpq_denref(v.get())));
  }
  return b;
}

}  // namespace mqm::exact
