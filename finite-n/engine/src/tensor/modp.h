#pragma once
// Arithmetic modulo one prime p < 2^62 with p = 1 (mod 4), so that i = sqrt(-1) exists and the complex (Q(i)) entries of
// the planner's bases reduce to field elements (docs/KEYS.md). Products through unsigned __int128.
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

#include <flint/ulong_extras.h>

#include "exact/qi.h"
#include "exact/rational.h"

namespace mqm::modp {

struct Fp {
  std::uint64_t p = 0;
  std::uint64_t i = 0;  // a fixed square root of -1
  std::uint64_t r64 = 0;  // 2^64 mod p (make_field; 0: unknown), for reduce128
  // Barrett constants for a wide prime (2^32 <= p < 2^62; make_field): k = p's bit length, mu = floor(2^(2k) / p)
  std::uint64_t mu = 0;
  int k = 0;
  // floor(2^64 / p) (make_field; 0: unknown, then the hardware division), for red64: x mod p of a 64-bit x by one high
  // multiplication. A narrow prime's product of two residues is below 2^64 (mul). 2026-11-24: the division
  // in mul was 20 % of the stack samples of the SU(2) L12 rows stage (precision, i7-10700).
  std::uint64_t m64 = 0;

  std::uint64_t add(std::uint64_t a, std::uint64_t b) const {
    std::uint64_t s = a + b;
    return s >= p ? s - p : s;
  }
  std::uint64_t sub(std::uint64_t a, std::uint64_t b) const { return a >= b ? a - b : a + p - b; }
  std::uint64_t neg(std::uint64_t a) const { return a ? p - a : 0; }
  // x mod p for x < 2^(2k) (a product of two residues): Barrett, two subtractions at most
  std::uint64_t barrett(unsigned __int128 x) const {
    if (k == 56) {  // the Gram's primes: constant shifts (a runtime 128-bit shift costs several instructions)
      const std::uint64_t t = static_cast<std::uint64_t>(x >> 55);
      const std::uint64_t q = static_cast<std::uint64_t>((static_cast<unsigned __int128>(t) * mu) >> 57);
      std::uint64_t r = static_cast<std::uint64_t>(x) - q * p;
      r = r >= p ? r - p : r;  // q is short by 0, 1 or 2: two selects (a loop is a branch the data decides)
      return r >= p ? r - p : r;
    }
    const std::uint64_t t = static_cast<std::uint64_t>(x >> (k - 1));  // < 2^(k+1)
    const std::uint64_t q = static_cast<std::uint64_t>((static_cast<unsigned __int128>(t) * mu) >> (k + 1));
    std::uint64_t r = static_cast<std::uint64_t>(x) - q * p;  // x - q p < 3 p < 2^64: exact modulo 2^64
    r = r >= p ? r - p : r;
    return r >= p ? r - p : r;
  }
  // x mod p for any 64-bit x (p < 2^62): the quotient estimate through floor(2^64 / p) is short by at most 2
  std::uint64_t red64(std::uint64_t x) const {
    if (!m64) return x % p;
    const std::uint64_t q = static_cast<std::uint64_t>((static_cast<unsigned __int128>(x) * m64) >> 64);
    std::uint64_t r = x - q * p;
    r = r >= p ? r - p : r;
    return r >= p ? r - p : r;
  }
  std::uint64_t mul(std::uint64_t a, std::uint64_t b) const {
    if (p < (std::uint64_t{1} << 32)) return red64(a * b);  // a, b < p < 2^32: the product fits 64 bits
    if (mu) return barrett(static_cast<unsigned __int128>(a) * b);
    return static_cast<std::uint64_t>((static_cast<unsigned __int128>(a) * b) % p);
  }
  // x mod p for a 128-bit x: two 64-bit remainders and a product when p < 2^31 (the generic 128-bit remainder,
  // __udivmodti4, was ~2 % of the Gram's samples at SU(2) L12); for a wide prime (h mod p) 2^64 + (l mod p) by Barrett
  std::uint64_t reduce128(unsigned __int128 x) const {
    if (r64 && p < (std::uint64_t{1} << 31)) {
      const std::uint64_t hi = static_cast<std::uint64_t>(x >> 64), lo = static_cast<std::uint64_t>(x);
      if (!hi) return red64(lo);
      return red64(red64(hi) * r64 + red64(lo));  // < (2^31)^2 + 2^31: fits 64 bits
    }
    if (mu) {
      // (two hardware divisions before 2026-11-24: 6 % of the stack samples of the SU(2) L12 Gram)
      const std::uint64_t h = red64(static_cast<std::uint64_t>(x >> 64)), l = red64(static_cast<std::uint64_t>(x));
      const std::uint64_t t = barrett(static_cast<unsigned __int128>(h) * r64) + l;  // < 2 p
      return t >= p ? t - p : t;
    }
    return static_cast<std::uint64_t>(x % p);
  }
  // a wide prime (p >= 2^31): a 128-bit sum of products of residues then holds lazy_terms() terms between reductions
  // (2^(128 - 2k) - 1: 2^16 - 1 for p < 2^56), not 2^66 -- the library's lazy sums take it into account where a sum can
  // be longer
  bool wide() const { return p >= (std::uint64_t{1} << 31); }
  std::size_t lazy_terms() const {
    if (!wide()) return ~std::size_t{0};
    const int bits = 64 - __builtin_clzll(p);
    return 2 * bits >= 127 ? 1 : (std::size_t{1} << std::min(62, 128 - 2 * bits)) - 1;
  }
  std::uint64_t pow(std::uint64_t a, std::uint64_t e) const {
    std::uint64_t r = 1 % p;
    while (e) {
      if (e & 1) r = mul(r, a);
      a = mul(a, a);
      e >>= 1;
    }
    return r;
  }
  std::uint64_t inv(std::uint64_t a) const {
    if (a % p == 0) throw std::domain_error("modp::Fp: inverse of zero");
    return n_invmod(a % p, p);  // extended Euclid (Fermat's power was ~25 % of a 56-bit exact Gram, via from_rational)
  }
  // A signed integer, an exact rational (its denominator must be a unit) and an element of Q(i).
  std::uint64_t from_int(std::int64_t v) const;
  std::uint64_t from_rational(const exact::Rational& q) const;
  std::uint64_t from_qi(const exact::QI& z) const;
};

// The largest prime p with p = 1 (mod 4) below `below` (default 2^31, so that a product fits 62 bits and a dot product
// accumulates in 128 bits with one reduction), with its sqrt(-1). Deterministic. Rank modulo any prime certifies
// independence over Q.
Fp make_field(std::uint64_t below = (std::uint64_t{1} << 31));

// The same prime with the other square root of -1 (i -> p - i): an exact value a + b i of Q(i) maps to a - b i, so a
// network built from exact primitives over the conjugate field is the complex conjugate of the one over `f` (read
// modulo the same p). The primitives' caches tell the two apart.
inline Fp conjugate(const Fp& f) {
  Fp g = f;
  g.i = f.i ? f.p - f.i : 0;
  return g;
}

// A seeded generator of uniform field elements (SplitMix64; the same numbers on every machine).
struct Rng {
  std::uint64_t state;
  explicit Rng(std::uint64_t seed) : state(seed) {}
  std::uint64_t next() {
    std::uint64_t z = (state += 0x9E3779B97F4A7C15ull);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    return z ^ (z >> 31);
  }
  std::uint64_t below(std::uint64_t n) { return n ? next() % n : 0; }
};

// An incremental row echelon modulo p over a fixed number of columns: offer() reduces a row against the rows kept (each
// normalized to 1 at its pivot) and keeps it when it is independent.
struct Echelon {
  const Fp* f = nullptr;
  std::size_t cols = 0;
  std::vector<std::vector<std::uint64_t>> rows;
  std::vector<std::size_t> pivots;
  bool offer(std::vector<std::uint64_t> v) {
    for (std::size_t r = 0; r < rows.size(); ++r) {
      const std::uint64_t c = v[pivots[r]];
      if (!c) continue;
      for (std::size_t j = 0; j < cols; ++j)
        if (rows[r][j]) v[j] = f->sub(v[j], f->mul(c, rows[r][j]));
    }
    std::size_t piv = 0;
    while (piv < cols && v[piv] == 0) ++piv;
    if (piv == cols) return false;
    const std::uint64_t inv = f->inv(v[piv]);
    for (auto& x : v) x = f->mul(x, inv);
    rows.push_back(std::move(v));
    pivots.push_back(piv);
    return true;
  }
};

}  // namespace mqm::modp
