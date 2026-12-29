#include "tensor/modp.h"

#include <flint/fmpq.h>
#include <flint/fmpz.h>

namespace mqm::modp {
namespace {

bool is_prime_u64(std::uint64_t n) {
  if (n < 2) return false;
  for (std::uint64_t q : {2ull, 3ull, 5ull, 7ull, 11ull, 13ull, 17ull, 19ull, 23ull, 29ull, 31ull, 37ull})
    if (n % q == 0) return n == q;
  std::uint64_t d = n - 1;
  int s = 0;
  while ((d & 1) == 0) d >>= 1, ++s;
  Fp f{n, 0};
  // These bases are a deterministic Miller-Rabin test for every n < 2^64.
  for (std::uint64_t a : {2ull, 325ull, 9375ull, 28178ull, 450775ull, 9780504ull, 1795265022ull}) {
    std::uint64_t x = f.pow(a % n, d);
    if (x == 0 || x == 1 || x == n - 1) continue;
    bool composite = true;
    for (int r = 1; r < s; ++r) {
      x = f.mul(x, x);
      if (x == n - 1) { composite = false; break; }
    }
    if (composite) return false;
  }
  return true;
}

std::uint64_t reduce_fmpz(const fmpz_t z, std::uint64_t p) {
  return static_cast<std::uint64_t>(fmpz_fdiv_ui(z, p));  // in [0, p), also for negative z
}

}  // namespace

Fp make_field(std::uint64_t below) {
  for (std::uint64_t n = (below - 2) | 1; n > 5; n -= 2) {  // the odd numbers below `below`
    if (n % 4 != 1 || !is_prime_u64(n)) continue;
    Fp f{n, 0};
    // i = g^((p-1)/4) for any quadratic non-residue g.
    for (std::uint64_t g = 2;; ++g) {
      if (f.pow(g, (n - 1) / 2) == n - 1) {
        f.i = f.pow(g, (n - 1) / 4);
        break;
      }
    }
    if (f.mul(f.i, f.i) != n - 1) throw std::logic_error("modp::make_field: sqrt(-1) check failed");
    f.r64 = static_cast<std::uint64_t>((static_cast<unsigned __int128>(1) << 64) % n);
    f.m64 = ~std::uint64_t{0} / n;  // floor(2^64 / n) (n is odd), for red64
    if (n >> 32) {  // a wide prime: Barrett constants (Fp::barrett)
      f.k = 64 - __builtin_clzll(n);
      f.mu = static_cast<std::uint64_t>((static_cast<unsigned __int128>(1) << (2 * f.k)) / n);
    }
    return f;
  }
  throw std::logic_error("modp::make_field: no prime found");
}

std::uint64_t Fp::from_int(std::int64_t v) const {
  const std::uint64_t a = static_cast<std::uint64_t>(v < 0 ? -(v + 1) : v) % p;  // |v| without overflow, then fix
  if (v >= 0) return a;
  return neg(add(a, 1));
}

std::uint64_t Fp::from_rational(const exact::Rational& q) const {
  const fmpq* r = q.get();
  const std::uint64_t num = reduce_fmpz(fmpq_numref(r), p);
  if (fmpz_is_one(fmpq_denref(r))) return num;  // an integer: no inverse
  const std::uint64_t den = reduce_fmpz(fmpq_denref(r), p);
  if (den == 0) throw std::domain_error("modp::Fp: a denominator is divisible by the prime");
  return mul(num, inv(den));
}

std::uint64_t Fp::from_qi(const exact::QI& z) const {
  if (z.im().is_zero()) return from_rational(z.re());
  return add(from_rational(z.re()), mul(i, from_rational(z.im())));
}

}  // namespace mqm::modp
