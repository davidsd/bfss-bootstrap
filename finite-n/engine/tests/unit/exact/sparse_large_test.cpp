// A large sparse case for rank_mod_p and nullspace, with its wall times: 40,000 columns and 1,000,000 rows.
//
// The columns fall into four classes (column c in class c mod 4). Every row is a combination, with rational
// coefficients, of differences e_i - e_j inside one class, and a chain of differences connects each class, so the rank
// is exactly 40,000 - 4 and the null space is spanned by the four class indicators. Those indicators are already the
// canonical basis: the last column of each class is its pivot, and no indicator touches another class.
#include <sys/resource.h>

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <utility>
#include <vector>

#include "check.h"
#include "exact/sparse.h"

using mqm::exact::nullspace;
using mqm::exact::rank_mod_p;
using mqm::exact::Rational;
using mqm::exact::SparseMatrix;

namespace {

using Entries = std::vector<std::pair<std::uint32_t, Rational>>;

constexpr std::uint32_t kColumns = 40000;
constexpr std::uint32_t kClasses = 4;
constexpr std::uint32_t kRows = 1000000;
constexpr std::uint64_t kPrime = 9223372036854775783ULL;

double seconds_since(std::chrono::steady_clock::time_point start) {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
}

double peak_rss_mib() {
  struct rusage usage {};
  getrusage(RUSAGE_SELF, &usage);
  return static_cast<double>(usage.ru_maxrss) / (1024.0 * 1024.0);  // bytes on macOS
}

SparseMatrix build() {
  std::mt19937_64 rng(20261004);
  const std::uint32_t per_class = kColumns / kClasses;
  std::uniform_int_distribution<std::uint32_t> member(0, per_class - 1), cls(0, kClasses - 1);
  std::uniform_int_distribution<int> kind(0, 2);
  std::uniform_int_distribution<long> num(1, 9), den(1, 4);
  auto col = [&](std::uint32_t k, std::uint32_t i) { return k + kClasses * i; };
  auto coefficient = [&]() { return Rational(num(rng) * (num(rng) % 2 == 0 ? 1 : -1), den(rng)); };
  std::vector<Entries> rows;
  rows.reserve(kRows);
  for (std::uint32_t k = 0; k < kClasses; ++k) {  // the chains
    for (std::uint32_t i = 0; i + 1 < per_class; ++i) rows.push_back({{col(k, i), Rational(1)}, {col(k, i + 1), Rational(-1)}});
  }
  while (rows.size() < kRows) {
    const std::uint32_t k = cls(rng);
    const std::uint32_t a = col(k, member(rng)), b = col(k, member(rng)), c = col(k, member(rng)), d = col(k, member(rng));
    const Rational x = coefficient(), y = coefficient();
    switch (kind(rng)) {
      case 0:  // x (e_a - e_b)
        rows.push_back({{a, x}, {b, -x}});
        break;
      case 1:  // e_a + e_b - 2 e_c
        rows.push_back({{a, Rational(1)}, {b, Rational(1)}, {c, Rational(-2)}});
        break;
      default:  // x (e_a - e_b) + y (e_c - e_d)
        rows.push_back({{a, x}, {b, -x}, {c, y}, {d, -y}});
        break;
    }
  }
  std::shuffle(rows.begin(), rows.end(), rng);
  SparseMatrix m(kColumns);
  for (Entries& e : rows) m.add_row(std::move(e));
  return m;
}

// The second case is shaped like a symmetry audit: the unknowns are the n^2 entries of a matrix M, and the rows say
// that M commutes with every word of length at most 3 in the generators H, E, F of an integer sl(2) representation,
// written in a basis changed by a product of elementary matrices. The representation is a sum of irreducibles of
// distinct dimensions d with multiplicities k_d, so the solutions form the commutant, of dimension sum k_d^2.
using Dense = std::vector<long>;  // n x n, row-major

struct Commutant {
  std::uint32_t n = 0;
  std::uint32_t dimension = 0;  // sum of k_d^2
  SparseMatrix m{0};
};

long checked_mul(long a, long b) {
  long r = 0;
  if (__builtin_mul_overflow(a, b, &r)) std::abort();
  return r;
}

long checked_add(long a, long b) {
  long r = 0;
  if (__builtin_add_overflow(a, b, &r)) std::abort();
  return r;
}

Dense multiply(const Dense& x, const Dense& y, std::uint32_t n) {
  Dense out(static_cast<std::size_t>(n) * n, 0);
  for (std::uint32_t i = 0; i < n; ++i) {
    for (std::uint32_t k = 0; k < n; ++k) {
      const long a = x[i * n + k];
      if (a == 0) continue;
      for (std::uint32_t j = 0; j < n; ++j) {
        if (y[k * n + j] != 0) out[i * n + j] = checked_add(out[i * n + j], checked_mul(a, y[k * n + j]));
      }
    }
  }
  return out;
}

Commutant build_commutant() {
  const std::vector<std::pair<std::uint32_t, std::uint32_t>> blocks = {
      {1, 4}, {2, 3}, {3, 5}, {4, 2}, {5, 6}, {6, 1}, {7, 3}, {8, 2}, {9, 4}, {10, 1}, {11, 2}, {12, 1}, {13, 1}};
  Commutant out;
  for (const auto& [d, k] : blocks) {
    out.n += d * k;
    out.dimension += k * k;
  }
  const std::uint32_t n = out.n;
  Dense h(static_cast<std::size_t>(n) * n, 0), e = h, f = h;
  std::uint32_t at = 0;
  for (const auto& [d, k] : blocks) {
    for (std::uint32_t copy = 0; copy < k; ++copy, at += d) {
      for (std::uint32_t s = 0; s < d; ++s) {
        h[(at + s) * n + at + s] = 2 * static_cast<long>(s) - (static_cast<long>(d) - 1);
        if (s + 1 < d) e[(at + s + 1) * n + at + s] = 1;                                                // E e_s = e_{s+1}
        if (s >= 1) f[(at + s - 1) * n + at + s] = static_cast<long>(s) * (static_cast<long>(d) - s);  // F e_s = s(d-s) e_{s-1}
      }
    }
  }
  // S = E_1 ... E_K and S^-1 = E_K^-1 ... E_1^-1, with E = 1 + c e_i e_j^T.
  std::mt19937_64 rng(7);
  std::uniform_int_distribution<std::uint32_t> pick(0, n - 1);
  std::uniform_int_distribution<int> coef(-2, 2);
  Dense s(static_cast<std::size_t>(n) * n, 0), s_inv = s;
  for (std::uint32_t i = 0; i < n; ++i) s[i * n + i] = s_inv[i * n + i] = 1;
  for (int step = 0; step < 60; ++step) {
    const std::uint32_t i = pick(rng), j = pick(rng);
    const long c = coef(rng);
    if (i == j || c == 0) continue;
    for (std::uint32_t r = 0; r < n; ++r) s[r * n + j] = checked_add(s[r * n + j], checked_mul(c, s[r * n + i]));        // S <- S E
    for (std::uint32_t col = 0; col < n; ++col) s_inv[i * n + col] = checked_add(s_inv[i * n + col], checked_mul(-c, s_inv[j * n + col]));  // S^-1 <- E^-1 S^-1
  }
  std::vector<Dense> words;
  for (const Dense* g : {&h, &e, &f}) words.push_back(multiply(multiply(s, *g, n), s_inv, n));
  const std::size_t generators = words.size();
  for (std::size_t a = 0; a < generators; ++a) {
    for (std::size_t b = 0; b < generators; ++b) words.push_back(multiply(words[a], words[b], n));
  }
  const std::size_t pairs = words.size();
  for (std::size_t a = generators; a < pairs; ++a) {
    for (std::size_t b = 0; b < generators; ++b) words.push_back(multiply(words[a], words[b], n));
  }
  // [M, A]_{ij} = sum_k M_{ik} A_{kj} - A_{ik} M_{kj}; the unknown M_{ab} is column a n + b.
  out.m = SparseMatrix(n * n);
  for (const Dense& w : words) {
    for (std::uint32_t i = 0; i < n; ++i) {
      for (std::uint32_t j = 0; j < n; ++j) {
        Entries row;
        for (std::uint32_t k = 0; k < n; ++k) {
          if (w[k * n + j] != 0) row.emplace_back(i * n + k, Rational(w[k * n + j]));
          if (w[i * n + k] != 0) row.emplace_back(k * n + j, Rational(-w[i * n + k]));
        }
        if (!row.empty()) out.m.add_row(std::move(row));
      }
    }
  }
  return out;
}

bool canonical_and_annihilating(const std::vector<std::vector<Rational>>& basis, const SparseMatrix& m) {
  std::vector<std::uint32_t> pivots;
  for (const auto& v : basis) {
    if (v.size() != m.columns()) return false;
    std::uint32_t last = 0;
    for (std::uint32_t c = 0; c < v.size(); ++c) {
      if (!v[c].is_zero()) last = c;
    }
    if (!v[last].is_one()) return false;
    if (!pivots.empty() && pivots.back() >= last) return false;
    pivots.push_back(last);
  }
  for (std::size_t a = 0; a < basis.size(); ++a) {
    for (std::size_t b = 0; b < basis.size(); ++b) {
      if (a != b && !basis[a][pivots[b]].is_zero()) return false;
    }
  }
  // Every 101st row, exactly (nullspace itself checks every row).
  for (std::uint32_t r = 0; r < m.rows(); r += 101) {
    for (const auto& v : basis) {
      Rational s;
      for (const auto& [c, a] : m.row(r)) s += a * v[c];
      if (!s.is_zero()) return false;
    }
  }
  return true;
}

bool is_class_basis(const std::vector<std::vector<Rational>>& basis) {
  if (basis.size() != kClasses) return false;
  for (std::uint32_t k = 0; k < kClasses; ++k) {
    if (basis[k].size() != kColumns) return false;
    for (std::uint32_t c = 0; c < kColumns; ++c) {
      if (basis[k][c] != Rational(c % kClasses == k ? 1 : 0)) return false;
    }
  }
  return true;
}

}  // namespace

int main() {
  auto start = std::chrono::steady_clock::now();
  const SparseMatrix m = build();
  std::printf("exact_sparse_large: %u rows, %u columns, built in %.3f s wall\n", m.rows(), m.columns(), seconds_since(start));

  for (const int threads : {1, 4}) {
    start = std::chrono::steady_clock::now();
    const std::uint32_t rank = rank_mod_p(m, kPrime, threads);
    std::printf("exact_sparse_large: rank_mod_p threads=%d rank=%u wall %.3f s\n", threads, rank, seconds_since(start));
    CHECK(rank == kColumns - kClasses);
  }
  for (const int threads : {1, 4}) {
    start = std::chrono::steady_clock::now();
    const auto basis = nullspace(m, threads);
    std::printf("exact_sparse_large: nullspace threads=%d vectors=%zu wall %.3f s\n", threads, basis.size(),
                seconds_since(start));
    CHECK(is_class_basis(basis));
  }

  start = std::chrono::steady_clock::now();
  const Commutant audit = build_commutant();
  std::printf("exact_sparse_large: commutant n=%u: %u rows, %u columns, built in %.3f s wall\n", audit.n,
              audit.m.rows(), audit.m.columns(), seconds_since(start));
  for (const int threads : {1, 4}) {
    start = std::chrono::steady_clock::now();
    const std::uint32_t rank = rank_mod_p(audit.m, kPrime, threads);
    std::printf("exact_sparse_large: commutant rank_mod_p threads=%d rank=%u wall %.3f s\n", threads, rank,
                seconds_since(start));
    CHECK(rank == audit.m.columns() - audit.dimension);
  }
  std::vector<std::vector<Rational>> first;
  for (const int threads : {1, 4}) {
    start = std::chrono::steady_clock::now();
    auto basis = nullspace(audit.m, threads);
    std::printf("exact_sparse_large: commutant nullspace threads=%d vectors=%zu wall %.3f s\n", threads, basis.size(),
                seconds_since(start));
    CHECK(basis.size() == audit.dimension);
    if (first.empty()) {
      CHECK(canonical_and_annihilating(basis, audit.m));
      first = std::move(basis);
    } else {
      CHECK(basis == first);
    }
  }
  std::printf("exact_sparse_large: peak RSS %.1f MiB\n", peak_rss_mib());
  return exact_test::finish("exact_sparse_large");
}
