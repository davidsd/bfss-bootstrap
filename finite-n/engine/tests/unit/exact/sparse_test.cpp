// Unit tests for exact::SparseMatrix, rank_mod_p and nullspace, against FLINT's dense exact linear algebra.
#include <cstdint>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <flint/fmpq.h>
#include <flint/fmpq_mat.h>
#include <flint/fmpz.h>
#include <flint/nmod_mat.h>
#include <flint/ulong_extras.h>

#include "check.h"
#include "exact/sparse.h"

using mqm::exact::nullspace;
using mqm::exact::rank_mod_p;
using mqm::exact::Rational;
using mqm::exact::SparseMatrix;

namespace {

using Entries = std::vector<std::pair<std::uint32_t, Rational>>;
using Basis = std::vector<std::vector<Rational>>;

constexpr std::uint64_t kBigPrime = 9223372036854775783ULL;  // the largest prime below 2^63

SparseMatrix from_dense(const std::vector<std::vector<Rational>>& rows, std::uint32_t cols) {
  SparseMatrix m(cols);
  for (const auto& r : rows) {
    Entries e;
    for (std::uint32_t c = 0; c < cols; ++c) {
      if (!r[c].is_zero()) e.emplace_back(c, r[c]);
    }
    m.add_row(std::move(e));
  }
  return m;
}

// The canonical null basis from FLINT's reduced row echelon form: for each free column f, 1 at f, 0 at the other free
// columns, minus the RREF entries at the pivot columns.
Basis dense_nullspace(const SparseMatrix& m, long* rank_out) {
  const long rows = m.rows(), cols = m.columns();
  fmpq_mat_t a, r;
  fmpq_mat_init(a, rows, cols);
  fmpq_mat_init(r, rows, cols);
  for (long i = 0; i < rows; ++i) {
    for (const auto& [c, v] : m.row(static_cast<std::uint32_t>(i))) fmpq_set(fmpq_mat_entry(a, i, c), v.get());
  }
  const long rank = rows > 0 && cols > 0 ? fmpq_mat_rref(r, a) : 0;
  std::vector<long> pivot_of_row;
  std::vector<bool> is_pivot(static_cast<std::size_t>(cols), false);
  for (long i = 0; i < rank; ++i) {
    long c = 0;
    while (fmpq_is_zero(fmpq_mat_entry(r, i, c))) ++c;
    pivot_of_row.push_back(c);
    is_pivot[static_cast<std::size_t>(c)] = true;
  }
  Basis out;
  for (long f = 0; f < cols; ++f) {
    if (is_pivot[static_cast<std::size_t>(f)]) continue;
    std::vector<Rational> v(static_cast<std::size_t>(cols));
    v[static_cast<std::size_t>(f)] = Rational(1);
    for (long i = 0; i < rank; ++i) {
      fmpq_neg(v[static_cast<std::size_t>(pivot_of_row[static_cast<std::size_t>(i)])].get(), fmpq_mat_entry(r, i, f));
    }
    out.push_back(std::move(v));
  }
  fmpq_mat_clear(a);
  fmpq_mat_clear(r);
  if (rank_out != nullptr) *rank_out = rank;
  return out;
}

long dense_rank_mod(const SparseMatrix& m, std::uint64_t p) {
  nmod_mat_t a;
  nmod_mat_init(a, m.rows(), m.columns(), p);
  for (std::uint32_t i = 0; i < m.rows(); ++i) {
    for (const auto& [c, v] : m.row(i)) {
      const ulong n = fmpz_fdiv_ui(fmpq_numref(v.get()), p);
      const ulong d = fmpz_fdiv_ui(fmpq_denref(v.get()), p);
      nmod_mat_set_entry(a, i, c, n_mulmod2_preinv(n, n_invmod(d, p), p, n_preinvert_limb(p)));
    }
  }
  const long rank = m.rows() > 0 && m.columns() > 0 ? nmod_mat_rank(a) : 0;
  nmod_mat_clear(a);
  return rank;
}

bool annihilates(const SparseMatrix& m, const Basis& basis) {
  for (const auto& v : basis) {
    if (v.size() != m.columns()) return false;
    for (std::uint32_t i = 0; i < m.rows(); ++i) {
      Rational s;
      for (const auto& [c, a] : m.row(i)) s += a * v[c];
      if (!s.is_zero()) return false;
    }
  }
  return true;
}

void construction() {
  SparseMatrix m(4);
  m.add_row({{3, Rational(1)}, {0, Rational(2)}, {3, Rational(-1)}, {1, Rational(0)}, {2, Rational(1, 2)}, {0, Rational(1)}});
  CHECK(m.rows() == 1);
  CHECK(m.columns() == 4);
  const auto& r = m.row(0);
  CHECK(r.size() == 2);  // column 3 cancels, column 1 is zero, column 0 sums to 3
  CHECK(r.size() == 2 && r[0].first == 0 && r[0].second == Rational(3) && r[1].first == 2 && r[1].second == Rational(1, 2));
  m.add_row({});
  CHECK(m.rows() == 2 && m.row(1).empty());
  CHECK_THROWS(m.add_row({{4, Rational(1)}}), std::out_of_range);
  CHECK_THROWS(m.row(2), std::out_of_range);
  CHECK(m.rows() == 2);
}

void known_ranks() {
  SparseMatrix id(5);
  for (std::uint32_t k = 0; k < 5; ++k) id.add_row({{k, Rational(1)}});
  CHECK(rank_mod_p(id, kBigPrime) == 5);
  CHECK(nullspace(id).empty());

  SparseMatrix zero(3);
  zero.add_row({});
  CHECK(rank_mod_p(zero, kBigPrime) == 0);
  const Basis unit = nullspace(zero);
  CHECK(unit.size() == 3);
  for (std::size_t k = 0; k < unit.size(); ++k) {
    for (std::size_t c = 0; c < 3; ++c) CHECK(unit[k][c] == Rational(c == k ? 1 : 0));
  }
  CHECK(nullspace(SparseMatrix(0)).empty());
  CHECK(rank_mod_p(SparseMatrix(0), kBigPrime) == 0);
  CHECK(nullspace(SparseMatrix(2)).size() == 2);

  // Rank 2: the third row is the sum of the first two.
  const SparseMatrix m = from_dense({{Rational(1), Rational(2), Rational(3)},
                                     {Rational(0), Rational(1), Rational(1, 2)},
                                     {Rational(1), Rational(3), Rational(7, 2)}},
                                    3);
  CHECK(rank_mod_p(m, kBigPrime) == 2);
  CHECK(rank_mod_p(m, 7) == 2);
  const Basis ns = nullspace(m);
  CHECK(ns.size() == 1);
  // x + 2y + 3z = 0, y + z/2 = 0: z = 1 gives y = -1/2, x = -2.
  CHECK(ns.size() == 1 && ns[0] == std::vector<Rational>({Rational(-2), Rational(-1, 2), Rational(1)}));

  // Invalid primes.
  CHECK_THROWS(rank_mod_p(m, 2), std::invalid_argument);
  CHECK_THROWS(rank_mod_p(m, 9), std::invalid_argument);
  CHECK_THROWS(rank_mod_p(m, 0), std::invalid_argument);
  CHECK_THROWS(rank_mod_p(m, 9223372036854775837ULL), std::invalid_argument);  // a prime above 2^63
  CHECK(rank_mod_p(m, 3) == 2);
  // p dividing a denominator.
  const SparseMatrix with_fifth = from_dense({{Rational(1, 5), Rational(1)}}, 2);
  CHECK_THROWS(rank_mod_p(with_fifth, 5), std::domain_error);
  CHECK(rank_mod_p(with_fifth, 7) == 1);
  // Also when the rank is full before the row with the bad denominator is reached.
  SparseMatrix late(1);
  late.add_row({{0, Rational(1)}});
  late.add_row({{0, Rational(1, 5)}});
  CHECK_THROWS(rank_mod_p(late, 5), std::domain_error);
  CHECK_THROWS(rank_mod_p(late, 5, 4), std::domain_error);
}

// [[1, 2], [3, 1]] has determinant -5: rank 2 over Q and modulo every prime except 5.
void small_prime_drop() {
  const SparseMatrix m = from_dense({{Rational(1), Rational(2)}, {Rational(3), Rational(1)}}, 2);
  CHECK(rank_mod_p(m, 5) == 1);
  CHECK(rank_mod_p(m, 3) == 2);
  CHECK(rank_mod_p(m, 7) == 2);
  CHECK(rank_mod_p(m, kBigPrime) == 2);
  CHECK(nullspace(m).empty());
  // A 3 x 4 matrix whose rank drops from 3 to 2 modulo 7, with a one-dimensional null space over Q.
  const SparseMatrix w = from_dense({{Rational(1), Rational(0), Rational(2), Rational(1)},
                                     {Rational(0), Rational(1), Rational(1), Rational(3)},
                                     {Rational(1), Rational(1), Rational(10), Rational(4)}},
                                    4);
  CHECK(rank_mod_p(w, 7) == 2);
  CHECK(rank_mod_p(w, 11) == 3);
  long rank = 0;
  const Basis expected = dense_nullspace(w, &rank);
  CHECK(rank == 3);
  CHECK(nullspace(w) == expected);
}

// Matrices whose rank drops modulo the first primes the null space tries: the largest primes below 2^63.
void unlucky_primes() {
  std::vector<std::uint64_t> primes;
  for (std::uint64_t q = (std::uint64_t{1} << 63) - 1; primes.size() < 6; q -= 2) {
    if (n_is_prime(q)) primes.push_back(q);
  }
  CHECK(primes[0] == kBigPrime);
  Rational product(1);
  for (const std::uint64_t q : primes) product *= Rational::parse(std::to_string(q));
  // Rows (1, 1, 0) and (1, 1 + P, 0): rank 2 over Q, rank 1 modulo each of the six primes.
  const SparseMatrix a = from_dense({{Rational(1), Rational(1), Rational(0)},
                                     {Rational(1), Rational(1) + product, Rational(0)}},
                                    3);
  for (const std::uint64_t q : primes) CHECK(rank_mod_p(a, q) == 1);
  CHECK(rank_mod_p(a, 1000003) == 2);
  const Basis na = nullspace(a);
  CHECK(na.size() == 1 && na[0] == std::vector<Rational>({Rational(0), Rational(0), Rational(1)}));
  CHECK(nullspace(a, 4) == na);
  // A row that vanishes modulo each of those primes: the selected rows miss it and the exact check adds it back.
  const SparseMatrix b = from_dense({{product, Rational(0)}, {Rational(0), Rational(0)}}, 2);
  const Basis nb = nullspace(b);
  CHECK(nb.size() == 1 && nb[0] == std::vector<Rational>({Rational(0), Rational(1)}));
  // Denominators divisible by those primes, and a null vector with a 378-bit entry: several primes are lifted.
  const SparseMatrix c = from_dense({{Rational(1) / product, Rational(1)}}, 2);
  const Basis nc = nullspace(c);
  CHECK(nc.size() == 1 && nc[0] == std::vector<Rational>({-product, Rational(1)}));
  CHECK_THROWS(rank_mod_p(c, primes[2]), std::domain_error);
  // Huge rational entries in a null vector.
  const SparseMatrix d = from_dense({{product, product + Rational(1), Rational(0)},
                                     {Rational(0), product - Rational(1), product * product + Rational(3)}},
                                    3);
  long rank = 0;
  const Basis expected = dense_nullspace(d, &rank);
  CHECK(nullspace(d) == expected);
  CHECK(annihilates(d, nullspace(d, 3)));
}

Rational random_entry(std::mt19937_64& rng, bool rationals) {
  std::uniform_int_distribution<long> num(-9, 9), den(1, 5);
  long n = 0;
  while (n == 0) n = num(rng);
  return rationals ? Rational(n, den(rng)) : Rational(n);
}

// A random sparse matrix; with deficiency > 0, some rows are combinations of earlier rows and some columns copies of
// other columns, so the rank is lower than the shape allows.
SparseMatrix random_sparse(std::mt19937_64& rng, std::uint32_t rows, std::uint32_t cols, double density, bool rationals,
                           int deficiency) {
  std::bernoulli_distribution keep(density);
  std::vector<std::vector<Rational>> dense(rows, std::vector<Rational>(cols));
  for (auto& r : dense) {
    for (auto& v : r) {
      if (keep(rng)) v = random_entry(rng, rationals);
    }
  }
  std::uniform_int_distribution<std::uint32_t> pick_row(0, rows - 1), pick_col(0, cols - 1);
  for (int k = 0; k < deficiency; ++k) {
    const std::uint32_t target = pick_row(rng), a = pick_row(rng), b = pick_row(rng);
    const Rational x = random_entry(rng, rationals), y = random_entry(rng, rationals);
    for (std::uint32_t c = 0; c < cols; ++c) dense[target][c] = x * dense[a][c] + y * dense[b][c];
    const std::uint32_t to = pick_col(rng), from = pick_col(rng);
    for (std::uint32_t r = 0; r < rows; ++r) dense[r][to] = dense[r][from];
  }
  return from_dense(dense, cols);
}

void random_against_dense() {
  std::mt19937_64 rng(4242);
  struct Shape {
    std::uint32_t rows, cols;
    double density;
  };
  const Shape shapes[] = {{5, 8, 0.4},    {8, 5, 0.4},    {12, 12, 0.25}, {30, 20, 0.15}, {20, 30, 0.15},
                          {60, 40, 0.08}, {40, 60, 0.08}, {1, 6, 0.6},    {6, 1, 0.6},    {90, 70, 0.05}};
  int cases = 0;
  for (const Shape& s : shapes) {
    for (int variant = 0; variant < 6; ++variant) {
      const bool rationals = variant % 2 == 1;
      const int deficiency = variant / 2 * static_cast<int>(1 + s.rows / 6);
      const SparseMatrix m = random_sparse(rng, s.rows, s.cols, s.density, rationals, deficiency);
      long rank = 0;
      const Basis expected = dense_nullspace(m, &rank);
      const Basis got = nullspace(m);
      CHECK(got == expected);
      CHECK(got.size() == m.columns() - static_cast<std::uint32_t>(rank));
      CHECK(annihilates(m, got));
      CHECK(nullspace(m, 3) == got);
      for (const std::uint64_t p : {kBigPrime, std::uint64_t{1000003}, std::uint64_t{101}, std::uint64_t{7}}) {
        bool bad_denominator = false;
        for (std::uint32_t i = 0; i < m.rows(); ++i) {
          for (const auto& entry : m.row(i)) {
            if (fmpz_fdiv_ui(fmpq_denref(entry.second.get()), p) == 0) bad_denominator = true;
          }
        }
        if (bad_denominator) {
          CHECK_THROWS(rank_mod_p(m, p), std::domain_error);
          continue;
        }
        const long dense_rank = dense_rank_mod(m, p);
        CHECK(static_cast<long>(rank_mod_p(m, p)) == dense_rank);
        CHECK(static_cast<long>(rank_mod_p(m, p, 4)) == dense_rank);
        CHECK(dense_rank <= rank);
      }
      ++cases;
    }
  }
  CHECK(cases == 60);
}

// More rows than one block of the threaded elimination, with a known rank deficiency.
void many_rows() {
  std::mt19937_64 rng(777);
  const std::uint32_t cols = 300, base_rows = 260, rows = 6000;
  const SparseMatrix base = random_sparse(rng, base_rows, cols, 0.02, true, 0);
  SparseMatrix m(cols);
  std::uniform_int_distribution<std::uint32_t> pick(0, base_rows - 1);
  std::uniform_int_distribution<int> how_many(1, 3);
  for (std::uint32_t r = 0; r < rows; ++r) {
    Entries e;
    const int n = r < base_rows ? 1 : how_many(rng);
    for (int k = 0; k < n; ++k) {
      const std::uint32_t src = r < base_rows ? r : pick(rng);
      const Rational x = random_entry(rng, true);
      for (const auto& [c, v] : base.row(src)) e.emplace_back(c, x * v);
    }
    m.add_row(std::move(e));
  }
  long rank = 0;
  const Basis expected = dense_nullspace(m, &rank);
  const Basis got1 = nullspace(m, 1);
  const Basis got4 = nullspace(m, 4);
  CHECK(got1 == expected);
  CHECK(got4 == expected);
  CHECK(static_cast<long>(rank_mod_p(m, kBigPrime, 1)) == rank);
  CHECK(static_cast<long>(rank_mod_p(m, kBigPrime, 4)) == rank);
  CHECK(static_cast<long>(rank_mod_p(m, 101, 4)) == dense_rank_mod(m, 101));
}

}  // namespace

int main() {
  construction();
  known_ranks();
  small_prime_drop();
  unlucky_primes();
  random_against_dense();
  many_rows();
  return exact_test::finish("exact_sparse");
}
