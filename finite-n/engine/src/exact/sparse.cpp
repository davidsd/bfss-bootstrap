// Sparse exact linear algebra over Q (docs/DESIGN.md §3.7).
//
// Both entry points use one streaming elimination modulo a word-size prime (FLINT nmod arithmetic, Shoup
// multiplication). Rows are reduced one at a time against the pivot rows found so far, with a dense accumulator of one
// row and a two-level bitset of its nonzero columns; only the independent rows are kept, so the matrix is never
// densified. The pivot of a stored row is its first column, so the pivot columns are those of the reduced row echelon
// form, whatever order the rows are processed in.
//
// The null space is multimodular: one full pass modulo a prime selects rows that span the row space, the canonical null
// basis of those rows is computed modulo several primes, combined by CRT and rational reconstruction, and every
// candidate is verified exactly (m v = 0) on all rows of the matrix, with a fixed-width integer fast path and an exact
// fmpz fallback. Rows that fail are added and the computation repeats.
#include "exact/sparse.h"

#include <algorithm>
#include <atomic>
#include <bit>
#include <exception>
#include <iterator>
#include <limits>
#include <mutex>
#include <optional>
#include <span>
#include <stdexcept>
#include <thread>

#include <flint/flint.h>
#include <flint/fmpq.h>
#include <flint/fmpz.h>
#include <flint/nmod.h>
#include <flint/ulong_extras.h>

namespace mqm::exact {

SparseMatrix::SparseMatrix(std::uint32_t columns) : columns_(columns) {}

void SparseMatrix::add_row(std::vector<std::pair<std::uint32_t, Rational>> entries) {
  if (rows_.size() >= std::numeric_limits<std::uint32_t>::max()) {
    throw std::length_error("SparseMatrix::add_row: too many rows");
  }
  bool canonical = true;
  for (std::size_t k = 0; k < entries.size(); ++k) {
    if (entries[k].first >= columns_) throw std::out_of_range("SparseMatrix::add_row: column out of range");
    if (entries[k].second.is_zero() || (k > 0 && entries[k - 1].first >= entries[k].first)) canonical = false;
  }
  if (!canonical) {
    std::sort(entries.begin(), entries.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
    std::size_t out = 0;
    for (std::size_t k = 0; k < entries.size(); ++k) {
      if (out > 0 && entries[out - 1].first == entries[k].first) {
        entries[out - 1].second += entries[k].second;
      } else {
        if (out != k) entries[out] = std::move(entries[k]);
        ++out;
      }
    }
    entries.resize(out);
    std::erase_if(entries, [](const auto& e) { return e.second.is_zero(); });
  }
  rows_.push_back(std::move(entries));
}

std::uint32_t SparseMatrix::rows() const noexcept { return static_cast<std::uint32_t>(rows_.size()); }
std::uint32_t SparseMatrix::columns() const noexcept { return columns_; }

const SparseRow& SparseMatrix::row(std::uint32_t i) const {
  if (i >= rows_.size()) throw std::out_of_range("SparseMatrix::row: row out of range");
  return rows_[i];
}

namespace {

constexpr std::uint32_t kNone = std::numeric_limits<std::uint32_t>::max();

// ---------------------------------------------------------------------------------------------------------------------
// Arithmetic modulo a prime p < 2^63 (the bound of Shoup multiplication).

struct Field {
  std::uint64_t p;
  nmod_t mod;
  explicit Field(std::uint64_t prime) : p(prime) { nmod_init(&mod, prime); }
  std::uint64_t mul(std::uint64_t a, std::uint64_t b) const { return nmod_mul(a, b, mod); }
  std::uint64_t inv(std::uint64_t a) const { return n_invmod(a, p); }
};

// The residue of q modulo p; false when p divides the denominator.
bool residue(const Rational& q, const Field& f, std::uint64_t& out) {
  const fmpq* v = q.get();
  std::uint64_t n = fmpz_fdiv_ui(fmpq_numref(v), f.p);
  if (!fmpz_is_one(fmpq_denref(v))) {
    const std::uint64_t d = fmpz_fdiv_ui(fmpq_denref(v), f.p);
    if (d == 0) return false;
    n = f.mul(n, f.inv(d));
  }
  out = n;
  return true;
}

// Primes below 2^63, in decreasing order, the same sequence in every call.
class PrimeSequence {
 public:
  std::uint64_t next() {
    while (!n_is_prime(next_)) next_ -= 2;
    const std::uint64_t p = next_;
    next_ -= 2;
    return p;
  }

 private:
  std::uint64_t next_ = (std::uint64_t{1} << 63) - 1;
};

// One row modulo p: increasing columns, nonzero values.
struct ModRow {
  std::vector<std::uint32_t> cols;
  std::vector<std::uint64_t> vals;
  void clear() {
    cols.clear();
    vals.clear();
  }
};

// Converts a row of m; false when p divides a denominator.
bool convert(const SparseRow& row, const Field& f, ModRow& out) {
  out.clear();
  for (const auto& [c, q] : row) {
    std::uint64_t v = 0;
    if (!residue(q, f, v)) return false;
    if (v != 0) {
      out.cols.push_back(c);
      out.vals.push_back(v);
    }
  }
  return true;
}

bool denominators_ok(const SparseRow& row, const Field& f) {
  for (const auto& entry : row) {
    const fmpz* den = fmpq_denref(entry.second.get());
    if (!fmpz_is_one(den) && fmpz_fdiv_ui(den, f.p) == 0) return false;
  }
  return true;
}

// ---------------------------------------------------------------------------------------------------------------------
// Row echelon form modulo p. Each pivot row has the entry 1 at its pivot column, its first column; only the entries
// after the pivot are stored, negated, in one arena.

struct Echelon {
  explicit Echelon(std::uint32_t n) : columns(n), of_col(n, kNone), begin(1, 0) {}

  std::uint32_t rank() const { return static_cast<std::uint32_t>(col.size()); }

  void add(const ModRow& row, std::uint32_t from, const Field& f) {
    const std::uint64_t inv = f.inv(row.vals[0]);
    const std::uint64_t inv_pre = n_mulmod_precomp_shoup(inv, f.p);
    of_col[row.cols[0]] = rank();
    col.push_back(row.cols[0]);
    source.push_back(from);
    for (std::size_t k = 1; k < row.cols.size(); ++k) {
      ent_col.push_back(row.cols[k]);
      ent_neg.push_back(f.p - n_mulmod_shoup(inv, row.vals[k], inv_pre, f.p));
    }
    begin.push_back(ent_col.size());
  }

  std::uint32_t columns;
  std::vector<std::uint32_t> of_col;   // the pivot index of each column, or kNone
  std::vector<std::uint32_t> col;      // the pivot column of each pivot
  std::vector<std::uint32_t> source;   // the row of m that produced each pivot
  std::vector<std::uint64_t> begin;    // pivot k owns arena entries [begin[k], begin[k + 1])
  std::vector<std::uint32_t> ent_col;
  std::vector<std::uint64_t> ent_neg;  // minus the entry, mod p
};

// A dense accumulator for one row, with a two-level bitset of the columns that may be nonzero.
class Accumulator {
 public:
  explicit Accumulator(std::uint32_t n)
      : acc_(n, 0), bits_((static_cast<std::size_t>(n) + 63) / 64, 0), top_((bits_.size() + 63) / 64, 0),
        low_(top_.size()) {}

  void scatter(const ModRow& row) {
    for (std::size_t k = 0; k < row.cols.size(); ++k) {
      acc_[row.cols[k]] = row.vals[k];
      mark(row.cols[k]);
    }
    if (!row.cols.empty()) low_ = std::min(low_, static_cast<std::size_t>(row.cols[0]) >> 12);
  }

  // Reduces the scattered row against e, column by column in increasing order, and appends what remains (entries at
  // columns without a pivot) to out. Leaves the accumulator empty.
  void reduce(const Echelon& e, const Field& f, ModRow& out) {
    const std::uint64_t p = f.p;
    const std::size_t nt = top_.size();
    std::size_t t = low_;
    for (;;) {
      while (t < nt && top_[t] == 0) ++t;
      if (t >= nt) break;
      const std::size_t w = (t << 6) + static_cast<std::size_t>(std::countr_zero(top_[t]));
      std::uint64_t& word = bits_[w];
      const std::uint32_t c = static_cast<std::uint32_t>((w << 6) + static_cast<std::size_t>(std::countr_zero(word)));
      word &= word - 1;
      if (word == 0) top_[t] &= top_[t] - 1;
      const std::uint64_t a = acc_[c];
      if (a == 0) continue;
      acc_[c] = 0;
      const std::uint32_t k = e.of_col[c];
      if (k == kNone) {
        out.cols.push_back(c);
        out.vals.push_back(a);
        continue;
      }
      // Pivot rows only have entries after their pivot, so every column marked here lies ahead of c.
      const std::uint64_t a_pre = n_mulmod_precomp_shoup(a, p);
      const std::uint32_t* cols = e.ent_col.data();
      const std::uint64_t* vals = e.ent_neg.data();
      for (std::uint64_t i = e.begin[k], end = e.begin[k + 1]; i < end; ++i) {
        const std::uint32_t j = cols[i];
        const std::uint64_t s = acc_[j] + n_mulmod_shoup(a, vals[i], a_pre, p);
        acc_[j] = s >= p ? s - p : s;
        mark(j);
      }
    }
    low_ = nt;
  }

 private:
  void mark(std::uint32_t j) {
    const std::size_t w = j >> 6;
    if (bits_[w] == 0) top_[w >> 6] |= std::uint64_t{1} << (w & 63);
    bits_[w] |= std::uint64_t{1} << (j & 63);
  }

  std::vector<std::uint64_t> acc_;
  std::vector<std::uint64_t> bits_;
  std::vector<std::uint64_t> top_;
  std::size_t low_;  // no top word below this one is nonzero
};

// The rows to eliminate, shortest first and then by index. A fill-reducing heuristic only: the pivot columns, the rank
// and the null space do not depend on the order.
std::vector<std::uint32_t> processing_order(const SparseMatrix& m, std::span<const std::uint32_t> rows) {
  std::size_t longest = 0;
  for (const std::uint32_t r : rows) longest = std::max(longest, m.row(r).size());
  std::vector<std::size_t> start(longest + 2, 0);
  for (const std::uint32_t r : rows) ++start[m.row(r).size() + 1];
  for (std::size_t k = 1; k < start.size(); ++k) start[k] += start[k - 1];
  std::vector<std::uint32_t> order(rows.size());
  for (const std::uint32_t r : rows) order[start[m.row(r).size()]++] = r;
  return order;
}

// Runs body(0), ..., body(threads - 1) concurrently; the first exception of any of them is rethrown after all finish.
template <class Body>
void run_threads(int threads, Body&& body) {
  if (threads <= 1) {
    body(0);
    return;
  }
  std::exception_ptr error;
  std::mutex error_lock;
  auto guarded = [&](int t) {
    try {
      body(t);
    } catch (...) {
      const std::lock_guard<std::mutex> hold(error_lock);
      if (!error) error = std::current_exception();
    }
  };
  std::vector<std::thread> pool;
  pool.reserve(static_cast<std::size_t>(threads - 1));
  try {
    for (int t = 1; t < threads; ++t) pool.emplace_back(guarded, t);
  } catch (...) {
    for (std::thread& th : pool) th.join();
    throw;
  }
  guarded(0);
  for (std::thread& th : pool) th.join();
  if (error) std::rethrow_exception(error);
}

// Eliminates the rows of m listed in order, modulo f, into e. Returns false when p divides a denominator of one of
// those rows. Once the rank equals the number of columns the remaining rows reduce to zero: they are skipped, and only
// their denominators are checked when check_rest is set.
bool eliminate(const SparseMatrix& m, const std::vector<std::uint32_t>& order, const Field& f, int threads,
               Echelon& e, bool check_rest) {
  const std::uint32_t n = e.columns;
  std::size_t pos = 0;
  auto finish_rest = [&]() {
    if (!check_rest) return true;
    for (; pos < order.size(); ++pos) {
      if (!denominators_ok(m.row(order[pos]), f)) return false;
    }
    return true;
  };

  if (threads <= 1) {
    Accumulator acc(n);
    ModRow in, out;
    for (; pos < order.size(); ++pos) {
      if (e.rank() == n) return finish_rest();
      if (!convert(m.row(order[pos]), f, in)) return false;
      if (in.cols.empty()) continue;
      acc.scatter(in);
      out.clear();
      acc.reduce(e, f, out);
      if (!out.cols.empty()) e.add(out, order[pos], f);
    }
    return true;
  }

  // Blocks of rows: every thread reduces rows of the block against the pivots found before the block (read only);
  // then, in row order, each survivor is reduced against the pivots added in this block and becomes a pivot itself.
  // The result is the same as one row at a time.
  std::vector<Accumulator> accs;
  accs.reserve(static_cast<std::size_t>(threads));
  for (int t = 0; t < threads; ++t) accs.emplace_back(n);
  std::vector<ModRow> ins(static_cast<std::size_t>(threads));
  std::vector<ModRow> slots;
  ModRow scratch;
  std::size_t block = 256 * static_cast<std::size_t>(threads);
  constexpr std::size_t kMinBlock = 64, kMaxBlock = std::size_t{1} << 16, kChunk = 16;
  constexpr std::size_t kEntryBudget = std::size_t{1} << 22;
  while (pos < order.size()) {
    if (e.rank() == n) return finish_rest();
    const std::size_t count = std::min(block, order.size() - pos);
    if (slots.size() < count) slots.resize(count);
    std::atomic<std::size_t> next{0};
    std::atomic<bool> bad{false};
    run_threads(threads, [&](int t) {
      Accumulator& acc = accs[static_cast<std::size_t>(t)];
      ModRow& in = ins[static_cast<std::size_t>(t)];
      for (;;) {
        const std::size_t first = next.fetch_add(kChunk, std::memory_order_relaxed);
        if (first >= count) break;
        const std::size_t last = std::min(first + kChunk, count);
        for (std::size_t k = first; k < last; ++k) {
          ModRow& out = slots[k];
          out.clear();
          if (!convert(m.row(order[pos + k]), f, in)) {
            bad.store(true, std::memory_order_relaxed);
            continue;
          }
          if (in.cols.empty()) continue;
          acc.scatter(in);
          acc.reduce(e, f, out);
        }
      }
    });
    if (bad.load()) return false;
    const std::uint32_t rank_before = e.rank();
    std::size_t entries = 0;
    for (std::size_t k = 0; k < count; ++k) {
      ModRow& row = slots[k];
      if (row.cols.empty()) continue;
      entries += row.cols.size();
      if (e.rank() == n) break;
      if (e.rank() > rank_before) {
        bool hit = false;
        for (const std::uint32_t c : row.cols) {
          if (e.of_col[c] != kNone) {
            hit = true;
            break;
          }
        }
        if (hit) {
          accs[0].scatter(row);
          scratch.clear();
          accs[0].reduce(e, f, scratch);
          std::swap(row, scratch);
          if (row.cols.empty()) continue;
        }
      }
      e.add(row, order[pos + k], f);
    }
    pos += count;
    if (entries > kEntryBudget) {
      block = std::max(kMinBlock, block / 2);
    } else if (entries < kEntryBudget / 4) {
      block = std::min(kMaxBlock, block * 2);
    }
  }
  return true;
}

std::vector<std::uint32_t> all_rows(const SparseMatrix& m) {
  std::vector<std::uint32_t> rows(m.rows());
  for (std::uint32_t r = 0; r < m.rows(); ++r) rows[r] = r;
  return rows;
}

// ---------------------------------------------------------------------------------------------------------------------
// The canonical null basis modulo p: for each free column f (a column without a pivot), the vector with 1 at f, 0 at
// the other free columns, and the pivot columns solved by back substitution. Its entries can be nonzero only at f and
// at pivot columns before f; those are the residues, listed vector by vector, pivot columns increasing.

struct ModularNull {
  std::uint32_t rank = 0;
  std::vector<std::uint32_t> pivots;  // increasing
  std::vector<std::uint32_t> free;    // increasing
  std::vector<std::size_t> offset;    // vector t owns residues [offset[t], offset[t + 1])
  std::vector<std::uint64_t> residues;
};

ModularNull null_modulo(const Echelon& e, const Field& f) {
  ModularNull out;
  const std::uint32_t n = e.columns;
  out.rank = e.rank();
  std::vector<std::uint32_t> index(n, kNone);  // position among the pivots or among the free columns
  for (std::uint32_t c = 0; c < n; ++c) {
    if (e.of_col[c] != kNone) {
      index[c] = static_cast<std::uint32_t>(out.pivots.size());
      out.pivots.push_back(c);
    } else {
      index[c] = static_cast<std::uint32_t>(out.free.size());
      out.free.push_back(c);
    }
  }
  const std::size_t k = out.free.size();
  out.offset.assign(k + 1, 0);
  for (std::size_t t = 0; t < k; ++t) {
    const std::size_t before = static_cast<std::size_t>(
        std::lower_bound(out.pivots.begin(), out.pivots.end(), out.free[t]) - out.pivots.begin());
    out.offset[t + 1] = out.offset[t] + before;
  }
  if (out.offset[k] == 0) return out;
  // x[i * k + t]: vector t at the i-th pivot column. Pivot rows are processed from the last pivot column down.
  const std::uint64_t p = f.p;
  std::vector<std::uint64_t> x(out.pivots.size() * k, 0);
  for (std::size_t i = out.pivots.size(); i-- > 0;) {
    const std::uint32_t c = out.pivots[i];
    const std::uint32_t pk = e.of_col[c];
    const std::size_t t0 = static_cast<std::size_t>(
        std::upper_bound(out.free.begin(), out.free.end(), c) - out.free.begin());
    if (t0 == k) continue;
    std::uint64_t* row = &x[i * k];
    for (std::uint64_t a = e.begin[pk]; a < e.begin[pk + 1]; ++a) {
      const std::uint32_t j = e.ent_col[a];
      const std::uint64_t v = e.ent_neg[a];
      if (e.of_col[j] == kNone) {  // a free column: only vector index[j] is nonzero there, with 1
        const std::size_t t = index[j];
        const std::uint64_t s = row[t] + v;
        row[t] = s >= p ? s - p : s;
        continue;
      }
      const std::uint64_t* other = &x[static_cast<std::size_t>(index[j]) * k];
      const std::uint64_t v_pre = n_mulmod_precomp_shoup(v, p);
      for (std::size_t t = t0; t < k; ++t) {
        if (other[t] == 0) continue;
        const std::uint64_t s = row[t] + n_mulmod_shoup(v, other[t], v_pre, p);
        row[t] = s >= p ? s - p : s;
      }
    }
  }
  out.residues.resize(out.offset[k]);
  for (std::size_t t = 0; t < k; ++t) {
    for (std::size_t i = 0; i < out.offset[t + 1] - out.offset[t]; ++i) out.residues[out.offset[t] + i] = x[i * k + t];
  }
  return out;
}

// Better means: a larger rank, or the same rank with free columns that are later (lexicographically larger). Modulo
// any prime the prefix ranks are at most those over Q, so the true free columns are the latest among the primes of
// full rank.
int compare(const ModularNull& a, const ModularNull& b) {
  if (a.rank != b.rank) return a.rank < b.rank ? -1 : 1;
  if (a.free == b.free) return 0;
  return a.free < b.free ? -1 : 1;
}

// A vector of fmpz with automatic cleanup.
class FmpzArray {
 public:
  explicit FmpzArray(std::size_t n) : v_(n, 0) {}
  FmpzArray(const FmpzArray&) = delete;
  FmpzArray& operator=(const FmpzArray&) = delete;
  ~FmpzArray() {
    for (fmpz& x : v_) fmpz_clear(&x);
  }
  fmpz* operator[](std::size_t i) { return &v_[i]; }
  const fmpz* operator[](std::size_t i) const { return &v_[i]; }
  std::size_t size() const { return v_.size(); }

 private:
  std::vector<fmpz> v_;
};

class Fmpz {
 public:
  Fmpz() { fmpz_init(v_); }
  Fmpz(const Fmpz&) = delete;
  Fmpz& operator=(const Fmpz&) = delete;
  ~Fmpz() { fmpz_clear(v_); }
  fmpz* get() { return v_; }
  const fmpz* get() const { return v_; }

 private:
  fmpz_t v_;
};

// CRT accumulation of the residues of one null basis structure, with rational reconstruction.
class Lifting {
 public:
  explicit Lifting(const ModularNull& first, std::uint64_t p) : shape_(first), values_(first.residues.size()) {
    for (std::size_t i = 0; i < values_.size(); ++i) fmpz_set_ui(values_[i], first.residues[i]);
    fmpz_set_ui(modulus_.get(), p);
    shape_.residues.clear();  // the lifted values live in values_
    shape_.residues.shrink_to_fit();
  }

  const ModularNull& shape() const { return shape_; }

  // Adds the residues modulo another prime: x <- x + M ((r - x) M^-1 mod p).
  void combine(const ModularNull& next, const Field& f) {
    const std::uint64_t m_inv = f.inv(fmpz_fdiv_ui(modulus_.get(), f.p));
    for (std::size_t i = 0; i < values_.size(); ++i) {
      const std::uint64_t x = fmpz_fdiv_ui(values_[i], f.p);
      const std::uint64_t d = nmod_sub(next.residues[i], x, f.mod);
      if (d != 0) fmpz_addmul_ui(values_[i], modulus_.get(), f.mul(d, m_inv));
    }
    fmpz_mul_ui(modulus_.get(), modulus_.get(), f.p);
  }

  // Rational reconstruction of every residue; false if one fails.
  bool reconstruct(std::vector<Rational>& out) const {
    out.resize(values_.size());
    for (std::size_t i = 0; i < values_.size(); ++i) {
      if (fmpq_reconstruct_fmpz(out[i].get(), values_[i], modulus_.get()) == 0) return false;
    }
    return true;
  }

 private:
  ModularNull shape_;
  FmpzArray values_;
  Fmpz modulus_;
};

bool matches(const std::vector<Rational>& candidate, const ModularNull& residues, const Field& f) {
  for (std::size_t i = 0; i < candidate.size(); ++i) {
    std::uint64_t v = 0;
    if (!residue(candidate[i], f, v) || v != residues.residues[i]) return false;
  }
  return true;
}

// ---------------------------------------------------------------------------------------------------------------------
// Exact verification of m v = 0. Each candidate vector is scaled to an integer vector and stored by column; each row of
// m is scaled to integers and multiplied out, with 128-bit accumulators while every value fits in 64 bits (overflow
// checked) and fmpz otherwise.

class IntegerBasis {
 public:
  IntegerBasis(const ModularNull& shape, const std::vector<Rational>& values, std::uint32_t n)
      : vectors_(shape.free.size()), col_begin_(static_cast<std::size_t>(n) + 1, 0), values_(count(shape, values)) {
    const std::size_t k = shape.free.size();
    // Per vector: the lcm of the denominators.
    std::vector<Fmpz> scale(k);
    for (std::size_t t = 0; t < k; ++t) {
      fmpz_one(scale[t].get());
      for (std::size_t i = shape.offset[t]; i < shape.offset[t + 1]; ++i) {
        fmpz_lcm(scale[t].get(), scale[t].get(), fmpq_denref(values[i].get()));
      }
    }
    // Count the entries of each column, then fill them in vector order.
    for (std::size_t t = 0; t < k; ++t) {
      ++col_begin_[shape.free[t] + 1];
      for (std::size_t i = shape.offset[t]; i < shape.offset[t + 1]; ++i) {
        if (!values[i].is_zero()) ++col_begin_[shape.pivots[i - shape.offset[t]] + 1];
      }
    }
    for (std::size_t c = 1; c < col_begin_.size(); ++c) col_begin_[c] += col_begin_[c - 1];
    std::vector<std::size_t> fill(col_begin_.begin(), col_begin_.end() - 1);
    vec_.resize(values_.size());
    small_.resize(values_.size());
    Fmpz tmp;
    auto put = [&](std::uint32_t c, std::size_t t, const fmpz* v) {
      const std::size_t at = fill[c]++;
      vec_[at] = static_cast<std::uint32_t>(t);
      fmpz_set(values_[at], v);
      if (fmpz_fits_si(v)) {
        small_[at] = fmpz_get_si(v);
      } else {
        all_small_ = false;
      }
    };
    for (std::size_t t = 0; t < k; ++t) {
      for (std::size_t i = shape.offset[t]; i < shape.offset[t + 1]; ++i) {
        if (values[i].is_zero()) continue;
        const fmpq* q = values[i].get();
        fmpz_divexact(tmp.get(), scale[t].get(), fmpq_denref(q));
        fmpz_mul(tmp.get(), tmp.get(), fmpq_numref(q));
        put(shape.pivots[i - shape.offset[t]], t, tmp.get());
      }
      put(shape.free[t], t, scale[t].get());
    }
  }

  std::size_t vectors() const { return vectors_; }
  std::size_t begin(std::uint32_t c) const { return col_begin_[c]; }
  std::size_t end(std::uint32_t c) const { return col_begin_[c + 1]; }
  std::uint32_t vec(std::size_t at) const { return vec_[at]; }
  std::int64_t small(std::size_t at) const { return small_[at]; }
  const fmpz* value(std::size_t at) const { return values_[at]; }
  bool all_small() const { return all_small_; }

 private:
  static std::size_t count(const ModularNull& shape, const std::vector<Rational>& values) {
    std::size_t total = shape.free.size();
    for (const Rational& v : values) total += v.is_zero() ? 0 : 1;
    return total;
  }

  std::size_t vectors_;
  std::vector<std::size_t> col_begin_;
  FmpzArray values_;
  std::vector<std::uint32_t> vec_;
  std::vector<std::int64_t> small_;
  bool all_small_ = true;
};

class RowChecker {
 public:
  explicit RowChecker(const IntegerBasis& basis)
      : basis_(basis), wide_(basis.vectors(), 0), exact_(basis.vectors()), touched_flag_(basis.vectors(), 0) {}

  // True when the row annihilates every vector exactly.
  bool check(const SparseRow& row) {
    if (basis_.all_small()) {
      const int fast = check_fast(row);
      if (fast >= 0) return fast == 1;
    }
    return check_exact(row);
  }

 private:
  // 1 or 0 for the answer, -1 when a value does not fit (then nothing is left behind).
  int check_fast(const SparseRow& row) {
    for (const auto& entry : row) {
      const fmpq* q = entry.second.get();
      if (!fmpz_is_one(fmpq_denref(q)) || COEFF_IS_MPZ(*fmpq_numref(q))) return -1;
    }
    bool overflow = false;
    for (const auto& [c, q] : row) {
      const __int128 a = static_cast<__int128>(*fmpq_numref(q.get()));
      for (std::size_t at = basis_.begin(c); at < basis_.end(c); ++at) {
        const std::uint32_t t = basis_.vec(at);
        if (!touched_flag_[t]) {
          touched_flag_[t] = 1;
          touched_.push_back(t);
        }
        const __int128 product = a * static_cast<__int128>(basis_.small(at));
        if (__builtin_add_overflow(wide_[t], product, &wide_[t])) overflow = true;
      }
      if (overflow) break;
    }
    bool zero = true;
    for (const std::uint32_t t : touched_) {
      if (wide_[t] != 0) zero = false;
      wide_[t] = 0;
      touched_flag_[t] = 0;
    }
    touched_.clear();
    if (overflow) return -1;
    return zero ? 1 : 0;
  }

  bool check_exact(const SparseRow& row) {
    // Scale the row to integers by the lcm of its denominators.
    fmpz_one(lcm_.get());
    for (const auto& entry : row) fmpz_lcm(lcm_.get(), lcm_.get(), fmpq_denref(entry.second.get()));
    for (const auto& [c, q] : row) {
      if (basis_.begin(c) == basis_.end(c)) continue;
      fmpz_divexact(coef_.get(), lcm_.get(), fmpq_denref(q.get()));
      fmpz_mul(coef_.get(), coef_.get(), fmpq_numref(q.get()));
      for (std::size_t at = basis_.begin(c); at < basis_.end(c); ++at) {
        const std::uint32_t t = basis_.vec(at);
        if (!touched_flag_[t]) {
          touched_flag_[t] = 1;
          touched_.push_back(t);
        }
        fmpz_addmul(exact_[t], coef_.get(), basis_.value(at));
      }
    }
    bool zero = true;
    for (const std::uint32_t t : touched_) {
      if (!fmpz_is_zero(exact_[t])) zero = false;
      fmpz_zero(exact_[t]);
      touched_flag_[t] = 0;
    }
    touched_.clear();
    return zero;
  }

  const IntegerBasis& basis_;
  std::vector<__int128> wide_;
  FmpzArray exact_;
  std::vector<std::uint8_t> touched_flag_;
  std::vector<std::uint32_t> touched_;
  Fmpz lcm_, coef_;
};

// The rows of m (increasing) that some candidate vector does not satisfy exactly.
std::vector<std::uint32_t> failing_rows(const SparseMatrix& m, const IntegerBasis& basis, int threads) {
  const std::uint32_t rows = m.rows();
  const int parts = std::max(1, std::min<int>(threads, static_cast<int>(rows / 4096) + 1));
  std::vector<std::vector<std::uint32_t>> found(static_cast<std::size_t>(parts));
  run_threads(parts, [&](int t) {
    RowChecker checker(basis);
    const std::uint64_t lo = static_cast<std::uint64_t>(rows) * static_cast<std::uint64_t>(t) / static_cast<std::uint64_t>(parts);
    const std::uint64_t hi = static_cast<std::uint64_t>(rows) * static_cast<std::uint64_t>(t + 1) / static_cast<std::uint64_t>(parts);
    for (std::uint64_t r = lo; r < hi; ++r) {
      if (!checker.check(m.row(static_cast<std::uint32_t>(r)))) found[static_cast<std::size_t>(t)].push_back(static_cast<std::uint32_t>(r));
    }
  });
  std::vector<std::uint32_t> out;
  for (const auto& part : found) out.insert(out.end(), part.begin(), part.end());
  return out;
}

std::vector<std::vector<Rational>> dense_basis(const ModularNull& shape, const std::vector<Rational>& values,
                                               std::uint32_t n) {
  std::vector<std::vector<Rational>> out(shape.free.size());
  for (std::size_t t = 0; t < shape.free.size(); ++t) {
    std::vector<Rational>& v = out[t];
    v.resize(n);
    v[shape.free[t]] = Rational(1);
    for (std::size_t i = shape.offset[t]; i < shape.offset[t + 1]; ++i) {
      if (!values[i].is_zero()) v[shape.pivots[i - shape.offset[t]]] = values[i];
    }
  }
  return out;
}

}  // namespace

std::uint32_t rank_mod_p(const SparseMatrix& m, std::uint64_t p, int threads) {
  if (p <= 2 || p >= (std::uint64_t{1} << 63) || !n_is_prime(p)) {
    throw std::invalid_argument("rank_mod_p: p must be a prime with 2 < p < 2^63");
  }
  const Field f(p);
  Echelon e(m.columns());
  if (!eliminate(m, processing_order(m, all_rows(m)), f, std::max(1, threads), e, true)) {
    throw std::domain_error("rank_mod_p: p divides a denominator");
  }
  return e.rank();
}

std::vector<std::vector<Rational>> nullspace(const SparseMatrix& m, int threads) {
  const std::uint32_t n = m.columns();
  threads = std::max(1, threads);
  if (n == 0) return {};

  // One full pass modulo a prime: its pivot rows span the row space modulo p, and usually over Q.
  std::vector<std::uint32_t> subset;
  {
    PrimeSequence primes;
    const std::vector<std::uint32_t> order = processing_order(m, all_rows(m));
    for (;;) {
      const Field f(primes.next());
      Echelon e(n);
      if (!eliminate(m, order, f, threads, e, false)) continue;
      if (e.rank() == n) return {};  // the rank over Q is at least the rank modulo p
      subset = e.source;
      std::sort(subset.begin(), subset.end());
      break;
    }
  }

  constexpr int kMaxPrimes = 1 << 14;
  for (;;) {
    // The canonical null basis of the selected rows, lifted from several primes.
    const std::vector<std::uint32_t> order = processing_order(m, subset);
    PrimeSequence primes;
    std::optional<Lifting> lifting;
    std::vector<Rational> candidate;
    bool have_candidate = false;
    bool grew = false;
    for (int used = 0; !grew; ++used) {
      if (used == kMaxPrimes) throw std::runtime_error("nullspace: no lift after the maximum number of primes");
      const Field f(primes.next());
      Echelon e(n);
      if (!eliminate(m, order, f, threads, e, false)) continue;
      if (e.rank() == n) return {};
      ModularNull here = null_modulo(e, f);
      bool verify = false;
      const int order_vs = lifting ? compare(here, lifting->shape()) : 1;
      if (order_vs < 0) continue;  // a prime that loses rank on these rows
      if (order_vs > 0) {
        lifting.emplace(here, f.p);
        have_candidate = lifting->reconstruct(candidate);
        // A candidate made of 0 and 1 only (no residues to lift) needs no confirmation.
        verify = have_candidate && here.residues.empty();
      } else if (have_candidate && matches(candidate, here, f)) {
        verify = true;
      } else {
        lifting->combine(here, f);
        have_candidate = lifting->reconstruct(candidate);
      }
      if (!verify) continue;
      const IntegerBasis basis(lifting->shape(), candidate, n);
      const std::vector<std::uint32_t> failing = failing_rows(m, basis, threads);
      if (failing.empty()) return dense_basis(lifting->shape(), candidate, n);
      bool selected_fails = false;
      for (const std::uint32_t r : failing) {
        if (std::binary_search(subset.begin(), subset.end(), r)) {
          selected_fails = true;
          break;
        }
      }
      if (selected_fails) {
        // The reconstruction is wrong for the selected rows: lift with more primes.
        if (!here.residues.empty() && compare(here, lifting->shape()) == 0 && have_candidate) {
          lifting->combine(here, f);
          have_candidate = lifting->reconstruct(candidate);
        } else {
          have_candidate = false;
        }
        continue;
      }
      // The selected rows do not span the row space over Q: add the rows that fail and start again.
      std::vector<std::uint32_t> grown;
      grown.reserve(subset.size() + failing.size());
      std::set_union(subset.begin(), subset.end(), failing.begin(), failing.end(), std::back_inserter(grown));
      subset = std::move(grown);
      grew = true;
    }
  }
}

}  // namespace mqm::exact
