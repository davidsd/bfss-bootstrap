// Graded Weyl symbols and the Moyal product (weyl.h).
//
// The product of two symbols is a sum over pairs of terms (u from f, v from g). For one pair, the bosonic and the
// fermionic contractions factorise, because boson symbols are even and omega pairs bosons with bosons and fermions with
// fermions only:
//   - bosons: k_ab contractions of a (exponent m_a in u) with b (exponent n_b in v) weigh
//       (omega(a, b) / 2)^k_ab / k_ab!  times  m_a! / (m_a - sum_b k_ab)!  times  n_b! / (n_b - sum_a k_ab)!;
//   - fermions: a partial matching {(a_r, b_r)} of the fermions of u with those of v weighs prod_r omega(a_r, b_r) / 2.
//     Pairing a_r with b_r at the same depth (weyl.h) makes the contracted middle a product of even blocks
//     theta_{a_r} theta_{b_r}, so the term is the Grassmann product u v rearranged as
//     (theta_{a_1} theta_{b_1}) ... (theta_{a_k} theta_{b_k}) times the remaining symbols in increasing order, with
//     the blocks replaced by one. Its sign is the parity of that rearrangement of the fermion positions.
// Each matching set is enumerated once, which accounts for the 1/n! of the series.
//
// For terms of parities |u|, |v|, the term with k contractions of v * u is (-1)^(k + |u||v|) times that of u * v, so
// the graded commutator keeps exactly the odd-k terms of f * g, twice. It never forms the k = 0 terms, and visits only
// the pairs of terms that share a contractible component (an index of g's terms by component finds them).
//
// Terms are accumulated in hash tables keyed by the packed monomial and parameter exponents, with Gaussian rational
// values, so no term pair allocates once the scratch buffers have grown. Work is split over the terms of f; each
// thread has one table per output shard (chosen by the key's hash). Shard by shard, in parallel, the threads' tables
// are summed and sorted; the sorted shards are merged and the terms built in parallel. Exact sums do not depend on the
// order, and the result is in the canonical order, so the thread count changes only the wall time.
#include "algebra/weyl.h"

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace mqm::algebra {

using exact::Exponents;
using exact::ParamPoly;
using exact::QI;
using exact::Rational;
using Term = std::pair<Monomial, ParamPoly>;

// ---------------------------------------------------------------------------------------------------------------------
// Monomial and Symbol
// ---------------------------------------------------------------------------------------------------------------------

int Monomial::degree() const {
  std::uint64_t d = fermions.size();
  for (const auto& b : bosons) d += b.second;
  return static_cast<int>(d);
}

namespace {

// Brings a monomial to canonical form: bosons sorted with equal components merged and zero exponents dropped,
// fermions sorted. Returns the sign of the fermion reordering, or 0 when a fermion repeats (the symbol vanishes).
int canonicalize(Monomial& m) {
  auto& bos = m.bosons;
  if (!std::is_sorted(bos.begin(), bos.end(), [](const auto& x, const auto& y) { return x.first < y.first; })) {
    std::sort(bos.begin(), bos.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
  }
  std::size_t w = 0;
  for (std::size_t r = 0; r < bos.size(); ++r) {
    if (w > 0 && bos[w - 1].first == bos[r].first) {
      bos[w - 1].second += bos[r].second;
    } else {
      bos[w++] = bos[r];
    }
  }
  bos.resize(w);
  bos.erase(std::remove_if(bos.begin(), bos.end(), [](const auto& x) { return x.second == 0; }), bos.end());

  auto& fer = m.fermions;
  int sign = 1;
  for (std::size_t i = 1; i < fer.size(); ++i) {   // insertion sort, one sign flip per transposition
    std::uint32_t x = fer[i];
    std::size_t j = i;
    while (j > 0 && fer[j - 1] > x) {
      fer[j] = fer[j - 1];
      --j;
      sign = -sign;
    }
    fer[j] = x;
  }
  for (std::size_t i = 1; i < fer.size(); ++i) {
    if (fer[i] == fer[i - 1]) return 0;
  }
  return sign;
}

bool monomial_less(const Term& x, const Term& y) { return x.first < y.first; }

}  // namespace

Symbol Symbol::constant(ParamPoly c) {
  Symbol s;
  if (!c.is_zero()) s.terms_.emplace_back(Monomial{}, std::move(c));
  return s;
}

int Symbol::parity() const {
  bool even = false, odd = false;
  for (const auto& t : terms_) {
    if (t.first.odd()) {
      odd = true;
    } else {
      even = true;
    }
  }
  if (even && odd) return 0;
  return odd ? -1 : 1;
}

namespace {

// a + sign * b for sorted term lists.
std::vector<Term> merge_terms(std::vector<Term>&& a, const std::vector<Term>& b, int sign) {
  std::vector<Term> out;
  out.reserve(a.size() + b.size());
  std::size_t i = 0, j = 0;
  while (i < a.size() || j < b.size()) {
    if (j == b.size() || (i < a.size() && a[i].first < b[j].first)) {
      out.push_back(std::move(a[i++]));
    } else if (i == a.size() || b[j].first < a[i].first) {
      out.emplace_back(b[j].first, sign > 0 ? b[j].second : -b[j].second);
      ++j;
    } else {
      if (sign > 0) {
        a[i].second += b[j].second;
      } else {
        a[i].second -= b[j].second;
      }
      if (!a[i].second.is_zero()) out.push_back(std::move(a[i]));
      ++i;
      ++j;
    }
  }
  return out;
}

}  // namespace

Symbol& Symbol::operator+=(const Symbol& b) {
  if (&b == this) {
    const Symbol copy = b;
    return *this += copy;
  }
  terms_ = merge_terms(std::move(terms_), b.terms_, 1);
  return *this;
}

Symbol& Symbol::operator-=(const Symbol& b) {
  if (&b == this) {
    terms_.clear();
    return *this;
  }
  terms_ = merge_terms(std::move(terms_), b.terms_, -1);
  return *this;
}

Symbol& Symbol::operator*=(const ParamPoly& c) {
  if (c.is_zero()) {
    terms_.clear();
    return *this;
  }
  for (auto& t : terms_) t.second *= c;
  terms_.erase(std::remove_if(terms_.begin(), terms_.end(), [](const Term& t) { return t.second.is_zero(); }),
               terms_.end());
  return *this;
}

Symbol Symbol::operator-() const {
  Symbol s = *this;
  for (auto& t : s.terms_) t.second = -t.second;
  return s;
}

bool operator==(const Symbol& a, const Symbol& b) { return a.terms_ == b.terms_; }

Symbol Symbol::from_terms(std::vector<std::pair<Monomial, ParamPoly>> terms) {
  std::size_t w = 0;
  for (std::size_t r = 0; r < terms.size(); ++r) {
    if (terms[r].second.is_zero()) continue;
    const int sign = canonicalize(terms[r].first);
    if (sign == 0) continue;
    if (sign < 0) terms[r].second = -terms[r].second;
    if (w != r) terms[w] = std::move(terms[r]);
    ++w;
  }
  terms.resize(w);
  if (!std::is_sorted(terms.begin(), terms.end(), monomial_less)) {
    std::sort(terms.begin(), terms.end(), monomial_less);
  }
  Symbol s;
  s.terms_.reserve(terms.size());
  for (auto& t : terms) {
    if (!s.terms_.empty() && s.terms_.back().first == t.first) {
      s.terms_.back().second += t.second;
    } else {
      s.terms_.push_back(std::move(t));
    }
  }
  s.terms_.erase(std::remove_if(s.terms_.begin(), s.terms_.end(), [](const Term& t) { return t.second.is_zero(); }),
                 s.terms_.end());
  return s;
}

// ---------------------------------------------------------------------------------------------------------------------
// The product engine
// ---------------------------------------------------------------------------------------------------------------------

namespace {

enum class Keep { all, odd };

// A symbol unpacked into flat arrays for the inner loops. Coefficients are split into their parameter monomials.
struct Flat {
  struct Coef {
    std::uint32_t e_off = 0, e_len = 0;   // into exps
    QI c;
  };
  struct Entry {
    std::uint32_t b_off, b_len;   // into bos, in (component, exponent) pairs
    std::uint32_t f_off, f_len;   // into fer
    std::uint32_t c_off, c_len;   // into coefs
  };
  std::vector<std::uint32_t> bos;
  std::vector<std::uint32_t> fer;
  std::vector<int> exps;
  std::vector<Coef> coefs;
  std::vector<Entry> terms;

  std::uint32_t bcomp(const Entry& t, std::uint32_t x) const { return bos[2 * (t.b_off + x)]; }
  std::uint32_t bexp(const Entry& t, std::uint32_t x) const { return bos[2 * (t.b_off + x) + 1]; }
  std::uint32_t fcomp(const Entry& t, std::uint32_t i) const { return fer[t.f_off + i]; }
};

void check_component(const ComponentTable& table, std::uint32_t c, bool want_fermion) {
  if (c >= table.size()) {
    throw std::out_of_range("weyl: component " + std::to_string(c) + " is not in the component table");
  }
  if (table.fermion(c) != want_fermion) {
    throw std::invalid_argument("weyl: component " + table.describe(c) + " stands as a " +
                                (want_fermion ? "fermion" : "boson") + " symbol but is not one");
  }
}

Flat flatten(const Symbol& s, const ComponentTable& table) {
  Flat f;
  f.terms.reserve(s.terms().size());
  for (const auto& [m, p] : s.terms()) {
    Flat::Entry t{};
    t.b_off = static_cast<std::uint32_t>(f.bos.size() / 2);
    t.b_len = static_cast<std::uint32_t>(m.bosons.size());
    for (const auto& [c, e] : m.bosons) {
      check_component(table, c, false);
      f.bos.push_back(c);
      f.bos.push_back(e);
    }
    t.f_off = static_cast<std::uint32_t>(f.fer.size());
    t.f_len = static_cast<std::uint32_t>(m.fermions.size());
    for (std::uint32_t c : m.fermions) {
      check_component(table, c, true);
      f.fer.push_back(c);
    }
    t.c_off = static_cast<std::uint32_t>(f.coefs.size());
    t.c_len = static_cast<std::uint32_t>(p.terms().size());
    for (const auto& [e, q] : p.terms()) {
      Flat::Coef k;
      k.e_off = static_cast<std::uint32_t>(f.exps.size());
      k.e_len = static_cast<std::uint32_t>(e.size());
      f.exps.insert(f.exps.end(), e.begin(), e.end());
      k.c = q;
      f.coefs.push_back(std::move(k));
    }
    f.terms.push_back(t);
  }
  return f;
}

inline std::uint64_t hash_word(std::uint64_t h, std::uint32_t w) {
  h ^= w;
  h *= 0x9E3779B97F4A7C15ULL;
  return h ^ (h >> 31);
}

inline std::uint64_t hash_finish(std::uint64_t h) {   // murmur3 fmix64
  h ^= h >> 33;
  h *= 0xFF51AFD7ED558CCDULL;
  h ^= h >> 33;
  h *= 0xC4CEB9FE1A85EC53ULL;
  h ^= h >> 33;
  return h;
}

// Open-addressing table from packed keys to Gaussian rationals. Keys live in one arena.
// A key is [nb, c_1, e_1, ..., c_nb, e_nb, nf, f_1, ..., f_nf, x_1, ..., x_np] with x the parameter exponents.
class Accumulator {
 public:
  QI& at(const std::uint32_t* key, std::uint32_t len, std::uint64_t hash) {
    if ((entries_.size() + 1) * 2 > slots_.size()) grow();
    const std::size_t mask = slots_.size() - 1;
    std::size_t pos = static_cast<std::size_t>(hash) & mask;
    for (;;) {
      const std::uint32_t s = slots_[pos];
      if (s == 0) {
        Entry e{hash, arena_.size(), len};
        arena_.insert(arena_.end(), key, key + len);
        entries_.push_back(e);
        values_.emplace_back();
        slots_[pos] = static_cast<std::uint32_t>(entries_.size());
        return values_.back();
      }
      const Entry& e = entries_[s - 1];
      if (e.hash == hash && e.len == len && std::equal(key, key + len, arena_.begin() + static_cast<long>(e.off))) {
        return values_[s - 1];
      }
      pos = (pos + 1) & mask;
    }
  }

  std::size_t size() const { return entries_.size(); }
  const std::uint32_t* key(std::size_t i) const { return arena_.data() + entries_[i].off; }
  std::uint32_t key_length(std::size_t i) const { return entries_[i].len; }
  std::uint64_t hash(std::size_t i) const { return entries_[i].hash; }
  const QI& value(std::size_t i) const { return values_[i]; }

 private:
  struct Entry {
    std::uint64_t hash;
    std::size_t off;
    std::uint32_t len;
  };

  void grow() {
    const std::size_t n = slots_.empty() ? 1024 : slots_.size() * 2;
    if (entries_.size() >= 0xFFFFFFFFULL) throw std::length_error("weyl: too many terms in one product");
    slots_.assign(n, 0);
    const std::size_t mask = n - 1;
    for (std::size_t i = 0; i < entries_.size(); ++i) {
      std::size_t pos = static_cast<std::size_t>(entries_[i].hash) & mask;
      while (slots_[pos] != 0) pos = (pos + 1) & mask;
      slots_[pos] = static_cast<std::uint32_t>(i + 1);
    }
  }

  std::vector<std::uint32_t> arena_;
  std::vector<Entry> entries_;
  std::vector<QI> values_;
  std::vector<std::uint32_t> slots_;
};

struct Channel {
  std::uint32_t li, ri;   // boson entry or fermion position in the left and right term
  const QI* omega;        // omega(left component, right component), nonzero
};

// Per-thread state; every buffer is reused from one term pair to the next.
struct Worker {
  std::vector<Accumulator> shards;   // one per output shard, chosen by the high bits of the key hash
  std::vector<std::size_t> stamp;   // per right term: 1 + the left term that marked it
  std::vector<std::uint32_t> candidates;
  std::vector<Channel> bch, fch;
  std::vector<std::uint32_t> cap_l, cap_r;
  std::vector<char> used_l, used_r;
  std::vector<std::uint32_t> pairs;   // chosen fermion contractions, (left position, right position)
  std::vector<QI> factor;             // the contraction weight at each recursion depth
  std::vector<std::uint32_t> key;
  std::vector<std::uint32_t> seq;
  // The products of the two terms' parameter coefficients, built on the first emission of a term pair.
  bool coef_ready = false;
  std::vector<QI> coef;
  std::vector<std::uint32_t> coef_exps;   // per parameter pair: the summed exponents
  std::vector<std::uint32_t> coef_off, coef_len;
  std::vector<int> esum;
  QI tmp;
  const Flat::Entry* lt = nullptr;
  const Flat::Entry* rt = nullptr;
};

// The canonical order of terms (Monomial's operator<=>: bosons, then fermions, each lexicographic with a prefix first)
// on packed keys, then the parameter exponents, so that equal monomials end up adjacent.
bool key_less(const std::uint32_t* a, std::uint32_t la, const std::uint32_t* b, std::uint32_t lb) {
  const std::uint32_t na = a[0], nb = b[0];
  const std::uint32_t n = std::min(na, nb);
  for (std::uint32_t i = 0; i < n; ++i) {
    if (a[1 + 2 * i] != b[1 + 2 * i]) return a[1 + 2 * i] < b[1 + 2 * i];
    if (a[2 + 2 * i] != b[2 + 2 * i]) return a[2 + 2 * i] < b[2 + 2 * i];
  }
  if (na != nb) return na < nb;
  std::uint32_t pa = 1 + 2 * na, pb = 1 + 2 * nb;
  const std::uint32_t fa = a[pa++], fb = b[pb++];
  const std::uint32_t m = std::min(fa, fb);
  for (std::uint32_t i = 0; i < m; ++i) {
    if (a[pa + i] != b[pb + i]) return a[pa + i] < b[pb + i];
  }
  if (fa != fb) return fa < fb;
  pa += fa;
  pb += fb;
  for (; pa < la && pb < lb; ++pa, ++pb) {
    const int xa = static_cast<int>(a[pa]), xb = static_cast<int>(b[pb]);
    if (xa != xb) return xa < xb;
  }
  return pa == la && pb < lb;
}

// Runs fn(0), ..., fn(n - 1), each on its own thread when n > 1, and rethrows the first exception.
template <class Fn>
void parallel(std::size_t n, const Fn& fn) {
  if (n == 1) {
    fn(0);
    return;
  }
  std::vector<std::exception_ptr> errors(n);
  std::vector<std::thread> pool;
  pool.reserve(n);
  for (std::size_t t = 0; t < n; ++t) {
    pool.emplace_back([&fn, &errors, t] {
      try {
        fn(t);
      } catch (...) {
        errors[t] = std::current_exception();
      }
    });
  }
  for (auto& th : pool) th.join();
  for (auto& e : errors) {
    if (e) std::rethrow_exception(e);
  }
}

class Engine {
 public:
  Engine(const ComponentTable& table, const Symbol& f, const Symbol& g, Keep keep)
      : table_(table), keep_(keep), l_(flatten(f, table)), r_(flatten(g, table)) {
    // Index of the right terms by component.
    for (std::uint32_t j = 0; j < r_.terms.size(); ++j) {
      const Flat::Entry& t = r_.terms[j];
      for (std::uint32_t y = 0; y < t.b_len; ++y) index_.emplace_back(r_.bcomp(t, y), j);
      for (std::uint32_t y = 0; y < t.f_len; ++y) index_.emplace_back(r_.fcomp(t, y), j);
    }
    std::sort(index_.begin(), index_.end());
  }

  Symbol run(int threads) {
    const std::size_t nl = l_.terms.size();
    const std::size_t nr = r_.terms.size();
    if (nl == 0 || nr == 0) return Symbol();
    std::size_t nt = static_cast<std::size_t>(std::max(threads, 1));
    if (nl * nr < 4096) nt = 1;
    nt = std::min(nt, nl);
    // 1. Every thread takes chunks of f's terms and accumulates into its own shards.
    std::vector<Worker> workers(nt);
    for (auto& w : workers) w.shards.resize(nt);
    std::atomic<std::size_t> next{0};
    constexpr std::size_t chunk = 8;
    parallel(nt, [&](std::size_t t) {
      Worker& w = workers[t];
      w.stamp.assign(nr, 0);
      for (;;) {
        const std::size_t start = next.fetch_add(chunk);
        if (start >= nl) break;
        const std::size_t stop = std::min(start + chunk, nl);
        for (std::size_t i = start; i < stop; ++i) left_term(w, i);
      }
    });
    // 2. Shard s of every thread is summed into thread 0's shard s, and its nonzero entries are sorted in the
    //    canonical order of terms.
    std::vector<std::vector<std::uint32_t>> order(nt);
    parallel(nt, [&](std::size_t s) {
      Accumulator& total = workers[0].shards[s];
      for (std::size_t t = 1; t < nt; ++t) {
        {
          const Accumulator& part = workers[t].shards[s];
          for (std::size_t i = 0; i < part.size(); ++i) {
            if (part.value(i).is_zero()) continue;
            total.at(part.key(i), part.key_length(i), part.hash(i)) += part.value(i);
          }
        }
        workers[t].shards[s] = Accumulator();
      }
      std::vector<std::uint32_t>& idx = order[s];
      for (std::size_t i = 0; i < total.size(); ++i) {
        if (!total.value(i).is_zero()) idx.push_back(static_cast<std::uint32_t>(i));
      }
      std::sort(idx.begin(), idx.end(), [&total](std::uint32_t a, std::uint32_t b) {
        return key_less(total.key(a), total.key_length(a), total.key(b), total.key_length(b));
      });
    });
    // 3. The sorted shards are merged into one order.
    std::vector<std::pair<std::uint32_t, std::uint32_t>> merged;   // (shard, entry)
    {
      std::size_t n = 0;
      for (const auto& o : order) n += o.size();
      merged.reserve(n);
      std::vector<std::size_t> head(nt, 0);
      for (;;) {
        std::size_t best = nt;
        for (std::size_t s = 0; s < nt; ++s) {
          if (head[s] == order[s].size()) continue;
          if (best == nt) {
            best = s;
            continue;
          }
          const Accumulator& as = workers[0].shards[s];
          const Accumulator& ab = workers[0].shards[best];
          const std::uint32_t is = order[s][head[s]], ib = order[best][head[best]];
          if (key_less(as.key(is), as.key_length(is), ab.key(ib), ab.key_length(ib))) best = s;
        }
        if (best == nt) break;
        merged.emplace_back(static_cast<std::uint32_t>(best), order[best][head[best]++]);
      }
    }
    // 4. The terms are built in that order, in parallel.
    std::vector<Term> terms(merged.size());
    const QI two(2);
    parallel(nt, [&](std::size_t t) {
      const std::size_t lo = merged.size() * t / nt, hi = merged.size() * (t + 1) / nt;
      for (std::size_t k = lo; k < hi; ++k) {
        const Accumulator& acc = workers[0].shards[merged[k].first];
        const std::uint32_t i = merged[k].second;
        const std::uint32_t* key = acc.key(i);
        const std::uint32_t len = acc.key_length(i);
        Monomial& m = terms[k].first;
        std::uint32_t pos = 0;
        const std::uint32_t nb = key[pos++];
        m.bosons.reserve(nb);
        for (std::uint32_t b = 0; b < nb; ++b, pos += 2) m.bosons.emplace_back(key[pos], key[pos + 1]);
        const std::uint32_t nf = key[pos++];
        m.fermions.assign(key + pos, key + pos + nf);
        pos += nf;
        Exponents e;
        for (; pos < len; ++pos) e.push_back(static_cast<int>(key[pos]));
        QI v = acc.value(i);
        if (keep_ == Keep::odd) v *= two;
        terms[k].second = ParamPoly::monomial(std::move(e), std::move(v));
      }
    });
    // 5. The tables are freed first. The terms are sorted already; from_terms sums those that differ only in their
    //    parameter monomials.
    workers = std::vector<Worker>();
    merged = std::vector<std::pair<std::uint32_t, std::uint32_t>>();
    return Symbol::from_terms(std::move(terms));
  }

 private:
  void left_term(Worker& w, std::size_t i) {
    const Flat::Entry& lt = l_.terms[i];
    w.lt = &lt;
    w.candidates.clear();
    const std::size_t mark = i + 1;
    auto visit = [&](std::uint32_t a) {
      for (const auto& [b, omega] : table_.bracket_row(a)) {
        auto lo = std::lower_bound(index_.begin(), index_.end(), std::pair<std::uint32_t, std::uint32_t>(b, 0));
        for (; lo != index_.end() && lo->first == b; ++lo) {
          if (w.stamp[lo->second] != mark) {
            w.stamp[lo->second] = mark;
            w.candidates.push_back(lo->second);
          }
        }
      }
    };
    for (std::uint32_t x = 0; x < lt.b_len; ++x) visit(l_.bcomp(lt, x));
    for (std::uint32_t x = 0; x < lt.f_len; ++x) visit(l_.fcomp(lt, x));
    if (keep_ == Keep::all) {
      for (std::size_t j = 0; j < r_.terms.size(); ++j) term_pair(w, r_.terms[j], w.stamp[j] == mark);
    } else {
      for (std::uint32_t j : w.candidates) term_pair(w, r_.terms[j], true);
    }
  }

  void term_pair(Worker& w, const Flat::Entry& rt, bool may_contract) {
    const Flat::Entry& lt = *w.lt;
    w.rt = &rt;
    w.coef_ready = false;
    w.bch.clear();
    w.fch.clear();
    if (may_contract) {
      for (std::uint32_t x = 0; x < lt.b_len; ++x) {
        const auto& row = table_.bracket_row(l_.bcomp(lt, x));
        std::size_t p = 0;
        std::uint32_t y = 0;
        while (p < row.size() && y < rt.b_len) {
          const std::uint32_t b = r_.bcomp(rt, y);
          if (row[p].first < b) {
            ++p;
          } else if (b < row[p].first) {
            ++y;
          } else {
            w.bch.push_back({x, y, &row[p].second});
            ++p;
            ++y;
          }
        }
      }
      for (std::uint32_t x = 0; x < lt.f_len; ++x) {
        const auto& row = table_.bracket_row(l_.fcomp(lt, x));
        std::size_t p = 0;
        std::uint32_t y = 0;
        while (p < row.size() && y < rt.f_len) {
          const std::uint32_t b = r_.fcomp(rt, y);
          if (row[p].first < b) {
            ++p;
          } else if (b < row[p].first) {
            ++y;
          } else {
            w.fch.push_back({x, y, &row[p].second});
            ++p;
            ++y;
          }
        }
      }
    }
    if (keep_ == Keep::odd && w.bch.empty() && w.fch.empty()) return;
    w.cap_l.resize(lt.b_len);
    for (std::uint32_t x = 0; x < lt.b_len; ++x) w.cap_l[x] = l_.bexp(lt, x);
    w.cap_r.resize(rt.b_len);
    for (std::uint32_t y = 0; y < rt.b_len; ++y) w.cap_r[y] = r_.bexp(rt, y);
    w.used_l.assign(lt.f_len, 0);
    w.used_r.assign(rt.f_len, 0);
    w.pairs.clear();
    const std::size_t depth = w.bch.size() + w.fch.size() + 1;
    if (w.factor.size() < depth) w.factor.resize(depth);
    w.factor[0] = one_;
    boson_level(w, 0, 0, 0);
  }

  // Chooses k = 0, 1, ... contractions on boson channel c.
  void boson_level(Worker& w, std::size_t c, std::size_t depth, unsigned k) {
    if (c == w.bch.size()) {
      fermion_level(w, 0, depth, k);
      return;
    }
    boson_level(w, c + 1, depth, k);
    const Channel& ch = w.bch[c];
    const std::uint32_t cl = w.cap_l[ch.li];
    const std::uint32_t cr = w.cap_r[ch.ri];
    const std::uint32_t top = std::min(cl, cr);
    if (top == 0) return;
    QI f = w.factor[depth];
    for (std::uint32_t j = 1; j <= top; ++j) {
      // (omega/2)^j / j! times the falling factorials of the two remaining exponents.
      f *= *ch.omega;
      f *= QI(Rational(static_cast<long>(cl - j + 1) * static_cast<long>(cr - j + 1), 2L * static_cast<long>(j)));
      w.cap_l[ch.li] = cl - j;
      w.cap_r[ch.ri] = cr - j;
      w.factor[depth + 1] = f;
      boson_level(w, c + 1, depth + 1, k + j);
    }
    w.cap_l[ch.li] = cl;
    w.cap_r[ch.ri] = cr;
  }

  // Leaves fermion channel c out, or takes it when both of its positions are free.
  void fermion_level(Worker& w, std::size_t c, std::size_t depth, unsigned k) {
    if (c == w.fch.size()) {
      if (keep_ == Keep::odd && k % 2 == 0) return;
      emit(w, depth, k);
      return;
    }
    fermion_level(w, c + 1, depth, k);
    const Channel& ch = w.fch[c];
    if (w.used_l[ch.li] || w.used_r[ch.ri]) return;
    w.used_l[ch.li] = 1;
    w.used_r[ch.ri] = 1;
    w.pairs.push_back(ch.li);
    w.pairs.push_back(ch.ri);
    QI& f = w.factor[depth + 1];
    f = w.factor[depth];
    f *= *ch.omega;
    f *= half_;
    fermion_level(w, c + 1, depth + 1, k + 1);
    w.pairs.resize(w.pairs.size() - 2);
    w.used_l[ch.li] = 0;
    w.used_r[ch.ri] = 0;
  }

  void prepare_coefficients(Worker& w) {
    const Flat::Entry& lt = *w.lt;
    const Flat::Entry& rt = *w.rt;
    const std::size_t n = static_cast<std::size_t>(lt.c_len) * rt.c_len;
    if (w.coef.size() < n) w.coef.resize(n);
    w.coef_off.resize(n);
    w.coef_len.resize(n);
    w.coef_exps.clear();
    std::size_t idx = 0;
    for (std::uint32_t a = 0; a < lt.c_len; ++a) {
      const Flat::Coef& ca = l_.coefs[lt.c_off + a];
      for (std::uint32_t b = 0; b < rt.c_len; ++b, ++idx) {
        const Flat::Coef& cb = r_.coefs[rt.c_off + b];
        w.coef[idx] = ca.c;
        w.coef[idx] *= cb.c;
        const std::uint32_t len = std::max(ca.e_len, cb.e_len);
        w.esum.assign(len, 0);
        for (std::uint32_t t = 0; t < ca.e_len; ++t) w.esum[t] += l_.exps[ca.e_off + t];
        for (std::uint32_t t = 0; t < cb.e_len; ++t) w.esum[t] += r_.exps[cb.e_off + t];
        std::uint32_t used = len;
        while (used > 0 && w.esum[used - 1] == 0) --used;
        w.coef_off[idx] = static_cast<std::uint32_t>(w.coef_exps.size());
        w.coef_len[idx] = used;
        for (std::uint32_t t = 0; t < used; ++t) w.coef_exps.push_back(static_cast<std::uint32_t>(w.esum[t]));
      }
    }
    w.coef_ready = true;
  }

  // Adds the term of the current contraction choice.
  void emit(Worker& w, std::size_t depth, unsigned k) {
    const Flat::Entry& lt = *w.lt;
    const Flat::Entry& rt = *w.rt;
    const std::uint32_t p = lt.f_len;
    const std::uint32_t q = rt.f_len;
    auto& key = w.key;
    key.clear();
    // Bosons: the remaining exponents of both terms, merged.
    key.push_back(0);
    std::uint32_t nb = 0;
    {
      std::uint32_t x = 0, y = 0;
      while (x < lt.b_len || y < rt.b_len) {
        if (x < lt.b_len && w.cap_l[x] == 0) { ++x; continue; }
        if (y < rt.b_len && w.cap_r[y] == 0) { ++y; continue; }
        if (y == rt.b_len || (x < lt.b_len && l_.bcomp(lt, x) < r_.bcomp(rt, y))) {
          key.push_back(l_.bcomp(lt, x));
          key.push_back(w.cap_l[x]);
          ++x;
        } else if (x == lt.b_len || r_.bcomp(rt, y) < l_.bcomp(lt, x)) {
          key.push_back(r_.bcomp(rt, y));
          key.push_back(w.cap_r[y]);
          ++y;
        } else {
          key.push_back(l_.bcomp(lt, x));
          key.push_back(w.cap_l[x] + w.cap_r[y]);
          ++x;
          ++y;
        }
        ++nb;
      }
    }
    key[0] = nb;
    // Fermions: the contracted blocks first, then the remaining positions in increasing component order.
    auto& seq = w.seq;
    seq.clear();
    for (std::size_t t = 0; t < w.pairs.size(); t += 2) {
      seq.push_back(w.pairs[t]);
      seq.push_back(p + w.pairs[t + 1]);
    }
    const std::size_t nf_at = key.size();
    key.push_back(0);
    std::uint32_t nf = 0;
    {
      std::uint32_t i = 0, j = 0;
      for (;;) {
        while (i < p && w.used_l[i]) ++i;
        while (j < q && w.used_r[j]) ++j;
        if (i == p && j == q) break;
        if (j == q || (i < p && l_.fcomp(lt, i) < r_.fcomp(rt, j))) {
          seq.push_back(i);
          key.push_back(l_.fcomp(lt, i));
          ++i;
        } else if (i == p || r_.fcomp(rt, j) < l_.fcomp(lt, i)) {
          seq.push_back(p + j);
          key.push_back(r_.fcomp(rt, j));
          ++j;
        } else {
          return;   // the same fermion symbol twice: the term vanishes
        }
        ++nf;
      }
    }
    key[nf_at] = nf;
    std::size_t inversions = 0;
    for (std::size_t s = 0; s < seq.size(); ++s) {
      for (std::size_t t = s + 1; t < seq.size(); ++t) inversions += seq[s] > seq[t] ? 1 : 0;
    }
    const bool negative = inversions % 2 == 1;

    if (!w.coef_ready) prepare_coefficients(w);
    const std::size_t mono_len = key.size();
    std::uint64_t h0 = 0x243F6A8885A308D3ULL;
    for (std::size_t t = 0; t < mono_len; ++t) h0 = hash_word(h0, key[t]);
    const std::size_t n = static_cast<std::size_t>(lt.c_len) * rt.c_len;
    const QI& factor = w.factor[depth];
    for (std::size_t idx = 0; idx < n; ++idx) {
      key.resize(mono_len);
      std::uint64_t h = h0;
      for (std::uint32_t t = 0; t < w.coef_len[idx]; ++t) {
        const std::uint32_t e = w.coef_exps[w.coef_off[idx] + t];
        key.push_back(e);
        h = hash_word(h, e);
      }
      h = hash_finish(hash_word(h, static_cast<std::uint32_t>(key.size())));
      Accumulator& acc = w.shards.size() == 1 ? w.shards[0] : w.shards[(h >> 40) % w.shards.size()];
      QI& slot = acc.at(key.data(), static_cast<std::uint32_t>(key.size()), h);
      if (k == 0) {
        if (negative) {
          slot -= w.coef[idx];
        } else {
          slot += w.coef[idx];
        }
      } else {
        w.tmp = w.coef[idx];
        w.tmp *= factor;
        if (negative) {
          slot -= w.tmp;
        } else {
          slot += w.tmp;
        }
      }
    }
  }

  const ComponentTable& table_;
  Keep keep_;
  Flat l_, r_;
  std::vector<std::pair<std::uint32_t, std::uint32_t>> index_;   // (component, right term), sorted
  const QI half_ = QI(Rational(1, 2));
  const QI one_ = QI(1);
};

}  // namespace

// ---------------------------------------------------------------------------------------------------------------------
// WeylAlgebra
// ---------------------------------------------------------------------------------------------------------------------

WeylAlgebra::WeylAlgebra(const ComponentTable& table, int threads) : table_(table), threads_(std::max(threads, 1)) {}

Symbol WeylAlgebra::component(std::uint32_t c) const {
  const bool fermion = table_.fermion(c);   // throws std::out_of_range
  Monomial m;
  if (fermion) {
    m.fermions.push_back(c);
  } else {
    m.bosons.emplace_back(c, 1);
  }
  std::vector<Term> terms;
  terms.emplace_back(std::move(m), ParamPoly(1));
  return Symbol::from_terms(std::move(terms));
}

Symbol WeylAlgebra::product(const Symbol& f, const Symbol& g) const {
  if (f.is_zero() || g.is_zero()) return Symbol();
  Engine engine(table_, f, g, Keep::all);
  return engine.run(threads_);
}

Symbol WeylAlgebra::ordered_product(const std::vector<std::uint32_t>& components) const {
  // Right multiplication by one component c has only the terms with k = 0 and k = 1:
  //   s * c = s c + (1/2) sum_a omega(a, c) (s d<_a).
  Symbol s = Symbol::constant(ParamPoly(1));
  const QI half(Rational(1, 2));
  for (std::uint32_t c : components) {
    const bool fc = table_.fermion(c);   // throws std::out_of_range
    std::vector<Term> next;
    for (const auto& [m, p] : s.terms()) {
      Monomial times = m;   // the Grassmann product m c; from_terms sorts it, with its sign
      if (fc) {
        times.fermions.push_back(c);
      } else {
        times.bosons.emplace_back(c, 1);
      }
      next.emplace_back(std::move(times), p);
      if (fc) {
        const std::size_t nf = m.fermions.size();
        for (std::size_t i = 0; i < nf; ++i) {
          const QI omega = table_.bracket(m.fermions[i], c);
          if (omega.is_zero()) continue;
          Monomial rest = m;   // theta_a moved to the right end, past nf - 1 - i symbols, then removed
          rest.fermions.erase(rest.fermions.begin() + static_cast<long>(i));
          QI weight = omega * half;
          if ((nf - 1 - i) % 2 == 1) weight = -weight;
          next.emplace_back(std::move(rest), p * ParamPoly(weight));
        }
      } else {
        for (std::size_t x = 0; x < m.bosons.size(); ++x) {
          const QI omega = table_.bracket(m.bosons[x].first, c);
          if (omega.is_zero()) continue;
          Monomial rest = m;
          const std::uint32_t e = rest.bosons[x].second;
          if (e == 1) {
            rest.bosons.erase(rest.bosons.begin() + static_cast<long>(x));
          } else {
            rest.bosons[x].second = e - 1;
          }
          next.emplace_back(std::move(rest), p * ParamPoly(omega * half * QI(static_cast<long>(e))));
        }
      }
    }
    s = Symbol::from_terms(std::move(next));
  }
  return s;
}

Symbol WeylAlgebra::graded_commutator(const Symbol& f, const Symbol& g) const {
  const int pf = f.parity();
  const int pg = g.parity();
  if (pf == 0 || pg == 0) {
    throw std::invalid_argument("weyl: graded commutator of a symbol without definite parity");
  }
  if (f.is_zero() || g.is_zero()) return Symbol();
  Engine engine(table_, f, g, Keep::odd);
  return engine.run(threads_);
}

Symbol WeylAlgebra::dagger(const Symbol& f) const {
  std::vector<Term> terms;
  terms.reserve(f.terms().size());
  for (const auto& [m, p] : f.terms()) {
    Monomial d;
    bool negative = false;
    d.bosons.reserve(m.bosons.size());
    for (const auto& [c, e] : m.bosons) {
      check_component(table_, c, false);
      d.bosons.emplace_back(table_.conjugate(c), e);
      if (table_.dagger_sign(c) < 0 && e % 2 == 1) negative = !negative;
    }
    // The fermion symbols in reverse order; from_terms reorders them with the sign of that permutation.
    d.fermions.reserve(m.fermions.size());
    for (std::size_t i = m.fermions.size(); i-- > 0;) {
      const std::uint32_t c = m.fermions[i];
      check_component(table_, c, true);
      d.fermions.push_back(table_.conjugate(c));
      if (table_.dagger_sign(c) < 0) negative = !negative;
    }
    ParamPoly q = p.conj();
    if (negative) q = -q;
    terms.emplace_back(std::move(d), std::move(q));
  }
  return Symbol::from_terms(std::move(terms));
}

}  // namespace mqm::algebra
