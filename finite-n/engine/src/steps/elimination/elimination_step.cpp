#include "steps/elimination/elimination_step.h"

#include <flint/fmpq.h>
#include <flint/fmpz.h>
#include <flint/nmod_mat.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>

#include "exact/parallel.h"
#include "plan/payload.h"
#include "tensor/modp.h"


namespace mqm::steps::elimination {
namespace {

std::vector<std::string> split(const std::string& s, char sep) {
  std::vector<std::string> out;
  std::size_t a = 0;
  for (std::size_t e; (e = s.find(sep, a)) != std::string::npos; a = e + 1) out.push_back(s.substr(a, e - a));
  out.push_back(s.substr(a));
  return out;
}

// x mod p for an integer given as a FLINT integer
std::uint64_t mod_of(const fmpz_t x, std::uint64_t p) { return fmpz_fdiv_ui(x, p); }

// a rational modulo p (its denominator invertible there): false when p divides the denominator
bool rational_mod(const exact::Rational& v, const modp::Fp& f, std::uint64_t& out) {
  const std::uint64_t d = fmpz_fdiv_ui(fmpq_denref(v.get()), f.p);
  if (d == 0) return false;
  out = f.mul(fmpz_fdiv_ui(fmpq_numref(v.get()), f.p), f.inv(d));
  return true;
}

}  // namespace

bool verify_solved(const std::vector<std::vector<std::pair<std::int64_t, exact::QI>>>& rows, const Output& out,
                   int threads) {
  // Freivalds over Q(i): random integer combinations a of the rows vanish once the pivot keys are replaced by the
  // solved map, i.e. a[F] + sum_P a[P] c[P][F] = 0 for every free key F (x_P = sum_F c[P][F] x_F). Two combinations,
  // weights in [1, 2^30] from fixed seeds: a wrong map passes with probability at most 2^-60 over the weights.
  const std::size_t K = static_cast<std::size_t>(out.keys);
  bool gaussian = false;
  for (const auto& [k, combo] : out.solved)
    for (const auto& [j, v] : combo) gaussian = gaussian || !v.im().is_zero();
  for (const auto& row : rows)
    for (const auto& [k, v] : row) gaussian = gaussian || !v.im().is_zero();
  std::vector<std::int64_t> free_index(K, -1);
  for (std::size_t j = 0; j < out.free_keys.size(); ++j) free_index[static_cast<std::size_t>(out.free_keys[j])] = static_cast<std::int64_t>(j);
  const auto int_rational = [](const fmpz* x) {
    exact::Rational r;
    fmpz_set(fmpq_numref(r.get()), x);
    fmpz_one(fmpq_denref(r.get()));
    return r;
  };
  for (int trial = 0; trial < 2; ++trial) {
    // a = sum_r w_r (row r scaled to Gaussian integers by the lcm of its denominators)
    std::vector<fmpz> cre(K), cim(K);
    for (auto& x : cre) fmpz_init(&x);
    for (auto& x : cim) fmpz_init(&x);
    modp::Rng rng(0x667265697661ull ^ (static_cast<std::uint64_t>(trial) << 56));
    fmpz_t l, t, c;
    fmpz_init(l), fmpz_init(t), fmpz_init(c);
    for (const auto& row : rows) {
      const std::uint64_t w = 1 + rng.below(std::uint64_t{1} << 30);
      fmpz_one(l);
      for (const auto& [k, v] : row) fmpz_lcm(l, l, fmpq_denref(v.re().get())), fmpz_lcm(l, l, fmpq_denref(v.im().get()));
      for (const auto& [k, v] : row) {
        if (k < 0 || static_cast<std::size_t>(k) >= K) return false;
        fmpz_divexact(t, l, fmpq_denref(v.re().get()));
        fmpz_mul(c, t, fmpq_numref(v.re().get()));
        fmpz_addmul_ui(&cre[static_cast<std::size_t>(k)], c, w);
        fmpz_divexact(t, l, fmpq_denref(v.im().get()));
        fmpz_mul(c, t, fmpq_numref(v.im().get()));
        fmpz_addmul_ui(&cim[static_cast<std::size_t>(k)], c, w);
      }
    }
    fmpz_clear(l), fmpz_clear(t), fmpz_clear(c);
    // per free key: a[F] + sum_P a[P] c[P][F], summed pivot by pivot (each thread a slice of the free keys)
    const std::size_t F = out.free_keys.size();
    std::atomic<bool> ok{true};
    const int lanes = std::max(1, threads);
    exact::parallel_for(static_cast<std::size_t>(lanes), lanes, [&](std::size_t lane) {
      std::vector<std::size_t> mine;
      for (std::size_t j = lane; j < F; j += static_cast<std::size_t>(lanes)) mine.push_back(j);
      if (mine.empty()) return;
      std::vector<char> is_mine(F, 0);
      for (std::size_t j : mine) is_mine[j] = 1;
      if (!gaussian) {  // over Q, in place
        std::vector<fmpq> acc(F);
        for (std::size_t j : mine) {
          fmpq_init(&acc[j]);
          fmpz_set(fmpq_numref(&acc[j]), &cre[static_cast<std::size_t>(out.free_keys[j])]);
          fmpz_one(fmpq_denref(&acc[j]));
        }
        fmpq_t p;
        fmpq_init(p);
        for (const auto& [k, combo] : out.solved) {
          const fmpz* a = &cre[static_cast<std::size_t>(k)];
          if (fmpz_is_zero(a)) continue;
          for (const auto& [j, v] : combo) {
            const std::int64_t fj = free_index[static_cast<std::size_t>(j)];
            if (fj < 0) {
              ok = false;
              continue;
            }
            if (!is_mine[static_cast<std::size_t>(fj)]) continue;
            fmpq_mul_fmpz(p, v.re().get(), a);
            fmpq_add(&acc[static_cast<std::size_t>(fj)], &acc[static_cast<std::size_t>(fj)], p);
          }
        }
        for (std::size_t j : mine) {
          if (!fmpq_is_zero(&acc[j])) ok = false;
          fmpq_clear(&acc[j]);
        }
        fmpq_clear(p);
        return;
      }
      std::vector<exact::QI> acc(F);
      for (std::size_t j : mine) {
        const std::size_t f = static_cast<std::size_t>(out.free_keys[j]);
        acc[j] = exact::QI(int_rational(&cre[f]), int_rational(&cim[f]));
      }
      for (const auto& [k, combo] : out.solved) {
        const std::size_t kk = static_cast<std::size_t>(k);
        if (fmpz_is_zero(&cre[kk]) && fmpz_is_zero(&cim[kk])) continue;
        const exact::QI a(int_rational(&cre[kk]), int_rational(&cim[kk]));
        for (const auto& [j, v] : combo) {
          const std::int64_t fj = free_index[static_cast<std::size_t>(j)];
          if (fj < 0) {
            ok = false;
            continue;
          }
          if (is_mine[static_cast<std::size_t>(fj)]) acc[static_cast<std::size_t>(fj)] += a * v;
        }
      }
      for (std::size_t j : mine)
        if (!acc[j].is_zero()) ok = false;
    });
    // a pivot key of the rows with a nonzero combination entry but absent from the solved map solves to zero: covered,
    // since solved lists every pivot (with an empty combination when it is zero)
    for (auto& x : cre) fmpz_clear(&x);
    for (auto& x : cim) fmpz_clear(&x);
    if (!ok) return false;
  }
  return true;
}

Output run(const Input& in) {
  const std::string what = "elimination: rows payload";
  Output out;
  {
    std::istringstream gate(plan::get_section(in.rows_payload, "rows", what));
    std::string line;
    std::getline(gate, line);
    while (std::getline(gate, line)) {
      const auto f = split(line, '\t');
      if (f.size() == 3 && f[0] == "keys_total") out.keys = std::stoll(f[2]);
    }
  }
  // the cache (Input::cache_dir): the output for exactly these exact rows and keys -- its payload, from which every
  // field is read back (the pivots are the keys that are not free: rank + free keys = keys), and primes and bits
  std::string cache_path;
  if (!in.cache_dir.empty()) {
    // the name: the exact rows and the coordinates section (it orders the columns and finds the unit key)
    const std::string ex = plan::get_section(in.rows_payload, "exact", what);
    std::string coords;
    try {
      coords = plan::get_section(in.rows_payload, "coordinates", what);
    } catch (const std::runtime_error&) {
    }
    std::uint64_t h = 1469598103934665603ull;
    for (const char x : "elimination|" + std::to_string(out.keys) + '|' + ex + '|' + coords) h = (h ^ static_cast<unsigned char>(x)) * 1099511628211ull;
    for (const std::int64_t u : in.usage) h = (h ^ static_cast<std::uint64_t>(u)) * 1099511628211ull;  // the column order
    h = (h ^ (in.points_anywhere ? 1u : 0u) ^ (in.numerical_pivots ? 2u : 0u)) * 1099511628211ull;
    char hex[17];
    std::snprintf(hex, sizeof hex, "%016llx", static_cast<unsigned long long>(h));
    cache_path = in.cache_dir + "/elim_" + hex + ".bin";
    std::ifstream fin(cache_path, std::ios::binary);
    if (fin) {
      std::string head;
      int primes = 0, bits = 0;
      std::getline(fin, head);
      if (std::sscanf(head.c_str(), "MQMELIM1 %d %d", &primes, &bits) == 2) {
        const std::string rest((std::istreambuf_iterator<char>(fin)), std::istreambuf_iterator<char>());
        out.payload.resize(rest.size());
        for (std::size_t i = 0; i < rest.size(); ++i) out.payload[i] = static_cast<std::byte>(rest[i]);
        std::istringstream fk(plan::get_section(out.payload, "free", what));
        std::string line;
        std::getline(fk, line);
        while (std::getline(fk, line))
          if (!line.empty()) out.free_keys.push_back(std::stoll(line));
        std::istringstream g2(plan::get_section(out.payload, "rows", what));
        std::getline(g2, line);
        while (std::getline(g2, line)) {
          const auto f = split(line, '\t');
          if (f.size() == 3 && f[0] == "rows_rank") out.rank = std::stoll(f[2]);
          if (f.size() == 3 && f[0] == "consistent") out.inconsistent = f[2] == "0";
        }
        std::map<std::int64_t, std::vector<std::pair<std::int64_t, exact::QI>>> combos;
        std::istringstream sv(plan::get_section(out.payload, "solved", what));
        std::getline(sv, line);
        while (std::getline(sv, line)) {
          if (line.empty()) continue;
          const auto f = split(line, '\t');
          if (f.size() == 3) combos[std::stoll(f[0])].emplace_back(std::stoll(f[1]), exact::QI::parse(f[2]));
        }
        std::size_t fi = 0;
        for (std::int64_t k = 0; k < out.keys; ++k) {
          if (fi < out.free_keys.size() && out.free_keys[fi] == k) {
            ++fi;
            continue;
          }
          auto it = combos.find(k);
          out.solved.emplace_back(k, it == combos.end() ? std::vector<std::pair<std::int64_t, exact::QI>>{} : std::move(it->second));
        }
        out.primes = primes, out.bits = bits, out.cached = true;
        // a cached map is checked exactly against these rows like a computed one (verify_solved)
        if (static_cast<std::int64_t>(out.solved.size()) == out.rank) {
          std::map<std::int64_t, std::vector<std::pair<std::int64_t, exact::QI>>> by_id;
          std::istringstream er(ex);
          std::getline(er, line);
          while (std::getline(er, line)) {
            if (line.empty()) continue;
            const auto f = split(line, '\t');
            if (f.size() == 3) by_id[std::stoll(f[0])].emplace_back(std::stoll(f[1]), exact::QI::parse(f[2]));
          }
          std::vector<std::vector<std::pair<std::int64_t, exact::QI>>> exact_rows;
          for (auto& [id, row] : by_id) exact_rows.push_back(std::move(row));
          if (verify_solved(exact_rows, out, in.threads)) return out;
        }
        const std::int64_t nkeys = out.keys;  // an inconsistent entry: recomputed below
        out = Output{};
        out.keys = nkeys;
      }
    }
  }
  // the exact rows: rationals, or Gaussian rationals when a generator had coefficients of both phases (rows over Q(i))
  std::map<std::int64_t, std::vector<std::pair<std::int64_t, exact::QI>>> rows;
  bool gaussian = false;
  {
    std::istringstream ex(plan::get_section(in.rows_payload, "exact", what));
    std::string line;
    std::getline(ex, line);
    while (std::getline(ex, line)) {
      if (line.empty()) continue;
      const auto f = split(line, '\t');
      if (f.size() != 3) throw std::runtime_error(what + ": malformed exact row " + line);
      const std::int64_t key = std::stoll(f[1]);
      if (key < 0 || key >= out.keys) throw std::runtime_error(what + ": a key outside the keys in " + line);
      const exact::QI v = exact::QI::parse(f[2]);
      gaussian = gaussian || !v.im().is_zero();
      rows[std::stoll(f[0])].emplace_back(key, v);
    }
  }
  const std::size_t R = rows.size(), K = static_cast<std::size_t>(out.keys);
  // The column order (free under D9, which fixes how many keys stay free, not which): keys read at rational points last,
  // so they stay free where they can and their large values stay out of the pivot block, where they multiply the
  // minors (measured SU(3) L8, three forced points: 82 -> 187 bits; SU(3) L10 with the points interleaved: more than
  // 64 primes). pos[key] = column, key_of[column] = key. The unit key (the sector of no letters) is found on the way.
  std::vector<std::int64_t> pos(K), key_of(K);
  std::int64_t unit = -1;
  {
    std::vector<char> is_point(K, 0);
    std::string text;
    try {
      text = plan::get_section(in.rows_payload, "coordinates", what);
    } catch (const std::runtime_error&) {
    }
    if (!text.empty()) {
      std::istringstream cs(text);
      std::string line;
      std::getline(cs, line);
      const std::size_t b = line.rfind("label\tkeys\t", 0) == 0 ? 1 : 0;  // a keys column (else every sector dual)
      std::int64_t offset = 0;
      bool ok = true;
      const auto count = [](const std::string& s) {
        return s.empty() ? std::int64_t{0} : static_cast<std::int64_t>(std::count(s.begin(), s.end(), ',') + 1);
      };
      while (ok && std::getline(cs, line)) {
        if (line.empty()) continue;
        const auto fl = split(line, '\t');
        if (fl.size() < 5 + b) {
          ok = false;
          break;
        }
        const bool dual = fl[1 + b] == "dual";
        const std::int64_t nm = count(fl[2 + b]), np = count(fl[3 + b]);
        if (!b && !dual) ok = false;
        const std::int64_t nk = b ? std::stoll(fl[1]) : nm + np;
        if (fl[0].empty() && nk == 1) unit = offset;
        if (dual)
          for (std::int64_t q = nm; q < nm + np && offset + q < static_cast<std::int64_t>(K); ++q) is_point[static_cast<std::size_t>(offset + q)] = 1;
        offset += nk;
      }
      if (!ok || offset != static_cast<std::int64_t>(K)) std::fill(is_point.begin(), is_point.end(), 0), unit = -1;
    }
    // (REFUTED 2026-10-08: the keys in descending order, high-weight pivots and low-weight moments free as the old
    // engine's graded order -- SU(3) L10 92 primes, 2792 bits, 78.0 s against 78, 2385, 62.2 s)
    std::vector<std::int64_t> order(K);
    for (std::size_t k = 0; k < K; ++k) order[k] = static_cast<std::int64_t>(k);
    if (in.numerical_pivots) {
      // the pivots by Householder QR with column pivoting of the rows (doubles, each row scaled to unit largest entry):
      // a maximal-volume choice, so the solved map's entries are of order 1 and the free basis is well conditioned (the
      // key order gives |N| up to 1e19 at SU(3) L10: its matrices' Gram matrix singular to double precision); the unit
      // key last (free), the pivots first in the order QR chose them, then the free keys
      std::vector<std::vector<double>> A;  // rows x keys
      for (const auto& [id, row] : rows) {
        std::vector<double> r(K, 0.0);
        double mx = 0;
        for (const auto& [k, v] : row) {
          const double x = fmpq_get_d(v.re().get()) + fmpq_get_d(v.im().get());
          r[static_cast<std::size_t>(k)] += x, mx = std::max(mx, std::fabs(x));
        }
        if (mx > 0)
          for (double& x : r) x /= mx;
        A.push_back(std::move(r));
      }
      const std::size_t R = A.size();
      std::vector<std::int64_t> perm(K);
      for (std::size_t k = 0; k < K; ++k) perm[k] = static_cast<std::int64_t>(k);
      std::vector<double> nrm(K, 0.0);
      for (std::size_t j = 0; j < K; ++j)
        for (std::size_t i = 0; i < R; ++i) nrm[j] += A[i][j] * A[i][j];
      if (unit >= 0) nrm[static_cast<std::size_t>(unit)] = -1;  // never a pivot
      double top = 0;
      for (const double x : nrm) top = std::max(top, x);
      std::size_t rank = 0;
      for (std::size_t k = 0; k < std::min(R, K); ++k) {
        std::size_t p = k;
        for (std::size_t j = k; j < K; ++j)
          if (nrm[j] > nrm[p]) p = j;
        if (!(nrm[p] > 1e-24 * top)) break;
        if (p != k) {
          for (auto& row : A) std::swap(row[k], row[p]);
          std::swap(perm[k], perm[p]), std::swap(nrm[k], nrm[p]);
        }
        double s = 0;
        for (std::size_t i = k; i < R; ++i) s += A[i][k] * A[i][k];
        const double alpha = A[k][k] > 0 ? -std::sqrt(s) : std::sqrt(s);
        std::vector<double> v(R, 0.0);
        for (std::size_t i = k; i < R; ++i) v[i] = A[i][k];
        v[k] -= alpha;
        double vv = 0;
        for (std::size_t i = k; i < R; ++i) vv += v[i] * v[i];
        if (vv > 0)
          for (std::size_t j = k; j < K; ++j) {
            if (nrm[j] < 0) continue;
            double dot = 0;
            for (std::size_t i = k; i < R; ++i) dot += v[i] * A[i][j];
            const double f = 2 * dot / vv;
            for (std::size_t i = k; i < R; ++i) A[i][j] -= f * v[i];
          }
        for (std::size_t j = k + 1; j < K; ++j)
          if (nrm[j] >= 0) {
            double t = 0;  // the remaining norm, recomputed (no cancellation drift)
            for (std::size_t i = k + 1; i < R; ++i) t += A[i][j] * A[i][j];
            nrm[j] = t;
          }
        ++rank;
      }
      // the order: QR's pivots, then the rest (point keys and the unit last among them)
      std::vector<char> first(K, 0);
      std::vector<std::int64_t> o2;
      for (std::size_t k = 0; k < rank; ++k) o2.push_back(perm[k]), first[static_cast<std::size_t>(perm[k])] = 1;
      for (std::size_t k = 0; k < K; ++k)
        if (!first[k] && !is_point[k] && static_cast<std::int64_t>(k) != unit) o2.push_back(static_cast<std::int64_t>(k));
      for (std::size_t k = 0; k < K; ++k)
        if (!first[k] && is_point[k] && static_cast<std::int64_t>(k) != unit) o2.push_back(static_cast<std::int64_t>(k));
      if (unit >= 0 && !first[static_cast<std::size_t>(unit)]) o2.push_back(unit);
      order = std::move(o2);
    }
    const bool by_usage = in.usage.size() == K && !in.numerical_pivots;
    if (!in.numerical_pivots) std::stable_sort(order.begin(), order.end(), [&](std::int64_t a, std::int64_t b) {
      const auto ua = static_cast<std::size_t>(a), ub = static_cast<std::size_t>(b);
      const int pa = in.points_anywhere ? 0 : is_point[ua], pb = in.points_anywhere ? 0 : is_point[ub];
      if (pa != pb) return pa < pb;
      if (by_usage && in.usage[ua] != in.usage[ub]) return in.usage[ua] < in.usage[ub];
      return a < b;
    });
    for (std::size_t at = 0; at < K; ++at) pos[static_cast<std::size_t>(order[at])] = static_cast<std::int64_t>(at), key_of[at] = order[at];
  }
  // every row scaled to (Gaussian) integers by the lcm of its denominators (the echelon form does not see the scale)
  struct Entry {
    std::int64_t col;
    fmpz re, im;
  };
  std::vector<std::vector<Entry>> ints(R);
  {
    std::size_t i = 0;
    fmpz_t l, t;
    fmpz_init(l);
    fmpz_init(t);
    for (auto& [id, row] : rows) {
      fmpz_one(l);
      for (const auto& [k, v] : row) fmpz_lcm(l, l, fmpq_denref(v.re().get())), fmpz_lcm(l, l, fmpq_denref(v.im().get()));
      for (const auto& [k, v] : row) {
        Entry e{pos[static_cast<std::size_t>(k)], {}, {}};
        fmpz_init(&e.re);
        fmpz_init(&e.im);
        fmpz_divexact(t, l, fmpq_denref(v.re().get()));
        fmpz_mul(&e.re, t, fmpq_numref(v.re().get()));
        fmpz_divexact(t, l, fmpq_denref(v.im().get()));
        fmpz_mul(&e.im, t, fmpq_numref(v.im().get()));
        ints[i].push_back(e);
      }
      std::sort(ints[i].begin(), ints[i].end(), [](const Entry& x, const Entry& y) { return x.col < y.col; });
      ++i;
    }
    fmpz_clear(l);
    fmpz_clear(t);
  }
  const auto release = [&] {
    for (auto& r : ints)
      for (Entry& e : r) fmpz_clear(&e.re), fmpz_clear(&e.im);
  };
  // Reduced echelon forms modulo primes below 2^62 (FLINT's nmod_mat_rref), `threads` primes at a time, one per
  // thread. The pivots must agree with the reference prime's (fewer pivots or later ones: the prime divides a minor,
  // skipped; more or earlier ones: it becomes the reference). The free-column entries accumulate by CRT; once a fixed
  // sample of them reconstructs unchanged by one more prime, all are reconstructed into a candidate, final when the
  // next prime agrees with every entry (checked modulo that prime: nothing reconstructed). (Measured SU(3) L10, 760,000
  // entries: reconstructing every entry at every prime cost 4-5 s per prime over 40+ primes; one echelon form 2.2 s.)
  // Rows over Q(i): each prime is reduced under both square roots of -1 (i -> +i_p, -i_p, the two primes of Q(i) above
  // p); the echelon form over Q(i) maps to y+ = a + b i_p and y- = a - b i_p, so a = (y+ + y-) / 2 and
  // b = (y+ - y-) / (2 i_p), each accumulated and reconstructed as a rational.
  struct Modular {
    modp::Fp f;
    std::vector<std::int64_t> piv;
    std::vector<std::uint64_t> res, res_im;  // pivot rows x free columns of this prime's echelon form (re, im parts)
    bool bad = false;                        // the two embeddings disagree on the pivots: an unlucky prime
    double seconds = 0;
  };
  // One prime's reduced echelon form under the embedding i -> sign * i_p (FLINT's dense nmod_mat_rref: the free block is
  // dense, about 2722 x 279 at SU(3) L10; measured there, SparseRREF took 10 s per prime with method 1 against 2.4 s,
  // and passed 6 GiB with method 0)
  const auto echelon = [&](const modp::Fp& f, int sign, std::vector<std::int64_t>& piv, std::vector<std::uint64_t>& res) {
    const std::uint64_t ip = sign > 0 ? f.i : f.neg(f.i);
    nmod_mat_t a;
    nmod_mat_init(a, static_cast<slong>(R), static_cast<slong>(K), f.p);
    for (std::size_t i = 0; i < R; ++i)
      for (const Entry& e : ints[i]) {
        std::uint64_t v = mod_of(&e.re, f.p);
        if (gaussian && !fmpz_is_zero(&e.im)) v = f.add(v, f.mul(ip, mod_of(&e.im, f.p)));
        nmod_mat_entry(a, static_cast<slong>(i), e.col) = v;
      }
    const slong rank = nmod_mat_rref(a);
    piv.clear();
    for (slong i = 0, col = 0; i < rank; ++i) {
      while (col < static_cast<slong>(K) && nmod_mat_entry(a, i, col) == 0) ++col;
      piv.push_back(col++);
    }
    std::vector<char> is_piv(K, 0);
    for (std::int64_t c : piv) is_piv[static_cast<std::size_t>(c)] = 1;
    res.clear();
    res.reserve(piv.size() * (K - piv.size()));
    for (std::size_t i = 0; i < piv.size(); ++i)
      for (std::size_t c = 0; c < K; ++c)
        if (!is_piv[c]) res.push_back(nmod_mat_entry(a, static_cast<slong>(i), static_cast<slong>(c)));
    nmod_mat_clear(a);
  };
  const auto reduce = [&](Modular& md) {
    const auto t0 = std::chrono::steady_clock::now();
    echelon(md.f, 1, md.piv, md.res);
    if (gaussian) {
      std::vector<std::int64_t> piv2;
      std::vector<std::uint64_t> conj;
      echelon(md.f, -1, piv2, conj);
      if (piv2 != md.piv) {
        md.bad = true;
      } else {
        const modp::Fp& f = md.f;
        const std::uint64_t half = f.inv(2), over = f.inv(f.mul(2, f.i));
        md.res_im.resize(md.res.size());
        for (std::size_t k = 0; k < md.res.size(); ++k) {
          const std::uint64_t y_plus = md.res[k], y_minus = conj[k];
          md.res[k] = f.mul(half, f.add(y_plus, y_minus));
          md.res_im[k] = f.mul(over, f.sub(y_plus, y_minus));
        }
      }
    }
    md.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  };
  const int lanes = std::max(1, in.threads);
  const bool progress = std::getenv("MQM_PROGRESS") != nullptr;
  constexpr std::size_t kChunk = 4096;  // entries per parallel unit
  std::vector<std::int64_t> pivots, free_cols;
  std::vector<std::uint64_t> primes;
  std::size_t N = 0;   // free-block entries
  std::size_t NN = 0;  // accumulated values: N, or 2N over Q(i) (the real parts, then the imaginary parts)
  std::vector<fmpz> acc;  // CRT accumulators (symmetric residues modulo M)
  fmpz_t M;
  fmpz_init(M);
  std::vector<exact::Rational> candidate, sample_prev;
  bool have_candidate = false, sample_prev_ok = false;
  std::vector<std::size_t> sample;
  const auto reset = [&](const Modular& md) {
    for (auto& x : acc) fmpz_clear(&x);
    pivots = md.piv;
    free_cols.clear();
    std::vector<char> is_piv(K, 0);
    for (std::int64_t c : pivots) is_piv[static_cast<std::size_t>(c)] = 1;
    for (std::size_t c = 0; c < K; ++c)
      if (!is_piv[c]) free_cols.push_back(static_cast<std::int64_t>(c));
    N = pivots.size() * free_cols.size();
    NN = gaussian ? 2 * N : N;
    acc.assign(NN, fmpz{});
    for (auto& x : acc) fmpz_init(&x);
    fmpz_one(M);
    primes.clear();
    candidate.clear(), sample_prev.clear();
    have_candidate = false, sample_prev_ok = false;
    sample.clear();
    const std::size_t S = std::min<std::size_t>(NN, 256);
    for (std::size_t k = 0; k < S; ++k) sample.push_back(k * NN / S);
  };
  const auto value_at = [&](const Modular& md, std::size_t k) { return k < N ? md.res[k] : md.res_im[k - N]; };
  const auto better = [](const std::vector<std::int64_t>& a, const std::vector<std::int64_t>& b) {
    return a.size() != b.size() ? a.size() > b.size() : a < b;  // more pivots, or the same number at earlier columns
  };
  std::uint64_t below = std::uint64_t{1} << 62;
  bool stable = false, started = false;
  // (no fixed prime count: the entries' size decides; measured SU(3) L10: 2385 bits, about 80 primes; Dixon lifting
  // instead took 175.7 s single-threaded at 5.3 GB, and past 6 GiB with four FLINT threads)
  constexpr int kMaxPrimes = 4096;
  for (int round = 0; round < kMaxPrimes && !stable;) {
    std::vector<Modular> batch(static_cast<std::size_t>(lanes));
    for (auto& md : batch) md.f = modp::make_field(below), below = md.f.p;
    exact::parallel_for(batch.size(), lanes, [&](std::size_t t) { reduce(batch[t]); });
    for (const Modular& md : batch) {
      if (stable || round >= kMaxPrimes) break;
      ++round;
      if (md.bad) continue;  // the embeddings disagree: an unlucky prime
      if (!started || better(md.piv, pivots)) reset(md), started = true;
      else if (md.piv != pivots) continue;  // an unlucky prime: skipped
      const modp::Fp& f = md.f;
      const auto tc = std::chrono::steady_clock::now();
      if (have_candidate) {  // the candidate modulo this prime, entry by entry
        std::atomic<bool> agree{true};
        exact::parallel_for((NN + kChunk - 1) / kChunk, lanes, [&](std::size_t chunk) {
          for (std::size_t i = chunk * kChunk; i < std::min(NN, (chunk + 1) * kChunk) && agree.load(); ++i) {
            std::uint64_t v = 0;
            if (!rational_mod(candidate[i], f, v) || v != value_at(md, i)) agree = false;
          }
        });
        primes.push_back(f.p);
        if (agree) {
          stable = true;
          if (progress)
            std::fprintf(stderr, "elimination prime %zu: rref %.3f s, the candidate agrees: final\n", primes.size(), md.seconds);
          break;
        }
        have_candidate = false;  // a wrong candidate: more primes (this one joins the accumulation)
        primes.pop_back();
      }
      exact::parallel_for((NN + kChunk - 1) / kChunk, lanes, [&](std::size_t chunk) {
        for (std::size_t i = chunk * kChunk; i < std::min(NN, (chunk + 1) * kChunk); ++i)
          fmpz_CRT_ui(&acc[i], &acc[i], M, value_at(md, i), f.p, 1);
      });
      fmpz_mul_ui(M, M, f.p);
      primes.push_back(f.p);
      if (N == 0) {
        stable = true;
        break;
      }
      // the sample; when it reconstructs unchanged by this prime, every entry
      bool sample_ok = true;
      std::vector<exact::Rational> sv(sample.size());
      {
        fmpz_t r;
        fmpz_init(r);
        for (std::size_t s = 0; s < sample.size() && sample_ok; ++s) {
          fmpz_mod(r, &acc[sample[s]], M);
          sample_ok = fmpq_reconstruct_fmpz(sv[s].get(), r, M) != 0;
        }
        fmpz_clear(r);
      }
      if (sample_ok && sample_prev_ok && sv == sample_prev) {
        candidate.assign(NN, exact::Rational{});
        std::atomic<bool> ok{true};
        exact::parallel_for((NN + kChunk - 1) / kChunk, lanes, [&](std::size_t chunk) {
          fmpz_t r;
          fmpz_init(r);
          for (std::size_t i = chunk * kChunk; i < std::min(NN, (chunk + 1) * kChunk) && ok.load(); ++i) {
            fmpz_mod(r, &acc[i], M);
            if (!fmpq_reconstruct_fmpz(candidate[i].get(), r, M)) ok = false;
          }
          fmpz_clear(r);
        });
        have_candidate = ok.load();
        if (!have_candidate) candidate.clear();
      }
      sample_prev = std::move(sv), sample_prev_ok = sample_ok;
      std::string over;  // the field the rows live over, when not Q
      if (gaussian) over = " (over Q(i))";
      if (progress)
        std::fprintf(stderr, "elimination prime %zu: %zu x %zu, rank %zu, rref %.3f s, accumulate %.3f s, %s%s\n", primes.size(),
                     R, K, pivots.size(), md.seconds,
                     std::chrono::duration<double>(std::chrono::steady_clock::now() - tc).count(),
                     have_candidate ? "candidate" : (sample_ok ? "sample reconstructs" : "accumulating"),
                     over.c_str());
    }
  }
  for (auto& x : acc) fmpz_clear(&x);
  fmpz_clear(M);
  if (!stable) {
    release();
    throw std::runtime_error("elimination: the reduced echelon form did not stabilise within 4096 primes");
  }
  const std::size_t F = free_cols.size(), P = pivots.size();
  // minus the echelon entry (pivot row i, free column j) as a Gaussian rational, moved out of the candidate (memory: one
  // copy of the solved map at a time; SU(3) L10 holds 760,000 entries of up to 2385 bits)
  const auto take_negated = [&](std::size_t i, std::size_t j) {
    exact::Rational& re = candidate[i * F + j];
    fmpq_neg(re.get(), re.get());
    if (!gaussian) return exact::QI(std::move(re));
    exact::Rational& im = candidate[N + i * F + j];
    fmpq_neg(im.get(), im.get());
    return exact::QI(std::move(re), std::move(im));
  };
  release();
  out.rank = static_cast<std::int64_t>(P);
  for (std::int64_t c : free_cols) out.free_keys.push_back(key_of[static_cast<std::size_t>(c)]);
  std::sort(out.free_keys.begin(), out.free_keys.end());
  out.primes = static_cast<int>(primes.size());
  std::size_t bits = 0;
  for (const exact::Rational& v : candidate)
    bits = std::max<std::size_t>({bits, fmpz_bits(fmpq_numref(v.get())), fmpz_bits(fmpq_denref(v.get()))});
  out.bits = static_cast<int>(bits);
  // pivot key = - sum over free keys of (echelon entry) * free key
  for (std::size_t i = 0; i < P; ++i) {
    std::vector<std::pair<std::int64_t, exact::QI>> combo;
    for (std::size_t j = 0; j < F; ++j) {
      exact::QI v = take_negated(i, j);
      if (!v.is_zero()) combo.emplace_back(key_of[static_cast<std::size_t>(free_cols[j])], std::move(v));
    }
    std::sort(combo.begin(), combo.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
    out.solved.emplace_back(key_of[static_cast<std::size_t>(pivots[i])], std::move(combo));
  }
  std::sort(out.solved.begin(), out.solved.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
  candidate.clear();  // memory: the solved map is the output from here (SU(3) L10: 760,000 entries up to 2385 bits)
  candidate.shrink_to_fit();
  {  // the solved map checked exactly against the rows (verify_solved)
    std::vector<std::vector<std::pair<std::int64_t, exact::QI>>> exact_rows;
    exact_rows.reserve(rows.size());
    for (auto& [id, row] : rows) exact_rows.push_back(std::move(row));
    rows.clear();
    if (!verify_solved(exact_rows, out, in.threads))
      throw std::runtime_error("elimination: the solved map fails the exact check against the rows");
  }
  // The unit moment <1> is 1: a system that solves the unit key to zero (a pivot with no free key) is inconsistent,
  // i.e. no state satisfies the rows (docs/DESIGN.md §7 "elimination").
  for (const auto& [k, combo] : out.solved)
    if (k == unit && combo.empty()) out.inconsistent = true;
  std::string fk = "key\n";
  for (std::int64_t k : out.free_keys) fk += std::to_string(k) + '\n';
  std::string gate = "quantity\tkind\tvalue\n";
  gate += "rows_rank\texact\t" + std::to_string(out.rank) + '\n';
  gate += "free_keys\texact\t" + std::to_string(out.free_keys.size()) + '\n';
  gate += "consistent\texact\t" + std::string(out.inconsistent ? "0" : "1") + '\n';
  plan::put_section(out.payload, "free", fk);
  {  // written line by line into the payload: the text is never held whole beside it
    plan::SectionWriter solved(out.payload, "solved");
    solved.append("key\tfree\tcoefficient\n");
    for (const auto& [k, combo] : out.solved)
      for (const auto& [j, v] : combo) solved.append(std::to_string(k) + '\t' + std::to_string(j) + '\t' + v.str() + '\n');
    solved.finish();
  }
  plan::put_section(out.payload, "rows", gate);
  if (!cache_path.empty()) {  // for the next level (an odd level repeats these rows): whole or not at all
    {
      std::ofstream o(cache_path + ".tmp", std::ios::binary);
      o << "MQMELIM1 " << out.primes << ' ' << out.bits << '\n';
      o.write(reinterpret_cast<const char*>(out.payload.data()), static_cast<std::streamsize>(out.payload.size()));
    }
    std::rename((cache_path + ".tmp").c_str(), cache_path.c_str());
  }
  return out;
}

}  // namespace mqm::steps::elimination
