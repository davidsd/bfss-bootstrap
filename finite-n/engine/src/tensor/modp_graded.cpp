#include "tensor/modp_graded.h"

#if defined(__APPLE__)
#include <malloc/malloc.h>
#elif defined(__GLIBC__)
#include <malloc.h>
#endif

#if defined(__x86_64__)
#include <immintrin.h>
#endif

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <map>
#include <mutex>
#include <string>
#include <unordered_map>
#include <utility>
#include <stdexcept>

namespace mqm::modp {

Subsets::Subsets(int m) : M(m) {
  if (m < 0 || m > 24) throw std::invalid_argument("modp::Subsets: at most 24 fermion positions");
  by_size.resize(m + 1);
  index_of.resize(m + 1);
  for (std::uint32_t mask = 0; mask < (1u << m); ++mask) by_size[__builtin_popcount(mask)].push_back(mask);
  for (int s = 0; s <= m; ++s) {
    std::sort(by_size[s].begin(), by_size[s].end());
    index_of[s].assign(std::size_t{1} << m, -1);
    for (std::size_t k = 0; k < by_size[s].size(); ++k) index_of[s][by_size[s][k]] = static_cast<int>(k);
  }
}

int Subsets::index(std::uint32_t mask) const { return index_of[__builtin_popcount(mask)][mask]; }

GTensor from_plain(const Tensor& t) { return GTensor{t.labels, t.dims, 0, t.data}; }

GTensor fermion_point(const Fp& f, const Subsets& sub, const std::vector<int>& labels, const std::vector<int>& dims,
                      const std::vector<int>& thetas, const std::vector<const std::vector<std::uint64_t>*>& vecs) {
  GTensor g{labels, dims, 1, {}};
  std::size_t entries = 1;
  for (int d : dims) entries *= static_cast<std::size_t>(d);
  const int w = sub.count(1);
  g.data.assign(entries * w, 0);
  for (std::size_t k = 0; k < thetas.size(); ++k) {
    const int s = sub.index(1u << thetas[k]);
    for (std::size_t e = 0; e < entries; ++e) g.data[e * w + s] = (*vecs[k])[e] % f.p;
  }
  return g;
}

namespace {

std::size_t entries_of(const std::vector<int>& dims) {
  std::size_t s = 1;
  for (int d : dims) s *= static_cast<std::size_t>(d);
  return s;
}

std::vector<std::size_t> strides_of(const std::vector<int>& dims) {
  std::vector<std::size_t> s(dims.size(), 1);
  for (int k = static_cast<int>(dims.size()) - 2; k >= 0; --k) s[k] = s[k + 1] * static_cast<std::size_t>(dims[k + 1]);
  return s;
}

// data reordered to `order`, keeping the subset block of each entry together
// 2026-12-01: the same output as the element-by-element loop before (kept as permuted_reference,
// MQM_PERMUTE_CHECK=1 compares), with the source offset carried by an odometer instead of recomputed per entry, the
// trailing axes that keep their place copied as one block, and the last moved axis as a strided inner loop (measured
// SU(4) L10 rows: the old loop was ~45 % of the point probes' samples, beside the pair contractions)
std::vector<std::uint64_t> permuted_reference(const GTensor& t, const std::vector<int>& order, int w) {
  const std::size_t n = entries_of(t.dims);
  std::vector<std::uint64_t> out(n * w);
  const std::vector<std::size_t> src = strides_of(t.dims);
  std::vector<int> dims(order.size());
  for (std::size_t k = 0; k < order.size(); ++k) dims[k] = t.dims[order[k]];
  std::vector<int> idx(order.size(), 0);
  for (std::size_t lin = 0; lin < n; ++lin) {
    std::size_t s = 0;
    for (std::size_t k = 0; k < order.size(); ++k) s += static_cast<std::size_t>(idx[k]) * src[order[k]];
    std::copy(t.data.begin() + static_cast<std::ptrdiff_t>(s * w), t.data.begin() + static_cast<std::ptrdiff_t>(s * w + w),
              out.begin() + static_cast<std::ptrdiff_t>(lin * w));
    for (int k = static_cast<int>(order.size()) - 1; k >= 0; --k) {
      if (++idx[k] < dims[k]) break;
      idx[k] = 0;
    }
  }
  return out;
}

std::vector<std::uint64_t> permuted(const GTensor& t, const std::vector<int>& order, int w) {
  const std::size_t n = entries_of(t.dims), R = order.size();
  std::vector<std::uint64_t> out(n * static_cast<std::size_t>(w));
  if (n == 0) return out;
  const std::uint64_t* in = t.data.data();
  std::uint64_t* o = out.data();
  // the trailing axes in place (order[k] == k for k >= tail): a contiguous block of B entries in both layouts
  std::size_t tail = R;
  while (tail > 0 && order[tail - 1] == static_cast<int>(tail - 1)) --tail;
  std::size_t B = static_cast<std::size_t>(w);
  for (std::size_t k = tail; k < R; ++k) B *= static_cast<std::size_t>(t.dims[k]);
  if (tail == 0) {  // the identity
    std::copy(in, in + n * static_cast<std::size_t>(w), o);
    return out;
  }
  const std::vector<std::size_t> src = strides_of(t.dims);
  // the moved axes [0, tail) in output order: their extents and source strides (in entries of w words)
  std::vector<std::size_t> dim(tail), str(tail);
  for (std::size_t k = 0; k < tail; ++k) dim[k] = static_cast<std::size_t>(t.dims[order[k]]), str[k] = src[order[k]] * static_cast<std::size_t>(w);
  const std::size_t last = tail - 1, dl = dim[last], sl = str[last];
  const std::size_t outer = n * static_cast<std::size_t>(w) / (B * dl);  // odometer steps over the axes [0, last)
  std::vector<std::size_t> idx(last, 0);
  std::size_t s = 0;
  for (std::size_t q = 0; q < outer; ++q) {
    if (B == 1) {
      for (std::size_t i = 0; i < dl; ++i) *o++ = in[s + i * sl];
    } else {
      for (std::size_t i = 0; i < dl; ++i, o += B) std::copy(in + s + i * sl, in + s + i * sl + B, o);
    }
    for (std::size_t k = last; k-- > 0;) {
      if (++idx[k] < dim[k]) {
        s += str[k];
        break;
      }
      s -= str[k] * (dim[k] - 1);
      idx[k] = 0;
    }
  }
  static const bool check = std::getenv("MQM_PERMUTE_CHECK") != nullptr;
  if (check && out != permuted_reference(t, order, w)) throw std::logic_error("modp_graded: permuted differs from the reference");
  return out;
}

// sign of theta_S theta_T = sign * theta_{S u T} for disjoint S, T: (-1)^{#{(s, t): s in S, t in T, s > t}}
int merge_sign(std::uint32_t S, std::uint32_t T) {
  int inv = 0;
  for (std::uint32_t s = S; s; s &= s - 1) {
    const int b = __builtin_ctz(s);
    inv += __builtin_popcount(T & ((1u << b) - 1));
  }
  return (inv & 1) ? -1 : 1;
}

// x mod p for a 128-bit x: one hardware division when the high word is zero (the usual case), three otherwise; r64 is
// 2^64 mod p (p < 2^31, so every intermediate fits 64 bits).
inline std::uint64_t reduce128(unsigned __int128 x, std::uint64_t p, std::uint64_t r64) {
  const std::uint64_t hi = static_cast<std::uint64_t>(x >> 64), lo = static_cast<std::uint64_t>(x);
  if (!hi) return lo % p;
  return ((hi % p) * r64 % p + lo % p) % p;
}

bool is_identity(const std::vector<int>& order) {
  for (std::size_t k = 0; k < order.size(); ++k)
    if (order[k] != static_cast<int>(k)) return false;
  return true;
}

// TEMP profiling (2026-11-24), MQM_GPAIR_STATS=1: every pairwise contraction by shape (batch, a's free
// entries, shared entries, b's free entries, subsets of a, of b, disjoint subset pairs): calls, multiply-adds and wall
// time of its three parts (reordering the operands, the sums, the reductions); the dearest shapes at exit.
struct GpairStats {
  struct Row { std::uint64_t calls = 0; double macs = 0, perm = 0, loop = 0, red = 0, nz = 0, ent = 0; };
  std::mutex m;
  std::map<std::array<std::size_t, 7>, Row> rows;
  ~GpairStats() {
    if (rows.empty()) return;
    std::vector<std::pair<double, const std::pair<const std::array<std::size_t, 7>, Row>*>> v;
    Row all;
    for (const auto& kv : rows) {
      v.push_back({kv.second.perm + kv.second.loop + kv.second.red, &kv});
      all.calls += kv.second.calls, all.macs += kv.second.macs, all.perm += kv.second.perm, all.loop += kv.second.loop, all.red += kv.second.red;
    }
    std::sort(v.begin(), v.end(), [](const auto& x, const auto& y) { return x.first > y.first; });
    std::fprintf(stderr, "gpair: %llu calls, %.4g macs, reorder %.2f s, sums %.2f s, reductions %.2f s (thread-seconds): %.2f ns a mac\n",
                 static_cast<unsigned long long>(all.calls), all.macs, all.perm, all.loop, all.red, 1e9 * (all.perm + all.loop + all.red) / std::max(1.0, all.macs));
    for (std::size_t i = 0; i < v.size() && i < 30; ++i) {
      const auto& k = v[i].second->first;
      const Row& r = v[i].second->second;
      std::fprintf(stderr, "  gpair batch %zu m %zu k %zu n %zu wa %zu wb %zu ops %zu: %llu calls, %.3g macs, a nonzero %.0f%%, reorder %.2f s, sums %.2f s (%.2f ns a mac), reductions %.2f s\n",
                   k[0], k[1], k[2], k[3], k[4], k[5], k[6], static_cast<unsigned long long>(r.calls), r.macs, 100 * r.nz / std::max(1.0, r.ent), r.perm, r.loop,
                   1e9 * r.loop / std::max(1.0, r.macs), r.red);
    }
  }
};
GpairStats g_gpair_stats;
const bool g_gpair_on = std::getenv("MQM_GPAIR_STATS") != nullptr;

// The pairwise contraction a * b (the first operand is iterated over its nonzero entries: callers pass the sparser
// one first).
#if defined(__x86_64__) && defined(__GNUC__)
#define MQM_GPAIR_AVX2 1
// lo[i] += low 32 bits of x * b[i], hi[i] += its high bits (x, b[i] < 2^32), four at a time. Built for AVX2 whatever the
// file's flags are (the engine's x86 builds carry no -march) and called only where the processor has it.
__attribute__((target("avx2"))) void axpy_split_avx2(std::uint64_t* lo, std::uint64_t* hi, const std::uint64_t* b, std::uint64_t x,
                                                     std::size_t n) {
  const __m256i vx = _mm256_set1_epi64x(static_cast<long long>(x)), mask = _mm256_set1_epi64x(0xffffffffll);
  std::size_t i = 0;
  for (; i + 4 <= n; i += 4) {
    const __m256i pr = _mm256_mul_epu32(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(b + i)), vx);
    const __m256i l = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(lo + i));
    const __m256i h = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(hi + i));
    _mm256_storeu_si256(reinterpret_cast<__m256i*>(lo + i), _mm256_add_epi64(l, _mm256_and_si256(pr, mask)));
    _mm256_storeu_si256(reinterpret_cast<__m256i*>(hi + i), _mm256_add_epi64(h, _mm256_srli_epi64(pr, 32)));
  }
  for (; i < n; ++i) {
    const std::uint64_t pr = x * b[i];
    lo[i] += pr & 0xffffffffull, hi[i] += pr >> 32;
  }
}
const bool g_have_avx2 = __builtin_cpu_supports("avx2");
const bool g_gpair_scalar = std::getenv("MQM_GPAIR") && std::string(std::getenv("MQM_GPAIR")) == "scalar";  // no AVX2 path
#else
#define MQM_GPAIR_AVX2 0
#endif

GTensor gpair_impl(const Fp& f, const Subsets& sub, const GTensor& a, const GTensor& b, bool old_loops, bool count) {
  GradedStats& st = graded_stats();
  // the batch index: kept, never summed; multiplied batch by batch when both carry it
  const auto ita = std::find(a.labels.begin(), a.labels.end(), kBatch);
  const auto itb = std::find(b.labels.begin(), b.labels.end(), kBatch);
  const bool batched = ita != a.labels.end() && itb != b.labels.end();
  const int ba = batched ? static_cast<int>(ita - a.labels.begin()) : -1;
  const int bb = batched ? static_cast<int>(itb - b.labels.begin()) : -1;
  const std::size_t nb = batched ? static_cast<std::size_t>(a.dims[ba]) : 1;
  std::vector<int> a_free, a_sh, b_free, b_sh;
  for (std::size_t i = 0; i < a.labels.size(); ++i) {
    if (static_cast<int>(i) == ba) continue;
    auto it = std::find(b.labels.begin(), b.labels.end(), a.labels[i]);
    if (it == b.labels.end()) a_free.push_back(static_cast<int>(i));
    else a_sh.push_back(static_cast<int>(i)), b_sh.push_back(static_cast<int>(it - b.labels.begin()));
  }
  for (std::size_t j = 0; j < b.labels.size(); ++j) {
    if (static_cast<int>(j) == bb) continue;
    if (std::find(a.labels.begin(), a.labels.end(), b.labels[j]) == a.labels.end()) b_free.push_back(static_cast<int>(j));
  }
  std::size_t m = 1, k = 1, n = 1;
  for (int i : a_free) m *= a.dims[i];
  for (int i : a_sh) k *= a.dims[i];
  for (int j : b_free) n *= b.dims[j];
  const int wa = sub.count(a.degree), wb = sub.count(b.degree);
  const int dc = a.degree + b.degree;
  if (dc > sub.M) throw std::logic_error("modp::gpair: degree exceeds the thetas");
  const int wc = sub.count(dc);
  std::vector<int> ao, bo;
  if (batched) ao.push_back(ba), bo.push_back(bb);
  ao.insert(ao.end(), a_free.begin(), a_free.end());
  ao.insert(ao.end(), a_sh.begin(), a_sh.end());
  bo.insert(bo.end(), b_sh.begin(), b_sh.end());
  bo.insert(bo.end(), b_free.begin(), b_free.end());
  const auto gp_t0 = std::chrono::steady_clock::now();
  std::vector<std::uint64_t> abuf, bbuf;  // copies only when the order differs
  const std::uint64_t* A = is_identity(ao) ? a.data.data() : (abuf = permuted(a, ao, wa)).data();  // [nb][m][k][wa]
  const std::uint64_t* B = is_identity(bo) ? b.data.data() : (bbuf = permuted(b, bo, wb)).data();  // [nb][k][n][wb]
  const std::uint64_t r64 = static_cast<std::uint64_t>((static_cast<unsigned __int128>(1) << 64) % f.p);
  // disjoint subset pairs and their products
  struct PairOp { int sa, sb, sc; bool neg; };
  std::vector<PairOp> ops;
  for (int sa = 0; sa < wa; ++sa)
    for (int sb = 0; sb < wb; ++sb) {
      const std::uint32_t S = sub.by_size[a.degree][sa], T = sub.by_size[b.degree][sb];
      if (S & T) continue;
      ops.push_back({sa, sb, sub.index(S | T), merge_sign(S, T) < 0});
    }
  const auto gp_t1 = std::chrono::steady_clock::now();
  double gp_red = 0;
  GTensor c;
  if (batched) c.labels.push_back(kBatch), c.dims.push_back(static_cast<int>(nb));
  for (int i : a_free) c.labels.push_back(a.labels[i]), c.dims.push_back(a.dims[i]);
  for (int j : b_free) c.labels.push_back(b.labels[j]), c.dims.push_back(b.dims[j]);
  c.degree = dc;
  c.fpos = a.fpos;
  c.fpos.insert(c.fpos.end(), b.fpos.begin(), b.fpos.end());
  c.data.assign(nb * m * n * wc, 0);
  if (count) {
    ++st.pairs;
    st.macs += static_cast<std::uint64_t>(nb) * m * k * n * ops.size();
    st.largest = std::max<std::uint64_t>(st.largest, static_cast<std::uint64_t>(c.data.size()));
  }
  // C[r][col][sc] = sum_t sum_ops +-A[r][t][sa] B[t][col][sb]. 2026-11-24 (MQM_GPAIR=old: the loops before):
  // per (r, t) the ops with a nonzero A entry are gathered once (x and the op's places), then every column takes them in
  // turn. One column's sums (2 wc 128-bit accumulators: the positive parts, then the negative ones) and one column of B
  // (wb words) stay in the first-level cache, where the old order (op outside, columns inside, strides wb and wc) walked
  // the whole row of accumulators for every op (measured on workstation D, SU(2) L12 keys: 1.0 to 2.9 ns a multiply-add,
  // five to ten cycles). Raw products are below 2^62 for p < 2^31 and are never reduced inside the sum; a wide prime
  // folds the sums every fold_every steps of t. The reductions: nothing for an entry no product reached, else Barrett
  // by floor(2^64 / p) (the hardware division was a quarter of the kernel's time there).
  std::size_t fold_every = 0;
  if (f.wide()) {
    const std::size_t per = std::max<std::size_t>(1, ops.size()), lazy = f.lazy_terms();
    if (lazy < 2 * per) throw std::logic_error("modp::gpair: the prime is too wide for this product's lazy sums");
    fold_every = lazy / per - 1;
  }
  if (old_loops) {
    std::vector<unsigned __int128> acc(n * wc), nacc(n * wc);
    for (std::size_t q = 0; q < nb; ++q) {
      const std::uint64_t* Aq = A + q * m * k * wa;
      const std::uint64_t* Bq = B + q * k * n * wb;
      std::uint64_t* Cq = c.data.data() + q * m * n * wc;
      for (std::size_t r = 0; r < m; ++r) {
        std::fill(acc.begin(), acc.end(), 0);
        std::fill(nacc.begin(), nacc.end(), 0);
        for (std::size_t t = 0; t < k; ++t) {
          if (fold_every && t > 0 && t % fold_every == 0)  // a wide prime: the sums reduced before they can overflow
            for (std::size_t e = 0; e < n * wc; ++e) acc[e] = f.reduce128(acc[e]), nacc[e] = f.reduce128(nacc[e]);
          const std::uint64_t* ae = Aq + (r * k + t) * wa;
          const std::uint64_t* brow = Bq + t * n * wb;
          for (const PairOp& op : ops) {
            const std::uint64_t x = ae[op.sa];
            if (!x) continue;
            unsigned __int128* target = op.neg ? nacc.data() : acc.data();
            const std::uint64_t* bp = brow + op.sb;
            unsigned __int128* tp = target + op.sc;
            for (std::size_t col = 0; col < n; ++col, bp += wb, tp += wc) *tp += static_cast<unsigned __int128>(x) * *bp;
          }
        }
        std::uint64_t* ce = Cq + r * n * wc;
        const auto gp_r0 = g_gpair_on ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{};
        for (std::size_t e = 0; e < n * wc; ++e)
          ce[e] = f.wide() ? f.sub(f.reduce128(acc[e]), f.reduce128(nacc[e])) : f.sub(reduce128(acc[e], f.p, r64), reduce128(nacc[e], f.p, r64));
        if (g_gpair_on) gp_red += std::chrono::duration<double>(std::chrono::steady_clock::now() - gp_r0).count();
      }
    }
#if MQM_GPAIR_AVX2
  } else if (g_have_avx2 && !g_gpair_scalar && !f.wide() && n >= 8) {
    // A narrow prime and at least eight columns (2026-11-24): B by subset with its columns contiguous, the sums by subset
    // likewise, so one op is one axpy over the columns, four at a time. A product (below 2^62) is split into its low
    // and high 32 bits, each summed in 64 bits (no carry between lanes; an entry takes far fewer than 2^32 products); a
    // negative op multiplies by p - x instead of keeping negative sums apart. Measured on workstation D (SU(2) L12 keys): the
    // scalar loops take 1.0 to 1.2 ns a multiply-add whichever way they are ordered (six loads and two stores each).
    struct LiveV {
      std::uint64_t x;
      std::uint32_t sb, sc;
    };
    std::vector<LiveV> live(ops.size());
    const std::size_t wcs = static_cast<std::size_t>(wc), wbs = static_cast<std::size_t>(wb);
    std::vector<std::uint64_t> lo(wcs * n), hi(wcs * n), bs(k * wbs * n);
    std::vector<char> touched(wcs, 0);
    const std::uint64_t mu64 = ~std::uint64_t{0} / f.p;  // floor(2^64 / p) (p is odd)
    const auto red64 = [&](std::uint64_t x) {
      const std::uint64_t qq = static_cast<std::uint64_t>((static_cast<unsigned __int128>(x) * mu64) >> 64);
      std::uint64_t rr = x - qq * f.p;
      rr = rr >= f.p ? rr - f.p : rr;
      return rr >= f.p ? rr - f.p : rr;
    };
    const std::uint64_t r32 = (std::uint64_t{1} << 32) % f.p;
    for (std::size_t q = 0; q < nb; ++q) {
      const std::uint64_t* Aq = A + q * m * k * wa;
      const std::uint64_t* Bq = B + q * k * n * wb;
      std::uint64_t* Cq = c.data.data() + q * m * n * wc;
      for (std::size_t t = 0; t < k; ++t)  // bs[t][sb][col] = B[t][col][sb]
        for (std::size_t col = 0; col < n; ++col) {
          const std::uint64_t* src = Bq + (t * n + col) * wbs;
          std::uint64_t* dst = bs.data() + t * wbs * n + col;
          for (std::size_t sb = 0; sb < wbs; ++sb) dst[sb * n] = src[sb];
        }
      for (std::size_t r = 0; r < m; ++r) {
        bool any = false;
        for (std::size_t t = 0; t < k; ++t) {
          const std::uint64_t* ae = Aq + (r * k + t) * wa;
          std::size_t L = 0;
          for (const PairOp& op : ops) {
            const std::uint64_t x = ae[op.sa];
            if (x) live[L++] = LiveV{op.neg ? f.p - x : x, static_cast<std::uint32_t>(op.sb), static_cast<std::uint32_t>(op.sc)};
          }
          if (!L) continue;
          const std::uint64_t* bt = bs.data() + t * wbs * n;
          for (std::size_t i = 0; i < L; ++i) {
            const std::size_t sc = live[i].sc;
            if (!touched[sc]) {
              touched[sc] = 1;
              std::fill(lo.begin() + static_cast<std::ptrdiff_t>(sc * n), lo.begin() + static_cast<std::ptrdiff_t>((sc + 1) * n), 0);
              std::fill(hi.begin() + static_cast<std::ptrdiff_t>(sc * n), hi.begin() + static_cast<std::ptrdiff_t>((sc + 1) * n), 0);
            }
            axpy_split_avx2(lo.data() + sc * n, hi.data() + sc * n, bt + live[i].sb * n, live[i].x, n);
          }
          any = true;
        }
        if (!any) continue;  // (zero from c.data.assign)
        const auto gp_r0 = g_gpair_on ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{};
        std::uint64_t* ce = Cq + r * n * wc;
        for (std::size_t sc = 0; sc < wcs; ++sc) {
          if (!touched[sc]) continue;
          touched[sc] = 0;
          const std::uint64_t* l = lo.data() + sc * n;
          const std::uint64_t* h = hi.data() + sc * n;
          for (std::size_t col = 0; col < n; ++col)
            if (l[col] | h[col]) ce[col * wcs + sc] = red64(red64(h[col]) * r32 + red64(l[col]));
        }
        if (g_gpair_on) gp_red += std::chrono::duration<double>(std::chrono::steady_clock::now() - gp_r0).count();
      }
    }
#endif
  } else {
    struct Live {
      std::uint64_t x;
      std::uint32_t sb, sc2;  // B's subset; the accumulator: sc, or wc + sc for a negative product
    };
    std::vector<Live> live(ops.size());
    const std::size_t w2 = 2 * static_cast<std::size_t>(wc);
    std::vector<unsigned __int128> acc(n * w2);
    const std::uint64_t mu64 = ~std::uint64_t{0} / f.p;  // floor(2^64 / p) (p is odd)
    const auto red64 = [&](std::uint64_t x) {  // x mod p: the quotient estimate is short by at most 2
      const std::uint64_t qq = static_cast<std::uint64_t>((static_cast<unsigned __int128>(x) * mu64) >> 64);
      std::uint64_t rr = x - qq * f.p;
      rr = rr >= f.p ? rr - f.p : rr;
      return rr >= f.p ? rr - f.p : rr;
    };
    const auto red128 = [&](unsigned __int128 x) -> std::uint64_t {
      if (f.wide()) return f.reduce128(x);
      const std::uint64_t hi = static_cast<std::uint64_t>(x >> 64), lo = static_cast<std::uint64_t>(x);
      if (!hi) return red64(lo);
      return red64(red64(hi) * r64 + red64(lo));  // p < 2^31: the product is below 2^62
    };
    for (std::size_t q = 0; q < nb; ++q) {
      const std::uint64_t* Aq = A + q * m * k * wa;
      const std::uint64_t* Bq = B + q * k * n * wb;
      std::uint64_t* Cq = c.data.data() + q * m * n * wc;
      for (std::size_t r = 0; r < m; ++r) {
        std::fill(acc.begin(), acc.end(), 0);
        bool any = false;
        for (std::size_t t = 0; t < k; ++t) {
          if (fold_every && t > 0 && t % fold_every == 0)  // a wide prime: the sums reduced before they can overflow
            for (std::size_t e = 0; e < n * w2; ++e) acc[e] = f.reduce128(acc[e]);
          const std::uint64_t* ae = Aq + (r * k + t) * wa;
          std::size_t L = 0;
          for (const PairOp& op : ops) {
            const std::uint64_t x = ae[op.sa];
            if (x) live[L++] = Live{x, static_cast<std::uint32_t>(op.sb), static_cast<std::uint32_t>(op.neg ? wc + op.sc : op.sc)};
          }
          if (!L) continue;
          any = true;
          const std::uint64_t* bc = Bq + t * n * wb;
          unsigned __int128* ac = acc.data();
          const Live* lv = live.data();
          for (std::size_t col = 0; col < n; ++col, bc += wb, ac += w2)
            for (std::size_t i = 0; i < L; ++i) ac[lv[i].sc2] += static_cast<unsigned __int128>(lv[i].x) * bc[lv[i].sb];
        }
        std::uint64_t* ce = Cq + r * n * wc;  // (zero from c.data.assign)
        if (!any) continue;
        const auto gp_r0 = g_gpair_on ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{};
        const unsigned __int128* ac = acc.data();
        for (std::size_t col = 0; col < n; ++col, ac += w2, ce += wc)
          for (int sc = 0; sc < wc; ++sc) {
            const unsigned __int128 pos = ac[sc], neg = ac[wc + sc];
            if (pos | neg) ce[sc] = f.sub(red128(pos), red128(neg));
          }
        if (g_gpair_on) gp_red += std::chrono::duration<double>(std::chrono::steady_clock::now() - gp_r0).count();
      }
    }
  }
  if (g_gpair_on && count) {
    const auto gp_t2 = std::chrono::steady_clock::now();
    double nz = 0;
    const std::size_t aent = nb * m * k * static_cast<std::size_t>(wa);
    for (std::size_t e = 0; e < aent; ++e) nz += A[e] != 0;
    const std::lock_guard<std::mutex> hold(g_gpair_stats.m);
    GpairStats::Row& row = g_gpair_stats.rows[{nb, m, k, n, static_cast<std::size_t>(wa), static_cast<std::size_t>(wb), ops.size()}];
    ++row.calls;
    row.macs += static_cast<double>(nb) * static_cast<double>(m) * static_cast<double>(k) * static_cast<double>(n) * static_cast<double>(ops.size());
    row.perm += std::chrono::duration<double>(gp_t1 - gp_t0).count();
    row.loop += std::chrono::duration<double>(gp_t2 - gp_t1).count() - gp_red;
    row.red += gp_red;
    row.nz += nz, row.ent += static_cast<double>(aent);
  }
  return c;
}

// MQM_GPAIR=old: the loops before 2026-11-24. MQM_GPAIR_CHECK=1: every contraction by both and compared (a difference
// aborts; the count of comparisons at exit).
std::atomic<std::uint64_t> g_gpair_compared{0};
struct GpairCheckNote {
  ~GpairCheckNote() {
    if (g_gpair_compared.load())
      std::fprintf(stderr, "MQM_GPAIR_CHECK: %llu pairwise contractions agree between the two loop orders\n", static_cast<unsigned long long>(g_gpair_compared.load()));
  }
} g_gpair_check_note;

GTensor gpair_ordered(const Fp& f, const Subsets& sub, const GTensor& a, const GTensor& b) {
  static const bool old_loops = std::getenv("MQM_GPAIR") && std::string(std::getenv("MQM_GPAIR")) == "old";
  static const bool check = std::getenv("MQM_GPAIR_CHECK") != nullptr;
  GTensor c = gpair_impl(f, sub, a, b, old_loops, true);
  if (check) {
    const GTensor d = gpair_impl(f, sub, a, b, !old_loops, false);
    if (c.data != d.data || c.labels != d.labels || c.dims != d.dims) {
      std::fprintf(stderr, "MQM_GPAIR_CHECK: the two loop orders differ\n");
      std::abort();
    }
    ++g_gpair_compared;
  }
  return c;
}

double density_of(const GTensor& t) {
  if (t.data.empty()) return 1;
  std::size_t nz = 0;
  for (std::uint64_t v : t.data) nz += v != 0;
  return static_cast<double>(nz) / static_cast<double>(t.data.size());
}

// a * b with the sparser operand iterated: the product b * a differs only in the order of its fermion letters, which
// the fpos tags record, so the canonical sign is unchanged.
GTensor gpair(const Fp& f, const Subsets& sub, const GTensor& a, const GTensor& b) {
  return density_of(b) < density_of(a) ? gpair_ordered(f, sub, b, a) : gpair_ordered(f, sub, a, b);
}

// The sign that takes the product of the fermion letters from merge order (fpos as merged) to position order: every
// fermion letter is odd, so it is the parity of the permutation. Untagged letters (empty fpos) count as in order.
bool odd_merge_order(const GTensor& t) {
  int inv = 0;
  for (std::size_t x = 0; x < t.fpos.size(); ++x)
    for (std::size_t y = x + 1; y < t.fpos.size(); ++y)
      if (t.fpos[x] > t.fpos[y]) ++inv;
  return (inv & 1) != 0;
}

// ---- contraction order: planned on shapes before any arithmetic, cached per network structure ----
using Shape = NetShape;

double binomial(int n, int k) {
  if (k < 0 || k > n) return 0;
  double r = 1;
  for (int i = 1; i <= k; ++i) r = r * (n - k + i) / i;
  return r;
}

double size_of(const Subsets& sub, const Shape& s) {
  double z = binomial(sub.M, s.degree);
  for (int d : s.dims) z *= d;
  return z;
}

struct PairCost {
  bool shared = false;  // a label other than the batch joins them
  bool valid = true;    // the degrees fit the thetas
  double macs = 0;      // multiply-adds of the pairwise contraction
  double out = 0;       // result size (entries x subsets)
  double growth = 0;    // result size minus the two input sizes
};

PairCost pair_cost(const Subsets& sub, const Shape& a, const Shape& b) {
  PairCost c;
  double m = 1, k = 1, n = 1, nb = 1;
  int batch = 1;
  bool ba = false, bb = false;
  for (std::size_t i = 0; i < a.labels.size(); ++i) {
    if (a.labels[i] == kBatch) {
      ba = true, batch = a.dims[i];
      continue;
    }
    if (std::find(b.labels.begin(), b.labels.end(), a.labels[i]) != b.labels.end()) k *= a.dims[i], c.shared = true;
    else m *= a.dims[i];
  }
  for (std::size_t j = 0; j < b.labels.size(); ++j) {
    if (b.labels[j] == kBatch) {
      bb = true, batch = b.dims[j];
      continue;
    }
    if (std::find(a.labels.begin(), a.labels.end(), b.labels[j]) == a.labels.end()) n *= b.dims[j];
  }
  if (ba && bb) nb = batch;
  else if (ba) m *= batch;
  else if (bb) n *= batch;
  const int dc = a.degree + b.degree;
  if (dc > sub.M) {
    c.valid = false;
    return c;
  }
  // the sparser operand is iterated over its nonzeros
  c.macs = nb * m * k * n * binomial(sub.M, a.degree) * binomial(sub.M - a.degree, b.degree) * std::min(a.density, b.density);
  c.out = nb * m * n * binomial(sub.M, dc);
  c.growth = c.out - size_of(sub, a) - size_of(sub, b);
  return c;
}

// The labels and dims of gpair(a, b)'s result, in gpair's order (batch first when both carry it).
Shape merge_shape(const Shape& a, const Shape& b) {
  Shape c;
  const auto ia = std::find(a.labels.begin(), a.labels.end(), kBatch);
  const auto ib = std::find(b.labels.begin(), b.labels.end(), kBatch);
  const bool batched = ia != a.labels.end() && ib != b.labels.end();
  if (batched) c.labels.push_back(kBatch), c.dims.push_back(a.dims[static_cast<std::size_t>(ia - a.labels.begin())]);
  for (std::size_t i = 0; i < a.labels.size(); ++i) {
    if (batched && a.labels[i] == kBatch) continue;
    if (std::find(b.labels.begin(), b.labels.end(), a.labels[i]) == b.labels.end())
      c.labels.push_back(a.labels[i]), c.dims.push_back(a.dims[i]);
  }
  for (std::size_t j = 0; j < b.labels.size(); ++j) {
    if (batched && b.labels[j] == kBatch) continue;
    if (std::find(a.labels.begin(), a.labels.end(), b.labels[j]) == a.labels.end())
      c.labels.push_back(b.labels[j]), c.dims.push_back(b.dims[j]);
  }
  // the result's density: each entry sums (shared dims) products, each nonzero with probability da * db
  double k = 1;
  for (std::size_t i = 0; i < a.labels.size(); ++i)
    if (a.labels[i] != kBatch && std::find(b.labels.begin(), b.labels.end(), a.labels[i]) != b.labels.end()) k *= a.dims[i];
  c.density = std::min(1.0, k * a.density * b.density);
  c.degree = a.degree + b.degree;
  return c;
}

using Order = std::vector<std::pair<std::uint16_t, std::uint16_t>>;

// Pair costs by node (a merged node keeps the first's slot), each recomputed only when one of its two nodes changes: the
// greedy orders below make the same comparisons in the same order as recomputing every pair at every step, with O(n^2)
// pair costs instead of O(n^3) (measured units SU(3) L9: planning was a quarter of the evaluation time).
struct PairCosts {
  static constexpr std::size_t kMaxCached = 1024;  // larger networks: costs computed when compared (n x n would not fit)
  const Subsets* sub;
  const std::vector<Shape>* net;
  std::size_t n = 0;
  std::vector<std::size_t> ids;  // per list position: its node
  std::vector<PairCost> cost;    // [min node][max node], n x n
  PairCosts(const Subsets& s, const std::vector<Shape>& shapes) : sub(&s), net(&shapes), n(shapes.size()) {
    if (n > kMaxCached) return;
    ids.resize(n);
    cost.resize(n * n);
    for (std::size_t i = 0; i < n; ++i) ids[i] = i;
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = i + 1; j < n; ++j) cost[i * n + j] = pair_cost(s, shapes[i], shapes[j]);
  }
  PairCost at(std::size_t i, std::size_t j) const {  // positions i < j
    return cost.empty() ? pair_cost(*sub, (*net)[i], (*net)[j]) : cost[ids[i] * n + ids[j]];
  }
  // net[i] became the merge of net[i] and net[j] (already erased from net): drop j, refresh i's pairs
  void merged(const Subsets& sub, const std::vector<Shape>& net, std::size_t i, std::size_t j) {
    if (cost.empty()) return;
    ids.erase(ids.begin() + static_cast<std::ptrdiff_t>(j));
    for (std::size_t k = 0; k < net.size(); ++k) {
      if (k == i) continue;
      const std::size_t a = std::min(k, i), b = std::max(k, i);
      cost[ids[a] * n + ids[b]] = pair_cost(sub, net[a], net[b]);
    }
  }
};

// One greedy order: at each step the pair (joined by a label whenever such a pair exists) with the least score: rule 0
// the growth of the stored size, rule 1 the multiply-adds, rule 2 the result size; ties by multiply-adds. The pairs are
// positions in the shrinking list (the second removed, the result in the first's place).
Order greedy_order(const Subsets& sub, std::vector<Shape> net, int rule, double& total, double& largest) {
  Order seq;
  total = 0;
  largest = 0;
  PairCosts costs(sub, net);
  while (net.size() > 1) {
    std::size_t bi = 0, bj = 1;
    PairCost best;
    double best_score = 0;
    bool have = false;
    for (std::size_t i = 0; i < net.size(); ++i)
      for (std::size_t j = i + 1; j < net.size(); ++j) {
        const PairCost c = costs.at(i, j);
        if (!c.valid) continue;
        const double score = rule == 0 ? c.growth : rule == 1 ? c.macs : c.out;
        const bool better = !have || (c.shared && !best.shared) ||
                            (c.shared == best.shared &&
                             (score < best_score || (score == best_score && c.macs < best.macs)));
        if (better) bi = i, bj = j, best = c, best_score = score, have = true;
      }
    if (!have) throw std::logic_error("modp: no contractible pair (the degrees exceed the thetas)");
    seq.emplace_back(static_cast<std::uint16_t>(bi), static_cast<std::uint16_t>(bj));
    total += best.macs;
    largest = std::max(largest, best.out);
    net[bi] = merge_shape(net[bi], net[bj]);
    net.erase(net.begin() + static_cast<std::ptrdiff_t>(bj));
    costs.merged(sub, net, bi, bj);
  }
  return seq;
}

// A randomized greedy order: at each step the joined pairs ranked by multiply-adds (ties by growth), the best taken
// with probability 1/2, else one of the next three. Deterministic for a given rng state.
Order random_greedy_order(const Subsets& sub, std::vector<Shape> net, modp::Rng& rng, double& total, double& largest) {
  Order seq;
  total = 0;
  largest = 0;
  struct Cand {
    double macs, growth, out;
    std::size_t i, j;
  };
  std::vector<Cand> cands;
  PairCosts costs(sub, net);
  while (net.size() > 1) {
    cands.clear();
    bool any_shared = false;
    for (std::size_t i = 0; i < net.size(); ++i)
      for (std::size_t j = i + 1; j < net.size(); ++j) {
        const PairCost c = costs.at(i, j);
        if (!c.valid) continue;
        if (c.shared && !any_shared) cands.clear(), any_shared = true;
        if (c.shared != any_shared) continue;
        cands.push_back(Cand{c.macs, c.growth, c.out, i, j});
      }
    if (cands.empty()) throw std::logic_error("modp: no contractible pair (the degrees exceed the thetas)");
    std::sort(cands.begin(), cands.end(), [](const Cand& a, const Cand& b) {
      return a.macs < b.macs || (a.macs == b.macs && a.growth < b.growth);
    });
    std::size_t pick = 0;
    if (cands.size() > 1 && rng.below(2)) pick = 1 + rng.below(std::min<std::size_t>(3, cands.size() - 1));
    const Cand c = cands[pick];
    seq.emplace_back(static_cast<std::uint16_t>(c.i), static_cast<std::uint16_t>(c.j));
    total += c.macs;
    largest = std::max(largest, c.out);
    net[c.i] = merge_shape(net[c.i], net[c.j]);
    net.erase(net.begin() + static_cast<std::ptrdiff_t>(c.j));
    costs.merged(sub, net, c.i, c.j);
  }
  return seq;
}

// The structure of a network as a key: per tensor its degree, dims and labels renamed by first occurrence (the batch
// kept), and the thetas. Networks with equal keys have the same best order.
double density_value(const GTensor& g) { return density_of(g); }
double density_value(const NetShape& s) { return s.density; }

// densities enter the key in powers of two (they steer the order; the exact value does not)
int density_bucket(double d) {
  if (d <= 0) return 64;
  return std::min(64, std::max(0, static_cast<int>(std::floor(-std::log2(d)))));
}

template <class T>
std::string structure_key(const Subsets& sub, const std::vector<T>& net) {
  std::vector<int> key{sub.M, static_cast<int>(net.size())};
  std::vector<std::pair<int, int>> seen;  // label -> canonical id
  for (const T& g : net) {
    key.push_back(g.degree);
    key.push_back(density_bucket(density_value(g)));
    key.push_back(static_cast<int>(g.labels.size()));
    for (std::size_t i = 0; i < g.labels.size(); ++i) {
      int id = -1;
      if (g.labels[i] != kBatch) {
        for (const auto& [l, c] : seen)
          if (l == g.labels[i]) id = c;
        if (id < 0) id = static_cast<int>(seen.size()), seen.emplace_back(g.labels[i], id);
      } else {
        id = -2;
      }
      key.push_back(id);
      key.push_back(g.dims[i]);
    }
  }
  return std::string(reinterpret_cast<const char*>(key.data()), key.size() * sizeof(int));
}

struct Planned {
  Order order;
  double macs = 0;
  double largest = 0;  // the largest intermediate (entries x subsets)
};

// The most entries (x subsets) an intermediate may have when an order within it exists: 2^24 entries are 128 MiB, so a
// pairwise contraction holds at most a few hundred MiB per thread. Measured without it: a four-spinor sector under a
// subgroup peaked at 1.85 GB on one thread (and the allocator kept 2.1 GB of freed blocks), as did larger levels.
constexpr double kIntermediateCap = static_cast<double>(std::size_t{1} << 24);

// Whether order a beats order b: within the memory budget before over it, then by multiply-adds; two orders over the
// budget by their largest intermediate.
bool better_order(double macs_a, double largest_a, double macs_b, double largest_b) {
  const bool fit_a = largest_a <= kIntermediateCap, fit_b = largest_b <= kIntermediateCap;
  if (fit_a != fit_b) return fit_a;
  if (!fit_a) return largest_a < largest_b || (largest_a == largest_b && macs_a < macs_b);
  return macs_a < macs_b;
}

// The cheapest of the greedy orders by planned multiply-adds within the memory budget, cached per structure (bounded;
// per thread).
template <class T>
const Planned& best_order(const Subsets& sub, const std::vector<T>& net) {
  thread_local std::unordered_map<std::string, Planned> cache;
  std::string key = structure_key(sub, net);
  const auto it = cache.find(key);
  if (it != cache.end()) return it->second;
  std::vector<Shape> shapes;
  shapes.reserve(net.size());
  for (const T& g : net) shapes.push_back(Shape{g.labels, g.dims, g.degree, density_value(g)});
  Planned best;
  for (int rule = 0; rule < 3; ++rule) {
    double total = 0, largest = 0;
    Order seq = greedy_order(sub, shapes, rule, total, largest);
    if (rule == 0 || better_order(total, largest, best.macs, best.largest))
      best.order = std::move(seq), best.macs = total, best.largest = largest;
  }
  // planning effort in proportion to the planned work: an expensive network (or one over the memory budget) gets
  // randomized greedy orders too (their cost is microseconds against the contraction's), the best kept
  const int trials = best.macs > 1e8 || best.largest > kIntermediateCap ? 256 : best.macs > 1e7 ? 32 : best.macs > 1e6 ? 8 : 0;
  modp::Rng rng(0x706C616E ^ static_cast<std::uint64_t>(shapes.size()));
  for (int t = 0; t < trials; ++t) {
    double total = 0, largest = 0;
    Order seq = random_greedy_order(sub, shapes, rng, total, largest);
    if (better_order(total, largest, best.macs, best.largest))
      best.order = std::move(seq), best.macs = total, best.largest = largest;
  }
  if (cache.size() >= (std::size_t{1} << 14)) cache.clear();
  return cache.emplace(std::move(key), std::move(best)).first->second;
}

// Contracts the network to one tensor along the planned order.
GTensor contract_planned(const Fp& f, const Subsets& sub, std::vector<GTensor> net) {
  const Order order = best_order(sub, net).order;
  for (const auto& [i, j] : order) {
    GTensor c = gpair(f, sub, net[i], net[j]);
    net.erase(net.begin() + static_cast<std::ptrdiff_t>(j));
    net[i] = std::move(c);
  }
  return std::move(net[0]);
}

}  // namespace

double planned_macs(const Subsets& sub, const std::vector<NetShape>& net) {
  if (net.size() < 2) return 0;
  return best_order(sub, net).macs;
}

GradedStats& graded_stats() {
  thread_local GradedStats s;
  return s;
}

std::uint64_t gcontract_top(const Fp& f, const Subsets& sub, std::vector<GTensor> net) {
  if (net.empty()) return sub.M == 0 ? 1 % f.p : 0;
  const GTensor t = contract_planned(f, sub, std::move(net));
  if (!t.labels.empty()) throw std::invalid_argument("modp::gcontract_top: a label occurs only once");
  if (t.degree != sub.M || t.data.empty()) return 0;
  return odd_merge_order(t) ? f.neg(t.data[0]) : t.data[0];  // canonical sign, as gcontract_top_batch
}

std::vector<std::uint64_t> gcontract_top_batch(const Fp& f, const Subsets& sub, std::vector<GTensor> net, int batch) {
  std::vector<std::uint64_t> out(static_cast<std::size_t>(batch), 0);
  if (net.empty()) return out;
  const GTensor t = contract_planned(f, sub, std::move(net));
  if (t.labels.size() != 1 || t.labels[0] != kBatch || t.dims[0] != batch)
    throw std::invalid_argument("modp::gcontract_top_batch: the network must close up to the batch index");
  if (t.degree != sub.M) return out;
  // canonical sign: the product was formed in merge order; reorder it to position order
  const bool neg = odd_merge_order(t);
  for (int q = 0; q < batch; ++q) {
    const std::uint64_t v = t.data[static_cast<std::size_t>(q)];  // wc = 1 at the top
    out[static_cast<std::size_t>(q)] = neg ? f.neg(v) : v;
  }
  return out;
}

}  // namespace mqm::modp

namespace mqm::modp {

double optimal_macs(const Subsets& sub, const std::vector<NetShape>& net) {
  const std::size_t n = net.size();
  if (n < 2) return 0;
  if (n > 18) throw std::invalid_argument("modp::optimal_macs: more than 18 tensors");
  const std::uint32_t full = (1u << n) - 1;
  std::vector<double> best(static_cast<std::size_t>(full) + 1, -1);
  std::vector<NetShape> shape(static_cast<std::size_t>(full) + 1);
  for (std::size_t i = 0; i < n; ++i) best[1u << i] = 0, shape[1u << i] = net[i];
  for (std::uint32_t s = 1; s <= full; ++s) {
    if ((s & (s - 1)) == 0) continue;  // a single tensor
    double b = -1;
    // every split s = a | (s ^ a) with a containing the lowest bit of s (each unordered split once)
    const std::uint32_t low = s & (~s + 1);
    for (std::uint32_t a = (s - 1) & s; a; a = (a - 1) & s) {
      if (!(a & low)) continue;
      const std::uint32_t c = s ^ a;
      if (best[a] < 0 || best[c] < 0) continue;
      const PairCost pc = pair_cost(sub, shape[a], shape[c]);
      if (!pc.valid) continue;
      const double v = best[a] + best[c] + pc.macs;
      if (b < 0 || v < b) b = v, shape[s] = merge_shape(shape[a], shape[c]);
    }
    best[s] = b;
  }
  return best[full];
}

}  // namespace mqm::modp

namespace mqm::modp {

Tensor gcontract_open(const Fp& f, std::vector<GTensor> net, const std::vector<int>& open) {
  for (const GTensor& g : net)
    if (g.degree != 0) throw std::invalid_argument("modp::gcontract_open: degree-0 tensors only");
  thread_local const Subsets none(0);
  Tensor out;
  if (net.empty()) {
    out.data = {1 % f.p};
    return out;
  }
  const GTensor t = contract_planned(f, none, std::move(net));
  if (t.labels.size() != open.size()) throw std::invalid_argument("modp::gcontract_open: open labels do not match");
  // reorder to `open`
  std::vector<int> pos(open.size());
  for (std::size_t k = 0; k < open.size(); ++k) {
    const auto it = std::find(t.labels.begin(), t.labels.end(), open[k]);
    if (it == t.labels.end()) throw std::invalid_argument("modp::gcontract_open: an open label is missing");
    pos[k] = static_cast<int>(it - t.labels.begin());
  }
  out.labels = open;
  for (int p : pos) out.dims.push_back(t.dims[static_cast<std::size_t>(p)]);
  out.data.assign(out.size(), 0);
  std::vector<std::size_t> src(t.labels.size(), 1);
  for (int k = static_cast<int>(t.labels.size()) - 2; k >= 0; --k)
    src[static_cast<std::size_t>(k)] = src[static_cast<std::size_t>(k) + 1] * static_cast<std::size_t>(t.dims[static_cast<std::size_t>(k) + 1]);
  std::vector<int> idx(open.size(), 0);
  for (std::size_t lin = 0; lin < out.data.size(); ++lin) {
    std::size_t at = 0;
    for (std::size_t k = 0; k < open.size(); ++k) at += static_cast<std::size_t>(idx[k]) * src[static_cast<std::size_t>(pos[k])];
    out.data[lin] = t.data[at];
    for (int k = static_cast<int>(open.size()) - 1; k >= 0; --k) {
      if (++idx[static_cast<std::size_t>(k)] < out.dims[static_cast<std::size_t>(k)]) break;
      idx[static_cast<std::size_t>(k)] = 0;
    }
  }
  return out;
}

}  // namespace mqm::modp

namespace mqm::modp {

void release_free_memory() {
#if defined(__APPLE__)
  malloc_zone_pressure_relief(nullptr, 0);
#elif defined(__GLIBC__)
  malloc_trim(0);
#endif
}

}  // namespace mqm::modp
