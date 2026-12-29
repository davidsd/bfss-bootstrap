#include "plan/open_coordinates.h"

#include <flint/nmod_mat.h>
#include <set>

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <atomic>
#include <chrono>
#include <functional>
#include <map>
#include <mutex>
#include <stdexcept>
#include <string>
#include <unordered_map>

#include "exact/parallel.h"
#include "plan/open_operators.h"
#include "plan/sectors.h"
#include "plan/units.h"
#include "tensor/basis.h"

namespace mqm::plan {

constexpr char kNoText[1] = {'\0'};  // an empty %s argument (no empty string literal: tools/check_no_reference_reads.sh)

namespace {

using Key = OpenCoordinates::Key;
using Sparse = std::vector<std::pair<std::uint32_t, std::uint64_t>>;
using Matrix = std::vector<std::vector<std::uint64_t>>;

inline int slot_get(Key k, std::size_t i) { return static_cast<int>((k >> (5 * i)) & 31u); }

double since(std::chrono::steady_clock::time_point t) {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count();
}

// the k x k permanent (bosons) or determinant (fermions) of M modulo p, by expansion along rows (M is sparse)
std::uint64_t perm_or_det(const modp::Fp& f, const Matrix& M, bool det) {
  const std::size_t k = M.size();
  std::uint64_t total = 0;
  std::function<void(std::size_t, std::uint32_t, std::uint64_t, bool)> rec = [&](std::size_t row, std::uint32_t used,
                                                                                std::uint64_t acc, bool neg) {
    if (row == k) {
      total = f.add(total, neg ? f.neg(acc) : acc);
      return;
    }
    for (std::size_t c = 0; c < k; ++c) {
      if ((used >> c) & 1u) continue;
      const std::uint64_t x = M[row][c];
      if (!x) continue;
      const bool flip = det && (__builtin_popcount(used >> (c + 1)) & 1);  // columns used so far to the right of c
      rec(row + 1, used | (1u << c), f.mul(acc, x), neg != flip);
    }
  };
  rec(0, 0, 1, false);
  return total;
}

std::uint64_t pack_slice(const std::vector<int>& comps) {
  std::uint64_t s = 0;
  for (std::size_t i = 0; i < comps.size(); ++i) s |= static_cast<std::uint64_t>(comps[i]) << (5 * i);
  return s;
}

// One open letter on one side: its weight basis over that side's field, its weight monomials' weight classes, and the
// expansions of real monomials (cached)
struct Letter {
  Matrix W, Winv;                      // W[c][w], Winv[w][c]
  std::vector<std::uint32_t> wclass;   // per weight monomial: its weight's class on this side
  std::mutex lock;
  std::unordered_map<std::uint64_t, std::shared_ptr<const Sparse>> exp;  // real monomial (packed slice) -> T e
};

struct Space {
  std::vector<std::uint32_t> mono;  // its monomials (dense indices)
  std::mutex lock;
  std::atomic<int> state{0};        // 1: kernels built
  std::atomic<int> hstate{0};       // ket side, 1: H built
  std::uint32_t k = 0, base = 0;    // U's rows; the first id of its rows (bra side: the coordinates; ket side: H's columns)
  std::vector<Sparse> ucol;         // per monomial: U's nonzero rows there
  Matrix V;                         // n_w x k, U V = 1
  std::vector<Sparse> hcol;         // ket side: per U row j, H's column j over bra coordinate ids
};

// [0, n) in ranges, on a leaf loop of the pool (exact::parallel_leaf: the caller, idle workers and the threads waiting
// on a weight space's lock) when the work is long (`cost` elementary steps), else on the caller. For the kernels and H
// of one weight space, which every thread that needs the space waits for (2026-11-24: SU(2) L15 Gram,
// sector X^12 of the batch of blocks 253-310, one core busy for 45 min and counting, 15 threads on the space's lock).
// The work is exact modular arithmetic on its own range: the same residues however the ranges are run.
// MQM_KERNELS_SERIAL=1: always on the caller.
template <class Work>
void leaf_ranges(std::size_t n, double cost, Work&& work) {
  static const bool serial = std::getenv("MQM_KERNELS_SERIAL") != nullptr;
  // MQM_KERNELS_LEAF_COST: the shortest work that goes to the pool (tests: 1 sends every loop there)
  static const double least = std::getenv("MQM_KERNELS_LEAF_COST") ? std::strtod(std::getenv("MQM_KERNELS_LEAF_COST"), nullptr) : 4e6;
  if (serial || n < 2 || cost < least) {
    work(std::size_t{0}, n);
    return;
  }
  const std::size_t chunks = std::min<std::size_t>(n, 256);
  exact::parallel_leaf(chunks, [&](std::size_t c) { work(n * c / chunks, n * (c + 1) / chunks); });
}

// A Casimir in a root basis (plan::SlotWeights::root_basis): C = sum_{a,b} g'^{ab} D_{X_a} D_{X_b} with X_a = sum_A M[A][a] G_A
// (each a root vector or a Cartan element: on a weight basis a root vector moves a component to one of another weight)
// and g' = Minv g Minv^T; the same operator as plan::OpenOperators' sum_{A,B} g^{AB} D_A D_B with far fewer terms
struct FastOp {
  bool ok = false;
  std::vector<std::vector<std::vector<Sparse>>> X;  // [a][letter][y]: (c, X_a[y][c]); an empty letter: X_a does not act there
  std::vector<Sparse> gp;                           // per b: (a, g'^{ab})
  // 2026-12-02, build n27: the square of the cubic Casimir, C3 = sum d'^{abc} D_{X_a} D_{X_b} D_{X_c} with
  // d' = d in the root basis (each index through Minv, as g'); d3[c][b]: its nonzero (a, d'^{abc})
  bool cubic = false;
  std::vector<std::vector<Sparse>> d3;
};

struct Side {
  const modp::Fp* f = nullptr;
  const SlotWeights* sw = nullptr;
  std::unique_ptr<OpenOperators> ops;
  std::mutex ops_lock;
  std::vector<FastOp> fast;  // per operator (built on first use, under ops_lock)
  std::atomic<bool> fast_built{false};  // (build n29: read without ops_lock once set)
  std::vector<Letter> letters;
  std::vector<std::vector<std::uint64_t>> eig;  // eigenvalue vectors kept (lambda; lambda-bar too in a real form)
  std::vector<std::vector<std::uint64_t>> killed;  // the eigenvalue vectors of the open letters' other irreps (every operator)
  std::vector<std::size_t> used;  // the operators the kernels take: those separating an irrep of the open letters from lambda
  std::vector<std::uint32_t> where_space, where_pos;
  std::vector<std::unique_ptr<Space>> spaces;
};

}  // namespace

struct OpenCoordinates::Impl {
  Plan aug;
  std::size_t first_open = 0, slots = 0;
  // the open letters' shape (both sides): dimension, count, statistics, first slot, metric, weight monomials, and the
  // form between the sides
  struct Shape {
    int d = 0, k = 0, offset = 0;
    bool fermion = false;
    std::vector<std::uint64_t> metric;   // the invariant form on the variables (real basis, diagonal)
    std::vector<std::vector<int>> mono;  // weight monomials (ascending components)
    std::unordered_map<std::uint64_t, std::uint32_t> id;
    std::vector<Sparse> partners;        // per ket weight monomial: D_m's nonzero entries (bra weight monomial, value)
    // derive()'s substitutions, tabulated: per weight monomial its distinct variables y (a boson's with its occurrences, a
    // fermion's with 1), and subst[(id * d + y) * d + c] the monomial with one y replaced by c -- its id, bit 31 the
    // fermion sign of sorting c into place; kNoSubst when a fermion's c is already there (a sort, a packed key and a hash
    // lookup per term before: with the column maps, about half of the kernels' time at SU(2) L9, 2026-10-08)
    std::vector<std::vector<std::pair<std::uint32_t, std::uint32_t>>> vars;
    std::vector<std::uint32_t> subst;
  };
  static constexpr std::uint32_t kNoSubst = ~std::uint32_t{0};
  // a sum over the side's dense monomial indices (thread-local, all zero between uses): the touched indices, each once or
  // more (a sum back at zero and touched again); read() visits each nonzero sum once and leaves the array zero
  struct DenseSum {
    std::vector<std::uint64_t> v;
    std::vector<std::uint32_t> touched;
    void fit(std::size_t n) {
      if (v.size() < n) v.resize(n, 0);
    }
    void add(const modp::Fp& F, std::uint32_t i, std::uint64_t w) {
      std::uint64_t& s = v[i];
      if (!s) touched.push_back(i);
      s = F.add(s, w);
    }
    template <class Fn>
    void read(Fn&& fn) {
      for (const std::uint32_t i : touched) {
        const std::uint64_t s = v[i];
        if (!s) continue;
        v[i] = 0;
        fn(i, s);
      }
      touched.clear();
    }
  };
  std::vector<Shape> shape;
  std::vector<std::size_t> stride;
  Side side[2];  // 0 the ket (f), 1 the bra (the conjugate field)
  bool identity = false;
  bool pure = false;
  std::atomic<std::uint32_t> next_id{0}, next_ket{0};
  std::vector<const Sparse*> ket_h;  // per ket row id: H's column there (sized to the monomials: k_w <= n_w)
  static constexpr std::size_t kShards = 64;
  struct KeyHash {
    std::size_t operator()(Key k) const {
      const std::uint64_t h = static_cast<std::uint64_t>(k) * 0x9E3779B97F4A7C15ull ^ static_cast<std::uint64_t>(k >> 64) * 0xBF58476D1CE4E5B9ull;
      return static_cast<std::size_t>(h ^ (h >> 29));
    }
  };
  struct Cache {
    std::mutex lock[kShards];
    std::unordered_map<Key, std::shared_ptr<const Column>, KeyHash> map[kShards];
  };
  Cache cache[2];
  Cache wcache[2];  // weight-basis columns (wcolumn), shared by the threads as column()'s (each thread built its own before)
  std::atomic<std::size_t> cached_entries{0}, built{0}, spaces_built{0};
  std::atomic<std::int64_t> space_ns{0};
  // bytes held by the built weight spaces: U's columns, V (dense, n_w x k: the ket side's freed once its H is built), H
  std::atomic<std::int64_t> bytes_u{0}, bytes_v{0}, bytes_h{0};
  static std::int64_t sparse_bytes(const std::vector<Sparse>& v) {
    std::int64_t b = 0;
    for (const Sparse& s : v) b += static_cast<std::int64_t>(s.capacity() * sizeof(Sparse::value_type));
    return b;
  }
  static std::int64_t matrix_bytes(const Matrix& m) {
    std::int64_t b = 0;
    for (const auto& r : m) b += static_cast<std::int64_t>(r.capacity() * sizeof(std::uint64_t));
    return b;
  }
  std::atomic<std::uint64_t> entries{0};  // column entries computed (a lock per column before: contended)
  // column entries kept per projector, MQM_OPEN_CACHE_ENTRIES (each thread also holds the ones it read, within its own
  // budget); the caches are emptied per landed sector (clear_columns). 2^20 before, never emptied: measured 2026-10-09,
  // SU(2) L14 sector X^8 (4 keys, 5,267 tasks) ~76 min, ~90% of it in wcolumn rebuilding columns
  static std::size_t cache_entries() {
    static const std::size_t n = std::getenv("MQM_OPEN_CACHE_ENTRIES")
                                     ? static_cast<std::size_t>(std::strtoull(std::getenv("MQM_OPEN_CACHE_ENTRIES"), nullptr, 10))
                                     : std::size_t{1} << 23;
    return n;
  }
  std::atomic<bool> cache_full_noted{false};
  std::atomic<std::size_t> refused{0};  // columns built and not kept (the budget full), so built again at their next use
  bool keep(std::size_t n) {  // whether a column of n entries joins the cache (a note when the budget first refuses one)
    if (cached_entries.load() + n > cache_entries()) {
      ++refused;
      if (!cache_full_noted.exchange(true))
        std::fprintf(stderr, "open coordinates: column cache full (%zu entries); later columns of this sector are not kept\n",
                     cached_entries.load());
      return false;
    }
    cached_entries += n;
    return true;
  }

  std::shared_ptr<const Sparse> expansion(int s, std::size_t l, std::uint64_t slice);
  void ensure_fast(int s);
  // D_X e_idx (X per letter and component), scaled, added into out
  void derive(const std::vector<std::vector<Sparse>>& X, std::uint32_t idx, std::uint64_t scale, const modp::Fp& F,
              DenseSum& out) const;
  void kernels(int s, Space& sp);
  void build_h(std::size_t si);
  std::shared_ptr<const Column> compute(int s, Key a);
};

// T e on one letter of side s: the real monomial (packed slice) as weight monomials, x_c = sum_w Winv[w][c] y_w multiplied
// out (a fermion letter's product anticommuting: y_w placed after the sorted ones passes those above it)
std::shared_ptr<const Sparse> OpenCoordinates::Impl::expansion(int s, std::size_t l, std::uint64_t slice) {
  Letter& L = side[s].letters[l];
  const Shape& S = shape[l];
  {
    const std::lock_guard<std::mutex> hold(L.lock);
    const auto it = L.exp.find(slice);
    if (it != L.exp.end()) return it->second;
  }
  const modp::Fp& F = *side[s].f;
  std::map<std::vector<int>, std::uint64_t> poly{{{}, 1}};
  for (int i = 0; i < S.k; ++i) {
    const int c = static_cast<int>((slice >> (5 * i)) & 31u);
    std::map<std::vector<int>, std::uint64_t> next;
    for (const auto& [m, v] : poly)
      for (int w = 0; w < S.d; ++w) {
        const std::uint64_t x = L.Winv[static_cast<std::size_t>(w)][static_cast<std::size_t>(c)];
        if (!x) continue;
        std::vector<int> o = m;
        const auto pos = std::lower_bound(o.begin(), o.end(), w);
        bool neg = false;
        if (S.fermion) {
          if (pos != o.end() && *pos == w) continue;
          neg = ((o.end() - pos) & 1) != 0;
        }
        o.insert(pos, w);
        std::uint64_t& slot = next[o];
        const std::uint64_t t = F.mul(v, x);
        slot = F.add(slot, neg ? F.neg(t) : t);
      }
    poly = std::move(next);
  }
  auto out = std::make_shared<Sparse>();
  for (const auto& [m, v] : poly)
    if (v) out->emplace_back(S.id.at(pack_slice(m)), v);
  const std::lock_guard<std::mutex> hold(L.lock);
  return L.exp.emplace(slice, std::move(out)).first->second;
}

// The side's Casimirs in a root basis (FastOp), once; a Pfaffian, or a factor whose adjoint action does not diagonalize,
// keeps plan::OpenOperators' rows
void OpenCoordinates::Impl::ensure_fast(int s) {
  Side& sd = side[s];
  // (build n29: every kernels() call took ops_lock here just to read the flag; 56 + 48 waiting threads in the stack
  // samples of SU(4) L10 on 64 threads while one thread held it for the cubic rows)
  if (sd.fast_built.load(std::memory_order_acquire)) return;
  const std::lock_guard<std::mutex> hold(sd.ops_lock);
  if (sd.fast_built.load(std::memory_order_relaxed)) return;
  const modp::Fp& F = *sd.f;
  const auto& ops = sd.ops->ops();
  sd.fast.assign(ops.size(), FastOp{});
  for (std::size_t o = 0; o < ops.size(); ++o) {
    if (!ops[o].quadratic()) continue;  // (a Pfaffian, the cubic square of build n24)
    const std::size_t c = ops[o].factor;
    const SlotWeights::RootBasis& rb = sd.sw->root_basis(c);
    const std::size_t n = rb.M.size();
    if (n == 0) continue;
    FastOp& fo = sd.fast[o];
    fo.X.assign(n, std::vector<std::vector<Sparse>>(shape.size()));
    for (std::size_t a = 0; a < n; ++a)
      for (std::size_t l = 0; l < shape.size(); ++l) {
        const std::size_t d = static_cast<std::size_t>(shape[l].d);
        Matrix x(d, std::vector<std::uint64_t>(d, 0));
        bool acts = false;
        for (std::size_t A = 0; A < n; ++A) {
          const std::uint64_t m = rb.M[A][a];
          if (!m) continue;
          const auto& G = sd.ops->generator(c, static_cast<int>(A));
          if (G[l].empty()) continue;
          acts = true;
          for (std::size_t y = 0; y < d; ++y)
            for (std::size_t z = 0; z < d; ++z)
              if (G[l][y][z]) x[y][z] = F.add(x[y][z], F.mul(m, G[l][y][z]));
        }
        if (!acts) continue;
        auto& out = fo.X[a][l];
        out.assign(d, {});
        for (std::size_t y = 0; y < d; ++y)
          for (std::size_t z = 0; z < d; ++z)
            if (x[y][z]) out[y].emplace_back(static_cast<std::uint32_t>(z), x[y][z]);
      }
    // g' = Minv g Minv^T, per b its nonzero (a, g'^{ab})
    const auto& g = sd.ops->inverse_form(c);
    Matrix t(n, std::vector<std::uint64_t>(n, 0));  // Minv g
    for (std::size_t a = 0; a < n; ++a)
      for (std::size_t A = 0; A < n; ++A) {
        if (!rb.Minv[a][A]) continue;
        for (std::size_t B = 0; B < n; ++B)
          if (g[A][B]) t[a][B] = F.add(t[a][B], F.mul(rb.Minv[a][A], g[A][B]));
      }
    fo.gp.assign(n, {});
    for (std::size_t a = 0; a < n; ++a)
      for (std::size_t b = 0; b < n; ++b) {
        std::uint64_t v = 0;
        for (std::size_t B = 0; B < n; ++B)
          if (t[a][B] && rb.Minv[b][B]) v = F.add(v, F.mul(t[a][B], rb.Minv[b][B]));
        if (v) fo.gp[b].emplace_back(static_cast<std::uint32_t>(a), v);
      }
    fo.ok = true;
  }
  // 2026-12-02, build n27: the cubic square in the same root basis, when its factor's Casimir has one.
  // Before (builds n25, n26) its rows came from plan::OpenOperators under ops_lock: maps keyed by monomials, three
  // derivations deep over all the generators, one thread for the whole side (measured SU(4) L10 on 64 threads: the
  // first 50 s of sector X:10 on one core, 34-42 threads on the space's lock and 21-32 on ops_lock).
  // MQM_CUBIC_ROWS=1: those rows as before.
  static const bool cubic_rows = std::getenv("MQM_CUBIC_ROWS") != nullptr;
  for (std::size_t o = 0; o < ops.size() && !cubic_rows; ++o) {
    if (!ops[o].cubic) continue;
    const std::size_t c = ops[o].factor;
    const FastOp* quad = nullptr;
    for (std::size_t o2 = 0; o2 < ops.size(); ++o2)
      if (ops[o2].quadratic() && ops[o2].factor == c && sd.fast[o2].ok) quad = &sd.fast[o2];
    if (!quad) continue;
    const SlotWeights::RootBasis& rb = sd.sw->root_basis(c);
    const std::size_t n = rb.M.size();
    const std::vector<std::uint64_t>& d = sd.ops->cubic_form(c);
    if (n == 0 || d.size() != n * n * n) continue;
    // d'^{abc} = sum Minv[a][A] Minv[b][B] Minv[c][C] d^{ABC}, an index at a time
    std::vector<std::uint64_t> t1(n * n * n, 0), t2(n * n * n, 0), t3(n * n * n, 0);
    for (std::size_t a = 0; a < n; ++a)
      for (std::size_t A = 0; A < n; ++A) {
        const std::uint64_t m = rb.Minv[a][A];
        if (!m) continue;
        for (std::size_t q = 0; q < n * n; ++q)
          if (d[A * n * n + q]) t1[a * n * n + q] = F.add(t1[a * n * n + q], F.mul(m, d[A * n * n + q]));
      }
    for (std::size_t a = 0; a < n; ++a)
      for (std::size_t b = 0; b < n; ++b)
        for (std::size_t B = 0; B < n; ++B) {
          const std::uint64_t m = rb.Minv[b][B];
          if (!m) continue;
          for (std::size_t C = 0; C < n; ++C)
            if (t1[(a * n + B) * n + C]) t2[(a * n + b) * n + C] = F.add(t2[(a * n + b) * n + C], F.mul(m, t1[(a * n + B) * n + C]));
        }
    for (std::size_t q = 0; q < n * n; ++q)
      for (std::size_t c2 = 0; c2 < n; ++c2)
        for (std::size_t C = 0; C < n; ++C) {
          const std::uint64_t m = rb.Minv[c2][C];
          if (m && t2[q * n + C]) t3[q * n + c2] = F.add(t3[q * n + c2], F.mul(m, t2[q * n + C]));
        }
    FastOp& fo = sd.fast[o];
    fo.X = quad->X;
    fo.d3.assign(n, std::vector<Sparse>(n));
    for (std::size_t a = 0; a < n; ++a)
      for (std::size_t b = 0; b < n; ++b)
        for (std::size_t c2 = 0; c2 < n; ++c2)
          if (t3[(a * n + b) * n + c2]) fo.d3[c2][b].emplace_back(static_cast<std::uint32_t>(a), t3[(a * n + b) * n + c2]);
    fo.cubic = true;
    fo.ok = true;
  }
  if (std::getenv("MQM_GRAM_FAST_STATS"))  // TEMP profiling
    for (std::size_t o = 0; o < ops.size(); ++o)
      std::fprintf(stderr, "side %d op %zu (census factor %zu%s): %s, root basis %zu\n", s, o, ops[o].factor, ops[o].pfaffian ? ", Pfaffian" : kNoText,
                   sd.fast[o].ok ? "fast" : "rows", sd.sw->root_basis(ops[o].factor).M.size());
  sd.fast_built.store(true, std::memory_order_release);
}

// D_X e_idx: per letter where X acts, each variable y (a boson's distinct ones, times their occurrences; a fermion's in
// place, with the sign of sorting the new component into place) replaced by each c with X[y][c] != 0
void OpenCoordinates::Impl::derive(const std::vector<std::vector<Sparse>>& X, std::uint32_t idx, std::uint64_t scale,
                                   const modp::Fp& F, DenseSum& out) const {
  std::uint32_t rest = idx;
  for (std::size_t l = 0; l < shape.size(); ++l) {
    const std::uint32_t st = static_cast<std::uint32_t>(stride[l]);
    const std::uint32_t id = rest / st;
    rest %= st;
    if (X[l].empty()) continue;
    const Shape& S = shape[l];
    const std::size_t d = static_cast<std::size_t>(S.d);
    const std::uint32_t base = idx - id * st;
    const std::uint32_t* sub = S.subst.data() + static_cast<std::size_t>(id) * d * d;
    for (const auto& [y, occ] : S.vars[id]) {
      const std::uint64_t so = occ == 1 ? scale : F.mul(scale, occ);
      const std::uint32_t* sy = sub + static_cast<std::size_t>(y) * d;
      for (const auto& [c, gv] : X[l][y]) {
        const std::uint32_t e = sy[c];
        if (e == kNoSubst) continue;
        const std::uint64_t w = F.mul(gv, so);
        out.add(F, base + (e & 0x7FFFFFFFu) * st, (e >> 31) ? F.neg(w) : w);
      }
    }
  }
}

// Kernels on one weight space of side s: per kept eigenvalue vector E, the left and right joint kernels of (Z_o - E_o),
// U's rows reduced, V normalized to U V = 1 (kernels of different E are orthogonal); the bra side's rows get coordinates
void OpenCoordinates::Impl::kernels(int s, Space& sp) {
  if (sp.state.load(std::memory_order_acquire)) return;
  const exact::HelpingLock hold(sp.lock);  // (waiting threads work through the holder's leaf loops)
  if (sp.state.load(std::memory_order_relaxed)) return;
  const auto t0 = std::chrono::steady_clock::now();
  static const bool debug_kernels = std::getenv("MQM_DEBUG_KERNELS") != nullptr;
  double t_ops = 0, t_span = 0, t_v = 0;
  Side& sd = side[s];
  const modp::Fp& F = *sd.f;
  const std::size_t n = sp.mono.size(), no = sd.used.size();  // the separating operators only
  // a monomial of this space: where_space at this space's id, its position where_pos
  const std::uint32_t self = n ? sd.where_space[sp.mono[0]] : 0;
  // Z[o][i]: the monomials whose coefficients give (Z_o v)(q_i). A Casimir in its root basis column by column (C e_j =
  // sum g'^{ab} D_{X_a} D_{X_b} e_j); the others by plan::OpenOperators' rows
  std::vector<std::vector<Sparse>> Z(no, std::vector<Sparse>(n));
  ensure_fast(s);
  {
    static thread_local DenseSum first, col, second;
    first.fit(sd.where_space.size()), col.fit(sd.where_space.size());
    for (std::size_t o = 0; o < no; ++o) {
      const FastOp& fo = sd.fast[sd.used[o]];
      if (!fo.ok) continue;
      if (fo.cubic) {
        // build n27: C3 e_j = sum_{a,b,c} d'^{abc} D_a D_b D_c e_j column by column (C3 keeps the weight space), then
        // the square's rows, (C3^2)_{ij} = sum_k (C3)_{ik} (C3)_{kj}
        second.fit(sd.where_space.size());
        std::vector<Sparse> c3(n);  // per column j: (position i, (C3)_{ij})
        Sparse one;
        for (std::size_t j = 0; j < n; ++j) {
          for (std::size_t c = 0; c < fo.d3.size(); ++c) {
            bool any = false;
            for (const Sparse& l : fo.d3[c]) any = any || !l.empty();
            if (!any) continue;
            derive(fo.X[c], sp.mono[j], 1, F, first);
            one.clear();
            first.read([&](std::uint32_t i1, std::uint64_t v1) { one.emplace_back(i1, v1); });
            if (one.empty()) continue;
            for (std::size_t b = 0; b < fo.d3[c].size(); ++b) {
              if (fo.d3[c][b].empty()) continue;
              for (const auto& [i1, v1] : one) derive(fo.X[b], i1, v1, F, second);
              second.read([&](std::uint32_t i2, std::uint64_t v2) {
                for (const auto& [a, dv] : fo.d3[c][b]) derive(fo.X[a], i2, F.mul(dv, v2), F, col);
              });
            }
          }
          bool left = false;
          col.read([&](std::uint32_t idx, std::uint64_t w) {
            if (sd.where_space[idx] != self) left = true;
            else c3[j].emplace_back(sd.where_pos[idx], w);
          });
          if (left) throw std::logic_error("OpenCoordinates: the cubic Casimir left its weight space");
        }
        std::vector<std::uint64_t> acc(n, 0);
        std::vector<std::uint32_t> hit;
        for (std::size_t j = 0; j < n; ++j) {
          hit.clear();
          for (const auto& [k, x] : c3[j])
            for (const auto& [i, y] : c3[k]) {
              if (!acc[i]) hit.push_back(i);
              acc[i] = F.add(acc[i], F.mul(x, y));
            }
          for (const std::uint32_t i : hit) {
            if (acc[i]) Z[o][i].emplace_back(static_cast<std::uint32_t>(j), acc[i]);
            acc[i] = 0;
          }
        }
        continue;
      }
      for (std::size_t j = 0; j < n; ++j) {
        for (std::size_t b = 0; b < fo.X.size(); ++b) {
          if (fo.gp[b].empty()) continue;
          derive(fo.X[b], sp.mono[j], 1, F, first);
          first.read([&](std::uint32_t i2, std::uint64_t v2) {
            for (const auto& [a, g] : fo.gp[b]) derive(fo.X[a], i2, F.mul(g, v2), F, col);
          });
        }
        bool left = false;
        col.read([&](std::uint32_t idx, std::uint64_t w) {
          if (sd.where_space[idx] != self) left = true;
          else Z[o][sd.where_pos[idx]].emplace_back(static_cast<std::uint32_t>(j), w);
        });
        if (left) throw std::logic_error("OpenCoordinates: a Casimir left its weight space");
      }
    }
  }
  bool any_rows = false;  // (build n27: ops_lock is one lock for the whole side, taken only when an operator needs its rows)
  for (std::size_t o = 0; o < no; ++o) any_rows = any_rows || !sd.fast[sd.used[o]].ok;
  if (any_rows) {
    const std::lock_guard<std::mutex> hold_ops(sd.ops_lock);
    Monomial q;
    for (std::size_t i = 0; i < n; ++i) {
      q.comps.assign(first_open, {});
      std::uint32_t rest = sp.mono[i];
      for (std::size_t l = 0; l < shape.size(); ++l) {
        q.comps.push_back(shape[l].mono[rest / stride[l]]);
        rest %= static_cast<std::uint32_t>(stride[l]);
      }
      for (std::size_t o = 0; o < no; ++o)
        if (!sd.fast[sd.used[o]].ok)
        for (const auto& [m, w] : sd.ops->neighbours(sd.used[o], q)) {
          std::uint32_t idx = 0;
          for (std::size_t l = 0; l < shape.size(); ++l)
            idx += shape[l].id.at(pack_slice(m.comps[first_open + l])) * static_cast<std::uint32_t>(stride[l]);
          if (sd.where_space[idx] != self) throw std::logic_error("OpenCoordinates: an operator left its weight space");
          Z[o][i].emplace_back(sd.where_pos[idx], w);
        }
    }
  }
  // Z's transposes, for the left kernels' products (P^T r), and the longest row of either: a wide prime's lazy sums hold
  // lazy_terms() products
  std::vector<std::vector<Sparse>> ZT(no, std::vector<Sparse>(n));
  std::size_t longest = 0;
  for (std::size_t o = 0; o < no; ++o) {
    for (std::size_t i = 0; i < n; ++i)
      for (const auto& [j, z] : Z[o][i]) ZT[o][j].emplace_back(static_cast<std::uint32_t>(i), z);
    for (std::size_t i = 0; i < n; ++i) longest = std::max({longest, Z[o][i].size(), ZT[o][i].size()});
  }
  if (F.wide() && longest + 1 >= F.lazy_terms()) throw std::logic_error("OpenCoordinates: a lazy sum longer than the wide prime allows");
  std::vector<double> nnz(no, 0);  // per operator: its entries (a product's cost)
  for (std::size_t o = 0; o < no; ++o)
    for (std::size_t i = 0; i < n; ++i) nnz[o] += static_cast<double>(Z[o][i].size());
  t_ops = since(t0);
  sp.k = 0;
  sp.ucol.assign(n, {});
  sp.V.assign(n, {});
  for (const auto& E : sd.eig) {
    Matrix left, right;
    if (no == 0 && &E != &sd.eig.front()) break;  // nothing acts: the whole space once (lambda-bar's values add nothing)
    if (no == 0) {  // nothing acts: every coordinate
      left.assign(n, std::vector<std::uint64_t>(n, 0)), right.assign(n, std::vector<std::uint64_t>(n, 0));
      for (std::size_t i = 0; i < n; ++i) left[i][i] = 1, right[i][i] = 1;
    } else {
      // The projector onto E's joint eigenspace: the product of (Z_o - e) / (E_o - e) over every other eigenvalue e of each
      // separating operator o (the open letters' other irreps, the other kept vector; an irrep no operator separates stays,
      // as in the kernels), applied to random vectors (the right kernel: P r; the left: P^T r) until two draws in a row add
      // no rank (a draw falls in an incomplete span with probability at most 1/p). Sparse products instead of the dense
      // nullspaces of (operators x n) x n matrices, O(n^3): measured 2026-10-07, 92.5 s for 544 weight spaces of
      // Sym^2 V x V x Lambda^3 S at SU(2) L13, nearly all in FLINT's LU. Only P's range is read, so the scalar
      // prod 1 / (E_o - e) is dropped; each factor (Z_o - e) v (P^T: through Z_o's transpose) is one lazy sum per entry,
      // reduced once (a product and two multiplications per term and entry before: 2.4 times a 31-bit prime's time at
      // a 56-bit one, SU(2) L12, 2026-10-08).
      std::vector<std::vector<std::uint64_t>> factors(no);  // per operator: -e for every other eigenvalue e
      for (std::size_t o = 0; o < no; ++o) {
        const std::size_t op = sd.used[o];
        std::set<std::uint64_t> vals;
        for (const auto& v : sd.killed) vals.insert(v[op]);
        for (const auto& v : sd.eig)
          if (&v != &E) vals.insert(v[op]);
        vals.erase(E[op]);
        for (const std::uint64_t e : vals) factors[o].push_back(F.neg(e));
      }
      std::vector<std::uint64_t> w(n);
      const auto apply = [&](std::vector<std::uint64_t>& v, bool transpose) {
        const std::vector<std::vector<Sparse>>& M = transpose ? ZT : Z;
        for (std::size_t o = 0; o < no; ++o)
          for (const std::uint64_t me : factors[o]) {
            leaf_ranges(n, nnz[o] + static_cast<double>(n), [&](std::size_t lo, std::size_t hi) {
              for (std::size_t i = lo; i < hi; ++i) {
                unsigned __int128 acc = static_cast<unsigned __int128>(me) * v[i];
                for (const auto& [j, z] : M[o][i]) acc += static_cast<unsigned __int128>(z) * v[j];
                w[i] = F.reduce128(acc);
              }
            });
            v.swap(w);
          }
      };
      // the span of P r (or P^T r), fully reduced: each vector 1 at its pivot, every other vector 0 there. A draw's
      // components on the basis are therefore its values at the pivots before any subtraction: one lazy sum per entry; the
      // basis' updates by a new vector multiply by fixed residues (Shoup: no division, no branch)
      std::vector<unsigned __int128> acc(n);
      std::vector<std::pair<std::size_t, std::uint64_t>> coef;
      std::vector<std::uint32_t> support;
      const std::size_t lazy = F.lazy_terms();
      const auto span = [&](bool transpose, std::uint64_t seed) {
        std::vector<std::vector<std::uint64_t>> basis;
        std::vector<std::size_t> piv;
        modp::Rng rng(seed);
        int misses = 0;
        while (misses < 2 && basis.size() < n) {
          std::vector<std::uint64_t> v(n);
          for (auto& x : v) x = rng.below(F.p);
          apply(v, transpose);
          if (!basis.empty()) {
            // the draw's components (basis vector, minus the value at its pivot), read before any entry of v changes;
            // then range by range of the entries
            coef.clear();
            for (std::size_t b = 0; b < basis.size(); ++b)
              if (const std::uint64_t c = v[piv[b]]) coef.emplace_back(b, F.p - c);
            leaf_ranges(n, static_cast<double>(coef.size()) * static_cast<double>(n), [&](std::size_t lo, std::size_t hi) {
              for (std::size_t i = lo; i < hi; ++i) acc[i] = v[i];
              std::size_t terms = 1;
              for (const auto& [b, mc] : coef) {
                if (terms == lazy) {
                  for (std::size_t i = lo; i < hi; ++i) acc[i] = F.reduce128(acc[i]);
                  terms = 1;
                }
                const std::uint64_t* row = basis[b].data();
                for (std::size_t i = lo; i < hi; ++i) acc[i] += static_cast<unsigned __int128>(mc) * row[i];
                ++terms;
              }
              for (std::size_t i = lo; i < hi; ++i) v[i] = F.reduce128(acc[i]);
            });
          }
          std::size_t p0 = n;
          for (std::size_t i = 0; i < n && p0 == n; ++i)
            if (v[i]) p0 = i;
          if (p0 == n) {
            ++misses;
            continue;
          }
          misses = 0;
          const std::uint64_t ip = F.inv(v[p0]), ips = n_mulmod_precomp_shoup(ip, F.p);
          support.clear();
          for (std::size_t i = p0; i < n; ++i)
            if (v[i]) v[i] = n_mulmod_shoup(ip, v[i], ips, F.p), support.push_back(static_cast<std::uint32_t>(i));
          leaf_ranges(basis.size(), static_cast<double>(basis.size()) * static_cast<double>(support.size()),
                      [&](std::size_t lo, std::size_t hi) {
                        for (std::size_t b = lo; b < hi; ++b) {
                          const std::uint64_t c = basis[b][p0];
                          if (!c) continue;
                          const std::uint64_t cs = n_mulmod_precomp_shoup(c, F.p);
                          std::uint64_t* row = basis[b].data();
                          for (const std::uint32_t i : support) row[i] = F.sub(row[i], n_mulmod_shoup(c, v[i], cs, F.p));
                        }
                      });
          basis.push_back(std::move(v)), piv.push_back(p0);
        }
        // rows ordered by pivot: the reduced row echelon form of the span
        std::vector<std::size_t> ord(basis.size());
        for (std::size_t b = 0; b < ord.size(); ++b) ord[b] = b;
        std::sort(ord.begin(), ord.end(), [&](std::size_t x, std::size_t y) { return piv[x] < piv[y]; });
        std::vector<std::vector<std::uint64_t>> out;
        for (std::size_t b : ord) out.push_back(std::move(basis[b]));
        return out;
      };
      const std::uint64_t seed = 0x6B65726E656C73ull ^ (static_cast<std::uint64_t>(s) << 56) ^
                                 (static_cast<std::uint64_t>(&E - sd.eig.data()) << 48) ^ (n ? sp.mono.front() : 0) * 0x9E3779B97F4A7C15ull;
      const auto ts0 = std::chrono::steady_clock::now();
      left = span(true, seed);
      const auto cols = span(false, seed ^ 0x5249474854ull);
      t_span += since(ts0);
      if (left.size() != cols.size()) throw std::logic_error("OpenCoordinates: left and right kernels of different rank");
      const std::size_t k = cols.size();
      if (k > 0) {
        right.assign(n, std::vector<std::uint64_t>(k, 0));
        for (std::size_t c = 0; c < k; ++c)
          for (std::size_t i = 0; i < n; ++i) right[i][c] = cols[c][i];
      }
    }
    const std::size_t k = left.size();
    if (k == 0) continue;
    // V = R (U R)^-1. U R row by row of U and V row by row of R (k lazy sums of at most n, then k, products each: the
    // same residues as one sum per entry, and as nmod_mat_mul, which ran on one thread on two more n x k copies)
    const auto tv0 = std::chrono::steady_clock::now();
    nmod_mat_t A;
    nmod_mat_init(A, static_cast<slong>(k), static_cast<slong>(k), F.p);
    // 2026-12-01: under a wide prime the lazy sums are folded every lazy_terms() - 1 products (n or k past
    // it threw before)
    const std::size_t fold = F.wide() ? std::max<std::size_t>(1, F.lazy_terms() - 1) : ~std::size_t{0};
    leaf_ranges(k, static_cast<double>(k) * static_cast<double>(k) * static_cast<double>(n), [&](std::size_t lo, std::size_t hi) {
      std::vector<unsigned __int128> row(k);
      for (std::size_t r = lo; r < hi; ++r) {
        std::fill(row.begin(), row.end(), 0);
        const std::uint64_t* lr = left[r].data();
        std::size_t cnt = 0;
        for (std::size_t j = 0; j < n; ++j) {
          const std::uint64_t x = lr[j];
          if (!x) continue;
          const std::uint64_t* rj = right[j].data();
          for (std::size_t c = 0; c < k; ++c) row[c] += static_cast<unsigned __int128>(x) * rj[c];
          if (++cnt == fold) {
            for (auto& v : row) v = F.reduce128(v);
            cnt = 0;
          }
        }
        for (std::size_t c = 0; c < k; ++c) nmod_mat_entry(A, static_cast<slong>(r), static_cast<slong>(c)) = F.reduce128(row[c]);
      }
    });
    if (!nmod_mat_inv(A, A)) throw std::logic_error("OpenCoordinates: U V is singular");
    std::vector<std::uint64_t> Ainv(k * k);
    for (std::size_t r = 0; r < k; ++r)
      for (std::size_t c = 0; c < k; ++c) Ainv[r * k + c] = nmod_mat_entry(A, static_cast<slong>(r), static_cast<slong>(c));
    nmod_mat_clear(A);
    leaf_ranges(n, static_cast<double>(k) * static_cast<double>(k) * static_cast<double>(n), [&](std::size_t lo, std::size_t hi) {
      std::vector<unsigned __int128> row(k);
      for (std::size_t j = lo; j < hi; ++j) {
        std::fill(row.begin(), row.end(), 0);
        const std::uint64_t* rj = right[j].data();
        std::size_t cnt = 0;
        for (std::size_t c2 = 0; c2 < k; ++c2) {
          const std::uint64_t x = rj[c2];
          if (!x) continue;
          const std::uint64_t* ar = Ainv.data() + c2 * k;
          for (std::size_t c = 0; c < k; ++c) row[c] += static_cast<unsigned __int128>(x) * ar[c];
          if (++cnt == fold) {
            for (auto& v : row) v = F.reduce128(v);
            cnt = 0;
          }
        }
        std::vector<std::uint64_t>& vj = sp.V[j];  // (each range its own monomials' rows)
        vj.reserve(vj.size() + k);
        for (std::size_t c = 0; c < k; ++c) vj.push_back(F.reduce128(row[c]));
      }
    });
    for (std::size_t j = 0; j < n; ++j)
      for (std::size_t r = 0; r < k; ++r)
        if (left[r][j]) sp.ucol[j].emplace_back(sp.k + static_cast<std::uint32_t>(r), left[r][j]);
    t_v += since(tv0);
    sp.k += static_cast<std::uint32_t>(k);
  }
  sp.base = (s == 1 ? next_id : next_ket).fetch_add(sp.k);
  space_ns += static_cast<std::int64_t>(1e9 * since(t0));
  ++spaces_built;
  bytes_u += sparse_bytes(sp.ucol), bytes_v += matrix_bytes(sp.V);
  if (debug_kernels && since(t0) > 2.0)
    std::fprintf(stderr, "open coordinates: side %d weight space of %zu monomials, k %u, %zu operators: %.1f s (operators %.1f, spans %.1f, V %.1f)\n",
                 s, n, sp.k, no, since(t0), t_ops, t_span, t_v);
  sp.state.store(1, std::memory_order_release);
}

// H's block from ket space si's U coordinates to the bra coordinates: H = V'^T D_m V, D_m the form between the sides'
// weight variables; every partner of the space lies in one bra space (D_m is invariant)
void OpenCoordinates::Impl::build_h(std::size_t si) {
  Space& sp = *side[0].spaces[si];
  if (sp.hstate.load(std::memory_order_acquire)) return;
  kernels(0, sp);
  const exact::HelpingLock hold(sp.lock);  // (waiting threads work through the holder's leaf loops)
  if (sp.hstate.load(std::memory_order_relaxed)) return;
  const auto t0 = std::chrono::steady_clock::now();
  const modp::Fp& F = *side[0].f;
  sp.hcol.assign(sp.k, {});
  if (sp.k > 0) {
    // each monomial's bra partners (dense index, value) first: they name the bra space; then H = V_bra^T D V row by row
    // of the bra's coordinates (ranges of rows on a leaf loop: every entry the same sum in the same order as before)
    int bra = -1;
    std::vector<std::vector<std::pair<std::uint32_t, std::uint64_t>>> parts(sp.mono.size());
    double terms = 0;
    for (std::size_t g = 0; g < sp.mono.size(); ++g) {
      std::vector<std::pair<std::uint32_t, std::uint64_t>> part{{0, 1}};  // the bra partners (dense index, value)
      std::uint32_t rest = sp.mono[g];
      for (std::size_t l = 0; l < shape.size(); ++l) {
        const std::uint32_t id = static_cast<std::uint32_t>(rest / stride[l]);
        rest %= static_cast<std::uint32_t>(stride[l]);
        std::vector<std::pair<std::uint32_t, std::uint64_t>> next;
        for (const auto& [b, v] : part)
          for (const auto& [pid, pv] : shape[l].partners[id]) next.emplace_back(b + pid * static_cast<std::uint32_t>(stride[l]), F.mul(v, pv));
        part = std::move(next);
      }
      for (const auto& [gb, dv] : part) {
        const int bs = static_cast<int>(side[1].where_space[gb]);
        if (bra < 0) {
          bra = bs;
          kernels(1, *side[1].spaces[static_cast<std::size_t>(bra)]);
        } else if (bs != bra) {
          throw std::logic_error("OpenCoordinates: a ket weight space pairs with two bra weight spaces");
        }
      }
      terms += static_cast<double>(part.size());
      parts[g] = std::move(part);
    }
    if (bra >= 0) {
      const Space& bp = *side[1].spaces[static_cast<std::size_t>(bra)];
      std::vector<std::vector<std::uint64_t>> H(bp.k, std::vector<std::uint64_t>(sp.k, 0));
      leaf_ranges(bp.k, terms * static_cast<double>(bp.k) * static_cast<double>(sp.k), [&](std::size_t lo, std::size_t hi) {
        for (std::size_t g = 0; g < sp.mono.size(); ++g) {
          const std::vector<std::uint64_t>& v = sp.V[g];
          for (const auto& [gb, dv] : parts[g]) {
            const std::vector<std::uint64_t>& vb = bp.V[side[1].where_pos[gb]];
            for (std::size_t i = lo; i < hi; ++i) {
              if (!vb[i]) continue;
              const std::uint64_t a = F.mul(vb[i], dv);
              std::uint64_t* h = H[i].data();
              for (std::size_t j = 0; j < sp.k; ++j)
                if (v[j]) h[j] = F.add(h[j], F.mul(a, v[j]));
            }
          }
        }
      });
      for (std::size_t j = 0; j < sp.k; ++j)
        for (std::size_t i = 0; i < bp.k; ++i)
          if (H[i][j]) sp.hcol[j].emplace_back(bp.base + static_cast<std::uint32_t>(i), H[i][j]);
    }
  }
  static const bool debug_kernels = std::getenv("MQM_DEBUG_KERNELS") != nullptr;
  if (debug_kernels && since(t0) > 2.0)
    std::fprintf(stderr, "open coordinates: H of a ket weight space of %zu monomials, k %u: %.1f s\n", sp.mono.size(), sp.k, since(t0));
  for (std::size_t j = 0; j < sp.k; ++j) ket_h[sp.base + j] = &sp.hcol[j];
  space_ns += static_cast<std::int64_t>(1e9 * since(t0));
  // V's only reader is this H (a ket space's V; a bra space's V serves every ket space pairing into it, so it stays): its
  // n_w x k dense values go (2026-10-09: SU(2) L14's footprint grew ~10 GB in sector X^8 psi^4 and over the
  // second prime's sectors, the spaces never freed)
  bytes_h += sparse_bytes(sp.hcol);
  bytes_v -= matrix_bytes(sp.V);
  Matrix().swap(sp.V);
  sp.hstate.store(1, std::memory_order_release);
}

std::shared_ptr<const OpenCoordinates::Column> OpenCoordinates::Impl::compute(int s, Key a) {
  Side& sd = side[s];
  const modp::Fp& F = *sd.f;
  std::vector<std::shared_ptr<const Sparse>> per(shape.size());
  bool done = shape.empty();
  for (std::size_t l = 0; l < shape.size(); ++l) {
    std::uint64_t slice = 0;
    for (int i = 0; i < shape[l].k; ++i)
      slice |= static_cast<std::uint64_t>(slot_get(a, static_cast<std::size_t>(shape[l].offset + i))) << (5 * i);
    per[l] = expansion(s, l, slice);
    done = done || per[l]->empty();
  }
  // dense scratch per thread: the ket's U coordinates (row ids), then the side's output coordinates; 128-bit lazy sums
  struct Scratch {
    std::vector<unsigned __int128> sum;
    std::vector<std::uint32_t> touched;
    std::vector<char> mark;
    const modp::Fp* f = nullptr;
    std::size_t adds = 0, limit = ~std::size_t{0};  // a wide prime: the sums reduced every lazy_terms() - 1 additions
    void fit(std::size_t n, const modp::Fp& field) {
      if (sum.size() < n) sum.resize(n, 0), mark.resize(n, 0);
      f = &field, limit = field.wide() ? field.lazy_terms() - 1 : ~std::size_t{0};
    }
    void add(std::uint32_t id, std::uint64_t x, std::uint64_t y) {
      if (!mark[id]) mark[id] = 1, touched.push_back(id);
      sum[id] += static_cast<unsigned __int128>(x) * y;
      if (++adds >= limit) {
        for (const std::uint32_t t : touched) sum[t] = f->reduce128(sum[t]);
        adds = 0;
      }
    }
  };
  thread_local Scratch rows, outs;
  std::vector<std::size_t> sel(shape.size(), 0);
  while (!done) {
    std::uint32_t idx = 0;
    std::uint64_t c = 1;
    for (std::size_t l = 0; l < shape.size(); ++l) {
      const auto& [id, v] = (*per[l])[sel[l]];
      idx += id * static_cast<std::uint32_t>(stride[l]);
      c = F.mul(c, v);
    }
    const std::uint32_t si = sd.where_space[idx], pos = sd.where_pos[idx];
    Space& sp = *sd.spaces[si];
    Scratch& acc = s == 0 ? rows : outs;
    if (s == 0) build_h(si);
    else kernels(1, sp);
    acc.fit(static_cast<std::size_t>(sp.base) + sp.k, F);
    for (const auto& [j, u] : sp.ucol[pos]) acc.add(sp.base + j, c, u);
    std::size_t l = 0;
    while (l < shape.size() && ++sel[l] == per[l]->size()) sel[l++] = 0;
    done = l == shape.size();
  }
  if (s == 0) {  // H: the ket's U coordinates into the bra's
    for (std::uint32_t r : rows.touched) {
      const std::uint64_t v = F.reduce128(rows.sum[r]);
      rows.sum[r] = 0, rows.mark[r] = 0;
      if (!v) continue;
      for (const auto& [id, h] : *ket_h[r]) {
        outs.fit(static_cast<std::size_t>(id) + 1, F);
        outs.add(id, v, h);
      }
    }
    rows.touched.clear(), rows.adds = 0;
  }
  auto col = std::make_shared<Column>();
  std::sort(outs.touched.begin(), outs.touched.end());
  col->reserve(outs.touched.size());
  for (std::uint32_t id : outs.touched) {
    const std::uint64_t v = F.reduce128(outs.sum[id]);
    outs.sum[id] = 0, outs.mark[id] = 0;
    if (v) col->emplace_back(id, v);
  }
  outs.touched.clear(), outs.adds = 0;
  return col;
}

OpenCoordinates::OpenCoordinates(const modp::Fp& f, const modp::Fp& fc, const Plan& plan, const Casimirs& cas,
                                 const SlotWeights& sw, const SlotWeights& swc, int factor,
                                 const std::vector<OpenLetter>& letters, const group::Irrep& lambda, bool real_form)
    : impl_(std::make_unique<Impl>()) {
  Impl& I = *impl_;
  OpenContent R;
  R.letters = letters;
  I.aug = augmented_plan(plan, R);
  I.first_open = plan.letters.size();
  std::vector<int> counts;
  for (const OpenLetter& l : letters) {
    if (l.part.factor != factor) throw std::invalid_argument("OpenCoordinates: an open letter of another factor");
    counts.push_back(l.count);
  }
  const modp::Fp* fields[2] = {&f, &fc};
  const SlotWeights* weights[2] = {&sw, &swc};
  for (int s = 0; s < 2; ++s) I.side[s].f = fields[s], I.side[s].sw = weights[s];
  // side 0's operators decide which separate lambda; side 1's are built only when the coordinates are kept (below)
  I.side[0].ops = std::make_unique<OpenOperators>(*fields[0], I.aug, I.first_open, counts, cas, weights[0]);
  const auto& ops = I.side[0].ops->ops();
  const auto value = [&](const modp::Fp& F, std::size_t op, const group::Irrep& x) {
    const auto& o = ops[op];
    if (o.cubic) return F.from_qi(exact::QI(cas.cubic_square_eigenvalue(o.factor, x)));  // SU(4) runs, build n24
    return o.pfaffian ? cas.pfaffian_eigenvalue(F, o.factor, x) : F.from_qi(exact::QI(cas.eigenvalue(o.factor, x)));
  };
  const group::Irrep bar = conjugate(cas.census(), lambda);
  // identity: no irrep of the open letters other than lambda (lambda-bar in a real form) that some operator separates
  {
    std::vector<group::LetterRep> reps;
    for (const auto& l : I.aug.letters) reps.push_back(l.rep);
    group::SectorSpaces spaces(I.aug.factors, reps, I.aug.restrictions);
    std::vector<int> all(I.aug.letters.size(), 0);
    for (std::size_t l = 0; l < letters.size(); ++l) all[I.first_open + l] = letters[l].count;
    std::vector<std::size_t> cs;
    for (std::size_t c = 0; c < cas.census().size(); ++c)
      if (cas.parent(c) == factor) cs.push_back(c);
    const auto same = [&](const group::Irrep& a, const group::Irrep& b) {
      for (std::size_t c : cs)
        if (a.dynkin[c] != b.dynkin[c] || (c < a.charge.size() && c < b.charge.size() && a.charge[c] != b.charge[c])) return false;
      return true;
    };
    bool found = false;
    std::vector<group::Irrep> kill;
    for (const auto& [sigma, mult] : spaces.decompose(all)) {
      if (same(sigma, lambda)) {
        found = true;
        continue;
      }
      if (real_form && same(sigma, bar)) continue;
      kill.push_back(sigma);
    }
    if (!found) throw std::invalid_argument("OpenCoordinates: lambda does not occur in the open letters");
    // as plan::OpenProjector: Casimirs first, then Pfaffians, an operator taken when it separates an irrep still left
    std::vector<char> left(kill.size(), 1);
    std::vector<char> take(ops.size(), 0);
    for (int pf = 0; pf < 2; ++pf)
      for (std::size_t op = 0; op < ops.size(); ++op) {
        if (!ops[op].quadratic() != (pf == 1)) continue;  // (second round: Pfaffians and, build n24, cubic squares)
        for (std::size_t q = 0; q < kill.size(); ++q)
          if (left[q] && value(f, op, kill[q]) != value(f, op, lambda)) left[q] = 0, take[op] = 1;
      }
    // Schur on one extremal weight space is exact unless lambda-bar (!= lambda) shares the coordinates: every other irrep
    // no operator separates is absent from the units' contents (their check), so it pairs to zero
    // 2026-12-02, build n23: that check no longer holds at SU(4). Since 2026-11-30 (units.cpp,
    // BlockUnits::select, the extremal-weight rule) a sigma with lambda's quadratic Casimir values may occur in the
    // contents ([1,2,1] with [4,0,0] and [0,0,4]); the coordinates then span lambda AND sigma, an invariant pairing on
    // them is not one scalar, and the closed / landed-pair shortcuts (one extremal weight space times dim lambda: lambda's
    // part alone) disagreed with the general pairing through the coordinates (lambda's and sigma's parts): one block
    // mixed the two prescriptions (SU(4) L11 block (0 1 0 1)(1 2 1) fermion parity -1: checksum 4237ec2a45ea0a09 with
    // the shortcuts, d4418bf9a9c8f84c without; its SDP infeasible). Now ANY irrep left unseparated makes the coordinates
    // not pure, so every entry of such a block takes the general pairing: the block is the Gram matrix summed over
    // lambda's and sigma's components (a sum of two Gram matrices: a valid, weaker positivity row).
    // MQM_OPEN_PURE_OLD=1: the rule before (for comparisons).
    static const bool pure_old = std::getenv("MQM_OPEN_PURE_OLD") != nullptr;
    I.pure = !real_form;
    for (std::size_t q = 0; q < kill.size(); ++q)
      if (left[q] && (!pure_old || (same(kill[q], bar) && !same(bar, lambda)))) I.pure = false;
    for (std::size_t op = 0; op < ops.size(); ++op)
      if (take[op]) I.side[0].used.push_back(op);
    I.side[1].used = I.side[0].used;
    I.identity = I.side[0].used.empty();
    // a Pfaffian separates lambda: its caller pairs these letters through plan::OpenProjector instead and keeps nothing
    // else of this object (gram.cpp reads only pfaffian() then), so nothing more is built (measured 2026-10-07 deformed
    // L4: two Spin(8) libraries' discarded coordinates were 0.016 of the Gram's 0.045 s)
    if (pfaffian()) return;
    I.side[1].ops = std::make_unique<OpenOperators>(*fields[1], I.aug, I.first_open, counts, cas, weights[1]);
    for (int s = 0; s < 2; ++s)
      for (const auto& sigma : kill) {
        std::vector<std::uint64_t> v;
        for (std::size_t op = 0; op < ops.size(); ++op) v.push_back(value(*fields[s], op, sigma));
        I.side[s].killed.push_back(std::move(v));
      }
  }
  // each side keeps lambda's eigenvalues over its field (and lambda-bar's in a real form, when they differ)
  for (int s = 0; s < 2; ++s) {
    std::vector<std::uint64_t> el, eb;
    for (std::size_t op = 0; op < ops.size(); ++op) el.push_back(value(*fields[s], op, lambda)), eb.push_back(value(*fields[s], op, bar));
    I.side[s].eig.push_back(el);
    if (real_form && eb != el) I.side[s].eig.push_back(eb);
  }
  // shapes, both sides' weight bases and weight classes, the form between the sides
  I.shape = std::vector<Impl::Shape>(letters.size());
  std::map<std::vector<std::uint64_t>, std::uint32_t> classes[2];
  std::vector<std::vector<std::uint64_t>> class_weight[2];
  for (int s = 0; s < 2; ++s) I.side[s].letters = std::vector<Letter>(letters.size());
  for (std::size_t l = 0; l < letters.size(); ++l) {
    Impl::Shape& S = I.shape[l];
    int d = 1;
    for (int x : letter_dims(I.aug, static_cast<int>(I.first_open + l))) d *= x;
    if (d > 32) throw std::invalid_argument("OpenCoordinates: an open letter of more than 32 components (packed keys)");
    S.d = d, S.k = letters[l].count, S.fermion = letters[l].fermion, S.offset = static_cast<int>(I.slots);
    I.slots += static_cast<std::size_t>(S.k);
    const tensor::RepBasis& rb = tensor::rep_basis(plan.factors[static_cast<std::size_t>(factor)], letters[l].part.kind, letters[l].part.charge);
    S.metric.assign(static_cast<std::size_t>(d), 0);
    for (int i = 0; i < d; ++i)
      for (int j = 0; j < d; ++j) {
        if (i != j && !rb.inverse_metric.at(i, j).is_zero())
          throw std::invalid_argument("OpenCoordinates: an open letter with a non-diagonal invariant form");
        if (i == j) S.metric[static_cast<std::size_t>(i)] = f.from_qi(exact::QI(rb.inverse_metric.at(i, i)));
      }
    std::vector<int> cur;
    std::function<void(int)> rec = [&](int from) {
      if (static_cast<int>(cur.size()) == S.k) {
        S.id.emplace(pack_slice(cur), static_cast<std::uint32_t>(S.mono.size()));
        S.mono.push_back(cur);
        return;
      }
      for (int c = from; c < d; ++c) {
        cur.push_back(c);
        rec(S.fermion ? c + 1 : c);
        cur.pop_back();
      }
    };
    rec(0);
    S.vars.assign(S.mono.size(), {});
    S.subst.assign(S.mono.size() * static_cast<std::size_t>(d) * static_cast<std::size_t>(d), Impl::kNoSubst);
    for (std::size_t id = 0; id < S.mono.size(); ++id) {
      const std::vector<int>& m = S.mono[id];
      for (std::size_t i = 0; i < m.size(); ++i) {
        const int y = m[i];
        if (!S.fermion && i > 0 && m[i - 1] == y) continue;  // a boson's variable once, with its occurrences
        const auto occ = S.fermion ? 1u : static_cast<std::uint32_t>(std::count(m.begin(), m.end(), y));
        S.vars[id].emplace_back(static_cast<std::uint32_t>(y), occ);
        for (int c = 0; c < d; ++c) {
          bool neg = false;
          if (S.fermion) {
            if (c != y && std::find(m.begin(), m.end(), c) != m.end()) continue;
            std::size_t between = 0;
            for (std::size_t j = 0; j < m.size(); ++j)
              if (j != i && m[j] > std::min(c, y) && m[j] < std::max(c, y)) ++between;
            neg = between % 2;
          }
          std::vector<int> t = m;
          t[i] = c;
          std::sort(t.begin(), t.end());
          S.subst[(id * static_cast<std::size_t>(d) + static_cast<std::size_t>(y)) * static_cast<std::size_t>(d) + static_cast<std::size_t>(c)] =
              S.id.at(pack_slice(t)) | (neg ? 0x80000000u : 0u);
        }
      }
    }
    for (int s = 0; s < 2; ++s) {
      const SlotWeights::Kind& K = weights[s]->kind(weights[s]->index(factor, letters[l].part.kind));
      if (static_cast<int>(K.Winv.size()) != d) throw std::logic_error("OpenCoordinates: a weight basis of another dimension");
      Letter& L = I.side[s].letters[l];
      L.W = K.W, L.Winv = K.Winv;
      for (const auto& m : S.mono) {
        std::vector<std::uint64_t> w(weights[s]->cartan(), 0);
        for (int c : m)
          for (std::size_t q = 0; q < w.size(); ++q) w[q] = fields[s]->add(w[q], K.weight[static_cast<std::size_t>(c)][q]);
        const auto [it, added] = classes[s].emplace(w, static_cast<std::uint32_t>(class_weight[s].size()));
        if (added) class_weight[s].push_back(w);
        L.wclass.push_back(it->second);
      }
    }
    // D between the sides' weight variables: G[w'][w] = sum_c W'[c][w'] m_c W[c][w]; per ket weight monomial gamma, its
    // bra partners gamma' (built from the components' partners) valued by the permanent (determinant) of G
    const Matrix& Wk = I.side[0].letters[l].W;
    const Matrix& Wb = I.side[1].letters[l].W;
    Matrix G(static_cast<std::size_t>(d), std::vector<std::uint64_t>(static_cast<std::size_t>(d), 0));
    for (int wb = 0; wb < d; ++wb)
      for (int wk = 0; wk < d; ++wk) {
        std::uint64_t v = 0;
        for (int c = 0; c < d; ++c)
          v = f.add(v, f.mul(f.mul(Wb[static_cast<std::size_t>(c)][static_cast<std::size_t>(wb)], S.metric[static_cast<std::size_t>(c)]),
                             Wk[static_cast<std::size_t>(c)][static_cast<std::size_t>(wk)]));
        G[static_cast<std::size_t>(wb)][static_cast<std::size_t>(wk)] = v;
      }
    S.partners.assign(S.mono.size(), {});
    for (std::size_t g = 0; g < S.mono.size(); ++g) {
      const std::vector<int>& m = S.mono[g];
      std::vector<std::vector<int>> cand{{}};
      for (int c : m) {
        std::vector<std::vector<int>> next;
        for (const auto& pre : cand)
          for (int wb = 0; wb < d; ++wb)
            if (G[static_cast<std::size_t>(wb)][static_cast<std::size_t>(c)]) {
              std::vector<int> o = pre;
              o.push_back(wb);
              next.push_back(std::move(o));
            }
        cand = std::move(next);
      }
      std::map<std::vector<int>, char> seen;
      for (auto& o : cand) {
        std::sort(o.begin(), o.end());
        if (S.fermion && std::adjacent_find(o.begin(), o.end()) != o.end()) continue;
        if (!seen.emplace(o, 1).second) continue;
        Matrix M(static_cast<std::size_t>(S.k), std::vector<std::uint64_t>(static_cast<std::size_t>(S.k), 0));
        for (int i = 0; i < S.k; ++i)
          for (int j = 0; j < S.k; ++j) M[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] = G[static_cast<std::size_t>(o[static_cast<std::size_t>(i)])][static_cast<std::size_t>(m[static_cast<std::size_t>(j)])];
        const std::uint64_t v = perm_or_det(f, M, S.fermion);
        if (v) S.partners[g].emplace_back(S.id.at(pack_slice(o)), v);
      }
    }
  }
  if (I.slots > 25) throw std::invalid_argument("OpenCoordinates: more than 25 open components (packed keys)");
  // the dense index of the open letters' weight monomials and, per side, their weight spaces
  std::size_t n = 1;
  I.stride.assign(letters.size(), 1);
  for (std::size_t l = letters.size(); l-- > 0;) I.stride[l] = n, n *= I.shape[l].mono.size();
  if (n > (std::size_t{1} << 24)) throw std::invalid_argument("OpenCoordinates: more than 2^24 open monomials");
  I.ket_h.assign(n, nullptr);
  for (int s = 0; s < 2; ++s) {
    Side& sd = I.side[s];
    sd.where_space.assign(n, 0), sd.where_pos.assign(n, 0);
    std::map<std::vector<std::uint64_t>, std::uint32_t> space_of;
    // the class tuple's mixed-radix code indexes a dense table of space ids (a map keyed by the tuple per monomial was
    // most of a small cell's coordinates: measured 2026-10-07 deformed L4); ids in first-appearance order as before
    std::vector<std::size_t> cstride(letters.size(), 1);
    std::size_t ncode = 1;
    for (std::size_t l = letters.size(); l-- > 0;) {
      std::uint32_t nc = 0;
      for (const std::uint32_t c : sd.letters[l].wclass) nc = std::max(nc, c + 1);
      cstride[l] = ncode, ncode *= std::max<std::uint32_t>(nc, 1);
    }
    const bool dense = ncode <= (std::size_t{1} << 22);  // else a hash map of the codes met
    std::vector<std::uint32_t> by_code(dense ? ncode : 0, ~std::uint32_t{0});
    std::unordered_map<std::size_t, std::uint32_t> by_code_sparse;
    std::vector<std::uint32_t> cls(letters.size());
    for (std::size_t idx = 0; idx < n; ++idx) {
      std::size_t rest = idx, code = 0;
      for (std::size_t l = 0; l < letters.size(); ++l) {
        cls[l] = sd.letters[l].wclass[rest / I.stride[l]];
        code += cls[l] * cstride[l];
        rest %= I.stride[l];
      }
      std::uint32_t& id = dense ? by_code[code] : by_code_sparse.try_emplace(code, ~std::uint32_t{0}).first->second;
      if (id == ~std::uint32_t{0}) {
        std::vector<std::uint64_t> w(weights[s]->cartan(), 0);
        for (std::uint32_t c : cls)
          for (std::size_t q = 0; q < w.size(); ++q) w[q] = fields[s]->add(w[q], class_weight[s][c][q]);
        const auto [sit, added] = space_of.emplace(w, static_cast<std::uint32_t>(sd.spaces.size()));
        if (added) sd.spaces.push_back(std::make_unique<Space>());
        id = sit->second;
      }
      Space& sp = *sd.spaces[id];
      sd.where_space[idx] = id;
      sd.where_pos[idx] = static_cast<std::uint32_t>(sp.mono.size());
      sp.mono.push_back(static_cast<std::uint32_t>(idx));
    }
  }
}

OpenCoordinates::~OpenCoordinates() = default;

std::size_t OpenCoordinates::slots() const { return impl_->slots; }
bool OpenCoordinates::identity() const { return impl_->identity; }
bool OpenCoordinates::pfaffian() const {
  // 2026-12-02: build n24 sent a block separated by the square of a cubic Casimir to plan::OpenProjector
  // too (as a Pfaffian block). That is a matter of cost only (gram.cpp: a Pfaffian's rows per weight space against P's
  // real columns, measured on Spin(8) at deformed L6), and at SU(4) L11 the real columns were far slower: sector X:8
  // did not finish one probe in 44 min on 64 cores (n22: minutes). Build n25: the cubic square stays in the weight
  // coordinates, its rows from plan::OpenOperators (ensure_fast keeps them for any operator without a root-basis form).
  // Build n54: the switch back to n24's route (MQM_CUBIC_PROJECTOR) is gone. Its real columns gave wrong entries for a
  // cubic-separated factor (SU(4) L10: values at different primes that are residues of no rational; L11 block
  // (0 1 0 1)(1 2 1) fermion parity -1: another checksum than the coordinates, whose exact driver passes at a fresh prime).
  const auto& ops = impl_->side[0].ops->ops();
  for (const std::size_t op : impl_->side[0].used)
    if (ops[op].pfaffian) return true;
  return false;
}
bool OpenCoordinates::pure() const { return impl_->pure; }

std::uint64_t OpenCoordinates::weight(Key a) const {
  const Impl& I = *impl_;
  const modp::Fp& f = *I.side[0].f;
  std::uint64_t w = 1;
  for (const Impl::Shape& S : I.shape)
    for (int i = 0, run = 0; i < S.k; ++i) {
      const int c = slot_get(a, static_cast<std::size_t>(S.offset + i));
      w = f.mul(w, S.metric[static_cast<std::size_t>(c)]);
      if (S.fermion) continue;
      run = i > 0 && c == slot_get(a, static_cast<std::size_t>(S.offset + i - 1)) ? run + 1 : 1;
      w = f.mul(w, static_cast<std::uint64_t>(run));
    }
  return w;
}

std::shared_ptr<const OpenCoordinates::Column> OpenCoordinates::column(int side, Key a) {
  Impl& I = *impl_;
  const int s = side ? 1 : 0;
  auto& C = I.cache[s];
  const std::size_t shard = Impl::KeyHash{}(a) % Impl::kShards;
  {
    const std::lock_guard<std::mutex> hold(C.lock[shard]);
    const auto it = C.map[shard].find(a);
    if (it != C.map[shard].end()) return it->second;
  }
  auto col = I.compute(s, a);
  ++I.built;
  I.entries += col->size();
  if (!I.keep(col->size())) return col;
  const std::lock_guard<std::mutex> hold(C.lock[shard]);
  return C.map[shard].emplace(a, std::move(col)).first->second;
}

std::shared_ptr<const OpenCoordinates::Column> OpenCoordinates::wcolumn(int side, Key m) {
  Impl& I = *impl_;
  const int s = side ? 1 : 0;
  auto& C = I.wcache[s];
  const std::size_t shard = Impl::KeyHash{}(m) % Impl::kShards;
  {
    const std::lock_guard<std::mutex> hold(C.lock[shard]);
    const auto it = C.map[shard].find(m);
    if (it != C.map[shard].end()) return it->second;
  }
  Side& sd = I.side[s];
  const modp::Fp& F = *sd.f;
  auto col = std::make_shared<Column>();
  std::uint32_t idx = 0;
  for (std::size_t l = 0; l < I.shape.size(); ++l) {
    std::uint64_t slice = 0;
    for (int i = 0; i < I.shape[l].k; ++i)
      slice |= static_cast<std::uint64_t>(slot_get(m, static_cast<std::size_t>(I.shape[l].offset + i))) << (5 * i);
    const auto it = I.shape[l].id.find(slice);
    if (it == I.shape[l].id.end()) return col;
    idx += it->second * static_cast<std::uint32_t>(I.stride[l]);
  }
  const std::uint32_t si = sd.where_space[idx], pos = sd.where_pos[idx];
  Space& sp = *sd.spaces[si];
  ++I.built;
  if (s == 1) {
    I.kernels(1, sp);
    for (const auto& [j, u] : sp.ucol[pos]) col->emplace_back(sp.base + j, u);
    std::sort(col->begin(), col->end());
  } else {
    I.build_h(si);
    // the column's entries summed by id (one modular product per term), emitted in increasing id: the same residues as
    // summing every product and reducing once. Over the column's own id range when it is narrow (a buffer of that range,
    // reused per thread: cache-local), else by sorting (id, residue) pairs. History (2026-10-09, SU(2) L14): a sort of
    // every (id, 128-bit product) pair took ~90% of sector X^8; then a dense array over ALL ids per thread (millions of
    // slots) took ~all of sector X^5 psi^6 with the process mostly compressed (scattered writes, each a decompression)
    std::uint32_t lo = ~std::uint32_t{0}, hi = 0;
    std::size_t terms = 0;
    for (const auto& [j, u] : sp.ucol[pos]) {
      const Sparse& hv = *I.ket_h[sp.base + j];
      terms += hv.size();
      for (const auto& [id, h] : hv) lo = std::min(lo, id), hi = std::max(hi, id);
    }
    if (terms) {
      const std::size_t range = static_cast<std::size_t>(hi - lo) + 1;
      if (range <= std::max<std::size_t>(4 * terms, std::size_t{1} << 16)) {
        static thread_local std::vector<std::uint64_t> buf;  // zero outside a call
        if (buf.size() < range) buf.assign(range, 0);
        for (const auto& [j, u] : sp.ucol[pos])
          for (const auto& [id, h] : *I.ket_h[sp.base + j]) {
            std::uint64_t& s = buf[id - lo];
            s = F.add(s, F.mul(u, h));
          }
        for (std::size_t k = 0; k < range; ++k)
          if (buf[k]) col->emplace_back(static_cast<std::uint32_t>(lo + k), buf[k]), buf[k] = 0;
      } else {
        static thread_local std::vector<std::pair<std::uint32_t, std::uint64_t>> acc;
        acc.clear();
        for (const auto& [j, u] : sp.ucol[pos])
          for (const auto& [id, h] : *I.ket_h[sp.base + j]) acc.emplace_back(id, F.mul(u, h));
        std::sort(acc.begin(), acc.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        for (std::size_t i = 0; i < acc.size();) {
          const std::uint32_t id = acc[i].first;
          std::uint64_t sum = 0;
          for (; i < acc.size() && acc[i].first == id; ++i) sum = F.add(sum, acc[i].second);
          if (sum) col->emplace_back(id, sum);
        }
        if (acc.capacity() > (std::size_t{1} << 24)) acc = {};  // a rare huge column's buffer is not kept
      }
    }
  }
  I.entries += col->size();
  if (!I.keep(col->size())) return col;
  const std::lock_guard<std::mutex> hold(C.lock[shard]);
  return C.map[shard].emplace(m, std::move(col)).first->second;
}

namespace {
// a dense monomial index of the open letters as a packed key (per letter its ascending components, R's slot order)
OpenCoordinates::Key pack_dense(const std::vector<std::vector<std::vector<int>>>& mono, const std::vector<int>& offset,
                                const std::vector<std::size_t>& stride, std::uint32_t idx) {
  OpenCoordinates::Key k = 0;
  std::uint32_t rest = idx;
  for (std::size_t l = 0; l < mono.size(); ++l) {
    const std::vector<int>& comps = mono[l][rest / stride[l]];
    rest %= static_cast<std::uint32_t>(stride[l]);
    for (std::size_t i = 0; i < comps.size(); ++i)
      k |= OpenCoordinates::Key(static_cast<unsigned>(comps[i])) << (5 * (static_cast<std::size_t>(offset[l]) + i));
  }
  return k;
}
}  // namespace

std::vector<OpenCoordinates::Key> OpenCoordinates::space_monomials(int side, Key m) const {
  const Impl& I = *impl_;
  const Side& sd = I.side[side ? 1 : 0];
  std::vector<Key> out;
  std::uint32_t idx = 0;
  for (std::size_t l = 0; l < I.shape.size(); ++l) {
    std::uint64_t slice = 0;
    for (int i = 0; i < I.shape[l].k; ++i)
      slice |= static_cast<std::uint64_t>(slot_get(m, static_cast<std::size_t>(I.shape[l].offset + i))) << (5 * i);
    const auto it = I.shape[l].id.find(slice);
    if (it == I.shape[l].id.end()) return out;
    idx += it->second * static_cast<std::uint32_t>(I.stride[l]);
  }
  std::vector<std::vector<std::vector<int>>> mono;
  std::vector<int> offset;
  for (const auto& S : I.shape) mono.push_back(S.mono), offset.push_back(S.offset);
  for (std::uint32_t d : sd.spaces[sd.where_space[idx]]->mono) out.push_back(pack_dense(mono, offset, I.stride, d));
  return out;
}

std::vector<OpenCoordinates::Key> OpenCoordinates::partner_monomials(Key ket_m) const {
  const Impl& I = *impl_;
  std::vector<Key> out;
  std::uint32_t bra = 0;
  for (std::size_t l = 0; l < I.shape.size(); ++l) {
    std::uint64_t slice = 0;
    for (int i = 0; i < I.shape[l].k; ++i)
      slice |= static_cast<std::uint64_t>(slot_get(ket_m, static_cast<std::size_t>(I.shape[l].offset + i))) << (5 * i);
    const auto it = I.shape[l].id.find(slice);
    if (it == I.shape[l].id.end() || I.shape[l].partners[it->second].empty()) return out;
    bra += I.shape[l].partners[it->second].front().first * static_cast<std::uint32_t>(I.stride[l]);
  }
  std::vector<std::vector<std::vector<int>>> mono;
  std::vector<int> offset;
  for (const auto& S : I.shape) mono.push_back(S.mono), offset.push_back(S.offset);
  const Side& sd = I.side[1];
  for (std::uint32_t d : sd.spaces[sd.where_space[bra]]->mono) out.push_back(pack_dense(mono, offset, I.stride, d));
  return out;
}

std::uint32_t OpenCoordinates::coordinates() const { return impl_->next_id.load(); }
std::size_t OpenCoordinates::spaces() const { return impl_->side[0].spaces.size(); }
std::size_t OpenCoordinates::spaces_built() const { return impl_->spaces_built.load(); }
double OpenCoordinates::seconds_spaces() const { return 1e-9 * static_cast<double>(impl_->space_ns.load()); }
double OpenCoordinates::column_entries() const {
  return static_cast<double>(impl_->entries.load());
}
std::size_t OpenCoordinates::columns_built() const { return impl_->built.load(); }
std::size_t OpenCoordinates::columns_refused() const { return impl_->refused.load(); }
std::size_t OpenCoordinates::columns_kept() const { return impl_->cached_entries.load(); }

void OpenCoordinates::clear_columns() {
  Impl& I = *impl_;
  for (int s = 0; s < 2; ++s)
    for (std::size_t k = 0; k < Impl::kShards; ++k) {
      {
        const std::lock_guard<std::mutex> hold(I.cache[s].lock[k]);
        I.cache[s].map[k].clear();
      }
      const std::lock_guard<std::mutex> hold(I.wcache[s].lock[k]);
      I.wcache[s].map[k].clear();
    }
  I.cached_entries = 0;
  I.cache_full_noted = false;
}

void OpenCoordinates::clear_spaces() {
  clear_columns();  // the columns carry the spaces' coordinate ids
  Impl& I = *impl_;
  for (int s = 0; s < 2; ++s)
    for (const auto& sp : I.side[s].spaces) {
      sp->state.store(0), sp->hstate.store(0);
      sp->k = 0, sp->base = 0;
      std::vector<Sparse>().swap(sp->ucol);
      Matrix().swap(sp->V);
      std::vector<Sparse>().swap(sp->hcol);
    }
  I.next_id = 0, I.next_ket = 0;
  std::fill(I.ket_h.begin(), I.ket_h.end(), nullptr);
  I.bytes_u = 0, I.bytes_v = 0, I.bytes_h = 0;
}

double OpenCoordinates::space_bytes() const {
  return static_cast<double>(impl_->bytes_u.load() + impl_->bytes_v.load() + impl_->bytes_h.load());
}

}  // namespace mqm::plan

namespace mqm::plan {

double OpenCoordinates::monomials() const { return static_cast<double>(impl_->side[0].where_space.size()); }

double OpenCoordinates::kernel_cube() const {
  double s = 0;
  for (const auto& sp : impl_->side[0].spaces) {
    const double n = static_cast<double>(sp->mono.size());
    s += n * n * n;
  }
  return s;
}

}  // namespace mqm::plan
