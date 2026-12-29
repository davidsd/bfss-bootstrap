#include "plan/factored.h"

#include <flint/nmod.h>
#include <flint/nmod_mat.h>

#include <algorithm>
#include <functional>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <mutex>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>

#include "exact/parallel.h"
#include "plan/symmetries.h"
#include "tensor/modp_families.h"

namespace mqm::plan {

int grid_factor(const Plan& plan, const SectorLayout& lay) {
  int best = -1, with_slots = 0;
  for (std::size_t fi = 0; fi < lay.slots.size(); ++fi) {
    if (lay.slots[fi].empty()) continue;
    ++with_slots;
    if (best < 0 || lay.slots[fi].size() > lay.slots[static_cast<std::size_t>(best)].size()) best = static_cast<int>(fi);
  }
  (void)plan;
  return with_slots >= 2 ? best : -1;
}

std::uint64_t part_seed(std::uint64_t space_seed, bool part_a, std::uint32_t index) {
  modp::Rng r(space_seed ^ (part_a ? 0x61ull << 56 : 0x62ull << 56) ^ (static_cast<std::uint64_t>(index) * 0x9E3779B97F4A7C15ull));
  return r.next();
}

bool draw_part(const modp::Fp& f, const Plan& plan, const SectorLayout& lay, int a, bool part_a, std::uint64_t seed,
               int& next_label, std::vector<modp::Tensor>& nodes) {
  modp::Rng rng(seed);
  for (std::size_t fi = 0; fi < plan.factors.size(); ++fi) {
    if ((static_cast<int>(fi) == a) != part_a) continue;
    const group::Restriction* restriction = nullptr;  // a subgroup state restricts this factor
    for (const group::Restriction& r : plan.restrictions)
      if (r.factor == static_cast<int>(fi)) restriction = &r;
    if (!modp::random_member(f, plan.factors[fi], lay.slots[fi], rng, next_label, nodes, restriction)) return false;
  }
  return true;
}

bool draw_product(const modp::Fp& f, const Plan& plan, const SectorLayout& lay, int a, std::uint64_t space_seed,
                  std::uint64_t id, std::vector<modp::Tensor>& nodes) {
  nodes.clear();
  int next_label = lay.next_label;
  const auto i = static_cast<std::uint32_t>(id >> 32), j = static_cast<std::uint32_t>(id & 0xFFFFFFFFull);
  return draw_part(f, plan, lay, a, true, part_seed(space_seed, true, i), next_label, nodes) &&
         draw_part(f, plan, lay, a, false, part_seed(space_seed, false, j), next_label, nodes);
}

namespace {

// sum_k x[k] y[k] mod p: a 128-bit lazy sum, folded every lazy_terms() - 1 products for a wide prime (a grid's b-tuples
// reach ~1e6 in a point sector)
std::uint64_t dot_mod(const modp::Fp& f, const std::uint64_t* x, const std::uint64_t* y, std::size_t n) {
  unsigned __int128 acc = 0;
  if (!f.wide()) {
    for (std::size_t k = 0; k < n; ++k) acc += static_cast<unsigned __int128>(x[k]) * y[k];
    return f.reduce128(acc);
  }
  const std::size_t chunk = f.lazy_terms() - 1;
  for (std::size_t k0 = 0; k0 < n; k0 += chunk) {
    const std::size_t k1 = std::min(n, k0 + chunk);
    for (std::size_t k = k0; k < k1; ++k) acc += static_cast<unsigned __int128>(x[k]) * y[k];
    acc = f.reduce128(acc);
  }
  return static_cast<std::uint64_t>(acc);
}

// Distinct tuples of P codes, numbered in arrival order: open addressing over a flat key array.
class TupleIndex {
 public:
  explicit TupleIndex(int P) : P_(P) {}
  // the tuple's number; `added` when it is new
  std::uint32_t find_or_add(const int* t, bool& added) {
    if (2 * (count_ + 1) > table_.size()) rehash(table_.empty() ? 64 : 2 * table_.size());
    const std::size_t mask = table_.size() - 1;
    for (std::size_t i = hash(t) & mask;; i = (i + 1) & mask) {
      const std::uint32_t e = table_[i];
      if (e == kEmpty) {
        table_[i] = static_cast<std::uint32_t>(count_);
        keys_.insert(keys_.end(), t, t + P_);
        added = true;
        return static_cast<std::uint32_t>(count_++);
      }
      if (std::equal(t, t + P_, keys_.begin() + static_cast<std::ptrdiff_t>(e) * P_)) {
        added = false;
        return e;
      }
    }
  }
  std::size_t size() const { return count_; }

 private:
  static constexpr std::uint32_t kEmpty = 0xFFFFFFFFu;
  std::size_t hash(const int* t) const {
    std::uint64_t h = 0xcbf29ce484222325ull;
    for (int k = 0; k < P_; ++k) h = (h ^ static_cast<std::uint64_t>(static_cast<std::uint32_t>(t[k]))) * 0x100000001b3ull;
    return static_cast<std::size_t>(h ^ (h >> 29));
  }
  void rehash(std::size_t size) {
    table_.assign(size, kEmpty);
    const std::size_t mask = size - 1;
    for (std::size_t e = 0; e < count_; ++e) {
      std::size_t i = hash(keys_.data() + e * static_cast<std::size_t>(P_)) & mask;
      while (table_[i] != kEmpty) i = (i + 1) & mask;
      table_[i] = static_cast<std::uint32_t>(e);
    }
  }
  int P_;
  std::size_t count_ = 0;
  std::vector<int> keys_;
  std::vector<std::uint32_t> table_;
};

}  // namespace

GridPivot grid_pivot(const Plan& plan, const SectorLayout& lay, int a, const Monomial& q) {
  GridPivot g;
  const std::size_t P = lay.positions.size();
  g.P = static_cast<int>(P);
  const std::size_t L = plan.letters.size();
  // per letter: its flat components' a-codes and b-codes (mixed radix over the parts on factor a, and on the others)
  std::vector<std::vector<int>> a_code(L), b_code(L);
  std::vector<int> fermion(L, 0);
  for (std::size_t l = 0; l < L; ++l) {
    fermion[l] = plan.letters[l].fermion ? 1 : 0;
    const std::vector<int> dims = letter_dims(plan, static_cast<int>(l));
    const auto& parts = plan.letters[l].rep.parts;
    int size = 1;
    for (int d : dims) size *= d;
    a_code[l].assign(static_cast<std::size_t>(size), 0);
    b_code[l].assign(static_cast<std::size_t>(size), 0);
    for (int c = 0; c < size; ++c) {
      int rest = c, ac = 0, bc = 0, ar = 1, br = 1;
      for (int k = static_cast<int>(dims.size()) - 1; k >= 0; --k) {
        const int v = rest % dims[static_cast<std::size_t>(k)];
        rest /= dims[static_cast<std::size_t>(k)];
        if (parts[static_cast<std::size_t>(k)].factor == a) ac += v * ar, ar *= dims[static_cast<std::size_t>(k)];
        else bc += v * br, br *= dims[static_cast<std::size_t>(k)];
      }
      a_code[l][static_cast<std::size_t>(c)] = ac;
      b_code[l][static_cast<std::size_t>(c)] = bc;
    }
  }
  // per letter: q's distinct components and multiplicities (a repeated fermion component: no arrangement)
  std::vector<std::vector<int>> values(L), counts(L);
  for (std::size_t l = 0; l < L; ++l) {
    const auto& c = l < q.comps.size() ? q.comps[l] : std::vector<int>{};
    for (std::size_t k = 0; k < c.size(); ++k) {
      if (k && c[k] == c[k - 1]) {
        if (fermion[l]) return g;
        ++counts[l].back();
      } else {
        values[l].push_back(c[k]);
        counts[l].push_back(1);
      }
    }
  }
  std::vector<int> letter_of(P);
  for (std::size_t p = 0; p < P; ++p) letter_of[p] = lay.positions[p].letter;
  TupleIndex at(static_cast<int>(P)), bt(static_cast<int>(P));
  std::vector<int> comp(P, 0), acodes(P, 0), bcodes(P, 0);
  std::vector<std::vector<int>> taken(L);
  // C_q accumulated by (a index, b index): a flat open-addressing map
  std::vector<std::uint64_t> pkey;   // (ai << 32) | bi, or ~0 when empty
  std::vector<std::uint32_t> pslot;  // index into pair_c
  const auto pair_add = [&](std::uint32_t ai, std::uint32_t bi, int sign) {
    if (2 * (g.pair_c.size() + 1) > pkey.size()) {
      const std::size_t size = pkey.empty() ? 64 : 2 * pkey.size();
      pkey.assign(size, ~std::uint64_t{0});
      pslot.assign(size, 0);
      for (std::size_t e = 0; e < g.pair_c.size(); ++e) {
        const std::uint64_t k = (std::uint64_t{g.pair_a[e]} << 32) | g.pair_b[e];
        std::size_t i = static_cast<std::size_t>((k * 0x9E3779B97F4A7C15ull) >> 20) & (size - 1);
        while (pkey[i] != ~std::uint64_t{0}) i = (i + 1) & (size - 1);
        pkey[i] = k, pslot[i] = static_cast<std::uint32_t>(e);
      }
    }
    const std::uint64_t k = (std::uint64_t{ai} << 32) | bi;
    const std::size_t mask = pkey.size() - 1;
    std::size_t i = static_cast<std::size_t>((k * 0x9E3779B97F4A7C15ull) >> 20) & mask;
    while (pkey[i] != ~std::uint64_t{0} && pkey[i] != k) i = (i + 1) & mask;
    if (pkey[i] == ~std::uint64_t{0}) {
      pkey[i] = k, pslot[i] = static_cast<std::uint32_t>(g.pair_c.size());
      g.pair_a.push_back(ai), g.pair_b.push_back(bi), g.pair_c.push_back(0);
    }
    g.pair_c[pslot[i]] += sign;
  };
  // depth first over positions, as MonomialNetwork::coefficient (the same fermion signs)
  auto rec = [&](auto&& self, std::size_t p, int sign) -> void {
    if (p == P) {
      ++g.arrangements;
      bool added = false;
      const std::uint32_t ai = at.find_or_add(acodes.data(), added);
      if (added) g.a_rep.insert(g.a_rep.end(), comp.begin(), comp.end());
      const std::uint32_t bi = bt.find_or_add(bcodes.data(), added);
      if (added) g.b_rep.insert(g.b_rep.end(), comp.begin(), comp.end());
      pair_add(ai, bi, sign);
      return;
    }
    const int l = letter_of[p];
    auto& cnt = counts[static_cast<std::size_t>(l)];
    for (std::size_t i = 0; i < cnt.size(); ++i) {
      if (!cnt[i]) continue;
      --cnt[i];
      const int c = values[static_cast<std::size_t>(l)][i];
      comp[p] = c;
      acodes[p] = a_code[static_cast<std::size_t>(l)][static_cast<std::size_t>(c)];
      bcodes[p] = b_code[static_cast<std::size_t>(l)][static_cast<std::size_t>(c)];
      int s = sign;
      if (fermion[static_cast<std::size_t>(l)]) {
        int larger = 0;
        for (int j : taken[static_cast<std::size_t>(l)]) larger += j > static_cast<int>(i) ? 1 : 0;
        if (larger & 1) s = -s;
        taken[static_cast<std::size_t>(l)].push_back(static_cast<int>(i));
      }
      self(self, p + 1, s);
      if (fermion[static_cast<std::size_t>(l)]) taken[static_cast<std::size_t>(l)].pop_back();
      ++cnt[i];
    }
  };
  std::vector<int> need(L, 0);
  for (int l : letter_of) ++need[static_cast<std::size_t>(l)];
  for (std::size_t l = 0; l < L; ++l)
    if ((l < q.comps.size() ? q.comps[l].size() : 0) != static_cast<std::size_t>(need[l]))
      throw std::invalid_argument("grid_pivot: letter counts differ");
  rec(rec, 0, 1);
  g.na = at.size(), g.nb = bt.size();
  // the tuples by classes (factored.h): per letter the distinct codes of q's components, then every tuple's key from
  // its representative
  const auto classes = [&](const std::vector<std::vector<int>>& code, const std::vector<int>& reps, std::size_t count,
                           GridPivot::Classes& out) {
    std::vector<std::map<int, int>> cls(L);  // per letter: code -> class
    out.rep.assign(L, {}), out.mult.assign(L, {});
    for (std::size_t l = 0; l < L; ++l)
      for (std::size_t i = 0; i < values[l].size(); ++i) {
        const int cd = code[l][static_cast<std::size_t>(values[l][i])];
        const auto it = cls[l].find(cd);
        if (it == cls[l].end()) {
          cls[l].emplace(cd, static_cast<int>(out.rep[l].size()));
          out.rep[l].push_back(values[l][i]);
          out.mult[l].push_back(counts[l][i]);
        } else {
          out.mult[l][static_cast<std::size_t>(it->second)] += counts[l][i];
        }
      }
    out.weight.assign(P, 0);
    unsigned __int128 w = 1;
    out.keyed = true;
    for (std::size_t p = 0; p < P; ++p) {
      out.weight[p] = static_cast<std::uint64_t>(w);
      w *= static_cast<unsigned __int128>(std::max<std::size_t>(1, out.rep[static_cast<std::size_t>(letter_of[p])].size()));
      if (w >> 63) out.keyed = false;
    }
    if (!out.keyed) return;
    out.index.resize(count);
    for (std::size_t u = 0; u < count; ++u) {
      std::uint64_t k = 0;
      for (std::size_t p = 0; p < P; ++p) {
        const std::size_t l = static_cast<std::size_t>(letter_of[p]);
        k += static_cast<std::uint64_t>(cls[l].at(code[l][static_cast<std::size_t>(reps[u * P + p])])) * out.weight[p];
      }
      out.index[u] = {k, static_cast<std::uint32_t>(u)};
    }
    std::sort(out.index.begin(), out.index.end());
    // 2026-12-01: the same map as an open-addressing table (a binary search per emitted arrangement
    // before), at most half full
    std::size_t size = 16;
    while (size < 2 * count) size *= 2;
    out.hkey.assign(size, ~std::uint64_t{0});
    out.hval.assign(size, 0);
    out.hmask = size - 1;
    for (const auto& [k, u] : out.index) {
      std::size_t i = static_cast<std::size_t>((k * 0x9E3779B97F4A7C15ull) >> 17) & out.hmask;
      while (out.hkey[i] != ~std::uint64_t{0}) i = (i + 1) & out.hmask;
      out.hkey[i] = k, out.hval[i] = u;
    }
  };
  static const bool no_classes = std::getenv("MQM_GRID_SPARSE") && std::string(std::getenv("MQM_GRID_SPARSE")) == "0";
  if (!no_classes && P > 0) classes(a_code, g.a_rep, g.na, g.ca), classes(b_code, g.b_rep, g.nb, g.cb);
  // drop pairs whose weight cancelled
  std::size_t w = 0;
  for (std::size_t e = 0; e < g.pair_c.size(); ++e)
    if (g.pair_c[e]) g.pair_a[w] = g.pair_a[e], g.pair_b[w] = g.pair_b[e], g.pair_c[w] = g.pair_c[e], ++w;
  g.pair_a.resize(w), g.pair_b.resize(w), g.pair_c.resize(w);
  return g;
}

namespace {
std::atomic<std::uint64_t> g_sparse_checked{0}, g_sparse_values{0}, g_sparse_nonzero{0};
// SU(4) runs: MQM_GRID_WALK_CHECK's count of compared part values (reported at exit)
std::atomic<std::uint64_t> g_walk_checked{0};
struct WalkNote {
  ~WalkNote() {
    if (g_walk_checked.load())
      std::fprintf(stderr, "MQM_GRID_WALK_CHECK: %llu part values agree between the node walk and the pieces walk\n",
                   static_cast<unsigned long long>(g_walk_checked.load()));
  }
} g_walk_note;
struct SparseNote {
  ~SparseNote() {
    if (g_sparse_checked.load())
      std::fprintf(stderr, "MQM_GRID_SPARSE=check: %llu part values agree between the two ways, %llu of them nonzero\n",
                   static_cast<unsigned long long>(g_sparse_checked.load()), static_cast<unsigned long long>(g_sparse_nonzero.load()));
  }
} g_sparse_note;
}  // namespace

void grid_part_values(const GridPivot& g, bool side_a, const std::vector<std::unique_ptr<MonomialNetwork>>& parts,
                      std::vector<std::uint64_t>& out, const std::vector<char>* need) {
  static const std::string mode = std::getenv("MQM_GRID_SPARSE") ? std::getenv("MQM_GRID_SPARSE") : "1";
  const GridPivot::Classes& cl = side_a ? g.ca : g.cb;
  const std::vector<int>& reps = side_a ? g.a_rep : g.b_rep;
  const std::size_t t = side_a ? g.na : g.nb, m = parts.size(), P = static_cast<std::size_t>(g.P);
  out.assign(m * t, 0);
  const auto dense = [&](std::vector<std::uint64_t>& o) {
    std::vector<int> comp(P);
    for (std::size_t u = 0; u < t; ++u) {
      if (need && !(*need)[u]) continue;
      std::copy(reps.begin() + static_cast<std::ptrdiff_t>(u * P), reps.begin() + static_cast<std::ptrdiff_t>((u + 1) * P), comp.begin());
      for (std::size_t i = 0; i < m; ++i) o[i * t + u] = parts[i]->value_at(comp);
    }
  };
  if (!cl.keyed || mode == "0") {
    dense(out);
    return;
  }
  // 2026-12-01: a network with a compiled node walk (MonomialNetwork::enable_walk, the rows' large SU(4)
  // pieces) sums its partial values per tuple; MQM_GRID_WALK_CHECK=1 compares every value with the pieces' walk
  static const bool walk_check = std::getenv("MQM_GRID_WALK_CHECK") != nullptr;
  static const bool walk_plain = std::getenv("MQM_GRID_WALK_PLAIN") != nullptr;
  for (std::size_t i = 0; i < m; ++i) {
    std::uint64_t* row = out.data() + i * t;
    if (parts[i]->has_states()) {  // the state walk (n15): one emit per arrangement
      parts[i]->nonzero_states(cl.rep, cl.mult, [&](const int* cls, std::uint64_t v) { row[cl.tuple(cl.key(cls))] = v; });
      if (walk_check) {
        std::vector<std::uint64_t> ref(t, 0);
        parts[i]->nonzero_arrangements(cl.rep, cl.mult, [&](const int* cls, std::uint64_t v) { ref[cl.tuple(cl.key(cls))] = v; });
        for (std::size_t u = 0; u < t; ++u)
          if (ref[u] != row[u]) {
            std::fprintf(stderr, "MQM_GRID_WALK_CHECK: part %zu tuple %zu: state walk %llu, pieces %llu\n", i, u,
                         static_cast<unsigned long long>(row[u]), static_cast<unsigned long long>(ref[u]));
            std::abort();
          }
        g_walk_checked += t;
      }
      continue;
    }
    if (walk_plain && parts[i]->has_walk()) {
      const modp::Fp& f = parts[i]->field();
      parts[i]->nonzero_walk(cl.rep, cl.mult, [&](const int* cls, std::uint64_t v) {
        std::uint64_t& x = row[cl.tuple(cl.key(cls))];
        x = f.add(x, v);
      });
      if (walk_check) {
        std::vector<std::uint64_t> ref(t, 0);
        parts[i]->nonzero_arrangements(cl.rep, cl.mult, [&](const int* cls, std::uint64_t v) { ref[cl.tuple(cl.key(cls))] = v; });
        for (std::size_t u = 0; u < t; ++u)
          if (ref[u] != row[u]) {
            std::fprintf(stderr, "MQM_GRID_WALK_CHECK: part %zu tuple %zu: walk %llu, pieces %llu\n", i, u,
                         static_cast<unsigned long long>(row[u]), static_cast<unsigned long long>(ref[u]));
            std::abort();
          }
        g_walk_checked += t;
      }
      continue;
    }
    parts[i]->nonzero_arrangements(cl.rep, cl.mult, [&](const int* cls, std::uint64_t v) { row[cl.tuple(cl.key(cls))] = v; });
  }
  if (mode == "check") {
    std::vector<std::uint64_t> ref(m * t, 0);
    dense(ref);
    std::uint64_t nz = 0, n = 0;
    for (std::size_t u = 0; u < t; ++u) {
      if (need && !(*need)[u]) continue;
      for (std::size_t i = 0; i < m; ++i) {
        if (ref[i * t + u] != out[i * t + u]) {
          std::fprintf(stderr, "MQM_GRID_SPARSE=check: part %zu at tuple %zu: %llu by classes, %llu at the representative\n", i, u,
                       static_cast<unsigned long long>(out[i * t + u]), static_cast<unsigned long long>(ref[i * t + u]));
          std::abort();
        }
        ++n, nz += ref[i * t + u] != 0;
      }
    }
    g_sparse_checked += n, g_sparse_nonzero += nz;
  }
}

double grid_tuples(const Plan& plan, int a, const Monomial& q) {
  // per letter, the distinct sequences of a-codes (b-codes) over its positions: a multinomial of their multiplicities
  double ta = 1, tb = 1;
  for (std::size_t l = 0; l < q.comps.size(); ++l) {
    const std::vector<int>& comps = q.comps[l];
    if (comps.empty()) continue;
    const std::vector<int> dims = letter_dims(plan, static_cast<int>(l));
    const auto& parts = plan.letters[l].rep.parts;
    std::map<int, int> am, bm;
    for (int c : comps) {
      int rest = c, ac = 0, bc = 0, ar = 1, br = 1;
      for (int k = static_cast<int>(dims.size()) - 1; k >= 0; --k) {
        const int v = rest % dims[static_cast<std::size_t>(k)];
        rest /= dims[static_cast<std::size_t>(k)];
        if (parts[static_cast<std::size_t>(k)].factor == a) ac += v * ar, ar *= dims[static_cast<std::size_t>(k)];
        else bc += v * br, br *= dims[static_cast<std::size_t>(k)];
      }
      ++am[ac], ++bm[bc];
    }
    const auto multinomial = [&](const std::map<int, int>& mult) {
      double v = 1;
      int n = 0;
      for (const auto& [code, k] : mult)
        for (int i = 1; i <= k; ++i) v = v * (++n) / i;
      return v;
    };
    ta *= multinomial(am), tb *= multinomial(bm);
  }
  return ta + tb;
}

void grid_matrix(const modp::Fp& f, const GridPivot& g, const std::vector<std::uint64_t>& Av, std::size_t m,
                 const std::vector<std::uint64_t>& Bv, std::size_t n, std::vector<std::uint64_t>& M) {
  using u128 = unsigned __int128;
  const std::size_t na = g.a_tuples(), nb = g.b_tuples();
  // X = A C (m x nb): products < 2^62, at most na of them per entry
  std::vector<u128> X(m * nb, 0);
  std::vector<char> live(na, 0);  // a-tuples nonzero for some a-network: the only pairs that contribute
  const std::size_t fold = f.wide() ? f.lazy_terms() - 1 : 0;  // a wide prime: pairs added between folds of X
  std::size_t added = 0;
  for (std::size_t u = 0; u < na; ++u)
    for (std::size_t i = 0; i < m && !live[u]; ++i) live[u] = Av[i * na + u] != 0;
  for (std::size_t e = 0; e < g.pair_c.size(); ++e) {
    const std::size_t ai = g.pair_a[e], bi = g.pair_b[e];
    if (!live[ai]) continue;
    const std::uint64_t w = f.from_int(g.pair_c[e]);
    for (std::size_t i = 0; i < m; ++i) {
      const std::uint64_t v = Av[i * na + ai];
      if (v) X[i * nb + bi] += static_cast<u128>(v) * w;
    }
    if (fold && ++added >= fold) {  // a wide prime: every entry folded before it can overflow
      for (u128& x : X) x = f.reduce128(x);
      added = 0;
    }
  }
  std::vector<std::uint64_t> Xr(m * nb);
  for (std::size_t k = 0; k < Xr.size(); ++k) Xr[k] = f.reduce128(X[k]);
  // M = X B^T
  M.assign(m * n, 0);
  for (std::size_t i = 0; i < m; ++i) {
    const std::uint64_t* x = Xr.data() + i * nb;
    for (std::size_t j = 0; j < n; ++j) {
      const std::uint64_t* b = Bv.data() + j * nb;
      M[i * n + j] = dot_mod(f, x, b, nb);
    }
  }
}

std::vector<std::vector<std::uint64_t>> grid_member_values(const modp::Fp& f, const Plan& plan, const SectorLayout& lay,
                                                           int a, std::uint64_t seed,
                                                           const std::vector<std::uint64_t>& members,
                                                           const std::vector<Monomial>& qs) {
  using u128 = unsigned __int128;
  std::vector<std::uint32_t> I, J;
  for (std::uint64_t id : members) I.push_back(static_cast<std::uint32_t>(id >> 32)), J.push_back(static_cast<std::uint32_t>(id & 0xFFFFFFFFull));
  std::sort(I.begin(), I.end()), I.erase(std::unique(I.begin(), I.end()), I.end());
  std::sort(J.begin(), J.end()), J.erase(std::unique(J.begin(), J.end()), J.end());
  std::vector<std::size_t> mi, mj;
  for (std::uint64_t id : members) {
    mi.push_back(static_cast<std::size_t>(std::lower_bound(I.begin(), I.end(), static_cast<std::uint32_t>(id >> 32)) - I.begin()));
    mj.push_back(static_cast<std::size_t>(std::lower_bound(J.begin(), J.end(), static_cast<std::uint32_t>(id & 0xFFFFFFFFull)) - J.begin()));
  }
  std::vector<std::unique_ptr<MonomialNetwork>> pa, pb;
  for (std::uint32_t i : I) {
    std::vector<modp::Tensor> nd;
    int label = lay.next_label;
    if (!draw_part(f, plan, lay, a, true, part_seed(seed, true, i), label, nd)) throw std::logic_error("grid_member_values: a part does not draw");
    pa.push_back(std::make_unique<MonomialNetwork>(f, plan, lay, nd, std::size_t{1} << 24, true));
  }
  for (std::uint32_t j : J) {
    std::vector<modp::Tensor> nd;
    int label = lay.next_label;
    if (!draw_part(f, plan, lay, a, false, part_seed(seed, false, j), label, nd)) throw std::logic_error("grid_member_values: a part does not draw");
    pb.push_back(std::make_unique<MonomialNetwork>(f, plan, lay, nd, std::size_t{1} << 24, true));
  }
  const std::size_t m = pa.size(), n = pb.size(), P = lay.positions.size();
  std::vector<std::vector<std::uint64_t>> rows(qs.size(), std::vector<std::uint64_t>(members.size(), 0));
  std::vector<std::uint64_t> Av, Bv, Xr;
  std::vector<u128> Xa;
  std::vector<int> comp(P);
  for (std::size_t q = 0; q < qs.size(); ++q) {
    const GridPivot g = grid_pivot(plan, lay, a, qs[q]);
    const std::size_t ta = g.a_tuples(), tb = g.b_tuples();
    grid_part_values(g, true, pa, Av);
    std::vector<char> need(tb, 0), live(ta, 0);  // the b-side only where an a-tuple is live (as grid_matrix)
    for (std::size_t i = 0; i < m; ++i)
      for (std::size_t u = 0; u < ta; ++u) live[u] |= Av[i * ta + u] != 0;
    for (std::size_t e = 0; e < g.pair_c.size(); ++e)
      if (live[g.pair_a[e]]) need[g.pair_b[e]] = 1;
    grid_part_values(g, false, pb, Bv, &need);
    for (std::size_t u = 0; u < tb; ++u)
      if (!need[u])
        for (std::size_t j = 0; j < n; ++j) Bv[j * tb + u] = 0;
    Xa.assign(m * tb, 0);
    const std::size_t fold = f.wide() ? f.lazy_terms() - 1 : 0;
    std::size_t added = 0;
    for (std::size_t e = 0; e < g.pair_c.size(); ++e) {
      const std::uint64_t w = f.from_int(g.pair_c[e]);
      for (std::size_t i = 0; i < m; ++i) {
        const std::uint64_t v = Av[i * ta + g.pair_a[e]];
        if (v) Xa[i * tb + g.pair_b[e]] += static_cast<u128>(v) * w;
      }
      if (fold && ++added >= fold) {
        for (u128& x : Xa) x = f.reduce128(x);
        added = 0;
      }
    }
    Xr.resize(m * tb);
    for (std::size_t k = 0; k < Xr.size(); ++k) Xr[k] = f.reduce128(Xa[k]);
    for (std::size_t k = 0; k < members.size(); ++k) {
      const std::uint64_t* x = Xr.data() + mi[k] * tb;
      const std::uint64_t* b = Bv.data() + mj[k] * tb;
      rows[q][k] = dot_mod(f, x, b, tb);
    }
  }
  return rows;
}

GridCertificate certify_basis_grid(const modp::Fp& f, const Plan& plan, const std::vector<int>& counts,
                                   std::int64_t target, std::uint64_t seed, int threads,
                                   const std::vector<LetterAction>* symmetry, bool probes,
                                   std::uint64_t point_seed, int max_rounds, double accept_short) {
  GridCertificate out;
  const auto t_begin = std::chrono::steady_clock::now();
  if (!probes) point_seed = seed ^ 0x706F696E7473ull;  // points only certify: any sequence
  if (target <= 0) return out;
  const SectorLayout lay = sector_layout(plan, counts);
  const int a = grid_factor(plan, lay);
  out.a = a;
  if (a < 0) return out;
  const EvenMonomials even(f, plan, symmetry);
  const std::size_t P = lay.positions.size();
  // the grid's parts in index order (an index whose part has no member on these slots is skipped)
  std::vector<std::uint32_t> ia, ib;
  std::vector<std::vector<modp::Tensor>> na, nb;
  const auto grow = [&](bool part_a, std::size_t want) {
    auto& idx = part_a ? ia : ib;
    auto& nodes = part_a ? na : nb;
    std::uint32_t next = idx.empty() ? 0 : idx.back() + 1;
    for (std::size_t tries = 0; idx.size() < want && tries < 64 * want + 256; ++tries, ++next) {
      std::vector<modp::Tensor> nd;
      int label = lay.next_label;
      if (draw_part(f, plan, lay, a, part_a, part_seed(seed, part_a, next), label, nd))
        idx.push_back(next), nodes.push_back(std::move(nd));
    }
  };
  modp::Rng rng(seed ^ 0x67726964ull);
  std::size_t side = static_cast<std::size_t>(std::ceil(std::sqrt(2.0 * static_cast<double>(target)))) + 4;
  for (int round = 0; round < max_rounds; ++round) {
    grow(true, side), grow(false, side);
    const std::size_t m = ia.size(), n = ib.size(), mn = m * n;
    if (m == 0 || n == 0) return out;
    // V's columns: the products cheapest first (a part's lazy pieces; pieces never span two factors, so a product's
    // cost is its parts' sum), so the rank profile keeps the cheapest independent products, as certify_basis keeps
    // the cheapest draws (measured SU(3) L8: row evaluation 0.87 s -> 1.8 s with products in index order)
    std::vector<double> cost_a(m), cost_b(n);
    for (std::size_t i = 0; i < m; ++i) cost_a[i] = MonomialNetwork(f, plan, lay, na[i], std::size_t{1} << 24, true).lazy_cost();
    for (std::size_t j = 0; j < n; ++j) cost_b[j] = MonomialNetwork(f, plan, lay, nb[j], std::size_t{1} << 24, true).lazy_cost();
    std::vector<std::size_t> order(mn);  // column -> product i * n + j
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::stable_sort(order.begin(), order.end(), [&](std::size_t x, std::size_t y) {
      return cost_a[x / n] + cost_b[x % n] < cost_a[y / n] + cost_b[y % n];
    });
    // every lane its own compiled parts, built once per round (their lazy pieces are not shared between threads)
    const int lanes = std::max(1, threads);
    std::vector<std::vector<std::unique_ptr<MonomialNetwork>>> lane_a(static_cast<std::size_t>(lanes)), lane_b(static_cast<std::size_t>(lanes));
    // the rows of V: the grid's values at monomial pivots (factored) or at dense points (product by product)
    std::vector<std::vector<std::uint64_t>> rows;
    std::vector<Monomial> row_q;       // per row: its monomial (empty for a point)
    std::vector<int> row_point;        // per row: its point index, or -1
    std::vector<double> row_cost;      // per row: a monomial's grid cost (distinct tuples)
    std::set<Monomial> seen;
    std::size_t monomials = 0, points = 0;
    const auto value_pivots = [&](const std::vector<Monomial>& qs) {
      const std::size_t base = rows.size();
      rows.resize(base + qs.size());
      row_q.insert(row_q.end(), qs.begin(), qs.end());
      row_point.resize(base + qs.size(), -1);
      row_cost.resize(base + qs.size(), 0);
      std::vector<std::size_t> enumerated(static_cast<std::size_t>(lanes), 0);
      // A lane (its compiled parts) is taken per pivot by the thread that values it and handed back after: as many lanes
      // are compiled as threads really work here, at most `lanes` (2026-11-24: with loops inside loops served
      // by idle workers, exact/parallel.cpp, a space certified beside others may run on one thread or on all; one lane
      // per thread asked for compiled every part `lanes` times over on a single thread).
      std::mutex lane_lock;
      std::vector<std::size_t> lane_free;
      for (std::size_t l = static_cast<std::size_t>(lanes); l-- > 0;) lane_free.push_back(l);  // the lowest first: compiled already
      exact::parallel_for(qs.size(), lanes, [&](std::size_t t) {
        std::size_t lane = 0;
        {
          const std::lock_guard<std::mutex> hold(lane_lock);
          lane = lane_free.back();
          lane_free.pop_back();
        }
        struct Back {
          std::mutex& m;
          std::vector<std::size_t>& free;
          std::size_t lane;
          ~Back() {
            const std::lock_guard<std::mutex> hold(m);
            free.push_back(lane);
            std::sort(free.begin(), free.end(), std::greater<std::size_t>());
          }
        } back{lane_lock, lane_free, lane};
        auto& pa = lane_a[lane];
        auto& pb = lane_b[lane];
        if (pa.empty())
          for (const auto& nd : na) pa.push_back(std::make_unique<MonomialNetwork>(f, plan, lay, nd, std::size_t{1} << 24, true));
        if (pb.empty())
          for (const auto& nd : nb) pb.push_back(std::make_unique<MonomialNetwork>(f, plan, lay, nd, std::size_t{1} << 24, true));
        std::vector<std::uint64_t> Av, Bv, M;
        std::vector<int> comp(P);
        {
          const GridPivot g = grid_pivot(plan, lay, a, qs[t]);
          enumerated[lane] += g.arrangements;
          const std::size_t ta = g.a_tuples(), tb = g.b_tuples();
          row_cost[base + t] = static_cast<double>(ta + tb);
          grid_part_values(g, true, pa, Av);
          // the b-side only at tuples paired with an a-tuple nonzero for some a-part (as grid_matrix)
          std::vector<char> need(tb, 0), live(ta, 0);
          for (std::size_t i = 0; i < m; ++i)
            for (std::size_t u = 0; u < ta; ++u) live[u] |= Av[i * ta + u] != 0;
          for (std::size_t e = 0; e < g.pair_c.size(); ++e)
            if (live[g.pair_a[e]]) need[g.pair_b[e]] = 1;
          grid_part_values(g, false, pb, Bv, &need);
          for (std::size_t u = 0; u < tb; ++u)  // (by classes a part is valued at every tuple: as before only the paired ones count)
            if (!need[u])
              for (std::size_t j = 0; j < n; ++j) Bv[j * tb + u] = 0;
          grid_matrix(f, g, Av, m, Bv, n, M);
          std::vector<std::uint64_t>& row = rows[base + t];
          row.resize(mn);
          for (std::size_t c = 0; c < mn; ++c) row[c] = M[order[c]];
        }
      });
      for (std::size_t e : enumerated) out.arrangements += e;
      monomials += qs.size();
    };
    // the columns valued at every point row so far (a point row is valued only at some columns: the rank then runs over
    // those, which certifies the same, since a rank of some columns is a rank of the products)
    std::vector<char> valued(mn, 1);
    const auto value_points = [&](int count, const std::vector<std::size_t>* subset) {
      // the next `count` points of point_seed's sequence; (N(x) + N(Cx)) / 2 under the symmetry, as certify_basis;
      // product by product, so only at the columns in `subset` (all when null)
      std::vector<std::size_t> columns;
      if (subset) {
        std::vector<char> in(mn, 0);
        for (std::size_t c : *subset) in[c] = 1;
        for (std::size_t c = 0; c < mn; ++c) {
          if (in[c]) columns.push_back(c);
          else valued[c] = 0;
        }
      } else {
        columns.resize(mn);
        std::iota(columns.begin(), columns.end(), std::size_t{0});
      }
      const std::vector<SectorPoint> all = sector_points(f, plan, counts, static_cast<int>(points) + count, point_seed);
      const std::vector<SectorPoint> xs(all.begin() + static_cast<std::ptrdiff_t>(points), all.end());
      std::vector<SectorPoint> ys;
      if (symmetry)
        for (const SectorPoint& x : xs) ys.push_back(act(f, plan, *symmetry, x));
      const modp::Subsets sub(sector_fermions(plan, counts));
      const std::uint64_t half = f.inv(2);
      const std::size_t base = rows.size();
      rows.resize(base + xs.size(), std::vector<std::uint64_t>(mn, 0));
      row_q.resize(base + xs.size());
      for (std::size_t q = 0; q < xs.size(); ++q) row_point.push_back(static_cast<int>(points + q));
      row_cost.resize(base + xs.size(), 0);
      exact::parallel_for(columns.size(), lanes, [&](std::size_t k) {
        const std::size_t c = columns[k];
        std::vector<modp::Tensor> nodes;
        if (!draw_product(f, plan, lay, a, seed, product_id(ia[order[c] / n], ib[order[c] % n]), nodes)) return;
        std::vector<std::uint64_t> v = sector_values(f, plan, lay, nodes, xs, sub);
        if (symmetry) {
          const std::vector<std::uint64_t> w = sector_values(f, plan, lay, nodes, ys, sub);
          for (std::size_t q = 0; q < v.size(); ++q) v[q] = f.mul(half, f.add(v[q], w[q]));
        }
        for (std::size_t q = 0; q < v.size(); ++q) rows[base + q][c] = v[q];
      });
      points += xs.size();
    };
    // the point rows at the columns not valued yet (product by product, the same points), so that the rank runs over
    // every product again: a rank on some columns can miss directions the others carry, and growing the grid for them
    // costs far more (measured SU(3) L10: grids to 134 x 134 and past 6 GiB with points left on a subset)
    const auto complete_points = [&] {
      std::vector<std::size_t> todo;
      for (std::size_t c = 0; c < mn; ++c)
        if (!valued[c]) todo.push_back(c);
      if (todo.empty() || points == 0) return;
      const std::vector<SectorPoint> xs = sector_points(f, plan, counts, static_cast<int>(points), point_seed);
      std::vector<SectorPoint> ys;
      if (symmetry)
        for (const SectorPoint& x : xs) ys.push_back(act(f, plan, *symmetry, x));
      std::vector<std::size_t> row_of_point(points, 0);
      for (std::size_t t = 0; t < rows.size(); ++t)
        if (row_point[t] >= 0) row_of_point[static_cast<std::size_t>(row_point[t])] = t;
      const modp::Subsets sub(sector_fermions(plan, counts));
      const std::uint64_t half = f.inv(2);
      exact::parallel_for(todo.size(), lanes, [&](std::size_t k) {
        const std::size_t c = todo[k];
        std::vector<modp::Tensor> nodes;
        if (!draw_product(f, plan, lay, a, seed, product_id(ia[order[c] / n], ib[order[c] % n]), nodes)) return;
        std::vector<std::uint64_t> v = sector_values(f, plan, lay, nodes, xs, sub);
        if (symmetry) {
          const std::vector<std::uint64_t> w = sector_values(f, plan, lay, nodes, ys, sub);
          for (std::size_t q = 0; q < v.size(); ++q) v[q] = f.mul(half, f.add(v[q], w[q]));
        }
        for (std::size_t q = 0; q < v.size(); ++q) rows[row_of_point[q]][c] = v[q];
      });
      for (std::size_t c : todo) valued[c] = 1;
    };
    // V's rank and its pivot columns (products): the reduced row echelon form of V over the valued columns. The pivot
    // columns of a row space are its leading positions, whatever rows span it, so the form is kept between calls and
    // only the rows added since the last call are reduced (2026-11-24: nmod_mat_rref of the whole of V at
    // every call was 96% of a certification at L15, 18 calls in a round, each on one thread; MQM_GRID_RANK=old is that,
    // MQM_GRID_RANK=check runs both and compares). New rows N, in chunks: N -= N[:, pivots] B (B the kept form: a unit
    // at each row's own pivot, zero at the others'), nmod_mat_rref of the remainder (zero at the kept pivots), then
    // B -= B[:, new pivots] N_new and the new rows join. Products by nmod_mat_mul, which takes FLINT's threads
    // (MQM_FLINT_THREADS). The form is rebuilt when the valued columns change (points on a subset, complete_points).
    std::vector<std::size_t> cols;
    const auto rank_old = [&](std::vector<std::size_t>& pc) {
      std::vector<std::size_t> at;  // the valued columns
      for (std::size_t c = 0; c < mn; ++c)
        if (valued[c]) at.push_back(c);
      nmod_mat_t mat;
      nmod_mat_init(mat, static_cast<slong>(rows.size()), static_cast<slong>(at.size()), f.p);
      for (std::size_t t = 0; t < rows.size(); ++t)
        for (std::size_t k = 0; k < at.size(); ++k) nmod_mat_entry(mat, static_cast<slong>(t), static_cast<slong>(k)) = rows[t][at[k]];
      const slong r = nmod_mat_rref(mat);
      pc.clear();
      for (slong k = 0; k < r; ++k)
        for (std::size_t j = 0; j < at.size(); ++j)
          if (nmod_mat_entry(mat, k, static_cast<slong>(j))) {
            pc.push_back(at[j]);
            break;
          }
      nmod_mat_clear(mat);
      return static_cast<std::int64_t>(r);
    };
    struct Reduced {
      std::vector<std::size_t> at;   // the valued columns the form runs over
      std::size_t offered = 0;       // rows of V taken in
      std::vector<std::size_t> piv;  // each kept row's pivot (an index into at)
      nmod_mat_t B;                  // the kept rows in its first piv.size() rows
      slong cap = 0;                 // B's rows (0: not allocated)
      ~Reduced() {
        if (cap) nmod_mat_clear(B);
      }
    };
    Reduced red;
    const auto rank_new = [&](std::vector<std::size_t>& pc) {
      std::vector<std::size_t> at;
      for (std::size_t c = 0; c < mn; ++c)
        if (valued[c]) at.push_back(c);
      if (at != red.at) {  // other columns: from the first row again
        if (red.cap) nmod_mat_clear(red.B);
        red.cap = 0, red.offered = 0, red.piv.clear();
        red.at = at;
      }
      const slong na = static_cast<slong>(at.size());
      const std::size_t chunk = 1024;
      while (red.offered < rows.size() && na > 0) {
        const slong k = static_cast<slong>(std::min(chunk, rows.size() - red.offered)), r0 = static_cast<slong>(red.piv.size());
        nmod_mat_t N;
        nmod_mat_init(N, k, na, f.p);
        exact::parallel_for(static_cast<std::size_t>(k), lanes, [&](std::size_t i) {
          const std::vector<std::uint64_t>& row = rows[red.offered + i];
          for (slong j = 0; j < na; ++j) nmod_mat_entry(N, static_cast<slong>(i), j) = row[at[static_cast<std::size_t>(j)]];
        });
        if (r0 > 0) {
          nmod_mat_t C, W, Pm;
          nmod_mat_init(C, k, r0, f.p);
          for (slong i = 0; i < k; ++i)
            for (slong q = 0; q < r0; ++q) nmod_mat_entry(C, i, q) = nmod_mat_entry(N, i, static_cast<slong>(red.piv[static_cast<std::size_t>(q)]));
          nmod_mat_window_init(W, red.B, 0, 0, r0, na);
          nmod_mat_init(Pm, k, na, f.p);
          nmod_mat_mul(Pm, C, W);
          nmod_mat_sub(N, N, Pm);
          nmod_mat_clear(Pm);
          nmod_mat_window_clear(W);
          nmod_mat_clear(C);
        }
        const slong rk = nmod_mat_rref(N);
        if (rk > 0) {
          std::vector<slong> q(static_cast<std::size_t>(rk), -1);
          for (slong i = 0; i < rk; ++i)
            for (slong j = 0; j < na; ++j)
              if (nmod_mat_entry(N, i, j)) {
                q[static_cast<std::size_t>(i)] = j;
                break;
              }
          if (r0 + rk > red.cap) {  // room for the new rows (the rank never passes the target; more when it does)
            const slong cap = std::max<slong>(r0 + rk, std::max<slong>(static_cast<slong>(target) + 8, 2 * red.cap));
            nmod_mat_t B2;
            nmod_mat_init(B2, cap, na, f.p);
            for (slong i = 0; i < r0; ++i)
              for (slong j = 0; j < na; ++j) nmod_mat_entry(B2, i, j) = nmod_mat_entry(red.B, i, j);
            if (red.cap) nmod_mat_clear(red.B);
            nmod_mat_swap(red.B, B2), red.cap = cap;
            // (B2 now holds nothing allocated by this scope: the swap moved the old matrix out, cleared above)
          }
          nmod_mat_t Nn;
          nmod_mat_window_init(Nn, N, 0, 0, rk, na);
          if (r0 > 0) {  // the kept rows at the new pivots
            nmod_mat_t C, W, Pm;
            nmod_mat_init(C, r0, rk, f.p);
            nmod_mat_window_init(W, red.B, 0, 0, r0, na);
            for (slong i = 0; i < r0; ++i)
              for (slong j = 0; j < rk; ++j) nmod_mat_entry(C, i, j) = nmod_mat_entry(W, i, q[static_cast<std::size_t>(j)]);
            nmod_mat_init(Pm, r0, na, f.p);
            nmod_mat_mul(Pm, C, Nn);
            nmod_mat_sub(W, W, Pm);
            nmod_mat_clear(Pm);
            nmod_mat_window_clear(W);
            nmod_mat_clear(C);
          }
          for (slong i = 0; i < rk; ++i) {
            for (slong j = 0; j < na; ++j) nmod_mat_entry(red.B, r0 + i, j) = nmod_mat_entry(Nn, i, j);
            red.piv.push_back(static_cast<std::size_t>(q[static_cast<std::size_t>(i)]));
          }
          nmod_mat_window_clear(Nn);
        }
        nmod_mat_clear(N);
        red.offered += static_cast<std::size_t>(k);
      }
      pc.clear();
      for (const std::size_t pq : red.piv) pc.push_back(at[pq]);
      std::sort(pc.begin(), pc.end());
      return static_cast<std::int64_t>(red.piv.size());
    };
    static const int rank_mode = [] {
      const char* e = std::getenv("MQM_GRID_RANK");
      return !e ? 0 : std::string(e) == "old" ? 1 : std::string(e) == "check" ? 2 : 0;
    }();
    const auto rank = [&] {
      if (rank_mode == 1) return rank_old(cols);
      const std::int64_t r = rank_new(cols);
      if (rank_mode == 2) {
        std::vector<std::size_t> c2;
        const std::int64_t r2 = rank_old(c2);
        if (r2 != r || c2 != cols)
          throw std::logic_error("grid rank: the kept form and nmod_mat_rref differ (rank " + std::to_string(r) + " against " +
                                 std::to_string(r2) + ")");
      }
      return r;
    };
    // monomials from the supports of products (even ones under the symmetry): random products, or the given ones
    // compiled product networks for drawing support monomials, by column, compiled once per round
    std::map<std::size_t, std::unique_ptr<MonomialNetwork>> product_nets;
    const auto product_net = [&](std::size_t c) -> const MonomialNetwork* {
      auto it = product_nets.find(c);
      if (it == product_nets.end()) {
        std::vector<modp::Tensor> nodes;
        std::unique_ptr<MonomialNetwork> net;
        if (draw_product(f, plan, lay, a, seed, product_id(ia[order[c] / n], ib[order[c] % n]), nodes))
          net = std::make_unique<MonomialNetwork>(f, plan, lay, nodes);
        it = product_nets.emplace(c, std::move(net)).first;
      }
      return it->second.get();
    };
    // (low-entropy draws are cheap or useless: a small step budget each, and the drawing stops after 64 attempts in a
    // row that add nothing new; measured SU(2) L8: one sector spent 0.40 s on 27 low-entropy monomials otherwise)
    const auto sample = [&](const std::vector<std::size_t>& from, std::size_t want, bool low = false) {
      std::vector<Monomial> qs;
      const std::int64_t budget = low ? (std::int64_t{1} << 12) : (std::int64_t{1} << 16);
      for (std::size_t tries = 0, idle = 0; qs.size() < want && tries < 16 * want + 64 && idle < 64; ++tries) {
        const std::size_t c = from.empty() ? static_cast<std::size_t>(rng.below(mn)) : from[rng.below(from.size())];
        const MonomialNetwork* net = product_net(c);
        if (!net) continue;
        const std::size_t before = qs.size();
        for (int k = 0; k < 4 && qs.size() < want; ++k) {
          Monomial q;
          if (!net->sample_support(rng, q, budget, low)) break;
          if (arrangements(q) > kGridPivotMaxArrangements) continue;  // memory: no grid pivot there (points cover it)
          if (even.accepts(q) && seen.insert(q).second) qs.push_back(std::move(q));
        }
        idle = qs.size() > before ? 0 : idle + 1;
      }
      return qs;
    };
    // (random support monomials: they separate; measured dead end, low-entropy ones first: SU(3) L8 rows 1.48 -> 2.15 s,
    // more rounds and points, worse probe candidates)
    // profiling (MQM_DEBUG_GRID): wall time of each kind of work in this round
    double t_sample = 0, t_value = 0, t_points = 0, t_rank = 0;
    int ranks = 0;
    const auto since = [](std::chrono::steady_clock::time_point t) {
      return std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count();
    };
    auto tw = std::chrono::steady_clock::now();
    std::vector<Monomial> first = sample({}, static_cast<std::size_t>(target) + static_cast<std::size_t>(target) / 8 + 16);
    t_sample += since(tw), tw = std::chrono::steady_clock::now();
    value_pivots(first);
    t_value += since(tw), tw = std::chrono::steady_clock::now();
    std::int64_t r = rank();
    t_rank += since(tw), ++ranks;
    // Below target with spanning products, the monomials miss directions (sparse functionals, docs/LESSONS.md 46): the
    // invisible directions are combinations of the products the elimination left out (non-pivot columns), so new
    // pivots come from their supports, in batches, while they raise the rank (measured SU(3) L8, Q on X^3 psi^3 #open:
    // a 19 x 19 grid spans all 110 at dense points, random support pivots saw 106)
    for (int flat = 0; r < target && flat < 2;) {
      std::vector<char> is_pivot(mn, 0);
      for (std::size_t c : cols) is_pivot[c] = 1;
      std::vector<std::size_t> rest;
      for (std::size_t c = 0; c < mn; ++c)
        if (!is_pivot[c]) rest.push_back(c);
      tw = std::chrono::steady_clock::now();
      const std::vector<Monomial> qs = sample(rest, static_cast<std::size_t>(target - r) * 4 + 16);
      t_sample += since(tw);
      if (qs.empty()) break;
      tw = std::chrono::steady_clock::now();
      value_pivots(qs);
      t_value += since(tw), tw = std::chrono::steady_clock::now();
      const std::int64_t r2 = rank();
      t_rank += since(tw), ++ranks;
      flat = r2 > r ? 0 : flat + 1;
      r = r2;
    }
    // then dense points, which separate every independent set. Product by product, so first at the monomials' pivot
    // columns and the cheapest others (4 per missing rank, plus 16), then, when that falls short, at every column, before
    // the grid grows (measured on a level-6 space: points at every product of grids 11^2, 17^2, 26^2 took 2.0 s of 2.8)
    if (r < target) {
      tw = std::chrono::steady_clock::now();
      std::vector<std::size_t> subset(cols.begin(), cols.end());
      std::vector<char> is_pivot(mn, 0);
      for (std::size_t c : cols) is_pivot[c] = 1;
      const std::size_t extra = static_cast<std::size_t>(target - r) * 4 + 16;
      for (std::size_t c = 0, added = 0; c < mn && added < extra; ++c)
        if (!is_pivot[c]) subset.push_back(c), ++added;
      value_points(static_cast<int>(target - r) + 4, round + 1 < max_rounds ? &subset : nullptr);
      t_points += since(tw), tw = std::chrono::steady_clock::now();
      r = rank();
      t_rank += since(tw), ++ranks;
      if (r < target && std::find(valued.begin(), valued.end(), 0) != valued.end()) {  // the same points at every column
        tw = std::chrono::steady_clock::now();
        complete_points();
        t_points += since(tw), tw = std::chrono::steady_clock::now();
        r = rank();
        t_rank += since(tw), ++ranks;
      }
    }
    if (std::getenv("MQM_DEBUG_GRID")) {  // profiling: the grid's rounds
      std::fprintf(stderr, "grid round %d: target %lld, grid %zu x %zu, monomials %zu, points %zu, rank %lld, at %.4f s ",
                   round, static_cast<long long>(target), m, n, monomials, points, static_cast<long long>(r),
                   std::chrono::duration<double>(std::chrono::steady_clock::now() - t_begin).count());
      std::fprintf(stderr, "(sample %.3f, value %.3f, points %.3f, rank %.3f s in %d)\n", t_sample, t_value, t_points,
                   t_rank, ranks);
    }
    out.m = m, out.n = n, out.pivots = monomials + points;
    out.basis.candidates = static_cast<std::int64_t>(mn);
    out.basis.points = static_cast<std::int64_t>(monomials + points);
    if (r >= target) {
      const std::size_t T = static_cast<std::size_t>(target);
      const std::vector<std::size_t> chosen(cols.begin(), cols.begin() + static_cast<std::ptrdiff_t>(T));
      for (std::size_t k = 0; k < T; ++k)
        out.basis.members.push_back(product_id(ia[order[chosen[k]] / n], ib[order[chosen[k]] % n]));
      if (!probes) return out;
      // The probes: the members' cheapest independent functionals. Low-entropy monomials of the members' supports join
      // the candidates (repeated components: few distinct tuples); then, cheapest first, a monomial is kept when its
      // values on the members are independent of those kept (a greedy basis of a matroid: the cheapest such set among
      // the candidates); points last, for directions no monomial separates.
      const auto tp0 = std::chrono::steady_clock::now();
      const std::vector<Monomial> low = sample(chosen, 8 * T + 64, true);
      const auto tp1 = std::chrono::steady_clock::now();
      value_pivots(low);
      const auto tp2 = std::chrono::steady_clock::now();
      std::vector<std::size_t> cand;
      for (std::size_t t = 0; t < rows.size(); ++t)
        if (row_point[t] < 0) cand.push_back(t);
      std::stable_sort(cand.begin(), cand.end(), [&](std::size_t x, std::size_t y) { return row_cost[x] < row_cost[y]; });
      modp::Echelon ech{&f, T, {}, {}};
      std::vector<std::size_t> kept;
      const auto offer = [&](std::size_t t) {
        std::vector<std::uint64_t> v(T);
        for (std::size_t k = 0; k < T; ++k) v[k] = rows[t][chosen[k]];
        if (ech.offer(std::move(v))) kept.push_back(t);
      };
      for (std::size_t t : cand) {
        if (kept.size() == T) break;
        offer(t);
      }
      // The members' directions no candidate separates: the null space of the kept rows over the members. A monomial
      // of the support of a member in such a direction separates it often enough (measured on the keys' pivots: 2.7%
      // of random support monomials in SU(3) L8 Pi X^3 psi^2), and every later evaluation pays a point probe member by
      // member (measured: one point in each of two SU(3) L8 sectors cost more than all their monomials), so batches of
      // them are tried before any point.
      for (int batch = 0; kept.size() < T && batch < 8; ++batch) {
        nmod_mat_t K;
        nmod_mat_init(K, static_cast<slong>(kept.size()), static_cast<slong>(T), f.p);
        for (std::size_t i = 0; i < kept.size(); ++i)
          for (std::size_t k = 0; k < T; ++k) nmod_mat_entry(K, static_cast<slong>(i), static_cast<slong>(k)) = rows[kept[i]][chosen[k]];
        nmod_mat_t N;
        nmod_mat_init(N, static_cast<slong>(T), static_cast<slong>(T), f.p);
        const slong nullity = nmod_mat_nullspace(N, K);
        std::vector<std::size_t> from;  // members in the support of a null vector
        for (std::size_t k = 0; k < T; ++k)
          for (slong c = 0; c < nullity; ++c)
            if (nmod_mat_entry(N, static_cast<slong>(k), c)) {
              from.push_back(chosen[k]);
              break;
            }
        nmod_mat_clear(N);
        nmod_mat_clear(K);
        const std::size_t before = kept.size(), first = rows.size();
        value_pivots(sample(from, 64));
        if (rows.size() == first) break;
        std::vector<std::size_t> fresh;
        for (std::size_t t = first; t < rows.size(); ++t) fresh.push_back(t);
        std::stable_sort(fresh.begin(), fresh.end(), [&](std::size_t x, std::size_t y) { return row_cost[x] < row_cost[y]; });
        for (std::size_t t : fresh) {
          if (kept.size() == T) break;
          offer(t);
        }
        if (kept.size() == before && batch >= 3) break;  // four batches without a hit: points
      }
      const std::size_t monomial_probes = kept.size();
      for (std::size_t t = 0; t < rows.size() && kept.size() < T; ++t)
        if (row_point[t] >= 0) offer(t);
      if (kept.size() < T) {
        const std::size_t from = rows.size();
        value_points(static_cast<int>(T - kept.size()) + 4, &chosen);  // read at the members' columns only
        for (std::size_t t = from; t < rows.size() && kept.size() < T; ++t) offer(t);
      }
      if (kept.size() < T) throw std::logic_error("certify_basis_grid: the probes lost rank");
      if (std::getenv("MQM_DEBUG_GRID"))
        std::fprintf(stderr, "grid probes: T %zu, low-entropy draws %zu (%.4f s), valued (%.4f s), greedy and tail (%.4f s), certification before (%.4f s)\n",
                     T, low.size(), std::chrono::duration<double>(tp1 - tp0).count(), std::chrono::duration<double>(tp2 - tp1).count(),
                     std::chrono::duration<double>(std::chrono::steady_clock::now() - tp2).count(),
                     std::chrono::duration<double>(tp0 - t_begin).count());
      // monomials first, then points (in the point sequence's order)
      std::vector<std::size_t> point_rows(kept.begin() + static_cast<std::ptrdiff_t>(monomial_probes), kept.end());
      std::sort(point_rows.begin(), point_rows.end(), [&](std::size_t x, std::size_t y) { return row_point[x] < row_point[y]; });
      std::vector<std::size_t> probe_rows(kept.begin(), kept.begin() + static_cast<std::ptrdiff_t>(monomial_probes));
      probe_rows.insert(probe_rows.end(), point_rows.begin(), point_rows.end());
      for (std::size_t t : probe_rows) {
        if (row_point[t] < 0) out.probe_pivots.push_back(row_q[t]), out.probe_cost += row_cost[t];
        else out.probe_points.push_back(row_point[t]);
      }
      out.matrix.assign(T, std::vector<std::uint64_t>(probe_rows.size()));
      for (std::size_t j = 0; j < T; ++j)
        for (std::size_t i = 0; i < probe_rows.size(); ++i) out.matrix[j][i] = rows[probe_rows[i]][chosen[j]];
      out.pivots = monomials + points;
      return out;
    }
    // stalled after the last round: the r independent products found, for a caller that accepts a partial space (rows
    // MQM_ROWS_ACCEPT_PARTIAL; every caller takes the grid as certified only at members == target). Without them the
    // accept branch saw 0 members and restarted from scratch (2026-10-09, SU(2) L14: 724 of 726, then 13+ min of pivots)
    const bool short_enough = accept_short > 0 && r > 0 &&
                              static_cast<double>(target - r) <= accept_short * static_cast<double>(target);
    if (round + 1 == max_rounds || short_enough) {
      for (std::size_t k = 0; k < cols.size() && static_cast<std::int64_t>(k) < r; ++k)
        out.basis.members.push_back(product_id(ia[order[cols[k]] / n], ib[order[cols[k]] % n]));
      if (short_enough) return out;  // (accept_short: no larger grid for the last members)
    }
    side += side / 2 + 1;  // the products do not span the space: a bigger grid
  }
  return out;  // stalled: the caller certifies the sector another way (or accepts the partial members above)
}

struct RowSelector::Impl {
  const modp::Fp& f;
  std::size_t cols;
  std::vector<std::size_t> piv;        // each kept row's pivot column
  std::vector<slong> row_of_col;       // a pivot column's kept row, else -1
  nmod_mat_t B;                        // the kept rows (reduced: 1 at its pivot, 0 at the others') in its first rows
  slong cap = 0;
  Impl(const modp::Fp& field, std::size_t n) : f(field), cols(n), row_of_col(n, -1) {}
  ~Impl() {
    if (cap) nmod_mat_clear(B);
  }
};

RowSelector::RowSelector(const modp::Fp& f, std::size_t columns) : impl_(std::make_unique<Impl>(f, columns)) {}
RowSelector::~RowSelector() = default;
std::size_t RowSelector::rank() const { return impl_->piv.size(); }

std::vector<char> RowSelector::offer(const std::vector<const SparseRow*>& chunk, int threads) {
  Impl& I = *impl_;
  const slong k = static_cast<slong>(chunk.size()), r0 = static_cast<slong>(I.piv.size());
  std::vector<char> accept(chunk.size(), 0);
  if (k == 0) return accept;
  // the columns that are not pivots yet: the only ones where a reduced row can be nonzero
  std::vector<slong> freec, pos(I.cols, -1);
  for (std::size_t c = 0; c < I.cols; ++c)
    if (I.row_of_col[c] < 0) pos[c] = static_cast<slong>(freec.size()), freec.push_back(static_cast<slong>(c));
  const slong nf = static_cast<slong>(freec.size());
  if (nf == 0) return accept;
  const int lanes = std::max(1, threads);
  // N = chunk[:, free] - chunk[:, pivots] B[:, free]
  nmod_mat_t N;
  nmod_mat_init(N, k, nf, I.f.p);
  nmod_mat_t C;
  if (r0 > 0) nmod_mat_init(C, k, r0, I.f.p);
  exact::parallel_for(static_cast<std::size_t>(k), lanes, [&](std::size_t i) {
    for (const auto& [key, v] : *chunk[i]) {
      if (!v) continue;
      const slong row = I.row_of_col[static_cast<std::size_t>(key)];
      if (row >= 0) nmod_mat_entry(C, static_cast<slong>(i), row) = v;
      else nmod_mat_entry(N, static_cast<slong>(i), pos[static_cast<std::size_t>(key)]) = v;
    }
  });
  if (r0 > 0) {
    nmod_mat_t Bf, Pm;
    nmod_mat_init(Bf, r0, nf, I.f.p);
    exact::parallel_for(static_cast<std::size_t>(r0), lanes, [&](std::size_t i) {
      for (slong j = 0; j < nf; ++j) nmod_mat_entry(Bf, static_cast<slong>(i), j) = nmod_mat_entry(I.B, static_cast<slong>(i), freec[static_cast<std::size_t>(j)]);
    });
    nmod_mat_init(Pm, k, nf, I.f.p);
    nmod_mat_mul(Pm, C, Bf);
    nmod_mat_sub(N, N, Pm);
    nmod_mat_clear(Pm);
    nmod_mat_clear(Bf);
    nmod_mat_clear(C);
  }
  // the chunk's independent rows, each against those before it: the pivot columns of the transpose's echelon form
  slong rk = 0;
  {
    nmod_mat_t T;
    nmod_mat_init(T, nf, k, I.f.p);
    nmod_mat_transpose(T, N);
    rk = nmod_mat_rref(T);
    for (slong i = 0; i < rk; ++i)
      for (slong j = 0; j < k; ++j)
        if (nmod_mat_entry(T, i, j)) {
          accept[static_cast<std::size_t>(j)] = 1;
          break;
        }
    nmod_mat_clear(T);
  }
  if (rk > 0) {
    // their span in echelon form joins the kept rows, which are reduced at the new pivots
    const slong got = nmod_mat_rref(N);
    if (got != rk) throw std::logic_error("RowSelector: a chunk's row rank and column rank differ");
    std::vector<slong> q(static_cast<std::size_t>(rk), -1);
    for (slong i = 0; i < rk; ++i)
      for (slong j = 0; j < nf; ++j)
        if (nmod_mat_entry(N, i, j)) {
          q[static_cast<std::size_t>(i)] = j;
          break;
        }
    if (r0 + rk > I.cap) {
      const slong cap = std::max<slong>(r0 + rk, std::min<slong>(static_cast<slong>(I.cols), std::max<slong>(1024, 2 * I.cap)));
      nmod_mat_t B2;
      nmod_mat_init(B2, cap, static_cast<slong>(I.cols), I.f.p);
      exact::parallel_for(static_cast<std::size_t>(r0), lanes, [&](std::size_t i) {
        for (std::size_t c = 0; c < I.cols; ++c) nmod_mat_entry(B2, static_cast<slong>(i), static_cast<slong>(c)) = nmod_mat_entry(I.B, static_cast<slong>(i), static_cast<slong>(c));
      });
      if (I.cap) nmod_mat_clear(I.B);
      *I.B = *B2;  // (the struct, its entries with it: B2 is not cleared)
      I.cap = cap;
    }
    nmod_mat_t E;
    nmod_mat_window_init(E, N, 0, 0, rk, nf);
    if (r0 > 0) {
      nmod_mat_t Cq, Pm;
      nmod_mat_init(Cq, r0, rk, I.f.p);
      exact::parallel_for(static_cast<std::size_t>(r0), lanes, [&](std::size_t i) {
        for (slong j = 0; j < rk; ++j)
          nmod_mat_entry(Cq, static_cast<slong>(i), j) = nmod_mat_entry(I.B, static_cast<slong>(i), freec[static_cast<std::size_t>(q[static_cast<std::size_t>(j)])]);
      });
      nmod_mat_init(Pm, r0, nf, I.f.p);
      nmod_mat_mul(Pm, Cq, E);
      exact::parallel_for(static_cast<std::size_t>(r0), lanes, [&](std::size_t i) {
        for (slong j = 0; j < nf; ++j) {
          const ulong x = nmod_mat_entry(Pm, static_cast<slong>(i), j);
          if (!x) continue;
          const slong col = freec[static_cast<std::size_t>(j)];
          nmod_mat_entry(I.B, static_cast<slong>(i), col) = nmod_sub(nmod_mat_entry(I.B, static_cast<slong>(i), col), x, I.B->mod);
        }
      });
      nmod_mat_clear(Pm);
      nmod_mat_clear(Cq);
    }
    for (slong i = 0; i < rk; ++i) {
      for (slong j = 0; j < nf; ++j) nmod_mat_entry(I.B, r0 + i, freec[static_cast<std::size_t>(j)]) = nmod_mat_entry(E, i, j);
      const std::size_t col = static_cast<std::size_t>(freec[static_cast<std::size_t>(q[static_cast<std::size_t>(i)])]);
      I.row_of_col[col] = r0 + i;
      I.piv.push_back(col);
    }
    nmod_mat_window_clear(E);
  }
  nmod_mat_clear(N);
  return accept;
}

}  // namespace mqm::plan
