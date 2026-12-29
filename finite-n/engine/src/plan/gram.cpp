#include "plan/gram.h"

#include <flint/fmpq.h>
#include <flint/fmpz.h>
#include <flint/nmod_mat.h>
#include <fcntl.h>
#if defined(__GLIBC__)
#include <malloc.h>
#endif
#include <sys/resource.h>
#include <unistd.h>
#if defined(__APPLE__)
#include <mach/mach.h>
#endif

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <functional>
#include <mutex>
#include <numeric>
#include <optional>
#include <set>
#include <unordered_map>
#include <stdexcept>
#include <thread>

#include "exact/parallel.h"
#include "exact/rational.h"
#include "plan/factored.h"
#include "plan/monomials.h"
#include "plan/open_coordinates.h"
#include "plan/open_projector.h"
#include "plan/payload.h"
#include "plan/operators.h"
#include "plan/sectors.h"
#include "plan/symmetries.h"
#include "tensor/modp_primitives.h"

namespace mqm::plan {

constexpr char kNoText[1] = {'\0'};  // an empty %s argument (no empty string literal: tools/check_no_reference_reads.sh)
namespace {

using Open = OpenProjector::Open;
using KeyVec = std::vector<std::pair<std::int64_t, std::uint64_t>>;

// A landed sector without points and without a factor kept real reads in the weight basis when a library landing there
// has half vectors this many times larger in the real basis (docs/GRAM.md §4.5 F: measured per sector, SU(2) L9 ratios
// 3.7-5.5 all won in the weight basis, up to 4.4x; SU(2) L11's dominant spin part 52x)
constexpr double kWeightRatio = 3;

// The clock in the evaluation's inner loops only under a stats switch (measured 2026-10-08: mach_continuous_time was ~1,360
// samples of SU(3) L10 sector 28's evaluation): else clk() is a fixed point and since() of it 0, no clock read
const bool g_timers = std::getenv("MQM_GRAM_PHASES") || std::getenv("MQM_GRAM_POINT_STATS") || std::getenv("MQM_GRAM_HALF_STATS") ||
                      std::getenv("MQM_GRAM_SPLIT_STATS") || std::getenv("MQM_GRAM_SEARCH_STATS");
std::chrono::steady_clock::time_point clk() { return g_timers ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{}; }
double since(std::chrono::steady_clock::time_point t) {
  if (t == std::chrono::steady_clock::time_point{}) return 0;
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count();
}

// A half vector: per (contracted legs' factor values, open monomial) its value. Key: the contracted values, then per open
// letter its sorted components, each letter closed by -1.
using HalfKey = std::vector<int>;
using Half = std::map<HalfKey, std::uint64_t>;

// One factor key's library (UnitBasis::factor_keys): its layout (the content's positions, then the factor's open
// letters), the parts' networks over f (kets) and over the conjugate field (bras), its projector.
struct FactorLib {
  int factor = 0;
  std::vector<OpenLetter> letters;   // the factor's open letters, in R's order
  std::vector<int> content;          // the content's counts (plan letters)
  Plan aug;
  SectorLayout lay;
  std::size_t n_content = 0;         // the content's positions: the first ones of lay
  std::vector<int> open_letter;      // per open position n_content + k: its open letter
  std::vector<int> part_of_letter;   // per plan letter: the index of its part on the factor (-1: none)
  std::vector<int> part_div, part_dim;  // per plan letter: that part's stride and dimension in a flat component
  std::shared_ptr<OpenProjector> P;  // null without open letters (the point probes' dense node)
  std::shared_ptr<OpenCoordinates> C;  // the pairing in weight coordinates (docs/GRAM.md §4.2); null without open letters
  std::uint32_t cid = 0;               // C's index (thread caches)
  bool weights = false;                // the pairing in weight coordinates (else P's real columns on the ket side)
  // The current landed sector's basis for the factor's slots (docs/GRAM.md §4.5 F): 1 weight, 0 real (set per sector before
  // its probes; sectors run one at a time). wbasis == (cur == 1).
  int cur = 1;
  bool wbasis = true;
  std::vector<std::uint64_t> seeds;  // per part index
  std::vector<char> seeded;          // per part index: a member names it (a shared factor basis can leave parts unnamed)
  // per basis (0 real, 1 weight), per side (0 the kets over f, 1 the bras over the conjugate field): the parts' nodes, and
  // the networks of the bases a landed sector reads
  // (basis 2, MIXED: content slots real, open slots and internal edges in the weight basis; a real-basis landed sector
  // reads a library with weight coordinates through it, MQM_GRAM_MIXED_NETS=0 turns it off)
  std::vector<std::vector<modp::Tensor>> nodes[3][2];
  std::vector<std::unique_ptr<MonomialNetwork>> nets[3][2];
  // a half vector's open entries in the real basis over the weight basis (part 0 at random content components, nonzero
  // samples): a landed sector meeting a library with ratio >= kWeightRatio reads in the weight basis
  double ratio = 1;
  const MonomialNetwork& net(int side, std::uint32_t idx) const { return *nets[cur][side][idx]; }
  // A filtered part (a Gram unit's image under (1 + s J) / 2, docs/GRAM.md §4.5 A) keeps the coefficients whose sign
  // under J is s: J's eigenvalue per plan letter and factor value (J diagonal on this factor's real components; empty:
  // the letter has no part here). eta_sym: J's index in UnitsContext::symmetries (-1: none).
  int eta_sym = -1;
  std::vector<std::vector<std::uint64_t>> eta;
  // the same involution J in the weight basis, monomial: per side (0 kets over f, 1 bras), per aug letter, per weight
  // component of its part here: its image and sign (empty: J not monomial there, so no weight-basis filter)
  std::vector<std::vector<int>> jw_img[2];
  std::vector<std::vector<std::uint64_t>> jw_sign[2];
  std::int64_t dim_lambda = 1;  // lambda's dimension on this factor (a closed value's Schur factor)
  OpenCoordinates::Key extremal = 0;  // a ket weight monomial of lambda's extremal weight space (the units' functional)
  bool has_extremal = false, real_form = false;
  std::mutex lock;
  // profiling (MQM_GRAM_HALF_STATS): half vectors computed, their entries, nanoseconds
  std::atomic<std::int64_t> halves{0}, half_entries{0}, half_ns{0};
  std::atomic<std::int64_t> kets{0}, ket_entries{0}, ket_ns{0};  // projected kets (z) built on this library
  std::atomic<std::int64_t> con_calls{0}, con_ns{0}, con_drv_entries{0}, con_fol{0};  // contracted values driven by this library
};

// a library's open slots (components per open monomial): its coordinates' or its projector's; 0 without open letters
std::size_t open_slots(const FactorLib& L) { return L.C ? L.C->slots() : L.P ? L.P->slots() : 0; }

// The complex conjugate of an element of Q(i) known to be a + b i with small integers a, b (the units' phases 1 + phi and
// i (1 - phi), phi an antiunitary's eigenvalue in {+-1, +-i}); none otherwise (modulo p a number has no conjugate).
std::optional<std::uint64_t> conj_small(const modp::Fp& f, std::uint64_t x) {
  for (int a = -4; a <= 4; ++a)
    for (int b = -4; b <= 4; ++b)
      if (f.add(f.from_int(a), f.mul(f.from_int(b), f.i)) == x) return f.sub(f.from_int(a), f.mul(f.from_int(b), f.i));
  return std::nullopt;
}

// The factor value of a flat component of plan letter l on lib's factor (0 when the letter has no part there).
int factor_value(const FactorLib& L, int l, int comp) {
  const int k = L.part_of_letter[static_cast<std::size_t>(l)];
  if (k < 0) return 0;
  return (comp / L.part_div[static_cast<std::size_t>(l)]) % L.part_dim[static_cast<std::size_t>(l)];
}

// One (block, contents, Moyal term) landing in a sector with keys.
struct Task {
  int block = 0, i = 0, j = 0;             // contents i (bra) <= j (ket)
  std::size_t sector = 0;
  std::uint64_t coef = 0;                  // the Moyal coefficient, the bra's dagger signs and the placing sign
  std::vector<int> bra_to, ket_to;         // per content position: its landed position (-1: contracted)
  std::vector<std::pair<int, int>> pairs;  // contracted (bra position, ket position)
  // per plan factor, per contracted pair: the bracket's slot form on that factor ([bra value][ket value]), or none
  std::map<int, std::vector<const modp::Tensor*>> forms;
  std::vector<CrossPairs::Form> form_store;  // owns the forms
  std::deque<modp::Tensor> wforms;           // the forms in the weight basis (stable addresses)
  // per plan factor of the bra's or the ket's units (set after the tasks are built)
  struct Factor {
    const FactorLib* Li = nullptr;
    const FactorLib* Lj = nullptr;
    std::vector<int> con_bra, con_ket;  // the contracted positions with a part on this factor, pair by pair
    // per such pair, per ket value: the bra values with a nonzero form entry and the entry
    std::vector<std::vector<std::vector<std::pair<int, std::uint64_t>>>> images;
    bool delta = true;  // every form maps each ket value to at most one bra value, injectively (a relabeling)
    // per contracted pair, per bra value: the ket values whose image it is, with the form's entry
    std::vector<std::vector<std::vector<std::pair<int, std::uint64_t>>>> inv_images;
    bool ket_drives = true;  // contracted pairs: the side with more fixed positions lists the contracted values
    std::vector<const modp::Tensor*> form_nodes;  // per contracted pair (con_bra order): the bracket's form ([bra][ket])
    // the same four in the factor's other basis, swapped in when a landed sector reads the factor there; cur: the basis of
    // images, inv_images, form_nodes and delta (0 real, 1 weight)
    std::vector<std::vector<std::vector<std::pair<int, std::uint64_t>>>> images_alt, inv_images_alt;
    std::vector<const modp::Tensor*> form_nodes_alt;
    bool delta_alt = true;
    int cur = 1;
    void use(int basis) {
      if (basis == cur) return;
      std::swap(images, images_alt), std::swap(inv_images, inv_images_alt), std::swap(form_nodes, form_nodes_alt);
      std::swap(delta, delta_alt);
      cur = basis;
    }
    const std::vector<const modp::Tensor*>& forms_in(int basis) const { return basis == cur ? form_nodes : form_nodes_alt; }
    std::vector<std::pair<int, int>> fix_bra, fix_ket;  // (content position, landed position) of the free positions here
    int xdom = -1, zdom = -1;                            // the half vectors' cache domains (interned)
  };
  std::map<int, Factor> factors;
};

using Key = OpenProjector::Key;
using SparseVec = std::vector<std::pair<Key, std::uint64_t>>;  // ascending keys, no zeros
inline int slot_of(Key k, std::size_t i) { return static_cast<int>((k >> (5 * i)) & 31u); }
inline Key with_slot(Key k, std::size_t i, int v) { return k | (Key(static_cast<unsigned>(v)) << (5 * i)); }
void normalize(const modp::Fp& f, SparseVec& v) {
  std::sort(v.begin(), v.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
  std::size_t w = 0;
  for (std::size_t i = 0; i < v.size();) {
    const Key k = v[i].first;
    std::uint64_t s = 0;
    for (; i < v.size() && v[i].first == k; ++i) s = f.add(s, v[i].second);
    if (s) v[w++] = {k, s};
  }
  v.resize(w);
}
// Entries added by packed key, equal keys summed as they arrive (open addressing); extract() gives the distinct nonzero
// ones in ascending order (sorting only those, not every addition).
struct Accumulator {
  std::vector<Key> keys;
  std::vector<std::uint64_t> vals;
  std::vector<std::uint32_t> used;
  std::size_t cap = 0;
  static constexpr Key kEmpty = ~Key{0};
  void clear() {
    if (cap == 0) cap = 256, keys.assign(cap, kEmpty), vals.assign(cap, 0);
    for (std::uint32_t i : used) keys[i] = kEmpty, vals[i] = 0;
    used.clear();
  }
  static std::size_t slot(Key k, std::size_t mask) {
    const std::uint64_t h = static_cast<std::uint64_t>(k) * 0x9E3779B97F4A7C15ull ^ static_cast<std::uint64_t>(k >> 64) * 0xC2B2AE3D27D4EB4Full;
    return static_cast<std::size_t>(h ^ (h >> 31)) & mask;
  }
  void add(const modp::Fp& f, Key k, std::uint64_t v) {
    if (2 * (used.size() + 1) > cap) {
      std::vector<std::pair<Key, std::uint64_t>> old;
      old.reserve(used.size());
      for (std::uint32_t i : used) old.emplace_back(keys[i], vals[i]);
      cap *= 2;
      keys.assign(cap, kEmpty), vals.assign(cap, 0), used.clear();
      for (const auto& [ok, ov] : old) {
        std::size_t i = slot(ok, cap - 1);
        while (keys[i] != kEmpty) i = (i + 1) & (cap - 1);
        keys[i] = ok, vals[i] = ov, used.push_back(static_cast<std::uint32_t>(i));
      }
    }
    std::size_t i = slot(k, cap - 1);
    while (keys[i] != kEmpty && keys[i] != k) i = (i + 1) & (cap - 1);
    if (keys[i] == kEmpty) keys[i] = k, used.push_back(static_cast<std::uint32_t>(i));
    vals[i] = f.add(vals[i], v);
  }
  void extract(SparseVec& out) const {
    out.clear();
    for (std::uint32_t i : used)
      if (vals[i]) out.emplace_back(keys[i], vals[i]);
    std::sort(out.begin(), out.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
  }
};

std::uint64_t dot(const modp::Fp& f, const SparseVec& x, const SparseVec& z) {
  unsigned __int128 acc = 0;
  std::size_t i = 0, j = 0;
  if (f.wide() && std::min(x.size(), z.size()) >= f.lazy_terms()) {  // a wide prime and a long sum: reduced as it goes
    std::size_t n = 0;
    while (i < x.size() && j < z.size()) {
      if (x[i].first < z[j].first) ++i;
      else if (z[j].first < x[i].first) ++j;
      else {
        acc += static_cast<unsigned __int128>(x[i++].second) * z[j++].second;
        if (++n + 1 >= f.lazy_terms()) acc = f.reduce128(acc), n = 0;
      }
    }
    return f.reduce128(acc);
  }
  while (i < x.size() && j < z.size()) {
    if (x[i].first < z[j].first) ++i;
    else if (z[j].first < x[i].first) ++j;
    else acc += static_cast<unsigned __int128>(x[i++].second) * z[j++].second;
  }
  return f.reduce128(acc);
}
struct CacheKey {
  int dom = 0;
  std::uint32_t part = 0;
  Key sub = 0;
  bool operator==(const CacheKey& o) const { return dom == o.dom && part == o.part && sub == o.sub; }
};
// Per thread, the half vectors and factor values of one gram_entries call (reset when another call starts).
struct CacheKey;
struct CacheHash {
  std::size_t operator()(const CacheKey& k) const {
    std::uint64_t h = static_cast<std::uint64_t>(k.dom) * 0x9E3779B97F4A7C15ull ^ (static_cast<std::uint64_t>(k.part) << 32);
    h ^= static_cast<std::uint64_t>(k.sub) * 0xBF58476D1CE4E5B9ull;
    h ^= static_cast<std::uint64_t>(k.sub >> 64) * 0x94D049BB133111EBull;
    return static_cast<std::size_t>(h ^ (h >> 31));
  }
};

// Products added by coordinate (a small dense index): 128-bit lazy sums, reduced once per extraction, and the
// coordinates touched (measured: a 128-bit-keyed hash per addition, 8 ns, was a third of the probes)
struct DenseAcc {
  std::vector<unsigned __int128> sum;
  std::vector<std::uint32_t> touched;
  std::vector<char> mark;
  const modp::Fp* f = nullptr;
  std::size_t adds = 0, limit = ~std::size_t{0};  // a wide prime: the sums reduced every lazy_terms() - 1 additions
  void reserve(std::size_t n, const modp::Fp& field) {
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
  // the nonzero sums keyed by hi | id, ascending ids, appended to out; then cleared
  void extract(const modp::Fp& f, Key hi, std::vector<std::pair<Key, std::uint64_t>>& out) {
    std::sort(touched.begin(), touched.end());
    // geometric growth (a reserve of exactly size + touched per configuration reallocated and copied the whole vector each
    // time: memmove was 16 % of SU(2) L13's samples, through here)
    if (out.capacity() < out.size() + touched.size()) out.reserve(std::max(2 * out.capacity(), out.size() + touched.size()));
    for (std::uint32_t id : touched) {
      const std::uint64_t v = f.reduce128(sum[id]);
      if (v) out.emplace_back(hi | id, v);
      sum[id] = 0, mark[id] = 0;
    }
    touched.clear();
    adds = 0;
  }
};

// A ket scattered for lookups (open addressing over its keys, cleared through the slots used): every bra paired with it
// is then a pass over the bra's entries, instead of a merge over both vectors per pair (measured: the merges were 40 %
// of SU(2) L9, kets of ~43k entries met by ~250 bras each)
struct Table {
  std::vector<Key> keys;
  std::vector<std::uint64_t> vals;
  std::vector<std::uint32_t> used;
  std::size_t cap = 0;
  static constexpr Key kEmpty = ~Key{0};
  static std::size_t slot(Key k, std::size_t mask) {
    const std::uint64_t h = static_cast<std::uint64_t>(k) * 0x9E3779B97F4A7C15ull ^ static_cast<std::uint64_t>(k >> 64) * 0xC2B2AE3D27D4EB4Full;
    return static_cast<std::size_t>(h ^ (h >> 31)) & mask;
  }
  void load(const std::vector<std::pair<Key, std::uint64_t>>& z) {
    for (std::uint32_t i : used) keys[i] = kEmpty;
    used.clear();
    std::size_t want = 16;
    while (want < 2 * z.size()) want *= 2;
    if (want > cap) cap = want, keys.assign(cap, kEmpty), vals.assign(cap, 0);
    for (const auto& [k, v] : z) {
      std::size_t i = slot(k, cap - 1);
      while (keys[i] != kEmpty) i = (i + 1) & (cap - 1);
      keys[i] = k, vals[i] = v, used.push_back(static_cast<std::uint32_t>(i));
    }
  }
  std::uint64_t dot(const modp::Fp& f, const std::vector<std::pair<Key, std::uint64_t>>& x) const {
    unsigned __int128 acc = 0;
    const std::size_t mask = cap - 1;
    const bool fold = f.wide() && x.size() >= f.lazy_terms();  // a wide prime and a long sum: reduced as it goes
    std::size_t n = 0;
    for (const auto& [k, v] : x) {
      std::size_t i = slot(k, mask);
      while (keys[i] != kEmpty && keys[i] != k) i = (i + 1) & mask;
      if (keys[i] == k) {
        acc += static_cast<unsigned __int128>(v) * vals[i];
        if (fold && ++n + 1 >= f.lazy_terms()) acc = f.reduce128(acc), n = 0;
      }
    }
    return f.reduce128(acc);
  }
};

// contracted-pair factor values: (the driver's raw vector, the follower's domain, part and sub-tuple)
// (the sub-tuple as two words: a 128-bit member aligns the key to 16 bytes and a map slot with its value to 48; this
// way 40. 2026-11-24: the factor values' map was a quarter of the Gram's memory at SU(2) L12.)
struct ValueKey {
  std::uint64_t sub_lo = 0, sub_hi = 0;
  std::uint32_t rid = 0;
  int dom = 0;
  std::uint32_t part = 0;
  ValueKey() = default;
  ValueKey(std::uint32_t r, int d, std::uint32_t p, Key s)
      : sub_lo(static_cast<std::uint64_t>(s)), sub_hi(static_cast<std::uint64_t>(s >> 64)), rid(r), dom(d), part(p) {}
  bool operator==(const ValueKey& o) const { return rid == o.rid && dom == o.dom && part == o.part && sub_lo == o.sub_lo && sub_hi == o.sub_hi; }
};
struct ValueHash {
  std::size_t operator()(const ValueKey& k) const {
    std::uint64_t h = (static_cast<std::uint64_t>(k.rid) << 32 | k.part) * 0x9E3779B97F4A7C15ull ^ static_cast<std::uint64_t>(k.dom);
    h ^= k.sub_lo * 0xBF58476D1CE4E5B9ull ^ k.sub_hi * 0x94D049BB133111EBull;
    return static_cast<std::size_t>(h ^ (h >> 31));
  }
};

// An open-addressing hash map (linear probing, power-of-two capacity, at most half full), insert-only between clears:
// no allocation per entry (std::unordered_map allocated a node per factor value, 410M of them at SU(2) L12), cleared
// through the slots used. The subset of std::unordered_map's interface the thread caches use; a pointer from find or
// emplace is valid until the next emplace.
template <class K, class V, class H>
class FlatMap {
 public:
  struct Slot {
    K first{};
    V second{};
  };
  using iterator = Slot*;
  iterator end() const { return nullptr; }
  iterator find(const K& k) {
    if (!cap_) return nullptr;
    for (std::size_t i = H{}(k) & (cap_ - 1);; i = (i + 1) & (cap_ - 1)) {
      if (!full_[i]) return nullptr;
      if (slots_[i].first == k) return &slots_[i];
    }
  }
  std::pair<iterator, bool> emplace(const K& k, V v) {
    // at most three quarters full (half before 2026-11-24: MQM_GRAM_MAP_HALF=1; a slot of the factor values' map is 40
    // bytes, and the maps were 27 % of the Gram's memory at SU(2) L12)
    static const bool half = std::getenv("MQM_GRAM_MAP_HALF") != nullptr;
    if (half ? 2 * (used_.size() + 1) > cap_ : 4 * (used_.size() + 1) > 3 * cap_) grow();
    std::size_t i = H{}(k) & (cap_ - 1);
    for (; full_[i]; i = (i + 1) & (cap_ - 1))
      if (slots_[i].first == k) return {&slots_[i], false};
    full_[i] = 1, slots_[i].first = k, slots_[i].second = std::move(v);
    used_.push_back(static_cast<std::uint32_t>(i));
    return {&slots_[i], true};
  }
  void clear() {
    for (std::uint32_t i : used_) full_[i] = 0, slots_[i].second = V{};
    used_.clear();
  }
  std::size_t size() const { return used_.size(); }

 private:
  void grow() {
    const std::size_t cap = cap_ ? 2 * cap_ : 64;
    std::vector<Slot> slots(cap);
    std::vector<char> full(cap, 0);
    std::vector<std::uint32_t> used;
    used.reserve(used_.size() + 1);
    for (std::uint32_t o : used_) {
      std::size_t i = H{}(slots_[o].first) & (cap - 1);
      while (full[i]) i = (i + 1) & (cap - 1);
      full[i] = 1, slots[i] = std::move(slots_[o]), used.push_back(static_cast<std::uint32_t>(i));
    }
    slots_ = std::move(slots), full_ = std::move(full), used_ = std::move(used), cap_ = cap;
  }
  std::vector<Slot> slots_;
  std::vector<char> full_;
  std::vector<std::uint32_t> used_;
  std::size_t cap_ = 0;
};
struct MixHash {  // a 64-bit key's bits mixed (std::hash is the identity on integers: linear probing would cluster)
  std::size_t operator()(std::uint64_t k) const {
    k ^= k >> 33, k *= 0xff51afd7ed558ccdull, k ^= k >> 33, k *= 0xc4ceb9fe1a85ec53ull, k ^= k >> 33;
    return static_cast<std::size_t>(k);
  }
};

// thread cache resets, every thread (a slow sector's progress lines report them: a reset drops every half vector and
// column the thread held, each valued again at its next use)
std::atomic<long> g_tc_resets{0};
// the probes' id tables (request_n): the largest one thread held in the sector so far, and their drops past the budget
std::atomic<std::size_t> g_idtab_peak{0};
std::atomic<long> g_idtab_drops{0};
void note_max(std::atomic<std::size_t>& a, std::size_t v) {
  std::size_t c = a.load(std::memory_order_relaxed);
  while (v > c && !a.compare_exchange_weak(c, v, std::memory_order_relaxed)) {}
}
std::size_t idtab_budget() {
  static const std::size_t b = std::getenv("MQM_GRAM_IDTAB_BYTES")
                                   ? static_cast<std::size_t>(std::strtoull(std::getenv("MQM_GRAM_IDTAB_BYTES"), nullptr, 10))
                                   : std::size_t{1} << 30;
  return b;
}

// A thread's cache bound in entries (half vectors, the columns read, factor values; ~32 bytes each): past it the whole
// cache is dropped. MQM_GRAM_CACHE_BOUND overrides 2^22, one bound at every check (a probe's start, inside a task, a
// task's end, a split); before 2026-10-09 a probe's start and a task's end kept 2^22, so an override never outlived a task.
std::size_t thread_cache_bound() {
  static const std::size_t b = std::getenv("MQM_GRAM_CACHE_BOUND")
                                   ? static_cast<std::size_t>(std::strtoull(std::getenv("MQM_GRAM_CACHE_BOUND"), nullptr, 10))
                                   : std::size_t{1} << 22;
  return b;
}

// The process's memory footprint in bytes, compressed pages included: macOS's RSS leaves them out (measured 2026-10-09,
// SU(2) L14 sector X^8 psi^4: RSS 8.2 GB at a footprint of 18 GB, 10 GB of it compressed). Elsewhere the peak RSS.
// 2026-12-02, build n35: the allocator's own account (glibc): bytes in use, bytes it holds free in its
// arenas, bytes mapped outside them; and the resident size now. The resident size of the Gram step only grew from sector
// to sector (SU(4) L11, 64 threads: 12.6 GB after the first sector, 42 GB inside X:8) although a sector's work is freed
// at its end: what the allocator keeps is not what the step holds. MQM_GRAM_HEAP=1 prints both after every sector;
// the free pages are given back after a sector when more than MQM_GRAM_TRIM_GB (default 1; 0: never) are kept.
double resident_now() {
  long pages = 0, resident = 0;
  if (std::FILE* fp = std::fopen("/proc/self/statm", "r")) {
    if (std::fscanf(fp, "%ld %ld", &pages, &resident) != 2) resident = 0;
    std::fclose(fp);
  }
  return 4096.0 * static_cast<double>(resident);
}
bool heap_state(double& used, double& kept, double& mapped) {
  used = kept = mapped = 0;
#if defined(__GLIBC__)
  char* buf = nullptr;
  std::size_t len = 0;
  std::FILE* ms = open_memstream(&buf, &len);
  if (!ms) return false;
  const int rc = malloc_info(0, ms);
  std::fclose(ms);
  if (rc != 0 || !buf) {
    std::free(buf);
    return false;
  }
  const std::string x(buf, len);
  std::free(buf);
  const auto last = [&](const char* tag) -> double {
    const std::size_t at = x.rfind(tag);
    if (at == std::string::npos) return 0;
    const std::size_t sz = x.find("size=\"", at);
    return sz == std::string::npos ? 0 : std::strtod(x.c_str() + sz + 6, nullptr);
  };
  const double fast = last("<total type=\"fast\""), rest = last("<total type=\"rest\"");
  mapped = last("<total type=\"mmap\"");
  const double sys = last("<system type=\"current\"");
  kept = fast + rest;
  used = sys - kept;
  return true;
#else
  return false;
#endif
}
// 2026-12-02, build n45: glibc's allocator told to keep what the threads free, once per process.
// By default every arena gives its free top back to the system past 128 kB (M_TRIM_THRESHOLD) and takes it again
// page by page, and a block above the mmap threshold is mapped and unmapped each time: the splits of a large sector
// free and make megabytes per second per thread, so at 128 threads the process lived in mmap / mprotect / madvise and
// in page faults on the memory it had just given back (SU(4) L11, X:8 + X:10 on 128 threads, n42: 5,109 s of system
// time and 458 million voluntary context switches; on 64 threads 403 s and 21 million). Here: no trim below
// MQM_GRAM_KEEP_GB (default 4) of free top, 64 MB of padding when a heap grows, blocks up to 32 MB (glibc's limit for
// the threshold) from the heaps. What the sectors free still goes back at each sector's end (heap_release below).
// MQM_GRAM_MALLOPT=0: the allocator as it is.
std::atomic<int> g_heap_keep{0};  // the trim threshold set by heap_tune (0: the allocator as it is)
void heap_tune() {
#if defined(__GLIBC__)
  static std::once_flag once;
  std::call_once(once, [] {
    const char* e = std::getenv("MQM_GRAM_MALLOPT");
    if (e && std::string(e) == "0") return;
    const double keep_gb = std::getenv("MQM_GRAM_KEEP_GB") ? std::strtod(std::getenv("MQM_GRAM_KEEP_GB"), nullptr) : 4.0;
    const long long trim = static_cast<long long>(std::min(keep_gb, 1.9) * 1073741824.0);  // (an int parameter: below 2^31)
    g_heap_keep.store(static_cast<int>(trim));
    const int a = mallopt(M_TRIM_THRESHOLD, static_cast<int>(trim));
    const int b = mallopt(M_TOP_PAD, 64 << 20);
    const int c = mallopt(M_MMAP_THRESHOLD, 32 << 20);
    if (std::getenv("MQM_GRAM_HEAP"))
      std::fprintf(stderr, "heap: allocator set to keep its memory (trim threshold %.2f GB %s, top pad 64 MB %s, mmap threshold 32 MB %s)\n",
                   static_cast<double>(trim) / 1073741824.0, a ? "ok" : "REFUSED", b ? "ok" : "REFUSED", c ? "ok" : "REFUSED");
  });
#endif
}

// after a sector (its work freed): the allocator's free pages back to the system.
// 2026-12-02, build n47: (1) the release is due when the resident size has grown by more than
// MQM_GRAM_TRIM_GB (default 1) since the last one -- read from /proc/self/statm; n35-n46 asked malloc_info for the
// kept memory before every sector of every prime, which walks every arena's free chunks (0.3-0.6 s a call on 128
// threads, 3.8 s after X:8; stack samples of the gap between X:8 and X:10), and then trimmed every time because the
// chunks already given back still count as kept; malloc_info now runs for the printed account only (MQM_GRAM_HEAP).
// (2) With the allocator set to keep its memory (heap_tune) the arenas' tops are not touched by malloc_trim: the
// thresholds are lowered, every pool thread frees a block in its own arena (free() then trims that arena's top heap),
// malloc_trim releases the binned chunks and the main arena, and the thresholds go back up.
void heap_release(const char* what, std::size_t s, int threads) {
  static const bool show = std::getenv("MQM_GRAM_HEAP") != nullptr;
  static const double trim_gb = std::getenv("MQM_GRAM_TRIM_GB") ? std::strtod(std::getenv("MQM_GRAM_TRIM_GB"), nullptr) : 1.0;
  static double r_last = 0;  // the resident size after the last release (called between sectors, from one thread)
  if (!show && trim_gb <= 0) return;
  const double r0 = resident_now();
  const bool due = trim_gb > 0 && r0 - r_last > trim_gb * 1073741824.0;
  if (!show && !due) return;
  double used = 0, kept = 0, mapped = 0;
  if (show && (due || std::getenv("MQM_GRAM_HEAP_ALL"))) heap_state(used, kept, mapped);
  double secs = 0;
  bool trimmed = false;
#if defined(__GLIBC__)
  if (due) {
    const auto t0 = std::chrono::steady_clock::now();
    const int keep = g_heap_keep.load();
    if (keep > 0) {
      mallopt(M_TRIM_THRESHOLD, 128 << 10), mallopt(M_TOP_PAD, 128 << 10);
      const std::size_t n = 8 * static_cast<std::size_t>(std::max(1, threads));
      exact::parallel_for(n, std::max(1, threads), [](std::size_t) {
        void* p = std::malloc(std::size_t{1} << 20);
        std::free(p);
        std::this_thread::sleep_for(std::chrono::milliseconds(2));
      });
    }
    malloc_trim(0);
    if (keep > 0) mallopt(M_TRIM_THRESHOLD, keep), mallopt(M_TOP_PAD, 64 << 20);
    secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    trimmed = true;
    r_last = resident_now();
  }
#else
  (void)threads;
#endif
  if (show && (due || std::getenv("MQM_GRAM_HEAP_ALL")))
    std::fprintf(stderr, "heap: %s %zu: in use %.2f GB, kept free %.2f GB, mapped %.2f GB, resident %.2f GB%s%s\n", what, s, used / 1e9, kept / 1e9,
                 mapped / 1e9, r0 / 1e9, trimmed ? ("; trimmed in " + std::to_string(secs).substr(0, 5) + " s: resident " + std::to_string(resident_now() / 1e9).substr(0, 6) + " GB").c_str() : "",
                 "");
}

double footprint_bytes() {
#if defined(__APPLE__)
  task_vm_info_data_t info{};
  mach_msg_type_number_t count = TASK_VM_INFO_COUNT;
  if (task_info(mach_task_self(), TASK_VM_INFO, reinterpret_cast<task_info_t>(&info), &count) == KERN_SUCCESS)
    return static_cast<double>(info.phys_footprint);
  return 0;
#else
  // TEMP (2026-11-24) MQM_GRAM_RSS_NOW=1: the resident size now (/proc/self/statm), not the peak, so the
  // progress lines show where the Gram's memory rises and falls
  static const bool now = std::getenv("MQM_GRAM_RSS_NOW") != nullptr;
  if (now) {
    long pages = 0, resident = 0;
    if (std::FILE* fp = std::fopen("/proc/self/statm", "r")) {
      if (std::fscanf(fp, "%ld %ld", &pages, &resident) != 2) resident = 0;
      std::fclose(fp);
    }
    return 4096.0 * static_cast<double>(resident);
  }
  struct rusage ru;
  getrusage(RUSAGE_SELF, &ru);
  return 1024.0 * static_cast<double>(ru.ru_maxrss);
#endif
}

struct ThreadCache {
  // contracted pairs (driver / follower): drivers' raw vectors (contracted legs free), followers' vectors at fixed
  // contracted values (in the pairing's representation), the factor values
  FlatMap<CacheKey, std::uint32_t, CacheHash> ri, ci;
  std::vector<SparseVec> rv, cv;
  std::vector<std::vector<std::pair<Key, SparseVec>>> rt;  // per driver vector: its configurations, each transformed once
  FlatMap<ValueKey, std::uint64_t, ValueHash> kv;
  std::uint64_t call = 0;
  std::uint64_t gen = 0;  // resets so far (half vector ids are valid within one generation)
  std::size_t sector = ~std::size_t{0};
  DenseAcc dacc;  // coordinates of one contracted configuration
  Table table;   // the ket being dotted (batched dots)
  Table table1;  // a single factor value's ket (value(): a ket from the delta relabelling is unsorted)
  FlatMap<CacheKey, std::uint32_t, CacheHash> xi, zi;
  std::vector<SparseVec> xv, zv;
  // the weight coordinates' columns this thread has read (side, projector, real monomial): no lock per entry
  FlatMap<CacheKey, std::shared_ptr<const OpenCoordinates::Column>, CacheHash> cols;
  FlatMap<std::uint64_t, std::uint64_t, MixHash> fv;  // (bra id << 32 | ket id) -> factor value
  std::size_t entries = 0;
  std::size_t fv_entries = 0;  // the split path's share of entries in fv (dropped first: values are cheaper than vectors)
  void reset(std::uint64_t c) {
    g_tc_resets.fetch_add(1, std::memory_order_relaxed);
    call = c, entries = 0;
    ++gen;  // every half vector id handed out before is void
    xi.clear(), zi.clear(), xv.clear(), zv.clear(), fv.clear();
    fv_entries = 0;
    cols.clear();
    ri.clear(), ci.clear(), rv.clear(), cv.clear(), kv.clear();
    rt.clear();
  }
};
// Axis `a` of a tensor through matrix A: T'[.., w, ..] = sum_c A[w][c] T[.., c, ..] (transpose: A[c][w]).
void transform_axis(const modp::Fp& f, modp::Tensor& t, std::size_t a, const SlotWeights::Matrix& A, bool transpose) {
  const std::size_t d = static_cast<std::size_t>(t.dims[a]);
  std::size_t outer = 1, inner = 1;
  for (std::size_t j = 0; j < a; ++j) outer *= static_cast<std::size_t>(t.dims[j]);
  for (std::size_t j = a + 1; j < t.dims.size(); ++j) inner *= static_cast<std::size_t>(t.dims[j]);
  std::vector<std::uint64_t> data(t.data.size(), 0);
  for (std::size_t o = 0; o < outer; ++o)
    for (std::size_t c = 0; c < d; ++c) {
      const std::uint64_t* src = &t.data[(o * d + c) * inner];
      bool any = false;
      for (std::size_t x = 0; x < inner && !any; ++x) any = src[x] != 0;
      if (!any) continue;
      for (std::size_t w = 0; w < d; ++w) {
        const std::uint64_t m = transpose ? A[c][w] : A[w][c];
        if (!m) continue;
        std::uint64_t* dst = &data[(o * d + w) * inner];
        for (std::size_t x = 0; x < inner; ++x)
          if (src[x]) dst[x] = f.add(dst[x], f.mul(src[x], m));
      }
    }
  t.data = std::move(data);
}

// Every leg of a network in weight bases (docs/GRAM.md §4.5 F): a slot leg (label < next_label) by its Winv (none: kept);
// each internal edge (a label on exactly two legs) by W^-1 on its first leg and W^T on its second, W the weight basis of
// a kind of that dimension (`by_dim`; none: kept). Exact for any invertible W (sum_c A_c B_c = sum_w (W^-1 A)_w (W^T B)_w);
// sparse when W is the edge's own kind's (every node then conserves weight).
void weight_network(const modp::Fp& f, std::vector<modp::Tensor>& nodes, int next_label,
                    const std::map<int, const SlotWeights::Matrix*>& slot_winv,
                    const std::map<int, const SlotWeights::Kind*>& by_dim) {
  std::map<int, std::vector<std::pair<std::size_t, std::size_t>>> ends;
  for (std::size_t n = 0; n < nodes.size(); ++n)
    for (std::size_t a = 0; a < nodes[n].labels.size(); ++a) {
      const int x = nodes[n].labels[a];
      if (x < next_label) {
        const auto it = slot_winv.find(x);
        if (it != slot_winv.end() && it->second) transform_axis(f, nodes[n], a, *it->second, false);
      } else {
        ends[x].emplace_back(n, a);
      }
    }
  for (const auto& [x, es] : ends) {
    if (es.size() != 2) continue;
    const auto it = by_dim.find(nodes[es[0].first].dims[es[0].second]);
    if (it == by_dim.end()) continue;
    transform_axis(f, nodes[es[0].first], es[0].second, it->second->Winv, false);
    transform_axis(f, nodes[es[1].first], es[1].second, it->second->W, true);
  }
}

// The weight-basis transforms of a sector's networks: per slot label its Winv (f's basis), per dimension a kind's basis.
struct SectorWeights {
  std::map<int, const SlotWeights::Matrix*> winv;
  std::map<int, const SlotWeights::Kind*> by_dim;
};
SectorWeights sector_weights(const Plan& plan, const SectorLayout& lay, const SlotWeights& sw, const std::vector<char>& wf) {
  SectorWeights out;
  std::set<int> real_dims;  // dimensions of kinds left real: an internal edge of such a dimension is never transformed
  for (const auto& pos : lay.positions) {
    const auto& parts = plan.letters[static_cast<std::size_t>(pos.letter)].rep.parts;
    const std::vector<int> dims = letter_dims(plan, pos.letter);
    for (std::size_t k = 0; k < parts.size(); ++k) {
      if (parts[k].kind == group::RepKind::charge) continue;
      if (!wf[static_cast<std::size_t>(parts[k].factor)]) {
        real_dims.insert(dims[k]);
        continue;
      }
      const SlotWeights::Kind& K = sw.kind(sw.index(parts[k].factor, parts[k].kind));
      out.winv[pos.labels[k]] = &K.Winv;
      out.by_dim.emplace(static_cast<int>(K.W.size()), &K);
    }
  }
  for (int d : real_dims) out.by_dim.erase(d);
  return out;
}

// A monomial map of the twisted symmetry C on weight components (docs/GRAM.md §4.5 F): per letter, per flat weight
// component, its image and sign (the letter's coefficient included); empty when C is not monomial there.
struct WeightMap {
  std::vector<std::vector<int>> image;
  std::vector<std::vector<std::uint64_t>> sign;
  std::vector<char> fermion;
};
std::optional<WeightMap> weight_map(const modp::Fp& f, const Plan& plan, const SlotWeights& sw, const std::vector<LetterAction>& act,
                                    const std::vector<char>& wf) {
  WeightMap out;
  for (std::size_t l = 0; l < plan.letters.size(); ++l) {
    const auto& parts = plan.letters[l].rep.parts;
    const std::vector<int> dims = letter_dims(plan, static_cast<int>(l));
    int n = 1;
    for (int d : dims) n *= d;
    // per part: its map on weight components (identity without an action)
    std::vector<std::vector<int>> pim(parts.size());
    std::vector<std::vector<std::uint64_t>> psg(parts.size());
    for (std::size_t k = 0; k < parts.size(); ++k) {
      const int d = dims[k];
      pim[k].resize(static_cast<std::size_t>(d)), psg[k].assign(static_cast<std::size_t>(d), 1);
      for (int w = 0; w < d; ++w) pim[k][static_cast<std::size_t>(w)] = w;
      const auto& M = l < act.size() && k < act[l].parts.size() ? act[l].parts[k] : std::nullopt;
      if (!M) continue;
      if (parts[k].kind == group::RepKind::charge) return std::nullopt;
      const bool in_w = wf[static_cast<std::size_t>(parts[k].factor)];  // a real-basis part: M itself
      const SlotWeights::Kind& K = sw.kind(sw.index(parts[k].factor, parts[k].kind));
      // M_w = Winv M W (or M on a real part), row w: its single nonzero
      for (int w = 0; w < d; ++w) {
        int at = -1;
        std::uint64_t val = 0;
        for (int v = 0; v < d; ++v) {
          std::uint64_t s = 0;
          if (!in_w) {
            s = f.from_qi(M->at(w, v));
            if (!s) continue;
            if (at >= 0) return std::nullopt;
            at = v, val = s;
            continue;
          }
          for (int c = 0; c < d; ++c) {
            const std::uint64_t a = K.Winv[static_cast<std::size_t>(w)][static_cast<std::size_t>(c)];
            if (!a) continue;
            for (int e = 0; e < d; ++e) {
              const exact::QI& m = M->at(c, e);
              if (m.is_zero()) continue;
              s = f.add(s, f.mul(f.mul(a, f.from_qi(m)), K.W[static_cast<std::size_t>(e)][static_cast<std::size_t>(v)]));
            }
          }
          if (!s) continue;
          if (at >= 0) return std::nullopt;
          at = v, val = s;
        }
        if (at < 0) return std::nullopt;
        pim[k][static_cast<std::size_t>(w)] = at, psg[k][static_cast<std::size_t>(w)] = val;
      }
    }
    const std::uint64_t coef = l < act.size() ? f.from_qi(act[l].coefficient) : 1;
    out.image.emplace_back(static_cast<std::size_t>(n)), out.sign.emplace_back(static_cast<std::size_t>(n));
    for (int c = 0; c < n; ++c) {
      int rest = c, img = 0, stride = 1;
      std::uint64_t s = coef;
      std::vector<int> w(parts.size());
      for (std::size_t k = parts.size(); k-- > 0;) w[k] = rest % dims[k], rest /= dims[k];
      for (std::size_t k = parts.size(); k-- > 0;) {
        img += pim[k][static_cast<std::size_t>(w[k])] * stride, stride *= dims[k];
        s = f.mul(s, psg[k][static_cast<std::size_t>(w[k])]);
      }
      out.image.back()[static_cast<std::size_t>(c)] = img, out.sign.back()[static_cast<std::size_t>(c)] = s;
    }
    out.fermion.push_back(plan.letters[l].fermion ? 1 : 0);
  }
  return out;
}

// m = C(q) as a sorted monomial and the sign with which coef_m(N) enters coef_q(N o C) (C an involution on components).
std::uint64_t map_monomial(const modp::Fp& f, const WeightMap& M, const Monomial& q, Monomial& m) {
  std::uint64_t sign = 1;
  m.comps.assign(q.comps.size(), {});
  for (std::size_t l = 0; l < q.comps.size(); ++l) {
    for (int c : q.comps[l]) m.comps[l].push_back(M.image[l][static_cast<std::size_t>(c)]);
    std::sort(m.comps[l].begin(), m.comps[l].end());
    // y^m -> prod_i s(m_i) y_{C(m_i)} in m's order; sorting the images into q's order gives the fermion sign
    std::vector<int> im;
    for (int c : m.comps[l]) {
      sign = f.mul(sign, M.sign[l][static_cast<std::size_t>(c)]);
      im.push_back(M.image[l][static_cast<std::size_t>(c)]);
    }
    if (M.fermion[l]) {
      int inv = 0;
      for (std::size_t a = 0; a < im.size(); ++a)
        for (std::size_t b = a + 1; b < im.size(); ++b) inv += im[a] > im[b] ? 1 : 0;
      if (inv & 1) sign = f.neg(sign);
    }
  }
  return sign;
}

// A landed sector read at weight-0 monomials of its own (docs/GRAM.md §4.5 F): probes whose functionals on the members
// (the rows' sector basis, in the weight basis) are independent; with the twisted symmetry C each functional is
// coef_q + sign coef_{C q} (the C-even part, as the rows' C-even probes read). The entries' values at the probes give
// member coordinates xi = E^-1 phi; a dual sector's keys are twist x (E_rows xi), E_rows the members at the rows' probes.
struct WeightProbes {
  std::vector<Monomial> q;                       // the r probes, then the images of those that have one
  std::vector<std::int64_t> image;               // per functional: index into q of its image (-1: none)
  std::vector<std::uint64_t> image_sign;
  std::vector<std::vector<std::uint64_t>> Einv;  // [member][functional]
  std::vector<std::vector<std::uint64_t>> E_rows;  // dual sectors: [rows' probe][member]
  std::size_t searched = 0;
  // a later prime's dual sector (probe_matrices, lazy): E and Einv not valued -- a confirmation by probes values the
  // few functionals' rows it reads (gram_entries rebuilds the members' networks for them), the conversion of entries
  // valued in full all of them
  bool lazy = false;
  std::vector<Monomial> imgs;  // lazy, with the twisted symmetry C: each functional's image
};
// ---- the per-item cache (gram_entries' cache_dir): a sector's probes and the basis its search ended in
void cache_put(std::string& o, std::uint64_t v) {
#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
  // (build n29: the same eight bytes, low byte first, in one append; eight push_backs a value before, and a
  // sector's log is ~1e8 values: seconds on one thread after every large sector, stack sample at SU(4) L10)
  o.append(reinterpret_cast<const char*>(&v), 8);
#else
  for (int i = 0; i < 8; ++i) o.push_back(static_cast<char>((v >> (8 * i)) & 0xff));
#endif
}
std::uint64_t cache_get(const std::string& s, std::size_t& at) {
  if (at + 8 > s.size()) throw std::runtime_error("gram: a truncated cache entry");
  std::uint64_t v = 0;
  for (int i = 0; i < 8; ++i) v |= static_cast<std::uint64_t>(static_cast<unsigned char>(s[at + static_cast<std::size_t>(i)])) << (8 * i);
  at += 8;
  return v;
}
// 2026-11-30: a sector's key basis (label, grid, member ids) as a hash: cached Gram pair entries
// (MQMGPAI2) are coordinates on these keys and are reused only where every sector they touch has the same basis
std::uint64_t sector_basis_hash(const SectorReading& S, const std::vector<std::string>& label_of, std::size_t s) {
  std::string k = label_of[s] + '|';
  if (s < S.bases.size() && S.bases[s]) {
    k += std::to_string(S.bases[s]->grid_a()) + '|' + std::to_string(S.bases[s]->grid_seed()) + '|';
    for (const std::uint64_t m : S.bases[s]->member_ids()) k += std::to_string(m) + ',';
  }
  // a dual sector's keys are its twisted probe values: its probes are part of its basis
  if (s < S.dual.size() && S.dual[s] && s < S.pivots.size() && S.pivots[s]) {
    k += "|dual|";
    for (const auto& q : S.pivots[s]->pivots()) {
      for (const auto& l : q.comps) {
        for (const int x : l) k += std::to_string(x) + '.';
        k += '/';
      }
      k += ',';
    }
    k += '|';
    for (const int x : S.pivots[s]->point_indices()) k += std::to_string(x) + ';';
  }
  std::uint64_t h = 1469598103934665603ull;
  for (const char x : k) h = (h ^ static_cast<unsigned char>(x)) * 1099511628211ull;
  return h;
}
void cache_put_matrix(std::string& o, const std::vector<std::vector<std::uint64_t>>& m) {
  cache_put(o, m.size());
  for (const auto& row : m) {
    cache_put(o, row.size());
    for (const std::uint64_t v : row) cache_put(o, v);
  }
}
std::vector<std::vector<std::uint64_t>> cache_get_matrix(const std::string& s, std::size_t& at) {
  std::vector<std::vector<std::uint64_t>> m(cache_get(s, at));
  for (auto& row : m) {
    row.resize(cache_get(s, at));
    for (std::uint64_t& v : row) v = cache_get(s, at);
  }
  return m;
}
std::string encode_probes(const WeightProbes& wp, bool weighty) {
  std::string o = "MQMPROB1";
  cache_put(o, weighty ? 1 : 0);
  cache_put(o, wp.q.size());
  for (const Monomial& q : wp.q) {
    cache_put(o, q.comps.size());
    for (const auto& c : q.comps) {
      cache_put(o, c.size());
      for (const int x : c) cache_put(o, static_cast<std::uint64_t>(static_cast<std::int64_t>(x)));
    }
  }
  cache_put(o, wp.image.size());
  for (const std::int64_t i : wp.image) cache_put(o, static_cast<std::uint64_t>(i));
  cache_put(o, wp.image_sign.size());
  for (const std::uint64_t v : wp.image_sign) cache_put(o, v);
  cache_put_matrix(o, wp.Einv);
  cache_put_matrix(o, wp.E_rows);
  cache_put(o, wp.searched);
  return o;
}
// a block's identity (lambda, its open content R) and a content's (its augmented label, counts, units' seeds, factor keys):
// the Gram pair cache's keys -- a content's units are seeded by its label, so they are the same at every level
std::string block_ident(const GramBlock& B) {
  std::string k = "lambda";
  for (std::size_t c = 0; c < B.lambda.dynkin.size(); ++c) {
    k += '/';
    for (const int d : B.lambda.dynkin[c]) k += std::to_string(d) + ',';
    if (c < B.lambda.charge.size())
      for (const auto& q : B.lambda.charge[c]) k += 'q' + q.str();
  }
  k += "|R";
  for (const OpenLetter& ol : B.R.letters)
    k += '/' + std::to_string(ol.part.factor) + ':' + std::to_string(static_cast<int>(ol.part.kind)) + (ol.fermion ? 'f' : 'b') +
         std::to_string(ol.count) + ol.part.charge.str();
  return k;
}
std::string content_ident(const UnitBasis& u) {
  std::string k = u.label + '|';
  for (const int c : u.counts) k += std::to_string(c) + ',';
  k += '|';
  for (const auto& m : u.members) {
    for (const std::uint64_t x : m) k += std::to_string(x) + '.';
    k += ';';
  }
  for (const std::string& fk : u.factor_keys) k += '|' + fk;
  return k;
}
bool decode_probes(const std::string& s, WeightProbes& wp, bool& weighty) {
  if (s.compare(0, 8, "MQMPROB1") != 0) return false;
  std::size_t at = 8;
  weighty = cache_get(s, at) != 0;
  wp.q.resize(cache_get(s, at));
  for (Monomial& q : wp.q) {
    q.comps.resize(cache_get(s, at));
    for (auto& c : q.comps) {
      c.resize(cache_get(s, at));
      for (int& x : c) x = static_cast<int>(static_cast<std::int64_t>(cache_get(s, at)));
    }
  }
  wp.image.resize(cache_get(s, at));
  for (std::int64_t& i : wp.image) i = static_cast<std::int64_t>(cache_get(s, at));
  wp.image_sign.resize(cache_get(s, at));
  for (std::uint64_t& v : wp.image_sign) v = cache_get(s, at);
  wp.Einv = cache_get_matrix(s, at);
  wp.E_rows = cache_get_matrix(s, at);
  wp.searched = cache_get(s, at);
  return at == s.size();
}

// ---- 2026-12-02, build n34: MQM_GRAM_COOP_HELPER=1 -- a cooperating process that holds no values.
// It values the sectors it claims (and joins the ones still in work) and writes their sector cache entries; it never
// reads an entry, never fills the Gram, writes no pair file, and ends when the run does. So its memory is its setup
// and one sector's work, whatever the size of the Gram. A later prime's pass depends on the earlier primes' values: the process that holds them (the one without
// MQM_GRAM_COOP_HELPER) writes the pass's work order to <item cache>/grampass_<token>_<k>.bin before it starts the
// pass -- the (block, pair, landed sector) triples still open, the probe book, and per landed sector its open unit
// pairs and its candidates (GramCandidates) -- and grampass_<token>_done at the end. A helper waits for the file, reads
// its head, and loads one landed sector's part when it comes to that sector (g_coop_load_sector, called by the sector
// loop): the sector's cache key and its work read these containers for that sector only.
std::function<void(std::size_t)> g_coop_load_sector;
using CoopOpenT = std::set<std::tuple<int, std::size_t, std::size_t>>;
using CoopOpenE = std::set<std::tuple<int, std::size_t, std::size_t, std::size_t, std::size_t>>;
std::string coop_pass_path(const std::string& dir, const char* token, std::size_t k) {
  return dir + "/grampass_" + token + "_" + std::to_string(k) + ".bin";
}
// head: magic, head bytes, k, p, i, the open triples, the book; then a part per landed sector; then the index (sector,
// offset, bytes) and a trailer (index offset, magic)
void coop_write_pass(const std::string& path, const std::string& tmp_ext, std::size_t k, const modp::Fp& f, const CoopOpenT& open_t,
                     const CoopOpenE& open_e, const GramProbeBook& book, const GramCandidates& cands) {
  std::string head;
  cache_put(head, k), cache_put(head, f.p), cache_put(head, f.i);
  cache_put(head, open_t.size());
  for (const auto& t : open_t) cache_put(head, static_cast<std::uint64_t>(std::get<0>(t))), cache_put(head, std::get<1>(t)), cache_put(head, std::get<2>(t));
  cache_put(head, book.sectors.size());
  for (const auto& [sb, e] : book.sectors) {
    WeightProbes wp;
    wp.q = e.q, wp.image = e.image;
    const std::string pb = encode_probes(wp, e.weighty);
    cache_put(head, sb), cache_put(head, pb.size());
    head += pb;
  }
  std::map<std::size_t, std::pair<std::vector<const CoopOpenE::value_type*>, std::vector<const GramCandidates::value_type*>>> by_s;
  for (const auto& t : open_e) by_s[std::get<2>(t)].first.push_back(&t);
  for (const auto& c : cands) by_s[std::get<2>(c.first)].second.push_back(&c);
  const std::string tmp = path + tmp_ext;
  {
    std::ofstream o(tmp, std::ios::binary | std::ios::trunc);
    std::string pre = "MQMGPAS1";
    cache_put(pre, head.size());
    o.write(pre.data(), static_cast<std::streamsize>(pre.size()));
    o.write(head.data(), static_cast<std::streamsize>(head.size()));
    std::uint64_t at = pre.size() + head.size();
    std::string index;
    cache_put(index, by_s.size());
    for (const auto& [sl, lists] : by_s) {
      std::string blk;
      cache_put(blk, lists.first.size());
      for (const auto* t : lists.first)
        cache_put(blk, static_cast<std::uint64_t>(std::get<0>(*t))), cache_put(blk, std::get<1>(*t)), cache_put(blk, std::get<3>(*t)), cache_put(blk, std::get<4>(*t));
      cache_put(blk, lists.second.size());
      for (const auto* c : lists.second) {
        const auto& t = c->first;
        const GramCandidate& gc = c->second;
        cache_put(blk, static_cast<std::uint64_t>(std::get<0>(t))), cache_put(blk, std::get<1>(t)), cache_put(blk, std::get<3>(t)), cache_put(blk, std::get<4>(t));
        cache_put(blk, gc.values.size());
        for (const auto& [key, v] : gc.values) cache_put(blk, static_cast<std::uint64_t>(key)), cache_put(blk, v);
        cache_put(blk, gc.open.size());
        for (const std::int64_t key : gc.open) cache_put(blk, static_cast<std::uint64_t>(key));
        cache_put(blk, gc.tall.size());
        for (const std::int64_t key : gc.tall) cache_put(blk, static_cast<std::uint64_t>(key));
      }
      o.write(blk.data(), static_cast<std::streamsize>(blk.size()));
      cache_put(index, sl), cache_put(index, at), cache_put(index, blk.size());
      at += blk.size();
    }
    o.write(index.data(), static_cast<std::streamsize>(index.size()));
    std::string tail;
    cache_put(tail, at);
    tail += "MQMGPASE";
    o.write(tail.data(), static_cast<std::streamsize>(tail.size()));
    o.flush();
    if (!o) throw std::runtime_error("gram: writing " + tmp + " failed");
  }
  if (std::rename(tmp.c_str(), path.c_str()) != 0) throw std::runtime_error("gram: cannot rename " + tmp);
}
// the head of a pass file: its open triples, its book (into `book`), its index (landed sector -> offset, bytes)
void coop_read_pass_head(const std::string& path, std::size_t k, const modp::Fp& f, CoopOpenT& open_t, GramProbeBook& book,
                         std::map<std::size_t, std::pair<std::uint64_t, std::uint64_t>>& index) {
  std::ifstream in(path, std::ios::binary);
  if (!in) throw std::runtime_error("gram: cannot read " + path);
  std::string pre(16, '\0');
  in.read(pre.data(), 16);
  if (!in || pre.compare(0, 8, "MQMGPAS1") != 0) throw std::runtime_error("gram: not a pass file: " + path);
  std::size_t at = 8;
  std::string head(cache_get(pre, at), '\0');
  in.read(head.data(), static_cast<std::streamsize>(head.size()));
  if (!in) throw std::runtime_error("gram: a truncated pass file: " + path);
  at = 0;
  const std::uint64_t fk = cache_get(head, at), fp = cache_get(head, at), fi = cache_get(head, at);
  if (fk != k || fp != f.p || fi != f.i) throw std::runtime_error("gram: the pass file " + path + " is of another prime");
  open_t.clear();
  for (std::size_t n = cache_get(head, at); n--;) {
    const int b = static_cast<int>(cache_get(head, at));
    const std::size_t pi = cache_get(head, at), sl = cache_get(head, at);
    open_t.emplace(b, pi, sl);
  }
  for (std::size_t n = cache_get(head, at); n--;) {
    const std::size_t sb = cache_get(head, at), len = cache_get(head, at);
    WeightProbes wp;
    bool weighty = false;
    if (at + len > head.size() || !decode_probes(head.substr(at, len), wp, weighty)) throw std::runtime_error("gram: a pass file's probes");
    at += len;
    book.sectors[sb] = GramProbeBook::Entry{wp.q, wp.image, weighty};
  }
  in.seekg(-16, std::ios::end);
  std::string tail(16, '\0');
  in.read(tail.data(), 16);
  if (!in || tail.compare(8, 8, "MQMGPASE") != 0) throw std::runtime_error("gram: a pass file without its index: " + path);
  at = 0;
  const std::uint64_t ioff = cache_get(tail, at);
  const std::uint64_t end = static_cast<std::uint64_t>(in.tellg()) - 16;
  std::string idx(end - ioff, '\0');
  in.seekg(static_cast<std::streamoff>(ioff));
  in.read(idx.data(), static_cast<std::streamsize>(idx.size()));
  if (!in) throw std::runtime_error("gram: a pass file's index: " + path);
  at = 0;
  index.clear();
  for (std::size_t n = cache_get(idx, at); n--;) {
    const std::size_t sl = cache_get(idx, at);
    const std::uint64_t off = cache_get(idx, at), len = cache_get(idx, at);
    index[sl] = {off, len};
  }
}
// one landed sector's part: its open unit pairs and its candidates (the containers hold that sector alone)
void coop_load_pass_sector(const std::string& path, const std::map<std::size_t, std::pair<std::uint64_t, std::uint64_t>>& index, std::size_t sl,
                           CoopOpenE& open_e, GramCandidates& cands) {
  open_e.clear(), cands.clear();
  const auto it = index.find(sl);
  if (it == index.end()) return;
  std::ifstream in(path, std::ios::binary);
  std::string blk(it->second.second, '\0');
  in.seekg(static_cast<std::streamoff>(it->second.first));
  in.read(blk.data(), static_cast<std::streamsize>(blk.size()));
  if (!in) throw std::runtime_error("gram: a pass file's sector part: " + path);
  std::size_t at = 0;
  for (std::size_t n = cache_get(blk, at); n--;) {
    const int b = static_cast<int>(cache_get(blk, at));
    const std::size_t pi = cache_get(blk, at), sc = cache_get(blk, at), e = cache_get(blk, at);
    open_e.emplace(b, pi, sl, sc, e);
  }
  for (std::size_t n = cache_get(blk, at); n--;) {
    const int b = static_cast<int>(cache_get(blk, at));
    const std::size_t pi = cache_get(blk, at), sc = cache_get(blk, at), e = cache_get(blk, at);
    GramCandidate gc;
    gc.values.resize(cache_get(blk, at));
    for (auto& [key, v] : gc.values) key = static_cast<std::int64_t>(cache_get(blk, at)), v = cache_get(blk, at);
    gc.open.resize(cache_get(blk, at));
    for (std::int64_t& key : gc.open) key = static_cast<std::int64_t>(cache_get(blk, at));
    gc.tall.resize(cache_get(blk, at));
    for (std::int64_t& key : gc.tall) key = static_cast<std::int64_t>(cache_get(blk, at));
    cands.emplace(std::make_tuple(b, pi, sl, sc, e), std::move(gc));
  }
  if (at != blk.size()) throw std::runtime_error("gram: a pass file's sector part with trailing bytes: " + path);
}
// TEMP experiment (2026-10-09, the unit-based probes): `count` candidate monomials of sector s in the basis wf, sampled from
// the members' supports there (low-entropy and generic in turn) -- no member coefficient valued; cheapest arrangements first
std::vector<Monomial> sampled_candidates(const modp::Fp& f, const Plan& plan, const SectorReading& S, std::size_t s,
                                         const SlotWeights& sw, const std::vector<char>& wf, std::uint64_t seed, std::size_t count) {
  const SectorBasis& B = *S.bases[s];
  const SectorLayout& lay = B.layout();
  const int r = B.rank();
  std::vector<Monomial> out;
  if (r <= 0) return out;
  const SectorWeights SW = sector_weights(plan, lay, sw, wf);
  std::vector<std::unique_ptr<MonomialNetwork>> members;
  for (int j = 0; j < r; ++j) {
    std::vector<modp::Tensor> nodes = B.member_nodes(j);
    weight_network(f, nodes, lay.next_label, SW.winv, SW.by_dim);
    members.push_back(std::make_unique<MonomialNetwork>(f, plan, lay, nodes));
  }
  // priced as weight_probes prices them (the work of valuing any grid at a probe: its distinct tuples on the grid factor;
  // never past kGridPivotMaxArrangements), sampled as it samples (repeats 3 in 4, a small budget), 4 x `count` drawn and
  // the cheapest `count` kept
  int a = grid_factor(plan, lay);
  if (a < 0)
    for (std::size_t fi = 0; fi < plan.factors.size() && a < 0; ++fi)
      if (!lay.slots[fi].empty()) a = static_cast<int>(fi);
  if (a < 0) a = 0;
  modp::Rng rng(seed);
  std::set<Monomial> seen;
  std::vector<std::pair<double, Monomial>> pool;
  for (std::size_t att = 0; pool.size() < 4 * count && att < 256 * count + 1024; ++att) {
    Monomial q;
    if (!members[rng.below(static_cast<std::uint64_t>(r))]->sample_support(rng, q, 1 << 14, (att & 3) != 0)) continue;
    if (arrangements(q) > kGridPivotMaxArrangements || !seen.insert(q).second) continue;
    pool.emplace_back(grid_tuples(plan, a, q), std::move(q));
  }
  std::stable_sort(pool.begin(), pool.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
  for (std::size_t k = 0; k < pool.size() && out.size() < count; ++k) out.push_back(std::move(pool[k].second));
  return out;
}

// 2026-12-02, build n28: the probe search's echelon, in threads. The same decisions as modp::Echelon (a
// row is kept iff it is outside the span of the kept ones); the kept rows are held fully reduced (each 1 at its pivot,
// every other row 0 there), so a candidate's components on them are its entries at their pivots, read before any
// subtraction: v -= sum_b v[pivot_b] row_b is a lazy sum per entry, range by range of the entries on the pool, and the
// kept rows' updates by a new row run over the rows on the pool. modp::Echelon eliminates row after row on one thread,
// rank x columns Barrett products an offer: measured SU(4) L10 on 64 threads, the searches of sectors X:4,psi:4
// (rank 1,728) and X:7,psi:2 (2,110) ~15-20 s each on one core, 63 idle (stack samples in its inner loop).
// MQM_GRAM_ECHELON_SERIAL=1: on the caller.
struct SpanEchelon {
  const modp::Fp* f = nullptr;
  std::size_t cols = 0;
  int threads = 1;
  std::vector<std::vector<std::uint64_t>> rows;
  std::vector<std::size_t> pivots;
  template <class Work>
  void ranges(std::size_t n, double cost, Work&& work) const {
    static const bool serial = std::getenv("MQM_GRAM_ECHELON_SERIAL") != nullptr;
    // (build n29: on the pool from 1e5 steps, 2e6 in n28: at rank ~1,800 most offers stayed under it and the search of
    // sector Pi:1,X:5,psi:2 was still one thread's, stack sample of the n28 profile at SU(4) L10)
    if (serial || threads < 2 || n < 32 || cost < 1e5) {
      work(std::size_t{0}, n);
      return;
    }
    const std::size_t chunks = std::min<std::size_t>(n / 16, 2 * static_cast<std::size_t>(threads));
    exact::parallel_for(chunks, threads, [&](std::size_t c) { work(n * c / chunks, n * (c + 1) / chunks); });
  }
  bool offer(std::vector<std::uint64_t> v) {
    const modp::Fp& F = *f;
    std::vector<std::pair<std::size_t, std::uint64_t>> coef;  // (kept row, minus the candidate's entry at its pivot)
    for (std::size_t b = 0; b < rows.size(); ++b)
      if (const std::uint64_t c = v[pivots[b]]) coef.emplace_back(b, F.p - c);
    if (!coef.empty()) {
      const std::size_t lazy = F.lazy_terms();
      ranges(cols, static_cast<double>(coef.size()) * static_cast<double>(cols), [&](std::size_t lo, std::size_t hi) {
        std::vector<unsigned __int128> acc(hi - lo);
        for (std::size_t i = lo; i < hi; ++i) acc[i - lo] = v[i];
        std::size_t terms = 1;
        for (const auto& [b, mc] : coef) {
          if (terms >= lazy) {
            for (auto& x : acc) x = F.reduce128(x);
            terms = 1;
          }
          const std::uint64_t* row = rows[b].data();
          for (std::size_t i = lo; i < hi; ++i) acc[i - lo] += static_cast<unsigned __int128>(mc) * row[i];
          ++terms;
        }
        for (std::size_t i = lo; i < hi; ++i) v[i] = F.reduce128(acc[i - lo]);
      });
    }
    std::size_t p0 = 0;
    while (p0 < cols && v[p0] == 0) ++p0;
    if (p0 == cols) return false;
    const std::uint64_t inv = F.inv(v[p0]);
    std::vector<std::uint32_t> support;
    for (std::size_t i = p0; i < cols; ++i)
      if (v[i]) v[i] = F.mul(v[i], inv), support.push_back(static_cast<std::uint32_t>(i));
    ranges(rows.size(), static_cast<double>(rows.size()) * static_cast<double>(support.size()), [&](std::size_t lo, std::size_t hi) {
      for (std::size_t b = lo; b < hi; ++b) {
        const std::uint64_t c = rows[b][p0];
        if (!c) continue;
        const std::uint64_t cs = n_mulmod_precomp_shoup(c, F.p);  // (build n29: a fixed multiplier, no Barrett step)
        std::uint64_t* row = rows[b].data();
        for (const std::uint32_t i : support) row[i] = F.sub(row[i], n_mulmod_shoup(c, v[i], cs, F.p));
      }
    });
    rows.push_back(std::move(v));
    pivots.push_back(p0);
    return true;
  }
};

// `start`: monomials offered first (a point sector's rows' monomial pivots in the real basis: independent on the members, so
// only the directions the rows' points read are searched, by the null combination's carriers at once).
WeightProbes weight_probes(const modp::Fp& f, const Plan& plan, const SectorReading& S, std::size_t s, const SlotWeights& sw,
                           const std::vector<char>& wf, const WeightMap* C, std::uint64_t seed,
                           const std::vector<Monomial>* start = nullptr, int threads = 1) {
  WeightProbes out;
  const SectorBasis& B = *S.bases[s];
  const SectorLayout& lay = B.layout();
  const int r = B.rank();
  const SectorWeights SW = sector_weights(plan, lay, sw, wf);
  std::vector<std::unique_ptr<MonomialNetwork>> members;
  for (int j = 0; j < r; ++j) {
    std::vector<modp::Tensor> nodes = B.member_nodes(j);
    weight_network(f, nodes, lay.next_label, SW.winv, SW.by_dim);
    members.push_back(std::make_unique<MonomialNetwork>(f, plan, lay, nodes));
  }
  const auto functional = [&](const Monomial& q, Monomial& img, std::uint64_t& sg, std::vector<std::uint64_t>& row) {
    row.assign(static_cast<std::size_t>(r), 0);
    sg = 0;
    if (C) sg = map_monomial(f, *C, q, img);
    for (int j = 0; j < r; ++j) {
      std::uint64_t v = members[static_cast<std::size_t>(j)]->coefficient(q);
      if (C) v = f.add(v, f.mul(sg, img == q ? v : members[static_cast<std::size_t>(j)]->coefficient(img)));
      row[static_cast<std::size_t>(j)] = v;
    }
  };
  modp::Rng rng(seed);
  SpanEchelon ech{&f, static_cast<std::size_t>(r), threads, {}, {}};  // (modp::Echelon before build n28)
  std::vector<std::vector<std::uint64_t>> rows;
  std::vector<Monomial> imgs;
  std::vector<std::uint64_t> signs;
  std::set<Monomial> tried;
  // Cheapest probes first, as the keys' probes (docs/KEYS.md "Probes"): candidates from the members' supports in batches,
  // offered in increasing grid cost (the distinct tuples of a monomial: the work of valuing any grid there; an image under
  // C adds its own), so every entry is valued at the cheapest independent functionals found.
  int a = grid_factor(plan, lay);
  if (a < 0)
    for (std::size_t fi = 0; fi < plan.factors.size() && a < 0; ++fi)
      if (!lay.slots[fi].empty()) a = static_cast<int>(fi);
  if (a < 0) a = 0;
  std::size_t barren = 0;
  const std::size_t batch = std::max<std::size_t>(32, 4 * static_cast<std::size_t>(r));
  // the members carrying the directions still missing (a null combination of the functionals found): a barren batch
  // samples their supports only, with generic monomials and larger budgets
  std::vector<int> carriers;
  // and the null vectors themselves (on the carriers): a candidate is new iff its functional is nonzero on one of them,
  // which needs the carriers' coefficients only (not all r members'), the full row computed for accepted candidates
  std::vector<std::vector<std::uint64_t>> nulls;  // per null vector: its entries at the carriers
  const auto missing = [&]() {
    carriers.clear(), nulls.clear();
    nmod_mat_t A, N;
    nmod_mat_init(A, static_cast<slong>(rows.size()), r, f.p);
    for (std::size_t i = 0; i < rows.size(); ++i)
      for (int j = 0; j < r; ++j) nmod_mat_entry(A, static_cast<slong>(i), j) = rows[i][static_cast<std::size_t>(j)];
    nmod_mat_init(N, r, r, f.p);
    const slong nn = nmod_mat_nullspace(N, A);
    for (int j = 0; j < r; ++j)
      for (slong c = 0; c < nn; ++c)
        if (nmod_mat_entry(N, j, c)) {
          carriers.push_back(j);
          break;
        }
    for (slong c = 0; c < nn; ++c) {
      std::vector<std::uint64_t> v;
      for (int j : carriers) v.push_back(nmod_mat_entry(N, j, c));
      nulls.push_back(std::move(v));
    }
    nmod_mat_clear(N), nmod_mat_clear(A);
  };
  // A sorted pool offered in cost order through the chunked parallel test (below); the accepted count.
  const auto offer_sorted = [&](std::vector<std::pair<double, Monomial>>& pool) {
    const std::size_t before = rows.size();
    std::sort(pool.begin(), pool.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
    // In chunks, each candidate's test valued in parallel (the carriers' coefficients against the null vectors, or with
    // no null space yet the whole row), then offered in cost order: an acceptance shrinks the null space, whose vectors stay
    // supported on the chunk's carriers, so the coefficients valued for them still decide. Threads split the MEMBERS (a
    // MonomialNetwork memoizes inside coefficient(): one thread per network), each valuing the chunk's candidates on its own.
    // Measured 2026-10-07: SU(3) L10 point sector 19 searched on one thread, 220-636 s, nearly all coefficient().
    static const std::size_t chunk_per_thread = std::getenv("MQM_GRAM_OFFER_CHUNK") ? std::strtoull(std::getenv("MQM_GRAM_OFFER_CHUNK"), nullptr, 10) : 16;  // per thread (measured 2026-10-08 SU(3) L10: 4 15.2 s, 16 14.7 s, 64 14.7 s of searches)
    const std::size_t chunk = std::max<std::size_t>(8, chunk_per_thread * static_cast<std::size_t>(std::max(1, threads)));
    for (std::size_t c0 = 0; c0 < pool.size() && static_cast<int>(rows.size()) < r; c0 += chunk) {
      const std::size_t c1 = std::min(pool.size(), c0 + chunk);
      const std::vector<int> carry = carriers;  // the chunk's carriers (empty: whole rows)
      std::vector<int> cols = carry;            // the members valued: the carriers, or all
      if (cols.empty())
        for (int j = 0; j < r; ++j) cols.push_back(j);
      std::vector<std::size_t> at_member(static_cast<std::size_t>(r), ~std::size_t{0});
      for (std::size_t i = 0; i < carry.size(); ++i) at_member[static_cast<std::size_t>(carry[i])] = i;
      std::vector<std::vector<std::uint64_t>> tv(c1 - c0, std::vector<std::uint64_t>(cols.size(), 0));  // [candidate][col]
      std::vector<Monomial> cimg(c1 - c0);
      std::vector<std::uint64_t> csg(c1 - c0, 0);
      if (C)
        for (std::size_t k = 0; k < c1 - c0; ++k) csg[k] = map_monomial(f, *C, pool[c0 + k].second, cimg[k]);
      exact::parallel_for(cols.size(), threads, [&](std::size_t i) {
        const MonomialNetwork& m = *members[static_cast<std::size_t>(cols[i])];
        for (std::size_t k = 0; k < c1 - c0; ++k) {
          std::uint64_t v = m.coefficient(pool[c0 + k].second);
          if (C) v = f.add(v, f.mul(csg[k], cimg[k] == pool[c0 + k].second ? v : m.coefficient(cimg[k])));  // C q = q: no second walk
          tv[k][i] = v;
        }
      });
      for (std::size_t k = 0; k < c1 - c0 && static_cast<int>(rows.size()) < r; ++k) {
        const Monomial& q = pool[c0 + k].second;
        std::vector<std::uint64_t> row;
        if (carry.empty()) {
          row = std::move(tv[k]);
        } else {
          // the current null vectors (over the current carriers, a subset of the chunk's) against the valued coefficients;
          // a carrier outside the chunk's (not expected) takes the whole row, which the echelon decides exactly
          bool known = true;
          for (const int j : carriers) known = known && at_member[static_cast<std::size_t>(j)] != ~std::size_t{0};
          bool hit = !known;
          // 2026-12-01: a sum longer than a wide prime's lazy_terms() is folded (reduced) on the way, where it
          // threw before (SU(4) L11 Gram: "a lazy sum longer than the wide prime allows")
          const std::size_t fold = f.wide() ? std::max<std::size_t>(1, f.lazy_terms() - 1) : ~std::size_t{0};
          for (const auto& nv : nulls) {
            if (hit) break;
            unsigned __int128 acc = 0;
            for (std::size_t i = 0, cnt = 0; i < carriers.size(); ++i) {
              acc += static_cast<unsigned __int128>(nv[i]) * tv[k][at_member[static_cast<std::size_t>(carriers[i])]];
              if (++cnt == fold) acc = f.reduce128(acc), cnt = 0;
            }
            if (f.reduce128(acc)) {
              hit = true;
              break;
            }
          }
          if (!hit) continue;
          row.assign(static_cast<std::size_t>(r), 0);  // its whole row, the members split over the threads
          exact::parallel_for(static_cast<std::size_t>(r), threads, [&](std::size_t j) {
            const MonomialNetwork& m = *members[j];
            std::uint64_t v = m.coefficient(q);
            if (C) v = f.add(v, f.mul(csg[k], cimg[k] == pool[c0 + k].second ? v : m.coefficient(cimg[k])));  // C q = q: no second walk
            row[j] = v;
          });
        }
        if (!ech.offer(row)) continue;
        out.q.push_back(q), rows.push_back(std::move(row)), imgs.push_back(cimg[k]), signs.push_back(csg[k]);
        if (!nulls.empty()) missing();  // the null space shrank
      }
    }
    return rows.size() - before;
  };
  const auto ts0 = std::chrono::steady_clock::now();
  if (start) {
    // the members' values at the start monomials are the rows' probe matrix (the inverse of the stored P^-1, rows in the
    // pivots' order): no coefficient summed again (measured SU(3) L10 sector 19: 583 pivots x 587 members). A pivot whose
    // C image is another monomial still sums the image's coefficients.
    std::vector<std::vector<std::uint64_t>> Pm;
    const PivotBasis& PBs = *S.pivots[s];
    const auto& inv = PBs.inverse();
    if (static_cast<int>(inv.size()) == r && &PBs.pivots() == start) {
      nmod_mat_t M;
      nmod_mat_init(M, r, r, f.p);
      for (int i = 0; i < r; ++i)
        for (int j = 0; j < r; ++j) nmod_mat_entry(M, i, j) = inv[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)];
      if (nmod_mat_inv(M, M)) {
        // P^-1 maps probe values to member coordinates: P[probe][member] = (P^-1)^-1
        Pm.assign(static_cast<std::size_t>(r), std::vector<std::uint64_t>(static_cast<std::size_t>(r), 0));
        for (int i = 0; i < r; ++i)
          for (int j = 0; j < r; ++j) Pm[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] = nmod_mat_entry(M, i, j);
      }
      nmod_mat_clear(M);
    }
    for (std::size_t k = 0; k < start->size(); ++k) {
      const Monomial& q = (*start)[k];
      if (static_cast<int>(rows.size()) >= r || !tried.insert(q).second) continue;
      Monomial img;
      std::uint64_t sg = 0;
      std::vector<std::uint64_t> row;
      if (C) sg = map_monomial(f, *C, q, img);
      if (!Pm.empty() && k < Pm.size() && (!C || img == q)) {
        const std::uint64_t scale = C ? f.add(1, sg) : 1;  // the functional coef_q + sg coef_Cq with Cq = q
        row = Pm[k];
        for (auto& x : row) x = f.mul(x, scale);
      } else {
        functional(q, img, sg, row);
      }
      if (!ech.offer(row)) continue;
      out.q.push_back(q), rows.push_back(std::move(row)), imgs.push_back(img), signs.push_back(sg);
    }
    barren = 1;  // the rest: the missing directions' carriers at once
  }
  if (std::getenv("MQM_GRAM_POINT_STATS"))  // profiling
    std::fprintf(stderr, "  probe search, sector %zu: start %zu monomials -> rank %zu of %d, %.3f s\n", s, start ? start->size() : 0, rows.size(), r, since(ts0));
  // the arrangement cap of a probe (a grid pivot keeps a pair per arrangement), raised 16x at most twice for a sector whose
  // search stalls under it: the candidates drawn past it are kept and offered first, cheapest first (measured 2026-10-09,
  // SU(2) L14 sector X^14, rank 8: under 2^20 arrangements the weight search stalled at rank 5 and the real one at 2 --
  // a 14-letter monomial stays under 2^20 only with three distinct components or fewer)
  double cap = kGridPivotMaxArrangements;
  std::vector<std::pair<double, Monomial>> over_cap;  // (arrangements, monomial) drawn past the cap
  for (int raise = 0;; ++raise) {
  while (static_cast<int>(rows.size()) < r && barren < (start ? 25u : 24u)) {
    std::vector<std::pair<double, Monomial>> pool;
    // (REFUTED 2026-10-07 22:40: the null space every round, draws from its carriers and per remaining rank -- SU(3) L10
    // searches 19 / 27 / 28 took 9.8 / 12.1 / 5.6 s against 3.2 / 6.0 / 4.3 s, sector 26's real search failed over)
    if (barren > 0) missing();
    const std::size_t nd = batch;
    // the round's draws: (member, stream) drawn in order, then sampled with the MEMBERS split over the threads (one thread
    // per network: MonomialNetwork memoizes), each draw from its own stream (measured 2026-10-07 SU(3) L10 sector 28:
    // the sequential sampling was ~9 of the search's 24 s)
    std::vector<int> dj(nd);
    std::vector<std::uint64_t> dseed(nd);
    for (std::size_t d = 0; d < nd; ++d) {
      dj[d] = barren > 0 && !carriers.empty() ? carriers[rng.below(carriers.size())] : static_cast<int>(rng.below(static_cast<std::uint64_t>(r)));
      dseed[d] = rng.next();
    }
    std::vector<std::vector<std::size_t>> by_member(static_cast<std::size_t>(r));
    for (std::size_t d = 0; d < nd; ++d) by_member[static_cast<std::size_t>(dj[d])].push_back(d);
    std::vector<std::size_t> busy;
    for (std::size_t j = 0; j < by_member.size(); ++j)
      if (!by_member[j].empty()) busy.push_back(j);
    std::vector<Monomial> got(nd);
    std::vector<char> found(nd, 0);
    exact::parallel_for(busy.size(), threads, [&](std::size_t i) {
      const std::size_t j = busy[i];
      for (const std::size_t d : by_member[j]) {
        modp::Rng lr(dseed[d]);
        const bool repeats = barren == 0 ? (d & 3) != 0 : (d & 3) == 0;
        found[d] = members[j]->sample_support(lr, got[d], barren == 0 ? 1 << 14 : 1 << 18, repeats) ? 1 : 0;
      }
    });
    for (std::size_t d = 0; d < nd; ++d) {
      ++out.searched;
      Monomial& q = got[d];
      if (!found[d] || !tried.insert(q).second) continue;
      // a grid pivot keeps a pair per arrangement: never a probe past the cap (as the keys' probes; raised below on a stall)
      const double arr = arrangements(q);
      if (arr > cap) {
        over_cap.emplace_back(arr, std::move(q));
        continue;
      }
      double cost = grid_tuples(plan, a, q);
      if (C) {
        Monomial img;
        map_monomial(f, *C, q, img);
        if (!(img == q)) cost += grid_tuples(plan, a, img);
      }
      pool.emplace_back(cost, std::move(q));
    }
    const std::size_t before = rows.size();
    const auto tr0 = std::chrono::steady_clock::now();
    offer_sorted(pool);
    if (std::getenv("MQM_GRAM_SEARCH_STATS"))  // profiling
      std::fprintf(stderr, "    search round, sector %zu: barren %zu, pool %zu, carriers %zu, accepted %zu -> rank %zu of %d, %.3f s\n", s, barren, pool.size(), carriers.size(), rows.size() - before, rows.size(), r, since(tr0));
    barren = rows.size() > before ? 0 : barren + 1;
  }
  if (static_cast<int>(rows.size()) >= r || raise >= 2) break;
  // stalled under the cap: raise it for this sector, the candidates already drawn past it first (cheapest first)
  const double old_cap = cap;
  cap *= 16;
  std::vector<std::pair<double, Monomial>> pool, keep;
  for (auto& [arr, q] : over_cap) {
    if (arr > cap) {
      keep.emplace_back(arr, std::move(q));
      continue;
    }
    double cost = grid_tuples(plan, a, q);
    if (C) {
      Monomial img;
      map_monomial(f, *C, q, img);
      if (!(img == q)) cost += grid_tuples(plan, a, img);
    }
    pool.emplace_back(cost, std::move(q));
  }
  over_cap = std::move(keep);
  const std::size_t before = rows.size(), offered = pool.size();
  offer_sorted(pool);
  std::fprintf(stderr, "gram: sector %zu probes stalled at rank %zu of %d under %.3g arrangements: cap raised to %.3g, %zu drawn candidates offered, rank %zu\n",
               s, before, r, old_cap, cap, offered, rows.size());
  barren = rows.size() > before ? 0 : 1;
  }
  if (static_cast<int>(rows.size()) < r)
    throw std::runtime_error("gram: weight probes reached rank " + std::to_string(rows.size()) + " of " + std::to_string(r) +
                             " in a sector (" + std::to_string(out.searched) + " draws, arrangement cap " + std::to_string(static_cast<long long>(cap)) + ")");
  // the images as extra probes (an image equal to its probe reuses it)
  out.image.assign(static_cast<std::size_t>(r), -1), out.image_sign.assign(static_cast<std::size_t>(r), 0);
  if (C)
    for (int i = 0; i < r; ++i) {
      std::int64_t at = -1;
      for (std::size_t k = 0; k < out.q.size() && at < 0; ++k)
        if (out.q[k] == imgs[static_cast<std::size_t>(i)]) at = static_cast<std::int64_t>(k);
      if (at < 0) at = static_cast<std::int64_t>(out.q.size()), out.q.push_back(imgs[static_cast<std::size_t>(i)]);
      out.image[static_cast<std::size_t>(i)] = at, out.image_sign[static_cast<std::size_t>(i)] = signs[static_cast<std::size_t>(i)];
    }
  // E^-1 (rows: functionals, columns: members)
  nmod_mat_t E;
  nmod_mat_init(E, r, r, f.p);
  for (int i = 0; i < r; ++i)
    for (int j = 0; j < r; ++j) nmod_mat_entry(E, i, j) = rows[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)];
  if (!nmod_mat_inv(E, E)) throw std::logic_error("gram: weight probes' matrix is singular");
  out.Einv.assign(static_cast<std::size_t>(r), std::vector<std::uint64_t>(static_cast<std::size_t>(r), 0));
  for (int j = 0; j < r; ++j)
    for (int i = 0; i < r; ++i) out.Einv[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)] = nmod_mat_entry(E, j, i);
  nmod_mat_clear(E);
  if (S.dual[s]) {
    std::vector<std::vector<std::uint64_t>> cols(static_cast<std::size_t>(r));  // the members at the rows' probes, in parallel
    exact::parallel_for(static_cast<std::size_t>(r), threads, [&](std::size_t j) { cols[j] = S.pivots[s]->values(lay, B.member_nodes(static_cast<int>(j))); });
    out.E_rows.assign(cols.empty() ? 0 : cols[0].size(), std::vector<std::uint64_t>(static_cast<std::size_t>(r), 0));
    for (std::size_t q = 0; q < out.E_rows.size(); ++q)
      for (int j = 0; j < r; ++j) out.E_rows[q][static_cast<std::size_t>(j)] = cols[static_cast<std::size_t>(j)][q];
  }
  return out;
}

// A probe set weight_probes found over another prime (GramProbeBook): its r probes q[0..r) with their images' places,
// its matrices rebuilt over f -- each probe's functional (coef_q + sign coef_Cq) on every member, E^-1, a dual sector's
// rows' probe values -- weight_probes' result without its search. Throws std::runtime_error when the probes are not
// independent modulo this prime (the caller searches afresh).
WeightProbes probe_matrices(const modp::Fp& f, const Plan& plan, const SectorReading& S, std::size_t s, const SlotWeights& sw,
                            const std::vector<char>& wf, const WeightMap* C, const std::vector<Monomial>& q,
                            const std::vector<std::int64_t>& image, int threads, bool lazy = false) {
  WeightProbes out;
  const SectorBasis& B = *S.bases[s];
  const SectorLayout& lay = B.layout();
  const int r = B.rank();
  if (static_cast<int>(image.size()) != r || static_cast<int>(q.size()) < r)
    throw std::runtime_error("gram: a recorded probe set does not fit its sector");
  const SectorWeights SW = sector_weights(plan, lay, sw, wf);
  out.q = q, out.image = image;
  out.image_sign.assign(static_cast<std::size_t>(r), 0);
  std::vector<Monomial> imgs(static_cast<std::size_t>(r));
  for (int i = 0; i < r; ++i) {
    if (!C) continue;
    out.image_sign[static_cast<std::size_t>(i)] = map_monomial(f, *C, q[static_cast<std::size_t>(i)], imgs[static_cast<std::size_t>(i)]);
    const std::int64_t at = image[static_cast<std::size_t>(i)];
    if (at < 0 || !(q[static_cast<std::size_t>(at)] == imgs[static_cast<std::size_t>(i)]))
      throw std::runtime_error("gram: a recorded probe's image moved");
  }
  const auto tpm0 = std::chrono::steady_clock::now();
  bool inverted = true;
  if (lazy && S.dual[s]) {  // E's rows valued on demand (gram_entries): only E_rows here
    out.lazy = true;
    if (C) out.imgs = imgs;
  } else {
    // rows[i][j]: functional i on member j, one thread per member network (MonomialNetwork memoizes)
    std::vector<std::vector<std::uint64_t>> rows(static_cast<std::size_t>(r), std::vector<std::uint64_t>(static_cast<std::size_t>(r), 0));
    exact::parallel_for(static_cast<std::size_t>(r), threads, [&](std::size_t j) {
      std::vector<modp::Tensor> nodes = B.member_nodes(static_cast<int>(j));
      weight_network(f, nodes, lay.next_label, SW.winv, SW.by_dim);
      const MonomialNetwork m(f, plan, lay, nodes);
      for (std::size_t i = 0; i < static_cast<std::size_t>(r); ++i) {
        std::uint64_t v = m.coefficient(q[i]);
        if (C) v = f.add(v, f.mul(out.image_sign[i], imgs[i] == q[i] ? v : m.coefficient(imgs[i])));
        rows[i][j] = v;
      }
    });
    nmod_mat_t E;
    nmod_mat_init(E, r, r, f.p);
    for (int i = 0; i < r; ++i)
      for (int j = 0; j < r; ++j) nmod_mat_entry(E, i, j) = rows[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)];
    inverted = nmod_mat_inv(E, E) != 0;
    if (inverted) {
      out.Einv.assign(static_cast<std::size_t>(r), std::vector<std::uint64_t>(static_cast<std::size_t>(r), 0));
      for (int j = 0; j < r; ++j)
        for (int i = 0; i < r; ++i) out.Einv[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)] = nmod_mat_entry(E, j, i);
    }
    nmod_mat_clear(E);
  }
  const double t_members = std::chrono::duration<double>(std::chrono::steady_clock::now() - tpm0).count();
  const auto tpm1 = std::chrono::steady_clock::now();
  if (!inverted) throw std::runtime_error("gram: a recorded probe set is singular modulo this prime");
  if (S.dual[s]) {
    std::vector<std::vector<std::uint64_t>> cols(static_cast<std::size_t>(r));  // the members at the rows' probes, in parallel
    exact::parallel_for(static_cast<std::size_t>(r), threads, [&](std::size_t j) { cols[j] = S.pivots[s]->values(lay, B.member_nodes(static_cast<int>(j))); });
    out.E_rows.assign(cols.empty() ? 0 : cols[0].size(), std::vector<std::uint64_t>(static_cast<std::size_t>(r), 0));
    for (std::size_t qq = 0; qq < out.E_rows.size(); ++qq)
      for (int j = 0; j < r; ++j) out.E_rows[qq][static_cast<std::size_t>(j)] = cols[static_cast<std::size_t>(j)][qq];
  }
  if (std::getenv("MQM_GRAM_EXACT_TIMES"))
    std::fprintf(stderr, "probe matrices: sector %zu rank %d, %zu probes: members at probes %.3f s, members at the rows' probes %.3f s (%s)\n", s, r, q.size(), t_members,
                 std::chrono::duration<double>(std::chrono::steady_clock::now() - tpm1).count(), S.dual[s] ? (S.pivots[s]->inverse().empty() ? "dual, no inverse" : "dual, inverse held") : "not dual");
  return out;
}

// ---- The Weyl group of a plan factor on its letter kinds' weight bases (docs/GRAM.md §4.6 B: old's equality patterns and
// count classes, generically). Per root alpha of the factor's census factors, n_alpha = exp(e) exp(-f) exp(e) of the
// complexified group, (e, f, h) an sl2 triple in the root spaces of alpha and -alpha of the DUAL action (the one slot legs
// carry, plan/slot_weights.h), as a matrix on every letter kind of the factor in its weight basis. Where each is monomial
// (weight vector w -> scale(w) weight vector perm(w)), every invariant tensor T' with slot legs has T'[perm t] = T'[t] prod_i
// scale(t_i), and so has every factor value (a contraction of invariant tensors, bra parts included: a polynomial invariant
// under the compact group is invariant under its complexification). Certified on the factor's metrics (and Gamma for a Spin
// factor) in the weight basis. The group is the closure of the n_alpha; each element is keyed by the signed permutation of
// the factor's Cartan coordinates it induces on the weights (elements inducing none are dropped).
using Matrix = SlotWeights::Matrix;
struct WeylAction {
  std::vector<std::vector<int>> perm;             // per kind (WeylGroup::kinds order), per weight vector: its image
  std::vector<std::vector<std::uint64_t>> scale;  // and the scalar
};
struct WeylGroup {
  bool ok = false;
  std::string why;                                   // why not (diagnostics)
  std::vector<int> kinds;                            // SlotWeights kind indices: the factor's letter kinds
  std::vector<std::size_t> coords;                   // the factor's Cartan coordinates
  std::map<std::vector<int>, WeylAction> by_signed;  // signed coordinate permutation (new i = +-old j: 2 j + [-]) -> an element
  std::size_t elements = 0;
};

Matrix mat_mul(const modp::Fp& f, const Matrix& A, const Matrix& B) {
  const std::size_t n = A.size(), k = B.size(), m = B.empty() ? 0 : B[0].size();
  Matrix C(n, std::vector<std::uint64_t>(m, 0));
  // 2026-12-01: sums longer than a wide prime's lazy_terms() folded on the way (they threw before)
  const std::size_t fold = f.wide() ? std::max<std::size_t>(1, f.lazy_terms() - 1) : ~std::size_t{0};
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < m; ++j) {
      unsigned __int128 acc = 0;
      for (std::size_t l = 0, cnt = 0; l < k; ++l) {
        acc += static_cast<unsigned __int128>(A[i][l]) * B[l][j];
        if (++cnt == fold) acc = f.reduce128(acc), cnt = 0;
      }
      C[i][j] = f.reduce128(acc);
    }
  return C;
}

// exp of a nilpotent matrix
Matrix mat_exp(const modp::Fp& f, const Matrix& E) {
  const std::size_t d = E.size();
  Matrix sum(d, std::vector<std::uint64_t>(d, 0));
  for (std::size_t i = 0; i < d; ++i) sum[i][i] = 1;
  Matrix term = sum;
  for (std::size_t k = 1; k <= d + 1; ++k) {
    term = mat_mul(f, term, E);
    const std::uint64_t ik = f.inv(f.from_int(static_cast<std::int64_t>(k)));
    bool zero = true;
    for (auto& row : term)
      for (auto& x : row)
        if ((x = f.mul(x, ik)) != 0) zero = false;
    if (zero) return sum;
    for (std::size_t i = 0; i < d; ++i)
      for (std::size_t j = 0; j < d; ++j) sum[i][j] = f.add(sum[i][j], term[i][j]);
  }
  throw std::logic_error("gram: a root vector that is not nilpotent");
}

WeylGroup weyl_group(const modp::Fp& f, const Plan& plan, const Casimirs& cas, const SlotWeights& sw, int fi) {
  WeylGroup G;
  std::set<int> ks;
  for (const PlanLetter& l : plan.letters)
    for (const auto& part : l.rep.parts)
      if (part.factor == fi && part.kind != group::RepKind::charge && part.kind != group::RepKind::commutant) ks.insert(sw.index(fi, part.kind));
  G.kinds.assign(ks.begin(), ks.end());
  const std::size_t nk = G.kinds.size();
  if (nk == 0) return G.why = "no letter kinds", G;
  std::set<std::size_t> cs;
  for (std::size_t k = 0; k < nk; ++k) {
    std::set<std::vector<std::uint64_t>> distinct;
    for (const auto& w : sw.kind(G.kinds[k]).weight) {
      if (!distinct.insert(w).second) return G.why = "a weight of multiplicity above 1", G;
      for (std::size_t c = 0; c < w.size(); ++c)
        if (w[c]) cs.insert(c);
    }
  }
  G.coords.assign(cs.begin(), cs.end());
  const std::size_t n = G.coords.size();
  if (n == 0 || n > 6) return G.why = "no or too many Cartan coordinates", G;
  // the generators n_alpha
  std::vector<WeylAction> gens;
  for (std::size_t c = 0; c < cas.census().size(); ++c) {
    if (cas.parent(c) != fi || !sw.covers(c)) continue;
    const SlotWeights::RootBasis& RB = sw.root_basis(c);
    if (RB.M.empty()) continue;
    const std::size_t nA = RB.M.size(), nb = RB.M[0].size();
    // per kind, each root basis element's dual action (-G^T) in the weight basis: Winv X W
    std::vector<std::vector<Matrix>> Y(nk, std::vector<Matrix>(nb));
    for (std::size_t k = 0; k < nk; ++k) {
      const SlotWeights::Kind& K = sw.kind(G.kinds[k]);
      const std::size_t d = K.W.size();
      const std::vector<exact::DenseMatrix> GE = cas.generators(c, K.kind);
      if (GE.size() != nA) return G.why = "generators and root basis of different sizes", G;
      std::vector<Matrix> D(nA, Matrix(d, std::vector<std::uint64_t>(d, 0)));
      for (std::size_t A = 0; A < nA; ++A)
        for (std::size_t y = 0; y < d; ++y)
          for (std::size_t x = 0; x < d; ++x) D[A][y][x] = f.neg(f.from_qi(GE[A].at(static_cast<int>(x), static_cast<int>(y))));
      for (std::size_t b = 0; b < nb; ++b) {
        Matrix X(d, std::vector<std::uint64_t>(d, 0));
        for (std::size_t A = 0; A < nA; ++A) {
          const std::uint64_t m = RB.M[A][b];
          if (!m)
            continue;
          for (std::size_t y = 0; y < d; ++y)
            for (std::size_t x = 0; x < d; ++x)
              if (D[A][y][x]) X[y][x] = f.add(X[y][x], f.mul(m, D[A][y][x]));
        }
        Y[k][b] = mat_mul(f, mat_mul(f, K.Winv, X), K.W);
      }
    }
    // each basis element's root: the weight shift of a nonzero off-diagonal entry (none: a Cartan element)
    std::vector<std::vector<std::uint64_t>> root(nb);
    std::vector<char> is_root(nb, 0);
    for (std::size_t b = 0; b < nb; ++b)
      for (std::size_t k = 0; k < nk && !is_root[b]; ++k) {
        const auto& W = sw.kind(G.kinds[k]).weight;
        const Matrix& M = Y[k][b];
        for (std::size_t y = 0; y < M.size() && !is_root[b]; ++y)
          for (std::size_t x = 0; x < M.size(); ++x)
            if (x != y && M[y][x]) {
              std::vector<std::uint64_t> r(W[y].size());
              for (std::size_t q = 0; q < r.size(); ++q) r[q] = f.sub(W[y][q], W[x][q]);
              root[b] = std::move(r), is_root[b] = 1;
              break;
            }
      }
    std::vector<char> used(nb, 0);
    for (std::size_t b = 0; b < nb; ++b) {
      if (!is_root[b] || used[b]) continue;
      std::size_t b2 = nb;
      for (std::size_t x = b + 1; x < nb && b2 == nb; ++x) {
        if (!is_root[x] || used[x]) continue;
        bool neg = true;
        for (std::size_t q = 0; q < root[b].size() && neg; ++q) neg = root[x][q] == f.neg(root[b][q]);
        if (neg) b2 = x;
      }
      if (b2 == nb) continue;
      used[b] = used[b2] = 1;
      // the sl2 normalization: h = [e, f] is diagonal; [h, e] = lambda e; f <- 2 f / lambda
      std::uint64_t lambda = 0;
      for (std::size_t k = 0; k < nk && !lambda; ++k) {
        const Matrix& E = Y[k][b];
        const Matrix EF = mat_mul(f, E, Y[k][b2]), FE = mat_mul(f, Y[k][b2], E);
        for (std::size_t y = 0; y < E.size() && !lambda; ++y)
          for (std::size_t x = 0; x < E.size() && !lambda; ++x)
            if (E[y][x]) lambda = f.sub(f.sub(EF[y][y], FE[y][y]), f.sub(EF[x][x], FE[x][x]));
      }
      if (!lambda) continue;
      const std::uint64_t sc = f.mul(f.from_int(2), f.inv(lambda));
      WeylAction act;
      bool mono = true;
      for (std::size_t k = 0; k < nk && mono; ++k) {
        Matrix mF = Y[k][b2];
        for (auto& row : mF)
          for (auto& x : row) x = f.neg(f.mul(x, sc));
        const Matrix eE = mat_exp(f, Y[k][b]);
        const Matrix N = mat_mul(f, mat_mul(f, eE, mat_exp(f, mF)), eE);
        const std::size_t d = N.size();
        std::vector<int> pm(d, -1);
        std::vector<std::uint64_t> sv(d, 0);
        std::vector<char> hit(d, 0);
        for (std::size_t x = 0; x < d && mono; ++x) {
          for (std::size_t y = 0; y < d; ++y)
            if (N[y][x]) {
              if (pm[x] >= 0) mono = false;
              pm[x] = static_cast<int>(y), sv[x] = N[y][x];
            }
          if (pm[x] < 0 || hit[static_cast<std::size_t>(pm[x])]) mono = false;
          else hit[static_cast<std::size_t>(pm[x])] = 1;
        }
        act.perm.push_back(std::move(pm)), act.scale.push_back(std::move(sv));
      }
      if (mono) gens.push_back(std::move(act));
    }
  }
  if (gens.empty()) return G.why = "no monomial root element", G;
  // certification: the metric of every kind (and Gamma of a Spin factor) in the weight basis; the opposite variance (the
  // inverse scalars) tried when the first fails
  struct Probe {
    modp::Tensor T;
    std::vector<int> legs;  // per leg: its kind (index into G.kinds)
  };
  std::vector<Probe> probes;
  const group::GroupFactor& gf = plan.factors[static_cast<std::size_t>(fi)];
  int kv = -1, ks2 = -1;
  for (std::size_t k = 0; k < nk; ++k) {
    const SlotWeights::Kind& K = sw.kind(G.kinds[k]);
    Probe pr;
    pr.T = modp::metric(f, gf, K.kind, {}, 0, 1);
    pr.legs = {static_cast<int>(k), static_cast<int>(k)};
    probes.push_back(std::move(pr));
    if (K.kind == group::RepKind::vector) kv = static_cast<int>(k);
    if (K.kind == group::RepKind::spinor) ks2 = static_cast<int>(k);
  }
  if (gf.type == group::GroupType::spin && kv >= 0 && ks2 >= 0) {
    Probe pr;
    pr.T = modp::gamma(f, gf.n, 0, 1, 2);
    pr.legs = {kv, ks2, ks2};
    probes.push_back(std::move(pr));
  }
  for (Probe& pr : probes)
    for (std::size_t x = 0; x < pr.legs.size(); ++x) transform_axis(f, pr.T, x, sw.kind(G.kinds[static_cast<std::size_t>(pr.legs[x])]).Winv, false);
  const auto invariant = [&](const WeylAction& h) {
    for (const Probe& pr : probes) {
      const std::size_t r = pr.T.dims.size();
      std::vector<std::size_t> idx(r, 0);
      for (std::size_t e = 0; e < pr.T.data.size(); ++e) {
        std::size_t rest = e;
        for (std::size_t x = r; x-- > 0;) idx[x] = rest % static_cast<std::size_t>(pr.T.dims[x]), rest /= static_cast<std::size_t>(pr.T.dims[x]);
        std::uint64_t s = pr.T.data[e];
        std::size_t img = 0;
        for (std::size_t x = 0; x < r; ++x) {
          const std::size_t k = static_cast<std::size_t>(pr.legs[x]);
          s = f.mul(s, h.scale[k][idx[x]]);
          img = img * static_cast<std::size_t>(pr.T.dims[x]) + static_cast<std::size_t>(h.perm[k][idx[x]]);
        }
        if (pr.T.data[img] != s) return false;
      }
    }
    return true;
  };
  bool ok = true;
  for (const WeylAction& h : gens) ok = ok && invariant(h);
  if (!ok) {
    for (WeylAction& h : gens)
      for (auto& sv : h.scale)
        for (auto& x : sv) x = f.inv(x);
    ok = true;
    for (const WeylAction& h : gens) ok = ok && invariant(h);
    if (!ok) return G.why = "not certified on the metric / Gamma", G;
  }
  // closure under composition from the identity
  const auto compose = [&](const WeylAction& h, const WeylAction& g) {  // h after g
    WeylAction c;
    c.perm.resize(nk), c.scale.resize(nk);
    for (std::size_t k = 0; k < nk; ++k) {
      const std::size_t d = g.perm[k].size();
      c.perm[k].resize(d), c.scale[k].resize(d);
      for (std::size_t w = 0; w < d; ++w) {
        const int m = g.perm[k][w];
        c.perm[k][w] = h.perm[k][static_cast<std::size_t>(m)];
        c.scale[k][w] = f.mul(g.scale[k][w], h.scale[k][static_cast<std::size_t>(m)]);
      }
    }
    return c;
  };
  // keyed by the weight permutation alone: the n_alpha carry arbitrary torus parts (the root vectors' normalizations), so
  // their products are infinitely many elements over each Weyl element; any one of them is a symmetry, and the first
  // found per Weyl element is kept (|W| elements)
  const auto key_of = [&](const WeylAction& h) {
    std::vector<std::uint64_t> key;
    for (std::size_t k = 0; k < nk; ++k)
      for (int x : h.perm[k]) key.push_back(static_cast<std::uint64_t>(x));
    return key;
  };
  WeylAction id;
  for (std::size_t k = 0; k < nk; ++k) {
    const std::size_t d = sw.kind(G.kinds[k]).weight.size();
    std::vector<int> pm(d);
    for (std::size_t w = 0; w < d; ++w) pm[w] = static_cast<int>(w);
    id.perm.push_back(std::move(pm)), id.scale.emplace_back(d, 1);
  }
  std::vector<WeylAction> elems{id};
  std::set<std::vector<std::uint64_t>> seen{key_of(id)};
  for (std::size_t i = 0; i < elems.size(); ++i) {
    const WeylAction cur = elems[i];
    for (const WeylAction& g : gens) {
      WeylAction c = compose(g, cur);
      if (seen.insert(key_of(c)).second) {
        elems.push_back(std::move(c));
        if (elems.size() > (std::size_t{1} << 15)) return G.why = "group above 2^15 elements", G;
      }
    }
  }
  G.elements = elems.size();
  // each element's signed coordinate permutation (new coordinate i = +- old coordinate j on every weight of every kind)
  for (const WeylAction& h : elems) {
    std::vector<int> key(n, -1);
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < n && key[i] < 0; ++j)
        for (int sg = 0; sg < 2 && key[i] < 0; ++sg) {
          bool match = true;
          for (std::size_t k = 0; k < nk && match; ++k) {
            const auto& W = sw.kind(G.kinds[k]).weight;
            for (std::size_t w = 0; w < W.size() && match; ++w) {
              const std::uint64_t src = W[w][G.coords[j]];
              if (W[static_cast<std::size_t>(h.perm[k][w])][G.coords[i]] != (sg ? f.neg(src) : src)) match = false;
            }
          }
          if (match) key[i] = static_cast<int>(2 * j) + sg;
        }
    if (std::find(key.begin(), key.end(), -1) == key.end()) G.by_signed.emplace(std::move(key), h);
  }
  G.ok = !G.by_signed.empty();
  if (!G.ok) G.why = "no element induces a signed coordinate permutation";
  return G;
}

std::atomic<std::uint64_t> g_calls{0};
double g_by_k[4] = {0, 0, 0, 0};  // profiling: vector time by contracted pairs (under stats_lock)
double g_walk = 0;  // profiling: open_entries time inside half vectors
std::atomic<long> g_closed_why[8];  // profiling: closed_value declines (0 no C, 1 no extremal, 2 real form, 3 C differs, 4 not pure, 5 filtered with open letters, 6 filtered weight), 7 accepted
std::atomic<long> g_landed[5];  // profiling: closed_landed declines (0 coordinates, 1 basis, 2 filtered, 3 no form), 4 accepted
std::atomic<long> g_pattern_values{0};  // profiling: pattern / orbit memo values computed (every thread)
std::atomic<long> g_kg_tables{0}, g_kg_elems{0}, g_kg_codes{0}, g_kg_memo_miss{0}, g_kg_shared_miss{0}, g_kg_clears{0};  // profiling: factor a tables built, their entries, their distinct codes

// The Gram's measured paths (2026-10-07: each exact on every cell; defaults by the stage matrix): on unless the environment
// sets the switch to "0" (measurements), numbers as given unless set
bool gram_on(const char* name) {
  const char* v = std::getenv(name);
  return !v || std::string(v) != "0";
}
double gram_number(const char* name, double def) {
  const char* v = std::getenv(name);
  return v ? std::atof(v) : def;
}
std::int64_t g_n_by_k[4] = {0, 0, 0, 0}, g_e_by_k[4] = {0, 0, 0, 0};


}  // namespace

std::vector<GramValues> gram_entries(const modp::Fp& f, const model::Model& model, const model::ExpandedModel& ex,
                                     const Plan& plan, const Casimirs& cas, const SectorReading& S,
                                     const std::vector<GramBlock>& blocks, int threads, GramStats* stats,
                                     const std::string& cache_dir, GramProbeBook* book,
                                     const std::set<std::tuple<int, std::size_t, std::size_t>>* only,
                                     const std::set<std::tuple<int, std::size_t, std::size_t, std::size_t, std::size_t>>* only_entries,
                                     const GramCandidates* cands) {
  GramStats st;
  heap_tune();  // (build n45)
  // the per-item cache's identity of this plan without its level, and each sector's label (cache_dir)
  std::string cache_ident;
  std::vector<std::string> label_of(S.bases.size());
  for (const auto& [label, si] : S.index) label_of[si] = label;
  for (std::size_t si = 0; si < label_of.size(); ++si)
    if (label_of[si].empty()) label_of[si] = "sector " + std::to_string(si);  // no keys: never probed (a stable name only)
  if (!cache_dir.empty()) {
    const std::vector<std::byte> pp = encode(plan);
    cache_ident = plan.model_name + '|' + plan.state + '|' + (plan.mode == SymmetryMode::old ? "old" : "all");
    for (const char* sec : {"factors", "restrictions", "letters", "symmetries"}) cache_ident += '|' + get_section(pp, sec, "gram");
    // the entries and the probes' matrices (Einv, E_rows) are values modulo f.p, over its square root of -1 f.i (the
    // conjugate field's pass has the same p and must not read the first pass's values)
    cache_ident += "|p" + std::to_string(f.p) + "i" + std::to_string(f.i);
  }
  const auto t0 = std::chrono::steady_clock::now();
  const std::uint64_t call = ++g_calls;  // the thread caches' generation
  const modp::Fp fc = modp::conjugate(f);
  const std::size_t NL = plan.letters.size();

  // ---- factor libraries and projectors (shared by every block and content of one key)
  std::map<std::string, std::unique_ptr<FactorLib>> libs;
  std::map<std::string, std::shared_ptr<OpenProjector>> projectors;
  std::map<std::string, std::shared_ptr<OpenCoordinates>> coordinates;
  std::map<std::string, std::uint32_t> coordinate_ids;  // stable ids (thread caches key columns by them)
  // the weight bases (docs/GRAM.md §4.5 F): f's (the probes', the kets', every content slot) and the conjugate field's (the
  // bras' open slots: the bra side of the weight coordinates; the same Cartan generators)
  if (blocks.empty()) return {};
  const SlotWeights& sw = blocks[0].units->context().weights();
  double t_wc = 0, t_ff = 0, t_op = 0, t_oc = 0;  // profiling
  const auto twc0 = std::chrono::steady_clock::now();
  const auto weights_c = std::make_unique<SlotWeights>(fc, plan, cas, 0x77656967687473ull);
  t_wc = since(twc0);
  // per plan factor: whether a landed sector may read it in the weight basis (docs/GRAM.md §4.5 F). Not where the twisted
  // symmetry acts by a matrix diagonal on the planner's real components: there its C-even probes are single monomials and
  // a C-adapted part is a filter, while in the weight basis it pairs w with -w (every probe would need its image).
  // Diagnosis: MQM_GRAM_BASIS=weight|real forces every landed sector's choice.
  std::vector<char> wf(plan.factors.size(), 1);
  const PlanSymmetry* twisted = twisted_symmetry(plan);
  std::vector<LetterAction> twisted_act;
  if (twisted) {
    twisted_act = twisted_actions(plan, *twisted);
    if (diagonal(twisted_act))
      for (std::size_t l = 0; l < twisted_act.size() && l < plan.letters.size(); ++l)
        for (std::size_t k = 0; k < twisted_act[l].parts.size(); ++k)
          if (twisted_act[l].parts[k]) wf[static_cast<std::size_t>(plan.letters[l].rep.parts[k].factor)] = 0;
  }
  const char* basis_env = std::getenv("MQM_GRAM_BASIS");
  const int forced_basis = !basis_env ? -1 : std::string(basis_env) == "weight" ? 1 : std::string(basis_env) == "real" ? 0 : -1;
  // per block, per content, per plan factor: its library (null: the factor has no slots in that content's units)
  std::vector<std::vector<std::map<int, FactorLib*>>> lib_of(blocks.size());
  for (std::size_t b = 0; b < blocks.size(); ++b) {
    const GramBlock& B = blocks[b];
    const bool real_form = B.units->real_form();
    lib_of[b].resize(B.contents.size());
    for (std::size_t c = 0; c < B.contents.size(); ++c) {
      const UnitBasis& u = *B.contents[c];
      for (std::size_t k = 0; k < u.factors.size(); ++k) {
        const int fi = u.factors[k];
        std::unique_ptr<FactorLib>& slot = libs[u.factor_keys[k]];
        if (!slot) {
          auto L = std::make_unique<FactorLib>();
          L->factor = fi;
          for (const OpenLetter& ol : B.R.letters)
            if (ol.part.factor == fi) L->letters.push_back(ol);
          L->content.assign(u.counts.begin(), u.counts.begin() + static_cast<std::ptrdiff_t>(NL));
          OpenContent Rf;
          Rf.letters = L->letters;
          L->aug = augmented_plan(plan, Rf);
          std::vector<int> counts = L->content;
          for (const OpenLetter& ol : L->letters) counts.push_back(ol.count);
          L->lay = sector_layout(L->aug, counts);
          for (const auto& pos : L->lay.positions)
            if (static_cast<std::size_t>(pos.letter) < NL) ++L->n_content;
            else L->open_letter.push_back(pos.letter - static_cast<int>(NL));
          L->part_of_letter.assign(NL, -1), L->part_div.assign(NL, 1), L->part_dim.assign(NL, 1);
          for (std::size_t l = 0; l < NL; ++l) {
            const auto& parts = plan.letters[l].rep.parts;
            const std::vector<int> dims = letter_dims(plan, static_cast<int>(l));
            for (std::size_t q = 0; q < parts.size(); ++q)
              if (parts[q].factor == fi) {
                int d = 1;
                for (std::size_t r = q + 1; r < dims.size(); ++r) d *= dims[r];
                L->part_of_letter[l] = static_cast<int>(q), L->part_div[l] = d, L->part_dim[l] = dims[q];
              }
          }
          L->real_form = real_form;
          for (std::size_t cc = 0; cc < cas.census().size(); ++cc)
            if (cas.parent(cc) == fi && !B.lambda.dynkin[cc].empty())
              L->dim_lambda *= group::irrep_dimension(cas.census()[cc], B.lambda.dynkin[cc]);
          if (!L->letters.empty()) {
            // the units' functional of lambda on these open letters: its support is one weight space at lambda's extremal weight
            const auto tff0 = std::chrono::steady_clock::now();
            const FactorFunctional& ff = B.units->context().functional(fi, L->letters, B.lambda, false);
            t_ff += since(tff0);
            if (!ff.support.empty()) {
              std::size_t slot = 0;
              for (const auto& comps : ff.support[0])
                for (int c : comps) L->extremal |= OpenCoordinates::Key(static_cast<unsigned>(c)) << (5 * slot++);
              L->has_extremal = true;
            }
            std::string pk = std::to_string(fi) + (real_form ? "r" : "c");
            for (const OpenLetter& ol : L->letters)
              pk += "|" + std::to_string(static_cast<int>(ol.part.kind)) + (ol.fermion ? "f" : "b") + std::to_string(ol.count) + ol.part.charge.str();
            for (std::size_t cc = 0; cc < cas.census().size(); ++cc)
              if (cas.parent(cc) == fi) {
                for (int v : B.lambda.dynkin[cc]) pk += ' ' + std::to_string(v);
                for (const auto& q : B.lambda.charge[cc]) pk += " q" + q.str();
              }
            // The pairing in weight coordinates (the identity's too: D pairs weight w with -w) unless a separating operator is
            // a Pfaffian (no root-basis form: its rows per weight space cost 1-2.5 s per projector on Spin(8) at deformed L6,
            // against 0.09 s for P's real columns): then the open slots stay real and P's Krylov columns pair them, and only
            // then is P built (measured 2026-10-07: P built beside the coordinates was 0.021 of SU(2) L7's 0.099 s Gram)
            std::shared_ptr<OpenCoordinates>& C = coordinates[pk];
            const auto toc0 = std::chrono::steady_clock::now();
            if (!C) {
              try {
                C = std::make_shared<OpenCoordinates>(f, fc, plan, cas, B.units->context().weights(), *weights_c, fi, L->letters, B.lambda, real_form);
              } catch (const std::invalid_argument&) {  // past the coordinates' limits: P's real columns
                C.reset();
              }
            }
            t_oc += since(toc0);
            L->weights = C && !C->pfaffian();
            if (L->weights) {
              L->C = C;
              L->cid = coordinate_ids.emplace(pk, static_cast<std::uint32_t>(coordinate_ids.size())).first->second;
            } else {
              std::shared_ptr<OpenProjector>& P = projectors[pk];
              const auto top0 = std::chrono::steady_clock::now();
              if (!P) P = std::make_shared<OpenProjector>(f, plan, cas, fi, L->letters, B.lambda, real_form);
              t_op += since(top0);
              L->P = P;
            }
          }
          slot = std::move(L);
        }
        FactorLib& L = *slot;
        for (std::size_t r = 0; r < u.members.size(); ++r) {
          const std::uint32_t idx = u.parts_of[r][k];
          if (L.seeds.size() <= idx) L.seeds.resize(idx + 1, 0), L.seeded.resize(idx + 1, 0);
          L.seeds[idx] = u.members[r][k];
          L.seeded[idx] = 1;
        }
        lib_of[b][c][fi] = &L;
      }
    }
  }
  const auto t_lib = since(t0);  // setup timers (MQM_GRAM_PHASES)
  // The parts' nodes in both bases (docs/GRAM.md §4.5 F): real as drawn; weight with content slots in f's basis (both
  // sides: the probes' basis), open slots in f's (kets) or the conjugate field's (bras; real for a Krylov pairing), internal
  // edges in their kind's basis over the side's field. Then each library with open letters counts a half vector's open
  // entries in both bases (part 0, kets, up to 16 nonzero samples at random content components): their ratio decides the
  // bases of the landed sectors it meets.
  std::vector<FactorLib*> lib_list;
  for (auto& [key, L] : libs) lib_list.push_back(L.get());
  exact::parallel_for(lib_list.size(), threads, [&](std::size_t li) {
    FactorLib* L = lib_list[li];
    std::map<int, const SlotWeights::Matrix*> winv[2], winv_open[2];
    std::map<int, const SlotWeights::Kind*> by_dim[2];
    for (std::size_t p = 0; p < L->lay.positions.size(); ++p) {
      const auto& pos = L->lay.positions[p];
      const auto& parts = L->aug.letters[static_cast<std::size_t>(pos.letter)].rep.parts;
      const bool open = p >= L->n_content;
      for (std::size_t k = 0; k < parts.size(); ++k) {
        if (parts[k].factor != L->factor) continue;
        for (int side = 0; side < 2; ++side) {
          const SlotWeights& w = side ? *weights_c : sw;
          const SlotWeights::Kind& K = w.kind(w.index(L->factor, parts[k].kind));
          by_dim[side].emplace(static_cast<int>(K.W.size()), &K);
          if (open && L->P && !L->weights) continue;  // a Krylov pairing: the open slots stay real
          const SlotWeights& slot_w = (side && open) ? *weights_c : sw;
          winv[side][pos.labels[k]] = &slot_w.kind(slot_w.index(L->factor, parts[k].kind)).Winv;
          if (open) winv_open[side][pos.labels[k]] = winv[side][pos.labels[k]];
        }
      }
    }
    // the mixed network only where the open slots pair in weight coordinates (a library with open letters and C)
    const bool mixed = !L->letters.empty() && L->weights;
    // a part no member names keeps the index order with a copy of a named part's seed (never read)
    for (std::size_t idx = 0; idx < L->seeds.size(); ++idx)
      if (!L->seeded[idx])
        for (std::size_t j = 0; j < L->seeds.size(); ++j)
          if (L->seeded[j]) {
            L->seeds[idx] = L->seeds[j];
            break;
          }
    for (std::size_t idx = 0; idx < L->seeds.size(); ++idx)
      for (int side = 0; side < 2; ++side) {
        const modp::Fp& g = side ? fc : f;
        std::vector<modp::Tensor> nodes;
        int label = L->lay.next_label;
        if (!draw_part(g, L->aug, L->lay, L->factor, true, L->seeds[idx], label, nodes)) {
          // TEMP diagnosis (local/d6-excited): which library has no member
          std::string what = "factor " + std::to_string(L->factor) + " content";
          for (int c : L->content) what += " " + std::to_string(c);
          what += " open";
          for (const OpenLetter& ol : L->letters)
            what += " " + std::to_string(static_cast<int>(ol.part.kind)) + (ol.fermion ? "f" : "b") + std::to_string(ol.count);
          what += " seed#" + std::to_string(idx) + "=" + std::to_string(L->seeds[idx]) + " of " + std::to_string(L->seeds.size()) + " slots";
          for (const auto& s : L->lay.slots[static_cast<std::size_t>(L->factor)]) what += " " + std::to_string(static_cast<int>(s.kind));
          throw std::logic_error("gram: a units part does not draw (" + what + ")");
        }
        L->nodes[0][side].push_back(nodes);
        if (mixed) {
          std::vector<modp::Tensor> m = nodes;
          weight_network(g, m, L->lay.next_label, winv_open[side], by_dim[side]);
          L->nodes[2][side].push_back(std::move(m));
        }
        weight_network(g, nodes, L->lay.next_label, winv[side], by_dim[side]);
        L->nodes[1][side].push_back(std::move(nodes));
      }
    if (L->letters.empty() || L->seeds.empty()) return;
    std::vector<int> fr;
    for (std::size_t k = 0; k < L->open_letter.size(); ++k) fr.push_back(static_cast<int>(L->n_content + k));
    std::vector<MonomialNetwork::OpenPiece> pc;
    std::vector<int> cc(L->lay.positions.size(), 0);
    double sum[2] = {0, 0};
    int nz[2] = {0, 0};
    for (int b = 0; b < 2; ++b) {
      const MonomialNetwork net(f, L->aug, L->lay, L->nodes[b][0][0], std::size_t{1} << 24, true);
      modp::Rng rng(0x726174696f0000ull ^ static_cast<std::uint64_t>(L->seeds[0]));
      for (int draw = 0; draw < 256 && nz[b] < 16; ++draw) {
        for (std::size_t p = 0; p < L->n_content; ++p) {
          int size = 1;
          for (int d : letter_dims(L->aug, L->lay.positions[p].letter)) size *= d;
          cc[p] = static_cast<int>(rng.below(static_cast<std::uint64_t>(size)));
        }
        if (!net.open_entries(cc, fr, pc)) continue;
        double e = 1;
        for (const auto& op : pc) e *= static_cast<double>(op.weights.size());
        sum[b] += e, ++nz[b];
      }
    }
    if (nz[0] && nz[1]) L->ratio = (sum[0] / nz[0]) / std::max(1.0, sum[1] / nz[1]);
  });
  // a library's networks in a basis, built when a landed sector first reads it there (in parallel over the libraries)
  const auto ensure_nets = [&](const std::vector<std::pair<FactorLib*, int>>& need) {
    exact::parallel_for(need.size(), threads, [&](std::size_t k) {
      FactorLib* L = need[k].first;
      const int b = need[k].second;
      for (int side = 0; side < 2; ++side)
        for (const auto& nodes : L->nodes[b][side])
          L->nets[b][side].push_back(std::make_unique<MonomialNetwork>(side ? fc : f, L->aug, L->lay, nodes, std::size_t{1} << 24, true));
    });
  };
  st.projectors = static_cast<std::int64_t>(projectors.size());

  const auto t_nodes = since(t0);
  // ---- tasks: per block, content pair i <= j and Moyal term (the bra's letters daggered, in layout order)
  // MQM_GRAM_SKIP_GROWTH2=N (from the SU(2) runs' engine; build n55): a content pair in which a content has 4 #X + 2 #Pi >= N (the
  // doubled growth of its diagonal entry, as MQM_VALLEY counts it) gets no task, so every entry in that content's rows and
  // columns stays absent: the block with those rows and columns zero, i.e. a principal submatrix, a relaxation. The
  // layout (blocks, units, pairs) is unchanged. With N = 20 no task lands in a sector of growth >= 10 (X^10, ...).
  static const int skip_growth = static_cast<int>(gram_number("MQM_GRAM_SKIP_GROWTH2", 0));
  std::int64_t pairs_skipped = 0, pairs_kept = 0;
  const auto skipped_pair = [&](const GramBlock& B, std::size_t i, std::size_t j) {
    if (skip_growth <= 0) return false;
    const auto growth = [&](std::size_t c) {
      int g = 0;
      for (std::size_t l = 0; l < NL; ++l)
        g += plan.letters[l].name == "X" ? 4 * B.contents[c]->counts[l] : plan.letters[l].name == "Pi" ? 2 * B.contents[c]->counts[l] : 0;
      return g;
    };
    return growth(i) >= skip_growth || growth(j) >= skip_growth;
  };
  std::vector<Task> tasks;
  for (std::size_t b = 0; b < blocks.size(); ++b) {
    const GramBlock& B = blocks[b];
    const std::size_t nc = B.contents.size();
    for (std::size_t i = 0; i < nc; ++i)
      for (std::size_t j = i; j < nc; ++j) {
        const std::vector<int> ci(B.contents[i]->counts.begin(), B.contents[i]->counts.begin() + static_cast<std::ptrdiff_t>(NL));
        const std::vector<int> cj(B.contents[j]->counts.begin(), B.contents[j]->counts.begin() + static_cast<std::ptrdiff_t>(NL));
        if (skipped_pair(B, i, j)) {
          ++pairs_skipped;
          continue;
        }
        ++pairs_kept;
        std::vector<int> bra, ket;  // letters in layout order (the bra's daggered)
        std::uint64_t bra_sign = 1;
        int fermions = 0;
        for (std::size_t l = 0; l < NL; ++l)
          for (int k = 0; k < ci[l]; ++k) {
            const PlanLetter& pl = plan.letters[l];
            bra.push_back(pl.conjugate >= 0 ? pl.conjugate : static_cast<int>(l));
            if (pl.conjugate < 0 && pl.dagger_sign < 0) bra_sign = f.neg(bra_sign);
            if (pl.fermion) ++fermions;
          }
        if ((fermions * (fermions - 1) / 2) % 2) bra_sign = f.neg(bra_sign);
        for (std::size_t l = 0; l < NL; ++l)
          for (int k = 0; k < cj[l]; ++k) ket.push_back(static_cast<int>(l));
        for (CrossPairs& cp : cross_pairs(f, model, ex, plan, bra, ket)) {
          std::vector<char> bra_used(bra.size(), 0), ket_used(ket.size(), 0);
          for (const auto& [x, y] : cp.pairs) bra_used[static_cast<std::size_t>(x)] = 1, ket_used[static_cast<std::size_t>(y)] = 1;
          // the remaining letters, written order: the bra's then the ket's
          std::vector<int> written;  // letters
          std::vector<std::pair<int, int>> origin;  // (side, position)
          for (std::size_t x = 0; x < bra.size(); ++x)
            if (!bra_used[x]) written.push_back(bra[x]), origin.emplace_back(0, static_cast<int>(x));
          for (std::size_t y = 0; y < ket.size(); ++y)
            if (!ket_used[y]) written.push_back(ket[y]), origin.emplace_back(1, static_cast<int>(y));
          std::vector<int> counts(NL, 0);
          for (int l : written) ++counts[static_cast<std::size_t>(l)];
          const auto it = S.index.find(sector_label(plan, counts));
          if (it == S.index.end()) continue;
          const SectorLayout& lay = S.bases[it->second]->layout();
          // the k-th written occurrence of letter l takes l's k-th position; the fermions' permutation sign
          std::vector<std::vector<int>> pos_of(NL);
          for (std::size_t p = 0; p < lay.positions.size(); ++p) pos_of[static_cast<std::size_t>(lay.positions[p].letter)].push_back(static_cast<int>(p));
          std::vector<int> taken(NL, 0), landed(written.size());
          for (std::size_t w = 0; w < written.size(); ++w)
            landed[w] = pos_of[static_cast<std::size_t>(written[w])][static_cast<std::size_t>(taken[static_cast<std::size_t>(written[w])]++)];
          int inversions = 0;
          for (std::size_t x = 0; x < written.size(); ++x) {
            if (!plan.letters[static_cast<std::size_t>(written[x])].fermion) continue;
            for (std::size_t y = x + 1; y < written.size(); ++y)
              if (plan.letters[static_cast<std::size_t>(written[y])].fermion && landed[x] > landed[y]) ++inversions;
          }
          Task t;
          t.block = static_cast<int>(b), t.i = static_cast<int>(i), t.j = static_cast<int>(j), t.sector = it->second;
          t.coef = f.mul(f.mul(f.from_qi(cp.coefficient), bra_sign), (inversions & 1) ? f.neg(1) : 1);
          t.bra_to.assign(bra.size(), -1), t.ket_to.assign(ket.size(), -1);
          for (std::size_t w = 0; w < written.size(); ++w)
            (origin[w].first ? t.ket_to : t.bra_to)[static_cast<std::size_t>(origin[w].second)] = landed[w];
          t.pairs = cp.pairs;
          for (auto& per : cp.forms)
            for (auto& fm : per) t.form_store.push_back(std::move(fm));
          tasks.push_back(std::move(t));
        }
      }
  }
  if (skip_growth > 0)
    std::fprintf(stderr, "gram: MQM_GRAM_SKIP_GROWTH2=%d: %lld content pairs without tasks (a content of growth 4 #X + 2 #Pi >= %d), %lld kept, %zu tasks\n",
                 skip_growth, static_cast<long long>(pairs_skipped), skip_growth, static_cast<long long>(pairs_kept), tasks.size());
  // forms by factor and pair (pointers into each task's store, set once the store is final)
  for (Task& t : tasks) {
    std::size_t at = 0;
    // form_store holds every pair's forms in pair order; regroup per factor (a pair without a form on a factor: null)
    std::vector<std::vector<const CrossPairs::Form*>> per_pair(t.pairs.size());
    // cross_pairs gives each pair the forms of all its letters' parts: count them per pair from the letters
    for (std::size_t q = 0; q < t.pairs.size(); ++q) {
      const Task& tt = t;
      (void)tt;
      const BlockUnits* bu = blocks[static_cast<std::size_t>(t.block)].units;
      (void)bu;
      const UnitBasis& ui = *blocks[static_cast<std::size_t>(t.block)].contents[static_cast<std::size_t>(t.i)];
      // the bra letter's number of parts
      int letter = -1, seen = 0;
      for (std::size_t l = 0; l < NL && letter < 0; ++l)
        for (int k = 0; k < ui.counts[l]; ++k, ++seen)
          if (seen == t.pairs[q].first) letter = static_cast<int>(l);
      const std::size_t parts = plan.letters[static_cast<std::size_t>(letter)].rep.parts.size();
      for (std::size_t k = 0; k < parts; ++k) per_pair[q].push_back(&t.form_store[at++]);
    }
    for (std::size_t q = 0; q < t.pairs.size(); ++q)
      for (const CrossPairs::Form* fm : per_pair[q]) {
        auto& v = t.forms[fm->factor];
        if (v.size() < t.pairs.size()) v.resize(t.pairs.size(), nullptr);
        v[q] = &fm->form;
      }
  }
  // per task and plan factor: the contracted positions with a part there and their forms' images, the free positions,
  // and the half vectors' cache domains (the bra's library and contracted positions; the ket's library, contracted
  // positions and the pairs' letters, which fix the forms): blocks of one factor key share them
  std::map<std::string, int> domains;
  const auto intern = [&](const std::string& k) { return domains.emplace(k, static_cast<int>(domains.size())).first->second; };
  // (plan factor, bra part kind, ket part kind) -> a bracket's real form between two such slots: the invariant pairing a
  // landed pair of slots is closed with (closed values with two landed slots, switch MQM_GRAM_LANDED)
  std::map<std::tuple<int, std::string, std::string>, std::pair<modp::Tensor, modp::Tensor>> landed_forms;  // (real, weight); parts by kind and charge
  for (Task& t : tasks) {
    const auto& li = lib_of[static_cast<std::size_t>(t.block)][static_cast<std::size_t>(t.i)];
    const auto& lj = lib_of[static_cast<std::size_t>(t.block)][static_cast<std::size_t>(t.j)];
    std::set<int> fs;
    for (const auto& [fi, L] : li) fs.insert(fi);
    for (const auto& [fi, L] : lj) fs.insert(fi);
    for (int fi : fs) {
      Task::Factor tf;
      tf.Li = li.count(fi) ? li.at(fi) : nullptr;
      tf.Lj = lj.count(fi) ? lj.at(fi) : nullptr;
      std::string xk = "x" + std::to_string(reinterpret_cast<std::uintptr_t>(tf.Li)) + ":";
      std::string zk = "z" + std::to_string(reinterpret_cast<std::uintptr_t>(tf.Lj)) + ":";
      if (tf.Li && tf.Lj) {
        for (std::size_t q = 0; q < t.pairs.size(); ++q) {
          const auto [x, y] = t.pairs[q];
          const int lx = tf.Li->lay.positions[static_cast<std::size_t>(x)].letter;
          const int ly = tf.Lj->lay.positions[static_cast<std::size_t>(y)].letter;
          if (tf.Li->part_of_letter[static_cast<std::size_t>(lx)] < 0) continue;
          const auto fit = t.forms.find(fi);
          const modp::Tensor* fm0 = fit != t.forms.end() && q < fit->second.size() ? fit->second[q] : nullptr;
          if (!fm0) throw std::logic_error("gram: a contracted pair without a form on a factor its letters have a part on");
          // the form between the two contracted slots in both bases: real as given; weight omega' = W_bra^T omega W_ket
          // (f's weight basis on both slots). The weight one current (cur = 1), the real one in the _alt fields
          const auto& px = plan.letters[static_cast<std::size_t>(lx)].rep.parts[static_cast<std::size_t>(tf.Li->part_of_letter[static_cast<std::size_t>(lx)])];
          const auto& py = plan.letters[static_cast<std::size_t>(ly)].rep.parts[static_cast<std::size_t>(tf.Lj->part_of_letter[static_cast<std::size_t>(ly)])];
          t.wforms.push_back(*fm0);
          const modp::Tensor* form_real = &t.wforms.back();
          t.wforms.push_back(*fm0);
          transform_axis(f, t.wforms.back(), 0, sw.kind(sw.index(fi, px.kind)).W, true);
          transform_axis(f, t.wforms.back(), 1, sw.kind(sw.index(fi, py.kind)).W, true);
          const modp::Tensor* form_weight = &t.wforms.back();
          landed_forms.emplace(std::make_tuple(fi, std::to_string(static_cast<int>(px.kind)) + "|" + px.charge.str(), std::to_string(static_cast<int>(py.kind)) + "|" + py.charge.str()), std::make_pair(*form_real, *form_weight));
          tf.con_bra.push_back(x), tf.con_ket.push_back(y);
          for (int b = 1; b >= 0; --b) {
            const modp::Tensor* fm = b ? form_weight : form_real;
            (b ? tf.form_nodes : tf.form_nodes_alt).push_back(fm);
            std::vector<std::vector<std::pair<int, std::uint64_t>>> img(static_cast<std::size_t>(fm->dims[1]));
            for (int bv = 0; bv < fm->dims[0]; ++bv)
              for (int cv = 0; cv < fm->dims[1]; ++cv)
                if (const std::uint64_t w = fm->data[static_cast<std::size_t>(bv) * static_cast<std::size_t>(fm->dims[1]) + static_cast<std::size_t>(cv)])
                  img[static_cast<std::size_t>(cv)].emplace_back(bv, w);
            bool& delta = b ? tf.delta : tf.delta_alt;
            std::set<int> targets;
            for (const auto& im : img)
              if (im.size() > 1 || (im.size() == 1 && !targets.insert(im[0].first).second)) delta = false;
            std::vector<std::vector<std::pair<int, std::uint64_t>>> inv(static_cast<std::size_t>(fm->dims[0]));
            for (std::size_t cv = 0; cv < img.size(); ++cv)
              for (const auto& [bv, w] : img[cv]) inv[static_cast<std::size_t>(bv)].emplace_back(static_cast<int>(cv), w);
            (b ? tf.inv_images : tf.inv_images_alt).push_back(std::move(inv));
            (b ? tf.images : tf.images_alt).push_back(std::move(img));
          }
          xk += std::to_string(x) + ",";
          zk += std::to_string(y) + "/" + std::to_string(lx) + "/" + std::to_string(ly) + ",";
        }
      }
      if (tf.Li)
        for (std::size_t p = 0; p < tf.Li->n_content; ++p)
          if (t.bra_to[p] >= 0 && tf.Li->part_of_letter[static_cast<std::size_t>(tf.Li->lay.positions[p].letter)] >= 0)
            tf.fix_bra.emplace_back(static_cast<int>(p), t.bra_to[p]);
      if (tf.Lj)
        for (std::size_t p = 0; p < tf.Lj->n_content; ++p)
          if (t.ket_to[p] >= 0 && tf.Lj->part_of_letter[static_cast<std::size_t>(tf.Lj->lay.positions[p].letter)] >= 0)
            tf.fix_ket.emplace_back(static_cast<int>(p), t.ket_to[p]);
      if (tf.fix_bra.size() > 25 || tf.fix_ket.size() > 25 || (tf.Li && open_slots(*tf.Li) + tf.con_bra.size() > 25))
        throw std::logic_error("gram: more than 25 positions in a packed key");
      tf.ket_drives = tf.fix_ket.size() >= tf.fix_bra.size();
      if (!tf.con_bra.empty() && tf.fix_bra.size() + tf.con_bra.size() > 25) throw std::logic_error("gram: more than 25 positions in a packed key");
      if (!tf.con_ket.empty() && tf.fix_ket.size() + tf.con_ket.size() > 25) throw std::logic_error("gram: more than 25 positions in a packed key");
      tf.xdom = intern(xk), tf.zdom = intern(zk);
      t.factors.emplace(fi, std::move(tf));
    }
  }
  const auto t_tasks = since(t0);
  // ---- the Gram units (docs/GRAM.md §4.5 A): every block's units in the adapted bases of the unit symmetries fixing it
  // (UnitBasis::sectors), split before anything is valued. A row that is a multiple c of one unit's image under the
  // sector's involutions (1 + s J) / 2 is valued as that unit where J maps it to +- itself, else as the unit with J's sign
  // imposed on the components of the one factor J acts on (a filter on that factor's part: J is diagonal on its real
  // components, which that factor keeps in every landed sector). Pairs of different sectors are zero (the state is
  // invariant) and never valued; an entry is scaled by conj(c_a) c_b (real where an antiunitary fixes the rows). A block
  // whose rows are not such multiples keeps its units unsplit (GramStats::blocks_unsplit).
  struct GUnit {
    int sector = 0, row = 0;
    std::vector<int> part;  // per plan factor: (part index << 2) | filter (0 none, 1 sign +1, 2 sign -1); -1: no part
    std::uint64_t scale = 1, scale_conj = 1;
  };
  std::vector<std::vector<std::vector<GUnit>>> gunits(blocks.size());
  std::vector<GramValues> out(blocks.size());
  for (std::size_t b = 0; b < blocks.size(); ++b) {
    const GramBlock& B = blocks[b];
    const UnitsContext& ctx = B.units->context();
    const std::size_t nc = B.contents.size();
    std::vector<std::vector<GUnit>> per(nc);
    std::map<std::string, int> sec_index;
    bool split = true;
    std::string why;  // the reason a block stays unsplit (MQM_GRAM_SPLIT_DEBUG)
    for (std::size_t c = 0; c < nc && split; ++c) {
      const UnitBasis& u = *B.contents[c];
      for (const auto& sec : u.sectors) {
        if (!split) break;
        const auto [sit, added] = sec_index.emplace(sec.label, static_cast<int>(out[b].sectors.size()));
        if (added) {
          GramValues::Sector gs;
          gs.label = sec.label, gs.real = sec.real;
          out[b].sectors.push_back(std::move(gs));
        }
        for (std::size_t k = 0; k < sec.rows.size() && split; ++k) {
          const int i = k < sec.unit.size() ? sec.unit[k] : -1;
          const auto sc = i >= 0 ? conj_small(f, sec.scale[k]) : std::nullopt;
          if (!sc) {
            split = false;
            why = i < 0 ? "a row is a combination of units" : "a row's scale is no small Gaussian integer";
            break;
          }
          GUnit g;
          g.sector = sit->second, g.row = static_cast<int>(k), g.scale = sec.scale[k], g.scale_conj = *sc;
          g.part.assign(plan.factors.size(), -1);
          for (std::size_t q = 0; q < u.factors.size(); ++q)
            g.part[static_cast<std::size_t>(u.factors[q])] = static_cast<int>(u.parts_of[static_cast<std::size_t>(i)][q]) << 2;
          int filters = 0;
          for (const auto& [si, sign] : sec.signs) {
            const UnitSymmetry& J = ctx.symmetries[static_cast<std::size_t>(si)];
            const UnitAction* A = nullptr;
            for (const UnitAction& a : u.actions)
              if (a.name == J.name) A = &a;
            bool mixes = !A;
            for (std::size_t j2 = 0; A && j2 < A->matrix.size(); ++j2)
              if (j2 != static_cast<std::size_t>(i) && A->matrix[static_cast<std::size_t>(i)][j2]) mixes = true;
            if (!mixes) continue;  // J u_i = +- u_i: the row is the unit itself
            // the one factor J acts on, diagonal on its real components, without open letters of the block
            int fJ = -1;
            bool ok = A && !J.antilinear;
            std::string bad;
            for (std::size_t l = 0; l < NL && l < J.letters.size() && ok; ++l)
              for (std::size_t q = 0; q < J.letters[l].parts.size() && ok; ++q) {
                const auto& M = J.letters[l].parts[q];
                if (!M) continue;
                const int fac = plan.letters[l].rep.parts[q].factor;
                if (fJ >= 0 && fJ != fac) ok = false, bad = "acts on two factors";
                fJ = fac;
                for (int x = 0; x < M->rows && ok; ++x)
                  for (int y = 0; y < M->cols && ok; ++y)
                    if (x != y && !M->at(x, y).is_zero()) ok = false, bad = "not diagonal on letter " + std::to_string(l) + " part " + std::to_string(q);
              }
            // its open letters on that factor: each fixed by J, diagonal (their eigenvalues join the filter)
            const auto* oact = B.units->open_action(static_cast<std::size_t>(si));
            std::vector<std::vector<std::uint64_t>> open_eta;  // per open letter of the factor (R's order there)
            for (std::size_t o = 0; o < B.R.letters.size() && ok; ++o) {
              if (B.R.letters[o].part.factor != fJ) continue;
              if (!oact || o >= oact->size() || (*oact)[o].first != o) {
                ok = false, bad = "moves an open letter of its factor";
                break;
              }
              const SlotWeights::Matrix& X = (*oact)[o].second;
              std::vector<std::uint64_t> e(X.size(), 1);
              for (std::size_t x = 0; x < X.size() && ok; ++x) {
                for (std::size_t y = 0; y < X[x].size() && ok; ++y)
                  if (x != y && X[x][y]) ok = false, bad = "not diagonal on an open letter of its factor";
                e[x] = X[x][x];
              }
              open_eta.push_back(std::move(e));
            }
            const auto lit = fJ >= 0 ? lib_of[b][c].find(fJ) : lib_of[b][c].end();
            if (!ok || fJ < 0 || wf[static_cast<std::size_t>(fJ)] || ++filters > 1 || lit == lib_of[b][c].end()) {
              split = false;
              why = !A ? "no action of " + J.name : J.antilinear ? J.name + " antilinear" : !ok ? J.name + ": " + bad
                  : fJ < 0 ? J.name + " acts on no factor" : wf[static_cast<std::size_t>(fJ)] ? J.name + "'s factor may take the weight basis"
                  : filters > 1 ? "two filters" : "no library on " + J.name + "'s factor";
              break;
            }
            // the unit's coefficients carry the content's letter coefficients s: the filter keeps J's sign sign / s
            std::uint64_t s = 1;
            for (std::size_t l = 0; l < NL && l < J.letters.size(); ++l)
              for (int n = 0; n < u.counts[l]; ++n) s = f.mul(s, f.from_qi(J.letters[l].coefficient));
            const std::uint64_t t = f.mul(sign > 0 ? 1 : f.neg(1), f.inv(s));
            FactorLib& L = *lit->second;
            // the library's table: content letters by J's letter matrices, its open letters (NL + k) by the block's
            std::vector<std::vector<std::uint64_t>> eta(L.aug.letters.size());
            for (std::size_t l = 0; l < NL; ++l) {
              const int q = L.part_of_letter[l];
              if (q < 0) continue;
              std::vector<std::uint64_t> e(static_cast<std::size_t>(L.part_dim[l]), 1);
              if (l < J.letters.size() && static_cast<std::size_t>(q) < J.letters[l].parts.size() && J.letters[l].parts[static_cast<std::size_t>(q)])
                for (std::size_t v = 0; v < e.size(); ++v) e[v] = f.from_qi(J.letters[l].parts[static_cast<std::size_t>(q)]->at(static_cast<int>(v), static_cast<int>(v)));
              eta[l] = std::move(e);
            }
            for (std::size_t k = 0; k < open_eta.size() && NL + k < eta.size(); ++k) eta[NL + k] = open_eta[k];
            if ((t != 1 && t != f.neg(1)) || (L.eta_sym >= 0 && (L.eta_sym != si || L.eta != eta))) {
              split = false;
              why = t != 1 && t != f.neg(1) ? "a filter sign not +-1" : "two different filters on one library";
              break;
            }
            L.eta_sym = si, L.eta = std::move(eta);
            g.part[static_cast<std::size_t>(fJ)] |= t == 1 ? 1 : 2;
          }
          if (split) per[c].push_back(std::move(g));
        }
      }
    }
    if (!split) {  // one sector of every unit
      ++st.blocks_unsplit;
      if (std::getenv("MQM_GRAM_SPLIT_DEBUG")) {
        std::string ol;
        for (const OpenLetter& o : B.R.letters)
          ol += " [factor " + std::to_string(o.part.factor) + " kind " + std::to_string(static_cast<int>(o.part.kind)) + (o.fermion ? " f" : " b") + " x" + std::to_string(o.count) + "]";
        std::fprintf(stderr, "gram: block %zu unsplit: %s; open letters%s; units per content", b, why.c_str(), ol.c_str());
        for (const UnitBasis* u : B.contents) std::fprintf(stderr, " %zu", u->members.size());
        std::fprintf(stderr, "\n");
      }
      out[b].split = false;
      out[b].sectors.assign(1, GramValues::Sector{});
      for (std::size_t c = 0; c < nc; ++c) {
        const UnitBasis& u = *B.contents[c];
        per[c].clear();
        for (std::size_t r = 0; r < u.members.size(); ++r) {
          GUnit g;
          g.row = static_cast<int>(r);
          g.part.assign(plan.factors.size(), -1);
          for (std::size_t q = 0; q < u.factors.size(); ++q)
            g.part[static_cast<std::size_t>(u.factors[q])] = static_cast<int>(u.parts_of[r][q]) << 2;
          per[c].push_back(std::move(g));
        }
      }
    }
    for (auto& gs : out[b].sectors) gs.rows.assign(nc, 0);
    for (std::size_t c = 0; c < nc; ++c)
      for (const GUnit& g : per[c]) ++out[b].sectors[static_cast<std::size_t>(g.sector)].rows[c];
    for (auto& gs : out[b].sectors)
      for (std::size_t i = 0; i < nc; ++i)
        for (std::size_t j = i; j < nc; ++j) {
          GramValues::Pair p;
          p.i = static_cast<int>(i), p.j = static_cast<int>(j);
          p.entries.resize(static_cast<std::size_t>(gs.rows[i]) * static_cast<std::size_t>(gs.rows[j]));
          gs.pairs.push_back(std::move(p));
        }
    gunits[b] = std::move(per);
  }
  const auto pair_index = [&](int b, int i, int j) {
    const int nc = static_cast<int>(blocks[static_cast<std::size_t>(b)].contents.size());
    return static_cast<std::size_t>(i * nc - i * (i - 1) / 2 + (j - i));
  };
  // The per-item cache (cache_dir) of the entries: per block and content pair, every sector of its units' bases with its
  // rows and its entries' key vectors as (key sector label, index in the sector) -- the keys and the units are seeded by
  // their labels, so a pair valued at level L - 1 is the same at L. A pair read here is not valued (its tasks dropped).
  std::vector<std::vector<std::string>> pair_path(blocks.size());
  std::vector<std::vector<std::uint64_t>> pair_h(blocks.size());  // each pair's identity hash (the sector cache's key)
  std::set<std::pair<int, std::size_t>> pair_cached;
  if (!cache_dir.empty()) {
    for (std::size_t b = 0; b < blocks.size(); ++b) {
      const GramBlock& B = blocks[b];
      const std::size_t nc = B.contents.size();
      pair_path[b].assign(nc * (nc + 1) / 2, std::string());
      pair_h[b].assign(nc * (nc + 1) / 2, 0);
      const std::string bkey = cache_ident + "|grampair|" + block_ident(B);
      std::vector<std::string> cid(nc);
      for (std::size_t c = 0; c < nc; ++c) cid[c] = content_ident(*B.contents[c]);
      for (std::size_t i = 0; i < nc; ++i)
        for (std::size_t j = i; j < nc; ++j) {
          const std::size_t pi = pair_index(static_cast<int>(b), static_cast<int>(i), static_cast<int>(j));
          std::uint64_t h = 1469598103934665603ull;
          for (const char x : bkey + '|' + cid[i] + '|' + cid[j]) h = (h ^ static_cast<unsigned char>(x)) * 1099511628211ull;
          char hex[17];
          std::snprintf(hex, sizeof hex, "%016llx", static_cast<unsigned long long>(h));
          pair_h[b][pi] = h;
          // a pair MQM_GRAM_SKIP_GROWTH2 leaves without tasks is neither read from the pair cache (a full run's entries
          // would meet zeros at the later primes) nor written to it (its empty entries would pass for the pair's values)
          if (skipped_pair(B, i, j)) continue;
          pair_path[b][pi] = cache_dir + "/grampair_" + hex + ".bin";
          std::ifstream fin(pair_path[b][pi], std::ios::binary);
          if (!fin) continue;
          const std::string s((std::istreambuf_iterator<char>(fin)), std::istreambuf_iterator<char>());
          // 2026-11-30: MQMGPAI2 only, each label with its sector's key basis hash (sector_basis_hash),
          // checked against this run's bases: the entries are coordinates on the sectors' keys, and the pair's own key
          // (block, contents) does not see a sector re-keyed by another read method (MQMGPAI1 entries are recomputed)
          if (s.compare(0, 8, "MQMGPAI2") != 0) continue;
          std::size_t at = 8;
          bool ok = true;
          std::vector<std::int64_t> label_offset(cache_get(s, at), -1);
          for (std::int64_t& o : label_offset) {
            const std::size_t n = cache_get(s, at);
            const auto it = S.index.find(s.substr(at, n));
            at += n;
            const std::uint64_t bh = cache_get(s, at);
            if (it == S.index.end() || sector_basis_hash(S, label_of, it->second) != bh) ok = false;
            else o = S.offset[it->second];
          }
          const std::size_t nsec = cache_get(s, at);
          if (!ok || nsec != out[b].sectors.size()) continue;
          std::vector<std::vector<std::vector<std::pair<std::int64_t, std::uint64_t>>>> got(nsec);
          for (std::size_t g = 0; g < nsec && ok; ++g) {
            const std::size_t nl = cache_get(s, at);
            const std::string label = s.substr(at, nl);
            at += nl;
            const auto& gs = out[b].sectors[g];
            const std::int64_t ri = static_cast<std::int64_t>(cache_get(s, at)), rj = static_cast<std::int64_t>(cache_get(s, at));
            if (label != gs.label || ri != gs.rows[i] || rj != gs.rows[j]) {
              ok = false;
              break;
            }
            got[g].resize(cache_get(s, at));
            if (got[g].size() != gs.pairs[pi].entries.size()) {
              ok = false;
              break;
            }
            for (auto& kv : got[g]) {
              kv.resize(cache_get(s, at));
              for (auto& [k, v] : kv) {
                const std::size_t lid = cache_get(s, at);
                k = label_offset[lid] + static_cast<std::int64_t>(cache_get(s, at));
                v = cache_get(s, at);
              }
            }
          }
          if (!ok || at != s.size()) continue;
          for (std::size_t g = 0; g < nsec; ++g) out[b].sectors[g].pairs[pi].entries = std::move(got[g]);
          pair_cached.emplace(static_cast<int>(b), pi);
          pair_path[b][pi].clear();  // nothing to write back
        }
    }
    st.pairs_cached = static_cast<std::int64_t>(pair_cached.size());
  }
  // per block and content pair i <= j (pair_index order): the Gram unit pairs valued, within one sector (r <= s when
  // i == j); per block and content: the units' parts per plan factor
  std::vector<std::vector<std::vector<std::pair<std::uint32_t, std::uint32_t>>>> gpairs(blocks.size());
  std::vector<std::vector<std::pair<int, int>>> pair_ij(blocks.size());  // per block, pair index: (i, j)
  std::vector<std::vector<std::vector<std::vector<int>>>> part_on(blocks.size());
  for (std::size_t b = 0; b < blocks.size(); ++b) {
    const std::size_t nc = blocks[b].contents.size();
    for (std::size_t c = 0; c < nc; ++c) {
      std::vector<std::vector<int>> per;
      for (const GUnit& g : gunits[b][c]) per.push_back(g.part);
      part_on[b].push_back(std::move(per));
    }
    for (std::size_t i = 0; i < nc; ++i)
      for (std::size_t j = i; j < nc; ++j) {
        std::vector<std::pair<std::uint32_t, std::uint32_t>> gp;
        const auto& gi = gunits[b][i];
        const auto& gj = gunits[b][j];
        for (std::size_t r = 0; r < gi.size(); ++r)
          for (std::size_t s2 = i == j ? r : 0; s2 < gj.size(); ++s2)
            if (gi[r].sector == gj[s2].sector) gp.emplace_back(static_cast<std::uint32_t>(r), static_cast<std::uint32_t>(s2));
        st.pairs += static_cast<std::int64_t>(gp.size());
        const std::int64_t mi = static_cast<std::int64_t>(blocks[b].contents[i]->members.size());
        const std::int64_t mj = static_cast<std::int64_t>(blocks[b].contents[j]->members.size());
        st.pairs_unsplit += i == j ? mi * (mi + 1) / 2 : mi * mj;
        gpairs[b].push_back(std::move(gp));
        pair_ij[b].emplace_back(static_cast<int>(i), static_cast<int>(j));
      }
  }
  st.tasks = static_cast<std::int64_t>(tasks.size());
  st.seconds_setup = since(t0);
  if (std::getenv("MQM_GRAM_PHASES"))
    std::fprintf(stderr, "setup detail: conjugate weights %.3f s, functionals %.3f s, projectors %.3f s, coordinates %.3f s\n", t_wc, t_ff, t_op, t_oc);
  if (std::getenv("MQM_GRAM_PHASES"))
    std::fprintf(stderr, "setup: libraries and projectors %.3f s, nodes and ratios %.3f s, tasks %.3f s, units %.3f s\n", t_lib, t_nodes - t_lib, t_tasks - t_nodes, st.seconds_setup - t_tasks);

  // A filtered library's involution J in the weight basis (MQM_GRAM_GAUGE_FULL: a landed sector may then read the
  // kept-real factor in the weight basis, its filtered parts as (x(c) + t J x(Jc)) / 2): M_w = Winv diag(eta) W per letter,
  // content slots in f's weights on both sides, open slots in the side's (as the library's nodes)
  for (auto& [key, Lp] : libs) {
    FactorLib& L = *Lp;
    if (L.eta_sym < 0) continue;
    bool mono = true;
    for (int side = 0; side < 2 && mono; ++side) {
      L.jw_img[side].assign(L.aug.letters.size(), {}), L.jw_sign[side].assign(L.aug.letters.size(), {});
      for (std::size_t l = 0; l < L.aug.letters.size() && mono; ++l) {
        // the letter's part on this factor (open letters too: part_of_letter covers the plan letters only)
        int q = -1;
        const auto& lparts = L.aug.letters[l].rep.parts;
        for (std::size_t k2 = 0; k2 < lparts.size(); ++k2)
          if (lparts[k2].factor == L.factor) q = static_cast<int>(k2);
        if (q < 0 || l >= L.eta.size() || L.eta[l].empty()) continue;
        const auto& pt = L.aug.letters[l].rep.parts[static_cast<std::size_t>(q)];
        const SlotWeights& w = (side && l >= NL) ? *weights_c : sw;
        const SlotWeights::Kind& K = w.kind(w.index(L.factor, pt.kind));
        const std::size_t d = L.eta[l].size();
        std::vector<int> img(d, -1);
        std::vector<std::uint64_t> sg(d, 0);
        for (std::size_t a = 0; a < d && mono; ++a)
          for (std::size_t v = 0; v < d; ++v) {
            std::uint64_t s2 = 0;
            for (std::size_t c = 0; c < d; ++c)
              if (K.Winv[a][c] && K.W[c][v]) s2 = f.add(s2, f.mul(f.mul(K.Winv[a][c], L.eta[l][c]), K.W[c][v]));
            if (!s2) continue;
            if (img[a] >= 0) {
              mono = false;
              break;
            }
            img[a] = static_cast<int>(v), sg[a] = s2;
          }
        for (std::size_t a = 0; a < d && mono; ++a) mono = img[a] >= 0;
        L.jw_img[side][l] = std::move(img), L.jw_sign[side][l] = std::move(sg);
      }
    }
    if (!mono) L.jw_img[0].clear(), L.jw_img[1].clear(), L.jw_sign[0].clear(), L.jw_sign[1].clear();
  }
  // ---- the entries' values per landed sector at its probes, then their key coordinates
  std::map<std::size_t, std::vector<std::size_t>> by_sector;
  for (std::size_t t = 0; t < tasks.size(); ++t) {  // a cached pair's tasks are not valued (its entries were read)
    const std::size_t pi = pair_index(tasks[t].block, tasks[t].i, tasks[t].j);
    if (!pair_cached.empty() && pair_cached.count({tasks[t].block, pi})) continue;
    if (only && !only->count({tasks[t].block, pi, tasks[t].sector})) continue;  // a (pair, landed sector) `only` leaves out
    by_sector[tasks[t].sector].push_back(t);
  }

  // the twisted symmetry C on a landed sector's components (one map per pattern of factor bases): the probes read the
  // C-even part of every entry
  std::map<std::vector<char>, std::optional<WeightMap>> cmaps;
  const bool c_real = !twisted || diagonal(twisted_act);  // C diagonal on the real components (else weight bases only)
  // closed factor values (no landed position on the factor): one per (factor keys, contraction, part pair), every thread
  std::mutex closed_lock;
  std::map<std::tuple<int, int, int, int>, std::uint64_t> closed_cache;
  // Factor a's split values per (factor pair, pattern or orbit code), SHARED by the threads within a sector (each thread's
  // own memo is read first): measured 2026-10-08 SU(3) L10 sector 26, 1.96M values at 1 thread against 7.27M at 4 (every
  // thread recomputed the others'). Sharded locks; cleared per sector; at most 2^23 values (then not added).
  struct SharedKey {
    int kind, xdom, zdom;  // kind: 0 pattern codes, 1 orbit codes
    std::uint32_t ia, ja;
    std::uint64_t code;
    bool operator==(const SharedKey& o) const {
      return kind == o.kind && xdom == o.xdom && zdom == o.zdom && ia == o.ia && ja == o.ja && code == o.code;
    }
  };
  struct SharedKeyHash {
    std::size_t operator()(const SharedKey& k) const {
      std::uint64_t h = k.code * 0x9E3779B97F4A7C15ull + static_cast<std::uint64_t>(k.kind);
      h ^= ((static_cast<std::uint64_t>(static_cast<std::uint32_t>(k.xdom)) << 32) | static_cast<std::uint32_t>(k.zdom)) + 0x632BE59BD9B4E019ull + (h << 6) + (h >> 2);
      h ^= ((static_cast<std::uint64_t>(k.ia) << 32) | k.ja) + 0x8CB92BA72F3D8DD7ull + (h << 6) + (h >> 2);
      return static_cast<std::size_t>(h);
    }
  };
  struct SharedShard {
    std::mutex m;
    std::unordered_map<SharedKey, std::uint64_t, SharedKeyHash> map;
  };
  // 2026-12-02, build n46: 8,192 shards picked by the hash's high bits (64 by its low bits before). On
  // 128 threads 40 % of the threads of SU(4) L11's X:10 stood on these locks (stack samples: shared_find), with 458
  // million voluntary context switches in 6 minutes against 21 million on 64 threads; the maps hash by the low bits.
  constexpr std::size_t kShards = 8192;
  const auto shard_of = [](const SharedKey& k) {
    return static_cast<std::size_t>((static_cast<std::uint64_t>(SharedKeyHash{}(k)) * 0x9E3779B97F4A7C15ull) >> 51);  // 13 bits
  };
  std::vector<SharedShard> shared_kg(kShards);
  std::atomic<std::size_t> shared_kg_n{0};
  const auto shared_find = [&](const SharedKey& k, std::uint64_t& v) {
    SharedShard& sh = shared_kg[shard_of(k)];
    const std::lock_guard<std::mutex> hold(sh.m);
    const auto it = sh.map.find(k);
    if (it == sh.map.end()) return false;
    v = it->second;
    return true;
  };
  const auto shared_put = [&](const SharedKey& k, std::uint64_t v) {
    if (shared_kg_n.load(std::memory_order_relaxed) > (std::size_t{1} << 23)) return;
    SharedShard& sh = shared_kg[shard_of(k)];
    const std::lock_guard<std::mutex> hold(sh.m);
    if (sh.map.emplace(k, v).second) shared_kg_n.fetch_add(1, std::memory_order_relaxed);
  };
  // closed values with a landed pair (MQM_GRAM_LANDED, default on): per (xdom, zdom, ia, ja, the pair's slots, basis)
  std::map<std::tuple<int, int, int, int, int, int>, std::uint64_t> landed_cache;
  // per (factor, kind a, kind b, basis): the pair's form in that basis and its inverse (row-major, n x n)
  struct LandedForm {
    modp::Tensor form;
    std::vector<std::uint64_t> inv;
    bool ok = false;
  };
  std::map<std::tuple<int, std::string, std::string, int>, LandedForm> landed_form_cache;
  // the Weyl groups of the plan factors (docs/GRAM.md §4.6 B), built on first use; switch MQM_GRAM_NO_ORBITS (checks)
  std::map<int, WeylGroup> weyl;
  static const bool no_orbits = std::getenv("MQM_GRAM_NO_ORBITS") != nullptr;
  static const bool mixed_nets = gram_on("MQM_GRAM_MIXED_NETS");  // real sectors read libraries with weight coordinates through their mixed networks
  static const char* only_sectors = std::getenv("MQM_GRAM_ONLY_SECTORS");  // diagnosis: ",19,26," values those alone
  // 2026-11-28 (su3, SU(3) L12): MQM_GRAM_SECTOR_JOB=1 with MQM_GRAM_ONLY_SECTORS -- one job per heavy sector. The listed
  // sectors are valued at the first prime and written to the sector cache (their gramrow files kept as they go), then the
  // run stops; a full run reads them later. A sector's entry key depends on that sector alone (its label, grid, members,
  // tasks' pairs), so the entry equals the one a full run would write. Never at a later prime.
  static const bool sector_job = only_sectors && std::getenv("MQM_GRAM_SECTOR_JOB") != nullptr;
  // 2026-11-28 (su3, SU(3) L12): MQM_GRAM_LATER_SECTORS=",45,46," -- a later prime's sector job. Every prime before the
  // one named by MQM_GRAM_LATER_PRIME (default 2) runs in full (from the sector cache); at that prime only the listed
  // sectors are valued and written to the sector cache, then the run stops. Their keys (the sector's tasks, the entries
  // still open, their candidates) are those a full run computes at that prime, so a full run reads them there.
  static const char* later_sectors = std::getenv("MQM_GRAM_LATER_SECTORS");
  static int later_calls = 0;
  if (cands) ++later_calls;
  static const int later_prime = std::getenv("MQM_GRAM_LATER_PRIME") ? std::atoi(std::getenv("MQM_GRAM_LATER_PRIME")) : 2;
  const bool later_job = later_sectors && cands && later_calls == later_prime - 1;
  if (later_job) std::fprintf(stderr, "gram: MQM_GRAM_LATER_SECTORS %s: prime %d, those sectors alone\n", later_sectors, later_prime);
  // The per-item cache of the first prime's landed sectors (2026-10-09: SU(2) L14's Gram stopped at sector 61 of 64 and
  // lost 95 min of valued sectors, the pairs being written after the last sector): per
  // sector its contributions to the entries and its probe set (the later primes' probe book), written when the sector is
  // done, read instead of valuing it. Keyed by the field (the prime and its square root of -1: the conjugate pass), the
  // sector, its members, its tasks' pairs and, at a later prime, the entries still open there and their candidates
  // (every pass, not only the first); never under a diagnostic switch that skips work.
  const bool sector_cache = !cache_dir.empty() && (!only_sectors || (sector_job && !only && !only_entries && !cands)) &&
                            !std::getenv("MQM_GRAM_ORBITS") && !std::getenv("MQM_GRAM_PROBE_COSTS") &&
                            !std::getenv("MQM_GRAM_UNIT_TEST") && !std::getenv("MQM_GRAM_PROBES_ONLY");
  std::size_t sectors_resumed = 0;
  // 2026-12-02, build n30: MQM_GRAM_COOP=<token> -- several processes of the same run (one per CPU package,
  // or per node) on ONE item cache, each valuing the sectors it claims; every sector at every prime is valued once. A
  // process about to value a sector creates <its sector cache file>.claim.<token> (O_EXCL); when that exists already
  // another process is on the sector: this one goes on with the other sectors and comes back for it at the end, reading
  // its sector cache entry when it appears (it values the sector itself only when the claim is gone with no entry, or
  // after MQM_GRAM_COOP_WAIT seconds, default 43200). A sector's entry is the same whoever values it (the sector
  // cache's rule), and the entries are sorted after the loop, so each process ends the pass with the same values and
  // the same probe book. A new run takes a new token (stale claims of a stopped run are then ignored).
  // MQM_GRAM_SECTOR_FIRST=",29,28,27," -- those sectors first, in that order, then the others ascending (each process
  // its own list: the heavy sectors are shared out from the start; the claims settle the rest).
  // The big sectors' time is their probes' work (measured SU(4) L10 X:10 on 64 threads: 8,660 thread-seconds over 190
  // probes, the longest 133 s: no finer split shortens it, and chunks of a probe on several threads redo its shared
  // half vectors, 286 s against 192 s) -- a second package, or node, is what shortens a pass.
  static const char* coop = std::getenv("MQM_GRAM_COOP");
  static const double coop_wait = std::getenv("MQM_GRAM_COOP_WAIT") ? std::strtod(std::getenv("MQM_GRAM_COOP_WAIT"), nullptr) : 43200.0;
  static const bool coop_helper = coop && std::getenv("MQM_GRAM_COOP_HELPER") != nullptr;  // (build n34: holds no values)
  const std::string tmp_ext = coop ? ".tmp." + std::to_string(static_cast<long>(::getpid())) : std::string(".tmp");
  std::vector<std::size_t> sector_order;
  if (const char* first = std::getenv("MQM_GRAM_SECTOR_FIRST")) {
    std::size_t v = 0;
    bool digit = false;
    for (const char* c = first;; ++c) {
      if (*c >= '0' && *c <= '9') {
        v = v * 10 + static_cast<std::size_t>(*c - '0'), digit = true;
      } else {
        if (digit && by_sector.count(v) && std::find(sector_order.begin(), sector_order.end(), v) == sector_order.end()) sector_order.push_back(v);
        v = 0, digit = false;
        if (!*c) break;
      }
    }
  }
  for (const auto& sv : by_sector)
    if (std::find(sector_order.begin(), sector_order.end(), sv.first) == sector_order.end()) sector_order.push_back(sv.first);
  std::set<std::size_t> coop_deferred;
  for (std::size_t order_at = 0; order_at < sector_order.size(); ++order_at) {
    const std::size_t s = sector_order[order_at];
    const std::vector<std::size_t>& ts = by_sector.at(s);
    if (order_at > 0) heap_release("before sector", s, threads);  // (build n35: the sector before is freed by now)
    for (SharedShard& sh : shared_kg) sh.map.clear();  // the shared split values are per sector
    shared_kg_n = 0;
    if (only_sectors && !std::strstr(only_sectors, ("," + std::to_string(s) + ",").c_str())) continue;
    if (later_job && !std::strstr(later_sectors, ("," + std::to_string(s) + ",").c_str())) continue;
    // the open coordinates' column caches per landed sector (a full cache, never emptied, rebuilt every later column:
    // SU(2) L14 sector X^8, 2026-10-09), and their weight spaces (kernels, V, H: never freed before, they grew a pass's
    // footprint sector after sector -- SU(2) L14's second prime 13.9 -> 21.3 GB over sectors 26-59, stopped at its 20 GB
    // cap; the thread caches holding their ids are dropped at the sector's first probe). MQM_GRAM_KEEP_SPACES: as before.
    // Only past a budget (MQM_GRAM_SPACE_BYTES, default 2 GiB over every projector): measured 2026-10-09 SU(2) L12, kernels
    // shared by many sectors (0.19 GB in all), dropping them at every sector cost 70.7 vs 59.0 s and a 5.19 vs 4.22 GB peak.
    static const bool keep_spaces = std::getenv("MQM_GRAM_KEEP_SPACES") != nullptr;
    static const double space_budget = std::getenv("MQM_GRAM_SPACE_BYTES") ? std::strtod(std::getenv("MQM_GRAM_SPACE_BYTES"), nullptr)
                                                                             : static_cast<double>(std::size_t{1} << 31);
    double kernel_bytes = 0;
    for (const auto& [ck, cc] : coordinates) kernel_bytes += cc->space_bytes();
    const bool drop_spaces = !keep_spaces && kernel_bytes > space_budget;
    for (auto& [ck, cc] : coordinates) drop_spaces ? cc->clear_spaces() : cc->clear_columns();
    if (g_coop_load_sector) g_coop_load_sector(s);  // (a helper at a later prime: this sector's open unit pairs and candidates)
    std::string spath;                  // this sector's cache file (empty: not cached)
    std::string coop_claim;             // MQM_GRAM_COOP: this process's claim on the sector (removed once its entry is written)
    std::vector<std::uint64_t> sec_log;  // per converted entry: block, pair, entry, n, then n (key in the sector, value)
    if (sector_cache) {
      std::string key = cache_ident + "|gramsec|" + std::to_string(f.p) + '|' + label_of[s] + '|' +
                        std::to_string(S.bases[s]->grid_a()) + '|' + std::to_string(S.bases[s]->grid_seed()) + '|' +
                        std::to_string(blocks.size()) + '|' + std::to_string(S.offset[s]) + '|';
      for (const std::uint64_t m : S.bases[s]->member_ids()) key += std::to_string(m) + ',';
      key += '|';
      for (const std::size_t t : ts) {
        const std::size_t pi = pair_index(tasks[t].block, tasks[t].i, tasks[t].j);
        key += std::to_string(tasks[t].block) + ':' + std::to_string(pi) + ':' +
               std::to_string(pair_h[static_cast<std::size_t>(tasks[t].block)][pi]) + ',';
      }
      std::uint64_t h = 1469598103934665603ull;
      for (const char x : key) h = (h ^ static_cast<unsigned char>(x)) * 1099511628211ull;
      const auto mix = [&h](std::uint64_t v) {
        for (int k = 0; k < 8; ++k) h = (h ^ ((v >> (8 * k)) & 0xff)) * 1099511628211ull;
      };
      // a later pass (a later prime, or the conjugate pass, which passes `only`): the field's square root of -1, the
      // unit pairs still open in this sector and the candidates its entries are checked against. The first pass keeps the
      // key without them (its entries written by the 09:59 L14 build read back unchanged).
      if (only || only_entries || cands) mix(f.i), mix(only ? 1 : 0), mix(only_entries ? 1 : 0), mix(cands ? 1 : 0);
      if (only_entries)
        for (const auto& t : *only_entries)
          if (std::get<2>(t) == s) mix(static_cast<std::uint64_t>(std::get<0>(t))), mix(std::get<1>(t)), mix(std::get<3>(t)), mix(std::get<4>(t));
      if (cands)
        for (const auto& [t, gc] : *cands) {
          if (std::get<2>(t) != s) continue;
          mix(static_cast<std::uint64_t>(std::get<0>(t))), mix(std::get<1>(t)), mix(std::get<3>(t)), mix(std::get<4>(t));
          mix(gc.values.size());
          for (const auto& [k, v] : gc.values) mix(static_cast<std::uint64_t>(k)), mix(v);
          mix(gc.open.size());
          for (const std::int64_t k : gc.open) mix(static_cast<std::uint64_t>(k));
          mix(gc.tall.size());
          for (const std::int64_t k : gc.tall) mix(static_cast<std::uint64_t>(k));
        }
      char hex[17];
      std::snprintf(hex, sizeof hex, "%016llx", static_cast<unsigned long long>(h));
      spath = cache_dir + "/gramsec_" + hex + ".bin";
      const auto read_entry = [&]() -> bool {  // the sector from its cache entry (true: read and applied)
      std::ifstream fin(spath, std::ios::binary);
      if (fin) {
        const std::string bytes((std::istreambuf_iterator<char>(fin)), std::istreambuf_iterator<char>());
        try {
          if (bytes.compare(0, 8, "MQMGSEC1") != 0) throw std::runtime_error("gram: not a sector cache entry");
          std::size_t at = 8;
          const bool cached_rows_probes = cache_get(bytes, at) != 0;
          const std::size_t np = cache_get(bytes, at);
          if (at + np > bytes.size()) throw std::runtime_error("gram: a truncated cache entry");
          WeightProbes cwp;
          bool cweighty = false;
          if (!decode_probes(bytes.substr(at, np), cwp, cweighty)) throw std::runtime_error("gram: a sector cache entry's probes");
          at += np;
          // every contribution checked before any is applied (whole or not at all)
          struct Add { std::size_t b, pi, e; std::vector<std::pair<std::int64_t, std::uint64_t>> kv; };
          std::vector<Add> adds(cache_get(bytes, at));
          for (Add& ad : adds) {
            ad.b = cache_get(bytes, at), ad.pi = cache_get(bytes, at), ad.e = cache_get(bytes, at);
            if (ad.b >= gpairs.size() || ad.pi >= gpairs[ad.b].size() || ad.e >= gpairs[ad.b][ad.pi].size())
              throw std::runtime_error("gram: a sector cache entry outside the units");
            ad.kv.resize(cache_get(bytes, at));
            for (auto& [k, v] : ad.kv) {
              const std::uint64_t q = cache_get(bytes, at);
              v = cache_get(bytes, at);
              k = S.offset[s] + static_cast<std::int64_t>(q);
            }
          }
          if (at != bytes.size()) throw std::runtime_error("gram: a sector cache entry with trailing bytes");
          if (book && !cached_rows_probes && !book->sectors.count(s))
            book->sectors[s] = GramProbeBook::Entry{cwp.q, cwp.image, cweighty};
          std::size_t added = 0;
          for (const Add& ad : adds) {
            const auto [i, j] = pair_ij[ad.b][ad.pi];
            const auto [r, s2] = gpairs[ad.b][ad.pi][ad.e];
            const GUnit& ga = gunits[ad.b][static_cast<std::size_t>(i)][r];
            const GUnit& gb = gunits[ad.b][static_cast<std::size_t>(j)][s2];
            GramValues::Sector& sec = out[ad.b].sectors[static_cast<std::size_t>(ga.sector)];
            auto& kv = sec.pairs[ad.pi].entries[static_cast<std::size_t>(ga.row) * static_cast<std::size_t>(sec.rows[static_cast<std::size_t>(j)]) + static_cast<std::size_t>(gb.row)];
            kv.insert(kv.end(), ad.kv.begin(), ad.kv.end());
            added += ad.kv.size();
          }
          ++sectors_resumed;
          std::fprintf(stderr, "gram: sector %zu (%s) read from the sector cache: %zu entries, %zu coefficients\n", s,
                       label_of[s].c_str(), adds.size(), added);
          return true;
        } catch (const std::runtime_error& e) {
          std::fprintf(stderr, "gram: sector %zu (%s): sector cache entry not used (%s); valued\n", s, label_of[s].c_str(), e.what());
        }
      }
      return false;
      };
      if (coop_helper) {  // an entry that is there is another process's (or an earlier link's) result: not read here
        std::error_code ec;
        if (std::filesystem::exists(spath, ec)) continue;
      } else if (read_entry()) {
        continue;
      }
      if (coop) {
        coop_claim = spath + ".claim." + coop;
        const int fd = ::open(coop_claim.c_str(), O_CREAT | O_EXCL | O_WRONLY, 0644);
        if (fd >= 0) {
          ::close(fd);  // this process values the sector
        } else if (!coop_deferred.count(s)) {  // another process is on it: after the other sectors
          coop_deferred.insert(s);
          sector_order.push_back(s);
          std::fprintf(stderr, "gram: sector %zu (%s): claimed by another process (MQM_GRAM_COOP); deferred\n", s, label_of[s].c_str());
          continue;
        } else {  // back at it with nothing else left: its entry if it is there by now, else this process joins it
          // (build n33) -- the sector's probes are then shared between the processes working it (run_eval below: a
          // claim per probe, the rows through the sector's row file), and each of them converts and writes the entry
          std::error_code ec;
          if (std::filesystem::exists(spath, ec) && (coop_helper || read_entry())) continue;
          std::fprintf(stderr, "gram: sector %zu (%s): still with the process that claimed it; joined (MQM_GRAM_COOP)\n", s, label_of[s].c_str());
          coop_claim.clear();  // (not this process's claim)
        }
      }
    }
    // the sector's clock and work counters at its start (its progress lines and its closing line report from them)
    const auto tsec0 = std::chrono::steady_clock::now();
    const long tcr0 = g_tc_resets.load(), idd0 = g_idtab_drops.load();
    g_idtab_peak = 0;
    std::size_t built0 = 0, refused0 = 0;
    for (const auto& [ck, cc] : coordinates) built0 += cc->columns_built(), refused0 += cc->columns_refused();
    const SectorLayout& lay = S.bases[s]->layout();
    // The sector's basis per factor (docs/GRAM.md §4.5 F): the weight basis, on every factor wf allows, where a library
    // landing here has large real half vectors (ratio >= kWeightRatio); else the real basis. Libraries and task factors
    // switch to it (sectors run one at a time), networks are built on a basis' first use.
    // Measured per sector (2026-10-07 14:50, gram_bench MQM_GRAM_POINT_STATS, both bases): the rows' points make a real
    // search costly (a mass-deformed model at L7, sectors 18/21: 1.13/1.01 s real, 0.16/0.15 s weight); a MIXED basis (a factor kept real)
    // has weight-0 probes of more arrangements with no smaller half vectors at the rows' cheap probes (SU(3) L8 sector 17:
    // 3.3x the factor values, 2.6x the time); unmixed, the weight basis wins from ratio 3.7 (SU(2) L9: up to 4.4x).
    bool weighty = forced_basis == 1 || !c_real;
    double max_ratio = 0;  // the largest library ratio landing here
    for (std::size_t x : ts)
      for (const auto& [fi, tf] : tasks[x].factors)
        for (const FactorLib* L : {tf.Li, tf.Lj})
          if (L) max_ratio = std::max(max_ratio, L->ratio);
    bool mixed = false;  // a factor with slots here that a symmetry keeps real
    for (std::size_t fi = 0; fi < plan.factors.size(); ++fi)
      if (!lay.slots[fi].empty() && !wf[fi]) mixed = true;
    // a point sector: unmixed, the weight basis' search (cheap: SU(2), the mass-deformed models); mixed, the real basis from the rows' own
    // monomial pivots, searching only the directions their points read (SU(3) L10 sectors 19 / 26 searched from scratch in
    // the weight basis: 10.4 / 29.1 s, and sector 26's mixed-basis evaluation passed 6 GiB)
    const bool points = !S.pivots[s]->point_indices().empty();
    if (forced_basis < 0 && ((points && !mixed) || (!points && !mixed && max_ratio >= kWeightRatio))) weighty = true;
    // a MIXED point sector with the split evaluation (MQM_GRAM_SPLIT, default on): the real basis only where the grid factor
    // takes equality patterns there (every landed letter's one part on it the vector of an odd orthogonal factor), else
    // the weight basis. Measured 2026-10-07 SU(3) L10: sector 26 (X^10) real with patterns 43.7 s vs 202 s weight grid;
    // sector 19 (fermions) searched 220-636 s real, 10.4 s weight (one thread).
    // also a large non-point mixed sector (rank >= 500: the weight search amortized over its probes; measured 2026-10-07
    // SU(3) L10 sector 27, rank 591: weight search 6.0 + eval 7.7 s vs real 16.3 s; ranks 400 (sectors 18, 20) lost)
    // a MIXED non-point sector whose real half vectors are large (ratio >= MQM_GRAM_RATIO_RULE, default 30): the weight basis' own
    // probes, a factor kept real staying real. Measured 2026-10-07 SU(3) L11 sectors 15 / 16 / 17 (ratio 71.1 / 71.1 /
    // 33.1): weight 14.5 / 73.9 / 168.7 s against the rows' real probes 51.1 / 113.3 / 174.3 s (4 threads)
    static const double ratio_rule = gram_number("MQM_GRAM_RATIO_RULE", 30);
    if (forced_basis < 0 && mixed && !points && ratio_rule > 0 && max_ratio >= ratio_rule) weighty = true;
    if (forced_basis < 0 && mixed && (points || S.bases[s]->rank() >= 500) && gram_on("MQM_GRAM_SPLIT")) {
      int ga = grid_factor(plan, lay);
      if (ga < 0)
        for (std::size_t fi = 0; fi < plan.factors.size() && ga < 0; ++fi)
          if (!lay.slots[fi].empty()) ga = static_cast<int>(fi);
      bool vec = ga >= 0;  // the real basis reads every factor real, the grid factor included
      if (vec) {
        const group::GroupFactor& G = plan.factors[static_cast<std::size_t>(ga)];
        vec = (G.type == group::GroupType::so || G.type == group::GroupType::spin) && (G.n & 1) && plan.restrictions.empty() && lay.positions.size() <= 16;
        for (const auto& pos : lay.positions) {
          int on = 0;
          for (const auto& pt : plan.letters[static_cast<std::size_t>(pos.letter)].rep.parts)
            if (pt.factor == ga) on += pt.kind == group::RepKind::vector ? 1 : 2;
          vec = vec && on == 1;
        }
      }
      weighty = !vec;
    }
    std::vector<char> wfs(plan.factors.size(), 0);
    const WeightMap* cmap = nullptr;
    // MQM_GRAM_GAUGE_FULL (default 1): a point sector without contracted pairs reads every factor in the weight basis, a kept-real
    // factor's filtered parts by J's weight-basis map (measured 2026-10-07 SU(3) L10 sector 28: the search reaches rank 260 in
    // 4.4 s that way, vs 29 s with the gauge factor real, the last direction a point direction there)
    bool full = false;
    // 1 (default): point sectors, 2: every sector (checks), 0: none
    static const std::string gauge_full = std::getenv("MQM_GRAM_GAUGE_FULL") ? std::getenv("MQM_GRAM_GAUGE_FULL") : "1";
    if (gauge_full != "0" && (points || gauge_full == "2") && (forced_basis < 0 || gauge_full == "2")) {
      full = true;  // contracted pairs too: the weight-basis filter maps free contracted legs (half), marginals cover J's
      for (std::size_t x : ts)
        for (const auto& [fi, tf] : tasks[x].factors)
          for (const FactorLib* L2 : {tf.Li, tf.Lj})
            if (L2 && L2->eta_sym >= 0 && L2->jw_img[0].empty()) full = false;
    }
    const auto use_basis = [&](bool w) {
      for (std::size_t fi = 0; fi < wfs.size(); ++fi) wfs[fi] = w && (wf[fi] || full) ? 1 : 0;
      std::vector<std::pair<FactorLib*, int>> need;
      std::set<FactorLib*> touched;
      for (std::size_t x : ts) {
        Task& t = tasks[x];
        for (auto& [fi, tf] : t.factors) tf.use(wfs[static_cast<std::size_t>(fi)]);
        for (const int c : {t.i, t.j})
          for (const auto& [fi, L] : lib_of[static_cast<std::size_t>(t.block)][static_cast<std::size_t>(c)]) {
            if (!touched.insert(L).second) continue;
            L->cur = wfs[static_cast<std::size_t>(fi)];
            // the mixed network (open legs weight) on a factor no symmetry keeps real (a kept-real factor's filtered parts act
            // on its real components: measured 2026-10-07, SU(3) L6/L8 checksums changed with it on the gauge factor)
            if (L->cur == 0 && wf[static_cast<std::size_t>(fi)] && !L->nodes[2][0].empty() && mixed_nets) L->cur = 2;
            L->wbasis = L->cur != 0;
            if (L->nets[L->cur][0].empty()) need.emplace_back(L, L->cur);
          }
      }
      ensure_nets(need);
      auto cit = cmaps.find(wfs);
      if (cit == cmaps.end()) {
        std::optional<WeightMap> cm;
        if (twisted) {
          cm = weight_map(f, plan, sw, twisted_act, wfs);
          if (!cm) throw std::runtime_error("gram: the twisted symmetry is not monomial on a sector's components");
        }
        cit = cmaps.emplace(wfs, std::move(cm)).first;
      }
      cmap = cit->second ? &*cit->second : nullptr;
    };
    use_basis(weighty);
    // The probes: an all-real sector the rows read at monomials alone (no points) reads at the rows' own probes, C-even
    // monomials under a C diagonal there (no search; the rows' coordinates directly). Else at weight-0 (or real) monomials
    // of its own whose values convert to the rows' coordinates through the members (docs/GRAM.md §4.5 F).
    const PivotBasis& PB = *S.pivots[s];
    const bool rows_probes = !weighty && PB.point_indices().empty();
    const auto tw0 = std::chrono::steady_clock::now();
    WeightProbes wp;
    if (rows_probes) {
      wp.q = PB.pivots();
      wp.image.assign(wp.q.size(), -1), wp.image_sign.assign(wp.q.size(), 0);
    } else {
      // seeded by the sector's index as before: any valid probe set gives the same entries (key coordinates), so a cached
      // one serves every level whatever seed found it. (Seeding by the label instead, 2026-10-08: SU(3) L10 sector 26's
      // real search then failed and fell back to the weight basis, searches 14.7 -> 42.3 s.)
      const std::uint64_t seed = 0x77707262ull ^ (static_cast<std::uint64_t>(s) * 0x9E3779B97F4A7C15ull);
      // the per-item cache: the search's result for this sector (its basis, members, the basis choice and the twist)
      std::string ppath;
      bool loaded = false;
      // the probe set another prime of this stage found: its matrices over f, no search
      if (book) {
        const auto bit = book->sectors.find(s);
        if (std::getenv("MQM_GRAM_EXACT_TIMES") && bit == book->sectors.end()) std::fprintf(stderr, "probe book: sector %zu has no entry (%zu entries)\n", s, book->sectors.size());
        if (bit != book->sectors.end()) {
          if (bit->second.weighty != weighty) weighty = bit->second.weighty, use_basis(weighty);
          try {
            wp = probe_matrices(f, plan, S, s, sw, wfs, cmap, bit->second.q, bit->second.image, threads, cands != nullptr);
            loaded = true;
          } catch (const std::runtime_error& e) {  // singular modulo this prime (rare): searched below, recorded again
            if (std::getenv("MQM_GRAM_EXACT_TIMES")) std::fprintf(stderr, "probe book: sector %zu not rebuilt: %s\n", s, e.what());
            book->sectors.erase(bit);
          }
        }
      }
      if (!loaded && !cache_dir.empty()) {
        std::string key = cache_ident + '|' + label_of[s] + '|' + std::to_string(S.bases[s]->grid_a()) + '|' +
                          std::to_string(S.bases[s]->grid_seed()) + '|' + (weighty ? 'w' : 'r') + (cmap ? 'c' : '-') + '|';
        for (const std::uint64_t m : S.bases[s]->member_ids()) key += std::to_string(m) + ',';
        key += '|';
        for (const char w : wfs) key += w ? '1' : '0';
        std::uint64_t h = 1469598103934665603ull;
        for (const char x : key) h = (h ^ static_cast<unsigned char>(x)) * 1099511628211ull;
        char hex[17];
        std::snprintf(hex, sizeof hex, "%016llx", static_cast<unsigned long long>(h));
        ppath = cache_dir + "/probes_" + hex + ".bin";
        std::ifstream fin(ppath, std::ios::binary);
        if (fin) {
          const std::string bytes((std::istreambuf_iterator<char>(fin)), std::istreambuf_iterator<char>());
          bool w2 = weighty;
          if (decode_probes(bytes, wp, w2)) {
            if (w2 != weighty) weighty = w2, use_basis(weighty);
            loaded = true, ++st.sectors_cached;
          }
        }
      }
      // TEMP experiment (2026-10-09, the unit-based probes): MQM_GRAM_UNIT_TEST=1 -- a weight-basis sector's probes are 2r
      // candidates sampled from the members' supports, NOT certified on the members; the products valued there are ranked
      // below (before the conversion, which is skipped for this sector)
      static const bool unit_test = std::getenv("MQM_GRAM_UNIT_TEST") != nullptr;
      if (!loaded && unit_test && weighty) {
        wp.q = sampled_candidates(f, plan, S, s, sw, wfs, seed, 2 * static_cast<std::size_t>(S.bases[s]->rank()) + 16);
        wp.image.assign(wp.q.size(), -1), wp.image_sign.assign(wp.q.size(), 0);
        loaded = true;
      }
      if (!loaded) {
        try {
          // in the real basis the rows' monomial pivots first (the same members, independent there)
          wp = weight_probes(f, plan, S, s, sw, wfs, cmap, seed, weighty ? nullptr : &PB.pivots(), threads);
        } catch (const std::runtime_error& first) {
          // one basis' monomials missed a direction (dense spinor supports in the real basis): the other basis' search,
          // in the real basis from the rows' monomial pivots as the first call (measured 2026-10-09, SU(2) L14 sector X^14,
          // rank 8: the weight search stalled at 5 and the real one from nothing at 2, nearly every draw past
          // kGridPivotMaxArrangements; the rows' 8 pivots are independent on the members there)
          if (forced_basis >= 0 || !c_real) throw std::runtime_error(std::string(first.what()) + " (sector " + label_of[s] + ")");
          weighty = !weighty;
          use_basis(weighty);
          try {
            wp = weight_probes(f, plan, S, s, sw, wfs, cmap, seed, weighty ? nullptr : &PB.pivots(), threads);
          } catch (const std::runtime_error& second) {
            throw std::runtime_error(std::string("gram: sector ") + label_of[s] + ": both bases' probe searches stalled: " +
                                     first.what() + "; " + second.what());
          }
        }
        if (!ppath.empty()) {  // whole or not at all
          {
            std::ofstream o(ppath + tmp_ext, std::ios::binary);
            const std::string bytes = encode_probes(wp, weighty);
            o.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
          }
          std::rename((ppath + tmp_ext).c_str(), ppath.c_str());
        }
      }
      if (book && !book->sectors.count(s)) book->sectors[s] = GramProbeBook::Entry{wp.q, wp.image, weighty};
    }
    st.seconds_points += since(tw0);
    ++(rows_probes ? st.sectors_rows : weighty ? st.sectors_weight : st.sectors_real);
    if (std::getenv("MQM_GRAM_POINT_STATS"))
      {
        struct rusage ru;
        getrusage(RUSAGE_SELF, &ru);
        std::fprintf(stderr, "%s probes: sector %zu (%zu tasks), rank %d, %zu probes (%zu draws), %.3f s; max rss %.0f MB\n", rows_probes ? "rows'" : weighty ? "weight" : "real", s, ts.size(), S.bases[s]->rank(), wp.q.size(), wp.searched, since(tw0), static_cast<double>(ru.ru_maxrss) / 1048576.0);
      }
    // DIAGNOSIS (2026-10-09, SU(2) L14 "weight probes reached rank 2 of 8"): MQM_GRAM_PROBES_ONLY=1 searches every sector's
    // probes and values none (the failing sector in minutes instead of after the valuation of every sector before it)
    static const bool probes_only = std::getenv("MQM_GRAM_PROBES_ONLY") != nullptr;
    if (probes_only) continue;
    const std::vector<Monomial>& qs = wp.q;
    const std::size_t nq = qs.size();
    int a = grid_factor(plan, lay);
    if (a < 0)  // one factor (or none) with slots: it is the a side
      for (std::size_t fi = 0; fi < plan.factors.size() && a < 0; ++fi)
        if (!lay.slots[fi].empty()) a = static_cast<int>(fi);
    if (a < 0) a = 0;
    // count (docs/GRAM.md §4.6 B: counted before it is built). MQM_GRAM_ORBITS=1: per weight-basis sector, the grid
    // tuples of every probe per plan factor against their orbits under the signed permutations of that factor's Cartan
    // coordinates (a B_n or A_1 Weyl group; used only where every kind's weight set is closed under them), within each
    // probe and across the sector's probes; nothing is valued.
    if (std::getenv("MQM_GRAM_ORBITS") && weighty) {
      const std::size_t P = lay.positions.size();
      // per plan factor and position: the part's kind index, its stride and dimension in the flat component
      struct PosPart { int kind = -1, div = 1, dim = 1; };
      std::vector<std::vector<PosPart>> pp(plan.factors.size(), std::vector<PosPart>(P));
      std::vector<std::vector<std::size_t>> coords(plan.factors.size());
      std::vector<char> closed(plan.factors.size(), 0);
      for (std::size_t fi = 0; fi < plan.factors.size(); ++fi) {
        std::set<std::size_t> cs;
        std::set<int> kinds;
        for (std::size_t p = 0; p < P; ++p) {
          const int l = lay.positions[p].letter;
          const auto& parts = plan.letters[static_cast<std::size_t>(l)].rep.parts;
          const std::vector<int> dims = letter_dims(plan, l);
          for (std::size_t q = 0; q < parts.size(); ++q) {
            if (parts[q].factor != static_cast<int>(fi)) continue;
            int d = 1;
            for (std::size_t r = q + 1; r < dims.size(); ++r) d *= dims[r];
            pp[fi][p] = {sw.index(static_cast<int>(fi), parts[q].kind), d, dims[q]};
            kinds.insert(pp[fi][p].kind);
          }
        }
        for (int k : kinds)
          for (const auto& w : sw.kind(k).weight)
            for (std::size_t c = 0; c < w.size(); ++c)
              if (w[c]) cs.insert(c);
        coords[fi].assign(cs.begin(), cs.end());
        const std::size_t n = coords[fi].size();
        if (n == 0 || n > 6) continue;
        // closure: every signed permutation of the coordinates maps each kind's weight set to itself
        std::vector<std::size_t> perm(n);
        for (std::size_t i = 0; i < n; ++i) perm[i] = i;
        bool ok = true;
        do {
          for (std::uint32_t signs = 0; signs < (1u << n) && ok; ++signs)
            for (int k : kinds) {
              const auto& W = sw.kind(k).weight;
              std::set<std::vector<std::uint64_t>> set(W.begin(), W.end());
              for (const auto& w : W) {
                std::vector<std::uint64_t> img = w;
                for (std::size_t i = 0; i < n; ++i) {
                  const std::uint64_t v = w[coords[fi][perm[i]]];
                  img[coords[fi][i]] = (signs >> i) & 1u ? f.neg(v) : v;
                }
                if (!set.count(img)) { ok = false; break; }
              }
              if (!ok) break;
            }
        } while (ok && std::next_permutation(perm.begin(), perm.end()));
        closed[fi] = ok ? 1 : 0;
      }
      // a tuple's canonical form on factor fi: its (position x coordinate) weight matrix with each coordinate column's sign
      // fixed (the lexicographically smaller of v, -v) and the columns sorted
      const auto canon = [&](std::size_t fi, const int* comp) {
        const std::size_t n = coords[fi].size();
        std::vector<std::vector<std::uint64_t>> cols(n, std::vector<std::uint64_t>(P, 0));
        for (std::size_t p = 0; p < P; ++p) {
          const PosPart& x = pp[fi][p];
          if (x.kind < 0) continue;
          const auto& w = sw.kind(x.kind).weight[static_cast<std::size_t>((comp[p] / x.div) % x.dim)];
          for (std::size_t i = 0; i < n; ++i) cols[i][p] = w[coords[fi][i]];
        }
        for (auto& col : cols) {
          std::vector<std::uint64_t> neg(P);
          for (std::size_t p = 0; p < P; ++p) neg[p] = f.neg(col[p]);
          if (neg < col) col = std::move(neg);
        }
        std::sort(cols.begin(), cols.end());
        std::vector<std::uint64_t> key;
        for (const auto& col : cols) key.insert(key.end(), col.begin(), col.end());
        return key;
      };
      const auto raw = [&](std::size_t fi, const int* comp) {
        std::vector<std::uint64_t> key(P, ~std::uint64_t{0});
        for (std::size_t p = 0; p < P; ++p)
          if (pp[fi][p].kind >= 0) key[p] = static_cast<std::uint64_t>((comp[p] / pp[fi][p].div) % pp[fi][p].dim);
        return key;
      };
      std::string line;
      for (std::size_t fi = 0; fi < plan.factors.size(); ++fi) {
        if (lay.slots[fi].empty()) continue;
        std::size_t tuples = 0, in_probe = 0;
        std::set<std::vector<std::uint64_t>> all_raw, all_canon;
        for (std::size_t q = 0; q < nq; ++q) {
          const GridPivot g = grid_pivot(plan, lay, a, qs[q]);
          const bool side_a = static_cast<int>(fi) == a;
          const std::vector<int>& rep = side_a ? g.a_rep : g.b_rep;
          const std::size_t n = side_a ? g.a_tuples() : g.b_tuples();
          std::set<std::vector<std::uint64_t>> mine_raw, mine;
          for (std::size_t u = 0; u < n; ++u) {
            auto r = raw(fi, rep.data() + u * P);
            if (!mine_raw.insert(r).second) continue;  // b-tuples hold every non-a factor: the same fi restriction twice
            all_raw.insert(std::move(r));
            if (closed[fi]) {
              auto c = canon(fi, rep.data() + u * P);
              mine.insert(c), all_canon.insert(std::move(c));
            }
          }
          tuples += mine_raw.size(), in_probe += closed[fi] ? mine.size() : mine_raw.size();
        }
        line += " | factor " + std::to_string(fi) + (static_cast<int>(fi) == a ? std::string(" (a)") : std::string()) + (closed[fi] ? std::string() : std::string(" NOT CLOSED")) +
                ": tuples " + std::to_string(tuples) + ", orbits per probe " + std::to_string(in_probe) + "; distinct over probes " +
                std::to_string(all_raw.size()) + ", orbits over probes " + std::to_string(closed[fi] ? all_canon.size() : all_raw.size());
      }
      std::fprintf(stderr, "orbits: sector %zu (%zu tasks, %zu probes)%s\n", s, ts.size(), nq, line.c_str());
      continue;
    }
    if (std::getenv("MQM_GRAM_TASK_CENSUS")) {  // diagnosis: the sector's tasks (nothing valued)
      std::size_t with_pairs = 0, upairs = 0, max_up = 0;
      std::set<std::pair<int, int>> bras, kets;
      std::map<std::string, std::size_t> per_factor;  // "factor fi: open letters / coordinates / fixed bra+ket / contracted" -> tasks
      for (std::size_t x : ts) {
        const Task& t = tasks[x];
        with_pairs += t.pairs.empty() ? 0 : 1;
        const std::size_t np = gpairs[static_cast<std::size_t>(t.block)][pair_index(t.block, t.i, t.j)].size();
        upairs += np, max_up = std::max(max_up, np);
        bras.emplace(t.block, t.i), kets.emplace(t.block, t.j);
        for (const auto& [fi, tf] : t.factors) {
          const FactorLib* L = tf.Lj ? tf.Lj : tf.Li;
          std::string k = "f" + std::to_string(fi) + (tf.Li ? std::string() : std::string(" no-bra")) + (tf.Lj ? std::string() : std::string(" no-ket")) + " open " +
                          std::to_string(L ? L->letters.size() : 0) + " coords " +
                          std::to_string(L && L->C ? L->C->coordinates() : 0) + (L && L->weights ? std::string("w") : std::string()) + " fix " +
                          std::to_string(tf.fix_bra.size()) + "+" + std::to_string(tf.fix_ket.size()) + " con " + std::to_string(tf.con_bra.size());
          ++per_factor[k];
        }
      }
      std::string line;
      for (const auto& [k, n] : per_factor) line += " | " + k + ": " + std::to_string(n);
      std::fprintf(stderr, "task census: sector %zu: %zu tasks (%zu with contracted pairs), %zu unit pairs (max %zu per task), %zu bra contents, %zu ket contents%s\n", s,
                   ts.size(), with_pairs, upairs, max_up, bras.size(), kets.size(), line.c_str());
    }
    if (std::getenv("MQM_GRAM_PROBE_COSTS")) {  // diagnosis: every probe's grid (nothing valued)
      std::vector<std::tuple<std::size_t, std::size_t, std::size_t, double>> rows;
      for (std::size_t q = 0; q < nq; ++q) {
        const GridPivot g = grid_pivot(plan, lay, a, qs[q]);
        rows.emplace_back(g.pair_a.size(), g.a_tuples(), g.b_tuples(), arrangements(qs[q]));
      }
      std::size_t sp = 0, sa = 0, sb = 0;  // in the probes' order (a point sector: the rows' pivots first)
      std::string line;
      for (const auto& [p, na_, nb_, ar] : rows) {
        sp += p, sa += na_, sb += nb_;
        line += ' ' + std::to_string(p) + "/" + std::to_string(na_) + "/" + std::to_string(nb_);
      }
      std::fprintf(stderr, "probe costs: sector %zu (%s, %zu tasks, %zu probes): pairs %zu, a-tuples %zu, b-tuples %zu; per probe pairs/a/b:%s\n", s,
                   rows_probes ? "rows'" : weighty ? "weight" : "real", ts.size(), nq, sp, sa, sb, line.c_str());
      continue;
    }
    // B (docs/GRAM.md §4.6): where the sector reads factor a in the weight basis and the factor's Weyl group is certified,
    // each probe values factor a at ONE representative per Weyl orbit of its a-tuples (the canonical form of the tuple's
    // (position x Cartan coordinate) weight matrix: every column's sign fixed, the columns sorted), each tuple's value then
    // its representative's times the element's scalars on the task's landed positions
    struct APos {
      int k = -1, div = 1, dim = 1;  // a factor's part at a position: kind (index into the group's kinds), stride, dimension
    };
    struct FacOrbits {
      const WeylGroup* G = nullptr;  // certified, the sector reading the factor in the weight basis
      std::vector<APos> pos;
    };
    std::vector<FacOrbits> orb(plan.factors.size());
    if (!no_orbits && lay.positions.size() <= 32)
      for (std::size_t fi = 0; fi < plan.factors.size(); ++fi) {
        if (lay.slots[fi].empty() || !wfs[fi]) continue;
        const int fac = static_cast<int>(fi);
        auto wit = weyl.find(fac);
        if (wit == weyl.end()) {
          WeylGroup wg;
          try {
            wg = weyl_group(f, plan, cas, sw, fac);
          } catch (const std::exception& e) {  // a factor whose generators or weights do not give the construction: no orbits
            wg = WeylGroup{};
            wg.why = e.what();
          }
          wit = weyl.emplace(fac, std::move(wg)).first;
          if (std::getenv("MQM_GRAM_POINT_STATS"))
            std::fprintf(stderr, "weyl group of factor %d: %s, %zu elements, %zu signed coordinate permutations%s%s\n", fac, wit->second.ok ? "certified" : "none",
                         wit->second.elements, wit->second.by_signed.size(), wit->second.why.empty() ? kNoText : ": ", wit->second.why.c_str());
        }
        if (!wit->second.ok) continue;
        FacOrbits O;
        O.G = &wit->second;
        O.pos.assign(lay.positions.size(), APos{});
        for (std::size_t p = 0; p < lay.positions.size() && O.G; ++p) {
          const int l = lay.positions[p].letter;
          const auto& parts = plan.letters[static_cast<std::size_t>(l)].rep.parts;
          const std::vector<int> dims = letter_dims(plan, l);
          for (std::size_t q = 0; q < parts.size(); ++q) {
            if (parts[q].factor != fac) continue;
            const auto kit = std::find(O.G->kinds.begin(), O.G->kinds.end(), sw.index(fac, parts[q].kind));
            if (kit == O.G->kinds.end()) {
              O.G = nullptr;  // a kind the group does not act on
              break;
            }
            int d = 1;
            for (std::size_t r = q + 1; r < dims.size(); ++r) d *= dims[r];
            O.pos[p] = APos{static_cast<int>(kit - O.G->kinds.begin()), d, dims[q]};
          }
        }
        if (O.G) orb[fi] = std::move(O);
      }
    // per task and factor: its landed positions there (bits); a value's scalar is the product over these. The grid tuples
    // are canonicalized whole, so every task shares their representatives (measured 2026-10-07: canonical forms per task
    // position order, bra rows first, made SU(2) L13 sector 27 251 s against 45 s, with more half vectors, not fewer)
    std::vector<std::vector<std::uint32_t>> omask(ts.size(), std::vector<std::uint32_t>(plan.factors.size(), 0));
    for (std::size_t x = 0; x < ts.size(); ++x)
      for (const auto& [fi, tf] : tasks[ts[x]].factors) {
        if (!orb[static_cast<std::size_t>(fi)].G) continue;
        for (const auto& [p, landed] : tf.fix_bra) omask[x][static_cast<std::size_t>(fi)] |= std::uint32_t{1} << landed;
        for (const auto& [p, landed] : tf.fix_ket) omask[x][static_cast<std::size_t>(fi)] |= std::uint32_t{1} << landed;
      }
    // The sector's entries (block, content pair, Gram unit pair) in key order, and per task and unit pair its entry: the
    // tasks' values add into ONE dense array [probe][entry], each probe's row written by the thread valuing that probe
    // (per-task arrays over every probe were tasks/entries times larger: SU(3) L10 passed 6 GiB, 2026-10-07)
    std::vector<std::tuple<int, std::size_t, std::size_t>> entry_keys;
    std::vector<std::vector<std::uint32_t>> eid(ts.size());
    {
      std::map<std::tuple<int, std::size_t, std::size_t>, std::uint32_t> index;
      for (std::size_t x = 0; x < ts.size(); ++x) {
        const Task& t = tasks[ts[x]];
        const std::size_t pi = pair_index(t.block, t.i, t.j);
        const std::size_t np = gpairs[static_cast<std::size_t>(t.block)][pi].size();
        for (std::size_t e = 0; e < np; ++e) index.emplace(std::make_tuple(t.block, pi, e), 0);
      }
      std::uint32_t k = 0;
      for (auto& [key, id] : index) id = k++, entry_keys.push_back(key);
      for (std::size_t x = 0; x < ts.size(); ++x) {
        const Task& t = tasks[ts[x]];
        const std::size_t pi = pair_index(t.block, t.i, t.j);
        const std::size_t np = gpairs[static_cast<std::size_t>(t.block)][pi].size();
        for (std::size_t e = 0; e < np; ++e) eid[x].push_back(index.at(std::make_tuple(t.block, pi, e)));
      }
    }
    const std::size_t ne = entry_keys.size();
    // a later prime's filter: per task and unit pair whether its entry has a coefficient still open in this landed sector
    // (measured SU(2) L12: after two primes 6 % of the coefficients are open, in 41 % of the entries of the pairs still
    // open -- the third prime valued every entry of those pairs)
    std::vector<std::vector<char>> keep;
    if (only_entries) {
      keep.resize(ts.size());
      for (std::size_t x = 0; x < ts.size(); ++x) {
        const Task& t = tasks[ts[x]];
        const std::size_t b = static_cast<std::size_t>(t.block), pi = pair_index(t.block, t.i, t.j);
        const auto [i, j] = pair_ij[b][pi];
        keep[x].assign(gpairs[b][pi].size(), 0);
        for (std::size_t e = 0; e < keep[x].size(); ++e) {
          const auto [r, s2] = gpairs[b][pi][e];
          const GUnit& ga = gunits[b][static_cast<std::size_t>(i)][r];
          const GUnit& gb = gunits[b][static_cast<std::size_t>(j)][s2];
          const std::size_t entry = static_cast<std::size_t>(ga.row) * static_cast<std::size_t>(out[b].sectors[static_cast<std::size_t>(ga.sector)].rows[static_cast<std::size_t>(j)]) +
                                    static_cast<std::size_t>(gb.row);
          keep[x][e] = only_entries->count({t.block, pi, s, static_cast<std::size_t>(ga.sector), entry}) ? 1 : 0;
        }
      }
    }
    const auto kept = [&](std::size_t x, std::size_t e) { return keep.empty() || keep[x][e]; };
    const std::size_t conv_r = rows_probes ? wp.q.size() : wp.lazy ? static_cast<std::size_t>(S.bases[s]->rank()) : wp.Einv.size();
    // a lazy probe set's functionals fns on every member (E's rows), the members' networks rebuilt, one thread each
    const auto e_rows = [&](const std::vector<std::size_t>& fns) {
      const SectorBasis& Bs = *S.bases[s];
      const SectorWeights SW = sector_weights(plan, lay, sw, wfs);
      std::vector<std::vector<std::uint64_t>> rows(fns.size(), std::vector<std::uint64_t>(conv_r, 0));
      exact::parallel_for(conv_r, threads, [&](std::size_t j) {
        std::vector<modp::Tensor> nodes = Bs.member_nodes(static_cast<int>(j));
        weight_network(f, nodes, lay.next_label, SW.winv, SW.by_dim);
        const MonomialNetwork m(f, plan, lay, nodes);
        for (std::size_t t = 0; t < fns.size(); ++t) {
          const std::size_t i = fns[t];
          std::uint64_t v = m.coefficient(wp.q[i]);
          if (!wp.imgs.empty()) v = f.add(v, f.mul(wp.image_sign[i], wp.imgs[i] == wp.q[i] ? v : m.coefficient(wp.imgs[i])));
          rows[t][j] = v;
        }
      });
      return rows;
    };
    // the conversion: functionals -> the sector's (unreduced) keys; at the rows' own probes P^-1 (members) or, for a dual
    // sector, the twist alone (Mc left empty: one product per value)
    std::vector<std::vector<std::uint64_t>> Mc;
    // a dual sector at probes of its own: Mc = twist E_rows Einv (one modular matrix product); a lazy probe set's Einv
    // first (every functional's row: the entries valued in full need them)
    const auto dual_mc = [&]() {
      if (wp.lazy && wp.Einv.empty()) {
        std::vector<std::size_t> all(conv_r);
        for (std::size_t i = 0; i < conv_r; ++i) all[i] = i;
        const auto rows = e_rows(all);
        nmod_mat_t E;
        nmod_mat_init(E, static_cast<slong>(conv_r), static_cast<slong>(conv_r), f.p);
        for (std::size_t i = 0; i < conv_r; ++i)
          for (std::size_t j = 0; j < conv_r; ++j) nmod_mat_entry(E, static_cast<slong>(i), static_cast<slong>(j)) = rows[i][j];
        if (!nmod_mat_inv(E, E)) throw std::logic_error("gram: a recorded probe set is singular modulo this prime (its rows valued late)");
        wp.Einv.assign(conv_r, std::vector<std::uint64_t>(conv_r, 0));
        for (std::size_t j = 0; j < conv_r; ++j)
          for (std::size_t i = 0; i < conv_r; ++i) wp.Einv[j][i] = nmod_mat_entry(E, static_cast<slong>(j), static_cast<slong>(i));
        nmod_mat_clear(E);
      }
      const std::size_t nr = wp.E_rows.size();
      Mc.assign(nr, std::vector<std::uint64_t>(conv_r, 0));
      nmod_mat_t A, B, C;
      nmod_mat_init(A, static_cast<slong>(nr), static_cast<slong>(conv_r), f.p);
      nmod_mat_init(B, static_cast<slong>(conv_r), static_cast<slong>(conv_r), f.p);
      nmod_mat_init(C, static_cast<slong>(nr), static_cast<slong>(conv_r), f.p);
      for (std::size_t q = 0; q < nr; ++q)
        for (std::size_t j = 0; j < conv_r; ++j) nmod_mat_entry(A, static_cast<slong>(q), static_cast<slong>(j)) = wp.E_rows[q][j];
      for (std::size_t j = 0; j < conv_r; ++j)
        for (std::size_t i = 0; i < conv_r; ++i) nmod_mat_entry(B, static_cast<slong>(j), static_cast<slong>(i)) = wp.Einv[j][i];
      nmod_mat_mul(C, A, B);
      for (std::size_t q = 0; q < nr; ++q)
        for (std::size_t i = 0; i < conv_r; ++i) Mc[q][i] = f.mul(S.twist[s][q], nmod_mat_entry(C, static_cast<slong>(q), static_cast<slong>(i)));
      nmod_mat_clear(A), nmod_mat_clear(B), nmod_mat_clear(C);
    };
    if (rows_probes) {
      if (!S.dual[s]) Mc = PB.inverse();
    } else if (!S.dual[s]) {
      Mc = wp.Einv;
    } else if (!wp.lazy) {
      dual_mc();
    }
    const bool twist_only = rows_probes && S.dual[s];
    const bool lazy_mc = !rows_probes && S.dual[s] && wp.lazy;  // Mc valued only when a conversion needs it
    const std::size_t conv_nk = twist_only ? conv_r : lazy_mc ? wp.E_rows.size() : Mc.size();
    // A later prime's confirmation by probes (cands): where the probes' values determine the keys' (an invertible
    // conversion: a dual sector, or member coordinates without a reduction) and every kept entry has its candidates (an open
    // coefficient without one stands as 0), only some probes are valued -- at the rows' own probes of a dual sector the
    // probes of the open keys, whose values ARE this prime's coefficients (read: no entry valued again), else probes
    // compared with the values the candidates predict through Mc^-1 (a candidate other than the coefficient changes the
    // predicted values at the probes of its key's column of Mc^-1; checked like a confirming prime). Entries that match take
    // their candidates as this prime's values; the others are valued at every probe below. Measured SU(2) L13: the second
    // prime valued 3738 of 5452 pairs at the first's cost (214 vs 219 s); every SU(2) L12 sector reads searched (dense)
    // probes.
    bool subset = false;
    std::vector<char> probe_on;                 // the probes valued (empty: all)
    std::vector<char> conv_col;                 // the columns the conversion reads (empty: all)
    std::vector<std::vector<std::uint64_t>> cand_c;  // per kept column: the candidate coefficients, unscaled, by key
    std::vector<std::vector<char>> cand_open;        // per kept column: its keys not final
    std::vector<std::size_t> probe_J;           // dense: the probes compared
    std::vector<std::vector<std::uint64_t>> Minv;    // dense: Mc^-1 (rows: probes)
    // dense: keys with a likely wrong candidate in some kept entry (GramCandidate::tall), solved from probes J_sel with
    // Minv[J_sel][U] invertible instead of checked -- the entries' other keys checked at the remaining probes (measured
    // 2026-10-08 SU(3) L10: the second prime valued 1707 entries again in full, their tall candidates on 4 / 18 / 4 keys
    // of point sectors 19 / 26 / 28)
    std::vector<char> inU;
    std::vector<std::size_t> solve_U, J_sel;
    std::vector<std::vector<std::uint64_t>> Sinv;  // (Minv[J_sel][U])^-1
    if (cands && !keep.empty() && conv_nk && conv_r && (twist_only || (S.reduce[s].empty() && conv_nk == conv_r))) {
      subset = true;
      std::vector<char> col_kept(ne, 0);
      for (std::size_t x = 0; x < ts.size(); ++x)
        for (std::size_t e = 0; e < keep[x].size(); ++e)
          if (keep[x][e]) col_kept[eid[x][e]] = 1;
      cand_c.assign(ne, {}), cand_open.assign(ne, {});
      inU.assign(conv_nk, 0);
      for (std::size_t col = 0; col < ne && subset; ++col) {
        if (!col_kept[col]) continue;
        const auto& [b, pi, e] = entry_keys[col];
        const auto [i, j] = pair_ij[static_cast<std::size_t>(b)][pi];
        const auto [ra, rb] = gpairs[static_cast<std::size_t>(b)][pi][e];
        const GUnit& ga = gunits[static_cast<std::size_t>(b)][static_cast<std::size_t>(i)][ra];
        const GUnit& gb = gunits[static_cast<std::size_t>(b)][static_cast<std::size_t>(j)][rb];
        const std::size_t ent = static_cast<std::size_t>(ga.row) * static_cast<std::size_t>(out[static_cast<std::size_t>(b)].sectors[static_cast<std::size_t>(ga.sector)].rows[static_cast<std::size_t>(j)]) +
                                static_cast<std::size_t>(gb.row);
        const auto it = cands->find({b, pi, s, static_cast<std::size_t>(ga.sector), ent});
        if (it == cands->end()) {
          subset = false;
          break;
        }
        const std::uint64_t unscale = f.inv(f.mul(ga.scale_conj, gb.scale));
        std::vector<std::uint64_t>& c = cand_c[col];
        std::vector<char>& op = cand_open[col];
        c.assign(conv_nk, 0), op.assign(conv_nk, 0);
        for (const auto& [key, v] : it->second.values) {
          const std::int64_t q = key - S.offset[s];
          if (q < 0 || static_cast<std::size_t>(q) >= conv_nk) throw std::logic_error("gram: a candidate's key outside its sector");
          c[static_cast<std::size_t>(q)] = f.mul(v, unscale);
        }
        for (const std::int64_t key : it->second.open) op[static_cast<std::size_t>(key - S.offset[s])] = 1;
        if (!twist_only)
          for (const std::int64_t key : it->second.tall) inU[static_cast<std::size_t>(key - S.offset[s])] = 1;
      }
      if (subset) {
        probe_on.assign(nq, 0);
        const auto turn_on = [&](std::size_t i) {
          probe_on[i] = 1;
          if (wp.image[i] >= 0) probe_on[static_cast<std::size_t>(wp.image[i])] = 1;
        };
        if (twist_only) {
          for (std::size_t col = 0; col < ne; ++col)
            for (std::size_t q = 0; q < cand_open[col].size(); ++q)
              if (cand_open[col][q]) turn_on(q);
        } else {
          // Minv = Mc^-1 = E E_rows^-1 twist^-1: whole from Mc, or (a lazy probe set) E_rows^-1 twist^-1 here and the rows
          // the probes compared read valued on demand -- their functionals' E rows (measured 2026-10-08 SU(3) L10: the
          // second prime's probe matrices valued every functional on every member, 2.6 s, for ~20 compared probes)
          nmod_mat_t A;
          nmod_mat_init(A, static_cast<slong>(conv_r), static_cast<slong>(conv_r), f.p);
          for (std::size_t q = 0; q < conv_r; ++q)
            for (std::size_t i = 0; i < conv_r; ++i) nmod_mat_entry(A, static_cast<slong>(q), static_cast<slong>(i)) = lazy_mc ? wp.E_rows[q][i] : Mc[q][i];
          if (nmod_mat_inv(A, A)) {
            std::vector<std::vector<std::uint64_t>> Rt;  // lazy: E_rows^-1 twist^-1 (members x keys)
            if (lazy_mc) {
              std::vector<std::uint64_t> tinv(conv_r);
              for (std::size_t q = 0; q < conv_r; ++q) tinv[q] = f.inv(S.twist[s][q]);
              Rt.assign(conv_r, std::vector<std::uint64_t>(conv_r, 0));
              for (std::size_t j = 0; j < conv_r; ++j)
                for (std::size_t q = 0; q < conv_r; ++q) Rt[j][q] = f.mul(nmod_mat_entry(A, static_cast<slong>(j), static_cast<slong>(q)), tinv[q]);
              Minv.assign(conv_r, {});
            } else {
              Minv.assign(conv_r, std::vector<std::uint64_t>(conv_r, 0));
              for (std::size_t i = 0; i < conv_r; ++i)
                for (std::size_t q = 0; q < conv_r; ++q) Minv[i][q] = nmod_mat_entry(A, static_cast<slong>(i), static_cast<slong>(q));
            }
            // the probes compared: a wrong candidate at key q changes the predicted values exactly on the support of
            // Mc^-1's column q (by a nonzero rational there), so every open key's support is hit once -- a miss needs that
            // difference to vanish modulo this prime, ~2^-56 (a confirming prime's standard is 2^-31). The probes in a seeded
            // random order: the first one, then each open key's first probe of its support (a sparse column near the rows'
            // own probes adds one of its own). Measured SU(2) L12: random probes alone let a wrong candidate through (a sparse
            // column); sector 8 (3 probes, all open) took 13 s at 3 hits each. (Cheapest first by the search's cost, measured
            // 2026-10-08 SU(3) L10: no gain -- sector 26 needed 31 probes instead of 21, the cheap ones near-dependent.)
            modp::Rng rng(0x7375627365747321ull ^ (static_cast<std::uint64_t>(s) * 0x9E3779B97F4A7C15ull) ^ f.p);
            std::vector<std::size_t> order(conv_r);
            for (std::size_t j = 0; j < conv_r; ++j) order[j] = j;
            for (std::size_t t = 0; t + 1 < conv_r; ++t) std::swap(order[t], order[t + rng.below(conv_r - t)]);
            // Minv's rows of the first `upto` probes in that order (lazy: in batches, at least doubling, each batch
            // rebuilding the members' networks once)
            std::size_t have = lazy_mc ? 0 : conv_r;
            std::size_t nU = 0;
            for (const char u : inU) nU += u ? 1 : 0;
            const auto need = [&](std::size_t upto) {
              if (have >= upto) return;
              upto = std::min(conv_r, std::max({upto, 2 * have, 2 * nU + 16}));
              const std::vector<std::size_t> fns(order.begin() + static_cast<std::ptrdiff_t>(have), order.begin() + static_cast<std::ptrdiff_t>(upto));
              const auto er = e_rows(fns);
              std::vector<unsigned __int128> acc(conv_r);
              // 2026-12-01: folded every lazy_terms() - 1 products under a wide prime (it threw before)
              const std::size_t fold = f.wide() ? std::max<std::size_t>(1, f.lazy_terms() - 1) : ~std::size_t{0};
              for (std::size_t t = 0; t < fns.size(); ++t) {
                std::fill(acc.begin(), acc.end(), 0);
                std::size_t cnt = 0;
                for (std::size_t j = 0; j < conv_r; ++j) {
                  const std::uint64_t e = er[t][j];
                  if (!e) continue;
                  const std::uint64_t* rt = Rt[j].data();
                  for (std::size_t q = 0; q < conv_r; ++q) acc[q] += static_cast<unsigned __int128>(e) * rt[q];
                  if (++cnt == fold) {
                    for (auto& x : acc) x = f.reduce128(x);
                    cnt = 0;
                  }
                }
                std::vector<std::uint64_t>& row = Minv[fns[t]];
                row.resize(conv_r);
                for (std::size_t q = 0; q < conv_r; ++q) row[q] = f.reduce128(acc[q]);
              }
              have = upto;
            };
            need(1);
            std::vector<char> inJ(conv_r, 0);
            inJ[order[0]] = 1;
            std::vector<char> key_open(conv_nk, 0);
            for (std::size_t col = 0; col < ne; ++col)
              for (std::size_t q = 0; q < cand_open[col].size(); ++q)
                if (cand_open[col][q]) key_open[q] = 1;
            for (std::size_t q = 0; q < conv_nk; ++q) {
              if (!key_open[q]) continue;
              bool hit = false;
              for (std::size_t t = 0; t < have && !hit; ++t) hit = inJ[order[t]] && Minv[order[t]][q];
              for (std::size_t t = 0; t < conv_r && !hit; ++t) {
                need(t + 1);
                if (Minv[order[t]][q]) inJ[order[t]] = 1, hit = true;
              }
            }
            // the keys to solve: probes in that order, each kept when its row of Minv on U raises the rank, until
            // Minv[J_sel][U] is invertible; two more probes check every solution (a wrong candidate elsewhere, or a tall
            // one that was right, fails there and is valued in full). Only while U is a small part of the sector.
            for (std::size_t q = 0; q < conv_nk; ++q)
              if (inU[q]) solve_U.push_back(q);
            if (std::getenv("MQM_GRAM_NO_TALL_SOLVE")) solve_U.clear();  // diagnosis: candidates checked, none solved
            if (!solve_U.empty() && 2 * solve_U.size() + 2 <= conv_r) {
              modp::Echelon ech{&f, solve_U.size(), {}, {}};
              std::vector<char> sel(conv_r, 0);
              for (std::size_t t0 = 0; t0 < conv_r; ++t0) {
                if (J_sel.size() == solve_U.size()) break;
                need(t0 + 1);
                const std::size_t j = order[t0];
                std::vector<std::uint64_t> row(solve_U.size());
                for (std::size_t t = 0; t < solve_U.size(); ++t) row[t] = Minv[j][solve_U[t]];
                if (ech.offer(std::move(row))) J_sel.push_back(j), sel[j] = 1;
              }
              nmod_mat_t Sm;
              nmod_mat_init(Sm, static_cast<slong>(solve_U.size()), static_cast<slong>(solve_U.size()), f.p);
              for (std::size_t t = 0; t < J_sel.size(); ++t)
                for (std::size_t u = 0; u < solve_U.size(); ++u) nmod_mat_entry(Sm, static_cast<slong>(t), static_cast<slong>(u)) = Minv[J_sel[t]][solve_U[u]];
              if (J_sel.size() == solve_U.size() && nmod_mat_inv(Sm, Sm)) {
                Sinv.assign(solve_U.size(), std::vector<std::uint64_t>(solve_U.size(), 0));
                for (std::size_t u = 0; u < solve_U.size(); ++u)
                  for (std::size_t t = 0; t < solve_U.size(); ++t) Sinv[u][t] = nmod_mat_entry(Sm, static_cast<slong>(u), static_cast<slong>(t));
                for (const std::size_t j : J_sel) inJ[j] = 1;
                std::size_t extra = 0;
                for (std::size_t t0 = 0; t0 < conv_r && extra < 2; ++t0)
                  if (!sel[order[t0]]) need(t0 + 1), inJ[order[t0]] = 1, ++extra;
                // Every open key outside U needs a check probe that sees it once U is solved: a wrong candidate at k moves
                // the residual at probe j by delta_k w_jk, w_jk = Minv[j][k] - Minv[j][U] S^-1 Minv[J_sel][k] (zero on J_sel
                // itself). Measured 2026-10-08 SU(3) L11 sector 28: two extra checks were blind to a wrong candidate, the
                // second prime accepted it and no later prime could settle the entry. Probes are added in order until each
                // such key is seen (always possible: a key no other probe saw would make Minv singular).
                const std::size_t nu = solve_U.size();
                std::vector<std::size_t> ks;
                for (std::size_t q = 0; q < conv_nk; ++q)
                  if (key_open[q] && !inU[q]) ks.push_back(q);
                std::vector<std::vector<std::uint64_t>> tk(ks.size(), std::vector<std::uint64_t>(nu, 0));  // S^-1 Minv[J_sel][k]
                for (std::size_t x = 0; x < ks.size(); ++x)
                  for (std::size_t u = 0; u < nu; ++u) {
                    std::uint64_t v = 0;
                    for (std::size_t t = 0; t < nu; ++t) v = f.add(v, f.mul(Sinv[u][t], Minv[J_sel[t]][ks[x]]));
                    tk[x][u] = v;
                  }
                std::vector<char> seen(ks.size(), 0);
                std::size_t nseen = 0;
                const auto sees = [&](std::size_t j) {  // marks the keys probe j sees; whether one was new
                  bool any = false;
                  for (std::size_t x = 0; x < ks.size(); ++x) {
                    if (seen[x]) continue;
                    std::uint64_t w = Minv[j][ks[x]];
                    for (std::size_t u = 0; u < nu; ++u) w = f.sub(w, f.mul(Minv[j][solve_U[u]], tk[x][u]));
                    if (w) seen[x] = 1, ++nseen, any = true;
                  }
                  return any;
                };
                for (std::size_t t0 = 0; t0 < conv_r; ++t0)  // the checks already chosen first
                  if (inJ[order[t0]] && !sel[order[t0]] && !Minv[order[t0]].empty()) sees(order[t0]);
                for (std::size_t t0 = 0; t0 < conv_r && nseen < ks.size(); ++t0) {
                  const std::size_t j = order[t0];
                  if (sel[j] || inJ[j]) continue;
                  need(t0 + 1);
                  if (sees(j)) inJ[j] = 1;
                }
                if (nseen < ks.size()) throw std::logic_error("gram: an open key no probe sees once the tall keys are solved");
              } else {
                solve_U.clear(), J_sel.clear();
              }
              nmod_mat_clear(Sm);
            } else {
              solve_U.clear();
            }
            for (std::size_t j = 0; j < conv_r; ++j)
              if (inJ[j]) probe_J.push_back(j), turn_on(j);
          } else {
            subset = false, probe_on.clear();  // singular modulo this prime: valued in full
          }
          nmod_mat_clear(A);
        }
      }
      if (!subset) cand_c.clear(), cand_open.clear();
    }
    std::vector<std::uint64_t> ev(nq * ne, 0);
    // Per task, what every probe values (independent of the probe): factor a's distinct part pairs (over a-tuples), the
    // other factors' distinct (factor, part pair) values (over b-tuples), the distinct products of those (b keys), and per
    // unit pair its a pair and b key. The probes then fill dense arrays: no lookup per unit pair, no value looked up twice.
    struct TaskPlan {
      const Task::Factor* fa = nullptr;                                 // factor a's (null: none in this task)
      std::vector<std::pair<int, int>> a_pairs;
      std::vector<std::tuple<const Task::Factor*, int, int>> b_vals;
      std::vector<std::vector<std::uint32_t>> b_keys;                   // per key: its b_vals
      std::vector<std::uint32_t> a_of, b_of;                            // per unit pair (gpairs order)
    };
    std::vector<TaskPlan> plans(ts.size());
    for (std::size_t x = 0; x < ts.size(); ++x) {
      const Task& t = tasks[ts[x]];
      TaskPlan& tp = plans[x];
      const auto& pi = part_on[static_cast<std::size_t>(t.block)][static_cast<std::size_t>(t.i)];
      const auto& pj = part_on[static_cast<std::size_t>(t.block)][static_cast<std::size_t>(t.j)];
      const auto fit = t.factors.find(a);
      if (fit != t.factors.end()) tp.fa = &fit->second;
      std::map<std::pair<int, int>, std::uint32_t> a_index;
      std::map<std::tuple<int, int, int>, std::uint32_t> v_index;
      std::map<std::vector<std::uint32_t>, std::uint32_t> k_index;
      for (const auto& [r, s2] : gpairs[static_cast<std::size_t>(t.block)][pair_index(t.block, t.i, t.j)]) {
        const std::pair<int, int> ak = tp.fa ? std::make_pair(pi[r][static_cast<std::size_t>(a)], pj[s2][static_cast<std::size_t>(a)]) : std::make_pair(-1, -1);
        const auto [ait, anew] = a_index.emplace(ak, static_cast<std::uint32_t>(tp.a_pairs.size()));
        if (anew) tp.a_pairs.push_back(ak);
        std::vector<std::uint32_t> key;
        for (const auto& [fi, tf] : t.factors) {
          if (fi == a || (!tf.Li && !tf.Lj)) continue;
          const std::tuple<int, int, int> vk{fi, pi[r][static_cast<std::size_t>(fi)], pj[s2][static_cast<std::size_t>(fi)]};
          const auto [vit, vnew] = v_index.emplace(vk, static_cast<std::uint32_t>(tp.b_vals.size()));
          if (vnew) tp.b_vals.emplace_back(&tf, std::get<1>(vk), std::get<2>(vk));
          key.push_back(vit->second);
        }
        const auto [kit, knew] = k_index.emplace(key, static_cast<std::uint32_t>(tp.b_keys.size()));
        if (knew) tp.b_keys.push_back(key);
        tp.a_of.push_back(ait->second), tp.b_of.push_back(kit->second);
      }
    }
    // ---- Split evaluation (docs/GRAM.md §4.6 E: old's split_gram.py, generically). A task with factor a and ONE other
    // factor b with slots on both sides, and no contracted letters, is valued per split q = m1 + m2 of each probe (m1 on
    // its bra positions, m2 on its ket positions): per half its arrangements grouped by factor a's half tuple u (U1 bra
    // groups, U2 ket groups), b's half vectors summed per group with the arrangements' fermion signs (B on the bra, W on
    // the ket), Kg[u1, u2] factor a's pairing, and G += eps(m1, m2) sum_{u2, c} [sum_{u1} Kg[u1, u2] B[u1, c]] W[u2, c].
    // No value per full b-tuple (the grid's b-tuples are products of the halves' arrangements; measured 2026-10-07, SU(3)
    // L10 sector 26: up to 453,600 per probe, each requested per task and part: 202 s at 4 threads of old's 26.0 s for
    // the whole Gram, whose own X^10 pivots carry 4.47M arrangements). Tables shared by the split's tasks through the half
    // vectors' cache domains. MQM_GRAM_SPLIT=0 turns it off.
    static const bool split_on = gram_on("MQM_GRAM_SPLIT");
    struct SplitSig {
      std::vector<int> bra, ket;     // landed positions, layout order
      std::vector<std::size_t> xs;   // its tasks (indices into ts)
      std::vector<char> csign;       // per plan letter: parity of (bra position, ket position) pairs with the bra after
    };
    std::vector<SplitSig> sigs;
    std::vector<int> sig_of(ts.size(), -1);
    std::vector<const Task::Factor*> fb_of(ts.size(), nullptr);
    // The split only where the grid's work is large (MQM_GRAM_SPLIT_MIN; default: never in an unmixed sector, always in a mixed one): the grid's factor
    // values estimated before any is valued, sum over probes and tasks of a-tuples x a-pairs + b-tuples x b-values.
    // Measured 2026-10-07 SU(2) L12 (4t): the split lost at sectors 26 / 40 (0.52 -> 3.38 s, 1.89 -> 2.68 s; grid values
    // 0.95M / 6.8M) and won at 41 / 43 (14.2M / 52.6M values); SU(3) L10 / L11's split sectors were 3-10x wins.
    static const double split_min = gram_number("MQM_GRAM_SPLIT_MIN", 1e300);  // unmixed: never (SU(2) L12 38.9 vs 41.3 s at 3e7)
    // a mixed sector (a factor kept real) always: its real b values dominate; an unmixed one only from split_min estimated
    // grid values (default never: measured on SU(2) the split gains nothing there)
    const bool unmixed_rule = split_min > 0 && split_min < 1e299;
    bool split_here = split_on && (mixed || split_min <= 0);
    if (split_on && ((!mixed && unmixed_rule) || std::getenv("MQM_GRAM_POINT_STATS"))) {
      std::vector<std::pair<double, double>> qt(nq);
      exact::parallel_for(nq, threads, [&](std::size_t q) {  // the counts only (a grid at a time per thread)
        const GridPivot g = grid_pivot(plan, lay, a, qs[q]);
        qt[q] = {static_cast<double>(g.a_tuples()), static_cast<double>(g.b_tuples())};
      });
      double est_a = 0, est_b = 0;
      for (std::size_t x = 0; x < ts.size(); ++x)
        for (const auto& [na_, nb_] : qt) est_a += na_ * static_cast<double>(plans[x].a_pairs.size()), est_b += nb_ * static_cast<double>(plans[x].b_vals.size());
      const double est = est_a + est_b;
      split_here = mixed || split_min <= 0 || (unmixed_rule && est >= split_min);
      if (std::getenv("MQM_GRAM_POINT_STATS"))
        std::fprintf(stderr, "split rule: sector %zu, grid values estimated %.3g (a %.3g, b %.3g), split %s\n", s, est, est_a, est_b, split_here ? "on" : "off");
    }
    if (split_here) {
      std::map<std::pair<std::vector<int>, std::vector<int>>, int> sidx;
      for (std::size_t x = 0; x < ts.size(); ++x) {
        const Task& t = tasks[ts[x]];
        const TaskPlan& tq = plans[x];
        // contracted pairs too (MQM_GRAM_SPLIT_CON, default on) where every factor carrying them reads the free-legs half vectors
        // (weight basis on both sides): the bra's contracted legs free, the ket's carried through the forms, so the
        // factor's value is their plain pairing, bilinear in each side (the sums and Kg below unchanged)
        static const bool split_con = gram_on("MQM_GRAM_SPLIT_CON");
        // (the real basis too while the contracted legs' table is small: dense there, 64 entries at most per configuration)
        const auto legs_ok = [](const Task::Factor& tf) {
          if (tf.con_bra.empty()) return true;
          if (!split_con || tf.Li->cur != tf.Lj->cur || (tf.Li->P && !tf.Li->weights) || (tf.Lj->P && !tf.Lj->weights)) return false;
          if (tf.Li->cur == 1) return true;
          std::size_t span = 1;
          for (int p : tf.con_bra) span *= static_cast<std::size_t>(tf.Li->part_dim[static_cast<std::size_t>(tf.Li->lay.positions[static_cast<std::size_t>(p)].letter)]);
          return span <= 64;
        };
        if ((!t.pairs.empty() && !split_con) || !tq.fa || !tq.fa->Li || !tq.fa->Lj || !legs_ok(*tq.fa)) continue;
        const Task::Factor* fb = nullptr;
        bool ok = true;
        for (const auto& [fi, tf] : t.factors) {
          if (fi == a || (!tf.Li && !tf.Lj)) continue;
          if (fb || !tf.Li || !tf.Lj || !legs_ok(tf)) ok = false;
          fb = &tf;
        }
        if (!ok || !fb) continue;
        std::vector<int> bp, kp;
        for (int p : t.bra_to)
          if (p >= 0) bp.push_back(p);
        for (int p : t.ket_to)
          if (p >= 0) kp.push_back(p);
        std::sort(bp.begin(), bp.end()), std::sort(kp.begin(), kp.end());
        const auto [sit, sadded] = sidx.emplace(std::make_pair(bp, kp), static_cast<int>(sigs.size()));
        if (sadded) {
          SplitSig S;
          S.bra = bp, S.ket = kp;
          S.csign.assign(plan.letters.size(), 0);
          for (int p : bp)
            for (int p2 : kp) {
              const int l = lay.positions[static_cast<std::size_t>(p)].letter;
              if (l == lay.positions[static_cast<std::size_t>(p2)].letter && plan.letters[static_cast<std::size_t>(l)].fermion && p > p2)
                S.csign[static_cast<std::size_t>(l)] ^= 1;
            }
          sigs.push_back(std::move(S));
        }
        sigs[static_cast<std::size_t>(sit->second)].xs.push_back(x);
        sig_of[x] = sit->second, fb_of[x] = fb;
      }
    }
    // per split task (once per sector): its unit pairs' table keys, deduplicated, for both contraction orders (T: inner
    // the bra's b sums per (a pair, bra part), outer the ket's rows per ket part; S: the mirror), so a split resolves each
    // task's tables once and its unit pairs read them by index (measured 2026-10-07 SU(3) L10 sector 27: map lookups per
    // unit pair and split, 175M of them, were the split's largest cost)
    using InKey = std::tuple<int, int, std::uint32_t, std::uint32_t, int, std::uint32_t>;
    struct SplitKeys {
      std::vector<InKey> in_t, in_s;                          // distinct inner keys
      std::vector<std::uint32_t> gin_t, gin_s;                // their ids over the sector (each order's own)
      std::vector<std::uint32_t> out_t, out_s;                // distinct outer parts (the task's b domain on that side)
      std::vector<std::uint32_t> it_of, is_of, ot_of, os_of;  // per unit pair: indices into the four
    };
    std::vector<SplitKeys> skeys(ts.size());
    for (std::size_t x = 0; x < ts.size(); ++x) {
      if (sig_of[x] < 0) continue;
      const TaskPlan& tq = plans[x];
      const Task::Factor& fa = *tq.fa;
      SplitKeys& K = skeys[x];
      std::map<InKey, std::uint32_t> mt, ms;
      std::map<std::uint32_t, std::uint32_t> mot, mos;
      bool ok = true;
      for (std::size_t e2 = 0; e2 < tq.a_of.size() && ok; ++e2) {
        const auto [ia, ja] = tq.a_pairs[tq.a_of[e2]];
        const std::vector<std::uint32_t>& bkey = tq.b_keys[tq.b_of[e2]];
        if (bkey.size() != 1 || std::get<0>(tq.b_vals[bkey[0]]) != fb_of[x]) {
          ok = false;
          break;
        }
        const auto& [tfb, ib, jb] = tq.b_vals[bkey[0]];
        const InKey kt{fa.xdom, fa.zdom, static_cast<std::uint32_t>(ia), static_cast<std::uint32_t>(ja), tfb->xdom, static_cast<std::uint32_t>(ib)};
        const InKey ks{fa.xdom, fa.zdom, static_cast<std::uint32_t>(ia), static_cast<std::uint32_t>(ja), tfb->zdom, static_cast<std::uint32_t>(jb)};
        const auto at_t = mt.emplace(kt, static_cast<std::uint32_t>(K.in_t.size()));
        if (at_t.second) K.in_t.push_back(kt);
        const auto at_s = ms.emplace(ks, static_cast<std::uint32_t>(K.in_s.size()));
        if (at_s.second) K.in_s.push_back(ks);
        const auto o_t = mot.emplace(static_cast<std::uint32_t>(jb), static_cast<std::uint32_t>(K.out_t.size()));
        if (o_t.second) K.out_t.push_back(static_cast<std::uint32_t>(jb));
        const auto o_s = mos.emplace(static_cast<std::uint32_t>(ib), static_cast<std::uint32_t>(K.out_s.size()));
        if (o_s.second) K.out_s.push_back(static_cast<std::uint32_t>(ib));
        K.it_of.push_back(at_t.first->second), K.is_of.push_back(at_s.first->second);
        K.ot_of.push_back(o_t.first->second), K.os_of.push_back(o_s.first->second);
      }
      if (!ok) {  // a unit pair valued by more than the one b factor: the grid
        sig_of[x] = -1;
        for (SplitSig& S2 : sigs) S2.xs.erase(std::remove(S2.xs.begin(), S2.xs.end(), x), S2.xs.end());
        skeys[x] = SplitKeys{};
      }
    }
    // the inner keys' ids over the sector, per contraction order: a split finds its tables by id (a std::map keyed by the
    // tuples per split before: measured 2026-10-08 SU(3) L10 sector 27, about a fifth of its time)
    std::size_t n_gin = 0;
    {
      std::map<InKey, std::uint32_t> gt, gs;
      for (SplitKeys& K : skeys) {
        for (const InKey& k : K.in_t) K.gin_t.push_back(gt.emplace(k, static_cast<std::uint32_t>(gt.size())).first->second);
        for (const InKey& k : K.in_s) K.gin_s.push_back(gs.emplace(k, static_cast<std::uint32_t>(gs.size())).first->second);
      }
      n_gin = std::max(gt.size(), gs.size());
    }
    bool any_grid = false;
    for (std::size_t x = 0; x < ts.size(); ++x) any_grid = any_grid || sig_of[x] < 0;
    // per plan letter: each flat component's code on factor a (as grid_pivot's)
    std::vector<std::vector<int>> acode(plan.letters.size());
    if (!sigs.empty())
      for (std::size_t l = 0; l < plan.letters.size(); ++l) {
        const std::vector<int> dims = letter_dims(plan, static_cast<int>(l));
        const auto& parts = plan.letters[l].rep.parts;
        int size = 1;
        for (int d : dims) size *= d;
        acode[l].assign(static_cast<std::size_t>(size), 0);
        for (int c = 0; c < size; ++c) {
          int rest = c, ac = 0, ar = 1;
          for (int k = static_cast<int>(dims.size()) - 1; k >= 0; --k) {
            const int v = rest % dims[static_cast<std::size_t>(k)];
            rest /= dims[static_cast<std::size_t>(k)];
            if (parts[static_cast<std::size_t>(k)].factor == a) ac += v * ar, ar *= dims[static_cast<std::size_t>(k)];
          }
          acode[l][static_cast<std::size_t>(c)] = ac;
        }
      }
    // Equality patterns (old's O(d) patterns, docs/GRAM.md §4.6 B) for the split tasks' factor a: an orthogonal factor of
    // odd dimension n read in the real basis, every landed letter with ONE part on it, the vector. Its pairing of the
    // halves' landed vector values t (multilinear in its |t| slots, the open legs paired through an invariant projector)
    // has Kg(g t) = chi(g) Kg(t) for every signed permutation g of the orthonormal coordinates (g or -g lies in SO(n);
    // chi = (-1)^|t| when det g = -1), so a pair (u1, u2) is valued at its first-appearance relabeling. Certified at run
    // time against direct values (the first 64 pairs per factor pair and thread). switch MQM_GRAM_NO_PATTERNS.
    bool apat = false;
    std::vector<int> pdiv(plan.letters.size(), 1);  // per plan letter: its factor-a part's stride in a flat component
    if (!sigs.empty() && !wfs[static_cast<std::size_t>(a)] && plan.restrictions.empty() && !std::getenv("MQM_GRAM_NO_PATTERNS") && lay.positions.size() <= 16) {
      const group::GroupFactor& G = plan.factors[static_cast<std::size_t>(a)];
      apat = (G.type == group::GroupType::so || G.type == group::GroupType::spin) && (G.n & 1) && G.n <= 16;
      for (const auto& pos : lay.positions) {
        const auto& parts = plan.letters[static_cast<std::size_t>(pos.letter)].rep.parts;
        const std::vector<int> dims = letter_dims(plan, pos.letter);
        int on = 0;
        for (std::size_t k = 0; k < parts.size(); ++k) {
          if (parts[k].factor != a) continue;
          ++on;
          if (parts[k].kind != group::RepKind::vector || dims[k] != G.n) apat = false;
          int d = 1;
          for (std::size_t r2 = k + 1; r2 < dims.size(); ++r2) d *= dims[r2];
          pdiv[static_cast<std::size_t>(pos.letter)] = d;
        }
        if (on != 1) apat = false;
      }
    }
    const auto tp = std::chrono::steady_clock::now();
    const std::int64_t half0 = st.half_vectors, fv0 = st.factor_values, comb0 = st.combines;  // the sector's own counts
    std::mutex stats_lock;
    std::int64_t sp_stats[4] = {0, 0, 0, 0};  // profiling (MQM_GRAM_SPLIT_STATS): splits, sum U1 U2, arrangements, split x tasks
    double sp_time[6] = {0, 0, 0, 0, 0, 0};  // profiling: arrange, b sums, coordinates + codes, inner tables, unit pairs, other
    double sp_kg = 0;  // profiling: factor a's value tables inside the inner tables
    // 2026-12-02, build n41: MQM_GRAM_SPLIT_MEM=1 -- the largest split of the sector by what it held at
    // its end, in bytes: b sums (sparse rows), their dense and CSR forms, factor a's value tables (kg), the inner
    // tables at their peak (live after evictions) and all of them made; and the largest of each over the splits
    static const bool split_mem = std::getenv("MQM_GRAM_SPLIT_MEM") != nullptr;
    double sm_top[7] = {0, 0, 0, 0, 0, 0, 0};  // the split of the largest total: total, b sums, dense, csr, kg, inner peak, inner made
    double sm_max[7] = {0, 0, 0, 0, 0, 0, 0};  // each one's largest
    std::int64_t sm_splits = 0;
    // the probes handed out costliest first (their grid tuples), so a sector's last probes are its cheap ones (the pool
    // hands out indices in order; SU(2) L12, 13:30 build: the measured phases left ~a quarter of the probes' thread time
    // unaccounted, idle threads at sector ends being the candidate)
    std::vector<std::size_t> order(nq);
    std::vector<double> probe_cost(nq);  // e17: kept for MQM_GRAM_INNER_SECTORS (the chunks per probe)
    {
      std::vector<double>& cost = probe_cost;
      for (std::size_t q = 0; q < nq; ++q) cost[q] = grid_tuples(plan, a, qs[q]), order[q] = q;
      std::stable_sort(order.begin(), order.end(), [&](std::size_t x, std::size_t y) { return cost[x] > cost[y]; });
      // 2026-11-28 (su3, e18): MQM_GRAM_PROBE_REVERSE=1 -- cheapest first: a second job values a sector's probes from the
      // cheap end while another (costliest first) works from the costly end; their gramrow files, merged, are read back
      // by the run that finishes the sector (SU(3) L12 sector 45 at prime 2)
      if (std::getenv("MQM_GRAM_PROBE_REVERSE")) std::reverse(order.begin(), order.end());
    }
    // 2026-12-02, build n37: (sc, snc) -- of the probe's SPLITS, in the order they are enumerated, this call
    // takes those numbered sc modulo snc, for every split task of the sector; its grid tasks are those of [x0, x1) as
    // before. snc = 1: every split, the split tasks of [x0, x1) (as before n37). A split's work is shared by its
    // tasks (its half vector ids and summed half vectors per group), so chunks of TASKS redo it in every chunk
    // (MQM_GRAM_INNER_SECTORS on SU(4) L10 X:10: 286 s against 192 s; a probe cut in 2 gained 5 %), while a probe's
    // splits are independent sums: chunks of splits share nothing but the thread caches. MQM_GRAM_SPLIT_CHUNKS=0: a
    // chunk is a range of tasks for the split tasks too.
    // (build n39) the grid tasks of [g0, g1); the split tasks of [x0, x1), of their splits the class sc of snc (a probe's
    // items: ranges of its tasks x classes of its splits, run_eval's cut_probe). n37 / n38 gave every chunk of splits
    // every split task.
    const auto eval_probe = [&](std::size_t qi, std::size_t g0, std::size_t g1, std::size_t x0, std::size_t x1, std::uint64_t* out, std::size_t sc, std::size_t snc) {
      double tpiv = 0, tbra = 0, tket = 0, tcomb = 0, thalf = 0, ttr = 0, timg = 0, tcol = 0, tdot = 0;
      double by_k[4] = {0, 0, 0, 0};  // bra + ket vector time by contracted pairs on the factor (0, 1, 2, 3+)
      double twalk = 0;  // profiling: open_entries inside half()
      std::int64_t n_by_k[4] = {0, 0, 0, 0}, e_by_k[4] = {0, 0, 0, 0};
      const auto tg0 = std::chrono::steady_clock::now();
      const GridPivot g = any_grid ? grid_pivot(plan, lay, a, qs[qi]) : GridPivot{};  // split tasks need no grid
      tpiv += since(tg0);
      const std::size_t P = lay.positions.size(), na = g.a_tuples(), nb = g.b_tuples();
      std::int64_t n_half = 0, n_fv = 0, n_comb = 0;
      // B: per factor with orbits, built on first use in this probe: its tuples' (the a-tuples for factor a, else the
      // b-tuples) Weyl representatives (distinct, P flat components each, only that factor's components changed), each
      // tuple's representative, per tuple and position 1 / scale_h(t_p) (h the element taking the tuple to its
      // representative; 1 off the factor), and per landed mask (a task's positions there) each tuple's scalar, their product
      struct ProbeOrbits {
        std::vector<std::uint32_t> rep_of;
        std::vector<int> reps;
        std::vector<std::uint64_t> rinv;
        std::size_t n = 0, nr = 0;
        std::map<std::uint32_t, std::vector<std::uint64_t>> scales;
      };
      std::map<std::size_t, ProbeOrbits> por;
      const auto orbits_of = [&](std::size_t fi) -> ProbeOrbits& {
        const auto pit = por.find(fi);
        if (pit != por.end()) return pit->second;
        ProbeOrbits& R = por[fi];
        const FacOrbits& O = orb[fi];
        const bool side_a = static_cast<int>(fi) == a;
        const std::vector<int>& tuples = side_a ? g.a_rep : g.b_rep;
        R.n = side_a ? na : nb;
        const std::size_t n = O.G->coords.size();
        R.rep_of.resize(R.n);
        R.rinv.assign(R.n * P, 1);
        std::map<std::vector<int>, std::uint32_t> rindex;
        std::vector<std::vector<std::uint64_t>> cols(n, std::vector<std::uint64_t>(P, 0));
        std::vector<std::uint64_t> neg(P);
        std::vector<std::size_t> ord(n);
        std::vector<int> key(n), sgn(n), rc(P);
        for (std::size_t u = 0; u < R.n; ++u) {
          const int* t = tuples.data() + u * P;
          for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t p = 0; p < P; ++p) {
              const APos& ap = O.pos[p];
              cols[i][p] = ap.k < 0 ? 0 : sw.kind(O.G->kinds[static_cast<std::size_t>(ap.k)]).weight[static_cast<std::size_t>((t[p] / ap.div) % ap.dim)][O.G->coords[i]];
            }
            for (std::size_t p = 0; p < P; ++p) neg[p] = f.neg(cols[i][p]);
            sgn[i] = neg < cols[i] ? 1 : 0;
            if (sgn[i]) cols[i].swap(neg);
            ord[i] = i;
          }
          std::stable_sort(ord.begin(), ord.end(), [&](std::size_t x, std::size_t y) { return cols[x] < cols[y]; });
          for (std::size_t i = 0; i < n; ++i) key[i] = static_cast<int>(2 * ord[i]) + sgn[ord[i]];
          std::copy(t, t + P, rc.begin());
          const auto hit = O.G->by_signed.find(key);
          if (hit != O.G->by_signed.end())
            for (std::size_t p = 0; p < P; ++p) {
              const APos& ap = O.pos[p];
              if (ap.k < 0) continue;
              const int c = (t[p] / ap.div) % ap.dim;
              const int c2 = hit->second.perm[static_cast<std::size_t>(ap.k)][static_cast<std::size_t>(c)];
              rc[p] = t[p] + (c2 - c) * ap.div;
              R.rinv[u * P + p] = f.inv(hit->second.scale[static_cast<std::size_t>(ap.k)][static_cast<std::size_t>(c)]);
            }
          const auto [it, added] = rindex.emplace(rc, static_cast<std::uint32_t>(rindex.size()));
          if (added) R.reps.insert(R.reps.end(), rc.begin(), rc.end());
          R.rep_of[u] = it->second;
        }
        R.nr = rindex.size();
        return R;
      };
      const auto scale_of = [&](ProbeOrbits& R, std::uint32_t mask) -> const std::vector<std::uint64_t>& {
        auto it = R.scales.find(mask);
        if (it != R.scales.end()) return it->second;
        std::vector<std::uint64_t> sc(R.n, 1);
        for (std::size_t u = 0; u < R.n; ++u)
          for (std::size_t p = 0; p < P; ++p)
            if ((mask >> p) & 1u) sc[u] = f.mul(sc[u], R.rinv[u * P + p]);
        return R.scales.emplace(mask, std::move(sc)).first->second;
      };
      // half vectors (bras, over the conjugate field) and projected kets z = (D P (x) omega) y, by (cache domain, part,
      // the free positions' factor values packed); factor values by (x, z)
      // the caches persist on the thread across probes and sectors of this call (a half vector at one sub-tuple serves
      // every probe that meets it), bounded by their entries
      thread_local ThreadCache tc;
      // a thread's caches (half vectors, factor values, the columns it read) are bounded: 2^23 entries, about 256 MB
      // fresh per landed sector (sectors seldom share a sub-tuple) and bounded within one (2^22 entries)
      if (tc.call != call || tc.sector != s || tc.entries > thread_cache_bound()) tc.reset(call), tc.sector = s;
      auto& xi = tc.xi;
      auto& zi = tc.zi;
      auto& xv = tc.xv;
      auto& zv = tc.zv;
      auto& fv = tc.fv;
      std::vector<int> cc, freep, partp;
      std::vector<MonomialNetwork::OpenPiece> pieces;
      Accumulator hacc, zacc;
      std::vector<int> val;
      std::vector<std::size_t> sel;
      // the half vector of part idx of L (side 1: the bra) with the positions `fix` at the landed components `comp` and
      // the contracted positions `con` and the open letters free: per piece its nonzero free values (sparse joins), the
      // product over pieces keyed by the open letters' monomial (a fermion letter's sign of sorting) and the contracted
      // values
      const auto half_core = [&](const FactorLib& L, std::uint32_t idx, int side, const std::vector<std::pair<int, int>>& fix,
                            const int* comp, const std::vector<int>& con, SparseVec& out) {
        ++n_half;
        // a filtered part (docs/GRAM.md §4.5 A): the coefficients whose sign under the involution is the target, the
        // product of its eigenvalues over the fixed components (here) and the free contracted values (per entry)
        const std::uint32_t code = idx & 3u;
        idx >>= 2;
        const MonomialNetwork& net = L.net(side, idx);
        const std::uint64_t target = code == 2 ? f.neg(1) : 1;
        std::uint64_t eta_fixed = 1;
        if (code)
          for (const auto& [p, landed] : fix) {
            const int letter = L.lay.positions[static_cast<std::size_t>(p)].letter;
            const auto& et = L.eta[static_cast<std::size_t>(letter)];
            if (!et.empty()) eta_fixed = f.mul(eta_fixed, et[static_cast<std::size_t>(factor_value(L, letter, comp[landed]))]);
          }
        cc.assign(L.lay.positions.size(), 0);
        for (const auto& [p, landed] : fix) cc[static_cast<std::size_t>(p)] = comp[landed];
        freep.clear();
        for (int p : con) freep.push_back(p);
        for (std::size_t k = 0; k < L.open_letter.size(); ++k) freep.push_back(static_cast<int>(L.n_content + k));
        out.clear();
        const auto th0 = clk();
        struct Tally {
          const FactorLib& L;
          std::chrono::steady_clock::time_point t;
          SparseVec& out;
          ~Tally() {
            const_cast<FactorLib&>(L).halves += 1;
            const_cast<FactorLib&>(L).half_entries += static_cast<std::int64_t>(out.size());
            const_cast<FactorLib&>(L).half_ns += std::chrono::duration_cast<std::chrono::nanoseconds>(clk() - t).count();
          }
        } tally{L, th0, out};
        const auto tw0 = clk();
        const std::uint64_t c0 = net.open_entries(cc, freep, pieces);
        twalk += since(tw0);
        if (!c0) return;
        const std::size_t m = open_slots(L);
        val.assign(L.lay.positions.size(), 0);
        sel.assign(pieces.size(), 0);
        hacc.clear();
        while (true) {
          std::uint64_t w = c0;
          for (std::size_t q = 0; q < pieces.size(); ++q) {
            const auto& op = pieces[q];
            const std::size_t e = sel[q], ns = op.slots.size();
            w = f.mul(w, op.weights[e]);
            for (std::size_t s2 = 0; s2 < ns; ++s2) val[static_cast<std::size_t>(op.slots[s2].first)] = op.values[e * ns + s2];
          }
          Key key = 0;
          bool neg = false, zero = false;
          std::size_t slot = 0;
          for (std::size_t l = 0; l < L.letters.size() && !zero; ++l) {
            int c[32];
            std::size_t n = 0;
            for (std::size_t k = 0; k < L.open_letter.size(); ++k)
              if (static_cast<std::size_t>(L.open_letter[k]) == l) c[n++] = val[L.n_content + k];
            if (L.letters[l].fermion)
              for (std::size_t x = 0; x < n && !zero; ++x)
                for (std::size_t y = x + 1; y < n; ++y) {
                  if (c[x] == c[y]) { zero = true; break; }
                  if (c[x] > c[y]) neg = !neg;
                }
            std::sort(c, c + n);
            for (std::size_t i = 0; i < n; ++i) key = with_slot(key, slot++, c[i]);
          }
          if (!zero && code) {
            std::uint64_t e = eta_fixed;
            for (int p : con) {
              const auto& et = L.eta[static_cast<std::size_t>(L.lay.positions[static_cast<std::size_t>(p)].letter)];
              if (!et.empty()) e = f.mul(e, et[static_cast<std::size_t>(val[static_cast<std::size_t>(p)])]);
            }
            for (std::size_t k = 0; k < L.open_letter.size(); ++k) {  // the open slots (J fixes each open letter here)
              const auto& et = L.eta[NL + static_cast<std::size_t>(L.open_letter[k])];
              if (!et.empty()) e = f.mul(e, et[static_cast<std::size_t>(val[L.n_content + k])]);
            }
            zero = e != target;
          }
          if (!zero) {
            for (std::size_t q = 0; q < con.size(); ++q) key = with_slot(key, m + q, val[static_cast<std::size_t>(con[q])]);
            hacc.add(f, key, neg ? f.neg(w) : w);
          }
          std::size_t q = 0;
          while (q < pieces.size() && ++sel[q] == pieces[q].weights.size()) sel[q++] = 0;
          if (q == pieces.size()) break;
        }
        hacc.extract(out);
      };
      // A filtered part on a factor the landed sector reads in the WEIGHT basis (MQM_GRAM_GAUGE_FULL, default on): J is
      // monomial there (FactorLib::jw_*), so (1 + t J) / 2 x at the fixed components c is (x(c) + t (J x)(c)) / 2 with
      // (J x)(c, m) = prod_p s(c_p) prod_k s(m_k) sgn(pi_m) x(Jc, sort(img m)), pi_m sorting img(m) within each fermion
      // open letter; the sign taken at the target (checked against the real-basis checksums on every model).
      std::vector<int> jc;
      const std::uint64_t inv_two = f.inv(2);  // the filters' 1/2, once
      const auto half = [&](const FactorLib& L, std::uint32_t idx, int side, const std::vector<std::pair<int, int>>& fix,
                            const int* comp, const std::vector<int>& con, SparseVec& out) {
        if (!(idx & 3u) || L.cur != 1 || L.jw_img[side].empty()) return half_core(L, idx, side, fix, comp, con, out);
        const std::uint64_t t = (idx & 3u) == 2 ? f.neg(1) : 1;
        const std::uint32_t plain = idx & ~3u;
        const auto& img = L.jw_img[side];
        const auto& sgn = L.jw_sign[side];
        const auto sgn_of = [&](std::size_t l, int v) { return sgn[l][static_cast<std::size_t>(v)]; };
        SparseVec x1, x2;
        half_core(L, plain, side, fix, comp, con, x1);
        // the fixed components' images (only this factor's part moves) and their signs
        jc.assign(comp, comp + P);
        std::uint64_t sfix = 1;
        for (const auto& [p, landed] : fix) {
          const std::size_t l = static_cast<std::size_t>(L.lay.positions[static_cast<std::size_t>(p)].letter);
          if (l >= img.size() || img[l].empty()) continue;
          const int v = factor_value(L, static_cast<int>(l), comp[landed]);
          sfix = f.mul(sfix, sgn_of(l, v));
          jc[static_cast<std::size_t>(landed)] = comp[landed] + (img[l][static_cast<std::size_t>(v)] - v) * L.part_div[l];
        }
        half_core(L, plain, side, fix, jc.data(), con, x2);
        // x2's entries moved to their targets: per open letter its sorted values d -> m = sort(img d), the value times
        // prod s(m_k) and the sign of sorting img(m)
        out = std::move(x1);
        const std::uint64_t half_t = f.mul(t, sfix);
        for (const auto& [key, val] : x2) {
          Key nk = 0;
          std::uint64_t w = f.mul(half_t, val);
          std::size_t slot = 0;
          for (std::size_t lo = 0; lo < L.letters.size(); ++lo) {
            const std::size_t al = NL + lo;
            int d[32], m[32], im[32];
            std::size_t n = 0;
            for (std::size_t k = 0; k < L.open_letter.size(); ++k)
              if (static_cast<std::size_t>(L.open_letter[k]) == lo) d[n] = slot_of(key, slot + n), ++n;
            const bool mapped = al < img.size() && !img[al].empty();
            for (std::size_t i = 0; i < n; ++i) m[i] = mapped ? img[al][static_cast<std::size_t>(d[i])] : d[i];
            std::sort(m, m + n);
            if (mapped) {
              for (std::size_t i = 0; i < n; ++i) w = f.mul(w, sgn_of(al, m[i])), im[i] = img[al][static_cast<std::size_t>(m[i])];
              if (L.letters[lo].fermion) {
                bool neg = false;
                for (std::size_t x = 0; x < n; ++x)
                  for (std::size_t y = x + 1; y < n; ++y) neg = neg != (im[x] > im[y]);
                if (neg) w = f.neg(w);
              }
            }
            for (std::size_t i = 0; i < n; ++i) nk = with_slot(nk, slot + i, m[i]);
            slot += n;
          }
          // the free contracted legs (above the open slots): each value to its image, the sign at the target as the fixed
          // components' (J x)(c, t) = s(t) x(Jc, img t)
          for (std::size_t q = 0; q < con.size(); ++q) {
            const std::size_t l = static_cast<std::size_t>(L.lay.positions[static_cast<std::size_t>(con[q])].letter);
            int tv = slot_of(key, slot + q);
            if (l < img.size() && !img[l].empty()) tv = img[l][static_cast<std::size_t>(tv)], w = f.mul(w, sgn_of(l, tv));
            nk = with_slot(nk, slot + q, tv);
          }
          out.emplace_back(nk, w);
        }
        normalize(f, out);
        const std::uint64_t inv2 = inv_two;
        for (auto& e : out) e.second = f.mul(e.second, inv2);
      };
      const auto sub_of = [&](const FactorLib& L, const std::vector<std::pair<int, int>>& fix, const int* comp) {
        Key k = 0;
        for (std::size_t q = 0; q < fix.size(); ++q)
          k = with_slot(k, q, factor_value(L, L.lay.positions[static_cast<std::size_t>(fix[q].first)].letter, comp[fix[q].second]));
        return k;
      };
      SparseVec y;
      // A half vector of a factor with open letters in weight coordinates (docs/GRAM.md §4.2), unless its pairing is the
      // identity: per entry (contracted values c, real monomial a), a's column on that side keyed by c (moved below the
      // open slots) above 32 bits of coordinate. The bra's are U* T x; the ket's H U T y, its contracted values first
      // carried through the bracket's forms (images). Without coordinates the ket is (D (x) omega) y on raw keys.
      const auto coords_of = [](const FactorLib& L) { return L.weights; };
      // a real monomial's column on a side, through this thread's cache (no lock per entry)
      const auto column_of = [&](const FactorLib& L, int side, Key a) -> const OpenCoordinates::Column& {
        const CacheKey ck{side, L.cid, a};
        auto it = tc.cols.find(ck);
        if (it == tc.cols.end()) {
          it = tc.cols.emplace(ck, L.wbasis ? L.C->wcolumn(side, a) : L.C->column(side, a)).first;  // docs/GRAM.md §4.5 F
          tc.entries += it->second->size() + 2;
        }
        return *it->second;
      };
      const auto x_index = [&](const Task::Factor& tf, std::uint32_t ia, const int* comp) {
        const CacheKey ck{tf.xdom, ia, sub_of(*tf.Li, tf.fix_bra, comp)};
        auto it = xi.find(ck);
        if (it != xi.end()) return it->second;
        SparseVec x;
        const auto tx0 = clk();
        {
          const auto th = clk();
          half(*tf.Li, ia, 1, tf.fix_bra, comp, tf.con_bra, x);
          thalf += since(th);
        }
        const auto tt0 = clk();
        if (coords_of(*tf.Li)) {
          const FactorLib& L = *tf.Li;
          const std::size_t m = L.C->slots();
          const Key open_mask = (Key{1} << (5 * m)) - 1;
          // entries come sorted, so each contracted configuration's are consecutive: one dense accumulation each
          SparseVec out;
          for (std::size_t i = 0; i < x.size();) {
            const Key c = x[i].first >> (5 * m);
            for (; i < x.size() && (x[i].first >> (5 * m)) == c; ++i) {
              const auto& col = column_of(L, 1, x[i].first & open_mask);
              tc.dacc.reserve(L.C->coordinates(), f);
              for (const auto& [id, cv] : col) tc.dacc.add(id, x[i].second, cv);
            }
            tc.dacc.extract(f, c << 32, out);
          }
          x = std::move(out);
        }
        ttr += since(tt0);
        tbra += since(tx0);
        by_k[std::min<std::size_t>(tf.con_bra.size(), 3)] += since(tx0), ++n_by_k[std::min<std::size_t>(tf.con_bra.size(), 3)], e_by_k[std::min<std::size_t>(tf.con_bra.size(), 3)] += static_cast<std::int64_t>(x.size());
        tc.entries += x.size() + 1;
        xv.push_back(std::move(x));
        return xi.emplace(ck, static_cast<std::uint32_t>(xv.size() - 1)).first->second;
      };
      const auto z_index = [&](const Task::Factor& tf, std::uint32_t ja, const int* comp) {
        const CacheKey ck{tf.zdom, ja, sub_of(*tf.Lj, tf.fix_ket, comp)};
        auto it = zi.find(ck);
        if (it != zi.end()) return it->second;
        const auto tz0 = clk();
        {
          const auto th = clk();
          half(*tf.Lj, ja, 0, tf.fix_ket, comp, tf.con_ket, y);
          thalf += since(th);
        }
        const FactorLib& L = *tf.Lj;
        const bool coords = coords_of(L);
        const std::size_t m = open_slots(L), k = tf.con_ket.size();
        const Key open_mask = m ? ((Key{1} << (5 * m)) - 1) : Key{0};
        SparseVec z;
        // the ket's entries with their contracted values in `y` (raw keys) or `raw` (coordinates: each contracted
        // configuration's consecutive entries accumulated densely), then carried through the bracket's forms
        SparseVec raw;
        const SparseVec* in = &y;
        std::size_t shift = m;  // where the contracted values sit in the keys of *in
        const auto tt1 = clk();
        if (coords && tf.delta) {
          // the forms relabel each contracted configuration c as c' (one bra value per slot, injectively) with a
          // weight: each configuration's entries go straight to c' (keys unique, unsorted: the ket is only scattered)
          for (std::size_t i = 0; i < y.size();) {
            const Key c = y[i].first >> (5 * m);
            std::size_t j = i;
            while (j < y.size() && (y[j].first >> (5 * m)) == c) ++j;
            Key cp = 0;
            std::uint64_t wc = 1;
            for (std::size_t q = 0; q < k && wc; ++q) {
              const auto& ims = tf.images[q][static_cast<std::size_t>(slot_of(c, q))];
              if (ims.empty()) wc = 0;
              else cp = with_slot(cp, q, ims[0].first), wc = f.mul(wc, ims[0].second);
            }
            if (wc) {
              for (; i < j; ++i) {
                const auto& col = column_of(L, 0, y[i].first & open_mask);
                tc.dacc.reserve(L.C->coordinates(), f);
                const std::uint64_t v = f.mul(y[i].second, wc);
                for (const auto& [id, cv] : col) tc.dacc.add(id, v, cv);
              }
              tc.dacc.extract(f, cp << 32, z);
            }
            i = j;
          }
          ttr += since(tt1);
          tket += since(tz0);
          by_k[std::min<std::size_t>(k, 3)] += since(tz0), ++n_by_k[std::min<std::size_t>(k, 3)], e_by_k[std::min<std::size_t>(k, 3)] += static_cast<std::int64_t>(z.size());
          const_cast<FactorLib&>(L).kets += 1;
          const_cast<FactorLib&>(L).ket_entries += static_cast<std::int64_t>(z.size());
          const_cast<FactorLib&>(L).ket_ns += static_cast<std::int64_t>(1e9 * since(tz0));
          tc.entries += z.size() + 1;
          zv.push_back(std::move(z));
          return zi.emplace(ck, static_cast<std::uint32_t>(zv.size() - 1)).first->second;
        }
        if (coords) {
          for (std::size_t i = 0; i < y.size();) {
            const Key c = y[i].first >> (5 * m);
            for (; i < y.size() && (y[i].first >> (5 * m)) == c; ++i) {
              const auto& col = column_of(L, 0, y[i].first & open_mask);
              tc.dacc.reserve(L.C->coordinates(), f);
              for (const auto& [id, cv] : col) tc.dacc.add(id, y[i].second, cv);
            }
            tc.dacc.extract(f, c << 32, raw);
          }
          in = &raw, shift = 0;
        }
        ttr += since(tt1);
        const auto ti0 = clk();
        const Key low_mask = coords ? ((Key{1} << 32) - 1) : open_mask;
        if (coords && k == 0) {
          z = std::move(raw);
        } else {
          zacc.clear();
          std::vector<std::size_t> sel(k, 0);
          for (const auto& [ky, vy] : *in) {
            const Key c = coords ? (ky >> 32) : (ky >> (5 * m));
            bool empty = false;
            for (std::size_t q = 0; q < k && !empty; ++q) empty = tf.images[q][static_cast<std::size_t>(slot_of(c, q))].empty();
            if (empty) continue;
            const Key a = ky & low_mask;
            // raw keys: D at a (identity), or P's real column at a with D folded in (P built by its Casimir product)
            const bool krylov = !coords && L.P && !L.P->identity();
            const std::uint64_t dw = !coords && L.P && !krylov ? L.P->packed_weight(a) : 1;
            std::shared_ptr<const OpenProjector::PackedColumn> pcol;
            if (krylov) pcol = L.P->packed_column(a);
            std::fill(sel.begin(), sel.end(), 0);
            while (true) {
              Key base = 0;
              std::uint64_t w = f.mul(vy, dw);
              for (std::size_t q = 0; q < k; ++q) {
                const auto& im = tf.images[q][static_cast<std::size_t>(slot_of(c, q))][sel[q]];
                base = with_slot(base, q, im.first);
                w = f.mul(w, im.second);
              }
              if (krylov) {
                const Key hi = base << (5 * shift);
                for (const auto& [alpha, pw] : *pcol) zacc.add(f, alpha | hi, f.mul(w, pw));
              } else {
                zacc.add(f, a | (coords ? base << 32 : base << (5 * shift)), w);
              }
              std::size_t q = 0;
              while (q < k && ++sel[q] == tf.images[q][static_cast<std::size_t>(slot_of(c, q))].size()) sel[q++] = 0;
              if (q == k) break;
            }
          }
          zacc.extract(z);
        }
        timg += since(ti0);
        tket += since(tz0);
        const_cast<FactorLib&>(L).kets += 1;
        const_cast<FactorLib&>(L).ket_entries += static_cast<std::int64_t>(z.size());
        const_cast<FactorLib&>(L).ket_ns += static_cast<std::int64_t>(1e9 * since(tz0));
        tc.entries += z.size() + 1;
        zv.push_back(std::move(z));
        return zi.emplace(ck, static_cast<std::uint32_t>(zv.size() - 1)).first->second;
      };
      // An open vector (entries of one contracted configuration, open keys) in the pairing's representation: weight
      // coordinates (bra U' T' x, ket H U T y); else the bra raw and the ket as D P y (P's real columns) or D y
      SparseVec tmp_open;
      const auto transform_open = [&](const FactorLib& L, int side, const SparseVec& in, std::size_t lo, std::size_t hi,
                                      Key open_mask, SparseVec& out) {
        out.clear();
        if (L.weights) {
          for (std::size_t i = lo; i < hi; ++i) {
            const auto& col = column_of(L, side, in[i].first & open_mask);
            tc.dacc.reserve(L.C->coordinates(), f);
            for (const auto& [id, cv] : col) tc.dacc.add(id, in[i].second, cv);
          }
          tc.dacc.extract(f, Key{0}, out);
          return;
        }
        if (side == 1 || !L.P) {
          for (std::size_t i = lo; i < hi; ++i) out.emplace_back(in[i].first & open_mask, in[i].second);
          normalize(f, out);
          return;
        }
        zacc.clear();
        for (std::size_t i = lo; i < hi; ++i) {
          const Key a = in[i].first & open_mask;
          if (L.P->identity()) {
            zacc.add(f, a, f.mul(in[i].second, L.P->packed_weight(a)));
          } else {
            const auto pcol = L.P->packed_column(a);
            for (const auto& [alpha, pw] : *pcol) zacc.add(f, alpha, f.mul(in[i].second, pw));
          }
        }
        zacc.extract(out);
      };
      // The contracted legs' configurations where a part (its fixed legs at comp) is nonzero for some open value: the
      // part contracted with random vectors on its open legs, the contracted legs left open (modp::contract_open), two
      // independent draws (a configuration with a nonzero part is missed with probability about p^-2; an extra one only
      // costs a vector)
      const auto marginal = [&](const FactorLib& L, std::uint32_t idx, int side, const std::vector<std::pair<int, int>>& fix,
                                const int* comp, const std::vector<int>& con) {
        std::set<Key> seen;
        for (int draw = 0; draw < 2; ++draw) {
          std::vector<modp::Tensor> net;
          // the sector's basis (the fixed legs' components); a filtered part's configurations are among the part's own
          std::vector<modp::Tensor> part = L.nodes[L.cur][side][idx >> 2];
          std::map<int, int> to;
          int next = 0;
          const auto map_label = [&](int l) {
            auto it = to.find(l);
            if (it == to.end()) it = to.emplace(l, next++).first;
            return it->second;
          };
          for (modp::Tensor& nd : part) {
            for (int& l : nd.labels) l = map_label(l);
            net.push_back(std::move(nd));
          }
          const auto leg = [&](int p) {
            const int letter = L.lay.positions[static_cast<std::size_t>(p)].letter;
            return map_label(L.lay.positions[static_cast<std::size_t>(p)].labels[static_cast<std::size_t>(L.part_of_letter[static_cast<std::size_t>(letter)])]);
          };
          for (const auto& [p, landed] : fix) {
            const int letter = L.lay.positions[static_cast<std::size_t>(p)].letter;
            modp::Tensor one;
            one.labels = {leg(p)};
            one.dims = {L.part_dim[static_cast<std::size_t>(letter)]};
            one.data.assign(static_cast<std::size_t>(one.dims[0]), 0);
            one.data[static_cast<std::size_t>(factor_value(L, letter, comp[landed]))] = 1;
            net.push_back(std::move(one));
          }
          modp::Rng rng(0x6D617267696E616Cull ^ (static_cast<std::uint64_t>(draw) << 40));
          for (std::size_t k2 = 0; k2 < L.open_letter.size(); ++k2) {
            int d = 1;
            for (int x : letter_dims(L.aug, static_cast<int>(NL) + L.open_letter[k2])) d *= x;
            modp::Tensor r;
            r.labels = {map_label(L.lay.positions[L.n_content + k2].labels[0])};
            r.dims = {d};
            r.data.resize(static_cast<std::size_t>(d));
            for (auto& v : r.data) v = 1 + rng.below(f.p - 1);
            net.push_back(std::move(r));
          }
          std::vector<int> open;
          for (int p : con) open.push_back(leg(p));
          const modp::Tensor T = modp::contract_open(f, std::move(net), open);
          for (std::size_t e = 0; e < T.data.size(); ++e) {
            if (!T.data[e]) continue;
            Key c = 0;
            std::size_t rest = e;
            for (std::size_t q = T.dims.size(); q-- > 0;) {
              c = with_slot(c, q, static_cast<int>(rest % static_cast<std::size_t>(T.dims[q])));
              rest /= static_cast<std::size_t>(T.dims[q]);
            }
            seen.insert(c);
          }
        }
        return std::vector<Key>(seen.begin(), seen.end());
      };
      // A factor with contracted pairs and a fixed position, in the weight basis on both sides: its half vectors keep the
      // contracted legs free (keyed by their values, the ket carried through the bracket forms) and pair in one batched
      // dot, sparse there by weight conservation (measured SU(2) L13, 13:30 build: 77M of the 127M half vectors were the
      // driver / follower path's). In the real basis such a table is dense (16^4 9^4 entries at SU(2) L11): driver /
      // follower below. Measurement switch MQM_GRAM_CONTRACTED=driver forces the latter.
      static const bool force_driver = std::getenv("MQM_GRAM_CONTRACTED") && std::string(std::getenv("MQM_GRAM_CONTRACTED")) == "driver";
      const auto free_legs = [&](const Task::Factor& tf) {
        return !force_driver && tf.Li->cur == 1 && tf.Lj->cur == 1 && (!tf.Li->P || tf.Li->weights) && (!tf.Lj->P || tf.Lj->weights);
      };
      // A factor with contracted pairs: the side with more fixed positions (the driver) lists the contracted
      // configurations c where it is nonzero -- its half vector with those legs free when that table is small (2^20 free
      // entries at most), else from its marginal -- each with its open vector; per c the other side (the follower) is
      // valued with its contracted legs fixed at c's images under the bracket's forms (open legs only, cached), and the
      // two are paired. Never a table over every configuration (measured: pieces of 16^4 9^4 free entries at SU(2) L11)
      std::vector<int> comp_ext;
      std::vector<std::pair<int, int>> fix_ext;
      const auto contracted_value = [&](const Task::Factor& tf, int ia, int ja, const int* comp) -> std::uint64_t {
        const bool kd = tf.ket_drives;
        const FactorLib& Ld = kd ? *tf.Lj : *tf.Li;
        const FactorLib& Lf = kd ? *tf.Li : *tf.Lj;
        const std::uint32_t pd = static_cast<std::uint32_t>(kd ? ja : ia), pf = static_cast<std::uint32_t>(kd ? ia : ja);
        const auto& fixd = kd ? tf.fix_ket : tf.fix_bra;
        const auto& fixf = kd ? tf.fix_bra : tf.fix_ket;
        const auto& cond = kd ? tf.con_ket : tf.con_bra;
        const auto& conf = kd ? tf.con_bra : tf.con_ket;
        const int domd = kd ? tf.zdom : tf.xdom, domf = kd ? tf.xdom : tf.zdom;
        const int sided = kd ? 0 : 1, sidef = kd ? 1 : 0;
        const std::size_t np = P;  // the landed layout's positions (comp's length)
        const std::size_t k = cond.size();
        const std::size_t md = open_slots(Ld), mf = open_slots(Lf);
        const Key maskd = md ? ((Key{1} << (5 * md)) - 1) : Key{0}, maskf = mf ? ((Key{1} << (5 * mf)) - 1) : Key{0};
        const CacheKey rk{domd, pd, sub_of(Ld, fixd, comp)};
        auto rit = tc.ri.find(rk);
        if (rit == tc.ri.end()) {
          std::vector<std::pair<Key, SparseVec>> groups;
          double span = 1;  // the driver's free table: its contracted legs and open slots (plain)
          for (int p : cond) span *= static_cast<double>(Ld.part_dim[static_cast<std::size_t>(Ld.lay.positions[static_cast<std::size_t>(p)].letter)]);
          for (std::size_t q = 0; q < Ld.open_letter.size(); ++q) {
            int d = 1;
            for (int x : letter_dims(Ld.aug, static_cast<int>(NL) + Ld.open_letter[q])) d *= x;
            span *= static_cast<double>(d);
          }
          static const double limit = std::getenv("MQM_GRAM_MARGINAL_SPAN") ? std::atof(std::getenv("MQM_GRAM_MARGINAL_SPAN")) : static_cast<double>(std::size_t{1} << 20);  // override (checks)
          const auto th = clk();
          if (span <= limit) {
            SparseVec D0;
            half(Ld, pd, sided, fixd, comp, cond, D0);
            for (std::size_t i = 0; i < D0.size();) {
              const Key c = D0[i].first >> (5 * md);
              std::size_t j = i;
              while (j < D0.size() && (D0[j].first >> (5 * md)) == c) ++j;
              SparseVec t;
              transform_open(Ld, sided, D0, i, j, maskd, t);
              tc.entries += t.size() + 1;
              if (!t.empty()) groups.emplace_back(c, std::move(t));
              i = j;
            }
          } else {
            // a part filtered in the weight basis: J moves the fixed components, so its configurations are the plain part's
            // at comp and the images of the plain part's at J comp
            std::vector<Key> cfg = marginal(Ld, pd, sided, fixd, comp, cond);
            if ((pd & 3u) && Ld.cur == 1 && !Ld.jw_img[sided].empty()) {
              const auto& img = Ld.jw_img[sided];
              std::vector<int> jcm(comp, comp + np);
              for (const auto& [p, landed] : fixd) {
                const std::size_t l = static_cast<std::size_t>(Ld.lay.positions[static_cast<std::size_t>(p)].letter);
                if (l >= img.size() || img[l].empty()) continue;
                const int v = factor_value(Ld, static_cast<int>(l), comp[landed]);
                jcm[static_cast<std::size_t>(landed)] = comp[landed] + (img[l][static_cast<std::size_t>(v)] - v) * Ld.part_div[l];
              }
              for (const Key c : marginal(Ld, pd, sided, fixd, jcm.data(), cond)) {
                Key t = 0;
                for (std::size_t q = 0; q < k; ++q) {
                  const std::size_t l = static_cast<std::size_t>(Ld.lay.positions[static_cast<std::size_t>(cond[q])].letter);
                  const int dv = slot_of(c, q);
                  t = with_slot(t, q, l < img.size() && !img[l].empty() ? img[l][static_cast<std::size_t>(dv)] : dv);
                }
                cfg.push_back(t);
              }
              std::sort(cfg.begin(), cfg.end());
              cfg.erase(std::unique(cfg.begin(), cfg.end()), cfg.end());
            }
            for (const Key c : cfg) {
              comp_ext.assign(comp, comp + np);
              fix_ext = fixd;
              for (std::size_t q = 0; q < k; ++q) {
                const int p = cond[q];
                const int letter = Ld.lay.positions[static_cast<std::size_t>(p)].letter;
                comp_ext.push_back(slot_of(c, q) * Ld.part_div[static_cast<std::size_t>(letter)]);
                fix_ext.emplace_back(p, static_cast<int>(np + q));
              }
              SparseVec raw, t;
              half(Ld, pd, sided, fix_ext, comp_ext.data(), {}, raw);
              transform_open(Ld, sided, raw, 0, raw.size(), maskd, t);
              tc.entries += t.size() + 1;
              if (!t.empty()) groups.emplace_back(c, std::move(t));
            }
          }
          thalf += since(th);
          tc.rv.emplace_back();
          tc.rt.push_back(std::move(groups));
          rit = tc.ri.emplace(rk, static_cast<std::uint32_t>(tc.rt.size() - 1)).first;
        }
        const std::uint32_t rid = rit->second;
        const auto tcon0 = clk();
        struct ConTally {
          const FactorLib& L;
          std::chrono::steady_clock::time_point t;
          ~ConTally() { const_cast<FactorLib&>(L).con_ns += std::chrono::duration_cast<std::chrono::nanoseconds>(clk() - t).count(); }
        } con_tally{Ld, tcon0};
        const_cast<FactorLib&>(Ld).con_calls += 1;
        const_cast<FactorLib&>(Ld).con_drv_entries += static_cast<std::int64_t>(tc.rt[rid].size());
        const Key subf = sub_of(Lf, fixf, comp);
        const ValueKey vk{rid, domf, pf, subf};
        const auto vit = tc.kv.find(vk);
        if (vit != tc.kv.end()) return vit->second;
        ++n_fv;
        const auto tt0 = clk();
        const auto& maps = kd ? tf.images : tf.inv_images;  // driver value -> follower values
        std::uint64_t total = 0;
        std::vector<std::size_t> sel(k, 0);
        for (const auto& [c, dvec] : tc.rt[rid]) {
          bool empty = false;
          for (std::size_t q = 0; q < k && !empty; ++q) empty = maps[q][static_cast<std::size_t>(slot_of(c, q))].empty();
          if (empty) continue;
          std::fill(sel.begin(), sel.end(), 0);
          while (true) {
            // the follower's contracted values and the forms' weight
            comp_ext.assign(comp, comp + np);
            fix_ext = fixf;
            std::uint64_t w = 1;
            for (std::size_t q = 0; q < k; ++q) {
              const auto& im = maps[q][static_cast<std::size_t>(slot_of(c, q))][sel[q]];
              const int p = conf[q];
              const int letter = Lf.lay.positions[static_cast<std::size_t>(p)].letter;
              comp_ext.push_back(im.first * Lf.part_div[static_cast<std::size_t>(letter)]);
              fix_ext.emplace_back(p, static_cast<int>(np + q));
              w = f.mul(w, im.second);
            }
            const CacheKey fk{domf, pf, sub_of(Lf, fix_ext, comp_ext.data())};
            auto cit = tc.ci.find(fk);
            if (cit == tc.ci.end()) {
              SparseVec raw, tv;
              const_cast<FactorLib&>(Lf).con_fol += 1;
              const auto th = clk();
              half(Lf, pf, sidef, fix_ext, comp_ext.data(), {}, raw);
              thalf += since(th);
              transform_open(Lf, sidef, raw, 0, raw.size(), maskf, tv);
              tc.entries += tv.size() + 1;
              tc.cv.push_back(std::move(tv));
              cit = tc.ci.emplace(fk, static_cast<std::uint32_t>(tc.cv.size() - 1)).first;
            }
            const SparseVec& fvv = tc.cv[cit->second];
            total = f.add(total, f.mul(w, dot(f, kd ? fvv : dvec, kd ? dvec : fvv)));
            std::size_t q = 0;
            while (q < k && ++sel[q] == maps[q][static_cast<std::size_t>(slot_of(c, q))].size()) sel[q++] = 0;
            if (q == k) break;
          }
        }
        ttr += since(tt0);
        tc.kv.emplace(vk, total);
        tc.entries += 4;
        return total;
      };
      // a plain factor value not yet valued: its ket and bra half vectors and where it goes (dense arrays of the task)
      struct Want {
        std::uint32_t zid, xid;
        std::uint64_t* dest;
      };
      std::vector<Want> wants;
      // the requested dots, ket by ket (each ket scattered once), written to their destinations
      // grouped by ket (each scattered once) with a stable radix sort on the ket id, two 16-bit passes (a comparison sort
      // of the requests was 17 % of SU(2) L13's samples); a pair met twice is found in fv the second time
      std::vector<Want> wants_tmp;
      std::vector<std::uint32_t> radix_count;
      const auto flush = [&]() {
        const auto td0 = clk();
        if (wants.size() < 4096) {
          std::sort(wants.begin(), wants.end(), [](const Want& p, const Want& q) { return p.zid != q.zid ? p.zid < q.zid : p.xid < q.xid; });
        } else {
          wants_tmp.resize(wants.size());
          for (int pass = 0; pass < 2; ++pass) {
            const int shift = 16 * pass;
            radix_count.assign(65537, 0);
            for (const Want& w : wants) ++radix_count[((w.zid >> shift) & 0xFFFFu) + 1];
            for (std::size_t b = 1; b < radix_count.size(); ++b) radix_count[b] += radix_count[b - 1];
            for (const Want& w : wants) wants_tmp[radix_count[(w.zid >> shift) & 0xFFFFu]++] = w;
            wants.swap(wants_tmp);
          }
        }
        for (std::size_t w = 0; w < wants.size();) {
          const std::uint32_t zid = wants[w].zid;
          tc.table.load(zv[zid]);
          for (; w < wants.size() && wants[w].zid == zid; ++w) {
            const std::uint32_t xid = wants[w].xid;
            const std::uint64_t key = (std::uint64_t{xid} << 32) | zid;
            const auto it = fv.find(key);
            if (it != fv.end()) {
              *wants[w].dest = it->second;
              continue;
            }
            const std::uint64_t v = tc.table.dot(f, xv[xid]);
            fv.emplace(key, v);
            tc.entries += 3;
            ++n_fv;
            *wants[w].dest = v;
          }
        }
        wants.clear();
        tdot += since(td0);
      };
      static const SparseVec unit_vec{{Key{0}, 1}};
      // a factor's value for the part pair (ia, ja) at the landed components comp
      // A factor with no landed position on either side (every content letter contracted): a closed invariant contraction,
      // the same at every probe. Through the projector, Schur's lemma makes the coordinate pairing q x identity on lambda,
      // so its trace over lambda's coordinates is dim(lambda) times its trace over the coordinates of one extremal weight
      // space (lambda's multiplicity 1 there; other irreps there pair to zero): the sum over that space's bra monomials m and
      // ket monomials m' of w(m, m') = <U' column of m, H U column of m'> times the closed contraction of the bra part
      // capped at m, the bracket forms and the ket part capped at m'. Once per (factor keys, contraction, part pair), shared
      // by the threads (docs/GRAM.md §4.5 C: old's glue; no configuration of the contracted legs is enumerated).
      // A landed pair closing a factor's network (MQM_GRAM_LANDED, default on): the factor's two landed slots joined by an
      // invariant form between their parts (a bracket's form: any one, its scale cancels), per axis the slot's side and
      // content position, and J's eigenvalues there when that side is filtered
      struct LandedPair {
        const modp::Tensor* form = nullptr;
        bool bra[2] = {false, false};
        int pos[2] = {0, 0};
        const std::vector<std::uint64_t>* eta[2] = {nullptr, nullptr};
      };
      // The closed network of a factor: bra part ia, the bracket forms on the contracted pairs, ket part ja (and a landed
      // pair's form) in basis cb (0 real, 1 weight, 2 content real with open slots weight), every leg internal
      const auto closed_net = [&](const Task::Factor& tf, int ia, int ja, int cb, const LandedPair* lp) -> std::uint64_t {
        const FactorLib& Li = *tf.Li;
        const FactorLib& Lj = *tf.Lj;
        const bool open = !Lj.letters.empty();
        const int code_i = ia & 3, code_j = ja & 3;
        const auto max_label = [](const std::vector<modp::Tensor>& nodes, int floor) {
          int m = floor;
          for (const auto& t : nodes)
            for (int x : t.labels) m = std::max(m, x + 1);
          return m;
        };
        const std::vector<modp::Tensor>& bn = Li.nodes[cb][1][static_cast<std::size_t>(ia >> 2)];
        const std::vector<modp::Tensor>& kn = Lj.nodes[cb][0][static_cast<std::size_t>(ja >> 2)];
        const int off = max_label(bn, Li.lay.next_label) + 4096;  // the ket's labels move above the bra's and the caps'
        const auto slot_label = [](const FactorLib& L, int p) {
          const int letter = L.lay.positions[static_cast<std::size_t>(p)].letter;
          return L.lay.positions[static_cast<std::size_t>(p)].labels[static_cast<std::size_t>(L.part_of_letter[static_cast<std::size_t>(letter)])];
        };
        std::vector<modp::Tensor> base = bn;
        for (modp::Tensor t : kn) {
          for (int& x : t.labels) x += off;
          base.push_back(std::move(t));
        }
        if (lp) {  // before the forms (the filter below finds the forms as the last nodes)
          modp::Tensor ln = *lp->form;
          for (int k = 0; k < 2; ++k) ln.labels[static_cast<std::size_t>(k)] = lp->bra[k] ? slot_label(Li, lp->pos[k]) : slot_label(Lj, lp->pos[k]) + off;
          base.push_back(std::move(ln));
        }
        for (std::size_t q = 0; q < tf.con_bra.size(); ++q) {
          modp::Tensor fm = *tf.forms_in(cb == 1 ? 1 : 0)[q];
          fm.labels = {slot_label(Li, tf.con_bra[q]), slot_label(Lj, tf.con_ket[q]) + off};
          base.push_back(std::move(fm));
        }
        const modp::Subsets none(0);
        const auto contract = [&](std::vector<modp::Tensor> nodes) {
          std::vector<modp::GTensor> g;
          g.reserve(nodes.size());
          for (const auto& t : nodes) g.push_back(modp::from_plain(t));
          return modp::gcontract_top(f, none, std::move(g));
        };
        std::uint64_t value = 0;
        if (!open && !code_i && !code_j) {
          value = contract(base);
        } else if (!open) {
          // every leg on the factor is contracted: a filter (1 + t eta) / 2 on a side is eta on the forms' axes of that side,
          // the value (1 + t_i eta_bra)(1 + t_j eta_ket) / 4 summed exactly (/ 2 with one side filtered)
          const std::uint64_t ti = code_i == 2 ? f.neg(1) : 1, tj = code_j == 2 ? f.neg(1) : 1;
          const std::size_t nf = tf.con_bra.size();
          std::uint64_t sum = 0;
          for (int eb = 0; eb <= (code_i ? 1 : 0); ++eb)
            for (int ek = 0; ek <= (code_j ? 1 : 0); ++ek) {
              std::vector<modp::Tensor> nodes = base;
              for (std::size_t q = 0; q < nf && (eb || ek); ++q) {
                modp::Tensor& fm = nodes[nodes.size() - nf + q];  // the forms are the last nodes
                const auto eta_at = [](const FactorLib& L, int p) -> const std::vector<std::uint64_t>* {
                  if (L.eta.empty()) return nullptr;
                  const auto& e = L.eta[static_cast<std::size_t>(L.lay.positions[static_cast<std::size_t>(p)].letter)];
                  return e.empty() ? nullptr : &e;
                };
                const std::vector<std::uint64_t>* eb_t = eb ? eta_at(Li, tf.con_bra[q]) : nullptr;
                const std::vector<std::uint64_t>* ek_t = ek ? eta_at(Lj, tf.con_ket[q]) : nullptr;
                for (int bv = 0; bv < fm.dims[0]; ++bv)
                  for (int cv = 0; cv < fm.dims[1]; ++cv) {
                    std::uint64_t& x = fm.data[static_cast<std::size_t>(bv) * static_cast<std::size_t>(fm.dims[1]) + static_cast<std::size_t>(cv)];
                    if (eb_t) x = f.mul(x, (*eb_t)[static_cast<std::size_t>(bv)]);
                    if (ek_t) x = f.mul(x, (*ek_t)[static_cast<std::size_t>(cv)]);
                  }
              }
              if (lp && (eb || ek)) {  // the landed slots of a filtered side: J's eigenvalues on the pair's form
                modp::Tensor& ln = nodes[nodes.size() - nf - 1];
                const std::vector<std::uint64_t>* e0 = (lp->bra[0] ? eb : ek) ? lp->eta[0] : nullptr;
                const std::vector<std::uint64_t>* e1 = (lp->bra[1] ? eb : ek) ? lp->eta[1] : nullptr;
                for (int av = 0; av < ln.dims[0]; ++av)
                  for (int bv = 0; bv < ln.dims[1]; ++bv) {
                    std::uint64_t& x = ln.data[static_cast<std::size_t>(av) * static_cast<std::size_t>(ln.dims[1]) + static_cast<std::size_t>(bv)];
                    if (e0) x = f.mul(x, (*e0)[static_cast<std::size_t>(av)]);
                    if (e1) x = f.mul(x, (*e1)[static_cast<std::size_t>(bv)]);
                  }
              }
              std::uint64_t v = contract(std::move(nodes));
              if (eb) v = f.mul(v, ti);
              if (ek) v = f.mul(v, tj);
              sum = f.add(sum, v);
            }
          value = f.mul(sum, f.inv(code_i && code_j ? 4 : 2));
        } else {
          OpenCoordinates& C = *Lj.C;
          const std::vector<OpenCoordinates::Key> K = C.space_monomials(0, Lj.extremal), Bm = C.partner_monomials(Lj.extremal);
          std::vector<int> open_letters;
          for (std::size_t l = 0; l < Lj.letters.size(); ++l) open_letters.push_back(static_cast<int>(NL + l));
          const auto unpack = [&](const FactorLib& L, OpenCoordinates::Key m) {
            Monomial q;
            q.comps.assign(L.aug.letters.size(), {});
            std::size_t slot = 0;
            for (std::size_t l = 0; l < L.letters.size(); ++l)
              for (int i = 0; i < L.letters[l].count; ++i) q.comps[NL + l].push_back(slot_of(m, slot++));
            return q;
          };
          std::vector<std::pair<OpenCoordinates::Key, std::shared_ptr<const OpenCoordinates::Column>>> kcols;
          for (const auto m2 : K) kcols.emplace_back(m2, C.wcolumn(0, m2));
          std::uint64_t sum = 0;
          for (const auto m1 : Bm) {
            const auto c1 = C.wcolumn(1, m1);
            if (c1->empty()) continue;
            std::vector<modp::Tensor> with_bra;
            bool bra_built = false;
            for (const auto& [m2, c0] : kcols) {
              // w(m1, m2): the two columns' dot (both over the bra's coordinate ids)
              unsigned __int128 acc = 0;
              std::size_t i = 0, j = 0, cnt = 0;
              // 2026-12-01: folded every lazy_terms() - 1 products under a wide prime (it threw before)
              const std::size_t fold = f.wide() ? std::max<std::size_t>(1, f.lazy_terms() - 1) : ~std::size_t{0};
              while (i < c1->size() && j < c0->size()) {
                if ((*c1)[i].first < (*c0)[j].first) ++i;
                else if ((*c0)[j].first < (*c1)[i].first) ++j;
                else {
                  acc += static_cast<unsigned __int128>((*c1)[i++].second) * (*c0)[j++].second;
                  if (++cnt == fold) acc = f.reduce128(acc), cnt = 0;
                }
              }
              const std::uint64_t w = f.reduce128(acc);
              if (!w) continue;
              if (!bra_built) {
                with_bra = base;
                int next = off + max_label(kn, Lj.lay.next_label) + 4096;
                monomial_caps(f, Li.aug, Li.lay, open_letters, unpack(Li, m1), next, with_bra);
                bra_built = true;
              }
              std::vector<modp::Tensor> nodes = with_bra;
              std::vector<modp::Tensor> caps;
              int next2 = 1 << 28;  // the ket caps' internal labels: above everything
              monomial_caps(f, Lj.aug, Lj.lay, open_letters, unpack(Lj, m2), next2, caps);
              for (modp::Tensor& t : caps) {
                for (int& x : t.labels)
                  if (x < Lj.lay.next_label) x += off;
                nodes.push_back(std::move(t));
              }
              sum = f.add(sum, f.mul(w, contract(std::move(nodes))));
            }
          }
          value = f.mul(sum, f.from_int(Lj.dim_lambda));
        }
        return value;
      };
      const auto closed_value = [&](const Task::Factor& tf, int ia, int ja) -> std::optional<std::uint64_t> {
        const FactorLib& Li = *tf.Li;
        const FactorLib& Lj = *tf.Lj;
        const bool open = !Lj.letters.empty();
        if (open && (!Lj.C || !Lj.has_extremal || Lj.real_form || Li.C != Lj.C || !Lj.C->pure())) {
          ++g_closed_why[!Lj.C ? 0 : !Lj.has_extremal ? 1 : Lj.real_form ? 2 : Li.C != Lj.C ? 3 : 4];  // profiling
          return std::nullopt;
        }
        // the same basis whatever the landed sector's: weight with open letters (the coordinates' extremal space), else the
        // weight basis where the factor may take it, real where a symmetry keeps it real
        const int cb = open || wf[static_cast<std::size_t>(Lj.factor)] ? 1 : 0;
        // filtered parts (docs/GRAM.md §4.5 A) only on a factor kept real, without open letters
        if (((ia & 3) || (ja & 3)) && (open || cb)) {
          ++g_closed_why[open ? 5 : 6];  // profiling
          return std::nullopt;
        }
        ++g_closed_why[7];
        const auto ck = std::make_tuple(tf.xdom, tf.zdom, ia, ja);
        {
          const std::lock_guard<std::mutex> hold(closed_lock);
          const auto it = closed_cache.find(ck);
          if (it != closed_cache.end()) return it->second;
        }
        const std::uint64_t value = closed_net(tf, ia, ja, cb, nullptr);
        const std::lock_guard<std::mutex> hold(closed_lock);
        return closed_cache.emplace(ck, value).first->second;
      };
      // a square matrix's inverse mod p (row-major); empty when singular
      const auto inverse_mod = [&](std::vector<std::uint64_t> a, std::size_t n) {
        std::vector<std::uint64_t> b(n * n, 0);
        for (std::size_t i = 0; i < n; ++i) b[i * n + i] = 1;
        for (std::size_t c = 0; c < n; ++c) {
          std::size_t r = c;
          while (r < n && !a[r * n + c]) ++r;
          if (r == n) return std::vector<std::uint64_t>{};
          if (r != c)
            for (std::size_t k = 0; k < n; ++k) std::swap(a[r * n + k], a[c * n + k]), std::swap(b[r * n + k], b[c * n + k]);
          const std::uint64_t iv = f.inv(a[c * n + c]);
          for (std::size_t k = 0; k < n; ++k) a[c * n + k] = f.mul(a[c * n + k], iv), b[c * n + k] = f.mul(b[c * n + k], iv);
          for (std::size_t r2 = 0; r2 < n; ++r2) {
            if (r2 == c || !a[r2 * n + c]) continue;
            const std::uint64_t m = a[r2 * n + c];
            for (std::size_t k = 0; k < n; ++k)
              a[r2 * n + k] = f.sub(a[r2 * n + k], f.mul(m, a[c * n + k])), b[r2 * n + k] = f.sub(b[r2 * n + k], f.mul(m, b[c * n + k]));
          }
        }
        return b;
      };
      static const bool landed_on = gram_on("MQM_GRAM_LANDED");
      // A factor with exactly two landed slots and contracted pairs (MQM_GRAM_LANDED, default on): its value is a bilinear form T
      // in the two slots' components, invariant, and each slot carries one irreducible part, so the invariants there are a
      // line: T = kappa g with g = (F^{-1})^T, F a bracket's form between the two parts (any one: its scale cancels).
      // kappa = T(F) / tr(F^{-1} F) = (the closed network with F joining the two slots) / n. One closed value per (part
      // pair, slots) serves every probe; nothing enumerates the contracted legs' configurations.
      const auto closed_landed = [&](const Task::Factor& tf, int ia, int ja, const int* comp) -> std::optional<std::uint64_t> {
        const FactorLib& Li = *tf.Li;
        const FactorLib& Lj = *tf.Lj;
        const bool open = !Lj.letters.empty();
        if (open && (!Lj.C || !Lj.has_extremal || Lj.real_form || Li.C != Lj.C || !Lj.C->pure())) return ++g_landed[0], std::nullopt;
        // the network's basis: the landed sector's for the content slots (the probe's components), open slots weight
        // (a real one with open letters reads the mixed network: content slots real, open slots weight)
        if (Li.cur != Lj.cur) return ++g_landed[1], std::nullopt;
        int nb = Lj.cur;
        if (open && nb == 0 && !Li.nodes[2][1].empty() && !Lj.nodes[2][0].empty()) nb = 2;
        if (open && nb == 0) return ++g_landed[1], std::nullopt;
        const int code_i = ia & 3, code_j = ja & 3;
        if ((code_i || code_j) && (open || nb != 0)) return ++g_landed[2], std::nullopt;
        struct Slot {
          bool bra;
          int pos, landed, letter;
          const FactorLib* L;
        };
        Slot sl[2];
        int ns = 0;
        for (const auto& [p, landed] : tf.fix_bra) sl[ns++] = {true, p, landed, Li.lay.positions[static_cast<std::size_t>(p)].letter, &Li};
        for (const auto& [p, landed] : tf.fix_ket) sl[ns++] = {false, p, landed, Lj.lay.positions[static_cast<std::size_t>(p)].letter, &Lj};
        // a restricted plan (a subgroup of the factors' groups): a part may split, the invariants on two slots are no
        // longer one line (measured 2026-10-07 deformed L6/L7: wrong checksums), so not here
        if (!plan.restrictions.empty()) return ++g_landed[3], std::nullopt;
        // likewise a spinor part whose Spin(d)-invariant forms on two slots are not a line: the real module is irreducible
        // of real type only for d = 1, 7 mod 8 (one form); d = 0 mod 8 splits it into the halves (delta and the chirality:
        // two forms), d = 2, 6 mod 8 is of complex type, d = 3, 5 mod 8 quaternionic, d = 4 mod 8 both. A half is of real
        // type for d = 0 mod 8 only. Measured 2026-10-09 on a model with a Spin(8) spinor (16 = 8s + 8c): <(psi psi)^dagger (Xn psi
        // psi)> valued 0 against the reference's keys on both forms; L8 bound 0.2656 over Spin(9)'s 0.2587
        for (int k = 0; k < 2; ++k) {
          const std::size_t l = static_cast<std::size_t>(sl[k].letter);
          const auto& pt = plan.letters[l].rep.parts[static_cast<std::size_t>(sl[k].L->part_of_letter[l])];
          const group::GroupFactor& gf = plan.factors[static_cast<std::size_t>(pt.factor)];
          if (gf.type != group::GroupType::spin) continue;
          const int r8 = gf.n % 8;
          if (pt.kind == group::RepKind::spinor && r8 != 1 && r8 != 7) return ++g_landed[3], std::nullopt;
          if ((pt.kind == group::RepKind::spinor_plus || pt.kind == group::RepKind::spinor_minus) && r8 != 0)
            return ++g_landed[3], std::nullopt;
        }
        const auto kind_of = [&](const Slot& s) {
          const std::size_t l = static_cast<std::size_t>(s.letter);
          const auto& pt = plan.letters[l].rep.parts[static_cast<std::size_t>(s.L->part_of_letter[l])];
          return std::to_string(static_cast<int>(pt.kind)) + "|" + pt.charge.str();  // a part: its kind AND charge
        };
        const int fi = Lj.factor, fb = nb == 1 ? 1 : 0;
        const std::string ka = kind_of(sl[0]), kb = kind_of(sl[1]);
        const LandedForm* lf = nullptr;
        {
          const std::lock_guard<std::mutex> hold(closed_lock);
          const auto key = std::make_tuple(fi, ka, kb, fb);
          auto it = landed_form_cache.find(key);
          if (it == landed_form_cache.end()) {
            LandedForm F;
            bool tr = false;
            auto r = landed_forms.find(std::make_tuple(fi, ka, kb));
            if (r == landed_forms.end()) r = landed_forms.find(std::make_tuple(fi, kb, ka)), tr = true;
            if (r != landed_forms.end()) {
              const modp::Tensor& m = fb ? r->second.second : r->second.first;
              if (m.dims.size() == 2 && m.dims[0] == m.dims[1]) {
                const std::size_t n = static_cast<std::size_t>(m.dims[0]);
                F.form = m;
                if (tr)
                  for (std::size_t i = 0; i < n; ++i)
                    for (std::size_t j = 0; j < n; ++j) F.form.data[i * n + j] = m.data[j * n + i];
                F.inv = inverse_mod(F.form.data, n);
                F.ok = !F.inv.empty();
              }
            }
            it = landed_form_cache.emplace(key, std::move(F)).first;
          }
          lf = &it->second;
        }
        if (!lf->ok) return ++g_landed[3], std::nullopt;
        ++g_landed[4];
        const int code = (((sl[0].bra ? 64 : 0) + sl[0].pos) << 7) | ((sl[1].bra ? 64 : 0) + sl[1].pos);
        const auto ck = std::make_tuple(tf.xdom, tf.zdom, ia, ja, code, nb);
        std::uint64_t S = 0;
        bool have = false;
        {
          const std::lock_guard<std::mutex> hold(closed_lock);
          const auto it = landed_cache.find(ck);
          if (it != landed_cache.end()) S = it->second, have = true;
        }
        if (!have) {
          LandedPair lp;
          lp.form = &lf->form;
          for (int k = 0; k < 2; ++k) {
            lp.bra[k] = sl[k].bra, lp.pos[k] = sl[k].pos;
            const FactorLib& L = *sl[k].L;
            if ((code_i || code_j) && static_cast<std::size_t>(sl[k].letter) < L.eta.size() && !L.eta[static_cast<std::size_t>(sl[k].letter)].empty())
              lp.eta[k] = &L.eta[static_cast<std::size_t>(sl[k].letter)];
          }
          S = closed_net(tf, ia, ja, nb, &lp);
          const std::lock_guard<std::mutex> hold(closed_lock);
          landed_cache.emplace(ck, S);
        }
        const std::size_t n = static_cast<std::size_t>(lf->form.dims[0]);
        const std::size_t qa = static_cast<std::size_t>(factor_value(*sl[0].L, sl[0].letter, comp[sl[0].landed]));
        const std::size_t qb = static_cast<std::size_t>(factor_value(*sl[1].L, sl[1].letter, comp[sl[1].landed]));
        return f.mul(f.mul(S, lf->inv[qb * n + qa]), f.inv(f.from_int(static_cast<std::int64_t>(n))));
      };
      const auto value = [&](const Task::Factor& tf, int ia, int ja, const int* comp) -> std::uint64_t {
        if (!tf.Li && !tf.Lj) return 1;
        if (tf.Li && tf.Lj && !tf.con_bra.empty()) {
          if (tf.fix_bra.empty() && tf.fix_ket.empty() && !std::getenv("MQM_GRAM_NO_CLOSED"))  // check switch
            if (const auto v = closed_value(tf, ia, ja)) return *v;
          if (landed_on && tf.fix_bra.size() + tf.fix_ket.size() == 2)
            if (const auto v = closed_landed(tf, ia, ja, comp)) return *v;
          if (!free_legs(tf)) return contracted_value(tf, ia, ja, comp);
        }
        if (!tf.Li || !tf.Lj) {  // one side without slots here: a plain factor value of the other side
          if ((tf.Li && coords_of(*tf.Li)) || (tf.Lj && coords_of(*tf.Lj)))
            throw std::logic_error("gram: open letters on one side of a factor only");
          const SparseVec& xs = tf.Li ? xv[x_index(tf, static_cast<std::uint32_t>(ia), comp)] : unit_vec;
          const SparseVec& zs = tf.Lj ? zv[z_index(tf, static_cast<std::uint32_t>(ja), comp)] : unit_vec;
          ++n_fv;
          return dot(f, xs, zs);
        }
        const std::uint32_t xid = x_index(tf, static_cast<std::uint32_t>(ia), comp);
        const std::uint32_t zid = z_index(tf, static_cast<std::uint32_t>(ja), comp);
        const std::uint64_t key = (std::uint64_t{xid} << 32) | zid;
        auto it = fv.find(key);
        if (it != fv.end()) return it->second;
        ++n_fv;
        // a ket carried through delta forms is unsorted (configurations relabelled in place): scattered, never merged
        tc.table1.load(zv[zid]);
        return fv.emplace(key, tc.table1.dot(f, xv[xid])).first->second;
      };
      // a factor value into *dest: at once unless it is a plain pairing of two half vectors not yet valued, which is
      // requested for the batched dots (each ket scattered once)
      const auto request = [&](const Task::Factor& tf, int ia, int ja, const int* comp, std::uint64_t* dest) {
        // the thread's caches bounded inside a task too (one SU(2) L13 task's half vectors, contracted legs free, passed
        // 6 GiB): the pending dots valued and written, then the caches dropped (nothing pending refers to them)
        const std::size_t bound = thread_cache_bound();
        if (tc.entries > bound) flush(), tc.reset(call), tc.sector = s;
        if (!tf.Li || !tf.Lj ||
            (!tf.con_bra.empty() && ((tf.fix_bra.empty() && tf.fix_ket.empty()) || (landed_on && tf.fix_bra.size() + tf.fix_ket.size() == 2) || !free_legs(tf)))) {
          *dest = value(tf, ia, ja, comp);
          return;
        }
        const std::uint32_t xid = x_index(tf, static_cast<std::uint32_t>(ia), comp);
        const std::uint32_t zid = z_index(tf, static_cast<std::uint32_t>(ja), comp);
        const auto it = fv.find((std::uint64_t{xid} << 32) | zid);
        if (it != fv.end()) {
          *dest = it->second;
          return;
        }
        wants.push_back({zid, xid, dest});
      };
      // request at every tuple of a grid (count tuples of P components from `base`: the probe's a- or b-tuples, or a
      // factor's orbit representatives) into dest[0..count). A plain pairing reads its half vector ids from the probe's
      // tables per (grid, domain, part, side), filled once (measured SU(2) L12: two packed keys and two keyed lookups per
      // request -- 203M requests -- were ~60 of the collection's 100 thread s); the tables are void after a cache reset.
      struct IdTab {
        std::uint64_t gen = ~std::uint64_t{0};
        std::vector<std::uint32_t> ids;
      };
      constexpr std::uint32_t kNoId = ~std::uint32_t{0};
      std::map<std::tuple<const int*, int, std::uint32_t, int>, IdTab> idtab;
      // The tables' bytes, bounded: count ids per (grid, domain, part, side) over a probe's tasks, outside the thread cache
      // bound (a probe's grids hold up to ~1e6 tuples; SU(2) L14 sector X^8 psi^4 grew ~10 GB for an hour with 4 threads).
      // Past MQM_GRAM_IDTAB_BYTES (default 1 GiB a thread) they go whole; their ids are found again in the thread cache.
      std::size_t idtab_bytes = 0;
      const auto ids_for = [&](IdTab& T, std::size_t count) {
        if (T.gen == tc.gen && T.ids.size() == count) return;
        const std::size_t c0 = T.ids.capacity();
        T.ids.assign(count, kNoId), T.gen = tc.gen;
        idtab_bytes += (T.ids.capacity() - c0) * sizeof(std::uint32_t);
        note_max(g_idtab_peak, idtab_bytes);
      };
      const auto request_n = [&](const Task::Factor& tf, int ia, int ja, const int* base, std::size_t count, std::uint64_t* dest) {
        if (!tf.Li || !tf.Lj ||
            (!tf.con_bra.empty() && ((tf.fix_bra.empty() && tf.fix_ket.empty()) || (landed_on && tf.fix_bra.size() + tf.fix_ket.size() == 2) || !free_legs(tf)))) {
          for (std::size_t q = 0; q < count; ++q) request(tf, ia, ja, base + q * P, dest + q);
          return;
        }
        const std::size_t bound = thread_cache_bound();
        if (idtab_bytes > idtab_budget()) idtab.clear(), idtab_bytes = 0, g_idtab_drops.fetch_add(1, std::memory_order_relaxed);
        IdTab& X = idtab[{base, tf.xdom, static_cast<std::uint32_t>(ia), 1}];
        IdTab& Z = idtab[{base, tf.zdom, static_cast<std::uint32_t>(ja), 0}];
        for (std::size_t q = 0; q < count; ++q) {
          if (tc.entries > bound) flush(), tc.reset(call), tc.sector = s;
          ids_for(X, count);
          ids_for(Z, count);
          std::uint32_t& xr = X.ids[q];
          if (xr == kNoId) xr = x_index(tf, static_cast<std::uint32_t>(ia), base + q * P);
          std::uint32_t& zr = Z.ids[q];
          if (zr == kNoId) zr = z_index(tf, static_cast<std::uint32_t>(ja), base + q * P);
          const auto it = fv.find((std::uint64_t{xr} << 32) | zr);
          if (it != fv.end()) dest[q] = it->second;
          else wants.push_back({zr, xr, dest + q});
        }
      };
      // Per task (its plan, built once per sector), its unit pairs in GROUPS whose arrays fit kGroupValues values (a probe
      // of a point sector has grids of ~1e6 tuples: every a pair's values at once passed 6 GiB at SU(3) L10 sector 26):
      // per group factor a's values over the a-tuples and the other factors' over the b-tuples into dense arrays (plain
      // pairings requested, then the dots ket by ket, each ket scattered once), AC = C_q A per a pair, BK = the product per
      // b key, and per unit pair one dot over the b-tuples. Values met again in a later group come from the caches.
      static const std::size_t kGroupValues = std::getenv("MQM_GRAM_GROUP_VALUES") ? std::strtoull(std::getenv("MQM_GRAM_GROUP_VALUES"), nullptr, 10) : std::size_t{1} << 22;  // override (checks)
      constexpr std::uint32_t kNone = ~std::uint32_t{0};
      std::vector<std::uint64_t> VA, VB, AC, BK, VR;
      std::vector<std::size_t> vr_off;  // per b value of a group: its representatives' offset in VR
      std::vector<ProbeOrbits*> vr_orb;  // and its orbits (null: none)
      std::vector<std::uint32_t> a_loc, v_loc, k_loc, ga, gv, gk;  // a group's members: local index per plan index, and back
      std::vector<std::uint64_t> cq(g.pair_c.size());  // C_q's signed counts in the field
      for (std::size_t e = 0; e < g.pair_c.size(); ++e) cq[e] = f.from_int(g.pair_c[e]);
      for (std::size_t x = g0; x < g1; ++x) {
        if (sig_of[x] >= 0) continue;  // valued per split below
        const Task& t = tasks[ts[x]];
        const TaskPlan& tpl = plans[x];
        const std::size_t nA = tpl.a_pairs.size(), nV = tpl.b_vals.size(), nK = tpl.b_keys.size(), np = tpl.a_of.size();
        a_loc.assign(nA, kNone), v_loc.assign(nV, kNone), k_loc.assign(nK, kNone);
        for (std::size_t e0 = 0; e0 < np;) {
          const auto tc0 = clk();
          ga.clear(), gv.clear(), gk.clear();
          std::size_t size = 0, e1 = e0;
          for (; e1 < np; ++e1) {
            if (!kept(x, e1)) continue;  // a later prime: an entry with every coefficient final
            const std::uint32_t ak = tpl.a_of[e1], bk = tpl.b_of[e1];
            std::size_t add = a_loc[ak] == kNone ? na + nb : 0;
            if (k_loc[bk] == kNone) {
              add += nb;
              for (const std::uint32_t j : tpl.b_keys[bk]) add += v_loc[j] == kNone ? nb : 0;
            }
            if (e1 > e0 && size + add > kGroupValues) break;
            size += add;
            if (a_loc[ak] == kNone) a_loc[ak] = static_cast<std::uint32_t>(ga.size()), ga.push_back(ak);
            if (k_loc[bk] == kNone) {
              k_loc[bk] = static_cast<std::uint32_t>(gk.size()), gk.push_back(bk);
              for (const std::uint32_t j : tpl.b_keys[bk])
                if (v_loc[j] == kNone) v_loc[j] = static_cast<std::uint32_t>(gv.size()), gv.push_back(j);
            }
          }
          VA.assign(ga.size() * na, 1), VB.assign(gv.size() * nb, 1);
          // B: a factor with orbits is valued at its representatives (into VR, offsets per array) and expanded below
          const auto fac_of = [](const Task::Factor& tf) { return static_cast<std::size_t>(tf.Li ? tf.Li->factor : tf.Lj->factor); };
          const std::size_t fa_i = tpl.fa ? fac_of(*tpl.fa) : 0;
          ProbeOrbits* Ra = tpl.fa && orb[fa_i].G ? &orbits_of(fa_i) : nullptr;
          std::size_t vr_size = Ra ? ga.size() * Ra->nr : 0;
          vr_off.assign(gv.size(), 0);
          vr_orb.assign(gv.size(), nullptr);
          for (std::size_t j = 0; j < gv.size(); ++j) {
            const std::size_t fj = fac_of(*std::get<0>(tpl.b_vals[gv[j]]));
            vr_off[j] = vr_size;
            if (orb[fj].G) vr_orb[j] = &orbits_of(fj), vr_size += vr_orb[j]->nr;
          }
          VR.assign(vr_size, 0);
          if (Ra) {
            for (std::size_t k = 0; k < ga.size(); ++k)
              request_n(*tpl.fa, tpl.a_pairs[ga[k]].first, tpl.a_pairs[ga[k]].second, Ra->reps.data(), Ra->nr, &VR[k * Ra->nr]);
          } else if (tpl.fa) {
            for (std::size_t k = 0; k < ga.size(); ++k)
              request_n(*tpl.fa, tpl.a_pairs[ga[k]].first, tpl.a_pairs[ga[k]].second, g.a_rep.data(), na, &VA[k * na]);
          }
          for (std::size_t j = 0; j < gv.size(); ++j) {
            const auto& [tf, ia, ja] = tpl.b_vals[gv[j]];
            if (const ProbeOrbits* R = vr_orb[j]) {
              request_n(*tf, ia, ja, R->reps.data(), R->nr, &VR[vr_off[j]]);
            } else {
              request_n(*tf, ia, ja, g.b_rep.data(), nb, &VB[j * nb]);
            }
          }
          tcol += since(tc0);
          flush();
          if (Ra) {
            const std::vector<std::uint64_t>& sc = scale_of(*Ra, omask[x][fa_i]);
            for (std::size_t k = 0; k < ga.size(); ++k)
              for (std::size_t u = 0; u < na; ++u) VA[k * na + u] = f.mul(VR[k * Ra->nr + Ra->rep_of[u]], sc[u]);
          }
          for (std::size_t j = 0; j < gv.size(); ++j)
            if (ProbeOrbits* R = vr_orb[j]) {
              const std::vector<std::uint64_t>& sc = scale_of(*R, omask[x][fac_of(*std::get<0>(tpl.b_vals[gv[j]]))]);
              for (std::size_t v = 0; v < nb; ++v) VB[j * nb + v] = f.mul(VR[vr_off[j] + R->rep_of[v]], sc[v]);
            }
          const auto tm0 = clk();
          AC.assign(ga.size() * nb, 0);
          for (std::size_t k = 0; k < ga.size(); ++k) {
            const std::uint64_t* A = &VA[k * na];
            std::uint64_t* ac = &AC[k * nb];
            for (std::size_t e = 0; e < cq.size(); ++e) {
              const std::uint64_t av = A[g.pair_a[e]];
              if (av) ac[g.pair_b[e]] = f.add(ac[g.pair_b[e]], f.mul(av, cq[e]));
            }
          }
          BK.assign(gk.size() * nb, 1);
          for (std::size_t m = 0; m < gk.size(); ++m) {
            std::uint64_t* bk = &BK[m * nb];
            for (const std::uint32_t j : tpl.b_keys[gk[m]]) {
              const std::uint64_t* bv = &VB[static_cast<std::size_t>(v_loc[j]) * nb];
              for (std::size_t v = 0; v < nb; ++v) bk[v] = f.mul(bk[v], bv[v]);
            }
          }
          for (std::size_t e2 = e0; e2 < e1; ++e2) {
            if (!kept(x, e2)) continue;
            const std::uint64_t* acp = &AC[static_cast<std::size_t>(a_loc[tpl.a_of[e2]]) * nb];
            const std::uint64_t* bvp = &BK[static_cast<std::size_t>(k_loc[tpl.b_of[e2]]) * nb];
            unsigned __int128 acc = 0;
            if (f.wide() && nb >= f.lazy_terms()) {  // a wide prime and a long sum (point sectors: ~1e6 b-tuples): folded
              const std::size_t chunk = f.lazy_terms() - 1;
              for (std::size_t v0 = 0; v0 < nb; v0 += chunk) {
                for (std::size_t v = v0; v < std::min(nb, v0 + chunk); ++v) acc += static_cast<unsigned __int128>(acp[v]) * bvp[v];
                acc = f.reduce128(acc);
              }
            } else {
              for (std::size_t v = 0; v < nb; ++v) acc += static_cast<unsigned __int128>(acp[v]) * bvp[v];
            }
            n_comb += static_cast<std::int64_t>(nb);
            std::uint64_t& slot = out[eid[x][e2]];
            slot = f.add(slot, f.mul(t.coef, f.reduce128(acc)));
          }
          for (const std::uint32_t k : ga) a_loc[k] = kNone;
          for (const std::uint32_t j : gv) v_loc[j] = kNone;
          for (const std::uint32_t m : gk) k_loc[m] = kNone;
          tcomb += since(tm0);
          e0 = e1;
        }
        if (tc.entries > thread_cache_bound()) tc.reset(call), tc.sector = s;
      }
      // ---- the split tasks (the sector's setup above): per signature, per split q = m1 + m2
      if (!sigs.empty()) {
        // a 128-bit sum reduced with 64-bit remainders (p < 2^32; __umodti3 was a third of the split's samples)
        const std::uint64_t r64 = static_cast<std::uint64_t>((static_cast<unsigned __int128>(1) << 64) % f.p);
        const bool wide = f.wide();
        const auto mod128 = [&](unsigned __int128 x) {
          if (f.p >> 32) return f.reduce128(x);  // a wide prime: Barrett
          const std::uint64_t hi = static_cast<std::uint64_t>(x >> 64), lo = static_cast<std::uint64_t>(x);
          return ((hi % f.p) * r64 % f.p + lo % f.p) % f.p;
        };
        const auto tsp0 = clk();
        const Monomial& qm = qs[qi];
        const std::size_t NLt = plan.letters.size();
        // q per letter: its distinct components and multiplicities (a repeated fermion component: no arrangement)
        std::vector<std::vector<int>> qv(NLt), qc(NLt);
        bool dead = false;
        for (std::size_t l = 0; l < NLt; ++l) {
          static const std::vector<int> none;
          const auto& c = l < qm.comps.size() ? qm.comps[l] : none;
          for (std::size_t k = 0; k < c.size(); ++k) {
            if (k && c[k] == c[k - 1]) {
              dead = dead || plan.letters[l].fermion;
              ++qc[l].back();
            } else {
              qv[l].push_back(c[k]), qc[l].push_back(1);
            }
          }
        }
        struct Half {
          std::vector<int> comps;            // per arrangement: its components at the half's positions
          std::vector<int> sign;             // per arrangement: +-1 (fermion inversions within the half)
          std::vector<std::uint32_t> group;  // per arrangement: the group of its factor-a half tuple
          std::vector<std::size_t> rep;      // per group: its first arrangement
          std::size_t n = 0, U = 0;
        };
        // a half's arrangements over `pos` (layout order): cnt[l][v] copies of q's v-th distinct component of letter l
        const auto arrange = [&](std::vector<std::vector<int>>& cnt, const std::vector<int>& pos, Half& h) {
          const std::size_t np = pos.size();
          std::vector<int> cur(np), key(np);
          std::vector<std::vector<int>> taken(NLt);
          std::map<std::vector<int>, std::uint32_t> gidx;
          const auto rec = [&](auto&& self, std::size_t i, int sign) -> void {
            if (i == np) {
              for (std::size_t k = 0; k < np; ++k)
                key[k] = acode[static_cast<std::size_t>(lay.positions[static_cast<std::size_t>(pos[k])].letter)][static_cast<std::size_t>(cur[k])];
              const auto [it, added] = gidx.emplace(key, static_cast<std::uint32_t>(h.U));
              if (added) ++h.U, h.rep.push_back(h.n);
              h.comps.insert(h.comps.end(), cur.begin(), cur.end());
              h.sign.push_back(sign), h.group.push_back(it->second);
              ++h.n;
              return;
            }
            const std::size_t l = static_cast<std::size_t>(lay.positions[static_cast<std::size_t>(pos[i])].letter);
            const bool fer = plan.letters[l].fermion;
            for (std::size_t v = 0; v < qv[l].size(); ++v) {
              if (!cnt[l][v]) continue;
              --cnt[l][v];
              cur[i] = qv[l][v];
              int s2 = sign;
              if (fer) {
                int larger = 0;
                for (int j : taken[l]) larger += j > static_cast<int>(v) ? 1 : 0;
                if (larger & 1) s2 = -s2;
                taken[l].push_back(static_cast<int>(v));
              }
              self(self, i + 1, s2);
              if (fer) taken[l].pop_back();
              ++cnt[l][v];
            }
          };
          rec(rec, 0, 1);
        };
        std::vector<int> comp(P, 0);
        std::vector<std::vector<int>> take(NLt), rest(NLt);
        // per split task and unit pair: its values over the probe's splits by sign, reduced once at the end (a probe
        // has ~30 splits at SU(3) L10 sector 27: one reduction, multiply and store per unit pair instead of per split)
        std::vector<std::vector<unsigned __int128>> spos(ts.size()), sneg(ts.size());
        double spt[6] = {0, 0, 0, 0, 0, 0};  // profiling (MQM_GRAM_SPLIT_STATS): this probe's split phases
        // this call's tasks per signature (a few-probe sector hands each call a chunk of its tasks)
        std::vector<std::vector<std::size_t>> sxs(sigs.size());
        std::size_t split_no = 0;  // (n37) the probe's splits, numbered as enumerated over every signature
        for (std::size_t si = 0; si < sigs.size(); ++si)
          for (const std::size_t x : sigs[si].xs)
            if (x >= x0 && x < x1) sxs[si].push_back(x);
        for (const auto& XS0 : sxs)
          for (const std::size_t x : XS0)
            if (snc <= 1) spos[x].assign(plans[x].a_of.size(), 0), sneg[x].assign(plans[x].a_of.size(), 0);  // (n38: a chunk of splits adds straight into its row)
        for (std::size_t l = 0; l < NLt; ++l) take[l].assign(qv[l].size(), 0), rest[l].assign(qv[l].size(), 0);
        for (const SplitSig& S : sigs) {
          const std::vector<std::size_t>& XS = sxs[static_cast<std::size_t>(&S - sigs.data())];
          if (XS.empty()) continue;
          if (dead) break;
          std::vector<int> need(NLt, 0);  // bra positions per letter
          for (int p : S.bra) ++need[static_cast<std::size_t>(lay.positions[static_cast<std::size_t>(p)].letter)];
          bool fits = true;
          for (std::size_t l = 0; l < NLt; ++l) {
            int have = 0;
            for (int c : qc[l]) have += c;
            fits = fits && need[l] <= have;
          }
          if (!fits) continue;
          const auto process = [&]() {
            if (snc > 1 && (split_no++ % snc) != sc) return;  // (n37) another chunk's split
            int eps = 1;  // the split's fermion sign: bra-after-ket position pairs and m1-above-m2 value pairs
            for (std::size_t l = 0; l < NLt; ++l) {
              for (std::size_t v = 0; v < qv[l].size(); ++v) rest[l][v] = qc[l][v] - take[l][v];
              if (!plan.letters[l].fermion) continue;
              int par = S.csign[l];
              for (std::size_t v2 = 0; v2 < qv[l].size(); ++v2)
                if (!take[l][v2])
                  for (std::size_t v1 = v2 + 1; v1 < qv[l].size(); ++v1) par ^= take[l][v1] ? 1 : 0;
              if (par & 1) eps = -eps;
            }
            const auto tq0 = clk();
            Half hb, hk;
            arrange(take, S.bra, hb);
            arrange(rest, S.ket, hk);
            spt[0] += since(tq0);
            if (!hb.n || !hk.n) return;
            if (std::getenv("MQM_GRAM_SPLIT_STATS")) {  // profiling: the split's sizes
              const std::lock_guard<std::mutex> hold(stats_lock);
              sp_stats[0] += 1, sp_stats[1] += static_cast<std::int64_t>(hb.U * hk.U), sp_stats[2] += static_cast<std::int64_t>(hb.n + hk.n);
              sp_stats[3] += static_cast<std::int64_t>(XS.size());
            }
            const std::size_t bound = thread_cache_bound();
            if (tc.entries > bound) {  // nothing held across splits: the factor values go first, then everything
              if (2 * tc.fv_entries > tc.entries) tc.fv.clear(), tc.entries -= tc.fv_entries, tc.fv_entries = 0;
              else tc.reset(call), tc.sector = s;
            }
            // per split, shared by its tasks: factor a's half vector ids per group, b's summed half vectors per group
            std::map<std::pair<int, std::uint32_t>, std::vector<std::uint32_t>> xa_m, za_m;
            std::map<std::pair<int, std::uint32_t>, std::vector<SparseVec>> B_m, W_m;
            const auto ids_of = [&](const Task::Factor& tf, std::uint32_t part, bool bra) -> const std::vector<std::uint32_t>& {
              const Half& h = bra ? hb : hk;
              const std::vector<int>& pos = bra ? S.bra : S.ket;
              auto& m = bra ? xa_m : za_m;
              const auto key = std::make_pair(bra ? tf.xdom : tf.zdom, part);
              const auto it = m.find(key);
              if (it != m.end()) return it->second;
              std::vector<std::uint32_t> ids(h.U);
              for (std::size_t u = 0; u < h.U; ++u) {
                const int* c = &h.comps[h.rep[u] * pos.size()];
                for (std::size_t k = 0; k < pos.size(); ++k) comp[static_cast<std::size_t>(pos[k])] = c[k];
                ids[u] = bra ? x_index(tf, part, comp.data()) : z_index(tf, part, comp.data());
              }
              return m.emplace(key, std::move(ids)).first->second;
            };
            const auto sums_of = [&](const Task::Factor& tf, std::uint32_t part, bool bra) -> const std::vector<SparseVec>& {
              const Half& h = bra ? hb : hk;
              const std::vector<int>& pos = bra ? S.bra : S.ket;
              auto& m = bra ? B_m : W_m;
              const auto key = std::make_pair(bra ? tf.xdom : tf.zdom, part);
              const auto it = m.find(key);
              if (it != m.end()) return it->second;
              std::vector<SparseVec> rows(h.U);
              // the arrangements' vectors first, then each group's row reserved whole (growing them was the split's
              // largest allocation cost: measured 2026-10-08 SU(3) L10 sectors 26-28)
              std::vector<std::uint32_t> ids(h.n);
              for (std::size_t n = 0; n < h.n; ++n) {
                const int* c = &h.comps[n * pos.size()];
                for (std::size_t k = 0; k < pos.size(); ++k) comp[static_cast<std::size_t>(pos[k])] = c[k];
                ids[n] = bra ? x_index(tf, part, comp.data()) : z_index(tf, part, comp.data());
              }
              // 2026-12-01: each group's row summed in an Accumulator (equal keys added as they arrive,
              // the distinct ones sorted once) instead of appending every arrangement's entries and sorting them all
              // (normalize): the same row (ascending keys, sums modulo p, no zeros). Measured SU(4) L10 (MQM_GRAM_SPLIT_STATS):
              // these "b sums" were the largest phase of the split evaluation (sector Pi:2,X:6 117 of 185 thread s).
              // MQM_GRAM_BSUMS_SORT=1: as before.
              static const bool bsums_sort = std::getenv("MQM_GRAM_BSUMS_SORT") != nullptr;
              if (!bsums_sort) {
                std::vector<std::uint32_t> first(h.U + 1, 0), by_group(h.n);
                for (std::size_t n = 0; n < h.n; ++n) ++first[h.group[n] + 1];
                for (std::size_t g = 0; g < h.U; ++g) first[g + 1] += first[g];
                {
                  std::vector<std::uint32_t> at(first.begin(), first.end() - 1);
                  for (std::size_t n = 0; n < h.n; ++n) by_group[at[h.group[n]]++] = static_cast<std::uint32_t>(n);
                }
                thread_local Accumulator accb;
                for (std::size_t g = 0; g < h.U; ++g) {
                  accb.clear();
                  for (std::uint32_t t = first[g]; t < first[g + 1]; ++t) {
                    const std::size_t n = by_group[t];
                    const SparseVec& v = bra ? xv[ids[n]] : zv[ids[n]];
                    if (h.sign[n] > 0)
                      for (const auto& [k2, x2] : v) accb.add(f, k2, x2);
                    else
                      for (const auto& [k2, x2] : v) accb.add(f, k2, f.neg(x2));
                  }
                  accb.extract(rows[g]);
                }
                return m.emplace(key, std::move(rows)).first->second;
              }
              std::vector<std::size_t> need(h.U, 0);
              for (std::size_t n = 0; n < h.n; ++n) need[h.group[n]] += (bra ? xv[ids[n]] : zv[ids[n]]).size();
              for (std::size_t g = 0; g < h.U; ++g) rows[g].reserve(need[g]);
              for (std::size_t n = 0; n < h.n; ++n) {
                const SparseVec& v = bra ? xv[ids[n]] : zv[ids[n]];
                SparseVec& row = rows[h.group[n]];
                for (const auto& [k2, x2] : v) row.emplace_back(k2, h.sign[n] > 0 ? x2 : f.neg(x2));
              }
              for (SparseVec& row : rows) normalize(f, row);
              return m.emplace(key, std::move(rows)).first->second;
            };
            const auto tq1 = clk();
            // phase 1: every task's b sums (their keys fix the split's dense b coordinates)
            for (const std::size_t x : XS) {
              const TaskPlan& tq = plans[x];
              for (const auto& [tfp, ib, jb] : tq.b_vals) {
                sums_of(*tfp, static_cast<std::uint32_t>(ib), true);
                sums_of(*tfp, static_cast<std::uint32_t>(jb), false);
              }
            }
            spt[1] += since(tq1);
            const auto tq2 = clk();
            // b's dense coordinates per domain of each side (the keys its sums carry): the INNER side's sums dense over
            // them, the OUTER side's rows as (index, value) pairs in the inner domain's coordinates (keys outside pair to 0)
            const auto keys_of = [](const std::map<std::pair<int, std::uint32_t>, std::vector<SparseVec>>& m) {
              std::map<int, std::vector<Key>> dk;
              for (const auto& [k, rows] : m) {
                std::vector<Key>& ks = dk[k.first];
                for (const SparseVec& row : rows)
                  for (const auto& kv : row) ks.push_back(kv.first);
              }
              for (auto& [d, ks] : dk) {
                std::sort(ks.begin(), ks.end());
                ks.erase(std::unique(ks.begin(), ks.end()), ks.end());
              }
              return dk;
            };
            const std::map<int, std::vector<Key>> dkb = keys_of(B_m), dkk = keys_of(W_m);
            std::map<std::tuple<int, int, std::uint32_t>, std::vector<std::uint64_t>> dense_m;  // (side, domain, part)
            const auto dense_of = [&](int side, int dom, std::uint32_t part) -> const std::vector<std::uint64_t>& {
              const auto key = std::make_tuple(side, dom, part);
              const auto it = dense_m.find(key);
              if (it != dense_m.end()) return it->second;
              const std::vector<SparseVec>& rows = (side == 0 ? B_m : W_m).at(std::make_pair(dom, part));
              const std::vector<Key>& ks = (side == 0 ? dkb : dkk).at(dom);
              const std::size_t D = ks.size();
              std::vector<std::uint64_t> d(rows.size() * D, 0);
              for (std::size_t u = 0; u < rows.size(); ++u)
                for (const auto& [k2, x2] : rows[u]) d[u * D + static_cast<std::size_t>(std::lower_bound(ks.begin(), ks.end(), k2) - ks.begin())] = x2;
              return dense_m.emplace(key, std::move(d)).first->second;
            };
            struct CRows {
              std::vector<std::uint32_t> off, idx;
              std::vector<std::uint64_t> val;
            };
            std::map<std::tuple<int, int, std::uint32_t, int>, CRows> csr_m;  // (rows' side, domain, part, inner domain)
            const auto csr_of = [&](int side, int dom, std::uint32_t part, int inner) -> const CRows& {
              const auto key = std::make_tuple(side, dom, part, inner);
              const auto it = csr_m.find(key);
              if (it != csr_m.end()) return it->second;
              const std::vector<SparseVec>& rows = (side == 0 ? B_m : W_m).at(std::make_pair(dom, part));
              const std::map<int, std::vector<Key>>& dmap = side == 0 ? dkk : dkb;  // the other side's coordinates
              const auto dk = dmap.find(inner);
              CRows c;
              c.off.push_back(0);
              for (const SparseVec& row : rows) {
                if (dk != dmap.end())
                  for (const auto& [k2, x2] : row) {
                    const auto at2 = std::lower_bound(dk->second.begin(), dk->second.end(), k2);
                    if (at2 != dk->second.end() && *at2 == k2) c.idx.push_back(static_cast<std::uint32_t>(at2 - dk->second.begin())), c.val.push_back(x2);
                  }
                c.off.push_back(static_cast<std::uint32_t>(c.idx.size()));
              }
              return csr_m.emplace(key, std::move(c)).first->second;
            };
            const std::size_t U1 = hb.U, U2 = hk.U;
            // factor a's values per (a pair), shared by the split's tasks
            std::map<std::tuple<int, int, std::uint32_t, std::uint32_t>, std::vector<std::uint64_t>> kg_m;
            // factor a's plain pairing of two half vectors (this thread's caches)
            const auto pair_value = [&](std::uint32_t xid, std::uint32_t zid) {
              const std::uint64_t fk = (std::uint64_t{xid} << 32) | zid;
              const auto fit = fv.find(fk);
              if (fit != fv.end()) return fit->second;
              tc.table1.load(zv[zid]);
              const std::uint64_t v = tc.table1.dot(f, xv[xid]);
              fv.emplace(fk, v);
              tc.entries += 3, tc.fv_entries += 3;
              ++n_fv;
              return v;
            };
            // the split's pairs (u1, u2) as equality patterns: factor a's values at every landed position in layout
            // order, relabeled by first appearance (4 bits each), and chi
            std::vector<std::uint64_t> pcode;
            std::vector<std::int8_t> pchi;
            std::vector<std::size_t> at(P);  // per landed position: its digit in the pattern codes
            if (apat) {
              const int an = plan.factors[static_cast<std::size_t>(a)].n;
              // the relabeling order: the bra positions first, then the ket's (any fixed order is a canonical form; bra
              // first makes every bra half a restricted growth string, at most Bell(|bra|) of them: measured 2026-10-07
              // SU(3) L10 sector 26, layout order 29.7k distinct bra halves at ~8 ms each)
              // (MQM_GRAM_KET_FIRST: the ket positions first -- the kets' coordinates (H U T) are the costly side with
              // the mixed networks: SU(3) L10 sector 26, 22,012 ket projections ~0.5 ms each against ~2.5k bra halves)
              static const bool ket_first = std::getenv("MQM_GRAM_KET_FIRST") != nullptr;
              std::vector<std::pair<int, std::size_t>> ord;  // (0 bra / 1 ket, index in its half), in relabeling order
              for (int side = 0; side < 2; ++side) {
                const bool bra = (side == 0) != ket_first;
                const std::vector<int>& pos = bra ? S.bra : S.ket;
                for (std::size_t k = 0; k < pos.size(); ++k) at[static_cast<std::size_t>(pos[k])] = ord.size(), ord.emplace_back(bra ? 0 : 1, k);
              }
              const auto vals = [&](const Half& h, const std::vector<int>& pos) {
                std::vector<int> v(h.U * pos.size());
                for (std::size_t u = 0; u < h.U; ++u)
                  for (std::size_t k = 0; k < pos.size(); ++k)
                    v[u * pos.size() + k] = acode[static_cast<std::size_t>(lay.positions[static_cast<std::size_t>(pos[k])].letter)][static_cast<std::size_t>(h.comps[h.rep[u] * pos.size() + k])];
                return v;
              };
              const std::vector<int> vb = vals(hb, S.bra), vk = vals(hk, S.ket);
              pcode.resize(U1 * U2), pchi.resize(U1 * U2);
              int lab[16];
              for (std::size_t u1 = 0; u1 < U1; ++u1)
                for (std::size_t u2 = 0; u2 < U2; ++u2) {
                  std::fill(lab, lab + 16, -1);
                  int k = 0;
                  std::uint64_t code = 0;
                  for (std::size_t p = 0; p < P; ++p) {
                    const int v = ord[p].first == 0 ? vb[u1 * S.bra.size() + ord[p].second] : vk[u2 * S.ket.size() + ord[p].second];
                    if (lab[v] < 0) lab[v] = k++;
                    code = (code << 4) | static_cast<std::uint64_t>(lab[v]);
                  }
                  int chi = 1;
                  if (k == an) {  // the relabeling is a whole permutation: its sign is det g
                    int cycles = 0;
                    bool seen[16] = {};
                    for (int i = 0; i < an; ++i) {
                      if (seen[i]) continue;
                      ++cycles;
                      for (int j = i; !seen[j]; j = lab[j]) seen[j] = true;
                    }
                    if ((an - cycles) & 1) chi = (P & 1) ? -1 : 1;
                  }
                  pcode[u1 * U2 + u2] = code, pchi[u1 * U2 + u2] = static_cast<std::int8_t>(chi);
                }
            }
            // Weyl orbits (docs/GRAM.md §4.6 B) where factor a is read in the weight basis with a certified group and no
            // patterns apply: each pair's full tuple at its orbit's representative (sign-fixed sorted Cartan columns, as the
            // grid's orbits), its value the representative's times 1 / scale_h over the landed positions (h: tuple -> rep)
            std::vector<std::uint64_t> wcode, wscale;
            const bool aorb = !apat && wfs[static_cast<std::size_t>(a)] && orb[static_cast<std::size_t>(a)].G && P <= 12 && !no_orbits;
            if (aorb) {
              const FacOrbits& O = orb[static_cast<std::size_t>(a)];
              const std::size_t n = O.G->coords.size();
              wcode.resize(U1 * U2), wscale.resize(U1 * U2);
              std::vector<int> t(P), key(n), sgn(n);
              std::vector<std::size_t> ordc(n);
              std::vector<std::vector<std::uint64_t>> cols(n, std::vector<std::uint64_t>(P, 0));
              std::vector<std::uint64_t> neg(P);
              for (std::size_t u1 = 0; u1 < U1; ++u1)
                for (std::size_t u2 = 0; u2 < U2; ++u2) {
                  const int* cb = &hb.comps[hb.rep[u1] * S.bra.size()];
                  const int* ck = &hk.comps[hk.rep[u2] * S.ket.size()];
                  for (std::size_t k = 0; k < S.bra.size(); ++k) t[static_cast<std::size_t>(S.bra[k])] = cb[k];
                  for (std::size_t k = 0; k < S.ket.size(); ++k) t[static_cast<std::size_t>(S.ket[k])] = ck[k];
                  for (std::size_t i = 0; i < n; ++i) {
                    for (std::size_t p = 0; p < P; ++p) {
                      const APos& ap = O.pos[p];
                      cols[i][p] = ap.k < 0 ? 0 : sw.kind(O.G->kinds[static_cast<std::size_t>(ap.k)]).weight[static_cast<std::size_t>((t[p] / ap.div) % ap.dim)][O.G->coords[i]];
                    }
                    for (std::size_t p = 0; p < P; ++p) neg[p] = f.neg(cols[i][p]);
                    sgn[i] = neg < cols[i] ? 1 : 0;
                    if (sgn[i]) cols[i].swap(neg);
                    ordc[i] = i;
                  }
                  std::stable_sort(ordc.begin(), ordc.end(), [&](std::size_t x2, std::size_t y2) { return cols[x2] < cols[y2]; });
                  for (std::size_t i = 0; i < n; ++i) key[i] = static_cast<int>(2 * ordc[i]) + sgn[ordc[i]];
                  const auto hit = O.G->by_signed.find(key);
                  std::uint64_t code = 0, scal = 1;
                  for (std::size_t p = 0; p < P; ++p) {
                    const APos& ap = O.pos[p];
                    int c = ap.k < 0 ? 0 : (t[p] / ap.div) % ap.dim;
                    if (ap.k >= 0 && hit != O.G->by_signed.end()) {
                      const std::uint64_t sc = hit->second.scale[static_cast<std::size_t>(ap.k)][static_cast<std::size_t>(c)];
                      scal = f.mul(scal, sc == 1 || sc == f.p - 1 ? sc : f.inv(sc));  // +-1 its own inverse (no exponentiation)
                      c = hit->second.perm[static_cast<std::size_t>(ap.k)][static_cast<std::size_t>(c)];
                    }
                    code = (code << 5) | static_cast<std::uint64_t>(c);
                  }
                  wcode[u1 * U2 + u2] = code, wscale[u1 * U2 + u2] = scal;
                }
            }
            // the split's distinct codes (patterns or orbit representatives) and each pair's index among them: kg_of looks a
            // factor pair's values up once per distinct code, then gathers (a hash lookup per pair and factor pair before:
            // measured 2026-10-08 SU(3) L10, the top of sectors 26 and 28)
            std::vector<std::uint64_t> codes;
            std::vector<std::uint32_t> cidx;
            if (apat || aorb) {
              const std::vector<std::uint64_t>& cv = apat ? pcode : wcode;
              std::unordered_map<std::uint64_t, std::uint32_t> at_code;
              at_code.reserve(cv.size());
              cidx.resize(cv.size());
              for (std::size_t i = 0; i < cv.size(); ++i) {
                const auto [it, added] = at_code.emplace(cv[i], static_cast<std::uint32_t>(codes.size()));
                if (added) codes.push_back(cv[i]);
                cidx[i] = it->second;
              }
            }
            const auto kg_of = [&](const Task::Factor& tf, std::uint32_t ia, std::uint32_t ja) -> const std::vector<std::uint64_t>& {
              const auto key = std::make_tuple(tf.xdom, tf.zdom, ia, ja);
              const auto it = kg_m.find(key);
              if (it != kg_m.end()) return it->second;
              std::vector<std::uint64_t> K(U1 * U2, 0);
              if (g_timers) ++g_kg_tables, g_kg_elems += static_cast<long>(U1 * U2), g_kg_codes += static_cast<long>(codes.size());
              if (apat) {
                // values per pattern for this factor pair, kept by the thread across the sector's probes
                thread_local std::map<std::tuple<std::uint64_t, std::size_t, int, int, std::uint32_t, std::uint32_t>, std::pair<FlatMap<std::uint64_t, std::uint64_t, MixHash>, int>> pmemo;  // open addressing: the lookups were most of kg_of (SU(3) L10 sector 26: 312M per pass)
                thread_local std::pair<std::uint64_t, std::size_t> pstamp{~std::uint64_t{0}, 0};
                thread_local std::size_t pentries = 0;  // values held, every factor pair: bounded (the thread's memory)
                if (pstamp != std::make_pair(call, s)) pmemo.clear(), pentries = 0, pstamp = {call, s};
                if (pentries > (std::size_t{1} << 21)) pmemo.clear(), pentries = 0, g_kg_clears += g_timers ? 1 : 0;
                auto& [memo, checked] = pmemo[std::make_tuple(call, s, tf.xdom, tf.zdom, ia, ja)];
                std::vector<std::uint64_t> val(codes.size());
                for (std::size_t c = 0; c < codes.size(); ++c) {
                  const std::uint64_t code = codes[c];
                  auto mit = memo.find(code);
                  if (mit == memo.end()) {
                    const SharedKey sk{0, tf.xdom, tf.zdom, ia, ja, code};
                    std::uint64_t v = 0;
                    if (g_timers) ++g_kg_memo_miss;
                    if (!shared_find(sk, v)) {
                      if (g_timers) ++g_kg_shared_miss;
                      // the representative: each landed position's factor-a value its label
                      for (std::size_t p = 0; p < P; ++p) {
                        const int l = lay.positions[p].letter;
                        comp[p] = static_cast<int>((code >> (4 * (P - 1 - at[p]))) & 15u) * pdiv[static_cast<std::size_t>(l)];
                      }
                      const std::uint32_t xid = x_index(tf, ia, comp.data()), zid = z_index(tf, ja, comp.data());
                      v = pair_value(xid, zid);
                      shared_put(sk, v), ++g_pattern_values;
                    }
                    mit = memo.emplace(code, v).first, ++pentries;
                  }
                  val[c] = mit->second;
                }
                for (std::size_t i = 0; i < U1 * U2; ++i) {
                  const std::uint64_t vi = val[cidx[i]];
                  K[i] = pchi[i] < 0 ? f.neg(vi) : vi;
                  if (checked < 8 && (i % 7) == 3) {  // run-time certificate: a few pairs' direct values (a half vector
                    ++checked;                         // on this factor can cost ms: only the two halves involved)
                    const std::size_t u1 = i / U2, u2 = i % U2;
                    const int* cb = &hb.comps[hb.rep[u1] * S.bra.size()];
                    const int* ck = &hk.comps[hk.rep[u2] * S.ket.size()];
                    for (std::size_t k = 0; k < S.bra.size(); ++k) comp[static_cast<std::size_t>(S.bra[k])] = cb[k];
                    for (std::size_t k = 0; k < S.ket.size(); ++k) comp[static_cast<std::size_t>(S.ket[k])] = ck[k];
                    const std::uint64_t direct = pair_value(x_index(tf, ia, comp.data()), z_index(tf, ja, comp.data()));
                    if (direct != K[i]) throw std::logic_error("gram: factor a's equality pattern differs from its direct value");
                  }
                }
                return kg_m.emplace(key, std::move(K)).first->second;
              }
              if (aorb) {
                // values per orbit representative for this factor pair, kept by the thread across the sector's probes
                thread_local std::map<std::tuple<std::uint64_t, std::size_t, int, int, std::uint32_t, std::uint32_t>, std::pair<FlatMap<std::uint64_t, std::uint64_t, MixHash>, int>> omemo;  // open addressing: the lookups were most of kg_of (SU(3) L10 sector 26: 312M per pass)
                thread_local std::pair<std::uint64_t, std::size_t> ostamp{~std::uint64_t{0}, 0};
                thread_local std::size_t oentries = 0;  // values held, every factor pair: bounded (the thread's memory)
                if (ostamp != std::make_pair(call, s)) omemo.clear(), oentries = 0, ostamp = {call, s};
                if (oentries > (std::size_t{1} << 21)) omemo.clear(), oentries = 0, g_kg_clears += g_timers ? 1 : 0;
                auto& [memo, checked] = omemo[std::make_tuple(call, s, tf.xdom, tf.zdom, ia, ja)];
                const FacOrbits& O = orb[static_cast<std::size_t>(a)];
                std::vector<std::uint64_t> val(codes.size());
                for (std::size_t c = 0; c < codes.size(); ++c) {
                  const std::uint64_t code = codes[c];
                  auto mit = memo.find(code);
                  if (mit == memo.end()) {
                    const SharedKey sk{1, tf.xdom, tf.zdom, ia, ja, code};
                    std::uint64_t v = 0;
                    if (g_timers) ++g_kg_memo_miss;
                    if (!shared_find(sk, v)) {
                      if (g_timers) ++g_kg_shared_miss;
                      // the representative: each landed position's factor-a component from the code (other parts 0)
                      for (std::size_t p = 0; p < P; ++p) {
                        const APos& ap = O.pos[p];
                        comp[p] = ap.k < 0 ? 0 : static_cast<int>((code >> (5 * (P - 1 - p))) & 31u) * ap.div;
                      }
                      v = pair_value(x_index(tf, ia, comp.data()), z_index(tf, ja, comp.data()));
                      shared_put(sk, v), ++g_pattern_values;
                    }
                    mit = memo.emplace(code, v).first, ++oentries;
                  }
                  val[c] = mit->second;
                }
                for (std::size_t i = 0; i < U1 * U2; ++i) {
                  K[i] = f.mul(val[cidx[i]], wscale[i]);
                  if (checked < 8 && (i % 7) == 3) {  // run-time certificate: a few pairs' direct values
                    ++checked;
                    const std::size_t u1 = i / U2, u2 = i % U2;
                    const int* cb = &hb.comps[hb.rep[u1] * S.bra.size()];
                    const int* ck = &hk.comps[hk.rep[u2] * S.ket.size()];
                    for (std::size_t k = 0; k < S.bra.size(); ++k) comp[static_cast<std::size_t>(S.bra[k])] = cb[k];
                    for (std::size_t k = 0; k < S.ket.size(); ++k) comp[static_cast<std::size_t>(S.ket[k])] = ck[k];
                    const std::uint64_t direct = pair_value(x_index(tf, ia, comp.data()), z_index(tf, ja, comp.data()));
                    if (direct != K[i]) throw std::logic_error("gram: factor a's Weyl orbit value differs from its direct value");
                  }
                }
                return kg_m.emplace(key, std::move(K)).first->second;
              }
              // direct values: each ket column loaded once for its bras (measured 2026-10-07 SU(3) L10 sector 27: a load per
              // pair made these tables most of the split's time)
              const std::vector<std::uint32_t> xa = ids_of(tf, ia, true), za = ids_of(tf, ja, false);
              for (std::size_t u2 = 0; u2 < U2; ++u2) {
                bool loaded = false;
                for (std::size_t u1 = 0; u1 < U1; ++u1) {
                  const std::uint64_t fk = (std::uint64_t{xa[u1]} << 32) | za[u2];
                  const auto fit = fv.find(fk);
                  if (fit != fv.end()) {
                    K[u1 * U2 + u2] = fit->second;
                    continue;
                  }
                  if (!loaded) tc.table1.load(zv[za[u2]]), loaded = true;
                  const std::uint64_t v = tc.table1.dot(f, xv[xa[u1]]);
                  fv.emplace(fk, v);
                  tc.entries += 3, tc.fv_entries += 3;
                  ++n_fv;
                  K[u1 * U2 + u2] = v;
                }
              }
              return kg_m.emplace(key, std::move(K)).first->second;
            };
            spt[2] += since(tq2);
            // The contraction order: the outer loop over the half of fewer groups (the inner tables cost U1 U2 D either
            // way): T = Kg^T B per (a pair, bra part) with the ket's rows outer, or S = Kg W with the bra's rows outer
            const bool ket_inner = U1 < U2;
            const std::size_t Uin = ket_inner ? U2 : U1, Uout = ket_inner ? U1 : U2;
            // the split's inner tables, shared by its tasks: by inner key id, a slot in inner_tabs (deque: stable
            // references); the slots are reset when the split ends
            thread_local std::vector<std::int32_t> inner_slot;
            if (inner_slot.size() < n_gin) inner_slot.resize(n_gin, -1);
            std::deque<std::vector<std::uint64_t>> inner_tabs;
            std::vector<std::uint32_t> inner_ids;
            double sm_live = 0, sm_peak = 0, sm_made = 0;  // (build n41, MQM_GRAM_SPLIT_MEM) the inner tables' bytes: live, their peak, all made
            // 2026-12-02, build n39: an inner table goes after the last task of the split that reads it
            // (inner_last: by inner key id, that task's index in XS), and a table's storage is kept by the thread for the
            // next ones (spare: at most MQM_GRAM_SPARE_MB, default 64, a thread) instead of going back to the allocator.
            // Before, every table stayed to the split's end: a split valued for every split task of the sector (a chunk
            // of splits) held them all -- 240 GB on 128 threads in SU(4) L11's X:8 -- and each new table was fresh
            // memory from the system: in the 128-thread profile of n36 19 % of the working threads were in page faults
            // on them and 9 % in malloc / free. MQM_GRAM_INNER_EVICT=0: kept to the split's end as before.
            static const bool inner_evict = !(std::getenv("MQM_GRAM_INNER_EVICT") && std::string(std::getenv("MQM_GRAM_INNER_EVICT")) == "0");
            static const std::size_t spare_max = (std::getenv("MQM_GRAM_SPARE_MB") ? std::strtoull(std::getenv("MQM_GRAM_SPARE_MB"), nullptr, 10) : std::size_t{64}) << 17;  // in 8-byte cells
            // (build n41) the kept storage in bins by size (capacities are powers of two): taking and giving back
            // a table is O(1) -- n39 / n40 searched one list of up to 256 for the best fit at every table, and
            // X:10 of L11 (millions of small tables) went from ~175 s to 204 s on 64 threads
            thread_local std::array<std::vector<std::vector<std::uint64_t>>, 48> spare;
            thread_local std::size_t spare_cells = 0;
            thread_local std::vector<std::uint32_t> inner_last;
            const auto bin_of = [](std::size_t n) {  // the smallest b with 2^b >= n
              std::size_t b = 0;
              while ((std::size_t{1} << b) < n) ++b;
              return b;
            };
            const auto recycle = [&](std::vector<std::uint64_t>& v) {
              const std::size_t cap = v.capacity();
              if (!cap) return;
              const std::size_t b = bin_of(cap);
              if (cap == (std::size_t{1} << b) && b < spare.size() && spare_cells + cap <= spare_max && spare[b].size() < 64) {
                v.clear();
                spare_cells += cap;
                spare[b].push_back(std::move(v));
              }
              std::vector<std::uint64_t>().swap(v);
            };
            const auto fresh_table = [&](std::size_t n) {
              std::vector<std::uint64_t> v;
              const std::size_t b = bin_of(std::max<std::size_t>(n, 64));
              if (b < spare.size() && !spare[b].empty()) {
                v = std::move(spare[b].back());
                spare[b].pop_back();
                spare_cells -= v.capacity();
                v.clear();
              } else {
                v.reserve(std::size_t{1} << b);
              }
              return v;
            };
            struct TabsRecycle {  // the tables left at the split's end
              std::deque<std::vector<std::uint64_t>>& tabs;
              const decltype(recycle)& put;
              ~TabsRecycle() {
                for (auto& t : tabs) put(t);
              }
            } tabs_recycle{inner_tabs, recycle};
            if (inner_evict) {
              if (inner_last.size() < n_gin) inner_last.resize(n_gin, 0);
              for (std::size_t xi = 0; xi < XS.size(); ++xi) {
                const SplitKeys& K = skeys[XS[xi]];
                for (const std::uint32_t gid : (ket_inner ? K.gin_s : K.gin_t)) inner_last[gid] = static_cast<std::uint32_t>(xi);
              }
            }
            struct SlotReset {
              std::vector<std::int32_t>& slot;
              std::vector<std::uint32_t>& ids;
              ~SlotReset() {
                for (const std::uint32_t id : ids) slot[id] = -1;
              }
            } inner_reset{inner_slot, inner_ids};
            // (build n45) the tables' 128-bit accumulator kept by the thread across splits (a new one per split before:
            // twice a table's size made and given back per split); dropped at a split's end when above the kept
            // storage's bound
            thread_local std::vector<unsigned __int128> acc;
            struct AccBound {
              std::vector<unsigned __int128>& a;
              std::size_t max_cells;
              ~AccBound() {
                if (a.capacity() > max_cells) std::vector<unsigned __int128>().swap(a);
              }
            } acc_bound{acc, spare_max / 2};
            std::vector<const std::vector<std::uint64_t>*> inner;
            std::vector<const CRows*> outer;
            std::vector<char> need_in, need_out;
            for (std::size_t xi = 0; xi < XS.size(); ++xi) {
              const std::size_t x = XS[xi];
              const TaskPlan& tq = plans[x];
              const SplitKeys& K = skeys[x];
              const Task::Factor& fa = *tq.fa;
              const Task::Factor& fb = *fb_of[x];
              const int idom = ket_inner ? fb.zdom : fb.xdom;
              const std::map<int, std::vector<Key>>& dmap = ket_inner ? dkk : dkb;
              const auto dk = dmap.find(idom);
              const std::size_t D = dk == dmap.end() ? 0 : dk->second.size();
              if (!D) continue;  // the inner side's b sums vanish at this split
              const auto tq3 = clk();
              const std::vector<InKey>& ins = ket_inner ? K.in_s : K.in_t;
              const std::vector<std::uint32_t>& gins = ket_inner ? K.gin_s : K.gin_t;
              const std::vector<std::uint32_t>& outs = ket_inner ? K.out_s : K.out_t;
              const std::vector<std::uint32_t>& in_of = ket_inner ? K.is_of : K.it_of;
              const std::vector<std::uint32_t>& out_of = ket_inner ? K.os_of : K.ot_of;
              // a later prime: the inner tables and outer rows of the entries still open only
              need_in.assign(ins.size(), keep.empty() ? 1 : 0), need_out.assign(outs.size(), keep.empty() ? 1 : 0);
              if (!keep.empty())
                for (std::size_t e2 = 0; e2 < in_of.size(); ++e2)
                  if (keep[x][e2]) need_in[in_of[e2]] = 1, need_out[out_of[e2]] = 1;
              inner.assign(ins.size(), nullptr);
              for (std::size_t i = 0; i < ins.size(); ++i) {
                if (!need_in[i]) continue;
                std::int32_t& slot = inner_slot[gins[i]];
                if (slot < 0) {
                  const auto& [kx, kz, ia, ja, dm, ipart] = ins[i];
                  const auto tk0 = clk();
                  const std::vector<std::uint64_t>& Kg = kg_of(fa, ia, ja);
                  spt[5] += since(tk0);
                  const std::vector<std::uint64_t>& Dn = dense_of(ket_inner ? 1 : 0, dm, ipart);
                  // (measured 2026-10-08, reverted: writing M row by row in 64 bits with a remainder per cell was slower
                  // than these 128-bit accumulators -- SU(3) L10 sectors 27 / 28 inner 19.3 / 12.7 -> 20.3 / 15.0 thread s)
                  // 2026-12-01: under a wide prime each cell takes at most one product per ui, so every
                  // lazy_terms() - 1 rows the cells are folded (Uin past it threw before: SU(4) L11)
                  const std::size_t fold = wide ? std::max<std::size_t>(1, f.lazy_terms() - 1) : ~std::size_t{0};
                  // 2026-12-03, build n48: the table M = Kg x Dn in tiles. Before, each (ui, uo) swept a
                  // whole row of 128-bit sums (D cells) and the sums of one table (Uout x D x 16 bytes: tens of MB)
                  // were swept Uin times: the two lines of this product were 58 % of the thread time of SU(4) L11's
                  // X:8 (stack samples, 128 threads) and bound by memory traffic, not arithmetic. Here a tile of at
                  // most 16,384 sums (256 kB: a core's L2) -- UB rows of M by CB columns -- takes every ui before the
                  // next tile, and is reduced into M while still in cache. Each cell receives the same products in
                  // the same order (folded at the same counts), so M is the same. MQM_GRAM_INNER_TILED=0: as before.
                  static const bool tiled = !(std::getenv("MQM_GRAM_INNER_TILED") && std::string(std::getenv("MQM_GRAM_INNER_TILED")) == "0");
                  std::vector<std::uint64_t> M = fresh_table(Uout * D);  // (n38: filled as it is made; n39: a kept table's storage)
                  if (tiled) {
                    thread_local std::vector<char> live;       // the rows of Dn with a nonzero
                    thread_local std::vector<unsigned __int128> tile;
                    live.assign(Uin, 0);
                    for (std::size_t ui = 0; ui < Uin; ++ui) {
                      const std::uint64_t* row = &Dn[ui * D];
                      bool any = false;
                      for (std::size_t c = 0; c < D && !any; ++c) any = row[c] != 0;
                      live[ui] = any ? 1 : 0;
                    }
                    constexpr std::size_t kTile = std::size_t{1} << 14;
                    const std::size_t CB = std::min<std::size_t>(D, std::max<std::size_t>(64, std::min<std::size_t>(1024, kTile / std::max<std::size_t>(1, Uout))));
                    const std::size_t UB = std::max<std::size_t>(1, kTile / CB);
                    M.resize(Uout * D);
                    tile.resize(UB * CB);
                    for (std::size_t u0 = 0; u0 < Uout; u0 += UB) {
                      const std::size_t u1 = std::min(Uout, u0 + UB);
                      for (std::size_t c0 = 0; c0 < D; c0 += CB) {
                        const std::size_t w = std::min(D, c0 + CB) - c0;
                        const std::size_t cells = (u1 - u0) * w;
                        std::fill(tile.begin(), tile.begin() + static_cast<std::ptrdiff_t>(cells), 0);
                        std::size_t since_fold = 0;
                        for (std::size_t ui = 0; ui < Uin; ++ui) {
                          if (!live[ui]) continue;
                          if (++since_fold == fold) {
                            for (std::size_t t2 = 0; t2 < cells; ++t2) tile[t2] = mod128(tile[t2]);
                            since_fold = 1;
                          }
                          const std::uint64_t* row = &Dn[ui * D + c0];
                          for (std::size_t uo = u0; uo < u1; ++uo) {
                            const std::uint64_t kv = ket_inner ? Kg[uo * U2 + ui] : Kg[ui * U2 + uo];
                            if (!kv) continue;
                            unsigned __int128* ar = &tile[(uo - u0) * w];
                            if (wide) {
                              for (std::size_t c = 0; c < w; ++c) ar[c] += static_cast<unsigned __int128>(kv) * row[c];
                            } else {
                              for (std::size_t c = 0; c < w; ++c) ar[c] += static_cast<unsigned __int128>(kv * row[c]);
                            }
                          }
                        }
                        for (std::size_t uo = u0; uo < u1; ++uo) {
                          const unsigned __int128* ar = &tile[(uo - u0) * w];
                          std::uint64_t* mr = &M[uo * D + c0];
                          for (std::size_t c = 0; c < w; ++c) mr[c] = mod128(ar[c]);
                        }
                      }
                    }
                  } else {
                  std::size_t since_fold = 0;
                  acc.assign(Uout * D, 0);
                  for (std::size_t ui = 0; ui < Uin; ++ui) {
                    const std::uint64_t* row = &Dn[ui * D];
                    bool any = false;
                    for (std::size_t c = 0; c < D && !any; ++c) any = row[c] != 0;
                    if (!any) continue;
                    if (++since_fold == fold) {
                      for (auto& x : acc) x = mod128(x);
                      since_fold = 1;
                    }
                    for (std::size_t uo = 0; uo < Uout; ++uo) {
                      const std::uint64_t kv = ket_inner ? Kg[uo * U2 + ui] : Kg[ui * U2 + uo];
                      if (!kv) continue;
                      unsigned __int128* ar = &acc[uo * D];
                      if (wide) {  // a wide prime: 128-bit products (Uin of them per cell: checked below)
                        for (std::size_t c = 0; c < D; ++c) ar[c] += static_cast<unsigned __int128>(kv) * row[c];
                      } else {
                        for (std::size_t c = 0; c < D; ++c) ar[c] += static_cast<unsigned __int128>(kv * row[c]);
                      }
                    }
                  }
                  for (std::size_t i2 = 0; i2 < Uout * D; ++i2) M.push_back(mod128(acc[i2]));
                  }
                  slot = static_cast<std::int32_t>(inner_tabs.size());
                  if (split_mem) sm_live += 8.0 * static_cast<double>(M.size()), sm_made += 8.0 * static_cast<double>(M.size()), sm_peak = std::max(sm_peak, sm_live);
                  inner_tabs.push_back(std::move(M)), inner_ids.push_back(gins[i]);
                }
                inner[i] = &inner_tabs[static_cast<std::size_t>(slot)];
              }
              outer.assign(outs.size(), nullptr);
              for (std::size_t o = 0; o < outs.size(); ++o)
                if (need_out[o]) outer[o] = ket_inner ? &csr_of(0, fb.xdom, outs[o], idom) : &csr_of(1, fb.zdom, outs[o], idom);
              spt[3] += since(tq3);
              const auto tq4 = clk();
              for (std::size_t e2 = 0; e2 < in_of.size(); ++e2) {
                if (!kept(x, e2)) continue;
                const std::vector<std::uint64_t>& M = *inner[in_of[e2]];
                const CRows& C = *outer[out_of[e2]];
                unsigned __int128 sum = 0;
                // 2026-12-01: under a wide prime the sum is folded every lazy_terms() - 1 products, in chunks
                // (C.off[Uout] past it threw before: SU(4) L11)
                const std::size_t fold = wide ? std::max<std::size_t>(1, f.lazy_terms() - 1) : ~std::size_t{0};
                std::size_t cnt = 0;
                for (std::size_t uo = 0; uo < Uout; ++uo) {
                  const std::uint64_t* mrow = &M[uo * D];
                  if (wide) {
                    for (std::uint32_t e0 = C.off[uo]; e0 < C.off[uo + 1];) {
                      if (cnt >= fold) sum = mod128(sum), cnt = 0;
                      const std::uint32_t e1 = static_cast<std::uint32_t>(std::min<std::size_t>(C.off[uo + 1], e0 + (fold - cnt)));
                      for (std::uint32_t e = e0; e < e1; ++e) sum += static_cast<unsigned __int128>(mrow[C.idx[e]]) * C.val[e];
                      cnt += e1 - e0, e0 = e1;
                    }
                  } else {
                    for (std::uint32_t e = C.off[uo]; e < C.off[uo + 1]; ++e) sum += static_cast<unsigned __int128>(mrow[C.idx[e]] * C.val[e]);
                  }
                }
                n_comb += static_cast<std::int64_t>(C.off[Uout]);
                // 2026-12-02, build n38: a chunk of splits (snc > 1) adds each value, times the task's
                // coefficient and the split's sign, straight into its row: the per unit pair accumulators below are
                // 32 bytes a unit pair of EVERY split task per chunk in work -- n37's chunks of splits, which take every
                // split task, were killed at 240 GB in SU(4) L11's X:8 on 128 threads (a chunk of tasks held a 22nd).
                if (snc > 1) {
                  const std::uint64_t v2 = f.mul(tasks[ts[x]].coef, mod128(sum));
                  std::uint64_t& slot2 = out[eid[x][e2]];
                  slot2 = eps < 0 ? f.sub(slot2, v2) : f.add(slot2, v2);
                  continue;
                }
                unsigned __int128& a2 = (eps < 0 ? sneg : spos)[x][e2];  // reduced once per probe below
                a2 += wide ? mod128(sum) : sum;  // a wide prime: each sum reduced first (it may hold 2^16 products)
                if (a2 >> 124) a2 = mod128(a2);
              }
              spt[4] += since(tq4);
              if (inner_evict)  // (build n39) the tables this task read last
                for (std::size_t i = 0; i < ins.size(); ++i)
                  if (inner_last[gins[i]] == xi && inner_slot[gins[i]] >= 0) {
                    if (split_mem) sm_live -= 8.0 * static_cast<double>(inner_tabs[static_cast<std::size_t>(inner_slot[gins[i]])].size());
                    recycle(inner_tabs[static_cast<std::size_t>(inner_slot[gins[i]])]);
                  }
            }
            if (split_mem) {  // (build n41) this split's account
              double v[7] = {0, 0, 0, 0, 0, sm_peak, sm_made};
              for (const auto* m : {&B_m, &W_m})
                for (const auto& [k2, rows] : *m)
                  for (const SparseVec& row : rows) v[1] += 16.0 * static_cast<double>(row.capacity()) + 24.0;
              for (const auto& [k2, d] : dense_m) v[2] += 8.0 * static_cast<double>(d.capacity());
              for (const auto& [k2, c] : csr_m) v[3] += 4.0 * static_cast<double>(c.off.capacity() + c.idx.capacity()) + 8.0 * static_cast<double>(c.val.capacity());
              for (const auto& [k2, K2] : kg_m) v[4] += 8.0 * static_cast<double>(K2.capacity());
              v[0] = v[1] + v[2] + v[3] + v[4] + v[5];
              const std::lock_guard<std::mutex> hold(stats_lock);
              ++sm_splits;
              if (v[0] > sm_top[0]) std::copy(v, v + 7, sm_top);
              for (int i2 = 0; i2 < 7; ++i2) sm_max[i2] = std::max(sm_max[i2], v[i2]);
            }
          };
          const auto each_split = [&](auto&& self, std::size_t l, std::size_t v, int left) -> void {
            if (l == NLt) {
              process();
              return;
            }
            if (v == qv[l].size()) {
              if (left == 0) self(self, l + 1, 0, l + 1 < NLt ? need[l + 1] : 0);
              return;
            }
            for (int tk = std::min(left, qc[l][v]); tk >= 0; --tk) {
              take[l][v] = tk;
              self(self, l, v + 1, left - tk);
            }
            take[l][v] = 0;
          };
          each_split(each_split, 0, 0, NLt ? need[0] : 0);
        }
        if (std::getenv("MQM_GRAM_SPLIT_STATS")) {
          const std::lock_guard<std::mutex> hold(stats_lock);
          for (int i = 0; i < 5; ++i) sp_time[i] += spt[i];
          sp_time[5] += since(tsp0);
          sp_kg += spt[5];
        }
        for (const auto& XS0 : sxs)
          for (const std::size_t x : XS0) {
            const Task& t = tasks[ts[x]];
            for (std::size_t e2 = 0; e2 < spos[x].size(); ++e2) {
              if (!spos[x][e2] && !sneg[x][e2]) continue;
              std::uint64_t& slot = out[eid[x][e2]];
              slot = f.add(slot, f.mul(t.coef, f.sub(mod128(spos[x][e2]), mod128(sneg[x][e2]))));
            }
          }
        tcomb += since(tsp0);
      }
      const std::lock_guard<std::mutex> hold(stats_lock);
      st.half_vectors += n_half, st.factor_values += n_fv, st.combines += n_comb;
      st.seconds_pivots += tpiv, st.seconds_bras += tbra, st.seconds_kets += tket, st.seconds_combine += tcomb;
      st.seconds_half += thalf, st.seconds_transform += ttr, st.seconds_images += timg, st.seconds_collect += tcol, st.seconds_dots += tdot;
      for (int q = 0; q < 4; ++q) g_by_k[q] += by_k[q], g_n_by_k[q] += n_by_k[q], g_e_by_k[q] += e_by_k[q];
      g_walk += twalk;
    };
    // every probe (images included: measured 2026-10-07, Gram entries are not C-eigenpolynomials in general -- C maps a
    // (p,q) channel to (q,p) -- so an image's value is not determined by its probe's; SU(3) L10 sector 28 entry 8: a
    // nonzero probe value with a zero image value)
    std::vector<char> valued(nq, 1);
    std::vector<std::uint64_t> cinv;
    // The work items: a probe each, or with fewer probes than twice the threads, chunks of a probe's tasks each into its
    // own row, summed after (tasks may add into one entry). Measured 2026-10-07 SU(3) L11: sector 1, ONE probe and 1553
    // tasks, ran on one thread for minutes while three waited.
    const std::size_t T = ts.size();
    // Per-probe rows (2026-10-09: SU(2) L14 sector X^8 psi^4 was valued for 146 min over two runs and none of
    // it kept, the sector cache entry being written for a finished sector only). A probe's row of ev, once valued in full,
    // is appended to gramrow_<the sector's key>.bin and read back instead of valued; the sector cache entry replaces the
    // file. A row does not depend on which probes are switched on (the confirmation's revaluation below reads them too).
    // Record: probe, its monomial's hash, ne, the ne values, a checksum of those; the file's valid part ends at the first
    // record that fails (one cut short by a stop), and is cut there before the next append.
    std::string rpath;
    if (!spath.empty()) rpath = cache_dir + "/gramrow_" + spath.substr(spath.size() - 20, 16) + ".bin";
    std::vector<char> have(nq, 0);  // ev rows read back (not valued again)
    std::size_t rows_read = 0, rows_valued = 0;  // rows read back, rows valued (every run_eval)
    std::unique_ptr<std::FILE, int (*)(std::FILE*)> rfile(nullptr, &std::fclose);
    std::mutex rlock;
    const auto fnv = [](const char* p, std::size_t n) {
      std::uint64_t h = 1469598103934665603ull;
      for (std::size_t i = 0; i < n; ++i) h = (h ^ static_cast<unsigned char>(p[i])) * 1099511628211ull;
      return h;
    };
    // A row depends on the entries valued too: a later prime values the open ones, then (eval_phase 1) the ones its probes'
    // check failed. The phase goes into the record's hash: a restart reads each phase's rows into that phase only.
    int eval_phase = 0;
    const auto mono_hash = [&](std::size_t q) {
      std::uint64_t h = 1469598103934665603ull ^ (0x9e3779b97f4a7c15ull * static_cast<std::uint64_t>(eval_phase));
      for (const auto& c : qs[q].comps) {
        h = (h ^ 0x1ffu) * 1099511628211ull;
        for (const int x : c) h = (h ^ static_cast<std::uint32_t>(x)) * 1099511628211ull;
      }
      return h;
    };
    const std::size_t rec = (ne + 4) * 8;  // one record's bytes
    // 2026-12-02, build n33: MQM_GRAM_COOP -- the row file is shared by the processes working the sector:
    // every row is one O_APPEND write (appends by several processes do not interleave), the file is made with its
    // header by a link (never seen without it), a reader takes the whole checked records and never cuts the file
    // (a tail still being written is read at the next look), and the file stays (the script removes the row files).
    const bool coop_rows = coop && !rpath.empty();
    struct RowFd {
      int fd = -1;
      ~RowFd() {
        if (fd >= 0) ::close(fd);
      }
    } row_fd;
    const auto read_rows = [&]() {
      std::fill(have.begin(), have.end(), 0);
      rows_read = 0;
      if (rpath.empty()) return;
      // (build n33: record by record -- the whole file in one string before, 1.4 GB for SU(4) L11's sector X:7,psi:2)
      std::unique_ptr<std::FILE, int (*)(std::FILE*)> fin(std::fopen(rpath.c_str(), "rb"), &std::fclose);
      if (!fin) return;
      std::error_code ec0;
      const std::uintmax_t size = std::filesystem::file_size(rpath, ec0);
      std::size_t good = 0;  // the file's valid part
      char magic[8];
      if (std::fread(magic, 1, 8, fin.get()) == 8 && std::memcmp(magic, "MQMGROW1", 8) == 0) {
        good = 8;
        std::string r(rec, '\0');
        while (std::fread(r.data(), 1, rec, fin.get()) == rec) {
          std::uint64_t w[3], ck;
          std::memcpy(w, r.data(), sizeof w);
          std::memcpy(&ck, r.data() + rec - 8, 8);
          if (ck != fnv(r.data(), rec - 8) || w[2] != ne || w[0] >= nq) break;
          good += rec;
          if (w[1] != mono_hash(w[0])) continue;  // the other phase's row (or a probe set that changed): not this one
          if (!probe_on.empty() && !probe_on[w[0]]) continue;  // ev holds the probes switched on only
          if (ne) std::memcpy(&ev[w[0] * ne], r.data() + 24, ne * 8);
          if (!have[w[0]]) have[w[0]] = 1, ++rows_read;
        }
      }
      fin.reset();
      if (!coop_rows && !ec0 && good < size) {
        std::error_code ec;
        if (good) std::filesystem::resize_file(rpath, good, ec);
        else std::filesystem::remove(rpath, ec);
      }
    };
    const auto write_row = [&](std::size_t q) {
      if (rpath.empty()) return;
      std::string r(rec, '\0');
      const std::uint64_t head[3] = {static_cast<std::uint64_t>(q), mono_hash(q), static_cast<std::uint64_t>(ne)};
      std::memcpy(r.data(), head, sizeof head);
      if (ne) std::memcpy(r.data() + 24, &ev[q * ne], ne * 8);
      const std::uint64_t ck = fnv(r.data(), rec - 8);
      std::memcpy(r.data() + rec - 8, &ck, 8);
      const std::lock_guard<std::mutex> hold(rlock);
      if (coop_rows) {
        if (row_fd.fd < 0) {
          const std::string tmp = rpath + tmp_ext;
          const int fd0 = ::open(tmp.c_str(), O_CREAT | O_TRUNC | O_WRONLY, 0644);
          if (fd0 >= 0) {
            const ssize_t n8 = ::write(fd0, "MQMGROW1", 8);
            ::close(fd0);
            if (n8 == 8 && ::link(tmp.c_str(), rpath.c_str()) != 0) {}  // (there already: another process made it)
            ::unlink(tmp.c_str());
          }
          row_fd.fd = ::open(rpath.c_str(), O_WRONLY | O_APPEND);
        }
        if (row_fd.fd >= 0) {
          const ssize_t n = ::write(row_fd.fd, r.data(), r.size());
          if (n != static_cast<ssize_t>(r.size())) std::fprintf(stderr, "gram: sector %zu: a row of %zu bytes not written whole (%zd)\n", s, r.size(), n);
        }
        return;
      }
      if (!rfile) {
        std::error_code ec;
        const auto size = std::filesystem::file_size(rpath, ec);
        const bool fresh = ec || size < 8;
        rfile.reset(std::fopen(rpath.c_str(), fresh ? "wb" : "ab"));
        if (!rfile) return;  // not kept: the sector is valued all the same
        if (fresh) std::fwrite("MQMGROW1", 1, 8, rfile.get());
      }
      std::fwrite(r.data(), 1, r.size(), rfile.get());
      std::fflush(rfile.get());
    };
    // 2026-11-28 (su3, SU(3) L12): MQM_GRAM_PROBE_SLICE="k1,k2,.../n" with MQM_GRAM_SECTOR_JOB and MQM_GRAM_ONLY_SECTORS
    // -- this job values the probes whose rank in the cost order is k1, k2, ... mod n (their rows into the gramrow file),
    // then stops (below): jobs on several machines value one sector's probes between them; their gramrow files, merged
    // (whole checked records), are read back by the run that finishes the sector. A first prime's phase 0 only.
    static const std::vector<char> slice_keep = []() {
      std::vector<char> keep;
      const char* v = std::getenv("MQM_GRAM_PROBE_SLICE");
      if (!v || !std::getenv("MQM_GRAM_SECTOR_JOB") || !std::getenv("MQM_GRAM_ONLY_SECTORS")) return keep;
      const std::string sv(v);
      const std::size_t slash = sv.find('/');
      if (slash == std::string::npos) throw std::runtime_error("MQM_GRAM_PROBE_SLICE: k1,k2,.../n");
      const std::size_t n = std::stoul(sv.substr(slash + 1));
      if (n < 1) throw std::runtime_error("MQM_GRAM_PROBE_SLICE: n >= 1");
      keep.assign(n, 0);
      for (std::size_t p = 0; p < slash;) {
        std::size_t c = sv.find(',', p);
        if (c == std::string::npos || c > slash) c = slash;
        const std::size_t k = std::stoul(sv.substr(p, c - p));
        if (k >= n) throw std::runtime_error("MQM_GRAM_PROBE_SLICE: k < n");
        keep[k] = 1;
        p = c + 1;
      }
      std::fprintf(stderr, "gram: MQM_GRAM_PROBE_SLICE %s: the probes of cost rank k mod n listed only, then stop\n", v);
      return keep;
    }();
    const bool sliced = !slice_keep.empty() && eval_phase == 0 && probe_on.empty();
    // the probes switched on (all, or a confirmation's subset), costliest first; those read back skipped
    const auto run_eval = [&]() {
      read_rows();
      std::vector<std::size_t> on;
      for (std::size_t i = 0; i < order.size(); ++i) {
        const std::size_t q = order[i];
        if ((probe_on.empty() || probe_on[q]) && !have[q] && (!sliced || slice_keep[i % slice_keep.size()])) on.push_back(q);
      }
      const std::size_t non = on.size();
      rows_valued += non;
      if (!non) return;
      static const bool split_chunks = !(std::getenv("MQM_GRAM_SPLIT_CHUNKS") && std::string(std::getenv("MQM_GRAM_SPLIT_CHUNKS")) == "0");  // (n37)
      // 2026-12-02, build n39: a probe cut in `per` items = J ranges of its tasks x R classes of its
      // splits (J = MQM_GRAM_TASK_RANGES, default 1, at most per; R = ceil(per / J)). An item values, for the split
      // tasks of its range, the splits of its class, and a slice of the range's grid tasks. What a split shares among
      // its tasks is then made J times per probe whatever the threads (chunks of tasks alone: per times -- SU(4) L11
      // X:8, 48 probes: 11 chunks a probe on 64 threads and 22 on 128, 472 s and 508 s), and the classes even out a
      // probe's heavy tasks (the 128-thread profile of n36: X:8's last chunks ran 54 s on 1-2 threads). An item's
      // memory is that of J = 1 / per of the tasks ... of a split of its range: J > 1 bounds it.
      static const std::size_t task_ranges = std::getenv("MQM_GRAM_TASK_RANGES") ? std::max<std::size_t>(1, std::strtoull(std::getenv("MQM_GRAM_TASK_RANGES"), nullptr, 10)) : 1;
      struct EvalItem {
        std::size_t key, g0, g1, x0, x1, sc, snc;  // key: the caller's (a probe, or its index)
      };
      // a probe's splits, as eval_probe numbers them over the whole task range (0: no split task, or a repeated fermion
      // component): per signature with tasks, the ways to take the bra's letters from q's distinct components
      const auto splits_of = [&](std::size_t qi) -> std::size_t {
        if (sigs.empty()) return 0;
        const Monomial& qm = qs[qi];
        const std::size_t NLt = plan.letters.size();
        std::vector<std::vector<int>> qc(NLt);
        for (std::size_t l = 0; l < NLt; ++l) {
          if (l >= qm.comps.size()) continue;
          const auto& c = qm.comps[l];
          for (std::size_t k = 0; k < c.size(); ++k) {
            if (k && c[k] == c[k - 1]) {
              if (plan.letters[l].fermion) return 0;
              ++qc[l].back();
            } else {
              qc[l].push_back(1);
            }
          }
        }
        std::size_t total = 0;
        for (const SplitSig& S : sigs) {
          if (S.xs.empty()) continue;
          std::vector<int> need(NLt, 0);
          for (int p2 : S.bra) ++need[static_cast<std::size_t>(lay.positions[static_cast<std::size_t>(p2)].letter)];
          std::size_t ways = 1;
          for (std::size_t l = 0; l < NLt && ways; ++l) {
            std::vector<std::size_t> w(static_cast<std::size_t>(need[l]) + 1, 0);
            w[0] = 1;
            for (const int c : qc[l]) {
              std::vector<std::size_t> w2(w.size(), 0);
              for (std::size_t a2 = 0; a2 < w.size(); ++a2)
                if (w[a2])
                  for (std::size_t t2 = 0; t2 <= static_cast<std::size_t>(c) && a2 + t2 < w.size(); ++t2) w2[a2 + t2] += w[a2];
              w = std::move(w2);
            }
            ways *= w.back();
          }
          total += ways;
        }
        return total;
      };
      const auto cut_probe = [&](std::size_t key, std::size_t q, std::size_t per, std::vector<EvalItem>& items) {
        per = std::max<std::size_t>(1, std::min(per, T));
        // classes: at most the probe's splits (a probe of few letters has few: X:2's one probe, 3); ranges: the rest
        std::size_t J = per, R = 1;
        if (split_chunks && per > 1) {
          R = std::min(per, std::max<std::size_t>(1, splits_of(q)));
          J = std::max(std::min(per, task_ranges), (per + R - 1) / R);
          R = (per + J - 1) / J;
        }
        const std::size_t jchunk = (T + J - 1) / J;
        for (std::size_t x = 0; x < T; x += jchunk) {
          const std::size_t xe = std::min(T, x + jchunk);
          const std::size_t gchunk = (xe - x + R - 1) / R;
          for (std::size_t r = 0; r < R; ++r) {
            const std::size_t ga = std::min(xe, x + r * gchunk), gb = std::min(xe, ga + gchunk);
            items.push_back(EvalItem{key, ga, gb, x, xe, r, R});
          }
        }
      };
      // 2026-12-02, build n33: MQM_GRAM_COOP -- a probe is valued by the process that claims it. The
      // claims of a sector's pass are records (probe, process) appended to one log file; the first record of a probe
      // decides (appends are atomic and ordered: each process reads the log up to its own record). The rows of the
      // probes claimed elsewhere are read from the row file when they are there (below). So a process that joins a
      // sector another one is valuing (the sector loop above) takes the probes not started yet, and every thread of
      // every process keeps a probe of its own. Past MQM_GRAM_COOP_WAIT the missing rows are valued here.
      struct ClaimLog {
        int fd = -1;
        std::size_t seen = 0;
        std::vector<std::uint64_t> owner;
        std::mutex m;
        ~ClaimLog() {
          if (fd >= 0) ::close(fd);
        }
      } claims;
      static const std::uint64_t coop_id = [] {
        std::uint64_t h = 1469598103934665603ull ^ static_cast<std::uint64_t>(::getpid());
        char host[256] = {0};
        if (::gethostname(host, sizeof host - 1) == 0)
          for (const char* c = host; *c; ++c) h = (h ^ static_cast<unsigned char>(*c)) * 1099511628211ull;
        h = (h ^ static_cast<std::uint64_t>(std::chrono::steady_clock::now().time_since_epoch().count())) * 1099511628211ull;
        return h ? h : 1;
      }();
      if (coop_rows) {
        claims.owner.assign(nq, 0);
        const std::string cpath = cache_dir + "/gramrowc_" + spath.substr(spath.size() - 20, 16) + "_" + std::to_string(eval_phase) + "." + coop;
        claims.fd = ::open(cpath.c_str(), O_CREAT | O_RDWR | O_APPEND, 0644);
      }
      std::atomic<std::size_t> coop_others{0};
      const auto claim = [&](std::size_t q) -> bool {  // true: this process values probe q
        if (claims.fd < 0) return true;
        const std::lock_guard<std::mutex> hold(claims.m);
        const auto refresh = [&]() {
          std::uint64_t r2[2];
          while (::pread(claims.fd, r2, 16, static_cast<off_t>(claims.seen)) == 16) {
            claims.seen += 16;
            if (r2[0] < nq && !claims.owner[r2[0]]) claims.owner[r2[0]] = r2[1];
          }
        };
        refresh();
        if (!claims.owner[q]) {
          const std::uint64_t r2[2] = {static_cast<std::uint64_t>(q), coop_id};
          if (::write(claims.fd, r2, 16) != 16) return true;
          refresh();
        }
        const bool mine = claims.owner[q] == coop_id;
        if (!mine) ++coop_others;
        return mine;
      };
      // the rows of the probes claimed elsewhere, once they are in the row file
      const auto await_rows = [&]() {
        if (!coop_rows || coop_others.load() == 0) return;
        const auto tw = std::chrono::steady_clock::now();
        double pause = 0.2;
        for (;;) {
          const auto tr = std::chrono::steady_clock::now();
          read_rows();
          std::vector<std::size_t> missing;
          for (const std::size_t q : on)
            if (!have[q]) missing.push_back(q);
          if (missing.empty()) return;
          if (std::chrono::duration<double>(std::chrono::steady_clock::now() - tw).count() > coop_wait) {
            std::fprintf(stderr, "gram: sector %zu (%s): %zu rows claimed elsewhere not delivered; valued here\n", s, label_of[s].c_str(), missing.size());
            exact::parallel_for(missing.size(), threads, [&](std::size_t k) {
              std::fill(&ev[missing[k] * ne], &ev[missing[k] * ne] + ne, std::uint64_t{0});
              eval_probe(missing[k], 0, T, 0, T, &ev[missing[k] * ne], 0, 1);
              write_row(missing[k]);
            });
            return;
          }
          pause = std::min(5.0, std::max(pause, 4 * std::chrono::duration<double>(std::chrono::steady_clock::now() - tr).count()));
          std::this_thread::sleep_for(std::chrono::duration<double>(pause));
        }
      };
      // a slow sector's progress (past 30 s, every 30 s at most): probes done, the caches' work (a thread cache reset
      // drops what the thread held; a column built and not kept is built again at its next use), the real footprint
      std::atomic<std::size_t> n_done{0};
      std::mutex note_lock;
      auto last_note = tsec0;
      const auto note = [&]() {
        const std::size_t d = ++n_done;
        if (since(tsec0) < 30) return;
        const std::lock_guard<std::mutex> hold(note_lock);
        if (since(last_note) < 30 && d != non) return;
        last_note = std::chrono::steady_clock::now();
        std::size_t built = 0, refused = 0, kept = 0;
        double kb = 0;
        for (const auto& [ck, cc] : coordinates) built += cc->columns_built(), refused += cc->columns_refused(), kept += cc->columns_kept(), kb += cc->space_bytes();
        std::fprintf(stderr, "gram: sector %zu (%s): %zu of %zu probes done (%zu read back), %.0f s; thread cache resets %ld, columns built %zu (%zu not kept, cache %zu entries), weight spaces %.2f GB, id tables %.2f GB a thread (%ld drops); footprint %.1f GB\n",
                     s, label_of[s].c_str(), d + rows_read, non + rows_read, rows_read, since(tsec0), g_tc_resets.load() - tcr0,
                     built - built0, refused - refused0, kept, kb / 1e9, static_cast<double>(g_idtab_peak.load()) / 1e9,
                     g_idtab_drops.load() - idd0, footprint_bytes() / 1e9);
      };
      // 2026-11-28 (su3, e17): MQM_GRAM_INNER_SECTORS=",42," -- those sectors' probes are valued in chunks of their tasks
      // whatever their number (the branch below the next one otherwise takes few probes only): chunks per probe in
      // proportion to its cost estimate (grid tuples), 8 x threads chunks over the probes valued, at least 1 a probe and
      // at most T; the pool hands them out costliest probe first; a probe's row is written as soon as its last chunk is
      // done (a stopped run keeps the probes finished). For a sector whose costliest probes, one thread each, outlast the
      // rest by hours (SU(3) L12 sector 42: 7 probes of ~15 core-h each).
      static const char* inner_sectors = std::getenv("MQM_GRAM_INNER_SECTORS");
      const bool inner_forced = inner_sectors && T >= 2 && threads >= 2 &&
                                std::strstr(inner_sectors, ("," + std::to_string(s) + ",").c_str()) != nullptr;
      if (inner_forced) {
        double csum = 0;
        for (const std::size_t q : on) csum += std::max(1.0, probe_cost[q]);
        const double target = 8.0 * static_cast<double>(threads);
        std::vector<std::tuple<std::size_t, std::size_t, std::size_t, std::size_t>> items;  // (index in on, probe, first task, end)
        std::vector<std::size_t> first_item(non + 1, 0);
        for (std::size_t i = 0; i < non; ++i) {
          const std::size_t q = on[i];
          const double share = std::max(1.0, probe_cost[q]) / csum * target;
          const std::size_t per = std::max<std::size_t>(1, std::min<std::size_t>(T, static_cast<std::size_t>(share) + 1));
          const std::size_t chunk = (T + per - 1) / per;
          first_item[i] = items.size();
          for (std::size_t x = 0; x < T; x += chunk) items.emplace_back(i, q, x, std::min(T, x + chunk));
        }
        first_item[non] = items.size();
        std::fprintf(stderr, "gram: sector %zu (%s): MQM_GRAM_INNER_SECTORS: %zu probes in %zu chunks of %zu tasks (largest probe %zu chunks)\n",
                     s, label_of[s].c_str(), non, items.size(), T, non ? first_item[1] - first_item[0] : 0);
        std::vector<std::vector<std::uint64_t>> part(items.size());
        std::vector<std::atomic<std::size_t>> left(non);
        for (std::size_t i = 0; i < non; ++i) left[i].store(first_item[i + 1] - first_item[i]);
        exact::parallel_for(items.size(), threads, [&](std::size_t k) {
          const auto& [i, q, a0, a1] = items[k];
          part[k].assign(ne, 0);
          eval_probe(q, a0, a1, a0, a1, part[k].data(), 0, 1);
          if (left[i].fetch_sub(1) != 1) return;  // the probe's last chunk sums them all
          std::uint64_t* row = &ev[q * ne];
          for (std::size_t m = first_item[i]; m < first_item[i + 1]; ++m) {
            for (std::size_t e = 0; e < ne; ++e) row[e] = f.add(row[e], part[m][e]);
            std::vector<std::uint64_t>().swap(part[m]);
          }
          write_row(q);
          note();
        });
      } else if (non >= 2 * static_cast<std::size_t>(threads) || T < 2 || threads < 2) {
        static const bool probe_times = std::getenv("MQM_GRAM_PROBE_TIMES") != nullptr;  // diagnosis: each probe's wall time
        std::vector<double> pt(probe_times ? on.size() : 0);
        // 2026-12-02, build n36: a probe above a thread's fair share is valued in chunks of its tasks.
        // One thread a probe bounds the sector by its longest probe whatever the threads: SU(4) L10 X:10, 190 probes,
        // 8,660 thread-seconds, the longest 133 s -- 175 s on 64 threads and 179 s on 128. Here a probe whose cost
        // estimate (grid tuples) is above MQM_GRAM_FAIR_SPLIT (default 1; 0: never) times (the estimates' sum /
        // threads) takes ceil(cost / that) chunks, the others stay whole (the SU(3) runs' MQM_GRAM_INNER_SECTORS cut every
        // probe in proportion, 611 chunks for 190 probes: chunks of a probe on different threads redo its half
        // vectors, 286 s against 192 s at 64 threads; here only the probes that would outlast the rest are cut, in
        // as few chunks as needed). Under MQM_GRAM_COOP a probe's chunks stay in the process that claims it.
        static const double fair_split = std::getenv("MQM_GRAM_FAIR_SPLIT") ? std::strtod(std::getenv("MQM_GRAM_FAIR_SPLIT"), nullptr) : 1.0;
        std::vector<std::size_t> per(on.size(), 1);
        bool any_split = false;
        if (fair_split > 0 && T >= 2 && threads >= 2) {
          double csum = 0;
          for (const std::size_t q : on) csum += std::max(1.0, probe_cost[q]);
          const double share = fair_split * csum / static_cast<double>(threads);
          for (std::size_t k = 0; k < on.size(); ++k) {
            const double c = std::max(1.0, probe_cost[on[k]]);
            if (c > share) per[k] = std::min<std::size_t>(T, static_cast<std::size_t>(std::ceil(c / share))), any_split = any_split || per[k] > 1;
          }
        }
        if (!any_split) {
        exact::parallel_for(on.size(), threads, [&](std::size_t k) {
          if (coop_rows && !claim(on[k])) return;  // (build n33: another process's probe)
          const auto tk = std::chrono::steady_clock::now();
          eval_probe(on[k], 0, T, 0, T, &ev[on[k] * ne], 0, 1);
          if (probe_times) pt[k] = since(tk);
          write_row(on[k]);
          note();
        });
        } else {
          std::vector<EvalItem> items;  // (build n39: cut_probe) key: the probe's index in on
          std::vector<std::size_t> first_item(on.size() + 1, 0);
          std::size_t cut = 0;
          for (std::size_t k = 0; k < on.size(); ++k) {
            first_item[k] = items.size();
            cut_probe(k, on[k], per[k], items);
            cut += per[k] > 1 ? 1 : 0;
          }
          first_item[on.size()] = items.size();
          std::fprintf(stderr, "gram: sector %zu (%s): %zu of %zu probes above a thread's share, valued in chunks: %zu items (largest probe %zu chunks)\n", s,
                       label_of[s].c_str(), cut, on.size(), items.size(), first_item[1] - first_item[0]);
          std::vector<std::vector<std::uint64_t>> part(items.size());
          std::vector<std::atomic<std::size_t>> left(on.size());
          std::vector<std::atomic<int>> pstate(on.size());  // 0 not decided, 1 this process's, 2 another's
          for (std::size_t k = 0; k < on.size(); ++k) left[k].store(first_item[k + 1] - first_item[k]), pstate[k].store(coop_rows ? 0 : 1);
          exact::parallel_for(items.size(), threads, [&](std::size_t it) {
            const EvalItem& I = items[it];
            const std::size_t k = I.key;
            const std::size_t q = on[k];
            int stq = pstate[k].load();
            if (stq == 0) stq = claim(q) ? 1 : 2, pstate[k].store(stq);
            if (stq != 1) return;
            const auto tk = std::chrono::steady_clock::now();
            if (first_item[k + 1] - first_item[k] == 1) {
              eval_probe(q, 0, T, 0, T, &ev[q * ne], 0, 1);
              if (probe_times) pt[k] = since(tk);
              write_row(q);
              note();
              return;
            }
            part[it].assign(ne, 0);
            eval_probe(q, I.g0, I.g1, I.x0, I.x1, part[it].data(), I.sc, I.snc);
            if (left[k].fetch_sub(1) != 1) return;  // the probe's last chunk sums them all
            std::uint64_t* row = &ev[q * ne];
            for (std::size_t m = first_item[k]; m < first_item[k + 1]; ++m) {
              for (std::size_t e = 0; e < ne; ++e) row[e] = f.add(row[e], part[m][e]);
              std::vector<std::uint64_t>().swap(part[m]);
            }
            write_row(q);
            note();
          });
        }
        await_rows();
        if (probe_times) {
          std::vector<double> sorted = pt;
          std::sort(sorted.rbegin(), sorted.rend());
          double sum = 0;
          for (const double x : pt) sum += x;
          std::fprintf(stderr, "probe times: sector %zu, %zu probes, sum %.3f s, largest", s, on.size(), sum);
          for (std::size_t k = 0; k < sorted.size() && k < 12; ++k) std::fprintf(stderr, " %.3f", sorted[k]);
          std::fprintf(stderr, "\n");
          std::vector<std::size_t> by(on.size());
          for (std::size_t k = 0; k < by.size(); ++k) by[k] = k;
          std::sort(by.begin(), by.end(), [&](std::size_t x, std::size_t y) { return pt[x] > pt[y]; });
          for (std::size_t t = 0; t < by.size() && t < 6; ++t) {  // the costliest probes' shapes: per letter, its components' multiplicities
            const Monomial& qm = qs[on[by[t]]];
            std::string sh;
            for (std::size_t l = 0; l < qm.comps.size(); ++l) {
              if (qm.comps[l].empty()) continue;
              sh += " L" + std::to_string(l) + ":";
              for (std::size_t i = 0; i < qm.comps[l].size();) {
                std::size_t j = i;
                while (j < qm.comps[l].size() && qm.comps[l][j] == qm.comps[l][i]) ++j;
                sh += std::to_string(j - i);
                i = j;
              }
            }
            std::fprintf(stderr, "  probe %zu: %.3f s, multiplicities%s\n", on[by[t]], pt[by[t]], sh.c_str());
          }
        }
      } else {
        // (build n39) MQM_GRAM_ITEMS_PER_THREAD (default 8): the items over the sector's probes, per thread
        static const std::size_t items_per_thread = std::getenv("MQM_GRAM_ITEMS_PER_THREAD") ? std::max<std::size_t>(1, std::strtoull(std::getenv("MQM_GRAM_ITEMS_PER_THREAD"), nullptr, 10)) : 8;
        const std::size_t per = std::min<std::size_t>(T, (items_per_thread * static_cast<std::size_t>(threads) + non - 1) / non);
        std::vector<EvalItem> items;  // (build n39: cut_probe) key: the probe
        for (const std::size_t q : on) cut_probe(q, q, per, items);
        if (std::getenv("MQM_PROGRESS") && !items.empty()) {
          std::size_t n1 = 0;  // the first probe's items and its classes
          while (n1 < items.size() && items[n1].key == items[0].key) ++n1;
          std::fprintf(stderr, "gram: sector %zu (%s): %zu probes in %zu items (the first probe: %zu items = %zu task ranges x %zu split classes; its splits %zu)\n", s,
                       label_of[s].c_str(), non, items.size(), n1, n1 / std::max<std::size_t>(1, items[0].snc), items[0].snc, splits_of(items[0].key));
        }
        // (build n33: a chunk's sums allocated when it is valued; under MQM_GRAM_COOP a probe's chunks only in the
        // process that claims the probe, decided when its first chunk comes up)
        // (build n39: a probe's row summed and its chunks' rows freed when its last item is done -- every item's row
        // stayed to the sector's end before: items x entries x 8 bytes)
        std::vector<std::vector<std::uint64_t>> part(items.size());
        std::vector<std::atomic<int>> pstate(nq);  // 0 not decided, 1 this process's, 2 another's
        for (auto& x : pstate) x.store(coop_rows ? 0 : 1);
        std::vector<std::size_t> first_of(nq, 0), count_of(nq, 0);
        for (std::size_t k = 0; k < items.size(); ++k) {
          if (!count_of[items[k].key]) first_of[items[k].key] = k;
          ++count_of[items[k].key];
        }
        std::vector<std::atomic<std::size_t>> left(nq);
        for (std::size_t q = 0; q < nq; ++q) left[q].store(count_of[q]);
        // (build n44) MQM_GRAM_PROBE_TIMES: each item's wall time and when it ended (the sector's tail: which items)
        static const bool item_times = std::getenv("MQM_GRAM_PROBE_TIMES") != nullptr;
        std::vector<double> it_s(item_times ? items.size() : 0), it_end(item_times ? items.size() : 0);
        const auto t_items = std::chrono::steady_clock::now();
        exact::parallel_for(items.size(), threads, [&](std::size_t k) {
          const EvalItem& I = items[k];
          const std::size_t q = I.key;
          int st = pstate[q].load();
          if (st == 0) st = claim(q) ? 1 : 2, pstate[q].store(st);  // (claim: the same answer to every thread)
          if (st != 1) return;
          part[k].assign(ne, 0);
          const auto tk = std::chrono::steady_clock::now();
          eval_probe(q, I.g0, I.g1, I.x0, I.x1, part[k].data(), I.sc, I.snc);
          if (item_times) it_s[k] = since(tk), it_end[k] = since(t_items);
          if (left[q].fetch_sub(1) != 1) return;  // the probe's last item sums them all
          std::uint64_t* row = &ev[q * ne];
          for (std::size_t m = first_of[q]; m < first_of[q] + count_of[q]; ++m) {
            for (std::size_t e = 0; e < ne; ++e) row[e] = f.add(row[e], part[m][e]);
            std::vector<std::uint64_t>().swap(part[m]);
          }
        });
        if (item_times && !items.empty()) {
          const double wall = since(t_items);
          double sum = 0;
          for (const double x : it_s) sum += x;
          std::vector<std::size_t> by(items.size());
          for (std::size_t k = 0; k < by.size(); ++k) by[k] = k;
          std::sort(by.begin(), by.end(), [&](std::size_t x, std::size_t y) { return it_s[x] > it_s[y]; });
          std::fprintf(stderr, "item times: sector %zu (%s), %zu items on %d threads: wall %.1f s, sum %.0f thread-s (%.1f threads busy on average; sum / threads %.1f s); the longest:", s,
                       label_of[s].c_str(), items.size(), threads, wall, sum, wall > 0 ? sum / wall : 0.0, sum / std::max(1, threads));
          for (std::size_t t = 0; t < by.size() && t < 10; ++t)
            std::fprintf(stderr, " %.1f s (probe %zu, class %zu of %zu, ended %.0f s)", it_s[by[t]], items[by[t]].key, items[by[t]].sc, items[by[t]].snc, it_end[by[t]]);
          // how many items were in work over time: the wall in tenths
          std::fprintf(stderr, "; items in work by tenth of the wall:");
          for (int d = 0; d < 10; ++d) {
            const double tm = wall * (d + 0.5) / 10;
            std::size_t n = 0;
            for (std::size_t k = 0; k < items.size(); ++k) n += (it_end[k] - it_s[k] <= tm && tm < it_end[k]) ? 1 : 0;
            std::fprintf(stderr, " %zu", n);
          }
          std::fprintf(stderr, "\n");
        }
        for (const std::size_t q : on)
          if (pstate[q].load() == 1) write_row(q), note();
        await_rows();
      }
    };
    run_eval();
    if (sliced) {  // MQM_GRAM_PROBE_SLICE (above): this slice's rows are in the gramrow file (flushed a row at a time)
      std::fprintf(stderr, "gram: sector %zu (%s): MQM_GRAM_PROBE_SLICE: %zu rows valued, %zu read back, %.0f s; stopping\n", s,
                   label_of[s].c_str(), rows_valued, rows_read, since(tsec0));
      std::exit(0);
    }
    if (subset) {
      if (std::getenv("MQM_GRAM_SUBSET_STATS")) {
        std::size_t on = 0, open_keys = 0, kept_cols = 0;
        for (const char o : probe_on) on += o ? 1 : 0;
        std::vector<char> ko(conv_nk, 0);
        for (std::size_t col = 0; col < ne; ++col) {
          kept_cols += cand_c[col].empty() ? 0 : 1;
          for (std::size_t q = 0; q < cand_open[col].size(); ++q) ko[q] = ko[q] || cand_open[col][q];
        }
        for (const char o : ko) open_keys += o ? 1 : 0;
        std::fprintf(stderr, "  subset: sector %zu (%s): %zu of %zu probes valued, %zu of %zu keys open (%zu solved), %zu of %zu entries kept, %.3f s\n", s,
                     twist_only ? "rows' dual" : "dense", on, nq, open_keys, conv_nk, solve_U.size(), kept_cols, ne, since(tp));
      }
      // the kept entries' values at the probes valued against their candidates'; a match takes the candidates as this
      // prime's coefficients (written as the conversion would), a mismatch is valued at every probe and converted below
      const auto ph = [&](std::size_t i, std::size_t col) {  // probe i's functional (its image added) on column col
        const std::uint64_t v = ev[i * ne + col];
        return wp.image[i] >= 0 ? f.add(v, f.mul(wp.image_sign[i], ev[static_cast<std::size_t>(wp.image[i]) * ne + col])) : v;
      };
      std::vector<char> failed(ne, 0);
      std::size_t nfail = 0, nok = 0;
      // the checks in parallel over the columns (each column's candidates and verdict its own: 1 match, 2 mismatch), the
      // writes after them in column order as before (measured 2026-11-28 SU(3) L12: the second prime's checks of sector 31,
      // 206230 entries x 220 probes x rank 8224, ran over 30 min on one thread of 32)
      std::vector<char> verdict(ne, 0);
      const auto t_check = std::chrono::steady_clock::now();
      exact::parallel_for(ne, threads, [&](std::size_t col) {
        std::vector<std::uint64_t>& c = cand_c[col];
        if (c.empty()) return;
        bool ok = true;
        if (twist_only) {  // an open key's probe value is its coefficient over this prime: read, not compared
          for (std::size_t q = 0; q < c.size(); ++q)
            if (cand_open[col][q]) c[q] = f.mul(S.twist[s][q], ph(q, col));
        } else {
          if (!solve_U.empty()) {  // U's coefficients from J_sel's values less the other keys' part
            std::vector<std::uint64_t> rhs(solve_U.size());
            for (std::size_t t = 0; t < J_sel.size(); ++t) {
              const std::size_t j = J_sel[t];
              std::uint64_t pred = 0;
              for (std::size_t q = 0; q < conv_r; ++q)
                if (!inU[q] && c[q] && Minv[j][q]) pred = f.add(pred, f.mul(Minv[j][q], c[q]));
              rhs[t] = f.sub(ph(j, col), pred);
            }
            for (std::size_t u = 0; u < solve_U.size(); ++u) {
              std::uint64_t v = 0;
              for (std::size_t t = 0; t < J_sel.size(); ++t) v = f.add(v, f.mul(Sinv[u][t], rhs[t]));
              c[solve_U[u]] = v;
            }
          }
          for (const std::size_t j : probe_J) {
            std::uint64_t pred = 0;
            for (std::size_t q = 0; q < conv_r; ++q)
              if (c[q] && Minv[j][q]) pred = f.add(pred, f.mul(Minv[j][q], c[q]));
            if (pred != ph(j, col)) {
              ok = false;
              break;
            }
          }
        }
        verdict[col] = ok ? 1 : 2;
      });
      if (std::getenv("MQM_PROGRESS"))
        std::fprintf(stderr, "gram: sector %zu (%s): the candidates checked at %zu probes, %zu columns, %.1f s\n", s, label_of[s].c_str(), probe_J.size(), ne,
                     std::chrono::duration<double>(std::chrono::steady_clock::now() - t_check).count());
      for (std::size_t col = 0; col < ne; ++col) {
        if (!verdict[col]) continue;
        if (verdict[col] == 2) {
          failed[col] = 1, ++nfail;
          continue;
        }
        std::vector<std::uint64_t>& c = cand_c[col];
        ++nok;
        const auto& [b, pi, e] = entry_keys[col];
        const auto [i, j] = pair_ij[static_cast<std::size_t>(b)][pi];
        const auto [ra, rb] = gpairs[static_cast<std::size_t>(b)][pi][e];
        const GUnit& ga = gunits[static_cast<std::size_t>(b)][static_cast<std::size_t>(i)][ra];
        const GUnit& gb = gunits[static_cast<std::size_t>(b)][static_cast<std::size_t>(j)][rb];
        GramValues::Sector& sec = out[static_cast<std::size_t>(b)].sectors[static_cast<std::size_t>(ga.sector)];
        const std::uint64_t sc = f.mul(ga.scale_conj, gb.scale);
        auto& kv = sec.pairs[pi].entries[static_cast<std::size_t>(ga.row) * static_cast<std::size_t>(sec.rows[static_cast<std::size_t>(j)]) + static_cast<std::size_t>(gb.row)];
        const std::size_t log_at = sec_log.size();
        if (!spath.empty()) sec_log.insert(sec_log.end(), {static_cast<std::uint64_t>(b), pi, e, 0});
        for (std::size_t q = 0; q < c.size(); ++q)
          if (c[q]) {
            const std::uint64_t v = f.mul(sc, c[q]);
            if (!coop_helper) kv.emplace_back(S.offset[s] + static_cast<std::int64_t>(q), v);  // (a helper: the entry file only)
            if (!spath.empty()) sec_log.push_back(q), sec_log.push_back(v), ++sec_log[log_at + 3];
          }
        if (!spath.empty() && sec_log[log_at + 3] == 0) sec_log.resize(log_at);  // nothing landed
      }
      st.confirmed_entries += static_cast<std::int64_t>(nok), st.reevaluated_entries += static_cast<std::int64_t>(nfail);
      conv_col.assign(ne, 0);
      if (nfail) {  // the mismatches at every probe
        for (std::size_t x = 0; x < ts.size(); ++x)
          for (std::size_t e = 0; e < keep[x].size(); ++e) keep[x][e] = failed[eid[x][e]];
        probe_on.clear();
        std::fill(ev.begin(), ev.end(), 0);
        eval_phase = 1;  // the failed entries only: rows of their own
        run_eval();
        conv_col = failed;
      }
    }
    st.seconds_probes += since(tp);
    if (std::getenv("MQM_GRAM_POINT_STATS"))
      std::fprintf(stderr, "  sector %zu (%s, ratio %.1f): %zu probes, %zu tasks, %.3f s; %lld half vectors, %lld factor values, %lld combines\n", s,
                   rows_probes ? "rows'" : weighty ? "weight" : "real", max_ratio, nq, ts.size(), since(tp), static_cast<long long>(st.half_vectors - half0),
                   static_cast<long long>(st.factor_values - fv0), static_cast<long long>(st.combines - comb0));
    if (std::getenv("MQM_GRAM_SPLIT_STATS") && !sigs.empty()) {
      std::size_t split_tasks = 0;
      for (const auto& S2 : sigs) split_tasks += S2.xs.size();
      std::fprintf(stderr, "  split: sector %zu, factor a %d (%s n=%d)%s, %zu of %zu tasks in %zu signatures; %lld splits, sum U1 U2 %lld, arrangements %lld, split x tasks %lld; thread s: arrange %.2f, b sums %.2f, coordinates %.2f, inner %.2f, pairs %.2f of %.2f (kg %.2f)\n", s, a,
                   plan.factors[static_cast<std::size_t>(a)].name.c_str(), plan.factors[static_cast<std::size_t>(a)].n, apat ? " patterns" : kNoText, split_tasks, ts.size(), sigs.size(),
                   static_cast<long long>(sp_stats[0]), static_cast<long long>(sp_stats[1]), static_cast<long long>(sp_stats[2]), static_cast<long long>(sp_stats[3]), sp_time[0], sp_time[1], sp_time[2], sp_time[3], sp_time[4], sp_time[5], sp_kg);
      std::fprintf(stderr, "  kg tables: %ld built, %ld entries, %ld distinct codes; memo misses %ld, shared misses %ld, memo clears %ld (all sectors so far)\n", g_kg_tables.load(), g_kg_elems.load(), g_kg_codes.load(), g_kg_memo_miss.load(), g_kg_shared_miss.load(), g_kg_clears.load());
    }
    st.probes += static_cast<std::int64_t>(qs.size());
    if (std::getenv("MQM_GRAM_UNIT_TEST") && weighty && !rows_probes) {
      // TEMP (MQM_GRAM_UNIT_TEST above): the products' values at the candidates, ranked (their pivots the cheapest
      // independent candidates); the conversion skipped, this sector's entries left empty
      const std::size_t nq2 = qs.size();
      const int rr = S.bases[s]->rank();
      std::vector<std::vector<std::uint64_t>> basis;
      std::vector<std::size_t> piv;
      for (std::size_t col = 0; col < ne && static_cast<int>(basis.size()) < rr; ++col) {
        std::vector<std::uint64_t> v(nq2, 0);
        bool any = false;
        for (std::size_t i = 0; i < nq2; ++i) v[i] = ev[i * ne + col], any = any || v[i] != 0;
        if (!any) continue;
        for (std::size_t b2 = 0; b2 < basis.size(); ++b2) {
          const std::uint64_t c = v[piv[b2]];
          if (c)
            for (std::size_t i = 0; i < nq2; ++i)
              if (basis[b2][i]) v[i] = f.sub(v[i], f.mul(c, basis[b2][i]));
        }
        std::size_t p = nq2;
        for (std::size_t i = 0; i < nq2 && p == nq2; ++i)
          if (v[i]) p = i;
        if (p == nq2) continue;
        const std::uint64_t iv = f.inv(v[p]);
        for (auto& x : v) x = f.mul(x, iv);
        basis.push_back(std::move(v)), piv.push_back(p);
      }
      std::fprintf(stderr, "unit test: sector %s: rank %zu of %d at %zu candidates, %zu entries, %.3f s since its probes began\n",
                   label_of[s].c_str(), basis.size(), rr, nq2, ne, since(tw0));
      continue;
    }
    // key coordinates: the entries' values (tasks summed in ev), read as the rows (dual twist or members, then the reduction)
    const auto tc = std::chrono::steady_clock::now();
    // per entry its functionals phi (C-even under the twisted symmetry), then all entries at once: member coordinates
    // xi = E^-1 phi, and for a dual sector the rows' coordinates twist x (E_rows xi): one product (M Phi) per sector
    const std::size_t r = conv_r;
    const std::size_t nk = conv_nk;
    // the columns converted: every one, or at a later prime's confirmation those valued in full (all of them were
    // converted before: measured 2026-10-08 SU(3) L10, 1.5 s of the second prime with every entry confirmed)
    std::vector<std::size_t> cols;
    for (std::size_t col = 0; col < ne; ++col)
      if (conv_col.empty() || conv_col[col]) cols.push_back(col);
    const std::size_t nc = cols.size();
    if (nc && lazy_mc && Mc.empty()) dual_mc();  // entries valued in full: every functional's row after all
    if (nc && nk && r) {
      nmod_mat_t Mm, Ph, Ck;
      nmod_mat_init(Mm, static_cast<slong>(twist_only ? 0 : nk), static_cast<slong>(r), f.p);
      nmod_mat_init(Ph, static_cast<slong>(r), static_cast<slong>(nc), f.p);
      nmod_mat_init(Ck, static_cast<slong>(nk), static_cast<slong>(nc), f.p);
      for (std::size_t q = 0; q < (twist_only ? 0 : nk); ++q)
        for (std::size_t i = 0; i < r; ++i) nmod_mat_entry(Mm, static_cast<slong>(q), static_cast<slong>(i)) = Mc[q][i];
      // 2026-12-02, build n39: the conversion's loops over rows and columns on the pool (the products
      // were threaded, these were not: the probes' functionals into Ph row by row, and per column its coordinates
      // reduced and scaled; the writes into the entries and the sector's log stay in column order, batch by batch).
      // MQM_GRAM_TAIL_SERIAL=1: on the caller.
      const int conv_threads = std::getenv("MQM_GRAM_TAIL_SERIAL") ? 1 : std::max(1, threads);
      exact::parallel_for(r, conv_threads, [&](std::size_t i) {
        const std::uint64_t* row = &ev[i * ne];
        const std::uint64_t* img = wp.image[i] >= 0 ? &ev[static_cast<std::size_t>(wp.image[i]) * ne] : nullptr;
        // an image not valued (certified parities): (1 + sg^2 / c) times the probe value
        const bool certified = img && !valued.empty() && !valued[static_cast<std::size_t>(wp.image[i])];
        const std::uint64_t sg2 = img ? f.mul(wp.image_sign[i], wp.image_sign[i]) : 0;
        for (std::size_t t = 0; t < nc; ++t) {
          const std::size_t col = cols[t];
          nmod_mat_entry(Ph, static_cast<slong>(i), static_cast<slong>(t)) =
              certified ? f.mul(row[col], f.add(1, f.mul(sg2, cinv[col]))) : img ? f.add(row[col], f.mul(wp.image_sign[i], img[col])) : row[col];
        }
      });
      if (twist_only) {
        exact::parallel_for(r, conv_threads, [&](std::size_t q) {
          for (std::size_t t = 0; t < nc; ++t)
            nmod_mat_entry(Ck, static_cast<slong>(q), static_cast<slong>(t)) = f.mul(S.twist[s][q], nmod_mat_entry(Ph, static_cast<slong>(q), static_cast<slong>(t)));
        });
      } else {
        nmod_mat_mul(Ck, Mm, Ph);
      }
      constexpr std::size_t kConvBatch = std::size_t{1} << 15;
      std::vector<std::vector<std::pair<std::uint64_t, std::uint64_t>>> landed_b;  // per column of the batch: (key coordinate, scaled value), nonzero
      for (std::size_t t0 = 0; t0 < nc; t0 += kConvBatch) {
        const std::size_t t1 = std::min(nc, t0 + kConvBatch);
        landed_b.assign(t1 - t0, {});
        exact::parallel_for(t1 - t0, conv_threads, [&](std::size_t u) {
          const std::size_t t = t0 + u;
          const std::size_t col = cols[t];
          const auto& [b, pi, e] = entry_keys[col];
          std::vector<std::uint64_t> c(nk);
          for (std::size_t q = 0; q < nk; ++q) c[q] = nmod_mat_entry(Ck, static_cast<slong>(q), static_cast<slong>(t));
          if (!S.reduce[s].empty()) {
            const auto& U = S.reduce[s];
            std::vector<std::uint64_t> red(static_cast<std::size_t>(S.reduced[s]), 0);
            for (std::size_t k = 0; k < U.size(); ++k)
              for (std::size_t q = 0; q < red.size(); ++q)
                if (U[k][q] && c[k]) red[q] = f.add(red[q], f.mul(U[k][q], c[k]));
            c = std::move(red);
          }
          // scaled by conj(c_a) c_b
          const auto [i, j] = pair_ij[static_cast<std::size_t>(b)][pi];
          const auto [r, s2] = gpairs[static_cast<std::size_t>(b)][pi][e];
          const GUnit& ga = gunits[static_cast<std::size_t>(b)][static_cast<std::size_t>(i)][r];
          const GUnit& gb = gunits[static_cast<std::size_t>(b)][static_cast<std::size_t>(j)][s2];
          const std::uint64_t sc = f.mul(ga.scale_conj, gb.scale);
          auto& lv = landed_b[u];
          for (std::size_t q = 0; q < c.size(); ++q)
            if (c[q]) lv.emplace_back(q, f.mul(sc, c[q]));
        });
        for (std::size_t u = 0; u < t1 - t0; ++u) {
          const std::size_t col = cols[t0 + u];
          const auto& [b, pi, e] = entry_keys[col];
          // into the Gram unit pair's sector
          const auto [i, j] = pair_ij[static_cast<std::size_t>(b)][pi];
          const auto [r, s2] = gpairs[static_cast<std::size_t>(b)][pi][e];
          const GUnit& ga = gunits[static_cast<std::size_t>(b)][static_cast<std::size_t>(i)][r];
          const GUnit& gb = gunits[static_cast<std::size_t>(b)][static_cast<std::size_t>(j)][s2];
          GramValues::Sector& sec = out[static_cast<std::size_t>(b)].sectors[static_cast<std::size_t>(ga.sector)];
          auto& kv = sec.pairs[pi].entries[static_cast<std::size_t>(ga.row) * static_cast<std::size_t>(sec.rows[static_cast<std::size_t>(j)]) + static_cast<std::size_t>(gb.row)];
          const std::size_t log_at = sec_log.size();
          if (!spath.empty()) sec_log.insert(sec_log.end(), {static_cast<std::uint64_t>(b), pi, e, 0});
          if (!coop_helper) kv.reserve(kv.size() + landed_b[u].size());
          for (const auto& [q, v] : landed_b[u]) {
            if (!coop_helper) kv.emplace_back(S.offset[s] + static_cast<std::int64_t>(q), v);  // (a helper: the entry file only)
            if (!spath.empty()) sec_log.push_back(q), sec_log.push_back(v), ++sec_log[log_at + 3];
          }
          if (!spath.empty() && sec_log[log_at + 3] == 0) sec_log.resize(log_at);  // nothing landed
        }
      }
      nmod_mat_clear(Ck), nmod_mat_clear(Ph), nmod_mat_clear(Mm);
    }
    st.seconds_coords += since(tc);
    if (!spath.empty()) {  // this sector into the sector cache (whole or not at all)
      std::size_t nadd = 0;
      for (std::size_t at = 0; at < sec_log.size(); at += 4 + 2 * sec_log[at + 3]) ++nadd;
      std::string o = "MQMGSEC1";
      cache_put(o, rows_probes ? 1 : 0);
      const std::string pb = encode_probes(wp, weighty);
      cache_put(o, pb.size());
      o += pb;
      cache_put(o, nadd);
      o.reserve(o.size() + 8 * sec_log.size());
      for (const std::uint64_t x : sec_log) cache_put(o, x);
      {
        std::ofstream fo(spath + tmp_ext, std::ios::binary);
        fo.write(o.data(), static_cast<std::streamsize>(o.size()));
      }
      std::rename((spath + tmp_ext).c_str(), spath.c_str());
      if (!coop_claim.empty()) std::remove(coop_claim.c_str());  // (MQM_GRAM_COOP: the entry is there for the others)
      // the entry holds the sector: its probe rows go (MQM_GRAM_KEEP_ROWS keeps them, a check of reading them back)
      rfile.reset();
      std::error_code ec;
      if (!std::getenv("MQM_GRAM_KEEP_ROWS") && !coop_rows) std::filesystem::remove(rpath, ec);  // (MQM_GRAM_COOP: a process that joined may still read them)
    }
    {
      std::size_t built = 0, refused = 0;
      double kb = 0;
      for (const auto& [ck, cc] : coordinates) built += cc->columns_built(), refused += cc->columns_refused(), kb += cc->space_bytes();
      std::fprintf(stderr, "gram: sector %zu (%s) valued: %zu probes (%zu rows valued, %zu read back), %zu entries, %.1f s; thread cache resets %ld, columns built %zu (%zu not kept), weight spaces %.2f GB, id tables %.2f GB a thread (%ld drops); footprint %.1f GB\n",
                   s, label_of[s].c_str(), nq, rows_valued, rows_read, ne, since(tsec0), g_tc_resets.load() - tcr0, built - built0,
                   refused - refused0, kb / 1e9, static_cast<double>(g_idtab_peak.load()) / 1e9, g_idtab_drops.load() - idd0,
                   footprint_bytes() / 1e9);
      if (split_mem && sm_splits)
        std::fprintf(stderr, "gram: sector %zu (%s) split memory: %lld splits; the largest split %.3f GB = b sums %.3f + dense %.3f + csr %.3f + kg %.3f + inner tables at their peak %.3f (all its inner tables %.3f); largest of each: b sums %.3f, dense %.3f, csr %.3f, kg %.3f, inner peak %.3f, inner made %.3f GB\n",
                     s, label_of[s].c_str(), static_cast<long long>(sm_splits), sm_top[0] / 1e9, sm_top[1] / 1e9, sm_top[2] / 1e9, sm_top[3] / 1e9, sm_top[4] / 1e9, sm_top[5] / 1e9,
                     sm_top[6] / 1e9, sm_max[1] / 1e9, sm_max[2] / 1e9, sm_max[3] / 1e9, sm_max[4] / 1e9, sm_max[5] / 1e9, sm_max[6] / 1e9);
    }
  }
  heap_release("after the sectors, last", sector_order.empty() ? 0 : sector_order.back(), threads);
  if (sectors_resumed) std::fprintf(stderr, "gram: %zu landed sectors read from the sector cache\n", sectors_resumed);
  if (sector_job) {  // MQM_GRAM_SECTOR_JOB (above): the listed sectors are in the sector cache
    std::fprintf(stderr, "gram: MQM_GRAM_SECTOR_JOB: sectors %s valued at the first prime and cached; stopping\n", only_sectors);
    std::exit(0);
  }
  if (later_job) {  // MQM_GRAM_LATER_SECTORS (above): the listed sectors are in the sector cache
    std::fprintf(stderr, "gram: MQM_GRAM_LATER_SECTORS: sectors %s valued at prime %d and cached; stopping\n", later_sectors, later_prime);
    std::exit(0);
  }
  if (std::getenv("MQM_GRAM_PROBES_ONLY")) {  // DIAGNOSIS (above): every sector searched, nothing valued
    std::fprintf(stderr, "gram: MQM_GRAM_PROBES_ONLY: every sector's probes searched, nothing valued; stopping\n");
    std::exit(0);
  }
  {
    // 2026-12-02, build n39: the entries' sorts on the pool, in chunks of entries (one thread before:
    // part of 35 s on one core after the first prime's last sector at SU(4) L11). MQM_GRAM_TAIL_SERIAL=1: on the caller.
    std::vector<std::tuple<decltype(&out[0].sectors[0].pairs[0]), std::size_t, std::size_t>> sort_items;
    for (auto& gv : out)
      for (auto& sec : gv.sectors)
        for (auto& p : sec.pairs)
          for (std::size_t e = 0; e < p.entries.size(); e += 256) sort_items.emplace_back(&p, e, std::min(p.entries.size(), e + 256));
    exact::parallel_for(sort_items.size(), std::getenv("MQM_GRAM_TAIL_SERIAL") ? 1 : std::max(1, threads), [&](std::size_t i) {
      const auto& [pp, e0, e1] = sort_items[i];
      for (std::size_t e = e0; e < e1; ++e) std::sort(pp->entries[e].begin(), pp->entries[e].end());
    });
  }
  // the pairs valued here, for the next level (the per-item cache above): whole or not at all -- never under `only`
  // (later primes and the conjugate pass value some landed sectors of a pair) or a diagnostic switch that skips work
  const bool partial = only || coop_helper || std::getenv("MQM_GRAM_ONLY_SECTORS") || std::getenv("MQM_GRAM_ORBITS") || std::getenv("MQM_GRAM_PROBE_COSTS");
  // 2026-12-02, build n28: the pairs' files written in threads (each pair its own file, from data that is
  // only read here). One thread before: measured SU(4) L10 on cluster A (Lustre), 3,096 files, 1.2 GB: 50 s with every
  // core idle after the first prime's last sector (a create, a write, a close and a rename per file). MQM_GRAM_PAIRS_SERIAL=1.
  std::vector<std::pair<std::size_t, std::size_t>> pair_items;
  for (std::size_t b = 0; b < pair_path.size() && !partial; ++b)
    for (std::size_t pi = 0; pi < pair_path[b].size(); ++pi)
      if (!pair_path[b][pi].empty()) pair_items.emplace_back(b, pi);
  exact::parallel_for(pair_items.size(), std::getenv("MQM_GRAM_PAIRS_SERIAL") ? 1 : std::max(1, threads), [&](std::size_t pair_item) {
    {
      const std::size_t b = pair_items[pair_item].first, pi = pair_items[pair_item].second;
      std::map<std::size_t, std::size_t> lid;  // key sector -> its id in this entry
      std::vector<std::size_t> label_of_id;
      std::string body;
      cache_put(body, out[b].sectors.size());
      const std::size_t nc = blocks[b].contents.size();
      std::size_t ii = 0, jj = 0;  // the pair's contents (pair_index inverted)
      for (std::size_t i = 0, k = 0; i < nc; ++i)
        for (std::size_t j = i; j < nc; ++j, ++k)
          if (k == pi) ii = i, jj = j;
      for (const auto& gs : out[b].sectors) {
        cache_put(body, gs.label.size());
        body += gs.label;
        cache_put(body, static_cast<std::uint64_t>(gs.rows[ii])), cache_put(body, static_cast<std::uint64_t>(gs.rows[jj]));
        const auto& entries = gs.pairs[pi].entries;
        cache_put(body, entries.size());
        for (const auto& kv : entries) {
          cache_put(body, kv.size());
          for (const auto& [k, v] : kv) {
            const std::size_t s2 = static_cast<std::size_t>(std::upper_bound(S.offset.begin(), S.offset.end(), k) - S.offset.begin() - 1);
            auto it = lid.find(s2);
            if (it == lid.end()) it = lid.emplace(s2, label_of_id.size()).first, label_of_id.push_back(s2);
            cache_put(body, it->second);
            cache_put(body, static_cast<std::uint64_t>(k - S.offset[s2]));
            cache_put(body, v);
          }
        }
      }
      std::string o = "MQMGPAI2";
      cache_put(o, label_of_id.size());
      for (const std::size_t s2 : label_of_id)
        cache_put(o, label_of[s2].size()), o += label_of[s2], cache_put(o, sector_basis_hash(S, label_of, s2));
      {
        std::ofstream fo(pair_path[b][pi] + tmp_ext, std::ios::binary);
        const std::string all = o + body;
        fo.write(all.data(), static_cast<std::streamsize>(all.size()));
      }
      std::rename((pair_path[b][pi] + tmp_ext).c_str(), pair_path[b][pi].c_str());
    }
  });
  for (const auto& [k, P] : projectors) st.projector_columns += static_cast<std::int64_t>(P->columns_built());
  for (const auto& [k, P] : projectors) st.projector_columns += static_cast<std::int64_t>(P->packed_built());
  for (const auto& [k, C] : coordinates) st.projector_columns += static_cast<std::int64_t>(C->columns_built());
  if (std::getenv("MQM_GRAM_PROJ_STATS"))
    for (const auto& [k, C] : coordinates)
      if (!C->identity())
        std::fprintf(stderr, "coordinates %s: n %.0f, sum n_w^3 %.3g, %zu of %zu weight spaces built (%.3f s), %zu columns (%.0f entries each), %u coordinates\n", k.c_str(), C->monomials(), C->kernel_cube(), C->spaces_built(), C->spaces(), C->seconds_spaces(), C->columns_built(), C->columns_built() ? C->column_entries() / static_cast<double>(C->columns_built()) : 0.0, C->coordinates());
  if (std::getenv("MQM_GRAM_PROJ_STATS"))
    for (const auto& [k, P] : projectors)
      std::fprintf(stderr, "projector %s: %zu steps, %zu irreps, %zu packed columns (%.0f entries each; %zu Casimir), %.3f s\n", k.c_str(), P->steps(), P->irreps(), P->packed_built(), P->packed_built() ? P->column_entries() / static_cast<double>(P->packed_built()) : 0.0, P->krylov_columns(), P->seconds());
  if (std::getenv("MQM_GRAM_PROJ_STATS"))
    for (const auto& [k, P] : projectors)
      if (P->krylov_columns()) std::fprintf(stderr, "  %s: %.0f derivation entries per Casimir column\n", k.c_str(), P->krylov_work() / static_cast<double>(P->krylov_columns()));
  if (std::getenv("MQM_GRAM_PHASES")) std::fprintf(stderr, "open_entries inside half vectors: %.3f s\n", g_walk);
  if (std::getenv("MQM_GRAM_PHASES")) {
    std::fprintf(stderr, "closed values: declined no C %ld, no extremal %ld, real form %ld, C differs %ld, not pure %ld, filtered+open %ld, filtered weight %ld; accepted %ld\n", g_closed_why[0].load(), g_closed_why[1].load(), g_closed_why[2].load(), g_closed_why[3].load(), g_closed_why[4].load(), g_closed_why[5].load(), g_closed_why[6].load(), g_closed_why[7].load());
    std::fprintf(stderr, "landed closed values: declined coordinates %ld, basis %ld, filtered %ld, no form %ld; accepted %ld\n", g_landed[0].load(), g_landed[1].load(), g_landed[2].load(), g_landed[3].load(), g_landed[4].load());
    std::fprintf(stderr, "pattern / orbit values computed: %ld\n", g_pattern_values.load());
  }
  if (std::getenv("MQM_GRAM_PHASES"))
    for (int q = 0; q < 4; ++q)
      std::fprintf(stderr, "vectors with %d contracted pairs: %lld, %lld entries, %.3f s\n", q, static_cast<long long>(g_n_by_k[q]), static_cast<long long>(g_e_by_k[q]), g_by_k[q]);
  if (std::getenv("MQM_GRAM_HALF_STATS")) {  // the factor libraries by their half vectors' time
    std::vector<std::pair<std::int64_t, std::string>> rows;
    for (const auto& [key, L] : libs) rows.emplace_back(L->half_ns.load() + L->ket_ns.load() + L->con_ns.load(), key);
    std::sort(rows.rbegin(), rows.rend());
    for (std::size_t i = 0; i < rows.size() && i < 12; ++i) {
      const FactorLib& L = *libs.at(rows[i].second);
      std::fprintf(stderr, "  contracted (driver): %lld values, %.3f s, %lld driver entries; followers built here %lld\n", static_cast<long long>(L.con_calls.load()), 1e-9 * static_cast<double>(L.con_ns.load()), static_cast<long long>(L.con_drv_entries.load()), static_cast<long long>(L.con_fol.load()));
      std::fprintf(stderr, "half %.3f s (kets %.3f s: %lld, %lld entries): %lld vectors, %lld entries, %zu parts, lib %s\n", 1e-9 * static_cast<double>(rows[i].first),
                   1e-9 * static_cast<double>(L.ket_ns.load()), static_cast<long long>(L.kets.load()), static_cast<long long>(L.ket_entries.load()),
                   static_cast<long long>(L.halves.load()), static_cast<long long>(L.half_entries.load()), L.seeds.size(), rows[i].second.c_str());
    }
  }
  if (stats) *stats = st;
  return out;
}

std::vector<std::pair<std::int64_t, std::uint64_t>> gram_entry_reference(
    const modp::Fp& f, const model::Model& model, const model::ExpandedModel& ex, const Plan& plan, const Casimirs& cas,
    const SectorReading& S, const GramBlock& block, int i, int r, int j, int s) {
  // the bra's and the ket's whole unit networks on the block's augmented layout (every factor's part, original basis),
  // each open monomial pair (alpha, beta) read by monomial_caps on the open letters, weighted by prod_f D_f P_f, and the
  // bra daggered: over the conjugate field, letters to their daggers, the fermion order reversed
  const modp::Fp fc = modp::conjugate(f);
  const std::size_t NL = plan.letters.size();
  const Plan& aug = block.units->aug();
  const UnitBasis& ui = *block.contents[static_cast<std::size_t>(i)];
  const UnitBasis& uj = *block.contents[static_cast<std::size_t>(j)];
  const bool real_form = block.units->real_form();
  // per plan factor with open letters: its projector; the open letters' order on the augmented plan
  std::map<int, std::unique_ptr<OpenProjector>> Ps;
  std::map<int, std::vector<std::size_t>> letters_of;  // plan factor -> open letters (indices into R)
  for (std::size_t l = 0; l < block.R.letters.size(); ++l) letters_of[block.R.letters[l].part.factor].push_back(l);
  for (const auto& [fi, idx] : letters_of) {
    std::vector<OpenLetter> ls;
    for (std::size_t l : idx) ls.push_back(block.R.letters[l]);
    Ps[fi] = std::make_unique<OpenProjector>(f, plan, cas, fi, ls, block.lambda, real_form);
  }
  // every open monomial of R per factor: the projector's support is found from the columns of the units' monomials
  const auto unit_net = [&](const UnitBasis& u, std::size_t idx, const modp::Fp& g, SectorLayout& lay) {
    lay = sector_layout(aug, u.counts);
    std::vector<modp::Tensor> nodes;
    int label = lay.next_label;
    for (std::size_t k = 0; k < u.factors.size(); ++k)
      if (!draw_part(g, aug, lay, u.factors[k], true, u.members[idx][k], label, nodes))
        throw std::logic_error("gram: the generic entry path: a part does not draw");
    return nodes;
  };
  SectorLayout lay_i, lay_j;
  const std::vector<modp::Tensor> bra_nodes = unit_net(ui, static_cast<std::size_t>(r), fc, lay_i);
  const std::vector<modp::Tensor> ket_nodes = unit_net(uj, static_cast<std::size_t>(s), f, lay_j);
  // the bra's and the ket's open monomials with nonzero coefficient: enumerate the open positions (all their components)
  const auto open_support = [&](const std::vector<modp::Tensor>& nodes, const SectorLayout& lay, const modp::Fp& g) {
    // the polynomial in the open letters with the content letters left symbolic is not available here: enumerate every
    // open monomial (small open contents only)
    std::vector<std::vector<std::vector<int>>> per(block.R.letters.size());
    for (std::size_t l = 0; l < block.R.letters.size(); ++l) {
      int d = 1;
      for (int x : letter_dims(aug, static_cast<int>(NL + l))) d *= x;
      std::function<void(std::vector<int>&, int, int)> rec = [&](std::vector<int>& cur, int from, int left) {
        if (!left) {
          per[l].push_back(cur);
          return;
        }
        for (int x = from; x < d; ++x) {
          cur.push_back(x);
          rec(cur, block.R.letters[l].fermion ? x + 1 : x, left - 1);
          cur.pop_back();
        }
      };
      std::vector<int> cur;
      rec(cur, 0, block.R.letters[l].count);
    }
    (void)nodes, (void)lay, (void)g;
    return per;
  };
  const auto per = open_support(bra_nodes, lay_i, fc);
  // all open monomials of R (product over letters)
  std::vector<Open> all{{}};
  for (std::size_t l = 0; l < per.size(); ++l) {
    std::vector<Open> next;
    for (const Open& o : all)
      for (const auto& c : per[l]) {
        Open x = o;
        x.push_back(c);
        next.push_back(std::move(x));
      }
    all = std::move(next);
  }
  // 2026-12-02, build n26: MQM_GRAM_REF_OPEN_LIMIT=n raises the bound (a few entries of a block whose open
  // content is larger: slow, for a check only)
  static const std::size_t ref_limit = std::getenv("MQM_GRAM_REF_OPEN_LIMIT")
                                           ? static_cast<std::size_t>(std::strtoull(std::getenv("MQM_GRAM_REF_OPEN_LIMIT"), nullptr, 10))
                                           : 4096;
  if (all.size() > ref_limit) throw std::invalid_argument("gram: the generic entry path: an open content of more than 4096 monomials");
  // a unit's term at an open monomial: its network with monomial caps on the open letters, as a compiled term on the
  // content's letters (layout order)
  const auto term_at = [&](const std::vector<modp::Tensor>& nodes, const SectorLayout& lay, const UnitBasis& u,
                           const Open& alpha, const modp::Fp& g, bool bra) {
    CompiledTerm t;
    t.coefficient = exact::QI(1);
    std::vector<modp::Tensor> net = nodes;
    int next = lay.next_label;
    for (const auto& nd : net)
      for (int x : nd.labels) next = std::max(next, x + 1);
    Monomial q;
    q.comps.resize(aug.letters.size());
    std::vector<int> open_letters;
    for (std::size_t l = 0; l < alpha.size(); ++l) q.comps[NL + l] = alpha[l], open_letters.push_back(static_cast<int>(NL + l));
    monomial_caps(g, aug, lay, open_letters, q, next, net);
    for (const auto& pos : lay.positions) {
      if (static_cast<std::size_t>(pos.letter) >= NL) continue;
      LetterUse lu;
      const PlanLetter& pl = plan.letters[static_cast<std::size_t>(pos.letter)];
      lu.letter = bra && pl.conjugate >= 0 ? pl.conjugate : pos.letter;
      lu.labels = pos.labels;
      t.letters.push_back(std::move(lu));
    }
    t.nodes = std::move(net);
    t.next_label = next;
    if (bra) {  // dagger signs and the fermion reversal
      int fermions = 0;
      for (std::size_t l = 0; l < NL; ++l) {
        const PlanLetter& pl = plan.letters[l];
        for (int k = 0; k < u.counts[l]; ++k) {
          if (pl.conjugate < 0 && pl.dagger_sign < 0) t.coefficient = -t.coefficient;
          if (pl.fermion) ++fermions;
        }
      }
      if ((fermions * (fermions - 1) / 2) % 2) t.coefficient = -t.coefficient;
    }
    return t;
  };
  std::map<std::int64_t, std::uint64_t> acc;
  for (const Open& alpha : all) {
    // the ket's (P e_beta) side: sum over beta of D_alpha P(alpha, beta) ket_beta, per factor; P = prod_f P_f
    std::map<Open, std::uint64_t> weights;  // beta -> D_alpha P(alpha, beta)
    weights[Open{}] = 1;
    std::size_t at = 0;
    for (const auto& [fi, idx] : letters_of) {
      Open af(alpha.begin() + static_cast<std::ptrdiff_t>(at), alpha.begin() + static_cast<std::ptrdiff_t>(at + idx.size()));
      std::map<Open, std::uint64_t> next;
      // P(alpha_f, beta_f) = (P e_beta)(alpha): scan every beta_f's column (small open contents)
      std::vector<Open> betas{{}};
      for (std::size_t l : idx) {
        std::vector<Open> nb;
        for (const Open& o : betas)
          for (const auto& c : per[l]) {
            Open x = o;
            x.push_back(c);
            nb.push_back(std::move(x));
          }
        betas = std::move(nb);
      }
      for (const Open& bf : betas) {
        std::uint64_t pab = 0;
        for (const auto& [a2, v] : *Ps[fi]->column(bf))
          if (a2 == af) pab = v;
        if (!pab) continue;
        const std::uint64_t w = f.mul(pab, Ps[fi]->weight(af));
        for (const auto& [prev, pw] : weights) {
          Open x = prev;
          x.insert(x.end(), bf.begin(), bf.end());
          next[x] = f.add(next[x], f.mul(pw, w));
        }
      }
      weights = std::move(next);
      at += idx.size();
    }
    if (weights.empty()) continue;
    const CompiledTerm bra = term_at(bra_nodes, lay_i, ui, alpha, fc, true);
    for (const auto& [beta, w] : weights) {
      if (!w) continue;
      CompiledTerm ket = term_at(ket_nodes, lay_j, uj, beta, f, false);
      ket.coefficient = exact::QI(1);
      const std::vector<CompiledTerm> prod = moyal_product(f, model, ex, plan, {bra}, {ket});
      for (const auto& [key, v] : evaluate_terms(f, S, prod)) acc[key] = f.add(acc[key], f.mul(v, w));
    }
  }
  std::vector<std::pair<std::int64_t, std::uint64_t>> out;
  for (const auto& [k, v] : acc)
    if (v) out.emplace_back(k, v);
  (void)cas;
  return out;
}


// ---- exact entries (GramExact): the entries over several primes, each key coefficient reconstructed
namespace {

// A final value in 8 bytes when it is a rational or i times one with numerator in [-2^30, 2^30) and denominator below 2^31
// (every coefficient measured so far is within 30 bits): bit 62 the imaginary flag, bits 31-61 the numerator (31-bit two's
// complement), bits 0-30 the denominator; bit 63 clear (ExactEntry's tags set it).
bool pack_qi(const exact::QI& v, std::uint64_t& out) {
  const bool im = v.re().is_zero() && !v.im().is_zero();
  if (!im && !v.im().is_zero()) return false;
  const exact::Rational& q = im ? v.im() : v.re();
  const fmpz* n = fmpq_numref(q.get());
  const fmpz* d = fmpq_denref(q.get());
  if (!fmpz_fits_si(n) || !fmpz_fits_si(d)) return false;
  const slong ns = fmpz_get_si(n), ds = fmpz_get_si(d);
  if (ns < -(slong{1} << 30) || ns >= (slong{1} << 30) || ds < 1 || ds >= (slong{1} << 31)) return false;
  out = (im ? std::uint64_t{1} << 62 : 0) | ((static_cast<std::uint64_t>(ns) & 0x7fffffffu) << 31) | static_cast<std::uint64_t>(ds);
  return true;
}
exact::QI unpack_qi(std::uint64_t c) {
  std::int64_t ns = static_cast<std::int64_t>((c >> 31) & 0x7fffffffu);
  if (ns & (std::int64_t{1} << 30)) ns -= std::int64_t{1} << 31;
  const exact::Rational q(static_cast<long>(ns), static_cast<long>(c & 0x7fffffffu));
  return ((c >> 62) & 1) ? exact::QI(exact::Rational(0), q) : exact::QI(q);
}

// One entry's coefficients, compact (2026-10-09: a std::map node per coefficient with two
// residue vectors, two Q(i) values and four fingerprints, ~400 bytes each, held 30.2 GB live at SU(2) L14's second prime,
// ~74M coefficients in 188.8M allocations). Keys ascending, each with a code: a final value packed (pack_qi), kBig and an
// index into `big` (a final value that does not pack), or kOpen and an open slot. The open coefficients' slots run in key
// order: residues per prime over f and, in a sector that is not real, over the conjugate field (i -> -f.i), `width` per
// slot (a coefficient absent from a prime's values is 0 there); after a reconstruction, per slot the previous prime's
// candidate fingerprints per track (0: none) and the likeliest candidate (empty before any: no history).
struct ExactEntry {
  static constexpr std::uint64_t kOpen = std::uint64_t{1} << 63, kBig = std::uint64_t{3} << 62, kTags = std::uint64_t{3} << 62;
  std::vector<std::int64_t> keys;
  std::vector<std::uint64_t> code;
  std::vector<exact::QI> big;
  std::vector<std::uint64_t> r, rc;
  std::vector<std::array<std::uint64_t, 4>> prev;
  std::vector<exact::QI> cand;
  std::vector<char> has_cand;
  std::size_t width = 0, open = 0;
  static bool is_open(std::uint64_t c) { return (c & kTags) == kOpen; }
  static std::size_t slot(std::uint64_t c) { return static_cast<std::size_t>(c & 0xffffffffu); }
  exact::QI value(std::size_t j) const {  // a final coefficient's value
    const std::uint64_t c = code[j];
    return (c & kTags) == kBig ? big[static_cast<std::size_t>(c & 0xffffffffu)] : unpack_qi(c);
  }
  void set_final(std::size_t j, const exact::QI& v) {
    std::uint64_t c = 0;
    if (pack_qi(v, c)) code[j] = c;
    else code[j] = kBig | big.size(), big.push_back(v);
  }
  // residues for w primes per open slot (the new ones 0)
  void widen(std::size_t w, bool complex) {
    if (width >= w) return;
    const auto grow = [&](std::vector<std::uint64_t>& v) {
      std::vector<std::uint64_t> n(open * w, 0);
      for (std::size_t s = 0; s < open && width; ++s) std::copy_n(&v[s * width], width, &n[s * w]);
      v = std::move(n);
    };
    grow(r);
    if (complex) grow(rc);
    width = w;
  }
  // a prime's values (over f, or over its conjugate field: conj) into the open coefficients; keys not held yet join as
  // open ones (0 at the earlier primes). Of equal keys in `vals` the last counts (as a map's last write did).
  void absorb(const std::vector<std::pair<std::int64_t, std::uint64_t>>& vals, std::size_t k, bool conj, bool complex) {
    std::vector<std::pair<std::int64_t, std::uint64_t>> fresh;
    for (const auto& [key, v] : vals) {
      const auto it = std::lower_bound(keys.begin(), keys.end(), key);
      if (it != keys.end() && *it == key) {
        const std::uint64_t c = code[static_cast<std::size_t>(it - keys.begin())];
        if (is_open(c)) (conj ? rc : r)[slot(c) * width + k] = v;  // a final coefficient's later residues are not read
      } else {
        fresh.emplace_back(key, v);
      }
    }
    if (fresh.empty()) return;
    std::stable_sort(fresh.begin(), fresh.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    const std::size_t w = std::max(width, k + 1);
    const bool hist = !prev.empty();
    ExactEntry N;
    N.width = w, N.big = std::move(big);
    N.keys.reserve(keys.size() + fresh.size()), N.code.reserve(keys.size() + fresh.size());
    const auto add_slot = [&](const std::uint64_t* rr, const std::uint64_t* rcc, std::size_t from_w) {
      const std::size_t t = N.open++;
      N.code.push_back(kOpen | t);
      N.r.resize((t + 1) * w, 0);
      if (rr) std::copy_n(rr, from_w, &N.r[t * w]);
      if (complex) {
        N.rc.resize((t + 1) * w, 0);
        if (rcc) std::copy_n(rcc, from_w, &N.rc[t * w]);
      }
      return t;
    };
    std::size_t a = 0;
    for (std::size_t b = 0; b < fresh.size(); ++b) {
      if (b + 1 < fresh.size() && fresh[b + 1].first == fresh[b].first) continue;  // the last of equal keys
      for (; a < keys.size() && keys[a] < fresh[b].first; ++a) {
        N.keys.push_back(keys[a]);
        const std::uint64_t c = code[a];
        if (!is_open(c)) {
          N.code.push_back(c);
          continue;
        }
        const std::size_t s = slot(c);
        add_slot(&r[s * width], complex && !rc.empty() ? &rc[s * width] : nullptr, width);
        if (hist) N.prev.push_back(prev[s]), N.cand.push_back(cand[s]), N.has_cand.push_back(has_cand[s]);
      }
      N.keys.push_back(fresh[b].first);
      const std::size_t t = add_slot(nullptr, nullptr, 0);
      (conj ? N.rc : N.r)[t * w + k] = fresh[b].second;
      if (hist) N.prev.push_back({}), N.cand.emplace_back(), N.has_cand.push_back(0);
    }
    for (; a < keys.size(); ++a) {
      N.keys.push_back(keys[a]);
      const std::uint64_t c = code[a];
      if (!is_open(c)) {
        N.code.push_back(c);
        continue;
      }
      const std::size_t s = slot(c);
      add_slot(&r[s * width], complex && !rc.empty() ? &rc[s * width] : nullptr, width);
      if (hist) N.prev.push_back(prev[s]), N.cand.push_back(cand[s]), N.has_cand.push_back(has_cand[s]);
    }
    *this = std::move(N);
  }
};


// x mod M = p_0 ... p_{n-1} from residues r_k mod p_k
void crt(const std::uint64_t* res, const std::vector<std::uint64_t>& primes, std::size_t n, fmpz_t x, fmpz_t M) {
  fmpz_t y;
  fmpz_init(y);
  fmpz_set_ui(x, res[0]);
  fmpz_set_ui(M, primes[0]);
  for (std::size_t k = 1; k < n; ++k) {
    fmpz_CRT_ui(y, x, M, res[k], primes[k], 0);
    fmpz_swap(x, y);
    fmpz_mul_ui(M, M, primes[k]);
  }
  fmpz_clear(y);
}

// The rational with residue x mod M: balanced (|num|, den <= sqrt(M / 2)), or bounded: denominators <= 2^16, numerators
// up to (M - 1) / 2^17 (balanced while M < 2^34). Measured SU(3) L10 (mqm_runs/vh_0810): every denominator <= 2^16, the
// point keys' numerators to ~66 bits; bounded, every coefficient there settles within 4 primes (balanced: 6).
bool reconstruct_from(const fmpz_t x, const fmpz_t M, bool bounded, exact::Rational& out) {
  constexpr unsigned kDenBits = 16;
  if (!bounded || fmpz_bits(M) < 2 * kDenBits + 2) return fmpq_reconstruct_fmpz(out.get(), x, M) != 0;
  fmpz_t N, D;
  fmpz_init(N), fmpz_init(D);
  fmpz_one(D), fmpz_mul_2exp(D, D, kDenBits);
  fmpz_sub_ui(N, M, 1), fmpz_fdiv_q_2exp(N, N, kDenBits + 1);
  const bool ok = fmpq_reconstruct_fmpz_2(out.get(), x, M, N, D) != 0;
  fmpz_clear(N), fmpz_clear(D);
  return ok;
}

// A candidate's fingerprint on its track: its numerators' and denominators' residues mod 2^61 - 1, mixed (never 0).
std::uint64_t fingerprint(const exact::QI& v, int track) {
  constexpr std::uint64_t P = (std::uint64_t{1} << 61) - 1;
  std::uint64_t h = 0x9e3779b97f4a7c15ull * static_cast<std::uint64_t>(track + 1);
  for (const exact::Rational* q : {&v.re(), &v.im()})
    for (const fmpz* z : {fmpq_numref(q->get()), fmpq_denref(q->get())}) {
      h ^= fmpz_fdiv_ui(z, P) + 0x9e3779b97f4a7c15ull + (h << 6) + (h >> 2);
      h *= 0xbf58476d1ce4e5b9ull;
    }
  return h ? h : 1;
}


}  // namespace

modp::Fp gram_exact_field(std::size_t k) {
  static const int kPrimeBits = std::getenv("MQM_GRAM_PRIME_BITS") ? std::atoi(std::getenv("MQM_GRAM_PRIME_BITS")) : 56;  // TEMP measurement switch (31: the old primes)
  modp::Fp f = modp::make_field(std::uint64_t{1} << kPrimeBits);
  for (std::size_t q = 0; q < k; ++q) f = modp::make_field(f.p);
  return f;
}

std::vector<GramExact> gram_entries_exact(const model::Model& model, const model::ExpandedModel& ex, const Plan& plan,
                                          const Casimirs& cas,
                                          const std::function<GramPrimeInputs(const modp::Fp&)>& inputs, int threads,
                                          GramExactStats* stats, const std::string& cache_dir) {
  constexpr std::size_t kMaxPrimes = 8;
  GramExactStats xs;
  GramProbeBook book;
  // build n34: a helper (MQM_GRAM_COOP_HELPER, above gram_entries): pass after pass the sectors it claims, no values
  static const char* coop_token = std::getenv("MQM_GRAM_COOP");
  static const bool coop_is_helper = coop_token && std::getenv("MQM_GRAM_COOP_HELPER") != nullptr;
  if (coop_is_helper) {
    if (cache_dir.empty()) throw std::runtime_error("gram: MQM_GRAM_COOP_HELPER needs the item cache");
    static const double wait_s = std::getenv("MQM_GRAM_COOP_WAIT") ? std::strtod(std::getenv("MQM_GRAM_COOP_WAIT"), nullptr) : 43200.0;
    CoopOpenT h_open_t;
    CoopOpenE h_open_e;
    GramCandidates h_cands;
    std::map<std::size_t, std::pair<std::uint64_t, std::uint64_t>> h_index;
    const std::string done = cache_dir + "/grampass_" + coop_token + "_done";
    modp::Fp f = gram_exact_field(0);
    for (std::size_t k = 0;; ++k) {
      std::string ppath;
      if (k >= 1) {
        f = modp::make_field(f.p);
        ppath = coop_pass_path(cache_dir, coop_token, k);
        const auto tw = std::chrono::steady_clock::now();
        bool ended = false;
        for (;;) {
          std::error_code ec;
          if (std::filesystem::exists(ppath, ec)) break;
          if (std::filesystem::exists(done, ec)) {
            ended = true;
            break;
          }
          if (std::chrono::duration<double>(std::chrono::steady_clock::now() - tw).count() > wait_s)
            throw std::runtime_error("gram: MQM_GRAM_COOP_HELPER: no work order for prime " + std::to_string(k + 1) + " (" + ppath + ")");
          std::this_thread::sleep_for(std::chrono::milliseconds(500));
        }
        if (ended) break;
        coop_read_pass_head(ppath, k, f, h_open_t, book, h_index);
        g_coop_load_sector = [&, ppath](std::size_t sl) { coop_load_pass_sector(ppath, h_index, sl, h_open_e, h_cands); };
      }
      const auto t0 = std::chrono::steady_clock::now();
      const GramPrimeInputs in = inputs(f);
      GramStats gst;
      gram_entries(f, model, ex, plan, cas, *in.S, in.blocks, threads, &gst, cache_dir, &book, k >= 1 ? &h_open_t : nullptr,
                   k >= 1 ? &h_open_e : nullptr, k >= 1 ? &h_cands : nullptr);
      g_coop_load_sector = nullptr;
      std::fprintf(stderr, "exact prime %zu (helper): probes %.3f, points %.3f, coordinates %.3f s; %lld probes; the pass %.1f s\n", k + 1,
                   gst.seconds_probes, gst.seconds_points, gst.seconds_coords, static_cast<long long>(gst.probes),
                   std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
      {
        struct rusage ru;
        getrusage(RUSAGE_SELF, &ru);
        std::fprintf(stderr, "exact prime %zu (helper): peak resident so far %.1f GB\n", k + 1, static_cast<double>(ru.ru_maxrss) / 1048576.0);
      }
    }
    std::fprintf(stderr, "gram: MQM_GRAM_COOP_HELPER: the run has ended; this process held no values\n");
    std::fflush(nullptr);
    std::_Exit(0);
  }
  std::vector<modp::Fp> fs;
  std::vector<std::uint64_t> ps;
  std::vector<std::vector<ExactEntry>> acc;  // [block][flat entry: sector, pair, row pair]
  std::vector<std::vector<std::size_t>> base;  // [block][sector * pairs + pair]: its first flat entry
  std::vector<GramValues> shape;               // the first prime's (sectors, rows, pairs: the same at every prime)
  std::vector<std::vector<char>> open;         // [block][pair index]: a pair with a coefficient not final
  std::vector<std::vector<char>> complex_pairs;  // [block][pair index]: a pair with a sector that is not real
  bool any_complex = false;
  // the (block, pair index, landed sector) of every coefficient not final: a later prime values those tasks only (a key
  // lies in one landed sector: SectorReading::offset)
  std::set<std::tuple<int, std::size_t, std::size_t>> open_t;
  // and their entries (block, pair index, landed sector, unit sector, entry): a later prime values those unit pairs only
  std::set<std::tuple<int, std::size_t, std::size_t, std::size_t, std::size_t>> open_e;
  std::vector<std::int64_t> koff;
  const auto sector_of = [&](std::int64_t key) {
    return static_cast<std::size_t>(std::upper_bound(koff.begin(), koff.end(), key) - koff.begin() - 1);
  };
  const auto check_shape = [&](const std::vector<GramValues>& G) {
    if (G.size() != shape.size()) throw std::logic_error("gram exact: the blocks differ between primes");
    for (std::size_t b = 0; b < G.size(); ++b) {
      if (G[b].sectors.size() != shape[b].sectors.size()) throw std::logic_error("gram exact: a block's sectors differ between primes");
      for (std::size_t sc = 0; sc < G[b].sectors.size(); ++sc) {
        const auto& x = G[b].sectors[sc];
        const auto& y = shape[b].sectors[sc];
        if (x.label != y.label || x.rows != y.rows || x.real != y.real || x.pairs.size() != y.pairs.size())
          throw std::logic_error("gram exact: a sector differs between primes");
      }
    }
  };
  // 2026-12-02, build n39: the driver's passes over the entries (absorb, widen, the candidates, the
  // reconstruction) in chunks of entries on the pool. One thread before, or one item per pair with a few pairs holding
  // most entries: measured SU(4) L11 on 128 threads (stack samples), 35 s + 31 s on one core in absorb / widen / the
  // sorts after the first and second primes' last sector, and the reconstruction at 2 cores. Each entry is its own
  // object (acc[b][e]), so the order of the chunks does not matter. MQM_GRAM_TAIL_SERIAL=1: on the caller.
  struct EChunk {
    std::size_t b, sc, pi, e0, e1;
  };
  static const bool tail_serial = std::getenv("MQM_GRAM_TAIL_SERIAL") != nullptr;
  const int tail_threads = tail_serial ? 1 : std::max(1, threads);
  constexpr std::size_t kEChunk = 256;
  const auto chunks_of = [&](const std::vector<GramValues>& G, const std::function<bool(std::size_t, std::size_t, std::size_t)>& take) {
    std::vector<EChunk> v;
    for (std::size_t b = 0; b < G.size(); ++b)
      for (std::size_t sc = 0; sc < G[b].sectors.size(); ++sc)
        for (std::size_t pi = 0; pi < G[b].sectors[sc].pairs.size(); ++pi) {
          if (!take(b, sc, pi)) continue;
          const std::size_t n = G[b].sectors[sc].pairs[pi].entries.size();
          for (std::size_t e = 0; e < n; e += kEChunk) v.push_back(EChunk{b, sc, pi, e, std::min(n, e + kEChunk)});
        }
    return v;
  };
  // the residues of one prime's values (over f, or over its conjugate field) into the coefficients of the open pairs;
  // release: an entry's values freed once they are in (by the thread that read them)
  const auto absorb = [&](std::vector<GramValues>& G, std::size_t k, bool conj, bool release) {
    const std::vector<EChunk> ch = chunks_of(G, [&](std::size_t b, std::size_t sc, std::size_t pi) {
      return open[b][pi] && !(conj && (G[b].sectors[sc].real || !complex_pairs[b][pi]));
    });
    exact::parallel_for(ch.size(), tail_threads, [&](std::size_t c) {
      const EChunk& x = ch[c];
      auto& sec = G[x.b].sectors[x.sc];
      const std::size_t e0 = base[x.b][x.sc * sec.pairs.size() + x.pi];
      auto& pr = sec.pairs[x.pi];
      for (std::size_t e = x.e0; e < x.e1; ++e) {
        acc[x.b][e0 + e].absorb(pr.entries[e], k, conj, !sec.real);
        if (release) {
          const auto dead = std::move(pr.entries[e]);
          pr.entries[e].clear();
        }
      }
    });
  };
  // before a later prime's values: every open coefficient's residues widened to k + 1 primes (0 where a prime's values
  // leave it out)
  const auto widen_open = [&](std::size_t k) {
    const std::vector<EChunk> ch = chunks_of(shape, [&](std::size_t b, std::size_t, std::size_t pi) { return open[b][pi] != 0; });
    exact::parallel_for(ch.size(), tail_threads, [&](std::size_t c) {
      const EChunk& x = ch[c];
      const auto& sec = shape[x.b].sectors[x.sc];
      const std::size_t e0 = base[x.b][x.sc * sec.pairs.size() + x.pi];
      for (std::size_t e = x.e0; e < x.e1; ++e) acc[x.b][e0 + e].widen(k + 1, !sec.real);
    });
  };
  for (std::size_t k = 0;; ++k) {
    if (k == kMaxPrimes) {
      // the coefficients still open (a value that does not settle: its source), at most 40 lines
      std::size_t shown = 0;
      for (std::size_t b = 0; b < shape.size() && shown < 40; ++b)
        for (std::size_t sc = 0; sc < shape[b].sectors.size() && shown < 40; ++sc) {
          const auto& sec = shape[b].sectors[sc];
          for (std::size_t pi = 0; pi < sec.pairs.size() && shown < 40; ++pi) {
            const std::size_t e0 = base[b][sc * sec.pairs.size() + pi];
            for (std::size_t e = 0; e < sec.pairs[pi].entries.size() && shown < 40; ++e) {
              const ExactEntry& E = acc[b][e0 + e];
              for (std::size_t j = 0; j < E.keys.size() && shown < 40; ++j) {
                if (!ExactEntry::is_open(E.code[j])) continue;
                const std::size_t s = ExactEntry::slot(E.code[j]);
                const bool has = !E.has_cand.empty() && E.has_cand[s];
                const std::int64_t key = E.keys[j];
                long h = -1;
                if (has) {
                  h = 0;
                  for (const exact::Rational* q : {&E.cand[s].re(), &E.cand[s].im()})
                    h += static_cast<long>(fmpz_bits(fmpq_numref(q->get())) + fmpz_bits(fmpq_denref(q->get())));
                }
                std::fprintf(stderr, "not final: block %zu sector %zu (%s%s) pair %zu (%d, %d) entry %zu key %lld (landed sector %zu): %zu residues, candidate %s (%ld bits)\n",
                             b, sc, sec.label.c_str(), sec.real ? ", real" : kNoText, pi, sec.pairs[pi].i, sec.pairs[pi].j, e, static_cast<long long>(key),
                             sector_of(key), E.width, has ? (E.cand[s].re().str().substr(0, 40) + " + i " + E.cand[s].im().str().substr(0, 40)).c_str() : "none", h);
                ++shown;
              }
            }
          }
        }
      throw std::runtime_error("gram exact: coefficients not final after " + std::to_string(kMaxPrimes) + " primes");
    }
    // 56-bit primes (2026-10-08): two of them reconstruct every coefficient up to 72 bits with the margin below (SU(3) L10:
    // non-point keys <= 53 bits, point keys <= 76; 31-bit primes took 4 at SU(3) L10 and SU(2) L12); products < 2^112, so
    // the plan library's lazy 128-bit sums hold 2^16 terms (Fp::lazy_terms)
    fs.push_back(k == 0 ? gram_exact_field(0) : modp::make_field(fs.back().p));
    ps.push_back(fs.back().p);
    const auto t0 = std::chrono::steady_clock::now();
    const modp::Fp& f = fs.back();
    std::vector<GramValues> G;
    {
      const GramPrimeInputs in = inputs(f);
      if (k == 0) koff = in.S->offset;
      // a later prime's candidates: per real entry and landed sector with an open coefficient, its coefficients there (final
      // values and the open ones' likeliest candidates) modulo this prime (gram_entries confirms them by probes where the
      // probes determine the keys); none where an open coefficient has no candidate (MQM_GRAM_PROBE_CONFIRM=0: never)
      GramCandidates cands;
      if (k >= 1 && std::getenv("MQM_GRAM_OPEN_KEYS")) {  // diagnosis: per landed sector, the keys with an open coefficient
        std::map<std::size_t, std::set<std::int64_t>> keys_of, tall_of;
        std::map<std::size_t, std::int64_t> coefs_of, nocand_of, tallc_of, maxtall_of, tall_entries_of;
        slong mb = 0;  // bits of the earlier primes' product (the candidates' modulus)
        {
          fmpz_t M;
          fmpz_init(M), fmpz_one(M);
          for (std::size_t q = 0; q < k; ++q) fmpz_mul_ui(M, M, fs[q].p);
          mb = static_cast<slong>(fmpz_bits(M));
          fmpz_clear(M);
        }
        for (std::size_t b = 0; b < shape.size(); ++b)
          for (std::size_t sc = 0; sc < shape[b].sectors.size(); ++sc) {
            const auto& sec = shape[b].sectors[sc];
            for (std::size_t pi = 0; pi < sec.pairs.size(); ++pi) {
              if (!open[b][pi]) continue;
              const std::size_t e0 = base[b][sc * sec.pairs.size() + pi];
              for (std::size_t e = 0; e < sec.pairs[pi].entries.size(); ++e) {
                std::map<std::size_t, std::int64_t> tall_here;
                const ExactEntry& E = acc[b][e0 + e];
                for (std::size_t j = 0; j < E.keys.size(); ++j) {
                  if (!ExactEntry::is_open(E.code[j])) continue;
                  const std::size_t so = ExactEntry::slot(E.code[j]);
                  const bool has = !E.has_cand.empty() && E.has_cand[so];
                  const std::int64_t key = E.keys[j];
                  const std::size_t s = sector_of(key);
                  keys_of[s].insert(key), ++coefs_of[s], nocand_of[s] += has ? 0 : 1;
                  slong h = 1000;  // the candidate's height: within 8 bits of the modulus, likely not the value
                  if (has) {
                    h = 0;
                    for (const exact::Rational* q : {&E.cand[so].re(), &E.cand[so].im()})
                      h += static_cast<slong>(fmpz_bits(fmpq_numref(q->get())) + fmpz_bits(fmpq_denref(q->get())));
                  }
                  if (h + 8 >= mb) tall_of[s].insert(key), ++tallc_of[s], ++tall_here[s];
                }
                for (const auto& [s, n] : tall_here) maxtall_of[s] = std::max(maxtall_of[s], n), ++tall_entries_of[s];
              }
            }
          }
        for (const auto& [s, ks] : keys_of)
          std::fprintf(stderr, "open keys before prime %zu: landed sector %zu: %zu keys, %lld coefficients (%lld without a candidate); tall candidates (>= %ld bits) %lld on %zu keys, in %lld entries, at most %lld per entry\n", k + 1, s, ks.size(),
                       static_cast<long long>(coefs_of[s]), static_cast<long long>(nocand_of[s]), static_cast<long>(mb - 8), static_cast<long long>(tallc_of[s]),
                       tall_of[s].size(), static_cast<long long>(tall_entries_of[s]), static_cast<long long>(maxtall_of[s]));
      }
      const char* pc = std::getenv("MQM_GRAM_PROBE_CONFIRM");
      slong cand_bits = 0;  // the earlier primes' product: a candidate within 8 bits of it is likely not the coefficient
      if (k >= 1) {
        fmpz_t M;
        fmpz_init(M), fmpz_one(M);
        for (std::size_t q = 0; q < k; ++q) fmpz_mul_ui(M, M, fs[q].p);
        cand_bits = static_cast<slong>(fmpz_bits(M));
        fmpz_clear(M);
      }
      const auto tall = [&](bool has, const exact::QI& cand) {
        if (!has) return true;
        slong h = 0;
        for (const exact::Rational* q : {&cand.re(), &cand.im()})
          h += static_cast<slong>(fmpz_bits(fmpq_numref(q->get())) + fmpz_bits(fmpq_denref(q->get())));
        return h + 8 >= cand_bits;
      };
      if (k >= 1 && (!pc || std::string(pc) != "0")) {
        // (build n39) in chunks of entries on the pool, the map filled after them (81 million coefficients read here
        // before SU(4) L11's second prime, each a rational reduced modulo the prime)
        const auto tcd = std::chrono::steady_clock::now();
        const std::vector<EChunk> ch = chunks_of(shape, [&](std::size_t b, std::size_t sc, std::size_t pi) { return shape[b].sectors[sc].real && open[b][pi]; });
        std::vector<std::vector<std::pair<GramCandidates::key_type, GramCandidate>>> found(ch.size());
        exact::parallel_for(ch.size(), tail_threads, [&](std::size_t c) {
          const EChunk& x = ch[c];
          const std::size_t b = x.b, sc = x.sc, pi = x.pi;
          const auto& sec = shape[b].sectors[sc];
          const std::size_t e0 = base[b][sc * sec.pairs.size() + pi];
          for (std::size_t e = x.e0; e < x.e1; ++e) {
            const ExactEntry& ent = acc[b][e0 + e];
            // an open coefficient without a candidate stands as 0 there: its entry fails the probes' check and is valued
            // in full (it disabled the whole landed sector's confirmation before: measured 2026-10-08 SU(3) L10, 13 / 206
            // / 19 such coefficients kept sectors 19 / 26 / 28 valued in full at the second prime)
            std::map<std::size_t, GramCandidate> by_s;
            const auto has_of = [&](std::size_t so) { return !ent.has_cand.empty() && ent.has_cand[so] != 0; };
            for (std::size_t j = 0; j < ent.keys.size(); ++j)
              if (ExactEntry::is_open(ent.code[j])) {
                const std::size_t so = ExactEntry::slot(ent.code[j]);
                GramCandidate& gc = by_s[sector_of(ent.keys[j])];
                gc.open.push_back(ent.keys[j]);
                if (tall(has_of(so), has_of(so) ? ent.cand[so] : exact::QI())) gc.tall.push_back(ent.keys[j]);
              }
            for (auto& [s, gc] : by_s) {
              for (std::size_t j = 0; j < ent.keys.size(); ++j) {
                const std::int64_t key = ent.keys[j];
                if (sector_of(key) != s) continue;
                const bool op = ExactEntry::is_open(ent.code[j]);
                if (op && !has_of(ExactEntry::slot(ent.code[j]))) continue;
                const std::uint64_t v = f.from_qi(op ? ent.cand[ExactEntry::slot(ent.code[j])] : ent.value(j));
                if (v) gc.values.emplace_back(key, v);
              }
              found[c].emplace_back(std::make_tuple(static_cast<int>(b), pi, s, sc, e), std::move(gc));
            }
          }
        });
        for (auto& v : found)
          for (auto& [key, gc] : v) cands.emplace(key, std::move(gc));
        if (std::getenv("MQM_GRAM_EXACT_TIMES"))
          std::fprintf(stderr, "exact prime %zu: candidates of %zu entries in %zu chunks, %.3f s\n", k + 1, cands.size(), ch.size(),
                       std::chrono::duration<double>(std::chrono::steady_clock::now() - tcd).count());
      }
      if (k >= 1 && coop_token && !cache_dir.empty()) {  // (build n34) this pass's work order, for the helpers
        const std::string ppath = coop_pass_path(cache_dir, coop_token, k);
        std::error_code ec;
        if (!std::filesystem::exists(ppath, ec)) {
          const auto tp = std::chrono::steady_clock::now();
          coop_write_pass(ppath, ".tmp." + std::to_string(static_cast<long>(::getpid())), k, f, open_t, open_e, book, cands);
          std::fprintf(stderr, "exact prime %zu: work order written for the helpers (%s, %.1f s)\n", k + 1, ppath.c_str(),
                       std::chrono::duration<double>(std::chrono::steady_clock::now() - tp).count());
        }
      }
      GramStats gst;
      // the first prime values every pair; later ones the (pair, landed sector)s and unit pairs still open
      G = gram_entries(f, model, ex, plan, cas, *in.S, in.blocks, threads, &gst, cache_dir, &book,
                       k >= 1 ? &open_t : nullptr, k >= 1 ? &open_e : nullptr, k >= 1 ? &cands : nullptr);
      if (k == 0) xs.first = gst;
      if (std::getenv("MQM_GRAM_EXACT_TIMES"))
        std::fprintf(stderr, "exact prime %zu: setup %.3f, probes %.3f, points %.3f, coordinates %.3f s; %lld probes, %lld tasks; %zu candidates, %lld entries confirmed by probes, %lld valued again\n", k + 1,
                     gst.seconds_setup, gst.seconds_probes, gst.seconds_points, gst.seconds_coords, static_cast<long long>(gst.probes),
                     static_cast<long long>(gst.tasks), cands.size(), static_cast<long long>(gst.confirmed_entries), static_cast<long long>(gst.reevaluated_entries));
    }
    if (k == 0) {
      // the shape without the values (a copy of G, its entries cleared, kept every first-prime value's capacity)
      shape.resize(G.size());
      for (std::size_t b = 0; b < G.size(); ++b) {
        shape[b].split = G[b].split;
        shape[b].sectors.resize(G[b].sectors.size());
        for (std::size_t sc = 0; sc < G[b].sectors.size(); ++sc) {
          const auto& from = G[b].sectors[sc];
          auto& to = shape[b].sectors[sc];
          to.label = from.label, to.real = from.real, to.rows = from.rows;
          to.pairs.resize(from.pairs.size());
          for (std::size_t pi = 0; pi < from.pairs.size(); ++pi)
            to.pairs[pi].i = from.pairs[pi].i, to.pairs[pi].j = from.pairs[pi].j, to.pairs[pi].entries.resize(from.pairs[pi].entries.size());
        }
      }
      acc.resize(G.size()), base.resize(G.size()), open.resize(G.size()), complex_pairs.resize(G.size());
      for (std::size_t b = 0; b < G.size(); ++b) {
        std::size_t n = 0, npairs = 0;
        for (const auto& sec : G[b].sectors) {
          npairs = std::max(npairs, sec.pairs.size());
          for (const auto& pr : sec.pairs) base[b].push_back(n), n += pr.entries.size();
        }
        acc[b].resize(n);
        open[b].assign(npairs, 1), complex_pairs[b].assign(npairs, 0);
        for (const auto& sec : G[b].sectors)
          if (!sec.real)
            for (std::size_t pi = 0; pi < sec.pairs.size(); ++pi) complex_pairs[b][pi] = 1, any_complex = true;
      }
    } else {
      check_shape(G);
      widen_open(k);
    }
    absorb(G, k, false, !tail_serial);  // (build n39: each entry's values freed as they go in)
    std::vector<GramValues>().swap(G);  // this prime's values are in acc now
    const auto tcj = std::chrono::steady_clock::now();
    if (any_complex) {  // the same prime over i -> -i, for the pairs with a sector that is not real
      const modp::Fp fc = modp::conjugate(f);
      std::set<std::tuple<int, std::size_t, std::size_t>> copen;  // the complex pairs' tasks (later primes: the open ones)
      for (std::size_t b = 0; b < open.size(); ++b)
        for (std::size_t pi = 0; pi < open[b].size(); ++pi)
          if (complex_pairs[b][pi] && open[b][pi])
            for (std::size_t s = 0; s < koff.size(); ++s)
              if (k < 1 || open_t.count({static_cast<int>(b), pi, s})) copen.emplace(static_cast<int>(b), pi, s);
      const GramPrimeInputs in = inputs(fc);
      std::vector<GramValues> Gc = gram_entries(fc, model, ex, plan, cas, *in.S, in.blocks, threads, nullptr, cache_dir, &book, &copen, k >= 1 ? &open_e : nullptr);
      check_shape(Gc);
      absorb(Gc, k, true, !tail_serial);
    }
    if (std::getenv("MQM_GRAM_EXACT_TIMES") && any_complex)
      std::fprintf(stderr, "exact prime %zu: conjugate pass %.3f s\n", k + 1, std::chrono::duration<double>(std::chrono::steady_clock::now() - tcj).count());
    xs.open_pairs.push_back(0);
    for (const auto& ob : open)
      for (const char o : ob) xs.open_pairs.back() += o ? 1 : 0;
    xs.primes = static_cast<int>(k + 1);
    // reconstruct every coefficient of the open pairs from the primes so far: per track (a rational or i times one, a
    // sector that is not real a + b i from both embeddings; the balanced bound or bounded denominators) a candidate, and
    // the coefficient is final when a track gives the rational it gave at the previous prime (several tracks: the same
    // value, else undecided). In parallel over the open (block, sector, pair)s.
    const auto ts0 = std::chrono::steady_clock::now();
    // (build n39) an item: a chunk of an open pair's entries (a pair before: a few pairs hold most entries)
    const std::vector<EChunk> items = chunks_of(shape, [&](std::size_t b, std::size_t, std::size_t pi) { return open[b][pi] != 0; });
    slong mbits = 0;  // bits of the product of the primes so far (the margin rule)
    {
      fmpz_t Mall;
      fmpz_init(Mall), fmpz_one(Mall);
      for (std::size_t q = 0; q <= k; ++q) fmpz_mul_ui(Mall, Mall, ps[q]);
      mbits = static_cast<slong>(fmpz_bits(Mall));
      fmpz_clear(Mall);
    }
    std::vector<std::vector<std::size_t>> item_open(items.size());  // per item: the landed sectors of coefficients not final
    std::vector<std::array<std::size_t, 3>> item_counts(items.size());  // per item: entries, entries still open, coefficients
    std::vector<std::vector<std::pair<std::size_t, std::size_t>>> item_entries(items.size());  // per item: (landed sector, entry) still open
    exact::parallel_for(items.size(), threads, [&](std::size_t it) {
      const std::size_t b = items[it].b, sc = items[it].sc, pi = items[it].pi;
      const auto& sec = shape[b].sectors[sc];
      const std::size_t e0 = base[b][sc * sec.pairs.size() + pi];
      std::set<std::size_t> landed;
      fmpz_t x, M;
      fmpz_init(x), fmpz_init(M);
      std::vector<std::uint64_t> u(k + 1), w(k + 1);
      std::size_t open_entries = 0, open_coefs = 0;
      for (std::size_t e = items[it].e0; e < items[it].e1; ++e) {
        bool entry_open = false;
        ExactEntry& E = acc[b][e0 + e];
        E.widen(k + 1, !sec.real);  // (widen_open did, for every open pair: a no-op)
        // the coefficients still open after this prime: their slots rebuilt in key order
        std::vector<std::uint64_t> nr, nrc;
        std::vector<std::array<std::uint64_t, 4>> nprev;
        std::vector<exact::QI> ncand;
        std::vector<char> nhas;
        std::size_t nopen = 0;
        for (std::size_t j = 0; j < E.keys.size(); ++j) {
          if (!ExactEntry::is_open(E.code[j])) continue;
          const std::size_t so = ExactEntry::slot(E.code[j]);
          const std::int64_t key = E.keys[j];
          const std::uint64_t* rr = &E.r[so * E.width];
          const std::uint64_t* rcc = sec.real ? nullptr : &E.rc[so * E.width];
          std::array<exact::QI, 4> cand;
          std::array<std::uint64_t, 4> now{};
          if (sec.real) {
            for (int form = 0; form < 2; ++form) {  // the rational, then i times one
              if (form)
                for (std::size_t q = 0; q <= k; ++q) u[q] = fs[q].mul(rr[q], fs[q].inv(fs[q].i));
              crt(form ? u.data() : rr, ps, k + 1, x, M);
              for (int bounded = 0; bounded < 2; ++bounded) {
                exact::Rational q;
                if (!reconstruct_from(x, M, bounded != 0, q)) continue;
                const int t = 2 * form + bounded;
                cand[t] = form ? exact::QI(exact::Rational(0), q) : exact::QI(q);
                now[t] = fingerprint(cand[t], t);
              }
            }
          } else {
            for (std::size_t q = 0; q <= k; ++q) {
              const modp::Fp& g = fs[q];
              const std::uint64_t half = g.inv(2);
              u[q] = g.mul(half, g.add(rr[q], rcc[q]));
              w[q] = g.mul(g.mul(half, g.inv(g.i)), g.sub(rr[q], rcc[q]));
            }
            for (int bounded = 0; bounded < 2; ++bounded) {
              exact::Rational a, bq;
              crt(u.data(), ps, k + 1, x, M);
              if (!reconstruct_from(x, M, bounded != 0, a)) continue;
              crt(w.data(), ps, k + 1, x, M);
              if (!reconstruct_from(x, M, bounded != 0, bq)) continue;
              cand[bounded] = exact::QI(a, bq), now[bounded] = fingerprint(cand[bounded], bounded);
            }
          }
          // final: a track giving the rational it gave at the previous prime, or a candidate 40 bits below the modulus
          // (bits(num) + bits(den) + 40 <= bits(M) for each part: a residue of another value lands on a rational that
          // small with probability ~2^-34); several such tracks must agree
          const auto margin = [&](const exact::QI& v) {
            for (const exact::Rational* q : {&v.re(), &v.im()})
              if (static_cast<slong>(fmpz_bits(fmpq_numref(q->get())) + fmpz_bits(fmpq_denref(q->get()))) + 40 > mbits) return false;
            return true;
          };
          int hit = -1;
          bool clash = false;
          const std::array<std::uint64_t, 4> pv = E.prev.empty() ? std::array<std::uint64_t, 4>{} : E.prev[so];
          for (int t = 0; t < 4; ++t)
            if (now[t] && (now[t] == pv[t] || margin(cand[t]))) {
              if (hit < 0) hit = t;
              else if (!(cand[t] == cand[hit])) clash = true;
            }
          if (hit >= 0 && !clash) {
            E.set_final(j, cand[hit]);
          } else {
            // the likeliest candidate (the smallest height over the tracks): what a confirmation by probes checks
            int best = -1;
            slong best_h = 0;
            for (int t = 0; t < 4; ++t) {
              if (!now[t]) continue;
              slong h = 0;
              for (const exact::Rational* q : {&cand[t].re(), &cand[t].im()}) h += static_cast<slong>(fmpz_bits(fmpq_numref(q->get())) + fmpz_bits(fmpq_denref(q->get())));
              if (best < 0 || h < best_h) best = t, best_h = h;
            }
            E.code[j] = ExactEntry::kOpen | nopen++;
            nr.insert(nr.end(), rr, rr + E.width);
            if (!sec.real) nrc.insert(nrc.end(), rcc, rcc + E.width);
            nprev.push_back(now);
            nhas.push_back(best >= 0 ? 1 : 0);
            ncand.push_back(best >= 0 ? cand[best] : exact::QI());
            landed.insert(sector_of(key));
            item_entries[it].emplace_back(sector_of(key), e);
            entry_open = true, ++open_coefs;
          }
        }
        E.r = std::move(nr), E.rc = std::move(nrc), E.prev = std::move(nprev), E.cand = std::move(ncand), E.has_cand = std::move(nhas);
        E.open = nopen;
        open_entries += entry_open ? 1 : 0;
      }
      fmpz_clear(x), fmpz_clear(M);
      item_open[it].assign(landed.begin(), landed.end());
      item_counts[it] = {items[it].e1 - items[it].e0, open_entries, open_coefs};
    });
    std::vector<std::vector<char>> next(open.size());
    for (std::size_t b = 0; b < open.size(); ++b) next[b].assign(open[b].size(), 0);
    std::set<std::tuple<int, std::size_t, std::size_t>> next_t;
    std::set<std::tuple<std::size_t, std::size_t, std::size_t>> pairs_open;  // (block, sector, pair) with a coefficient not final
    for (std::size_t it = 0; it < items.size(); ++it)
      for (const std::size_t s : item_open[it]) {
        const std::size_t b = items[it].b, pi = items[it].pi;
        next[b][pi] = 1, next_t.emplace(static_cast<int>(b), pi, s);
        pairs_open.emplace(b, items[it].sc, pi);
      }
    std::set<std::tuple<int, std::size_t, std::size_t, std::size_t, std::size_t>> next_e;
    for (std::size_t it = 0; it < items.size(); ++it) {
      const std::size_t b = items[it].b, sc = items[it].sc, pi = items[it].pi;
      for (const auto& [s, e] : item_entries[it]) next_e.emplace(static_cast<int>(b), pi, s, sc, e);
    }
    xs.seconds_settle.push_back(std::chrono::duration<double>(std::chrono::steady_clock::now() - ts0).count());
    if (std::getenv("MQM_GRAM_EXACT_TIMES")) {
      std::size_t ne = 0, oe = 0, oc = 0, pe = 0;
      for (std::size_t it = 0; it < items.size(); ++it) {
        ne += item_counts[it][0], oe += item_counts[it][1], oc += item_counts[it][2];
        if (pairs_open.count({items[it].b, items[it].sc, items[it].pi})) pe += item_counts[it][0];
      }
      std::fprintf(stderr, "exact prime %zu: open after it: %zu coefficients in %zu entries (entries of the pairs valued: %zu; of the pairs still open: %zu)\n", k + 1, oc, oe, ne, pe);
      {
        struct rusage ru;
        getrusage(RUSAGE_SELF, &ru);
        std::fprintf(stderr, "exact prime %zu: peak resident so far %.0f MB\n", k + 1, static_cast<double>(ru.ru_maxrss) / 1048576.0);
      }
    }
    xs.seconds.push_back(std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    open = std::move(next), open_t = std::move(next_t), open_e = std::move(next_e);
    bool any = false;
    for (const auto& ob : open)
      for (const char o : ob) any = any || o;
    if (!any) break;
  }
  if (coop_token && !cache_dir.empty()) {  // (build n34) no pass left: the helpers end
    std::ofstream o(cache_dir + "/grampass_" + coop_token + "_done");
    o << "done after " << fs.size() << " primes\n";
  }
  // the exact entries: GramValues' shape, the final values
  // 2026-12-02, build n31: on the pool, a (block, sector) an item (each writes its own sector of out and
  // clears its own entries of acc). One thread before: 60.5 million coefficients at SU(4) L10, ~25 s with every other
  // core idle at the end of the step (stack samples). MQM_GRAM_FINAL_SERIAL=1: on the caller.
  std::vector<GramExact> out(shape.size());
  std::vector<std::pair<std::size_t, std::size_t>> final_items;
  for (std::size_t b = 0; b < shape.size(); ++b) {
    out[b].split = shape[b].split;
    out[b].sectors.resize(shape[b].sectors.size());
    for (std::size_t sc = 0; sc < shape[b].sectors.size(); ++sc) final_items.emplace_back(b, sc);
  }
  std::atomic<std::int64_t> final_coefficients{0}, final_imaginary{0};
  exact::parallel_for(final_items.size(), std::getenv("MQM_GRAM_FINAL_SERIAL") ? 1 : std::max(1, threads), [&](std::size_t item) {
    const std::size_t b = final_items[item].first, sc = final_items[item].second;
    {
      const auto& sec = shape[b].sectors[sc];
      GramExact::Sector xsec;
      xsec.label = sec.label, xsec.real = sec.real, xsec.rows = sec.rows;
      std::int64_t nc = 0, ni = 0;
      for (std::size_t pi = 0; pi < sec.pairs.size(); ++pi) {
        GramExact::Pair xp;
        xp.i = sec.pairs[pi].i, xp.j = sec.pairs[pi].j;
        xp.entries.resize(sec.pairs[pi].entries.size());
        const std::size_t e0 = base[b][sc * sec.pairs.size() + pi];
        for (std::size_t e = 0; e < xp.entries.size(); ++e) {
          ExactEntry& E = acc[b][e0 + e];
          xp.entries[e].reserve(E.keys.size());
          for (std::size_t j = 0; j < E.keys.size(); ++j) {
            if (ExactEntry::is_open(E.code[j])) throw std::logic_error("gram exact: a coefficient not final at the end");
            exact::QI v = E.value(j);
            if (v.is_zero()) continue;
            ++nc;
            if (!v.is_real()) ++ni;
            xp.entries[e].emplace_back(E.keys[j], std::move(v));
          }
          E = ExactEntry();  // its memory goes as the output grows
        }
        xsec.pairs.push_back(std::move(xp));
      }
      out[b].sectors[sc] = std::move(xsec);
      final_coefficients += nc, final_imaginary += ni;
    }
  });
  xs.coefficients += final_coefficients.load(), xs.imaginary += final_imaginary.load();
  if (stats) *stats = std::move(xs);
  return out;
}

}  // namespace mqm::plan
