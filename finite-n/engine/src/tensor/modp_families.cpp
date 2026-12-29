#include "tensor/modp_families.h"

#include <algorithm>
#include <set>
#include <cstdlib>
#include <map>
#include <stdexcept>
#include <string>

#include "tensor/modp_primitives.h"
#include "tensor/clifford.h"

namespace mqm::modp {
namespace {

template <class T>
void shuffle(std::vector<T>& v, Rng& rng) {
  for (std::size_t k = v.size(); k > 1; --k) std::swap(v[k - 1], v[rng.below(k)]);
}

Tensor unit_node(const Fp& f, int label) { return Tensor{{label}, {1}, {1 % f.p}}; }


// A subgroup state's restricted factor (group::Restriction, docs/DESIGN.md §6.3): per block of the vector, its projector
// P_b = B^T (B B^T)^-1 B and, for a block of dimension k <= kMaxVolume, its volume form eps_b(v_1, ..., v_k) =
// det(B v_1, ..., B v_k) (a 1-dimensional block's is its basis vector). With the full group's gamma chains and metric
// they span the subgroup's invariant tensors (first fundamental theorem for each block's rotations; an odd-dimensional
// Spin(d) needs no epsilon beyond them). Cached per thread by the field and the bases.
constexpr int kMaxVolume = 4;  // eps of a larger block is a dense node of d^k entries (not built: such sectors fail loudly)

struct BlockTensors {
  int dim = 0;
  Tensor projector;  // labels (0, 1)
  Tensor gamma;      // Spin(d): Gamma with its vector index projected onto the block, Gamma_b = Gamma P_b; labels (0, 1, 2)
  Tensor volume;     // labels (0, ..., dim - 1); empty when dim > kMaxVolume
};

const std::vector<BlockTensors>& block_tensors(const Fp& f, const group::GroupFactor& g, const group::Restriction& r) {
  thread_local std::map<std::string, std::vector<BlockTensors>> cache;
  // the field (p and its square root of -1), d, and every block's basis vectors with the blocks' boundaries (without them
  // the splits {8, 1} and {3, 6} of the same standard basis shared one entry: measured, one process planning both read
  // the other's blocks)
  std::string key = std::to_string(f.p) + ':' + std::to_string(f.i) + ':' + std::to_string(g.n);
  for (const auto& basis : r.bases) {
    key += '#';
    for (const auto& v : basis) {
      key += '|';
      for (const exact::Rational& x : v) key += x.str() + ',';
    }
  }
  const auto it = cache.find(key);
  if (it != cache.end()) return it->second;
  if (r.bases.size() != r.blocks.size())
    throw std::invalid_argument("modp::random_member: a restricted " + group::display_name(g) + " without its block bases");
  const int d = g.n;
  std::vector<BlockTensors> out;
  for (const auto& basis : r.bases) {
    const int k = static_cast<int>(basis.size());
    std::vector<std::vector<std::uint64_t>> B(static_cast<std::size_t>(k), std::vector<std::uint64_t>(static_cast<std::size_t>(d)));
    for (int i = 0; i < k; ++i)
      for (int a = 0; a < d; ++a) B[i][a] = f.from_rational(basis[static_cast<std::size_t>(i)][static_cast<std::size_t>(a)]);
    // G = B B^T and its inverse (Gauss-Jordan modulo p)
    std::vector<std::vector<std::uint64_t>> G(static_cast<std::size_t>(k), std::vector<std::uint64_t>(2 * static_cast<std::size_t>(k), 0));
    for (int i = 0; i < k; ++i) {
      for (int j = 0; j < k; ++j)
        for (int a = 0; a < d; ++a) G[i][j] = f.add(G[i][j], f.mul(B[i][a], B[j][a]));
      G[i][k + i] = 1;
    }
    for (int c = 0; c < k; ++c) {
      int piv = c;
      while (piv < k && G[piv][c] == 0) ++piv;
      if (piv == k) throw std::invalid_argument("modp::random_member: a degenerate block basis");
      std::swap(G[piv], G[c]);
      const std::uint64_t iv = f.inv(G[c][c]);
      for (auto& x : G[c]) x = f.mul(x, iv);
      for (int i = 0; i < k; ++i) {
        if (i == c || G[i][c] == 0) continue;
        const std::uint64_t m = G[i][c];
        for (int j = 0; j < 2 * k; ++j) G[i][j] = f.sub(G[i][j], f.mul(m, G[c][j]));
      }
    }
    BlockTensors t;
    t.dim = k;
    t.projector = Tensor{{0, 1}, {d, d}, std::vector<std::uint64_t>(static_cast<std::size_t>(d) * d, 0)};
    for (int a = 0; a < d; ++a)
      for (int b = 0; b < d; ++b) {
        std::uint64_t s = 0;
        for (int i = 0; i < k; ++i)
          for (int j = 0; j < k; ++j) s = f.add(s, f.mul(B[i][a], f.mul(G[i][k + j], B[j][b])));
        t.projector.data[static_cast<std::size_t>(a) * d + b] = s;
      }
    if (g.type == group::GroupType::spin) {
      const Tensor full = gamma(f, d, 0, 1, 2);  // labels (I, alpha, beta), dims (d, s, s)
      const std::size_t ss = full.data.size() / static_cast<std::size_t>(d);
      t.gamma = Tensor{{0, 1, 2}, full.dims, std::vector<std::uint64_t>(full.data.size(), 0)};
      for (int i = 0; i < d; ++i)
        for (int j = 0; j < d; ++j) {
          const std::uint64_t pij = t.projector.data[static_cast<std::size_t>(i) * d + j];
          if (!pij) continue;
          for (std::size_t e = 0; e < ss; ++e) {
            const std::uint64_t gv = full.data[static_cast<std::size_t>(j) * ss + e];
            if (gv) t.gamma.data[static_cast<std::size_t>(i) * ss + e] = f.add(t.gamma.data[static_cast<std::size_t>(i) * ss + e], f.mul(pij, gv));
          }
        }
    }
    if (k <= kMaxVolume) {
      std::vector<int> labels(static_cast<std::size_t>(k)), dims(static_cast<std::size_t>(k), d);
      for (int i = 0; i < k; ++i) labels[static_cast<std::size_t>(i)] = i;
      t.volume = Tensor{labels, dims, {}};
      t.volume.data.assign(t.volume.size(), 0);
      // entry (a_1, ..., a_k) = det [B[i][a_j]]: a sum over permutations of the rows
      std::vector<int> idx(static_cast<std::size_t>(k), 0), perm(static_cast<std::size_t>(k));
      for (std::size_t lin = 0; lin < t.volume.data.size(); ++lin) {
        std::size_t rest = lin;
        for (int j = k - 1; j >= 0; --j) idx[static_cast<std::size_t>(j)] = static_cast<int>(rest % d), rest /= d;
        for (int i = 0; i < k; ++i) perm[static_cast<std::size_t>(i)] = i;
        std::uint64_t det = 0;
        do {
          int inversions = 0;
          for (int a = 0; a < k; ++a)
            for (int b = a + 1; b < k; ++b) inversions += perm[static_cast<std::size_t>(a)] > perm[static_cast<std::size_t>(b)];
          std::uint64_t term = 1;
          for (int j = 0; j < k && term; ++j) term = f.mul(term, B[perm[static_cast<std::size_t>(j)]][idx[static_cast<std::size_t>(j)]]);
          det = inversions % 2 ? f.sub(det, term) : f.add(det, term);
        } while (std::next_permutation(perm.begin(), perm.end()));
        t.volume.data[lin] = det;
      }
    }
    out.push_back(std::move(t));
  }
  return cache.emplace(key, std::move(out)).first->second;
}

Tensor relabel(Tensor t, const std::vector<int>& labels) {
  t.labels = labels;
  return t;
}

// A chain's element of the Spin(d) commutant (modp::spin_commutant; 0 is the identity): the identity with probability
// 1/2, else a uniform other element. Nothing is drawn when the commutant is the scalars (a real module, e.g. d = 9), so
// such factors draw exactly as without it.
int draw_commutant(int size, Rng& rng) {
  return size > 1 && rng.below(2) ? 1 + static_cast<int>(rng.below(static_cast<std::uint64_t>(size - 1))) : 0;
}

// The start of the chain from spinor end la to lb: the commutant element m (when m != 0) from la to a fresh label, or to lb
// when the chain has no gamma; with neither, the spinor metric. Returns the label the gammas start from.
int open_chain(const Fp& f, const group::GroupFactor& g, int m, int la, int lb, bool no_gamma, int& next_label,
               std::vector<Tensor>& nodes) {
  if (no_gamma) {
    nodes.push_back(m ? spin_commutant(f, g.n, m, la, lb) : metric(f, g, group::RepKind::spinor, exact::Rational(0), la, lb));
    return lb;
  }
  if (!m) return la;
  const int next = next_label++;
  nodes.push_back(spin_commutant(f, g.n, m, la, next));
  return next;
}

// A restricted factor's member (a subgroup state): a vector line is unprojected or carries one block, its colour (a
// volume form's legs their own block); gamma matrices take the line's projected index directly (one node, Gamma_b =
// Gamma P_b), and lines pair only with compatible partners (P_b, or the metric between unprojected lines). Measured on
// the first construction (projector nodes inserted at random, partners chosen blindly): a {3, 6} split's level-7 keys
// took 39.9 s, most of it on extra nodes and on draws pairing a volume form with the other block (zero).
bool member_coloured(const Fp& f, const group::GroupFactor& g, const std::vector<int>& slot_lines,
                     const std::vector<int>& spinors, const std::vector<BlockTensors>& blocks, Rng& rng,
                     int& next_label, std::vector<Tensor>& nodes) {
  constexpr std::size_t kFull = static_cast<std::size_t>(-1);  // an unprojected line: the full metric or Gamma
  struct Line {
    int label;
    std::size_t block;  // kFull, or the block it is projected onto
  };
  const std::size_t nb = blocks.size();
  // a slot line or a link: unprojected with probability 1/2, else projected onto a uniform block (measured: projecting
  // every line makes some needed colourings rare, e.g. five lines all in one block at (1/2)^5)
  // TEMP experiment (local/d6-excited): MQM_RES_PROJ=k projects a line k times in 8; MQM_RES_VOL=n draws below(n) volume
  // copies of a block (below(n + 1) for a line block)
  static const std::uint64_t proj8 = std::getenv("MQM_RES_PROJ") ? std::strtoull(std::getenv("MQM_RES_PROJ"), nullptr, 10) : 4;
  static const std::uint64_t vol_n = std::getenv("MQM_RES_VOL") ? std::strtoull(std::getenv("MQM_RES_VOL"), nullptr, 10) : 2;
  const auto colour = [&]() { return rng.below(8) < proj8 ? static_cast<std::size_t>(rng.below(nb)) : kFull; };
  std::vector<Line> lines;
  for (const int l : slot_lines) lines.push_back(Line{l, colour()});
  for (std::size_t b = 0; b < nb; ++b) {
    if (blocks[b].dim > kMaxVolume) continue;
    const std::uint64_t copies = rng.below(blocks[b].dim == 1 ? vol_n + 1 : vol_n);
    for (std::uint64_t c = 0; c < copies; ++c) {
      std::vector<int> legs(static_cast<std::size_t>(blocks[b].dim));
      for (int& l : legs) l = next_label++, lines.push_back(Line{l, b});
      nodes.push_back(relabel(blocks[b].volume, legs));
    }
  }
  std::vector<int> spi = spinors;
  shuffle(spi, rng);
  const std::size_t chains = spi.size() / 2;
  std::vector<std::vector<Line>> chain_idx(chains);
  std::vector<Line> pool;
  for (const Line& l : lines) {
    if (chains && rng.below(2)) chain_idx[rng.below(chains)].push_back(l);
    else pool.push_back(l);
  }
  if (pool.size() % 2) {
    if (!chains) return false;
    chain_idx[rng.below(chains)].push_back(pool.back());
    pool.pop_back();
  }
  if (chains >= 2) {
    // up to two links per chain: projected links are not Fierz-redundant (four spinors under a {3, 6} split need three)
    const std::uint64_t links = rng.below(2 * chains + 1);
    for (std::uint64_t k = 0; k < links; ++k) {
      const std::size_t a = rng.below(chains);
      std::size_t c2 = rng.below(chains - 1);
      if (c2 >= a) ++c2;
      const Line l{next_label++, colour()};
      chain_idx[a].push_back(l);
      chain_idx[c2].push_back(l);
    }
  }
  const int commutant_size = chains ? spin_commutant_size(g.n) : 1;
  for (std::size_t c = 0; c < chains; ++c) {
    std::vector<Line>& idx = chain_idx[c];
    shuffle(idx, rng);
    const int la = spi[2 * c], lb = spi[2 * c + 1];
    int prev = open_chain(f, g, draw_commutant(commutant_size, rng), la, lb, idx.empty(), next_label, nodes);
    for (std::size_t k = 0; k < idx.size(); ++k) {
      const int next = (k + 1 == idx.size()) ? lb : next_label++;
      nodes.push_back(idx[k].block == kFull ? gamma(f, g.n, idx[k].label, prev, next)
                                            : relabel(blocks[idx[k].block].gamma, {idx[k].label, prev, next}));
      prev = next;
    }
  }
  // the pool paired at random among compatible partners (the same block, or either line unprojected: two different
  // blocks would give zero), by the projector of the pair's block or the metric
  shuffle(pool, rng);
  std::vector<char> used(pool.size(), 0);
  for (std::size_t i = 0; i < pool.size(); ++i) {
    if (used[i]) continue;
    used[i] = 1;
    std::vector<std::size_t> partners;
    for (std::size_t j = i + 1; j < pool.size(); ++j)
      if (!used[j] && (pool[i].block == kFull || pool[j].block == kFull || pool[i].block == pool[j].block)) partners.push_back(j);
    if (partners.empty()) return false;
    const std::size_t j = partners[rng.below(partners.size())];
    used[j] = 1;
    const std::size_t b = pool[i].block != kFull ? pool[i].block : pool[j].block;
    nodes.push_back(b == kFull ? metric(f, g, group::RepKind::vector, exact::Rational(0), pool[i].label, pool[j].label)
                               : relabel(blocks[b].projector, {pool[i].label, pool[j].label}));
  }
  return true;
}

// Spin(d) or SO(d) (docs/KEYS.md "families", so_spin). A spanning set of the invariants: the spinor ends paired into
// chains Gamma[I_1] ... Gamma[I_k] M with M an element of the Spin(d) commutant (modp::spin_commutant, the identity
// half the time), every vector line (a vector slot or a chain index) contracted by the metric, and at most one epsilon
// over d vector slots. Why this spans: End(S) is spanned by the chains times the commutant (the module's Clifford image
// times the Spin(d) commutant, for real, complex and quaternionic modules alike; tests/unit/tensor checks it for
// d = 1..9), so the invariants on spinor pairs and vectors are those of SO(d) on vectors and chain indices: metrics and at
// most one epsilon (first fundamental theorem). An epsilon with a leg on a chain index is not needed: it moves into
// that chain as the orientation Gamma[1] ... Gamma[d] (Gamma^[I_1..I_k] eps_{I_1..I_k J_1..J_m} is Gamma^[J_1..J_m]
// times the orientation, up to a factor), which is an element of the commutant, and its other legs become chain indices.
// Half spinors enter through their inclusion into the whole module; a commutant index, on which Spin(d) acts trivially,
// takes a unit vector (one random component).
bool member_orthogonal(const Fp& f, const group::GroupFactor& g, const std::vector<Slot>& slots, Rng& rng,
                       int& next_label, std::vector<Tensor>& nodes, const group::Restriction* res, bool tail_shapes) {
  std::vector<int> vec;  // vector slot labels
  std::vector<int> spi;  // spinor ends: whole-module labels
  for (const Slot& s : slots) {
    switch (s.kind) {
      case group::RepKind::vector: vec.push_back(s.label); break;
      case group::RepKind::spinor: spi.push_back(s.label); break;
      case group::RepKind::spinor_plus:
      case group::RepKind::spinor_minus: {
        if (g.type != group::GroupType::spin)
          throw std::invalid_argument("modp::random_member: spinors of " + group::display_name(g));
        const int whole = next_label++;
        nodes.push_back(spinor_half(f, g.n, s.kind == group::RepKind::spinor_plus ? 1 : -1, s.label, whole));
        spi.push_back(whole);
        break;
      }
      case group::RepKind::commutant: {
        const int k = group::dimension(g, group::RepKind::commutant);
        if (k == 0) return false;
        Tensor t{{s.label}, {k}, std::vector<std::uint64_t>(static_cast<std::size_t>(k), 0)};
        t.data[rng.below(static_cast<std::uint64_t>(k))] = 1;
        nodes.push_back(std::move(t));
        break;
      }
      default:
        throw std::invalid_argument("modp::random_member: " + group::display_name(g) +
                                    " slots of this representation kind are not supported yet");
    }
  }
  if (spi.size() % 2) return false;
  if (!spi.empty() && g.type != group::GroupType::spin)
    throw std::invalid_argument("modp::random_member: spinors of " + group::display_name(g));
  if (res) return member_coloured(f, g, vec, spi, block_tensors(f, g, *res), rng, next_label, nodes);
  const int d = g.n;
  // an epsilon over d vector slots chosen at random, half the time when one can be needed: d or more vector slots, an even
  // number of them left for the metrics, and no spinor ends (with spinors it moves into a chain as the orientation, see
  // above). Measured: drawn whenever there were d vector slots, half of the draws in SU(2) L13's multiplier spaces with
  // nine or more vector slots were redundant (spinors) or failed (an odd remainder); three grids grew (17 x 17 -> 40 x 40
  // in one), +4.3 s of certification and +190 MiB at the peak against the families without epsilon.
  if (spi.empty() && static_cast<int>(vec.size()) >= d && (vec.size() - static_cast<std::size_t>(d)) % 2 == 0 &&
      rng.below(2)) {
    for (std::size_t k = 0; k < static_cast<std::size_t>(d); ++k)
      std::swap(vec[k], vec[k + rng.below(vec.size() - k)]);
    const std::vector<int> legs(vec.begin(), vec.begin() + d);
    vec.erase(vec.begin(), vec.begin() + d);
    const std::vector<Tensor> eps = epsilon(f, d, legs, next_label);
    nodes.insert(nodes.end(), eps.begin(), eps.end());
  }
  shuffle(spi, rng);
  const std::size_t chains = spi.size() / 2;
  // vector indices of each chain: slot labels, then internal links (a fresh label in two chains); a coin per vector line
  // (measured: drawing the shape uniformly first finds a large sector's last keys sooner, but costs the unrestricted
  // Spin(9) x SU(N) keys 2-4x at levels 8-10 through costlier draws; mixed probes in plan::certify_basis_pivots fixed
  // that tail instead)
  std::vector<std::vector<int>> chain_idx(chains);
  std::vector<int> pool;
  // the tail shapes (random_member's `tail_shapes`, modp_families.h): a vector line into a chain 3 times in 4 and up to
  // tail_links x chains links. TEMP experiment switch MQM_FAMILY_TAIL=k draws every member so (k links per chain).
  static const int forced_links = std::getenv("MQM_FAMILY_TAIL") ? std::atoi(std::getenv("MQM_FAMILY_TAIL")) : 0;
  // TEMP experiment: the two parts of the tail shapes alone -- MQM_FAMILY_TAIL_VEC=1 (vector lines into chains 3 in 4,
  // ordinary links), MQM_FAMILY_TAIL_LINKS=k (up to k x chains links, ordinary vector lines)
  static const bool vec_only = std::getenv("MQM_FAMILY_TAIL_VEC") != nullptr;
  static const int links_only = std::getenv("MQM_FAMILY_TAIL_LINKS") ? std::atoi(std::getenv("MQM_FAMILY_TAIL_LINKS")) : 0;
  const int tail_links = forced_links ? forced_links : tail_shapes ? 2 : links_only;
  const bool tail_vec = forced_links || tail_shapes || vec_only;
  for (const int v : vec) {
    if (chains && (tail_vec ? rng.below(4) != 0 : rng.below(2) != 0)) chain_idx[rng.below(chains)].push_back(v);
    else pool.push_back(v);
  }
  if (pool.size() % 2) {
    if (!chains) return false;
    chain_idx[rng.below(chains)].push_back(pool.back());
    pool.pop_back();
  }
  if (chains >= 2) {
    // at most one link per chain: more are Fierz-redundant for the full Spin(d) (measured: allowing two per chain slows
    // the Spin(9) x SU(N) keys 3-10x)
    const std::uint64_t links = rng.below((tail_links ? static_cast<std::uint64_t>(tail_links) * chains : chains) + 1);
    // TEMP experiment (2026-10-08): MQM_FAMILY_REPEAT=1 keeps the ordinary number of links but joins each later link to
    // the previous pair of chains half the time (several links on one pair: the Gamma^(2..4) bilinear contractions), to
    // reach X^2 psi^8's last keys without the tail shapes' longer chains on every draw
    static const bool repeat = std::getenv("MQM_FAMILY_REPEAT") != nullptr;
    std::size_t pa = 0, pb = 0;
    for (std::uint64_t k = 0; k < links; ++k) {
      if (repeat && k > 0 && rng.below(2)) {
        const int l = next_label++;
        chain_idx[pa].push_back(l);
        chain_idx[pb].push_back(l);
        continue;
      }
      const std::size_t a = rng.below(chains);
      std::size_t b = rng.below(chains - 1);
      if (b >= a) ++b;
      pa = a, pb = b;
      const int l = next_label++;
      chain_idx[a].push_back(l);
      chain_idx[b].push_back(l);
    }
  }
  const int commutant_size = chains ? spin_commutant_size(d) : 1;
  for (std::size_t c = 0; c < chains; ++c) {
    std::vector<int>& idx = chain_idx[c];
    shuffle(idx, rng);
    const int la = spi[2 * c], lb = spi[2 * c + 1];
    int prev = open_chain(f, g, draw_commutant(commutant_size, rng), la, lb, idx.empty(), next_label, nodes);
    for (std::size_t k = 0; k < idx.size(); ++k) {
      const int next = (k + 1 == idx.size()) ? lb : next_label++;
      nodes.push_back(gamma(f, d, idx[k], prev, next));
      prev = next;
    }
  }
  shuffle(pool, rng);
  for (std::size_t k = 0; k + 1 < pool.size(); k += 2)
    nodes.push_back(metric(f, g, group::RepKind::vector, exact::Rational(0), pool[k], pool[k + 1]));
  return true;
}

// SU(n) or U(n): adjoints in trace cycles and in open chains between a fundamental and an antifundamental.
bool member_unitary(const Fp& f, const group::GroupFactor& g, const std::vector<Slot>& slots, Rng& rng, int& next_label,
                    std::vector<Tensor>& nodes) {
  std::vector<int> adj, fund, anti;
  for (const Slot& s : slots) {
    if (s.kind == group::RepKind::adjoint) adj.push_back(s.label);
    else if (s.kind == group::RepKind::fundamental) fund.push_back(s.label);
    else if (s.kind == group::RepKind::antifundamental) anti.push_back(s.label);
    else
      throw std::invalid_argument("modp::random_member: " + group::display_name(g) +
                                  " slots of this representation kind are not supported yet");
  }
  const bool traceless = g.type == group::GroupType::su;
  const int n = g.n;
  // Baryonic members (SU(n) only; eps is invariant because det U = 1): when the fundamentals outnumber the
  // antifundamentals by k n, k epsilons take the chains' missing right ends (left ends when the antifundamentals are more);
  // a pair of opposite epsilons is a sum of products of deltas, so the smallest k spans. U(n) has no such invariant.
  std::vector<std::vector<int>> eps_legs;
  bool legs_on_anti = false;  // the epsilons take the chains' right ends (more fundamentals), else their left ends
  if (fund.size() != anti.size()) {
    const std::size_t d = fund.size() > anti.size() ? fund.size() - anti.size() : anti.size() - fund.size();
    if (!traceless || d % static_cast<std::size_t>(n) != 0) return false;
    legs_on_anti = fund.size() > anti.size();
    std::vector<int>& fewer = legs_on_anti ? anti : fund;
    for (std::size_t e = 0; e < d / static_cast<std::size_t>(n); ++e) {
      std::vector<int> legs;
      for (int k = 0; k < n; ++k) legs.push_back(next_label++);
      fewer.insert(fewer.end(), legs.begin(), legs.end());
      eps_legs.push_back(std::move(legs));
    }
  }
  for (int attempt = 0; attempt < 64; ++attempt) {
    std::vector<int> a = adj;
    shuffle(a, rng);
    shuffle(anti, rng);
    // open chains: chain c runs fund[c] -> (some adjoints) -> anti[c]; the rest of the adjoints form cycles (a coin per
    // adjoint, then successive cuts: see member_orthogonal for the measured alternative)
    const std::size_t open = fund.size();
    std::vector<std::vector<int>> chain(open);
    std::vector<int> rest;
    for (int x : a) {
      if (open && rng.below(2)) chain[rng.below(open)].push_back(x);
      else rest.push_back(x);
    }
    // cycles: cut `rest` (already shuffled) into random lengths, each >= 2 when traceless
    std::vector<std::vector<int>> cycles;
    std::size_t k = 0;
    bool ok = true;
    while (k < rest.size()) {
      const std::size_t left = rest.size() - k;
      std::size_t len = 1 + rng.below(left);
      if (traceless && len == 1) len = (left >= 2) ? 2 : 1;
      if (traceless && left - len == 1) len = left;  // never leave a lone adjoint at the end
      if (traceless && len == 1) {
        ok = false;
        break;
      }
      cycles.emplace_back(rest.begin() + static_cast<std::ptrdiff_t>(k), rest.begin() + static_cast<std::ptrdiff_t>(k + len));
      k += len;
    }
    if (!ok) continue;
    if (!eps_legs.empty()) {
      // each epsilon's legs on chains of pairwise different lengths where the chains allow: legs on two chains that the
      // symmetrization of identical letters can exchange make the member vanish, and chains of different lengths never
      // are exchanged (measured: SU(2) spin 3 from Sym^6 F, three epsilons on randomly ended chains, certification
      // stalled with no nonzero member in 240 draws)
      std::vector<int>& side = legs_on_anti ? anti : fund;
      std::set<int> legs_all;
      for (const auto& legs : eps_legs) legs_all.insert(legs.begin(), legs.end());
      std::vector<int> real;
      for (const int l : side)
        if (!legs_all.count(l)) real.push_back(l);
      shuffle(real, rng);
      std::vector<std::size_t> free_chains(open);
      for (std::size_t c = 0; c < open; ++c) free_chains[c] = c;
      shuffle(free_chains, rng);
      std::vector<int> assigned(open, -1);
      for (const auto& legs : eps_legs) {
        std::vector<std::size_t> pick;
        std::set<std::size_t> lengths;
        for (const std::size_t c : free_chains)
          if (pick.size() < legs.size() && lengths.insert(chain[c].size()).second) pick.push_back(c);
        for (const std::size_t c : free_chains)  // too few distinct lengths: any chains
          if (pick.size() < legs.size() && std::find(pick.begin(), pick.end(), c) == pick.end()) pick.push_back(c);
        for (std::size_t k = 0; k < legs.size(); ++k) assigned[pick[k]] = legs[k];
        std::vector<std::size_t> rest_chains;
        for (const std::size_t c : free_chains)
          if (std::find(pick.begin(), pick.end(), c) == pick.end()) rest_chains.push_back(c);
        free_chains = std::move(rest_chains);
      }
      for (std::size_t k = 0; k < free_chains.size(); ++k) assigned[free_chains[k]] = real[k];
      side.assign(assigned.begin(), assigned.end());
    }
    for (const auto& cyc : cycles) {
      const int first = next_label;
      next_label += static_cast<int>(cyc.size());
      for (std::size_t j = 0; j < cyc.size(); ++j)
        nodes.push_back(adjoint_in_defining(f, g, cyc[j], first + static_cast<int>(j),
                                            first + static_cast<int>((j + 1) % cyc.size())));
    }
    for (std::size_t c = 0; c < open; ++c) {
      if (chain[c].empty()) {
        nodes.push_back(metric(f, g, group::RepKind::fundamental, exact::Rational(0), fund[c], anti[c]));
        continue;
      }
      // fund index i0 -- T_{a1}(i0, i1) -- ... -- T_{ak}(i_{k-1}, i_k) -- anti; the defining indices meet the fundamental
      // and antifundamental slots through the metric pairing (delta)
      int prev = fund[c];
      for (std::size_t j = 0; j < chain[c].size(); ++j) {
        const int next = (j + 1 == chain[c].size()) ? anti[c] : next_label++;
        nodes.push_back(adjoint_in_defining(f, g, chain[c][j], prev, next));
        prev = next;
      }
    }
    for (const std::vector<int>& legs : eps_legs) {
      std::vector<Tensor> e = epsilon(f, n, legs, next_label);
      for (Tensor& t : e) nodes.push_back(std::move(t));
    }
    return true;
  }
  return false;
}

}  // namespace

bool random_member(const Fp& f, const group::GroupFactor& g, const std::vector<Slot>& slots, Rng& rng, int& next_label,
                   std::vector<Tensor>& nodes, const group::Restriction* restriction, bool tail_shapes) {
  if (slots.empty()) return true;
  if (restriction && g.type != group::GroupType::spin && g.type != group::GroupType::so)
    throw std::invalid_argument("modp::random_member: a restriction of " + group::display_name(g));
  switch (g.type) {
    case group::GroupType::spin:
    case group::GroupType::so:
      return member_orthogonal(f, g, slots, rng, next_label, nodes, restriction, tail_shapes);
    case group::GroupType::su:
    case group::GroupType::u:
      return member_unitary(f, g, slots, rng, next_label, nodes);
    case group::GroupType::u1:
      for (const Slot& s : slots) nodes.push_back(unit_node(f, s.label));
      return true;
    case group::GroupType::sp:
      break;
  }
  throw std::invalid_argument("modp::random_member: " + group::display_name(g) + " is not supported yet");
}

}  // namespace mqm::modp
