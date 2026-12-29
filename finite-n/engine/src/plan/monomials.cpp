#include "plan/monomials.h"

#include <flint/nmod_mat.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <functional>
#include <map>
#include <numeric>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <thread>
#include <type_traits>

#include <unistd.h>

#include "exact/parallel.h"
#include "plan/factored.h"
#include "plan/modinv.h"
#include "plan/symmetries.h"
#include "tensor/modp_primitives.h"

namespace mqm::plan {
namespace {

thread_local std::uint64_t t_steps = 0;  // monomial_steps()
// The most slot assignments a large piece remembers (MonomialNetwork::entry): the pivot certification keeps every
// member's network for a whole sector, and unbounded memos passed 8 GB on a four-spinor sector of rank 138.
constexpr std::size_t kMemoCap = std::size_t{1} << 14;

int find_root(std::vector<int>& parent, int x) {
  while (parent[x] != x) x = parent[x] = parent[parent[x]];
  return x;
}

}  // namespace

double arrangements(const Monomial& m) {
  double total = 1;
  for (const auto& comps : m.comps) {
    double fact = 1;
    for (std::size_t k = 2; k <= comps.size(); ++k) fact *= static_cast<double>(k);
    std::size_t run = 1;
    for (std::size_t k = 1; k <= comps.size(); ++k) {
      if (k < comps.size() && comps[k] == comps[k - 1]) {
        ++run;
        continue;
      }
      for (std::size_t q = 2; q <= run; ++q) fact /= static_cast<double>(q);
      run = 1;
    }
    total *= fact;
  }
  return total;
}

void monomial_caps(const modp::Fp& f, const Plan& plan, const SectorLayout& lay, const std::vector<int>& letters,
                   const Monomial& q, int& next, std::vector<modp::Tensor>& nodes) {
  for (int L : letters) {
    const std::vector<int>& comps = q.comps[static_cast<std::size_t>(L)];
    const int k = static_cast<int>(comps.size());
    const std::vector<int> dims = letter_dims(plan, L);
    std::size_t d = 1;
    for (int x : dims) d *= static_cast<std::size_t>(x);
    int positions = 0;
    for (const auto& pos : lay.positions) positions += pos.letter == L ? 1 : 0;
    if (positions != k) throw std::invalid_argument("monomial_caps: the monomial's count of a letter differs from the layout's");
    std::vector<int> sel;
    for (const auto& pos : lay.positions) {
      if (pos.letter != L) continue;
      modp::Tensor t{pos.labels, dims, {}};
      if (k > 1) t.labels.push_back(next), t.dims.push_back(k), sel.push_back(next++);
      t.data.assign(d * static_cast<std::size_t>(k), 0);
      for (int a = 0; a < k; ++a) t.data[static_cast<std::size_t>(comps[static_cast<std::size_t>(a)]) * static_cast<std::size_t>(k) + static_cast<std::size_t>(a)] = 1;
      nodes.push_back(std::move(t));
    }
    if (k < 2) continue;
    if (plan.letters[static_cast<std::size_t>(L)].fermion) {
      for (modp::Tensor& e : modp::epsilon(f, k, sel, next)) nodes.push_back(std::move(e));
      continue;
    }
    // the permanent counts an arrangement once per ordering of equal components
    std::uint64_t mult = 1;
    for (int a = 1, run = 1; a <= k; ++a) {
      if (a < k && comps[static_cast<std::size_t>(a)] == comps[static_cast<std::size_t>(a - 1)]) {
        mult = f.mul(mult, static_cast<std::uint64_t>(++run));
        continue;
      }
      run = 1;
    }
    std::vector<modp::Tensor> perm = modp::permanent(f, k, sel, next);
    if (mult != 1) {
      const std::uint64_t inv = f.inv(mult);
      for (auto& x : perm[0].data) x = f.mul(x, inv);
    }
    for (modp::Tensor& e : perm) nodes.push_back(std::move(e));
  }
}

namespace {

// The sparse join of a piece: its nodes in an order where each next node has the most labels already known (slots or
// labels set by earlier nodes), each node's nonzero entries indexed by the values of those known labels.
// With `known_mask`, only the slots whose bit is set are known at the start; the others are set by the nodes like
// internal labels (the assignment keeps the slots first either way).
template <class Piece, class Step>
void build_join_into(const Piece& piece, std::uint64_t known_mask, std::vector<Step>& steps, std::vector<int>& all_labels) {
  std::map<int, int> at;  // label -> slot of the assignment
  for (int l : piece.labels) at.emplace(l, static_cast<int>(at.size()));
  all_labels = piece.labels;
  for (const auto& n : piece.nodes)
    for (int l : n.labels)
      if (!at.count(l)) at.emplace(l, static_cast<int>(at.size())), all_labels.push_back(l);
  std::vector<char> known(at.size(), 0);
  for (std::size_t s = 0; s < piece.labels.size(); ++s) known[s] = (known_mask >> s) & 1u ? 1 : 0;
  std::vector<char> done(piece.nodes.size(), 0);
  for (std::size_t round = 0; round < piece.nodes.size(); ++round) {
    int best = -1, best_known = -1;
    std::size_t best_nz = 0;
    for (std::size_t i = 0; i < piece.nodes.size(); ++i) {
      if (done[i]) continue;
      int k = 0;
      for (int l : piece.nodes[i].labels) k += known[static_cast<std::size_t>(at.at(l))] ? 1 : 0;
      std::size_t nz = 0;
      for (auto v : piece.nodes[i].data) nz += v != 0;
      if (k > best_known || (k == best_known && nz < best_nz)) best = static_cast<int>(i), best_known = k, best_nz = nz;
    }
    done[static_cast<std::size_t>(best)] = 1;
    const modp::Tensor& n = piece.nodes[static_cast<std::size_t>(best)];
    Step st;
    std::vector<int> kpos, fpos;
    for (std::size_t q = 0; q < n.labels.size(); ++q) {
      const int a = at.at(n.labels[q]);
      if (known[static_cast<std::size_t>(a)]) {
        st.known_at.push_back(a);
        st.known_dims.push_back(n.dims[q]);
        kpos.push_back(static_cast<int>(q));
      } else {
        st.fresh_at.push_back(a);
        fpos.push_back(static_cast<int>(q));
      }
    }
    // a label repeated within one node is set by its first place and checked at the others; the consistent nonzero
    // entries grouped by key (counting sort: entries in data order within a key)
    std::size_t keyspace = 1;
    for (int d : st.known_dims) keyspace *= static_cast<std::size_t>(d);
    std::vector<std::pair<std::size_t, std::size_t>> hits;  // (key, linear index)
    std::vector<int> idx(n.labels.size(), 0);
    for (std::size_t lin = 0; lin < n.data.size(); ++lin) {
      if (n.data[lin]) {
        bool consistent = true;
        for (std::size_t x = 0; x < n.labels.size() && consistent; ++x)
          for (std::size_t y = x + 1; y < n.labels.size(); ++y)
            if (n.labels[x] == n.labels[y] && idx[x] != idx[y]) consistent = false;
        if (consistent) {
          std::size_t key = 0;
          for (std::size_t q = 0; q < kpos.size(); ++q)
            key = key * static_cast<std::size_t>(st.known_dims[q]) + static_cast<std::size_t>(idx[static_cast<std::size_t>(kpos[q])]);
          hits.emplace_back(key, lin);
        }
      }
      for (int q = static_cast<int>(n.labels.size()) - 1; q >= 0; --q) {
        if (++idx[static_cast<std::size_t>(q)] < n.dims[static_cast<std::size_t>(q)]) break;
        idx[static_cast<std::size_t>(q)] = 0;
      }
    }
    st.offset.assign(keyspace + 1, 0);
    for (const auto& h : hits) ++st.offset[h.first + 1];
    for (std::size_t k = 0; k < keyspace; ++k) st.offset[k + 1] += st.offset[k];
    std::vector<std::uint32_t> next(st.offset.begin(), st.offset.end() - 1);
    st.fresh.assign(hits.size() * fpos.size(), 0);
    st.value.assign(hits.size(), 0);
    std::vector<std::size_t> stride(n.labels.size(), 1);
    for (int q = static_cast<int>(n.labels.size()) - 2; q >= 0; --q)
      stride[static_cast<std::size_t>(q)] = stride[static_cast<std::size_t>(q) + 1] * static_cast<std::size_t>(n.dims[static_cast<std::size_t>(q) + 1]);
    for (const auto& [key, lin] : hits) {
      const std::uint32_t e = next[key]++;
      for (std::size_t q = 0; q < fpos.size(); ++q) {
        const std::size_t ax = static_cast<std::size_t>(fpos[q]);
        st.fresh[e * fpos.size() + q] = static_cast<int>((lin / stride[ax]) % static_cast<std::size_t>(n.dims[ax]));
      }
      st.value[e] = n.data[lin];
    }
    for (int a : st.fresh_at) known[static_cast<std::size_t>(a)] = 1;
    steps.push_back(std::move(st));
  }
}

template <class Piece>
void build_join(Piece& piece) {
  build_join_into(piece, ~std::uint64_t{0}, piece.steps, piece.all_labels);
}

}  // namespace

MonomialNetwork::MonomialNetwork(const modp::Fp& f, const Plan& plan, const SectorLayout& lay,
                                 const std::vector<modp::Tensor>& nodes, std::size_t max_entries, bool partial,
                                 std::size_t dense_limit)
    : f_(&f) {
  dense_limit_ = dense_limit;
  const std::size_t L = plan.letters.size();
  part_dims_.resize(L);
  fermion_.resize(L);
  letter_size_.resize(L);
  for (std::size_t l = 0; l < L; ++l) {
    part_dims_[l] = letter_dims(plan, static_cast<int>(l));
    fermion_[l] = plan.letters[l].fermion ? 1 : 0;
    letter_size_[l] = 1;
    for (int d : part_dims_[l]) letter_size_[l] *= d;
  }
  // part_tab_: per (letter, part) the part's value of every component
  std::vector<std::vector<std::size_t>> tab_off(L);
  for (std::size_t l = 0; l < L; ++l) {
    const std::vector<int>& dims = part_dims_[l];
    for (std::size_t k = 0; k < dims.size(); ++k) {
      int div = 1;
      for (std::size_t q = dims.size() - 1; q > k; --q) div *= dims[q];
      tab_off[l].push_back(part_tab_.size());
      for (int comp = 0; comp < letter_size_[l]; ++comp) part_tab_.push_back((comp / div) % dims[k]);
    }
  }
  // the position slots
  std::map<int, std::pair<int, int>> slot;  // label -> (position, part)
  for (std::size_t p = 0; p < lay.positions.size(); ++p) {
    letter_of_.push_back(lay.positions[p].letter);
    for (std::size_t k = 0; k < lay.positions[p].labels.size(); ++k)
      slot[lay.positions[p].labels[k]] = {static_cast<int>(p), static_cast<int>(k)};
  }
  // pieces: nodes joined by the labels they share (a slot is on one node only)
  std::vector<int> parent(nodes.size());
  std::iota(parent.begin(), parent.end(), 0);
  std::map<int, int> first_node;
  std::map<int, int> slot_uses;
  for (std::size_t i = 0; i < nodes.size(); ++i)
    for (int l : nodes[i].labels) {
      if (slot.count(l)) {
        ++slot_uses[l];
        continue;
      }
      const auto it = first_node.find(l);
      if (it == first_node.end()) first_node[l] = static_cast<int>(i);
      else parent[find_root(parent, static_cast<int>(i))] = find_root(parent, it->second);
    }
  for (const auto& [l, ps] : slot)
    if (slot_uses[l] != 1 && !(partial && slot_uses[l] == 0))
      throw std::invalid_argument("MonomialNetwork: a position slot is on " + std::to_string(slot_uses[l]) + " nodes");
  std::map<int, std::vector<int>> groups;
  for (std::size_t i = 0; i < nodes.size(); ++i) groups[find_root(parent, static_cast<int>(i))].push_back(static_cast<int>(i));
  completes_at_.assign(lay.positions.size(), {});
  for (const auto& [root, members] : groups) {
    std::vector<modp::Tensor> net;
    std::vector<std::pair<std::pair<int, int>, int>> open;  // ((position, part), label)
    for (int i : members) {
      net.push_back(nodes[static_cast<std::size_t>(i)]);
      for (int l : nodes[static_cast<std::size_t>(i)].labels) {
        const auto s = slot.find(l);
        if (s != slot.end()) open.push_back({s->second, l});
      }
    }
    std::sort(open.begin(), open.end());
    if (open.empty()) {
      constant_ = f.mul(constant_, modp::contract_all(f, std::move(net)));
      continue;
    }
    Piece piece;
    std::vector<int> labels;
    std::size_t entries = 1;
    for (const auto& [pk, l] : open) {
      piece.slots.push_back(pk);
      labels.push_back(l);
      entries *= static_cast<std::size_t>(part_dims_[static_cast<std::size_t>(letter_of_[static_cast<std::size_t>(pk.first)])][static_cast<std::size_t>(pk.second)]);
    }
    (void)max_entries;
    piece.labels = labels;
    std::vector<int> sdims;
    for (const auto& pk : piece.slots)
      sdims.push_back(part_dims_[static_cast<std::size_t>(letter_of_[static_cast<std::size_t>(pk.first)])][static_cast<std::size_t>(pk.second)]);
    for (const auto& pk : piece.slots) {
      const auto& dims = part_dims_[static_cast<std::size_t>(letter_of_[static_cast<std::size_t>(pk.first)])];
      int div = 1;
      for (int q = static_cast<int>(dims.size()) - 1; q > pk.second; --q) div *= dims[static_cast<std::size_t>(q)];
      piece.slot_div.push_back(div);
      piece.slot_dim.push_back(dims[static_cast<std::size_t>(pk.second)]);
      piece.slot_off.push_back(tab_off[static_cast<std::size_t>(letter_of_[static_cast<std::size_t>(pk.first)])][static_cast<std::size_t>(pk.second)]);
    }
    piece.strides.assign(piece.slots.size(), 1);
    for (int k = static_cast<int>(piece.slots.size()) - 2; k >= 0; --k)
      piece.strides[static_cast<std::size_t>(k)] = piece.strides[static_cast<std::size_t>(k) + 1] * static_cast<std::size_t>(sdims[static_cast<std::size_t>(k) + 1]);
    piece.entries = entries;
    if (entries <= dense_limit_) {
      std::vector<modp::GTensor> g;
      for (modp::Tensor& t : net) g.push_back(modp::from_plain(t));
      piece.values = modp::gcontract_open(f, std::move(g), labels);
      piece.dense = true;
    } else {
      piece.nodes = std::move(net);
      build_join(piece);
    }
    int last = 0;
    for (const auto& pk : piece.slots) last = std::max(last, pk.first);
    completes_at_[static_cast<std::size_t>(last)].push_back(static_cast<int>(pieces_.size()));
    pieces_.push_back(std::move(piece));
  }
  // coefficient()'s order of the positions (monomials.h): the layout order unless MQM_COEFF_ORDER=pieces. Measured
  // 2026-11-24 (workstation D, SU(2) L12 from empty caches, 4 threads): the pieces' order changes nothing that matters (keys
  // 81 s against 75 s, rows evaluated in 93 s against 85 s), because the time of the fermion-heavy sectors is in the
  // dense points (modp::gpair_ordered), not here. Kept as a switch. nonzero_arrangements always takes the pieces' order.
  {
    static const bool layout_order = !(std::getenv("MQM_COEFF_ORDER") && std::string(std::getenv("MQM_COEFF_ORDER")) == "pieces");
    const std::size_t P = lay.positions.size();
    std::vector<std::vector<int>> piece_pos(pieces_.size());
    for (std::size_t i = 0; i < pieces_.size(); ++i) {
      for (const auto& pk : pieces_[i].slots) piece_pos[i].push_back(pk.first);
      std::sort(piece_pos[i].begin(), piece_pos[i].end());
      piece_pos[i].erase(std::unique(piece_pos[i].begin(), piece_pos[i].end()), piece_pos[i].end());
    }
    const auto build = [&](bool by_layout, std::vector<int>& order, std::vector<std::vector<int>>& completes) {
      std::vector<char> set(P, 0), done(pieces_.size(), 0);
      const auto place = [&](int p) {
        set[static_cast<std::size_t>(p)] = 1;
        order.push_back(p);
        completes.emplace_back();
        for (std::size_t i = 0; i < pieces_.size(); ++i) {
          if (done[i]) continue;
          bool all = true;
          for (const int q : piece_pos[i]) all = all && set[static_cast<std::size_t>(q)];
          if (all) done[i] = 1, completes.back().push_back(static_cast<int>(i));
        }
      };
      while (!by_layout && order.size() < P) {
        // the piece with the fewest positions still unset (ties: the most positions set already, then the first)
        std::size_t best = pieces_.size();
        int best_open = 0, best_set = 0;
        for (std::size_t i = 0; i < pieces_.size(); ++i) {
          if (done[i]) continue;
          int open = 0;
          for (const int q : piece_pos[i]) open += set[static_cast<std::size_t>(q)] ? 0 : 1;
          const int have = static_cast<int>(piece_pos[i].size()) - open;
          if (best == pieces_.size() || open < best_open || (open == best_open && have > best_set)) best = i, best_open = open, best_set = have;
        }
        if (best == pieces_.size()) break;  // positions on no piece (a partial network): in layout order below
        for (const int q : piece_pos[best])
          if (!set[static_cast<std::size_t>(q)]) place(q);
      }
      for (std::size_t p = 0; p < P; ++p)
        if (!set[p]) place(static_cast<int>(p));
    };
    build(layout_order, order_, completes_after_);
    build(false, porder_, pcompletes_);
  }
  // the node walk only with MQM_COEFF=nodes: it agrees with the pieces walk coefficient by coefficient (MQM_COEFF_CHECK=1:
  // 712,096 compared over the L12 keys) but the whole L12 run was slower with it (13:40 against 10:11; rows evaluated in
  // 157 s against 85 s: a walk is compiled for every network, and most are read at few monomials)
  static const bool nodes_walk = std::getenv("MQM_COEFF") && std::string(std::getenv("MQM_COEFF")) == "nodes";
  if (!partial && nodes_walk) build_walk(lay);
}

void MonomialNetwork::build_walk(const SectorLayout& lay) {
  const std::size_t P = lay.positions.size();
  // the nodes: a contracted piece as one node on its slots, a large piece's nodes one by one
  struct WNode {
    const std::vector<int>* labels;
    const std::vector<int>* dims;
    const std::vector<std::uint64_t>* data;
    std::size_t nz = 0;
  };
  std::vector<WNode> wn;
  for (const Piece& piece : pieces_) {
    if (piece.dense) wn.push_back(WNode{&piece.labels, &piece.slot_dim, &piece.values.data, 0});
    else
      for (const modp::Tensor& t : piece.nodes) wn.push_back(WNode{&t.labels, &t.dims, &t.data, 0});
  }
  for (WNode& n : wn)
    for (const std::uint64_t v : *n.data) n.nz += v != 0;
  // the assignment: the slots of every position first, then the internal labels as the nodes bring them
  std::map<int, int> at;        // label -> place
  std::vector<int> pos_of;      // per place: its position (-1: internal)
  slot_at_.assign(P, {});
  for (std::size_t p = 0; p < P; ++p)
    for (const int l : lay.positions[p].labels) {
      slot_at_[p].push_back(static_cast<int>(at.size()));
      at.emplace(l, static_cast<int>(at.size()));
      pos_of.push_back(static_cast<int>(p));
    }
  for (const WNode& n : wn)
    for (const int l : *n.labels)
      if (!at.count(l)) at.emplace(l, static_cast<int>(at.size())), pos_of.push_back(-1);
  walk_labels_ = at.size();
  walk_label_dims_.assign(walk_labels_, 0);
  part_value_.assign(part_dims_.size(), {});
  for (std::size_t l = 0; l < part_dims_.size(); ++l) {
    const std::size_t np = part_dims_[l].size();
    part_value_[l].assign(static_cast<std::size_t>(letter_size_[l]) * np, 0);
    for (int comp = 0; comp < letter_size_[l]; ++comp) {
      int rest = comp;
      for (int q = static_cast<int>(np) - 1; q >= 0; --q) {
        part_value_[l][static_cast<std::size_t>(comp) * np + static_cast<std::size_t>(q)] = rest % part_dims_[l][static_cast<std::size_t>(q)];
        rest /= part_dims_[l][static_cast<std::size_t>(q)];
      }
    }
  }
  std::vector<char> known(at.size(), 0), placed(P, 0), done(wn.size(), 0);
  std::vector<int> left(part_dims_.size(), 0);  // per letter: its positions not placed yet
  for (const int l : letter_of_) ++left[static_cast<std::size_t>(l)];
  const auto place = [&](int p) {
    placed[static_cast<std::size_t>(p)] = 1;
    --left[static_cast<std::size_t>(letter_of_[static_cast<std::size_t>(p)])];
    for (const int a : slot_at_[static_cast<std::size_t>(p)]) known[static_cast<std::size_t>(a)] = 1;
    WalkStep ws;
    ws.place = p;
    walk_.push_back(std::move(ws));
  };
  for (std::size_t round = 0; round < wn.size(); ++round) {
    // the node of least expected growth: the components to try for the positions it still needs, times its nonzero
    // entries per value of the labels known once they are placed (ties: fewer labels left to set, then the first)
    std::size_t best = wn.size();
    double best_growth = 0;
    int best_fresh = 0;
    for (std::size_t i = 0; i < wn.size(); ++i) {
      if (done[i]) continue;
      const WNode& n = wn[i];
      std::vector<int> need;      // positions to place
      std::vector<int> seen;      // distinct labels (places)
      double keyspace = 1, tries = 1;
      int fresh = 0;
      std::vector<int> taking(part_dims_.size(), 0);
      for (std::size_t q = 0; q < n.labels->size(); ++q) {
        const int a = at.at((*n.labels)[q]);
        if (std::find(seen.begin(), seen.end(), a) != seen.end()) continue;
        seen.push_back(a);
        const int p = pos_of[static_cast<std::size_t>(a)];
        if (p >= 0 && !placed[static_cast<std::size_t>(p)] && std::find(need.begin(), need.end(), p) == need.end()) {
          need.push_back(p);
          const std::size_t l = static_cast<std::size_t>(letter_of_[static_cast<std::size_t>(p)]);
          tries *= static_cast<double>(std::max(1, left[l] - taking[l]));
          ++taking[l];
        }
        if (known[static_cast<std::size_t>(a)] || p >= 0) keyspace *= static_cast<double>((*n.dims)[q]);
        else ++fresh;
      }
      const double growth = tries * static_cast<double>(n.nz) / keyspace;
      if (best == wn.size() || growth < best_growth || (growth == best_growth && fresh < best_fresh)) best = i, best_growth = growth, best_fresh = fresh;
    }
    done[best] = 1;
    const WNode& n = wn[best];
    {
      std::vector<int> need;
      for (const int l : *n.labels) {
        const int p = pos_of[static_cast<std::size_t>(at.at(l))];
        if (p >= 0 && !placed[static_cast<std::size_t>(p)] && std::find(need.begin(), need.end(), p) == need.end()) need.push_back(p);
      }
      std::sort(need.begin(), need.end());
      for (const int p : need) place(p);
    }
    // the node's step, as a piece's sparse join builds it: its nonzero entries by the values of its known labels (a label
    // repeated within the node is set by its first place and checked at the others)
    WalkStep ws;
    Piece::Step& st = ws.node;
    std::vector<int> kpos, fpos;
    for (std::size_t q = 0; q < n.labels->size(); ++q) {
      const int a = at.at((*n.labels)[q]);
      bool repeat = false;
      for (std::size_t x = 0; x < q; ++x) repeat = repeat || (*n.labels)[x] == (*n.labels)[q];
      if (repeat) continue;
      if (known[static_cast<std::size_t>(a)]) {
        st.known_at.push_back(a);
        st.known_dims.push_back((*n.dims)[q]);
        kpos.push_back(static_cast<int>(q));
      } else {
        st.fresh_at.push_back(a);
        fpos.push_back(static_cast<int>(q));
        walk_label_dims_[static_cast<std::size_t>(a)] = (*n.dims)[q];  // SU(4) runs: the state walk's radices
      }
    }
    std::size_t keyspace = 1;
    for (const int d : st.known_dims) keyspace *= static_cast<std::size_t>(d);
    std::vector<std::pair<std::size_t, std::size_t>> hits;  // (key, linear index)
    std::vector<int> idx(n.labels->size(), 0);
    for (std::size_t lin = 0; lin < n.data->size(); ++lin) {
      if ((*n.data)[lin]) {
        bool consistent = true;
        for (std::size_t x = 0; x < n.labels->size() && consistent; ++x)
          for (std::size_t y = x + 1; y < n.labels->size(); ++y)
            if ((*n.labels)[x] == (*n.labels)[y] && idx[x] != idx[y]) consistent = false;
        if (consistent) {
          std::size_t key = 0;
          for (std::size_t q = 0; q < kpos.size(); ++q)
            key = key * static_cast<std::size_t>(st.known_dims[q]) + static_cast<std::size_t>(idx[static_cast<std::size_t>(kpos[q])]);
          hits.emplace_back(key, lin);
        }
      }
      for (int q = static_cast<int>(n.labels->size()) - 1; q >= 0; --q) {
        if (++idx[static_cast<std::size_t>(q)] < (*n.dims)[static_cast<std::size_t>(q)]) break;
        idx[static_cast<std::size_t>(q)] = 0;
      }
    }
    st.offset.assign(keyspace + 1, 0);
    for (const auto& hk : hits) ++st.offset[hk.first + 1];
    for (std::size_t k = 0; k < keyspace; ++k) st.offset[k + 1] += st.offset[k];
    std::vector<std::uint32_t> next(st.offset.begin(), st.offset.end() - 1);
    st.fresh.assign(hits.size() * fpos.size(), 0);
    st.value.assign(hits.size(), 0);
    std::vector<std::size_t> stride(n.labels->size(), 1);
    for (int q = static_cast<int>(n.labels->size()) - 2; q >= 0; --q)
      stride[static_cast<std::size_t>(q)] = stride[static_cast<std::size_t>(q) + 1] * static_cast<std::size_t>((*n.dims)[static_cast<std::size_t>(q) + 1]);
    for (const auto& [key, lin] : hits) {
      const std::uint32_t e = next[key]++;
      for (std::size_t q = 0; q < fpos.size(); ++q) {
        const std::size_t ax = static_cast<std::size_t>(fpos[q]);
        st.fresh[e * fpos.size() + q] = static_cast<int>((lin / stride[ax]) % static_cast<std::size_t>((*n.dims)[ax]));
      }
      st.value[e] = (*n.data)[lin];
    }
    for (const int a : st.fresh_at) known[static_cast<std::size_t>(a)] = 1;
    walk_.push_back(std::move(ws));
  }
  for (std::size_t p = 0; p < P; ++p)
    if (!placed[p]) place(static_cast<int>(p));
}

namespace {

}  // namespace

bool MonomialNetwork::Memo::find(std::uint64_t key, std::uint64_t& value) const {
  if (keys.empty()) return false;
  const std::size_t mask = keys.size() - 1;
  for (std::size_t i = static_cast<std::size_t>((key * 0x9E3779B97F4A7C15ull) >> 20) & mask;; i = (i + 1) & mask) {
    if (keys[i] == key) {
      value = values[i];
      return true;
    }
    if (keys[i] == kEmpty) return false;
  }
}

void MonomialNetwork::Memo::put(std::uint64_t key, std::uint64_t value, std::size_t cap) {
  if (2 * (used + 1) > keys.size()) {
    // grow by doubling while under the cap (the table at most half full), else start afresh: a bounded cache
    const std::size_t size = keys.empty() ? 64 : (keys.size() < 2 * cap ? 2 * keys.size() : keys.size());
    std::vector<std::uint64_t> old_keys = std::move(keys), old_values = std::move(values);
    keys.assign(size, kEmpty);
    values.assign(size, 0);
    used = 0;
    if (size > old_keys.size())
      for (std::size_t i = 0; i < old_keys.size(); ++i)
        if (old_keys[i] != kEmpty) put(old_keys[i], old_values[i], cap);
  }
  const std::size_t mask = keys.size() - 1;
  std::size_t i = static_cast<std::size_t>((key * 0x9E3779B97F4A7C15ull) >> 20) & mask;
  while (keys[i] != kEmpty && keys[i] != key) i = (i + 1) & mask;
  if (keys[i] == kEmpty) ++used;
  keys[i] = key;
  values[i] = value;
}

namespace {
thread_local int t_memo_slot = -1;  // MonomialNetwork::set_memo_slot
}  // namespace

void MonomialNetwork::set_memo_slot(int slot) { t_memo_slot = slot; }

void MonomialNetwork::begin_shared(int slots) const {
  slot_memos_.assign(static_cast<std::size_t>(std::max(slots, 0)), std::vector<Memo>(pieces_.size()));
}

void MonomialNetwork::end_shared() const {
  for (std::vector<Memo>& memos : slot_memos_)
    for (std::size_t i = 0; i < pieces_.size(); ++i)
      if (memos[i].used > pieces_[i].memo.used) std::swap(memos[i], pieces_[i].memo);
  slot_memos_.clear();
}

std::uint64_t MonomialNetwork::entry(const Piece& piece, const std::vector<int>& comp, bool shared) const {
  thread_local std::vector<int> assign;  // the piece's labels: slots first, then internal ones as the join sets them
  if (assign.size() < piece.all_labels.size() || assign.size() < piece.slots.size())
    assign.resize(std::max(piece.all_labels.size(), piece.slots.size()));
  int* a = assign.data();
  const int* tab = part_tab_.data();
  std::size_t at = 0;
  for (std::size_t s = 0; s < piece.slots.size(); ++s) {
    a[s] = tab[piece.slot_off[s] + static_cast<std::size_t>(comp[static_cast<std::size_t>(piece.slots[s].first)])];
    at += static_cast<std::size_t>(a[s]) * piece.strides[s];
  }
  if (piece.dense) return piece.values.data[at];
  std::uint64_t v = 0;
  // the memo: this thread's own while the network is shared between threads (begin_shared), else the network's
  Memo& memo = !shared && t_memo_slot >= 0 && static_cast<std::size_t>(t_memo_slot) < slot_memos_.size()
                   ? slot_memos_[static_cast<std::size_t>(t_memo_slot)][static_cast<std::size_t>(&piece - pieces_.data())]
                   : piece.memo;
  if (shared) {
    const std::lock_guard<std::mutex> hold(*piece.open_lock);
    if (memo.find(at, v)) return v;
  } else if (memo.find(at, v)) {
    return v;
  }
  // the sparse join: each node in order, over its nonzero entries consistent with the labels known so far
  const modp::Fp& f = *f_;
  auto walk = [&](auto&& self, std::size_t k, std::uint64_t prod) -> std::uint64_t {
    if (k == piece.steps.size()) return prod;
    const Piece::Step& st = piece.steps[k];
    std::size_t key = 0;
    for (std::size_t q = 0; q < st.known_at.size(); ++q)
      key = key * static_cast<std::size_t>(st.known_dims[q]) + static_cast<std::size_t>(a[st.known_at[q]]);
    const std::uint32_t lo = st.offset[key], hi = st.offset[key + 1];
    const std::size_t nf = st.fresh_at.size();
    std::uint64_t sum = 0;
    for (std::uint32_t e = lo; e < hi; ++e) {
      const int* fv = st.fresh.data() + static_cast<std::size_t>(e) * nf;
      for (std::size_t q = 0; q < nf; ++q) a[st.fresh_at[q]] = fv[q];
      sum = f.add(sum, self(self, k + 1, f.mul(prod, st.value[e])));
    }
    return sum;
  };
  v = walk(walk, 0, 1);
  if (shared) {
    const std::lock_guard<std::mutex> hold(*piece.open_lock);
    memo.put(at, v, memo_cap_);
  } else {
    memo.put(at, v, memo_cap_);  // a bounded cache: kept networks live for a whole sector
  }
  return v;
}

std::string MonomialNetwork::describe_pieces() const {
  std::string s;
  for (const Piece& piece : pieces_) {
    s += "  [";
    for (const auto& [p, k] : piece.slots) s += "(" + std::to_string(p) + "," + std::to_string(k) + ")";
    s += "] entries " + std::to_string(piece.entries) + (piece.dense ? " dense" : " lazy") + " nodes " + std::to_string(piece.nodes.size()) + "\n";
    // 2026-12-01: a lazy piece's nodes (labels:dims, nonzero entries) and its join steps (known, fresh)
    if (!piece.dense) {
      for (const modp::Tensor& t : piece.nodes) {
        std::size_t nz = 0;
        for (const std::uint64_t v : t.data) nz += v != 0;
        s += "    node";
        for (std::size_t k = 0; k < t.labels.size(); ++k) s += " " + std::to_string(t.labels[k]) + ":" + std::to_string(t.dims[k]);
        s += "  nnz " + std::to_string(nz) + "/" + std::to_string(t.data.size()) + "\n";
      }
      for (const Piece::Step& st : piece.steps) {
        s += "    step known " + std::to_string(st.known_at.size()) + " fresh " + std::to_string(st.fresh_at.size()) + " entries " +
             std::to_string(st.value.size()) + "\n";
      }
    }
  }
  return s;
}

double MonomialNetwork::lazy_cost() const {
  double c = 1;
  for (const Piece& piece : pieces_)
    if (!piece.dense) c += static_cast<double>(piece.entries);
  return c;
}

std::uint64_t MonomialNetwork::value_at(const std::vector<int>& comp) const {
  const modp::Fp& f = *f_;
  std::uint64_t v = constant_;
  for (const Piece& piece : pieces_) {
    if (!v) break;
    v = f.mul(v, entry(piece, comp));
  }
  return v;
}

void MonomialNetwork::nonzero_arrangements(const std::vector<std::vector<int>>& rep, const std::vector<std::vector<int>>& mult,
                                           const std::function<void(const int*, std::uint64_t)>& emit) const {
  const modp::Fp& f = *f_;
  const std::size_t P = letter_of_.size();
  if (!constant_) return;
  std::vector<std::vector<int>> left = mult;
  std::vector<int> comp(P, 0), cls(P, 0);
  auto rec = [&](auto&& self, std::size_t k, std::uint64_t prod) -> void {
    if (k == P) {
      emit(cls.data(), prod);
      return;
    }
    const std::size_t p = static_cast<std::size_t>(porder_[k]);
    const std::size_t l = static_cast<std::size_t>(letter_of_[p]);
    std::vector<int>& cnt = left[l];
    for (std::size_t c = 0; c < cnt.size(); ++c) {
      if (!cnt[c]) continue;
      ++t_steps;
      --cnt[c];
      comp[p] = rep[l][c];
      cls[p] = static_cast<int>(c);
      std::uint64_t q = prod;
      for (const int pc : pcompletes_[k]) {
        if (!q) break;
        q = f.mul(q, entry(pieces_[static_cast<std::size_t>(pc)], comp));
      }
      if (q) self(self, k + 1, q);
      ++cnt[c];
    }
  };
  rec(rec, 0, constant_);
}

void MonomialNetwork::enumerate(std::vector<int> comp, const std::vector<int>& free, const std::vector<int>& part,
                                const std::function<void(const std::vector<int>&, std::uint64_t)>& emit) const {
  const modp::Fp& f = *f_;
  // per free position: its step and the components it ranges over (base + v * div, v < dim)
  std::vector<int> step_of(letter_of_.size(), -1);
  for (std::size_t k = 0; k < free.size(); ++k) step_of[static_cast<std::size_t>(free[k])] = static_cast<int>(k);
  std::vector<int> base(free.size()), div(free.size()), dim(free.size());
  for (std::size_t k = 0; k < free.size(); ++k) {
    const std::size_t p = static_cast<std::size_t>(free[k]);
    const auto& dims = part_dims_[static_cast<std::size_t>(letter_of_[p])];
    if (part[k] < 0) {
      base[k] = 0, div[k] = 1, dim[k] = letter_size_[static_cast<std::size_t>(letter_of_[p])];
      continue;
    }
    int d = 1;
    for (int q = static_cast<int>(dims.size()) - 1; q > part[k]; --q) d *= dims[static_cast<std::size_t>(q)];
    div[k] = d, dim[k] = dims[static_cast<std::size_t>(part[k])];
    base[k] = comp[p] - ((comp[p] / d) % dim[k]) * d;  // the other parts as in comp
  }
  // the pieces by the last free step they touch (-1: fixed slots only)
  std::vector<std::vector<int>> at(free.size());
  std::uint64_t constant = constant_;
  for (std::size_t i = 0; i < pieces_.size(); ++i) {
    int last = -1;
    for (const auto& pk : pieces_[i].slots) last = std::max(last, step_of[static_cast<std::size_t>(pk.first)]);
    if (last < 0) constant = f.mul(constant, entry(pieces_[i], comp));
    else at[static_cast<std::size_t>(last)].push_back(static_cast<int>(i));
  }
  if (!constant) return;
  auto rec = [&](auto&& self, std::size_t k, std::uint64_t prod) -> void {
    if (k == free.size()) {
      emit(comp, prod);
      return;
    }
    const std::size_t p = static_cast<std::size_t>(free[k]);
    for (int v = 0; v < dim[k]; ++v) {
      comp[p] = base[k] + v * div[k];
      std::uint64_t q = prod;
      for (int pc : at[k]) {
        q = f.mul(q, entry(pieces_[static_cast<std::size_t>(pc)], comp));
        if (!q) break;
      }
      if (q) self(self, k + 1, q);
    }
  };
  rec(rec, 0, constant);
}

std::uint64_t MonomialNetwork::open_entries(const std::vector<int>& comp, const std::vector<int>& free,
                                            std::vector<OpenPiece>& out) const {
  const modp::Fp& f = *f_;
  out.clear();
  std::vector<char> is_free(letter_of_.size(), 0);
  for (int p : free) is_free[static_cast<std::size_t>(p)] = 1;
  std::uint64_t constant = constant_;
  thread_local std::vector<int> assign;
  for (const Piece& piece : pieces_) {
    std::uint64_t mask = 0;
    bool any = false;
    for (std::size_t s = 0; s < piece.slots.size(); ++s) {
      if (is_free[static_cast<std::size_t>(piece.slots[s].first)]) any = true;
      else mask |= std::uint64_t{1} << s;
    }
    if (!any) {
      constant = f.mul(constant, entry(piece, comp, true));
      if (!constant) return 0;
      continue;
    }
    if (piece.slots.size() > 64) throw std::invalid_argument("MonomialNetwork::open_entries: a piece of more than 64 slots");
    OpenPiece op;
    std::vector<std::size_t> fs;  // the piece's free slots
    for (std::size_t s = 0; s < piece.slots.size(); ++s)
      if (!((mask >> s) & 1u)) op.slots.push_back(piece.slots[s]), fs.push_back(s);
    const std::size_t nf = fs.size();
    if (piece.dense) {  // the nonzero entries indexed by the known slots' values (built once per mask)
      const Piece::DenseOpen* d = nullptr;
      {
        const std::lock_guard<std::mutex> hold(*piece.open_lock);
        auto it = piece.dense_opens.find(mask);
        if (it == piece.dense_opens.end()) {
          Piece::DenseOpen dn;
          std::size_t keyspace = 1;
          for (std::size_t s = 0; s < piece.slots.size(); ++s)
            if ((mask >> s) & 1u) keyspace *= static_cast<std::size_t>(piece.slot_dim[s]);
          std::vector<std::pair<std::size_t, std::size_t>> hits;  // (key, linear index)
          for (std::size_t lin = 0; lin < piece.values.data.size(); ++lin) {
            if (!piece.values.data[lin]) continue;
            std::size_t key = 0;
            for (std::size_t s = 0; s < piece.slots.size(); ++s)
              if ((mask >> s) & 1u)
                key = key * static_cast<std::size_t>(piece.slot_dim[s]) + (lin / piece.strides[s]) % static_cast<std::size_t>(piece.slot_dim[s]);
            hits.emplace_back(key, lin);
          }
          std::stable_sort(hits.begin(), hits.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
          dn.offset.assign(keyspace + 1, 0);
          for (const auto& h : hits) ++dn.offset[h.first + 1];
          for (std::size_t k = 0; k < keyspace; ++k) dn.offset[k + 1] += dn.offset[k];
          for (const auto& [key, lin] : hits) {
            for (std::size_t q = 0; q < nf; ++q)
              dn.free.push_back(static_cast<int>((lin / piece.strides[fs[q]]) % static_cast<std::size_t>(piece.slot_dim[fs[q]])));
            dn.weight.push_back(piece.values.data[lin]);
          }
          it = piece.dense_opens.emplace(mask, std::move(dn)).first;
        }
        d = &it->second;
      }
      std::size_t key = 0;
      for (std::size_t s = 0; s < piece.slots.size(); ++s)
        if ((mask >> s) & 1u)
          key = key * static_cast<std::size_t>(piece.slot_dim[s]) +
                static_cast<std::size_t>(part_tab_[piece.slot_off[s] + static_cast<std::size_t>(comp[static_cast<std::size_t>(piece.slots[s].first)])]);
      for (std::uint32_t e = d->offset[key]; e < d->offset[key + 1]; ++e) {
        op.values.insert(op.values.end(), d->free.begin() + static_cast<std::ptrdiff_t>(e * nf), d->free.begin() + static_cast<std::ptrdiff_t>((e + 1) * nf));
        op.weights.push_back(d->weight[e]);
      }
    } else {  // the sparse join with the free slots set by the nodes
      // the known slots' values packed: the memo's key (no memo when they do not fit 64 bits)
      std::uint64_t fixed_key = 0;
      double span = 1;
      for (std::size_t s = 0; s < piece.slots.size(); ++s)
        if ((mask >> s) & 1u) {
          span *= static_cast<double>(piece.slot_dim[s]);
          fixed_key = fixed_key * static_cast<std::uint64_t>(piece.slot_dim[s]) +
                      static_cast<std::uint64_t>(part_tab_[piece.slot_off[s] + static_cast<std::size_t>(comp[static_cast<std::size_t>(piece.slots[s].first)])]);
        }
      double free_span = 1;
      for (std::size_t q = 0; q < nf; ++q) free_span *= static_cast<double>(piece.slot_dim[fs[q]]);
      const bool memo = span < 1.8e19 && free_span < 1.8e19;
      const std::pair<std::vector<Piece::Step>, std::vector<int>>* join = nullptr;
      if (memo) {  // (build n32: the memo's shard, the result copied outside its lock)
        std::shared_ptr<const Piece::OpenResult> hit;
        {
          Piece::OpenShard& sh = (*piece.open_shards)[Piece::open_shard_of(mask, fixed_key)];
          const std::lock_guard<std::mutex> hold(sh.lock);
          const auto it = sh.memo.find({mask, fixed_key});
          if (it != sh.memo.end()) hit = it->second;
        }
        if (hit) {
          op.values = hit->free;
          op.weights = hit->weight;
          if (op.weights.empty()) return 0;
          out.push_back(std::move(op));
          continue;
        }
      }
      {
        const std::lock_guard<std::mutex> hold(*piece.open_lock);
        auto it = piece.open_joins.find(mask);
        if (it == piece.open_joins.end()) {
          std::pair<std::vector<Piece::Step>, std::vector<int>> j;
          build_join_into(piece, mask, j.first, j.second);
          it = piece.open_joins.emplace(mask, std::move(j)).first;
        }
        join = &it->second;
      }
      const auto& steps = join->first;
      if (assign.size() < join->second.size()) assign.resize(join->second.size());
      int* a = assign.data();
      for (std::size_t s = 0; s < piece.slots.size(); ++s)
        if ((mask >> s) & 1u) a[s] = part_tab_[piece.slot_off[s] + static_cast<std::size_t>(comp[static_cast<std::size_t>(piece.slots[s].first)])];
      // the leaves accumulated by their free values (packed) in an open-addressing table: equal values from different
      // internal paths add up as they arrive
      thread_local std::vector<std::uint64_t> tkey, tval;
      thread_local std::vector<std::uint32_t> tlist;
      std::size_t cap = 64;
      tkey.assign(cap, ~std::uint64_t{0}), tval.assign(cap, 0), tlist.clear();
      const auto put = [&](std::uint64_t k, std::uint64_t v) {
        if (2 * (tlist.size() + 1) > cap) {
          std::vector<std::pair<std::uint64_t, std::uint64_t>> old;
          for (std::uint32_t i : tlist) old.emplace_back(tkey[i], tval[i]);
          cap *= 2;
          if (cap == (std::size_t{1} << 21) && std::getenv("MQM_GRAM_BIG")) {  // TEMP profiling
            std::string fd;
            for (std::size_t q = 0; q < nf; ++q) fd += std::to_string(piece.slot_dim[fs[q]]) + ' ';
            std::fprintf(stderr, "big piece table: %zu free slots (dims %s), %zu slots, %zu steps\n", nf, fd.c_str(), piece.slots.size(), steps.size());
          }
          tkey.assign(cap, ~std::uint64_t{0}), tval.assign(cap, 0), tlist.clear();
          for (const auto& [ok, ov] : old) {
            std::size_t i = static_cast<std::size_t>((ok * 0x9E3779B97F4A7C15ull) >> 17) & (cap - 1);
            while (tkey[i] != ~std::uint64_t{0}) i = (i + 1) & (cap - 1);
            tkey[i] = ok, tval[i] = ov, tlist.push_back(static_cast<std::uint32_t>(i));
          }
        }
        std::size_t i = static_cast<std::size_t>((k * 0x9E3779B97F4A7C15ull) >> 17) & (cap - 1);
        while (tkey[i] != ~std::uint64_t{0} && tkey[i] != k) i = (i + 1) & (cap - 1);
        if (tkey[i] == ~std::uint64_t{0}) tkey[i] = k, tval[i] = 0, tlist.push_back(static_cast<std::uint32_t>(i));
        tval[i] = f.add(tval[i], v);
      };
      auto walk = [&](auto&& self, std::size_t k, std::uint64_t prod) -> void {
        if (k == steps.size()) {
          std::uint64_t key = 0;
          for (std::size_t q = 0; q < nf; ++q) key = key * static_cast<std::uint64_t>(piece.slot_dim[fs[q]]) + static_cast<std::uint64_t>(a[fs[q]]);
          put(key, prod);
          return;
        }
        const Piece::Step& st = steps[k];
        std::size_t key = 0;
        for (std::size_t q = 0; q < st.known_at.size(); ++q)
          key = key * static_cast<std::size_t>(st.known_dims[q]) + static_cast<std::size_t>(a[st.known_at[q]]);
        const std::uint32_t lo = st.offset[key], hi = st.offset[key + 1];
        const std::size_t nfr = st.fresh_at.size();
        for (std::uint32_t e = lo; e < hi; ++e) {
          const int* fv = st.fresh.data() + static_cast<std::size_t>(e) * nfr;
          for (std::size_t q = 0; q < nfr; ++q) a[st.fresh_at[q]] = fv[q];
          self(self, k + 1, f.mul(prod, st.value[e]));
        }
      };
      walk(walk, 0, 1);
      for (std::uint32_t i : tlist) {
        if (!tval[i]) continue;
        const std::size_t at = op.values.size();
        op.values.resize(at + nf);
        std::uint64_t r = tkey[i];
        for (std::size_t q = nf; q-- > 0;) op.values[at + q] = static_cast<int>(r % static_cast<std::uint64_t>(piece.slot_dim[fs[q]])), r /= static_cast<std::uint64_t>(piece.slot_dim[fs[q]]);
        op.weights.push_back(tval[i]);
      }
      if (cap > (std::size_t{1} << 20)) {  // a thread-local table past 2^20 slots gives its memory back
        std::vector<std::uint64_t>().swap(tkey), std::vector<std::uint64_t>().swap(tval), std::vector<std::uint32_t>().swap(tlist);
      }
      if (memo) {
        auto res = std::make_shared<const Piece::OpenResult>(Piece::OpenResult{op.values, op.weights});
        Piece::OpenShard& sh = (*piece.open_shards)[Piece::open_shard_of(mask, fixed_key)];
        const std::lock_guard<std::mutex> hold(sh.lock);
        if (sh.entries > (std::size_t{1} << 16) / Piece::kOpenShards) sh.memo.clear(), sh.entries = 0;
        sh.entries += op.weights.size() + 1;
        sh.memo.emplace(std::make_pair(mask, fixed_key), std::move(res));
      }
    }
    if (op.weights.empty()) return 0;
    out.push_back(std::move(op));
  }
  return constant;
}

void MonomialNetwork::nonzero_walk(const std::vector<std::vector<int>>& rep, const std::vector<std::vector<int>>& mult,
                                   const std::function<void(const int*, std::uint64_t)>& emit_add) const {
  const modp::Fp& f = *f_;
  if (!constant_ || walk_.empty()) return;
  const std::size_t P = letter_of_.size(), K = walk_.size();
  std::vector<std::vector<int>> left = mult;
  thread_local std::vector<int> assign;
  if (assign.size() < walk_labels_) assign.resize(walk_labels_);
  int* a = assign.data();
  std::vector<int> cls(P, 0);
  // the node steps after the last position's placing: summed before one emit
  std::size_t tail = K;
  while (tail > 0 && walk_[tail - 1].place < 0) --tail;
  const auto node_entries = [&](const Piece::Step& st, std::uint32_t& lo, std::uint32_t& hi) {
    std::size_t key = 0;
    for (std::size_t q = 0; q < st.known_at.size(); ++q)
      key = key * static_cast<std::size_t>(st.known_dims[q]) + static_cast<std::size_t>(a[st.known_at[q]]);
    lo = st.offset[key], hi = st.offset[key + 1];
  };
  auto tail_sum = [&](auto&& self, std::size_t k, std::uint64_t prod) -> std::uint64_t {
    if (k == K) return prod;
    const Piece::Step& st = walk_[k].node;
    std::uint32_t lo, hi;
    node_entries(st, lo, hi);
    const std::size_t nf = st.fresh_at.size();
    std::uint64_t sum = 0;
    for (std::uint32_t e = lo; e < hi; ++e) {
      ++t_steps;
      const int* fv = st.fresh.data() + static_cast<std::size_t>(e) * nf;
      for (std::size_t q = 0; q < nf; ++q) a[st.fresh_at[q]] = fv[q];
      sum = f.add(sum, self(self, k + 1, f.mul(prod, st.value[e])));
    }
    return sum;
  };
  auto rec = [&](auto&& self, std::size_t k, std::uint64_t prod) -> void {
    if (k == tail) {
      const std::uint64_t v = tail_sum(tail_sum, k, prod);
      if (v) emit_add(cls.data(), v);
      return;
    }
    const WalkStep& ws = walk_[k];
    if (ws.place >= 0) {
      const std::size_t p = static_cast<std::size_t>(ws.place);
      const std::size_t l = static_cast<std::size_t>(letter_of_[p]);
      std::vector<int>& cnt = left[l];
      const std::vector<int>& sa = slot_at_[p];
      const std::size_t np = sa.size();
      const int* pv = part_value_[l].data();
      for (std::size_t c = 0; c < cnt.size(); ++c) {
        if (!cnt[c]) continue;
        ++t_steps;
        --cnt[c];
        const int* v = pv + static_cast<std::size_t>(rep[l][c]) * np;
        for (std::size_t q = 0; q < np; ++q) a[sa[q]] = v[q];
        cls[p] = static_cast<int>(c);
        self(self, k + 1, prod);
        ++cnt[c];
      }
      return;
    }
    const Piece::Step& st = ws.node;
    std::uint32_t lo, hi;
    node_entries(st, lo, hi);
    const std::size_t nf = st.fresh_at.size();
    for (std::uint32_t e = lo; e < hi; ++e) {
      ++t_steps;
      const int* fv = st.fresh.data() + static_cast<std::size_t>(e) * nf;
      for (std::size_t q = 0; q < nf; ++q) a[st.fresh_at[q]] = fv[q];
      self(self, k + 1, f.mul(prod, st.value[e]));
    }
  };
  rec(rec, 0, constant_);
}

bool MonomialNetwork::enable_states(const SectorLayout& lay, std::size_t max_states) {
  enable_walk(lay);
  if (walk_.empty()) return false;
  const std::size_t K = walk_.size();
  std::vector<char> is_slot(walk_labels_, 0);
  for (const auto& sa : slot_at_)
    for (const int x : sa) is_slot[static_cast<std::size_t>(x)] = 1;
  for (std::size_t k = 0; k < K; ++k)  // a node setting a slot (its position not placed first): not this walk's shape
    if (walk_[k].place < 0)
      for (const int x : walk_[k].node.fresh_at)
        if (is_slot[static_cast<std::size_t>(x)]) return false;
  // per internal label (a place of the assignment set by a node step): the step that sets it and its last use
  std::vector<int> set_at(walk_labels_, -1), last_use(walk_labels_, -1);
  for (std::size_t k = 0; k < K; ++k) {
    if (walk_[k].place >= 0) continue;
    const Piece::Step& st = walk_[k].node;
    for (const int x : st.fresh_at)
      if (set_at[static_cast<std::size_t>(x)] < 0) set_at[static_cast<std::size_t>(x)] = static_cast<int>(k);
    for (const int x : st.fresh_at) last_use[static_cast<std::size_t>(x)] = std::max(last_use[static_cast<std::size_t>(x)], static_cast<int>(k));
    for (const int x : st.known_at) last_use[static_cast<std::size_t>(x)] = std::max(last_use[static_cast<std::size_t>(x)], static_cast<int>(k));
  }
  states_.assign(K, StateStep{});
  for (std::size_t k = 0; k < K; ++k) {
    if (walk_[k].place >= 0) continue;
    StateStep& d = states_[k];
    const int kk = static_cast<int>(k);
    for (std::size_t x = 0; x < walk_labels_; ++x) {
      if (set_at[x] < 0) continue;  // a slot, or a label no node sets
      if (set_at[x] < kk && last_use[x] >= kk) d.live_in.push_back(static_cast<int>(x));
      if (set_at[x] <= kk && last_use[x] > kk) d.live_out.push_back(static_cast<int>(x));
    }
    for (const int x : d.live_in) {
      const int dim = walk_label_dims_[static_cast<std::size_t>(x)];
      if (dim <= 0) return false;
      d.size_in *= static_cast<std::size_t>(dim);
    }
    for (const int x : d.live_out) {
      const int dim = walk_label_dims_[static_cast<std::size_t>(x)];
      if (dim <= 0) return false;
      d.size_out *= static_cast<std::size_t>(dim);
    }
    if (d.size_in > max_states || d.size_out > max_states) {
      states_.clear();
      return false;
    }
  }
  states_ok_ = true;
  return true;
}

void MonomialNetwork::nonzero_states(const std::vector<std::vector<int>>& rep, const std::vector<std::vector<int>>& mult,
                                     const std::function<void(const int*, std::uint64_t)>& emit) const {
  const modp::Fp& f = *f_;
  if (!constant_ || !states_ok_) return;
  const std::size_t P = letter_of_.size(), K = walk_.size();
  std::vector<std::vector<int>> left = mult;
  thread_local std::vector<int> assign;
  if (assign.size() < walk_labels_) assign.resize(walk_labels_);
  int* a = assign.data();
  // per walk step, the state after it (a node step's): its sums (zero between uses), which of them were touched, and a
  // mark per sum (a sum can cancel to zero after it was touched: the list holds every place once). SU(4) runs (n17):
  // only the touched places are read (a gamma chain's state has 16 of its 256 places nonzero).
  thread_local std::vector<std::vector<std::uint64_t>> buf;
  thread_local std::vector<std::vector<std::uint32_t>> touched;
  thread_local std::vector<std::vector<char>> mark;
  if (buf.size() < K + 1) buf.resize(K + 1), touched.resize(K + 1), mark.resize(K + 1);
  std::vector<int> cls(P, 0);
  const std::uint64_t start = constant_;
  const std::vector<std::uint32_t> start_at{0};
  auto rec = [&](auto&& self, std::size_t k, const std::uint64_t* state, const std::vector<std::uint32_t>& live) -> void {
    if (k == K) {  // every internal label summed: one value for the arrangement
      if (state[0]) emit(cls.data(), state[0]);
      return;
    }
    const WalkStep& ws = walk_[k];
    if (ws.place >= 0) {
      const std::size_t p = static_cast<std::size_t>(ws.place);
      const std::size_t l = static_cast<std::size_t>(letter_of_[p]);
      std::vector<int>& cnt = left[l];
      const std::vector<int>& sa = slot_at_[p];
      const std::size_t np = sa.size();
      const int* pv = part_value_[l].data();
      for (std::size_t c = 0; c < cnt.size(); ++c) {
        if (!cnt[c]) continue;
        ++t_steps;
        --cnt[c];
        const int* v = pv + static_cast<std::size_t>(rep[l][c]) * np;
        for (std::size_t q = 0; q < np; ++q) a[sa[q]] = v[q];
        cls[p] = static_cast<int>(c);
        self(self, k + 1, state, live);
        ++cnt[c];
      }
      return;
    }
    const Piece::Step& st = ws.node;
    const StateStep& d = states_[k];
    std::vector<std::uint64_t>& out = buf[k + 1];
    std::vector<std::uint32_t>& to = touched[k + 1];
    std::vector<char>& mk = mark[k + 1];
    if (out.size() < d.size_out) out.resize(d.size_out, 0), mk.resize(d.size_out, 0);
    to.clear();
    const std::size_t nf = st.fresh_at.size(), nin = d.live_in.size(), nout = d.live_out.size();
    for (const std::uint32_t s : live) {
      const std::uint64_t v = state[s];
      if (!v) continue;
      std::size_t rest = s;  // the live labels' values (mixed radix, the last label fastest)
      for (std::size_t i = nin; i-- > 0;) {
        const std::size_t dim = static_cast<std::size_t>(walk_label_dims_[static_cast<std::size_t>(d.live_in[i])]);
        a[d.live_in[i]] = static_cast<int>(rest % dim);
        rest /= dim;
      }
      std::size_t key = 0;
      for (std::size_t q = 0; q < st.known_at.size(); ++q)
        key = key * static_cast<std::size_t>(st.known_dims[q]) + static_cast<std::size_t>(a[st.known_at[q]]);
      const std::uint32_t lo = st.offset[key], hi = st.offset[key + 1];
      for (std::uint32_t e = lo; e < hi; ++e) {
        ++t_steps;
        const int* fv = st.fresh.data() + static_cast<std::size_t>(e) * nf;
        for (std::size_t q = 0; q < nf; ++q) a[st.fresh_at[q]] = fv[q];
        std::size_t o = 0;
        for (std::size_t i = 0; i < nout; ++i)
          o = o * static_cast<std::size_t>(walk_label_dims_[static_cast<std::size_t>(d.live_out[i])]) + static_cast<std::size_t>(a[d.live_out[i]]);
        if (!mk[o]) mk[o] = 1, to.push_back(static_cast<std::uint32_t>(o));
        out[o] = f.add(out[o], f.mul(v, st.value[e]));
      }
    }
    // the deeper steps use their own buffers, and this step's are reused only after the call returns (a sibling
    // arrangement at a place step above)
    if (!to.empty()) self(self, k + 1, out.data(), to);
    for (const std::uint32_t o : to) out[o] = 0, mk[o] = 0;
    to.clear();
  };
  rec(rec, 0, &start, start_at);
}

std::uint64_t MonomialNetwork::coefficient_walk(const Monomial& m) const {
  const modp::Fp& f = *f_;
  const std::size_t L = part_dims_.size();
  // per letter: its distinct components and multiplicities
  std::vector<std::vector<int>> values(L), counts(L);
  std::vector<int> need(L, 0);
  for (const int l : letter_of_) ++need[static_cast<std::size_t>(l)];
  for (std::size_t l = 0; l < L; ++l) {
    const std::size_t have = l < m.comps.size() ? m.comps[l].size() : 0;
    if (static_cast<int>(have) != need[l]) throw std::invalid_argument("MonomialNetwork::coefficient: letter counts differ");
    for (std::size_t k = 0; k < have; ++k) {
      const int c = m.comps[l][k];
      if (k && c == m.comps[l][k - 1]) {
        if (fermion_[l]) return 0;  // a repeated Grassmann generator
        ++counts[l].back();
      } else {
        values[l].push_back(c);
        counts[l].push_back(1);
      }
    }
  }
  if (!constant_) return 0;
  thread_local std::vector<int> assign;
  if (assign.size() < walk_labels_) assign.resize(walk_labels_);
  int* a = assign.data();
  std::vector<std::vector<std::pair<int, int>>> taken(L);  // fermions: (position, index) placed already
  std::uint64_t total = 0;
  const std::size_t K = walk_.size();
  auto rec = [&](auto&& self, std::size_t k, std::uint64_t prod, int sign) -> void {
    if (k == K) {
      total = sign > 0 ? f.add(total, prod) : f.sub(total, prod);
      return;
    }
    const WalkStep& ws = walk_[k];
    if (ws.place >= 0) {
      const std::size_t p = static_cast<std::size_t>(ws.place);
      const std::size_t l = static_cast<std::size_t>(letter_of_[p]);
      auto& cnt = counts[l];
      const std::vector<int>& sa = slot_at_[p];
      const std::size_t np = sa.size();
      const int* pv = part_value_[l].data();
      for (std::size_t i = 0; i < cnt.size(); ++i) {
        if (!cnt[i]) continue;
        ++t_steps;
        --cnt[i];
        const int* v = pv + static_cast<std::size_t>(values[l][i]) * np;
        for (std::size_t q = 0; q < np; ++q) a[sa[q]] = v[q];
        int s = sign;
        if (fermion_[l]) {  // the permutation from position order to component order: inversions against the placed
          int inversions = 0;
          for (const auto& [pp, ii] : taken[l]) inversions += (pp < static_cast<int>(p)) != (ii < static_cast<int>(i)) ? 1 : 0;
          if (inversions & 1) s = -s;
          taken[l].push_back({static_cast<int>(p), static_cast<int>(i)});
        }
        self(self, k + 1, prod, s);
        if (fermion_[l]) taken[l].pop_back();
        ++cnt[i];
      }
      return;
    }
    const Piece::Step& st = ws.node;
    std::size_t key = 0;
    for (std::size_t q = 0; q < st.known_at.size(); ++q)
      key = key * static_cast<std::size_t>(st.known_dims[q]) + static_cast<std::size_t>(a[st.known_at[q]]);
    const std::uint32_t lo = st.offset[key], hi = st.offset[key + 1];
    const std::size_t nf = st.fresh_at.size();
    for (std::uint32_t e = lo; e < hi; ++e) {
      ++t_steps;
      const int* fv = st.fresh.data() + static_cast<std::size_t>(e) * nf;
      for (std::size_t q = 0; q < nf; ++q) a[st.fresh_at[q]] = fv[q];
      self(self, k + 1, f.mul(prod, st.value[e]), sign);
    }
  };
  rec(rec, 0, constant_, 1);
  return total;
}

namespace {
// MQM_COEFF_CHECK=1: every coefficient by both walks (the count of comparisons at exit; a difference aborts)
struct CoeffCheck {
  std::atomic<std::uint64_t> compared{0};
  ~CoeffCheck() {
    if (compared.load()) std::fprintf(stderr, "MQM_COEFF_CHECK: %llu coefficients agree between the node walk and the pieces walk\n", static_cast<unsigned long long>(compared.load()));
  }
};
CoeffCheck g_coeff_check;
}  // namespace

std::uint64_t MonomialNetwork::coefficient(const Monomial& m) const {
  if (walk_.empty()) return coefficient_pieces(m);
  static const bool check = std::getenv("MQM_COEFF_CHECK") != nullptr;
  const std::uint64_t w = coefficient_walk(m);
  if (check) {
    const std::uint64_t steps = t_steps;
    const std::uint64_t v = coefficient_pieces(m);
    t_steps = steps;
    if (v != w) {
      std::fprintf(stderr, "MQM_COEFF_CHECK: the node walk gives %llu, the pieces walk %llu\n%s", static_cast<unsigned long long>(w), static_cast<unsigned long long>(v), describe_pieces().c_str());
      std::abort();
    }
    ++g_coeff_check.compared;
  }
  return w;
}

std::uint64_t MonomialNetwork::coefficient_pieces(const Monomial& m) const {
  const modp::Fp& f = *f_;
  const std::size_t P = letter_of_.size();
  // per letter: its distinct components and multiplicities, and the first position of the letter
  std::vector<std::vector<int>> values(part_dims_.size());
  std::vector<std::vector<int>> counts(part_dims_.size());
  for (std::size_t l = 0; l < part_dims_.size(); ++l) {
    const auto& c = l < m.comps.size() ? m.comps[l] : std::vector<int>{};
    for (std::size_t k = 0; k < c.size(); ++k) {
      if (k && c[k] == c[k - 1]) {
        if (fermion_[l]) return 0;  // a repeated Grassmann generator
        ++counts[l].back();
      } else {
        values[l].push_back(c[k]);
        counts[l].push_back(1);
      }
    }
  }
  std::vector<int> comp(P, 0), used_index(P, 0);
  std::vector<std::vector<std::pair<int, int>>> taken(part_dims_.size());  // fermions: (position, index) placed already
  std::uint64_t total = 0;
  // depth first over the positions in the pieces' order (order_): a distinct remaining component of the position's
  // letter at each step; a fermion's sign is that of the permutation from position order to component order, so each
  // placement counts its inversions against the placed ones (the positions are not visited in ascending order)
  auto rec = [&](auto&& self, std::size_t k, std::uint64_t prod, int sign) -> void {
    if (k == P) {
      total = sign > 0 ? f.add(total, prod) : f.sub(total, prod);
      return;
    }
    const std::size_t p = static_cast<std::size_t>(order_[k]);
    const int l = letter_of_[p];
    auto& cnt = counts[static_cast<std::size_t>(l)];
    for (std::size_t i = 0; i < cnt.size(); ++i) {
      if (!cnt[i]) continue;
      ++t_steps;
      --cnt[i];
      comp[p] = values[static_cast<std::size_t>(l)][i];
      int s = sign;
      if (fermion_[static_cast<std::size_t>(l)]) {
        int inversions = 0;
        for (const auto& [pp, ii] : taken[static_cast<std::size_t>(l)])
          inversions += (pp < static_cast<int>(p)) != (ii < static_cast<int>(i)) ? 1 : 0;
        if (inversions & 1) s = -s;
        taken[static_cast<std::size_t>(l)].push_back({static_cast<int>(p), static_cast<int>(i)});
      }
      std::uint64_t q = prod;
      for (int pc : completes_after_[k]) {
        if (!q) break;
        q = f.mul(q, entry(pieces_[static_cast<std::size_t>(pc)], comp));
      }
      if (q) self(self, k + 1, q, s);
      if (fermion_[static_cast<std::size_t>(l)]) taken[static_cast<std::size_t>(l)].pop_back();
      ++cnt[i];
    }
  };
  // a letter's count must match the layout
  std::vector<int> need(part_dims_.size(), 0);
  for (int l : letter_of_) ++need[static_cast<std::size_t>(l)];
  for (std::size_t l = 0; l < part_dims_.size(); ++l) {
    const std::size_t have = l < m.comps.size() ? m.comps[l].size() : 0;
    if (static_cast<int>(have) != need[l]) throw std::invalid_argument("MonomialNetwork::coefficient: letter counts differ");
  }
  rec(rec, 0, constant_, 1);
  (void)used_index;
  return total;
}

bool MonomialNetwork::sample_support(modp::Rng& rng, Monomial& out, std::int64_t budget, bool prefer_repeats) const {
  const modp::Fp& f = *f_;
  const std::size_t P = letter_of_.size();
  std::vector<int> comp(P, 0);
  std::int64_t steps = 0;
  auto rec = [&](auto&& self, std::size_t p, std::uint64_t prod) -> bool {
    if (p == P) return true;
    const int l = letter_of_[p];
    const int n = letter_size_[static_cast<std::size_t>(l)];
    std::vector<int> order(static_cast<std::size_t>(n));
    std::iota(order.begin(), order.end(), 0);
    for (int k = n - 1; k > 0; --k) std::swap(order[static_cast<std::size_t>(k)], order[rng.below(static_cast<std::uint64_t>(k) + 1)]);
    // a boson letter tries the components its earlier positions took first: repeated components make cheap pivots
    // (fewer distinct arrangements)
    if (prefer_repeats && !fermion_[static_cast<std::size_t>(l)]) {
      std::stable_partition(order.begin(), order.end(), [&](int c) {
        for (std::size_t q = 0; q < p; ++q)
          if (letter_of_[q] == l && comp[q] == c) return true;
        return false;
      });
    }
    for (int c : order) {
      if (++steps > budget) return false;
      if (fermion_[static_cast<std::size_t>(l)]) {  // distinct generators
        bool dup = false;
        for (std::size_t q = 0; q < p; ++q) dup = dup || (letter_of_[q] == l && comp[q] == c);
        if (dup) continue;
      }
      comp[p] = c;
      std::uint64_t q = prod;
      for (int pc : completes_at_[p]) {
        if (!q) break;
        q = f.mul(q, entry(pieces_[static_cast<std::size_t>(pc)], comp));
      }
      if (q && self(self, p + 1, q)) return true;
    }
    return false;
  };
  if (!constant_) return false;
  const bool found = rec(rec, 0, constant_);
  t_steps += static_cast<std::uint64_t>(steps);  // the search is coefficient work too (monomial_steps)
  if (!found) return false;
  out.comps.assign(part_dims_.size(), {});
  for (std::size_t p = 0; p < P; ++p) out.comps[static_cast<std::size_t>(letter_of_[p])].push_back(comp[p]);
  for (auto& c : out.comps) std::sort(c.begin(), c.end());
  return true;
}

PivotBasis::PivotBasis(const modp::Fp& f, const Plan& plan, const SectorBasis& basis, std::uint64_t seed,
                       std::optional<std::uint64_t> point_seed, const std::vector<Monomial>* start,
                       const std::vector<std::vector<int>>* phases, double step_budget, bool own_share)
    : f_(&f), plan_(&plan) {
  const std::uint64_t steps_at_start = t_steps;
  const int r = basis.rank();
  if (r == 0) return;
  std::vector<MonomialNetwork> members;
  members.reserve(static_cast<std::size_t>(r));
  for (int j = 0; j < r; ++j) members.emplace_back(f, plan, basis.layout(), basis.member_nodes(j));
  // C-even keys (the plan's twisted symmetry C, diagonal on the components): a member T stands for T+ = (T + T o C)/2,
  // whose coefficient at a monomial of eigenvalue 1 is T's and at any other is 0, so only even pivots are drawn
  const EvenMonomials even(f, plan);
  modp::Echelon ech{&f, static_cast<std::size_t>(r), {}, {}};
  std::vector<std::vector<std::uint64_t>> rows;
  std::set<Monomial> seen;
  modp::Rng rng(seed);
  // Candidates from the members' supports, kept cheapest first (fewest arrangements: every later coefficient at a pivot,
  // and every grid row term, costs about that many lookups), as certify_basis_grid's probes: a pool of low-entropy
  // monomials (repeated components), then for the directions they miss (low-entropy ones miss a sector's last
  // directions, measured SU(3) L8: none of 1,355) monomials of the members in those directions (the null space of the
  // kept rows), and points last, when given (measured SU(3) L8: X^8 at 20 points was 40% of the rows' evaluation; the
  // grid keys' monomial probes cost a ninth of the points per row term).
  // a pivot's cost: the tuples a grid values there when the sector factors (rows evaluate grids), else its arrangements
  const int ga = grid_factor(plan, basis.layout());
  const auto cost = [&](const Monomial& q) { return ga >= 0 ? grid_tuples(plan, ga, q) : arrangements(q); };
  // memory: the sector's probes share kGridProbeArrangements (a probe above its share is not drawn; points read what
  // the others miss)
  const double most = std::min(kGridPivotMaxArrangements, kGridProbeArrangements / r);
  const auto offer_pool = [&](std::vector<std::pair<double, Monomial>>& pool) {
    std::stable_sort(pool.begin(), pool.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    std::size_t hits = 0;
    for (auto& candidate : pool) {
      const Monomial& q = candidate.second;
      if (static_cast<int>(pivots_.size()) == r) break;
      std::vector<std::uint64_t> row(static_cast<std::size_t>(r));
      for (int j = 0; j < r; ++j) row[static_cast<std::size_t>(j)] = members[static_cast<std::size_t>(j)].coefficient(q);
      std::vector<std::uint64_t> raw = row;
      if (ech.offer(std::move(row))) pivots_.push_back(q), rows.push_back(std::move(raw)), ++hits;
    }
    return hits;
  };
  if (start) {
    // given pivots first (the keys step's monomials of a sector it read at mixed probes): only the directions they
    // miss are searched
    for (const Monomial& q : *start) {
      if (static_cast<int>(pivots_.size()) == r) break;
      seen.insert(q);
      std::vector<std::uint64_t> row(static_cast<std::size_t>(r));
      for (int j = 0; j < r; ++j) row[static_cast<std::size_t>(j)] = members[static_cast<std::size_t>(j)].coefficient(q);
      std::vector<std::uint64_t> raw = row;
      if (ech.offer(std::move(row))) pivots_.push_back(q), rows.push_back(std::move(raw));
    }
  } else {
    // (a small step budget each, and the drawing stops after 64 attempts in a row that add nothing new, as the grid's)
    std::vector<std::pair<double, Monomial>> pool;
    const std::size_t want = 8 * static_cast<std::size_t>(r) + 64;
    for (std::size_t tries = 0, idle = 0; pool.size() < want && tries < 16 * want + 64 && idle < 64; ++tries) {
      Monomial q;
      const std::size_t before = pool.size();
      if (members[tries % static_cast<std::size_t>(r)].sample_support(rng, q, 1 << 12, true) && even.accepts(q) &&
          arrangements(q) <= most && seen.insert(q).second)
        pool.emplace_back(cost(q), std::move(q));
      idle = pool.size() > before ? 0 : idle + 1;
    }
    offer_pool(pool);
  }
  // The last directions may take what the sector's budget has left (measured SU(3) L10: X^7 psi^2 had 11 directions no
  // monomial within its per-probe share separated, with 60% of its budget unused; its points cost every row term member
  // by member)
  double used = 0;
  for (const Monomial& q : pivots_) used += arrangements(q);
  for (int batch = 0, dry = 0; static_cast<int>(pivots_.size()) < r && batch < 16 && dry < 6 &&
                                (step_budget < 0 || static_cast<double>(t_steps - steps_at_start) <= step_budget);
       ++batch) {
    const double tail = own_share ? kGridPivotMaxArrangements
                                  : std::min(kGridPivotMaxArrangements,
                                             std::max(most, (kGridProbeArrangements - used) / (r - static_cast<int>(pivots_.size()))));
    // the members in the support of a direction no kept pivot sees
    nmod_mat_t K, N;
    nmod_mat_init(K, static_cast<slong>(rows.size()), r, f.p);
    for (std::size_t i = 0; i < rows.size(); ++i)
      for (int j = 0; j < r; ++j) nmod_mat_entry(K, static_cast<slong>(i), j) = rows[i][static_cast<std::size_t>(j)];
    nmod_mat_init(N, r, r, f.p);
    const slong nullity = nmod_mat_nullspace(N, K);
    std::vector<int> from;
    for (int j = 0; j < r; ++j)
      for (slong c = 0; c < nullity; ++c)
        if (rows.empty() || nmod_mat_entry(N, j, c)) {
          from.push_back(j);
          break;
        }
    nmod_mat_clear(N);
    nmod_mat_clear(K);
    std::vector<std::pair<double, Monomial>> pool;
    for (std::size_t tries = 0; pool.size() < 64 && tries < 16 * 64 && !from.empty(); ++tries) {
      Monomial q;
      if (members[static_cast<std::size_t>(from[rng.below(from.size())])].sample_support(rng, q, 1 << 16, false) &&
          even.accepts(q) && arrangements(q) <= tail && seen.insert(q).second)
        pool.emplace_back(cost(q), std::move(q));
    }
    if (pool.empty()) break;
    const std::size_t before = pivots_.size();
    dry = offer_pool(pool) ? 0 : dry + 1;
    for (std::size_t k = before; k < pivots_.size(); ++k) used += arrangements(pivots_[k]);
  }
  if (static_cast<int>(pivots_.size()) < r && point_seed) {
    // mixed probes: the missed directions at the sector's points (a random point separates every independent set),
    // after the monomials; (N(x) + N(Cx)) / 2 under the plan's twisted symmetry
    const SectorLayout& lay = basis.layout();
    std::vector<int> counts(plan.letters.size(), 0);
    for (const auto& p : lay.positions) ++counts[static_cast<std::size_t>(p.letter)];
    sub_ = std::make_shared<modp::Subsets>(sector_fermions(plan, counts));
    std::vector<LetterAction> action;
    if (const PlanSymmetry* s = twisted_symmetry(plan)) action = twisted_actions(plan, *s);
    const std::uint64_t half = f.inv(2);
    for (int want = r - static_cast<int>(pivots_.size()) + 4, from = 0; static_cast<int>(pivots_.size() + points_.size()) < r && from < 4 * r + 64;
         from += want, want *= 2) {
      const std::vector<SectorPoint> all = phases ? rational_points(f, plan, counts, from + want, *point_seed, *phases)
                                                  : sector_points(f, plan, counts, from + want, *point_seed);
      const std::vector<SectorPoint> xs(all.begin() + from, all.end());
      std::vector<SectorPoint> ys;
      for (const SectorPoint& x : xs) ys.push_back(action.empty() ? x : act(f, plan, action, x));
      std::vector<std::vector<std::uint64_t>> at(xs.size(), std::vector<std::uint64_t>(static_cast<std::size_t>(r)));
      // member by member, on this thread and whatever workers are idle (the rows step reads every sector on its own
      // worker: measured SU(2) L16, 2026-11-24, the three sectors the keys step had read at points alone, ranks 2,593,
      // 713 and 705, sat here for more than 45 min on one thread each while 61 threads idle; r members at about r
      // points and their images). Each member writes its own column; MQM_PIVOT_POINTS_SERIAL=1: this thread alone.
      static const bool points_serial = std::getenv("MQM_PIVOT_POINTS_SERIAL") != nullptr;
      exact::parallel_for(static_cast<std::size_t>(r), points_serial ? 1 : 1 << 12, [&](std::size_t j) {
        std::vector<std::uint64_t> v = sector_values(f, plan, lay, basis.member_nodes(static_cast<int>(j)), xs, *sub_);
        if (!action.empty()) {
          const std::vector<std::uint64_t> w = sector_values(f, plan, lay, basis.member_nodes(static_cast<int>(j)), ys, *sub_);
          for (std::size_t q = 0; q < v.size(); ++q) v[q] = f.mul(half, f.add(v[q], w[q]));
        }
        for (std::size_t q = 0; q < v.size(); ++q) at[q][j] = v[q];
      });
      for (std::size_t q = 0; q < xs.size() && static_cast<int>(pivots_.size() + points_.size()) < r; ++q) {
        std::vector<std::uint64_t> raw = at[q];
        if (!ech.offer(std::move(at[q]))) continue;
        rows.push_back(std::move(raw));
        point_index_.push_back(from + static_cast<int>(q));
        points_.push_back(xs[q]);
        if (!action.empty()) images_.push_back(ys[q]);
      }
    }
    if (points_.empty()) sub_.reset();
    rational_ = phases != nullptr && !points_.empty();
  }
  if (std::getenv("MQM_DEBUG_PIVOTS")) {  // profiling: the arrangements of the chosen pivots
    double sum = 0, mx = 0;
    for (const auto& q : pivots_) sum += arrangements(q), mx = std::max(mx, arrangements(q));
    std::fprintf(stderr, "pivots: rank %d, mean arrangements %.1f, max %.0f\n", r, pivots_.empty() ? 0.0 : sum / pivots_.size(), mx);
  }
  if (static_cast<int>(pivots_.size() + points_.size()) != r)
    throw std::runtime_error("PivotBasis: " + std::to_string(pivots_.size() + points_.size()) + " independent probes of " +
                             std::to_string(r) + " found");
  if (!invert(rows)) throw std::runtime_error("PivotBasis: singular pivot matrix");
}

namespace {

// rows[q][j]: member j's coefficient at pivots[q]: by its grid when the basis is a grid's products, else member by member
std::vector<std::vector<std::uint64_t>> member_rows(const modp::Fp& f, const Plan& plan, const SectorBasis& basis,
                                                   const std::vector<Monomial>& pivots) {
  const int r = basis.rank();
  if (basis.grid_a() >= 0 && !pivots.empty())
    return grid_member_values(f, plan, basis.layout(), basis.grid_a(), basis.grid_seed(), basis.member_ids(), pivots);
  std::vector<std::vector<std::uint64_t>> rows(pivots.size(), std::vector<std::uint64_t>(static_cast<std::size_t>(r)));
  // (each member its own network and its own column: on this thread and the idle workers when there is work for them)
  const int wide = pivots.empty() || std::getenv("MQM_PIVOT_POINTS_SERIAL") ? 1 : 1 << 12;
  exact::parallel_for(static_cast<std::size_t>(r), wide, [&](std::size_t j) {
    const MonomialNetwork net(f, plan, basis.layout(), basis.member_nodes(static_cast<int>(j)));
    for (std::size_t q = 0; q < pivots.size(); ++q) rows[q][j] = net.coefficient(pivots[q]);
  });
  return rows;
}

}  // namespace

PivotBasis::PivotBasis(const modp::Fp& f, const Plan& plan, const SectorBasis& basis, const std::vector<Monomial>& pivots,
                       std::uint64_t seed)
    : f_(&f), plan_(&plan) {
  const int r = basis.rank();
  if (r == 0) return;
  std::vector<std::vector<std::uint64_t>> rows = member_rows(f, plan, basis, pivots);
  if (static_cast<int>(pivots.size()) == r && invert(rows)) {
    pivots_ = pivots;
    return;
  }
  *this = PivotBasis(f, plan, basis, seed);  // singular modulo this prime: search afresh
}

PivotBasis PivotBasis::probes_only(const modp::Fp& f, const Plan& plan, const SectorLayout& lay, std::vector<Monomial> pivots,
                                   const std::vector<int>& points, std::uint64_t point_seed,
                                   const std::vector<std::vector<int>>* phases) {
  PivotBasis b;
  b.f_ = &f;
  b.plan_ = &plan;
  b.pivots_ = std::move(pivots);
  if (points.empty()) return b;
  if (!phases) throw std::invalid_argument("PivotBasis::probes_only: points need the component phases");
  std::vector<int> counts(plan.letters.size(), 0);
  for (const auto& p : lay.positions) ++counts[static_cast<std::size_t>(p.letter)];
  const int top = *std::max_element(points.begin(), points.end());
  const std::vector<SectorPoint> all = rational_points(f, plan, counts, top + 1, point_seed, *phases);
  for (const int i : points) b.points_.push_back(all[static_cast<std::size_t>(i)]);
  if (const PlanSymmetry* s = twisted_symmetry(plan)) {
    const std::vector<LetterAction> action = twisted_actions(plan, *s);
    for (const SectorPoint& x : b.points_) b.images_.push_back(act(f, plan, action, x));
  }
  b.sub_ = std::make_shared<modp::Subsets>(sector_fermions(plan, counts));
  b.point_index_ = points;
  b.rational_ = true;
  return b;
}

bool PivotBasis::invert(const std::vector<std::vector<std::uint64_t>>& rows) {
  // (plan/modinv.h: the row updates on idle workers; before 2026-11-25 on this thread alone, 4 h at SU(3) L12)
  for (const auto& row : rows)
    if (row.size() != rows.size()) return false;
  return invert_mod(*f_, rows, inv_);
}

std::vector<std::uint64_t> PivotBasis::coords(const std::vector<std::uint64_t>& v) const {
  const modp::Fp& f = *f_;
  const std::size_t r = inv_.size();
  if (v.size() != r) throw std::invalid_argument("PivotBasis::coords: one value per pivot");
  std::vector<std::uint64_t> c(r, 0);
  for (std::size_t i = 0; i < r; ++i) {
    std::uint64_t s = 0;
    for (std::size_t j = 0; j < r; ++j) s = f.add(s, f.mul(inv_[i][j], v[j]));
    c[i] = s;
  }
  return c;
}

}  // namespace mqm::plan

namespace mqm::plan {

CertifiedBasis certify_basis_monomial(const modp::Fp& f, const Plan& plan, const std::vector<int>& counts,
                                      std::int64_t target, std::uint64_t seed) {
  CertifiedBasis out;
  if (target <= 0) return out;
  const SectorLayout lay = sector_layout(plan, counts);
  modp::Rng draws(seed), rng(seed ^ 0x6D6F6E6F6D69616Cull);
  std::vector<Monomial> pool;
  std::set<Monomial> in_pool;
  std::vector<MonomialNetwork> kept;
  std::vector<std::vector<std::uint64_t>> vecs;  // the kept members' coefficients over the pool
  const std::int64_t max_draws = std::getenv("MQM_MAX_DRAWS_FACTOR") ? 200 + std::atoi(std::getenv("MQM_MAX_DRAWS_FACTOR")) * target : 200 + 40 * target;
  // the budget counts members drawn, not attempts: a restricted factor's draw (a subgroup state) fails most of the time
  // (an odd line count, a projected line without a partner), and charging the failures cut sym_qm_d6_hw L6 X^5 to 33
  // members of a budget of 600 (2026-10-11); the attempts are capped separately
  std::int64_t drawn = 0, attempts = 0;
  const std::int64_t max_attempts = 64 * max_draws;
  // candidates in rounds, each priced by its planned contraction work and offered cheapest first (a cheap multiplier
  // makes cheap rows), as certify_basis does
  const modp::Subsets sub(sector_fermions(plan, counts));
  std::vector<std::pair<double, std::uint64_t>> round;
  std::size_t next = 0;
  while (static_cast<std::int64_t>(kept.size()) < target) {
    if (next == round.size()) {
      if (drawn >= max_draws || attempts >= max_attempts) break;
      round.clear();
      next = 0;
      const std::int64_t want = 2 * (target - static_cast<std::int64_t>(kept.size())) + 8;
      while (static_cast<std::int64_t>(round.size()) < want && drawn < max_draws && attempts < max_attempts) {
        const std::uint64_t s = draws.next();
        ++attempts;
        std::vector<modp::Tensor> nodes;
        if (!draw_member(f, plan, lay, s, nodes)) continue;
        ++drawn;
        round.emplace_back(sector_cost(plan, lay, nodes, 1, sub), s);
      }
      std::stable_sort(round.begin(), round.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
      if (round.empty()) break;
    }
    const std::uint64_t s = round[next++].second;
    std::vector<modp::Tensor> nodes;
    draw_member(f, plan, lay, s, nodes);
    MonomialNetwork net(f, plan, lay, nodes);
    ++out.candidates;
    // the pool grows with monomials of this candidate's support (the kept members' coefficients follow)
    for (int t = 0; t < 2; ++t) {
      Monomial q;
      if (!net.sample_support(rng, q) || !in_pool.insert(q).second) continue;
      for (std::size_t k = 0; k < kept.size(); ++k) vecs[k].push_back(kept[k].coefficient(q));
      pool.push_back(std::move(q));
    }
    std::vector<std::uint64_t> v(pool.size());
    for (std::size_t i = 0; i < pool.size(); ++i) v[i] = net.coefficient(pool[i]);
    // independent of the kept ones over the pool?
    modp::Echelon ech{&f, pool.size(), {}, {}};
    for (const auto& w : vecs) ech.offer(w);
    if (!ech.offer(v)) continue;
    out.members.push_back(s);
    vecs.push_back(std::move(v));
    kept.push_back(std::move(net));
  }
  out.points = static_cast<std::int64_t>(pool.size());
  if (static_cast<std::int64_t>(out.members.size()) != target)
    throw std::runtime_error("reached rank " + std::to_string(out.members.size()) + " of " + std::to_string(target) +
                             " after " + std::to_string(out.candidates) + " draws (an incomplete family)");
  return out;
}

}  // namespace mqm::plan

namespace mqm::plan {

EvenMonomials::EvenMonomials(const modp::Fp& f, const Plan& plan) : f_(&f) {
  const PlanSymmetry* s = twisted_symmetry(plan);
  if (!s) return;
  const std::vector<LetterAction> action = twisted_actions(plan, *s);
  *this = EvenMonomials(f, plan, &action);
}

EvenMonomials::EvenMonomials(const modp::Fp& f, const Plan& plan, const std::vector<LetterAction>* symmetry) : f_(&f) {
  if (!symmetry) return;
  const std::vector<LetterAction>& action = *symmetry;
  if (!diagonal(action))
    throw std::invalid_argument("monomial pivots: a symmetry not diagonal on the planner's components (not supported yet)");
  eigen_.resize(plan.letters.size());
  for (std::size_t L = 0; L < plan.letters.size(); ++L) {
    int size = 1;
    for (int d : letter_dims(plan, static_cast<int>(L))) size *= d;
    for (int c = 0; c < size; ++c) eigen_[L].push_back(component_eigenvalue(f, plan, action, static_cast<int>(L), c));
  }
}

bool EvenMonomials::accepts(const Monomial& q) const {
  if (eigen_.empty()) return true;
  std::uint64_t v = 1;
  for (std::size_t L = 0; L < q.comps.size(); ++L)
    for (int c : q.comps[L]) v = f_->mul(v, eigen_[L][static_cast<std::size_t>(c)]);
  return v == 1;
}

}  // namespace mqm::plan

namespace mqm::plan {

std::uint64_t& monomial_steps() { return t_steps; }

std::string& pivot_checkpoint_path() {
  static std::string path;
  return path;
}

namespace {

// An echelon form over columns that keep being appended: rows red_i = sum_j T[i][j] orig_j with red_i zero at the pivot
// columns of every earlier row and 1 at its own, so a vector is reduced by the rows in order. New columns extend the
// kept originals and, through T, the reduced rows (no rebuild). Dot products accumulate in 128 bits and are reduced
// once (p < 2^62 keeps every product below 2^124, and fewer than 2^4 terms are added between reductions).
struct GrowingEchelon {
  const modp::Fp* f = nullptr;
  std::vector<std::vector<std::uint64_t>> orig, red, T;
  std::vector<std::size_t> piv;
  // 2026-11-25: the echelon's work at large sectors (SU(3) L12, rank 8,224, a pool of ~16,000 columns) was
  // one thread reading red[j][piv[i]] down the rows (a cache and TLB miss a term, rank^2/2 terms a draw) while the others
  // waited (profile: 4 of 5 samples). Now: L[i][j] = red[j][piv[i]] (j < i) row by row, contiguous; a round's
  // draws reduced together against the echelon as it stood (prepare), each offer finishing against the rows kept since;
  // the remainders, combine and add_columns split over `threads`. Exact arithmetic modulo p, so the members, pivots and
  // values are the same bits as before. MQM_ECHELON=old: the previous code paths.
  std::vector<std::vector<std::uint64_t>> L;
  int threads = 1;
  struct Prepared {
    bool ok = false;
    std::size_t k0 = 0, P = 0;
    std::vector<std::uint64_t> c, w;
  };
  std::vector<Prepared> prep;

  using u128 = unsigned __int128;
  static bool old_paths() {
    static const bool old = [] { const char* e = std::getenv("MQM_ECHELON"); return e && std::string(e) == "old"; }();
    return old;
  }
  // sum_j a[j] b[j] modulo p, accumulated 8 terms at a time
  std::uint64_t dot(const std::uint64_t* a, const std::uint64_t* b, std::size_t n) const {
    std::uint64_t total = 0;
    for (std::size_t lo = 0; lo < n; lo += 8) {
      u128 acc = 0;
      const std::size_t hi = std::min(n, lo + 8);
      for (std::size_t j = lo; j < hi; ++j) acc += static_cast<u128>(a[j]) * b[j];
      total = f->add(total, f->reduce128(acc));
    }
    return total;
  }
  // work(i) for i in [0, n) on `threads` threads when the job is large enough to pay for it
  void split(std::size_t n, double work, const std::function<void(std::size_t)>& fn) const {
    if (threads > 1 && n > 1 && work > 2e5) {
      exact::parallel_for(n, threads, fn);
    } else {
      for (std::size_t i = 0; i < n; ++i) fn(i);
    }
  }

  // 2026-12-04, n51: a row's storage grows by an eighth when it fills, not by std::vector's doubling: the
  // rows' spare capacity was up to half of the echelon's memory (SU(4) L12 Pi:1,X:4,psi:4 on workstation A: killed at its
  // 160 GiB limit with 107 of 34,867 keys missing), and a resumed search's rows all start full. Storage only.
  static void grow(std::vector<std::uint64_t>& v, std::size_t need) {
    if (v.capacity() < need) v.reserve(need + need / 8 + 64);
  }

  void add_columns(const std::vector<std::vector<std::uint64_t>>& fresh) {  // fresh[i]: original row i at the new columns
    prep.clear();  // prepared remainders no longer cover every column
    const std::size_t k = orig.size();
    if (k == 0) return;
    const std::size_t m = fresh[0].size();
    for (std::size_t i = 0; i < k; ++i) {
      grow(orig[i], orig[i].size() + m);
      orig[i].insert(orig[i].end(), fresh[i].begin(), fresh[i].end());
    }
    // column c of the fresh block, then red_i[c] = sum_{j <= i} T[i][j] fresh[j][c]
    if (old_paths()) {
      std::vector<std::uint64_t> col(k);
      for (std::size_t c = 0; c < m; ++c) {
        for (std::size_t j = 0; j < k; ++j) col[j] = fresh[j][c];
        for (std::size_t i = 0; i < k; ++i) red[i].push_back(dot(T[i].data(), col.data(), i + 1));
      }
      return;
    }
    std::vector<std::vector<std::uint64_t>> cols(m, std::vector<std::uint64_t>(k));
    for (std::size_t j = 0; j < k; ++j)
      for (std::size_t c = 0; c < m; ++c) cols[c][j] = fresh[j][c];
    constexpr std::size_t kRows = 64;  // rows per task
    split((k + kRows - 1) / kRows, 0.5 * static_cast<double>(k) * static_cast<double>(k) * static_cast<double>(m), [&](std::size_t t) {
      const std::size_t i0 = t * kRows, i1 = std::min(k, i0 + kRows);
      for (std::size_t i = i0; i < i1; ++i) {
        grow(red[i], red[i].size() + m);
        for (std::size_t c = 0; c < m; ++c) red[i].push_back(dot(T[i].data(), cols[c].data(), i + 1));
      }
    });
  }

  // The reduction of the vectors vs[s] (s in `which`) against the first k0 rows: c (coordinates on the reduced rows, by
  // forward substitution on their pivot columns) and the remainder w = v - sum_{i < k0} c_i red_i over every column.
  void reduce_many(const std::vector<const std::vector<std::uint64_t>*>& vs, std::size_t k0,
                   std::vector<std::vector<std::uint64_t>>& cs, std::vector<std::vector<std::uint64_t>>& ws) const {
    const std::size_t n = vs.size();
    cs.assign(n, std::vector<std::uint64_t>(k0, 0));
    ws.resize(n);
    if (n == 0) return;
    const std::size_t P = vs[0]->size();
    // c, blocked: per block of rows [i0, i1), the sums over j < i0 for every row of the block and every vector (rows
    // shared out; L[i] read once for all vectors), then the triangle inside the block in order
    constexpr std::size_t kBlock = 128;
    std::vector<std::vector<std::uint64_t>> part(n, std::vector<std::uint64_t>(kBlock));
    for (std::size_t i0 = 0; i0 < k0; i0 += kBlock) {
      const std::size_t i1 = std::min(k0, i0 + kBlock);
      if (i0 > 0) {
        split(i1 - i0, static_cast<double>(n) * static_cast<double>(i1 - i0) * static_cast<double>(i0), [&](std::size_t r) {
          const std::uint64_t* Li = L[i0 + r].data();
          std::vector<u128> acc(n, 0);
          std::vector<std::uint64_t> tot(n, 0);
          for (std::size_t lo = 0; lo < i0; lo += 8) {
            const std::size_t hi = std::min(i0, lo + 8);
            for (std::size_t s = 0; s < n; ++s) {
              const std::uint64_t* cv = cs[s].data();
              u128 a = 0;
              for (std::size_t j = lo; j < hi; ++j) a += static_cast<u128>(cv[j]) * Li[j];
              tot[s] = f->add(tot[s], f->reduce128(a));
            }
          }
          for (std::size_t s = 0; s < n; ++s) part[s][r] = tot[s];
        });
      } else {
        for (auto& p : part) std::fill(p.begin(), p.end(), 0);
      }
      for (std::size_t s = 0; s < n; ++s) {
        std::uint64_t* cv = cs[s].data();
        const std::vector<std::uint64_t>& v = *vs[s];
        for (std::size_t i = i0; i < i1; ++i) {
          const std::uint64_t t = f->add(part[s][i - i0], dot(cv + i0, L[i].data() + i0, i - i0));
          cv[i] = f->sub(v[piv[i]], t);
        }
      }
    }
    // w = v - sum_i c_i red_i, by column chunks (red read once for all vectors)
    for (std::size_t s = 0; s < n; ++s) ws[s] = *vs[s];
    constexpr std::size_t kCols = 256;
    split((P + kCols - 1) / kCols, static_cast<double>(n) * static_cast<double>(k0) * static_cast<double>(P), [&](std::size_t t) {
      const std::size_t a = t * kCols, b = std::min(P, a + kCols), m = b - a;
      std::vector<u128> acc(n * m, 0);
      std::size_t pending = 0;
      const auto flush = [&] {
        for (std::size_t s = 0; s < n; ++s)
          for (std::size_t j = 0; j < m; ++j)
            if (acc[s * m + j]) ws[s][a + j] = f->sub(ws[s][a + j], f->reduce128(acc[s * m + j])), acc[s * m + j] = 0;
        pending = 0;
      };
      for (std::size_t i = 0; i < k0; ++i) {
        const std::uint64_t* r = red[i].data() + a;
        bool any = false;
        for (std::size_t s = 0; s < n; ++s) {
          const std::uint64_t ci = cs[s][i];
          if (!ci) continue;
          any = true;
          u128* ac = acc.data() + s * m;
          for (std::size_t j = 0; j < m; ++j) ac[j] += static_cast<u128>(ci) * r[j];
        }
        if (any && ++pending == 8) flush();
      }
      flush();
    });
  }

  // the remainder (c, w) of v against rows [from, k) in order, given its reduction against the rows before `from`
  void finish_reduce(std::vector<std::uint64_t>& c, std::vector<std::uint64_t>& w, std::size_t from) const {
    const std::size_t k = orig.size(), P = w.size();
    c.resize(k, 0);
    for (std::size_t i = from; i < k; ++i) {
      const std::uint64_t ci = w[piv[i]];
      c[i] = ci;
      if (!ci) continue;
      const std::uint64_t* r = red[i].data();
      for (std::size_t j = 0; j < P; ++j)
        if (r[j]) w[j] = f->sub(w[j], f->mul(ci, r[j]));
    }
  }

  // v's reduction: c (its coordinates on the reduced rows, by forward substitution on their pivot columns) and the
  // remainder w = v - sum_i c_i red_i over every column
  void reduce(const std::vector<std::uint64_t>& v, std::vector<std::uint64_t>& c, std::vector<std::uint64_t>& w) const {
    if (!old_paths()) {
      std::vector<std::vector<std::uint64_t>> cs, ws;
      reduce_many({&v}, orig.size(), cs, ws);
      c = std::move(cs[0]), w = std::move(ws[0]);
      return;
    }
    const std::size_t k = orig.size(), P = v.size();
    c.assign(k, 0);
    for (std::size_t i = 0; i < k; ++i) {
      u128 acc = 0;
      std::uint64_t s = 0;
      for (std::size_t j = 0, n = 0; j < i; ++j) {
        if (!c[j]) continue;
        acc += static_cast<u128>(c[j]) * red[j][piv[i]];
        if (++n == 8) s = f->add(s, f->reduce128(acc)), acc = 0, n = 0;
      }
      s = f->add(s, f->reduce128(acc));
      c[i] = f->sub(v[piv[i]], s);
    }
    // w = v - sum_i c_i red_i over every column
    std::vector<u128> acc(P, 0);
    w = v;
    std::size_t pending = 0;
    const auto flush = [&] {
      for (std::size_t j = 0; j < P; ++j)
        if (acc[j]) w[j] = f->sub(w[j], f->reduce128(acc[j])), acc[j] = 0;
      pending = 0;
    };
    for (std::size_t i = 0; i < k; ++i) {
      if (!c[i]) continue;
      const std::uint64_t ci = c[i];
      const std::uint64_t* r = red[i].data();
      for (std::size_t j = 0; j < P; ++j) acc[j] += static_cast<u128>(ci) * r[j];
      if (++pending == 8) flush();
    }
    flush();
  }

  // y_j = sum_{i >= j} c_i T[i][j]: sum_i c_i red_i = sum_j y_j orig_j
  std::vector<std::uint64_t> combine(const std::vector<std::uint64_t>& c) const {
    const std::size_t k = orig.size();
    std::vector<std::uint64_t> y(k, 0);
    if (old_paths()) {
      for (std::size_t j = 0; j < k; ++j) {
        u128 a = 0;
        std::uint64_t s = 0;
        for (std::size_t i = j, n = 0; i < k; ++i) {
          if (!c[i] || !T[i][j]) continue;
          a += static_cast<u128>(c[i]) * T[i][j];
          if (++n == 8) s = f->add(s, f->reduce128(a)), a = 0, n = 0;
        }
        y[j] = f->add(s, f->reduce128(a));
      }
      return y;
    }
    // row by row (T[i] contiguous), by chunks of j
    constexpr std::size_t kCols = 512;
    split((k + kCols - 1) / kCols, 0.5 * static_cast<double>(k) * static_cast<double>(k), [&](std::size_t t) {
      const std::size_t a = t * kCols, b = std::min(k, a + kCols), m = b - a;
      std::vector<u128> acc(m, 0);
      std::size_t pending = 0;
      const auto flush = [&] {
        for (std::size_t j = 0; j < m; ++j)
          if (acc[j]) y[a + j] = f->add(y[a + j], f->reduce128(acc[j])), acc[j] = 0;
        pending = 0;
      };
      for (std::size_t i = a; i < k; ++i) {
        const std::uint64_t ci = c[i];
        if (!ci) continue;
        const std::uint64_t* Ti = T[i].data();
        const std::size_t hi = std::min(b, i + 1);
        for (std::size_t j = a; j < hi; ++j) acc[j - a] += static_cast<u128>(ci) * Ti[j];
        if (++pending == 8) flush();
      }
      flush();
    });
    return y;
  }

  // When v depends on the kept rows at every column: y with v = sum_j y_j orig_j there; else empty.
  std::vector<std::uint64_t> dependence(const std::vector<std::uint64_t>& v) const {
    std::vector<std::uint64_t> c, w;
    reduce(v, c, w);
    for (const std::uint64_t x : w)
      if (x) return {};
    return combine(c);
  }

  // A round's vectors reduced together against the rows kept so far (slot s = vs[s]; `want[s]` false: skipped); an
  // offer of slot s then finishes against the rows kept after this call. Cleared by add_columns.
  void prepare(const std::vector<std::vector<std::uint64_t>>& vs, const std::vector<char>& want) {
    prep.assign(vs.size(), Prepared{});
    if (old_paths() || orig.empty()) return;
    std::vector<const std::vector<std::uint64_t>*> ptr;
    std::vector<std::size_t> slot;
    for (std::size_t s = 0; s < vs.size(); ++s)
      if (want[s]) ptr.push_back(&vs[s]), slot.push_back(s);
    if (ptr.empty()) return;
    std::vector<std::vector<std::uint64_t>> cs, ws;
    reduce_many(ptr, orig.size(), cs, ws);
    for (std::size_t q = 0; q < slot.size(); ++q) {
      Prepared& p = prep[slot[q]];
      p.ok = true, p.k0 = orig.size(), p.P = vs[slot[q]].size();
      p.c = std::move(cs[q]), p.w = std::move(ws[q]);
    }
  }

  // Keeps v when it is independent of the rows (the pivot: its cheapest nonzero column by `cost`). `slot`: its prepared
  // reduction (prepare), when there is one for a vector of this length.
  bool offer(const std::vector<std::uint64_t>& v, const std::vector<double>& cost, std::size_t slot = SIZE_MAX) {
    const std::size_t k = orig.size(), P = v.size();
    std::vector<std::uint64_t> c, w;
    if (slot < prep.size() && prep[slot].ok && prep[slot].P == P && prep[slot].k0 <= k) {
      c = std::move(prep[slot].c), w = std::move(prep[slot].w);
      const std::size_t k0 = prep[slot].k0;
      prep[slot].ok = false;
      finish_reduce(c, w, k0);
    } else {
      reduce(v, c, w);
    }
    std::size_t best = P;
    for (std::size_t j = 0; j < P; ++j)
      if (w[j] && (best == P || cost[j] < cost[best])) best = j;
    if (best == P) return false;
    // the transform: t = e_k - sum_i c_i T_i
    const std::vector<std::uint64_t> y = combine(c);
    std::vector<std::uint64_t> t(k + 1, 0);
    t[k] = 1;
    for (std::size_t j = 0; j < k; ++j) t[j] = f->neg(y[j]);
    const std::uint64_t inv = f->inv(w[best]);
    for (auto& x : w) x = f->mul(x, inv);
    for (auto& x : t) x = f->mul(x, inv);
    if (old_paths())
      for (auto& row : T) row.push_back(0);  // (only T[i][0..i] is ever read)
    // the new pivot's row of L: the earlier reduced rows at the new pivot column
    std::vector<std::uint64_t> l(k);
    for (std::size_t j = 0; j < k; ++j) l[j] = red[j][best];
    L.push_back(std::move(l));
    orig.push_back(v);
    red.push_back(std::move(w));
    T.push_back(std::move(t));
    piv.push_back(best);
    return true;
  }
};

template <class F>
void parallel_for(std::size_t n, int threads, F&& work) {
  exact::parallel_for(n, threads, std::function<void(std::size_t)>(std::ref(work)));
}

// 2026-12-04, n51: a pivot search's checkpoint file (pivot_checkpoint_path), little-endian raw fields;
// read back by the same build only (the file sits in the item cache's folder of that build's digest)
constexpr char kCkptMagic[9] = "MQMPVCK1";
constexpr char kCkptEnd[9] = "MQMPVEND";
struct CkptOut {
  std::FILE* fp = nullptr;
  bool ok = true;
  std::uint64_t bytes = 0;
  void raw(const void* p, std::size_t n) {
    if (ok && n && std::fwrite(p, 1, n, fp) != n) ok = false;
    bytes += n;
  }
  void u64(std::uint64_t v) { raw(&v, 8); }
  void i64(std::int64_t v) { raw(&v, 8); }
  void dbl(double v) { raw(&v, 8); }
  template <class T>
  void vec(const std::vector<T>& v) {
    static_assert(std::is_trivially_copyable_v<T>);
    u64(v.size());
    raw(v.data(), v.size() * sizeof(T));
  }
};
struct CkptIn {
  std::FILE* fp = nullptr;
  std::string path;
  void raw(void* p, std::size_t n) {
    if (n && std::fread(p, 1, n, fp) != n) throw std::runtime_error("pivots: the checkpoint " + path + " is truncated");
  }
  std::uint64_t u64() {
    std::uint64_t v = 0;
    raw(&v, 8);
    return v;
  }
  std::int64_t i64() { return static_cast<std::int64_t>(u64()); }
  double dbl() {
    double v = 0;
    raw(&v, 8);
    return v;
  }
  // `spare`: capacity reserved beyond the size (rows that will grow)
  template <class T>
  void vec(std::vector<T>& v, std::size_t spare = 0) {
    static_assert(std::is_trivially_copyable_v<T>);
    const std::uint64_t n = u64();
    if (n > (std::uint64_t{1} << 40)) throw std::runtime_error("pivots: the checkpoint " + path + " is damaged");
    v.clear();
    v.reserve(static_cast<std::size_t>(n) + spare);
    v.resize(static_cast<std::size_t>(n));
    raw(v.data(), v.size() * sizeof(T));
  }
};
// the settings a search's decisions read from the environment: a checkpoint resumes only under the same
std::string pivot_search_settings() {
  std::string s;
  for (const char* v : {"MQM_MAX_DRAWS_FACTOR", "MQM_STALL_POINTS", "MQM_NO_POINTS", "MQM_TAIL_AFTER_EMPTY", "MQM_TAIL_FROM_START",
                        "MQM_NO_TAIL_TRIGGER", "MQM_PIVOT_LOW_ONLY", "MQM_FAMILY_TAIL", "MQM_FAMILY_REPEAT", "MQM_FAMILY_TAIL_VEC",
                        "MQM_FAMILY_TAIL_LINKS", "MQM_ECHELON"}) {
    const char* e = std::getenv(v);
    s += std::string(v) + '=' + (e ? e : "(unset)") + ';';
  }
  if (const char* e = std::getenv("MQM_POOL_FACTOR")) s += std::string("MQM_POOL_FACTOR=") + e + ';';  // n52: only when set
  return s;
}

}  // namespace

PivotCertificate certify_basis_pivots(const modp::Fp& f, const Plan& plan, const std::vector<int>& counts,
                                      std::int64_t target, std::uint64_t seed, int threads, int max_rounds,
                                      double step_budget, const std::vector<LetterAction>* symmetry) {
  PivotCertificate out;
  if (target <= 0) return out;
  const SectorLayout lay = sector_layout(plan, counts);
  const EvenMonomials even(f, plan, symmetry);
  const modp::Subsets sub(sector_fermions(plan, counts));
  constexpr std::size_t kRound = 16;  // draws per round: fixed, so the result does not depend on `threads`
  constexpr double kPointCost = 1e30;  // a dense point is a pivot column only where no monomial is
  modp::Rng draws(seed);
  const std::int64_t max_draws = std::getenv("MQM_MAX_DRAWS_FACTOR") ? 200 + std::atoi(std::getenv("MQM_MAX_DRAWS_FACTOR")) * target : 200 + 40 * target;
  // the budget counts members drawn, not attempts: a restricted factor's draw (a subgroup state) fails most of the time
  // (an odd line count, a projected line without a partner), and charging the failures cut sym_qm_d6_hw L6 X^5 to 33
  // members of a budget of 600 (2026-10-11); the attempts are capped separately
  std::int64_t drawn = 0, attempts = 0;
  const std::int64_t max_attempts = 64 * max_draws;
  // The echelon's columns, in arrival order: monomials of the pool (col[j] >= 0, an index into `pool`) and, once a round
  // stalls, dense points (col[j] = -1 - index into `points`): a monomial coefficient is a sparse functional, so the last
  // directions of a large sector can differ from the kept span only at monomials the pool does not hold (measured: SU(3)
  // L10 Pi X^5 psi^2 spent 6,000 of 7,100 draws on its last 5 keys, while dense points finish it in 839 draws); a random
  // point separates every independent draw.
  std::vector<Monomial> pool;
  std::vector<std::int64_t> col;
  std::vector<double> cost;
  std::set<Monomial> in_pool;
  std::vector<SectorPoint> points, images;
  std::vector<LetterAction> action;
  if (symmetry) action = *symmetry;
  const std::uint64_t half = f.inv(2);
  std::vector<std::unique_ptr<MonomialNetwork>> kept;
  std::vector<std::vector<modp::Tensor>> kept_nodes;
  GrowingEchelon ech{&f, {}, {}, {}, {}};
  ech.threads = threads;
  std::atomic<std::uint64_t> steps{0}, setup{0};
  std::atomic<bool> over{false};
  // Past `step_budget` the members kept so far stay and the sector is finished by the cheaper route on measured work
  // (measured 2026-10-08, SU(2) L14 vacuum: a rank-111 sector kept 75 members within its budget of 81 s of steps, then
  // the restart at points from zero ran past 15 min against its dense estimate of 162 s): `finishing` (no budget) with
  // the pivots going on, or also `points_only` (no new monomials, no tail search; the echelon cut to the kept members'
  // pivot columns, dense points for the remaining rank).
  bool finishing = false, points_only = false;
  // A draw stall: a round that keeps nothing although dense points (which separate every independent draw) are among the
  // columns -- the draws, not the probes, miss the last directions. From then on the draws take the tail shapes
  // (tail_seed; modp::random_member): measured 2026-10-08, SU(2) L14 X^2 psi^8 stalled at rank 100 of 111 for 1,000+ s.
  bool tail_draws = false;
  // 2026-12-04, build n50: MQM_TAIL_FROM_START=1 draws the tail shapes from the first draw, as tagged
  // tail seeds, so every later step rebuilds the same members from the seeds alone. For a sector whose last keys only
  // the tail shapes reach and whose missing count stays below the tail trigger's bound (SU(4) L12 psi:8: the ordinary
  // draws stop at 207 of 208; tail shapes from the start: 208 in 313 draws, 5 min on 6 threads). Not
  // MQM_FAMILY_TAIL=2: that env shapes the draws without tagging their seeds, so a later step without it rebuilds
  // other members (its cache entries are not usable). Unset = unchanged.
  static const bool tail_from_start = std::getenv("MQM_TAIL_FROM_START") != nullptr;
  if (tail_from_start) {
    tail_draws = true;
    out.tail_from = 0;
  }
  int poor_rounds = 0;  // consecutive rounds keeping fewer than one draw in eight
  // 2026-12-04, build n52: MQM_POOL_FACTOR=K (K >= 2) prices K times the pool below (K x (2 x missing + 8)
  // draws; the pricing then in parallel, the same prices) and offers only its cheapest 2 x missing + 8, then draws a
  // fresh pool. Default (unset or 1): each pool of 2 x missing + 8 is offered whole, cheapest first, so its dearest
  // members are valued too: SU(4) L12 X:6,psi:4 (canonical 1547, n48) past 93 % kept ~4 of a round's 16 draws at any
  // price, while its rounds grew to 70-1,900 s (a draw is valued at every column, ~96,000, at a cost that grows with
  // its price). After a cheap walk that kept fewer than one draw in 16 the next pool is n51's (priced 2 x missing + 8,
  // offered whole), so a sector whose last directions only dear members reach still gets them. Unset: unchanged.
  static const int pool_factor = std::getenv("MQM_POOL_FACTOR") ? std::max(1, std::atoi(std::getenv("MQM_POOL_FACTOR"))) : 1;
  std::int64_t pool_kept0 = 0, pool_walked = 0;  // n52: kept at the pool's start; its draws offered so far
  bool pool_full = false;  // n52: the pool under way is offered whole
  bool first_pool = true;
  int empty_rounds = 0;  // consecutive rounds keeping nothing (MQM_TAIL_AFTER_EMPTY, below)
  // the values of a network at points [from, to): (N(x) + N(Cx)) / 2 under a twisted symmetry, as certify_basis
  const auto at_points = [&](const std::vector<modp::Tensor>& nodes, std::size_t from, std::size_t to) {
    const std::vector<SectorPoint> xs(points.begin() + static_cast<std::ptrdiff_t>(from), points.begin() + static_cast<std::ptrdiff_t>(to));
    std::vector<std::uint64_t> v = sector_values(f, plan, lay, nodes, xs, sub);
    if (!action.empty()) {
      const std::vector<SectorPoint> ys(images.begin() + static_cast<std::ptrdiff_t>(from), images.begin() + static_cast<std::ptrdiff_t>(to));
      const std::vector<std::uint64_t> w = sector_values(f, plan, lay, nodes, ys, sub);
      for (std::size_t q = 0; q < v.size(); ++q) v[q] = f.mul(half, f.add(v[q], w[q]));
    }
    return v;
  };
  // the same at the points of the given indices
  const auto at_point_list = [&](const std::vector<modp::Tensor>& nodes, const std::vector<int>& idx) {
    std::vector<SectorPoint> xs, ys;
    for (const int i : idx) xs.push_back(points[static_cast<std::size_t>(i)]);
    std::vector<std::uint64_t> v = sector_values(f, plan, lay, nodes, xs, sub);
    if (!action.empty()) {
      for (const int i : idx) ys.push_back(images[static_cast<std::size_t>(i)]);
      const std::vector<std::uint64_t> w = sector_values(f, plan, lay, nodes, ys, sub);
      for (std::size_t q = 0; q < v.size(); ++q) v[q] = f.mul(half, f.add(v[q], w[q]));
    }
    return v;
  };
  struct Priced {
    double cost;
    std::int64_t order;
    std::uint64_t seed;
  };
  // The dense points a stalled round adds (and so the targeted search's budget, priced as those points): max(4, target -
  // kept), from rank 1,000 up at most MQM_STALL_POINTS (default 32; 0: no cap) at a time (2026-11-25).
  // Measured SU(3) L12 Pi:1,X:4,psi:4 (rank 8,224, pi, 9 threads): the first stall, at 6,963 kept, added 1,261 points:
  // 1,042 s valuing the kept members there and 537 s of targeted search on a budget of that price, for 5 keys; every later
  // draw is then valued at every point column, and every later stall added as many again (workstation C: 9.5 h in this sector).
  // Capped, the points come as the stalls ask for them. Below rank 1,000 (every SU(3) L11 sector) nothing changes; a
  // capped sector's members and probes may differ from the uncapped run's, both certified bases of the same space.
  const auto stall_points = [&]() -> std::int64_t {
    const std::int64_t want = std::max<std::int64_t>(4, target - static_cast<std::int64_t>(kept.size()));
    static const std::int64_t cap = std::getenv("MQM_STALL_POINTS") ? std::atoll(std::getenv("MQM_STALL_POINTS")) : 32;
    return target >= 1000 && cap > 0 ? std::min(want, std::max<std::int64_t>(cap, 4)) : want;
  };
  bool stopped = false;
  // MQM_KEYS_PHASES=1 (2026-11-25): wall seconds per phase of this search, the process CPU seconds (their
  // ratio: the busy threads), and a progress line about once a minute. Timing only: nothing computed depends on it.
  struct KeyPhases {
    enum { kPrice, kBuild, kAddCol, kEvalMono, kEvalPts, kEchelon, kTail, kStallPts, kFinish, kN };
    bool on = std::getenv("MQM_KEYS_PHASES") != nullptr;
    double t[kN] = {};
    std::int64_t stalls = 0, tails = 0;
    std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now(), last = start;
    double cpu0 = cpu();
    static double cpu() {
      timespec ts{};
      clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &ts);
      return static_cast<double>(ts.tv_sec) + 1e-9 * static_cast<double>(ts.tv_nsec);
    }
    static double since(std::chrono::steady_clock::time_point t0) {
      return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    }
    std::string line() const {
      static const char* names[kN] = {"price", "build", "addcol", "evalmono", "evalpts", "echelon", "tail", "stallpts", "finish"};
      const double wall = since(start);
      char b[96];
      std::snprintf(b, sizeof b, "%.1f s, cpu %.1f s (%.2f busy)", wall, cpu() - cpu0, wall > 0 ? (cpu() - cpu0) / wall : 0.0);
      std::string out = b;
      for (int i = 0; i < kN; ++i) {
        std::snprintf(b, sizeof b, " %s %.1f", names[i], t[i]);
        out += b;
      }
      return out;
    }
  } ph;
  struct PhaseSpan {  // adds the wall time of its scope to one phase
    KeyPhases& ph;
    int i;
    std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
    ~PhaseSpan() {
      if (ph.on) ph.t[i] += KeyPhases::since(t0);
    }
  };
  struct PhaseEnd {  // the summary line, on every way out
    const KeyPhases& ph;
    const std::vector<std::unique_ptr<MonomialNetwork>>& kept;
    const PivotCertificate& out;
    const std::vector<std::int64_t>& col;
    std::int64_t target;
    ~PhaseEnd() {
      if (!ph.on) return;
      std::size_t pts = 0;
      for (const std::int64_t c : col) pts += c < 0 ? 1 : 0;
      std::fprintf(stderr, "pivots done r=%lld: kept %zu, draws %lld, rounds %lld, stalls %lld, tail monomials %lld, columns %zu (%zu points), %s\n",
                   static_cast<long long>(target), kept.size(), static_cast<long long>(out.basis.candidates),
                   static_cast<long long>(out.rounds), static_cast<long long>(ph.stalls),
                   static_cast<long long>(out.tail_monomials), col.size(), pts, ph.line().c_str());
    }
  } ph_end{ph, kept, out, col, target};
  // ---- 2026-12-04, build n51: checkpoints (pivot_checkpoint_path, monomials.h). The state between rounds:
  // the counters and the draw generator, the pool of draws under way and the next round's place in it, the kept members'
  // seeds, the monomial columns and the column list with its prices, the number of dense points (regenerated from the
  // seed: a prefix of the same list), and the echelon's rows (originals, reduced rows, transforms, pivots; L is read off
  // the reduced rows). The kept networks are rebuilt from their seeds. Only a search without a round limit or step
  // budget (the keys step's): `over`, `finishing`, `points_only` and `stopped` stay false there. A search under
  // MQM_ECHELON=old is not checkpointed (its transform rows have another length).
  const std::string ckpt_path =
      max_rounds < 0 && step_budget < 0 && !GrowingEchelon::old_paths() ? pivot_checkpoint_path() : std::string();
  const double ckpt_every = std::getenv("MQM_KEYS_CKPT_SECONDS") ? std::atof(std::getenv("MQM_KEYS_CKPT_SECONDS")) : 3600.0;
  auto ckpt_last = std::chrono::steady_clock::now();
  const auto write_checkpoint = [&](const std::vector<Priced>& priced, std::size_t lo) {
    const auto t0 = std::chrono::steady_clock::now();
    const std::string tmp = ckpt_path + ".tmp";
    std::FILE* fp = std::fopen(tmp.c_str(), "wb");
    if (!fp) {
      std::fprintf(stderr, "pivots r=%lld: checkpoint NOT written (cannot open %s)\n", static_cast<long long>(target), tmp.c_str());
      return;
    }
    std::vector<char> buffer(std::size_t{1} << 26);
    std::setvbuf(fp, buffer.data(), _IOFBF, buffer.size());
    CkptOut o{fp};
    o.raw(kCkptMagic, 8);
    o.u64(pool_factor > 1 ? 2 : 1);  // version (2: n52's pool fields before the end mark)
    o.i64(target);
    o.u64(seed);
    o.vec(std::vector<std::int64_t>(counts.begin(), counts.end()));
    const std::string settings = pivot_search_settings();
    o.u64(settings.size());
    o.raw(settings.data(), settings.size());
    o.i64(drawn), o.i64(attempts), o.u64(draws.state);
    o.i64(out.rounds), o.i64(out.basis.candidates), o.i64(out.tail_from), o.i64(out.tail_monomials);
    o.u64(out.tail_steps), o.u64(steps.load()), o.u64(setup.load());
    o.u64(tail_draws ? 1 : 0), o.i64(poor_rounds), o.i64(empty_rounds), o.i64(ph.stalls), o.i64(ph.tails);
    for (int i = 0; i < KeyPhases::kN; ++i) o.dbl(ph.t[i]);
    o.dbl(KeyPhases::since(ph.start)), o.dbl(KeyPhases::cpu() - ph.cpu0);
    o.u64(lo);
    o.u64(priced.size());
    for (const Priced& p : priced) o.dbl(p.cost), o.i64(p.order), o.u64(p.seed);
    o.vec(out.basis.members);
    o.u64(pool.size());
    for (const Monomial& q : pool) {
      o.u64(q.comps.size());
      for (const std::vector<int>& l : q.comps) o.vec(l);
    }
    o.vec(col), o.vec(cost);
    o.u64(points.size());
    o.u64(ech.orig.size()), o.u64(col.size());
    for (std::size_t i = 0; i < ech.orig.size(); ++i) o.vec(ech.orig[i]), o.vec(ech.red[i]), o.vec(ech.T[i]);
    o.vec(ech.piv);
    if (pool_factor > 1) o.i64(pool_kept0), o.i64(pool_walked), o.u64(pool_full ? 1 : 0), o.u64(first_pool ? 1 : 0);
    o.raw(kCkptEnd, 8);
    bool ok = o.ok && std::fflush(fp) == 0 && ::fsync(::fileno(fp)) == 0;
    ok = std::fclose(fp) == 0 && ok;
    if (ok) ok = std::rename(tmp.c_str(), ckpt_path.c_str()) == 0;
    if (!ok) std::remove(tmp.c_str());
    std::fprintf(stderr, "pivots r=%lld: checkpoint %s: kept %zu, draws %lld, rounds %lld, columns %zu, %.2f GB in %.1f s\n",
                 static_cast<long long>(target), ok ? "written" : "NOT written (a write error)", kept.size(),
                 static_cast<long long>(out.basis.candidates), static_cast<long long>(out.rounds), col.size(),
                 1e-9 * static_cast<double>(o.bytes), KeyPhases::since(t0));
  };
  // the resume: the pool under way and the round to start at
  bool resume_pool = false;
  std::vector<Priced> resume_priced;
  std::size_t resume_lo = 0;
  if (!ckpt_path.empty()) {
    if (std::FILE* fp = std::fopen(ckpt_path.c_str(), "rb")) {
      const auto t0 = std::chrono::steady_clock::now();
      struct Closer {
        std::FILE* fp;
        ~Closer() { std::fclose(fp); }
      } closer{fp};
      std::vector<char> buffer(std::size_t{1} << 26);
      std::setvbuf(fp, buffer.data(), _IOFBF, buffer.size());
      CkptIn in{fp, ckpt_path};
      const auto refuse = [&](const std::string& why) {
        throw std::runtime_error("pivots: the checkpoint " + ckpt_path + " " + why + " (remove it to start this sector afresh)");
      };
      char magic[8];
      in.raw(magic, 8);
      if (std::memcmp(magic, kCkptMagic, 8) != 0) refuse("is not a pivot checkpoint");
      const std::uint64_t version = in.u64();
      if (version != (pool_factor > 1 ? 2u : 1u)) refuse("is of another version (" + std::to_string(version) + ")");
      const std::int64_t c_target = in.i64();
      const std::uint64_t c_seed = in.u64();
      std::vector<std::int64_t> c_counts;
      in.vec(c_counts);
      if (c_target != target || c_seed != seed || c_counts != std::vector<std::int64_t>(counts.begin(), counts.end()))
        refuse("is of another sector");
      std::string settings(static_cast<std::size_t>(in.u64()), '\0');
      if (settings.size() > 4096) refuse("is damaged");
      in.raw(settings.data(), settings.size());
      if (settings != pivot_search_settings()) refuse("was written under other settings: " + settings + " (now " + pivot_search_settings() + ")");
      drawn = in.i64(), attempts = in.i64(), draws.state = in.u64();
      out.rounds = in.i64(), out.basis.candidates = in.i64(), out.tail_from = in.i64(), out.tail_monomials = in.i64();
      out.tail_steps = in.u64(), steps = in.u64(), setup = in.u64();
      tail_draws = in.u64() != 0;
      poor_rounds = static_cast<int>(in.i64()), empty_rounds = static_cast<int>(in.i64());
      ph.stalls = in.i64(), ph.tails = in.i64();
      for (int i = 0; i < KeyPhases::kN; ++i) ph.t[i] = in.dbl();
      const double wall_before = in.dbl(), cpu_before = in.dbl();
      resume_lo = static_cast<std::size_t>(in.u64());
      resume_priced.resize(static_cast<std::size_t>(in.u64()));
      for (Priced& p : resume_priced) p.cost = in.dbl(), p.order = in.i64(), p.seed = in.u64();
      in.vec(out.basis.members);
      pool.resize(static_cast<std::size_t>(in.u64()));
      for (Monomial& q : pool) {
        q.comps.resize(static_cast<std::size_t>(in.u64()));
        for (std::vector<int>& l : q.comps) in.vec(l);
      }
      in.vec(col), in.vec(cost);
      const std::uint64_t npts = in.u64();
      const std::size_t k = static_cast<std::size_t>(in.u64()), P = static_cast<std::size_t>(in.u64());
      ech.orig.resize(k), ech.red.resize(k), ech.T.resize(k);
      for (std::size_t i = 0; i < k; ++i) {
        in.vec(ech.orig[i], P / 8 + 64), in.vec(ech.red[i], P / 8 + 64), in.vec(ech.T[i]);
        if (ech.orig[i].size() != P || ech.red[i].size() != P || ech.T[i].size() != i + 1) refuse("has rows of the wrong length");
      }
      in.vec(ech.piv);
      if (version == 2) {
        pool_kept0 = in.i64(), pool_walked = in.i64();
        pool_full = in.u64() != 0, first_pool = in.u64() != 0;
      }
      in.raw(magic, 8);
      if (std::memcmp(magic, kCkptEnd, 8) != 0) refuse("has no end mark");
      // consistency: sizes, column references, every reduced row 1 at its pivot
      if (col.size() != P || cost.size() != P || out.basis.members.size() != k || ech.piv.size() != k ||
          resume_lo >= resume_priced.size() || npts > (std::uint64_t{1} << 31))
        refuse("is inconsistent (sizes)");
      for (const std::int64_t c : col)
        if (c >= 0 ? static_cast<std::size_t>(c) >= pool.size() : static_cast<std::uint64_t>(-1 - c) >= npts) refuse("is inconsistent (columns)");
      for (std::size_t i = 0; i < k; ++i)
        if (ech.piv[i] >= P || ech.red[i][ech.piv[i]] != 1) refuse("is inconsistent (pivots)");
      for (const Monomial& q : pool) in_pool.insert(q);
      if (npts > 0) {
        points = sector_points(f, plan, counts, static_cast<int>(npts), seed);
        if (!action.empty())
          for (const SectorPoint& x : points) images.push_back(act(f, plan, action, x));
      }
      // L: the earlier reduced rows at each row's pivot column
      ech.L.resize(k);
      parallel_for(k, threads, [&](std::size_t i) {
        ech.L[i].resize(i);
        for (std::size_t j = 0; j < i; ++j) ech.L[i][j] = ech.red[j][ech.piv[i]];
      });
      const double t_load = KeyPhases::since(t0);
      // the kept networks from their seeds, as a round builds them
      kept.resize(k), kept_nodes.resize(k);
      std::atomic<bool> failed{false};
      parallel_for(k, threads, [&](std::size_t j) {
        if (!draw_member(f, plan, lay, out.basis.members[j], kept_nodes[j])) {
          failed = true;
          return;
        }
        kept[j] = std::make_unique<MonomialNetwork>(f, plan, lay, kept_nodes[j]);
      });
      if (failed) refuse("names a member that draws nothing");
      ph.start -= std::chrono::duration_cast<std::chrono::steady_clock::duration>(std::chrono::duration<double>(wall_before));
      ph.cpu0 -= cpu_before;
      ph.last = std::chrono::steady_clock::now();
      ckpt_last = ph.last;
      resume_pool = true;
      std::fprintf(stderr, "pivots r=%lld: resumed from %s: kept %zu, draws %lld, rounds %lld, stalls %lld, columns %zu (%llu points), the next round at draw %zu of %zu; %.1f s to read, %.1f s to rebuild the networks\n",
                   static_cast<long long>(target), ckpt_path.c_str(), kept.size(), static_cast<long long>(out.basis.candidates),
                   static_cast<long long>(out.rounds), static_cast<long long>(ph.stalls), col.size(),
                   static_cast<unsigned long long>(npts), resume_lo, resume_priced.size(), t_load, KeyPhases::since(t0) - t_load);
    }
  }
  for (;;) {  // (a second pass after the budget: finishing)
  while (!stopped && !over && static_cast<std::int64_t>(kept.size()) < target && drawn < max_draws && attempts < max_attempts) {
    // a pool of draws priced by their planned contraction work, offered cheapest first (as certify_basis)
    const std::int64_t want = 2 * (target - static_cast<std::int64_t>(kept.size())) + 8;
    std::vector<Priced> priced;
    std::size_t lo_start = 0;  // (n51: a resumed search's first pool is the checkpoint's, from its next round on)
    std::optional<PhaseSpan> price_span(std::in_place, PhaseSpan{ph, KeyPhases::kPrice});
    if (resume_pool) {
      priced = std::move(resume_priced);
      lo_start = resume_lo;
      resume_pool = false;
    } else if (pool_factor > 1) {
      // n52 (MQM_POOL_FACTOR, above): the mode from the last walk; draws priced in chunks in parallel, taken in order
      // (the seeds, attempts and draw numbers of the serial loop below, so nothing depends on the threads)
      if (!first_pool) pool_full = (static_cast<std::int64_t>(kept.size()) - pool_kept0) * 16 < pool_walked;
      first_pool = false;
      const std::int64_t count = pool_full ? want : want * pool_factor;
      constexpr std::size_t kChunk = 4096;
      while (static_cast<std::int64_t>(priced.size()) < count && drawn < max_draws && attempts < max_attempts) {
        modp::Rng ahead = draws;
        std::vector<std::uint64_t> seeds(kChunk);
        for (std::uint64_t& sd : seeds) {
          const std::uint64_t x = ahead.next();
          sd = tail_draws ? tail_seed(x) : x;
        }
        std::vector<double> price(kChunk, 0);
        std::vector<char> ok(kChunk, 0);
        parallel_for(kChunk, threads, [&](std::size_t i) {
          std::vector<modp::Tensor> nodes;
          if (draw_member(f, plan, lay, seeds[i], nodes)) ok[i] = 1, price[i] = sector_cost(plan, lay, nodes, 1, sub);
        });
        for (std::size_t i = 0; i < kChunk && static_cast<std::int64_t>(priced.size()) < count && drawn < max_draws &&
                                attempts < max_attempts; ++i) {
          draws.next();
          ++attempts;
          if (!ok[i]) continue;
          ++drawn;
          priced.push_back(Priced{price[i], drawn, seeds[i]});
        }
      }
      std::sort(priced.begin(), priced.end(), [](const Priced& a, const Priced& b) {
        return a.cost < b.cost || (a.cost == b.cost && a.order < b.order);
      });
      const std::size_t all = priced.size();
      const double cut = all ? priced[std::min<std::size_t>(all, static_cast<std::size_t>(want)) - 1].cost : 0;
      const double median = all ? priced[all / 2].cost : 0, dearest = all ? priced.back().cost : 0;
      if (!pool_full && static_cast<std::int64_t>(all) > want) priced.resize(static_cast<std::size_t>(want));
      if (ph.on && all)
        std::fprintf(stderr, "pivots r=%lld: kept %zu, pool %s: %zu priced, offering %zu (prices: cheapest %.3g, cut %.3g, median %.3g, dearest %.3g)%s\n",
                     static_cast<long long>(target), kept.size(), pool_full ? "whole" : "cut", all, priced.size(),
                     priced.front().cost, cut, median, dearest,
                     pool_full ? " (the last walk kept fewer than one draw in 16)" : "");
      pool_kept0 = static_cast<std::int64_t>(kept.size());
      pool_walked = 0;
    } else {
      while (static_cast<std::int64_t>(priced.size()) < want && drawn < max_draws && attempts < max_attempts) {
        const std::uint64_t s = tail_draws ? tail_seed(draws.next()) : draws.next();
        ++attempts;
        std::vector<modp::Tensor> nodes;
        if (!draw_member(f, plan, lay, s, nodes)) continue;
        ++drawn;
        priced.push_back(Priced{sector_cost(plan, lay, nodes, 1, sub), drawn, s});
      }
      std::sort(priced.begin(), priced.end(), [](const Priced& a, const Priced& b) {
        return a.cost < b.cost || (a.cost == b.cost && a.order < b.order);
      });
    }
    price_span.reset();
    static const bool debug_prices = std::getenv("MQM_DEBUG_PRICES") != nullptr;  // TEMP (su2, 2026-11-24): the draws' prices
    if (debug_prices && !priced.empty()) {
      double sum = 0;
      for (const Priced& pr : priced) sum += pr.cost;
      std::fprintf(stderr, "prices r=%lld kept %zu: %zu draws, planned macs min %.3g, quartiles %.3g %.3g %.3g, max %.3g, sum %.3g (the dearest eighth: %.0f%% of it)\n",
                   static_cast<long long>(target), kept.size(), priced.size(), priced.front().cost, priced[priced.size() / 4].cost,
                   priced[priced.size() / 2].cost, priced[3 * priced.size() / 4].cost, priced.back().cost, sum,
                   [&] { double top = 0; for (std::size_t i = priced.size() - (priced.size() + 7) / 8; i < priced.size(); ++i) top += priced[i].cost; return 100 * top / sum; }());
    }
    for (std::size_t lo = lo_start; lo < priced.size() && static_cast<std::int64_t>(kept.size()) < target; lo += kRound) {
      if (!ckpt_path.empty() && KeyPhases::since(ckpt_last) >= ckpt_every) {  // n51: between rounds
        write_checkpoint(priced, lo);
        ckpt_last = std::chrono::steady_clock::now();
      }
      struct RoundNote {  // TEMP (MQM_DEBUG_PRICES): the round's prices, what it kept and its wall time, when it ends
        const std::vector<Priced>* priced;
        std::size_t lo;
        const std::vector<std::unique_ptr<MonomialNetwork>>* kept;
        std::size_t before;
        std::chrono::steady_clock::time_point t0;
        bool on;
        ~RoundNote() {
          if (!on) return;
          const std::size_t n = std::min<std::size_t>(16, priced->size() - lo);
          double sum = 0;
          for (std::size_t c = 0; c < n; ++c) sum += (*priced)[lo + c].cost;
          std::fprintf(stderr, "  round at draw %zu: %zu draws, macs sum %.3g max %.3g, kept %zu, %.2f s\n", lo, n, sum,
                       (*priced)[lo + n - 1].cost, kept->size() - before,
                       std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
        }
      } round_note{&priced, lo, &kept, kept.size(), std::chrono::steady_clock::now(), debug_prices};
      if (max_rounds >= 0 && out.rounds >= max_rounds) {
        stopped = true;
        break;
      }
      ++out.rounds;
      const std::size_t n = std::min(kRound, priced.size() - lo);
      pool_walked += static_cast<std::int64_t>(n);  // n52 (only read under MQM_POOL_FACTOR)
      // every unit of coefficient work is charged as it is done; past `step_budget` the remaining work is skipped and
      // the run stops (the decision depends only on the round's total, so not on the threads)
      const auto charge = [&](std::uint64_t delta) {
        if (static_cast<double>(steps.fetch_add(delta) + delta) > step_budget && step_budget >= 0 && !finishing) over = true;
      };
      // the round's networks and, from each one's support, a low-entropy and a random monomial (even ones only)
      std::vector<std::unique_ptr<MonomialNetwork>> nets(n);
      std::vector<std::vector<modp::Tensor>> round_nodes(n);
      std::vector<std::vector<Monomial>> found(n);
      std::optional<PhaseSpan> build_span(std::in_place, PhaseSpan{ph, KeyPhases::kBuild});
      parallel_for(n, threads, [&](std::size_t c) {
        if (over) return;
        const std::uint64_t before = t_steps;
        const std::uint64_t mac0 = modp::graded_stats().macs;
        draw_member(f, plan, lay, priced[lo + c].seed, round_nodes[c]);
        nets[c] = std::make_unique<MonomialNetwork>(f, plan, lay, round_nodes[c]);
        setup += modp::graded_stats().macs - mac0;
        modp::Rng rng(priced[lo + c].seed ^ 0x6D6F6E6F6D69616Cull);
        // a low-entropy monomial (repeated boson components: few arrangements) and a random one (the diversity that
        // separates the draws: measured, cheaper random ones separate worse and cost more draws)
        // TEMP diagnosis (2026-10-08, key-basis heights): MQM_PIVOT_LOW_ONLY=1 samples three low-entropy monomials, no
        // random one (old's pivots are the cheapest multisets: is our pool's random half what makes the rows dense?)
        static const bool low_only = std::getenv("MQM_PIVOT_LOW_ONLY") != nullptr;
        for (int kind = 0; kind < (points_only ? 0 : low_only ? 3 : 2); ++kind)
          for (int attempt = 0; attempt < 8; ++attempt) {
            Monomial q;
            if (!nets[c]->sample_support(rng, q, 1 << 16, low_only || kind == 0)) break;
            if (even.accepts(q)) {
              found[c].push_back(std::move(q));
              break;
            }
          }
        charge(t_steps - before);
      });
      build_span.reset();
      if (over) break;
      // the new monomials join the pool in draw order; the kept members' coefficients there extend the echelon
      std::vector<Monomial> fresh;
      for (std::size_t c = 0; c < n; ++c)
        for (Monomial& q : found[c])
          if (in_pool.insert(q).second) fresh.push_back(std::move(q));
      if (!fresh.empty()) {
        const PhaseSpan addcol_span{ph, KeyPhases::kAddCol};
        std::vector<std::vector<std::uint64_t>> at(kept.size(), std::vector<std::uint64_t>(fresh.size()));
        parallel_for(kept.size(), threads, [&](std::size_t k) {
          for (std::size_t q = 0; q < fresh.size() && !over; ++q) {
            const std::uint64_t before = t_steps;
            at[k][q] = kept[k]->coefficient(fresh[q]);
            charge(t_steps - before);
          }
        });
        if (over) break;
        ech.add_columns(at);
        for (Monomial& q : fresh) {
          col.push_back(static_cast<std::int64_t>(pool.size()));
          cost.push_back(arrangements(q));
          pool.push_back(std::move(q));
        }
      }
      // the round's vectors over every column, offered in price order; computed costliest draw first (the draws are
      // sorted by price, so the threads finish together)
      std::vector<std::vector<std::uint64_t>> vecs(n, std::vector<std::uint64_t>(col.size()));
      // The round's vectors at the columns [from, col.size()), for the draws `which` accepts. Monomial columns: per draw
      // (a network's lazily valued pieces are not shared between threads), dearest first. Point columns: by (draw, a few
      // points), so the threads share a dear draw (measured 2026-11-24, SU(2) L12 psi^8 on 4 threads: in 17 of 40 stack
      // samples one thread was alone in the round's dearest draw, one batched contraction over all its points, while
      // the other three had nothing left). The values do not depend on the split, so nothing depends on the threads.
      const auto evaluate = [&](std::size_t from, const std::function<bool(std::size_t)>& which) {
        std::optional<PhaseSpan> mono_span(std::in_place, PhaseSpan{ph, KeyPhases::kEvalMono});
        {
          // By tasks of (draw, chunk of columns), the dearest draws first, a draw's lazy pieces memoized per thread
          // (MonomialNetwork::begin_shared): one thread a draw left 4 of 9 threads idle on SU(3) L12 X^6 psi^4
          // (2026-11-25), since 16 draws of unequal price do not share out evenly. The values and the steps charged
          // per coefficient are the same; MQM_EVAL_BY_DRAW=1: a thread a draw, as before.
          std::vector<std::size_t> mj, ds;  // the monomial columns; the draws, dearest first
          for (std::size_t j = from; j < col.size(); ++j)
            if (col[j] >= 0) mj.push_back(j);
          for (std::size_t i = 0; i < n; ++i)
            if (which(n - 1 - i)) ds.push_back(n - 1 - i);
          static const bool by_draw = std::getenv("MQM_EVAL_BY_DRAW") != nullptr;
          const std::size_t width = static_cast<std::size_t>(std::max(1, threads));
          const std::size_t chunk = by_draw || width == 1 ? std::max<std::size_t>(mj.size(), 1)
                                                          : std::max<std::size_t>(32, (ds.size() * mj.size() + 8 * width - 1) / (8 * width));
          const std::size_t chunks = mj.empty() ? 0 : (mj.size() + chunk - 1) / chunk;
          const bool shared = chunks > 1;
          if (shared)
            for (const std::size_t c : ds) nets[c]->begin_shared(static_cast<int>(width) + 1);
          static std::atomic<unsigned> epochs{0};
          const unsigned epoch = ++epochs;
          std::atomic<int> slots{0};
          parallel_for(ds.size() * chunks, threads, [&](std::size_t t) {
            thread_local unsigned my_epoch = 0;
            thread_local int my_slot = -1;
            if (my_epoch != epoch) my_epoch = epoch, my_slot = slots++;
            if (shared && my_slot > static_cast<int>(width)) throw std::logic_error("certify_basis_pivots: more threads than memo slots");
            const std::size_t c = ds[t / chunks], q0 = (t % chunks) * chunk, q1 = std::min(mj.size(), q0 + chunk);
            MonomialNetwork::set_memo_slot(shared ? my_slot : -1);
            for (std::size_t q = q0; q < q1 && !over; ++q) {
              const std::size_t j = mj[q];
              const std::uint64_t before = t_steps;
              vecs[c][j] = nets[c]->coefficient(pool[static_cast<std::size_t>(col[j])]);
              charge(t_steps - before);
            }
            MonomialNetwork::set_memo_slot(-1);
          });
          if (shared)
            for (const std::size_t c : ds) nets[c]->end_shared();
        }
        mono_span.reset();
        if (over) return;
        const PhaseSpan pts_span{ph, KeyPhases::kEvalPts};
        // point columns (consecutive indices, except after points_only: the kept members' pivot points, then the new ones)
        std::vector<std::size_t> pj;
        std::vector<int> idx;
        for (std::size_t j = from; j < col.size(); ++j)
          if (col[j] < 0) pj.push_back(j), idx.push_back(static_cast<int>(-1 - col[j]));
        if (pj.empty()) return;
        std::vector<std::size_t> draws;  // dearest first
        for (std::size_t i = 0; i < n; ++i)
          if (which(n - 1 - i)) draws.push_back(n - 1 - i);
        static const bool whole = std::getenv("MQM_POINTS_WHOLE") != nullptr;  // TEMP: a draw's points in one contraction, as before
        const std::size_t width = static_cast<std::size_t>(std::max(1, threads));
        const std::size_t chunk = whole ? pj.size() : std::clamp<std::size_t>((pj.size() + width - 1) / width, 1, 4);
        const std::size_t chunks = (pj.size() + chunk - 1) / chunk;
        parallel_for(draws.size() * chunks, threads, [&](std::size_t t) {
          const std::size_t c = draws[t / chunks], c0 = (t % chunks) * chunk, c1 = std::min(pj.size(), c0 + chunk);
          const std::vector<int> part(idx.begin() + static_cast<std::ptrdiff_t>(c0), idx.begin() + static_cast<std::ptrdiff_t>(c1));
          const std::vector<std::uint64_t> v = at_point_list(round_nodes[c], part);
          for (std::size_t q = c0; q < c1; ++q) vecs[c][pj[q]] = v[q - c0];
        });
      };
      evaluate(0, [](std::size_t) { return true; });
      if (over) break;
      std::vector<char> offered(n, 0);
      std::size_t accepted = 0;
      const auto offer_round = [&] {
        const PhaseSpan echelon_span{ph, KeyPhases::kEchelon};
        {  // the round's open draws reduced together first (GrowingEchelon::prepare)
          std::vector<char> want(n);
          for (std::size_t c = 0; c < n; ++c) want[c] = offered[c] != 2;
          ech.prepare(vecs, want);
        }
        for (std::size_t c = 0; c < n && static_cast<std::int64_t>(kept.size()) < target; ++c) {
          if (offered[c] == 2) continue;  // kept already
          if (!offered[c]) ++out.basis.candidates;
          offered[c] = 1;
          if (!ech.offer(vecs[c], cost, c)) continue;
          offered[c] = 2;
          ++accepted;
          out.basis.members.push_back(priced[lo + c].seed);
          if (std::getenv("MQM_DEBUG_CURVE")) {  // profiling: draws at which the rank reaches 50, 90, 99 and 100 percent
            const std::size_t k = out.basis.members.size();
            for (const double frac : {0.5, 0.9, 0.99, 1.0})
              if (k == static_cast<std::size_t>(std::ceil(frac * static_cast<double>(target))))
                std::fprintf(stderr, "curve r=%lld rank %zu (%.0f%%) after %lld draws, pool %zu, points %zu\n",
                             static_cast<long long>(target), k, 100 * frac, static_cast<long long>(out.basis.candidates),
                             pool.size(), points.size());
          }
          kept.push_back(std::move(nets[c]));
          kept_nodes.push_back(round_nodes[c]);
        }
      };
      offer_round();
      if (accepted == 0 && static_cast<std::int64_t>(kept.size()) < target && !kept.empty() && !points_only) {
        ++ph.tails;
        const double ech0 = ph.t[KeyPhases::kEchelon], mono0 = ph.t[KeyPhases::kEvalMono];
        struct TailSpan {
          KeyPhases& ph;
          double ech0, mono0;
          std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
          ~TailSpan() {
            if (ph.on) ph.t[KeyPhases::kTail] += KeyPhases::since(t0) - (ph.t[KeyPhases::kEchelon] - ech0) - (ph.t[KeyPhases::kEvalMono] - mono0);
          }
        } tail_span{ph, ech0, mono0};
        // A stalled round: before dense points, a targeted search. Draw c agrees at every column with a combination
        // Z_c = sum_j y_j T_j of the kept members (GrowingEchelon::dependence); a monomial q with coef_q(draw) !=
        // coef_q(Z_c) separates them and joins the pool. Random support monomials of the draw and of the kept members
        // are tested, draws in turn (measured, SU(3) L8 Pi X^3 psi^2: 2.7% of random support monomials separate a
        // missed direction, none of 1,355 low-entropy ones). The search may spend the work the dense points would cost
        // (the kept members and the round at that many points, by the dense cost model); then the points follow. Every
        // later evaluation of the sector pays per probe, and a monomial costs its arrangements where a point costs a
        // contraction.
        std::vector<std::size_t> stuck;
        std::vector<std::vector<std::uint64_t>> ys;
        for (std::size_t c = 0; c < n; ++c) {
          if (offered[c] == 2) continue;
          std::vector<std::uint64_t> y = ech.dependence(vecs[c]);
          if (y.empty()) continue;
          stuck.push_back(c);
          ys.push_back(std::move(y));
        }
        const double add = static_cast<double>(stall_points());
        double point_ns = 0;
        for (std::size_t c = 0; c < n; ++c)
          point_ns += priced[lo + c].cost * add * kMacNs +
                      static_cast<double>(round_nodes[c].size() + lay.positions.size() - 1) * kPairNs * std::ceil(add / 16.0);
        point_ns *= static_cast<double>(kept.size() + n) / static_cast<double>(n) * (action.empty() ? 1.0 : 2.0);
        const double budget = point_ns / kPivotStepNs;
        constexpr std::size_t kBatch = 16;  // candidates per batch: fixed, so nothing depends on the thread count
        modp::Rng trng(seed ^ (0x7461696Cull + static_cast<std::uint64_t>(out.rounds)));
        std::atomic<std::uint64_t> spent{0};
        // the search ends after kEmptyBatches batches in a row without a fresh candidate: the supports are exhausted (every
        // sample already a pool column), the draws are dependent on the kept members, and a sample that finds nothing new
        // costs no steps, so the budget alone never ended it (measured 2026-10-11, sym_qm_d6_hw L6 weight, Pi X at rank 3
        // of 5: the search spun for 10 h in sample_support)
        constexpr int kEmptyBatches = 8;
        int empty_batches = 0;
        std::set<std::pair<std::size_t, Monomial>> tried;  // (stuck draw, candidate) valued already, not separating
        for (std::size_t batch = 0; !stuck.empty() && accepted == 0 && !over && static_cast<double>(spent.load()) < budget &&
                                    empty_batches < kEmptyBatches;
             ++batch) {
          std::vector<Monomial> cand(kBatch);
          std::vector<std::size_t> owner(kBatch);
          std::vector<char> ok(kBatch, 0);
          for (std::size_t t = 0; t < kBatch; ++t) {
            const std::size_t s = (batch * kBatch + t) % stuck.size();
            owner[t] = s;
            // from the draw's support or a kept member's in its combination, at random
            const MonomialNetwork* src = nets[stuck[s]].get();
            const std::uint64_t pick = trng.below(2 * kept.size());
            if (pick < kept.size() && ys[s][pick]) src = kept[pick].get();
            const std::uint64_t before = t_steps;
            Monomial q;
            const bool got = src->sample_support(trng, q, 1 << 16, false);
            spent += t_steps - before;
            charge(t_steps - before);
            if (!got || !even.accepts(q) || in_pool.count(q) || !tried.emplace(s, q).second) continue;
            cand[t] = std::move(q);
            ok[t] = 1;
          }
          empty_batches = std::find(ok.begin(), ok.end(), 1) == ok.end() ? empty_batches + 1 : 0;
          if (empty_batches >= kEmptyBatches) break;
          // the candidates' coefficients: per network one thread (a network's lazily evaluated pieces are not shared)
          std::vector<std::vector<std::uint64_t>> kc(kBatch, std::vector<std::uint64_t>(kept.size(), 0));
          std::vector<std::uint64_t> dc(kBatch, 0);
          parallel_for(kept.size() + stuck.size(), threads, [&](std::size_t j) {
            if (over) return;
            const std::uint64_t before = t_steps;
            for (std::size_t t = 0; t < kBatch; ++t) {
              if (!ok[t]) continue;
              if (j < kept.size()) kc[t][j] = kept[j]->coefficient(cand[t]);
              else if (owner[t] == j - kept.size()) dc[t] = nets[stuck[owner[t]]]->coefficient(cand[t]);
            }
            spent += t_steps - before;
            charge(t_steps - before);
          });
          if (over) break;
          for (std::size_t t = 0; t < kBatch; ++t) {
            if (!ok[t]) continue;
            std::uint64_t z = dc[t];
            const std::vector<std::uint64_t>& y = ys[owner[t]];
            for (std::size_t j = 0; j < kept.size(); ++j)
              if (y[j]) z = f.sub(z, f.mul(y[j], kc[t][j]));
            if (!z) continue;
            // q separates: a pool column (the kept members' coefficients are known), the round valued there and offered
            // again
            std::vector<std::vector<std::uint64_t>> at(kept.size(), std::vector<std::uint64_t>(1));
            for (std::size_t j = 0; j < kept.size(); ++j) at[j][0] = kc[t][j];
            ech.add_columns(at);
            in_pool.insert(cand[t]);
            col.push_back(static_cast<std::int64_t>(pool.size()));
            cost.push_back(arrangements(cand[t]));
            pool.push_back(cand[t]);
            parallel_for(n, threads, [&](std::size_t c) {
              const std::uint64_t before = t_steps;
              vecs[c].push_back(nets[c]->coefficient(pool.back()));
              charge(t_steps - before);
            });
            ++out.tail_monomials;
            offer_round();
            break;
          }
        }
        out.tail_steps += spent.load();
      }
      if (accepted == 0 && static_cast<std::int64_t>(kept.size()) < target && !over && !std::getenv("MQM_NO_POINTS")) {
        // a stalled round: dense points join the columns (the kept members valued there), and the round is offered again.
        // Never past the budget: evaluate() returns early there, and vectors with unvalued (zero) point columns would be
        // accepted against the kept members' true values (measured on a Spin(5) four-spinor sector at level 8: 75 members of rank 71)
        ++ph.stalls;
        std::optional<PhaseSpan> stall_span(std::in_place, PhaseSpan{ph, KeyPhases::kStallPts});
        const std::size_t from = points.size(), add = static_cast<std::size_t>(stall_points());
        points = sector_points(f, plan, counts, static_cast<int>(from + add), seed);
        if (!action.empty())
          for (std::size_t q = from; q < points.size(); ++q) images.push_back(act(f, plan, action, points[q]));
        std::vector<std::vector<std::uint64_t>> at(kept.size());
        parallel_for(kept.size(), threads, [&](std::size_t k) { at[k] = at_points(kept_nodes[k], from, from + add); });
        ech.add_columns(at);
        const std::size_t first = col.size();
        for (std::size_t q = 0; q < add; ++q) col.push_back(-1 - static_cast<std::int64_t>(from + q)), cost.push_back(kPointCost);
        for (auto& v : vecs) v.resize(col.size(), 0);
        stall_span.reset();
        evaluate(first, [&](std::size_t c) { return offered[c] != 2; });
        if (over) break;
        offer_round();
        modp::release_free_memory();  // the point evaluations leave large freed blocks behind
      }
      // A draw stall: four rounds in a row keeping fewer than one draw in eight each while more than max(3, 5%) of the rank
      // is missing (the last few keys of an ordinary sector excepted). Measured 2026-10-08, SU(2) L14: X^2 psi^8's rounds
      // past rank 100 keep about one draw in sixteen for hundreds of draws ("a round keeping nothing" never fired); a single
      // poor round switched X^6 psi^4 to the costlier shapes, 2.5 -> 67.1 s, where the ordinary draws finish it.
      if (ph.on && KeyPhases::since(ph.last) >= 60) {
        ph.last = std::chrono::steady_clock::now();
        std::fprintf(stderr, "pivots r=%lld: kept %zu, draws %lld, rounds %lld, stalls %lld, columns %zu, %s\n",
                     static_cast<long long>(target), kept.size(), static_cast<long long>(out.basis.candidates),
                     static_cast<long long>(out.rounds), static_cast<long long>(ph.stalls), col.size(), ph.line().c_str());
      }
      const std::int64_t missing = target - static_cast<std::int64_t>(kept.size());
      poor_rounds = accepted * 8 < n ? poor_rounds + 1 : 0;
      static const bool no_trigger = std::getenv("MQM_NO_TAIL_TRIGGER") != nullptr;  // TEMP: clean draw experiments
      if (!no_trigger && !tail_draws && !over && missing > std::max<std::int64_t>(3, target / 20) && poor_rounds >= 4) {
        tail_draws = true;  // the next draws are priced with the tail shapes
        out.tail_from = out.basis.candidates;
        break;
      }
      // 2026-12-03, build n49: MQM_TAIL_AFTER_EMPTY=N switches to the tail shapes after N rounds in a row
      // that keep nothing, however few keys are missing. The rule above excepts a sector's last max(3, 5 %) keys; SU(4)
      // L12 psi:8 kept 207 of 208 after 104 s and then nothing in 48 stalled rounds (51 min, cluster A job 56214165): its
      // last direction is one the ordinary draws do not reach. Unset: nothing changes.
      static const int tail_after_empty = std::getenv("MQM_TAIL_AFTER_EMPTY") ? std::atoi(std::getenv("MQM_TAIL_AFTER_EMPTY")) : 0;
      empty_rounds = accepted == 0 ? empty_rounds + 1 : 0;
      if (tail_after_empty > 0 && !tail_draws && !over && missing > 0 && empty_rounds >= tail_after_empty) {
        tail_draws = true;
        out.tail_from = out.basis.candidates;
        if (ph.on) std::fprintf(stderr, "pivots r=%lld: kept %zu, %d rounds in a row kept nothing: tail shapes from draw %lld (MQM_TAIL_AFTER_EMPTY)\n",
                                static_cast<long long>(target), kept.size(), empty_rounds, static_cast<long long>(out.basis.candidates));
        break;
      }
    }
  }
  if (!over || finishing || stopped) break;
  // The budget passed: finishing (the round under way is dropped, its draws not offered). The two routes priced on the
  // work measured so far (deterministic counts): the pivots at the steps per kept member, twice over for the tail; the
  // points at one point's contraction work (its multiply-adds and pairs on up to four kept members), times the points
  // the remaining rank needs and the members valued there (the kept ones and about two draws per remaining key).
  const PhaseSpan finish_span{ph, KeyPhases::kFinish};
  over = false;
  finishing = true;
  out.over_budget = true;
  const std::int64_t remaining = target - static_cast<std::int64_t>(kept.size());
  // the points route is the dense method with the kept members reused: every member valued at the sector's dense points
  // (target + 4, as certify_basis; the earlier stall points are the first of them), no monomial column. Measured
  // 2026-10-08, SU(2) L14 X^2 psi^8 (rank 111): a draw at all 115 points costs 33-585 ms (keys_profile, 8 draws), while
  // valuing each later draw at the 75 kept pivot monomials as well ran 1,235 s. Its price: one kept member valued there
  // (the graded work model, within 1.4x of the wall time on that profile), times the kept members and about two draws
  // per remaining key; the pivots' price: their steps per kept member so far, twice over for the tail.
  const std::size_t npts = std::max(points.size(), static_cast<std::size_t>(target) + 4);
  points = sector_points(f, plan, counts, static_cast<int>(npts), seed);
  if (!action.empty())
    for (std::size_t q = images.size(); q < points.size(); ++q) images.push_back(act(f, plan, action, points[q]));
  std::vector<int> all(npts);
  for (std::size_t q = 0; q < npts; ++q) all[q] = static_cast<int>(q);
  std::vector<std::vector<std::uint64_t>> at(kept.size());
  if (!kept.empty()) {
    out.finish_pivots_ns = static_cast<double>(steps.load()) / static_cast<double>(kept.size()) * static_cast<double>(remaining) * 2.0 * kPivotStepNs;
    const modp::GradedStats g0 = modp::graded_stats();
    at[0] = at_point_list(kept_nodes[0], all);
    const modp::GradedStats g1 = modp::graded_stats();
    const double member_ns = static_cast<double>(g1.macs - g0.macs) * kMacNs + static_cast<double>(g1.pairs - g0.pairs) * kPairNs;
    out.finish_points_ns = member_ns * static_cast<double>(kept.size() + 2 * static_cast<std::size_t>(remaining));
  }
  out.finish = kept.empty() || out.finish_points_ns < out.finish_pivots_ns ? 2 : 1;
  if (out.finish == 2) {
    // the other kept members at every point, by (member, four points): the threads finish together
    constexpr std::size_t kChunk = 4;
    const std::size_t chunks = (npts + kChunk - 1) / kChunk;
    for (std::size_t k = 1; k < kept.size(); ++k) at[k].assign(npts, 0);
    parallel_for(kept.size() > 1 ? (kept.size() - 1) * chunks : 0, threads, [&](std::size_t t) {
      const std::size_t k = 1 + t / chunks, c0 = (t % chunks) * kChunk, c1 = std::min(npts, c0 + kChunk);
      const std::vector<int> idx(all.begin() + static_cast<std::ptrdiff_t>(c0), all.begin() + static_cast<std::ptrdiff_t>(c1));
      const std::vector<std::uint64_t> v = at_point_list(kept_nodes[k], idx);
      for (std::size_t q = c0; q < c1; ++q) at[k][q] = v[q - c0];
    });
    // the echelon over the points alone; a kept member dependent there (an unlucky point set) is dropped and found
    // again among the later draws
    col.clear(), cost.clear();
    for (std::size_t q = 0; q < npts; ++q) col.push_back(-1 - static_cast<std::int64_t>(q)), cost.push_back(kPointCost);
    GrowingEchelon ech2{&f, {}, {}, {}, {}};
    ech2.threads = threads;
    std::vector<std::uint64_t> members2;
    std::vector<std::unique_ptr<MonomialNetwork>> kept2;
    std::vector<std::vector<modp::Tensor>> nodes2;
    for (std::size_t k = 0; k < kept.size(); ++k) {
      if (!ech2.offer(at[k], cost)) continue;
      members2.push_back(out.basis.members[k]);
      kept2.push_back(std::move(kept[k]));
      nodes2.push_back(std::move(kept_nodes[k]));
    }
    out.basis.members = std::move(members2);
    kept = std::move(kept2), kept_nodes = std::move(nodes2);
    ech = std::move(ech2);
    points_only = true;
    modp::release_free_memory();
  }
  }  // the passes
  if (over) {
    stopped = true;
    out.over_budget = true;
  }
  out.steps = steps.load();
  out.setup_macs = setup.load();
  out.basis.points = static_cast<std::int64_t>(col.size());
  out.complete = static_cast<std::int64_t>(out.basis.members.size()) == target;
  if (!out.complete && stopped) return out;
  if (!out.complete) {
    if (out.basis.candidates == 0 && attempts > 0)
      throw std::invalid_argument("the families draw no member on these slots (a contraction they lack, e.g. epsilon)");
    throw std::runtime_error("reached rank " + std::to_string(out.basis.members.size()) + " of " +
                             std::to_string(target) + " after " + std::to_string(out.basis.candidates) +
                             " draws (an incomplete family)");
  }
  // the probes: the echelon's pivot columns, monomials first, then points; E's columns follow that order
  std::vector<std::size_t> order;
  for (const std::size_t p : ech.piv)
    if (col[p] >= 0) order.push_back(p), out.pivots.push_back(pool[static_cast<std::size_t>(col[p])]);
  for (const std::size_t p : ech.piv)
    if (col[p] < 0) order.push_back(p), out.points.push_back(static_cast<int>(-1 - col[p]));
  out.matrix.assign(ech.orig.size(), std::vector<std::uint64_t>(order.size()));
  for (std::size_t j = 0; j < ech.orig.size(); ++j)
    for (std::size_t i = 0; i < order.size(); ++i) out.matrix[j][i] = ech.orig[j][order[i]];
  return out;
}

}  // namespace mqm::plan

namespace mqm::plan {

PivotBasis::PivotBasis(const modp::Fp& f, const Plan& plan, const SectorBasis& basis, const std::vector<Monomial>& pivots,
                       const std::vector<int>& points, std::uint64_t point_seed, std::uint64_t seed)
    : f_(&f), plan_(&plan) {
  const int r = basis.rank();
  if (r == 0) return;
  if (points.empty()) {
    *this = PivotBasis(f, plan, basis, pivots, seed);
    return;
  }
  const SectorLayout& lay = basis.layout();
  std::vector<int> counts(plan.letters.size(), 0);
  for (const auto& p : lay.positions) ++counts[static_cast<std::size_t>(p.letter)];
  const int top = *std::max_element(points.begin(), points.end());
  const std::vector<SectorPoint> all = sector_points(f, plan, counts, top + 1, point_seed);
  for (const int i : points) points_.push_back(all[static_cast<std::size_t>(i)]);
  if (const PlanSymmetry* s = twisted_symmetry(plan)) {
    const std::vector<LetterAction> action = twisted_actions(plan, *s);
    for (const SectorPoint& x : points_) images_.push_back(act(f, plan, action, x));
  }
  sub_ = std::make_shared<modp::Subsets>(sector_fermions(plan, counts));
  pivots_ = pivots;
  point_index_ = points;
  std::vector<std::vector<std::uint64_t>> rows;
  const auto& stored = basis.stored_probe_values();
  if (basis.field().p == f.p && stored.size() == pivots.size() + points.size()) {
    rows = stored;  // the keys step's values at exactly these probes
  } else {
    rows = member_rows(f, plan, basis, pivots);
    rows.resize(pivots.size() + points.size(), std::vector<std::uint64_t>(static_cast<std::size_t>(r)));
    exact::parallel_for(static_cast<std::size_t>(r), std::getenv("MQM_PIVOT_POINTS_SERIAL") ? 1 : 1 << 12, [&](std::size_t j) {
      const std::vector<std::uint64_t> v = point_values(lay, basis.member_nodes(static_cast<int>(j)));
      for (std::size_t q = 0; q < v.size(); ++q) rows[pivots.size() + q][j] = v[q];
    });
  }
  if (static_cast<int>(rows.size()) == r && invert(rows)) return;
  *this = PivotBasis(f, plan, basis, seed, point_seed);  // singular modulo this prime: a fresh search
}

PivotBasis PivotBasis::rebuilt(const modp::Fp& f, const Plan& plan, const SectorBasis& basis, const std::vector<Monomial>& pivots,
                               const std::vector<int>& points, std::uint64_t point_seed,
                               const std::vector<std::vector<int>>* phases) {
  PivotBasis b;
  b.f_ = &f;
  b.plan_ = &plan;
  const int r = basis.rank();
  if (r == 0) return b;
  b.pivots_ = pivots;
  const SectorLayout& lay = basis.layout();
  if (!points.empty()) {
    std::vector<int> counts(plan.letters.size(), 0);
    for (const auto& p : lay.positions) ++counts[static_cast<std::size_t>(p.letter)];
    const int top = *std::max_element(points.begin(), points.end());
    const std::vector<SectorPoint> all = phases ? rational_points(f, plan, counts, top + 1, point_seed, *phases)
                                                : sector_points(f, plan, counts, top + 1, point_seed);
    for (const int i : points) b.points_.push_back(all[static_cast<std::size_t>(i)]);
    if (const PlanSymmetry* s = twisted_symmetry(plan)) {
      const std::vector<LetterAction> action = twisted_actions(plan, *s);
      for (const SectorPoint& x : b.points_) b.images_.push_back(act(f, plan, action, x));
    }
    b.sub_ = std::make_shared<modp::Subsets>(sector_fermions(plan, counts));
    b.point_index_ = points;
    b.rational_ = phases != nullptr;  // as the search sets it: rational points taken
  }
  std::vector<std::vector<std::uint64_t>> rows = member_rows(f, plan, basis, pivots);
  rows.resize(pivots.size() + points.size(), std::vector<std::uint64_t>(static_cast<std::size_t>(r)));
  // (member by member on this thread and the idle workers, as the search's points: a sector read at points alone pays
  // r members at r points here at every start; each member writes its own column)
  if (!points.empty())
    exact::parallel_for(static_cast<std::size_t>(r), std::getenv("MQM_PIVOT_POINTS_SERIAL") ? 1 : 1 << 12, [&](std::size_t j) {
      const std::vector<std::uint64_t> v = b.point_values(lay, basis.member_nodes(static_cast<int>(j)));
      for (std::size_t q = 0; q < v.size(); ++q) rows[pivots.size() + q][j] = v[q];
    });
  if (static_cast<int>(rows.size()) != r || !b.invert(rows))
    throw std::runtime_error("PivotBasis::rebuilt: " + std::to_string(rows.size()) + " probes not independent for rank " +
                             std::to_string(r));
  return b;
}

std::vector<std::uint64_t> PivotBasis::values(const SectorLayout& lay, const std::vector<modp::Tensor>& nodes) const {
  const modp::Fp& f = *f_;
  std::vector<std::uint64_t> v;
  v.reserve(pivots_.size() + points_.size());
  static const bool profile = std::getenv("MQM_DEBUG_ROWS") != nullptr;
  using clock = std::chrono::steady_clock;
  const auto ns = [](clock::time_point a, clock::time_point b) {
    return static_cast<std::uint64_t>(std::chrono::duration_cast<std::chrono::nanoseconds>(b - a).count());
  };
  const auto t0 = clock::now();
  if (!pivots_.empty()) {
    const MonomialNetwork net(f, *plan_, lay, nodes);
    const auto t1 = clock::now();
    for (const Monomial& q : pivots_) v.push_back(net.coefficient(q));
    if (profile) prof.compile_ns += ns(t0, t1), prof.pivot_ns += ns(t1, clock::now());
  }
  const auto t2 = clock::now();
  if (!points_.empty()) {
    std::vector<std::uint64_t> pv = sector_values(f, *plan_, lay, nodes, points_, *sub_);
    if (!images_.empty()) {
      const std::vector<std::uint64_t> w = sector_values(f, *plan_, lay, nodes, images_, *sub_);
      const std::uint64_t half = f.inv(2);
      for (std::size_t q = 0; q < pv.size(); ++q) pv[q] = f.mul(half, f.add(pv[q], w[q]));
    }
    v.insert(v.end(), pv.begin(), pv.end());
    if (profile) prof.point_ns += ns(t2, clock::now());
  }
  if (profile) ++prof.calls;
  return v;
}

}  // namespace mqm::plan

namespace mqm::plan {

std::vector<std::uint64_t> PivotBasis::point_values(const SectorLayout& lay, const std::vector<modp::Tensor>& nodes) const {
  const modp::Fp& f = *f_;
  if (points_.empty()) return {};
  // 2026-12-01: points and their images in one batch when together they fill at most one block of 16
  // (sector_values contracts the network once per block: X:7,psi:2's 7 points and 7 images were two contractions a
  // member); the same values, the average as below
  static const bool split = std::getenv("MQM_POINTS_SPLIT") != nullptr;
  if (!split && !images_.empty()) {  // (n21: any size; sector_values blocks the list itself)
    std::vector<SectorPoint> both = points_;
    both.insert(both.end(), images_.begin(), images_.end());
    const std::vector<std::uint64_t> v = sector_values(f, *plan_, lay, nodes, both, *sub_);
    const std::uint64_t half = f.inv(2);
    std::vector<std::uint64_t> pv(points_.size());
    for (std::size_t q = 0; q < pv.size(); ++q) pv[q] = f.mul(half, f.add(v[q], v[points_.size() + q]));
    return pv;
  }
  std::vector<std::uint64_t> pv = sector_values(f, *plan_, lay, nodes, points_, *sub_);
  if (!images_.empty()) {
    const std::vector<std::uint64_t> w = sector_values(f, *plan_, lay, nodes, images_, *sub_);
    const std::uint64_t half = f.inv(2);
    for (std::size_t q = 0; q < pv.size(); ++q) pv[q] = f.mul(half, f.add(pv[q], w[q]));
  }
  return pv;
}

double PivotBasis::cost_ns(const SectorLayout& lay, const std::vector<modp::Tensor>& nodes) const {
  const std::uint64_t steps0 = t_steps;
  const modp::GradedStats g0 = modp::graded_stats();
  (void)values(lay, nodes);
  const modp::GradedStats g1 = modp::graded_stats();
  return static_cast<double>(t_steps - steps0) * kPivotStepNs + static_cast<double>(g1.macs - g0.macs) * kMacNs +
         static_cast<double>(g1.pairs - g0.pairs) * kPairNs;
}

AutoBasis certify_basis_auto(const modp::Fp& f, const Plan& plan, const std::vector<int>& counts, std::int64_t target,
                             std::uint64_t seed, int threads, const std::vector<LetterAction>* symmetry) {
  AutoBasis out;
  if (target <= 0) return out;
  // the pivot method within half the dense method's expected time (deterministic: planned and executed work counts),
  // else the dense method
  const auto t0 = std::chrono::steady_clock::now();
  const double dense = dense_estimate(f, plan, counts, target, seed, symmetry != nullptr);
  out.certificate = certify_basis_pivots(f, plan, counts, target, seed, threads, -1, 0.5 * dense / kPivotStepNs, symmetry);
  if (std::getenv("MQM_DEBUG_CHOICE")) {  // profiling: the sector (letter counts), the estimate, the pivot work, the choice
    std::string sector;
    for (const int c : counts) {
      if (!sector.empty()) sector += ',';
      sector += std::to_string(c);
    }
    const PivotCertificate& pc = out.certificate;
    std::fprintf(stderr, "choice counts %s r=%lld dense_est=%.4g s pivot_steps=%.3g (%.4g s) kept %zu over %d finish %s (pivots %.3g s, points %.3g s) tail draws from %lld, tail %lld (%.3g steps) probe points %zu -> %s, %.1f s wall\n",
                 sector.c_str(), static_cast<long long>(target), dense * 1e-9, static_cast<double>(pc.steps),
                 static_cast<double>(pc.steps) * kPivotStepNs * 1e-9, pc.basis.members.size(), pc.over_budget ? 1 : 0,
                 pc.finish == 1 ? "pivots" : pc.finish == 2 ? "points" : "-", pc.finish_pivots_ns * 1e-9, pc.finish_points_ns * 1e-9, static_cast<long long>(pc.tail_from),
                 static_cast<long long>(pc.tail_monomials), static_cast<double>(pc.tail_steps), pc.points.size(),
                 pc.complete ? "pivots" : "points", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
  }
  if (out.certificate.complete) {
    out.pivots = true;
    out.basis = out.certificate.basis;
    return out;
  }
  out.basis = certify_basis(f, plan, counts, target, seed, threads, true, symmetry);
  return out;
}

}  // namespace mqm::plan

namespace mqm::plan {

double PivotBasis::point_cost_ns(const SectorLayout& lay, const std::vector<modp::Tensor>& nodes) const {
  const std::uint64_t steps0 = t_steps;
  const modp::GradedStats g0 = modp::graded_stats();
  (void)point_values(lay, nodes);
  const modp::GradedStats g1 = modp::graded_stats();
  return static_cast<double>(t_steps - steps0) * kPivotStepNs + static_cast<double>(g1.macs - g0.macs) * kMacNs +
         static_cast<double>(g1.pairs - g0.pairs) * kPairNs;
}

}  // namespace mqm::plan
