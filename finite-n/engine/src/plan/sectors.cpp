#include "plan/sectors.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <sstream>
#include <stdexcept>
#include <mutex>
#include <thread>

#include "exact/parallel.h"
#include "group/group.h"
#include "plan/factored.h"
#include "plan/monomials.h"
#include "plan/modinv.h"
#include "plan/payload.h"
#include "plan/symmetries.h"
#include "tensor/basis.h"

namespace mqm::plan {
namespace {

modp::Tensor random_letter(const modp::Fp& f, modp::Rng& rng, const std::vector<int>& dims) {
  modp::Tensor t{std::vector<int>(dims.size(), 0), dims, {}};
  t.data.resize(t.size());
  for (auto& v : t.data) v = rng.below(f.p);
  return t;
}

std::vector<std::string> split(const std::string& s, char sep) {
  std::vector<std::string> out;
  std::size_t a = 0;
  for (std::size_t e; (e = s.find(sep, a)) != std::string::npos; a = e + 1) out.push_back(s.substr(a, e - a));
  out.push_back(s.substr(a));
  return out;
}

}  // namespace

SectorLayout sector_layout(const Plan& plan, const std::vector<int>& counts) {
  if (counts.size() != plan.letters.size()) throw std::invalid_argument("sector_layout: one count per letter");
  SectorLayout lay;
  lay.slots.resize(plan.factors.size());
  for (std::size_t L = 0; L < plan.letters.size(); ++L)
    for (int k = 0; k < counts[L]; ++k) {
      SectorLayout::Position p;
      p.letter = static_cast<int>(L);
      for (const auto& part : plan.letters[L].rep.parts) {
        const int label = lay.next_label++;
        p.labels.push_back(label);
        lay.slots[part.factor].push_back(modp::Slot{label, part.kind, part.charge});
      }
      lay.positions.push_back(std::move(p));
    }
  return lay;
}

std::vector<int> letter_dims(const Plan& plan, int L) {
  std::vector<int> dims;
  for (const auto& part : plan.letters[L].rep.parts)
    dims.push_back(part.kind == group::RepKind::charge ? 1 : group::dimension(plan.factors[part.factor], part.kind));
  return dims;
}

std::vector<std::vector<int>> component_phases(const Plan& plan) {
  std::vector<std::vector<int>> out(plan.letters.size());
  for (std::size_t l = 0; l < plan.letters.size(); ++l) {
    const auto& parts = plan.letters[l].rep.parts;
    const std::vector<int> dims = letter_dims(plan, static_cast<int>(l));
    // per part, the phase of each of its components: an adjoint basis matrix with only imaginary entries 1, with only
    // real ones 0; a complex representation, or a matrix of mixed entries, -1
    std::vector<std::vector<int>> part(parts.size());
    for (std::size_t k = 0; k < parts.size(); ++k) {
      const tensor::RepBasis& b = tensor::rep_basis(plan.factors[static_cast<std::size_t>(parts[k].factor)], parts[k].kind,
                                                    parts[k].charge);
      part[k].assign(static_cast<std::size_t>(dims[k]), b.complex ? -1 : 0);
      if (b.complex) continue;
      for (std::size_t A = 0; A < b.adjoint_matrices.size() && A < part[k].size(); ++A) {
        bool re = false, im = false;
        for (const exact::QI& z : b.adjoint_matrices[A].a) re = re || !z.re().is_zero(), im = im || !z.im().is_zero();
        part[k][A] = re && im ? -1 : (im ? 1 : 0);
      }
    }
    int size = 1;
    for (int d : dims) size *= d;
    out[l].assign(static_cast<std::size_t>(size), 0);
    for (int c = 0; c < size; ++c) {
      int rest = c, phase = 0;
      for (int k = static_cast<int>(dims.size()) - 1; k >= 0; --k) {
        const int v = rest % dims[static_cast<std::size_t>(k)];
        rest /= dims[static_cast<std::size_t>(k)];
        const int p = part[static_cast<std::size_t>(k)][static_cast<std::size_t>(v)];
        phase = p < 0 || phase < 0 ? -1 : phase + p;
      }
      out[l][static_cast<std::size_t>(c)] = phase < 0 ? -1 : phase % 4;
    }
  }
  return out;
}

int monomial_phase(const std::vector<std::vector<int>>& phases, const Monomial& q) {
  int e = 0;
  for (std::size_t l = 0; l < q.comps.size(); ++l)
    for (int c : q.comps[l]) {
      const int p = phases[l][static_cast<std::size_t>(c)];
      if (p < 0) return -1;
      e += p;
    }
  return e % 4;
}

std::uint64_t sector_seed(std::uint64_t base, const std::string& label) {
  std::uint64_t seed = base;
  for (char c : label) seed = seed * 1099511628211ull ^ static_cast<unsigned char>(c);
  return seed;
}

std::vector<SectorPoint> sector_points(const modp::Fp& f, const Plan& plan, const std::vector<int>& counts, int count,
                                       std::uint64_t seed) {
  modp::Rng prng(seed ^ 0x706F696E7473ull);  // "points"
  std::vector<SectorPoint> points(static_cast<std::size_t>(count));
  for (SectorPoint& pt : points) {
    pt.letters.resize(plan.letters.size());
    for (std::size_t L = 0; L < plan.letters.size(); ++L) {
      const int copies = plan.letters[L].fermion ? std::max(counts[L], 0) : (counts[L] > 0 ? 1 : 0);
      const std::vector<int> dims = letter_dims(plan, static_cast<int>(L));
      for (int k = 0; k < copies; ++k) pt.letters[L].push_back(random_letter(f, prng, dims));
    }
  }
  return points;
}

std::vector<SectorPoint> rational_points(const modp::Fp& f, const Plan& plan, const std::vector<int>& counts, int count,
                                         std::uint64_t seed, const std::vector<std::vector<int>>& phases) {
  modp::Rng prng(seed ^ 0x726174696F6E616Cull);  // "rational"
  const std::uint64_t inverse_power[4] = {1, f.p - f.i, f.p - 1, f.i};  // i^0, i^-1, i^-2, i^-3
  std::vector<SectorPoint> points(static_cast<std::size_t>(count));
  for (SectorPoint& pt : points) {
    pt.letters.resize(plan.letters.size());
    for (std::size_t L = 0; L < plan.letters.size(); ++L) {
      const int copies = plan.letters[L].fermion ? std::max(counts[L], 0) : (counts[L] > 0 ? 1 : 0);
      const std::vector<int> dims = letter_dims(plan, static_cast<int>(L));
      for (int k = 0; k < copies; ++k) {
        modp::Tensor t{std::vector<int>(dims.size(), 0), dims, {}};
        t.data.resize(t.size());
        for (std::size_t c = 0; c < t.data.size(); ++c) {
          const int phase = phases[L][c];
          if (phase < 0) throw std::invalid_argument("rational_points: a component without a phase");
          const std::int64_t s = static_cast<std::int64_t>(prng.below(2 * kRationalPointRange + 1)) - kRationalPointRange;
          const std::uint64_t v = s >= 0 ? static_cast<std::uint64_t>(s) : f.p - static_cast<std::uint64_t>(-s);
          t.data[c] = f.mul(v, inverse_power[phase]);
        }
        pt.letters[L].push_back(std::move(t));
      }
    }
  }
  return points;
}

bool draw_member(const modp::Fp& f, const Plan& plan, const SectorLayout& lay, std::uint64_t member_seed,
                 std::vector<modp::Tensor>& nodes) {
  modp::Rng crng(member_seed);
  nodes.clear();
  int next_label = lay.next_label;
  for (std::size_t fi = 0; fi < plan.factors.size(); ++fi) {
    const group::Restriction* restriction = nullptr;  // a subgroup state restricts this factor
    for (const group::Restriction& r : plan.restrictions)
      if (r.factor == static_cast<int>(fi)) restriction = &r;
    if (!modp::random_member(f, plan.factors[fi], lay.slots[fi], crng, next_label, nodes, restriction, is_tail_seed(member_seed)))
      return false;
  }
  return true;
}

int sector_fermions(const Plan& plan, const std::vector<int>& counts) {
  int m = 0;
  for (std::size_t L = 0; L < plan.letters.size(); ++L)
    if (plan.letters[L].fermion) m += counts[L];
  return m;
}

std::vector<std::uint64_t> sector_values(const modp::Fp& f, const Plan& plan, const SectorLayout& lay,
                                         const std::vector<modp::Tensor>& nodes,
                                         const std::vector<SectorPoint>& points, const modp::Subsets& sub, bool on_pool) {
  // 2026-12-01: MQM_POINT_BLOCK=K points per contraction (default 16): fewer, larger contractions for a
  // sector of many points (SU(4) X:10: 190 points and 190 images, 24 contractions a network at 16)
  static const std::size_t kBlock = std::getenv("MQM_POINT_BLOCK") ? std::max<std::size_t>(1, std::stoul(std::getenv("MQM_POINT_BLOCK"))) : 16;
  std::vector<std::uint64_t> out;
  out.reserve(points.size());
  // each fermion letter's copies take consecutive thetas
  std::vector<int> base(plan.letters.size(), 0);
  int next = 0;
  for (std::size_t L = 0; L < plan.letters.size(); ++L)
    if (plan.letters[L].fermion && !points.empty()) base[L] = next, next += static_cast<int>(points[0].letters[L].size());
  // 2026-12-02, build n39: on_pool -- each block of points an item of a loop on the pool, the values in
  // the blocks' order as before (the units' selection: a product's values at expected + 4 points, 16 a contraction,
  // one after the other on the block's thread while the others idled -- SU(4) L11 on 128 threads, ~110 s of the Gram
  // step at 4-6 cores)
  const std::size_t nblocks = (points.size() + kBlock - 1) / kBlock;
  std::vector<std::vector<std::uint64_t>> parts(nblocks);
  const auto one_block = [&](std::size_t blk) {
    std::vector<std::uint64_t>& out = parts[blk];
    const std::size_t lo = blk * kBlock;
    const std::size_t hi = std::min(points.size(), lo + kBlock);
    const int K = static_cast<int>(hi - lo);
    std::vector<modp::GTensor> net;
    net.reserve(nodes.size() + lay.positions.size());
    for (const modp::Tensor& t : nodes) net.push_back(modp::from_plain(t));
    for (std::size_t p = 0; p < lay.positions.size(); ++p) {
      const SectorLayout::Position& pos = lay.positions[p];
      const int L = pos.letter;
      const modp::Tensor& t0 = points[lo].letters[L][0];
      const std::size_t entries = t0.size();
      modp::GTensor g;
      g.labels.push_back(modp::kBatch);
      g.dims.push_back(K);
      g.labels.insert(g.labels.end(), pos.labels.begin(), pos.labels.end());
      g.dims.insert(g.dims.end(), t0.dims.begin(), t0.dims.end());
      if (!plan.letters[L].fermion) {
        g.degree = 0;
        g.data.resize(static_cast<std::size_t>(K) * entries);
        for (int q = 0; q < K; ++q)
          std::copy(points[lo + q].letters[L][0].data.begin(), points[lo + q].letters[L][0].data.end(),
                    g.data.begin() + static_cast<std::ptrdiff_t>(q * entries));
      } else {
        g.degree = 1;
        g.fpos = {static_cast<int>(p)};  // this fermion's position: the canonical sign
        const int w = sub.count(1);
        g.data.assign(static_cast<std::size_t>(K) * entries * w, 0);
        for (int q = 0; q < K; ++q)
          for (std::size_t kk = 0; kk < points[lo + q].letters[L].size(); ++kk) {
            const int s = sub.index(1u << (base[L] + static_cast<int>(kk)));
            const auto& v = points[lo + q].letters[L][kk].data;
            for (std::size_t e = 0; e < entries; ++e) g.data[(q * entries + e) * w + s] = v[e];
          }
      }
      net.push_back(std::move(g));
    }
    if (lay.positions.empty()) {  // the empty sector: no batch index; the same value at every point
      const std::uint64_t v = modp::gcontract_top(f, sub, std::move(net));
      out.insert(out.end(), static_cast<std::size_t>(K), v);
    } else {
      const std::vector<std::uint64_t> part = modp::gcontract_top_batch(f, sub, std::move(net), K);
      out.insert(out.end(), part.begin(), part.end());
    }
  };
  if (on_pool && nblocks > 1) exact::parallel_for(nblocks, 1 << 12, one_block);
  else
    for (std::size_t blk = 0; blk < nblocks; ++blk) one_block(blk);
  for (const auto& part : parts) out.insert(out.end(), part.begin(), part.end());
  return out;
}

double sector_cost(const Plan& plan, const SectorLayout& lay, const std::vector<modp::Tensor>& nodes, int batch,
                   const modp::Subsets& sub) {
  std::vector<modp::NetShape> shapes;
  shapes.reserve(nodes.size() + lay.positions.size());
  for (const modp::Tensor& t : nodes) shapes.push_back(modp::NetShape{t.labels, t.dims, 0});
  for (const SectorLayout::Position& pos : lay.positions) {
    modp::NetShape s;
    s.labels.push_back(modp::kBatch);
    s.dims.push_back(batch);
    s.labels.insert(s.labels.end(), pos.labels.begin(), pos.labels.end());
    const std::vector<int> dims = letter_dims(plan, pos.letter);
    s.dims.insert(s.dims.end(), dims.begin(), dims.end());
    s.degree = plan.letters[pos.letter].fermion ? 1 : 0;
    shapes.push_back(std::move(s));
  }
  return modp::planned_macs(sub, shapes);
}

std::uint64_t sector_value_by_permutations(const modp::Fp& f, const Plan& plan, const SectorLayout& lay,
                                           const std::vector<modp::Tensor>& nodes, const SectorPoint& point) {
  // positions of each fermion letter, in order
  std::vector<std::vector<int>> fpos(plan.letters.size());
  for (std::size_t p = 0; p < lay.positions.size(); ++p)
    if (plan.letters[lay.positions[p].letter].fermion) fpos[lay.positions[p].letter].push_back(static_cast<int>(p));
  std::vector<std::vector<int>> perm(plan.letters.size());
  for (std::size_t L = 0; L < perm.size(); ++L)
    for (std::size_t k = 0; k < fpos[L].size(); ++k) perm[L].push_back(static_cast<int>(k));
  std::uint64_t total = 0;
  while (true) {
    int sign = 1;
    for (const auto& pm : perm)  // parity by inversion count
      for (std::size_t a = 0; a < pm.size(); ++a)
        for (std::size_t b = a + 1; b < pm.size(); ++b)
          if (pm[a] > pm[b]) sign = -sign;
    std::vector<modp::Tensor> net = nodes;
    for (std::size_t p = 0; p < lay.positions.size(); ++p) {
      const int L = lay.positions[p].letter;
      int k = 0;
      if (plan.letters[L].fermion) {
        const auto it = std::find(fpos[L].begin(), fpos[L].end(), static_cast<int>(p));
        k = perm[L][static_cast<std::size_t>(it - fpos[L].begin())];
      }
      modp::Tensor t = point.letters[L][k];
      t.labels = lay.positions[p].labels;
      net.push_back(std::move(t));
    }
    const std::uint64_t v = modp::contract_all(f, std::move(net));
    total = sign > 0 ? f.add(total, v) : f.sub(total, v);
    // next combination of permutations (odometer over the fermion letters)
    std::size_t L = 0;
    for (; L < perm.size(); ++L)
      if (std::next_permutation(perm[L].begin(), perm[L].end())) break;
    if (L == perm.size()) break;
  }
  return total;
}


CertifiedBasis certify_basis(const modp::Fp& f, const Plan& plan, const std::vector<int>& counts, std::int64_t target,
                             std::uint64_t seed, int threads, bool graded, const std::vector<LetterAction>* symmetry) {
  CertifiedBasis out;
  const SectorLayout lay = sector_layout(plan, counts);
  const std::int64_t r = target;
  const int npoints = static_cast<int>(r) + 4;
  out.points = npoints;
  const std::vector<SectorPoint> points = sector_points(f, plan, counts, npoints, seed);
  std::vector<SectorPoint> images;  // C x for the even part: a draw T stands for T+ = (T + T o C) / 2
  const std::uint64_t half = f.inv(2);
  if (symmetry)
    for (const SectorPoint& x : points) images.push_back(act(f, plan, *symmetry, x));
  const modp::Subsets sub(sector_fermions(plan, counts));
  modp::Echelon ech{&f, static_cast<std::size_t>(npoints), {}, {}};
  modp::Rng draws(seed);
  const std::int64_t max_draws = std::getenv("MQM_MAX_DRAWS_FACTOR") ? 200 + std::atoi(std::getenv("MQM_MAX_DRAWS_FACTOR")) * r : 200 + 40 * r;
  const int width = std::max(1, threads);
  const int block = std::min(npoints, 16);  // sector_values' block of points
  // the budget counts members drawn, not attempts: a restricted factor's draw (a subgroup state) fails most of the time
  // (an odd line count, a projected line without a partner), and charging the failures cut sym_qm_d6_hw L6 X^5 to 33
  // members of a budget of 600 (2026-10-11); the attempts are capped separately
  std::int64_t drawn = 0, attempts = 0;
  const std::int64_t max_attempts = 64 * max_draws;
  // Cheapest first: a pool of valid draws is priced by its planned contraction work (shapes only, no arithmetic) and
  // evaluated in ascending price, so the many costly structures a family can produce are evaluated only when the cheap
  // ones do not reach the rank (exactness is unchanged: the rank alone certifies). The pool holds seeds, not networks
  // (a draw regenerates exactly). Chunks of the sorted pool are evaluated in parallel and offered in sorted order, so
  // the certified members do not depend on the thread count.
  struct Priced {
    double cost;
    std::int64_t order;
    std::uint64_t seed;
  };
  while (drawn < max_draws && attempts < max_attempts && static_cast<std::int64_t>(ech.rows.size()) < r) {
    const std::int64_t want = 2 * (r - static_cast<std::int64_t>(ech.rows.size())) + 8;
    std::vector<Priced> pool;
    while (static_cast<std::int64_t>(pool.size()) < want && drawn < max_draws && attempts < max_attempts) {
      const std::uint64_t s = draws.next();
      ++attempts;
      std::vector<modp::Tensor> nodes;
      if (!draw_member(f, plan, lay, s, nodes)) continue;
      ++drawn;
      pool.push_back(Priced{sector_cost(plan, lay, nodes, block, sub), drawn, s});
    }
    std::sort(pool.begin(), pool.end(), [](const Priced& a, const Priced& b) {
      return a.cost < b.cost || (a.cost == b.cost && a.order < b.order);
    });
    for (std::size_t lo = 0; lo < pool.size() && static_cast<std::int64_t>(ech.rows.size()) < r; lo += width) {
      const std::size_t hi = std::min(pool.size(), lo + static_cast<std::size_t>(width));
      std::vector<std::vector<std::uint64_t>> vals(hi - lo);
      auto work = [&](std::size_t c) {
        std::vector<modp::Tensor> nodes;
        draw_member(f, plan, lay, pool[lo + c].seed, nodes);
        if (graded) {
          vals[c] = sector_values(f, plan, lay, nodes, points, sub);
          if (symmetry) {  // T+ = (T + T o C) / 2 at each point
            const std::vector<std::uint64_t> w = sector_values(f, plan, lay, nodes, images, sub);
            for (int j = 0; j < npoints; ++j) vals[c][j] = f.mul(half, f.add(vals[c][j], w[j]));
          }
        } else {
          vals[c].resize(static_cast<std::size_t>(npoints));
          for (int j = 0; j < npoints; ++j) {
            vals[c][j] = sector_value_by_permutations(f, plan, lay, nodes, points[j]);
            if (symmetry)
              vals[c][j] = f.mul(half, f.add(vals[c][j], sector_value_by_permutations(f, plan, lay, nodes, images[j])));
          }
        }
      };
      exact::parallel_for(hi - lo, static_cast<int>(hi - lo), work);
      for (std::size_t c = 0; c < hi - lo && static_cast<std::int64_t>(ech.rows.size()) < r; ++c) {
        ++out.candidates;
        std::vector<std::uint64_t> raw = vals[c];
        if (ech.offer(std::move(vals[c]))) {
          out.members.push_back(pool[lo + c].seed), out.values.push_back(std::move(raw));
          if (std::getenv("MQM_DEBUG_CURVE")) {  // profiling: draws at which the rank reaches 50, 90, 99 and 100 percent
            const std::size_t k = out.members.size();
            for (const double frac : {0.5, 0.9, 0.99, 1.0})
              if (k == static_cast<std::size_t>(std::ceil(frac * static_cast<double>(r))))
                std::fprintf(stderr, "curve(dense) r=%lld rank %zu (%.0f%%) after %lld draws\n", static_cast<long long>(r), k,
                             100 * frac, static_cast<long long>(out.candidates));
          }
        }
      }
    }
  }
  if (r > 0 && attempts > 0 && out.candidates == 0)
    throw std::invalid_argument("the families draw no member on these slots (a contraction they lack, e.g. epsilon)");
  if (static_cast<std::int64_t>(out.members.size()) != r)
    throw std::runtime_error("reached rank " + std::to_string(out.members.size()) + " of " + std::to_string(r) + " after " +
                             std::to_string(out.candidates) + " draws (an incomplete family)");
  return out;
}

KeysRecord read_keys(const std::vector<std::byte>& payload, const Plan& plan) {
  const std::string what = "keys payload";
  KeysRecord out;
  {
    std::istringstream in(get_section(payload, "field", what));
    std::string line;
    std::getline(in, line);  // header
    while (std::getline(in, line)) {
      if (line.empty()) continue;
      const std::vector<std::string> kv = split(line, '\t');
      if (kv.size() != 2) throw std::runtime_error(what + ": malformed field row: " + line);
      if (kv[0] == "prime") out.prime = std::stoull(kv[1]);
      else if (kv[0] == "seed") out.seed = std::stoull(kv[1]);
      else throw std::runtime_error(what + ": unknown field " + kv[0]);
    }
    if (!out.prime) throw std::runtime_error(what + ": no prime");
  }
  std::istringstream in(get_section(payload, "keys", what));
  std::string line;
  std::getline(in, line);  // header
  while (std::getline(in, line)) {
    if (line.empty()) continue;
    const std::vector<std::string> c = split(line, '\t');
    if (c.size() != 6) throw std::runtime_error(what + ": malformed keys row: " + line);
    SectorKeys s;
    s.label = c[0];
    // the label (docs/FILE_FORMATS.md §6): letter:count pairs for the nonzero counts
    s.counts.assign(plan.letters.size(), 0);
    if (!s.label.empty())
      for (const std::string& pair : split(s.label, ',')) {
        const std::size_t colon = pair.find(':');
        if (colon == std::string::npos) throw std::runtime_error(what + ": malformed sector label " + s.label);
        const std::string name = pair.substr(0, colon);
        std::size_t L = 0;
        while (L < plan.letters.size() && plan.letters[L].name != name) ++L;
        if (L == plan.letters.size()) throw std::runtime_error(what + ": unknown letter in sector label " + s.label);
        s.counts[L] = std::stoi(pair.substr(colon + 1));
      }
    s.characters = std::stoll(c[1]);
    s.candidates = std::stoll(c[2]);
    s.points = std::stoll(c[3]);
    s.seconds = std::stod(c[4]);
    if (!c[5].empty())
      for (const std::string& m : split(c[5], ',')) s.members.push_back(std::stoull(m));
    out.sectors.push_back(std::move(s));
  }
  // how each sector is read: random points, or monomial pivots (docs/FILE_FORMATS.md §11.5)
  if (const std::optional<std::string> pv = find_section(payload, "pivots", what)) {
    std::istringstream pin(*pv);
    std::getline(pin, line);  // header
    std::map<std::string, std::size_t> at_label;
    for (std::size_t s = 0; s < out.sectors.size(); ++s) at_label[out.sectors[s].label] = s;
    while (std::getline(pin, line)) {
      if (line.empty()) continue;
      const std::vector<std::string> c = split(line, '\t');
      if (c.size() != 3 && c.size() != 4) throw std::runtime_error(what + ": malformed pivots row: " + line);
      const auto it = at_label.find(c[0]);
      if (it == at_label.end()) throw std::runtime_error(what + ": pivots of an unknown sector " + c[0]);
      SectorKeys& s = out.sectors[it->second];
      if (c[1] == "points") continue;
      if (c[1] != "pivots") throw std::runtime_error(what + ": unknown method " + c[1]);
      s.method = 1;
      if (!c[2].empty())
        for (const std::string& q : split(c[2], ',')) {
          const std::vector<std::string> letters = split(q, '/');
          if (letters.size() != plan.letters.size()) throw std::runtime_error(what + ": a pivot needs one part per letter");
          std::vector<std::vector<int>> comps(letters.size());
          for (std::size_t L = 0; L < letters.size(); ++L)
            if (!letters[L].empty())
              for (const std::string& x : split(letters[L], '.')) comps[L].push_back(std::stoi(x));
          s.pivots.push_back(std::move(comps));
        }
      if (c.size() == 4 && !c[3].empty())
        for (const std::string& x : split(c[3], ',')) s.pivot_points.push_back(std::stoi(x));
      if (s.pivots.size() + s.pivot_points.size() != s.members.size() || s.points != static_cast<std::int64_t>(s.members.size()))
        throw std::runtime_error(what + ": sector " + s.label + " needs one probe per member");
    }
  }
  // sectors certified by grids: their split factor and grid seed (members are product ids)
  if (const std::optional<std::string> gr = find_section(payload, "grids", what)) {
    std::istringstream gin(*gr);
    std::getline(gin, line);  // header
    std::map<std::string, std::size_t> at_label;
    for (std::size_t s = 0; s < out.sectors.size(); ++s) at_label[out.sectors[s].label] = s;
    while (std::getline(gin, line)) {
      if (line.empty()) continue;
      const std::vector<std::string> c = split(line, '\t');
      if (c.size() != 3) throw std::runtime_error(what + ": malformed grids row: " + line);
      const auto it = at_label.find(c[0]);
      if (it == at_label.end()) throw std::runtime_error(what + ": a grid of an unknown sector " + c[0]);
      out.sectors[it->second].grid_a = std::stoi(c[1]);
      out.sectors[it->second].grid_seed = std::stoull(c[2]);
    }
  }
  // E per sector, when stored: member by member, its values at the points (u64 little-endian)
  if (const std::optional<std::string> v = find_section(payload, "values", what)) {
    std::size_t at = 0;
    for (SectorKeys& s : out.sectors) {
      s.values.assign(s.members.size(), std::vector<std::uint64_t>(static_cast<std::size_t>(s.points), 0));
      for (auto& col : s.values)
        for (auto& x : col) {
          if (at + 8 > v->size()) throw std::runtime_error(what + ": truncated values section");
          std::uint64_t w = 0;
          for (int i = 0; i < 8; ++i) w |= static_cast<std::uint64_t>(static_cast<unsigned char>((*v)[at + i])) << (8 * i);
          x = w, at += 8;
        }
    }
    if (at != v->size()) throw std::runtime_error(what + ": values section of the wrong length");
  }
  return out;
}

int sector_dagger(const Plan& plan, const std::vector<int>& counts) {
  if (counts.size() != plan.letters.size()) throw std::invalid_argument("sector_dagger: one count per letter");
  int sign = 1;
  long fermions = 0, adjoints = 0;
  for (std::size_t l = 0; l < plan.letters.size(); ++l) {
    if (counts[l] == 0) continue;
    const PlanLetter& L = plan.letters[l];
    if (L.conjugate >= 0) throw std::invalid_argument("sector_dagger: the complex letter " + L.name + " (not supported)");
    if (L.dagger_sign < 0 && (counts[l] & 1)) sign = -sign;
    if (L.fermion) fermions += counts[l];
    for (const group::LetterRep::Part& part : L.rep.parts) {
      if (part.kind != group::RepKind::adjoint) continue;
      const group::GroupFactor& g = plan.factors[static_cast<std::size_t>(part.factor)];
      if (g.type != group::GroupType::su || g.n != 2)
        throw std::invalid_argument("sector_dagger: an adjoint of " + group::display_name(g) + " (only SU(2) is supported)");
      adjoints += counts[l];
    }
  }
  if ((fermions * (fermions - 1) / 2) % 2) sign = -sign;
  if (adjoints % 2) sign = -sign;
  return sign;
}

std::vector<char> imaginary_keys(const Plan& plan, const KeysRecord& keys, const std::vector<int>& reduced) {
  std::int64_t total = 0;
  for (const int r : reduced) total += r;
  std::vector<char> out(static_cast<std::size_t>(total), 0);
  // TEMP switch (local/d6-excited): MQM_NO_KEY_PHASES=1 keeps every key real, as before
  if (std::getenv("MQM_NO_KEY_PHASES")) return out;
  // the phases follow from Hermiticity alone (<N>* = <N^dagger> = d <N>), with or without an antiunitary; only a
  // non-scalar antiunitary needs them to be computable (a scalar one keeps d = +1 sectors only, as BFSS's K0)
  bool nonscalar = false;
  for (const PlanSymmetry& s : plan.symmetries)
    if (s.applied && s.kind == model::Symmetry::Kind::antiunitary && s.action != SectorAction::scalar) nonscalar = true;
  const bool scalar_only = !nonscalar;
  if (reduced.size() != keys.sectors.size()) throw std::invalid_argument("imaginary_keys: one key count per sector");
  std::int64_t at = 0;
  for (std::size_t s = 0; s < keys.sectors.size(); ++s) {
    const int n = reduced[s];
    int d = 1;
    try {
      if (n > 0) d = sector_dagger(plan, keys.sectors[s].counts);
    } catch (const std::invalid_argument&) {
      if (scalar_only) return std::vector<char>(out.size(), 0);  // as before (SU(3) BFSS, complex letters)
      throw;
    }
    if (d < 0) std::fill(out.begin() + at, out.begin() + at + n, 1);
    at += n;
  }
  return out;
}


struct SectorBasis::Impl {
  const Plan* plan = nullptr;
  modp::Fp f;
  SectorLayout lay;
  std::vector<SectorPoint> points;
  std::unique_ptr<modp::Subsets> sub;
  std::vector<SectorPoint> images;                          // the points under the plan's twisted symmetry, if one applies
  std::vector<Monomial> pivots;                             // method 1: the sector is read at these monomials instead
  bool probes_pivots = false;                                // method 1: monomial pivots, then `points`
  std::string label;
  std::vector<std::uint64_t> seeds;                         // the members' draw seeds (product ids of a grid)
  int grid_a = -1;                                           // a grid's split factor (SectorKeys::grid_a)
  std::uint64_t grid_seed = 0;
  int r = 0;
  std::vector<int> pivot_rows;                              // r rows of E with an invertible square
  std::vector<std::vector<std::uint64_t>> E;                // K x r
  std::vector<std::vector<std::uint64_t>> inv;              // inverse of E[pivot_rows][:]
  bool stored = false;                                       // E as the keys step stored it (modulo its prime)
  std::vector<std::unique_ptr<std::vector<modp::Tensor>>> members;  // the basis networks, regenerated on first use
  std::mutex regenerating;                                   // guards members
};

namespace {

std::vector<modp::Tensor> regenerate(const modp::Fp& f, const Plan& plan, const SectorLayout& lay, std::uint64_t seed,
                                     const std::string& label, int grid_a, std::uint64_t grid_seed) {
  std::vector<modp::Tensor> nodes;
  if (grid_a >= 0 ? !draw_product(f, plan, lay, grid_a, grid_seed, seed, nodes) : !draw_member(f, plan, lay, seed, nodes))
    throw std::runtime_error("SectorBasis: a stored member of sector " + label + " does not regenerate");
  return nodes;
}

}  // namespace

SectorBasis::SectorBasis(const Plan& plan, const SectorKeys& keys, std::uint64_t base_seed, std::uint64_t values_prime)
    : impl_(std::make_unique<Impl>()) {
  Impl& m = *impl_;
  m.plan = &plan;
  m.f = modp::make_field();
  m.lay = sector_layout(plan, keys.counts);
  m.label = keys.label;
  m.seeds = keys.members;
  m.grid_a = keys.grid_a;
  m.grid_seed = keys.grid_seed;
  m.r = static_cast<int>(keys.members.size());
  m.members.resize(static_cast<std::size_t>(m.r));
  const std::uint64_t seed = sector_seed(base_seed, keys.label);
  const int npoints = static_cast<int>(keys.points);
  m.probes_pivots = keys.method == 1;
  if (keys.method == 1) {  // read at monomial pivots (a member's coefficient there is its C-even part's), then at points
    for (const auto& q : keys.pivots) m.pivots.push_back(Monomial{q});
    if (!keys.pivot_points.empty()) {
      const int top = *std::max_element(keys.pivot_points.begin(), keys.pivot_points.end());
      const std::vector<SectorPoint> all = sector_points(m.f, plan, keys.counts, top + 1, seed);
      for (const int i : keys.pivot_points) m.points.push_back(all[static_cast<std::size_t>(i)]);
    }
  } else {
    m.points = sector_points(m.f, plan, keys.counts, npoints, seed);  // the points the keys step certified with
  }
  if (const PlanSymmetry* s = twisted_symmetry(plan)) {  // C-even: (T(x) + T(Cx)) / 2 at every point
    const std::vector<LetterAction> action = twisted_actions(plan, *s);
    for (const SectorPoint& x : m.points) m.images.push_back(act(m.f, plan, action, x));
  }
  m.sub = std::make_unique<modp::Subsets>(sector_fermions(plan, keys.counts));
  // E: each member's values at the points, stored by the keys step when taken modulo this prime, else evaluated
  m.E.assign(static_cast<std::size_t>(npoints), std::vector<std::uint64_t>(static_cast<std::size_t>(m.r), 0));
  const bool stored = values_prime == m.f.p && static_cast<int>(keys.values.size()) == m.r;
  m.stored = stored;
  for (int j = 0; j < m.r; ++j) {
    std::vector<std::uint64_t> col;
    if (stored) {
      col = keys.values[static_cast<std::size_t>(j)];
      if (static_cast<int>(col.size()) != npoints) throw std::runtime_error("SectorBasis: stored values of the wrong length");
    } else {
      m.members[static_cast<std::size_t>(j)] = std::make_unique<std::vector<modp::Tensor>>(
          regenerate(m.f, plan, m.lay, keys.members[static_cast<std::size_t>(j)], keys.label, keys.grid_a, keys.grid_seed));
      col = values(*m.members[static_cast<std::size_t>(j)]);
    }
    for (int q = 0; q < npoints; ++q) m.E[q][j] = col[q];
  }
  // r independent rows of E (the first ones, in order) and the inverse of that square block (Gauss-Jordan modulo p,
  // plan/modinv.h: the row updates on idle workers). As many probes as members (a sector read at pivots): E itself, when
  // invertible, is that block -- every row is then taken in order -- so the echelon pass (r^3 on one thread; SU(3) L12:
  // 8,224 members) is skipped; otherwise, or when E is singular, the rows are chosen as before.
  const int r = m.r;
  if (npoints == r && invert_mod(m.f, m.E, m.inv)) {
    for (int q = 0; q < r; ++q) m.pivot_rows.push_back(q);
    return;
  }
  modp::Echelon rows{&m.f, static_cast<std::size_t>(m.r), {}, {}};
  for (int q = 0; q < npoints && static_cast<int>(m.pivot_rows.size()) < m.r; ++q)
    if (rows.offer(m.E[q])) m.pivot_rows.push_back(q);
  if (static_cast<int>(m.pivot_rows.size()) != m.r)
    throw std::runtime_error("SectorBasis: sector " + keys.label + " lost rank (not the keys step's points)");
  std::vector<std::vector<std::uint64_t>> block(static_cast<std::size_t>(r));
  for (int i = 0; i < r; ++i) block[static_cast<std::size_t>(i)] = m.E[static_cast<std::size_t>(m.pivot_rows[static_cast<std::size_t>(i)])];
  if (!invert_mod(m.f, block, m.inv)) throw std::runtime_error("SectorBasis: singular pivot block");
}

SectorBasis::SectorBasis(const Plan& plan, const SectorKeys& keys, const modp::Fp& field) : impl_(std::make_unique<Impl>()) {
  Impl& m = *impl_;
  m.plan = &plan;
  m.f = field;
  m.lay = sector_layout(plan, keys.counts);
  m.label = keys.label;
  m.seeds = keys.members;
  m.grid_a = keys.grid_a;
  m.grid_seed = keys.grid_seed;
  m.r = static_cast<int>(keys.members.size());
  m.members.resize(static_cast<std::size_t>(m.r));
  m.sub = std::make_unique<modp::Subsets>(sector_fermions(plan, keys.counts));
}

SectorBasis::~SectorBasis() = default;
SectorBasis::SectorBasis(SectorBasis&&) noexcept = default;

const SectorLayout& SectorBasis::layout() const { return impl_->lay; }
int SectorBasis::rank() const { return impl_->r; }
const modp::Fp& SectorBasis::field() const { return impl_->f; }
const std::vector<modp::Tensor>& SectorBasis::member_nodes(int j) const {
  Impl& m = *impl_;
  const std::lock_guard<std::mutex> lock(m.regenerating);
  auto& slot = m.members.at(static_cast<std::size_t>(j));
  if (!slot)
    slot = std::make_unique<std::vector<modp::Tensor>>(
        regenerate(m.f, *m.plan, m.lay, m.seeds[static_cast<std::size_t>(j)], m.label, m.grid_a, m.grid_seed));
  return *slot;
}

std::vector<std::uint64_t> SectorBasis::values(const std::vector<modp::Tensor>& nodes) const {
  const Impl& m = *impl_;
  std::vector<std::uint64_t> v;
  if (m.probes_pivots) {
    const MonomialNetwork net(m.f, *m.plan, m.lay, nodes);
    v.reserve(m.pivots.size() + m.points.size());
    for (const Monomial& q : m.pivots) v.push_back(net.coefficient(q));
    if (m.points.empty()) return v;
  }
  std::vector<std::uint64_t> pv = sector_values(m.f, *m.plan, m.lay, nodes, m.points, *m.sub);
  if (!m.images.empty()) {
    const std::vector<std::uint64_t> w = sector_values(m.f, *m.plan, m.lay, nodes, m.images, *m.sub);
    const std::uint64_t half = m.f.inv(2);
    for (std::size_t q = 0; q < pv.size(); ++q) pv[q] = m.f.mul(half, m.f.add(pv[q], w[q]));
  }
  v.insert(v.end(), pv.begin(), pv.end());
  return v;
}

std::vector<std::uint64_t> SectorBasis::coords(const std::vector<std::uint64_t>& v) const {
  const Impl& m = *impl_;
  if (m.E.empty() && m.r > 0) throw std::logic_error("SectorBasis::coords: a members-only basis has no points");
  if (v.size() != m.E.size()) throw std::invalid_argument("SectorBasis::coords: one value per point");
  std::vector<std::uint64_t> c(static_cast<std::size_t>(m.r), 0);
  for (int i = 0; i < m.r; ++i) {
    std::uint64_t s = 0;
    for (int j = 0; j < m.r; ++j) s = m.f.add(s, m.f.mul(m.inv[i][j], v[m.pivot_rows[j]]));
    c[i] = s;
  }
  // every point must agree: v in the span of the basis (an invariant operator of this sector)
  for (std::size_t q = 0; q < m.E.size(); ++q) {
    std::uint64_t s = 0;
    for (int j = 0; j < m.r; ++j) s = m.f.add(s, m.f.mul(m.E[q][j], c[j]));
    if (s != v[q]) throw std::runtime_error("SectorBasis::coords: the values are not in the basis span");
  }
  return c;
}

}  // namespace mqm::plan

namespace mqm::plan {

double dense_estimate(const modp::Fp& f, const Plan& plan, const std::vector<int>& counts, std::int64_t target,
                      std::uint64_t seed, bool symmetric, int sample) {
  constexpr int kPlanned = 16, kProbe = 4;      // draws planned; points each measured draw is evaluated at
  const SectorLayout lay = sector_layout(plan, counts);
  const modp::Subsets sub(sector_fermions(plan, counts));
  const int npoints = static_cast<int>(target) + 4;
  const double images = symmetric ? 2.0 : 1.0;
  const double blocks = std::ceil(npoints / 16.0) * images;
  // The planned work of the first kPlanned draws (draw costs vary 100x, so one or two draws are a poor sample),
  // corrected by the ratio of the work the contraction executes (graded_stats: multiply-adds, a deterministic count) to
  // the planned work, measured on the first `sample` draws at kProbe points: the plan alone undercounts some networks
  // 30x (four-spinor sectors under a {3, 6} split), two executed draws alone misjudge others 3x.
  const std::vector<SectorPoint> points = sector_points(f, plan, counts, kProbe, seed);
  modp::Rng draws(seed);
  double planned = 0, pairs = 0, ratio_sum = 0;
  int n = 0, measured = 0;
  for (int k = 0; k < 64 * kPlanned && n < kPlanned; ++k) {
    std::vector<modp::Tensor> nodes;
    if (!draw_member(f, plan, lay, draws.next(), nodes)) continue;
    const double plan16 = sector_cost(plan, lay, nodes, 16, sub);
    planned += plan16;
    pairs += static_cast<double>(nodes.size() + lay.positions.size()) - 1;
    if (measured < sample && plan16 > 0) {
      const modp::GradedStats before = modp::graded_stats();
      (void)sector_values(f, plan, lay, nodes, points, sub);
      const double executed16 = static_cast<double>(modp::graded_stats().macs - before.macs) * 16.0 / kProbe;
      ratio_sum += std::max(1.0, executed16 / plan16);
      ++measured;
    }
    ++n;
  }
  if (n == 0) return 0;
  const double ratio = measured ? ratio_sum / measured : 1.0;
  return (planned / n * ratio * kMacNs + pairs / n * kPairNs) * blocks * 1.5 * static_cast<double>(target);
}

}  // namespace mqm::plan

namespace mqm::plan {

const std::vector<int>& SectorBasis::point_rows() const { return impl_->pivot_rows; }
const std::vector<std::uint64_t>& SectorBasis::member_ids() const { return impl_->seeds; }
int SectorBasis::grid_a() const { return impl_->grid_a; }
std::uint64_t SectorBasis::grid_seed() const { return impl_->grid_seed; }
const std::vector<std::vector<std::uint64_t>>& SectorBasis::stored_probe_values() const {
  static const std::vector<std::vector<std::uint64_t>> none;
  return impl_->probes_pivots && impl_->stored ? impl_->E : none;
}

}  // namespace mqm::plan
