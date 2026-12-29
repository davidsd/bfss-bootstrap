#include "plan/moments.h"

#include <algorithm>
#include <numeric>
#include <sstream>
#include <stdexcept>

#include "exact/parallel.h"

namespace mqm::plan {

std::string sector_label(const Plan& plan, const std::vector<int>& counts) {
  std::vector<std::size_t> by_name(plan.letters.size());
  std::iota(by_name.begin(), by_name.end(), 0);
  std::sort(by_name.begin(), by_name.end(),
            [&](std::size_t a, std::size_t b) { return plan.letters[a].name < plan.letters[b].name; });
  std::string label;
  for (std::size_t l : by_name) {
    if (counts[l] == 0) continue;
    if (!label.empty()) label += ',';
    label += plan.letters[l].name + ':' + std::to_string(counts[l]);
  }
  return label;
}

bool place_letters(const Plan& plan, const SectorLayout& lay, const CompiledTerm& t, std::map<int, int>& relabel) {
  std::vector<std::size_t> next_pos(plan.letters.size(), 0);
  std::vector<std::vector<std::size_t>> positions(plan.letters.size());
  for (std::size_t p = 0; p < lay.positions.size(); ++p) positions[lay.positions[p].letter].push_back(p);
  std::vector<std::size_t> fermions;  // the positions of the fermion occurrences, in written order
  for (const LetterUse& u : t.letters) {
    const std::size_t p = positions[u.letter][next_pos[u.letter]++];
    const auto& pos = lay.positions[p];
    for (std::size_t k = 0; k < u.labels.size(); ++k) relabel[u.labels[k]] = pos.labels[k];
    if (plan.letters[u.letter].fermion) fermions.push_back(p);
  }
  std::size_t inversions = 0;
  for (std::size_t a = 0; a < fermions.size(); ++a)
    for (std::size_t b = a + 1; b < fermions.size(); ++b) inversions += fermions[a] > fermions[b];
  return inversions % 2 == 1;
}

std::vector<std::uint64_t> sector_coords(const modp::Fp& f, const SectorReading& S, std::size_t s,
                                         const std::vector<std::uint64_t>& v) {
  if (!S.dual[s]) return S.pivots[s]->coords(v);
  std::vector<std::uint64_t> c(v.size());
  for (std::size_t q = 0; q < v.size(); ++q) c[q] = f.mul(S.twist[s][q], v[q]);
  return c;
}

std::vector<std::pair<std::int64_t, std::uint64_t>> evaluate_terms(const modp::Fp& f, const SectorReading& S,
                                                                   const std::vector<CompiledTerm>& terms) {
  const Plan& plan = *S.plan;
  std::map<std::size_t, std::vector<std::uint64_t>> acc;  // sector -> values at its probes
  for (const CompiledTerm& t : terms) {
    std::vector<int> counts(plan.letters.size(), 0);
    exact::Rational w(0);
    for (const LetterUse& u : t.letters) ++counts[u.letter], w += plan.letters[u.letter].weight;
    if (S.max_weight < w) throw std::logic_error("evaluate_terms: a term heavier than the sectors' cutoff");
    const auto it = S.index.find(sector_label(plan, counts));
    if (it == S.index.end()) continue;  // a sector without keys: its moments vanish
    const SectorLayout& lay = S.bases[it->second]->layout();
    // the term's letters onto the layout's positions, every other label moved past the layout's labels; the term's
    // fermions read in position order carry the sign of that reordering
    std::map<int, int> relabel;
    const bool odd = place_letters(plan, lay, t, relabel);
    int fresh = lay.next_label;
    std::vector<modp::Tensor> nodes = t.nodes;
    for (modp::Tensor& n : nodes)
      for (int& l : n.labels) {
        const auto r = relabel.find(l);
        if (r != relabel.end()) {
          l = r->second;
        } else {
          relabel[l] = fresh;
          l = fresh++;
        }
      }
    // the term's values at the sector's probes: coefficients at its monomials, then values at its points
    const std::vector<std::uint64_t> vals = S.pivots[it->second]->values(lay, nodes);
    const std::uint64_t c = odd ? f.neg(f.from_qi(t.coefficient)) : f.from_qi(t.coefficient);
    auto& a = acc[it->second];
    if (a.empty()) a.assign(vals.size(), 0);
    for (std::size_t q = 0; q < vals.size(); ++q) a[q] = f.add(a[q], f.mul(c, vals[q]));
  }
  std::vector<std::pair<std::int64_t, std::uint64_t>> out;
  for (const auto& [s, v] : acc) {
    std::vector<std::uint64_t> c = sector_coords(f, S, s, v);
    if (!S.reduce[s].empty()) {  // onto the symmetry-reduced keys: U^T c
      const auto& U = S.reduce[s];
      std::vector<std::uint64_t> red(static_cast<std::size_t>(S.reduced[s]), 0);
      for (std::size_t k = 0; k < U.size(); ++k)
        for (std::size_t j = 0; j < red.size(); ++j)
          if (U[k][j] && c[k]) red[j] = f.add(red[j], f.mul(U[k][j], c[k]));
      c = std::move(red);
    }
    for (std::size_t j = 0; j < c.size(); ++j)
      if (c[j]) out.emplace_back(S.offset[s] + static_cast<std::int64_t>(j), c[j]);
  }
  return out;
}

namespace {

std::vector<std::string> split(const std::string& s, char sep) {
  std::vector<std::string> out;
  std::size_t a = 0;
  for (std::size_t e; (e = s.find(sep, a)) != std::string::npos; a = e + 1) out.push_back(s.substr(a, e - a));
  out.push_back(s.substr(a));
  return out;
}

// "c.c/c.c,..." -> monomials (per letter its components); "" -> none
std::vector<Monomial> parse_monomials(const std::string& text, std::size_t letters) {
  std::vector<Monomial> out;
  if (text.empty()) return out;
  for (const std::string& m : split(text, ',')) {
    Monomial q;
    const std::vector<std::string> per = split(m, '/');
    if (per.size() != letters) throw std::runtime_error("read_sectors: a probe with the wrong number of letters: " + m);
    for (const std::string& l : per) {
      std::vector<int> comps;
      if (!l.empty())
        for (const std::string& c : split(l, '.')) comps.push_back(std::stoi(c));
      q.comps.push_back(std::move(comps));
    }
    out.push_back(std::move(q));
  }
  return out;
}

}  // namespace

SectorReading read_sectors(const modp::Fp& f, const Plan& plan, const KeysRecord& keys, const std::string& coordinates,
                           const std::vector<SymmetryAction>& actions, int threads) {
  const std::size_t n = keys.sectors.size();
  struct Line {
    std::int64_t reduced = 0;
    bool dual = false;
    std::vector<Monomial> probes;
    std::vector<int> points;
    std::uint64_t point_seed = 0;
  };
  std::vector<Line> lines(n);
  {
    std::istringstream in(coordinates);
    std::string row;
    std::getline(in, row);
    if (row.rfind("label\tkeys\t", 0) != 0) throw std::runtime_error("read_sectors: a coordinates section of another format");
    std::size_t s = 0;
    while (std::getline(in, row)) {
      if (row.empty()) continue;
      const std::vector<std::string> fl = split(row, '\t');
      if (fl.size() != 6 || s >= n || fl[0] != keys.sectors[s].label)
        throw std::runtime_error("read_sectors: the coordinates section disagrees with the keys at line " + row);
      Line& l = lines[s++];
      l.reduced = std::stoll(fl[1]);
      l.dual = fl[2] == "dual";
      l.probes = parse_monomials(fl[3], plan.letters.size());
      if (!fl[4].empty())
        for (const std::string& p : split(fl[4], ',')) l.points.push_back(std::stoi(p));
      l.point_seed = std::stoull(fl[5]);
    }
    if (s != n) throw std::runtime_error("read_sectors: the coordinates section lists fewer sectors than the keys");
  }
  SectorReading S;
  S.plan = &plan;
  S.max_weight = plan.max_key_weight;
  S.bases.resize(n);
  S.pivots.resize(n);
  S.reduce.resize(n);
  S.reduced.assign(n, 0);
  S.dual.assign(n, 0);
  S.twist.resize(n);
  const std::vector<std::vector<int>> phases = component_phases(plan);
  const std::uint64_t ipow[4] = {1, f.i, f.p - 1, f.p - f.i};  // i^0 .. i^3
  exact::parallel_for(n, threads, [&](std::size_t s) {
    const SectorKeys& sk = keys.sectors[s];
    const Line& l = lines[s];
    S.bases[s] = f.p == keys.prime ? std::make_unique<SectorBasis>(plan, sk, keys.seed, keys.prime)
                                   : std::make_unique<SectorBasis>(plan, sk, f);
    const SectorBasis& basis = *S.bases[s];
    const int r = static_cast<int>(sk.members.size());
    if (l.dual) {
      if (!actions.empty()) throw std::runtime_error("read_sectors: a dual sector under a non-scalar symmetry");
      S.pivots[s] = std::make_unique<PivotBasis>(
          PivotBasis::probes_only(f, plan, basis.layout(), l.probes, l.points, l.point_seed, &phases));
      std::vector<std::uint64_t> tw;
      for (const Monomial& q : l.probes) {
        const int e = monomial_phase(phases, q);
        if (e < 0) throw std::runtime_error("read_sectors: a dual probe without a phase in sector " + sk.label);
        tw.push_back(ipow[(4 - e) % 4]);
      }
      tw.resize(tw.size() + l.points.size(), 1);  // rational points: as valued
      S.twist[s] = std::move(tw);
      S.dual[s] = 1;
      S.reduced[s] = r;
    } else if (r > 0) {
      // member coordinates are intrinsic: any probes that separate the members give them; the keys' own, else a search
      const std::uint64_t pseed = sector_seed(keys.seed ^ 0x7069766F7473ull, sk.label);
      const std::uint64_t point_seed = sector_seed(keys.seed, sk.label);
      if (sk.method == 1) {
        std::vector<Monomial> given;
        for (const auto& q : sk.pivots) given.push_back(Monomial{q});
        S.pivots[s] = std::make_unique<PivotBasis>(f, plan, basis, given, sk.pivot_points, point_seed, pseed);
      } else {
        S.pivots[s] = std::make_unique<PivotBasis>(f, plan, basis, pseed, point_seed);
      }
      int reduced = r;
      if (!actions.empty()) {
        S.reduce[s] = invariant_keys(f, plan, basis, *S.pivots[s], actions, sk.label);
        reduced = S.reduce[s].empty() ? 0 : static_cast<int>(S.reduce[s][0].size());
      }
      S.reduced[s] = reduced;
    }
    // (TEMP experiment 2026-10-08, keys from unit products: a line built from the keys alone records -1, "as computed")
    if (l.reduced >= 0 && S.reduced[s] != l.reduced)
      throw std::runtime_error("read_sectors: sector " + sk.label + " reduces to " + std::to_string(S.reduced[s]) +
                               " keys, the rows recorded " + std::to_string(l.reduced));
  });
  std::int64_t offset = 0;
  for (std::size_t s = 0; s < n; ++s) {
    S.offset.push_back(offset);
    if (S.reduced[s] > 0) S.index[keys.sectors[s].label] = s;
    offset += S.reduced[s];
  }
  return S;
}

}  // namespace mqm::plan
