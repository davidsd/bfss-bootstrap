#include "steps/rows/rows_step.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iterator>
#include <stdexcept>
#include <string>
#include <functional>
#include <map>
#include <set>
#include <mutex>
#include <memory>
#include <numeric>
#include <optional>
#include <thread>

#include <fcntl.h>
#include <unistd.h>

#include "algebra/weyl.h"
#include "exact/multimodular.h"
#include "exact/parallel.h"
#include "group/characters.h"
#include "model/parse.h"
#include "plan/factored.h"
#include "plan/moments.h"
#include "plan/monomials.h"
#include "plan/operators.h"
#include "plan/payload.h"
#include "plan/plan.h"
#include "plan/sectors.h"
#include "plan/symmetries.h"
#include "plan/valley.h"
#include "tensor/basis.h"
#include "tensor/modp.h"
#include "tensor/modp_primitives.h"
#include "tensor/modp_graded.h"

namespace mqm::steps::rows {
namespace {

using modp::Fp;
using modp::Tensor;

// ---- the per-item cache (Input::cache_dir): a multiplier space's certificate as little-endian u64 fields
void put_u64(std::string& o, std::uint64_t v) {
  for (int i = 0; i < 8; ++i) o.push_back(static_cast<char>((v >> (8 * i)) & 0xff));
}
std::uint64_t get_u64(const std::string& s, std::size_t& at) {
  if (at + 8 > s.size()) throw std::runtime_error("rows: a truncated cache entry");
  std::uint64_t v = 0;
  for (int i = 0; i < 8; ++i) v |= static_cast<std::uint64_t>(static_cast<unsigned char>(s[at + static_cast<std::size_t>(i)])) << (8 * i);
  at += 8;
  return v;
}
const std::string kSpaceMagic = "MQMSPAC1";
std::string encode_space(const plan::CertifiedBasis& b, int grid_a, std::uint64_t grid_seed) {
  std::string o = kSpaceMagic;
  put_u64(o, b.members.size());
  for (const std::uint64_t m : b.members) put_u64(o, m);
  put_u64(o, b.values.size());
  for (const auto& col : b.values) {
    put_u64(o, col.size());
    for (const std::uint64_t v : col) put_u64(o, v);
  }
  put_u64(o, static_cast<std::uint64_t>(b.candidates));
  put_u64(o, static_cast<std::uint64_t>(b.points));
  put_u64(o, static_cast<std::uint64_t>(static_cast<std::int64_t>(grid_a)));
  put_u64(o, grid_seed);
  return o;
}
bool decode_space(const std::string& s, plan::CertifiedBasis& b, int& grid_a, std::uint64_t& grid_seed) {
  if (s.compare(0, kSpaceMagic.size(), kSpaceMagic) != 0) return false;
  std::size_t at = kSpaceMagic.size();
  b.members.resize(get_u64(s, at));
  for (std::uint64_t& m : b.members) m = get_u64(s, at);
  b.values.resize(get_u64(s, at));
  for (auto& col : b.values) {
    col.resize(get_u64(s, at));
    for (std::uint64_t& v : col) v = get_u64(s, at);
  }
  b.candidates = static_cast<std::int64_t>(get_u64(s, at));
  b.points = static_cast<std::int64_t>(get_u64(s, at));
  grid_a = static_cast<int>(static_cast<std::int64_t>(get_u64(s, at)));
  grid_seed = get_u64(s, at);
  return at == s.size();
}
std::uint64_t fnv64(const std::string& s) {
  std::uint64_t h = 1469598103934665603ull;
  for (const char x : s) h = (h ^ static_cast<unsigned char>(x)) * 1099511628211ull;
  return h;
}
// 2026-11-30: a sector's key basis as a row job's cached coordinates depend on it (the members, i.e. the
// key functionals, and the grid they are drawn on). A cached row job (MQMROWJ2) records it per sector it touches and is
// reused only when every one matches: the job's own key (family, space, members) does not see the target sectors'
// bases, so a sector re-keyed by another read method (MQM_KEYS_METHOD_FOR) made MQMROWJ1 entries hand back rows in the
// old basis (SU(4) L11: the reused rows' rank 7,019 unchanged, their X:7,psi:2 coordinates meaning other functionals;
// L10 with old and new rows mixed: rank 7,572).
std::uint64_t basis_hash(const plan::SectorKeys& ks, const plan::SectorReading& S, std::size_t s) {
  std::string k = ks.label + '|' + std::to_string(ks.characters) + '|' + std::to_string(ks.grid_a) + '|' +
                  std::to_string(ks.grid_seed) + '|';
  for (const std::uint64_t m : ks.members) k += std::to_string(m) + ',';
  // a dual sector's coordinates are its (twisted) probe values: the probes are part of its basis (review,
  // 2026-12-01)
  if (s < S.dual.size() && S.dual[s] && S.pivots[s]) {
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
  return fnv64(k);
}
bool read_whole(const std::string& path, std::string& out) {
  std::ifstream in(path, std::ios::binary);
  if (!in) return false;
  out.assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
  return true;
}
void write_whole(const std::string& path, const std::string& data) {  // whole or not at all (rename)
  // a temporary of this writer's own (process, thread): processes sharing the item cache (MQM_ROWS_FILL) may write the
  // same item at once (a sector's context), and a shared path.tmp could interleave them
  const std::string tmp = path + ".tmp." + std::to_string(::getpid()) + '.' +
                          std::to_string(std::hash<std::thread::id>{}(std::this_thread::get_id()) % 1000000007u);
  {
    std::ofstream o(tmp, std::ios::binary);
    o.write(data.data(), static_cast<std::streamsize>(data.size()));
  }
  std::rename(tmp.c_str(), path.c_str());
}
// MQM_ROWS_FILL (2026-11-25): several processes, on hosts sharing the item cache, split the rows stage's
// multiplier spaces and row jobs: an item is taken with an O_EXCL claim file beside it (content: host, pid, Slurm job),
// skipped when cached or claimed, and its claim removed once the item is written. A claim left by a killed process
// blocks its item until removed (scripts/su3rows_clusterA.sb removes those of Slurm jobs no longer running).
bool take_claim(const std::string& item_path) {
  const std::string claim = item_path + ".claim";
  const int fd = ::open(claim.c_str(), O_CREAT | O_EXCL | O_WRONLY, 0644);
  if (fd < 0) return false;
  char host[256] = {0};
  ::gethostname(host, sizeof host - 1);
  const char* job = std::getenv("SLURM_JOB_ID");
  const std::string who = std::string(host) + ' ' + std::to_string(::getpid()) + ' ' + (job ? job : "-") + '\n';
  if (::write(fd, who.data(), who.size()) < 0) {
  }
  ::close(fd);
  return true;
}
void drop_claim(const std::string& item_path) { std::remove((item_path + ".claim").c_str()); }
struct ClaimHold {  // drops the claim on the way out, however it is left
  std::string item;
  ~ClaimHold() {
    if (!item.empty()) drop_claim(item);
  }
};
using plan::CompiledTerm;
using plan::LetterUse;

// the sector reading (probes, coordinates, reductions) is shared with the later steps (plan/moments.h)
using Sectors = plan::SectorReading;
using plan::place_letters;
using plan::sector_coords;
using plan::sector_label;

int max_label(const CompiledTerm& t) {
  int m = -1;
  for (const Tensor& n : t.nodes)
    for (int l : n.labels) m = std::max(m, l);
  for (const LetterUse& u : t.letters)
    for (int l : u.labels) m = std::max(m, l);
  for (int l : t.open) m = std::max(m, l);
  return m;
}

// A generator X: its Weyl symbol (labels from 0), the parts of its open indices, its weight and fermion parity.
struct Generator {
  std::string name;
  std::vector<CompiledTerm> terms;
  std::vector<group::LetterRep::Part> open;
  exact::Rational weight;
  int parity = 0;
  bool mixed = false;                 // terms = part[0] + i part[1], both non-empty: rows over Q(i)
  std::vector<CompiledTerm> part[2];  // when mixed: X0 and X1, of rational coefficients
};

// The generator X - shift, X the model operator `name`, or with `square` its square g_ab X^a * X^b over its one adjoint
// open index (g the trace form: the gauge Casimir, docs/DESIGN.md §6.2).
Generator generator_of(const Fp& f, const model::Model& m, const model::ExpandedModel& ex, const plan::Plan& plan,
                       const std::string& name, const exact::Rational& shift = exact::Rational(0), bool square = false) {
  Generator g;
  g.name = name;
  g.terms = plan::weyl_expand(f, m, ex, plan, plan::compile_operator(f, m, ex, plan, name));
  g.open = plan::open_index_parts(m, ex, plan, name);
  if (square) {
    if (g.open.size() != 1 || g.open[0].kind != group::RepKind::adjoint)
      throw std::runtime_error("rows: the square of " + name + " needs one adjoint open index");
    const group::GroupFactor& gf = plan.factors[static_cast<std::size_t>(g.open[0].factor)];
    std::vector<CompiledTerm> sq = plan::moyal_product(f, m, ex, plan, g.terms, g.terms);  // open labels: a's, then b's
    for (CompiledTerm& t : sq) {
      t.nodes.push_back(modp::metric(f, gf, group::RepKind::adjoint, {}, t.open[0], t.open[1]));
      t.open.clear();
    }
    g.terms = std::move(sq);
    g.open.clear();
  }
  // X = X0 + i X1 with X0, X1 of rational coefficients (the shift -c joins X0). Rows are homogeneous, so <O X> = 0 and
  // <O i^-1 X> = 0 are the same rows: X = i X1 is replaced by X1 (a supercharge written as i times rationals), which
  // keeps every row's key coordinates rational (docs/ROWS.md "Key coordinates"). With both parts (the mass terms of a
  // mass-deformed model) the rows are A + i B over Q(i), A from X0 and B from X1, each of rational coordinates.
  std::vector<CompiledTerm> cls[2];
  for (const CompiledTerm& t : g.terms)
    for (int k = 0; k < 2; ++k) {
      const exact::Rational& v = k == 0 ? t.coefficient.re() : t.coefficient.im();
      if (v.is_zero()) continue;
      CompiledTerm c = t;
      c.coefficient = exact::QI(v);
      cls[k].push_back(std::move(c));
    }
  if (!shift.is_zero()) {  // X - c: a constant term (a scalar X only)
    if (!g.open.empty()) throw std::runtime_error("rows: a shifted generator " + name + " with open indices");
    CompiledTerm c;
    c.coefficient = exact::QI(exact::Rational(0) - shift);
    cls[0].push_back(std::move(c));
  }
  if (cls[0].empty() || cls[1].empty()) {
    g.terms = std::move(cls[0].empty() ? cls[1] : cls[0]);
  } else {
    g.mixed = true;
    g.terms = cls[0];
    for (CompiledTerm t : cls[1]) {
      t.coefficient = t.coefficient * exact::QI::i();
      g.terms.push_back(std::move(t));
    }
    g.part[0] = std::move(cls[0]);
    g.part[1] = std::move(cls[1]);
  }
  bool first = true;
  for (const CompiledTerm& t : g.terms) {
    exact::Rational w(0);
    int nf = 0;
    for (const LetterUse& u : t.letters) w += plan.letters[u.letter].weight, nf += plan.letters[u.letter].fermion ? 1 : 0;
    if (first || g.weight < w) g.weight = w;
    if (!first && (nf & 1) != g.parity) throw std::runtime_error("rows: generator " + name + " mixes fermion parities");
    g.parity = nf & 1;
    first = false;
  }
  return g;
}


// The generator's symbol at a point, as one tensor over its open labels (in declaration order): every boson letter at
// its one value, the fermion occurrences of a term at distinct vectors (copy k for the k-th in written order),
// antisymmetrized over their order, which is the Grassmann evaluation (a generator has few fermions per term).
std::vector<std::uint64_t> generator_at(const Fp& f, const plan::Plan& plan, const Generator& X, const plan::SectorPoint& x) {
  std::vector<std::uint64_t> total;
  for (const CompiledTerm& t : X.terms) {
    std::vector<int> fermion_uses;  // indices into t.letters of the fermion occurrences, written order
    for (std::size_t u = 0; u < t.letters.size(); ++u)
      if (plan.letters[static_cast<std::size_t>(t.letters[u].letter)].fermion) fermion_uses.push_back(static_cast<int>(u));
    std::vector<int> perm(fermion_uses.size());
    std::iota(perm.begin(), perm.end(), 0);
    const std::uint64_t coef = f.from_qi(t.coefficient);
    do {
      int inversions = 0;
      for (std::size_t a = 0; a < perm.size(); ++a)
        for (std::size_t b = a + 1; b < perm.size(); ++b) inversions += perm[a] > perm[b];
      std::vector<Tensor> net = t.nodes;
      std::size_t fermion_seen = 0;
      for (std::size_t u = 0; u < t.letters.size(); ++u) {
        const auto& copies = x.letters[static_cast<std::size_t>(t.letters[u].letter)];
        const bool fermion = std::find(fermion_uses.begin(), fermion_uses.end(), static_cast<int>(u)) != fermion_uses.end();
        Tensor v = copies[fermion ? static_cast<std::size_t>(perm[fermion_seen++]) : 0];
        v.labels = t.letters[u].labels;
        net.push_back(std::move(v));
      }
      const Tensor out = modp::contract_open(f, std::move(net), t.open);
      if (total.empty()) total.assign(out.data.size(), 0);
      for (std::size_t i = 0; i < out.data.size(); ++i) {
        const std::uint64_t term = f.mul(coef, out.data[i]);
        total[i] = inversions % 2 ? f.sub(total[i], term) : f.add(total[i], term);
      }
    } while (std::next_permutation(perm.begin(), perm.end()));
  }
  return total;
}

// The sign s of C(X) = s M X for the plan's twisted symmetry C (letter actions `action`), M acting on X's open indices
// as theta on its adjoint parts of the twisted factors (diagonal on the planner's components) and as the identity
// elsewhere: X compared at a random point x and at Cx. 0 when X is not of that form (its multipliers are then kept
// whole). Rows of a multiplier Z then satisfy row(Z) = s row(C~Z) with C~ = C on Z's letters and M^T on its open slots,
// so the multipliers of C~-eigenvalue -s give zero rows on the C-even keys.
int generator_sign(const Fp& f, const plan::Plan& plan, const Generator& X, const std::vector<plan::LetterAction>& action,
                   const std::vector<std::vector<std::uint64_t>>& open_diag, std::uint64_t seed) {
  // a point with one value per boson letter and enough distinct vectors per fermion letter (two per letter cover a
  // generator's fermion occurrences: at most two in every model's generators; more would need more copies)
  std::vector<int> counts(plan.letters.size(), 0);
  for (std::size_t L = 0; L < plan.letters.size(); ++L) counts[L] = plan.letters[L].fermion ? 2 : 1;
  for (const CompiledTerm& t : X.terms) {
    std::vector<int> per(plan.letters.size(), 0);
    for (const LetterUse& u : t.letters) ++per[static_cast<std::size_t>(u.letter)];
    for (std::size_t L = 0; L < plan.letters.size(); ++L)
      if (plan.letters[L].fermion && per[L] > counts[L]) counts[L] = per[L];
  }
  const plan::SectorPoint x = plan::sector_points(f, plan, counts, 1, seed)[0];
  const plan::SectorPoint cx = plan::act(f, plan, action, x);
  const std::vector<std::uint64_t> v = generator_at(f, plan, X, x), w = generator_at(f, plan, X, cx);
  if (v.empty() || v.size() != w.size()) return 0;
  // the open components in row-major order over X's open slots; M is diagonal: the product of the slots' entries
  std::vector<std::size_t> dims;
  for (const auto& d : open_diag) dims.push_back(d.size());
  int sign = 0;
  for (std::size_t i = 0; i < v.size(); ++i) {
    std::uint64_t m = 1;
    std::size_t rest = i;
    for (std::size_t k = dims.size(); k-- > 0;) {
      m = f.mul(m, open_diag[k][rest % dims[k]]);
      rest /= dims[k];
    }
    const std::uint64_t mv = f.mul(m, v[i]);
    if (mv == 0) {
      if (w[i] != 0) return 0;
      continue;
    }
    int s = 0;
    if (w[i] == mv) s = 1;
    else if (w[i] == f.neg(mv)) s = -1;
    else return 0;
    if (sign != 0 && s != sign) return 0;
    sign = s;
  }
  return sign;
}

// A family: <[X, O}> (side 0: the odd-k terms of X * O, doubled) or <O * X> (side 1) restricted to the terms whose number
// of pairs has parity `parity` (-1: all). A one-sided family keeps its even-k terms: its odd-k half is half the
// bracket, which is the Ward row for a supercharge, the stationarity row for H and zero on invariant keys for a
// symmetry generator (sum_a T(rho(t_a) v, e_a) = -sum_a T(v, [t_a, e_a]) = 0); its mirror <X * O> has the same even-k
// terms up to sign, so it adds nothing (the old engine's selection rules, docs/ROWS.md).
struct Spec {
  std::string family;
  std::string generator;  // the key of the family's generator X - shift: the operator's name, then " - shift" if any
  int side = 1;
  int parity = -1;
  std::string op;          // the model operator X (the generator's name when empty)
  exact::Rational shift;   // the state's eigenvalue c: the family's generator is X - c (a scalar X only)
  bool square = false;     // X^2 = g_ab X^a * X^b over X's adjoint open index (the gauge Casimir)
  Spec(std::string family_, std::string generator_, int side_, int parity_)
      : family(std::move(family_)), generator(std::move(generator_)), side(side_), parity(parity_) {}
};

// A family whose generator is the operator X minus the state's eigenvalue c (charge M = c, energy eigen E).
Spec shifted(const std::string& family, const std::string& op, const exact::Rational& c) {
  Spec s{family, c.is_zero() ? op : op + " - " + c.str(), 1, 0};
  s.op = op;
  s.shift = c;
  return s;
}

// The value of a state clause's number: a rational literal or a parameter bound by the settings.
exact::Rational clause_value(const model::ExpandedModel& ex, const std::string& text, const std::string& clause) {
  for (const auto& [name, v] : ex.bound)
    if (name == text) return v;
  try {
    return exact::Rational::parse(text);
  } catch (const std::exception&) {
    throw NotImplemented("rows: " + clause + ' ' + text + ": bind it in the settings (a symbolic value needs specialize)");
  }
}

// The eigenvalue of the gauge Casimir C = g_ab G^a G^b (G the model's gauge generator operator, g the trace form) on the
// gauge adjoint, exactly: g_ab [G^a, [G^b, L]] = c L for a component L of a letter whose gauge part is the adjoint
// (step 1's Weyl algebra), which is C on the state L|singlet>.
exact::Rational adjoint_casimir(const model::Model& m, const model::ExpandedModel& ex, const plan::Plan& plan) {
  if (m.gauge_generators.size() != 1) throw NotImplemented("rows: a gauge Casimir needs one gauge generator operator");
  int gauge = -1;
  for (std::size_t k = 0; k < plan.factors.size(); ++k)
    if (plan.factors[k].role == group::Role::gauge) gauge = static_cast<int>(k);
  if (gauge < 0) throw std::runtime_error("rows: a gauge clause without a gauge factor");
  const tensor::RepBasis& basis = tensor::rep_basis(plan.factors[static_cast<std::size_t>(gauge)], group::RepKind::adjoint);
  std::string letter;
  for (const plan::PlanLetter& l : plan.letters)
    for (const group::LetterRep::Part& part : l.rep.parts)
      if (letter.empty() && part.factor == gauge && part.kind == group::RepKind::adjoint) letter = l.name;
  if (letter.empty()) throw NotImplemented("rows: no letter carries the gauge adjoint (the Casimir's eigenvalue)");
  const auto& infos = ex.components.letters();
  std::uint32_t component = 0;
  for (std::size_t k = 0; k < infos.size(); ++k)
    if (infos[k].name == letter) component = ex.components.component(static_cast<int>(k), std::vector<int>(infos[k].dims.size(), 0));
  const algebra::WeylAlgebra W(ex.components);
  const std::vector<algebra::Symbol>& G = ex.op(m.gauge_generators.front()).components;
  const algebra::Symbol L = W.component(component);
  algebra::Symbol acc;
  for (int a = 0; a < basis.metric.rows; ++a)
    for (int b = 0; b < basis.metric.cols; ++b) {
      const exact::QI& g = basis.metric.a[static_cast<std::size_t>(a) * static_cast<std::size_t>(basis.metric.cols) + static_cast<std::size_t>(b)];
      if (!g.is_zero()) acc += exact::ParamPoly(g) * W.graded_commutator(G[static_cast<std::size_t>(a)], W.graded_commutator(G[static_cast<std::size_t>(b)], L));
    }
  if (acc.terms().size() != 1 || !(acc.terms()[0].first == L.terms()[0].first) || !acc.terms()[0].second.is_constant())
    throw std::runtime_error("rows: the gauge Casimir is not a number on the adjoint");
  const exact::QI c = acc.terms()[0].second.constant_term() / L.terms()[0].second.constant_term();
  if (!c.is_real()) throw std::runtime_error("rows: the gauge Casimir's eigenvalue is not real");
  return c.re();
}

// The families the state licenses (docs/DESIGN.md §6.2, docs/MODEL_FORMAT.md §7).
std::vector<Spec> families_of(model::Model& m, const model::ExpandedModel& ex, const plan::Plan& plan, const std::string& state) {
  const model::State* st = nullptr;
  for (const auto& s : m.states)
    if (s.name == state) st = &s;
  if (!st) throw std::runtime_error("rows: no state " + state);
  std::vector<Spec> out;
  out.push_back(Spec{"stationarity", m.hamiltonian, 0, 1});
  for (const auto& [key, raw] : st->clauses) {
    std::string rest = raw;
    while (!rest.empty() && (rest.back() == ' ' || rest.back() == '\t')) rest.pop_back();
    while (!rest.empty() && (rest.front() == ' ' || rest.front() == '\t')) rest.erase(rest.begin());
    if (key == "gauge") {
      if (rest == "singlet") {
        for (const std::string& g : m.gauge_generators) out.push_back(Spec{"gauss", g, 1, 0});
      } else if (rest == "adjoint") {  // <O (C - c)> = 0, C the gauge Casimir (its odd part commutes with invariant O)
        const exact::Rational c = adjoint_casimir(m, ex, plan);
        Spec s{"casimir", "Casimir " + m.gauge_generators.front() + " - " + c.str(), 1, 0};
        s.op = m.gauge_generators.front();
        s.shift = c;
        s.square = true;
        out.push_back(std::move(s));
      } else {
        throw NotImplemented("rows: gauge " + rest + " (singlet and adjoint so far)");
      }
    } else if (key == "support") {
      if (rest == "singlet") {
        for (const std::string& g : m.global_generators) out.push_back(Spec{"global_one_sided", g, 1, 0});
      } else if (rest != "invariant") {
        throw NotImplemented("rows: support " + rest);
      }
    } else if (key == "preserved") {
      std::size_t a = 0;
      while (a <= rest.size()) {
        std::size_t e = rest.find(',', a);
        if (e == std::string::npos) e = rest.size();
        std::string q = rest.substr(a, e - a);
        while (!q.empty() && q.front() == ' ') q.erase(q.begin());
        while (!q.empty() && q.back() == ' ') q.pop_back();
        // a supercharge, or `T Q`: the projection T[a, b] Q[b] of one by a declared two-slot tensor, added to the model as
        // an operator of that name (index names no model can write)
        const std::size_t sp = q.find(' ');
        if (sp != std::string::npos && std::find_if(m.operators.begin(), m.operators.end(), [&](const model::Operator& o) { return o.name == q; }) == m.operators.end()) {
          std::string tn = q.substr(0, sp), qn = q.substr(sp + 1);
          while (!qn.empty() && qn.front() == ' ') qn.erase(qn.begin());
          const model::Tensor* T = nullptr;
          for (const model::Tensor& t : m.tensors)
            if (t.name == tn) T = &t;
          const model::Operator* Q = nullptr;
          for (const model::Operator& o : m.operators)
            if (o.name == qn) Q = &o;
          if (!T || T->slots.size() != 2 || !Q || Q->open.size() != 1 ||
              std::find(m.supercharges.begin(), m.supercharges.end(), qn) == m.supercharges.end())
            throw NotImplemented("rows: preserved " + q + " (a supercharge, or a two-slot tensor and a supercharge)");
          model::Operator p;
          p.name = q;
          p.open = {model::IndexSlot{"#o", T->slots[0].rep}};
          p.parity = Q->parity;
          model::Term term;
          term.coefficient.op = model::Coefficient::Op::number;
          term.coefficient.number = exact::Rational(1);
          model::Factor ft;
          ft.kind = model::Factor::Kind::tensor;
          ft.name = tn;
          ft.indices = {"#o", "#i"};
          model::Factor fq;
          fq.kind = model::Factor::Kind::op;
          fq.name = qn;
          fq.indices = {"#i"};
          term.factors = {ft, fq};
          p.body.terms.push_back(std::move(term));
          m.operators.push_back(std::move(p));
        } else if (sp == std::string::npos &&
                   std::find(m.supercharges.begin(), m.supercharges.end(), q) == m.supercharges.end()) {
          throw NotImplemented("rows: preserved " + q + " (not a supercharge)");
        }
        out.push_back(Spec{"ward", q, 0, 1});
        out.push_back(Spec{"one_sided", q, 1, 0});
        a = e + 1;
      }
    } else if (key == "energy") {
      if (rest == "zero") {
        out.push_back(Spec{"annihilation", m.hamiltonian, 1, 0});
      } else if (rest.rfind("eigen ", 0) == 0) {  // <O (H - E)> = 0: the even part of O * (H - E)
        std::string e = rest.substr(6);
        while (!e.empty() && e.front() == ' ') e.erase(e.begin());
        out.push_back(shifted("eigen", m.hamiltonian, clause_value(ex, e, "energy eigen")));
      } else if (rest != "free") {
        throw NotImplemented("rows: energy " + rest);
      }
    } else if (key == "subgroup") {  // applied through the plan's restrictions (the multiplier spaces and keys)
    } else if (key == "charge") {  // M = c: <O (M - c)> = 0 (the odd part of O * M is <[O, M]> / 2, zero on neutral keys)
      const std::size_t eq = rest.find('=');
      if (eq == std::string::npos) throw std::runtime_error("rows: charge clause without '=': " + rest);
      std::string name = rest.substr(0, eq), value = rest.substr(eq + 1);
      while (!name.empty() && name.back() == ' ') name.pop_back();
      while (!value.empty() && value.front() == ' ') value.erase(value.begin());
      out.push_back(shifted("fixed_charge", name, clause_value(ex, value, "charge " + name + " =")));
    } else {
      throw NotImplemented("rows: state clause " + key + ' ' + rest);
    }
  }
  return out;
}

// Every letter content with weight <= budget and the given fermion parity (counts in plan letter order).
void contents(const plan::Plan& plan, const exact::Rational& budget, int parity, std::size_t L, std::vector<int>& c,
              exact::Rational used, std::vector<std::vector<int>>& out) {
  if (L == plan.letters.size()) {
    int nf = 0;
    for (std::size_t k = 0; k < c.size(); ++k) nf += plan.letters[k].fermion ? c[k] : 0;
    if ((nf & 1) == parity) out.push_back(c);
    return;
  }
  for (int n = 0;; ++n) {
    const exact::Rational w = used + exact::Rational(static_cast<long>(n)) * plan.letters[L].weight;
    if (budget < w) break;
    c[L] = n;
    contents(plan, budget, parity, L + 1, c, w, out);
    if (plan.letters[L].weight.is_zero()) throw std::runtime_error("rows: a letter of weight zero");
  }
  c[L] = 0;
}

// The sectors a block's rows can reach: for every term of X, every set of its letters contracted with letters of the
// multiplier content c (a contracted pair needs a nonzero bracket and a letter of c left to pair with), the content
// c + content(term) - (the contracted letters on both sides). Terms with fewer than `min_pairs` contractions are left
// out (they cancel in a graded commutator). Used before any multiplier is certified: a block that reaches no sector with
// keys gives only zero rows.
bool reaches_keys(const plan::Plan& plan, const Generator& X, const std::vector<std::vector<char>>& paired,
                  const std::vector<int>& c, int min_pairs, int parity, const std::map<std::string, std::size_t>& keyed) {
  for (const CompiledTerm& t : X.terms) {
    const std::size_t n = t.letters.size();
    std::vector<int> base = c;
    for (const LetterUse& u : t.letters) ++base[u.letter];
    // every assignment of each term letter to "uncontracted" or a partner letter type of c
    std::vector<int> choice(n, -1);
    std::vector<int> left = c;
    bool found = false;
    std::function<void(std::size_t, int)> rec = [&](std::size_t i, int pairs) {
      if (found) return;
      if (i == n) {
        if (pairs < min_pairs) return;
        if (parity >= 0 && (pairs & 1) != parity) return;
        std::vector<int> target = base;
        for (std::size_t k = 0; k < n; ++k)
          if (choice[k] >= 0) --target[t.letters[k].letter], --target[choice[k]];
        if (keyed.count(sector_label(plan, target))) found = true;
        return;
      }
      choice[i] = -1;
      rec(i + 1, pairs);
      for (std::size_t L = 0; L < plan.letters.size(); ++L) {
        if (!paired[t.letters[i].letter][L] || left[L] == 0) continue;
        --left[L];
        choice[i] = static_cast<int>(L);
        rec(i + 1, pairs + 1);
        ++left[L];
        choice[i] = -1;
      }
    };
    rec(0, 0);
    if (found) return true;
  }
  return false;
}

// A row's terms evaluated sector by sector: sum of coefficient * values at the sector's points, then coordinates.
std::vector<std::pair<std::int64_t, std::uint64_t>> evaluate_row(const Fp& f, const Sectors& S,
                                                                const std::vector<CompiledTerm>& terms) {
  return plan::evaluate_terms(f, S, terms);
}

// One row: the multiplier (a draw on the generator's augmented plan, its open-letter labels joined to the generator's
// open indices) times the generator as the family asks, evaluated sector by sector. Works modulo any prime: S and X
// must be built over the same field as f.
std::vector<std::pair<std::int64_t, std::uint64_t>> row_of(const Fp& f, const model::Model& m,
                                                         const model::ExpandedModel& ex, const plan::Plan& plan,
                                                         const Sectors& S, const Generator& X, const plan::Plan& aug,
                                                         const plan::SectorLayout& lay, const Spec& spec,
                                                         std::uint64_t multiplier, int grid_a, std::uint64_t grid_seed,
                                                         std::int64_t* terms, int part = -1) {
  // the multiplier's network: a product member of a grid space (plan/factored.h) or a family draw
  std::vector<Tensor> nodes;
  if (grid_a >= 0) plan::draw_product(f, aug, lay, grid_a, grid_seed, multiplier, nodes);
  else plan::draw_member(f, aug, lay, multiplier, nodes);
  // the multiplier O: its letters (graded-symmetric: already a Weyl symbol) and network; its open-letter labels are
  // where X's open indices join
  CompiledTerm A;
  A.coefficient = exact::QI(1);
  std::vector<int> join;
  for (const auto& p : lay.positions) {
    if (p.letter < static_cast<int>(plan.letters.size())) A.letters.push_back(LetterUse{p.letter, p.labels});
    else join.push_back(p.labels[0]);
  }
  A.nodes = std::move(nodes);
  A.next_label = max_label(A) + 1;
  // X's terms past A's labels, its open labels replaced by the join labels
  std::vector<CompiledTerm> B = part < 0 ? X.terms : X.part[part];  // X, or one part of a mixed X
  for (CompiledTerm& t : B) {
    std::map<int, int> to;
    for (std::size_t k = 0; k < t.open.size(); ++k) to[t.open[k] + A.next_label] = join[k];
    auto move = [&](int& l) {
      l += A.next_label;
      const auto r = to.find(l);
      if (r != to.end()) l = r->second;
    };
    for (Tensor& n : t.nodes)
      for (int& l : n.labels) move(l);
    for (LetterUse& u : t.letters)
      for (int& l : u.labels) move(l);
    t.open.clear();
    t.next_label += A.next_label;
  }
  const std::vector<CompiledTerm> a{A};
  std::vector<CompiledTerm> prod;
  if (spec.side == 1) {
    prod = plan::moyal_product(f, m, ex, plan, a, B, false, 0, spec.parity);
  } else {  // [X, O} = 2 (X * O with an odd number of pairs): the even ones cancel (plan/operators.h)
    prod = plan::moyal_product(f, m, ex, plan, B, a, false, 1, 1);
    for (CompiledTerm& t : prod) t.coefficient = t.coefficient * exact::QI(2);
  }
  if (terms) *terms = static_cast<std::int64_t>(prod.size());
  return evaluate_row(f, S, prod);
}

// The target sectors' monomial pivots reduced for grids (plan/factored.h), per (sector, split factor), built once and
// shared by every content's rows and by every prime (a GridPivot does not depend on the prime); an entry keeps the
// pivots it was built for, so a sector read at other pivots (a probe matrix singular modulo some prime) is rebuilt.
struct GridPivots {
  struct Entry {
    std::vector<plan::Monomial> pivots;
    std::shared_ptr<const std::vector<plan::GridPivot>> reduced;
  };
  std::mutex lock;
  std::map<std::pair<std::size_t, int>, Entry> by_sector;
};

std::shared_ptr<const std::vector<plan::GridPivot>> grid_pivots_of(const Sectors& S, std::size_t s, int a, GridPivots& cache) {
  const std::vector<plan::Monomial>& pivots = S.pivots[s]->pivots();
  {
    const std::lock_guard<std::mutex> g(cache.lock);
    const auto it = cache.by_sector.find({s, a});
    if (it != cache.by_sector.end() && it->second.pivots == pivots) return it->second.reduced;
  }
  auto v = std::make_shared<std::vector<plan::GridPivot>>();
  const plan::SectorLayout& lay = S.bases[s]->layout();
  for (const plan::Monomial& q : pivots) v->push_back(plan::grid_pivot(*S.plan, lay, a, q));
  const std::lock_guard<std::mutex> g(cache.lock);
  auto& e = cache.by_sector[{s, a}];
  if (e.pivots != pivots || !e.reduced) e.pivots = pivots, e.reduced = v;
  return e.reduced;
}

// One multiplier content of a grid space (plan/factored.h), ready for its rows: the term shapes of X times a
// placeholder multiplier (one node standing for a member's factor-a part, one for its other part), and the parts the
// members use, drawn on the multiplier's layout.
struct GridJob {
  const Spec* spec = nullptr;
  int a = -1;
  std::vector<std::uint64_t> members;        // product ids
  std::vector<std::size_t> mi, mj;           // per member: its parts' positions in pa, pb
  std::vector<std::vector<Tensor>> pa, pb;   // the parts' nodes (multiplier slot labels; internal labels from lay.next_label)
  std::vector<int> slots_a, slots_b;         // the placeholders' labels: the multiplier layout's slots of each side
  int part_first_internal = 0;               // the parts' internal labels start here
  std::vector<CompiledTerm> terms;           // the Moyal terms with the placeholders among their nodes
  // per member: its values at the probes of every sector its rows reach (sector -> values), accumulated over terms
  std::vector<std::map<std::size_t, std::vector<std::uint64_t>>> acc;
  std::unique_ptr<std::mutex> lock = std::make_unique<std::mutex>();
};

GridJob grid_job(const Fp& f, const model::Model& m, const model::ExpandedModel& ex, const plan::Plan& plan,
                 const Generator& X, const plan::Plan& aug, const plan::SectorLayout& lay, const Spec& spec, int a,
                 std::uint64_t grid_seed, const std::vector<std::uint64_t>& members) {
  GridJob job;
  job.spec = &spec;
  job.a = a;
  job.members = members;
  std::vector<std::uint32_t> I, J;
  for (std::uint64_t id : members) I.push_back(static_cast<std::uint32_t>(id >> 32)), J.push_back(static_cast<std::uint32_t>(id & 0xFFFFFFFFull));
  std::sort(I.begin(), I.end()), I.erase(std::unique(I.begin(), I.end()), I.end());
  std::sort(J.begin(), J.end()), J.erase(std::unique(J.begin(), J.end()), J.end());
  for (std::uint64_t id : members) {
    job.mi.push_back(static_cast<std::size_t>(std::lower_bound(I.begin(), I.end(), static_cast<std::uint32_t>(id >> 32)) - I.begin()));
    job.mj.push_back(static_cast<std::size_t>(std::lower_bound(J.begin(), J.end(), static_cast<std::uint32_t>(id & 0xFFFFFFFFull)) - J.begin()));
  }
  job.part_first_internal = lay.next_label;
  for (std::uint32_t i : I) {
    std::vector<Tensor> nd;
    int label = lay.next_label;
    if (!plan::draw_part(f, aug, lay, a, true, plan::part_seed(grid_seed, true, i), label, nd))
      throw std::logic_error("rows: a certified grid part does not draw");
    job.pa.push_back(std::move(nd));
  }
  for (std::uint32_t j : J) {
    std::vector<Tensor> nd;
    int label = lay.next_label;
    if (!plan::draw_part(f, aug, lay, a, false, plan::part_seed(grid_seed, false, j), label, nd))
      throw std::logic_error("rows: a certified grid part does not draw");
    job.pb.push_back(std::move(nd));
  }
  // the placeholder multiplier: its letters (open letters join X's open indices) and one node per side
  CompiledTerm O;
  O.coefficient = exact::QI(1);
  std::vector<int> join;
  for (const auto& p : lay.positions) {
    if (p.letter < static_cast<int>(plan.letters.size())) O.letters.push_back(LetterUse{p.letter, p.labels});
    else join.push_back(p.labels[0]);
  }
  Tensor PA, PB;
  for (std::size_t fi = 0; fi < lay.slots.size(); ++fi)
    for (const modp::Slot& sl : lay.slots[fi]) {
      const int dim = sl.kind == group::RepKind::charge ? 1 : group::dimension(aug.factors[fi], sl.kind);
      Tensor& t = static_cast<int>(fi) == a ? PA : PB;
      t.labels.push_back(sl.label), t.dims.push_back(dim);
    }
  job.slots_a = PA.labels, job.slots_b = PB.labels;
  O.nodes = {PA, PB};  // data empty: a placeholder (the Moyal product never reads node data)
  O.next_label = lay.next_label;
  // X's terms past the multiplier's labels, its open labels replaced by the join labels (as row_of)
  std::vector<CompiledTerm> B = X.terms;
  for (CompiledTerm& t : B) {
    std::map<int, int> to;
    for (std::size_t k = 0; k < t.open.size(); ++k) to[t.open[k] + O.next_label] = join[k];
    auto move = [&](int& l) {
      l += O.next_label;
      const auto r = to.find(l);
      if (r != to.end()) l = r->second;
    };
    for (Tensor& n : t.nodes)
      for (int& l : n.labels) move(l);
    for (LetterUse& u : t.letters)
      for (int& l : u.labels) move(l);
    t.open.clear();
    t.next_label += O.next_label;
  }
  const std::vector<CompiledTerm> o{O};
  if (spec.side == 1) {
    job.terms = plan::moyal_product(f, m, ex, plan, o, B, false, 0, spec.parity);
  } else {  // [X, O} = 2 (X * O with an odd number of pairs), as row_of
    job.terms = plan::moyal_product(f, m, ex, plan, B, o, false, 1, 1);
    for (CompiledTerm& t : job.terms) t.coefficient = t.coefficient * exact::QI(2);
  }
  job.acc.resize(members.size());
  return job;
}

// TEMP profiling (2026-11-24), MQM_DEBUG_GRID_FILL=1: over every grid term, the part values asked for at the
// pivots' tuples and how many are nonzero (the a side at every tuple, the b side at the tuples paired with a live one)
struct GridFill {
  const bool on = std::getenv("MQM_DEBUG_GRID_FILL") != nullptr;
  std::atomic<std::uint64_t> a_all{0}, a_nz{0}, a_tuples{0}, a_live{0}, b_all{0}, b_nz{0}, b_tuples{0}, b_need{0};
  ~GridFill() {
    if (!on || !a_all.load()) return;
    std::fprintf(stderr, "grid fill: a side %.4g values, %.2f%% nonzero (%.4g tuples, %.1f%% live); b side %.4g values at %.1f%% of %.4g tuples, %.2f%% nonzero\n",
                 static_cast<double>(a_all.load()), 100.0 * static_cast<double>(a_nz.load()) / static_cast<double>(a_all.load()),
                 static_cast<double>(a_tuples.load()), 100.0 * static_cast<double>(a_live.load()) / static_cast<double>(std::max<std::uint64_t>(1, a_tuples.load())),
                 static_cast<double>(b_all.load()), 100.0 * static_cast<double>(b_need.load()) / static_cast<double>(std::max<std::uint64_t>(1, b_tuples.load())),
                 static_cast<double>(b_tuples.load()), 100.0 * static_cast<double>(b_nz.load()) / static_cast<double>(std::max<std::uint64_t>(1, b_all.load())));
  }
};
GridFill g_grid_fill;

// Adds one term of a grid job to its members' values: the term's target sector, its two sides' networks per part,
// valued at the sector's pivot tuples (A C B^T restricted to the members), and at the sector's point probes member by
// member. Thread-safe across terms of one job (the job's lock guards the accumulation).
void grid_term(const Fp& f, const Sectors& S, GridJob& job, const CompiledTerm& t, GridPivots& cache, int lanes) {
  const plan::Plan& plan = *S.plan;
  std::vector<int> counts(plan.letters.size(), 0);
  exact::Rational w(0);
  for (const LetterUse& u : t.letters) ++counts[u.letter], w += plan.letters[u.letter].weight;
  if (S.max_weight < w) throw std::logic_error("rows: a row term beyond the level");
  const auto found = S.index.find(sector_label(plan, counts));
  if (found == S.index.end()) return;  // a sector without keys: its moments vanish
  const std::size_t s = found->second;
  const plan::SectorLayout& lay = S.bases[s]->layout();
  // the term's labels onto the sector's layout, as evaluate_row (with its placement sign)
  std::map<int, int> relabel;
  const bool odd = place_letters(plan, lay, t, relabel);
  int fresh = lay.next_label;
  const auto map_label = [&](int l) {
    const auto r = relabel.find(l);
    if (r != relabel.end()) return r->second;
    relabel[l] = fresh;
    return fresh++;
  };
  // the placeholders' labels mapped; the term's own nodes split by side through their labels' connectivity
  std::vector<int> mapped_a, mapped_b;
  std::vector<Tensor> own;
  for (const Tensor& n : t.nodes) {
    if (!n.data.empty()) {
      Tensor c = n;
      for (int& l : c.labels) l = map_label(l);
      own.push_back(std::move(c));
    } else if (n.labels == job.slots_a) {
      for (int l : n.labels) mapped_a.push_back(map_label(l));
    } else {
      for (int l : n.labels) mapped_b.push_back(map_label(l));
    }
  }
  std::map<int, int> side;  // label -> 0 (side a) or 1
  for (int l : mapped_a) side[l] = 0;
  for (int l : mapped_b) side[l] = 1;
  for (std::size_t fi = 0; fi < lay.slots.size(); ++fi)
    for (const modp::Slot& sl : lay.slots[fi]) side[sl.label] = static_cast<int>(fi) == job.a ? 0 : 1;
  std::vector<int> node_side(own.size(), -1);
  for (bool changed = true; changed;) {  // propagate sides through shared labels
    changed = false;
    for (std::size_t k = 0; k < own.size(); ++k) {
      if (node_side[k] >= 0) continue;
      for (int l : own[k].labels) {
        const auto it = side.find(l);
        if (it == side.end()) continue;
        node_side[k] = it->second;
        for (int l2 : own[k].labels) side[l2] = it->second;
        changed = true;
        break;
      }
    }
  }
  std::uint64_t coef = odd ? f.neg(f.from_qi(t.coefficient)) : f.from_qi(t.coefficient);
  std::vector<Tensor> own_a, own_b, closed;
  for (std::size_t k = 0; k < own.size(); ++k)
    (node_side[k] == 0 ? own_a : node_side[k] == 1 ? own_b : closed).push_back(std::move(own[k]));
  if (!closed.empty()) coef = f.mul(coef, modp::contract_all(f, std::move(closed)));  // a closed scalar factor
  if (!coef) return;
  // a part's nodes on the sector: its slot labels mapped as the placeholder's, its internal labels fresh
  const auto with_part = [&](const std::vector<Tensor>& base, const std::vector<Tensor>& part,
                             const std::vector<int>& slots, const std::vector<int>& mapped, int& next) {
    std::map<int, int> to;
    for (std::size_t k = 0; k < slots.size(); ++k) to[slots[k]] = mapped[k];
    std::vector<Tensor> nodes = base;
    for (Tensor n : part) {
      for (int& l : n.labels) {
        auto r = to.find(l);
        if (r == to.end()) r = to.emplace(l, next++).first;
        l = r->second;
      }
      nodes.push_back(std::move(n));
    }
    return nodes;
  };
  const plan::PivotBasis& pv = *S.pivots[s];
  const std::size_t np = pv.pivots().size(), npt = pv.point_indices().size(), M = job.members.size();
  static const bool timing = std::getenv("MQM_DEBUG_GRID") != nullptr;
  const auto t_start = std::chrono::steady_clock::now();
  auto t_mid = t_start;
  std::vector<std::vector<std::uint64_t>> val(M, std::vector<std::uint64_t>(np + npt, 0));
  if (np) {
    const auto gp = grid_pivots_of(S, s, job.a, cache);
    const std::size_t m = job.pa.size(), n = job.pb.size(), P = lay.positions.size();
    if (std::getenv("MQM_DEBUG_GRID")) {  // profiling: the sizes of a grid term
      std::size_t sa = 0, sb = 0, sp = 0, sr = 0;
      for (const auto& g : *gp) sa += g.a_tuples(), sb += g.b_tuples(), sp += g.pair_c.size(), sr += g.arrangements;
      std::fprintf(stderr, "grid term: sector %s, members %zu, parts %zu x %zu, pivots %zu, tuples a %zu b %zu, pairs %zu, arrangements %zu\n",
                   sector_label(plan, counts).c_str(), job.members.size(), m, n, np, sa, sb, sp, sr);
    }
    // 2026-12-01: MQM_DEBUG_GRID_PHASES=1, per grid term the monomial path's phases (network build, a-side
    // and b-side part values with their evaluation counts, the A C product over pairs, the members' dot products) and
    // a signature of the term's own nodes per side (terms of one job sharing a side could share its part values)
    static const bool phases_on = std::getenv("MQM_DEBUG_GRID_PHASES") != nullptr;
    const auto nodes_sig = [](const std::vector<Tensor>& ns) {
      std::uint64_t h = 1469598103934665603ull;
      const auto mix = [&h](std::uint64_t v) { for (int k = 0; k < 8; ++k) h = (h ^ ((v >> (8 * k)) & 0xff)) * 1099511628211ull; };
      for (const Tensor& t : ns) {
        mix(t.labels.size());
        for (const int l : t.labels) mix(static_cast<std::uint64_t>(static_cast<std::int64_t>(l)));
        for (const auto d : t.dims) mix(static_cast<std::uint64_t>(d));
        for (const std::uint64_t v : t.data) mix(v);
      }
      return h;
    };
    const auto labels_sig = [](const std::vector<int>& ls) {
      std::uint64_t h = 1469598103934665603ull;
      for (const int l : ls) h = (h ^ static_cast<std::uint64_t>(static_cast<std::uint32_t>(l))) * 1099511628211ull;
      return h;
    };
    exact::parallel_for(static_cast<std::size_t>(lanes), lanes, [&](std::size_t lane) {
      using pclock = std::chrono::steady_clock;
      const auto pb0 = pclock::now();
      double ph_build = 0, ph_a = 0, ph_b = 0, ph_x = 0, ph_m = 0;
      std::uint64_t ev_a = 0, ev_b = 0;
      std::vector<std::unique_ptr<plan::MonomialNetwork>> na, nb;
      for (const auto& part : job.pa) {
        int next = fresh;
        na.push_back(std::make_unique<plan::MonomialNetwork>(f, plan, lay, with_part(own_a, part, job.slots_a, mapped_a, next),
                                                             std::size_t{1} << 24, true));
      }
      for (const auto& part : job.pb) {
        int next = fresh;
        nb.push_back(std::make_unique<plan::MonomialNetwork>(f, plan, lay, with_part(own_b, part, job.slots_b, mapped_b, next),
                                                             std::size_t{1} << 24, true));
      }
      using u128 = unsigned __int128;
      std::vector<std::uint64_t> Av, Bv;
      std::vector<u128> Xa;
      std::vector<int> comp(P);
      if (phases_on) ph_build = std::chrono::duration<double>(pclock::now() - pb0).count();
      for (std::size_t q = lane; q < np; q += static_cast<std::size_t>(lanes)) {
        const plan::GridPivot& g = (*gp)[q];
        const std::size_t ta = g.a_tuples(), tb = g.b_tuples();
        const auto pq0 = phases_on ? pclock::now() : pclock::time_point{};
        Av.assign(m * ta, 0), Bv.assign(n * tb, 0);
        // the a-side first; then the b-side only at tuples paired with a live a-tuple, and the product only over live
        // pairs (measured SU(3) L8: 70% of a-tuples are zero for every part, 90% of pairs dead; valuations -33%)
        std::vector<char> live_a(ta, 0), need_b(tb, 0);
        plan::grid_part_values(g, true, na, Av);
        const auto pq1 = phases_on ? pclock::now() : pclock::time_point{};
        if (phases_on) ph_a += std::chrono::duration<double>(pq1 - pq0).count(), ev_a += m * ta;
        for (std::size_t i = 0; i < m; ++i)
          for (std::size_t u = 0; u < ta; ++u) live_a[u] |= Av[i * ta + u] != 0;
        if (g_grid_fill.on) {  // TEMP (su2, 2026-11-24): how full the part values are
          std::uint64_t nz = 0, lv = 0;
          for (const std::uint64_t v : Av) nz += v != 0;
          for (const char x : live_a) lv += x != 0;
          g_grid_fill.a_all += m * ta, g_grid_fill.a_nz += nz, g_grid_fill.a_tuples += ta, g_grid_fill.a_live += lv;
        }
        for (std::size_t e = 0; e < g.pair_c.size(); ++e)
          if (live_a[g.pair_a[e]]) need_b[g.pair_b[e]] = 1;
        plan::grid_part_values(g, false, nb, Bv, &need_b);
        const auto pq2 = phases_on ? pclock::now() : pclock::time_point{};
        if (phases_on) {
          ph_b += std::chrono::duration<double>(pq2 - pq1).count();
          for (const char x : need_b) ev_b += x ? n : 0;
        }
        for (std::size_t u = 0; u < tb; ++u)  // (by classes a part is valued at every tuple: as before only the paired ones count)
          if (!need_b[u])
            for (std::size_t j = 0; j < n; ++j) Bv[j * tb + u] = 0;
        if (g_grid_fill.on) {
          std::uint64_t nz = 0, nd = 0;
          for (const std::uint64_t v : Bv) nz += v != 0;
          for (const char x : need_b) nd += x != 0;
          g_grid_fill.b_all += n * nd, g_grid_fill.b_nz += nz, g_grid_fill.b_tuples += tb, g_grid_fill.b_need += nd;
        }
        // X = A C (m x tb) over the live pairs, then each member's value X[i] . B[j]
        Xa.assign(m * tb, 0);
        for (std::size_t e = 0; e < g.pair_c.size(); ++e) {
          if (!live_a[g.pair_a[e]]) continue;
          const std::uint64_t w = f.from_int(g.pair_c[e]);
          for (std::size_t i = 0; i < m; ++i) {
            const std::uint64_t v = Av[i * ta + g.pair_a[e]];
            if (v) Xa[i * tb + g.pair_b[e]] += static_cast<u128>(v) * w;
          }
        }
        const auto pq3 = phases_on ? pclock::now() : pclock::time_point{};
        if (phases_on) ph_x += std::chrono::duration<double>(pq3 - pq2).count();
        std::vector<std::uint64_t> Xr(m * tb);
        for (std::size_t k = 0; k < Xr.size(); ++k) Xr[k] = static_cast<std::uint64_t>(Xa[k] % f.p);
        for (std::size_t k = 0; k < M; ++k) {
          const std::uint64_t* x = Xr.data() + job.mi[k] * tb;
          const std::uint64_t* b = Bv.data() + job.mj[k] * tb;
          u128 acc = 0;
          for (std::size_t e = 0; e < tb; ++e) acc += static_cast<u128>(x[e]) * b[e];
          val[k][q] = f.mul(coef, static_cast<std::uint64_t>(acc % f.p));
        }
        if (phases_on) ph_m += std::chrono::duration<double>(pclock::now() - pq3).count();
      }
      if (phases_on)
        std::fprintf(stderr, "grid phases: sector %s members %zu parts %zu x %zu pivots %zu sig a %016llx b %016llx: build %.3f s, "
                     "a-values %.3f s (%llu), b-values %.3f s (%llu), pairs %.3f s, members %.3f s; full a %016llx b %016llx coef %llu\n",
                     sector_label(plan, counts).c_str(), M, m, n, np, static_cast<unsigned long long>(nodes_sig(own_a)),
                     static_cast<unsigned long long>(nodes_sig(own_b)), ph_build, ph_a, static_cast<unsigned long long>(ev_a),
                     ph_b, static_cast<unsigned long long>(ev_b), ph_x, ph_m,
                     static_cast<unsigned long long>(nodes_sig(own_a) ^ (0x9e3779b97f4a7c15ull * labels_sig(mapped_a))),
                     static_cast<unsigned long long>(nodes_sig(own_b) ^ (0x9e3779b97f4a7c15ull * labels_sig(mapped_b))),
                     static_cast<unsigned long long>(coef));
    });
  }
  t_mid = std::chrono::steady_clock::now();
  if (npt) {  // the sector's point probes: each member's whole term network
    // member by member on this thread and whatever workers are idle (a term is one unit of the callers' loops: measured
    // SU(2) L15 exact rounds, 2026-11-24, the last terms' members at point-read sectors ran on about 5 of 64 threads,
    // the others idle with no loop to join). Each member its own networks and its own row of val.
    // MQM_GRID_POINTS_SERIAL=1: on `lanes` threads, as before.
    static const bool points_serial = std::getenv("MQM_GRID_POINTS_SERIAL") != nullptr;
    exact::parallel_for(M, points_serial ? lanes : 1 << 12, [&](std::size_t k) {
      int next = fresh;
      std::vector<Tensor> nodes = with_part(own_a, job.pa[job.mi[k]], job.slots_a, mapped_a, next);
      const std::vector<Tensor> b = with_part(own_b, job.pb[job.mj[k]], job.slots_b, mapped_b, next);
      nodes.insert(nodes.end(), b.begin(), b.end());
      const std::vector<std::uint64_t> v = pv.point_values(lay, nodes);
      for (std::size_t p = 0; p < npt; ++p) val[k][np + p] = f.mul(coef, v[p]);
    });
  }
  if (timing)
    std::fprintf(stderr, "grid time: sector %s pivots %zu points %zu members %zu: monomials %.6f s, points %.6f s\n",
                 sector_label(plan, counts).c_str(), np, npt, M,
                 std::chrono::duration<double>(t_mid - t_start).count(),
                 std::chrono::duration<double>(std::chrono::steady_clock::now() - t_mid).count());
  const std::lock_guard<std::mutex> g(*job.lock);
  for (std::size_t k = 0; k < M; ++k) {
    auto& a = job.acc[k][s];
    if (a.empty()) a.assign(np + npt, 0);
    for (std::size_t q = 0; q < np + npt; ++q) a[q] = f.add(a[q], val[k][q]);
  }
}

// ---------------------------------------------------------------------------------------------------------------------
// 2026-12-01: a grid job's terms evaluated by target sector and pivot block (engine n8; MQM_GRID_TERMS=1:
// one term a unit, as grid_term above). A job's terms that reach one sector form a group. A term is coef * A C B^T at
// each pivot, A the values of its a-side network (its own a-side nodes, the multiplier's a-part on the placeholder's
// mapped labels) and B those of its b-side; terms whose a-side (own nodes, mapped labels, first free label) is the same
// share A, likewise B. So per pivot: each distinct a-side valued once, each distinct b-side once, X_alpha = A_alpha C, and
// a member's value sum over (alpha, beta) of K_alpha_beta X_alpha[i] . B_beta[j], K the terms' coefficients summed per
// pair of sides. All of it modulo p, so the accumulated values are those of grid_term exactly. A unit of work is a block
// of a group's pivots (the group's point probes are one more unit), so one large job spreads over every thread.

// a term's two sides on its target sector (grid_term's set-up)
struct TermSides {
  bool live = false;
  std::size_t s = 0;
  std::vector<Tensor> own_a, own_b;
  std::vector<int> mapped_a, mapped_b;
  int fresh = 0;
  std::uint64_t coef = 0;
};

TermSides term_sides(const Fp& f, const Sectors& S, const GridJob& job, const CompiledTerm& t) {
  TermSides out;
  const plan::Plan& plan = *S.plan;
  std::vector<int> counts(plan.letters.size(), 0);
  exact::Rational w(0);
  for (const LetterUse& u : t.letters) ++counts[u.letter], w += plan.letters[u.letter].weight;
  if (S.max_weight < w) throw std::logic_error("rows: a row term beyond the level");
  const auto found = S.index.find(sector_label(plan, counts));
  if (found == S.index.end()) return out;  // a sector without keys: its moments vanish
  const std::size_t s = found->second;
  const plan::SectorLayout& lay = S.bases[s]->layout();
  std::map<int, int> relabel;
  const bool odd = place_letters(plan, lay, t, relabel);
  int fresh = lay.next_label;
  const auto map_label = [&](int l) {
    const auto r = relabel.find(l);
    if (r != relabel.end()) return r->second;
    relabel[l] = fresh;
    return fresh++;
  };
  std::vector<Tensor> own;
  for (const Tensor& n : t.nodes) {
    if (!n.data.empty()) {
      Tensor c = n;
      for (int& l : c.labels) l = map_label(l);
      own.push_back(std::move(c));
    } else if (n.labels == job.slots_a) {
      for (int l : n.labels) out.mapped_a.push_back(map_label(l));
    } else {
      for (int l : n.labels) out.mapped_b.push_back(map_label(l));
    }
  }
  std::map<int, int> side;
  for (int l : out.mapped_a) side[l] = 0;
  for (int l : out.mapped_b) side[l] = 1;
  for (std::size_t fi = 0; fi < lay.slots.size(); ++fi)
    for (const modp::Slot& sl : lay.slots[fi]) side[sl.label] = static_cast<int>(fi) == job.a ? 0 : 1;
  std::vector<int> node_side(own.size(), -1);
  for (bool changed = true; changed;) {
    changed = false;
    for (std::size_t k = 0; k < own.size(); ++k) {
      if (node_side[k] >= 0) continue;
      for (int l : own[k].labels) {
        const auto it = side.find(l);
        if (it == side.end()) continue;
        node_side[k] = it->second;
        for (int l2 : own[k].labels) side[l2] = it->second;
        changed = true;
        break;
      }
    }
  }
  std::uint64_t coef = odd ? f.neg(f.from_qi(t.coefficient)) : f.from_qi(t.coefficient);
  std::vector<Tensor> closed;
  for (std::size_t k = 0; k < own.size(); ++k)
    (node_side[k] == 0 ? out.own_a : node_side[k] == 1 ? out.own_b : closed).push_back(std::move(own[k]));
  if (!closed.empty()) coef = f.mul(coef, modp::contract_all(f, std::move(closed)));
  if (!coef) return out;
  out.live = true, out.s = s, out.fresh = fresh, out.coef = coef;
  return out;
}

// a part's nodes on the sector: its slot labels mapped as the placeholder's, its internal labels fresh (grid_term)
std::vector<Tensor> with_part(const std::vector<Tensor>& base, const std::vector<Tensor>& part, const std::vector<int>& slots,
                              const std::vector<int>& mapped, int& next) {
  std::map<int, int> to;
  for (std::size_t k = 0; k < slots.size(); ++k) to[slots[k]] = mapped[k];
  std::vector<Tensor> nodes = base;
  for (Tensor n : part) {
    for (int& l : n.labels) {
      auto r = to.find(l);
      if (r == to.end()) r = to.emplace(l, next++).first;
      l = r->second;
    }
    nodes.push_back(std::move(n));
  }
  return nodes;
}

std::string side_key(const std::vector<Tensor>& own, const std::vector<int>& mapped, int fresh) {
  std::string k;
  const auto put = [&k](std::uint64_t v) { k.append(reinterpret_cast<const char*>(&v), sizeof v); };
  put(static_cast<std::uint64_t>(fresh));
  put(mapped.size());
  for (const int l : mapped) put(static_cast<std::uint64_t>(static_cast<std::int64_t>(l)));
  put(own.size());
  for (const Tensor& t : own) {
    put(t.labels.size());
    for (const int l : t.labels) put(static_cast<std::uint64_t>(static_cast<std::int64_t>(l)));
    for (const auto d : t.dims) put(static_cast<std::uint64_t>(d));
    put(t.data.size());
    for (const std::uint64_t v : t.data) put(v);
  }
  return k;
}

struct GridGroup {
  struct Side {
    std::vector<Tensor> own;
    std::vector<int> mapped;
    int fresh = 0;
  };
  std::size_t s = 0;
  std::size_t terms = 0;
  std::vector<Side> as, bs;
  std::vector<std::vector<std::uint64_t>> K;               // [alpha][beta]
  std::vector<std::pair<std::size_t, std::size_t>> pairs;  // K != 0
  std::size_t np = 0, npt = 0;
  // MQM_DEBUG_GRID_PHASES: the group's work summed over its units (ns), printed by its last unit
  std::atomic<std::uint64_t> ns_build{0}, ns_a{0}, ns_b{0}, ns_x{0}, ns_m{0}, ns_pts{0}, ev_a{0}, ev_b{0};
  std::atomic<std::size_t> units_left{0};
};

struct GridUnit {
  GridGroup* g = nullptr;
  std::size_t q0 = 0, q1 = 0;  // pivots [q0, q1); q0 == q1: the point probes
  double est = 0;
};

// the job's groups (into `groups`, which keeps them) and their units; every member's accumulator for every group sector
// allocated here (the units write disjoint entries of them, without a lock)
std::vector<GridUnit> plan_groups(const Fp& f, const Sectors& S, GridJob& job, GridPivots& cache,
                                  std::vector<std::unique_ptr<GridGroup>>& groups) {
  std::map<std::size_t, std::size_t> by_sector;
  std::vector<std::map<std::string, std::size_t>> akeys, bkeys;
  for (const CompiledTerm& t : job.terms) {
    TermSides ts = term_sides(f, S, job, t);
    if (!ts.live) continue;
    auto it = by_sector.find(ts.s);
    if (it == by_sector.end()) {
      it = by_sector.emplace(ts.s, groups.size()).first;
      groups.push_back(std::make_unique<GridGroup>());
      groups.back()->s = ts.s;
      akeys.emplace_back(), bkeys.emplace_back();
    }
    const std::size_t gi = it->second;
    GridGroup& g = *groups[gi];
    const auto side_of = [](std::map<std::string, std::size_t>& keys, std::vector<GridGroup::Side>& sides, std::vector<Tensor>& own,
                            std::vector<int>& mapped, int fresh) {
      const std::string k = side_key(own, mapped, fresh);
      const auto f2 = keys.find(k);
      if (f2 != keys.end()) return f2->second;
      keys.emplace(k, sides.size());
      sides.push_back(GridGroup::Side{std::move(own), std::move(mapped), fresh});
      return sides.size() - 1;
    };
    const std::size_t al = side_of(akeys[gi], g.as, ts.own_a, ts.mapped_a, ts.fresh);
    const std::size_t be = side_of(bkeys[gi], g.bs, ts.own_b, ts.mapped_b, ts.fresh);
    if (g.K.size() < g.as.size()) g.K.resize(g.as.size());
    for (auto& row : g.K) row.resize(g.bs.size(), 0);
    g.K[al][be] = f.add(g.K[al][be], ts.coef);
    ++g.terms;
  }
  std::vector<GridUnit> units;
  const std::size_t M = job.members.size(), m = job.pa.size(), n = job.pb.size();
  for (auto& gp_ : groups) {
    GridGroup& g = *gp_;
    for (std::size_t al = 0; al < g.as.size(); ++al)
      for (std::size_t be = 0; be < g.bs.size(); ++be)
        if (g.K[al][be]) g.pairs.emplace_back(al, be);
    const plan::PivotBasis& pv = *S.pivots[g.s];
    g.np = pv.pivots().size(), g.npt = pv.point_indices().size();
    if (g.pairs.empty() || (!g.np && !g.npt)) continue;
    for (std::size_t k = 0; k < M; ++k) {
      auto& a = job.acc[k][g.s];
      if (a.empty()) a.assign(g.np + g.npt, 0);
    }
    std::size_t made = 0;
    if (g.np) {
      const auto gp = grid_pivots_of(S, g.s, job.a, cache);
      std::vector<double> cost(g.np);
      double total = 0;
      for (std::size_t q = 0; q < g.np; ++q)
        total += cost[q] = static_cast<double>((*gp)[q].a_tuples() * m * g.as.size() + (*gp)[q].b_tuples() * n * g.bs.size() +
                                               (*gp)[q].pair_c.size() * m) + 1.0;
      // blocks of about equal cost, at most 64, of at least one pivot (each block builds the group's networks once)
      const std::size_t nb = std::min<std::size_t>(64, g.np);
      const double per = total / static_cast<double>(nb);
      std::size_t q0 = 0;
      double acc = 0;
      for (std::size_t q = 0; q < g.np; ++q) {
        acc += cost[q];
        if (acc >= per || q + 1 == g.np) {
          units.push_back(GridUnit{&g, q0, q + 1, acc});
          ++made, q0 = q + 1, acc = 0;
        }
      }
    }
    if (g.npt) units.push_back(GridUnit{&g, 0, 0, 2000.0 * static_cast<double>(M * g.pairs.size() * g.npt)}), ++made;
    g.units_left.store(made);
  }
  return units;
}

void run_unit(const Fp& f, const Sectors& S, GridJob& job, const GridUnit& u, GridPivots& cache) {
  // unreduced 128-bit sums of products below p^2 (as grid_term): a prime below 2^31 (the rows' primes, make_field())
  if (f.wide()) throw std::logic_error("rows: grid units need a prime below 2^31");
  GridGroup& g = *u.g;
  const plan::Plan& plan = *S.plan;
  const plan::SectorLayout& lay = S.bases[g.s]->layout();
  const plan::PivotBasis& pv = *S.pivots[g.s];
  const std::size_t M = job.members.size(), m = job.pa.size(), n = job.pb.size();
  static const bool phases_on = std::getenv("MQM_DEBUG_GRID_PHASES") != nullptr;
  const auto sector_name = [&] {
    std::vector<int> c(plan.letters.size(), 0);
    for (const auto& p : lay.positions) ++c[static_cast<std::size_t>(p.letter)];
    return sector_label(plan, c);
  };
  using pclock = std::chrono::steady_clock;
  const auto ns = [](pclock::time_point a, pclock::time_point b) {
    return static_cast<std::uint64_t>(std::chrono::duration_cast<std::chrono::nanoseconds>(b - a).count());
  };
  if (u.q0 == u.q1) {  // the point probes: each member's whole network per pair of sides
    const auto t0 = pclock::now();
    exact::parallel_for(M, 1 << 12, [&](std::size_t k) {
      std::vector<std::uint64_t>& acc = job.acc[k].find(g.s)->second;
      for (const auto& [al, be] : g.pairs) {
        if (g.as[al].fresh != g.bs[be].fresh) throw std::logic_error("rows: a pair of sides from different terms");
        int next = g.as[al].fresh;
        std::vector<Tensor> nodes = with_part(g.as[al].own, job.pa[job.mi[k]], job.slots_a, g.as[al].mapped, next);
        const std::vector<Tensor> b = with_part(g.bs[be].own, job.pb[job.mj[k]], job.slots_b, g.bs[be].mapped, next);
        nodes.insert(nodes.end(), b.begin(), b.end());
        const std::vector<std::uint64_t> v = pv.point_values(lay, nodes);
        for (std::size_t p = 0; p < g.npt; ++p) acc[g.np + p] = f.add(acc[g.np + p], f.mul(g.K[al][be], v[p]));
      }
    });
    if (phases_on) g.ns_pts += ns(t0, pclock::now());
  } else {
    const auto tb0 = pclock::now();
    const auto gp = grid_pivots_of(S, g.s, job.a, cache);
    const std::size_t NA = g.as.size(), NB = g.bs.size();
    // MQM_DENSE_LIMIT / MQM_MEMO_CAP (n9): the networks' up-front piece size and lazy-piece memo (speed only)
    static const std::size_t dense_limit = std::getenv("MQM_DENSE_LIMIT") ? std::stoull(std::getenv("MQM_DENSE_LIMIT")) : 4096;
    static const std::size_t memo_cap = std::getenv("MQM_MEMO_CAP") ? std::stoull(std::getenv("MQM_MEMO_CAP")) : std::size_t{1} << 14;
    std::vector<std::vector<std::unique_ptr<plan::MonomialNetwork>>> na(NA), nb(NB);
    for (std::size_t al = 0; al < NA; ++al)
      for (const auto& part : job.pa) {
        int next = g.as[al].fresh;
        na[al].push_back(std::make_unique<plan::MonomialNetwork>(
            f, plan, lay, with_part(g.as[al].own, part, job.slots_a, g.as[al].mapped, next), std::size_t{1} << 24, true,
            dense_limit));
        na[al].back()->set_memo_cap(memo_cap);
      }
    for (std::size_t be = 0; be < NB; ++be)
      for (const auto& part : job.pb) {
        int next = g.bs[be].fresh;
        nb[be].push_back(std::make_unique<plan::MonomialNetwork>(
            f, plan, lay, with_part(g.bs[be].own, part, job.slots_b, g.bs[be].mapped, next), std::size_t{1} << 24, true,
            dense_limit));
        nb[be].back()->set_memo_cap(memo_cap);
      }
    // MQM_GRID_WALK=E (n14): networks with a piece of more than E entries evaluated entry by entry are read
    // by the node walk (MonomialNetwork::enable_walk: the joins shared by arrangements with a common prefix)
    // (n15) by the state walk (enable_states: internal labels summed out early, states of at most MQM_GRID_WALK_STATES
    // sums, default 4096); a network whose states would be larger keeps the pieces' walk (MQM_GRID_WALK_PLAIN=1: the
    // plain node walk instead)
    static const double walk_over = std::getenv("MQM_GRID_WALK") ? std::atof(std::getenv("MQM_GRID_WALK")) : -1.0;
    static const std::size_t walk_states = std::getenv("MQM_GRID_WALK_STATES") ? std::stoull(std::getenv("MQM_GRID_WALK_STATES")) : 4096;
    // MQM_GRID_WALK_SIDES=a|b|ab (default ab): the sides whose networks may take the state walk (n17)
    static const std::string walk_sides = std::getenv("MQM_GRID_WALK_SIDES") ? std::getenv("MQM_GRID_WALK_SIDES") : "ab";
    if (walk_over >= 0) {
      for (int side = 0; side < 2; ++side) {
        if (walk_sides.find(side == 0 ? 'a' : 'b') == std::string::npos) continue;
        for (auto& v : side == 0 ? na : nb)
          for (auto& nw : v)
            if (static_cast<double>(nw->max_lazy_entries()) > walk_over) nw->enable_states(lay, walk_states);
      }
    }
    static const bool pieces_on = std::getenv("MQM_DEBUG_PIECES") != nullptr;
    if (pieces_on && u.q0 == 0) {  // the first block of a group: the pieces of every side's first part
      std::string d;
      const auto show = [&d](const char* side, std::size_t k, const plan::MonomialNetwork& nw) {
        d += std::string(" ") + side + std::to_string(k) + "[";
        bool first = true;
        for (const auto& [e, dense] : nw.piece_sizes()) d += (first ? "" : " ") + std::to_string(e) + (dense ? "d" : "L"), first = false;
        d += nw.has_states() ? "]S" : "]";
      };
      for (std::size_t al = 0; al < NA; ++al) if (!na[al].empty()) show("a", al, *na[al][0]);
      for (std::size_t be = 0; be < NB; ++be) if (!nb[be].empty()) show("b", be, *nb[be][0]);
      std::fprintf(stderr, "grid pieces: sector %s members %zu parts %zu x %zu sides %zu x %zu:%s\n",
                   sector_name().c_str(), M, m, n, NA, NB, d.c_str());
      // MQM_DEBUG_PIECES=2: the nodes and join steps of the first network of each side with a lazy piece past 10^6 entries
      if (std::string(std::getenv("MQM_DEBUG_PIECES")) == "2") {
        const auto big = [](const plan::MonomialNetwork& nw) {
          for (const auto& [e, dense] : nw.piece_sizes())
            if (!dense && e > 1000000) return true;
          return false;
        };
        std::string out;
        if (NA && !na[0].empty() && big(*na[0][0])) out += " a-side 0:\n" + na[0][0]->describe_pieces();
        if (NB && !nb[0].empty() && big(*nb[0][0])) out += " b-side 0:\n" + nb[0][0]->describe_pieces();
        if (!out.empty()) std::fprintf(stderr, "grid network: sector %s members %zu\n%s", sector_name().c_str(), M, out.c_str());
      }
    }
    // the pairs by beta (Y_beta = sum over alpha K X_alpha) or by alpha (sum over beta K B_beta), whichever side is smaller
    const bool by_beta = NB <= NA;
    std::vector<std::vector<std::size_t>> partners(by_beta ? NB : NA);
    for (const auto& [al, be] : g.pairs) partners[by_beta ? be : al].push_back(by_beta ? al : be);
    std::uint64_t t_a = 0, t_b = 0, t_x = 0, t_m = 0, e_a = 0, e_b = 0;
    const std::uint64_t t_build = ns(tb0, pclock::now());
    using u128 = unsigned __int128;
    std::vector<std::vector<std::uint64_t>> Av(NA), Bv(NB), Xr(NA);
    std::vector<std::vector<char>> live(NA), need(NB);
    std::vector<u128> Xa, Ya;
    std::vector<std::uint64_t> Yr, total(M);
    for (std::size_t q = u.q0; q < u.q1; ++q) {
      const plan::GridPivot& gq = (*gp)[q];
      const std::size_t ta = gq.a_tuples(), tb = gq.b_tuples();
      const auto p0 = pclock::now();
      for (std::size_t al = 0; al < NA; ++al) {
        plan::grid_part_values(gq, true, na[al], Av[al]);
        live[al].assign(ta, 0);
        for (std::size_t i = 0; i < m; ++i)
          for (std::size_t x = 0; x < ta; ++x) live[al][x] |= Av[al][i * ta + x] != 0;
      }
      const auto p1 = pclock::now();
      for (std::size_t be = 0; be < NB; ++be) need[be].assign(tb, 0);
      for (const auto& [al, be] : g.pairs)
        for (std::size_t e = 0; e < gq.pair_c.size(); ++e)
          if (live[al][gq.pair_a[e]]) need[be][gq.pair_b[e]] = 1;
      for (std::size_t be = 0; be < NB; ++be) {
        plan::grid_part_values(gq, false, nb[be], Bv[be], &need[be]);
        if (phases_on)
          for (const char x : need[be]) e_b += x ? n : 0;
      }
      const auto p2 = pclock::now();
      // X_alpha = A_alpha C (m x tb) over the live pairs
      for (std::size_t al = 0; al < NA; ++al) {
        Xa.assign(m * tb, 0);
        for (std::size_t e = 0; e < gq.pair_c.size(); ++e) {
          if (!live[al][gq.pair_a[e]]) continue;
          const std::uint64_t w = f.from_int(gq.pair_c[e]);
          for (std::size_t i = 0; i < m; ++i) {
            const std::uint64_t v = Av[al][i * ta + gq.pair_a[e]];
            if (v) Xa[i * tb + gq.pair_b[e]] += static_cast<u128>(v) * w;
          }
        }
        Xr[al].resize(m * tb);
        for (std::size_t k = 0; k < Xa.size(); ++k) Xr[al][k] = static_cast<std::uint64_t>(Xa[k] % f.p);
      }
      const auto p3 = pclock::now();
      std::fill(total.begin(), total.end(), 0);
      for (std::size_t c = 0; c < partners.size(); ++c) {
        if (partners[c].empty()) continue;
        // Y = sum over the partners of K times their values: X side (by beta) or B side (by alpha)
        const std::size_t rows_y = by_beta ? m : n;
        Ya.assign(rows_y * tb, 0);
        for (const std::size_t o : partners[c]) {
          const std::uint64_t K = by_beta ? g.K[o][c] : g.K[c][o];
          const std::vector<std::uint64_t>& src = by_beta ? Xr[o] : Bv[o];
          for (std::size_t k = 0; k < rows_y * tb; ++k)
            if (src[k]) Ya[k] += static_cast<u128>(src[k]) * K;
        }
        Yr.resize(rows_y * tb);
        for (std::size_t k = 0; k < Ya.size(); ++k) Yr[k] = static_cast<std::uint64_t>(Ya[k] % f.p);
        const std::vector<std::uint64_t>& other = by_beta ? Bv[c] : Xr[c];
        for (std::size_t k = 0; k < M; ++k) {
          const std::uint64_t* x = by_beta ? Yr.data() + job.mi[k] * tb : other.data() + job.mi[k] * tb;
          const std::uint64_t* b = by_beta ? other.data() + job.mj[k] * tb : Yr.data() + job.mj[k] * tb;
          u128 acc = 0;
          for (std::size_t e = 0; e < tb; ++e) acc += static_cast<u128>(x[e]) * b[e];
          total[k] = f.add(total[k], static_cast<std::uint64_t>(acc % f.p));
        }
      }
      for (std::size_t k = 0; k < M; ++k) {
        std::uint64_t& a = job.acc[k].find(g.s)->second[q];
        a = f.add(a, total[k]);
      }
      if (phases_on) {
        const auto p4 = pclock::now();
        t_a += ns(p0, p1), t_b += ns(p1, p2), t_x += ns(p2, p3), t_m += ns(p3, p4), e_a += m * ta * NA;
      }
    }
    if (phases_on) g.ns_build += t_build, g.ns_a += t_a, g.ns_b += t_b, g.ns_x += t_x, g.ns_m += t_m, g.ev_a += e_a, g.ev_b += e_b;
  }
  if (g.units_left.fetch_sub(1) == 1 && phases_on)
    std::fprintf(stderr, "grid group: sector %s members %zu parts %zu x %zu pivots %zu points %zu terms %zu sides a %zu b %zu pairs %zu: "
                 "build %.3f s, a-values %.3f s (%llu), b-values %.3f s (%llu), pairs %.3f s, members %.3f s, points %.3f s\n",
                 sector_name().c_str(),
                 M, m, n, g.np, g.npt, g.terms, g.as.size(), g.bs.size(), g.pairs.size(), g.ns_build.load() * 1e-9,
                 g.ns_a.load() * 1e-9, static_cast<unsigned long long>(g.ev_a.load()), g.ns_b.load() * 1e-9,
                 static_cast<unsigned long long>(g.ev_b.load()), g.ns_x.load() * 1e-9, g.ns_m.load() * 1e-9, g.ns_pts.load() * 1e-9);
}

// A grid job's rows from its accumulated values: per sector the coordinates on its keys (then onto the reduced keys).
std::vector<std::pair<std::int64_t, std::uint64_t>> grid_row(const Fp& f, const Sectors& S, const GridJob& job, std::size_t k) {
  std::vector<std::pair<std::int64_t, std::uint64_t>> row;
  for (const auto& [s, v] : job.acc[k]) {
    std::vector<std::uint64_t> c = sector_coords(f, S, s, v);
    if (!S.reduce[s].empty()) {
      const auto& U = S.reduce[s];
      std::vector<std::uint64_t> red(static_cast<std::size_t>(S.reduced[s]), 0);
      for (std::size_t r = 0; r < U.size(); ++r)
        for (std::size_t j = 0; j < red.size(); ++j)
          if (U[r][j] && c[r]) red[j] = f.add(red[j], f.mul(U[r][j], c[r]));
      c = std::move(red);
    }
    for (std::size_t j = 0; j < c.size(); ++j)
      if (c[j]) row.emplace_back(S.offset[s] + static_cast<std::int64_t>(j), c[j]);
  }
  return row;
}

// Everything modulo one prime that rows need: the sectors read through pivots and the generators' symbols.
struct Context {
  std::int64_t contexts_cached = 0;  // sectors whose pivots came from the per-item cache (first pass)
  Fp f;
  Sectors S;
  std::map<std::string, Generator> gens;
};

Context make_context(const Fp& f, const plan::Plan& plan, const plan::KeysRecord& keys, const model::Model& m,
                     const model::ExpandedModel& ex, const std::vector<Spec>& specs, std::uint64_t seed,
                     bool keys_field, int threads, const Context* reference = nullptr, const std::string& cache_dir = {}) {
  Context c;
  c.f = f;
  c.S.plan = &plan;
  c.S.max_weight = plan.max_key_weight;
  const std::vector<plan::SymmetryAction> actions = plan::nonscalar_actions(m, ex, plan);
  const std::size_t n = keys.sectors.size();
  c.S.bases.resize(n);
  c.S.pivots.resize(n);
  c.S.reduce.resize(n);
  c.S.reduced.assign(n, 0);
  c.S.dual.assign(n, 0);
  c.S.twist.resize(n);
  const std::vector<std::vector<int>> phases = plan::component_phases(plan);
  // the per-item cache (first pass only): each sector's chosen pivots and points, keyed by the plan without its level and
  // the sector's keys -- the search that found them is skipped, the basis rebuilt from them (as from the keys' pivots)
  std::string ctx_ident;
  if (!cache_dir.empty() && !reference && keys_field) {
    const std::vector<std::byte> pp = plan::encode(plan);
    ctx_ident = plan.model_name + '|' + plan.state + '|' + (plan.mode == plan::SymmetryMode::old ? "old" : "all");
    for (const char* sec : {"factors", "restrictions", "letters", "symmetries"}) ctx_ident += '|' + plan::get_section(pp, sec, "rows");
    ctx_ident += '|' + std::to_string(seed) + '|' + std::to_string(keys.seed);
  }
  std::atomic<std::int64_t> ctx_cached{0};
  // 2026-12-07, n53: MQM_ROWS_LIST_SPACES with no non-scalar symmetry needs of the sectors only their key
  // counts (reduced = r) and the generators below: the pivot bases are not built (SU(4) L12: > 3 h and 348 GB, job
  // 56302398, before any listing)
  const bool list_only = !reference && std::getenv("MQM_ROWS_LIST_SPACES") != nullptr && actions.empty();
  // n53: MQM_ROWS_KEEP_POINTS=1 reads every sector at the keys step's own probes (their stored values): no per-item
  // context read or written, no search for monomials in place of the keys' points
  static const bool keep_points = std::getenv("MQM_ROWS_KEEP_POINTS") != nullptr;
  // n53: MQM_PROGRESS prints a line per sector read (time, probes, resident size)
  const bool progress = std::getenv("MQM_PROGRESS") != nullptr;
  const auto t_read = std::chrono::steady_clock::now();
  std::atomic<std::size_t> sectors_read{0};
  if (list_only) {
    for (std::size_t s = 0; s < n; ++s) c.S.reduced[s] = static_cast<int>(keys.sectors[s].members.size());
    if (progress) std::fprintf(stderr, "rows: MQM_ROWS_LIST_SPACES: the sectors' pivot bases not built (no non-scalar symmetry)\n");
  }
  // every sector on its own worker (a sector's probes are found on one thread; nothing depends on the threads)
  if (!list_only) exact::parallel_for(n, threads, [&](std::size_t s) {
    const auto t_s = std::chrono::steady_clock::now();
    c.S.bases[s] = keys_field ? std::make_unique<plan::SectorBasis>(plan, keys.sectors[s], keys.seed, keys.prime)
                              : std::make_unique<plan::SectorBasis>(plan, keys.sectors[s], c.f);
    const plan::SectorBasis& basis = *c.S.bases[s];
    const std::uint64_t pseed = plan::sector_seed(seed ^ 0x7069766F7473ull, keys.sectors[s].label);
    std::string ctx_path;
    if (!ctx_ident.empty()) {
      // the sector's whole keys record but its run statistics: the basis it regenerates and the probes it was read at
      const auto& ks = keys.sectors[s];
      std::string key = ctx_ident + "|context|" + std::to_string(keys.prime) + '|' + ks.label + '|' + std::to_string(ks.method) +
                        '|' + std::to_string(ks.grid_a) + '|' + std::to_string(ks.grid_seed) + '|' + std::to_string(ks.points) +
                        '|' + std::to_string(ks.characters) + '|';
      for (const int x : ks.counts) key += std::to_string(x) + ',';
      key += '|';
      std::uint64_t vh = 1469598103934665603ull;  // FNV-1a of the stored values
      for (const auto& v : ks.values)
        for (const std::uint64_t x : v) vh = (vh ^ x) * 1099511628211ull;
      key += std::to_string(ks.values.size()) + ':' + std::to_string(vh) + '|';
      for (const std::uint64_t m : ks.members) key += std::to_string(m) + ',';
      key += '|';
      for (const auto& pv : ks.pivots) {
        for (const auto& l : pv) {
          for (const int x : l) key += std::to_string(x) + '.';
          key += '/';
        }
        key += ',';
      }
      for (const int p : ks.pivot_points) key += std::to_string(p) + ';';
      ctx_path = cache_dir + "/context_" + std::to_string(fnv64(key)) + ".bin";
    }
    // the pivots: the reference's (exact monomials, re-read modulo this prime), else those the keys step certified the
    // sector at, else a search from the members' supports (a sector the keys step read at points)
    std::vector<plan::Monomial> given;
    std::vector<int> given_points;
    if (reference) {
      given = reference->S.pivots[s]->pivots();
      given_points = reference->S.pivots[s]->point_indices();
    } else if (keys.sectors[s].method == 1) {
      for (const auto& q : keys.sectors[s].pivots) given.push_back(plan::Monomial{q});
      given_points = keys.sectors[s].pivot_points;
    }
    const std::uint64_t point_seed = plan::sector_seed(keys.seed, keys.sectors[s].label);  // the keys step's points
    // every letter of the sector has component phases: points the rows step adds are rational ones (dual coordinates)
    bool phased = true;
    for (std::size_t L = 0; L < keys.sectors[s].counts.size() && phased; ++L)
      if (keys.sectors[s].counts[L] > 0)
        for (int p : phases[L]) phased = phased && p >= 0;
    const std::vector<std::vector<int>>* ph = phased ? &phases : nullptr;
    bool ctx_hit = false;
    if (!ctx_path.empty() && !keep_points) {
      std::string bytes;
      if (read_whole(ctx_path, bytes) && bytes.compare(0, 8, "MQMCTXP2") == 0) {
        std::size_t at = 8;
        const bool rational = get_u64(bytes, at) != 0;
        std::vector<plan::Monomial> cp(get_u64(bytes, at));
        for (auto& q : cp) {
          q.comps.resize(get_u64(bytes, at));
          for (auto& comp : q.comps) {
            comp.resize(get_u64(bytes, at));
            for (int& x : comp) x = static_cast<int>(static_cast<std::int64_t>(get_u64(bytes, at)));
          }
        }
        std::vector<int> cpts(get_u64(bytes, at));
        for (int& x : cpts) x = static_cast<int>(static_cast<std::int64_t>(get_u64(bytes, at)));
        if (at == bytes.size()) {
          bool keys_own = !rational && cpts == given_points && cp.size() == given.size();
          for (std::size_t i = 0; keys_own && i < cp.size(); ++i) keys_own = cp[i].comps == given[i].comps;
          try {
            // the keys step's own probes: its stored values, as the search-free path reads them; else valued afresh
            c.S.pivots[s] = keys_own ? std::make_unique<plan::PivotBasis>(c.f, plan, basis, cp, cpts, point_seed, pseed)
                                     : std::make_unique<plan::PivotBasis>(plan::PivotBasis::rebuilt(
                                           c.f, plan, basis, cp, cpts, point_seed, rational ? &phases : nullptr));
            ctx_hit = true, ++ctx_cached;
          } catch (const std::runtime_error&) {  // not independent here: searched again below
          }
        }
      }
    }
    if (ctx_hit) {
      // read from the cache: the pivots and points the search chose at an earlier level
    } else if (reference && reference->S.dual[s]) {
      // the dual basis of the first pass's probes: the same monomials and rational points, nothing to invert
      c.S.pivots[s] = std::make_unique<plan::PivotBasis>(
          plan::PivotBasis::probes_only(c.f, plan, basis.layout(), given, given_points, point_seed, &phases));
    } else if (!given.empty() || !given_points.empty()) {
      c.S.pivots[s] = std::make_unique<plan::PivotBasis>(c.f, plan, basis, given, given_points, point_seed, pseed);
      // a sector the keys step read at mixed probes: the directions its points read, searched for monomials from the
      // keys' monomials on (a grid row term values every member at a point; measured SU(3) L10: 5 to 11 points in
      // three sectors were 69% of the rows' evaluation, and keep the sector out of the dual coordinates)
      if (!reference && !given_points.empty() && !keep_points) {
        try {
          auto pv = std::make_unique<plan::PivotBasis>(c.f, plan, basis, pseed, point_seed, &given, ph);
          if (pv->point_indices().size() < given_points.size() ||
              (pv->rational() && pv->point_indices().size() == given_points.size()))
            c.S.pivots[s] = std::move(pv);
        } catch (const std::runtime_error&) {
        }
      }
    } else {
      // a sector the keys step read at points: read at monomial pivots (a search from the members' supports) or at r
      // of its points, whichever costs less per network (the work member 0 counts at each: every row term of the
      // sector pays it; measured SU(3) L8: X^8 pivots 16,000 arrangements each, X^3 psi^2 pivots 9). The monomial
      // search can miss a sector's last directions, as the keys step's could (measured SU(3) L10: 259 of 260); the
      // points then read it.
      std::unique_ptr<plan::PivotBasis> pv, pt;
      const std::vector<int>& rows = basis.point_rows();
      if (!rows.empty())
        pt = std::make_unique<plan::PivotBasis>(c.f, plan, basis, std::vector<plan::Monomial>{}, rows, point_seed, pseed);
      try {
        pv = std::make_unique<plan::PivotBasis>(c.f, plan, basis, pseed, point_seed, nullptr, ph);
      } catch (const std::runtime_error&) {
        if (!pt || !pt->pivots().empty()) throw;
      }
      // a sector that factors is read by grid rows, which value its monomials by tuples and its points product by
      // product (measured SU(3) L8: X^8 at 20 points was 40% of the rows' evaluation): its monomials, points only for
      // the directions none separates; the others at the cheaper per network
      if (pv && pt && pt->pivots().empty() && plan::grid_factor(plan, basis.layout()) < 0) {
        const std::vector<Tensor>& m0 = basis.member_nodes(0);
        if (pt->cost_ns(basis.layout(), m0) < pv->cost_ns(basis.layout(), m0)) pv = std::move(pt);
      } else if (!pv) {
        pv = std::move(pt);
      }
      c.S.pivots[s] = std::move(pv);
    }
    // (REFUTED 2026-10-08: a sector left with point probes searched again for monomials alone, so that no key is a value
    // at a rational point -- SU(3) L10: X^10 found its 9 in 13.7 s, Pi X^5 psi^2 and X^7 psi^2 not (583 / 587, 256 / 260);
    // the elimination unchanged (79 primes, 2388 bits), the exact Gram 6 -> 5 primes: X^10's coefficients 65 -> 40 bits)
    if (!ctx_hit && !ctx_path.empty() && c.S.pivots[s] && !keep_points) {  // the pivots and points chosen here, for the next level
      std::string o = "MQMCTXP2";
      put_u64(o, c.S.pivots[s]->rational() ? 1 : 0);
      const auto& pvs = c.S.pivots[s]->pivots();
      put_u64(o, pvs.size());
      for (const plan::Monomial& q : pvs) {
        put_u64(o, q.comps.size());
        for (const auto& comp : q.comps) {
          put_u64(o, comp.size());
          for (const int x : comp) put_u64(o, static_cast<std::uint64_t>(static_cast<std::int64_t>(x)));
        }
      }
      const auto& pts = c.S.pivots[s]->point_indices();
      put_u64(o, pts.size());
      for (const int x : pts) put_u64(o, static_cast<std::uint64_t>(static_cast<std::int64_t>(x)));
      write_whole(ctx_path, o);
    }
    // the state's non-scalar symmetries reduce the sector's keys to their fixed subspace
    const int r = static_cast<int>(keys.sectors[s].members.size());
    int reduced = r;
    if (!actions.empty() && r > 0) {
      c.S.reduce[s] = plan::invariant_keys(c.f, plan, basis, *c.S.pivots[s], actions, keys.sectors[s].label);
      reduced = c.S.reduce[s].empty() ? 0 : static_cast<int>(c.S.reduce[s][0].size());
    }
    c.S.reduced[s] = reduced;
    // keys in the dual basis of the probes where every probe is a monomial with a phase or a rational point and nothing
    // reduces the keys (the first pass decides, the exact rounds keep it): a row's coordinates are then i^-e(q) times
    // its monomial coefficients and its values at the rational points, of small height (measured SU(3) L10, member
    // coordinates: 2395 of 2722 rows still changing after 3 primes)
    std::vector<std::uint64_t> twist;
    bool dual = reference ? reference->S.dual[s] != 0
                          : r > 0 && actions.empty() &&
                                (c.S.pivots[s]->point_indices().empty() || c.S.pivots[s]->rational());
    const std::uint64_t ipow[4] = {1, c.f.i, c.f.p - 1, c.f.p - c.f.i};  // i^0 .. i^3
    for (const plan::Monomial& q : c.S.pivots[s]->pivots()) {
      if (!dual) break;
      const int e = plan::monomial_phase(phases, q);
      if (e < 0) dual = false;
      else twist.push_back(ipow[(4 - e) % 4]);
    }
    if (dual) twist.resize(twist.size() + c.S.pivots[s]->point_indices().size(), 1);  // rational points: as valued
    if (reference && reference->S.dual[s] && !dual) throw std::logic_error("rows: a dual sector lost its phases");
    c.S.dual[s] = dual ? 1 : 0;
    if (dual) c.S.twist[s] = std::move(twist);
    if (progress) {
      const auto now = std::chrono::steady_clock::now();
      double rss = 0;
      {
        std::ifstream st("/proc/self/status");
        std::string line;
        while (std::getline(st, line))
          if (line.compare(0, 6, "VmRSS:") == 0) rss = std::atof(line.c_str() + 6) / 1048576.0;
      }
      std::fprintf(stderr, "rows: sector read %zu of %zu, %s: r %d, %zu monomials, %zu points (keys %zu / %zu), %s%s, %.1f s, at %.1f s, rss %.1f GB\n",
                   ++sectors_read, n, keys.sectors[s].label.c_str(), r, c.S.pivots[s] ? c.S.pivots[s]->pivots().size() : 0,
                   c.S.pivots[s] ? c.S.pivots[s]->point_indices().size() : 0, given.size(), given_points.size(),
                   ctx_hit ? "context" : reference ? "reference" : (!given.empty() || !given_points.empty()) ? "keys' probes" : "searched",
                   dual ? ", dual" : "", std::chrono::duration<double>(now - t_s).count(),
                   std::chrono::duration<double>(now - t_read).count(), rss);
    }
  });
  if (!reference && std::getenv("MQM_DEBUG_ROWS"))  // profiling: each sector's coordinates and probes
    for (std::size_t s = 0; s < n; ++s)
      std::fprintf(stderr, "rows probes %s: r %zu, %s, %zu monomials, %zu points, method %d\n", keys.sectors[s].label.c_str(),
                   keys.sectors[s].members.size(), c.S.dual[s] ? "dual" : "members",
                   c.S.pivots[s] ? c.S.pivots[s]->pivots().size() : 0, c.S.pivots[s] ? c.S.pivots[s]->point_indices().size() : 0,
                   keys.sectors[s].method);
  std::int64_t offset = 0;
  for (std::size_t s = 0; s < n; ++s) {
    c.S.offset.push_back(offset);
    if (c.S.reduced[s] > 0) c.S.index[keys.sectors[s].label] = s;  // a sector with no fixed keys has vanishing moments
    offset += c.S.reduced[s];
  }
  for (const Spec& s : specs)
    if (!c.gens.count(s.generator))
      c.gens.emplace(s.generator, generator_of(c.f, m, ex, plan, s.op.empty() ? s.generator : s.op, s.shift, s.square));
  c.contexts_cached = ctx_cached.load();
  return c;
}

}  // namespace

Output run(const Input& in) {
  const plan::Plan plan = plan::decode(in.plan_payload);
  const plan::KeysRecord keys = plan::read_keys(in.keys_payload, plan);
  model::Model m = model::parse_model(in.model_text, in.model_name, in.model_name);  // families may add operators
  const model::ExpandedModel ex = model::expand(m, in.settings, in.threads);
  const Fp f = modp::make_field();
  if (f.p != keys.prime) throw std::runtime_error("rows: the keys were certified modulo another prime");
  std::vector<Spec> specs = families_of(m, ex, plan, plan.state);
  // TEMP diagnosis (2026-11-23): MQM_ROWS_FAMILIES=a,b,... keeps only the named families (stationarity, gauss,
  // global_one_sided, ward, one_sided, annihilation; "none": no family) -- which annihilator a Gram block's common kernel
  // comes from (gram_bench MQM_SOLVE_KERNELS_ONLY=1 counts the kernel rows)
  if (const char* fl = std::getenv("MQM_ROWS_FAMILIES")) {
    const std::string want = std::string(",") + fl + ",";
    specs.erase(std::remove_if(specs.begin(), specs.end(), [&](const Spec& sp) { return want.find("," + sp.family + ",") == std::string::npos; }),
                specs.end());
    std::fprintf(stderr, "rows: MQM_ROWS_FAMILIES=%s: %zu family specs kept\n", fl, specs.size());
  }
  // TEMP diagnosis (2026-10-08, SU(3) L10 no interior): MQM_ROWS_STATIONARITY=last puts the stationarity family after the
  // others (its rank gain over old's families: old's SU(3) L10 had no <[H, O]> rows), =off leaves it out
  if (const char* st = std::getenv("MQM_ROWS_STATIONARITY")) {
    const std::string mode = st;
    const auto it = std::find_if(specs.begin(), specs.end(), [](const Spec& s) { return s.family == "stationarity"; });
    if (it != specs.end() && (mode == "last" || mode == "off")) {
      Spec s = *it;
      specs.erase(it);
      if (mode == "last") specs.push_back(std::move(s));
    }
  }
  const auto tctx0 = std::chrono::steady_clock::now();
  Context C = make_context(f, plan, keys, m, ex, specs, in.seed, true, std::max(1, in.threads), nullptr, in.cache_dir);
  // 2026-12-01, n9: every sector's basis hash once (basis_hash strings a sector's members and probes; it
  // was recomputed per cached label and per exact-row entry, single-threaded: measured SU(4) L11, ~5 exact rows a second
  // written, ~1,500 s of a 3,167 s rows stage, and ~450 s to read the exact rows back)
  std::vector<std::uint64_t> sector_hash(keys.sectors.size());
  exact::parallel_for(keys.sectors.size(), std::max(1, in.threads), [&](std::size_t s) { sector_hash[s] = basis_hash(keys.sectors[s], C.S, s); });

  Output out;
  out.prime = f.p;
  out.contexts_cached = C.contexts_cached;
  out.context_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - tctx0).count();
  const bool progress = std::getenv("MQM_PROGRESS") != nullptr;  // phase lines on stderr, for following long runs
  if (progress) std::fprintf(stderr, "rows: %zu sectors read, %.1f s\n", keys.sectors.size(), out.context_seconds);
  for (int r : C.S.reduced) out.keys += r;  // the keys after the non-scalar symmetries

  // the lightest pair of letters with a nonzero bracket (a contraction lowers a product's weight by at least this)
  exact::Rational lightest_pair(0);
  bool any_pair = false;
  for (const model::Bracket& br : m.brackets) {
    exact::Rational w(0);
    int found = 0;
    for (const auto& l : plan.letters)
      if (l.name == br.a || l.name == br.b) w += l.weight * exact::Rational(l.name == br.a && l.name == br.b ? 2 : 1), ++found;
    if (found == 0) continue;
    if (!any_pair || w < lightest_pair) lightest_pair = w, any_pair = true;
  }
  // letter pairs with a nonzero bracket (either order)
  std::vector<std::vector<char>> paired(plan.letters.size(), std::vector<char>(plan.letters.size(), 0));
  for (const model::Bracket& br : m.brackets)
    for (std::size_t a = 0; a < plan.letters.size(); ++a)
      for (std::size_t b = 0; b < plan.letters.size(); ++b)
        if ((plan.letters[a].name == br.a && plan.letters[b].name == br.b) ||
            (plan.letters[a].name == br.b && plan.letters[b].name == br.a))
          paired[a][b] = 1;
  // per generator, shared by its families: the plan with its open indices as one-copy letters, the counts of
  // multiplier spaces, and the certified multiplier bases by content (one certification per space)
  struct PerGenerator {
    plan::Plan aug;
    std::unique_ptr<group::SectorSpaces> spaces;
    std::map<std::string, plan::CertifiedBasis> bases;
    // the plan's twisted symmetry C on the multipliers (C on their letters, the generator's sign times M^T on their
    // open slots): only its even multipliers give nonzero rows on the C-even keys (generator_sign); empty when none
    std::vector<plan::LetterAction> action;
    std::vector<std::int64_t> signs;  // per augmented letter: its scalar next to theta (the twisted count)
    int sign = 0;                     // the generator's sign under C (generator_sign), 0 when not determined
  };
  std::map<std::string, PerGenerator> gens;
  const plan::PlanSymmetry* twisted = plan::twisted_symmetry(plan);
  for (const Spec& spec : specs) {
    if (gens.count(spec.generator)) continue;
    PerGenerator& g = gens[spec.generator];
    const Generator& X = C.gens.at(spec.generator);
    g.aug = plan;
    std::vector<group::LetterRep> reps;
    for (const auto& l : plan.letters) reps.push_back(l.rep);
    for (std::size_t k = 0; k < X.open.size(); ++k) {
      plan::PlanLetter l;
      l.name = "#open" + std::to_string(k);
      l.weight = exact::Rational(0);
      l.rep.parts = {X.open[k]};
      g.aug.letters.push_back(l);
      reps.push_back(l.rep);
    }
    g.spaces = std::make_unique<group::SectorSpaces>(plan.factors, reps, plan.restrictions);
    if (!twisted) continue;
    // the generator's open slots under C: theta on adjoint parts of a twisted factor (diagonal), else the identity
    const std::vector<plan::LetterAction> letters = plan::twisted_actions(plan, *twisted);
    std::vector<std::vector<std::uint64_t>> open_diag;
    std::vector<std::optional<exact::DenseMatrix>> open_matrix;
    bool diagonal = true;
    for (const group::LetterRep::Part& part : X.open) {
      const int dim = part.kind == group::RepKind::charge ? 1 : group::dimension(plan.factors[static_cast<std::size_t>(part.factor)], part.kind);
      const bool twisted_part = part.kind == group::RepKind::adjoint &&
                                std::find(twisted->twist.begin(), twisted->twist.end(), part.factor) != twisted->twist.end();
      std::vector<std::uint64_t> diag(static_cast<std::size_t>(dim), 1);
      if (twisted_part) {
        const exact::DenseMatrix theta = plan::adjoint_theta(plan.factors[static_cast<std::size_t>(part.factor)]);
        for (int a = 0; a < theta.rows; ++a)
          for (int b = 0; b < theta.cols; ++b)
            if (a != b && !theta.at(a, b).is_zero()) diagonal = false;
        for (int a = 0; a < dim; ++a) diag[static_cast<std::size_t>(a)] = f.from_qi(theta.at(a, a));
        open_matrix.emplace_back(theta);
      } else {
        open_matrix.emplace_back(std::nullopt);
      }
      open_diag.push_back(std::move(diag));
    }
    if (!diagonal) continue;
    const int sign = generator_sign(f, plan, X, letters, open_diag,
                                    plan::sector_seed(in.seed ^ 0x7369676E, spec.generator));
    if (sign == 0) continue;
    g.sign = sign;
    g.action = letters;
    for (const exact::QI& q : twisted->factor) g.signs.push_back(q == exact::QI(1) ? 1 : -1);
    for (std::size_t k = 0; k < X.open.size(); ++k) {
      plan::LetterAction a;
      a.coefficient = exact::QI(sign);
      a.parts = {open_matrix[k]};  // M^T = M: theta is symmetric (diagonal here)
      g.action.push_back(std::move(a));
      g.signs.push_back(sign);
    }
  }
  // an independent row's recipe: its family, its multiplier content (on the augmented plan) and the multiplier's draw
  struct Recipe {
    std::size_t spec = 0;
    std::vector<int> aug_counts;
    std::uint64_t multiplier = 0;
    int grid_a = -1;              // a product member of a grid space: its split factor and the space's seed
    std::uint64_t grid_seed = 0;
  };
  std::vector<Recipe> recipes;
  // the independent rows, in order: chunks through plan::RowSelector (MQM_ROWS_ECHELON=old: one by one through a
  // modp::Echelon, as before 2026-11-24; =check: both, and they must agree)
  static const int echelon_mode = [] {
    const char* e = std::getenv("MQM_ROWS_ECHELON");
    return !e ? 0 : std::string(e) == "old" ? 1 : std::string(e) == "check" ? 2 : 0;
  }();
  modp::Echelon ech{&f, static_cast<std::size_t>(out.keys), {}, {}};
  plan::RowSelector selector(f, static_cast<std::size_t>(out.keys));
  // profiling (MQM_DEBUG_FAMILY_RANKS): every row of every family, for the overlap analysis after the families
  const bool overlaps = std::getenv("MQM_DEBUG_FAMILY_RANKS") != nullptr;
  std::vector<std::vector<std::vector<std::uint64_t>>> family_rows(overlaps ? specs.size() : 0);
  std::vector<std::vector<std::string>> family_labels(overlaps ? specs.size() : 0);  // each row's multiplier content
  const int width = std::max(1, in.threads);
  // MQM_ROWS_FILL=1 (2026-11-25): this process takes its share of the multiplier spaces and row jobs (claims,
  // see take_claim) and stops after them, with no payload; the run after the fill passes reads every item and goes on
  const bool fill = std::getenv("MQM_ROWS_FILL") != nullptr;
  if (fill && in.cache_dir.empty()) throw std::invalid_argument("rows: MQM_ROWS_FILL needs the item cache (MQM_ITEM_CACHE)");
  // (A) every family's multiplier contents, in order (a job each), and the multiplier spaces they need (per generator
  // and content, certified once)
  struct Space {
    std::string generator, label;
    std::vector<int> aug_counts;
    std::int64_t count = 0;
    plan::CertifiedBasis basis;
    bool ready = false;  // the keys step certified this very space
    int grid_a = -1;     // certified by a grid (plan/factored.h): members are product ids of the grid `grid_seed`
    std::uint64_t grid_seed = 0;
  };
  // A generator without open indices that C leaves even (or with no twisted symmetry) has, on a multiplier content that
  // is itself a key sector, the keys' sector as its multiplier space: the same plan, layout and (C-even) invariants, so
  // the keys' certified members are reused (other contents, e.g. odd weights, carry no keys but give rows that do).
  std::map<std::string, std::size_t> key_sector;
  for (std::size_t s = 0; s < keys.sectors.size(); ++s) key_sector[keys.sectors[s].label] = s;
  struct Job {
    std::size_t spec = 0;
    std::size_t space = 0;
  };
  std::vector<Space> spaces;
  std::vector<Job> jobs;
  std::map<std::pair<std::string, std::string>, std::size_t> space_of;
  out.families.resize(specs.size());
  for (std::size_t si = 0; si < specs.size(); ++si) {
    const Spec& spec = specs[si];
    Family& fam = out.families[si];
    fam.name = spec.family;
    fam.generator = spec.generator;
    fam.side = spec.side;
    const PerGenerator& g = gens.at(spec.generator);
    const Generator& X = C.gens.at(spec.generator);
    // the multiplier budget: O X within the level; for a graded bracket the terms without a contraction cancel, so
    // its weight is lower by the lightest bracketed pair of letters
    exact::Rational budget = plan.max_key_weight + exact::Rational(-1) * X.weight;
    if (spec.side == 0) budget += lightest_pair;
    std::vector<std::vector<int>> cs;
    std::vector<int> c(plan.letters.size(), 0);
    if (!(budget < exact::Rational(0))) contents(plan, budget, X.parity, 0, c, exact::Rational(0), cs);
    for (const std::vector<int>& content : cs) {
      if (!reaches_keys(plan, X, paired, content, spec.side == 0 ? 1 : 0, spec.parity, C.S.index)) continue;
      std::vector<int> aug_counts = content;
      aug_counts.resize(g.aug.letters.size(), 1);
      std::int64_t count = g.spaces->invariants(aug_counts);
      if (count == 0) continue;
      if (!g.action.empty()) {  // only the multipliers even under C~ give rows: (count + trace) / 2 of them
        const std::int64_t trace = g.spaces->twisted_invariants(aug_counts, twisted->twist, g.signs);
        if (trace > count || trace < -count || (count + trace) % 2 != 0)
          throw std::runtime_error("rows: the trace " + std::to_string(trace) + " of " + twisted->name + " on the multipliers " +
                                   sector_label(g.aug, aug_counts) + " is impossible for " + std::to_string(count));
        count = (count + trace) / 2;
        if (count == 0) continue;
      }
      ++fam.contents;
      const std::string label = sector_label(g.aug, aug_counts);
      auto it = space_of.find({spec.generator, label});
      if (it == space_of.end()) {
        it = space_of.emplace(std::make_pair(spec.generator, label), spaces.size()).first;
        spaces.push_back(Space{spec.generator, label, aug_counts, count, {}, false, -1, 0});
        const auto ks = key_sector.find(label);
        if (X.open.empty() && (!twisted || g.sign == 1) && ks != key_sector.end() &&
            static_cast<std::int64_t>(keys.sectors[ks->second].members.size()) == count) {
          spaces.back().basis.members = keys.sectors[ks->second].members;
          spaces.back().ready = true;
          spaces.back().grid_a = keys.sectors[ks->second].grid_a;  // product ids when the keys step used a grid
          spaces.back().grid_seed = keys.sectors[ks->second].grid_seed;
        }
      }
      jobs.push_back(Job{si, it->second});
    }
  }
  // (B) the multiplier spaces, certified all at once (a certificate does not depend on the threads): a space whose
  // count passes its share of the total (count * threads > total) is certified alone on every thread, largest first;
  // the rest together, one thread each, largest first. (Measured SU(3) L8: weighting by count squared sends the three
  // largest spaces to every thread one after another, 0.30 s -> 0.43 s: inside one space four threads gain only 2x.)
  const auto tb = std::chrono::steady_clock::now();
  // the per-item cache (Input::cache_dir): a space's certificate depends on its generator's plan, the content, the
  // count, the seed and the twist, never on the level -- keyed by the plan's identity without its level, the model's
  // text and settings, the generator and the content; a space read from it is ready (not certified here)
  std::vector<std::string> space_path(spaces.size()), space_key(spaces.size());
  std::string cache_ident;  // the per-item cache's identity of this plan and model without the level
  // a space from the item cache: complete, or partial (space_partial_*, written under MQM_ROWS_ACCEPT_PARTIAL) and taken
  // as it is when this run accepts the same shortfall (2026-11-24: a restart no longer certifies it again;
  // at SU(2) L16 one such space costs a quarter of an hour and more; MQM_ROWS_PARTIAL_REDO=1: certified again). Ready,
  // nothing to write back. `count`: counted as cached (not from the threads of the fill mode's re-reads).
  const auto load_space = [&](std::size_t k, bool count) {
    Space& sp = spaces[k];
    std::string bytes;
    plan::CertifiedBasis b;
    int ga = -1;
    std::uint64_t gs = 0;
    if (read_whole(space_path[k], bytes) && decode_space(bytes, b, ga, gs) && static_cast<std::int64_t>(b.members.size()) == sp.count) {
      sp.basis = std::move(b), sp.grid_a = ga, sp.grid_seed = gs, sp.ready = true;
      space_path[k].clear();  // nothing to write back
      if (count) ++out.spaces_cached;
      return;
    }
    if (std::getenv("MQM_ROWS_ACCEPT_PARTIAL") && !std::getenv("MQM_ROWS_PARTIAL_REDO")) {
      const double frac = std::atof(std::getenv("MQM_ROWS_ACCEPT_PARTIAL"));
      std::string pp = space_path[k];
      pp.replace(pp.rfind("/space_") + 1, 6, "space_partial_");
      std::string pbytes;
      plan::CertifiedBasis pb;
      int pga = -1;
      std::uint64_t pgs = 0;
      if (frac > 0 && read_whole(pp, pbytes) && decode_space(pbytes, pb, pga, pgs) && !pb.members.empty() &&
          static_cast<std::int64_t>(pb.members.size()) < sp.count &&
          static_cast<double>(sp.count - static_cast<std::int64_t>(pb.members.size())) <= frac * static_cast<double>(sp.count)) {
        std::fprintf(stderr, "rows: PARTIAL multipliers of %s on %s: %zu of %lld read from the cache (MQM_ROWS_ACCEPT_PARTIAL)\n",
                     sp.generator.c_str(), sp.label.c_str(), pb.members.size(), static_cast<long long>(sp.count));
        sp.basis = std::move(pb), sp.grid_a = pga, sp.grid_seed = pgs, sp.ready = true;
        space_path[k].clear();
      }
    }
  };
  if (!in.cache_dir.empty()) {
    std::string ident = in.model_text + '|';
    for (const auto& [k, v] : in.settings.values) ident += k + '=' + v.str() + ',';
    ident += '|' + plan.model_name + '|' + plan.state + '|' + (plan.mode == plan::SymmetryMode::old ? "old" : "all");
    for (const char* sec : {"factors", "restrictions", "letters", "symmetries"}) ident += '|' + plan::get_section(in.plan_payload, sec, "rows");
    ident += '|' + std::to_string(in.seed);
    cache_ident = ident;
    for (std::size_t k = 0; k < spaces.size(); ++k) {
      Space& sp = spaces[k];
      std::string key = ident + '|' + sp.generator + '|' + sp.label + '|' + std::to_string(sp.count) + '|' +
                        (gens.at(sp.generator).action.empty() ? '0' : '1');
      for (const int c : sp.aug_counts) key += ',' + std::to_string(c);
      space_key[k] = key;  // the jobs on this space extend it (their rows' cache)
      if (sp.ready) continue;
      char hex[17];
      std::snprintf(hex, sizeof hex, "%016llx", static_cast<unsigned long long>(fnv64(key)));
      space_path[k] = in.cache_dir + "/space_" + hex + ".bin";
      load_space(k, true);
    }
  }
  // TEMP diagnosis (2026-11-23): MQM_ROWS_LIST_SPACES=1 lists every multiplier space (generator, content,
  // count, whether it is ready from the keys or the item cache) and stops before any certification -- which spaces a
  // long rows stage still has to certify
  if (std::getenv("MQM_ROWS_LIST_SPACES")) {
    std::size_t open_spaces = 0;
    for (const Space& sp : spaces) {
      std::fprintf(stderr, "rows: space %s on %s: %lld multipliers, %s\n", sp.generator.c_str(), sp.label.c_str(),
                   static_cast<long long>(sp.count), sp.ready ? "ready" : "TO CERTIFY");
      open_spaces += sp.ready ? 0 : 1;
    }
    std::fprintf(stderr, "rows: %zu spaces, %zu to certify, %zu jobs\n", spaces.size(), open_spaces, jobs.size());
    throw std::runtime_error("rows: MQM_ROWS_LIST_SPACES: listed, stopping");
  }
  std::vector<std::size_t> order(spaces.size());
  std::iota(order.begin(), order.end(), std::size_t{0});
  std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return spaces[a].count > spaces[b].count; });
  std::int64_t total = 0;
  for (const Space& sp : spaces) total += sp.ready ? 0 : sp.count;
  std::atomic<std::size_t> spaces_here{0}, spaces_elsewhere{0};  // MQM_ROWS_FILL's count
  const auto certify = [&](std::size_t k, int threads) {
    Space& sp = spaces[k];
    if (sp.ready) return;
    // MQM_ROWS_FILL: certified by another process meanwhile (read), else claimed here or left to its claimant
    ClaimHold hold;
    if (fill && !space_path[k].empty()) {
      load_space(k, false);
      if (sp.ready) return;
      if (!take_claim(space_path[k])) {
        ++spaces_elsewhere;
        return;
      }
      hold.item = space_path[k];
      load_space(k, false);  // written between the check and the claim
      if (sp.ready) return;
      ++spaces_here;
    }
    const PerGenerator& g = gens.at(sp.generator);
    const std::uint64_t seed = plan::sector_seed(plan::sector_seed(in.seed, sp.generator), sp.label);
    const auto t0 = std::chrono::steady_clock::now();
    try {
      // a grid of product draws (plan/factored.h: every product valued at a pivot at once); where the space has nothing
      // to factor, the grid stalls, or a subgroup state restricts a factor, the keys' policy (pivots within half the dense
      // time, else points). Under a restriction the grid's equal sides waste draws on the small side and stall on the large
      // one (measured with a Spin(8) restriction at levels 6/7: 2.84 / 3.43 s grid first, 0.41 / 0.48 s keys' policy; unrestricted
      // SU(2) L8 0.27 vs 0.45 s, SU(3) L8 0.93 vs 1.31 s): sides that grow until each part spans are the open fix
      const std::vector<plan::LetterAction>* action = g.action.empty() ? nullptr : &g.action;
      // (MQM_ROWS_ACCEPT_PARTIAL is also handed to the grid, which then stops at the first round that is short by no
      // more than that fraction; MQM_ROWS_PARTIAL_LATE=1: only after its last round, as before 2026-11-24)
      static const double accept_early = std::getenv("MQM_ROWS_ACCEPT_PARTIAL") && !std::getenv("MQM_ROWS_PARTIAL_LATE")
                                             ? std::atof(std::getenv("MQM_ROWS_ACCEPT_PARTIAL"))
                                             : 0.0;
      const plan::GridCertificate grid = plan.restrictions.empty()
                                             ? plan::certify_basis_grid(f, g.aug, sp.aug_counts, sp.count, seed, threads, action,
                                                                        false, 0, 4, accept_early)
                                             : plan::GridCertificate{};
      // MQM_ROWS_ACCEPT_PARTIAL=FRACTION (SU(2) L14, 2026-10-09: one multiplier space stalled short of its rank): a grid
      // that ends short by at most FRACTION of the space keeps its certified members (fewer
      // rows from this space: the relaxation stays valid, slightly weaker) instead of the keys' policy from scratch
      // (measured: a 726-multiplier space reached 724 in 4 rounds, 2,567 s, then restarted at pivots); the partial basis is
      // cached as space_partial_* (never read as complete) for a run that completes it
      static const double accept_partial = std::getenv("MQM_ROWS_ACCEPT_PARTIAL") ? std::atof(std::getenv("MQM_ROWS_ACCEPT_PARTIAL")) : 0.0;
      const std::int64_t got = static_cast<std::int64_t>(grid.basis.members.size());
      if (got == sp.count) {
        sp.basis = grid.basis;
        sp.grid_a = grid.a;
        sp.grid_seed = seed;
      } else if (accept_partial > 0 && got > 0 && static_cast<double>(sp.count - got) <= accept_partial * static_cast<double>(sp.count)) {
        sp.basis = grid.basis;
        sp.grid_a = grid.a;
        sp.grid_seed = seed;
        std::fprintf(stderr, "rows: PARTIAL multipliers of %s on %s: %lld of %lld accepted (MQM_ROWS_ACCEPT_PARTIAL)\n",
                     sp.generator.c_str(), sp.label.c_str(), static_cast<long long>(got), static_cast<long long>(sp.count));
        if (!space_path[k].empty()) {
          std::string pp = space_path[k];
          pp.replace(pp.rfind("/space_") + 1, 6, "space_partial_");
          write_whole(pp, encode_space(sp.basis, sp.grid_a, sp.grid_seed));
        }
      } else {
        sp.basis = plan::certify_basis_auto(f, g.aug, sp.aug_counts, sp.count, seed, threads, action).basis;
      }
      // the space into the item cache at once (a long rows stage stopped part way keeps what it certified; measured
      // 2026-10-08, SU(2) L14: 25 min of multiplier spaces with nothing written, the writes waiting for the last one)
      if (!space_path[k].empty() && static_cast<std::int64_t>(sp.basis.members.size()) == sp.count) {
        write_whole(space_path[k], encode_space(sp.basis, sp.grid_a, sp.grid_seed));
        space_path[k].clear();
      }
      if (progress)
        std::fprintf(stderr, "rows: multipliers of %s on %s: %lld certified (%s: grid %zu x %zu, %zu pivots, %zu arrangements), %d threads, %.2f s\n",
                     sp.generator.c_str(), sp.label.c_str(), static_cast<long long>(sp.count), sp.grid_a >= 0 ? "grid" : "draws",
                     grid.m, grid.n, grid.pivots, grid.arrangements, threads,
                     std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    } catch (const std::invalid_argument& e) {
      throw NotImplemented("rows: multipliers of " + sp.generator + " on " + sp.label + ": " + e.what());
    } catch (const std::runtime_error& e) {
      throw std::runtime_error("rows: multipliers of " + sp.generator + " on " + sp.label + ": " + e.what());
    }
  };
  std::size_t big = 0;
  std::stable_partition(order.begin(), order.end(), [&](std::size_t k) { return !spaces[k].ready; });
  while (big < order.size() && !spaces[order[big]].ready && spaces[order[big]].count * width > total) certify(order[big++], width);
  // every space may use every thread: with loops inside loops served by idle workers (exact/parallel.cpp) a space gets
  // more than its own thread only once others have finished (measured 2026-11-24, SU(2) L12 on 4 threads: Q on X psi^7,
  // 57 multipliers, took 240 of the 270 s on one thread while three idled); MQM_POOL_FLAT=1: one thread each, as before
  exact::parallel_for(order.size() - big, width, [&](std::size_t k) { certify(order[big + k], std::getenv("MQM_POOL_FLAT") ? 1 : width); });
  for (std::size_t k = 0; k < spaces.size(); ++k)  // the spaces certified here, for the next level
    if (!space_path[k].empty() && static_cast<std::int64_t>(spaces[k].basis.members.size()) == spaces[k].count)
      write_whole(space_path[k], encode_space(spaces[k].basis, spaces[k].grid_a, spaces[k].grid_seed));
  out.certify_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - tb).count();
  if (progress) {
    std::size_t members = 0;
    for (const Space& sp : spaces) members += sp.basis.members.size();
    std::fprintf(stderr, "rows: %zu multiplier spaces certified (%zu multipliers, %zu jobs), %.1f s\n", spaces.size(), members,
                 jobs.size(), out.certify_seconds);
  }
  // (C) every row of every job evaluated at once (any order), then offered in order
  const auto te = std::chrono::steady_clock::now();
  std::vector<std::size_t> first(jobs.size() + 1, 0), job_of;
  std::vector<plan::SectorLayout> lays;
  for (std::size_t j = 0; j < jobs.size(); ++j) {
    const Space& sp = spaces[jobs[j].space];
    first[j + 1] = first[j] + sp.basis.members.size();
    job_of.insert(job_of.end(), sp.basis.members.size(), j);
    lays.push_back(plan::sector_layout(gens.at(sp.generator).aug, sp.aug_counts));
  }
  std::vector<std::vector<std::pair<std::int64_t, std::uint64_t>>> rows(first.back());
  std::vector<std::int64_t> term_count(first.back(), 0);
  // the per-item cache (Input::cache_dir) for the evaluated rows: per job (its family and multiplier space, the space's
  // members and grid), every member's row with each key as (sector label, index in the sector) -- this level's key order
  // differs from another level's -- and its term count
  std::vector<std::string> job_path(jobs.size());
  std::vector<char> job_cached(jobs.size(), 0);
  if (!in.cache_dir.empty()) {
    for (std::size_t j = 0; j < jobs.size(); ++j) {
      const Space& sp = spaces[jobs[j].space];
      const Spec& spec = specs[jobs[j].spec];
      std::string key = space_key[jobs[j].space] + "|job|" + spec.family + '|' + spec.generator + '|' + std::to_string(spec.side) + '|' +
                        std::to_string(spec.parity) + '|' + std::to_string(sp.grid_a) + '|' + std::to_string(sp.grid_seed) + '|';
      for (const std::uint64_t m : sp.basis.members) key += std::to_string(m) + ',';
      char hex[17];
      std::snprintf(hex, sizeof hex, "%016llx", static_cast<unsigned long long>(fnv64(key)));
      job_path[j] = in.cache_dir + "/rowsjob_" + hex + ".bin";
      // 2026-12-01: MQM_ROWS_REDO=TEXT: jobs whose "generator on space" contains TEXT are evaluated
      // afresh and not written (benchmarks of single jobs against a filled cache)
      if (const char* redo = std::getenv("MQM_ROWS_REDO"))
        if ((spec.generator + " on " + sp.label).find(redo) != std::string::npos) {
          job_path[j].clear();
          continue;
        }
      if (fill) {  // MQM_ROWS_FILL: done is all a fill pass needs to know (its rows are read by the run after the fill)
        if (::access(job_path[j].c_str(), F_OK) == 0) job_cached[j] = 1, ++out.jobs_cached, job_path[j].clear();
        continue;
      }
      std::string bytes;
      // SU(4) runs: MQMROWJ2 only (each label with its sector's basis hash, checked against this run's keys); an
      // MQMROWJ1 entry cannot be checked and is evaluated again (and overwritten)
      if (!read_whole(job_path[j], bytes) || bytes.compare(0, 8, "MQMROWJ2") != 0) continue;
      // labels (each with its basis hash), then per member: term count, entries (label id, index, value)
      std::size_t at = 8;
      std::vector<std::int64_t> label_offset(get_u64(bytes, at), -1);
      bool ok = true;
      for (std::int64_t& o : label_offset) {
        const std::size_t n = get_u64(bytes, at);
        const std::string label = bytes.substr(at, n);
        at += n;
        const std::uint64_t h = get_u64(bytes, at);
        const auto it = C.S.index.find(label);
        if (it == C.S.index.end() || sector_hash[it->second] != h) ok = false;
        else o = C.S.offset[it->second];
      }
      const std::size_t nm = get_u64(bytes, at);
      if (!ok || nm != first[j + 1] - first[j]) continue;
      for (std::size_t t = first[j]; t < first[j + 1]; ++t) {
        term_count[t] = static_cast<std::int64_t>(get_u64(bytes, at));
        rows[t].resize(get_u64(bytes, at));
        for (auto& [k, v] : rows[t]) {
          const std::size_t lid = get_u64(bytes, at);
          k = label_offset[lid] + static_cast<std::int64_t>(get_u64(bytes, at));
          v = get_u64(bytes, at);
        }
        std::sort(rows[t].begin(), rows[t].end());
      }
      job_cached[j] = 1, ++out.jobs_cached;
      job_path[j].clear();  // nothing to write back
    }
  }
  // contents of grid spaces: every member's row at once (term shapes once per content, each part's networks once per
  // term, the target pivots' tuples once per sector); the other contents member by member on the pool
  GridPivots grid_cache;
  std::vector<std::unique_ptr<GridJob>> grid(jobs.size());
  // each job's rows go into the item cache as soon as the job is done (SU(2) L14, 2026-10-09: the writes waited for the
  // last of 302 jobs, so an evaluation stopped part way kept nothing)
  std::atomic<std::size_t> jobs_done{0};
  for (std::size_t j = 0; j < jobs.size(); ++j)
    if (job_cached[j]) ++jobs_done;
  std::vector<char> claimed(jobs.size(), 0);  // MQM_ROWS_FILL: the jobs this process claimed
  const auto write_job = [&](std::size_t j) {  // the rows evaluated here, for the next level
    if (!job_path[j].empty()) {
      std::map<std::size_t, std::size_t> lid;  // sector -> its id in this entry
      std::vector<std::size_t> label_of;
      std::string body;
      put_u64(body, first[j + 1] - first[j]);
      for (std::size_t t = first[j]; t < first[j + 1]; ++t) {
        put_u64(body, static_cast<std::uint64_t>(term_count[t]));
        put_u64(body, rows[t].size());
        for (const auto& [k, v] : rows[t]) {
          const std::size_t s = static_cast<std::size_t>(std::upper_bound(C.S.offset.begin(), C.S.offset.end(), k) - C.S.offset.begin() - 1);
          auto it = lid.find(s);
          if (it == lid.end()) it = lid.emplace(s, label_of.size()).first, label_of.push_back(s);
          put_u64(body, it->second);
          put_u64(body, static_cast<std::uint64_t>(k - C.S.offset[s]));
          put_u64(body, v);
        }
      }
      std::string o = "MQMROWJ2";
      put_u64(o, label_of.size());
      for (const std::size_t s : label_of)
        put_u64(o, keys.sectors[s].label.size()), o += keys.sectors[s].label, put_u64(o, sector_hash[s]);
      write_whole(job_path[j], o + body);
      if (claimed[j]) drop_claim(job_path[j]);  // MQM_ROWS_FILL: the item is there
    }
    const std::size_t done = ++jobs_done;
    if (progress)
      std::fprintf(stderr, "rows: job %zu of %zu evaluated and cached (%s on %s, %zu rows), %.1f s\n", done, jobs.size(),
                   specs[jobs[j].spec].generator.c_str(), spaces[jobs[j].space].label.c_str(), first[j + 1] - first[j],
                   std::chrono::duration<double>(std::chrono::steady_clock::now() - te).count());
  };
  // what a job still lacks: its grid terms (a grid job with terms), else its members' rows
  std::vector<std::atomic<std::size_t>> left(jobs.size());
  std::vector<char> job_done(jobs.size(), 0);  // rows complete, set by the job's completing thread
  // A batch of jobs: their grids (term shapes and parts, each job its own thread), their grid terms (one thread a (job,
  // term), any order), then the members' rows of the jobs without grid terms. One batch of every job outside
  // MQM_ROWS_FILL (the order of work as before 2026-11-25: grids, terms, rows).
  // 2026-12-01: a grid job's work by target sector and pivot block (plan_groups, run_unit), largest units
  // first; MQM_GRID_TERMS=1: one term a unit (grid_term), as before
  static const bool grid_terms_old = std::getenv("MQM_GRID_TERMS") != nullptr;
  std::vector<std::vector<std::unique_ptr<GridGroup>>> jgroups(jobs.size());
  std::vector<std::vector<GridUnit>> junits(jobs.size());
  const auto run_batch = [&](const std::vector<std::size_t>& batch) {
    exact::parallel_for(batch.size(), width, [&](std::size_t b) {
      const std::size_t j = batch[b];
      const Space& sp = spaces[jobs[j].space];
      if (sp.grid_a < 0 || job_cached[j]) return;
      const Spec& spec = specs[jobs[j].spec];
      grid[j] = std::make_unique<GridJob>(grid_job(f, m, ex, plan, C.gens.at(spec.generator), gens.at(spec.generator).aug,
                                                   lays[j], spec, sp.grid_a, sp.grid_seed, sp.basis.members));
      if (!grid_terms_old) junits[j] = plan_groups(f, C.S, *grid[j], grid_cache, jgroups[j]);
    });
    std::vector<std::pair<std::size_t, std::size_t>> units;  // (job, term) or (job, unit): one thread each, any order
    std::vector<std::size_t> members;                         // the batch's rows
    for (const std::size_t j : batch) {
      std::size_t nu = 0;
      if (grid[j]) {
        nu = grid_terms_old ? grid[j]->terms.size() : junits[j].size();
        for (std::size_t k = 0; k < nu; ++k) units.emplace_back(j, k);
        term_count[first[j]] = static_cast<std::int64_t>(grid[j]->terms.size());
      }
      left[j].store(nu ? nu : first[j + 1] - first[j]);
      for (std::size_t t = first[j]; t < first[j + 1]; ++t) members.push_back(t);
    }
    if (!grid_terms_old)
      std::stable_sort(units.begin(), units.end(), [&](const auto& x, const auto& y) {
        return junits[x.first][x.second].est > junits[y.first][y.second].est;
      });
    exact::parallel_for(units.size(), width, [&](std::size_t u) {
      const std::size_t j = units[u].first;
      GridJob& job = *grid[j];
      if (grid_terms_old) grid_term(f, C.S, job, job.terms[units[u].second], grid_cache, 1);
      else run_unit(f, C.S, job, junits[j][units[u].second], grid_cache);
      if (left[j].fetch_sub(1) != 1) return;
      // the job's last term: its rows, the cache, and its accumulated values freed (the exact rounds rebuild what they need)
      for (std::size_t t = first[j]; t < first[j + 1]; ++t) rows[t] = grid_row(f, C.S, job, t - first[j]);
      job_done[j] = 1;
      write_job(j);
      grid[j].reset();
      std::vector<GridUnit>().swap(junits[j]);
      std::vector<std::unique_ptr<GridGroup>>().swap(jgroups[j]);
    });
    exact::parallel_for(members.size(), width, [&](std::size_t i) {
      const std::size_t t = members[i];
      const std::size_t j = job_of[t];
      if (job_cached[j] || job_done[j]) return;  // read from the cache, or finished with its grid terms above
      if (grid[j]) {  // a grid job without terms
        rows[t] = grid_row(f, C.S, *grid[j], t - first[j]);
      } else {
        const Spec& spec = specs[jobs[j].spec];
        const Space& sp = spaces[jobs[j].space];
        rows[t] = row_of(f, m, ex, plan, C.S, C.gens.at(spec.generator), gens.at(spec.generator).aug, lays[j], spec,
                         sp.basis.members[t - first[j]], sp.grid_a, sp.grid_seed, &term_count[t]);
      }
      if (left[j].fetch_sub(1) == 1) write_job(j);
    });
  };
  if (!fill) {
    std::vector<std::size_t> all(jobs.size());
    std::iota(all.begin(), all.end(), std::size_t{0});
    run_batch(all);
  } else {
    // MQM_ROWS_FILL: the open jobs, most rows first, claimed a batch at a time (about four rows a thread, at most a job a
    // thread) so that other processes take the rest; a job whose multiplier space is not ready here (certified
    // elsewhere and not yet written) waits for a later pass
    std::size_t jobs_here = 0, jobs_waiting = 0, jobs_elsewhere = 0;
    std::vector<std::size_t> open;
    for (std::size_t j = 0; j < jobs.size(); ++j)
      if (!job_cached[j]) open.push_back(j);
    std::stable_sort(open.begin(), open.end(), [&](std::size_t a, std::size_t b) { return first[a + 1] - first[a] > first[b + 1] - first[b]; });
    std::vector<char> tried(jobs.size(), 0);
    for (;;) {
      std::vector<std::size_t> batch;
      std::size_t est = 0;
      for (const std::size_t j : open) {
        if (tried[j]) continue;
        tried[j] = 1;
        if (!spaces[jobs[j].space].ready) {
          ++jobs_waiting;
          continue;
        }
        if (::access(job_path[j].c_str(), F_OK) == 0 || !take_claim(job_path[j])) {
          ++jobs_elsewhere;
          continue;
        }
        if (::access(job_path[j].c_str(), F_OK) == 0) {  // written between the check and the claim
          drop_claim(job_path[j]);
          ++jobs_elsewhere;
          continue;
        }
        claimed[j] = 1;
        batch.push_back(j);
        est += first[j + 1] - first[j];
        if (est >= 4 * static_cast<std::size_t>(width) || batch.size() >= static_cast<std::size_t>(width)) break;
      }
      if (batch.empty()) break;
      try {
        run_batch(batch);
      } catch (...) {
        for (const std::size_t j : batch) drop_claim(job_path[j]);
        throw;
      }
      jobs_here += batch.size();
      for (const std::size_t j : batch) {  // written: nothing of them is needed here any more
        grid[j].reset();
        for (std::size_t t = first[j]; t < first[j + 1]; ++t) std::vector<std::pair<std::int64_t, std::uint64_t>>().swap(rows[t]);
      }
    }
    std::fprintf(stderr, "rows: fill pass: spaces %zu certified here, %zu claimed elsewhere; jobs %zu evaluated here, %zu cached, "
                 "%zu waiting for their space, %zu claimed or written elsewhere; %.1f s\n",
                 spaces_here.load(), spaces_elsewhere.load(), jobs_here, out.jobs_cached, jobs_waiting, jobs_elsewhere,
                 std::chrono::duration<double>(std::chrono::steady_clock::now() - te).count());
    return out;
  }
  // The valley cut, MQM_VALLEY=CUT2[,Q2[,H2]] (plan/valley.h): dropped before the echelon sees them, every relation with
  // a nonzero on a key of growth 2g >= CUT2 (g = #X + #Pi/2; SU(2): moments finite iff g < 9, CUT2 = 18) and every
  // relation whose multiplier has 2g >= Q2 (generator Q) or 2g >= H2 (generator H): the two-sided families (side 0), or
  // with MQM_VALLEY_ALL_SIDES=1 every dynamical family (Q: ward and one_sided; H: stationarity and annihilation). The
  // boundary term of a relation with multiplier O is R^(g(O)-10) for Q and R^(g(O)-11) for H, whichever side the generator
  // stands on, and a one-sided family left whole gives the cut two-sided relations back; so Q2 = 20, H2 = 22 (SU(2) L16
  // without the cut: the relations tie the divergent X^10 moment to finite ones and the SDP is infeasible). Dropping
  // relations is a relaxation; the echelon picks its independent rows among the kept relations only.
  // (From the SU(2) runs' engine; build n55. Builds before read CUT2,ROW2 for the two-sided families and ignored the rest.)
  int valley_cut2 = 0, valley_q2 = 0, valley_h2 = 0;
  const plan::ValleyCut valley = plan::valley_cut();
  std::int64_t valley_dropped = 0;
  std::vector<char> valley_high;
  const auto growth2 = [](const std::string& label) {  // 2g of a sector label "Pi:2,X:8,psi:4"
    int g = 0;
    std::size_t a = 0;
    while (a < label.size()) {
      std::size_t e = label.find(',', a);
      if (e == std::string::npos) e = label.size();
      const std::string tok = label.substr(a, e - a);
      const std::size_t c = tok.find(':');
      if (c != std::string::npos) {
        const std::string name = tok.substr(0, c);
        const int n = std::atoi(tok.c_str() + c + 1);
        if (name == "X") g += 2 * n;
        else if (name == "Pi") g += n;
      }
      a = e + 1;
    }
    return g;
  };
  // MQM_VALLEY_GRAM_ONLY=1 (test): every relation kept; only the positivity rows are cut (Gram, prepare)
  if (valley.cut2 > 0 && !std::getenv("MQM_VALLEY_GRAM_ONLY")) {
    valley_cut2 = valley.cut2, valley_q2 = valley.q2, valley_h2 = valley.h2;
    valley_high.assign(static_cast<std::size_t>(out.keys), 0);
    for (std::size_t s = 0; s < keys.sectors.size(); ++s) {
      if (growth2(keys.sectors[s].label) < valley_cut2) continue;
      const std::int64_t lo = C.S.offset[s], hi = s + 1 < keys.sectors.size() ? C.S.offset[s + 1] : out.keys;
      for (std::int64_t k = lo; k < hi; ++k) valley_high[static_cast<std::size_t>(k)] = 1;
    }
  }
  // the candidates in order (after the valley filter), then accepted chunk by chunk
  struct Candidate {
    std::size_t t, j;
  };
  std::vector<Candidate> cands;
  for (std::size_t j = 0; j < jobs.size(); ++j) {
    const std::size_t si = jobs[j].spec;
    const Space& sp = spaces[jobs[j].space];
    Family& fam = out.families[si];
    const std::string valley_gen = specs[si].generator.substr(0, specs[si].generator.find(' '));  // "H - shift" -> "H"
    const int valley_from = valley_gen == "H" ? valley_h2 : valley_q2;
    const bool valley_multiplier = valley_from > 0 && (valley.all_sides ? valley_gen == "H" || valley_gen == "Q" : specs[si].side == 0) &&
                                   growth2(sp.label) >= valley_from;
    for (std::size_t t = first[j]; t < first[j + 1]; ++t) {
      ++fam.multipliers;
      fam.terms += term_count[t];
      if (valley_cut2 > 0) {
        bool drop = valley_multiplier;
        for (const auto& [k, v] : rows[t])
          if (!drop && v && valley_high[static_cast<std::size_t>(k)]) drop = true;
        if (drop) {
          ++valley_dropped;
          continue;
        }
      }
      if (overlaps) {
        std::vector<std::uint64_t> dense(static_cast<std::size_t>(out.keys), 0);
        for (const auto& [k, v] : rows[t]) dense[static_cast<std::size_t>(k)] = v;
        family_rows[si].push_back(std::move(dense)), family_labels[si].push_back(sp.label);
      }
      cands.push_back(Candidate{t, j});
    }
  }
  {
    const std::size_t kChunk = std::getenv("MQM_ROWS_CHUNK") ? static_cast<std::size_t>(std::strtoull(std::getenv("MQM_ROWS_CHUNK"), nullptr, 10)) : 1024;
    const auto tsel = std::chrono::steady_clock::now();
    for (std::size_t at = 0; at < cands.size(); at += kChunk) {
      const std::size_t end = std::min(cands.size(), at + kChunk);
      std::vector<char> accept(end - at, 0);
      if (echelon_mode != 1) {
        std::vector<const plan::RowSelector::SparseRow*> chunk;
        for (std::size_t c = at; c < end; ++c) chunk.push_back(&rows[cands[c].t]);
        accept = selector.offer(chunk, width);
      }
      if (echelon_mode != 0) {
        for (std::size_t c = at; c < end; ++c) {
          std::vector<std::uint64_t> dense(static_cast<std::size_t>(out.keys), 0);
          for (const auto& [k, v] : rows[cands[c].t]) dense[static_cast<std::size_t>(k)] = v;
          const char got = ech.offer(std::move(dense)) ? 1 : 0;
          if (echelon_mode == 2 && got != accept[c - at])
            throw std::logic_error("rows: the row selector and the echelon differ at candidate " + std::to_string(c));
          accept[c - at] = got;
        }
      }
      for (std::size_t c = at; c < end; ++c) {
        if (!accept[c - at]) continue;
        const std::size_t t = cands[c].t, j = cands[c].j, si = jobs[j].spec;
        const Space& sp = spaces[jobs[j].space];
        out.rows.push_back(std::move(rows[t]));
        recipes.push_back(Recipe{si, sp.aug_counts, sp.basis.members[t - first[j]], sp.grid_a, sp.grid_seed});
        ++out.families[si].rank_gain;
      }
      if (progress && std::chrono::duration<double>(std::chrono::steady_clock::now() - tsel).count() > 30 && (at / kChunk) % 16 == 15)
        std::fprintf(stderr, "rows: %zu of %zu candidates offered, rank %zu, %.0f s\n", end, cands.size(), out.rows.size(),
                     std::chrono::duration<double>(std::chrono::steady_clock::now() - tsel).count());
    }
  }
  for (const Family& fam : out.families) out.rows_generated += fam.multipliers;
  out.evaluate_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - te).count();
  grid.clear();  // every member's accumulated values: the exact rounds rebuild what they need
  rows.clear();
  modp::release_free_memory();
  if (valley_cut2 > 0)
    std::fprintf(stderr, "rows: valley filter 2g >= %d (%s multipliers: Q 2g >= %d, H 2g >= %d): %lld of %lld relations dropped\n",
                 valley_cut2, valley.all_sides ? "all dynamical" : "two-sided", valley_q2, valley_h2, static_cast<long long>(valley_dropped),
                 static_cast<long long>(out.rows_generated));
  if (progress)
    std::fprintf(stderr, "rows: %lld rows evaluated, rank %zu, %.1f s\n", static_cast<long long>(out.rows_generated),
                 out.rows.size(), out.evaluate_seconds);
  out.rank = static_cast<std::int64_t>(out.rows.size());
  if (overlaps) {  // each family's rank alone and every pair's rank together: overlap(a, b) = alone(a) + alone(b) - pair
    const auto rank_of = [&](const std::vector<std::size_t>& fams) {
      modp::Echelon e{&f, static_cast<std::size_t>(out.keys), {}, {}};
      for (const std::size_t a : fams)
        for (const auto& r : family_rows[a]) (void)e.offer(r);
      return static_cast<std::int64_t>(e.rows.size());
    };
    std::vector<std::int64_t> alone(specs.size());
    for (std::size_t a = 0; a < specs.size(); ++a) {
      alone[a] = rank_of({a});
      // per multiplier content, in the family's order: rows and the rank they add to the family's earlier rows
      modp::Echelon e{&f, static_cast<std::size_t>(out.keys), {}, {}};
      std::vector<std::pair<std::string, std::pair<int, int>>> per;
      for (std::size_t i = 0; i < family_rows[a].size(); ++i) {
        if (per.empty() || per.back().first != family_labels[a][i]) per.push_back({family_labels[a][i], {0, 0}});
        ++per.back().second.first;
        if (e.offer(family_rows[a][i])) ++per.back().second.second;
      }
      for (const auto& [label, rg] : per)
        if (rg.first != rg.second)
          std::fprintf(stderr, "  family %zu content %s: rows %d, gain %d\n", a, label.c_str(), rg.first, rg.second);
      std::fprintf(stderr, "family %zu %s %s side %d: rows %zu, rank alone %lld, gain in order %lld\n", a, specs[a].family.c_str(),
                   specs[a].generator.c_str(), specs[a].side, family_rows[a].size(), static_cast<long long>(alone[a]),
                   static_cast<long long>(out.families[a].rank_gain));
    }
    for (std::size_t a = 0; a < specs.size(); ++a)
      for (std::size_t b = a + 1; b < specs.size(); ++b) {
        const std::int64_t both = rank_of({a, b});
        std::fprintf(stderr, "families %zu+%zu: rank together %lld, overlap %lld\n", a, b, static_cast<long long>(both),
                     static_cast<long long>(alone[a] + alone[b] - both));
      }
    for (std::size_t a = 0; a < specs.size(); ++a) {
      std::vector<std::size_t> others;
      for (std::size_t b = 0; b < specs.size(); ++b)
        if (b != a) others.push_back(b);
      const std::int64_t without = rank_of(others);
      std::fprintf(stderr, "family %zu: rank of the others %lld, so it adds %lld to them\n", a, static_cast<long long>(without),
                   static_cast<long long>(out.rank - without));
    }
  }
  if (std::getenv("MQM_DEBUG_ROWS")) {  // profiling: the evaluation work per sector at the first prime (CPU seconds)
    for (std::size_t s = 0; s < keys.sectors.size(); ++s) {
      const plan::PivotBasis& pv = *C.S.pivots[s];
      if (pv.prof.calls == 0) continue;
      double sum = 0, mx = 0;
      for (const plan::Monomial& q : pv.pivots()) sum += plan::arrangements(q), mx = std::max(mx, plan::arrangements(q));
      std::fprintf(stderr, "rows sector %s: arrangements %.0f (max %.0f), r %zu, pivots %zu, points %zu, calls %llu, compile %.3f s, pivots %.3f s, points %.3f s\n",
                   keys.sectors[s].label.c_str(), sum, mx, keys.sectors[s].members.size(), pv.pivots().size(),
                   pv.point_indices().size(), static_cast<unsigned long long>(pv.prof.calls.load()),
                   pv.prof.compile_ns.load() * 1e-9, pv.prof.pivot_ns.load() * 1e-9, pv.prof.point_ns.load() * 1e-9);
    }
  }

  // exact rows: the independent rows again modulo further primes (the same multipliers, so the same operators; their
  // coordinates on the keys are basis-intrinsic rationals) until every coordinate reconstructs unchanged by one more
  // prime (docs/ROWS.md "Exactness"). The test is per row: a row that one more prime leaves unchanged is final and is not
  // evaluated again (measured SU(3) L10: a few rows needed 6+ primes, and every round re-evaluated all 2722 rows, ~58 s)
  const auto tx = std::chrono::steady_clock::now();
  const std::size_t R = out.rows.size();
  std::vector<std::map<std::int64_t, std::vector<std::uint64_t>>> residues(R);  // row -> key -> residue per prime
  std::vector<std::uint64_t> primes{f.p};  // a row still open has a residue modulo every one of them
  for (std::size_t i = 0; i < R; ++i)
    for (const auto& [k, v] : out.rows[i]) residues[i][k] = {v};
  // a mixed generator's rows (X = X0 + i X1): A and B apart, each of rational coordinates, from the first prime on
  std::vector<std::map<std::int64_t, std::vector<std::uint64_t>>> residues_b(R);
  std::vector<char> mixed_row(R, 0);
  for (std::size_t i = 0; i < R; ++i) mixed_row[i] = C.gens.at(specs[recipes[i].spec].generator).mixed ? 1 : 0;
  out.exact_rows.assign(R, {});
  std::vector<char> final_row(R, 0);
  std::size_t open = R, bits = 0;
  // the per-item cache (Input::cache_dir) for the exact rows: per recipe (family, content, multiplier draw), its exact
  // coordinates as text lines "sector label, index in the sector, value"; a row read here is final, never evaluated
  std::vector<std::string> exact_path(R);
  if (!in.cache_dir.empty()) {
    for (std::size_t i = 0; i < R; ++i) {
      const Recipe& rc = recipes[i];
      const Spec& spec = specs[rc.spec];
      std::string key = cache_ident + "|exact|" + spec.family + '|' + spec.generator + '|' + std::to_string(spec.side) + '|' +
                        std::to_string(spec.parity) + '|' + std::to_string(rc.multiplier) + '|' + std::to_string(rc.grid_a) + '|' +
                        std::to_string(rc.grid_seed) + '|';
      for (const int c : rc.aug_counts) key += std::to_string(c) + ',';
      char hex[17];
      std::snprintf(hex, sizeof hex, "%016llx", static_cast<unsigned long long>(fnv64(key)));
      exact_path[i] = in.cache_dir + "/exactrow_" + hex + ".txt";
      // 2026-12-01: MQM_EXACT_REDO=1, every exact row settled afresh, neither read from nor written to the
      // item cache (benchmarks of the exact rounds against a filled cache)
      static const bool exact_redo = std::getenv("MQM_EXACT_REDO") != nullptr;
      if (exact_redo) {
        exact_path[i].clear();
        continue;
      }
      std::string text;
      if (!read_whole(exact_path[i], text)) continue;
      std::vector<std::pair<std::int64_t, exact::QI>> row;
      // SU(4) runs: MQMEXACT2 only, each line's label as "label#basis hash" (basis_hash), checked against this run's keys
      bool ok = text.compare(0, 10, "MQMEXACT2\t") == 0;
      std::size_t at = ok ? text.find('\n') : std::string::npos, n = ok ? std::stoull(text.substr(10)) : 0;
      while (ok && at != std::string::npos && row.size() < n) {
        const std::size_t b = at + 1, e = text.find('\n', b);
        if (e == std::string::npos) break;
        const std::size_t t1 = text.find('\t', b), t2 = t1 == std::string::npos ? t1 : text.find('\t', t1 + 1);
        if (t2 == std::string::npos || t2 > e) {
          ok = false;
          break;
        }
        const std::string field = text.substr(b, t1 - b);
        const std::size_t hash_at = field.rfind('#');
        const auto it = hash_at == std::string::npos ? C.S.index.end() : C.S.index.find(field.substr(0, hash_at));
        if (it == C.S.index.end() ||
            sector_hash[it->second] != std::stoull(field.substr(hash_at + 1), nullptr, 16)) {
          ok = false;
          break;
        }
        row.emplace_back(C.S.offset[it->second] + std::stoll(text.substr(t1 + 1, t2 - t1 - 1)), exact::QI::parse(text.substr(t2 + 1, e - t2 - 1)));
        at = e;
      }
      if (!ok || row.size() != n) continue;
      std::sort(row.begin(), row.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
      out.exact_rows[i] = std::move(row);
      final_row[i] = 1, --open, ++out.exact_cached;
      exact_path[i].clear();  // nothing to write back
    }
  }
  // MQM_ROWS_EXACT_SHARD=i/n (2026-11-27: SU(3) L12's exact rounds, 32,936 open rows, would take about a day
  // on one process): this process settles only shard i of the rows, writes them into the item cache as they settle and
  // stops before the payload. The shards are drawn over ALL rows, cached or not (so processes started at different times
  // agree): every grid content (spec, contents) whole, the other rows one by one, largest first, each to the least loaded
  // shard. A row settles independently of the others, so the shards and then one normal run (every row read from the
  // cache) give the normal run's payload.
  int shard_i = -1, shard_n = 0;
  if (const char* sh = std::getenv("MQM_ROWS_EXACT_SHARD")) {
    if (std::sscanf(sh, "%d/%d", &shard_i, &shard_n) != 2 || shard_n < 1 || shard_i < 0 || shard_i >= shard_n)
      throw std::runtime_error(std::string("MQM_ROWS_EXACT_SHARD: want i/n with 0 <= i < n, got ") + sh);
    std::map<std::pair<std::size_t, std::vector<int>>, std::vector<std::size_t>> groups;
    std::vector<std::vector<std::size_t>> units;
    for (std::size_t i = 0; i < R; ++i) {
      if (!mixed_row[i] && recipes[i].grid_a >= 0) groups[{recipes[i].spec, recipes[i].aug_counts}].push_back(i);
      else units.push_back({i});
    }
    for (auto& [key, idx] : groups) units.push_back(std::move(idx));
    std::stable_sort(units.begin(), units.end(), [](const auto& a, const auto& b) {
      return a.size() != b.size() ? a.size() > b.size() : a.front() < b.front();
    });
    std::vector<std::size_t> load(static_cast<std::size_t>(shard_n), 0), mine_open(static_cast<std::size_t>(shard_n), 0);
    std::vector<char> mine(R, 0);
    std::size_t biggest = 0;
    for (const auto& u : units) {
      const std::size_t s = static_cast<std::size_t>(std::min_element(load.begin(), load.end()) - load.begin());
      load[s] += u.size();
      for (std::size_t i : u) mine_open[s] += final_row[i] ? 0 : 1;
      if (static_cast<int>(s) == shard_i)
        for (std::size_t i : u) mine[i] = 1;
      biggest = std::max(biggest, u.size());
    }
    for (std::size_t i = 0; i < R; ++i)
      if (!final_row[i] && !mine[i]) final_row[i] = 1, --open, exact_path[i].clear();  // another shard's row: not here
    std::string loads;
    for (int s = 0; s < shard_n; ++s)
      loads += (s ? " " : "") + std::to_string(load[static_cast<std::size_t>(s)]) + "/" + std::to_string(mine_open[static_cast<std::size_t>(s)]);
    std::fprintf(stderr, "exact shard %d/%d: %zu open rows here; %zu units (largest %zu rows); rows/open per shard: %s\n",
                 shard_i, shard_n, open, units.size(), biggest, loads.c_str());
  }
  // a mixed generator's rows: their first prime's A and B parts (open rows only: a cached row is final)
  exact::parallel_for(R, width, [&](std::size_t i) {
    if (!mixed_row[i] || final_row[i]) return;
    const Recipe& rc = recipes[i];
    const Spec& spec = specs[rc.spec];
    const PerGenerator& g = gens.at(spec.generator);
    const plan::SectorLayout lay = plan::sector_layout(g.aug, rc.aug_counts);
    residues[i].clear();
    for (int part = 0; part < 2; ++part)
      for (const auto& [k, v] : row_of(f, m, ex, plan, C.S, C.gens.at(spec.generator), g.aug, lay, spec, rc.multiplier,
                                       rc.grid_a, rc.grid_seed, nullptr, part))
        (part == 0 ? residues[i] : residues_b[i])[k] = {v};
  });
  // an exact row into the item cache as soon as it settles (every stage cached as it goes; SU(2) L14: the 5,699 exact
  // rows took ~30 min of rounds and were written after the last one)
  const auto write_exact = [&](std::size_t i) {
    if (exact_path[i].empty()) return;
    std::string o = "MQMEXACT2\t" + std::to_string(out.exact_rows[i].size()) + '\n';
    for (const auto& [k, v] : out.exact_rows[i]) {
      const std::size_t s = static_cast<std::size_t>(std::upper_bound(C.S.offset.begin(), C.S.offset.end(), k) - C.S.offset.begin() - 1);
      char hh[17];
      std::snprintf(hh, sizeof hh, "%016llx", static_cast<unsigned long long>(sector_hash[s]));
      o += keys.sectors[s].label + '#' + hh + '\t' + std::to_string(k - C.S.offset[s]) + '\t' + v.str() + '\n';
    }
    write_whole(exact_path[i], o);
    exact_path[i].clear();  // written
  };
  std::uint64_t below = f.p;
  for (int round = 0; round < 64 && open; ++round) {
    modp::release_free_memory();  // the previous prime's context and grid jobs
    const Fp fk = modp::make_field(below);
    below = fk.p;
    const auto tctx = std::chrono::steady_clock::now();
    Context Ck = make_context(fk, plan, keys, m, ex, specs, in.seed, false, width, &C);
    if (std::getenv("MQM_DEBUG_ROWS") || progress)
      std::fprintf(stderr, "exact round %d: %zu open rows, context %.3f s\n", round, open,
                   std::chrono::duration<double>(std::chrono::steady_clock::now() - tctx).count());
    std::vector<std::vector<std::pair<std::int64_t, std::uint64_t>>> rows(R), rows_b(R);
    // grid recipes by content (spec, content): their open members' rows at once, as in the first pass
    std::map<std::pair<std::size_t, std::vector<int>>, std::vector<std::size_t>> by_content;
    for (std::size_t i = 0; i < R; ++i)
      if (!final_row[i] && !mixed_row[i] && recipes[i].grid_a >= 0) by_content[{recipes[i].spec, recipes[i].aug_counts}].push_back(i);
    // the contents side by side (each its own job and its own rows; their inner loops take the idle workers). One
    // after another before 2026-11-24: measured SU(2) L15 on 64 threads, two threads busy through the exact rounds,
    // a content's job being built on one thread before its terms were shared out. MQM_ROWS_EXACT_SERIAL=1: as before.
    std::vector<const std::vector<std::size_t>*> content_rows;
    for (const auto& [key, idx] : by_content) content_rows.push_back(&idx);
    static const bool exact_serial = std::getenv("MQM_ROWS_EXACT_SERIAL") != nullptr;
    // 2026-12-01: MQM_DEBUG_EXACT_TIME=1, per round the wall time of its phases and per content the time
    // of building its job, its terms and its rows
    static const bool exact_time = std::getenv("MQM_DEBUG_EXACT_TIME") != nullptr;
    const auto tr0 = std::chrono::steady_clock::now();
    exact::parallel_for(content_rows.size(), exact_serial ? 1 : width, [&](std::size_t c) {
      const auto tc0 = std::chrono::steady_clock::now();
      const std::vector<std::size_t>& idx = *content_rows[c];
      const Recipe& r0 = recipes[idx.front()];
      const Spec& spec = specs[r0.spec];
      const PerGenerator& g = gens.at(spec.generator);
      std::vector<std::uint64_t> members;
      for (std::size_t i : idx) members.push_back(recipes[i].multiplier);
      GridJob job = grid_job(fk, m, ex, plan, Ck.gens.at(spec.generator), g.aug, plan::sector_layout(g.aug, r0.aug_counts),
                             spec, r0.grid_a, r0.grid_seed, members);
      const auto tc1 = std::chrono::steady_clock::now();
      if (grid_terms_old) {
        exact::parallel_for(job.terms.size(), width, [&](std::size_t k) { grid_term(fk, Ck.S, job, job.terms[k], grid_cache, 1); });
      } else {  // 2026-12-01: by target sector and pivot block, largest units first (plan_groups)
        std::vector<std::unique_ptr<GridGroup>> gg;
        std::vector<GridUnit> us = plan_groups(fk, Ck.S, job, grid_cache, gg);
        std::stable_sort(us.begin(), us.end(), [](const GridUnit& x, const GridUnit& y) { return x.est > y.est; });
        exact::parallel_for(us.size(), width, [&](std::size_t k) { run_unit(fk, Ck.S, job, us[k], grid_cache); });
      }
      const auto tc2 = std::chrono::steady_clock::now();
      exact::parallel_for(idx.size(), width, [&](std::size_t k) { rows[idx[k]] = grid_row(fk, Ck.S, job, k); });
      if (exact_time) {
        const auto tc3 = std::chrono::steady_clock::now();
        std::string label;
        for (const int x : r0.aug_counts) label += std::to_string(x) + ',';
        std::fprintf(stderr, "exact content: round %d %s side %d counts %s: %zu rows, parts %zu x %zu, %zu terms; build %.2f s, terms %.2f s, rows %.2f s (start %.1f s)\n",
                     round, spec.generator.c_str(), spec.side, label.c_str(), idx.size(), job.pa.size(), job.pb.size(),
                     job.terms.size(), std::chrono::duration<double>(tc1 - tc0).count(),
                     std::chrono::duration<double>(tc2 - tc1).count(), std::chrono::duration<double>(tc3 - tc2).count(),
                     std::chrono::duration<double>(tc0 - tr0).count());
      }
    });
    const auto tr1 = std::chrono::steady_clock::now();
    auto work = [&](std::size_t i) {
      const Recipe& rc = recipes[i];
      if (final_row[i] || (rc.grid_a >= 0 && !mixed_row[i])) return;
      const Spec& spec = specs[rc.spec];
      const PerGenerator& g = gens.at(spec.generator);
      const plan::SectorLayout lay = plan::sector_layout(g.aug, rc.aug_counts);
      if (!mixed_row[i]) {
        rows[i] = row_of(fk, m, ex, plan, Ck.S, Ck.gens.at(spec.generator), g.aug, lay, spec, rc.multiplier, rc.grid_a,
                         rc.grid_seed, nullptr);
        return;
      }
      rows[i] = row_of(fk, m, ex, plan, Ck.S, Ck.gens.at(spec.generator), g.aug, lay, spec, rc.multiplier, rc.grid_a,
                       rc.grid_seed, nullptr, 0);
      rows_b[i] = row_of(fk, m, ex, plan, Ck.S, Ck.gens.at(spec.generator), g.aug, lay, spec, rc.multiplier, rc.grid_a,
                         rc.grid_seed, nullptr, 1);
    };
    exact::parallel_for(R, width, work);
    const auto tr2 = std::chrono::steady_clock::now();
    primes.push_back(fk.p);
    // reconstruct every open row from scratch over all primes so far, and compare with the previous round
    std::vector<std::size_t> active;
    for (std::size_t i = 0; i < R; ++i)
      if (!final_row[i]) active.push_back(i);
    std::vector<char> settled(active.size(), 0);
    std::vector<std::size_t> row_bits(active.size(), 0);
    static const bool debug_exact = std::getenv("MQM_DEBUG_ROWS") != nullptr;
    std::vector<std::vector<std::int64_t>> changed(active.size());  // profiling: the keys whose value moved this round
    exact::parallel_for(active.size(), width, [&](std::size_t t) {
      const std::size_t i = active[t];
      // one part's residues extended by this prime, and its reconstruction over every prime so far
      const auto part = [&](std::map<std::int64_t, std::vector<std::uint64_t>>& res,
                            const std::vector<std::pair<std::int64_t, std::uint64_t>>& now, std::map<std::int64_t, exact::Rational>& value) {
        for (auto& [k, rs] : res) rs.push_back(0);
        for (const auto& [k, v] : now) {
          auto& rs = res[k];
          if (rs.size() < primes.size()) rs.assign(primes.size(), 0);  // a key absent modulo the earlier primes
          rs.back() = v;
        }
        exact::Multimodular mm(res.size());
        for (std::size_t q = 0; q < primes.size(); ++q) {
          std::vector<std::uint64_t> v;
          for (const auto& [k, rs] : res) v.push_back(rs[q]);
          mm.add(primes[q], v);
        }
        std::size_t j = 0;
        for (const auto& [k, rs] : res) {
          if (!mm.values()[j].is_zero()) value[k] = mm.values()[j];
          ++j;
        }
        row_bits[t] = std::max(row_bits[t], mm.max_bits());
        return mm.stable();  // reconstructed, and unchanged by the prime just added (a row of small height: 2 primes)
      };
      std::map<std::int64_t, exact::Rational> re, im;
      settled[t] = part(residues[i], rows[i], re);
      if (mixed_row[i]) settled[t] = part(residues_b[i], rows_b[i], im) && settled[t];
      std::map<std::int64_t, exact::QI> merged;
      for (const auto& [k, v] : re) merged[k] = exact::QI(v);
      // TEMP experiment (local/d6-excited): MQM_MIXED_MERGE=plus|minus merges a mixed row as A + B or A - B (real)
      // instead of A + i B
      static const char* mm_env = std::getenv("MQM_MIXED_MERGE");
      static const int mm = !mm_env ? 0 : std::string(mm_env) == "plus" ? 1 : std::string(mm_env) == "minus" ? -1 : 0;
      for (const auto& [k, v] : im) {
        const exact::Rational a0 = merged.count(k) ? merged[k].re() : exact::Rational(0);
        if (mm == 0) merged[k] = exact::QI(a0, v);
        else merged[k] = exact::QI(mm > 0 ? a0 + v : a0 - v);
      }
      std::vector<std::pair<std::int64_t, exact::QI>> exact_row(merged.begin(), merged.end());
      if (debug_exact && !settled[t]) {
        std::map<std::int64_t, exact::QI> before(out.exact_rows[i].begin(), out.exact_rows[i].end());
        for (const auto& [k, v] : exact_row) {
          auto it = before.find(k);
          if (it == before.end() || !(it->second == v)) changed[t].push_back(k);
        }
      }
      out.exact_rows[i] = std::move(exact_row);
    });
    if (exact_time) {
      const auto tr3 = std::chrono::steady_clock::now();
      std::size_t now_settled = 0, max_bits = 0;
      for (std::size_t t = 0; t < active.size(); ++t) now_settled += settled[t] ? 1 : 0, max_bits = std::max(max_bits, row_bits[t]);
      std::fprintf(stderr, "exact round %d time: grid contents %.1f s (%zu), other rows %.1f s, reconstruction %.1f s; %zu of %zu open rows settle, %zu bits at most\n",
                   round, std::chrono::duration<double>(tr1 - tr0).count(), content_rows.size(),
                   std::chrono::duration<double>(tr2 - tr1).count(), std::chrono::duration<double>(tr3 - tr2).count(),
                   now_settled, active.size(), max_bits);
    }
    if (debug_exact) {  // the sectors of the moving keys
      std::map<std::size_t, std::pair<std::size_t, std::size_t>> per;  // sector -> (open rows touching, moving keys)
      for (std::size_t t = 0; t < active.size(); ++t) {
        std::set<std::size_t> seen_s;
        for (std::int64_t k : changed[t]) {
          const std::size_t s = static_cast<std::size_t>(
              std::upper_bound(C.S.offset.begin(), C.S.offset.end(), k) - C.S.offset.begin() - 1);
          ++per[s].second;
          if (seen_s.insert(s).second) ++per[s].first;
        }
      }
      for (const auto& [s, v] : per)
        std::fprintf(stderr, "exact round %d: sector %s (%s): %zu open rows move there, %zu keys\n", round,
                     keys.sectors[s].label.c_str(), C.S.dual[s] ? "dual" : "members", v.first, v.second);
    }
    for (std::size_t t = 0; t < active.size(); ++t) {
      bits = std::max(bits, row_bits[t]);
      if (settled[t]) {
        final_row[active[t]] = 1, --open, residues[active[t]].clear(), residues_b[active[t]].clear();
        write_exact(active[t]);
      }
    }
    out.exact_primes = static_cast<int>(primes.size());
    out.exact_bits = static_cast<int>(bits);
  }
  if (open) throw std::runtime_error("rows: the exact rows did not stabilise within 64 primes");
  for (std::size_t i = 0; i < R; ++i) write_exact(i);  // any not written yet (none expected)
  out.exact_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - tx).count();
  if (shard_n > 0) {  // MQM_ROWS_EXACT_SHARD: this shard's rows are in the item cache; no payload from a shard
    std::fprintf(stderr, "exact shard %d/%d done: %d primes, %d bits, %.1f s; stopping (no payload)\n", shard_i, shard_n,
                 out.exact_primes, out.exact_bits, out.exact_seconds);
    std::fflush(stderr);
    std::fflush(stdout);
    std::_Exit(0);
  }

  std::string fams = "family\tgenerator\tside\tcontents\tmultipliers\trank_gain\n";
  for (const Family& fa : out.families)
    fams += fa.name + '\t' + fa.generator + '\t' + std::to_string(fa.side) + '\t' + std::to_string(fa.contents) + '\t' +
            std::to_string(fa.multipliers) + '\t' + std::to_string(fa.rank_gain) + '\n';
  // the keys with imaginary moments (plan::imaginary_keys) read as i times real ones: their coefficients times i
  {
    const std::vector<char> imag = plan::imaginary_keys(plan, keys, C.S.reduced);
    for (auto& row : out.exact_rows)
      for (auto& [k, v] : row)
        if (static_cast<std::size_t>(k) < imag.size() && imag[static_cast<std::size_t>(k)]) v = v * exact::QI::i();
    out.imaginary_keys = static_cast<std::int64_t>(std::count(imag.begin(), imag.end(), 1));
    std::fprintf(stderr, "rows: %lld of %zu keys with imaginary moments (coefficients times i)\n", static_cast<long long>(out.imaginary_keys), imag.size());
  }
  std::string exact = "row\tkey\tvalue\n";
  for (std::size_t i = 0; i < out.exact_rows.size(); ++i)
    for (const auto& [k, v] : out.exact_rows[i]) exact += std::to_string(i) + '\t' + std::to_string(k) + '\t' + v.str() + '\n';
  // each sector's key coordinates: `dual` (the dual basis of the monomial probes listed, in key order, a coordinate being
  // i^-e(q) times the coefficient at probe q, plan::component_phases, then values at the rational points listed
  // (plan::rational_points of point_seed); components by `.`, letters by `/`, monomials by
  // `,`, as the keys' pivots) or `members` (the keys step's members)
  std::string coordinates = "label\tkeys\tcoordinates\tprobes\tpoints\tpoint_seed\n";
  for (std::size_t s = 0; s < keys.sectors.size(); ++s) {
    std::string list;
    if (C.S.dual[s]) {
      const std::vector<plan::Monomial>& qs = C.S.pivots[s]->pivots();
      for (std::size_t q = 0; q < qs.size(); ++q) {
        if (q) list += ',';
        for (std::size_t L = 0; L < qs[q].comps.size(); ++L) {
          if (L) list += '/';
          for (std::size_t k = 0; k < qs[q].comps[L].size(); ++k) {
            if (k) list += '.';
            list += std::to_string(qs[q].comps[L][k]);
          }
        }
      }
    }
    std::string pts;
    if (C.S.dual[s])
      for (std::size_t q = 0; q < C.S.pivots[s]->point_indices().size(); ++q) {
        if (q) pts += ',';
        pts += std::to_string(C.S.pivots[s]->point_indices()[q]);
      }
    coordinates += keys.sectors[s].label + '\t' + std::to_string(C.S.reduced[s]) + '\t' + (C.S.dual[s] ? "dual" : "members") + '\t' + list + '\t' + pts + '\t' +
                   std::to_string(plan::sector_seed(keys.seed, keys.sectors[s].label)) + '\n';
  }
  std::string gate = "quantity\tkind\tvalue\n";
  gate += "keys_total\texact\t" + std::to_string(out.keys) + '\n';
  gate += "rows_rank\texact\t" + std::to_string(out.rank) + '\n';
  plan::put_section(out.payload, "field", "key\tvalue\nprime\t" + std::to_string(f.p) + '\n');
  plan::put_section(out.payload, "families", fams);
  plan::put_section(out.payload, "exact", exact);
  plan::put_section(out.payload, "coordinates", coordinates);
  plan::put_section(out.payload, "rows", gate);
  return out;
}

}  // namespace mqm::steps::rows
