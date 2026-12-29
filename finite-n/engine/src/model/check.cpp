// The checks of step 1 (model/check.h; docs/DESIGN.md §5.2, §5.3, §14 step 1; docs/MODEL_FORMAT.md §6, §10).
//
// Every check works on the graded Weyl symbols of the expansion (model/expand.h):
//   - closure: the graded commutator of the components of the two operators (WeylAlgebra::graded_commutator), against
//     the expanded right side, for every value of the open indices;
//   - Hermiticity: WeylAlgebra::dagger of every declared operator and observable, and the brackets against the dagger
//     signs;
//   - symmetries: each declared symmetry is a linear map on the letter components. A unitary or antiunitary map is
//     substituted into each symbol; a continuous one (a U(1) charge, a generator of a group factor acting through the
//     representations of the letters) acts as a derivation. Linear canonical maps act on Weyl symbols by substitution,
//     so both are exact. Generators named by operators act by graded commutators (§10.10). Each is checked against the
//     brackets, the Hermitian conjugate, H, and the spans of the supercharges and of the gauge and flavour generators.
//     Spans are taken over constants, so membership holds identically in the symbolic parameters;
//   - audit (DESIGN §5.3): the derivations that preserve the brackets are parametrised exactly: by the quadratic
//     symbols when the brackets are nondegenerate (a derivation [J, .] preserves them by the Jacobi identity),
//     otherwise by all linear maps, with the bracket conditions as rows. Their real form (commuting with the Hermitian
//     conjugate) has one real unknown per complex one. The conditions on H, the gauge generators and the supercharges at the audit point
//     are rows of one sparse system over Q, built term by term and stage by stage. The rank modulo a prime bounds its
//     solution space from above; any subset of the rows gives a valid bound, so the stages stop as soon as the bound
//     equals the certified dimension.
#include "model/check.h"

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <map>
#include <mutex>
#include <optional>
#include <set>
#include <span>
#include <stdexcept>
#include <string>
#include <thread>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

#include "algebra/components.h"
#include "algebra/weyl.h"
#include "exact/dense.h"
#include "exact/param_poly.h"
#include "exact/qi.h"
#include "exact/rational.h"
#include "exact/sparse.h"
#include "group/group.h"
#include "model/parse.h"
#include "tensor/basis.h"

namespace mqm::model {

namespace {

using algebra::ComponentTable;
using algebra::Monomial;
using algebra::Symbol;
using algebra::WeylAlgebra;
using exact::Exponents;
using exact::ParamPoly;
using exact::QI;
using exact::Rational;
using SymTerm = std::pair<Monomial, ParamPoly>;

// ---------------------------------------------------------------------------------------------------------------------
// Threads
// ---------------------------------------------------------------------------------------------------------------------

// Runs body(0), ..., body(count - 1) on up to `threads` threads. Each call writes only its own results, so nothing
// depends on the thread count. The first exception is rethrown once every thread has finished.
template <class Body>
void parallel_for(int threads, std::size_t count, Body&& body) {
  const std::size_t workers = std::min<std::size_t>(static_cast<std::size_t>(std::max(threads, 1)), count);
  if (workers <= 1) {
    for (std::size_t i = 0; i < count; ++i) body(i);
    return;
  }
  std::atomic<std::size_t> next{0};
  std::exception_ptr error;
  std::mutex lock;
  auto work = [&]() {
    try {
      for (;;) {
        const std::size_t i = next.fetch_add(1);
        if (i >= count) break;
        body(i);
      }
    } catch (...) {
      const std::lock_guard<std::mutex> hold(lock);
      if (!error) error = std::current_exception();
      next.store(count);
    }
  };
  std::vector<std::thread> pool;
  pool.reserve(workers - 1);
  for (std::size_t t = 1; t < workers; ++t) pool.emplace_back(work);
  work();
  for (std::thread& th : pool) th.join();
  if (error) std::rethrow_exception(error);
}

// ---------------------------------------------------------------------------------------------------------------------
// Text
// ---------------------------------------------------------------------------------------------------------------------

std::string mono_text(const ComponentTable& t, const Monomial& m) {
  std::string s;
  for (const auto& [c, e] : m.bosons) {
    if (!s.empty()) s += ' ';
    s += t.describe(c);
    if (e > 1) s += "^" + std::to_string(e);
  }
  for (const std::uint32_t f : m.fermions) {
    if (!s.empty()) s += ' ';
    s += t.describe(f);
  }
  return s.empty() ? std::string("1") : s;
}

std::vector<int> unflatten(std::size_t flat, const std::vector<int>& dims) {
  std::vector<int> idx(dims.size(), 0);
  for (std::size_t k = dims.size(); k-- > 0;) {
    const auto d = static_cast<std::size_t>(dims[k]);
    idx[k] = static_cast<int>(flat % d);
    flat /= d;
  }
  return idx;
}

// "Q[3]", "M[2,5]", or the name alone for an operator without open indices; 1-based.
std::string indexed(const std::string& name, const std::vector<int>& dims, std::size_t flat) {
  if (dims.empty()) return name;
  const std::vector<int> idx = unflatten(flat, dims);
  std::string s = name + "[";
  for (std::size_t k = 0; k < idx.size(); ++k) {
    if (k > 0) s += ',';
    s += std::to_string(idx[k] + 1);
  }
  return s + "]";
}

std::string difference_text(const ComponentTable& t, const exact::ParamSpace& space, const Symbol& d) {
  const auto& [m, p] = d.terms().front();
  return "they differ in " + std::to_string(d.terms().size()) + " term(s), the first " + mono_text(t, m) +
         " with coefficient " + p.str(space);
}

// ---------------------------------------------------------------------------------------------------------------------
// Linear maps on the letter components
// ---------------------------------------------------------------------------------------------------------------------

// A linear form on the components: (component, coefficient), components increasing, no zero coefficient.
using Form = std::vector<std::pair<std::uint32_t, QI>>;

void normalize(Form& f) {
  std::sort(f.begin(), f.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
  Form out;
  out.reserve(f.size());
  for (auto& [c, v] : f) {
    if (!out.empty() && out.back().first == c) {
      out.back().second += v;
    } else {
      out.emplace_back(c, std::move(v));
    }
  }
  out.erase(std::remove_if(out.begin(), out.end(), [](const auto& x) { return x.second.is_zero(); }), out.end());
  f = std::move(out);
}

// The image of every component; an empty form is zero.
struct LinMap {
  std::vector<Form> image;
};

LinMap identity_map(std::uint32_t n) {
  LinMap m;
  m.image.resize(n);
  for (std::uint32_t c = 0; c < n; ++c) m.image[c].emplace_back(c, QI(1));
  return m;
}

bool is_zero_map(const LinMap& m) {
  return std::all_of(m.image.begin(), m.image.end(), [](const Form& f) { return f.empty(); });
}

// sum_k a_k m_k
LinMap combine(const std::vector<LinMap>& maps, const std::vector<QI>& a, std::uint32_t n) {
  LinMap out;
  out.image.resize(n);
  for (std::size_t k = 0; k < maps.size(); ++k) {
    if (a[k].is_zero()) continue;
    for (std::uint32_t c = 0; c < n; ++c) {
      for (const auto& [d, v] : maps[k].image[c]) out.image[c].emplace_back(d, a[k] * v);
    }
  }
  for (Form& f : out.image) normalize(f);
  return out;
}

// The derivation D applied to a symbol: sum over the components c of (D c) d/dc, with the graded signs of the fermions.
// For a linear canonical map this is its action on Weyl symbols exactly.
Symbol apply_derivation(const Symbol& f, const LinMap& D) {
  std::vector<SymTerm> out;
  for (const auto& [m, a] : f.terms()) {
    for (std::size_t i = 0; i < m.bosons.size(); ++i) {
      const auto [c, e] = m.bosons[i];
      for (const auto& [d, beta] : D.image[c]) {
        Monomial r = m;
        r.bosons[i].second -= 1;
        r.bosons.emplace_back(d, 1);
        ParamPoly q = a;
        q *= ParamPoly(beta * QI(static_cast<long>(e)));
        out.emplace_back(std::move(r), std::move(q));
      }
    }
    for (std::size_t i = 0; i < m.fermions.size(); ++i) {
      for (const auto& [d, beta] : D.image[m.fermions[i]]) {
        Monomial r = m;
        r.fermions[i] = d;   // Symbol::from_terms reorders with the sign of the permutation, and drops a repeat
        ParamPoly q = a;
        q *= ParamPoly(beta);
        out.emplace_back(std::move(r), std::move(q));
      }
    }
  }
  return Symbol::from_terms(std::move(out));
}

// The automorphism S substituted into a symbol; an antilinear one also conjugates the coefficients of the symbol.
Symbol apply_automorphism(const Symbol& f, const LinMap& S, bool antilinear) {
  struct Part {
    Monomial m;
    QI c;
  };
  std::vector<SymTerm> out;
  std::vector<Part> parts, next;
  for (const auto& [m, a] : f.terms()) {
    parts.assign(1, Part{Monomial{}, QI(1)});
    auto multiply = [&](std::uint32_t c, bool fermion) {
      next.clear();
      for (const Part& p : parts) {
        for (const auto& [d, beta] : S.image[c]) {
          Part q = p;
          if (fermion) {
            q.m.fermions.push_back(d);
          } else {
            q.m.bosons.emplace_back(d, 1);
          }
          q.c *= beta;
          next.push_back(std::move(q));
        }
      }
      parts.swap(next);
    };
    for (const auto& [c, e] : m.bosons) {
      for (std::uint32_t k = 0; k < e; ++k) multiply(c, false);
    }
    for (const std::uint32_t c : m.fermions) multiply(c, true);
    const ParamPoly coef = antilinear ? a.conj() : a;
    for (Part& p : parts) {
      ParamPoly q = coef;
      q *= ParamPoly(p.c);
      out.emplace_back(std::move(p.m), std::move(q));
    }
  }
  return Symbol::from_terms(std::move(out));
}

enum class MapKind { linear, antilinear, derivation };

Symbol image_of(const Symbol& s, const LinMap& m, MapKind kind) {
  return kind == MapKind::derivation ? apply_derivation(s, m) : apply_automorphism(s, m, kind == MapKind::antilinear);
}

// The brackets the map does not preserve, as (a, b, defect): for an automorphism [S a, S b} - [a, b} (conjugated for
// an antilinear one), for a derivation [D a, b} + [a, D b}.
std::vector<std::tuple<std::uint32_t, std::uint32_t, QI>> bracket_defects(const ComponentTable& t, const LinMap& S,
                                                                          MapKind kind, bool first_only) {
  const std::uint32_t n = t.size();
  std::vector<std::vector<std::pair<std::uint32_t, QI>>> pre(n);   // pre[e]: the (b, beta) with beta e in S b
  for (std::uint32_t b = 0; b < n; ++b) {
    for (const auto& [e, beta] : S.image[b]) pre[e].emplace_back(b, beta);
  }
  std::vector<std::tuple<std::uint32_t, std::uint32_t, QI>> out;
  std::vector<QI> acc(n);
  std::vector<char> touched(n, 0);
  std::vector<std::uint32_t> list;
  for (std::uint32_t a = 0; a < n; ++a) {
    list.clear();
    auto add = [&](std::uint32_t b, const QI& v) {
      if (!touched[b]) {
        touched[b] = 1;
        list.push_back(b);
        acc[b] = QI();
      }
      acc[b] += v;
    };
    if (kind == MapKind::derivation) {
      for (const auto& [d, alpha] : S.image[a]) {
        for (const auto& [b, w] : t.bracket_row(d)) add(b, alpha * w);
      }
      for (const auto& [e, w] : t.bracket_row(a)) {
        for (const auto& [b, beta] : pre[e]) add(b, w * beta);
      }
    } else {
      for (const auto& [d, alpha] : S.image[a]) {
        for (const auto& [e, w] : t.bracket_row(d)) {
          const QI aw = alpha * w;
          for (const auto& [b, beta] : pre[e]) add(b, aw * beta);
        }
      }
      for (const auto& [b, w] : t.bracket_row(a)) add(b, -(kind == MapKind::antilinear ? w.conj() : w));
    }
    std::sort(list.begin(), list.end());
    for (const std::uint32_t b : list) {
      touched[b] = 0;
      if (!acc[b].is_zero()) out.emplace_back(a, b, acc[b]);
    }
    if (first_only && !out.empty()) return out;
  }
  return out;
}

// Where the map fails to commute with the Hermitian conjugate, as (c, d, defect): the image of the conjugate of c must
// be s_c times the conjugate of the image of c, sum_d conj(alpha_d) s_d d*, for unitary, antiunitary and real-form maps
// alike.
std::vector<std::tuple<std::uint32_t, std::uint32_t, QI>> dagger_defects(const ComponentTable& t, const LinMap& S,
                                                                         bool first_only) {
  std::vector<std::tuple<std::uint32_t, std::uint32_t, QI>> out;
  for (std::uint32_t c = 0; c < t.size(); ++c) {
    Form want;
    for (const auto& [d, alpha] : S.image[c]) {
      want.emplace_back(t.conjugate(d), alpha.conj() * QI(static_cast<long>(t.dagger_sign(c) * t.dagger_sign(d))));
    }
    Form got = S.image[t.conjugate(c)];
    for (auto& [d, v] : want) got.emplace_back(d, -v);
    normalize(got);
    for (const auto& [d, v] : got) out.emplace_back(c, d, v);
    if (first_only && !out.empty()) return out;
  }
  return out;
}

// ---------------------------------------------------------------------------------------------------------------------
// Sparse vectors over Q(i) with sorted keys, and spans over constants
// ---------------------------------------------------------------------------------------------------------------------

// A coordinate of a symbol over constants: a monomial of the components and a monomial of the symbolic parameters.
struct SymKey {
  Monomial m;
  Exponents e;
  friend bool operator==(const SymKey&, const SymKey&) = default;
  friend auto operator<=>(const SymKey&, const SymKey&) = default;
};
using MapKey = std::pair<std::uint32_t, std::uint32_t>;   // an entry (c, d) of a linear map

template <class K>
using KVec = std::vector<std::pair<K, QI>>;

// a + c b
template <class K>
KVec<K> axpy(const KVec<K>& a, const QI& c, const KVec<K>& b) {
  KVec<K> out;
  out.reserve(a.size() + b.size());
  std::size_t i = 0, j = 0;
  while (i < a.size() || j < b.size()) {
    if (j == b.size() || (i < a.size() && a[i].first < b[j].first)) {
      out.push_back(a[i++]);
    } else if (i == a.size() || b[j].first < a[i].first) {
      QI v = c * b[j].second;
      if (!v.is_zero()) out.emplace_back(b[j].first, std::move(v));
      ++j;
    } else {
      QI v = a[i].second + c * b[j].second;
      if (!v.is_zero()) out.emplace_back(a[i].first, std::move(v));
      ++i;
      ++j;
    }
  }
  return out;
}

template <class K>
const QI* lookup(const KVec<K>& v, const K& k) {
  const auto it = std::lower_bound(v.begin(), v.end(), k, [](const auto& x, const K& key) { return x.first < key; });
  return it != v.end() && it->first == k ? &it->second : nullptr;
}

KVec<SymKey> flatten(const Symbol& s) {
  KVec<SymKey> v;
  for (const auto& [m, p] : s.terms()) {
    for (const auto& [e, q] : p.terms()) v.emplace_back(SymKey{m, e}, q);
  }
  return v;   // sorted: the terms by monomial, each coefficient by exponents
}

KVec<MapKey> flatten_map(const LinMap& m) {
  KVec<MapKey> v;
  for (std::uint32_t c = 0; c < m.image.size(); ++c) {
    for (const auto& [d, x] : m.image[c]) v.emplace_back(MapKey{c, d}, x);
  }
  return v;
}

// A span over Q(i), kept in reduced row echelon form: each basis vector has the entry 1 at its pivot (its first key)
// and 0 at the pivots of the others.
template <class K>
class Span {
 public:
  // Adds v; true when v is independent of the vectors added before.
  bool add(const KVec<K>& v) {
    KVec<K> r = remainder(v);
    if (r.empty()) return false;
    const K pivot = r.front().first;
    const QI inv = QI(1) / r.front().second;
    for (auto& entry : r) entry.second *= inv;
    for (KVec<K>& b : basis_) {
      if (const QI* c = lookup(b, pivot)) {
        const QI cc = -*c;
        b = axpy(b, cc, r);
      }
    }
    pivots_.push_back(pivot);
    basis_.push_back(std::move(r));
    return true;
  }
  // v minus its component in the span; empty exactly when v lies in the span.
  KVec<K> remainder(const KVec<K>& v) const {
    KVec<K> r = v;
    for (std::size_t k = 0; k < basis_.size(); ++k) {
      // The basis is reduced, so the coefficient of basis vector k is the entry of v itself at its pivot.
      if (const QI* c = lookup(v, pivots_[k])) r = axpy(r, -*c, basis_[k]);
    }
    return r;
  }
  int rank() const { return static_cast<int>(basis_.size()); }

 private:
  std::vector<KVec<K>> basis_;
  std::vector<K> pivots_;
};

std::string key_text(const ComponentTable& t, const exact::ParamSpace& space, const SymKey& k, const QI& v) {
  return mono_text(t, k.m) + " with coefficient " + ParamPoly::monomial(k.e, v).str(space);
}

// ---------------------------------------------------------------------------------------------------------------------
// What every symmetry is certified against
// ---------------------------------------------------------------------------------------------------------------------

const tensor::RepBasis* rep_named(const ExpandedModel& E, const std::string& name) {
  for (const auto& [n, r] : E.reps) {
    if (n == name) return r;
  }
  throw std::out_of_range("unknown representation '" + name + "'");
}

const Operator* find_operator(const Model& m, const std::string& name) {
  for (const Operator& o : m.operators) {
    if (o.name == name) return &o;
  }
  return nullptr;
}

struct TargetSet {
  std::string what;                      // "supercharges", "gauge generators", "flavour generators"
  std::vector<const Symbol*> parts;
  std::vector<std::string> names;        // e.g. "Q[3]"
  Span<SymKey> span;
};

struct Targets {
  const ComponentTable* table = nullptr;
  const exact::ParamSpace* space = nullptr;
  const Symbol* H = nullptr;
  std::string h_name;
  std::vector<TargetSet> sets;
  std::string summary;                   // e.g. "H, 16 supercharges, 8 gauge generators"
};

Targets make_targets(const Model& model, const ExpandedModel& E) {
  Targets T;
  T.table = &E.components;
  T.space = &E.symbolic;
  std::vector<std::string> parts;
  if (!model.hamiltonian.empty()) {
    T.H = &E.op(model.hamiltonian).components.at(0);
    T.h_name = model.hamiltonian;
    parts.push_back(model.hamiltonian);
  }
  auto add = [&](const std::string& what, const std::vector<std::string>& ops) {
    if (ops.empty()) return;
    TargetSet s;
    s.what = what;
    for (const std::string& name : ops) {
      const ExpandedOperator& o = E.op(name);
      for (std::size_t k = 0; k < o.components.size(); ++k) {
        s.parts.push_back(&o.components[k]);
        s.names.push_back(indexed(name, o.open_dims, k));
        s.span.add(flatten(o.components[k]));
      }
    }
    parts.push_back(std::to_string(s.parts.size()) + ' ' + what);
    T.sets.push_back(std::move(s));
  };
  add("supercharges", model.supercharges);
  add("gauge generators", model.gauge_generators);
  add("flavour generators", model.flavour_generators);
  for (std::size_t k = 0; k < parts.size(); ++k) T.summary += (k > 0 ? std::string(", ") : std::string()) + parts[k];
  return T;
}

// Every condition of a symmetry (model/check.h): the brackets, the Hermitian conjugate, H mapped to itself (or
// annihilated), and each supercharge and generator mapped into the span of its set. The first failure, or "".
std::string certify(const Targets& T, const LinMap& m, MapKind kind) {
  const ComponentTable& t = *T.table;
  if (const auto d = bracket_defects(t, m, kind, true); !d.empty()) {
    return "the bracket of " + t.describe(std::get<0>(d.front())) + " and " + t.describe(std::get<1>(d.front())) +
           " is not preserved";
  }
  if (const auto d = dagger_defects(t, m, true); !d.empty()) {
    return "it does not commute with the Hermitian conjugate at " + t.describe(std::get<0>(d.front()));
  }
  if (T.H) {
    Symbol d = image_of(*T.H, m, kind);
    if (kind != MapKind::derivation) d -= *T.H;
    if (!d.is_zero()) {
      return T.h_name + (kind == MapKind::derivation ? " is not annihilated: " : " is not mapped to itself: ") +
             difference_text(t, *T.space, d);
    }
  }
  for (const TargetSet& s : T.sets) {
    for (std::size_t k = 0; k < s.parts.size(); ++k) {
      const KVec<SymKey> r = s.span.remainder(flatten(image_of(*s.parts[k], m, kind)));
      if (!r.empty()) {
        return s.names[k] + " is not mapped into the span of the " + s.what + ": the remainder has " +
               std::to_string(r.size()) + " term(s), the first " +
               key_text(t, *T.space, r.front().first, r.front().second);
      }
    }
  }
  return {};
}

// The same conditions for the derivation [J, .] of an operator, by graded commutators (docs/MODEL_FORMAT.md §10.10).
std::string certify_operator(const Targets& T, const WeylAlgebra& W, const Symbol& J) {
  const ComponentTable& t = *T.table;
  if (T.H) {
    const Symbol c = W.graded_commutator(J, *T.H);
    if (!c.is_zero()) return "its commutator with " + T.h_name + " is not zero: " + difference_text(t, *T.space, c);
  }
  for (const TargetSet& s : T.sets) {
    for (std::size_t k = 0; k < s.parts.size(); ++k) {
      const KVec<SymKey> r = s.span.remainder(flatten(W.graded_commutator(J, *s.parts[k])));
      if (!r.empty()) {
        return "its commutator with " + s.names[k] + " is not in the span of the " + s.what + ": the first term " +
               key_text(t, *T.space, r.front().first, r.front().second);
      }
    }
  }
  return {};
}

// The linear map c -> [J, c} at the point, when J acts linearly on the components (J quadratic); nullopt otherwise.
std::optional<LinMap> induced_map(const ComponentTable& t, const WeylAlgebra& W1, const Symbol& J,
                                  std::span<const Rational> point) {
  const std::uint32_t n = t.size();
  std::vector<char> support(n, 0);
  for (const auto& [m, p] : J.terms()) {
    auto mark = [&](std::uint32_t d) {
      for (const auto& [c, w] : t.bracket_row(d)) support[c] = 1;
    };
    for (const auto& [d, e] : m.bosons) mark(d);
    for (const std::uint32_t d : m.fermions) mark(d);
  }
  LinMap out;
  out.image.resize(n);
  for (std::uint32_t c = 0; c < n; ++c) {
    if (!support[c]) continue;
    const Symbol img = W1.graded_commutator(J, W1.component(c));
    for (const auto& [m, p] : img.terms()) {
      if (m.degree() != 1) return std::nullopt;
      const std::uint32_t d = m.bosons.empty() ? m.fermions.front() : m.bosons.front().first;
      out.image[c].emplace_back(d, p.evaluate(point));
    }
    normalize(out.image[c]);
  }
  return out;
}

// ---------------------------------------------------------------------------------------------------------------------
// Closure
// ---------------------------------------------------------------------------------------------------------------------

// {f, g} or [f, g]: the graded commutator when the bracket matches the parities (it always does for a supercharge
// algebra), the two products otherwise.
Symbol bracket_of(const WeylAlgebra& W, const Symbol& f, const Symbol& g, bool anticommutator) {
  const int pf = f.parity();
  const int pg = g.parity();
  if (pf == 0 || pg == 0) throw std::invalid_argument("an operator in the relation has no definite parity");
  if (anticommutator == (pf < 0 && pg < 0)) return W.graded_commutator(f, g);
  const Symbol fg = W.product(f, g);
  const Symbol gf = W.product(g, f);
  return anticommutator ? fg + gf : fg - gf;
}

struct ClosureOutcome {
  std::size_t pairs = 0;   // values of the open indices checked
  std::string failure;     // empty when the relation holds for all of them
};

// Checks one relation for every value of its open indices, up to the first failure. An index written on both
// operators is summed with the metric of its representation (two upper indices, docs/MODEL_FORMAT.md §10.14). With the
// same odd operator on both sides of an anticommutator, the pairs p <= q suffice.
ClosureOutcome evaluate_closure(const Model& model, const ExpandedModel& E, const WeylAlgebra& W, const Closure& cl) {
  ClosureOutcome out;
  const ExpandedOperator& A = E.op(cl.a);
  const ExpandedOperator& B = E.op(cl.b);
  const Operator* oa = find_operator(model, cl.a);
  const Operator* ob = find_operator(model, cl.b);
  if (!oa || !ob) throw std::out_of_range("unknown operator in a closure relation");
  std::vector<std::string> slot_name;
  std::vector<const tensor::RepBasis*> slot_rep;
  for (std::size_t k = 0; k < cl.a_indices.size(); ++k) {
    slot_name.push_back(cl.a_indices[k]);
    slot_rep.push_back(rep_named(E, oa->open.at(k).rep));
  }
  for (std::size_t k = 0; k < cl.b_indices.size(); ++k) {
    slot_name.push_back(cl.b_indices[k]);
    slot_rep.push_back(rep_named(E, ob->open.at(k).rep));
  }
  const std::size_t na = cl.a_indices.size();
  std::vector<std::string> names;
  std::vector<std::vector<std::size_t>> where;
  for (std::size_t s = 0; s < slot_name.size(); ++s) {
    const auto it = std::find(names.begin(), names.end(), slot_name[s]);
    if (it == names.end()) {
      names.push_back(slot_name[s]);
      where.push_back({s});
    } else {
      where[static_cast<std::size_t>(it - names.begin())].push_back(s);
    }
  }
  std::vector<std::size_t> free, summed;
  for (std::size_t i = 0; i < names.size(); ++i) (where[i].size() == 1 ? free : summed).push_back(i);
  const bool symmetric = summed.empty() && cl.a == cl.b && cl.anticommutator && oa->parity == Parity::odd;
  std::vector<std::vector<std::tuple<int, int, QI>>> metric(summed.size());
  for (std::size_t k = 0; k < summed.size(); ++k) {
    const exact::DenseMatrix& g = slot_rep[where[summed[k]][0]]->metric;
    for (int v = 0; v < g.rows; ++v) {
      for (int w = 0; w < g.cols; ++w) {
        if (!g.at(v, w).is_zero()) metric[k].emplace_back(v, w, g.at(v, w));
      }
    }
  }
  std::vector<int> value(slot_name.size(), 0);
  auto flat_a = [&]() {
    std::size_t f = 0;
    for (std::size_t s = 0; s < na; ++s) {
      f = f * static_cast<std::size_t>(A.open_dims[s]) + static_cast<std::size_t>(value[s]);
    }
    return f;
  };
  auto flat_b = [&]() {
    std::size_t f = 0;
    for (std::size_t s = na; s < slot_name.size(); ++s) {
      f = f * static_cast<std::size_t>(B.open_dims[s - na]) + static_cast<std::size_t>(value[s]);
    }
    return f;
  };
  std::uint64_t total = 1;
  for (const std::size_t i : free) total *= static_cast<std::uint64_t>(slot_rep[where[i][0]]->dim);
  const bool any_sum = std::all_of(metric.begin(), metric.end(), [](const auto& x) { return !x.empty(); });
  for (std::uint64_t f = 0; f < total; ++f) {
    std::uint64_t rest = f;
    for (std::size_t k = free.size(); k-- > 0;) {
      const std::size_t s = where[free[k]][0];
      const auto d = static_cast<std::uint64_t>(slot_rep[s]->dim);
      value[s] = static_cast<int>(rest % d);
      rest /= d;
    }
    if (symmetric && flat_a() > flat_b()) continue;
    Symbol lhs;
    std::vector<std::size_t> pos(summed.size(), 0);
    while (any_sum) {
      QI weight(1);
      for (std::size_t k = 0; k < summed.size(); ++k) {
        const auto& [v, w, g] = metric[k][pos[k]];
        value[where[summed[k]][0]] = v;
        value[where[summed[k]][1]] = w;
        weight *= g;
      }
      Symbol b = bracket_of(W, A.components.at(flat_a()), B.components.at(flat_b()), cl.anticommutator);
      if (summed.empty()) {
        lhs = std::move(b);
      } else {
        lhs += ParamPoly(weight) * b;
      }
      std::size_t k = summed.size();
      while (k > 0) {
        if (++pos[k - 1] < metric[k - 1].size()) break;
        pos[k - 1] = 0;
        --k;
      }
      if (k == 0) break;
    }
    std::vector<std::pair<std::string, int>> bound;
    std::string label;
    for (const std::size_t i : free) {
      bound.emplace_back(names[i], value[where[i][0]]);
      if (!label.empty()) label += ", ";
      label += names[i] + "=" + std::to_string(value[where[i][0]] + 1);
    }
    const Symbol rhs = expand_expression(model, E, cl.rhs, bound);
    ++out.pairs;
    const Symbol d = lhs - rhs;
    if (!d.is_zero()) {
      out.failure = (label.empty() ? std::string("the relation") : "(" + label + ")") + ": the two sides differ: " +
                    difference_text(E.components, E.symbolic, d);
      return out;
    }
  }
  return out;
}

std::string closure_text(const Closure& cl) {
  auto side = [](const std::string& name, const std::vector<std::string>& idx) {
    std::string s = name;
    if (!idx.empty()) {
      s += "[";
      for (std::size_t k = 0; k < idx.size(); ++k) s += (k > 0 ? std::string(", ") : std::string()) + idx[k];
      s += "]";
    }
    return s;
  };
  return std::string(cl.anticommutator ? "{" : "[") + side(cl.a, cl.a_indices) + ", " + side(cl.b, cl.b_indices) +
         (cl.anticommutator ? "}" : "]");
}

Coefficient number_coefficient(long v) {
  Coefficient c;
  c.op = Coefficient::Op::number;
  c.number = Rational(v);
  return c;
}

Coefficient product_coefficient(Coefficient a, Coefficient b) {
  Coefficient c;
  c.op = Coefficient::Op::mul;
  c.args.push_back(std::move(a));
  c.args.push_back(std::move(b));
  return c;
}

void check_closures(const Model& model, const Settings& settings, const ExpandedModel& E, const WeylAlgebra& W,
                    int threads, std::vector<Finding>& out) {
  // The parities of the operators, which the relations rely on.
  {
    Finding f;
    f.what = "operator parities as declared";
    f.ok = true;
    for (const ExpandedOperator& o : E.operators) {
      const int want = o.parity == Parity::odd ? -1 : 1;
      for (std::size_t k = 0; k < o.components.size() && f.ok; ++k) {
        const Symbol& s = o.components[k];
        if (!s.is_zero() && s.parity() != want) {
          f.ok = false;
          f.detail = indexed(o.name, o.open_dims, k) + " is not " + (want < 0 ? "odd" : "even");
        }
      }
    }
    if (f.ok) f.detail = std::to_string(E.operators.size()) + " operators";
    out.push_back(std::move(f));
  }
  // Every pair of supercharge operators has a relation (docs/DESIGN.md §14: closure on all supercharge pairs).
  if (!model.supercharges.empty()) {
    Finding f;
    f.what = "every pair of supercharge operators has a closure relation";
    f.ok = true;
    for (std::size_t i = 0; i < model.supercharges.size() && f.ok; ++i) {
      for (std::size_t j = i; j < model.supercharges.size() && f.ok; ++j) {
        const std::string& x = model.supercharges[i];
        const std::string& y = model.supercharges[j];
        const bool found = std::any_of(model.closures.begin(), model.closures.end(), [&](const Closure& c) {
          return c.anticommutator && ((c.a == x && c.b == y) || (c.a == y && c.b == x));
        });
        if (!found) {
          f.ok = false;
          f.detail = "no relation {" + x + ", " + y + "}";
        }
      }
    }
    if (f.ok) f.detail = std::to_string(model.supercharges.size()) + " supercharge operator(s)";
    out.push_back(std::move(f));
  }
  if (model.closures.empty()) {
    Finding f;
    f.what = "closure relations";
    f.ok = model.supercharges.empty();
    f.detail = "none declared";
    out.push_back(std::move(f));
    return;
  }
  for (const Closure& cl : model.closures) {
    Finding f;
    f.what = "closure " + closure_text(cl);
    try {
      const ClosureOutcome o = evaluate_closure(model, E, W, cl);
      f.ok = o.failure.empty();
      f.detail = f.ok ? std::to_string(o.pairs) + " value(s) of the open indices, exactly" : o.failure;
    } catch (const ModelError&) {
      throw;
    } catch (const std::exception& e) {
      f.ok = false;
      f.detail = e.what();
    }
    out.push_back(std::move(f));
  }
  // The negative control: the first term of the first operator named in a relation doubled must break it.
  {
    Finding f;
    const Closure& first = model.closures.front();
    f.what = "planted: the first term of operator " + first.a + " doubled breaks " + closure_text(first);
    Model copy = model;
    Operator* op = nullptr;
    for (Operator& o : copy.operators) {
      if (o.name == first.a) op = &o;
    }
    if (op == nullptr || op->body.terms.empty()) {
      f.ok = false;
      f.detail = "the operator has no term to double";
    } else {
      Term& term = op->body.terms.front();
      term.coefficient = product_coefficient(number_coefficient(2), term.coefficient);
      const ExpandedModel E2 = expand(copy, settings, threads);
      const WeylAlgebra W2(E2.components, threads);
      std::string failure;
      try {
        failure = evaluate_closure(copy, E2, W2, copy.closures.front()).failure;
      } catch (const std::exception& e) {
        failure = e.what();
      }
      f.ok = !failure.empty();
      f.detail = f.ok ? "detected at " + failure : "not detected: the closure check is broken";
    }
    out.push_back(std::move(f));
  }
}

// ---------------------------------------------------------------------------------------------------------------------
// Hermiticity
// ---------------------------------------------------------------------------------------------------------------------

std::string hermiticity_failure(const WeylAlgebra& W, const ExpandedModel& E, const ExpandedOperator& o,
                                bool hermitian) {
  for (std::size_t k = 0; k < o.components.size(); ++k) {
    const Symbol& s = o.components[k];
    const Symbol want = hermitian ? s : -s;
    const Symbol d = W.dagger(s) - want;
    if (!d.is_zero()) {
      return indexed(o.name, o.open_dims, k) + " is not " + (hermitian ? "Hermitian" : "anti-Hermitian") +
             ": with its conjugate " + difference_text(E.components, E.symbolic, d);
    }
  }
  return {};
}

void check_hermiticity(const Model& model, const Settings& settings, const ExpandedModel& E, const WeylAlgebra& W,
                       int threads, std::vector<Finding>& out) {
  for (const ExpandedOperator& o : E.operators) {
    if (o.hermiticity == Hermiticity::none) continue;
    const bool h = o.hermiticity == Hermiticity::hermitian;
    Finding f;
    f.what = "operator " + o.name + (h ? " hermitian" : " antihermitian");
    f.detail = hermiticity_failure(W, E, o, h);
    f.ok = f.detail.empty();
    if (f.ok) f.detail = std::to_string(o.components.size()) + " component(s)";
    out.push_back(std::move(f));
  }
  for (const ExpandedOperator& o : E.observables) {
    Finding f;
    f.what = "observable " + o.name + " hermitian";
    // an observable from its words is Hermitian by them (model/expand.h, ExpandedOperator::from_words)
    f.detail = o.from_words ? std::string() : hermiticity_failure(W, E, o, true);
    f.ok = f.detail.empty();
    out.push_back(std::move(f));
  }
  // [a, b}^dagger = -(-1)^{|a||b|} [a^dagger, b^dagger}, with c^dagger = s_c c*.
  {
    const ComponentTable& t = E.components;
    Finding f;
    f.what = "brackets against the dagger signs";
    f.ok = true;
    std::size_t count = 0;
    for (std::uint32_t a = 0; a < t.size() && f.ok; ++a) {
      for (const auto& [b, w] : t.bracket_row(a)) {
        ++count;
        const long sign = (t.fermion(a) && t.fermion(b) ? 1 : -1) * t.dagger_sign(a) * t.dagger_sign(b);
        const QI want = t.bracket(t.conjugate(a), t.conjugate(b)) * QI(sign);
        if (!(w.conj() == want)) {
          f.ok = false;
          f.detail = "the bracket of " + t.describe(a) + " and " + t.describe(b) + " is " + w.str() +
                     ", but the dagger signs require the conjugate of " + want.str();
          break;
        }
      }
    }
    if (f.ok) f.detail = std::to_string(count) + " nonzero brackets";
    out.push_back(std::move(f));
  }
  // The negative control: one Hermitian operator's first coefficient times i must fail.
  {
    Finding f;
    Model copy = model;
    Coefficient* coef = nullptr;
    std::string name;
    bool hermitian = true;
    for (const Hermiticity wanted : {Hermiticity::hermitian, Hermiticity::antihermitian}) {
      for (Operator& o : copy.operators) {
        if (coef == nullptr && o.hermiticity == wanted && !o.body.terms.empty()) {
          coef = &o.body.terms.front().coefficient;
          name = o.name;
          hermitian = wanted == Hermiticity::hermitian;
        }
      }
    }
    if (coef == nullptr) {
      for (Observable& o : copy.observables) {
        if (coef == nullptr && !o.body.terms.empty()) {
          coef = &o.body.terms.front().coefficient;
          name = o.name;
        }
      }
    }
    f.what = "planted: the first coefficient of " + (name.empty() ? std::string("an operator") : name) +
             " times i breaks its Hermiticity";
    if (coef == nullptr) {
      f.ok = false;
      f.detail = "no Hermitian operator or observable to plant";
    } else {
      Coefficient i;
      i.op = Coefficient::Op::imaginary_unit;
      *coef = product_coefficient(i, *coef);
      const ExpandedModel E2 = expand(copy, settings, threads);
      const WeylAlgebra W2(E2.components, threads);
      const std::string failure = hermiticity_failure(W2, E2, E2.op(name), hermitian);   // op() finds observables too
      f.ok = !failure.empty();
      f.detail = f.ok ? "detected: " + failure : "not detected: the Hermiticity check is broken";
    }
    out.push_back(std::move(f));
  }
}

// ---------------------------------------------------------------------------------------------------------------------
// Symmetries: the maps of the declarations
// ---------------------------------------------------------------------------------------------------------------------

int letter_index(const Model& model, const std::string& name) {
  for (std::size_t l = 0; l < model.letters.size(); ++l) {
    if (model.letters[l].name == name) return static_cast<int>(l);
  }
  throw std::out_of_range("unknown letter '" + name + "'");
}

// The letter whose action the deliberately wrong versions change: the first letter, in model order, that has a
// bracket with another letter (so the change breaks a bracket whatever the symmetry), else the first letter.
int wrong_letter(const ComponentTable& t) {
  for (std::size_t l = 0; l < t.letters().size(); ++l) {
    const algebra::LetterInfo& info = t.letters()[l];
    for (std::uint32_t c = info.first; c < info.first + info.count; ++c) {
      for (const auto& [d, w] : t.bracket_row(c)) {
        if (t.letter_of(d) != static_cast<int>(l)) return static_cast<int>(l);
      }
    }
  }
  return 0;
}

LinMap sign_map(const ComponentTable& t, const std::vector<int>& letter_sign) {
  LinMap m;
  m.image.resize(t.size());
  for (std::uint32_t c = 0; c < t.size(); ++c) {
    m.image[c].emplace_back(c, QI(static_cast<long>(letter_sign[static_cast<std::size_t>(t.letter_of(c))])));
  }
  return m;
}

void scale_letter(LinMap& m, const ComponentTable& t, int letter, const QI& factor) {
  const algebra::LetterInfo& info = t.letters()[static_cast<std::size_t>(letter)];
  for (std::uint32_t c = info.first; c < info.first + info.count; ++c) {
    for (auto& entry : m.image[c]) entry.second *= factor;
  }
}

// A constant coefficient of the model, with its parameters bound; nullopt when it depends on a symbolic parameter.
std::optional<QI> constant_of(const Model& model, const ExpandedModel& E, const Coefficient& c) {
  Expression e;
  Term term;
  term.coefficient = c;
  e.terms.push_back(std::move(term));
  const Symbol s = expand_expression(model, E, e, {});
  if (s.is_zero()) return QI(0);
  if (s.terms().size() != 1 || s.terms().front().first.degree() != 0 || !s.terms().front().second.is_constant()) {
    return std::nullopt;
  }
  return s.terms().front().second.constant_term();
}

// The matrix of X -> X^T on the components of an adjoint letter: T_A^T = sum_B t(B, A) T_B, from the trace form.
exact::DenseMatrix transpose_matrix(const tensor::RepBasis& r) {
  const int n = r.dim;
  exact::DenseMatrix out(n, n);
  for (int a = 0; a < n; ++a) {
    const exact::DenseMatrix ta = exact::transpose(r.adjoint_matrices.at(static_cast<std::size_t>(a)));
    std::vector<QI> tr(static_cast<std::size_t>(n));
    for (int c = 0; c < n; ++c) {
      tr[static_cast<std::size_t>(c)] = exact::trace(r.adjoint_matrices[static_cast<std::size_t>(c)] * ta);
    }
    for (int b = 0; b < n; ++b) {
      QI v;
      for (int c = 0; c < n; ++c) v += r.inverse_metric.at(b, c) * tr[static_cast<std::size_t>(c)];
      out.at(b, a) = v;
    }
  }
  return out;
}

std::set<std::string> model_names(const Model& m) {
  std::set<std::string> s;
  for (const auto& x : m.letters) s.insert(x.name);
  for (const auto& x : m.tensors) s.insert(x.name);
  for (const auto& x : m.operators) s.insert(x.name);
  for (const auto& x : m.parameters) s.insert(x.name);
  for (const auto& x : m.groups) s.insert(x.factor.name);
  for (const auto& x : m.reps) s.insert(x.name);
  for (const auto& x : m.observables) s.insert(x.name);
  for (const auto& x : m.states) s.insert(x.name);
  return s;
}

// The map of an antiunitary or a charge conjugation (docs/MODEL_FORMAT.md §6, §10.6): for each listed letter its
// coefficient times its slot maps ([new, old]; a tensor through the expansion, so index positions follow §10.14),
// `transpose` on its adjoint slot; unlisted letters fixed, except a complex letter whose conjugate is listed, whose
// action follows from the dagger. Sets `error` when the map cannot be built.
LinMap action_map(const Model& model, const ExpandedModel& E, const Symmetry& s, std::string& error) {
  const ComponentTable& t = E.components;
  LinMap m = identity_map(t.size());
  std::vector<char> listed(model.letters.size(), 0);
  const std::set<std::string> taken = model_names(model);
  int fresh = 0;
  auto fresh_name = [&]() {
    std::string n;
    do {
      n = "ix" + std::to_string(fresh++);
    } while (taken.count(n) != 0);
    return n;
  };
  for (const Symmetry::Action& a : s.actions) {
    const int l = letter_index(model, a.letter);
    listed[static_cast<std::size_t>(l)] = 1;
    const Letter& L = model.letters[static_cast<std::size_t>(l)];
    const algebra::LetterInfo& info = t.letters()[static_cast<std::size_t>(l)];
    const std::optional<QI> coef = constant_of(model, E, a.coefficient);
    if (!coef) {
      error = "the coefficient of " + L.name + " depends on a symbolic parameter";
      return m;
    }
    // Slot maps.
    std::vector<std::string> tensor_of(L.reps.size());
    int transpose_slot = -1;
    for (const Symmetry::SlotMap& sm : a.maps) {
      if (sm.map == "identity" || sm.map == "delta") continue;
      if (sm.map == "transpose") {
        std::vector<int> adj, gauge_adj;
        for (std::size_t k = 0; k < L.reps.size(); ++k) {
          const tensor::RepBasis* r = rep_named(E, L.reps[k]);
          if (r->kind != group::RepKind::adjoint) continue;
          adj.push_back(static_cast<int>(k));
          if (r->group.role == group::Role::gauge) gauge_adj.push_back(static_cast<int>(k));
        }
        if (adj.size() == 1) {
          transpose_slot = adj.front();
        } else if (gauge_adj.size() == 1) {
          transpose_slot = gauge_adj.front();
        } else {
          error = "transpose needs exactly one adjoint slot of " + L.name;
          return m;
        }
        continue;
      }
      std::size_t slot = L.reps.size();
      for (std::size_t k = 0; k < L.reps.size(); ++k) {
        if (L.reps[k] == sm.rep && tensor_of[k].empty()) {
          slot = k;
          break;
        }
      }
      if (slot == L.reps.size()) {
        error = "letter " + L.name + " has no free slot in representation " + sm.rep + " for " + sm.map;
        return m;
      }
      tensor_of[slot] = sm.map;
    }
    const bool any_tensor =
        std::any_of(tensor_of.begin(), tensor_of.end(), [](const std::string& x) { return !x.empty(); });
    // The image expression: MAP[new, old] ... L[..., old, ...], the new indices and the other slots bound.
    Expression expr;
    std::vector<std::string> bound_name(L.reps.size());
    if (any_tensor) {
      Term term;
      term.coefficient = number_coefficient(1);
      Factor letter;
      letter.kind = Factor::Kind::letter;
      letter.name = L.name;
      for (std::size_t k = 0; k < L.reps.size(); ++k) {
        bound_name[k] = fresh_name();
        if (tensor_of[k].empty()) {
          letter.indices.push_back(bound_name[k]);
        } else {
          const std::string old = fresh_name();
          Factor map;
          map.kind = Factor::Kind::tensor;
          map.name = tensor_of[k];
          map.indices = {bound_name[k], old};
          term.factors.push_back(std::move(map));
          letter.indices.push_back(old);
        }
      }
      term.factors.push_back(std::move(letter));
      expr.terms.push_back(std::move(term));
    }
    exact::DenseMatrix tr;
    if (transpose_slot >= 0) tr = transpose_matrix(*rep_named(E, L.reps[static_cast<std::size_t>(transpose_slot)]));
    for (std::uint32_t c = info.first; c < info.first + info.count; ++c) {
      const std::vector<int> idx = t.index_of(c);
      Form img;
      if (any_tensor) {
        std::vector<std::pair<std::string, int>> bound;
        for (std::size_t k = 0; k < idx.size(); ++k) bound.emplace_back(bound_name[k], idx[k]);
        Symbol image;
        try {
          image = expand_expression(model, E, expr, bound);
        } catch (const ModelError& e) {
          error = std::string("the map of ") + L.name + " cannot be evaluated: " + e.what();
          return m;
        }
        for (const auto& [mono, p] : image.terms()) {
          if (mono.degree() != 1 || !p.is_constant()) {
            error = "the map of " + L.name + " is not a constant linear map";
            return m;
          }
          img.emplace_back(mono.bosons.empty() ? mono.fermions.front() : mono.bosons.front().first, p.constant_term());
        }
      } else {
        img.emplace_back(c, QI(1));
      }
      if (transpose_slot >= 0) {
        Form moved;
        const auto ts = static_cast<std::size_t>(transpose_slot);
        for (const auto& [d, v] : img) {
          std::vector<int> j = t.index_of(d);
          const int from = j[ts];
          for (int b = 0; b < tr.cols; ++b) {
            if (tr.at(from, b).is_zero()) continue;
            j[ts] = b;
            moved.emplace_back(t.component(l, j), v * tr.at(from, b));
          }
        }
        img = std::move(moved);
      }
      for (auto& entry : img) entry.second *= *coef;
      normalize(img);
      m.image[c] = std::move(img);
    }
  }
  // Conjugate letters not listed follow from the dagger: S(c*) = s_c sum_d conj(alpha_d) s_d d*.
  for (std::size_t l = 0; l < model.letters.size(); ++l) {
    const algebra::LetterInfo& info = t.letters()[l];
    const auto conj = static_cast<std::size_t>(info.conjugate);
    if (!listed[l] || conj == l || listed[conj]) continue;
    for (std::uint32_t c = info.first; c < info.first + info.count; ++c) {
      Form img;
      for (const auto& [d, alpha] : m.image[c]) {
        img.emplace_back(t.conjugate(d), alpha.conj() * QI(static_cast<long>(t.dagger_sign(c) * t.dagger_sign(d))));
      }
      normalize(img);
      m.image[t.conjugate(c)] = std::move(img);
    }
  }
  return m;
}

// The generator k of a group factor on the letters: on every slot whose representation belongs to the factor, the
// representation's generator matrix [new, old] (tensor/basis.h), summed over the slots.
LinMap factor_generator(const Model& model, const ExpandedModel& E, const std::string& factor, std::size_t k) {
  const ComponentTable& t = E.components;
  LinMap m;
  m.image.resize(t.size());
  for (std::size_t l = 0; l < model.letters.size(); ++l) {
    const algebra::LetterInfo& info = t.letters()[l];
    for (std::size_t s = 0; s < model.letters[l].reps.size(); ++s) {
      const tensor::RepBasis* r = rep_named(E, model.letters[l].reps[s]);
      if (r->group.name != factor) continue;
      const exact::DenseMatrix& G = r->generators.at(k);
      for (std::uint32_t c = info.first; c < info.first + info.count; ++c) {
        std::vector<int> idx = t.index_of(c);
        const int i = idx[s];
        for (int j = 0; j < G.cols; ++j) {
          if (G.at(i, j).is_zero()) continue;
          idx[s] = j;
          m.image[c].emplace_back(t.component(static_cast<int>(l), idx), G.at(i, j));
        }
      }
    }
  }
  for (Form& f : m.image) normalize(f);
  return m;
}

// ---------------------------------------------------------------------------------------------------------------------
// Gradings over GF(2) (the old engine's rule: brackets, H and gauge terms even, supercharge terms with one common sign,
// conjugate letters alike; the result is taken modulo fermion parity)
// ---------------------------------------------------------------------------------------------------------------------

using Bits = std::vector<char>;

void xor_into(Bits& a, const Bits& b) {
  for (std::size_t k = 0; k < a.size(); ++k) a[k] ^= b[k];
}

std::size_t first_set(const Bits& v) {
  return static_cast<std::size_t>(std::find(v.begin(), v.end(), 1) - v.begin());
}

// The reduced row echelon basis of the span, sorted by pivot.
std::vector<Bits> gf2_rref(const std::vector<Bits>& vectors) {
  std::vector<Bits> basis;
  for (Bits v : vectors) {
    for (const Bits& b : basis) {
      if (v[first_set(b)]) xor_into(v, b);
    }
    const std::size_t p = first_set(v);
    if (p == v.size()) continue;
    for (Bits& b : basis) {
      if (b[p]) xor_into(b, v);
    }
    basis.push_back(std::move(v));
  }
  std::sort(basis.begin(), basis.end(), [](const Bits& x, const Bits& y) { return first_set(x) < first_set(y); });
  return basis;
}

bool gf2_in_span(Bits v, const std::vector<Bits>& rref) {
  for (const Bits& b : rref) {
    if (v[first_set(b)]) xor_into(v, b);
  }
  return first_set(v) == v.size();
}

std::vector<Bits> gf2_nullspace(const std::vector<Bits>& rows, std::size_t width) {
  const std::vector<Bits> e = gf2_rref(rows);
  std::vector<char> pivot(width, 0);
  for (const Bits& r : e) pivot[first_set(r)] = 1;
  std::vector<Bits> out;
  for (std::size_t f = 0; f < width; ++f) {
    if (pivot[f]) continue;
    Bits x(width, 0);
    x[f] = 1;
    for (const Bits& r : e) x[first_set(r)] = r[f];
    out.push_back(std::move(x));
  }
  return out;
}

// The generators of the sign gradings, modulo fermion parity, each as one bit per letter (1: the sign -1).
std::vector<Bits> solve_gradings(const Model& model, const ExpandedModel& E) {
  const ComponentTable& t = E.components;
  const std::size_t nl = t.letters().size();
  const std::size_t width = nl + 1;   // the letters and one common supercharge sign
  std::set<Bits> rows;
  auto counts = [&](const Monomial& m) {
    Bits r(width, 0);
    for (const auto& [c, e] : m.bosons) r[static_cast<std::size_t>(t.letter_of(c))] ^= static_cast<char>(e & 1U);
    for (const std::uint32_t c : m.fermions) r[static_cast<std::size_t>(t.letter_of(c))] ^= 1;
    return r;
  };
  for (std::uint32_t c = 0; c < t.size(); ++c) {
    for (const auto& [d, w] : t.bracket_row(c)) {
      Bits r(width, 0);
      r[static_cast<std::size_t>(t.letter_of(c))] ^= 1;
      r[static_cast<std::size_t>(t.letter_of(d))] ^= 1;
      rows.insert(std::move(r));
    }
  }
  for (std::size_t l = 0; l < nl; ++l) {
    Bits r(width, 0);
    r[l] ^= 1;
    r[static_cast<std::size_t>(t.letters()[l].conjugate)] ^= 1;
    rows.insert(std::move(r));
  }
  auto even_terms = [&](const std::string& name, bool supercharge) {
    for (const Symbol& s : E.op(name).components) {
      for (const auto& [m, p] : s.terms()) {
        Bits r = counts(m);
        if (supercharge) r[nl] = 1;
        rows.insert(std::move(r));
      }
    }
  };
  if (!model.hamiltonian.empty()) even_terms(model.hamiltonian, false);
  for (const std::string& g : model.gauge_generators) even_terms(g, false);
  for (const std::string& g : model.flavour_generators) even_terms(g, false);
  for (const std::string& q : model.supercharges) even_terms(q, true);
  std::vector<Bits> eq;
  for (const Bits& r : rows) {
    if (first_set(r) < width) eq.push_back(r);
  }
  std::vector<Bits> letters;
  for (Bits v : gf2_nullspace(eq, width)) {
    v.resize(nl);
    letters.push_back(std::move(v));
  }
  std::vector<Bits> basis = gf2_rref(letters);
  Bits parity(nl, 0);
  for (std::size_t l = 0; l < nl; ++l) parity[l] = t.letters()[l].fermion ? 1 : 0;
  if (first_set(parity) < nl && gf2_in_span(parity, basis)) {
    const std::size_t low = first_set(parity);
    for (Bits& v : basis) {
      if (v[low]) xor_into(v, parity);
    }
    basis = gf2_rref(basis);
  }
  return basis;
}

std::string grading_text(const Model& model, const Bits& b) {
  std::string s;
  for (std::size_t l = 0; l < b.size(); ++l) {
    if (!b[l]) continue;
    if (!s.empty()) s += ",";
    s += "-" + model.letters[l].name;
  }
  return "Z2[" + s + "]";
}

std::vector<int> signs_of(const Bits& b) {
  std::vector<int> s(b.size(), 1);
  for (std::size_t l = 0; l < b.size(); ++l) s[l] = b[l] ? -1 : 1;
  return s;
}

// ---------------------------------------------------------------------------------------------------------------------
// The certified subalgebra of a group factor
// ---------------------------------------------------------------------------------------------------------------------

struct RowKey {
  int target = 0;
  std::uint32_t a = 0;
  SymKey key;
  friend auto operator<=>(const RowKey&, const RowKey&) = default;
};

// The real combinations sum_k x_k D_k of the derivations that satisfy every condition of `certify`, exactly: the null
// space of the linear conditions on x.
std::vector<std::vector<Rational>> certified_combinations(const Targets& T, const std::vector<LinMap>& gens,
                                                         int threads) {
  const ComponentTable& t = *T.table;
  std::vector<std::map<RowKey, QI>> parts(gens.size());
  parallel_for(threads, gens.size(), [&](std::size_t k) {
    std::map<RowKey, QI>& rows = parts[k];
    auto key_of = [](std::uint32_t d) {
      SymKey s;
      s.m.bosons.emplace_back(d, 1);
      return s;
    };
    for (const auto& [a, b, v] : bracket_defects(t, gens[k], MapKind::derivation, false)) {
      rows[RowKey{0, a, key_of(b)}] += v;
    }
    for (const auto& [c, d, v] : dagger_defects(t, gens[k], false)) rows[RowKey{1, c, key_of(d)}] += v;
    if (T.H) {
      for (const auto& [key, v] : flatten(apply_derivation(*T.H, gens[k]))) rows[RowKey{2, 0, key}] += v;
    }
    for (std::size_t s = 0; s < T.sets.size(); ++s) {
      const TargetSet& set = T.sets[s];
      for (std::size_t p = 0; p < set.parts.size(); ++p) {
        for (const auto& [key, v] : set.span.remainder(flatten(apply_derivation(*set.parts[p], gens[k])))) {
          rows[RowKey{3 + static_cast<int>(s), static_cast<std::uint32_t>(p), key}] += v;
        }
      }
    }
  });
  std::map<RowKey, std::vector<std::pair<std::uint32_t, QI>>> rows;
  for (std::size_t k = 0; k < gens.size(); ++k) {
    for (auto& [key, v] : parts[k]) {
      if (!v.is_zero()) rows[key].emplace_back(static_cast<std::uint32_t>(k), v);
    }
  }
  exact::SparseMatrix m(static_cast<std::uint32_t>(gens.size()));
  for (const auto& [key, entries] : rows) {
    std::vector<std::pair<std::uint32_t, Rational>> re, im;
    for (const auto& [col, v] : entries) {
      if (!v.re().is_zero()) re.emplace_back(col, v.re());
      if (!v.im().is_zero()) im.emplace_back(col, v.im());
    }
    if (!re.empty()) m.add_row(std::move(re));
    if (!im.empty()) m.add_row(std::move(im));
  }
  return exact::nullspace(m, threads);
}

// ---------------------------------------------------------------------------------------------------------------------
// Symmetries: the checks
// ---------------------------------------------------------------------------------------------------------------------

std::string role_text(group::Role r) {
  switch (r) {
    case group::Role::global: return "global";
    case group::Role::gauge: return "gauge";
    case group::Role::flavour: return "flavour";
  }
  return "global";
}

// A certified symmetry, and its deliberately wrong version, which must be rejected.
void push_pair(std::vector<Finding>& out, const std::string& what, const std::string& failure,
               const std::string& wrong_what, const std::string& wrong_failure, const std::string& summary) {
  Finding f;
  f.what = what;
  f.ok = failure.empty();
  f.detail = f.ok ? "certified against " + summary : failure;
  out.push_back(std::move(f));
  Finding w;
  w.what = "wrong " + wrong_what + " rejected";
  w.ok = !wrong_failure.empty();
  w.detail = w.ok ? "rejected: " + wrong_failure : "accepted: the certification is broken";
  out.push_back(std::move(w));
}

void check_symmetries(const Model& model, const ExpandedModel& E, const WeylAlgebra& W, std::span<const Rational> point,
                      int threads, std::vector<Finding>& out, std::vector<LinMap>& declared) {
  const ComponentTable& t = E.components;
  const Targets T = make_targets(model, E);
  const int wl = wrong_letter(t);
  const std::string wl_name = t.letters().empty() ? std::string("?") : t.letters()[static_cast<std::size_t>(wl)].name;
  const std::size_t nl = t.letters().size();

  for (const Symmetry& s : model.symmetries) {
    switch (s.kind) {
      case Symmetry::Kind::fermion_parity: {
        std::vector<int> sign(nl, 1);
        for (std::size_t l = 0; l < nl; ++l) sign[l] = t.letters()[l].fermion ? -1 : 1;
        const LinMap m = sign_map(t, sign);
        std::vector<int> wrong = sign;
        if (nl > 0) wrong[static_cast<std::size_t>(wl)] = -wrong[static_cast<std::size_t>(wl)];
        push_pair(out, "fermion parity", certify(T, m, MapKind::linear),
                  "fermion parity (the sign of " + wl_name + " changed)",
                  certify(T, sign_map(t, wrong), MapKind::linear),
                  T.summary);
        break;
      }
      case Symmetry::Kind::grading: {
        std::vector<int> sign(nl, 1);
        for (const auto& [letter, v] : s.signs) sign[static_cast<std::size_t>(letter_index(model, letter))] = v;
        std::vector<int> wrong = sign;
        if (nl > 0) wrong[static_cast<std::size_t>(wl)] = -wrong[static_cast<std::size_t>(wl)];
        push_pair(out, "grading " + s.name, certify(T, sign_map(t, sign), MapKind::linear),
                  "grading " + s.name + " (the sign of " + wl_name + " changed)",
                  certify(T, sign_map(t, wrong), MapKind::linear), T.summary);
        break;
      }
      case Symmetry::Kind::gradings_solve: {
        const std::vector<Bits> gens = solve_gradings(model, E);
        Finding f;
        f.what = "gradings solved over GF(2)";
        f.ok = true;
        std::string names;
        for (const Bits& b : gens) {
          names += (names.empty() ? std::string() : std::string(", ")) + grading_text(model, b);
          const std::string failure = certify(T, sign_map(t, signs_of(b)), MapKind::linear);
          if (!failure.empty() && f.ok) {
            f.ok = false;
            f.detail = grading_text(model, b) + ": " + failure;
          }
        }
        if (f.ok) {
          f.detail = std::to_string(gens.size()) + " generator(s) besides fermion parity" +
                     (gens.empty() ? std::string() : ": " + names) + ", each certified against " + T.summary;
        }
        out.push_back(std::move(f));
        // The wrong version: the first generator (or fermion parity, or the identity) with one letter's sign changed.
        std::vector<int> base(nl, 1);
        if (!gens.empty()) {
          base = signs_of(gens.front());
        } else {
          for (std::size_t l = 0; l < nl; ++l) base[l] = t.letters()[l].fermion ? -1 : 1;
        }
        if (nl > 0) base[static_cast<std::size_t>(wl)] = -base[static_cast<std::size_t>(wl)];
        const std::string failure = certify(T, sign_map(t, base), MapKind::linear);
        Finding w;
        w.what = "wrong solved grading (the sign of " + wl_name + " changed) rejected";
        w.ok = !failure.empty();
        w.detail = w.ok ? "rejected: " + failure : "accepted: the certification is broken";
        out.push_back(std::move(w));
        break;
      }
      case Symmetry::Kind::antiunitary:
      case Symmetry::Kind::charge_conjugation: {
        const bool anti = s.kind == Symmetry::Kind::antiunitary;
        const std::string what = anti ? "antiunitary " + s.name : std::string("charge conjugation");
        std::string error;
        const LinMap m = action_map(model, E, s, error);
        if (!error.empty()) {
          Finding f;
          f.what = what;
          f.ok = false;
          f.detail = error;
          out.push_back(std::move(f));
          break;
        }
        LinMap wrong = m;
        if (nl > 0) scale_letter(wrong, t, wl, QI(-1));
        const MapKind kind = anti ? MapKind::antilinear : MapKind::linear;
        push_pair(out, what, certify(T, m, kind), what + " (the action on " + wl_name + " negated)",
                  certify(T, wrong, kind), T.summary);
        break;
      }
      case Symmetry::Kind::u1: {
        std::vector<Rational> q(nl);
        for (const auto& [letter, v] : s.charges) q[static_cast<std::size_t>(letter_index(model, letter))] = v;
        auto u1_map = [&](const std::vector<Rational>& charge) {
          LinMap m;
          m.image.resize(t.size());
          for (std::uint32_t c = 0; c < t.size(); ++c) {
            const Rational& v = charge[static_cast<std::size_t>(t.letter_of(c))];
            if (!v.is_zero()) m.image[c].emplace_back(c, QI(Rational(0), v));
          }
          return m;
        };
        const LinMap m = u1_map(q);
        std::vector<Rational> wrong = q;
        if (nl > 0) wrong[static_cast<std::size_t>(wl)] += Rational(1);
        const std::string failure = certify(T, m, MapKind::derivation);
        if (failure.empty()) declared.push_back(m);
        push_pair(out, "u1 " + s.name, failure, "u1 " + s.name + " (the charge of " + wl_name + " plus 1)",
                  certify(T, u1_map(wrong), MapKind::derivation), T.summary);
        break;
      }
    }
  }

  // The group factors, through the representations of the letters.
  for (std::size_t g = 0; g < E.groups.size(); ++g) {
    const group::GroupFactor& factor = E.groups[g];
    const std::size_t dim = static_cast<std::size_t>(group::lie_algebra_dimension(factor));
    std::vector<LinMap> gens(dim);
    std::vector<std::string> failures(dim);
    parallel_for(threads, dim, [&](std::size_t k) {
      gens[k] = factor_generator(model, E, factor.name, k);
      failures[k] = certify(T, gens[k], MapKind::derivation);
    });
    Finding f;
    f.what = role_text(factor.role) + " factor " + factor.name + ' ' + group::display_name(factor);
    const bool acts = std::any_of(gens.begin(), gens.end(), [](const LinMap& m) { return !is_zero_map(m); });
    std::size_t first_failure = dim;
    for (std::size_t k = 0; k < dim; ++k) {
      if (!failures[k].empty()) {
        first_failure = k;
        break;
      }
    }
    if (first_failure == dim) {
      f.ok = true;
      f.detail = acts ? std::to_string(dim) + " generators certified against " + T.summary : "acts on no letter";
      for (const LinMap& m : gens) declared.push_back(m);
    } else if (factor.role == group::Role::global && !model.tensors.empty()) {
      // Broken by fixed tensors (docs/MODEL_FORMAT.md §10.8): the certified subalgebra, computed exactly.
      const std::vector<std::vector<Rational>> combos = certified_combinations(T, gens, threads);
      f.ok = true;
      for (const std::vector<Rational>& x : combos) {
        std::vector<QI> a(x.begin(), x.end());
        const LinMap m = combine(gens, a, t.size());
        const std::string failure = certify(T, m, MapKind::derivation);
        if (!failure.empty()) {
          f.ok = false;
          f.detail = "a solution of the subalgebra conditions fails: " + failure;
          break;
        }
        declared.push_back(m);
      }
      if (f.ok) {
        f.detail = "broken by the fixed tensors: certified subalgebra of dimension " + std::to_string(combos.size()) +
                   " of " + std::to_string(dim) + ", against " + T.summary;
      }
    } else {
      f.ok = false;
      f.detail = "generator " + std::to_string(first_failure + 1) + ": " + failures[first_failure];
    }
    out.push_back(std::move(f));
  }

  // Generators named by operators, by commutators (docs/MODEL_FORMAT.md §10.10).
  const WeylAlgebra W1(t, 1);
  auto generators = [&](const std::string& what, const std::vector<std::string>& ops) {
    for (const std::string& name : ops) {
      const ExpandedOperator& o = E.op(name);
      Finding f;
      f.what = what + ' ' + name;
      f.ok = true;
      std::size_t linear = 0;
      for (std::size_t k = 0; k < o.components.size() && f.ok; ++k) {
        try {
          const std::string failure = certify_operator(T, W, o.components[k]);
          if (!failure.empty()) {
            f.ok = false;
            f.detail = indexed(name, o.open_dims, k) + ": " + failure;
            break;
          }
          if (const std::optional<LinMap> m = induced_map(t, W1, o.components[k], point)) {
            declared.push_back(*m);
            ++linear;
          }
        } catch (const std::invalid_argument& e) {
          f.ok = false;
          f.detail = indexed(name, o.open_dims, k) + ": " + e.what();
        }
      }
      if (f.ok) {
        f.detail = std::to_string(o.components.size()) + " component(s) certified by commutators against " + T.summary +
                   "; " + std::to_string(linear) + " act linearly on the letters";
      }
      out.push_back(std::move(f));
    }
  };
  generators("gauge generators", model.gauge_generators);
  generators("global generators", model.global_generators);
  generators("flavour generators", model.flavour_generators);
}

// ---------------------------------------------------------------------------------------------------------------------
// The symmetry audit
// ---------------------------------------------------------------------------------------------------------------------

// A real unknown of the audit: a derivation, by the components it moves.
struct Column {
  std::vector<std::pair<std::uint32_t, Form>> images;   // components increasing, forms nonzero
};

Column make_column(std::map<std::uint32_t, Form>& images) {
  Column col;
  for (auto& [c, f] : images) {
    normalize(f);
    if (!f.empty()) col.images.emplace_back(c, std::move(f));
  }
  return col;
}

using Entries = std::vector<std::tuple<std::uint32_t, std::uint32_t, QI>>;   // (component, image component, value)

Column column_of(const std::vector<std::pair<const Entries*, QI>>& parts) {
  std::map<std::uint32_t, Form> images;
  for (const auto& [entries, scale] : parts) {
    for (const auto& [c, d, v] : *entries) images[c].emplace_back(d, scale * v);
  }
  return make_column(images);
}

std::uint32_t rank_modulo_prime(const exact::SparseMatrix& m, int threads, std::uint64_t* used = nullptr) {
  // 2^61 - 1, 2^62 - 57, 2^63 - 25.
  const std::uint64_t primes[] = {2305843009213693951ULL, 4611686018427387847ULL, 9223372036854775783ULL};
  for (const std::uint64_t p : primes) {
    try {
      const std::uint32_t r = exact::rank_mod_p(m, p, threads);
      if (used) *used = p;
      return r;
    } catch (const std::domain_error&) {
    }
  }
  throw std::runtime_error("the audit system has a denominator divisible by every prime tried");
}

bool brackets_nondegenerate(const ComponentTable& t, int threads) {
  const std::uint32_t n = t.size();
  exact::SparseMatrix m(2 * n);
  for (std::uint32_t a = 0; a < n; ++a) {
    std::vector<std::pair<std::uint32_t, Rational>> re, im;
    for (const auto& [b, w] : t.bracket_row(a)) {
      re.emplace_back(b, w.re());
      re.emplace_back(n + b, -w.im());
      im.emplace_back(b, w.im());
      im.emplace_back(n + b, w.re());
    }
    m.add_row(std::move(re));
    m.add_row(std::move(im));
  }
  return rank_modulo_prime(m, threads) == 2 * n;
}

// The real derivations [J, .] for J in the real form of the quadratic symbols (J^dagger = -J): one column per boson
// pair a <= b and per fermion pair a < b.
std::vector<Column> quadratic_columns(const ComponentTable& t) {
  const std::uint32_t n = t.size();
  std::vector<std::pair<std::uint32_t, std::uint32_t>> keys;
  std::unordered_map<std::uint64_t, std::uint32_t> index;
  auto code = [](std::uint32_t a, std::uint32_t b) { return (static_cast<std::uint64_t>(a) << 32) | b; };
  for (std::uint32_t a = 0; a < n; ++a) {
    for (std::uint32_t b = a; b < n; ++b) {
      if (t.fermion(a) != t.fermion(b) || (t.fermion(a) && a == b)) continue;
      index.emplace(code(a, b), static_cast<std::uint32_t>(keys.size()));
      keys.emplace_back(a, b);
    }
  }
  // [x_a x_b, c] = omega(b, c) x_a + omega(a, c) x_b;
  // [theta_a theta_b, c] = omega(b, c) theta_a - omega(a, c) theta_b.
  auto entries = [&](std::uint32_t k) {
    const auto [a, b] = keys[k];
    Entries e;
    for (const auto& [c, w] : t.bracket_row(b)) e.emplace_back(c, a, w);
    for (const auto& [c, w] : t.bracket_row(a)) e.emplace_back(c, b, t.fermion(a) ? -w : w);
    return e;
  };
  // (x_a x_b)^dagger = s_a s_b x_a* x_b*;  (theta_a theta_b)^dagger = -s_a s_b theta_a* theta_b*.
  auto dagger = [&](std::uint32_t k) -> std::pair<std::uint32_t, int> {
    const auto [a, b] = keys[k];
    const std::uint32_t as = t.conjugate(a);
    const std::uint32_t bs = t.conjugate(b);
    const int s = t.dagger_sign(a) * t.dagger_sign(b);
    if (!t.fermion(a)) return {index.at(code(std::min(as, bs), std::max(as, bs))), s};
    if (as < bs) return {index.at(code(as, bs)), -s};
    return {index.at(code(bs, as)), s};
  };
  std::vector<Column> columns;
  columns.reserve(keys.size());
  std::vector<char> done(keys.size(), 0);
  const QI i = QI::i();
  for (std::uint32_t k = 0; k < keys.size(); ++k) {
    if (done[k]) continue;
    const auto [k2, lambda] = dagger(k);
    done[k] = 1;
    done[k2] = 1;
    const Entries ek = entries(k);
    if (k2 == k) {
      // conj(j) lambda = -j: j real when lambda = -1, imaginary when lambda = +1.
      columns.push_back(column_of({{&ek, lambda < 0 ? QI(1) : i}}));
    } else {
      // j_k = u + i v, j_k2 = -lambda (u - i v).
      const Entries ek2 = entries(k2);
      const QI l(static_cast<long>(lambda));
      columns.push_back(column_of({{&ek, QI(1)}, {&ek2, -l}}));
      columns.push_back(column_of({{&ek, i}, {&ek2, i * l}}));
    }
  }
  return columns;
}

// Every real linear map c -> d between components of the same statistics (M_{c* d*} = s_c s_d conj(M_cd)); used when
// the brackets are degenerate, with the bracket conditions as rows.
std::vector<Column> general_columns(const ComponentTable& t) {
  const std::uint32_t n = t.size();
  std::vector<Column> columns;
  const QI i = QI::i();
  for (std::uint32_t c = 0; c < n; ++c) {
    for (std::uint32_t d = 0; d < n; ++d) {
      if (t.fermion(c) != t.fermion(d)) continue;
      const std::uint32_t cs = t.conjugate(c);
      const std::uint32_t ds = t.conjugate(d);
      const QI s(static_cast<long>(t.dagger_sign(c) * t.dagger_sign(d)));
      const Entries e1{{c, d, QI(1)}};
      if (cs == c && ds == d) {
        columns.push_back(column_of({{&e1, s == QI(1) ? QI(1) : i}}));
        continue;
      }
      if (std::make_pair(cs, ds) < std::make_pair(c, d)) continue;   // the pair is made at (c*, d*)
      const Entries e2{{cs, ds, QI(1)}};
      columns.push_back(column_of({{&e1, QI(1)}, {&e2, s}}));
      columns.push_back(column_of({{&e1, i}, {&e2, -(i * s)}}));
    }
  }
  return columns;
}

// A symbol at the audit point, each term as its sorted components (a boson repeated by its exponent).
struct NumTerm {
  std::vector<std::uint32_t> comps;
  QI coef;
};
using NumSymbol = std::vector<NumTerm>;

NumSymbol at_point(const Symbol& s, std::span<const Rational> point) {
  NumSymbol out;
  for (const auto& [m, p] : s.terms()) {
    QI v = p.evaluate(point);
    if (v.is_zero()) continue;
    NumTerm t;
    for (const auto& [c, e] : m.bosons) t.comps.insert(t.comps.end(), e, c);
    t.comps.insert(t.comps.end(), m.fermions.begin(), m.fermions.end());
    std::sort(t.comps.begin(), t.comps.end());
    t.coef = std::move(v);
    out.push_back(std::move(t));
  }
  return out;
}

struct KeyHash {
  std::size_t operator()(const std::vector<std::uint32_t>& v) const noexcept {
    std::uint64_t h = 1469598103934665603ULL;
    for (const std::uint32_t x : v) {
      h ^= x;
      h *= 1099511628211ULL;
      h ^= h >> 29;
    }
    return static_cast<std::size_t>(h);
  }
};

// The rows of the audit, keyed by the condition (a target and a monomial, or a bracket), with complex entries on real
// unknowns.
class RowSet {
 public:
  void add(const std::vector<std::uint32_t>& key, std::uint32_t column, QI value) {
    const auto [it, fresh] = index_.try_emplace(key, static_cast<std::uint32_t>(rows_.size()));
    if (fresh) rows_.emplace_back();
    rows_[it->second].emplace_back(column, std::move(value));
  }
  // The rows over Q, the real and the imaginary part of each, in the order the rows were first met. Consumes the set.
  void take_real_rows(std::vector<exact::SparseRow>& out) {
    index_.clear();
    for (auto& row : rows_) {
      std::sort(row.begin(), row.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
      exact::SparseRow re, im;
      for (std::size_t k = 0; k < row.size();) {
        QI v = row[k].second;
        std::size_t j = k + 1;
        while (j < row.size() && row[j].first == row[k].first) v += row[j++].second;
        if (!v.re().is_zero()) re.emplace_back(row[k].first, v.re());
        if (!v.im().is_zero()) im.emplace_back(row[k].first, v.im());
        k = j;
      }
      if (!re.empty()) out.push_back(std::move(re));
      if (!im.empty()) out.push_back(std::move(im));
      row = {};
    }
    rows_.clear();
  }

 private:
  std::unordered_map<std::vector<std::uint32_t>, std::uint32_t, KeyHash> index_;
  std::vector<std::vector<std::pair<std::uint32_t, QI>>> rows_;
};

constexpr std::uint32_t kBracketTarget = 0xFFFFFFFFU;

// The rows "sum_u t_u D_u(target) = 0", one per monomial of the result.
void derivation_rows(RowSet& rows, std::uint32_t target, const NumSymbol& terms, const std::vector<Column>& columns,
                     const std::vector<char>& fermion) {
  std::vector<std::vector<std::uint32_t>> occ(fermion.size());
  for (std::uint32_t i = 0; i < terms.size(); ++i) {
    const auto& c = terms[i].comps;
    for (std::size_t k = 0; k < c.size(); ++k) {
      if (k == 0 || c[k] != c[k - 1]) occ[c[k]].push_back(i);
    }
  }
  std::vector<std::uint32_t> key;
  for (std::uint32_t u = 0; u < columns.size(); ++u) {
    for (const auto& [c, img] : columns[u].images) {
      for (const std::uint32_t i : occ[c]) {
        const NumTerm& term = terms[i];
        const auto& comps = term.comps;
        const auto range = std::equal_range(comps.begin(), comps.end(), c);
        const long mult = static_cast<long>(range.second - range.first);
        for (const auto& [d, beta] : img) {
          bool negative = false;
          if (fermion[c]) {
            if (d != c && std::binary_search(comps.begin(), comps.end(), d)) continue;
            const std::uint32_t lo = std::min(c, d);
            const std::uint32_t hi = std::max(c, d);
            for (const std::uint32_t x : comps) {
              if (x > lo && x < hi && fermion[x]) negative = !negative;
            }
          }
          key.clear();
          key.push_back(target);
          bool removed = false, inserted = false;
          for (const std::uint32_t x : comps) {
            if (!removed && x == c) {
              removed = true;
              continue;
            }
            if (!inserted && d <= x) {
              key.push_back(d);
              inserted = true;
            }
            key.push_back(x);
          }
          if (!inserted) key.push_back(d);
          QI v = term.coef * beta;
          if (!fermion[c] && mult != 1) v *= QI(mult);
          if (negative) v = -v;
          rows.add(key, u, std::move(v));
        }
      }
    }
  }
}

// The span unknowns: "- (x + i y) part" added to the rows of `target`, with x at `column` and y at `column + 1`.
void span_rows(RowSet& rows, std::uint32_t target, const NumSymbol& part, std::uint32_t column) {
  std::vector<std::uint32_t> key;
  const QI i = QI::i();
  for (const NumTerm& t : part) {
    key.assign(1, target);
    key.insert(key.end(), t.comps.begin(), t.comps.end());
    rows.add(key, column, -t.coef);
    rows.add(key, column + 1, -(i * t.coef));
  }
}

// [D a, b} + [a, D b} = 0 for every pair of components.
void bracket_rows(RowSet& rows, const std::vector<Column>& columns, const ComponentTable& t) {
  std::vector<std::uint32_t> key(3);
  key[0] = kBracketTarget;
  for (std::uint32_t u = 0; u < columns.size(); ++u) {
    for (const auto& [a, img] : columns[u].images) {
      for (const auto& [d, alpha] : img) {
        for (const auto& [b, w] : t.bracket_row(d)) {   // [D a, b}
          key[1] = a;
          key[2] = b;
          rows.add(key, u, alpha * w);
        }
        for (const auto& [b, w] : t.bracket_row(d)) {   // [b, D a}, with b paired to d
          key[1] = b;
          key[2] = a;
          rows.add(key, u, alpha * t.bracket(b, d));
        }
      }
    }
  }
}

// The components of the parts that are independent at the point (the span unknowns are taken over these only, so the
// unknowns are fixed by the derivation).
std::vector<std::uint32_t> independent(const std::vector<NumSymbol>& parts) {
  Span<std::vector<std::uint32_t>> span;
  std::vector<std::uint32_t> out;
  for (std::uint32_t p = 0; p < parts.size(); ++p) {
    KVec<std::vector<std::uint32_t>> v;
    for (const NumTerm& t : parts[p]) v.emplace_back(t.comps, t.coef);
    std::sort(v.begin(), v.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
    if (span.add(v)) out.push_back(p);
  }
  return out;
}

std::string form_text(const ComponentTable& t, const Form& f) {
  std::string s;
  for (const auto& [d, v] : f) {
    if (!s.empty()) s += " + ";
    s += "(" + v.str() + ") " + t.describe(d);
  }
  return s;
}

std::string map_text(const ComponentTable& t, const LinMap& m) {
  std::string s;
  std::size_t shown = 0, total = 0;
  for (std::uint32_t c = 0; c < m.image.size(); ++c) {
    if (m.image[c].empty()) continue;
    ++total;
    if (shown >= 16) continue;
    ++shown;
    s += (s.empty() ? std::string() : std::string("; ")) + t.describe(c) + " -> " + form_text(t, m.image[c]);
  }
  if (total > shown) s += "; and " + std::to_string(total - shown) + " more components";
  return s;
}

AuditResult run_audit(const Model& model, const ExpandedModel& E, std::span<const Rational> point,
                      const std::vector<LinMap>& declared, int threads) {
  AuditResult r;
  r.point.assign(point.begin(), point.end());
  const ComponentTable& t = E.components;
  const std::uint32_t n = t.size();
  Span<MapKey> dspan;
  for (const LinMap& m : declared) dspan.add(flatten_map(m));
  r.declared_dimension = dspan.rank();

  const bool quadratic = brackets_nondegenerate(t, threads);
  const std::vector<Column> columns = quadratic ? quadratic_columns(t) : general_columns(t);
  const auto nt = static_cast<std::uint32_t>(columns.size());
  std::vector<char> fermion(n, 0);
  for (std::uint32_t c = 0; c < n; ++c) fermion[c] = t.fermion(c) ? 1 : 0;

  NumSymbol h;
  if (!model.hamiltonian.empty()) h = at_point(E.op(model.hamiltonian).components.at(0), point);
  auto collect = [&](const std::vector<std::string>& ops) {
    std::vector<NumSymbol> v;
    for (const std::string& name : ops) {
      for (const Symbol& s : E.op(name).components) v.push_back(at_point(s, point));
    }
    return v;
  };
  const std::vector<NumSymbol> g = collect(model.gauge_generators);
  const std::vector<NumSymbol> q = collect(model.supercharges);

  std::vector<exact::SparseRow> rows;
  std::uint32_t cols = nt;
  if (!quadratic) {
    RowSet rs;
    bracket_rows(rs, columns, t);
    rs.take_real_rows(rows);
  }
  std::uint64_t bound = 0;
  auto matrix = [&]() {
    exact::SparseMatrix m(cols);
    for (const exact::SparseRow& row : rows) m.add_row(row);
    return m;
  };
  auto measure = [&]() { bound = cols - rank_modulo_prime(matrix(), threads); };
  const auto declared_dim = static_cast<std::uint64_t>(r.declared_dimension);

  // Stage 1: H annihilated.
  {
    RowSet rs;
    if (!h.empty()) derivation_rows(rs, 0, h, columns, fermion);
    rs.take_real_rows(rows);
    measure();
  }
  // Stage 2: the gauge generators into their span; stage 3: the supercharges into theirs.
  auto stage = [&](const std::vector<NumSymbol>& parts, std::uint32_t first_target) {
    if (bound <= declared_dim || parts.empty()) return;
    const std::vector<std::uint32_t> basis = independent(parts);
    RowSet rs;
    for (std::uint32_t p = 0; p < parts.size(); ++p) {
      derivation_rows(rs, first_target + p, parts[p], columns, fermion);
      for (std::size_t j = 0; j < basis.size(); ++j) {
        span_rows(rs, first_target + p, parts[basis[j]], cols + 2 * static_cast<std::uint32_t>(p * basis.size() + j));
      }
    }
    cols += 2 * static_cast<std::uint32_t>(parts.size() * basis.size());
    rs.take_real_rows(rows);
    measure();
  };
  stage(g, 1);
  stage(q, 1 + static_cast<std::uint32_t>(g.size()));

  r.upper_bound = static_cast<int>(bound);
  if (bound == declared_dim) {
    r.complete = true;
    return r;
  }
  if (bound < declared_dim) return r;   // inconsistent: a certified symmetry is not a solution; failed

  // The bound exceeds the certified dimension: the exact null space names the extra generators, each reduced modulo
  // the certified ones and the extras before it (a reduced generator is still a symmetry: a combination of them).
  const std::vector<std::vector<Rational>> null = exact::nullspace(matrix(), threads);
  Span<MapKey> all = dspan;
  for (const std::vector<Rational>& v : null) {
    LinMap m;
    m.image.resize(n);
    for (std::uint32_t u = 0; u < nt; ++u) {
      if (v[u].is_zero()) continue;
      for (const auto& [c, img] : columns[u].images) {
        for (const auto& [d, x] : img) m.image[c].emplace_back(d, x * QI(v[u]));
      }
    }
    for (Form& f : m.image) normalize(f);
    const KVec<MapKey> flat = flatten_map(m);
    const KVec<MapKey> rest = all.remainder(flat);
    if (rest.empty()) continue;
    all.add(flat);
    LinMap reduced;
    reduced.image.resize(n);
    for (const auto& [key, x] : rest) reduced.image[key.first].emplace_back(key.second, x);
    r.extra.push_back(map_text(t, reduced));
  }
  if (r.extra.empty()) r.complete = true;   // the bound modulo the prime was not sharp; the exact space has no extra
  return r;
}

std::vector<Rational> default_point(std::size_t count) {
  std::vector<long> primes;
  for (long x = 2; primes.size() < count + 4; ++x) {
    bool prime = true;
    for (const long p : primes) {
      if (p * p > x) break;
      if (x % p == 0) {
        prime = false;
        break;
      }
    }
    if (prime) primes.push_back(x);
  }
  std::vector<Rational> v;
  for (std::size_t j = 0; j < count; ++j) v.emplace_back(primes[j + 3], primes[j + 1]);
  return v;
}

bool all_ok(const std::vector<Finding>& f) {
  return !f.empty() && std::all_of(f.begin(), f.end(), [](const Finding& x) { return x.ok; });
}

}  // namespace

bool CheckReport::closure_verified() const { return all_ok(closure); }
bool CheckReport::hermiticity_verified() const { return all_ok(hermiticity); }
bool CheckReport::symmetries_certified() const { return all_ok(symmetries); }
bool CheckReport::audit_complete() const { return audit.complete; }
bool CheckReport::passed() const {
  return closure_verified() && hermiticity_verified() && symmetries_certified() && audit_complete();
}

std::vector<std::array<std::string, 3>> CheckReport::gate_rows() const {
  std::string audit_value = "failed";
  if (audit.complete) {
    audit_value = "complete";
  } else if (!audit.extra.empty()) {
    audit_value = "extra:" + std::to_string(audit.extra.size());
  }
  return {
      {"check@closure", "exact", closure_verified() ? "verified" : "failed"},
      {"check@hermiticity", "exact", hermiticity_verified() ? "verified" : "failed"},
      {"check@symmetries", "exact", symmetries_certified() ? "certified" : "failed"},
      {"check@symmetry_audit", "exact", audit_value},
  };
}

std::string CheckReport::text() const {
  std::string s;
  auto put = [&](const std::string& section, const std::vector<Finding>& findings) {
    for (const Finding& f : findings) {
      s += section;
      s += f.ok ? ": ok: " : ": FAILED: ";
      s += f.what;
      if (!f.detail.empty()) s += ": " + f.detail;
      s += '\n';
    }
  };
  put("closure", closure);
  put("hermiticity", hermiticity);
  put("symmetries", symmetries);
  std::string point;
  for (const Rational& v : audit.point) point += (point.empty() ? std::string() : std::string(", ")) + v.str();
  s += "symmetry_audit: ";
  s += audit.complete ? "ok: complete" : (audit.extra.empty() ? "FAILED: inconsistent" : "FAILED: extra symmetry");
  s += ": certified dimension " + std::to_string(audit.declared_dimension) + ", upper bound " +
       std::to_string(audit.upper_bound) + ", at the point (" + point + ")\n";
  for (const std::string& e : audit.extra) s += "symmetry_audit: extra generator: " + e + "\n";
  return s;
}

CheckReport check_model(const Model& model, const Settings& settings, const CheckOptions& options) {
  const int threads = std::max(1, options.threads);
  const ExpandedModel E = expand(model, settings, threads);
  const WeylAlgebra W(E.components, threads);
  std::vector<Rational> point = options.audit_point;
  if (point.empty()) point = default_point(E.symbolic.names.size());
  if (point.size() != E.symbolic.names.size()) {
    throw std::invalid_argument("the audit point needs one value per symbolic parameter (" +
                                std::to_string(E.symbolic.names.size()) + "), not " + std::to_string(point.size()));
  }
  CheckReport r;
  check_closures(model, settings, E, W, threads, r.closure);
  check_hermiticity(model, settings, E, W, threads, r.hermiticity);
  std::vector<LinMap> declared;
  check_symmetries(model, E, W, point, threads, r.symmetries, declared);
  r.audit = run_audit(model, E, point, declared, threads);
  r.observables = observable_parities(E);
  for (const Symmetry& s : model.symmetries)
    if (s.kind == Symmetry::Kind::gradings_solve) {
      r.gradings = sign_gradings(model, E);
      break;
    }
  return r;
}

std::vector<std::vector<int>> sign_gradings(const Model& model, const ExpandedModel& expanded) {
  std::vector<std::vector<int>> out;
  for (const Bits& generator : solve_gradings(model, expanded)) out.push_back(signs_of(generator));
  return out;
}

}  // namespace mqm::model

namespace mqm::model {

std::string gradings_table(const std::vector<std::vector<int>>& gradings) {
  std::string out = "name\tsigns\n";
  for (std::size_t k = 0; k < gradings.size(); ++k) {
    out += "gradings#" + std::to_string(k + 1) + '\t';
    for (std::size_t l = 0; l < gradings[k].size(); ++l) {
      if (l) out += ',';
      out += std::to_string(gradings[k][l]);
    }
    out += '\n';
  }
  return out;
}

std::vector<std::vector<int>> parse_gradings_table(const std::string& text) {
  std::vector<std::vector<int>> out;
  std::size_t a = text.find('\n');
  if (text.compare(0, a, "name\tsigns") != 0) throw std::runtime_error("gradings: a table of another format");
  while (a != std::string::npos && a + 1 < text.size()) {
    const std::size_t e = text.find('\n', a + 1);
    const std::string row = text.substr(a + 1, e == std::string::npos ? std::string::npos : e - a - 1);
    a = e;
    const std::size_t tab = row.find('\t');
    if (tab == std::string::npos) throw std::runtime_error("gradings: a row without signs: " + row);
    std::vector<int> signs;
    for (std::size_t p = tab + 1; p <= row.size();) {
      const std::size_t q = std::min(row.find(',', p), row.size());
      const int s = std::stoi(row.substr(p, q - p));
      if (s != 1 && s != -1) throw std::runtime_error("gradings: a sign other than 1 or -1: " + row);
      signs.push_back(s);
      p = q + 1;
    }
    out.push_back(std::move(signs));
  }
  return out;
}

}  // namespace mqm::model

namespace mqm::model {

std::vector<ObservableParities> observable_parities(const ExpandedModel& expanded) {
  const algebra::ComponentTable& t = expanded.components;
  const std::size_t nl = t.letters().size();
  std::vector<ObservableParities> out;
  for (const ExpandedOperator& o : expanded.observables) {
    std::set<std::vector<int>> rows(o.parity_rows.begin(), o.parity_rows.end());   // an observable from its words
    for (const algebra::Symbol& s : o.components)
      for (const auto& [m, coefficient] : s.terms()) {
        (void)coefficient;
        std::vector<int> r(nl, 0);
        for (const auto& [c, e] : m.bosons) r[static_cast<std::size_t>(t.letter_of(c))] ^= static_cast<int>(e & 1U);
        for (const std::uint32_t c : m.fermions) r[static_cast<std::size_t>(t.letter_of(c))] ^= 1;
        rows.insert(std::move(r));
      }
    out.push_back(ObservableParities{o.name, std::vector<std::vector<int>>(rows.begin(), rows.end())});
  }
  return out;
}

std::string observables_table(const std::vector<ObservableParities>& observables) {
  std::string out = "name\tparities\n";
  for (const ObservableParities& o : observables) {
    out += o.name;
    out += '\t';
    for (std::size_t k = 0; k < o.rows.size(); ++k) {
      if (k) out += ',';
      for (int b : o.rows[k]) out += static_cast<char>('0' + b);
    }
    out += '\n';
  }
  return out;
}

std::vector<ObservableParities> parse_observables_table(const std::string& text) {
  std::vector<ObservableParities> out;
  std::size_t a = text.find('\n');
  if (text.compare(0, a, "name\tparities") != 0) throw std::runtime_error("observables: a table of another format");
  while (a != std::string::npos && a + 1 < text.size()) {
    const std::size_t e = text.find('\n', a + 1);
    const std::string row = text.substr(a + 1, e == std::string::npos ? std::string::npos : e - a - 1);
    a = e;
    const std::size_t tab = row.find('\t');
    if (tab == std::string::npos) throw std::runtime_error("observables: a row without parities: " + row);
    ObservableParities o;
    o.name = row.substr(0, tab);
    for (std::size_t p = tab + 1; p < row.size();) {
      const std::size_t q = std::min(row.find(',', p), row.size());
      std::vector<int> bits;
      for (std::size_t i = p; i < q; ++i) {
        if (row[i] != '0' && row[i] != '1') throw std::runtime_error("observables: a parity other than 0 or 1: " + row);
        bits.push_back(row[i] - '0');
      }
      o.rows.push_back(std::move(bits));
      p = q + 1;
    }
    out.push_back(std::move(o));
  }
  return out;
}

}  // namespace mqm::model
