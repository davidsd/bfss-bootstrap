#include "plan/operators.h"

#include <algorithm>
#include <functional>
#include <map>
#include <stdexcept>
#include <tuple>

#include "tensor/modp_primitives.h"
#include "tensor/basis.h"

namespace mqm::plan {
namespace {

struct RepInfo {
  int factor = -1;
  group::RepKind kind = group::RepKind::vector;
  exact::Rational charge;
};

// One index occurrence in a term: a letter slot or a tensor slot, with its label and representation.
struct Occ {
  int label = 0;
  bool letter = false;  // a contravariant slot (a letter's, or Dual's g^{ab} T_b): two of them join through the metric
  RepInfo rep;
  bool known = true;  // false for a delta slot until the other end tells its representation
};

struct Partial {
  exact::QI coef = exact::QI(1);
  std::vector<LetterUse> letters;
  std::vector<modp::Tensor> nodes;
  std::map<std::string, std::vector<Occ>> occ;
  std::vector<std::pair<std::size_t, std::size_t>> deltas;  // node indices of identity nodes awaiting their size
};

struct Ctx {
  const modp::Fp& f;
  const model::Model& model;
  const model::ExpandedModel& ex;
  const plan::Plan& plan;
  int next = 0;
  std::map<std::string, RepInfo> reps;  // rep name -> factor, kind, charge
  int gauge = -1;                       // the factor with role gauge
  int spin = -1;                        // the Spin(d) factor gamma matrices belong to
};

exact::QI coefficient(const Ctx& c, const model::Coefficient& k) {
  using Op = model::Coefficient::Op;
  switch (k.op) {
    case Op::number: return exact::QI(k.number);
    case Op::imaginary_unit: return exact::QI::i();
    case Op::parameter:
      for (const auto& [name, value] : c.ex.bound)
        if (name == k.parameter) return exact::QI(value);
      throw std::invalid_argument("compile_operator: symbolic parameter " + k.parameter + " (not supported yet)");
    case Op::add: return coefficient(c, k.args[0]) + coefficient(c, k.args[1]);
    case Op::sub: return coefficient(c, k.args[0]) - coefficient(c, k.args[1]);
    case Op::mul: return coefficient(c, k.args[0]) * coefficient(c, k.args[1]);
    case Op::div: return coefficient(c, k.args[0]) / coefficient(c, k.args[1]);
    case Op::pow: return coefficient(c, k.args[0]).pow(k.exponent);
    case Op::neg: return -coefficient(c, k.args[0]);
  }
  throw std::logic_error("compile_operator: coefficient");
}

int letter_index(const Ctx& c, const std::string& name) {
  for (std::size_t L = 0; L < c.plan.letters.size(); ++L)
    if (c.plan.letters[L].name == name) return static_cast<int>(L);
  throw std::invalid_argument("compile_operator: unknown letter " + name);
}

const model::Letter& ast_letter(const Ctx& c, const std::string& name) {
  for (const auto& l : c.model.letters)
    if (l.name == name) return l;
  throw std::invalid_argument("compile_operator: unknown letter " + name);
}

// The plan's part of letter L in group factor `factor` (one per factor: a letter with two slots in one factor is
// refused rather than conflated).
int part_of(const Ctx& c, int L, int factor) {
  int part = -1;
  const auto& parts = c.plan.letters[L].rep.parts;
  for (std::size_t k = 0; k < parts.size(); ++k) {
    if (parts[k].factor != factor) continue;
    if (part >= 0)
      throw std::invalid_argument("compile_operator: letter " + c.plan.letters[L].name +
                                  " has two slots in one group factor (not supported yet)");
    part = static_cast<int>(k);
  }
  if (part < 0) throw std::logic_error("compile_operator: a letter part is missing from the plan");
  return part;
}

// The representations of the model's reps by name, and the gauge and Spin factors.
void setup(Ctx& c) {
  for (std::size_t k = 0; k < c.plan.factors.size(); ++k) {
    if (c.plan.factors[k].role == group::Role::gauge && c.gauge < 0) c.gauge = static_cast<int>(k);
    if (c.plan.factors[k].type == group::GroupType::spin && c.spin < 0) c.spin = static_cast<int>(k);
  }
  for (const model::Rep& r : c.model.reps) {
    RepInfo ri;
    for (std::size_t k = 0; k < c.plan.factors.size(); ++k)
      if (c.plan.factors[k].name == r.group) ri.factor = static_cast<int>(k);
    if (ri.factor < 0) throw std::invalid_argument("compile_operator: rep " + r.name + " of an unknown group");
    ri.kind = r.kind;
    if (r.charge) ri.charge = coefficient(c, *r.charge).re();
    c.reps[r.name] = ri;
  }
}

// A letter occurrence: every representation part gets a fresh label; the written indices name the parts in order,
// skipping the gauge part when `gauge_label` is given (matrix notation: the gauge index is the trace's).
void add_letter(Ctx& c, Partial& p, const std::string& name, const std::vector<std::string>& indices, int gauge_label) {
  const int L = letter_index(c, name);
  const model::Letter& al = ast_letter(c, name);
  LetterUse use;
  use.letter = L;
  use.labels.assign(c.plan.letters[L].rep.parts.size(), -1);
  std::size_t written = 0;
  for (const std::string& repname : al.reps) {
    const RepInfo& ri = c.reps.at(repname);
    const int part = part_of(c, L, ri.factor);
    int label;
    if (gauge_label >= 0 && ri.factor == c.gauge) {
      label = gauge_label;
    } else {
      if (written >= indices.size())
        throw std::invalid_argument("compile_operator: letter " + name + " has fewer indices than representations");
      label = c.next++;
      p.occ[indices[written++]].push_back(Occ{label, true, ri, true});
    }
    use.labels[part] = label;
  }
  if (written != indices.size()) throw std::invalid_argument("compile_operator: letter " + name + " has extra indices");
  p.letters.push_back(std::move(use));
}

Partial merge(const Partial& a, const Partial& b) {
  Partial c = a;
  c.coef = a.coef * b.coef;
  c.letters.insert(c.letters.end(), b.letters.begin(), b.letters.end());
  const std::size_t base = c.nodes.size();
  c.nodes.insert(c.nodes.end(), b.nodes.begin(), b.nodes.end());
  for (const auto& [n, v] : b.occ) c.occ[n].insert(c.occ[n].end(), v.begin(), v.end());
  for (auto [x, y] : b.deltas) c.deltas.emplace_back(x + base, y + base);
  return c;
}

std::vector<Partial> product(const std::vector<Partial>& a, const std::vector<Partial>& b) {
  std::vector<Partial> out;
  for (const Partial& x : a)
    for (const Partial& y : b) out.push_back(merge(x, y));
  return out;
}

// A flattened matrix product: atomic factors (a letter with its indices, or Dual[a]) and a sign from commutators.
struct Atom {
  bool dual = false;
  std::string letter;
  std::vector<std::string> indices;
};
using Flat = std::pair<int, std::vector<Atom>>;

std::vector<Flat> flatten(const model::MatrixProduct& mp) {
  std::vector<Flat> acc{{1, {}}};
  for (const model::MatrixFactor& mf : mp.factors) {
    std::vector<Flat> next;
    if (mf.kind == model::MatrixFactor::Kind::commutator) {
      const std::vector<Flat> L = flatten(*mf.left), R = flatten(*mf.right);
      for (const Flat& a : acc)
        for (const Flat& l : L)
          for (const Flat& r : R) {
            Flat lr = a, rl = a;
            lr.first *= l.first * r.first;
            lr.second.insert(lr.second.end(), l.second.begin(), l.second.end());
            lr.second.insert(lr.second.end(), r.second.begin(), r.second.end());
            rl.first *= -l.first * r.first;
            rl.second.insert(rl.second.end(), r.second.begin(), r.second.end());
            rl.second.insert(rl.second.end(), l.second.begin(), l.second.end());
            next.push_back(std::move(lr));
            next.push_back(std::move(rl));
          }
    } else {
      Atom at;
      at.dual = mf.kind == model::MatrixFactor::Kind::dual;
      at.letter = mf.letter;
      at.indices = mf.indices;
      for (Flat a : acc) {
        a.second.push_back(at);
        next.push_back(std::move(a));
      }
    }
    acc = std::move(next);
  }
  return acc;
}

modp::Tensor from_matrix(const modp::Fp& f, const exact::DenseMatrix& m, int la, int lb) {
  modp::Tensor t{{la, lb}, {m.rows, m.cols}, {}};
  t.data.resize(t.size());
  for (int r = 0; r < m.rows; ++r)
    for (int s = 0; s < m.cols; ++s) t.data[static_cast<std::size_t>(r) * m.cols + s] = f.from_qi(m.at(r, s));
  return t;
}

// Tr(product): a cycle of adjoint generators in the defining representation through every atom's gauge label.
std::vector<Partial> trace(Ctx& c, const model::MatrixProduct& mp) {
  if (c.gauge < 0) throw std::invalid_argument("compile_operator: Tr without a gauge factor");
  const group::GroupFactor& g = c.plan.factors[c.gauge];
  std::vector<Partial> out;
  for (const Flat& flat : flatten(mp)) {
    Partial p;
    p.coef = exact::QI(flat.first);
    const std::size_t k = flat.second.size();
    const int first = c.next;
    c.next += static_cast<int>(k);  // defining-representation labels d_0 .. d_{k-1}
    for (std::size_t i = 0; i < k; ++i) {
      const Atom& at = flat.second[i];
      const int gl = c.next++;
      const int di = first + static_cast<int>(i), dj = first + static_cast<int>((i + 1) % k);
      p.nodes.push_back(modp::adjoint_in_defining(c.f, g, gl, di, dj));
      if (at.dual) {
        // Dual[a] = g^{ab} T_b: the inverse metric joins the written index a to the generator's index b
        if (at.indices.size() != 1) throw std::invalid_argument("compile_operator: Dual takes one adjoint index");
        const tensor::RepBasis& b = tensor::rep_basis(g, group::RepKind::adjoint);
        const int la = c.next++;
        p.nodes.push_back(from_matrix(c.f, b.inverse_metric, la, gl));
        p.occ[at.indices[0]].push_back(Occ{la, true, RepInfo{c.gauge, group::RepKind::adjoint, {}}, true});  // contravariant
      } else {
        add_letter(c, p, at.letter, at.indices, gl);
      }
    }
    out.push_back(std::move(p));
  }
  return out;
}

std::vector<Partial> expression(Ctx& c, const model::Expression& e);

std::vector<Partial> tensor_factor(Ctx& c, const model::Factor& fa) {
  const std::string& name = fa.name;
  if (name == "Gamma" || name == "GammaAS") {
    if (c.spin < 0) throw std::invalid_argument("compile_operator: Gamma without a Spin factor");
    if (fa.spinor_indices.size() != 2) throw std::invalid_argument("compile_operator: Gamma takes two spinor indices");
    const int d = c.plan.factors[c.spin].n;
    const RepInfo vec{c.spin, group::RepKind::vector, {}}, spi{c.spin, group::RepKind::spinor, {}};
    std::vector<int> perm(fa.indices.size());
    for (std::size_t k = 0; k < perm.size(); ++k) perm[k] = static_cast<int>(k);
    std::vector<Partial> out;
    long fact = 1;
    for (std::size_t k = 2; k <= perm.size(); ++k) fact *= static_cast<long>(k);
    do {  // GammaAS: (1/k!) sum over orders with signs; Gamma: the single written order
      int sign = 1;
      for (std::size_t x = 0; x < perm.size(); ++x)
        for (std::size_t y = x + 1; y < perm.size(); ++y)
          if (perm[x] > perm[y]) sign = -sign;
      Partial p;
      p.coef = name == "GammaAS" ? exact::QI(exact::Rational(sign) / exact::Rational(fact)) : exact::QI(1);
      const int la = c.next++, lb = c.next++;
      p.occ[fa.spinor_indices[0]].push_back(Occ{la, false, spi, true});
      p.occ[fa.spinor_indices[1]].push_back(Occ{lb, false, spi, true});
      int prev = la;
      for (std::size_t k = 0; k < perm.size(); ++k) {
        const int lI = c.next++;
        p.occ[fa.indices[perm[k]]].push_back(Occ{lI, false, vec, true});
        const int nxt = (k + 1 == perm.size()) ? lb : c.next++;
        p.nodes.push_back(modp::gamma(c.f, d, lI, prev, nxt));
        prev = nxt;
      }
      if (perm.empty()) p.nodes.push_back(modp::metric(c.f, c.plan.factors[c.spin], group::RepKind::spinor, {}, la, lb));
      out.push_back(std::move(p));
      if (name == "Gamma") break;
    } while (std::next_permutation(perm.begin(), perm.end()));
    return out;
  }
  if (name == "Commutant") {  // Commutant[r](a, b): the r-th commutant matrix of the Spin factor's module
    if (c.spin < 0) throw std::invalid_argument("compile_operator: Commutant without a Spin factor");
    if (fa.spinor_indices.size() != 2) throw std::invalid_argument("compile_operator: Commutant takes two spinor indices");
    if (fa.indices.size() != 1) throw std::invalid_argument("compile_operator: Commutant takes one commutant index");
    const int d = c.plan.factors[c.spin].n;
    const RepInfo com{c.spin, group::RepKind::commutant, {}}, spi{c.spin, group::RepKind::spinor, {}};
    Partial p;
    const int lr = c.next++, la = c.next++, lb = c.next++;
    p.occ[fa.indices[0]].push_back(Occ{lr, false, com, true});
    p.occ[fa.spinor_indices[0]].push_back(Occ{la, false, spi, true});
    p.occ[fa.spinor_indices[1]].push_back(Occ{lb, false, spi, true});
    p.nodes.push_back(modp::commutant(c.f, d, lr, la, lb));
    return {p};
  }
  if (name == "delta") {
    if (fa.indices.size() != 2) throw std::invalid_argument("compile_operator: delta takes two indices");
    Partial p;
    const int la = c.next++, lb = c.next++;
    p.occ[fa.indices[0]].push_back(Occ{la, false, {}, false});
    p.occ[fa.indices[1]].push_back(Occ{lb, false, {}, false});
    p.nodes.push_back(modp::Tensor{{la, lb}, {0, 0}, {}});  // sized when the indices' representation is known
    p.deltas.emplace_back(p.nodes.size() - 1, p.nodes.size() - 1);
    return {p};
  }
  // a declared tensor (docs/MODEL_FORMAT.md §10.5): one node of its exact components on fresh labels, each slot typed by
  // the declaration's representation (covariant, as Gamma and delta); indices in [...] then (...), in slot order
  for (const model::Tensor& td : c.model.tensors) {
    if (td.name != name) continue;
    std::vector<std::string> written = fa.indices;
    written.insert(written.end(), fa.spinor_indices.begin(), fa.spinor_indices.end());
    if (written.size() != td.slots.size())
      throw std::invalid_argument("compile_operator: tensor " + name + " takes " + std::to_string(td.slots.size()) +
                                  " indices");
    std::vector<int> dims;
    const std::vector<exact::QI> comps = model::tensor_components(c.model, c.ex, name, dims);
    Partial p;
    modp::Tensor t;
    for (std::size_t k = 0; k < td.slots.size(); ++k) {
      const auto ri = c.reps.find(td.slots[k].rep);
      if (ri == c.reps.end()) throw std::invalid_argument("compile_operator: tensor " + name + ": unknown representation");
      const int label = c.next++;
      t.labels.push_back(label);
      t.dims.push_back(dims[k]);
      p.occ[written[k]].push_back(Occ{label, false, ri->second, true});
    }
    t.data.resize(comps.size());
    for (std::size_t k = 0; k < comps.size(); ++k) t.data[k] = c.f.from_qi(comps[k]);
    p.nodes.push_back(std::move(t));
    return {p};
  }
  throw std::invalid_argument("compile_operator: tensor " + name + " (not supported yet)");
}

std::vector<Partial> factor(Ctx& c, const model::Factor& fa) {
  using K = model::Factor::Kind;
  switch (fa.kind) {
    case K::letter: {
      Partial p;
      add_letter(c, p, fa.name, fa.indices, -1);
      return {p};
    }
    case K::trace: return trace(c, *fa.product);
    case K::tensor: return tensor_factor(c, fa);
    case K::group: return expression(c, *fa.inner);
    case K::op: {
      const model::Operator* op = nullptr;
      for (const auto& o : c.model.operators)
        if (o.name == fa.name) op = &o;
      if (!op) throw std::invalid_argument("compile_operator: unknown operator " + fa.name);
      if (fa.indices.size() != op->open.size()) throw std::invalid_argument("compile_operator: " + fa.name + " index count");
      std::vector<Partial> terms = expression(c, op->body);
      // the operator's open index names become the written names, and its own (summed) index names unique ones (a name
      // no model can write), so they meet no index of the expression it is used in
      const std::string inner = "#" + std::to_string(c.next++) + ":";
      for (Partial& p : terms) {
        std::map<std::string, std::vector<Occ>> renamed;
        for (auto& [n, v] : p.occ) {
          std::string to = inner + n;
          for (std::size_t k = 0; k < op->open.size(); ++k)
            if (op->open[k].index == n) to = fa.indices[k];
          renamed[to].insert(renamed[to].end(), v.begin(), v.end());
        }
        p.occ = std::move(renamed);
      }
      return terms;
    }
    case K::line: break;
  }
  throw std::invalid_argument("compile_operator: open gauge lines (not supported yet)");
}

std::vector<Partial> expression(Ctx& c, const model::Expression& e) {
  std::vector<Partial> out;
  for (const model::Term& t : e.terms) {
    std::vector<Partial> acc(1);
    acc[0].coef = coefficient(c, t.coefficient);
    for (const model::Factor& fa : t.factors) acc = product(acc, factor(c, fa));
    out.insert(out.end(), acc.begin(), acc.end());
  }
  return out;
}

void relabel(Partial& p, int from, int to) {
  for (auto& n : p.nodes)
    for (int& l : n.labels)
      if (l == from) l = to;
  for (auto& u : p.letters)
    for (int& l : u.labels)
      if (l == from) l = to;
}

}  // namespace

std::vector<CompiledTerm> compile_operator(const modp::Fp& f, const model::Model& model,
                                           const model::ExpandedModel& expanded, const plan::Plan& plan,
                                           const std::string& op_name, int first_label) {
  Ctx c{f, model, expanded, plan, first_label, {}, -1, -1};
  setup(c);
  const model::Operator* op = nullptr;
  for (const auto& o : model.operators)
    if (o.name == op_name) op = &o;
  model::Operator observable;  // an observable: an operator with no open index (its key vector, docs/SDP.md §1)
  if (!op)
    for (const auto& o : model.observables)
      if (o.name == op_name) observable.name = o.name, observable.body = o.body, observable.at = o.at, op = &observable;
  if (!op) throw std::invalid_argument("compile_operator: unknown operator " + op_name);
  std::vector<Partial> terms = expression(c, op->body);
  std::vector<CompiledTerm> out;
  for (Partial& p : terms) {
    CompiledTerm t;
    // contractions: a name twice joins two slots (the metric between two letter slots, a shared label otherwise);
    // a delta slot takes the representation of the slot it meets; a name once is an open index of the operator
    std::map<std::string, int> open_label;
    for (auto& [name, v] : p.occ) {
      if (v.size() == 1) {
        open_label[name] = v[0].label;
        continue;
      }
      if (v.size() != 2) throw std::invalid_argument("compile_operator: index " + name + " occurs more than twice");
      Occ& a = v[0];
      Occ& b = v[1];
      if (!a.known && b.known) a.rep = b.rep, a.known = true;
      if (!b.known && a.known) b.rep = a.rep, b.known = true;
      if (a.letter && b.letter) {
        const group::GroupFactor& g = plan.factors[a.rep.factor];
        p.nodes.push_back(modp::metric(f, g, a.rep.kind, a.rep.charge, a.label, b.label));
      } else {
        relabel(p, b.label, a.label);
      }
    }
    // size the delta (identity) nodes from their indices' representations
    for (auto [ni, _] : p.deltas) {
      modp::Tensor& d = p.nodes[ni];
      int dim = 0;
      for (const auto& [name, v] : p.occ)
        for (const Occ& o : v)
          if ((o.label == d.labels[0] || o.label == d.labels[1]) && o.known && o.rep.factor >= 0)
            dim = o.rep.kind == group::RepKind::charge ? 1 : group::dimension(plan.factors[o.rep.factor], o.rep.kind);
      if (dim == 0) throw std::invalid_argument("compile_operator: a delta's representation is unknown");
      d.dims = {dim, dim};
      d.data.assign(static_cast<std::size_t>(dim) * dim, 0);
      for (int i = 0; i < dim; ++i) d.data[static_cast<std::size_t>(i) * dim + i] = 1;
    }
    for (const model::IndexSlot& s : op->open) {
      auto it = open_label.find(s.index);
      if (it == open_label.end()) throw std::invalid_argument("compile_operator: open index " + s.index + " unused");
      t.open.push_back(it->second);
    }
    if (open_label.size() != op->open.size())
      throw std::invalid_argument("compile_operator: a free index of " + op_name + " is not declared open");
    t.coefficient = p.coef;
    t.letters = std::move(p.letters);
    t.nodes = std::move(p.nodes);
    t.next_label = c.next;
    out.push_back(std::move(t));
  }
  return out;
}

}  // namespace mqm::plan


namespace mqm::plan {
namespace {

// The contraction of a letter written first with a letter written second: omega(first, second) at the letter level (the
// model's bracket, with omega(b, a) = -omega(a, b) unless both are fermions), and per slot of the declared bracket the
// form joining the two parts, exactly as step 1's set_brackets builds the component brackets: the inverse metric of
// the slot's representation, or the identity between conjugate representations, indexed (declared a, declared b).
struct Contraction {
  bool nonzero = false;
  exact::QI value;
  bool reversed = false;  // the declaration names the second letter first
  struct Slot {
    int part_a = 0, part_b = 0;  // the parts of the declared first and second letters
    modp::Tensor form;           // data[i_a][i_b]; labels set per use
  };
  std::vector<Slot> slots;
};

class Contractor {
 public:
  explicit Contractor(Ctx& c) : c_(c), n_(c.plan.letters.size()), table_(n_ * n_), done_(n_ * n_, 0) {}

  const Contraction& get(int first, int second) {
    const std::size_t k = static_cast<std::size_t>(first) * n_ + static_cast<std::size_t>(second);
    if (!done_[k]) table_[k] = build(first, second), done_[k] = 1;
    return table_[k];
  }

 private:
  Contraction build(int first, int second) {
    const auto& P = c_.plan.letters;
    const std::string& x = P[first].name;
    const std::string& y = P[second].name;
    Contraction out;
    const model::Bracket* br = nullptr;
    for (const model::Bracket& b : c_.model.brackets) {
      if (b.a == x && b.b == y) { br = &b; out.reversed = false; break; }
      if (b.a == y && b.b == x) { br = &b; out.reversed = true; break; }
    }
    if (!br) return out;
    if (P[first].fermion != P[second].fermion)
      throw std::invalid_argument("weyl: the bracket of " + x + " and " + y + " pairs a boson with a fermion");
    out.value = coefficient(c_, br->value);
    if (out.reversed && !P[first].fermion) out.value = -out.value;
    if (out.value.is_zero()) return out;
    out.nonzero = true;
    const int la = out.reversed ? second : first, lb = out.reversed ? first : second;
    const model::Letter& A = ast_letter(c_, P[la].name);
    const model::Letter& B = ast_letter(c_, P[lb].name);
    if (A.reps.size() != B.reps.size())
      throw std::invalid_argument("weyl: the bracketed letters " + x + ", " + y + " differ in slots");
    using group::RepKind;
    for (std::size_t s = 0; s < A.reps.size(); ++s) {
      const RepInfo& ra = c_.reps.at(A.reps[s]);
      const RepInfo& rb = c_.reps.at(B.reps[s]);
      if (ra.factor != rb.factor)
        throw std::invalid_argument("weyl: slot " + std::to_string(s + 1) + " of " + x + ", " + y +
                                    " lies in two group factors");
      const group::GroupFactor& g = c_.plan.factors[ra.factor];
      const tensor::RepBasis& basis = tensor::rep_basis(g, ra.kind, ra.charge);
      const bool same = ra.kind == rb.kind && ra.charge == rb.charge;
      const bool conjugate = !same && ((ra.kind == RepKind::fundamental && rb.kind == RepKind::antifundamental) ||
                                       (ra.kind == RepKind::antifundamental && rb.kind == RepKind::fundamental) ||
                                       (ra.kind == RepKind::charge && rb.kind == RepKind::charge && ra.charge == -rb.charge));
      Contraction::Slot sl;
      sl.part_a = part_of(c_, la, ra.factor);
      sl.part_b = part_of(c_, lb, rb.factor);
      if (same) {
        sl.form = from_matrix(c_.f, basis.inverse_metric, 0, 1);
      } else if (conjugate) {
        sl.form = modp::Tensor{{0, 1}, {basis.dim, basis.dim}, std::vector<std::uint64_t>(static_cast<std::size_t>(basis.dim) * basis.dim, 0)};
        for (int i = 0; i < basis.dim; ++i) sl.form.data[static_cast<std::size_t>(i) * basis.dim + i] = 1;
      } else {
        throw std::invalid_argument("weyl: slot " + std::to_string(s + 1) + " of " + x + ", " + y +
                                    " pairs two different representations");
      }
      out.slots.push_back(std::move(sl));
    }
    return out;
  }

  Ctx& c_;
  std::size_t n_;
  std::vector<Contraction> table_;
  std::vector<char> done_;
};

// Appends to `out` every term of t with a set of disjoint contracted pairs (i < j, nonzero bracket; one letter in
// [0, split) and one in [split, n) when split >= 0): coefficient times prod (1/2) omega(L_i, L_j) times the sign of
// the permutation of t's fermions that brings each contracted pair together (i just before j), the contracted letters
// replaced by their slot forms, the remaining letters in their written order.
void contract_pairs(Ctx& c, Contractor& con, const CompiledTerm& t, int split, std::vector<CompiledTerm>& out,
                    int min_pairs = 0, int parity = -1) {
  const int n = static_cast<int>(t.letters.size());
  std::vector<char> fermion(static_cast<std::size_t>(n));
  for (int k = 0; k < n; ++k) fermion[k] = c.plan.letters[t.letters[k].letter].fermion ? 1 : 0;
  std::vector<std::vector<int>> cand(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i)
    for (int j = i + 1; j < n; ++j) {
      if (split >= 0 && !(i < split && j >= split)) continue;
      if (con.get(t.letters[i].letter, t.letters[j].letter).nonzero) cand[i].push_back(j);
    }
  std::vector<int> partner(static_cast<std::size_t>(n), -1);
  const exact::QI half(exact::Rational(1, 2));
  std::vector<int> target, pos(static_cast<std::size_t>(n));
  auto emit = [&](const exact::QI& coef) {
    int pairs = 0;
    for (int k = 0; k < n; ++k) pairs += partner[k] > k ? 1 : 0;
    if (pairs < min_pairs) return;
    if (parity >= 0 && (pairs & 1) != parity) return;
    // the fermions in written order versus the contracted pairs (in order of their first letter) then the rest
    target.clear();
    for (int k = 0; k < n; ++k)
      if (fermion[k] && partner[k] > k) target.push_back(k), target.push_back(partner[k]);
    for (int k = 0; k < n; ++k)
      if (fermion[k] && partner[k] < 0) target.push_back(k);
    for (std::size_t q = 0; q < target.size(); ++q) pos[target[q]] = static_cast<int>(q);
    int inversions = 0;
    for (int a = 0; a < n; ++a) {
      if (!fermion[a]) continue;
      for (int b = a + 1; b < n; ++b)
        if (fermion[b] && pos[a] > pos[b]) ++inversions;
    }
    CompiledTerm u;
    u.coefficient = (inversions & 1) ? -coef : coef;
    u.open = t.open;
    u.next_label = t.next_label;
    u.nodes = t.nodes;
    for (int k = 0; k < n; ++k) {
      if (partner[k] < 0) {
        u.letters.push_back(t.letters[k]);
      } else if (partner[k] > k) {
        const Contraction& ct = con.get(t.letters[k].letter, t.letters[partner[k]].letter);
        const LetterUse& a = ct.reversed ? t.letters[partner[k]] : t.letters[k];
        const LetterUse& b = ct.reversed ? t.letters[k] : t.letters[partner[k]];
        for (const Contraction::Slot& sl : ct.slots) {
          modp::Tensor form = sl.form;
          form.labels = {a.labels[sl.part_a], b.labels[sl.part_b]};
          u.nodes.push_back(std::move(form));
        }
      }
    }
    out.push_back(std::move(u));
  };
  // every set of disjoint pairs, by the first position not yet decided
  std::function<void(int, const exact::QI&)> rec = [&](int i, const exact::QI& coef) {
    while (i < n && partner[i] >= 0) ++i;
    if (i >= n) return emit(coef);
    rec(i + 1, coef);  // i stays uncontracted
    for (int j : cand[i]) {
      if (partner[j] >= 0) continue;
      partner[i] = j, partner[j] = i;
      rec(i + 1, coef * half * con.get(t.letters[i].letter, t.letters[j].letter).value);
      partner[i] = -1, partner[j] = -1;
    }
  };
  rec(0, t.coefficient);
}

}  // namespace

std::vector<CompiledTerm> weyl_expand(const modp::Fp& f, const model::Model& model,
                                      const model::ExpandedModel& expanded, const plan::Plan& plan,
                                      const std::vector<CompiledTerm>& terms) {
  Ctx c{f, model, expanded, plan, 0, {}, -1, -1};
  setup(c);
  Contractor con(c);
  std::vector<CompiledTerm> out;
  for (const CompiledTerm& t : terms) contract_pairs(c, con, t, -1, out);
  return out;
}

std::vector<CompiledTerm> moyal_product(const modp::Fp& f, const model::Model& model,
                                        const model::ExpandedModel& expanded, const plan::Plan& plan,
                                        const std::vector<CompiledTerm>& a, const std::vector<CompiledTerm>& b,
                                        bool shift_b, int min_pairs, int parity) {
  Ctx c{f, model, expanded, plan, 0, {}, -1, -1};
  setup(c);
  Contractor con(c);
  std::vector<CompiledTerm> out;
  for (const CompiledTerm& x : a)
    for (const CompiledTerm& y : b) {
      // y's labels shifted past x's: the product term is x's network beside y's, letters in the order x then y
      const int shift = shift_b ? x.next_label : 0;
      CompiledTerm t;
      t.coefficient = x.coefficient * y.coefficient;
      t.letters = x.letters;
      for (LetterUse u : y.letters) {
        for (int& l : u.labels) l += shift;
        t.letters.push_back(std::move(u));
      }
      t.nodes = x.nodes;
      for (modp::Tensor nd : y.nodes) {
        for (int& l : nd.labels) l += shift;
        t.nodes.push_back(std::move(nd));
      }
      t.open = x.open;
      for (int l : y.open) t.open.push_back(l + shift);
      t.next_label = shift_b ? shift + y.next_label : std::max(x.next_label, y.next_label);
      contract_pairs(c, con, t, static_cast<int>(x.letters.size()), out, min_pairs, parity);
    }
  return out;
}

}  // namespace mqm::plan

namespace mqm::plan {

std::vector<group::LetterRep::Part> open_index_parts(const model::Model& model, const model::ExpandedModel& expanded,
                                                     const plan::Plan& plan, const std::string& op_name) {
  const modp::Fp f = modp::make_field();
  Ctx c{f, model, expanded, plan, 0, {}, -1, -1};
  setup(c);
  const model::Operator* op = nullptr;
  for (const auto& o : model.operators)
    if (o.name == op_name) op = &o;
  if (!op) throw std::invalid_argument("open_index_parts: unknown operator " + op_name);
  std::vector<group::LetterRep::Part> out;
  for (const model::IndexSlot& s : op->open) {
    const RepInfo& r = c.reps.at(s.rep);
    group::LetterRep::Part p;
    p.factor = r.factor;
    p.kind = r.kind;
    p.charge = r.charge;
    out.push_back(p);
  }
  return out;
}

}  // namespace mqm::plan

namespace mqm::plan {

std::vector<CrossPairs> cross_pairs(const modp::Fp& f, const model::Model& model, const model::ExpandedModel& expanded,
                                    const plan::Plan& plan, const std::vector<int>& a, const std::vector<int>& b,
                                    int max_pairs) {
  Ctx c{f, model, expanded, plan, 0, {}, -1, -1};
  setup(c);
  Contractor con(c);
  // one term with a's letters then b's, letter k's part q on label 16 k + q, no nodes: contract_pairs leaves the
  // remaining letters and adds the contracted pairs' forms on their labels
  constexpr int kParts = 16;
  CompiledTerm t;
  t.coefficient = exact::QI(1);
  const int na = static_cast<int>(a.size()), n = na + static_cast<int>(b.size());
  for (int k = 0; k < n; ++k) {
    LetterUse u;
    u.letter = k < na ? a[static_cast<std::size_t>(k)] : b[static_cast<std::size_t>(k - na)];
    const std::size_t parts = plan.letters[static_cast<std::size_t>(u.letter)].rep.parts.size();
    if (parts > static_cast<std::size_t>(kParts)) throw std::invalid_argument("cross_pairs: a letter with more than 16 parts");
    for (std::size_t q = 0; q < parts; ++q) u.labels.push_back(kParts * k + static_cast<int>(q));
    t.letters.push_back(std::move(u));
  }
  t.next_label = kParts * n;
  std::vector<CompiledTerm> terms;
  contract_pairs(c, con, t, na, terms);
  std::vector<CrossPairs> out;
  for (CompiledTerm& u : terms) {
    CrossPairs cp;
    cp.coefficient = u.coefficient;
    std::map<std::pair<int, int>, std::vector<CrossPairs::Form>> by_pair;
    for (modp::Tensor& nd : u.nodes) {
      int la = nd.labels[0], lb = nd.labels[1];
      bool swap = la / kParts >= na;  // the declared first letter is b's: transpose to [a][b]
      if (swap) std::swap(la, lb);
      CrossPairs::Form fm;
      fm.part_a = la % kParts, fm.part_b = lb % kParts;
      const int ka = la / kParts, kb = lb / kParts - na;
      fm.factor = plan.letters[static_cast<std::size_t>(a[static_cast<std::size_t>(ka)])].rep.parts[static_cast<std::size_t>(fm.part_a)].factor;
      if (swap) {
        modp::Tensor tr{{0, 1}, {nd.dims[1], nd.dims[0]}, std::vector<std::uint64_t>(nd.data.size(), 0)};
        for (int i = 0; i < nd.dims[0]; ++i)
          for (int j = 0; j < nd.dims[1]; ++j)
            tr.data[static_cast<std::size_t>(j) * static_cast<std::size_t>(nd.dims[0]) + static_cast<std::size_t>(i)] =
                nd.data[static_cast<std::size_t>(i) * static_cast<std::size_t>(nd.dims[1]) + static_cast<std::size_t>(j)];
        fm.form = std::move(tr);
      } else {
        fm.form = std::move(nd);
        fm.form.labels = {0, 1};
      }
      by_pair[{ka, kb}].push_back(std::move(fm));
    }
    if (max_pairs >= 0 && static_cast<int>(by_pair.size()) > max_pairs) continue;
    for (auto& [pr, forms] : by_pair) {
      cp.pairs.push_back(pr);
      cp.forms.push_back(std::move(forms));
    }
    out.push_back(std::move(cp));
  }
  return out;
}

}  // namespace mqm::plan
