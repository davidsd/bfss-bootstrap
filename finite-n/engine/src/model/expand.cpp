// The expansion of a parsed model into graded Weyl symbols over explicit components (model/expand.h;
// docs/MODEL_FORMAT.md §4, §5, §10).
//
// Every term is a product of factors in the written order. Each factor becomes one or more atoms, sparse tables over
// index variables:
//   - a letter: its components;
//   - a primitive or declared tensor: c-number entries (tensor/primitives.h, or the file's components or closed form);
//   - a trace or a line: one atom per word of its matrix product (commutators multiplied out, entries in the written
//     order), holding Tr(M_1 ... M_k) or the line's entries, with M = T_A for a letter and M = g^{ab} T_b for Dual[a]
//     (the adjoint basis of tensor/basis.h), plus one letter atom per letter of the word;
//   - an operator of the model or a parenthesised group: its expanded symbols.
// A repeated index joins its two occurrences, a single index joins its occurrence to an open index. The term is then
// enumerated by a join over the atoms' nonzero entries, never over all index tuples, and each complete assignment adds
// its coefficient times the ordered product of its operator entries (WeylAlgebra::ordered_product, and the Moyal
// product for whole symbols) to the component of the open indices.
//
// Index positions. Letter components are contravariant (L = L^A T_A for an adjoint letter), and so are the components
// of operators and of parenthesised groups and the index of Dual[a] (docs/MODEL_FORMAT.md §10.7, §10.9). The slots of
// primitive and declared tensors are covariant: delta[i, j] is the metric g_ij itself. A repeated index joins
//   - two contravariant occurrences with the metric g_ij of its representation (§4, §10.3), the first written first;
//   - a contravariant and a covariant occurrence directly;
//   - two covariant occurrences with the inverse metric g^ij;
//   - a representation and its conjugate directly (their pairing is delta).
// The open indices of operators, groups and the expressions of expand_expression are contravariant, those of tensors
// covariant; an occurrence of the other position is raised or lowered with the metric. For the delta metrics (vectors,
// spinors, commutant, SO(n) adjoints, SU(n) and U(n) (anti)fundamentals) all of this is the identification of
// indices; it matters for the trace form of the SU(n), U(n) and Sp(n) adjoints and for Omega.
//
// Representations of primitive slots are read from their other uses: a repeated index has the representation of its
// other occurrence, an open index that of its declaration; delta pairs a representation with itself or, for a complex
// one, with its conjugate; eps, epshat and Omega have one representation on all slots; Gamma, GammaAS and Commutant
// take the vector (or commutant) and spinor representations of one Spin(d), the whole module unless a slot is a half.
//
// Threads split the outermost enumeration of each join. Every component is summed exactly and brought to the canonical
// order by Symbol::from_terms, so the result does not depend on the thread count.
#include "model/expand.h"

#include <algorithm>
#include <cctype>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>

#include "model/parse.h"
#include "tensor/clifford.h"
#include "tensor/primitives.h"

namespace mqm::model {

using algebra::Monomial;
using algebra::Symbol;
using exact::DenseMatrix;
using exact::ParamPoly;
using exact::QI;
using exact::Rational;
using group::RepKind;
using tensor::RepBasis;

namespace {

bool is_identifier(const std::string& s) {
  if (s.empty() || std::isalpha(static_cast<unsigned char>(s[0])) == 0) return false;
  for (const char c : s) {
    if (std::isalnum(static_cast<unsigned char>(c)) == 0 && c != '_') return false;
  }
  return true;
}

}  // namespace

Settings Settings::parse(const std::string& text) {
  Settings out;
  if (text.empty() || text == "-") return out;
  std::size_t pos = 0;
  while (true) {
    const std::size_t comma = text.find(',', pos);
    const std::string piece = text.substr(pos, comma == std::string::npos ? std::string::npos : comma - pos);
    const std::size_t eq = piece.find('=');
    if (eq == std::string::npos) throw std::invalid_argument("settings: '" + piece + "' is not key=value");
    const std::string key = piece.substr(0, eq);
    if (!is_identifier(key)) throw std::invalid_argument("settings: '" + key + "' is not a parameter name");
    for (const auto& kv : out.values) {
      if (kv.first == key) throw std::invalid_argument("settings: '" + key + "' is given twice");
    }
    out.values.emplace_back(key, Rational::parse(piece.substr(eq + 1)));
    if (comma == std::string::npos) break;
    pos = comma + 1;
  }
  return out;
}

const ExpandedOperator& ExpandedModel::op(const std::string& name) const {
  for (const ExpandedOperator& o : operators) {
    if (o.name == name) return o;
  }
  for (const ExpandedOperator& o : observables) {
    if (o.name == name) return o;
  }
  throw std::out_of_range("expanded model: no operator or observable named '" + name + "'");
}

namespace {

using SymTerm = std::pair<Monomial, ParamPoly>;

[[noreturn]] void fail(const Model& m, Location at, const std::string& message) {
  throw ModelError(m.name + ".model", at, message);
}

std::string ptr_key(const void* p) { return std::to_string(reinterpret_cast<std::uintptr_t>(p)); }

const char* kind_name(RepKind k) {
  switch (k) {
    case RepKind::vector: return "vector";
    case RepKind::spinor: return "spinor";
    case RepKind::spinor_plus: return "spinor+";
    case RepKind::spinor_minus: return "spinor-";
    case RepKind::adjoint: return "adjoint";
    case RepKind::fundamental: return "fundamental";
    case RepKind::antifundamental: return "antifundamental";
    case RepKind::charge: return "charge";
    case RepKind::commutant: return "commutant";
  }
  return "?";
}

std::string rep_text(const RepBasis* r) {
  std::string s = group::display_name(r->group) + std::string(1, ' ') + kind_name(r->kind);
  if (r->kind == RepKind::charge) s += "(" + r->charge.str() + ")";
  return s;
}

bool is_spinor(RepKind k) { return k == RepKind::spinor || k == RepKind::spinor_plus || k == RepKind::spinor_minus; }

// ---------------------------------------------------------------------------------------------------------------------
// Parameters and coefficients
// ---------------------------------------------------------------------------------------------------------------------

struct Params {
  std::map<std::string, Rational> bound;
  std::map<std::string, int> symbolic;   // name -> index in the symbolic space
};

ParamPoly eval(const Model& m, const Params& p, const Coefficient& c) {
  using Op = Coefficient::Op;
  switch (c.op) {
    case Op::number: return ParamPoly(QI(c.number));
    case Op::imaginary_unit: return ParamPoly(QI::i());
    case Op::parameter: {
      const auto b = p.bound.find(c.parameter);
      if (b != p.bound.end()) return ParamPoly(QI(b->second));
      const auto s = p.symbolic.find(c.parameter);
      if (s != p.symbolic.end()) return ParamPoly::parameter(s->second);
      fail(m, c.at, "unknown parameter '" + c.parameter + "'");
    }
    case Op::add: return eval(m, p, c.args.at(0)) + eval(m, p, c.args.at(1));
    case Op::sub: return eval(m, p, c.args.at(0)) - eval(m, p, c.args.at(1));
    case Op::mul: return eval(m, p, c.args.at(0)) * eval(m, p, c.args.at(1));
    case Op::div: {
      const ParamPoly den = eval(m, p, c.args.at(1));
      if (den.is_zero()) fail(m, c.at, "division by zero once the settings are applied");
      ParamPoly num = eval(m, p, c.args.at(0));
      try {
        num /= den;
      } catch (const std::domain_error&) {
        fail(m, c.at, "division by a sum of parameters (section 10.1)");
      }
      return num;
    }
    case Op::pow: {
      const ParamPoly base = eval(m, p, c.args.at(0));
      ParamPoly power;
      try {
        power = base.pow(c.exponent);
      } catch (const std::domain_error&) {
        fail(m, c.at, "a negative power of zero or of a sum (section 10.1)");
      }
      return power;
    }
    case Op::neg: return -eval(m, p, c.args.at(0));
  }
  fail(m, c.at, "malformed coefficient");
}

// ---------------------------------------------------------------------------------------------------------------------
// Representations
// ---------------------------------------------------------------------------------------------------------------------

// A representation and its conjugate: the fundamental and the antifundamental of one factor, or opposite charges.
bool conjugate_reps(const RepBasis* a, const RepBasis* b) {
  if (a == b || a->group.name != b->group.name) return false;
  if ((a->kind == RepKind::fundamental && b->kind == RepKind::antifundamental) ||
      (a->kind == RepKind::antifundamental && b->kind == RepKind::fundamental)) {
    return true;
  }
  return a->kind == RepKind::charge && b->kind == RepKind::charge && a->charge == -b->charge;
}

const RepBasis* conjugate_of(const RepBasis* r) {
  if (r->kind == RepKind::fundamental) return &tensor::rep_basis(r->group, RepKind::antifundamental);
  if (r->kind == RepKind::antifundamental) return &tensor::rep_basis(r->group, RepKind::fundamental);
  if (r->kind == RepKind::charge) return &tensor::rep_basis(r->group, RepKind::charge, -r->charge);
  return r;
}

bool is_identity(const DenseMatrix& g) {
  if (g.rows != g.cols) return false;
  for (int r = 0; r < g.rows; ++r) {
    for (int c = 0; c < g.cols; ++c) {
      if (!(g.at(r, c) == QI(r == c ? 1 : 0))) return false;
    }
  }
  return true;
}

// ---------------------------------------------------------------------------------------------------------------------
// Tables
// ---------------------------------------------------------------------------------------------------------------------

// Nonzero c-number entries over index tuples (0-based), each tuple at most once.
struct CTab {
  std::vector<int> dims;
  std::vector<std::vector<int>> idx;
  std::vector<ParamPoly> val;
  std::vector<QI> cval;          // the value, when it has no parameter
  std::vector<char> constant;

  void add(std::vector<int> i, ParamPoly v) {
    if (v.is_zero()) return;
    const bool k = v.is_constant();
    cval.push_back(k ? v.constant_term() : QI());
    constant.push_back(k ? 1 : 0);
    idx.push_back(std::move(i));
    val.push_back(std::move(v));
  }
};

// Nonzero operator-valued entries.
struct OTab {
  std::vector<int> dims;
  std::vector<std::vector<int>> idx;
  std::vector<const Symbol*> val;
  std::vector<Symbol> own;   // the symbols, when the table holds them itself
};

std::shared_ptr<CTab> matrix_table(const DenseMatrix& g) {
  auto t = std::make_shared<CTab>();
  t->dims = {g.rows, g.cols};
  for (int r = 0; r < g.rows; ++r) {
    for (int c = 0; c < g.cols; ++c) {
      if (!g.at(r, c).is_zero()) t->add({r, c}, ParamPoly(g.at(r, c)));
    }
  }
  return t;
}

std::vector<int> decode(std::uint64_t offset, const std::vector<int>& dims) {
  std::vector<int> idx(dims.size());
  for (std::size_t k = dims.size(); k-- > 0;) {
    const auto d = static_cast<std::uint64_t>(dims[k]);
    idx[k] = static_cast<int>(offset % d);
    offset /= d;
  }
  return idx;
}

// Small sparse square matrices for the trace and line structure.
struct SpMat {
  int n = 0;
  std::vector<std::vector<std::pair<int, QI>>> rows;
};

SpMat sp_identity(int n) {
  SpMat m;
  m.n = n;
  m.rows.resize(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) m.rows[static_cast<std::size_t>(i)].emplace_back(i, QI(1));
  return m;
}

SpMat sp_of(const DenseMatrix& d) {
  SpMat m;
  m.n = d.rows;
  m.rows.resize(static_cast<std::size_t>(d.rows));
  for (int r = 0; r < d.rows; ++r) {
    for (int c = 0; c < d.cols; ++c) {
      if (!d.at(r, c).is_zero()) m.rows[static_cast<std::size_t>(r)].emplace_back(c, d.at(r, c));
    }
  }
  return m;
}

SpMat sp_mul(const SpMat& a, const SpMat& b) {
  SpMat out;
  out.n = a.n;
  out.rows.resize(static_cast<std::size_t>(a.n));
  std::vector<QI> acc(static_cast<std::size_t>(b.n));
  std::vector<char> touched(static_cast<std::size_t>(b.n), 0);
  std::vector<int> cols;
  for (std::size_t r = 0; r < a.rows.size(); ++r) {
    cols.clear();
    for (const auto& [k, v] : a.rows[r]) {
      for (const auto& [c, w] : b.rows[static_cast<std::size_t>(k)]) {
        const auto cc = static_cast<std::size_t>(c);
        if (!touched[cc]) {
          touched[cc] = 1;
          acc[cc] = QI();
          cols.push_back(c);
        }
        acc[cc] += v * w;
      }
    }
    std::sort(cols.begin(), cols.end());
    for (const int c : cols) {
      const auto cc = static_cast<std::size_t>(c);
      if (!acc[cc].is_zero()) out.rows[r].emplace_back(c, acc[cc]);
      touched[cc] = 0;
    }
  }
  return out;
}

bool sp_zero(const SpMat& m) {
  for (const auto& r : m.rows) {
    if (!r.empty()) return false;
  }
  return true;
}

QI sp_trace(const SpMat& m) {
  QI t;
  for (std::size_t r = 0; r < m.rows.size(); ++r) {
    for (const auto& [c, v] : m.rows[r]) {
      if (static_cast<std::size_t>(c) == r) t += v;
    }
  }
  return t;
}

// The matrices of one position of a chain, with, for each row, the matrices that have a nonzero entry in it.
struct Choices {
  std::vector<SpMat> mats;
  std::vector<std::vector<int>> by_row;

  explicit Choices(std::vector<SpMat> m, int n) : mats(std::move(m)), by_row(static_cast<std::size_t>(n)) {
    for (std::size_t a = 0; a < mats.size(); ++a) {
      for (std::size_t r = 0; r < mats[a].rows.size(); ++r) {
        if (!mats[a].rows[r].empty()) by_row[r].push_back(static_cast<int>(a));
      }
    }
  }
};

// Visits every index tuple of the chain whose partial product stays nonzero, then calls finish(product, tuple). Only
// the matrices with a nonzero row where the partial product has a nonzero column are tried.
template <class Finish>
void chain(const std::vector<const Choices*>& mats, std::size_t pos, const SpMat& prefix, std::vector<int>& idx,
           Finish& finish) {
  if (pos == mats.size()) {
    finish(prefix, idx);
    return;
  }
  const Choices& choices = *mats[pos];
  std::vector<char> seen(choices.mats.size(), 0);
  for (const auto& row : prefix.rows) {
    for (const auto& entry : row) {
      for (const int a : choices.by_row[static_cast<std::size_t>(entry.first)]) seen[static_cast<std::size_t>(a)] = 1;
    }
  }
  for (std::size_t a = 0; a < choices.mats.size(); ++a) {
    if (!seen[a]) continue;
    SpMat next = sp_mul(prefix, choices.mats[a]);
    if (sp_zero(next)) continue;
    idx.push_back(static_cast<int>(a));
    chain(mats, pos + 1, next, idx, finish);
    idx.pop_back();
  }
}

// ---------------------------------------------------------------------------------------------------------------------
// Terms: occurrences, inference of representations
// ---------------------------------------------------------------------------------------------------------------------

struct Occ {
  std::string name;
  const RepBasis* rep = nullptr;
  bool upper = true;
  Location at;
};
struct PrimRec {
  std::string name;
  std::size_t nvec = 0;      // indices in [...]; the others are in (...)
  std::vector<int> occ;
  Location at;
};
struct GroupRec {
  const Expression* inner = nullptr;
  std::vector<std::string> free;
  std::vector<int> occ;      // parallel to free
  Location at;
};
struct Leaf {                // one letter or Dual of a matrix product
  bool dual = false;
  int letter = -1;
  std::size_t gauge_slot = 0;
  std::vector<int> occ;      // a letter's other slots in slot order; the index of Dual
  int gauge_var = -1;
  Location at;
};
struct Word {
  int sign = 1;
  std::vector<int> leaves;
};
struct MatRec {
  bool line = false;
  std::vector<Word> words;
  Location at;
};
struct FactorRec {
  enum class K { letter, op, tensor, prim, matrix, group } k = K::letter;
  int index = -1;            // letter index, or the prim, matrix or group record
  std::string name;          // operator or tensor
  std::vector<int> occ;
  Location at;
};
struct TermRec {
  std::vector<Occ> occs;
  std::vector<PrimRec> prims;
  std::vector<GroupRec> groups;
  std::vector<Leaf> leaves;
  std::vector<MatRec> mats;
  std::vector<FactorRec> factors;
  Location at;
};

using RepHints = std::map<std::string, const RepBasis*>;

bool exempt(const Term& t) {
  return t.coefficient.op == Coefficient::Op::number && t.coefficient.number.is_zero();
}

// ---------------------------------------------------------------------------------------------------------------------
// The join
// ---------------------------------------------------------------------------------------------------------------------

struct Atom {
  enum class K { table, letter, ops } k = K::table;
  std::vector<int> vars;
  std::shared_ptr<const CTab> c;
  std::shared_ptr<const OTab> o;
  std::uint32_t first = 0;   // letter: its first component
  std::vector<int> dims;     // letter: its slot dimensions
  int order = -1;            // the operator position, for letters and operator tables
};

struct Flat {
  ParamPoly coef;
  std::vector<Atom> atoms;
  std::vector<int> dims;     // per variable
  std::vector<int> outs;     // the variable of each open index
  int nops = 0;
};

struct Bucket {
  std::vector<SymTerm> terms;
  std::size_t limit = std::size_t{1} << 22;
};
using Buckets = std::unordered_map<std::uint64_t, Bucket>;

void compact(Bucket& b) {
  const Symbol s = Symbol::from_terms(std::move(b.terms));
  b.terms.assign(s.terms().begin(), s.terms().end());
  b.limit = std::max(b.limit, 2 * b.terms.size());
}

class Join {
 public:
  // fixed: a value for each open index, or -1 to enumerate it; stride: its weight in the bucket key.
  Join(const Flat& f, const std::vector<int>& fixed, const std::vector<std::uint64_t>& stride,
       const algebra::WeylAlgebra& alg)
      : f_(f), alg_(alg) {
    const std::size_t nv = f.dims.size();
    init_.assign(nv, -1);
    for (std::size_t v = 0; v < nv; ++v) {
      if (f.dims[v] <= 0) empty_ = true;
    }
    for (std::size_t k = 0; k < f.outs.size(); ++k) {
      const auto v = static_cast<std::size_t>(f.outs[k]);
      if (fixed[k] >= 0) {
        if (init_[v] >= 0 && init_[v] != fixed[k]) empty_ = true;
        init_[v] = fixed[k];
      } else {
        out_.emplace_back(f.outs[k], stride[k]);
      }
    }
    std::vector<char> bound(nv, 0);
    for (std::size_t v = 0; v < nv; ++v) bound[v] = init_[v] >= 0 ? 1 : 0;
    std::vector<char> used(f.atoms.size(), 0);
    for (std::size_t s = 0; s < f.atoms.size(); ++s) {
      std::size_t best = f.atoms.size();
      double best_cost = 0;
      for (std::size_t a = 0; a < f.atoms.size(); ++a) {
        if (used[a]) continue;
        const double c = cost(f.atoms[a], bound);
        if (best == f.atoms.size() || c < best_cost) {
          best = a;
          best_cost = c;
        }
      }
      used[best] = 1;
      steps_.push_back(make_step(best, bound));
      for (const int v : f.atoms[best].vars) bound[static_cast<std::size_t>(v)] = 1;
    }
  }

  void run(int threads, Buckets& out) const {
    if (empty_) return;
    int parts = std::max(threads, 1);
    if (parts > 1 && top_count() < 2 * static_cast<std::uint64_t>(parts)) parts = 1;
    std::vector<State> states(static_cast<std::size_t>(parts));
    for (State& st : states) {
      st.val = init_;
      st.cq.assign(steps_.size() + 1, QI(1));
      st.items.assign(static_cast<std::size_t>(f_.nops), Item{});
    }
    if (parts == 1) {
      dfs(states[0], 0, 0, 1);
    } else {
      std::vector<std::exception_ptr> errors(static_cast<std::size_t>(parts));
      std::vector<std::thread> pool;
      for (int p = 0; p < parts; ++p) {
        pool.emplace_back([this, &states, &errors, p, parts]() {
          try {
            dfs(states[static_cast<std::size_t>(p)], 0, p, parts);
          } catch (...) {
            errors[static_cast<std::size_t>(p)] = std::current_exception();
          }
        });
      }
      for (std::thread& t : pool) t.join();
      for (const std::exception_ptr& e : errors) {
        if (e) std::rethrow_exception(e);
      }
    }
    for (State& st : states) {
      for (auto& [key, b] : st.buckets) {
        Bucket& dst = out[key];
        if (dst.terms.empty()) {
          dst.terms = std::move(b.terms);
        } else {
          dst.terms.insert(dst.terms.end(), std::make_move_iterator(b.terms.begin()),
                           std::make_move_iterator(b.terms.end()));
        }
        if (dst.terms.size() >= dst.limit) compact(dst);
      }
    }
  }

 private:
  struct Step {
    std::size_t atom = 0;
    std::vector<int> key_pos;                    // positions read from variables bound earlier
    std::vector<std::uint64_t> key_mul;
    std::vector<std::pair<int, int>> same;       // (position, earlier position of the same new variable)
    std::vector<std::pair<int, int>> bind;       // (position, variable) bound here
    std::unordered_map<std::uint64_t, std::vector<std::uint32_t>> index;
    std::vector<std::uint32_t> all;
    std::vector<int> enum_vars;                  // letters: the variables enumerated here
    std::vector<std::uint32_t> stride;           // letters: the component stride of each slot
  };
  struct Item {
    std::uint32_t comp = 0;
    const Symbol* sym = nullptr;
  };
  struct State {
    std::vector<int> val;
    std::vector<QI> cq;
    std::vector<const ParamPoly*> polys;
    std::vector<Item> items;
    std::vector<std::uint32_t> run;
    Buckets buckets;
  };

  double cost(const Atom& a, const std::vector<char>& bound) const {
    std::set<int> distinct(a.vars.begin(), a.vars.end());
    double bound_size = 1, free_size = 1;
    bool all_bound = true;
    for (const int v : distinct) {
      const double d = f_.dims[static_cast<std::size_t>(v)];
      if (bound[static_cast<std::size_t>(v)]) {
        bound_size *= d;
      } else {
        free_size *= d;
        all_bound = false;
      }
    }
    if (a.k == Atom::K::letter) return all_bound ? 1.0 : free_size;
    const double n = static_cast<double>(a.c ? a.c->idx.size() : a.o->idx.size());
    if (n == 0 || all_bound) return 0;
    return std::max(1.0, n / bound_size);
  }

  Step make_step(std::size_t atom, const std::vector<char>& bound) const {
    const Atom& a = f_.atoms[atom];
    Step st;
    st.atom = atom;
    if (a.k == Atom::K::letter) {
      std::uint32_t stride = 1;
      st.stride.assign(a.dims.size(), 0);
      for (std::size_t p = a.dims.size(); p-- > 0;) {
        st.stride[p] = stride;
        stride *= static_cast<std::uint32_t>(a.dims[p]);
      }
      for (const int v : a.vars) {
        if (!bound[static_cast<std::size_t>(v)] &&
            std::find(st.enum_vars.begin(), st.enum_vars.end(), v) == st.enum_vars.end()) {
          st.enum_vars.push_back(v);
        }
      }
      return st;
    }
    std::map<int, int> first_pos;
    for (std::size_t p = 0; p < a.vars.size(); ++p) {
      const int v = a.vars[p];
      if (bound[static_cast<std::size_t>(v)]) {
        st.key_pos.push_back(static_cast<int>(p));
      } else if (first_pos.count(v)) {
        st.same.emplace_back(static_cast<int>(p), first_pos[v]);
      } else {
        first_pos[v] = static_cast<int>(p);
        st.bind.emplace_back(static_cast<int>(p), v);
      }
    }
    std::uint64_t mul = 1;
    for (const int p : st.key_pos) {
      st.key_mul.push_back(mul);
      const auto d = static_cast<std::uint64_t>(f_.dims[static_cast<std::size_t>(a.vars[static_cast<std::size_t>(p)])]);
      if (d != 0 && mul > (std::uint64_t{1} << 62) / d) throw std::length_error("expand: index key too large");
      mul *= d;
    }
    const std::vector<std::vector<int>>& rows = a.c ? a.c->idx : a.o->idx;
    for (std::size_t e = 0; e < rows.size(); ++e) {
      if (st.key_pos.empty()) {
        st.all.push_back(static_cast<std::uint32_t>(e));
        continue;
      }
      std::uint64_t key = 0;
      for (std::size_t k = 0; k < st.key_pos.size(); ++k) {
        key += static_cast<std::uint64_t>(rows[e][static_cast<std::size_t>(st.key_pos[k])]) * st.key_mul[k];
      }
      st.index[key].push_back(static_cast<std::uint32_t>(e));
    }
    return st;
  }

  std::uint64_t top_count() const {
    if (steps_.empty()) return 1;
    const Step& st = steps_[0];
    const Atom& a = f_.atoms[st.atom];
    if (a.k == Atom::K::letter) {
      std::uint64_t n = 1;
      for (const int v : st.enum_vars) n *= static_cast<std::uint64_t>(f_.dims[static_cast<std::size_t>(v)]);
      return n;
    }
    if (st.key_pos.empty()) return st.all.size();
    std::uint64_t key = 0;
    for (std::size_t k = 0; k < st.key_pos.size(); ++k) {
      key += static_cast<std::uint64_t>(init_[static_cast<std::size_t>(a.vars[static_cast<std::size_t>(st.key_pos[k])])]) *
             st.key_mul[k];
    }
    const auto it = st.index.find(key);
    return it == st.index.end() ? 0 : it->second.size();
  }

  void dfs(State& st, std::size_t s, int part, int parts) const {
    if (s == steps_.size()) {
      leaf(st);
      return;
    }
    const Step& step = steps_[s];
    const Atom& a = f_.atoms[step.atom];
    std::uint64_t counter = 0;
    if (a.k == Atom::K::letter) {
      const std::size_t ne = step.enum_vars.size();
      for (const int v : step.enum_vars) st.val[static_cast<std::size_t>(v)] = 0;
      while (true) {
        const bool mine = parts == 1 || static_cast<int>(counter % static_cast<std::uint64_t>(parts)) == part;
        ++counter;
        if (mine) {
          std::uint32_t comp = a.first;
          for (std::size_t p = 0; p < a.vars.size(); ++p) {
            comp += static_cast<std::uint32_t>(st.val[static_cast<std::size_t>(a.vars[p])]) * step.stride[p];
          }
          st.items[static_cast<std::size_t>(a.order)] = Item{comp, nullptr};
          st.cq[s + 1] = st.cq[s];
          dfs(st, s + 1, 0, 1);
        }
        std::size_t k = ne;
        while (k > 0) {
          const auto v = static_cast<std::size_t>(step.enum_vars[k - 1]);
          if (++st.val[v] < f_.dims[v]) break;
          st.val[v] = 0;
          --k;
        }
        if (k == 0) break;
      }
      for (const int v : step.enum_vars) st.val[static_cast<std::size_t>(v)] = -1;
      return;
    }
    const std::vector<std::uint32_t>* cand = &step.all;
    if (!step.key_pos.empty()) {
      std::uint64_t key = 0;
      for (std::size_t k = 0; k < step.key_pos.size(); ++k) {
        key += static_cast<std::uint64_t>(st.val[static_cast<std::size_t>(a.vars[static_cast<std::size_t>(step.key_pos[k])])]) *
               step.key_mul[k];
      }
      const auto it = step.index.find(key);
      if (it == step.index.end()) return;
      cand = &it->second;
    }
    for (const std::uint32_t e : *cand) {
      const std::vector<int>& ix = a.c ? a.c->idx[e] : a.o->idx[e];
      bool ok = true;
      for (const auto& [p, q] : step.same) {
        if (ix[static_cast<std::size_t>(p)] != ix[static_cast<std::size_t>(q)]) {
          ok = false;
          break;
        }
      }
      if (!ok) continue;
      const bool mine = parts == 1 || static_cast<int>(counter % static_cast<std::uint64_t>(parts)) == part;
      ++counter;
      if (!mine) continue;
      for (const auto& [p, v] : step.bind) st.val[static_cast<std::size_t>(v)] = ix[static_cast<std::size_t>(p)];
      bool pushed = false;
      if (a.c) {
        if (a.c->constant[e]) {
          st.cq[s + 1] = st.cq[s] * a.c->cval[e];
        } else {
          st.cq[s + 1] = st.cq[s];
          st.polys.push_back(&a.c->val[e]);
          pushed = true;
        }
      } else {
        st.cq[s + 1] = st.cq[s];
        st.items[static_cast<std::size_t>(a.order)] = Item{0, a.o->val[e]};
      }
      dfs(st, s + 1, 0, 1);
      if (pushed) st.polys.pop_back();
    }
    for (const auto& [p, v] : step.bind) st.val[static_cast<std::size_t>(v)] = -1;
  }

  void leaf(State& st) const {
    ParamPoly coef = f_.coef;
    const QI& q = st.cq[steps_.size()];
    if (!q.is_one()) coef *= ParamPoly(q);
    for (const ParamPoly* p : st.polys) coef *= *p;
    if (coef.is_zero()) return;
    std::uint64_t key = 0;
    for (const auto& [v, stride] : out_) key += static_cast<std::uint64_t>(st.val[static_cast<std::size_t>(v)]) * stride;
    Bucket& b = st.buckets[key];
    if (f_.nops == 0) {
      b.terms.emplace_back(Monomial{}, std::move(coef));
    } else {
      const Symbol* single = nullptr;
      Symbol acc;
      bool have = false;
      st.run.clear();
      auto flush = [&]() {
        if (st.run.empty()) return;
        Symbol r = alg_.ordered_product(st.run);
        st.run.clear();
        if (have) {
          acc = alg_.product(acc, r);
        } else {
          acc = std::move(r);
          have = true;
        }
      };
      for (const Item& it : st.items) {
        if (!it.sym) {
          st.run.push_back(it.comp);
          continue;
        }
        flush();
        if (have) {
          acc = alg_.product(acc, *it.sym);
        } else if (f_.nops == 1) {
          single = it.sym;
        } else {
          acc = *it.sym;
          have = true;
        }
      }
      flush();
      const Symbol& s = single ? *single : acc;
      const bool unit = coef.is_constant() && coef.constant_term().is_one();
      for (const auto& [m, p] : s.terms()) {
        if (unit) {
          b.terms.emplace_back(m, p);
        } else {
          b.terms.emplace_back(m, p * coef);
        }
      }
    }
    if (b.terms.size() >= b.limit) compact(b);
  }

  const Flat& f_;
  const algebra::WeylAlgebra& alg_;
  std::vector<int> init_;
  std::vector<std::pair<int, std::uint64_t>> out_;
  std::vector<Step> steps_;
  bool empty_ = false;
};

struct UnionFind {
  std::vector<int> parent;
  explicit UnionFind(std::size_t n) : parent(n) {
    for (std::size_t i = 0; i < n; ++i) parent[i] = static_cast<int>(i);
  }
  int find(int x) {
    while (parent[static_cast<std::size_t>(x)] != x) {
      parent[static_cast<std::size_t>(x)] = parent[static_cast<std::size_t>(parent[static_cast<std::size_t>(x)])];
      x = parent[static_cast<std::size_t>(x)];
    }
    return x;
  }
  void unite(int a, int b) {
    a = find(a);
    b = find(b);
    if (a != b) parent[static_cast<std::size_t>(std::max(a, b))] = std::min(a, b);
  }
};

// ---------------------------------------------------------------------------------------------------------------------
// The expander
// ---------------------------------------------------------------------------------------------------------------------

struct OutSpec {
  std::string name;
  const RepBasis* rep = nullptr;
};

struct LetterRec {
  int index = 0;
  const Letter* letter = nullptr;
  std::vector<const RepBasis*> reps;
  std::vector<int> dims;
  std::uint32_t first = 0;
};

struct OpResult {
  std::vector<int> dims;
  std::vector<Symbol> own;
  const std::vector<Symbol>* comps = nullptr;
  std::shared_ptr<const OTab> table;
};

class Expander {
 public:
  Expander(const Model& m, const Params& params, const std::vector<std::pair<std::string, const RepBasis*>>& reps,
           const algebra::ComponentTable& table, const std::vector<ExpandedOperator>* given, int threads)
      : m_(m), params_(params), alg_(table, 1), given_(given), threads_(std::max(threads, 1)) {
    for (const auto& [name, r] : reps) reps_[name] = r;
    if (table.letters().size() != m.letters.size()) {
      throw std::invalid_argument("expand: the component table does not belong to this model");
    }
    for (std::size_t i = 0; i < m.letters.size(); ++i) {
      LetterRec l;
      l.index = static_cast<int>(i);
      l.letter = &m.letters[i];
      for (const std::string& r : m.letters[i].reps) l.reps.push_back(rep_named(r, m.letters[i].at));
      l.dims = table.letters()[i].dims;
      l.first = table.letters()[i].first;
      letters_[m.letters[i].name] = l;
    }
    for (const Tensor& t : m.tensors) tensors_[t.name] = &t;
    for (const Operator& o : m.operators) ops_[o.name] = &o;
  }

  // The expression's components over its open indices (row-major), or with every open index fixed, one component.
  std::vector<Symbol> expression(const Expression& e, const std::vector<OutSpec>& outs, bool upper,
                                 const std::vector<int>* fixed) {
    std::vector<int> fix(outs.size(), -1);
    if (fixed) fix = *fixed;
    std::vector<std::uint64_t> stride(outs.size(), 0);
    std::uint64_t total = 1;
    for (std::size_t k = outs.size(); k-- > 0;) {
      if (fix[k] >= 0) continue;
      stride[k] = total;
      total *= static_cast<std::uint64_t>(outs[k].rep->dim);
      if (total > (std::uint64_t{1} << 28)) {
        fail(m_, e.terms.empty() ? Location{} : e.terms.front().at, "too many components to expand");
      }
    }
    Buckets acc;
    for (const Term& t : e.terms) {
      if (exempt(t)) continue;
      for (const Flat& f : compile(t, outs, upper)) {
        const Join j(f, fix, stride, alg_);
        j.run(threads_, acc);
      }
    }
    std::vector<Symbol> out(static_cast<std::size_t>(total));
    for (auto& [key, b] : acc) out[static_cast<std::size_t>(key)] = Symbol::from_terms(std::move(b.terms));
    return out;
  }

  // An operator of the model: expanded here, or taken from the given expansion.
  OpResult& op_result(const std::string& name, Location at) {
    const auto it = op_cache_.find(name);
    if (it != op_cache_.end()) return *it->second;
    auto r = std::make_unique<OpResult>();
    if (given_) {
      const ExpandedOperator* found = nullptr;
      for (const ExpandedOperator& o : *given_) {
        if (o.name == name) found = &o;
      }
      if (!found) fail(m_, at, "operator '" + name + "' is not in the expanded model");
      r->dims = found->open_dims;
      r->comps = &found->components;
    } else {
      const auto o = ops_.find(name);
      if (o == ops_.end()) fail(m_, at, "unknown operator '" + name + "'");
      if (!in_progress_.insert(name).second) fail(m_, at, "operator '" + name + "' is defined in terms of itself");
      std::vector<OutSpec> outs;
      for (const IndexSlot& s : o->second->open) {
        outs.push_back(OutSpec{s.index, rep_named(s.rep, o->second->at)});
        r->dims.push_back(outs.back().rep->dim);
      }
      r->own = expression(o->second->body, outs, true, nullptr);
      r->comps = &r->own;
      in_progress_.erase(name);
    }
    auto t = std::make_shared<OTab>();
    t->dims = r->dims;
    for (std::size_t k = 0; k < r->comps->size(); ++k) {
      if ((*r->comps)[k].is_zero()) continue;
      t->idx.push_back(decode(k, r->dims));
      t->val.push_back(&(*r->comps)[k]);
    }
    r->table = t;
    OpResult& ref = *r;
    op_cache_[name] = std::move(r);
    return ref;
  }

  // An observable taken from its words alone (ExpandedOperator::from_words): every term (zero ones aside) a real number
  // times one trace, and no other factor, of one word (no commutator, no Dual) whose letters are bosonic, Hermitian
  // (dagger sign +1, their own conjugate), in an adjoint basis of Hermitian generators and pairwise commuting (no
  // bracket between any two of the term's letters), every index of the word summed in a pair over a symmetric metric,
  // and the word equal to its reversal up to rotation and renaming. Then Tr(W)^dagger = Tr(W reversed) = Tr(W): the
  // term is Hermitian; and every monomial of its Weyl symbol holds the word's letters (commuting letters leave no
  // contraction terms), so its parity row is the word's letter counts modulo 2. A term whose expansion vanishes would add
  // a row the components do not have: a sign symmetry is then not applied, never applied wrongly. Anything else returns
  // false, and the observable is expanded into components as before.
  bool word_observable(const Observable& o, std::vector<std::vector<int>>& rows) {
    const algebra::ComponentTable& table = alg_.table();
    std::set<std::vector<int>> found;
    for (const Term& term : o.body.terms) {
      if (exempt(term)) continue;
      const ParamPoly coef = eval(m_, params_, term.coefficient);
      if (coef.is_zero()) continue;
      if (!coef.is_constant() || !coef.constant_term().is_real()) return false;
      if (term.factors.size() != 1 || term.factors.front().kind != Factor::Kind::trace) return false;
      TermRec t = build_term(term);
      if (t.mats.size() != 1 || t.mats.front().line || t.mats.front().words.size() != 1) return false;
      const Word& w = t.mats.front().words.front();
      if (w.sign != 1 || w.leaves.empty()) return false;
      const std::map<std::string, int> c = counts(t);
      for (const Occ& occ : t.occs) {
        if (c.at(occ.name) != 2 || !occ.rep || !symmetric(occ.rep->metric)) return false;
      }
      std::vector<int> row(table.letters().size(), 0);
      std::vector<int> letters;
      for (const int id : w.leaves) {
        const Leaf& leaf = t.leaves[static_cast<std::size_t>(id)];
        if (leaf.dual || leaf.letter < 0) return false;
        const algebra::LetterInfo& li = table.letters()[static_cast<std::size_t>(leaf.letter)];
        if (li.fermion || li.complex || li.dagger_sign != 1 || li.conjugate != leaf.letter) return false;
        if (!hermitian_generators(letters_by_index(leaf.letter).reps[leaf.gauge_slot])) return false;
        row[static_cast<std::size_t>(leaf.letter)] ^= 1;
        letters.push_back(leaf.letter);
      }
      for (const int a : letters)
        for (const int b : letters)
          if (!commute(a, b)) return false;
      if (!own_reversal(t, w)) return false;
      found.insert(std::move(row));
    }
    rows.assign(found.begin(), found.end());
    return true;
  }

  static bool symmetric(const exact::DenseMatrix& g) {
    if (g.rows != g.cols) return false;
    for (int i = 0; i < g.rows; ++i)
      for (int j = i + 1; j < g.cols; ++j)
        if (!(g.at(i, j) == g.at(j, i))) return false;
    return true;
  }

  // Every generator of an adjoint basis Hermitian (T_A^dagger = T_A), so that (L^A T_A)^dagger = L^A T_A for a real letter.
  bool hermitian_generators(const RepBasis* r) {
    if (!r || r->kind != RepKind::adjoint || r->adjoint_matrices.empty()) return false;
    const auto it = hermitian_cache_.find(r);
    if (it != hermitian_cache_.end()) return it->second;
    bool ok = true;
    for (const exact::DenseMatrix& m : r->adjoint_matrices) {
      ok = ok && m.rows == m.cols;
      for (int i = 0; ok && i < m.rows; ++i)
        for (int j = 0; ok && j < m.cols; ++j) ok = m.at(i, j) == m.at(j, i).conj();
      if (!ok) break;
    }
    hermitian_cache_[r] = ok;
    return ok;
  }

  // No bracket between a component of letter a and one of letter b.
  bool commute(int a, int b) const {
    const algebra::ComponentTable& table = alg_.table();
    const algebra::LetterInfo& la = table.letters()[static_cast<std::size_t>(a)];
    for (std::uint32_t c = la.first; c < la.first + la.count; ++c)
      for (const auto& [d, v] : table.bracket_row(c)) {
        (void)v;
        if (table.letter_of(d) == b) return false;
      }
    return true;
  }

  // A word as (letter, index names) per position: the least over its rotations of its text with the indices renamed in
  // order of first appearance.
  static std::string canonical_word(const std::vector<std::pair<int, std::vector<std::string>>>& w) {
    std::string best;
    const std::size_t k = w.size();
    for (std::size_t r = 0; r < k; ++r) {
      std::map<std::string, int> name;
      std::string s;
      for (std::size_t p = 0; p < k; ++p) {
        const auto& [letter, idx] = w[(r + p) % k];
        s += std::to_string(letter);
        s += '[';
        for (const std::string& n : idx) {
          s += std::to_string(name.emplace(n, static_cast<int>(name.size())).first->second);
          s += ',';
        }
        s += ']';
      }
      if (r == 0 || s < best) best = std::move(s);
    }
    return best;
  }

  // Whether a word equals its reversal up to rotation and the renaming of its summed indices.
  static bool own_reversal(const TermRec& t, const Word& w) {
    std::vector<std::pair<int, std::vector<std::string>>> seq;
    for (const int id : w.leaves) {
      const Leaf& leaf = t.leaves[static_cast<std::size_t>(id)];
      std::vector<std::string> idx;
      for (const int o : leaf.occ) idx.push_back(t.occs[static_cast<std::size_t>(o)].name);
      seq.emplace_back(leaf.letter, std::move(idx));
    }
    const std::vector<std::pair<int, std::vector<std::string>>> rev(seq.rbegin(), seq.rend());
    return canonical_word(seq) == canonical_word(rev);
  }

  // expand_expression: the free indices' representations from their use, their values from the caller.
  Symbol bound_expression(const Expression& e, const std::vector<std::pair<std::string, int>>& values) {
    const RepHints reps = infer_expression(e, RepHints{});
    const std::vector<std::string> free = free_names(e);
    std::vector<OutSpec> outs;
    std::vector<int> fixed;
    const Location at = e.terms.empty() ? Location{} : e.terms.front().at;
    for (const std::string& n : free) {
      const auto r = reps.find(n);
      if (r == reps.end() || !r->second) fail(m_, at, "cannot tell the representation of the free index '" + n + "'");
      const auto v = std::find_if(values.begin(), values.end(), [&](const auto& kv) { return kv.first == n; });
      if (v == values.end()) fail(m_, at, "the free index '" + n + "' has no value");
      if (v->second < 0 || v->second >= r->second->dim) {
        fail(m_, at, "the value " + std::to_string(v->second) + " of index '" + n + "' is out of range (dimension " +
                         std::to_string(r->second->dim) + ")");
      }
      outs.push_back(OutSpec{n, r->second});
      fixed.push_back(v->second);
    }
    std::vector<Symbol> out = expression(e, outs, true, &fixed);
    return out.empty() ? Symbol() : std::move(out.front());
  }

  // tensor_components: a declared tensor's table, dense in row-major order over its slots.
  std::vector<QI> dense_tensor(const std::string& name, std::vector<int>& dims) {
    const std::shared_ptr<const CTab> t = tensor_table(name, Location{});
    dims = t->dims;
    std::size_t size = 1;
    for (int d : dims) size *= static_cast<std::size_t>(d);
    std::vector<QI> out(size);
    for (std::size_t k = 0; k < t->idx.size(); ++k) {
      if (!t->constant[k]) fail(m_, Location{}, "tensor '" + name + "' has a component with a symbolic parameter");
      std::size_t flat = 0;
      for (std::size_t j = 0; j < dims.size(); ++j) flat = flat * static_cast<std::size_t>(dims[j]) + static_cast<std::size_t>(t->idx[k][j]);
      out[flat] += t->cval[k];
    }
    return out;
  }

 private:
  const RepBasis* rep_named(const std::string& name, Location at) const {
    const auto it = reps_.find(name);
    if (it == reps_.end()) fail(m_, at, "unknown representation '" + name + "'");
    return it->second;
  }

  const LetterRec& letter_named(const std::string& name, Location at) const {
    const auto it = letters_.find(name);
    if (it == letters_.end()) fail(m_, at, "unknown letter '" + name + "'");
    return it->second;
  }

  const RepBasis* basis(const group::GroupFactor& g, RepKind kind, Location at,
                        const Rational& charge = Rational(0)) const {
    try {
      return &tensor::rep_basis(g, kind, charge);
    } catch (const std::invalid_argument& e) {
      fail(m_, at, std::string("no ") + kind_name(kind) + " representation of " + group::display_name(g) + ": " + e.what());
    }
  }

  // The declared adjoint representation of the gauge group, the one Dual uses (docs/MODEL_FORMAT.md §10.7).
  const RepBasis* gauge_adjoint(Location at) const {
    const RepBasis* found = nullptr;
    for (const Rep& r : m_.reps) {
      const RepBasis* b = rep_named(r.name, r.at);
      if (b->kind != RepKind::adjoint || b->group.role != group::Role::gauge) continue;
      if (found && found->group.name != b->group.name) fail(m_, at, "Dual is ambiguous: several gauge groups have an adjoint");
      if (!found) found = b;
    }
    if (!found) fail(m_, at, "Dual needs an adjoint representation of the gauge group");
    return found;
  }

  std::size_t gauge_slot(const LetterRec& l, bool fundamental, Location at) const {
    std::size_t found = l.reps.size();
    int count = 0;
    for (std::size_t k = 0; k < l.reps.size(); ++k) {
      const RepBasis* r = l.reps[k];
      if (r->group.role != group::Role::gauge) continue;
      const bool ok = fundamental ? (r->kind == RepKind::fundamental || r->kind == RepKind::antifundamental)
                                  : r->kind == RepKind::adjoint;
      if (ok) {
        found = k;
        ++count;
      }
    }
    if (count != 1) {
      fail(m_, at, "letter '" + l.letter->name + "' needs exactly one " + (fundamental ? "fundamental" : "adjoint") +
                       " slot of a gauge group in matrix notation");
    }
    return found;
  }

  // ---- building the record of a term ----

  int add_occ(TermRec& t, const std::string& name, const RepBasis* rep, bool upper, Location at) const {
    t.occs.push_back(Occ{name, rep, upper, at});
    return static_cast<int>(t.occs.size()) - 1;
  }

  int add_leaf(TermRec& t, const MatrixFactor& f, bool end) const {
    Leaf leaf;
    leaf.at = f.at;
    if (f.kind == MatrixFactor::Kind::dual) {
      leaf.dual = true;
      if (f.indices.size() != 1) fail(m_, f.at, "Dual takes exactly one adjoint index");
      leaf.occ.push_back(add_occ(t, f.indices[0], gauge_adjoint(f.at), true, f.at));
    } else {
      const LetterRec& l = letter_named(f.letter, f.at);
      leaf.letter = l.index;
      leaf.gauge_slot = gauge_slot(l, end, f.at);
      if (f.indices.size() + 1 != l.reps.size()) {
        fail(m_, f.at, "in matrix notation letter '" + f.letter + "' takes " + std::to_string(l.reps.size() - 1) +
                           " indices");
      }
      std::size_t j = 0;
      for (std::size_t k = 0; k < l.reps.size(); ++k) {
        if (k == leaf.gauge_slot) continue;
        leaf.occ.push_back(add_occ(t, f.indices[j++], l.reps[k], true, f.at));
      }
    }
    t.leaves.push_back(std::move(leaf));
    return static_cast<int>(t.leaves.size()) - 1;
  }

  static Word concat(const Word& a, const Word& b, int sign) {
    Word w;
    w.sign = a.sign * b.sign * sign;
    w.leaves = a.leaves;
    w.leaves.insert(w.leaves.end(), b.leaves.begin(), b.leaves.end());
    return w;
  }

  // The words of a matrix product: commutators multiplied out, each word with its sign and its leaves in order.
  std::vector<Word> product_words(TermRec& t, const MatrixProduct& p, bool line_top) const {
    std::vector<Word> acc(1);
    const std::size_t n = p.factors.size();
    for (std::size_t k = 0; k < n; ++k) {
      const MatrixFactor& f = p.factors[k];
      std::vector<Word> fw;
      if (f.kind == MatrixFactor::Kind::commutator) {
        const std::vector<Word> l = product_words(t, *f.left, false);
        const std::vector<Word> r = product_words(t, *f.right, false);
        for (const Word& a : l) {
          for (const Word& b : r) fw.push_back(concat(a, b, 1));
        }
        for (const Word& a : l) {
          for (const Word& b : r) fw.push_back(concat(b, a, -1));
        }
      } else {
        Word w;
        w.leaves.push_back(add_leaf(t, f, line_top && (k == 0 || k + 1 == n)));
        fw.push_back(std::move(w));
      }
      std::vector<Word> next;
      for (const Word& a : acc) {
        for (const Word& b : fw) next.push_back(concat(a, b, 1));
      }
      acc = std::move(next);
    }
    return acc;
  }

  TermRec build_term(const Term& term) const {
    TermRec t;
    t.at = term.at;
    for (const Factor& f : term.factors) {
      FactorRec fr;
      fr.at = f.at;
      switch (f.kind) {
        case Factor::Kind::letter: {
          const LetterRec& l = letter_named(f.name, f.at);
          if (f.indices.size() != l.reps.size()) fail(m_, f.at, "letter '" + f.name + "' has the wrong number of indices");
          fr.k = FactorRec::K::letter;
          fr.index = l.index;
          for (std::size_t k = 0; k < f.indices.size(); ++k) fr.occ.push_back(add_occ(t, f.indices[k], l.reps[k], true, f.at));
          break;
        }
        case Factor::Kind::op: {
          const auto o = ops_.find(f.name);
          if (o == ops_.end()) fail(m_, f.at, "unknown operator '" + f.name + "'");
          if (f.indices.size() != o->second->open.size()) fail(m_, f.at, "operator '" + f.name + "' has the wrong number of indices");
          fr.k = FactorRec::K::op;
          fr.name = f.name;
          for (std::size_t k = 0; k < f.indices.size(); ++k) {
            fr.occ.push_back(add_occ(t, f.indices[k], rep_named(o->second->open[k].rep, f.at), true, f.at));
          }
          break;
        }
        case Factor::Kind::tensor: {
          std::vector<std::string> all = f.indices;
          all.insert(all.end(), f.spinor_indices.begin(), f.spinor_indices.end());
          const auto td = tensors_.find(f.name);
          if (td != tensors_.end()) {
            const Tensor& tn = *td->second;
            if (all.size() != tn.slots.size()) fail(m_, f.at, "tensor '" + f.name + "' has the wrong number of indices");
            fr.k = FactorRec::K::tensor;
            fr.name = f.name;
            for (std::size_t k = 0; k < all.size(); ++k) {
              fr.occ.push_back(add_occ(t, all[k], rep_named(tn.slots[k].rep, tn.at), false, f.at));
            }
          } else {
            PrimRec p;
            p.name = f.name;
            p.nvec = f.indices.size();
            p.at = f.at;
            for (const std::string& n : all) p.occ.push_back(add_occ(t, n, nullptr, false, f.at));
            fr.k = FactorRec::K::prim;
            fr.index = static_cast<int>(t.prims.size());
            fr.occ = p.occ;
            t.prims.push_back(std::move(p));
          }
          break;
        }
        case Factor::Kind::trace:
        case Factor::Kind::line: {
          MatRec mr;
          mr.line = f.kind == Factor::Kind::line;
          mr.at = f.at;
          mr.words = product_words(t, *f.product, mr.line);
          fr.k = FactorRec::K::matrix;
          fr.index = static_cast<int>(t.mats.size());
          t.mats.push_back(std::move(mr));
          break;
        }
        case Factor::Kind::group: {
          GroupRec g;
          g.inner = f.inner.get();
          g.at = f.at;
          g.free = free_names(*f.inner);
          for (const std::string& n : g.free) g.occ.push_back(add_occ(t, n, nullptr, true, f.at));
          fr.k = FactorRec::K::group;
          fr.index = static_cast<int>(t.groups.size());
          fr.occ = g.occ;
          t.groups.push_back(std::move(g));
          break;
        }
      }
      t.factors.push_back(std::move(fr));
    }
    return t;
  }

  static std::map<std::string, int> counts(const TermRec& t) {
    std::map<std::string, int> c;
    for (const Occ& o : t.occs) ++c[o.name];
    return c;
  }

  // The free indices of an expression, in their order of appearance in its first term.
  std::vector<std::string> free_names(const Expression& e) const {
    for (const Term& term : e.terms) {
      if (exempt(term)) continue;
      const TermRec t = build_term(term);
      const std::map<std::string, int> c = counts(t);
      std::vector<std::string> out;
      for (const Occ& o : t.occs) {
        if (c.at(o.name) == 1) out.push_back(o.name);
      }
      return out;
    }
    return {};
  }

  // ---- inference of the representations of primitive slots ----

  bool infer_prim(TermRec& t, const PrimRec& p) const {
    bool changed = false;
    auto rep = [&](std::size_t k) -> const RepBasis*& { return t.occs[static_cast<std::size_t>(p.occ[k])].rep; };
    auto set = [&](std::size_t k, const RepBasis* r) {
      if (!rep(k) && r) {
        rep(k) = r;
        changed = true;
      }
    };
    if (p.name == "delta") {
      if (p.occ.size() != 2) return false;
      if (rep(0) && !rep(1)) set(1, rep(0)->complex ? conjugate_of(rep(0)) : rep(0));
      if (rep(1) && !rep(0)) set(0, rep(1)->complex ? conjugate_of(rep(1)) : rep(1));
      return changed;
    }
    if (p.name == "eps" || p.name == "epshat" || p.name == "Omega") {
      const RepBasis* known = nullptr;
      for (std::size_t k = 0; k < p.occ.size() && !known; ++k) known = rep(k);
      for (std::size_t k = 0; k < p.occ.size(); ++k) set(k, known);
      return changed;
    }
    // Gamma, GammaAS, Commutant: [vector or commutant indices](spinor, spinor) of one Spin(d).
    const group::GroupFactor* g = nullptr;
    for (std::size_t k = 0; k < p.occ.size() && !g; ++k) {
      if (rep(k)) g = &rep(k)->group;
    }
    if (!g || p.occ.size() != p.nvec + 2) return false;
    const RepKind vk = p.name == "Commutant" ? RepKind::commutant : RepKind::vector;
    for (std::size_t k = 0; k < p.nvec; ++k) set(k, basis(*g, vk, p.at));
    const bool flip = p.name == "Gamma" || (p.name == "GammaAS" && p.nvec % 2 == 1);
    auto other = [&](const RepBasis* s) -> const RepBasis* {
      if (s->kind == RepKind::spinor || !flip) return s;
      return basis(s->group, s->kind == RepKind::spinor_plus ? RepKind::spinor_minus : RepKind::spinor_plus, p.at);
    };
    const std::size_t a = p.nvec, b = p.nvec + 1;
    if (!rep(a) && !rep(b)) {
      set(a, basis(*g, RepKind::spinor, p.at));
      set(b, basis(*g, RepKind::spinor, p.at));
    } else if (rep(a) && !rep(b) && is_spinor(rep(a)->kind)) {
      set(b, other(rep(a)));
    } else if (rep(b) && !rep(a) && is_spinor(rep(b)->kind)) {
      set(a, other(rep(b)));
    }
    return changed;
  }

  void infer_term(TermRec& t, const RepHints& hints) const {
    const std::map<std::string, int> c = counts(t);
    for (std::size_t guard = 0; guard <= t.occs.size() + 2; ++guard) {
      bool changed = false;
      std::map<std::string, const RepBasis*> known;
      for (const Occ& o : t.occs) {
        if (o.rep && !known.count(o.name)) known[o.name] = o.rep;
      }
      for (Occ& o : t.occs) {
        if (o.rep) continue;
        const auto k = known.find(o.name);
        if (k != known.end()) {
          o.rep = k->second;
          changed = true;
          continue;
        }
        if (c.at(o.name) != 1) continue;
        const auto h = hints.find(o.name);
        if (h != hints.end() && h->second) {
          o.rep = h->second;
          changed = true;
        }
      }
      for (const PrimRec& p : t.prims) changed = infer_prim(t, p) || changed;
      for (const GroupRec& g : t.groups) {
        bool missing = false;
        RepHints inner;
        for (std::size_t k = 0; k < g.free.size(); ++k) {
          const RepBasis* r = t.occs[static_cast<std::size_t>(g.occ[k])].rep;
          inner[g.free[k]] = r;
          missing = missing || !r;
        }
        if (!missing) continue;
        const RepHints res = infer_expression(*g.inner, inner);
        for (std::size_t k = 0; k < g.free.size(); ++k) {
          const RepBasis*& r = t.occs[static_cast<std::size_t>(g.occ[k])].rep;
          const auto it = res.find(g.free[k]);
          if (!r && it != res.end() && it->second) {
            r = it->second;
            changed = true;
          }
        }
      }
      if (!changed) break;
    }
  }

  // The representations of an expression's free indices, from every term; hints are known ones.
  RepHints infer_expression(const Expression& e, const RepHints& hints) const {
    RepHints cur = hints;
    std::vector<TermRec> recs;
    for (const Term& term : e.terms) {
      if (!exempt(term)) recs.push_back(build_term(term));
    }
    for (std::size_t pass = 0; pass < 8; ++pass) {
      bool changed = false;
      for (TermRec& t : recs) {
        infer_term(t, cur);
        const std::map<std::string, int> c = counts(t);
        for (const Occ& o : t.occs) {
          if (c.at(o.name) != 1 || !o.rep) continue;
          const auto it = cur.find(o.name);
          if (it == cur.end() || !it->second) {
            cur[o.name] = o.rep;
            changed = true;
          } else if (it->second != o.rep && !conjugate_reps(it->second, o.rep)) {
            fail(m_, o.at, "index '" + o.name + "' is used with two representations, " + rep_text(it->second) + " and " +
                               rep_text(o.rep));
          }
        }
      }
      if (!changed) break;
    }
    return cur;
  }

  // ---- tables ----

  std::shared_ptr<const CTab> metric_table(const RepBasis* r, bool inverse) {
    const std::string key = ptr_key(r) + (inverse ? "i" : "m");
    const auto it = metric_cache_.find(key);
    if (it != metric_cache_.end()) return it->second;
    std::shared_ptr<const CTab> t = matrix_table(inverse ? r->inverse_metric : r->metric);
    metric_cache_[key] = t;
    return t;
  }

  std::shared_ptr<const CTab> sparse_table(const tensor::SparseTensor& s) const {
    auto t = std::make_shared<CTab>();
    t->dims = s.dims;
    for (const auto& [i, v] : s.entries) t->add(i, ParamPoly(v));
    return t;
  }

  std::shared_ptr<const CTab> prim_table(const TermRec& t, const PrimRec& p) {
    std::vector<const RepBasis*> r;
    std::string key = p.name + ":" + std::to_string(p.nvec);
    for (const int o : p.occ) {
      r.push_back(t.occs[static_cast<std::size_t>(o)].rep);
      key += ":" + ptr_key(r.back());
    }
    const auto it = prim_cache_.find(key);
    if (it != prim_cache_.end()) return it->second;
    std::shared_ptr<const CTab> out;
    auto all_same = [&]() {
      for (const RepBasis* x : r) {
        if (x != r[0]) fail(m_, p.at, "the indices of '" + p.name + "' are in different representations");
      }
    };
    if (p.name == "delta") {
      if (r.size() != 2) fail(m_, p.at, "'delta' takes two indices");
      if (r[0] == r[1]) {
        out = matrix_table(r[0]->metric);
      } else if (conjugate_reps(r[0], r[1])) {
        out = matrix_table(DenseMatrix::identity(r[0]->dim));
      } else {
        fail(m_, p.at, "'delta' pairs " + rep_text(r[0]) + " with " + rep_text(r[1]));
      }
    } else if (p.name == "eps" || p.name == "epshat") {
      all_same();
      const int n = static_cast<int>(r.size());
      if (p.name == "epshat" && n != 3) fail(m_, p.at, "'epshat' takes three indices");
      if (r[0]->dim != n) {
        fail(m_, p.at, "'" + p.name + "' has " + std::to_string(n) + " indices on " + rep_text(r[0]) + " of dimension " +
                           std::to_string(r[0]->dim));
      }
      out = sparse_table(p.name == "eps" ? tensor::epsilon_tensor(n) : tensor::epshat_tensor());
    } else if (p.name == "Omega") {
      if (r.size() != 2) fail(m_, p.at, "'Omega' takes two indices");
      all_same();
      try {
        out = sparse_table(tensor::omega_tensor(*r[0]));
      } catch (const std::invalid_argument& e) {
        fail(m_, p.at, e.what());
      }
    } else if (p.name == "Gamma" || p.name == "GammaAS" || p.name == "Commutant") {
      out = clifford_table(p, r);
    } else {
      fail(m_, p.at, "unknown primitive tensor '" + p.name + "'");
    }
    prim_cache_[key] = out;
    return out;
  }

  std::shared_ptr<const CTab> clifford_table(const PrimRec& p, const std::vector<const RepBasis*>& r) const {
    if (r.size() != p.nvec + 2) fail(m_, p.at, "'" + p.name + "' takes two spinor indices");
    const group::GroupFactor& g = r.back()->group;
    if (g.type != group::GroupType::spin) fail(m_, p.at, "'" + p.name + "' needs indices of a Spin group");
    const RepKind vk = p.name == "Commutant" ? RepKind::commutant : RepKind::vector;
    for (std::size_t k = 0; k < r.size(); ++k) {
      const bool ok = r[k]->group.name == g.name && (k < p.nvec ? r[k]->kind == vk : is_spinor(r[k]->kind));
      if (!ok) fail(m_, p.at, "index " + std::to_string(k + 1) + " of '" + p.name + "' is in " + rep_text(r[k]));
    }
    const tensor::CliffordModule* mod = nullptr;
    try {
      mod = &tensor::real_clifford_module(g.n);
    } catch (const std::invalid_argument& e) {
      fail(m_, p.at, e.what());
    }
    tensor::SparseTensor full;
    try {
      if (p.name == "Gamma") {
        if (p.nvec != 1) fail(m_, p.at, "'Gamma' takes one vector index");
        full = tensor::gamma_tensor(*mod);
      } else if (p.name == "GammaAS") {
        full = tensor::gamma_as_tensor(*mod, static_cast<int>(p.nvec));
      } else {
        if (p.nvec != 1) fail(m_, p.at, "'Commutant' takes one commutant index");
        full = tensor::commutant_tensor(*mod);
      }
    } catch (const std::invalid_argument& e) {
      fail(m_, p.at, e.what());
    }
    // The halves: the module's indices where the (diagonal) orientation is +1 or -1, in increasing order.
    std::vector<std::vector<int>> maps(2);
    for (std::size_t k = 0; k < 2; ++k) {
      const RepBasis* s = r[p.nvec + k];
      maps[k].assign(static_cast<std::size_t>(mod->n), -1);
      int next = 0;
      for (int i = 0; i < mod->n; ++i) {
        bool keep = true;
        if (s->kind != RepKind::spinor) {
          const QI& o = mod->orientation.at(i, i);
          keep = o == QI(s->kind == RepKind::spinor_plus ? 1 : -1);
        }
        if (keep) maps[k][static_cast<std::size_t>(i)] = next++;
      }
      if (next != s->dim) fail(m_, p.at, "the spinor halves of the module do not match " + rep_text(s));
    }
    auto t = std::make_shared<CTab>();
    t->dims = full.dims;
    t->dims[p.nvec] = r[p.nvec]->dim;
    t->dims[p.nvec + 1] = r[p.nvec + 1]->dim;
    for (const auto& [i, v] : full.entries) {
      std::vector<int> j = i;
      const int a = maps[0][static_cast<std::size_t>(i[p.nvec])];
      const int b = maps[1][static_cast<std::size_t>(i[p.nvec + 1])];
      if (a < 0 || b < 0) continue;
      j[p.nvec] = a;
      j[p.nvec + 1] = b;
      t->add(std::move(j), ParamPoly(v));
    }
    return t;
  }

  std::shared_ptr<const CTab> tensor_table(const std::string& name, Location at) {
    const auto it = tensor_cache_.find(name);
    if (it != tensor_cache_.end()) return it->second;
    const auto td = tensors_.find(name);
    if (td == tensors_.end()) fail(m_, at, "unknown tensor '" + name + "'");
    const Tensor& tn = *td->second;
    if (!in_progress_.insert(name).second) fail(m_, tn.at, "tensor '" + name + "' is defined in terms of itself");
    auto t = std::make_shared<CTab>();
    std::vector<OutSpec> outs;
    for (const IndexSlot& s : tn.slots) {
      outs.push_back(OutSpec{s.index, rep_named(s.rep, tn.at)});
      t->dims.push_back(outs.back().rep->dim);
    }
    if (tn.closed_form) {
      const std::vector<Symbol> vals = expression(*tn.closed_form, outs, false, nullptr);
      for (std::size_t k = 0; k < vals.size(); ++k) {
        const auto& terms = vals[k].terms();
        if (terms.empty()) continue;
        if (terms.size() != 1 || !(terms[0].first == Monomial{})) {
          fail(m_, tn.at, "tensor '" + name + "' is not a c-number: its closed form contains letters");
        }
        t->add(decode(k, t->dims), terms[0].second);
      }
    } else {
      for (const auto& [tuple, coef] : tn.components) {
        std::vector<int> i;
        for (std::size_t k = 0; k < tuple.size(); ++k) {
          if (k >= t->dims.size() || tuple[k] < 1 || tuple[k] > t->dims[k]) {
            fail(m_, tn.at, "a component index of tensor '" + name + "' is out of range");
          }
          i.push_back(tuple[k] - 1);
        }
        t->add(std::move(i), eval(m_, params_, coef));
      }
    }
    in_progress_.erase(name);
    tensor_cache_[name] = t;
    return t;
  }

  // The trace Tr(M_1 ... M_k) or the line (S M_1 ... M_k E)_{kl} over the adjoint of `adj`'s group, with M = T_A for
  // kind 'A' and M = g^{ab} T_b for kind 'D' (Dual).
  std::shared_ptr<const CTab> structure_table(bool line, const RepBasis* adj, const std::string& kinds,
                                              const RepBasis* start, const RepBasis* end, Location at) {
    const std::string key = std::string(line ? "L" : "T") + ptr_key(adj) + ":" + kinds + ":" +
                            (line ? ptr_key(start) + ":" + ptr_key(end) : std::string());
    const auto it = structure_cache_.find(key);
    if (it != structure_cache_.end()) return it->second;
    if (adj->adjoint_matrices.size() != static_cast<std::size_t>(adj->dim) || adj->dim == 0) {
      fail(m_, at, "matrix notation needs the adjoint basis of the gauge group");
    }
    const int n = adj->adjoint_matrices.front().rows;
    std::vector<SpMat> t_list, d_list;
    for (const DenseMatrix& m : adj->adjoint_matrices) t_list.push_back(sp_of(m));
    if (kinds.find('D') != std::string::npos) {
      for (int a = 0; a < adj->dim; ++a) {
        DenseMatrix d(n, n);
        for (int b = 0; b < adj->dim; ++b) {
          const QI& g = adj->inverse_metric.at(a, b);
          if (g.is_zero()) continue;
          d = d + exact::scale(g, adj->adjoint_matrices[static_cast<std::size_t>(b)]);
        }
        d_list.push_back(sp_of(d));
      }
    }
    const Choices t_mats(std::move(t_list), n), d_mats(std::move(d_list), n);
    std::vector<const Choices*> mats;
    for (const char k : kinds) mats.push_back(k == 'D' ? &d_mats : &t_mats);
    auto t = std::make_shared<CTab>();
    for (std::size_t k = 0; k < kinds.size(); ++k) t->dims.push_back(adj->dim);
    std::vector<int> idx;
    if (!line) {
      auto finish = [&](const SpMat& prod, const std::vector<int>& i) { t->add(i, ParamPoly(sp_trace(prod))); };
      chain(mats, 0, sp_identity(n), idx, finish);
    } else {
      if (start->dim != n || end->dim != n) fail(m_, at, "the line's end letters do not match the gauge group");
      const SpMat s = start->kind == RepKind::antifundamental ? sp_identity(n) : sp_of(start->metric);
      const SpMat e = end->kind == RepKind::fundamental ? sp_identity(n) : sp_of(end->metric);
      t->dims.insert(t->dims.begin(), n);
      t->dims.push_back(n);
      auto finish = [&](const SpMat& prod, const std::vector<int>& i) {
        const SpMat full = sp_mul(prod, e);
        for (std::size_t r = 0; r < full.rows.size(); ++r) {
          for (const auto& [c, v] : full.rows[r]) {
            std::vector<int> j;
            j.push_back(static_cast<int>(r));
            j.insert(j.end(), i.begin(), i.end());
            j.push_back(c);
            t->add(std::move(j), ParamPoly(v));
          }
        }
      };
      chain(mats, 0, s, idx, finish);
    }
    structure_cache_[key] = t;
    return t;
  }

  // ---- compiling a term into flat products ----

  std::vector<Flat> compile(const Term& term, const std::vector<OutSpec>& outs, bool upper) {
    std::vector<Flat> flats;
    const ParamPoly coef = eval(m_, params_, term.coefficient);
    if (coef.is_zero()) return flats;
    TermRec t = build_term(term);
    RepHints hints;
    for (const OutSpec& o : outs) hints[o.name] = o.rep;
    infer_term(t, hints);
    for (const Occ& o : t.occs) {
      if (!o.rep) fail(m_, o.at, "cannot tell the representation of index '" + o.name + "'");
    }

    // Variables: one per occurrence, one per open index, one per gauge slot of a matrix letter.
    const std::size_t nocc = t.occs.size();
    std::vector<int> dims;
    for (const Occ& o : t.occs) dims.push_back(o.rep->dim);
    for (const OutSpec& o : outs) dims.push_back(o.rep->dim);
    for (Leaf& leaf : t.leaves) {
      if (leaf.dual) continue;
      leaf.gauge_var = static_cast<int>(dims.size());
      dims.push_back(letters_by_index(leaf.letter).dims[leaf.gauge_slot]);
    }
    UnionFind uf(dims.size());
    std::vector<Atom> metric_atoms;
    auto unite = [&](int a, int b, const std::string& name, Location at) {
      if (dims[static_cast<std::size_t>(a)] != dims[static_cast<std::size_t>(b)]) {
        fail(m_, at, "index '" + name + "' joins slots whose dimensions differ (" +
                         std::to_string(dims[static_cast<std::size_t>(a)]) + " and " +
                         std::to_string(dims[static_cast<std::size_t>(b)]) + ")");
      }
      uf.unite(a, b);
    };
    // Joins two occurrences (the first one written first) by their positions (see the top of this file).
    auto join_pair = [&](int va, const RepBasis* ra, bool ua, int vb, const RepBasis* rb, bool ub, const std::string& name,
                    Location at) {
      if (ra != rb && !conjugate_reps(ra, rb)) {
        if (ra->dim != rb->dim) {
          fail(m_, at, "index '" + name + "' joins slots whose dimensions differ (" + rep_text(ra) + " and " +
                           rep_text(rb) + ")");
        }
        fail(m_, at, "index '" + name + "' joins " + rep_text(ra) + " and " + rep_text(rb));
      }
      if (ra != rb || ua != ub) {
        unite(va, vb, name, at);
        return;
      }
      const DenseMatrix& g = ua ? ra->metric : ra->inverse_metric;
      if (is_identity(g)) {
        unite(va, vb, name, at);
        return;
      }
      Atom a;
      a.k = Atom::K::table;
      a.c = metric_table(ra, !ua);
      a.vars = {va, vb};
      metric_atoms.push_back(std::move(a));
    };
    std::map<std::string, std::vector<int>> by_name;
    for (std::size_t i = 0; i < nocc; ++i) by_name[t.occs[i].name].push_back(static_cast<int>(i));
    for (const auto& [name, list] : by_name) {
      const Occ& first = t.occs[static_cast<std::size_t>(list[0])];
      if (list.size() == 2) {
        const Occ& second = t.occs[static_cast<std::size_t>(list[1])];
        join_pair(list[0], first.rep, first.upper, list[1], second.rep, second.upper, name, second.at);
      } else if (list.size() == 1) {
        std::size_t k = 0;
        while (k < outs.size() && outs[k].name != name) ++k;
        if (k == outs.size()) fail(m_, first.at, "index '" + name + "' appears once, so it must be an open index (section 4)");
        // The open index acts as a partner of the other position: an open index of the same position is the same index.
        join_pair(static_cast<int>(nocc + k), outs[k].rep, !upper, list[0], first.rep, first.upper, name, first.at);
      } else {
        fail(m_, first.at, "index '" + name + "' appears more than twice in one term");
      }
    }
    for (const OutSpec& o : outs) {
      if (!by_name.count(o.name)) fail(m_, t.at, "the open index '" + o.name + "' does not appear in this term");
    }

    // Atoms that do not depend on the words of the matrix products.
    std::vector<Atom> fixed_atoms(t.factors.size());
    for (std::size_t fi = 0; fi < t.factors.size(); ++fi) {
      const FactorRec& fr = t.factors[fi];
      Atom& a = fixed_atoms[fi];
      a.vars = fr.occ;
      switch (fr.k) {
        case FactorRec::K::letter: {
          const LetterRec& l = letters_by_index(fr.index);
          a.k = Atom::K::letter;
          a.first = l.first;
          a.dims = l.dims;
          break;
        }
        case FactorRec::K::op:
          a.k = Atom::K::ops;
          a.o = op_result(fr.name, fr.at).table;
          break;
        case FactorRec::K::tensor:
          a.k = Atom::K::table;
          a.c = tensor_table(fr.name, fr.at);
          break;
        case FactorRec::K::prim:
          a.k = Atom::K::table;
          a.c = prim_table(t, t.prims[static_cast<std::size_t>(fr.index)]);
          break;
        case FactorRec::K::group: {
          const GroupRec& g = t.groups[static_cast<std::size_t>(fr.index)];
          std::vector<OutSpec> inner;
          std::vector<int> gdims;
          for (std::size_t k = 0; k < g.free.size(); ++k) {
            inner.push_back(OutSpec{g.free[k], t.occs[static_cast<std::size_t>(g.occ[k])].rep});
            gdims.push_back(inner.back().rep->dim);
          }
          std::vector<Symbol> vals = expression(*g.inner, inner, true, nullptr);
          bool constant = true;
          for (const Symbol& s : vals) {
            for (const auto& term_pair : s.terms()) constant = constant && term_pair.first == Monomial{};
          }
          if (constant) {
            auto c = std::make_shared<CTab>();
            c->dims = gdims;
            for (std::size_t k = 0; k < vals.size(); ++k) {
              if (!vals[k].is_zero()) c->add(decode(k, gdims), vals[k].terms()[0].second);
            }
            a.k = Atom::K::table;
            a.c = c;
          } else {
            auto o = std::make_shared<OTab>();
            o->dims = gdims;
            o->own = std::move(vals);
            for (std::size_t k = 0; k < o->own.size(); ++k) {
              if (o->own[k].is_zero()) continue;
              o->idx.push_back(decode(k, gdims));
              o->val.push_back(&o->own[k]);
            }
            a.k = Atom::K::ops;
            a.o = o;
          }
          break;
        }
        case FactorRec::K::matrix:
          break;
      }
    }

    // One flat product for each choice of words.
    std::vector<std::size_t> choice(t.mats.size(), 0);
    while (true) {
      Flat f;
      int sign = 1;
      int order = 0;
      for (std::size_t fi = 0; fi < t.factors.size(); ++fi) {
        const FactorRec& fr = t.factors[fi];
        if (fr.k != FactorRec::K::matrix) {
          Atom a = fixed_atoms[fi];
          if (a.k != Atom::K::table) a.order = order++;
          f.atoms.push_back(std::move(a));
          continue;
        }
        const MatRec& mr = t.mats[static_cast<std::size_t>(fr.index)];
        const Word& w = mr.words[choice[static_cast<std::size_t>(fr.index)]];
        sign *= w.sign;
        append_word(t, mr, w, f, order);
      }
      for (const Atom& a : metric_atoms) f.atoms.push_back(a);
      f.nops = order;
      f.coef = sign < 0 ? -coef : coef;
      // Variables: one per class of joined indices.
      std::map<int, int> compact_id;
      auto id = [&](int v) {
        const int r = uf.find(v);
        const auto it = compact_id.find(r);
        if (it != compact_id.end()) return it->second;
        const int n = static_cast<int>(f.dims.size());
        compact_id[r] = n;
        f.dims.push_back(dims[static_cast<std::size_t>(r)]);
        return n;
      };
      for (Atom& a : f.atoms) {
        for (int& v : a.vars) v = id(v);
        const std::vector<int>& adims = a.k == Atom::K::letter ? a.dims : (a.c ? a.c->dims : a.o->dims);
        if (adims.size() != a.vars.size()) fail(m_, t.at, "an index list does not fit its tensor");
        for (std::size_t p = 0; p < a.vars.size(); ++p) {
          if (adims[p] != f.dims[static_cast<std::size_t>(a.vars[p])]) {
            fail(m_, t.at, "a contraction of slots whose dimensions differ (" + std::to_string(adims[p]) + " and " +
                               std::to_string(f.dims[static_cast<std::size_t>(a.vars[p])]) + ")");
          }
        }
      }
      for (std::size_t k = 0; k < outs.size(); ++k) f.outs.push_back(id(static_cast<int>(nocc + k)));
      flats.push_back(std::move(f));
      std::size_t m = 0;
      while (m < choice.size()) {
        if (++choice[m] < t.mats[m].words.size()) break;
        choice[m] = 0;
        ++m;
      }
      if (m == choice.size()) break;
    }
    return flats;
  }

  const LetterRec& letters_by_index(int index) const {
    return letters_.at(m_.letters[static_cast<std::size_t>(index)].name);
  }

  // The atoms of one word of a trace or line: its structure table, then its letters in the written order.
  void append_word(const TermRec& t, const MatRec& mr, const Word& w, Flat& f, int& order) {
    const RepBasis* adj = nullptr;
    const RepBasis* start = nullptr;
    const RepBasis* end = nullptr;
    std::string kinds;
    std::vector<int> svars;
    for (std::size_t p = 0; p < w.leaves.size(); ++p) {
      const Leaf& leaf = t.leaves[static_cast<std::size_t>(w.leaves[p])];
      const bool is_end = mr.line && (p == 0 || p + 1 == w.leaves.size());
      if (leaf.dual) {
        if (is_end) fail(m_, leaf.at, "a line starts and ends with a fundamental or antifundamental letter");
        const RepBasis* r = t.occs[static_cast<std::size_t>(leaf.occ[0])].rep;
        if (adj && adj->group.name != r->group.name) fail(m_, leaf.at, "Dual is not of the gauge group of its matrices");
        if (!adj) adj = r;
        kinds += 'D';
        svars.push_back(leaf.occ[0]);
        continue;
      }
      const LetterRec& l = letters_by_index(leaf.letter);
      const RepBasis* r = l.reps[leaf.gauge_slot];
      if (is_end) {
        (p == 0 ? start : end) = r;
      } else {
        if (adj && adj->group.name != r->group.name) {
          fail(m_, leaf.at, "the letters of one trace or line belong to different gauge groups");
        }
        adj = r;
        kinds += 'A';
      }
      if (!is_end) svars.push_back(leaf.gauge_var);
    }
    if (mr.line) {
      if (!start || !end) fail(m_, mr.at, "a line starts and ends with a fundamental or antifundamental letter");
      if (start->group.name != end->group.name) fail(m_, mr.at, "the ends of a line belong to different gauge groups");
      const RepBasis* a = basis(start->group, RepKind::adjoint, mr.at);
      if (adj && adj != a) fail(m_, mr.at, "the matrices of a line are not of its gauge group");
      adj = a;
      svars.insert(svars.begin(), t.leaves[static_cast<std::size_t>(w.leaves.front())].gauge_var);
      svars.push_back(t.leaves[static_cast<std::size_t>(w.leaves.back())].gauge_var);
    }
    if (!adj) fail(m_, mr.at, "a trace needs a letter or Dual");
    Atom s;
    s.k = Atom::K::table;
    s.c = structure_table(mr.line, adj, kinds, start, end, mr.at);
    s.vars = svars;
    f.atoms.push_back(std::move(s));
    for (const int id : w.leaves) {
      const Leaf& leaf = t.leaves[static_cast<std::size_t>(id)];
      if (leaf.dual) continue;
      const LetterRec& l = letters_by_index(leaf.letter);
      Atom a;
      a.k = Atom::K::letter;
      a.first = l.first;
      a.dims = l.dims;
      std::size_t j = 0;
      for (std::size_t k = 0; k < l.reps.size(); ++k) {
        a.vars.push_back(k == leaf.gauge_slot ? leaf.gauge_var : leaf.occ[j++]);
      }
      a.order = order++;
      f.atoms.push_back(std::move(a));
    }
  }

  const Model& m_;
  const Params& params_;
  algebra::WeylAlgebra alg_;
  const std::vector<ExpandedOperator>* given_;
  int threads_ = 1;
  std::map<std::string, const RepBasis*> reps_;
  std::map<std::string, LetterRec> letters_;
  std::map<std::string, const Tensor*> tensors_;
  std::map<std::string, const Operator*> ops_;
  std::map<std::string, std::unique_ptr<OpResult>> op_cache_;
  std::map<std::string, std::shared_ptr<const CTab>> tensor_cache_, prim_cache_, metric_cache_, structure_cache_;
  std::map<const RepBasis*, bool> hermitian_cache_;
  std::set<std::string> in_progress_;
};

// ---------------------------------------------------------------------------------------------------------------------
// Binding and the component table
// ---------------------------------------------------------------------------------------------------------------------

Params bind_parameters(const Model& m, const Settings& settings, ExpandedModel& out) {
  for (const auto& [key, value] : settings.values) {
    const bool known = std::any_of(m.parameters.begin(), m.parameters.end(), [&](const Parameter& p) { return p.name == key; });
    if (!known) fail(m, Location{1, 1}, "the setting '" + key + "' names no parameter of the model");
  }
  Params params;
  for (const Parameter& p : m.parameters) {
    const auto given = std::find_if(settings.values.begin(), settings.values.end(),
                                    [&](const auto& kv) { return kv.first == p.name; });
    if (p.integer) {
      Rational v;
      if (given != settings.values.end()) {
        v = given->second;
      } else if (p.default_value) {
        v = *p.default_value;
      } else {
        fail(m, p.at, "the integer parameter '" + p.name + "' has no value: set it, as in " + p.name + "=2");
      }
      if (!v.is_integer()) fail(m, p.at, "the integer parameter '" + p.name + "' is set to " + v.str());
      params.bound[p.name] = v;
      out.bound.emplace_back(p.name, v);
    } else if (given != settings.values.end()) {
      params.bound[p.name] = given->second;
      out.bound.emplace_back(p.name, given->second);
    } else {
      params.symbolic[p.name] = static_cast<int>(out.symbolic.names.size());
      out.symbolic.names.push_back(p.name);
    }
  }
  return params;
}

void bind_groups(const Model& m, const Params& params, ExpandedModel& out) {
  for (const Group& g : m.groups) {
    group::GroupFactor f = g.factor;
    if (!g.argument_parameter.empty()) {
      const auto it = params.bound.find(g.argument_parameter);
      if (it == params.bound.end()) fail(m, g.at, "the argument '" + g.argument_parameter + "' has no value");
      const Rational& v = it->second;
      if (!v.is_integer() || v.sign() <= 0 || v > Rational(4096)) {
        fail(m, g.at, "the argument of group '" + f.name + "' must be a positive integer, not " + v.str());
      }
      f.n = std::stoi(v.numerator_str());
    }
    out.groups.push_back(f);
  }
}

void bind_reps(const Model& m, const Params& params, ExpandedModel& out) {
  for (const Rep& r : m.reps) {
    const auto g = std::find_if(out.groups.begin(), out.groups.end(),
                                [&](const group::GroupFactor& f) { return f.name == r.group; });
    if (g == out.groups.end()) fail(m, r.at, "unknown group '" + r.group + "'");
    Rational charge(0);
    if (r.kind == RepKind::charge) {
      if (!r.charge) fail(m, r.at, "a charge representation needs its charge");
      const ParamPoly q = eval(m, params, *r.charge);
      if (!q.is_constant() || !q.constant_term().is_real()) fail(m, r.at, "the charge must be a rational number");
      charge = q.constant_term().re();
    }
    try {
      out.reps.emplace_back(r.name, &tensor::rep_basis(*g, r.kind, charge));
    } catch (const std::invalid_argument& e) {
      fail(m, r.at, "representation '" + r.name + "' does not exist for " + group::display_name(*g) + ": " + e.what());
    }
  }
}

const RepBasis* rep_of(const Model& m, const ExpandedModel& out, const std::string& name, Location at) {
  for (const auto& [n, r] : out.reps) {
    if (n == name) return r;
  }
  fail(m, at, "unknown representation '" + name + "'");
}

void build_components(const Model& m, ExpandedModel& out) {
  std::vector<algebra::LetterInfo> infos;
  for (std::size_t i = 0; i < m.letters.size(); ++i) {
    const Letter& l = m.letters[i];
    algebra::LetterInfo info;
    info.name = l.name;
    info.fermion = l.fermion;
    info.complex = l.complex;
    info.dagger_sign = l.dagger_sign;
    info.conjugate = static_cast<int>(i);
    if (l.complex) {
      const auto c = std::find_if(m.letters.begin(), m.letters.end(), [&](const Letter& x) { return x.name == l.conjugate; });
      if (c == m.letters.end()) fail(m, l.at, "unknown conjugate letter '" + l.conjugate + "'");
      info.conjugate = static_cast<int>(c - m.letters.begin());
    }
    for (const std::string& rn : l.reps) {
      const RepBasis* r = rep_of(m, out, rn, l.at);
      if (r->dim < 1) {
        fail(m, l.at, "letter '" + l.name + "' has a slot of dimension 0: " + group::display_name(r->group) +
                          " is too small for representation '" + rn + "'");
      }
      info.dims.push_back(r->dim);
    }
    infos.push_back(std::move(info));
  }
  try {
    out.components = algebra::ComponentTable(std::move(infos));
  } catch (const std::invalid_argument& e) {
    fail(m, m.letters.empty() ? Location{1, 1} : m.letters.front().at, e.what());
  }
}

// [A_i, B_j} = c g^{ij} slot by slot (docs/MODEL_FORMAT.md §10.3).
void set_brackets(const Model& m, const Params& params, ExpandedModel& out) {
  algebra::ComponentTable& table = out.components;
  for (const Bracket& b : m.brackets) {
    const ParamPoly v = eval(m, params, b.value);
    if (!v.is_constant()) fail(m, b.at, "a bracket must be a number once the settings are applied");
    const QI c = v.constant_term();
    int la = -1, lb = -1;
    for (std::size_t i = 0; i < m.letters.size(); ++i) {
      if (m.letters[i].name == b.a) la = static_cast<int>(i);
      if (m.letters[i].name == b.b) lb = static_cast<int>(i);
    }
    if (la < 0 || lb < 0) fail(m, b.at, "unknown letter in a bracket");
    const Letter& A = m.letters[static_cast<std::size_t>(la)];
    const Letter& B = m.letters[static_cast<std::size_t>(lb)];
    if (A.reps.size() != B.reps.size()) fail(m, b.at, "the bracketed letters have different numbers of slots");
    // Per slot, the nonzero entries of each row of the inverse metric (or of delta, for conjugate representations).
    std::vector<std::vector<std::vector<std::pair<int, QI>>>> rows(A.reps.size());
    for (std::size_t s = 0; s < A.reps.size(); ++s) {
      const RepBasis* ra = rep_of(m, out, A.reps[s], b.at);
      const RepBasis* rb = rep_of(m, out, B.reps[s], b.at);
      if (ra->dim != rb->dim) {
        fail(m, b.at, "slot " + std::to_string(s + 1) + " of '" + A.name + "' and '" + B.name +
                          "' differ in dimension (" + std::to_string(ra->dim) + " and " + std::to_string(rb->dim) + ")");
      }
      DenseMatrix g;
      if (ra == rb) {
        g = ra->inverse_metric;
      } else if (conjugate_reps(ra, rb)) {
        g = DenseMatrix::identity(ra->dim);
      } else {
        fail(m, b.at, "slot " + std::to_string(s + 1) + " of '" + A.name + "' and '" + B.name + "' pairs " +
                          rep_text(ra) + " with " + rep_text(rb));
      }
      rows[s].resize(static_cast<std::size_t>(ra->dim));
      for (int i = 0; i < ra->dim; ++i) {
        for (int j = 0; j < ra->dim; ++j) {
          if (!g.at(i, j).is_zero()) rows[s][static_cast<std::size_t>(i)].emplace_back(j, g.at(i, j));
        }
      }
    }
    const algebra::LetterInfo& ia = table.letters()[static_cast<std::size_t>(la)];
    const algebra::LetterInfo& ib = table.letters()[static_cast<std::size_t>(lb)];
    const std::size_t ns = A.reps.size();
    std::vector<std::uint32_t> stride_b(ns, 1);
    for (std::size_t s = ns; s-- > 1;) stride_b[s - 1] = stride_b[s] * static_cast<std::uint32_t>(ib.dims[s]);
    for (std::uint32_t ca = 0; ca < ia.count; ++ca) {
      const std::vector<int> i = decode(ca, ia.dims);
      // Every product of one nonzero entry per slot.
      std::vector<std::size_t> pos(ns, 0);
      bool any = true;
      for (std::size_t s = 0; s < ns; ++s) any = any && !rows[s][static_cast<std::size_t>(i[s])].empty();
      if (!any) continue;
      while (true) {
        QI value = c;
        std::uint32_t cb = ib.first;
        for (std::size_t s = 0; s < ns; ++s) {
          const auto& [j, g] = rows[s][static_cast<std::size_t>(i[s])][pos[s]];
          value *= g;
          cb += static_cast<std::uint32_t>(j) * stride_b[s];
        }
        try {
          table.set_bracket(ia.first + ca, cb, value);
        } catch (const std::invalid_argument& e) {
          fail(m, b.at, std::string("the brackets contradict each other: ") + e.what());
        }
        std::size_t s = ns;
        while (s > 0) {
          if (++pos[s - 1] < rows[s - 1][static_cast<std::size_t>(i[s - 1])].size()) break;
          pos[s - 1] = 0;
          --s;
        }
        if (s == 0) break;
      }
    }
  }
}

void check_tensor_ranges(const Model& m, const ExpandedModel& out) {
  for (const Tensor& t : m.tensors) {
    for (const auto& [tuple, coef] : t.components) {
      (void)coef;
      if (tuple.size() != t.slots.size()) fail(m, t.at, "a component of tensor '" + t.name + "' has the wrong number of indices");
      for (std::size_t k = 0; k < tuple.size(); ++k) {
        const RepBasis* r = rep_of(m, out, t.slots[k].rep, t.at);
        if (tuple[k] < 1 || tuple[k] > r->dim) {
          fail(m, t.at, "component index " + std::to_string(tuple[k]) + " of tensor '" + t.name + "' exceeds the dimension " +
                            std::to_string(r->dim) + " of its slot " + std::to_string(k + 1));
        }
      }
    }
  }
}

}  // namespace

ExpandedModel expand(const Model& model, const Settings& settings, int threads, ExpandScope scope) {
  ExpandedModel out;
  const Params params = bind_parameters(model, settings, out);
  bind_groups(model, params, out);
  bind_reps(model, params, out);
  build_components(model, out);
  set_brackets(model, params, out);
  check_tensor_ranges(model, out);

  std::vector<std::unique_ptr<OpResult>> results;
  std::vector<ExpandedOperator> observables;
  {
    Expander ex(model, params, out.reps, out.components, nullptr, threads);
    if (scope == ExpandScope::all)
      for (const Operator& o : model.operators) ex.op_result(o.name, o.at);
    for (const Observable& o : model.observables) {
      if (scope == ExpandScope::setup) break;
      ExpandedOperator e;
      e.name = o.name;
      if (ex.word_observable(o, e.parity_rows)) {
        e.from_words = true;   // its words give its parity rows and its Hermiticity; no components (bosonic: even)
      } else {
        e.components = ex.expression(o.body, {}, true, nullptr);
        e.parity = !e.components.empty() && e.components.front().parity() == -1 ? Parity::odd : Parity::even;
      }
      e.hermiticity = Hermiticity::hermitian;   // every observable is Hermitian (model/check.h)
      observables.push_back(std::move(e));
    }
    for (const Operator& o : model.operators) {
      if (scope != ExpandScope::all) break;
      OpResult& r = ex.op_result(o.name, o.at);
      ExpandedOperator e;
      e.name = o.name;
      e.open_dims = r.dims;
      e.components = std::move(r.own);
      e.parity = o.parity;
      e.hermiticity = o.hermiticity;
      out.operators.push_back(std::move(e));
    }
  }
  out.observables = std::move(observables);
  return out;
}

algebra::Symbol expand_expression(const Model& model, const ExpandedModel& expanded, const Expression& expression,
                                  const std::vector<std::pair<std::string, int>>& bound_indices) {
  Params params;
  for (const auto& [name, value] : expanded.bound) params.bound[name] = value;
  for (std::size_t i = 0; i < expanded.symbolic.names.size(); ++i) params.symbolic[expanded.symbolic.names[i]] = static_cast<int>(i);
  Expander ex(model, params, expanded.reps, expanded.components, &expanded.operators, 1);
  return ex.bound_expression(expression, bound_indices);
}

}  // namespace mqm::model

namespace mqm::model {

std::vector<QI> tensor_components(const Model& model, const ExpandedModel& expanded, const std::string& name,
                                  std::vector<int>& dims) {
  Params params;
  for (const auto& [n, value] : expanded.bound) params.bound[n] = value;
  for (std::size_t i = 0; i < expanded.symbolic.names.size(); ++i) params.symbolic[expanded.symbolic.names[i]] = static_cast<int>(i);
  Expander ex(model, params, expanded.reps, expanded.components, &expanded.operators, 1);
  return ex.dense_tensor(name, dims);
}

}  // namespace mqm::model
