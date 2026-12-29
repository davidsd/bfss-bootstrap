// The plan (docs/DESIGN.md §3.4, §5.4, §6.3; docs/FILE_FORMATS.md §11.2): letters, factors, the state's subgroup and
// the symmetries of a run, as flat tables.
#include "plan/payload.h"
#include "plan/plan.h"

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <flint/fmpq.h>
#include <flint/fmpq_mat.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_factor.h>

#include "model/check.h"
#include "model/parse.h"

namespace mqm::plan {

using exact::QI;
using exact::Rational;

namespace {

using model::Coefficient;
using model::Model;
using model::ModelError;
using model::Symmetry;

[[noreturn]] void fail(const Model& model, const model::Location& at, const std::string& message) {
  throw ModelError(model.name + ".model", at, message);
}

// ---- coefficients ----------------------------------------------------------------------------------------------------

QI evaluate(const Model& model, const model::ExpandedModel& expanded, const Coefficient& c) {
  using Op = Coefficient::Op;
  switch (c.op) {
    case Op::number: return QI(c.number);
    case Op::imaginary_unit: return QI::i();
    case Op::parameter:
      for (const auto& [name, value] : expanded.bound)
        if (name == c.parameter) return QI(value);
      fail(model, c.at, "the plan needs the value of parameter " + c.parameter + ", which the settings do not give");
    case Op::add: return evaluate(model, expanded, c.args.at(0)) + evaluate(model, expanded, c.args.at(1));
    case Op::sub: return evaluate(model, expanded, c.args.at(0)) - evaluate(model, expanded, c.args.at(1));
    case Op::mul: return evaluate(model, expanded, c.args.at(0)) * evaluate(model, expanded, c.args.at(1));
    case Op::div: return evaluate(model, expanded, c.args.at(0)) / evaluate(model, expanded, c.args.at(1));
    case Op::pow: return evaluate(model, expanded, c.args.at(0)).pow(c.exponent);
    case Op::neg: return -evaluate(model, expanded, c.args.at(0));
  }
  throw std::logic_error("plan: unknown coefficient operator");
}

Rational real_value(const Model& model, const model::ExpandedModel& expanded, const Coefficient& c, const char* what) {
  const QI v = evaluate(model, expanded, c);
  if (!v.is_real()) fail(model, c.at, std::string(what) + " must be real");
  return v.re();
}

// ---- names -----------------------------------------------------------------------------------------------------------

constexpr std::array<const char*, 6> kGroupTypes = {"spin", "so", "su", "u", "sp", "u1"};
constexpr std::array<const char*, 3> kRoles = {"global", "gauge", "flavour"};
constexpr std::array<const char*, 9> kRepKinds = {"vector",      "spinor",          "spinor_plus",
                                                  "spinor_minus", "adjoint",         "fundamental",
                                                  "antifundamental", "charge",       "commutant"};
constexpr std::array<const char*, 6> kSymmetryKinds = {"fermion_parity", "grading", "gradings_solve",
                                                       "antiunitary",    "charge_conjugation", "u1"};

template <std::size_t N>
std::size_t name_index(const std::array<const char*, N>& names, const std::string& text, const char* what) {
  for (std::size_t i = 0; i < N; ++i)
    if (text == names[i]) return i;
  throw std::runtime_error(std::string("plan payload: unknown ") + what + " '" + text + "'");
}

const char* action_name(SectorAction a) {
  switch (a) {
    case SectorAction::scalar: return "scalar";
    case SectorAction::charge: return "charge";
    case SectorAction::other: return "other";
  }
  return "other";
}

std::string one_line(std::string text) {
  for (char& c : text)
    if (c == '\t' || c == '\n' || c == '\r') c = ' ';
  return text;
}

// ---- small exact linear algebra --------------------------------------------------------------------------------------

using Vec = std::vector<Rational>;
using Mat = std::vector<Vec>;   // rows

Mat zero_matrix(int rows, int cols) { return Mat(static_cast<std::size_t>(rows), Vec(static_cast<std::size_t>(cols))); }

// A basis of the null space {c : A c = 0} of a rows x cols matrix, by Gauss-Jordan elimination.
std::vector<Vec> null_space(Mat a, int cols) {
  const int rows = static_cast<int>(a.size());
  std::vector<int> pivot_column;
  int r = 0;
  for (int c = 0; c < cols && r < rows; ++c) {
    int p = r;
    while (p < rows && a[static_cast<std::size_t>(p)][static_cast<std::size_t>(c)].is_zero()) ++p;
    if (p == rows) continue;
    std::swap(a[static_cast<std::size_t>(p)], a[static_cast<std::size_t>(r)]);
    const Rational inv = Rational(1) / a[static_cast<std::size_t>(r)][static_cast<std::size_t>(c)];
    for (Rational& x : a[static_cast<std::size_t>(r)]) x *= inv;
    for (int q = 0; q < rows; ++q) {
      if (q == r || a[static_cast<std::size_t>(q)][static_cast<std::size_t>(c)].is_zero()) continue;
      const Rational f = a[static_cast<std::size_t>(q)][static_cast<std::size_t>(c)];
      for (int k = 0; k < cols; ++k)
        a[static_cast<std::size_t>(q)][static_cast<std::size_t>(k)] -= f * a[static_cast<std::size_t>(r)][static_cast<std::size_t>(k)];
    }
    pivot_column.push_back(c);
    ++r;
  }
  std::vector<char> is_pivot(static_cast<std::size_t>(cols), 0);
  for (const int c : pivot_column) is_pivot[static_cast<std::size_t>(c)] = 1;
  std::vector<Vec> basis;
  for (int free = 0; free < cols; ++free) {
    if (is_pivot[static_cast<std::size_t>(free)]) continue;
    Vec v(static_cast<std::size_t>(cols));
    v[static_cast<std::size_t>(free)] = Rational(1);
    for (std::size_t i = 0; i < pivot_column.size(); ++i)
      v[static_cast<std::size_t>(pivot_column[i])] = -a[i][static_cast<std::size_t>(free)];
    basis.push_back(std::move(v));
  }
  return basis;
}

// The rational roots of the characteristic polynomial of a square matrix, distinct and increasing, and whether all of
// its roots are rational.
bool rational_eigenvalues(const Mat& m, std::vector<Rational>& roots) {
  const int n = static_cast<int>(m.size());
  fmpq_mat_t a;
  fmpq_mat_init(a, n, n);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j) fmpq_set(fmpq_mat_entry(a, i, j), m[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)].get());
  fmpq_poly_t cp;
  fmpq_poly_init(cp);
  fmpq_mat_charpoly(cp, a);
  fmpz_poly_t num;
  fmpz_poly_init(num);
  fmpq_poly_get_numerator(num, cp);
  fmpz_poly_factor_t fac;
  fmpz_poly_factor_init(fac);
  fmpz_poly_factor(fac, num);
  bool all_rational = true;
  roots.clear();
  for (slong k = 0; k < fac->num; ++k) {
    if (fmpz_poly_degree(fac->p + k) != 1) {
      all_rational = false;
      continue;
    }
    Rational root;
    fmpz_t numerator;
    fmpz_init(numerator);
    fmpz_neg(numerator, fmpz_poly_get_coeff_ptr(fac->p + k, 0));
    fmpq_set_fmpz_frac(root.get(), numerator, fmpz_poly_get_coeff_ptr(fac->p + k, 1));
    fmpz_clear(numerator);
    roots.push_back(std::move(root));
  }
  fmpz_poly_factor_clear(fac);
  fmpz_poly_clear(num);
  fmpq_poly_clear(cp);
  fmpq_mat_clear(a);
  std::sort(roots.begin(), roots.end());
  roots.erase(std::unique(roots.begin(), roots.end()), roots.end());
  return all_rational;
}

// ---- the state's subgroup --------------------------------------------------------------------------------------------

struct FixedTensor {
  std::string name;
  std::vector<std::pair<std::vector<int>, Rational>> entries;   // nonzero components, 0-based indices
  int rank = 0;
};

std::string trim(const std::string& s) {
  const std::size_t a = s.find_first_not_of(" \t");
  if (a == std::string::npos) return std::string();
  return s.substr(a, s.find_last_not_of(" \t") - a + 1);
}

// The tensor names of `subgroup NAME = stabilizer(T1, T2, ...)`; throws when the clause does not have that form.
std::vector<std::string> stabilizer_names(const Model& model, const model::State& state, const std::string& rest) {
  const std::size_t eq = rest.find('=');
  const std::size_t open = rest.find("stabilizer(");
  const std::size_t close = rest.rfind(')');
  if (eq == std::string::npos || open == std::string::npos || open < eq || close == std::string::npos || close < open)
    fail(model, state.at, "the subgroup clause '" + rest + "' is not NAME = stabilizer(tensor, ...)");
  std::vector<std::string> names;
  std::string inside = rest.substr(open + 11, close - open - 11);
  std::size_t begin = 0;
  while (true) {
    const std::size_t comma = inside.find(',', begin);
    const std::string name = trim(inside.substr(begin, comma == std::string::npos ? std::string::npos : comma - begin));
    if (name.empty()) fail(model, state.at, "the subgroup clause '" + rest + "' names an empty tensor");
    names.push_back(name);
    if (comma == std::string::npos) break;
    begin = comma + 1;
  }
  return names;
}

// The symmetric matrix whose eigenspaces the stabilizer of the tensor preserves: n n^T for a vector, the tensor itself for
// a symmetric matrix, and the Gram matrix sum_r T[i, r] T[j, r] otherwise.
Mat splitting_matrix(const FixedTensor& t, int d) {
  Mat m = zero_matrix(d, d);
  const auto at = [&](int i, int j) -> Rational& { return m[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)]; };
  if (t.rank == 2) {
    Mat plain = zero_matrix(d, d);
    for (const auto& [idx, v] : t.entries) plain[static_cast<std::size_t>(idx[0])][static_cast<std::size_t>(idx[1])] = v;
    bool symmetric = true;
    for (int i = 0; i < d && symmetric; ++i)
      for (int j = 0; j < d; ++j)
        if (!(plain[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] == plain[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)])) {
          symmetric = false;
          break;
        }
    if (symmetric) return plain;
  }
  // Gram matrix over the other indices: group the components by their tail.
  std::map<std::vector<int>, std::vector<std::pair<int, const Rational*>>> by_tail;
  for (const auto& [idx, v] : t.entries) by_tail[std::vector<int>(idx.begin() + 1, idx.end())].emplace_back(idx[0], &v);
  for (const auto& [tail, column] : by_tail)
    for (const auto& [i, vi] : column)
      for (const auto& [j, vj] : column) at(i, j) += (*vi) * (*vj);
  return m;
}

// Applies the rotation u w^T - w u^T to the tensor in every slot and reports whether the result is zero.
bool invariant_under_rotation(const FixedTensor& t, const Vec& u, const Vec& w, int d) {
  const auto a = [&](int i, int j) { return u[static_cast<std::size_t>(i)] * w[static_cast<std::size_t>(j)] - w[static_cast<std::size_t>(i)] * u[static_cast<std::size_t>(j)]; };
  std::map<std::vector<int>, Rational> image;
  for (const auto& [idx, v] : t.entries) {
    for (std::size_t s = 0; s < idx.size(); ++s) {
      for (int i = 0; i < d; ++i) {
        const Rational aij = a(i, idx[s]);
        if (aij.is_zero()) continue;
        std::vector<int> moved = idx;
        moved[s] = i;
        image[moved] += aij * v;
      }
    }
  }
  for (const auto& [idx, v] : image)
    if (!v.is_zero()) return false;
  return true;
}

std::vector<group::Restriction> restrictions_of(const Model& model, const model::ExpandedModel& expanded,
                                                const model::State& state) {
  const std::string* rest = nullptr;
  for (const auto& [key, text] : state.clauses)
    if (key == "subgroup") rest = &text;
  if (rest == nullptr) return {};
  const std::vector<std::string> names = stabilizer_names(model, state, *rest);

  std::map<std::size_t, std::vector<FixedTensor>> by_factor;   // the global factor whose vector the slots carry
  for (const std::string& name : names) {
    const model::Tensor* tensor = nullptr;
    for (const model::Tensor& t : model.tensors)
      if (t.name == name) tensor = &t;
    if (tensor == nullptr) fail(model, state.at, "the subgroup names '" + name + "', which is no declared tensor");
    if (tensor->closed_form) fail(model, tensor->at, "the plan reads explicit components of a subgroup tensor; '" + name + "' is in closed form");
    std::size_t factor = model.groups.size();
    for (const model::IndexSlot& slot : tensor->slots) {
      const model::Rep* rep = nullptr;
      for (const model::Rep& r : model.reps)
        if (r.name == slot.rep) rep = &r;
      std::size_t g = model.groups.size();
      if (rep != nullptr)
        for (std::size_t k = 0; k < model.groups.size(); ++k)
          if (model.groups[k].factor.name == rep->group) g = k;
      const bool orthogonal = g < model.groups.size() && (expanded.groups[g].type == group::GroupType::spin ||
                                                           expanded.groups[g].type == group::GroupType::so) &&
                              expanded.groups[g].role == group::Role::global;
      if (rep == nullptr || rep->kind != group::RepKind::vector || !orthogonal || (factor != model.groups.size() && factor != g))
        fail(model, tensor->at, "a subgroup tensor must have only vector slots of one global orthogonal factor; '" + name + "' has not");
      factor = g;
    }
    if (tensor->slots.empty()) fail(model, tensor->at, "the subgroup tensor '" + name + "' has no index");
    FixedTensor t;
    t.name = name;
    t.rank = static_cast<int>(tensor->slots.size());
    for (const auto& [index, value] : tensor->components) {
      const QI v = evaluate(model, expanded, value);
      if (!v.is_real()) fail(model, tensor->at, "the components of '" + name + "' must be real");
      if (v.is_zero()) continue;
      std::vector<int> zero_based;
      for (const int k : index) zero_based.push_back(k - 1);
      t.entries.emplace_back(std::move(zero_based), v.re());
    }
    by_factor[factor].push_back(std::move(t));
  }

  std::vector<group::Restriction> out;
  for (auto& [factor, tensors] : by_factor) {
    const int d = expanded.groups[factor].n;
    std::vector<Mat> parts;   // each part: its basis vectors as rows
    {
      Mat all = zero_matrix(d, d);
      for (int i = 0; i < d; ++i) all[static_cast<std::size_t>(i)][static_cast<std::size_t>(i)] = Rational(1);
      parts.push_back(std::move(all));
    }
    for (const FixedTensor& t : tensors) {
      const Mat m = splitting_matrix(t, d);
      std::vector<Rational> roots;
      if (!rational_eigenvalues(m, roots)) fail(model, state.at, "the eigenvalues of '" + t.name + "' are not rational");
      std::vector<Mat> refined;
      for (const Mat& part : parts) {
        const int k = static_cast<int>(part.size());
        int total = 0;
        for (const Rational& lambda : roots) {
          // The vectors sum_c coefficient_c part[c] with (M - lambda) v = 0: the null space of (M - lambda) B.
          Mat system = zero_matrix(d, k);
          for (int row = 0; row < d; ++row)
            for (int c = 0; c < k; ++c) {
              Rational s;
              for (int col = 0; col < d; ++col) {
                Rational entry = m[static_cast<std::size_t>(row)][static_cast<std::size_t>(col)];
                if (row == col) entry -= lambda;
                s += entry * part[static_cast<std::size_t>(c)][static_cast<std::size_t>(col)];
              }
              system[static_cast<std::size_t>(row)][static_cast<std::size_t>(c)] = s;
            }
          const std::vector<Vec> coefficients = null_space(std::move(system), k);
          if (coefficients.empty()) continue;
          Mat block;
          for (const Vec& cv : coefficients) {
            Vec v(static_cast<std::size_t>(d));
            for (int c = 0; c < k; ++c)
              for (int col = 0; col < d; ++col)
                v[static_cast<std::size_t>(col)] += cv[static_cast<std::size_t>(c)] * part[static_cast<std::size_t>(c)][static_cast<std::size_t>(col)];
            block.push_back(std::move(v));
          }
          total += static_cast<int>(block.size());
          refined.push_back(std::move(block));
        }
        if (total != k)
          fail(model, state.at, "the fixed tensors of the subgroup do not split the vector orthogonally into common eigenspaces ('" + t.name + "')");
      }
      parts = std::move(refined);
    }
    // Every fixed tensor must be invariant under the rotations of each block.
    for (const Mat& part : parts)
      for (std::size_t a = 0; a < part.size(); ++a)
        for (std::size_t b = a + 1; b < part.size(); ++b)
          for (const FixedTensor& t : tensors)
            if (!invariant_under_rotation(t, part[a], part[b], d))
              fail(model, state.at, "the tensor '" + t.name + "' is not invariant under the rotations of a block of the subgroup");
    group::Restriction r;
    r.factor = static_cast<int>(factor);
    // blocks by dimension (stable: equal dimensions keep the order of the eigenspaces), each with its basis rows
    std::stable_sort(parts.begin(), parts.end(), [](const Mat& a, const Mat& b) { return a.size() < b.size(); });
    for (const Mat& part : parts) {
      r.blocks.push_back(static_cast<int>(part.size()));
      r.bases.push_back(part);
    }
    int odd = 0;
    for (const int b : r.blocks) odd += b % 2;
    if (odd > 1) fail(model, state.at, "the subgroup has more than one odd block, so it does not keep the rank");
    if (r.blocks.size() > 1) out.push_back(std::move(r));
  }
  return out;
}

// ---- symmetries ------------------------------------------------------------------------------------------------------

const Symmetry::Action* action_of(const Symmetry& s, const std::string& letter) {
  for (const Symmetry::Action& a : s.actions)
    if (a.letter == letter) return &a;
  return nullptr;
}

// The state's clause of a keyword, or nullptr.
const std::string* clause_of(const model::State& state, const std::string& key) {
  for (const auto& [k, text] : state.clauses)
    if (k == key) return &text;
  return nullptr;
}

// Whether the state's gauge representation is real (a singlet, an adjoint, a spin j, or an irrep (p, q) with p = q), so
// that charge conjugation and the antiunitaries can map the state to itself.
bool gauge_clause_real(const model::State& state) {
  const std::string* g = clause_of(state, "gauge");
  if (g == nullptr) return true;
  const std::string text = trim(*g);
  if (text == "singlet" || text == "adjoint" || text.rfind("spin", 0) == 0) return true;
  if (text.rfind("irrep", 0) == 0) {
    const std::size_t open = text.find('(');
    const std::size_t comma = text.find(',');
    const std::size_t close = text.find(')');
    if (open == std::string::npos || comma == std::string::npos || close == std::string::npos || !(open < comma && comma < close))
      return false;
    return trim(text.substr(open + 1, comma - open - 1)) == trim(text.substr(comma + 1, close - comma - 1));
  }
  return false;
}

// The name of the U(1) charge a state clause `charge NAME = value` fixes, or empty.
bool state_fixes_charge(const model::State& state, const std::string& name) {
  for (const auto& [key, text] : state.clauses) {
    if (key != "charge") continue;
    const std::size_t eq = text.find('=');
    if (eq != std::string::npos && trim(text.substr(0, eq)) == name) return true;
  }
  return false;
}

bool uses_tensor_map(const Symmetry& s) {
  for (const Symmetry::Action& a : s.actions)
    for (const Symmetry::SlotMap& m : a.maps)
      if (m.map != "identity" && m.map != "delta" && m.map != "transpose") return true;
  return false;
}

struct SymmetryContext {
  const Model& model;
  const model::ExpandedModel& expanded;
  const model::State& state;
  const std::vector<PlanLetter>& letters;
  const std::vector<group::Restriction>& restrictions;
  const std::vector<model::ObservableParities>* observables;  // the check step's, or null: from `expanded`
};

// Whether every slot map of `s` by a fixed tensor on the vector of a restricted factor keeps each block of the state's
// restriction: the blocks are mutually orthogonal and span the vector, so T keeps them when <u, T v> = 0 for basis
// vectors v, u of distinct blocks. (A map on a spinor follows its vector map, which step 1 certified with it.)
bool maps_keep_blocks(const SymmetryContext& ctx, const Symmetry& s) {
  for (const Symmetry::Action& a : s.actions)
    for (const Symmetry::SlotMap& m : a.maps) {
      if (m.map == "identity" || m.map == "delta" || m.map == "transpose") continue;
      const model::Rep* rep = nullptr;
      for (const model::Rep& r : ctx.model.reps)
        if (r.name == m.rep) rep = &r;
      if (rep == nullptr || rep->kind != group::RepKind::vector) continue;
      const group::Restriction* res = nullptr;
      for (const group::Restriction& r : ctx.restrictions)
        if (ctx.expanded.groups[static_cast<std::size_t>(r.factor)].name == rep->group) res = &r;
      if (res == nullptr) continue;
      std::vector<int> dims;
      const std::vector<QI> T = model::tensor_components(ctx.model, ctx.expanded, m.map, dims);
      if (dims.size() != 2 || dims[0] != dims[1]) return false;
      const std::size_t d = static_cast<std::size_t>(dims[0]);
      for (std::size_t b = 0; b < res->bases.size(); ++b)
        for (const auto& v : res->bases[b]) {
          std::vector<QI> tv(d);
          for (std::size_t i = 0; i < d; ++i)
            for (std::size_t j = 0; j < d && j < v.size(); ++j) tv[i] += T[i * d + j] * QI(v[j]);
          for (std::size_t c = 0; c < res->bases.size(); ++c) {
            if (c == b) continue;
            for (const auto& u : res->bases[c]) {
              QI dot;
              for (std::size_t i = 0; i < d && i < u.size(); ++i) dot += QI(u[i]) * tv[i];
              if (!dot.is_zero()) return false;
            }
          }
        }
    }
  return true;
}

// Fills action, factors, reverses_fermions and charges of an antiunitary or a charge conjugation.
void classify_antiunitary(const SymmetryContext& ctx, const Symmetry& s, PlanSymmetry& out) {
  out.action = SectorAction::other;
  bool complex_letter = false;
  for (const PlanLetter& l : ctx.letters) complex_letter = complex_letter || l.conjugate >= 0;
  if (complex_letter || uses_tensor_map(s)) return;
  for (const Symmetry::Action& a : s.actions)
    for (const Symmetry::SlotMap& m : a.maps)
      if (m.map == "transpose") return;
  std::vector<QI> factor;
  for (const PlanLetter& l : ctx.letters) {
    QI c(1);
    if (const Symmetry::Action* a = action_of(s, l.name)) c = evaluate(ctx.model, ctx.expanded, a->coefficient);
    factor.push_back(c * QI(l.dagger_sign));
  }
  out.action = SectorAction::scalar;
  out.factor = std::move(factor);
  out.reverses_fermions = true;
}

// Charge conjugation acts on the invariants of a sector as a number when every letter that carries a gauge
// representation is the adjoint of an SU(2) factor and is transposed, because the transpose of the SU(2) adjoint is minus
// a gauge rotation (X^T = -sigma_2 X sigma_2): each transposed letter then contributes minus its coefficient. When no
// letter is transposed the map is the identity on the gauge side and each letter contributes its coefficient. Anything
// else (SU(N) with N >= 3, fundamentals, a map by a tensor) is not a number.
void classify_conjugation(const SymmetryContext& ctx, const Symmetry& s, PlanSymmetry& out) {
  out.action = SectorAction::other;
  if (uses_tensor_map(s)) return;
  std::vector<QI> coefficient;
  std::vector<char> transposed, gauge;
  bool any_gauge_transposed = false, any_gauge_plain = false;
  std::set<int> twist;
  for (const PlanLetter& l : ctx.letters) {
    QI c(1);
    bool t = false;
    if (const Symmetry::Action* a = action_of(s, l.name)) {
      c = evaluate(ctx.model, ctx.expanded, a->coefficient);
      for (const Symmetry::SlotMap& m : a->maps) t = t || m.map == "transpose";
    }
    bool has_gauge = false, su_adjoint = true;
    for (const group::LetterRep::Part& part : l.rep.parts) {
      const group::GroupFactor& f = ctx.expanded.groups[static_cast<std::size_t>(part.factor)];
      if (f.role != group::Role::gauge) continue;
      has_gauge = true;
      if (!(f.type == group::GroupType::su && part.kind == group::RepKind::adjoint)) su_adjoint = false;
      else if (t && f.n >= 3) twist.insert(part.factor);
    }
    if (t && !(has_gauge && su_adjoint)) return;   // a transpose on something other than SU(n) adjoints
    if (has_gauge) {
      if (t) any_gauge_transposed = true; else any_gauge_plain = true;
    }
    coefficient.push_back(c);
    transposed.push_back(t ? 1 : 0);
    gauge.push_back(has_gauge ? 1 : 0);
  }
  if (any_gauge_transposed && any_gauge_plain) return;   // a rotation of some letters only
  // L -> c L^T = (-c) theta(L) with theta(M) = -M^T: the letter's scalar next to theta is -c where it is transposed
  std::vector<QI> factor;
  for (std::size_t i = 0; i < ctx.letters.size(); ++i) factor.push_back(transposed[i] ? -coefficient[i] : coefficient[i]);
  out.factor = std::move(factor);
  out.reverses_fermions = false;
  if (twist.empty()) {
    // theta is inner on SU(2) (conjugation by i sigma_2), so it fixes every invariant: C is the scalar prod factor^n
    out.action = SectorAction::scalar;
    return;
  }
  // theta is outer on SU(n >= 3): C maps the invariants of a sector to themselves, not by a scalar (its trace there is
  // the twisted character, group::SectorSpaces::twisted_invariants)
  out.twist.assign(twist.begin(), twist.end());
}

// Whether the model's observables are invariant (sign +1 on every monomial) under a sign grading; the name of the first
// observable that is not, else empty.
std::string odd_observable(const SymmetryContext& ctx, const std::vector<int>& sign) {
  if (ctx.observables) {  // the check step's parity patterns: a row is odd when it holds an odd number of -1 letters
    for (const model::ObservableParities& o : *ctx.observables)
      for (const std::vector<int>& row : o.rows) {
        int s = 1;
        for (std::size_t l = 0; l < row.size(); ++l)
          if (row[l]) s *= sign[l];
        if (s != 1) return o.name;
      }
    return std::string();
  }
  for (std::size_t o = 0; o < ctx.expanded.observables.size(); ++o) {
    for (const std::vector<int>& row : ctx.expanded.observables[o].parity_rows) {   // an observable from its words
      int s = 1;
      for (std::size_t l = 0; l < row.size(); ++l)
        if (row[l]) s *= sign[l];
      if (s != 1) return ctx.expanded.observables[o].name;
    }
    for (const algebra::Symbol& symbol : ctx.expanded.observables[o].components) {
      for (const auto& [monomial, coefficient] : symbol.terms()) {
        (void)coefficient;
        int s = 1;
        for (const auto& [component, exponent] : monomial.bosons)
          if (exponent % 2 == 1) s *= sign[static_cast<std::size_t>(ctx.expanded.components.letter_of(component))];
        for (const std::uint32_t component : monomial.fermions)
          s *= sign[static_cast<std::size_t>(ctx.expanded.components.letter_of(component))];
        if (s != 1) return ctx.expanded.observables[o].name;
      }
    }
  }
  return std::string();
}

void decide(const SymmetryContext& ctx, SymmetryMode mode, bool old_marked, const Symmetry& s, PlanSymmetry& out) {
  if (mode == SymmetryMode::old) {
    out.applied = old_marked;
    out.reason = old_marked ? "applied: marked old, which the old engine applied"
                            : "not applied: --symmetries old applies only the symmetries marked old";
    return;
  }
  switch (s.kind) {
    case Symmetry::Kind::fermion_parity:
      out.applied = true;
      out.reason = "applied: the centre element, always";
      return;
    case Symmetry::Kind::grading:
    case Symmetry::Kind::gradings_solve: {
      std::vector<int> sign(ctx.letters.size(), 1);
      for (std::size_t l = 0; l < ctx.letters.size(); ++l) sign[l] = static_cast<int>(out.factor[l].re().sign());
      const std::string odd = odd_observable(ctx, sign);
      out.applied = odd.empty();
      out.reason = odd.empty() ? "applied: certified by step 1, and the state and every observable of the model are invariant"
                               : "not applied: the observable " + odd + " is odd under it";
      return;
    }
    case Symmetry::Kind::u1: {
      const bool fixed = state_fixes_charge(ctx.state, s.name);
      out.applied = fixed;
      out.reason = fixed ? "applied: the state has a definite charge, so moments of nonzero charge vanish"
                         : "not applied: the state declares no value of this charge";
      return;
    }
    case Symmetry::Kind::antiunitary:
    case Symmetry::Kind::charge_conjugation: {
      if (!gauge_clause_real(ctx.state)) {
        out.applied = false;
        out.reason = "not applied: the state's gauge representation is not real, so the state may not be invariant";
      } else if (clause_of(ctx.state, "subgroup") != nullptr && uses_tensor_map(s) && !maps_keep_blocks(ctx, s)) {
        out.applied = false;
        out.reason = "not applied: a slot map by a fixed tensor that mixes the blocks of the state's subgroup";
      } else if (s.kind == Symmetry::Kind::antiunitary && out.action == SectorAction::other &&
                 std::any_of(ctx.letters.begin(), ctx.letters.end(), [](const PlanLetter& l) { return l.conjugate >= 0; })) {
        // J = K o dagger maps a sector of complex letters to its conjugate sector (or acts by no scalar): the keys and
        // rows do not pair sectors yet (HANDOVER, D10 open items), so no step could use it
        out.applied = false;
        out.reason = "not applied: it pairs each sector with its conjugate (or acts by no scalar); no step reduces by that yet";
      } else {
        out.applied = true;
        out.reason = "applied: certified by step 1; it fixes every charge, and the state's gauge representation is real";
      }
      return;
    }
  }
}

PlanSymmetry sign_symmetry(const SymmetryContext& ctx, SymmetryMode mode, const Symmetry& s, bool old_marked,
                           const std::string& name, const std::vector<int>& sign) {
  PlanSymmetry p;
  p.name = name;
  p.kind = s.kind == Symmetry::Kind::gradings_solve ? Symmetry::Kind::grading : s.kind;
  p.action = SectorAction::scalar;
  for (const int v : sign) p.factor.emplace_back(v);
  decide(ctx, mode, old_marked, s, p);
  return p;
}

}  // namespace

QI Plan::scalar(const PlanSymmetry& s, const std::vector<int>& counts) const {
  if (s.action != SectorAction::scalar) throw std::logic_error("plan: scalar() of a symmetry whose action is not a scalar");
  if (counts.size() != letters.size() || s.factor.size() != letters.size())
    throw std::invalid_argument("plan: scalar() needs one count and one factor per letter");
  QI value(1);
  long fermions = 0;
  for (std::size_t l = 0; l < letters.size(); ++l) {
    if (counts[l] > 0) value *= s.factor[l].pow(counts[l]);
    if (letters[l].fermion) fermions += counts[l];
  }
  if (s.reverses_fermions && (fermions * (fermions - 1) / 2) % 2 == 1) value = -value;
  return value;
}

Plan make_plan(const model::Model& model, const model::ExpandedModel& expanded, const PlanOptions& options) {
  if (options.level < 1) fail(model, model::Location{}, "the level must be at least 1");
  const model::State* state = nullptr;
  if (options.state.empty()) {
    if (model.states.empty()) fail(model, model::Location{}, "the model declares no state");
    state = &model.states.front();
  } else {
    for (const model::State& st : model.states)
      if (st.name == options.state) state = &st;
    if (state == nullptr) fail(model, model::Location{}, "the model has no state named " + options.state);
  }

  Plan plan;
  plan.model_name = model.name;
  plan.state = state->name;
  plan.level = options.level;
  plan.mode = options.mode;
  plan.factors = expanded.groups;
  plan.max_key_weight = Rational(2L * options.level);

  // Letters, with their representations on the factors.
  for (const model::Letter& l : model.letters) {
    PlanLetter p;
    p.name = l.name;
    p.fermion = l.fermion;
    p.weight = l.weight;
    p.dagger_sign = l.dagger_sign;
    p.conjugate = -1;
    if (l.complex)
      for (std::size_t k = 0; k < model.letters.size(); ++k)
        if (model.letters[k].name == l.conjugate) p.conjugate = static_cast<int>(k);
    p.rep.fermion = l.fermion;
    for (const std::string& rep_name : l.reps) {
      const model::Rep* rep = nullptr;
      for (const model::Rep& r : model.reps)
        if (r.name == rep_name) rep = &r;
      if (rep == nullptr) fail(model, l.at, "letter " + l.name + " names the unknown representation " + rep_name);
      int factor = -1;
      for (std::size_t k = 0; k < model.groups.size(); ++k)
        if (model.groups[k].factor.name == rep->group) factor = static_cast<int>(k);
      if (factor < 0) fail(model, rep->at, "representation " + rep->name + " names the unknown group " + rep->group);
      for (const group::LetterRep::Part& part : p.rep.parts)
        if (part.factor == factor) fail(model, l.at, "letter " + l.name + " has two slots of one group factor");
      group::LetterRep::Part part;
      part.factor = factor;
      part.kind = rep->kind;
      if (rep->charge) part.charge = real_value(model, expanded, *rep->charge, "a charge");
      p.rep.parts.push_back(std::move(part));
    }
    plan.letters.push_back(std::move(p));
  }

  plan.restrictions = restrictions_of(model, expanded, *state);

  // Symmetries: fermion parity first, then the declared ones in file order (a declared fermion parity is the first one).
  const SymmetryContext ctx{model, expanded, *state, plan.letters, plan.restrictions, options.observables};
  {
    PlanSymmetry p;
    p.name = "fermion_parity";
    p.kind = Symmetry::Kind::fermion_parity;
    p.action = SectorAction::scalar;
    for (const PlanLetter& l : plan.letters) p.factor.emplace_back(l.fermion ? -1 : 1);
    p.applied = true;
    p.reason = "applied: the centre element, always";
    plan.symmetries.push_back(std::move(p));
  }
  for (const Symmetry& s : model.symmetries) {
    switch (s.kind) {
      case Symmetry::Kind::fermion_parity: break;
      case Symmetry::Kind::grading: {
        std::vector<int> sign(plan.letters.size(), 1);
        for (const auto& [letter, v] : s.signs)
          for (std::size_t l = 0; l < plan.letters.size(); ++l)
            if (plan.letters[l].name == letter) sign[l] = v;
        plan.symmetries.push_back(sign_symmetry(ctx, options.mode, s, s.old, s.name, sign));
        break;
      }
      case Symmetry::Kind::gradings_solve: {
        const std::vector<std::vector<int>> generators =
            options.gradings ? *options.gradings : model::sign_gradings(model, expanded);
        for (std::size_t k = 0; k < generators.size(); ++k)
          plan.symmetries.push_back(sign_symmetry(ctx, options.mode, s, s.old, "gradings#" + std::to_string(k + 1), generators[k]));
        break;
      }
      case Symmetry::Kind::u1: {
        PlanSymmetry p;
        p.name = s.name;
        p.kind = s.kind;
        p.action = SectorAction::charge;
        p.charge.assign(plan.letters.size(), Rational(0));
        for (const auto& [letter, q] : s.charges)
          for (std::size_t l = 0; l < plan.letters.size(); ++l)
            if (plan.letters[l].name == letter) p.charge[l] = q;
        decide(ctx, options.mode, s.old, s, p);
        plan.symmetries.push_back(std::move(p));
        break;
      }
      case Symmetry::Kind::antiunitary:
      case Symmetry::Kind::charge_conjugation: {
        PlanSymmetry p;
        p.name = s.name;
        p.kind = s.kind;
        if (s.kind == Symmetry::Kind::antiunitary) classify_antiunitary(ctx, s, p);
        else classify_conjugation(ctx, s, p);
        decide(ctx, options.mode, s.old, s, p);
        plan.symmetries.push_back(std::move(p));
        break;
      }
    }
  }
  for (PlanSymmetry& p : plan.symmetries) p.reason = one_line(p.reason);
  return plan;
}

// ---- the payload -----------------------------------------------------------------------------------------------------

namespace {

std::string join(const std::vector<std::string>& items, char separator) {
  std::string s;
  for (std::size_t i = 0; i < items.size(); ++i) {
    if (i > 0) s += separator;
    s += items[i];
  }
  return s;
}

std::vector<std::string> split(const std::string& text, char separator) {
  std::vector<std::string> out;
  std::size_t begin = 0;
  while (true) {
    const std::size_t end = text.find(separator, begin);
    if (end == std::string::npos) {
      out.push_back(text.substr(begin));
      return out;
    }
    out.push_back(text.substr(begin, end - begin));
    begin = end + 1;
  }
}

[[noreturn]] void bad(const std::string& message) { throw std::runtime_error("plan payload: " + message); }

int to_int(const std::string& text) {
  char* end = nullptr;
  const long v = std::strtol(text.c_str(), &end, 10);
  if (text.empty() || end != text.c_str() + text.size()) bad("'" + text + "' is not an integer");
  return static_cast<int>(v);
}

bool to_flag(const std::string& text) {
  if (text == "0") return false;
  if (text == "1") return true;
  bad("'" + text + "' is not 0 or 1");
}

Rational to_rational(const std::string& text) {
  try {
    return Rational::parse(text);
  } catch (const std::invalid_argument&) {
    bad("'" + text + "' is not a rational");
  }
}

// The inverse of QI::str(): "0", "a", "i", "-i", "bi", "a+bi", "a-bi".
QI to_qi(const std::string& text) {
  if (text.empty()) bad("an empty exact value");
  if (text.back() != 'i') return QI(to_rational(text));
  const std::string body = text.substr(0, text.size() - 1);
  std::size_t split_at = std::string::npos;
  for (std::size_t k = body.size(); k-- > 1;)
    if (body[k] == '+' || body[k] == '-') {
      split_at = k;
      break;
    }
  const auto imaginary = [&](const std::string& s) {
    if (s.empty() || s == "+") return Rational(1);
    if (s == "-") return Rational(-1);
    return to_rational(s[0] == '+' ? s.substr(1) : s);
  };
  if (split_at == std::string::npos) return QI(Rational(0), imaginary(body));
  return QI(to_rational(body.substr(0, split_at)), imaginary(body.substr(split_at)));
}

struct Table {
  std::vector<std::string> header;
  std::vector<std::vector<std::string>> rows;
};

Table parse_table(const std::string& name, const std::string& content, const std::vector<std::string>& header) {
  if (content.empty() || content.back() != '\n') bad("section " + name + " does not end with a line feed");
  std::vector<std::string> lines = split(content.substr(0, content.size() - 1), '\n');
  Table t;
  t.header = split(lines.front(), '\t');
  if (t.header != header) bad("section " + name + " has an unexpected header");
  for (std::size_t i = 1; i < lines.size(); ++i) {
    std::vector<std::string> fields = split(lines[i], '\t');
    if (fields.size() != header.size()) bad("a row of section " + name + " has " + std::to_string(fields.size()) + " fields");
    t.rows.push_back(std::move(fields));
  }
  return t;
}

std::string table_text(const std::vector<std::string>& header, const std::vector<std::vector<std::string>>& rows) {
  std::string s = join(header, '\t') + "\n";
  for (const auto& row : rows) s += join(row, '\t') + "\n";
  return s;
}

std::string or_dash(const std::string& s) { return s.empty() ? "-" : s; }

}  // namespace

std::vector<std::byte> encode(const Plan& plan) {
  std::vector<std::byte> out;

  put_section(out, "run",
              table_text({"key", "value"}, {{"model", plan.model_name},
                                            {"state", plan.state},
                                            {"level", std::to_string(plan.level)},
                                            {"symmetries", plan.mode == SymmetryMode::old ? "old" : "all"},
                                            {"max_key_weight", plan.max_key_weight.str()}}));

  std::vector<std::vector<std::string>> rows;
  for (std::size_t i = 0; i < plan.factors.size(); ++i) {
    const group::GroupFactor& f = plan.factors[i];
    rows.push_back({std::to_string(i), f.name, kGroupTypes[static_cast<std::size_t>(f.type)], std::to_string(f.n),
                    kRoles[static_cast<std::size_t>(f.role)]});
  }
  put_section(out, "factors", table_text({"index", "name", "type", "n", "role"}, rows));

  rows.clear();
  for (const group::Restriction& r : plan.restrictions) {
    std::vector<std::string> blocks, bases;
    for (const int b : r.blocks) blocks.push_back(std::to_string(b));
    // per block its basis rows: components joined by `,`, rows by `;`, blocks by `|`
    for (const auto& basis : r.bases) {
      std::vector<std::string> rows_text;
      for (const auto& v : basis) {
        std::vector<std::string> comps;
        for (const Rational& x : v) comps.push_back(x.str());
        rows_text.push_back(join(comps, ','));
      }
      bases.push_back(join(rows_text, ';'));
    }
    rows.push_back({std::to_string(r.factor), join(blocks, ','), or_dash(join(bases, '|'))});
  }
  put_section(out, "restrictions", table_text({"factor", "blocks", "bases"}, rows));

  rows.clear();
  for (std::size_t i = 0; i < plan.letters.size(); ++i) {
    const PlanLetter& l = plan.letters[i];
    std::vector<std::string> parts;
    for (const group::LetterRep::Part& p : l.rep.parts) {
      std::string s = std::to_string(p.factor) + ":" + kRepKinds[static_cast<std::size_t>(p.kind)];
      if (p.kind == group::RepKind::charge) s += ":" + p.charge.str();
      parts.push_back(s);
    }
    rows.push_back({std::to_string(i), l.name, l.fermion ? "1" : "0", l.weight.str(), std::to_string(l.dagger_sign),
                    std::to_string(l.conjugate), or_dash(join(parts, ','))});
  }
  put_section(out, "letters", table_text({"index", "name", "fermion", "weight", "dagger", "conjugate", "parts"}, rows));

  rows.clear();
  for (const PlanSymmetry& s : plan.symmetries) {
    std::vector<std::string> factors, charges, twist;
    for (const QI& q : s.factor) factors.push_back(q.str());
    for (const Rational& q : s.charge) charges.push_back(q.str());
    for (const int f : s.twist) twist.push_back(std::to_string(f));
    const bool with_factors = s.action == SectorAction::scalar || !s.twist.empty();
    rows.push_back({s.name, kSymmetryKinds[static_cast<std::size_t>(s.kind)], s.applied ? "1" : "0", action_name(s.action),
                    or_dash(with_factors ? join(factors, ',') : std::string()),
                    s.reverses_fermions ? "1" : "0",
                    or_dash(s.action == SectorAction::charge ? join(charges, ',') : std::string()), or_dash(join(twist, ',')),
                    s.reason});
  }
  put_section(out, "symmetries",
              table_text({"name", "kind", "applied", "action", "factors", "reverses_fermions", "charges", "twist", "reason"},
                         rows));
  return out;
}

Plan decode(const std::vector<std::byte>& payload) {
  std::size_t pos = 0;
  const auto need = [&](std::size_t n) {
    if (payload.size() - pos < n) bad("truncated");
  };
  const auto number = [&](int width) {
    need(static_cast<std::size_t>(width));
    std::uint64_t v = 0;
    for (int i = 0; i < width; ++i) v |= static_cast<std::uint64_t>(std::to_integer<unsigned>(payload[pos + static_cast<std::size_t>(i)])) << (8 * i);
    pos += static_cast<std::size_t>(width);
    return v;
  };
  const auto section = [&](const std::string& wanted) {
    const std::size_t name_size = static_cast<std::size_t>(number(2));
    need(name_size);
    const std::string name(reinterpret_cast<const char*>(payload.data() + pos), name_size);
    pos += name_size;
    if (name != wanted) bad("expected section " + wanted + ", found " + name);
    const std::uint64_t size = number(8);
    need(static_cast<std::size_t>(size));
    std::string content(reinterpret_cast<const char*>(payload.data() + pos), static_cast<std::size_t>(size));
    pos += static_cast<std::size_t>(size);
    return content;
  };

  Plan plan;
  {
    const Table t = parse_table("run", section("run"), {"key", "value"});
    if (t.rows.size() != 5) bad("section run needs 5 rows");
    const char* keys[5] = {"model", "state", "level", "symmetries", "max_key_weight"};
    for (std::size_t i = 0; i < 5; ++i)
      if (t.rows[i][0] != keys[i]) bad(std::string("section run: expected key ") + keys[i]);
    plan.model_name = t.rows[0][1];
    plan.state = t.rows[1][1];
    plan.level = to_int(t.rows[2][1]);
    if (t.rows[3][1] == "old") plan.mode = SymmetryMode::old;
    else if (t.rows[3][1] == "all") plan.mode = SymmetryMode::all;
    else bad("section run: symmetries must be old or all");
    plan.max_key_weight = to_rational(t.rows[4][1]);
  }
  {
    const Table t = parse_table("factors", section("factors"), {"index", "name", "type", "n", "role"});
    for (std::size_t i = 0; i < t.rows.size(); ++i) {
      const auto& r = t.rows[i];
      if (to_int(r[0]) != static_cast<int>(i)) bad("section factors: the indices are not consecutive");
      group::GroupFactor f;
      f.name = r[1];
      f.type = static_cast<group::GroupType>(name_index(kGroupTypes, r[2], "group type"));
      f.n = to_int(r[3]);
      f.role = static_cast<group::Role>(name_index(kRoles, r[4], "role"));
      plan.factors.push_back(std::move(f));
    }
  }
  {
    const Table t = parse_table("restrictions", section("restrictions"), {"factor", "blocks", "bases"});
    for (const auto& r : t.rows) {
      group::Restriction x;
      x.factor = to_int(r[0]);
      for (const std::string& b : split(r[1], ',')) x.blocks.push_back(to_int(b));
      if (r[2] != "-") {
        for (const std::string& block : split(r[2], '|')) {
          std::vector<std::vector<Rational>> basis;
          for (const std::string& row : split(block, ';')) {
            std::vector<Rational> v;
            for (const std::string& c : split(row, ',')) v.push_back(to_rational(c));
            basis.push_back(std::move(v));
          }
          x.bases.push_back(std::move(basis));
        }
        if (x.bases.size() != x.blocks.size()) bad("section restrictions: one basis per block");
        for (std::size_t b = 0; b < x.blocks.size(); ++b)
          if (static_cast<int>(x.bases[b].size()) != x.blocks[b]) bad("section restrictions: a block basis of the wrong size");
      }
      plan.restrictions.push_back(std::move(x));
    }
  }
  {
    const Table t = parse_table("letters", section("letters"),
                                {"index", "name", "fermion", "weight", "dagger", "conjugate", "parts"});
    for (std::size_t i = 0; i < t.rows.size(); ++i) {
      const auto& r = t.rows[i];
      if (to_int(r[0]) != static_cast<int>(i)) bad("section letters: the indices are not consecutive");
      PlanLetter l;
      l.name = r[1];
      l.fermion = to_flag(r[2]);
      l.weight = to_rational(r[3]);
      l.dagger_sign = to_int(r[4]);
      l.conjugate = to_int(r[5]);
      l.rep.fermion = l.fermion;
      if (r[6] != "-") {
        for (const std::string& item : split(r[6], ',')) {
          const std::vector<std::string> f = split(item, ':');
          if (f.size() < 2 || f.size() > 3) bad("section letters: a malformed part '" + item + "'");
          group::LetterRep::Part part;
          part.factor = to_int(f[0]);
          part.kind = static_cast<group::RepKind>(name_index(kRepKinds, f[1], "representation kind"));
          if (part.kind == group::RepKind::charge) {
            if (f.size() != 3) bad("section letters: a charge part without its charge");
            part.charge = to_rational(f[2]);
          } else if (f.size() != 2) {
            bad("section letters: a part '" + item + "' has a charge but is not a charge");
          }
          l.rep.parts.push_back(std::move(part));
        }
      }
      plan.letters.push_back(std::move(l));
    }
  }
  {
    const Table t = parse_table("symmetries", section("symmetries"),
                                {"name", "kind", "applied", "action", "factors", "reverses_fermions", "charges", "twist",
                                 "reason"});
    for (const auto& r : t.rows) {
      PlanSymmetry s;
      s.name = r[0];
      s.kind = static_cast<Symmetry::Kind>(name_index(kSymmetryKinds, r[1], "symmetry kind"));
      s.applied = to_flag(r[2]);
      if (r[3] == "scalar") s.action = SectorAction::scalar;
      else if (r[3] == "charge") s.action = SectorAction::charge;
      else if (r[3] == "other") s.action = SectorAction::other;
      else bad("section symmetries: unknown action '" + r[3] + "'");
      if (r[4] != "-")
        for (const std::string& q : split(r[4], ',')) s.factor.push_back(to_qi(q));
      s.reverses_fermions = to_flag(r[5]);
      if (r[6] != "-")
        for (const std::string& q : split(r[6], ',')) s.charge.push_back(to_rational(q));
      if (r[7] != "-")
        for (const std::string& q : split(r[7], ',')) {
          const Rational f = to_rational(q);
          if (!f.is_integer() || f.sign() < 0 || !(f < Rational(static_cast<long>(plan.factors.size()))))
            bad("section symmetries: a twisted factor out of range: " + q);
          s.twist.push_back(static_cast<int>(std::stol(q)));
        }
      s.reason = r[8];
      if (s.action == SectorAction::scalar && s.factor.size() != plan.letters.size()) bad("section symmetries: a scalar symmetry needs one factor per letter");
      if (!s.twist.empty() && (s.action != SectorAction::other || s.factor.size() != plan.letters.size()))
        bad("section symmetries: a twisted symmetry needs action other and one factor per letter");
      if (s.action == SectorAction::charge && s.charge.size() != plan.letters.size()) bad("section symmetries: a charge needs one value per letter");
      plan.symmetries.push_back(std::move(s));
    }
  }
  if (pos != payload.size()) bad("trailing bytes");
  return plan;
}

}  // namespace mqm::plan
