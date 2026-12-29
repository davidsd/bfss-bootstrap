#include "plan/symmetries.h"

#include <algorithm>
#include <atomic>
#include <cstdlib>
#include <map>
#include <memory>
#include <mutex>
#include <thread>
#include <stdexcept>
#include <string>

#include "tensor/basis.h"

namespace mqm::plan {
namespace {

exact::QI coefficient(const model::ExpandedModel& ex, const model::Coefficient& k) {
  using Op = model::Coefficient::Op;
  switch (k.op) {
    case Op::number: return exact::QI(k.number);
    case Op::imaginary_unit: return exact::QI::i();
    case Op::parameter:
      for (const auto& [name, value] : ex.bound)
        if (name == k.parameter) return exact::QI(value);
      throw std::invalid_argument("symmetry: unbound parameter " + k.parameter);
    case Op::add: return coefficient(ex, k.args[0]) + coefficient(ex, k.args[1]);
    case Op::sub: return coefficient(ex, k.args[0]) - coefficient(ex, k.args[1]);
    case Op::mul: return coefficient(ex, k.args[0]) * coefficient(ex, k.args[1]);
    case Op::div: return coefficient(ex, k.args[0]) / coefficient(ex, k.args[1]);
    case Op::pow: return coefficient(ex, k.args[0]).pow(k.exponent);
    case Op::neg: return -coefficient(ex, k.args[0]);
  }
  throw std::logic_error("symmetry: coefficient");
}

// The transpose A -> A^T on an adjoint basis T_A (matrices of the defining representation): T_A^T = sum_B t[B][A] T_B,
// t[B][A] = sum_C g^{BC} Tr(T_C T_A^T), as the matrix acting on components (x'^B = sum_A t[B][A] x^A).
exact::DenseMatrix transpose_on_adjoint(const tensor::RepBasis& b) {
  const int n = b.dim;
  exact::DenseMatrix t(n, n);
  for (int a = 0; a < n; ++a) {
    std::vector<exact::QI> tr(static_cast<std::size_t>(n));  // Tr(T_C T_A^T) = sum_ij (T_C)_ij (T_A)_ij
    for (int c = 0; c < n; ++c) {
      exact::QI s(0);
      const exact::DenseMatrix& tc = b.adjoint_matrices[static_cast<std::size_t>(c)];
      const exact::DenseMatrix& ta = b.adjoint_matrices[static_cast<std::size_t>(a)];
      for (int i = 0; i < tc.rows; ++i)
        for (int j = 0; j < tc.cols; ++j) s = s + tc.at(i, j) * ta.at(i, j);
      tr[static_cast<std::size_t>(c)] = s;
    }
    for (int bb = 0; bb < n; ++bb) {
      exact::QI s(0);
      for (int c = 0; c < n; ++c) s = s + b.inverse_metric.at(bb, c) * tr[static_cast<std::size_t>(c)];
      t.at(bb, a) = s;
    }
  }
  return t;
}

}  // namespace

std::vector<LetterAction> letter_actions(const model::Model& model, const model::ExpandedModel& ex, const Plan& plan,
                                         const model::Symmetry& s) {
  const bool anti = s.kind == model::Symmetry::Kind::antiunitary;
  std::vector<LetterAction> out(plan.letters.size());
  // part k of letter L acted on by m after what it has: x' = m (x' of before)
  const auto compose = [&](std::size_t L, std::size_t k, const exact::DenseMatrix& m) {
    auto& p = out[L].parts[k];
    if (!p) {
      p = m;
      return;
    }
    exact::DenseMatrix c(m.rows, p->cols);
    for (int i = 0; i < m.rows; ++i)
      for (int j = 0; j < p->cols; ++j) {
        exact::QI v;
        for (int t = 0; t < m.cols; ++t) v += m.at(i, t) * p->at(t, j);
        c.at(i, j) = v;
      }
    p = std::move(c);
  };
  for (std::size_t L = 0; L < plan.letters.size(); ++L) {
    out[L].parts.assign(plan.letters[L].rep.parts.size(), std::nullopt);
    if (anti) {  // J = K o dagger: the dagger sign (the declared map acts on the components as step 1 reads it)
      if (plan.letters[L].conjugate >= 0)
        throw std::invalid_argument("symmetry " + s.name + ": an antiunitary on the complex letter " + plan.letters[L].name +
                                    " pairs sectors (not supported yet)");
      out[L].coefficient = exact::QI(plan.letters[L].dagger_sign);
    }
    const model::Symmetry::Action* act = nullptr;
    for (const auto& a : s.actions)
      if (a.letter == plan.letters[L].name) act = &a;
    if (!act) continue;
    out[L].coefficient = out[L].coefficient * coefficient(ex, act->coefficient);
    for (const auto& map : act->maps) {
      if (map.map == "identity" || map.map == "delta") continue;
      if (map.map != "transpose") {  // a declared tensor T[i, j] on the part of representation map.rep: x' = T x
        const model::Rep* rep = nullptr;
        for (const model::Rep& r : model.reps)
          if (r.name == map.rep) rep = &r;
        bool done = false;
        for (std::size_t k = 0; rep != nullptr && k < plan.letters[L].rep.parts.size(); ++k) {
          const auto& part = plan.letters[L].rep.parts[k];
          if (part.kind != rep->kind || plan.factors[static_cast<std::size_t>(part.factor)].name != rep->group) continue;
          std::vector<int> dims;
          const std::vector<exact::QI> T = model::tensor_components(model, ex, map.map, dims);
          if (dims.size() != 2 || dims[0] != dims[1])
            throw std::invalid_argument("symmetry " + s.name + ": slot map " + map.map + " is not a square matrix");
          exact::DenseMatrix m(dims[0], dims[1]);
          for (int i = 0; i < dims[0]; ++i)
            for (int j = 0; j < dims[1]; ++j) m.at(i, j) = T[static_cast<std::size_t>(i) * static_cast<std::size_t>(dims[1]) + static_cast<std::size_t>(j)];
          compose(L, k, m);
          done = true;
        }
        if (!done)
          throw std::invalid_argument("symmetry " + s.name + ": slot map " + map.map + " on no part of " + plan.letters[L].name);
        continue;
      }
      // the transpose acts on the letter's part in a unitary gauge-type factor's adjoint
      bool done = false;
      for (std::size_t k = 0; k < plan.letters[L].rep.parts.size(); ++k) {
        const auto& part = plan.letters[L].rep.parts[k];
        const group::GroupFactor& g = plan.factors[static_cast<std::size_t>(part.factor)];
        if ((g.type != group::GroupType::su && g.type != group::GroupType::u) || part.kind != group::RepKind::adjoint) continue;
        compose(L, k, transpose_on_adjoint(tensor::rep_basis(g, group::RepKind::adjoint)));
        done = true;
      }
      if (!done)
        throw std::invalid_argument("symmetry " + s.name + ": transpose of letter " + plan.letters[L].name +
                                    " on no SU(n) or U(n) adjoint (not supported yet)");
    }
  }
  return out;
}

std::vector<SymmetryAction> nonscalar_actions(const model::Model& model, const model::ExpandedModel& ex, const Plan& plan) {
  std::vector<SymmetryAction> out;
  for (const PlanSymmetry& ps : plan.symmetries) {
    if (!ps.applied || ps.action != SectorAction::other || !ps.twist.empty()) continue;
    const model::Symmetry* s = nullptr;
    for (const auto& d : model.symmetries)
      if (d.name == ps.name) s = &d;
    if (!s) throw std::invalid_argument("symmetry " + ps.name + ": not declared");
    if (s->kind != model::Symmetry::Kind::charge_conjugation && s->kind != model::Symmetry::Kind::antiunitary)
      throw std::invalid_argument("symmetry " + ps.name + ": a non-scalar action of this kind (not supported yet)");
    out.push_back(SymmetryAction{letter_actions(model, ex, plan, *s), s->kind == model::Symmetry::Kind::antiunitary});
  }
  return out;
}

const PlanSymmetry* twisted_symmetry(const Plan& plan) {
  for (const PlanSymmetry& s : plan.symmetries)
    if (s.applied && s.action == SectorAction::other && !s.twist.empty()) return &s;
  return nullptr;
}

std::vector<LetterAction> twisted_actions(const Plan& plan, const PlanSymmetry& s) {
  if (s.factor.size() != plan.letters.size()) throw std::invalid_argument("symmetry " + s.name + ": one scalar per letter");
  std::vector<LetterAction> out(plan.letters.size());
  for (std::size_t L = 0; L < plan.letters.size(); ++L) {
    out[L].coefficient = s.factor[L];
    out[L].parts.assign(plan.letters[L].rep.parts.size(), std::nullopt);
    for (std::size_t k = 0; k < plan.letters[L].rep.parts.size(); ++k) {
      const auto& part = plan.letters[L].rep.parts[k];
      if (std::find(s.twist.begin(), s.twist.end(), part.factor) == s.twist.end()) continue;
      if (part.kind != group::RepKind::adjoint)
        throw std::invalid_argument("symmetry " + s.name + ": a twisted factor carries a part other than the adjoint");
      exact::DenseMatrix theta = transpose_on_adjoint(tensor::rep_basis(plan.factors[static_cast<std::size_t>(part.factor)],
                                                                        group::RepKind::adjoint));
      for (int a = 0; a < theta.rows; ++a)
        for (int b = 0; b < theta.cols; ++b) theta.at(a, b) = -theta.at(a, b);
      out[L].parts[k] = std::move(theta);
    }
  }
  return out;
}

SectorPoint act(const modp::Fp& f, const Plan& plan, const std::vector<LetterAction>& action, const SectorPoint& x) {
  SectorPoint y = x;
  for (std::size_t L = 0; L < x.letters.size(); ++L) {
    const LetterAction& a = action[L];
    const std::uint64_t scale = f.from_qi(a.coefficient);
    const std::vector<int> dims = letter_dims(plan, static_cast<int>(L));
    for (modp::Tensor& t : y.letters[L]) {
      for (std::size_t k = 0; k < a.parts.size(); ++k) {
        if (!a.parts[k]) continue;
        const exact::DenseMatrix& m = *a.parts[k];
        // the axis k of a row-major tensor: outer (before k), the axis, inner (after k)
        std::size_t outer = 1, inner = 1;
        for (std::size_t j = 0; j < k; ++j) outer *= static_cast<std::size_t>(dims[j]);
        for (std::size_t j = k + 1; j < dims.size(); ++j) inner *= static_cast<std::size_t>(dims[j]);
        const std::size_t n = static_cast<std::size_t>(dims[k]);
        std::vector<std::uint64_t> mat(n * n);
        for (std::size_t r = 0; r < n; ++r)
          for (std::size_t c = 0; c < n; ++c) mat[r * n + c] = f.from_qi(m.at(static_cast<int>(r), static_cast<int>(c)));
        std::vector<std::uint64_t> out(t.data.size(), 0);
        for (std::size_t o = 0; o < outer; ++o)
          for (std::size_t r = 0; r < n; ++r)
            for (std::size_t c = 0; c < n; ++c) {
              const std::uint64_t w = mat[r * n + c];
              if (w == 0) continue;
              for (std::size_t i = 0; i < inner; ++i) {
                std::uint64_t& dst = out[(o * n + r) * inner + i];
                dst = f.add(dst, f.mul(w, t.data[(o * n + c) * inner + i]));
              }
            }
        t.data = std::move(out);
      }
      if (scale != 1)
        for (auto& v : t.data) v = f.mul(scale, v);
    }
  }
  return y;
}

bool diagonal(const std::vector<LetterAction>& action) {
  for (const LetterAction& a : action)
    for (const auto& m : a.parts) {
      if (!m) continue;
      for (int r = 0; r < m->rows; ++r)
        for (int c = 0; c < m->cols; ++c)
          if (r != c && !m->at(r, c).is_zero()) return false;
    }
  return true;
}

std::uint64_t component_eigenvalue(const modp::Fp& f, const Plan& plan, const std::vector<LetterAction>& action, int L, int c) {
  const LetterAction& a = action[static_cast<std::size_t>(L)];
  const std::vector<int> dims = letter_dims(plan, L);
  std::uint64_t v = f.from_qi(a.coefficient);
  // row-major digits of c, the last part fastest
  for (std::size_t k = dims.size(); k-- > 0;) {
    const int digit = c % dims[k];
    c /= dims[k];
    if (a.parts[k]) v = f.mul(v, f.from_qi(a.parts[k]->at(digit, digit)));
  }
  return v;
}

std::vector<std::vector<std::uint64_t>> symmetry_matrix(const modp::Fp& f, const Plan& plan, const SectorBasis& basis,
                                                        const PivotBasis& pivots, const SymmetryAction& sym) {
  const std::vector<LetterAction>& action = sym.letters;
  const int r = basis.rank();
  const SectorLayout& lay = basis.layout();
  std::vector<std::vector<std::uint64_t>> M(static_cast<std::size_t>(r), std::vector<std::uint64_t>(static_cast<std::size_t>(r), 0));
  // the scalar: the product of the letters' coefficients over the positions
  std::uint64_t scale = 1;
  for (const auto& p : lay.positions) scale = f.mul(scale, f.from_qi(action[static_cast<std::size_t>(p.letter)].coefficient));
  if (sym.reverses_fermions) {  // an anti-automorphism reverses the f fermions: (-1)^(f(f-1)/2)
    std::size_t nf = 0;
    for (const auto& p : lay.positions) nf += plan.letters[static_cast<std::size_t>(p.letter)].fermion ? 1 : 0;
    if ((nf * (nf - (nf > 0 ? 1 : 0)) / 2) % 2 == 1) scale = f.neg(scale);
  }
  const auto column = [&](int j) {
    // T_j(S x): every mapped slot l of a position gets the node map(l', l) and the member's nodes move to l'
    std::vector<modp::Tensor> nodes = basis.member_nodes(j);
    int next = 0;
    for (const auto& n : nodes)
      for (int l : n.labels) next = std::max(next, l + 1);
    next = std::max(next, lay.next_label);
    std::map<int, int> moved;
    std::vector<modp::Tensor> maps;
    for (const auto& p : lay.positions)
      for (std::size_t k = 0; k < p.labels.size(); ++k) {
        const auto& m = action[static_cast<std::size_t>(p.letter)].parts[k];
        if (!m) continue;
        const int fresh = next++;
        moved[p.labels[k]] = fresh;
        modp::Tensor t{{fresh, p.labels[k]}, {m->rows, m->cols}, {}};
        t.data.resize(t.size());
        for (int a = 0; a < m->rows; ++a)
          for (int b = 0; b < m->cols; ++b) t.data[static_cast<std::size_t>(a) * m->cols + b] = f.from_qi(m->at(a, b));
        maps.push_back(std::move(t));
      }
    for (auto& n : nodes)
      for (int& l : n.labels) {
        const auto it = moved.find(l);
        if (it != moved.end()) l = it->second;
      }
    nodes.insert(nodes.end(), maps.begin(), maps.end());
    // at every probe, as the rows read the sector: the monomial pivots, then the points
    std::vector<std::uint64_t> v = pivots.values(lay, nodes);
    for (std::uint64_t& x : v) x = f.mul(scale, x);
    const std::vector<std::uint64_t> c = pivots.coords(v);
    for (int k = 0; k < r; ++k) M[static_cast<std::size_t>(k)][static_cast<std::size_t>(j)] = c[static_cast<std::size_t>(k)];
  };
  // the columns over raw threads for a large sector (the callers run inside a pool over sectors)
  static const int width_env = std::getenv("MQM_SYM_THREADS") ? std::atoi(std::getenv("MQM_SYM_THREADS")) : 8;
  const int width = r >= 256 ? std::max(1, std::min(width_env, r / 64)) : 1;
  if (width == 1) {
    for (int j = 0; j < r; ++j) column(j);
  } else {
    std::atomic<int> next{0};
    std::vector<std::thread> ts;
    for (int t = 0; t < width; ++t)
      ts.emplace_back([&] {
        for (int j = next++; j < r; j = next++) column(j);
      });
    for (auto& t : ts) t.join();
  }
  return M;
}

std::vector<std::vector<std::uint64_t>> invariant_keys(const modp::Fp& f, const Plan& plan, const SectorBasis& basis,
                                                       const PivotBasis& pivots, const std::vector<SymmetryAction>& actions,
                                                       const std::string& label) {
  static std::mutex lock;
  static std::map<std::string, std::shared_ptr<const std::vector<std::vector<std::uint64_t>>>> cache;
  const std::string key = std::to_string(f.p) + '|' + plan.model_name + '|' + plan.state + '|' + std::to_string(plan.level) +
                          '|' + label + '|' + std::to_string(basis.rank()) + '|' + std::to_string(actions.size());
  {
    const std::lock_guard<std::mutex> g(lock);
    const auto it = cache.find(key);
    if (it != cache.end()) return *it->second;
  }
  std::vector<std::vector<std::vector<std::uint64_t>>> ms;
  for (const SymmetryAction& a : actions) ms.push_back(symmetry_matrix(f, plan, basis, pivots, a));
  auto U = std::make_shared<const std::vector<std::vector<std::uint64_t>>>(invariant_basis(f, ms, basis.rank()));
  const std::lock_guard<std::mutex> g(lock);
  cache.emplace(key, U);
  return *U;
}

std::vector<std::vector<std::uint64_t>> invariant_basis(const modp::Fp& f,
                                                        const std::vector<std::vector<std::vector<std::uint64_t>>>& ms,
                                                        int r) {
  // the kernel of the stacked (M^T - 1): reduced echelon form, then one basis vector per free column
  std::vector<std::vector<std::uint64_t>> a;
  for (const auto& M : ms)
    for (int i = 0; i < r; ++i) {
      std::vector<std::uint64_t> row(static_cast<std::size_t>(r));
      for (int j = 0; j < r; ++j) row[static_cast<std::size_t>(j)] = M[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)];
      row[static_cast<std::size_t>(i)] = f.sub(row[static_cast<std::size_t>(i)], 1);
      a.push_back(std::move(row));
    }
  std::vector<int> pivot_col;
  std::size_t rank = 0;
  for (int col = 0; col < r && rank < a.size(); ++col) {
    std::size_t piv = rank;
    while (piv < a.size() && a[piv][static_cast<std::size_t>(col)] == 0) ++piv;
    if (piv == a.size()) continue;
    std::swap(a[piv], a[rank]);
    const std::uint64_t iv = f.inv(a[rank][static_cast<std::size_t>(col)]);
    for (auto& x : a[rank]) x = f.mul(x, iv);
    for (std::size_t i = 0; i < a.size(); ++i) {
      if (i == rank || a[i][static_cast<std::size_t>(col)] == 0) continue;
      const std::uint64_t c = a[i][static_cast<std::size_t>(col)];
      for (int j = 0; j < r; ++j) a[i][static_cast<std::size_t>(j)] = f.sub(a[i][static_cast<std::size_t>(j)], f.mul(c, a[rank][static_cast<std::size_t>(j)]));
    }
    pivot_col.push_back(col);
    ++rank;
  }
  std::vector<char> is_pivot(static_cast<std::size_t>(r), 0);
  for (int c : pivot_col) is_pivot[static_cast<std::size_t>(c)] = 1;
  // U: r x r', one column per free variable (1 there, minus the echelon entries at the pivots)
  std::vector<std::vector<std::uint64_t>> U(static_cast<std::size_t>(r));
  for (int fcol = 0; fcol < r; ++fcol) {
    if (is_pivot[static_cast<std::size_t>(fcol)]) continue;
    std::vector<std::uint64_t> u(static_cast<std::size_t>(r), 0);
    u[static_cast<std::size_t>(fcol)] = 1;
    for (std::size_t i = 0; i < pivot_col.size(); ++i)
      u[static_cast<std::size_t>(pivot_col[i])] = f.neg(a[i][static_cast<std::size_t>(fcol)]);
    for (int k = 0; k < r; ++k) U[static_cast<std::size_t>(k)].push_back(u[static_cast<std::size_t>(k)]);
  }
  return U;
}

}  // namespace mqm::plan

namespace mqm::plan {

exact::DenseMatrix adjoint_theta(const group::GroupFactor& g) {
  exact::DenseMatrix theta = transpose_on_adjoint(tensor::rep_basis(g, group::RepKind::adjoint));
  for (int a = 0; a < theta.rows; ++a)
    for (int b = 0; b < theta.cols; ++b) theta.at(a, b) = -theta.at(a, b);
  return theta;
}

}  // namespace mqm::plan
