#include "plan/casimirs.h"

#include <algorithm>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>

#include "tensor/basis.h"
#include "tensor/modp_primitives.h"

namespace mqm::plan {

namespace {

using exact::DenseMatrix;
using exact::QI;
using exact::Rational;

Rational real_part(const QI& x) {
  if (!x.im().is_zero()) throw std::logic_error("Casimirs: a trace form entry with an imaginary part");
  return x.re();
}

// The invariant form on weights in Dynkin labels: (a, b) = sum_ij a_i (A^-1)_ij d_j b_j, A[i][j] = <alpha_i, alpha_j-vee>,
// d_j = (alpha_j, alpha_j) / 2 from A_ij d_j = A_ji d_i (1 on one node of each connected component).
struct WeightForm {
  int rank = 0;
  std::vector<std::vector<Rational>> m;  // (A^-1)_ij d_j
  Rational of(const std::vector<int>& a, const std::vector<int>& b) const {
    Rational s(0);
    for (int i = 0; i < rank; ++i)
      for (int j = 0; j < rank; ++j)
        if (a[static_cast<std::size_t>(i)] && b[static_cast<std::size_t>(j)])
          s += Rational(a[static_cast<std::size_t>(i)]) * m[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] *
               Rational(b[static_cast<std::size_t>(j)]);
    return s;
  }
  // (lambda, lambda + 2 rho), rho = (1, ..., 1) in Dynkin labels
  Rational casimir(const std::vector<int>& a) const {
    std::vector<int> b = a;
    for (int& x : b) x += 2;
    return of(a, b);
  }
};

WeightForm weight_form(const group::GroupFactor& g) {
  const group::FactorLie L = group::lie_data(g);
  WeightForm w;
  w.rank = L.rank;
  const int r = L.rank;
  if (r == 0) return w;
  const auto A = [&](int i, int j) { return L.cartan[static_cast<std::size_t>(i * r + j)]; };
  std::vector<Rational> d(static_cast<std::size_t>(r));
  std::vector<char> seen(static_cast<std::size_t>(r), 0);
  for (int s = 0; s < r; ++s) {
    if (seen[static_cast<std::size_t>(s)]) continue;
    d[static_cast<std::size_t>(s)] = Rational(1);
    seen[static_cast<std::size_t>(s)] = 1;
    std::vector<int> todo{s};
    while (!todo.empty()) {
      const int i = todo.back();
      todo.pop_back();
      for (int j = 0; j < r; ++j)
        if (j != i && A(i, j) != 0 && !seen[static_cast<std::size_t>(j)]) {
          d[static_cast<std::size_t>(j)] = d[static_cast<std::size_t>(i)] * Rational(A(j, i)) / Rational(A(i, j));
          seen[static_cast<std::size_t>(j)] = 1;
          todo.push_back(j);
        }
    }
  }
  DenseMatrix a(r, r);
  for (int i = 0; i < r; ++i)
    for (int j = 0; j < r; ++j) a.at(i, j) = QI(Rational(A(i, j)));
  const DenseMatrix ai = exact::inverse(a);
  w.m.assign(static_cast<std::size_t>(r), std::vector<Rational>(static_cast<std::size_t>(r)));
  for (int i = 0; i < r; ++i)
    for (int j = 0; j < r; ++j)
      w.m[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] = real_part(ai.at(i, j)) * d[static_cast<std::size_t>(j)];
  return w;
}

group::RepKind defining_kind(const group::GroupFactor& g) {
  switch (g.type) {
    case group::GroupType::spin:
    case group::GroupType::so:
      return group::RepKind::vector;
    case group::GroupType::su:
    case group::GroupType::sp:
      return group::RepKind::fundamental;
    default:
      throw std::invalid_argument("Casimirs: no Casimir here yet for " + group::display_name(g));
  }
}

// the highest weight of a representation of g: its dominant weight of largest (mu, mu + 2 rho)
std::vector<int> highest_weight(const group::GroupFactor& g, group::RepKind kind, const WeightForm& w) {
  const group::Weights ws = group::weights(g, kind);
  const group::FactorLie L = group::lie_data(g);
  std::vector<int> best(static_cast<std::size_t>(L.rank), 0);
  Rational top(-1);
  for (std::size_t k = 0; k < ws.multiplicity.size(); ++k) {
    std::vector<int> mu(static_cast<std::size_t>(L.rank));
    bool dominant = true;
    for (int i = 0; i < L.rank; ++i) {
      mu[static_cast<std::size_t>(i)] = ws.coords[k * static_cast<std::size_t>(ws.width) + static_cast<std::size_t>(i)];
      dominant = dominant && mu[static_cast<std::size_t>(i)] >= 0;
    }
    if (!dominant) continue;
    const Rational c = w.casimir(mu);
    if (top < c) top = c, best = mu;
  }
  return best;
}

// sum_i l_i^3 over the shifted traceless row lengths of the SU(n) irrep with Dynkin labels a (a[i] boxes more in row i
// than in row i + 1): l_i = m_i - |m| / n + (n + 1) / 2 - i, i = 1 .. n
Rational shifted_cubes(int n, const std::vector<int>& a) {
  std::vector<long> m(static_cast<std::size_t>(n), 0);
  long total = 0;
  for (int i = n - 2; i >= 0; --i) m[static_cast<std::size_t>(i)] = m[static_cast<std::size_t>(i + 1)] + a[static_cast<std::size_t>(i)];
  for (long x : m) total += x;
  Rational s(0);
  for (int i = 0; i < n; ++i) {
    const Rational l = Rational(m[static_cast<std::size_t>(i)]) - Rational(total, n) + Rational(n + 1 - 2 * (i + 1), 2);
    s += l * l * l;
  }
  return s;
}

DenseMatrix combination(const std::vector<Rational>& coef, const std::vector<DenseMatrix>& gens) {
  DenseMatrix out(gens.at(0).rows, gens.at(0).cols);
  for (std::size_t p = 0; p < coef.size(); ++p)
    if (!coef[p].is_zero()) out = out + exact::scale(QI(coef[p]), gens[p]);
  return out;
}

}  // namespace

Casimirs::Casimirs(const Plan& plan) : plan_(&plan) {
  census_ = group::SectorSpaces(plan.factors, {}, plan.restrictions).group();
  std::size_t c = 0;
  for (std::size_t f = 0; f < plan.factors.size(); ++f) {
    const group::GroupFactor& F = plan.factors[f];
    const group::Restriction* res = nullptr;
    for (const auto& r : plan.restrictions)
      if (r.factor == static_cast<int>(f)) res = &r;
    int b = 0;
    while (c < census_.size() && (census_[c].name == F.name || census_[c].name.rfind(F.name + ".", 0) == 0)) {
      parent_.push_back(static_cast<int>(f));
      block_.push_back(res ? b : -1);
      // the census factor's generators as combinations of the parent's
      const int nP = group::lie_algebra_dimension(F);
      std::vector<std::vector<Rational>> combo;
      if (!res) {
        for (int p = 0; p < nP; ++p) {
          std::vector<Rational> e(static_cast<std::size_t>(nP));
          e[static_cast<std::size_t>(p)] = Rational(1);
          combo.push_back(std::move(e));
        }
      } else {
        if (res->bases.size() != res->blocks.size())
          throw std::invalid_argument("Casimirs: a restriction without its block bases");
        const auto& u = res->bases[static_cast<std::size_t>(b)];
        const int d = F.n;
        const auto idx = [d](int I, int J) { return I * d - I * (I + 1) / 2 + (J - I - 1); };  // spin_generators order
        for (std::size_t a1 = 0; a1 < u.size(); ++a1)
          for (std::size_t a2 = a1 + 1; a2 < u.size(); ++a2) {
            std::vector<Rational> e(static_cast<std::size_t>(nP));
            for (int I = 0; I < d; ++I)
              for (int J = I + 1; J < d; ++J)
                e[static_cast<std::size_t>(idx(I, J))] = u[a1][static_cast<std::size_t>(I)] * u[a2][static_cast<std::size_t>(J)] -
                                                         u[a1][static_cast<std::size_t>(J)] * u[a2][static_cast<std::size_t>(I)];
            combo.push_back(std::move(e));
          }
      }
      combo_.push_back(std::move(combo));
      ++c, ++b;
    }
  }
  if (c != census_.size()) throw std::logic_error("Casimirs: census factors without a parent");
  inverse_form_.resize(census_.size());
  pf_rank_.assign(census_.size(), 0);
  for (std::size_t k = 0; k < census_.size(); ++k) {  // Spin(2r), r even, under a parent with spinors
    if (census_[k].type == group::GroupType::spin && census_[k].n >= 4 && census_[k].n % 4 == 0 &&
        plan.factors[static_cast<std::size_t>(parent_[k])].type == group::GroupType::spin)
      pf_rank_[k] = census_[k].n / 2;
    // Spin(2) or SO(2), a block of a subgroup state (local/d6-excited, 2026-10-11): its Pfaffian is its generator, the
    // signed charge. With two such blocks (q1, q2) and (q1, -q2) are not conjugate, yet their Casimirs (q^2) agree, so a
    // block's middle form kept both: measured, ym_torus L6 torus, the Gram entry of Tr(X1- X2-) lost its eps12 eps34
    // part and |Tr X1- X2-|^2 was unbounded
    const group::GroupType pt = plan.factors[static_cast<std::size_t>(parent_[k])].type;
    if ((census_[k].type == group::GroupType::spin || census_[k].type == group::GroupType::so) && census_[k].n == 2 &&
        (pt == group::GroupType::spin || pt == group::GroupType::so))
      pf_rank_[k] = 1;
  }
  kappa_.assign(census_.size(), Rational(0));
  kappa_abelian_.assign(census_.size(), Rational(0));
  for (std::size_t k = 0; k < census_.size(); ++k) {
    const int n = generator_count(k);
    if (n == 0) continue;
    const group::GroupFactor& F = plan.factors[static_cast<std::size_t>(parent_[k])];
    const group::RepKind def = defining_kind(F);
    const std::vector<DenseMatrix> G = generators(k, def);
    DenseMatrix form(n, n);  // g_AB = -tr(G_A G_B) on the parent's defining kind
    for (int a = 0; a < n; ++a)
      for (int b2 = 0; b2 < n; ++b2) form.at(a, b2) = -exact::trace(G[static_cast<std::size_t>(a)] * G[static_cast<std::size_t>(b2)]);
    inverse_form_[k] = exact::inverse(form);
    // calibration: the Casimir on the defining kind is c_def on the census factor's own defining part (its vector: of the
    // block's dimension when restricted) and 0 on the rest
    DenseMatrix C(G[0].rows, G[0].cols);
    for (int a = 0; a < n; ++a)
      for (int b2 = 0; b2 < n; ++b2) {
        const QI& g = inverse_form_[k].at(a, b2);
        if (!g.is_zero()) C = C + exact::scale(g, G[static_cast<std::size_t>(a)] * G[static_cast<std::size_t>(b2)]);
      }
    const group::RepKind own = defining_kind(census_[k]);
    const int dim = group::dimension(census_[k], own);
    const Rational c_def = real_part(exact::trace(C)) / Rational(dim);
    const WeightForm w = weight_form(census_[k]);
    if (w.rank > 0) {
      kappa_[k] = c_def / w.casimir(highest_weight(census_[k], own, w));
    } else {  // abelian (Spin(2)): the vector has charges +-1
      kappa_abelian_[k] = c_def;
    }
  }
  // 2026-12-02, build n24: the cubic Casimir of an SU(n >= 3) census factor (casimirs.h)
  cubic_form_.assign(census_.size(), {});
  kappa3_.assign(census_.size(), QI());
  for (std::size_t k = 0; k < census_.size(); ++k) {
    const int n = generator_count(k);
    if (n == 0 || census_[k].type != group::GroupType::su || census_[k].n < 3 || block_[k] >= 0) continue;
    if (n != census_[k].n * census_[k].n - 1) continue;
    const group::GroupFactor& F = plan.factors[static_cast<std::size_t>(parent_[k])];
    const std::vector<DenseMatrix> G = generators(k, defining_kind(F));
    const std::size_t N = static_cast<std::size_t>(n);
    const auto at = [N](std::size_t a, std::size_t b, std::size_t c2) { return (a * N + b) * N + c2; };
    std::vector<QI> t(N * N * N), d(N * N * N);
    for (std::size_t b = 0; b < N; ++b)
      for (std::size_t c2 = b; c2 < N; ++c2) {
        const DenseMatrix anti = G[b] * G[c2] + G[c2] * G[b];
        for (std::size_t a = 0; a < N; ++a) t[at(a, b, c2)] = t[at(a, c2, b)] = exact::trace(G[a] * anti);
      }
    // the three indices raised with g^{AB}, one at a time
    for (int pass = 0; pass < 3; ++pass) {
      std::fill(d.begin(), d.end(), QI());
      for (std::size_t a = 0; a < N; ++a)
        for (std::size_t a2 = 0; a2 < N; ++a2) {
          const QI& g = inverse_form_[k].at(static_cast<int>(a), static_cast<int>(a2));
          if (g.is_zero()) continue;
          for (std::size_t b = 0; b < N; ++b)
            for (std::size_t c2 = 0; c2 < N; ++c2) {
              // pass 0 raises the first index, pass 1 the second, pass 2 the third
              const std::size_t to = pass == 0 ? at(a, b, c2) : pass == 1 ? at(b, a, c2) : at(b, c2, a);
              const std::size_t from = pass == 0 ? at(a2, b, c2) : pass == 1 ? at(b, a2, c2) : at(b, c2, a2);
              if (!t[from].is_zero()) d[to] = d[to] + g * t[from];
            }
        }
      t = d;
    }
    for (std::size_t a = 0; a < N; ++a)  // totally symmetric (the trace of a generator with an anticommutator)
      for (std::size_t b = 0; b < N; ++b)
        for (std::size_t c2 = 0; c2 < N; ++c2)
          if (!(d[at(a, b, c2)] == d[at(b, a, c2)]) || !(d[at(a, b, c2)] == d[at(a, c2, b)]))
            throw std::logic_error("Casimirs: the cubic form is not symmetric");
    // calibration on the defining kind: C3 = c3 1 there, and c3 = kappa3 p3(l) at its highest weight
    DenseMatrix C3(G[0].rows, G[0].cols);
    for (std::size_t a = 0; a < N; ++a)
      for (std::size_t b = 0; b < N; ++b) {
        DenseMatrix ab;
        bool have = false;
        for (std::size_t c2 = 0; c2 < N; ++c2) {
          if (d[at(a, b, c2)].is_zero()) continue;
          if (!have) ab = G[a] * G[b], have = true;
          C3 = C3 + exact::scale(d[at(a, b, c2)], ab * G[c2]);
        }
      }
    const QI c3 = exact::trace(C3) / QI(Rational(G[0].rows));
    for (int i = 0; i < C3.rows; ++i)
      for (int j = 0; j < C3.cols; ++j)
        if (!(C3.at(i, j) == (i == j ? c3 : QI()))) throw std::logic_error("Casimirs: the cubic Casimir is not a scalar on the defining kind");
    const group::RepKind own = defining_kind(census_[k]);
    const WeightForm w = weight_form(census_[k]);
    const Rational p3 = shifted_cubes(census_[k].n, highest_weight(census_[k], own, w));
    if (c3.is_zero() || p3.is_zero()) continue;  // (no cubic invariant: not expected for n >= 3)
    kappa3_[k] = c3 / QI(p3);
    cubic_form_[k] = std::move(d);
  }
}

int Casimirs::generator_count(std::size_t c) const { return static_cast<int>(combo_[c].size()); }

std::vector<exact::DenseMatrix> Casimirs::generators(std::size_t c, group::RepKind kind) const {
  const group::GroupFactor& F = plan_->factors[static_cast<std::size_t>(parent_[c])];
  const tensor::RepBasis& rb = tensor::rep_basis(F, kind);
  std::vector<DenseMatrix> out;
  for (const auto& coef : combo_[c]) out.push_back(combination(coef, rb.generators));
  return out;
}

exact::Rational Casimirs::eigenvalue(std::size_t c, const group::Irrep& lambda) const {
  if (generator_count(c) == 0) return Rational(0);
  const WeightForm w = weight_form(census_[c]);
  Rational e = w.rank > 0 ? kappa_[c] * w.casimir(lambda.dynkin[c]) : Rational(0);
  for (const auto& q : lambda.charge[c]) e += kappa_abelian_[c] * q * q;
  return e;
}

exact::Rational Casimirs::cubic_square_eigenvalue(std::size_t c, const group::Irrep& lambda) const {
  if (cubic_form_[c].empty()) return Rational(0);
  const QI v = kappa3_[c] * QI(shifted_cubes(census_[c].n, lambda.dynkin[c]));
  return real_part(v * v);
}

std::vector<std::vector<modp::Tensor>> casimir_terms(const modp::Fp& f, const Casimirs& cas, std::size_t c,
                                                     const std::vector<OpenSlot>& slots,
                                                     const std::vector<modp::Tensor>& nodes, int& next_label) {
  std::vector<std::vector<modp::Tensor>> out;
  const int n = cas.generator_count(c);
  if (n == 0 || slots.empty()) return out;
  // per kind, the generators as one tensor [A][row][col] over f
  std::map<group::RepKind, modp::Tensor> gen;
  for (const OpenSlot& s : slots) {
    if (gen.count(s.kind)) continue;
    const std::vector<exact::DenseMatrix> G = cas.generators(c, s.kind);
    const int dim = G[0].rows;
    modp::Tensor t{{0, 0, 0}, {n, dim, dim}, std::vector<std::uint64_t>(static_cast<std::size_t>(n * dim * dim), 0)};
    for (int a = 0; a < n; ++a)
      for (int x = 0; x < dim; ++x)
        for (int y = 0; y < dim; ++y)
          t.data[static_cast<std::size_t>((a * dim + x) * dim + y)] = f.from_qi(G[static_cast<std::size_t>(a)].at(x, y));
    gen.emplace(s.kind, std::move(t));
  }
  const auto form = [&](int la, int lb, std::uint64_t scale) {
    modp::Tensor t{{la, lb}, {n, n}, std::vector<std::uint64_t>(static_cast<std::size_t>(n * n), 0)};
    for (int a = 0; a < n; ++a)
      for (int b = 0; b < n; ++b)
        t.data[static_cast<std::size_t>(a * n + b)] = f.mul(scale, f.from_qi(cas.inverse_form(c).at(a, b)));
    return t;
  };
  const auto with = [&](const modp::Tensor& g, int la, int lrow, int lcol) {
    modp::Tensor t = g;
    t.labels = {la, lrow, lcol};
    return t;
  };
  const auto relabel = [](std::vector<modp::Tensor> net, int from, int to) {
    for (auto& t : net)
      for (int& l : t.labels)
        if (l == from) l = to;
    return net;
  };
  // the slots' dual action: N'(x) = sum_y G[y][x] N(y) per generator; on one slot G_A^T G_B^T, on two G_A^T (x) G_B^T
  for (std::size_t r = 0; r < slots.size(); ++r) {
    const int A = next_label++, B = next_label++, y = next_label++, m = next_label++;
    std::vector<modp::Tensor> net = relabel(nodes, slots[r].label, y);
    net.push_back(with(gen.at(slots[r].kind), A, m, slots[r].label));
    net.push_back(with(gen.at(slots[r].kind), B, y, m));
    net.push_back(form(A, B, 1));
    out.push_back(std::move(net));
    for (std::size_t s = r + 1; s < slots.size(); ++s) {  // (r, s) and (s, r) are equal: twice
      const int A2 = next_label++, B2 = next_label++, yr = next_label++, ys = next_label++;
      std::vector<modp::Tensor> two = relabel(relabel(nodes, slots[r].label, yr), slots[s].label, ys);
      two.push_back(with(gen.at(slots[r].kind), A2, yr, slots[r].label));
      two.push_back(with(gen.at(slots[s].kind), B2, ys, slots[s].label));
      two.push_back(form(A2, B2, 2));
      out.push_back(std::move(two));
    }
  }
  return out;
}


namespace {

using ModMatrix = std::vector<std::vector<std::uint64_t>>;

ModMatrix mod_identity(std::size_t n) {
  ModMatrix m(n, std::vector<std::uint64_t>(n, 0));
  for (std::size_t i = 0; i < n; ++i) m[i][i] = 1;
  return m;
}

ModMatrix mod_product(const modp::Fp& f, const ModMatrix& a, const ModMatrix& b) {
  const std::size_t n = a.size();
  ModMatrix c(n, std::vector<std::uint64_t>(n, 0));
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t k = 0; k < n; ++k)
      if (a[i][k])
        for (std::size_t j = 0; j < n; ++j) c[i][j] = f.add(c[i][j], f.mul(a[i][k], b[k][j]));
  return c;
}

// every perfect matching of 0 .. 2r-1 (pairs ascending, each pair a < b) with the sign of the permutation
// (a_1 b_1 a_2 b_2 ...)
void matchings(std::vector<int>& left, std::vector<std::pair<int, int>>& cur, int sign,
               std::vector<std::pair<std::vector<std::pair<int, int>>, int>>& out) {
  if (left.empty()) {
    out.emplace_back(cur, sign);
    return;
  }
  const int a = left[0];
  for (std::size_t j = 1; j < left.size(); ++j) {
    const int b = left[j];
    std::vector<int> rest;
    for (std::size_t k = 1; k < left.size(); ++k)
      if (k != j) rest.push_back(left[k]);
    cur.emplace_back(a, b);
    matchings(rest, cur, (j - 1) % 2 ? -sign : sign, out);  // moving b next to a passes j - 1 elements
    cur.pop_back();
  }
}

}  // namespace

std::uint64_t Casimirs::pfaffian_eigenvalue(const modp::Fp& f, std::size_t c, const group::Irrep& lambda) const {
  const int r = pf_rank_[c];
  if (r == 0) throw std::logic_error("Casimirs::pfaffian_eigenvalue: a factor without a Pfaffian here");
  const int d = 2 * r;
  auto& kappas = pf_kappa_[{f.p, f.i}];
  if (kappas.empty()) kappas.assign(census_.size(), 0);
  if (r == 1) {  // Spin(2) / SO(2): Pf = M_01, kappa q on charge q, kappa calibrated on the parent's vector at H = i M_01 = 1
    if (kappas[c] == 0) {
      const std::vector<DenseMatrix> G = generators(c, group::RepKind::vector);
      const std::size_t n = static_cast<std::size_t>(G[0].rows);
      ModMatrix M(n, std::vector<std::uint64_t>(n)), H(n, std::vector<std::uint64_t>(n));
      for (std::size_t x = 0; x < n; ++x)
        for (std::size_t y = 0; y < n; ++y) {
          M[x][y] = f.from_qi(G[0].at(static_cast<int>(x), static_cast<int>(y)));
          H[x][y] = f.mul(f.i, M[x][y]);
        }
      // P = H (H + 1) / 2: the projector on H = 1 (H has eigenvalues 0, +-1 on the vector)
      ModMatrix Hp = H;
      for (std::size_t x = 0; x < n; ++x) Hp[x][x] = f.add(Hp[x][x], 1);
      ModMatrix P = mod_product(f, H, Hp);
      const std::uint64_t half = f.inv(2);
      for (auto& row : P)
        for (auto& v : row) v = f.mul(v, half);
      const ModMatrix MP = mod_product(f, M, P);
      std::uint64_t tr_MP = 0, tr_P = 0;
      for (std::size_t x = 0; x < n; ++x) tr_MP = f.add(tr_MP, MP[x][x]), tr_P = f.add(tr_P, P[x][x]);
      if (tr_P == 0) throw std::logic_error("Casimirs: the parent's vector has no charge 1 on this Spin(2) factor");
      kappas[c] = f.mul(tr_MP, f.inv(tr_P));
    }
    if (lambda.charge[c].size() != 1) throw std::logic_error("Casimirs::pfaffian_eigenvalue: a Spin(2) irrep without one charge");
    return f.mul(kappas[c], f.from_rational(lambda.charge[c][0]));
  }
  if (kappas[c] == 0) {
    // Pf on the parent's spinor kind: (1 / r!) sum over matchings, with their signs, of the symmetrized products
    const std::vector<DenseMatrix> G = generators(c, group::RepKind::spinor);
    const std::size_t n = static_cast<std::size_t>(G[0].rows);
    std::vector<ModMatrix> M(G.size(), ModMatrix(n, std::vector<std::uint64_t>(n)));
    for (std::size_t g = 0; g < G.size(); ++g)
      for (std::size_t x = 0; x < n; ++x)
        for (std::size_t y = 0; y < n; ++y) M[g][x][y] = f.from_qi(G[g].at(static_cast<int>(x), static_cast<int>(y)));
    std::vector<int> all(static_cast<std::size_t>(d));
    for (int a = 0; a < d; ++a) all[static_cast<std::size_t>(a)] = a;
    std::vector<std::pair<std::vector<std::pair<int, int>>, int>> ms;
    std::vector<std::pair<int, int>> cur;
    matchings(all, cur, 1, ms);
    ModMatrix pf(n, std::vector<std::uint64_t>(n, 0));
    std::uint64_t factorial = 1;
    for (int k = 2; k <= r; ++k) factorial = f.mul(factorial, static_cast<std::uint64_t>(k));
    for (const auto& [pairs, sign] : ms) {
      std::vector<int> order(static_cast<std::size_t>(r));
      for (int k = 0; k < r; ++k) order[static_cast<std::size_t>(k)] = k;
      do {
        ModMatrix p = mod_identity(n);
        for (const int k : order)
          p = mod_product(f, p, M[static_cast<std::size_t>(pair_index(d, pairs[static_cast<std::size_t>(k)].first,
                                                                       pairs[static_cast<std::size_t>(k)].second))]);
        for (std::size_t x = 0; x < n; ++x)
          for (std::size_t y = 0; y < n; ++y) pf[x][y] = sign > 0 ? f.add(pf[x][y], p[x][y]) : f.sub(pf[x][y], p[x][y]);
      } while (std::next_permutation(order.begin(), order.end()));
    }
    const std::uint64_t inv_fact = f.inv(factorial);
    // the weight (1/2, ..., 1/2) of the planes (0, 1), (2, 3), ...: P = prod_k (1 + 2 H_k) / 2, H_k = i M_{2k, 2k+1}
    ModMatrix P = mod_identity(n);
    const std::uint64_t half = f.inv(2), two_i = f.mul(2, f.i);
    for (int k = 0; k < r; ++k) {
      const ModMatrix& Mk = M[static_cast<std::size_t>(pair_index(d, 2 * k, 2 * k + 1))];
      ModMatrix q = mod_identity(n);
      for (std::size_t x = 0; x < n; ++x)
        for (std::size_t y = 0; y < n; ++y) q[x][y] = f.mul(half, f.add(q[x][y], f.mul(two_i, Mk[x][y])));
      P = mod_product(f, P, q);
    }
    const ModMatrix pfP = mod_product(f, pf, P);
    std::uint64_t tr_pfP = 0, tr_P = 0;
    for (std::size_t x = 0; x < n; ++x) tr_pfP = f.add(tr_pfP, pfP[x][x]), tr_P = f.add(tr_P, P[x][x]);
    if (tr_P == 0) throw std::logic_error("Casimirs: the parent's spinor has no weight (1/2, ..., 1/2) on this factor");
    // its eigenvalue there is kappa prod_j (j + 1/2): (lambda + rho)_i = (1/2) + (r - i) for i = 1 .. r
    std::uint64_t prod = 1;
    for (int j = 0; j < r; ++j) prod = f.mul(prod, f.mul(static_cast<std::uint64_t>(2 * j + 1), half));
    kappas[c] = f.mul(f.mul(f.mul(tr_pfP, inv_fact), f.inv(tr_P)), f.inv(prod));
  }
  // lambda's orthogonal coordinates (D_r: lambda_r = (a_r - a_{r-1}) / 2, lambda_{r-1} = (a_r + a_{r-1}) / 2, lambda_i =
  // a_i + lambda_{i+1} below), plus rho = (r - 1, ..., 1, 0)
  const std::vector<int>& a = lambda.dynkin[c];
  std::vector<Rational> l(static_cast<std::size_t>(r));
  l[static_cast<std::size_t>(r - 1)] = Rational(a[static_cast<std::size_t>(r - 1)] - a[static_cast<std::size_t>(r - 2)], 2);
  l[static_cast<std::size_t>(r - 2)] = Rational(a[static_cast<std::size_t>(r - 1)] + a[static_cast<std::size_t>(r - 2)], 2);
  for (int i = r - 3; i >= 0; --i)
    l[static_cast<std::size_t>(i)] = Rational(a[static_cast<std::size_t>(i)]) + l[static_cast<std::size_t>(i + 1)];
  std::uint64_t e = kappas[c];
  for (int i = 0; i < r; ++i) e = f.mul(e, f.from_rational(l[static_cast<std::size_t>(i)] + Rational(r - 1 - i)));
  return e;
}

std::vector<std::vector<modp::Tensor>> pfaffian_terms(const modp::Fp& f, const Casimirs& cas, std::size_t c,
                                                      const std::vector<OpenSlot>& slots,
                                                      const std::vector<modp::Tensor>& nodes, int& next_label) {
  std::vector<std::vector<modp::Tensor>> out;
  const int r = cas.pfaffian_rank(c);
  if (r == 0 || slots.empty()) return out;
  const int d = 2 * r;
  // per kind, E[a][b][row][col] = M_{ab} (antisymmetric in a, b) on one slot
  std::map<group::RepKind, modp::Tensor> gen;
  for (const OpenSlot& s : slots) {
    if (gen.count(s.kind)) continue;
    const std::vector<DenseMatrix> G = cas.generators(c, s.kind);
    const int dim = G[0].rows;
    modp::Tensor t{{0, 0, 0, 0}, {d, d, dim, dim}, std::vector<std::uint64_t>(static_cast<std::size_t>(d * d * dim * dim), 0)};
    for (int a = 0; a < d; ++a)
      for (int b = 0; b < d; ++b) {
        if (a == b) continue;
        const DenseMatrix& g = G[static_cast<std::size_t>(Casimirs::pair_index(d, std::min(a, b), std::max(a, b)))];
        for (int x = 0; x < dim; ++x)
          for (int y = 0; y < dim; ++y) {
            const std::uint64_t v = f.from_qi(g.at(x, y));
            t.data[static_cast<std::size_t>(((a * d + b) * dim + x) * dim + y)] = a < b ? v : f.neg(v);
          }
      }
    gen.emplace(s.kind, std::move(t));
  }
  std::uint64_t scale = 1;  // 1 / (2^r r!)
  for (int k = 1; k <= r; ++k) scale = f.mul(scale, f.inv(f.mul(2, static_cast<std::uint64_t>(k))));
  // every sequence of r slots
  std::vector<std::size_t> seq(static_cast<std::size_t>(r), 0);
  while (true) {
    std::vector<modp::Tensor> net = nodes;
    std::vector<int> legs;
    std::map<std::size_t, int> current;  // per slot: the label its next insertion acts on (the dual action, as casimir_terms)
    for (int k = 0; k < r; ++k) {
      const std::size_t s = seq[static_cast<std::size_t>(k)];
      const int A = next_label++, B = next_label++, y = next_label++;
      const int x = current.count(s) ? current[s] : slots[s].label;
      for (auto& t : net)
        for (int& l : t.labels)
          if (l == x) l = y;
      modp::Tensor e = gen.at(slots[s].kind);
      e.labels = {A, B, y, x};
      net.push_back(std::move(e));
      current[s] = x;
      legs.push_back(A), legs.push_back(B);
    }
    std::vector<modp::Tensor> eps = epsilon(f, d, legs, next_label);
    for (auto& t : eps) net.push_back(std::move(t));
    // the scale on the first epsilon node
    for (auto& v : net[net.size() - eps.size()].data) v = f.mul(v, scale);
    out.push_back(std::move(net));
    std::size_t k = 0;
    while (k < seq.size() && ++seq[k] == slots.size()) seq[k++] = 0;
    if (k == seq.size()) break;
  }
  return out;
}

}  // namespace mqm::plan
