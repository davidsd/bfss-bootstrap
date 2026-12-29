#include "plan/open_operators.h"

#include <algorithm>
#include <cstdlib>
#include <mutex>
#include <stdexcept>
#include <string>

#include "group/characters.h"
#include "plan/sectors.h"
#include "tensor/basis.h"

namespace mqm::plan {

OpenOperators::OpenOperators(const modp::Fp& f, const Plan& aug, std::size_t first_open, const std::vector<int>& counts,
                             const Casimirs& cas, const SlotWeights* basis)
    : f_(&f), aug_(&aug), cas_(&cas), first_open_(first_open) {
  const std::size_t nl = aug.letters.size() - first_open;
  if (counts.size() != nl) throw std::invalid_argument("OpenOperators: one count per open letter");
  for (std::size_t l = 0; l < nl; ++l) {
    int d = 1;
    for (int x : letter_dims(aug, static_cast<int>(first_open + l))) d *= x;
    dim_.push_back(d);
    fermion_.push_back(aug.letters[first_open + l].fermion ? 1 : 0);
  }
  for (std::size_t c = 0; c < cas.census().size(); ++c) {
    const int n = cas.generator_count(c);
    if (n == 0) continue;
    std::vector<std::vector<std::vector<std::vector<std::uint64_t>>>> g(static_cast<std::size_t>(n),
                                                                        std::vector<std::vector<std::vector<std::uint64_t>>>(nl));
    bool acts = false;
    for (std::size_t l = 0; l < nl; ++l) {
      const auto& part = aug.letters[first_open + l].rep.parts[0];
      if (part.factor != cas.parent(c)) continue;
      acts = true;
      const std::vector<exact::DenseMatrix> G = cas.generators(c, part.kind);
      for (int A = 0; A < n; ++A) {
        auto& m = g[static_cast<std::size_t>(A)][l];
        m.assign(static_cast<std::size_t>(dim_[l]), std::vector<std::uint64_t>(static_cast<std::size_t>(dim_[l]), 0));
        for (int y = 0; y < dim_[l]; ++y)
          for (int x = 0; x < dim_[l]; ++x)
            m[static_cast<std::size_t>(y)][static_cast<std::size_t>(x)] = f.from_qi(G[static_cast<std::size_t>(A)].at(y, x));
        if (basis) {
          // in the weight basis (plan/slot_weights.h: a slot leg's coefficients T' = W^-1 T, so the variables are
          // x = W^-T y) with the variables' true action: a slot leg transforms by the dual of its kind's (the families'
          // primitives are invariant so), so the variables by G^T on a complex kind and by -G on a real one (the same
          // Casimir and even Pfaffian as G on a real kind); then D y = W^T M W^-T y, diagonal on the Cartan
          const auto& K = basis->kind(basis->index(part.factor, part.kind));
          const auto& W = K.W;
          const auto& Wi = K.Winv;
          const bool complex = tensor::rep_basis(aug.factors[static_cast<std::size_t>(part.factor)], part.kind, part.charge).complex;
          const std::size_t d = static_cast<std::size_t>(dim_[l]);
          std::vector<std::vector<std::uint64_t>> M(d, std::vector<std::uint64_t>(d, 0)), mw(d, std::vector<std::uint64_t>(d, 0)),
              out(d, std::vector<std::uint64_t>(d, 0));
          for (std::size_t i = 0; i < d; ++i)
            for (std::size_t j = 0; j < d; ++j) M[i][j] = complex ? m[j][i] : f.neg(m[i][j]);
          for (std::size_t k = 0; k < d; ++k)  // mw = M W^-T
            for (std::size_t l2 = 0; l2 < d; ++l2)
              if (M[k][l2])
                for (std::size_t j = 0; j < d; ++j) mw[k][j] = f.add(mw[k][j], f.mul(M[k][l2], Wi[j][l2]));
          for (std::size_t k = 0; k < d; ++k)  // out = W^T mw
            for (std::size_t i = 0; i < d; ++i)
              if (W[k][i])
                for (std::size_t j = 0; j < d; ++j) out[i][j] = f.add(out[i][j], f.mul(W[k][i], mw[k][j]));
          m = std::move(out);
        }
      }
    }
    if (!acts) continue;
    gens_[c] = std::move(g);
    auto& form = inv_form_[c];  // g^{AB} modulo p, once (measured SU(2) L12: converting it per row was a third of the setup)
    form.assign(static_cast<std::size_t>(n), std::vector<std::uint64_t>(static_cast<std::size_t>(n), 0));
    for (int A = 0; A < n; ++A)
      for (int B = 0; B < n; ++B) form[static_cast<std::size_t>(A)][static_cast<std::size_t>(B)] = f.from_qi(cas.inverse_form(c).at(A, B));
    ops_.push_back(Op{c, false});
    if (cas.pfaffian_rank(c) > 0) ops_.push_back(Op{c, true});
    // 2026-12-02, build n24: the square of the cubic Casimir, where the open letters need it (open_operators.h)
    if (cas.cubic(c) && !std::getenv("MQM_NO_CUBIC")) {
      static std::mutex lock;
      static std::map<std::string, bool> needed;  // per open content of the factor (the decomposition is not free)
      std::string key = std::to_string(c) + '|' + aug.model_name + '|' + std::to_string(cas.census()[c].n) + '|' +
                        std::to_string(aug.restrictions.size());
      for (const auto& F : aug.factors) key += '|' + F.name + std::to_string(F.n);
      for (std::size_t l = 0; l < nl; ++l) {
        const auto& part = aug.letters[first_open + l].rep.parts[0];
        key += '|' + std::to_string(part.factor) + ':' + std::to_string(static_cast<int>(part.kind)) + ':' + part.charge.str() +
               (fermion_[l] ? 'f' : 'b') + std::to_string(counts[l]);
      }
      bool need = false, known = false;
      {
        const std::lock_guard<std::mutex> hold(lock);
        const auto it = needed.find(key);
        if (it != needed.end()) need = it->second, known = true;
      }
      if (!known) {
        std::vector<group::LetterRep> reps;
        for (const auto& l : aug.letters) reps.push_back(l.rep);
        group::SectorSpaces spaces(aug.factors, reps, aug.restrictions);
        std::vector<int> all(aug.letters.size(), 0);
        for (std::size_t l = 0; l < nl; ++l) all[first_open + l] = counts[l];
        std::vector<std::pair<exact::Rational, exact::Rational>> seen;
        for (const auto& [sigma, mult] : spaces.decompose(all)) {
          (void)mult;
          const exact::Rational e2 = cas.eigenvalue(c, sigma), e6 = cas.cubic_square_eigenvalue(c, sigma);
          for (const auto& [a2, a6] : seen)
            if (a2 == e2 && !(a6 == e6)) need = true;
          seen.emplace_back(e2, e6);
        }
        const std::lock_guard<std::mutex> hold(lock);
        needed[key] = need;
      }
      if (need) {
        auto& d3 = cubic_form_[c];
        const auto& exact_d = cas.cubic_form(c);
        d3.resize(exact_d.size());
        for (std::size_t q = 0; q < exact_d.size(); ++q) d3[q] = f.from_qi(exact_d[q]);
        ops_.push_back(Op{c, false, true});
      }
    }
  }
}

// Row beta of C3 = sum_{A,B,C} d^{ABC} D_A D_B D_C: e_beta^T D_A, then D_B, the sums over (A, B) per C, then D_C
const OpenOperators::Row& OpenOperators::cubic_row(std::size_t factor, const Open& beta) {
  auto& memo = cubic_rows_[factor];
  const auto it = memo.find(beta);
  if (it != memo.end()) return it->second;
  const modp::Fp& f = *f_;
  const std::size_t n = static_cast<std::size_t>(cas_->generator_count(factor));
  const std::vector<std::uint64_t>& d3 = cubic_form_.at(factor);
  const auto times = [&](const std::map<Open, std::uint64_t>& v, std::size_t A) {
    std::map<Open, std::uint64_t> out;
    for (const auto& [gamma, x] : v)
      for (const auto& [alpha, w] : d_row(static_cast<int>(A), factor, gamma)) {
        auto& slot = out[alpha];
        slot = f.add(slot, f.mul(x, w));
      }
    return out;
  };
  const std::map<Open, std::uint64_t> unit{{beta, 1}};
  std::vector<std::map<Open, std::uint64_t>> per_c(n);
  for (std::size_t A = 0; A < n; ++A) {
    const auto xa = times(unit, A);
    if (xa.empty()) continue;
    for (std::size_t B = 0; B < n; ++B) {
      bool any = false;
      for (std::size_t C = 0; C < n && !any; ++C) any = d3[(A * n + B) * n + C] != 0;
      if (!any) continue;
      const auto xab = times(xa, B);
      if (xab.empty()) continue;
      for (std::size_t C = 0; C < n; ++C) {
        const std::uint64_t d = d3[(A * n + B) * n + C];
        if (!d) continue;
        for (const auto& [alpha, x] : xab) {
          auto& slot = per_c[C][alpha];
          slot = f.add(slot, f.mul(d, x));
        }
      }
    }
  }
  std::map<Open, std::uint64_t> acc;
  for (std::size_t C = 0; C < n; ++C) {
    if (per_c[C].empty()) continue;
    for (const auto& [alpha, x] : times(per_c[C], C)) {
      auto& slot = acc[alpha];
      slot = f.add(slot, x);
    }
  }
  Row row;
  for (auto& [alpha, w] : acc)
    if (w) row.emplace_back(alpha, w);
  ++built_;
  return memo.emplace(beta, std::move(row)).first->second;
}

// C3 v = sum_{A,B,C} d^{ABC} D_A D_B D_C v: D_C v, then D_B, the sums over (B, C) per A, then D_A
std::map<OpenOperators::Open, std::uint64_t> OpenOperators::cubic_col(std::size_t factor, const std::map<Open, std::uint64_t>& v) {
  const modp::Fp& f = *f_;
  const std::size_t n = static_cast<std::size_t>(cas_->generator_count(factor));
  const std::vector<std::uint64_t>& d3 = cubic_form_.at(factor);
  std::vector<std::map<Open, std::uint64_t>> per_a(n);
  for (std::size_t C = 0; C < n; ++C) {
    const auto yc = d_col(static_cast<int>(C), factor, v);
    if (yc.empty()) continue;
    for (std::size_t B = 0; B < n; ++B) {
      bool any = false;
      for (std::size_t A = 0; A < n && !any; ++A) any = d3[(A * n + B) * n + C] != 0;
      if (!any) continue;
      const auto ybc = d_col(static_cast<int>(B), factor, yc);
      if (ybc.empty()) continue;
      for (std::size_t A = 0; A < n; ++A) {
        const std::uint64_t d = d3[(A * n + B) * n + C];
        if (!d) continue;
        for (const auto& [alpha, x] : ybc) {
          auto& slot = per_a[A][alpha];
          slot = f.add(slot, f.mul(d, x));
        }
      }
    }
  }
  std::map<Open, std::uint64_t> acc;
  for (std::size_t A = 0; A < n; ++A) {
    if (per_a[A].empty()) continue;
    for (const auto& [alpha, x] : d_col(static_cast<int>(A), factor, per_a[A])) {
      auto& slot = acc[alpha];
      slot = f.add(slot, x);
    }
  }
  for (auto it = acc.begin(); it != acc.end();) it = it->second ? std::next(it) : acc.erase(it);
  return acc;
}

// Row beta of D_A: D_A x^alpha = sum over each occurrence of y in alpha and every c of G[y][c] x^(alpha, y -> c) (in
// place: a fermion's sign of sorting c into place), so x^beta comes from alpha = beta with one c replaced by y, with
// weight (occurrences of y in alpha) G[y][c] for a boson, and G[y][c] with that sign for a fermion (y not already in beta).
const OpenOperators::Row& OpenOperators::d_row(int A, std::size_t factor, const Open& beta) {
  auto& memo = d_rows_[{factor, A}];
  const auto it = memo.find(beta);
  if (it != memo.end()) return it->second;
  const modp::Fp& f = *f_;
  const auto& G = gens_.at(factor)[static_cast<std::size_t>(A)];
  std::map<Open, std::uint64_t> acc;
  for (std::size_t l = 0; l < beta.size(); ++l) {
    if (G[l].empty()) continue;
    const std::vector<int>& s = beta[l];
    for (std::size_t i = 0; i < s.size(); ++i) {
      if (!fermion_[l] && i > 0 && s[i] == s[i - 1]) continue;  // a boson: each distinct c once (weights count y)
      const int c = s[i];
      for (int y = 0; y < dim_[l]; ++y) {
        const std::uint64_t g = G[l][static_cast<std::size_t>(y)][static_cast<std::size_t>(c)];
        if (!g) continue;
        std::vector<int> t = s;
        t[i] = y;
        std::uint64_t w = g;
        if (fermion_[l]) {
          if (y != c && std::find(s.begin(), s.end(), y) != s.end()) continue;
          std::size_t between = 0;  // elements of beta other than c strictly between c and y: the sorting sign
          for (std::size_t j = 0; j < s.size(); ++j)
            if (j != i && ((s[j] > std::min(c, y)) && (s[j] < std::max(c, y)))) ++between;
          if (between % 2) w = f.neg(w);
        } else {
          std::sort(t.begin(), t.end());
          const auto occurrences = static_cast<std::uint64_t>(std::count(t.begin(), t.end(), y));
          w = f.mul(w, occurrences);
        }
        std::sort(t.begin(), t.end());
        Open alpha = beta;
        alpha[l] = std::move(t);
        auto& slot = acc[alpha];
        slot = f.add(slot, w);
      }
    }
  }
  Row row;
  for (auto& [alpha, w] : acc)
    if (w) row.emplace_back(alpha, w);
  ++built_;
  return memo.emplace(beta, std::move(row)).first->second;
}

std::vector<std::pair<Monomial, std::uint64_t>> OpenOperators::neighbours(std::size_t op, const Monomial& q) {
  const modp::Fp& f = *f_;
  const Open beta(q.comps.begin() + static_cast<std::ptrdiff_t>(first_open_), q.comps.end());
  auto& memo = rows_[op];
  auto it = memo.find(beta);
  if (it == memo.end()) {
    const Op& o = ops_[op];
    // a row vector over the open monomials, times one derivation: v D = sum_gamma v[gamma] row_D(gamma)
    const auto times = [&](const std::map<Open, std::uint64_t>& v, int A) {
      std::map<Open, std::uint64_t> out;
      for (const auto& [gamma, x] : v)
        for (const auto& [alpha, w] : d_row(A, o.factor, gamma)) {
          auto& slot = out[alpha];
          slot = f.add(slot, f.mul(x, w));
        }
      return out;
    };
    std::map<Open, std::uint64_t> acc;
    const auto add = [&](const std::map<Open, std::uint64_t>& v, std::uint64_t scale) {
      for (const auto& [alpha, x] : v) {
        auto& slot = acc[alpha];
        slot = f.add(slot, f.mul(scale, x));
      }
    };
    const std::map<Open, std::uint64_t> unit{{beta, 1}};
    const int n = cas_->generator_count(o.factor);
    if (o.cubic) {  // (C3)^2: row beta of C3, then C3 on each of its monomials
      const Row first = cubic_row(o.factor, beta);  // (a copy: the memo grows below)
      for (const auto& [gamma, x] : first)
        for (const auto& [alpha, w] : cubic_row(o.factor, gamma)) {
          auto& slot = acc[alpha];
          slot = f.add(slot, f.mul(x, w));
        }
    } else if (!o.pfaffian) {  // sum_{A,B} g^{AB} D_A D_B: row beta of D_A, then D_B
      std::vector<std::map<Open, std::uint64_t>> first(static_cast<std::size_t>(n));
      for (int A = 0; A < n; ++A) first[static_cast<std::size_t>(A)] = times(unit, A);
      for (int A = 0; A < n; ++A)
        for (int B = 0; B < n; ++B) {
          const std::uint64_t g = inv_form_.at(o.factor)[static_cast<std::size_t>(A)][static_cast<std::size_t>(B)];
          if (g && !first[static_cast<std::size_t>(A)].empty()) add(times(first[static_cast<std::size_t>(A)], B), g);
        }
    } else {  // (1 / r!) sum over matchings, with their signs, of the products in every order
      const int r = cas_->pfaffian_rank(o.factor), d2 = 2 * r;
      std::vector<std::pair<std::vector<std::pair<int, int>>, int>> ms;
      std::function<void(std::vector<int>&, std::vector<std::pair<int, int>>&, int)> match =
          [&](std::vector<int>& left, std::vector<std::pair<int, int>>& cur, int sign) {
            if (left.empty()) {
              ms.emplace_back(cur, sign);
              return;
            }
            const int a = left[0];
            for (std::size_t j = 1; j < left.size(); ++j) {
              std::vector<int> rest;
              for (std::size_t k = 1; k < left.size(); ++k)
                if (k != j) rest.push_back(left[k]);
              cur.emplace_back(a, left[j]);
              match(rest, cur, (j - 1) % 2 ? -sign : sign);
              cur.pop_back();
            }
          };
      std::vector<int> all(static_cast<std::size_t>(d2));
      for (int a = 0; a < d2; ++a) all[static_cast<std::size_t>(a)] = a;
      std::vector<std::pair<int, int>> cur;
      match(all, cur, 1);
      std::uint64_t inv_fact = 1;
      for (int k = 2; k <= r; ++k) inv_fact = f.mul(inv_fact, f.inv(static_cast<std::uint64_t>(k)));
      for (const auto& [pairs, sign] : ms) {
        std::vector<int> order(static_cast<std::size_t>(r));
        for (int k = 0; k < r; ++k) order[static_cast<std::size_t>(k)] = k;
        do {
          std::map<Open, std::uint64_t> v = unit;
          for (const int k : order) {
            const auto& p = pairs[static_cast<std::size_t>(k)];
            v = times(v, Casimirs::pair_index(d2, p.first, p.second));
            if (v.empty()) break;
          }
          if (!v.empty()) add(v, sign > 0 ? inv_fact : f.neg(inv_fact));
        } while (std::next_permutation(order.begin(), order.end()));
      }
    }
    std::vector<std::pair<Open, std::uint64_t>> row;
    for (auto& [alpha, w] : acc)
      if (w) row.emplace_back(alpha, w);
    it = memo.emplace(beta, std::move(row)).first;
  }
  std::vector<std::pair<Monomial, std::uint64_t>> out;
  for (const auto& [alpha, w] : it->second) {
    Monomial m = q;
    for (std::size_t l = 0; l < alpha.size(); ++l) m.comps[first_open_ + l] = alpha[l];
    out.emplace_back(std::move(m), w);
  }
  return out;
}

}  // namespace mqm::plan

namespace mqm::plan {

std::map<OpenOperators::Open, std::uint64_t> OpenOperators::d_col(int A, std::size_t factor,
                                                                 const std::map<Open, std::uint64_t>& v) {
  const modp::Fp& f = *f_;
  const auto& G = gens_.at(factor)[static_cast<std::size_t>(A)];
  std::map<Open, std::uint64_t> out;
  for (const auto& [alpha, x] : v) {
    if (!x) continue;
    for (std::size_t l = 0; l < alpha.size(); ++l) {
      if (G[l].empty()) continue;
      const std::vector<int>& s = alpha[l];
      for (std::size_t i = 0; i < s.size(); ++i) {
        if (!fermion_[l] && i > 0 && s[i] == s[i - 1]) continue;  // a boson: each distinct y once, times its occurrences
        const int y = s[i];
        std::uint64_t occ = 1;
        if (!fermion_[l]) occ = static_cast<std::uint64_t>(std::count(s.begin(), s.end(), y));
        const auto& row = G[l][static_cast<std::size_t>(y)];
        for (int c = 0; c < dim_[l]; ++c) {
          const std::uint64_t g = row[static_cast<std::size_t>(c)];
          if (!g) continue;
          std::uint64_t w = f.mul(f.mul(g, occ), x);
          std::vector<int> t = s;
          if (fermion_[l]) {
            if (c != y && std::find(s.begin(), s.end(), c) != s.end()) continue;
            std::size_t between = 0;  // elements other than y strictly between y and c: the sign of sorting c into place
            for (std::size_t j = 0; j < s.size(); ++j)
              if (j != i && s[j] > std::min(c, y) && s[j] < std::max(c, y)) ++between;
            if (between % 2) w = f.neg(w);
          }
          t[i] = c;
          std::sort(t.begin(), t.end());
          Open beta = alpha;
          beta[l] = std::move(t);
          auto& slot = out[beta];
          slot = f.add(slot, w);
        }
      }
    }
  }
  for (auto it = out.begin(); it != out.end();) it = it->second ? std::next(it) : out.erase(it);
  return out;
}

std::map<OpenOperators::Open, std::uint64_t> OpenOperators::apply(std::size_t op, const std::map<Open, std::uint64_t>& v) {
  const modp::Fp& f = *f_;
  const Op& o = ops_[op];
  std::map<Open, std::uint64_t> acc;
  const auto add = [&](const std::map<Open, std::uint64_t>& w, std::uint64_t scale) {
    for (const auto& [alpha, x] : w) {
      auto& slot = acc[alpha];
      slot = f.add(slot, f.mul(scale, x));
    }
  };
  const int n = cas_->generator_count(o.factor);
  if (o.cubic) {  // (C3)^2
    return cubic_col(o.factor, cubic_col(o.factor, v));
  } else if (!o.pfaffian) {  // sum_{A,B} g^{AB} D_A D_B
    std::vector<std::map<Open, std::uint64_t>> first(static_cast<std::size_t>(n));
    for (int B = 0; B < n; ++B) first[static_cast<std::size_t>(B)] = d_col(B, o.factor, v);
    for (int A = 0; A < n; ++A)
      for (int B = 0; B < n; ++B) {
        const std::uint64_t g = inv_form_.at(o.factor)[static_cast<std::size_t>(A)][static_cast<std::size_t>(B)];
        if (g && !first[static_cast<std::size_t>(B)].empty()) add(d_col(A, o.factor, first[static_cast<std::size_t>(B)]), g);
      }
  } else {  // (1 / r!) sum over matchings, with their signs, of the products in every order
    const int r = cas_->pfaffian_rank(o.factor), d2 = 2 * r;
    std::vector<std::pair<std::vector<std::pair<int, int>>, int>> ms;
    std::function<void(std::vector<int>&, std::vector<std::pair<int, int>>&, int)> match =
        [&](std::vector<int>& left, std::vector<std::pair<int, int>>& cur, int sign) {
          if (left.empty()) {
            ms.emplace_back(cur, sign);
            return;
          }
          const int a = left[0];
          for (std::size_t j = 1; j < left.size(); ++j) {
            std::vector<int> rest;
            for (std::size_t k = 1; k < left.size(); ++k)
              if (k != j) rest.push_back(left[k]);
            cur.emplace_back(a, left[j]);
            match(rest, cur, (j - 1) % 2 ? -sign : sign);
            cur.pop_back();
          }
        };
    std::vector<int> all(static_cast<std::size_t>(d2));
    for (int a = 0; a < d2; ++a) all[static_cast<std::size_t>(a)] = a;
    std::vector<std::pair<int, int>> cur;
    match(all, cur, 1);
    std::uint64_t inv_fact = 1;
    for (int k = 2; k <= r; ++k) inv_fact = f.mul(inv_fact, f.inv(static_cast<std::uint64_t>(k)));
    for (const auto& [pairs, sign] : ms) {
      std::vector<int> order(static_cast<std::size_t>(r));
      for (int k = 0; k < r; ++k) order[static_cast<std::size_t>(k)] = k;
      do {  // the rows' product D_o1 ... D_or, applied to a column from the right
        std::map<Open, std::uint64_t> w = v;
        for (auto k = order.rbegin(); k != order.rend() && !w.empty(); ++k) {
          const auto& p = pairs[static_cast<std::size_t>(*k)];
          w = d_col(Casimirs::pair_index(d2, p.first, p.second), o.factor, w);
        }
        if (!w.empty()) add(w, sign > 0 ? inv_fact : f.neg(inv_fact));
      } while (std::next_permutation(order.begin(), order.end()));
    }
  }
  for (auto it = acc.begin(); it != acc.end();) it = it->second ? std::next(it) : acc.erase(it);
  return acc;
}

}  // namespace mqm::plan
