#include "plan/slot_weights.h"

#include <flint/nmod_mat.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_factor.h>

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <stdexcept>
#include <string>

#include "plan/sectors.h"
#include "tensor/basis.h"

namespace mqm::plan {

namespace {

using Matrix = SlotWeights::Matrix;

Matrix modp_matrix(const modp::Fp& f, const exact::DenseMatrix& G) {
  Matrix m(static_cast<std::size_t>(G.rows), std::vector<std::uint64_t>(static_cast<std::size_t>(G.cols), 0));
  for (int y = 0; y < G.rows; ++y)
    for (int x = 0; x < G.cols; ++x) m[static_cast<std::size_t>(y)][static_cast<std::size_t>(x)] = f.from_qi(G.at(y, x));
  return m;
}

Matrix product(const modp::Fp& f, const Matrix& a, const Matrix& b) {
  Matrix c(a.size(), std::vector<std::uint64_t>(b.empty() ? 0 : b[0].size(), 0));
  for (std::size_t i = 0; i < a.size(); ++i)
    for (std::size_t k = 0; k < b.size(); ++k) {
      const std::uint64_t x = a[i][k];
      if (!x) continue;
      for (std::size_t j = 0; j < b[k].size(); ++j)
        if (b[k][j]) c[i][j] = f.add(c[i][j], f.mul(x, b[k][j]));
    }
  return c;
}

bool diagonal(const Matrix& m) {
  for (std::size_t i = 0; i < m.size(); ++i)
    for (std::size_t j = 0; j < m[i].size(); ++j)
      if (i != j && m[i][j]) return false;
  return true;
}

bool commute(const modp::Fp& f, const Matrix& a, const Matrix& b) { return product(f, a, b) == product(f, b, a); }

// the joint eigenbasis of the matrices H on a d-dimensional space (columns of W), by a random combination's eigenvectors;
// false when a combination does not diagonalize over the field or leaves some H off-diagonal (after a few tries)
bool eigenbasis(const modp::Fp& f, int d, const std::vector<std::pair<std::size_t, Matrix>>& H, std::size_t cartan,
                modp::Rng& rng, Matrix& W, Matrix& Winv, std::vector<std::vector<std::uint64_t>>& wt) {
  for (int attempt = 0; attempt < 8; ++attempt) {
    Matrix h(static_cast<std::size_t>(d), std::vector<std::uint64_t>(static_cast<std::size_t>(d), 0));
    for (const auto& [k, m] : H) {
      (void)k;
      const std::uint64_t t = 1 + rng.below(f.p - 1);
      for (std::size_t i = 0; i < h.size(); ++i)
        for (std::size_t j = 0; j < h.size(); ++j) h[i][j] = f.add(h[i][j], f.mul(t, m[i][j]));
    }
    nmod_mat_t M;
    nmod_mat_init(M, d, d, f.p);
    for (int i = 0; i < d; ++i)
      for (int j = 0; j < d; ++j) nmod_mat_entry(M, i, j) = h[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)];
    nmod_poly_t cp;
    nmod_poly_init(cp, f.p);
    nmod_mat_charpoly(cp, M);
    nmod_poly_factor_t roots;
    nmod_poly_factor_init(roots);
    nmod_poly_roots(roots, cp, 1);
    W.assign(static_cast<std::size_t>(d), std::vector<std::uint64_t>());
    int found = 0;
    for (slong r = 0; r < roots->num && found >= 0; ++r) {
      const std::uint64_t e = f.neg(nmod_poly_get_coeff_ui(roots->p + r, 0));  // the root of the monic x - e
      nmod_mat_t A, N;
      nmod_mat_init_set(A, M);
      for (int i = 0; i < d; ++i) nmod_mat_entry(A, i, i) = f.sub(nmod_mat_entry(A, i, i), e);
      nmod_mat_init(N, d, d, f.p);
      const slong k = nmod_mat_nullspace(N, A);
      if (k != roots->exp[r]) {
        found = -1;  // not diagonalizable over the field
      } else {
        for (slong j = 0; j < k; ++j, ++found)
          for (int i = 0; i < d; ++i) W[static_cast<std::size_t>(i)].push_back(nmod_mat_entry(N, i, j));
      }
      nmod_mat_clear(N);
      nmod_mat_clear(A);
    }
    nmod_poly_factor_clear(roots);
    nmod_poly_clear(cp);
    nmod_mat_clear(M);
    if (found != d) continue;
    nmod_mat_t Wm, Wi;
    nmod_mat_init(Wm, d, d, f.p);
    nmod_mat_init(Wi, d, d, f.p);
    for (int i = 0; i < d; ++i)
      for (int j = 0; j < d; ++j) nmod_mat_entry(Wm, i, j) = W[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)];
    const int ok = nmod_mat_inv(Wi, Wm);
    Winv.assign(static_cast<std::size_t>(d), std::vector<std::uint64_t>(static_cast<std::size_t>(d), 0));
    for (int i = 0; i < d; ++i)
      for (int j = 0; j < d; ++j) Winv[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] = nmod_mat_entry(Wi, i, j);
    nmod_mat_clear(Wi);
    nmod_mat_clear(Wm);
    if (!ok) continue;
    // every Cartan generator diagonal in the new basis (else two weights shared an eigenvalue of the combination)
    wt.assign(static_cast<std::size_t>(d), std::vector<std::uint64_t>(cartan, 0));
    bool good = true;
    for (const auto& [k, m] : H) {
      const Matrix D = product(f, Winv, product(f, m, W));
      if (!diagonal(D)) {
        good = false;
        break;
      }
      for (std::size_t w = 0; w < D.size(); ++w) wt[w][k] = D[w][w];
    }
    if (!good) continue;
    // The weight vectors in an order every prime shares (the characteristic polynomial's roots come in an order of the
    // field's): by their weights lifted to exact numbers (as SlotWeights::lift: i times a rational, or a rational, of
    // denominator dividing 60), each weight space's null-space basis kept in its order (canonical: reduced echelon form
    // of a space defined over the rationals). Recorded probe monomials then name the same functionals at every prime
    // (measured SU(3) L10: without it the probe book failed on every weight sector at every later prime -- "singular" or
    // "image moved" -- and each was searched afresh, ~13 s per prime).
    const auto centered = [&](std::uint64_t y) {
      return y > f.p / 2 ? -static_cast<std::int64_t>(f.p - y) : static_cast<std::int64_t>(y);
    };
    constexpr std::int64_t kDen = 60, kBound = 1 << 20;
    std::vector<std::vector<std::int64_t>> key(static_cast<std::size_t>(d));
    for (std::size_t w = 0; w < key.size(); ++w)
      for (const auto& [k, m] : H) {
        (void)m;
        const std::uint64_t x = wt[w][k];
        const std::int64_t a = centered(f.mul(f.mul(x, f.neg(f.i)), kDen)), b = centered(f.mul(x, kDen));
        if (a > -kBound && a < kBound) key[w].push_back(0), key[w].push_back(a);
        else if (b > -kBound && b < kBound) key[w].push_back(1), key[w].push_back(b);
        else key[w].push_back(2), key[w].push_back(static_cast<std::int64_t>(x));
      }
    std::vector<std::size_t> ord(static_cast<std::size_t>(d));
    for (std::size_t w = 0; w < ord.size(); ++w) ord[w] = w;
    std::stable_sort(ord.begin(), ord.end(), [&](std::size_t x, std::size_t y) { return key[x] < key[y]; });
    Matrix W2 = W, Winv2 = Winv;
    std::vector<std::vector<std::uint64_t>> wt2 = wt;
    for (std::size_t n = 0; n < ord.size(); ++n) {
      for (std::size_t i = 0; i < W.size(); ++i) W2[i][n] = W[i][ord[n]];
      Winv2[n] = Winv[ord[n]];
      wt2[n] = wt[ord[n]];
    }
    W = std::move(W2), Winv = std::move(Winv2), wt = std::move(wt2);
    return true;
  }
  return false;
}

}  // namespace

SlotWeights::SlotWeights(const modp::Fp& f, const Plan& plan, const Casimirs& cas, std::uint64_t seed)
    : f_(&f), plan_(&plan), cas_(&cas), seed_(seed) {
  std::map<std::size_t, group::RepKind>& best_of = best_of_;  // per census factor: its largest kind
  // per census factor with generators: its Cartan generators, found on its largest kind among the plan's letters
  // (a faithful one: a charge kind is never used)
  for (std::size_t c = 0; c < cas.census().size(); ++c) {
    const int n = cas.generator_count(c);
    if (n == 0) continue;
    int best_dim = 0;
    group::RepKind best{};
    for (std::size_t L = 0; L < plan.letters.size(); ++L) {
      const std::vector<int> dims = letter_dims(plan, static_cast<int>(L));
      const auto& parts = plan.letters[L].rep.parts;
      for (std::size_t k = 0; k < parts.size(); ++k)
        if (parts[k].factor == cas.parent(c) && parts[k].kind != group::RepKind::charge && dims[k] > best_dim)
          best_dim = dims[k], best = parts[k].kind;
    }
    if (best_dim == 0) continue;
    const group::FactorLie lie = group::lie_data(cas.census()[c]);
    const int rank = lie.rank + lie.abelian;
    std::vector<Matrix> G;
    for (const auto& g : cas.generators(c, best)) G.push_back(modp_matrix(f, g));
    std::vector<int> pick;
    for (int A = 0; A < n && static_cast<int>(pick.size()) < rank; ++A)  // diagonal ones (a Cartan basis) first
      if (diagonal(G[static_cast<std::size_t>(A)])) pick.push_back(A);
    if (static_cast<int>(pick.size()) < rank) {  // else a greedy commuting set (so(d)'s J_12, J_34, ...)
      pick.clear();
      for (int A = 0; A < n && static_cast<int>(pick.size()) < rank; ++A) {
        bool ok = true;
        for (int B : pick) ok = ok && commute(f, G[static_cast<std::size_t>(A)], G[static_cast<std::size_t>(B)]);
        if (ok) pick.push_back(A);
      }
    }
    if (static_cast<int>(pick.size()) < rank) {
      // 2026-11-30: the same greedy set from the last generator back. On the adjoint of su(n), n >= 4, no
      // generator is diagonal and the forward greedy takes T_(01) and T_(23) and then finds no basis element commuting
      // with both (2 of rank 3 at SU(4)); the last n - 1 generators of su(n) are its diagonal Cartan (tensor/basis.h),
      // which commute on every representation. Any rank-dimensional abelian subalgebra of a compact Lie algebra is a
      // Cartan subalgebra. Taken only where both earlier rules fall short, so SU(2), SU(3) and Spin(d) are unchanged.
      std::vector<int> back;
      for (int A = n - 1; A >= 0 && static_cast<int>(back.size()) < rank; --A) {
        bool ok = true;
        for (int B : back) ok = ok && commute(f, G[static_cast<std::size_t>(A)], G[static_cast<std::size_t>(B)]);
        if (ok) back.push_back(A);
      }
      if (static_cast<int>(back.size()) == rank) {
        std::sort(back.begin(), back.end());
        pick = std::move(back);
      }
    }
    if (static_cast<int>(pick.size()) != rank)
      throw std::runtime_error("slot_weights: census factor " + cas.census()[c].name + " has " + std::to_string(pick.size()) +
                               " commuting generators among its basis, rank " + std::to_string(rank));
    offset_[c] = cartan_;
    cartan_ += static_cast<std::size_t>(rank);
    cartan_of_[c] = std::move(pick);
    best_of[c] = best;
  }
  // per census factor: the inverse of its Cartan's trace form on its largest kind, from the lifted weights there
  for (const auto& [c, pick] : cartan_of_) {
    const std::size_t off = offset_.at(c), n = pick.size();
    const Kind& K = kind(index(cas.parent(c), best_of.at(c)));
    std::vector<double> B(n * n, 0.0);
    bool ok = n > 0;
    for (const auto& w : K.weight) {
      std::vector<double> r(n);
      for (std::size_t a = 0; a < n && ok; ++a) ok = lift(w[off + a], r[a]);
      for (std::size_t a = 0; a < n && ok; ++a)
        for (std::size_t b = 0; b < n; ++b) B[a * n + b] += r[a] * r[b];
    }
    // invert by Gauss-Jordan (a positive definite form: the trace form of a faithful compact representation)
    std::vector<double> I(n * n, 0.0);
    for (std::size_t a = 0; a < n; ++a) I[a * n + a] = 1.0;
    for (std::size_t col = 0; col < n && ok; ++col) {
      std::size_t piv = col;
      for (std::size_t r = col; r < n; ++r)
        if (std::abs(B[r * n + col]) > std::abs(B[piv * n + col])) piv = r;
      if (std::abs(B[piv * n + col]) < 1e-12) {
        ok = false;
        break;
      }
      for (std::size_t k = 0; k < n; ++k) std::swap(B[col * n + k], B[piv * n + k]), std::swap(I[col * n + k], I[piv * n + k]);
      const double d = B[col * n + col];
      for (std::size_t k = 0; k < n; ++k) B[col * n + k] /= d, I[col * n + k] /= d;
      for (std::size_t r = 0; r < n; ++r) {
        if (r == col) continue;
        const double m = B[r * n + col];
        if (m == 0.0) continue;
        for (std::size_t k = 0; k < n; ++k) B[r * n + k] -= m * B[col * n + k], I[r * n + k] -= m * I[col * n + k];
      }
    }
    if (ok) forms_.emplace_back(off, n, std::move(I));
  }
}

bool SlotWeights::lift(std::uint64_t x, double& out) const {
  const modp::Fp& f = *f_;
  constexpr std::int64_t D = 60, bound = 1 << 20;  // denominators dividing 60 (halves, thirds, quarters, fifths)
  const auto centered = [&](std::uint64_t y) {
    return y > f.p / 2 ? -static_cast<std::int64_t>(f.p - y) : static_cast<std::int64_t>(y);
  };
  const std::int64_t a = centered(f.mul(f.mul(x, f.neg(f.i)), D));  // x / i (i^-1 = -i)
  if (a > -bound && a < bound) {
    out = static_cast<double>(a) / D;
    return true;
  }
  const std::int64_t b = centered(f.mul(x, D));
  if (b > -bound && b < bound) {
    out = static_cast<double>(b) / D;
    return true;
  }
  return false;
}

double SlotWeights::norm(const std::vector<std::uint64_t>& weight) const {
  double s = 0;
  for (const auto& [off, n, inv] : forms_) {
    std::vector<double> r(n);
    for (std::size_t a = 0; a < n; ++a)
      if (!lift(weight[off + a], r[a])) return -1;
    for (std::size_t a = 0; a < n; ++a)
      for (std::size_t b = 0; b < n; ++b) s += r[a] * inv[a * n + b] * r[b];
  }
  return s;
}

const SlotWeights::Kind& SlotWeights::kind(int i) const {
  if (static_cast<std::size_t>(i) < kind_ptr_.size())
    if (const Kind* k = kind_ptr_[static_cast<std::size_t>(i)].load(std::memory_order_acquire)) return *k;
  const std::lock_guard<std::recursive_mutex> hold(lock_);
  return kinds_[static_cast<std::size_t>(i)];  // a deque: the reference stays valid as kinds are added
}

int SlotWeights::index(int factor, group::RepKind kind) const {
  const std::lock_guard<std::recursive_mutex> hold(lock_);
  const auto key = std::make_pair(factor, static_cast<int>(kind));
  const auto it = index_.find(key);
  if (it != index_.end()) return it->second;
  const modp::Fp& f = *f_;
  const group::GroupFactor& F = plan_->factors[static_cast<std::size_t>(factor)];
  Kind K;
  K.factor = factor;
  K.kind = kind;
  const int d = kind == group::RepKind::charge ? 1 : tensor::rep_basis(F, kind).dim;
  std::vector<std::pair<std::size_t, Matrix>> H;
  if (kind != group::RepKind::charge)
    for (const auto& [c, pick] : cartan_of_) {
      if (cas_->parent(c) != factor) continue;
      const std::vector<exact::DenseMatrix> G = cas_->generators(c, kind);
      for (std::size_t i = 0; i < pick.size(); ++i)
        H.emplace_back(offset_.at(c) + i, modp_matrix(f, G[static_cast<std::size_t>(pick[i])]));
    }
  // a deterministic draw per kind (the same basis whichever block asks first)
  modp::Rng rng(seed_ ^ (0x636172746Eull + 0x9E3779B97F4A7C15ull * static_cast<std::uint64_t>(factor * 64 + static_cast<int>(kind))));
  if (!eigenbasis(f, d, H, cartan_, rng, K.W, K.Winv, K.weight))
    throw std::runtime_error("slot_weights: the Cartan generators of factor " + F.name +
                             " do not diagonalize over the field on a kind of dimension " + std::to_string(d));
  kinds_.push_back(std::move(K));
  const int i = static_cast<int>(kinds_.size()) - 1;
  if (static_cast<std::size_t>(i) < kind_ptr_.size()) kind_ptr_[static_cast<std::size_t>(i)].store(&kinds_.back(), std::memory_order_release);
  index_.emplace(key, i);
  return i;
}

std::vector<std::vector<std::vector<std::uint64_t>>> SlotWeights::letter_weights(const Plan& plan) const {
  std::vector<std::vector<std::vector<std::uint64_t>>> out;
  for (const auto& letter : plan.letters) {
    std::vector<std::vector<std::uint64_t>> w(1, std::vector<std::uint64_t>(cartan_, 0));
    for (const auto& part : letter.rep.parts) {
      const Kind& K = kind(index(part.factor, part.kind));
      std::vector<std::vector<std::uint64_t>> next;
      for (const auto& a : w)
        for (const auto& b : K.weight) {
          std::vector<std::uint64_t> s(cartan_);
          for (std::size_t k = 0; k < s.size(); ++k) s[k] = f_->add(a[k], b[k]);
          next.push_back(std::move(s));
        }
      w = std::move(next);
    }
    out.push_back(std::move(w));
  }
  return out;
}

std::vector<int> SlotWeights::slot_kinds(const Plan& plan, const SectorLayout& lay) const {
  std::vector<int> out(static_cast<std::size_t>(lay.next_label), -1);
  for (const auto& pos : lay.positions) {
    const auto& parts = plan.letters[static_cast<std::size_t>(pos.letter)].rep.parts;
    for (std::size_t k = 0; k < parts.size(); ++k)
      out[static_cast<std::size_t>(pos.labels[k])] = index(parts[k].factor, parts[k].kind);
  }
  return out;
}

void to_weight_basis(const modp::Fp& f, const SlotWeights& sw, const std::vector<int>& slot_kind,
                     std::vector<modp::Tensor>& nodes) {
  for (modp::Tensor& t : nodes)
    for (std::size_t i = 0; i < t.labels.size(); ++i) {
      const int label = t.labels[i];
      if (label < 0 || static_cast<std::size_t>(label) >= slot_kind.size() || slot_kind[static_cast<std::size_t>(label)] < 0)
        continue;
      const auto& Wi = sw.kind(slot_kind[static_cast<std::size_t>(label)]).Winv;
      const std::size_t d = static_cast<std::size_t>(t.dims[i]);
      if (Wi.size() != d) throw std::logic_error("to_weight_basis: a slot leg's dimension differs from its kind's");
      std::size_t outer = 1, inner = 1;
      for (std::size_t j = 0; j < i; ++j) outer *= static_cast<std::size_t>(t.dims[j]);
      for (std::size_t j = i + 1; j < t.dims.size(); ++j) inner *= static_cast<std::size_t>(t.dims[j]);
      std::vector<std::uint64_t> data(t.data.size(), 0);
      for (std::size_t o = 0; o < outer; ++o)
        for (std::size_t c = 0; c < d; ++c) {
          const std::uint64_t* src = &t.data[(o * d + c) * inner];
          bool any = false;
          for (std::size_t x = 0; x < inner && !any; ++x) any = src[x] != 0;
          if (!any) continue;
          for (std::size_t w = 0; w < d; ++w) {
            const std::uint64_t m = Wi[w][c];
            if (!m) continue;
            std::uint64_t* dst = &data[(o * d + w) * inner];
            for (std::size_t x = 0; x < inner; ++x)
              if (src[x]) dst[x] = f.add(dst[x], f.mul(src[x], m));
          }
        }
      t.data = std::move(data);
    }
}

}  // namespace mqm::plan

namespace mqm::plan {

std::vector<std::size_t> SlotWeights::census_with_cartan() const {
  std::vector<std::size_t> out;
  for (const auto& [c, pick] : cartan_of_) {
    (void)pick;
    out.push_back(c);
  }
  return out;
}

const std::vector<double>* SlotWeights::form(std::size_t c) const {
  const std::size_t off = offset_.at(c);
  for (const auto& [o, n, inv] : forms_)
    if (o == off) return &inv;
  return nullptr;
}

const std::vector<std::vector<double>>& SlotWeights::roots(std::size_t c) const {
  const std::lock_guard<std::recursive_mutex> hold(lock_);
  const auto it = roots_.find(c);
  if (it != roots_.end()) return it->second;
  const modp::Fp& f = *f_;
  const std::vector<int>& pick = cartan_of_.at(c);
  const std::size_t off = offset_.at(c), r = pick.size();
  std::vector<Matrix> G;
  for (const auto& g : cas_->generators(c, best_of_.at(c))) G.push_back(modp_matrix(f, g));
  const std::size_t n = G.size(), d = G.empty() ? 0 : G[0].size();
  // n rows of the (d^2 x n) matrix of the generators' entries where it has rank n: the coordinates of a matrix of their
  // span are those rows solved
  nmod_mat_t T, S, Si;
  nmod_mat_init(T, static_cast<slong>(n), static_cast<slong>(d * d), f.p);
  for (std::size_t A = 0; A < n; ++A)
    for (std::size_t i = 0; i < d; ++i)
      for (std::size_t j = 0; j < d; ++j) nmod_mat_entry(T, static_cast<slong>(A), static_cast<slong>(i * d + j)) = G[A][i][j];
  nmod_mat_t E;
  nmod_mat_init_set(E, T);
  nmod_mat_rref(E);
  std::vector<std::size_t> rows;
  for (std::size_t k = 0; k < n; ++k)
    for (std::size_t col = 0; col < d * d; ++col)
      if (nmod_mat_entry(E, static_cast<slong>(k), static_cast<slong>(col))) {
        rows.push_back(col);
        break;
      }
  nmod_mat_clear(E);
  std::vector<std::vector<double>> out;
  if (rows.size() == n && n > 0) {
    nmod_mat_init(S, static_cast<slong>(n), static_cast<slong>(n), f.p);
    nmod_mat_init(Si, static_cast<slong>(n), static_cast<slong>(n), f.p);
    for (std::size_t k = 0; k < n; ++k)
      for (std::size_t A = 0; A < n; ++A) nmod_mat_entry(S, static_cast<slong>(k), static_cast<slong>(A)) = G[A][rows[k] / d][rows[k] % d];
    const int ok = nmod_mat_inv(Si, S);
    std::vector<std::pair<std::size_t, Matrix>> H;
    for (std::size_t i = 0; i < r && ok; ++i) {
      const Matrix& h = G[static_cast<std::size_t>(pick[i])];
      Matrix ad(n, std::vector<std::uint64_t>(n, 0));
      for (std::size_t A = 0; A < n; ++A) {
        const Matrix hg = product(f, h, G[A]), gh = product(f, G[A], h);
        std::vector<std::uint64_t> y(n);
        for (std::size_t k = 0; k < n; ++k) y[k] = f.sub(hg[rows[k] / d][rows[k] % d], gh[rows[k] / d][rows[k] % d]);
        for (std::size_t B = 0; B < n; ++B) {
          std::uint64_t s = 0;
          for (std::size_t k = 0; k < n; ++k) s = f.add(s, f.mul(nmod_mat_entry(Si, static_cast<slong>(B), static_cast<slong>(k)), y[k]));
          ad[B][A] = s;
        }
      }
      H.emplace_back(off + i, std::move(ad));
    }
    Matrix W, Winv;
    std::vector<std::vector<std::uint64_t>> wt;
    modp::Rng rng(seed_ ^ (0x726F6F7473ull + c));
    if (ok && eigenbasis(f, static_cast<int>(n), H, cartan_, rng, W, Winv, wt)) {
      root_bases_[c] = RootBasis{W, Winv};
      for (const auto& w : wt) {
        std::vector<double> a(r);
        bool lifted = true, zero = true;
        for (std::size_t i = 0; i < r && lifted; ++i) {
          lifted = lift(w[off + i], a[i]);
          zero = zero && a[i] == 0.0;
        }
        if (lifted && !zero) out.push_back(std::move(a));
      }
    }
    nmod_mat_clear(Si);
    nmod_mat_clear(S);
  }
  nmod_mat_clear(T);
  return roots_.emplace(c, std::move(out)).first->second;
}

bool SlotWeights::weyl_related(std::size_t c, const std::vector<std::uint64_t>& mu, const std::vector<std::uint64_t>& nu) const {
  const std::size_t off = offset_.at(c), r = cartan_of_.at(c).size();
  std::vector<double> a(r), b(r);
  for (std::size_t i = 0; i < r; ++i)
    if (!lift(mu[off + i], a[i]) || !lift(nu[off + i], b[i])) return false;
  const std::vector<double>* inv = form(c);
  if (!inv) return false;
  const auto dot = [&](const std::vector<double>& x, const std::vector<double>& y) {
    double s = 0;
    for (std::size_t i = 0; i < r; ++i)
      for (std::size_t j = 0; j < r; ++j) s += x[i] * (*inv)[i * r + j] * y[j];
    return s;
  };
  const auto key = [&](const std::vector<double>& x) {
    std::vector<std::int64_t> k(r);
    for (std::size_t i = 0; i < r; ++i) k[i] = std::llround(x[i] * 1e6);
    return k;
  };
  const auto target = key(b);
  std::set<std::vector<std::int64_t>> seen{key(a)};
  if (key(a) == target) return true;
  std::vector<std::vector<double>> queue{a};
  const auto& R = roots(c);
  for (std::size_t q = 0; q < queue.size() && queue.size() < 200000; ++q)
    for (const auto& alpha : R) {
      const double aa = dot(alpha, alpha);
      if (aa == 0.0) continue;
      const double t = 2 * dot(queue[q], alpha) / aa;
      std::vector<double> v = queue[q];
      for (std::size_t i = 0; i < r; ++i) v[i] -= t * alpha[i];
      const auto k = key(v);
      if (k == target) return true;
      if (seen.insert(k).second) queue.push_back(std::move(v));
    }
  return false;
}

std::optional<std::vector<std::uint64_t>> SlotWeights::map_weight(const std::map<std::pair<int, int>, Matrix>& M,
                                                                  bool antilinear,
                                                                  const std::vector<std::uint64_t>& weight) const {
  const modp::Fp& f = *f_;
  std::vector<std::uint64_t> out(cartan_, 0);
  for (const auto& [c, pick] : cartan_of_) {
    const std::size_t off = offset_.at(c), r = pick.size();
    const int F = cas_->parent(c);
    const group::RepKind kd = best_of_.at(c);
    const Kind& K = kind(index(F, kd));
    std::vector<std::uint64_t> w(weight.begin() + static_cast<std::ptrdiff_t>(off),
                                 weight.begin() + static_cast<std::ptrdiff_t>(off + r));
    if (antilinear) {  // conjugation: a real Cartan generator's eigenvalues change sign, an imaginary one's do not
      const std::vector<exact::DenseMatrix> G = cas_->generators(c, kd);
      for (std::size_t i = 0; i < r; ++i) {
        bool re = false, im = false;
        for (const exact::QI& z : G[static_cast<std::size_t>(pick[i])].a) re = re || !z.re().is_zero(), im = im || !z.im().is_zero();
        if (re && im) return std::nullopt;
        if (re) w[i] = f.neg(w[i]);
      }
    }
    const auto m = M.find({F, static_cast<int>(kd)});
    if (m != M.end()) {
      // the linear map L on c's weights: M maps the weight space of nu to that of L nu (read off the weight vectors)
      const std::size_t d = K.W.size();
      std::vector<std::vector<std::uint64_t>> from, to;
      for (std::size_t v = 0; v < d; ++v) {
        std::vector<std::uint64_t> x(d, 0), y(d, 0);
        for (std::size_t i = 0; i < d; ++i)
          for (std::size_t k = 0; k < d; ++k) x[i] = f.add(x[i], f.mul(m->second[i][k], K.W[k][v]));
        for (std::size_t i = 0; i < d; ++i)
          for (std::size_t k = 0; k < d; ++k) y[i] = f.add(y[i], f.mul(K.Winv[i][k], x[k]));
        std::optional<std::vector<std::uint64_t>> img;
        for (std::size_t i = 0; i < d; ++i) {
          if (!y[i]) continue;
          std::vector<std::uint64_t> wi(K.weight[i].begin() + static_cast<std::ptrdiff_t>(off),
                                        K.weight[i].begin() + static_cast<std::ptrdiff_t>(off + r));
          if (img && *img != wi) return std::nullopt;  // M does not preserve the Cartan here
          img = wi;
        }
        if (!img) return std::nullopt;
        from.emplace_back(K.weight[v].begin() + static_cast<std::ptrdiff_t>(off), K.weight[v].begin() + static_cast<std::ptrdiff_t>(off + r));
        to.push_back(*img);
      }
      // L from r independent weights: L = To From^-1 on them
      nmod_mat_t A, B, Ai, L;
      nmod_mat_init(A, static_cast<slong>(r), static_cast<slong>(r), f.p);
      nmod_mat_init(B, static_cast<slong>(r), static_cast<slong>(r), f.p);
      nmod_mat_init(Ai, static_cast<slong>(r), static_cast<slong>(r), f.p);
      nmod_mat_init(L, static_cast<slong>(r), static_cast<slong>(r), f.p);
      std::size_t got = 0;
      for (std::size_t v = 0; v < from.size() && got < r; ++v) {
        for (std::size_t i = 0; i < r; ++i) nmod_mat_entry(A, static_cast<slong>(i), static_cast<slong>(got)) = from[v][i];
        if (static_cast<std::size_t>(nmod_mat_rank(A)) <= got) {
          for (std::size_t i = 0; i < r; ++i) nmod_mat_entry(A, static_cast<slong>(i), static_cast<slong>(got)) = 0;
          continue;
        }
        for (std::size_t i = 0; i < r; ++i) nmod_mat_entry(B, static_cast<slong>(i), static_cast<slong>(got)) = to[v][i];
        ++got;
      }
      const bool ok = got == r && nmod_mat_inv(Ai, A);
      if (ok) nmod_mat_mul(L, B, Ai);
      std::vector<std::uint64_t> img(r, 0);
      for (std::size_t i = 0; i < r && ok; ++i)
        for (std::size_t j = 0; j < r; ++j) img[i] = f.add(img[i], f.mul(nmod_mat_entry(L, static_cast<slong>(i), static_cast<slong>(j)), w[j]));
      nmod_mat_clear(L);
      nmod_mat_clear(Ai);
      nmod_mat_clear(B);
      nmod_mat_clear(A);
      if (!ok) return std::nullopt;
      w = img;
    }
    for (std::size_t i = 0; i < r; ++i) out[off + i] = w[i];
  }
  return out;
}

double SlotWeights::irrep_norm(std::size_t c, const std::vector<int>& dynkin, const std::vector<exact::Rational>& charge) const {
  const std::vector<double>* Q = form(c);
  if (!Q) return -1;
  const group::GroupFactor& g = cas_->census()[c];
  const group::FactorLie L = group::lie_data(g);
  const std::size_t r = static_cast<std::size_t>(L.rank);
  if (r > 0 && L.abelian > 0) return -1;  // semisimple and abelian at once: no single scale
  // (alpha_i, alpha_j) = A_ij d_j with d_j = (alpha_j, alpha_j) / 2: d from A_ij d_j = A_ji d_i along the diagram
  const auto A = [&](std::size_t i, std::size_t j) { return static_cast<double>(L.cartan[i * r + j]); };
  std::vector<double> d(r, 0.0);
  if (r > 0) d[0] = 1;
  for (bool grew = true; grew;) {
    grew = false;
    for (std::size_t i = 0; i < r; ++i)
      for (std::size_t j = 0; j < r; ++j)
        if (d[i] != 0 && d[j] == 0 && A(i, j) != 0) d[j] = A(j, i) * d[i] / A(i, j), grew = true;
  }
  // A^-1 by Gauss-Jordan; (omega_i, omega_k) = (A^-1)_ki d_i
  std::vector<double> M(r * r), I(r * r, 0.0);
  for (std::size_t i = 0; i < r; ++i)
    for (std::size_t j = 0; j < r; ++j) M[i * r + j] = A(i, j);
  for (std::size_t i = 0; i < r; ++i) I[i * r + i] = 1;
  for (std::size_t col = 0; col < r; ++col) {
    std::size_t piv = col;
    for (std::size_t i = col; i < r; ++i)
      if (std::abs(M[i * r + col]) > std::abs(M[piv * r + col])) piv = i;
    for (std::size_t k = 0; k < r; ++k) std::swap(M[col * r + k], M[piv * r + k]), std::swap(I[col * r + k], I[piv * r + k]);
    const double p = M[col * r + col];
    for (std::size_t k = 0; k < r; ++k) M[col * r + k] /= p, I[col * r + k] /= p;
    for (std::size_t i = 0; i < r; ++i) {
      if (i == col || M[i * r + col] == 0) continue;
      const double m = M[i * r + col];
      for (std::size_t k = 0; k < r; ++k) M[i * r + k] -= m * M[col * r + k], I[i * r + k] -= m * I[col * r + k];
    }
  }
  // the standard norm of a weight: Dynkin labels by the inverse Cartan matrix; abelian coordinates (stored times
  // `scale`) as orthonormal
  const auto standard = [&](const std::int32_t* a, double scale) {
    double s = 0;
    for (std::size_t i = 0; i < r; ++i)
      for (std::size_t k = 0; k < r; ++k) s += a[i] * a[k] * I[k * r + i] * d[i];
    for (int b = 0; b < L.abelian; ++b) s += (a[r + static_cast<std::size_t>(b)] / scale) * (a[r + static_cast<std::size_t>(b)] / scale);
    return s;
  };
  // the scale of norm(): the largest kind's largest weight norm, in both coordinates
  const group::RepKind K = best_of_.at(c);
  const group::Weights W = group::weights(g, K);
  double top_standard = 0;
  for (std::size_t w = 0; w < W.multiplicity.size(); ++w)
    top_standard = std::max(top_standard, standard(&W.coords[w * static_cast<std::size_t>(W.width)], static_cast<double>(W.abelian_scale)));
  const std::size_t off = offset_.at(c), n = cartan_of_.at(c).size();
  double top = 0;
  for (const auto& w : kind(index(cas_->parent(c), K)).weight) {
    std::vector<double> x(n);
    bool ok = true;
    for (std::size_t a = 0; a < n && ok; ++a) ok = lift(w[off + a], x[a]);
    if (!ok) return -1;
    double s = 0;
    for (std::size_t a = 0; a < n; ++a)
      for (std::size_t b = 0; b < n; ++b) s += x[a] * (*Q)[a * n + b] * x[b];
    top = std::max(top, s);
  }
  if (top_standard <= 0) return -1;
  std::vector<std::int32_t> a(r + static_cast<std::size_t>(L.abelian), 0);  // the Dynkin labels (the charges below)
  for (std::size_t i = 0; i < r && i < dynkin.size(); ++i) a[i] = dynkin[i];
  double q2 = 0;  // the charges, orthonormal
  for (const auto& q : charge) {
    const double x = std::stod(q.numerator_str()) / std::stod(q.denominator_str());
    q2 += x * x;
  }
  return (standard(a.data(), 1) + q2) * top / top_standard;
}

}  // namespace mqm::plan

namespace mqm::plan {

const SlotWeights::RootBasis& SlotWeights::root_basis(std::size_t c) const {
  const std::lock_guard<std::recursive_mutex> hold(lock_);
  roots(c);  // fills root_bases_ when the adjoint action diagonalizes
  static const RootBasis none;
  const auto it = root_bases_.find(c);
  return it == root_bases_.end() ? none : it->second;
}

}  // namespace mqm::plan
