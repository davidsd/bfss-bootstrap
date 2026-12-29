#include "plan/open_projector.h"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <set>
#include <stdexcept>

#include "plan/monomials.h"
#include "plan/sectors.h"
#include "plan/units.h"
#include "tensor/basis.h"

namespace mqm::plan {

OpenProjector::OpenProjector(const modp::Fp& f, const Plan& plan, const Casimirs& cas, int factor,
                             const std::vector<OpenLetter>& letters, const group::Irrep& lambda, bool real_form)
    : f_(&f), plan_(&plan), letters_(letters), factor_(factor) {
  OpenContent R;
  R.letters = letters;
  aug_ = augmented_plan(plan, R);
  const std::size_t first_open = plan.letters.size();
  std::vector<int> counts;
  for (const OpenLetter& l : letters) {
    if (l.part.factor != factor) throw std::invalid_argument("OpenProjector: an open letter of another factor");
    counts.push_back(l.count);
    fermion_.push_back(l.fermion ? 1 : 0);
  }
  // the invariant form on each open letter's variables: the inverse of its kind's metric (tensor/basis.h: delta, or the
  // inverse trace form on an SU(n) adjoint; the variables transform dually); a non-diagonal one (Sp(n) Omega) is not
  // supported here yet
  for (const OpenLetter& l : letters) {
    const tensor::RepBasis& rb = tensor::rep_basis(plan.factors[static_cast<std::size_t>(factor)], l.part.kind, l.part.charge);
    std::vector<std::uint64_t> d(static_cast<std::size_t>(rb.dim));
    for (int i = 0; i < rb.dim; ++i)
      for (int j = 0; j < rb.dim; ++j) {
        if (i != j && !rb.inverse_metric.at(i, j).is_zero())
          throw std::invalid_argument("OpenProjector: an open letter with a non-diagonal invariant form");
        if (i == j) d[static_cast<std::size_t>(i)] = f.from_qi(exact::QI(rb.inverse_metric.at(i, i)));
      }
    metric_.push_back(std::move(d));
  }
  ops_ = std::make_unique<OpenOperators>(f, aug_, first_open, counts, cas);
  // the irreps of the open letters (characters), lambda's census factors on this plan factor
  std::vector<group::LetterRep> reps;
  for (const auto& l : aug_.letters) reps.push_back(l.rep);
  group::SectorSpaces spaces(aug_.factors, reps, aug_.restrictions);
  std::vector<int> all(aug_.letters.size(), 0);
  for (std::size_t l = 0; l < letters.size(); ++l) all[first_open + l] = letters[l].count;
  std::vector<std::size_t> cs;
  for (std::size_t c = 0; c < cas.census().size(); ++c)
    if (cas.parent(c) == factor) cs.push_back(c);
  const group::Irrep bar = conjugate(cas.census(), lambda);
  const auto same = [&](const group::Irrep& a, const group::Irrep& b) {
    for (std::size_t c : cs)
      if (a.dynkin[c] != b.dynkin[c] || (c < a.charge.size() && c < b.charge.size() && a.charge[c] != b.charge[c])) return false;
    return true;
  };
  std::vector<group::Irrep> kill;
  bool found = false;
  for (const auto& [sigma, mult] : spaces.decompose(all)) {
    irreps_ += static_cast<std::size_t>(mult);
    if (same(sigma, lambda)) {
      found = true;
      continue;
    }
    if (real_form && same(sigma, bar)) continue;
    kill.push_back(sigma);
  }
  if (!found) throw std::invalid_argument("OpenProjector: lambda does not occur in the open letters");
  // eigenvalues per operator, Casimirs first; a step per distinct eigenvalue of an irrep still left
  const auto& ops = ops_->ops();
  const auto value = [&](std::size_t op, const group::Irrep& x) {
    const auto& o = ops[op];
    if (o.cubic) return f.from_qi(exact::QI(cas.cubic_square_eigenvalue(o.factor, x)));  // SU(4) runs, build n24
    return o.pfaffian ? cas.pfaffian_eigenvalue(f, o.factor, x) : f.from_qi(exact::QI(cas.eigenvalue(o.factor, x)));
  };
  std::vector<std::size_t> order;
  for (std::size_t op = 0; op < ops.size(); ++op)
    if (ops[op].quadratic()) order.push_back(op);
  for (std::size_t op = 0; op < ops.size(); ++op)
    if (!ops[op].quadratic()) order.push_back(op);
  std::vector<char> left(kill.size(), 1);
  for (std::size_t op : order) {
    const std::uint64_t el = value(op, lambda);
    std::set<std::uint64_t> taken;
    for (std::size_t s = 0; s < kill.size(); ++s) {
      if (!left[s]) continue;
      const std::uint64_t e = value(op, kill[s]);
      if (e == el) continue;
      if (taken.insert(e).second) steps_.push_back(Step{op, e, f.inv(f.sub(el, e))});
    }
    for (std::size_t s = 0; s < kill.size(); ++s)
      if (left[s] && taken.count(value(op, kill[s]))) left[s] = 0;
  }
  for (char c : left) unseparated_ += c ? 1 : 0;
  // the packed form: dimensions, counts and slot offsets per letter, and each generator's sparse columns
  cas_ = &cas;
  for (std::size_t l = 0; l < letters.size(); ++l) {
    int d = 1;
    for (int x : letter_dims(aug_, static_cast<int>(first_open + l))) d *= x;
    if (d > 32) throw std::invalid_argument("OpenProjector: an open letter of more than 32 components (packed keys)");
    dim_.push_back(d), count_.push_back(letters[l].count), offset_.push_back(static_cast<int>(slots_));
    slots_ += static_cast<std::size_t>(letters[l].count);
  }
  if (slots_ > 25) throw std::invalid_argument("OpenProjector: more than 25 open components (packed keys)");
  for (const auto& o : ops_->ops()) {
    if (sparse_.count(o.factor)) continue;
    auto& per = sparse_[o.factor];
    const int n = cas.generator_count(o.factor);
    per.resize(static_cast<std::size_t>(n));
    for (int A = 0; A < n; ++A) {
      const auto& G = ops_->generator(o.factor, A);
      per[static_cast<std::size_t>(A)].resize(letters.size());
      for (std::size_t l = 0; l < letters.size(); ++l) {
        if (G[l].empty()) continue;
        auto& cols = per[static_cast<std::size_t>(A)][l];
        cols.resize(static_cast<std::size_t>(dim_[l]));
        for (int y = 0; y < dim_[l]; ++y)
          for (int c = 0; c < dim_[l]; ++c)
            if (const std::uint64_t g = G[l][static_cast<std::size_t>(y)][static_cast<std::size_t>(c)]) cols[static_cast<std::size_t>(y)].emplace_back(c, g);
      }
    }
  }
}

OpenProjector::~OpenProjector() = default;

std::uint64_t OpenProjector::weight(const Open& alpha) const {
  const modp::Fp& f = *f_;
  std::uint64_t w = 1;
  for (std::size_t l = 0; l < alpha.size(); ++l) {
    const std::vector<int>& s = alpha[l];
    for (std::size_t i = 0, run = 0; i < s.size(); ++i) {
      w = f.mul(w, metric_[l][static_cast<std::size_t>(s[i])]);
      if (fermion_[l]) continue;
      run = i > 0 && s[i] == s[i - 1] ? run + 1 : 1;
      w = f.mul(w, static_cast<std::uint64_t>(run));
    }
  }
  return w;
}

std::shared_ptr<const OpenProjector::Column> OpenProjector::column(const Open& beta) {
  const std::lock_guard<std::mutex> hold(lock_);
  const auto it = cache_.find(beta);
  if (it != cache_.end()) return it->second;
  const modp::Fp& f = *f_;
  std::map<Open, std::uint64_t> v{{beta, 1}};
  for (const Step& s : steps_) {
    std::map<Open, std::uint64_t> w = ops_->apply(s.op, v);
    for (const auto& [a, x] : v) {
      auto& slot = w[a];
      slot = f.sub(slot, f.mul(s.e, x));
    }
    v.clear();
    for (const auto& [a, x] : w)
      if (x) v.emplace(a, f.mul(x, s.inv));
  }
  auto col = std::make_shared<Column>(v.begin(), v.end());
  cache_.emplace(beta, col);
  return col;
}

std::size_t OpenProjector::columns_built() const {
  const std::lock_guard<std::mutex> hold(lock_);
  return cache_.size();
}

}  // namespace mqm::plan

namespace mqm::plan {

namespace {
using Key = OpenProjector::Key;
inline int slot_get(Key k, std::size_t i) { return static_cast<int>((k >> (5 * i)) & 31u); }
inline Key slot_set(Key k, std::size_t i, int v) {
  const Key mask = Key{31} << (5 * i);
  return (k & ~mask) | (Key(static_cast<unsigned>(v)) << (5 * i));
}
// sort a key vector by key and add equal keys, dropping zeros
void normalize(const modp::Fp& f, std::vector<std::pair<Key, std::uint64_t>>& v) {
  std::sort(v.begin(), v.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
  std::size_t w = 0;
  for (std::size_t i = 0; i < v.size();) {
    Key k = v[i].first;
    std::uint64_t s = 0;
    for (; i < v.size() && v[i].first == k; ++i) s = f.add(s, v[i].second);
    if (s) v[w++] = {k, s};
  }
  v.resize(w);
}
}  // namespace

OpenProjector::Key OpenProjector::pack(const Open& a) const {
  Key k = 0;
  for (std::size_t l = 0; l < a.size(); ++l)
    for (std::size_t i = 0; i < a[l].size(); ++i) k = slot_set(k, static_cast<std::size_t>(offset_[l]) + i, a[l][i]);
  return k;
}

OpenProjector::PVec OpenProjector::d_apply(std::size_t c, int A, const PVec& v) const {
  const modp::Fp& f = *f_;
  const auto& per = sparse_.at(c)[static_cast<std::size_t>(A)];
  PVec out;
  int comp[32];
  for (const auto& [key, x] : v) {
    for (std::size_t l = 0; l < per.size(); ++l) {
      if (per[l].empty()) continue;
      const std::size_t o = static_cast<std::size_t>(offset_[l]), n = static_cast<std::size_t>(count_[l]);
      for (std::size_t i = 0; i < n; ++i) comp[i] = slot_get(key, o + i);
      for (std::size_t i = 0; i < n; ++i) {
        const int y = comp[i];
        if (!fermion_[l] && i > 0 && comp[i - 1] == y) continue;  // a boson: each distinct y once, times its occurrences
        std::uint64_t occ = 1;
        if (!fermion_[l]) {
          occ = 0;
          for (std::size_t j = 0; j < n; ++j) occ += comp[j] == y ? 1 : 0;
        }
        for (const auto& [c2, g] : per[l][static_cast<std::size_t>(y)]) {
          std::uint64_t w = f.mul(f.mul(g, occ), x);
          int t[32];
          for (std::size_t j = 0; j < n; ++j) t[j] = comp[j];
          if (fermion_[l]) {
            bool clash = false;
            std::size_t between = 0;
            for (std::size_t j = 0; j < n; ++j) {
              if (j == i) continue;
              if (comp[j] == c2) clash = true;
              if (comp[j] > std::min(c2, y) && comp[j] < std::max(c2, y)) ++between;
            }
            if (clash) continue;
            if (between % 2) w = f.neg(w);
          }
          t[i] = c2;
          std::sort(t, t + n);
          Key k2 = key;
          for (std::size_t j = 0; j < n; ++j) k2 = slot_set(k2, o + j, t[j]);
          out.emplace_back(k2, w);
        }
      }
    }
  }
  derived_ += static_cast<double>(out.size());
  normalize(f, out);
  return out;
}

OpenProjector::PVec OpenProjector::apply(std::size_t op, const PVec& v) const {
  const modp::Fp& f = *f_;
  const auto& o = ops_->ops()[op];
  PVec acc;
  const int n = cas_->generator_count(o.factor);
  if (o.cubic) {  // SU(4) runs (build n24): (C3)^2, C3 = sum d^{ABC} D_A D_B D_C: D_C, D_B, the sums per A, D_A
    const std::vector<std::uint64_t>& d3 = ops_->cubic_form(o.factor);
    const std::size_t N = static_cast<std::size_t>(n);
    const auto c3 = [&](const PVec& u) {
      std::vector<PVec> per_a(N);
      for (std::size_t C = 0; C < N; ++C) {
        const PVec yc = d_apply(o.factor, static_cast<int>(C), u);
        if (yc.empty()) continue;
        for (std::size_t B = 0; B < N; ++B) {
          bool any = false;
          for (std::size_t A = 0; A < N && !any; ++A) any = d3[(A * N + B) * N + C] != 0;
          if (!any) continue;
          const PVec ybc = d_apply(o.factor, static_cast<int>(B), yc);
          if (ybc.empty()) continue;
          for (std::size_t A = 0; A < N; ++A) {
            const std::uint64_t d = d3[(A * N + B) * N + C];
            if (!d) continue;
            for (const auto& [k, x] : ybc) per_a[A].emplace_back(k, f.mul(d, x));
          }
        }
      }
      PVec out;
      for (std::size_t A = 0; A < N; ++A) {
        if (per_a[A].empty()) continue;
        normalize(f, per_a[A]);
        for (const auto& kx : d_apply(o.factor, static_cast<int>(A), per_a[A])) out.push_back(kx);
      }
      normalize(f, out);
      return out;
    };
    acc = c3(c3(v));
  } else if (!o.pfaffian) {  // sum_{A,B} g^{AB} D_A D_B
    const auto& form = ops_->inverse_form(o.factor);
    std::vector<PVec> first(static_cast<std::size_t>(n));
    std::vector<char> done(static_cast<std::size_t>(n), 0);
    for (int A = 0; A < n; ++A)
      for (int B = 0; B < n; ++B) {
        const std::uint64_t g = form[static_cast<std::size_t>(A)][static_cast<std::size_t>(B)];
        if (!g) continue;
        if (!done[static_cast<std::size_t>(B)]) first[static_cast<std::size_t>(B)] = d_apply(o.factor, B, v), done[static_cast<std::size_t>(B)] = 1;
        if (first[static_cast<std::size_t>(B)].empty()) continue;
        for (const auto& [k, x] : d_apply(o.factor, A, first[static_cast<std::size_t>(B)])) acc.emplace_back(k, f.mul(g, x));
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
        PVec w = v;
        for (auto k = order.rbegin(); k != order.rend() && !w.empty(); ++k) {
          const auto& p = pairs[static_cast<std::size_t>(*k)];
          w = d_apply(o.factor, Casimirs::pair_index(d2, p.first, p.second), w);
        }
        const std::uint64_t s = sign > 0 ? inv_fact : f.neg(inv_fact);
        for (const auto& [k2, x] : w) acc.emplace_back(k2, f.mul(s, x));
      } while (std::next_permutation(order.begin(), order.end()));
    }
  }
  normalize(f, acc);
  return acc;
}

std::uint64_t OpenProjector::packed_weight(Key a) const {
  const modp::Fp& f = *f_;
  std::uint64_t w = 1;
  for (std::size_t l = 0; l < dim_.size(); ++l) {
    const std::size_t o = static_cast<std::size_t>(offset_[l]);
    for (std::size_t i = 0, run = 0; i < static_cast<std::size_t>(count_[l]); ++i) {
      const int c = slot_get(a, o + i);
      w = f.mul(w, metric_[l][static_cast<std::size_t>(c)]);
      if (fermion_[l]) continue;
      run = i > 0 && slot_get(a, o + i - 1) == c ? run + 1 : 1;
      w = f.mul(w, static_cast<std::uint64_t>(run));
    }
  }
  return w;
}

std::uint32_t OpenProjector::index_of(Key a) {
  const auto it = index_.find(a);
  if (it != index_.end()) return it->second;
  const auto i = static_cast<std::uint32_t>(keys_.size());
  keys_.push_back(a);
  acc_.push_back(0);
  touched_.push_back(0);
  return index_.emplace(a, i).first->second;
}

const std::vector<std::pair<std::uint32_t, std::uint64_t>>& OpenProjector::image(std::size_t op, std::uint32_t a) {
  auto& imgs = images_[op];
  auto& done = imaged_[op];
  if (done.size() <= a) done.resize(keys_.size(), 0), imgs.resize(keys_.size());
  if (!done[a]) {
    std::vector<std::pair<std::uint32_t, std::uint64_t>> out;
    for (const auto& [k, x] : apply(op, PVec{{keys_[a], 1}})) out.emplace_back(index_of(k), x);
    if (imgs.size() <= a) imgs.resize(keys_.size());
    if (done.size() <= a) done.resize(keys_.size(), 0);
    imgs[a] = std::move(out);
    done[a] = 1;
  }
  return imgs[a];
}

OpenProjector::PVec OpenProjector::krylov_column(Key b, double& work) {
  const modp::Fp& f = *f_;
  // v as (index, value); each step v <- (Z v - e v) / (e_lambda - e) with Z's cached images, by scatter-add
  std::vector<std::pair<std::uint32_t, std::uint64_t>> v{{index_of(b), 1}}, w;
  std::vector<std::uint32_t> list;
  for (const Step& s : steps_) {
    list.clear();
    const auto add = [&](std::uint32_t i, std::uint64_t x) {
      if (acc_.size() <= i) acc_.resize(keys_.size(), 0), touched_.resize(keys_.size(), 0);
      if (!touched_[i]) touched_[i] = 1, list.push_back(i);
      acc_[i] = f.add(acc_[i], x);
    };
    for (const auto& [j, x] : v) {
      // a copy: image() may grow the cache that holds it
      const std::vector<std::pair<std::uint32_t, std::uint64_t>> img = image(s.op, j);
      work += static_cast<double>(img.size());
      for (const auto& [i, c] : img) add(i, f.mul(x, c));
      add(j, f.neg(f.mul(s.e, x)));
    }
    w.clear();
    for (std::uint32_t i : list) {
      if (acc_[i]) w.emplace_back(i, f.mul(acc_[i], s.inv));
      acc_[i] = 0, touched_[i] = 0;
    }
    std::swap(v, w);
  }
  PVec out;
  for (const auto& [i, x] : v) out.emplace_back(keys_[i], f.mul(x, packed_weight(keys_[i])));
  std::sort(out.begin(), out.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
  return out;
}

std::shared_ptr<const OpenProjector::PackedColumn> OpenProjector::packed_column(Key b) {
  const std::lock_guard<std::mutex> hold(lock_);
  const auto it = packed_.find(b);
  if (it != packed_.end()) return it->second;
  const auto t0 = std::chrono::steady_clock::now();
  const modp::Fp& f = *f_;
  double work = 0;
  PVec v = krylov_column(b, work);
  ++krylov_columns_;
  krylov_work_ += work;
  auto col = std::make_shared<const PackedColumn>(std::move(v));
  seconds_ += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  entries_ += static_cast<double>(col->size());
  return packed_.emplace(b, col).first->second;
}

std::size_t OpenProjector::packed_built() const {
  const std::lock_guard<std::mutex> hold(lock_);
  return packed_.size();
}

}  // namespace mqm::plan

namespace mqm::plan {

bool OpenProjector::pfaffian() const {
  for (const Step& s : steps_)
    if (ops_->ops()[s.op].pfaffian) return true;
  return false;
}

}  // namespace mqm::plan
