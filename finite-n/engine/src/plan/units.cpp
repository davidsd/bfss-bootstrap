#include "plan/units.h"

#include <flint/fmpq.h>
#include <flint/nmod_mat.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <tuple>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>

#include "exact/parallel.h"
#include "plan/factored.h"
#include "plan/moments.h"
#include "plan/open_operators.h"
#include "plan/sectors.h"
#include "tensor/basis.h"
#include "tensor/modp_primitives.h"

namespace mqm::plan {

Plan augmented_plan(const Plan& plan, const OpenContent& R) {
  Plan aug = plan;
  for (std::size_t k = 0; k < R.letters.size(); ++k) {
    PlanLetter l;
    l.name = "#open" + std::to_string(k);
    l.fermion = R.letters[k].fermion;
    l.weight = exact::Rational(0);
    l.rep.parts = {R.letters[k].part};
    l.rep.fermion = R.letters[k].fermion;
    aug.letters.push_back(l);
  }
  for (PlanSymmetry& s : aug.symmetries) {
    if (s.action == SectorAction::other) s.applied = false;  // the candidates are every invariant
    // the open letters are neutral under every symmetry's per-letter data
    if (!s.factor.empty()) s.factor.resize(aug.letters.size(), exact::QI(1));
    if (!s.charge.empty()) s.charge.resize(aug.letters.size(), exact::Rational(0));
  }
  return aug;
}

namespace {

using Open = std::vector<std::vector<int>>;  // per open letter: its components, ascending

// every monomial of one letter: multisets (a boson) or subsets (a fermion) of `count` of its d components
void letter_monomials(int d, int count, bool fermion, std::vector<std::vector<int>>& out) {
  std::vector<int> cur;
  std::function<void(int)> rec = [&](int from) {
    if (static_cast<int>(cur.size()) == count) {
      out.push_back(cur);
      return;
    }
    for (int c = from; c < d; ++c) {
      cur.push_back(c);
      rec(fermion ? c + 1 : c);
      cur.pop_back();
    }
  };
  rec(0);
}

// the left joint kernel {u : u (A_o - e_o) = 0 for every o} on a weight space of the open letters, as reduced rows
std::vector<std::vector<std::uint64_t>> left_kernel(const modp::Fp& f, OpenOperators& ops,
                                                    const std::vector<std::uint64_t>& eig, const std::vector<Open>& space,
                                                    std::size_t first_open) {
  const std::size_t n = space.size(), no = ops.ops().size();
  std::map<Open, std::size_t> index;
  for (std::size_t i = 0; i < n; ++i) index.emplace(space[i], i);
  if (no == 0) {  // nothing acts: every functional
    std::vector<std::vector<std::uint64_t>> id(n, std::vector<std::uint64_t>(n, 0));
    for (std::size_t i = 0; i < n; ++i) id[i][i] = 1;
    return id;
  }
  nmod_mat_t M, N;  // rows of the stacked transposes: (A_o - e_o)^T u = 0
  nmod_mat_init(M, static_cast<slong>(no * n), static_cast<slong>(n), f.p);
  Monomial q;
  for (std::size_t o = 0; o < no; ++o)
    for (std::size_t i = 0; i < n; ++i) {
      q.comps.assign(first_open, {});
      for (const auto& c : space[i]) q.comps.push_back(c);
      for (const auto& [m, w] : ops.neighbours(o, q)) {
        const Open part(m.comps.begin() + static_cast<std::ptrdiff_t>(first_open), m.comps.end());
        const auto it = index.find(part);
        if (it == index.end()) throw std::logic_error("units: an open operator left its weight space");
        auto& e = nmod_mat_entry(M, static_cast<slong>(o * n + it->second), static_cast<slong>(i));
        e = f.add(e, w);
      }
      auto& d = nmod_mat_entry(M, static_cast<slong>(o * n + i), static_cast<slong>(i));
      d = f.sub(d, eig[o]);
    }
  nmod_mat_init(N, static_cast<slong>(n), static_cast<slong>(n), f.p);
  const slong k = nmod_mat_nullspace(N, M);
  nmod_mat_t B;
  nmod_mat_init(B, k, static_cast<slong>(n), f.p);
  for (slong r = 0; r < k; ++r)
    for (std::size_t j = 0; j < n; ++j) nmod_mat_entry(B, r, static_cast<slong>(j)) = nmod_mat_entry(N, static_cast<slong>(j), r);
  nmod_mat_rref(B);
  std::vector<std::vector<std::uint64_t>> out(static_cast<std::size_t>(k), std::vector<std::uint64_t>(n, 0));
  for (slong r = 0; r < k; ++r)
    for (std::size_t j = 0; j < n; ++j) out[static_cast<std::size_t>(r)][j] = nmod_mat_entry(B, r, static_cast<slong>(j));
  nmod_mat_clear(B);
  nmod_mat_clear(N);
  nmod_mat_clear(M);
  return out;
}

// lambda's values of the operators acting on an augmented plan's open letters
std::vector<std::uint64_t> eigenvalues(const modp::Fp& f, const Casimirs& cas, const OpenOperators& ops,
                                       const group::Irrep& lambda) {
  std::vector<std::uint64_t> e;
  for (const auto& o : ops.ops())
    e.push_back(o.cubic ? f.from_qi(exact::QI(cas.cubic_square_eigenvalue(o.factor, lambda)))  // SU(4) runs, build n24
                        : o.pfaffian ? cas.pfaffian_eigenvalue(f, o.factor, lambda)
                                     : f.from_qi(exact::QI(cas.eigenvalue(o.factor, lambda))));
  return e;
}

SlotWeights::Matrix modp_matrix_of(const modp::Fp& f, const exact::DenseMatrix& m) {
  SlotWeights::Matrix out(static_cast<std::size_t>(m.rows), std::vector<std::uint64_t>(static_cast<std::size_t>(m.cols), 0));
  for (int i = 0; i < m.rows; ++i)
    for (int j = 0; j < m.cols; ++j) out[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] = f.from_qi(m.at(i, j));
  return out;
}

bool lexicographic_less(const group::Irrep& a, const group::Irrep& b) {
  if (a.dynkin != b.dynkin) return a.dynkin < b.dynkin;
  for (std::size_t c = 0; c < a.charge.size(); ++c)
    for (std::size_t k = 0; k < a.charge[c].size(); ++k)
      if (!(a.charge[c][k] == b.charge[c][k])) return a.charge[c][k] < b.charge[c][k];
  return false;
}

}  // namespace

std::vector<UnitSymmetry> unit_symmetries(const model::Model& model, const model::ExpandedModel& ex, const Plan& plan) {
  std::vector<UnitSymmetry> out;
  const PlanSymmetry* tw = twisted_symmetry(plan);
  if (tw) out.push_back(UnitSymmetry{tw->name, false, twisted_actions(plan, *tw), tw->twist});
  const std::size_t linear = out.size();
  for (const PlanSymmetry& ps : plan.symmetries) {
    if (!ps.applied || !ps.twist.empty()) continue;
    const model::Symmetry* s = nullptr;
    for (const auto& d : model.symmetries)
      if (d.name == ps.name) s = &d;
    if (!s) continue;
    if (s->kind == model::Symmetry::Kind::antiunitary) {
      // K's own action: letter_actions gives J = K o dagger, each letter's coefficient times its dagger sign
      UnitSymmetry u{ps.name, true, letter_actions(model, ex, plan, *s), {}};
      for (std::size_t L = 0; L < plan.letters.size(); ++L)
        u.letters[L].coefficient = u.letters[L].coefficient * exact::QI(plan.letters[L].dagger_sign);
      if (tw) {  // the product with the twisted C: x' = M_C M_K x, coefficients multiplied, C's twist
        UnitSymmetry p{out[0].name + "*" + ps.name, true, u.letters, tw->twist};
        for (std::size_t L = 0; L < plan.letters.size(); ++L) {
          p.letters[L].coefficient = out[0].letters[L].coefficient * u.letters[L].coefficient;
          for (std::size_t k = 0; k < p.letters[L].parts.size(); ++k) {
            const auto& mc = out[0].letters[L].parts[k];
            const auto& mk = u.letters[L].parts[k];
            if (!mc) continue;
            if (!mk) {
              p.letters[L].parts[k] = mc;
              continue;
            }
            exact::DenseMatrix c(mc->rows, mk->cols);
            for (int i = 0; i < mc->rows; ++i)
              for (int j = 0; j < mk->cols; ++j) {
                exact::QI v;
                for (int t = 0; t < mc->cols; ++t) v += mc->at(i, t) * mk->at(t, j);
                c.at(i, j) = v;
              }
            p.letters[L].parts[k] = std::move(c);
          }
        }
        out.push_back(std::move(u));
        out.push_back(std::move(p));
      } else {
        out.push_back(std::move(u));
      }
    } else if (s->kind == model::Symmetry::Kind::charge_conjugation && ps.action == SectorAction::other) {
      out.insert(out.begin() + static_cast<std::ptrdiff_t>(linear), UnitSymmetry{ps.name, false, letter_actions(model, ex, plan, *s), {}});
    }
  }
  return out;
}

UnitsContext::UnitsContext(const modp::Fp& f, const Plan& plan, const Casimirs& cas, std::uint64_t seed)
    : f_(&f), plan_(&plan), cas_(&cas), seed_(seed), weights_(f, plan, cas, seed) {
  std::vector<group::LetterRep> reps;
  for (const auto& l : plan.letters) reps.push_back(l.rep);
  spaces_ = std::make_unique<group::SectorSpaces>(plan.factors, reps, plan.restrictions);
  twisted_ = twisted_symmetry(plan);
  // lambda-bar's block repeats lambda's when an applied antiunitary maps the one to the other (K0: the conjugation of
  // every irrep). On a subgroup state a non-scalar antiunitary need not: K0 o R(pi) in the (2, 4) plane fixes the charges of
  // the SO(2) blocks (12) and (34), so the blocks at q and -q are different conditions (measured 2026-10-11, ym_torus L6
  // torus, one block per pair: <Cas> >= -|rho|^2 = -5/2 instead of 0). Without a subgroup, or with a scalar antiunitary,
  // one block per pair as before (local/d6-excited).
  pair_conjugates_ = plan.restrictions.empty() ||
                     std::any_of(plan.symmetries.begin(), plan.symmetries.end(), [](const PlanSymmetry& s) {
                       return s.applied && s.kind == model::Symmetry::Kind::antiunitary && s.action == SectorAction::scalar;
                     });
}

std::int64_t UnitsContext::multiplicity(const std::vector<int>& counts, const group::Irrep& lambda) {
  const std::lock_guard<std::mutex> hold(spaces_lock_);
  return spaces_->multiplicity(counts, lambda);
}

bool UnitsContext::representative(const group::Irrep& lambda) const {
  if (!pair_conjugates_) return true;
  return !lexicographic_less(conjugate(cas_->census(), lambda), lambda);
}

using RawPoint = std::vector<std::vector<std::uint64_t>>;  // per content slot of one factor: a vector

// A plan factor's basis of parts, shared by every block of one factor key (the factor, its open letters, lambda on its
// census factors, the functionals' signs, the content): a part's lambda part is linear in its raw tensor, which depends on
// that key alone, so blocks that differ only on other factors take the same parts (and a later step reads each factor's
// values once for all of them). The draws are numbered from the key's seed; each one draws nothing, a part that does
// not join (its raw values in the span of the basis'), or a part that joins. Every block reads that sequence through its
// own cursor, so the parts it takes, and in which order, do not depend on which block drew first or on the threads.
struct FactorBasisState {
  std::mutex lock;
  bool init = false;
  std::uint64_t seed = 0;
  modp::Rng rng{0};                                // the raw points
  std::vector<std::uint64_t> part_seeds;           // the parts, in joining order
  std::vector<std::uint64_t> joined;               // per part: its draw's number
  std::vector<char> status;                        // per draw: 0 nothing drawn, 1 a part not joining, 2 a part joining
  // the draws come in batches, each offered simplest first (fewest internal labels: a member with indices shared
  // between its strings sums over them, and its open tensors fill: measured SU(2) L9, 493,056 nonzero open entries
  // against 4,096); per pending draw its seed (0: nothing drawn)
  std::vector<std::uint64_t> pending;
  std::uint32_t batches = 0;
  std::vector<RawPoint> points;
  std::vector<std::vector<std::uint64_t>> values;  // per part: its raw values at the points
  modp::Echelon ech;
};

std::shared_ptr<FactorBasisState> UnitsContext::factor_basis(const std::string& key) {
  const std::lock_guard<std::mutex> hold(bases_lock_);
  std::shared_ptr<FactorBasisState>& s = bases_[key];
  if (!s) s = std::make_shared<FactorBasisState>();
  return s;
}

const FactorFunctional& UnitsContext::functional(int factor, const std::vector<OpenLetter>& letters,
                                                 const group::Irrep& lambda, bool negate) {
  // the key: the factor, its open letters, lambda on the factor's census factors, the sign of the weight
  std::string key = std::to_string(factor) + (negate ? "-" : "+");
  for (const OpenLetter& l : letters)
    key += "|" + std::to_string(static_cast<int>(l.part.kind)) + (l.fermion ? "f" : "b") + std::to_string(l.count) + "q" +
           l.part.charge.str();
  for (std::size_t c = 0; c < cas_->census().size(); ++c) {
    if (cas_->parent(c) != factor) continue;
    key += "(";
    for (int v : lambda.dynkin[c]) key += std::to_string(v) + ' ';
    for (const auto& q : lambda.charge[c]) key += "q" + q.str();
    key += ")";
  }
  const auto it = functionals_.find(key);
  if (it != functionals_.end()) return it->second;
  const auto t0 = std::chrono::steady_clock::now();
  const modp::Fp& f = *f_;
  FactorFunctional out;
  OpenContent Rf;
  Rf.letters = letters;
  const Plan aug = augmented_plan(*plan_, Rf);
  const std::size_t first_open = plan_->letters.size();
  const auto lw = weights_.letter_weights(aug);
  // the open letters' monomials by weight
  std::vector<std::vector<std::vector<int>>> per(letters.size());
  std::vector<int> counts;
  for (std::size_t l = 0; l < letters.size(); ++l) {
    int d = 1;
    for (int x : letter_dims(aug, static_cast<int>(first_open + l))) d *= x;
    letter_monomials(d, letters[l].count, letters[l].fermion, per[l]);
    counts.push_back(letters[l].count);
  }
  std::map<std::vector<std::uint64_t>, std::vector<Open>> spaces;
  {
    Open cur(letters.size());
    std::vector<std::uint64_t> w(weights_.cartan(), 0);
    std::function<void(std::size_t)> rec = [&](std::size_t l) {
      if (l == letters.size()) {
        spaces[w].push_back(cur);
        if (++out.monomials > (std::size_t{1} << 22))
          throw std::runtime_error("units: a factor's open letters have more than 2^22 monomials");
        return;
      }
      for (const auto& m : per[l]) {
        const std::vector<std::uint64_t> save = w;
        for (int c : m)
          for (std::size_t k = 0; k < w.size(); ++k) w[k] = f.add(w[k], lw[first_open + l][static_cast<std::size_t>(c)][k]);
        cur[l] = m;
        rec(l + 1);
        w = save;
      }
    };
    rec(0);
  }
  OpenOperators ops(f, aug, first_open, counts, *cas_, &weights_);
  const std::vector<std::uint64_t> eig = eigenvalues(f, *cas_, ops, lambda);
  // Weight spaces at the norm of lambda's extremal weights (SlotWeights::irrep_norm: the largest norm among lambda's
  // weights), smallest first: lambda shows at one of them once per copy (or lambda-bar, never both when lambda is
  // complex). Then, as a fallback, every other by norm, largest first (the first where lambda shows is extremal too; the
  // units test checks the fallback is never taken). Measured SU(2) L12: scanning by norm alone tried up to 3,890 weight
  // spaces of irreps larger than lambda, each a kernel, before lambda's (35 s of 42).
  double target = 0;
  bool known = true;
  for (std::size_t c = 0; c < cas_->census().size(); ++c) {
    if (cas_->parent(c) != factor || !weights_.covers(c)) continue;
    const double x = weights_.irrep_norm(c, lambda.dynkin[c], lambda.charge[c]);
    known = known && x >= 0;
    target += x;
  }
  std::vector<std::tuple<int, std::int64_t, std::size_t, std::vector<std::uint64_t>>> order;
  for (const auto& [w, s] : spaces) {
    const double nm = weights_.norm(w);
    const bool at = known && nm >= 0 && std::abs(nm - target) <= 1e-9 * std::max(1.0, target);
    order.emplace_back(at ? 0 : 1, nm < 0 ? 0 : -static_cast<std::int64_t>(std::llround(nm * 1e6)), s.size(), w);
  }
  std::sort(order.begin(), order.end());
  for (const auto& [off, neg_norm, size, w] : order) {
    (void)neg_norm;
    (void)size;
    ++out.tried;
    out.extremal = off == 0;
    if (left_kernel(f, ops, eig, spaces.at(w), first_open).empty()) continue;
    std::vector<std::uint64_t> at = w;
    if (negate)
      for (auto& x : at) x = f.neg(x);
    const auto sp = spaces.find(at);
    if (sp == spaces.end()) throw std::runtime_error("units: the negated weight space of lambda's part is empty");
    const auto rows = left_kernel(f, ops, eig, sp->second, first_open);
    if (rows.empty()) throw std::runtime_error("units: lambda shows on a weight space but not on its negative");
    std::vector<std::size_t> used;  // the support: the monomials some functional reads
    for (std::size_t j = 0; j < sp->second.size(); ++j) {
      bool any = false;
      for (const auto& r : rows) any = any || r[j] != 0;
      if (any) used.push_back(j);
    }
    for (std::size_t j : used) out.support.push_back(sp->second[j]);
    for (const auto& r : rows) {
      std::vector<std::uint64_t> u;
      for (std::size_t j : used) u.push_back(r[j]);
      out.rows.push_back(std::move(u));
    }
    out.weight_space = sp->second.size();
    if (std::getenv("MQM_DEBUG_FUNCTIONAL")) {  // TEMP diagnosis (local/d6-excited)
      std::string line = "functional factor " + std::to_string(factor) + (negate ? " -" : " +") + " lambda";
      for (std::size_t c = 0; c < cas_->census().size(); ++c) {
        if (cas_->parent(c) != factor) continue;
        line += " c" + std::to_string(c) + (weights_.covers(c) ? "[cov]" : "[-]") + "(";
        for (int v : lambda.dynkin[c]) line += std::to_string(v) + " ";
        for (const auto& q : lambda.charge[c]) line += "q" + q.str() + " ";
        line += ")";
      }
      line += " weight";
      for (const auto x : at) {
        const std::uint64_t y = f.mul(x, f.neg(f.i));
        const std::int64_t cy = y > f.p / 2 ? -static_cast<std::int64_t>(f.p - y) : static_cast<std::int64_t>(y);
        line += " " + std::to_string(cy);
      }
      std::fprintf(stderr, "%s, rows %zu\n", line.c_str(), out.rows.size());
    }
    break;
  }
  if (out.rows.empty()) throw std::runtime_error("units: lambda shows on no weight space of a factor's open letters");
  functional_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  return functionals_.emplace(key, std::move(out)).first->second;
}

BlockUnits::BlockUnits(UnitsContext& ctx, const OpenContent& R, const group::Irrep& lambda)
    : ctx_(&ctx), R_(R), lambda_(lambda), bar_(conjugate(ctx.casimirs().census(), lambda)),
      aug_(augmented_plan(ctx.plan(), R)), first_open_(ctx.plan().letters.size()) {
  const modp::Fp& f = ctx.field();
  const Casimirs& cas = ctx.casimirs();
  for (const OpenLetter& l : R.letters) open_counts_.push_back(l.count);
  // a complex lambda whose open content holds lambda-bar: the real form (lambda's part at mu, lambda-bar's at -mu)
  // lambda's part alone, at extremal weights (the complex Hermitian block): a single complex plan factor shows either
  // lambda's or lambda-bar's copies there, never both, and either gives the block. With two or more complex factors
  // the choices could pair lambda_1 with lambda-bar_2: then the real form (both parts, at mu and -mu), guarded by the
  // degeneracy check
  int covered = 0;           // plan factors where lambda and lambda-bar differ on census factors the weights see
  bool uncovered = false;    // lambda and lambda-bar differ on a census factor without weights (a charge alone)
  for (std::size_t fi = 0; fi < aug_.factors.size(); ++fi) {
    bool differs = false;
    for (std::size_t c = 0; c < cas.census().size(); ++c) {
      if (cas.parent(c) != static_cast<int>(fi)) continue;
      const bool d = !(lambda.dynkin[c] == bar_.dynkin[c] && lambda.charge[c] == bar_.charge[c]);
      if (d && ctx.weights().covers(c)) differs = true;
      if (d && !ctx.weights().covers(c)) uncovered = true;
    }
    covered += differs ? 1 : 0;
  }
  real_form_ = real_type(cas.census(), lambda) == RealType::complex && R.conjugate_multiplicity > 0 &&
               (covered != 1 || (uncovered && covered == 0));
  // the functionals separate lambda-bar (an extremal weight of lambda is no weight of lambda-bar) unless the real form
  separates_bar_ = real_type(cas.census(), lambda) == RealType::complex && !real_form_ && covered >= 1;
  std::map<int, std::vector<std::size_t>> by_factor;  // per plan factor: its open letters (indices into R)
  for (std::size_t l = 0; l < R.letters.size(); ++l) by_factor[R.letters[l].part.factor].push_back(l);
  std::map<Open, std::size_t> col;
  std::vector<std::map<Open, std::uint64_t>> rows_all;
  for (int sign = 0; sign < (real_form_ ? 2 : 1); ++sign) {
    // the product over factors of their functionals: rows are products of rows, on products of supports
    std::vector<std::map<Open, std::uint64_t>> rows{{{Open(R.letters.size()), 1}}};
    for (const auto& [factor, idx] : by_factor) {
      std::vector<OpenLetter> letters;
      for (std::size_t l : idx) letters.push_back(R.letters[l]);
      const FactorFunctional& ff = ctx.functional(factor, letters, lambda, sign == 1);
      factor_functionals_[factor].push_back(&ff);
      extremal_ = extremal_ && ff.extremal;
      open_monomials_ += ff.monomials;
      weight_space_ += ff.weight_space;
      tried_ += ff.tried;
      std::vector<std::map<Open, std::uint64_t>> next;
      for (const auto& row : rows)
        for (const auto& fr : ff.rows) {
          std::map<Open, std::uint64_t> r;
          for (const auto& [open, x] : row)
            for (std::size_t s = 0; s < ff.support.size(); ++s) {
              if (!fr[s]) continue;
              Open o = open;
              for (std::size_t k = 0; k < idx.size(); ++k) o[idx[k]] = ff.support[s][k];
              auto& slot = r[o];
              slot = f.add(slot, f.mul(x, fr[s]));
            }
          next.push_back(std::move(r));
        }
      rows = std::move(next);
    }
    for (auto& r : rows) {
      for (const auto& [o, x] : r)
        if (!col.count(o)) {
          col.emplace(o, support_.size());
          support_.push_back(o);
        }
      rows_all.push_back(std::move(r));
    }
  }
  for (const auto& r : rows_all) {
    std::vector<std::uint64_t> u(support_.size(), 0);
    for (const auto& [o, x] : r) u[col.at(o)] = x;
    U_.push_back(std::move(u));
  }
  // the unit symmetries fixing the block: lambda (the functional's extremal weight mu mapped into lambda's Weyl orbit on
  // every census factor; two irreps never share an extremal weight) and R (each open letter mapped to an open letter of
  // the same count and statistics: itself, or its conjugate letter under conjugation or theta)
  if (!support_.empty() && !ctx.symmetries.empty()) {
    const SlotWeights& sw = ctx.weights();
    const auto lw = sw.letter_weights(aug_);
    std::vector<std::uint64_t> mu(sw.cartan(), 0);
    for (std::size_t l = 0; l < support_[0].size(); ++l)
      for (int c : support_[0][l])
        for (std::size_t k = 0; k < mu.size(); ++k) mu[k] = f.add(mu[k], lw[first_open_ + l][static_cast<std::size_t>(c)][k]);
    for (std::size_t si = 0; si < ctx.symmetries.size(); ++si) {
      const UnitSymmetry& S = ctx.symmetries[si];
      std::map<std::pair<int, int>, SlotWeights::Matrix> kinds;  // S's matrix per (plan factor, kind), from the content
      for (std::size_t L = 0; L < first_open_; ++L)
        for (std::size_t k = 0; k < aug_.letters[L].rep.parts.size(); ++k) {
          const auto& part = aug_.letters[L].rep.parts[k];
          const auto& m = S.letters[L].parts[k];
          if (m) kinds.emplace(std::make_pair(part.factor, static_cast<int>(part.kind)), modp_matrix_of(f, *m));
        }
      const auto nu = sw.map_weight(kinds, S.antilinear, mu);
      bool fixes = nu.has_value();
      for (std::size_t c : sw.census_with_cartan())
        if (fixes && !sw.weyl_related(c, mu, *nu)) fixes = false;
      BlockSymmetry b;
      b.index = si;
      for (std::size_t l = 0; l < R.letters.size() && fixes; ++l) {
        const OpenLetter& o = R.letters[l];
        const group::GroupFactor& g = aug_.factors[static_cast<std::size_t>(o.part.factor)];
        const bool charge = o.part.kind == group::RepKind::charge;
        const tensor::RepBasis& rb = tensor::rep_basis(g, o.part.kind, o.part.charge);
        const std::size_t d = charge ? 1 : static_cast<std::size_t>(rb.dim);
        const bool twisted = std::find(S.twist.begin(), S.twist.end(), o.part.factor) != S.twist.end();
        SlotWeights::Matrix M(d, std::vector<std::uint64_t>(d, 0));
        for (std::size_t i = 0; i < d; ++i) M[i][i] = 1;
        const auto it = kinds.find({o.part.factor, static_cast<int>(o.part.kind)});
        if (it != kinds.end()) M = it->second;
        else if (twisted && o.part.kind == group::RepKind::adjoint) M = modp_matrix_of(f, adjoint_theta(g));
        if (S.antilinear && !rb.complex)  // conjugation: the sign of each imaginary basis component, then M
          for (std::size_t A = 0; A < rb.adjoint_matrices.size() && A < d; ++A) {
            bool im = false;
            for (const exact::QI& z : rb.adjoint_matrices[A].a) im = im || !z.im().is_zero();
            if (im)
              for (auto& x : M[A]) x = f.neg(x);
          }
        std::size_t t = l;
        if (rb.complex && S.antilinear != twisted) {  // exchanged with the conjugate letter (same count and statistics)
          t = R.letters.size();
          for (std::size_t k = 0; k < R.letters.size(); ++k) {
            const auto& q = R.letters[k].part;
            const bool conj = q.factor == o.part.factor &&
                              ((o.part.kind == group::RepKind::fundamental && q.kind == group::RepKind::antifundamental) ||
                               (o.part.kind == group::RepKind::antifundamental && q.kind == group::RepKind::fundamental) ||
                               (charge && q.kind == group::RepKind::charge && q.charge == -o.part.charge));
            if (conj && R.letters[k].count == o.count && R.letters[k].fermion == o.fermion && !o.fermion) t = k;
          }
          if (t == R.letters.size()) fixes = false;
        }
        b.open.emplace_back(t, std::move(M));
      }
      if (fixes) fixing_.push_back(std::move(b));
      else not_fixing_.push_back(S.name);
    }
  }
}

// irreps of R the joint eigenvalues cannot tell from lambda (lambda-bar too, unless its part is wanted)
const std::vector<group::Irrep>& BlockUnits::degenerate() const {
  std::call_once(degenerate_once_, [&] {
    if (R_.letters.empty()) return;
    const modp::Fp& f = ctx_->field();
    const Casimirs& cas = ctx_->casimirs();
    std::vector<group::LetterRep> reps;
    for (const OpenLetter& l : R_.letters) {
      group::LetterRep r;
      r.parts = {l.part};
      r.fermion = l.fermion;
      reps.push_back(r);
    }
    group::SectorSpaces rs(aug_.factors, reps, aug_.restrictions);
    OpenOperators ops(f, aug_, first_open_, open_counts_, cas, &ctx_->weights());
    const std::vector<std::uint64_t> eig = eigenvalues(f, cas, ops, lambda_);
    for (const auto& [sigma, mult] : rs.decompose(open_counts_)) {
      (void)mult;
      if (sigma == lambda_ || ((real_form_ || separates_bar_) && sigma == bar_)) continue;
      bool same = true;
      for (std::size_t o = 0; o < ops.ops().size() && same; ++o) {
        const auto& op = ops.ops()[o];
        const std::uint64_t e = op.cubic ? f.from_qi(exact::QI(cas.cubic_square_eigenvalue(op.factor, sigma)))  // build n24
                                         : op.pfaffian ? cas.pfaffian_eigenvalue(f, op.factor, sigma)
                                                       : f.from_qi(exact::QI(cas.eigenvalue(op.factor, sigma)));
        same = e == eig[o];
      }
      if (same) degenerate_.push_back(sigma);
    }
  });
  return degenerate_;
}

UnitBasis BlockUnits::select(const std::vector<int>& content, std::uint64_t seed, int saturation) const {
  UnitsContext& ctx = *ctx_;
  const modp::Fp& f = ctx.field();
  const auto t0 = std::chrono::steady_clock::now();
  UnitBasis out;
  out.counts = content;
  for (int c : open_counts_) out.counts.push_back(c);
  out.label = sector_label(aug_, out.counts);
  // the characters' count: lambda's multiplicity in V_n times the functionals (one per copy of lambda, or lambda-bar, in
  // R at an extremal weight); the real form adds lambda-bar's part
  out.expected = real_form_ ? ctx.multiplicity(content, lambda_) * R_.multiplicity
                            : ctx.multiplicity(content, lambda_) * static_cast<std::int64_t>(U_.size());
  if (real_form_) out.expected += ctx.multiplicity(content, bar_) * R_.conjugate_multiplicity;
  // 2026-12-25, build n54: an irrep sigma that no operator of plan::OpenOperators (quadratic Casimirs,
  // Pfaffians, the squared cubic Casimir) tells from lambda stops the run, as in the engine this tree started from.
  // Builds n2-n53 let it through when the functionals sat at lambda's extremal norm, with one line on stderr. That is not
  // enough for a Gram: the functionals read lambda's part alone, but the units' sigma parts are uncontrolled and the open
  // coordinates span lambda and sigma, so the block is no Gram matrix (SU(4) level 8 with build n23: 4 of 71 entries
  // differ from plan::gram_entry_reference). SU(N) pairs the cubic Casimir separates never get here; Spin(9) pairs with
  // one quadratic Casimir do (SU(2) level 16: (0 2 0 2) with (1 0 0 4), (1 2 1 0) with (4 0 0 2)). A block that stops
  // here can only be left out as a whole (a relaxation) or needs one more separating operator (Spin(9): the quartic
  // Casimir).
  for (const group::Irrep& sigma : degenerate())
    if (ctx.multiplicity(content, sigma) > 0 || ctx.multiplicity(content, conjugate(ctx.casimirs().census(), sigma)) > 0)
      throw std::runtime_error("units: in " + out.label +
                               " an irrep of the open content with lambda's Casimir values occurs in the content (no operator" +
                               " separates it): " + irrep_key(sigma) + " against lambda " + irrep_key(lambda_));
  if (out.expected <= 0) return out;
  const SectorLayout lay = sector_layout(aug_, out.counts);
  const std::vector<int> kinds = ctx.weights().slot_kinds(aug_, lay);
  const std::size_t F = U_.size();
  // A product is read at random points of the content (sector_values: a boson letter at one point, a fermion letter at
  // a Grassmann point, a block of 16 points per contraction) with its open slots read at the support monomials
  // (monomial_caps): its lambda part under functional k at point j is sum_s U[k][s] value(product read at s, x_j). No
  // support search and no sum over arrangements (measured at one level-7 model: 0.5 ms per monomial read): a nonzero
  // polynomial is nonzero at random points (Schwartz-Zippel), and rank at the points certifies independence. expected
  // + 4 points, as the keys' bases.
  SectorLayout content_lay = lay;
  content_lay.positions.clear();
  for (const auto& pos : lay.positions)
    if (static_cast<std::size_t>(pos.letter) < first_open_) content_lay.positions.push_back(pos);
  std::vector<int> point_counts = out.counts, open_letters;
  for (std::size_t l = 0; l < R_.letters.size(); ++l)
    point_counts[first_open_ + l] = 0, open_letters.push_back(static_cast<int>(first_open_ + l));
  const modp::Subsets sub(sector_fermions(aug_, point_counts));
  const std::uint64_t space_seed = sector_seed(seed, out.label);
  out.points = static_cast<int>(out.expected) + 4;
  const std::vector<SectorPoint> points = sector_points(f, aug_, point_counts, out.points, space_seed);
  const auto fresh_label = [&](const std::vector<modp::Tensor>& nodes) {
    int next = lay.next_label;
    for (const auto& t : nodes)
      for (int x : t.labels) next = std::max(next, x + 1);
    return next;
  };
  std::vector<Monomial> support_monomials;  // the support entries on the augmented plan (content letters empty)
  for (const Open& s : support_) {
    Monomial q;
    q.comps.resize(aug_.letters.size());
    for (std::size_t l = 0; l < s.size(); ++l) q.comps[first_open_ + l] = s[l];
    support_monomials.push_back(std::move(q));
  }
  // a network's lambda part at every point: F values per point
  const auto evaluate = [&](const std::vector<modp::Tensor>& nodes) {
    const auto te = std::chrono::steady_clock::now();
    std::vector<std::uint64_t> v(points.size() * F, 0);
    const int next0 = fresh_label(nodes);
    // 2026-12-02, build n29: the support monomials' values on the pool (each its own network and
    // contraction; summed below in the support's order as before). The blocks' selections run one a thread
    // (steps/gram: a loop over the blocks), and a block with many units and a long support kept its thread long after
    // the others were done: measured SU(4) L11 on 64 threads, the units of the first prime 27 s with 26 -> 1 threads
    // working (stack samples here), and again at every later prime. A loop from inside that loop is served by its
    // caller and by the workers left idle. MQM_UNITS_SERIAL=1: on the caller.
    static const bool units_serial = std::getenv("MQM_UNITS_SERIAL") != nullptr;
    std::vector<std::vector<std::uint64_t>> xs(support_.size());
    exact::parallel_for(support_.size(), units_serial ? 1 : 1 << 12, [&](std::size_t s) {
      std::vector<modp::Tensor> net = nodes;
      int next = next0;
      monomial_caps(f, aug_, lay, open_letters, support_monomials[s], next, net);
      xs[s] = sector_values(f, aug_, content_lay, net, points, sub, !units_serial);  // (build n39: its blocks of points on the pool too)
    });
    for (std::size_t s = 0; s < support_.size(); ++s) {
      const std::vector<std::uint64_t>& x = xs[s];
      out.reads += static_cast<std::int64_t>(points.size());
      for (std::size_t j = 0; j < points.size(); ++j)
        if (x[j])
          for (std::size_t k = 0; k < F; ++k)
            if (U_[k][s]) v[j * F + k] = f.add(v[j * F + k], f.mul(U_[k][s], x[j]));
    }
    out.eval_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - te).count();
    return v;
  };
  // the open letters of each plan factor (indices into R) and the plan factors with slots here
  std::vector<std::vector<std::size_t>> open_of(aug_.factors.size());
  for (std::size_t l = 0; l < R_.letters.size(); ++l) open_of[static_cast<std::size_t>(R_.letters[l].part.factor)].push_back(l);
  std::vector<int> fs;
  for (std::size_t fi = 0; fi < aug_.factors.size(); ++fi)
    if (!lay.slots[fi].empty()) fs.push_back(static_cast<int>(fi));
  modp::Rng rng(space_seed ^ 0x756E6974706976ull);
  // per plan factor: its content slots (label, dimension)
  std::vector<std::vector<std::pair<int, int>>> content_slots(aug_.factors.size());
  for (const auto& pos : lay.positions) {
    if (static_cast<std::size_t>(pos.letter) >= first_open_) continue;
    const std::vector<int> dims = letter_dims(aug_, pos.letter);
    const auto& parts = aug_.letters[static_cast<std::size_t>(pos.letter)].rep.parts;
    for (std::size_t k = 0; k < parts.size(); ++k)
      content_slots[static_cast<std::size_t>(parts[k].factor)].emplace_back(pos.labels[k], dims[k]);
  }
  // Per plan factor, a BASIS of parts. A product's lambda part is linear in each factor's raw tensor: the part on the
  // factor's content slots, read at the factor's support monomials under its functionals (the product functional U is
  // the product of the factors'). So a part whose raw tensor lies in the span of the basis parts' adds nothing to any
  // product, and products of basis parts span every unit. Raw tensors are compared by their values at random vectors
  // (one per content slot: a multilinear form is fixed by its values at such points), at least 4 points more than the
  // basis has parts. Products are the tuples of basis parts not yet tried, every tuple of a new part as it joins; when
  // none is left, the factors grow in turn, each by a part independent of its basis. Measured SU(3) L10: random products
  // of pooled parts left 4 blocks one unit short after their budget (a factor's pool of 233 parts had rank 1: its other
  // direction is a rare draw of the family, diluted by the duplicates).
  struct FactorReader {
    std::vector<int> letters;                  // the factor's open letters (augmented plan indices)
    std::vector<const FactorFunctional*> ffs;  // per sign; none without open letters (the value itself)
    std::size_t rows = 1;                      // raw values per point
  };
  std::vector<FactorReader> readers(fs.size());
  for (std::size_t k = 0; k < fs.size(); ++k) {
    FactorReader& rd = readers[k];
    for (std::size_t l : open_of[static_cast<std::size_t>(fs[k])]) rd.letters.push_back(static_cast<int>(first_open_ + l));
    const auto it = factor_functionals_.find(fs[k]);
    if (it == factor_functionals_.end()) continue;
    rd.ffs = it->second;
    rd.rows = 0;
    for (const FactorFunctional* ff : rd.ffs) rd.rows += ff->rows.size();
  }
  static const modp::Subsets no_thetas(0);
  // factor k's part at the points: [point][row]
  const auto raw_values = [&](std::size_t k, const std::vector<modp::Tensor>& nodes, const std::vector<RawPoint>& pts) {
    const auto& slots = content_slots[static_cast<std::size_t>(fs[k])];
    const FactorReader& rd = readers[k];
    const std::size_t K = pts.size();
    std::vector<std::uint64_t> out(K * rd.rows, 0);
    if (!K) return out;
    std::vector<modp::GTensor> base;
    for (const auto& t : nodes) base.push_back(modp::from_plain(t));
    for (std::size_t q = 0; q < slots.size(); ++q) {
      modp::GTensor g;
      g.labels = {modp::kBatch, slots[q].first};
      g.dims = {static_cast<int>(K), slots[q].second};
      g.data.reserve(K * static_cast<std::size_t>(slots[q].second));
      for (const RawPoint& p : pts) g.data.insert(g.data.end(), p[q].begin(), p[q].end());
      base.push_back(std::move(g));
    }
    const int next0 = fresh_label(nodes);
    const auto value_at = [&](const Monomial* q) {
      std::vector<modp::GTensor> net = base;
      if (q) {
        std::vector<modp::Tensor> caps;
        int next = next0;
        monomial_caps(f, aug_, lay, rd.letters, *q, next, caps);
        for (const auto& c : caps) net.push_back(modp::from_plain(c));
      }
      if (slots.empty()) return std::vector<std::uint64_t>(K, modp::gcontract_top(f, no_thetas, std::move(net)));
      return modp::gcontract_top_batch(f, no_thetas, std::move(net), static_cast<int>(K));
    };
    if (rd.ffs.empty()) return value_at(nullptr);
    std::size_t r0 = 0;
    for (const FactorFunctional* ff : rd.ffs) {
      for (std::size_t t = 0; t < ff->support.size(); ++t) {
        Monomial q;
        q.comps.resize(aug_.letters.size());
        for (std::size_t i = 0; i < rd.letters.size(); ++i) q.comps[static_cast<std::size_t>(rd.letters[i])] = ff->support[t][i];
        const std::vector<std::uint64_t> v = value_at(&q);
        for (std::size_t r = 0; r < ff->rows.size(); ++r)
          if (ff->rows[r][t])
            for (std::size_t p = 0; p < K; ++p)
              out[p * rd.rows + r0 + r] = f.add(out[p * rd.rows + r0 + r], f.mul(ff->rows[r][t], v[p]));
      }
      r0 += ff->rows.size();
    }
    return out;
  };
  // Per factor, its shared basis of parts (FactorBasisState: one per factor key), read through this block's own view:
  // the parts taken so far, the draws read and how many of them failed (the growth order below), and the parts'
  // networks drawn on this block's layout from their seeds (a factor's slots are the same sequence for every block of
  // its key, so a seed draws the same network up to labels).
  struct Part {
    std::uint64_t seed = 0;
    std::vector<modp::Tensor> nodes;  // in the weight basis; internal labels from lay.next_label
    int top = 0;                      // the next free label after the part's own
  };
  struct View {
    std::string key;
    std::shared_ptr<FactorBasisState> shared;
    std::uint64_t cursor = 0;  // draws read
    std::uint64_t failed = 0;  // draws read that drew a part not joining
    std::vector<Part> parts;   // the parts taken, in the basis' order
  };
  std::vector<View> views(fs.size());
  for (std::size_t k = 0; k < fs.size(); ++k) {
    // the key: the factor, its open letters, lambda on its census factors, the functionals' signs, the content
    std::string key = std::to_string(fs[k]) + "|";
    for (std::size_t l : open_of[static_cast<std::size_t>(fs[k])]) {
      const OpenLetter& ol = R_.letters[l];
      key += std::to_string(static_cast<int>(ol.part.kind)) + (ol.fermion ? "f" : "b") + std::to_string(ol.count) + "q" +
             ol.part.charge.str() + ",";
    }
    key += "|";
    for (std::size_t c = 0; c < ctx.casimirs().census().size(); ++c) {
      if (ctx.casimirs().parent(c) != fs[k]) continue;
      key += "(";
      for (int v : lambda_.dynkin[c]) key += std::to_string(v) + ' ';
      for (const auto& q : lambda_.charge[c]) key += "q" + q.str();
      key += ")";
    }
    key += "|" + std::to_string(readers[k].ffs.size()) + "|";
    for (int c : content) key += std::to_string(c) + ",";
    views[k].key = key;
    views[k].shared = ctx.factor_basis(key);
  }
  out.factors = fs;
  for (const View& V : views) out.factor_keys.push_back(V.key);
  // a part's network on this block's layout from its seed; false when the draw has no member
  const auto draw = [&](std::size_t k, std::uint64_t pseed, Part& p) {
    int label = lay.next_label;
    p.seed = pseed;
    p.nodes.clear();
    if (!draw_part(f, aug_, lay, fs[k], true, pseed, label, p.nodes)) return false;
    to_weight_basis(f, ctx.weights(), kinds, p.nodes);
    p.top = label;
    return true;
  };
  const auto random_point = [&](FactorBasisState& S, std::size_t k) {
    RawPoint p;
    for (const auto& [label, d] : content_slots[static_cast<std::size_t>(fs[k])]) {
      (void)label;
      std::vector<std::uint64_t> v(static_cast<std::size_t>(d));
      for (auto& x : v) x = S.rng.below(f.p);
      p.push_back(std::move(v));
    }
    return p;
  };
  // the shared basis' next draw (the caller holds its lock): the part joins when its raw values are independent of the
  // basis parts' (8 points more when fewer than 4 points remain beyond the basis: the basis parts are read there too)
  const auto draw_next = [&](std::size_t k) {
    FactorBasisState& S = *views[k].shared;
    if (S.pending.empty()) {  // a batch of 16 draws, simplest first (ties in draw order)
      constexpr std::uint32_t kBatch = 16;
      std::vector<std::tuple<int, std::uint32_t, std::uint64_t>> batch;
      for (std::uint32_t i = 0; i < kBatch; ++i) {
        const std::uint64_t seed2 = part_seed(S.seed, true, S.batches * kBatch + i);
        Part q;
        int cost = 1 << 20;
        if (draw(k, seed2, q)) {
          std::set<int> internal;
          for (const auto& t : q.nodes)
            for (int l : t.labels)
              if (l >= lay.next_label) internal.insert(l);
          cost = static_cast<int>(internal.size());
        }
        batch.emplace_back(cost, i, cost == (1 << 20) ? 0 : seed2);
      }
      ++S.batches;
      std::sort(batch.begin(), batch.end());
      for (auto it = batch.rbegin(); it != batch.rend(); ++it) S.pending.push_back(std::get<2>(*it));
    }
    const std::uint64_t pseed = S.pending.back();
    S.pending.pop_back();
    Part p;
    if (!pseed || !draw(k, pseed, p)) {
      S.status.push_back(0);
      return;
    }
    const auto tf = std::chrono::steady_clock::now();
    const std::size_t rows = readers[k].rows;
    if (S.points.size() < S.part_seeds.size() + 4) {
      std::vector<RawPoint> fresh;
      while (S.points.size() + fresh.size() < S.part_seeds.size() + 12) fresh.push_back(random_point(S, k));
      for (std::size_t i = 0; i < S.part_seeds.size(); ++i) {
        Part q;
        draw(k, S.part_seeds[i], q);
        const std::vector<std::uint64_t> v = raw_values(k, q.nodes, fresh);
        S.values[i].insert(S.values[i].end(), v.begin(), v.end());
      }
      S.points.insert(S.points.end(), fresh.begin(), fresh.end());
      S.ech = modp::Echelon{&f, S.points.size() * rows, {}, {}};
      for (const auto& w : S.values) S.ech.offer(w);
    }
    // a part zero at one point is zero (a nonzero multilinear form vanishes at a random point with probability <= deg / p)
    bool joins = false;
    const std::vector<std::uint64_t> first = raw_values(k, p.nodes, std::vector<RawPoint>(1, S.points[0]));
    if (!std::all_of(first.begin(), first.end(), [](std::uint64_t x) { return x == 0; })) {
      std::vector<std::uint64_t> v = raw_values(k, p.nodes, S.points);
      if (S.ech.offer(v)) {
        S.values.push_back(std::move(v));
        S.joined.push_back(S.status.size());
        S.part_seeds.push_back(p.seed);
        joins = true;
      }
    }
    S.status.push_back(joins ? 2 : 1);
    out.filter_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - tf).count();
  };
  // factor k's view takes the basis' next part: up to `tries` draws read beyond its cursor (drawn here when no block has
  // drawn them yet)
  const auto grow = [&](std::size_t k, int tries) {
    View& V = views[k];
    FactorBasisState& S = *V.shared;
    const std::lock_guard<std::mutex> hold(S.lock);
    if (!S.init) {
      S.seed = sector_seed(seed, "factor " + V.key);
      S.rng = modp::Rng(S.seed ^ 0x756E6974706976ull);
      S.ech = modp::Echelon{&f, 0, {}, {}};
      S.init = true;
    }
    const std::size_t want = V.parts.size();
    const std::uint64_t limit = V.cursor + static_cast<std::uint64_t>(tries);
    while (S.part_seeds.size() <= want && S.status.size() < limit) draw_next(k);
    const bool ok = S.part_seeds.size() > want && S.joined[want] < limit;
    const std::uint64_t to = ok ? S.joined[want] + 1 : limit;
    for (std::uint64_t d = V.cursor; d < to; ++d) {
      if (S.status[d] == 1) ++V.failed;
      if (S.status[d] != 0) ++out.parts;
    }
    V.cursor = to;
    if (ok) {
      Part p;
      draw(k, S.part_seeds[want], p);
      V.parts.push_back(std::move(p));
    }
    return ok;
  };
  // a product's nodes: the parts' internal labels shifted apart
  const auto product = [&](const std::vector<std::size_t>& pick) {
    std::vector<modp::Tensor> nodes;
    int shift = 0;
    for (std::size_t k = 0; k < fs.size(); ++k) {
      const Part& p = views[k].parts[pick[k]];
      for (modp::Tensor t : p.nodes) {
        for (int& x : t.labels)
          if (x >= lay.next_label) x += shift;
        nodes.push_back(std::move(t));
      }
      shift += p.top - lay.next_label;
    }
    return nodes;
  };
  // the tuples not yet tried: those of factor k's newest part, in random order, ahead of the older ones
  std::vector<std::vector<std::size_t>> queue;  // taken from the back
  const auto enqueue_newest = [&](std::size_t k) {
    std::vector<std::vector<std::size_t>> fresh{{}};
    for (std::size_t q = 0; q < fs.size(); ++q) {
      const std::size_t n = views[q].parts.size(), lo = q == k ? n - 1 : 0;
      std::vector<std::vector<std::size_t>> next;
      for (const auto& t : fresh)
        for (std::size_t x = lo; x < n; ++x) {
          next.push_back(t);
          next.back().push_back(x);
        }
      fresh = std::move(next);
    }
    for (std::size_t i = fresh.size(); i > 1; --i) std::swap(fresh[i - 1], fresh[rng.below(i)]);
    queue.insert(queue.end(), fresh.begin(), fresh.end());
  };
  // the draws a factor may take to grow once (the family's rarest structures: measured SU(3) L8 (4 0 0 0)(4 4) needed
  // 2,631 joint draws of both factors)
  constexpr int kGrowDraws = 4096, kGrowBatch = 64;
  std::vector<std::vector<modp::Tensor>> kept_nodes;  // the kept products' nodes (the symmetries act on them)
  std::vector<std::vector<std::uint64_t>> vecs;       // per kept: F values per point
  modp::Echelon ech{&f, points.size() * F, {}, {}};
  const std::int64_t goal = out.expected;
  int extra = 0;
  bool started = true;  // every factor has a part
  for (std::size_t k = 0; k < fs.size() && started; ++k) started = grow(k, kGrowDraws);
  if (started) {
    queue.push_back(std::vector<std::size_t>(fs.size(), 0));
    while (static_cast<std::int64_t>(kept_nodes.size()) < goal || extra < saturation) {
      if (queue.empty()) {  // every tuple tried: a factor grows (a batch of draws each, the fewest failed draws first:
        // a factor whose raw tensors are all spanned only fails)
        std::vector<std::size_t> order(fs.size());
        for (std::size_t k = 0; k < fs.size(); ++k) order[k] = k;
        std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return views[a].failed < views[b].failed; });
        bool grew = false;
        for (int round = 0; round < kGrowDraws / kGrowBatch && !grew; ++round)
          for (std::size_t i = 0; i < fs.size() && !grew; ++i)
            if (grow(order[i], kGrowBatch)) enqueue_newest(order[i]), grew = true;
        if (!grew) break;
        continue;
      }
      const std::vector<std::size_t> pick = std::move(queue.back());
      queue.pop_back();
      ++out.candidates;
      std::vector<modp::Tensor> nodes = product(pick);
      const bool saturating = static_cast<std::int64_t>(kept_nodes.size()) >= goal;
      if (saturating) ++extra;
      std::vector<std::uint64_t> v = evaluate(nodes);
      if (!ech.offer(v)) continue;
      if (saturating)
        throw std::runtime_error("units: in " + out.label + " a product beyond the expected " + std::to_string(goal) +
                                 " raised the rank (the functionals see more than lambda)");
      std::vector<std::uint64_t> seeds;
      std::vector<std::uint32_t> idx;
      for (std::size_t k = 0; k < fs.size(); ++k) seeds.push_back(views[k].parts[pick[k]].seed), idx.push_back(static_cast<std::uint32_t>(pick[k]));
      out.parts_of.push_back(std::move(idx));
      out.members.push_back(std::move(seeds));
      vecs.push_back(std::move(v));
      kept_nodes.push_back(std::move(nodes));
    }
  }
  if (static_cast<std::int64_t>(kept_nodes.size()) != goal)
    throw std::runtime_error("units: in " + out.label + " reached rank " + std::to_string(kept_nodes.size()) + " of " +
                             std::to_string(goal) + " after " + std::to_string(out.candidates) + " products of " +
                             std::to_string(out.parts) + " parts");
  out.values = vecs;
  if (goal > 0 && !fixing_.empty()) {
    // a symmetry on a unit's nodes (in the weight basis): a content slot leg of letter L by W^-1 X^T W with X = P M
    // (M the letter part's matrix, x' = M x; P the conjugation signs of an antilinear one), an open slot leg moved to its
    // image letter's slot of the same copy, the letters' coefficients on the whole network; then S u_i's lambda parts at
    // the units' pivots solve S u_i = sum_j T_ij u_j
    const SlotWeights& sw = ctx.weights();
    std::vector<std::pair<int, int>> at(static_cast<std::size_t>(lay.next_label), {-1, -1});  // label -> (position, part)
    std::vector<int> first_pos(aug_.letters.size(), -1);
    for (std::size_t p = 0; p < lay.positions.size(); ++p) {
      const auto& pos = lay.positions[p];
      if (first_pos[static_cast<std::size_t>(pos.letter)] < 0) first_pos[static_cast<std::size_t>(pos.letter)] = static_cast<int>(p);
      for (std::size_t k = 0; k < pos.labels.size(); ++k)
        at[static_cast<std::size_t>(pos.labels[k])] = {static_cast<int>(p), static_cast<int>(k)};
    }
    const auto leg_matrix = [&](int ko, int kt, const SlotWeights::Matrix& X) {  // Wt^-1 X^T Wo
      const auto& Wo = sw.kind(ko).W;
      const auto& Wti = sw.kind(kt).Winv;
      const std::size_t d = Wo.size();
      SlotWeights::Matrix xw(d, std::vector<std::uint64_t>(d, 0)), A(d, std::vector<std::uint64_t>(d, 0));
      for (std::size_t c = 0; c < d; ++c)
        for (std::size_t r = 0; r < d; ++r)
          if (X[r][c])
            for (std::size_t w = 0; w < d; ++w) xw[c][w] = f.add(xw[c][w], f.mul(X[r][c], Wo[r][w]));
      for (std::size_t v = 0; v < d; ++v)
        for (std::size_t c = 0; c < d; ++c)
          if (Wti[v][c])
            for (std::size_t w = 0; w < d; ++w) A[v][w] = f.add(A[v][w], f.mul(Wti[v][c], xw[c][w]));
      return A;
    };
    const auto transform = [&](modp::Tensor& t, std::size_t i, const SlotWeights::Matrix& A) {
      const std::size_t d = static_cast<std::size_t>(t.dims[i]);
      std::size_t outer = 1, inner = 1;
      for (std::size_t j = 0; j < i; ++j) outer *= static_cast<std::size_t>(t.dims[j]);
      for (std::size_t j = i + 1; j < t.dims.size(); ++j) inner *= static_cast<std::size_t>(t.dims[j]);
      std::vector<std::uint64_t> data(t.data.size(), 0);
      for (std::size_t o = 0; o < outer; ++o)
        for (std::size_t c = 0; c < d; ++c) {
          const std::uint64_t* src = &t.data[(o * d + c) * inner];
          for (std::size_t w = 0; w < d; ++w) {
            const std::uint64_t m = A[w][c];
            if (!m) continue;
            std::uint64_t* dst = &data[(o * d + w) * inner];
            for (std::size_t x = 0; x < inner; ++x)
              if (src[x]) dst[x] = f.add(dst[x], f.mul(src[x], m));
          }
        }
      t.data = std::move(data);
    };
    // the units' values: m independent columns and their inverse (S's matrix solves there, then is checked everywhere)
    const std::size_t m = kept_nodes.size(), cols = vecs.empty() ? 0 : vecs[0].size();
    nmod_mat_t E;
    nmod_mat_init(E, static_cast<slong>(m), static_cast<slong>(cols), f.p);
    for (std::size_t i = 0; i < m; ++i)
      for (std::size_t c = 0; c < cols; ++c) nmod_mat_entry(E, static_cast<slong>(i), static_cast<slong>(c)) = vecs[i][c];
    nmod_mat_rref(E);
    std::vector<std::size_t> piv;
    for (std::size_t r = 0; r < m; ++r)
      for (std::size_t c = 0; c < cols; ++c)
        if (nmod_mat_entry(E, static_cast<slong>(r), static_cast<slong>(c))) {
          piv.push_back(c);
          break;
        }
    nmod_mat_clear(E);
    if (piv.size() != m) throw std::logic_error("units: the units' values lost rank");
    nmod_mat_t VS, VSi;
    nmod_mat_init(VS, static_cast<slong>(m), static_cast<slong>(m), f.p);
    nmod_mat_init(VSi, static_cast<slong>(m), static_cast<slong>(m), f.p);
    for (std::size_t i = 0; i < m; ++i)
      for (std::size_t s = 0; s < m; ++s) nmod_mat_entry(VS, static_cast<slong>(i), static_cast<slong>(s)) = vecs[i][piv[s]];
    if (!nmod_mat_inv(VSi, VS)) throw std::logic_error("units: singular unit columns");
    // the matrix of a map on the units from the images' values (rows: units); checked on every column
    const auto solve = [&](const std::vector<std::vector<std::uint64_t>>& w, const std::string& what) {
      std::vector<std::vector<std::uint64_t>> T(m, std::vector<std::uint64_t>(m, 0));
      for (std::size_t i = 0; i < m; ++i)
        for (std::size_t j = 0; j < m; ++j) {
          std::uint64_t s = 0;
          for (std::size_t k = 0; k < m; ++k) s = f.add(s, f.mul(w[i][piv[k]], nmod_mat_entry(VSi, static_cast<slong>(k), static_cast<slong>(j))));
          T[i][j] = s;
        }
      for (std::size_t i = 0; i < m; ++i)
        for (std::size_t c = 0; c < cols; ++c) {
          std::uint64_t s = 0;
          for (std::size_t j = 0; j < m; ++j) s = f.add(s, f.mul(T[i][j], vecs[j][c]));
          if (s != w[i][c]) throw std::runtime_error("units: in " + out.label + ' ' + what + " does not map the units to their span");
        }
      return T;
    };
    const auto square_sign = [&](const std::vector<std::vector<std::uint64_t>>& T2) {
      int sign = 0;
      for (int s : {1, -1}) {
        bool ok = true;
        for (std::size_t i = 0; i < m && ok; ++i)
          for (std::size_t j = 0; j < m && ok; ++j)
            ok = T2[i][j] == (i == j ? (s == 1 ? 1u : f.neg(1)) : 0u);
        if (ok) sign = s;
      }
      return sign;
    };
    // A fixing symmetry on a unit's nodes, as leg actions: a content leg of letter L, part k by A = W^-1 X^T W (X the
    // letter part's matrix, conjugation signs first for an antilinear one), an open leg moved to its image letter's slot
    // of the same copy by a matrix, the letters' coefficients on the whole network. Applying symmetries in sequence
    // composes the leg actions, so equal compositions give equal images: S^2 of an antilinear S whose composed legs are
    // scalars is that scalar, J and S commute when J S and S J compose to the same legs, and a symmetry composing as S
    // then a linear J has the matrix T_S T_J; none of these needs values (measured: they were half the values).
    struct LegAction {
      std::map<std::pair<int, int>, SlotWeights::Matrix> content;  // (letter, part) -> matrix on the leg's index
      std::vector<std::pair<std::size_t, SlotWeights::Matrix>> open;  // per open letter: image letter, matrix
      std::uint64_t scale = 1;
    };
    const auto leg_action = [&](const BlockSymmetry& b) {
      const UnitSymmetry& S = ctx.symmetries[b.index];
      LegAction a;
      for (const auto& pos : lay.positions) {
        const int L = pos.letter;
        if (static_cast<std::size_t>(L) >= first_open_) continue;
        a.scale = f.mul(a.scale, f.from_qi(S.letters[static_cast<std::size_t>(L)].coefficient));
        const std::vector<int> dims = letter_dims(aug_, L);
        for (std::size_t k = 0; k < pos.labels.size(); ++k) {
          if (a.content.count({L, static_cast<int>(k)})) continue;
          const auto& part = aug_.letters[static_cast<std::size_t>(L)].rep.parts[k];
          const tensor::RepBasis& rb = tensor::rep_basis(aug_.factors[static_cast<std::size_t>(part.factor)], part.kind, part.charge);
          const std::size_t d = static_cast<std::size_t>(dims[k]);
          SlotWeights::Matrix X(d, std::vector<std::uint64_t>(d, 0));
          const auto& mm = S.letters[static_cast<std::size_t>(L)].parts[k];
          if (mm) X = modp_matrix_of(f, *mm);
          else
            for (std::size_t r = 0; r < d; ++r) X[r][r] = 1;
          if (S.antilinear && !rb.complex)
            for (std::size_t A = 0; A < rb.adjoint_matrices.size() && A < d; ++A) {
              bool im = false;
              for (const exact::QI& z : rb.adjoint_matrices[A].a) im = im || !z.im().is_zero();
              if (im)
                for (auto& x : X[A]) x = f.neg(x);
            }
          const int ko = kinds[static_cast<std::size_t>(pos.labels[k])];
          a.content.emplace(std::make_pair(L, static_cast<int>(k)), leg_matrix(ko, ko, X));
        }
      }
      for (std::size_t o = 0; o < b.open.size(); ++o) {
        const std::size_t T = first_open_ + b.open[o].first;
        const int ko = kinds[static_cast<std::size_t>(lay.positions[static_cast<std::size_t>(first_pos[first_open_ + o])].labels[0])];
        const int kt = kinds[static_cast<std::size_t>(lay.positions[static_cast<std::size_t>(first_pos[T])].labels[0])];
        a.open.emplace_back(b.open[o].first, leg_matrix(ko, kt, b.open[o].second));
      }
      return a;
    };
    const auto matmul = [&](const SlotWeights::Matrix& A, const SlotWeights::Matrix& B) {  // A B
      SlotWeights::Matrix C(A.size(), std::vector<std::uint64_t>(B.empty() ? 0 : B[0].size(), 0));
      for (std::size_t i = 0; i < A.size(); ++i)
        for (std::size_t k = 0; k < B.size(); ++k)
          if (A[i][k])
            for (std::size_t j = 0; j < B[k].size(); ++j) C[i][j] = f.add(C[i][j], f.mul(A[i][k], B[k][j]));
      return C;
    };
    const auto compose = [&](const LegAction& first, const LegAction& second) {  // first applied first
      LegAction c;
      c.scale = f.mul(first.scale, second.scale);
      for (const auto& [key, A] : first.content) c.content.emplace(key, matmul(second.content.at(key), A));
      for (const auto& [t, B] : first.open) c.open.emplace_back(second.open[t].first, matmul(second.open[t].second, B));
      return c;
    };
    const auto equal = [](const LegAction& a, const LegAction& b) {
      return a.scale == b.scale && a.content == b.content && a.open == b.open;
    };
    // the scalar a leg action multiplies every network by, if it is one (0: not a scalar)
    const auto scalar = [&](const LegAction& a) -> std::uint64_t {
      const auto multiple = [&](const SlotWeights::Matrix& A) -> std::uint64_t {
        const std::uint64_t c = A.empty() ? 1 : A[0][0];
        for (std::size_t i = 0; i < A.size(); ++i)
          for (std::size_t j = 0; j < A.size(); ++j)
            if (A[i][j] != (i == j ? c : 0)) return 0;
        return c;
      };
      std::uint64_t c = a.scale;
      for (const auto& pos : lay.positions) {
        const int L = pos.letter;
        for (std::size_t k = 0; k < pos.labels.size() && c; ++k) {
          if (static_cast<std::size_t>(L) < first_open_) {
            c = f.mul(c, multiple(a.content.at({L, static_cast<int>(k)})));
          } else {
            const auto& [t, B] = a.open[static_cast<std::size_t>(L) - first_open_];
            c = t == static_cast<std::size_t>(L) - first_open_ ? f.mul(c, multiple(B)) : 0;
          }
        }
      }
      return c;
    };
    const auto apply = [&](const LegAction& a, std::vector<modp::Tensor> nodes) {
      std::map<int, int> relabel;
      for (modp::Tensor& t : nodes)
        for (std::size_t i = 0; i < t.labels.size(); ++i) {
          const int label = t.labels[i];
          if (label < 0 || label >= lay.next_label || at[static_cast<std::size_t>(label)].first < 0) continue;
          const auto [p, k] = at[static_cast<std::size_t>(label)];
          const int L = lay.positions[static_cast<std::size_t>(p)].letter;
          if (static_cast<std::size_t>(L) < first_open_) {
            transform(t, i, a.content.at({L, k}));
          } else {
            const auto& [o, B] = a.open[static_cast<std::size_t>(L) - first_open_];
            const int T = static_cast<int>(first_open_ + o);
            const int copy = p - first_pos[static_cast<std::size_t>(L)];
            const int target = lay.positions[static_cast<std::size_t>(first_pos[static_cast<std::size_t>(T)] + copy)].labels[0];
            transform(t, i, B);
            if (target != label) relabel[label] = target;
          }
        }
      for (modp::Tensor& t : nodes)
        for (int& x : t.labels) {
          const auto it = relabel.find(x);
          if (it != relabel.end()) x = it->second;
        }
      if (!nodes.empty())
        for (auto& x : nodes[0].data) x = f.mul(x, a.scale);
      return nodes;
    };
    // the units' images under a leg action, at the points
    const auto images = [&](const LegAction& a) {
      std::vector<std::vector<std::uint64_t>> w(m);
      for (std::size_t i = 0; i < m; ++i) w[i] = evaluate(apply(a, kept_nodes[i]));
      return w;
    };
    const auto product_of = [&](const std::vector<std::vector<std::uint64_t>>& A, const std::vector<std::vector<std::uint64_t>>& B) {
      return matmul(A, B);
    };
    std::vector<LegAction> acts;
    for (const BlockSymmetry& b : fixing_) acts.push_back(leg_action(b));
    for (std::size_t s = 0; s < fixing_.size(); ++s) {
      const UnitSymmetry& S = ctx.symmetries[fixing_[s].index];
      UnitAction a;
      a.name = S.name;
      a.antilinear = S.antilinear;
      bool known = false;  // S composes as an earlier symmetry, then an earlier linear one
      for (std::size_t x = 0; x < s && !known; ++x)
        for (std::size_t y = 0; y < s && !known; ++y)
          if (!ctx.symmetries[fixing_[y].index].antilinear && equal(compose(acts[x], acts[y]), acts[s]))
            a.matrix = product_of(out.actions[x].matrix, out.actions[y].matrix), known = true;
      if (!known) a.matrix = solve(images(acts[s]), S.name);
      // S^2: for a linear S the matrix squared; for an antilinear one the scalar its legs compose to, else S applied
      // twice (no conjugate of a number needed)
      std::vector<std::vector<std::uint64_t>> T2;
      if (!S.antilinear) {
        T2 = product_of(a.matrix, a.matrix);
      } else {
        const LegAction twice = compose(acts[s], acts[s]);
        const std::uint64_t c = scalar(twice);
        if (c) {
          T2.assign(m, std::vector<std::uint64_t>(m, 0));
          for (std::size_t i = 0; i < m; ++i) T2[i][i] = c;
        } else {
          T2 = solve(images(twice), S.name + "^2");
        }
      }
      a.square = square_sign(T2);
      if (!S.antilinear && a.square == 1) {  // a linear involution: its eigenspaces' dimensions, rank(1 + T), rank(1 - T)
        nmod_mat_t P;
        nmod_mat_init(P, static_cast<slong>(m), static_cast<slong>(m), f.p);
        for (int sign = 0; sign < 2; ++sign) {
          for (std::size_t i = 0; i < m; ++i)
            for (std::size_t j = 0; j < m; ++j)
              nmod_mat_entry(P, static_cast<slong>(i), static_cast<slong>(j)) =
                  f.add(sign == 0 ? a.matrix[i][j] : f.neg(a.matrix[i][j]), i == j ? 1 : 0);
          (sign == 0 ? a.plus : a.minus) = nmod_mat_rank(P);
        }
        nmod_mat_clear(P);
        if (a.plus + a.minus != static_cast<std::int64_t>(m)) throw std::logic_error("units: eigenspaces do not add up");
      }
      out.actions.push_back(std::move(a));
    }
    // the adapted bases. Under an antilinear S of square +1: the S-fixed vectors u_i + S u_i and i (u_i - S u_i) (fixed
    // without conjugating a number, and spanning), on which the Gram matrix is real. Each linear involution J (commuting
    // with S, checked on the legs, else on the networks) splits them by (1 +- J) / 2, which keeps them S-fixed. Within a
    // sector the basis is an independent SUBSET of these vectors (no row operations: a complex combination of fixed
    // vectors is not fixed).
    const LegAction* real_by = nullptr;
    std::size_t real_index = 0;
    // the real form by an antilinear S of square +1, one diagonal on the units where there is one (then every row is a
    // multiple of one unit's image: the Gram values sectors from the units' own parts, docs/GRAM.md §4.5 A; measured
    // SU(3): K0 is diagonal where C K0 mixes the units as C does)
    const auto diagonal_on_units = [&](const std::vector<std::vector<std::uint64_t>>& T) {
      for (std::size_t i = 0; i < T.size(); ++i)
        for (std::size_t j = 0; j < T[i].size(); ++j)
          if (i != j && T[i][j]) return false;
      return true;
    };
    for (int pass = 0; pass < 2 && !real_by; ++pass)
      for (std::size_t s = 0; s < fixing_.size(); ++s)
        if (out.actions[s].antilinear && out.actions[s].square == 1 && !real_by && (pass == 1 || diagonal_on_units(out.actions[s].matrix)))
          real_by = &acts[s], real_index = s;
    std::vector<std::size_t> involutions;
    for (std::size_t s = 0; s < fixing_.size(); ++s)
      if (!out.actions[s].antilinear && out.actions[s].square == 1) involutions.push_back(s);
    if (real_by)
      for (std::size_t s : involutions) {
        const LegAction js = compose(acts[s], *real_by), sj = compose(*real_by, acts[s]);
        if (equal(js, sj)) continue;
        if (solve(images(js), "the products") != solve(images(sj), "the products")) {  // no real form across the split
          real_by = nullptr;
          break;
        }
      }
    std::vector<std::vector<std::uint64_t>> start;
    std::vector<int> start_unit;  // per start row: the unit it is a multiple of (-1: a combination), and the multiple
    std::vector<std::uint64_t> start_scale;
    if (real_by) {
      const auto& T = out.actions[real_index].matrix;
      for (std::size_t i = 0; i < m; ++i) {
        std::vector<std::uint64_t> v(m), w(m);
        bool diag = true;
        for (std::size_t j = 0; j < m; ++j) {
          const std::uint64_t e = i == j ? 1 : 0;
          v[j] = f.add(e, T[i][j]);
          w[j] = f.mul(f.i, f.sub(e, T[i][j]));
          if (j != i && T[i][j]) diag = false;
        }
        start.push_back(std::move(v));
        start.push_back(std::move(w));
        start_unit.push_back(diag ? static_cast<int>(i) : -1), start_scale.push_back(diag ? f.add(1, T[i][i]) : 0);
        start_unit.push_back(diag ? static_cast<int>(i) : -1), start_scale.push_back(diag ? f.mul(f.i, f.sub(1, T[i][i])) : 0);
      }
    } else {
      for (std::size_t i = 0; i < m; ++i) {
        std::vector<std::uint64_t> e(m, 0);
        e[i] = 1;
        start.push_back(std::move(e));
        start_unit.push_back(static_cast<int>(i)), start_scale.push_back(1);
      }
    }
    std::vector<UnitBasis::Sector> sectors{{std::string(), real_by != nullptr, std::move(start), std::move(start_unit), std::move(start_scale), {}}};
    const std::uint64_t half = f.inv(2);
    for (std::size_t s : involutions) {
      const auto& J = out.actions[s].matrix;
      std::vector<UnitBasis::Sector> next;
      for (const auto& sec : sectors)
        for (int sign : {1, -1}) {
          UnitBasis::Sector part{sec.label + out.actions[s].name + (sign > 0 ? "+" : "-"), sec.real, {}, sec.unit, sec.scale, sec.signs};
          part.signs.emplace_back(static_cast<int>(fixing_[s].index), sign);
          for (const auto& r : sec.rows) {
            std::vector<std::uint64_t> v(m, 0);  // (r +- r J) / 2
            for (std::size_t k = 0; k < m; ++k)
              if (r[k])
                for (std::size_t j = 0; j < m; ++j) v[j] = f.add(v[j], f.mul(r[k], J[k][j]));
            for (std::size_t j = 0; j < m; ++j) v[j] = f.mul(half, sign > 0 ? f.add(r[j], v[j]) : f.sub(r[j], v[j]));
            part.rows.push_back(std::move(v));
          }
          next.push_back(std::move(part));
        }
      sectors = std::move(next);
    }
    std::size_t total = 0;
    for (auto& sec : sectors) {  // an independent subset
      modp::Echelon ech{&f, m, {}, {}};
      std::vector<std::vector<std::uint64_t>> keep;
      std::vector<int> keep_unit;
      std::vector<std::uint64_t> keep_scale;
      for (std::size_t k = 0; k < sec.rows.size(); ++k)
        if (ech.offer(sec.rows[k])) keep.push_back(std::move(sec.rows[k])), keep_unit.push_back(sec.unit[k]), keep_scale.push_back(sec.scale[k]);
      sec.rows = std::move(keep), sec.unit = std::move(keep_unit), sec.scale = std::move(keep_scale);
      total += sec.rows.size();
    }
    if (total != m) throw std::logic_error("units: the adapted bases do not span the units");
    for (auto& sec : sectors)
      if (!sec.rows.empty()) out.sectors.push_back(std::move(sec));
    nmod_mat_clear(VSi);
    nmod_mat_clear(VS);
  }
  if (out.sectors.empty() && !out.members.empty()) {  // no symmetry fixes the block: one sector of every unit
    UnitBasis::Sector sec;
    for (std::size_t i = 0; i < out.members.size(); ++i) {
      std::vector<std::uint64_t> e(out.members.size(), 0);
      e[i] = 1;
      sec.rows.push_back(std::move(e)), sec.unit.push_back(static_cast<int>(i)), sec.scale.push_back(1);
    }
    out.sectors.push_back(std::move(sec));
  }
  // TEMP (2026-11-23): MQM_GRAM_NULLFREE=<letters of g, j, q, h>: a null-free choice of rows. An operator
  // O' A with A a generator annihilating the state (G, Jrot, Q, H of models/bfss.model) is null; in Weyl symbols its part
  // of highest Pi-degree is symbol(O') times A's leading symbol: g = eps X.Pi (spin delta, gauge antisymmetric on an
  // (X, Pi) pair), j = X^[I Pi^K] (spin antisymmetric, gauge delta), q = Gamma Pi psi (spin Gamma, gauge delta on a
  // (Pi, psi) pair), h = Pi.Pi (delta, delta on a Pi pair). Such leading terms are drawn here as networks on this
  // layout -- a random member on each factor's other slots joined to the leading symbol's own small member -- valued
  // at the units' points, and every sector keeps only the rows independent of them (a dropped row equals kept rows plus
  // a null operator plus operators of lower Pi-degree or weight, which the block holds). Too few draws only leave rows.
  // Letters by name (X, Pi, psi), two plan factors (the one where X is a vector, the one where it is an adjoint).
  static const std::string nullfree = std::getenv("MQM_GRAM_NULLFREE") ? std::getenv("MQM_GRAM_NULLFREE") : "";
  if (!nullfree.empty() && !out.members.empty()) {
    static const int stall = std::getenv("MQM_GRAM_NULLFREE_STALL") ? std::atoi(std::getenv("MQM_GRAM_NULLFREE_STALL")) : 24;
    std::vector<std::size_t> posX, posP, posF;  // positions of the content's X, Pi, psi
    for (std::size_t q = 0; q < lay.positions.size(); ++q) {
      const std::size_t L = static_cast<std::size_t>(lay.positions[q].letter);
      if (L >= first_open_) continue;
      const std::string& name = aug_.letters[L].name;
      if (name == "X") posX.push_back(q);
      else if (name == "Pi") posP.push_back(q);
      else if (name == "psi") posF.push_back(q);
    }
    // a position's slot on a factor (label -1: none)
    const auto slot_on = [&](std::size_t pos, std::size_t fi) {
      for (const modp::Slot& sl : lay.slots[fi])
        for (int x : lay.positions[pos].labels)
          if (sl.label == x) return sl;
      modp::Slot none;
      none.label = -1;
      return none;
    };
    int f_spin = -1, f_gauge = -1;
    const std::size_t probe = !posX.empty() ? posX[0] : !posP.empty() ? posP[0] : !posF.empty() ? posF[0] : lay.positions.size();
    if (probe < lay.positions.size())
      for (std::size_t fi = 0; fi < aug_.factors.size(); ++fi) {
        const modp::Slot sl = slot_on(probe, fi);
        if (sl.label < 0) continue;
        if (sl.kind == group::RepKind::adjoint) f_gauge = static_cast<int>(fi);
        else f_spin = static_cast<int>(fi);
      }
    const auto restriction_of = [&](int fi) {
      const group::Restriction* r = nullptr;
      for (const group::Restriction& x : aug_.restrictions)
        if (x.factor == fi) r = &x;
      return r;
    };
    // a random member of factor fi on its slots without the labels `drop`, with the slots `extra` (true: drawn, or no slot)
    const auto member = [&](int fi, const std::vector<int>& drop, const std::vector<modp::Slot>& extra, modp::Rng& r, int& label,
                            std::vector<modp::Tensor>& nodes) {
      std::vector<modp::Slot> sl;
      for (const modp::Slot& x : lay.slots[static_cast<std::size_t>(fi)])
        if (std::find(drop.begin(), drop.end(), x.label) == drop.end()) sl.push_back(x);
      sl.insert(sl.end(), extra.begin(), extra.end());
      if (sl.empty()) return true;
      return modp::random_member(f, aug_.factors[static_cast<std::size_t>(fi)], sl, r, label, nodes, restriction_of(fi));
    };
    const auto swapped = [&](std::vector<modp::Tensor> nodes, std::size_t from, std::size_t to, int a, int b) {
      for (std::size_t t = from; t < to && t < nodes.size(); ++t)
        for (int& x : nodes[t].labels) x = x == a ? b : x == b ? a : x;
      return nodes;
    };
    modp::Echelon nech{&f, points.size() * F, {}, {}};
    // one draw of family `fam`: its value vector (empty: no member on these slots)
    const auto null_draw = [&](char fam, modp::Rng& r) {
      std::vector<std::uint64_t> v;
      std::vector<modp::Tensor> nodes;
      int label = lay.next_label;
      const std::size_t fs_ = static_cast<std::size_t>(f_spin), fg_ = static_cast<std::size_t>(f_gauge);
      bool ok = true, antisym = false;
      std::size_t from = 0, to = 0;
      int sa = -1, sb = -1;  // the labels exchanged for the antisymmetric part
      if (fam == 'g' || fam == 'j') {
        const std::size_t pX = posX[r.below(posX.size())], pP = posP[r.below(posP.size())];
        const modp::Slot sX = slot_on(pX, fs_), sP = slot_on(pP, fs_), gX = slot_on(pX, fg_), gP = slot_on(pP, fg_);
        if (fam == 'g') {  // spin: the others, delta on the pair; gauge: the others and a, the pair's antisymmetric part to a
          ok = member(f_spin, {sX.label, sP.label}, {}, r, label, nodes) &&
               modp::random_member(f, aug_.factors[fs_], {sX, sP}, r, label, nodes, restriction_of(f_spin));
          modp::Slot a = gX;
          a.label = label++;
          ok = ok && member(f_gauge, {gX.label, gP.label}, {a}, r, label, nodes);
          from = nodes.size();
          ok = ok && modp::random_member(f, aug_.factors[fg_], {a, gX, gP}, r, label, nodes, restriction_of(f_gauge));
          to = nodes.size(), antisym = true, sa = gX.label, sb = gP.label;
        } else {  // spin: any member, antisymmetric in the pair; gauge: the others, delta on the pair
          from = nodes.size();
          ok = member(f_spin, {}, {}, r, label, nodes);
          to = nodes.size(), antisym = true, sa = sX.label, sb = sP.label;
          ok = ok && member(f_gauge, {gX.label, gP.label}, {}, r, label, nodes) &&
               modp::random_member(f, aug_.factors[fg_], {gX, gP}, r, label, nodes, restriction_of(f_gauge));
        }
      } else if (fam == 'q') {  // gauge: the others, delta on (Pi, psi); spin: the others and a spinor al, Gamma(Pi, al, psi)
        const std::size_t pP = posP[r.below(posP.size())], pF = posF[r.below(posF.size())];
        const modp::Slot sP = slot_on(pP, fs_), sF = slot_on(pF, fs_), gP = slot_on(pP, fg_), gF = slot_on(pF, fg_);
        modp::Slot al = sF;
        al.label = label++;
        ok = member(f_spin, {sP.label, sF.label}, {al}, r, label, nodes) &&
             modp::random_member(f, aug_.factors[fs_], {sP, al, sF}, r, label, nodes, restriction_of(f_spin)) &&
             member(f_gauge, {gP.label, gF.label}, {}, r, label, nodes) &&
             modp::random_member(f, aug_.factors[fg_], {gP, gF}, r, label, nodes, restriction_of(f_gauge));
      } else {  // 'h': delta, delta on a pair of Pi
        const std::size_t i1 = r.below(posP.size());
        std::size_t i2 = r.below(posP.size() - 1);
        if (i2 >= i1) ++i2;
        const std::size_t p1 = posP[i1], p2 = posP[i2];
        const modp::Slot s1 = slot_on(p1, fs_), s2 = slot_on(p2, fs_), g1 = slot_on(p1, fg_), g2 = slot_on(p2, fg_);
        ok = member(f_spin, {s1.label, s2.label}, {}, r, label, nodes) &&
             modp::random_member(f, aug_.factors[fs_], {s1, s2}, r, label, nodes, restriction_of(f_spin)) &&
             member(f_gauge, {g1.label, g2.label}, {}, r, label, nodes) &&
             modp::random_member(f, aug_.factors[fg_], {g1, g2}, r, label, nodes, restriction_of(f_gauge));
      }
      if (!ok) return v;
      std::vector<modp::Tensor> other;
      if (antisym) other = swapped(nodes, from, to, sa, sb);
      to_weight_basis(f, ctx.weights(), kinds, nodes);
      v = evaluate(nodes);
      if (antisym) {
        to_weight_basis(f, ctx.weights(), kinds, other);
        const std::vector<std::uint64_t> w = evaluate(other);
        for (std::size_t x = 0; x < v.size(); ++x) v[x] = f.sub(v[x], w[x]);
      }
      return v;
    };
    if (f_spin >= 0 && f_gauge >= 0)
      for (const char fam : nullfree) {
        const bool possible = fam == 'g' || fam == 'j' ? !posX.empty() && !posP.empty()
                              : fam == 'q' ? !posP.empty() && !posF.empty()
                              : fam == 'h' ? posP.size() >= 2 : false;
        if (!possible) continue;
        modp::Rng nrng(space_seed ^ (0x6E756C6C00ull + static_cast<std::uint64_t>(fam)));
        for (int fails = 0; fails < stall && static_cast<std::int64_t>(nech.rows.size()) < out.expected;) {
          ++out.null_draws;
          std::vector<std::uint64_t> v = null_draw(fam, nrng);
          if (!v.empty() && nech.offer(std::move(v))) fails = 0;
          else ++fails;
        }
      }
    out.null_rank = static_cast<std::int64_t>(nech.rows.size());
    if (out.null_rank > 0) {
      const std::size_t m = out.members.size(), PF = points.size() * F;
      std::vector<UnitBasis::Sector> kept_sectors;
      for (UnitBasis::Sector& sec : out.sectors) {
        modp::Echelon e = nech;
        UnitBasis::Sector part{sec.label, sec.real, {}, {}, {}, sec.signs};
        for (std::size_t k = 0; k < sec.rows.size(); ++k) {
          std::vector<std::uint64_t> w(PF, 0);  // the row's lambda part at the points
          for (std::size_t j = 0; j < m; ++j) {
            const std::uint64_t c = sec.rows[k][j];
            if (!c) continue;
            for (std::size_t x = 0; x < PF; ++x)
              if (vecs[j][x]) w[x] = f.add(w[x], f.mul(c, vecs[j][x]));
          }
          if (!e.offer(std::move(w))) {
            ++out.null_dropped;
            continue;
          }
          part.rows.push_back(std::move(sec.rows[k]));
          if (k < sec.unit.size()) part.unit.push_back(sec.unit[k]);
          if (k < sec.scale.size()) part.scale.push_back(sec.scale[k]);
        }
        if (!part.rows.empty()) kept_sectors.push_back(std::move(part));
      }
      out.sectors = std::move(kept_sectors);
    }
  }
  out.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  return out;
}

std::string irrep_key(const group::Irrep& x) {
  std::string key;
  for (const auto& d : x.dynkin) {
    key += '(';
    for (int v : d) key += std::to_string(v) + ' ';
    key += ')';
  }
  for (const auto& c : x.charge)
    for (const auto& q : c) key += 'q' + q.str();
  return key;
}

std::map<std::string, IrrepCensus> operator_census(const Plan& plan) {
  std::vector<group::LetterRep> reps;
  for (const auto& l : plan.letters) reps.push_back(l.rep);
  group::SectorSpaces spaces(plan.factors, reps, plan.restrictions);
  const exact::Rational L(plan.level);
  std::map<std::string, IrrepCensus> out;
  std::vector<int> counts(plan.letters.size(), 0);
  std::function<void(std::size_t, exact::Rational)> descend = [&](std::size_t letter, exact::Rational w) {
    if (letter == counts.size()) {
      for (const auto& [irrep, mult] : spaces.decompose(counts)) {
        IrrepCensus& c = out[irrep_key(irrep)];
        c.irrep = irrep;
        c.contents.emplace_back(counts, mult);
        c.operators += mult;
      }
      return;
    }
    for (int n = 0;; ++n) {
      if (w > L) break;
      counts[letter] = n;
      descend(letter + 1, w);
      w += plan.letters[letter].weight;
    }
    counts[letter] = 0;
  };
  descend(0, exact::Rational(0));
  return out;
}


std::optional<UnitBasis> replay_units(const UnitBasis& u1, const modp::Fp& f1, const UnitBasis& u2, const modp::Fp& f2,
                                      const modp::Fp& f) {
  if (f1.p == f2.p) throw std::logic_error("units replay: the two selections must be over different primes");
  return replay_units(u1, f1, &u2, &f2, f);
}

std::optional<UnitBasis> replay_units(const UnitBasis& u1, const modp::Fp& f1, const UnitBasis* u2, const modp::Fp* f2,
                                      const modp::Fp& f) {
  // one selection alone: its prime must leave the margin (a value 40 bits below it is the exact one but with
  // probability ~2^-34; a small Gaussian integer, one of 81, is matched by another value's residue with probability 81/p)
  const int pbits = 64 - __builtin_clzll(f1.p);
  if (!u2 && pbits < 48) return std::nullopt;
  if (u2 && (u1.counts != u2->counts || u1.label != u2->label || u1.members != u2->members || u1.factors != u2->factors ||
             u1.factor_keys != u2->factor_keys || u1.parts_of != u2->parts_of || u1.points != u2->points ||
             u1.sectors.size() != u2->sectors.size() || u1.actions.size() != u2->actions.size()))
    return std::nullopt;
  // x1 over f1 (and x2 over f2) as one exact number (false: no form found, or the two primes disagree)
  const auto lift = [&](std::uint64_t x1, std::uint64_t x2, exact::QI& z) {
    for (int a = -4; a <= 4; ++a)
      for (int b = -4; b <= 4; ++b)
        if (f1.add(f1.from_int(a), f1.mul(f1.from_int(b), f1.i)) == x1) {
          z = exact::QI(exact::Rational(a), exact::Rational(b));
          return !f2 || f2->from_qi(z) == x2;
        }
    for (int form = 0; form < 2; ++form) {  // a rational, i times one
      fmpz_t x, M;
      fmpz_init(x), fmpz_init(M);
      fmpz_set_ui(x, form ? f1.mul(x1, f1.inv(f1.i)) : x1), fmpz_set_ui(M, f1.p);
      exact::Rational q;
      const bool ok = fmpq_reconstruct_fmpz(q.get(), x, M) != 0;
      fmpz_clear(x), fmpz_clear(M);
      if (!ok) continue;
      z = form ? exact::QI(exact::Rational(0), q) : exact::QI(q);
      if (f2) {
        if (f2->from_qi(z) == x2) return true;
      } else if (static_cast<int>(fmpz_bits(fmpq_numref(q.get())) + fmpz_bits(fmpq_denref(q.get()))) + 40 <= pbits) {
        return true;
      }
    }
    return false;
  };
  const auto lift_into = [&](std::uint64_t x1, std::uint64_t x2, std::uint64_t& out) {
    exact::QI z;
    if (!lift(x1, x2, z)) return false;
    out = f.from_qi(z);
    return true;
  };
  const UnitBasis& v = u2 ? *u2 : u1;  // the structure the replay keeps
  UnitBasis out = v;
  out.values.clear();
  for (std::size_t s = 0; s < out.sectors.size(); ++s) {
    const auto& a = u1.sectors[s];
    auto& b = out.sectors[s];
    if (a.label != b.label || a.real != b.real || a.unit != b.unit || a.signs != b.signs || a.rows.size() != b.rows.size() ||
        a.scale.size() != b.scale.size())
      return std::nullopt;
    for (std::size_t r = 0; r < b.rows.size(); ++r) {
      if (a.rows[r].size() != b.rows[r].size()) return std::nullopt;
      for (std::size_t c = 0; c < b.rows[r].size(); ++c)
        if (!lift_into(a.rows[r][c], v.sectors[s].rows[r][c], b.rows[r][c])) return std::nullopt;
    }
    for (std::size_t r = 0; r < b.scale.size(); ++r)
      if (!lift_into(a.scale[r], v.sectors[s].scale[r], b.scale[r])) return std::nullopt;
  }
  for (std::size_t k = 0; k < out.actions.size(); ++k) {
    const UnitAction& a = u1.actions[k];
    UnitAction& b = out.actions[k];
    if (a.name != b.name || a.antilinear != b.antilinear || a.plus != b.plus || a.minus != b.minus || a.square != b.square ||
        a.matrix.size() != b.matrix.size())
      return std::nullopt;
    for (std::size_t r = 0; r < b.matrix.size(); ++r) {
      if (a.matrix[r].size() != b.matrix[r].size()) return std::nullopt;
      for (std::size_t c = 0; c < b.matrix[r].size(); ++c)
        if (!lift_into(a.matrix[r][c], v.actions[k].matrix[r][c], b.matrix[r][c])) return std::nullopt;
    }
  }
  return out;
}

}  // namespace mqm::plan
