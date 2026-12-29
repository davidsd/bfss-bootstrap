#include "plan/open_content.h"

#include <algorithm>
#include <functional>
#include <set>
#include <tuple>
#include <stdexcept>
#include <utility>

#include "exact/rational.h"

namespace mqm::plan {

namespace {

// -w0 on the Dynkin labels a: the antidominant weight of a's Weyl orbit (simple reflections s_i(mu) = mu - mu_i alpha_i
// while a label is positive), negated
std::vector<int> conjugate_labels(const group::FactorLie& L, const std::vector<int>& a) {
  std::vector<int> mu = a;
  for (bool moved = true; moved;) {
    moved = false;
    for (int i = 0; i < L.rank; ++i) {
      const int c = mu[static_cast<std::size_t>(i)];
      if (c <= 0) continue;
      for (int j = 0; j < L.rank; ++j) mu[static_cast<std::size_t>(j)] -= c * L.cartan[static_cast<std::size_t>(i * L.rank + j)];
      moved = true;
    }
  }
  for (int& x : mu) x = -x;
  return mu;
}

// <lambda, 2 rho-vee> = sum_j 2 k_j a_j with A k = (1, ..., 1), A[i][j] = <alpha_i, alpha_j-vee> (rho-vee = sum_j k_j
// alpha_j-vee pairs to 1 with every simple root)
exact::Rational two_rho_pairing(const group::FactorLie& L, const std::vector<int>& a) {
  const int r = L.rank;
  if (r == 0) return exact::Rational(0);
  std::vector<std::vector<exact::Rational>> m(static_cast<std::size_t>(r), std::vector<exact::Rational>(static_cast<std::size_t>(r + 1)));
  for (int i = 0; i < r; ++i) {
    for (int j = 0; j < r; ++j) m[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] = exact::Rational(L.cartan[static_cast<std::size_t>(i * r + j)]);
    m[static_cast<std::size_t>(i)][static_cast<std::size_t>(r)] = exact::Rational(1);
  }
  for (int c = 0; c < r; ++c) {  // Gauss-Jordan (the Cartan matrix is invertible)
    int p = c;
    while (m[static_cast<std::size_t>(p)][static_cast<std::size_t>(c)].is_zero()) ++p;
    std::swap(m[static_cast<std::size_t>(p)], m[static_cast<std::size_t>(c)]);
    const exact::Rational inv = exact::Rational(1) / m[static_cast<std::size_t>(c)][static_cast<std::size_t>(c)];
    for (auto& x : m[static_cast<std::size_t>(c)]) x *= inv;
    for (int i = 0; i < r; ++i) {
      if (i == c || m[static_cast<std::size_t>(i)][static_cast<std::size_t>(c)].is_zero()) continue;
      const exact::Rational t = m[static_cast<std::size_t>(i)][static_cast<std::size_t>(c)];
      for (int j = 0; j <= r; ++j)
        m[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] -= t * m[static_cast<std::size_t>(c)][static_cast<std::size_t>(j)];
    }
  }
  exact::Rational s(0);
  for (int j = 0; j < r; ++j) s += exact::Rational(2) * m[static_cast<std::size_t>(j)][static_cast<std::size_t>(r)] * exact::Rational(a[static_cast<std::size_t>(j)]);
  return s;
}

std::string key_of(const group::Irrep& x) {
  std::string k;
  for (const auto& d : x.dynkin) {
    k += '(';
    for (int v : d) k += std::to_string(v) + ' ';
    k += ')';
  }
  for (const auto& c : x.charge)
    for (const auto& q : c) k += 'q' + q.str();
  return k;
}

bool trivial(const group::Irrep& x) {
  for (const auto& d : x.dynkin)
    for (int v : d)
      if (v) return false;
  for (const auto& c : x.charge)
    for (const auto& q : c)
      if (!q.is_zero()) return false;
  return true;
}

}  // namespace

group::Irrep conjugate(const std::vector<group::GroupFactor>& census, const group::Irrep& lambda) {
  group::Irrep out = lambda;
  for (std::size_t c = 0; c < census.size(); ++c) {
    out.dynkin[c] = conjugate_labels(group::lie_data(census[c]), lambda.dynkin[c]);
    for (auto& q : out.charge[c]) q = -q;
  }
  return out;
}

RealType real_type(const std::vector<group::GroupFactor>& census, const group::Irrep& lambda) {
  if (!(conjugate(census, lambda) == lambda)) return RealType::complex;
  exact::Rational s(0);
  for (std::size_t c = 0; c < census.size(); ++c) s += two_rho_pairing(group::lie_data(census[c]), lambda.dynkin[c]);
  if (!s.is_integer()) throw std::logic_error("real_type: <lambda, 2 rho-vee> is not an integer");
  // the parity of an integer rational: s / 2 is an integer exactly when s is even
  return (s / exact::Rational(2)).is_integer() ? RealType::real : RealType::quaternionic;
}

struct OpenContents::Impl {
  const Plan* plan = nullptr;
  std::vector<group::GroupFactor> census;
  // per plan factor: its census factors [first, last), its open letter types and their sector spaces, the contents
  // decomposed up to `reach` letters, and per irrep key (of the factor's part) the best content found so far
  struct Factor {
    int first = 0, last = 0;
    std::vector<OpenLetter> types;  // count 1 each; a content gives each its own count
    std::vector<std::int64_t> type_dims;  // per type: the dimension of its kind
    std::unique_ptr<group::SectorSpaces> spaces;
    int reach = 0;
    int reach_now = 0;  // the total count of the contents being decomposed
    std::map<std::string, std::pair<std::vector<int>, std::int64_t>> best;  // key -> (counts, mult) with smallest K
    // (moved, needs epsilon, K x plain dimension, K, open size): first the contents whose every letter a twisted symmetry
    // fixing the irrep maps to itself (moved = 0; such a symmetry, as SU(3)'s C, swaps F and Fbar letters: the Gram splits
    // a block by it only letter by letter, measured 3 SU(3) L8 and 9 L9 blocks left unsplit and complex), then contents
    // without epsilon, then the smallest K times the plain dimension, then K, then the smallest open slots (sum of count x
    // dimension, fermion letters twice; measured: the open size ordered before K, SU(2) L9 units took 1601 candidates
    // instead of 1068, 38 s, and three blocks stalled)
    std::map<std::string, std::tuple<int, int, int, std::int64_t, std::int64_t, std::int64_t>> best_k;
    bool twisted = false;  // an applied symmetry acts on this factor by an outer automorphism (plan::PlanSymmetry::twist)
    std::map<std::string, int> first_reach;                      // the reach at which a key was first held
    std::set<std::string> searched;                              // keys whose margin has been searched
  };
  std::vector<Factor> factors;
  std::int64_t decomposed = 0;

  // lambda restricted to factor f's census factors (the others trivial)
  group::Irrep part(const group::Irrep& lambda, std::size_t f) const {
    group::Irrep x = lambda;
    for (std::size_t c = 0; c < census.size(); ++c)
      if (static_cast<int>(c) < factors[f].first || static_cast<int>(c) >= factors[f].last) {
        for (int& v : x.dynkin[c]) v = 0;
        for (auto& q : x.charge[c]) q = exact::Rational(0);
      }
    return x;
  }

  // every content of factor f's types with total degree in (from, to] (an adjoint letter counts 2, F x Fbar, every other
  // kind 1: measured, by letter count the search met SU(3) (5, 5) first in Sym^5 of the adjoint, K = 21, and never
  // reached Sym^5 F x Sym^5 Fbar, K = 6, of the same degree), decomposed into the best map
  void extend(std::size_t f, int to) {
    Factor& F = factors[f];
    const std::size_t T = F.types.size();
    std::vector<int> counts(T, 0), degree(T, 1);
    for (std::size_t u = 0; u < T; ++u)
      if (F.types[u].part.kind == group::RepKind::adjoint) degree[u] = 2;
    const int from = F.reach;
    std::function<void(std::size_t, int)> walk = [&](std::size_t t, int left) {
      if (t == T) {
        if (left != 0) return;
        ++decomposed;
        const auto dec = F.spaces->decompose(counts);
        std::int64_t K = 0;
        for (const auto& [irrep, mult] : dec) K += mult * mult;
        // epsilon (baryonic) members are needed when the fundamentals and antifundamentals differ in number
        int net = 0;
        for (std::size_t u = 0; u < T; ++u) {
          if (F.types[u].part.kind == group::RepKind::fundamental) net += counts[u];
          if (F.types[u].part.kind == group::RepKind::antifundamental) net -= counts[u];
        }
        std::int64_t size = 0;
        for (std::size_t u = 0; u < T; ++u)
          if (counts[u])
            size += static_cast<std::int64_t>(counts[u]) * F.type_dims[u] * (F.types[u].fermion ? 2 : 1);
        // then K times the plain dimension prod dim^count: the Gram pairs the units through the projector on this content,
        // its work grows with both (measured 2026-10-07 against K first: SU(2) L9 Gram 0.86 vs 6.38 s, SU(3) L9 2.7 vs
        // 15.0 s, the mass-deformed model at L7 0.6 vs 3.9 s; with K first SU(2) L11 and L12 passed 6 GiB, stage matrix 15:38)
        std::int64_t plain = 1;
        for (std::size_t u = 0; u < T; ++u)
          for (int c = 0; c < counts[u]; ++c) plain = std::min<std::int64_t>(plain * F.type_dims[u], std::int64_t{1} << 40);
        bool swapped = false;  // letters an outer automorphism moves to other letters (fundamentals, antifundamentals)
        for (std::size_t u = 0; u < T; ++u)
          if (counts[u] && (F.types[u].part.kind == group::RepKind::fundamental || F.types[u].part.kind == group::RepKind::antifundamental))
            swapped = true;
        for (const auto& [irrep, mult] : dec) {
          const std::string k = key_of(irrep);
          // a content counts for this irrep at the multiplicity its real form needs (1, or 2 when quaternionic). A complex
          // irrep held twice is accepted too, ranked after every content that holds it once: a restriction to SO(2)
          // blocks of a quaternionic spinor module (Spin(5) to its torus) shows each half-integer charge twice in every
          // content (the module's commutant doubles it), and its two functionals then give the block (units.cpp)
          const RealType rt = real_type(census, irrep);
          const std::int64_t need = rt == RealType::quaternionic ? 2 : 1;
          static const bool no_doubled = std::getenv("MQM_NO_DOUBLED") != nullptr;  // TEMP switch (local/d6-excited)
          const bool doubled = !no_doubled && rt == RealType::complex && mult == 2;
          if (mult != need && !doubled) continue;
          const bool fixed = F.twisted && key_of(conjugate(census, irrep)) == k;  // the twisted symmetry maps it to itself
          const std::tuple<int, int, int, std::int64_t, std::int64_t, std::int64_t> cost{doubled ? 1 : 0, fixed && swapped ? 1 : 0, net != 0 ? 1 : 0, K * plain, K, size};
          const auto it = F.best_k.find(k);
          if (it == F.best_k.end()) F.first_reach[k] = F.reach_now;
          if (it == F.best_k.end() || cost < it->second) F.best_k[k] = cost, F.best[k] = {counts, mult};
        }
        return;
      }
      for (int c = 0; c * degree[t] <= left; ++c) {
        counts[t] = c;
        walk(t + 1, left - c * degree[t]);
      }
      counts[t] = 0;
    };
    for (int total = from + 1; total <= to; ++total) {
      F.reach_now = total;
      walk(0, total);
    }
    F.reach = to;
  }
};

OpenContents::OpenContents(const Plan& plan) : impl_(std::make_unique<Impl>()) {
  Impl& I = *impl_;
  I.plan = &plan;
  I.census = group::SectorSpaces(plan.factors, {}, plan.restrictions).group();
  // census factors per plan factor, in order: a restricted factor's blocks are named "<name>.<i>"
  std::size_t c = 0;
  for (std::size_t f = 0; f < plan.factors.size(); ++f) {
    Impl::Factor F;
    F.first = static_cast<int>(c);
    const std::string& name = plan.factors[f].name;
    while (c < I.census.size() && (I.census[c].name == name || I.census[c].name.rfind(name + ".", 0) == 0)) ++c;
    F.last = static_cast<int>(c);
    if (F.last == F.first) throw std::logic_error("OpenContents: no census factor for " + name);
    // the open kinds: the factor's small primitive representations (adjoints and commutant indices are never needed:
    // vectors, spinors, fundamentals and their symmetric and antisymmetric powers reach every irrep)
    const group::GroupFactor& g = plan.factors[f];
    std::vector<group::RepKind> kinds;
    switch (g.type) {
      case group::GroupType::spin:
        kinds = {group::RepKind::vector, group::RepKind::spinor};
        break;
      case group::GroupType::so:
        kinds = {group::RepKind::vector};
        break;
      case group::GroupType::su:
      case group::GroupType::u:
        // the adjoint too: contents without epsilon (as many fundamentals as antifundamentals) are preferred, and an
        // adjoint content often is one (measured: SU(2) spin 3 from Sym^6 F needs three epsilons, whose symmetrized
        // members vanish unless every epsilon joins two different chains, and certification stalled)
        kinds = {group::RepKind::fundamental, group::RepKind::antifundamental, group::RepKind::adjoint};
        break;
      case group::GroupType::sp:
        kinds = {group::RepKind::fundamental};
        break;
      case group::GroupType::u1:
        break;  // a charge: one letter of lambda's charge (OpenContents::of)
    }
    std::vector<group::LetterRep> reps;
    for (group::RepKind k : kinds)
      for (bool fermion : {false, true}) {
        OpenLetter l;
        l.part.factor = static_cast<int>(f);
        l.part.kind = k;
        l.fermion = fermion;
        F.types.push_back(l);
        F.type_dims.push_back(group::dimension(g, k));
        group::LetterRep r;
        r.parts = {l.part};
        r.fermion = fermion;
        reps.push_back(r);
      }
    if (!reps.empty()) F.spaces = std::make_unique<group::SectorSpaces>(plan.factors, reps, plan.restrictions);
    I.factors.push_back(std::move(F));
  }
  for (const PlanSymmetry& s : plan.symmetries)
    if (s.applied)
      for (const int t : s.twist)
        if (t >= 0 && static_cast<std::size_t>(t) < I.factors.size()) I.factors[static_cast<std::size_t>(t)].twisted = true;
}

OpenContents::~OpenContents() = default;
OpenContents::OpenContents(OpenContents&&) noexcept = default;

const std::vector<group::GroupFactor>& OpenContents::census() const { return impl_->census; }
std::int64_t OpenContents::contents_decomposed() const { return impl_->decomposed; }

OpenContent OpenContents::of(const group::Irrep& lambda) {
  Impl& I = *impl_;
  OpenContent out;
  const RealType type = real_type(I.census, lambda);
  const std::int64_t need_total = type == RealType::quaternionic ? 2 : 1;
  const group::Irrep bar = conjugate(I.census, lambda);
  std::int64_t conj = type == RealType::complex ? 1 : 0;  // lambda-bar's multiplicity in R, factor by factor
  for (std::size_t f = 0; f < I.factors.size(); ++f) {
    const group::Irrep p = I.part(lambda, f);
    if (trivial(p)) continue;
    Impl::Factor& F = I.factors[f];
    if (I.plan->factors[f].type == group::GroupType::u1) {  // lambda's charge on this factor: one letter of it
      OpenLetter l;
      l.part.factor = static_cast<int>(f);
      l.part.kind = group::RepKind::charge;
      l.part.charge = p.charge[static_cast<std::size_t>(F.first)][0];
      out.letters.push_back(l);
      conj = 0;  // a nonzero charge q holds no -q
      continue;
    }
    const std::string k = key_of(p);
    while (!F.best.count(k)) {
      if (F.reach >= 16)
        throw std::invalid_argument("OpenContents: no open content of degree up to 16 of " +
                                    group::display_name(I.plan->factors[f]) + " holds the irrep " + k);
      I.extend(f, F.reach + 2);
    }
    // two degrees beyond the first content that holds it: a larger content can have a smaller K (as SU(3)
    // (p, q) from an adjoint and fundamentals against Sym^p F x Sym^q Fbar)
    if (!F.searched.count(k)) {
      F.searched.insert(k);
      const int beyond = std::min(16, F.first_reach[k] + 2);
      if (F.reach < beyond) I.extend(f, beyond);
    }
    const auto& [counts, mult] = F.best.at(k);
    for (std::size_t t = 0; t < counts.size(); ++t)
      if (counts[t]) {
        OpenLetter l = F.types[t];
        l.count = counts[t];
        out.letters.push_back(l);
      }
    out.multiplicity *= mult;
    out.commutant *= std::get<4>(F.best_k.at(k));
    if (conj) conj *= F.spaces->multiplicity(counts, I.part(bar, f));
  }
  out.conjugate_multiplicity = conj;
  // a complex lambda held twice (a doubled content, OpenContents::Impl::extend): two functionals, one per copy
  const bool doubled = type == RealType::complex && out.multiplicity == 2;
  if (out.multiplicity != need_total && !doubled) {
    const std::string why = "parts of different non-real types on different factors (not supported yet)";
    throw std::invalid_argument("OpenContents: the irrep's real form needs one open content across " + why);
  }
  return out;
}

}  // namespace mqm::plan
