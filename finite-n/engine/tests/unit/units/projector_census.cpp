// projector_census MODEL SETTINGS LEVEL: per open content of a plan factor (the factor, its open letters, lambda there)
// over every block, the counts that decide how the Gram contracts the open letters (docs/GRAM.md §4.2). Counts only:
//   n       monomials of the open letters (the original basis)
//   spaces  weight spaces of those monomials in the weight basis (plan::SlotWeights), the largest n_w
//   k       lambda's part: the left joint kernel of (Z - e_Z(lambda)) summed over the weight spaces (k_w), the largest k_w
//           (spaces above 1536 monomials are skipped: "k>=")
//   e       per original monomial, the weight-basis monomials it expands into (x_c = sum_w Winv[w][c] y_w), mean and max
//           over up to 256 monomials
//   col     the original-basis projector (plan::OpenProjector::packed_column) on up to 24 monomials: entries per column
//           (mean) and milliseconds per column (mean, wall)
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <functional>
#include <map>
#include <set>
#include <string>
#include <vector>

#include <flint/nmod_mat.h>

#include "census.h"
#include "plan/casimirs.h"
#include "plan/open_content.h"
#include "plan/open_operators.h"
#include "plan/open_projector.h"
#include "plan/slot_weights.h"
#include "plan/units.h"
#include "support.h"

using namespace mqm;
using namespace mqm::characters_step_test;
using Open = plan::OpenOperators::Open;

namespace {

void monomials_of(int d, int count, bool fermion, std::vector<std::vector<int>>& out) {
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

// per weight space: lambda's left kernel U (reduced rows), the complement's rows (the reduced row space of the stacked
// Z_o - e_o), the right kernel V normalized to U V = 1; the nonzeros per column of U and of the complement, per row of V
struct SpaceStats {
  long k = 0;
  std::vector<int> u_col, q_col, v_row;  // per monomial of the space
};
SpaceStats kernels(const modp::Fp& f, plan::OpenOperators& ops, const std::vector<std::uint64_t>& eig,
                   const std::vector<Open>& space, std::size_t first_open) {
  const std::size_t n = space.size(), no = ops.ops().size();
  SpaceStats out;
  out.u_col.assign(n, 0), out.q_col.assign(n, 0), out.v_row.assign(n, 0);
  if (no == 0) {
    out.k = static_cast<long>(n);
    std::fill(out.u_col.begin(), out.u_col.end(), 1);
    std::fill(out.v_row.begin(), out.v_row.end(), 1);
    return out;
  }
  std::map<Open, std::size_t> index;
  for (std::size_t i = 0; i < n; ++i) index.emplace(space[i], i);
  nmod_mat_t M, S;  // M: block o = (Z_o - e_o)^T; S: block o = Z_o - e_o
  nmod_mat_init(M, static_cast<slong>(no * n), static_cast<slong>(n), f.p);
  nmod_mat_init(S, static_cast<slong>(no * n), static_cast<slong>(n), f.p);
  plan::Monomial q;
  for (std::size_t o = 0; o < no; ++o)
    for (std::size_t i = 0; i < n; ++i) {
      q.comps.assign(first_open, {});
      for (const auto& c : space[i]) q.comps.push_back(c);
      for (const auto& [m, w] : ops.neighbours(o, q)) {
        const Open part(m.comps.begin() + static_cast<std::ptrdiff_t>(first_open), m.comps.end());
        const auto it = index.find(part);
        if (it == index.end()) throw std::logic_error("an open operator left its weight space");
        auto& x = nmod_mat_entry(M, static_cast<slong>(o * n + it->second), static_cast<slong>(i));
        x = f.add(x, w);
        auto& y = nmod_mat_entry(S, static_cast<slong>(o * n + i), static_cast<slong>(it->second));
        y = f.add(y, w);
      }
      auto& d = nmod_mat_entry(M, static_cast<slong>(o * n + i), static_cast<slong>(i));
      d = f.sub(d, eig[o]);
      auto& d2 = nmod_mat_entry(S, static_cast<slong>(o * n + i), static_cast<slong>(i));
      d2 = f.sub(d2, eig[o]);
    }
  nmod_mat_t N, V;
  nmod_mat_init(N, static_cast<slong>(n), static_cast<slong>(n), f.p);
  nmod_mat_init(V, static_cast<slong>(n), static_cast<slong>(n), f.p);
  const slong k = nmod_mat_nullspace(N, M);   // U^T in N's first k columns
  const slong k2 = nmod_mat_nullspace(V, S);  // V in V's first k2 columns
  if (k != k2) throw std::logic_error("left and right kernels differ in rank");
  out.k = static_cast<long>(k);
  if (k > 0) {
    nmod_mat_t U, Vk, A;
    nmod_mat_init(U, k, static_cast<slong>(n), f.p);
    for (slong r = 0; r < k; ++r)
      for (std::size_t j = 0; j < n; ++j) nmod_mat_entry(U, r, static_cast<slong>(j)) = nmod_mat_entry(N, static_cast<slong>(j), r);
    nmod_mat_rref(U);
    nmod_mat_init(Vk, static_cast<slong>(n), k, f.p);
    for (std::size_t i = 0; i < n; ++i)
      for (slong c = 0; c < k; ++c) nmod_mat_entry(Vk, static_cast<slong>(i), c) = nmod_mat_entry(V, static_cast<slong>(i), c);
    nmod_mat_init(A, k, k, f.p);
    nmod_mat_mul(A, U, Vk);
    if (!nmod_mat_inv(A, A)) throw std::logic_error("U V is singular");
    nmod_mat_t Vn;
    nmod_mat_init(Vn, static_cast<slong>(n), k, f.p);
    nmod_mat_mul(Vn, Vk, A);
    for (std::size_t j = 0; j < n; ++j) {
      for (slong r = 0; r < k; ++r) out.u_col[j] += nmod_mat_entry(U, r, static_cast<slong>(j)) != 0;
      for (slong c = 0; c < k; ++c) out.v_row[j] += nmod_mat_entry(Vn, static_cast<slong>(j), c) != 0;
    }
    nmod_mat_clear(Vn), nmod_mat_clear(A), nmod_mat_clear(Vk), nmod_mat_clear(U);
  }
  // the complement: the reduced row space of S
  nmod_mat_rref(S);
  for (slong r = 0; r < static_cast<slong>(no * n); ++r)
    for (std::size_t j = 0; j < n; ++j) out.q_col[j] += nmod_mat_entry(S, r, static_cast<slong>(j)) != 0;
  nmod_mat_clear(V), nmod_mat_clear(N), nmod_mat_clear(S), nmod_mat_clear(M);
  return out;
}

}  // namespace

int main(int argc, char** argv) {
  std::setvbuf(stdout, nullptr, _IOLBF, 0);
  if (argc < 4) {
    std::fprintf(stderr, "usage: projector_census MODEL SETTINGS LEVEL\n");
    return 2;
  }
  const modp::Fp f = modp::make_field();
  const steps::plan::Output p = plan_of(model_text(argv[1]), argv[1], argv[2], std::atoi(argv[3]), plan::SymmetryMode::all);
  const plan::Plan pl = plan::decode(p.payload);
  plan::OpenContents open(pl);
  const plan::Casimirs cas(pl);
  plan::UnitsContext ctx(f, pl, cas, 0x756E697473ull);
  const plan::SlotWeights& sw = ctx.weights();
  const std::size_t first_open = pl.letters.size();
  std::set<std::string> seen;
  std::printf("%-44s %9s %7s %6s %9s %5s %7s %7s %8s %8s %8s %8s %8s %6s\n", "open content (factor|kind count stat lambda)", "n", "spaces",
              "max_nw", "k", "maxkw", "e_ket", "e_bra", "u_ket", "q_ket", "v_bra", "col_ent", "col_ms", "blocks");
  std::map<std::string, int> blocks_of;
  struct Row {
    std::string key;
    int factor;
    std::vector<plan::OpenLetter> letters;
    group::Irrep lambda;
    bool real_form;
  };
  std::vector<Row> rows;
  for (const auto& [key, b] : units_test::census(pl)) {
    if (!ctx.representative(b.irrep)) continue;
    plan::OpenContent R;
    bool real_form = false;
    try {
      R = open.of(b.irrep);
      real_form = plan::BlockUnits(ctx, R, b.irrep).real_form();
    } catch (const std::exception& e) {
      std::printf("%s: no block (%s)\n", key.c_str(), e.what());
      continue;
    }
    std::map<int, std::vector<plan::OpenLetter>> by_factor;
    for (const auto& l : R.letters) by_factor[l.part.factor].push_back(l);
    for (const auto& [factor, letters] : by_factor) {
      std::string pkey = std::to_string(factor) + (real_form ? "r" : "c");
      for (const auto& l : letters) pkey += "|" + std::to_string(static_cast<int>(l.part.kind)) + std::to_string(l.count) + (l.fermion ? "f" : "b");
      for (std::size_t cc = 0; cc < cas.census().size(); ++cc)
        if (cas.parent(cc) == factor) {
          pkey += " (";
          for (int v : b.irrep.dynkin[cc]) pkey += std::to_string(v) + " ";
          pkey += ")";
        }
      ++blocks_of[pkey];
      if (!seen.insert(pkey).second) continue;
      rows.push_back(Row{pkey, factor, letters, b.irrep, real_form});
    }
  }
  for (const Row& r : rows) {
    plan::OpenContent Rf;
    Rf.letters = r.letters;
    const plan::Plan aug = plan::augmented_plan(pl, Rf);
    const auto lw = sw.letter_weights(aug);
    std::vector<std::vector<std::vector<int>>> per(r.letters.size());
    std::vector<int> counts, kind_index;
    double n = 1;
    for (std::size_t l = 0; l < r.letters.size(); ++l) {
      int d = 1;
      for (int x : plan::letter_dims(aug, static_cast<int>(first_open + l))) d *= x;
      monomials_of(d, r.letters[l].count, r.letters[l].fermion, per[l]);
      counts.push_back(r.letters[l].count);
      n *= static_cast<double>(per[l].size());
      kind_index.push_back(sw.index(r.letters[l].part.factor, r.letters[l].part.kind));
    }
    // weight spaces (the weight basis has the same index set as the components)
    std::map<std::vector<std::uint64_t>, std::vector<Open>> spaces;
    std::vector<Open> all;
    if (n <= static_cast<double>(1 << 21)) {
      Open cur(r.letters.size());
      std::vector<std::uint64_t> w(sw.cartan(), 0);
      std::function<void(std::size_t)> rec = [&](std::size_t l) {
        if (l == r.letters.size()) {
          spaces[w].push_back(cur);
          all.push_back(cur);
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
    std::size_t max_nw = 0;
    for (const auto& [w, s] : spaces) max_nw = std::max(max_nw, s.size());
    // lambda's part per weight space: the kernels and their nonzeros
    long k = 0, max_kw = 0;
    bool skipped = false;
    std::map<std::vector<std::uint64_t>, SpaceStats> stats_of;
    std::map<Open, std::pair<std::vector<std::uint64_t>, std::size_t>> where;  // weight monomial -> (space, index)
    for (const auto& [w, s] : spaces)
      for (std::size_t i = 0; i < s.size(); ++i) where.emplace(s[i], std::make_pair(w, i));
    if (!spaces.empty()) {
      plan::OpenOperators ops(f, aug, first_open, counts, cas, &sw);
      std::vector<std::uint64_t> eig;
      for (const auto& o : ops.ops())
        eig.push_back(o.pfaffian ? cas.pfaffian_eigenvalue(f, o.factor, r.lambda) : f.from_qi(exact::QI(cas.eigenvalue(o.factor, r.lambda))));
      double budget = 0;
      for (const auto& [w, s] : spaces) {
        if (s.size() > 1536 || budget > 4e10) {
          skipped = true;
          continue;
        }
        budget += static_cast<double>(s.size()) * static_cast<double>(s.size()) * static_cast<double>(s.size());
        SpaceStats st = kernels(f, ops, eig, s, first_open);
        k += st.k;
        max_kw = std::max(max_kw, st.k);
        stats_of.emplace(w, std::move(st));
      }
    }
    // per sampled original monomial: its expansion into weight monomials (ket: x_c = sum_w Winv[w][c] y_w; bra: the
    // dual, y_w = sum_c W[c][w] x_c), and the coordinates each side touches (upper bounds: nonzeros summed over terms)
    double e_sum = 0, e_max = 0, u_sum = 0, q_sum = 0, v_sum = 0, eb_sum = 0;
    std::size_t e_n = 0;
    const auto expand = [&](const Open& m, bool bra) {
      std::map<Open, std::uint64_t> poly{{Open(r.letters.size()), 1}};
      for (std::size_t l = 0; l < r.letters.size(); ++l) {
        const plan::SlotWeights::Kind& K = sw.kind(kind_index[l]);
        for (int c : m[l]) {
          std::map<Open, std::uint64_t> next;
          for (const auto& [mono, v] : poly)
            for (std::size_t wi = 0; wi < K.Winv.size(); ++wi) {
              const std::uint64_t x = bra ? K.W[static_cast<std::size_t>(c)][wi] : K.Winv[wi][static_cast<std::size_t>(c)];
              if (!x) continue;
              Open o = mono;
              auto& comps = o[l];
              if (r.letters[l].fermion && std::find(comps.begin(), comps.end(), static_cast<int>(wi)) != comps.end()) continue;
              comps.push_back(static_cast<int>(wi));
              std::sort(comps.begin(), comps.end());
              std::uint64_t& slot = next[o];
              slot = f.add(slot, f.mul(v, x));  // signs of fermion sorting ignored: counts only
            }
          poly = std::move(next);
        }
      }
      return poly;
    };
    {
      modp::Rng rng(0x65787061ull);
      for (int t = 0; t < 256; ++t) {
        Open m(r.letters.size());
        if (!all.empty()) m = all[static_cast<std::size_t>(rng.next() % all.size())];
        else
          for (std::size_t l = 0; l < r.letters.size(); ++l) m[l] = per[l][static_cast<std::size_t>(rng.next() % per[l].size())];
        const auto ket = expand(m, false), bra = expand(m, true);
        for (const auto& [mono, v] : ket) {
          const auto it = where.find(mono);
          if (it == where.end()) continue;
          const auto st = stats_of.find(it->second.first);
          if (st == stats_of.end()) continue;
          u_sum += st->second.u_col[it->second.second], q_sum += st->second.q_col[it->second.second];
        }
        for (const auto& [mono, v] : bra) {
          const auto it = where.find(mono);
          if (it == where.end()) continue;
          const auto st = stats_of.find(it->second.first);
          if (st == stats_of.end()) continue;
          v_sum += st->second.v_row[it->second.second];
        }
        const double sz = static_cast<double>(ket.size());
        e_sum += sz, e_max = std::max(e_max, sz), eb_sum += static_cast<double>(bra.size()), ++e_n;
      }
    }
    // the original-basis projector's columns
    double col_entries = 0, col_ms = 0;
    int cols = 0;
    if (!all.empty() || n <= 1e7) {
      plan::OpenProjector P(f, pl, cas, r.factor, r.letters, r.lambda, r.real_form);
      if (!P.identity()) {
        modp::Rng rng(0x636F6C73ull);
        for (int t = 0; t < 24 && !all.empty(); ++t) {
          const Open& m = all[static_cast<std::size_t>(rng.next() % all.size())];
          const auto t0 = std::chrono::steady_clock::now();
          const auto col = P.packed_column(P.pack(m));
          col_ms += 1e3 * std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
          col_entries += static_cast<double>(col->size());
          ++cols;
        }
      }
    }
    std::printf("%-44s %9.0f %7zu %6zu %8ld%s %5ld %7.1f %7.1f %8.1f %8.1f %8.1f %8.1f %8.3f %6d\n", r.key.c_str(), n, spaces.size(), max_nw, k,
                skipped ? ">" : " ", max_kw, e_n ? e_sum / static_cast<double>(e_n) : 0.0, e_n ? eb_sum / static_cast<double>(e_n) : 0.0, e_n ? u_sum / static_cast<double>(e_n) : 0.0, e_n ? q_sum / static_cast<double>(e_n) : 0.0, e_n ? v_sum / static_cast<double>(e_n) : 0.0, cols ? col_entries / cols : 0.0,
                cols ? col_ms / cols : 0.0, blocks_of[r.key]);
  }
  return 0;
}
