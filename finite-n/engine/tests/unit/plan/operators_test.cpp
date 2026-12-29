// Compiled model operators (plan/operators.h) against step 1's expansion: the bosonic part of each Hamiltonian, evaluated
// at a random commuting point modulo p, equals the step-1 Weyl symbol's bosonic monomials there (no ordering
// corrections arise between commuting letters). Loops over model files and parameters; nothing is special-cased.
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <fstream>
#include <map>
#include <stdexcept>
#include <iterator>
#include <string>

#include "algebra/weyl.h"
#include "model/expand.h"
#include "model/parse.h"
#include "plan/plan.h"
#include "tensor/modp.h"
#include "tensor/modp_graded.h"
#include "plan/operators.h"

using namespace mqm;

static int failures = 0;
#define CHECK(c)                                                                \
  do {                                                                          \
    if (!(c)) {                                                                 \
      std::fprintf(stderr, "%s:%d: FAILED: %s\n", __FILE__, __LINE__, #c);      \
      ++failures;                                                               \
    }                                                                           \
  } while (0)

static std::string read_file(const std::string& path) {
  std::ifstream in(path, std::ios::binary);
  return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
}

static void bosonic_hamiltonian(const char* file, const char* name, const char* set) {
  const model::Model m = model::parse_model(read_file(std::string(MQM_MODELS_DIR) + "/" + file + ".model"), file, name);
  const model::ExpandedModel ex = model::expand(m, model::Settings::parse(set));
  plan::PlanOptions po;
  po.level = 4;
  const plan::Plan pl = plan::make_plan(m, ex, po);
  const modp::Fp f = modp::make_field();
  modp::Rng rng(2024);
  // a random value per component, letter by letter (row-major over the letter's slots, as step 1 numbers them)
  const auto& letters = ex.components.letters();
  std::vector<std::uint64_t> x;
  for (const auto& L : letters) {
    std::size_t n = 1;
    for (int d : L.dims) n *= static_cast<std::size_t>(d);
    for (std::size_t k = 0; k < n; ++k) x.push_back(rng.below(f.p));
  }
  // step 1: the bosonic monomials of the Hamiltonian's Weyl symbol at x
  std::uint64_t want = 0;
  const auto& H = ex.op(m.hamiltonian);
  for (const auto& [mono, poly] : H.components.at(0).terms()) {
    if (!mono.fermions.empty()) continue;
    std::uint64_t v = f.from_qi(poly.evaluate({}));
    for (auto [c, e] : mono.bosons)
      for (std::uint32_t k = 0; k < e; ++k) v = f.mul(v, x[c]);
    want = f.add(want, v);
  }
  // compiled: every term without fermion letters, each letter occurrence given its components at x
  std::uint64_t got = 0;
  for (const plan::CompiledTerm& t : plan::compile_operator(f, m, ex, pl, m.hamiltonian)) {
    bool fermionic = false;
    for (const plan::LetterUse& u : t.letters) fermionic = fermionic || pl.letters[u.letter].fermion;
    if (fermionic) continue;
    std::vector<modp::Tensor> net = t.nodes;
    for (const plan::LetterUse& u : t.letters) {
      const auto& L = letters[u.letter];
      modp::Tensor lt;
      lt.labels = u.labels;
      lt.dims = L.dims;  // the plan's part order is the declaration order here (checked by the slot sizes)
      std::size_t n = 1;
      for (int d : L.dims) n *= static_cast<std::size_t>(d);
      lt.data.assign(x.begin() + L.first, x.begin() + L.first + static_cast<std::ptrdiff_t>(n));
      net.push_back(std::move(lt));
    }
    got = f.add(got, f.mul(f.from_qi(t.coefficient), modp::contract_all(f, std::move(net))));
  }
  std::printf("%s %s: bosonic H, compiled %llu vs step 1 %llu\n", name, set, static_cast<unsigned long long>(got),
              static_cast<unsigned long long>(want));
  CHECK(got == want);
}

// The two-fermion part of the Hamiltonian at a Grassmann point Psi = theta_1 v_1 + theta_2 v_2 (bosons at x): the compiled
// terms (fermions in written order, canonical sign) against step 1's monomials theta_f1 theta_f2.
static void fermionic_hamiltonian(const char* file, const char* name, const char* set) {
  const model::Model m = model::parse_model(read_file(std::string(MQM_MODELS_DIR) + "/" + file + ".model"), file, name);
  const model::ExpandedModel ex = model::expand(m, model::Settings::parse(set));
  plan::PlanOptions po;
  po.level = 4;
  const plan::Plan pl = plan::make_plan(m, ex, po);
  const modp::Fp f = modp::make_field();
  modp::Rng rng(77);
  const auto& letters = ex.components.letters();
  std::vector<std::uint64_t> x, v1, v2;  // per component: boson value, and the two fermion vectors
  for (const auto& L : letters) {
    std::size_t n = 1;
    for (int d : L.dims) n *= static_cast<std::size_t>(d);
    for (std::size_t k = 0; k < n; ++k) x.push_back(rng.below(f.p)), v1.push_back(rng.below(f.p)), v2.push_back(rng.below(f.p));
  }
  std::uint64_t want = 0;
  for (const auto& [mono, poly] : ex.op(m.hamiltonian).components.at(0).terms()) {
    if (mono.fermions.size() != 2) continue;
    const auto a = mono.fermions[0], b = mono.fermions[1];
    std::uint64_t v = f.sub(f.mul(v1[a], v2[b]), f.mul(v2[a], v1[b]));  // theta_1 theta_2 coefficient
    v = f.mul(v, f.from_qi(poly.evaluate({})));
    for (auto [c, e] : mono.bosons)
      for (std::uint32_t k = 0; k < e; ++k) v = f.mul(v, x[c]);
    want = f.add(want, v);
  }
  const modp::Subsets sub(2);
  std::uint64_t got = 0;
  for (const plan::CompiledTerm& t : plan::compile_operator(f, m, ex, pl, m.hamiltonian)) {
    int nf = 0;
    for (const plan::LetterUse& u : t.letters) nf += pl.letters[u.letter].fermion ? 1 : 0;
    if (nf != 2) continue;
    std::vector<modp::GTensor> net;
    for (const modp::Tensor& n : t.nodes) net.push_back(modp::from_plain(n));
    int pos = 0;
    for (const plan::LetterUse& u : t.letters) {
      const auto& L = letters[u.letter];
      std::size_t n = 1;
      for (int d : L.dims) n *= static_cast<std::size_t>(d);
      if (!pl.letters[u.letter].fermion) {
        modp::Tensor lt{u.labels, L.dims, std::vector<std::uint64_t>(x.begin() + L.first, x.begin() + L.first + static_cast<std::ptrdiff_t>(n))};
        net.push_back(modp::from_plain(lt));
      } else {
        const std::vector<std::uint64_t> a(v1.begin() + L.first, v1.begin() + L.first + static_cast<std::ptrdiff_t>(n));
        const std::vector<std::uint64_t> b(v2.begin() + L.first, v2.begin() + L.first + static_cast<std::ptrdiff_t>(n));
        modp::GTensor g = modp::fermion_point(f, sub, u.labels, L.dims, {0, 1}, {&a, &b});
        g.fpos = {pos++};
        net.push_back(std::move(g));
      }
    }
    got = f.add(got, f.mul(f.from_qi(t.coefficient), modp::gcontract_top(f, sub, std::move(net))));
  }
  std::printf("%s %s: two-fermion H, compiled %llu vs step 1 %llu\n", name, set, static_cast<unsigned long long>(got),
              static_cast<unsigned long long>(want));
  CHECK(got == want);
}

// Any operator, every open-index value: compiled terms grouped by (fermions, letters) against step 1's monomials of the
// same type at a Grassmann point (theta_1..theta_nf with vectors v_k); lower-degree ordering corrections are not compared
// here (they come from the Moyal products, docs/ROWS.md item 3).
static void operator_groups(const char* file, const char* name, const char* set, const std::string& opname) {
  const model::Model m = model::parse_model(read_file(std::string(MQM_MODELS_DIR) + "/" + file + ".model"), file, name);
  const model::ExpandedModel ex = model::expand(m, model::Settings::parse(set));
  plan::PlanOptions po;
  po.level = 4;
  const plan::Plan pl = plan::make_plan(m, ex, po);
  const modp::Fp f = modp::make_field();
  modp::Rng rng(91);
  const auto& letters = ex.components.letters();
  constexpr int kMaxF = 4;
  std::vector<std::uint64_t> x;
  std::vector<std::vector<std::uint64_t>> v(kMaxF);
  for (const auto& L : letters) {
    std::size_t n = 1;
    for (int d : L.dims) n *= static_cast<std::size_t>(d);
    for (std::size_t k = 0; k < n; ++k) {
      x.push_back(rng.below(f.p));
      for (auto& vv : v) vv.push_back(rng.below(f.p));
    }
  }
  const auto& op = ex.op(opname);
  const auto terms = plan::compile_operator(f, m, ex, pl, opname);
  std::size_t opens = 1;
  for (int d : op.open_dims) opens *= static_cast<std::size_t>(d);
  int checked = 0, bad = 0;
  for (std::size_t o = 0; o < opens && o < 6; ++o) {
    std::map<std::pair<int, int>, std::uint64_t> want, got;
    for (const auto& [mono, poly] : op.components.at(o).terms()) {
      const int nf = static_cast<int>(mono.fermions.size());
      if (nf > kMaxF) continue;
      // coefficient of theta_1..theta_nf: the determinant of v_k at the fermion components, in monomial order
      std::vector<int> perm(nf);
      for (int k = 0; k < nf; ++k) perm[k] = k;
      std::uint64_t det = 0;
      do {
        int sgn = 1;
        for (int a = 0; a < nf; ++a)
          for (int b = a + 1; b < nf; ++b)
            if (perm[a] > perm[b]) sgn = -sgn;
        std::uint64_t prod = 1;
        for (int k = 0; k < nf; ++k) prod = f.mul(prod, v[perm[k]][mono.fermions[k]]);
        det = sgn > 0 ? f.add(det, prod) : f.sub(det, prod);
      } while (std::next_permutation(perm.begin(), perm.end()));
      std::uint64_t val = f.mul(det, f.from_qi(poly.evaluate({})));
      for (auto [c, e] : mono.bosons)
        for (std::uint32_t k = 0; k < e; ++k) val = f.mul(val, x[c]);
      auto& w = want[{nf, mono.degree()}];
      w = f.add(w, val);
    }
    // the open index value o, row-major over the open slots
    std::vector<int> ov(op.open_dims.size());
    {
      std::size_t r = o;
      for (int k = static_cast<int>(op.open_dims.size()) - 1; k >= 0; --k) ov[k] = static_cast<int>(r % op.open_dims[k]), r /= op.open_dims[k];
    }
    for (const plan::CompiledTerm& t : terms) {
      int nf = 0;
      for (const plan::LetterUse& u : t.letters) nf += pl.letters[u.letter].fermion ? 1 : 0;
      const modp::Subsets sub(nf);
      std::vector<modp::GTensor> net;
      for (const modp::Tensor& n : t.nodes) net.push_back(modp::from_plain(n));
      for (std::size_t k = 0; k < t.open.size(); ++k) {
        modp::Tensor unit{{t.open[k]}, {op.open_dims[k]}, std::vector<std::uint64_t>(op.open_dims[k], 0)};
        unit.data[ov[k]] = 1;
        net.push_back(modp::from_plain(unit));
      }
      int pos = 0;
      std::vector<int> thetas;
      for (int k = 0; k < nf; ++k) thetas.push_back(k);
      std::vector<std::vector<std::uint64_t>> store;
      for (const plan::LetterUse& u : t.letters) {
        const auto& L = letters[u.letter];
        std::size_t n = 1;
        for (int d : L.dims) n *= static_cast<std::size_t>(d);
        if (!pl.letters[u.letter].fermion) {
          modp::Tensor lt{u.labels, L.dims, std::vector<std::uint64_t>(x.begin() + L.first, x.begin() + L.first + static_cast<std::ptrdiff_t>(n))};
          net.push_back(modp::from_plain(lt));
        } else {
          std::vector<std::vector<std::uint64_t>> vecs(nf);
          std::vector<const std::vector<std::uint64_t>*> ptr;
          for (int k = 0; k < nf; ++k) vecs[k].assign(v[k].begin() + L.first, v[k].begin() + L.first + static_cast<std::ptrdiff_t>(n));
          for (int k = 0; k < nf; ++k) ptr.push_back(&vecs[k]);
          modp::GTensor g = modp::fermion_point(f, sub, u.labels, L.dims, thetas, ptr);
          g.fpos = {pos++};
          net.push_back(std::move(g));
        }
      }
      const std::uint64_t val = f.mul(f.from_qi(t.coefficient), modp::gcontract_top(f, sub, std::move(net)));
      auto& g2 = got[{nf, static_cast<int>(t.letters.size())}];
      g2 = f.add(g2, val);
    }
    for (const auto& [key, val] : got) {
      ++checked;
      if (want[key] != val) ++bad;
    }
  }
  std::printf("%s %s: %s, %d (open value, type) groups, %d differ\n", name, set, opname.c_str(), checked, bad);
  CHECK(bad == 0 && checked > 0);
}

// ---- complete Weyl symbols and Moyal products (docs/ROWS.md item 3) ----
// A Grassmann point: per component a boson value x and kMaxF fermion vectors v_k (Psi_c = sum_k theta_k v_k[c]). Each
// group (fermions nf, degree) of a symbol is read as the coefficient of theta_1 .. theta_nf at the point.
namespace weyl_check {

constexpr int kMaxF = 6;

struct Point {
  std::vector<std::uint64_t> x;
  std::vector<std::vector<std::uint64_t>> v;
};

Point random_point(const modp::Fp& f, const model::ExpandedModel& ex, std::uint64_t seed) {
  modp::Rng rng(seed);
  Point pt;
  pt.v.resize(kMaxF);
  for (const auto& L : ex.components.letters()) {
    std::size_t n = 1;
    for (int d : L.dims) n *= static_cast<std::size_t>(d);
    for (std::size_t k = 0; k < n; ++k) {
      pt.x.push_back(rng.below(f.p));
      for (auto& vv : pt.v) vv.push_back(rng.below(f.p));
    }
  }
  return pt;
}

using Groups = std::map<std::pair<int, int>, std::uint64_t>;

Groups symbol_groups(const modp::Fp& f, const algebra::Symbol& s, const Point& pt) {
  Groups out;
  for (const auto& [mono, poly] : s.terms()) {
    const int nf = static_cast<int>(mono.fermions.size());
    if (nf > kMaxF) throw std::runtime_error("weyl_check: more fermions than the point carries");
    std::vector<int> perm(nf);
    for (int k = 0; k < nf; ++k) perm[k] = k;
    std::uint64_t det = 0;
    do {
      int sgn = 1;
      for (int a = 0; a < nf; ++a)
        for (int b = a + 1; b < nf; ++b)
          if (perm[a] > perm[b]) sgn = -sgn;
      std::uint64_t prod = 1;
      for (int k = 0; k < nf; ++k) prod = f.mul(prod, pt.v[perm[k]][mono.fermions[k]]);
      det = sgn > 0 ? f.add(det, prod) : f.sub(det, prod);
    } while (std::next_permutation(perm.begin(), perm.end()));
    std::uint64_t val = f.mul(det, f.from_qi(poly.evaluate({})));
    for (auto [c, e] : mono.bosons)
      for (std::uint32_t k = 0; k < e; ++k) val = f.mul(val, pt.x[c]);
    auto& w = out[{nf, mono.degree()}];
    w = f.add(w, val);
  }
  return out;
}

// The terms (graded-symmetric letters, open labels fixed to the given values) at the point.
Groups term_groups(const modp::Fp& f, const plan::Plan& pl, const model::ExpandedModel& ex,
                   const std::vector<plan::CompiledTerm>& terms, const std::vector<int>& open_dims,
                   const std::vector<int>& open_values, const Point& pt) {
  const auto& letters = ex.components.letters();
  Groups out;
  for (const plan::CompiledTerm& t : terms) {
    int nf = 0;
    for (const plan::LetterUse& u : t.letters) nf += pl.letters[u.letter].fermion ? 1 : 0;
    if (nf > kMaxF) throw std::runtime_error("weyl_check: more fermions than the point carries");
    const modp::Subsets sub(nf);
    std::vector<modp::GTensor> net;
    for (const modp::Tensor& n : t.nodes) net.push_back(modp::from_plain(n));
    if (t.open.size() != open_dims.size()) throw std::runtime_error("weyl_check: open label count");
    for (std::size_t k = 0; k < t.open.size(); ++k) {
      modp::Tensor unit{{t.open[k]}, {open_dims[k]}, std::vector<std::uint64_t>(static_cast<std::size_t>(open_dims[k]), 0)};
      unit.data[static_cast<std::size_t>(open_values[k])] = 1;
      net.push_back(modp::from_plain(unit));
    }
    int pos = 0;
    std::vector<int> thetas;
    for (int k = 0; k < nf; ++k) thetas.push_back(k);
    for (const plan::LetterUse& u : t.letters) {
      const auto& L = letters[u.letter];
      std::size_t n = 1;
      for (int d : L.dims) n *= static_cast<std::size_t>(d);
      const auto from = static_cast<std::ptrdiff_t>(L.first), to = from + static_cast<std::ptrdiff_t>(n);
      if (!pl.letters[u.letter].fermion) {
        modp::Tensor lt{u.labels, L.dims, std::vector<std::uint64_t>(pt.x.begin() + from, pt.x.begin() + to)};
        net.push_back(modp::from_plain(lt));
      } else {
        std::vector<std::vector<std::uint64_t>> vecs(static_cast<std::size_t>(nf));
        std::vector<const std::vector<std::uint64_t>*> ptr;
        for (int k = 0; k < nf; ++k) vecs[k].assign(pt.v[k].begin() + from, pt.v[k].begin() + to);
        for (int k = 0; k < nf; ++k) ptr.push_back(&vecs[k]);
        modp::GTensor g = modp::fermion_point(f, sub, u.labels, L.dims, thetas, ptr);
        g.fpos = {pos++};
        net.push_back(std::move(g));
      }
    }
    const std::uint64_t val = f.mul(f.from_qi(t.coefficient), modp::gcontract_top(f, sub, std::move(net)));
    auto& g2 = out[{nf, static_cast<int>(t.letters.size())}];
    g2 = f.add(g2, val);
  }
  return out;
}

// Every group of either side; returns the number that differ, counts the groups and the nonzero lower-degree ones.
int compare(const Groups& want, const Groups& got, int top, int& checked, int& lower_nonzero) {
  int bad = 0;
  std::map<std::pair<int, int>, int> keys_union;
  for (const auto& [k, _] : want) keys_union[k] = 1;
  for (const auto& [k, _] : got) keys_union[k] = 1;
  for (const auto& [k, _] : keys_union) {
    const auto w = want.count(k) ? want.at(k) : 0, g = got.count(k) ? got.at(k) : 0;
    ++checked;
    if (w != g) {
      ++bad;
      std::fprintf(stderr, "  group (fermions %d, degree %d): step 1 %llu, networks %llu\n", k.first, k.second,
                   static_cast<unsigned long long>(w), static_cast<unsigned long long>(g));
    }
    if (k.second < top && w != 0) ++lower_nonzero;
  }
  return bad;
}

std::vector<int> unravel(std::size_t o, const std::vector<int>& dims) {
  std::vector<int> out(dims.size());
  for (int k = static_cast<int>(dims.size()) - 1; k >= 0; --k)
    out[k] = static_cast<int>(o % static_cast<std::size_t>(dims[k])), o /= static_cast<std::size_t>(dims[k]);
  return out;
}

struct Setup {
  model::Model m;
  model::ExpandedModel ex;
  plan::Plan pl;
};

Setup load(const char* file, const char* name, const char* set, const std::string& extra = "") {
  Setup s{model::parse_model(read_file(std::string(MQM_MODELS_DIR) + "/" + file + ".model") + extra, file, name), {}, {}};
  s.ex = model::expand(s.m, model::Settings::parse(set));
  plan::PlanOptions po;
  po.level = 4;
  s.pl = plan::make_plan(s.m, s.ex, po);
  return s;
}

int top_degree(const Groups& g) {
  int top = 0;
  for (const auto& [k, _] : g) top = std::max(top, k.second);
  return top;
}

}  // namespace weyl_check

// The complete Weyl symbol of an operator (every (fermions, degree) group, ordering corrections included) against step 1,
// for the first open values.
static void weyl_symbol(const char* file, const char* name, const char* set, const std::string& opname,
                        const std::string& extra = "") {
  using namespace weyl_check;
  const Setup s = load(file, name, set, extra);
  const modp::Fp f = modp::make_field();
  const Point pt = random_point(f, s.ex, 4242);
  const auto& op = s.ex.op(opname);
  const auto terms = plan::weyl_expand(f, s.m, s.ex, s.pl, plan::compile_operator(f, s.m, s.ex, s.pl, opname));
  std::size_t opens = 1;
  for (int d : op.open_dims) opens *= static_cast<std::size_t>(d);
  int checked = 0, bad = 0, lower = 0;
  for (std::size_t o = 0; o < opens && o < 6; ++o) {
    const Groups want = symbol_groups(f, op.components.at(o), pt);
    const Groups got = term_groups(f, s.pl, s.ex, terms, op.open_dims, unravel(o, op.open_dims), pt);
    bad += compare(want, got, top_degree(want), checked, lower);
  }
  std::printf("%s %s: Weyl symbol of %s, %d groups (%d nonzero lower-degree), %d differ\n", name, set, opname.c_str(),
              checked, lower, bad);
  CHECK(bad == 0 && checked > 0);
}

// The Moyal product A * B at the network level against step 1's WeylAlgebra::product, every group, several open values.
static void moyal(const char* file, const char* name, const char* set, const std::string& an, const std::string& bn,
                  const std::string& extra = "") {
  using namespace weyl_check;
  const Setup s = load(file, name, set, extra);
  const modp::Fp f = modp::make_field();
  const Point pt = random_point(f, s.ex, 777);
  const algebra::WeylAlgebra alg(s.ex.components);
  const auto& A = s.ex.op(an);
  const auto& B = s.ex.op(bn);
  const auto wa = plan::weyl_expand(f, s.m, s.ex, s.pl, plan::compile_operator(f, s.m, s.ex, s.pl, an));
  const auto wb = plan::weyl_expand(f, s.m, s.ex, s.pl, plan::compile_operator(f, s.m, s.ex, s.pl, bn));
  const auto prod = plan::moyal_product(f, s.m, s.ex, s.pl, wa, wb);
  std::size_t na = 1, nb = 1;
  for (int d : A.open_dims) na *= static_cast<std::size_t>(d);
  for (int d : B.open_dims) nb *= static_cast<std::size_t>(d);
  std::vector<int> dims = A.open_dims;
  dims.insert(dims.end(), B.open_dims.begin(), B.open_dims.end());
  int checked = 0, bad = 0, lower = 0;
  for (std::size_t oa = 0; oa < na && oa < 3; ++oa)
    for (std::size_t ob = 0; ob < nb && ob < 3; ++ob) {
      const algebra::Symbol p = alg.product(A.components.at(oa), B.components.at(ob));
      std::vector<int> values = unravel(oa, A.open_dims);
      const std::vector<int> vb = unravel(ob, B.open_dims);
      values.insert(values.end(), vb.begin(), vb.end());
      const Groups want = symbol_groups(f, p, pt);
      const Groups got = term_groups(f, s.pl, s.ex, prod, dims, values, pt);
      bad += compare(want, got, top_degree(want), checked, lower);
    }
  std::printf("%s %s: %s * %s (%zu terms), %d groups (%d nonzero lower-degree), %d differ\n", name, set, an.c_str(),
              bn.c_str(), prod.size(), checked, lower, bad);
  CHECK(bad == 0 && checked > 0 && lower > 0);
}

// The kept parity: [A, B} = A * B - (-1)^{|A||B|} B * A equals twice the terms of A * B with an odd number of pairs.
static void commutator_parity(const char* file, const char* name, const char* set, const std::string& an,
                              const std::string& bn) {
  using namespace weyl_check;
  const Setup s = load(file, name, set);
  const modp::Fp f = modp::make_field();
  const Point pt = random_point(f, s.ex, 4321);
  auto odd_op = [&](const std::string& n) {
    for (const auto& o : s.m.operators)
      if (o.name == n) return o.parity == model::Parity::odd ? 1 : 0;
    return 0;
  };
  const bool both_odd = odd_op(an) && odd_op(bn);
  const auto& A = s.ex.op(an);
  const auto& B = s.ex.op(bn);
  const auto wa = plan::weyl_expand(f, s.m, s.ex, s.pl, plan::compile_operator(f, s.m, s.ex, s.pl, an));
  const auto wb = plan::weyl_expand(f, s.m, s.ex, s.pl, plan::compile_operator(f, s.m, s.ex, s.pl, bn));
  const auto ab = plan::moyal_product(f, s.m, s.ex, s.pl, wa, wb);
  const auto ba = plan::moyal_product(f, s.m, s.ex, s.pl, wb, wa);
  auto odd = plan::moyal_product(f, s.m, s.ex, s.pl, wa, wb, true, 0, 1);
  for (auto& t : odd) t.coefficient = t.coefficient * exact::QI(2);
  std::vector<int> dab = A.open_dims, dba = B.open_dims;
  dab.insert(dab.end(), B.open_dims.begin(), B.open_dims.end());
  dba.insert(dba.end(), A.open_dims.begin(), A.open_dims.end());
  std::size_t na = 1, nb = 1;
  for (int d : A.open_dims) na *= static_cast<std::size_t>(d);
  for (int d : B.open_dims) nb *= static_cast<std::size_t>(d);
  int checked = 0, bad = 0;
  for (std::size_t oa = 0; oa < na && oa < 3; ++oa)
    for (std::size_t ob = 0; ob < nb && ob < 3; ++ob) {
      std::vector<int> va = unravel(oa, A.open_dims), vb = unravel(ob, B.open_dims);
      std::vector<int> vab = va, vba = vb;
      vab.insert(vab.end(), vb.begin(), vb.end());
      vba.insert(vba.end(), va.begin(), va.end());
      const Groups gab = term_groups(f, s.pl, s.ex, ab, dab, vab, pt);
      const Groups gba = term_groups(f, s.pl, s.ex, ba, dba, vba, pt);
      const Groups godd = term_groups(f, s.pl, s.ex, odd, dab, vab, pt);
      std::map<std::pair<int, int>, int> keys;
      for (const auto& [k, _] : gab) keys[k] = 1;
      for (const auto& [k, _] : gba) keys[k] = 1;
      for (const auto& [k, _] : godd) keys[k] = 1;
      for (const auto& [k, _] : keys) {
        const std::uint64_t x = gab.count(k) ? gab.at(k) : 0, y = gba.count(k) ? gba.at(k) : 0;
        const std::uint64_t full = both_odd ? f.add(x, y) : f.sub(x, y);
        ++checked;
        if (full != (godd.count(k) ? godd.at(k) : 0)) ++bad;
      }
    }
  std::printf("%s %s: [%s, %s} = 2 (odd pairs of %s * %s): %d groups, %d differ\n", name, set, an.c_str(), bn.c_str(),
              an.c_str(), bn.c_str(), checked, bad);
  CHECK(bad == 0 && checked > 0);
}

int main() {
  operator_groups("bfss", "bfss", "N=2", "Q");
  operator_groups("bfss", "bfss", "N=3", "Q");
  operator_groups("bfss", "bfss", "N=2", "G");
  operator_groups("ym", "ym", "N=2,d=3", "G");
  operator_groups("ym", "ym", "N=3,d=3", "G");
  fermionic_hamiltonian("bfss", "bfss", "N=2");
  fermionic_hamiltonian("bfss", "bfss", "N=3");
  bosonic_hamiltonian("ym", "ym", "N=2,d=3");
  bosonic_hamiltonian("ym", "ym", "N=3,d=3");
  bosonic_hamiltonian("ym", "ym", "N=2,d=5");
  bosonic_hamiltonian("bfss", "bfss", "N=2");
  bosonic_hamiltonian("bfss", "bfss", "N=3");
  for (const char* op : {"H", "Q", "G"}) weyl_symbol("bfss", "bfss", "N=2", op);
  for (const char* op : {"H", "Q", "G"}) weyl_symbol("bfss", "bfss", "N=3", op);
  for (const char* op : {"H", "G"}) weyl_symbol("ym", "ym", "N=2,d=3", op);
  {
    const std::string ops =
        "\noperator QP[al: S] odd none = Gamma[I](al, be) Tr(Pi[I] psi[be])\n"
        "operator QX[al: S] odd none = Gamma[I](al, be) Tr(X[I] psi[be])\n"
        "operator QXX[al: S] odd none = GammaAS[I, J](al, be) Tr(X[I] X[J] psi[be])\n";
    moyal("bfss", "bfss", "N=2", "QP", "QX", ops);
    moyal("bfss", "bfss", "N=2", "QX", "QP", ops);
    moyal("bfss", "bfss", "N=2", "QP", "QXX", ops);
    moyal("bfss", "bfss", "N=2", "QXX", "QP", ops);
  }
  moyal("bfss", "bfss", "N=2", "Q", "Q");
  moyal("bfss", "bfss", "N=2", "G", "G");
  moyal("bfss", "bfss", "N=2", "Q", "H");
  moyal("bfss", "bfss", "N=2", "H", "G");
  moyal("bfss", "bfss", "N=3", "Q", "Q");
  moyal("bfss", "bfss", "N=3", "G", "Q");
  moyal("ym", "ym", "N=2,d=3", "G", "G");
  moyal("ym", "ym", "N=3,d=3", "H", "G");
  commutator_parity("bfss", "bfss", "N=2", "Q", "Q");
  commutator_parity("bfss", "bfss", "N=2", "H", "Q");
  commutator_parity("bfss", "bfss", "N=2", "G", "H");
  commutator_parity("bfss", "bfss", "N=3", "Q", "G");
  // declared tensors (n, Pminus) in operators
  {
    const std::string ops =
        "\noperator A1 even none = n[I] Tr(X[I] X[J] X[J])\n"
        "operator A2[I: V] even none = X[I, a] G[a]\n"
        "operator A3 even none = n[I] X[I, a] G[a]\n";
    for (const char* op : {"A1", "A2", "A3"}) weyl_symbol("bfss_deformed", "bfss_deformed", "N=2,theta=0", op, ops);
  }
  for (const char* op : {"Hprime", "Qm", "G"}) weyl_symbol("bfss_deformed", "bfss_deformed", "N=2,theta=0", op);
  moyal("bfss_deformed", "bfss_deformed", "N=2,theta=0", "Qm", "Qm");
  // lower supersymmetry: Spin(2), Spin(3), Spin(5) modules, and the R-symmetry generators through Commutant[r](a, b)
  for (const char* file : {"sym_qm_d3", "sym_qm_d4", "sym_qm_d6"})
    for (const char* op : {"H", "Q"}) weyl_symbol(file, file, "N=2", op);
  for (const char* file : {"sym_qm_d4", "sym_qm_d6"}) weyl_symbol(file, file, "N=2", "R");
  if (failures) std::fprintf(stderr, "rows_compile: %d checks failed\n", failures);
  return failures ? EXIT_FAILURE : EXIT_SUCCESS;
}
