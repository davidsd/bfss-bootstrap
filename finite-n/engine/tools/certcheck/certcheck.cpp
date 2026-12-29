// tools/certcheck: verifies one certificate file exactly (docs/FILE_FORMATS.md §10, docs/DESIGN.md §11.6, D15/D16).
//
// Independent of the engine: it includes nothing from src/ and needs only FLINT. It checks that every dual block is
// positive semidefinite by exact symmetric elimination, that the stationarity identity holds coefficient by
// coefficient, and recomputes the certified bound itself; the program's own claim is only compared, never used.
//
// Usage: certcheck FILE.cert   ->  "VERIFIED bound <p/q>", "VERIFIED infeasible" or "REJECTED <reason>" on the first line;
//        a verified certificate adds a second line "SHAPE coordinates=<n> blocks=<d,...> equalities=<r> point=<point>"
//        (block sizes sorted ascending, "-" when there are none), which the gate matches against the point it asked
//        for and the reference's prepared problem (docs/FILE_FORMATS.md §7.4, §10); exit 0 when verified, 1 when
//        rejected, 2 on usage errors.
// Every header statement may appear once, and only before 'objective', so sizes can never change after entries
// were checked against them.
#include <cstdio>
#include <cstring>
#include <fstream>
#include <algorithm>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

#include <flint/fmpq.h>

namespace {

// An exact rational with value semantics.
class Q {
 public:
  Q() { fmpq_init(v_); }
  Q(const Q& o) { fmpq_init(v_); fmpq_set(v_, o.v_); }
  Q& operator=(const Q& o) { fmpq_set(v_, o.v_); return *this; }
  ~Q() { fmpq_clear(v_); }
  fmpq* get() { return v_; }
  const fmpq* get() const { return v_; }
  int sgn() const { return fmpq_sgn(v_); }
  bool is_zero() const { return fmpq_is_zero(v_) != 0; }
  std::string str() const {
    char* s = fmpq_get_str(nullptr, 10, v_);
    std::string out(s);
    flint_free(s);
    return out;
  }
 private:
  fmpq_t v_;
};

struct Rejected {
  std::string why;
};

[[noreturn]] void reject(const std::string& why) { throw Rejected{why}; }

// Strict exact number: -?[0-9]+ or -?[0-9]+/[0-9]+ with a nonzero denominator. Decimals are refused.
Q parse_q(const std::string& s, const std::string& where) {
  size_t i = 0, n = s.size();
  if (i < n && s[i] == '-') ++i;
  size_t d0 = i;
  while (i < n && s[i] >= '0' && s[i] <= '9') ++i;
  if (i == d0) reject("malformed number '" + s + "' in " + where);
  if (i < n) {
    if (s[i] != '/') reject("malformed number '" + s + "' in " + where + " (exact p/q required)");
    ++i;
    size_t q0 = i;
    while (i < n && s[i] >= '0' && s[i] <= '9') ++i;
    if (i == q0 || i != n) reject("malformed number '" + s + "' in " + where);
    bool all_zero = true;
    for (size_t k = q0; k < n; ++k) all_zero = all_zero && s[k] == '0';
    if (all_zero) reject("zero denominator in '" + s + "' in " + where);
  }
  Q q;
  if (fmpq_set_str(q.get(), s.c_str(), 10) != 0) reject("unreadable number '" + s + "' in " + where);
  fmpq_canonicalise(q.get());
  return q;
}

long parse_index(const std::string& s, long lo, long hi, const std::string& where) {
  if (s.empty()) reject("missing index in " + where);
  size_t i = 0;
  if (s[0] == '-') i = 1;
  if (i == s.size()) reject("malformed index '" + s + "' in " + where);
  for (size_t k = i; k < s.size(); ++k)
    if (s[k] < '0' || s[k] > '9') reject("malformed index '" + s + "' in " + where);
  if (s.size() > 12) reject("index out of range '" + s + "' in " + where);
  long v = std::stol(s);
  if (v < lo || v > hi) reject("index " + s + " out of range in " + where);
  return v;
}

struct Problem {
  int sigma = 0;  // 1 minimize, -1 maximize, 0 infeasible
  bool infeasible = false;
  bool has_claim = false;
  std::string point;
  Q claim;
  long n = -1, m = -1, r = -1;
  std::vector<long> dim;
  // F[(b, k)] -> list of (i, j, value), k = -1 for the constant part.
  std::map<std::pair<long, long>, std::vector<std::tuple<long, long, Q>>> F;
  std::map<std::tuple<long, long, long, long>, bool> F_seen;
  std::map<std::pair<long, long>, Q> E;  // (row, k)
  std::vector<Q> rhs;
  std::vector<bool> rhs_seen;
  std::map<long, Q> f;                   // k -> coefficient, k = -1 constant
  std::vector<std::vector<Q>> Y;         // dense lower triangle stored full
  std::vector<std::vector<bool>> Y_seen;
  std::vector<Q> lambda;
  std::vector<bool> lambda_seen;
};

Problem read(const char* path) {
  std::ifstream in(path);
  if (!in) reject(std::string("cannot open ") + path);
  Problem p;
  std::string line;
  int section = 0;  // 0 header, 1 objective, 2 dual
  bool saw_magic = false, saw_end = false, saw_kind = false, saw_sense = false, saw_claim = false;
  std::set<std::string> seen;
  long lineno = 0;
  while (std::getline(in, line)) {
    ++lineno;
    std::string where = "line " + std::to_string(lineno);
    size_t hash = line.find('#');
    if (hash != std::string::npos) line = line.substr(0, hash);
    std::istringstream ss(line);
    std::vector<std::string> t;
    for (std::string w; ss >> w;) t.push_back(w);
    if (t.empty()) continue;
    if (saw_end) reject("content after 'end' at " + where);
    const std::string& h = t[0];
    if (!saw_magic) {
      if (t.size() != 2 || h != "mqm-certificate" || t[1] != "1") reject("first line must be 'mqm-certificate 1'");
      saw_magic = true;
      continue;
    }
    auto need = [&](size_t k) { if (t.size() != k) reject("wrong field count at " + where); };
    static const std::set<std::string> once = {"kind", "sense", "claimed", "point", "coordinates", "blocks",
                                               "equalities", "objective", "dual", "end"};
    static const std::set<std::string> header = {"kind", "sense", "claimed", "point", "coordinates", "blocks",
                                                 "block", "F", "equalities", "E", "rhs"};
    if (once.count(h)) {
      if (seen.count(h)) reject("'" + h + "' appears twice at " + where);
      seen.insert(h);
    }
    if (header.count(h) && section != 0) reject("header statement '" + h + "' after 'objective' at " + where);
    if (h == "kind") {
      need(2);
      if (t[1] == "bound") p.infeasible = false;
      else if (t[1] == "infeasible") p.infeasible = true;
      else reject("unknown kind at " + where);
      saw_kind = true;
    } else if (h == "sense") {
      need(2);
      if (t[1] == "minimize") p.sigma = 1;
      else if (t[1] == "maximize") p.sigma = -1;
      else reject("unknown sense at " + where);
      saw_sense = true;
    } else if (h == "claimed") {
      need(2);
      if (t[1] != "-") { p.claim = parse_q(t[1], where); p.has_claim = true; }
      saw_claim = true;
    } else if (h == "point") {
      // <state>/<objective>/<sense>/<parameters>: four non-empty parts (docs/FILE_FORMATS.md §6, §10).
      need(2);
      std::vector<std::string> parts;
      std::string part;
      for (char ch : t[1]) {
        if (ch == '/') { parts.push_back(part); part.clear(); } else { part += ch; }
      }
      parts.push_back(part);
      if (parts.size() != 4) reject("'point' must have four parts state/objective/sense/parameters at " + where);
      for (const auto& x : parts)
        if (x.empty()) reject("empty part in 'point' at " + where);
      if (parts[2] != "minimize" && parts[2] != "maximize") reject("the sense part of 'point' is not minimize or maximize at " + where);
      p.point = t[1];
    } else if (h == "coordinates") {
      need(2); p.n = parse_index(t[1], 0, 100000000, where);
    } else if (h == "blocks") {
      need(2); p.m = parse_index(t[1], 0, 1000000, where);
      p.dim.assign(p.m, -1);
    } else if (h == "block") {
      need(3);
      if (p.m < 0) reject("'block' before 'blocks' at " + where);
      long b = parse_index(t[1], 0, p.m - 1, where);
      if (p.dim[b] >= 0) reject("block declared twice at " + where);
      p.dim[b] = parse_index(t[2], 1, 100000, where);
    } else if (h == "F") {
      need(6);
      if (p.m < 0 || p.n < 0) reject("'F' before 'coordinates' and 'blocks' at " + where);
      long b = parse_index(t[1], 0, p.m - 1, where);
      if (p.dim[b] < 0) reject("'F' for an undeclared block at " + where);
      long i = parse_index(t[2], 0, p.dim[b] - 1, where), j = parse_index(t[3], 0, p.dim[b] - 1, where);
      if (i < j) reject("'F' entry above the diagonal at " + where);
      long k = parse_index(t[4], -1, p.n - 1, where);
      auto key = std::make_tuple(b, i, j, k);
      if (p.F_seen.count(key)) reject("duplicate 'F' entry at " + where);
      p.F_seen[key] = true;
      p.F[{b, k}].emplace_back(i, j, parse_q(t[5], where));
    } else if (h == "equalities") {
      need(2); p.r = parse_index(t[1], 0, 100000000, where);
      p.rhs.assign(p.r, Q());
      p.rhs_seen.assign(p.r, false);
      p.lambda.assign(p.r, Q());
      p.lambda_seen.assign(p.r, false);
    } else if (h == "E") {
      need(4);
      if (p.r < 0 || p.n < 0) reject("'E' before 'equalities' at " + where);
      long row = parse_index(t[1], 0, p.r - 1, where), k = parse_index(t[2], 0, p.n - 1, where);
      if (p.E.count({row, k})) reject("duplicate 'E' entry at " + where);
      p.E[{row, k}] = parse_q(t[3], where);
    } else if (h == "rhs") {
      need(3);
      if (p.r < 0) reject("'rhs' before 'equalities' at " + where);
      long row = parse_index(t[1], 0, p.r - 1, where);
      if (p.rhs_seen[row]) reject("duplicate 'rhs' entry at " + where);
      p.rhs_seen[row] = true;
      p.rhs[row] = parse_q(t[2], where);
    } else if (h == "objective") {
      need(1); section = 1;
    } else if (h == "f") {
      need(3);
      if (section != 1) reject("'f' outside the objective section at " + where);
      long k = parse_index(t[1], -1, p.n - 1, where);
      if (p.f.count(k)) reject("duplicate 'f' entry at " + where);
      p.f[k] = parse_q(t[2], where);
    } else if (h == "dual") {
      need(1);
      if (p.m < 0) reject("'dual' before 'blocks' at " + where);
      for (long b = 0; b < p.m; ++b)
        if (p.dim[b] < 0) reject("block " + std::to_string(b) + " never declared");
      section = 2;
      p.Y.assign(p.m, {});
      p.Y_seen.assign(p.m, {});
      for (long b = 0; b < p.m; ++b) {
        p.Y[b].assign(p.dim[b] * p.dim[b], Q());
        p.Y_seen[b].assign(p.dim[b] * p.dim[b], false);
      }
    } else if (h == "Y") {
      need(5);
      if (section != 2) reject("'Y' outside the dual section at " + where);
      long b = parse_index(t[1], 0, p.m - 1, where);
      long d = p.dim[b];
      long i = parse_index(t[2], 0, d - 1, where), j = parse_index(t[3], 0, d - 1, where);
      if (i < j) reject("'Y' entry above the diagonal at " + where);
      if (p.Y_seen[b][i * d + j]) reject("duplicate 'Y' entry at " + where);
      p.Y_seen[b][i * d + j] = true;
      Q v = parse_q(t[4], where);
      p.Y[b][i * d + j] = v;
      p.Y[b][j * d + i] = v;
    } else if (h == "lambda") {
      need(3);
      if (section != 2) reject("'lambda' outside the dual section at " + where);
      long row = parse_index(t[1], 0, p.r - 1, where);
      if (p.lambda_seen[row]) reject("duplicate 'lambda' entry at " + where);
      p.lambda_seen[row] = true;
      p.lambda[row] = parse_q(t[2], where);
    } else if (h == "end") {
      need(1); saw_end = true;
    } else {
      reject("unknown statement '" + h + "' at " + where);
    }
  }
  if (!saw_magic || !saw_kind || !saw_sense || !saw_claim || p.point.empty() || p.n < 0 || p.m < 0 || p.r < 0 ||
      section != 2 || !saw_end)
    reject("incomplete certificate (header with point, objective, dual and end are all required)");
  {
    const std::string sense = p.sigma == 1 ? "minimize" : "maximize";
    size_t a = p.point.find('/'), b = p.point.find('/', a + 1), c = p.point.find('/', b + 1);
    if (p.point.substr(b + 1, c - b - 1) != sense) reject("the sense in 'point' differs from the 'sense' line");
  }
  if (p.infeasible) {
    if (p.has_claim) reject("an infeasibility certificate carries no claimed bound");
    p.sigma = 0;
  }
  return p;
}

// <Y_b, F> over full symmetric matrices, F given by its lower-triangle entries.
void add_inner(Q& acc, const std::vector<Q>& Yb, long d, const std::vector<std::tuple<long, long, Q>>& entries) {
  Q term;
  for (const auto& [i, j, v] : entries) {
    fmpq_mul(term.get(), Yb[i * d + j].get(), v.get());
    if (i != j) fmpq_mul_ui(term.get(), term.get(), 2);
    fmpq_add(acc.get(), acc.get(), term.get());
  }
}

// Exact positive semidefiniteness by symmetric elimination with diagonal pivoting.
bool is_psd(std::vector<Q> a, long d) {
  std::vector<bool> active(d, true);
  Q t;
  for (long left = d; left > 0; --left) {
    long piv = -1;
    for (long i = 0; i < d; ++i) {
      if (!active[i]) continue;
      if (a[i * d + i].sgn() < 0) return false;
      if (piv < 0 && a[i * d + i].sgn() > 0) piv = i;
    }
    if (piv < 0) {  // every remaining diagonal entry is zero: PSD only if the remaining matrix is zero
      for (long i = 0; i < d; ++i)
        for (long j = 0; j < d; ++j)
          if (active[i] && active[j] && !a[i * d + j].is_zero()) return false;
      return true;
    }
    active[piv] = false;
    for (long i = 0; i < d; ++i) {
      if (!active[i] || a[i * d + piv].is_zero()) continue;
      for (long j = 0; j < d; ++j) {
        if (!active[j]) continue;
        // a[i][j] -= a[i][piv] * a[piv][j] / a[piv][piv]
        fmpq_mul(t.get(), a[i * d + piv].get(), a[piv * d + j].get());
        fmpq_div(t.get(), t.get(), a[piv * d + piv].get());
        fmpq_sub(a[i * d + j].get(), a[i * d + j].get(), t.get());
      }
    }
  }
  return true;
}

// A degenerate problem proves nothing about the model, whatever its shape (docs/DESIGN.md §11.7 G5): the objective of a
// bound must depend on some coordinate, every block on some coordinate, and every coordinate must appear in some block
// or equality.
void check_nondegenerate(const Problem& p) {
  if (!p.infeasible) {
    bool any = false;
    for (const auto& [k, v] : p.f) any = any || (k >= 0 && !v.is_zero());
    if (!any) reject("degenerate problem: the objective depends on no coordinate");
  }
  std::vector<bool> block_used(p.m, false), coordinate_used(p.n, false);
  for (const auto& [bk, entries] : p.F) {
    if (bk.second < 0) continue;
    for (const auto& [i, j, v] : entries) {
      (void)i; (void)j;
      if (v.is_zero()) continue;
      block_used[bk.first] = true;
      coordinate_used[bk.second] = true;
    }
  }
  for (const auto& [rk, v] : p.E)
    if (!v.is_zero()) coordinate_used[rk.second] = true;
  for (long b = 0; b < p.m; ++b)
    if (!block_used[b]) reject("degenerate problem: block " + std::to_string(b) + " depends on no coordinate");
  for (long k = 0; k < p.n; ++k)
    if (!coordinate_used[k]) reject("degenerate problem: coordinate " + std::to_string(k) + " appears in no constraint");
}

std::string verify(const Problem& p) {
  check_nondegenerate(p);
  for (long b = 0; b < p.m; ++b)
    if (!is_psd(p.Y[b], p.dim[b])) reject("dual block " + std::to_string(b) + " is not positive semidefinite");
  // Stationarity, coordinate by coordinate: sigma f_k = sum_b <Y_b, F_bk> + sum_r lambda_r E_rk.
  std::vector<Q> s(p.n, Q());
  for (const auto& [bk, entries] : p.F) {
    if (bk.second < 0) continue;
    add_inner(s[bk.second], p.Y[bk.first], p.dim[bk.first], entries);
  }
  Q t;
  for (const auto& [rk, v] : p.E) {
    fmpq_mul(t.get(), p.lambda[rk.first].get(), v.get());
    fmpq_add(s[rk.second].get(), s[rk.second].get(), t.get());
  }
  for (long k = 0; k < p.n; ++k) {
    Q want;
    auto it = p.f.find(k);
    if (it != p.f.end()) fmpq_mul_si(want.get(), it->second.get(), p.sigma);
    if (!fmpq_equal(want.get(), s[k].get()))
      reject("stationarity fails at coordinate " + std::to_string(k) + ": expected " + want.str() + ", got " + s[k].str());
  }
  // The constant part: c = sum_b <Y_b, F_b,-1> - sum_r lambda_r rhs_r.
  Q c;
  for (const auto& [bk, entries] : p.F)
    if (bk.second == -1) add_inner(c, p.Y[bk.first], p.dim[bk.first], entries);
  for (long row = 0; row < p.r; ++row) {
    fmpq_mul(t.get(), p.lambda[row].get(), p.rhs[row].get());
    fmpq_sub(c.get(), c.get(), t.get());
  }
  if (p.infeasible) {
    if (c.sgn() >= 0) reject("the Farkas constant is " + c.str() + ", not negative");
    return "VERIFIED infeasible";
  }
  // beta = sigma * (sigma f_-1 - c)
  Q beta;
  auto it = p.f.find(-1);
  if (it != p.f.end()) fmpq_mul_si(beta.get(), it->second.get(), p.sigma);
  fmpq_sub(beta.get(), beta.get(), c.get());
  fmpq_mul_si(beta.get(), beta.get(), p.sigma);
  if (p.has_claim) {
    int cmp = fmpq_cmp(p.claim.get(), beta.get());
    if ((p.sigma == 1 && cmp > 0) || (p.sigma == -1 && cmp < 0))
      reject("the claimed bound " + p.claim.str() + " is stronger than the certified bound " + beta.str());
  }
  return "VERIFIED bound " + beta.str();
}

}  // namespace

int main(int argc, char** argv) {
  if (argc != 2) {
    std::fprintf(stderr, "usage: certcheck FILE.cert\n");
    return 2;
  }
  try {
    Problem p = read(argv[1]);
    const std::string verdict = verify(p);
    std::vector<long> dims = p.dim;
    std::sort(dims.begin(), dims.end());
    std::string shape;
    for (long d : dims) shape += (shape.empty() ? "" : ",") + std::to_string(d);
    std::printf("%s\nSHAPE coordinates=%ld blocks=%s equalities=%ld point=%s\n", verdict.c_str(), p.n,
                shape.empty() ? "-" : shape.c_str(), p.r, p.point.c_str());
    return 0;
  } catch (const Rejected& r) {
    std::printf("REJECTED %s\n", r.why.c_str());
    return 1;
  } catch (const std::exception& e) {
    std::printf("REJECTED internal error: %s\n", e.what());
    return 1;
  }
}
