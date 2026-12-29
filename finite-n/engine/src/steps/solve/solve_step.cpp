#include "steps/solve/solve_step.h"

#include <fcntl.h>
#include <flint/fmpq.h>
#include <flint/fmpq_mat.h>
#include <flint/fmpz.h>
#include <flint/fmpz_mat.h>
#include <flint/nmod_mat.h>
#include <flint/nmod.h>
#include <flint/ulong_extras.h>
#include <spawn.h>
#include <sys/wait.h>
#include <unistd.h>

#include <algorithm>
#include <climits>
#include <atomic>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
#include <map>
#include <memory>
#include <mutex>
#include <numeric>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <thread>
#include <unordered_map>
#include <utility>

#include "exact/qi.h"
#include "exact/rational.h"
#include "plan/payload.h"

extern char** environ;

namespace mqm::steps::solve {
namespace {

using Clock = std::chrono::steady_clock;
double since(Clock::time_point t) { return std::chrono::duration<double>(Clock::now() - t).count(); }

std::vector<std::string> split(const std::string& s, char sep) {
  std::vector<std::string> out;
  std::size_t at = 0;
  for (;;) {
    const std::size_t k = s.find(sep, at);
    out.push_back(s.substr(at, k == std::string::npos ? std::string::npos : k - at));
    if (k == std::string::npos) return out;
    at = k + 1;
  }
}

// Each data line of a (small) section (the header skipped), split at tabs.
std::vector<std::vector<std::string>> table(const std::string& section) {
  std::vector<std::vector<std::string>> out;
  std::istringstream in(section);
  std::string line;
  std::getline(in, line);
  while (std::getline(in, line))
    if (!line.empty()) out.push_back(split(line, '\t'));
  return out;
}

// The data lines of a section (its header skipped), as views into `text`
std::vector<std::string_view> data_lines(const std::string& text) {
  std::vector<std::string_view> out;
  std::size_t at = text.find('\n');
  if (at == std::string::npos) return out;
  for (++at; at < text.size();) {
    std::size_t e = text.find('\n', at);
    if (e == std::string::npos) e = text.size();
    if (e > at) out.emplace_back(text.data() + at, e - at);
    at = e + 1;
  }
  return out;
}

// The tab-separated fields of a line, at most `max`; their count
std::size_t fields_of(std::string_view line, std::string_view* f, std::size_t max) {
  std::size_t n = 0, at = 0;
  while (n < max) {
    const std::size_t k = line.find('\t', at);
    f[n++] = line.substr(at, k == std::string_view::npos ? std::string_view::npos : k - at);
    if (k == std::string_view::npos) break;
    at = k + 1;
  }
  return n;
}

std::int64_t to_int(std::string_view s) {
  std::int64_t v = 0;
  const auto r = std::from_chars(s.data(), s.data() + s.size(), v);
  if (r.ec != std::errc() || r.ptr != s.data() + s.size()) throw std::runtime_error("solve: not an integer: " + std::string(s));
  return v;
}

// A real exact value read from a payload (a rational; a Gaussian rational with no imaginary part)
exact::Rational real_of(const std::string& text, const std::string& where) {
  if (text.find('i') == std::string::npos) return exact::Rational::parse(text);
  const exact::QI z = exact::QI::parse(text);
  if (!z.is_real()) throw std::runtime_error("solve: " + where + ": a coefficient i times a rational (not handled yet)");
  return z.re();
}

// Runs f(0 .. n - 1) on up to `threads` threads, each index once; rethrows the first exception
void parallel_for(std::size_t n, int threads, const std::function<void(std::size_t)>& f) {
  std::atomic<std::size_t> next{0};
  std::exception_ptr err;
  std::mutex mu;
  const auto work = [&] {
    for (;;) {
      const std::size_t k = next++;
      if (k >= n) return;
      try {
        f(k);
      } catch (...) {
        std::lock_guard<std::mutex> g(mu);
        if (!err) err = std::current_exception();
      }
    }
  };
  const int t = static_cast<int>(std::min<std::size_t>(static_cast<std::size_t>(std::max(1, threads)), n));
  std::vector<std::thread> pool;
  for (int i = 1; i < t; ++i) pool.emplace_back(work);
  work();
  for (auto& th : pool) th.join();
  if (err) std::rethrow_exception(err);
}

// q to `digits` significant decimal digits (d.ddd...e+XX), exactly rounded from the rational
std::string decimal(const fmpq* v, int digits) {
  if (fmpq_is_zero(v)) return "0";
  fmpz_t n, d, s, t, ten;
  fmpz_init(n), fmpz_init(d), fmpz_init(s), fmpz_init(t), fmpz_init_set_ui(ten, 10);
  fmpz_abs(n, fmpq_numref(v));
  fmpz_set(d, fmpq_denref(v));
  // e: the decimal exponent, |q| = m 10^e with 1 <= m < 10
  long e = static_cast<long>((static_cast<double>(fmpz_bits(n)) - static_cast<double>(fmpz_bits(d))) * 0.30102999566398120);
  for (int pass = 0; pass < 4; ++pass) {
    // s = round(|q| 10^(digits - 1 - e))
    const long shift = digits - 1 - e;
    fmpz_pow_ui(t, ten, static_cast<ulong>(shift >= 0 ? shift : -shift));
    if (shift >= 0) fmpz_mul(s, n, t), fmpz_set(t, d);
    else fmpz_set(s, n), fmpz_mul(t, d, t);
    fmpz_mul_ui(s, s, 2), fmpz_add(s, s, t), fmpz_mul_ui(t, t, 2), fmpz_fdiv_q(s, s, t);  // round half up
    fmpz_pow_ui(t, ten, static_cast<ulong>(digits));
    if (fmpz_cmp(s, t) >= 0) {
      ++e;
      continue;
    }
    fmpz_pow_ui(t, ten, static_cast<ulong>(digits - 1));
    if (fmpz_cmp(s, t) < 0) {
      --e;
      continue;
    }
    break;
  }
  char* str = fmpz_get_str(nullptr, 10, s);
  std::string m(str);
  flint_free(str);
  fmpz_clear(n), fmpz_clear(d), fmpz_clear(s), fmpz_clear(t), fmpz_clear(ten);
  std::string out = fmpq_sgn(v) < 0 ? std::string(1, '-') : std::string();
  out += m.substr(0, 1) + '.' + m.substr(1) + 'e' + std::to_string(e);
  return out;
}
std::string decimal(const exact::Rational& q, int digits) { return decimal(q.get(), digits); }

// Runs `argv` with stdout to `out_path` and stderr merged; the exit status
int run_process(const std::vector<std::string>& argv, const std::string& out_path, int threads) {
  std::vector<char*> args;
  for (const std::string& a : argv) args.push_back(const_cast<char*>(a.c_str()));
  args.push_back(nullptr);
  posix_spawn_file_actions_t fa;
  posix_spawn_file_actions_init(&fa);
  posix_spawn_file_actions_addopen(&fa, 1, out_path.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
  posix_spawn_file_actions_adddup2(&fa, 1, 2);
  std::vector<std::string> env_s;
  for (char** e = environ; *e; ++e)
    if (std::string(*e).rfind("OMP_NUM_THREADS=", 0) != 0) env_s.push_back(*e);
  env_s.push_back("OMP_NUM_THREADS=" + std::to_string(threads));
  std::vector<char*> env;
  for (const std::string& s : env_s) env.push_back(const_cast<char*>(s.c_str()));
  env.push_back(nullptr);
  pid_t pid = 0;
  const int rc = posix_spawn(&pid, args[0], &fa, nullptr, args.data(), env.data());
  posix_spawn_file_actions_destroy(&fa);
  if (rc != 0) throw std::runtime_error("solve: cannot start " + argv[0]);
  int status = 0;
  waitpid(pid, &status, 0);
  return WIFEXITED(status) ? WEXITSTATUS(status) : -1;
}

// SDPA's parameter file: the iteration cap, epsilonStar (and epsilonDash) and lambdaStar; omegaStar 2, bounds -+1e5,
// betaStar 0.1, betaBar 0.3, gammaStar 0.9 (the old engine's SdpaDDTask values)
void write_param(const std::string& path, int iterations, double eps, double lambda) {
  std::ofstream p(path);
  char buf[64];
  const auto e = [&](double x) {
    std::snprintf(buf, sizeof buf, "%.6e", x);
    return std::string(buf);
  };
  p << iterations << "  unsigned int maxIteration\n";
  p << e(eps) << "  double 0.0 < epsilonStar\n";
  p << e(lambda) << "  double 0.0 < lambdaStar\n";
  p << e(2.0) << "  double 1.0 < omegaStar\n";
  p << e(-1e5) << "  double lowerBound\n";
  p << e(1e5) << "  double upperBound\n";
  p << e(0.1) << "  double 0.0 <= betaStar < 1.0\n";
  p << e(0.3) << "  double 0.0 <= betaBar < 1.0, betaStar <= betaBar\n";
  p << e(0.9) << "  double 0.0 < gammaStar < 1.0\n";
  p << e(eps) << "  double 0.0 < epsilonDash\n";
}

std::string read_text(const std::string& path) {
  std::ifstream in(path);
  return std::string((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
}

std::string last_match(const std::string& text, const std::string& pattern) {
  const std::regex re(pattern);
  std::string out;
  for (auto it = std::sregex_iterator(text.begin(), text.end(), re); it != std::sregex_iterator(); ++it) out = (*it)[1].str();
  return out;
}

// The xVec of an SDPA output (13 significant digits each)
std::vector<double> x_vector(const std::string& text, std::size_t n) {
  std::vector<double> x(n, 0.0);
  const std::size_t at = text.find("xVec");
  const std::size_t lb = at == std::string::npos ? at : text.find('{', at);
  const std::size_t rb = lb == std::string::npos ? lb : text.find('}', lb);
  if (rb == std::string::npos) return x;
  std::istringstream xs(text.substr(lb + 1, rb - lb - 1));
  std::string tok;
  for (std::size_t k = 0; k < n && std::getline(xs, tok, ','); ++k) x[k] = std::strtod(tok.c_str(), nullptr);
  return x;
}

// Double-double arithmetic (hi + lo, |lo| <= ulp(hi) / 2; about 32 significant digits): the SDPA input's change of
// variables is computed in it (error-free transformations: TwoSum, TwoProd by fused multiply-add)
struct DD {
  double hi = 0, lo = 0;
};
inline DD dd_two_sum(double a, double b) {
  const double s = a + b, bb = s - a;
  return {s, (a - (s - bb)) + (b - bb)};
}
inline DD dd_add(DD a, DD b) {
  DD s = dd_two_sum(a.hi, b.hi);
  s.lo += a.lo + b.lo;
  return dd_two_sum(s.hi, s.lo);
}
inline DD dd_mul(DD a, DD b) {
  const double p = a.hi * b.hi;
  const double e = std::fma(a.hi, b.hi, -p) + (a.hi * b.lo + a.lo * b.hi);
  return dd_two_sum(p, e);
}
inline DD dd_neg(DD a) { return {-a.hi, -a.lo}; }
inline DD dd_div(DD a, DD b) {
  const double q1 = a.hi / b.hi;
  const DD r = dd_add(a, dd_neg(dd_mul({q1, 0}, b)));
  const double q2 = r.hi / b.hi;
  return dd_two_sum(q1, q2);
}
inline DD dd_sqrt(DD a) {
  if (a.hi <= 0) return {0, 0};
  const double x = std::sqrt(a.hi);
  const DD r = dd_add(a, dd_neg(dd_mul({x, 0}, {x, 0})));
  return dd_two_sum(x, r.hi / (2 * x));
}
inline DD dd_ldexp(DD a, int e) { return {std::ldexp(a.hi, e), std::ldexp(a.lo, e)}; }
// the double x exactly as a rational (x = m 2^e, m an integer of 53 bits)
void fmpq_set_double(fmpq_t out, double x) {
  if (x == 0.0) {
    fmpq_zero(out);
    return;
  }
  int e = 0;
  const double f = std::frexp(x, &e);
  fmpz_t m;
  fmpz_init(m);
  fmpz_set_d(m, std::ldexp(f, 53));
  fmpz_one(fmpq_denref(out));
  fmpz_set(fmpq_numref(out), m);
  if (e - 53 > 0) fmpq_mul_2exp(out, out, static_cast<ulong>(e - 53));
  if (e - 53 < 0) fmpq_div_2exp(out, out, static_cast<ulong>(53 - e));
  fmpz_clear(m);
}
// the exact rational q to double-double (two correctly rounded parts)
DD dd_of(const fmpq* q) {
  if (fmpq_is_zero(q)) return {0, 0};
  fmpq_t r, t;
  fmpq_init(r), fmpq_init(t);
  const double hi = fmpq_get_d(q);
  fmpq_set_double(t, hi);
  fmpq_sub(r, q, t);
  const double lo = fmpq_get_d(r);
  fmpq_clear(r), fmpq_clear(t);
  return dd_two_sum(hi, lo);
}
// a double-double to `digits` significant decimal digits, exactly (its two parts summed as rationals)
std::string dd_decimal(DD a, int digits) {
  fmpq_t h, l;
  fmpq_init(h), fmpq_init(l);
  fmpq_set_double(h, a.hi), fmpq_set_double(l, a.lo);
  fmpq_add(h, h, l);
  std::string s = decimal(h, digits);
  fmpq_clear(h), fmpq_clear(l);
  return s;
}

// An exact rational matrix (FLINT's fmpq_mat_t is an array type: held through this for containers).
struct QMat {
  fmpq_mat_t a;
  QMat(slong r, slong c) { fmpq_mat_init(a, r, c); }
  ~QMat() { fmpq_mat_clear(a); }
  QMat(const QMat&) = delete;
  QMat& operator=(const QMat&) = delete;
};

// FLINT integers and rationals held by value (small values need no heap), cleared on destruction
struct ZVec {
  std::vector<fmpz> v;
  explicit ZVec(std::size_t n = 0) : v(n, 0) {}
  ZVec(const ZVec&) = delete;
  ZVec& operator=(const ZVec&) = delete;
  ~ZVec() {
    for (fmpz& x : v) fmpz_clear(&x);
  }
};
struct QVec {
  std::vector<fmpq> v;
  QVec() = default;
  QVec(const QVec&) = delete;
  QVec& operator=(const QVec&) = delete;
  QVec(QVec&& o) noexcept : v(std::move(o.v)) {}
  ~QVec() {
    for (fmpq& x : v) fmpq_clear(&x);
  }
  void push(const fmpq* x) {
    v.emplace_back();
    fmpq_init(&v.back());
    fmpq_set(&v.back(), x);
  }
};

// +1 when the symmetric n x n M is positive semidefinite, -1 negative semidefinite, 0 neither (exact elimination)
int psd_sign(const fmpq_mat_t M, slong n) {
  for (int pass = 0; pass < 2; ++pass) {
    QMat A(n, n);
    fmpq_mat_set(A.a, M);
    if (pass) fmpq_mat_neg(A.a, A.a);
    bool ok = true;
    fmpq_t f, t;
    fmpq_init(f), fmpq_init(t);
    for (slong k = 0; k < n && ok; ++k) {
      fmpq* p = fmpq_mat_entry(A.a, k, k);
      if (fmpq_sgn(p) < 0) {
        ok = false;
        break;
      }
      if (fmpq_is_zero(p)) {  // a zero pivot: its row must vanish
        for (slong j = k + 1; j < n && ok; ++j) ok = fmpq_is_zero(fmpq_mat_entry(A.a, k, j));
        continue;
      }
      for (slong i = k + 1; i < n; ++i) {
        fmpq_div(f, fmpq_mat_entry(A.a, i, k), p);
        if (fmpq_is_zero(f)) continue;
        for (slong j = k; j < n; ++j)
          fmpq_mul(t, f, fmpq_mat_entry(A.a, k, j)), fmpq_sub(fmpq_mat_entry(A.a, i, j), fmpq_mat_entry(A.a, i, j), t);
      }
    }
    fmpq_clear(f), fmpq_clear(t);
    if (ok) return pass ? -1 : 1;
  }
  return 0;
}

// The null space of the n x n M: n x k, each column with a 1 at a free column of M's echelon form
std::unique_ptr<QMat> kernel_of(const fmpq_mat_t M, slong n) {
  QMat R(n, n);
  const slong rank = fmpq_mat_rref(R.a, M);
  std::vector<slong> pivot_of_row, is_pivot(static_cast<std::size_t>(n), 0);
  for (slong i = 0, col = 0; i < rank; ++i) {
    while (col < n && fmpq_is_zero(fmpq_mat_entry(R.a, i, col))) ++col;
    pivot_of_row.push_back(col);
    if (col < n) is_pivot[static_cast<std::size_t>(col++)] = 1;
  }
  auto K = std::make_unique<QMat>(n, n - rank);
  slong t = 0;
  for (slong f = 0; f < n; ++f) {
    if (is_pivot[static_cast<std::size_t>(f)]) continue;
    fmpq_one(fmpq_mat_entry(K->a, f, t));
    for (slong i = 0; i < rank; ++i) fmpq_neg(fmpq_mat_entry(K->a, pivot_of_row[static_cast<std::size_t>(i)], t), fmpq_mat_entry(R.a, i, f));
    ++t;
  }
  return K;
}

// The best rational approximation p / q of x with q <= Q (the last continued-fraction convergent within the bound)
std::pair<long long, long long> best_rational(double x, long long Q) {
  long long p0 = 0, q0 = 1, p1 = 1, q1 = 0;
  double y = x;
  for (int it = 0; it < 64; ++it) {
    const double a = std::floor(y);
    const long long ai = static_cast<long long>(a);
    const long long q2 = ai * q1 + q0;
    if (q2 > Q || q2 <= 0) break;
    const long long p2 = ai * p1 + p0;
    p0 = p1, q0 = q1, p1 = p2, q1 = q2;
    const double f = y - a;
    if (f < 1e-13) break;  // the probe's values carry 13 significant digits
    y = 1.0 / f;
  }
  return {p1, q1 ? q1 : 1};
}

// Eigenvalues w and eigenvectors (the columns of V, row-major n x n) of the symmetric n x n A (row-major): cyclic Jacobi
void jacobi_eigen(std::vector<double> A, int n, std::vector<double>& w, std::vector<double>& V) {
  V.assign(static_cast<std::size_t>(n) * n, 0.0);
  for (int i = 0; i < n; ++i) V[static_cast<std::size_t>(i) * n + i] = 1.0;
  const auto at = [n](std::vector<double>& M, int r, int c) -> double& { return M[static_cast<std::size_t>(r) * n + c]; };
  double fro = 0;
  for (const double x : A) fro += x * x;
  for (int sweep = 0; sweep < 64; ++sweep) {
    double off = 0;
    for (int p = 0; p < n; ++p)
      for (int q = p + 1; q < n; ++q) off += at(A, p, q) * at(A, p, q);
    if (off <= 1e-30 * fro) break;
    for (int p = 0; p < n; ++p)
      for (int q = p + 1; q < n; ++q) {
        const double apq = at(A, p, q);
        if (std::fabs(apq) < 1e-300) continue;
        const double theta = (at(A, q, q) - at(A, p, p)) / (2.0 * apq);
        const double t = (theta >= 0 ? 1.0 : -1.0) / (std::fabs(theta) + std::sqrt(theta * theta + 1.0));
        const double c = 1.0 / std::sqrt(t * t + 1.0), s = t * c;
        for (int k = 0; k < n; ++k) {  // A <- A J (columns p, q)
          const double akp = at(A, k, p), akq = at(A, k, q);
          at(A, k, p) = c * akp - s * akq, at(A, k, q) = s * akp + c * akq;
        }
        for (int k = 0; k < n; ++k) {  // A <- J^T A (rows p, q)
          const double apk = at(A, p, k), aqk = at(A, q, k);
          at(A, p, k) = c * apk - s * aqk, at(A, q, k) = s * apk + c * aqk;
        }
        for (int k = 0; k < n; ++k) {
          const double vkp = at(V, k, p), vkq = at(V, k, q);
          at(V, k, p) = c * vkp - s * vkq, at(V, k, q) = s * vkp + c * vkq;
        }
      }
  }
  w.resize(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) w[static_cast<std::size_t>(i)] = at(A, i, i);
}

// Arithmetic modulo a prime of 62 bits: the images' exact-zero, rank and null-space screens
struct ModP {
  nmod_t m;
  // prime `index`: the first prime above 2^62 - 2^24 - index 2^32 (distinct for every index)
  explicit ModP(int index = 0) { nmod_init(&m, n_nextprime((UWORD(1) << 62) - (UWORD(1) << 24) - static_cast<ulong>(index) * (UWORD(1) << 32), 1)); }
  ulong of(const fmpz_t x) const { return fmpz_fdiv_ui(x, m.n); }
  ulong of(const fmpq* x) const {
    const ulong d = fmpz_fdiv_ui(fmpq_denref(x), m.n);
    if (!d) throw std::runtime_error("solve: a denominator divisible by the image prime");
    return nmod_mul(fmpz_fdiv_ui(fmpq_numref(x), m.n), n_invmod(d, m.n), m);
  }
  ulong mul(ulong a, ulong b) const { return nmod_mul(a, b, m); }
  ulong add(ulong a, ulong b) const { return nmod_add(a, b, m); }
  ulong sub(ulong a, ulong b) const { return nmod_sub(a, b, m); }
  ulong inv(ulong a) const { return n_invmod(a, m.n); }
};

// The reduced echelon form of rows modulo p (each `cols` long), in place; the pivot column of each kept row (the rows
// are reordered, the zero rows dropped)
std::vector<std::size_t> rref_modp_naive(std::vector<std::vector<ulong>>& rows, std::size_t cols, const ModP& mp) {
  std::vector<std::size_t> piv;
  std::size_t r = 0;
  for (std::size_t c = 0; c < cols && r < rows.size(); ++c) {
    std::size_t s = r;
    while (s < rows.size() && !rows[s][c]) ++s;
    if (s == rows.size()) continue;
    std::swap(rows[r], rows[s]);
    const ulong iv = mp.inv(rows[r][c]);
    for (ulong& x : rows[r]) x = mp.mul(x, iv);
    for (std::size_t i = 0; i < rows.size(); ++i) {
      if (i == r || !rows[i][c]) continue;
      const ulong f = rows[i][c];
      for (std::size_t t = c; t < cols; ++t)
        if (rows[r][t]) rows[i][t] = mp.sub(rows[i][t], mp.mul(f, rows[r][t]));
    }
    piv.push_back(c);
    ++r;
  }
  rows.resize(r);
  return piv;
}

// (m2) the same reduced echelon form by FLINT's nmod_mat_rref (delayed reduction, blocked): the RREF is
// canonical, so the rows and pivots are those of rref_modp_naive. Faster on dense near-square systems (the lineality
// merges); slower on the tall sparse condition systems (SU(3) L10: 3-5x), which keep the zero-skipping loop.
std::vector<std::size_t> rref_modp_flint(std::vector<std::vector<ulong>>& rows, std::size_t cols, const ModP& mp) {
  if (rows.empty() || cols == 0) return rref_modp_naive(rows, cols, mp);
  const slong R = static_cast<slong>(rows.size()), C = static_cast<slong>(cols);
  nmod_mat_t A;
  nmod_mat_init(A, R, C, mp.m.n);
  for (slong i = 0; i < R; ++i) std::copy(rows[static_cast<std::size_t>(i)].begin(), rows[static_cast<std::size_t>(i)].begin() + C, nmod_mat_entry_ptr(A, i, 0));
  const slong rank = nmod_mat_rref(A);
  std::vector<std::size_t> piv;
  rows.resize(static_cast<std::size_t>(rank));
  for (slong i = 0, c = 0; i < rank; ++i) {
    const ulong* row = nmod_mat_entry_ptr(A, i, 0);
    while (c < C && row[c] == 0) ++c;
    piv.push_back(static_cast<std::size_t>(c));
    rows[static_cast<std::size_t>(i)].assign(row, row + C);
    ++c;
  }
  nmod_mat_clear(A);
  return piv;
}

std::vector<std::size_t> rref_modp(std::vector<std::vector<ulong>>& rows, std::size_t cols, const ModP& mp) {
  return rref_modp_naive(rows, cols, mp);
}

// The null space of rows (rref_modp form, pivots `piv`) as vectors with a 1 at their own free column (`free_cols`)
std::vector<std::vector<ulong>> null_modp(const std::vector<std::vector<ulong>>& rows, const std::vector<std::size_t>& piv,
                                          std::size_t cols, const ModP& mp, std::vector<std::size_t>& free_cols) {
  std::vector<char> is_piv(cols, 0);
  for (const std::size_t c : piv) is_piv[c] = 1;
  std::vector<std::vector<ulong>> out;
  free_cols.clear();
  for (std::size_t f = 0; f < cols; ++f) {
    if (is_piv[f]) continue;
    std::vector<ulong> v(cols, 0);
    v[f] = 1;
    for (std::size_t i = 0; i < piv.size(); ++i) v[piv[i]] = mp.sub(0, rows[i][f]);
    out.push_back(std::move(v));
    free_cols.push_back(f);
  }
  return out;
}

// x mod p read back as a rational with |numerator|, denominator <= sqrt(p / 2); false when none
bool reconstruct(const ModP& mp, ulong x, exact::Rational& out) {
  fmpz_t a, m;
  fmpz_init_set_ui(a, x), fmpz_init_set_ui(m, mp.m.n);
  const int ok = fmpq_reconstruct_fmpz(out.get(), a, m);
  fmpz_clear(a), fmpz_clear(m);
  return ok != 0;
}

constexpr ulong kFixImage = 128;  // the images' fixed point: values rounded to multiples of 2^-128
constexpr ulong kFixOutput = 192;  // the SDPA input's

// The keys as affine forms of the variables: x_k = sum_t coef[t] f_var[t] over t in [off[k], off[k + 1]); variable 0 is
// the constant 1 (the unit moment), 1..q the free keys left after it
struct Forms {
  std::int64_t q = 0;
  std::vector<std::size_t> off;
  std::vector<std::int32_t> var;
  std::vector<exact::Rational> coef;
  std::vector<ulong> modp;
  std::vector<std::int64_t> key_of_var;  // each variable's own (free) key; -1 for the constant
};

// Residue vectors over the variables `vars` (a basis of a subspace) read back as exact vectors: first each residue
// directly as a small rational; else in key coordinates, where the subspaces met here are small (the old engine's
// directions: supports ~300 keys, denominators <= 10^8) while the free basis carries the solved map's heights --
// delta x = N alpha (mod p) over the keys, the span's reduced echelon form there, each entry read back, then each row
// restricted to the variables' own keys (a free key's form is the variable itself). Empty when neither reads back.
std::vector<std::vector<exact::Rational>> read_back(const std::vector<std::vector<ulong>>& basis, const std::vector<std::size_t>& vars,
                                                    const Forms& Fo, const ModP& mp, const std::vector<std::int64_t>& key_of_var,
                                                    std::vector<std::vector<exact::Rational>>* Wout = nullptr) {
  // (m2) Wout: in the key-coordinate path, every key entry read back (the basis vectors' exact key values)
  if (Wout) Wout->clear();
  std::vector<std::vector<exact::Rational>> out(basis.size(), std::vector<exact::Rational>(vars.size()));
  bool direct = true;
  for (std::size_t s = 0; s < basis.size() && direct; ++s)
    for (std::size_t t = 0; t < vars.size() && direct; ++t)
      if (basis[s][t]) direct = reconstruct(mp, basis[s][t], out[s][t]);
  if (direct) return out;
  const std::size_t K = Fo.off.size() - 1;
  std::vector<std::int64_t> pos(static_cast<std::size_t>(Fo.q) + 1, -1);
  for (std::size_t t = 0; t < vars.size(); ++t) pos[vars[t]] = static_cast<std::int64_t>(t);
  std::vector<std::vector<ulong>> rows;
  for (const auto& b : basis) {
    std::vector<ulong> dx(K, 0);
    for (std::size_t k = 0; k < K; ++k)
      for (std::size_t t = Fo.off[k]; t < Fo.off[k + 1]; ++t) {
        const std::int64_t p = pos[static_cast<std::size_t>(Fo.var[t])];
        if (p >= 0 && b[static_cast<std::size_t>(p)]) dx[k] = mp.add(dx[k], mp.mul(Fo.modp[t], b[static_cast<std::size_t>(p)]));
      }
    rows.push_back(std::move(dx));
  }
  rref_modp(rows, K, mp);
  if (rows.size() != basis.size()) return {};
  for (std::size_t s = 0; s < rows.size(); ++s)
    for (std::size_t t = 0; t < vars.size(); ++t) {
      const ulong x = rows[s][static_cast<std::size_t>(key_of_var[vars[t]])];
      out[s][t] = exact::Rational(0);
      if (x && !reconstruct(mp, x, out[s][t])) return {};
    }
  // every key entry must read back too (a basis read back on the variables alone could hide a large key entry; the
  // exact checks of the callers decide, this only rejects early)
  std::vector<std::vector<exact::Rational>> W(rows.size(), std::vector<exact::Rational>(K));
  for (std::size_t s2 = 0; s2 < rows.size(); ++s2)
    for (std::size_t k = 0; k < K; ++k) {
      const ulong x = rows[s2][k];
      if (x && !reconstruct(mp, x, W[s2][k])) return {};
    }
  if (Wout) *Wout = std::move(W);
  return out;
}

// Exact vectors (rows) brought to reduced echelon form over their columns, in place (zero rows dropped); the pivots
std::vector<std::size_t> rref_exact(std::vector<std::vector<exact::Rational>>& rows) {
  if (rows.empty()) return {};
  const slong r = static_cast<slong>(rows.size()), c = static_cast<slong>(rows[0].size());
  QMat A(r, c), R(r, c);
  for (slong i = 0; i < r; ++i)
    for (slong j = 0; j < c; ++j) fmpq_set(fmpq_mat_entry(A.a, i, j), rows[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)].get());
  const slong rank = fmpq_mat_rref(R.a, A.a);
  std::vector<std::size_t> piv;
  rows.assign(static_cast<std::size_t>(rank), std::vector<exact::Rational>(static_cast<std::size_t>(c)));
  for (slong i = 0, col = 0; i < rank; ++i) {
    while (col < c && fmpq_is_zero(fmpq_mat_entry(R.a, i, col))) ++col;
    piv.push_back(static_cast<std::size_t>(col++));
    for (slong j = 0; j < c; ++j) fmpq_set(rows[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)].get(), fmpq_mat_entry(R.a, i, j));
  }
  return piv;
}

// round(coef 2^bits) per term, in the forms' order
void fixed_points(const Forms& Fo, ulong bits, ZVec& out) {
  out.v.assign(Fo.coef.size(), 0);
  for (std::size_t t = 0; t < Fo.coef.size(); ++t) {
    fmpz_mul_2exp(&out.v[t], fmpq_numref(Fo.coef[t].get()), bits);
    fmpz_fdiv_q(&out.v[t], &out.v[t], fmpq_denref(Fo.coef[t].get()));
  }
}

// A block: its records (entry lo <= hi gets value * x_key), its current coordinates (the original rows `sel`, then the
// congruence P: the current matrices are P^T M[sel, sel] P), and the images of the current matrices per variable
// (0 = the constant, row-major k x k): doubles (fixed point 2^-128, absolute error <= sum |v| 2^-129) and residues
struct Blk {
  std::string label;  // the prepared block's name and sector (diagnosis)
  slong n0 = 0;
  std::vector<std::int32_t> lo, hi, key;
  QVec v;
  std::vector<slong> sel;
  std::unique_ptr<QMat> P;
  slong k = 0;
  std::vector<double> d;
  std::vector<ulong> p;
  bool dirty = true;  // the common-kernel test is due
  double* dimg(std::size_t j) { return d.data() + j * static_cast<std::size_t>(k * k); }
  ulong* pimg(std::size_t j) { return p.data() + j * static_cast<std::size_t>(k * k); }
};

inline std::size_t tri(std::int32_t lo, std::int32_t hi) {
  return static_cast<std::size_t>(hi) * (static_cast<std::size_t>(hi) + 1) / 2 + static_cast<std::size_t>(lo);
}

// The block's values at every variable, streamed from its records: T[j][e] = sum_records m * round(coef 2^bits) with
// m = value * DS (DS: the lcm of the values' denominators), exactly; T / (DS 2^bits) is the entry. Residues alongside.
void stream_block(const Blk& B, const Forms& Fo, const ZVec& fixed, const ModP& mp, ZVec& T, std::vector<ulong>& Tp, fmpz_t DS) {
  const std::size_t E = static_cast<std::size_t>(B.n0) * static_cast<std::size_t>(B.n0 + 1) / 2;
  const std::size_t nv = static_cast<std::size_t>(Fo.q) + 1;
  fmpz_one(DS);
  for (const fmpq& x : B.v.v) fmpz_lcm(DS, DS, fmpq_denref(&x));
  for (fmpz& x : T.v) fmpz_clear(&x);
  T.v.assign(nv * E, 0);
  Tp.assign(nv * E, 0);
  fmpz_t m;
  fmpz_init(m);
  for (std::size_t i = 0; i < B.key.size(); ++i) {
    fmpz_divexact(m, DS, fmpq_denref(&B.v.v[i]));
    fmpz_mul(m, m, fmpq_numref(&B.v.v[i]));
    const ulong mpv = mp.of(m);
    const std::size_t e = tri(B.lo[i], B.hi[i]);
    const auto k = static_cast<std::size_t>(B.key[i]);
    for (std::size_t t = Fo.off[k]; t < Fo.off[k + 1]; ++t) {
      const std::size_t at = static_cast<std::size_t>(Fo.var[t]) * E + e;
      fmpz_addmul(&T.v[at], m, &fixed.v[t]);
      Tp[at] = mp.add(Tp[at], mp.mul(mpv, Fo.modp[t]));
    }
  }
  fmpz_clear(m);
}

// a / (DS 2^bits) as a double
double fixed_to_double(const fmpz* a, const fmpz_t DS, ulong bits) {
  if (fmpz_is_zero(a)) return 0.0;
  slong ea = 0, ed = 0;
  const double ma = fmpz_get_d_2exp(&ea, a), md = fmpz_get_d_2exp(&ed, DS);
  return std::ldexp(ma / md, static_cast<int>(ea - ed - static_cast<slong>(bits)));
}

// The current matrix of the block at exact key values y (x_k = y_k): P^T M(y)[sel, sel] P
std::unique_ptr<QMat> exact_current(const Blk& B, const std::vector<exact::Rational>& y) {
  QMat M(B.n0, B.n0);
  fmpq_t t;
  fmpq_init(t);
  for (std::size_t i = 0; i < B.key.size(); ++i) {
    const exact::Rational& yk = y[static_cast<std::size_t>(B.key[i])];
    if (yk.is_zero()) continue;
    fmpq_mul(t, &B.v.v[i], yk.get());
    fmpq_add(fmpq_mat_entry(M.a, B.lo[i], B.hi[i]), fmpq_mat_entry(M.a, B.lo[i], B.hi[i]), t);
  }
  fmpq_clear(t);
  for (slong r = 0; r < B.n0; ++r)
    for (slong c = r + 1; c < B.n0; ++c) fmpq_set(fmpq_mat_entry(M.a, c, r), fmpq_mat_entry(M.a, r, c));
  const slong s = static_cast<slong>(B.sel.size());
  auto R = std::make_unique<QMat>(s, s);
  for (slong a = 0; a < s; ++a)
    for (slong b = 0; b < s; ++b) fmpq_set(fmpq_mat_entry(R->a, a, b), fmpq_mat_entry(M.a, B.sel[static_cast<std::size_t>(a)], B.sel[static_cast<std::size_t>(b)]));
  if (!B.P) return R;
  const slong k = fmpq_mat_ncols(B.P->a);
  QMat Pt(k, s), T(k, s);
  fmpq_mat_transpose(Pt.a, B.P->a);
  fmpq_mat_mul(T.a, Pt.a, R->a);
  auto C = std::make_unique<QMat>(k, k);
  fmpq_mat_mul(C->a, T.a, B.P->a);
  return C;
}

// The exact key values of a direction d (dense over variables 0..q): y_k = sum_t coef[t] d[var[t]]
std::vector<exact::Rational> key_values(const Forms& Fo, const std::vector<exact::Rational>& d) {
  std::vector<exact::Rational> y(Fo.off.size() - 1);
  fmpq_t t;
  fmpq_init(t);
  for (std::size_t k = 0; k + 1 < Fo.off.size(); ++k)
    for (std::size_t s = Fo.off[k]; s < Fo.off[k + 1]; ++s) {
      const exact::Rational& dj = d[static_cast<std::size_t>(Fo.var[s])];
      if (dj.is_zero()) continue;
      fmpq_mul(t, Fo.coef[s].get(), dj.get());
      fmpq_add(y[k].get(), y[k].get(), t);
    }
  fmpq_clear(t);
  return y;
}

// The block restricted to its current coordinates `keep` (principal submatrix): sel or P, and the images
void restrict_block(Blk& B, const std::vector<slong>& keep, std::size_t nv) {
  const slong k2 = static_cast<slong>(keep.size());
  if (!B.P) {
    std::vector<slong> s2;
    for (const slong c : keep) s2.push_back(B.sel[static_cast<std::size_t>(c)]);
    B.sel = std::move(s2);
  } else {
    auto P2 = std::make_unique<QMat>(fmpq_mat_nrows(B.P->a), k2);
    for (slong r = 0; r < fmpq_mat_nrows(B.P->a); ++r)
      for (slong c = 0; c < k2; ++c) fmpq_set(fmpq_mat_entry(P2->a, r, c), fmpq_mat_entry(B.P->a, r, keep[static_cast<std::size_t>(c)]));
    B.P = std::move(P2);
  }
  std::vector<double> d2(nv * static_cast<std::size_t>(k2 * k2));
  std::vector<ulong> p2(nv * static_cast<std::size_t>(k2 * k2));
  for (std::size_t j = 0; j < nv; ++j)
    for (slong a = 0; a < k2; ++a)
      for (slong b = 0; b < k2; ++b) {
        const std::size_t from = j * static_cast<std::size_t>(B.k * B.k) + static_cast<std::size_t>(keep[static_cast<std::size_t>(a)] * B.k + keep[static_cast<std::size_t>(b)]);
        const std::size_t to = j * static_cast<std::size_t>(k2 * k2) + static_cast<std::size_t>(a * k2 + b);
        d2[to] = B.d[from], p2[to] = B.p[from];
      }
  B.d = std::move(d2), B.p = std::move(p2), B.k = k2;
}

// The block projected by the exact K (k x k'): P <- P K (sel x k'), images <- K^T image K
void project_block(Blk& B, const QMat& K, std::size_t nv, const ModP& mp) {
  const slong k = B.k, k2 = fmpq_mat_ncols(K.a);
  if (!B.P) {
    B.P = std::make_unique<QMat>(k, k2);
    fmpq_mat_set(B.P->a, K.a);
  } else {
    auto P2 = std::make_unique<QMat>(fmpq_mat_nrows(B.P->a), k2);
    fmpq_mat_mul(P2->a, B.P->a, K.a);
    B.P = std::move(P2);
  }
  std::vector<double> kd(static_cast<std::size_t>(k * k2));
  std::vector<ulong> kp(static_cast<std::size_t>(k * k2));
  for (slong r = 0; r < k; ++r)
    for (slong c = 0; c < k2; ++c) {
      kd[static_cast<std::size_t>(r * k2 + c)] = fmpq_get_d(fmpq_mat_entry(K.a, r, c));
      kp[static_cast<std::size_t>(r * k2 + c)] = mp.of(fmpq_mat_entry(K.a, r, c));
    }
  std::vector<double> d2(nv * static_cast<std::size_t>(k2 * k2), 0.0), td(static_cast<std::size_t>(k * k2));
  std::vector<ulong> p2(nv * static_cast<std::size_t>(k2 * k2), 0), tp(static_cast<std::size_t>(k * k2));
  for (std::size_t j = 0; j < nv; ++j) {
    const double* A = B.d.data() + j * static_cast<std::size_t>(k * k);
    const ulong* Ap = B.p.data() + j * static_cast<std::size_t>(k * k);
    bool any = false;
    for (slong i = 0; i < k * k && !any; ++i) any = Ap[i] != 0 || A[i] != 0.0;
    if (!any) continue;
    for (slong r = 0; r < k; ++r)  // t = A K
      for (slong c = 0; c < k2; ++c) {
        double s = 0;
        ulong sp = 0;
        for (slong t = 0; t < k; ++t) {
          s += A[r * k + t] * kd[static_cast<std::size_t>(t * k2 + c)];
          sp = mp.add(sp, mp.mul(Ap[r * k + t], kp[static_cast<std::size_t>(t * k2 + c)]));
        }
        td[static_cast<std::size_t>(r * k2 + c)] = s, tp[static_cast<std::size_t>(r * k2 + c)] = sp;
      }
    for (slong r = 0; r < k2; ++r)  // K^T t
      for (slong c = 0; c < k2; ++c) {
        double s = 0;
        ulong sp = 0;
        for (slong t = 0; t < k; ++t) {
          s += kd[static_cast<std::size_t>(t * k2 + r)] * td[static_cast<std::size_t>(t * k2 + c)];
          sp = mp.add(sp, mp.mul(kp[static_cast<std::size_t>(t * k2 + r)], tp[static_cast<std::size_t>(t * k2 + c)]));
        }
        d2[j * static_cast<std::size_t>(k2 * k2) + static_cast<std::size_t>(r * k2 + c)] = s;
        p2[j * static_cast<std::size_t>(k2 * k2) + static_cast<std::size_t>(r * k2 + c)] = sp;
      }
  }
  B.d = std::move(d2), B.p = std::move(p2), B.k = k2;
}

// An orthonormal frame of the current problem for numerical work: on the blocks `blks` and the variables `vars`, the
// matrices scaled by powers of two (block rows D_r from the diagonal magnitudes, variables s_j from their norms), then
// made orthonormal for the Gram inner product sum_b <F_bi, F_bj> (off-diagonal entries twice) by w_scaled = T w',
// T = L^{-T}, M = L L^T -- all in double-double from the exact matrices (fixed point 2^-192 streamed, then sel / P),
// since the free basis can be singular to double precision (SU(3) L10: Cholesky pivots ratio 1.9e-29).
struct Frame {
  std::vector<std::size_t> blks, vars;
  std::vector<std::vector<int>> dexp;  // per frame block: its rows' scaling exponents
  std::vector<int> sexp;               // per frame variable
  std::vector<DD> T;                   // n x n, upper triangular
  std::vector<std::vector<DD>> F;      // per frame block: (n + 1) x Ec (r <= c), the constant first, in w' (scaled)
  double pmin = 0, pmax = 0;           // the Cholesky pivots' extremes
};
Frame orthonormal_frame(const std::vector<Blk>& blocks, const std::vector<std::size_t>& blks, const std::vector<std::size_t>& vars,
                        const Forms& Fo, const ModP& mp, int threads, bool orthonormalize) {
  Frame fr;
  fr.blks = blks, fr.vars = vars;
  const std::size_t n = vars.size(), nb = blks.size();
  fr.dexp.resize(nb);
  std::vector<double> norm2(n, 0.0);
  for (std::size_t q = 0; q < nb; ++q) {
    const Blk& B = blocks[blks[q]];
    const std::size_t kk = static_cast<std::size_t>(B.k * B.k);
    fr.dexp[q].assign(static_cast<std::size_t>(B.k), 0);
    for (slong r = 0; r < B.k; ++r) {
      double mag = std::fabs(B.d[static_cast<std::size_t>(r * B.k + r)]);
      for (const std::size_t j : vars) mag += std::fabs(B.d[j * kk + static_cast<std::size_t>(r * B.k + r)]);
      fr.dexp[q][static_cast<std::size_t>(r)] = mag > 0 ? static_cast<int>(std::lround(-std::log2(mag) / 2.0)) : 0;
    }
    for (std::size_t a = 0; a < n; ++a) {
      const double* A = B.d.data() + vars[a] * kk;
      for (slong r = 0; r < B.k; ++r)
        for (slong c = r; c < B.k; ++c) {
          const double x = std::ldexp(A[r * B.k + c], fr.dexp[q][static_cast<std::size_t>(r)] + fr.dexp[q][static_cast<std::size_t>(c)]);
          norm2[a] += (r == c ? 1.0 : 2.0) * x * x;
        }
    }
  }
  fr.sexp.assign(n, 0);
  for (std::size_t a = 0; a < n; ++a)
    if (norm2[a] > 0) fr.sexp[a] = static_cast<int>(std::lround(-0.5 * std::log2(norm2[a])));
  // the exact current matrices, scaled, as double-double
  fr.F.resize(nb);
  {
    ZVec fixed;
    fixed_points(Fo, kFixOutput, fixed);
    parallel_for(nb, threads, [&](std::size_t q) {
      const Blk& B = blocks[blks[q]];
      ZVec Tz;
      std::vector<ulong> Tp;
      fmpz_t DS;
      fmpz_init(DS);
      stream_block(B, Fo, fixed, mp, Tz, Tp, DS);
      const std::size_t E = static_cast<std::size_t>(B.n0) * static_cast<std::size_t>(B.n0 + 1) / 2;
      const std::size_t Ec = static_cast<std::size_t>(B.k) * static_cast<std::size_t>(B.k + 1) / 2;
      const slong s = static_cast<slong>(B.sel.size());
      fr.F[q].assign((n + 1) * Ec, DD{});
      QMat M(s, s), C(B.k, B.k);
      // (m2) with a congruence P = Pint / dP: P^T M P = Pint^T Tz Pint / (DS 2^192 dP^2) by fmpz_mat_mul,
      // then each entry reduced once -- the same rationals as the two fmpq_mat_mul per variable (MQM_FRAME_FMPQ=1 keeps those)
      static const bool frame_fmpq = std::getenv("MQM_FRAME_FMPQ") != nullptr;
      fmpz_mat_t Pint, Pt_int, Mi, Ti, Ci;
      fmpz_t den;
      fmpz_init(den);
      const bool int_path = B.P && !frame_fmpq;
      if (int_path) {
        fmpz_t dP, f;
        fmpz_init(dP), fmpz_init(f);
        fmpz_one(dP);
        for (slong a2 = 0; a2 < s; ++a2)
          for (slong c = 0; c < B.k; ++c) fmpz_lcm(dP, dP, fmpq_denref(fmpq_mat_entry(B.P->a, a2, c)));
        fmpz_mat_init(Pint, s, B.k), fmpz_mat_init(Pt_int, B.k, s);
        for (slong a2 = 0; a2 < s; ++a2)
          for (slong c = 0; c < B.k; ++c) {
            fmpz_divexact(f, dP, fmpq_denref(fmpq_mat_entry(B.P->a, a2, c)));
            fmpz_mul(fmpz_mat_entry(Pint, a2, c), f, fmpq_numref(fmpq_mat_entry(B.P->a, a2, c)));
          }
        fmpz_mat_transpose(Pt_int, Pint);
        fmpz_mul(den, DS, dP);
        fmpz_mul(den, den, dP);
        fmpz_mul_2exp(den, den, kFixOutput);
        fmpz_mat_init(Mi, s, s), fmpz_mat_init(Ti, s, B.k), fmpz_mat_init(Ci, B.k, B.k);
        fmpz_clear(dP), fmpz_clear(f);
      }
      for (std::size_t a = 0; a <= n; ++a) {
        const std::size_t j = a ? vars[a - 1] : 0;
        const fmpq_mat_struct* cur = M.a;
        if (int_path) {
          for (slong u = 0; u < s; ++u)
            for (slong c = u; c < s; ++c) {
              const slong ra = B.sel[static_cast<std::size_t>(u)], rc = B.sel[static_cast<std::size_t>(c)];
              const std::size_t at = j * E + tri(static_cast<std::int32_t>(std::min(ra, rc)), static_cast<std::int32_t>(std::max(ra, rc)));
              fmpz_set(fmpz_mat_entry(Mi, u, c), &Tz.v[at]);
              fmpz_set(fmpz_mat_entry(Mi, c, u), &Tz.v[at]);
            }
          fmpz_mat_mul(Ti, Mi, Pint);
          fmpz_mat_mul(Ci, Pt_int, Ti);
          for (slong r = 0; r < B.k; ++r)
            for (slong c = r; c < B.k; ++c) fmpq_set_fmpz_frac(fmpq_mat_entry(C.a, r, c), fmpz_mat_entry(Ci, r, c), den);
          cur = C.a;
        } else {
        for (slong u = 0; u < s; ++u)
          for (slong c = u; c < s; ++c) {
            const slong ra = B.sel[static_cast<std::size_t>(u)], rc = B.sel[static_cast<std::size_t>(c)];
            const std::size_t at = j * E + tri(static_cast<std::int32_t>(std::min(ra, rc)), static_cast<std::int32_t>(std::max(ra, rc)));
            fmpq_set_fmpz_frac(fmpq_mat_entry(M.a, u, c), &Tz.v[at], DS);
            fmpq_div_2exp(fmpq_mat_entry(M.a, u, c), fmpq_mat_entry(M.a, u, c), kFixOutput);
            fmpq_set(fmpq_mat_entry(M.a, c, u), fmpq_mat_entry(M.a, u, c));
          }
        if (B.P) {
          QMat Pt(B.k, s), Tm2(B.k, s);
          fmpq_mat_transpose(Pt.a, B.P->a);
          fmpq_mat_mul(Tm2.a, Pt.a, M.a);
          fmpq_mat_mul(C.a, Tm2.a, B.P->a);
          cur = C.a;
        }
        }
        std::size_t e = 0;
        for (slong r = 0; r < B.k; ++r)
          for (slong c = r; c < B.k; ++c, ++e) {
            const fmpq* x = fmpq_mat_entry(cur, r, c);
            if (fmpq_is_zero(x)) continue;
            const int ex = fr.dexp[q][static_cast<std::size_t>(r)] + fr.dexp[q][static_cast<std::size_t>(c)] + (a ? fr.sexp[a - 1] : 0);
            fr.F[q][a * Ec + e] = dd_ldexp(dd_of(x), ex);
          }
      }
      if (int_path) fmpz_mat_clear(Pint), fmpz_mat_clear(Pt_int), fmpz_mat_clear(Mi), fmpz_mat_clear(Ti), fmpz_mat_clear(Ci);
      fmpz_clear(den);
      fmpz_clear(DS);
    });
  }
  fr.T.assign(n * n, DD{});
  for (std::size_t a = 0; a < n; ++a) fr.T[a * n + a] = DD{1, 0};
  if (!orthonormalize || n == 0) return fr;
  // M = the sum over the blocks' entries (off-diagonal ones twice) of F_i F_j
  std::vector<DD> Mg(n * n, DD{});
  {
    std::mutex mu;
    parallel_for(nb, threads, [&](std::size_t q) {
      const slong k = blocks[blks[q]].k;
      const std::size_t Ec = static_cast<std::size_t>(k) * static_cast<std::size_t>(k + 1) / 2;
      std::vector<DD> part(n * n, DD{});
      std::vector<std::size_t> nz;
      std::size_t e = 0;
      for (slong r = 0; r < k; ++r)
        for (slong c = r; c < k; ++c, ++e) {
          const double w = r == c ? 1.0 : 2.0;
          nz.clear();
          for (std::size_t a = 0; a < n; ++a)
            if (fr.F[q][(a + 1) * Ec + e].hi != 0.0) nz.push_back(a);
          for (const std::size_t a : nz) {
            const DD wa = {fr.F[q][(a + 1) * Ec + e].hi * w, fr.F[q][(a + 1) * Ec + e].lo * w};
            for (const std::size_t a2 : nz)
              if (a2 >= a) part[a * n + a2] = dd_add(part[a * n + a2], dd_mul(wa, fr.F[q][(a2 + 1) * Ec + e]));
          }
        }
      std::lock_guard<std::mutex> g(mu);
      for (std::size_t a = 0; a < n; ++a)
        for (std::size_t a2 = a; a2 < n; ++a2) Mg[a * n + a2] = dd_add(Mg[a * n + a2], part[a * n + a2]);
    });
    for (std::size_t a = 0; a < n; ++a)
      for (std::size_t a2 = 0; a2 < a; ++a2) Mg[a * n + a2] = Mg[a2 * n + a];
  }
  std::vector<DD> Lc(n * n, DD{});
  fr.pmin = 1e300, fr.pmax = 0;
  for (std::size_t j = 0; j < n; ++j) {
    DD sjj = Mg[j * n + j];
    for (std::size_t k2 = 0; k2 < j; ++k2) sjj = dd_add(sjj, dd_neg(dd_mul(Lc[j * n + k2], Lc[j * n + k2])));
    if (!(sjj.hi > 0)) throw std::runtime_error("solve: the scaled matrices' Gram matrix is not positive definite (a lineality left)");
    fr.pmin = std::min(fr.pmin, sjj.hi), fr.pmax = std::max(fr.pmax, sjj.hi);
    const DD ljj = dd_sqrt(sjj);
    Lc[j * n + j] = ljj;
    for (std::size_t i = j + 1; i < n; ++i) {
      DD s2 = Mg[i * n + j];
      for (std::size_t k2 = 0; k2 < j; ++k2) s2 = dd_add(s2, dd_neg(dd_mul(Lc[i * n + k2], Lc[j * n + k2])));
      Lc[i * n + j] = dd_div(s2, ljj);
    }
  }
  for (std::size_t col = 0; col < n; ++col)
    for (std::size_t i = col + 1; i-- > 0;) {
      DD s2 = i == col ? DD{1, 0} : DD{0, 0};
      for (std::size_t k2 = i + 1; k2 <= col; ++k2) s2 = dd_add(s2, dd_neg(dd_mul(Lc[k2 * n + i], fr.T[k2 * n + col])));
      fr.T[i * n + col] = dd_div(s2, Lc[i * n + i]);
    }
  // F' = F T per block (the constant unchanged)
  parallel_for(nb, threads, [&](std::size_t q) {
    const slong k = blocks[blks[q]].k;
    const std::size_t Ec = static_cast<std::size_t>(k) * static_cast<std::size_t>(k + 1) / 2;
    std::vector<DD> out((n + 1) * Ec, DD{});
    std::vector<std::size_t> nz;
    for (std::size_t e = 0; e < Ec; ++e) {
      out[e] = fr.F[q][e];
      nz.clear();
      for (std::size_t a = 0; a < n; ++a)
        if (fr.F[q][(a + 1) * Ec + e].hi != 0.0) nz.push_back(a);
      if (nz.empty()) continue;
      for (std::size_t jp = nz.front(); jp < n; ++jp) {
        DD v{0, 0};
        for (const std::size_t a : nz) {
          if (a > jp) break;
          v = dd_add(v, dd_mul(fr.F[q][(a + 1) * Ec + e], fr.T[a * n + jp]));
        }
        out[(jp + 1) * Ec + e] = v;
      }
    }
    fr.F[q] = std::move(out);
  });
  return fr;
}

// The residues of every current matrix modulo `mp` (another prime than the images'): the records streamed with the
// forms' residues `cm`, then the current coordinates (rows sel, the congruence P read modulo mp); out[b] in Blk::p's
// layout (variable-major k x k), the variables with use[j] == 0 left zero; blocks with blk_use[b] == 0 (when given) left
// empty. (m2) The records' values multiply by Shoup's precomputed quotient; the congruence P^T M_j P runs as
// two FLINT products per chunk of variables, Y = [M_j] P stacked, then [Y_j^T] P (M_j symmetric); blocks largest first.
void current_residues(const std::vector<Blk>& blocks, const Forms& Fo, const std::vector<ulong>& cm, const ModP& mp,
                      const std::vector<char>& use, int threads, std::vector<std::vector<ulong>>& out,
                      const std::vector<char>* blk_use = nullptr) {
  const std::size_t nv = static_cast<std::size_t>(Fo.q) + 1;
  out.assign(blocks.size(), {});
  std::vector<std::size_t> J;  // the used variables
  std::vector<std::int64_t> pos(nv, -1);
  for (std::size_t j = 0; j < nv; ++j)
    if (use[j]) pos[j] = static_cast<std::int64_t>(J.size()), J.push_back(j);
  const std::size_t nj = J.size();
  std::vector<std::size_t> order;
  for (std::size_t b = 0; b < blocks.size(); ++b)
    if (blocks[b].k > 0 && (!blk_use || (*blk_use)[b])) order.push_back(b);
  std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
    const auto cost = [&](std::size_t x) { return blocks[x].key.size() + static_cast<std::size_t>(blocks[x].n0) * static_cast<std::size_t>(blocks[x].n0) * static_cast<std::size_t>(blocks[x].k); };
    return cost(a) > cost(b);
  });
  const ulong p = mp.m.n;
  parallel_for(order.size(), threads, [&](std::size_t o) {
    const std::size_t b = order[o];
    const Blk& B = blocks[b];
    const std::size_t E = static_cast<std::size_t>(B.n0) * static_cast<std::size_t>(B.n0 + 1) / 2;
    std::vector<ulong> Tp(nj * E, 0);  // entry-major: Tp[e nj + jj] (a record's terms write one entry's row)
    std::unordered_map<ulong, ulong> inv_den;  // the records' (small) denominators' inverses
    for (std::size_t i = 0; i < B.key.size(); ++i) {
      const fmpq* v = &B.v.v[i];
      ulong mv;
      if (fmpz_is_one(fmpq_denref(v))) {
        mv = fmpz_fdiv_ui(fmpq_numref(v), p);
      } else if (!COEFF_IS_MPZ(*fmpq_denref(v))) {
        const ulong dn = static_cast<ulong>(*fmpq_denref(v));  // positive (canonical)
        auto it = inv_den.find(dn);
        if (it == inv_den.end()) {
          const ulong dr = dn % p;
          if (!dr) throw std::runtime_error("solve: a denominator divisible by the image prime");
          it = inv_den.emplace(dn, n_invmod(dr, p)).first;
        }
        mv = nmod_mul(fmpz_fdiv_ui(fmpq_numref(v), p), it->second, mp.m);
      } else {
        mv = mp.of(v);
      }
      if (!mv) continue;
      const ulong mvp = n_mulmod_precomp_shoup(mv, p);
      ulong* row = Tp.data() + tri(B.lo[i], B.hi[i]) * nj;
      const auto key = static_cast<std::size_t>(B.key[i]);
      for (std::size_t t = Fo.off[key]; t < Fo.off[key + 1]; ++t) {
        const std::int64_t jj = pos[static_cast<std::size_t>(Fo.var[t])];
        if (jj < 0 || !cm[t]) continue;
        ulong& x = row[jj];
        x = nmod_add(x, n_mulmod_shoup(mv, cm[t], mvp, p), mp.m);
      }
    }
    const slong s = static_cast<slong>(B.sel.size()), k = B.k;
    out[b].assign(nv * static_cast<std::size_t>(k * k), 0);
    const auto Mat = [&](std::size_t jj, slong a, slong c) {
      const slong ra = B.sel[static_cast<std::size_t>(a)], rc = B.sel[static_cast<std::size_t>(c)];
      return Tp[tri(static_cast<std::int32_t>(std::min(ra, rc)), static_cast<std::int32_t>(std::max(ra, rc))) * nj + jj];
    };
    if (!B.P) {
      for (std::size_t jj = 0; jj < nj; ++jj) {
        ulong* o2 = out[b].data() + J[jj] * static_cast<std::size_t>(k * k);
        for (slong a = 0; a < s; ++a)
          for (slong c = 0; c < s; ++c) o2[a * k + c] = Mat(jj, a, c);
      }
      return;
    }
    nmod_mat_t Pm;
    nmod_mat_init(Pm, s, k, p);
    for (slong a = 0; a < s; ++a)
      for (slong c = 0; c < k; ++c) nmod_mat_entry(Pm, a, c) = mp.of(fmpq_mat_entry(B.P->a, a, c));
    const std::size_t CH = std::max<std::size_t>(1, std::min<std::size_t>(nj, static_cast<std::size_t>(4096 / std::max<slong>(1, s))));
    for (std::size_t j0 = 0; j0 < nj; j0 += CH) {
      const std::size_t ch = std::min(CH, nj - j0);
      nmod_mat_t X, Y, Zt, O;
      nmod_mat_init(X, static_cast<slong>(ch) * s, s, p);
      nmod_mat_init(Y, static_cast<slong>(ch) * s, k, p);
      nmod_mat_init(Zt, static_cast<slong>(ch) * k, s, p);
      nmod_mat_init(O, static_cast<slong>(ch) * k, k, p);
      for (slong a = 0; a < s; ++a)
        for (slong c = 0; c < s; ++c) {
          const slong ra = B.sel[static_cast<std::size_t>(a)], rc = B.sel[static_cast<std::size_t>(c)];
          const ulong* src = Tp.data() + tri(static_cast<std::int32_t>(std::min(ra, rc)), static_cast<std::int32_t>(std::max(ra, rc))) * nj + j0;
          for (std::size_t u = 0; u < ch; ++u) nmod_mat_entry(X, static_cast<slong>(u) * s + a, c) = src[u];
        }
      nmod_mat_mul(Y, X, Pm);  // Y_j = M_j P (s x k)
      for (std::size_t u = 0; u < ch; ++u)
        for (slong a = 0; a < s; ++a)
          for (slong c = 0; c < k; ++c) nmod_mat_entry(Zt, static_cast<slong>(u) * k + c, a) = nmod_mat_entry(Y, static_cast<slong>(u) * s + a, c);
      nmod_mat_mul(O, Zt, Pm);  // Y_j^T P = P^T M_j P
      for (std::size_t u = 0; u < ch; ++u) {
        ulong* o2 = out[b].data() + J[j0 + u] * static_cast<std::size_t>(k * k);
        for (slong r = 0; r < k; ++r)
          for (slong c = 0; c < k; ++c) o2[r * k + c] = nmod_mat_entry(O, static_cast<slong>(u) * k + r, c);
      }
      nmod_mat_clear(X), nmod_mat_clear(Y), nmod_mat_clear(Zt), nmod_mat_clear(O);
    }
    nmod_mat_clear(Pm);
  });
}

// The forms' terms modulo mp
std::vector<ulong> forms_residues(const Forms& Fo, const ModP& mp, int threads) {
  std::vector<ulong> cm(Fo.coef.size());
  parallel_for(Fo.coef.size() / 4096 + 1, threads, [&](std::size_t c) {
    for (std::size_t t = c * 4096; t < std::min(Fo.coef.size(), (c + 1) * 4096); ++t) cm[t] = mp.of(Fo.coef[t].get());
  });
  return cm;
}

// Residue vectors of one canonical shape from several primes, combined by CRT and read back as rationals (|numerator|,
// denominator <= sqrt(M / 2), M the primes' product); false when some entry does not read back
bool crt_read_back(const std::vector<std::vector<std::vector<ulong>>>& per_prime, const std::vector<ModP>& primes,
                   std::vector<std::vector<exact::Rational>>& out) {
  const std::size_t rows = per_prime[0].size(), cols = rows ? per_prime[0][0].size() : 0;
  out.assign(rows, std::vector<exact::Rational>(cols));
  fmpz_t r, M, r2;
  fmpz_init(r), fmpz_init(M), fmpz_init(r2);
  bool ok = true;
  for (std::size_t i = 0; i < rows && ok; ++i)
    for (std::size_t j = 0; j < cols && ok; ++j) {
      fmpz_set_ui(r, per_prime[0][i][j]);
      fmpz_set_ui(M, primes[0].m.n);
      for (std::size_t p = 1; p < per_prime.size(); ++p) {
        fmpz_CRT_ui(r2, r, M, per_prime[p][i][j], primes[p].m.n, 0);
        fmpz_set(r, r2);
        fmpz_mul_ui(M, M, primes[p].m.n);
      }
      if (fmpz_is_zero(r)) continue;
      ok = fmpq_reconstruct_fmpz(out[i][j].get(), r, M) != 0;
    }
  fmpz_clear(r), fmpz_clear(M), fmpz_clear(r2);
  return ok;
}

// Residue vectors over the variables `vars` mapped to key coordinates (dx = N alpha modulo the prime of `cm`, the forms'
// residues) and brought to reduced echelon form over the keys: the canonical form of their span there
std::vector<std::vector<ulong>> key_space_rref(const std::vector<std::vector<ulong>>& ns, const std::vector<std::size_t>& vars,
                                               const Forms& Fo, const std::vector<ulong>& cm, const ModP& mp) {
  const std::size_t K = Fo.off.size() - 1;
  std::vector<std::int64_t> pos(static_cast<std::size_t>(Fo.q) + 1, -1);
  for (std::size_t t = 0; t < vars.size(); ++t) pos[vars[t]] = static_cast<std::int64_t>(t);
  std::vector<std::vector<ulong>> rows;
  for (const auto& b : ns) {
    std::vector<ulong> dx(K, 0);
    for (std::size_t k = 0; k < K; ++k)
      for (std::size_t t = Fo.off[k]; t < Fo.off[k + 1]; ++t) {
        const std::int64_t p = pos[static_cast<std::size_t>(Fo.var[t])];
        if (p >= 0 && b[static_cast<std::size_t>(p)]) dx[k] = mp.add(dx[k], mp.mul(cm[t], b[static_cast<std::size_t>(p)]));
      }
    rows.push_back(std::move(dx));
  }
  rref_modp(rows, K, mp);
  return rows;
}

// Exact vectors over `vars` from key-space reduced echelon forms of several primes (CRT, read back), restricted to the
// variables' own keys; false when some entry does not read back
bool key_space_read_back(const std::vector<std::vector<std::vector<ulong>>>& per_prime, const std::vector<ModP>& primes,
                         const std::vector<std::size_t>& vars, const Forms& Fo, std::vector<std::vector<exact::Rational>>& out,
                         std::vector<std::vector<exact::Rational>>* Wout = nullptr) {
  std::vector<std::vector<exact::Rational>> W;
  if (!crt_read_back(per_prime, primes, W)) return false;
  out.assign(W.size(), std::vector<exact::Rational>(vars.size()));
  for (std::size_t a = 0; a < W.size(); ++a)
    for (std::size_t t = 0; t < vars.size(); ++t) out[a][t] = W[a][static_cast<std::size_t>(Fo.key_of_var[vars[t]])];
  if (Wout) *Wout = std::move(W);  // (m2) the rows themselves: the basis vectors' exact key values
  return true;
}

// The canonical null space (rref_modp / null_modp form over `vars`) of the stacked current residues of every block --
// every block entry (r <= c) a row over the variables: the lineality space modulo a prime; `rank` its row rank.
// (m2) Each block's rows reduced on its own (in chunks of 2m rows against its running basis, FLINT's rref),
// the blocks in parallel, then the bases merged pairwise; the same row space, so the same canonical null space as the
// one-row-at-a-time elimination it replaces (MQM_LINEALITY_SERIAL=1 keeps that). res[b]: block b's residues (Blk::p layout).
std::vector<std::vector<ulong>> lineality_null(const std::vector<Blk>& blocks, const std::vector<const std::vector<ulong>*>& res,
                                               const std::vector<std::size_t>& vars, const ModP& mp, std::vector<std::size_t>& fc,
                                               int threads = 1) {
  const std::size_t m = vars.size();
  static const bool serial = std::getenv("MQM_LINEALITY_SERIAL") != nullptr;
  fc.clear();
  if (serial) {
    std::vector<std::vector<ulong>> rows_by_pivot(m);
    std::vector<char> pivot(m, 0);
    std::size_t rank = 0;
    for (std::size_t b = 0; b < blocks.size() && rank < m; ++b) {
      const slong k = blocks[b].k;
      if (!res[b] || res[b]->empty()) continue;
      for (slong r = 0; r < k && rank < m; ++r)
        for (slong c = r; c < k && rank < m; ++c) {
          std::vector<ulong> v(m);
          bool nz = false;
          for (std::size_t t = 0; t < m; ++t) v[t] = (*res[b])[vars[t] * static_cast<std::size_t>(k * k) + static_cast<std::size_t>(r * k + c)], nz = nz || v[t];
          if (!nz) continue;
          for (std::size_t t = 0; t < m; ++t) {
            if (!v[t]) continue;
            if (!pivot[t]) {
              const ulong iv = mp.inv(v[t]);
              for (ulong& x : v) x = mp.mul(x, iv);
              rows_by_pivot[t] = std::move(v);
              pivot[t] = 1, ++rank;
              break;
            }
            const ulong f = v[t];
            for (std::size_t s = t; s < m; ++s) v[s] = mp.sub(v[s], mp.mul(f, rows_by_pivot[t][s]));
          }
        }
    }
    if (rank == m) return {};
    std::vector<std::vector<ulong>> rows;
    for (std::size_t t = 0; t < m; ++t)
      if (pivot[t]) rows.push_back(rows_by_pivot[t]);
    const std::vector<std::size_t> piv = rref_modp(rows, m, mp);
    return null_modp(rows, piv, m, mp, fc);
  }
  if (m == 0) return {};
  // the reduced basis (rank x m) of `rows` stacked under `basis`, in place
  const auto reduce = [&](std::vector<std::vector<ulong>>& basis, std::vector<std::vector<ulong>>& add) {
    for (auto& r : add) basis.push_back(std::move(r));
    add.clear();
    rref_modp_flint(basis, m, mp);
  };
  std::vector<std::vector<std::vector<ulong>>> bases;
  std::mutex mu;
  std::atomic<bool> full{false};
  std::vector<std::size_t> order;
  for (std::size_t b = 0; b < blocks.size(); ++b)
    if (blocks[b].k > 0 && res[b] && !res[b]->empty()) order.push_back(b);
  std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return blocks[a].k > blocks[b].k; });
  parallel_for(order.size(), threads, [&](std::size_t o) {
    if (full) return;
    const std::size_t b = order[o];
    const slong k = blocks[b].k;
    std::vector<std::vector<ulong>> basis, chunk;
    for (slong r = 0; r < k && !full; ++r)
      for (slong c = r; c < k; ++c) {
        std::vector<ulong> v(m);
        bool nz = false;
        for (std::size_t t = 0; t < m; ++t) v[t] = (*res[b])[vars[t] * static_cast<std::size_t>(k * k) + static_cast<std::size_t>(r * k + c)], nz = nz || v[t];
        if (!nz) continue;
        chunk.push_back(std::move(v));
        if (chunk.size() >= 2 * m) {
          reduce(basis, chunk);
          if (basis.size() == m) full = true;
        }
      }
    if (!chunk.empty()) reduce(basis, chunk);
    if (basis.size() == m) full = true;
    if (basis.empty()) return;
    std::lock_guard<std::mutex> g(mu);
    bases.push_back(std::move(basis));
  });
  if (full) return {};
  while (bases.size() > 1 && !full) {  // pairwise merges, in parallel
    const std::size_t h = bases.size() / 2;
    parallel_for(h, threads, [&](std::size_t i) {
      if (full) return;
      reduce(bases[i], bases[bases.size() - 1 - i]);
      if (bases[i].size() == m) full = true;
    });
    bases.resize(bases.size() - h);
  }
  if (full) return {};
  std::vector<std::vector<ulong>> rows = bases.empty() ? std::vector<std::vector<ulong>>{} : std::move(bases[0]);
  if (rows.size() == m) return {};
  const std::vector<std::size_t> piv = rref_modp(rows, m, mp);
  return null_modp(rows, piv, m, mp, fc);
}

// (m2) A subset of the blocks whose stacked residues already have the rank `target` (largest blocks first,
// merged until the rank is reached): the lineality read-back's other primes need only these (a prime where they fall
// short gives another shape and is dropped; the vectors read back are checked exactly against every block)
std::vector<char> lineality_blocks(const std::vector<Blk>& blocks, const std::vector<const std::vector<ulong>*>& res,
                                   const std::vector<std::size_t>& vars, const ModP& mp, std::size_t target) {
  const std::size_t m = vars.size();
  std::vector<char> use(blocks.size(), 0);
  std::vector<std::size_t> order;
  for (std::size_t b = 0; b < blocks.size(); ++b)
    if (blocks[b].k > 0) order.push_back(b);
  std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return blocks[a].k > blocks[b].k; });
  std::vector<std::vector<ulong>> basis;
  for (const std::size_t b : order) {
    if (basis.size() >= target) break;
    const slong k = blocks[b].k;
    std::vector<std::vector<ulong>> add;
    for (slong r = 0; r < k; ++r)
      for (slong c = r; c < k; ++c) {
        std::vector<ulong> v(m);
        bool nz = false;
        for (std::size_t t = 0; t < m; ++t) v[t] = (*res[b])[vars[t] * static_cast<std::size_t>(k * k) + static_cast<std::size_t>(r * k + c)], nz = nz || v[t];
        if (nz) add.push_back(std::move(v));
      }
    if (add.empty()) continue;
    const std::size_t before = basis.size();
    for (auto& r : add) basis.push_back(std::move(r));
    rref_modp_flint(basis, m, mp);
    if (basis.size() > before) use[b] = 1;
  }
  if (basis.size() < target) std::fill(use.begin(), use.end(), 1);  // (not reached: every block)
  return use;
}

// (m2) A block's current matrices in integer arithmetic: the records' values v = vint / DS, the congruence
// P = Pint / dP (one common denominator each); at integer key values Y (y = Y / D) the current matrix is
// Pint^T M(Y)[sel, sel] Pint / (DS D dP^2), M(Y) by fmpz_addmul. zero(Y): is it exactly zero (exact_current(B, y) == 0)?
struct IntCur {
  std::unique_ptr<ZVec> vint;
  fmpz_mat_t Pint;
  bool hasP = false;
  std::vector<slong> posr;  // an original row's place in sel (-1: not current)
  explicit IntCur(const Blk& B) {
    fmpz_t DS, dP, f;
    fmpz_init(DS), fmpz_init(dP), fmpz_init(f);
    fmpz_one(DS);
    for (const fmpq& x : B.v.v) fmpz_lcm(DS, DS, fmpq_denref(&x));
    vint = std::make_unique<ZVec>(B.v.v.size());
    for (std::size_t i = 0; i < B.v.v.size(); ++i) {
      fmpz_divexact(&vint->v[i], DS, fmpq_denref(&B.v.v[i]));
      fmpz_mul(&vint->v[i], &vint->v[i], fmpq_numref(&B.v.v[i]));
    }
    posr.assign(static_cast<std::size_t>(B.n0), -1);
    for (std::size_t a = 0; a < B.sel.size(); ++a) posr[static_cast<std::size_t>(B.sel[a])] = static_cast<slong>(a);
    const slong S = static_cast<slong>(B.sel.size());
    if (B.P) {
      hasP = true;
      const slong k = fmpq_mat_ncols(B.P->a);
      fmpz_one(dP);
      for (slong a = 0; a < S; ++a)
        for (slong c = 0; c < k; ++c) fmpz_lcm(dP, dP, fmpq_denref(fmpq_mat_entry(B.P->a, a, c)));
      fmpz_mat_init(Pint, S, k);
      for (slong a = 0; a < S; ++a)
        for (slong c = 0; c < k; ++c) {
          fmpz_divexact(f, dP, fmpq_denref(fmpq_mat_entry(B.P->a, a, c)));
          fmpz_mul(fmpz_mat_entry(Pint, a, c), f, fmpq_numref(fmpq_mat_entry(B.P->a, a, c)));
        }
    } else {
      fmpz_mat_init(Pint, 0, 0);
    }
    fmpz_clear(DS), fmpz_clear(dP), fmpz_clear(f);
  }
  ~IntCur() { fmpz_mat_clear(Pint); }
  IntCur(const IntCur&) = delete;
  IntCur& operator=(const IntCur&) = delete;
  bool zero(const Blk& B, const ZVec& Y) const {
    const slong S = static_cast<slong>(B.sel.size());
    fmpz_mat_t Mx;
    fmpz_mat_init(Mx, S, S);
    for (std::size_t i = 0; i < B.key.size(); ++i) {
      const fmpz* Yk = &Y.v[static_cast<std::size_t>(B.key[i])];
      if (fmpz_is_zero(Yk)) continue;
      const slong r1 = posr[static_cast<std::size_t>(B.lo[i])], r2 = posr[static_cast<std::size_t>(B.hi[i])];
      if (r1 < 0 || r2 < 0) continue;
      fmpz_addmul(fmpz_mat_entry(Mx, r1, r2), &vint->v[i], Yk);
      if (r1 != r2) fmpz_addmul(fmpz_mat_entry(Mx, r2, r1), &vint->v[i], Yk);
    }
    bool z = true;
    if (!hasP) {
      z = fmpz_mat_is_zero(Mx);
    } else if (!fmpz_mat_is_zero(Mx)) {
      const slong k = fmpz_mat_ncols(Pint);
      fmpz_mat_t T, Pt, C;
      fmpz_mat_init(T, S, k), fmpz_mat_init(Pt, k, S), fmpz_mat_init(C, k, k);
      fmpz_mat_mul(T, Mx, Pint);
      fmpz_mat_transpose(Pt, Pint);
      fmpz_mat_mul(C, Pt, T);
      z = fmpz_mat_is_zero(C);
      fmpz_mat_clear(T), fmpz_mat_clear(Pt), fmpz_mat_clear(C);
    }
    fmpz_mat_clear(Mx);
    return z;
  }
};

// y (exact rationals) as integers Y over one common denominator (the denominator itself is not needed for a zero test)
void integer_keys(const std::vector<exact::Rational>& y, ZVec& Y) {
  fmpz_t D, f;
  fmpz_init(D), fmpz_init(f);
  fmpz_one(D);
  for (const exact::Rational& x : y)
    if (!x.is_zero()) fmpz_lcm(D, D, fmpq_denref(x.get()));
  for (std::size_t k = 0; k < y.size(); ++k) {
    if (y[k].is_zero()) continue;
    fmpz_divexact(f, D, fmpq_denref(y[k].get()));
    fmpz_mul(&Y.v[k], f, fmpq_numref(y[k].get()));
  }
  fmpz_clear(D), fmpz_clear(f);
}

// Is V (k x kk, exact) a common kernel of the block's current matrices at every variable, i.e. T^T X(x) W = 0 for every
// x (W = T V; T the current coordinates over the original rows: sel, then P)? Freivalds over Q (the elimination's
// verify_solved standard): for two combinations rho (k x kk, weights in [1, 2^30] from fixed seeds) the functional
// L(key) = sum_records v (R(lo, hi) + [lo != hi] R(hi, lo)), R = T rho W^T, must vanish on every affine form --
// sum_key L(key) coef = 0 at every variable, exactly. A V that is not a kernel passes with probability <= 2^-60.
// (m2) fw (when given, one vector per trial): each key's form at random integer weights w_j in [1, 2^30]
// over every variable, so the per-variable sums need not be formed: sum_j w_j acc_j = sum_key L(key) fw(key) must vanish
// (a nonzero acc passes with probability <= 2^-30 a trial, on top of rho's); the per-variable test multiplied every key's
// tall coefficients (SU(3) L10: 187 s of thread time in the first pass)
bool verify_kernel(const Blk& B, const QMat& V, const Forms& Fo, std::uint64_t seed,
                   const std::vector<std::vector<exact::Rational>>* fw = nullptr) {
  const slong s = static_cast<slong>(B.sel.size()), k = B.k, kk = fmpq_mat_ncols(V.a);
  QMat T(B.n0, k);
  for (slong a = 0; a < s; ++a)
    for (slong i = 0; i < k; ++i) {
      if (B.P) fmpq_set(fmpq_mat_entry(T.a, B.sel[static_cast<std::size_t>(a)], i), fmpq_mat_entry(B.P->a, a, i));
      else if (a == i) fmpq_one(fmpq_mat_entry(T.a, B.sel[static_cast<std::size_t>(a)], i));
    }
  QMat W(B.n0, kk), Wt(kk, B.n0), RW(k, B.n0), R(B.n0, B.n0), rho(k, kk);
  fmpq_mat_mul(W.a, T.a, V.a);
  fmpq_mat_transpose(Wt.a, W.a);
  const std::size_t nv = static_cast<std::size_t>(Fo.q) + 1;
  std::uint64_t st = seed;
  const auto next = [&st] {  // SplitMix64
    std::uint64_t z = (st += 0x9e3779b97f4a7c15ull);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
    return z ^ (z >> 31);
  };
  fmpq_t c;
  fmpq_init(c);
  bool ok = true;
  for (int trial = 0; trial < 2 && ok; ++trial) {
    for (slong i = 0; i < k; ++i)
      for (slong t = 0; t < kk; ++t) fmpq_set_ui(fmpq_mat_entry(rho.a, i, t), 1 + (next() >> 34), 1);
    fmpq_mat_mul(RW.a, rho.a, Wt.a);  // rho W^T (k x n0)
    fmpq_mat_mul(R.a, T.a, RW.a);     // T rho W^T (n0 x n0)
    std::map<std::int32_t, exact::Rational> L;
    for (std::size_t r = 0; r < B.key.size(); ++r) {
      fmpq_set(c, fmpq_mat_entry(R.a, B.lo[r], B.hi[r]));
      if (B.lo[r] != B.hi[r]) fmpq_add(c, c, fmpq_mat_entry(R.a, B.hi[r], B.lo[r]));
      if (fmpq_is_zero(c)) continue;
      fmpq_mul(c, c, &B.v.v[r]);
      exact::Rational& l = L[B.key[r]];
      fmpq_add(l.get(), l.get(), c);
    }
    if (fw) {
      exact::Rational tot(0);
      for (const auto& [key, l] : L) {
        if (l.is_zero()) continue;
        fmpq_mul(c, l.get(), (*fw)[static_cast<std::size_t>(trial)][static_cast<std::size_t>(key)].get());
        fmpq_add(tot.get(), tot.get(), c);
      }
      ok = ok && tot.is_zero();
      continue;
    }
    std::vector<exact::Rational> acc(nv);
    for (const auto& [key, l] : L) {
      if (l.is_zero()) continue;
      for (std::size_t q = Fo.off[static_cast<std::size_t>(key)]; q < Fo.off[static_cast<std::size_t>(key) + 1]; ++q) {
        fmpq_mul(c, l.get(), Fo.coef[q].get());
        fmpq_add(acc[static_cast<std::size_t>(Fo.var[q])].get(), acc[static_cast<std::size_t>(Fo.var[q])].get(), c);
      }
    }
    for (const exact::Rational& a : acc) ok = ok && a.is_zero();
  }
  fmpq_clear(c);
  return ok;
}

// A recession direction of several variables, proposed by a probe SDP on the images and accepted only when exact
// (docs/SDP.md §1): maximize sum_b <D_b^2, B_b(d)> over B_b(d) = sum_j d_j F_bj >= 0, sum_b <D_b^2, B_b(d)> <= 1
// (D_b the power-of-two row scaling: a congruence, the cone unchanged), d restricted to the solutions of exact linear
// conditions, each a function of the current matrices' residues -- so the same canonical null space is computed modulo
// any prime and read back exactly (read_back; else CRT over further primes until two agree):
//  - c . d = 0;
//  - only blocks with a variable enter (a constant block, a zero block in the probe, would leave it without interior);
//  - a row whose diagonal vanishes for every d in the subspace vanishes in any B_b >= 0: its entries are conditions
//    (repeated until no such row is left);
//  - the optimum is 1 when a direction exists, else 0; the solution d* lies in the relative interior of the optimal
//    face, so a row whose diagonal vanishes at d* vanishes on the whole face, and the remaining rows' numerical kernel
//    at d*, rationalized from its reduced echelon form, gives B_b(d) v = 0 (the old engine's face kernels); d is then
//    rounded in the coordinates of the face's exact basis (continued fractions, denominators 10 .. 10^6);
//  - accepted when c . d = 0 and every B_b(d) is exactly positive semidefinite and some is not zero (exact_current
//    against the solved map); failing that, the probe again inside the face (at most three rounds).
// An exact subspace basis matters: the directions lie on faces without interior, which a basis off by rounding misses
// (the old engine's float z-space probe missed directions for this reason).
// Returns the direction (dense over the variables 0..q, d_0 = 0) or an empty vector; `log` gets one line per probe.
std::vector<exact::Rational> probe_direction(std::vector<Blk>& blocks, const Forms& Fo, const std::vector<exact::Rational>& cvec,
                                             const std::vector<char>& active, const ModP& mp, const std::string& dir,
                                             const std::string& binary, int threads, std::string& log,
                                             const std::vector<double>* drift = nullptr,
                                             const std::vector<char>* allowed = nullptr) {
  // TEMP (2026-11-24): `allowed` (per key; nullptr: every key) restricts the probe to directions whose key
  // values vanish outside the allowed keys (graded probes, MQM_PROBE_GRADED: the old engine's SU(3) L10 recession
  // directions were each of one weight); with an exact basis of the probe's subspace, its matrices are the exact images
  // of the basis vectors (exact_current), not sums of the free variables' double images, which cancel catastrophically
  // when the solved map is tall (SU(3) L10: 2,544 bits)
  const auto tp = Clock::now();
  // (m2) where a probe's time goes: the conditions, the exact read-back per part, the exact images, the
  // probe SDP, the acceptance tests and the face steps; appended to the probe's log line
  struct PT {
    double cond = 0, forms = 0, cur = 0, condp = 0, krref = 0, crt = 0, images = 0, keyvals = 0, sdpa = 0, accept = 0, face = 0, frame = 0, numbasis = 0;
    int primes = 0;
  } pt;
  const auto lap = [](Clock::time_point& t) {
    const double x = since(t);
    t = Clock::now();
    return x;
  };
  const std::size_t nv = static_cast<std::size_t>(Fo.q) + 1;
  std::vector<std::size_t> pv;  // the probe's variables
  for (std::size_t j = 1; j < nv; ++j) {
    if (!active[j]) continue;
    bool used = false;
    for (Blk& B : blocks)
      for (slong i = 0; i < B.k * B.k && !used; ++i) used = B.pimg(j)[i] != 0;
    if (used) pv.push_back(j);
  }
  const std::size_t n = pv.size();
  std::vector<std::int64_t> posv(nv, -1);  // a variable's place among the probe's (-1: not a probe variable)
  for (std::size_t t = 0; t < n; ++t) posv[pv[t]] = static_cast<std::int64_t>(t);
  char line[1200];
  std::snprintf(line, sizeof line, allowed ? "probe (graded): %zu variables" : "probe: %zu variables", n);
  log += line;
  const auto finish = [&](const char* what) {
    char tl[400];
    std::snprintf(tl, sizeof tl, " {cond %.1f; read-back %d primes: forms %.1f, residues %.1f, conditions %.1f, key rref %.1f, crt %.1f; key values %.1f, images %.1f; frame %.1f, numerical basis %.1f; sdpa %.1f; accept %.1f; face %.1f}",
                  pt.cond, pt.primes, pt.forms, pt.cur, pt.condp, pt.krref, pt.crt, pt.keyvals, pt.images, pt.frame, pt.numbasis, pt.sdpa, pt.accept, pt.face);
    std::snprintf(line, sizeof line, "%s; %.3f s%s\n", what, since(tp), tl);
    log += line;
  };
  if (!n) {
    finish("; none");
    return {};
  }
  std::vector<std::size_t> pb;  // the probe blocks
  for (std::size_t b = 0; b < blocks.size(); ++b) {
    Blk& B = blocks[b];
    bool any = false;
    for (std::size_t t = 0; t < n && !any; ++t)
      for (slong i = 0; i < B.k * B.k && !any; ++i) any = B.pimg(pv[t])[i] != 0;
    if (any) pb.push_back(b);
  }
  // the face's conditions found so far: zero rows (probe block, row) and kernel vectors on rows
  struct FaceKernel {
    std::size_t q;
    std::vector<slong> rows;
    std::vector<exact::Rational> v;
  };
  std::set<std::pair<std::size_t, slong>> face_zero;
  std::vector<FaceKernel> face_ker;
  // the conditions modulo a prime from residues res (per block, Blk::p layout): the canonical null space over pv, its
  // free columns, and the rows kept per probe block
  struct Sub {
    std::vector<std::vector<ulong>> ns;
    std::vector<std::size_t> fc;
    std::vector<std::vector<slong>> rows;
  };
  // (m2) the live columns: a variable whose own (free) key lies outside the allowed keys is 0 in every
  // solution (that key's equation is d_t = 0), so the conditions run over the others (vt) and the null space is embedded
  // back with zeros there -- the same canonical null space (MQM_PROBE_ALL_COLUMNS=1: every column, as before)
  std::vector<std::size_t> vt;
  {
    static const bool all_columns = std::getenv("MQM_PROBE_ALL_COLUMNS") != nullptr;
    for (std::size_t t = 0; t < n; ++t) {
      const std::int64_t own = Fo.key_of_var[pv[t]];
      if (all_columns || !allowed || own < 0 || (*allowed)[static_cast<std::size_t>(own)]) vt.push_back(t);
    }
  }
  const std::size_t nn = vt.size();
  std::vector<std::int64_t> posvt(n, -1);
  for (std::size_t i = 0; i < nn; ++i) posvt[vt[i]] = static_cast<std::int64_t>(i);
  const auto conditions = [&](const std::vector<ulong>* const* res, const ModP& m, const std::vector<ulong>& fres) {
    const auto at = [&](std::size_t q, std::size_t t, slong r, slong c) {
      const slong k = blocks[pb[q]].k;
      return (*res[q])[pv[t] * static_cast<std::size_t>(k * k) + static_cast<std::size_t>(r * k + c)];
    };
    std::vector<std::vector<ulong>> eqs;
    const auto add = [&](std::vector<ulong>&& e) {
      for (const ulong x : e)
        if (x) {
          eqs.push_back(std::move(e));
          return;
        }
    };
    {
      std::vector<ulong> cd(nn);
      for (std::size_t i = 0; i < nn; ++i) cd[i] = m.of(cvec[pv[vt[i]]].get());
      add(std::move(cd));
    }
    if (allowed)  // every key outside the allowed ones vanishes: sum_t (its form's coefficient of variable pv[t]) d_t = 0
      for (std::size_t k = 0; k + 1 < Fo.off.size(); ++k) {
        if ((*allowed)[k]) continue;
        std::vector<ulong> e(nn, 0);
        for (std::size_t u = Fo.off[k]; u < Fo.off[k + 1]; ++u) {
          const std::int64_t at_t = posv[static_cast<std::size_t>(Fo.var[u])];
          if (at_t < 0 || !fres[u]) continue;
          const std::int64_t i = posvt[static_cast<std::size_t>(at_t)];
          if (i >= 0) e[static_cast<std::size_t>(i)] = m.add(e[static_cast<std::size_t>(i)], fres[u]);
        }
        add(std::move(e));
      }
    Sub s;
    s.rows.resize(pb.size());
    for (std::size_t q = 0; q < pb.size(); ++q)
      for (slong r = 0; r < blocks[pb[q]].k; ++r)
        if (!face_zero.count({q, r})) s.rows[q].push_back(r);
    for (const auto& [q, r] : face_zero)
      for (slong c = 0; c < blocks[pb[q]].k; ++c) {
        std::vector<ulong> e(nn);
        for (std::size_t i = 0; i < nn; ++i) e[i] = at(q, vt[i], r, c);
        add(std::move(e));
      }
    for (const FaceKernel& fk : face_ker) {
      std::vector<ulong> vm(fk.v.size());
      for (std::size_t c = 0; c < fk.v.size(); ++c) vm[c] = fk.v[c].is_zero() ? 0 : m.of(fk.v[c].get());
      for (const slong a : fk.rows) {
        std::vector<ulong> e(nn, 0);
        for (std::size_t i = 0; i < nn; ++i)
          for (std::size_t c = 0; c < fk.rows.size(); ++c)
            if (vm[c]) e[i] = m.add(e[i], m.mul(at(fk.q, vt[i], a, fk.rows[c]), vm[c]));
        add(std::move(e));
      }
    }
    std::vector<std::vector<ulong>> nsr;  // the null space over the live columns
    std::vector<std::size_t> fcr;
    for (bool more = true; more;) {
      std::vector<std::vector<ulong>> red = eqs;
      const std::vector<std::size_t> piv = rref_modp(red, nn, m);
      nsr = null_modp(red, piv, nn, m, fcr);
      eqs = std::move(red);
      more = false;
      for (std::size_t q = 0; q < pb.size(); ++q) {
        std::vector<slong> keep;
        for (const slong r : s.rows[q]) {
          bool zero = true;
          for (std::size_t z = 0; z < nsr.size() && zero; ++z) {
            ulong x = 0;
            for (std::size_t i = 0; i < nn; ++i)
              if (nsr[z][i]) x = m.add(x, m.mul(at(q, vt[i], r, r), nsr[z][i]));
            zero = x == 0;
          }
          if (!zero) {
            keep.push_back(r);
            continue;
          }
          for (const slong c : s.rows[q]) {
            std::vector<ulong> e(nn);
            for (std::size_t i = 0; i < nn; ++i) e[i] = at(q, vt[i], r, c);
            add(std::move(e));
          }
          more = true;
        }
        s.rows[q] = std::move(keep);
      }
    }
    s.ns.assign(nsr.size(), std::vector<ulong>(n, 0));
    for (std::size_t z = 0; z < nsr.size(); ++z)
      for (std::size_t i = 0; i < nn; ++i) s.ns[z][vt[i]] = nsr[z][i];
    s.fc.clear();
    for (const std::size_t f : fcr) s.fc.push_back(vt[f]);
    return s;
  };
  std::vector<const std::vector<ulong>*> img0(pb.size());
  for (std::size_t q = 0; q < pb.size(); ++q) img0[q] = &blocks[pb[q]].p;
  // the orthonormal frame (numerical work on ill-conditioned problems: SU(3) L10), computed when first needed
  std::unique_ptr<Frame> frame;
  const auto get_frame = [&]() -> Frame& {
    if (!frame) {
      const auto tf = Clock::now();
      frame = std::make_unique<Frame>(orthonormal_frame(blocks, pb, pv, Fo, mp, threads, true));
      pt.frame += since(tf);
    }
    return *frame;
  };
  const auto etri = [](slong k, slong r, slong c) { return static_cast<std::size_t>(r * k - r * (r - 1) / 2 + (c - r)); };
  bool in_frame = false;  // the probe's basis Zd in the frame's coordinates w' (else the free variables')
  // A numerical basis of s's null space (a proposal's subspace when the exact basis does not read back): the conditions'
  // rows (c . d; the face's zero rows and kernel rows; every entry of each row s dropped) of which those independent
  // modulo p are kept (rank n - nu exactly), each equilibrated by powers of two, then Householder QR of E^T: the last
  // nu columns of Q span null(E) with error ~ eps cond(E) (the normal equations' eigenvectors square cond)
  const auto numerical_basis = [&](const Sub& s, std::vector<double>& Zd, bool use_frame) {
    Frame* fr = use_frame ? &get_frame() : nullptr;  // the double rows in the frame's coordinates w' (well conditioned)
    const auto fval = [&](std::size_t q, std::size_t t, slong r, slong c) {  // F'_t(r, c), frame-scaled
      const slong k = blocks[pb[q]].k;
      const std::size_t Ec = static_cast<std::size_t>(k) * static_cast<std::size_t>(k + 1) / 2;
      return fr->F[q][(t + 1) * Ec + etri(k, std::min(r, c), std::max(r, c))].hi;
    };
    const std::size_t nu = s.ns.size(), r = n - nu;
    std::vector<std::vector<ulong>> rows_p;
    std::vector<std::vector<double>> rows_d;
    std::vector<std::vector<ulong>> basis(n);
    std::vector<char> pivot(n, 0);
    std::size_t rank = 0;
    const auto offer = [&](std::vector<ulong> vp, std::vector<double> vd) {
      if (rank == r) return;
      std::vector<ulong> v = vp;
      for (std::size_t t = 0; t < n; ++t) {
        if (!v[t]) continue;
        if (!pivot[t]) {
          const ulong iv = mp.inv(v[t]);
          for (ulong& x : v) x = mp.mul(x, iv);
          basis[t] = std::move(v);
          pivot[t] = 1, ++rank;
          rows_d.push_back(std::move(vd));
          return;
        }
        const ulong f = v[t];
        for (std::size_t u2 = t; u2 < n; ++u2) v[u2] = mp.sub(v[u2], mp.mul(f, basis[t][u2]));
      }
    };
    const auto entry = [&](std::size_t q, slong a, slong c) {
      Blk& B = blocks[pb[q]];
      std::vector<ulong> vp(n);
      std::vector<double> vd(n);
      for (std::size_t t = 0; t < n; ++t) vp[t] = B.pimg(pv[t])[a * B.k + c], vd[t] = fr ? fval(q, t, a, c) : B.dimg(pv[t])[a * B.k + c];
      offer(std::move(vp), std::move(vd));
    };
    {
      std::vector<ulong> vp(n);
      std::vector<double> vd(n);
      for (std::size_t t = 0; t < n; ++t) vp[t] = mp.of(cvec[pv[t]].get()), vd[t] = fmpq_get_d(cvec[pv[t]].get());
      if (fr) {  // c' = T^T (c scaled by the variables' powers of two)
        std::vector<double> cs(n);
        for (std::size_t a = 0; a < n; ++a) cs[a] = std::ldexp(fmpq_get_d(cvec[pv[a]].get()), fr->sexp[a]);
        for (std::size_t jp = 0; jp < n; ++jp) {
          double v = 0;
          for (std::size_t a = 0; a <= jp; ++a) v += cs[a] * fr->T[a * n + jp].hi;
          vd[jp] = v;
        }
      }
      offer(std::move(vp), std::move(vd));
    }
    for (const FaceKernel& fk : face_ker) {
      Blk& B = blocks[pb[fk.q]];
      for (const slong a : fk.rows) {
        std::vector<ulong> vp(n, 0);
        std::vector<double> vd(n, 0.0);
        for (std::size_t t = 0; t < n; ++t)
          for (std::size_t c = 0; c < fk.rows.size(); ++c)
            if (!fk.v[c].is_zero()) {
              vp[t] = mp.add(vp[t], mp.mul(B.pimg(pv[t])[a * B.k + fk.rows[c]], mp.of(fk.v[c].get())));
              vd[t] += fr ? fval(fk.q, t, a, fk.rows[c]) * std::ldexp(fmpq_get_d(fk.v[c].get()), -fr->dexp[fk.q][static_cast<std::size_t>(fk.rows[c])])
                          : B.dimg(pv[t])[a * B.k + fk.rows[c]] * fmpq_get_d(fk.v[c].get());
            }
        offer(std::move(vp), std::move(vd));
      }
    }
    for (std::size_t q = 0; q < pb.size() && rank < r; ++q) {
      std::vector<char> kept(static_cast<std::size_t>(blocks[pb[q]].k), 0);
      for (const slong a : s.rows[q]) kept[static_cast<std::size_t>(a)] = 1;
      for (slong a = 0; a < blocks[pb[q]].k && rank < r; ++a) {
        if (kept[static_cast<std::size_t>(a)]) continue;
        for (slong c = 0; c < blocks[pb[q]].k && rank < r; ++c) entry(q, a, c);
      }
    }
    if (rank != r) return false;
    // equilibrate: columns by powers of two (their largest entry), then rows to unit largest entry
    std::vector<int> ce(n, 0);
    for (std::size_t t = 0; t < n; ++t) {
      double mx = 0;
      for (const auto& row : rows_d) mx = std::max(mx, std::fabs(row[t]));
      ce[t] = mx > 0 ? -static_cast<int>(std::lround(std::log2(mx))) : 0;
    }
    std::vector<double> A(n * r);  // E^T (n x r), column-major per row of E
    for (std::size_t i = 0; i < r; ++i) {
      double mx = 0;
      for (std::size_t t = 0; t < n; ++t) mx = std::max(mx, std::fabs(std::ldexp(rows_d[i][t], ce[t])));
      for (std::size_t t = 0; t < n; ++t) A[t * r + i] = mx > 0 ? std::ldexp(rows_d[i][t], ce[t]) / mx : 0.0;
    }
    // Householder QR of A (n x r): reflectors v_i; Q = H_0 .. H_{r-1}; null(E') = Q[:, r..n)
    std::vector<std::vector<double>> vs;
    for (std::size_t i = 0; i < r; ++i) {
      double nrm = 0;
      for (std::size_t t = i; t < n; ++t) nrm += A[t * r + i] * A[t * r + i];
      nrm = std::sqrt(nrm);
      std::vector<double> v(n, 0.0);
      if (nrm == 0) {
        vs.push_back(std::move(v));
        continue;
      }
      const double alpha = A[i * r + i] > 0 ? -nrm : nrm;
      for (std::size_t t = i; t < n; ++t) v[t] = A[t * r + i];
      v[i] -= alpha;
      double vn = 0;
      for (std::size_t t = i; t < n; ++t) vn += v[t] * v[t];
      if (vn > 0)
        for (std::size_t c = i; c < r; ++c) {  // A <- (I - 2 v v^T / v.v) A
          double dot = 0;
          for (std::size_t t = i; t < n; ++t) dot += v[t] * A[t * r + c];
          const double f = 2 * dot / vn;
          for (std::size_t t = i; t < n; ++t) A[t * r + c] -= f * v[t];
        }
      vs.push_back(std::move(v));
    }
    Zd.assign(n * nu, 0.0);
    for (std::size_t a = 0; a < nu; ++a) {
      std::vector<double> e(n, 0.0);
      e[r + a] = 1.0;
      for (std::size_t i = r; i-- > 0;) {  // e <- H_i e (Q e_{r+a})
        const std::vector<double>& v = vs[i];
        double vn = 0, dot = 0;
        for (std::size_t t = i; t < n; ++t) vn += v[t] * v[t], dot += v[t] * e[t];
        if (vn == 0) continue;
        const double f = 2 * dot / vn;
        for (std::size_t t = i; t < n; ++t) e[t] -= f * v[t];
      }
      for (std::size_t t = 0; t < n; ++t) Zd[t * nu + a] = std::ldexp(e[t], ce[t]);  // null(E) = C null(E C)
    }
    return true;
  };
  // the exact basis of s (prime 0): read back, else CRT over further primes (the same conditions) until two agree
  // (m2) W (when given): the basis vectors' exact key values (the read-back's key-space rows, in the order
  // of Z's rows), so the exact images need no key_values over the tall forms; empty when the basis read back directly.
  // MQM_PROBE_EXACT_MAX (default 64): a subspace of more dimensions skips the CRT read-back (SU(3) L10: the general
  // probe's 211 dimensions did not read back in 80 primes, 112 s, then the numerical basis)
  std::vector<char> probe_blk(blocks.size(), 0);
  for (const std::size_t b : pb) probe_blk[b] = 1;
  const auto exact_of = [&](const Sub& s, std::vector<std::vector<exact::Rational>>& Z, int& primes_used,
                            std::vector<std::vector<exact::Rational>>* W = nullptr) {
    primes_used = 1;
    Z = read_back(s.ns, pv, Fo, mp, Fo.key_of_var, W);
    if (Z.size() == s.ns.size()) return true;
    if (W) W->clear();
    static const std::size_t exact_max = std::getenv("MQM_PROBE_EXACT_MAX") ? static_cast<std::size_t>(std::atol(std::getenv("MQM_PROBE_EXACT_MAX"))) : 64;
    if (s.ns.size() > exact_max) {
      Z.clear();
      return false;
    }
    std::vector<ModP> primes{mp};
    std::vector<std::vector<std::vector<ulong>>> per{key_space_rref(s.ns, pv, Fo, Fo.modp, mp)};  // key coordinates: small there
    std::vector<std::vector<exact::Rational>> prev, prevW;
    std::vector<char> use(nv, 0);
    for (const std::size_t t : vt) use[pv[t]] = 1;  // (m2) the live columns only
    // TEMP (2026-11-24): MQM_PROBE_PRIMES=N (default 12) primes at most; SU(3) L10's X^7 psi^2 and X^6 Pi^2
    // directions (keys read at rational points) need more
    static const int max_primes = std::getenv("MQM_PROBE_PRIMES") ? std::atoi(std::getenv("MQM_PROBE_PRIMES")) : 12;
    // (m2) MQM_PROBE_PRIME_BATCH (default 2) primes at a time, each with its share of the threads: the
    // conditions and the key-space echelon form (serial) of one overlap the other's residues; the primes still join the
    // CRT one by one in index order, so the basis is the same (at most batch - 1 primes are computed past the agreement)
    static const int batch = std::max(1, std::getenv("MQM_PROBE_PRIME_BATCH") ? std::atoi(std::getenv("MQM_PROBE_PRIME_BATCH")) : 2);
    struct PR {
      ModP p;
      std::vector<std::vector<ulong>> kr;
      bool ok = false;
      double forms = 0, cur = 0, cond = 0, krref = 0;
    };
    for (int pi0 = 1; pi0 <= max_primes;) {  // (a basis needing more is used numerically)
      const int nbat = std::min(batch, max_primes - pi0 + 1);
      std::vector<PR> prs(static_cast<std::size_t>(nbat));
      const int sub_threads = std::max(1, threads / nbat);
      parallel_for(static_cast<std::size_t>(nbat), nbat, [&](std::size_t i) {
        PR& r = prs[i];
        r.p = ModP(pi0 + static_cast<int>(i));
        auto t0 = Clock::now();
        const std::vector<ulong> cm = forms_residues(Fo, r.p, sub_threads);
        r.forms = lap(t0);
        std::vector<std::vector<ulong>> res;
        current_residues(blocks, Fo, cm, r.p, use, sub_threads, res, &probe_blk);
        r.cur = lap(t0);
        std::vector<const std::vector<ulong>*> imgs(pb.size());
        for (std::size_t q = 0; q < pb.size(); ++q) imgs[q] = &res[pb[q]];
        const Sub si = conditions(imgs.data(), r.p, cm);
        r.cond = lap(t0);
        if (si.fc != s.fc || si.rows != s.rows) return;  // another shape: an unlucky prime; dropped
        r.kr = key_space_rref(si.ns, pv, Fo, cm, r.p);
        r.krref = lap(t0);
        r.ok = r.kr.size() == per.front().size();
      });
      pi0 += nbat;
      for (PR& r : prs) {
        pt.forms += r.forms / nbat, pt.cur += r.cur / nbat, pt.condp += r.cond / nbat, pt.krref += r.krref / nbat;
      }
      bool agreed = false;
      for (PR& r : prs) {
      auto tl0 = Clock::now();
      ++pt.primes;
      if (!r.ok) continue;
      primes.push_back(r.p);
      per.push_back(std::move(r.kr));
      primes_used = static_cast<int>(primes.size());
      std::vector<std::vector<exact::Rational>> cur, curW;
      const bool rb_ok = key_space_read_back(per, primes, pv, Fo, cur, &curW);
      pt.crt += lap(tl0);
      if (!rb_ok) continue;
      // two primes agree on every key entry (the variables' entries among them)
      bool same = prevW.size() == curW.size();
      for (std::size_t a = 0; same && a < curW.size(); ++a)
        for (std::size_t t = 0; same && t < curW[a].size(); ++t) same = curW[a][t] == prevW[a][t];
      if (same) {
        Z = std::move(cur);
        if (W) *W = std::move(curW);
        agreed = true;
        break;
      }
      prev = std::move(cur), prevW = std::move(curW);
      }
      if (agreed) return true;
    }
    Z.clear();
    return false;
  };
  // the exact test: c . d = 0, every B_b(d) >= 0 exactly, some not zero
  std::vector<exact::Rational> d(nv);
  // (m2) ypre (when given): d's key values, already known (the basis' key-space rows combined), so the
  // tall forms are not evaluated again
  const auto accept = [&](const std::vector<exact::Rational>& dd, const std::vector<exact::Rational>* ypre = nullptr) {
    auto ta0 = Clock::now();
    struct AddOnExit {
      double& acc;
      Clock::time_point& t;
      ~AddOnExit() { acc += since(t); }
    } add_on_exit{pt.accept, ta0};
    std::fill(d.begin(), d.end(), exact::Rational(0));
    bool any_d = false;
    for (std::size_t t = 0; t < n; ++t) d[pv[t]] = dd[t], any_d = any_d || !dd[t].is_zero();
    if (!any_d) return false;
    exact::Rational cd(0);
    for (std::size_t j = 1; j < nv; ++j) cd += cvec[j] * d[j];
    if (!cd.is_zero()) return false;
    const std::vector<exact::Rational> y = ypre ? *ypre : key_values(Fo, d);
    std::atomic<bool> psd{true}, any{false};
    parallel_for(blocks.size(), threads, [&](std::size_t b) {
      if (!psd || blocks[b].k == 0) return;
      const std::unique_ptr<QMat> E = exact_current(blocks[b], y);
      if (fmpq_mat_is_zero(E->a)) return;
      any = true;
      if (psd_sign(E->a, blocks[b].k) != 1) psd = false;
    });
    return psd && any;
  };
  // rounds x, the coordinates of d at the pivots of the exact basis Z (reduced echelon form over pv), and accepts
  //  with `se`, x are the coordinates scaled by 2^-se (the probe's variable scaling: comparable sizes), so
  // they are rounded there and the exact power of two put back; the denominators then go to 10^8
  // (m2) Wk (when given): Z's rows' key values, combined alongside for the exact test
  const auto round_and_accept = [&](const std::vector<double>& x, const std::vector<std::vector<exact::Rational>>& Z, long long& at_q,
                                    const std::vector<int>* se = nullptr,
                                    const std::vector<std::vector<exact::Rational>>* Wk = nullptr) {
    double big = 0;
    for (const double y : x) big = std::max(big, std::fabs(y));
    if (!(big > 0)) return false;
    for (long long Q = 10; Q <= (se ? 100000000LL : 1000000LL); Q *= 10) {
      std::vector<exact::Rational> dd(n);
      std::vector<exact::Rational> yy(Wk ? Fo.off.size() - 1 : 0);
      for (std::size_t i = 0; i < x.size(); ++i) {
        const double y = x[i] / big;
        if (std::fabs(y) < 1e-11) continue;
        const auto [pn, qd] = best_rational(y, Q);
        if (!pn) continue;
        exact::Rational zi(pn, qd);
        if (se && (*se)[i] != 0) {  // times 2^se exactly
          fmpq_t two;
          fmpq_init(two);
          fmpq_set_si(two, 1, 1);
          if ((*se)[i] > 0) fmpq_mul_2exp(two, two, static_cast<ulong>((*se)[i]));
          else fmpq_div_2exp(two, two, static_cast<ulong>(-(*se)[i]));
          fmpq_mul(zi.get(), zi.get(), two);
          fmpq_clear(two);
        }
        for (std::size_t t = 0; t < n; ++t)
          if (!Z[i][t].is_zero()) dd[t] += Z[i][t] * zi;
        if (Wk)
          for (std::size_t k = 0; k < yy.size(); ++k)
            if (!(*Wk)[i][k].is_zero()) yy[k] += (*Wk)[i][k] * zi;
      }
      if (accept(dd, Wk ? &yy : nullptr)) {
        at_q = Q;
        return true;
      }
    }
    return false;
  };
  for (int round = 0; round < 3; ++round) {
    auto tc0 = Clock::now();
    const Sub s = conditions(img0.data(), mp, Fo.modp);
    pt.cond += lap(tc0);
    const std::size_t nu = s.ns.size();
    std::snprintf(line, sizeof line, "%s probe %d: %zu after the conditions", round ? ";" : ":", round + 1, nu);
    log += line;
    if (nu == 0) {
      finish("; none left");
      return {};
    }
    std::vector<double> dstar(n, 0.0);  // d* over the probe variables
    std::vector<double> dprime;         // d* in the frame's coordinates w' (when the frame is used)
    // exact images : per probe block, per basis vector, its current matrix on the kept rows (doubles of the
    // exact values), and the probe's solution u over the basis
    std::vector<std::vector<std::vector<double>>> EI;
    std::vector<double> ustar;
    static const bool exact_images = std::getenv("MQM_PROBE_DOUBLE_IMAGES") == nullptr;
    long long at_q = 0;
    int used_primes = 0;
    if (drift) {  // the solver's primal drift: d* without the probe
      for (std::size_t t = 0; t < n; ++t) dstar[t] = (*drift)[pv[t]];
      log += " (d* from the solver's drift)";
    } else {
    std::vector<std::vector<exact::Rational>> Zx;
    std::vector<std::vector<exact::Rational>> Wx;  // (m2) Zx's rows' exact key values, when read back
    bool use_w = false;
    std::vector<double> Zd;
    std::vector<std::size_t> zpiv;
    std::size_t nz = 0;
    //  the exact bases read back so far in this process, by the canonical subspace modulo the prime (its
    // null space, free columns, kept rows and variables): a repeated probe on the same subspace (the next round, a
    // lower growth threshold that adds no direction) skips the multi-prime read-back (SU(3) L10: 33 primes, ~4.6 min)
    static std::mutex basis_lock;
    static std::map<std::uint64_t, std::pair<std::vector<std::vector<exact::Rational>>, int>> basis_cache;
    std::uint64_t sig = 1469598103934665603ull;
    const auto mixin = [&](std::uint64_t x) { sig = (sig ^ x) * 1099511628211ull; };
    for (const std::size_t j : pv) mixin(j);
    for (const auto& v : s.ns) {
      mixin(0xABCDEFull);
      for (const ulong x : v) mixin(x);
    }
    for (const std::size_t c : s.fc) mixin(c + 7);
    for (const auto& rq : s.rows) {
      mixin(0x123457ull);
      for (const slong r : rq) mixin(static_cast<std::uint64_t>(r));
    }
    // (m2) the probe's outcome is a function of its subspace and of the current block matrices: a probe that
    // found no direction is not repeated on the same subspace and the same matrices (SU(3) L11: the general probe met the
    // 2g >= 8 probe's 29-dimensional subspace again, 862 s; L10: 2g >= 11 and 10 repeated 2g >= 12). Key: the subspace's
    // signature and every probe block's residue images over the probe's variables (the block state modulo the prime).
    static std::mutex result_lock;
    static std::set<std::uint64_t> no_direction_seen;
    std::uint64_t rkey = sig;
    if (round == 0 && !drift) {
      const auto mixr = [&](std::uint64_t x) { rkey = (rkey ^ x) * 1099511628211ull; };
      for (const std::size_t b : pb) {
        const Blk& B = blocks[b];
        mixr(0x5EEDull + static_cast<std::uint64_t>(B.k));
        for (const std::size_t j : pv) {
          const ulong* A = B.p.data() + j * static_cast<std::size_t>(B.k * B.k);
          for (slong i = 0; i < B.k * B.k; ++i) mixr(A[i]);
        }
      }
      std::lock_guard<std::mutex> g(result_lock);
      if (no_direction_seen.count(rkey)) {
        finish("; the same subspace and matrices as an earlier probe: no direction");
        return {};
      }
    }
    bool exact_sub = false, known = false;
    {
      std::lock_guard<std::mutex> g(basis_lock);
      const auto it = basis_cache.find(sig);
      if (it != basis_cache.end()) {
        known = true;
        if (it->second.second > 0) Zx = it->second.first, used_primes = it->second.second, exact_sub = true;
      }
    }
    if (known) {
      log += exact_sub ? " (exact basis reused)" : " (no exact basis, known)";
    } else {
      exact_sub = exact_of(s, Zx, used_primes, &Wx);
      std::lock_guard<std::mutex> g(basis_lock);
      basis_cache[sig] = {exact_sub ? Zx : std::vector<std::vector<exact::Rational>>{}, exact_sub ? used_primes : -1};
    }
    if (exact_sub) {
      // (m2) with the key-space rows the basis stays as read back (W's rows are its key values; the exact
      // images and the rounding use it, not the pivots); otherwise its reduced echelon form over pv as before
      use_w = exact_images && !Wx.empty() && Wx.size() == Zx.size();
      if (!use_w) zpiv = rref_exact(Zx);  // the basis in reduced echelon form: d's coordinates at the pivots
      nz = Zx.size();
      Zd.assign(n * nz, 0.0);
      for (std::size_t a = 0; a < nz; ++a)
        for (std::size_t t = 0; t < n; ++t) Zd[t * nz + a] = fmpq_get_d(Zx[a][t].get());
      std::snprintf(line, sizeof line, " (exact over %d primes)", used_primes);
      log += line;
    } else if ([&] {
                 const auto tnb = Clock::now();
                 const bool ok = numerical_basis(s, Zd, true);
                 pt.numbasis += since(tnb);
                 return ok;
               }()) {
      in_frame = true;
      nz = nu;
      log += " (numerical basis)";
    } else {
      finish("; the subspace's basis did not read back");
      return {};
    }
    // the probe matrices over u (doubles: a proposal only); row scaling D_b and variable scaling s_k (powers of two)
    struct Entry {
      std::size_t k, q;
      slong ri, ci;
      double x;
    };
    std::vector<Entry> ents;
    if (exact_sub && exact_images) {
      // per basis vector a: its key values, then each probe block's current matrix exactly; the entries kept as
      // mantissa / binary exponent pairs (tall bases: entries past the double range), then the basis vector scaled by
      // 2^-e_a exactly, e_a its images' largest exponent, so the probe sees entries of order 1 
      auto ti0 = Clock::now();
      std::vector<std::vector<exact::Rational>> ys_own;
      if (!use_w) {  // the key values over the tall forms (a basis read back directly, or a cached one)
        ys_own.resize(nz);
        parallel_for(nz, threads, [&](std::size_t a) {
          std::vector<exact::Rational> dd(nv);
          for (std::size_t t = 0; t < n; ++t) dd[pv[t]] = Zx[a][t];
          ys_own[a] = key_values(Fo, dd);
        });
      }
      const std::vector<std::vector<exact::Rational>>& ys = use_w ? Wx : ys_own;
      pt.keyvals += lap(ti0);
      EI.assign(pb.size(), {});
      std::vector<std::vector<std::vector<slong>>> EX(pb.size());
      std::vector<std::vector<slong>> emax_q(pb.size(), std::vector<slong>(nz, LONG_MIN));
      for (std::size_t q = 0; q < pb.size(); ++q) {
        const std::size_t m = s.rows[q].size();
        EI[q].assign(nz, std::vector<double>(m * m, 0.0));
        EX[q].assign(nz, std::vector<slong>(m * m, 0));
      }
      // (m2) the exact images in integer arithmetic: y_a = Y_a / D_a (one denominator per basis vector),
      // the records' values v = vint / DS (one per block), the kept columns of P = Pint / dP: the kept rows' current
      // matrix is Pint^T M(Y_a)[sel, sel] Pint / (DS D_a dP^2), M by fmpz_addmul, the products by fmpz_mat_mul, every
      // (block, vector) pair a task; the same doubles (mantissa / binary exponent) as the fmpq path, which
      // MQM_PROBE_FMPQ_IMAGES=1 keeps
      static const bool fmpq_images = std::getenv("MQM_PROBE_FMPQ_IMAGES") != nullptr;
      if (fmpq_images) {
        parallel_for(pb.size(), threads, [&](std::size_t q) {
          Blk& B = blocks[pb[q]];
          const std::vector<slong>& rows = s.rows[q];
          const std::size_t m = rows.size();
          if (!m) return;
          for (std::size_t a = 0; a < nz; ++a) {
            const std::unique_ptr<QMat> E = exact_current(B, ys[a]);
            for (std::size_t ri = 0; ri < m; ++ri)
              for (std::size_t ci = 0; ci < m; ++ci) {
                const fmpq* x = fmpq_mat_entry(E->a, rows[ri], rows[ci]);
                if (fmpq_is_zero(x)) continue;
                slong en = 0, ed = 0;
                const double mn = fmpz_get_d_2exp(&en, fmpq_numref(x)), md = fmpz_get_d_2exp(&ed, fmpq_denref(x));
                EI[q][a][ri * m + ci] = mn / md;
                EX[q][a][ri * m + ci] = en - ed;
                emax_q[q][a] = std::max(emax_q[q][a], en - ed);
              }
          }
        });
      } else {
        const std::size_t K = Fo.off.size() - 1;
        std::vector<std::unique_ptr<ZVec>> Yint(nz);
        ZVec Dd(nz);
        parallel_for(nz, threads, [&](std::size_t a) {
          fmpz_one(&Dd.v[a]);
          for (std::size_t k = 0; k < K; ++k)
            if (!ys[a][k].is_zero()) fmpz_lcm(&Dd.v[a], &Dd.v[a], fmpq_denref(ys[a][k].get()));
          Yint[a] = std::make_unique<ZVec>(K);
          fmpz_t f;
          fmpz_init(f);
          for (std::size_t k = 0; k < K; ++k) {
            if (ys[a][k].is_zero()) continue;
            fmpz_divexact(f, &Dd.v[a], fmpq_denref(ys[a][k].get()));
            fmpz_mul(&Yint[a]->v[k], f, fmpq_numref(ys[a][k].get()));
          }
          fmpz_clear(f);
        });
        struct QB {
          std::unique_ptr<ZVec> vint;
          fmpz_t DS, dP;
          fmpz_mat_t Pk;
          bool hasP = false;
          std::vector<slong> posr;  // an original row's place in sel (-1: not current)
          QB() { fmpz_init(DS), fmpz_init(dP), fmpz_mat_init(Pk, 0, 0); }
          ~QB() { fmpz_clear(DS), fmpz_clear(dP), fmpz_mat_clear(Pk); }
          QB(const QB&) = delete;
          QB& operator=(const QB&) = delete;
        };
        std::vector<std::unique_ptr<QB>> qbs(pb.size());
        parallel_for(pb.size(), threads, [&](std::size_t q) {
          const Blk& B = blocks[pb[q]];
          const std::vector<slong>& rows = s.rows[q];
          if (rows.empty()) return;
          auto qb = std::make_unique<QB>();
          fmpz_one(qb->DS);
          for (const fmpq& x : B.v.v) fmpz_lcm(qb->DS, qb->DS, fmpq_denref(&x));
          qb->vint = std::make_unique<ZVec>(B.v.v.size());
          for (std::size_t i = 0; i < B.v.v.size(); ++i) {
            fmpz_divexact(&qb->vint->v[i], qb->DS, fmpq_denref(&B.v.v[i]));
            fmpz_mul(&qb->vint->v[i], &qb->vint->v[i], fmpq_numref(&B.v.v[i]));
          }
          qb->posr.assign(static_cast<std::size_t>(B.n0), -1);
          for (std::size_t a = 0; a < B.sel.size(); ++a) qb->posr[static_cast<std::size_t>(B.sel[a])] = static_cast<slong>(a);
          fmpz_one(qb->dP);
          if (B.P) {
            qb->hasP = true;
            const slong S = static_cast<slong>(B.sel.size()), m = static_cast<slong>(rows.size());
            for (slong a = 0; a < S; ++a)
              for (slong c = 0; c < m; ++c) fmpz_lcm(qb->dP, qb->dP, fmpq_denref(fmpq_mat_entry(B.P->a, a, rows[static_cast<std::size_t>(c)])));
            fmpz_mat_clear(qb->Pk);
            fmpz_mat_init(qb->Pk, S, m);
            fmpz_t f;
            fmpz_init(f);
            for (slong a = 0; a < S; ++a)
              for (slong c = 0; c < m; ++c) {
                const fmpq* x = fmpq_mat_entry(B.P->a, a, rows[static_cast<std::size_t>(c)]);
                fmpz_divexact(f, qb->dP, fmpq_denref(x));
                fmpz_mul(fmpz_mat_entry(qb->Pk, a, c), f, fmpq_numref(x));
              }
            fmpz_clear(f);
          }
          qbs[q] = std::move(qb);
        });
        std::vector<std::pair<std::size_t, std::size_t>> tasks;  // (q, a), largest blocks first
        {
          std::vector<std::size_t> qo;
          for (std::size_t q = 0; q < pb.size(); ++q)
            if (!s.rows[q].empty()) qo.push_back(q);
          std::sort(qo.begin(), qo.end(), [&](std::size_t x, std::size_t y) {
            return blocks[pb[x]].key.size() + blocks[pb[x]].sel.size() * blocks[pb[x]].sel.size() * s.rows[x].size() >
                   blocks[pb[y]].key.size() + blocks[pb[y]].sel.size() * blocks[pb[y]].sel.size() * s.rows[y].size();
          });
          for (const std::size_t q : qo)
            for (std::size_t a = 0; a < nz; ++a) tasks.emplace_back(q, a);
        }
        parallel_for(tasks.size(), threads, [&](std::size_t ti) {
          const auto [q, a] = tasks[ti];
          const Blk& B = blocks[pb[q]];
          const QB& qb = *qbs[q];
          const std::vector<slong>& rows = s.rows[q];
          const slong m = static_cast<slong>(rows.size()), S = static_cast<slong>(B.sel.size());
          fmpz_mat_t Mx, T, C;
          fmpz_mat_init(Mx, S, S);
          for (std::size_t i = 0; i < B.key.size(); ++i) {
            const fmpz* Yk = &Yint[a]->v[static_cast<std::size_t>(B.key[i])];
            if (fmpz_is_zero(Yk)) continue;
            const slong r1 = qb.posr[static_cast<std::size_t>(B.lo[i])], r2 = qb.posr[static_cast<std::size_t>(B.hi[i])];
            if (r1 < 0 || r2 < 0) continue;
            fmpz_addmul(fmpz_mat_entry(Mx, r1, r2), &qb.vint->v[i], Yk);
            if (r1 != r2) fmpz_addmul(fmpz_mat_entry(Mx, r2, r1), &qb.vint->v[i], Yk);
          }
          fmpz_t den;
          fmpz_init(den);
          fmpz_mul(den, qb.DS, &Dd.v[a]);
          const fmpz_mat_struct* Cp = Mx;
          if (qb.hasP) {
            fmpz_mat_init(T, S, m);
            fmpz_mat_mul(T, Mx, qb.Pk);  // M P (S x m)
            fmpz_mat_t Pt;
            fmpz_mat_init(Pt, m, S);
            fmpz_mat_transpose(Pt, qb.Pk);
            fmpz_mat_init(C, m, m);
            fmpz_mat_mul(C, Pt, T);  // P^T M P (m x m)
            fmpz_mat_clear(Pt);
            fmpz_mul(den, den, qb.dP);
            fmpz_mul(den, den, qb.dP);
            Cp = C;
          }
          slong ed = 0;
          const double md = fmpz_get_d_2exp(&ed, den);
          for (slong ri = 0; ri < m; ++ri)
            for (slong ci = 0; ci < m; ++ci) {
              const fmpz* x = qb.hasP ? fmpz_mat_entry(Cp, ri, ci) : fmpz_mat_entry(Cp, rows[static_cast<std::size_t>(ri)], rows[static_cast<std::size_t>(ci)]);
              if (fmpz_is_zero(x)) continue;
              slong en = 0;
              const double mn = fmpz_get_d_2exp(&en, x);
              const std::size_t e = static_cast<std::size_t>(ri * m + ci);
              EI[q][a][e] = mn / md;
              EX[q][a][e] = en - ed;
              emax_q[q][a] = std::max(emax_q[q][a], en - ed);
            }
          if (qb.hasP) fmpz_mat_clear(T), fmpz_mat_clear(C);
          fmpz_mat_clear(Mx);
          fmpz_clear(den);
        });
      }
      std::vector<slong> ea(nz, 0);
      for (std::size_t a = 0; a < nz; ++a) {
        slong mx = LONG_MIN;
        for (std::size_t q = 0; q < pb.size(); ++q) mx = std::max(mx, emax_q[q][a]);
        ea[a] = mx == LONG_MIN ? 0 : mx;
      }
      {  // diagnosis: the largest spread of binary exponents within one basis vector's images, and the vectors without any
        slong spread = 0;
        std::size_t empty = 0;
        for (std::size_t a = 0; a < nz; ++a) {
          slong mn = LONG_MAX;
          for (std::size_t q = 0; q < pb.size(); ++q)
            for (std::size_t e = 0; e < EX[q][a].size(); ++e)
              if (EI[q][a][e] != 0.0) mn = std::min(mn, EX[q][a][e]);
          if (mn == LONG_MAX) ++empty;
          else spread = std::max(spread, ea[a] - mn);
        }
        std::snprintf(line, sizeof line, " (images: exponent spread %ld bits, %zu of %zu vectors empty)", static_cast<long>(spread), empty, nz);
        log += line;
      }
      for (std::size_t q = 0; q < pb.size(); ++q) {
        const std::size_t m = s.rows[q].size();
        for (std::size_t a = 0; a < nz; ++a) {
          for (std::size_t e = 0; e < m * m; ++e)
            if (EI[q][a][e] != 0.0) EI[q][a][e] = std::ldexp(EI[q][a][e], static_cast<int>(EX[q][a][e] - ea[a]));
          for (std::size_t ri = 0; ri < m; ++ri)
            for (std::size_t ci = ri; ci < m; ++ci)
              if (EI[q][a][ri * m + ci] != 0.0) ents.push_back({a, q, static_cast<slong>(ri), static_cast<slong>(ci), EI[q][a][ri * m + ci]});
        }
      }
      for (std::size_t a = 0; a < nz; ++a) {  // Z_a <- 2^-e_a Z_a (exact), and its doubles without overflow
        if (use_w)  // (m2) its key values alike
          for (exact::Rational& w : Wx[a]) {
            if (w.is_zero()) continue;
            if (ea[a] > 0) fmpq_div_2exp(w.get(), w.get(), static_cast<ulong>(ea[a]));
            else if (ea[a] < 0) fmpq_mul_2exp(w.get(), w.get(), static_cast<ulong>(-ea[a]));
          }
        for (std::size_t t = 0; t < n; ++t) {
          if (Zx[a][t].is_zero()) {
            Zd[t * nz + a] = 0.0;
            continue;
          }
          if (ea[a] > 0) fmpq_div_2exp(Zx[a][t].get(), Zx[a][t].get(), static_cast<ulong>(ea[a]));
          else if (ea[a] < 0) fmpq_mul_2exp(Zx[a][t].get(), Zx[a][t].get(), static_cast<ulong>(-ea[a]));
          slong en = 0, ed = 0;
          const double mn = fmpz_get_d_2exp(&en, fmpq_numref(Zx[a][t].get())), md = fmpz_get_d_2exp(&ed, fmpq_denref(Zx[a][t].get()));
          Zd[t * nz + a] = std::ldexp(mn / md, static_cast<int>(en - ed));
        }
      }
      log += " (exact images)";
      pt.images += lap(ti0);
    }
    for (std::size_t q = 0; q < pb.size() && EI.empty(); ++q) {
      Blk& B = blocks[pb[q]];
      const std::vector<slong>& rows = s.rows[q];
      for (std::size_t ri = 0; ri < rows.size(); ++ri)
        for (std::size_t ci = ri; ci < rows.size(); ++ci)
          for (std::size_t a = 0; a < nz; ++a) {
            double x = 0;
            for (std::size_t t = 0; t < n; ++t) {
              const double z = Zd[t * nz + a];
              if (z == 0.0) continue;
              if (in_frame) {
                const std::size_t Ec = static_cast<std::size_t>(B.k) * static_cast<std::size_t>(B.k + 1) / 2;
                x += z * frame->F[q][(t + 1) * Ec + etri(B.k, rows[ri], rows[ci])].hi;
              } else {
                x += z * B.dimg(pv[t])[rows[ri] * B.k + rows[ci]];
              }
            }
            if (x != 0.0) ents.push_back({a, q, static_cast<slong>(ri), static_cast<slong>(ci), x});
          }
    }
    std::map<std::pair<std::size_t, slong>, double> mag;
    for (const Entry& e : ents)
      if (e.ri == e.ci) mag[{e.q, e.ri}] += std::fabs(e.x);
    std::map<std::pair<std::size_t, slong>, int> dexp;
    for (const auto& [br, mg] : mag) dexp[br] = static_cast<int>(std::lround(-std::log2(mg) / 2.0));
    std::vector<double> n2(nz, 0.0);
    for (Entry& e : ents) {
      e.x = std::ldexp(e.x, dexp[{e.q, e.ri}] + dexp[{e.q, e.ci}]);
      n2[e.k] += (e.ri == e.ci ? 1.0 : 2.0) * e.x * e.x;
    }
    std::vector<int> sexp(nz, 0);
    for (std::size_t a = 0; a < nz; ++a)
      if (n2[a] > 0) sexp[a] = static_cast<int>(std::lround(-0.5 * std::log2(n2[a])));
    std::vector<double> tr(nz, 0.0);
    for (Entry& e : ents) {
      e.x = std::ldexp(e.x, sexp[e.k]);
      if (e.ri == e.ci) tr[e.k] += e.x;
    }
    //  the basis vectors with an entry in the probe (a vector without any would make the Schur complement
    // singular: SDPA fails at iteration 0); the others stay out of the probe SDP (u = 0 there)
    std::vector<int> livev(nz, -1);
    std::size_t nl = 0;
    {
      std::vector<char> has(nz, 0);
      for (const Entry& e : ents) has[e.k] = 1;
      for (std::size_t a = 0; a < nz; ++a)
        if (has[a]) livev[a] = static_cast<int>(nl++);
    }
    if (nl == 0) {
      finish("; no basis vector with an entry");
      return {};
    }
    std::vector<std::size_t> slot(pb.size(), 0);  // the probe block of each q (1-based; 0: no row left)
    std::size_t nb = 0;
    for (std::size_t q = 0; q < pb.size(); ++q)
      if (!s.rows[q].empty()) slot[q] = ++nb;
    {
      std::ofstream o(dir + "/probe.dat-s");
      o << "\"mqm recession probe\"\n" << nl << '\n' << nb + 1 << '\n';
      for (std::size_t q = 0; q < pb.size(); ++q)
        if (!s.rows[q].empty()) o << s.rows[q].size() << ' ';
      o << "1\n";
      char buf[64];
      for (std::size_t a = 0, w = 0; a < nz; ++a) {
        if (livev[a] < 0) continue;
        std::snprintf(buf, sizeof buf, "%.17e", -tr[a]);  // minimize -sum tr_k u_k
        if (w++) o << ' ';
        o << buf;
      }
      o << '\n';
      for (const Entry& e : ents) {
        std::snprintf(buf, sizeof buf, "%.17e", e.x);
        o << livev[e.k] + 1 << ' ' << slot[e.q] << ' ' << e.ri + 1 << ' ' << e.ci + 1 << ' ' << buf << '\n';
      }
      for (std::size_t a = 0; a < nz; ++a)  // the normalization 1 - sum_k tr_k u_k >= 0
        if (tr[a] != 0.0 && livev[a] >= 0) {
          std::snprintf(buf, sizeof buf, "%.17e", -tr[a]);
          o << livev[a] + 1 << ' ' << nb + 1 << " 1 1 " << buf << '\n';
        }
      o << "0 " << nb + 1 << " 1 1 -1\n";
      write_param(dir + "/probe_param.sdpa", 200, 1e-15, 1e2);
    }
    auto ts0 = Clock::now();
    // (m2) the optimum is 0 (no direction) or 1: a first solve at epsilonStar 1e-7 decides; only a direction
    // (or a solve that did not end pdOPT below 1/2) is solved again at 1e-15, the accuracy the rounding needs
    // (MQM_PROBE_ONE_SOLVE=1: the 1e-15 solve only, as before)
    // (measured, SU(3) L10: the 1e-7 solve of the ill-conditioned general probe ended pdOPT at 0.18, and the 2g >= 8
    // probe needed both solves: off by default, MQM_PROBE_TWO_STAGE=1 turns it on)
    static const bool one_solve = std::getenv("MQM_PROBE_TWO_STAGE") == nullptr;
    std::string text, phase;
    double value = 0;
    for (const double eps : {1e-7, 1e-15}) {
      if (one_solve && eps > 1e-10) continue;
      write_param(dir + "/probe_param.sdpa", 200, eps, 1e2);
      run_process({binary, "-ds", dir + "/probe.dat-s", "-o", dir + "/probe.out", "-p", dir + "/probe_param.sdpa"}, dir + "/probe_stdout.txt", threads);
      text = read_text(dir + "/probe_stdout.txt") + '\n' + read_text(dir + "/probe.out");
      phase = last_match(text, R"(phase\.value\s*=\s*([A-Za-z_]+))");
      value = -std::strtod(last_match(text, R"(objValPrimal\s*=\s*([+-]?[0-9.eE+-]+))").c_str(), nullptr);
      if (eps > 1e-10 && phase == "pdOPT" && value < 1e-3) break;  // no direction, decided
    }
    pt.sdpa += lap(ts0);
    std::vector<double> u(nz, 0.0);
    {
      const std::vector<double> ul = x_vector(text, nl);
      for (std::size_t a = 0; a < nz; ++a)
        if (livev[a] >= 0 && static_cast<std::size_t>(livev[a]) < ul.size()) u[a] = ul[static_cast<std::size_t>(livev[a])];
    }
    const std::vector<double> uraw = u;  //  the scaled coordinates, for the rounding
    for (std::size_t a = 0; a < nz; ++a) u[a] = std::ldexp(u[a], sexp[a]);
    ustar = u;
    std::snprintf(line, sizeof line, ", %zu blocks, %s value %.6e", nb, phase.c_str(), value);
    log += line;
    if (!(value > 0.5)) {
      if (round == 0 && !drift) {
        std::lock_guard<std::mutex> g(result_lock);
        no_direction_seen.insert(rkey);
      }
      finish("; no direction");
      return {};
    }
    for (std::size_t t = 0; t < n; ++t)
      for (std::size_t a = 0; a < nz; ++a) dstar[t] += Zd[t * nz + a] * u[a];
    if (in_frame) {  // dstar holds d' (the frame's coordinates): d = 2^sexp (T d')
      dprime = dstar;
      for (std::size_t a = 0; a < n; ++a) {
        DD v{0, 0};
        for (std::size_t jp = a; jp < n; ++jp) v = dd_add(v, dd_mul(frame->T[a * n + jp], DD{dprime[jp], 0}));
        dstar[a] = std::ldexp(v.hi, frame->sexp[a]);
      }
    }
    if (exact_sub && !EI.empty() && round_and_accept(uraw, Zx, at_q, &sexp, use_w ? &Wx : nullptr)) {  //  scaled rounding first
      std::snprintf(line, sizeof line, "; direction at denominators <= %lld (scaled)", at_q);
      { const std::string what_s = line; finish(what_s.c_str()); }
      return d;
    }
    {
      std::vector<double> x;
      for (const std::size_t p : zpiv) x.push_back(dstar[p]);
      if (exact_sub && EI.empty() && round_and_accept(x, Zx, at_q)) {
        std::snprintf(line, sizeof line, "; direction at denominators <= %lld", at_q);
        { const std::string what_s = line; finish(what_s.c_str()); }
        return d;
      }
    }
    }  // (the probe)
    // B(d*) from the frame when it is used (in the free variables' coordinates d* can be a large cancelling combination)
    auto tf0 = Clock::now();
    struct AddFace {
      double& acc;
      Clock::time_point& t;
      ~AddFace() { acc += since(t); }
    } add_face{pt.face, tf0};
    const bool use_frame = in_frame || drift;
    if (use_frame && dprime.empty()) {  // d' from d*: T d' = d* scaled (back substitution)
      Frame& fr = get_frame();
      std::vector<DD> dp(n);
      dprime.assign(n, 0.0);
      for (std::size_t a = n; a-- > 0;) {
        DD v{std::ldexp(dstar[a], -fr.sexp[a]), 0};
        for (std::size_t jp = a + 1; jp < n; ++jp) v = dd_add(v, dd_neg(dd_mul(fr.T[a * n + jp], dp[jp])));
        dp[a] = dd_div(v, fr.T[a * n + a]);
        dprime[a] = dp[a].hi;
      }
    }
    // the face of d*: the scaled blocks S_b = D_b B_b(d*) D_b on the kept rows; zero-diagonal rows; the rest's kernels
    std::size_t zero_rows = 0, kernel_vectors = 0, unrational = 0;
    std::vector<std::vector<double>> S(pb.size()), raw(pb.size());
    std::vector<std::vector<int>> sc(pb.size());
    double top = 0;
    for (std::size_t q = 0; q < pb.size(); ++q) {
      Blk& B = blocks[pb[q]];
      const std::vector<slong>& rows = s.rows[q];
      const std::size_t m = rows.size();
      S[q].assign(m * m, 0.0);
      sc[q].assign(m, 0);
      raw[q].assign(m, 0.0);
      for (std::size_t a = 0; a < m; ++a)
        for (std::size_t c = 0; c < m; ++c) {
          double x = 0;
          if (!EI.empty() && !use_frame) {  // B(d*) = sum_a u_a (exact image a)
            for (std::size_t z = 0; z < ustar.size(); ++z) x += ustar[z] * EI[q][z][a * m + c];
            S[q][a * m + c] = x;
            continue;
          }
          for (std::size_t t = 0; t < n; ++t)
            if (use_frame) {
              const std::size_t Ec = static_cast<std::size_t>(B.k) * static_cast<std::size_t>(B.k + 1) / 2;
              const slong ra = std::min(rows[a], rows[c]), rc = std::max(rows[a], rows[c]);
              if (dprime[t] != 0.0) x += dprime[t] * frame->F[q][(t + 1) * Ec + etri(B.k, ra, rc)].hi;
            } else if (dstar[t] != 0.0) {
              x += dstar[t] * B.dimg(pv[t])[rows[a] * B.k + rows[c]];
            }
          S[q][a * m + c] = use_frame ? std::ldexp(x, -frame->dexp[q][static_cast<std::size_t>(rows[a])] - frame->dexp[q][static_cast<std::size_t>(rows[c])]) : x;
        }
      for (std::size_t a = 0; a < m; ++a) {
        raw[q][a] = S[q][a * m + a], top = std::max(top, raw[q][a]);
        const double dg = std::fabs(raw[q][a]);
        sc[q][a] = dg > 0 ? static_cast<int>(std::lround(-std::log2(dg) / 2.0)) : 0;
      }
      for (std::size_t a = 0; a < m; ++a)
        for (std::size_t c = 0; c < m; ++c) S[q][a * m + c] = std::ldexp(S[q][a * m + c], sc[q][a] + sc[q][c]);
    }
    // the zero rows: a drift grows at several rates along nested faces, so no fixed ratio separates the face's rows --
    // cuts from coarse to fine (1e-2 .. 1e-12 of the largest diagonal): the leading direction first; the first exact
    // direction is taken (the conditions of the finest cut stay for a re-probe)
    const std::set<std::pair<std::size_t, slong>> base_zero = face_zero;
    const std::vector<FaceKernel> base_ker = face_ker;
    for (const double zero_cut : {1e-2, 1e-4, 1e-6, 1e-9, 1e-12}) {
    face_zero = base_zero, face_ker = base_ker;
    zero_rows = kernel_vectors = unrational = 0;
    std::snprintf(line, sizeof line, "; cut %.0e", zero_cut);
    log += line;
    for (std::size_t q = 0; q < pb.size(); ++q) {
      const std::vector<slong>& rows = s.rows[q];
      const std::size_t m = rows.size();
      std::vector<std::size_t> livec;
      for (std::size_t a = 0; a < m; ++a) {
        if (raw[q][a] > zero_cut * top) livec.push_back(a);
        else face_zero.insert({q, rows[a]}), ++zero_rows;
      }
      if (livec.size() < 2) continue;
      const int mm = static_cast<int>(livec.size());
      std::vector<double> A(static_cast<std::size_t>(mm) * mm), w, V;
      for (int a = 0; a < mm; ++a)
        for (int c = 0; c < mm; ++c) A[static_cast<std::size_t>(a) * mm + c] = S[q][livec[static_cast<std::size_t>(a)] * m + livec[static_cast<std::size_t>(c)]];
      jacobi_eigen(A, mm, w, V);
      double wmax = 0;
      for (const double x : w) wmax = std::max(wmax, std::fabs(x));
      std::vector<std::vector<double>> ker;  // kernel vectors of B (D v), over livec
      for (int c = 0; c < mm; ++c) {
        if (std::fabs(w[static_cast<std::size_t>(c)]) > 1e-9 * wmax) continue;
        std::vector<double> v(static_cast<std::size_t>(mm));
        for (int a = 0; a < mm; ++a) v[static_cast<std::size_t>(a)] = std::ldexp(V[static_cast<std::size_t>(a) * mm + c], sc[q][livec[static_cast<std::size_t>(a)]]);
        ker.push_back(std::move(v));
      }
      if (ker.empty()) continue;
      // reduced echelon form (partial pivoting), then each entry rationalized (|error| <= 1e-9)
      const std::size_t kk = ker.size();
      std::vector<char> usedc(static_cast<std::size_t>(mm), 0);
      bool ok = true;
      for (std::size_t i = 0; i < kk && ok; ++i) {
        int pc = -1;
        double pbest = 0;
        for (int c = 0; c < mm; ++c)
          if (!usedc[static_cast<std::size_t>(c)] && std::fabs(ker[i][static_cast<std::size_t>(c)]) > pbest) pbest = std::fabs(ker[i][static_cast<std::size_t>(c)]), pc = c;
        if (pc < 0 || pbest < 1e-12) {
          ok = false;
          break;
        }
        usedc[static_cast<std::size_t>(pc)] = 1;
        const double piv = ker[i][static_cast<std::size_t>(pc)];
        for (double& x : ker[i]) x /= piv;
        for (std::size_t i2 = 0; i2 < kk; ++i2) {
          if (i2 == i) continue;
          const double f = ker[i2][static_cast<std::size_t>(pc)];
          for (int c = 0; c < mm; ++c) ker[i2][static_cast<std::size_t>(c)] -= f * ker[i][static_cast<std::size_t>(c)];
        }
      }
      if (!ok) {
        ++unrational;
        continue;
      }
      std::vector<slong> krows;
      for (const std::size_t a : livec) krows.push_back(rows[a]);
      for (const std::vector<double>& v : ker) {
        FaceKernel fk{q, krows, std::vector<exact::Rational>(static_cast<std::size_t>(mm))};
        bool good = true;
        for (int c = 0; c < mm && good; ++c) {
          const double x = v[static_cast<std::size_t>(c)];
          if (std::fabs(x) < 1e-11) continue;
          // denominators <= 1000 within 1e-11 (rationals of denominators <= 10^5 lie 1e-10 apart: every number would pass)
          const auto [pn, qd] = best_rational(x, 1000);
          good = std::fabs(x - static_cast<double>(pn) / static_cast<double>(qd)) <= 1e-11 * std::max(1.0, std::fabs(x));
          fk.v[static_cast<std::size_t>(c)] = exact::Rational(pn, qd);
        }
        if (!good) {
          ++unrational;
          continue;
        }
        ++kernel_vectors;
        face_ker.push_back(std::move(fk));
      }
    }
    // the face's exact basis (the conditions with the face's), d*'s coordinates there
    const Sub sf = conditions(img0.data(), mp, Fo.modp);
    std::snprintf(line, sizeof line, "; face: %zu zero rows, %zu kernel vectors (%zu not rational), %zu coordinates", zero_rows,
                  kernel_vectors, unrational, sf.ns.size());
    log += line;
    if (sf.ns.empty()) continue;
    std::vector<std::vector<exact::Rational>> Zf;
    if (exact_of(sf, Zf, used_primes)) {
      std::vector<double> x;
      for (const std::size_t p : rref_exact(Zf)) x.push_back(dstar[p]);
      if (round_and_accept(x, Zf, at_q)) {
        std::snprintf(line, sizeof line, "; direction at denominators <= %lld (face exact over %d primes)", at_q, used_primes);
        { const std::string what_s = line; finish(what_s.c_str()); }
        return d;
      }
    } else {
      log += "; the face's basis did not read back";
    }
    }  // (the cuts)
    if (drift) break;  // one face from a drift
  }
  finish("; rounding failed");
  return {};
}

}  // namespace

Output run(const Input& in) {
  Output out;
  const auto t0 = Clock::now();
  const auto note = [&](const std::string& s) {
    if (in.progress) in.progress(s);
  };
  const int threads = std::max(1, in.threads);
  const std::string wp = "solve: the prepare payload", we = "solve: the elimination payload";
  const ModP mp;
  // ---- the problem: keys, unit, blocks, objective
  std::int64_t K = -1, unit = -1;
  for (const auto& f : table(plan::get_section(in.prepare_payload, "sdp", wp))) {
    if (f.size() < 3) continue;
    if (f[0] == "variables") K = std::stoll(f[2]);
    if (f[0] == "unit_key") unit = std::stoll(f[2]);
  }
  if (K < 0 || unit < 0) throw std::runtime_error(wp + ": no variables or unit key");
  std::vector<Blk> blocks;
  // a complex (Hermitian) block H = A + i B (A symmetric, B antisymmetric) enters as its real form, two lanes:
  // H >= 0 iff [[A, -B], [B, A]] >= 0 (docs/DESIGN.md §6 Gram: "Complex Hermitian blocks carry two lanes")
  std::vector<slong> lane;  // per block: 0 (real), else its complex size n (rows n..2n-1 the second lane)
  for (const auto& f : table(plan::get_section(in.prepare_payload, "blocks", wp))) {
    if (f.size() < 7) throw std::runtime_error(wp + ": a malformed block line");
    const slong n = std::stoll(f[5]);
    blocks.emplace_back();
    lane.push_back(f[4] == "1" ? 0 : n);
    blocks.back().n0 = f[4] == "1" ? n : 2 * n;
    blocks.back().label = f[1] + ' ' + f[2] + ' ' + f[3] + (f[4] == "1" ? std::string() : std::string(" (two lanes)"));
  }
  // ---- the solved map: every key an affine form of the variables (the unit key the constant 1)
  Forms Fo;
  {
    std::vector<std::int64_t> free_keys;
    for (const auto& f : table(plan::get_section(in.elimination_payload, "free", we))) free_keys.push_back(std::stoll(f[0]));
    const std::string text = plan::get_section(in.elimination_payload, "solved", we);
    const std::vector<std::string_view> lines = data_lines(text);
    // parsed in parallel chunks: (pivot, free key, value)
    const std::size_t chunks = static_cast<std::size_t>(threads) * 4;
    // a coefficient over Q(i) (rows over Q(i)) splits into its real part, the pivot's form, and its imaginary part,
    // collected in imparts: every key is a real variable, so sum_f Im(c_pf) x_f = 0 for each pivot p
    std::vector<std::vector<std::tuple<std::int64_t, std::int64_t, exact::Rational>>> parts(chunks), imparts(chunks);
    parallel_for(chunks, threads, [&](std::size_t c) {
      const std::size_t a = lines.size() * c / chunks, b = lines.size() * (c + 1) / chunks;
      std::string_view f[4];
      for (std::size_t i = a; i < b; ++i) {
        if (fields_of(lines[i], f, 4) < 3) throw std::runtime_error(we + ": a malformed solved line");
        const std::string v(f[2]);
        if (v.find('i') == std::string::npos) {
          parts[c].emplace_back(to_int(f[0]), to_int(f[1]), exact::Rational::parse(v));
          continue;
        }
        const exact::QI z = exact::QI::parse(v);
        if (!z.re().is_zero()) parts[c].emplace_back(to_int(f[0]), to_int(f[1]), z.re());
        if (!z.im().is_zero()) imparts[c].emplace_back(to_int(f[0]), to_int(f[1]), z.im());
      }
    });
    // per key: (free key, coefficient); free keys are themselves
    std::vector<std::vector<std::pair<std::int64_t, exact::Rational>>> rows(static_cast<std::size_t>(K));
    for (const std::int64_t k : free_keys) rows[static_cast<std::size_t>(k)].emplace_back(k, exact::Rational(1));
    for (auto& part : parts)
      for (auto& [p, f, v] : part) rows[static_cast<std::size_t>(p)].emplace_back(f, std::move(v));
    parts.clear();
    // the imaginary parts' relations among the free keys, solved exactly (RREF over Q): each relation's pivot free key
    // becomes minus the sum of its row's other entries times their free keys, substituted into every key's form and
    // dropped from the free keys (as the elimination's pivots were)
    {
      std::map<std::int64_t, std::vector<std::pair<std::int64_t, exact::Rational>>> imrow;  // pivot -> (free key, Im c)
      for (auto& part : imparts)
        for (auto& [p, fk, v] : part) imrow[p].emplace_back(fk, std::move(v));
      imparts.clear();
      if (!imrow.empty()) {
        std::map<std::int64_t, slong> col;
        for (const auto& [p, r] : imrow)
          for (const auto& x : r) col.emplace(x.first, 0);
        std::vector<std::int64_t> col_key;
        for (auto& [fk, c] : col) c = static_cast<slong>(col_key.size()), col_key.push_back(fk);
        fmpq_mat_t A;
        fmpq_mat_init(A, static_cast<slong>(imrow.size()), static_cast<slong>(col_key.size()));
        slong r = 0;
        for (const auto& [p, row] : imrow) {
          for (const auto& [fk, v] : row) fmpq_set(fmpq_mat_entry(A, r, col.at(fk)), v.get());
          ++r;
        }
        const slong rank = fmpq_mat_rref(A, A);
        std::map<std::int64_t, std::vector<std::pair<std::int64_t, exact::Rational>>> subst;
        for (slong i = 0; i < rank; ++i) {
          slong pc = -1;
          for (slong j = 0; j < fmpq_mat_ncols(A) && pc < 0; ++j)
            if (!fmpq_is_zero(fmpq_mat_entry(A, i, j))) pc = j;
          if (pc < 0) continue;
          auto& s = subst[col_key[static_cast<std::size_t>(pc)]];
          for (slong j = pc + 1; j < fmpq_mat_ncols(A); ++j) {
            if (fmpq_is_zero(fmpq_mat_entry(A, i, j))) continue;
            exact::Rational x;
            fmpq_neg(x.get(), fmpq_mat_entry(A, i, j));
            s.emplace_back(col_key[static_cast<std::size_t>(j)], std::move(x));
          }
        }
        fmpq_mat_clear(A);
        for (auto& row : rows) {
          bool touched = false;
          for (const auto& x : row) touched = touched || subst.count(x.first) > 0;
          if (!touched) continue;
          std::map<std::int64_t, exact::Rational> acc;
          for (auto& [j, c] : row) {
            const auto it = subst.find(j);
            if (it == subst.end()) {
              acc[j] += c;
              continue;
            }
            for (const auto& [l, cl] : it->second) acc[l] += c * cl;
          }
          row.clear();
          for (auto& [j, c] : acc)
            if (!c.is_zero()) row.emplace_back(j, std::move(c));
        }
        free_keys.erase(std::remove_if(free_keys.begin(), free_keys.end(), [&](std::int64_t k) { return subst.count(k) > 0; }),
                        free_keys.end());
        note("solved map over Q(i): " + std::to_string(imrow.size()) + " pivots with imaginary parts, " +
             std::to_string(rank) + " real relations among the free keys, " + std::to_string(free_keys.size()) + " free keys left");
      }
    }
    // <1> = 1: a free unit key is the constant; a pivot unit key x_u = sum_j N_uj f_j = 1 fixes f_j0 =
    // (1 - sum_{j != j0} N_uj f_j) / N_uj0, substituted into every key that uses it
    std::int64_t j0 = unit;
    {
      auto& ru = rows[static_cast<std::size_t>(unit)];
      if (ru.empty()) throw std::runtime_error("solve: the rows solve <1> to zero (inconsistent)");
      const bool unit_free = ru.size() == 1 && ru[0].first == unit && fmpq_is_one(ru[0].second.get());
      if (!unit_free) {
        const std::vector<std::pair<std::int64_t, exact::Rational>> nu = ru;
        j0 = nu.front().first;
        const exact::Rational c0 = nu.front().second;
        for (auto& row : rows) {
          auto it = std::find_if(row.begin(), row.end(), [&](const auto& x) { return x.first == j0; });
          if (it == row.end()) continue;
          const exact::Rational w = it->second / c0;
          row.erase(it);
          std::map<std::int64_t, exact::Rational> acc;
          for (auto& [j, c] : row) acc[j] = std::move(c);
          acc[-1] += w;  // the constant
          for (const auto& [j, cj] : nu)
            if (j != j0) acc[j] -= w * cj;
          row.clear();
          for (auto& [j, c] : acc)
            if (!c.is_zero()) row.emplace_back(j, std::move(c));
        }
      }
    }
    // variables: the free keys but j0 (ascending) -> 1..q; the constant -> 0
    std::map<std::int64_t, std::int32_t> var_of;
    var_of[-1] = 0, var_of[j0] = 0;
    for (const std::int64_t k : free_keys)
      if (k != j0) var_of[k] = static_cast<std::int32_t>(var_of.size() - 1);
    Fo.q = static_cast<std::int64_t>(var_of.size()) - 2;
    Fo.key_of_var.assign(static_cast<std::size_t>(Fo.q) + 1, -1);
    for (const auto& [k, j] : var_of)
      if (j > 0) Fo.key_of_var[static_cast<std::size_t>(j)] = k;
    Fo.off.assign(static_cast<std::size_t>(K) + 1, 0);
    for (std::size_t k = 0; k < rows.size(); ++k) {
      Fo.off[k] = Fo.var.size();
      for (auto& [j, c] : rows[k]) {
        Fo.var.push_back(var_of.at(j));
        Fo.coef.push_back(std::move(c));
      }
    }
    Fo.off[rows.size()] = Fo.var.size();
    Fo.modp.resize(Fo.coef.size());
    parallel_for(Fo.coef.size() / 4096 + 1, threads, [&](std::size_t c) {
      for (std::size_t t = c * 4096; t < std::min(Fo.coef.size(), (c + 1) * 4096); ++t) Fo.modp[t] = mp.of(Fo.coef[t].get());
    });
  }
  const std::size_t nv = static_cast<std::size_t>(Fo.q) + 1;  // images per block: the constant and q variables
  // ---- the records, phases applied: a block flagged real may still have entries that are i times real ones, off the
  // diagonal only (measured SU(3) L6-L9: the rows of its units' adapted bases carry relative phases i). It is Hermitian
  // with rows in two phase classes, and the unitary D = diag(d_a), d_a in {1, i}, makes it real (D G D^dagger >= 0 iff
  // G >= 0): per block a real entry joins its rows' classes, an imaginary one separates them (a 2-colouring; a conflict,
  // an imaginary diagonal or an entry with both parts is an error); G'(a, b) = d_a conj(d_b) G(a, b).
  {
    const std::string text = plan::get_section(in.prepare_payload, "entries", wp);
    const std::vector<std::string_view> lines = data_lines(text);
    struct Raw {
      std::int32_t b, r, c, key;
      exact::Rational re, im;
    };
    const std::size_t chunks = static_cast<std::size_t>(threads) * 4;
    std::vector<std::vector<Raw>> parts(chunks);
    parallel_for(chunks, threads, [&](std::size_t c) {
      const std::size_t a = lines.size() * c / chunks, b = lines.size() * (c + 1) / chunks;
      std::string_view f[6];
      parts[c].reserve(b - a);
      for (std::size_t i = a; i < b; ++i) {
        if (fields_of(lines[i], f, 6) < 5) throw std::runtime_error(wp + ": a malformed entry line");
        Raw x{static_cast<std::int32_t>(to_int(f[0])), static_cast<std::int32_t>(to_int(f[1])), static_cast<std::int32_t>(to_int(f[2])),
              static_cast<std::int32_t>(to_int(f[3])), {}, {}};
        const std::string v(f[4]);
        if (v.find('i') == std::string::npos) {
          x.re = exact::Rational::parse(v);
        } else {
          const exact::QI z = exact::QI::parse(v);
          x.re = z.re(), x.im = z.im();
        }
        parts[c].push_back(std::move(x));
      }
    });
    // kinds per (block, entry): 1 real, 2 imaginary, 3 both
    std::vector<std::vector<char>> kind(blocks.size());
    for (std::size_t b = 0; b < blocks.size(); ++b) kind[b].assign(static_cast<std::size_t>(blocks[b].n0 * blocks[b].n0), 0);
    for (const auto& part : parts)
      for (const Raw& x : part) {
        if (x.b < 0 || static_cast<std::size_t>(x.b) >= blocks.size()) throw std::runtime_error(wp + ": an entry outside the blocks");
        const slong n = blocks[static_cast<std::size_t>(x.b)].n0;
        const slong lo = std::min(x.r, x.c), hi = std::max(x.r, x.c);
        if (hi >= n) throw std::runtime_error(wp + ": an entry outside its block");
        if (lane[static_cast<std::size_t>(x.b)]) continue;  // a complex block: two lanes, no phase classes
        const int kd = x.im.is_zero() ? 1 : x.re.is_zero() ? 2 : 3;
        char& known = kind[static_cast<std::size_t>(x.b)][static_cast<std::size_t>(lo * n + hi)];
        known = static_cast<char>(known ? (known == kd ? known : 3) : kd);
      }
    std::vector<std::vector<int>> phase(blocks.size());
    for (std::size_t b = 0; b < blocks.size(); ++b) {
      const slong n = blocks[b].n0;
      std::vector<std::vector<std::pair<slong, int>>> adj(static_cast<std::size_t>(n));
      for (slong lo = 0; lo < n; ++lo)
        for (slong hi = lo; hi < n; ++hi) {
          const char kd = kind[b][static_cast<std::size_t>(lo * n + hi)];
          if (!kd) continue;
          if (kd == 3) throw std::runtime_error("solve: a block entry with real and imaginary parts (not a phase)");
          if (lo == hi) {
            if (kd != 1) throw std::runtime_error("solve: an imaginary diagonal entry");
            continue;
          }
          adj[static_cast<std::size_t>(lo)].push_back({hi, kd == 2 ? 1 : 0});
          adj[static_cast<std::size_t>(hi)].push_back({lo, kd == 2 ? 1 : 0});
        }
      phase[b].assign(static_cast<std::size_t>(n), -1);
      for (slong s = 0; s < n; ++s) {
        if (phase[b][static_cast<std::size_t>(s)] >= 0) continue;
        phase[b][static_cast<std::size_t>(s)] = 0;
        std::vector<slong> stack{s};
        while (!stack.empty()) {
          const slong x = stack.back();
          stack.pop_back();
          for (const auto& [y, flip] : adj[static_cast<std::size_t>(x)]) {
            const int want = phase[b][static_cast<std::size_t>(x)] ^ flip;
            int& py = phase[b][static_cast<std::size_t>(y)];
            if (py < 0) py = want, stack.push_back(y);
            else if (py != want) throw std::runtime_error("solve: a block's phases are not consistent");
          }
        }
      }
      for (const int p : phase[b]) out.phased_rows += p;
    }
    for (auto& part : parts) {
      for (Raw& x : part) {
        Blk& B = blocks[static_cast<std::size_t>(x.b)];
        const slong lo = std::min(x.r, x.c), hi = std::max(x.r, x.c);
        if (const slong nl = lane[static_cast<std::size_t>(x.b)]) {
          // H(x.r, x.c) = re + i im with H(c, r) = conj H(r, c): B(lo, hi) = im if the line is (lo, hi), else -im. Real
          // form (upper triangle): A at (lo, hi) and (lo + n, hi + n); -B(lo, hi) at (lo, hi + n); B(lo, hi) at (hi, lo + n)
          const auto put = [&](slong r, slong c, const exact::Rational& v) {
            if (v.is_zero()) return;
            B.lo.push_back(static_cast<std::int32_t>(r)), B.hi.push_back(static_cast<std::int32_t>(c)), B.key.push_back(x.key);
            B.v.push(v.get());
          };
          if (hi >= nl) throw std::runtime_error(wp + ": an entry outside its complex block");
          if (lo == hi && !x.im.is_zero()) throw std::runtime_error("solve: an imaginary diagonal entry in a Hermitian block");
          const exact::Rational b_lohi = x.r == lo ? x.im : -x.im;
          put(lo, hi, x.re);
          put(lo + nl, hi + nl, x.re);
          if (lo != hi) {
            put(lo, hi + nl, -b_lohi);
            put(hi, lo + nl, b_lohi);
          }
          continue;
        }
        const int dr = phase[static_cast<std::size_t>(x.b)][static_cast<std::size_t>(x.r)];
        const int dc = phase[static_cast<std::size_t>(x.b)][static_cast<std::size_t>(x.c)];
        // d_row conj(d_col) times the entry: equal phases keep the real part; (i, 1): i (i g) = -g; (1, i): -i (i g) = g
        exact::Rational v = dr == dc ? std::move(x.re) : (dr ? -x.im : std::move(x.im));
        if (v.is_zero()) continue;
        B.lo.push_back(static_cast<std::int32_t>(lo)), B.hi.push_back(static_cast<std::int32_t>(hi)), B.key.push_back(x.key);
        B.v.push(v.get());
      }
      std::vector<Raw>().swap(part);
    }
  }
  // the objective: min (or max) sum_k o_k x_k = c_0 + sum_j c_j f_j
  std::string sense = "min";
  std::vector<exact::Rational> cvec(nv);
  for (const auto& f : table("x\n" + plan::get_section(in.prepare_payload, "objective", wp))) {
    if (f.size() < 2) continue;
    if (f[0] == "sense") {
      sense = f[1];
      continue;
    }
    if (f[0] == "name") continue;
    const std::int64_t k = std::stoll(f[0]);
    const exact::Rational o = real_of(f[1], "the objective");
    for (std::size_t t = Fo.off[static_cast<std::size_t>(k)]; t < Fo.off[static_cast<std::size_t>(k) + 1]; ++t)
      cvec[static_cast<std::size_t>(Fo.var[t])] += o * Fo.coef[t];
  }
  const bool maximize = sense == "max";
  // a support scan's two observables in the free variables (as the objective), and every direction the reductions
  // remove (lineality vectors, recession directions): the scan reuses the reductions only if both observables vanish
  // on each (checked exactly below)
  const bool scanning = in.scan.angles > 0;
  std::vector<exact::Rational> cx, cy;
  if (scanning) {
    const auto vec_of = [&](const std::vector<std::pair<std::int64_t, std::string>>& kv) {
      std::vector<exact::Rational> c(nv);
      for (const auto& [k, txt] : kv) {
        const exact::Rational o = real_of(txt, "a scan observable");
        for (std::size_t t = Fo.off[static_cast<std::size_t>(k)]; t < Fo.off[static_cast<std::size_t>(k) + 1]; ++t)
          c[static_cast<std::size_t>(Fo.var[t])] += o * Fo.coef[t];
      }
      return c;
    };
    cx = vec_of(in.scan.x), cy = vec_of(in.scan.y);
    // the reductions' objective: a fixed generic combination (the payload's own objective plays no part in a scan); each
    // removal below also needs both observables unchanged exactly, so a direction along which one of them grows (SU(2)
    // L12 / L13: x8's exact valley ray) stays and the angles pointing along it come back unbounded
    const exact::Rational r(7919, 104729);
    for (std::size_t j = 0; j < nv; ++j) cvec[j] = cx[j] + r * cy[j];
  }
  std::vector<std::vector<exact::Rational>> removed;
  out.seconds_read = since(t0);
  note("read: " + std::to_string(Fo.q) + " variables, " + std::to_string(Fo.coef.size()) + " form terms, " + std::to_string(blocks.size()) + " blocks, " + std::to_string(out.seconds_read) + " s");
  // ---- the images of every block (largest work first)
  const auto ti = Clock::now();
  {
    ZVec fixed;
    fixed_points(Fo, kFixImage, fixed);
    std::vector<std::size_t> order(blocks.size());
    for (std::size_t b = 0; b < blocks.size(); ++b) order[b] = b;
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return blocks[a].key.size() > blocks[b].key.size(); });
    parallel_for(order.size(), threads, [&](std::size_t o) {
      Blk& B = blocks[order[o]];
      const slong n = B.n0;
      ZVec T;
      std::vector<ulong> Tp;
      fmpz_t DS;
      fmpz_init(DS);
      stream_block(B, Fo, fixed, mp, T, Tp, DS);
      const std::size_t E = static_cast<std::size_t>(n) * static_cast<std::size_t>(n + 1) / 2;
      B.k = n;
      B.sel.resize(static_cast<std::size_t>(n));
      for (slong r = 0; r < n; ++r) B.sel[static_cast<std::size_t>(r)] = r;
      B.d.assign(nv * static_cast<std::size_t>(n * n), 0.0);
      B.p.assign(nv * static_cast<std::size_t>(n * n), 0);
      const ulong ids = mp.inv(mp.of(DS));
      for (std::size_t j = 0; j < nv; ++j)
        for (slong hi = 0; hi < n; ++hi)
          for (slong lo = 0; lo <= hi; ++lo) {
            const std::size_t at = j * E + tri(static_cast<std::int32_t>(lo), static_cast<std::int32_t>(hi));
            const double x = fixed_to_double(&T.v[at], DS, kFixImage);
            const ulong xp = mp.mul(Tp[at], ids);
            const std::size_t base = j * static_cast<std::size_t>(n * n);
            B.d[base + static_cast<std::size_t>(lo * n + hi)] = B.d[base + static_cast<std::size_t>(hi * n + lo)] = x;
            B.p[base + static_cast<std::size_t>(lo * n + hi)] = B.p[base + static_cast<std::size_t>(hi * n + lo)] = xp;
          }
      fmpz_clear(DS);
    });
  }
  out.seconds_images = since(ti);
  note("images: " + std::to_string(out.seconds_images) + " s");
  const std::string dir = in.workdir.empty() ? std::filesystem::temp_directory_path().string() + "/mqm_solve_" + std::to_string(getpid()) : in.workdir;
  std::filesystem::create_directories(dir);
  const std::string binary = in.binary.empty() ? std::string(std::getenv("HOME") ? std::getenv("HOME") : ".") + "/.local/bin/sdpa_dd" : in.binary;
  const std::string probe_binary = in.probe_binary.empty() ? binary : in.probe_binary;
  // ---- exact reductions, repeated to a fixed point (docs/SDP.md §1 reduce; detections on the images, every accepted
  // object checked exactly against the solved map):
  //  - a common kernel of a block (v with G_b(w) v = 0 for every w) reduces it to the principal submatrix on the
  //    echelon form's pivot columns; the old quotient's drops (SU(2) L6-L9: 2 / 3 / 10 / 18) are these;
  //  - lineality: combinations of variables whose matrices cancel in every block; with c . a = 0 the problem is
  //    constant along them (their free variables fixed to 0), otherwise it is unbounded where feasible;
  //  - a variable j with c_j = 0 whose matrices are all positive (or all negative) semidefinite is a recession
  //    direction: every optimal dual Y has <Y, F_j> = 0, so Y F_j = 0 and each block is restricted to ker F_bj with
  //    w_j removed (the optimal value is unchanged);
  //  - recession directions of several variables: a probe SDP proposes one, an exact test accepts it (probe_direction).
  const auto tr = Clock::now();
  std::vector<char> active(nv, 1);  // variables not fixed to 0 (0, the constant, always)
  bool unbounded = false;
  const auto image_nonzero = [&](Blk& B, std::size_t j) {
    const ulong* A = B.pimg(j);
    for (slong i = 0; i < B.k * B.k; ++i)
      if (A[i]) return true;
    return false;
  };
  const auto drop_variable = [&](std::size_t j) {
    active[j] = 0;
    cvec[j] = exact::Rational(0);
    for (Blk& B : blocks) {
      std::fill(B.d.begin() + static_cast<std::ptrdiff_t>(j * static_cast<std::size_t>(B.k * B.k)),
                B.d.begin() + static_cast<std::ptrdiff_t>((j + 1) * static_cast<std::size_t>(B.k * B.k)), 0.0);
      std::fill(B.p.begin() + static_cast<std::ptrdiff_t>(j * static_cast<std::size_t>(B.k * B.k)),
                B.p.begin() + static_cast<std::ptrdiff_t>((j + 1) * static_cast<std::size_t>(B.k * B.k)), 0);
    }
  };
  // every block projected onto ker B_b(d) for an accepted exact direction d (dense over variables 0..q)
  const auto project_along = [&](const std::vector<exact::Rational>& d) {
    const std::vector<exact::Rational> y = key_values(Fo, d);
    std::atomic<std::int64_t> rows_removed{0};
    parallel_for(blocks.size(), threads, [&](std::size_t b) {
      Blk& B = blocks[b];
      if (B.k == 0) return;
      const std::unique_ptr<QMat> E = exact_current(B, y);
      if (fmpq_mat_is_zero(E->a)) return;
      const std::unique_ptr<QMat> Kd = kernel_of(E->a, B.k);
      rows_removed += B.k - fmpq_mat_ncols(Kd->a);
      project_block(B, *Kd, nv, mp);
      B.dirty = true;
    });
    out.recession_rows += rows_removed;
  };
  // TEMP (2026-11-23): MQM_SOLVE_RANDOM_RANK=1: the null-free test. Every block valued at one random point of
  // the variables -- the constant plus a random 62-bit residue times each active variable's matrix, modulo the step's
  // 62-bit prime -- and its rank there. Full rank at one point: no null operator in the block (a rank lost by chance has
  // probability ~ size / 2^62); a deficit: a common kernel, or a pencil singular at every point.
  const auto random_rank = [&](const char* when) {
    if (!std::getenv("MQM_SOLVE_RANDOM_RANK")) return;
    std::vector<ulong> r(nv, 1);
    std::uint64_t st = 0x9E3779B97F4A7C15ull;
    for (std::size_t j = 1; j < nv; ++j) {  // splitmix64, reduced
      st += 0x9E3779B97F4A7C15ull;
      std::uint64_t z = st;
      z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull, z = (z ^ (z >> 27)) * 0x94D049BB133111EBull, z ^= z >> 31;
      r[j] = static_cast<ulong>(z % mp.m.n);
    }
    std::vector<std::int64_t> size(blocks.size(), 0), rank(blocks.size(), 0);
    parallel_for(blocks.size(), threads, [&](std::size_t b) {
      Blk& B = blocks[b];
      const std::size_t k = static_cast<std::size_t>(B.k);
      if (!k) return;
      std::vector<std::vector<ulong>> M(k, std::vector<ulong>(k, 0));
      for (std::size_t j = 0; j < nv; ++j) {
        if (!active[j]) continue;
        const ulong* A = B.pimg(j);
        for (std::size_t a = 0; a < k; ++a)
          for (std::size_t c = 0; c < k; ++c)
            if (A[a * k + c]) M[a][c] = mp.add(M[a][c], mp.mul(r[j], A[a * k + c]));
      }
      size[b] = static_cast<std::int64_t>(k);
      rank[b] = static_cast<std::int64_t>(rref_modp(M, k, mp).size());
    });
    std::int64_t n = 0, rk = 0, deficient = 0, live = 0;
    std::string worst;
    for (std::size_t b = 0; b < blocks.size(); ++b) {
      n += size[b], rk += rank[b];
      live += size[b] ? 1 : 0;
      if (rank[b] < size[b]) {
        ++deficient;
        if (worst.size() < 600) worst += " [" + blocks[b].label + ": " + std::to_string(rank[b]) + " of " + std::to_string(size[b]) + "]";
      }
    }
    note(std::string("random rank (") + when + "): " + std::to_string(rk) + " of " + std::to_string(n) + " rows in " + std::to_string(live) +
         " blocks, deficit " + std::to_string(n - rk) + " in " + std::to_string(deficient) + " blocks" + (deficient ? ";" + worst : std::string(": NULL-FREE")));
  };
  random_rank("as built");
  std::vector<std::vector<exact::Rational>> key_weights;  // (m2) verify_kernel's fw
  bool rank_reported = false;
  bool orth = false;  // the final pass: SDPA in orthonormalized variables (w = T w')
  for (int drift_round = 0;; ++drift_round) {  // (a pass per direction found from the solver's drift)
  for (bool changed = !orth; changed && !unbounded;) {  // (the final pass: nothing changed)
    changed = false;
    note("reduce: " + std::to_string(out.kernel_dropped) + " kernel rows, " + std::to_string(out.lineality_variables) + " lineality, " + std::to_string(out.recession_variables) + " recession variables (" + std::to_string(out.recession_rows) + " rows), " + std::to_string(since(tr)) + " s");
    // common kernels: the stacked residues' rank; a deficit gives candidate vectors, read back and checked exactly
    {
      const auto tk0 = Clock::now();  // (m2) its time, and the exact checks' (thread time)
      std::atomic<std::int64_t> verify_us{0};
      std::size_t todo_n = 0;
      std::mutex mu;
      std::vector<std::size_t> todo;
      for (std::size_t b = 0; b < blocks.size(); ++b)
        if (blocks[b].dirty && blocks[b].k > 0) todo.push_back(b);
      todo_n = todo.size();
      // (m2) the keys' forms at two fixed random integer points (verify_kernel's fw), once per run
      static const bool verify_full = std::getenv("MQM_VERIFY_FULL") != nullptr;
      if (!verify_full && key_weights.empty() && !todo.empty()) {
        key_weights.assign(2, std::vector<exact::Rational>(Fo.off.size() - 1));
        std::vector<std::vector<exact::Rational>> w(2, std::vector<exact::Rational>(nv));
        std::uint64_t st = 0x77656967687473ull;
        for (int tr = 0; tr < 2; ++tr)
          for (std::size_t j = 0; j < nv; ++j) {
            std::uint64_t z = (st += 0x9e3779b97f4a7c15ull);
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull, z = (z ^ (z >> 27)) * 0x94d049bb133111ebull, z ^= z >> 31;
            w[static_cast<std::size_t>(tr)][j] = exact::Rational(static_cast<long>(1 + (z >> 34)), 1L);
          }
        parallel_for(Fo.off.size() - 1, threads, [&](std::size_t k) {
          fmpq_t c;
          fmpq_init(c);
          for (int tr = 0; tr < 2; ++tr) {
            exact::Rational& acc = key_weights[static_cast<std::size_t>(tr)][k];
            for (std::size_t t = Fo.off[k]; t < Fo.off[k + 1]; ++t) {
              fmpq_mul(c, Fo.coef[t].get(), w[static_cast<std::size_t>(tr)][static_cast<std::size_t>(Fo.var[t])].get());
              fmpq_add(acc.get(), acc.get(), c);
            }
          }
          fmpq_clear(c);
        });
      }
      parallel_for(todo.size(), threads, [&](std::size_t o) {
        Blk& B = blocks[todo[o]];
        B.dirty = false;
        const std::size_t k = static_cast<std::size_t>(B.k);
        std::vector<std::vector<ulong>> basis;
        std::vector<char> pivot(k, 0);
        std::vector<std::vector<ulong>> rows_by_pivot(k);
        std::size_t rank = 0;
        for (std::size_t j = 0; j < nv && rank < k; ++j) {
          if (!active[j]) continue;
          const ulong* A = B.pimg(j);
          for (std::size_t r = 0; r < k && rank < k; ++r) {
            std::vector<ulong> v(A + r * k, A + (r + 1) * k);
            for (std::size_t c = 0; c < k; ++c) {
              if (!v[c]) continue;
              if (!pivot[c]) {
                const ulong iv = mp.inv(v[c]);
                for (ulong& x : v) x = mp.mul(x, iv);
                rows_by_pivot[c] = std::move(v);
                pivot[c] = 1, ++rank;
                break;
              }
              const ulong f = v[c];
              for (std::size_t t = c; t < k; ++t) v[t] = mp.sub(v[t], mp.mul(f, rows_by_pivot[c][t]));
            }
          }
        }
        if (rank == k) return;
        std::vector<std::vector<ulong>> rows;
        for (std::size_t c = 0; c < k; ++c)
          if (pivot[c]) rows.push_back(rows_by_pivot[c]);
        const std::vector<std::size_t> piv = rref_modp(rows, k, mp);
        std::vector<std::size_t> fc;
        const std::vector<std::vector<ulong>> ns = null_modp(rows, piv, k, mp, fc);
        QMat V(B.k, static_cast<slong>(ns.size()));
        for (std::size_t t = 0; t < ns.size(); ++t)
          for (std::size_t r = 0; r < k; ++r) {
            exact::Rational x;
            if (ns[t][r] && !reconstruct(mp, ns[t][r], x)) return;  // not small: left to the solver
            fmpq_set(fmpq_mat_entry(V.a, static_cast<slong>(r), static_cast<slong>(t)), x.get());
          }
        const auto tv0 = Clock::now();
        const bool vk = verify_kernel(B, V, Fo, 0x6d716d6b65726e00ull + todo[o], key_weights.empty() ? nullptr : &key_weights);
        verify_us += static_cast<std::int64_t>(since(tv0) * 1e6);
        if (!vk) return;
        std::vector<slong> keep;
        for (const std::size_t c : piv) keep.push_back(static_cast<slong>(c));
        {
          std::lock_guard<std::mutex> g(mu);
          out.kernel_dropped += static_cast<std::int64_t>(k - keep.size());
          changed = true;
        }
        restrict_block(B, keep, nv);
        B.dirty = true;
      });
      if (todo_n) {
        char kl[200];
        std::snprintf(kl, sizeof kl, "common kernels: %zu blocks tested, %.1f s (exact checks %.1f s thread time)", todo_n, since(tk0), static_cast<double>(verify_us.load()) / 1e6);
        note(kl);
      }
      if (changed) continue;
    }
    {
      // once: after the common kernels are out, before any other reduction
      if (!rank_reported) rank_reported = true, random_rank("after the common kernels");
    }
    // an objective variable no block uses: unbounded
    for (std::size_t j = 1; j < nv && !unbounded; ++j) {
      if (!active[j] || cvec[j].is_zero()) continue;
      bool used = false;
      for (Blk& B : blocks) used = used || (B.k > 0 && image_nonzero(B, j));
      if (!used) unbounded = true;
    }
    if (unbounded) break;
    // lineality: the residues of every block entry as rows over the active variables (lineality_null); the null space
    // read back directly or in key coordinates (read_back), else by CRT over further primes until two agree
    {
      std::vector<std::size_t> vars;
      for (std::size_t j = 1; j < nv; ++j)
        if (active[j]) vars.push_back(j);
      const std::size_t m = vars.size();
      std::vector<const std::vector<ulong>*> res0(blocks.size());  // (m2) the blocks' own residues, not a copy
      for (std::size_t b = 0; b < blocks.size(); ++b) res0[b] = &blocks[b].p;
      std::vector<std::size_t> fc;
      const std::vector<std::vector<ulong>> ns = lineality_null(blocks, res0, vars, mp, fc, threads);
      if (!ns.empty()) {
        std::vector<std::vector<exact::Rational>> Wl;  // (m2) the vectors' exact key values, when read back
        std::vector<std::vector<exact::Rational>> back = read_back(ns, vars, Fo, mp, Fo.key_of_var, &Wl);
        if (back.size() != ns.size()) {
          const auto tc = Clock::now();
          std::vector<ModP> primes{mp};
          std::vector<std::vector<std::vector<ulong>>> per{key_space_rref(ns, vars, Fo, Fo.modp, mp)};  // key coordinates
          std::vector<std::vector<exact::Rational>> prev, prevW;
          bool done = false;
          std::vector<char> use(nv, 0);
          for (const std::size_t j : vars) use[j] = 1;
          // (m2) the blocks that already give the rank (the other primes' residues only for them)
          static const bool lin_all_blocks = std::getenv("MQM_LINEALITY_ALL_BLOCKS") != nullptr;
          const std::vector<char> lin_blk = lin_all_blocks ? std::vector<char>(blocks.size(), 1) : lineality_blocks(blocks, res0, vars, mp, m - ns.size());
          //  MQM_PROBE_PRIMES raises the cap (SU(3) L10: a 13-dim lineality space needed ~40 primes)
          static const int lin_primes = std::max(24, std::getenv("MQM_PROBE_PRIMES") ? std::atoi(std::getenv("MQM_PROBE_PRIMES")) : 24);
          double l_forms = 0, l_cur = 0, l_null = 0, l_krref = 0, l_crt = 0;  // (m2) where the time goes
          // (m2) primes in batches (MQM_PROBE_PRIME_BATCH, default 2), joined in index order (as the probes')
          static const int lin_batch = std::max(1, std::getenv("MQM_PROBE_PRIME_BATCH") ? std::atoi(std::getenv("MQM_PROBE_PRIME_BATCH")) : 2);
          struct LR {
            ModP p;
            std::vector<std::vector<ulong>> kr;
            bool ok = false;
            double forms = 0, cur = 0, nul = 0, krref = 0;
          };
          for (int pi0 = 1; pi0 <= lin_primes && !done;) {
            const int nbat = std::min(lin_batch, lin_primes - pi0 + 1);
            const int sub_threads = std::max(1, threads / nbat);
            std::vector<LR> lrs(static_cast<std::size_t>(nbat));
            parallel_for(static_cast<std::size_t>(nbat), nbat, [&](std::size_t i) {
              LR& r = lrs[i];
              r.p = ModP(pi0 + static_cast<int>(i));
              auto tl0 = Clock::now();
              const auto lap = [&tl0]() {
                const double x = since(tl0);
                tl0 = Clock::now();
                return x;
              };
              const std::vector<ulong> cm = forms_residues(Fo, r.p, sub_threads);
              r.forms = lap();
              std::vector<std::vector<ulong>> res;
              current_residues(blocks, Fo, cm, r.p, use, sub_threads, res, &lin_blk);
              r.cur = lap();
              std::vector<std::size_t> fc2;
              std::vector<const std::vector<ulong>*> resp(res.size());
              for (std::size_t b = 0; b < res.size(); ++b) resp[b] = &res[b];
              const std::vector<std::vector<ulong>> ns2 = lineality_null(blocks, resp, vars, r.p, fc2, sub_threads);
              r.nul = lap();
              if (fc2 != fc) return;  // another shape: an unlucky prime (for one of the two); this prime is dropped
              r.kr = key_space_rref(ns2, vars, Fo, cm, r.p);
              r.krref = lap();
              r.ok = r.kr.size() == per.front().size();
            });
            pi0 += nbat;
            for (const LR& r : lrs) l_forms += r.forms / nbat, l_cur += r.cur / nbat, l_null += r.nul / nbat, l_krref += r.krref / nbat;
            for (LR& r : lrs) {
              if (done) break;
              if (!r.ok) continue;
              const auto tc2 = Clock::now();
              primes.push_back(r.p);
              per.push_back(std::move(r.kr));
              std::vector<std::vector<exact::Rational>> cur, curW;
              const bool rb_ok = key_space_read_back(per, primes, vars, Fo, cur, &curW);
              l_crt += since(tc2);
              if (rb_ok) {  // two primes agree on every key entry
                done = !prevW.empty() && prevW.size() == curW.size();
                for (std::size_t s2 = 0; done && s2 < curW.size(); ++s2)
                  for (std::size_t t = 0; done && t < curW[s2].size(); ++t) done = curW[s2][t] == prevW[s2][t];
                prev = std::move(cur), prevW = std::move(curW);
              }
            }
          }
          char lt[300];
          std::snprintf(lt, sizeof lt, " {forms %.1f, residues %.1f, null space %.1f, key rref %.1f, crt %.1f}", l_forms, l_cur, l_null, l_krref, l_crt);
          note("lineality: " + std::to_string(ns.size()) + " vectors read back over " + std::to_string(primes.size()) + " primes (" +
               std::string(done ? "agreed" : "not agreed") + "), " + std::to_string(since(tc)) + " s" + lt);
          back = done ? prev : std::vector<std::vector<exact::Rational>>{};
          Wl = done ? prevW : std::vector<std::vector<exact::Rational>>{};
        }
        bool all = !back.empty() && back.size() == ns.size();
        // exact: every block's matrix along each vector vanishes. (m2) The vectors as read back (the same span
        // as their echelon form below), their key values from the read-back (else from the forms, in parallel), every
        // (block, vector) pair in integer arithmetic (MQM_LINEALITY_FMPQ_CHECK=1: exact_current per vector, as before)
        static const bool lin_fmpq_check = std::getenv("MQM_LINEALITY_FMPQ_CHECK") != nullptr;
        if (all && !lin_fmpq_check) {
          const auto tz = Clock::now();
          const std::size_t nb_vec = back.size();
          if (Wl.size() != nb_vec) {
            Wl.assign(nb_vec, {});
            parallel_for(nb_vec, threads, [&](std::size_t t) {
              std::vector<exact::Rational> a(nv);
              for (std::size_t s2 = 0; s2 < m; ++s2) a[vars[s2]] = back[t][s2];
              Wl[t] = key_values(Fo, a);
            });
          }
          std::vector<std::unique_ptr<ZVec>> Ys(nb_vec);
          parallel_for(nb_vec, threads, [&](std::size_t t) {
            Ys[t] = std::make_unique<ZVec>(Wl[t].size());
            integer_keys(Wl[t], *Ys[t]);
          });
          std::vector<std::unique_ptr<IntCur>> ic(blocks.size());
          parallel_for(blocks.size(), threads, [&](std::size_t b) {
            if (blocks[b].k > 0) ic[b] = std::make_unique<IntCur>(blocks[b]);
          });
          std::atomic<bool> zero{true};
          parallel_for(blocks.size() * nb_vec, threads, [&](std::size_t i) {
            const std::size_t b = i / nb_vec, t = i % nb_vec;
            if (!zero || blocks[b].k == 0) return;
            if (!ic[b]->zero(blocks[b], *Ys[t])) zero = false;
          });
          all = zero;
          char zl[160];
          std::snprintf(zl, sizeof zl, "lineality: %zu vectors checked exactly in every block (integer images), %.1f s: %s", nb_vec, since(tz), all ? "zero" : "NOT zero");
          note(zl);
        }
        const std::vector<std::size_t> piv_x = rref_exact(back);  // the variables fixed to 0: one per vector
        std::vector<std::vector<exact::Rational>> lin;  // the vectors, for a scan's check
        for (std::size_t t = 0; t < back.size() && all; ++t) {
          std::vector<exact::Rational> a(nv);
          for (std::size_t s = 0; s < m; ++s) a[vars[s]] = back[t][s];
          if (lin_fmpq_check) {  // exact: every block's matrix along a vanishes
            const std::vector<exact::Rational> y = key_values(Fo, a);
            std::atomic<bool> zero{true};
            parallel_for(blocks.size(), threads, [&](std::size_t b) {
              if (!zero || blocks[b].k == 0) return;
              if (!fmpq_mat_is_zero(exact_current(blocks[b], y)->a)) zero = false;
            });
            all = zero;
            if (!all) break;
          }
          exact::Rational ca(0);
          for (std::size_t j = 1; j < nv; ++j) ca += cvec[j] * a[j];
          if (!ca.is_zero()) unbounded = true;
          if (scanning) {  // a lineality direction moving either observable: it is unbounded both ways
            exact::Rational xa(0), ya(0);
            for (std::size_t j = 1; j < nv; ++j)
              if (!a[j].is_zero()) xa += cx[j] * a[j], ya += cy[j] * a[j];
            if (!xa.is_zero() || !ya.is_zero()) unbounded = true;
          }
          lin.push_back(std::move(a));
        }
        if (unbounded) break;
        if (all) {  // each vector is 1 at its pivot variable, 0 at the others: those are fixed to 0
          removed.insert(removed.end(), lin.begin(), lin.end());
          for (const std::size_t f : piv_x) drop_variable(vars[f]);
          out.lineality_variables += static_cast<std::int64_t>(piv_x.size());
          changed = true;
          continue;
        }
        note("lineality: " + std::to_string(ns.size()) + " vectors modulo p not confirmed exactly");
      }
    }
    if (in.kernels_only) break;  // (diagnosis: common kernels and lineality alone)
    // single-variable recession: screened on the double images (a clearly indefinite block rejects), checked exactly
    for (std::size_t j = nv - 1; j >= 1 && !changed; --j) {
      if (!active[j] || !cvec[j].is_zero()) continue;
      if (scanning && (!cx[j].is_zero() || !cy[j].is_zero())) continue;  // it would move a scan observable: it stays
      int common = 0;
      bool good = true;
      for (Blk& B : blocks) {
        if (B.k == 0 || !image_nonzero(B, j)) continue;
        const double* A = B.dimg(j);
        double big = 0;
        int dsign = 0;
        for (slong i = 0; i < B.k * B.k; ++i) big = std::max(big, std::fabs(A[i]));
        for (slong i = 0; i < B.k && good; ++i) {
          const double x = A[i * B.k + i];
          if (std::fabs(x) <= 1e-12 * big) continue;
          const int s = x > 0 ? 1 : -1;
          if (dsign && s != dsign) good = false;
          dsign = s;
        }
        if (!good) break;
        std::vector<double> w, V;
        jacobi_eigen(std::vector<double>(A, A + B.k * B.k), static_cast<int>(B.k), w, V);
        double lmin = 0, lmax = 0;
        for (const double x : w) lmin = std::min(lmin, x), lmax = std::max(lmax, x);
        const double tol = 1e-9 * std::max(std::fabs(lmin), std::fabs(lmax));
        const int s = lmin >= -tol ? 1 : lmax <= tol ? -1 : 0;
        if (s == 0 || (common && s != common)) good = false;
        common = s;
        if (!good) break;
      }
      if (!good || !common) continue;
      std::vector<exact::Rational> d(nv);
      d[j] = exact::Rational(common);
      const std::vector<exact::Rational> y = key_values(Fo, d);
      std::atomic<bool> psd{true};
      parallel_for(blocks.size(), threads, [&](std::size_t b) {
        if (!psd || blocks[b].k == 0 || !image_nonzero(blocks[b], j)) return;
        const std::unique_ptr<QMat> E = exact_current(blocks[b], y);
        if (!fmpq_mat_is_zero(E->a) && psd_sign(E->a, blocks[b].k) != 1) psd = false;
      });
      if (!psd) continue;
      removed.push_back(d);
      project_along(d);
      drop_variable(j);
      ++out.recession_variables;
      changed = true;
    }
    if (changed) continue;
    // recession directions of several variables: a probe SDP proposes one, an exact test accepts it
    // TEMP switch (local/d6-excited): MQM_SOLVE_NO_PROBES=1 skips them (a numerical preview: the final SDP may lack an
    // interior; at level 8 each probe took 1-2 h)
    static const bool no_probes = std::getenv("MQM_SOLVE_NO_PROBES") != nullptr;
    // TEMP (2026-11-24): MQM_PROBE_GRADED=1: before the general probe, probes restricted to the keys of
    // valley growth g >= G (in.key_growth2 = 2g = 2 #X + #Pi), G from the largest down to MQM_PROBE_GRADED_MIN (2g,
    // default 8): the old engine's SU(3) L10 recession directions lie in the high-growth sectors (X^10; X^8, X^6 Pi^2,
    // X^7 psi^2; X^6, X^4 Pi^2, X^5 psi^2), where the probe's subspace is small and its exact basis reads back; the first
    // accepted direction is removed and the loop restarts at the top. MQM_PROBE_GRADED=only: no general probe after them.
    static const char* graded_env = std::getenv("MQM_PROBE_GRADED");
    static const int graded_min = std::getenv("MQM_PROBE_GRADED_MIN") ? std::atoi(std::getenv("MQM_PROBE_GRADED_MIN")) : 8;
    if (!no_probes && graded_env && in.key_growth2.size() + 1 == Fo.off.size()) {
      std::vector<int> gs(in.key_growth2.begin(), in.key_growth2.end());
      std::sort(gs.begin(), gs.end(), std::greater<int>());
      gs.erase(std::unique(gs.begin(), gs.end()), gs.end());
      bool found = false;
      for (const int G : gs) {
        if (G < graded_min) break;
        std::vector<char> allowed(in.key_growth2.size(), 0);
        for (std::size_t k = 0; k < allowed.size(); ++k) allowed[k] = in.key_growth2[k] >= G ? 1 : 0;
        const auto tq = Clock::now();
        ++out.probes;
        std::vector<exact::Rational> d;
        try {
          d = probe_direction(blocks, Fo, cvec, active, mp, dir, probe_binary, threads, out.probe_log, nullptr, &allowed);
        } catch (const std::runtime_error& e) {
          out.probe_log += std::string("; graded probe failed: ") + e.what() + "\n";
        }
        out.seconds_probes += since(tq);
        note("2g >= " + std::to_string(G) + ": " + out.probe_log.substr(out.probe_log.rfind('\n', out.probe_log.size() - 2) + 1));
        if (d.empty()) continue;
        if (scanning) {  // a direction moving a scan observable stays (as the general probe)
          exact::Rational xd(0), yd(0);
          for (std::size_t j = 1; j < nv; ++j)
            if (!d[j].is_zero()) xd += cx[j] * d[j], yd += cy[j] * d[j];
          if (!xd.is_zero() || !yd.is_zero()) {
            note("scan: a graded direction moves an observable: kept in the problem");
            continue;
          }
        }
        std::size_t fix = 0;
        double big = -1;
        for (std::size_t j = 1; j < nv; ++j)
          if (!d[j].is_zero() && std::fabs(fmpq_get_d(d[j].get())) > big) big = std::fabs(fmpq_get_d(d[j].get())), fix = j;
        removed.push_back(d);
        project_along(d);
        drop_variable(fix);
        ++out.recession_variables, ++out.probe_directions;
        changed = found = true;
        break;
      }
      if (found) continue;
    }
    if (!no_probes && !(graded_env && std::string(graded_env) == "only")) {
      const auto tq = Clock::now();
      ++out.probes;
      std::vector<exact::Rational> d;
      try {
        d = probe_direction(blocks, Fo, cvec, active, mp, dir, probe_binary, threads, out.probe_log);
      } catch (const std::runtime_error& e) {  // SU(3) runs: a frame singular in double-double ends the search
        out.probe_log += std::string("; probe failed: ") + e.what() + "\n";
      }
      out.seconds_probes += since(tq);
      note(out.probe_log.substr(out.probe_log.rfind('\n', out.probe_log.size() - 2) + 1));
      bool keep_d = !d.empty();
      if (keep_d && scanning) {  // a direction moving a scan observable stays (its angles come back unbounded)
        exact::Rational xd(0), yd(0);
        for (std::size_t j = 1; j < nv; ++j)
          if (!d[j].is_zero()) xd += cx[j] * d[j], yd += cy[j] * d[j];
        if (!xd.is_zero() || !yd.is_zero()) {
          keep_d = false;
          note("scan: a probe direction moves " + std::string(xd.is_zero() ? in.scan.y_name : in.scan.x_name) + ": kept in the problem");
        }
      }
      if (keep_d) {
        std::size_t fix = 0;  // the variable fixed to 0: the largest component
        double big = -1;
        for (std::size_t j = 1; j < nv; ++j)
          if (!d[j].is_zero() && std::fabs(fmpq_get_d(d[j].get())) > big) big = std::fabs(fmpq_get_d(d[j].get())), fix = j;
        removed.push_back(d);
        project_along(d);
        drop_variable(fix);
        ++out.recession_variables, ++out.probe_directions;
        changed = true;
      }
    }
  }
  out.seconds_reduce = since(tr);
  if (unbounded) {
    out.status = "unbounded_or_infeasible", out.phase = "lineality";
    out.seconds_form = since(t0);
    return out;
  }
  if (scanning) {  // the reductions serve every scan direction: both observables unchanged along each removed direction
    for (const auto& d : removed)
      for (int w = 0; w < 2; ++w) {
        const std::vector<exact::Rational>& c = w ? cy : cx;
        exact::Rational s(0);
        for (std::size_t j = 1; j < nv; ++j)
          if (!d[j].is_zero() && !c[j].is_zero()) s += c[j] * d[j];
        if (!s.is_zero())
          throw std::runtime_error("solve scan: " + (w ? in.scan.y_name : in.scan.x_name) +
                                   " changes along a direction the reductions removed (unbounded there): the scan would miss it");
      }
    for (std::size_t j = 1; j < nv; ++j) {  // and each observable's variables used by some block (else unbounded)
      if (!active[j] || (cx[j].is_zero() && cy[j].is_zero())) continue;
      bool used = false;
      for (Blk& B : blocks) used = used || (B.k > 0 && image_nonzero(B, j));
      if (!used) throw std::runtime_error("solve scan: a variable of " + in.scan.x_name + " or " + in.scan.y_name + " in no block (unbounded)");
    }
    note("scan: " + std::to_string(removed.size()) + " removed directions, " + in.scan.x_name + " and " + in.scan.y_name +
         " exactly unchanged along each");
  }
  // ---- the SDPA input: per block (streamed again at the output's fixed point, then the exact coordinates), the
  // remaining variables renumbered 1..m, the remaining blocks 1..B'; power-of-two scaling from the images: per block row
  // D_i = 2^round(-log2(mag_i) / 2) from mag_i = sum over the matrices of |M_ii| (congruence D M D), per variable
  // s_j = 2^round(-log2(norm_j)) from its scaled entries' norm (off-diagonal entries counted with weight sqrt 2)
  const auto tw = Clock::now();
  out.triplets = 0, out.blocks_dropped = 0;
  std::vector<std::int64_t> renum(nv, 0);
  std::int64_t m = 0;
  for (std::size_t j = 1; j < nv; ++j) {
    if (!active[j]) continue;
    bool used = !cvec[j].is_zero() || (scanning && (!cx[j].is_zero() || !cy[j].is_zero()));
    for (Blk& B : blocks) used = used || (B.k > 0 && image_nonzero(B, j));
    if (used) renum[j] = ++m;
  }
  std::vector<std::size_t> live;
  for (std::size_t b = 0; b < blocks.size(); ++b) {
    if (blocks[b].k > 0) live.push_back(b);
    else ++out.blocks_dropped;
  }
  std::vector<std::vector<int>> dexp(blocks.size());
  std::vector<double> norm2(nv, 0.0);
  for (const std::size_t b : live) {
    Blk& B = blocks[b];
    dexp[b].assign(static_cast<std::size_t>(B.k), 0);
    for (slong r = 0; r < B.k; ++r) {
      double mag = 0;
      for (std::size_t j = 0; j < nv; ++j)
        if (j == 0 || renum[j]) mag += std::fabs(B.dimg(j)[r * B.k + r]);
      dexp[b][static_cast<std::size_t>(r)] = mag > 0 ? static_cast<int>(std::lround(-std::log2(mag) / 2.0)) : 0;
    }
    for (std::size_t j = 1; j < nv; ++j) {
      if (!renum[j]) continue;
      const double* A = B.dimg(j);
      for (slong r = 0; r < B.k; ++r)
        for (slong c = r; c < B.k; ++c) {
          const double x = std::ldexp(A[r * B.k + c], dexp[b][static_cast<std::size_t>(r)] + dexp[b][static_cast<std::size_t>(c)]);
          norm2[j] += (r == c ? 1.0 : 2.0) * x * x;
        }
    }
  }
  std::vector<int> sexp(nv, 0);
  for (std::size_t j = 1; j < nv; ++j)
    if (renum[j] && norm2[j] > 0) sexp[j] = static_cast<int>(std::lround(-0.5 * std::log2(norm2[j])));
  // The variables SDPA solves in, w = T w': the scaled F_j (j = 1..m) made orthonormal for the Gram inner product
  // sum_b <F_bi, F_bj> -- SDPA's first Schur complement -- by T = L^{-T} with M = L L^T, in double-double from the
  // exact matrices (measured SU(3) L10: the scaled F_j's Gram matrix singular to double precision, eigenvalue ratio
  // -2.7e-16, SDPA-DD stalls in noINFO; L8 / L9 ratio 1e-7, SU(2) L11 1.5e-2). The optimal value is unchanged; F_0
  // and the objective's constant stay. The input carries 32 significant digits (double-double).
  out.variables = m, out.blocks = static_cast<std::int64_t>(live.size());
  const std::size_t mm = static_cast<std::size_t>(m);
  std::vector<std::size_t> jof(mm + 1, 0);  // SDPA variable -> j
  for (std::size_t j = 1; j < nv; ++j)
    if (renum[j]) jof[static_cast<std::size_t>(renum[j])] = j;
  // per live block: the current exact matrices, scaled, as double-double: (m + 1) x Ec entries (r <= c), constant first
  std::vector<std::vector<DD>> Fq(live.size());
  {
    ZVec fixed;
    fixed_points(Fo, kFixOutput, fixed);
    parallel_for(live.size(), threads, [&](std::size_t o) {
      Blk& B = blocks[live[o]];
      ZVec T;
      std::vector<ulong> Tp;
      fmpz_t DS;
      fmpz_init(DS);
      stream_block(B, Fo, fixed, mp, T, Tp, DS);
      const std::size_t E = static_cast<std::size_t>(B.n0) * static_cast<std::size_t>(B.n0 + 1) / 2;
      const std::size_t Ec = static_cast<std::size_t>(B.k) * static_cast<std::size_t>(B.k + 1) / 2;
      const slong s = static_cast<slong>(B.sel.size());
      Fq[o].assign((mm + 1) * Ec, DD{});
      QMat M(s, s), C(B.k, B.k);
      for (std::size_t jj = 0; jj <= mm; ++jj) {
        const std::size_t j = jj ? jof[jj] : 0;
        for (slong a = 0; a < s; ++a)
          for (slong c = a; c < s; ++c) {
            const slong ra = B.sel[static_cast<std::size_t>(a)], rc = B.sel[static_cast<std::size_t>(c)];
            const std::size_t at = j * E + tri(static_cast<std::int32_t>(std::min(ra, rc)), static_cast<std::int32_t>(std::max(ra, rc)));
            fmpq_set_fmpz_frac(fmpq_mat_entry(M.a, a, c), &T.v[at], DS);
            fmpq_div_2exp(fmpq_mat_entry(M.a, a, c), fmpq_mat_entry(M.a, a, c), kFixOutput);
            fmpq_set(fmpq_mat_entry(M.a, c, a), fmpq_mat_entry(M.a, a, c));
          }
        const fmpq_mat_struct* cur = M.a;
        if (B.P) {
          QMat Pt(B.k, s), Tm2(B.k, s);
          fmpq_mat_transpose(Pt.a, B.P->a);
          fmpq_mat_mul(Tm2.a, Pt.a, M.a);
          fmpq_mat_mul(C.a, Tm2.a, B.P->a);
          cur = C.a;
        }
        std::size_t e = 0;
        for (slong r = 0; r < B.k; ++r)
          for (slong c = r; c < B.k; ++c, ++e) {
            const fmpq* x = fmpq_mat_entry(cur, r, c);
            if (fmpq_is_zero(x)) continue;
            const int ex = dexp[live[o]][static_cast<std::size_t>(r)] + dexp[live[o]][static_cast<std::size_t>(c)] + (jj ? sexp[j] : 0);
            Fq[o][jj * Ec + e] = dd_ldexp(dd_of(x), ex);
          }
      }
      fmpz_clear(DS);
    });
  }
  // M = the sum over the blocks' entries (off-diagonal ones twice) of F_i F_j, i, j = 1..m
  const bool ortho = orth || scanning;  // a scan solves in the orthonormal frame from the start (its every angle)
  std::vector<DD> Mg(ortho ? mm * mm : 0, DD{});
  if (ortho) {
    std::mutex mu;
    parallel_for(live.size(), threads, [&](std::size_t o) {
      const slong k = blocks[live[o]].k;
      const std::size_t Ec = static_cast<std::size_t>(k) * static_cast<std::size_t>(k + 1) / 2;
      std::vector<DD> part(mm * mm, DD{});
      std::vector<std::size_t> nz;
      std::size_t e = 0;
      for (slong r = 0; r < k; ++r)
        for (slong c = r; c < k; ++c, ++e) {
          const double w = r == c ? 1.0 : 2.0;
          nz.clear();
          for (std::size_t a = 0; a < mm; ++a)
            if (Fq[o][(a + 1) * Ec + e].hi != 0.0) nz.push_back(a);
          for (const std::size_t a : nz) {
            const DD wa = {Fq[o][(a + 1) * Ec + e].hi * w, Fq[o][(a + 1) * Ec + e].lo * w};
            for (const std::size_t a2 : nz)
              if (a2 >= a) part[a * mm + a2] = dd_add(part[a * mm + a2], dd_mul(wa, Fq[o][(a2 + 1) * Ec + e]));
          }
        }
      std::lock_guard<std::mutex> g(mu);
      for (std::size_t a = 0; a < mm; ++a)
        for (std::size_t a2 = a; a2 < mm; ++a2) Mg[a * mm + a2] = dd_add(Mg[a * mm + a2], part[a * mm + a2]);
    });
    for (std::size_t a = 0; a < mm; ++a)
      for (std::size_t a2 = 0; a2 < a; ++a2) Mg[a * mm + a2] = Mg[a2 * mm + a];
  }
  // Cholesky M = L L^T (the pivots' ratio: the conditioning SDPA starts from), then T = L^{-T} (upper triangular)
  std::vector<DD> Lc(ortho ? mm * mm : 0, DD{}), Tm(mm * mm, DD{});
  for (std::size_t a = 0; a < mm; ++a) Tm[a * mm + a] = DD{1, 0};  // the identity unless orthonormalized
  if (ortho) {
    double pmin = 1e300, pmax = 0;
    for (std::size_t j = 0; j < mm; ++j) {
      DD sjj = Mg[j * mm + j];
      for (std::size_t k2 = 0; k2 < j; ++k2) sjj = dd_add(sjj, dd_neg(dd_mul(Lc[j * mm + k2], Lc[j * mm + k2])));
      if (!(sjj.hi > 0)) throw std::runtime_error("solve: the scaled matrices' Gram matrix is not positive definite (a lineality left)");
      pmin = std::min(pmin, sjj.hi), pmax = std::max(pmax, sjj.hi);
      const DD ljj = dd_sqrt(sjj);
      Lc[j * mm + j] = ljj;
      for (std::size_t i = j + 1; i < mm; ++i) {
        DD s2 = Mg[i * mm + j];
        for (std::size_t k2 = 0; k2 < j; ++k2) s2 = dd_add(s2, dd_neg(dd_mul(Lc[i * mm + k2], Lc[j * mm + k2])));
        Lc[i * mm + j] = dd_div(s2, ljj);
      }
    }
    for (std::size_t col = 0; col < mm; ++col)
      for (std::size_t i = col + 1; i-- > 0;) {
        DD s2 = i == col ? DD{1, 0} : DD{0, 0};
        for (std::size_t k2 = i + 1; k2 <= col; ++k2) s2 = dd_add(s2, dd_neg(dd_mul(Lc[k2 * mm + i], Tm[k2 * mm + col])));
        Tm[i * mm + col] = dd_div(s2, Lc[i * mm + i]);
      }
    char buf[160];
    std::snprintf(buf, sizeof buf, "conditioning: the scaled F_j's Gram matrix, Cholesky pivots %.3e .. %.3e (ratio %.3e); SDPA solves in w = T w'", pmin, pmax, pmax > 0 ? pmin / pmax : 0.0);
    note(buf);
  }
  // the objective line for c over the free variables: SDPA minimizes, so a max objective is negated; scaled, then
  // c' = T^T c in the variables SDPA solves in
  const auto objective_line = [&](const std::vector<exact::Rational>& c, bool max_sense) {
    std::vector<DD> cs(mm);
    for (std::size_t a = 0; a < mm; ++a) {
      exact::Rational cj = c[jof[a + 1]];
      if (max_sense) cj = -cj;
      cs[a] = dd_ldexp(dd_of(cj.get()), sexp[jof[a + 1]]);
    }
    std::string line;
    for (std::size_t jp = 0; jp < mm; ++jp) {
      DD v{0, 0};
      for (std::size_t a = 0; a <= jp; ++a) v = dd_add(v, dd_mul(cs[a], Tm[a * mm + jp]));
      if (jp) line += ' ';
      line += v.hi == 0.0 ? std::string(1, '0') : dd_decimal(v, 32);
    }
    return line + '\n';
  };
  std::string scan_head, scan_body;  // a scan's inputs without their objective line
  {
    std::vector<std::string> body(live.size());
    std::vector<std::int64_t> count(live.size(), 0);
    parallel_for(live.size(), threads, [&](std::size_t o) {
      const slong k = blocks[live[o]].k;
      const std::size_t Ec = static_cast<std::size_t>(k) * static_cast<std::size_t>(k + 1) / 2;
      std::string& txt = body[o];
      std::vector<std::size_t> nz;
      std::size_t e = 0;
      for (slong r = 0; r < k; ++r)
        for (slong c = r; c < k; ++c, ++e) {
          // SDPA: X = sum_j F_j w_j - F_0, so F_0 is minus the constant
          const DD f0 = Fq[o][e];
          if (f0.hi != 0.0) {
            txt += "0 " + std::to_string(o + 1) + ' ' + std::to_string(r + 1) + ' ' + std::to_string(c + 1) + ' ' + dd_decimal(dd_neg(f0), 32) + '\n';
            ++count[o];
          }
          nz.clear();
          for (std::size_t a = 0; a < mm; ++a)
            if (Fq[o][(a + 1) * Ec + e].hi != 0.0) nz.push_back(a);
          if (nz.empty()) continue;
          if (!ortho) {  // the free variables themselves
            for (const std::size_t a : nz) {
              txt += std::to_string(a + 1) + ' ' + std::to_string(o + 1) + ' ' + std::to_string(r + 1) + ' ' + std::to_string(c + 1) + ' ' + dd_decimal(Fq[o][(a + 1) * Ec + e], 32) + '\n';
              ++count[o];
            }
            continue;
          }
          for (std::size_t jp = nz.front(); jp < mm; ++jp) {  // F'_jp = sum_{i <= jp} F_i T[i][jp]
            DD v{0, 0};
            for (const std::size_t a : nz) {
              if (a > jp) break;
              v = dd_add(v, dd_mul(Fq[o][(a + 1) * Ec + e], Tm[a * mm + jp]));
            }
            if (v.hi == 0.0) continue;
            txt += std::to_string(jp + 1) + ' ' + std::to_string(o + 1) + ' ' + std::to_string(r + 1) + ' ' + std::to_string(c + 1) + ' ' + dd_decimal(v, 32) + '\n';
            ++count[o];
          }
        }
    });
    {  // the SDPA block of each prepared block (diagnosis: a certificate's support read back to sectors)
      std::ofstream mp_out(dir + "/blocks.map");
      for (std::size_t b = 0; b < live.size(); ++b) mp_out << b + 1 << '\t' << live[b] << '\t' << blocks[live[b]].k << '\t' << blocks[live[b]].n0 << '\t' << blocks[live[b]].label << '\n';
      // TEMP diagnosis (2026-10-08 SU(3) L10 face): SDPA variable -> its free key and power-of-two scale (w_j = 2^sexp w'_j)
      std::ofstream vm(dir + "/vars.map");
      for (std::size_t a = 1; a <= mm; ++a) vm << a << '\t' << Fo.key_of_var[jof[a]] << '\t' << sexp[jof[a]] << '\n';
    }
    std::string head = "\"mqm: X = sum_j F_j w_j - F_0, w = T w' the free keys orthonormalized\"\n" + std::to_string(m) + '\n' +
                       std::to_string(live.size()) + '\n';
    for (std::size_t b = 0; b < live.size(); ++b) {
      if (b) head += ' ';
      head += std::to_string(blocks[live[b]].k);
    }
    head += '\n';
    std::ofstream o(dir + "/problem.dat-s");
    o << head << objective_line(cvec, maximize);
    for (std::size_t b = 0; b < live.size(); ++b) o << body[b], out.triplets += count[b];
    if (scanning) {  // the angles' inputs: this head and body, each with its own objective line
      scan_head = std::move(head);
      for (std::size_t b = 0; b < live.size(); ++b) scan_body += body[b];
    }
  }
  out.seconds_write = since(tw);
  // TEMP diagnosis (2026-10-08): MQM_SOLVE_STOP_AFTER_WRITE=1 stops after the first write (all reductions, free keys as
  // variables, no orthonormal frame): problem.dat-s, blocks.map and vars.map are left for an outside analysis
  if (in.kernels_only || (!orth && std::getenv("MQM_SOLVE_STOP_AFTER_WRITE"))) {
    out.status = "written";
    return out;
  }
  note("write: " + std::to_string(out.triplets) + " triplets, " + std::to_string(out.variables) + " variables, " + std::to_string(out.blocks) + " blocks, " + std::to_string(out.seconds_write) + " s");
  // the objective's constant: a bound from any SDPA dual (a partial one too) is c_0 - objValDual (max) or c_0 + objValDual
  note("objective constant c_0 = " + decimal(cvec[0], 30) + (maximize ? " (max: bound = c_0 - objValDual)" : " (min: bound = c_0 + objValDual)"));
  // TEMP (2026-11-23): MQM_SOLVE_EXACT_DIGITS=D also writes problem_exact.dat-s, the same reduced SDP in the
  // scaled free keys (no orthonormal frame: a multiprecision solver needs none) from the EXACT matrices, every value
  // correctly rounded to D significant digits, for the GPU SDPB's SDPA front end at 200+ bits; objective_constant.txt holds
  // c_0 to D digits and the sense. MQM_SOLVE_EXTERNAL=1 stops the step there (no SDPA-DD run).
  // (2026-11-24) MQM_SCAN_EXPORT=1 in a scan: the same exact write once (the scan's reductions, valid for
  // every direction), plus objective_x.txt and objective_y.txt -- each observable's constant c0 and its objective line in
  // the same scaled variables, unnegated -- so an outside solver (GPU SDPB) runs each direction: max a x + b y is SDPA's
  // min of -(a c_x + b c_y) . w, bound a c0_x + b c0_y - objValDual
  if (const char* xd = std::getenv("MQM_SOLVE_EXACT_DIGITS"); xd && (!scanning || std::getenv("MQM_SCAN_EXPORT"))) {
    const int digits = std::max(20, std::atoi(xd));
    const auto tx = std::chrono::steady_clock::now();
    ZVec fixed;
    fixed_points(Fo, kFixOutput, fixed);
    std::vector<std::string> body(live.size());
    std::vector<std::int64_t> count(live.size(), 0);
    parallel_for(live.size(), threads, [&](std::size_t o) {
      Blk& B = blocks[live[o]];
      ZVec T;
      std::vector<ulong> Tp;
      fmpz_t DS;
      fmpz_init(DS);
      stream_block(B, Fo, fixed, mp, T, Tp, DS);
      const std::size_t E = static_cast<std::size_t>(B.n0) * static_cast<std::size_t>(B.n0 + 1) / 2;
      const slong s = static_cast<slong>(B.sel.size());
      QMat M(s, s), C(B.k, B.k);
      fmpq_t y;
      fmpq_init(y);
      std::string& txt = body[o];
      for (std::size_t jj = 0; jj <= mm; ++jj) {
        const std::size_t j = jj ? jof[jj] : 0;
        for (slong a = 0; a < s; ++a)
          for (slong c = a; c < s; ++c) {
            const slong ra = B.sel[static_cast<std::size_t>(a)], rc = B.sel[static_cast<std::size_t>(c)];
            const std::size_t at = j * E + tri(static_cast<std::int32_t>(std::min(ra, rc)), static_cast<std::int32_t>(std::max(ra, rc)));
            fmpq_set_fmpz_frac(fmpq_mat_entry(M.a, a, c), &T.v[at], DS);
            fmpq_div_2exp(fmpq_mat_entry(M.a, a, c), fmpq_mat_entry(M.a, a, c), kFixOutput);
            fmpq_set(fmpq_mat_entry(M.a, c, a), fmpq_mat_entry(M.a, a, c));
          }
        const fmpq_mat_struct* cur = M.a;
        if (B.P) {
          QMat Pt(B.k, s), Tm2(B.k, s);
          fmpq_mat_transpose(Pt.a, B.P->a);
          fmpq_mat_mul(Tm2.a, Pt.a, M.a);
          fmpq_mat_mul(C.a, Tm2.a, B.P->a);
          cur = C.a;
        }
        for (slong r = 0; r < B.k; ++r)
          for (slong c = r; c < B.k; ++c) {
            const fmpq* x = fmpq_mat_entry(cur, r, c);
            if (fmpq_is_zero(x)) continue;
            const int ex = dexp[live[o]][static_cast<std::size_t>(r)] + dexp[live[o]][static_cast<std::size_t>(c)] + (jj ? sexp[j] : 0);
            if (ex >= 0) fmpq_mul_2exp(y, x, static_cast<ulong>(ex));
            else fmpq_div_2exp(y, x, static_cast<ulong>(-ex));
            if (!jj) fmpq_neg(y, y);  // SDPA: X = sum_j F_j w_j - F_0, so F_0 is minus the constant
            txt += std::to_string(jj) + ' ' + std::to_string(o + 1) + ' ' + std::to_string(r + 1) + ' ' + std::to_string(c + 1) + ' ' + decimal(y, digits) + '\n';
            ++count[o];
          }
      }
      fmpq_clear(y);
      fmpz_clear(DS);
    });
    std::string head = "\"mqm: X = sum_j F_j w_j - F_0, w the scaled free keys (vars.map), exact to " + std::to_string(digits) + " digits\"\n" +
                       std::to_string(m) + '\n' + std::to_string(live.size()) + '\n';
    for (std::size_t b = 0; b < live.size(); ++b) head += (b ? " " : "") + std::to_string(blocks[live[b]].k);
    head += '\n';
    std::string cl;
    for (std::size_t a = 0; a < mm; ++a) {
      exact::Rational cj = cvec[jof[a + 1]];
      if (maximize) cj = -cj;
      fmpq_t z;
      fmpq_init(z);
      if (sexp[jof[a + 1]] >= 0) fmpq_mul_2exp(z, cj.get(), static_cast<ulong>(sexp[jof[a + 1]]));
      else fmpq_div_2exp(z, cj.get(), static_cast<ulong>(-sexp[jof[a + 1]]));
      cl += (a ? " " : "") + decimal(z, digits);
      fmpq_clear(z);
    }
    std::int64_t nx = 0;
    {
      std::ofstream ox(dir + "/problem_exact.dat-s");
      ox << head << cl << '\n';
      for (std::size_t b = 0; b < live.size(); ++b) ox << body[b], nx += count[b];
    }
    {
      std::ofstream oc(dir + "/objective_constant.txt");
      oc << "c0 " << decimal(cvec[0], digits) << "\nsense " << (maximize ? "max" : "min")
         << "\nbound " << (maximize ? "c0 - objValDual" : "c0 + objValDual") << '\n';
    }
    if (scanning) {
      const auto obj_line = [&](const std::vector<exact::Rational>& v) {
        std::string l2;
        for (std::size_t a = 0; a < mm; ++a) {
          fmpq_t z;
          fmpq_init(z);
          if (sexp[jof[a + 1]] >= 0) fmpq_mul_2exp(z, v[jof[a + 1]].get(), static_cast<ulong>(sexp[jof[a + 1]]));
          else fmpq_div_2exp(z, v[jof[a + 1]].get(), static_cast<ulong>(-sexp[jof[a + 1]]));
          l2 += (a ? " " : "") + decimal(z, digits);
          fmpq_clear(z);
        }
        return l2;
      };
      for (const auto& [name, vec] : {std::pair<std::string, const std::vector<exact::Rational>*>{"x", &cx}, {"y", &cy}}) {
        std::ofstream oo(dir + "/objective_" + name + ".txt");
        oo << "c0 " << decimal((*vec)[0], digits) << '\n' << obj_line(*vec) << '\n';
      }
      note("exact write: objective_x.txt (" + in.scan.x_name + "), objective_y.txt (" + in.scan.y_name + ") for an outside scan");
    }
    note("exact write: problem_exact.dat-s, " + std::to_string(nx) + " triplets to " + std::to_string(digits) + " digits, " +
         std::to_string(since(tx)) + " s");
    if (std::getenv("MQM_SOLVE_EXTERNAL")) {
      out.seconds_form = since(t0);
      out.status = "written";
      return out;
    }
  }
  out.seconds_form = since(t0);
  if (scanning) {
    // ---- the support scan (Input::scan): the input written above serves every direction; per direction its objective
    // line, max a x + b y with a = cos(t) / sx, b = sin(t) / sy as exact dyadic rationals (2^-40), the ladder, and its
    // line appended to the cache when done (directions there are not solved again). A direction is K / N of a turn,
    // N = angles * 2^depth: first the uniform angles, then the refinement rounds (Scan::refine_*), which add directions
    // evenly in angle between two neighbouring bounded directions whose piece of boundary is not resolved. In the plane
    // (x / sx, y / sy) the two support lines meet at the outer vertex V; the true boundary between them runs inside the
    // triangle of V and the two touching points (each touching point lies on its line's face, at least as far from V as
    // the face's end, so the chord bounds the boundary from inside whatever point SDPA returns): a piece is resolved when V
    // is within refine_gap of the chord and both touching points within refine_len of V. A direction whose other
    // neighbour is unbounded has an edge running off to infinity, its touching point anywhere on it: that side's length
    // is not measured (its gap still is: the chord to a far point bounds it from above).
    const int n = in.scan.angles;
    const int depth = in.scan.refine_rounds > 0 ? std::max(0, std::min(in.scan.refine_depth, 20)) : 0;
    const long N = static_cast<long>(n) << depth;
    const double two_pi = 2.0 * 3.14159265358979323846;
    const auto tsc = Clock::now();
    const auto field = [](const std::string& line, const std::string& name) {
      std::string needle(1, '"');  // "name": (built: no adjacent literals)
      needle += name, needle += '"', needle += ':', needle += ' ';
      const std::size_t at = line.find(needle);
      if (at == std::string::npos) return std::string();
      std::size_t s = at + name.size() + 4, e = s;
      if (s < line.size() && line[s] == '"') e = line.find('"', ++s);
      else e = line.find_first_of(",}", s);
      return line.substr(s, e == std::string::npos ? std::string::npos : e - s);
    };
    std::map<long, ScanPoint> got;  // by K
    std::mutex gm;
    if (!in.scan.cache.empty()) {
      std::ifstream cf(in.scan.cache);
      for (std::string line; std::getline(cf, line);) {
        // a line of any angle count whose direction is on this scan's grid (k' N / n' whole) at the same scales: a
        // refinement (uniform 4 -> 8 -> 16, or the adaptive rounds) solves the new directions only
        const std::string ks = field(line, "k"), ns = field(line, "angles");
        if (ks.empty() || ns.empty()) continue;
        const long k1 = std::stol(ks), n1 = std::stol(ns);
        const std::string lsx = field(line, "sx"), lsy = field(line, "sy");
        const double fsx = lsx.empty() ? 1.0 : std::strtod(lsx.c_str(), nullptr), fsy = lsy.empty() ? 1.0 : std::strtod(lsy.c_str(), nullptr);
        if (n1 <= 0 || (k1 * N) % n1 != 0 || fsx != in.scan.sx || fsy != in.scan.sy) continue;
        const long K = k1 * N / n1;
        if (K < 0 || K >= N) continue;
        ScanPoint p;
        const long g = std::gcd(K, N);
        p.k = K / g, p.angles = N / g, p.cached = true;
        p.theta = std::strtod(field(line, "theta").c_str(), nullptr), p.phase = field(line, "phase"), p.solver = field(line, "solver");
        p.primal = field(line, "primal"), p.dual = field(line, "dual");
        p.bound = std::strtod(field(line, "bound").c_str(), nullptr);
        p.x = std::strtod(field(line, "x").c_str(), nullptr), p.y = std::strtod(field(line, "y").c_str(), nullptr);
        p.seconds = std::strtod(field(line, "seconds").c_str(), nullptr);
        got[K] = p;
      }
    }
    std::size_t on_grid = 0;
    for (const auto& [K, p] : got) on_grid += (K % (1L << depth)) == 0;
    {
      std::string msg = "scan: " + std::to_string(n) + " angles of max cos(t) " + in.scan.x_name + " + sin(t) " + in.scan.y_name + ", " +
                        std::to_string(on_grid) + " read from the cache";
      if (depth > 0) {
        char t[160];
        std::snprintf(t, sizeof t, ", then up to %d refinement rounds (gap %.3g, length %.3g, grid %ld; %zu refined directions cached)", in.scan.refine_rounds,
                      in.scan.refine_gap, in.scan.refine_len, N, got.size() - on_grid);
        msg += t;
      }
      note(msg + ", " + std::to_string(std::max(1, std::min(in.scan.workers, n))) + " SDPA processes at a time");
    }
    const auto dyadic = [](double v) { return exact::Rational(static_cast<long>(std::llround(std::ldexp(v, 40))), 1L << 40); };
    const std::vector<std::pair<double, double>> rungs = {{1e-20, 1e2}, {1e-15, 1e2}, {1e-12, 1e2}, {1e-10, 1e2}, {1e-20, 1e4}};
    std::ofstream cache_out;
    if (!in.scan.cache.empty()) cache_out.open(in.scan.cache, std::ios::app);
    std::size_t solved = got.size();
    // the directions Ks not yet in `got`, each an SDPA run, min(workers, |Ks|) at a time (each with its share of the threads)
    const auto run_dirs = [&](const std::vector<long>& Ks) {
      const int nw = std::max(1, std::min(in.scan.workers, static_cast<int>(Ks.size())));
      const int per = std::max(1, threads / nw);  // OpenMP threads of each SDPA
      std::atomic<std::size_t> next{0};
      std::vector<std::thread> pool;
      for (int w = 0; w < nw; ++w)
        pool.emplace_back([&]() {
          for (std::size_t i; (i = next++) < Ks.size();) {
            const long K = Ks[i];
            {
              const std::lock_guard<std::mutex> g(gm);
              if (got.count(K)) continue;
            }
            const long gk = std::gcd(K, N), kr = K / gk, nr = N / gk;
            const double th = two_pi * static_cast<double>(kr) / static_cast<double>(nr);
            const exact::Rational a = dyadic(std::cos(th) / in.scan.sx), b = dyadic(std::sin(th) / in.scan.sy);
            std::vector<exact::Rational> c(nv);
            for (std::size_t j = 0; j < nv; ++j) c[j] = a * cx[j] + b * cy[j];
            const std::string sub = dir + "/scan_" + std::to_string(kr) + "_" + std::to_string(nr);
            std::filesystem::create_directories(sub);
            {
              std::ofstream f(sub + "/problem.dat-s");
              f << scan_head << objective_line(c, true) << scan_body;
            }
            ScanPoint p;
            p.k = kr, p.angles = nr, p.theta = th;
            std::string text;
            const auto ta = Clock::now();
            const auto settled = [](const std::string& ph) {
              return ph == "pdOPT" || ph == "pUNBD" || ph == "pFEAS_dINF" || ph == "pINF_dFEAS" || ph == "dUNBD" || ph == "pdINF";
            };
            const bool has_fallback = !in.scan.fallback_binary.empty();
            // (g9) with MQM_SOLVE_PARAM every rung has the same parameters, so one rung: the others repeat it
            const std::size_t nrungs = std::getenv("MQM_SOLVE_PARAM") ? std::size_t{1}
                                     : has_fallback ? std::min<std::size_t>(rungs.size(), static_cast<std::size_t>(std::max(0, in.scan.dd_rungs))) : rungs.size();
            for (std::size_t r = 0; r < nrungs; ++r) {
              const auto tr0 = Clock::now();
              write_param(sub + "/param.sdpa", 300, rungs[r].first, rungs[r].second);
              //  MQM_SOLVE_PARAM=FILE in a scan too: every rung with FILE's parameters (SU(3) L10: the old
              // engine's scan.param, epsilonStar 1e-7, settles where epsilonStar 1e-20 ends pFEAS)
              if (const char* pf = std::getenv("MQM_SOLVE_PARAM"))
                std::filesystem::copy_file(pf, sub + "/param.sdpa", std::filesystem::copy_options::overwrite_existing);
              run_process({binary, "-ds", sub + "/problem.dat-s", "-o", sub + "/problem.out", "-p", sub + "/param.sdpa"}, sub + "/stdout.txt", per);
              text = read_text(sub + "/stdout.txt") + '\n' + read_text(sub + "/problem.out");
              p.phase = last_match(text, R"(phase\.value\s*=\s*([A-Za-z_]+))");
              {  // each rung's outcome (which rung settles a direction, or how each fails)
                char m[256];
                std::snprintf(m, sizeof m, "scan: angle %ld of %ld: rung %zu (epsilonStar %.0e, lambdaStar %.0e): %s after %s iterations, relative gap %s, %.1f s", kr, nr,
                              r + 1, rungs[r].first, rungs[r].second, p.phase.c_str(), last_match(text, R"(Iteration\s*=\s*([0-9]+))").c_str(),
                              last_match(text, R"(relative gap\s*=\s*([+-]?[0-9.eE+-]+))").c_str(), since(tr0));
                // the last iterate's objectives too (a fallback run in this directory overwrites the rung's files)
                note(std::string(m) + ", objValPrimal " + last_match(text, R"(objValPrimal\s*=\s*([+-]?[0-9.eE+-]+))") + ", objValDual " +
                     last_match(text, R"(objValDual\s*=\s*([+-]?[0-9.eE+-]+))"));
              }
              if (settled(p.phase)) break;
            }
            if (!settled(p.phase) && has_fallback) {  // the other build, the first rung
              write_param(sub + "/param.sdpa", 300, in.scan.fallback_eps, rungs[0].second);
              run_process({in.scan.fallback_binary, "-ds", sub + "/problem.dat-s", "-o", sub + "/problem.out", "-p", sub + "/param.sdpa"}, sub + "/stdout.txt", per);
              text = read_text(sub + "/stdout.txt") + '\n' + read_text(sub + "/problem.out");
              p.phase = last_match(text, R"(phase\.value\s*=\s*([A-Za-z_]+))");
              p.solver = "fallback";
              note("scan: angle " + std::to_string(kr) + " of " + std::to_string(nr) + ": fallback: " + p.phase + " after " +
                   last_match(text, R"(Iteration\s*=\s*([0-9]+))") + " iterations, relative gap " + last_match(text, R"(relative gap\s*=\s*([+-]?[0-9.eE+-]+))") +
                   ", objValPrimal " + last_match(text, R"(objValPrimal\s*=\s*([+-]?[0-9.eE+-]+))") + ", objValDual " +
                   last_match(text, R"(objValDual\s*=\s*([+-]?[0-9.eE+-]+))"));
            }
            p.seconds = since(ta);
            p.primal = last_match(text, R"(objValPrimal\s*=\s*([+-]?[0-9.eE+-]+))");
            p.dual = last_match(text, R"(objValDual\s*=\s*([+-]?[0-9.eE+-]+))");
            p.bound = fmpq_get_d(c[0].get()) - std::strtod(p.dual.c_str(), nullptr);  // max: c_0 - objValDual
            // the observables at SDPA's primal point (w = T w', scaled back): where the support line touches
            const std::vector<double> xs = x_vector(text, mm);
            double px = fmpq_get_d(cx[0].get()), py = fmpq_get_d(cy[0].get());
            for (std::size_t a2 = 0; a2 < mm; ++a2) {
              double v = 0;
              for (std::size_t jp = a2; jp < mm; ++jp) v += Tm[a2 * mm + jp].hi * xs[jp];
              const std::size_t j = jof[a2 + 1];
              const double wj = std::ldexp(v, sexp[j]);
              px += fmpq_get_d(cx[j].get()) * wj, py += fmpq_get_d(cy[j].get()) * wj;
            }
            p.x = px, p.y = py;
            if (!std::getenv("MQM_SCAN_KEEP")) std::filesystem::remove_all(sub);  // the input's size per direction; its line holds the result
            const std::lock_guard<std::mutex> g(gm);
            got[K] = p;
            ++solved;
            if (cache_out) {  // one JSON line (built from pieces: no adjacent literals in engine code)
              const auto num = [](double v) {
                char t[40];
                std::snprintf(t, sizeof t, "%.17g", v);
                return std::string(t);
              };
              const std::string q(1, '"');
              const auto kv = [&](const std::string& name, const std::string& v, bool text) { return q + name + q + ": " + (text ? q + v + q : v); };
              cache_out << '{' << kv("k", std::to_string(kr), false) << ", " << kv("angles", std::to_string(nr), false) << ", " << kv("theta", num(th), false)
                        << ", " << kv("sx", num(in.scan.sx), false) << ", " << kv("sy", num(in.scan.sy), false)
                        << ", " << kv("a", num(fmpq_get_d(a.get())), false) << ", " << kv("b", num(fmpq_get_d(b.get())), false) << ", "
                        << kv("phase", p.phase, true) << ", " << kv("solver", p.solver, true) << ", " << kv("primal", p.primal, true) << ", " << kv("dual", p.dual, true) << ", "
                        << kv("bound", num(p.bound), false) << ", " << kv("x", num(p.x), false) << ", " << kv("y", num(p.y), false) << ", "
                        << kv("seconds", num(p.seconds), false) << "}\n" << std::flush;
            }
            char msg[256];
            std::snprintf(msg, sizeof msg, "scan: angle %ld of %ld (%zu done): %s, bound %.12g, at (%.10g, %.10g), %.1f s", kr, nr, solved,
                          p.phase.c_str(), p.bound, p.x, p.y, p.seconds);
            note(msg);
          }
        });
      for (std::thread& t : pool) t.join();
    };
    {
      std::vector<long> Ks;
      if (in.scan.only.empty())
        for (long j = 0; j < n; ++j) Ks.push_back(j << depth);
      else
        for (const long j : in.scan.only)
          if (j >= 0 && j < n) Ks.push_back(j << depth);
      run_dirs(Ks);
    }
    // the refinement rounds; the last pass only reports what is left
    const auto g3 = [](double v) {
      char t[32];
      std::snprintf(t, sizeof t, "%.3g", v);
      return std::string(t);
    };
    for (int round = 1; depth > 0; ++round) {
      std::vector<std::pair<long, const ScanPoint*>> all;
      for (const auto& [K, p] : got) all.emplace_back(K, &p);
      const std::size_t m = all.size();
      const auto bounded = [](const ScanPoint* p) { return p->phase == "pdOPT"; };
      const auto unsettled = [](const ScanPoint* p) {  // neither a bound nor SDPA's verdict of an unbounded direction
        return p->phase != "pdOPT" && p->phase != "pUNBD" && p->phase != "pdINF" && p->phase != "pFEAS_dINF";
      };
      std::vector<long> add;
      std::size_t open = 0, stuck = 0, unmeasured = 0, outside = 0;
      double worst_gap = 0, worst_len = 0;
      for (std::size_t t = 0; m > 2 && t < m; ++t) {
        const long Ki = all[t].first, Kj = t + 1 < m ? all[t + 1].first : all[0].first + N;
        const ScanPoint* pi = all[t].second;
        const ScanPoint* pj = all[(t + 1) % m].second;
        if (2 * (Kj - Ki) >= N) continue;
        if (bounded(pi) != bounded(pj) && (unsettled(pi) || unsettled(pj))) {
          // a bounded direction next to one without a result (SDPA-DD stalls where the boundary runs off along an
          // asymptote, the optimum not attained): its edge toward it is unresolved while its touching point is in the window
          const ScanPoint* pb = bounded(pi) ? pi : pj;
          const double* bx = in.scan.refine_box;
          if (!std::isfinite(pb->x) || !std::isfinite(pb->y)) {
            ++unmeasured;
            continue;
          }
          if (pb->x < bx[0] || pb->x > bx[1] || pb->y < bx[2] || pb->y > bx[3]) {
            ++outside;
            continue;
          }
          ++open;
          const long parts = std::min<long>(8, Kj - Ki);
          if (parts < 2) {
            ++stuck;
            continue;
          }
          for (long q = 1; q < parts; ++q) add.push_back((Ki + (Kj - Ki) * q / parts) % N);
          continue;
        }
        if (!bounded(pi) || !bounded(pj)) continue;
        const double ti = two_pi * static_cast<double>(Ki) / static_cast<double>(N), tj = two_pi * static_cast<double>(Kj) / static_cast<double>(N);
        const double ci = std::cos(ti), si = std::sin(ti), cj = std::cos(tj), sj = std::sin(tj);
        const double det = ci * sj - cj * si;
        const double Vu = (pi->bound * sj - pj->bound * si) / det, Vv = (ci * pj->bound - cj * pi->bound) / det;
        const double ui = pi->x / in.scan.sx, vi = pi->y / in.scan.sy, uj = pj->x / in.scan.sx, vj = pj->y / in.scan.sy;
        const double du = uj - ui, dv = vj - vi, l2 = du * du + dv * dv;
        const double f = l2 > 0 ? std::clamp(((Vu - ui) * du + (Vv - vi) * dv) / l2, 0.0, 1.0) : 0.0;
        const double gap = std::hypot(Vu - ui - f * du, Vv - vi - f * dv);
        double len = 0;
        if (bounded(all[(t + m - 1) % m].second)) len = std::max(len, std::hypot(ui - Vu, vi - Vv));
        if (bounded(all[(t + 2) % m].second)) len = std::max(len, std::hypot(uj - Vu, vj - Vv));
        if (!std::isfinite(gap) || !std::isfinite(len)) {
          ++unmeasured;
          continue;
        }
        if (gap <= in.scan.refine_gap && len <= in.scan.refine_len) continue;
        {  // outside the window: the bounding box of the touching points and V (the observables' units) misses refine_box
          const double* bx = in.scan.refine_box;
          const double xs3[3] = {ui * in.scan.sx, uj * in.scan.sx, Vu * in.scan.sx}, ys3[3] = {vi * in.scan.sy, vj * in.scan.sy, Vv * in.scan.sy};
          if (*std::max_element(xs3, xs3 + 3) < bx[0] || *std::min_element(xs3, xs3 + 3) > bx[1] || *std::max_element(ys3, ys3 + 3) < bx[2] ||
              *std::min_element(ys3, ys3 + 3) > bx[3]) {
            ++outside;
            continue;
          }
        }
        ++open;
        worst_gap = std::max(worst_gap, gap), worst_len = std::max(worst_len, len);
        // pieces: enough to bring the length under refine_len, and the gap (quadratic in the angle step) under refine_gap
        long parts = static_cast<long>(std::ceil(std::max(len / in.scan.refine_len, std::sqrt(gap / in.scan.refine_gap))));
        parts = std::min(std::min<long>(std::max<long>(parts, 2), 8), Kj - Ki);
        if (parts < 2) {
          ++stuck;
          continue;
        }
        for (long q = 1; q < parts; ++q) add.push_back((Ki + (Kj - Ki) * q / parts) % N);
      }
      std::sort(add.begin(), add.end());
      add.erase(std::unique(add.begin(), add.end()), add.end());
      const bool last = add.empty() || round > in.scan.refine_rounds;
      std::string msg = last ? "scan: refinement done after " + std::to_string(round - 1) + " rounds: " : "scan: refinement round " + std::to_string(round) + ": ";
      msg += std::to_string(open) + " pieces unresolved";
      if (open) msg += " (largest gap " + g3(worst_gap) + ", length " + g3(worst_len) + ")";
      if (stuck) msg += ", " + std::to_string(stuck) + " at the grid's limit";
      if (unmeasured) msg += ", " + std::to_string(unmeasured) + " without touching points";
      if (outside) msg += ", " + std::to_string(outside) + " outside the window";
      if (!last) msg += ", " + std::to_string(add.size()) + " new directions";
      note(msg);
      if (last) break;
      run_dirs(add);
    }
    for (const auto& [K, p] : got) out.scan.push_back(p);
    out.status = "scan";
    out.seconds_solve = since(tsc);
    return out;
  }
  // the ladder: epsilonStar 1e-20, then 1e-15, 1e-12, 1e-10, then lambdaStar 1e4 at 1e-20; the first pdOPT reports.
  // A breakdown of the first rung with the primal drifting (|w| > 1e6: a recession direction the reductions missed --
  // the old engine's SU(3) L10 experience, where only the drift found the last directions) gives d*: its face is
  // identified and accepted exactly (probe_direction on d*), and the problem is reduced, written and solved again.
  const std::vector<std::pair<double, double>> ladder = {{1e-20, 1e2}, {1e-15, 1e2}, {1e-12, 1e2}, {1e-10, 1e2}, {1e-20, 1e4}};
  const auto ts = Clock::now();
  bool redo = false;
  // drift rounds: the first rung only; (g9) with MQM_SOLVE_PARAM also, since every rung repeats it
  const std::size_t rungs = (orth && !std::getenv("MQM_SOLVE_PARAM")) ? ladder.size() : 1;
  for (std::size_t rung = 0; rung < rungs && !redo; ++rung) {
    const auto [eps, lambda] = ladder[rung];
    write_param(dir + "/param.sdpa", 300, eps, lambda);
    // TEMP diagnosis (2026-10-08, SU(3) L10): MQM_SOLVE_PARAM=FILE: SDPA's parameters copied from FILE at every rung (the
    // old engine's L10 scan.param: epsilonStar 1e-7 with epsilonDash 1e-20; write_param sets both to the rung's epsilon)
    if (const char* pf = std::getenv("MQM_SOLVE_PARAM"))
      std::filesystem::copy_file(pf, dir + "/param.sdpa", std::filesystem::copy_options::overwrite_existing);
    const auto ta = Clock::now();
    run_process({binary, "-ds", dir + "/problem.dat-s", "-o", dir + "/problem.out", "-p", dir + "/param.sdpa"}, dir + "/stdout.txt", threads);
    const std::string text = read_text(dir + "/stdout.txt") + '\n' + read_text(dir + "/problem.out");
    Attempt at;
    at.epsilon_star = eps, at.lambda_star = lambda;
    at.phase = last_match(text, R"(phase\.value\s*=\s*([A-Za-z_]+))");
    at.seconds = since(ta);
    out.attempts.push_back(at);
    note("sdpa_dd epsilonStar " + std::to_string(eps) + ": " + at.phase + ", " + std::to_string(at.seconds) + " s");
    out.phase = at.phase;
    out.primal = last_match(text, R"(objValPrimal\s*=\s*([+-]?[0-9.eE+-]+))");
    out.dual = last_match(text, R"(objValDual\s*=\s*([+-]?[0-9.eE+-]+))");
    // a result: optimal, unbounded, or the moment side infeasible (pINF_dFEAS, dUNBD, pdINF: no state in the declared class,
    // numerically -- the old SdpaDDTask's statuses; a proof needs the exact Farkas certificate)
    if (at.phase == "pdOPT" || at.phase == "pUNBD" || at.phase == "pFEAS_dINF" || at.phase == "pINF_dFEAS" || at.phase == "dUNBD" || at.phase == "pdINF") break;
    if (orth || drift_round >= 6) continue;
    const std::vector<double> x = x_vector(text, static_cast<std::size_t>(m));
    double big = 0;
    for (const double v : x) big = std::max(big, std::fabs(v));
    if (!(big > 1e6)) continue;
    std::vector<double> dd(nv, 0.0);
    for (std::size_t a = 0; a < mm; ++a) {  // w = T w' (scaled), then unscaled
      double v = 0;
      for (std::size_t jp = a; jp < mm; ++jp) v += Tm[a * mm + jp].hi * x[jp];
      dd[jof[a + 1]] = std::ldexp(v, sexp[jof[a + 1]]);
    }
    const auto tq = Clock::now();
    ++out.probes;
    const std::vector<exact::Rational> d = probe_direction(blocks, Fo, cvec, active, mp, dir, probe_binary, threads, out.probe_log, &dd);
    out.seconds_probes += since(tq);
    note(out.probe_log.substr(out.probe_log.rfind('\n', out.probe_log.size() - 2) + 1));
    if (d.empty()) continue;
    std::size_t fix = 0;  // the variable fixed to 0: the largest component
    double dbig = -1;
    for (std::size_t j = 1; j < nv; ++j)
      if (!d[j].is_zero() && std::fabs(fmpq_get_d(d[j].get())) > dbig) dbig = std::fabs(fmpq_get_d(d[j].get())), fix = j;
    project_along(d);
    drop_variable(fix);
    ++out.recession_variables, ++out.probe_directions, ++out.drift_directions;
    redo = true;
  }
  out.seconds_solve += since(ts);
  if (redo) continue;
  const bool infeasible_phase = out.phase == "pINF_dFEAS" || out.phase == "dUNBD" || out.phase == "pdINF";
  if (!orth && !(out.phase == "pdOPT" || out.phase == "pUNBD" || out.phase == "pFEAS_dINF" || infeasible_phase)) {
    orth = true;  // the final pass: SDPA in orthonormalized variables, the full ladder
    note("the first rung failed and the drift gave no direction: SDPA again in orthonormalized variables");
    continue;
  }
  out.status = out.phase == "pdOPT" ? "optimal" : (out.phase == "pUNBD" || out.phase == "pFEAS_dINF") ? "unbounded_or_infeasible" : infeasible_phase ? "infeasible" : "unknown";
  if (out.status == "optimal") {
    // SDPA: objValDual = F_0 . Y <= the primal min; the bound on the objective adds the constant (max: signs flipped)
    const double dv = std::strtod(out.dual.c_str(), nullptr);
    const double cst = std::strtod(decimal(cvec[0], 30).c_str(), nullptr);
    out.bound = maximize ? -dv + cst : dv + cst;
  }
  return out;
  }  // the drift rounds
}

}  // namespace mqm::steps::solve
