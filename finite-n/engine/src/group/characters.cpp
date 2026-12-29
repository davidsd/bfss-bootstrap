// Characters (docs/DESIGN.md §4.2, §5.5, §6.3, §7 "characters"): weights, Weyl dimensions and the multiplicity of an
// irreducible representation in a sector.
//
// Method. A sector V_n is a tensor product of symmetric and exterior powers of the letters' representations. With cycle
// types, Sym^n R = sum_mu p_mu[R] / z_mu and Lambda^n R = sum_mu eps_mu p_mu[R] / z_mu, where p_mu[R] is the product of
// the Adams operations psi^(mu_j) of the character of R. R is a tensor product of one primitive representation per
// factor, so p_mu[R] is the tensor product over factors of the factors' own power sums, and the multiplicity of a
// product irreducible representation is
//
//   sum over cycle-type tuples of (prod_L eps n_L!/z) (prod_f m_f(key_f)) / prod_L n_L!,
//
// where m_f is the multiplicity in factor f's torus alone, and key_f is the multiset of (primitive part, cycle length)
// of the tuple. Per factor, the character of a key is kept in the basis of irreducible characters and built one
// (part, cycle length) item at a time by Klimyk's rule: multiplying by a Weyl invariant weight multiset adds each
// weight to each irreducible highest weight, then reflects the sum back to the dominant chamber with a sign. The keys
// form a trie, so keys sharing a prefix share its product. A restricted factor is one such torus whose Weyl group is the
// product of its blocks' Weyl groups.
//
// Exactness. Coefficients are 64-bit with overflow checks and sums are 128-bit with overflow checks; on any overflow
// the whole computation restarts in FLINT integers (the object then stays on that path). Every division by prod n_L!
// is checked to be exact.
#include "group/characters.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unordered_map>

#include <flint/fmpq.h>
#include <flint/fmpz.h>

#include "group/symmetric.h"

namespace mqm::group {

namespace {

using exact::Rational;

// ---------------------------------------------------------------------------------------------------------------------
// Block types and Lie data
// ---------------------------------------------------------------------------------------------------------------------

// The semisimple blocks of a factor. Coordinates of a weight in a block (x):
//   a: A_{n-1}: y_j = e_j - e_n (j < n - 1), rank n - 1;
//   b, d: B_r, D_r: twice the orthogonal coordinates (so that spinor weights are integers);
//   c: C_r: the orthogonal coordinates.
enum class BlockType : char { none, a, b, c, d };

constexpr int kMaxWidth = 40;

BlockType block_type_of_dimension(int d) {  // Spin(d) or SO(d)
  if (d < 3) return BlockType::none;
  return d % 2 == 1 ? BlockType::b : BlockType::d;
}

// The Weyl vector in a block's coordinates.
int rho_of(BlockType t, int r, int j) {
  switch (t) {
    case BlockType::a: return r - j;                // r = n - 1: (n-1, ..., 1), and 0 for the dropped last entry
    case BlockType::b: return 2 * (r - j) - 1;      // twice (r - 1/2, ..., 1/2)
    case BlockType::c: return r - j;
    case BlockType::d: return 2 * (r - 1 - j);      // twice (r - 1, ..., 0)
    case BlockType::none: break;
  }
  return 0;
}

std::vector<int> cartan_matrix(BlockType t, int r) {
  std::vector<int> c(static_cast<std::size_t>(r) * static_cast<std::size_t>(r), 0);
  const auto at = [&](int i, int j) -> int& { return c[static_cast<std::size_t>(i) * static_cast<std::size_t>(r) + static_cast<std::size_t>(j)]; };
  for (int i = 0; i < r; ++i) at(i, i) = 2;
  switch (t) {
    case BlockType::a:
    case BlockType::b:
    case BlockType::c:
      for (int i = 0; i + 1 < r; ++i) {
        at(i, i + 1) = -1;
        at(i + 1, i) = -1;
      }
      if (t == BlockType::b && r >= 2) at(r - 2, r - 1) = -2;  // alpha_r is short: <alpha_{r-1}, alpha_r^vee> = -2
      if (t == BlockType::c && r >= 2) at(r - 1, r - 2) = -2;  // alpha_r is long: <alpha_r, alpha_{r-1}^vee> = -2
      break;
    case BlockType::d:
      for (int i = 0; i + 2 < r; ++i) {
        at(i, i + 1) = -1;
        at(i + 1, i) = -1;
      }
      if (r >= 3) {  // the two end nodes r-1 and r both attach to node r-2
        at(r - 3, r - 1) = -1;
        at(r - 1, r - 3) = -1;
      }
      break;
    case BlockType::none: break;
  }
  return c;
}

struct FactorShape {
  BlockType type = BlockType::none;
  int rank = 0;
  int abelian = 0;
};

FactorShape shape_of(const GroupFactor& g) {
  (void)lie_algebra_dimension(g);  // validates n
  FactorShape s;
  switch (g.type) {
    case GroupType::spin:
    case GroupType::so:
      s.type = block_type_of_dimension(g.n);
      s.rank = g.n >= 3 ? g.n / 2 : 0;
      s.abelian = g.n == 2 ? 1 : 0;
      break;
    case GroupType::su:
    case GroupType::u:
      s.type = g.n >= 2 ? BlockType::a : BlockType::none;
      s.rank = g.n - 1;
      s.abelian = g.type == GroupType::u ? 1 : 0;
      break;
    case GroupType::sp:
      s.type = BlockType::c;
      s.rank = g.n;
      break;
    case GroupType::u1:
      s.abelian = 1;
      break;
  }
  return s;
}

// Block coordinates x (as above) from the Dynkin labels a, and back. The inverse requires the parity conditions that
// weights of representations satisfy; a violation is a logic error.
void dynkin_to_coords(BlockType t, int r, const int* a, int* x) {
  if (r == 0) return;
  switch (t) {
    case BlockType::a:
    case BlockType::c:
      x[r - 1] = a[r - 1];
      for (int j = r - 2; j >= 0; --j) x[j] = x[j + 1] + a[j];
      break;
    case BlockType::b:
      x[r - 1] = a[r - 1];
      for (int j = r - 2; j >= 0; --j) x[j] = x[j + 1] + 2 * a[j];
      break;
    case BlockType::d:
      x[r - 1] = a[r - 1] - a[r - 2];
      x[r - 2] = a[r - 1] + a[r - 2];
      for (int j = r - 3; j >= 0; --j) x[j] = x[j + 1] + 2 * a[j];
      break;
    case BlockType::none: break;
  }
}

void coords_to_dynkin(BlockType t, int r, const int* x, int* a) {
  if (r == 0) return;
  const auto half = [](int v) {
    if (v % 2 != 0) throw std::logic_error("characters: weight violates the parity condition of its factor");
    return v / 2;
  };
  switch (t) {
    case BlockType::a:
      for (int j = 0; j < r; ++j) a[j] = x[j] - (j + 1 < r ? x[j + 1] : 0);
      break;
    case BlockType::c:
      for (int j = 0; j < r; ++j) a[j] = x[j] - (j + 1 < r ? x[j + 1] : 0);
      break;
    case BlockType::b:
      for (int j = 0; j + 1 < r; ++j) a[j] = half(x[j] - x[j + 1]);
      a[r - 1] = x[r - 1];
      break;
    case BlockType::d:
      for (int j = 0; j + 1 < r; ++j) a[j] = half(x[j] - x[j + 1]);
      a[r - 1] = half(x[r - 2] + x[r - 1]);
      break;
    case BlockType::none: break;
  }
}

// ---------------------------------------------------------------------------------------------------------------------
// Weyl's dimension formula (FLINT integers: exact)
// ---------------------------------------------------------------------------------------------------------------------

std::int64_t weyl_dimension(BlockType t, int r, const int* x) {
  if (r == 0 || t == BlockType::none) return 1;
  fmpz_t num, den, f, g;
  fmpz_init_set_ui(num, 1);
  fmpz_init_set_ui(den, 1);
  fmpz_init(f);
  fmpz_init(g);
  std::array<long, kMaxWidth + 1> l{}, p{};
  const int n = t == BlockType::a ? r + 1 : r;
  for (int j = 0; j < n; ++j) {
    const long rho = j < r ? rho_of(t, r, j) : 0;
    p[static_cast<std::size_t>(j)] = rho;
    l[static_cast<std::size_t>(j)] = (j < r ? x[j] : 0) + rho;
  }
  const auto accumulate = [&](const std::array<long, kMaxWidth + 1>& v, fmpz_t acc) {
    for (int i = 0; i < n; ++i) {
      for (int j = i + 1; j < n; ++j) {
        const long vi = v[static_cast<std::size_t>(i)];
        const long vj = v[static_cast<std::size_t>(j)];
        if (t == BlockType::a) {
          fmpz_set_si(f, vi - vj);
        } else {
          fmpz_set_si(f, vi);
          fmpz_mul_si(f, f, vi);
          fmpz_set_si(g, vj);
          fmpz_mul_si(g, g, vj);
          fmpz_sub(f, f, g);
        }
        fmpz_mul(acc, acc, f);
      }
      if (t == BlockType::b || t == BlockType::c) fmpz_mul_si(acc, acc, v[static_cast<std::size_t>(i)]);
    }
  };
  accumulate(l, num);
  accumulate(p, den);
  fmpz_divexact(num, num, den);
  std::int64_t out = 0;
  const bool fits = fmpz_fits_si(num);
  if (fits) out = fmpz_get_si(num);
  fmpz_clear(num);
  fmpz_clear(den);
  fmpz_clear(f);
  fmpz_clear(g);
  if (!fits) throw std::overflow_error("characters: irreducible dimension exceeds 64 bits");
  return out;
}

// ---------------------------------------------------------------------------------------------------------------------
// Weights of the primitive representations (orthogonal coordinates)
// ---------------------------------------------------------------------------------------------------------------------

// A weight in orthogonal coordinates: e is twice the rotation weights for Spin(d) and SO(d) (so that spinor weights are
// integers), the plain coordinates for Sp(n), and the n diagonal entries for SU(n) and U(n); q is the charge under the
// centre of U(n) or under U(1).
struct Prim {
  std::vector<int> e;
  Rational q;
  std::int64_t mult = 1;
};

bool is_orthogonal(const GroupFactor& g) { return g.type == GroupType::spin || g.type == GroupType::so; }

std::vector<Prim> primitive_weights(const GroupFactor& g, RepKind kind, const Rational& charge) {
  const int dim = dimension(g, kind);  // throws std::invalid_argument for a kind the group lacks
  std::vector<Prim> out;
  const auto add = [&](std::vector<int> e, std::int64_t mult, Rational q = Rational(0)) {
    Prim p;
    p.e = std::move(e);
    p.q = std::move(q);
    p.mult = mult;
    out.push_back(std::move(p));
  };
  const auto unit = [](int len, int i, int v) {
    std::vector<int> e(static_cast<std::size_t>(len), 0);
    e[static_cast<std::size_t>(i)] = v;
    return e;
  };
  if (is_orthogonal(g)) {
    const int r = g.n / 2;
    const bool odd = g.n % 2 == 1;
    const auto zero = std::vector<int>(static_cast<std::size_t>(r), 0);
    switch (kind) {
      case RepKind::vector:
      case RepKind::fundamental:
      case RepKind::antifundamental:
        for (int i = 0; i < r; ++i) {
          add(unit(r, i, 2), 1);
          add(unit(r, i, -2), 1);
        }
        if (odd) add(zero, 1);
        break;
      case RepKind::spinor:
      case RepKind::spinor_plus:
      case RepKind::spinor_minus: {
        if (r > 24) throw std::invalid_argument("characters: spinor weights of Spin(d) with this d are not supported");
        (void)dim;
        const std::int64_t mult = dimension(g, RepKind::spinor) / (std::int64_t{1} << r);
        // The orientation of tensor/clifford.h is the product of the plane generators 2 Sigma^{2k-1,2k}, with eigenvalue
        // i s_k (s_k = +-1) on a weight whose k-th coordinate is s_k / 2: i^r prod s_k. For d a multiple of 4 (r even),
        // the + half (orientation +1) has prod s_k = (-1)^(r/2).
        for (std::uint32_t bits = 0; bits < (std::uint32_t{1} << r); ++bits) {
          std::vector<int> e(static_cast<std::size_t>(r));
          int product = 1;
          for (int i = 0; i < r; ++i) {
            const int s = ((bits >> i) & 1u) != 0 ? -1 : 1;
            e[static_cast<std::size_t>(i)] = s;
            product *= s;
          }
          if (kind != RepKind::spinor) {
            const int want = (r / 2) % 2 == 0 ? 1 : -1;
            if ((kind == RepKind::spinor_plus) != (product == want)) continue;
          }
          add(std::move(e), mult);
        }
        break;
      }
      case RepKind::adjoint:
        for (int i = 0; i < r; ++i) {
          for (int j = i + 1; j < r; ++j) {
            for (int si = -1; si <= 1; si += 2) {
              for (int sj = -1; sj <= 1; sj += 2) {
                std::vector<int> e(static_cast<std::size_t>(r), 0);
                e[static_cast<std::size_t>(i)] = 2 * si;
                e[static_cast<std::size_t>(j)] = 2 * sj;
                add(std::move(e), 1);
              }
            }
          }
          if (odd) {
            add(unit(r, i, 2), 1);
            add(unit(r, i, -2), 1);
          }
        }
        if (r > 0) add(zero, r);
        break;
      case RepKind::commutant:
        if (dim > 0) add(zero, dim);
        break;
      case RepKind::charge: break;  // dimension() has thrown
    }
    return out;
  }
  switch (g.type) {
    case GroupType::su:
    case GroupType::u: {
      const int n = g.n;
      const bool u = g.type == GroupType::u;
      switch (kind) {
        case RepKind::fundamental:
          for (int i = 0; i < n; ++i) add(unit(n, i, 1), 1, Rational(u ? 1 : 0));
          break;
        case RepKind::antifundamental:
          for (int i = 0; i < n; ++i) add(unit(n, i, -1), 1, Rational(u ? -1 : 0));
          break;
        case RepKind::adjoint:
          for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) {
              if (i == j) continue;
              std::vector<int> e(static_cast<std::size_t>(n), 0);
              e[static_cast<std::size_t>(i)] = 1;
              e[static_cast<std::size_t>(j)] = -1;
              add(std::move(e), 1);
            }
          }
          add(std::vector<int>(static_cast<std::size_t>(n), 0), (n - 1) + (u ? 1 : 0));
          break;
        default: break;
      }
      return out;
    }
    case GroupType::sp: {
      const int n = g.n;
      switch (kind) {
        case RepKind::fundamental:
        case RepKind::antifundamental:
          for (int i = 0; i < n; ++i) {
            add(unit(n, i, 1), 1);
            add(unit(n, i, -1), 1);
          }
          break;
        case RepKind::adjoint:
          for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
              for (int si = -1; si <= 1; si += 2) {
                for (int sj = -1; sj <= 1; sj += 2) {
                  std::vector<int> e(static_cast<std::size_t>(n), 0);
                  e[static_cast<std::size_t>(i)] = si;
                  e[static_cast<std::size_t>(j)] = sj;
                  add(std::move(e), 1);
                }
              }
            }
            add(unit(n, i, 2), 1);
            add(unit(n, i, -2), 1);
          }
          add(std::vector<int>(static_cast<std::size_t>(n), 0), n);
          break;
        default: break;
      }
      return out;
    }
    case GroupType::u1:
      if (kind == RepKind::charge) add({}, 1, charge);
      if (kind == RepKind::adjoint) add({}, 1);
      return out;
    default: break;
  }
  return out;
}

// The abelian values of a weight of a factor with the given block layout, as exact rationals.
std::int64_t rational_to_i64(const Rational& v) {
  if (!v.is_integer()) throw std::logic_error("characters: abelian coordinate is not an integer");
  if (!fmpz_fits_si(fmpq_numref(v.get()))) throw std::overflow_error("characters: abelian coordinate exceeds 64 bits");
  return fmpz_get_si(fmpq_numref(v.get()));
}

std::int64_t denominator_i64(const Rational& v) {
  if (!fmpz_fits_si(fmpq_denref(v.get()))) throw std::overflow_error("characters: abelian coordinate has a huge denominator");
  return fmpz_get_si(fmpq_denref(v.get()));
}

std::int64_t lcm_i64(std::int64_t a, std::int64_t b) {
  const std::int64_t g = std::gcd(a, b);
  std::int64_t r;
  if (__builtin_mul_overflow(a / g, b, &r)) throw std::overflow_error("characters: abelian scale exceeds 64 bits");
  return r;
}

}  // namespace

// ---------------------------------------------------------------------------------------------------------------------
// Public: lie_data, weights, irrep_dimension
// ---------------------------------------------------------------------------------------------------------------------

FactorLie lie_data(const GroupFactor& g) {
  const FactorShape s = shape_of(g);
  FactorLie out;
  out.rank = s.rank;
  out.abelian = s.abelian;
  out.cartan = cartan_matrix(s.type, s.rank);
  return out;
}

Weights weights(const GroupFactor& g, RepKind kind, const Rational& charge) {
  const std::vector<Prim> prims = primitive_weights(g, kind, charge);
  const FactorShape shape = shape_of(g);
  Weights out;
  out.width = shape.rank + shape.abelian;
  // The abelian value of each weight: the rotation charge of Spin(2) and SO(2), the centre charge of U(n), or the
  // charge of U(1).
  const auto abelian_value = [&](const Prim& p) {
    if (is_orthogonal(g)) return Rational(p.e[0], 2);
    return p.q;
  };
  std::int64_t scale = 1;
  if (shape.abelian > 0) {
    for (const Prim& p : prims) scale = lcm_i64(scale, denominator_i64(abelian_value(p)));
  }
  out.abelian_scale = scale;
  std::map<std::vector<std::int32_t>, std::int64_t> merged;
  for (const Prim& p : prims) {
    std::vector<std::int32_t> w(static_cast<std::size_t>(out.width), 0);
    if (shape.rank > 0) {
      std::vector<int> x(static_cast<std::size_t>(shape.rank));
      std::vector<int> a(static_cast<std::size_t>(shape.rank));
      if (shape.type == BlockType::a) {
        for (int j = 0; j < shape.rank; ++j) x[static_cast<std::size_t>(j)] = p.e[static_cast<std::size_t>(j)] - p.e[static_cast<std::size_t>(shape.rank)];
      } else {
        for (int j = 0; j < shape.rank; ++j) x[static_cast<std::size_t>(j)] = p.e[static_cast<std::size_t>(j)];
      }
      coords_to_dynkin(shape.type, shape.rank, x.data(), a.data());
      for (int j = 0; j < shape.rank; ++j) w[static_cast<std::size_t>(j)] = a[static_cast<std::size_t>(j)];
    }
    if (shape.abelian > 0) {
      w[static_cast<std::size_t>(shape.rank)] = static_cast<std::int32_t>(rational_to_i64(abelian_value(p) * Rational(scale)));
    }
    merged[w] += p.mult;
  }
  for (const auto& [w, m] : merged) {
    out.coords.insert(out.coords.end(), w.begin(), w.end());
    out.multiplicity.push_back(m);
  }
  return out;
}

std::int64_t irrep_dimension(const GroupFactor& g, const std::vector<int>& dynkin) {
  const FactorShape shape = shape_of(g);
  if (static_cast<int>(dynkin.size()) != shape.rank) {
    throw std::invalid_argument("characters: " + display_name(g) + " has " + std::to_string(shape.rank) + " Dynkin labels");
  }
  for (const int a : dynkin) {
    if (a < 0) throw std::invalid_argument("characters: Dynkin labels must be non-negative");
  }
  if (shape.rank == 0) return 1;
  std::vector<int> x(static_cast<std::size_t>(shape.rank));
  dynkin_to_coords(shape.type, shape.rank, dynkin.data(), x.data());
  return weyl_dimension(shape.type, shape.rank, x.data());
}

namespace {

// ---------------------------------------------------------------------------------------------------------------------
// Exact number types: 64-bit coefficients with 128-bit sums (checked), or FLINT integers
// ---------------------------------------------------------------------------------------------------------------------

struct Overflow {};

class Big {
 public:
  Big() { fmpz_init(v_); }
  Big(std::int64_t x) { fmpz_init_set_si(v_, x); }  // NOLINT(google-explicit-constructor)
  Big(const Big& o) { fmpz_init_set(v_, o.v_); }
  Big(Big&& o) noexcept {
    fmpz_init(v_);
    fmpz_swap(v_, o.v_);
  }
  Big& operator=(const Big& o) {
    fmpz_set(v_, o.v_);
    return *this;
  }
  Big& operator=(Big&& o) noexcept {
    fmpz_swap(v_, o.v_);
    return *this;
  }
  ~Big() { fmpz_clear(v_); }
  fmpz* get() { return v_; }
  const fmpz* get() const { return v_; }

 private:
  fmpz_t v_;
};

struct FastTraits {
  using P = std::int64_t;   // the coefficients of a factor's character
  using A = __int128;       // sums over cycle types
  static void p_add(P& a, P b) {
    if (__builtin_add_overflow(a, b, &a)) throw Overflow{};
  }
  static P p_scaled(P a, std::int64_t s) {
    P r;
    if (__builtin_mul_overflow(a, s, &r)) throw Overflow{};
    return r;
  }
  static bool p_zero(P a) { return a == 0; }
  static P p_from(std::int64_t x) { return x; }
  static A a_from_p(P x) { return x; }
  static A a_from(std::int64_t x) { return x; }
  static void a_add(A& a, const A& b) {
    if (__builtin_add_overflow(a, b, &a)) throw Overflow{};
  }
  static void a_mul(A& a, const A& b) {
    if (__builtin_mul_overflow(a, b, &a)) throw Overflow{};
  }
  static A a_neg(const A& a) { return -a; }
  static bool a_zero(const A& a) { return a == 0; }
  static A a_divexact(const A& a, const A& b) {
    if (b == 0 || a % b != 0) throw std::logic_error("characters: inexact division by the product of factorials");
    return a / b;
  }
  static std::int64_t a_to_i64(const A& a) {
    if (a > std::numeric_limits<std::int64_t>::max() || a < std::numeric_limits<std::int64_t>::min()) {
      throw std::overflow_error("characters: multiplicity exceeds 64 bits");
    }
    return static_cast<std::int64_t>(a);
  }
};

struct BigTraits {
  using P = Big;
  using A = Big;
  static void p_add(P& a, const P& b) { fmpz_add(a.get(), a.get(), b.get()); }
  static P p_scaled(const P& a, std::int64_t s) {
    P r;
    fmpz_mul_si(r.get(), a.get(), s);
    return r;
  }
  static bool p_zero(const P& a) { return fmpz_is_zero(a.get()) != 0; }
  static P p_from(std::int64_t x) { return Big(x); }
  static A a_from_p(const P& x) { return x; }
  static A a_from(std::int64_t x) { return Big(x); }
  static void a_add(A& a, const A& b) { fmpz_add(a.get(), a.get(), b.get()); }
  static void a_mul(A& a, const A& b) { fmpz_mul(a.get(), a.get(), b.get()); }
  static A a_neg(const A& a) {
    A r;
    fmpz_neg(r.get(), a.get());
    return r;
  }
  static bool a_zero(const A& a) { return fmpz_is_zero(a.get()) != 0; }
  static A a_divexact(const A& a, const A& b) {
    if (fmpz_is_zero(b.get())) throw std::logic_error("characters: inexact division by the product of factorials");
    A q, r;
    fmpz_tdiv_qr(q.get(), r.get(), a.get(), b.get());
    if (!fmpz_is_zero(r.get())) throw std::logic_error("characters: inexact division by the product of factorials");
    return q;
  }
  static std::int64_t a_to_i64(const A& a) {
    if (!fmpz_fits_si(a.get())) throw std::overflow_error("characters: multiplicity exceeds 64 bits");
    return fmpz_get_si(a.get());
  }
};

// ---------------------------------------------------------------------------------------------------------------------
// Immutable setup: factor clusters (one torus each), letters' parts, the group after restrictions
// ---------------------------------------------------------------------------------------------------------------------

using Key = unsigned __int128;

struct Block {
  BlockType type = BlockType::none;
  int rank = 0;       // semisimple coordinates, at [ss_off, ss_off + rank)
  int ss_off = 0;
  int abelian = 0;    // abelian coordinates, at [ab_off, ab_off + abelian)
  int ab_off = 0;
  int e_off = 0;      // the block's slice of the orthogonal coordinates of a weight of the original factor
  int e_len = 0;
  int dim = 0;        // dimension of an orthogonal block
  int group = 0;      // index of the block's factor in the group
};

struct PartDef {
  RepKind kind = RepKind::vector;
  Rational charge;
  std::vector<std::int32_t> coords;     // distinct weights, width each, in cluster coordinates
  std::vector<std::int64_t> mult;
};

struct Cluster {
  GroupFactor factor;
  std::vector<Block> blocks;
  int width = 0;
  std::int64_t ascale = 1;
  std::vector<int> rho;
  int bits = 16;
  int bias = 1 << 15;
  std::vector<PartDef> parts;
  std::vector<int> ss_blocks;  // indices of blocks with rank > 0
  Key zero_key = 0;
  int first_group = 0;
};

struct Partition {
  std::vector<std::uint16_t> parts;               // non-increasing
  std::vector<std::pair<int, int>> runs;          // (k, number of parts equal to k)
  bool odd = false;                               // n - length is odd
};

bool pack_key(const Cluster& c, const int* z, Key& out) {
  Key key = 0;
  for (int i = 0; i < c.width; ++i) {
    const int v = z[i];
    if (v < -c.bias || v >= c.bias) return false;
    key |= static_cast<Key>(static_cast<unsigned>(v + c.bias)) << (c.bits * i);
  }
  out = key;
  return true;
}

void unpack_key(const Cluster& c, Key key, int* z) {
  const Key mask = (static_cast<Key>(1) << c.bits) - 1;
  for (int i = 0; i < c.width; ++i) {
    z[i] = static_cast<int>((key >> (c.bits * i)) & mask) - c.bias;
  }
}

// Reflects a block's coordinates (the Weyl vector already added) into the dominant chamber: returns the sign of the Weyl
// element, or 0 if the vector lies on a wall.
int fold_block(BlockType t, int r, int* z) {
  switch (t) {
    case BlockType::a: {
      std::array<int, kMaxWidth + 1> v{};
      for (int i = 0; i < r; ++i) v[static_cast<std::size_t>(i)] = z[i];
      v[static_cast<std::size_t>(r)] = 0;
      const int n = r + 1;
      unsigned moves = 0;
      for (int i = 1; i < n; ++i) {
        const int x = v[static_cast<std::size_t>(i)];
        int j = i - 1;
        while (j >= 0 && v[static_cast<std::size_t>(j)] < x) {
          v[static_cast<std::size_t>(j) + 1] = v[static_cast<std::size_t>(j)];
          --j;
          ++moves;
        }
        v[static_cast<std::size_t>(j) + 1] = x;
      }
      for (int i = 0; i + 1 < n; ++i) {
        if (v[static_cast<std::size_t>(i)] == v[static_cast<std::size_t>(i) + 1]) return 0;
      }
      const int last = v[static_cast<std::size_t>(r)];
      for (int i = 0; i < r; ++i) z[i] = v[static_cast<std::size_t>(i)] - last;
      return (moves & 1u) != 0 ? -1 : 1;
    }
    case BlockType::b:
    case BlockType::c:
    case BlockType::d: {
      unsigned moves = 0;
      unsigned negatives = 0;
      for (int i = 0; i < r; ++i) {
        if (z[i] < 0) {
          z[i] = -z[i];
          ++negatives;
        } else if (z[i] == 0 && t != BlockType::d) {
          return 0;
        }
      }
      for (int i = 1; i < r; ++i) {
        const int x = z[i];
        int j = i - 1;
        while (j >= 0 && z[j] < x) {
          z[j + 1] = z[j];
          --j;
          ++moves;
        }
        z[j + 1] = x;
      }
      for (int i = 0; i + 1 < r; ++i) {
        if (z[i] == z[i + 1]) return 0;
      }
      if (t == BlockType::d) {
        if ((negatives & 1u) != 0) z[r - 1] = -z[r - 1];
        return (moves & 1u) != 0 ? -1 : 1;
      }
      return ((moves + negatives) & 1u) != 0 ? -1 : 1;
    }
    case BlockType::none: break;
  }
  return 1;
}

struct Setup {
  std::vector<GroupFactor> factors;
  std::vector<GroupFactor> group;
  std::vector<LetterRep> letters;
  std::vector<Cluster> clusters;
  std::vector<std::vector<int>> letter_part;  // [letter][cluster]: part index or -1

  Setup(std::vector<GroupFactor> f, std::vector<LetterRep> l, const std::vector<Restriction>& restrictions);

  int fold(const Cluster& c, int* z) const {
    int sign = 1;
    for (const int b : c.ss_blocks) {
      const Block& blk = c.blocks[static_cast<std::size_t>(b)];
      const int s = fold_block(blk.type, blk.rank, z + blk.ss_off);
      if (s == 0) return 0;
      sign *= s;
    }
    return sign;
  }
};

Setup::Setup(std::vector<GroupFactor> f, std::vector<LetterRep> l, const std::vector<Restriction>& restrictions)
    : factors(std::move(f)), letters(std::move(l)) {
  const int nf = static_cast<int>(factors.size());
  // Restrictions.
  std::vector<const Restriction*> restriction_of(factors.size(), nullptr);
  for (const Restriction& r : restrictions) {
    if (r.factor < 0 || r.factor >= nf) throw std::invalid_argument("characters: a restriction names a missing factor");
    const GroupFactor& g = factors[static_cast<std::size_t>(r.factor)];
    if (g.type != GroupType::spin && g.type != GroupType::so) {
      throw std::invalid_argument("characters: only Spin(d) and SO(d) factors have block restrictions");
    }
    if (restriction_of[static_cast<std::size_t>(r.factor)] != nullptr) {
      throw std::invalid_argument("characters: a factor is restricted twice");
    }
    if (r.blocks.empty()) throw std::invalid_argument("characters: a restriction needs blocks");
    long sum = 0;
    int odd = 0;
    for (const int d : r.blocks) {
      if (d < 1) throw std::invalid_argument("characters: a block dimension must be positive");
      sum += d;
      odd += d % 2;
    }
    if (sum != g.n) throw std::invalid_argument("characters: block dimensions must sum to the dimension of the factor");
    if (odd > 1) throw std::invalid_argument("characters: at most one block may have odd dimension");
    restriction_of[static_cast<std::size_t>(r.factor)] = &r;
  }
  // Clusters and the group.
  for (int fi = 0; fi < nf; ++fi) {
    const GroupFactor& g = factors[static_cast<std::size_t>(fi)];
    Cluster c;
    c.factor = g;
    c.first_group = static_cast<int>(group.size());
    const FactorShape shape = shape_of(g);
    const Restriction* res = restriction_of[static_cast<std::size_t>(fi)];
    int ss = 0;
    int ab = 0;
    if (is_orthogonal(g)) {
      std::vector<int> dims = res != nullptr ? res->blocks : std::vector<int>{g.n};
      int e_off = 0;
      for (std::size_t i = 0; i < dims.size(); ++i) {
        Block b;
        b.dim = dims[i];
        b.type = block_type_of_dimension(b.dim);
        b.rank = b.dim >= 3 ? b.dim / 2 : 0;
        b.abelian = b.dim == 2 ? 1 : 0;
        b.e_off = e_off;
        b.e_len = b.dim / 2;
        e_off += b.e_len;
        b.group = static_cast<int>(group.size());
        GroupFactor bg = g;
        bg.n = b.dim;
        if (res != nullptr) bg.name = g.name + "." + std::to_string(i);
        group.push_back(bg);
        c.blocks.push_back(b);
      }
    } else {
      Block b;
      b.type = shape.type;
      b.rank = shape.rank;
      b.abelian = shape.abelian;
      b.e_off = 0;
      b.e_len = g.type == GroupType::su || g.type == GroupType::u || g.type == GroupType::sp ? g.n : 0;
      b.group = static_cast<int>(group.size());
      group.push_back(g);
      c.blocks.push_back(b);
    }
    for (Block& b : c.blocks) {
      b.ss_off = ss;
      ss += b.rank;
    }
    for (Block& b : c.blocks) {
      b.ab_off = ss + ab;
      ab += b.abelian;
    }
    c.width = ss + ab;
    if (c.width > kMaxWidth) throw std::invalid_argument("characters: a factor has too many Cartan coordinates");
    c.rho.assign(static_cast<std::size_t>(c.width), 0);
    for (std::size_t bi = 0; bi < c.blocks.size(); ++bi) {
      const Block& b = c.blocks[bi];
      for (int j = 0; j < b.rank; ++j) c.rho[static_cast<std::size_t>(b.ss_off + j)] = rho_of(b.type, b.rank, j);
      if (b.rank > 0) c.ss_blocks.push_back(static_cast<int>(bi));
    }
    c.bits = std::min(16, 128 / std::max(c.width, 1));
    c.bias = 1 << (c.bits - 1);
    const std::vector<int> zeros(static_cast<std::size_t>(std::max(c.width, 1)), 0);
    pack_key(c, zeros.data(), c.zero_key);
    clusters.push_back(std::move(c));
  }
  // Letters' parts.
  letter_part.assign(letters.size(), std::vector<int>(clusters.size(), -1));
  for (std::size_t li = 0; li < letters.size(); ++li) {
    for (const LetterRep::Part& p : letters[li].parts) {
      if (p.factor < 0 || p.factor >= nf) throw std::invalid_argument("characters: a letter part names a missing factor");
      (void)dimension(factors[static_cast<std::size_t>(p.factor)], p.kind);  // throws if the factor lacks the kind
      int& slot = letter_part[li][static_cast<std::size_t>(p.factor)];
      if (slot != -1) throw std::invalid_argument("characters: a letter has two parts for one factor");
      Cluster& c = clusters[static_cast<std::size_t>(p.factor)];
      const Rational q = p.kind == RepKind::charge ? p.charge : Rational(0);
      int found = -1;
      for (std::size_t k = 0; k < c.parts.size(); ++k) {
        if (c.parts[k].kind == p.kind && c.parts[k].charge == q) found = static_cast<int>(k);
      }
      if (found < 0) {
        PartDef d;
        d.kind = p.kind;
        d.charge = q;
        c.parts.push_back(std::move(d));
        found = static_cast<int>(c.parts.size()) - 1;
      }
      slot = found;
    }
  }
  // The weights of the parts in cluster coordinates.
  for (Cluster& c : clusters) {
    std::vector<std::vector<Prim>> prims;
    std::int64_t scale = 1;
    const auto abelian_value = [&](const Block& b, const Prim& p) {
      if (b.dim == 2 && is_orthogonal(c.factor)) return Rational(p.e[static_cast<std::size_t>(b.e_off)], 2);
      return p.q;
    };
    for (const PartDef& d : c.parts) {
      prims.push_back(primitive_weights(c.factor, d.kind, d.charge));
      for (const Prim& p : prims.back()) {
        for (const Block& b : c.blocks) {
          if (b.abelian > 0) scale = lcm_i64(scale, denominator_i64(abelian_value(b, p)));
        }
      }
    }
    c.ascale = scale;
    for (std::size_t k = 0; k < c.parts.size(); ++k) {
      std::map<std::vector<std::int32_t>, std::int64_t> merged;
      for (const Prim& p : prims[k]) {
        std::vector<std::int32_t> w(static_cast<std::size_t>(c.width), 0);
        for (const Block& b : c.blocks) {
          if (b.rank > 0) {
            if (b.type == BlockType::a) {
              for (int j = 0; j < b.rank; ++j) {
                w[static_cast<std::size_t>(b.ss_off + j)] =
                    p.e[static_cast<std::size_t>(b.e_off + j)] - p.e[static_cast<std::size_t>(b.e_off + b.rank)];
              }
            } else {
              for (int j = 0; j < b.rank; ++j) w[static_cast<std::size_t>(b.ss_off + j)] = p.e[static_cast<std::size_t>(b.e_off + j)];
            }
          }
          if (b.abelian > 0) {
            w[static_cast<std::size_t>(b.ab_off)] = static_cast<std::int32_t>(rational_to_i64(abelian_value(b, p) * Rational(scale)));
          }
        }
        merged[w] += p.mult;
      }
      for (const auto& [w, m] : merged) {
        c.parts[k].coords.insert(c.parts[k].coords.end(), w.begin(), w.end());
        c.parts[k].mult.push_back(m);
      }
    }
  }
}

// Partitions of n, with cycle-type data, built on demand. One cache per SectorSpaces, shared by its two number paths.
class PartitionCache {
 public:
  const std::vector<Partition>& get(int n) {
    if (static_cast<std::size_t>(n) >= lists_.size()) lists_.resize(static_cast<std::size_t>(n) + 1);
    std::vector<Partition>& list = lists_[static_cast<std::size_t>(n)];
    if (!list.empty()) return list;
    std::vector<std::uint16_t> cur;
    build(n, n, cur, n, list);
    return list;
  }

 private:
  void build(int rest, int top, std::vector<std::uint16_t>& cur, int n, std::vector<Partition>& out) {
    if (rest == 0) {
      Partition p;
      p.parts = cur;
      for (std::size_t i = 0; i < cur.size();) {
        std::size_t j = i;
        while (j < cur.size() && cur[j] == cur[i]) ++j;
        p.runs.emplace_back(cur[i], static_cast<int>(j - i));
        i = j;
      }
      p.odd = ((n - static_cast<int>(cur.size())) % 2) != 0;
      out.push_back(std::move(p));
      return;
    }
    for (int k = std::min(rest, top); k >= 1; --k) {
      cur.push_back(static_cast<std::uint16_t>(k));
      build(rest - k, k, cur, n, out);
      cur.pop_back();
    }
  }
  std::deque<std::vector<Partition>> lists_;
};

// ---------------------------------------------------------------------------------------------------------------------
// One number path
// ---------------------------------------------------------------------------------------------------------------------

template <class T>
class Core {
 public:
  using P = typename T::P;
  using A = typename T::A;

  Core(const Setup& setup, PartitionCache& partitions) : s_(setup), partitions_(partitions), states_(setup.clusters.size()) {
    for (std::size_t f = 0; f < states_.size(); ++f) {
      states_[f].nodes.emplace_back();  // the root: the trivial character
      if (!s_.clusters[f].parts.empty()) active_.push_back(static_cast<int>(f));
    }
  }

  // Sum over cycle types of c * prod_f m_f, divided by prod n_L! (checked). With `target` (one key per cluster) it is the
  // multiplicity of that irreducible representation, otherwise of the trivial one.
  std::int64_t multiplicity(const std::vector<int>& counts, const std::vector<Key>* target) {
    if (target != nullptr) {
      // A factor no letter of the sector touches is trivial: it carries the trivial representation only.
      for (std::size_t f = 0; f < s_.clusters.size(); ++f) {
        if (!touches(counts, f) && (*target)[f] != s_.clusters[f].zero_key) return 0;
      }
    }
    A total = T::a_from(0);
    walk(counts, [&](const A& c) {
      A term = c;
      for (const int f : order_) {
        P m = value(f, target != nullptr ? (*target)[static_cast<std::size_t>(f)] : s_.clusters[static_cast<std::size_t>(f)].zero_key);
        if (T::p_zero(m)) return;
        T::a_mul(term, T::a_from_p(m));
      }
      T::a_add(total, term);
    });
    return T::a_to_i64(T::a_divexact(total, denominator(counts)));
  }

  // tr(C | Inv(V_n)) for a symmetry C acting as theta (M -> -M^T) on the adjoint parts of the clusters with twist[f] = n > 0
  // (SU(n), every part there a traceless adjoint) and as the scalar letter_sign[L] on the rest of letter L: the cycle-type
  // sum with each such cluster's multiplicity replaced by the twisted adjoint integral of its cycle lengths
  // (group/symmetric.h).
  std::int64_t twisted(const std::vector<int>& counts, const std::vector<int>& twist, const std::vector<std::int64_t>& letter_sign) {
    twist_ = twist;
    twist_cycles_.assign(twist_.size(), {});
    A total = T::a_from(0);
    walk(counts, [&](const A& c) {
      A term = c;
      for (const int f : order_) {
        const int n = twist_[static_cast<std::size_t>(f)];
        if (n > 0) {
          const std::int64_t t = adjoint_invariant_trace(twist_cycles_[static_cast<std::size_t>(f)], n, true);
          if (t == 0) return;
          T::a_mul(term, T::a_from(t));
          continue;
        }
        P m = value(f, s_.clusters[static_cast<std::size_t>(f)].zero_key);
        if (T::p_zero(m)) return;
        T::a_mul(term, T::a_from_p(m));
      }
      T::a_add(total, term);
    });
    twist_.clear();
    std::int64_t sign = 1;
    for (std::size_t l = 0; l < counts.size(); ++l)
      for (int k = 0; k < counts[l]; ++k) sign *= letter_sign[l];
    if (sign < 0) total = T::a_neg(total);
    return T::a_to_i64(T::a_divexact(total, denominator(counts)));
  }

  std::vector<std::pair<std::vector<Key>, std::int64_t>> decompose(const std::vector<int>& counts) {
    std::map<std::vector<int>, A> by_nodes;
    walk(counts, [&](const A& c) {
      T::a_add(by_nodes.try_emplace(nodes_, T::a_from(0)).first->second, c);
    });
    const A denom = denominator(counts);
    std::map<std::vector<Key>, A> result;
    const std::size_t nc = s_.clusters.size();
    std::vector<Key> keys(nc);
    for (const auto& [nodes, c] : by_nodes) {
      if (T::a_zero(c)) continue;
      expand(nodes, 0, c, keys, result);
    }
    std::vector<std::pair<std::vector<Key>, std::int64_t>> out;
    for (const auto& [k, v] : result) {
      if (T::a_zero(v)) continue;
      out.emplace_back(k, T::a_to_i64(T::a_divexact(v, denom)));
    }
    std::erase_if(out, [](const auto& e) { return e.second == 0; });
    return out;
  }

 private:
  struct Poly {
    std::vector<Key> keys;  // sorted
    std::vector<P> coefs;
  };
  struct Node {
    int parent = -1;
    std::uint32_t item = 0;
    bool built = false;
    Poly poly;
  };
  struct State {
    std::deque<Node> nodes;
    std::unordered_map<std::uint64_t, int> children;
    std::unordered_map<std::uint32_t, std::pair<std::vector<std::int32_t>, std::vector<std::int64_t>>> items;
  };
  struct Slot {
    Key key = 0;
    P coef{};
  };

  const Setup& s_;
  PartitionCache& partitions_;
  std::vector<State> states_;
  std::vector<int> active_;       // clusters with at least one part
  std::vector<int> twist_;                        // twisted(): per cluster, n for a twisted SU(n), else 0
  std::vector<std::vector<int>> twist_cycles_;    // twisted(): per twisted cluster, its cycle lengths at the current leaf
  std::vector<int> order_;        // clusters to evaluate, in order
  std::vector<char> used_;        // per cluster: some present letter carries it
  std::vector<int> nodes_;        // per cluster: the trie node of the current tuple
  std::vector<std::uint32_t> items_;
  std::vector<std::vector<std::vector<A>>> letter_coef_;  // [letter][n][partition]
  std::vector<Slot> table_;
  std::vector<std::uint8_t> table_used_;
  std::vector<std::uint32_t> table_list_;

  bool touches(const std::vector<int>& counts, std::size_t f) const {
    for (std::size_t l = 0; l < counts.size() && l < s_.letters.size(); ++l) {
      if (counts[l] > 0 && s_.letter_part[l][f] >= 0) return true;
    }
    return false;
  }

  A denominator(const std::vector<int>& counts) {
    A d = T::a_from(1);
    for (const int n : counts) {
      for (int k = 2; k <= n; ++k) T::a_mul(d, T::a_from(k));
    }
    return d;
  }

  // n! / z_mu with the sign of the letter's statistics.
  const std::vector<A>& coefficients(int letter, int n) {
    if (letter_coef_.size() < s_.letters.size()) letter_coef_.resize(s_.letters.size());
    auto& per_letter = letter_coef_[static_cast<std::size_t>(letter)];
    if (per_letter.size() <= static_cast<std::size_t>(n)) per_letter.resize(static_cast<std::size_t>(n) + 1);
    auto& list = per_letter[static_cast<std::size_t>(n)];
    const std::vector<Partition>& parts = partitions_.get(n);
    if (list.size() == parts.size()) return list;
    list.clear();
    A fact = T::a_from(1);
    for (int k = 2; k <= n; ++k) T::a_mul(fact, T::a_from(k));
    for (const Partition& p : parts) {
      A z = T::a_from(1);
      for (const auto& [k, m] : p.runs) {
        for (int i = 0; i < m; ++i) {
          T::a_mul(z, T::a_from(k));
          T::a_mul(z, T::a_from(i + 1));
        }
      }
      A c = T::a_divexact(fact, z);
      if (s_.letters[static_cast<std::size_t>(letter)].fermion && p.odd) c = T::a_neg(c);
      list.push_back(std::move(c));
    }
    return list;
  }

  std::uint32_t child_item(int part, int k) const { return (static_cast<std::uint32_t>(part) << 16) | static_cast<std::uint32_t>(65535 - k); }

  int child(int f, int node, std::uint32_t item) {
    State& st = states_[static_cast<std::size_t>(f)];
    const std::uint64_t key = (static_cast<std::uint64_t>(node) << 32) | item;
    const auto it = st.children.find(key);
    if (it != st.children.end()) return it->second;
    const int id = static_cast<int>(st.nodes.size());
    st.nodes.emplace_back();
    st.nodes.back().parent = node;
    st.nodes.back().item = item;
    st.children.emplace(key, id);
    return id;
  }

  // Enumerates the cycle-type tuples of a sector: leaf(c) is called with the tuple's coefficient, with nodes_ set.
  template <class F>
  void walk(const std::vector<int>& counts, F&& leaf) {
    if (counts.size() != s_.letters.size()) throw std::invalid_argument("characters: one count per letter is required");
    for (const int n : counts) {
      if (n < 0) throw std::invalid_argument("characters: counts must be non-negative");
    }
    const std::size_t nc = s_.clusters.size();
    used_.assign(nc, 0);
    nodes_.assign(nc, 0);
    std::vector<int> act;
    for (std::size_t l = 0; l < counts.size(); ++l) {
      if (counts[l] == 0) continue;
      act.push_back(static_cast<int>(l));
      for (std::size_t f = 0; f < nc; ++f) {
        if (s_.letter_part[l][f] >= 0) used_[f] = 1;
      }
    }
    order_.clear();
    for (const int f : active_) {
      if (used_[static_cast<std::size_t>(f)]) order_.push_back(f);
    }
    std::stable_sort(order_.begin(), order_.end(), [&](int a, int b) {
      return s_.clusters[static_cast<std::size_t>(a)].width < s_.clusters[static_cast<std::size_t>(b)].width;
    });
    std::vector<const std::vector<Partition>*> lists;
    std::vector<const std::vector<A>*> coefs;
    for (const int l : act) {
      lists.push_back(&partitions_.get(counts[static_cast<std::size_t>(l)]));
      coefs.push_back(&coefficients(l, counts[static_cast<std::size_t>(l)]));
    }
    std::vector<std::size_t> pick(act.size(), 0);
    recurse(act, lists, coefs, pick, 0, T::a_from(1), leaf);
  }

  template <class F>
  void recurse(const std::vector<int>& act, const std::vector<const std::vector<Partition>*>& lists,
               const std::vector<const std::vector<A>*>& coefs, std::vector<std::size_t>& pick, std::size_t depth, const A& c,
               F& leaf) {
    if (depth == act.size()) {
      for (const int f : order_) {
        items_.clear();
        for (std::size_t a = 0; a < act.size(); ++a) {
          const int p = s_.letter_part[static_cast<std::size_t>(act[a])][static_cast<std::size_t>(f)];
          if (p < 0) continue;
          for (const std::uint16_t k : (*lists[a])[pick[a]].parts) items_.push_back(child_item(p, k));
        }
        if (!twist_.empty() && twist_[static_cast<std::size_t>(f)] > 0) {
          std::vector<int>& cyc = twist_cycles_[static_cast<std::size_t>(f)];
          cyc.clear();
          for (const std::uint32_t it : items_) cyc.push_back(65535 - static_cast<int>(it & 0xFFFFu));
        }
        std::sort(items_.begin(), items_.end());
        int node = 0;
        for (const std::uint32_t it : items_) node = child(f, node, it);
        nodes_[static_cast<std::size_t>(f)] = node;
      }
      leaf(c);
      return;
    }
    const std::size_t count = lists[depth]->size();
    for (std::size_t i = 0; i < count; ++i) {
      pick[depth] = i;
      A next = c;
      T::a_mul(next, (*coefs[depth])[i]);
      recurse(act, lists, coefs, pick, depth + 1, next, leaf);
    }
  }

  void expand(const std::vector<int>& nodes, std::size_t f, const A& c, std::vector<Key>& keys, std::map<std::vector<Key>, A>& out) {
    if (f == s_.clusters.size()) {
      T::a_add(out.try_emplace(keys, T::a_from(0)).first->second, c);
      return;
    }
    const Poly& poly = ensure(static_cast<int>(f), nodes[f]);
    for (std::size_t i = 0; i < poly.keys.size(); ++i) {
      keys[f] = poly.keys[i];
      A next = c;
      T::a_mul(next, T::a_from_p(poly.coefs[i]));
      expand(nodes, f + 1, next, keys, out);
    }
  }

  P value(int f, Key key) {
    const Poly& poly = ensure(f, nodes_[static_cast<std::size_t>(f)]);
    const auto it = std::lower_bound(poly.keys.begin(), poly.keys.end(), key);
    if (it == poly.keys.end() || *it != key) return T::p_from(0);
    return poly.coefs[static_cast<std::size_t>(it - poly.keys.begin())];
  }

  const Poly& ensure(int f, int node) {
    State& st = states_[static_cast<std::size_t>(f)];
    Node& n = st.nodes[static_cast<std::size_t>(node)];
    if (n.built) return n.poly;
    const Cluster& cl = s_.clusters[static_cast<std::size_t>(f)];
    if (node == 0) {
      n.poly.keys.assign(1, cl.zero_key);
      n.poly.coefs.assign(1, T::p_from(1));
    } else {
      const Poly& parent = ensure(f, n.parent);
      const auto& item = items_of(f, n.item);
      multiply(cl, parent, item.first, item.second, n.poly);
    }
    n.built = true;
    return n.poly;
  }

  // The weights of psi^k of a part: its weights times k, with multiplicities.
  const std::pair<std::vector<std::int32_t>, std::vector<std::int64_t>>& items_of(int f, std::uint32_t item) {
    State& st = states_[static_cast<std::size_t>(f)];
    const auto it = st.items.find(item);
    if (it != st.items.end()) return it->second;
    const int part = static_cast<int>(item >> 16);
    const int k = 65535 - static_cast<int>(item & 0xFFFFu);
    const PartDef& d = s_.clusters[static_cast<std::size_t>(f)].parts[static_cast<std::size_t>(part)];
    std::pair<std::vector<std::int32_t>, std::vector<std::int64_t>> v;
    v.first = d.coords;
    for (std::int32_t& x : v.first) {
      std::int64_t y;
      if (__builtin_mul_overflow(static_cast<std::int64_t>(x), static_cast<std::int64_t>(k), &y) ||
          y > std::numeric_limits<std::int32_t>::max() || y < std::numeric_limits<std::int32_t>::min()) {
        throw std::overflow_error("characters: weight out of range");
      }
      x = static_cast<std::int32_t>(y);
    }
    v.second = d.mult;
    return st.items.emplace(item, std::move(v)).first->second;
  }

  static std::uint64_t hash_key(Key k) {
    std::uint64_t h = static_cast<std::uint64_t>(k) * 0x9E3779B97F4A7C15ull ^ static_cast<std::uint64_t>(k >> 64) * 0xC2B2AE3D27D4EB4Full;
    h ^= h >> 31;
    h *= 0xD6E8FEB86659FD93ull;
    h ^= h >> 32;
    return h;
  }

  // out = parent * (the character with these weights), with Klimyk's rule.
  void multiply(const Cluster& cl, const Poly& parent, const std::vector<std::int32_t>& mu, const std::vector<std::int64_t>& mult,
                Poly& out) {
    const int w = cl.width;
    const std::size_t count = mult.size();
    const std::size_t pairs = parent.keys.size() * count;
    std::size_t capacity = table_.size();
    if (capacity < 2 * pairs || capacity == 0) {
      capacity = 16;
      while (capacity < 2 * pairs) capacity <<= 1;
      table_.assign(capacity, Slot{});
      table_used_.assign(capacity, 0);
    }
    table_list_.clear();
    const std::size_t mask = capacity - 1;
    try {
      std::array<int, kMaxWidth> lam{};
      std::array<int, kMaxWidth> z{};
      for (std::size_t t = 0; t < parent.keys.size(); ++t) {
        unpack_key(cl, parent.keys[t], lam.data());
        for (int i = 0; i < w; ++i) lam[static_cast<std::size_t>(i)] += cl.rho[static_cast<std::size_t>(i)];
        for (std::size_t u = 0; u < count; ++u) {
          const std::int32_t* m = mu.data() + u * static_cast<std::size_t>(w);
          for (int i = 0; i < w; ++i) z[static_cast<std::size_t>(i)] = lam[static_cast<std::size_t>(i)] + m[i];
          const int sign = s_.fold(cl, z.data());
          if (sign == 0) continue;
          for (int i = 0; i < w; ++i) z[static_cast<std::size_t>(i)] -= cl.rho[static_cast<std::size_t>(i)];
          Key key;
          if (!pack_key(cl, z.data(), key)) throw std::overflow_error("characters: weight out of range");
          const P v = T::p_scaled(parent.coefs[t], sign * mult[u]);
          std::size_t h = static_cast<std::size_t>(hash_key(key)) & mask;
          while (table_used_[h] != 0 && table_[h].key != key) h = (h + 1) & mask;
          if (table_used_[h] == 0) {
            table_used_[h] = 1;
            table_[h].key = key;
            table_[h].coef = v;
            table_list_.push_back(static_cast<std::uint32_t>(h));
          } else {
            T::p_add(table_[h].coef, v);
          }
        }
      }
    } catch (...) {
      for (const std::uint32_t h : table_list_) table_used_[h] = 0;
      table_list_.clear();
      throw;
    }
    std::sort(table_list_.begin(), table_list_.end(), [&](std::uint32_t a, std::uint32_t b) { return table_[a].key < table_[b].key; });
    out.keys.clear();
    out.coefs.clear();
    for (const std::uint32_t h : table_list_) {
      if (!T::p_zero(table_[h].coef)) {
        out.keys.push_back(table_[h].key);
        out.coefs.push_back(std::move(table_[h].coef));
      }
      table_used_[h] = 0;
    }
    table_list_.clear();
  }
};

}  // namespace

// ---------------------------------------------------------------------------------------------------------------------
// SectorSpaces
// ---------------------------------------------------------------------------------------------------------------------

struct SectorSpaces::Impl {
  Setup setup;
  PartitionCache partitions;
  Core<FastTraits> fast;
  std::unique_ptr<Core<BigTraits>> slow;
  bool use_slow = false;

  Impl(std::vector<GroupFactor> f, std::vector<LetterRep> l, const std::vector<Restriction>& r)
      : setup(std::move(f), std::move(l), r), fast(setup, partitions) {}

  std::vector<Key> target_keys(const Irrep& lambda, bool& possible) const {
    const std::size_t nc = setup.clusters.size();
    if (lambda.dynkin.size() != setup.group.size() || lambda.charge.size() != setup.group.size()) {
      throw std::invalid_argument("characters: an irreducible representation needs one entry per factor of the group");
    }
    std::vector<Key> keys(nc);
    possible = true;
    for (std::size_t f = 0; f < nc; ++f) {
      const Cluster& c = setup.clusters[f];
      std::array<int, kMaxWidth> x{};
      for (const Block& b : c.blocks) {
        const std::vector<int>& dyn = lambda.dynkin[static_cast<std::size_t>(b.group)];
        const std::vector<Rational>& ch = lambda.charge[static_cast<std::size_t>(b.group)];
        if (static_cast<int>(dyn.size()) != b.rank || static_cast<int>(ch.size()) != b.abelian) {
          throw std::invalid_argument("characters: wrong number of Dynkin labels or abelian coordinates for " +
                                      display_name(setup.group[static_cast<std::size_t>(b.group)]));
        }
        for (const int a : dyn) {
          if (a < 0) throw std::invalid_argument("characters: Dynkin labels must be non-negative");
        }
        dynkin_to_coords(b.type, b.rank, dyn.data(), x.data() + b.ss_off);
        for (int j = 0; j < b.abelian; ++j) {
          const Rational v = ch[static_cast<std::size_t>(j)] * Rational(c.ascale);
          if (!v.is_integer() || !fmpz_fits_si(fmpq_numref(v.get())) || fmpz_get_si(fmpq_numref(v.get())) > (1 << 30) ||
              fmpz_get_si(fmpq_numref(v.get())) < -(1 << 30)) {
            possible = false;
          } else {
            x[static_cast<std::size_t>(b.ab_off + j)] = static_cast<int>(fmpz_get_si(fmpq_numref(v.get())));
          }
        }
      }
      if (!pack_key(c, x.data(), keys[f])) possible = false;
    }
    return keys;
  }

  Core<BigTraits>& big() {
    if (!slow) slow = std::make_unique<Core<BigTraits>>(setup, partitions);
    return *slow;
  }

  void check_counts(const std::vector<int>& counts) const {
    if (counts.size() != setup.letters.size()) throw std::invalid_argument("characters: one count per letter is required");
    for (const int n : counts) {
      if (n < 0) throw std::invalid_argument("characters: counts must be non-negative");
    }
  }

  std::int64_t multiplicity(const std::vector<int>& counts, const Irrep* lambda) {
    check_counts(counts);
    std::vector<Key> keys;
    if (lambda != nullptr) {
      bool possible = true;
      keys = target_keys(*lambda, possible);
      if (!possible) return 0;
    }
    const std::vector<Key>* target = lambda != nullptr ? &keys : nullptr;
    if (!use_slow) {
      try {
        return fast.multiplicity(counts, target);
      } catch (const Overflow&) {
        use_slow = true;
      }
    }
    return big().multiplicity(counts, target);
  }

  std::int64_t twisted(const std::vector<int>& counts, const std::vector<int>& factors, const std::vector<std::int64_t>& sign) {
    check_counts(counts);
    std::vector<int> twist(setup.clusters.size(), 0);
    for (const int factor : factors) {
      if (factor < 0 || factor >= static_cast<int>(setup.clusters.size()))
        throw std::invalid_argument("characters: a twisted count names a missing factor");
      const Cluster& c = setup.clusters[static_cast<std::size_t>(factor)];
      if (c.factor.type != GroupType::su || c.factor.n < 2)
        throw std::invalid_argument("characters: the twisted count needs an SU(n) factor, not " + display_name(c.factor));
      for (const PartDef& p : c.parts)
        if (p.kind != RepKind::adjoint)
          throw std::invalid_argument("characters: charge conjugation on a part other than the adjoint of " +
                                      display_name(c.factor) + " (not supported yet)");
      twist[static_cast<std::size_t>(factor)] = c.factor.n;
    }
    if (sign.size() != setup.letters.size()) throw std::invalid_argument("characters: one sign per letter is required");
    for (const std::int64_t s : sign)
      if (s != 1 && s != -1) throw std::invalid_argument("characters: a letter sign must be +1 or -1");
    if (!use_slow) {
      try {
        return fast.twisted(counts, twist, sign);
      } catch (const Overflow&) {
        use_slow = true;
      }
    }
    return big().twisted(counts, twist, sign);
  }

  std::vector<std::pair<Irrep, std::int64_t>> decompose(const std::vector<int>& counts) {
    check_counts(counts);
    std::vector<std::pair<std::vector<Key>, std::int64_t>> raw;
    bool done = false;
    if (!use_slow) {
      try {
        raw = fast.decompose(counts);
        done = true;
      } catch (const Overflow&) {
        use_slow = true;
      }
    }
    if (!done) raw = big().decompose(counts);
    std::vector<std::pair<Irrep, std::int64_t>> out;
    out.reserve(raw.size());
    for (const auto& [keys, m] : raw) {
      Irrep ir;
      ir.dynkin.resize(setup.group.size());
      ir.charge.resize(setup.group.size());
      for (std::size_t f = 0; f < setup.clusters.size(); ++f) {
        const Cluster& c = setup.clusters[f];
        std::array<int, kMaxWidth> x{};
        unpack_key(c, keys[f], x.data());
        for (const Block& b : c.blocks) {
          std::vector<int>& dyn = ir.dynkin[static_cast<std::size_t>(b.group)];
          dyn.assign(static_cast<std::size_t>(b.rank), 0);
          coords_to_dynkin(b.type, b.rank, x.data() + b.ss_off, dyn.data());
          std::vector<Rational>& ch = ir.charge[static_cast<std::size_t>(b.group)];
          for (int j = 0; j < b.abelian; ++j) ch.push_back(Rational(x[static_cast<std::size_t>(b.ab_off + j)], c.ascale));
        }
      }
      out.emplace_back(std::move(ir), m);
    }
    std::sort(out.begin(), out.end(), [](const auto& a, const auto& b) {
      if (a.first.dynkin != b.first.dynkin) return a.first.dynkin < b.first.dynkin;
      return a.first.charge < b.first.charge;
    });
    return out;
  }
};

SectorSpaces::SectorSpaces(std::vector<GroupFactor> factors, std::vector<LetterRep> letters, std::vector<Restriction> restrictions)
    : impl_(std::make_unique<Impl>(std::move(factors), std::move(letters), restrictions)) {}

SectorSpaces::~SectorSpaces() = default;
SectorSpaces::SectorSpaces(SectorSpaces&&) noexcept = default;
SectorSpaces& SectorSpaces::operator=(SectorSpaces&&) noexcept = default;

const std::vector<GroupFactor>& SectorSpaces::group() const { return impl_->setup.group; }

std::int64_t SectorSpaces::invariants(const std::vector<int>& counts) { return impl_->multiplicity(counts, nullptr); }

std::int64_t SectorSpaces::twisted_invariants(const std::vector<int>& counts, const std::vector<int>& factors,
                                              const std::vector<std::int64_t>& sign) {
  return impl_->twisted(counts, factors, sign);
}

std::int64_t SectorSpaces::multiplicity(const std::vector<int>& counts, const Irrep& lambda) {
  return impl_->multiplicity(counts, &lambda);
}

std::vector<std::pair<Irrep, std::int64_t>> SectorSpaces::decompose(const std::vector<int>& counts) {
  return impl_->decompose(counts);
}

}  // namespace mqm::group
