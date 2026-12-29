// The general Clifford core for Spin(d) (docs/DESIGN.md §4.1, D8; docs/MODEL_FORMAT.md §5, §10.4).
//
// Construction. Every matrix is a signed real Pauli string: a tensor product of the 2 x 2 matrices
//   1,  x = [[0, 1], [1, 0]],  e = [[0, 1], [-1, 0]],  z = [[1, 0], [0, -1]],
// the first factor acting on the most significant bit of the row and column index. A string is symmetric when it
// has an even number of e factors and antisymmetric otherwise; two strings commute or anticommute.
//
//   - d = 1: gamma = (1), on R^1.
//   - 2 <= d <= 8, on R^n with n = 2^k (k = 1, 2, 3, 3, 4, 4, 4): take mutually anticommuting antisymmetric strings
//     u_1, ..., u_q on k - 1 qubits (the units of a Clifford algebra with negative squares, written out below:
//     none for k = 1, e for k = 2, three quaternion units for k = 3, seven octonion units for k = 4). Then
//       gamma = 1 (x) x,  u_1 (x) e, ..., u_q (x) e,  and 1 (x) z when d is not a multiple of 4,
//     with q = d - 2, or q = d - 1 when d is a multiple of 4. The strings u (x) e are symmetric because u is
//     antisymmetric. When d is a multiple of 4 the orientation is (u_1 ... u_q) (x) (x e^q), and u_1 ... u_q = +-1
//     (q = 3 quaternion units, q = 7 octonion units), so the orientation is +-(1 (x) z): diagonal.
//   - d > 8 (Bott periodicity, n(d) = 16 n(d - 8)): with beta_0..beta_7 the matrices of d = 8 and Theta their
//     orientation (symmetric, Theta^2 = 1, anticommuting with every beta_j),
//       gamma_j = beta_j (x) 1 for j = 0..7,  gamma_{8+i} = Theta (x) gamma'_i for the matrices gamma' of d - 8.
//     When d is a multiple of 4 the orientation is Theta (x) (orientation of d - 8): diagonal again.
//
// So the orientation is a diagonal matrix of signs whenever the halves spinor+ and spinor- exist (tensor/basis.h).
//
// Commutant. Conjugation by a gamma maps each Pauli string to plus or minus itself, and the strings form a basis of
// the real matrices, so the commutant is spanned by the strings that commute with every gamma. Those form a linear
// space over GF(2) (the kernel of the commutation form), computed by elimination; the antisymmetric strings in it are
// the basis returned. With three of them (the quaternion case) the third is replaced by the product of the first two,
// so that R_0 R_1 = R_2.
//
// Verification. Before a module is returned, every property in the header is checked exactly on the matrices
// themselves: entries in {-1, 0, 1} with one nonzero entry per row and column, symmetry, the Clifford relations, the
// orientation, and for the commutant: antisymmetry, commutation with every gamma, linear independence (Gram matrix of
// the trace form), and its dimension against the exact dimension of the whole antisymmetric commutant. That
// dimension is computed from the linear equations R gamma_I = gamma_I R, R^T = -R directly: since every gamma has
// one nonzero entry per row and column, each equation relates two entries of R by a sign, and a signed union-find
// over the entries gives the exact dimension of the solution space.
#include "tensor/clifford.h"

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "group/group.h"
#include "tensor/sparse_qi.h"

namespace mqm::tensor {

namespace {

using exact::DenseMatrix;
using exact::QI;
using exact::Rational;
using detail::SparseQI;

constexpr int kMaxDimension = 16;

// A signed real Pauli string on k qubits. Column c has its only nonzero entry in row c ^ x, with value
//   sign * (-1)^(popcount(z & c) + popcount(x & z)).
struct Pauli {
  int k = 0;
  std::uint32_t x = 0;
  std::uint32_t z = 0;
  int sign = 1;
};

int parity_sign(std::uint32_t bits) { return (std::popcount(bits) % 2 == 0) ? 1 : -1; }

int value_at(const Pauli& p, std::uint32_t column) { return p.sign * parity_sign(p.z & column) * parity_sign(p.x & p.z); }

Pauli identity_pauli(int k) { return Pauli{k, 0, 0, 1}; }

Pauli from_text(const char* text) {
  Pauli p;
  for (const char* c = text; *c != '\0'; ++c) {
    p.x <<= 1;
    p.z <<= 1;
    ++p.k;
    switch (*c) {
      case '1': break;
      case 'x': p.x |= 1; break;
      case 'z': p.z |= 1; break;
      case 'e': p.x |= 1; p.z |= 1; break;
      default: throw std::logic_error("clifford: bad Pauli factor in a construction table");
    }
  }
  return p;
}

Pauli kron(const Pauli& a, const Pauli& b) {
  return Pauli{a.k + b.k, (a.x << b.k) | b.x, (a.z << b.k) | b.z, a.sign * b.sign};
}

Pauli product(const Pauli& a, const Pauli& b) {
  if (a.k != b.k) throw std::logic_error("clifford: product of Pauli strings of different lengths");
  Pauli p{a.k, a.x ^ b.x, a.z ^ b.z, 1};
  // Column 0 of a b: b sends it to row b.x, then a sends that to row a.x ^ b.x.
  p.sign = value_at(a, b.x) * value_at(b, 0) * parity_sign(p.x & p.z);
  return p;
}

bool same_string(const Pauli& a, const Pauli& b) { return a.k == b.k && a.x == b.x && a.z == b.z; }

bool symmetric(const Pauli& p) { return std::popcount(p.x & p.z) % 2 == 0; }

bool commute(const Pauli& a, const Pauli& b) { return (std::popcount(a.x & b.z) + std::popcount(a.z & b.x)) % 2 == 0; }

DenseMatrix to_dense(const Pauli& p) {
  const int n = 1 << p.k;
  DenseMatrix m(n, n);
  for (std::uint32_t c = 0; c < static_cast<std::uint32_t>(n); ++c) {
    m.at(static_cast<int>(c ^ p.x), static_cast<int>(c)) = QI(value_at(p, c));
  }
  return m;
}

// Mutually anticommuting antisymmetric strings on 1, 2 and 3 qubits.
constexpr const char* kUnits1[] = {"e"};
constexpr const char* kUnits2[] = {"1e", "ex", "ez"};
constexpr const char* kUnits3[] = {"ex1", "ez1", "x1e", "z1e", "eee", "1ex", "1ez"};

std::vector<Pauli> units(int qubits) {
  std::vector<Pauli> out;
  auto take = [&](const auto& table) {
    for (const char* t : table) out.push_back(from_text(t));
  };
  switch (qubits) {
    case 0: break;
    case 1: take(kUnits1); break;
    case 2: take(kUnits2); break;
    case 3: take(kUnits3); break;
    default: throw std::logic_error("clifford: no unit table");
  }
  return out;
}

int qubits_for(int d) {
  const int n = group::dimension(group::GroupFactor{std::string(), group::GroupType::spin, d, group::Role::global},
                                 group::RepKind::spinor);
  if (n < 1 || !std::has_single_bit(static_cast<unsigned>(n))) {
    throw std::logic_error("clifford: module dimension is not a power of two");
  }
  return std::countr_zero(static_cast<unsigned>(n));
}

Pauli ordered_product(const std::vector<Pauli>& g) {
  Pauli p = identity_pauli(g.empty() ? 0 : g.front().k);
  for (const auto& x : g) p = product(p, x);
  return p;
}

std::vector<Pauli> construct_gammas(int d) {
  if (d == 1) return {identity_pauli(0)};
  const int k = qubits_for(d);
  if (d <= 8) {
    const std::vector<Pauli> u = units(k - 1);
    const int q = (d % 4 == 0) ? d - 1 : d - 2;
    if (q < 0 || q > static_cast<int>(u.size())) throw std::logic_error("clifford: unit table too short");
    const Pauli one = identity_pauli(k - 1);
    std::vector<Pauli> g;
    g.push_back(kron(one, from_text("x")));
    for (int i = 0; i < q; ++i) g.push_back(kron(u[static_cast<std::size_t>(i)], from_text("e")));
    if (d % 4 != 0) g.push_back(kron(one, from_text("z")));
    return g;
  }
  const std::vector<Pauli> beta = construct_gammas(8);
  const Pauli theta = ordered_product(beta);
  const std::vector<Pauli> lower = construct_gammas(d - 8);
  const Pauli one_lower = identity_pauli(lower.front().k);
  std::vector<Pauli> g;
  for (const auto& b : beta) g.push_back(kron(b, one_lower));
  for (const auto& l : lower) g.push_back(kron(theta, l));
  return g;
}

// The strings commuting with every gamma, as a GF(2) kernel; returns its antisymmetric elements (sign +1).
std::vector<Pauli> construct_commutant(const std::vector<Pauli>& gammas, int k) {
  const int bits = 2 * k;  // w = x_w | (z_w << k)
  std::vector<std::uint32_t> rows;
  const std::uint32_t low = (k == 0) ? 0u : ((1u << k) - 1u);
  for (const auto& g : gammas) rows.push_back((g.z & low) | ((g.x & low) << k));  // row . w = z.x_w + x.z_w
  // Reduced row echelon form over GF(2).
  std::vector<int> pivot_of_row;
  std::size_t r = 0;
  for (int col = 0; col < bits && r < rows.size(); ++col) {
    const std::uint32_t mask = 1u << col;
    std::size_t p = r;
    while (p < rows.size() && !(rows[p] & mask)) ++p;
    if (p == rows.size()) continue;
    std::swap(rows[r], rows[p]);
    for (std::size_t i = 0; i < rows.size(); ++i) {
      if (i != r && (rows[i] & mask)) rows[i] ^= rows[r];
    }
    pivot_of_row.push_back(col);
    ++r;
  }
  std::vector<bool> is_pivot(static_cast<std::size_t>(bits), false);
  for (int c : pivot_of_row) is_pivot[static_cast<std::size_t>(c)] = true;
  std::vector<std::uint32_t> kernel_basis;
  for (int f = 0; f < bits; ++f) {
    if (is_pivot[static_cast<std::size_t>(f)]) continue;
    std::uint32_t v = 1u << f;
    for (std::size_t i = 0; i < pivot_of_row.size(); ++i) {
      if (rows[i] & (1u << f)) v |= 1u << pivot_of_row[i];
    }
    kernel_basis.push_back(v);
  }
  if (kernel_basis.size() > 16) throw std::logic_error("clifford: commutant kernel unexpectedly large");
  std::vector<std::uint32_t> elements;
  for (std::uint32_t s = 1; s < (1u << kernel_basis.size()); ++s) {
    std::uint32_t w = 0;
    for (std::size_t i = 0; i < kernel_basis.size(); ++i) {
      if (s & (1u << i)) w ^= kernel_basis[i];
    }
    elements.push_back(w);
  }
  std::sort(elements.begin(), elements.end());
  std::vector<Pauli> out;
  for (std::uint32_t w : elements) {
    Pauli p{k, w & low, (w >> k) & low, 1};
    if (!symmetric(p)) out.push_back(p);
  }
  for (const auto& p : out) {
    for (const auto& g : gammas) {
      if (!commute(p, g)) throw std::logic_error("clifford: commutant element does not commute");
    }
  }
  if (out.size() == 3) {
    const Pauli third = product(out[0], out[1]);
    if (!same_string(third, out[2])) throw std::logic_error("clifford: commutant does not close as quaternion units");
    out[2] = third;
  }
  return out;
}

// ----- exact verification on the dense matrices -----

[[noreturn]] void fail(int d, const std::string& what) {
  throw std::logic_error("clifford: Spin(" + std::to_string(d) + ") module fails verification: " + what);
}

// Signed union-find over the strictly upper entries R[i][j], i < j, of an antisymmetric matrix.
class SignedUnionFind {
 public:
  explicit SignedUnionFind(int n)
      : n_(n), parent_(static_cast<std::size_t>(n) * static_cast<std::size_t>(n)),
        sign_(parent_.size(), 1), zero_(parent_.size(), 0) {
    for (std::size_t v = 0; v < parent_.size(); ++v) parent_[v] = static_cast<int>(v);
  }

  // The variable and sign of entry R[i][j] (R[j][i] = -R[i][j]); variable -1 for the diagonal, which is zero.
  std::pair<int, int> ref(int i, int j) const {
    if (i == j) return {-1, 0};
    if (i < j) return {i * n_ + j, 1};
    return {j * n_ + i, -1};
  }

  // Imposes a R[ia][ja] = b R[ib][jb] for signs a, b.
  void relate(int ia, int ja, int a, int ib, int jb, int b) {
    auto [va, sa] = ref(ia, ja);
    auto [vb, sb] = ref(ib, jb);
    if (va < 0 && vb < 0) return;
    if (va < 0) { set_zero(vb); return; }
    if (vb < 0) { set_zero(va); return; }
    // R_va = s R_vb with s = (a sa) (b sb), since a sa R_va = b sb R_vb and the signs are +-1.
    const int s = a * sa * b * sb;
    auto [ra, pa] = find(va);  // R_va = pa R_ra
    auto [rb, pb] = find(vb);
    if (ra == rb) {
      if (pa != s * pb) zero_[static_cast<std::size_t>(ra)] = 1;
      return;
    }
    // pa R_ra = s pb R_rb, so R_ra = pa s pb R_rb.
    parent_[static_cast<std::size_t>(ra)] = rb;
    sign_[static_cast<std::size_t>(ra)] = pa * s * pb;
    if (zero_[static_cast<std::size_t>(ra)]) zero_[static_cast<std::size_t>(rb)] = 1;
  }

  int free_dimension() {
    int count = 0;
    for (int i = 0; i < n_; ++i) {
      for (int j = i + 1; j < n_; ++j) {
        const int v = i * n_ + j;
        auto [r, p] = find(v);
        (void)p;
        if (r == v && !zero_[static_cast<std::size_t>(v)]) ++count;
      }
    }
    return count;
  }

 private:
  std::pair<int, int> find(int v) {
    int s = 1;
    int r = v;
    while (parent_[static_cast<std::size_t>(r)] != r) {
      s *= sign_[static_cast<std::size_t>(r)];
      r = parent_[static_cast<std::size_t>(r)];
    }
    // Path compression: point every visited variable straight at the root, with its sign to the root.
    int cur = v;
    int cur_sign = s;
    while (parent_[static_cast<std::size_t>(cur)] != cur) {
      const int next = parent_[static_cast<std::size_t>(cur)];
      const int next_sign = cur_sign * sign_[static_cast<std::size_t>(cur)];
      parent_[static_cast<std::size_t>(cur)] = r;
      sign_[static_cast<std::size_t>(cur)] = cur_sign;
      cur = next;
      cur_sign = next_sign;
    }
    return {r, s};
  }

  void set_zero(int v) { zero_[static_cast<std::size_t>(find(v).first)] = 1; }

  int n_;
  std::vector<int> parent_;
  std::vector<int> sign_;
  std::vector<char> zero_;
};

// One nonzero entry per row and per column, each +1 or -1: the column of row i and its sign, and the row of column j
// and its sign.
struct Monomial {
  std::vector<int> col_of_row, sign_of_row, row_of_col, sign_of_col;
};

Monomial monomial_of(const SparseQI& g, int d) {
  const int n = g.rows;
  Monomial m{std::vector<int>(static_cast<std::size_t>(n), -1), std::vector<int>(static_cast<std::size_t>(n), 0),
             std::vector<int>(static_cast<std::size_t>(n), -1), std::vector<int>(static_cast<std::size_t>(n), 0)};
  for (int i = 0; i < n; ++i) {
    const auto& row = g.row[static_cast<std::size_t>(i)];
    if (row.size() != 1) fail(d, "a gamma matrix has a row without exactly one nonzero entry");
    const auto& [c, v] = row.front();
    int s = 0;
    if (v == QI(1)) s = 1;
    else if (v == QI(-1)) s = -1;
    else fail(d, "a gamma matrix has an entry outside {-1, 0, 1}");
    if (m.row_of_col[static_cast<std::size_t>(c)] >= 0) fail(d, "a gamma matrix has a column with two nonzero entries");
    m.col_of_row[static_cast<std::size_t>(i)] = c;
    m.sign_of_row[static_cast<std::size_t>(i)] = s;
    m.row_of_col[static_cast<std::size_t>(c)] = i;
    m.sign_of_col[static_cast<std::size_t>(c)] = s;
  }
  return m;
}

void verify(const CliffordModule& m) {
  const int d = m.d;
  const int n = m.n;
  const group::GroupFactor spin{std::string(), group::GroupType::spin, d, group::Role::global};
  if (n != group::dimension(spin, group::RepKind::spinor)) fail(d, "module dimension");
  if (static_cast<int>(m.commutant.size()) != group::dimension(spin, group::RepKind::commutant)) {
    fail(d, "number of commutant matrices");
  }
  if (static_cast<int>(m.gamma.size()) != d) fail(d, "number of gamma matrices");
  std::vector<SparseQI> g;
  for (const auto& x : m.gamma) {
    if (x.rows != n || x.cols != n) fail(d, "gamma matrix size");
    g.push_back(detail::to_sparse(x));
  }
  for (const auto& x : g) {
    (void)monomial_of(x, d);  // entries in {-1, 0, 1}, one per row and column
    if (!detail::equal(x, detail::transpose(x))) fail(d, "a gamma matrix is not symmetric");
  }
  const SparseQI two = detail::scale(QI(2), SparseQI::identity(n));
  for (int i = 0; i < d; ++i) {
    for (int j = i; j < d; ++j) {
      const SparseQI ac = detail::add(detail::multiply(g[static_cast<std::size_t>(i)], g[static_cast<std::size_t>(j)]),
                                      detail::multiply(g[static_cast<std::size_t>(j)], g[static_cast<std::size_t>(i)]));
      if (i == j ? !detail::equal(ac, two) : !detail::is_zero(ac)) fail(d, "Clifford relation");
    }
  }
  SparseQI orient = SparseQI::identity(n);
  for (const auto& x : g) orient = detail::multiply(orient, x);
  if (m.orientation.rows != n || m.orientation.cols != n || !detail::equal(orient, detail::to_sparse(m.orientation))) {
    fail(d, "orientation");
  }
  // Commutant: defining property.
  std::vector<SparseQI> r;
  for (const auto& x : m.commutant) {
    if (x.rows != n || x.cols != n) fail(d, "commutant matrix size");
    for (const auto& v : x.a) {
      if (!v.is_real()) fail(d, "a commutant matrix is not real");
    }
    r.push_back(detail::to_sparse(x));
    if (!detail::equal(detail::transpose(r.back()), detail::scale(QI(-1), r.back()))) {
      fail(d, "a commutant matrix is not antisymmetric");
    }
    for (const auto& y : g) {
      if (!detail::is_zero(detail::commutator(r.back(), y))) fail(d, "a commutant matrix does not commute with a gamma");
    }
  }
  // Linear independence: the Gram matrix of Tr(R_a^T R_b) is invertible.
  if (!r.empty()) {
    DenseMatrix gram(static_cast<int>(r.size()), static_cast<int>(r.size()));
    for (std::size_t a = 0; a < r.size(); ++a) {
      for (std::size_t b = 0; b < r.size(); ++b) {
        gram.at(static_cast<int>(a), static_cast<int>(b)) = detail::trace_of_product(detail::transpose(r[a]), r[b]);
      }
    }
    try {
      (void)exact::inverse(gram);
    } catch (const std::domain_error&) {
      fail(d, "the commutant matrices are linearly dependent");
    }
  }
  // Spanning: the exact dimension of {R : R^T = -R, R gamma_I = gamma_I R for all I}.
  SignedUnionFind uf(n);
  for (const auto& x : g) {
    const Monomial mo = monomial_of(x, d);
    for (int i = 0; i < n; ++i) {
      for (int j = 0; j < n; ++j) {
        // (R gamma)_ij = t_j R[i][sigma(j)],  (gamma R)_ij = s_i R[pi(i)][j].
        const auto sj = static_cast<std::size_t>(j);
        const auto si = static_cast<std::size_t>(i);
        uf.relate(i, mo.row_of_col[sj], mo.sign_of_col[sj], mo.col_of_row[si], j, mo.sign_of_row[si]);
      }
    }
  }
  if (uf.free_dimension() != static_cast<int>(m.commutant.size())) {
    fail(d, "the commutant basis does not span the whole commutant");
  }
}

std::unique_ptr<CliffordModule> build(int d) {
  const std::vector<Pauli> gammas = construct_gammas(d);
  const int k = gammas.front().k;
  auto m = std::make_unique<CliffordModule>();
  m->d = d;
  m->n = 1 << k;
  for (const auto& g : gammas) m->gamma.push_back(to_dense(g));
  m->orientation = to_dense(ordered_product(gammas));
  for (const auto& r : construct_commutant(gammas, k)) m->commutant.push_back(to_dense(r));
  verify(*m);
  return m;
}

}  // namespace

namespace detail {

std::vector<SparseQI> sparse_gammas(const CliffordModule& m) {
  if (m.d < 1 || static_cast<int>(m.gamma.size()) != m.d) {
    throw std::invalid_argument("clifford: the module does not hold d gamma matrices");
  }
  std::vector<SparseQI> g;
  for (const auto& x : m.gamma) {
    if (x.rows != m.n || x.cols != m.n) throw std::invalid_argument("clifford: gamma matrix of the wrong size");
    g.push_back(detail::to_sparse(x));
  }
  return g;
}

SparseQI gamma_product(const std::vector<SparseQI>& g, int n, const std::vector<int>& indices) {
  SparseQI p = SparseQI::identity(n);
  for (int i : indices) p = multiply(p, g[static_cast<std::size_t>(i)]);
  return p;
}

}  // namespace detail

const CliffordModule& real_clifford_module(int d) {
  if (d < 1 || d > kMaxDimension) {
    throw std::invalid_argument("clifford: Spin(d) modules are built for 1 <= d <= 16, not d = " + std::to_string(d));
  }
  static std::array<std::once_flag, kMaxDimension + 1> once;
  static std::array<std::unique_ptr<CliffordModule>, kMaxDimension + 1> cache;
  const auto i = static_cast<std::size_t>(d);
  std::call_once(once[i], [&] { cache[i] = build(d); });
  return *cache[i];
}

DenseMatrix gamma_antisymmetrized(const CliffordModule& m, const std::vector<int>& indices) {
  const std::vector<SparseQI> g = detail::sparse_gammas(m);
  std::vector<bool> seen(static_cast<std::size_t>(m.d), false);
  bool repeated = false;
  for (int i : indices) {
    if (i < 0 || i >= m.d) {
      throw std::invalid_argument("clifford: GammaAS index " + std::to_string(i) + " outside 0.." +
                                  std::to_string(m.d - 1));
    }
    if (seen[static_cast<std::size_t>(i)]) repeated = true;
    seen[static_cast<std::size_t>(i)] = true;
  }
  if (repeated) return DenseMatrix(m.n, m.n);
  return detail::to_dense(detail::gamma_product(g, m.n, indices));
}

std::vector<DenseMatrix> spin_generators(const CliffordModule& m) {
  const std::vector<SparseQI> g = detail::sparse_gammas(m);
  const QI half(Rational(1, 2));
  std::vector<DenseMatrix> out;
  for (int i = 0; i < m.d; ++i) {
    for (int j = i + 1; j < m.d; ++j) {
      out.push_back(detail::to_dense(
          detail::scale(half, detail::multiply(g[static_cast<std::size_t>(i)], g[static_cast<std::size_t>(j)]))));
    }
  }
  return out;
}

}  // namespace mqm::tensor
