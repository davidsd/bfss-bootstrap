// Unit tests of the weights of the primitive representations, the Weyl dimension formula and the Lie data.
#include <algorithm>
#include <stdexcept>

#include "exact/dense.h"
#include "exact/qi.h"
#include "support.h"
#include "tensor/clifford.h"

using namespace characters_test;

namespace {

std::int64_t total_multiplicity(const Weights& w) {
  std::int64_t sum = 0;
  for (const auto m : w.multiplicity) sum += m;
  return sum;
}

bool sorted_and_distinct(const Weights& w) {
  const std::size_t width = static_cast<std::size_t>(w.width);
  for (std::size_t k = 1; k < w.multiplicity.size(); ++k) {
    const auto a = std::vector<std::int32_t>(w.coords.begin() + (k - 1) * width, w.coords.begin() + k * width);
    const auto b = std::vector<std::int32_t>(w.coords.begin() + k * width, w.coords.begin() + (k + 1) * width);
    if (!(a < b)) return false;
  }
  for (const auto m : w.multiplicity) {
    if (m <= 0) return false;
  }
  return w.coords.size() == w.multiplicity.size() * width;
}

const RepKind kAllKinds[] = {RepKind::vector,      RepKind::spinor,          RepKind::spinor_plus,
                             RepKind::spinor_minus, RepKind::adjoint,        RepKind::fundamental,
                             RepKind::antifundamental, RepKind::charge,      RepKind::commutant};

// Every primitive representation of the factors the brief lists: the multiplicities sum to group::dimension.
void multiplicities_sum_to_dimension() {
  std::vector<GroupFactor> factors;
  for (int d = 1; d <= 10; ++d) {
    factors.push_back(fac(GroupType::spin, d));
    factors.push_back(fac(GroupType::so, d));
  }
  for (int n = 2; n <= 4; ++n) {
    factors.push_back(fac(GroupType::su, n));
    factors.push_back(fac(GroupType::u, n));
  }
  for (int n = 1; n <= 3; ++n) factors.push_back(fac(GroupType::sp, n));
  factors.push_back(fac(GroupType::u1, 0));
  for (const GroupFactor& g : factors) {
    const FactorLie lie = lie_data(g);
    for (const RepKind kind : kAllKinds) {
      int expected = -1;
      try {
        expected = dimension(g, kind);
      } catch (const std::invalid_argument&) {
        CHECK_THROWS(weights(g, kind), std::invalid_argument);
        continue;
      }
      const Weights w = weights(g, kind, Rational(1, 3));
      CHECK(total_multiplicity(w) == expected);
      CHECK(w.width == lie.rank + lie.abelian);
      CHECK(sorted_and_distinct(w));
      CHECK(w.abelian_scale >= 1);
    }
  }
  // A charge: the single abelian weight, scaled.
  const Weights q = weights(fac(GroupType::u1, 0), RepKind::charge, Rational(3, 4));
  CHECK(q.width == 1 && q.abelian_scale == 4 && q.coords.size() == 1 && q.coords[0] == 3 && q.multiplicity[0] == 1);
  const Weights q0 = weights(fac(GroupType::u1, 0), RepKind::charge, Rational(-2));
  CHECK(q0.abelian_scale == 1 && q0.coords[0] == -2);
}

void abelian_and_spinor_weights() {
  // Spin(2): vector +-1, spinor +-1/2.
  const Weights v2 = weights(fac(GroupType::spin, 2), RepKind::vector);
  CHECK(v2.width == 1 && v2.abelian_scale == 1 && v2.coords == (std::vector<std::int32_t>{-1, 1}));
  const Weights s2 = weights(fac(GroupType::spin, 2), RepKind::spinor);
  CHECK(s2.width == 1 && s2.abelian_scale == 2 && s2.coords == (std::vector<std::int32_t>{-1, 1}));
  // U(n): fundamental +1, antifundamental -1, adjoint 0.
  const Weights f = weights(fac(GroupType::u, 3), RepKind::fundamental);
  CHECK(f.width == 3 && f.multiplicity.size() == 3);
  for (std::size_t k = 0; k < 3; ++k) CHECK(f.coords[k * 3 + 2] == 1);
  const Weights af = weights(fac(GroupType::u, 3), RepKind::antifundamental);
  for (std::size_t k = 0; k < 3; ++k) CHECK(af.coords[k * 3 + 2] == -1);
  const Weights ad = weights(fac(GroupType::u, 3), RepKind::adjoint);
  for (std::size_t k = 0; k < ad.multiplicity.size(); ++k) CHECK(ad.coords[k * 3 + 2] == 0);
  // Spinor multiplicities: 1 for d = 1, 2, 8, 9 and 2 for d = 3 to 7, 1 for d = 10.
  const int expect[] = {0, 1, 1, 2, 2, 2, 2, 2, 1, 1, 1};
  for (int d = 1; d <= 10; ++d) {
    const Weights w = weights(fac(GroupType::spin, d), RepKind::spinor);
    for (const auto m : w.multiplicity) CHECK(m == expect[d]);
    CHECK(w.multiplicity.size() == (std::size_t{1} << (d / 2)));
  }
  // The adjoint of Spin(9): 32 roots (of B_4: 4 * 2 * 4 + 8 = 40 roots; with the zero weight of multiplicity 4: 36 + 4).
  const Weights a9 = weights(fac(GroupType::spin, 9), RepKind::adjoint);
  CHECK(total_multiplicity(a9) == 36);
  CHECK(a9.multiplicity.size() == 33);  // 32 roots and the zero weight
  // The adjoint of Sp(2): 8 long and short roots, plus the zero weight of multiplicity 2.
  const Weights asp = weights(fac(GroupType::sp, 2), RepKind::adjoint);
  CHECK(total_multiplicity(asp) == 10 && asp.multiplicity.size() == 9);
  // Commutants.
  CHECK(weights(fac(GroupType::spin, 9), RepKind::commutant).multiplicity.empty());
  CHECK(weights(fac(GroupType::spin, 4), RepKind::commutant).multiplicity == (std::vector<std::int64_t>{3}));
}

bool has_weight(const Weights& w, const std::vector<std::int32_t>& labels) {
  const std::size_t width = static_cast<std::size_t>(w.width);
  for (std::size_t k = 0; k < w.multiplicity.size(); ++k) {
    if (std::equal(labels.begin(), labels.end(), w.coords.begin() + k * width)) return true;
  }
  return false;
}

// The irreducible primitive representations: the dominant weight they are generated by occurs among their weights, and
// the Weyl dimension of that highest weight equals the number of weights (counted with multiplicity, divided by the
// copies of the real module).
void primitive_dimensions_agree_with_weyl() {
  for (int d = 3; d <= 10; ++d) {
    const GroupFactor g = fac(GroupType::spin, d);
    const std::size_t r = static_cast<std::size_t>(lie_data(g).rank);
    std::vector<int> vec(r, 0);
    vec[0] = 1;
    if (d == 3) vec[0] = 2;  // B_1: the vector is the root
    if (d == 4) vec = {1, 1};  // D_2: the vector is (1/2, 1/2) in the labels of the two SU(2) factors
    CHECK(has_weight(weights(g, RepKind::vector), std::vector<std::int32_t>(vec.begin(), vec.end())));
    CHECK(irrep_dimension(g, vec) == d);
    // The spinor: node r (B_r) or the two end nodes (D_r); multiplicity 2 for d = 3..7.
    const Weights s = weights(g, RepKind::spinor);
    const std::int64_t copies = s.multiplicity[0];
    std::vector<int> top(r, 0);
    top[r - 1] = 1;
    CHECK(has_weight(s, std::vector<std::int32_t>(top.begin(), top.end())));
    if (d % 2 == 1) {
      CHECK(irrep_dimension(g, top) * copies == total_multiplicity(s));
    } else {
      std::vector<int> other(r, 0);
      other[r - 2] = 1;
      CHECK(has_weight(s, std::vector<std::int32_t>(other.begin(), other.end())));
      CHECK((irrep_dimension(g, top) + irrep_dimension(g, other)) * copies == total_multiplicity(s));
    }
    // The adjoint: the highest root.
    std::vector<int> root(r, 0);
    if (d == 3) root[0] = 2;
    if (d == 5) root[1] = 2;
    if (d == 6) root[1] = root[2] = 1;
    if (d == 7 || d == 9) root[1] = 1;
    if (d >= 8 && d % 2 == 0) root[1] = 1;
    if (d != 4) {
      CHECK(has_weight(weights(g, RepKind::adjoint), std::vector<std::int32_t>(root.begin(), root.end())));
      CHECK(irrep_dimension(g, root) == d * (d - 1) / 2);
    }
  }
  for (int n = 2; n <= 4; ++n) {
    const GroupFactor g = fac(GroupType::su, n);
    std::vector<int> fund(static_cast<std::size_t>(n - 1), 0);
    fund[0] = 1;
    std::vector<int> anti(static_cast<std::size_t>(n - 1), 0);
    anti[static_cast<std::size_t>(n - 2)] = 1;
    std::vector<int> adj = fund;
    adj[static_cast<std::size_t>(n - 2)] += 1;
    CHECK(has_weight(weights(g, RepKind::fundamental), std::vector<std::int32_t>(fund.begin(), fund.end())));
    CHECK(has_weight(weights(g, RepKind::antifundamental), std::vector<std::int32_t>(anti.begin(), anti.end())));
    CHECK(has_weight(weights(g, RepKind::adjoint), std::vector<std::int32_t>(adj.begin(), adj.end())));
    CHECK(irrep_dimension(g, fund) == n && irrep_dimension(g, anti) == n && irrep_dimension(g, adj) == n * n - 1);
  }
  for (int n = 1; n <= 3; ++n) {
    const GroupFactor g = fac(GroupType::sp, n);
    std::vector<int> fund(static_cast<std::size_t>(n), 0);
    fund[0] = 1;
    std::vector<int> adj(static_cast<std::size_t>(n), 0);
    adj[0] = 2;
    CHECK(has_weight(weights(g, RepKind::fundamental), std::vector<std::int32_t>(fund.begin(), fund.end())));
    CHECK(has_weight(weights(g, RepKind::adjoint), std::vector<std::int32_t>(adj.begin(), adj.end())));
    CHECK(irrep_dimension(g, fund) == 2 * n && irrep_dimension(g, adj) == n * (2 * n + 1));
  }
}

void dimensions() {
  const auto dim = [](GroupType t, int n, std::vector<int> a) { return irrep_dimension(fac(t, n), a); };
  // Spin(9) = B_4.
  CHECK(dim(GroupType::spin, 9, {1, 0, 0, 0}) == 9);
  CHECK(dim(GroupType::spin, 9, {0, 0, 0, 1}) == 16);
  CHECK(dim(GroupType::spin, 9, {0, 1, 0, 0}) == 36);
  CHECK(dim(GroupType::spin, 9, {2, 0, 0, 0}) == 44);
  CHECK(dim(GroupType::spin, 9, {0, 0, 1, 0}) == 84);
  CHECK(dim(GroupType::spin, 9, {0, 0, 0, 2}) == 126);
  CHECK(dim(GroupType::spin, 9, {1, 0, 0, 1}) == 128);
  // Spin(10) = D_5, Spin(8) = D_4, Spin(7) = B_3, Spin(6), Spin(5), Spin(4), Spin(3).
  CHECK(dim(GroupType::spin, 10, {1, 0, 0, 0, 0}) == 10);
  CHECK(dim(GroupType::spin, 10, {0, 0, 0, 0, 1}) == 16);
  CHECK(dim(GroupType::spin, 10, {0, 0, 0, 1, 0}) == 16);
  CHECK(dim(GroupType::spin, 10, {0, 1, 0, 0, 0}) == 45);
  CHECK(dim(GroupType::spin, 10, {0, 0, 0, 0, 2}) == 126);
  CHECK(dim(GroupType::spin, 8, {1, 0, 0, 0}) == 8);
  CHECK(dim(GroupType::spin, 8, {0, 0, 0, 1}) == 8);
  CHECK(dim(GroupType::spin, 8, {0, 0, 1, 0}) == 8);
  CHECK(dim(GroupType::spin, 8, {0, 1, 0, 0}) == 28);
  CHECK(dim(GroupType::spin, 8, {2, 0, 0, 0}) == 35);
  CHECK(dim(GroupType::spin, 7, {0, 0, 1}) == 8);
  CHECK(dim(GroupType::spin, 7, {1, 0, 0}) == 7);
  CHECK(dim(GroupType::spin, 7, {0, 1, 0}) == 21);
  CHECK(dim(GroupType::spin, 7, {0, 0, 2}) == 35);
  CHECK(dim(GroupType::spin, 6, {1, 0, 0}) == 6);
  CHECK(dim(GroupType::spin, 6, {0, 0, 1}) == 4);
  CHECK(dim(GroupType::spin, 6, {0, 1, 0}) == 4);
  CHECK(dim(GroupType::spin, 6, {0, 1, 1}) == 15);
  CHECK(dim(GroupType::spin, 5, {1, 0}) == 5);
  CHECK(dim(GroupType::spin, 5, {0, 1}) == 4);
  CHECK(dim(GroupType::spin, 5, {0, 2}) == 10);
  CHECK(dim(GroupType::spin, 5, {1, 1}) == 16);
  CHECK(dim(GroupType::spin, 4, {2, 3}) == 12);
  CHECK(dim(GroupType::spin, 4, {0, 0}) == 1);
  CHECK(dim(GroupType::spin, 3, {2}) == 3);
  CHECK(dim(GroupType::spin, 3, {1}) == 2);
  CHECK(dim(GroupType::spin, 3, {4}) == 5);
  CHECK(dim(GroupType::spin, 1, {}) == 1 && dim(GroupType::spin, 2, {}) == 1 && dim(GroupType::u1, 0, {}) == 1);
  // SU(n).
  for (int a = 0; a < 6; ++a) CHECK(dim(GroupType::su, 2, {a}) == a + 1);
  CHECK(dim(GroupType::su, 3, {1, 0}) == 3);
  CHECK(dim(GroupType::su, 3, {1, 1}) == 8);
  CHECK(dim(GroupType::su, 3, {2, 0}) == 6);
  CHECK(dim(GroupType::su, 3, {3, 0}) == 10);
  CHECK(dim(GroupType::su, 3, {2, 2}) == 27);
  CHECK(dim(GroupType::su, 4, {0, 1, 0}) == 6);
  CHECK(dim(GroupType::su, 4, {1, 0, 1}) == 15);
  CHECK(dim(GroupType::su, 4, {2, 0, 0}) == 10);
  CHECK(dim(GroupType::su, 4, {0, 2, 0}) == 20);
  CHECK(dim(GroupType::u, 3, {1, 1}) == 8);
  // Sp(n).
  CHECK(dim(GroupType::sp, 1, {3}) == 4);
  CHECK(dim(GroupType::sp, 2, {1, 0}) == 4);
  CHECK(dim(GroupType::sp, 2, {0, 1}) == 5);
  CHECK(dim(GroupType::sp, 2, {2, 0}) == 10);
  CHECK(dim(GroupType::sp, 2, {0, 2}) == 14);
  CHECK(dim(GroupType::sp, 3, {1, 0, 0}) == 6);
  CHECK(dim(GroupType::sp, 3, {0, 1, 0}) == 14);
  CHECK(dim(GroupType::sp, 3, {0, 0, 1}) == 14);
  CHECK(dim(GroupType::sp, 3, {2, 0, 0}) == 21);
  // SO(n) and Spin(n) agree.
  CHECK(irrep_dimension(fac(GroupType::so, 9), {0, 1, 0, 0}) == 36);
  // The dimensions of the irreducible primitive representations agree with the number of their weights.
  CHECK(total_multiplicity(weights(fac(GroupType::spin, 9), RepKind::vector)) == 9);
  CHECK(irrep_dimension(fac(GroupType::su, 4), {0, 0, 1}) == 4);
  // Errors.
  CHECK_THROWS(irrep_dimension(fac(GroupType::spin, 9), {1, 0, 0}), std::invalid_argument);
  CHECK_THROWS(irrep_dimension(fac(GroupType::su, 3), {1, -1}), std::invalid_argument);
}

void lie_data_checks() {
  const auto cartan = [](GroupType t, int n) { return lie_data(fac(t, n)).cartan; };
  CHECK(cartan(GroupType::spin, 3) == (std::vector<int>{2}));
  CHECK(cartan(GroupType::spin, 4) == (std::vector<int>{2, 0, 0, 2}));
  // B_2: <alpha_1, alpha_2^vee> = -2, <alpha_2, alpha_1^vee> = -1.
  CHECK(cartan(GroupType::spin, 5) == (std::vector<int>{2, -2, -1, 2}));
  // C_2 is B_2 with the roles of the nodes exchanged.
  CHECK(cartan(GroupType::sp, 2) == (std::vector<int>{2, -1, -2, 2}));
  // D_3 = A_3: the end nodes attach to node 1.
  CHECK(cartan(GroupType::spin, 6) == (std::vector<int>{2, -1, -1, -1, 2, 0, -1, 0, 2}));
  CHECK(cartan(GroupType::su, 3) == (std::vector<int>{2, -1, -1, 2}));
  for (int d = 1; d <= 12; ++d) {
    const FactorLie lie = lie_data(fac(GroupType::spin, d));
    CHECK(lie.rank == (d >= 3 ? d / 2 : 0));
    CHECK(lie.abelian == (d == 2 ? 1 : 0));
    CHECK(lie.cartan.size() == static_cast<std::size_t>(lie.rank * lie.rank));
  }
  CHECK(lie_data(fac(GroupType::u, 3)).abelian == 1 && lie_data(fac(GroupType::u, 3)).rank == 2);
  CHECK(lie_data(fac(GroupType::u1, 0)).abelian == 1 && lie_data(fac(GroupType::u1, 0)).rank == 0);
  CHECK(lie_data(fac(GroupType::sp, 3)).rank == 3);
}

// The Weyl dimension formula against the number of weights: the weights of an irreducible representation, counted
// with multiplicity, give its dimension.
void weyl_group_orders() {
  // The Weyl group generated from the Cartan matrix has the right order (checked through the reference helper).
  const Reference ref({fac(GroupType::spin, 9)}, {});
  CHECK(ref.weyl(0).size() == 384);
  const Reference ref10({fac(GroupType::spin, 10)}, {});
  CHECK(ref10.weyl(0).size() == 1920);
  const Reference refsp({fac(GroupType::sp, 3)}, {});
  CHECK(refsp.weyl(0).size() == 48);
  const Reference refsu({fac(GroupType::su, 4)}, {});
  CHECK(refsu.weyl(0).size() == 24);
}

// The spinor halves against the orientation of tensor/clifford.h. The torus generators are the plane rotations
// Sigma^{2k,2k+1} = gamma_{2k} gamma_{2k+1} / 2. With A = sum_k c_k gamma_{2k} gamma_{2k+1} (distinct powers of two as
// c_k), the weights s of a state give A the eigenvalue i sum_k c_k s_k, so tr(P A^{2m}) = (-1)^m sum over the weights of
// the eigenspace P of (sum_k c_k s_k)^{2m}. P is the projector on one orientation eigenspace.
void spinor_halves_against_orientation() {
  using mqm::exact::DenseMatrix;
  using mqm::exact::QI;
  for (const int d : {4, 8}) {
    const mqm::tensor::CliffordModule& mod = mqm::tensor::real_clifford_module(d);
    const int n = mod.n;
    const int r = d / 2;
    DenseMatrix a(n, n);
    for (int k = 0; k < r; ++k) {
      a = a + mqm::exact::scale(QI(1L << k), mod.gamma[static_cast<std::size_t>(2 * k)] * mod.gamma[static_cast<std::size_t>(2 * k + 1)]);
    }
    CHECK((mod.orientation * mod.orientation == DenseMatrix::identity(n)));
    for (const RepKind kind : {RepKind::spinor_plus, RepKind::spinor_minus}) {
      const Weights w = weights(fac(GroupType::spin, d), kind);
      // Doubled orthogonal coordinates from the Dynkin labels of D_r.
      const std::size_t width = static_cast<std::size_t>(w.width);
      std::vector<std::vector<std::int64_t>> weight_values;  // c . s for each weight
      std::vector<std::int64_t> mults;
      for (std::size_t k = 0; k < w.multiplicity.size(); ++k) {
        std::vector<std::int64_t> x(static_cast<std::size_t>(r));
        const std::int32_t* lab = &w.coords[k * width];
        x[static_cast<std::size_t>(r - 1)] = lab[r - 1] - lab[r - 2];
        x[static_cast<std::size_t>(r - 2)] = lab[r - 1] + lab[r - 2];
        for (int j = r - 3; j >= 0; --j) x[static_cast<std::size_t>(j)] = x[static_cast<std::size_t>(j) + 1] + 2 * lab[j];
        std::int64_t v = 0;
        for (int j = 0; j < r; ++j) {
          CHECK(x[static_cast<std::size_t>(j)] == 1 || x[static_cast<std::size_t>(j)] == -1);
          v += (1L << j) * x[static_cast<std::size_t>(j)];
        }
        weight_values.push_back({v});
        mults.push_back(w.multiplicity[k]);
      }
      const DenseMatrix proj = mqm::exact::scale(QI(Rational(1, 2)), DenseMatrix::identity(n) + (kind == RepKind::spinor_plus ? mod.orientation : mqm::exact::scale(QI(-1), mod.orientation)));
      DenseMatrix power = proj;
      const DenseMatrix a2 = a * a;
      for (int m = 0; m <= 2 * r; ++m) {
        Rational expected(0);
        for (std::size_t k = 0; k < mults.size(); ++k) {
          Rational term(mults[k]);
          for (int i = 0; i < 2 * m; ++i) term *= Rational(weight_values[k][0]);
          expected += term;
        }
        if (m % 2 == 1) expected = -expected;
        const QI tr = mqm::exact::trace(power);
        CHECK(tr.im().is_zero() && tr.re() == expected);
        power = power * a2;
      }
    }
  }
}

}  // namespace

int main() {
  multiplicities_sum_to_dimension();
  abelian_and_spinor_weights();
  primitive_dimensions_agree_with_weyl();
  dimensions();
  lie_data_checks();
  weyl_group_orders();
  spinor_halves_against_orientation();
  return finish("characters_weights");
}
