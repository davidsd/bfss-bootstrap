// Unit tests for exact::DenseMatrix.
#include <random>
#include <stdexcept>
#include <vector>

#include "check.h"
#include "exact/dense.h"

using mqm::exact::DenseMatrix;
using mqm::exact::QI;
using mqm::exact::Rational;

namespace {

std::mt19937_64 rng(31337);

DenseMatrix random_matrix(int rows, int cols, bool complex) {
  std::uniform_int_distribution<long> num(-6, 6), den(1, 4), zero(0, 3);
  DenseMatrix m(rows, cols);
  for (QI& v : m.a) {
    if (zero(rng) == 0) continue;  // some zeros
    v = complex ? QI(Rational(num(rng), den(rng)), Rational(num(rng), den(rng))) : QI(Rational(num(rng), den(rng)));
  }
  return m;
}

DenseMatrix from(int rows, int cols, const std::vector<long>& values) {
  DenseMatrix m(rows, cols);
  for (std::size_t k = 0; k < values.size(); ++k) m.a[k] = QI(values[k]);
  return m;
}

void products() {
  const DenseMatrix x = from(2, 3, {1, 2, 3, 4, 5, 6});
  const DenseMatrix y = from(3, 2, {7, 8, 9, 10, 11, 12});
  CHECK(x * y == from(2, 2, {58, 64, 139, 154}));
  CHECK(y * x == from(3, 3, {39, 54, 69, 49, 68, 87, 59, 82, 105}));
  CHECK(DenseMatrix::identity(2) * x == x);
  CHECK(x * DenseMatrix::identity(3) == x);
  CHECK_THROWS(x * x, std::invalid_argument);
  CHECK_THROWS(x + y, std::invalid_argument);
  CHECK_THROWS(x - y, std::invalid_argument);
  DenseMatrix broken(2, 2);
  broken.a.pop_back();
  CHECK_THROWS(broken * DenseMatrix::identity(2), std::invalid_argument);
  for (int trial = 0; trial < 20; ++trial) {
    const DenseMatrix a = random_matrix(3, 4, true), b = random_matrix(4, 2, true), c = random_matrix(2, 5, true);
    CHECK((a * b) * c == a * (b * c));
    const DenseMatrix d = random_matrix(4, 2, true);
    CHECK(a * (b + d) == a * b + a * d);
    CHECK((b + d) - d == b);
    CHECK(scale(QI::i(), a * b) == a * scale(QI::i(), b));
    CHECK(transpose(a * b) == transpose(b) * transpose(a));
    CHECK(conjugate_transpose(a * b) == conjugate_transpose(b) * conjugate_transpose(a));
  }
  CHECK(is_zero(DenseMatrix(3, 2)));
  CHECK(!is_zero(DenseMatrix::identity(1)));
  CHECK(is_zero(scale(QI(), x)));
  CHECK(DenseMatrix(0, 0) * DenseMatrix(0, 3) == DenseMatrix(0, 3));
}

void inverses() {
  const DenseMatrix x = from(2, 2, {1, 2, 3, 4});
  DenseMatrix expected(2, 2);
  expected.at(0, 0) = QI(-2);
  expected.at(0, 1) = QI(1);
  expected.at(1, 0) = QI(Rational(3, 2));
  expected.at(1, 1) = QI(Rational(-1, 2));
  CHECK(inverse(x) == expected);
  // A permutation needs row swaps.
  const DenseMatrix perm = from(3, 3, {0, 0, 1, 1, 0, 0, 0, 1, 0});
  CHECK(inverse(perm) == transpose(perm));
  // The imaginary unit as a 1x1 matrix.
  DenseMatrix im(1, 1);
  im.at(0, 0) = QI::i();
  CHECK(inverse(im).at(0, 0) == -QI::i());
  int inverted = 0;
  for (int trial = 0; trial < 30; ++trial) {
    const DenseMatrix a = random_matrix(5, 5, trial % 2 == 0);
    DenseMatrix inv;
    try {
      inv = inverse(a);
    } catch (const std::domain_error&) {
      continue;
    }
    ++inverted;
    CHECK(a * inv == DenseMatrix::identity(5));
    CHECK(inv * a == DenseMatrix::identity(5));
    CHECK(inverse(inv) == a);
  }
  CHECK(inverted >= 20);
  // Singular inputs: a repeated row, a zero column, the zero matrix.
  CHECK_THROWS(inverse(from(3, 3, {1, 2, 3, 2, 4, 6, 0, 1, 1})), std::domain_error);
  CHECK_THROWS(inverse(from(2, 2, {0, 1, 0, 5})), std::domain_error);
  CHECK_THROWS(inverse(DenseMatrix(4, 4)), std::domain_error);
  DenseMatrix complex_singular(2, 2);  // rows (1, i) and (i, -1) are dependent
  complex_singular.at(0, 0) = QI(1);
  complex_singular.at(0, 1) = QI::i();
  complex_singular.at(1, 0) = QI::i();
  complex_singular.at(1, 1) = QI(-1);
  CHECK_THROWS(inverse(complex_singular), std::domain_error);
  CHECK_THROWS(inverse(from(2, 3, {1, 0, 0, 0, 1, 0})), std::invalid_argument);
  CHECK(inverse(DenseMatrix(0, 0)) == DenseMatrix(0, 0));
}

void traces_and_transposes() {
  const DenseMatrix x = from(3, 3, {1, 2, 3, 4, 5, 6, 7, 8, 10});
  CHECK(trace(x) == QI(16));
  CHECK(trace(DenseMatrix::identity(7)) == QI(7));
  CHECK_THROWS(trace(from(2, 3, {1, 2, 3, 4, 5, 6})), std::invalid_argument);
  CHECK(transpose(from(2, 3, {1, 2, 3, 4, 5, 6})) == from(3, 2, {1, 4, 2, 5, 3, 6}));
  DenseMatrix z(1, 2);
  z.at(0, 0) = QI(Rational(1), Rational(2));
  z.at(0, 1) = QI::i();
  const DenseMatrix zh = conjugate_transpose(z);
  CHECK(zh.rows == 2 && zh.cols == 1);
  CHECK(zh.at(0, 0) == QI(Rational(1), Rational(-2)));
  CHECK(zh.at(1, 0) == -QI::i());
  CHECK((z * zh).at(0, 0) == QI(6));
  for (int trial = 0; trial < 20; ++trial) {
    const DenseMatrix a = random_matrix(4, 4, true), b = random_matrix(4, 4, true);
    CHECK(trace(a * b) == trace(b * a));
    CHECK(trace(commutator(a, b)).is_zero());
    CHECK(commutator(a, b) == a * b - b * a);
    CHECK(commutator(a, b) == scale(QI(-1), commutator(b, a)));
    CHECK(is_zero(commutator(a, a)));
    CHECK(transpose(transpose(a)) == a);
    CHECK(conjugate_transpose(conjugate_transpose(a)) == a);
    CHECK(trace(transpose(a)) == trace(a));
    CHECK(trace(conjugate_transpose(a)) == trace(a).conj());
  }
  CHECK_THROWS(commutator(from(2, 3, {1, 2, 3, 4, 5, 6}), from(2, 3, {1, 2, 3, 4, 5, 6})), std::invalid_argument);
  CHECK_THROWS(commutator(DenseMatrix::identity(2), DenseMatrix::identity(3)), std::invalid_argument);
  CHECK(!(DenseMatrix(2, 3) == DenseMatrix(3, 2)));
}

}  // namespace

int main() {
  products();
  inverses();
  traces_and_transposes();
  return exact_test::finish("exact_dense");
}
