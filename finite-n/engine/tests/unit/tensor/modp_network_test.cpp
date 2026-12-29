// The keys layer's field and tensor-network contraction against direct sums.
#include <cstdio>
#include <cstdlib>

#include "tensor/modp.h"
#include "tensor/modp_network.h"

using namespace mqm;
using namespace mqm::modp;

static int failures = 0;
#define CHECK(c)                                                                \
  do {                                                                          \
    if (!(c)) {                                                                 \
      std::fprintf(stderr, "%s:%d: FAILED: %s\n", __FILE__, __LINE__, #c);      \
      ++failures;                                                               \
    }                                                                           \
  } while (0)

static Tensor random_tensor(const Fp& f, Rng& rng, std::vector<int> labels, std::vector<int> dims) {
  Tensor t{std::move(labels), std::move(dims), {}};
  t.data.resize(t.size());
  for (auto& v : t.data) v = rng.below(f.p);
  return t;
}

int main() {
  const Fp f = make_field();
  CHECK(f.p % 4 == 1);
  CHECK(f.p < (std::uint64_t{1} << 62));
  CHECK(f.mul(f.i, f.i) == f.p - 1);
  CHECK(f.from_int(-3) == f.p - 3);
  CHECK(f.mul(f.from_rational(exact::Rational(1) / exact::Rational(3)), 3) == 1);
  CHECK(f.from_qi(exact::QI::i()) == f.i);

  Rng rng(12345);
  // matrix product A(0,1) B(1,2) -> open (0,2), against the direct sum
  {
    const Tensor A = random_tensor(f, rng, {0, 1}, {3, 4});
    const Tensor B = random_tensor(f, rng, {1, 2}, {4, 5});
    const Tensor C = contract_open(f, {A, B}, {0, 2});
    bool ok = C.size() == 15;
    for (int i = 0; i < 3 && ok; ++i)
      for (int k = 0; k < 5; ++k) {
        std::uint64_t s = 0;
        for (int j = 0; j < 4; ++j) s = f.add(s, f.mul(A.data[i * 4 + j], B.data[j * 5 + k]));
        ok = ok && C.data[i * 5 + k] == s;
      }
    CHECK(ok);
  }
  // trace of a product of three matrices, as a closed network, against the direct sum
  {
    const Tensor A = random_tensor(f, rng, {0, 1}, {3, 3});
    const Tensor B = random_tensor(f, rng, {1, 2}, {3, 3});
    const Tensor C = random_tensor(f, rng, {2, 0}, {3, 3});
    std::uint64_t s = 0;
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        for (int k = 0; k < 3; ++k) s = f.add(s, f.mul(f.mul(A.data[i * 3 + j], B.data[j * 3 + k]), C.data[k * 3 + i]));
    CHECK(contract_all(f, {A, B, C}) == s);
    CHECK(contract_all(f, {C, A, B}) == s);
  }
  // an open index in the middle of the order
  {
    const Tensor A = random_tensor(f, rng, {7, 3, 9}, {2, 3, 4});
    const Tensor B = random_tensor(f, rng, {9, 8}, {4, 2});
    const Tensor C = contract_open(f, {A, B}, {8, 3, 7});
    bool ok = C.dims == std::vector<int>({2, 3, 2});
    for (int l8 = 0; l8 < 2 && ok; ++l8)
      for (int l3 = 0; l3 < 3; ++l3)
        for (int l7 = 0; l7 < 2; ++l7) {
          std::uint64_t s = 0;
          for (int l9 = 0; l9 < 4; ++l9) s = f.add(s, f.mul(A.data[(l7 * 3 + l3) * 4 + l9], B.data[l9 * 2 + l8]));
          ok = ok && C.data[(l8 * 3 + l3) * 2 + l7] == s;
        }
    CHECK(ok);
  }
  if (failures) std::fprintf(stderr, "keys_tn: %d checks failed\n", failures);
  return failures ? EXIT_FAILURE : EXIT_SUCCESS;
}
