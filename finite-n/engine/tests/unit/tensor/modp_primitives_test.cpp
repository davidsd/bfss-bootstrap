// The primitive tensors modulo p, checked through the contraction engine: the Clifford relation for Spin(d) at several
// d, and the trace form of the SU(n) adjoint against its metric at several n. No model is hardcoded: every case loops
// over parameters.
#include <cstdio>
#include <cstdlib>

#include "group/group.h"
#include "tensor/modp_primitives.h"
#include "tensor/clifford.h"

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

int main() {
  const Fp f = make_field();
  // the conjugate field builds the complex conjugate primitives: conj(T_A) = T_A^T for the Hermitian adjoint basis of
  // SU(n), entry by entry (and the cache keeps the two fields apart)
  for (int n = 2; n <= 4; ++n) {
    const group::GroupFactor su{"gauge", group::GroupType::su, n, group::Role::gauge};
    const Fp g = conjugate(f);
    const Tensor T = adjoint_in_defining(f, su, 0, 1, 2), C = adjoint_in_defining(g, su, 0, 1, 2);
    bool ok = T.dims == C.dims && T.data != C.data;
    const int A = T.dims[0], m = T.dims[1];
    for (int a = 0; a < A && ok; ++a)
      for (int i = 0; i < m; ++i)
        for (int j = 0; j < m; ++j)
          ok = ok && C.data[(static_cast<std::size_t>(a) * m + i) * m + j] == T.data[(static_cast<std::size_t>(a) * m + j) * m + i];
    CHECK(ok);
  }
  // {Gamma^I, Gamma^J} = 2 delta^{IJ} 1, entry by entry, for d = 2..9
  for (int d = 2; d <= 9; ++d) {
    const int n = tensor::real_clifford_module(d).n;
    // P(I, J, a, c) = Gamma[I](a, b) Gamma[J](b, c)
    const Tensor P = contract_open(f, {gamma(f, d, 0, 2, 4), gamma(f, d, 1, 4, 3)}, {0, 1, 2, 3});
    bool ok = true;
    for (int I = 0; I < d; ++I)
      for (int J = 0; J < d; ++J)
        for (int a = 0; a < n; ++a)
          for (int c = 0; c < n; ++c) {
            const auto at = [&](int i, int j, int x, int y) {
              return P.data[((static_cast<std::size_t>(i) * d + j) * n + x) * n + y];
            };
            const std::uint64_t s = f.add(at(I, J, a, c), at(J, I, a, c));
            const std::uint64_t want = (I == J && a == c) ? 2 : 0;
            ok = ok && s == want;
          }
    CHECK(ok);
  }
  // Tr(T_A T_B) = g_AB for the SU(n) adjoint, n = 2..4
  for (int n = 2; n <= 4; ++n) {
    const group::GroupFactor su{"gauge", group::GroupType::su, n, group::Role::gauge};
    const Tensor TT = contract_open(f, {adjoint_in_defining(f, su, 0, 2, 3), adjoint_in_defining(f, su, 1, 3, 2)}, {0, 1});
    const Tensor g = metric(f, su, group::RepKind::adjoint, exact::Rational(0), 0, 1);
    CHECK(TT.data == g.data);
  }
  if (failures) std::fprintf(stderr, "keys_prim: %d checks failed\n", failures);
  return failures ? EXIT_FAILURE : EXIT_SUCCESS;
}
