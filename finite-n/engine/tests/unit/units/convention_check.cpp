// convention_check: which way the families' primitives are invariant under tensor::RepBasis generators: legs
// transforming by G (sum over legs of G acting on the leg index annihilates the tensor) or by G^T. Prints, per
// primitive, the largest number of nonzero residual entries under each convention.
#include <cstdio>
#include <vector>

#include "group/group.h"
#include "tensor/basis.h"
#include "tensor/modp.h"
#include "tensor/modp_primitives.h"

using namespace mqm;

namespace {

// residual nonzeros of sum_legs G_leg (or its transpose) acting on the tensor, for generator A of each leg's kind
std::size_t residual(const modp::Fp& f, const modp::Tensor& t, const std::vector<const exact::DenseMatrix*>& G, bool transpose) {
  std::vector<std::uint64_t> r(t.data.size(), 0);
  const std::size_t n = t.dims.size();
  std::vector<std::size_t> stride(n, 1);
  for (std::size_t i = n; i-- > 1;) stride[i - 1] = stride[i] * static_cast<std::size_t>(t.dims[i]);
  for (std::size_t e = 0; e < t.data.size(); ++e) {
    if (!t.data[e]) continue;
    for (std::size_t leg = 0; leg < n; ++leg) {
      const std::size_t c = (e / stride[leg]) % static_cast<std::size_t>(t.dims[leg]);
      for (int y = 0; y < t.dims[leg]; ++y) {
        // (G T)[.. y ..] += G[y][c] T[.. c ..]   (legs by G);   transpose: G[c][y]
        const exact::QI g = transpose ? G[leg]->at(static_cast<int>(c), y) : G[leg]->at(y, static_cast<int>(c));
        const std::uint64_t gv = f.from_qi(g);
        if (!gv) continue;
        const std::size_t e2 = e - c * stride[leg] + static_cast<std::size_t>(y) * stride[leg];
        r[e2] = f.add(r[e2], f.mul(gv, t.data[e]));
      }
    }
  }
  std::size_t nz = 0;
  for (auto x : r) nz += x != 0;
  return nz;
}

}  // namespace

int main() {
  const modp::Fp f = modp::make_field();
  group::GroupFactor su3{"gauge", group::GroupType::su, 3, group::Role::gauge};
  const auto& adj = tensor::rep_basis(su3, group::RepKind::adjoint);
  const auto& F = tensor::rep_basis(su3, group::RepKind::fundamental);
  const auto& Fb = tensor::rep_basis(su3, group::RepKind::antifundamental);
  const modp::Tensor T = modp::adjoint_in_defining(f, su3, 0, 1, 2);
  const modp::Tensor d = modp::metric(f, su3, group::RepKind::fundamental, exact::Rational(0), 0, 1);
  std::size_t worst[2][2] = {{0, 0}, {0, 0}};
  for (std::size_t A = 0; A < adj.generators.size(); ++A)
    for (int tr = 0; tr < 2; ++tr) {
      worst[0][tr] = std::max(worst[0][tr], residual(f, T, {&adj.generators[A], &F.generators[A], &Fb.generators[A]}, tr));
      worst[1][tr] = std::max(worst[1][tr], residual(f, d, {&F.generators[A], &Fb.generators[A]}, tr));
    }
  std::printf("SU(3) T_A(adj, fund, antifund): residual nonzeros, legs by G %zu, by G^T %zu\n", worst[0][0], worst[0][1]);
  std::printf("SU(3) metric(fund, antifund):   residual nonzeros, legs by G %zu, by G^T %zu\n", worst[1][0], worst[1][1]);
  std::size_t sw[2] = {0, 0};
  for (std::size_t A = 0; A < adj.generators.size(); ++A)
    for (int tr = 0; tr < 2; ++tr) sw[tr] = std::max(sw[tr], residual(f, T, {&adj.generators[A], &Fb.generators[A], &F.generators[A]}, tr));
  std::printf("SU(3) T_A(adj, antifund, fund): residual nonzeros, legs by G %zu, by G^T %zu\n", sw[0], sw[1]);
  return 0;
}
