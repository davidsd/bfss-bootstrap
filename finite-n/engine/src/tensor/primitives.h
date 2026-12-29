#pragma once
// The primitive tensors of docs/MODEL_FORMAT.md §5, evaluated in the bases of tensor/basis.h.
#include <utility>
#include <vector>

#include "exact/qi.h"
#include "tensor/basis.h"
#include "tensor/clifford.h"

namespace mqm::tensor {

// A sparse exact tensor: its dimensions and its nonzero entries, with 0-based index tuples sorted lexicographically.
struct SparseTensor {
  std::vector<int> dims;
  std::vector<std::pair<std::vector<int>, exact::QI>> entries;
};

SparseTensor metric_tensor(const RepBasis& r);                  // delta[i, j]: the contraction metric g_ij of r
SparseTensor epsilon_tensor(int n);                             // eps over n indices of dimension n, eps[0, 1, ..., n-1] = 1
SparseTensor epshat_tensor();                                   // epshat[a, b, c] = i eps[a, b, c], n = 3
SparseTensor gamma_tensor(const CliffordModule& m);             // Gamma[I](p, q): dims {d, n, n}
SparseTensor gamma_as_tensor(const CliffordModule& m, int k);   // GammaAS[I1, ..., Ik](p, q): dims {d, ..., d, n, n}
SparseTensor omega_tensor(const RepBasis& r);                   // Omega[p, q]; throws std::invalid_argument without one
SparseTensor commutant_tensor(const CliffordModule& m);         // Commutant[r](p, q): dims {k, n, n}, the r-th commutant matrix

}  // namespace mqm::tensor
