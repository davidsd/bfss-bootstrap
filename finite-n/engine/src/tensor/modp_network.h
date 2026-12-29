#pragma once
// Small dense tensor networks modulo a prime (docs/KEYS.md, "evaluate"): every key functional, row and Gram entry is a
// contraction of the planner's invariant tensors (metrics, gamma matrices, gauge generators, ...) with letter tensors.
// Nothing here knows a model: tensors are flat arrays with integer index labels.
#include <cstdint>
#include <vector>

#include "tensor/modp.h"

namespace mqm::modp {

struct Tensor {
  std::vector<int> labels;            // one per index; a label shared by two tensors is summed over
  std::vector<int> dims;              // the size of each index
  std::vector<std::uint64_t> data;    // row-major (the last index fastest), entries in [0, p)

  std::size_t size() const;           // the product of dims (1 for a scalar)
};

// The scalar sum over every label of the network. Each label must occur exactly twice, with equal sizes on both sides.
// Pairs are contracted greedily, smallest result first (ties: the earliest pair), as modular matrix products.
std::uint64_t contract_all(const Fp& f, std::vector<Tensor> network);

// The network with the labels in `open` left uncontracted, as one tensor with those indices in that order. Every
// other label occurs exactly twice; each open label occurs once.
Tensor contract_open(const Fp& f, std::vector<Tensor> network, const std::vector<int>& open);

// A @ B over their shared labels: the result has A's unshared labels, then B's, in their orders.
Tensor contract_pair(const Fp& f, const Tensor& a, const Tensor& b);

}  // namespace mqm::modp
