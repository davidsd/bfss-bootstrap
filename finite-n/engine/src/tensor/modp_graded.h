#pragma once
// Grassmann-graded tensor networks modulo p (docs/KEYS.md, "evaluate"): the antisymmetrization over fermion positions
// without the sum over permutations. Each fermion letter's positions take the Grassmann point Psi = sum_k theta_k v_k
// (one theta per position of that letter, theta_1 .. theta_M over all fermion letters); every tensor entry is an element
// of the exterior algebra restricted to one degree, stored by subsets of the thetas used; the network's value is the
// coefficient of theta_1 ... theta_M with the canonical sign (the fermion letters multiplied in the order of their fpos
// tags, i.e. written order, whatever order the contraction merges them in), which equals the sum over permutations of
// each letter's vectors of sign * value. Cost per entry: C(M, degree) instead of M!.
#include <cstdint>
#include <vector>

#include "tensor/modp.h"
#include "tensor/modp_network.h"

namespace mqm::modp {

struct GTensor {
  std::vector<int> labels;
  std::vector<int> dims;
  int degree = 0;                     // the number of thetas in every term
  std::vector<std::uint64_t> data;    // [entry][subset of size `degree` among M], subsets in colex order
  std::vector<int> fpos;              // the fermion positions merged into this tensor, in merge order (canonical sign)
};

// The subsets of {0..M-1} by size, and the product table of disjoint subsets (index and sign).
struct Subsets {
  int M = 0;
  std::vector<std::vector<std::uint32_t>> by_size;          // masks, colex order
  std::vector<std::vector<int>> index_of;                   // index_of[size][mask] (only for masks of that size)
  explicit Subsets(int m);
  int count(int size) const { return static_cast<int>(by_size[size].size()); }
  int index(std::uint32_t mask) const;
};

// A plain tensor as degree 0, and a fermion position's tensor: entry e of theta_k is vecs[k][e] for the thetas listed.
GTensor from_plain(const Tensor& t);
GTensor fermion_point(const Fp& f, const Subsets& sub, const std::vector<int>& labels, const std::vector<int>& dims,
                      const std::vector<int>& thetas, const std::vector<const std::vector<std::uint64_t>*>& vecs);

// The coefficient of theta_1 ... theta_M of the fully contracted network (every label twice), with the canonical sign:
// the fermion letters multiplied in the order of their fpos tags (written order), whatever order the contraction merges
// them in (untagged fermion tensors count as already in order).
std::uint64_t gcontract_top(const Fp& f, const Subsets& sub, std::vector<GTensor> network);

// The network contracted down to the labels in `open` (each occurring once; every other label twice), as one tensor
// with those labels in that order: the planned, density-aware order of gcontract_top. Degree-0 networks only.
Tensor gcontract_open(const Fp& f, std::vector<GTensor> network, const std::vector<int>& open);

// The label of the batch index: a tensor may carry it once; it is never summed. Two tensors that both carry it are
// multiplied batch by batch (one network evaluated at many points in one contraction).
inline constexpr int kBatch = -1;

// The top coefficient for every batch value: the network's only free label is kBatch, of size `batch`.
std::vector<std::uint64_t> gcontract_top_batch(const Fp& f, const Subsets& sub, std::vector<GTensor> network, int batch);

// The shape of a network tensor (labels, dims, Grassmann degree) and the multiply-adds of contracting a network of such
// shapes along its planned order (the cheapest of the greedy orders; planned once per structure and cached), without
// any arithmetic. Used to price candidate networks before evaluating them.
struct NetShape {
  std::vector<int> labels;
  std::vector<int> dims;
  int degree = 0;
  double density = 1;  // nonzero entries / entries (a sparse primitive is iterated over its nonzeros)
};
double planned_macs(const Subsets& sub, const std::vector<NetShape>& net);
// The exact least multiply-adds over all contraction orders (dynamic programming over subsets; at most 18 tensors),
// under the same cost model: for comparing the planner with the optimum.
double optimal_macs(const Subsets& sub, const std::vector<NetShape>& net);

// Work counters of this thread's graded contractions since the last reset (profiling; never changes a result):
// pairwise contractions, multiply-adds (batch x rows x shared x columns x subset pairs) and the largest intermediate
// (entries x subsets).
struct GradedStats {
  std::uint64_t pairs = 0;
  std::uint64_t macs = 0;
  std::uint64_t largest = 0;
};
GradedStats& graded_stats();

// Hands memory the allocator keeps from freed blocks back to the system (large transient intermediates leave such
// blocks behind: measured 2.1 GB on one sector). Called between sectors and after heavy phases; a no-op elsewhere.
void release_free_memory();

}  // namespace mqm::modp
