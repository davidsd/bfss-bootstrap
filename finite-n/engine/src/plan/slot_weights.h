#pragma once
// A weight basis for every slot of a plan's sectors (docs/GRAM.md §2 "units"). Per census factor with generators, a
// Cartan subalgebra among its generators (the generators diagonal on the factor's largest letter kind when there are
// rank of them, else a greedy commuting set; either way of the factor's rank, checked), chosen once per plan, and per
// (plan factor, kind) the joint eigenvectors W of those Cartan generators on the kind, modulo p, computed on first use.
//
// A slot leg is written in the eigenbasis, T'[w] = sum_c W^-1[w][c] T[c]: the families' primitives are invariant with
// every slot leg transforming by the dual of its kind's action (measured: SU(3)'s T_A(adj, fund, antifund) is
// invariant only so), which on the Cartan is -G for every kind, so every invariant tensor is sparse there (an entry
// vanishes unless its legs' weights sum to zero) and every monomial has a weight, the sum of its components' weights
// (a component's weight: its eigenvalues of G). The variables are then x = W^-T y, acted on by G^T on a complex kind and
// by -G on a real one (plan/open_operators.h), which on the Cartan is diagonal with those weights: the census factors'
// Casimirs and Pfaffians preserve the weight of every open monomial. Model-independent.
#include <array>
#include <atomic>
#include <cstdint>
#include <deque>
#include <map>
#include <mutex>
#include <optional>
#include <tuple>
#include <vector>

#include "group/characters.h"
#include "plan/casimirs.h"
#include "plan/plan.h"
#include "plan/sectors.h"
#include "tensor/modp.h"
#include "tensor/modp_network.h"

namespace mqm::plan {

class SlotWeights {
 public:
  using Matrix = std::vector<std::vector<std::uint64_t>>;  // [row][column]
  struct Kind {
    int factor = 0;                                         // plan factor
    group::RepKind kind{};
    Matrix W, Winv;                                         // W[c][w]: component c of weight vector w
    std::vector<std::vector<std::uint64_t>> weight;         // per weight vector: one value per Cartan generator
  };

  // Throws std::runtime_error when a census factor has no Cartan subalgebra among its generators.
  SlotWeights(const modp::Fp& f, const Plan& plan, const Casimirs& cas, std::uint64_t seed);

  std::size_t cartan() const { return cartan_; }            // Cartan generators in all (the length of a weight)
  // whether census factor c has Cartan coordinates (a factor acting on charge kinds only has none)
  bool covers(std::size_t c) const { return cartan_of_.count(c) != 0; }
  // a kind's index, its weight basis computed on first use (throws std::runtime_error when the Cartan action does not
  // diagonalize over the field). Thread safe, as kind and roots.
  int index(int factor, group::RepKind kind) const;
  const Kind& kind(int i) const;
  // per letter of `plan` (the plan given or one augmented from it): the weight of each flat component (row-major over
  // the letter's parts: the sum of the parts' weights)
  std::vector<std::vector<std::vector<std::uint64_t>>> letter_weights(const Plan& plan) const;
  // per label of a layout of `plan` (up to next_label): the slot's kind index, -1 for an internal label
  std::vector<int> slot_kinds(const Plan& plan, const SectorLayout& lay) const;
  // A weight's invariant norm (lifted to small rationals: a compact Cartan's eigenvalues are i times rationals), summed
  // over the census factors, each by the inverse of its Cartan's trace form on its largest kind: an irrep's extremal
  // weights (its Weyl orbit of the highest weight) are its weights of largest norm. -1 when a coordinate is no small
  // rational.
  double norm(const std::vector<std::uint64_t>& weight) const;
  // The norm (as norm()) of an irrep's extremal weights on census factor c, from its dominant Dynkin labels (the
  // symmetrized inverse Cartan matrix of group::lie_data) or, on an abelian factor, its charges, scaled to norm() by the
  // largest kind's largest weight norm (Weyl-invariant forms on a simple factor are proportional). -1 without a form or
  // on a factor both semisimple and abelian.
  double irrep_norm(std::size_t c, const std::vector<int>& dynkin, const std::vector<exact::Rational>& charge) const;
  // Census factor c's Weyl group (the reflections in its roots: the weights of its adjoint action on its generators): whether
  // nu lies in mu's orbit, on c's coordinates. Two irreps never share an extremal weight, so for an extremal weight mu of
  // lambda this tests whether a symmetry mapping mu to nu fixes lambda.
  bool weyl_related(std::size_t c, const std::vector<std::uint64_t>& mu, const std::vector<std::uint64_t>& nu) const;
  // The weight map of a symmetry acting on each (plan factor, kind) by a matrix (x' = M x; absent: the identity), antilinear
  // or not: the image of `weight`, or nothing when on some census factor's largest kind M does not map weight vectors to
  // weight vectors (it does not preserve the Cartan subalgebra). Conjugation negates the coordinate of a real Cartan
  // generator and keeps that of an imaginary one.
  std::optional<std::vector<std::uint64_t>> map_weight(const std::map<std::pair<int, int>, Matrix>& M, bool antilinear,
                                                       const std::vector<std::uint64_t>& weight) const;
  std::vector<std::size_t> census_with_cartan() const;      // census factors with Cartan coordinates
  // Census factor c's generators in a root basis, over the field: column a of M is the a-th joint eigenvector of the
  // Cartan generators' adjoint action in the coordinates of plan::Casimirs::generators(c, ...) (X_a = sum_A M[A][a] G_A: a
  // root vector, or a Cartan element), Minv its inverse; empty when the adjoint action does not diagonalize. Thread safe.
  struct RootBasis {
    Matrix M, Minv;
  };
  const RootBasis& root_basis(std::size_t c) const;

 private:
  const modp::Fp* f_;
  const Plan* plan_;
  const Casimirs* cas_;
  std::uint64_t seed_;
  std::map<std::size_t, std::vector<int>> cartan_of_;       // census factor -> its Cartan generators (indices)
  std::map<std::size_t, std::size_t> offset_;               // census factor -> its first weight coordinate
  std::size_t cartan_ = 0;
  mutable std::deque<Kind> kinds_;                          // stable references
  // each kind's address, published once it is built: kind() reads without the lock (measured SU(2) L12: the lock per
  // read was the largest wait of the Gram's threads, __psynch_mutexwait ~12k samples in 35 s at 4 threads)
  mutable std::array<std::atomic<const Kind*>, 256> kind_ptr_{};
  mutable std::map<std::pair<int, int>, int> index_;        // (factor, kind) -> index
  // per census factor with a Cartan: its coordinates' offset, count and the inverse trace form (row-major)
  std::vector<std::tuple<std::size_t, std::size_t, std::vector<double>>> forms_;
  std::map<std::size_t, group::RepKind> best_of_;            // census factor -> its largest kind (Cartan, forms, roots)
  mutable std::map<std::size_t, std::vector<std::vector<double>>> roots_;  // census factor -> its roots (lifted)
  mutable std::map<std::size_t, RootBasis> root_bases_;  // census factor -> its root basis
  mutable std::recursive_mutex lock_;                      // guards kinds_, index_, roots_
  const std::vector<std::vector<double>>& roots(std::size_t c) const;
  const std::vector<double>* form(std::size_t c) const;     // its inverse trace form, or null
  bool lift(std::uint64_t x, double& out) const;            // x / i (or x) as a small rational
};

// The nodes of a network on a sector layout with every slot leg in the weight basis (a node keeps its labels and
// dimensions): T' = W^-1 T on each leg whose label is a slot (slot_kind[label] >= 0).
void to_weight_basis(const modp::Fp& f, const SlotWeights& sw, const std::vector<int>& slot_kind,
                     std::vector<modp::Tensor>& nodes);

}  // namespace mqm::plan
