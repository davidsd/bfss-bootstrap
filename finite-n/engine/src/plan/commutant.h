#pragma once
// Commutants and primitive idempotents (docs/GRAM.md §2): the projectors that make Gram blocks irreducible. For one
// group factor and an ordered list R of its primitive representations (open slots: vectors, spinors, fundamentals,
// antifundamentals), the commutant End_G(R) = Inv(R* x R) has a basis of invariant networks W_k on 2|R| slots (out slots
// 0..|R|-1, in slots |R|..2|R|-1, each the same representation as slot r), composition W_a W_b (a's in slots joined to
// b's out slots), and for each Gelfand-Tsetlin path of R (an irreducible representation after each slot, the tensor
// product with one primitive representation being multiplicity free) a primitive idempotent P = sum_k c_k W_k
// projecting R onto one copy of the path's last irreducible representation:
//   P = prod_j prod_{sigma in lambda_{j-1} x slot_j, sigma != lambda_j} (C_{1..j} - c_sigma) / (c_{lambda_j} - c_sigma),
// C_{1..j} the factor's quadratic Casimir on slots 1..j (an element of the commutant). Everything exact (rational
// coordinates, certified: P^2 = P, the trace of P equals dim lambda, the paths' idempotents sum to the identity).
// Model-independent: the factor, its representations and invariant families come from the plan.
#include <cstdint>
#include <memory>
#include <vector>

#include "exact/rational.h"
#include "group/characters.h"
#include "plan/plan.h"
#include "tensor/modp.h"

namespace mqm::plan {

// One factor's ordered open slots: the kind of each slot (and its charge for a U(1) part).
struct OpenSlots {
  int factor = 0;                               // index in plan.factors
  std::vector<group::LetterRep::Part> slots;    // each part's factor is `factor`
};

// A Gelfand-Tsetlin path of R: the dominant weights (Dynkin labels of the factor) after each slot.
struct GTPath {
  std::vector<std::vector<int>> weights;        // weights[j]: the irrep of slots 0..j; weights.back() the target
};

// The shortest open signature R whose tensor product contains `dynkin` (an irrep of factor `factor`), built from the
// factor's primitive representations (multiplicity-free steps), and one path to it. For the trivial irrep R is empty.
// Throws std::invalid_argument when no product of primitive representations contains it.
struct Signature {
  OpenSlots slots;
  GTPath path;
};
Signature open_signature(const Plan& plan, int factor, const std::vector<int>& dynkin);

class Commutant {
 public:
  // The commutant of R: a basis certified to dim Inv(R* x R) (the characters' count), the structure constants of
  // composition, and the partial Casimirs. Throws std::runtime_error when the family does not reach the count.
  Commutant(const Plan& plan, const OpenSlots& slots, std::uint64_t seed);
  ~Commutant();
  Commutant(Commutant&&) noexcept;

  int dimension() const;                        // K
  const OpenSlots& slots() const;
  // basis member k as network nodes over `f`: out slot r on label out[r], in slot r on label in[r], internal labels from
  // `next_label` (incremented); the same member over every field
  void member(const modp::Fp& f, int k, const std::vector<int>& out, const std::vector<int>& in, int& next_label,
              std::vector<modp::Tensor>& nodes) const;
  // the coordinates (exact) of the primitive idempotent of `path` (path.weights.size() == slots().slots.size());
  // throws std::invalid_argument when the path is not a path of R
  std::vector<exact::Rational> idempotent(const GTPath& path) const;
  // every Gelfand-Tsetlin path of R, in a fixed order (their idempotents sum to the identity)
  std::vector<GTPath> paths() const;

 private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

}  // namespace mqm::plan
