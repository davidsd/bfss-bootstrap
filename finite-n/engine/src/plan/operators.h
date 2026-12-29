#pragma once
// Model operators compiled to networks (docs/ROWS.md, implementation items 2 and 3). Every term of an operator's expression
// becomes one network on letter slots: the planner's primitive tensors (tensor/modp_primitives.h) joined by labels. compile_operator
// keeps the letters in their written order (an ordered product); weyl_expand turns that into the Weyl symbol and
// moyal_product multiplies two symbols, both at the network level. Model-independent:
// every index's representation comes from the model's letter, tensor and operator declarations.
#include <string>
#include <vector>

#include "exact/qi.h"
#include "model/ast.h"
#include "model/expand.h"
#include "plan/plan.h"
#include "tensor/modp.h"
#include "tensor/modp_network.h"

namespace mqm::plan {

struct LetterUse {
  int letter = 0;                  // the plan's letter index
  std::vector<int> labels;         // one label per representation part of the letter, in the plan's part order
};

struct CompiledTerm {
  exact::QI coefficient;           // exact; i from the model's imaginary units
  std::vector<LetterUse> letters;  // in written order
  std::vector<modp::Tensor> nodes; // primitive tensors on the letters' labels and internal labels
  std::vector<int> open;           // the operator's open indices, in declaration order: one label each
  int next_label = 0;              // the first label not used by this term
};

// The Weyl symbol (graded-symmetric form) of compiled terms whose letters are an ORDERED product (compile_operator's
// output): every term becomes the sum over sets of disjoint contracted pairs (i < j, letters with a nonzero model
// bracket) of prod (1/2) omega(L_i, L_j), times the sign of the permutation of the fermions that brings each contracted
// pair together, with the remaining letters read as their graded-symmetric product (the network's own meaning). A
// contracted pair joins its slots through the bracket's slot forms (the inverse metric, or the identity between
// conjugate representations), as step 1's component brackets. Throws std::invalid_argument for an inconsistent bracket.
std::vector<CompiledTerm> weyl_expand(const modp::Fp& f, const model::Model& model,
                                      const model::ExpandedModel& expanded, const plan::Plan& plan,
                                      const std::vector<CompiledTerm>& terms);

// The Moyal product a * b of two Weyl symbols given as terms (graded-symmetric letters): every pair of terms, b's labels
// shifted past a's (unless shift_b is false: the caller keeps the labels disjoint, or joins them on purpose), summed
// over sets of disjoint CROSS pairs (one letter of a, one of b) as in weyl_expand. The open labels are a's then b's.
// Terms with fewer than `min_pairs` contracted pairs are left out, and with `parity` 0 or 1 only those whose number of
// pairs has that parity. A graded commutator is [a, b} = a * b - (-1)^{|a||b|} b * a = 2 (a * b restricted to an odd
// number of pairs): the k-pair terms of b * a are (-1)^{|a||b| + k} those of a * b.
std::vector<CompiledTerm> moyal_product(const modp::Fp& f, const model::Model& model,
                                        const model::ExpandedModel& expanded, const plan::Plan& plan,
                                        const std::vector<CompiledTerm>& a, const std::vector<CompiledTerm>& b,
                                        bool shift_b = true, int min_pairs = 0, int parity = -1);

// The sets of disjoint cross pairs of a Moyal product a * b of two Weyl symbols with letters `a` then `b` (plan letter
// indices in written order), exactly as moyal_product enumerates them (contract_pairs): per set its pairs (an index into
// a, an index into b, ascending in a), the coefficient prod (1/2) omega times the sign of bringing each pair's fermions
// together (the remaining letters then in written order, a's before b's), and per pair its slot forms, each with the
// plan factor of its parts and the tensor indexed [a's index][b's index]. At most max_pairs pairs (-1: any number).
struct CrossPairs {
  struct Form {
    int factor = 0;
    int part_a = 0, part_b = 0;  // the parts of a's letter and of b's letter
    modp::Tensor form;           // dims {a's part, b's part}, data[i_a][i_b]
  };
  std::vector<std::pair<int, int>> pairs;
  exact::QI coefficient;
  std::vector<std::vector<Form>> forms;  // per pair
};
std::vector<CrossPairs> cross_pairs(const modp::Fp& f, const model::Model& model, const model::ExpandedModel& expanded,
                                    const plan::Plan& plan, const std::vector<int>& a, const std::vector<int>& b,
                                    int max_pairs = -1);

// The representation of each open index of operator `op` (declaration order) as a part on the plan's factors.
std::vector<group::LetterRep::Part> open_index_parts(const model::Model& model, const model::ExpandedModel& expanded,
                                                     const plan::Plan& plan, const std::string& op);

// The terms of `op` (an operator of `model`, e.g. "H", "Q", "G"), with labels starting at `first_label`. Throws
// std::invalid_argument for a construct not supported yet (naming it) and model::ModelError for an unbound parameter.
std::vector<CompiledTerm> compile_operator(const modp::Fp& f, const model::Model& model,
                                           const model::ExpandedModel& expanded, const plan::Plan& plan,
                                           const std::string& op, int first_label = 0);

}  // namespace mqm::plan
