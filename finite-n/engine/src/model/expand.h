#pragma once
// Expansion of a parsed model into graded Weyl symbols over explicit components (docs/DESIGN.md §4, §5; step 1).
// The later steps work on invariant networks, not components; the components serve the checks of step 1 and the tests.
#include <string>
#include <utility>
#include <vector>

#include "algebra/components.h"
#include "algebra/weyl.h"
#include "exact/param_poly.h"
#include "exact/rational.h"
#include "group/group.h"
#include "model/ast.h"
#include "tensor/basis.h"

namespace mqm::model {

// Parameter values from --set key=value,... (docs/FILE_FORMATS.md §6), e.g. "N=2,d=3".
struct Settings {
  std::vector<std::pair<std::string, exact::Rational>> values;
  // "" and "-" give no values. Throws std::invalid_argument on anything but key=value pairs with exact values.
  static Settings parse(const std::string& text);
};

// One expanded operator: one symbol for each value of its open indices, row-major over the open slots (0-based).
struct ExpandedOperator {
  std::string name;
  std::vector<int> open_dims;
  std::vector<algebra::Symbol> components;
  Parity parity = Parity::even;
  Hermiticity hermiticity = Hermiticity::none;
  // An observable taken from its words alone (expand.cpp, word_observable): every term a real number times the trace of
  // one word of Hermitian, mutually commuting bosonic letters, its indices summed in pairs inside the word, the word its
  // own reversal up to rotation and renaming. Its Hermiticity follows from that, its parity rows (ObservableParities,
  // model/check.h) from each word's letter counts, and `components` stays empty: an 8-letter trace has of order 1e8
  // components at SU(3), and the later steps value observables as networks anyway.
  bool from_words = false;
  std::vector<std::vector<int>> parity_rows;
};

struct ExpandedModel {
  // Every integer parameter is bound, from the settings or its default (a missing one throws ModelError). Rational
  // parameters given in the settings become numbers; the others stay symbolic, in this space, in declaration order.
  exact::ParamSpace symbolic;
  std::vector<std::pair<std::string, exact::Rational>> bound;
  std::vector<group::GroupFactor> groups;                         // arguments bound, in declaration order
  std::vector<std::pair<std::string, const tensor::RepBasis*>> reps;
  algebra::ComponentTable components;                             // brackets set (§10.3)
  std::vector<ExpandedOperator> operators;                        // every operator declaration, in file order
  std::vector<ExpandedOperator> observables;                      // no open indices
  // Throws std::out_of_range for an unknown name.
  const ExpandedOperator& op(const std::string& name) const;
};

// What expand builds: every operator and observable; the observables alone (with the operators they use, expanded on
// the way; `operators` stays empty); or neither (the parameters, groups, representations and components alone): all
// the plan step reads once the check step has recorded the sign gradings and the observables' parity patterns.
enum class ExpandScope { all, observables, setup };

// Binds the settings, builds the component table and its brackets, and expands every operator and observable (or, with
// ExpandScope::observables, the observables alone; with ExpandScope::setup, neither); an observable of trace words that
// word_observable accepts is not expanded into components (ExpandedOperator::from_words). Matrix notation is evaluated in the
// bases of tensor/basis.h, closed-form tensors from their definitions, and every product in the written order with the
// Moyal product. Throws ModelError for what only binding reveals: an argument that is not a positive integer, a group
// too small for a representation, a contraction of slots whose dimensions differ.
ExpandedModel expand(const Model& model, const Settings& settings, int threads = 1, ExpandScope scope = ExpandScope::all);

// Expands one expression of the model with its free indices bound to values (0-based), e.g. the right side of a
// closure relation for one pair of supercharges. The representation of each free index is read from its use in the
// expression. Throws ModelError when a free index is unbound or used with two representations.
algebra::Symbol expand_expression(const Model& model, const ExpandedModel& expanded, const Expression& expression,
                                  const std::vector<std::pair<std::string, int>>& bound_indices);

// The components of a declared tensor (docs/MODEL_FORMAT.md §10.5), dense in row-major order over its slots, whose
// dimensions go to `dims`; covariant like every primitive tensor. Throws ModelError for an unknown tensor or a component
// with a symbolic parameter.
std::vector<exact::QI> tensor_components(const Model& model, const ExpandedModel& expanded, const std::string& name,
                                         std::vector<int>& dims);

}  // namespace mqm::model
