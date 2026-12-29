#pragma once
// The parsed and validated model file (docs/MODEL_FORMAT.md). Plain data: the parser fills it and every later layer
// reads it. Names are resolved after the whole file is read, so declarations may come in any order (§2, §10.2).
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "exact/rational.h"
#include "group/group.h"

namespace mqm::model {

struct Location {
  int line = 0;    // 1-based
  int column = 0;  // 1-based
};

// A coefficient (docs/MODEL_FORMAT.md §2, §4, §10.1): integers and rationals, i, parameters, and + - * / ^ ( ). Kept as
// a tree, because integer parameters such as N are known only once the settings are applied (model/expand.h).
struct Coefficient {
  enum class Op { number, imaginary_unit, parameter, add, sub, mul, div, pow, neg };
  Op op = Op::number;
  exact::Rational number;          // Op::number
  std::string parameter;           // Op::parameter
  long exponent = 0;               // Op::pow: an integer, possibly negative
  std::vector<Coefficient> args;   // add, sub, mul, div: two operands; pow, neg: one
  Location at;
};

struct Expression;
struct MatrixProduct;

// One factor of a term (docs/MODEL_FORMAT.md §4).
struct Factor {
  enum class Kind {
    letter,  // a letter component, X[I, a]
    tensor,  // a primitive or declared tensor, Gamma[I](p, q), delta[i, j], P[I, J]
    trace,   // Tr(matrix product) over the gauge group
    line,    // an open line Phibar[...] X[...] ... Phi[...] contracting gauge indices along it (§4, Matrix notation)
    group,   // a parenthesised expression
    op       // an operator of the model with its indices, e.g. H or G[a]: it stands for its expansion (§10.9)
  };
  Kind kind = Kind::letter;
  std::string name;                               // letter, tensor or operator
  std::vector<std::string> indices;               // the index names in [...]
  std::vector<std::string> spinor_indices;        // the index names in (...), tensors only
  std::shared_ptr<const MatrixProduct> product;   // trace and line
  std::shared_ptr<const Expression> inner;        // group
  Location at;
};

// Matrix notation: a factor is a letter with its non-gauge indices (its gauge index is implicit), a commutator of two
// products, or a dual basis matrix Dual[a] = g^{ab} T_b of the gauge adjoint with its adjoint index (§10.7).
struct MatrixFactor {
  enum class Kind { letter, commutator, dual };
  Kind kind = Kind::letter;
  std::string letter;
  std::vector<std::string> indices;                   // letter: its non-gauge indices; dual: the one adjoint index
  std::shared_ptr<const MatrixProduct> left, right;   // [left, right] = left right - right left, as matrices
  Location at;
};
struct MatrixProduct {
  std::vector<MatrixFactor> factors;
};

struct Term {
  Coefficient coefficient;
  std::vector<Factor> factors;   // empty: a constant term (§10.1)
  Location at;
};
struct Expression {
  std::vector<Term> terms;
};

struct IndexSlot {
  std::string index;   // as written, e.g. "q"
  std::string rep;     // a rep name, e.g. "S"
};

struct Parameter {
  std::string name;
  bool integer = false;
  std::optional<exact::Rational> default_value;
  Location at;
};
struct Group {
  group::GroupFactor factor;        // factor.n is 0 when the argument is a parameter
  std::string argument_parameter;   // "N" for SU(N), or empty
  Location at;
};
struct Rep {
  std::string name;
  std::string group;
  group::RepKind kind = group::RepKind::vector;
  std::optional<Coefficient> charge;   // charge(q)
  Location at;
};
struct Letter {
  std::string name;
  bool fermion = false;
  bool complex = false;
  std::vector<std::string> reps;   // rep names, in slot order
  exact::Rational weight;
  int dagger_sign = 1;
  std::string conjugate;           // complex letters
  Location at;
};
struct Bracket {
  std::string a, b;
  Coefficient value;
  Location at;
};
struct Tensor {
  std::string name;
  std::vector<IndexSlot> slots;
  // Either explicit components, 1-based index tuples with their values (§10.4), or a closed form.
  std::vector<std::pair<std::vector<int>, Coefficient>> components;
  std::optional<Expression> closed_form;
  Location at;
};
enum class Parity { even, odd };
enum class Hermiticity { hermitian, antihermitian, none };
struct Operator {
  std::string name;
  std::vector<IndexSlot> open;
  Parity parity = Parity::even;
  Hermiticity hermiticity = Hermiticity::none;
  Expression body;
  Location at;
};
struct Closure {
  bool anticommutator = true;            // {A, B} or [A, B]
  std::string a, b;                      // operator names
  std::vector<std::string> a_indices, b_indices;
  Expression rhs;
  Location at;
};
struct Symmetry {
  enum class Kind { fermion_parity, grading, gradings_solve, antiunitary, charge_conjugation, u1 };
  Kind kind = Kind::fermion_parity;
  bool old = false;   // marked `old`: the old engine applied it (docs/MODEL_FORMAT.md §10.12)
  std::string name;
  std::vector<std::pair<std::string, int>> signs;                 // grading: letter, +1 or -1
  std::vector<std::pair<std::string, exact::Rational>> charges;   // u1: letter, charge
  // antiunitary and charge_conjugation: the action on each listed letter (§10.5). Unlisted letters are fixed.
  struct SlotMap {
    std::string map;   // "identity", "delta", "transpose", or a declared or primitive tensor with two indices
    std::string rep;   // the slot it acts on
  };
  struct Action {
    std::string letter;
    Coefficient coefficient;
    std::vector<SlotMap> maps;
  };
  std::vector<Action> actions;
  Location at;
};
struct Observable {
  std::string name;
  Expression body;
  Location at;
};
struct State {
  std::string name;
  std::vector<std::pair<std::string, std::string>> clauses;   // keyword, rest of the line (interpreted from step 4)
  Location at;
};

struct Model {
  std::string name;
  std::vector<Parameter> parameters;
  std::vector<Group> groups;
  std::vector<Rep> reps;
  std::vector<Letter> letters;
  std::vector<Bracket> brackets;
  std::vector<Tensor> tensors;
  std::vector<Operator> operators;
  std::string hamiltonian;
  std::vector<std::string> supercharges;   // operator names; one statement may list several (§10.2)
  std::vector<std::string> gauge_generators, global_generators, flavour_generators;
  std::vector<Closure> closures;
  std::vector<Symmetry> symmetries;
  std::vector<Observable> observables;
  std::vector<State> states;
  std::vector<std::string> scaling;        // as written; used by workflows (§8)
};

}  // namespace mqm::model
