#pragma once
// Non-scalar discrete symmetries on the key bases (docs/KEYS.md "Method for the discrete reductions"; HANDOVER item
// 2b). A symmetry S of the state that maps letters linearly (charge conjugation: X -> -X^T for an SU(N) adjoint, N >= 3,
// where the transpose is no gauge rotation) maps each sector's invariant functionals to themselves:
// T_j(S x) = sum_k M[k][j] T_k(x). For an S-invariant state the keys y satisfy y = M^T y, so the sector's keys reduce to
// that invariant subspace, given by a basis U (r x r') in reduced echelon form (canonical, so the same rationals modulo
// every prime); a row c on the full keys reads U^T c on the reduced ones. Model-independent: the letter maps come from
// the model's symmetry declaration and the planner's bases.
#include <cstdint>
#include <optional>
#include <vector>

#include "exact/dense.h"
#include "exact/qi.h"
#include "model/ast.h"
#include "model/expand.h"
#include "plan/monomials.h"
#include "plan/plan.h"
#include "plan/sectors.h"
#include "tensor/modp.h"

namespace mqm::plan {

// A symmetry's action on one letter: a coefficient and, per part of the letter (plan order), a matrix acting on that
// part's components (x' = matrix x), or nothing for the identity.
struct LetterAction {
  exact::QI coefficient = exact::QI(1);
  std::vector<std::optional<exact::DenseMatrix>> parts;
};

// The actions of a declared symmetry on every plan letter (unlisted letters fixed). Supported slot maps: identity,
// delta, transpose on an SU(n) / U(n) adjoint part, and a declared tensor with two slots of the letter's
// representation (x' = T x on that part). An antiunitary K is returned as J = K o dagger, the linear map the moments
// keep (<J(O)> = <O> from <K O K^-1> = conj <O> and Hermiticity): on the components, as step 1 certifies it (the
// declared map on the planner's components, coefficients conjugated), each letter's coefficient times its dagger sign;
// letters must be real (a complex letter's dagger is another letter). Throws std::invalid_argument for anything else (naming it).
std::vector<LetterAction> letter_actions(const model::Model& model, const model::ExpandedModel& expanded,
                                         const Plan& plan, const model::Symmetry& symmetry);

// A non-scalar symmetry as the rows step applies it: its letter actions, and whether it reverses the order of the
// letters (J = K o dagger is an anti-automorphism: on a graded-symmetric network of f fermions, the sign
// (-1)^(f(f-1)/2)).
struct SymmetryAction {
  std::vector<LetterAction> letters;
  bool reverses_fermions = false;
};

// The applied symmetries of the plan whose action on sectors is not a scalar and that the characters step does not
// count (no PlanSymmetry::twist), with their letter actions: the later steps reduce the keys to their fixed space.
std::vector<SymmetryAction> nonscalar_actions(const model::Model& model, const model::ExpandedModel& expanded,
                                                         const Plan& plan);

// The applied charge conjugation that acts on sectors by no scalar and whose fixed space the characters step counts
// (PlanSymmetry::twist non-empty): the keys of every sector are its even invariants. nullptr when there is none.
const PlanSymmetry* twisted_symmetry(const Plan& plan);

// theta(M) = -M^T on the adjoint of an SU(n) or U(n) factor, as the matrix acting on the planner's adjoint components.
exact::DenseMatrix adjoint_theta(const group::GroupFactor& g);

// That symmetry's action on every letter, from the plan alone: theta(M) = -M^T on the adjoint parts of the twisted
// factors (the transpose on the planner's adjoint basis, negated), times the letter's scalar s.factor[L]. A transpose
// of an SU(2) adjoint is left out: it is conjugation by i sigma_2, a gauge rotation, which no invariant sees.
std::vector<LetterAction> twisted_actions(const Plan& plan, const PlanSymmetry& s);

// The image of a sector point under letter actions: every letter tensor (every copy of a fermion) mapped part by part.
SectorPoint act(const modp::Fp& f, const Plan& plan, const std::vector<LetterAction>& action, const SectorPoint& x);

// Whether every letter action is diagonal on the letter's components (every part matrix diagonal): then each monomial
// of the components is an eigenvector, with the sign component_sign gives.
bool diagonal(const std::vector<LetterAction>& action);

// For diagonal actions: the eigenvalue of letter L's flat component c (row-major over its parts) modulo p.
std::uint64_t component_eigenvalue(const modp::Fp& f, const Plan& plan, const std::vector<LetterAction>& action, int L, int c);

// M (r x r, M[k][j] the k-th coordinate of T_j o S) for the sector basis read through its pivots.
std::vector<std::vector<std::uint64_t>> symmetry_matrix(const modp::Fp& f, const Plan& plan, const SectorBasis& basis,
                                                        const PivotBasis& pivots, const SymmetryAction& action);

// U (r x r'): the vectors fixed by every M^T, in reduced echelon form over their pivot entries (canonical).
std::vector<std::vector<std::uint64_t>> invariant_basis(const modp::Fp& f,
                                                        const std::vector<std::vector<std::vector<std::uint64_t>>>& ms,
                                                        int r);

// invariant_basis of the sector's symmetry_matrix for every action, cached per (prime, model, state, level, sector,
// rank) for the life of the process: member coordinates are intrinsic (any separating probes give them), so U depends on
// the prime and the members only, and every step of a run (rows over each prime, the Gram's fields, prepare) reads the
// same sectors. Each matrix is built over up to MQM_SYM_THREADS threads (default 8) for a sector of rank >= 256: measured
// 2026-10-11, sym_qm_d6_hw L8 weight, X^3 Pi psi^2 (rank 3708) took over 30 min per read on one thread.
std::vector<std::vector<std::uint64_t>> invariant_keys(const modp::Fp& f, const Plan& plan, const SectorBasis& basis,
                                                       const PivotBasis& pivots, const std::vector<SymmetryAction>& actions,
                                                       const std::string& label);

}  // namespace mqm::plan
