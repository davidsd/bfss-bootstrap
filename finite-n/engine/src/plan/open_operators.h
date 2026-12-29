#pragma once
// The census factors' Casimirs and Pfaffians acting on an open content's monomials (docs/GRAM.md §2). On the open
// letters' symbol, a generator's action on every slot of a letter (the dual action of plan::casimir_terms) is the
// derivation D_G = sum_{y,c} G[y][c] x_c d/dx_y of the letter's polynomial (in place on a fermion's Grassmann product),
// so the Casimir sum_{A,B} g^{AB} D_A D_B and the Pfaffian are sparse operators on the open letters' monomials. A
// network's image at a monomial pivot is then a sparse sum of the network's own coefficients at the neighbouring
// monomials: the network is compiled once and read, never rewritten per term (measured: one compiled network per
// Casimir term was most of the units' time). Rows are built on demand, for the pivots' open parts only (measured: the
// whole operator on up to 43,680 open monomials of SU(2) L9 cost more than every read). Model-independent.
#include <cstddef>
#include <cstdint>
#include <functional>
#include <map>
#include <utility>
#include <vector>

#include "plan/casimirs.h"
#include "plan/monomials.h"
#include "plan/slot_weights.h"
#include "plan/plan.h"
#include "tensor/modp.h"

namespace mqm::plan {

class OpenOperators {
 public:
  // The open letters are the letters of `aug` from `first_open` on, with the counts `counts` (one per open letter).
  // One operator per census factor acting on some open letter (its Casimir) and per Spin(4k) factor (its Pfaffian).
  // With `basis`, the open letters' monomials are in its weight basis (a generator G acts as W^-1 G W).
  OpenOperators(const modp::Fp& f, const Plan& aug, std::size_t first_open, const std::vector<int>& counts,
                const Casimirs& cas, const SlotWeights* basis = nullptr);

  struct Op {
    std::size_t factor = 0;   // census factor
    bool pfaffian = false;
    // 2026-12-02, build n24: the SQUARE of the factor's cubic Casimir (Casimirs::cubic). Listed only when
    // the open letters hold two irreps with one quadratic Casimir value on the factor and different cubic squares
    // (SU(4): (1 2 1) with (4 0 0), (0 0 4), from three adjoint slots), so every other open content keeps its
    // operators, kernels and values bit for bit. MQM_NO_CUBIC=1: never listed (the builds before).
    bool cubic = false;
    bool quadratic() const { return !pfaffian && !cubic; }
  };
  const std::vector<Op>& ops() const { return ops_; }

  // The monomials whose coefficients give the operator's image at the monomial q of the augmented sector (q's other
  // letters unchanged), with their weights: (Z N)(q) = sum w coef_N(q').
  std::vector<std::pair<Monomial, std::uint64_t>> neighbours(std::size_t op, const Monomial& q);
  // rows built so far (work counter)
  std::size_t rows_built() const { return built_; }

  using Open = std::vector<std::vector<int>>;      // per open letter: its components, ascending
  // The operator applied to a polynomial in the open letters given by its monomial coefficients: Z v, the operator whose
  // rows neighbours() reads (each occurrence of a variable y replaced by sum_c G[y][c] x_c, per generator; a fermion's
  // sign of sorting c into place).
  std::map<Open, std::uint64_t> apply(std::size_t op, const std::map<Open, std::uint64_t>& v);
  // generator A of census factor c on each open letter: G[letter][y][c] modulo p (empty: not on that letter), and g^{AB}
  const std::vector<std::vector<std::vector<std::uint64_t>>>& generator(std::size_t c, int A) const { return gens_.at(c)[static_cast<std::size_t>(A)]; }
  const std::vector<std::vector<std::uint64_t>>& inverse_form(std::size_t c) const { return inv_form_.at(c); }
  // d^{ABC} of census factor c modulo p, at (A n + B) n + C (only for a factor with a cubic operator listed)
  const std::vector<std::uint64_t>& cubic_form(std::size_t c) const { return cubic_form_.at(c); }

 private:
  // D_A x^alpha (the column of D_A at alpha)
  std::map<Open, std::uint64_t> d_col(int A, std::size_t factor, const std::map<Open, std::uint64_t>& v);
  using Row = std::vector<std::pair<Open, std::uint64_t>>;
  // row beta of D_A: every alpha with a nonzero coefficient of x^beta in D_A x^alpha
  const Row& d_row(int A, std::size_t factor, const Open& beta);
  const modp::Fp* f_;
  const Plan* aug_;
  const Casimirs* cas_;
  std::size_t first_open_;
  std::vector<int> dim_;
  std::vector<char> fermion_;
  std::vector<Op> ops_;
  // per census factor: per generator, per open letter its matrix G[y][c] modulo p (empty: not on that letter)
  std::map<std::size_t, std::vector<std::vector<std::vector<std::vector<std::uint64_t>>>>> gens_;
  std::map<std::size_t, std::vector<std::vector<std::uint64_t>>> inv_form_;  // per census factor: g^{AB} modulo p
  std::map<std::pair<std::size_t, int>, std::map<Open, Row>> d_rows_;  // memo: (factor, generator) -> beta -> row
  // row beta of the cubic Casimir C3 = sum d^{ABC} D_A D_B D_C (memo per factor), and C3 on a column
  const Row& cubic_row(std::size_t factor, const Open& beta);
  std::map<Open, std::uint64_t> cubic_col(std::size_t factor, const std::map<Open, std::uint64_t>& v);
  std::map<std::size_t, std::vector<std::uint64_t>> cubic_form_;  // per census factor: d^{ABC} modulo p
  std::map<std::size_t, std::map<Open, Row>> cubic_rows_;
  std::map<std::size_t, std::map<Open, std::vector<std::pair<Open, std::uint64_t>>>> rows_;  // memo per op
  std::size_t built_ = 0;
};

}  // namespace mqm::plan
