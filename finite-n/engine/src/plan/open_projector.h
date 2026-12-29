#pragma once
// A block's middle form on one plan factor's open letters (docs/GRAM.md §4.2): the central idempotent P of lambda's part
// on that factor (its census factors) acting on polynomials in the factor's open letters (Sym / Lambda of their kinds),
// and D, the invariant form's weights on their monomials (alpha! per bosonic letter times the inverse metric's diagonal
// entry per variable: the plain contraction of two symmetric tensors, up to a constant per letter). P is the product over the other irreps sigma of the open letters of
// (Z - e_Z(sigma)) / (e_Z(lambda) - e_Z(sigma)), Z the factor's Casimirs and Pfaffians on the open letters
// (plan::OpenOperators in the original basis), one step per distinct eigenvalue, Casimirs first, each step only where an
// irrep is still left. P = 1 when lambda is the only irrep (most of the blocks that carry the work). Irreps that no Z
// separates from lambda (other than lambda-bar in a real form, which P keeps) stay in P: they must not occur in the
// contents, which the units check. Built once per (factor, lambda there, open letters) and shared by every block and
// content of that key; columns P e_beta on demand, cached. Thread safe. Model-independent.
#include <cstdint>
#include <map>
#include <memory>
#include <mutex>
#include <unordered_map>
#include <utility>
#include <vector>

#include "group/characters.h"
#include "plan/casimirs.h"
#include "plan/open_content.h"
#include "plan/open_operators.h"
#include "plan/plan.h"
#include "tensor/modp.h"

namespace mqm::plan {

class OpenProjector {
 public:
  using Open = OpenOperators::Open;  // per open letter (in `letters` order): its components, ascending
  using Column = std::vector<std::pair<Open, std::uint64_t>>;

  // `letters`: the open letters of plan factor `factor` (each one part of that factor); lambda an irrep of the census
  // group (only its labels on the factor's census factors matter); real_form: P keeps lambda-bar's part as well.
  OpenProjector(const modp::Fp& f, const Plan& plan, const Casimirs& cas, int factor, const std::vector<OpenLetter>& letters,
                const group::Irrep& lambda, bool real_form);
  ~OpenProjector();

  bool identity() const { return steps_.empty(); }
  bool pfaffian() const;  // some step is a Pfaffian (a Spin(4k) factor)
  std::size_t steps() const { return steps_.size(); }
  std::size_t irreps() const { return irreps_; }   // irreps of the open letters (with multiplicity), lambda's included
  std::size_t unseparated() const { return unseparated_; }  // irreps no Z separates from lambda (left in P)
  // D at a monomial
  std::uint64_t weight(const Open& alpha) const;
  // P e_beta (sparse, ascending monomials)
  std::shared_ptr<const Column> column(const Open& beta);
  std::size_t columns_built() const;

  // Packed monomials (the Gram's keys): component k of a monomial (letters in order, each letter's components ascending)
  // in bits [5k, 5k + 5) of a 128-bit key. Every open letter's dimension is at most 32 (checked).
  using Key = unsigned __int128;
  using PackedColumn = std::vector<std::pair<Key, std::uint64_t>>;  // ascending keys, the form folded in: D_a P(a, b)
  Key pack(const Open& a) const;
  std::size_t slots() const { return slots_; }  // components per monomial
  // D P e_b at the packed monomial b (cached; thread safe)
  std::shared_ptr<const PackedColumn> packed_column(Key b);
  std::uint64_t packed_weight(Key a) const;  // D at the packed monomial a
  std::size_t packed_built() const;
  double seconds() const { return seconds_; }  // spent building packed columns
  double column_entries() const { return entries_; }  // entries of the packed columns built, summed
  std::size_t krylov_columns() const { return krylov_columns_; }
  double krylov_work() const { return krylov_work_; }

 private:
  using PVec = std::vector<std::pair<Key, std::uint64_t>>;
  struct KeyHash {
    std::size_t operator()(Key k) const {
      const std::uint64_t h = static_cast<std::uint64_t>(k) * 0x9E3779B97F4A7C15ull ^ static_cast<std::uint64_t>(k >> 64) * 0xBF58476D1CE4E5B9ull;
      return static_cast<std::size_t>(h ^ (h >> 29));
    }
  };
  PVec d_apply(std::size_t c, int A, const PVec& v) const;  // D_A on a packed polynomial
  PVec apply(std::size_t op, const PVec& v) const;           // an operator (Casimir or Pfaffian)
  PVec krylov_column(Key b, double& work);                  // D P e_b by the Casimir product
  // the monomials met so far (an index) and, per operator, each one's image (by index), computed once
  std::uint32_t index_of(Key a);
  const std::vector<std::pair<std::uint32_t, std::uint64_t>>& image(std::size_t op, std::uint32_t a);
  std::unordered_map<Key, std::uint32_t, KeyHash> index_;
  std::vector<Key> keys_;
  std::map<std::size_t, std::vector<std::vector<std::pair<std::uint32_t, std::uint64_t>>>> images_;
  std::map<std::size_t, std::vector<char>> imaged_;
  std::vector<std::uint64_t> acc_;
  std::vector<char> touched_;
  std::size_t krylov_columns_ = 0;
  double krylov_work_ = 0;  // derivation entries the Casimir columns produced (the deterministic switch to the commutant)
  mutable double derived_ = 0;  // derivation entries produced (d_apply), a work counter
  const Plan* plan_ = nullptr;
  std::vector<OpenLetter> letters_;
  int factor_ = 0;
  const Casimirs* cas_ = nullptr;
  std::vector<int> dim_, count_, offset_;
  std::size_t slots_ = 0;
  // per census factor with generators here, per generator, per letter, per component y: (c, G[y][c]) nonzero
  std::map<std::size_t, std::vector<std::vector<std::vector<std::vector<std::pair<int, std::uint64_t>>>>>> sparse_;
  std::map<Key, std::shared_ptr<const PackedColumn>> packed_;
  double seconds_ = 0, entries_ = 0;
  struct Step {
    std::size_t op = 0;      // index into OpenOperators::ops()
    std::uint64_t e = 0;     // the eigenvalue it removes
    std::uint64_t inv = 0;   // 1 / (e_lambda - e)
  };
  const modp::Fp* f_;
  Plan aug_;
  std::unique_ptr<OpenOperators> ops_;
  std::vector<Step> steps_;
  std::vector<char> fermion_;
  std::vector<std::vector<std::uint64_t>> metric_;  // per open letter: the invariant form's diagonal on its components
  std::size_t irreps_ = 0, unseparated_ = 0;
  mutable std::mutex lock_;
  std::map<Open, std::shared_ptr<const Column>> cache_;
};

}  // namespace mqm::plan
