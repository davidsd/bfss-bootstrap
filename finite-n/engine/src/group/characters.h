#pragma once
// Characters (docs/DESIGN.md §4.2, §5.5, §6.3, §7 "characters"): the weights of the primitive representations, and the
// multiplicity of an irreducible representation of the product group in a sector, the space spanned by the words of
// one letter content. The characters step counts invariants with it; keys, units and rows will use the covariant
// multiplicities. Nothing here knows a model. Every result is exact.
//
// Counts even under an involution: twisted_invariants gives the trace of a charge conjugation (theta(M) = -M^T on an
// SU(n) adjoint, an outer automorphism for n >= 3) on the invariants, so the even ones number (invariants + trace) / 2.
#include <cstdint>
#include <memory>
#include <utility>
#include <vector>

#include "exact/rational.h"
#include "group/group.h"

namespace mqm::group {

// ---- Weights of one factor ------------------------------------------------------------------------------------------
//
// A weight of a factor is an integer vector: the Dynkin labels of its semisimple part, then its abelian coordinates.
// The semisimple part, by factor:
//   - SU(n): A_{n-1}. U(n): A_{n-1} and one abelian coordinate, the charge under the centre (fundamental +1,
//     antifundamental -1, adjoint 0).
//   - Sp(n): C_n.
//   - Spin(d) and SO(d), with d = 2r or 2r + 1: d = 1 is trivial (no coordinates); d = 2 is abelian (one coordinate, the
//     rotation charge: vector +1 and -1, spinor +1/2 and -1/2); d = 3 is A_1; d = 4 is A_1 x A_1 (D_2); d = 5 is B_2;
//     d = 6 is D_3; d >= 7 is B_r or D_r.
//   - U(1): one abelian coordinate.
// Orthogonal coordinates (lambda_1, ..., lambda_r: the rotation weights in the planes (1,2), (3,4), ...) give the
// Dynkin labels a_i = lambda_i - lambda_{i+1} for i < r, and a_r = 2 lambda_r for B_r, lambda_{r-1} + lambda_r for D_r,
// lambda_r for C_r. For A_{n-1}, a_i = lambda_i - lambda_{i+1}, with lambda the n diagonal entries.
struct FactorLie {
  int rank = 0;             // the number of Dynkin labels
  int abelian = 0;          // the number of abelian coordinates
  // rank x rank, row-major: cartan[i * rank + j] = <alpha_i, alpha_j^vee>. Row i holds the Dynkin labels of the simple
  // root alpha_i, so the simple reflection is s_i(lambda) = lambda - lambda_i alpha_i, and rho = (1, ..., 1).
  std::vector<int> cartan;
};
FactorLie lie_data(const GroupFactor& g);

// The weights of a primitive representation, as distinct weights with their multiplicities, sorted lexicographically.
// The multiplicities sum to group::dimension(g, kind). Every representation is the complexification of the real or
// complex representation that tensor/basis.h builds:
//   - spinor: the minimal real Clifford module of tensor/clifford.h. Its weights are those of the Dirac spinor (every
//     sign choice of (+-1/2, ..., +-1/2) in orthogonal coordinates), each with multiplicity
//     (real dimension) / 2^floor(d/2): 1 for d = 1, 2, 8, 9 and 2 for d = 3 to 7;
//   - spinor_plus, spinor_minus (d a multiple of 4): the two halves of that module under the orientation
//     Gamma^1 ... Gamma^d of tensor/clifford.h, each with the weights of one chirality;
//   - adjoint: the roots, and the zero weight with multiplicity rank + abelian;
//   - commutant: the zero weight, with multiplicity group::dimension(g, RepKind::commutant);
//   - charge(q): the single abelian weight q.
// Abelian coordinates are stored multiplied by `abelian_scale`, the least common denominator of this representation's
// abelian coordinates, so that every entry is an integer.
struct Weights {
  int width = 0;                           // rank + abelian of the factor
  std::int64_t abelian_scale = 1;
  std::vector<std::int32_t> coords;        // weight k is coords[k * width] ... coords[k * width + width - 1]
  std::vector<std::int64_t> multiplicity;  // one per weight, each > 0
};
Weights weights(const GroupFactor& g, RepKind kind, const exact::Rational& charge = exact::Rational(0));

// The dimension of the irreducible representation with these dominant Dynkin labels (Weyl's dimension formula). The
// abelian coordinates do not change it.
std::int64_t irrep_dimension(const GroupFactor& g, const std::vector<int>& dynkin);

// ---- Sectors --------------------------------------------------------------------------------------------------------
//
// A letter's representation: one primitive representation for each factor it carries; the factors it does not carry
// act trivially. The sector of letter content n = (n_L) is the space
//
//   V_n = (x)_L Sym^{n_L}(R_L) for a boson, Lambda^{n_L}(R_L) for a fermion,
//
// with R_L the tensor product of the letter's parts: the space of words with that content, symmetrised as the letters'
// statistics require. This is also the old engine's definition (the export's README states it for each model).
struct LetterRep {
  struct Part {
    int factor = 0;                  // an index into the factors given to SectorSpaces
    RepKind kind = RepKind::vector;
    exact::Rational charge;          // RepKind::charge only
  };
  std::vector<Part> parts;           // at most one part per factor
  bool fermion = false;
};

// A subgroup of maximal rank of one Spin(d) or SO(d) factor (docs/DESIGN.md §6.3). The vector splits orthogonally into
// blocks of the given dimensions, and the subgroup is the product of Spin(d_i) (of SO(d_i) for an SO factor), in block
// order. The dimensions sum to d, and at most one of them is odd (none when d is even), so that the rank is kept. The
// plan derives the blocks from the state's fixed tensors; for example, P of rank 3 in d = 9 gives {3, 6}, and a unit
// vector n in d = 9 gives {8, 1}.
struct Restriction {
  int factor = 0;
  std::vector<int> blocks;
  // Per block (same order), its basis vectors in the factor's vector coordinates, as exact rows: the subgroup's invariant
  // tensors (each block's projector and volume form) are built from them by the invariant families. Empty when only the
  // counts are needed (characters reads `blocks` alone).
  std::vector<std::vector<std::vector<exact::Rational>>> bases;
};

// An irreducible representation of the group that the multiplicities refer to (SectorSpaces::group()): per factor, the
// dominant Dynkin labels of its semisimple part and its abelian coordinates.
struct Irrep {
  std::vector<std::vector<int>> dynkin;              // per factor: lie_data(factor).rank labels, each >= 0
  std::vector<std::vector<exact::Rational>> charge;  // per factor: lie_data(factor).abelian coordinates
  friend bool operator==(const Irrep&, const Irrep&) = default;
};

// The sector spaces of one set of letters under one group. Results are memoised inside the object, so the invariants
// of every sector up to a weight cutoff cost about one pass. Not thread safe: use one object per thread. Every result
// is exact and depends only on the arguments (never on the order of calls or the thread count).
class SectorSpaces {
 public:
  // The group is the product of `factors`. Each restriction replaces its factor, at the factor's position, by the
  // factors of its blocks (a block of dimension 1 is a trivial factor). Throws std::invalid_argument for a letter part
  // naming a missing factor or a kind its factor lacks, or for an invalid restriction.
  SectorSpaces(std::vector<GroupFactor> factors, std::vector<LetterRep> letters,
               std::vector<Restriction> restrictions = {});
  ~SectorSpaces();
  SectorSpaces(SectorSpaces&&) noexcept;
  SectorSpaces& operator=(SectorSpaces&&) noexcept;
  SectorSpaces(const SectorSpaces&) = delete;
  SectorSpaces& operator=(const SectorSpaces&) = delete;

  // The factors of the group the multiplicities refer to: the given ones, with each restricted factor replaced.
  const std::vector<GroupFactor>& group() const;

  // The number of invariants in V_n, i.e. the multiplicity of the trivial representation. `counts` has one entry per
  // letter, each >= 0. Throws std::overflow_error if the result does not fit in 64 bits.
  std::int64_t invariants(const std::vector<int>& counts);

  // The trace on the invariants of V_n of the involution C that acts as theta(M) = -M^T on the adjoint parts of the SU(n)
  // factors `factors` and as the scalar sign[L] on the other parts of letter L (a charge conjugation L -> -sign[L] L^T):
  // the twisted Molien sum, where the cycles of that factor contribute the twisted adjoint integral of their lengths
  // (group/symmetric.h). The C-even invariants number (invariants(counts) + trace) / 2. Throws std::invalid_argument
  // unless each of `factors` is an SU(n) factor on which every letter part is the adjoint, and std::overflow_error if a
  // value does not fit in 64 bits.
  std::int64_t twisted_invariants(const std::vector<int>& counts, const std::vector<int>& factors,
                                  const std::vector<std::int64_t>& sign);

  // The multiplicity of `lambda` in V_n. Same conditions.
  std::int64_t multiplicity(const std::vector<int>& counts, const Irrep& lambda);

  // Every irreducible representation with a nonzero multiplicity in V_n, with that multiplicity, in a fixed order:
  // lexicographic on the Dynkin labels, factor by factor, then on the abelian coordinates.
  std::vector<std::pair<Irrep, std::int64_t>> decompose(const std::vector<int>& counts);

 private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

}  // namespace mqm::group
