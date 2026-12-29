#pragma once
// The general Clifford core for Spin(d), any d (docs/DESIGN.md §4.1, D8; docs/MODEL_FORMAT.md §5).
//
// Every spinor of the model class is a real letter in the minimal real Clifford module, as in the old lower-SUSY
// builder: 16 real components for d = 9, 8 for d = 5, 4 for d = 3, 2 for d = 2. Complex and quaternionic
// structures appear as the commutant of the module (the R-symmetry), which the symmetry audit finds (docs/DESIGN.md
// §5.3) and the model file declares.
#include <vector>

#include "exact/dense.h"

namespace mqm::tensor {

struct CliffordModule {
  int d = 0;
  int n = 0;                                // group::dimension(Spin(d), spinor)
  // gamma[0..d-1]: real symmetric n x n matrices with entries -1, 0 or 1 and
  // gamma[I] gamma[J] + gamma[J] gamma[I] = 2 delta_IJ 1.
  std::vector<exact::DenseMatrix> gamma;
  exact::DenseMatrix orientation;           // gamma[0] gamma[1] ... gamma[d-1]
  // A basis of the real antisymmetric n x n matrices R with R gamma[I] = gamma[I] R for every I, the commutant: no
  // element for d = 9, the three quaternion units for d = 5, one complex structure for d = 3. Exact, rational entries.
  std::vector<exact::DenseMatrix> commutant;
};

// The module of Spin(d) for 1 <= d <= 16 (throws std::invalid_argument otherwise). Deterministic: the same matrices in
// every run on every machine. Verified exactly before it is returned (the Clifford relations, symmetry, the entries,
// the commutant's defining property and that it spans the whole commutant); a failure throws std::logic_error. Built
// once per d and cached; the reference stays valid for the life of the program.
const CliffordModule& real_clifford_module(int d);

// The antisymmetrised product Gamma^[I1 ... Ik] = (1/k!) sum over permutations s of sign(s) gamma[I_s(1)] ...
// gamma[I_s(k)] for indices in 0..d-1 (GammaAS, docs/MODEL_FORMAT.md §5). Zero when two indices coincide; for distinct
// indices it equals gamma[I1] ... gamma[Ik].
exact::DenseMatrix gamma_antisymmetrized(const CliffordModule& m, const std::vector<int>& indices);

// The generators of Spin(d) on the module: Sigma^{IJ} = (1/2) gamma[I] gamma[J] for I < J, in the order
// (0,1), (0,2), ..., (0,d-1), (1,2), ..., (d-2,d-1). Real antisymmetric. With the vector generators
// M^{IJ} = E_IJ - E_JI of tensor/basis.h, in the same order, they satisfy
//   Sigma^{IJ} gamma[K] - gamma[K] Sigma^{IJ} = sum_L (M^{IJ})_{LK} gamma[L],
// so Gamma[I](p, q) is an invariant tensor.
std::vector<exact::DenseMatrix> spin_generators(const CliffordModule& m);

}  // namespace mqm::tensor
