#pragma once
// The SU(2) example of docs/MODEL_FORMAT.md section 9.1, verbatim.
inline const char* const kSu2Example = R"MODEL(model bfss_su2
group spin  : Spin(9) role=global
group gauge : SO(3)   role=gauge          # SU(2) adjoint as an SO(3) vector, as in the old engine
rep V = spin.vector
rep S = spin.spinor                       # real, 16 components
rep A = gauge.vector
letter X   : boson   real rep=(V, A) weight=2 dagger=+1
letter Pi  : boson   real rep=(V, A) weight=4 dagger=-1
letter psi : fermion real rep=(S, A) weight=3 dagger=+1
bracket X Pi = 1
bracket Pi X = -1
bracket psi psi = 1
operator Q[q: S] odd antihermitian =
    - Gamma[I](q, b) Pi[I, a] psi[b, a]
    + 1/2 GammaAS[I, J](q, b) epshat[a, c, e] X[I, a] X[J, c] psi[b, e]
operator H even hermitian =
    - 1/2 Pi[I, a] Pi[I, a]
    + 1/4 X[I, a] X[I, a] X[J, b] X[J, b]
    - 1/4 X[I, a] X[I, b] X[J, a] X[J, b]
    - 1/2 Gamma[I](p, q) epshat[a, b, c] psi[p, a] X[I, b] psi[q, c]
operator G[a: A] even hermitian =
    epshat[a, b, c] X[J, b] Pi[J, c]
    - 1/2 epshat[a, b, c] psi[g, b] psi[g, c]
hamiltonian H
supercharges Q
gauge_generators G
closure {Q[p], Q[q]} = -2 delta[p, q] H - 2 Gamma[K](p, q) X[K, a] G[a]
symmetry fermion_parity
symmetry gradings solve
observable x2 = 1/36 X[I, a] X[I, a]                  # <X.X>/(d N^2), d = 9, N = 2
observable p = 1/36 Pi[I, a] Pi[I, a]
observable kinetic_per_component = -1/72 Pi[I, a] Pi[I, a]
observable x4 = 1/1296 X[I, a] X[I, a] X[J, b] X[J, b]   # <(X.X)^2>/(2 d^2 N^3)
observable energy = H
state vacuum {
  gauge singlet
  support singlet
  preserved Q
  energy zero
}
)MODEL";
