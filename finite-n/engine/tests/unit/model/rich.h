#pragma once
// A model that uses every construct of docs/MODEL_FORMAT.md: matrix notation, Dual, lines, complex letters, charges,
// tensors, every symmetry form, observables with every coefficient form, a state.
inline const char* const kRich = R"MODEL(model rich
parameter N : integer = 3
parameter mu : rational
parameter c : rational = 2
group spin : Spin(9) role=global
group gauge : SU(N) role=gauge
group fl : U(2) role=flavour
group ch : U(1) role=global
rep V = spin.vector
rep S = spin.spinor
rep A = gauge.adjoint
rep F = gauge.fundamental
rep Fb = gauge.antifundamental
rep Ff = fl.fundamental
rep Ffb = fl.antifundamental
rep Q1 = ch.charge(1)
rep Qm1 = ch.charge(-1)
letter X : boson real rep=(V, A) weight=2 dagger=+1
letter Pi : boson real rep=(V, A) weight=4 dagger=-1
letter psi : fermion real rep=(S, A) weight=3 dagger=+1
letter Z : boson complex rep=(Q1, A) weight=1 dagger=+1 conjugate=Zb
letter Zb : boson complex rep=(Qm1, A) weight=1 dagger=+1 conjugate=Z
letter Phi : boson complex rep=(F, Ff) weight=1 dagger=+1 conjugate=Phib
letter Phib : boson complex rep=(Fb, Ffb) weight=1 dagger=+1 conjugate=Phi
bracket X Pi = 1
bracket Pi X = -1
bracket psi psi = 1
bracket Z Zb = 1
bracket Phi Phib = 1
tensor P[I: V, J: V] = { [1, 1]: 1, [2, 2]: 1 }
tensor n[I: V] = { [9]: 1 }
tensor Pm[p: S, q: S] = 1/2 delta[p, q] - 1/2 n[I] Gamma[I](p, q)
operator H even hermitian =
    - 1/2 Tr(Pi[I] Pi[I])
    - 1/4 Tr([X[I], X[J]] [X[I], X[J]])
    + 1/2 i c Gamma[I](p, q) Tr(psi[p] [X[I], psi[q]])
    - 3/4 mu
    + Tr(Zb[m] Z[m])
operator Q[q: S] odd antihermitian =
    - Gamma[I](q, b) Tr(Pi[I] psi[b])
    + 1/2 GammaAS[I, J](q, b) Tr([X[I], X[J]] psi[b])
operator G[a: A] even hermitian =
    Tr([X[J], Pi[J]] Dual[a])
    - 1/2 Tr(psi[r] psi[r] Dual[a])
operator W[f: Ffb, g: Ff] even none = Line(Phib[f] X[I] X[I] Phi[g])
hamiltonian H
supercharges Q
gauge_generators G
flavour_generators W
closure {Q[p], Q[q]} = -2 delta[p, q] H - 2 Gamma[K](p, q) X[K, a] G[a]
symmetry fermion_parity
symmetry gradings solve
symmetry grading g1 signs=(X:+1, Pi:+1, psi:-1)
symmetry antiunitary K0 { X: -1 * delta(V), Pi: -1 * delta(V), psi: +1 * identity(S) }
symmetry charge_conjugation { X: -transpose, Pi: -transpose, psi: -transpose }
symmetry u1 M charges=(Z:+2, Zb:-2, Phi:1/2, Phib:-1/2)
observable x2 = 1/36 X[I, a] X[I, a]
observable e = H
observable w = (X[I, a] + Pi[I, a]) (X[I, a] + Pi[I, a])
observable k1 = 1/2 i mu X[I, a] X[I, a]
observable k2 = mu^-1 X[I, a] X[I, a]
observable k3 = c/3 X[I, a] X[I, a]
observable k4 = 1/N X[I, a] X[I, a]
observable k5 = (c + mu) X[I, a] X[I, a]
observable k6 = 2 N^2 X[I, a] X[I, a]
observable k7 = - 3/4 mu
observable k8 = 2 * X[I, a] X[I, a]
observable k9 = (1/2) X[I, a] X[I, a] - (1 - mu) Pi[I, a] Pi[I, a]
state vacuum {
  gauge singlet
  support singlet
  preserved Q
  energy zero
}
)MODEL";
