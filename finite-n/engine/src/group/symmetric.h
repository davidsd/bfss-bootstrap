#pragma once
// Characters of the symmetric groups and the SU(N) adjoint invariant traces they give (exact integers); ported from the
// old engine's basis/symmetric_group.py (docs/KEYS.md "Method for the discrete reductions").
//
// For K traceless adjoint SU(N) letters and a permutation pi of cycle type `cycles`: tr(pi | Inv(sl_N^(x)K)) or, with
// the outer automorphism theta(M) = -M^T on every factor, tr(theta^(x)K pi | Inv(sl_N^(x)K)); equivalently
// int_SU(N) prod_j tr(g^(k_j) | sl_N) dg and int prod_j tr((theta g)^(k_j) | sl_N) dg. By Schur-Weyl duality the
// invariants of gl_N^(x)K = End(V^(x)K) are (+)_(lambda |- K, len lambda <= N) End(S^lambda): pi acts by conjugation
// (trace chi_lambda(pi)^2) and theta^(x)K by P_sigma -> (-1)^K P_(sigma^-1) (trace (-1)^K chi_lambda(pi^2));
// gl_N = sl_N (+) C 1 with theta(1) = -1, so Moebius inversion over the cycles gives the sl_N traces.
#include <cstdint>
#include <vector>

namespace mqm::group {

// chi_lambda(nu) of S_n by the Murnaghan-Nakayama rule (both partitions of n; nu in any order).
std::int64_t symmetric_character(const std::vector<int>& lambda, const std::vector<int>& nu);

// tr(pi | Inv(sl_N^(x)K)) (twisted: with theta^(x)K) for pi of cycle type `cycles` (K = their sum), N >= 2. Throws
// std::overflow_error when a value leaves 64 bits.
std::int64_t adjoint_invariant_trace(std::vector<int> cycles, int n, bool twisted);

}  // namespace mqm::group
