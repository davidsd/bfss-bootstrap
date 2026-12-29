/*
This file is part of sdpa-dd-omp, a modified SDPA-DD. It is a new file, with no upstream counterpart.

This program is free software; you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation; either version 2 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program; if not, write to the Free Software
Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301  USA
*/
/* NEW FILE (GPLv2 2a notice), 2026-11-29: double-double vector kernels for dense constraint matrices; 2026-12-02: the
   dense Cholesky factorisation (potrf_lower), and several inner products in Rdot's order at once (dotk). */
/* sdpa_ddkern (2026-11-29): double-double kernels for problems whose data matrices are dense
   (SU(3) BFSS L12: m = 1,822 constraints, every one dense over 579 blocks up to 262 x 262; 2.57e9 entries).

   The solver's dense Schur-complement loop computes, for every constraint i of a block, G_i = X A_i Z^-1 (two
   n^3 products through Rgemm) and then A_j . G_i for every j <= i by a scalar Rdot over all n^2 entries. With m^2/2
   pairs of 1 MB matrices that loop is bound by memory traffic (75 TB an iteration at L12), not by arithmetic, and stops
   scaling long before a node's cores are used. Here:
     - the products of QD's dd_real exactly as QD computes them (its sloppy multiplication and addition), four at a
       time with AVX2 + FMA (the FMA only as the exact error term of a product, which is what QD's split computes);
     - gemm: the reference order of Rgemm_NN entry by entry, so the result is the one Rgemm gives, bit for bit;
     - the pair loop as tiles (constraints i x constraints j) swept column by column over the UPPER triangle of the
       symmetric A_j against G_i + G_i^T (half the multiplications), four G's against one A column at a time,
       with one running sum per pair whose order of additions depends on nothing but the block size (so the result
       does not depend on the number of threads).
   Enabled when the CPU has AVX2 and FMA; SDPA_DDK=0 keeps the solver's own routines. */
#ifndef SDPA_DDKERN_H
#define SDPA_DDKERN_H

#include <cstddef>
#include <qd/dd_real.h>
#include <mplapack_config.h>

namespace sdpa {
namespace ddk {

bool enabled();

/* C = A B, n x n, column-major: C[i,j] = sum over l = 0 .. n-1 in turn of B[l,j] * A[i,l] (terms with B[l,j] = 0
   skipped), as Rgemm_NN with alpha = 1, beta = 0 */
void gemm(int n, const dd_real *A, const dd_real *B, dd_real *C);

/* G[a + n b] += G[b + n a] for a < b (the upper triangle becomes that of G + G^T; the diagonal and the lower
   triangle stay) */
void symmetrize_upper(int n, dd_real *G);

/* One running sum of a pair (i, j): four lanes and the scalar tail of the columns. */
struct PairAcc {
    double h[4], l[4];
    dd_real tail;
};

void acc_zero(PairAcc *acc, size_t count);
dd_real acc_value(const PairAcc &acc);

/* acc[q] += sum over a = 0 .. len-1 of a_col[a] * g_col[q][a], for q = 0 .. nq-1 (any nq; four at a time inside) */
void dot_cols(int len, const dd_real *a_col, const dd_real *const *g_cols, PairAcc *const *acc, int nq);

/* sum of x[i] * y[i], i < len: eight lanes, then the scalar tail (not the order of Rdot); dot_enabled(): the kernels are
   enabled and SDPA_DDK_DOT=1 (2026-12-02: off by default, so that inner products keep Rdot's result) */
bool dot_enabled();
dd_real dot(size_t len, const dd_real *x, const dd_real *y);

/* out[q] = x[q] . y over len entries for q = 0 .. nq-1, each as Rdot(len, x[q], 1, y, 1) computes it: the same QD
   operations in the same order (0, then += x[q][i] * y[i] for i = 0 .. len-1), one vector lane per q, so the results
   are Rdot's bit for bit; at most DOTK at once in the vector form (more go through the scalar loop). dotk_enabled():
   such a CPU, and neither SDPA_DDK=0, SDPA_DDK_DOTK=0 nor SDPA_DDK_DOT=1 (2026-12-02). */
enum { DOTK = 16 };
bool dotk_enabled();
void dotk(int len, const dd_real *const *x, const dd_real *y, dd_real *out, int nq);

/* y[i] += alpha * x[i], each entry as QD computes it */
void axpy(size_t len, const dd_real &alpha, const dd_real *x, dd_real *y);

/* Rpotrf("Lower", n, a, lda, info) of the bundled MPLAPACK with its panel kernels (Rsyrk, Rgemm "N","T", Rtrsm
   Right/Lower/Transpose) several rows at a time in vector registers (AVX2 + FMA or aarch64 NEON): the same factor and
   info, bit for bit (2026-12-02). potrf_enabled(): such a CPU, and neither SDPA_DDK=0 nor SDPA_DDK_CHOL=0. */
bool potrf_enabled();
/* schur: the Schur complement (threads from 20000 multiply-adds a panel call, SDPA_DDK_CHOL_PARMIN_SCHUR), otherwise a
   factor of X or Z (from 400000, SDPA_DDK_CHOL_PARMIN): see chol_team in sdpa_ddkern.cpp. aarch64 with threads: Rpotrf
   below 400 rows (SDPA_DDK_CHOL_NEON_MIN), the Schur complement's gate above. */
void potrf_lower(int n, dd_real *a, int lda, mplapackint &info, bool schur = false);

} // namespace ddk
} // namespace sdpa

#endif
