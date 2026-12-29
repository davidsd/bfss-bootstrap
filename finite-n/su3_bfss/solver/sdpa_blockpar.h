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
/* NEW FILE (GPLv2 2a notice), 2026-11-29: when the loop over the SDP blocks should itself be the parallel one.
   2026-12-02: gated on the work of the operation, and the team sized by it. */
/* sdpa_blockpar.h: when the loop over the SDP blocks should itself be the parallel one.

   The solver's block-diagonal operations (products, Cholesky factors, inverses, smallest eigenvalues) loop over the
   blocks one after the other and leave the threading to the kernels inside one block (Rgemm, Rtrsm, ...). With
   hundreds of blocks of a few hundred rows (SU(3) BFSS L12: 579 blocks up to 262) or dozens of tiny ones (truss5: 33
   of order <= 11) most of that time is spent in blocks too small for a kernel to thread, one after the other.
   sdpa_blockpar_team(space, kind) returns the number of threads for `omp parallel for schedule(dynamic, 1)` over the
   blocks, or 1 (serial: the loop as upstream wrote it), from:
     - no parallel region open, more than one thread, at least four blocks, and no block dominating (the sum of n^3 is
       at least four times the largest n^3: otherwise the largest block's own kernels are the better parallelism);
     - the operation's work, in dd multiply-adds, estimated from the block orders by its kind (BP_N2: n^2 per block,
       inner products, symmetrising, transposing; BP_N3: n^3, products and factorisations; BP_EIG: 4 n^3, smallest
       eigenvalues), at least SDPA_PAR_MIN_WORK (20000: the fork's MPLAPACK_OMP_MIN_GEMM_WORK, 52-82 us of arithmetic
       on the i9-13900K against a ~2 us fork/join);
     - one thread per SDPA_PAR_GRAIN (2500) of that work, at most one per block and at most omp_get_max_threads().
   Every block is still computed by the same serial code as before, so the results are the same bit for bit.
   SDPA_BLOCKPAR=0 switches this off. sdpa_par_team(work, tasks) is the same gate for other loops of independent tasks
   (the constraint loops of sdpa_dataset.cpp). */
#ifndef SDPA_BLOCKPAR_H
#define SDPA_BLOCKPAR_H

#include <cstdlib>
#include <sdpa_struct.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#ifndef SDPA_PAR_MIN_WORK
#define SDPA_PAR_MIN_WORK 20000.0
#endif
#ifndef SDPA_PAR_GRAIN
#define SDPA_PAR_GRAIN 2500.0
#endif

namespace sdpa {

enum { BP_N2 = 2, BP_N3 = 3, BP_EIG = 4 };

inline bool sdpa_par_ok() {
#ifdef _OPENMP
    static int mode = -1;
    if (mode < 0) {
        const char *e = getenv("SDPA_BLOCKPAR");
        mode = (e != NULL && e[0] == '0') ? 0 : 1;
    }
    return mode == 1 && omp_get_max_threads() > 1 && !omp_in_parallel();
#else
    return false;
#endif
}

/* threads for a loop of `tasks` independent tasks holding `work` dd multiply-adds in all: 1 means run it serially */
inline int sdpa_par_team(double work, int tasks) {
#ifdef _OPENMP
    if (tasks < 2 || work < SDPA_PAR_MIN_WORK || !sdpa_par_ok()) {
        return 1;
    }
    double t = work / SDPA_PAR_GRAIN;
    const int mx = omp_get_max_threads();
    if (t > (double)mx) {
        t = (double)mx;
    }
    if (t > (double)tasks) {
        t = (double)tasks;
    }
    return t < 2.0 ? 1 : (int)t;
#else
    (void)work;
    (void)tasks;
    return 1;
#endif
}

inline int sdpa_blockpar_team(const DenseLinearSpace &a, int kind) {
    if (a.SDP_nBlock < 4 || !sdpa_par_ok()) {
        return 1;
    }
    double tot3 = 0.0, mx3 = 0.0, tot2 = 0.0;
    for (int l = 0; l < a.SDP_nBlock; ++l) {
        const double n = (double)a.SDP_block[l].nRow;
        const double w = n * n * n;
        tot3 += w;
        tot2 += n * n;
        if (w > mx3) {
            mx3 = w;
        }
    }
    if (tot3 < 4.0 * mx3) {
        return 1;
    }
    const double work = (kind == BP_N2) ? tot2 : (kind == BP_EIG ? 4.0 * tot3 : tot3);
    return sdpa_par_team(work, a.SDP_nBlock);
}

} // namespace sdpa

#endif
