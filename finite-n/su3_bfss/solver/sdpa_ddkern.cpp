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
   dense Cholesky factorisation (potrf_lower), and the NEON (aarch64) form of its kernels; several inner products in
   Rdot's order at once (dotk); floating-point contraction pinned off in this file. */
/* sdpa_ddkern.cpp (2026-11-29): see sdpa_ddkern.h. New file; not part of upstream sdpa-dd. */
#include "sdpa_ddkern.h"

#include <cstdlib>
#include <cstring>

#include <algorithm>
#include <vector>
#include <mplapack_dd.h>
#include <mpblas_dd.h>
#include "mplapack_omp_tuning.h"
#ifdef _OPENMP
#include <omp.h>
#endif

#if defined(__x86_64__)
#include <immintrin.h>
#define DDK_X86 1
#else
#define DDK_X86 0
#endif
#if defined(__aarch64__)
#include <arm_neon.h>
#define DDK_ARM 1
#else
#define DDK_ARM 0
#endif

/* 2026-12-02: no contraction of a product and a sum into an FMA in this file, whatever the build's flags. The kernels
   below run with FMA enabled (target "avx2,fma" on x86), so a build without the fork's -ffp-contract=off (its CI's
   auto-var-init job puts its own CXXFLAGS on the make line) let GCC fuse their sloppy QD operations, inlined header
   operators and vector intrinsics alike: other bits than Rpotrf and Rdot (CI job 8537: truss5 ended PARTIAL). The fork's
   own x86 code has no FMA to fuse into; with this pin these kernels do not depend on the flag either. The explicit
   fma of two_prod stays (an explicit fma is never undone). */
#pragma GCC push_options
#pragma GCC optimize("fp-contract=off")

namespace sdpa {
namespace ddk {

static int g_enabled = -1;
static int g_exact = -1;

/* SDPA_DDK_EXACT=1: every product and sum as QD's operators give them (gemm then equals Rgemm bit for bit; slower).
   Default: running sums kept as an unnormalised pair (high word by an exact two_sum, the errors and the products' low
   parts collected in the low word) and normalised once at the end: 10 additions a term in place of 16, the same
   error bound (a few units of 2^-104 of the sum of the terms' magnitudes). */
static bool exact_mode() {
    if (g_exact < 0) {
        const char *e = getenv("SDPA_DDK_EXACT");
        g_exact = (e != NULL && e[0] == '1') ? 1 : 0;
    }
    return g_exact == 1;
}

bool enabled() {
    if (g_enabled < 0) {
        int on = 1;
        const char *e = getenv("SDPA_DDK");
        if (e != NULL && e[0] == '0') {
            on = 0;
        }
#if DDK_X86
        if (on && !(__builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma"))) {
            on = 0;
        }
#else
        on = 0;
#endif
        g_enabled = on;
    }
    return g_enabled == 1;
}

/* 2026-12-02: the vector dot product sums in another order than Rdot (eight lanes), which moved the path of a few
   SDPLIB problems (qap9: 22 iterations against the fork's 19) for a saving of about 1 % even at SU(3) L12; it is
   used only on request, SDPA_DDK_DOT=1. */
bool dot_enabled() {
    static int on = -1;
    if (on < 0) {
        const char *e = getenv("SDPA_DDK_DOT");
        on = (e != NULL && e[0] == '1' && enabled()) ? 1 : 0;
    }
    return on == 1;
}

void acc_zero(PairAcc *acc, size_t count) { memset((void *)acc, 0, sizeof(PairAcc) * count); }

dd_real acc_value(const PairAcc &acc) {
    /* the lanes may be unnormalised pairs (the fast form): each as the exact sum of its two words first */
    dd_real s = dd_real::add(acc.h[0], acc.l[0]);
    s += dd_real::add(acc.h[1], acc.l[1]);
    s += dd_real::add(acc.h[2], acc.l[2]);
    s += dd_real::add(acc.h[3], acc.l[3]);
    s += acc.tail;
    return s;
}

void symmetrize_upper(int n, dd_real *G) {
    for (int b = 1; b < n; b++) {
        dd_real *col = G + (size_t)n * b;
        const dd_real *row = G + b; /* G[b + n a], a = 0 .. b-1: stride n */
        for (int a = 0; a < b; a++) {
            col[a] += row[(size_t)n * a];
        }
    }
}

#if DDK_X86
#define DDK_TGT __attribute__((target("avx2,fma")))
#define DDK_INL __attribute__((target("avx2,fma"), always_inline)) inline

typedef __m256d v4;

/* QD's two_sum, quick_two_sum, and its sloppy multiplication and addition (dd_inline.h), on four numbers */
static DDK_INL v4 two_sum(v4 a, v4 b, v4 &e) {
    const v4 s = _mm256_add_pd(a, b);
    const v4 bb = _mm256_sub_pd(s, a);
    e = _mm256_add_pd(_mm256_sub_pd(a, _mm256_sub_pd(s, bb)), _mm256_sub_pd(b, bb));
    return s;
}

static DDK_INL v4 quick_two_sum(v4 a, v4 b, v4 &e) {
    const v4 s = _mm256_add_pd(a, b);
    e = _mm256_sub_pd(b, _mm256_sub_pd(s, a));
    return s;
}

static DDK_INL void dd_mul(v4 ah, v4 al, v4 bh, v4 bl, v4 &ph, v4 &pl) {
    const v4 p = _mm256_mul_pd(ah, bh);
    v4 e = _mm256_fmsub_pd(ah, bh, p); /* the product's exact error: what QD's two_prod returns */
    e = _mm256_add_pd(e, _mm256_add_pd(_mm256_mul_pd(ah, bl), _mm256_mul_pd(al, bh)));
    ph = quick_two_sum(p, e, pl);
}

/* a += b as QD's operator+= does it: the two low words are added to the error one after the other (its binary
   operator+ adds their sum instead; the two round differently, and Rgemm and Rdot use +=) */
static DDK_INL void dd_add(v4 ah, v4 al, v4 bh, v4 bl, v4 &sh, v4 &sl) {
    v4 e;
    const v4 s = two_sum(ah, bh, e);
    e = _mm256_add_pd(e, al);
    e = _mm256_add_pd(e, bl);
    sh = quick_two_sum(s, e, sl);
}

/* four dd_real (hi, lo pairs) as a vector of the highs and one of the lows; the lanes are (0, 2, 1, 3) of the
   array, the same for every operand */
static DDK_INL void load4(const dd_real *p, v4 &h, v4 &l) {
    const v4 v0 = _mm256_loadu_pd((const double *)p);
    const v4 v1 = _mm256_loadu_pd((const double *)(p + 2));
    h = _mm256_unpacklo_pd(v0, v1);
    l = _mm256_unpackhi_pd(v0, v1);
}

static DDK_INL void store4(dd_real *p, v4 h, v4 l) {
    _mm256_storeu_pd((double *)p, _mm256_unpacklo_pd(h, l));
    _mm256_storeu_pd((double *)(p + 2), _mm256_unpackhi_pd(h, l));
}

static DDK_TGT void axpy_avx2(size_t len, const dd_real &alpha, const dd_real *x, dd_real *y) {
    const v4 ah = _mm256_set1_pd(alpha.x[0]), al = _mm256_set1_pd(alpha.x[1]);
    size_t i = 0;
    for (; i + 4 <= len; i += 4) {
        v4 xh, xl, yh, yl, ph, pl, sh, sl;
        load4(x + i, xh, xl);
        load4(y + i, yh, yl);
        dd_mul(ah, al, xh, xl, ph, pl);
        dd_add(yh, yl, ph, pl, sh, sl);
        store4(y + i, sh, sl);
    }
    for (; i < len; i++) {
        y[i] += alpha * x[i];
    }
}

static DDK_TGT void dot_cols_avx2(int len, const dd_real *a, const dd_real *const *g, PairAcc *const *acc, int nq) {
    int q = 0;
    for (; q + 4 <= nq; q += 4) {
        const dd_real *g0 = g[q], *g1 = g[q + 1], *g2 = g[q + 2], *g3 = g[q + 3];
        v4 h0 = _mm256_loadu_pd(acc[q]->h), l0 = _mm256_loadu_pd(acc[q]->l);
        v4 h1 = _mm256_loadu_pd(acc[q + 1]->h), l1 = _mm256_loadu_pd(acc[q + 1]->l);
        v4 h2 = _mm256_loadu_pd(acc[q + 2]->h), l2 = _mm256_loadu_pd(acc[q + 2]->l);
        v4 h3 = _mm256_loadu_pd(acc[q + 3]->h), l3 = _mm256_loadu_pd(acc[q + 3]->l);
        int i = 0;
        for (; i + 4 <= len; i += 4) {
            v4 ah, al, gh, gl, ph, pl;
            load4(a + i, ah, al);
            load4(g0 + i, gh, gl);
            dd_mul(ah, al, gh, gl, ph, pl);
            dd_add(h0, l0, ph, pl, h0, l0);
            load4(g1 + i, gh, gl);
            dd_mul(ah, al, gh, gl, ph, pl);
            dd_add(h1, l1, ph, pl, h1, l1);
            load4(g2 + i, gh, gl);
            dd_mul(ah, al, gh, gl, ph, pl);
            dd_add(h2, l2, ph, pl, h2, l2);
            load4(g3 + i, gh, gl);
            dd_mul(ah, al, gh, gl, ph, pl);
            dd_add(h3, l3, ph, pl, h3, l3);
        }
        _mm256_storeu_pd(acc[q]->h, h0), _mm256_storeu_pd(acc[q]->l, l0);
        _mm256_storeu_pd(acc[q + 1]->h, h1), _mm256_storeu_pd(acc[q + 1]->l, l1);
        _mm256_storeu_pd(acc[q + 2]->h, h2), _mm256_storeu_pd(acc[q + 2]->l, l2);
        _mm256_storeu_pd(acc[q + 3]->h, h3), _mm256_storeu_pd(acc[q + 3]->l, l3);
        for (; i < len; i++) {
            acc[q]->tail += a[i] * g0[i];
            acc[q + 1]->tail += a[i] * g1[i];
            acc[q + 2]->tail += a[i] * g2[i];
            acc[q + 3]->tail += a[i] * g3[i];
        }
    }
    for (; q < nq; q++) {
        const dd_real *g0 = g[q];
        v4 h0 = _mm256_loadu_pd(acc[q]->h), l0 = _mm256_loadu_pd(acc[q]->l);
        int i = 0;
        for (; i + 4 <= len; i += 4) {
            v4 ah, al, gh, gl, ph, pl;
            load4(a + i, ah, al);
            load4(g0 + i, gh, gl);
            dd_mul(ah, al, gh, gl, ph, pl);
            dd_add(h0, l0, ph, pl, h0, l0);
        }
        _mm256_storeu_pd(acc[q]->h, h0), _mm256_storeu_pd(acc[q]->l, l0);
        for (; i < len; i++) {
            acc[q]->tail += a[i] * g0[i];
        }
    }
}

static DDK_TGT dd_real dot_avx2(size_t len, const dd_real *x, const dd_real *y) {
    v4 h0 = _mm256_setzero_pd(), l0 = h0, h1 = h0, l1 = h0;
    size_t i = 0;
    for (; i + 8 <= len; i += 8) {
        v4 xh, xl, yh, yl, ph, pl;
        load4(x + i, xh, xl);
        load4(y + i, yh, yl);
        dd_mul(xh, xl, yh, yl, ph, pl);
        dd_add(h0, l0, ph, pl, h0, l0);
        load4(x + i + 4, xh, xl);
        load4(y + i + 4, yh, yl);
        dd_mul(xh, xl, yh, yl, ph, pl);
        dd_add(h1, l1, ph, pl, h1, l1);
    }
    if (i + 4 <= len) {
        v4 xh, xl, yh, yl, ph, pl;
        load4(x + i, xh, xl);
        load4(y + i, yh, yl);
        dd_mul(xh, xl, yh, yl, ph, pl);
        dd_add(h0, l0, ph, pl, h0, l0);
        i += 4;
    }
    dd_add(h0, l0, h1, l1, h0, l0);
    PairAcc acc;
    _mm256_storeu_pd(acc.h, h0), _mm256_storeu_pd(acc.l, l0);
    acc.tail = 0.0;
    for (; i < len; i++) {
        acc.tail += x[i] * y[i];
    }
    return acc_value(acc);
}

/* ---- the fast forms (see exact_mode) */
static DDK_INL v4 tailmask(int r, int second) {
    /* the first (second = 0) or second pair of dd_real of a group of four, when only r = 1 .. 3 of them exist */
    const int have = second ? (r > 2 ? r - 2 : 0) : (r > 2 ? 2 : r); /* dd_real present in this pair: 0, 1 or 2 */
    const long long m0 = have >= 1 ? -1LL : 0, m1 = have >= 2 ? -1LL : 0;
    return _mm256_castsi256_pd(_mm256_set_epi64x(m1, m1, m0, m0));
}

static DDK_INL void load4m(const dd_real *p, int r, v4 &h, v4 &l) {
    const v4 v0 = _mm256_maskload_pd((const double *)p, _mm256_castpd_si256(tailmask(r, 0)));
    const v4 v1 = r > 2 ? _mm256_maskload_pd((const double *)(p + 2), _mm256_castpd_si256(tailmask(r, 1))) : _mm256_setzero_pd();
    h = _mm256_unpacklo_pd(v0, v1);
    l = _mm256_unpackhi_pd(v0, v1);
}

/* (h, l) += a * b with (h, l) an unnormalised pair: h by an exact two_sum with the product's high word, l collects
   that sum's error, the product's error and its cross terms */
static DDK_INL void acc_muladd(v4 &h, v4 &l, v4 ah, v4 al, v4 bh, v4 bl) {
    const v4 p = _mm256_mul_pd(ah, bh);
    const v4 e = _mm256_fmsub_pd(ah, bh, p);
    const v4 c = _mm256_add_pd(_mm256_mul_pd(ah, bl), _mm256_mul_pd(al, bh));
    v4 es;
    h = two_sum(h, p, es);
    l = _mm256_add_pd(l, _mm256_add_pd(es, _mm256_add_pd(e, c)));
}

static DDK_TGT void dot_cols_fast(int len, const dd_real *a, const dd_real *const *g, PairAcc *const *acc, int nq) {
    const int nv = len & ~3, r = len & 3;
    int q = 0;
    for (; q + 4 <= nq; q += 4) {
        const dd_real *g0 = g[q], *g1 = g[q + 1], *g2 = g[q + 2], *g3 = g[q + 3];
        v4 h0 = _mm256_loadu_pd(acc[q]->h), l0 = _mm256_loadu_pd(acc[q]->l);
        v4 h1 = _mm256_loadu_pd(acc[q + 1]->h), l1 = _mm256_loadu_pd(acc[q + 1]->l);
        v4 h2 = _mm256_loadu_pd(acc[q + 2]->h), l2 = _mm256_loadu_pd(acc[q + 2]->l);
        v4 h3 = _mm256_loadu_pd(acc[q + 3]->h), l3 = _mm256_loadu_pd(acc[q + 3]->l);
        v4 ah, al, gh, gl;
        for (int i = 0; i < nv; i += 4) {
            load4(a + i, ah, al);
            load4(g0 + i, gh, gl);
            acc_muladd(h0, l0, ah, al, gh, gl);
            load4(g1 + i, gh, gl);
            acc_muladd(h1, l1, ah, al, gh, gl);
            load4(g2 + i, gh, gl);
            acc_muladd(h2, l2, ah, al, gh, gl);
            load4(g3 + i, gh, gl);
            acc_muladd(h3, l3, ah, al, gh, gl);
        }
        if (r) {
            load4m(a + nv, r, ah, al);
            load4m(g0 + nv, r, gh, gl);
            acc_muladd(h0, l0, ah, al, gh, gl);
            load4m(g1 + nv, r, gh, gl);
            acc_muladd(h1, l1, ah, al, gh, gl);
            load4m(g2 + nv, r, gh, gl);
            acc_muladd(h2, l2, ah, al, gh, gl);
            load4m(g3 + nv, r, gh, gl);
            acc_muladd(h3, l3, ah, al, gh, gl);
        }
        _mm256_storeu_pd(acc[q]->h, h0), _mm256_storeu_pd(acc[q]->l, l0);
        _mm256_storeu_pd(acc[q + 1]->h, h1), _mm256_storeu_pd(acc[q + 1]->l, l1);
        _mm256_storeu_pd(acc[q + 2]->h, h2), _mm256_storeu_pd(acc[q + 2]->l, l2);
        _mm256_storeu_pd(acc[q + 3]->h, h3), _mm256_storeu_pd(acc[q + 3]->l, l3);
    }
    for (; q < nq; q++) {
        const dd_real *g0 = g[q];
        v4 h0 = _mm256_loadu_pd(acc[q]->h), l0 = _mm256_loadu_pd(acc[q]->l);
        v4 ah, al, gh, gl;
        for (int i = 0; i < nv; i += 4) {
            load4(a + i, ah, al);
            load4(g0 + i, gh, gl);
            acc_muladd(h0, l0, ah, al, gh, gl);
        }
        if (r) {
            load4m(a + nv, r, ah, al);
            load4m(g0 + nv, r, gh, gl);
            acc_muladd(h0, l0, ah, al, gh, gl);
        }
        _mm256_storeu_pd(acc[q]->h, h0), _mm256_storeu_pd(acc[q]->l, l0);
    }
}

/* y (unnormalised pairs) += t1 * x1 + t2 * x2, the term of x1 first; nt = 1: only t1 * x1 */
static DDK_TGT void axpy2_fast(int len, int nt, const dd_real &t1, const dd_real *x1, const dd_real &t2, const dd_real *x2, dd_real *y) {
    const v4 t1h = _mm256_set1_pd(t1.x[0]), t1l = _mm256_set1_pd(t1.x[1]);
    const v4 t2h = _mm256_set1_pd(t2.x[0]), t2l = _mm256_set1_pd(t2.x[1]);
    const int nv = len & ~3, r = len & 3;
    v4 xh, xl, yh, yl;
    for (int i = 0; i < nv; i += 4) {
        load4(y + i, yh, yl);
        load4(x1 + i, xh, xl);
        acc_muladd(yh, yl, t1h, t1l, xh, xl);
        if (nt > 1) {
            load4(x2 + i, xh, xl);
            acc_muladd(yh, yl, t2h, t2l, xh, xl);
        }
        store4(y + i, yh, yl);
    }
    if (r) {
        dd_real tmp[4];
        load4m(y + nv, r, yh, yl);
        load4m(x1 + nv, r, xh, xl);
        acc_muladd(yh, yl, t1h, t1l, xh, xl);
        if (nt > 1) {
            load4m(x2 + nv, r, xh, xl);
            acc_muladd(yh, yl, t2h, t2l, xh, xl);
        }
        store4(tmp, yh, yl);
        for (int i = 0; i < r; i++) {
            y[nv + i] = tmp[i];
        }
    }
}

static DDK_TGT void normalize_fast(size_t len, dd_real *y) {
    size_t i = 0;
    for (; i + 4 <= len; i += 4) {
        v4 h, l, e;
        load4(y + i, h, l);
        h = two_sum(h, l, e);
        store4(y + i, h, e);
    }
    for (; i < len; i++) {
        double e;
        const double s = qd::two_sum(y[i].x[0], y[i].x[1], e);
        y[i].x[0] = s, y[i].x[1] = e;
    }
}

static DDK_TGT void gemm_fast(int n, const dd_real *A, const dd_real *B, dd_real *C) {
    const size_t nn = (size_t)n * n;
    memset((void *)C, 0, sizeof(dd_real) * nn);
    const int JB = 4;
    for (int j0 = 0; j0 < n; j0 += JB) {
        const int j1 = (j0 + JB < n) ? j0 + JB : n;
        for (int j = j0; j < j1; j++) {
            dd_real *ccol = C + (size_t)n * j;
            const dd_real *bcol = B + (size_t)n * j;
            int lp = -1; /* a term waiting for a partner */
            for (int l = 0; l < n; l++) {
                if (bcol[l].x[0] == 0.0 && bcol[l].x[1] == 0.0) {
                    continue;
                }
                if (lp < 0) {
                    lp = l;
                } else {
                    axpy2_fast(n, 2, bcol[lp], A + (size_t)n * lp, bcol[l], A + (size_t)n * l, ccol);
                    lp = -1;
                }
            }
            if (lp >= 0) {
                axpy2_fast(n, 1, bcol[lp], A + (size_t)n * lp, bcol[lp], A + (size_t)n * lp, ccol);
            }
        }
    }
    normalize_fast(nn, C);
}
#endif /* DDK_X86 */

void axpy(size_t len, const dd_real &alpha, const dd_real *x, dd_real *y) {
#if DDK_X86
    if (enabled()) {
        axpy_avx2(len, alpha, x, y);
        return;
    }
#endif
    for (size_t i = 0; i < len; i++) {
        y[i] += alpha * x[i];
    }
}

void dot_cols(int len, const dd_real *a_col, const dd_real *const *g_cols, PairAcc *const *acc, int nq) {
#if DDK_X86
    if (enabled()) {
        if (exact_mode()) {
            dot_cols_avx2(len, a_col, g_cols, acc, nq);
        } else {
            dot_cols_fast(len, a_col, g_cols, acc, nq);
        }
        return;
    }
#endif
    for (int q = 0; q < nq; q++) {
        for (int i = 0; i < len; i++) {
            acc[q]->tail += a_col[i] * g_cols[q][i];
        }
    }
}

dd_real dot(size_t len, const dd_real *x, const dd_real *y) {
#if DDK_X86
    if (enabled()) {
        return dot_avx2(len, x, y);
    }
#endif
    dd_real s = 0.0;
    for (size_t i = 0; i < len; i++) {
        s += x[i] * y[i];
    }
    return s;
}

void gemm(int n, const dd_real *A, const dd_real *B, dd_real *C) {
#if DDK_X86
    if (enabled() && !exact_mode()) {
        gemm_fast(n, A, B, C);
        return;
    }
#endif
    const size_t nn = (size_t)n * n;
    memset((void *)C, 0, sizeof(dd_real) * nn);
    /* a few columns of C at a time, so that they stay in the cache while the columns of A pass; for every entry
       the terms still arrive in the order l = 0 .. n-1 */
    const int JB = 8;
    for (int j0 = 0; j0 < n; j0 += JB) {
        const int j1 = (j0 + JB < n) ? j0 + JB : n;
        for (int l = 0; l < n; l++) {
            const dd_real *acol = A + (size_t)n * l;
            for (int j = j0; j < j1; j++) {
                const dd_real &t = B[l + (size_t)n * j];
                if (t.x[0] == 0.0 && t.x[1] == 0.0) {
                    continue;
                }
                axpy((size_t)n, t, acol, C + (size_t)n * j);
            }
        }
    }
}

/* ------------------------------------------------------------------------------------------------------------------
   2026-12-02: the dense Cholesky factorisation, Rpotrf("Lower") of the bundled MPLAPACK, with its three panel kernels
   done several rows at a time in vector registers (AVX2 + FMA: 4 rows; aarch64 NEON: 2 rows a register, 4 a tile).

   Rpotrf's lower blocked path (nb = 64) is, for each block column j: Rsyrk_omp (the diagonal block minus the product of
   its rows), Rpotrf2 (that block's factor), Rgemm "N","T" (the rows below minus the product with the block's rows:
   ~80 % of the arithmetic for n >= 500) and Rtrsm_omp Right/Lower/Transpose (the rows below times the block's inverse
   transposed). In all three kernels every entry is a chain of QD operations that depends on that entry's row alone:
     gemm, syrk  C[i,j] += (alpha * B[j,l]) * A[i,l]                  for l = 0 .. k-1 with B[j,l] != 0, in turn
     trsm        b[i,k] = (1 / a[k,k]) * b[i,k];  b[i,j] = b[i,j] - a[j,k] * b[i,k]  (j > k, a[j,k] != 0)
   so rows can be computed side by side in vector lanes with the same operations in the same order (QD's two_prod as
   p = a b, e = fma(a, b, -p): the exact error, which is what its Dekker split computes on x86 and its fma on aarch64;
   its sloppy multiplication and addition, which this build uses; no other FMA: contraction is pinned off in this file).
   The factor is therefore the one Rpotrf gives, bit for bit, whatever the number of threads; the remainder rows that
   do not fill a tile go through the same QD operators as scalars. The scalars alpha * B[j,l] and 1 / a[k,k] are
   computed once by QD's operators and broadcast. SDPA_DDK=0 or SDPA_DDK_CHOL=0 keeps Rpotrf. */

#if DDK_X86
#pragma GCC push_options
#pragma GCC target("avx2,fma")
struct VP {
    typedef __m256d v;
    enum { L = 4, RV = 1, NC = 4 };
    static inline v add(v a, v b) { return _mm256_add_pd(a, b); }
    static inline v sub(v a, v b) { return _mm256_sub_pd(a, b); }
    static inline v mul(v a, v b) { return _mm256_mul_pd(a, b); }
    static inline v fms(v a, v b, v p) { return _mm256_fmsub_pd(a, b, p); } /* a b - p, rounded once */
    static inline v set1(double x) { return _mm256_set1_pd(x); }
    static inline v zero() { return _mm256_setzero_pd(); }
    /* four consecutive dd_real as (highs, lows); lanes (0, 2, 1, 3), the same for every operand */
    static inline void ld(const dd_real *p, v &h, v &l) {
        const v v0 = _mm256_loadu_pd((const double *)p);
        const v v1 = _mm256_loadu_pd((const double *)(p + 2));
        h = _mm256_unpacklo_pd(v0, v1);
        l = _mm256_unpackhi_pd(v0, v1);
    }
    static inline void st(dd_real *p, v h, v l) {
        _mm256_storeu_pd((double *)p, _mm256_unpacklo_pd(h, l));
        _mm256_storeu_pd((double *)(p + 2), _mm256_unpackhi_pd(h, l));
    }
    /* entry i of four arrays p[0 .. 3], in the lane order of ld (so st puts lane q at q) */
    static inline void gather(const dd_real *const *p, int i, v &h, v &l) {
        const v v01 = _mm256_insertf128_pd(_mm256_castpd128_pd256(_mm_loadu_pd((const double *)(p[0] + i))),
                                           _mm_loadu_pd((const double *)(p[1] + i)), 1);
        const v v23 = _mm256_insertf128_pd(_mm256_castpd128_pd256(_mm_loadu_pd((const double *)(p[2] + i))),
                                           _mm_loadu_pd((const double *)(p[3] + i)), 1);
        h = _mm256_unpacklo_pd(v01, v23);
        l = _mm256_unpackhi_pd(v01, v23);
    }
};
#define DDK_VEC 1
#elif DDK_ARM
struct VP {
    typedef float64x2_t v;
    enum { L = 2, RV = 2, NC = 4 };
    static inline v add(v a, v b) { return vaddq_f64(a, b); }
    static inline v sub(v a, v b) { return vsubq_f64(a, b); }
    static inline v mul(v a, v b) { return vmulq_f64(a, b); }
    static inline v fms(v a, v b, v p) { return vfmaq_f64(vnegq_f64(p), a, b); } /* a b - p, rounded once */
    static inline v set1(double x) { return vdupq_n_f64(x); }
    static inline v zero() { return vdupq_n_f64(0.0); }
    static inline void ld(const dd_real *p, v &h, v &l) {
        const float64x2x2_t t = vld2q_f64((const double *)p);
        h = t.val[0];
        l = t.val[1];
    }
    static inline void st(dd_real *p, v h, v l) {
        float64x2x2_t t;
        t.val[0] = h;
        t.val[1] = l;
        vst2q_f64((double *)p, t);
    }
    static inline void gather(const dd_real *const *p, int i, v &h, v &l) {
        const v a0 = vld1q_f64((const double *)(p[0] + i)), a1 = vld1q_f64((const double *)(p[1] + i));
        h = vzip1q_f64(a0, a1);
        l = vzip2q_f64(a0, a1);
    }
};
#define DDK_VEC 1
#else
#define DDK_VEC 0
#endif

#if DDK_VEC
typedef VP::v vv;
enum { TR = VP::L * VP::RV, NCOL = VP::NC };

/* QD's quick_two_sum, two_sum, two_diff, and its sloppy dd * dd, dd += dd and dd - dd (dd_inline.h), lane by lane */
static inline vv vq_two_sum(vv a, vv b, vv &e) {
    const vv s = VP::add(a, b);
    e = VP::sub(b, VP::sub(s, a));
    return s;
}
static inline void vmul(vv ah, vv al, vv bh, vv bl, vv &ph, vv &pl) {
    const vv p = VP::mul(ah, bh);
    vv e = VP::fms(ah, bh, p);
    e = VP::add(e, VP::add(VP::mul(ah, bl), VP::mul(al, bh)));
    ph = vq_two_sum(p, e, pl);
}
static inline void vaddto(vv &ch, vv &cl, vv ph, vv pl) {
    const vv s = VP::add(ch, ph);
    const vv bb = VP::sub(s, ch);
    vv e = VP::add(VP::sub(ch, VP::sub(s, bb)), VP::sub(ph, bb));
    e = VP::add(e, cl);
    e = VP::add(e, pl);
    ch = vq_two_sum(s, e, cl);
}
static inline void vsubfrom(vv &ch, vv &cl, vv ph, vv pl) {
    const vv s = VP::sub(ch, ph);
    const vv bb = VP::sub(s, ch);
    vv e = VP::sub(VP::sub(ch, VP::sub(s, bb)), VP::add(ph, bb));
    e = VP::add(e, cl);
    e = VP::sub(e, pl);
    ch = vq_two_sum(s, e, cl);
}

/* rows i0 .. i0 + TR - 1 of C (C points at row i0 of the group's first column), columns j0 .. j0 + nc - 1 of the
   group, l = 0 .. k-1: C[., jj] += T[l, jj] * A[., l] where bit jj of msk[l] is set (T packed NCOL a row) */
static void chol_gemm_tile(int k, const dd_real *A, int lda, const double *Th, const double *Tl, const unsigned char *msk,
                           dd_real *C, int ldc, int nc) {
    vv ch[VP::RV][NCOL], cl[VP::RV][NCOL];
    for (int jj = 0; jj < NCOL; jj++) {
        for (int r = 0; r < VP::RV; r++) {
            if (jj < nc) {
                VP::ld(C + (size_t)ldc * jj + VP::L * r, ch[r][jj], cl[r][jj]);
            } else {
                ch[r][jj] = cl[r][jj] = VP::zero();
            }
        }
    }
    for (int l = 0; l < k; l++) {
        const unsigned m = msk[l];
        if (m == 0) {
            continue;
        }
        vv ah[VP::RV], al[VP::RV];
        for (int r = 0; r < VP::RV; r++) {
            VP::ld(A + (size_t)lda * l + VP::L * r, ah[r], al[r]);
        }
        const double *th = Th + (size_t)NCOL * l, *tl = Tl + (size_t)NCOL * l;
        for (int jj = 0; jj < NCOL; jj++) {
            if (m & (1u << jj)) {
                const vv bh = VP::set1(th[jj]), bl = VP::set1(tl[jj]);
                for (int r = 0; r < VP::RV; r++) {
                    vv ph, pl;
                    vmul(bh, bl, ah[r], al[r], ph, pl);
                    vaddto(ch[r][jj], cl[r][jj], ph, pl);
                }
            }
        }
    }
    for (int jj = 0; jj < nc; jj++) {
        for (int r = 0; r < VP::RV; r++) {
            VP::st(C + (size_t)ldc * jj + VP::L * r, ch[r][jj], cl[r][jj]);
        }
    }
}

/* rows i0 .. i0 + TR - 1 of B (B points at row i0, column 0), all n <= 64 columns: Rtrsm Right/Lower/Transpose/
   Non-unit with alpha = 1, i.e. for k: b[., k] = rinv[k] * b[., k]; for j > k with a[j,k] != 0: b[., j] -= a[j,k] b[., k] */
static void chol_trsm_tile(int n, const dd_real *a, int lda, const double *rh, const double *rl, const unsigned char *anz,
                           dd_real *B, int ldb) {
    vv bh[64][VP::RV], bl[64][VP::RV];
    for (int j = 0; j < n; j++) {
        for (int r = 0; r < VP::RV; r++) {
            VP::ld(B + (size_t)ldb * j + VP::L * r, bh[j][r], bl[j][r]);
        }
    }
    for (int k = 0; k < n; k++) {
        const vv th = VP::set1(rh[k]), tl = VP::set1(rl[k]);
        for (int r = 0; r < VP::RV; r++) {
            vmul(th, tl, bh[k][r], bl[k][r], bh[k][r], bl[k][r]);
        }
        for (int j = k + 1; j < n; j++) {
            if (!anz[(size_t)n * k + j]) {
                continue;
            }
            const dd_real &t = a[j + (size_t)lda * k];
            const vv ah = VP::set1(t.x[0]), al = VP::set1(t.x[1]);
            for (int r = 0; r < VP::RV; r++) {
                vv ph, pl;
                vmul(ah, al, bh[k][r], bl[k][r], ph, pl);
                vsubfrom(bh[j][r], bl[j][r], ph, pl);
            }
        }
    }
    for (int j = 0; j < n; j++) {
        for (int r = 0; r < VP::RV; r++) {
            VP::st(B + (size_t)ldb * j + VP::L * r, bh[j][r], bl[j][r]);
        }
    }
}

/* out[q] = sum over i = 0 .. len-1 of x[q][i] * y[i] for the NG * L arrays x[q], one lane per q, each lane the chain
   of Rdot (temp = 0; temp += x[i] * y[i] in turn, QD's sloppy * and +=) */
template <int NG>
static void dotk_tile(int len, const dd_real *const *x, const dd_real *y, dd_real *out) {
    vv h[NG], l[NG];
    for (int g = 0; g < NG; g++) {
        h[g] = l[g] = VP::zero();
    }
    for (int i = 0; i < len; i++) {
        const vv yh = VP::set1(y[i].x[0]), yl = VP::set1(y[i].x[1]);
        for (int g = 0; g < NG; g++) {
            vv xh, xl, ph, pl;
            VP::gather(x + VP::L * g, i, xh, xl);
            vmul(xh, xl, yh, yl, ph, pl);
            vaddto(h[g], l[g], ph, pl);
        }
    }
    for (int g = 0; g < NG; g++) {
        VP::st(out + VP::L * g, h[g], l[g]);
    }
}

static void dotk_vec(int len, const dd_real *const *x, const dd_real *y, dd_real *out, int nq) {
    const dd_real *p[DOTK];
    dd_real r[DOTK];
    for (int q = 0; q < DOTK; q++) {
        p[q] = q < nq ? x[q] : x[0]; /* the lanes past nq repeat x[0]; their sums are dropped */
    }
    switch ((nq + VP::L - 1) / VP::L) {
    case 1: dotk_tile<1>(len, p, y, r); break;
    case 2: dotk_tile<2>(len, p, y, r); break;
    case 3: dotk_tile<3>(len, p, y, r); break;
    case 4: dotk_tile<4>(len, p, y, r); break;
#if DDK_ARM
    case 5: dotk_tile<5>(len, p, y, r); break;
    case 6: dotk_tile<6>(len, p, y, r); break;
    case 7: dotk_tile<7>(len, p, y, r); break;
    case 8: dotk_tile<8>(len, p, y, r); break;
#endif
    default: break;
    }
    for (int q = 0; q < nq; q++) {
        out[q] = r[q];
    }
}
#endif /* DDK_VEC */
#if DDK_X86
#pragma GCC pop_options
#endif

/* 2026-12-02: the inner products of the dense Schur-complement loop, A_j . G for up to DOTK constraints j at once (see
   sdpa_ddkern.h): Rdot's result, so on unless SDPA_DDK=0, SDPA_DDK_DOTK=0, or the other order is asked for
   (SDPA_DDK_DOT=1, which keeps the eight-lane ddk::dot in every inner product). */
bool dotk_enabled() {
#if DDK_VEC
    static int on = -1;
    if (on < 0) {
        const char *e = getenv("SDPA_DDK");
        const char *c = getenv("SDPA_DDK_DOTK");
        on = !((e != NULL && e[0] == '0') || (c != NULL && c[0] == '0'));
#if DDK_X86
        if (on && !(__builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma"))) {
            on = 0;
        }
#endif
        if (on && dot_enabled()) {
            on = 0;
        }
    }
    return on == 1;
#else
    return false;
#endif
}

void dotk(int len, const dd_real *const *x, const dd_real *y, dd_real *out, int nq) {
    if (nq <= 0) {
        return;
    }
#if DDK_VEC
    if (nq <= DOTK) {
        dotk_vec(len, x, y, out, nq);
        return;
    }
#endif
    for (int q = 0; q < nq; q++) {
        dd_real t = 0.0;
        for (int i = 0; i < len; i++) {
            t += x[q][i] * y[i];
        }
        out[q] = t;
    }
}

bool potrf_enabled() {
#if DDK_VEC
    static int on = -1;
    if (on < 0) {
        const char *e = getenv("SDPA_DDK");
        const char *c = getenv("SDPA_DDK_CHOL");
        on = !((e != NULL && e[0] == '0') || (c != NULL && c[0] == '0'));
#if DDK_X86
        if (on && !(__builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma"))) {
            on = 0;
        }
#endif
    }
    return on == 1;
#else
    return false;
#endif
}

#if DDK_VEC
/* the team for `work` dd multiply-adds in `tasks` tasks: threads from `parmin` multiply-adds, one per CHOL_GRAIN
   (25000, about 6.5 us of these kernels' arithmetic on one core of the i9-13900K: they take about 0.26 ns a
   multiply-add, ten times less than the scalar QD the fork's gate, MPLAPACK_OMP_MIN_GEMM_WORK = 20000, was set for).
   parmin depends on the use (potrf_lower): the Schur complement keeps the fork's 20000; the factors of X and Z take
   400000, about 0.1 ms on one core, since a factor spread over many cores was slower to use afterwards (arch0, n = 161;
   mcp100, n = 100: the X and Z updates 10-25 % slower at 16-24 threads than with Rpotrf). */
static int chol_team(double work, int tasks, double parmin) {
#ifdef _OPENMP
    const int mx = omp_get_max_threads();
    const int cap = mx < tasks ? mx : tasks; /* never more threads than allowed, nor than tasks */
    if (cap < 2 || work < parmin || omp_in_parallel()) {
        return 1;
    }
    const double t = work / 25000.0;
    return t >= (double)cap ? cap : (t < 2.0 ? 2 : (int)t);
#else
    (void)work;
    (void)tasks;
    (void)parmin;
    return 1;
#endif
}

/* alpha * B[j, l] for the columns of each group of NCOL, packed for chol_gemm_tile, and their nonzero masks */
struct CholPack {
    int n, k, ng;
    std::vector<double> th, tl;
    std::vector<unsigned char> msk;
    CholPack(int n_, int k_) : n(n_), k(k_), ng((n_ + NCOL - 1) / NCOL), th((size_t)ng * k_ * NCOL), tl((size_t)ng * k_ * NCOL), msk((size_t)ng * k_) {}
    void fill(int g, const dd_real *B, int ldb, const dd_real &alpha) {
        const int j0 = g * NCOL;
        for (int l = 0; l < k; l++) {
            unsigned m = 0;
            double *h = &th[((size_t)g * k + l) * NCOL], *lo = &tl[((size_t)g * k + l) * NCOL];
            for (int jj = 0; jj < NCOL; jj++) {
                h[jj] = lo[jj] = 0.0;
                if (j0 + jj < n) {
                    const dd_real &b = B[(j0 + jj) + (size_t)ldb * l];
                    if (b != 0.0) {
                        const dd_real t = alpha * b;
                        h[jj] = t.x[0];
                        lo[jj] = t.x[1];
                        m |= 1u << jj;
                    }
                }
            }
            msk[(size_t)g * k + l] = (unsigned char)m;
        }
    }
};

/* C (m x n) += alpha * A (m x k) * B (n x k)^T, as Rgemm "N","T" with beta = 1 */
static void chol_gemm(int m, int n, int k, const dd_real *A, int lda, const dd_real *B, int ldb, dd_real *C, int ldc, const dd_real &alpha,
                      double parmin) {
    if (m <= 0 || n <= 0 || k <= 0 || alpha == 0.0) {
        return;
    }
    CholPack P(n, k);
    const int RT = 4 * TR; /* rows a task */
    const int ntask = (m + RT - 1) / RT;
    const int mfull = (m / TR) * TR;
    const int team = chol_team((double)m * n * k, ntask, parmin);
#pragma omp parallel num_threads(team) if (team > 1)
    {
#pragma omp for schedule(static)
        for (int g = 0; g < P.ng; g++) {
            P.fill(g, B, ldb, alpha);
        }
#pragma omp for schedule(dynamic, 1)
        for (int t = 0; t < ntask; t++) {
            const int r0 = t * RT, r1 = (r0 + RT < m) ? r0 + RT : m;
            const int f1 = (r1 < mfull) ? r1 : mfull;
            for (int g = 0; g < P.ng; g++) {
                const int j0 = g * NCOL, nc = (n - j0 < NCOL) ? n - j0 : NCOL;
                const size_t off = (size_t)g * k;
                for (int i = r0; i + TR <= f1; i += TR) {
                    chol_gemm_tile(k, A + i, lda, &P.th[off * NCOL], &P.tl[off * NCOL], &P.msk[off], C + i + (size_t)ldc * j0, ldc, nc);
                }
                for (int jj = 0; jj < nc; jj++) { /* the rows past the last full tile: QD's operators */
                    const int j = j0 + jj;
                    for (int i = (f1 > r0 ? f1 : r0); i < r1; i++) {
                        dd_real &c = C[i + (size_t)ldc * j];
                        for (int l = 0; l < k; l++) {
                            if (B[j + (size_t)ldb * l] != 0.0) {
                                const dd_real temp = alpha * B[j + (size_t)ldb * l];
                                c += temp * A[i + (size_t)lda * l];
                            }
                        }
                    }
                }
            }
        }
    }
}

/* lower triangle of C (n x n) += alpha * A (n x k) * A^T, as Rsyrk "Lower","No transpose" with beta = 1 */
static void chol_syrk(int n, int k, const dd_real *A, int lda, dd_real *C, int ldc, const dd_real &alpha, double parmin) {
    if (n <= 0 || k <= 0 || alpha == 0.0) {
        return;
    }
    CholPack P(n, k);
    const int team = chol_team((double)n * n * k * 0.5, P.ng, parmin);
#pragma omp parallel num_threads(team) if (team > 1)
    {
#pragma omp for schedule(static)
        for (int g = 0; g < P.ng; g++) {
            P.fill(g, A, lda, alpha);
        }
#pragma omp for schedule(dynamic, 1)
        for (int g = 0; g < P.ng; g++) {
            const int j0 = g * NCOL, nc = (n - j0 < NCOL) ? n - j0 : NCOL;
            const size_t off = (size_t)g * k;
            /* the triangle of the group's own rows, and the rows below that do not fill a tile: QD's operators */
            const int rb = j0 + NCOL; /* first row below the group's triangle */
            const int nfull = (rb < n) ? ((n - rb) / TR) * TR : 0;
            for (int jj = 0; jj < nc; jj++) {
                const int j = j0 + jj;
                for (int i = j; i < n; i++) {
                    if (i >= rb && i < rb + nfull) {
                        continue;
                    }
                    dd_real &c = C[i + (size_t)ldc * j];
                    for (int l = 0; l < k; l++) {
                        if (A[j + (size_t)lda * l] != 0.0) {
                            const dd_real temp = alpha * A[j + (size_t)lda * l];
                            c += temp * A[i + (size_t)lda * l];
                        }
                    }
                }
            }
            for (int i = rb; i < rb + nfull; i += TR) {
                chol_gemm_tile(k, A + i, lda, &P.th[off * NCOL], &P.tl[off * NCOL], &P.msk[off], C + i + (size_t)ldc * j0, ldc, nc);
            }
        }
    }
}

/* B (m x n) := B * inv(a)^T, a lower triangular n x n with a nonzero diagonal: Rtrsm "Right","Lower","Transpose",
   "Non-unit" with alpha = 1 */
static void chol_trsm(int m, int n, const dd_real *a, int lda, dd_real *b, int ldb, double parmin) {
    if (m <= 0 || n <= 0) {
        return;
    }
    const dd_real one = 1.0;
    std::vector<double> rh(n), rl(n);
    std::vector<unsigned char> anz((size_t)n * n, 0);
    std::vector<dd_real> rinv(n);
    for (int k = 0; k < n; k++) {
        rinv[k] = one / a[k + (size_t)lda * k];
        rh[k] = rinv[k].x[0];
        rl[k] = rinv[k].x[1];
        for (int j = k + 1; j < n; j++) {
            anz[(size_t)n * k + j] = (a[j + (size_t)lda * k] != 0.0) ? 1 : 0;
        }
    }
    const int mfull = (m / TR) * TR;
    const int ntile = mfull / TR;
    const int team = chol_team((double)m * n * n * 0.5, ntile + (mfull < m ? 1 : 0), parmin);
#pragma omp parallel for schedule(dynamic, 1) num_threads(team) if (team > 1)
    for (int t = 0; t <= ntile; t++) {
        if (t < ntile) {
            chol_trsm_tile(n, a, lda, rh.data(), rl.data(), anz.data(), b + (size_t)t * TR, ldb);
            continue;
        }
        for (int i = mfull; i < m; i++) { /* the rows past the last full tile: QD's operators, Rtrsm's loop */
            for (int k = 0; k < n; k++) {
                b[i + (size_t)ldb * k] = rinv[k] * b[i + (size_t)ldb * k];
                for (int j = k + 1; j < n; j++) {
                    if (anz[(size_t)n * k + j]) {
                        const dd_real temp = a[j + (size_t)lda * k];
                        b[i + (size_t)ldb * j] = b[i + (size_t)ldb * j] - temp * b[i + (size_t)ldb * k];
                    }
                }
            }
        }
    }
}
#endif /* DDK_VEC */

#if DDK_VEC
/* Rpotrf2("Lower", n, a, lda, info): the same recursion (n1 = n / 2: factor A11; A21 := A21 inv(A11)^T by Rtrsm
   Right/Lower/Transpose/Non-unit with alpha = one; A22 -= A21 A21^T by Rsyrk Lower/No transpose with alpha = -one,
   beta = one; factor A22) with those two products by the vector kernels, whose entries follow the reference Rtrsm and
   Rsyrk loops that Rpotrf2 calls, and the subtrees of at most 16 rows handed to Rpotrf2 itself (the same splits below
   them): Rpotrf2's factor and info, bit for bit (2026-12-02; the diagonal blocks were most of a factor of order 100-250
   on one core). */
static void potrf2_vec(int n, dd_real *a, int lda, mplapackint &info, double parmin) {
    info = 0;
    if (n <= 16) {
        Rpotrf2("Lower", n, a, lda, info);
        return;
    }
    const int n1 = n / 2, n2 = n - n1;
    potrf2_vec(n1, a, lda, info, parmin);
    if (info != 0) {
        return;
    }
    const dd_real one = 1.0;
    const dd_real mone = -one;
    chol_trsm(n2, n1, a, lda, a + n1, lda, parmin);
    chol_syrk(n2, n1, a + n1, lda, a + n1 + (size_t)lda * n1, lda, mone, parmin);
    mplapackint iinfo = 0;
    potrf2_vec(n2, a + n1 + (size_t)lda * n1, lda, iinfo, parmin);
    if (iinfo != 0) {
        info = iinfo + n1;
    }
}
#endif

void potrf_lower(int n, dd_real *a, int lda, mplapackint &info, bool schur) {
    info = 0;
#if DDK_VEC
    if (n <= 0) {
        return;
    }
    static const double pmin_schur = [] {
        const char *e = getenv("SDPA_DDK_CHOL_PARMIN_SCHUR");
        return (e != NULL && atof(e) > 0.0) ? atof(e) : 20000.0;
    }();
    static const double pmin_xz = [] {
        const char *e = getenv("SDPA_DDK_CHOL_PARMIN");
        return (e != NULL && atof(e) > 0.0) ? atof(e) : 400000.0;
    }();
    double parmin = schur ? pmin_schur : pmin_xz;
#if DDK_ARM && defined(_OPENMP)
    /* aarch64 (2026-12-02, 8 threads): NEON's two lanes, and QD forming two_prod with one fma here, leave
       these kernels only 1.1-1.8x ahead of Rpotrf on one core, less than the fork's threads give a small factor
       (n 161-250: 0.4-0.8x of Rpotrf's time-saving; arch0, gpp124-1, mcp100 X and Z updates 10-45 % slower; control5's
       Schur complement, m 351, 0.71x). With threads: Rpotrf (the same bits) below 400 rows
       (SDPA_DDK_CHOL_NEON_MIN), and above it the Schur complement's gate for the factors of X and Z too (the threaded
       factor did not slow their updates here). One thread: the kernels at every size (1.0-1.8x). */
    static const int nmin_arm = [] {
        const char *e = getenv("SDPA_DDK_CHOL_NEON_MIN");
        return (e != NULL && atoi(e) >= 0) ? atoi(e) : 400;
    }();
    if (omp_get_max_threads() > 1 && !omp_in_parallel()) {
        if (n < nmin_arm) {
            Rpotrf("Lower", n, a, lda, info);
            return;
        }
        parmin = pmin_schur;
    }
#endif
    const mplapackint nb = iMlaenv_dd(1, "Rpotrf", "L", n, -1, -1, -1);
    if (nb > 64) {
        Rpotrf("Lower", n, a, lda, info);
        return;
    }
    if (nb <= 1 || nb >= n) { /* Rpotrf's unblocked path: Rpotrf2 on the whole matrix */
        potrf2_vec(n, a, lda, info, parmin);
        return;
    }
    const dd_real one = 1.0;
    const dd_real mone = -one; /* Rpotrf passes -one */
    for (mplapackint j = 1; j <= n; j = j + nb) {
        const mplapackint jb = std::min(nb, (mplapackint)n - j + 1);
        chol_syrk((int)jb, (int)(j - 1), &a[(j - 1)], lda, &a[(j - 1) + (j - 1) * lda], lda, mone, parmin);
        potrf2_vec((int)jb, &a[(j - 1) + (j - 1) * lda], lda, info, parmin);
        if (info != 0) {
            info += j - 1;
            return;
        }
        if (j + jb <= n) {
            chol_gemm((int)(n - j - jb + 1), (int)jb, (int)(j - 1), &a[((j + jb) - 1)], lda, &a[(j - 1)], lda, &a[((j + jb) - 1) + (j - 1) * lda], lda, mone, parmin);
            chol_trsm((int)(n - j - jb + 1), (int)jb, &a[(j - 1) + (j - 1) * lda], lda, &a[((j + jb) - 1) + (j - 1) * lda], lda, parmin);
        }
    }
#else
    Rpotrf("Lower", n, a, lda, info);
#endif
}

} // namespace ddk
} // namespace sdpa

#pragma GCC pop_options /* fp-contract=off */
