/* khp5.c (2026-12-02) = khp3.c + lu_compact in bands of rows with malloc_trim after each: the freed limbs'
   pages go back as the bands are done (khp3 freed them all into the allocator's lists while the row blocks were
   allocated beside them: the reducer's peak at SU(4) L10's 6,989 x 6,989 probes rose from 10.4 to 12.3 GB).
   ---- khp3.c (2026-12-02): the SU(3) runs' elim/khp.c with its dot products on contiguous memory. An arb entry of more
   than two limbs keeps its limbs behind a pointer, allocated wherever the heap had room: every term of every dot
   product was a cache miss (measured SU(4) L10, 64 threads: LU 130 ns a term, the refinement's triangular solves
   190 ns). Here (1) the LU's trailing update runs in tiles of 24 x 24 on read-only copies of the panel's L and U
   parts whose entries AND limbs are contiguous (khp2.c: the tiles, with U's entries only); (2) after the LU each
   row's limbs are moved into one block per row (lu_compact; the LU is only read from then on), for the refinement's
   solves. The numbers are the same bit for bit (the same dot products in the same order).
   KHP_LU=strided: the trailing update as the SU(3) runs'; KHP_COMPACT=0: no compaction.
   Build: gcc -O2 -fopenmp -fPIC -shared khp5.c -lflint -lmpfr -lgmp -lm -o libkhp5.so
   ---- the SU(3) runs' header:
   libkhp (2026-11-29): kfr2.py's probes on large supports (v19).
   At SU(3) L12 the probe at 2g >= 12 has a 49-dim subspace V on 15,643 keys: beyond --exact-support (the exact basis
   there would have ~5e5-bit entries, 15,594 x 49 of them), and the float64 basis kfr.py falls back to has no singular
   gap (9.65e-15 on both sides of the null space): its "none" decides nothing. This library gives the probe
     (1) the rank profile of the exact system modulo a prime p (pivot columns, a basis of rows),
     (2) the reduced-echelon basis of V to K bits (fixed point): X = -A^-1 F by an LU in arb midpoints at W bits and
         iterative refinement with exact integer residuals (the images of this basis are then exact sums in libkimg),
     (3) one exact vector of V: A y = -F c by Dixon lifting (one right-hand side, threaded, the common denominator
         from a random combination of the entries; checked modulo two other primes).
   The system: nr rows over nc columns, integers (khp_row: int64 entries; khp_row_hex: any size).
   A = M[rows, pivots] (n x n), F = M[rows, free] (n x v), n = rank, v = nc - n.
   Build: gcc -O2 -fopenmp -fPIC -shared khp.c -lflint -lmpfr -lgmp -lm -o libkhp.so */
#include <malloc.h>
#include <math.h>
#include <omp.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <gmp.h>
#include <flint/flint.h>
#include <flint/ulong_extras.h>
#include <flint/fmpz.h>
#include <flint/fmpz_vec.h>
#include <flint/fmpz_mat.h>
#include <flint/fmpq.h>
#include <flint/nmod.h>
#include <flint/nmod_mat.h>
#include <flint/arf.h>
#include <flint/arb.h>
#include <flint/arb_mat.h>

typedef unsigned __int128 u128;
typedef __int128 i128;

typedef struct {
  slong nr, nc, n, v;
  fmpz_mat_t M;
  slong *piv, *freec, *rsel;
  fmpz_mat_t A, F;
  int have_AF;
  ulong p;
  nmod_mat_t Ainv;
  int have_inv;
  int planes;
  int64_t **Apl; /* A in signed base-2^62 digits, row-major n*n each */
  int *rpl;      /* the planes row i needs (a few dense rows of large integers do not slow the others) */
  arb_mat_t LU;
  slong *perm, *rsc, w;
  int have_lu;
  mp_ptr *lublk; /* khp3: per row of the LU its entries' limbs (lu_compact), or NULL */
  fmpz_mat_t Nb;
  int have_N;
  fmpz *sol;
  fmpz_t solD;
  int have_sol;
  char *txt;
  int threads;
  double tprof, tinv;
} khp_t;

static double now(void) { return omp_get_wtime(); }

void *khp_new(int64_t nr, int64_t nc, int64_t threads) {
  khp_t *h = calloc(1, sizeof *h);
  h->nr = nr, h->nc = nc, h->threads = (int)(threads > 0 ? threads : 1);
  fmpz_mat_init(h->M, nr, nc);
  fmpz_init(h->solD);
  return h;
}

int khp_row(void *hh, int64_t i, int64_t nnz, const int64_t *cols, const int64_t *vals) {
  khp_t *h = hh;
  if (i < 0 || i >= h->nr) return -1;
  for (int64_t q = 0; q < nnz; q++) {
    if (cols[q] < 0 || cols[q] >= h->nc) return -2;
    fmpz_set_si(fmpz_mat_entry(h->M, i, cols[q]), vals[q]);
  }
  return 0;
}

/* text: "col hex\n" pairs (col decimal, the value in hexadecimal with an optional sign) */
int khp_row_hex(void *hh, int64_t i, const char *text) {
  khp_t *h = hh;
  if (i < 0 || i >= h->nr) return -1;
  const char *p = text;
  char *buf = NULL;
  size_t cap = 0;
  for (;;) {
    while (*p == '\n' || *p == ' ') p++;
    if (!*p) break;
    char *e;
    long c = strtol(p, &e, 10);
    if (e == p || c < 0 || c >= h->nc) { free(buf); return -2; }
    p = e;
    while (*p == ' ') p++;
    const char *q = p;
    while (*q && *q != '\n' && *q != ' ') q++;
    size_t len = (size_t)(q - p);
    if (!len) { free(buf); return -3; }
    if (len + 1 > cap) { cap = 2 * (len + 1); buf = realloc(buf, cap); }
    memcpy(buf, p, len);
    buf[len] = 0;
    if (fmpz_set_str(fmpz_mat_entry(h->M, i, c), buf, 16)) { free(buf); return -4; }
    p = q;
  }
  free(buf);
  return 0;
}

/* the rank profile modulo a prime p (2147483629; a generalized LU with row pivoting: the pivot columns are the first independent
   columns, as the reduced echelon form's), the rows used, A and F. Returns the rank, or a negative error. */
int64_t khp_profile(void *hh) {
  khp_t *h = hh;
  const double t0p = now();
  flint_set_num_threads(h->threads);
  /* a 31-bit prime: FLINT's nmod_mat LU and inverse are several times faster there than at 61 bits (3,000 x 3,000 on
     64 threads: 30 s at 2^61 - 1); the lifting then takes twice the steps of half the cost. KHP_P61=1: 2^61 - 1 */
  ulong p = UWORD(2147483629);
  {
    const char *e61 = getenv("KHP_P61");
    if (e61 && e61[0] == '1') p = UWORD(2305843009213693951);
  }
  nmod_mat_t Mp;
  nmod_mat_init(Mp, h->nr, h->nc, p);
  fmpz_mat_get_nmod_mat(Mp, h->M);
  slong *P = flint_malloc(sizeof(slong) * (size_t)(h->nr + 1));
  const slong rank = nmod_mat_lu(P, Mp, 0);
  h->n = rank, h->v = h->nc - rank, h->p = p;
  h->piv = flint_malloc(sizeof(slong) * (size_t)(rank + 1));
  h->freec = flint_malloc(sizeof(slong) * (size_t)(h->v + 1));
  h->rsel = flint_malloc(sizeof(slong) * (size_t)(rank + 1));
  slong j = 0;
  for (slong i = 0; i < rank; i++) {
    if (j < i) j = i;
    while (j < h->nc && nmod_mat_entry(Mp, i, j) == 0) j++;
    if (j >= h->nc) { nmod_mat_clear(Mp); flint_free(P); return -10; }
    h->piv[i] = j++;
    h->rsel[i] = P[i];
  }
  nmod_mat_clear(Mp);
  flint_free(P);
  {
    char *isp = calloc((size_t)h->nc + 1, 1);
    for (slong i = 0; i < rank; i++) isp[h->piv[i]] = 1;
    slong f = 0;
    for (slong c = 0; c < h->nc; c++)
      if (!isp[c]) h->freec[f++] = c;
    free(isp);
  }
  fmpz_mat_init(h->A, rank, rank), fmpz_mat_init(h->F, rank, h->v);
  for (slong i = 0; i < rank; i++) {
    const slong r = h->rsel[i];
    for (slong c = 0; c < rank; c++) fmpz_set(fmpz_mat_entry(h->A, i, c), fmpz_mat_entry(h->M, r, h->piv[c]));
    for (slong c = 0; c < h->v; c++) fmpz_set(fmpz_mat_entry(h->F, i, c), fmpz_mat_entry(h->M, r, h->freec[c]));
  }
  h->have_AF = 1;
  h->tprof = now() - t0p;
  return rank; /* the inverse modulo p is made when an exact vector is asked for (khp_solve): a probe that finds no
                  direction never needs it */
}

static int khp_inverse(khp_t *h) {
  if (h->have_inv) return 1;
  const double t0 = now();
  flint_set_num_threads(h->threads);
  nmod_mat_t Ap;
  nmod_mat_init(Ap, h->n, h->n, h->p), nmod_mat_init(h->Ainv, h->n, h->n, h->p);
  fmpz_mat_get_nmod_mat(Ap, h->A);
  const int ok = h->n == 0 ? 1 : nmod_mat_inv(h->Ainv, Ap);
  nmod_mat_clear(Ap);
  if (!ok) { nmod_mat_clear(h->Ainv); return 0; }
  h->have_inv = 1;
  h->tinv = now() - t0;
  return 1;
}

/* seconds: 0 the rank profile, 1 the inverse modulo p */
double khp_time(void *hh, int64_t which) {
  khp_t *h = hh;
  return which == 0 ? h->tprof : h->tinv;
}

void khp_get(void *hh, int64_t *piv, int64_t *freec, int64_t *rsel) {
  khp_t *h = hh;
  for (slong i = 0; i < h->n; i++) piv[i] = h->piv[i], rsel[i] = h->rsel[i];
  for (slong i = 0; i < h->v; i++) freec[i] = h->freec[i];
}

/* the system's rows are no longer needed once A and F exist */
void khp_drop_rows(void *hh) {
  khp_t *h = hh;
  if (h->nr >= 0) fmpz_mat_clear(h->M), h->nr = -1;
}

/* A blocked LU with partial pivoting on arb midpoints (P A = L U as arb_mat_approx_lu stores it: unit L below the
   diagonal, row i of the result is row perm[i] of A). Panels of NB columns; every update is an arb_approx_dot of at
   most NB terms, rows (or columns) in threads. FLINT's recursive arb_mat_approx_lu took 58 s for 1,934 x 1,934 at 384
   bits on 8 threads (SU(3) L10): about n^3 / 3 serial multiply-subtracts, hours at L12's 15,594. */
/* khp3: a read-only copy of an entry whose limbs, if it owns any, are copied to *lp (advanced). arb_approx_dot reads
   the midpoint's exponent, size and limbs only. */
static inline void shadow_set(arb_struct *dst, const arb_struct *src, mp_limb_t **lp) {
  *dst = *src;
  arf_struct *m = arb_midref(dst);
  if (ARF_HAS_PTR(m)) {
    const slong xn = ARF_SIZE(m);
    memcpy(*lp, ARF_PTR_D(arb_midref(src)), (size_t)xn * sizeof(mp_limb_t));
    ARF_PTR_D(m) = *lp;
    *lp += xn;
  }
}
static inline slong owned_limbs(const arb_struct *x) { return ARF_HAS_PTR(arb_midref(x)) ? ARF_SIZE(arb_midref(x)) : 0; }

/* khp3: the limbs of each row's entries moved into one block per row, in column order (the LU is only read afterwards:
   an entry must not be written or cleared while its limbs sit in a block; lu_clear undoes it) */
static mp_ptr *lu_compact(arb_mat_t LU, int threads) {
  const slong n = arb_mat_nrows(LU), nc = arb_mat_ncols(LU);
  mp_ptr *blk = flint_calloc((size_t)(n + 1), sizeof(mp_ptr));
  /* khp5: 32 bands of rows; after each band the allocator gives the pages of the limbs freed so far back */
  const slong band = n / 32 + 1;
  for (slong i0 = 0; i0 < n; i0 += band) {
    const slong i1 = FLINT_MIN(n, i0 + band);
#pragma omp parallel for schedule(dynamic, 16) num_threads(threads)
    for (slong i = i0; i < i1; i++) {
      slong tot = 0;
      for (slong j = 0; j < nc; j++) tot += owned_limbs(arb_mat_entry(LU, i, j));
      if (!tot) continue;
      mp_ptr b = flint_malloc((size_t)tot * sizeof(mp_limb_t)), at = b;
      for (slong j = 0; j < nc; j++) {
        arf_struct *x = arb_midref(arb_mat_entry(LU, i, j));
        if (!ARF_HAS_PTR(x)) continue;
        const slong xn = ARF_SIZE(x);
        memcpy(at, ARF_PTR_D(x), (size_t)xn * sizeof(mp_limb_t));
        flint_free(ARF_PTR_D(x));
        ARF_PTR_D(x) = at, ARF_PTR_ALLOC(x) = xn;
        at += xn;
      }
      blk[i] = b;
    }
    malloc_trim(0);
  }
  return blk;
}

static void lu_clear(arb_mat_t LU, mp_ptr *blk) {
  if (blk) {
    const slong n = arb_mat_nrows(LU), nc = arb_mat_ncols(LU);
    for (slong i = 0; i < n; i++) {
      if (!blk[i]) continue;
      for (slong j = 0; j < nc; j++) {
        arf_struct *x = arb_midref(arb_mat_entry(LU, i, j));
        if (ARF_HAS_PTR(x)) ARF_XSIZE(x) = 0; /* its limbs are in the row's block: nothing of its own to free */
      }
      flint_free(blk[i]);
    }
    flint_free(blk);
  }
  arb_mat_clear(LU);
}

static int lu_dot(slong *perm, arb_mat_t LU, slong prec, int threads) {
  const slong n = arb_mat_nrows(LU);
  if (n == 0) return 1;
  const slong NB = 48;
  const slong st = n > 1 ? (slong)(arb_mat_entry(LU, 1, 0) - arb_mat_entry(LU, 0, 0)) : 1;
  int fail = 0;
  for (slong k0 = 0; k0 < n && !fail; k0 += NB) {
    const slong kb = FLINT_MIN(NB, n - k0), k1 = k0 + kb;
    for (slong k = k0; k < k1; k++) {
      /* column k: the part above the diagonal inside the panel (serial: each entry needs those above it) */
      for (slong i = k0 + 1; i < k; i++)
        arb_approx_dot(arb_mat_entry(LU, i, k), arb_mat_entry(LU, i, k), 1, arb_mat_entry(LU, i, k0), 1,
                       arb_mat_entry(LU, k0, k), st, i - k0, prec);
      /* the rest of column k */
      if (k > k0) {
#pragma omp parallel for schedule(static) num_threads(threads)
        for (slong i = k; i < n; i++)
          arb_approx_dot(arb_mat_entry(LU, i, k), arb_mat_entry(LU, i, k), 1, arb_mat_entry(LU, i, k0), 1,
                         arb_mat_entry(LU, k0, k), st, k - k0, prec);
      }
      slong pv = k;
      for (slong i = k + 1; i < n; i++)
        if (arf_cmpabs(arb_midref(arb_mat_entry(LU, i, k)), arb_midref(arb_mat_entry(LU, pv, k))) > 0) pv = i;
      if (arf_is_zero(arb_midref(arb_mat_entry(LU, pv, k))) || !arf_is_finite(arb_midref(arb_mat_entry(LU, pv, k)))) { fail = 1; break; }
      if (pv != k) {
        for (slong j = 0; j < n; j++) arb_swap(arb_mat_entry(LU, k, j), arb_mat_entry(LU, pv, j));
        const slong t = perm[k];
        perm[k] = perm[pv], perm[pv] = t;
      }
#pragma omp parallel for schedule(static) num_threads(threads)
      for (slong i = k + 1; i < n; i++)
        arf_div(arb_midref(arb_mat_entry(LU, i, k)), arb_midref(arb_mat_entry(LU, i, k)), arb_midref(arb_mat_entry(LU, k, k)),
                prec, ARF_RND_NEAR);
    }
    if (k1 >= n) break;
    /* U12: the panel's rows to the right, a column a thread */
#pragma omp parallel for schedule(static) num_threads(threads)
    for (slong j = k1; j < n; j++)
      for (slong i = k0 + 1; i < k1; i++)
        arb_approx_dot(arb_mat_entry(LU, i, j), arb_mat_entry(LU, i, j), 1, arb_mat_entry(LU, i, k0), 1,
                       arb_mat_entry(LU, k0, j), st, i - k0, prec);
    /* the trailing block: A22 -= L21 U12.
       2026-12-02: U12 is copied column by column into one array (shallow copies of the entries: a dot
       product reads their midpoints only, and U12 is not written here), and the block is done in tiles of TI rows x TJ
       columns, so a tile's kb entries of L per row and of U per column stay in the core's cache. Before, U's column was
       read with the matrix's row stride (n entries apart: every term of every dot product a cache miss; U12 at
       n = 5,781 is 26 MB with its mantissas, an EPYC 7742 core complex has 16 MB of L3): measured SU(4) L10,
       5,781 x 5,781 at 384 bits on 64 threads, 131 s = 130 ns a term. KHP_LU=strided: as before. */
    static int strided = -1;
    if (strided < 0) { const char *a_ = getenv("KHP_LU"); strided = a_ && !strcmp(a_, "strided"); }
    if (strided) {
#pragma omp parallel for schedule(dynamic, 4) num_threads(threads)
      for (slong i = k1; i < n; i++)
        for (slong j = k1; j < n; j++)
          arb_approx_dot(arb_mat_entry(LU, i, j), arb_mat_entry(LU, i, j), 1, arb_mat_entry(LU, i, k0), 1,
                         arb_mat_entry(LU, k0, j), st, kb, prec);
    } else {
      const slong m = n - k1;
      /* khp3: both operands as contiguous read-only copies, entries and limbs: U12 column by column, L21 row by row */
      slong *uo = flint_malloc(sizeof(slong) * (size_t)(m + 1)), *lo = flint_malloc(sizeof(slong) * (size_t)(m + 1));
#pragma omp parallel for schedule(static) num_threads(threads)
      for (slong j = 0; j < m; j++) {
        slong cu = 0, cl = 0;
        for (slong k = 0; k < kb; k++) cu += owned_limbs(arb_mat_entry(LU, k0 + k, k1 + j)), cl += owned_limbs(arb_mat_entry(LU, k1 + j, k0 + k));
        uo[j + 1] = cu, lo[j + 1] = cl;
      }
      uo[0] = lo[0] = 0;
      for (slong j = 0; j < m; j++) uo[j + 1] += uo[j], lo[j + 1] += lo[j];
      mp_limb_t *Ul = flint_malloc(sizeof(mp_limb_t) * (size_t)(uo[m] + 1)), *Ll = flint_malloc(sizeof(mp_limb_t) * (size_t)(lo[m] + 1));
      arb_struct *Ut = flint_malloc(sizeof(arb_struct) * (size_t)(m * kb)), *Lt = flint_malloc(sizeof(arb_struct) * (size_t)(m * kb));
#pragma omp parallel for schedule(static) num_threads(threads)
      for (slong j = 0; j < m; j++) {
        mp_limb_t *pu = Ul + uo[j], *pl = Ll + lo[j];
        for (slong k = 0; k < kb; k++) {
          shadow_set(Ut + j * kb + k, arb_mat_entry(LU, k0 + k, k1 + j), &pu);
          shadow_set(Lt + j * kb + k, arb_mat_entry(LU, k1 + j, k0 + k), &pl);
        }
      }
      const slong TI = 24, TJ = 24, ni = (m + TI - 1) / TI, nj = (m + TJ - 1) / TJ;
#pragma omp parallel for collapse(2) schedule(dynamic, 4) num_threads(threads)
      for (slong bi = 0; bi < ni; bi++)
        for (slong bj = 0; bj < nj; bj++) {
          const slong i1 = FLINT_MIN(m, (bi + 1) * TI), j1 = FLINT_MIN(m, (bj + 1) * TJ);
          for (slong i = bi * TI; i < i1; i++)
            for (slong j = bj * TJ; j < j1; j++)
              arb_approx_dot(arb_mat_entry(LU, k1 + i, k1 + j), arb_mat_entry(LU, k1 + i, k1 + j), 1,
                             Lt + i * kb, 1, Ut + j * kb, 1, kb, prec);
        }
      flint_free(Lt), flint_free(Ll), flint_free(Ul), flint_free(uo), flint_free(lo);
      flint_free(Ut);
    }
  }
  return !fail;
}

/* ------------------------------------------------------------------------------------------- (2) the basis to K bits */
/* info: [0] status (0 ok, 1 the refinement does not contract: more precision, 2 LU failed), [1] iterations,
   [2] residual bits at the start, [3] at the end, [4] bits the corrections shrink by an iteration, [5] LU seconds,
   [6] refinement seconds, [7] bits of the last correction */
int khp_basis(void *hh, int64_t w, int64_t K, int64_t maxit, double *info) {
  khp_t *h = hh;
  const slong n = h->n, v = h->v;
  for (int i = 0; i < 8; i++) info[i] = 0;
  if (!h->have_AF) return -1;
  flint_set_num_threads(h->threads);
  double t0 = now();
  if (!h->have_lu || h->w != w) {
    if (h->have_lu) { lu_clear(h->LU, h->lublk); h->lublk = NULL; flint_free(h->perm); flint_free(h->rsc); h->have_lu = 0; }
    h->rsc = flint_malloc(sizeof(slong) * (size_t)(n + 1));
    arb_mat_t Aa;
    arb_mat_init(Aa, n, n);
#pragma omp parallel for schedule(static) num_threads(h->threads)
    for (slong i = 0; i < n; i++) {
      slong mb = 0;
      for (slong c = 0; c < n; c++) {
        const slong b = (slong)fmpz_bits(fmpz_mat_entry(h->A, i, c));
        if (b > mb) mb = b;
      }
      h->rsc[i] = mb;
      for (slong c = 0; c < n; c++) {
        arb_set_fmpz(arb_mat_entry(Aa, i, c), fmpz_mat_entry(h->A, i, c));
        arb_mul_2exp_si(arb_mat_entry(Aa, i, c), arb_mat_entry(Aa, i, c), -mb);
      }
    }
    arb_mat_init(h->LU, n, n);
    h->perm = flint_malloc(sizeof(slong) * (size_t)(n + 1));
    for (slong i = 0; i < n; i++) h->perm[i] = i;
    int ok;
    const char *alg = getenv("KHP_LU");
    if (alg && !strcmp(alg, "flint")) {
      ok = arb_mat_approx_lu(h->perm, h->LU, Aa, (slong)w);
      arb_mat_clear(Aa);
    } else {
      arb_mat_swap(h->LU, Aa); /* in place */
      arb_mat_clear(Aa);
      flint_set_num_threads(1);
      ok = lu_dot(h->perm, h->LU, (slong)w, h->threads);
      flint_set_num_threads(h->threads);
    }
    if (!ok) { arb_mat_clear(h->LU); flint_free(h->perm); flint_free(h->rsc); info[0] = 2; return 2; }
    h->have_lu = 1, h->w = (slong)w;
    { const char *cz = getenv("KHP_COMPACT"); if (!(cz && !strcmp(cz, "0"))) h->lublk = lu_compact(h->LU, h->threads); }
  }
  info[5] = now() - t0;
  t0 = now();
  if (h->have_N) fmpz_mat_clear(h->Nb), h->have_N = 0;
  fmpz_mat_init(h->Nb, n, v);
  h->have_N = 1;
  fmpz_mat_t R, D;
  fmpz_mat_init(R, n, v), fmpz_mat_init(D, n, v);
  for (slong i = 0; i < n; i++)
    for (slong c = 0; c < v; c++) {
      fmpz_mul_2exp(fmpz_mat_entry(R, i, c), fmpz_mat_entry(h->F, i, c), (ulong)K);
      fmpz_neg(fmpz_mat_entry(R, i, c), fmpz_mat_entry(R, i, c));
    }
  slong rb0 = FLINT_ABS(fmpz_mat_max_bits(R)), rb = rb0, it = 0, lastd = 0, prevd = 0;
  info[2] = (double)rb0;
  int status = 0;
  for (it = 0; it < maxit; it++) {
    int bad = 0;
    /* the corrections, a column a thread (FLINT's triangular solves with a few columns are serial) */
    flint_set_num_threads(1);
#pragma omp parallel for schedule(dynamic, 1) num_threads(h->threads)
    for (slong c = 0; c < v; c++) {
      arb_mat_t rb_, xb_;
      arb_mat_init(rb_, n, 1), arb_mat_init(xb_, n, 1);
      for (slong i = 0; i < n; i++) {
        arb_set_round_fmpz(arb_mat_entry(rb_, i, 0), fmpz_mat_entry(R, i, c), h->w);
        arb_mul_2exp_si(arb_mat_entry(rb_, i, 0), arb_mat_entry(rb_, i, 0), -h->rsc[i]);
      }
      arb_mat_approx_solve_lu_precomp(xb_, h->perm, h->LU, rb_, h->w);
      for (slong i = 0; i < n; i++) {
        if (!arf_is_finite(arb_midref(arb_mat_entry(xb_, i, 0)))) {
#pragma omp atomic write
          bad = 1;
          fmpz_zero(fmpz_mat_entry(D, i, c));
        } else
          arf_get_fmpz(fmpz_mat_entry(D, i, c), arb_midref(arb_mat_entry(xb_, i, 0)), ARF_RND_NEAR);
      }
      arb_mat_clear(rb_), arb_mat_clear(xb_);
    }
    flint_set_num_threads(h->threads);
    if (bad) { status = 2; break; }
    /* N += D; R -= A D (exact) */
#pragma omp parallel for schedule(dynamic, 8) num_threads(h->threads)
    for (slong i = 0; i < n; i++) {
      for (slong c = 0; c < v; c++) fmpz_add(fmpz_mat_entry(h->Nb, i, c), fmpz_mat_entry(h->Nb, i, c), fmpz_mat_entry(D, i, c));
      for (slong j = 0; j < n; j++) {
        const fmpz *a = fmpz_mat_entry(h->A, i, j);
        if (fmpz_is_zero(a)) continue;
        for (slong c = 0; c < v; c++) fmpz_submul(fmpz_mat_entry(R, i, c), a, fmpz_mat_entry(D, j, c));
      }
    }
    rb = FLINT_ABS(fmpz_mat_max_bits(R));
    lastd = FLINT_ABS(fmpz_mat_max_bits(D));
    /* converged when the corrections are at most 1 (at the rounding floor A^-1 R is N's own rounding error); the
       corrections must shrink by 8 bits or more an iteration (w - log2 of the condition number), else more precision.
       (The residual's largest entry is no measure: with rows of very different sizes it sits at its floor while
       the small rows still converge.) */
    if (it == 1) info[4] = (double)(prevd - lastd);
    if (lastd <= 1) { it++; break; }
    if (it >= 1 && prevd - lastd < 8) { status = 1; it++; break; }
    prevd = lastd;
  }
  info[0] = status, info[1] = (double)it, info[3] = (double)rb, info[6] = now() - t0, info[7] = (double)lastd;
  fmpz_mat_clear(R), fmpz_mat_clear(D);
  return status;
}

/* the LU is not needed once the basis is read (the exact vector uses the inverse modulo p) */
void khp_drop_lu(void *hh) {
  khp_t *h = hh;
  if (h->have_lu) { lu_clear(h->LU, h->lublk); h->lublk = NULL; flint_free(h->perm); flint_free(h->rsc); h->have_lu = 0; }
}

/* column t of N (n integers, hexadecimal, one a line); the caller frees with khp_text_free */
char *khp_basis_col(void *hh, int64_t t) {
  khp_t *h = hh;
  if (!h->have_N || t < 0 || t >= h->v) return NULL;
  size_t cap = 1 << 16, len = 0;
  char *out = malloc(cap);
  for (slong i = 0; i < h->n; i++) {
    const fmpz *x = fmpz_mat_entry(h->Nb, i, t);
    const size_t need = fmpz_sizeinbase(x, 16) + 4;
    if (len + need > cap) {
      while (len + need > cap) cap *= 2;
      out = realloc(out, cap);
    }
    fmpz_get_str(out + len, 16, x);
    len += strlen(out + len);
    out[len++] = '\n';
  }
  out[len] = 0;
  return out;
}

void khp_text_free(char *p) { free(p); }

/* ------------------------------------------------------------------------------- (3) one exact vector: Dixon lifting */
static inline void acc_add(uint64_t a[3], u128 x) {
  u128 s = (u128)a[0] + (uint64_t)x;
  a[0] = (uint64_t)s;
  s = (u128)a[1] + (uint64_t)(x >> 64) + (uint64_t)(s >> 64);
  a[1] = (uint64_t)s;
  a[2] += (uint64_t)(s >> 64);
}

static inline void sacc_add(uint64_t a[3], i128 x) {
  const uint64_t ext = x < 0 ? ~UINT64_C(0) : 0;
  u128 s = (u128)a[0] + (uint64_t)x;
  a[0] = (uint64_t)s;
  s = (u128)a[1] + (uint64_t)((u128)x >> 64) + (uint64_t)(s >> 64);
  a[1] = (uint64_t)s;
  a[2] += ext + (uint64_t)(s >> 64);
}

static void sacc_get(fmpz_t z, const uint64_t a[3]) {
  ulong t[3] = {a[0], a[1], a[2]};
  if (a[2] >> 63) {
    t[0] = ~t[0], t[1] = ~t[1], t[2] = ~t[2];
    if (++t[0] == 0)
      if (++t[1] == 0) ++t[2];
    fmpz_set_ui_array(z, t, 3);
    fmpz_neg(z, z);
  } else
    fmpz_set_ui_array(z, t, 3);
}

static void radix(fmpz_t out, const uint64_t *d, slong len, ulong p, const fmpz *pw) {
  if (len <= 16) {
    fmpz_zero(out);
    for (slong s = len - 1; s >= 0; s--) {
      fmpz_mul_ui(out, out, p);
      fmpz_add_ui(out, out, d[s]);
    }
    return;
  }
  slong l = 0;
  while (((slong)1 << (l + 1)) < len) l++;
  const slong half = (slong)1 << l;
  fmpz_t lo, hi;
  fmpz_init(lo), fmpz_init(hi);
  radix(lo, d, half, p, pw);
  radix(hi, d + half, len - half, p, pw);
  fmpz_mul(out, hi, pw + l);
  fmpz_add(out, out, lo);
  fmpz_clear(lo), fmpz_clear(hi);
}

static double log2_fmpz(const fmpz_t x) {
  if (fmpz_is_zero(x)) return -1e300;
  slong e;
  const double m = fmpz_get_d_2exp(&e, x);
  return log2(fabs(m)) + (double)e;
}

/* ctext: v integers (hexadecimal, one a line): the values c on the free columns. Solves A y = -F c exactly.
   Returns 0 and keeps y = sol / solD (khp_sol_hex); info: [0] steps, [1] bits of the modulus, [2] bits of D,
   [3] largest numerator bits, [4] seconds lifting, [5] seconds after, [6] the Hadamard bound in steps, [7] retries */
int khp_solve(void *hh, const char *ctext, double *info) {
  khp_t *h = hh;
  const slong n = h->n, v = h->v;
  for (int i = 0; i < 8; i++) info[i] = 0;
  if (!h->have_AF) return -1;
  if (!khp_inverse(h)) return -9; /* A singular modulo p */
  const ulong p = h->p;
  flint_set_num_threads(h->threads);
  /* c and b = -F c */
  fmpz *c = _fmpz_vec_init(v), *b = _fmpz_vec_init(n), *r = _fmpz_vec_init(n);
  {
    const char *q = ctext;
    char *buf = NULL;
    size_t cap = 0;
    for (slong t = 0; t < v; t++) {
      while (*q == '\n' || *q == ' ') q++;
      const char *e = q;
      while (*e && *e != '\n' && *e != ' ') e++;
      const size_t len = (size_t)(e - q);
      if (!len) { free(buf); return -2; }
      if (len + 1 > cap) { cap = 2 * (len + 1); buf = realloc(buf, cap); }
      memcpy(buf, q, len);
      buf[len] = 0;
      if (fmpz_set_str(c + t, buf, 16)) { free(buf); return -3; }
      q = e;
    }
    free(buf);
  }
#pragma omp parallel for schedule(static) num_threads(h->threads)
  for (slong i = 0; i < n; i++) {
    fmpz_zero(b + i);
    for (slong t = 0; t < v; t++) fmpz_submul(b + i, fmpz_mat_entry(h->F, i, t), c + t);
    fmpz_set(r + i, b + i);
  }
  /* A in int64 planes (signed digits base 2^62) */
  if (!h->Apl) {
    const slong mb = FLINT_ABS(fmpz_mat_max_bits(h->A));
    h->planes = (int)((mb + 61) / 62);
    if (h->planes < 1) h->planes = 1;
    h->Apl = malloc(sizeof(int64_t *) * (size_t)h->planes);
    for (int k = 0; k < h->planes; k++) h->Apl[k] = malloc(sizeof(int64_t) * (size_t)(n * n + 1));
#pragma omp parallel num_threads(h->threads)
    {
      fmpz_t t, q_;
      fmpz_init(t), fmpz_init(q_);
#pragma omp for schedule(static)
      for (slong i = 0; i < n; i++)
        for (slong j = 0; j < n; j++) {
          const fmpz *a = fmpz_mat_entry(h->A, i, j);
          const int sg = fmpz_sgn(a);
          fmpz_abs(t, a);
          for (int k = 0; k < h->planes; k++) {
            fmpz_fdiv_r_2exp(q_, t, 62);
            const int64_t dgt = (int64_t)fmpz_get_ui(q_);
            h->Apl[k][i * n + j] = sg < 0 ? -dgt : dgt;
            fmpz_fdiv_q_2exp(t, t, 62);
          }
        }
      fmpz_clear(t), fmpz_clear(q_);
    }
    h->rpl = malloc(sizeof(int) * (size_t)(n + 1));
#pragma omp parallel for schedule(static) num_threads(h->threads)
    for (slong i = 0; i < n; i++) {
      slong mbr = 0;
      for (slong j = 0; j < n; j++) {
        const slong bb = (slong)fmpz_bits(fmpz_mat_entry(h->A, i, j));
        if (bb > mbr) mbr = bb;
      }
      h->rpl[i] = (int)((mbr + 61) / 62);
      if (h->rpl[i] < 1) h->rpl[i] = 1;
    }
  }
  /* a cap on the steps (memory for the digits): Cramer's fractions, |det A| <= prod of row norms and of column norms,
     |numerator| <= |b| prod of the other columns' norms; the balanced reconstruction needs p^m > 2 max(N, D)^2.
     The lifting itself ends when the combination's fraction is stable; the result is checked modulo other primes. */
  double logDr = 0.0, logDc = 0.0, mincol = 1e300, lb2 = 0.0;
  {
    double *cs = calloc((size_t)n + 1, sizeof(double));
    slong *ce = calloc((size_t)n + 1, sizeof(slong)); /* column sums of squares as cs * 4^ce */
    for (slong i = 0; i < n; i++) {
      double rs = 0.0;
      slong re = 0;
      for (slong j = 0; j < n; j++) {
        const fmpz *a = fmpz_mat_entry(h->A, i, j);
        if (fmpz_is_zero(a)) continue;
        slong e;
        const double mnt = fmpz_get_d_2exp(&e, a);
        if (rs == 0.0 || e > re) { rs = ldexp(rs, (int)(2 * (re - e) < -2000 ? -2000 : 2 * (re - e))); re = e; }
        rs += ldexp(mnt * mnt, (int)(2 * (e - re) < -2000 ? -2000 : 2 * (e - re)));
        if (cs[j] == 0.0 || e > ce[j]) { cs[j] = ldexp(cs[j], (int)(2 * (ce[j] - e) < -2000 ? -2000 : 2 * (ce[j] - e))); ce[j] = e; }
        cs[j] += ldexp(mnt * mnt, (int)(2 * (e - ce[j]) < -2000 ? -2000 : 2 * (e - ce[j])));
      }
      logDr += rs > 0 ? 0.5 * log2(rs) + (double)re : 0.0;
      const double l = log2_fmpz(b + i);
      if (l > lb2) lb2 = l;
    }
    for (slong j = 0; j < n; j++) {
      const double lc = cs[j] > 0 ? 0.5 * log2(cs[j]) + (double)ce[j] : 0.0;
      logDc += lc;
      if (lc < mincol) mincol = lc;
    }
    free(cs), free(ce);
  }
  const double lp = log2((double)p);
  const double logDet = logDr < logDc ? logDr : logDc;
  const double logN = logDc - mincol + lb2 + 0.5 * log2((double)n) + 1.0;
  slong cap = (slong)((2.0 * (logN > logDet ? logN : logDet) + 3.0) / lp) + 16;
  if (cap < 32) cap = 32;
  info[6] = (double)cap;
  uint64_t *dig = malloc(sizeof(uint64_t) * (size_t)n * (size_t)cap);
  if (!dig) return -4;
  uint64_t *rm = malloc(sizeof(uint64_t) * (size_t)(n + 1)), *y = malloc(sizeof(uint64_t) * (size_t)(n + 1));
  uint64_t *rho = malloc(sizeof(uint64_t) * (size_t)(n + 1));
  flint_rand_t st;
  flint_rand_init(st);
  for (slong i = 0; i < n; i++) rho[i] = 1 + n_randint(st, (UWORD(1) << 30));
  const ulong c64 = (ulong)((((u128)1) << 64) % p);
  const ulong c128 = (ulong)(((u128)c64 * c64) % p);
  fmpz_t zacc, ppow, zt, tmp;
  fmpz_init(zacc), fmpz_init(tmp), fmpz_init_set_ui(ppow, 1), fmpz_init(zt);
  fmpq_t q0, q1;
  fmpq_init(q0), fmpq_init(q1);
  int have_q0 = 0, done = 0, bad = 0;
  slong m = 0, next_check = 8;
  double t0 = now();
  int retries = 0;
  int rc = 0;
again:
  while (m < cap && !done) {
#pragma omp parallel for schedule(static) num_threads(h->threads)
    for (slong i = 0; i < n; i++) rm[i] = fmpz_fdiv_ui(r + i, p);
#pragma omp parallel for schedule(static) num_threads(h->threads)
    for (slong i = 0; i < n; i++) {
      const ulong *row = nmod_mat_entry_ptr(h->Ainv, i, 0);
      uint64_t acc[3] = {0, 0, 0};
      slong j = 0;
      for (; j + 16 <= n; j += 16) {
        u128 s = 0;
        for (slong q = 0; q < 16; q++) s += (u128)row[j + q] * rm[j + q];
        acc_add(acc, s);
      }
      if (j < n) {
        u128 s = 0;
        for (; j < n; j++) s += (u128)row[j] * rm[j];
        acc_add(acc, s);
      }
      const u128 red = (u128)(acc[2] % p) * c128 + (u128)(acc[1] % p) * c64 + (acc[0] % p);
      y[i] = (uint64_t)(red % p);
      dig[(size_t)i * (size_t)cap + (size_t)m] = y[i];
    }
    /* r = (r - A y) / p */
#pragma omp parallel num_threads(h->threads)
    {
      fmpz_t t, u;
      fmpz_init(t), fmpz_init(u);
#pragma omp for schedule(static)
      for (slong i = 0; i < n; i++) {
        fmpz_zero(t);
        for (int k = h->rpl[i] - 1; k >= 0; k--) {
          const int64_t *a = h->Apl[k] + i * n;
          uint64_t acc[3] = {0, 0, 0};
          slong j = 0;
          for (; j + 16 <= n; j += 16) {
            i128 s = 0;
            for (slong q = 0; q < 16; q++) s += (i128)a[j + q] * (i128)(int64_t)y[j + q];
            sacc_add(acc, s);
          }
          if (j < n) {
            i128 s = 0;
            for (; j < n; j++) s += (i128)a[j] * (i128)(int64_t)y[j];
            sacc_add(acc, s);
          }
          sacc_get(u, acc);
          fmpz_mul_2exp(t, t, 62);
          fmpz_add(t, t, u);
        }
        fmpz_sub(r + i, r + i, t);
        if (!fmpz_divisible_ui(r + i, p)) {
#pragma omp atomic write
          bad = 1;
        } else
          fmpz_divexact_ui(r + i, r + i, p);
      }
      fmpz_clear(t), fmpz_clear(u);
    }
    if (bad) { rc = -5; goto out; }
    /* the random combination's p-adic value */
    {
      u128 s = 0;
      uint64_t acc[3] = {0, 0, 0};
      for (slong i = 0; i < n; i++) {
        s += (u128)rho[i] * y[i];
        if ((i & 15) == 15) acc_add(acc, s), s = 0;
      }
      acc_add(acc, s);
      ulong t3[3] = {acc[0], acc[1], acc[2]};
      fmpz_set_ui_array(zt, t3, 3);
      fmpz_addmul(zacc, zt, ppow);
      fmpz_mul_ui(ppow, ppow, p);
    }
    m++;
    if (m >= next_check || m == cap) {
      fmpz_fdiv_r(tmp, zacc, ppow);
      if (fmpq_reconstruct_fmpz(q1, tmp, ppow)) {
        if (have_q0 && fmpq_equal(q0, q1)) done = 1;
        fmpq_set(q0, q1), have_q0 = 1;
      } else
        have_q0 = 0;
      next_check = m + (m / 12 > 24 ? m / 12 : 24);
    }
  }
  info[0] = (double)m, info[1] = (double)fmpz_bits(ppow), info[4] = now() - t0;
  if (!have_q0) { rc = -6; goto out; }
  t0 = now();
  {
    /* all the entries over the combination's denominator */
    if (!h->sol) h->sol = _fmpz_vec_init(n);
    slong nl = 0;
    while (((slong)1 << (nl + 1)) < m) nl++;
    fmpz *pw = _fmpz_vec_init(nl + 2);
    fmpz_set_ui(pw + 0, p);
    for (slong l = 1; l <= nl; l++) fmpz_mul(pw + l, pw + l - 1, pw + l - 1);
    fmpz_set(h->solD, fmpq_denref(q0));
    slong maxnb = 0, nflag = 0;
    const slong pb = (slong)fmpz_bits(ppow);
    char *flag = calloc((size_t)n + 1, 1);
#pragma omp parallel num_threads(h->threads)
    {
      fmpz_t x;
      fmpz_init(x);
#pragma omp for schedule(dynamic, 4)
      for (slong i = 0; i < n; i++) {
        radix(x, dig + (size_t)i * (size_t)cap, m, p, pw);
        fmpz_mul(x, x, h->solD);
        fmpz_smod(h->sol + i, x, ppow);
        if ((slong)fmpz_bits(h->sol + i) > pb - 40) flag[i] = 1; /* of the modulus' size: not a numerator over D */
      }
      fmpz_clear(x);
    }
    _fmpz_vec_clear(pw, nl + 2);
    /* A random combination loses a prime factor q of the common denominator with probability about 1/q (small
       primes do drop out): for those entries x D is a fraction with a small denominator, reconstructed one by one;
       D and the other numerators are multiplied by the lcm of these cofactors. */
    int okc = 1;
    {
      fmpz_t E, Nb, Db, a, nn, dd, g;
      fmpz_init_set_ui(E, 1), fmpz_init(Nb), fmpz_init(Db), fmpz_init(a), fmpz_init(nn), fmpz_init(dd), fmpz_init(g);
      fmpz *ev = NULL;
      for (slong i = 0; i < n; i++) nflag += flag[i];
      if (nflag) {
        ev = _fmpz_vec_init(n);
        fmpz_one(Db);
        fmpz_mul_2exp(Db, Db, 62);
        fmpz_sub_ui(Nb, ppow, 1);
        fmpz_fdiv_q_2exp(Nb, Nb, 64); /* 2 Nb Db < p^m */
        for (slong i = 0; i < n && okc; i++) {
          if (!flag[i]) continue;
          fmpz_fdiv_r(a, h->sol + i, ppow);
          if (!_fmpq_reconstruct_fmpz_2(nn, dd, a, ppow, Nb, Db) || (slong)fmpz_bits(nn) > pb - 104) { okc = 0; break; }
          fmpz_set(h->sol + i, nn);
          fmpz_set(ev + i, dd);
          fmpz_lcm(E, E, dd);
        }
        if (okc && !fmpz_is_one(E)) {
          for (slong i = 0; i < n; i++) {
            if (flag[i]) {
              fmpz_divexact(g, E, ev + i);
              fmpz_mul(h->sol + i, h->sol + i, g);
            } else
              fmpz_mul(h->sol + i, h->sol + i, E);
          }
          fmpz_mul(h->solD, h->solD, E);
        }
        _fmpz_vec_clear(ev, n);
      }
      fmpz_clear(E), fmpz_clear(Nb), fmpz_clear(Db), fmpz_clear(a), fmpz_clear(nn), fmpz_clear(dd), fmpz_clear(g);
    }
    free(flag);
    for (slong i = 0; i < n; i++) {
      const slong nb = (slong)fmpz_bits(h->sol + i);
      if (nb > maxnb) maxnb = nb;
    }
    info[2] = (double)fmpz_bits(h->solD), info[3] = (double)maxnb;
    /* A sol = b D modulo two other primes, every row */
    int okv = okc;
    const ulong qs[2] = {n_nextprime(UWORD(1) << 60, 1), n_nextprime((UWORD(1) << 60) + UWORD(987654321), 1)};
    for (int qi = 0; qi < 2 && okv; qi++) {
      const ulong q = qs[qi];
      uint64_t *sm = malloc(sizeof(uint64_t) * (size_t)(n + 1));
      const ulong Dm = fmpz_fdiv_ui(h->solD, q);
#pragma omp parallel for schedule(static) num_threads(h->threads)
      for (slong i = 0; i < n; i++) sm[i] = fmpz_fdiv_ui(h->sol + i, q);
#pragma omp parallel for schedule(static) num_threads(h->threads)
      for (slong i = 0; i < n; i++) {
        u128 s = 0;
        for (slong j = 0; j < n; j++) {
          const fmpz *a = fmpz_mat_entry(h->A, i, j);
          if (fmpz_is_zero(a)) continue;
          s += (u128)fmpz_fdiv_ui(a, q) * sm[j];
          if ((j & 31) == 31) s %= q;
        }
        const ulong lhs = (ulong)(s % q);
        const ulong rhs = (ulong)(((u128)fmpz_fdiv_ui(b + i, q) * Dm) % q);
        if (lhs != rhs) {
#pragma omp atomic write
          okv = 0;
        }
      }
      free(sm);
    }
    if (!okv) {
      /* the modulus was short for some entry, or the denominator incomplete: lift further and try again */
      if (retries < 6 && m < cap) {
        retries++;
        done = 0, have_q0 = 0;
        next_check = m + (m / 8 > 32 ? m / 8 : 32);
        info[7] = (double)retries;
        t0 = now();
        goto again;
      }
      rc = -7;
      goto out;
    }
    h->have_sol = 1;
  }
  info[5] = now() - t0, info[7] = (double)retries;
out:
  free(dig), free(rm), free(y), free(rho);
  flint_rand_clear(st);
  fmpz_clear(zacc), fmpz_clear(ppow), fmpz_clear(zt), fmpz_clear(tmp);
  fmpq_clear(q0), fmpq_clear(q1);
  _fmpz_vec_clear(c, v), _fmpz_vec_clear(b, n), _fmpz_vec_clear(r, n);
  return rc;
}

/* entry i of the solution's numerators (i = -1: the denominator), hexadecimal; valid until the next call */
const char *khp_sol_hex(void *hh, int64_t i) {
  khp_t *h = hh;
  if (!h->have_sol || i < -1 || i >= h->n) return NULL;
  const fmpz *x = i < 0 ? h->solD : h->sol + i;
  free(h->txt);
  h->txt = malloc(fmpz_sizeinbase(x, 16) + 4);
  fmpz_get_str(h->txt, 16, x);
  return h->txt;
}

void khp_free(void *hh) {
  khp_t *h = hh;
  if (!h) return;
  if (h->nr >= 0) fmpz_mat_clear(h->M);
  if (h->have_AF) fmpz_mat_clear(h->A), fmpz_mat_clear(h->F);
  if (h->have_inv) nmod_mat_clear(h->Ainv);
  if (h->Apl) {
    for (int k = 0; k < h->planes; k++) free(h->Apl[k]);
    free(h->Apl);
    free(h->rpl);
  }
  if (h->have_lu) { lu_clear(h->LU, h->lublk); flint_free(h->perm); flint_free(h->rsc); }
  if (h->have_N) fmpz_mat_clear(h->Nb);
  if (h->sol) _fmpz_vec_clear(h->sol, h->n);
  if (h->piv) flint_free(h->piv), flint_free(h->freec), flint_free(h->rsel);
  fmpz_clear(h->solD);
  free(h->txt);
  free(h);
}
