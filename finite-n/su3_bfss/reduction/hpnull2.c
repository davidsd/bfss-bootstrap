/* 2026-11-28: hpnull's map E_P X = [E_F | b] (see hpnull.c: same IN and OUT), by a threaded right-looking
   blocked LU with partial pivoting (largest modulus) at PREC bits. hpnull (FLINT gr_mat_lu + solve) ran SU(3) L12's
   35,659 x 35,659 pivot block on one thread (95 % of the time in nfloat vector dots: its triangular solves), ~100 h:
   614400 would have reached its wall time. Here (OpenMP, FLINT itself single-threaded):
     the right-hand sides ride along as extra columns of one matrix [A | B] (n x (n + c)), so the row swaps, the
     block rows' triangular solves and the trailing updates reach them;
     per block of NB columns: the panel (pivot search and row updates in parallel over rows), U12 = L11^-1 A12 (in
     place, parallel over column chunks), A22 -= L21 U12 (tiles of TILE x TILE, each by gr_mat_mul = nfloat_mat_mul);
     then X = U^-1 Y by back substitution, parallel over column chunks.
   After: the residual of a few columns against the exact sparse rows (A X - B at PREC bits), printed relative to the
   largest term.
   usage: hpnull2 IN OUT PREC THREADS [NB [TILE]] */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <math.h>
#include <omp.h>
#include <flint/flint.h>
#include <flint/gr.h>
#include <flint/gr_vec.h>
#include <flint/gr_mat.h>
#include <flint/arf.h>
#include <flint/nfloat.h>

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }
static void rd(void *p, size_t sz, size_t n, FILE *f) { if (fread(p, sz, n, f) != n) { fprintf(stderr, "short read\n"); exit(1); } }
static int bad = 0;  /* any GR status not GR_SUCCESS */
#define CK(x) do { if ((x) != GR_SUCCESS) { _Pragma("omp atomic write") bad = 1; } } while (0)

int main(int argc, char **argv) {
  if (argc < 5) { fprintf(stderr, "usage: hpnull2 IN OUT PREC THREADS [NB [TILE]]\n"); return 2; }
  const slong prec = atol(argv[3]);
  const int threads = atoi(argv[4]);
  const slong NB = argc > 5 ? atol(argv[5]) : 128, TILE = argc > 6 ? atol(argv[6]) : 256;
  flint_set_num_threads(1);
  omp_set_num_threads(threads);
  FILE *f = fopen(argv[1], "rb");
  if (!f) { perror(argv[1]); return 1; }
  int64_t m, K, nnz, unit_row, nf;
  rd(&m, 8, 1, f); rd(&K, 8, 1, f); rd(&nnz, 8, 1, f);
  int64_t *t = malloc(sizeof(int64_t) * 4 * nnz);
  rd(t, 8, 4 * nnz, f);
  rd(&unit_row, 8, 1, f);
  int64_t *piv = malloc(sizeof(int64_t) * m);
  rd(piv, 8, m, f);
  rd(&nf, 8, 1, f);
  int64_t *fr = malloc(sizeof(int64_t) * (nf + 1));
  rd(fr, 8, nf, f);
  fclose(f);
  int64_t *col = malloc(sizeof(int64_t) * K);  /* key -> pivot column (>= 0) or -(1 + free index) */
  for (int64_t k = 0; k < K; k++) col[k] = INT64_MIN;
  for (int64_t i = 0; i < m; i++) col[piv[i]] = i;
  for (int64_t j = 0; j < nf; j++) col[fr[j]] = -(1 + j);
  gr_ctx_t ctx;
  if (nfloat_ctx_init(ctx, prec, 0) != GR_SUCCESS) { fprintf(stderr, "nfloat ctx\n"); return 1; }
  const slong n = m, c = nf + 1, W = n + c, sz = ctx->sizeof_elem;
  gr_mat_t M;
  gr_mat_init(M, n, W, ctx);  /* zero entries */
#define E(i, j) GR_MAT_ENTRY(M, (i), (j), sz)
  double t0 = now();
  {
    gr_ptr v = gr_heap_init(ctx), w = gr_heap_init(ctx);
    for (int64_t i = 0; i < nnz; i++) {
      const int64_t r = t[4 * i], k = t[4 * i + 1], num = t[4 * i + 2], den = t[4 * i + 3];
      if (col[k] == INT64_MIN) { fprintf(stderr, "key %lld neither pivot nor free\n", (long long)k); return 1; }
      CK(gr_set_si(v, num, ctx)); CK(gr_set_si(w, den, ctx)); CK(gr_div(v, v, w, ctx));
      gr_ptr e = col[k] >= 0 ? E(r, col[k]) : E(r, n + (-col[k] - 1));
      CK(gr_add(e, e, v, ctx));
    }
    CK(gr_one(E(unit_row, n + nf), ctx));
    gr_heap_clear(v, ctx); gr_heap_clear(w, ctx);
  }
  fprintf(stderr, "built %lld x %lld (+ %lld rhs columns, %lld entries), prec %ld, %d threads, NB %ld, TILE %ld, elem %ld bytes, %.1f s\n",
          (long long)n, (long long)n, (long long)c, (long long)nnz, prec, threads, NB, TILE, sz, now() - t0);
  /* ---- the blocked LU */
  double t1 = now(), tpanel = 0, ttrsm = 0, tschur = 0;
  slong *bi = malloc(sizeof(slong) * threads);
  gr_ptr pinv = gr_heap_init(ctx);
  for (slong k0 = 0; k0 < n; k0 += NB) {
    const slong k1 = k0 + NB < n ? k0 + NB : n;
    double tp = now();
    for (slong j = k0; j < k1; j++) {
      /* pivot: the largest modulus in column j, rows j..n-1 */
#pragma omp parallel
      {
        const int me = omp_get_thread_num(), nt = omp_get_num_threads();
        slong b = -1;
        for (slong i = j + me; i < n; i += nt) {
          if (gr_is_zero(E(i, j), ctx) == T_TRUE) continue;
          int cmp = 1;
          if (b >= 0) CK(gr_cmpabs(&cmp, E(i, j), E(b, j), ctx));
          if (cmp > 0) b = i;
        }
        bi[me] = b;
      }
      slong p = -1;
      for (int q = 0; q < threads; q++) {
        if (bi[q] < 0) continue;
        int cmp = 1;
        if (p >= 0) CK(gr_cmpabs(&cmp, E(bi[q], j), E(p, j), ctx));
        if (cmp > 0 || (cmp == 0 && bi[q] < p)) p = bi[q];
      }
      if (p < 0) { fprintf(stderr, "singular pivot block at column %ld\n", j); return 1; }
      if (p != j) _gr_vec_swap(E(j, 0), E(p, 0), W, ctx);
      CK(gr_inv(pinv, E(j, j), ctx));
      const slong len = k1 - j - 1;
#pragma omp parallel for schedule(static)
      for (slong i = j + 1; i < n; i++) {
        if (gr_is_zero(E(i, j), ctx) == T_TRUE) continue;
        CK(gr_mul(E(i, j), E(i, j), pinv, ctx));
        if (len > 0) CK(_gr_vec_submul_scalar(E(i, j + 1), E(j, j + 1), len, E(i, j), ctx));
      }
    }
    tpanel += now() - tp;
    if (k1 >= W) break;
    /* U12 = L11^-1 A12 (unit lower L11), in place, over column chunks */
    double tt = now();
    const slong cw = 256, nch = (W - k1 + cw - 1) / cw;
#pragma omp parallel for schedule(dynamic)
    for (slong q = 0; q < nch; q++) {
      const slong a = k1 + q * cw, wlen = (a + cw < W ? cw : W - a);
      for (slong r = k0 + 1; r < k1; r++)
        for (slong s = k0; s < r; s++)
          if (gr_is_zero(E(r, s), ctx) != T_TRUE) CK(_gr_vec_submul_scalar(E(r, a), E(s, a), wlen, E(r, s), ctx));
    }
    ttrsm += now() - tt;
    /* A22 -= L21 U12, in tiles */
    double ts = now();
    if (k1 < n) {
      const slong nr = (n - k1 + TILE - 1) / TILE, ncl = (W - k1 + TILE - 1) / TILE;
#pragma omp parallel
      {
        gr_mat_t T;
        gr_mat_init(T, TILE, TILE, ctx);
#pragma omp for schedule(dynamic) collapse(2)
        for (slong I = 0; I < nr; I++)
          for (slong J = 0; J < ncl; J++) {
            const slong r0 = k1 + I * TILE, r1 = (r0 + TILE < n ? r0 + TILE : n);
            const slong c0 = k1 + J * TILE, c1 = (c0 + TILE < W ? c0 + TILE : W);
            gr_mat_t Lw, Uw, Aw, Tw;
            gr_mat_window_init(Lw, M, r0, k0, r1, k1, ctx);
            gr_mat_window_init(Uw, M, k0, c0, k1, c1, ctx);
            gr_mat_window_init(Aw, M, r0, c0, r1, c1, ctx);
            gr_mat_window_init(Tw, T, 0, 0, r1 - r0, c1 - c0, ctx);
            CK(gr_mat_mul(Tw, Lw, Uw, ctx));
            CK(gr_mat_sub(Aw, Aw, Tw, ctx));
            gr_mat_window_clear(Lw, ctx); gr_mat_window_clear(Uw, ctx); gr_mat_window_clear(Aw, ctx); gr_mat_window_clear(Tw, ctx);
          }
        gr_mat_clear(T, ctx);
      }
    }
    tschur += now() - ts;
    if ((k0 / NB) % 16 == 0 || k1 == n)
      fprintf(stderr, "lu: %ld of %ld columns, %.1f s (panel %.1f, trsm %.1f, schur %.1f), status %d\n", k1, n, now() - t1, tpanel, ttrsm, tschur, bad);
  }
  fprintf(stderr, "lu: %.1f s (panel %.1f, trsm %.1f, schur %.1f), status %d\n", now() - t1, tpanel, ttrsm, tschur, bad);
  /* ---- X = U^-1 Y, Y = columns n.. of M, by back substitution over column chunks */
  double t2 = now();
  {
    gr_ptr dinv = gr_heap_init_vec(n, ctx);
    for (slong i = 0; i < n; i++) CK(gr_inv(GR_ENTRY(dinv, i, sz), E(i, i), ctx));
    const slong cw = (c + threads - 1) / threads < 8 ? 8 : (c + threads - 1) / threads, nch = (c + cw - 1) / cw;
#pragma omp parallel for schedule(dynamic)
    for (slong q = 0; q < nch; q++) {
      const slong a = n + q * cw, wlen = (a + cw < W ? cw : W - a);
      for (slong i = n - 1; i >= 0; i--) {
        for (slong s = i + 1; s < n; s++)
          if (gr_is_zero(E(i, s), ctx) != T_TRUE) CK(_gr_vec_submul_scalar(E(i, a), E(s, a), wlen, E(i, s), ctx));
        CK(_gr_vec_mul_scalar(E(i, a), E(i, a), wlen, GR_ENTRY(dinv, i, sz), ctx));
      }
    }
    gr_heap_clear_vec(dinv, n, ctx);
  }
  fprintf(stderr, "solve: %.1f s, status %d\n", now() - t2, bad);
  /* ---- the residual of a few columns against the exact rows: (A X - B)[r] for r over all rows */
  {
    const slong nck = 5;
    slong cks[5] = {nf, 0, nf / 3, (2 * nf) / 3, nf > 0 ? nf - 1 : 0};
    double worst = 0;
#pragma omp parallel for schedule(static) reduction(max : worst)
    for (slong q = 0; q < nck; q++) {
      const slong jc = cks[q];
      gr_ptr res = gr_heap_init_vec(n, ctx), mag = gr_heap_init_vec(n, ctx);
      gr_ptr v = gr_heap_init(ctx), w = gr_heap_init(ctx);
      for (int64_t e = 0; e < nnz; e++) {
        const int64_t r = t[4 * e], k = t[4 * e + 1];
        CK(gr_set_si(v, t[4 * e + 2], ctx)); CK(gr_set_si(w, t[4 * e + 3], ctx)); CK(gr_div(v, v, w, ctx));
        if (col[k] >= 0) {
          CK(gr_mul(w, v, E(col[k], n + jc), ctx));
          CK(gr_add(GR_ENTRY(res, r, sz), GR_ENTRY(res, r, sz), w, ctx));
          CK(gr_abs(w, w, ctx)); CK(gr_add(GR_ENTRY(mag, r, sz), GR_ENTRY(mag, r, sz), w, ctx));
        } else if (-col[k] - 1 == jc) {
          CK(gr_sub(GR_ENTRY(res, r, sz), GR_ENTRY(res, r, sz), v, ctx));
        }
      }
      if (jc == nf) CK(gr_sub_ui(GR_ENTRY(res, unit_row, sz), GR_ENTRY(res, unit_row, sz), 1, ctx));  /* b: 1 in the unit row */
      double rmax = 0, mmax = 0;
      arf_t a; arf_init(a);
      for (slong r = 0; r < n; r++) {
        CK(nfloat_get_arf(a, GR_ENTRY(res, r, sz), ctx)); double x = fabs(arf_get_d(a, ARF_RND_NEAR));
        CK(nfloat_get_arf(a, GR_ENTRY(mag, r, sz), ctx)); double y = arf_get_d(a, ARF_RND_NEAR);
        if (x > rmax) rmax = x;
        if (y > mmax) mmax = y;
      }
      arf_clear(a);
      fprintf(stderr, "residual: column %ld: max |A x - b| %.3e, max row |A||x| %.3e, relative %.3e\n", jc, rmax, mmax, mmax > 0 ? rmax / mmax : rmax);
      if (mmax > 0 && rmax / mmax > worst) worst = rmax / mmax;
      gr_heap_clear_vec(res, n, ctx); gr_heap_clear_vec(mag, n, ctx); gr_heap_clear(v, ctx); gr_heap_clear(w, ctx);
    }
    fprintf(stderr, "residual: worst relative %.3e\n", worst);
  }
  /* ---- the solution as hi + lo doubles */
  double *hi = malloc(sizeof(double) * n * c), *lo = malloc(sizeof(double) * n * c);
#pragma omp parallel
  {
    arf_t a, b2;
    arf_init(a); arf_init(b2);
#pragma omp for schedule(static)
    for (slong i = 0; i < n; i++)
      for (slong j = 0; j < c; j++) {
        CK(nfloat_get_arf(a, E(i, n + j), ctx));
        const double h = arf_get_d(a, ARF_RND_NEAR);
        arf_set_d(b2, h);
        arf_sub(b2, a, b2, 2 * prec, ARF_RND_NEAR);
        hi[i * c + j] = h;
        lo[i * c + j] = arf_get_d(b2, ARF_RND_NEAR);
      }
    arf_clear(a); arf_clear(b2);
  }
  FILE *o = fopen(argv[2], "wb");
  if (!o) { perror(argv[2]); return 1; }
  int64_t mm = n, cc = c;
  fwrite(&mm, 8, 1, o); fwrite(&cc, 8, 1, o);
  fwrite(hi, 8, n * c, o); fwrite(lo, 8, n * c, o);
  if (fclose(o) != 0) { perror("close"); return 1; }
  fprintf(stderr, "written, status %d, %.1f s in all\n", bad, now() - t0);
  return bad != 0;
}
