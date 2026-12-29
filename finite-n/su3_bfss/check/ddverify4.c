/* ddverify (2026-11-29): an independent check, in __float128, of a solution of sdpa-dd against the data
   the solve read.

   The solver works in double-double (106 bits) and reports its own residuals in the same arithmetic. Here the
   solution it dumped in full (SDPA_SOL_DUMP of my copy: xVec, xMat, yMat as double-doubles) is put back into the
   problem in quadruple precision (113 bits, every sum carried in __float128, nothing shared with the solver's code):

     primal  X(x) = sum_j F_j x_j - F_0   rebuilt from xVec alone; compared with the dumped xMat; tested positive
             definite (Cholesky in __float128, with the smallest shift that makes it succeed if it fails, and its
             smallest eigenvalue by inverse iteration when it succeeds);
     dual    r_j = F_j . Y - c_j for every j, Y = the dumped yMat; Y tested as X;
     values  c . x and F_0 . Y.

   A point that passes is a primal feasible point and a dual feasible point of the problem as stored (to the residuals
   printed), so the optimum lies between the two values whatever the solver's arithmetic did on the way.

   Data: the binary cache (layout in sdpa_io.cpp of the copy; C = -F_0 first, then F_1 .. F_m; dense blocks only, as
   hpmap3 writes them). c: the fifth line of the head file given to the solver.
   ddverify3 (same day): a matrix's blocks are read by one pread when they are contiguous in the cache (as hpmap writes
   them: 45 MB a matrix at SU(3) L12). The first version read block by block, 942,000 preads on Lustre: not done after
   50 min. Also printed: the three terms of c.x - F0.Y = X.Y - R.Y - r.x (R = xMat - X(x), r = F.Y - c), the sizes of
   x and of the diagonals.
   ddverify4 (same day): the bisection for the shift of a block that is not definite never ended (see psd_margin); the
   two checks of the first L12 runs hung in it with all 83 GB read. Not met on L11, where every block was definite.
   usage: ddverify4 CACHE SOL HEAD.dat-s [THREADS]
   Build: gcc -O2 -fopenmp ddverify4.c -lquadmath -lm -o ddverify4 */
#define _GNU_SOURCE
#include <fcntl.h>
#include <math.h>
#include <omp.h>
#include <quadmath.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

typedef __float128 q;
typedef struct { double h, l; } dd;
#define Q(v) ((q)(v).h + (q)(v).l)

static void *xmalloc(size_t n) {
  void *p = malloc(n ? n : 1);
  if (!p) { fprintf(stderr, "ddverify: out of memory (%zu bytes)\n", n); exit(1); }
  return p;
}
static void pr(int fd, void *buf, size_t n, off_t off, const char *what) {
  char *b = buf;
  while (n) {
    ssize_t r = pread(fd, b, n, off);
    if (r <= 0) { fprintf(stderr, "ddverify: short read (%s) at %lld\n", what, (long long)off); exit(1); }
    b += r, n -= (size_t)r, off += r;
  }
}

/* Cholesky of the n x n matrix A + shift I (lower triangle of A read, column-major); L returned in L; 1 = positive definite */
static int chol(int n, const q *A, q shift, q *L) {
  for (int j = 0; j < n; j++) {
    q d = A[j + (size_t)n * j] + shift;
    for (int k = 0; k < j; k++) d -= L[j + (size_t)n * k] * L[j + (size_t)n * k];
    if (!(d > 0)) return 0;
    const q ljj = sqrtq(d);
    L[j + (size_t)n * j] = ljj;
    for (int i = j + 1; i < n; i++) {
      q s = A[i + (size_t)n * j];
      for (int k = 0; k < j; k++) s -= L[i + (size_t)n * k] * L[j + (size_t)n * k];
      L[i + (size_t)n * j] = s / ljj;
    }
  }
  return 1;
}
/* smallest eigenvalue of L L^T by inverse iteration (40 steps from a fixed start) */
static q lam_min(int n, const q *L) {
  q *v = xmalloc(sizeof(q) * n), lam = 0;
  for (int i = 0; i < n; i++) v[i] = 1 + (q)((i * 2654435761u) % 1000) / 1000;
  for (int it = 0; it < 40; it++) {
    q nv = 0;
    for (int i = 0; i < n; i++) nv += v[i] * v[i];
    nv = sqrtq(nv);
    for (int i = 0; i < n; i++) v[i] /= nv;
    for (int i = 0; i < n; i++) { /* L y = v */
      q s = v[i];
      for (int k = 0; k < i; k++) s -= L[i + (size_t)n * k] * v[k];
      v[i] = s / L[i + (size_t)n * i];
    }
    for (int i = n - 1; i >= 0; i--) { /* L^T w = y */
      q s = v[i];
      for (int k = i + 1; k < n; k++) s -= L[k + (size_t)n * i] * v[k];
      v[i] = s / L[i + (size_t)n * i];
    }
    q nw = 0;
    for (int i = 0; i < n; i++) nw += v[i] * v[i];
    lam = 1 / sqrtq(nw);
  }
  free(v);
  return lam;
}
/* the matrix M (n x n): positive definite ? its smallest eigenvalue : -(the smallest shift 2^e max|diag| that makes it so) */
static q psd_margin(int n, const q *M) {
  q *L = xmalloc(sizeof(q) * (size_t)n * n), mx = 0, res;
  for (int i = 0; i < n; i++) { q d = fabsq(M[i + (size_t)n * i]); if (d > mx) mx = d; }
  if (mx == 0) mx = 1;
  if (chol(n, M, 0, L)) res = lam_min(n, L);
  else {
    int lo = -112, hi = 8; /* fails at lo - 1 (shift 0 failed), succeeds at hi (assumed) */
    if (!chol(n, M, ldexpq(mx, hi), L)) res = -ldexpq(mx, hi + 1);
    else {
      while (lo < hi) {
        const int mid = lo + (hi - lo) / 2; /* in [lo, hi - 1]: (lo + hi) / 2 rounds towards 0 and gave mid == hi for
                                               negative odd sums, an endless loop on the first block that was not definite */
        if (chol(n, M, ldexpq(mx, mid), L)) hi = mid; else lo = mid + 1;
      }
      res = -ldexpq(mx, hi);
    }
  }
  free(L);
  return res;
}

int main(int argc, char **argv) {
  if (argc < 4) { fprintf(stderr, "usage: ddverify CACHE SOL HEAD.dat-s [THREADS]\n"); return 2; }
  if (argc > 4) omp_set_num_threads(atoi(argv[4]));
  const int cfd = open(argv[1], O_RDONLY), sfd = open(argv[2], O_RDONLY);
  if (cfd < 0) { perror(argv[1]); return 1; }
  if (sfd < 0) { perror(argv[2]); return 1; }
  char magic[16];
  long long head[3];
  pr(cfd, magic, 16, 0, "cache magic");
  if (memcmp(magic, "SDPADD-CACHE-1\n", 16)) { fprintf(stderr, "ddverify: %s is not a data cache\n", argv[1]); return 1; }
  pr(cfd, head, 24, 16, "cache head");
  const long long m = head[0], nsdp = head[1], nlp = head[2];
  long long *bs = xmalloc(8 * nsdp), *boff = xmalloc(8 * (nsdp + 1)), sumnn = 0;
  pr(cfd, bs, 8 * nsdp, 40, "block sizes");
  for (long long l = 0; l < nsdp; l++) boff[l] = sumnn, sumnn += bs[l] * bs[l];
  /* the index records of the m + 1 spaces: where each block's data are (-1: absent), and the LP values */
  long long *doff = xmalloc(8 * (size_t)(m + 1) * nsdp);
  dd *lpv = xmalloc(16 * (size_t)(m + 1) * (nlp ? nlp : 1));
  memset(lpv, 0, 16 * (size_t)(m + 1) * (nlp ? nlp : 1));
  {
    off_t off = 40 + 8 * nsdp;
    for (long long s = 0; s <= m; s++) {
      long long cnt[2];
      pr(cfd, cnt, 16, off, "space counts"), off += 16;
      if (cnt[0] < 0 || cnt[0] > nsdp || cnt[1] < 0 || cnt[1] > nlp) { fprintf(stderr, "ddverify: bad counts in space %lld\n", s); return 1; }
      long long *idx = xmalloc(8 * (cnt[0] + 1)), *rec = xmalloc(32 * (cnt[0] + 1)), *lidx = xmalloc(8 * (cnt[1] + 1));
      dd *lv = xmalloc(16 * (cnt[1] + 1));
      pr(cfd, idx, 8 * cnt[0], off, "block index"), off += 8 * cnt[0];
      pr(cfd, rec, 32 * cnt[0], off, "block records"), off += 32 * cnt[0];
      pr(cfd, lidx, 8 * cnt[1], off, "LP index"), off += 8 * cnt[1];
      pr(cfd, lv, 16 * cnt[1], off, "LP values"), off += 16 * cnt[1];
      for (long long l = 0; l < nsdp; l++) doff[s * nsdp + l] = -1;
      for (long long i = 0; i < cnt[0]; i++) {
        const long long l = idx[i];
        if (l < 0 || l >= nsdp || rec[4 * i] != 1 || rec[4 * i + 1] != bs[l] * bs[l]) {
          fprintf(stderr, "ddverify: space %lld block %lld is not stored dense (type %lld, count %lld): not handled\n", s, l, rec[4 * i], rec[4 * i + 1]);
          return 1;
        }
        doff[s * nsdp + l] = rec[4 * i + 3];
      }
      for (long long i = 0; i < cnt[1]; i++) lpv[s * nlp + lidx[i]] = lv[i];
      free(idx), free(rec), free(lidx), free(lv);
    }
  }
  /* the solution */
  pr(sfd, magic, 16, 0, "solution magic");
  if (memcmp(magic, "SDPADD-SOL-1\n\0\0", 16)) { fprintf(stderr, "ddverify: %s is not a solution dump\n", argv[2]); return 1; }
  pr(sfd, head, 24, 16, "solution head");
  if (head[0] != m || head[1] != nsdp || head[2] != nlp) { fprintf(stderr, "ddverify: the solution is of another problem\n"); return 1; }
  {
    long long *b2 = xmalloc(8 * nsdp);
    pr(sfd, b2, 8 * nsdp, 40, "solution sizes");
    if (memcmp(b2, bs, 8 * nsdp)) { fprintf(stderr, "ddverify: the solution's block sizes differ\n"); return 1; }
    free(b2);
  }
  dd *xv = xmalloc(16 * m), *Xd = xmalloc(16 * (sumnn + nlp)), *Yd = xmalloc(16 * (sumnn + nlp));
  {
    off_t off = 40 + 8 * nsdp;
    pr(sfd, xv, 16 * m, off, "xVec"), off += 16 * m;
    pr(sfd, Xd, 16 * (sumnn + nlp), off, "xMat"), off += 16 * (sumnn + nlp);
    pr(sfd, Yd, 16 * (sumnn + nlp), off, "yMat");
  }
  /* c: the fifth line of the head file */
  q *c = xmalloc(sizeof(q) * m);
  {
    FILE *f = fopen(argv[3], "r");
    if (!f) { perror(argv[3]); return 1; }
    char *line = NULL;
    size_t cap = 0;
    for (int i = 0; i < 5; i++)
      if (getline(&line, &cap, f) < 0) { fprintf(stderr, "ddverify: %s has fewer than 5 lines\n", argv[3]); return 1; }
    char *p = line, *e;
    for (long long j = 0; j < m; j++) {
      while (*p == ' ' || *p == ',' || *p == '{' || *p == '}' || *p == '\t') p++;
      c[j] = strtoflt128(p, &e);
      if (e == p) { fprintf(stderr, "ddverify: c has fewer than %lld numbers\n", m); return 1; }
      p = e;
    }
    free(line), fclose(f);
  }
  /* X(x) = C + sum_j x_j F_j and r_j = F_j . Y - c_j, the spaces in parallel (each thread its own partial X) */
  const int T = omp_get_max_threads();
  q **Xp = xmalloc(sizeof(q *) * T), *r = xmalloc(sizeof(q) * (m + 1));
  const double t0 = omp_get_wtime();
#pragma omp parallel num_threads(T)
  {
    const int t = omp_get_thread_num();
    q *X = xmalloc(sizeof(q) * (sumnn + nlp));
    for (long long i = 0; i < sumnn + nlp; i++) X[i] = 0;
    Xp[t] = X;
    dd *big = xmalloc(16 * (sumnn ? sumnn : 1));
#pragma omp for schedule(dynamic, 4)
    for (long long s = 0; s <= m; s++) {
      const q w = s == 0 ? (q)1 : Q(xv[s - 1]);
      q dot = 0;
      /* one read when every block is there and they follow one another */
      int contig = nsdp > 0;
      for (long long l = 0; contig && l < nsdp; l++)
        contig = doff[s * nsdp + l] >= 0 && doff[s * nsdp + l] - doff[s * nsdp] == 16 * boff[l];
      if (contig) pr(cfd, big, 16 * sumnn, doff[s * nsdp], "matrix data");
      for (long long l = 0; l < nsdp; l++) {
        if (doff[s * nsdp + l] < 0) continue;
        const long long nn = bs[l] * bs[l];
        dd *buf = big + boff[l];
        if (!contig) pr(cfd, buf, 16 * nn, doff[s * nsdp + l], "block data");
        q *Xb = X + boff[l];
        const dd *Yb = Yd + boff[l];
        q d = 0;
        for (long long i = 0; i < nn; i++) {
          const q a = Q(buf[i]);
          Xb[i] += w * a;
          d += a * Q(Yb[i]);
        }
        dot += d;
      }
      for (long long i = 0; i < nlp; i++) {
        const q a = Q(lpv[s * nlp + i]);
        X[sumnn + i] += w * a;
        dot += a * Q(Yd[sumnn + i]);
      }
      r[s] = dot;
    }
    free(big);
  }
  q *X = Xp[0];
  for (int t = 1; t < T; t++) {
    for (long long i = 0; i < sumnn + nlp; i++) X[i] += Xp[t][i];
    free(Xp[t]);
  }
  const double t1 = omp_get_wtime();
  /* values and residuals */
  q objP = 0, objD = -r[0], rmax = 0, rrel = 0, cmax = 0;
  long long jworst = -1;
  for (long long j = 0; j < m; j++) {
    objP += c[j] * Q(xv[j]);
    const q e = fabsq(r[j + 1] - c[j]);
    if (e > rmax) rmax = e, jworst = j;
    const q er = e / (1 + fabsq(c[j]));
    if (er > rrel) rrel = er;
    if (fabsq(c[j]) > cmax) cmax = fabsq(c[j]);
  }
  q dX = 0, Xmax = 0, Ymax = 0, XY = 0, RY = 0, rx = 0, Ysum = 0, xmax = 0;
  for (long long i = 0; i < sumnn + nlp; i++) {
    const q e = fabsq(X[i] - Q(Xd[i])), a = fabsq(X[i]), b = fabsq(Q(Yd[i]));
    if (e > dX) dX = e;
    if (a > Xmax) Xmax = a;
    if (b > Ymax) Ymax = b;
    XY += Q(Xd[i]) * Q(Yd[i]);
    RY += (Q(Xd[i]) - X[i]) * Q(Yd[i]);
    Ysum += b;
  }
  for (long long j = 0; j < m; j++) {
    rx += (r[j + 1] - c[j]) * Q(xv[j]);
    if (fabsq(Q(xv[j])) > xmax) xmax = fabsq(Q(xv[j]));
  }
  /* the diagonals' ranges (rows of the SDP blocks) */
  q dXmin = HUGE_VALQ, dXmax = 0, dYmin = HUGE_VALQ, dYmax = 0;
  for (long long l = 0; l < nsdp; l++)
    for (long long a = 0; a < bs[l]; a++) {
      const q u = X[boff[l] + a + bs[l] * a], v = Q(Yd[boff[l] + a + bs[l] * a]);
      if (u < dXmin) dXmin = u;
      if (u > dXmax) dXmax = u;
      if (v < dYmin) dYmin = v;
      if (v > dYmax) dYmax = v;
    }
  /* positive definiteness, block by block */
  q *mX = xmalloc(sizeof(q) * nsdp), *mY = xmalloc(sizeof(q) * nsdp);
#pragma omp parallel for schedule(dynamic, 1)
  for (long long l = 0; l < nsdp; l++) {
    const int n = (int)bs[l];
    q *Y = xmalloc(sizeof(q) * (size_t)n * n);
    for (long long i = 0; i < (long long)n * n; i++) Y[i] = Q(Yd[boff[l] + i]);
    mX[l] = psd_margin(n, X + boff[l]);
    mY[l] = psd_margin(n, Y);
    free(Y);
  }
  q minX = HUGE_VALQ, minY = HUGE_VALQ, asym = 0;
  long long lX = -1, lY = -1, nXbad = 0, nYbad = 0;
  for (long long l = 0; l < nsdp; l++) {
    if (mX[l] < minX) minX = mX[l], lX = l;
    if (mY[l] < minY) minY = mY[l], lY = l;
    nXbad += !(mX[l] > 0), nYbad += !(mY[l] > 0);
    const long long n = bs[l];
    for (long long a = 0; a < n; a++)
      for (long long b = a + 1; b < n; b++) {
        const q e = fabsq(X[boff[l] + a + n * b] - X[boff[l] + b + n * a]);
        if (e > asym) asym = e;
      }
  }
  q minXlp = HUGE_VALQ, minYlp = HUGE_VALQ;
  for (long long i = 0; i < nlp; i++) {
    if (X[sumnn + i] < minXlp) minXlp = X[sumnn + i];
    if (Q(Yd[sumnn + i]) < minYlp) minYlp = Q(Yd[sumnn + i]);
  }
  const double t2 = omp_get_wtime();
  char a1[64], a2[64];
  printf("ddverify: m %lld, %lld SDP blocks (largest %lld), %lld LP entries; %d threads; sums %.1f s, Cholesky %.1f s\n", m, nsdp,
         ({ long long x = 0; for (long long l = 0; l < nsdp; l++) if (bs[l] > x) x = bs[l]; x; }), nlp, T, t1 - t0, t2 - t1);
  quadmath_snprintf(a1, sizeof a1, "%.25Qe", objP), quadmath_snprintf(a2, sizeof a2, "%.25Qe", objD);
  printf("values:  c.x = %s   F0.Y = %s   difference %.3e\n", a1, a2, (double)(objP - objD));
  printf("         c.x - F0.Y = X.Y - R.Y - r.x: X.Y = %.3e (xMat.yMat), R.Y = %.3e (R = xMat - X(x)), r.x = %.3e (r = F.Y - c); sum %.3e\n",
         (double)XY, (double)RY, (double)rx, (double)(XY - RY - rx));
  printf("sizes:   largest |x_j| %.3e; diagonal of X(x) %.3e .. %.3e; diagonal of Y %.3e .. %.3e; sum of |Y| entries %.3e\n", (double)xmax, (double)dXmin,
         (double)dXmax, (double)dYmin, (double)dYmax, (double)Ysum);
  printf("primal:  X(x) rebuilt from xVec: largest entry %.3e; against the solver's xMat: %.3e (%.3e of the largest); asymmetry %.3e\n",
         (double)Xmax, (double)dX, (double)(dX / (Xmax > 0 ? Xmax : 1)), (double)asym);
  if (minX > 0) printf("         every SDP block of X(x) is positive definite; smallest eigenvalue %.3e (block %lld of size %lld)\n", (double)minX, lX + 1, bs[lX]);
  else printf("         %lld SDP blocks of X(x) are NOT positive definite; largest shift needed %.3e (block %lld of size %lld)\n", nXbad, (double)(-minX), lX + 1, bs[lX]);
  if (nlp) printf("         smallest LP entry of X(x) %.3e\n", (double)minXlp);
  printf("dual:    largest |F_j.Y - c_j| = %.3e (j = %lld; %.3e relative to 1 + |c_j|; largest |c_j| %.3e; largest entry of Y %.3e)\n",
         (double)rmax, jworst + 1, (double)rrel, (double)cmax, (double)Ymax);
  if (minY > 0) printf("         every SDP block of Y is positive definite; smallest eigenvalue %.3e (block %lld of size %lld)\n", (double)minY, lY + 1, bs[lY]);
  else printf("         %lld SDP blocks of Y are NOT positive definite; largest shift needed %.3e (block %lld of size %lld)\n", nYbad, (double)(-minY), lY + 1, bs[lY]);
  if (nlp) printf("         smallest LP entry of Y %.3e\n", (double)minYlp);
  printf("JSON {\"m\": %lld, \"objP\": \"%s\", \"objD\": \"%s\", \"gap\": %.6e, \"X_vs_xMat\": %.6e, \"X_max\": %.6e, \"X_min_eig\": %.6e, \"X_blocks_not_pd\": %lld, "
         "\"X_lp_min\": %.6e, \"dual_res_max\": %.6e, \"dual_res_rel\": %.6e, \"Y_min_eig\": %.6e, \"Y_blocks_not_pd\": %lld, \"Y_lp_min\": %.6e}\n",
         m, a1, a2, (double)(objP - objD), (double)dX, (double)Xmax, (double)minX, nXbad, nlp ? (double)minXlp : 0.0, (double)rmax, (double)rrel, (double)minY, nYbad,
         nlp ? (double)minYlp : 0.0);
  return 0;
}
