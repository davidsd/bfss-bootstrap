/* ddrotate (2026-11-30): the SDP blocks of an sdpa-dd problem in a basis aligned with a solution. Written for
   a test on L12's lower tip, where double-double stops at a gap of 2e-5 (Cholesky of the Schur complement fails).

   Why a rotation and not a scaling. The interior-point iterates are the same in any basis of a block (a congruence
   F -> R^T F R of the data maps X -> R^T X R, Y -> R^-1 Y R^-T) in exact arithmetic; only rounding differs. A diagonal
   R of powers of two changes no rounding at all, and a graded matrix D A D (A well conditioned) is handled by
   floating point as accurately as A. What costs digits is ill-conditioning that is NOT diagonal: near L12's tip a
   block of X spans 1e-13 .. 1e4 along directions that mix the coordinates, so sums add large and tiny terms. In the
   eigenbasis U of the Nesterov-Todd scaling matrix W (W Y W = X) one has U^T X U = Om (U^T Y U) Om with Om diagonal:
   X and Y become diagonal scalings of one matrix V, whose eigenvalues are those of (XY)^1/2 (all ~ mu^1/2 at a
   central point). So in that basis the conditioning that rounding sees is V's, i.e. centrality only. At a central
   point W = X / mu^1/2 and U is simply X's eigenbasis. U is orthogonal, so the rotation itself loses nothing
   (|U| = |U^-1| = 1); it is computed and applied in __float128 and rounded once to double-double.

   Modes (all files little endian; cache and solution layouts as in ddverify4.c / sdpa_io.cpp of my sdpa-dd copy):
     ddrotate basis SOL BASIS [THREADS]          U per SDP block from the solution (DDROT_FROM = nt (default) | x | y),
                                                  eigenvectors as columns, by decreasing eigenvalue of X' = U^T X U;
                                                  prints the equilibrated condition numbers of X and Y before and after
     ddrotate data  CACHE BASIS OUT [THREADS]    every space's blocks F -> U^T F U (C = -F_0 included; LP untouched);
                                                  same layout and offsets (dense blocks only)
     ddrotate sol   SOL BASIS OUT fwd|back [THREADS]  xMat, yMat -> U^T M U (fwd) or U M U^T (back); xVec, LP unchanged
   Basis file: the 16 bytes "SDPADD-BASIS-Q1\n", int64 nsdp, int64 sizes, then per block n*n __float128 (column-major).
   Build: gcc -O2 -fopenmp ddrotate.c -lquadmath -lm -o ddrotate */
#define _GNU_SOURCE
#include <fcntl.h>
#include <math.h>
#include <omp.h>
#include <quadmath.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

typedef __float128 q;
typedef struct { double h, l; } dd;
#define Q(v) ((q)(v).h + (q)(v).l)
static inline dd toDD(q v) {
  dd r;
  r.h = (double)v;
  r.l = (double)(v - (q)r.h);
  return r;
}
static const char BMAGIC[17] = "SDPADD-BASIS-Q1\n"; /* 16 bytes used, no NUL */

static void *xmalloc(size_t n) {
  void *p = malloc(n ? n : 1);
  if (!p) { fprintf(stderr, "ddrotate: out of memory (%zu bytes)\n", n); exit(1); }
  return p;
}
static void pr(int fd, void *buf, size_t n, off_t off, const char *what) {
  char *b = buf;
  while (n) {
    ssize_t r = pread(fd, b, n, off);
    if (r <= 0) { fprintf(stderr, "ddrotate: short read (%s) at %lld\n", what, (long long)off); exit(1); }
    b += r, n -= (size_t)r, off += r;
  }
}
static void pw(int fd, const void *buf, size_t n, off_t off, const char *what) {
  const char *b = buf;
  while (n) {
    ssize_t r = pwrite(fd, b, n, off);
    if (r <= 0) { fprintf(stderr, "ddrotate: short write (%s) at %lld\n", what, (long long)off); exit(1); }
    b += r, n -= (size_t)r, off += r;
  }
}

/* ---- linear algebra in __float128, n x n column-major ---- */

/* out = R^T F R (F symmetric, both triangles; out exactly symmetric: the upper triangle computed, mirrored); T: n*n work */
static void congr(int n, const q *F, const q *R, q *T, q *out) {
  for (int k = 0; k < n; k++) {
    q *tk = T + (size_t)n * k;
    for (int i = 0; i < n; i++) tk[i] = 0;
    for (int j = 0; j < n; j++) {
      const q r = R[j + (size_t)n * k];
      if (r == 0) continue;
      const q *fj = F + (size_t)n * j;
      for (int i = 0; i < n; i++) tk[i] += fj[i] * r;
    }
  }
  for (int l = 0; l < n; l++)
    for (int k = 0; k <= l; k++) {
      const q *rk = R + (size_t)n * k, *tl = T + (size_t)n * l;
      q s = 0;
      for (int i = 0; i < n; i++) s += rk[i] * tl[i];
      out[k + (size_t)n * l] = out[l + (size_t)n * k] = s;
    }
}
/* A -> (A + A^T) / 2 in place; returns the largest |A_ij - A_ji| before */
static q symmetrize(int n, q *A) {
  q mx = 0;
  for (int j = 0; j < n; j++)
    for (int i = 0; i < j; i++) {
      const q a = A[i + (size_t)n * j], b = A[j + (size_t)n * i], e = fabsq(a - b);
      if (e > mx) mx = e;
      A[i + (size_t)n * j] = A[j + (size_t)n * i] = (a + b) / 2;
    }
  return mx;
}
static void transpose(int n, const q *A, q *B) {
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++) B[j + (size_t)n * i] = A[i + (size_t)n * j];
}
/* C = A B */
static void matmul(int n, const q *A, const q *B, q *C) {
  for (int k = 0; k < n; k++) {
    q *ck = C + (size_t)n * k;
    for (int i = 0; i < n; i++) ck[i] = 0;
    for (int j = 0; j < n; j++) {
      const q b = B[j + (size_t)n * k];
      if (b == 0) continue;
      const q *aj = A + (size_t)n * j;
      for (int i = 0; i < n; i++) ck[i] += aj[i] * b;
    }
  }
}

/* cyclic Jacobi: A (symmetric, overwritten; its diagonal ends as the eigenvalues), V = eigenvectors as columns.
   A pair is rotated while |a_pq| > tol sqrt|a_pp a_qq| (the relative criterion: accurate eigenvalues for graded
   positive definite matrices). Returns the sweeps used, -1 if maxsweep did not suffice. */
static int jacobi(int n, q *A, q *V, q tol, int maxsweep) {
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++) V[i + (size_t)n * j] = (i == j);
  for (int sweep = 1; sweep <= maxsweep; sweep++) {
    long rot = 0;
    for (int p = 0; p < n - 1; p++)
      for (int r = p + 1; r < n; r++) {
        const q apq = A[p + (size_t)n * r];
        if (apq == 0) continue;
        const q app = A[p + (size_t)n * p], arr = A[r + (size_t)n * r];
        if (fabsq(apq) <= tol * sqrtq(fabsq(app * arr))) continue;
        rot++;
        const q theta = (arr - app) / (2 * apq);
        q t = 1 / (fabsq(theta) + sqrtq(theta * theta + 1));
        if (theta < 0) t = -t;
        const q c = 1 / sqrtq(t * t + 1), s = t * c;
        for (int k = 0; k < n; k++) {
          if (k == p || k == r) continue;
          const q akp = A[k + (size_t)n * p], akr = A[k + (size_t)n * r];
          const q np = c * akp - s * akr, nr = s * akp + c * akr;
          A[k + (size_t)n * p] = A[p + (size_t)n * k] = np;
          A[k + (size_t)n * r] = A[r + (size_t)n * k] = nr;
        }
        A[p + (size_t)n * p] = app - t * apq;
        A[r + (size_t)n * r] = arr + t * apq;
        A[p + (size_t)n * r] = A[r + (size_t)n * p] = 0;
        for (int k = 0; k < n; k++) {
          const q vkp = V[k + (size_t)n * p], vkr = V[k + (size_t)n * r];
          V[k + (size_t)n * p] = c * vkp - s * vkr;
          V[k + (size_t)n * r] = s * vkp + c * vkr;
        }
      }
    if (!rot) return sweep;
  }
  return -1;
}
/* eigenvalues in lam (decreasing), eigenvectors in V (columns, same order); A preserved; W: n*n work */
static int eig(int n, const q *A, q *lam, q *V, q *W) {
  memcpy(W, A, sizeof(q) * (size_t)n * n);
  q *U = xmalloc(sizeof(q) * (size_t)n * n);
  const int sw = jacobi(n, W, U, (q)1e-33, 60);
  int *ord = xmalloc(sizeof(int) * n);
  for (int i = 0; i < n; i++) ord[i] = i;
  for (int i = 1; i < n; i++) { /* insertion sort, decreasing */
    const int o = ord[i];
    int j = i;
    while (j > 0 && W[ord[j - 1] + (size_t)n * ord[j - 1]] < W[o + (size_t)n * o]) ord[j] = ord[j - 1], j--;
    ord[j] = o;
  }
  for (int i = 0; i < n; i++) {
    lam[i] = W[ord[i] + (size_t)n * ord[i]];
    memcpy(V + (size_t)n * i, U + (size_t)n * ord[i], sizeof(q) * n);
  }
  free(U), free(ord);
  return sw;
}
/* condition number of D^-1/2 A D^-1/2 (D = diag A): the conditioning rounding sees, diagonal scalings left out.
   Returns -1 when A is not positive definite on its diagonal or the scaled matrix is not. */
static q kappa_eq(int n, const q *A) {
  q *B = xmalloc(sizeof(q) * (size_t)n * n), *V = xmalloc(sizeof(q) * (size_t)n * n), *W = xmalloc(sizeof(q) * (size_t)n * n),
    *lam = xmalloc(sizeof(q) * n), *d = xmalloc(sizeof(q) * n), res;
  int ok = 1;
  for (int i = 0; i < n; i++) {
    const q a = A[i + (size_t)n * i];
    if (!(a > 0)) ok = 0;
    d[i] = ok ? 1 / sqrtq(a) : 1;
  }
  for (int j = 0; j < n; j++)
    for (int i = 0; i < n; i++) B[i + (size_t)n * j] = A[i + (size_t)n * j] * d[i] * d[j];
  eig(n, B, lam, V, W);
  res = (ok && lam[n - 1] > 0) ? lam[0] / lam[n - 1] : -1;
  free(B), free(V), free(W), free(lam), free(d);
  return res;
}
/* plain condition number (largest / smallest eigenvalue), -1 if not positive definite */
static q kappa(int n, const q *A) {
  q *V = xmalloc(sizeof(q) * (size_t)n * n), *W = xmalloc(sizeof(q) * (size_t)n * n), *lam = xmalloc(sizeof(q) * n), res;
  eig(n, A, lam, V, W);
  res = lam[n - 1] > 0 ? lam[0] / lam[n - 1] : -1;
  free(V), free(W), free(lam);
  return res;
}

/* ---- files ---- */

typedef struct {
  long long m, nsdp, nlp, sumnn, *bs, *boff;
} Sizes;

static void sizes_init(Sizes *S, long long m, long long nsdp, long long nlp, const long long *bs) {
  S->m = m, S->nsdp = nsdp, S->nlp = nlp;
  S->bs = xmalloc(8 * (nsdp + 1)), S->boff = xmalloc(8 * (nsdp + 1));
  S->sumnn = 0;
  for (long long l = 0; l < nsdp; l++) S->bs[l] = bs[l], S->boff[l] = S->sumnn, S->sumnn += bs[l] * bs[l];
}

typedef struct {
  Sizes S;
  dd *xv, *Xd, *Yd;
} Sol;

static void sol_read(const char *path, Sol *s) {
  const int fd = open(path, O_RDONLY);
  if (fd < 0) { perror(path); exit(1); }
  char magic[16];
  long long head[3];
  pr(fd, magic, 16, 0, "solution magic");
  if (memcmp(magic, "SDPADD-SOL-1\n\0\0", 16)) { fprintf(stderr, "ddrotate: %s is not a solution dump\n", path); exit(1); }
  pr(fd, head, 24, 16, "solution head");
  long long *bs = xmalloc(8 * (head[1] + 1));
  pr(fd, bs, 8 * head[1], 40, "solution sizes");
  sizes_init(&s->S, head[0], head[1], head[2], bs);
  free(bs);
  const long long tot = s->S.sumnn + s->S.nlp;
  s->xv = xmalloc(16 * s->S.m), s->Xd = xmalloc(16 * tot), s->Yd = xmalloc(16 * tot);
  off_t off = 40 + 8 * s->S.nsdp;
  pr(fd, s->xv, 16 * s->S.m, off, "xVec"), off += 16 * s->S.m;
  pr(fd, s->Xd, 16 * tot, off, "xMat"), off += 16 * tot;
  pr(fd, s->Yd, 16 * tot, off, "yMat"), off += 16 * tot;
  struct stat st;
  fstat(fd, &st);
  if (st.st_size != off) { fprintf(stderr, "ddrotate: %s has %lld bytes, expected %lld\n", path, (long long)st.st_size, (long long)off); exit(1); }
  close(fd);
}
static void sol_write(const char *path, const Sol *s) {
  char tmp[4096];
  snprintf(tmp, sizeof tmp, "%s.tmp", path);
  const int fd = open(tmp, O_WRONLY | O_CREAT | O_TRUNC, 0644);
  if (fd < 0) { perror(tmp); exit(1); }
  long long head[3] = {s->S.m, s->S.nsdp, s->S.nlp};
  const long long tot = s->S.sumnn + s->S.nlp;
  pw(fd, "SDPADD-SOL-1\n\0\0", 16, 0, "magic");
  pw(fd, head, 24, 16, "head");
  pw(fd, s->S.bs, 8 * s->S.nsdp, 40, "sizes");
  off_t off = 40 + 8 * s->S.nsdp;
  pw(fd, s->xv, 16 * s->S.m, off, "xVec"), off += 16 * s->S.m;
  pw(fd, s->Xd, 16 * tot, off, "xMat"), off += 16 * tot;
  pw(fd, s->Yd, 16 * tot, off, "yMat");
  if (fsync(fd) || close(fd) || rename(tmp, path)) { perror(path); exit(1); }
}
static q *basis_read(const char *path, const Sizes *S) {
  const int fd = open(path, O_RDONLY);
  if (fd < 0) { perror(path); exit(1); }
  char magic[16];
  long long nsdp;
  pr(fd, magic, 16, 0, "basis magic");
  if (memcmp(magic, BMAGIC, 16)) { fprintf(stderr, "ddrotate: %s is not a basis file\n", path); exit(1); }
  pr(fd, &nsdp, 8, 16, "basis head");
  if (nsdp != S->nsdp) { fprintf(stderr, "ddrotate: the basis has %lld blocks, the problem %lld\n", nsdp, S->nsdp); exit(1); }
  long long *bs = xmalloc(8 * (nsdp + 1));
  pr(fd, bs, 8 * nsdp, 24, "basis sizes");
  if (memcmp(bs, S->bs, 8 * nsdp)) { fprintf(stderr, "ddrotate: the basis's block sizes differ from the problem's\n"); exit(1); }
  free(bs);
  q *U = xmalloc(sizeof(q) * S->sumnn);
  pr(fd, U, sizeof(q) * S->sumnn, 24 + 8 * nsdp, "basis data");
  close(fd);
  return U;
}

/* ---- modes ---- */

static int mode_basis(int argc, char **argv) {
  if (argc < 4) { fprintf(stderr, "usage: ddrotate basis SOL BASIS [THREADS]\n"); return 2; }
  if (argc > 4) omp_set_num_threads(atoi(argv[4]));
  const char *from = getenv("DDROT_FROM") ? getenv("DDROT_FROM") : "nt";
  if (strcmp(from, "nt") && strcmp(from, "x") && strcmp(from, "y")) { fprintf(stderr, "ddrotate: DDROT_FROM must be nt, x or y\n"); return 2; }
  Sol s;
  sol_read(argv[2], &s);
  const Sizes *S = &s.S;
  q *U = xmalloc(sizeof(q) * S->sumnn);
  q *kx0 = xmalloc(sizeof(q) * S->nsdp), *ky0 = xmalloc(sizeof(q) * S->nsdp), *kx1 = xmalloc(sizeof(q) * S->nsdp),
    *ky1 = xmalloc(sizeof(q) * S->nsdp), *kX = xmalloc(sizeof(q) * S->nsdp), *kV = xmalloc(sizeof(q) * S->nsdp);
  q *asx = xmalloc(sizeof(q) * S->nsdp), *asy = xmalloc(sizeof(q) * S->nsdp);
  int *sweeps = xmalloc(sizeof(int) * S->nsdp);
  const double t0 = omp_get_wtime();
  /* largest blocks first */
  long long *ord = xmalloc(8 * (S->nsdp + 1));
  for (long long l = 0; l < S->nsdp; l++) ord[l] = l;
  for (long long i = 1; i < S->nsdp; i++) {
    const long long o = ord[i];
    long long j = i;
    while (j > 0 && S->bs[ord[j - 1]] < S->bs[o]) ord[j] = ord[j - 1], j--;
    ord[j] = o;
  }
#pragma omp parallel for schedule(dynamic, 1)
  for (long long z = 0; z < S->nsdp; z++) {
    const long long l = ord[z];
    const int n = (int)S->bs[l];
    const size_t nn = (size_t)n * n;
    q *X = xmalloc(sizeof(q) * nn), *Y = xmalloc(sizeof(q) * nn), *A = xmalloc(sizeof(q) * nn), *B = xmalloc(sizeof(q) * nn),
      *C = xmalloc(sizeof(q) * nn), *V = xmalloc(sizeof(q) * nn), *W = xmalloc(sizeof(q) * nn), *lam = xmalloc(sizeof(q) * n);
    for (size_t i = 0; i < nn; i++) X[i] = Q(s.Xd[S->boff[l] + i]), Y[i] = Q(s.Yd[S->boff[l] + i]);
    asx[l] = symmetrize(n, X), asy[l] = symmetrize(n, Y);
    kx0[l] = kappa_eq(n, X), ky0[l] = kappa_eq(n, Y), kX[l] = kappa(n, X);
    if (!strcmp(from, "x")) sweeps[l] = eig(n, X, lam, V, W);
    else if (!strcmp(from, "y")) sweeps[l] = eig(n, Y, lam, V, W);
    else {
      /* W = X^1/2 (X^1/2 Y X^1/2)^-1/2 X^1/2, then its eigenvectors */
      sweeps[l] = eig(n, X, lam, V, W);
      for (int k = 0; k < n; k++) { /* A = V diag(sqrt lam) V^T = X^1/2 */
        const q sl = lam[k] > 0 ? sqrtq(lam[k]) : 0;
        for (int i = 0; i < n; i++) B[i + (size_t)n * k] = V[i + (size_t)n * k] * sl;
      }
      transpose(n, V, C);
      matmul(n, B, C, A);
      for (int j = 0; j < n; j++) /* symmetrize X^1/2 */
        for (int i = 0; i < j; i++) A[i + (size_t)n * j] = A[j + (size_t)n * i] = (A[i + (size_t)n * j] + A[j + (size_t)n * i]) / 2;
      congr(n, Y, A, W, B); /* B = X^1/2 Y X^1/2 */
      eig(n, B, lam, V, W);
      for (int k = 0; k < n; k++) { /* B = M^-1/2 = V diag(lam^-1/2) V^T */
        const q sl = lam[k] > 0 ? 1 / sqrtq(lam[k]) : 0;
        for (int i = 0; i < n; i++) C[i + (size_t)n * k] = V[i + (size_t)n * k] * sl;
      }
      transpose(n, V, W);
      matmul(n, C, W, B);
      congr(n, B, A, W, C); /* C = X^1/2 M^-1/2 X^1/2 = W_nt (A symmetric) */
      eig(n, C, lam, V, W);
    }
    /* order the columns by decreasing diagonal of U^T X U */
    congr(n, X, V, W, A);
    {
      int *o = xmalloc(sizeof(int) * n);
      for (int i = 0; i < n; i++) o[i] = i;
      for (int i = 1; i < n; i++) {
        const int t = o[i];
        int j = i;
        while (j > 0 && A[o[j - 1] + (size_t)n * o[j - 1]] < A[t + (size_t)n * t]) o[j] = o[j - 1], j--;
        o[j] = t;
      }
      for (int i = 0; i < n; i++) memcpy(B + (size_t)n * i, V + (size_t)n * o[i], sizeof(q) * n);
      memcpy(V, B, sizeof(q) * nn);
      free(o);
    }
    memcpy(U + S->boff[l], V, sizeof(q) * nn);
    congr(n, X, V, W, A), congr(n, Y, V, W, B);
    kx1[l] = kappa_eq(n, A), ky1[l] = kappa_eq(n, B);
    /* V of the pair: Om^-1/2 X' Om^-1/2 with Om = (diag X' / diag Y')^1/2; its plain condition number */
    for (int j = 0; j < n; j++)
      for (int i = 0; i < n; i++) {
        const q oi = sqrtq(sqrtq(A[i + (size_t)n * i] / B[i + (size_t)n * i])), oj = sqrtq(sqrtq(A[j + (size_t)n * j] / B[j + (size_t)n * j]));
        C[i + (size_t)n * j] = A[i + (size_t)n * j] / (oi * oj);
      }
    kV[l] = kappa(n, C);
    free(X), free(Y), free(A), free(B), free(C), free(V), free(W), free(lam);
  }
  const double t1 = omp_get_wtime();
  /* write */
  {
    char tmp[4096];
    snprintf(tmp, sizeof tmp, "%s.tmp", argv[3]);
    const int fd = open(tmp, O_WRONLY | O_CREAT | O_TRUNC, 0644);
    if (fd < 0) { perror(tmp); return 1; }
    pw(fd, BMAGIC, 16, 0, "magic");
    pw(fd, &S->nsdp, 8, 16, "head");
    pw(fd, S->bs, 8 * S->nsdp, 24, "sizes");
    pw(fd, U, sizeof(q) * S->sumnn, 24 + 8 * S->nsdp, "basis");
    if (fsync(fd) || close(fd) || rename(tmp, argv[3])) { perror(argv[3]); return 1; }
  }
  /* report: the largest of each over the blocks, and the blocks where they are */
  q m_x0 = 0, m_y0 = 0, m_x1 = 0, m_y1 = 0, m_X = 0, m_V = 0;
  long long b_x0 = -1, b_y0 = -1, b_x1 = -1, b_y1 = -1, b_X = -1, b_V = -1, notpd = 0;
  q m_asx = 0, m_asy = 0;
  for (long long l = 0; l < S->nsdp; l++) m_asx = asx[l] > m_asx ? asx[l] : m_asx, m_asy = asy[l] > m_asy ? asy[l] : m_asy;
  int msw = 0;
  for (long long l = 0; l < S->nsdp; l++) {
#define UPD(v, mx, b) if ((v) < 0) notpd++; else if ((v) > mx) mx = (v), b = l;
    UPD(kx0[l], m_x0, b_x0) UPD(ky0[l], m_y0, b_y0) UPD(kx1[l], m_x1, b_x1) UPD(ky1[l], m_y1, b_y1) UPD(kX[l], m_X, b_X) UPD(kV[l], m_V, b_V)
    if (sweeps[l] < 0) msw = -1;
    else if (msw >= 0 && sweeps[l] > msw) msw = sweeps[l];
  }
  printf("ddrotate basis: from %s, %lld SDP blocks (sum n^2 %lld), %d threads, %.1f s; Jacobi sweeps at most %d%s; %lld values not positive definite\n", from,
         S->nsdp, S->sumnn, omp_get_max_threads(), t1 - t0, msw, msw < 0 ? " (NOT CONVERGED somewhere)" : "", notpd);
  printf("  asymmetry of the given matrices (removed):   X %.3e   Y %.3e\n", (double)m_asx, (double)m_asy);
  printf("  condition number of X (plain):                      %.3e (block %lld)\n", (double)m_X, b_X + 1);
  printf("  equilibrated condition numbers, as given:   X %.3e (block %lld)   Y %.3e (block %lld)\n", (double)m_x0, b_x0 + 1, (double)m_y0, b_y0 + 1);
  printf("  equilibrated condition numbers, rotated:    X %.3e (block %lld)   Y %.3e (block %lld)\n", (double)m_x1, b_x1 + 1, (double)m_y1, b_y1 + 1);
  printf("  condition number of the pair's V (centrality):    %.3e (block %lld)\n", (double)m_V, b_V + 1);
  if (getenv("DDROT_TABLE")) {
    printf("  block n kappa(X) keq(X) keq(Y) keq(X') keq(Y') kappa(V)\n");
    for (long long l = 0; l < S->nsdp; l++)
      printf("  %lld %lld %.2e %.2e %.2e %.2e %.2e %.2e\n", l + 1, S->bs[l], (double)kX[l], (double)kx0[l], (double)ky0[l], (double)kx1[l], (double)ky1[l], (double)kV[l]);
  }
  return 0;
}

static int mode_sol(int argc, char **argv) {
  if (argc < 6 || (strcmp(argv[5], "fwd") && strcmp(argv[5], "back"))) { fprintf(stderr, "usage: ddrotate sol SOL BASIS OUT fwd|back [THREADS]\n"); return 2; }
  if (argc > 6) omp_set_num_threads(atoi(argv[6]));
  const int back = !strcmp(argv[5], "back");
  Sol s;
  sol_read(argv[2], &s);
  const Sizes *S = &s.S;
  q *U = basis_read(argv[3], S), asym[2] = {0, 0};
#pragma omp parallel for schedule(dynamic, 1)
  for (long long l = 0; l < S->nsdp; l++) {
    const int n = (int)S->bs[l];
    const size_t nn = (size_t)n * n;
    q *R = xmalloc(sizeof(q) * nn), *F = xmalloc(sizeof(q) * nn), *T = xmalloc(sizeof(q) * nn), *O = xmalloc(sizeof(q) * nn);
    if (back) transpose(n, U + S->boff[l], R);
    else memcpy(R, U + S->boff[l], sizeof(q) * nn);
    for (int w = 0; w < 2; w++) {
      dd *M = (w == 0 ? s.Xd : s.Yd) + S->boff[l];
      for (size_t i = 0; i < nn; i++) F[i] = Q(M[i]);
      const q a = symmetrize(n, F);
#pragma omp critical
      if (a > asym[w]) asym[w] = a;
      congr(n, F, R, T, O);
      for (size_t i = 0; i < nn; i++) M[i] = toDD(O[i]);
    }
    free(R), free(F), free(T), free(O);
  }
  sol_write(argv[4], &s);
  printf("ddrotate sol: %s -> %s (%s), %lld blocks; asymmetry removed: xMat %.3e, yMat %.3e\n", argv[2], argv[4], argv[5], S->nsdp, (double)asym[0],
         (double)asym[1]);
  return 0;
}

static int mode_data(int argc, char **argv) {
  if (argc < 5) { fprintf(stderr, "usage: ddrotate data CACHE BASIS OUT [THREADS]\n"); return 2; }
  if (argc > 5) omp_set_num_threads(atoi(argv[5]));
  const int cfd = open(argv[2], O_RDONLY);
  if (cfd < 0) { perror(argv[2]); return 1; }
  char magic[16];
  long long head[3];
  pr(cfd, magic, 16, 0, "cache magic");
  if (memcmp(magic, "SDPADD-CACHE-1\n", 16)) { fprintf(stderr, "ddrotate: %s is not a data cache\n", argv[2]); return 1; }
  pr(cfd, head, 24, 16, "cache head");
  const long long m = head[0], nsdp = head[1], nlp = head[2];
  long long *bs = xmalloc(8 * (nsdp + 1));
  pr(cfd, bs, 8 * nsdp, 40, "block sizes");
  Sizes S;
  sizes_init(&S, m, nsdp, nlp, bs);
  long long *doff = xmalloc(8 * (size_t)(m + 1) * nsdp), hdr_end, data_bytes = 0, min_off = -1;
  {
    off_t off = 40 + 8 * nsdp;
    for (long long s = 0; s <= m; s++) {
      long long cnt[2];
      pr(cfd, cnt, 16, off, "space counts"), off += 16;
      if (cnt[0] < 0 || cnt[0] > nsdp || cnt[1] < 0 || cnt[1] > nlp) { fprintf(stderr, "ddrotate: bad counts in space %lld\n", s); return 1; }
      long long *idx = xmalloc(8 * (cnt[0] + 1)), *rec = xmalloc(32 * (cnt[0] + 1));
      pr(cfd, idx, 8 * cnt[0], off, "block index"), off += 8 * cnt[0];
      pr(cfd, rec, 32 * cnt[0], off, "block records"), off += 32 * cnt[0];
      off += 24 * cnt[1]; /* LP index and values: copied with the head */
      for (long long l = 0; l < nsdp; l++) doff[s * nsdp + l] = -1;
      for (long long i = 0; i < cnt[0]; i++) {
        const long long l = idx[i];
        if (l < 0 || l >= nsdp || rec[4 * i] != 1 || rec[4 * i + 1] != bs[l] * bs[l]) {
          fprintf(stderr, "ddrotate: space %lld block %lld is not stored dense (type %lld, count %lld): not handled\n", s, l, rec[4 * i], rec[4 * i + 1]);
          return 1;
        }
        doff[s * nsdp + l] = rec[4 * i + 3];
        data_bytes += 16 * bs[l] * bs[l];
        if (min_off < 0 || rec[4 * i + 3] < min_off) min_off = rec[4 * i + 3];
      }
      free(idx), free(rec);
    }
    hdr_end = off;
  }
  struct stat st;
  fstat(cfd, &st);
  if (min_off != hdr_end || hdr_end + data_bytes != st.st_size) {
    fprintf(stderr, "ddrotate: the data are not packed after the head (head ends %lld, first data %lld, data %lld, file %lld)\n", hdr_end, min_off, data_bytes,
            (long long)st.st_size);
    return 1;
  }
  q *U = basis_read(argv[3], &S);
  char tmp[4096];
  snprintf(tmp, sizeof tmp, "%s.tmp", argv[4]);
  const int ofd = open(tmp, O_WRONLY | O_CREAT | O_TRUNC, 0644);
  if (ofd < 0) { perror(tmp); return 1; }
  if (ftruncate(ofd, st.st_size)) { perror("ftruncate"); return 1; }
  {
    char *h = xmalloc(hdr_end);
    pr(cfd, h, hdr_end, 0, "head");
    pw(ofd, h, hdr_end, 0, "head");
    free(h);
  }
  const double t0 = omp_get_wtime();
  long long done = 0;
  q maxasym = 0;
#pragma omp parallel
  {
    dd *in = xmalloc(16 * (S.sumnn ? S.sumnn : 1)), *out = xmalloc(16 * (S.sumnn ? S.sumnn : 1));
    long long mx = 0;
    for (long long l = 0; l < nsdp; l++) if (bs[l] > mx) mx = bs[l];
    q *F = xmalloc(sizeof(q) * mx * mx), *T = xmalloc(sizeof(q) * mx * mx), *O = xmalloc(sizeof(q) * mx * mx), asym = 0;
#pragma omp for schedule(dynamic, 1)
    for (long long s = 0; s <= m; s++) {
      int contig = nsdp > 0;
      for (long long l = 0; contig && l < nsdp; l++) contig = doff[s * nsdp + l] >= 0 && doff[s * nsdp + l] - doff[s * nsdp] == 16 * S.boff[l];
      if (contig) pr(cfd, in, 16 * S.sumnn, doff[s * nsdp], "matrix data");
      for (long long l = 0; l < nsdp; l++) {
        if (doff[s * nsdp + l] < 0) continue;
        const int n = (int)bs[l];
        const size_t nn = (size_t)n * n;
        dd *bi = in + S.boff[l], *bo = out + S.boff[l];
        if (!contig) pr(cfd, bi, 16 * nn, doff[s * nsdp + l], "block data");
        for (size_t i = 0; i < nn; i++) F[i] = Q(bi[i]);
        const q e = symmetrize(n, F);
        if (e > asym) asym = e;
        congr(n, F, U + S.boff[l], T, O);
        for (size_t i = 0; i < nn; i++) bo[i] = toDD(O[i]);
        if (!contig) pw(ofd, bo, 16 * nn, doff[s * nsdp + l], "block data");
      }
      if (contig) pw(ofd, out, 16 * S.sumnn, doff[s * nsdp], "matrix data");
      long long d;
#pragma omp atomic capture
      d = ++done;
      if (d % 200 == 0 || d == m + 1) {
#pragma omp critical
        { printf("  %lld of %lld spaces, %.0f s\n", d, m + 1, omp_get_wtime() - t0); fflush(stdout); }
      }
    }
#pragma omp critical
    if (asym > maxasym) maxasym = asym;
    free(in), free(out), free(F), free(T), free(O);
  }
  if (fsync(ofd) || close(ofd) || rename(tmp, argv[4])) { perror(argv[4]); return 1; }
  close(cfd);
  printf("ddrotate data: %s -> %s, m %lld, %lld SDP blocks, %lld LP; %.1f s; largest asymmetry of the input (removed) %.3e\n", argv[2], argv[4], m, nsdp, nlp,
         omp_get_wtime() - t0, (double)maxasym);
  return 0;
}

int main(int argc, char **argv) {
  if (argc >= 2 && !strcmp(argv[1], "basis")) return mode_basis(argc, argv);
  if (argc >= 2 && !strcmp(argv[1], "sol")) return mode_sol(argc, argv);
  if (argc >= 2 && !strcmp(argv[1], "data")) return mode_data(argc, argv);
  fprintf(stderr, "usage: ddrotate basis SOL BASIS [THREADS] | data CACHE BASIS OUT [THREADS] | sol SOL BASIS OUT fwd|back [THREADS]\n");
  return 2;
}
