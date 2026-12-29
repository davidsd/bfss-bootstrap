/* 2026-11-26: high-precision pieces of kexport.py (the numerical map of the affine space), in __float128
   (113-bit mantissa) with OpenMP. The reduced SDP at SU(3) L10 moves by 5e-3 when its affine map is off the exact
   affine space by ~1e-11 (a double QR basis); the map is refined with residuals computed here, and the final SDPA
   entries are accumulated here from the refined map (Y = hi + lo, two doubles per entry).

   mode res:  hpmap res IN OUT THREADS
     IN:  int64 K, int64 c, K*c doubles hi, K*c doubles lo (row-major K x c), int64 m, int64 nnz,
          nnz x (int32 row, int32 key, double vhi, double vlo), m doubles rhs (column 0 only)
     OUT: m*c doubles: sum_k v Y[k][j] - [j == 0] rhs[row] (v = vhi + vlo), rounded from __float128
   mode sdpa: hpmap sdpa IN OUT THREADS
     IN:  int64 K, int64 c, hi, lo as above, int64 nblocks, then per block: int64 n, int64 nrec,
          nrec x (int32 lo, int32 hi, int32 key, int32 pad, double vhi, double vlo)
     OUT: SDPA entry lines for every block (numbered 1..nblocks) and matrix j = 0..c-1 (j = 0 negated: X = sum_j F_j
          z_j - F_0), the block congruence-scaled by powers of two from its diagonal magnitudes, 30 significant digits;
          exact zeros skipped. Block sizes are those of IN (the header is written by the caller).
   hpmap3 (2026-11-29): mode sdpa also writes the same matrices as sdpa-dd's binary data cache (the su3
   copy's SDPA_DATA_CACHE: layout in its sdpa_io.cpp) when the file IN.wantcache exists: OUT.ddcache, every block of
   every matrix dense (double-double from the __float128 sums), blocks of one row as LP entries, C = the matrix the
   reader would make of matrix 0 (minus the text's values). SU(3) L12 is 2.57e9 entries: 130 GB of text that the solver
   reads at 15 MB/s; the cache is 83 GB read in threads. */
/* hpmap4 (2026-11-29): mode sdpa takes the blocks one after the other and puts all the threads inside a
   block. hpmap3 gave each thread a whole block, so its wall time was bound by the heaviest block whatever the thread
   count: at SU(3) L12 one block of 239 rows holds 9.7e7 of the 3.06e9 records, 132 min on one thread against 70 min for
   total / 64 threads (the export 56144441). Here a block's matrix entries are shared out to the threads in contiguous
   ranges of equal record counts, and each entry's records are added by one thread in the order of the file: the sums,
   the text lines of a block and the cache are those of hpmap3, bit for bit. The cache and the text of a block are
   written by threads over the matrices j. The records are read in parallel (pread per block): on a file with 16
   Lustre stripes that is 16 times one stream. HPMAP_NOTEXT=1: no text (OUT is created empty), the cache only.
   Build: gcc -O2 -fopenmp -mavx2 -mfma -ffp-contract=off hpmap4.c -lquadmath -lm -o hpmap4 */
/* hpmap3's sums F[e][j] = sum over the entry's records of v * Y[key][j] are made in double-double with AVX2 (v and Y are
   double-doubles; the running sum is an unnormalised pair: the high word by an exact two_sum, the errors and low
   parts in the low word, normalised at the end): about 10 times faster than the __float128 loop of hpmap (SU(3) L12:
   5.6e12 products), with an error of the order of (number of terms) x 2^-104 of the sum of the terms' magnitudes
   (hpmap: 2^-113 a term). Used only with HPMAP_DD=1; the default is hpmap's __float128 loop.
   Build: gcc -O2 -fopenmp -mavx2 -mfma -ffp-contract=off hpmap3.c -lquadmath -lm -o hpmap3 */
#include <fcntl.h>
#include <immintrin.h>
#include <unistd.h>
#include <math.h>
#include <omp.h>
#include <quadmath.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef __float128 q;

static void pw(int fd, const void *buf, size_t len, long long off) {
  const char *p = buf;
  while (len > 0) {
    ssize_t r = pwrite(fd, p, len > ((size_t)1 << 30) ? ((size_t)1 << 30) : len, (off_t)off);
    if (r <= 0) { perror("pwrite"); exit(1); }
    p += r, len -= (size_t)r, off += r;
  }
}

static void *xmalloc(size_t n) {
  void *p = malloc(n ? n : 1);
  if (!p) { fprintf(stderr, "out of memory (%zu bytes)\n", n); exit(1); }
  return p;
}
static void rd(void *p, size_t sz, size_t n, FILE *f) {
  if (fread(p, sz, n, f) != n) { fprintf(stderr, "short read\n"); exit(1); }
}

static double *Yhi = NULL, *Ylo = NULL; /* the map as it is in the file (mode sdpa's double-double sums) */

static q *readY(FILE *f, int64_t *K, int64_t *c, int keep) {
  rd(K, 8, 1, f); rd(c, 8, 1, f);
  size_t n = (size_t)(*K) * (size_t)(*c);
  double *hi = xmalloc(n * 8), *lo = xmalloc(n * 8);
  rd(hi, 8, n, f); rd(lo, 8, n, f);
  if (keep) { Yhi = hi, Ylo = lo; return NULL; }
  q *Y = xmalloc(n * sizeof(q));
  for (size_t i = 0; i < n; i++) Y[i] = (q)hi[i] + (q)lo[i];
  free(hi); free(lo);
  return Y;
}

/* (fh, fl)[j] += (vh, vl) * (yh, yl)[j], j < c: the running sums as unnormalised pairs */
static void dd_row_addmul(double *fh, double *fl, double vh, double vl, const double *yh, const double *yl, int64_t c) {
  const __m256d VH = _mm256_set1_pd(vh), VL = _mm256_set1_pd(vl);
  int64_t j = 0;
  for (; j + 4 <= c; j += 4) {
    const __m256d bh = _mm256_loadu_pd(yh + j), bl = _mm256_loadu_pd(yl + j);
    const __m256d h = _mm256_loadu_pd(fh + j), l = _mm256_loadu_pd(fl + j);
    const __m256d p = _mm256_mul_pd(VH, bh);
    const __m256d e = _mm256_fmsub_pd(VH, bh, p);
    const __m256d x = _mm256_add_pd(_mm256_mul_pd(VH, bl), _mm256_mul_pd(VL, bh));
    const __m256d s = _mm256_add_pd(h, p);
    const __m256d bb = _mm256_sub_pd(s, h);
    const __m256d es = _mm256_add_pd(_mm256_sub_pd(h, _mm256_sub_pd(s, bb)), _mm256_sub_pd(p, bb));
    _mm256_storeu_pd(fh + j, s);
    _mm256_storeu_pd(fl + j, _mm256_add_pd(l, _mm256_add_pd(es, _mm256_add_pd(e, x))));
  }
  for (; j < c; j++) {
    const double p = vh * yh[j], e = fma(vh, yh[j], -p), x = vh * yl[j] + vl * yh[j];
    const double s = fh[j] + p, bb = s - fh[j], es = (fh[j] - (s - bb)) + (p - bb);
    fl[j] = fl[j] + (es + (e + x));
    fh[j] = s;
  }
}

typedef struct { int32_t row, key; double vhi, vlo; } trip;
typedef struct { int32_t lo, hi, key, pad; double vhi, vlo; } rec;

static int cmp_trip(const void *a, const void *b) {
  const trip *x = a, *y = b;
  return x->row < y->row ? -1 : x->row > y->row;
}

int main(int argc, char **argv) {
  if (argc < 5) { fprintf(stderr, "usage: hpmap res|sdpa IN OUT THREADS\n"); return 2; }
  omp_set_num_threads(atoi(argv[4]));
  FILE *f = fopen(argv[2], "rb");
  if (!f) { perror(argv[2]); return 1; }
  int64_t K, c;
  /* the __float128 sums unless HPMAP_DD=1 (measured on SU(3) L11 against __float128: 5e-27 of a block's largest entry,
     up to 5e-15 of a cancelled entry; 3.9 s against 10.8 s) */
  const int quad = !(getenv("HPMAP_DD") != NULL && getenv("HPMAP_DD")[0] == '1');
  q *Y = readY(f, &K, &c, strcmp(argv[1], "sdpa") == 0 && !quad);
  if (!strcmp(argv[1], "res")) {
    int64_t m, nnz;
    rd(&m, 8, 1, f); rd(&nnz, 8, 1, f);
    trip *t = xmalloc(sizeof(trip) * nnz);
    rd(t, sizeof(trip), nnz, f);
    double *rhs = xmalloc(8 * m);
    rd(rhs, 8, m, f);
    fclose(f);
    qsort(t, nnz, sizeof(trip), cmp_trip);
    int64_t *start = xmalloc(8 * (m + 1));
    for (int64_t i = 0, r = 0; r <= m; r++) {
      while (i < nnz && t[i].row < r) i++;
      start[r] = i;
    }
    double *out = xmalloc(8 * m * c);
#pragma omp parallel
    {
      q *acc = xmalloc(sizeof(q) * c);
#pragma omp for schedule(dynamic, 16)
      for (int64_t r = 0; r < m; r++) {
        for (int64_t j = 0; j < c; j++) acc[j] = 0;
        for (int64_t i = start[r]; i < start[r + 1]; i++) {
          const q v = (q)t[i].vhi + (q)t[i].vlo;
          const q *y = Y + (size_t)t[i].key * c;
          for (int64_t j = 0; j < c; j++) acc[j] += v * y[j];
        }
        acc[0] -= (q)rhs[r];
        for (int64_t j = 0; j < c; j++) out[r * c + j] = (double)acc[j];
      }
      free(acc);
    }
    FILE *o = fopen(argv[3], "wb");
    fwrite(out, 8, m * c, o);
    fclose(o);
    return 0;
  }
  if (strcmp(argv[1], "sdpa")) { fprintf(stderr, "unknown mode %s\n", argv[1]); return 2; }
  int64_t nb;
  rd(&nb, 8, 1, f);
  int64_t *bn = xmalloc(8 * nb), *bnr = xmalloc(8 * nb);
  rec **br = xmalloc(sizeof(rec *) * nb);
  {
    /* the block heads by a walk, then every block's records by its own pread */
    const double tr0 = omp_get_wtime();
    long long *roff = xmalloc(8 * (nb + 1)), off = ftello(f);
    const int rfd = fileno(f);
    for (int64_t b = 0; b < nb; b++) {
      long long hd[2];
      if (pread(rfd, hd, 16, off) != 16) { fprintf(stderr, "hpmap: short read (block head %lld)\n", (long long)b); return 1; }
      bn[b] = hd[0], bnr[b] = hd[1], roff[b] = off + 16, off += 16 + (long long)sizeof(rec) * hd[1];
    }
    int bad = 0;
#pragma omp parallel for schedule(dynamic, 1)
    for (int64_t b = 0; b < nb; b++) {
      br[b] = xmalloc(sizeof(rec) * (bnr[b] ? bnr[b] : 1));
      char *p = (char *)br[b];
      long long left = (long long)sizeof(rec) * bnr[b], o2 = roff[b];
      while (left > 0) {
        const ssize_t r = pread(rfd, p, left > (1LL << 30) ? (size_t)(1LL << 30) : (size_t)left, o2);
        if (r <= 0) {
#pragma omp atomic write
          bad = 1;
          break;
        }
        p += r, o2 += r, left -= r;
      }
    }
    if (bad) { fprintf(stderr, "hpmap: short read (records)\n"); return 1; }
    free(roff);
    long long tot = 0;
    for (int64_t b = 0; b < nb; b++) tot += bnr[b];
    fprintf(stderr, "hpmap4: %lld blocks, %lld records read in %.1f s; %d threads\n", (long long)nb, tot, omp_get_wtime() - tr0, omp_get_max_threads());
  }
  fclose(f);
  FILE *o = fopen(argv[3], "wb");
  if (!o) { perror(argv[3]); return 1; }
  /* the data cache, on request: head and index records now, the blocks' data as they are computed */
  int cfd = -1;
  long long m_c = c - 1, nsdp = 0, nlp = 0, sumnn = 0, rec_c = 0, idx0 = 0, data0 = 0;
  long long *sdpno = xmalloc(8 * (nb + 1)), *lpno = xmalloc(8 * (nb + 1)), *boff = xmalloc(8 * (nb + 1));
  {
    char mark[4096], cpath[4096];
    snprintf(mark, sizeof mark, "%s.wantcache", argv[2]);
    snprintf(cpath, sizeof cpath, "%s.ddcache", argv[3]);
    for (int64_t b = 0; b < nb; b++) {
      sdpno[b] = lpno[b] = -1;
      if (bn[b] >= 2) boff[nsdp] = 16 * sumnn, sdpno[b] = nsdp++, sumnn += bn[b] * bn[b];
      else lpno[b] = nlp++;
    }
    if (access(mark, F_OK) == 0) {
      cfd = open(cpath, O_CREAT | O_TRUNC | O_WRONLY, 0644);
      if (cfd < 0) { perror(cpath); return 1; }
      const char magic[16] = {'S', 'D', 'P', 'A', 'D', 'D', '-', 'C', 'A', 'C', 'H', 'E', '-', '1', '\n', 0};
      long long off = 0, head[3] = {m_c, nsdp, nlp};
      pw(cfd, magic, 16, off), off += 16;
      pw(cfd, head, 24, off), off += 24;
      for (int64_t b = 0; b < nb; b++)
        if (bn[b] >= 2) { long long v = bn[b]; pw(cfd, &v, 8, off), off += 8; }
      idx0 = off;
      rec_c = 16 + 8 * nsdp + 32 * nsdp + 8 * nlp + 16 * nlp; /* counts, SDP index, 4 per block, LP index, LP values */
      data0 = idx0 + (m_c + 1) * rec_c;
      long long *r = xmalloc(rec_c);
      for (long long s = 0; s <= m_c; s++) {
        long long *p = r;
        *p++ = nsdp, *p++ = nlp;
        for (long long l = 0; l < nsdp; l++) *p++ = l;
        for (int64_t b = 0; b < nb; b++)
          if (bn[b] >= 2) *p++ = 1, *p++ = bn[b] * bn[b], *p++ = bn[b] * bn[b], *p++ = data0 + s * 16 * sumnn + boff[sdpno[b]];
        for (long long l = 0; l < nlp; l++) *p++ = l;
        memset(p, 0, 16 * nlp); /* the LP values, written with their blocks */
        pw(cfd, r, rec_c, idx0 + s * rec_c);
      }
      free(r);
      fprintf(stderr, "hpmap: data cache %s: m %lld, %lld SDP blocks, %lld LP entries, %.2f GB\n", cpath, m_c, nsdp, nlp,
              (double)(data0 + (m_c + 1) * 16 * sumnn) / 1e9);
    }
  }
  /* largest blocks first, one after the other; all threads inside a block */
  int64_t *ord = xmalloc(sizeof(int64_t) * nb);
  for (int64_t b = 0; b < nb; b++) ord[b] = b;
  for (int64_t i = 1; i < nb; i++) { int64_t x = ord[i], j = i; while (j > 0 && bn[ord[j - 1]] < bn[x]) { ord[j] = ord[j - 1]; j--; } ord[j] = x; }
  const int T = omp_get_max_threads();
  const int notext = getenv("HPMAP_NOTEXT") != NULL && getenv("HPMAP_NOTEXT")[0] == '1';
  const double tb0 = omp_get_wtime();
  double tsum = 0, tout = 0, tlast = tb0;
  long long recdone = 0, rectot = 0;
  for (int64_t b = 0; b < nb; b++) rectot += bnr[b];
  size_t *cut = xmalloc(sizeof(size_t) * (T + 1));
  char **S = xmalloc(sizeof(char *) * T);
  size_t *SL = xmalloc(sizeof(size_t) * T);
  for (int64_t ob = 0; ob < nb; ob++) {
    const int64_t b = ord[ob];
    const int64_t n = bn[b], nr = bnr[b];
    const size_t ne = (size_t)n * (n + 1) / 2;
    const rec *Rb = br[b];
    const double t0 = omp_get_wtime();
    /* the entries in T contiguous ranges of (nearly) equal record counts */
    {
      long long *cnt = xmalloc(8 * (ne + 1));
      memset(cnt, 0, 8 * (ne + 1));
      for (int64_t i = 0; i < nr; i++) {
        const int64_t a = Rb[i].lo, d = Rb[i].hi;
        cnt[(size_t)a * n - (size_t)a * (a - 1) / 2 + (d - a)]++;
      }
      long long acc = 0;
      int t = 1;
      cut[0] = 0;
      for (size_t e = 0; e < ne; e++) {
        acc += cnt[e];
        while (t < T && (double)acc >= (double)nr * t / T) cut[t++] = e + 1;
      }
      while (t <= T) cut[t++] = ne;
      free(cnt);
    }
    q *F = xmalloc(sizeof(q) * ne * c);
    double *Fh = NULL, *Fl = NULL;
    if (!Y) Fh = xmalloc(8 * ne * c), Fl = xmalloc(8 * ne * c);
#pragma omp parallel num_threads(T)
    {
      const int t = omp_get_thread_num();
      const size_t e0 = cut[t], e1 = cut[t + 1];
      if (e1 > e0) {
        if (Y) {
          memset(F + e0 * c, 0, sizeof(q) * (e1 - e0) * c);
          for (int64_t i = 0; i < nr; i++) {
            const rec *R = &Rb[i];
            const int64_t a = R->lo, d = R->hi;  /* a <= d */
            const size_t e = (size_t)a * n - (size_t)a * (a - 1) / 2 + (d - a);
            if (e < e0 || e >= e1) continue;
            const q v = (q)R->vhi + (q)R->vlo;
            const q *y = Y + (size_t)R->key * c;
            q *Fe = F + e * c;
            for (int64_t j = 0; j < c; j++) Fe[j] += v * y[j];
          }
        } else {
          /* double-double sums (see the head of the file), then each as a __float128 for the code below */
          memset(Fh + e0 * c, 0, 8 * (e1 - e0) * c), memset(Fl + e0 * c, 0, 8 * (e1 - e0) * c);
          for (int64_t i = 0; i < nr; i++) {
            const rec *R = &Rb[i];
            const int64_t a = R->lo, d = R->hi;
            const size_t e = (size_t)a * n - (size_t)a * (a - 1) / 2 + (d - a);
            if (e < e0 || e >= e1) continue;
            dd_row_addmul(Fh + e * c, Fl + e * c, R->vhi, R->vlo, Yhi + (size_t)R->key * c, Ylo + (size_t)R->key * c, c);
          }
          for (size_t i = e0 * c; i < e1 * (size_t)c; i++) F[i] = (q)Fh[i] + (q)Fl[i];
        }
      }
    }
    if (Fh) free(Fh), free(Fl);
    const double t1 = omp_get_wtime();
    /* powers of two from the diagonal magnitudes (a congruence: the cone unchanged, no rounding) */
    int *ex = xmalloc(sizeof(int) * n);
    for (int64_t a = 0; a < n; a++) {
      const size_t e = (size_t)a * n - (size_t)a * (a - 1) / 2;
      q mx = 0;
      for (int64_t j = 0; j < c; j++) { q x = fabsq(F[e * c + j]); if (x > mx) mx = x; }
      ex[a] = mx > 0 ? -(int)lround(0.5 * (double)log2q(mx)) : 0;
    }
#pragma omp parallel num_threads(T)
    {
      const int t = omp_get_thread_num();
      size_t cap = 1 << 16, len = 0;
      char *s = notext ? NULL : xmalloc(cap);
      char num[64];
      double *buf = (cfd >= 0 && n >= 2) ? xmalloc(16 * (size_t)n * (size_t)n) : NULL;
#pragma omp for schedule(static) nowait
      for (int64_t j = 0; j < c; j++) {
        if (!notext)
          for (int64_t a = 0; a < n; a++)
            for (int64_t d = a; d < n; d++) {
              const size_t e = (size_t)a * n - (size_t)a * (a - 1) / 2 + (d - a);
              q x = F[e * c + j];
              if (x == 0) continue;
              x = ldexpq(x, ex[a] + ex[d]);
              if (j == 0) x = -x;
              quadmath_snprintf(num, sizeof num, "%.29Qe", x);
              if (len + 128 > cap) { cap *= 2; s = realloc(s, cap); if (!s) { fprintf(stderr, "oom\n"); exit(1); } }
              len += sprintf(s + len, "%lld %lld %lld %lld %s\n", (long long)j, (long long)(b + 1), (long long)(a + 1), (long long)(d + 1), num);
            }
        if (cfd >= 0) {
          /* matrix j of the text is space j of the cache (C for j = 0: the reader negates the text's matrix 0, which
             was negated above, so C holds the sums themselves) */
          if (n >= 2) {
            for (int64_t a = 0; a < n; a++)
              for (int64_t d = a; d < n; d++) {
                const size_t e = (size_t)a * n - (size_t)a * (a - 1) / 2 + (d - a);
                const q x = ldexpq(F[e * c + j], ex[a] + ex[d]);
                const double hi = (double)x, lo = (double)(x - (q)hi);
                buf[2 * (a + n * d)] = hi, buf[2 * (a + n * d) + 1] = lo;
                buf[2 * (d + n * a)] = hi, buf[2 * (d + n * a) + 1] = lo;
              }
            pw(cfd, buf, 16 * (size_t)n * (size_t)n, data0 + j * 16 * sumnn + boff[sdpno[b]]);
          } else {
            const q x = ldexpq(F[j], 2 * ex[0]);
            double v[2];
            v[0] = (double)x, v[1] = (double)(x - (q)v[0]);
            pw(cfd, v, 16, idx0 + j * rec_c + 16 + 40 * nsdp + 8 * nlp + 16 * lpno[b]);
          }
        }
      }
      S[t] = s, SL[t] = len;
      free(buf);
    }
    for (int t = 0; t < T; t++) {
      if (S[t] && SL[t]) fwrite(S[t], 1, SL[t], o);
      free(S[t]);
    }
    free(F); free(ex);
    free(br[b]), br[b] = NULL;
    const double t2 = omp_get_wtime();
    tsum += t1 - t0, tout += t2 - t1, recdone += nr;
    if (ob < 8 || t2 - tlast > 60 || ob == nb - 1) {
      fprintf(stderr, "hpmap4: %lld of %lld blocks (last: n %lld, %lld records, sums %.1f s, output %.1f s); records %.1f %%; %.0f s (sums %.0f, output %.0f)\n",
              (long long)(ob + 1), (long long)nb, (long long)n, (long long)nr, t1 - t0, t2 - t1, 100.0 * (double)recdone / (double)(rectot ? rectot : 1), t2 - tb0, tsum, tout);
      tlast = t2;
    }
  }
  if (fclose(o)) { perror("close text"); return 1; }
  if (cfd >= 0 && close(cfd)) { perror("close cache"); return 1; }
  return 0;
}
