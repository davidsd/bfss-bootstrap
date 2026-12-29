/* 2026-11-26: reduced row echelon form of a sparse matrix modulo a word-size prime by FLINT's
   nmod_mat_rref (dense, threaded), for kfr.py at levels where python-flint cannot build the matrix (SU(3) L12:
   36,000 x 37,500). Input IN: int64 m, int64 K, uint64 p, int64 nnz, then nnz x (int64 row, int64 col, uint64 value).
   Output OUT: int64 rank, int64 nfree, rank x int64 pivot columns, nfree x int64 free columns, then rank x nfree uint64
   (row-major): the RREF's entries in the free columns.
   usage: nullmodp IN OUT THREADS */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <flint/flint.h>
#include <flint/nmod_mat.h>

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }

int main(int argc, char **argv) {
  if (argc < 4) { fprintf(stderr, "usage: nullmodp IN OUT THREADS\n"); return 2; }
  FILE *f = fopen(argv[1], "rb");
  if (!f) { perror(argv[1]); return 1; }
  int64_t m, K, nnz; uint64_t p;
  if (fread(&m, 8, 1, f) != 1 || fread(&K, 8, 1, f) != 1 || fread(&p, 8, 1, f) != 1 || fread(&nnz, 8, 1, f) != 1) return 1;
  flint_set_num_threads(atoi(argv[3]));
  double t0 = now();
  nmod_mat_t A;
  nmod_mat_init(A, m, K, p);
  int64_t buf[3 * 4096];
  for (int64_t done = 0; done < nnz;) {
    int64_t c = nnz - done < 4096 ? nnz - done : 4096;
    if (fread(buf, 8, 3 * c, f) != (size_t)(3 * c)) { fprintf(stderr, "short read\n"); return 1; }
    for (int64_t i = 0; i < c; i++) nmod_mat_entry(A, buf[3 * i], buf[3 * i + 1]) = (ulong)buf[3 * i + 2] % p;
    done += c;
  }
  fclose(f);
  fprintf(stderr, "read %lld x %lld, %lld entries, p %llu, %.1f s\n", (long long)m, (long long)K, (long long)nnz, (unsigned long long)p, now() - t0);
  double t1 = now();
  slong rank = nmod_mat_rref(A);
  fprintf(stderr, "rref: rank %ld, %.1f s\n", (long)rank, now() - t1);
  int64_t *piv = malloc(sizeof(int64_t) * (rank + 1)), *fr = malloc(sizeof(int64_t) * (K + 1));
  char *isp = calloc(K, 1);
  int64_t j = 0;
  for (slong i = 0; i < rank; i++) {
    while (j < K && nmod_mat_entry(A, i, j) == 0) j++;
    piv[i] = j; isp[j] = 1; j++;
  }
  int64_t nf = 0;
  for (int64_t c = 0; c < K; c++) if (!isp[c]) fr[nf++] = c;
  FILE *o = fopen(argv[2], "wb");
  int64_t r64 = rank;
  fwrite(&r64, 8, 1, o); fwrite(&nf, 8, 1, o);
  fwrite(piv, 8, rank, o); fwrite(fr, 8, nf, o);
  uint64_t *row = malloc(sizeof(uint64_t) * (nf + 1));
  for (slong i = 0; i < rank; i++) {
    for (int64_t q = 0; q < nf; q++) row[q] = nmod_mat_entry(A, i, fr[q]);
    fwrite(row, 8, nf, o);
  }
  fclose(o);
  fprintf(stderr, "written: rank %ld, %lld free columns, %.1f s in all\n", (long)rank, (long long)nf, now() - t0);
  nmod_mat_clear(A);
  return 0;
}
