/* libkflint (2026-11-29): A X = B over the rationals for a square nonsingular integer A and several right-hand
   sides, by FLINT's Dixon lifting with all columns at once (fmpq_mat_solve_fmpz_mat_dixon: one inverse modulo a prime,
   then a matrix product a step). python-flint's fmpz_mat.solve takes the multimodular route for more than one column
   (a full elimination per prime). For kfr2.py's nullspace_sparse, through ctypes.
   kflint_solve(text, threads): text = "n nrhs\n", then n*n integers (A, row-major), then n*nrhs integers (B, row-major),
   one a line (HEXADECIMAL since v17; "n nrhs" decimal). Returns a malloc'ed text of n*nrhs lines "num den" in HEXADECIMAL (v16; X, row-major, reduced,
   den > 0), or NULL (singular
   or a parse error). kflint_free(text).
   Build: gcc -O2 -fPIC -shared kflint.c -lflint -lgmp -o libkflint.so */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <gmp.h>
#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/fmpz_mat.h>
#include <flint/fmpq.h>
#include <flint/fmpq_mat.h>

static const char *next_tok(const char *p, char **buf, size_t *cap) {
  while (*p == '\n' || *p == ' ') p++;
  const char *e = p;
  while (*e && *e != '\n' && *e != ' ') e++;
  size_t n = (size_t)(e - p);
  if (n == 0) return NULL;
  if (n + 1 > *cap) { *cap = 2 * (n + 1); *buf = realloc(*buf, *cap); }
  memcpy(*buf, p, n);
  (*buf)[n] = 0;
  return e;
}

char *kflint_solve(const char *text, int64_t threads) {
  char *buf = NULL;
  size_t cap = 0;
  const char *p = text;
  if (!(p = next_tok(p, &buf, &cap))) return NULL;
  const slong n = atol(buf);
  if (!(p = next_tok(p, &buf, &cap))) return NULL;
  const slong nrhs = atol(buf);
  if (n <= 0 || nrhs <= 0) return NULL;
  fmpz_mat_t A, B;
  fmpq_mat_t X;
  fmpz_mat_init(A, n, n), fmpz_mat_init(B, n, nrhs), fmpq_mat_init(X, n, nrhs);
  int ok = 1;
  for (slong i = 0; i < n && ok; i++)
    for (slong j = 0; j < n; j++) {
      if (!(p = next_tok(p, &buf, &cap)) || fmpz_set_str(fmpz_mat_entry(A, i, j), buf, 16)) { ok = 0; break; }
    }
  for (slong i = 0; i < n && ok; i++)
    for (slong j = 0; j < nrhs; j++) {
      if (!(p = next_tok(p, &buf, &cap)) || fmpz_set_str(fmpz_mat_entry(B, i, j), buf, 16)) { ok = 0; break; }
    }
  char *out = NULL;
  if (ok) {
    if (threads > 0) flint_set_num_threads((int)threads);
    ok = fmpq_mat_solve_fmpz_mat_dixon(X, A, B);
  }
  if (ok) {
    size_t len = 0, ocap = 1 << 20;
    out = malloc(ocap);
    for (slong i = 0; i < n; i++)
      for (slong j = 0; j < nrhs; j++) {
        const fmpq *q = fmpq_mat_entry(X, i, j);
        const size_t need = fmpz_sizeinbase(fmpq_numref(q), 16) + fmpz_sizeinbase(fmpq_denref(q), 16) + 8;
        if (len + need > ocap) {
          while (len + need > ocap) ocap *= 2;
          out = realloc(out, ocap);
        }
        fmpz_get_str(out + len, 16, fmpq_numref(q));
        len += strlen(out + len);
        out[len++] = ' ';
        fmpz_get_str(out + len, 16, fmpq_denref(q));
        len += strlen(out + len);
        out[len++] = '\n';
      }
    out[len] = 0;
  }
  fmpz_mat_clear(A), fmpz_mat_clear(B), fmpq_mat_clear(X);
  free(buf);
  return out;
}

void kflint_free(char *p) { free(p); }

/* ---- certified positive definiteness of a block's image at a direction (v18), in ball arithmetic (arb):
   kflint_dball_new(text, prec): the direction's integers (text: "s\n", then s hexadecimal integers, in column order)
   as balls of prec bits; kflint_dball_free.
   kflint_pd: A[a][b] = sum over the block's records with both rows in I (rowpos[row] = position in I, else -1) and a
   direction key (colmap[key] >= 0) of value * d[col], accumulated in balls; returns 1 when A is certainly positive
   definite (arb_mat_cho), -1 when a diagonal entry is certainly negative, 0 undecided at this precision.
   big_text: the block's big values, "num den" a line in hexadecimal. */
#include <flint/fmpq_vec.h>
#include <flint/arb.h>
#include <flint/arb_mat.h>

typedef struct { slong s, prec; arb_ptr d; } dball_t;

void *kflint_dball_new(const char *text, int64_t prec) {
  char *buf = NULL;
  size_t cap = 0;
  const char *p = text;
  if (!(p = next_tok(p, &buf, &cap))) return NULL;
  dball_t *h = flint_malloc(sizeof *h);
  h->s = atol(buf), h->prec = (slong)prec;
  h->d = _arb_vec_init(h->s);
  fmpz_t z;
  fmpz_init(z);
  for (slong i = 0; i < h->s; i++) {
    if (!(p = next_tok(p, &buf, &cap)) || fmpz_set_str(z, buf, 16)) { fmpz_clear(z); free(buf); return NULL; }
    arb_set_round_fmpz(h->d + i, z, h->prec);
  }
  fmpz_clear(z);
  free(buf);
  return h;
}

void kflint_dball_free(void *hh) {
  dball_t *h = hh;
  if (!h) return;
  _arb_vec_clear(h->d, h->s);
  flint_free(h);
}

int kflint_pd(const void *hh, int64_t n, int64_t m, const int32_t *lo, const int32_t *hi, const int32_t *key,
              const int64_t *num, const int64_t *den, int64_t nbig, const char *big_text, const int64_t *colmap,
              const int32_t *rowpos, int64_t r) {
  const dball_t *h = hh;
  const slong prec = h->prec;
  (void)n;
  fmpq *bq = NULL;
  if (nbig > 0) {
    char *buf = NULL;
    size_t cap = 0;
    const char *p = big_text;
    bq = _fmpq_vec_init(nbig);
    for (slong i = 0; i < nbig; i++) {
      if (!(p = next_tok(p, &buf, &cap)) || fmpz_set_str(fmpq_numref(bq + i), buf, 16)) return 0;
      if (!(p = next_tok(p, &buf, &cap)) || fmpz_set_str(fmpq_denref(bq + i), buf, 16)) return 0;
    }
    free(buf);
  }
  arb_mat_t A, L;
  arb_mat_init(A, r, r), arb_mat_init(L, r, r);
  arb_t t;
  arb_init(t);
  for (int64_t i = 0; i < m; i++) {
    const int32_t pa = rowpos[lo[i]], pb = rowpos[hi[i]];
    if (pa < 0 || pb < 0) continue;
    const int64_t col = colmap[key[i]];
    if (col < 0) continue;
    if (den[i] > 0) {
      arb_set_si(t, num[i]);
      if (den[i] != 1) arb_div_si(t, t, den[i], prec);
    } else
      arb_set_fmpq(t, bq + num[i], prec);
    arb_addmul(arb_mat_entry(A, pb >= pa ? pb : pa, pb >= pa ? pa : pb), t, h->d + col, prec);
  }
  int res = 0;
  for (slong i = 0; i < r && res == 0; i++)
    if (arb_is_negative(arb_mat_entry(A, i, i))) res = -1;
  if (res == 0) {
    for (slong i = 0; i < r; i++)
      for (slong j = i + 1; j < r; j++) arb_set(arb_mat_entry(A, i, j), arb_mat_entry(A, j, i));
    res = arb_mat_cho(L, A, prec) ? 1 : 0;
  }
  arb_clear(t);
  arb_mat_clear(A), arb_mat_clear(L);
  if (bq) _fmpq_vec_clear(bq, nbig);
  return res;
}
