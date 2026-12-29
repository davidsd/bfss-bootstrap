/* libkimg (2026-11-29): the exact images of one block over an exact basis, for kfr2.py's probe, called
   through ctypes (no copies of the block's arrays; the GIL is released, blocks run in threads). kfr.py did this in
   Python big integers, one multiply-add per record and basis vector: hours a probe at SU(3) L12 (3.4e9 records).
   For a block's records (lo <= hi, key, value num/den; den = 0: the value is big[num]) with col = colmap[key] >= 0 and
   the integer basis rows Bi[col][t] (t < v):
     Img[lo][hi][t] = sum_records (value * DB) * Bi[col][t]        (exact, GMP; DB = lcm of the denominators)
     out[a][c][t]   = Img / (DB * S_t[t]) as the correctly rounded double (round half to even, as Python's int / int),
   mirrored to [c][a]. Entries without records stay 0.
   kimg_basis(text): text = "s v\n" (decimal), then s*v integers (row-major), then v scales S_t > 0, one a line, in
   HEXADECIMAL (v16: the entries reach 1e5 bits at SU(3) L12, and decimal conversion is quadratic on the Python side).
   kimg_count: the records of the block with a column.
   kimg_fblock (the numerical branch): Fb[lo][hi][t] += vf * Bn[col][t] in doubles, in record order (product rounded,
   then added: as numpy's contrib = vf * Bn, np.add.at; build with -ffp-contract=off), mirrored; the mask of the entries
   whose image sum vp * Vk[key][t] is nonzero modulo P = 2^31 - 1 for some t (symmetric); Fb zeroed outside the mask.
   Build: gcc -O2 -ffp-contract=off -fPIC -shared kimg.c -lgmp -o libkimg.so */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <gmp.h>

typedef struct {
  int64_t s, v;
  mpz_t *Bi; /* s * v */
  mpz_t *St; /* v */
} basis_t;

static const char *next_int_base(const char *p, mpz_t z, char **buf, size_t *cap, int base) {
  while (*p == '\n' || *p == ' ') p++;
  const char *e = p;
  while (*e && *e != '\n' && *e != ' ') e++;
  size_t n = (size_t)(e - p);
  if (n == 0) return NULL;
  if (n + 1 > *cap) { *cap = 2 * (n + 1); *buf = realloc(*buf, *cap); }
  memcpy(*buf, p, n);
  (*buf)[n] = 0;
  if (mpz_set_str(z, *buf, base)) return NULL;
  return e;
}

static const char *next_int(const char *p, mpz_t z, char **buf, size_t *cap) {
  while (*p == '\n' || *p == ' ') p++;
  const char *e = p;
  while (*e && *e != '\n' && *e != ' ') e++;
  size_t n = (size_t)(e - p);
  if (n == 0) return NULL;
  if (n + 1 > *cap) { *cap = 2 * (n + 1); *buf = realloc(*buf, *cap); }
  memcpy(*buf, p, n);
  (*buf)[n] = 0;
  if (mpz_set_str(z, *buf, 10)) return NULL;
  return e;
}

void *kimg_basis(const char *text) {
  basis_t *b = calloc(1, sizeof *b);
  char *buf = NULL;
  size_t cap = 0;
  mpz_t z;
  mpz_init(z);
  const char *p = text;
  if (!(p = next_int(p, z, &buf, &cap))) goto bad;
  b->s = mpz_get_si(z);
  if (!(p = next_int(p, z, &buf, &cap))) goto bad;
  b->v = mpz_get_si(z);
  b->Bi = malloc(sizeof(mpz_t) * (size_t)(b->s * b->v + 1));
  b->St = malloc(sizeof(mpz_t) * (size_t)(b->v + 1));
  for (int64_t i = 0; i < b->s * b->v; i++) {
    mpz_init(b->Bi[i]);
    if (!(p = next_int_base(p, b->Bi[i], &buf, &cap, 16))) goto bad;
  }
  for (int64_t t = 0; t < b->v; t++) {
    mpz_init(b->St[t]);
    if (!(p = next_int_base(p, b->St[t], &buf, &cap, 16)) || mpz_sgn(b->St[t]) <= 0) goto bad;
  }
  mpz_clear(z);
  free(buf);
  return b;
bad:
  free(buf);
  return NULL; /* (a failed parse leaks; the caller stops) */
}

void kimg_basis_free(void *h) {
  basis_t *b = h;
  if (!b) return;
  for (int64_t i = 0; i < b->s * b->v; i++) mpz_clear(b->Bi[i]);
  for (int64_t t = 0; t < b->v; t++) mpz_clear(b->St[t]);
  free(b->Bi), free(b->St), free(b);
}

int64_t kimg_count(int64_t m, const int32_t *key, const int64_t *colmap) {
  int64_t c = 0;
  for (int64_t r = 0; r < m; r++) c += colmap[key[r]] >= 0;
  return c;
}

/* z / D (D > 0) as the correctly rounded double, ties to even; a, b, q, r scratch */
static double qdiv(const mpz_t z, const mpz_t D, mpz_t a, mpz_t b, mpz_t q, mpz_t r) {
  int sg = mpz_sgn(z);
  if (!sg) return 0.0;
  mpz_abs(a, z);
  mpz_set(b, D);
  long shift = (long)mpz_sizeinbase(a, 2) - (long)mpz_sizeinbase(b, 2) - 55;
  if (shift >= 0) mpz_mul_2exp(b, b, (mp_bitcnt_t)shift);
  else mpz_mul_2exp(a, a, (mp_bitcnt_t)(-shift));
  mpz_fdiv_qr(q, r, a, b); /* 2^54 <= q < 2^56 */
  int sticky = mpz_sgn(r) != 0;
  uint64_t qu = (uint64_t)mpz_get_ui(q);
  long extra = (long)mpz_sizeinbase(q, 2) - 53; /* 2 or 3 */
  uint64_t low = qu & ((1ULL << extra) - 1), half = 1ULL << (extra - 1);
  uint64_t qq = qu >> extra;
  if (low > half || (low == half && (sticky || (qq & 1)))) qq++;
  double d = ldexp((double)qq, (int)(shift + extra));
  return sg < 0 ? -d : d;
}

/* big_text: the block's big values, "num den\n" each (HEXADECIMAL since v16, here and in every function below), in index
   order (nbig of them). Returns 0, or a negative error;
   *any = 1 if some image entry is nonzero. out: n*n*v doubles, zeroed by the caller. */
int kimg_block(const void *h, int64_t n, int64_t m, const int32_t *lo, const int32_t *hi, const int32_t *key,
               const int64_t *num, const int64_t *den, const int64_t *colmap, int64_t nbig, const char *big_text,
               double *out, int64_t *any) {
  const basis_t *B = h;
  const int64_t v = B->v;
  *any = 0;
  mpz_t *bn = NULL, *bd = NULL;
  char *buf = NULL;
  size_t cap = 0;
  if (nbig > 0) {
    bn = malloc(sizeof(mpz_t) * (size_t)nbig), bd = malloc(sizeof(mpz_t) * (size_t)nbig);
    const char *p = big_text;
    for (int64_t i = 0; i < nbig; i++) {
      mpz_init(bn[i]), mpz_init(bd[i]);
      if (!(p = next_int_base(p, bn[i], &buf, &cap, 16)) || !(p = next_int_base(p, bd[i], &buf, &cap, 16))) return -2;
    }
  }
  /* DB: the lcm of the selected records' denominators */
  mpz_t DB, w, fac, t1;
  mpz_init_set_ui(DB, 1), mpz_init(w), mpz_init(fac), mpz_init(t1);
  int64_t lastden = 1, nsel = 0;
  for (int64_t r = 0; r < m; r++) {
    if (colmap[key[r]] < 0) continue;
    nsel++;
    if (den[r] == lastden) continue;
    if (den[r] > 0) {
      lastden = den[r];
      if (!mpz_divisible_ui_p(DB, (unsigned long)den[r])) mpz_lcm_ui(DB, DB, (unsigned long)den[r]);
    } else {
      if (num[r] < 0 || num[r] >= nbig) return -3;
      mpz_lcm(DB, DB, bd[num[r]]);
    }
  }
  if (!nsel) goto done;
  mpz_t **acc = calloc((size_t)(n * n), sizeof(mpz_t *)); /* [lo*n + hi] -> v accumulators, when touched */
  lastden = 0;
  for (int64_t r = 0; r < m; r++) {
    const int64_t col = colmap[key[r]];
    if (col < 0) continue;
    if (col >= B->s || lo[r] < 0 || hi[r] < lo[r] || hi[r] >= n) return -4;
    if (den[r] > 0) {
      if (den[r] != lastden) {
        mpz_divexact_ui(fac, DB, (unsigned long)den[r]);
        lastden = den[r];
      }
      mpz_mul_si(w, fac, (long)num[r]);
    } else {
      mpz_divexact(t1, DB, bd[num[r]]);
      mpz_mul(w, t1, bn[num[r]]);
    }
    const int64_t e = (int64_t)lo[r] * n + hi[r];
    if (!acc[e]) {
      acc[e] = malloc(sizeof(mpz_t) * (size_t)v);
      for (int64_t t = 0; t < v; t++) mpz_init(acc[e][t]);
    }
    const mpz_t *b = (const mpz_t *)&B->Bi[col * v];
    mpz_t *a = acc[e];
    for (int64_t t = 0; t < v; t++)
      if (mpz_sgn(b[t])) mpz_addmul(a[t], w, b[t]);
  }
  {
    mpz_t *D = malloc(sizeof(mpz_t) * (size_t)v);
    for (int64_t t = 0; t < v; t++) mpz_init(D[t]), mpz_mul(D[t], DB, B->St[t]);
    mpz_t sa, sb, sq, sr;
    mpz_init(sa), mpz_init(sb), mpz_init(sq), mpz_init(sr);
    for (int64_t a = 0; a < n; a++)
      for (int64_t c = a; c < n; c++) {
        mpz_t *x = acc[a * n + c];
        if (!x) continue;
        for (int64_t t = 0; t < v; t++) {
          if (mpz_sgn(x[t])) {
            const double d = qdiv(x[t], D[t], sa, sb, sq, sr);
            out[(a * n + c) * v + t] = d;
            out[(c * n + a) * v + t] = d;
            *any = 1;
          }
          mpz_clear(x[t]);
        }
        free(x);
      }
    mpz_clear(sa), mpz_clear(sb), mpz_clear(sq), mpz_clear(sr);
    for (int64_t t = 0; t < v; t++) mpz_clear(D[t]);
    free(D);
    free(acc);
  }
done:
  mpz_clear(DB), mpz_clear(w), mpz_clear(fac), mpz_clear(t1);
  for (int64_t i = 0; i < nbig; i++) mpz_clear(bn[i]), mpz_clear(bd[i]);
  free(bn), free(bd), free(buf);
  return 0;
}

static inline uint64_t fold31(uint64_t x) { return (x & 2147483647ULL) + (x >> 31); }

int kimg_fblock(int64_t n, int64_t v, int64_t m, const int32_t *lo, const int32_t *hi, const int32_t *key,
                const double *vf, const int32_t *vp, const int64_t *colmap, const double *Bn, const int64_t *Vk,
                int64_t P, double *Fb, uint8_t *mask) {
  if (P != 2147483647LL) return -1;
  uint64_t *pm = calloc((size_t)(n * n * v), sizeof(uint64_t));
  if (!pm) return -5;
  for (int64_t r = 0; r < m; r++) {
    const int64_t col = colmap[key[r]];
    if (col < 0) continue;
    const int64_t e = ((int64_t)lo[r] * n + hi[r]) * v;
    const double *b = Bn + col * v;
    const int64_t *vk = Vk + (int64_t)key[r] * v;
    const uint64_t pr = (uint64_t)vp[r];
    const double f = vf[r];
    uint64_t *pe = pm + e;
    double *fe = Fb + e;
    for (int64_t t = 0; t < v; t++) {
      pe[t] = fold31(pe[t] + pr * (uint64_t)vk[t]); /* < 2^32 */
      const double x = f * b[t];
      fe[t] += x;
    }
  }
  for (int64_t a = 0; a < n; a++)
    for (int64_t c = a; c < n; c++) {
      const uint64_t *pe = pm + (a * n + c) * v;
      int any = 0;
      for (int64_t t = 0; t < v && !any; t++) {
        uint64_t x = fold31(fold31(pe[t]));
        if (x >= 2147483647ULL) x -= 2147483647ULL;
        any = x != 0;
      }
      mask[a * n + c] = mask[c * n + a] = (uint8_t)any;
      double *up = Fb + (a * n + c) * v, *dn = Fb + (c * n + a) * v;
      if (!any) {
        memset(up, 0, sizeof(double) * (size_t)v);
        memset(dn, 0, sizeof(double) * (size_t)v);
      } else if (a != c)
        memcpy(dn, up, sizeof(double) * (size_t)v);
    }
  free(pm);
  return 0;
}

/* ---- kimg_project (kfr2.py Block.project in C): the block on the kernel of a PSD direction supported on rows S.
   Records with a row in S are rewritten over the kernel vectors vecs (k x |S|, int64, |entry| < 2^31): with
   a, c the record's rows, key its key, val its value,
     both in S (positions pa, pc): for j <= l: w = V[j][pa] V[l][pc] + (a != c ? V[j][pc] V[l][pa] : 0); if w:
        acc[(base + j, base + l, key)] += val w
     one in S (position ps, the other row's new index no): for j: w = V[j][ps]; if w: acc[(no, base + j, key)] += val w
   The new records are acc's entries in first-insertion order, zero sums dropped (as the Python dict). Values exact:
   integers over DB (the lcm of the touched records' denominators), reduced at the end; a value beyond int64 goes to
   the big text ("num den\n", den = 0 and num = its index among the new big values in the arrays). */
typedef struct {
  int64_t n, cap;
  int32_t *x, *y, *key;
  mpz_t *acc;
  int64_t *tab, tcap;
} pacc_t;

typedef struct {
  int64_t n, nbig;
  int32_t *lo, *hi, *key;
  int64_t *num, *den;
  char *big;
  size_t biglen, bigcap;
} proj_t;

static inline uint64_t phash(int32_t x, int32_t y, int32_t key) {
  uint64_t h = ((uint64_t)(uint32_t)x << 32 | (uint32_t)y) * 0x9e3779b97f4a7c15ULL;
  h ^= (uint64_t)(uint32_t)key * 0xc2b2ae3d27d4eb4fULL;
  h ^= h >> 29;
  return h * 0xbf58476d1ce4e5b9ULL;
}

static void pacc_grow_tab(pacc_t *p) {
  int64_t nc = p->tcap ? p->tcap * 2 : 1 << 12;
  int64_t *nt = malloc(sizeof(int64_t) * (size_t)nc);
  for (int64_t i = 0; i < nc; i++) nt[i] = -1;
  for (int64_t e = 0; e < p->n; e++) {
    uint64_t at = phash(p->x[e], p->y[e], p->key[e]) & (uint64_t)(nc - 1);
    while (nt[at] >= 0) at = (at + 1) & (uint64_t)(nc - 1);
    nt[at] = e;
  }
  free(p->tab);
  p->tab = nt, p->tcap = nc;
}

static mpz_ptr pacc_at(pacc_t *p, int32_t x, int32_t y, int32_t key) {
  if (p->n * 2 >= p->tcap) pacc_grow_tab(p);
  uint64_t at = phash(x, y, key) & (uint64_t)(p->tcap - 1);
  for (;;) {
    int64_t e = p->tab[at];
    if (e < 0) break;
    if (p->x[e] == x && p->y[e] == y && p->key[e] == key) return p->acc[e];
    at = (at + 1) & (uint64_t)(p->tcap - 1);
  }
  if (p->n == p->cap) {
    p->cap = p->cap ? p->cap * 2 : 1024;
    p->x = realloc(p->x, sizeof(int32_t) * (size_t)p->cap);
    p->y = realloc(p->y, sizeof(int32_t) * (size_t)p->cap);
    p->key = realloc(p->key, sizeof(int32_t) * (size_t)p->cap);
    p->acc = realloc(p->acc, sizeof(mpz_t) * (size_t)p->cap);
  }
  const int64_t e = p->n++;
  p->x[e] = x, p->y[e] = y, p->key[e] = key;
  mpz_init(p->acc[e]);
  p->tab[at] = e;
  return p->acc[e];
}

static inline void addmul_si(mpz_ptr a, mpz_srcptr w, int64_t c) {
  if (c > 0) mpz_addmul_ui(a, w, (unsigned long)c);
  else mpz_submul_ui(a, w, (unsigned long)(-c));
}

void *kimg_project(int64_t m, const int32_t *lo, const int32_t *hi, const int32_t *key, const int64_t *num,
                   const int64_t *den, int64_t nbig, const char *big_text, const int32_t *spos, const int32_t *newidx,
                   int64_t base, int64_t k, int64_t ns, const int64_t *V) {
  mpz_t *bn = NULL, *bd = NULL;
  char *buf = NULL;
  size_t cap = 0;
  if (nbig > 0) {
    bn = malloc(sizeof(mpz_t) * (size_t)nbig), bd = malloc(sizeof(mpz_t) * (size_t)nbig);
    const char *p = big_text;
    for (int64_t i = 0; i < nbig; i++) {
      mpz_init(bn[i]), mpz_init(bd[i]);
      if (!(p = next_int_base(p, bn[i], &buf, &cap, 16)) || !(p = next_int_base(p, bd[i], &buf, &cap, 16))) return NULL;
    }
  }
  mpz_t DB, w, fac, t1;
  mpz_init_set_ui(DB, 1), mpz_init(w), mpz_init(fac), mpz_init(t1);
  int64_t lastden = 1;
  for (int64_t r = 0; r < m; r++) {
    if (spos[lo[r]] < 0 && spos[hi[r]] < 0) continue;
    if (den[r] == lastden) continue;
    if (den[r] > 0) {
      lastden = den[r];
      if (!mpz_divisible_ui_p(DB, (unsigned long)den[r])) mpz_lcm_ui(DB, DB, (unsigned long)den[r]);
    } else {
      if (num[r] < 0 || num[r] >= nbig) return NULL;
      mpz_lcm(DB, DB, bd[num[r]]);
    }
  }
  pacc_t P_ = {0};
  lastden = 0;
  for (int64_t r = 0; r < m; r++) {
    const int32_t a = lo[r], c = hi[r];
    const int32_t pa = spos[a], pc = spos[c];
    if (pa < 0 && pc < 0) continue;
    if (den[r] > 0) {
      if (den[r] != lastden) {
        mpz_divexact_ui(fac, DB, (unsigned long)den[r]);
        lastden = den[r];
      }
      mpz_mul_si(w, fac, (long)num[r]);
    } else {
      mpz_divexact(t1, DB, bd[num[r]]);
      mpz_mul(w, t1, bn[num[r]]);
    }
    if (pa >= 0 && pc >= 0) {
      for (int64_t j = 0; j < k; j++) {
        const int64_t vja = V[j * ns + pa], vjc = V[j * ns + pc];
        if (!vja && !vjc) continue;
        for (int64_t l = j; l < k; l++) {
          const int64_t cf = vja * V[l * ns + pc] + (a != c ? vjc * V[l * ns + pa] : 0);
          if (cf) addmul_si(pacc_at(&P_, (int32_t)(base + j), (int32_t)(base + l), key[r]), w, cf);
        }
      }
    } else {
      const int32_t ps = pa >= 0 ? pa : pc;
      const int32_t no = newidx[pa >= 0 ? c : a];
      for (int64_t j = 0; j < k; j++) {
        const int64_t cf = V[j * ns + ps];
        if (cf) addmul_si(pacc_at(&P_, no, (int32_t)(base + j), key[r]), w, cf);
      }
    }
  }
  proj_t *o = calloc(1, sizeof *o);
  o->lo = malloc(sizeof(int32_t) * (size_t)(P_.n + 1)), o->hi = malloc(sizeof(int32_t) * (size_t)(P_.n + 1));
  o->key = malloc(sizeof(int32_t) * (size_t)(P_.n + 1));
  o->num = malloc(sizeof(int64_t) * (size_t)(P_.n + 1)), o->den = malloc(sizeof(int64_t) * (size_t)(P_.n + 1));
  o->bigcap = 1024, o->big = malloc(o->bigcap), o->big[0] = 0;
  mpz_t g, nn, dd;
  mpz_init(g), mpz_init(nn), mpz_init(dd);
  for (int64_t e = 0; e < P_.n; e++) {
    if (mpz_sgn(P_.acc[e])) {
      mpz_gcd(g, P_.acc[e], DB);
      mpz_divexact(nn, P_.acc[e], g), mpz_divexact(dd, DB, g);
      const int64_t i = o->n++;
      o->lo[i] = P_.x[e], o->hi[i] = P_.y[e], o->key[i] = P_.key[e];
      if (mpz_fits_slong_p(nn) && mpz_fits_slong_p(dd) && mpz_cmp_si(nn, INT64_MIN) != 0) {
        o->num[i] = mpz_get_si(nn), o->den[i] = mpz_get_si(dd);
      } else {
        const size_t need = mpz_sizeinbase(nn, 10) + mpz_sizeinbase(dd, 10) + 8;
        if (o->biglen + need > o->bigcap) {
          while (o->biglen + need > o->bigcap) o->bigcap *= 2;
          o->big = realloc(o->big, o->bigcap);
        }
        o->biglen += (size_t)gmp_sprintf(o->big + o->biglen, "%Zx %Zx\n", nn, dd);
        o->num[i] = o->nbig++, o->den[i] = 0;
      }
    }
    mpz_clear(P_.acc[e]);
  }
  mpz_clear(g), mpz_clear(nn), mpz_clear(dd);
  free(P_.x), free(P_.y), free(P_.key), free(P_.acc), free(P_.tab);
  mpz_clear(DB), mpz_clear(w), mpz_clear(fac), mpz_clear(t1);
  for (int64_t i = 0; i < nbig; i++) mpz_clear(bn[i]), mpz_clear(bd[i]);
  free(bn), free(bd), free(buf);
  return o;
}

/* kimg_projectz (v15): as kimg_project with kernel vectors of any size, given as text (k * ns integers, row-major,
   HEXADECIMAL since v16) */
void *kimg_projectz(int64_t m, const int32_t *lo, const int32_t *hi, const int32_t *key, const int64_t *num,
                   const int64_t *den, int64_t nbig, const char *big_text, const int32_t *spos, const int32_t *newidx,
                   int64_t base, int64_t k, int64_t ns, const char *Vtext) {
  mpz_t *bn = NULL, *bd = NULL;
  char *buf = NULL;
  size_t cap = 0;
  if (nbig > 0) {
    bn = malloc(sizeof(mpz_t) * (size_t)nbig), bd = malloc(sizeof(mpz_t) * (size_t)nbig);
    const char *p = big_text;
    for (int64_t i = 0; i < nbig; i++) {
      mpz_init(bn[i]), mpz_init(bd[i]);
      if (!(p = next_int_base(p, bn[i], &buf, &cap, 16)) || !(p = next_int_base(p, bd[i], &buf, &cap, 16))) return NULL;
    }
  }
  mpz_t *V = malloc(sizeof(mpz_t) * (size_t)(k * ns + 1)), cf;
  mpz_init(cf);
  {
    const char *p = Vtext;
    for (int64_t i = 0; i < k * ns; i++) {
      mpz_init(V[i]);
      if (!(p = next_int_base(p, V[i], &buf, &cap, 16))) return NULL;
    }
  }
  mpz_t DB, w, fac, t1;
  mpz_init_set_ui(DB, 1), mpz_init(w), mpz_init(fac), mpz_init(t1);
  int64_t lastden = 1;
  for (int64_t r = 0; r < m; r++) {
    if (spos[lo[r]] < 0 && spos[hi[r]] < 0) continue;
    if (den[r] == lastden) continue;
    if (den[r] > 0) {
      lastden = den[r];
      if (!mpz_divisible_ui_p(DB, (unsigned long)den[r])) mpz_lcm_ui(DB, DB, (unsigned long)den[r]);
    } else {
      if (num[r] < 0 || num[r] >= nbig) return NULL;
      mpz_lcm(DB, DB, bd[num[r]]);
    }
  }
  pacc_t P_ = {0};
  lastden = 0;
  for (int64_t r = 0; r < m; r++) {
    const int32_t a = lo[r], c = hi[r];
    const int32_t pa = spos[a], pc = spos[c];
    if (pa < 0 && pc < 0) continue;
    if (den[r] > 0) {
      if (den[r] != lastden) {
        mpz_divexact_ui(fac, DB, (unsigned long)den[r]);
        lastden = den[r];
      }
      mpz_mul_si(w, fac, (long)num[r]);
    } else {
      mpz_divexact(t1, DB, bd[num[r]]);
      mpz_mul(w, t1, bn[num[r]]);
    }
    if (pa >= 0 && pc >= 0) {
      for (int64_t j = 0; j < k; j++) {
        mpz_srcptr vja = V[j * ns + pa], vjc = V[j * ns + pc];
        if (!mpz_sgn(vja) && !mpz_sgn(vjc)) continue;
        for (int64_t l = j; l < k; l++) {
          mpz_mul(cf, vja, V[l * ns + pc]);
          if (a != c) mpz_addmul(cf, vjc, V[l * ns + pa]);
          if (mpz_sgn(cf)) mpz_addmul(pacc_at(&P_, (int32_t)(base + j), (int32_t)(base + l), key[r]), w, cf);
        }
      }
    } else {
      const int32_t ps = pa >= 0 ? pa : pc;
      const int32_t no = newidx[pa >= 0 ? c : a];
      for (int64_t j = 0; j < k; j++) {
        mpz_srcptr x = V[j * ns + ps];
        if (mpz_sgn(x)) mpz_addmul(pacc_at(&P_, no, (int32_t)(base + j), key[r]), w, x);
      }
    }
  }
  proj_t *o = calloc(1, sizeof *o);
  o->lo = malloc(sizeof(int32_t) * (size_t)(P_.n + 1)), o->hi = malloc(sizeof(int32_t) * (size_t)(P_.n + 1));
  o->key = malloc(sizeof(int32_t) * (size_t)(P_.n + 1));
  o->num = malloc(sizeof(int64_t) * (size_t)(P_.n + 1)), o->den = malloc(sizeof(int64_t) * (size_t)(P_.n + 1));
  o->bigcap = 1024, o->big = malloc(o->bigcap), o->big[0] = 0;
  mpz_t g, nn, dd;
  mpz_init(g), mpz_init(nn), mpz_init(dd);
  for (int64_t e = 0; e < P_.n; e++) {
    if (mpz_sgn(P_.acc[e])) {
      mpz_gcd(g, P_.acc[e], DB);
      mpz_divexact(nn, P_.acc[e], g), mpz_divexact(dd, DB, g);
      const int64_t i = o->n++;
      o->lo[i] = P_.x[e], o->hi[i] = P_.y[e], o->key[i] = P_.key[e];
      if (mpz_fits_slong_p(nn) && mpz_fits_slong_p(dd) && mpz_cmp_si(nn, INT64_MIN) != 0) {
        o->num[i] = mpz_get_si(nn), o->den[i] = mpz_get_si(dd);
      } else {
        const size_t need = mpz_sizeinbase(nn, 10) + mpz_sizeinbase(dd, 10) + 8;
        if (o->biglen + need > o->bigcap) {
          while (o->biglen + need > o->bigcap) o->bigcap *= 2;
          o->big = realloc(o->big, o->bigcap);
        }
        o->biglen += (size_t)gmp_sprintf(o->big + o->biglen, "%Zx %Zx\n", nn, dd);
        o->num[i] = o->nbig++, o->den[i] = 0;
      }
    }
    mpz_clear(P_.acc[e]);
  }
  mpz_clear(g), mpz_clear(nn), mpz_clear(dd);
  free(P_.x), free(P_.y), free(P_.key), free(P_.acc), free(P_.tab);
  for (int64_t i = 0; i < k * ns; i++) mpz_clear(V[i]);
  free(V), mpz_clear(cf);
  mpz_clear(DB), mpz_clear(w), mpz_clear(fac), mpz_clear(t1);
  for (int64_t i = 0; i < nbig; i++) mpz_clear(bn[i]), mpz_clear(bd[i]);
  free(bn), free(bd), free(buf);
  return o;
}


int64_t kimg_project_n(const void *h) { return ((const proj_t *)h)->n; }
int64_t kimg_project_nbig(const void *h) { return ((const proj_t *)h)->nbig; }
const char *kimg_project_big(const void *h) { return ((const proj_t *)h)->big; }
void kimg_project_get(const void *h, int32_t *lo, int32_t *hi, int32_t *key, int64_t *num, int64_t *den) {
  const proj_t *o = h;
  memcpy(lo, o->lo, sizeof(int32_t) * (size_t)o->n), memcpy(hi, o->hi, sizeof(int32_t) * (size_t)o->n);
  memcpy(key, o->key, sizeof(int32_t) * (size_t)o->n);
  memcpy(num, o->num, sizeof(int64_t) * (size_t)o->n), memcpy(den, o->den, sizeof(int64_t) * (size_t)o->n);
}
void kimg_project_free(void *h) {
  proj_t *o = h;
  if (!o) return;
  free(o->lo), free(o->hi), free(o->key), free(o->num), free(o->den), free(o->big), free(o);
}

/* ---- kfr2.py's two passes over every record, modulo P = 2^31 - 1 (vp < 2^31, y and s < 2^31)
   kimg_at: M[lo][hi] += (vp * y[key]) mod P, and M[hi][lo] too off the diagonal (Block.at; the caller reduces M mod P;
   int64 holds 2^32 such terms).
   kimg_sketch: S[h[e]][key] += (vp * s[e]) mod P with e = lo * n + hi (lineality's CountSketch; S is m x K, row-major).
   kimg_any: 1 if some record's key has flag[key] != 0. */
void kimg_at(int64_t m, const int32_t *lo, const int32_t *hi, const int32_t *key, const int32_t *vp, int64_t n,
             const int64_t *y, int64_t P, int64_t *M) {
  for (int64_t r = 0; r < m; r++) {
    const int64_t t = (int64_t)(((uint64_t)vp[r] * (uint64_t)y[key[r]]) % (uint64_t)P);
    M[(int64_t)lo[r] * n + hi[r]] += t;
    if (lo[r] != hi[r]) M[(int64_t)hi[r] * n + lo[r]] += t;
  }
}

void kimg_sketch(int64_t m, const int32_t *lo, const int32_t *hi, const int32_t *key, const int32_t *vp, int64_t n,
                 const int64_t *h, const int64_t *s, int64_t K, int64_t P, int64_t *S) {
  for (int64_t r = 0; r < m; r++) {
    const int64_t e = (int64_t)lo[r] * n + hi[r];
    S[h[e] * K + key[r]] += (int64_t)(((uint64_t)vp[r] * (uint64_t)s[e]) % (uint64_t)P);
  }
}

int64_t kimg_any(int64_t m, const int32_t *key, const uint8_t *flag) {
  for (int64_t r = 0; r < m; r++)
    if (flag[key[r]]) return 1;
  return 0;
}

/* ---- row scans without a per-block row index (kfr2.py's propagate and exact_rows)
   kimg_rowhit: hit[lo] = hit[hi] = 1 for the records with flag[key]; returns their number.
   kimg_select_rows: the records with flag[key] and a row in rowflag (lo or hi): their number, and with out their
   indices in ascending order. */
int64_t kimg_rowhit(int64_t m, const int32_t *lo, const int32_t *hi, const int32_t *key, const uint8_t *flag,
                    uint8_t *hit) {
  int64_t c = 0;
  for (int64_t r = 0; r < m; r++)
    if (flag[key[r]]) hit[lo[r]] = 1, hit[hi[r]] = 1, c++;
  return c;
}

int64_t kimg_select_rows(int64_t m, const int32_t *lo, const int32_t *hi, const int32_t *key, const uint8_t *flag,
                         const uint8_t *rowflag, int64_t *out) {
  int64_t c = 0;
  for (int64_t r = 0; r < m; r++)
    if (flag[key[r]] && (rowflag[lo[r]] || rowflag[hi[r]])) {
      if (out) out[c] = r;
      c++;
    }
  return c;
}

/* ---- kfr2.py's propagate without Python conditions (v10). The conditions of a probe: for a block's rows Z (zero diagonal
   on V, rowflag), every entry (a, c) with a or c in Z must vanish on V; a CountSketch of them over the entries:
   kimg_cond_sketch (modulo P = 2^31 - 1): for each record with flag[key] and a row in rowflag, e = lo * n + hi:
     Sk[hb[e]][t] += ((sb[e] * vp) mod P) * Vk[key][t]      (Sk: m x v uint64, folded below 2^32; the caller reduces)
   kimg_gacc_*: an m x ns accumulator of rationals for the exact sketch;
   kimg_cond_exact: for each record with col = colmap[key] >= 0 and a row in rowflag:
     G[hb[e]][col] += sb[e] * value        (exact: integers over the block's DB, added to G as rationals a block)
   kimg_gacc_text: the m * ns entries "num den", row-major, one a line (malloc'ed; kimg_free). */
void kimg_cond_sketch(int64_t m, const int32_t *lo, const int32_t *hi, const int32_t *key, const int32_t *vp, int64_t n,
                      const uint8_t *flag, const uint8_t *rowflag, const int32_t *hb, const int64_t *sb,
                      const int64_t *Vk, int64_t v, uint64_t *Sk) {
  for (int64_t r = 0; r < m; r++) {
    if (!flag[key[r]] || !(rowflag[lo[r]] || rowflag[hi[r]])) continue;
    const int64_t e = (int64_t)lo[r] * n + hi[r];
    const uint64_t w = ((uint64_t)sb[e] * (uint64_t)vp[r]) % 2147483647ULL;
    uint64_t *s = Sk + (int64_t)hb[e] * v;
    const int64_t *vk = Vk + (int64_t)key[r] * v;
    for (int64_t t = 0; t < v; t++) s[t] = fold31(s[t] + w * (uint64_t)vk[t]);
  }
}

typedef struct {
  int64_t m, ns;
  mpq_t *G;      /* m * ns */
  mpz_t *loc;    /* m * ns, one block's integers */
  int64_t *touched, ntouched;
  uint8_t *mark;
} gacc_t;

void *kimg_gacc_new(int64_t m, int64_t ns) {
  gacc_t *g = calloc(1, sizeof *g);
  g->m = m, g->ns = ns;
  const size_t N = (size_t)(m * ns);
  g->G = malloc(sizeof(mpq_t) * (N + 1)), g->loc = malloc(sizeof(mpz_t) * (N + 1));
  g->touched = malloc(sizeof(int64_t) * (N + 1)), g->mark = calloc(N + 1, 1);
  for (size_t i = 0; i < N; i++) mpq_init(g->G[i]), mpz_init(g->loc[i]);
  return g;
}

void kimg_gacc_free(void *h) {
  gacc_t *g = h;
  if (!g) return;
  const size_t N = (size_t)(g->m * g->ns);
  for (size_t i = 0; i < N; i++) mpq_clear(g->G[i]), mpz_clear(g->loc[i]);
  free(g->G), free(g->loc), free(g->touched), free(g->mark), free(g);
}

int kimg_cond_exact(void *h, int64_t m, const int32_t *lo, const int32_t *hi, const int32_t *key, const int64_t *num,
                    const int64_t *den, int64_t nbig, const char *big_text, int64_t n, const int64_t *colmap,
                    const uint8_t *rowflag, const int32_t *hb, const int64_t *sb) {
  gacc_t *g = h;
  mpz_t *bn = NULL, *bd = NULL;
  char *buf = NULL;
  size_t cap = 0;
  if (nbig > 0) {
    bn = malloc(sizeof(mpz_t) * (size_t)nbig), bd = malloc(sizeof(mpz_t) * (size_t)nbig);
    const char *p = big_text;
    for (int64_t i = 0; i < nbig; i++) {
      mpz_init(bn[i]), mpz_init(bd[i]);
      if (!(p = next_int_base(p, bn[i], &buf, &cap, 16)) || !(p = next_int_base(p, bd[i], &buf, &cap, 16))) return -2;
    }
  }
  mpz_t DB, w, fac, t1;
  mpz_init_set_ui(DB, 1), mpz_init(w), mpz_init(fac), mpz_init(t1);
  int64_t lastden = 1, nsel = 0;
  for (int64_t r = 0; r < m; r++) {
    if (colmap[key[r]] < 0 || !(rowflag[lo[r]] || rowflag[hi[r]])) continue;
    nsel++;
    if (den[r] == lastden) continue;
    if (den[r] > 0) {
      lastden = den[r];
      if (!mpz_divisible_ui_p(DB, (unsigned long)den[r])) mpz_lcm_ui(DB, DB, (unsigned long)den[r]);
    } else {
      if (num[r] < 0 || num[r] >= nbig) return -3;
      mpz_lcm(DB, DB, bd[num[r]]);
    }
  }
  if (nsel) {
    lastden = 0;
    g->ntouched = 0;
    for (int64_t r = 0; r < m; r++) {
      const int64_t col = colmap[key[r]];
      if (col < 0 || !(rowflag[lo[r]] || rowflag[hi[r]])) continue;
      if (col >= g->ns) return -4;
      if (den[r] > 0) {
        if (den[r] != lastden) {
          mpz_divexact_ui(fac, DB, (unsigned long)den[r]);
          lastden = den[r];
        }
        mpz_mul_si(w, fac, (long)num[r]);
      } else {
        mpz_divexact(t1, DB, bd[num[r]]);
        mpz_mul(w, t1, bn[num[r]]);
      }
      const int64_t e = (int64_t)lo[r] * n + hi[r];
      const int64_t at = (int64_t)hb[e] * g->ns + col;
      if (!g->mark[at]) g->mark[at] = 1, g->touched[g->ntouched++] = at;
      addmul_si(g->loc[at], w, sb[e]);
    }
    mpq_t q;
    mpq_init(q);
    for (int64_t i = 0; i < g->ntouched; i++) {
      const int64_t at = g->touched[i];
      if (mpz_sgn(g->loc[at])) {
        mpz_set(mpq_numref(q), g->loc[at]);
        mpz_set(mpq_denref(q), DB);
        mpq_canonicalize(q);
        mpq_add(g->G[at], g->G[at], q);
      }
      mpz_set_ui(g->loc[at], 0);
      g->mark[at] = 0;
    }
    mpq_clear(q);
  }
  mpz_clear(DB), mpz_clear(w), mpz_clear(fac), mpz_clear(t1);
  for (int64_t i = 0; i < nbig; i++) mpz_clear(bn[i]), mpz_clear(bd[i]);
  free(bn), free(bd), free(buf);
  return 0;
}

char *kimg_gacc_text(void *h) {
  gacc_t *g = h;
  size_t len = 0, ocap = 1 << 20;
  char *out = malloc(ocap);
  const int64_t N = g->m * g->ns;
  for (int64_t i = 0; i < N; i++) {
    const size_t need = mpz_sizeinbase(mpq_numref(g->G[i]), 16) + mpz_sizeinbase(mpq_denref(g->G[i]), 16) + 8;
    if (len + need > ocap) {
      while (len + need > ocap) ocap *= 2;
      out = realloc(out, ocap);
    }
    len += (size_t)gmp_sprintf(out + len, "%Zx %Zx\n", mpq_numref(g->G[i]), mpq_denref(g->G[i]));
  }
  out[len] = 0;
  return out;
}

void kimg_free(char *p) { free(p); }

/* kimg_diag (v11): the diagonal entries as functionals on V modulo P = 2^31 - 1, for the rows' zero-diagonal test:
   Dg[lo][t] += vp * Vk[key][t] for the records with lo = hi and flag[key] (Dg: n x v uint64, folded below 2^32). */
void kimg_diag(int64_t m, const int32_t *lo, const int32_t *hi, const int32_t *key, const int32_t *vp,
               const uint8_t *flag, const int64_t *Vk, int64_t v, uint64_t *Dg) {
  for (int64_t r = 0; r < m; r++) {
    if (lo[r] != hi[r] || !flag[key[r]]) continue;
    uint64_t *d = Dg + (int64_t)lo[r] * v;
    const int64_t *vk = Vk + (int64_t)key[r] * v;
    const uint64_t w = (uint64_t)vp[r];
    for (int64_t t = 0; t < v; t++) d[t] = fold31(d[t] + w * (uint64_t)vk[t]);
  }
}

/* ---- kimg_face (v12): the exact rows of a probe's face (kfr2.py run_probe / exact_rows in C). For the block's entries
   (a, c) with a face row (rowflag) on one side and a live row (liveflag) on the other, the exact images over the basis:
     Img[lo][hi][t] = sum_records (value * DB) * Bi[col][t]
   Returns a malloc'ed text: first line DB, then a line "lo hi x_0 ... x_{v-1}" for every such entry with a nonzero
   image (kimg_free); DB and the x in HEXADECIMAL (v16), lo and hi decimal. The caller scales x_t by its basis vector's 1 / (DB * S_t). */
char *kimg_face(const void *h, int64_t n, int64_t m, const int32_t *lo, const int32_t *hi, const int32_t *key,
                const int64_t *num, const int64_t *den, const int64_t *colmap, int64_t nbig, const char *big_text,
                const uint8_t *rowflag, const uint8_t *liveflag) {
  const basis_t *B = h;
  const int64_t v = B->v;
  mpz_t *bn = NULL, *bd = NULL;
  char *buf = NULL;
  size_t cap = 0;
  if (nbig > 0) {
    bn = malloc(sizeof(mpz_t) * (size_t)nbig), bd = malloc(sizeof(mpz_t) * (size_t)nbig);
    const char *p = big_text;
    for (int64_t i = 0; i < nbig; i++) {
      mpz_init(bn[i]), mpz_init(bd[i]);
      if (!(p = next_int_base(p, bn[i], &buf, &cap, 16)) || !(p = next_int_base(p, bd[i], &buf, &cap, 16))) return NULL;
    }
  }
#define FACE_SEL(r) (colmap[key[r]] >= 0 && ((rowflag[lo[r]] && liveflag[hi[r]]) || (rowflag[hi[r]] && liveflag[lo[r]])))
  mpz_t DB, w, fac, t1;
  mpz_init_set_ui(DB, 1), mpz_init(w), mpz_init(fac), mpz_init(t1);
  int64_t lastden = 1;
  for (int64_t r = 0; r < m; r++) {
    if (!FACE_SEL(r) || den[r] == lastden) continue;
    if (den[r] > 0) {
      lastden = den[r];
      if (!mpz_divisible_ui_p(DB, (unsigned long)den[r])) mpz_lcm_ui(DB, DB, (unsigned long)den[r]);
    } else {
      if (num[r] < 0 || num[r] >= nbig) return NULL;
      mpz_lcm(DB, DB, bd[num[r]]);
    }
  }
  mpz_t **acc = calloc((size_t)(n * n), sizeof(mpz_t *));
  int64_t *order = NULL, nord = 0, cord = 0;
  lastden = 0;
  for (int64_t r = 0; r < m; r++) {
    if (!FACE_SEL(r)) continue;
    const int64_t col = colmap[key[r]];
    if (col >= B->s) return NULL;
    if (den[r] > 0) {
      if (den[r] != lastden) {
        mpz_divexact_ui(fac, DB, (unsigned long)den[r]);
        lastden = den[r];
      }
      mpz_mul_si(w, fac, (long)num[r]);
    } else {
      mpz_divexact(t1, DB, bd[num[r]]);
      mpz_mul(w, t1, bn[num[r]]);
    }
    const int64_t e = (int64_t)lo[r] * n + hi[r];
    if (!acc[e]) {
      acc[e] = malloc(sizeof(mpz_t) * (size_t)v);
      for (int64_t t = 0; t < v; t++) mpz_init(acc[e][t]);
      if (nord == cord) { cord = cord ? 2 * cord : 1024; order = realloc(order, sizeof(int64_t) * (size_t)cord); }
      order[nord++] = e;
    }
    const mpz_t *b = (const mpz_t *)&B->Bi[col * v];
    for (int64_t t = 0; t < v; t++)
      if (mpz_sgn(b[t])) mpz_addmul(acc[e][t], w, b[t]);
  }
#undef FACE_SEL
  size_t len = 0, ocap = 1 << 16;
  char *out = malloc(ocap);
  len += (size_t)gmp_sprintf(out + len, "%Zx\n", DB);
  for (int64_t i = 0; i < nord; i++) {
    const int64_t e = order[i];
    mpz_t *x = acc[e];
    int any = 0;
    size_t need = 64;
    for (int64_t t = 0; t < v; t++) any |= mpz_sgn(x[t]) != 0, need += mpz_sizeinbase(x[t], 16) + 3;
    if (any) {
      if (len + need > ocap) {
        while (len + need > ocap) ocap *= 2;
        out = realloc(out, ocap);
      }
      len += (size_t)sprintf(out + len, "%lld %lld", (long long)(e / n), (long long)(e % n));
      for (int64_t t = 0; t < v; t++) len += (size_t)gmp_sprintf(out + len, " %Zx", x[t]);
      out[len++] = '\n';
    }
    for (int64_t t = 0; t < v; t++) mpz_clear(x[t]);
    free(x);
  }
  out[len] = 0;
  free(acc), free(order);
  mpz_clear(DB), mpz_clear(w), mpz_clear(fac), mpz_clear(t1);
  for (int64_t i = 0; i < nbig; i++) mpz_clear(bn[i]), mpz_clear(bd[i]);
  free(bn), free(bd), free(buf);
  return out;
}

/* ---- kimg_modimg (v18): a block at an exact direction modulo a prime p < 2^62, without the exact image (whose entries
   reach 7e5 bits at SU(3) L12): M[lo][hi] = sum over the records with dflag[key] of (value mod p) * dres[key], mirrored.
   bigres[i]: the block's big value i modulo p. M: n x n uint64, zeroed by the caller. */
static inline uint64_t mulmod62(uint64_t a, uint64_t b, uint64_t p) { return (uint64_t)((unsigned __int128)a * b % p); }

static uint64_t invmod62(uint64_t a, uint64_t p) {
  __int128 t = 0, nt = 1, r = (__int128)p, nr = (__int128)(a % p);
  while (nr) {
    const __int128 q = r / nr;
    __int128 x = t - q * nt;
    t = nt, nt = x;
    x = r - q * nr;
    r = nr, nr = x;
  }
  if (t < 0) t += (__int128)p;
  return (uint64_t)t;
}

void kimg_modimg(int64_t n, int64_t m, const int32_t *lo, const int32_t *hi, const int32_t *key, const int64_t *num,
                 const int64_t *den, const uint64_t *bigres, const uint8_t *dflag, const uint64_t *dres, uint64_t p,
                 uint64_t *M) {
  uint64_t cden[256], cinv[256];
  memset(cden, 0, sizeof cden);
  for (int64_t r = 0; r < m; r++) {
    if (!dflag[key[r]]) continue;
    uint64_t v;
    if (den[r] > 0) {
      int64_t nm = num[r] % (int64_t)p;
      if (nm < 0) nm += (int64_t)p;
      v = (uint64_t)nm;
      if (den[r] != 1) {
        const uint64_t dd = (uint64_t)den[r];
        const unsigned h = (unsigned)((dd * 0x9E3779B97F4A7C15ULL) >> 56);
        if (cden[h] != dd) cden[h] = dd, cinv[h] = invmod62(dd % p, p);
        v = mulmod62(v, cinv[h], p);
      }
    } else
      v = bigres[num[r]];
    const uint64_t t = mulmod62(v, dres[key[r]], p);
    uint64_t *e = M + (int64_t)lo[r] * n + hi[r];
    uint64_t s = *e + t;
    if (s >= p) s -= p;
    *e = s;
  }
  for (int64_t a = 0; a < n; a++)
    for (int64_t c = a + 1; c < n; c++) M[c * n + a] = M[a * n + c];
}

/* ---- v19 (kfr2.py's probes on large supports): which images vanish. The basis there is known to K bits only, so an
   image that is zero comes out as rounding noise; the zeros are read off modulo P = 2^31 - 1 from the same basis
   modulo P (Vk: K x v, the reduced echelon vectors on the same free columns).
   mask[(a * n + c) * v + t] = 1 when sum over the records (a, c) of vp * Vk[key][t] is nonzero modulo P (both (a, c)
   and (c, a) are set). mask: n*n*v bytes, zeroed by the caller. Returns 0, or a negative error. */
int kimg_pmask(int64_t n, int64_t v, int64_t m, const int32_t *lo, const int32_t *hi, const int32_t *key,
               const int32_t *vp, const int64_t *colmap, const int64_t *Vk, int64_t P, uint8_t *mask) {
  if (P != 2147483647LL) return -1;
  uint64_t *pm = calloc((size_t)(n * n * v) + 1, sizeof(uint64_t));
  if (!pm) return -5;
  for (int64_t r = 0; r < m; r++) {
    if (colmap[key[r]] < 0) continue;
    uint64_t *pe = pm + ((int64_t)lo[r] * n + hi[r]) * v;
    const int64_t *vk = Vk + (int64_t)key[r] * v;
    const uint64_t pr = (uint64_t)vp[r];
    for (int64_t t = 0; t < v; t++) pe[t] = fold31(pe[t] + pr * (uint64_t)vk[t]);
  }
  for (int64_t a = 0; a < n; a++)
    for (int64_t c = a; c < n; c++) {
      const uint64_t *pe = pm + (a * n + c) * v;
      for (int64_t t = 0; t < v; t++)
        if (pe[t] % 2147483647ULL) mask[(a * n + c) * v + t] = 1, mask[(c * n + a) * v + t] = 1;
    }
  free(pm);
  return 0;
}
