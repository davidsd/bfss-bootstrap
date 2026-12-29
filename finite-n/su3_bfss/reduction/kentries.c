/* kentries (2026-11-28): the "entries" section of an engine prepare payload (sdp_x2max.bin: sections of
   uint16 name length, name, uint64 length, data; entries = text lines "sdpblock\trow\tcol\tkey\tvalue" after a header
   line) as binary arrays for kfr2.py, which holds the records compactly (SU(3) L12: 3.4e9 records, 90 GB of text;
   kfr.py's Python objects needed ~250 bytes a record).
   Output files OUT.b (int16 block), OUT.r, OUT.c (int16), OUT.k (int32 key), OUT.num, OUT.den (int64: the value as a
   reduced fraction, den > 0), OUT.side (text "index\tvalue\n" for the records whose value is complex (ends in 'i') or
   does not fit int64: their num = den = 0), OUT.info (text: records, side records, blocks, max row, max key).
   Blocks must come in non-decreasing order (checked).
   usage: kentries PAYLOAD OUT */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static FILE *open_out(const char *pre, const char *ext) {
  char p[4096];
  snprintf(p, sizeof p, "%s.%s", pre, ext);
  FILE *f = fopen(p, "wb");
  if (!f) { perror(p); exit(1); }
  setvbuf(f, NULL, _IOFBF, 1 << 22);
  return f;
}

static uint64_t gcd_u(uint64_t a, uint64_t b) {
  while (b) { uint64_t t = a % b; a = b; b = t; }
  return a;
}

/* parse an unsigned decimal into *v; 0 on overflow past INT64_MAX or no digits */
static int parse_u(const char **s, const char *e, uint64_t *v) {
  const char *p = *s;
  unsigned __int128 x = 0;
  int nd = 0;
  while (p < e && *p >= '0' && *p <= '9') {
    x = x * 10 + (unsigned)(*p - '0');
    if (x > (unsigned __int128)INT64_MAX) return 0;
    p++, nd++;
  }
  if (!nd) return 0;
  *s = p;
  *v = (uint64_t)x;
  return 1;
}

int main(int argc, char **argv) {
  if (argc < 3) { fprintf(stderr, "usage: kentries PAYLOAD OUT\n"); return 2; }
  FILE *f = fopen(argv[1], "rb");
  if (!f) { perror(argv[1]); return 1; }
  setvbuf(f, NULL, _IOFBF, 1 << 24);
  /* find the entries section */
  uint64_t start = 0, len = 0;
  for (;;) {
    uint16_t nl;
    if (fread(&nl, 2, 1, f) != 1) { fprintf(stderr, "no entries section\n"); return 1; }
    char name[65536];
    if (fread(name, 1, nl, f) != nl) return 1;
    name[nl] = 0;
    uint64_t l;
    if (fread(&l, 8, 1, f) != 1) return 1;
    if (strcmp(name, "entries") == 0) { start = (uint64_t)ftello(f); len = l; break; }
    if (fseeko(f, (off_t)l, SEEK_CUR)) return 1;
  }
  FILE *ob = open_out(argv[2], "b"), *orr = open_out(argv[2], "r"), *oc = open_out(argv[2], "c"),
       *ok = open_out(argv[2], "k"), *on = open_out(argv[2], "num"), *od = open_out(argv[2], "den"),
       *os = open_out(argv[2], "side");
  uint64_t left = len, n = 0, nside = 0, maxrow = 0, maxkey = 0;
  long lastb = -1, nblocks = 0;
  size_t cap = 1 << 16;
  char *line = malloc(cap);
  int first = 1;
  while (left > 0) {
    /* one line, at most `left` bytes */
    size_t m = 0;
    int ch;
    while (left > 0 && (ch = getc_unlocked(f)) != EOF) {
      left--;
      if (m + 1 >= cap) { cap *= 2; line = realloc(line, cap); }
      if (ch == '\n') break;
      line[m++] = (char)ch;
    }
    line[m] = 0;
    if (first) { first = 0; continue; }
    if (m == 0) continue;
    /* five tab-separated fields */
    char *fld[5];
    int nf = 0;
    fld[nf++] = line;
    for (size_t i = 0; i < m && nf < 5; i++)
      if (line[i] == '\t') { line[i] = 0; fld[nf++] = line + i + 1; }
    if (nf != 5) { fprintf(stderr, "record %llu: %d fields\n", (unsigned long long)n, nf); return 1; }
    long b = strtol(fld[0], NULL, 10), r = strtol(fld[1], NULL, 10), c = strtol(fld[2], NULL, 10);
    long k = strtol(fld[3], NULL, 10);
    if (b < lastb) { fprintf(stderr, "record %llu: block %ld after %ld (not sorted)\n", (unsigned long long)n, b, lastb); return 1; }
    if (b != lastb) nblocks++, lastb = b;
    if (b > 32767 || r > 32767 || c > 32767 || r < 0 || c < 0 || k < 0 || k > 2147483647L) {
      fprintf(stderr, "record %llu: index out of range\n", (unsigned long long)n); return 1;
    }
    if ((uint64_t)r > maxrow) maxrow = (uint64_t)r;
    if ((uint64_t)c > maxrow) maxrow = (uint64_t)c;
    if ((uint64_t)k > maxkey) maxkey = (uint64_t)k;
    int16_t b16 = (int16_t)b, r16 = (int16_t)r, c16 = (int16_t)c;
    int32_t k32 = (int32_t)k;
    const char *v = fld[4], *e = v + strlen(v);
    int64_t num = 0, den = 0;
    int side = 1;
    if (e > v && e[-1] != 'i') {
      const char *p = v;
      int neg = 0;
      if (*p == '-') neg = 1, p++;
      else if (*p == '+') p++;
      uint64_t a, d = 1;
      if (parse_u(&p, e, &a)) {
        int okv = 1;
        if (p < e && *p == '/') {
          p++;
          if (!parse_u(&p, e, &d) || d == 0) okv = 0;
        }
        if (okv && p == e) {
          uint64_t g = gcd_u(a, d);
          if (g > 1) a /= g, d /= g;
          num = neg ? -(int64_t)a : (int64_t)a;
          den = (int64_t)d;
          side = 0;
        }
      }
    }
    if (side) {
      num = 0, den = 0;
      fprintf(os, "%llu\t%s\n", (unsigned long long)n, v);
      nside++;
    }
    fwrite(&b16, 2, 1, ob), fwrite(&r16, 2, 1, orr), fwrite(&c16, 2, 1, oc), fwrite(&k32, 4, 1, ok);
    fwrite(&num, 8, 1, on), fwrite(&den, 8, 1, od);
    n++;
  }
  FILE *fs[] = {ob, orr, oc, ok, on, od, os};
  for (int i = 0; i < 7; i++)
    if (fclose(fs[i])) { perror("close"); return 1; }
  FILE *oi = open_out(argv[2], "info");
  fprintf(oi, "records\t%llu\nside\t%llu\nblocks\t%ld\nmaxrow\t%llu\nmaxkey\t%llu\nstart\t%llu\nlength\t%llu\n",
          (unsigned long long)n, (unsigned long long)nside, nblocks, (unsigned long long)maxrow,
          (unsigned long long)maxkey, (unsigned long long)start, (unsigned long long)len);
  fclose(oi);
  fprintf(stderr, "kentries: %llu records (%llu side), %ld blocks, max row %llu, max key %llu\n", (unsigned long long)n,
          (unsigned long long)nside, nblocks, (unsigned long long)maxrow, (unsigned long long)maxkey);
  return 0;
}
