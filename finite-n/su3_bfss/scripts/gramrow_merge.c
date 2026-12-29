// gramrow_merge OUT IN1 [IN2 ...] (2026-11-28): merge the per-probe row files of one Gram sector
// (gramrow_<key>.bin, MQMGROW1 records written by plan/gram.cpp: probe, monomial hash, ne, the ne values, FNV-1a 64
// checksum of those) from several jobs into OUT, for the run that finishes the sector to read back. Every record is
// checked (length, ne, checksum); a bad or torn one ends its file's valid part, as the engine's reader does. A record
// whose (probe, hash) is already in OUT is skipped. Prints per input: records valid, new; then the total.
// gramrow_merge -c FILE: check only.
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static uint64_t fnv(const unsigned char* p, size_t n) {
  uint64_t h = 1469598103934665603ull;
  for (size_t i = 0; i < n; ++i) h = (h ^ p[i]) * 1099511628211ull;
  return h;
}

typedef struct { uint64_t q, h; } Key;
static Key* seen = NULL;
static size_t nseen = 0, capseen = 0;
static size_t hsize = 0;
static size_t* table = NULL;  // open addressing: index+1 into seen

static int lookup_insert(uint64_t q, uint64_t h) {  // 1 if new
  if (nseen * 2 >= hsize) {
    size_t ns = hsize ? hsize * 2 : 1 << 16;
    size_t* nt = calloc(ns, sizeof *nt);
    for (size_t i = 0; i < nseen; ++i) {
      size_t at = (seen[i].q * 0x9e3779b97f4a7c15ull ^ seen[i].h) & (ns - 1);
      while (nt[at]) at = (at + 1) & (ns - 1);
      nt[at] = i + 1;
    }
    free(table), table = nt, hsize = ns;
  }
  size_t at = (q * 0x9e3779b97f4a7c15ull ^ h) & (hsize - 1);
  while (table[at]) {
    const Key* k = &seen[table[at] - 1];
    if (k->q == q && k->h == h) return 0;
    at = (at + 1) & (hsize - 1);
  }
  if (nseen == capseen) capseen = capseen ? capseen * 2 : 4096, seen = realloc(seen, capseen * sizeof *seen);
  seen[nseen].q = q, seen[nseen].h = h;
  table[at] = ++nseen;
  return 1;
}

int main(int argc, char** argv) {
  int check = argc >= 2 && strcmp(argv[1], "-c") == 0;
  if (argc < 3) { fprintf(stderr, "usage: gramrow_merge OUT IN... | gramrow_merge -c FILE\n"); return 2; }
  FILE* out = NULL;
  if (!check) {
    out = fopen(argv[1], "wb");
    if (!out) { perror(argv[1]); return 1; }
    fwrite("MQMGROW1", 1, 8, out);
  }
  uint64_t ne0 = 0;
  size_t total = 0;
  unsigned char* rec = NULL;
  size_t reclen = 0;
  for (int a = 2; a < argc; ++a) {
    FILE* in = fopen(argv[a], "rb");
    if (!in) { perror(argv[a]); return 1; }
    char head[8];
    if (fread(head, 1, 8, in) != 8 || memcmp(head, "MQMGROW1", 8) != 0) { fprintf(stderr, "%s: no MQMGROW1 header\n", argv[a]); return 1; }
    size_t valid = 0, fresh = 0;
    for (;;) {
      uint64_t w[3];
      if (fread(w, 8, 3, in) != 3) break;
      if (!ne0) ne0 = w[2];
      if (w[2] != ne0) { fprintf(stderr, "%s: record %zu: ne %llu, not %llu: stop\n", argv[a], valid, (unsigned long long)w[2], (unsigned long long)ne0); break; }
      size_t len = (size_t)(ne0 + 4) * 8;
      if (len != reclen) free(rec), rec = malloc(len), reclen = len;
      memcpy(rec, w, 24);
      if (fread(rec + 24, 1, len - 24, in) != len - 24) { fprintf(stderr, "%s: torn record after %zu\n", argv[a], valid); break; }
      uint64_t ck;
      memcpy(&ck, rec + len - 8, 8);
      if (ck != fnv(rec, len - 8)) { fprintf(stderr, "%s: bad checksum at record %zu: stop\n", argv[a], valid); break; }
      ++valid;
      if (lookup_insert(w[0], w[1])) {
        ++fresh;
        if (out && fwrite(rec, 1, len, out) != len) { perror("write"); return 1; }
      }
    }
    fclose(in);
    total += fresh;
    printf("%s: %zu valid records, %zu new\n", argv[a], valid, fresh);
  }
  if (out && fclose(out) != 0) { perror("close"); return 1; }
  printf("total: %zu distinct records (ne %llu)\n", total, (unsigned long long)ne0);
  return 0;
}
