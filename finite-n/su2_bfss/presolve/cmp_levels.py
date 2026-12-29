#!/usr/bin/env python3
# SU(2) runs 2026-11-28 (diagnosis): are the relations of a higher level consistent with a lower level's?
# Lower map: k = sum_f A[k][f] f (f in F_lo). Higher map: k = sum_g B[k][g] g (g in F_hi). The lower relations are
# among the higher ones, so for every key k the lower map solves:  B[k] = sum_f A[k][f] B[f]   (B[f] = e_f if f is
# free at the higher level too). Residuals relative to the row's scale.     cmp_levels.py ELIM_LO ELIM_HI
import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "elim"))
import su2elim as S
import gmpy2
from gmpy2 import mpfr, mpz
gmpy2.get_context().precision = 1200
def val(t):
    if b"/" in t:
        p, q = t.split(b"/"); return mpfr(mpz(p.decode())) / mpfr(mpz(q.decode()))
    return mpfr(mpz(t.decode()))
def load(path, keep=None):
    free = [int(x) for x in S.read_section(path, "free").decode().split("\n")[1:] if x.strip()]
    rows = {}
    for line in S.section_lines(path, "solved"):
        a = line.rstrip(b"\n").split(b"\t")
        if len(a) != 3 or not a[0].lstrip(b"-").isdigit(): continue
        k = int(a[0])
        if keep is not None and k not in keep: continue
        rows.setdefault(k, {})[int(a[1])] = val(a[2])
    return free, rows
flo, A = load(sys.argv[1])
keys_lo = set(A) | set(flo)
fhi, B = load(sys.argv[2], keep=keys_lo)
fhi_set = set(fhi)
print("lower: %d free keys, %d solved; higher: %d free keys (%d of them among the lower level's keys), %d of the lower keys solved there" % (
    len(flo), len(A), len(fhi), len([g for g in fhi if g in keys_lo]), len(B)))
print("lower free keys still free at the higher level: %s" % sorted(f for f in flo if f in fhi_set))
print("lower free keys solved at the higher level: %s" % sorted(f for f in flo if f not in fhi_set))
missing = [k for k in keys_lo if k not in B and k not in fhi_set]
print("lower keys that are neither free nor solved at the higher level: %d %s" % (len(missing), missing[:10]))
def hi(k):
    return {k: mpfr(1)} if k in fhi_set else B.get(k, {})
worst = (mpfr(0), None); bad = 0; n = 0; hist = {}
for k, row in A.items():
    if k not in B and k not in fhi_set: continue
    acc = {}
    scale = mpfr(0)
    for f, a in row.items():
        for g, b in hi(f).items():
            acc[g] = acc.get(g, mpfr(0)) + a * b
            scale = max(scale, abs(a * b))
    tgt = hi(k)
    for g, b in tgt.items():
        scale = max(scale, abs(b))
    res = max((abs(acc.get(g, mpfr(0)) - tgt.get(g, mpfr(0))) for g in set(acc) | set(tgt)), default=mpfr(0))
    rel = res / scale if scale > 0 else res
    n += 1
    e = int(gmpy2.floor(gmpy2.log10(rel))) if rel > 0 else -999
    hist[max(e, -400) // 50 * 50] = hist.get(max(e, -400) // 50 * 50, 0) + 1
    if rel > mpfr("1e-200"): bad += 1
    if rel > worst[0]: worst = (rel, k)
print("keys compared: %d; relative residual above 1e-200: %d; worst %s at key %s" % (n, bad, "{0:.3e}".format(worst[0]), worst[1]))
print("histogram of log10(relative residual), bins of 50:", sorted(hist.items()))
