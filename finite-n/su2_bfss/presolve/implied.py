#!/usr/bin/env python3
# SU(2) runs 2026-11-28 (diagnosis): the relations that a higher level's solved map implies among keys that were free
# at the lower level. Keys f (free below, solved above): f = sum_g B[f][g] g over the higher free keys. A vector n with
# sum_f n_f B[f] = 0 on the keys that are NOT lower keys is a relation among lower keys alone:
#     sum_f n_f f = sum_f n_f (part of B[f] on the lower free keys).     implied.py ELIM_LO ELIM_HI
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
def free_of(path): return [int(x) for x in S.read_section(path, "free").decode().split("\n")[1:] if x.strip()]
flo, fhi = free_of(sys.argv[1]), free_of(sys.argv[2])
lokeys = set(flo)
for line in S.section_lines(sys.argv[1], "solved"):
    a = line.split(b"\t", 1)
    if a[0].isdigit(): lokeys.add(int(a[0]))
newly = [f for f in flo if f not in fhi]
rows = {f: {} for f in newly}
for line in S.section_lines(sys.argv[2], "solved"):
    a = line.rstrip(b"\n").split(b"\t")
    if len(a) == 3 and a[0].isdigit() and int(a[0]) in rows: rows[int(a[0])][int(a[1])] = val(a[2])
top = sorted(g for g in fhi if g not in lokeys)
low = sorted(g for g in fhi if g in lokeys)
print("keys free below and solved above: %s; higher free keys: %d lower-level ones, %d new ones" % (newly, len(low), len(top)))
for f in newly:
    r = rows[f]
    print("  key %d: %d terms; on lower-level free keys: %s; largest |coefficient| on new keys %s" % (
        f, len(r), {g: "{0:.4e}".format(r[g]) for g in low if g in r and r[g] != 0}, "{0:.3e}".format(max(abs(r.get(g, mpfr(0))) for g in top))))
# left null space of M[f][g], g in top, by elimination with full pivoting on scaled rows
M = [[rows[f].get(g, mpfr(0)) for g in top] for f in newly]
n = len(newly); T = [[mpfr(1) if i == j else mpfr(0) for j in range(n)] for i in range(n)]
scale = [max(abs(x) for x in r) or mpfr(1) for r in M]
M = [[x / scale[i] for x in r] for i, r in enumerate(M)]; T = [[x / scale[i] for x in r] for i, r in enumerate(T)]
rank = 0; used = []
for col in range(len(top)):
    piv = max(range(rank, n), key=lambda i: abs(M[i][col]), default=None)
    if piv is None or abs(M[piv][col]) < mpfr("1e-200"): continue
    M[rank], M[piv] = M[piv], M[rank]; T[rank], T[piv] = T[piv], T[rank]
    for i in range(n):
        if i != rank and M[i][col] != 0:
            c = M[i][col] / M[rank][col]
            M[i] = [x - c * y for x, y in zip(M[i], M[rank])]; T[i] = [x - c * y for x, y in zip(T[i], T[rank])]
    rank += 1
    if rank == n: break
print("rank of the %d x %d coefficient matrix on the new keys: %d  (residual rows' largest entries: %s)" % (
    n, len(top), rank, ["{0:.1e}".format(max(abs(x) for x in M[i])) for i in range(rank, n)]))
for i in range(rank, n):
    v = T[i]; m = max(abs(x) for x in v); v = [x / m for x in v]
    rhs = {}
    for f, c in zip(newly, v):
        for g in low:
            if g in rows[f]: rhs[g] = rhs.get(g, mpfr(0)) + c * rows[f][g]
    if len(sys.argv) > 3 and not any(abs(c) > mpfr("1e-100") for c in rhs.values()):
        piv = max(range(len(newly)), key=lambda j: abs(v[j]))
        with open("%s.R%d" % (sys.argv[3], i - rank + 1), "w") as fo:
            fo.write("%d : %s\n" % (newly[piv], " ; ".join("%d %s" % (f, "{0:.300e}".format(-c / v[piv])) for j, (f, c) in enumerate(zip(newly, v)) if j != piv and abs(c) > mpfr("1e-100"))))
    print("IMPLIED RELATION %d: %s = %s" % (i - rank + 1, " ".join("%+.12f*k%d" % (float(c), f) for f, c in zip(newly, v) if abs(c) > mpfr("1e-100")),
          " ".join("%+.6e*k%d" % (float(c), g) for g, c in rhs.items() if abs(c) > mpfr("1e-100")) or "0"))
