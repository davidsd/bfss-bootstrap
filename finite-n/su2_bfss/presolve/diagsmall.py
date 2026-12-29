#!/usr/bin/env python3
# SU(2) runs 2026-11-28 (diagnosis): the diagonal forms of the homogeneous rows (no constant) of the SOURCE export,
# block by block; the smallest set of blocks whose diagonals already admit no positive point.
#   diagsmall.py SRC_PROBLEM SRC_BLOCKS_MAP VARS_MAP [maxsize]
import sys
import numpy as np
from scipy.optimize import linprog
src, bmap, vmap = sys.argv[1:4]; maxsize = int(sys.argv[4]) if len(sys.argv) > 4 else 6
name = {}
for line in open(bmap):
    a = line.rstrip("\n").split("\t")
    if a[0].isdigit(): name[int(a[0]) + 1] = (a[1], a[2].split("|")[0], int(a[5]))
keyof = {}
for line in open(vmap):
    a = line.split()
    keyof[int(a[0])] = int(a[1])
with open(src) as f:
    f.readline(); m = int(f.readline().split()[0]); nb = int(f.readline().split()[0]); sizes = [int(x) for x in f.readline().split()]; f.readline()
    off = np.concatenate([[0], np.cumsum(sizes)]); N = int(off[-1])
    A = np.zeros((N, m)); b = np.zeros(N)
    for line in f:
        p = line.split(None, 4)
        if len(p) < 5 or p[2] != p[3]: continue
        r = int(off[int(p[1]) - 1]) + int(p[2]) - 1
        t = p[4]; e = t.find("e")
        v = float(t[:24] + t[e:]) if e > 24 else float(t)
        j = int(p[0])
        if j == 0: b[r] = v
        else: A[r, j - 1] = v
blk = np.searchsorted(off, np.arange(N), side="right")
hom = (b == 0) & (np.abs(A).max(axis=1) > 0)
top = [j for j in range(m) if keyof[j + 1] >= 25008]
only_top = hom & (np.abs(np.delete(A, top, axis=1)).max(axis=1) == 0)
print("rows %d; homogeneous (no constant) %d; of those on the top keys (>= 25008) alone %d; top variables %d" % (N, hom.sum(), only_top.sum(), len(top)))
def margin(rows):
    Ar = A[rows][:, top]; s = np.abs(Ar).max(axis=1); Ar = Ar / s[:, None]
    res = linprog(c=np.concatenate([np.zeros(len(top)), [-1.0]]), A_ub=np.hstack([-Ar, np.ones((len(rows), 1))]), b_ub=np.zeros(len(rows)),
                  bounds=[(-1, 1)] * len(top) + [(None, 1.0)], method="highs")
    return -res.fun, (-res.ineqlin.marginals if res.status == 0 else None)
rows_all = np.where(only_top)[0]
t, y = margin(rows_all)
print("all %d top-only rows: best common margin %.3e (0: no point makes them all positive)" % (len(rows_all), t))
for cap in (1, 2, 3, maxsize, 12, 30, 80):
    rows = np.array([r for r in rows_all if sizes[blk[r] - 1] <= cap])
    if len(rows) == 0: continue
    t, y = margin(rows)
    print("blocks of at most %d rows: %d top-only rows in %d blocks, margin %.3e" % (cap, len(rows), len(set(blk[rows])), t))
    if t < 1e-9:
        print("  the rows that cannot be positive together (weight, block (engine block, irrep, size), row, the form's largest coefficients by key):")
        for i in np.argsort(-y)[:14]:
            if y[i] <= 1e-9 * y.max(): break
            r = rows[i]; bk = int(blk[r]); co = A[r]
            big = np.argsort(-np.abs(co))[:5]
            print("   %.3f  block %d (%s %s, %d rows) row %d: %s" % (y[i] / y.sum(), bk, name[bk][0], name[bk][1], sizes[bk - 1], r - off[bk - 1] + 1,
                  " ".join("%d:%+.2e" % (keyof[j + 1], co[j]) for j in big if co[j] != 0)))
        break
