#!/usr/bin/env python3
# SU(2) runs 2026-11-28 (diagnosis): the DIAGONAL entries of an SDPA problem X = sum_j F_j w_j - F_0 >= 0 as a linear
# program: X_rr(w) >= 0 for every row is necessary. If even that is infeasible, the Farkas certificate names the rows
# (blocks) whose diagonals contradict each other.   diaglp.py PROBLEM [BLOCKS.spin]
import sys
import numpy as np
from scipy.optimize import linprog
src = sys.argv[1]
names = {}
if len(sys.argv) > 2:
    for line in open(sys.argv[2]):
        a = line.split()
        if a: names[int(a[0])] = "engine block %s spin label %s SO(9) %s" % (a[1], a[2], a[3])
with open(src) as f:
    f.readline(); m = int(f.readline().split()[0]); nb = int(f.readline().split()[0]); sizes = [int(x) for x in f.readline().split()]; f.readline()
    off = np.concatenate([[0], np.cumsum(sizes)]); N = int(off[-1])
    A = np.zeros((N, m)); b = np.zeros(N)
    for line in f:
        p = line.split(None, 4)
        if len(p) < 5 or p[2] != p[3]: continue
        r = int(off[int(p[1]) - 1]) + int(p[2]) - 1
        v = float(p[4][:24] + (p[4][p[4].find("e"):] if "e" in p[4][24:] else "")) if len(p[4]) > 30 else float(p[4])
        j = int(p[0])
        if j == 0: b[r] = v
        else: A[r, j - 1] = v
print("rows %d, variables %d; diagonal of the constant: %d positive, %d negative, %d zero" % (N, m, (b > 0).sum(), (b < 0).sum(), (b == 0).sum()))
# maximise t subject to A w - b >= t s_r, with s_r the row's scale (so that t is relative), |w| <= 1e8
s = np.maximum(np.abs(A).max(axis=1), np.abs(b)); s[s == 0] = 1.0
res = linprog(c=np.concatenate([np.zeros(m), [-1.0]]), A_ub=np.hstack([-A, s[:, None]]), b_ub=-b,
              bounds=[(None, None)] * m + [(None, 1.0)], method="highs")
print("LP status:", res.status, res.message[:60], "| best margin t = %.3e" % (-res.fun if res.fun is not None else float("nan")))
if res.fun is not None and -res.fun < -1e-9:
    y = -res.ineqlin.marginals
    idx = np.argsort(-y)[:25]
    print("INFEASIBLE on the diagonals alone. Rows in the certificate (weight, block, row in block):")
    for r in idx:
        if y[r] <= 1e-12: break
        bk = int(np.searchsorted(off, r, side="right")); print("  %.3e  block %d row %d  %s" % (y[r], bk, r - off[bk - 1] + 1, names.get(bk, "")))
else:
    w = res.x[:m]
    print("diagonals alone are feasible; |w| max %.3e" % np.abs(w).max())
    y = -res.ineqlin.marginals
    print("rows that hold the margin at %.1e (weights sum %.3e): a nonnegative combination of diagonals that cannot be made positive" % (-res.fun, y.sum()))
    comb = y @ A; cb = y @ b
    print("  the combination as a linear form: |coefficients| max %.2e (relative to sum_r y_r |A_r| max %.2e), constant %.3e" % (np.abs(comb).max(), (y[:, None] * np.abs(A)).sum(axis=0).max(), cb))
    for r in np.argsort(-y)[:30]:
        if y[r] <= 1e-9 * y.max(): break
        bk = int(np.searchsorted(off, r, side="right"))
        nzv = np.nonzero(A[r])[0]
        print("  %.3e  block %d row %d of %d  %s | diagonal: constant %.2e, %d variables, value at w %.2e" % (y[r], bk, r - off[bk - 1] + 1, sizes[bk - 1], names.get(bk, ""), b[r], len(nzv), A[r] @ w - b[r]))
    zr = np.where((np.abs(A).max(axis=1) == 0) & (b == 0))[0]
    print("rows whose diagonal is identically zero: %d" % len(zr), [(int(np.searchsorted(off, r, side="right")), int(r - off[np.searchsorted(off, r, side="right") - 1] + 1)) for r in zr[:12]])
    neg = np.where((np.abs(A).max(axis=1) == 0) & (b > 0))[0]
    print("rows whose diagonal is a negative constant (X_rr = -F0_rr < 0): %d" % len(neg), [(int(np.searchsorted(off, r, side="right")), int(r - off[np.searchsorted(off, r, side="right") - 1] + 1), float(b[r])) for r in neg[:12]])
