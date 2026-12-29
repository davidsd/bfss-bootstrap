#!/usr/bin/env python3
"""maxvol.py (2026-12-01): a well-conditioned choice of the free keys of the affine space {E y = 0, y_unit = 1}.
The default (nullmodp's leftmost pivots: the last keys free) gives a map Y with entries to 3e20 and hundreds of singular
values below 1e-8 at SU(4) L10/L11, and sdpa-dd's first Schur matrix is not positive definite. Here: from that map
(affine.npz of kaffine.py: Yh + Yl, columns = unit + one per free key) greedy swaps key <-> free key on the largest
entry until every |Y| <= THR (a maximal-volume set up to THR): the map over the new free keys then has entries <= THR.
Arithmetic: numpy longdouble (selection only; the map itself is recomputed by hpnull2 for the chosen keys).
Output ORDER.txt: the keys in the column order for nullmodp_perm.py: unit, the other pivot keys, then the free keys.
maxvol2 (same day): FORCE = keys made free first and kept free (e.g. 1,2: x2 and the kinetic key, so that each
observable is one variable of the export); their columns take no further swaps.
usage: maxvol2.py affine.npz ORDER.txt [THR 2.0] [MAXSWAPS 40000] [FORCE 1,2]"""
import sys, time
import numpy as np
A = np.load(sys.argv[1]); out = sys.argv[2]
thr = float(sys.argv[3]) if len(sys.argv) > 3 else 2.0
cap = int(sys.argv[4]) if len(sys.argv) > 4 else 40000
Y = A["Yh"].astype(np.longdouble) + A["Yl"].astype(np.longdouble)
free = A["free"].astype(np.int64).copy(); unit = int(A["unit"]); K = Y.shape[0]; f = len(free)
t0 = time.time()
print(f"Y {Y.shape}, {f} free keys, unit {unit}; max |Y| {float(np.abs(Y[:, 1:]).max()):.3e}", flush=True)
H = Y[:, 1:]  # a view: the homogeneous columns
n = 0
locked = np.zeros(f, bool)
def pivot(k, j):
    p = H[k, j]
    col = H[:, j] / p
    rowk = Y[k, :].copy()
    rowk[1 + j] = 0
    Y[:, :] -= np.outer(col, rowk)
    H[:, j] = col
    Y[k, :] = 0; H[k, j] = 1
    free[j] = k
force = [int(x) for x in sys.argv[5].split(",")] if len(sys.argv) > 5 else []
for k in force:
    if k in set(free.tolist()):
        j = int(np.nonzero(free == k)[0][0])
    else:
        row = np.abs(H[k, :]).astype(np.float64); row[locked] = 0
        j = int(row.argmax())
        if row[j] == 0:
            raise SystemExit(f"key {k} cannot be made free")
        print(f"forced key {k}: swapped with free key {int(free[j])}, pivot {float(abs(H[k, j])):.3e}")
        pivot(k, j)
    locked[j] = True
while n < cap:
    a = np.abs(H)
    a[:, locked] = 0
    idx = int(a.argmax()); k, j = divmod(idx, f)
    p = H[k, j]
    if abs(p) <= thr:
        break
    pivot(k, j)
    n += 1
    if n % 200 == 0:
        print(f"  {n} swaps, last pivot {float(abs(p)):.3e}, {time.time() - t0:.0f} s", flush=True)
print(f"{n} swaps, max |Y| now {float(np.abs(H).max()):.3e} (threshold {thr}; forced columns: {float(np.abs(H[:, locked]).max()) if locked.any() else 0:.3e}), {time.time() - t0:.0f} s")
assert all(k in set(free.tolist()) for k in force)
assert len(set(free.tolist())) == f and unit not in set(free.tolist())
fs = np.sort(free); isfree = np.zeros(K, bool); isfree[fs] = True
piv = [k for k in range(K) if not isfree[k] and k != unit]
order = np.array([unit] + piv + fs.tolist(), dtype=np.int64)
assert len(order) == K and len(set(order.tolist())) == K
np.savetxt(out, order, fmt="%d")
old = set(A["free"].tolist())
print(f"new free keys: {len(old & set(fs.tolist()))} of {f} kept from the old set; min {fs.min()} max {fs.max()}; written {out}")
c = (H / np.linalg.norm(H.astype(np.float64), axis=0)).astype(np.float64)
s = np.linalg.svd(c, compute_uv=False)
print(f"unit-column map over the new free keys: sigma max {s[0]:.3e} min {s[-1]:.3e}")
