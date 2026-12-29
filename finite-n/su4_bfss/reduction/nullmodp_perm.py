#!/usr/bin/env python3
"""nullmodp_perm.py (2026-12-01): nullmodp with the columns in a given order (NULLMODP_ORDER: a text file,
position -> key; a last column beyond the listed keys, the right-hand side, stays last), so that the leftmost pivots --
and with them the free keys of kaffine.py's map and of kfr2's cuts -- are a chosen well-conditioned set (maxvol.py).
The result is given back in the callers' key numbering, pivots and free columns ascending (rows and columns of the
echelon block permuted with them). usage (as nullmodp): nullmodp_perm.py IN OUT THREADS; NULLMODP_REAL = the binary."""
import os, subprocess, sys
import numpy as np
fin, fout, th = sys.argv[1], sys.argv[2], sys.argv[3]
order = np.loadtxt(os.environ["NULLMODP_ORDER"], dtype=np.int64)
real = os.environ["NULLMODP_REAL"]
with open(fin, "rb") as f:
    m, K1, P, nnz = (int(x) for x in np.fromfile(f, dtype=np.int64, count=4))
    a = np.fromfile(f, dtype=np.int64, count=3 * nnz).reshape(nnz, 3)
n = len(order)
if K1 not in (n, n + 1) or sorted(order.tolist()) != list(range(n)):
    sys.stderr.write(f"nullmodp_perm: order of {n} keys does not fit {K1} columns\n"); sys.exit(3)
ordx = np.concatenate([order, np.arange(n, K1, dtype=np.int64)])
pos = np.empty(K1, dtype=np.int64); pos[ordx] = np.arange(K1)
a[:, 1] = pos[a[:, 1]]
tin, tout = fin + ".perm", fout + ".perm"
with open(tin, "wb") as w:
    np.array([m, K1, P, nnz], dtype=np.int64).tofile(w); a.tofile(w)
del a
r = subprocess.run([real, tin, tout, th], capture_output=True, text=True)
sys.stderr.write(r.stderr)
if r.returncode:
    sys.exit(r.returncode)
with open(tout, "rb") as f:
    rk, nf = (int(x) for x in np.fromfile(f, dtype=np.int64, count=2))
    piv = ordx[np.fromfile(f, dtype=np.int64, count=rk)]
    frc = ordx[np.fromfile(f, dtype=np.int64, count=nf)]
    X = np.fromfile(f, dtype=np.uint64, count=rk * nf).reshape(rk, nf)
pi, fi = np.argsort(piv), np.argsort(frc)
with open(fout, "wb") as w:
    np.array([rk, nf], dtype=np.int64).tofile(w)
    piv[pi].astype(np.int64).tofile(w); frc[fi].astype(np.int64).tofile(w)
    np.ascontiguousarray(X[pi][:, fi]).tofile(w)
os.remove(tin); os.remove(tout)
sys.stderr.write(f"nullmodp_perm: column order {os.environ['NULLMODP_ORDER']}: {rk} pivots, {nf} free columns\n")
