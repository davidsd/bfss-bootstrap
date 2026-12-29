"""aff2npz.py HPNULL_IN AFF_OUT OUT.npz (2026-11-28): the affine map affine.npz of kaffine.py from hpnull's
input (rows, pivots, free keys) and the solution hpnull/hpnull2 wrote (X = E_P^-1 [E_F | b], hi + lo doubles), built as
kexport_hp.hp_affine does it: Y = [y0 | basis over the free keys] over all K keys, no column scaling (its default),
unit key 0, rows = m - 1. For L12, where hpnull's single-threaded LU could not end inside 614400's wall time and
hpnull2 ran on cluster A instead."""
import sys
import numpy as np


def main():
    fin, fout, out = sys.argv[1], sys.argv[2], sys.argv[3]
    with open(fin, "rb") as f:
        m, K, nnz = (int(x) for x in np.fromfile(f, dtype=np.int64, count=3))
        f.seek(24 + 32 * nnz)
        unit_row = int(np.fromfile(f, dtype=np.int64, count=1)[0])
        piv = np.fromfile(f, dtype=np.int64, count=m)
        nf = int(np.fromfile(f, dtype=np.int64, count=1)[0])
        free = np.fromfile(f, dtype=np.int64, count=nf)
        assert len(free) == nf and f.read(1) == b"", "trailing bytes in the hpnull input"
    with open(fout, "rb") as f:
        mm, c = (int(x) for x in np.fromfile(f, dtype=np.int64, count=2))
        Xh = np.fromfile(f, dtype=np.float64, count=mm * c).reshape(mm, c)
        Xl = np.fromfile(f, dtype=np.float64, count=mm * c).reshape(mm, c)
        assert f.read(1) == b"", "trailing bytes in the solution"
    assert mm == m and c == nf + 1 and unit_row == m - 1, (mm, m, c, nf, unit_row)
    assert np.isfinite(Xh).all() and np.isfinite(Xl).all(), "non-finite entries"
    f_ = nf
    Yh = np.zeros((K, 1 + f_)); Yl = np.zeros((K, 1 + f_))
    Yh[piv, 0], Yl[piv, 0] = Xh[:, f_], Xl[:, f_]
    Yh[piv, 1:], Yl[piv, 1:] = -Xh[:, :f_], -Xl[:, :f_]
    Yh[free, 1 + np.arange(f_)] = 1.0
    np.savez(out, Yh=Yh, Yl=Yl, free=free, piv=piv, K=K, unit=0, rows=m - 1)
    print(f"saved {out}: K {K}, {m} pivots, {f_} free keys, max |Y| {np.abs(Yh).max():.3e}")


if __name__ == "__main__":
    main()
