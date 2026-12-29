#!/usr/bin/env python3
"""kaffine: the affine space {E y = 0 (the exact rows), y_unit = 1} at high precision, ahead of kfr (
2026-11-26). Free keys from the rows' reduced echelon form modulo 2^31 - 1 (nullmodp, the same as kfr.py's), then hpnull
(FLINT nfloat LU at --prec bits): Y = [y0 | one column per free key] (y0 zero at the free keys), saved as hi/lo
doubles. kexport_hp.py --affine drops the columns of kfr's cuts (kfr cuts at free keys only, so the map stays valid).
SU(3) L10 check: the reduced island equals the exact engine's to ~1e-15 (job 7847).

usage: kaffine.py ROWS_OR_PREPARE_PAYLOAD OUT.npz --nullmodp BIN --hpnull BIN [--unit 0] [--prec 256] [--threads 32]
"""
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from su2elim import read_section  # noqa: E402
import kexport_hp as kh  # noqa: E402
from fractions import Fraction


def main():
    src, out = sys.argv[1], sys.argv[2]
    t0 = time.time()

    def note(msg):
        print(f"[{time.time() - t0:8.1f} s] {msg}", flush=True)

    sec = None
    for name in ("equalities", "exact"):
        raw = read_section(src, name, False)
        if raw is not None:
            sec = raw.decode("latin-1")
            break
    if sec is None:
        raise SystemExit("no equalities/exact section")
    rows = {}
    for line in sec.split("\n")[1:]:
        if not line:
            continue
        r, k, v = line.split("\t")
        if v.endswith("i"):
            raise SystemExit("a row with an imaginary part: not handled")
        rows.setdefault(int(r), {})[int(k)] = Fraction(v)
    E_rows = [rows[r] for r in sorted(rows)]
    K = None
    for name, field in (("sdp", "variables"), ("rows", "keys_total")):
        raw = read_section(src, name, False)
        if raw is None:
            continue
        for l in raw.decode().split("\n")[1:]:
            f = l.split("\t")
            if len(f) >= 3 and f[0] == field:
                K = int(f[2])
        if K:
            break
    unit = int(kh.arg("--unit", "0"))
    note(f"{src}: {len(E_rows)} rows, {K} keys, unit key {unit}")
    out_dir = os.path.dirname(os.path.abspath(out))
    sys.argv[2] = out_dir  # hp_affine writes its temporary files there
    nrows = len(E_rows)
    del rows
    Yh, Yl, free, piv = kh.hp_affine(E_rows, K, unit, note, return_keys=True)  # empties E_rows (memory)
    np.savez(out, Yh=Yh, Yl=Yl, free=free, piv=piv, K=K, unit=unit, rows=nrows)
    note(f"saved {out}: {Yh.shape[1] - 1} free keys")


if __name__ == "__main__":
    main()
