#!/usr/bin/env python3
"""kobj_extra: the objective vector of another observable for an export written by kexport_hp(2) --affine (
2026-12-08: the x4 minimum at L10, L11, L12).

The export's objective_x.txt / objective_y.txt hold, for the observable sum_k c_k y_k, the values
  o_j = sum_k c_k (Yh[k, keep_j] + Yl[k, keep_j])   (exact rational sums, written with 30 digits; j = 0 is c0)
with Y the affine map (kaffine.py's affine.npz) and keep its columns without kfr's cut keys. This script redoes that sum
for any observable given by its key coefficients, after checking that it reproduces the export's two files character
for character (same map, same columns): the new file is then valid for the same problem_exact.dat-s / ddcache.

usage: kobj_extra.py KFR_STATE.pkl AFFINE.npz EXPORT_DIR NAME "k:v,k:v,..."   -> EXPORT_DIR/objective_NAME.txt
       (KFR_STATE only for K, unit and the cut keys; for kfr2's 86 GB L12 state, a node with ~100 GB)
"""
import pickle
import sys
import time
from decimal import Decimal, getcontext
from fractions import Fraction

import numpy as np

getcontext().prec = 40
T0 = time.time()


def note(msg):
    print(f"[{time.time() - T0:8.1f} s] {msg}", flush=True)


def main():
    if len(sys.argv) != 6:
        raise SystemExit(__doc__)
    st_path, aff_path, exp_dir, name, spec = sys.argv[1:]
    obs = {int(k): Fraction(v) for k, v in (t.split(":") for t in spec.split(","))}
    st = pickle.load(open(st_path, "rb"))
    note(f"state {st_path}: K {st['K']}, unit {st['unit']}, {len(st['cuts'])} cuts; observables in it: "
         f"{st['obs_x']} {dict(st['cx'])}, {st['obs_y']} {dict(st['cy'])}")
    K, unit, cuts = st["K"], st["unit"], list(st["cuts"])
    cx, cy, obs_x, obs_y = dict(st["cx"]), dict(st["cy"]), st["obs_x"], st["obs_y"]
    del st
    A = np.load(aff_path)
    if int(A["K"]) != K or int(A["unit"]) != unit:
        raise SystemExit("the affine map is of another key set")
    free = [int(x) for x in A["free"]]
    pos = {k: j for j, k in enumerate(free)}
    bad = [k for k in cuts if k not in pos]
    if bad:
        raise SystemExit(f"{len(bad)} cuts are not free keys of the map")
    drop = {1 + pos[k] for k in cuts}
    keep = [j for j in range(A["Yh"].shape[1]) if j not in drop]
    need = sorted(set(cx) | set(cy) | set(obs))
    Yh, Yl = A["Yh"][need][:, keep], A["Yl"][need][:, keep]
    row = {k: i for i, k in enumerate(need)}
    note(f"affine map {aff_path}: {len(free)} free keys, {len(drop)} cut, {len(keep) - 1} variables; keys used {need}")

    def objline(cobs):
        vals = []
        for j in range(len(keep)):
            s = Fraction(0)
            for k, v in cobs.items():
                s += Fraction(v) * (Fraction(float(Yh[row[k], j])) + Fraction(float(Yl[row[k], j])))
            vals.append(s)
        return vals

    fmt = lambda x: format(Decimal(x.numerator) / Decimal(x.denominator), ".30e")
    text = lambda vals: f"c0 {fmt(vals[0])}\n" + " ".join(fmt(x) for x in vals[1:]) + "\n"
    for nm, cobs, fn in ((obs_x, cx, "objective_x.txt"), (obs_y, cy, "objective_y.txt")):
        mine, theirs = text(objline(cobs)), open(f"{exp_dir}/{fn}").read()
        if mine != theirs:
            raise SystemExit(f"{fn} ({nm}) NOT reproduced: the map or the columns differ from the export's")
        note(f"{fn} ({nm}) reproduced character for character")
    vals = objline(obs)
    out = f"{exp_dir}/objective_{name}.txt"
    open(out, "w").write(text(vals))
    nz = sum(1 for x in vals[1:] if x != 0)
    note(f"written {out}: c0 {float(vals[0]):.17g}, {len(vals) - 1} coefficients ({nz} nonzero), keys {obs}")


if __name__ == "__main__":
    main()
