#!/usr/bin/env python3
"""kobj_from_hpin.py (2026-11-29): objective_x.txt and objective_y.txt of an export, as kexport_hp2.py
writes them after its hpmap step, from the map stored at the head of hp_sdpa.in (int64 K, c; Yh, Yl: K x c doubles)
and the state's small fields (kstate_small.py): for an observable sum_k v_k <key k>, the values
sum_k v_k (Yh[k, j] + Yl[k, j]) in exact rationals, 30 digits. With SIZES=1 also the first lines of
problem_exact.dat-s (title, variables, blocks, sizes, the x objective), the sizes read from the block records of the
complete hp_sdpa.in.
usage: kobj_from_hpin.py SMALL.pkl HP_SDPA.IN OUTDIR [sizes]"""
import os
import pickle
import struct
import sys
from decimal import Decimal, getcontext
from fractions import Fraction

getcontext().prec = 40
st = pickle.load(open(sys.argv[1], "rb"))
fin, out = sys.argv[2], sys.argv[3]
os.makedirs(out, exist_ok=True)
with open(fin, "rb") as f:
    K, c = struct.unpack("<qq", f.read(16))
    assert K == st["K"], (K, st["K"])

    def row(k, part):
        f.seek(16 + part * K * c * 8 + k * c * 8)
        return struct.unpack(f"<{c}d", f.read(8 * c))

    def objline(cobs):
        vals = [Fraction(0)] * c
        for k, v in cobs.items():
            h, l = row(k, 0), row(k, 1)
            vals = [a + Fraction(v) * (Fraction(x) + Fraction(y)) for a, x, y in zip(vals, h, l)]
        return vals
    fmt = lambda x: format(Decimal(x.numerator) / Decimal(x.denominator), ".30e")
    ox, oy = objline(st["cx"]), objline(st["cy"])
    for nm_, vals, fn in ((st["obs_x"], ox, "objective_x.txt"), (st["obs_y"], oy, "objective_y.txt")):
        with open(os.path.join(out, fn), "w") as w:
            w.write(f"c0 {fmt(vals[0])}\n" + " ".join(fmt(x) for x in vals[1:]) + "\n")
        print(f"{fn}: {nm_}, c0 {float(vals[0]):.15g}, {c - 1} coefficients, largest {max(abs(float(x)) for x in vals[1:]):.6g}")
    if len(sys.argv) > 4 and sys.argv[4] == "sizes":
        size = os.path.getsize(fin)
        f.seek(16 + 2 * K * c * 8)
        nb, = struct.unpack("<q", f.read(8))
        sizes, recs = [], 0
        for b in range(nb):
            n, nr = struct.unpack("<qq", f.read(16))
            sizes.append(n); recs += nr
            f.seek(32 * nr, 1)
        assert f.tell() == size, f"hp_sdpa.in is not complete: blocks end at {f.tell()}, file {size}"
        with open(os.path.join(out, "problem_exact.dat-s"), "w") as w:
            w.write('"kexport_hp: X = sum_j F_j z_j - F_0, z orthonormal coordinates of the affine space, map refined in __float128"\n')
            w.write(f"{c - 1}\n{len(sizes)}\n{' '.join(map(str, sizes))}\n")
            w.write(" ".join(fmt(x) for x in ox[1:]) + "\n")
        print(f"head of problem_exact.dat-s: {c - 1} variables, {nb} blocks (largest {max(sizes)}, {sum(1 for n in sizes if n == 1)} of size 1), {recs} records")
