#!/usr/bin/env python3
"""certblocks.py (2026-12-01): where an infeasibility certificate lives. From an sdpa-dd result (yMat = the
dual matrix Y) and the export (problem_exact.dat-s: X = sum_j F_j z_j - F_0): per block <F_0, Y_b> (its share of the
dual objective), tr Y_b and the block's label (blocks.map). usage: certblocks.py KX RESULT [TOP 25]"""
import re, sys
import numpy as np
kx, res = sys.argv[1], sys.argv[2]
top = int(sys.argv[3]) if len(sys.argv) > 3 else 25
with open(kx + "/problem_exact.dat-s") as f:
    f.readline(); m = int(f.readline().split()[0]); nb = int(f.readline().split()[0]); sizes = [int(x) for x in f.readline().split()]; f.readline()
    F0 = [np.zeros((abs(s), abs(s))) for s in sizes]
    for line in f:
        if line.startswith("0 "):
            _, b, r, c, v = line.split()
            b, r, c, v = int(b) - 1, int(r) - 1, int(c) - 1, float(v)
            F0[b][r, c] = v; F0[b][c, r] = v
txt = open(res).read()
y = txt.split("yMat =")[1]
nums = np.array([float(t) for t in re.findall(r"[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?", y)])
at = 0
rows = []
for b, s in enumerate(sizes):
    n = abs(s)
    Y = nums[at:at + n * n].reshape(n, n) if s > 0 else np.diag(nums[at:at + n])
    at += n * n if s > 0 else n
    rows.append((float((F0[b] * Y).sum()), float(np.trace(Y)), n, b + 1))
assert at <= len(nums) <= at + 8, (at, len(nums))  # the timing lines after yMat carry a few numbers
lab = {}
try:
    for l in open(kx + "/blocks.map"):
        t = l.rstrip("\n").split("\t")
        lab[int(t[0])] = (t[1], t[2], t[3] if len(t) > 3 else "")
except Exception as e:
    print("blocks.map:", e)
tot = sum(r[0] for r in rows)
print(f"dual objective F_0.Y = {tot:.6e} over {nb} blocks; tr Y = {sum(r[1] for r in rows):.3e}")
rows.sort(key=lambda r: -abs(r[0]))
acc = 0.0
for sh, tr, n, b in rows[:top]:
    acc += sh
    print(f"block {b:4d} size {n:4d}  F0.Y {sh:+.4e} ({sh / tot:+.3f}, cumulative {acc / tot:+.3f})  tr Y {tr:.3e}  {lab.get(b, ('', '', ''))}")
pos = sum(r[0] for r in rows if r[0] > 0); neg = sum(r[0] for r in rows if r[0] < 0)
print(f"positive shares {pos:.4e}, negative shares {neg:.4e}")
