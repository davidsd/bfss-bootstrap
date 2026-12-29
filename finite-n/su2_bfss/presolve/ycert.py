#!/usr/bin/env python3
# SU(2) runs 2026-11-28: the blocks that carry a solver's dual matrix (yMat of an SDPA-DD output): at "dUNBD" /
# primal infeasible it is the growing certificate; its weight per block says which blocks are inconsistent.
#   ycert.py DD_OUT RED_BLOCKS_MAP SRC_BLOCKS_MAP [top]
import sys, re
import numpy as np
out, redmap, srcmap = sys.argv[1:4]; top = int(sys.argv[4]) if len(sys.argv) > 4 else 25
def blocks_of(text):
    depth = 0; start = None; res = []
    for i, ch in enumerate(text):
        if ch == '{':
            depth += 1
            if depth == 2: start = i
        elif ch == '}':
            if depth == 2 and start is not None:
                res.append(text[start:i + 1]); start = None
            depth -= 1
    return res
t = open(out).read()
iy = t.index("\nyMat"); ix = t.index("\nxMat")
mats = {}
for name, seg in (("X", t[ix:iy]), ("Y", t[iy:])):
    seg = seg[seg.index("{"):]
    bl = blocks_of(seg)
    tr = []
    for b in bl:
        rows = re.findall(r"\{([^{}]*)\}", b)
        if not rows:   # a 1 x 1 or diagonal block written flat
            v = np.array([float(x) for x in re.findall(r"[-+0-9.eE]+", b)]); tr.append((float(v.sum()), float(np.abs(v).max()), len(v), float(v.min())))
            continue
        M = np.array([[float(x) for x in r.replace(",", " ").split()] for r in rows])
        w = np.linalg.eigvalsh((M + M.T) / 2) if M.shape[0] == M.shape[1] else np.array([0.0])
        tr.append((float(np.trace(M)) if M.shape[0] == M.shape[1] else 0.0, float(np.abs(M).max()), M.shape[0], float(w.min())))
    mats[name] = tr
red = {}
for line in open(redmap):
    if line.startswith("#") or not line.strip(): continue
    a = line.split("\t"); red[int(a[0])] = (int(a[1]), int(a[2]), int(a[3]))
src = {}
for line in open(srcmap):
    a = line.rstrip("\n").split("\t")
    if a[0].isdigit(): src[int(a[0])] = (a[1], a[2], a[5])
Y = mats["Y"]; X = mats["X"]
tot = sum(max(y[0], 0) for y in Y)
print("blocks: X %d, Y %d; total trace Y %.3e; phase line: %s" % (len(X), len(Y), tot, re.search(r"phase.value\s*=\s*(\S+)", t).group(1)))
order = sorted(range(len(Y)), key=lambda i: -Y[i][0])
print("the blocks carrying Y (share of trace; new block -> input sdp block (0-based engine number), rows, irrep name; smallest eigenvalue of X there):")
for i in order[:top]:
    nb = i + 1; inp = red.get(nb, (0, 0, 0))
    s = src.get(inp[0] - 1, ("?", "?", "?"))
    print("  %6.2f%%  block %3d -> input %3d (engine block %s) rows %4d of %s  %s   trace Y %.3e  min eig X %.3e" % (100 * Y[i][0] / tot if tot else 0, nb, inp[0], s[0], Y[i][2], s[2], s[1][:44], Y[i][0], X[i][3]))
