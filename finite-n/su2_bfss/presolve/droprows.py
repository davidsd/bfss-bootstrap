#!/usr/bin/env python3
# SU(2) runs 2026-11-28 (diagnosis): an SDPA problem without its TOP rows: the rows whose diagonal entry has no
# constant and depends only on the top variables (input variables >= TOPVAR, the weight-16 free keys). What is left is
# a principal submatrix of every block (a relaxation); variables left without any entry are removed (they must have
# c = 0).   droprows.py IN OUT RED_VARS_MAP TOPVAR
import sys
src, dst, vmap, topvar = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
inp = {}
for line in open(vmap):
    if line.startswith("#") or not line.strip(): continue
    a = line.split(); inp[int(a[0])] = int(a[1])
def fl(t):
    e = t.find("e"); return float(t[:24] + t[e:]) if e > 24 else float(t)
with open(src) as f:
    head = [f.readline() for _ in range(5)]
    m = int(head[1].split()[0]); nb = int(head[2].split()[0]); sizes = [int(x) for x in head[3].split()]
    const = [[False] * s for s in sizes]; low = [[False] * s for s in sizes]; any_ = [[False] * s for s in sizes]
    for line in f:
        p = line.split(None, 4)
        if len(p) < 5 or p[2] != p[3]: continue
        b, r, j = int(p[1]) - 1, int(p[2]) - 1, int(p[0])
        if fl(p[4]) == 0: continue
        any_[b][r] = True
        if j == 0: const[b][r] = True
        elif inp[j] < topvar: low[b][r] = True
drop = [[any_[b][r] and not const[b][r] and not low[b][r] for r in range(sizes[b])] for b in range(nb)]
remap = []; newsizes = []
for b in range(nb):
    k = 0; mp = []
    for r in range(sizes[b]):
        if drop[b][r]: mp.append(0)
        else: k += 1; mp.append(k)
    remap.append(mp); newsizes.append(k)
keepb = [b for b in range(nb) if newsizes[b] > 0]; bmap = {b: i + 1 for i, b in enumerate(keepb)}
used = set(); n = 0
tmp = dst + ".body"
with open(src) as f, open(tmp, "w", buffering=1 << 22) as o:
    for _ in range(5): f.readline()
    for line in f:
        p = line.split(None, 4)
        if len(p) < 5: continue
        b = int(p[1]) - 1; r, c = remap[b][int(p[2]) - 1], remap[b][int(p[3]) - 1]
        if not r or not c: continue
        used.add(int(p[0])); n += 1
        o.write("%s %d %d %d %s" % (p[0], bmap[b], r, c, p[4] if p[4].endswith("\n") else p[4] + "\n"))
cl = head[4].split()
gone = [j for j in range(1, m + 1) if j not in used]
bad = [j for j in gone if fl(cl[j - 1]) != 0]
vnew = {j: i + 1 for i, j in enumerate(j for j in range(1, m + 1) if j in used)}
with open(tmp) as f, open(dst + ".tmp", "w", buffering=1 << 22) as o:
    o.write('"droprows (top rows out) of: %s"\n' % head[0].strip().strip('"')[:120])
    o.write("%d\n%d\n%s\n" % (len(vnew), len(keepb), " ".join(str(newsizes[b]) for b in keepb)))
    o.write(" ".join(cl[j - 1] for j in range(1, m + 1) if j in used) + "\n")
    for line in f:
        p = line.split(None, 1); j = int(p[0])
        o.write(("%d " % vnew[j] if j else "0 ") + p[1])
import os
os.remove(tmp); os.replace(dst + ".tmp", dst)
print("rows %d -> %d (dropped %d top rows); blocks %d -> %d (largest %d); variables %d -> %d; entries %d" % (
    sum(sizes), sum(newsizes), sum(sizes) - sum(newsizes), nb, len(keepb), max(newsizes), m, len(vnew), n))
print("variables left without entries (removed):", [(j, inp[j]) for j in gone], "; with an objective coefficient:", bad)
