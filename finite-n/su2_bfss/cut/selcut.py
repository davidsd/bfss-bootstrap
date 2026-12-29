#!/usr/bin/env python3
"""selcut.py CANDIDATES.tsv SELECTION.txt OUT.txt Q2 H2

Option (a) of PROGRESS 2026-11-28 05:05: from the rows stage's candidate list (MQM_ROWS_DUMP_CANDIDATES) and its
selection (MQMSEL1), drop the selected relations of the dynamical generators whose multiplier grows too fast:
generator Q with 2g >= Q2, generator H with 2g >= H2 (g = #X + #Pi/2 of the multiplier). The rest is written as a
selection file with the same signature and candidate count (the rows stage takes a subset as it is).
Python 3.6 (cluster A's system python)."""
import collections
import sys

dump, sel, out, q2, h2 = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
cand = []
with open(dump) as f:
    head = f.readline().rstrip("\n").split("\t")
    assert head[:6] == ["candidate", "family", "generator", "side", "multiplier", "growth2"], head
    for line in f:
        p = line.rstrip("\n").split("\t")
        assert int(p[0]) == len(cand)
        cand.append((p[1], p[2].split(" ")[0], int(p[3]), p[4], int(p[5])))
with open(sel) as f:
    magic, sig, n, a = f.readline().split()
    taken = [int(x) for x in f.read().split()]
assert magic == "MQMSEL1" and int(n) == len(cand) and int(a) == len(taken), (magic, n, a, len(cand), len(taken))
thr = {"Q": q2, "H": h2}
fam_order = []
stat = collections.OrderedDict()
for c in cand:
    if c[0] not in stat:
        stat[c[0]] = [c[1], c[2], 0, 0, 0, 0]  # generator, side, candidates, candidates over, selected, selected over
    s = stat[c[0]]
    s[2] += 1
    if c[1] in thr and c[4] >= thr[c[1]]:
        s[3] += 1
kept, dropped = [], []
hist = collections.defaultdict(lambda: [0, 0])  # (generator, growth2) -> selected, candidates
for c in cand:
    hist[(c[1], c[2], c[4])][1] += 1
labels = collections.Counter()
for t in taken:
    c = cand[t]
    stat[c[0]][4] += 1
    hist[(c[1], c[2], c[4])][0] += 1
    if c[1] in thr and c[4] >= thr[c[1]]:
        stat[c[0]][5] += 1
        dropped.append(t)
        labels[(c[0], c[3], c[4])] += 1
    else:
        kept.append(t)
print("cut: generator Q 2g >= %d, generator H 2g >= %d" % (q2, h2))
print("%-18s %-10s %4s %10s %10s %9s %9s" % ("family", "generator", "side", "candidates", "over cut", "selected", "dropped"))
for k, s in stat.items():
    print("%-18s %-10s %4d %10d %10d %9d %9d" % (k, s[0], s[1], s[2], s[3], s[4], s[5]))
print("selected %d, dropped %d, kept %d" % (len(taken), len(dropped), len(kept)))
print("selected / candidates by generator, side and 2g of the multiplier:")
for g in ("H", "Q"):
    for side in (0, 1):
        row = sorted((k[2], v) for k, v in hist.items() if k[0] == g and k[1] == side)
        if row:
            print("  %s side %d: %s" % (g, side, "  ".join("%d:%d/%d" % (x, v[0], v[1]) for x, v in row)))
print("dropped selected relations by multiplier (largest counts first):")
for (fam, lab, g2), k in labels.most_common(60):
    print("  %6d  %-14s 2g=%-3d %s" % (k, fam, g2, lab))
with open(out + ".tmp", "w") as f:
    f.write("%s %s %s %d\n" % (magic, sig, n, len(kept)))
    f.write("".join("%d\n" % t for t in kept))
import os
os.replace(out + ".tmp", out)
with open(out + ".dropped", "w") as f:
    f.write("".join("%d\t%s\t%s\t%d\n" % (t, cand[t][0], cand[t][3], cand[t][4]) for t in dropped))
