#!/usr/bin/env python3
"""merge_scans.py (2026-11-29): support-scan results on grids of different N put on their common grid.
Input: JSONL files or folders of k*.json (fields N, k, ...); output: one JSONL with N = the least common multiple and
k = k * N / N_in, sorted by k. A direction present twice keeps the record with the smaller |h - h_primal| (the other
is reported). usage: merge_scans.py OUT.jsonl IN [IN ...]"""
import glob, json, math, os, sys
recs = []
for src in sys.argv[2:]:
    files = sorted(glob.glob(os.path.join(src, "k*.json"))) if os.path.isdir(src) else [src]
    for f in files:
        for line in open(f):
            if line.strip().startswith("{"):
                recs.append(json.loads(line))
N = 1
for r in recs:
    N = N * r["N"] // math.gcd(N, r["N"])
out = {}
for r in recs:
    r = dict(r); r["N_run"], r["k_run"] = r["N"], r["k"]
    r["k"] = r["k"] * N // r["N"]; r["N"] = N
    gap = abs(float(r["h"]) - float(r["h_primal"]))
    if r["k"] in out:
        old = out[r["k"]]
        print(f"direction {r['k']} of {N} twice: h {old['h'][:16]} / {r['h'][:16]}; kept the smaller gap")
        if gap >= abs(float(old["h"]) - float(old["h_primal"])):
            continue
    out[r["k"]] = r
with open(sys.argv[1], "w") as w:
    for k in sorted(out):
        w.write(json.dumps(out[k]) + "\n")
print(f"{len(out)} directions on the grid of {N} -> {sys.argv[1]}")
