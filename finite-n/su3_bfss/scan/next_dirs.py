#!/usr/bin/env python3
"""next_dirs.py (2026-11-29): which directions of an (x2, K) support scan to solve next.
Input: the results so far, one JSON object per direction (fields N, k, a, b, phase, h, x, y: direction k of N,
(a, b) = (cos, sin)(2 pi k / N), h the support value, (x, y) the touching point), as a JSONL file or a folder of
k*.json files. For every pair of neighbouring done directions the island's boundary between their touching points lies
in the triangle (touching point 1, the meeting point of the two support lines, touching point 2); the triangle's height
over the chord is the uncertainty of the boundary there. Proposes the middle direction (rounded to a k of N) of the
pairs with the largest height, largest first.
usage: next_dirs.py RESULTS [COUNT] [TOL]     (prints: k, height, the pair; stops below TOL, default 0)
       NEXT_GAP (default 1e-4): the largest difference of the two sides of a direction that did not end pdOPT."""
import glob
import json
import math
import os
import sys

GAP = float(os.environ.get("NEXT_GAP", "1e-4"))


def load(src):
    rows = {}
    files = sorted(glob.glob(os.path.join(src, "k*.json"))) if os.path.isdir(src) else [src]
    for f in files:
        for line in open(f):
            if line.strip():
                r = json.loads(line)
                # accepted: pdOPT, or an end by the solver's precision (SU(3) L12 in double-double: the Schur
                # complement's Cholesky fails near mu 1e-12, phase pFEAS) with the two sides within GAP and the
                # matrix residual small. The support value is the dual side h (the bound): the quad check of L12's
                # x2 max shows the primal side carrying the matrix residual times the dual matrix (6.6e-19 x 1e12).
                ok = r["phase"] == "pdOPT" or (abs(float(r["h"]) - float(r["h_primal"])) <= GAP and r["p_feas_error"] <= 1e-15)
                if ok:
                    rows[r["k"]] = r
                else:
                    print(f"not accepted: k {r['k']} ({r['phase']}, sides {r['h'][:14]} / {r['h_primal'][:14]})")
    return rows


def gaps(rows):
    """[(height, k1, k2, kmid or None)] for neighbouring done directions"""
    ks = sorted(rows)
    N = rows[ks[0]]["N"]
    out = []
    for i, k1 in enumerate(ks):
        k2 = ks[(i + 1) % len(ks)]
        span = (k2 - k1) % N or N
        r1, r2 = rows[k1], rows[k2]
        a1, b1, h1 = float(r1["a"]), float(r1["b"]), float(r1["h"])
        a2, b2, h2 = float(r2["a"]), float(r2["b"]), float(r2["h"])
        p1, p2 = (float(r1["x"]), float(r1["y"])), (float(r2["x"]), float(r2["y"]))
        det = a1 * b2 - a2 * b1
        if span >= N // 2 or abs(det) < 1e-300:
            out.append((float("inf"), k1, k2, (k1 + span // 2) % N if span > 1 else None))
            continue
        v = ((h1 * b2 - h2 * b1) / det, (a1 * h2 - a2 * h1) / det)
        cx, cy = p2[0] - p1[0], p2[1] - p1[1]
        L = math.hypot(cx, cy)
        hgt = abs(cx * (v[1] - p1[1]) - cy * (v[0] - p1[0])) / L if L > 0 else math.hypot(v[0] - p1[0], v[1] - p1[1])
        out.append((hgt, k1, k2, (k1 + span // 2) % N if span > 1 else None))
    return sorted(out, key=lambda t: -t[0])


if __name__ == "__main__":
    rows = load(sys.argv[1])
    count = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    tol = float(sys.argv[3]) if len(sys.argv) > 3 else 0.0
    g = gaps(rows)
    print(f"{len(rows)} directions done; largest boundary uncertainty {g[0][0]:.3e}")
    n = 0
    for hgt, k1, k2, km in g:
        if km is None or hgt <= tol or n >= count:
            continue
        print(f"{km}\t{hgt:.3e}\tbetween {k1} and {k2}")
        n += 1
