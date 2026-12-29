#!/usr/bin/env python3
"""dropchk.py BLOCKS.txt CHECK CALIB XVEC [XVEC ...]

Are the blocks left out of a relaxation positive semidefinite at the relaxation's solutions? (
2026-12-02). If they are, at a direction's touching point, that point is feasible for the full problem too, so the
relaxed and the full support lines of that direction are the same line (up to the solve's accuracy).

BLOCKS.txt: SDPA sparse entry lines "mat block i j value" (1-based, as in the .dat-s file, the upper triangle) of the
blocks to evaluate, taken from the FULL problem (the same variables as the relaxation). CHECK: comma-separated block
numbers to test (the dropped ones); CALIB: comma-separated kept blocks, used to fix the sign convention: the kept
blocks must be PSD at every solution. XVEC: svdir.py's .xvec files (one JSON line per direction, the vector w). Each
block matrix is evaluated as  X(s) = sum_i F_i (s w_i) - F_0  for s = -1 and s = +1; the convention is the sign at
which the kept blocks are PSD (on the L16 problem: s = +1, found 2026-12-02).

Prints, per direction, the smallest eigenvalue of each CHECK block divided by its largest |eigenvalue|, and the
same for the CALIB blocks; at the end the smallest relative eigenvalue of each block over all directions. mpmath, 60 digits.
"""
import json
import sys
from collections import defaultdict

import mpmath as mp

mp.mp.dps = 60


def main():
    bfile, check, calib = sys.argv[1], [int(x) for x in sys.argv[2].split(",")], [int(x) for x in sys.argv[3].split(",")]
    want = set(check) | set(calib)
    F = defaultdict(list)  # block -> [(var, i, j, value)]
    size = defaultdict(int)
    for l in open(bfile):
        t = l.split()
        if len(t) != 5:
            continue
        k, b, i, j = int(t[0]), int(t[1]), int(t[2]), int(t[3])
        if b in want:
            F[b].append((k, i - 1, j - 1, mp.mpf(t[4])))
            size[b] = max(size[b], i, j)
    for b in sorted(want):
        print("block %d: size %d, %d entries" % (b, size[b], len(F[b])))
    worst = {(g, t): {} for g in ("check", "calib") for t in (-1, 1)}
    for xf in sys.argv[4:]:
        for l in open(xf):
            r = json.loads(l)
            w = [mp.mpf(v) for v in r["w"]]
            out = []
            for s in (-1, 1):
                rel = {}
                for b in sorted(want):
                    n = size[b]
                    M = mp.zeros(n, n)
                    for k, i, j, v in F[b]:
                        c = -v if k == 0 else s * w[k - 1] * v
                        M[i, j] += c
                        if i != j:
                            M[j, i] += c
                    ev = mp.eigsy(M, eigvals_only=True)
                    ev = sorted(ev[i] for i in range(n))
                    top = max(abs(ev[0]), abs(ev[-1]))
                    rel[b] = ev[0] / top if top else mp.mpf(0)
                out.append((s, rel))
                for g, bl in (("check", check), ("calib", calib)):
                    for b in bl:
                        worst[(g, s)][b] = min(worst[(g, s)].get(b, mp.inf), rel[b])
            line = "%s %s/%s %s" % (r["obs"], r["k"], r["angles"], r["phase"])
            for s, rel in out:
                line += "  s=%+d check %s calib %s" % (s, " ".join("%.1e" % float(rel[b]) for b in check),
                                                     " ".join("%.1e" % float(rel[b]) for b in calib))
            print(line, flush=True)
    for t in (-1, 1):
        ok = all(v >= 0 for v in worst[("calib", t)].values())
        print("s=%+d: smallest lambda_min/|lambda|_max over all directions: dropped %s; kept %s%s" % (
            t, {b: "%.2e" % float(v) for b, v in worst[("check", t)].items()},
            {b: "%.2e" % float(v) for b, v in worst[("calib", t)].items()},
            "  <- the convention (kept blocks PSD)" if ok else ""))


if __name__ == "__main__":
    main()
