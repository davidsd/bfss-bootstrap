#!/usr/bin/env python3
"""svnext.py OUT.jsonl [--target N] [--tol T] [--res 1000000] [--report]

The next direction of an adaptive support scan (2026-11-28), from the lines svdir.py wrote to OUT.jsonl.
Every pdOPT line gives a half-plane  a x + b y <= bound  and its touching point (x, y), which is on the island. The
island lies between the outer polygon (the half-planes) and the inner polygon (the touching points). For two
neighbouring directions the outer polygon has one vertex V, the inner one the chord P_i P_j; the distance of V from
the chord, in the coordinates  u = x / SX, v = y / SY  in which the island is about one unit wide and high, is what
the drawn outline can still be wrong by there. The next direction is the outward normal of the chord with the
largest such distance (the sandwich rule): its tangent cuts that vertex off, parallel to the chord.

Prints one line:
    NEXT K N gap n      direction K/N (N = --res), the largest gap now, the number of pdOPT directions
    STOP reason         --target directions reached, the largest gap below --tol, or nothing left to refine
SX, SY: svdir.py's, so that a turn K/N means the same direction in both: SX = --sx (its default there, the width
of the x2 island), SY = the observable's width from the lines 1/4 and 3/4 (its --sy auto). The four axis directions
must be in OUT.jsonl. A direction closer than 2e-6 of a turn to a line already there (pdOPT or not) is not proposed: the
bisector of the two neighbours is tried instead, and the pair is left out when that is taken too.
"""
import argparse
import json
import sys
from fractions import Fraction

import mpmath as mp


def read(path):
    rows = {}
    for l in open(path):
        l = l.strip()
        if not l:
            continue
        try:
            r = json.loads(l)
        except json.JSONDecodeError:
            continue
        rows[Fraction(int(r["k"]), int(r["angles"])) % 1] = r        # the last line of a direction wins
    return rows


def analyse(rows, res, sx_arg="8.34337840e-07"):
    """(pairs sorted by gap, n pdOPT, sx, sy); a pair = (gap, K of the proposal or None, turn_i, turn_j)."""
    mp.mp.prec = 400
    ok = {f: r for f, r in rows.items() if r["phase"] == "pdOPT"}
    ax = {}
    for name, f in (("xp", Fraction(0)), ("yp", Fraction(1, 4)), ("xm", Fraction(1, 2)), ("ym", Fraction(3, 4))):
        if f not in ok:
            raise SystemExit("svnext: the pdOPT line of direction %s is missing" % f)
        ax[name] = ok[f]
    hp = lambda r, k: mp.mpf(r[k + "_hp"])
    xmax, xmin = hp(ax["xp"], "bound") / hp(ax["xp"], "a"), hp(ax["xm"], "bound") / hp(ax["xm"], "a")
    ymax, ymin = hp(ax["yp"], "bound") / hp(ax["yp"], "b"), hp(ax["ym"], "bound") / hp(ax["ym"], "b")
    # svdir.py's frame, so that a turn K/N here is the direction K/N there: SX its --sx, SY its --sy auto
    sx, sy = mp.mpf(sx_arg), ymax - ymin
    if not (sx > 0 and sy > 0 and xmax > xmin):
        raise SystemExit("svnext: the island's box is not positive")
    x0, y0 = (xmax + xmin) / 2, (ymax + ymin) / 2
    two_pi = 2 * mp.pi
    L = []
    for f, r in ok.items():
        a, b, h = hp(r, "a"), hp(r, "b"), hp(r, "bound")
        # scaled frame: (a sx) u + (b sy) v <= h - a x0 - b y0, normalised
        nu, nv = a * sx, b * sy
        nn = mp.sqrt(nu * nu + nv * nv)
        t = mp.atan2(nv, nu) / two_pi % 1
        L.append({"t": t, "n": (nu / nn, nv / nn), "h": (h - a * x0 - b * y0) / nn,
                  "p": ((hp(r, "x") - x0) / sx, (hp(r, "y") - y0) / sy)})
    L.sort(key=lambda d: d["t"])
    taken = sorted(float(f) for f in rows)                            # every line, pdOPT or not
    minsep = 2e-6

    def free(turn):
        turn = float(turn) % 1
        return all(min(abs(turn - s), 1 - abs(turn - s)) > minsep for s in taken)

    pairs = []
    n = len(L)
    for i in range(n):
        A, B = L[i], L[(i + 1) % n]
        dt = (B["t"] - A["t"]) % 1
        if n == 1 or dt >= mp.mpf(1) / 2:
            raise SystemExit("svnext: two neighbouring directions are half a turn or more apart")
        (a1, b1), (a2, b2) = A["n"], B["n"]
        det = a1 * b2 - a2 * b1
        if abs(det) < mp.mpf(10) ** -30:
            continue
        V = ((A["h"] * b2 - B["h"] * b1) / det, (a1 * B["h"] - a2 * A["h"]) / det)
        P, Q = A["p"], B["p"]
        d = (Q[0] - P[0], Q[1] - P[1])
        dd = d[0] * d[0] + d[1] * d[1]
        if dd > 0:
            s = ((V[0] - P[0]) * d[0] + (V[1] - P[1]) * d[1]) / dd
            s = min(max(s, mp.mpf(0)), mp.mpf(1))
        else:
            s = mp.mpf(0)
        gap = mp.sqrt((V[0] - P[0] - s * d[0]) ** 2 + (V[1] - P[1] - s * d[1]) ** 2)
        # proposal: the chord's outward normal (the chord turned by -90 degrees), if strictly between the two
        prop = None
        cands = []
        if dd > mp.mpf(10) ** -40:
            tc = mp.atan2(-d[0], d[1]) / two_pi % 1
            if 0 < (tc - A["t"]) % 1 < dt:
                cands.append(tc)
        cands.append((A["t"] + dt / 2) % 1)
        for tc in cands:
            K = int(mp.nint(tc * res)) % res
            if free(Fraction(K, res)) and 0 < (K / res - float(A["t"])) % 1 < float(dt):
                prop = K
                break
        pairs.append((float(gap), prop, float(A["t"]), float(B["t"])))
    pairs.sort(key=lambda p: -p[0])
    return pairs, len(ok), sx, sy


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--target", type=int, default=32)
    ap.add_argument("--tol", type=float, default=0.0)
    ap.add_argument("--res", type=int, default=1000000)
    ap.add_argument("--sx", default="8.34337840e-07", help="svdir.py's --sx (the same value must be used there)")
    ap.add_argument("--report", action="store_true")
    a = ap.parse_args()
    pairs, n, sx, sy = analyse(read(a.out), a.res, a.sx)
    if a.report:
        print("%d pdOPT directions; sx %s sy %s; gaps (u, v units), largest first:" % (n, mp.nstr(sx, 8), mp.nstr(sy, 8)))
        for g, K, t1, t2 in pairs:
            print("  gap %.5f between turns %.6f and %.6f -> %s" % (g, t1, t2, "K %d" % K if K is not None else "no proposal"))
        return 0
    if n >= a.target:
        print("STOP target: %d pdOPT directions, largest gap %.5f" % (n, pairs[0][0] if pairs else 0.0))
        return 0
    for g, K, t1, t2 in pairs:
        if g <= a.tol:
            print("STOP tol: largest refinable gap %.5f <= %g with %d directions" % (g, a.tol, n))
            return 0
        if K is not None:
            print("NEXT %d %d %.5f %d" % (K, a.res, g, n))
            return 0
    print("STOP exhausted: no pair left to refine, %d directions" % n)
    return 0


if __name__ == "__main__":
    sys.exit(main())
