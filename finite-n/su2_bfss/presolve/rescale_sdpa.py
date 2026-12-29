#!/usr/bin/env python3
"""rescale_sdpa.py IN OUT [--digits 80]

An SDPA sparse problem  X = sum_j F_j w_j - F_0 >= 0, min c . w  with the scaling the mqm_bootstrap engine applies
before it hands a problem to a solver (steps/solve/solve_step.cpp, orthonormal_frame and the exact write), which
gram2sdpa.py + numpresolve.py do not apply (2026-11-28: the L16 preliminary problem had entries from
1e-16 to 3 inside a block; SDPA-DD broke down at iteration 11-15 and GPU SDPB could not factor its first Schur
complement, at 256 and at 512 bits):

  rows       per block and row r:  mag_r = sum over F_0 and every F_j of |F[r][r]|,  d_r = 2^round(-log2(mag_r) / 2),
             the block becomes D F D (a congruence: the same cone);
  variables  per j >= 1:  norm2_j = the squared Frobenius norm of the row-scaled F_j over all blocks (off-diagonal
             entries twice),  s_j = 2^round(-log2(norm2_j) / 2),  F_j -> s_j F_j,  w_j -> w_j / s_j,  c_j -> s_j c_j.

Only powers of two: the numbers change by exact factors. The optimal value is unchanged. Written with --digits
significant digits; OUT.scales lists the exponents (lines "row block r e" and "var j e"). Needs gmpy2.
"""
import argparse
import math
import sys
import time

import gmpy2
from gmpy2 import mpfr


def fl(tok):
    """a long decimal token as float (the leading digits are enough)"""
    e = tok.find("e")
    if e < 0:
        e = tok.find("E")
    return float(tok[:24] + tok[e:]) if e > 24 else float(tok)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("src")
    ap.add_argument("dst")
    ap.add_argument("--digits", type=int, default=80)
    a = ap.parse_args()
    gmpy2.get_context().precision = int(a.digits * 3.33) + 96
    t0 = time.time()

    def say(msg):
        print("[%7.1f s] %s" % (time.time() - t0, msg), flush=True)

    with open(a.src) as f:
        comment = f.readline()
        m = int(f.readline().split()[0])
        nb = int(f.readline().split()[0])
        sizes = [int(x) for x in f.readline().replace(",", " ").replace("(", " ").replace(")", " ").split()]
        cline = f.readline().split()
        if len(sizes) != nb or len(cline) != m or any(s <= 0 for s in sizes):
            raise SystemExit("rescale_sdpa: header not understood (or a diagonal LP block: not handled)")
        mag = [[0.0] * s for s in sizes]
        n = 0
        for line in f:
            p = line.split(None, 4)
            if len(p) < 5:
                continue
            n += 1
            if p[2] == p[3]:
                mag[int(p[1]) - 1][int(p[2]) - 1] += abs(fl(p[4]))
    dexp = [[(int(round(-math.log2(x) / 2.0)) if x > 0 else 0) for x in row] for row in mag]
    zero_rows = sum(1 for row in mag for x in row if x == 0)
    say("pass 1: %d entries; %d variables, %d blocks (largest %d, %d rows); rows with no diagonal entry: %d; row exponents %d to %d" % (
        n, m, nb, max(sizes), sum(sizes), zero_rows, min(min(r) for r in dexp), max(max(r) for r in dexp)))
    norm2 = [0.0] * (m + 1)
    with open(a.src) as f:
        for _ in range(5):
            f.readline()
        for line in f:
            p = line.split(None, 4)
            if len(p) < 5:
                continue
            b = int(p[1]) - 1
            r, c = int(p[2]) - 1, int(p[3]) - 1
            x = math.ldexp(fl(p[4]), dexp[b][r] + dexp[b][c])
            norm2[int(p[0])] += (1.0 if r == c else 2.0) * x * x
    sexp = [0] * (m + 1)
    for j in range(1, m + 1):
        if norm2[j] > 0:
            sexp[j] = int(round(-0.5 * math.log2(norm2[j])))
    say("pass 2: Frobenius norms of the row-scaled matrices 2^%.1f to 2^%.1f (constant 2^%.1f); variable exponents %d to %d" % (
        0.5 * math.log2(min(x for x in norm2[1:] if x > 0)), 0.5 * math.log2(max(norm2[1:])),
        0.5 * math.log2(norm2[0]) if norm2[0] > 0 else float("-inf"), min(sexp[1:]), max(sexp[1:])))
    fmt = "{0:." + str(a.digits - 1) + "e}"
    two = mpfr(2)
    pw = {}

    def scaled(tok, e):
        if e not in pw:
            pw[e] = two ** e
        return fmt.format(mpfr(tok) * pw[e])

    lo, hi = math.inf, -math.inf
    with open(a.src) as f, open(a.dst + ".tmp", "w", buffering=1 << 22) as o:
        for _ in range(5):
            f.readline()
        o.write('"rescale_sdpa (rows 2^e D F D, variables 2^e) of: %s"\n' % comment.strip().strip('"')[:150])
        o.write("%d\n%d\n%s\n" % (m, nb, " ".join(str(s) for s in sizes)))
        o.write(" ".join(("0" if fl(t) == 0 else scaled(t, sexp[j + 1])) for j, t in enumerate(cline)) + "\n")
        for line in f:
            p = line.split(None, 4)
            if len(p) < 5:
                continue
            b = int(p[1]) - 1
            j = int(p[0])
            e = dexp[b][int(p[2]) - 1] + dexp[b][int(p[3]) - 1] + sexp[j]
            o.write("%s %s %s %s %s\n" % (p[0], p[1], p[2], p[3], scaled(p[4].strip(), e)))
    import os
    os.replace(a.dst + ".tmp", a.dst)
    with open(a.dst + ".scales", "w") as o:
        for j in range(1, m + 1):
            o.write("var %d %d\n" % (j, sexp[j]))
        for b in range(nb):
            for r in range(sizes[b]):
                o.write("row %d %d %d\n" % (b + 1, r + 1, dexp[b][r]))
    say("written %s (%.2f GB), %d digits" % (a.dst, os.path.getsize(a.dst) / 1e9, a.digits))
    return 0


if __name__ == "__main__":
    sys.exit(main())
