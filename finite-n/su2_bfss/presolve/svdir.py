#!/usr/bin/env python3
"""svdir.py BASE.dat-s OBJROWS.json OBS K N OUT.jsonl [--sx SX] [--sy SY|auto] [--bits 256] [--eps 1e-20] [--reuse F] [--retry]

One direction of the support scan of (x2, OBS) at SU(2) BFSS level 16 with GPU SDPB on the GPU (
2026-11-28). BASE is a presolved and rescaled problem (min sense, any objective line); its objective is replaced in
memory by the direction's, so the 7 GB file is read but never rewritten:

    theta = 2 pi K / N,  a = cos(theta) / SX,  b = sin(theta) / SY,   maximise  a x2 + b OBS
    objective line  c = -(a c_x2 + b c_OBS)  (rows from objrows.py, key "c_rs"),   minimise c . w
    bound = a c0_x2 + b c0_OBS - objValDual   (an upper bound of the maximum; -objValPrimal is the value reached)
    touching point: x = c0_x2 + c_x2 . w,  y = c0_OBS + c_OBS . w  with w = xVec of the solution.

A JSON line with the engine's MQM_SCAN_CACHE fields (k, angles, theta, sx, sy, a, b, phase, bound, x, y, seconds) is
appended to OUT.jsonl (what figs/su2_figs.py reads), and OUT.jsonl.xvec gets the solution vector of the direction.
--sy auto: SY = the observable's width from the lines K/N = 1/4 and 3/4 already in OUT.jsonl (those two directions
do not depend on SY). Run with SDPB_GPU_SDPA_GRAM=0 (the SYRK path fails on these problems).
"""
import argparse
import json
import os
import sys
import time
from fractions import Fraction

import mpmath as mp


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("base"); ap.add_argument("objrows"); ap.add_argument("obs")
    ap.add_argument("k", type=int); ap.add_argument("n", type=int); ap.add_argument("out")
    ap.add_argument("--sx", default="8.34337840e-07")
    ap.add_argument("--sy", default="1")
    ap.add_argument("--bits", type=int, default=256)
    ap.add_argument("--eps", default="1e-20")
    ap.add_argument("--reuse", default=None,
                    help="another observable's OUT.jsonl: on the x2 axis (K/N = 0 or 1/2) the problem does not depend on "
                         "OBS, so its pdOPT line and solution vector (.xvec) of this direction are used instead of a solve")
    ap.add_argument("--cache", default=None,
                    help="a folder for the parsed problem (a pickle per problem file and limb count; reading the 7 GB "
                         "text takes a minute and 8 processes, the pickle seconds)")
    ap.add_argument("--retry", action="store_true",
                    help="solve again a direction whose lines in OUT are all not pdOPT (the readers take a direction's last line)")
    a = ap.parse_args()
    t0 = time.time()
    fr = Fraction(a.k, a.n) % 1
    done = set()
    lines = []
    if os.path.exists(a.out):
        for l in open(a.out):
            try:
                r = json.loads(l)
            except json.JSONDecodeError:
                continue
            lines.append(r)
            if r["phase"] == "pdOPT" or not a.retry:
                done.add(Fraction(int(r["k"]), int(r["angles"])) % 1)
    if fr in done:
        print("direction %d/%d is already in %s: nothing to do" % (a.k, a.n, a.out))
        return 0
    mp.mp.prec = 600
    sx = mp.mpf(a.sx)
    if a.sy == "auto":
        top = [r for r in lines if Fraction(int(r["k"]), int(r["angles"])) % 1 == Fraction(1, 4) and r["phase"] == "pdOPT"]
        bot = [r for r in lines if Fraction(int(r["k"]), int(r["angles"])) % 1 == Fraction(3, 4) and r["phase"] == "pdOPT"]
        if not top or not bot:
            raise SystemExit("svdir: --sy auto needs the pdOPT lines 1/4 and 3/4 in %s" % a.out)
        ymax = mp.mpf(top[-1]["bound_hp"]) / mp.mpf(top[-1]["b_hp"])
        ymin = mp.mpf(bot[-1]["bound_hp"]) / mp.mpf(bot[-1]["b_hp"])
        sy = ymax - ymin
        if not sy > 0:
            raise SystemExit("svdir: the observable's width from %s is not positive" % a.out)
    else:
        sy = mp.mpf(a.sy)
    # the direction; exact zeros and ones on the axes
    q = fr * 4
    theta = 2 * mp.pi * fr
    co = {0: 1, 1: 0, 2: -1, 3: 0}[int(q)] if q.denominator == 1 else mp.cos(theta)
    si = {0: 0, 1: 1, 2: 0, 3: -1}[int(q)] if q.denominator == 1 else mp.sin(theta)
    ca, cb = mp.mpf(co) / sx, mp.mpf(si) / sy
    rows = json.load(open(a.objrows))["obs"]
    if rows[a.obs]["unbounded_by_a_removed_variable"]:
        raise SystemExit("svdir: %s has weight on a variable the presolve removed alone: this problem is not valid for it" % a.obs)
    cx = [mp.mpf(s) for s in rows["x2"]["c_rs"]]
    cy = [mp.mpf(s) for s in rows[a.obs]["c_rs"]]
    c0x, c0y = mp.mpf(rows["x2"]["c0"]), mp.mpf(rows[a.obs]["c0"])
    cdir = [-(ca * u + cb * v) for u, v in zip(cx, cy)]
    h0 = ca * c0x + cb * c0y
    cstr = [mp.nstr(v, 85, min_fixed=1, max_fixed=0) if v != 0 else "0" for v in cdir]

    def s(v, d=40):
        return mp.nstr(v, d, min_fixed=1, max_fixed=0)

    if a.reuse and q.denominator == 1 and int(q) in (0, 2) and os.path.exists(a.reuse) and os.path.exists(a.reuse + ".xvec"):
        def last(path):
            hit = None
            for l in open(path):
                try:
                    r = json.loads(l)
                except json.JSONDecodeError:
                    continue
                if Fraction(int(r["k"]), int(r["angles"])) % 1 == fr and r["phase"] == "pdOPT":
                    hit = r
            return hit
        src, wrec = last(a.reuse), last(a.reuse + ".xvec")
        if src and wrec and len(wrec["w"]) == len(cx) and abs(mp.mpf(src["a_hp"]) - ca) <= abs(ca) * mp.mpf(10) ** -30:
            w = [mp.mpf(v) for v in wrec["w"]]
            x = c0x + mp.fsum(u * v for u, v in zip(cx, w))
            y = c0y + mp.fsum(u * v for u, v in zip(cy, w))
            if abs(x - mp.mpf(src["x_hp"])) > mp.mpf(10) ** -30:
                raise SystemExit("svdir: the reused solution vector does not give the reused line's x2")
            rec = dict(src)
            rec.update({"k": a.k, "angles": a.n, "sy": float(sy), "y": float(y), "y_hp": s(y), "obs": a.obs,
                        "reused_from": a.reuse, "seconds": time.time() - t0})
            with open(a.out, "a") as o:
                o.write(json.dumps(rec) + "\n")
            print("RESULT %s %d/%d: %s reused from %s; bound %s; x2 %s  %s %s" % (
                a.obs, a.k, a.n, rec["phase"], a.reuse, rec["bound_hp"][:22], s(x, 16), a.obs, s(y, 16)), flush=True)
            return 0
        print("svdir: no reusable line for %d/%d in %s: solving" % (a.k, a.n, a.reuse), flush=True)

    from sdpb_gpu.sdpa_input import read_dat_s, PARAM_FIELDS, DEFAULT_PARAMS
    from sdpb_gpu.sdpa_solver import SdpaSolver
    params = dict(DEFAULT_PARAMS)
    params.update({"maxIteration": "200", "epsilonStar": a.eps, "lambdaStar": "1.0E4", "omegaStar": "2.0",
                   "lowerBound": "-1.0E25", "upperBound": "1.0E25", "betaStar": "0.1", "betaBar": "0.3",
                   "gammaStar": "0.9", "epsilonDash": a.eps, "precision": str(a.bits)})
    missing = [k for k in PARAM_FIELDS if k not in params]
    if missing:
        raise SystemExit("svdir: parameters without a value: %s" % missing)
    L = 2 * (-(-a.bits // 64) + 1)
    data, cpath = None, None
    if a.cache:
        # the parsed problem (per block: k, i, j, limbs, exponents) as a pickle, one file per (problem file, limbs)
        import hashlib
        import pickle
        st = os.stat(a.base)
        key = "%s|%d|%d|%d" % (os.path.abspath(a.base), st.st_size, st.st_mtime_ns, L)
        cpath = os.path.join(a.cache, "parsed_%s_L%d.pkl" % (hashlib.md5(key.encode()).hexdigest()[:16], L))
        if os.path.exists(cpath):
            with open(cpath, "rb") as f:
                data = pickle.load(f)
            print("svdir: parsed problem from %s (%.0f s)" % (cpath, time.time() - t0), flush=True)
    if data is None:
        data = read_dat_s(a.base, L=L)
        if cpath:
            import numpy as np
            os.makedirs(a.cache, exist_ok=True)
            tmp = "%s.tmp%d" % (cpath, os.getpid())
            with open(tmp, "wb") as f:
                pickle.dump(data, f, protocol=5)
            with open(tmp, "rb") as f:
                back = pickle.load(f)
            same = (back.m == data.m and list(back.block_struct) == list(data.block_struct) and list(back.c) == list(data.c)
                    and back.L == data.L and len(back.arrays) == len(data.arrays)
                    and all(len(x) == len(y) and all(np.array_equal(u, v) for u, v in zip(x, y))
                            for x, y in zip(back.arrays, data.arrays)))
            del back
            if same:
                os.replace(tmp, cpath)
                print("svdir: parsed problem written to %s and read back identical (%.1f GB)" % (
                    cpath, os.path.getsize(cpath) / 1e9), flush=True)
            else:
                os.remove(tmp)
                print("svdir: the pickle of the parsed problem did not read back identical: no cache written", flush=True)
    t_read = time.time() - t0
    if data.m != len(cstr) or len(data.c) != len(cstr):
        raise SystemExit("svdir: the problem has %d variables, the rows %d" % (data.m, len(cstr)))
    data.c = cstr
    print("svdir %s direction %d/%d theta %.6f  a %.6e b %.6e  sx %.6e sy %.6e; %s; read %.0f s; gram env %s" % (
        a.obs, a.k, a.n, float(theta), float(ca), float(cb), float(sx), float(sy), data.describe(), t_read,
        os.environ.get("SDPB_GPU_SDPA_GRAM")), flush=True)

    def log(s):
        print(s, flush=True)

    S = SdpaSolver(data, params, log=log)
    r = S.run()
    w = [-v for v in S.y.to_mp().reshape(-1)]
    mp.mp.prec = 600
    w = [mp.mpf(v) for v in w]
    x = c0x + mp.fsum(u * v for u, v in zip(cx, w))
    y = c0y + mp.fsum(u * v for u, v in zip(cy, w))
    objP, objD = mp.mpf(r["objValPrimal"]), mp.mpf(r["objValDual"])
    mine = mp.fsum(u * v for u, v in zip(cdir, w))
    bound = h0 - objD
    reached = ca * x + cb * y

    rec = {"k": a.k, "angles": a.n, "theta": float(theta), "sx": float(sx), "sy": float(sy), "a": float(ca),
           "b": float(cb), "phase": r["phase"], "solver": "sdpb-gpu%d" % a.bits, "primal": s(objP), "dual": s(objD),
           "bound": float(bound), "x": float(x), "y": float(y), "seconds": time.time() - t0,
           "iterations": r["iterations"], "relative_gap": float(r["relative_gap"]),
           "p_feas_error": float(r["p_feas_error"]), "d_feas_error": float(r["d_feas_error"]),
           "failure": str(r["failure"]) if r["failure"] else None,
           "a_hp": s(ca), "b_hp": s(cb), "bound_hp": s(bound), "reached_hp": s(reached), "x_hp": s(x), "y_hp": s(y),
           "c_dot_w_minus_objPrimal": float(mine - objP), "obs": a.obs, "base": a.base, "eps": a.eps}
    with open(a.out, "a") as o:
        o.write(json.dumps(rec) + "\n")
    with open(a.out + ".xvec", "a") as o:
        o.write(json.dumps({"k": a.k, "angles": a.n, "obs": a.obs, "phase": r["phase"], "w": [s(v, 70) for v in w]}) + "\n")
    print("RESULT %s %d/%d: %s in %d iterations, %.0f s; bound %s reached %s (difference %.2e); x2 %s  %s %s; c.w - objPrimal %.2e" % (
        a.obs, a.k, a.n, r["phase"], r["iterations"], time.time() - t0, s(bound, 20), s(reached, 20),
        float(bound - reached), s(x, 16), a.obs, s(y, 16), float(mine - objP)), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
