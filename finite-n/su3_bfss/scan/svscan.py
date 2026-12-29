#!/usr/bin/env python3
"""(x2, K) support scan with GPU SDPB on the GPU (2026-11-24).

Input DIR (gram_bench MQM_SCAN ... MQM_SCAN_EXPORT=1 MQM_SOLVE_EXACT_DIGITS=D): problem_exact.dat-s (the scan's reduced
SDP, exact to D digits; its own objective line is ignored), objective_x.txt and objective_y.txt (each: "c0 <value>" then
the observable's objective line in the same scaled variables, unnegated).

Direction t = 2 pi k / N: max a x + b y with a = cos t, b = sin t, i.e. SDPA's min of -(a c_x + b c_y) . w; the support
value h(t) = a c0_x + b c0_y - objValDual (the dual side, the bound), and the primal side with objValPrimal; the
touching point (x, y) = (c0 + c . w) from the solution w (xVec). One JSON line per direction is appended to OUT; directions
already there are skipped. The file is parsed once; each direction builds a solver with its own objective.

usage: python svscan.py DIR N OUT [--ks k1,k2,..] [--precision 384] [--eps 1e-15] [--maxit 300] [--lambda 1.0e4] [--trace-eps EPS] [--epsdash EPS]
                         [--stop-after SECONDS] [--no-claim]

Several workers on one DIR (2026-11-27, L12: 1 h h200debugq jobs, 24 h h200q jobs, workstation B's RTX 5080 through copies of the
jsonl files): a direction counts as done when any DIR/svscan<N>*.jsonl holds it (re-read before every direction), and a
worker under Slurm claims a direction first (DIR/svscan<N>/claims/k<k>: the owner's job id, created exclusively; a claim
whose owner squeue no longer shows RUNNING is taken over; a failed squeue call keeps the claim). --stop-after S: no new
direction once elapsed + 1.15 x the longest direction so far would pass S seconds from the start (a 1 h job's limit).

--trace-eps EPS (2026-11-26, L12's numerical route): the objective gets + EPS tr X(w) (X = sum_j F_j w_j - F_0, every block's
trace): the moment side's optimal set becomes bounded along recession directions (tr F(d) > 0 there), so the dual side has
an interior without the exact recession reductions; the bias is EPS tr X(w*). h_point = a x + b y at the solution point
(a feasible point: an inner estimate of h), tr_X its trace.
"""
import glob
import json
import math
import os
import subprocess
import sys
import time

import mpmath as mp

from sdpb_gpu.sdpa_input import read_dat_s, DEFAULT_PARAMS


def arg(name, default):
    if name in sys.argv:
        return sys.argv[sys.argv.index(name) + 1]
    return default


def read_obj(path):
    with open(path) as f:
        lines = [l.strip() for l in f if l.strip()]
    assert lines[0].startswith("c0 "), path
    return lines[0].split()[1], lines[1].split()


def main():
    d, N, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    prec = int(arg("--precision", "384"))
    eps = arg("--eps", "1e-15")
    maxit = arg("--maxit", "300")
    lam = arg("--lambda", "1.0e4")
    teps = arg("--trace-eps", None)
    ks = [int(x) for x in arg("--ks", ",".join(str(k) for k in range(N))).split(",") if x != ""]
    params = dict(DEFAULT_PARAMS)
    epsd = arg("--epsdash", "1e-60")  # feasibility tolerance (2026-11-26: L11 x2 max stopped "pdOPT" at p.feas 1.4e-16 with
    # the free-key data, 7e-6 off; a tighter epsilonDash makes the solver continue until the point is feasible)
    params.update({"maxIteration": maxit, "epsilonStar": eps, "epsilonDash": epsd, "lambdaStar": lam,
                   "lowerBound": "-1.0e25", "upperBound": "1.0e25", "precision": str(prec)})
    stop_after = float(arg("--stop-after", "0"))
    claim = "--no-claim" not in sys.argv and os.environ.get("SLURM_JOB_ID")
    tstart = time.time()

    def done_set():
        done = set()
        for fn in set(glob.glob(os.path.join(d, f"svscan{N}*.jsonl")) + [out]):
            if not os.path.exists(fn):
                continue
            for line in open(fn):
                try:
                    r = json.loads(line)
                    if r.get("N") == N: done.add(r["k"])
                except Exception:
                    pass
        return done

    cdir = os.path.join(d, f"svscan{N}", "claims")

    def owner_alive(j):
        try:
            p = subprocess.run(["squeue", "-h", "-o", "%T", "-j", j], capture_output=True, text=True, timeout=60)
        except Exception:
            return True  # unknown: keep the claim
        if p.returncode != 0:
            return "Invalid job id" not in p.stderr  # an unknown id means gone; any other failure: keep the claim
        return p.stdout.strip() in ("RUNNING", "COMPLETING")

    def take(k):
        if not claim:
            return True
        me = os.environ["SLURM_JOB_ID"]
        fn = os.path.join(cdir, f"k{k}")
        try:
            fd = os.open(fn, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
            os.write(fd, me.encode()); os.close(fd)
            return True
        except FileExistsError:
            pass
        j = open(fn).read().strip()
        if j == me:
            return True
        if owner_alive(j):
            return False
        tmp = f"{fn}.{me}"
        with open(tmp, "w") as f:
            f.write(me)
        os.replace(tmp, fn)
        time.sleep(2)
        return open(fn).read().strip() == me

    todo = [k for k in ks if k not in done_set()]
    print(f"svscan: {d}, N = {N}, {len(todo)} of {len(ks)} directions to do, precision {prec}, eps {eps}", flush=True)
    if not todo:
        return
    from sdpb_gpu.sdpa_solver import SdpaSolver
    import torch
    mp.mp.prec = max(prec, 256)
    c0x, cx = read_obj(os.path.join(d, "objective_x.txt"))
    c0y, cy = read_obj(os.path.join(d, "objective_y.txt"))
    L = 2 * (-(-prec // 64) + 1)
    t0 = time.time()
    data = read_dat_s(os.path.join(d, "problem_exact.dat-s"), L=L)
    print(f"read {data.describe()} in {time.time() - t0:.1f} s", flush=True)
    assert len(cx) == data.m and len(cy) == data.m, (len(cx), len(cy), data.m)
    tr = None
    if teps is not None:  # t_j = sum over blocks of tr F_j (j = 0..m), streamed from the file
        tr = [mp.mpf(0)] * (data.m + 1)
        with open(os.path.join(d, "problem_exact.dat-s")) as f:
            line = f.readline()
            while line.startswith('"') or line.startswith("*"):
                line = f.readline()
            f.readline(); f.readline(); f.readline()  # nBlocks, structure, c (one line each in our files)
            for line in f:
                q = line.split()
                if len(q) == 5 and q[2] == q[3]:
                    tr[int(q[0])] += mp.mpf(q[4])
        teps = mp.mpf(teps)
        print(f"trace penalty eps {mp.nstr(teps, 5)}: t_0 = {mp.nstr(tr[0], 10)}, max |t_j| {mp.nstr(max(abs(x) for x in tr[1:]), 5)}", flush=True)
    mcx = [mp.mpf(v) for v in cx]
    mcy = [mp.mpf(v) for v in cy]
    m0x, m0y = mp.mpf(c0x), mp.mpf(c0y)
    digits = 60
    logdir = os.path.join(d, f"svscan{N}")
    os.makedirs(cdir, exist_ok=True)
    longest = 0.0
    for k in todo:
        if stop_after > 0 and longest > 0 and time.time() - tstart + 1.15 * longest > stop_after:
            print(f"stop: {time.time() - tstart:.0f} s elapsed, longest direction {longest:.0f} s, limit {stop_after:.0f} s", flush=True)
            break
        if k in done_set() or not take(k):
            continue
        t = 2 * mp.pi * k / N
        a, b = mp.cos(t), mp.sin(t)
        if abs(a) < mp.mpf(10) ** -50: a = mp.mpf(0)
        if abs(b) < mp.mpf(10) ** -50: b = mp.mpf(0)
        if tr is None:
            data.c = [mp.nstr(-(a * x + b * y), digits, min_fixed=1, max_fixed=0) for x, y in zip(mcx, mcy)]
        else:
            data.c = [mp.nstr(-(a * x + b * y) + teps * tj, digits, min_fixed=1, max_fixed=0) for x, y, tj in zip(mcx, mcy, tr[1:])]
        logf = open(os.path.join(logdir, f"k{k}.log"), "w")
        tk = time.time()
        torch.cuda.reset_peak_memory_stats()
        S = SdpaSolver(data, params, log=lambda s: (logf.write(s + "\n"), logf.flush()))
        r = S.run()
        res = S.result()
        h_dual = a * m0x + b * m0y - res["objValDual"]
        h_primal = a * m0x + b * m0y - res["objValPrimal"]
        xvec = None
        try:
            xvec, _, _ = S.solution()
        except Exception as e:
            print(f"k {k}: no solution vector ({e})", flush=True)
        px = py = None
        if xvec is not None:
            px = m0x + mp.fsum(c * w for c, w in zip(mcx, xvec))
            py = m0y + mp.fsum(c * w for c, w in zip(mcy, xvec))
        extra = {}
        if tr is not None and xvec is not None:
            trx = mp.fsum(tj * w for tj, w in zip(tr[1:], xvec)) - tr[0]
            extra = {"trace_eps": mp.nstr(teps, 5), "tr_X": mp.nstr(trx, 15), "h_point": mp.nstr(a * px + b * py, 40),
                     "h_pen_dual": mp.nstr(h_dual, 40)}
            h_dual = h_dual + teps * tr[0]  # the penalized dual value minus the constant part of the penalty
        line = {"N": N, "k": k, "theta": float(t), "a": mp.nstr(a, 30), "b": mp.nstr(b, 30), "phase": res["phase"],
                "iterations": res["iterations"], "relative_gap": float(res["relative_gap"]),
                "p_feas_error": float(res["p_feas_error"]), "d_feas_error": float(res["d_feas_error"]),
                "h": mp.nstr(h_dual, 40), "h_primal": mp.nstr(h_primal, 40),
                "x": mp.nstr(px, 30) if px is not None else None, "y": mp.nstr(py, 30) if py is not None else None,
                "seconds": round(time.time() - tk, 1), "precision": prec, "eps": eps,
                "gpu_peak_gb": round(torch.cuda.max_memory_allocated() / 2 ** 30, 2), **extra}
        with open(out, "a") as o:
            o.write(json.dumps(line) + "\n")
        print(f"k {k}/{N}: {res['phase']} after {res['iterations']} iterations, h = {mp.nstr(h_dual, 20)}, "
              f"gap {float(res['relative_gap']):.1e}, {time.time() - tk:.1f} s", flush=True)
        logf.close()
        longest = max(longest, time.time() - tk)
        del S
        torch.cuda.empty_cache()


if __name__ == "__main__":
    main()
