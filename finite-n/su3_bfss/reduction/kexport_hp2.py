#!/usr/bin/env python3
"""kexport_hp: the reduced SDP of kfr.py written for svscan.py with a HIGH-PRECISION affine map (2026-11-26).

Why: SU(3) L10's reduced SDP is very sensitive to its data. A double QR basis of the affine space {E y = b} is ~1e-11
off that space (the rows' |diag R| ratio is 2.3e-6 after Ruiz scaling), which moved x2 min from 0.284362 to 0.2791; the
exact map (FLINT, L10 only) gave 0.2843625 (rounded once to long double). Here: Ruiz scaling + complete QR in double as
before, then Y = [y0 | Q2] (scaled back to keys) refined as a double-double (hi + lo) with residuals E Y - b computed in
__float128 by the C helper hpmap (elim/hpmap.c), corrections Q1 R^-T res in double; the SDPA entries accumulated by
hpmap in __float128 from the refined map and written with 30 digits.

usage: kexport_hp.py KFR_STATE.pkl OUTDIR --hpmap BIN [--threads 16] [--iters 4] [--ruiz 30]

kexport_hp2 (2026-11-28): also reads kfr2.py's state (format 2: blocks as int64 num/den arrays with big
Fractions on the side, E_rows in their own file); the double-double values from each distinct (num, den) by dd(), as
before.
"""
import math
import os
import pickle
import subprocess
import sys
import time
from decimal import Decimal, getcontext
from fractions import Fraction

import numpy as np

T0 = time.time()
getcontext().prec = 40


def arg(name, default):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else default


def ffloat(q):
    try:
        return float(q)
    except OverflowError:
        q = Fraction(q)
        e = q.numerator.bit_length() - q.denominator.bit_length()
        return math.ldexp(float(Fraction(q.numerator, q.denominator << e) if e > 0 else Fraction(q.numerator << -e, q.denominator)), e)


_dd = {}


def dd(v):
    """a rational as hi + lo (two doubles, ~32 digits)"""
    r = _dd.get(v)
    if r is None:
        q = Fraction(v)
        hi = ffloat(q)
        lo = ffloat(q - Fraction(hi)) if math.isfinite(hi) and hi != 0 else 0.0
        r = (hi, lo)
        if len(_dd) < 5_000_000:
            _dd[v] = r
    return r


def dd_arrays(num, den, big):
    """dd() of every record's value (num/den, den 0: big[num]), computed once per distinct value"""
    vhi, vlo = np.zeros(len(num)), np.zeros(len(num))
    ok = den > 0
    if ok.any():
        pairs = np.stack([num[ok], den[ok]], axis=1)
        u, inv = np.unique(pairs, axis=0, return_inverse=True)
        inv = inv.reshape(-1)
        hl = np.array([dd(Fraction(int(a), int(d))) for a, d in u.tolist()], dtype=np.float64).reshape(-1, 2)
        vhi[ok], vlo[ok] = hl[inv, 0], hl[inv, 1]
    for t in np.nonzero(~ok)[0].tolist():
        vhi[t], vlo[t] = dd(big[int(num[t])])
    return vhi, vlo


def e_rows(st):
    """the equality rows: in the state (kfr.py) or in their own file (kfr2.py)"""
    if "E_rows" in st:
        return st["E_rows"]
    return pickle.load(open(st["E_rows_file"], "rb"))


def two_sum(a, b):
    s = a + b
    bb = s - a
    e = (a - (s - bb)) + (b - bb)
    return s, e


def main():
    st = pickle.load(open(sys.argv[1], "rb"))
    out = sys.argv[2]
    hp = arg("--hpmap", None)
    th = arg("--threads", "16")
    os.makedirs(out, exist_ok=True)
    rep = open(os.path.join(out, "kexport.log"), "w")

    def note(msg):
        print(f"[{time.time() - T0:8.1f} s] {msg}", flush=True)
        rep.write(msg + "\n")
        rep.flush()

    K, unit = st["K"], st["unit"]
    n_rows = st["E_rows_n"] if "E_rows_n" in st else len(st["E_rows"])
    if arg("--affine", None):
        # the map of the rows without cuts (kaffine.py); kfr's cuts are free keys there: their columns dropped
        A = np.load(arg("--affine", None))
        if int(A["K"]) != K or int(A["unit"]) != unit or int(A["rows"]) != n_rows:
            raise SystemExit("the affine map is of other rows")
        free = [int(x) for x in A["free"]]
        pos = {k: j for j, k in enumerate(free)}
        bad = [k for k in st["cuts"] if k not in pos]
        if bad:
            raise SystemExit(f"{len(bad)} cuts are not free keys of the map: run kfr with --nullmodp")
        drop = {1 + pos[k] for k in st["cuts"]}
        keep = [j for j in range(A["Yh"].shape[1]) if j not in drop]
        note(f"affine map {arg('--affine', None)}: {len(free)} free keys, {len(drop)} cut, {len(keep) - 1} variables")
        return export(st, out, A["Yh"][:, keep], A["Yl"][:, keep], hp, th, note)
    rows = e_rows(st) + [{k: 1} for k in st["cuts"]]
    m1 = len(rows) + 1
    if arg("--hpnull", None):
        Yh, Yl = hp_affine(rows, K, unit, note)
        return export(st, out, Yh, Yl, hp, th, note)
    tri_r, tri_k, tri_h, tri_l = [], [], [], []
    E = np.zeros((m1, K))
    for i, r in enumerate(rows):
        for k, v in r.items():
            h, l = dd(v)
            E[i, k] = h
            tri_r.append(i), tri_k.append(k), tri_h.append(h), tri_l.append(l)
    E[m1 - 1, unit] = 1.0
    tri_r.append(m1 - 1), tri_k.append(unit), tri_h.append(1.0), tri_l.append(0.0)
    rhs0 = np.zeros(m1); rhs0[-1] = 1.0
    rhs = rhs0.copy()
    s_key, s_row = np.ones(K), np.ones(m1)
    for _ in range(int(arg("--ruiz", "30"))):
        rmax = np.abs(E).max(axis=1); cmax = np.abs(E).max(axis=0); cmax[cmax == 0] = 1.0
        r_, c_ = 1.0 / np.sqrt(rmax), 1.0 / np.sqrt(cmax)
        E *= r_[:, None]; E *= c_[None, :]; rhs *= r_; s_key *= c_; s_row *= r_
    t = time.time()
    Q, R = np.linalg.qr(E.T, mode="complete")
    d = np.abs(np.diag(R))
    note(f"equalities {n_rows} + {len(st['cuts'])} cuts + unit, {len(tri_r)} entries; key scales "
         f"[{s_key.min():.2e}, {s_key.max():.2e}]; QR {time.time() - t:.1f} s, |diag R| ratio {d.min() / d.max():.3e}")
    Rm = R[:m1, :m1]
    Q1 = Q[:, :m1]
    y0 = Q1 @ np.linalg.solve(Rm.T, rhs)
    Yh = np.hstack([y0[:, None], Q[:, m1:]]) * s_key[:, None]
    Yl = np.zeros_like(Yh)
    del Q, E
    K_, c = Yh.shape
    f = c - 1
    trip = np.zeros(len(tri_r), dtype=[("row", "<i4"), ("key", "<i4"), ("vhi", "<f8"), ("vlo", "<f8")])
    trip["row"], trip["key"], trip["vhi"], trip["vlo"] = tri_r, tri_k, tri_h, tri_l
    fin, fout = os.path.join(out, "hp_res.in"), os.path.join(out, "hp_res.out")
    for it in range(int(arg("--iters", "4")) + 1):
        with open(fin, "wb") as w:
            np.array([K, c], dtype=np.int64).tofile(w)
            Yh.astype(np.float64).tofile(w)
            Yl.astype(np.float64).tofile(w)
            np.array([m1, len(trip)], dtype=np.int64).tofile(w)
            trip.tofile(w)
            rhs0.tofile(w)
        t = time.time()
        r = subprocess.run([hp, "res", fin, fout, th], capture_output=True, text=True)
        if r.returncode:
            raise SystemExit("hpmap res failed: " + r.stderr)
        res = np.fromfile(fout, dtype=np.float64).reshape(m1, c)
        res_s = res * s_row[:, None]  # E' = D_r E D_c: E' yhat - b' = D_r (E y - b)
        note(f"refinement {it}: |E' Y - b| {np.abs(res_s).max():.3e} (column 0 {np.abs(res_s[:, 0]).max():.3e}), {time.time() - t:.1f} s")
        if it == int(arg("--iters", "4")):
            break
        corr = (Q1 @ np.linalg.solve(Rm.T, res_s)) * s_key[:, None]
        hi, e = two_sum(Yh, -corr)
        lo = Yl + e
        Yh, Yl = two_sum(hi, lo)
    os.remove(fin); os.remove(fout)
    del Q1
    return export(st, out, Yh, Yl, hp, th, note)


def hp_affine(rows, K, unit, note, return_keys=False):
    """the affine space {E y = b} at high precision: pivots/free keys from the mod-p reduced echelon form (nullmodp),
    then hpnull (FLINT nfloat LU at --prec bits): Y = [y0 | basis over the free keys], each column scaled by a power
    of two; returned as hi, lo doubles"""
    out = sys.argv[2]
    P = 2147483647
    m = len(rows) + 1
    trip = []
    for i, r in enumerate(rows):
        for k, v in r.items():
            q = Fraction(v)
            if abs(q.numerator) >= 2 ** 63 or q.denominator >= 2 ** 63:
                raise SystemExit("a row entry beyond int64")
            trip.append((i, k, q.numerator, q.denominator))
    trip.append((m - 1, unit, 1, 1))
    t = time.time()
    a = np.array([(i, k, (num % P) * pow(den % P, -1, P) % P) for i, k, num, den in trip] + [(m - 1, K, 1)], dtype=np.int64)
    fin, fout = os.path.join(out, "aff.in"), os.path.join(out, "aff.out")
    fhp = os.path.join(out, "hpnull.in")
    with open(fin, "wb") as w:
        np.array([m, K + 1, P, len(a)], dtype=np.int64).tofile(w)
        a.tofile(w)
    del a
    with open(fhp, "wb") as w:  # hpnull's input: the rows now, pivots and free keys appended after nullmodp
        np.array([m, K, len(trip)], dtype=np.int64).tofile(w)
        np.array(trip, dtype=np.int64).tofile(w)
    del trip
    rows.clear()  # the caller's rows (dicts of Fractions: ~30 GB at SU(3) L12) are not needed any more
    r = subprocess.run([arg("--nullmodp", None), fin, fout, arg("--threads", "16")], capture_output=True, text=True)
    if r.returncode:
        raise SystemExit("nullmodp failed: " + r.stderr)
    with open(fout, "rb") as f:
        rk, nf = np.fromfile(f, dtype=np.int64, count=2)
        piv = np.fromfile(f, dtype=np.int64, count=rk)
        frc = np.fromfile(f, dtype=np.int64, count=nf)
    os.remove(fin); os.remove(fout)
    if rk != m or K in set(piv.tolist()):
        raise SystemExit(f"rows not independent mod p (rank {rk} of {m}) or inconsistent")
    free = np.array([x for x in frc if x != K], dtype=np.int64)
    note(f"mod p: {m} pivots, {len(free)} free keys ({time.time() - t:.1f} s)")
    t = time.time()
    fin = fhp
    with open(fin, "ab") as w:
        np.array([m - 1], dtype=np.int64).tofile(w)
        piv.astype(np.int64).tofile(w)
        np.array([len(free)], dtype=np.int64).tofile(w)
        free.tofile(w)
    r = subprocess.run([arg("--hpnull", None), fin, fout, arg("--prec", "256"), arg("--threads", "16")], capture_output=True, text=True)
    note("hpnull: " + r.stderr.strip().replace("\n", "; "))
    if r.returncode:
        raise SystemExit("hpnull failed")
    with open(fout, "rb") as f:
        mm, c = np.fromfile(f, dtype=np.int64, count=2)
        Xh = np.fromfile(f, dtype=np.float64, count=mm * c).reshape(mm, c)
        Xl = np.fromfile(f, dtype=np.float64, count=mm * c).reshape(mm, c)
    os.remove(fin); os.remove(fout)
    f_ = len(free)
    Yh = np.zeros((K, 1 + f_)); Yl = np.zeros((K, 1 + f_))
    Yh[piv, 0], Yl[piv, 0] = Xh[:, f_], Xl[:, f_]
    Yh[piv, 1:], Yl[piv, 1:] = -Xh[:, :f_], -Xl[:, :f_]
    Yh[free, 1 + np.arange(f_)] = 1.0
    # each variable scaled by a power of two (exact): its column's largest entry to [1, 2)
    e = np.floor(np.log2(np.abs(Yh[:, 1:]).max(axis=0)))
    if "--colscale" not in sys.argv:  # off by default: the scaled columns stalled GPU SDPB at L10 (job 7846)
        e = np.zeros_like(e)
    sc = 2.0 ** (-e)
    Yh[:, 1:] *= sc; Yl[:, 1:] *= sc
    note(f"high-precision map: {f_} variables, column scales 2^[{int(-e.max())}, {int(-e.min())}] ({time.time() - t:.1f} s)")
    if return_keys:
        return Yh, Yl, free, piv
    return Yh, Yl


def export(st, out, Yh, Yl, hp, th, note):
    K = st["K"]
    c = Yh.shape[1]
    f = c - 1
    # ---- the blocks through hpmap: SDPA entries in __float128
    blocks = st["blocks"]
    fin = os.path.join(out, "hp_sdpa.in")
    body = os.path.join(out, "body.dat-s")
    t = time.time()
    with open(fin, "wb") as w:
        np.array([K, c], dtype=np.int64).tofile(w)
        Yh.astype(np.float64).tofile(w)
        Yl.astype(np.float64).tofile(w)
        np.array([len(blocks)], dtype=np.int64).tofile(w)
        for blk in blocks:
            b, n, label, lo_, hi_, key = blk[:6]
            rec = np.zeros(len(lo_), dtype=[("lo", "<i4"), ("hi", "<i4"), ("key", "<i4"), ("pad", "<i4"), ("vhi", "<f8"), ("vlo", "<f8")])
            rec["lo"], rec["hi"], rec["key"] = lo_, hi_, key
            if st.get("format") == 2:
                rec["vhi"], rec["vlo"] = dd_arrays(np.asarray(blk[6], np.int64), np.asarray(blk[7], np.int64), blk[8])
            else:
                hl = [dd(v) for v in blk[6]]
                rec["vhi"] = [x[0] for x in hl]
                rec["vlo"] = [x[1] for x in hl]
            np.array([n, len(rec)], dtype=np.int64).tofile(w)
            rec.tofile(w)
    note(f"blocks written for hpmap ({len(blocks)} blocks, {sum(len(b[3]) for b in blocks)} records), {time.time() - t:.1f} s")
    t = time.time()
    r = subprocess.run([hp, "sdpa", fin, body, th], capture_output=True, text=True)
    if r.returncode:
        raise SystemExit("hpmap sdpa failed: " + r.stderr)
    os.remove(fin)
    note(f"hpmap sdpa: {os.path.getsize(body) / 1e6:.1f} MB of entries, {time.time() - t:.1f} s")
    # ---- objectives (exact sums over the refined map), header
    def objline(cobs):
        vals = []
        for j in range(c):
            sacc = Fraction(0)
            for k, v in cobs.items():
                sacc += Fraction(v) * (Fraction(float(Yh[k, j])) + Fraction(float(Yl[k, j])))
            vals.append(sacc)
        return vals
    fmt = lambda x: format(Decimal(x.numerator) / Decimal(x.denominator), ".30e")
    ox, oy = objline(st["cx"]), objline(st["cy"])
    for nm_, vals, fn in ((st["obs_x"], ox, "objective_x.txt"), (st["obs_y"], oy, "objective_y.txt")):
        with open(os.path.join(out, fn), "w") as w:
            w.write(f"c0 {fmt(vals[0])}\n" + " ".join(fmt(x) for x in vals[1:]) + "\n")
    sizes = [b[1] for b in blocks]
    path = os.path.join(out, "problem_exact.dat-s")
    with open(path, "w") as w:
        w.write('"kexport_hp: X = sum_j F_j z_j - F_0, z orthonormal coordinates of the affine space, map refined in __float128"\n')
        w.write(f"{f}\n{len(sizes)}\n{' '.join(map(str, sizes))}\n")
        w.write(" ".join(fmt(x) for x in ox[1:]) + "\n")
    subprocess.run(f"cat {body} >> {path} && rm -f {body}", shell=True, check=True)
    with open(os.path.join(out, "blocks.map"), "w") as w:
        for bi, (b, n, label, *_r) in enumerate(blocks, start=1):
            w.write(f"{bi}\t{b}\t{n}\t{label}\n")
    note(f"written {path}: {f} variables, {len(sizes)} blocks (largest {max(sizes)}); c0 {st['obs_x']} {float(ox[0]):.15g}, "
         f"{st['obs_y']} {float(oy[0]):.15g}")


if __name__ == "__main__":
    main()
