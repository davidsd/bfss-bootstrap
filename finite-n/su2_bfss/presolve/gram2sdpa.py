#!/usr/bin/env python3
"""gram2sdpa.py GRAM ELIM OUTDIR --obs-key K --obs-scale P/Q [--digits 250] [--procs N]

The projected Gram payload of the mqm_bootstrap engine (MQM_SAVE_GRAM: section `entries`, lines
sdpblock, row, col, key, value; the keys are the FREE keys of the elimination payload ELIM) written as an SDPA sparse
problem for numpresolve.py, without the engine's solve step (2026-11-28: its export of the L16 Gram
passed 130 GB on 40 of 75 parts and no large-memory node was free).

The Gram is homogeneous in the free keys x_k:  G(x) = sum_k x_k G_k >= 0, and the unit key 0 is a SOLVED key,
key_0 = sum_k a_k x_k = 1 (its row of ELIM's solved map). The free key f of largest |a_f| is eliminated (the engine's
choice at L12: key 1057):  x_f = (1 - sum_{k != f} a_k x_k) / a_f, so

    G = G_f / a_f + sum_{k != f} x_k (G_k - (a_k / a_f) G_f)          X = sum_j F_j w_j - F_0  (SDPA),
    F_0 = -g G_f / a_f,   F_k = g s_k (G_k - (a_k / a_f) G_f),   w_k = x_k / s_k,   s_k = 10^e_k (vars.map),
with s_k chosen so that F_k is as large as F_0 (then the w_k are of order one: each term as large as the constant)
and one factor g = 10^e for every matrix so that the entries are of order one. (Scaling the F_k to order one
instead left w of order 1e13 at L12 and SDPA-DD ended noINFO in a second.)

The observable is scale * key_K = scale * sum_k b_k x_k (K's row of the solved map, or K itself when it is free):
    value = c0 + c . w,   c0 = scale b_f / a_f,   c_k = scale (b_k - b_f a_k / a_f) s_k.
Nothing else is done: no kernel, no lineality, no direction (numpresolve.py does those). Arithmetic in 1,400-bit
floating point (the data are 997-bit dyadic numbers at L16, exact rationals below), written to --digits digits.

Writes OUTDIR/problem_exact.dat-s, objective_constant.txt (c0, sense min), vars.map (variable, key, e_k),
blocks.map (the payload's `blocks` section), export.log. Needs gmpy2; the elimination tools' su2elim.py beside
../elim for the payload container.
"""
import argparse
import math
import multiprocessing as mp
import os
import sys
import time

import gmpy2
from gmpy2 import mpfr, mpz

HERE = os.path.dirname(os.path.abspath(__file__))
for d in (os.path.join(HERE, "..", "elim"), os.path.expanduser("~/su2bfss/elim")):
    if os.path.exists(os.path.join(d, "su2elim.py")):
        sys.path.insert(0, d)
        break
import su2elim as S  # noqa: E402

PREC = 1400


def val(tok):
    """a payload number (integer or p/q, bytes) as mpfr"""
    if b"/" in tok:
        p, q = tok.split(b"/")
        return mpfr(mpz(p.decode())) / mpfr(mpz(q.decode()))
    return mpfr(mpz(tok.decode()))


def log2abs(tok):
    """log2 |value| from the digit counts' bit lengths (for scales; 0 gives -inf)"""
    if b"/" in tok:
        p, q = tok.split(b"/")
        p, q = mpz(p.decode()), mpz(q.decode())
    else:
        p, q = mpz(tok.decode()), mpz(1)
    if p == 0:
        return -math.inf
    return float(gmpy2.log2(mpfr(abs(p)))) - float(gmpy2.log2(mpfr(q)))


def solved_rows(elim, want):
    """the rows of the solved map for the keys in `want`: {key: {free key: mpfr}}; and the free keys"""
    free = [int(x) for x in S.read_section(elim, "free").decode().split("\n")[1:] if x.strip()]
    rows = {k: {} for k in want}
    for line in S.section_lines(elim, "solved"):
        a = line.rstrip(b"\n").split(b"\t")
        if len(a) != 3 or not a[0].lstrip(b"-").isdigit():
            continue
        k = int(a[0])
        if k in rows:
            rows[k][int(a[1])] = val(a[2])
    return free, rows


def group_bounds(path, start, length, parts):
    """offsets inside the entries' lines that split them into `parts` ranges, each starting a (block, row, col) group"""
    with open(path, "rb") as f:
        f.seek(start)
        header = f.readline()
        first = f.tell()
        end = start + length
        cuts = [first]
        for i in range(1, parts):
            at = first + (end - first) * i // parts
            f.seek(at)
            f.readline()                      # to a line start
            prev = None
            while True:
                pos = f.tell()
                if pos >= end:
                    break
                line = f.readline()
                key = line.split(b"\t", 3)[:3]
                if prev is not None and key != prev:
                    break
                prev = key
            if cuts[-1] < pos < end:
                cuts.append(pos)
        cuts.append(end)
    return header, cuts


def _lines(path, lo, hi):
    with open(path, "rb", buffering=1 << 22) as f:
        f.seek(lo)
        while f.tell() < hi:
            line = f.readline()
            if not line:
                break
            yield line


def stats_range(args):
    path, lo, hi = args
    gmpy2.get_context().precision = PREC
    cnt, mx, groups, low = {}, {}, 0, 0
    prev = None
    for line in _lines(path, lo, hi):
        a = line.rstrip(b"\n").split(b"\t")
        if len(a) != 5:
            continue
        k = int(a[3])
        cnt[k] = cnt.get(k, 0) + 1
        l2 = log2abs(a[4])
        if l2 > mx.get(k, -math.inf):
            mx[k] = l2
        t = (a[0], a[1], a[2])
        if t != prev:
            groups += 1
            prev = t
            if int(a[1]) < int(a[2]):
                low += 1
    return cnt, mx, groups, low


def write_range(args):
    path, lo, hi, out, f_key, coef, idx, scale10, digits = args
    gmpy2.get_context().precision = PREC
    fmt = "{0:." + str(digits - 1) + "e}"
    nout = 0
    with open(out, "w", buffering=1 << 22) as o:
        def flush(t, vals):
            nonlocal nout
            if t is None:
                return
            b, r, c = int(t[0]) + 1, int(t[1]) + 1, int(t[2]) + 1
            i, j = (c, r) if c <= r else (r, c)
            gf = vals.pop(f_key, None)
            if gf is not None and gf != 0:
                o.write("0 %d %d %d %s\n" % (b, i, j, fmt.format(-gf * coef["inv_af"] * coef["g"])))
                nout += 1
                for k, ratio in coef["ratio"].items():          # a_k / a_f, k != f, nonzero
                    vals[k] = vals.get(k, mpfr(0)) - ratio * gf
            for k in sorted(vals):
                v = vals[k]
                if v == 0:
                    continue
                o.write("%d %d %d %d %s\n" % (idx[k], b, i, j, fmt.format(v * scale10[k] * coef["g"])))
                nout += 1
        prev, vals = None, {}
        for line in _lines(path, lo, hi):
            a = line.rstrip(b"\n").split(b"\t")
            if len(a) != 5:
                continue
            t = (a[0], a[1], a[2])
            if t != prev:
                flush(prev, vals)
                prev, vals = t, {}
            k = int(a[3])
            ex = coef["expand"].get(k)
            if ex is not None:
                v = val(a[4])
                for g, c in ex.items():
                    vals[g] = vals.get(g, mpfr(0)) + c * v
            elif k in vals:
                vals[k] += val(a[4])
            else:
                vals[k] = val(a[4])
        flush(prev, vals)
    return nout


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("gram")
    ap.add_argument("elim")
    ap.add_argument("outdir")
    ap.add_argument("--obs-key", type=int, default=1)
    ap.add_argument("--obs-scale", default="1/36")
    ap.add_argument("--obs-comb", default=None,
                    help="the observable as a combination of keys, 'k:p/q,k:p/q,...' (instead of --obs-key/--obs-scale); "
                         "e.g. a generic combination of several observables, to presolve for all of them at once")
    ap.add_argument("--digits", type=int, default=250)
    ap.add_argument("--procs", type=int, default=max(1, len(os.sched_getaffinity(0))))
    ap.add_argument("--relations", default=None,
                    help="diagnosis: a file of extra relations among FREE keys, a line each: 'k : g1 c1 ; g2 c2 ; ...' "
                         "(key k = sum c_i g_i, decimal coefficients); k stops being a variable")
    ap.add_argument("--only-keys-below", type=int, default=0,
                    help="diagnosis: ELIM is a HIGHER level's map than the Gram's; the Gram's keys that ELIM solves are "
                         "replaced by their rows of ELIM (the lower level's Gram with the higher level's relations)")
    a = ap.parse_args()
    gmpy2.get_context().precision = PREC
    t0 = time.time()
    os.makedirs(a.outdir, exist_ok=True)
    log = open(os.path.join(a.outdir, "export.log"), "w")

    def say(msg):
        line = "[%7.1f s] %s" % (time.time() - t0, msg)
        print(line, flush=True)
        log.write(line + "\n")
        log.flush()

    comb = {}
    if a.obs_comb:
        for t in a.obs_comb.split(","):
            k, q = t.split(":")
            pq = q.split("/")
            comb[int(k)] = mpfr(mpz(pq[0])) / mpfr(mpz(pq[1])) if len(pq) == 2 else mpfr(q)
    free, rows = solved_rows(a.elim, {0, a.obs_key} | set(comb))
    arow = rows[0]
    if not arow:
        raise SystemExit("gram2sdpa: the unit key 0 has no row in the solved map (is it free?): not handled")
    if comb:
        fs = set(free)
        brow = {}
        for k, q in comb.items():
            r = {k: mpfr(1)} if k in fs else rows[k]
            if not r:
                raise SystemExit("gram2sdpa: key %d of --obs-comb is neither free nor solved" % k)
            for g, v in r.items():
                brow[g] = brow.get(g, mpfr(0)) + q * v
        a.obs_scale = "1/1"
        say("observable: a combination of %d keys (--obs-comb), %d free keys in its row" % (len(comb), len(brow)))
    else:
        brow = rows[a.obs_key] if a.obs_key not in free else {a.obs_key: mpfr(1)}
    if not brow:
        raise SystemExit("gram2sdpa: the observable's key %d is neither free nor solved" % a.obs_key)
    for k in list(arow) + list(brow):
        if k not in free:
            raise SystemExit("gram2sdpa: key %d of a solved row is not a free key" % k)
    f_key = max(arow, key=lambda k: abs(arow[k]))
    say("free keys %d; unit row %d terms, eliminated key %d (a = %s); observable key %d: %d terms" % (
        len(free), len(arow), f_key, "{0:.6e}".format(arow[f_key]), a.obs_key, len(brow)))

    blocks_text = S.read_section(a.gram, "blocks").decode()
    bl = [l.split("\t") for l in blocks_text.split("\n")[1:] if l.strip()]
    sizes = {int(x[0]): int(x[5]) for x in bl}
    if any(x[4] != "1" for x in bl):
        raise SystemExit("gram2sdpa: a block that is not real: not handled")
    nb = len(sizes)
    if sorted(sizes) != list(range(nb)):
        raise SystemExit("gram2sdpa: the SDP blocks are not numbered 0..n-1")

    start, length = S.locate(a.gram, "entries")
    header, cuts = group_bounds(a.gram, start, length, max(1, a.procs) * 4)
    ranges = [(cuts[i], cuts[i + 1]) for i in range(len(cuts) - 1)]
    say("entries %.2f GB in %d ranges, %d processes; header %r" % (length / 1e9, len(ranges), a.procs, header[:40]))
    with mp.Pool(a.procs) as pool:
        cnt, mx, groups, low = {}, {}, 0, 0
        for c1, m1, g1, l1 in pool.imap_unordered(stats_range, [(a.gram, lo, hi) for lo, hi in ranges]):
            groups += g1
            low += l1
            for k, v in c1.items():
                cnt[k] = cnt.get(k, 0) + v
            for k, v in m1.items():
                mx[k] = max(mx.get(k, -math.inf), v)
        expand = {}
        if a.relations:
            for line in open(a.relations):
                if ":" not in line or line.lstrip().startswith("#"):
                    continue
                k, rhs = line.split(":", 1)
                k = int(k)
                ex = {}
                for term in rhs.split(";"):
                    t = term.split()
                    if len(t) == 2:
                        ex[int(t[0])] = mpfr(t[1])
                if k not in free or any(g not in free or g in expand for g in ex) or k in arow or k in brow:
                    raise SystemExit("gram2sdpa: relation for key %d: not among plain free keys (or in the unit / objective row)" % k)
                expand[k] = ex
                free = [x for x in free if x != k]
                say("  extra relation: key %d = a combination of %s" % (k, sorted(ex)))
                if k in cnt:
                    for g, c in ex.items():
                        cnt[g] = cnt.get(g, 0) + cnt[k]
                        mx[g] = max(mx.get(g, -math.inf), mx[k] + float(gmpy2.log2(abs(c))) if c != 0 else -math.inf)
                    del cnt[k], mx[k]
        notfree = sorted(k for k in cnt if k not in free)
        if notfree:
            if not a.only_keys_below:
                raise SystemExit("gram2sdpa: key %d of the Gram is not a free key" % notfree[0])
            _, erows = solved_rows(a.elim, set(notfree))
            for k in notfree:
                if not erows[k]:
                    raise SystemExit("gram2sdpa: key %d of the Gram is neither free nor solved in ELIM" % k)
                expand[k] = erows[k]
                say("  key %d of the Gram is solved by ELIM: %d terms, on free keys %s" % (k, len(erows[k]), sorted(erows[k])[:12]))
            # the expanded keys' records and magnitudes go to their free keys
            for k in notfree:
                for g, c in expand[k].items():
                    cnt[g] = cnt.get(g, 0) + cnt[k]
                    mx[g] = max(mx.get(g, -math.inf), mx[k] + float(gmpy2.log2(abs(c))) if c != 0 else -math.inf)
                del cnt[k], mx[k]
        if low:
            say("note: %d entries have row < col (written with the indices swapped)" % low)
        say("pass 1: %d records, %d entries, %d keys" % (sum(cnt.values()), groups, len(cnt)))
        inv_af = 1 / arow[f_key]
        ratio = {k: v * inv_af for k, v in arow.items() if k != f_key and v != 0}
        variables = [k for k in free if k != f_key]
        if a.only_keys_below:
            variables = [k for k in variables if k in cnt or k in arow or k in brow]
        idx = {k: i + 1 for i, k in enumerate(variables)}
        lf = mx.get(f_key, -math.inf)
        if lf == -math.inf:
            raise SystemExit("gram2sdpa: the eliminated key %d is in no entry: no constant matrix" % f_key)
        l0 = lf + float(gmpy2.log2(abs(inv_af)))       # log2 of the constant matrix's largest entry
        gexp = -int(round(l0 * math.log10(2)))
        scale10, expo = {}, {}
        for k in variables:
            m = mx.get(k, -math.inf)
            if k in ratio:
                m = max(m, lf + float(gmpy2.log2(abs(ratio[k]))))
            e = 0 if m == -math.inf else int(round((l0 - m) * math.log10(2)))
            expo[k] = e
            scale10[k] = mpfr(10) ** e
        bf = brow.get(f_key, mpfr(0))
        sc = a.obs_scale.split("/")
        obs = mpfr(mpz(sc[0])) / mpfr(mpz(sc[1])) if len(sc) == 2 else mpfr(a.obs_scale)
        c0 = obs * bf * inv_af
        cvec = {k: obs * (brow.get(k, mpfr(0)) - bf * arow.get(k, mpfr(0)) * inv_af) * scale10[k] for k in variables}
        for k in sorted(cnt):
            say("  key %6d: %9d records, max 2^%.1f%s%s" % (k, cnt[k], mx[k], "  ELIMINATED" if k == f_key else "  variable %d, 10^%d" % (idx[k], expo[k]),
                                                              "  a/a_f = %s" % "{0:.3e}".format(ratio[k]) if k in ratio else ""))
        unused = [k for k in variables if k not in cnt and k not in ratio]
        if unused:
            say("note: free keys in no entry and not in the unit row (their matrices are zero): %s" % unused)
        tmp = [os.path.join(a.outdir, "body.%05d.tmp" % i) for i in range(len(ranges))]
        coef = {"inv_af": inv_af, "ratio": ratio, "g": mpfr(10) ** gexp, "expand": expand}
        say("constant matrix: largest entry 2^%.1f; every matrix times 10^%d" % (l0, gexp))
        jobs = [(a.gram, lo, hi, tmp[i], f_key, coef, idx, scale10, a.digits) for i, (lo, hi) in enumerate(ranges)]
        nout = sum(pool.imap(write_range, jobs))
    fmt = "{0:." + str(a.digits - 1) + "e}"
    outp = os.path.join(a.outdir, "problem_exact.dat-s")
    with open(outp + ".tmp", "w", buffering=1 << 22) as o:
        o.write('"gram2sdpa: X = sum_j F_j w_j - F_0, w the scaled free keys but key %d (vars.map), %d digits"\n' % (f_key, a.digits))
        o.write("%d\n%d\n%s\n" % (len(variables), nb, " ".join(str(sizes[b]) for b in range(nb))))
        o.write(" ".join(fmt.format(cvec[k]) if cvec[k] != 0 else "0" for k in variables) + "\n")
        for t in tmp:
            with open(t) as b:
                while True:
                    chunk = b.read(1 << 24)
                    if not chunk:
                        break
                    o.write(chunk)
            os.remove(t)
    os.replace(outp + ".tmp", outp)
    with open(os.path.join(a.outdir, "objective_constant.txt"), "w") as o:
        o.write("c0 %s\nsense min\nbound c0 + objValDual\n" % fmt.format(c0))
    with open(os.path.join(a.outdir, "vars.map"), "w") as o:
        for k in variables:
            o.write("%d\t%d\t%d\n" % (idx[k], k, expo[k]))
    with open(os.path.join(a.outdir, "blocks.map"), "w") as o:
        o.write(blocks_text)
    say("written %s: %d variables, %d blocks (largest %d, %d rows), %d triplets, %.2f GB; c0 = %s; objective on %d variables" % (
        outp, len(variables), nb, max(sizes.values()), sum(sizes.values()), nout, os.path.getsize(outp) / 1e9,
        "{0:.12e}".format(c0), sum(1 for k in variables if cvec[k] != 0)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
