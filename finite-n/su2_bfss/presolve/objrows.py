#!/usr/bin/env python3
"""objrows.py ELIM PRESOLVE_DIR OUT.json

The objective rows of the paper's observables in the variables of a problem that went through gram2sdpa.py ->
numpresolve.py -> rescale_sdpa.py (PRESOLVE_DIR = runs/presolve/NAME with src/vars.map, red/presolve.json,
red/vars.map, red/min/problem_exact.dat-s, rs/min/problem_exact.dat-s and its .scales), without reading the Gram
(2026-11-28: the two-dimensional support scans at L16, where a direction is one GPU SDPB solve with
the objective line replaced).

An observable is  sum_i q_i key_i;  a key is free or has a row of the solved map over the free keys. With the unit
row a (key_0 = sum_k a_k x_k = 1) and the free key f of largest |a_f| eliminated (gram2sdpa.py):
    value = c0 + c . w,   c0 = b_f / a_f,   c_k = (b_k - b_f a_k / a_f) 10^e_k      (e_k: src/vars.map),
then the presolve keeps the variables in `active` with their coefficients (numpresolve.py writes cvec[j] of the
active j; that is right for an observable that is bounded on the feasible set, whose row vanishes on every
recession and lineality direction), and the rescaling multiplies c_j by 2^e_j (.scales, "var j e").

Checks: the x2 row made this way must equal line 5 of red/min/problem_exact.dat-s and of rs/min/problem_exact.dat-s.
Diagnostic: every observable's coefficient on each REMOVED variable, by the reason of its removal. A variable
removed alone (recession variable, or in no block) must have coefficient zero, else the observable is unbounded and
the presolved problem cannot be used for it; for a variable fixed on a direction of several variables nothing can
be read from its coefficient alone.
"""
import json
import os
import sys

import gmpy2
from gmpy2 import mpfr, mpz

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gram2sdpa as G  # noqa: E402

# the engine's `prepare` line (models_obs/bfss.model, N = 2; the same at every level: keys are numbered by weight)
OBS = {
    "x2": {1: "1/36"},
    "kinetic_per_component": {2: "1/18"},
    "x4": {4: "1/1296", 5: "1/648"},
    "x6": {17: "1/15552", 18: "-1/7776"},
    "x8": {76: "1/139968", 78: "-1/139968"},
    "O6": {19: "-1/972"},
    "O8": {75: "-1/52488", 77: "1/52488", 78: "-5/209952"},
    "O10": {258: "-1/236196", 261: "-1/236196", 262: "1/78732"},
}
DIG = 100


def frac(s):
    p, q = s.split("/")
    return mpfr(mpz(p)) / mpfr(mpz(q))


def line5(path):
    with open(path) as f:
        for _ in range(4):
            f.readline()
        return f.readline().split()


def main():
    elim, pdir, out = sys.argv[1], sys.argv[2], sys.argv[3]
    gmpy2.get_context().precision = G.PREC
    want = {0} | {k for o in OBS.values() for k in o}
    free, rows = G.solved_rows(elim, want)
    fset = set(free)
    arow = rows[0]
    f_key = max(arow, key=lambda k: abs(arow[k]))
    inv_af = 1 / arow[f_key]
    src = [l.split() for l in open(os.path.join(pdir, "src", "vars.map")) if l.strip() and not l.startswith("#")]
    keys = [int(x[1]) for x in src]
    e10 = {int(x[1]): int(x[2]) for x in src}
    if [int(x[0]) for x in src] != list(range(1, len(src) + 1)) or set(keys) != fset - {f_key}:
        raise SystemExit("objrows: src/vars.map is not the free keys of this map without key %d" % f_key)
    pj = json.load(open(os.path.join(pdir, "red", "presolve.json")))
    active = pj["active"]
    red = [l.split() for l in open(os.path.join(pdir, "red", "vars.map")) if l.strip() and not l.startswith("#")]
    if [int(x[1]) for x in red] != active:
        raise SystemExit("objrows: red/vars.map and presolve.json disagree on the active variables")
    sexp = {}
    for l in open(os.path.join(pdir, "rs", "min", "problem_exact.dat-s.scales")):
        t = l.split()
        if t and t[0] == "var":
            sexp[int(t[1])] = int(t[2])
    if sorted(sexp) != list(range(1, len(active) + 1)):
        raise SystemExit("objrows: the .scales file has not %d variables" % len(active))
    why = {j: "lineality" for j in pj["lineality"]}
    for r in pj["recession"]:
        why[r["variable"]] = "recession, alone" if r["sign"] else "recession, direction of several"
    removed = [j for j in range(1, len(keys) + 1) if j not in active]
    for j in removed:
        why.setdefault(j, "in no block")
    fmt = "{0:." + str(DIG - 1) + "e}"
    res = {"elim": elim, "presolve": pdir, "eliminated_key": f_key, "variables_in": len(keys), "active": active,
           "obs": {}, "removed_why": {str(j): why[j] for j in removed}}
    print("free keys %d, eliminated key %d, %d variables, %d active" % (len(free), f_key, len(keys), len(active)))
    for name, comb in OBS.items():
        b = {}
        for k, q in comb.items():
            row = {k: mpfr(1)} if k in fset else rows[k]
            if not row:
                raise SystemExit("objrows: key %d of %s is neither free nor solved" % (k, name))
            if any(g not in fset for g in row):
                raise SystemExit("objrows: a row of key %d leaves the free keys" % k)
            for g, v in row.items():
                b[g] = b.get(g, mpfr(0)) + frac(q) * v
        bf = b.get(f_key, mpfr(0))
        c0 = bf * inv_af
        cin = [(b.get(k, mpfr(0)) - bf * arow.get(k, mpfr(0)) * inv_af) * mpfr(10) ** e10[k] for k in keys]
        cred = [cin[j - 1] for j in active]
        crs = [cred[i] * mpfr(2) ** sexp[i + 1] for i in range(len(active))]
        big = max(abs(x) for x in cin)
        rem = {str(j): "{0:.3e}".format(cin[j - 1] / big) for j in removed}
        bad = [j for j in removed if why[j] in ("recession, alone", "in no block") and abs(cin[j - 1]) > big * mpfr(10) ** -60]
        res["obs"][name] = {"keys": {str(k): q for k, q in comb.items()}, "terms": len(b), "c0": fmt.format(c0),
                            "c_red": [fmt.format(x) if x != 0 else "0" for x in cred],
                            "c_rs": [fmt.format(x) if x != 0 else "0" for x in crs],
                            "removed_relative": rem, "unbounded_by_a_removed_variable": bad}
        print("%-22s %3d free keys in its row; c0 %s; nonzero on %d of %d active; removed variables with weight: %s%s" % (
            name, len(b), "{0:.6e}".format(c0), sum(1 for x in cred if x != 0), len(active),
            ", ".join("%s (%s) %s" % (j, why[int(j)], v) for j, v in rem.items() if float(v) != 0) or "none",
            "   UNBOUNDED through %s" % bad if bad else ""))
    # the x2 row against the files
    chk = {}
    for tag, path, mine in (("red", os.path.join(pdir, "red", "min", "problem_exact.dat-s"), res["obs"]["x2"]["c_red"]),
                            ("rs", os.path.join(pdir, "rs", "min", "problem_exact.dat-s"), res["obs"]["x2"]["c_rs"])):
        have = line5(path)
        if len(have) != len(mine):
            raise SystemExit("objrows: line 5 of %s has %d numbers" % (path, len(have)))
        worst = mpfr(0)
        for h, m in zip(have, mine):
            h, m = mpfr(h), mpfr(m)
            if h == 0 and m == 0:
                continue
            worst = max(worst, abs(h - m) / max(abs(h), abs(m)))
        chk[tag] = "{0:.3e}".format(worst)
        print("check x2 row against line 5 of %s: largest relative difference %s" % (path, chk[tag]))
    res["check_x2_line5"] = chk
    with open(out + ".tmp", "w") as o:
        json.dump(res, o, indent=1)
    os.replace(out + ".tmp", out)
    print("written", out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
