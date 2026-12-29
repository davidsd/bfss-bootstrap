#!/usr/bin/env python3
"""cmpscan.py OLD_DIR NEW_DIR [OBS ...]

Compares two support scans direction by direction (2026-12-02): for each observable, the pdOPT lines of
OLD_DIR/scan_x2_<obs>.jsonl and NEW_DIR/scan_x2_<obs>.jsonl with the same direction K/N (the last pdOPT line of each).
A line's bound is a x2 + b y with a = cos(theta)/sx, b = sin(theta)/sy, so a bound difference is in units of the
island's width along that direction. Prints, per observable: the number of common directions, the largest |new - old|
and its direction, how many moved out (new > old: the new problem allows more) and in, and the box (the four axis
lines) of each. Standard library only (decimal), for the system python3 of any machine.
"""
import json
import os
import sys
from decimal import Decimal, getcontext
from fractions import Fraction

getcontext().prec = 60
OBS = ["kinetic_per_component", "x4", "x6", "x8", "O6", "O10", "O8"]


def lines(path):
    out = {}
    for l in open(path):
        if not l.strip():
            continue
        r = json.loads(l)
        if r["phase"] == "pdOPT":
            out[Fraction(int(r["k"]), int(r["angles"])) % 1] = r
    return out


def box(d):
    # the axis lines: bound = a x2 (K/N = 0, 1/2) or b y (1/4, 3/4), so the edge is bound / a or bound / b
    def edge(f):
        r = d.get(f)
        if r is None:
            return None
        return Decimal(r["bound_hp"]) / Decimal(r["a_hp"] if f in (0, Fraction(1, 2)) else r["b_hp"])
    return {"x2": (edge(Fraction(1, 2)), edge(Fraction(0))), "y": (edge(Fraction(3, 4)), edge(Fraction(1, 4)))}


def main():
    old_dir, new_dir = sys.argv[1], sys.argv[2]
    obs = sys.argv[3:] or OBS
    worst_all = Decimal(0)
    for o in obs:
        po, pn = os.path.join(old_dir, "scan_x2_%s.jsonl" % o), os.path.join(new_dir, "scan_x2_%s.jsonl" % o)
        if not (os.path.exists(po) and os.path.exists(pn)):
            print("%-22s missing file" % o)
            continue
        do, dn = lines(po), lines(pn)
        common = [f for f in do if f in dn]
        worst, wf, up, down, same_dir = Decimal(0), None, 0, 0, True
        for f in common:
            ro, rn = do[f], dn[f]
            if abs(Decimal(ro["a_hp"]) - Decimal(rn["a_hp"])) > abs(Decimal(ro["a_hp"])) * Decimal("1e-12") + Decimal("1e-30") or \
               abs(Decimal(ro["b_hp"]) - Decimal(rn["b_hp"])) > abs(Decimal(ro["b_hp"])) * Decimal("1e-12") + Decimal("1e-30"):
                same_dir = False
            dlt = Decimal(rn["bound_hp"]) - Decimal(ro["bound_hp"])
            up += dlt > 0
            down += dlt < 0
            if abs(dlt) > abs(worst):
                worst, wf = dlt, f
        worst_all = max(worst_all, abs(worst))
        bo, bn = box(do), box(dn)
        print("%-22s %2d common of %d old / %d new; directions %s; largest |new-old| %.3e at %s (%s); out %d, in %d" % (
            o, len(common), len(do), len(dn), "same" if same_dir else "DIFFER", float(abs(worst)), wf,
            "%s bits" % dn[wf]["solver"] if wf is not None else "-", up, down))
        for k in ("x2", "y"):
            print("    %-3s old [%s, %s]  new [%s, %s]" % (k, *(("%.15g" % v) if v is not None else "-" for v in bo[k] + bn[k])))
    print("largest |new - old| over all: %.3e (island widths)" % float(worst_all))


if __name__ == "__main__":
    main()
