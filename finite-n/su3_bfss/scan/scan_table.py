#!/usr/bin/env python3
"""scan_table.py (2026-11-29): one line per direction of a scan folder (k*.json, k*.verify of ddverify4):
phase, iterations, the support value on both sides, the touching point, residuals, the quad check's verdict, seconds
and core-hours (seconds x the threads named in the job's start line when OUT/k<k>.times has none: 128 assumed).
usage: scan_table.py OUTDIR"""
import glob, json, os, re, sys
d = sys.argv[1]
rows = []
for f in glob.glob(os.path.join(d, "k*.json")):
    r = json.load(open(f)); k = r["k"]
    v = os.path.join(d, f"k{k}.verify"); chk = "-"
    if os.path.exists(v):
        t = open(v).read()
        m = re.search(r'JSON (\{.*\})', t)
        if m:
            q = json.loads(m.group(1))
            chk = "X %s (min eig %.1e), Y %s, gap %.1e, |R| %.1e, r %.1e" % (
                "pd" if q["X_blocks_not_pd"] == 0 else "%d blocks NOT pd" % q["X_blocks_not_pd"], q["X_min_eig"],
                "pd" if q["Y_blocks_not_pd"] == 0 else "%d blocks NOT pd" % q["Y_blocks_not_pd"], q["gap"], q["X_vs_xMat"], q["dual_res_max"])
    rows.append((k, r, chk))
tot = 0
print("  k  phase   it  h (bound)            h (point)            x2             K              p.feas   d.feas   s      start  check")
for k, r, chk in sorted(rows):
    tot += r["seconds"]
    print(f"{k:3d}  {r['phase']:6s} {r['iterations']:3d}  {float(r['h']):+.12f}  {float(r['h_primal']):+.12f}  {float(r['x']):.10f}  {float(r['y']):.10f}  "
          f"{r['p_feas_error']:.1e}  {r['d_feas_error']:.1e}  {r['seconds']:5d}  {'warm' if r.get('start', 'cold') != 'cold' else 'cold'}   {chk}")
print(f"{len(rows)} directions, {tot} s of solves")
