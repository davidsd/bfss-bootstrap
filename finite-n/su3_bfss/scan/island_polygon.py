#!/usr/bin/env python3
"""Island polygons from an svscan JSONL (2026-11-25). Input: one line per direction t_k = 2 pi k/N with the
support value h(t) = max (cos t x2 + sin t K) (the dual objective, a bound) and the touching point (x, y) from the primal
solution. Output CSV rows (kind, i, x2, K):
  outer: the polygon cut out by the supporting half-planes cos t x2 + sin t K <= h(t), vertices from consecutive
         directions (the scan's allowed region; it contains the island);
  inner: the touching points in angle order (inside the island up to the solver's tolerance).
Only pdOPT directions are used; others are listed and dropped. Prints the extremes and the outer-inner gap.
usage: island_polygon.py SVSCAN.jsonl OUT.csv"""
import json, sys
from decimal import Decimal as D, getcontext
getcontext().prec = 40
rows, bad = {}, []
# 2026-11-29: a direction that did not end pdOPT is used when its two sides are within ISLAND_GAP (default 0: none) and
# its matrix residual is below 1e-15: SU(3) L12 with sdpa-dd ends by the Schur complement's Cholesky failing near
# mu 1e-12 (phase pFEAS / pdFEAS), with the bound side h good to ~1e-8 (quad check) and the sides 1e-7 .. 2e-5 apart.
import os
GAP = float(os.environ.get('ISLAND_GAP', '0'))
bygap = []
for line in open(sys.argv[1]):
    if not line.strip(): continue
    r = json.loads(line)
    if r['phase'] == 'pdOPT':
        rows[r['k']] = r
    elif GAP > 0 and abs(float(r['h']) - float(r['h_primal'])) <= GAP and r['p_feas_error'] <= 1e-15:
        rows[r['k']] = r; bygap.append((r['k'], r['phase'], float(f"{abs(float(r['h']) - float(r['h_primal'])):.2g}")))
    else:
        bad.append((r['k'], r['phase']))
if bad: print('dropped (not pdOPT):', bad)
if bygap: print(f'used although not pdOPT (sides within {GAP:g}):', bygap)
ks = sorted(rows)
N = rows[ks[0]]['N']
print(f'{len(ks)} directions of {N} (step {"/".join(sorted({str(b - a) for a, b in zip(ks, ks[1:])}))})')
outer = []
for a, b in zip(ks, ks[1:] + ks[:1]):
    ra, rb = rows[a], rows[b]
    a1, b1, h1 = D(ra['a']), D(ra['b']), D(ra['h'])
    a2, b2, h2 = D(rb['a']), D(rb['b']), D(rb['h'])
    det = a1 * b2 - a2 * b1
    outer.append(((h1 * b2 - h2 * b1) / det, (a1 * h2 - a2 * h1) / det))
# 2026-11-29: with ISLAND_CLIP=1 the outer polygon is the intersection of all the supporting half-planes (a box clipped
# by each of them in turn), not the chain of crossings of neighbouring lines. The two agree when every line touches
# the polygon; they differ when a bound is loose by more than its neighbours allow (SU(3) L12, k 112: its bound side is
# 6.8e-5 behind its point side, and its crossings with the neighbours stuck out 1.5e-4 beyond the x2 >= 0.296427 line).
if os.environ.get('ISLAND_CLIP', '0') == '1':
    xs = [float(rows[k]['x']) for k in ks]; ys = [float(rows[k]['y']) for k in ks]
    m = 10 * max(max(xs) - min(xs), max(ys) - min(ys))
    poly = [(D(min(xs) - m), D(min(ys) - m)), (D(max(xs) + m), D(min(ys) - m)), (D(max(xs) + m), D(max(ys) + m)), (D(min(xs) - m), D(max(ys) + m))]
    active = []
    for k in ks:
        a, b, h = D(rows[k]['a']), D(rows[k]['b']), D(rows[k]['h'])
        val = [a * p[0] + b * p[1] - h for p in poly]
        if all(v <= 0 for v in val): continue
        new = []
        for i in range(len(poly)):
            p, q, vp, vq = poly[i], poly[(i + 1) % len(poly)], val[i], val[(i + 1) % len(poly)]
            if vp <= 0: new.append(p)
            if (vp < 0 and vq > 0) or (vp > 0 and vq < 0):
                t = vp / (vp - vq); new.append((p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])))
        poly = new
    # which lines still touch the polygon
    for k in ks:
        a, b, h = D(rows[k]['a']), D(rows[k]['b']), D(rows[k]['h'])
        if max(a * p[0] + b * p[1] - h for p in poly) > D('-1e-12'): active.append(k)
    print(f'clipped polygon: {len(poly)} vertices; lines not touching it (looser than their neighbours allow): {[k for k in ks if k not in active]}')
    outer = poly
inner = [(D(rows[k]['x']), D(rows[k]['y'])) for k in ks]
with open(sys.argv[2], 'w') as o:
    o.write('kind,i,x2,K\n')
    for kind, pts in (('outer', outer), ('inner', inner)):
        for i, (x, y) in enumerate(pts):
            o.write(f'{kind},{i},{f'{x:.16g}'},{f'{y:.16g}'}\n')
for kind, pts in (('outer', outer), ('inner', inner)):
    xs, ys = [p[0] for p in pts], [p[1] for p in pts]
    print(f'{kind}: x2 [{min(xs):.12g}, {max(xs):.12g}], K [{min(ys):.12g}, {max(ys):.12g}]')
gap = max(min(((p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2).sqrt() for q in inner) for p in outer)
print(f'largest distance from an outer vertex to the nearest touching point: {gap:.3g}')
