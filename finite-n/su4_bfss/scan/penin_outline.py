#!/usr/bin/env python3
"""SU(4) peninsula figure (2026-12-07): outlines of the allowed regions in (x2, K) from support scans.

An allowed region is convex (finite N: a linear SDP's feasible set projected to two coordinates), so its outer
approximation is the intersection of the half-planes a x + b y <= h over the bounded directions, clipped to a window.
The figure draws that outline (as the SU(2) runs' su2_figs.py and the SU(3) runs' island_polygon.py); the touching points (x, y) lie on
the boundary and show the resolution.

Inputs, one JSON line per direction:
  engine scans (gram_bench MQM_SCAN_CACHE): k, angles, a, b, phase, bound, x, y; bounded = phase pdOPT
  sdpa-dd directions (su4dd_dir.sh *.json): N, k, a, b (strings), phase, relative_gap, p/d_feas_error, h, x, y;
    bounded = relative gap, p.feas and d.feas errors all below 1e-6 (sdpa-dd k9 reports dFEAS with exit 3 at
    converged optima: the L10/L11 x2-min solves of 2026-12-02)
usage: penin_outline.py OUT.csv WINDOW(x0,x1,y0,y1) LEVEL=FILE[,FILE...] ...
Output CSV: series,path,i,x2,K with series = level (open runs of the outline inside the window; path = run index),
series = touch<level> (touching points inside the window), and for --region LEVEL its whole clipped polygon as
series "region" (the grey level-4 region).
"""
import json
import sys

import numpy as np


def load(files):
    rows = {}
    for f in files:
        for line in open(f):
            line = line.strip()
            if not line:
                continue
            try:
                r = json.loads(line)
            except json.JSONDecodeError:
                continue
            if 'angles' in r:  # engine scan
                n, k = int(r['angles']), int(r['k'])
                ok = r['phase'] == 'pdOPT'
                h = float(r['bound'])
            else:  # sdpa-dd direction
                n, k = int(r['N']), int(r['k'])
                ok = (r.get('exit') in (0, 3) and float(r['relative_gap']) < 1e-6 and float(r['p_feas_error']) < 1e-6
                      and float(r['d_feas_error']) < 1e-6)
                h = float(r['h'])
            g = np.gcd(k, n)
            rows[(k // g, n // g)] = dict(a=float(r['a']), b=float(r['b']), h=h, x=float(r['x']), y=float(r['y']),
                                          ok=ok, phase=r['phase'])
    return rows


def clip(poly, a, b, c):
    """Sutherland-Hodgman: the part of polygon poly (n x 2) with a x + b y <= c."""
    out = []
    n = len(poly)
    for i in range(n):
        p, q = poly[i], poly[(i + 1) % n]
        fp, fq = a * p[0] + b * p[1] - c, a * q[0] + b * q[1] - c
        if fp <= 0:
            out.append(p)
        if (fp < 0 < fq) or (fq < 0 < fp):
            t = fp / (fp - fq)
            out.append(p + t * (q - p))
    return np.array(out)


def outline(rows, win):
    x0, x1, y0, y1 = win
    cx, cy, sx, sy = (x0 + x1) / 2, (y0 + y1) / 2, (x1 - x0) / 2, (y1 - y0) / 2
    poly = np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]], dtype=float)
    for r in rows.values():
        if r['ok']:
            poly = clip(poly, r['a'] * sx, r['b'] * sy, r['h'] - r['a'] * cx - r['b'] * cy)
    if len(poly) == 0:
        return None
    return np.column_stack([cx + sx * poly[:, 0], cy + sy * poly[:, 1]])


def on_win(p, q, win, tol=1e-9):
    x0, x1, y0, y1 = win
    for i, (lo, hi, w) in enumerate(((x0, x1, (x1 - x0) * tol), (y0, y1, (y1 - y0) * tol))):
        for e in (lo, hi):
            if abs(p[i] - e) <= w and abs(q[i] - e) <= w:
                return True
    return False


def runs(poly, win):
    """The outline's edges not on the window's edges, as open polylines (a closed island: one closed run)."""
    n = len(poly)
    on = [on_win(poly[i], poly[(i + 1) % n], win) for i in range(n)]
    if not any(on):
        return [np.vstack([poly, poly[:1]])]
    out, run = [], []
    start = on.index(True)
    for j in range(1, n + 1):
        i = (start + j) % n
        if on[i]:
            if run:
                run.append(poly[i])
                out.append(np.array(run))
            run = []
        else:
            if not run:
                run.append(poly[i])
            run.append(poly[(i + 1) % n])
    return out


def main():
    out, win = sys.argv[1], [float(v) for v in sys.argv[2].split(',')]
    region_level = None
    lines = ['series,path,i,x2,K']
    for arg in sys.argv[3:]:
        if arg.startswith('--region='):
            region_level = arg.split('=')[1]
            continue
        level, files = arg.split('=')
        rows = load(files.split(','))
        poly = outline(rows, win)
        nb = sum(r['ok'] for r in rows.values())
        if poly is None:
            print(f'L{level}: empty outline', file=sys.stderr)
            sys.exit(1)
        rr = runs(poly, win)
        for p, run in enumerate(rr):
            lines += [f'{level},{p},{i},{x:.12g},{y:.12g}' for i, (x, y) in enumerate(run)]
        if level == region_level:
            lines += [f'region,0,{i},{x:.12g},{y:.12g}' for i, (x, y) in enumerate(poly)]
        tp = [(r['x'], r['y']) for r in rows.values() if r['ok'] and win[0] <= r['x'] <= win[1] and win[2] <= r['y'] <= win[3]]
        tp.sort()
        lines += [f'touch{level},0,{i},{x:.12g},{y:.12g}' for i, (x, y) in enumerate(tp)]
        xmin = min(r['x'] for r in rows.values() if r['ok'])
        # resolution: largest distance from an outline vertex inside the frame to the nearest touching point
        print(f'L{level}: {len(rows)} directions, {nb} bounded, outline {len(poly)} vertices in {len(rr)} run(s), '
              f'{len(tp)} touching points in the window, smallest touching x2 {xmin:.9f}')
    open(out, 'w').write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()
