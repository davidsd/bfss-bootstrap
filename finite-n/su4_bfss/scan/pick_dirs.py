#!/usr/bin/env python3
"""Directions for the SU(4) L10 / L11 support scans (2026-12-07).

pass 1:  pick_dirs.py seed SCAN.jsonl N SPACING ANGLE_GAP X1 Y1
  From a lower level's engine scan (bounded directions, theta in (90, 270) degrees), keep a direction when its touching
  point is SPACING or more (plane distance) from the last kept one, or the angle moved ANGLE_GAP degrees or more; keep
  the first direction whose touching point leaves the window [0, X1] x [0, Y1] on each end. Print "N k" on the grid of N.
pass 2+: pick_dirs.py refine N GAP LEN X1 Y1 DD_JSON...
  From this level's own results: between two neighbouring bounded directions whose piece of boundary meets the window,
  add the bisecting direction on the grid of N when the outer vertex (the two support lines' intersection) is more than
  GAP from the chord of the touching points, or the touching points are more than LEN apart (the engine's refinement
  rule, Scan::refine_*). Print "N k" for the new directions.
"""
import json
import math
import sys


def dd_rows(files):
    out = []
    for f in files:
        r = json.loads(open(f).read().strip().splitlines()[-1])
        ok = (r.get('exit') in (0, 3) and float(r['relative_gap']) < 1e-6 and float(r['p_feas_error']) < 1e-6
              and float(r['d_feas_error']) < 1e-6)
        out.append(dict(N=int(r['N']), k=int(r['k']), t=2 * math.pi * int(r['k']) / int(r['N']), a=float(r['a']),
                        b=float(r['b']), h=float(r['h']), x=float(r['x']), y=float(r['y']), ok=ok))
    return out


def seed(path, N, spacing, gap, x1, y1):
    rows = []
    for line in open(path):
        r = json.loads(line)
        th = math.degrees(r['theta'])
        if r['phase'] == 'pdOPT' and 90 < th < 270:
            rows.append((th, float(r['x']), float(r['y'])))
    rows.sort()
    inside = lambda x, y: 0 <= x <= x1 and 0 <= y <= y1
    idx = [i for i, (_, x, y) in enumerate(rows) if inside(x, y)]
    lo, hi = max(idx[0] - 1, 0), min(idx[-1] + 1, len(rows) - 1)
    keep = [rows[lo]]
    for th, x, y in rows[lo + 1:hi]:
        th0, x0, y0 = keep[-1]
        if math.hypot(x - x0, y - y0) >= spacing or th - th0 >= gap:
            keep.append((th, x, y))
    keep.append(rows[hi])
    ks = sorted({round(th / 360 * N) for th, _, _ in keep})
    for k in ks:
        print(N, k)
    print(f'seed: {len(rows)} bounded directions in (90, 270), {len(idx)} touching inside the window, {len(ks)} kept '
          f'({keep[0][0]:.3f} .. {keep[-1][0]:.3f} degrees)', file=sys.stderr)


def refine(N, gap, length, x1, y1, files):
    rows = sorted([r for r in dd_rows(files) if r['ok']], key=lambda r: r['t'])
    have = {r['k'] for r in dd_rows(files)}
    new = set()
    for p, q in zip(rows, rows[1:]):
        # the outer vertex: a1 x + b1 y = h1, a2 x + b2 y = h2
        det = p['a'] * q['b'] - p['b'] * q['a']
        if abs(det) < 1e-15:
            continue
        vx = (p['h'] * q['b'] - p['b'] * q['h']) / det
        vy = (p['a'] * q['h'] - p['h'] * q['a']) / det
        px, py, qx, qy = p['x'], p['y'], q['x'], q['y']
        meets = any(0 <= x <= x1 and 0 <= y <= y1 for x, y in ((px, py), (qx, qy), (vx, vy)))
        if not meets:
            continue
        cl = math.hypot(qx - px, qy - py)
        dist = abs((qx - px) * (vy - py) - (qy - py) * (vx - px)) / cl if cl > 0 else math.hypot(vx - px, vy - py)
        if dist > gap or cl > length:
            k = (p['k'] * N // p['N'] + q['k'] * N // q['N']) // 2
            if k not in have and k != p['k'] and k != q['k']:
                new.add(k)
                print(f'  piece {math.degrees(p["t"]):.3f}..{math.degrees(q["t"]):.3f}: gap {dist:.2e} length {cl:.3f}',
                      file=sys.stderr)
    for k in sorted(new):
        print(N, k)
    print(f'refine: {len(rows)} bounded, {len(new)} new directions', file=sys.stderr)


if __name__ == '__main__':
    if sys.argv[1] == 'seed':
        seed(sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6]), float(sys.argv[7]))
    else:
        refine(int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6]), sys.argv[7:])
