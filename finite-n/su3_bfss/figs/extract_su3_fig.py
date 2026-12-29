#!/usr/bin/env python3
"""Recover the curves of the paper's SU(3) figure su(3)/su3_region_K_L10.pdf (Mathematica export, no source at hand;
SU(3) runs, 2026-11-25) from its vector content: every stroked path inside the plot frame's clip, by stroke colour
(L4 0.5 G, L5 0 1 0, L6 0 0 1, L7 1 0 0, L8 0.5 0 0.5, L9 0 G, L10 0.8 0.5 0), and the 0.9-gray filled region.
Data coordinates from the frame and ticks: x = (X - 104.544)/(636.768/1.3) (ticks 0, 0.2, ... at 104.544, 202.508308, ...),
y = (Y - 66.528)/358.56 (ticks 0, 0.2, ... at 66.528, 138.24, ...). The PDF's 6-decimal coordinates give the curves to
~3e-9 in x2 and K; they are the plotted polylines (Mathematica's sampled boundary), not the original scan points.
usage: mutool show -b <decompressed pdf> <content obj> > content.txt; extract_su3_fig.py content.txt OUT.csv"""
import sys
X0, SX = 104.544, 636.768 / 1.3
Y0, SY = 66.528, 394.416 / 1.1
COL = {(0.5, 0.5, 0.5): 4, (0.0, 1.0, 0.0): 5, (0.0, 0.0, 1.0): 6, (1.0, 0.0, 0.0): 7, (0.5, 0.0, 0.5): 8,
       (0.0, 0.0, 0.0): 9, (0.8, 0.5, 0.0): 10}
toks, intext = [], False
for line in open(sys.argv[1], encoding='latin1'):
    t = line.split()
    if 'BT' in t: intext = True
    if not intext: toks += t
    if 'ET' in t: intext = False
stack, num = [], []
stroke, fill, clip = (0, 0, 0), (0, 0, 0), False
path, cur, out = [], None, []
for tk in toks:
    try:
        num.append(float(tk)); continue
    except ValueError:
        pass
    if tk == 'q': stack.append((stroke, fill, clip))
    elif tk == 'Q': stroke, fill, clip = stack.pop()
    elif tk == 'G': stroke = (num[-1],) * 3
    elif tk == 'RG': stroke = tuple(num[-3:])
    elif tk == 'g': fill = (num[-1],) * 3
    elif tk == 're': clip = abs(num[-4] - X0) < 1e-6 and abs(num[-3] - Y0) < 1e-6
    elif tk == 'm': cur = [(num[-2], num[-1])]; path.append(cur)
    elif tk == 'l': cur.append((num[-2], num[-1]))
    elif tk in ('S', 'f', 'B'):
        kind = 'stroke' if tk == 'S' else 'fill'
        for p in path:
            if clip and kind == 'stroke' and stroke in COL: out.append((COL[stroke], p))
            if clip and tk == 'f' and abs(fill[0] - 0.9) < 1e-9: out.append(('region', p))
        path = []
    num = [] if tk not in ('cs', 'CS', 'gs') else num
with open(sys.argv[2], 'w') as o:
    o.write('series,path,i,x2,K\n')
    seen = {}
    for s, p in out:
        j = seen.get(s, 0); seen[s] = j + 1
        for i, (x, y) in enumerate(p):
            o.write(f'{s},{j},{i},{(x - X0) / SX:.10f},{(y - Y0) / SY:.10f}\n')
for s, n in seen.items():
    print(s, n, 'paths', sum(len(p) for t, p in out if t == s), 'points')
