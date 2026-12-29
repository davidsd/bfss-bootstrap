#!/usr/bin/env python3
"""The paper's three SU(2) island figures (BFSS_bootstrap.tex: fig:su2-kinetic, fig:su2-radial, fig:su2-growth-closing)
from the engine's support scans (2026-11-25). Redraws Kabir Bajaj's figures in the same style, from our scans,
with the levels of the original figures and the new ones (14, 15, 16).

Data: one file per (level, observable), JSON lines of the engine's MQM_SCAN_CACHE (k, angles, theta, a, b, phase,
bound, x, y): the support value `bound` = max over the allowed set of a x + b y, x = <tr X^2>, y = the observable.
An allowed region is convex: its outer approximation is the intersection of the half-planes a x + b y <= bound over
the directions solved to pdOPT (pUNBD/dUNBD: unbounded that way, no constraint), clipped to a window. That is what is
drawn. The touching points (x, y) lie on the boundary; the gap between the two shows the resolution.

usage: su2_figs.py DATA_DIR OUT_DIR       (DATA_DIR/L<level>/scan_x2_<obs>.jsonl)
"""
import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

plt.rcParams.update({
    'font.family': 'STIXGeneral', 'mathtext.fontset': 'stix', 'font.size': 9,
    'axes.linewidth': 0.8, 'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
    'xtick.minor.visible': True, 'ytick.minor.visible': True, 'legend.frameon': False, 'pdf.fonttype': 42,
})

COLOR = {4: '#8c8c8c', 5: '#00e600', 6: '#0000ff', 7: '#ff0000', 8: '#7f007f', 9: '#000000', 10: '#cc8400',
         11: '#169c9c', 12: '#ff00ff', 13: '#007f00', 14: '#8b4513', 15: '#00a5e5', 16: '#d4a017'}
K = 'kinetic_per_component'
LABEL = {K: r'$\langle K\rangle$', 'x4': r'$\langle \mathrm{tr}\, X^4\rangle$', 'x6': r'$\langle \mathrm{tr}\, X^6\rangle$',
         'x8': r'$\langle \mathrm{tr}\, X^8\rangle$', 'O6': r'$\langle \mathcal{O}_6\rangle$',
         'O10': r'$\langle \mathcal{O}_{10}\rangle$', 'O8': r'$\langle \mathcal{O}_8\rangle$'}
XLABEL = r'$\langle \mathrm{tr}\, X^2\rangle$'


def load(data, level, obs):
    p = os.path.join(data, f'L{level}', f'scan_x2_{obs}.jsonl')
    if not os.path.exists(p):
        return None
    rows = {}
    for line in open(p):
        line = line.strip()
        if not line:
            continue
        try:
            r = json.loads(line)
        except json.JSONDecodeError:  # a line cut short (a preempted or killed scan job)
            continue
        g = np.gcd(int(r['k']), int(r['angles']))
        rows[(int(r['k']) // g, int(r['angles']) // g)] = r  # the last line of a direction wins
    return list(rows.values())


def clip(poly, a, b, c):
    """Sutherland-Hodgman: the part of polygon `poly` (n x 2) with a x + b y <= c."""
    if len(poly) == 0:
        return poly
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


def region(rows, box):
    """The outer polygon (in data units) of the half-planes clipped to box = (x0, x1, y0, y1); with the touching
    points. Computed in coordinates centred and scaled on the box (the islands are ~1e-5 of their position)."""
    x0, x1, y0, y1 = box
    cx, cy, sx, sy = (x0 + x1) / 2, (y0 + y1) / 2, (x1 - x0) / 2, (y1 - y0) / 2
    poly = np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]], dtype=float)
    pts = []
    for r in rows:
        if r['phase'] != 'pdOPT':
            continue
        a, b, c = float(r['a']), float(r['b']), float(r['bound'])
        # a x + b y <= c with x = cx + sx u, y = cy + sy v
        poly = clip(poly, a * sx, b * sy, c - a * cx - b * cy)
        pts.append((float(r['x']), float(r['y'])))
    if len(poly) == 0:
        return None, np.array(pts)
    return np.column_stack([cx + sx * poly[:, 0], cy + sy * poly[:, 1]]), np.array(pts)


def on_box(p, q, box, tol=1e-9):
    x0, x1, y0, y1 = box
    wx, wy = (x1 - x0) * tol, (y1 - y0) * tol
    for i, (lo, hi, w) in enumerate(((x0, x1, wx), (y0, y1, wy))):
        for e in (lo, hi):
            if abs(p[i] - e) <= w and abs(q[i] - e) <= w:
                return True
    return False


def draw(ax, poly, box, color, lw=1.4, fill=None, closed_only=False, zorder=3):
    """The polygon's edges, without those on the window's edges (an open region runs out of the window there)."""
    if poly is None or len(poly) < 3:
        return False
    n = len(poly)
    edges_on = [on_box(poly[i], poly[(i + 1) % n], box) for i in range(n)]
    closed = not any(edges_on)
    if closed_only and not closed:
        return False
    if fill:
        ax.fill(poly[:, 0], poly[:, 1], color=fill, lw=0, zorder=0)
    if closed:
        ax.plot(np.append(poly[:, 0], poly[0, 0]), np.append(poly[:, 1], poly[0, 1]), color=color, lw=lw, zorder=zorder,
                solid_joinstyle='round')
        return True
    # the open boundary: the runs of edges between two edges on the box
    start = edges_on.index(True)
    run = []
    for j in range(1, n + 1):
        i = (start + j) % n
        if edges_on[i]:
            if run:
                run.append(poly[i])
                r = np.array(run)
                ax.plot(r[:, 0], r[:, 1], color=color, lw=lw, zorder=zorder, solid_joinstyle='round')
            run = []
        else:
            if not run:
                run.append(poly[i])
            run.append(poly[(i + 1) % n])
    return True


def extent(data, level, obs, pad=0.12):
    """The box of a closed island (from a wide clip), padded."""
    rows = load(data, level, obs)
    if not rows:
        return None
    pts = np.array([(float(r['x']), float(r['y'])) for r in rows if r['phase'] == 'pdOPT'])
    if len(pts) < 3:
        return None
    x0, y0 = pts.min(axis=0)
    x1, y1 = pts.max(axis=0)
    w, h = x1 - x0, y1 - y0
    big = (x0 - 50 * w, x1 + 50 * w, y0 - 50 * h, y1 + 50 * h)
    poly, _ = region(rows, big)
    if poly is None:
        return None
    x0, y0 = poly.min(axis=0)
    x1, y1 = poly.max(axis=0)
    if min(abs(x0 - big[0]), abs(x1 - big[1]), abs(y0 - big[2]), abs(y1 - big[3])) < 1e-9 * w:
        return None  # not closed
    w, h = x1 - x0, y1 - y0
    return (x0 - pad * w, x1 + pad * w, y0 - pad * h, y1 + pad * h)


def union(boxes):
    boxes = [b for b in boxes if b]
    if not boxes:
        return None
    return (min(b[0] for b in boxes), max(b[1] for b in boxes), min(b[2] for b in boxes), max(b[3] for b in boxes))


def panel(ax, data, obs, levels, box, fill_level=None, tiny=0.02):
    """The regions of `levels` in the window `box`. A closed island smaller than `tiny` of the window in both directions
    cannot be drawn (its outline's line width is larger than the island: it printed as a small square): the largest
    such island is marked by a round dot in its colour instead (2026-11-30), its shape is in an inset."""
    drawn, small, near = [], [], []
    rel = lambda e: max((e[1] - e[0]) / (box[1] - box[0]), (e[3] - e[2]) / (box[3] - box[2]))
    for L in levels:
        rows = load(data, L, obs)
        if not rows:
            continue
        e = extent(data, L, obs, pad=0.0)
        if e and rel(e) < tiny:
            small.append((L, e))
            drawn.append(L)
            continue
        if e and rel(e) < 2.5 * tiny:
            near.append(e)  # a small island drawn as an outline: it marks the place already
        poly, _ = region(rows, box)
        if draw(ax, poly, box, COLOR[L], fill='#e6e6e6' if L == fill_level else None):
            drawn.append(L)
    if small:
        L, e = min(small)
        cx, cy = (e[0] + e[1]) / 2, (e[2] + e[3]) / 2
        if not any(n[0] <= cx <= n[1] and n[2] <= cy <= n[3] for n in near):
            ax.plot([cx], [cy], 'o', ms=3.2, color=COLOR[L], mew=0, zorder=4)
    ax.set_xlim(box[0], box[1])
    ax.set_ylim(box[2], box[3])
    return drawn


def inset(ax, data, obs, levels, pos, marker_levels=(), fontsize=6.5, nticks=3, edge=False):
    """An inset (pos in the parent's axes fraction) zoomed on the closed islands of `levels`; `marker_levels` (the next,
    smaller islands, also drawn in their own inset) are filled at their true shape and size. edge: two ticks an axis,
    far apart (the new levels' insets are narrow and their labels long; labels aligned inward collided)."""
    box = union([extent(data, L, obs) for L in levels])
    if box is None:
        return None
    ia = ax.inset_axes(pos)
    for L in levels:
        rows = load(data, L, obs)
        if rows:
            poly, _ = region(rows, box)
            draw(ia, poly, box, COLOR[L], lw=1.1, closed_only=True)
    # the smaller islands at their true size and shape (until 2026-11-30 a filled square of their box, at least 2.5 % x
    # 3.5 % of the inset): each filled in its colour, the larger first, with a hairline edge so the smallest still shows
    for L in marker_levels:
        rows = load(data, L, obs)
        if rows and extent(data, L, obs, pad=0.0):
            poly, _ = region(rows, box)
            if poly is not None and len(poly) >= 3:
                ia.fill(poly[:, 0], poly[:, 1], color=COLOR[L], lw=0.35, ec=COLOR[L], zorder=5, joinstyle='round')
    ia.set_xlim(box[0], box[1])
    ia.set_ylim(box[2], box[3])
    ia.tick_params(labelsize=6 if edge else fontsize, length=2, which='major', pad=1.5)
    ia.tick_params(length=1, which='minor')
    if edge:
        two_ticks(ia, 'x', box[0], box[1])
        two_ticks(ia, 'y', box[2], box[3])
    else:
        compact_ticks(ia.xaxis, box[0], box[1], 2)
        compact_ticks(ia.yaxis, box[2], box[3], 2)
    return ia


def two_ticks(ax, which, lo, hi):
    """Two ticks on a round step inside [lo, hi], at least 55% of the range apart (the largest such step), labelled
    with the decimals the step needs (centred labels: they may overhang the inset by half a label)."""
    axis = ax.xaxis if which == 'x' else ax.yaxis
    span = hi - lo
    for k in range(int(np.floor(np.log10(span))) + 1, int(np.floor(np.log10(span))) - 4, -1):
        for m in (5, 2.5, 2, 1):
            s = m * 10.0 ** k
            t0, t1 = np.ceil(lo / s - 1e-9) * s, np.floor(hi / s + 1e-9) * s
            if t1 - t0 >= 0.55 * span:
                dec = max(0, int(np.ceil(-np.log10(s) - 1e-9)) + (1 if m == 2.5 else 0))
                axis.set_major_locator(matplotlib.ticker.FixedLocator([t0, t1]))
                axis.set_major_formatter(matplotlib.ticker.FormatStrFormatter(f'%.{dec}f'))
                axis.set_minor_locator(matplotlib.ticker.AutoMinorLocator(2))
                return
    compact_ticks(axis, lo, hi, 2)


def compact_ticks(axis, lo, hi, n):
    """About n ticks on a round step, each label with just the decimals the step needs."""
    loc = matplotlib.ticker.MaxNLocator(nbins=n, steps=[1, 2, 2.5, 5, 10], min_n_ticks=2)
    ticks = [t for t in loc.tick_values(lo, hi) if lo <= t <= hi]
    if len(ticks) >= 2:
        step = ticks[1] - ticks[0]
        dec = max(0, int(np.ceil(-np.log10(step) - 1e-9)))
        axis.set_major_locator(matplotlib.ticker.FixedLocator(ticks))
        axis.set_major_formatter(matplotlib.ticker.FormatStrFormatter(f'%.{dec}f'))
        axis.set_minor_locator(matplotlib.ticker.AutoMinorLocator(2))


def legend(fig, ax, levels, x=1.02):
    hs = [plt.Line2D([], [], color=COLOR[L], lw=1.6) for L in levels]
    ax.legend(hs, [f'Level {L}' for L in levels], loc='center left', bbox_to_anchor=(x, 0.5), fontsize=8.5,
              handlelength=1.6)


def fig_kinetic(data, out, new):
    fig, ax = plt.subplots(figsize=(475.2 / 72, 252 / 72))
    levels = [L for L in range(4, 17) if load(data, L, K)]
    panel(ax, data, K, levels, (0, 1, 0, 1), fill_level=4)
    ax.set_xlabel(XLABEL)
    ax.set_ylabel(LABEL[K])
    ax.xaxis.set_major_locator(matplotlib.ticker.MultipleLocator(0.2))
    ax.yaxis.set_major_locator(matplotlib.ticker.MultipleLocator(0.2))
    inset(ax, data, K, [10, 11], [0.13, 0.62, 0.31, 0.33], marker_levels=[12, 13])
    inset(ax, data, K, [12, 13], [0.50, 0.22, 0.30, 0.29], marker_levels=[L for L in new if L in levels])
    if any(L in levels for L in new):
        inset(ax, data, K, [L for L in new if L in levels], [0.53, 0.77, 0.22, 0.20], edge=True)  # clear of the curves
    legend(fig, ax, levels)
    fig.subplots_adjust(left=0.10, right=0.76, bottom=0.17, top=0.97)
    fig.savefig(out)
    plt.close(fig)


def fig_radial(data, out, new):
    fig, axs = plt.subplots(1, 3, figsize=(824.4 / 72, 237.6 / 72))
    allv = set()
    # tr X^4: levels 8-11 as in the original, the new islands in an inset
    lv4 = [L for L in [8, 9, 10, 11] if load(data, L, 'x4')]
    allv |= set(panel(axs[0], data, 'x4', lv4, (0.27, 0.34, 0.080, 0.0965)))
    inset(axs[0], data, 'x4', [10, 11], [0.55, 0.12, 0.42, 0.40], marker_levels=[L for L in new if load(data, L, 'x4')])
    nl = [L for L in new if load(data, L, 'x4')]
    if nl:
        inset(axs[0], data, 'x4', nl, [0.55, 0.60, 0.42, 0.36], edge=True)
        allv |= set(nl)
    # tr X^6: levels 10-13
    lv6 = [L for L in [10, 11, 12, 13] if load(data, L, 'x6')]
    allv |= set(panel(axs[1], data, 'x6', lv6, (0.2810, 0.2836, 0.0262, 0.0272)))
    nl6 = [L for L in new if load(data, L, 'x6')]
    inset(axs[1], data, 'x6', [12, 13], [0.07, 0.12, 0.33, 0.36], marker_levels=nl6)
    if nl6:
        inset(axs[1], data, 'x6', nl6, [0.56, 0.60, 0.24, 0.32], edge=True)  # labels right of the level-11 wall
        allv |= set(nl6)
    # tr X^8: levels 12, 13 (open) and the islands from 14 on
    lv8 = [L for L in [12, 13] if load(data, L, 'x8')]
    allv |= set(panel(axs[2], data, 'x8', lv8, (0.28255, 0.28262, 0.0080, 0.0102)))
    nl8 = [L for L in [14, 15, 16] if load(data, L, 'x8')]
    if nl8:
        for L in nl8:  # the small islands in the main window too
            rows = load(data, L, 'x8')
            poly, _ = region(rows, (0.28255, 0.28262, 0.0080, 0.0102))
            draw(axs[2], poly, (0.28255, 0.28262, 0.0080, 0.0102), COLOR[L], lw=1.2)
        inset(axs[2], data, 'x8', nl8, [0.25, 0.10, 0.45, 0.40], edge=True)
        allv |= set(nl8)
    for a, o in zip(axs, ['x4', 'x6', 'x8']):
        a.set_xlabel(XLABEL)
        a.set_ylabel(LABEL[o])
        compact_ticks(a.xaxis, *a.get_xlim(), 4)
        compact_ticks(a.yaxis, *a.get_ylim(), 4)
    legend(fig, axs[2], sorted(allv), x=1.08)
    fig.subplots_adjust(left=0.07, right=0.87, bottom=0.19, top=0.96, wspace=0.42)
    fig.savefig(out)
    plt.close(fig)


def fig_growth(data, out, new):
    fig, axs = plt.subplots(1, 3, figsize=(872.4 / 72, 237.6 / 72))
    allv = set()
    spec = [('O6', [8, 9, 10, 11, 12, 13], (0.270, 0.340, 0.0075, 0.0135)),
            ('O10', [10, 11, 12, 13], (0.2815, 0.2855, 0.01077, 0.01099)),
            ('O8', [10, 11, 12, 13], (0.2816, 0.2833, 0.0164, 0.0166))]
    for a, (o, lv, box) in zip(axs, spec):
        lv = [L for L in lv if load(data, L, o)]
        allv |= set(panel(a, data, o, lv, box))
        nl = [L for L in new if load(data, L, o)]
        if o == 'O6':
            inset(a, data, o, [12, 13], [0.10, 0.55, 0.26, 0.40], marker_levels=nl)
            inset(a, data, o, [10, 11], [0.45, 0.55, 0.26, 0.40], marker_levels=[12, 13])
            if nl:  # below the level-8 boundary, where nothing is drawn
                inset(a, data, o, nl, [0.14, 0.05, 0.31, 0.26], edge=True)
        else:
            inset(a, data, o, [12, 13], [0.52, 0.52, 0.42, 0.42], marker_levels=nl)
            if nl:  # O10: right of the level-10 box; O8: the lower left, as before
                inset(a, data, o, nl, [0.58, 0.07, 0.38, 0.36] if o == 'O10' else [0.08, 0.08, 0.32, 0.32], edge=True)
        allv |= set(nl)
        a.set_xlabel(XLABEL)
        a.set_ylabel(LABEL[o])
        compact_ticks(a.xaxis, *a.get_xlim(), 4)
        compact_ticks(a.yaxis, *a.get_ylim(), 4)
    legend(fig, axs[2], sorted(allv), x=1.08)
    fig.subplots_adjust(left=0.07, right=0.87, bottom=0.19, top=0.96, wspace=0.45)
    fig.savefig(out)
    plt.close(fig)


def table(data, out):
    """Each (level, observable): the outer box of its region (bounded ways only), for the record."""
    with open(out, 'w') as f:
        f.write('level\tobservable\tdirections\tpdOPT\tx2_min\tx2_max\ty_min\ty_max\n')
        for L in range(4, 17):
            for o in [K, 'x4', 'x6', 'x8', 'O6', 'O10', 'O8']:
                rows = load(data, L, o)
                if not rows:
                    continue
                ok = [r for r in rows if r['phase'] == 'pdOPT']
                b = extent(data, L, o, pad=0.0)
                vals = ['%.12g' % v for v in b] if b else ['open'] * 4
                f.write(f'{L}\t{o}\t{len(rows)}\t{len(ok)}\t' + '\t'.join(vals) + '\n')


if __name__ == '__main__':
    data, outdir = sys.argv[1], sys.argv[2]
    new = [14, 15, 16]
    os.makedirs(outdir, exist_ok=True)
    fig_kinetic(data, os.path.join(outdir, 'su2_K_x2.pdf'), new)
    fig_radial(data, os.path.join(outdir, 'su2_xk_x2.pdf'), new)
    fig_growth(data, os.path.join(outdir, 'su2_growth_closing.pdf'), new)
    table(data, os.path.join(outdir, 'su2_islands.tsv'))
    print('wrote', outdir)
