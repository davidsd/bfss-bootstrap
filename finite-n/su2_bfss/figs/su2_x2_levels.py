#!/usr/bin/env python3
"""The <tr X^2> islands by level, in one dimension (2026-11-28; levels 14 and 15 with the cut 2026-11-29).

Levels 9-13: the boxes of the support scans (su2_islands.tsv; unfiltered relations). Levels 14-16: relations cut by
multiplier growth (Q: 2g < 20, H: 2g < 22; re-selection, option (b)), the two GPU SDPB solves at 256 bits of each
level's problem: L14 and L15 jobs 8060 and 8063 (presolve cut_pre.sb on cluster A), L16 job 7966 (75 batches,
rows of growth >= 5 operators also left out in Gram batches 25, 28, 54, 75). With the cut L14 is 0.8 % wider than
unfiltered ([0.282577871355, 0.282581921520]) and L15 is unchanged to 15 digits.

Left: levels 14-16 around the wavefunction value (Bajaj-Lin, arXiv:2611.14512, Table 2: <Tr X^2> = 8.074210 in their
normalisation = ours x 72 / 2^(4/3)); the grey band is half a unit of its last digit. Right: the width by level.

usage: su2_x2_levels.py OUT_DIR
"""
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

plt.rcParams.update({
    'font.family': 'STIXGeneral', 'mathtext.fontset': 'stix', 'font.size': 9,
    'axes.linewidth': 0.8, 'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
    'legend.frameon': False, 'pdf.fonttype': 42,
})
COLOR = {9: '#000000', 10: '#cc8400', 11: '#169c9c', 12: '#ff00ff', 13: '#007f00', 14: '#8b4513', 15: '#00a5e5',
         16: '#d4a017'}
F = 72 / 2 ** (4 / 3)                    # paper's normalisation / ours
WF, DWF = 8.074210 / F, 0.5e-6 / F       # wavefunction value and half a unit of its last digit, ours
ISL = {9: (0.275480747191, 0.333277439521), 10: (0.28168826137, 0.28326048927), 11: (0.281709244388, 0.283130319988),
       12: (0.282555481326, 0.282603061663), 13: (0.282562146001, 0.282596688175),
       14: (0.282577839912, 0.282581923216), 15: (0.282578749306, 0.282581459225),
       16: (0.282579339680, 0.282580174018)}


def main(out):
    os.makedirs(out, exist_ok=True)
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.4, 3.0), gridspec_kw={'width_ratios': [1.6, 1]})

    # left: levels 14-16 around the wavefunction value, in units of 1e-6
    for L in (14, 15, 16):
        lo, hi = [(v - WF) * 1e6 for v in ISL[L]]
        a.barh(L, hi - lo, left=lo, height=0.5, color=COLOR[L], lw=0, zorder=3)
        a.text(hi + 0.08, L, r'width $%.2f\times10^{-6}$' % (hi - lo), va='center', ha='left', fontsize=7.5)
    a.axvspan(-DWF * 1e6, DWF * 1e6, color='0.55', lw=0, zorder=4)
    a.axvline(0, color='k', lw=0.7, ls=(0, (4, 3)), zorder=5)
    a.set_ylim(16.65, 13.35)
    a.set_xlim(-2.3, 4.3)
    a.set_yticks([14, 15, 16])
    a.set_yticklabels(['Level 14', 'Level 15', 'Level 16'])
    a.text(0.08, 13.52, 'multiplier cut at levels 14\u201316', fontsize=7.5, va='center', ha='left')
    a.tick_params(axis='y', length=0)
    a.minorticks_on()
    a.tick_params(axis='y', which='minor', left=False, right=False)
    a.set_xlabel(r'$\left(\langle \mathrm{tr}\, X^2\rangle - \langle \mathrm{tr}\, X^2\rangle_{\rm wavefunction}\right)\times 10^{6}$')
    top = a.secondary_xaxis('top', functions=(lambda d: (WF + d * 1e-6) * F, lambda t: (t / F - WF) * 1e6))
    top.set_xticks([8.07416, 8.07420, 8.07424, 8.07428, 8.07432])
    top.set_xticklabels(['8.07416', '8.07420', '8.07424', '8.07428', '8.07432'])
    top.set_xlabel(r'$\langle \mathrm{Tr}\, X^2\rangle$, normalisation of arXiv:2611.14512', fontsize=8)
    a.tick_params(axis='x', which='both', top=False)
    a.text(0.08, 16.47, 'wavefunction value 8.074210', fontsize=7.5, va='center', ha='left')

    # right: width by level
    lv = sorted(ISL)
    w = [ISL[L][1] - ISL[L][0] for L in lv]
    b.semilogy(lv, w, color='0.6', lw=0.9, zorder=2)
    for L, x in zip(lv, w):
        b.semilogy([L], [x], 'o', ms=5.5, color=COLOR[L], mec='k' if L >= 14 else COLOR[L], mew=0.8, zorder=3)
    b.annotate('multiplier cut\n(levels 14\u201316)', (14, w[lv.index(14)]), xytext=(10.2, w[lv.index(14)] * 0.12), fontsize=7.5,
               arrowprops=dict(arrowstyle='-', lw=0.6, shrinkA=1, shrinkB=4))
    b.set_xlabel('Level')
    b.set_ylabel(r'width of the $\langle \mathrm{tr}\, X^2\rangle$ island')
    b.set_xticks(lv)
    b.set_xlim(8.5, 16.5)
    b.set_ylim(1e-7, 0.2)
    b.tick_params(axis='x', which='minor', bottom=False, top=False)

    fig.subplots_adjust(left=0.13, right=0.985, bottom=0.17, top=0.83, wspace=0.34)
    fig.savefig(os.path.join(out, 'su2_x2_levels.pdf'))
    fig.savefig(os.path.join(out, 'su2_x2_levels.png'), dpi=200)
    for L in lv:
        lo, hi = ISL[L]
        print('%2d  x2 [%.12f, %.12f]  width %.4e  TrX2 [%.6f, %.6f]  wf inside %s' % (
            L, lo, hi, hi - lo, lo * F, hi * F, lo < WF < hi))
    print('wrote', out)


if __name__ == '__main__':
    main(sys.argv[1])
