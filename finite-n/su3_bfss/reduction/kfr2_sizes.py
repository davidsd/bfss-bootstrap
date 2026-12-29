#!/usr/bin/env python3
"""kfr2_sizes.py STATE.pkl (2026-11-29): the reduced SDP's size from a kfr2 state (format 2), to size the
export and the scans: blocks, rows, records, distinct block entries (lo, hi), and the SDPA entries of the export
= distinct entries x (free variables + 1) (each entry is dense in the variables after the affine map)."""
import pickle
import sys

import numpy as np

st = pickle.load(open(sys.argv[1], "rb"))
blocks = st["blocks"]
nfree = len(st["free_keys"])
tot_n = tot_rec = tot_pairs = tot_tri = 0
sizes = []
bigv = 0
for (b, n, label, lo, hi, key, num, den, big) in blocks:
    pairs = len(np.unique(lo.astype(np.int64) * n + hi))
    tot_n += n; tot_rec += len(lo); tot_pairs += pairs; tot_tri += n * (n + 1) // 2
    sizes.append(n); bigv += len(big)
sizes = np.array(sorted(sizes, reverse=True))
print(f"tag {st.get('tag')}; stats {st['stats']}; cuts {len(st['cuts'])}; free keys {nfree}")
print(f"blocks {len(blocks)}, rows {tot_n}, largest {sizes[:12].tolist()}, sum n^2 {int((sizes.astype(np.int64) ** 2).sum())}, sum n^3 {int((sizes.astype(np.int64) ** 3).sum())}")
print(f"records {tot_rec}, big values {bigv}, distinct block entries {tot_pairs} of {tot_tri} (upper triangles)")
print(f"SDPA entries of the export ~ {tot_pairs} x {nfree + 1} = {tot_pairs * (nfree + 1):.3e}; at L11 9.27e6 entries took 2.97 GB of GPU (0.32 GB a million)")
