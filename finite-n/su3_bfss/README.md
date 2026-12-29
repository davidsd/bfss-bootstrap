# SU(3) BFSS islands up to level 12

Zechuan Zheng, November 2026 (computed with Claude Code agents). It holds:

- the tools after the engine: the exact reduction and export, the SDP solver changes, the support scans, the
  independent checks and the figure;
- the results: the (x2, K) islands of levels 10, 11 and 12, every support line, the checks and the figure.

The engine is `../engine`. The runs here used its SU(3) predecessor (`../engine/changes/SU3_CHANGES.md`);
`../engine/README.md` says what was checked with the present copy.

## Results

Model `../engine/models/bfss.model` at N = 3, the vacuum. Observables: x2 = Tr(X^I X^I)/(18 N^2) (`x2`) and
K = -Tr(Pi^I Pi^I)/(9 N^2) (`kinetic_per_component`). Keys are the C-even invariants (the ground state is a C
eigenstate), built at N = 3, so every 3 x 3 trace relation is included.

Each island is the intersection of the support half-planes a x2 + b K <= h(a, b) over the solved directions, an
outer approximation of the allowed region (`results/island_L<level>.csv`: the outer polygon and the touching points).

| level | x2 min | x2 max | K min | K max | directions | solver |
|---|---|---|---|---|---|---|
| 10 | 0.284362183 | 1.212994007 | 0.496589380 | 1.022731839 | 144 | the engine's scan, SDPA-DD |
| 11 | 0.289000942623 | 0.644298386923 | 0.507676979807 | 0.739251470276 | 144 | SDPB (GPU version), 384 bits |
| 12 | 0.296444140742 | 0.359473943537 | 0.516469015155 | 0.563363598147 | 36 of 288 | SDPA-DD (`solver/`) |

- **Levels 8 and 9:** x2 >= 0.271463711777 and x2 >= 0.273298773487 (the engine, SDPA-DD); x2 is unbounded above. The
  region first closes to an island at level 10.
- **Level 10:** the engine's exact export, solved by SDPB (GPU version) at 384 bits in the four axis directions, gives the same
  extents to within 6e-8: x2 in [0.284362205082, 1.212994007410], K in [0.496589406005, 1.022731784772]. The other 140
  directions were not repeated at that precision.
- **Level 11:** 2.046e-2 in area from all 144 directions (`results/island_L11_144dir.csv`). Every direction ended pdOPT
  with a relative gap below 1e-15. The figure's outline (`results/island_L11.csv`) uses the 72 even directions: 2.064e-2
  in area, at most 1.4e-3 outside the 144-direction outline, with the same four extents.
- **Level 12:** 3.448e-4 in area, 1.7 % of level 11's: a sliver 0.078 long and about 0.006 wide, along a line at
  about 36.5 degrees.
  - It is an outer bound of the full level-12 region, and could be slightly larger than it. Multiplier spaces
    were accepted up to 1 % short of their rank (`MQM_ROWS_ACCEPT_PARTIAL=0.01`; the spaces logged as partial were 1-5
    short), so a few relations may be missing.
  - The facial reduction is decided for every grade 2g >= 1. The general probe (2g >= 0, 1,564 variables) was too large
    to solve.
  - The outline was refined adaptively (`scan/next_dirs.py`) until it is uncertain by at most 1.2e-4. The touching
    points' polygon has 0.982 times the outer area.
  - The table gives the bound side of each direction (the dual value). The feasible points the solver returned lie
    within the gaps given per direction in `results/scans/L12_final.jsonl`: at most 7e-5, and 5e-7 at the upper tip.
  - At the lower tip the two directions x2 min (`k = 144`) and 225 degrees (`k = 180`) were continued in an aligned
    basis (below). There the gap is 9.4e-13 and 2.2e-10: **x2 min = 0.29644414074**.

The older engine certified the level-10 and level-11 x2 intervals [0.284362184400, 1.212994033720] and
[0.289000894785, 0.644298400233]. The exact values above (for level 10, those of the exact export) lie inside them.

**Minimum of x4** = Tr(X^I X^I X^J X^J)/(324 N^3), with x2 and K at the minimizer (`results/x4_minima.tsv`,
`results/x4/`; scripts in `x4/`):

| level | min x4 | x2 | K |
|---|---|---|---|
| 9 | 0.0865507052 | 0.2844503283 | 0.5097605289 |
| 10 | 0.0898102871 | 0.2899300041 | 0.5124447907 |
| 11 | 0.0906245365 | 0.2912616843 | 0.5134162277 |
| 12 | 0.0942401025 | 0.2966521658 | 0.5168275641 |

Primal and dual agree to 2e-12 at every level. At levels 9-11, tilting the objective by +-1e-6 x2 or +-1e-6 K moves the
minimizer by at most 4e-9, so it is a single point at that accuracy; level 12 was not tilted. The level-12 solution was
continued in the aligned basis and passes the __float128 check on the original data (`results/x4/L12_x4.verify`).

All values in this folder from the present engine are numerical (primal and dual of a floating-point solver), not
exact rational certificates.

Figure: `results/su3_region_K_L12_zoom.pdf` is the figure of the paper, in the normalization of the paper (`../README.md`).
Levels 4-10 there are the original SU(3) figure's curves (old engine), recovered from its vector paths
(`figs/extract_su3_fig.py`); levels 11 and 12 are drawn from `results/island_L11.csv` and `island_L12.csv`.

## Checks

Every level-12 solution was dumped in full double-double and checked by `check/ddverify4.c`, which uses __float128
and shares no code with the solver (`results/checks/L12/`). From x alone it rebuilds X(x) = sum_j F_j x_j - F_0 and
tests it for positive definiteness block by block. It computes the dual residuals F_j . Y - c_j and tests Y, and it
splits the gap as c.x - F0.Y = X.Y - R.Y - r.x.

- Y is positive definite in all 36 directions.
- X(x) is positive definite in 29. The other 7 ran with an early tolerance setting that froze the matrix residual
  (see `solver/README.md`); they need a shift of at most 1.3e-18.
- The two directions continued in the aligned basis were rotated back and checked against the original data. Both
  have X(x) and Y positive definite, with dual residuals of 1.9e-11 (x2 min) and 6.2e-11.

## Pipeline

1. **Engine** (`../engine`, binary `gram_bench`): keys, rows, Gram and prepare. The output is the SDP in key
   coordinates; at level 12 that is 37,516 variables, 35,659 equalities, 693 blocks and a payload of 86 GB.
   - Level 12 needed the stages spread over several jobs and machines:
     - key sectors filled by claim files;
     - the rows' exact rounds in shards;
     - heavy Gram sectors as separate jobs or probe slices;
     - three primes for the exact Gram.
   - The main job scripts are in `scripts/`, with placeholders for accounts and paths.
2. **Reduction and export** (`reduction/`):
   - `kaffine.py` solves the equalities: the affine map at 256 bits. At level 12 its serial LU was too slow, so the
     threaded `hpnull2.c` solved the same system in a separate job and `aff2npz.py` wrote the map from its solution
     (residual 2e-77).
   - `kfr2.py` does the facial reduction, with exact acceptance through the C helpers `kimg.c`, `khp.c` and
     `kflint.c`. At level 12 it found 811 kernel rows, 35 lineality cuts and 5 recession directions (2g >= 24, 20,
     18, 16, 14), leaving 1,822 free variables, 579 blocks and 23,380 rows.
   - `kexport_hp2.py` and `hpmap3.c` write the scan SDP with X = sum_j F_j z_j - F_0 in orthonormal coordinates z (`hpmap4.c`
     writes the same bytes with all threads inside a block, for larger problems). It
     comes as exact text (77 GB) and as the solver's binary cache (83 GB, double-double, all blocks dense).
     `kstate_small.py` and `kobj_from_hpin.py` write the objectives without loading the 86 GB state.
   - The reported level-10 and level-11 islands use the engine's own presolve and export (`MQM_SCAN_EXPORT=1`), not these
     tools. `kfr.py`, the predecessor of `kfr2.py`, reproduces that presolve's reductions there, and its export gives the
     four extents to 1e-15. The level-10 and level-11 x4 minima use `kfr.py`'s export.
3. **Solve** (`solver/`): SDPA-DD 7.1.3 (the OpenMP fork sdpa-dd-omp) with threaded double-double kernels for dense
   constraints. Level 12 runs at 62 s an iteration on one 128-core node.
4. **Support scan** (`scan/`):
   - `ddl12e_exp.sb` solves one direction. Every direction starts from one central iterate of the first run
     (`SDPA_INIT_SOL`; `snap_point.gdb.py` copies an iterate out of a running solve), which takes 17-35 iterations
     against 100 cold.
   - `next_dirs.py` picks the next directions where the outline can still be furthest from the region, and
     `island_polygon.py` draws the outline.
   - Level 11 (144 directions) and the four exact level-10 directions were solved by `svscan.py` with a GPU version of SDPB, a
     solver that is not part of this folder. The level-10 outline is the engine's own scan (`MQM_SCAN`) with SDPA-DD.
5. **Aligned basis** (`rotate/`): at the lower tip the runs ended when the Schur complement's Cholesky factorization
   failed (mu ~ 1e-9). `ddrotate.c` rotates every block into the eigenbasis of the Nesterov-Todd scaling matrix at that
   point, an orthogonal change of basis applied in __float128. The equilibrated condition numbers of X and Y go from
   4e14 to 1.3, and the run continues (`rotpolish_exp.sb`). The same restart in the original basis fails at once.
   `rot_l11_exp.sb` is the level-11 test of the method: it gives the same optimum with a gap three orders of
   magnitude smaller.
6. **Figure** (`figs/`): `su3_region_K.wl` (Mathematica), rendered by `fig_pi.sh`, draws the same curves in the normalization
   of this folder.

## Files

| folder | what |
|---|---|
| `reduction/` | the affine map, the facial reduction `kfr2.py` and its C helpers, the export |
| `solver/` | the SDPA-DD changes: new kernels and `changes_vs_sdpa-dd-omp.diff` |
| `scan/` | the per-direction job, warm starts, adaptive directions, the outline |
| `check/` | `ddverify4.c`, the __float128 check of a solution |
| `rotate/` | `ddrotate.c`, the aligned basis, and its jobs |
| `figs/` | figure script, the recovered levels 4-10 |
| `results/` | `su3_islands.tsv`, outlines, every scan line (`scans/`), the checks, the figures |
| `x4/` | the x4 objective on an existing export (`kobj_extra.py`), the solves and their jobs |
| `scripts/` | the main Slurm scripts of the engine stages |

`results/scans/L12_ddscan_all.jsonl` has the 36 directions as first solved. `L12_rotated.jsonl` has the two directions
continued in the aligned basis, and `L12_final.jsonl` is the first file with those two replaced: the outline is drawn
from it. One JSON line per direction gives:
- the direction (a, b) on a grid of N;
- the solver's phase and relative gap;
- h, the bound side, and h_primal;
- the touching point (x, y);
- the feasibility errors and the start used.

Not included:
- the working log;
- the Gram and prepare payloads (~90 GB);
- the exact export (77 GB) and the binary cache (83 GB);
- the solution dumps (91 MB each);
- SDPB (GPU version);
- the sdpa-dd-omp fork itself.

Level 13 was not done. Its Gram plan stops in the engine's unit selection; see `../engine/changes/SU3_CHANGES.md`.
