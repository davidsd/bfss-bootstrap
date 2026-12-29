# SU(4) BFSS peninsulas up to level 11

Zechuan Zheng, December 2026 (computed with Claude Code agents). It shares tools with
`../su3_bfss` and `../su2_bfss` (named below). It holds:

- the SU(4)-specific tools after the engine: the choice of free keys, the facial reduction's SU(4) variant, the
  support scans and the figure;
- the results: the lower bound on x2 at levels 5-11 with the point where it is reached, the (x2, K) regions of levels
  4-11, every support line, the checks, the figure, and the measured size of level 12.

The engine is `../engine`. The reported numbers come from its build n26 or later builds with the same Gram files
(`../engine/changes/SU4_CHANGES.md`). The level-8 lower bound is
x2 >= 0.254296946182 (`results/su4_x2min.tsv`).

## Results

Model `../engine/models/bfss.model` at N = 4, the vacuum. Observables: x2 = Tr(X^I X^I)/(18 N^2) (`x2`) and
K = -Tr(Pi^I Pi^I)/(9 N^2) (`kinetic_per_component`). In terms of the matrices X with [X_ij, P_kl] = i d_il d_jk
(traceless part), x2 = <Tr X^I X^I>/(9 N^2) and K = <Tr P^I P^I>/(18 N^2); at N = 2 these are the paper's
<X_a X_a>/36 and <P_a P_a>/72. The keys and settings are those of `../su3_bfss` with N = 4.

**No island through level 11: x2 is unbounded above at every level.** The lower bound on x2 and the point where it
is reached (`results/su4_x2min.tsv`):

| level | x2 min | K at x2 min | tip | solve |
|---|---|---|---|---|
| 5 | 0.193472299740 | 0.567850185260 | corner | engine, SDPA-DD, epsilonStar 1e-20 |
| 6 | 0.221543695926 | 0.607650798740 | corner | engine, epsilonStar 1e-20 |
| 7 | 0.247570429920 | 0.577331884311 | corner | engine, epsilonStar 1e-20 |
| 8 | 0.254296946182 | 0.58285433 | rounded | engine, epsilonStar 1e-20 |
| 9 | 0.258507330258 | 0.58168597 | rounded | engine, epsilonStar 1e-20 |
| 10 | 0.264662551039 | 0.586905776 | rounded | reduction + sdpa-dd, gap 1.5e-18 |
| 11 | 0.272204283536 | 0.590420671 | rounded | reduction + sdpa-dd, gap 6.2e-17 |

- **Levels 5-9:** each tip was solved in three directions: x2 min, and 180 +- 0.001 degrees
  (`results/scans/L<level>_tip.jsonl`). Primal and dual agree to about 16 digits.
  - At levels 5-7 all three directions touch the same point: a corner, and K is exact to the digits shown.
  - At levels 8 and 9 the two side directions bracket K: [0.582854266, 0.582854396] and [0.581685280, 0.581686657].
  - At level 5, x2 min = (45 sqrt(15)/2048)^(2/3) and K = sqrt(5 x2/3) = 225/(2048 x2), to 12 digits.
- **Levels 10 and 11** (`results/L10/`, `results/L11/`): the x2-min solutions pass the independent check
  (`x2min.verify`): X(x) and Y positive definite, dual residuals 2.1e-26 and 6.2e-23. x2 max: no bound. The solver
  ends pdINF with a primal feasible point at x2 = 2.1e6 (level 10) and 3.2e12 (level 11), X(x) positive definite there
  (`x2max.verify`).
- **Level 4:** the region is x2 K >= (N^2 - 1)^2/(8 N^4) = 225/2048, the uncertainty bound of the 9 (N^2 - 1)
  components, and open towards x2 -> 0.

Figure: `results/su4_region_K_L11.pdf` is the figure of the paper, in the normalization of the paper (`../README.md`): the
regions of levels 4-11 with the level-4 region shaded. Each outline is the intersection of the
support half-planes a x2 + b K <= h(a, b) over the bounded
directions, clipped to the window [0, 1.4] x [0, 1.2] (`results/su4_levels.csv`). The window's edges are not drawn:
every level is open towards large x2.

## Correctness of the Gram

Engine builds n2-n22 gave wrong Gram entries in the blocks where two SU(4) irreps share the quadratic Casimir
values, e.g. (1 2 1) and (4 0 0). n26 fixes this with the cubic Casimir, and every number in this folder comes from
n26 or from a later build with the same Gram files. `../engine/changes/SU4_CHANGES.md` (section 3) has the details and the
checks. The wrong values (level 8 0.254351866, level 9 0.258509827, level 10 0.264673127, level 11 "infeasible")
must not be quoted.

## Pipeline

1. **Engine** (`../engine`, binary `gram_bench`): keys, rows, Gram and prepare; the main job scripts are in `scripts/`,
   with placeholders for accounts and paths.
   - Levels 4-9 are solved by the engine itself (`scripts/su4run.sh`: the su3 recipe with N = 4, graded recession
     probes with 80 primes), the support scans by its `MQM_SCAN` (`scan/su4figscan1.sh`), and the tips at the
     engine's full precision (`scan/su4figtip1.sh`).
   - The level-11 Gram: 271 M coefficients over 3 primes, `gram.bin` 6.0 GB (`scripts/su4gram23.sb`, 2,737 s on 64
     threads with n26; `su4gramco.sb` / `su4gramco_mn.sb` run cooperating processes on one or two nodes).
2. **Reduction and export** (levels 10 and 11; the engine's own solve cannot do level 10). `scripts/su4chain24.sb`
   chains the stages in links of under an hour that resume.
   - The affine map: `kaffine.py` with `hpnull2` (`../su3_bfss/reduction`). The free keys are chosen of maximal
     volume (`reduction/maxvol2.py`, applied through `reduction/nullmodp_perm.py`). With the default free keys the
     map has entries up to 3e20 and the solver's first Schur matrix is not positive definite.
   - The facial reduction runs in two stages. Stage 1 is `kfr2.py` (`../su3_bfss/reduction`; driver
     `scripts/su4kfr_step3.sh`). Stage 2 is `reduction/kfr2w3.py`, which is `kfr2.py` plus `--zero-diag 1e-5` and
     `--any-phase`; acceptance stays exact (driver `scripts/su4kfrz3_step.sh`).
     - Level 10: 125 kernel rows, 710 lineality cuts and 8 recession directions, leaving 281 free variables, 219 blocks
       and 1,094 rows.
     - Level 11: 278 kernel rows, 587 lineality cuts and 8 recession directions, leaving 404 free variables, 386
       blocks and 4,378 rows.
   - `reduction/kfr2w5.py` with `reduction/khp5.c` (drivers `su4kfr_step5.sh`, `su4kfrz6_step.sh`, `su4chain25.sb`)
     is 2.6-3x faster. It gives the solver input byte for byte identical to production's at both levels.
   - The export: `kexport_hp2.py` and `hpmap3.c` (`../su3_bfss/reduction`). `kfr2*.py` import
     `../su2_bfss/elim/su2elim.py`.
3. **Solve and check:** sdpa-dd with the threaded double-double kernels (`../su3_bfss/solver`, binary k9), with
   `SDPA_EPSDASH_MAT=1e-30` and `SDPA_EPSDASH_VEC=1e-8` (`scripts/su4dd_dir.sh`). Every x2 solution is checked by
   `../su3_bfss/check/ddverify4.c` (__float128).
4. **Support scans of levels 10 and 11** (`scan/`): directions on a grid of 4,096. `pick_dirs.py` seeds them from
   level 9's scan and then refines where the outline can still move. Each direction is solved cold from the exported
   SDP by `su4dd_dir_c.sh` (workstation A, `su4figdd_c.sb`) or `su4dd_dir_t2.sh` (cluster C, `su4figdd_t3.sb`).
   - 69 directions at level 10 and 71 at level 11; all bounded, relative gaps at most 3.9e-9
     (`results/scans/L10_dd.jsonl`, `L11_dd.jsonl`).
   - Parameters `scan/l12scan2.param` (lambdaStar 1e4). On level 11's lower edge, between 253 and 266 degrees, the
     iterates diverge with it (noINFO), so 13 directions ran with `scan/param_lam1e2.param` (lambdaStar 1e2). The
     `param` field of each line says which.
5. **Outline and figure:** `scan/penin_outline.py` (half-plane intersection, the open runs and the touching points),
   `figs/su4_region_K.wl` (Mathematica, the su3 figure's template), rendered by `figs/fig_refresh.sh`, which draws the same
   curves in the normalization of this folder.

## Level 12: measured, not solved

- **Keys stage: done.** 48 sectors, 167,054 keys (`results/L12/key_sectors.txt`). The largest sectors are
  Pi:1,X:4,psi:4 (34,867), X:6,psi:4 (31,955), Pi:1,X:7,psi:2 (24,757), Pi:2,X:5,psi:2 (20,032), X:3,psi:6 (11,277)
  and X:9,psi:2 (10,315).
  - The large sectors took 10-40 h each, at 60-130 GB plus transients, up to 405 GiB for X:6,psi:4 on 64 threads.
  - Scripts: `scripts/su4keys12.sb` (several sectors per job; task lists in `scripts/tasks/`). From n51 on, single
    sectors resume from checkpoints (`su4keys1d.sb`, `su4keys2a.sb` on cluster A, `su4keys_can3.sh` on workstation A).
  - The whole keys payload takes 86 GiB in memory (`scripts/su4kcheck1.sb`).
- **Rows stage: listed only** (`results/L12/rows_spaces.txt`, `rows_listing.out`; `scripts/su4rowslist2.sb`, n53).
  185 multiplier spaces, 161 of them to certify, with 421,771 multipliers.
  - The largest is Q on #open0:1,Pi:1,X:5,psi:3 with 92,687. The same space at SU(3) level 12 had 21,785 and took
    16,822 s on 64 threads.
  - Scaling as n^2 to n^3, the certification alone would cost roughly 12,000-37,000 core-hours.
  - Level 12 does not run in reasonable time with the present certification of multiplier spaces.

## Files

| folder | what |
|---|---|
| `reduction/` | maximal-volume free keys, the facial reduction's SU(4) variant and its faster equivalent |
| `check/` | `certsdp.py`, `certblocks.py`: the smallest-trace infeasibility certificate that located the Gram bug |
| `scan/` | per-direction solves, the direction picking, the outline, the engine scans of levels 4-9, the parameters |
| `figs/` | the figure script and its driver |
| `scripts/` | the main Slurm scripts of the engine stages and the reduction; L12 key task lists |
| `results/` | `su4_x2min.tsv`, `su4_levels.csv`, the figure, every scan line (`scans/`), the level-10/11 solve records and reduction logs (`L10/`, `L11/`), the level-12 listings (`L12/`) |

`results/scans/L<level>_scan.jsonl` (levels 4-9) are the engine's scan caches: one JSON line per direction with
the angle (k of `angles`), the direction (a, b), the phase, the bound h, the primal and dual values and the touching
point (x, y). `L10_dd.jsonl` and `L11_dd.jsonl` have one line per sdpa-dd direction: (N, k), (a, b), phase, relative
gap, feasibility errors, h and h_primal, the touching point and the parameter file. A bounded direction in these
files is sdpa-dd's dFEAS with exit 3 and all three errors below 1e-6. That is how sdpa-dd k9 reports a converged
optimum here (the gaps are at most 3.9e-9).

Not included:
- the working log;
- the Gram and prepare payloads (level 11: `gram.bin` 6.0 GB);
- the exported SDPs;
- the level-12 key entries (~29 GB);
- the solution dumps;
- sdpa-dd itself (see `../su3_bfss/solver`).
