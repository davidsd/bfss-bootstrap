# SU(2) BFSS islands up to level 16

Zechuan Zheng, November 2026 (computed with Claude Code agents). It holds:

- the tools around the engine: exact elimination, numerical presolve, the GPU support scans and the figures;
- the results: the islands of levels 4 to 16 and their figures.

The engine is `../engine`. Levels 4-15 ran with earlier builds of it, and level 16 with the tree of
`../engine/changes/su2_level16.patch`; `../engine/README.md` says what was checked with the present copy.

## Results

Model `models/bfss.model`: the repository's `bfss` model with the observables of the scans. Normalisation:
x2 = Tr(X^I X^I)/(18 N^2). The other observables are K = `kinetic_per_component`, x4, x6, x8, O6, O8 and O10, all
defined in the model file.

Island of x2 = <tr X^2> by level (`figs/su2_x2_levels.py`, `results/su2_x2_levels.pdf`):

| level | x2 min | x2 max | width | relations |
|---|---|---|---|---|
| 9  | 0.275480747191 | 0.333277439521 | 5.78e-2 | all |
| 10 | 0.281688261370 | 0.283260489270 | 1.57e-3 | all |
| 11 | 0.281709244388 | 0.283130319988 | 1.42e-3 | all |
| 12 | 0.282555481326 | 0.282603061663 | 4.76e-5 | all |
| 13 | 0.282562146001 | 0.282596688175 | 3.45e-5 | all |
| 14 | 0.282577839912 | 0.282581923216 | 4.08e-6 | multiplier cut |
| 15 | 0.282578749306 | 0.282581459225 | 2.71e-6 | multiplier cut |
| 16 | 0.282579339680 | 0.282580174018 | 8.34e-7 | multiplier cut (+ Gram row cut, five Gram blocks left out) |

Level 16 leaves out five Gram blocks that the engine may have built wrongly; see "Level 16: five Gram blocks left
out" below.

In the normalisation of arXiv:2611.14512 (ours x 72/2^(4/3)), level 16 gives <Tr X^2> in [8.074201, 8.074225]. The
wavefunction value of that paper's Table 2, 8.074210, lies inside the islands of levels 14, 15 and 16.

Without the cut, level 14 gives [0.282577871355, 0.282581921520], which reproduces the paper's island; the cut makes
it 0.8 % wider. Level 15 comes out the same with and without the cut, to 15 digits.

Two-dimensional islands of (x2, O) for the seven observables at levels 4-16: `results/su2_islands.tsv` (outer box of
each region) and the figures of the paper, `results/su2_K_x2.pdf`, `su2_islands_crosses.pdf` and `su2_growth_closing.pdf`.
BL, MSY and SZ in the second one mark the values from the wavefunctions of arXiv:2611.14512, arXiv:2611.09837 and
arXiv:2611.17325.

Each support line is stored in `results/scans/L<level>/scan_x2_<obs>.jsonl`, one JSON line a direction:
`a x + b y <= bound` over the
allowed set, the touching point (`x`, `y`), the solver and its precision. The figures draw the intersection of
these half-planes, an outer approximation of the region.

**Minimum of x4 at levels 8 and 9** (`results/x4_minima.tsv`, `scripts/lx4.sh`; all relations):

| level | x4 min | x2 at the minimum | K at the minimum |
|---|---|---|---|
| 8 | 0.0814898513157 | 0.2777412477 | 0.3742048732 |
| 9 | 0.0819827397429 | 0.2787987675 | 0.3751506292 |

Minimizing x4 -+ 1e-6 x2 and x4 -+ 1e-6 K moves the point by at most 1.5e-9, so the minimizer is unique to about 1e-9.
At both levels x4 has no upper bound.

**Sizes of the solved problems** at levels 14-16, with and without the cut: `results/sdp_sizes.tsv` (variables, rows of all
blocks, largest block, number of blocks; read from the solved SDPA files).

## The multiplier cut (levels 14-16)

Expand a moment in the large-field region with R the field size. A dynamical relation with multiplier O is then off
by a boundary term R^(g(O)-10) for generator Q and R^(g(O)-11) for generator H, where g = #X + #Pi/2. A relation is
valid only when that term vanishes, so we keep:

- Q multipliers with 2g < 20;
- H multipliers with 2g < 22.

The cut applies to every dynamical family, two-sided and one-sided (`MQM_VALLEY=999,20,22 MQM_VALLEY_ALL_SIDES=1`),
and the rows are selected again after it. Its effect by level:

- **Level 16:** without the cut the SDP is infeasible, because the relations tie the divergent X^10 moment to finite
  ones. The level-16 run that showed this still contained the suspect Gram blocks (next section), so it was tested again
  without them (2026-12-25): the level-14 Gram matrix, which has no such block, plus the dropped level-16 relations is
  infeasible (SDPB (GPU version), 256 bits). The 1,016 dropped relations give 17 independent conditions beyond the kept ones, none
  of them among moments with 2g < 20 alone. The one that breaks the SDP comes from the Q multipliers with 2g = 22, and
  again from those with 2g = 25; the H multipliers do not give it.
  At level 16 the Gram rows of operators with 4#X + 2#Pi >= 20 are also left out in Gram batches 25, 28, 54
  and 75 (`MQM_GRAM_SKIP_GROWTH2=20`). This is a further relaxation: it can only enlarge the island.
- **Levels 14 and 15:** the cut lowers the rank from 5,699 to 5,695.
- **Levels 9-13:** these use all relations.

## Level 16: five Gram blocks left out

The engine tree used at level 16 can build a Gram block wrongly when an irrep of the open content other than the block's
irrep has the same quadratic Casimir values. The SU(4) runs found this; `../engine/changes/SU2_CHANGES.md`
("Known issue") describes it. Levels 4-15 have no such case: the builds used there stop on one, and never did. At level 16 the cases are in blocks of the SO(9) irreps (0 2 0 2) and
(1 2 1 0), so the level-16 results come from the problem without those blocks:

- **Which blocks.** The presolve had already removed every (1 2 1 0) block and the block (0 2 0 2)(10). The other
  five (0 2 0 2) blocks, (0) to (8), are blocks 121-125 of the presolved problem, and `presolve/dropblk.sh` removes
  them. Fewer semidefinite conditions give a relaxation. The presolve's reductions (common kernels within a block,
  recession and lineality directions) stay valid for it.
- **The x2 island.** The x2 edges of the relaxation agree with those of the full problem to 30 digits (256 bits,
  eps 1e-30). The island in the table is therefore the island of a valid relaxation, whatever the five blocks
  contain.
- **The two-dimensional islands.** Every level-16 direction was solved again on the relaxation, each with its stored
  settings (`presolve/svreplay.sh`), and compared line by line (`presolve/cmpscan.py`):
  - the outer boxes agree to 15 digits;
  - the other lines agree to within the noise of the 64-bit solves, at most 1.6e-3 of the width.
- **Why they agree.** `presolve/dropchk.py` evaluates the five removed blocks at each touching point of the
  relaxation. They are positive definite at every one (smallest eigenvalue at least 7e-5 of the largest), so each
  touching point is also feasible for the full problem. The relaxed and the full support lines are therefore the
  same lines.

`results/scans/L16` holds the lines solved on the relaxation.

## Pipeline

1. **Engine** (`../engine`, binary `gram_bench`): prepare, rows (with the cut), elimination, Gram (in batches at L15
   and above), and the export of the SDP. The job scripts that ran it are in `scripts/` (cluster A, cluster B).
2. **Exact elimination:** the engine's own, with the farm and Dixon options of the SU(2) tree. An alternative
   outside the engine is `elim/su2elim.py`, with SparseRREF (see `elim/README.md`).
3. **x2 edges:** `presolve/gram2sdpa.py`, then `numpresolve.py` (the engine's presolve decided with gap tests in
   1,100-bit arithmetic, see `presolve/README.md`), then `rescale_sdpa.py` (80 digits). The two edges are then
   solved with a GPU version of SDPB that is not part of this folder, at 256 bits. The L14/L15 chain is
   `scripts/cut_pre.sb`.
4. **Two-dimensional scans:**
   - `presolve/objrows.py` writes each observable's objective in the presolved variables. Presolving with a generic
     combination of all eight observables (`cut/comb_obs8.txt`) gives the same reductions as presolving with x2
     alone, so one presolved problem serves all observables; this was checked at L14, L15 and L16.
   - `presolve/svdir.py` solves one direction, and `svnext.py` picks the next one where the outline can still be
     furthest from the region.
   - The drivers on workstation B are `svadapt3.sh` and `svchain3.sh`, run with 32 directions an observable.
   - Directions along the axes are solved at 128 bits with eps 1e-20. The others use 64 bits with eps 1e-12 at L14
     and L16; checked against eps 1e-20, those bounds agree to within 3e-4 of the width. At L15, eps 1e-12 left
     bounds about 4 % of the width too loose, so every L15 direction uses 128 bits with eps 1e-20.
   - Levels 4-13 come from the engine's own scan (`scripts/scan_sym.sb`, `MQM_SCAN`).
   - The level-16 lines were then solved again without five Gram blocks (`presolve/svreplay.sh`; see above).
5. **Figures:** `python3 figs/su2_figs.py results/scans OUT` draws these regions, and `python3 figs/su2_x2_levels.py OUT` the
   x2 island by level (matplotlib). The figures of the paper show the same data in another layout.

## Files

| folder | what |
|---|---|
| `models/` | `bfss.model` with the observables of the scans |
| `elim/` | `su2elim.py`: exact elimination with SparseRREF, in the engine's payload format |
| `cut/` | `selcut.py` and the L16 selections with the cut (`selection_b_q20h22.txt`: option (b), the re-selection used) |
| `presolve/` | numerical presolve, SDPA export and rescaling, the support-scan drivers, the level-16 relaxation and its checks (`dropblk.sh`, `svreplay.sh`, `cmpscan.py`, `dropchk.py`) |
| `figs/` | figure scripts |
| `results/` | the figures, `su2_islands.tsv`, and every scan line (`scans/`) |
| `scripts/` | the main Slurm scripts, with placeholders for accounts and paths |

Not included:
- the working log;
- the candidate dumps of the rows stage (8 MB each; `MQM_ROWS_DUMP_CANDIDATES` writes them again);
- the Gram and elimination payloads (GB);
- SDPB (GPU version).
