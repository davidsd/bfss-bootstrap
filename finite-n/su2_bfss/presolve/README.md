# Numerical presolve for rounded-map SDPs (2026-11-28)

`numpresolve.py` repeats the reductions of the engine's exact presolve (`steps/solve/solve_step.cpp`) on an SDPA
sparse export (`gram_sym.sb` mode `frexport`: `solve_fr/problem_exact.dat-s`, the objective one variable), deciding
them numerically, so they also work when the solved map was rounded and nothing is exactly singular:

1. common kernels of a block (random point of the pencil, then every matrix on its null vectors): the block is cut
   to a principal submatrix, no arithmetic on the data;
2. lineality (float64 Gram matrix; when nearly singular, the rank of the variables at sampled entries);
3. a variable whose matrices are all semidefinite of one sign: blocks restricted to its kernel (basis `[X; I]`);
4. a direction of several variables, as the engine's probe: the subspace `c . d = 0` cut by the conditions (a row
   whose diagonal vanishes on the subspace vanishes), then the probe SDP (SDPA-DD, float64 images), its solution taken
   in the subspace's coordinates; if that is not semidefinite, the face step (rows whose diagonal vanishes AT the
   solution, float64 with `--face-tol`), the solution projected into the face, and the SDP again inside the face.
   Last resort (in place of the engine's rationalised kernel conditions): the solution refined by Gauss-Newton
   onto the rank pattern it shows (`--rank-tol`, float64), then tested like any direction. If a probe finds a
   direction (value 1) that is never accepted, the status says a direction is LEFT and the exit code is 4.

Every acceptance is a gap test in 1,100-bit arithmetic: zero below `--zero` (1e-190), nonzero above `--nonzero`
(1e-120), relative to the row scales as read; anything in between stops the run (exit 3) naming the block.
The margins of every kind of decision are printed at the end and stored in `presolve.json`.

Files: `numpresolve.py` (the tool), `presolve_sym.sb` (cluster B job), `sdpadd_sym.sb` (SDPA-DD check on CPUs; it
makes a 17-digit copy, SDPA-DD's reader refuses 250-digit numbers below about 1e-59), `selftest_gen.py` (planted
problem: `SELFTEST=1 sbatch ... presolve_sym.sb DIR OUT`).

Output `OUT/{min,max}/problem_exact.dat-s` + `objective_constant.txt` (directories for `../scripts/svsolve.sh`),
`OUT/presolve.log`, `presolve.json`, `vars.map`, `blocks.map`, `probe_N/` (the probe SDPs).

## Running it at L16

```
# after gram_sym.sb frexport has written runs/L16/solve_fr/problem_exact.dat-s (+ objective_constant.txt):
cd ~/su2bfss/presolve; R=/path/to/scratch/BFSS/su2/runs
sbatch -J su2-psL16 -p amdq --exclusive --mem=240G -t 08:00:00 presolve_sym.sb $R/L16/solve_fr $R/presolve/L16
# log: /path/to/scratch/BFSS/su2/logs/su2-psL16_<job>.out and $R/presolve/L16/presolve.log
# then the two edges with SDPB (GPU version) (256 bits, eps 1e-30 as at L15): ../scripts/svpair.sh $R/presolve/L16 256 1e-30
# x2 min = c0 + objValDual of min/, x2 max = c0 - objValDual of max/ (objective_constant.txt in each)
```

Measured (8 CPUs of a shared node): L12 18 s; L14 with the rounded map 6 min 16 s, 4.8 GB; L15 10 min 10 s, 8.1 GB
(0.6 GB per million entries). The read is one process (about 230,000 entries a second); a kernel pass costs about
70 s for a block of 440 rows; SDPA-DD took 137 to 227 s for the L14 probe (5,187 rows, 16 coordinates, 8 threads).
Expect 1 to 3 hours and 60 to 90 GB at L16 on a 64-core node, most of it in the two or three probe SDPs.

Exit codes: 0 complete; 3 a margin was not wide (the message names the decision, the block and the value: move a cut
only if the value is plainly on one side, e.g. `--nonzero 1e-140`); 4 complete but a direction of several variables
is left (the files are written; expect the solver to drift, and read the `probe:` lines).

## Level 16 without five Gram blocks (2026-12-02)

The engine may have built five level-16 Gram blocks wrongly (`../../engine/changes/SU2_CHANGES.md`, "Known issue"). These four
tools solve the problem without them and check the result against the full problem:

| tool | what it does |
|---|---|
| `dropblk.sh IN OUT FIRST LAST` | writes the SDPA problem without blocks FIRST..LAST (a relaxation); at L16, blocks 121-125 of `L16cut_bb/min/problem_exact.dat-s` |
| `svreplay.sh BASE OBJROWS OBS OLD OUT [REUSE]` | solves the directions of an existing scan OLD again on BASE, each with its stored bits, eps, sx and sy, so the lines compare one to one (workstation B, RTX 5080; about 2.5 h for 32 directions) |
| `cmpscan.py OLD_DIR NEW_DIR [OBS...]` | compares two scans line by line, with bound differences in island widths, and prints the boxes |
| `dropchk.py BLOCKS CHECK CALIB XVEC...` | evaluates the removed blocks (entries from the full problem) at each solved point and prints λ_min/|λ|_max. The sign convention is fixed by the kept blocks CALIB being PSD. If CHECK is positive definite at a touching point, that point is feasible for the full problem and the two support lines coincide |

The x2 edges of the relaxation were solved on workstation B with `../scripts/svpair.sh DIR 256 1e-30`, which runs `svsolve.sh`
on `DIR/min` and `DIR/max`.
