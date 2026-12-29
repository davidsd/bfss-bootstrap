# SDPA-DD with threaded dense kernels (the L12 solver)

The L12 scan SDP (m = 1,822 variables, 517 SDP blocks up to 262 and 62 LP entries; every constraint matrix dense,
2.57e9 entries, 83 GB in double-double) was solved by a modified SDPA-DD. The base is the OpenMP fork
[sdpa-dd-omp](https://github.com/Canonical111/sdpa-dd-omp) v7.1.3-omp.4 of SDPA-DD 7.1.3 (GPL v2). This folder holds
the changes only, at commit `475055a` (2026-12-02) of a local branch of that fork:

- `sdpa_ddkern.{h,cpp}` (new): QD's double-double product and sum, four at a time with AVX2 + FMA (the FMA only as the
  exact error of a product). The kernels are a gemm that gives Rgemm's result bit for bit and the Schur complement of
  a block of dense constraints: G_i = X A_i Z^-1 per constraint, then every pair A_j . G_i in tiles swept over the
  upper triangle, with one fixed summation order per pair, so the result does not depend on the thread count
  (tested at 1, 2, 4, 8 and 16 threads). Also a vector Cholesky factorization that gives Rpotrf's result bit for bit.
  Unit tests: `su3_potrf_test.cpp`, `su3_dotk_test.cpp`; `ddk_test.cpp` (written for the first version) against QD's
  scalar operators.
- `sdpa_blockpar.h` (new): block-diagonal operations parallel over blocks when no block dominates.
- `changes_vs_sdpa-dd-omp.diff`: the changes to the fork's files:
  - the dense Schur complement routed through the kernels (the fork's `sdpa_newton.cpp`, which `#include`s `sdpa_ddkern.cpp`
    at its end, so the fork's Makefile builds it unchanged);
  - the loops over constraints in threads;
  - `SDPA_DATA_CACHE=FILE`: C and A as a binary file, read in threads, so one cache serves every direction of a scan
    and the text input needs only its head;
  - `SDPA_SOL_DUMP=FILE`: the final point in full double-double, for the independent check `../check/ddverify4.c`;
  - `SDPA_INIT_SOL=FILE`: start from such a dump (warm starts); `SDPA_CKPT=PREFIX` with `SDPA_CKPT_MU=...`: dumps on
    the way;
  - `SDPA_EPSDASH_MAT` / `SDPA_EPSDASH_VEC`: separate thresholds for the matrix and vector residuals (see below);
  - `SDPA_PRINT_TIME=1`: a per-phase timing table.

Build: copy the files into the fork's source tree (replacing its versions) and run its usual `configure` and `make`
(gcc, `-fopenmp`; the kernels select AVX2 + FMA by function attributes and are skipped on CPUs without them;
`SDPA_DDK=0` keeps the fork's own routines).

Speed on one 128-core node of cluster A (2 x EPYC 7742): the L12 scan SDP runs at 62 s an iteration and 83 GB. On a
synthetic problem of the same size, the fork's own routines took 793 s an iteration at the same memory.

## Versions

The level-12 runs, x4 included, used the first version of these files (2026-12-01, binary `k9`), always with 64 or more
threads. That version gives one result at one thread and another at two or more: at one thread the small dense blocks
were added to the Schur complement in another order. On a level-11 problem stopped after 4 iterations the objectives were
-114.116022 at 1 thread and -114.116195 at 2, 4, 8 and 16. Commit `35af858` fixes this. A converged solve is affected
only at the level of its rounding floor, and the reported numbers are checked independently of the solver
(`../check/ddverify4.c`).

Later commits add the vector Cholesky and its thread gates, the GPL notices of the new files, and pin `fp-contract=off`
in the kernels. With them the fork's CI passes, and 20 SDPLIB problems give the fork's result files bit for bit. For dense
constraints the result differs from the fork's in late digits, because the inner products are summed in another order;
`SDPA_DDK=0` gives the fork's own bits. The final version reproduces the reported level-11 maximum of
x2, 0.644298386922524 (SDPB (GPU version), 384 bits), on x86: primal 0.6442983869225201, dual 0.6442983869228875, on the export of
`../reduction/kfr.py`. Runs at 1 and 16 threads give the same output file apart from dates, paths and timings. Both
end with `noINFO` and exit code 3, as expected: the residual tolerance was 1e-30, so the solver never declares an optimum
and stops when the Cholesky factorization of the Schur complement fails, here at iteration 105 with relative gap
3.7e-13, primal feasibility error 1.7e-23 and dual feasibility error 1.7e-13. No level-12 solve was repeated with it.

## Two things that matter for precision

- **SDPA's epsilonDash is not only a stopping test.** Once a residual falls below it, SDPA treats it as zero and drops
  it from the Newton system, so it stays frozen there. With the usual 1e-11 the L12 optimum moved by 6e-3, because the
  dual matrix carries weights up to 1e11. On level 11 the same setting ended pdOPT with zero gap at a value 7.9e-3 off.
  The runs therefore use `SDPA_EPSDASH_MAT=1e-30` (the matrix residual is never dropped) and `SDPA_EPSDASH_VEC=1e-8`.
  The first 7 of the 36 directions ran with `SDPA_EPSDASH_MAT=1e-18`: their matrix residual froze at 6.6e-19, which
  moves the primal side by about 5e-7 and leaves the bound side (the reported value) unaffected.
- **An aligned basis rescues the end of a run.** Near the island's lower tip the runs ended when the Cholesky
  factorization of the Schur complement failed (mu ~ 1e-9; relative gap 2e-5). Rotating every block into the
  eigenbasis of the Nesterov-Todd scaling matrix at that point (`../rotate/ddrotate.c`) changes the equilibrated
  condition numbers of X and Y from 4e14 to 1.3. Restarted there, the same direction ran 10 more iterations to a
  relative gap of 9.4e-13; restarted in the original basis it fails at once. Diagonal rescalings by powers of two
  change no rounding at all; only a rotation helps.
