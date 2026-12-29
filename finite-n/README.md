# The finite-N bootstrap of the BFSS matrix model

This is the code for the section "Finite N BFSS" of the paper, and its results for SU(2), SU(3) and SU(4). At each level it gives bounds
on expectation values in the ground state:

1. list the expectation values that are invariant under SO(9) and SU(N), with all trace relations of the given N,
2. solve the linear relations between them in exact rational arithmetic,
3. compute the matrices of inner products, which must be positive semidefinite,
4. facially reduce this semidefinite program, solve it, and get a bound.

The program in `engine` does all of this. For the highest levels we did step 4 with other tools, which are here too.

## One bound on one's own computer

SU(2) at level 9 needs no cluster. The build needs

- CMake 3.28, `pkg-config`, and a compiler for C++20,
- FLINT 3 with GMP and MPFR, and on Linux also OpenSSL (libcrypto), each with its headers.

The run needs SDPA-DD, for example its OpenMP version [sdpa-dd-omp](https://github.com/Canonical111/sdpa-dd-omp).

    cd engine
    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
    cmake --build build -j --target gram_bench
    export MQM_SOLVE_BINARY=/path/to/sdpa_dd MQM_SOLVE_PROBE_BINARY=/path/to/sdpa_dd
    MQM_GRAM_STEP=1 MQM_PREPARE=x2:min MQM_SOLVE=1 MQM_PROBE_GRADED=1 MQM_PROBE_PRIMES=80 \
      build/tests/unit/units/gram_bench bfss N=2 9 8 vacuum

The arguments are the model, N, the level, the number of threads and the state. The line `solve: optimal` of the output has the bound:
the smallest <tr X^2> at level 9 is 0.275480747191. With `x2:max` one gets the largest one, 0.333277439521.

The other observables are defined in `engine/models/bfss.model`. The option `MQM_SCAN` computes the allowed region of two observables:
`su4_bfss/scan/su4figscan1.sh` is an example.

## The results of the paper

These are the bounds at the highest level of each N, in the normalization of the paper:

| N | level | <tr X^2> | K |
|---|---|---|---|
| 2 | 16 | 0.2825793396 to 0.2825801741 | 0.3772819869 to 0.3772834720 |
| 3 | 12 | 0.33934 to 0.41150 | 0.45117 to 0.49215 |
| 4 | 11 | at least 0.342955907 | |

For SU(4) there is no island yet: up to level 11, <tr X^2> has no upper bound.

The code and the files here use another normalization, with x2 = Tr(X^I X^I)/(18 N^2) and `kinetic_per_component`:

    <tr X^2> = (N/2)^(1/3) x2,    K = (2/N)^(1/3) kinetic_per_component

For SU(2) there is no difference.

| File | What |
|---|---|
| `su2_bfss/results/su2_islands.tsv` | the range of each observable at levels 4 to 16 |
| `su2_bfss/results/sdp_sizes.tsv` | the sizes of the semidefinite programs of levels 14 to 16 |
| `su3_bfss/results/su3_islands.tsv` | the range of x2 and of `kinetic_per_component` at levels 10 to 12 |
| `su4_bfss/results/su4_x2min.tsv` | the smallest x2 at levels 5 to 11, and `kinetic_per_component` there |
| `results/x4_minima.tsv` of SU(2) and SU(3) | the minimum of <tr X^4> |
| `results/scans` of each N | every direction that was solved |
| `su2_K_x2.pdf`, `su2_islands_crosses.pdf`, `su2_growth_closing.pdf`, `su3_region_K_L12_zoom.pdf`, `su4_region_K_L11.pdf` in `results` | the figures of the paper |

All of these are numerical, not proved.

### How these numbers were obtained

| N | levels | facial reduction | solver |
|---|---|---|---|
| 2 | 4 to 13 | `engine` | SDPA-DD |
| 2 | 14 to 16 | `su2_bfss/presolve` | a GPU version of SDPB |
| 3 | 10 | `engine` | SDPA-DD |
| 3 | 11 | `engine` | a GPU version of SDPB |
| 3 | 12 | `su3_bfss/reduction` | SDPA-DD with the changes in `su3_bfss/solver` |
| 4 | 4 to 9 | `engine` | SDPA-DD |
| 4 | 10 and 11 | `su4_bfss/reduction` | SDPA-DD with the same changes |

The solutions of SU(3) at level 12, and the bounds on x2 of SU(4) at levels 10 and 11, were checked in quadruple precision by a separate
program, `su3_bfss/check/ddverify4.c`.

For SU(2) at levels 14 to 16 we leave out the equations of motion that can fail because an operator grows too fast at large X, as explained
in the paper. At level 16 we also leave out some of the positivity conditions, and at level 12 of SU(3) a few relations may be missing. This
can only make the allowed regions larger.

### What is not here

The semidefinite programs of the highest levels are too large for this repository. The GPU version of SDPB is not here either, nor are the
results for SU(2) with eight, four and two supercharges. The job scripts show the settings of our runs, with placeholders for the accounts
and paths. Please contact us if you want any of this.

## How the code is organized

| Folder | What |
|---|---|
| `engine` | the program: `src/steps` has a folder for each step, `models` has the models as text files, `docs` explains their format |
| `su2_bfss` | SU(2): the results, and the tools for levels 14 to 16 |
| `su3_bfss` | SU(3): the results, and the facial reduction, solver and checks for level 12 |
| `su4_bfss` | SU(4): the results, and the facial reduction for levels 10 and 11. It uses tools of the other two folders |

Each folder has its own README.
