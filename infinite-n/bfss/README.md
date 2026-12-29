# The infinite-N bootstrap of the BFSS matrix model

For each level from 5 to 11:

1. generate the semidefinite program in exact rational arithmetic,
2. facially reduce it exactly, and check the reduction independently,
3. solve it with SDPB, and get a bound.

This code also generated the pieces of the semidefinite program of level 13 in the paper. The facial reduction and the solution of that program
were done outside this package: see [`infinite-n/level13`](../level13).

## One bound on one's own computer

Level 7 is small enough for a laptop, and needs no cluster. The build needs

- [Stack](https://docs.haskellstack.org), which fetches GHC and the Haskell packages,
- a compiler for C++20,
- FLINT 3.5 with GMP, MPFR 4 and zlib, each with its headers, and `pkg-config`, which finds MPFR.

If the libraries are not where the compiler looks by itself, name their folders in `C_INCLUDE_PATH`, `CPLUS_INCLUDE_PATH`, `LIBRARY_PATH`,
`LD_LIBRARY_PATH` and `PKG_CONFIG_PATH`.

The run needs [HiGHS](https://highs.dev) 1.11 and [SDPB](https://github.com/davidsd/sdpb), built from its branch `master`: the releases up to
3.1.0 cannot read these programs.

    ./configure.py
    ./build.sh
    stack exec bfss-util -- bound-build 7 --dir level-7 --subst-trXX 8 --objective-trPP 1

This builds the semidefinite program of level 7, puts in tr X^2 = 8, minimizes tr P^2, and prints the solution. Its `primalObjective` is the
minimum, -21.53057641... The letter P stands for -iP, so tr P^2 is negative, and the minimum gives an upper bound on the paper's K = -tr P^2 / 36:
K <= 0.59807156... Here tr X^2 is 18 times the paper's <tr X^2>.

The files are in the folder `level-7`, and what is there is not made again. After a change of the code, use a new folder. The programs `highs` and `sdpb` are looked up in the `PATH`, or named with `--highs` and `--sdpb`.
With two cores and 8 GB of memory it took 42 seconds.

`stack exec bfss-util -- bound-build --help` lists the other values and objectives. `./build.sh --test` runs the tests.

## The bounds of the paper on a cluster

`bfss-exe` submits Slurm jobs, for the levels up to 11. It needs the settings of the cluster: the folder and the programs, and what a job asks
Slurm for. `hyperion-config/expanse` and `hyperion-config/caltech` are two examples, the second one with a GPU. Copy one of them, change it as its
comments say, and build with it:

    ./configure.py --config-dir hyperion-config/<your cluster>
    ./build.sh
    stack exec bfss-exe -- --help

`src/BFSS/Programs/Bounds.hs` lists the bounds and what each level asks for.

Up to level 10 one solve gives each bound. At level 11 the program has products of tr P^2 with other traces, and each edge of the allowed K is found
by bisection: with a value for K its products with other traces are exact, and one solve says whether the SDP allows this K. Each K that is found excluded is excluded. That
everything beyond it is excluded too is assumed.

## How the code is organized

1. **Operators.** `BFSS.Op`: strings of the letters P, X, Ψ with an SO(9) structure; `BFSS.Chain`: that structure; `BFSS.Tr`: traces and
   products of traces.
2. **Relations at one level.** `BFSS.Cyclicity` and `BFSS.ChargeConjugation` give the *kinematic* relations, solved in
   `BFSS.KinematicSolution`. `BFSS.Susy` and `BFSS.Gauge` give the *dynamical* ones, solved in `BFSS.DynamicalSolution`. What is left are the
   free expectation values.
3. **Positivity.** `BFSS.InnerProduct` and `BFSS.PositivityBlocks`: the matrices of inner products, one block for each SO(9) weight and sign
   under charge conjugation.
4. **The semidefinite program.** `BFSS.PolySdp`, with its modules `Format` and `Assembly`.
5. **A bound.** `BFSS.Bound` and `BFSS.Bound.Problem` put in the values and the objective; the library `exact-fr` reduces;
   `BFSS.Bound.Solve` runs SDPB.
6. **Running it.** `BFSS.Build.*` cuts steps 2 to 5 into tasks and files. `BFSS.Programs.Bounds` lists the bounds. No mathematics is here:
   skip it at first.

`Math.*` is mathematics that does not know the model: weights, spinors and fusion matrices of so(2n+1), rational functions, row reduction.
