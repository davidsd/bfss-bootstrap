# The infinite-N bootstrap of the model with two supercharges

This is the code for the appendix "The model with two supercharges at infinite N" of the paper. It bounds x = <tr Z Z̄> and
y = <tr P P̄>. For each level from 5 to 11:

1. generate the semidefinite program in exact rational arithmetic, as a function of x,
2. put in x and y, also in the products of tr Z Z̄ or tr P P̄ with other traces,
3. decide with [exact-fr](https://github.com/davidsd/exact-fr) whether the point (x, y) is allowed. The answer is proved in exact
   arithmetic and checked independently.

## One point on one's own computer

The folder `models` has the programs of step 1, so Mathematica is not needed. The programs `exact-fr`, `exact-fr-check`, `highs`,
`mpirun` and `sdpb` must be on the `PATH`. See the [README of exact-fr](https://github.com/davidsd/exact-fr/blob/main/exact-fr/README.md)
for how to get them. In particular SDPB must be built from its branch `master`: the releases up to 3.1.0 do not work. The Python code
uses only the standard library.

    python3 o2.py point models/L7.qsdp.gz work/point --x 1 --y 1/2
    python3 o2.py edge  models/L7.qsdp.gz work/edge  --allowed 1 1/2 --excluded 1 1/5 --width 1/1000

The first command prints `x = 1, y = 1/2: allowed`, after 3 seconds. The second one bisects the line between two points, and ends after half
a minute with

    allowed   x = 1  y = 1333/5120
    excluded  x = 1  y = 133/512

So the lower edge of level 7 at x = 1 is between 0.2597 and 0.2604. In the same way one finds an edge in x at a fixed y.

What is in a folder is not computed again. An interrupted run continues with the same command. At level 11 use more cores, for example
`--cores 16`. `--sdpb` and `--sdpb-environment` are passed on to exact-fr.

## A bound for every x

At level 11 there is no solution at any x if y is too small:

    python3 o2.py point models/L11.qsdp.gz work/every-x --every-x --y 0.104715 --cores 16
    python3 o2.py range models/L11.qsdp.gz work/every-x/certificate.qcert

The first command replaces the powers of x, and the products of x or y with other variables, by new variables. Of the relation between
the powers of x it keeps only that their Hankel matrix is positive semidefinite. If this larger problem has no solution, no x is allowed.
In it, y is only in the constant matrix F_0. So the certificate for one y excludes all y for which a quadratic polynomial is negative,
and the second command finds them. A negative y is excluded too, since y itself is a diagonal entry.

The first command takes 40 seconds with 6 cores. `certificates/L11-every-x.qcert.gz` is such a certificate, for y = 0.10471620652. To
check it, one needs no solver, only `exact-fr-check`:

    python3 o2.py problem models/L11.qsdp.gz every-x.qsdp --every-x --y 0.10471620652
    gunzip -c certificates/L11-every-x.qcert.gz | exact-fr-check every-x.qsdp -
    python3 o2.py range models/L11.qsdp.gz certificates/L11-every-x.qcert.gz

It proves that y > 0.104716206525 at level 11 for every x. The paper states y > 0.104716206519192, from another certificate.

## The files of a model

A model is a problem file of exact-fr with the parameter x: see
[formats.md](https://github.com/davidsd/exact-fr/blob/main/docs/formats.md). The variables are expectation values.

- The letters are Z, Zb = Z̄, P, Pb, f = ψ, fb = ψ̄. Here **P and Pb stand for -iP and -iP̄**, so that all coefficients are
  rational, and the variable `P.Pb` is -y.
- `Q1`, `Q2`, ... are products of two traces. The lines `product|Q10|P.Pb|Z.Z.Zb.Zb` say which. Products with tr Z Z̄ are already
  written as x times a variable. `o2.py` puts in the products with tr P P̄ when y is given. The one product that is left, <tr Z² Z̄²>² at
  level 11, stays a free variable, bounded by the block `products`.
- There is a block for each charge q ≥ 0 of the O(2) symmetry, and in it one for each sign under charge conjugation. Negative charges give
  the same matrices. Level l has the words up to level l/2, where Z has level 1, ψ has 3/2 and P has 2.

To make a model again, one needs Mathematica and Python 3:

    wolframscript -file model/build_model.wls 11 L11.qsdp

This takes one second at level 5 and one minute at level 11, and gives the files in `models` byte for byte.

## The results of the paper

`results` has the data of the figure and of the table of tips, and `plot.wl`, which draws the figure with MaTeX.

| File | What |
|---|---|
| `level-6.csv`, `level-7.csv`, `level-9.csv` | the minimum and the maximum of y at each x. No product with tr P P̄ occurs at these levels |
| `level-11.csv`, `level-13.csv` | at each x, an excluded and an allowed y at both edges |
| `tips.csv` | the tips: the largest x found excluded, the smallest x found allowed, and y there. Level 5 is exact |
| `large-x.csv` | single points at large x, up to x = 4,000,000 |
| `peninsulas.pdf`, `peninsulas.png` | the figure |

At levels 11 and 13 the column `upper_from` says where the excluded end of the upper edge comes from. For `bisection` it is a point that
was found excluded. For `free products` it is the maximum of y when the products with tr P P̄ are free variables, which is an upper
bound too.

### How these numbers were obtained

They were computed for the paper with earlier code of ours. Up to level 11 that code solved the same programs, coefficient by
coefficient, but it had another facial reduction, and SDPB ran at 768 bits. The results are numerical, not proved.

We then tested the code in this folder on 943 points next to the edges in these tables: 409 at level 6, 328 at level 7, 159 at level 9 and
47 at level 11 (there for x < 0.9). At levels 6, 7 and 9 they lie 0.000001 inside or outside the edge, at level 11 at the ends of the
brackets. Each point was proved to be allowed or excluded, always as in the tables. The tips and the points at large x were not computed
again. A point takes 3 seconds at level 7, 6 seconds at level 9, and a minute at level 11 with 4 cores.

Of level 13 only the results are here. The programs are gigabytes, and we solved them with other code for the facial reduction and with a
GPU version of SDPB. The certificate that y > 0.128417886892542 at level 13 for every x is not here either. Please contact us if you want
any of this.

## How the code is organized

| File | What |
|---|---|
| `model/definitions.wl` | the letters, the relations between expectation values, and the inner product |
| `model/charge_conjugation.wl` | charge conjugation of traces and of words |
| `model/build_model.wls` | solves the relations, and writes the matrices of inner products |
| `model/solve_linear.py` | solves sparse linear equations |
| `o2.py` | puts in x and y, runs exact-fr, and searches for edges |
| `models` | the programs of levels 5 to 11 |
| `certificates` | the proof of the bound for every x at level 11 |
| `results` | the data and the figure of the paper |
