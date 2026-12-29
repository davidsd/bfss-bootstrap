# Level 13 of the infinite-N bootstrap of the BFSS matrix model

The code in [`infinite-n/bfss`](../bfss) computes bounds up to level 11, and it also generated the pieces of the semidefinite program of
level 13. The facial reduction and the solution of that program were done with other code, on GPUs, and the files are too large for this
repository. Here are the results, and the proof of the bound on K for every x.

The notation is that of the paper: x = <tr X^2> = <tr X^I X^I> / 9 and K = <tr P^I P^I> / 18. The names of traces are those of
`infinite-n/bfss`, where P stands for -iP. So tr[X[1],X[-1]] is 18 x, and tr[P[1],P[-1]] is -36 K. The tables have a column `18x`, because
most points were chosen as round values of it.

## A bound on K for every x

Level 13 implies K > 0.304189411658552 for every x. The proof is `every-x/certificate.json.gz`, a certificate in rational numbers, and

    python3 every-x/check.py --cores 8

checks it in half a minute. This needs gmpy2 (`pip install gmpy2`). It checks that the matrices of the certificate are positive definite, and that every K from 0 to
0.304189411658552 is excluded by it. A negative K is impossible anyway. The certificate must also solve 7315 linear equations, one for each
variable. Their coefficients are the matrices of the reduced problem of level 13. These are 38 GB, and not here. With them,

    python3 every-x/check.py --cores 8 --problem DIR

checks these too, in 15 minutes. The proof is explained at the top of `check.py`. It starts from the reduced problem: that this follows from the
original one is not checked here. `every-x/problem.sha256` has the SHA256 sums of the files in DIR.

## Results

| File | What |
|---|---|
| `results/peninsula.csv` | the edges of the allowed K at 30 values of x |
| `results/tip.csv` | the points (x, K) near the tip. The tip is at 6.741937 < 18x <= 6.741939 |
| `results/large-x.csv` | the lower edge of K at large x, up to 18x = 10^20 |
| `results/minima.csv` | the minima of the moments x4, x6, x8, x10 |
| `results/adjoint-gap.csv` | upper bounds on the adjoint gap, at 28 values of x |
| `results/reduction.csv` | the steps of the facial reduction, and the size of the problem after each |
| `minima/x4.json.gz`, ... | all expectation values at each of the four minima |

All of these are numerical, in the usual sense for SDPB. Only the bound above is proved exactly.

**Peninsula.** At each x there are an excluded and an allowed K at both edges, at most 0.00005 apart. In the products of tr P^2 with other
traces we put in the value of K. Three products stay free, because the reduction removes the other trace. The columns `lower_from` and
`upper_from` say where the excluded value comes from. `bisection`: the point was found excluded with all these products put in.
`fewer products`: it was already excluded with only the square of tr P^2 put in. `free products`: it is the end of the allowed K when all products
are free. At the tip, K was only sampled near 0.504853.

**Range of x.** The reduced problem is equivalent to the original one for 0.356 < x < 0.944. At other x it follows from the original one, but can be
weaker. There an excluded value is excluded at level 13, but an allowed value is only allowed in the reduced problem. This concerns the last two
lines of `peninsula.csv`, at 18x = 17 and 18, the last line of `adjoint-gap.csv`, and all of `large-x.csv`.

**Minima.** These use the bound on fermion bilinears of the paper too. `x` and `2K` give the place of the minimum, with the error in the last
digits, estimated from fits. The other columns are at the computed point closest to it, `point_18x` and `point_K`. There the smallest value
of the moment is between `at_least` and `at_most`. The other expectation values belong to one solution, and need not be unique. `A` and `B` are
the four-fermion values of the paper. The minimum of x4 is only reached when x6 goes to infinity, and we stopped the solver on the way. So
there is no `at_least`, and we estimate that the minimum is 0.00001 below `at_most`. In this case the product of tr P^2 and x6 is free.

**Adjoint gap.** The lowest energy above the ground state of a gauge-adjoint state that is a vector of SO(9) and odd under charge conjugation is
smaller than `excluded`. The value `not_excluded` only shows how far the bisection went. The bound on fermion bilinears is used. K and its products
with other traces are free variables.

### The files in `minima`

    import gzip, json
    solution = json.load(gzip.open("minima/x6.json.gz"))
    solution["values"]["tr[P[1],P[-1]]"]    # -18.358344 = -36 K

`values` has more than 8200 traces, with 30 digits. `undetermined` lists the traces whose value the solution does not fix, and why.

## How level 13 was computed

The steps are those of `infinite-n/bfss`. What is different is the size:

1. **The program.** It has 8243 variables, and 101 blocks with 10392 rows. The largest block has 668 rows. The matrices, as polynomials in x
   with rational coefficients, are 3.6 TB.
2. **Facial reduction** at x = 4/9, in exact arithmetic, and then a proof that the same steps are valid for 0.356 < x < 0.944. It ends with 7277
   variables and 79 blocks with 4483 rows, the largest with 321. At x = 4/9 we proved that no further reduction is possible. The linear algebra
   was done with our [version of SparseRREF](https://github.com/Canonical111/SparseRREF).
3. **Solving** with a GPU version of SDPB, on one or two GPUs with 141 GB of memory. The paper describes it in an appendix.

For the bound for every x, we replaced the powers of x, and their products with other variables, by new variables. This leaves a problem
without x. A further reduction step, found numerically, leaves 54 blocks with 940 rows. We solved it at K = 0.304165078125, and corrected the
solution to an exact one. The matrices V in the certificate undo the last step.

The matrices, the code for them and for the reduction, and the certificates of the reduction steps are not here. Please contact us if you want
any of this.
