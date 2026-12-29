#!/usr/bin/env python3
"""Checks the proof that K > 0.304189411658552 at level 13 for every x.

    check.py [--problem DIR] [--cores N] [CERTIFICATE]

Without --problem it checks that the matrices of the certificate are positive definite, and which K the certificate excludes if it
solves the equations. With --problem it also checks the equations, and computes the numbers a0, a1, a2 that the first check only reads.
Everything is done in exact arithmetic. Needs Python 3 and gmpy2.

The problem. For each block b a matrix M_b = sum of F X^n y_t over the variables y_t and the powers of X = 18 x. It is positive
semidefinite. Every X^n y_t with n > 0 is a new variable here, so x is free. y_0 = tr P^2 = -36 K, and y_5 is its square.

The certificate. For each block a positive definite matrix Z, and V, so that W = V Z V^T is positive semidefinite. The sum over the blocks
of tr(F W) is zero for each X^n y_t, except a0 for the constant, a1 for y_0 and a2 for y_5. So for each solution

    0 <= sum of tr(M_b W_b) = a0 + a1 (-36 K) + a2 (36 K)^2,

and K is excluded if the right-hand side is negative.

The files in DIR:
    variables.json         a list: its n-th entry, from 1, is the t of the n-th variable
    matrices/*.jsonl.gz    lines [b, n, i, j, F]: the entries at X = 8. n = 0 is the constant.
                           Blocks on which the certificate is zero are left out
    powers.jsonl.gz        lines [b, t, power, i, j, F]: the entries that depend on X, by powers of X. t = -1 is the constant. They
                           replace the entries at the same places in matrices
"""
import argparse
import glob
import gzip
import json
import multiprocessing
import os
import sys
from concurrent.futures import ProcessPoolExecutor

from gmpy2 import lcm, mpq, mpz

CONSTANT, P2, P2_SQUARED = (-1, 0), (0, 0), (5, 0)  # the variable X^n y_t is the pair (t, n)

# Two small blocks, which are not read from the files: [[1, y_0], [y_0, y_5]] and [[1, X], [X, X^2]].
SMALL_BLOCKS = {
    78: [(CONSTANT, 0, 0), (P2, 0, 1), (P2_SQUARED, 1, 1)],
    80: [(CONSTANT, 0, 0), ((-1, 1), 0, 1), ((-1, 2), 1, 1)],
}


def processes(cores):
    """Processes that see the global variables of this one."""
    return ProcessPoolExecutor(cores, multiprocessing.get_context("fork"))


def read(path):
    with gzip.open(path, "rt") as f:
        return json.load(f)


def dyadic(mantissa, exponent):
    return mpq(mantissa) * mpq(2) ** exponent


def is_positive_definite(m):
    """Elimination without fractions: all leading minors must be positive."""
    common = mpz(1)
    for row in m:
        for q in row:
            common = lcm(common, q.denominator)
    a = [[mpz(q * common) for q in row] for row in m]
    last = mpz(1)
    for k, pivot_row in enumerate(a):
        pivot = pivot_row[k]
        if pivot <= 0:
            return False
        for row in a[k + 1:]:
            head = row[k]
            for j in range(k + 1, len(a)):
                row[j] = (row[j] * pivot - head * pivot_row[j]) // last
        last = pivot
    return True


def check_block(block):
    """Z = Z0 + E is positive definite, because Z0 - c is and the norm of E is less than c."""
    size = len(block["Z"])
    c = dyadic(1, block["margin"])
    z0 = [[mpq(0)] * size for _ in range(size)]
    for i, row in enumerate(block["Z"]):
        for j, entry in enumerate(row, i):
            z0[i][j] = z0[j][i] = dyadic(*entry) - (c if i == j else 0)
    norm = sum((1 if i == j else 2) * mpq(e) ** 2 for i, j, e in block["correction"])
    return norm < c * c and is_positive_definite(z0)


def lifted(block):
    """The entries i <= j of W = V Z V^T."""
    size = len(block["Z"])
    z = [[mpq(0)] * size for _ in range(size)]
    for i, row in enumerate(block["Z"]):
        for j, entry in enumerate(row, i):
            z[i][j] = z[j][i] = dyadic(*entry)
    for i, j, e in block["correction"]:
        z[i][j] += mpq(e)
        if i != j:
            z[j][i] += mpq(e)
    v = [[(a, mpq(q)) for a, q in row] for row in block["V"]]
    w = {}
    for i, row in enumerate(v):
        if row:
            vz = [sum(q * z[a][c] for a, q in row) for c in range(size)]
            for j in range(i, len(v)):
                if v[j]:
                    w[i, j] = sum(vz[c] * q for c, q in v[j])
    return w


def add(total, variable, i, j, value, w):
    if (i, j) in w:
        total[variable] = total.get(variable, 0) + (1 if i == j else 2) * value * w[i, j]


def add_file(path):
    total = {}
    with gzip.open(path, "rt") as f:
        for line in f:
            b, n, i, j, value = json.loads(line)
            i, j = min(i, j), max(i, j)
            if b in W and (b, n, i, j) not in REPLACED:
                add(total, (VARIABLES[n - 1] if n else -1, 0), i, j, mpq(value), W[b])
    return total


def traces(folder, blocks, cores):
    """The sum over the blocks of tr(F W), for each variable X^n y_t."""
    global W, REPLACED, VARIABLES
    with open(os.path.join(folder, "variables.json")) as f:
        VARIABLES = json.load(f)
    number = {t: n for n, t in enumerate(VARIABLES, 1)}
    number[-1] = 0
    W = {int(b): lifted(block) for b, block in blocks.items()}
    REPLACED, total = set(), {}
    for b, entries in SMALL_BLOCKS.items():
        for variable, i, j in entries:
            add(total, variable, i, j, 1, W[b])
    for b in SMALL_BLOCKS:
        del W[b]
    with gzip.open(os.path.join(folder, "powers.jsonl.gz"), "rt") as f:
        for line in f:
            b, t, power, i, j, value = json.loads(line)
            i, j = min(i, j), max(i, j)
            if b in W:
                REPLACED.add((b, number[t], i, j))
                add(total, (t, power), i, j, mpq(value), W[b])
    files = sorted(glob.glob(os.path.join(folder, "matrices", "*.jsonl.gz")), key=os.path.getsize, reverse=True)
    if not files:
        sys.exit("no files in " + os.path.join(folder, "matrices"))
    with processes(cores) as pool:
        for part in pool.map(add_file, files):
            for variable, value in part.items():
                total[variable] = total.get(variable, 0) + value
    return total


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    parser = argparse.ArgumentParser(description="Checks the proof that K > 0.304189411658552 at level 13 for every x.")
    parser.add_argument("certificate", nargs="?", default=os.path.join(here, "certificate.json.gz"))
    parser.add_argument("--problem", metavar="DIR", help="the folder with the matrices of the problem")
    parser.add_argument("--cores", type=int, default=1)
    options = parser.parse_args()
    certificate = read(options.certificate)
    blocks = certificate["blocks"]
    a = [mpq(q) for q in certificate["a"]]
    good = True

    with processes(options.cores) as pool:
        positive = list(pool.map(check_block, blocks.values()))
    print("positive definite: %d of %d blocks" % (sum(positive), len(blocks)))
    good &= all(positive)

    if options.problem:
        total = traces(options.problem, blocks, options.cores)
        found = [total.pop(variable, mpq(0)) for variable in (CONSTANT, P2, P2_SQUARED)]
        wrong = sorted(variable for variable, value in total.items() if value != 0)
        print("equations with nonzero terms: %d, not satisfied: %d" % (len(total), len(wrong)))
        print("a0, a1, a2 are those of the certificate: %s" % (found == a))
        good &= not wrong and found == a
    else:
        print("equations: not checked, this needs --problem")

    k_max = mpq(certificate["K_max"])
    f = [a[0] - 36 * k * a[1] + (36 * k) ** 2 * a[2] for k in (0, k_max)]
    good &= a[2] >= 0 and max(f) < 0  # a convex function that is negative at both ends
    if not good:
        sys.exit("The certificate is WRONG.")
    print("%s: every K from 0 to %s = %.15f is excluded." %
          ("Proved" if options.problem else "If the equations hold", k_max, k_max))


if __name__ == "__main__":
    main()
