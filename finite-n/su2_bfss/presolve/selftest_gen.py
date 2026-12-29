#!/usr/bin/env python3
"""selftest_gen.py OUTDIR: a small SDP with planted structure for numpresolve.py (2026-11-27).
Exact rationals written to 250 digits (so every zero of the structure is only zero to 1e-250, as on rounded data).
Expected: 3 kernel rows (block 1), 1 lineality (F_7 = 2 F_2 - 3 F_3), recession variables 6 (negative, 1 row),
5 (3 rows), 4 (2 rows), then one direction of two variables (8 + 9, 2 rows) from the probe; 4 variables, 3 blocks,
13 rows left."""
import os, random, sys
import gmpy2
from gmpy2 import mpq, mpfr
gmpy2.get_context().precision = 1100
random.seed(20261127)
def q(): return mpq(random.randint(-9, 9), random.choice((1, 3, 7, 11, 13)))
def sym(n, sup=None):
    A = [[mpq(0)] * n for _ in range(n)]
    idx = range(n) if sup is None else sup
    for i in idx:
        for j in idx:
            if j >= i:
                A[i][j] = A[j][i] = q()
    return A
def psd(n, sup, rank):
    A = [[mpq(0)] * n for _ in range(n)]
    for _ in range(rank):
        u = [mpq(0)] * n
        for i in sup: u[i] = q() + mpq(1, 17)
        for i in range(n):
            for j in range(n): A[i][j] += u[i] * u[j]
    return A
def mul(Q, G):  # Q G Q^T
    n, k = len(Q), len(G)
    QG = [[sum(Q[i][a] * G[a][b] for a in range(k)) for b in range(k)] for i in range(n)]
    return [[sum(QG[i][b] * Q[j][b] for b in range(k)) for j in range(n)] for i in range(n)]
def comb(a, A, b, B): return [[a * x + b * y for x, y in zip(r, s)] for r, s in zip(A, B)]
def neg(A): return [[-x for x in r] for r in A]
blocks = []
# block 1: 12 rows, the matrices live on 9 combinations (3 common kernel rows)
G = {j: sym(9) for j in (0, 1, 2, 3)}
G[5] = psd(9, [0, 1], 2)
G4 = sym(9)
for i in range(2, 9):
    for j in range(2, 9): G4[i][j] = mpq(0)
P4 = psd(9, [2, 3], 2)
G[4] = comb(1, G4, 1, P4); G[4][0][0], G[4][1][1] = mpq(5), mpq(-5)
G[6] = neg(psd(9, [8], 1))
Q = [[q() for _ in range(9)] for _ in range(12)]
for i in range(9): Q[i][i] += 4
F = {j: mul(Q, G[j]) for j in G}
F[7] = comb(2, F[2], -3, F[3])
blocks.append((12, F))
# block 2: 6 rows, variable 5 of rank 1, no variable 4 or 6
G = {j: sym(6) for j in (0, 1, 2, 3)}
G[5] = psd(6, [0, 1, 2], 1)
Q = [[q() for _ in range(6)] for _ in range(6)]
for i in range(6): Q[i][i] += 5
F = {j: mul(Q, G[j]) for j in G}
F[7] = comb(2, F[2], -3, F[3])
blocks.append((6, F))
# block 3: 6 rows; variables 8 and 9 are indefinite, their sum is positive semidefinite of rank 2 (a direction of two
# variables: only the probe finds it)
G = {j: sym(6) for j in (0, 1, 2, 3)}
A = sym(6)
G[8] = comb(1, A, 1, psd(6, [0], 1))
G[9] = comb(-1, A, 1, psd(6, [1], 1))
Q = [[q() for _ in range(6)] for _ in range(6)]
for i in range(6): Q[i][i] += 5
F = {j: mul(Q, G[j]) for j in G}
F[7] = comb(2, F[2], -3, F[3])
blocks.append((6, F))
if len(sys.argv) > 2 and sys.argv[2] == "newton":
    # one block of 8 rows: variables 4 and 5 are indefinite, their sum has rank 2, and no row has a vanishing diagonal
    # there: the face step finds nothing, the refinement must. Expected: one direction (4 + 5), 2 rows; 4 variables, 6 rows.
    A = sym(8)
    F = {j: sym(8) for j in (0, 1, 2, 3)}
    Q = [[q() for _ in range(8)] for _ in range(8)]
    for i in range(8): Q[i][i] += 5
    F[4] = mul(Q, comb(1, A, 1, psd(8, [0, 1, 2], 1)))
    F[5] = mul(Q, comb(-1, A, 1, psd(8, [3, 4, 5], 1)))
    blocks = [(8, F)]
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "problem_exact.dat-s"), "w") as fo:
        fo.write('"selftest newton: X = sum_j F_j w_j - F_0"\n5\n1\n8\n1 0 0 0 0\n')
        for j in range(6):
            for r in range(8):
                for c in range(r, 8):
                    x = F[j][r][c]
                    if x != 0: fo.write("%d 1 %d %d %s\n" % (j, r + 1, c + 1, format(mpfr(x), ".249e")))
    with open(os.path.join(out, "objective_constant.txt"), "w") as fo:
        fo.write("c0 0\nsense min\nbound c0 + objValDual\nobjvar 1 (variable 1 of problem_exact.dat-s is the objective c . w itself, without c0)\n")
    print("written", out, "(newton case)")
    sys.exit(0)
out = sys.argv[1]
os.makedirs(out, exist_ok=True)
with open(os.path.join(out, "problem_exact.dat-s"), "w") as fo:
    fo.write('"selftest: X = sum_j F_j w_j - F_0"\n9\n3\n12 6 6\n1 0 0 0 0 0 0 0 0\n')
    for j in range(10):
        for b, (k, F) in enumerate(blocks):
            if j not in F: continue
            for r in range(k):
                for c in range(r, k):
                    x = F[j][r][c]
                    if x != 0: fo.write("%d %d %d %d %s\n" % (j, b + 1, r + 1, c + 1, format(mpfr(x), ".249e")))
with open(os.path.join(out, "objective_constant.txt"), "w") as fo:
    fo.write("c0 0\nsense min\nbound c0 + objValDual\nobjvar 1 (variable 1 of problem_exact.dat-s is the objective c . w itself, without c0)\n")
print("written", out)
