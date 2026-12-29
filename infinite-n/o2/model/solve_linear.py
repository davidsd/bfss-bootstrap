#!/usr/bin/env python3
"""Solve a sparse system of linear equations over the rational numbers.

    solve_linear.py EQUATIONS SOLUTION

EQUATIONS has one line "equation variable numerator denominator" for each coefficient. The equations are numbered from 1,
the variables too, and variable 0 stands for the constant 1. An equation says that its sum vanishes.

Each equation is solved for its variable with the highest number, so that the variables with the lowest numbers stay free.
This makes the solution unique. SOLUTION has lines of the same form: "variable free-variable numerator denominator" gives a
coefficient of a solved variable in terms of the free ones, and "variable 0 0 1" says that it vanishes.

The computation is done modulo the prime 2^127 - 1, and rational numbers are found from the residues. The caller must test
the solution on all equations in exact arithmetic, as build_model.wls does. This proves it: the rank modulo a prime is never
larger than the true rank, so a solution that satisfies every equation has the right number of free variables.
"""
import sys
from functools import lru_cache
from math import gcd

PRIME = 2**127 - 1
BOUND = 2**62           # for numerators and denominators


@lru_cache(maxsize=None)
def rational(residue):
    """The fraction num/den with small numerator and denominator that has this residue."""
    r0, r1, s0, s1 = PRIME, residue, 0, 1
    while r1 > BOUND:
        q = r0 // r1
        r0, r1, s0, s1 = r1, r0 - q * r1, s1, s0 - q * s1
    if abs(s1) > BOUND or gcd(r1, s1) != 1:
        raise SystemExit("a coefficient is too large for the prime")
    return (r1, s1) if s1 > 0 else (-r1, -s1)


def solve(rows):
    """Rows {variable: residue} -> {solved variable: {free variable: residue}}, with solved = sum of the rest."""
    solved = {}             # at every moment, in terms of variables that are not solved yet
    users = {}              # variable -> the solved variables in whose expression it may occur
    for row in sorted(rows, key=lambda r: (max(r), len(r))):
        rest = {}
        for i, a in row.items():
            for j, b in (solved[i] if i in solved else {i: 1}).items():
                rest[j] = (rest.get(j, 0) + a * b) % PRIME
        rest = {i: a for i, a in rest.items() if a}
        if not rest:
            continue
        top = max(rest)
        if top == 0:
            raise SystemExit("the equations have no solution")
        scale = -pow(rest.pop(top), -1, PRIME)
        rest = {i: a * scale % PRIME for i, a in rest.items()}
        for user in users.pop(top, ()):
            expression = solved[user]
            a = expression.pop(top, 0)
            if a:
                for i, b in rest.items():
                    c = (expression.get(i, 0) + a * b) % PRIME
                    if c:
                        expression[i] = c
                        users.setdefault(i, set()).add(user)
                    else:
                        expression.pop(i, None)
        solved[top] = rest
        for i in rest:
            users.setdefault(i, set()).add(top)
    return solved


def main():
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    rows = {}
    with open(sys.argv[1]) as file:
        for line in file:
            equation, variable, num, den = map(int, line.split())
            rows.setdefault(equation, {})[variable] = num * pow(den, -1, PRIME) % PRIME
    solution = solve(rows.values())
    with open(sys.argv[2], "w") as file:
        for variable in sorted(solution):
            for i, residue in sorted(solution[variable].items()) or [(0, 0)]:
                file.write("%d %d %d %d\n" % (variable, i, *rational(residue)))
    print(f"{len(rows)} equations, {len(solution)} variables solved")


if __name__ == "__main__":
    main()
