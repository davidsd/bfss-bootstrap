#!/usr/bin/env python3
"""Bounds on x = <tr Z Zbar> and y = <tr P Pbar> in the model with two supercharges at infinite N.

    o2.py problem MODEL OUT.qsdp --x X --y Y     write the problem at one point (x, y)
    o2.py point   MODEL DIR --x X --y Y          prove that the point is allowed, or that it is excluded
    o2.py edge    MODEL DIR --allowed X Y --excluded X Y --width W
                                                 find the edge between two points by bisection
    o2.py range   MODEL CERTIFICATE              the y excluded by the certificate of `point --every-x`

With --every-x in place of --x, `problem` and `point` ask whether there is any x at all for this y. Numbers are rational: 7/5
or 0.855. MODEL is a file of the folder models. The programs exact-fr, exact-fr-check, highs, mpirun and sdpb must be on
the PATH. README.md explains the method.
"""
import argparse
import gzip
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

P = "P.Pb"          # The letters P and Pb stand for -i P and -i Pbar, so this variable is -y.


# ---------------------------------------------------------------------------------------------------- problems

def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


class Model:
    """The program of one level. entries[b, i, j] is a list of (variable, power of x, coefficient); variable None is the constant."""

    def __init__(self, path):
        self.names, self.blocks, self.labels, self.entries, self.products = [], [], [], {}, {}
        with open_text(path) as file:
            for line in file:
                kind, *fields = line.rstrip("\n").split("|")
                if kind == "free":
                    self.names.append(fields[1])
                elif kind == "product":
                    self.products[fields[0]] = fields[1:]
                elif kind == "block":
                    self.blocks.append((fields[1], int(fields[2])))
                    self.labels.append([])
                elif kind == "label":
                    self.labels[-1].append(fields[2])
                elif kind in ("F", "P"):
                    b, i, j, k = map(int, fields[:4])
                    power = int(fields[4]) if kind == "P" else 0
                    name = self.names[k] if k >= 0 else None
                    self.entries.setdefault((b, i, j), []).append((name, power, Fraction(fields[-1])))
        for b, labels in enumerate(self.labels):
            if P in labels:
                self.remove_row(b, labels.index(P))

    def remove_row(self, b, row):
        """Remove the row of <tr P Pb> from the block of products. Where y is given, this row is -y times the row of 1."""
        title, size = self.blocks[b]
        self.blocks[b] = title, size - 1
        del self.labels[b][row]
        self.entries = {(c, i - (c == b and i > row), j - (c == b and j > row)): terms
                        for (c, i, j), terms in self.entries.items() if c != b or row not in (i, j)}

    def split_y(self, name):
        """Write a variable as (y^power, sign, other variable). At infinite N the product of <tr P Pb> with a trace is this product."""
        if name == P:
            return 1, -1, None
        factors = self.products.get(name, [])
        if P in factors:
            other = factors[1 - factors.index(P)]
            return (2, 1, None) if other == P else (1, -1, other)
        return 0, 1, name


class Problem:
    """Matrices F_0 + sum_k z_k F_k. entries[b, i, j] is a dictionary {variable: coefficient}; variable None is the constant."""

    def __init__(self, blocks, labels):
        self.blocks, self.labels, self.entries = list(blocks), list(labels), {}

    def add(self, place, name, value):
        entry = self.entries.setdefault(place, {})
        entry[name] = entry.get(name, 0) + value

    def names(self):
        return sorted({name for entry in self.entries.values() for name in entry if name is not None})

    def write(self, path):
        names = self.names()
        index = {name: k for k, name in enumerate(names)}
        index[None] = -1
        with open(path, "w") as out:
            out.write(f"format|exact-fr-problem|1\nsense|feasibility\nnfree|{len(names)}\n")
            for k, name in enumerate(names):
                out.write(f"free|{k}|{name}\n")
            for b, (title, size) in enumerate(self.blocks):
                out.write(f"block|{b}|{title}|{size}\n")
                for i, label in enumerate(self.labels[b]):
                    out.write(f"label|{b}|{i}|{label}\n")
            for (b, i, j), entry in sorted(self.entries.items()):
                for k, value in sorted((index[name], value) for name, value in entry.items()):
                    if value:
                        out.write(f"F|{b}|{i}|{j}|{k}|{value}\n")


def at_point(model, x, y):
    """The problem at a point: x and y are put in, also in the products with other traces."""
    problem = Problem(model.blocks, model.labels)
    for place, terms in model.entries.items():
        for name, power, value in terms:
            y_power, sign, other = model.split_y(name)
            problem.add(place, other, sign * value * x**power * y**y_power)
    return problem


def power_of(name, n):
    return None if n == 0 else name if n == 1 else f"{name}^{n}"


def for_every_x(model, y):
    """A problem that has a solution if the one at (x, y) has a solution for some x.

    Every power x^n, and every product of x^n or y with a variable, becomes a variable of its own. All that is kept of the
    relation between the powers of x is that the matrix of the x^(i+j) is positive semidefinite. Then y is only in F_0."""
    problem = Problem(model.blocks, model.labels)
    highest = 0
    for place, terms in model.entries.items():
        for name, power, value in terms:
            y_power, sign, other = model.split_y(name)
            if other is None and power == 0:
                problem.add(place, None, sign * value * y**y_power)
                continue
            factors = [power_of("x", power), power_of("y", y_power), other]
            problem.add(place, "*".join(f for f in factors if f), sign * value)
            if other is None and y_power == 0:
                highest = max(highest, power)
    if highest:
        size = (highest + 1) // 2 + 1
        b = len(problem.blocks)
        problem.blocks.append(("powers of x", size))
        problem.labels.append([power_of("x", i) or "1" for i in range(size)])
        for i in range(size):
            for j in range(i, size):
                problem.add((b, i, j), power_of("x", i + j), Fraction(1))
    return problem


# ---------------------------------------------------------------------------------------------------- proofs

def run(command, log):
    """Run a program, append what it prints to the log, and return its exit code and output."""
    done = subprocess.run([str(word) for word in command], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    with open(log, "a") as file:
        file.write(f"$ {' '.join(map(str, command))}\n{done.stdout}\n")
    return done.returncode, done.stdout


def decide(problem, folder, options):
    """Return `allowed`, `excluded` or `undecided`. The first two are proved, and checked by exact-fr-check."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    verdict_file, log = folder / "verdict", folder / "log"
    file, reduced, certificate = folder / "problem.qsdp", folder / "reduced.qcert", folder / "certificate.qcert"
    problem.write(folder / "problem.new")
    new = (folder / "problem.new").read_bytes()
    if file.exists() and file.read_bytes() != new:
        sys.exit(f"{folder} belongs to another problem: use a new folder")
    (folder / "problem.new").replace(file)
    if verdict_file.exists():
        return verdict_file.read_text().strip()

    solver = ["--cores", options.cores]
    for name in ("sdpb", "sdpb_environment"):
        if getattr(options, name):
            solver += ["--" + name.replace("_", "-"), getattr(options, name)]
    code, _ = run(["exact-fr", "reduce", file, reduced, "--resume", *solver], log)
    if code not in (0, 4):
        sys.exit(f"exact-fr reduce failed: see {log}")
    code, output = run(["exact-fr", "certify", file, reduced, certificate, *solver], log)
    results = [line.split()[1] for line in output.splitlines() if line.startswith("certify: ")]
    if code not in (0, 4) or not results:
        sys.exit(f"exact-fr certify failed: see {log}")
    verdict = {"infeasible": "excluded", "feasible": "allowed"}.get(results[-1], "undecided")
    if verdict != "undecided" and run(["exact-fr-check", file, certificate], log)[0] != 0:
        sys.exit(f"exact-fr-check does not accept {certificate}: see {log}")
    verdict_file.write_text(verdict + "\n")
    return verdict


def edge(model, folder, inside, outside, width, options):
    """Bisect the line between an allowed and an excluded point, until x and y change by at most `width`."""
    def test(name, point):
        verdict = decide(at_point(model, *point), Path(folder) / name, options)
        print(f"{name:12s} x = {float(point[0]):.12g}  y = {float(point[1]):.12g}  {verdict}", flush=True)
        return verdict
    if test("allowed", inside) != "allowed" or test("excluded", outside) != "excluded":
        sys.exit("the edge must lie between an allowed and an excluded point")
    step = 0
    while max(abs(a - b) for a, b in zip(inside, outside)) > width:
        step += 1
        middle = tuple((a + b) / 2 for a, b in zip(inside, outside))
        verdict = test(f"step-{step}", middle)
        if verdict == "undecided":
            break
        inside, outside = (middle, outside) if verdict == "allowed" else (inside, middle)
    print(f"allowed   x = {inside[0]}  y = {inside[1]}\nexcluded  x = {outside[0]}  y = {outside[1]}")


# ---------------------------------------------------------------------------------------------------- all y at once

def read_certificate(path):
    """The matrices W and Y of every block of a certificate that there is no solution."""
    support, dual, proof = {}, {}, False
    with open_text(path) as file:
        lines = iter(file.read().splitlines())
    for line in lines:
        kind, *fields = line.split("|")
        if kind == "support":
            support[int(fields[0])] = [[Fraction(v) for v in next(lines).split()] for _ in range(int(fields[1]))] if int(fields[2]) else []
        elif kind in ("bound", "infeasible"):       # the matrices Y after this line are the proof
            proof = True
        elif kind == "Y" and proof:
            dual[int(fields[0])] = [[Fraction(v) for v in next(lines).split()] for _ in range(int(fields[1]))]
    if not dual:
        sys.exit(f"{path} is not a certificate that there is no solution")
    return support, dual


def excluded_range(model, certificate):
    """The y at which the same matrices W, Y exclude every x.

    In the problem of for_every_x only F_0 depends on y. So the certificate holds wherever g(y) = sum_b <F_0(y), W Y W^T> < 0,
    and g is a quadratic polynomial. The return value is its list of coefficients."""
    support, dual = read_certificate(certificate)
    lifted = {}
    for b, w in support.items():
        if w and dual.get(b):
            half = [[sum((a * c for a, c in zip(row, column) if a and c), Fraction(0)) for column in zip(*dual[b])] for row in w]
            lifted[b] = half, w
    g = [Fraction(0)] * 3
    constants = [(place, y_power, sign * value) for place, terms in model.entries.items() for name, power, value in terms
                 for y_power, sign, other in [model.split_y(name)] if other is None and power == 0]
    for (b, i, j), y_power, value in constants:
        if b in lifted:
            half, w = lifted[b]
            g[y_power] += value * (1 if i == j else 2) * sum((a * c for a, c in zip(half[i], w[j]) if a and c), Fraction(0))
    last = len(model.blocks)                # the block of the powers of x, where F_0 has only the entry (0, 0)
    if last in lifted:
        half, w = lifted[last]
        g[0] += sum((a * c for a, c in zip(half[0], w[0])), Fraction(0))
    return g


def largest_excluded(g, digits=15):
    """The largest y with `digits` decimal places such that g < 0 on [0, y]."""
    def negative(y):
        inside = g[2] < 0 and 0 < -g[1] / (2 * g[2]) < y        # a maximum between 0 and y
        points = [Fraction(0), y] + ([-g[1] / (2 * g[2])] if inside else [])
        return all(g[0] + g[1] * p + g[2] * p * p < 0 for p in points)
    if not negative(Fraction(0)):
        return None
    low, high = 0, 1
    while negative(Fraction(high, 10**digits)):
        low, high = high, 2 * high
        if high > 10**(digits + 6):
            return None
    while high - low > 1:
        middle = (low + high) // 2
        low, high = (middle, high) if negative(Fraction(middle, 10**digits)) else (low, middle)
    return Fraction(low, 10**digits)


# ---------------------------------------------------------------------------------------------------- command line

def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True, metavar="COMMAND")
    for name in ("problem", "point", "edge", "range"):
        command = commands.add_parser(name)
        command.add_argument("model")
        command.add_argument("out", metavar={"problem": "OUT.qsdp", "range": "CERTIFICATE"}.get(name, "DIR"))
        if name in ("problem", "point"):
            where = command.add_mutually_exclusive_group(required=True)
            where.add_argument("--x", type=Fraction)
            where.add_argument("--every-x", action="store_true")
            command.add_argument("--y", type=Fraction, required=True)
        if name == "edge":
            command.add_argument("--allowed", type=Fraction, nargs=2, metavar=("X", "Y"), required=True)
            command.add_argument("--excluded", type=Fraction, nargs=2, metavar=("X", "Y"), required=True)
            command.add_argument("--width", type=Fraction, default=Fraction(1, 1000))
        if name in ("point", "edge"):
            command.add_argument("--cores", type=int, default=1, help="the number of MPI processes of SDPB")
            command.add_argument("--sdpb", metavar="DIR", help="the folder of sdpb")
            command.add_argument("--sdpb-environment", metavar="FILE", help="a file that bash sources before it starts sdpb")
    options = parser.parse_args()
    model = Model(options.model)
    if options.command in ("problem", "point"):
        problem = for_every_x(model, options.y) if options.every_x else at_point(model, options.x, options.y)
        if options.command == "problem":
            problem.write(options.out)
        else:
            verdict = decide(problem, options.out, options)
            print(f"{'every x' if options.every_x else 'x = ' + str(options.x)}, y = {options.y}: {verdict}")
    elif options.command == "edge":
        edge(model, options.out, tuple(options.allowed), tuple(options.excluded), options.width, options)
    else:
        g = excluded_range(model, options.out)
        y = largest_excluded(g)
        if y is None:
            sys.exit("the certificate does not exclude an interval that begins at y = 0")
        print(f"no x is allowed for 0 <= y <= {y} = {float(y):.15f}")


if __name__ == "__main__":
    main()
