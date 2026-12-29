#!/usr/bin/env python3
"""x4solve (2026-12-08): minimise a combination of observables on an export of kexport_hp(2) --affine with
SDPA-DD and read the observables at the primal solution.

  x4solve.py prep EXPORT_DIR OUT_DIR "x4:1,x2:1e-6"   -> OUT_DIR/problem.dat-s with c = sum w_o c_o (SDPA minimises c.z),
                                                       OUT_DIR/weights.txt
  x4solve.py read EXPORT_DIR OUT_DIR [x4 x2 y]        -> from OUT_DIR/dd.out (SDPA's xVec): every listed observable
                                                       o = c0_o + c_o . z, plus objValPrimal / objValDual + c0
Observable files: objective_x.txt (x2), objective_y.txt (K = kinetic_per_component), objective_<name>.txt otherwise.
"""
import re
import sys
from decimal import Decimal, getcontext
from fractions import Fraction

getcontext().prec = 50


def objfile(d, name):
    fn = {"x2": "objective_x.txt", "x": "objective_x.txt", "K": "objective_y.txt", "y": "objective_y.txt"}.get(name, f"objective_{name}.txt")
    L = [l.strip() for l in open(f"{d}/{fn}") if l.strip()]
    return Fraction(L[0].split()[1]), [Fraction(x) for x in L[1].split()]


def fmt(q):
    return format(Decimal(q.numerator) / Decimal(q.denominator), ".30e")


def prep(d, o, spec):
    w = [(n, Fraction(v)) for n, v in (t.split(":") for t in spec.split(","))]
    objs = [(objfile(d, n), v) for n, v in w]
    m = len(objs[0][0][1])
    c = [sum(v * oc[1][j] for oc, v in objs) for j in range(m)]
    c0 = sum(v * oc[0] for oc, v in objs)
    with open(f"{d}/problem_exact.dat-s") as f, open(f"{o}/problem.dat-s", "w") as g:
        head = [f.readline() for _ in range(4)]
        f.readline()  # the export's own objective line
        if int(head[1]) != m:
            raise SystemExit(f"m {head[1].strip()} != {m} objective coefficients")
        g.writelines(head)
        g.write(" ".join(fmt(x) for x in c) + "\n")
        while True:
            b = f.read(1 << 24)
            if not b:
                break
            g.write(b)
    open(f"{o}/weights.txt", "w").write(f"{spec}\nc0 {fmt(c0)}\n")
    print(f"prep {o}: m {m}, weights {spec}, c0 {float(c0):.17g}")


def read(d, o, names):
    t = open(f"{o}/dd.out").read()
    v = re.search(r"xVec\s*=\s*\{([^}]*)\}", t)
    if not v:
        raise SystemExit(f"no xVec in {o}/dd.out")
    z = [Decimal(x) for x in v.group(1).replace("\n", "").split(",") if x.strip()]
    get = lambda key: (re.search(rf"^{key}\s*=\s*(\S+)", t, re.M) or [None, "?"])[1]
    spec, c0line = open(f"{o}/weights.txt").read().split("\n")[:2]
    c0 = Decimal(c0line.split()[1])
    pp, dd_ = get("objValPrimal"), get("objValDual")
    out = [f"phase {get('phase.value')}", f"iterations {get('Iteration')}", f"rel.gap {get('relative gap')}",
           f"p.feas {get('p.feas.error')}", f"d.feas {get('d.feas.error')}"]
    try:
        out += [f"objective(primal) {c0 + Decimal(pp):.17g}", f"objective(dual) {c0 + Decimal(dd_):.17g}"]
    except Exception:
        pass
    for n in names:
        c0o, co = objfile(d, n)
        if len(co) != len(z):
            raise SystemExit(f"xVec has {len(z)} entries, objective {n} {len(co)}")
        val = Decimal(c0o.numerator) / Decimal(c0o.denominator) + sum(Decimal(c.numerator) / Decimal(c.denominator) * x for c, x in zip(co, z) if c)
        out.append(f"{n} {val:.17g}")
    print(f"{o} [{spec}]: " + ", ".join(out))


if __name__ == "__main__":
    if sys.argv[1] == "prep":
        prep(sys.argv[2], sys.argv[3], sys.argv[4])
    elif sys.argv[1] == "read":
        read(sys.argv[2], sys.argv[3], sys.argv[4:] or ["x4", "x2", "K"])
    else:
        raise SystemExit(__doc__)
