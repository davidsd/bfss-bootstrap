import os
import sys, re
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "elim"))
import su2elim as S
import gmpy2
from gmpy2 import mpfr, mpz
gmpy2.get_context().precision = 600
O = sys.argv[1]; R = "/path/to/scratch/BFSS/su2/runs"
def val(t):
    if b"/" in t:
        p, q = t.split(b"/"); return mpfr(mpz(p.decode())) / mpfr(mpz(q.decode()))
    return mpfr(mpz(t.decode()))
red = {}
for line in open(O + "/red/vars.map"):
    if line.startswith("#") or not line.strip(): continue
    a = line.split(); red[int(a[0])] = int(a[1])
src = {}
for line in open(O + "/src/vars.map"):
    a = line.split(); src[int(a[0])] = (int(a[1]), int(a[2]))
sexp = {}
for line in open(O + "/red/min/problem_rs.dat-s.scales"):
    a = line.split()
    if a[0] == "var": sexp[int(a[1])] = int(a[2])
# unit row and key 1 row of the L14 map
want = {0: {}, 1: {}}
for line in S.section_lines(R + "/L14r/elim.bin", "solved"):
    a = line.rstrip(b"\n").split(b"\t")
    if len(a) == 3 and a[0].isdigit() and int(a[0]) in want: want[int(a[0])][int(a[1])] = val(a[2])
rels = {"R1": {305: "0.790462432665", 306: "-0.453379427714", 307: "1", 308: "0.023419004425", 309: "-0.168459206961", 310: "0.044957833112"},
        "R2": {261: "0.488786670469", 306: "0.017138267189", 307: "0.066489659674", 308: "0.113725013739", 309: "0.102540031535", 310: "-1"}}
for s in ("min", "max"):
    t = open(sys.argv[2 if s == "min" else 3]).read()
    w = [mpfr(x) for x in re.findall(r"[-+]?[0-9.]+(?:[eE][-+]?[0-9]+)?", t)]
    x = {}
    for j, wj in enumerate(w, 1):
        key, e = src[red[j]]
        x[key] = wj * mpfr(2) ** sexp[j] * mpfr(10) ** e
    a = want[0]; f = max(a, key=lambda k: abs(a[k]))
    x[f] = (1 - sum(a[k] * x.get(k, 0) for k in a if k != f)) / a[f]
    missing = [k for k in list(a) + list(want[1]) + [261, 305, 306, 307, 308, 309, 310] if k not in x]
    x2 = sum(want[1][k] * x.get(k, 0) for k in want[1]) / 36
    print("%s: %d variables; x2 from the keys = %s; keys not among the variables (removed by the presolve): %s" % (s, len(w), "{0:.12f}".format(x2), sorted(set(missing))))
    print("   values: " + "  ".join("k%d=%s" % (k, "{0:.6e}".format(x[k])) for k in (261, 305, 306, 307, 308, 309, 310) if k in x))
    for name, rel in rels.items():
        terms = {k: mpfr(c) * x[k] for k, c in rel.items() if k in x}
        if len(terms) < len(rel): print("   %s: a key is missing" % name); continue
        tot = sum(terms.values()); sc = max(abs(v) for v in terms.values())
        print("   %s: sum = %s, largest term %s, relative residual %s" % (name, "{0:.6e}".format(tot), "{0:.3e}".format(sc), "{0:.3e}".format(tot / sc)))
