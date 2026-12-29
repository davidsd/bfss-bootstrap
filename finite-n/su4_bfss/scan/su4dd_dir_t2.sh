#!/bin/bash
# su4dd_dir_t2.sh (2026-12-07; cluster C copy, /usr/bin/time only where present (not on the compute nodes: t.sh exit 127) of cluster A su4dd_dir.sh md5 516f3b4d, logic unchanged: paths, python3, the export head from KX/head4.txt instead of problem_exact.dat-s). Original header:
# su4dd_dir.sh (2026-12-01): one direction of an export by sdpa-dd k9 (adapted from the SU(3) runs' ddl12e_exp.sb:
# live residuals SDPA_EPSDASH_MAT=1e-30 / VEC=1e-8, l12scan2.param, cold start). Direction k of N: max a x + b y,
# (a, b) = (cos, sin)(2 pi k / N), the axes exact; x = x2, y = kinetic_per_component (kfr2's defaults). With N = 4:
# k = 0 gives x2 max = h, k = 2 gives x2 min = -h, h = a c0x + b c0y - objValDual (the dual side).
# usage: PIN="numactl --physcpubind=..." TH=64 bash su4dd_dir.sh KX OUT N K [PARAM]
set -u
KX=$1; OUT=$2; N=$3; K=$4
D=/path/to/home/BFSS/su4/fig; P=${5:-$D/bin/l12scan2.param}; BIN=$D/bin/sdpa_dd_k9
PY=/usr/bin/python3
mkdir -p $OUT; W=$OUT/k$K.work; mkdir -p $W
[ -s $KX/body.dat-s.ddcache ] && [ -s $KX/objective_x.txt ] && [ -s $KX/objective_y.txt ] && [ -s $KX/head4.txt ] || { echo "missing inputs in $KX"; exit 3; }
OPENBLAS_NUM_THREADS=1 $PY - "$KX" "$W" "$N" "$K" <<'PY'
import math, sys
from fractions import Fraction
from decimal import Decimal, getcontext
getcontext().prec = 40
kx, w, N, k = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
t = 2 * math.pi * k / N
a, b = Fraction(math.cos(t)).limit_denominator(10 ** 15), Fraction(math.sin(t)).limit_denominator(10 ** 15)
if k % (N // 4) == 0 and N % 4 == 0:
    a, b = [(1, 0), (0, 1), (-1, 0), (0, -1)][k // (N // 4)]
    a, b = Fraction(a), Fraction(b)
def obj(p):
    L = [l.strip() for l in open(p) if l.strip()]
    return Fraction(L[0].split()[1]), [Fraction(x) for x in L[1].split()]
c0x, cx = obj(kx + "/objective_x.txt"); c0y, cy = obj(kx + "/objective_y.txt")
fmt = lambda q: format(Decimal(q.numerator) / Decimal(q.denominator), ".30e")
with open(kx + "/head4.txt") as f:
    head = [f.readline() for _ in range(4)]
with open(w + "/head.dat-s", "w") as h:
    h.writelines(head)
    h.write(" ".join(fmt(-(a * x + b * y)) for x, y in zip(cx, cy)) + "\n")
open(w + "/dir.txt", "w").write(f"{fmt(a)} {fmt(b)} {fmt(a * c0x + b * c0y)} {fmt(c0x)} {fmt(c0y)}\n")
open(w + "/cx.txt", "w").write(" ".join(fmt(x) for x in cx) + "\n" + " ".join(fmt(y) for y in cy) + "\n")
PY
export OMP_NUM_THREADS=$TH OMP_PROC_BIND=true OMP_PLACES=cores SDPA_PRINT_TIME=1
export SDPA_DATA_CACHE=$KX/body.dat-s.ddcache SDPA_DDK_PRIV_MB=1024 SDPA_SOL_DUMP=$OUT/k$K.sol
export SDPA_EPSDASH_MAT=1e-30 SDPA_EPSDASH_VEC=1e-8
unset SDPA_INIT_SOL
echo "dd start $(date) direction $K of $N export $KX cache $(stat -c %s $KX/body.dat-s.ddcache) threads $TH param $P"
s=$(date +%s)
TV=""; [ -x /usr/bin/time ] && TV="/usr/bin/time -v"
$TV $PIN $BIN -ds $W/head.dat-s -o $W/dd.out -p $P > $OUT/k$K.log 2> $W/dd.err
rc=$?; el=$(( $(date +%s) - s ))
echo "sdpa exit=$rc after $el s"
grep -E "^phase.value|Iteration =|^relative gap|^objValPrimal|^objValDual|^p.feas.error|^d.feas.error|main loop time|read time" $W/dd.out
grep -E "Maximum res|Elapsed" $W/dd.err
OPENBLAS_NUM_THREADS=1 $PY - "$W" "$OUT" "$N" "$K" "$el" "$rc" <<'PY'
import json, os, re, sys
from decimal import Decimal, getcontext
getcontext().prec = 40
w, out, N, k, el, rc = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
t = open(w + "/dd.out").read()
g = lambda name: re.search(name + r"\s*=\s*(\S+)", t).group(1)
a, b, c0, c0x, c0y = (Decimal(x) for x in open(w + "/dir.txt").read().split())
xs = t.split("xVec =")[1].split("}")[0].replace("{", "").replace("\n", "").split(",")
xv = [Decimal(q) for q in xs if q.strip()]
cx, cy = ([Decimal(q) for q in l.split()] for l in open(w + "/cx.txt").read().strip().split("\n"))
px = c0x + sum(c * v for c, v in zip(cx, xv)); py = c0y + sum(c * v for c, v in zip(cy, xv))
rec = {"N": N, "k": k, "a": str(a), "b": str(b), "phase": g("phase.value"), "iterations": int(g("Iteration")),
       "relative_gap": float(g("relative gap")), "p_feas_error": float(g("p.feas.error")), "d_feas_error": float(g("d.feas.error")),
       "h": str(c0 - Decimal(g("objValDual"))), "h_primal": str(c0 - Decimal(g("objValPrimal"))),
       "x": str(px), "y": str(py), "seconds": el, "exit": rc, "solver": "sdpa-dd k9 (su3 copy)", "start": "cold",
       "eps_mat": os.environ.get("SDPA_EPSDASH_MAT"), "eps_vec": os.environ.get("SDPA_EPSDASH_VEC")}
open(out + f"/k{k}.xvec", "w").write(" ".join(xs) + "\n")
open(out + f"/k{k}.json", "w").write(json.dumps(rec) + "\n")
print(json.dumps(rec))
PY
mv $W/dd.out $OUT/k$K.result 2>/dev/null; cp -p $W/dd.err $OUT/k$K.times 2>/dev/null; cp -p $W/head.dat-s $OUT/k$K.head 2>/dev/null; rm -rf $W
