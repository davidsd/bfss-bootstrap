#!/bin/bash
#SBATCH --ntasks=1 --cpus-per-task=8 --gres=gpu:1 --chdir=/path/to/home/mqm_d6 --output=/path/to/home/mqm_d6/logs/%x-%j.out
# SU(2) runs 2026-11-28: both edges of a presolved problem with GPU SDPB on the 5080, one after the other.
# usage: sbatch -J name --mem=60G --time=12:00:00 svpair.sh DIR BITS [EPS]
#   DIR/min/problem_exact.dat-s + objective_constant.txt are there; DIR/max/problem_exact.dat-s is made from it (the
#   objective line negated) when missing; DIR/max/objective_constant.txt must be there.
set -u
D=$1; P=$2; EPS=${3:-1e-30}
echo "svpair start $(date) dir $D bits $P eps $EPS"
bash $HOME/mqm_d6/svsolve.sh $D/min $P $EPS
if [ ! -s $D/max/problem_exact.dat-s ]; then
  awk 'NR==5{ for (i = 1; i <= NF; i++) { if ($i ~ /^-/) $i = substr($i, 2); else if ($i + 0 != 0) $i = "-" $i } } { print }' $D/min/problem_exact.dat-s > $D/max/problem_exact.dat-s.tmp && mv $D/max/problem_exact.dat-s.tmp $D/max/problem_exact.dat-s
  echo "max file made: $(sed -n 5p $D/max/problem_exact.dat-s | cut -c1-80) ... against min: $(sed -n 5p $D/min/problem_exact.dat-s | cut -c1-80)"
fi
bash $HOME/mqm_d6/svsolve.sh $D/max $P $EPS
python3 - $D $P <<'PY'
import sys, re
out = {}
for s in ("min", "max"):
    d = sys.argv[1] + "/" + s
    try:
        c0 = float(open(d + "/objective_constant.txt").read().split()[1])
        t = open(d + "/sv_p%s.result" % sys.argv[2]).read()
        v = float(re.search(r"objValDual\s*=\s*(\S+)", t).group(1)); p = float(re.search(r"objValPrimal\s*=\s*(\S+)", t).group(1)); ph = re.search(r"phase.value\s*=\s*(\S+)", t).group(1)
        out[s] = (c0 + v if s == "min" else c0 - v, c0 + p if s == "min" else c0 - p, ph)
    except Exception as e:
        out[s] = (float("nan"), float("nan"), str(e)[:50])
print("x2 in [%.12f, %.12f] (dual values; primal [%.12f, %.12f]; %s, %s)" % (out["min"][0], out["max"][0], out["min"][1], out["max"][1], out["min"][2], out["max"][2]))
PY
echo "svpair end $(date)"
