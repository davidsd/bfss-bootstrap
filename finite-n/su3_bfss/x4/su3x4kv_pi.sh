#!/bin/bash
#SBATCH --ntasks=1 --chdir=/path/to/home/mqm_su3 --output=/path/to/home/mqm_su3/logs/%x-%j.out
# SU(3) runs, 2026-12-08: the min-x4 problem on the reported
# kfr-pipeline export of LEVEL (runs/L<L>-gr/kv: kfr state + kaffine's map + kexport_hp --affine, the export of the
# L10/L11 islands). 1. kobj_extra.py: objective_x4.txt from the same map and columns (checked by reproducing
# objective_x/y.txt character for character); 2. SDPA-DD (the fork's binary, as the L11 precision test 8059) on
# min x4 and on min x4 -/+ 1e-6 x2, min x4 -/+ 1e-6 K (the ends of the minimising set, as at L9), two solves at a time;
# 3. x4, x2, K at each primal solution (x4solve.py read).
# usage: sbatch -J su3x4kvL<L> -c 16 --mem=24G -t 2:00:00 --export=ALL,L=<L>,ST=<kfr_state.pkl>,AFF=<affine.npz> su3x4kv_pi.sh
set -uo pipefail
L=${L:?}; ST=${ST:?}; AFF=${AFF:?}; W=$HOME/mqm_su3; D=/path/to/scratch/BFSS/su3/runs/L$L-gr/kv; O=/path/to/scratch/BFSS/su3/runs/L$L-gr/x4
PY=$HOME/sdpb-gpu/venv/bin/python; TH=8; P=$O/x4.param
mkdir -p $O
echo "start $(date) host $(hostname) level $L export $D state $ST affine $AFF"
[ -f $D/objective_x4.txt ] || PYTHONPATH=$W/pylib $PY $W/kobj_extra.py $ST $AFF $D x4 "4:1/4374,5:-1/2187,6:-5/4374" || exit 3
cat > $P <<'EOF'
300  unsigned int maxIteration
1.000000e-20  double 0.0 < epsilonStar
1.000000e+04  double 0.0 < lambdaStar
2.000000e+00  double 1.0 < omegaStar
-1.000000e+05  double lowerBound
1.000000e+05  double upperBound
1.000000e-01  double 0.0 <= betaStar < 1.0
3.000000e-01  double 0.0 <= betaBar < 1.0, betaStar <= betaBar
9.000000e-01  double 0.0 < gammaStar < 1.0
1.000000e-30  double 0.0 < epsilonDash
EOF
solve() {  # TAG WEIGHTS
  local o=$O/$1; mkdir -p $o
  $PY $W/x4solve.py prep $D $o "$2" > $o/prep.txt || { echo "$1 prep failed"; return; }
  OMP_NUM_THREADS=$TH /usr/bin/time -v $HOME/.local/bin/sdpa_dd -ds $o/problem.dat-s -o $o/dd.out -p $P > $o/dd.stdout 2> $o/dd.err
  echo "$1 exit=$? $(grep -E 'Elapsed' $o/dd.err | sed 's/.*: //')"
  rm -f $o/problem.dat-s
}
solve min "x4:1" & solve x2m "x4:1,x2:1/1000000" & wait
solve x2p "x4:1,x2:-1/1000000" & solve Km "x4:1,K:1/1000000" & wait
solve Kp "x4:1,K:-1/1000000"
for t in min x2m x2p Km Kp; do $PY $W/x4solve.py read $D $O/$t x4 x2 K; done
echo "end $(date)"
