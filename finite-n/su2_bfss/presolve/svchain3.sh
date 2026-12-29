#!/bin/bash
# SU(2) runs 2026-11-29: the L15 cut scans again (svchain2.sh's 64-bit touching points slid along their lines and the
# adaptive rule piled directions on one angle): every observable's file in OUTDIR seeded with the four axis lines of
# /path/to/scratch/su2/scan${LV}c (128 bits, eps 1e-20, checked), then svadapt3.sh with the settings file SVSET to TARGET.
# usage: svchain3.sh PREV_JOB|none LV SX OUTDIR SVSET [TARGET] [TIME]
set -eu
prev=$1; LV=$2; SX=$3; S=$4; SVSET=$5; TARGET=${6:-32}; T=${7:-02:00:00}
P=/path/to/scratch/su2/presolve/L${LV}cut; BASE=$P/min/problem_exact.dat-s; ROWS=$P/obj_rows.json; OLD=/path/to/scratch/su2/scan${LV}c
[ -s $BASE ] && [ -s $ROWS ] && [ -s $SVSET ] || { echo "missing problem, objective rows or settings"; exit 2; }
mkdir -p $S; [ -e $S/cache ] || ln -s $OLD/cache $S/cache
for o in kinetic_per_component x4 x6 x8 O6 O10 O8; do
  f=$S/scan_x2_$o.jsonl
  [ -e $f ] || /usr/bin/python3 -c "
import json, math, sys
keep = {(1, 4), (3, 4), (0, 1), (1, 2)}
for l in open(sys.argv[1]):
    if not l.strip(): continue
    r = json.loads(l); g = math.gcd(int(r['k']), int(r['angles']))
    if (int(r['k']) // g, int(r['angles']) // g) in keep and r['phase'] == 'pdOPT': sys.stdout.write(l)
" $OLD/scan_x2_$o.jsonl > $f
  echo "$o seeded with $(grep -c . $f) axis lines"
done
KJ=$S/scan_x2_kinetic_per_component.jsonl
cd ~/mqm_d6
sub() { # name script args...
  local name=$1 dep=""; shift
  [ "$prev" != none ] && dep="--dependency=afterany:$prev"
  prev=$(sbatch --parsable -J $name --mem=60G --time=$T $dep --export=ALL,SX=$SX,SVSET=$SVSET "$@")
  echo "$prev $name" | tee -a $S/jobs.txt
}
echo "# L$LV cut chain 3, sx $SX target $TARGET settings $SVSET ($(tr '\n' ' ' < $SVSET)) $(date)" >> $S/jobs.txt
for o in kinetic_per_component x4 x6 x8 O6 O10 O8; do sub sv${LV}d_$o svadapt3.sh $BASE $ROWS $o $S/scan_x2_$o.jsonl $TARGET $KJ; done
