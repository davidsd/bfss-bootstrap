#!/bin/bash
#SBATCH --ntasks=1 --cpus-per-task=8 --gres=gpu:1 --chdir=/path/to/home/mqm_d6 --output=/path/to/home/mqm_d6/logs/%x-%j.out
# SU(2) runs 2026-11-29 (svadapt3): svadapt2.sh with the settings file from SVSET (env; default ~/mqm_d6/sv_settings.env),
# for the L15 rerun at 128 bits (64-bit touching points at L15 slid along their lines, up to 7 % of the width).
# From svadapt2.sh: svadapt.sh with the x2 scale SX (env, default the L16 width) passed to svdir.py and svnext.py,
# for the L14/L15 scans with the cut (their x2 widths differ from L16's). From svadapt.sh 2026-11-28:
# the adaptive support scan of (x2, OBS) on the 5080. First the four axis directions
# (the island's box, at the full settings eps 1e-20 / 128 bits; the two on the x2 axis taken from REUSE when there),
# then directions chosen one at a time by svnext.py (the sandwich rule: where the outline can still be furthest
# from the island) until OUT.jsonl has TARGET pdOPT directions or the largest gap is below TOL.
# usage: sbatch -J name --mem=60G --time=..:00:00 svadapt.sh BASE.dat-s OBJROWS.json OBS OUT.jsonl TARGET [REUSE.jsonl] [TOL]
#   --mem=60G: the 8 reader processes of GPU SDPB need it (24G made the pool hang, 2026-11-28).
#   The refinement directions' settings come from ~/mqm_d6/sv_settings.env (EPS=..; BITS=..), read before every
#   direction, default eps 1e-12 at 128 bits. A direction that does not end pdOPT below 128 bits is solved again at
#   128 bits; two directions in a row without a pdOPT line stop the job.
set -u
SX=${SX:-8.34337840e-07}
BASE=$1; ROWS=$2; OBS=$3; OUT=$4; TARGET=$5; REUSE=${6:-}; TOL=${7:-0}
export PYTHONPATH=$HOME/mqm_d6/sdpb-gpu SDPB_GPU_SDPA_READ_WORKERS=${SLURM_CPUS_PER_TASK:-2} OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-2}
export SDPB_GPU_SDPA_GRAM=0
PY=$HOME/sdpb-gpu/venv/bin/python; SV=$HOME/mqm_d6; SET=${SVSET:-$SV/sv_settings.env}
D=$(dirname $OUT); T=$(basename $OUT .jsonl); mkdir -p $D
echo "svadapt3 start $(date) set $SET ($(tr "\n" " " < $SET)) sx $SX obs $OBS base $BASE out $OUT target $TARGET tol $TOL reuse ${REUSE:-none} gpu $(nvidia-smi --query-gpu=name --format=csv,noheader)"
res() { grep -E '^RESULT|already in|svdir:' $1 | tail -1 | cut -c1-330; }
for d in 1/4 3/4 0/1 1/2; do
  k=${d%/*}; n=${d#*/}; L=$D/dir_${T}_${k}_${n}.log; rz=""; [ -n "$REUSE" ] && rz="--reuse $REUSE"
  $PY $SV/svdir.py $BASE $ROWS $OBS $k $n $OUT --cache $D/cache --sx $SX --sy 1 --eps 1e-20 --bits 128 $rz > $L.new 2>&1; rc=$?
  if grep -q 'already in' $L.new; then rm -f $L.new; echo "== axis $d: already there"; else mv $L.new $L; echo "== axis $d exit=$rc $(date): $(res $L)"; fi
done
fail=0
while :; do
  EPS=1e-12; BITS=128; [ -f $SET ] && . $SET
  nx=$($PY $SV/svnext.py $OUT --sx $SX --target $TARGET --tol $TOL 2>&1); rc=$?
  set -- $nx
  if [ $rc != 0 ] || [ "${1:-}" != NEXT ]; then echo "$nx"; break; fi
  k=$2; n=$3; L=$D/dir_${T}_${k}_${n}.log
  $PY $SV/svdir.py $BASE $ROWS $OBS $k $n $OUT --cache $D/cache --sx $SX --sy auto --eps $EPS --bits $BITS > $L 2>&1; rc=$?
  echo "== $k/$n gap $4 n $5 eps $EPS bits $BITS exit=$rc $(date): $(res $L)"
  if ! grep -q '^RESULT.*: pdOPT in' $L && [ "$BITS" -lt 128 ]; then
    mv $L $L.b$BITS
    $PY $SV/svdir.py $BASE $ROWS $OBS $k $n $OUT --cache $D/cache --sx $SX --sy auto --eps $EPS --bits 128 --retry > $L 2>&1; rc=$?
    echo "== $k/$n again at 128 bits exit=$rc $(date): $(res $L)"
  fi
  if grep -q '^RESULT.*: pdOPT in' $L; then fail=0; else
    fail=$((fail+1)); tail -4 $L | cut -c1-300
    [ $fail -ge 2 ] && { echo "two directions in a row without a pdOPT line: stopping"; break; }
  fi
done
echo "svadapt end $(date): $(grep -c '"phase": "pdOPT"' $OUT) pdOPT lines in $OUT"
