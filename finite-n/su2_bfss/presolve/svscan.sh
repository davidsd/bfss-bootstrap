#!/bin/bash
#SBATCH --ntasks=1 --cpus-per-task=8 --gres=gpu:1 --chdir=/path/to/home/mqm_d6 --output=/path/to/home/mqm_d6/logs/%x-%j.out
# SU(2) runs 2026-11-28: the support scan of (x2, OBS) at L16 on the 5080, one direction after the other (svdir.py:
# the base problem is read each time, its objective line replaced in memory; one process a direction, so the card is
# empty between two).
# usage: sbatch -J name --mem=24G --time=..:00:00 svscan.sh BASE.dat-s OBJROWS.json OBS OUT.jsonl "K/N K/N ..." [EPS] [BITS] [REUSE.jsonl]
#   REUSE: another observable's jsonl; the x2-axis directions 0/1 and 1/2 are the same solve for every observable and
#   are taken from it (with its .xvec) when there.
#   the two directions 1/4 and 3/4 (the observable alone) go first: the later ones take SY from them (--sy auto).
set -u
BASE=$1; ROWS=$2; OBS=$3; OUT=$4; DIRS=$5; EPS=${6:-1e-20}; BITS=${7:-256}; REUSE=${8:-}
export PYTHONPATH=$HOME/mqm_d6/sdpb-gpu SDPB_GPU_SDPA_READ_WORKERS=${SLURM_CPUS_PER_TASK:-2} OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-2}
export SDPB_GPU_SDPA_GRAM=0
PY=$HOME/sdpb-gpu/venv/bin/python
echo "svscan start $(date) obs $OBS base $BASE out $OUT eps $EPS bits $BITS gpu $(nvidia-smi --query-gpu=name --format=csv,noheader); directions: $DIRS"
mkdir -p $(dirname $OUT)
for d in $DIRS; do
  k=${d%/*}; n=${d#*/}; sy="--sy auto"; case $d in 0/1|1/2|1/4|3/4) sy="--sy 1";; esac   # on an axis SY plays no part
  L=$(dirname $OUT)/dir_$(basename $OUT .jsonl)_${k}_${n}.log; rz=""; [ -n "$REUSE" ] && rz="--reuse $REUSE"
  echo "== $d start $(date)"
  $PY $HOME/mqm_d6/svdir.py $BASE $ROWS $OBS $k $n $OUT $sy --eps $EPS --bits $BITS $rz > $L 2>&1; rc=$?
  echo "== $d exit=$rc $(date): $(grep -E '^RESULT|already in|svdir:' $L | tail -1 | cut -c1-330)"
  [ $rc != 0 ] && tail -5 $L | cut -c1-300
done
echo "svscan end $(date): $(wc -l < $OUT) directions in $OUT"
