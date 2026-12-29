#!/bin/bash
#SBATCH --ntasks=1 --cpus-per-task=8 --gres=gpu:1 --chdir=/path/to/home/mqm_d6 --output=/path/to/home/mqm_d6/logs/%x-%j.out
# svreplay.sh (2026-12-02): the directions of an existing support scan solved again on another problem,
# each with the settings it had (bits from its "solver" field, eps, sx, sy), so the new lines compare one to one with
# the old ones. Written for L16 without the five Gram blocks that the SU(4) runs' purity bug may have spoilt (reduced blocks
# 121-125, presolve/dropblk.sh): every line of the new scan is then a support line of a valid relaxation.
# Order: the four axis directions first (1/4, 3/4, 0/1, 1/2), then the others in the old file's order. With REUSE,
# the two x2-axis directions (0/1, 1/2) come from that file's lines and solution vectors (svdir.py --reuse). A direction
# that does not end pdOPT below 128 bits is solved again at 128 bits; two directions in a row without pdOPT stop the job.
# Directions already in OUT are skipped, so a rerun continues.
# usage: sbatch -J name --mem=56G --time=06:00:00 svreplay.sh BASE.dat-s OBJROWS.json OBS OLD.jsonl OUT.jsonl [REUSE.jsonl]
#   env RW: the GPU SDPB's parallel text readers (default 4; 8 readers needed more than 24G, 2026-11-28)
set -u
BASE=$1; ROWS=$2; OBS=$3; OLD=$4; OUT=$5; REUSE=${6:-}
export PYTHONPATH=$HOME/mqm_d6/sdpb-gpu SDPB_GPU_SDPA_READ_WORKERS=${RW:-4} OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-2}
export SDPB_GPU_SDPA_GRAM=0
PY=$HOME/sdpb-gpu/venv/bin/python; SV=$HOME/mqm_d6
D=$(dirname $OUT); T=$(basename $OUT .jsonl); mkdir -p $D
echo "svreplay start $(date) obs $OBS base $BASE old $OLD out $OUT reuse ${REUSE:-none} readers $SDPB_GPU_SDPA_READ_WORKERS gpu $(nvidia-smi --query-gpu=name --format=csv,noheader)"
mapfile -t DIRS < <(/usr/bin/python3 -c '
import json, sys
from fractions import Fraction
last = {}
for l in open(sys.argv[1]):
    if not l.strip():
        continue
    r = json.loads(l)
    if r["phase"] != "pdOPT":
        continue
    f = Fraction(int(r["k"]), int(r["angles"])) % 1
    last.pop(f, None)
    last[f] = r
axis = [Fraction(1, 4), Fraction(3, 4), Fraction(0, 1), Fraction(1, 2)]
order = [f for f in axis if f in last] + [f for f in last if f not in axis]
for f in order:
    r = last[f]
    print(r["k"], r["angles"], int(r["solver"].replace("sdpb-gpu", "")), r["eps"], repr(float(r["sx"])), repr(float(r["sy"])))
' $OLD)
echo "${#DIRS[@]} directions from $OLD"
[ ${#DIRS[@]} -gt 0 ] || { echo "no pdOPT directions in $OLD"; exit 2; }
res() { grep -E '^RESULT|already in|svdir:' $1 | tail -1 | cut -c1-330; }
fail=0
for l in "${DIRS[@]}"; do
  set -- $l; k=$1; n=$2; B=$3; E=$4; SXL=$5; SYL=$6
  L=$D/dir_${T}_${k}_${n}.log; rz=""; [ -n "$REUSE" ] && rz="--reuse $REUSE"
  $PY $SV/svdir.py $BASE $ROWS $OBS $k $n $OUT --cache $D/cache --sx $SXL --sy $SYL --eps $E --bits $B $rz > $L.new 2>&1; rc=$?
  if grep -q 'already in' $L.new; then rm -f $L.new; echo "== $k/$n: already there"; continue; fi
  mv $L.new $L
  echo "== $k/$n bits $B eps $E exit=$rc $(date): $(res $L)"
  if ! grep -q '^RESULT.*: pdOPT' $L && [ "$B" -lt 128 ]; then
    mv $L $L.b$B
    $PY $SV/svdir.py $BASE $ROWS $OBS $k $n $OUT --cache $D/cache --sx $SXL --sy $SYL --eps $E --bits 128 --retry > $L 2>&1; rc=$?
    echo "== $k/$n again at 128 bits exit=$rc $(date): $(res $L)"
  fi
  if grep -q '^RESULT.*: pdOPT' $L; then fail=0; else
    fail=$((fail+1)); tail -4 $L | cut -c1-300
    [ $fail -ge 2 ] && { echo "two directions in a row without a pdOPT line: stopping"; break; }
  fi
done
echo "svreplay end $(date): $(grep -c '"phase": "pdOPT"' $OUT) pdOPT lines in $OUT"
