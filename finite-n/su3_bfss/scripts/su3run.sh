#!/bin/bash
#SBATCH --ntasks=1 --chdir=/path/to/home/mqm_su3 --output=/path/to/home/mqm_su3/logs/%x-%j.out
# 2026-11-24: SU(3) BFSS vacuum (model bfss N=3, unfiltered, every relation family) at LEVEL with Kabir's
# mqm_bootstrap: keys and rows into a stage cache (one per run dir; the item cache /path/to/scratch/BFSS/su3/item_cache is shared),
# elimination before the Gram (projected Gram), the Gram saved by the first objective and read by the others, prepare,
# the random-rank test, the solve's reductions, SDPA-DD and the exact SDP (problem_exact.dat-s, 60 digits, for GPU SDPB).
# usage: sbatch -J su3L<L> -c C --mem=..G --time=.. su3run.sh LEVEL TAG "OBS:SENSE ..." ["ENV=.. ENV=.."]
# DIGITS=D in the environment: the exact export problem_exact.dat-s at D digits (default 60).
# NC=2 in the environment: the SU(2) model instead (bfss N=2; the cross-test with the SU(2) runs, 2026-11-24).
# PROJ=0 in the environment: the Gram in key coordinates (no projection onto the free keys; SU(3) L10: the projected Gram
# carries the elimination's 2,544-bit coefficients, 6.1 GB, and the solve ran out of 44 GB reading it)
set -u
W=$HOME/mqm_su3; L=$1; TAG=$2; OBJS=${3:-"x2:min x2:max"}; EXTRA=${4:-}
BIN=${MQM_BIN:-$W/bin/gram_bench}; TH=${SLURM_CPUS_PER_TASK:-4}
D=${SU3_DATA:-/path/to/scratch/BFSS/su3}; R=$D/runs/L$L-$TAG; mkdir -p $R/cache $D/item_cache
export LANG=C MQM_PROGRESS=1 MQM_SYM_THREADS=$TH OMP_NUM_THREADS=$TH MQM_ITEM_CACHE=$D/item_cache
export MQM_SOLVE_BINARY=$W/bin/sdpa_dd MQM_SOLVE_PROBE_BINARY=$W/bin/sdpa_dd
[ -d $W/lib ] && export LD_LIBRARY_PATH=$W/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}  # workstation C: FLINT copy
NC=${NC:-3}
echo "start $(date) host $(hostname) N $NC level $L tag $TAG threads $TH binary $(md5sum < $BIN | cut -c1-12) extra [$EXTRA] proj ${PROJ:-1} dir $R"
first=1; PJ=""; [ "${PROJ:-1}" = 1 ] && PJ="MQM_GRAM_PROJECT=1"
for OBJ in $OBJS; do
  T=${OBJ/:/_}; mkdir -p $R/solve_$T
  if [ $first = 1 ] && [ ! -f $R/gram.bin ]; then G="MQM_SAVE_GRAM=$R/gram.bin"; else G="MQM_LOAD_GRAM=$R/gram.bin"; fi
  env $EXTRA $G $PJ MQM_STAGE_CACHE=$R/cache MQM_GRAM_STEP=1 MQM_PREPARE=$OBJ MQM_SOLVE=1 MQM_SOLVE_DIR=$R/solve_$T \
    MQM_SOLVE_EXACT_DIGITS=${DIGITS:-60} MQM_SOLVE_RANDOM_RANK=1 /usr/bin/time -v $BIN bfss N=$NC $L $TH vacuum > $R/$T.out 2> $R/$T.err
  echo "== $OBJ exit=$? $(date)"
  grep -hE "^keys: [0-9]|^rows: [0-9]+ (sectors read|multiplier spaces|rows evaluated)|elimination before|^gram: |random rank|reduce:" $R/$T.err | cut -c1-240
  grep -hE "gram step|gram \(TEMP|^prepare|^elimination|^solve" $R/$T.out | cut -c1-330
  grep -hE "Elapsed|Maximum res" $R/$T.err
  first=0
done
echo "end $(date)"
