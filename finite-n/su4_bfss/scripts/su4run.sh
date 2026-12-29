#!/bin/bash
#SBATCH --ntasks=1 --chdir=/path/to/home/BFSS/su4 --output=/path/to/home/BFSS/su4/logs/%x-%j.out
# 2026-11-30: SU(4) BFSS with the SU(3) island recipe (su3 NOTES §3-§5: what reproduced the old engine's
# SU(3) L10/L11 islands): the su3 driver su3run.sh with NC=4, the Gram in key coordinates (PROJ=0), graded recession
# probes with 80 primes (MQM_PROBE_GRADED=1 MQM_PROBE_PRIMES=80), and SDPA-DD one rung with the old engine's scan.param
# (epsilonStar 1e-7, MQM_SOLVE_PARAM). su4smoke.sh ran the driver's defaults instead (projected Gram, plain probes,
# 1e-20 ladder), which end pFEAS / pdINF at N = 3.
# SEED=DIR: copy DIR's keys_*.bin and rows_*.bin into each run's stage cache first (same level, same plan: reused).
# usage: sbatch -J su4L<L> -c C --mem=..G --time=.. su4run.sh "LEVELS" TAG ["OBJS"] ["EXTRA"]
set -u
LEVELS=${1:?levels}; TAG=${2:?tag}; OBJS=${3:-"x2:min x2:max"}
EXTRA=${4:-"MQM_PROBE_GRADED=1 MQM_PROBE_PRIMES=80 MQM_SOLVE_PARAM=$HOME/mqm_su3/old_scan.param"}
export NC=4 PROJ=${PROJ:-0} MQM_BIN=${MQM_BIN:?MQM_BIN} SU3_DATA=${SU3_DATA:-$HOME/BFSS/su4/data}
echo "su4run start $(date) host $(hostname) levels [$LEVELS] tag $TAG objectives [$OBJS] proj $PROJ extra [$EXTRA] bin $MQM_BIN data $SU3_DATA seed [${SEED:-}]"
for L in $LEVELS; do
  R=$SU3_DATA/runs/L$L-$TAG
  if [ -n "${SEED:-}" ]; then
    mkdir -p $R/cache
    for f in $SEED/keys_*.bin $SEED/rows_*.bin; do [ -f "$f" ] && cp -n "$f" $R/cache/ && echo "seeded $(basename $f)"; done
  fi
  out=$(bash $HOME/mqm_su3/su3run.sh "$L" "$TAG" "$OBJS" "$EXTRA")
  echo "$out"
  if echo "$out" | grep -qE '^== .* exit=[1-9]'; then echo "su4run: level $L failed, stopping $(date)"; exit 1; fi
done
echo "su4run end $(date)"
