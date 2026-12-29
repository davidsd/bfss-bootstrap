#!/bin/bash
#SBATCH --ntasks=1 --chdir=/path/to/scratch/BFSS/su4 --output=/path/to/scratch/BFSS/su4/logs/%x-%j.out
# su4figtip1.sh (2026-12-07): the x2-min point (x2*, K*) of levels 5-9 at the engine's default precision
# (ladder from epsilonStar 1e-20, no MQM_SOLVE_PARAM; the figure scans used the old scan.param, 1e-7): three directions,
# 180 degrees and 180 -+ 0.001 degrees (MQM_SCAN 360000 angles, k = 179999, 180000, 180001). By convexity the x2-min
# point lies on the boundary between the touching points of 179.999 (just above) and 180.001 (just below).
# Same stage caches and gram.bin as su4figscan1.sh. Output data/fig/L<L>-n26/scan_tip.jsonl.
# usage: sbatch -J su4tip -c 6 --mem=40G -t 1:00:00 su4figtip1.sh "LEVELS"
set -u
LEVELS=${1:-"5 6 7 8 9"}
W=$HOME/mqm_su3; D=/path/to/scratch/BFSS/su4/data; BIN=/path/to/scratch/BFSS/su4/bin/gram_bench.n26; TH=${SLURM_CPUS_PER_TASK:-6}
export LANG=C MQM_PROGRESS=1 MQM_SYM_THREADS=$TH OMP_NUM_THREADS=$TH MQM_ITEM_CACHE=$D/fig/item_cache
export MQM_SOLVE_BINARY=$W/bin/sdpa_dd MQM_SOLVE_PROBE_BINARY=$W/bin/sdpa_dd
echo "start $(date) host $(hostname) levels [$LEVELS] threads $TH binary $(md5sum < $BIN | cut -c1-12)"
for L in $LEVELS; do
  R=$D/fig/L$L-n26; mkdir -p $R/tip
  env MQM_PROBE_GRADED=1 MQM_PROBE_PRIMES=80 MQM_LOAD_GRAM=$R/gram.bin MQM_STAGE_CACHE=$R/cache MQM_GRAM_STEP=1 \
    MQM_PREPARE=x2:max MQM_SOLVE=1 MQM_SOLVE_DIR=$R/tip MQM_SCAN=x2,kinetic_per_component,360000,3 MQM_SCAN_SCALES=1,1 \
    MQM_SCAN_KS=179999,180000,180001 MQM_SCAN_CACHE=$R/scan_tip.jsonl \
    /usr/bin/time -v $BIN bfss N=4 $L $TH vacuum > $R/tip.out 2> $R/tip.err
  echo "== L$L exit=$? $(date)"
  grep -h "^scan " $R/tip.out | cut -c1-200; grep -hE "what\(\)|Elapsed" $R/tip.err | head -3
  cat $R/scan_tip.jsonl
done
echo "end $(date)"
