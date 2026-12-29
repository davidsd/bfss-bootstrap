#!/bin/bash
#SBATCH --ntasks=1 --chdir=/path/to/scratch/BFSS/su4 --output=/path/to/scratch/BFSS/su4/logs/%x-%j.out
# su4figscan1.sh (2026-12-07): the SU(4) peninsula figure, levels 4-9: the engine's support scan of
# (x2, kinetic_per_component) (MQM_SCAN, the SU(2) runs' recipe for its figures: uniform directions, then adaptive refinement
# inside the figure's window), engine n26 (the valid build), the same solve settings as the n26 x2-min runs
# (graded probes, 80 primes, the old engine's scan.param). L5-L9: stage caches and gram.bin copied from workstation D
# data26/runs (md5 checked); L4 computed here. Output per level: data/fig/L<L>-n26/scan_x2_K.jsonl (one JSON line a
# direction: k, angles, theta, a, b, phase, bound = max a x + b y, touching point x, y).
# usage: sbatch -J su4fig -c 6 --mem=40G -t 2:00:00 su4figscan1.sh "LEVELS" [ANGLES] [REFINE] [BOX]
set -u
LEVELS=${1:-"4 5 6 7 8 9"}; ANG=${2:-32}; REF=${3:-"5,0.002,0.02"}; BOX=${4:-"0,1.4,0,1.2"}
W=$HOME/mqm_su3; D=/path/to/scratch/BFSS/su4/data; BIN=/path/to/scratch/BFSS/su4/bin/gram_bench.n26; TH=${SLURM_CPUS_PER_TASK:-6}
export LANG=C MQM_PROGRESS=1 MQM_SYM_THREADS=$TH OMP_NUM_THREADS=$TH MQM_ITEM_CACHE=$D/fig/item_cache
export MQM_SOLVE_BINARY=$W/bin/sdpa_dd MQM_SOLVE_PROBE_BINARY=$W/bin/sdpa_dd
mkdir -p $D/fig/item_cache
echo "start $(date) host $(hostname) levels [$LEVELS] angles $ANG refine $REF box $BOX threads $TH binary $(md5sum < $BIN | cut -c1-12)"
for L in $LEVELS; do
  R=$D/fig/L$L-n26; mkdir -p $R/cache $R/scan
  if [ -f $R/gram.bin ]; then G="MQM_LOAD_GRAM=$R/gram.bin"; else G="MQM_SAVE_GRAM=$R/gram.bin"; fi
  env MQM_PROBE_GRADED=1 MQM_PROBE_PRIMES=80 MQM_SOLVE_PARAM=$W/old_scan.param $G MQM_STAGE_CACHE=$R/cache MQM_GRAM_STEP=1 \
    MQM_PREPARE=x2:max MQM_SOLVE=1 MQM_SOLVE_DIR=$R/scan MQM_SCAN=x2,kinetic_per_component,$ANG,$TH MQM_SCAN_SCALES=1,1 \
    MQM_SCAN_REFINE=$REF MQM_SCAN_REFINE_BOX=$BOX MQM_SCAN_CACHE=$R/scan_x2_K.jsonl \
    /usr/bin/time -v $BIN bfss N=4 $L $TH vacuum > $R/scan.out 2> $R/scan.err
  rc=$?
  echo "== L$L exit=$rc $(date)"
  grep -h "^scan " $R/scan.out | cut -c1-240
  grep -hE "what\(\)|Elapsed|Maximum res" $R/scan.err | head -4
  echo "   $(wc -l < $R/scan_x2_K.jsonl) directions; phases: $(grep -o '"phase": *"[A-Za-z_]*"' $R/scan_x2_K.jsonl | sort | uniq -c | tr -s ' ' | tr '\n' ';')"
done
echo "end $(date)"
