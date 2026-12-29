#!/bin/bash
#SBATCH --ntasks=1 --chdir=/path/to/home/mqm_su3 --output=/path/to/home/mqm_su3/logs/%x-%j.out
# SU(3) runs, 2026-12-08: SU(3) BFSS at LEVEL, unfiltered, every relation
# family, the binary of the reported L8/L9 runs (gram_bench adbadd450ae4), SDPA-DD 1e-20, on a copy of the stage cache and
# gram.bin of /path/to/scratch/BFSS/su3/runs/L<LEVEL>-base (the source run is not written to). As the SU(2) runs' lx4.sh (same day, SU(2)):
#   1. x2 min (check against the reported value) and x4 min;
#   2. support scans of (x2, x4) and (K, x4), 8 directions, scales sx = 1e6, sy = 1: direction 6/8 is min x4 alone, 5/8 and
#      7/8 are min x4 -/+ 1e-6 x (the two ends of the minimizing set in x, if it is not one point). The touching point (x, y)
#      is the observables at SDPA-DD's primal solution.
# usage: sbatch -J su3x4L<L> -c 4 --mem=4G -t 00:30:00 --export=ALL,L=<L> su3x4.sh
set -uo pipefail
L=${L:?set L}; W=$HOME/mqm_su3; BIN=${MQM_BIN:-$W/bin/gram_bench}; TH=${SLURM_CPUS_PER_TASK:-4}
D=/path/to/scratch/BFSS/su3; SRC=$D/runs/L$L-base; R=$D/runs/L$L-x4
[ -f $SRC/gram.bin ] || { echo "no $SRC/gram.bin"; exit 3; }
mkdir -p $R/log; [ -f $R/gram.bin ] || { cp -a $SRC/cache $R/cache && cp -a $SRC/gram.bin $R/gram.bin; } || exit 4
export LANG=C MQM_PROGRESS=1 MQM_SYM_THREADS=$TH OMP_NUM_THREADS=$TH MQM_ITEM_CACHE=$D/item_cache
export MQM_SOLVE_BINARY=$W/bin/sdpa_dd MQM_SOLVE_PROBE_BINARY=$W/bin/sdpa_dd
COMMON="MQM_LOAD_GRAM=$R/gram.bin MQM_GRAM_PROJECT=1 MQM_STAGE_CACHE=$R/cache MQM_GRAM_STEP=1 MQM_SOLVE=1"
echo "start $(date) host $(hostname) level $L threads $TH binary $(md5sum < $BIN | cut -c1-12) model $(md5sum < $W/src/models/bfss.model | cut -c1-12) dir $R"
for T in x2:min x4:min; do
  t=${T/:/_}; mkdir -p $R/solve_$t
  env $COMMON MQM_PREPARE=$T MQM_SOLVE_DIR=$R/solve_$t $BIN bfss N=3 $L $TH vacuum > $R/log/$t.out 2> $R/log/$t.err
  echo "$T exit=$?: $(grep -h '^solve:' $R/log/$t.out | head -1 | cut -c1-220)"; grep -h "what()" $R/log/$t.err | head -2
done
for O in x2 kinetic_per_component; do
  rm -f $R/scan_${O}_x4.jsonl; mkdir -p $R/scan_$O
  env $COMMON MQM_PREPARE=x2:max MQM_SOLVE_DIR=$R/scan_$O MQM_SCAN=$O,x4,8,1 MQM_SCAN_SCALES=1e6,1 \
    MQM_SCAN_REFINE=0,0.002,0.03 MQM_SCAN_CACHE=$R/scan_${O}_x4.jsonl $BIN bfss N=3 $L $TH vacuum > $R/log/scan_$O.out 2> $R/log/scan_$O.err
  echo "== scan $O,x4 exit=$?"; grep -h "^scan " $R/log/scan_$O.out | cut -c1-220; grep -h "what()" $R/log/scan_$O.err | head -2
  python3 -c '
import json, sys
for l in open(sys.argv[1]):
    r = json.loads(l)
    print("  k %s/%s %-6s bound %-22s x %-22r y %r" % (r.get("k"), r.get("angles"), r.get("phase"), r.get("bound"), r.get("x"), r.get("y")))' $R/scan_${O}_x4.jsonl
done
echo "end $(date)"
