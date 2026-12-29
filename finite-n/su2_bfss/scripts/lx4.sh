#!/bin/bash
#SBATCH -c 4 --mem=8G -t 00:30:00
# usage: L=9; mkdir -p /path/to/scratch/su2/l${L}x4 && cp -r /path/to/scratch/su2/l8x4/models_obs /path/to/scratch/su2/l${L}x4/; sbatch -J su2-l${L}x4 --export=ALL,L=$L --chdir=/path/to/scratch/su2/l${L}x4 -o /path/to/scratch/su2/l${L}x4/%x-%j.out lx4.sh
# (generalises l8x4.sh to any level, 2026-12-08)
# SU(2) runs, 2026-12-08: SU(2) BFSS level 8, unfiltered (every relation family, as the reported L8),
# the merged engine (gram_bench.pushpi = su2_bfss/engine on GitLab) with the scan observables (models_obs/bfss.model).
#   1. x2 min (check: reported L8 x2 min 0.275177999593) and x4 min;
#   2. support scans of (x2, x4) and (K, x4), 8 directions, scales sx = 1e6, sy = 1: direction 6/8 is min x4 alone,
#      5/8 and 7/8 are min x4 -/+ 1e-6 x (the two ends of the minimizing set in x, if it is not one point). The
#      touching point (x, y) is the observables at SDPA-DD's primal solution (epsilonStar 1e-20).
set -uo pipefail
L=${L:?set L}; R=/path/to/scratch/su2/l${L}x4; BIN=/path/to/scratch/su2/engine_push/bin/gram_bench.pushpi; TH=${SLURM_CPUS_PER_TASK:-4}
mkdir -p $R/cache $R/item $R/log
export LANG=C MQM_PROGRESS=1 MQM_SYM_THREADS=$TH OMP_NUM_THREADS=$TH MQM_FLINT_THREADS=$TH
export MQM_MODELS_DIR_OVERRIDE=$R/models_obs MQM_STAGE_CACHE=$R/cache MQM_ITEM_CACHE=$R/item
export MQM_GRAM_STEP=1 MQM_GRAM_PROJECT=1 MQM_GRAM_NULLFREE=gjqh MQM_ROWS_ACCEPT_PARTIAL=0.01
export MQM_SOLVE=1 MQM_SOLVE_BINARY=$HOME/mqm_d6/bin/sdpa_dd MQM_SOLVE_PROBE_BINARY=$HOME/mqm_d6/bin/sdpa_dd
echo "start $(date) host $(hostname) level $L threads $TH binary $(md5sum < $BIN | cut -c1-12) model $(md5sum < $R/models_obs/bfss.model | cut -c1-12)"
gram() { if [ -f $R/gram_proj.bin ]; then echo "MQM_LOAD_GRAM=$R/gram_proj.bin"; else echo "MQM_SAVE_GRAM=$R/gram_proj.bin"; fi; }
elim() { if [ -f $R/elim.bin ]; then echo "MQM_LOAD_ELIM=$R/elim.bin"; else echo "MQM_SAVE_ELIM=$R/elim.bin"; fi; }
for T in x2:min x4:min; do
  t=${T/:/_}; mkdir -p $R/solve_$t
  env $(gram) $(elim) MQM_PREPARE=$T MQM_SOLVE_DIR=$R/solve_$t $BIN bfss N=2 $L $TH vacuum > $R/log/$t.out 2> $R/log/$t.err
  echo "$T exit=$?: $(grep -h '^solve:' $R/log/$t.out | head -1 | cut -c1-200)"; grep -h "what()" $R/log/$t.err | head -2
done
for O in x2 kinetic_per_component; do
  rm -f $R/scan_${O}_x4.jsonl; mkdir -p $R/scan_$O
  env $(gram) $(elim) MQM_PREPARE=x2:max MQM_SOLVE_DIR=$R/scan_$O MQM_SCAN=$O,x4,8,1 MQM_SCAN_SCALES=1e6,1 \
    MQM_SCAN_REFINE=0,0.002,0.03 MQM_SCAN_CACHE=$R/scan_${O}_x4.jsonl $BIN bfss N=2 $L $TH vacuum > $R/log/scan_$O.out 2> $R/log/scan_$O.err
  echo "== scan $O,x4 exit=$?"; grep -h "^scan " $R/log/scan_$O.out | cut -c1-200; grep -h "what()" $R/log/scan_$O.err | head -2
  python3 -c '
import json, sys
for l in open(sys.argv[1]):
    r = json.loads(l)
    print("  k %s/%s %-6s bound %-22s x %-22r y %r" % (r["k"], r["angles"], r["phase"], r["bound"], r["x"], r["y"]))' $R/scan_${O}_x4.jsonl
done
echo "end $(date)"
