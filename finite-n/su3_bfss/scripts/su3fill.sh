#!/bin/bash
#SBATCH --ntasks=1 --chdir=/path/to/home/mqm_su3 --output=/path/to/home/mqm_su3/logs/%x-%j.out
# 2026-11-25: fill the item cache with SU(3) BFSS key sectors at LEVEL (engine m7+: MQM_KEYS_FILL; sectors
# in ORDER = forward|reverse, each skipped when cached or claimed by another process), no payload. Several fillers on
# different hosts split a level when their item caches are synced (keys_*.bin; a .claim file is local to its host).
# usage: sbatch -J su3F<L> -c C --mem=..G --time=.. su3fill.sh LEVEL ORDER    (env SU3_DATA, MQM_BIN)
set -u
W=$HOME/mqm_su3; L=$1; ORD=${2:-reverse}; BIN=${MQM_BIN:-$W/bin/gram_bench.m8}; TH=${SLURM_CPUS_PER_TASK:-4}
D=${SU3_DATA:-/path/to/scratch/BFSS/su3}; mkdir -p $D/item_cache $D/fill
[ -d $W/lib ] && export LD_LIBRARY_PATH=$W/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
export LANG=C MQM_PROGRESS=1 MQM_SYM_THREADS=$TH OMP_NUM_THREADS=$TH MQM_ITEM_CACHE=$D/item_cache MQM_KEYS_FILL=$ORD MQM_MAX_DRAWS_FACTOR=${MQM_MAX_DRAWS_FACTOR:-400}
echo "start $(date) host $(hostname) level $L order $ORD threads $TH binary $(md5sum < $BIN | cut -c1-12) cache $D/item_cache"
/usr/bin/time -v $BIN bfss N=3 $L $TH vacuum > $D/fill/L$L-$ORD-${SLURM_JOB_ID:-x}.out 2> $D/fill/L$L-$ORD-${SLURM_JOB_ID:-x}.err
echo "exit=$? $(date)"; grep -hE "^keys: fill|item cache filled|Elapsed|Maximum res" $D/fill/L$L-$ORD-${SLURM_JOB_ID:-x}.err | cut -c1-200
