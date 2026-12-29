#!/bin/bash
# 2026-11-28 13:20 EST: the L12 final Gram run with engine e17 (e16 + MQM_GRAM_INNER_SECTORS), in place
# of 56106541.8 (e11). .8 held sector 42's costliest prime-2 probes on one thread each (~15 core-h each at prime 1:
# done past the job's end); e17 values sector 42's probes in chunks of tasks over all threads, costliest first, each
# probe's row written when it is done. Item cache item_cache_w (mkview_w.sh): every sector entry of item_cache_x2 linked
# (prime 1; .8's prime-2 entries of sectors 0-41), small items copied, no grampair, plus .8's sector-42 prime-2 row file
# (copied once .8 is stopped: its finished probes are read back). Sectors 44-46 at prime 2 come from the helpers
# (56106541.13, 56110690) through scratchpad/link_all2.sh. Then the later primes and the prepare:
# $R/prep_final3/sdp_x2max.bin (copied to cluster B for kfr + kexport_hp). Stage cache $R/cache6 (a copy).
# usage (login node): srun --jobid=56106541 --overlap -n1 -c64 --mem=900G bash su3gram_final3.sh [PACKAGE]
set -uo pipefail
ulimit -c 0
echo 1000 > /proc/self/oom_score_adj
D=/path/to/scratch/BFSS/su3; L=12; R=$D/runs/L$L-e7; IC=$D/item_cache_w; PK=${1:-1}
H=0f27d80c94e0e7d36875c58f51b9dc546cf6548d7b2c96d10045cb461e7d1ef9; H17=518193262a2d56e2b4abea3540e7f1ff23b63f39ee3eba557e2d4af893de7429
O=$R/prep_final3; mkdir -p $O
[ -s $IC/$H17.alias ] || echo $H > $IC/$H17.alias; echo "alias $H17 -> $(cat $IC/$H17.alias)"
[ -d $R/cache6 ] || cp -r $R/cache $R/cache6
echo "start $(date) host $(hostname) job $SLURM_JOB_ID step ${SLURM_STEP_ID:-x}"
echo "item cache: $(ls $IC/$H | grep -c '^gramsec_') sector entries, $(ls $IC/$H | grep -c '^grampair_') grampair, rows: $(ls $IC/$H | grep '^gramrow_' | tr '\n' ' ')"
T=/scratch/$USER/job_$SLURM_JOB_ID/final3_$$; mkdir -p $T/bin
cp -r $D/bin_e17/. $T/bin/ || { echo "cannot stage the bundle"; exit 5; }
BIN=$T/bin/gram_bench.e17; unset LD_LIBRARY_PATH
A=$(grep Cpus_allowed_list /proc/self/status | cut -f2)
read -r LIST N < <(lscpu -p=CPU,SOCKET | grep -v '^#' | awk -F, -v a="$A" -v pk=$PK '
  BEGIN{n=split(a,r,","); for(i=1;i<=n;i++){m=split(r[i],b,"-"); lo=b[1]; hi=(m==2?b[2]:b[1]); for(c=lo;c<=hi;c++) ok[c]=1}}
  ($1 in ok) && $2==pk {l=(l==""?$1:l","$1); k++} END{print l, k+0}')
TH=$N
echo "binary $(md5sum < $BIN | cut -c1-12); package $PK: $TH cores ($LIST)"
[ "$TH" -ge 16 ] || { echo "refusing: only $TH cores in package $PK"; exit 64; }
export LANG=C MQM_PROGRESS=1 MQM_ITEM_CACHE=$IC MQM_STAGE_CACHE=$R/cache6
numactl --physcpubind=$LIST env MQM_SYM_THREADS=$TH OMP_NUM_THREADS=$TH MQM_FLINT_THREADS=$TH MQM_GRAM_STEP=1 MQM_GRAM_RSS_NOW=1 \
  MQM_GRAM_EXACT_TIMES=1 MQM_GRAM_INNER_SECTORS=${INNER:-,42,} MQM_SAVE_GRAM=$O/gram.bin MQM_PREPARE=x2:max MQM_SAVE_SDP=$O/sdp_x2max.bin \
  /usr/bin/time -v $BIN bfss N=3 $L $TH vacuum > $O/prep.out 2> $O/prep.err
echo "prepare exit=$? $(date)"
grep -hE "gram step|^prepare" $O/prep.out | cut -c1-300
grep -hE "Elapsed|Maximum res" $O/prep.err
ls -la $O
rm -rf $T
echo "end $(date)"
