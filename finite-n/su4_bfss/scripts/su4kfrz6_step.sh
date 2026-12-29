#!/bin/bash
# (6: 2026-12-02 night: defaults kfr2w5.py and libkhp5.so (contiguous LU panels and limbs, compaction in bands); the export and solves by su4kfr_step5.sh)
# (5: 2026-12-02 evening: the basis library is KHP, default libkhp2.so = khp2.c, the LU in cache-sized tiles)
# (4: 2026-12-02 evening: the reducer kfr2w4.py by default, the probes solved by SDPA = the threaded sdpa_dd_k9 unless SDPA is set)
# (3: 2026-12-02, the threads on the largest set of THIS job's cores that lies on one package, whatever PKG says:
# for jobs that hold part of a node (preempt / shared); otherwise as the version before)
# su4kfrz3_step.sh (2026-12-01; 2: KFR = the reducer's file in kfr2/, default kfr2w2.py): ${KFR:-kfr2w5.py} (kfr2 v19 + --max-weight + --zero-diag + the diagonal histogram)
# resumed from a copy of R/SRC in R/DST with ARGS (e.g. --grades 8 --zero-diag 1e-4): the probe at 2g >= 8 of SU(4)
# L10/L11 with a larger zero-row rule; then, when a direction was accepted (STAGES given), the export and solves.
#   srun --jobid=JOB --overlap --cpu-bind=none -N1 -n1 -c 128 --mem=0 ORDER=file bash su4kfrz3_step.sh PKG R SRC DST "ARGS" ["exp dd ver"]
set -uo pipefail
ulimit -c 0
PKG=$1; R=$2; SRC=$3; DST=$4; ARGS=$5; ST=${6:-}
D=/path/to/scratch/BFSS/su4; K=$D/kfr2; O=$R/$DST
PY=/path/to/scratch/delta_sdpb/py312/bin/python3.12
SDP=$R/sdp_x2max.bin; ROWS=$(ls $R/cache/rows_*.bin | head -1)
[ -s $R/$SRC/kfr_state.pkl ] && [ -s "${ORDER:-}" ] || { echo "missing state or ORDER"; exit 3; }
export NULLMODP_ORDER=$ORDER NULLMODP_REAL=$K/nullmodp
ALLOWED=$(grep -m1 Cpus_allowed_list /proc/self/status | cut -f2)
read -r LIST TH < <(lscpu -p=CPU,SOCKET | grep -v '^#' | awk -F, -v a="$ALLOWED" '
  BEGIN{n=split(a,r,","); for(i=1;i<=n;i++){m=split(r[i],b,"-"); lo=b[1]; hi=(m==2?b[2]:b[1]); for(c=lo;c<=hi;c++) ok[c]=1}}
  ($1 in ok){l[$2]=(l[$2]==""?$1:l[$2]","$1); k[$2]++} END{best=-1; for(s in k) if(k[s]>best){best=k[s]; bs=s} print l[bs], best}')
if [ ! -s $O/kfr_state.pkl ]; then
  mkdir -p $O
  for f in $R/$SRC/*; do b=$(basename $f); case $b in kx|dd|nf*|ddlam*|probe*|kfr.log|kfr_src.log|kfr2.stdout|kfr2.time|kexport.*|kaffine.*) ;; *) cp -p $f $O/ ;; esac; done
  cp -p $R/$SRC/kfr.log $O/kfr_src.log
fi
echo "start $(date) host $(hostname) package $PKG ($TH cores) run $R from $SRC to $DST args [$ARGS] kfr ${KFR:-kfr2w5.py} $(md5sum < $K/${KFR:-kfr2w5.py} | cut -c1-12) order $(md5sum < $ORDER | cut -c1-12)"
export OMP_NUM_THREADS=$TH OPENBLAS_NUM_THREADS=$TH MKL_NUM_THREADS=$TH PYTHONPATH=$K MALLOC_ARENA_MAX=4
numactl --physcpubind=$LIST /usr/bin/time -v $PY $K/${KFR:-kfr2w5.py} $SDP $ROWS $O --kentries $K/kentries --kimg $K/libkimg.so --kflint $K/libkflint.so \
  --khp ${KHP:-$K/libkhp5.so} --nullmodp $K/nullmodp_perm.py --sdpa ${SDPA:-$K/sdpa_dd_k9} --threads $TH --save-every 600 --timing \
  --resume $ARGS >> $O/kfr2.stdout 2>> $O/kfr2.time
echo "kfr exit=$? $(date)"; grep -E "accepted|done:|NOT DECIDED|histogram|zero diagonal|not exactly|none \(" $O/kfr.log | tail -14 | cut -c1-330
grep -hE "Elapsed|Maximum res" $O/kfr2.time | tail -2
if [ -n "$ST" ] && grep -q "accepted" $O/kfr.log; then POST=$DST bash $D/scripts/su4kfr_step5.sh $PKG $R "$ST"; fi
echo "end $(date)"
