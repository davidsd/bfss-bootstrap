#!/bin/bash
# (5: 2026-12-02 night: the reducer defaults to kfr2w5.py (kfr2w4 + the propagate step in threads + earlier frees))
# (4: 2026-12-02 evening: the reducer is KFR (default kfr2w4.py) from the start, with KFR_ARGS; probes by SDPA = sdpa_dd_k9 unless set)
# (3: 2026-12-02, the threads on the largest set of THIS job's cores that lies on one package, whatever PKG says:
# for jobs that hold part of a node (preempt / shared); otherwise as the version before)
# su4kfr_step3.sh (2026-12-01; 2 = the free keys chosen by ORDER, a column order for nullmodp_perm.py from
# maxvol.py, output folder R/POST, more kfr2 arguments in KFR_ARGS, e.g. --num-max-vars 64): SU(4) level L by the SU(3) route (kfr2 v19 reductions in key coordinates,
# 256-bit affine map, kexport_hp2 + hpmap3 export, sdpa-dd k9 with live residuals), because the engine's own solve stops
# at L10 on its double-double frame ("a lineality left", the SU(3) L10 wall). Tools: su4/kfr2 (copies of su3/kfr2v19,
# hp2/hpnull2, sdpa-dd-su3/sdpa_dd_k9, ddscan/ddverify4, l12scan2.param; md5 = the SU(3) runs'). Run as an extra step of a job on
# CPU package PKG (the step must hold all the node's CPUs: srun --overlap -c 128):
#   srun --jobid=JOB --overlap --cpu-bind=none -N1 -n1 -c 128 --mem=0 ORDER=file POST=post2 KFR_ARGS=".." bash su4kfr_step3.sh PKG R [STAGES]
# R: the level's run folder with sdp_x2max.bin and cache/rows_*.bin. Output R/post (affine.npz, kfr_state.pkl, kfr.log,
# kx/ export, dd/ solves k0 = x2 max, k2 = x2 min of N = 4). Each stage is skipped when its output exists.
# STAGES: any of "aff kfr exp dd ver" (default all).
set -uo pipefail
ulimit -c 0
PKG=$1; R=$2; ST=${3:-aff kfr exp dd ver}
D=/path/to/scratch/BFSS/su4; K=$D/kfr2; O=$R/${POST:-post2}
NM=$K/nullmodp; if [ -n "${ORDER:-}" ]; then [ -s "$ORDER" ] || { echo "no order file $ORDER"; exit 3; }; export NULLMODP_ORDER=$ORDER NULLMODP_REAL=$K/nullmodp; NM=$K/nullmodp_perm.py; fi
PY=/path/to/scratch/delta_sdpb/py312/bin/python3.12
SDP=$R/sdp_x2max.bin; ROWS=$(ls $R/cache/rows_*.bin | head -1)
[ -s $SDP ] && [ -s "$ROWS" ] || { echo "missing $SDP or rows"; exit 3; }
[ $(ls $R/cache/rows_*.bin | wc -l) = 1 ] || { echo "more than one rows payload in $R/cache"; exit 3; }
ALLOWED=$(grep -m1 Cpus_allowed_list /proc/self/status | cut -f2)
read -r LIST TH < <(lscpu -p=CPU,SOCKET | grep -v '^#' | awk -F, -v a="$ALLOWED" '
  BEGIN{n=split(a,r,","); for(i=1;i<=n;i++){m=split(r[i],b,"-"); lo=b[1]; hi=(m==2?b[2]:b[1]); for(c=lo;c<=hi;c++) ok[c]=1}}
  ($1 in ok){l[$2]=(l[$2]==""?$1:l[$2]","$1); k[$2]++} END{best=-1; for(s in k) if(k[s]>best){best=k[s]; bs=s} print l[bs], best}')
A=$(grep Cpus_allowed_list /proc/self/status | cut -f2)
mkdir -p $O
echo "order ${ORDER:-default} ($( [ -n "${ORDER:-}" ] && md5sum < $ORDER | cut -c1-12 )) kfr args [${KFR_ARGS:-}] out $O"; echo "start $(date) host $(hostname) package $PKG ($TH cores) allowed [$A] run $R stages [$ST] kfr2 $(md5sum < $K/kfr2.py | cut -c1-12) sdp $(md5sum < $SDP | cut -c1-12) rows $(basename $ROWS)"
export OMP_NUM_THREADS=$TH OPENBLAS_NUM_THREADS=$TH MKL_NUM_THREADS=$TH PYTHONPATH=$K MALLOC_ARENA_MAX=4
PIN="numactl --physcpubind=$LIST"
has() { [[ " $ST " == *" $1 "* ]]; }
if has aff && [ ! -s $O/affine.npz ]; then
  $PIN /usr/bin/time -v $PY $K/kaffine.py $SDP $O/affine.npz --nullmodp $NM --hpnull $K/hpnull2 --prec 256 \
    --threads $TH > $O/kaffine.log 2> $O/kaffine.time
  echo "kaffine exit=$? $(date)"; tail -4 $O/kaffine.log | cut -c1-250; grep -hE "Elapsed|Maximum res" $O/kaffine.time
  [ -s $O/affine.npz ] || exit 4
fi
if has kfr && ! grep -q "^.*done:" $O/kfr.log 2>/dev/null; then
  $PIN /usr/bin/time -v $PY $K/${KFR:-kfr2w5.py} $SDP $ROWS $O --kentries $K/kentries --kimg $K/libkimg.so --kflint $K/libkflint.so \
    --khp $K/libkhp.so --nullmodp $NM --sdpa ${SDPA:-$K/sdpa_dd_k9} --threads $TH --save-every 1800 --timing \
    --resume ${KFR_ARGS:-} >> $O/kfr2.stdout 2>> $O/kfr2.time
  echo "kfr2 exit=$? $(date)"; grep -E "done:|NOT DECIDED|every probe|WARNING|NOTE" $O/kfr.log | tail -8 | cut -c1-300
  grep -hE "Elapsed|Maximum res" $O/kfr2.time | tail -2
  grep -q "done:" $O/kfr.log || exit 5
  $PY $K/kfr2_sizes.py $O/kfr_state.pkl 2>&1 | tail -6
fi
if has exp && [ ! -s $O/kx/blocks.map ]; then
  mkdir -p $O/kx; lfs setstripe -c 16 -S 4M $O/kx 2>/dev/null; touch $O/kx/hp_sdpa.in.wantcache
  $PIN /usr/bin/time -v $PY $K/kexport_hp2.py $O/kfr_state.pkl $O/kx --hpmap $K/hpmap --threads $TH --affine $O/affine.npz \
    > $O/kexport.log 2> $O/kexport.err
  echo "kexport exit=$? $(date)"; tail -4 $O/kexport.log | cut -c1-250; grep -hE "Elapsed|Maximum res" $O/kexport.err; ls -la $O/kx
  [ -s $O/kx/blocks.map ] && [ -s $O/kx/body.dat-s.ddcache ] || exit 6
fi
if has dd; then
  for k in 0 2; do [ -s $O/dd/k$k.json ] || PIN="$PIN" TH=$TH bash $D/scripts/su4dd_dir.sh $O/kx $O/dd 4 $k; done
fi
if has ver; then
  for k in 0 2; do
    [ -s $O/dd/k$k.verify ] || $PIN $K/ddverify4 $O/kx/body.dat-s.ddcache $O/dd/k$k.sol $O/dd/k$k.head $TH > $O/dd/k$k.verify 2>&1
    echo "-- verify k$k"; tail -6 $O/dd/k$k.verify | cut -c1-250
  done
fi
echo "end $(date)"
