#!/bin/bash
#SBATCH --ntasks=1
#SBATCH --signal=B:TERM@120
# su4keys_can3.sh (2026-12-04; = su4keys_can2.sh with build n51's checkpoints on: MQM_KEYS_CKPT=1, the
# search saved to <entry>.ckpt every MQM_KEYS_CKPT_SECONDS (default here 3600) and resumed from it when a job of the same
# sector starts again (same result as a run never stopped; any thread count). su4keys_can2.sh: + the settings line; optional settings by sbatch --export=ALL,MQM_STALL_POINTS=4 etc.: ONE key sector of SU(4) level L per
# job on workstation A, with the bundle of cluster A's binary (/path/to/scratch/BFSS/su4/bin_n48c). Fill mode: the sector's
# keys_<hash>.bin is written to the item cache when the sector is finished (nothing inside a sector is resumable).
# As su4keys_local.sh, but the process runs under `wait` (a TERM before the limit removes its claim), and rss.log holds
# THIS job's process alone (two jobs run the same binary side by side here).
# usage: sbatch -J name -c 16 --mem=..G --time=.. --chdir=.. -o LOG su4keys_can3.sh LEVEL OUT CACHE BIN "LABEL"
set -u; ulimit -c 0
L=$1; O=$2; IC=$3; BIN=$4; SEC=$5
TH=${SLURM_CPUS_PER_TASK:-4}
export LD_LIBRARY_PATH=$(dirname $BIN)/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH} LANG=C MQM_PROGRESS=1
mkdir -p $O $IC; cd $O
MF="X:7,psi:2=pivots;Pi:1,X:1,psi:6=pivots;Pi:1,X:4,psi:4=pivots;Pi:1,X:7,psi:2=pivots;Pi:2,X:2,psi:4=pivots;Pi:2,X:5,psi:2=pivots;Pi:3,X:3,psi:2=pivots;Pi:3,psi:4=pivots;Pi:4,X:1,psi:2=pivots;X:3,psi:6=pivots;X:6,psi:4=pivots;X:9,psi:2=pivots;psi:8=pivots"
for c in $IC/*/*.claim; do  # claims of processes of this host that no longer run
  [ -f "$c" ] || continue; read -r h p < "$c"
  [ "$h" = "$(hostname)" ] && ! kill -0 "$p" 2>/dev/null && { echo "claim of the dead process $p removed ($(basename $c))"; rm -f "$c"; }
done
ALLOWED=$(grep -m1 Cpus_allowed_list /proc/self/status | cut -f2)
PKG=$(lscpu -p=CPU,SOCKET | grep -v '^#' | awk -F, -v a="$ALLOWED" 'BEGIN{n=split(a,r,","); for(i=1;i<=n;i++){m=split(r[i],b,"-"); lo=b[1]; hi=(m==2?b[2]:b[1]); for(c=lo;c<=hi;c++) ok[c]=1}} ($1 in ok){k[$2]++} END{for(s in k) printf "package %s: %d cpus; ", s, k[s]}')
echo "start $(date) host $(hostname) job ${SLURM_JOB_ID:-0} level $L threads $TH mem ${SLURM_MEM_PER_NODE:-?} MB binary $(md5sum < $BIN | cut -c1-12) sector [$SEC] cpus [$ALLOWED] ($PKG) out $O cache $IC"
export MQM_KEYS_CKPT=1 MQM_KEYS_CKPT_SECONDS=${MQM_KEYS_CKPT_SECONDS:-3600}
echo "settings: $(env | grep -E "^MQM_(STALL_POINTS|TAIL_AFTER_EMPTY|TAIL_FROM_START|NO_POINTS|NO_TAIL_TRIGGER|MAX_DRAWS_FACTOR|KEYS_CKPT|KEYS_CKPT_SECONDS|FAMILY_[A-Z_]+)=" | sort | tr "\n" " ")(unset: the engine's defaults)"
env MQM_ITEM_CACHE=$IC MQM_KEYS_FILL=largest MQM_KEYS_SECTORS="$SEC" MQM_KEYS_METHOD_FOR="$MF" MQM_KEYS_PHASES=1 MQM_MAX_DRAWS_FACTOR=400 \
  MQM_SYM_THREADS=$TH OMP_NUM_THREADS=$TH /usr/bin/time -v $BIN bfss N=4 $L $TH vacuum > $O/keys.out 2> $O/keys.err &
TPID=$!
( while :; do
    G=$(pgrep -P $TPID | head -1)
    [ -n "$G" ] && echo "$(date +%s) $(date +%H:%M:%S) pid $G $(ps -p $G -o rss=,nlwp=,pcpu= | awk '{printf "rss %.2f GB thr %s cpu %s", $1/1048576, $2, $3}')"
    sleep 60
  done ) >> $O/rss.log 2>&1 &
SAMPLER=$!
finish() {
  echo "== TERM $(date): the limit is near; last lines:"; grep -hE "^pivots r=|keys: fill" $O/keys.err | tail -3 | cut -c1-420
  G=$(pgrep -P $TPID | head -1)
  [ -n "$G" ] && { kill -TERM $G; sleep 5; kill -KILL $G 2>/dev/null; for c in $IC/*/*.claim; do [ -f "$c" ] && read -r h p < "$c" && [ "$h" = "$(hostname)" ] && [ "$p" = "$G" ] && rm -f "$c" && echo "claim $(basename $c) removed"; done; }
  kill $SAMPLER 2>/dev/null; echo "end $(date)"; exit 0
}
trap finish TERM
wait $TPID; rc=$?
kill $SAMPLER 2>/dev/null
echo "== exit=$rc $(date); $(grep -hE 'Maximum res|Elapsed' $O/keys.err | tr -s ' \t' ' ' | tr '\n' ';')"
grep -hE "keys: fill: sector .* rank|pivots done|claimed elsewhere|resumed from|checkpoint NOT|what\(\)|terminate" $O/keys.err | cut -c1-420
echo "checkpoints written: $(grep -c "checkpoint written" $O/keys.err); left: $(ls $IC/*/*.ckpt 2>/dev/null | tr "\n" " ")"
echo "cache: $(ls $IC/*/ | grep -c '^keys_.*bin$') key entries, $(ls $IC/*/ | grep -c claim) claims"
echo "end $(date)"
