#!/bin/bash
#SBATCH --ntasks=1 --cpus-per-task=1 --mem=4G --time=02:00:00
# dropblk.sh (2026-12-02): an SDPA sparse problem without some of its blocks (a relaxation: fewer PSD
# constraints). Used for L16 without the blocks whose Gram may mix two prescriptions (the SU(4) runs' purity finding): the
# presolved, rescaled problem's blocks FIRST..LAST (1-based, here 121-125 = the input blocks (0 2 0 2)(0,2,4,6,8); the
# (0 2 0 2)(10) and all (1 2 1 0) blocks were already removed by the presolve). Blocks after LAST are renumbered.
# usage: sbatch -J name -o LOG dropblk.sh IN OUT FIRST LAST
set -euo pipefail
IN=$1; OUT=$2; A=$3; B=$4; N=$(( B - A + 1 ))
echo "dropblk start $(date) in $IN ($(stat -c %s $IN) bytes) blocks $A-$B out $OUT"
awk -v a=$A -v b=$B -v n=$N '
  NR==1 {print; next}
  NR==2 {print; next}
  NR==3 {nb=$1; print nb-n; next}
  NR==4 {s=""; k=0; for (i=1; i<=NF; i++) if (i<a || i>b) {s = s (k++ ? " " : "") $i}; print s; if (NF != nb) {print "block count mismatch " NF " " nb > "/dev/stderr"; exit 3}; next}
  NR==5 {print; next}
  { blk = $2 + 0; if (blk >= a && blk <= b) {dropped++; next}; if (blk > b) $2 = blk - n; print; kept++ }
  END {print "entries kept " kept ", dropped " dropped > "/dev/stderr"}' $IN > $OUT.tmp
mv $OUT.tmp $OUT
echo "header: $(sed -n 2,3p $OUT | tr '\n' ' ') sizes $(sed -n 4p $OUT | wc -w)"
echo "dropblk end $(date) $(stat -c %s $OUT) bytes"
