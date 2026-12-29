#!/bin/bash
# fig_refresh.sh (2026-12-07): the SU(4) peninsula figure from the scans, run on a workstation:
#   1. L10 / L11 direction results (dd/k*.json) from workstation A and cluster C (su4/fig) into results/fig_20261207/dd;
#   2. outlines (scripts/fig/penin_outline.py; levels 4-9 from results/fig_20261207/scans/L<L>.jsonl) -> figure/su4_levels.csv;
#   3. render on workstation C (Mathematica + STIXGeneral, srun 1 CPU): figure/su4_region_K.wl; here: Ghostscript to 950.4 x 475.2 pt,
#      pdftoppm check image (figure/).
# usage: bash fig_refresh.sh OUTNAME [LEVELS_DD="10 11"] [extra Mathematica assignments, e.g. 'zoom={{0.24,0.34},{0.45,0.75}};']
set -euo pipefail
OUT=${1:-su4_region_K_L11}; DDL=${2-"10 11"}; PRE=${3:-}
S=/path/to/home/Documents/BFSS/su4bfss; R=$S/results/fig_20261207; FIG=$S/figure; A=/path/to/scratch/BFSS/su4/data/fig/render
for L in $DDL; do
  mkdir -p $R/dd/L$L
  timeout 120 ssh WORKSTATION_A "cd /path/to/scratch/BFSS/su4/fig/L$L/dd 2>/dev/null && tar -cf - k*.json 2>/dev/null || true" | tar -xf - -C $R/dd/L$L 2>/dev/null || true
  timeout 120 ssh CLUSTER_C "builtin cd ~/BFSS/su4/fig/L$L/dd 2>/dev/null && tar -cf - k*.json 2>/dev/null || true" 2>/dev/null | tar -xf - -C $R/dd/L$L 2>/dev/null || true
  echo "L$L: $(ls $R/dd/L$L/*.json 2>/dev/null | wc -l) directions"
done
args=(--region=4)
for L in 4 5 6 7 8 9; do args+=("$L=$R/scans/L$L.jsonl"); done
for L in $DDL; do n=$(ls $R/dd/L$L/*.json 2>/dev/null | wc -l); if [ "$n" -gt 0 ]; then args+=("$L=$(ls $R/dd/L$L/*.json | paste -sd,)"); fi; done
python3 $S/scripts/fig/penin_outline.py $FIG/su4_levels.csv 0,1.4,0,1.2 "${args[@]}"
ssh WORKSTATION_C "mkdir -p $A"
scp -q $FIG/su4_region_K.wl $FIG/su4_levels.csv WORKSTATION_C:$A/
ssh WORKSTATION_C "cd $A && rm -f $OUT.pdf $OUT.png && srun -c 1 --mem=4G -t 0:10:00 wolframscript -code '$PRE outName = \"$OUT\"; Get[\"$A/su4_region_K.wl\"]' 2>&1 | grep -v WolframScript.conf; test -s $OUT.pdf"
scp -q WORKSTATION_C:$A/$OUT.pdf $FIG/$OUT.raw.pdf; scp -q WORKSTATION_C:$A/$OUT.png $FIG/
ssh WORKSTATION_C "ps -u USERNAME -o pid,etime,args | grep -c '[W]olframKernel' || true"
# Ghostscript here (the other machine's gs can only read the home folder): the page to 950.4 x 475.2 pt as the original
cd $FIG && gs -q -o $OUT.pdf -sDEVICE=pdfwrite -dDEVICEWIDTHPOINTS=950.4 -dDEVICEHEIGHTPOINTS=475.2 -dFIXEDMEDIA -dPDFFitPage $OUT.raw.pdf \
  && rm -f $OUT.raw.pdf && pdfinfo $OUT.pdf | grep 'Page size' && pdftoppm -r 200 -singlefile -png $OUT.pdf $OUT-pdfcheck
ls -la $FIG/$OUT.pdf $FIG/$OUT.png $FIG/$OUT-pdfcheck.png
