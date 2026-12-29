#!/bin/bash
#SBATCH --ntasks=1 --cpus-per-task=1 --chdir=/path/to/home/mqm_su3/figure --output=/path/to/home/mqm_su3/logs/%x-%j.out
# 2026-11-29: the SU(3) region figure with the islands present in ~/mqm_su3/figure (island_L<n>.csv),
# by figure/su3_region_K.wl (one kernel, no subkernels; the script ends with CloseKernels and Exit). The PDF is then
# brought to the original's page (950.4 x 475.2 pt) by Ghostscript: a headless kernel writes it at 72/100.
# usage: sbatch -J su3fig --mem=4G -t 0:10:00 fig_pi.sh OUTNAME ['{{x0, x1}, {y0, y1}}' for the zoom panel]
out=${1:-su3_region_K_L13}; zoom=${2:-}
echo "start $(date)"; ls -la island_L*.csv su3_levels4-10_from_pdf.csv su3_region_K.wl
pre="outName=\"$out\";"; [ -n "$zoom" ] && pre="$pre zoom=$zoom;"
wolframscript -code "$pre Get[\"/path/to/home/mqm_su3/figure/su3_region_K.wl\"]" 2>&1 | grep -v "WolframScript.conf"
rc=${PIPESTATUS[0]}; echo "wolframscript exit=$rc $(date)"
[ $rc -eq 0 ] && [ -s $out.pdf ] || exit 1
mv $out.pdf $out.raw.pdf
gs -q -o $out.pdf -sDEVICE=pdfwrite -dDEVICEWIDTHPOINTS=950.4 -dDEVICEHEIGHTPOINTS=475.2 -dFIXEDMEDIA -dPDFFitPage $out.raw.pdf && rm -f $out.raw.pdf
pdfinfo $out.pdf | grep "Page size"; ls -la $out.pdf $out.png
