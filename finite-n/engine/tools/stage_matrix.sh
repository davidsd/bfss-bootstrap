#!/bin/sh
# Stage regression matrix: a test run after major implementation work, to rule out regressions. Run it after every
# merge or hot-path change, before the commit
# that claims the numbers, on a quiet machine (note the load lines), and compare with the last accepted matrix.
#
# Every model x level with an old record, fresh processes (plan -> characters -> keys -> rows -> elimination in a new
# process, no caches) at the old record's thread count; small cells min of 3, large cells one run; every process tree
# under an RSS cap and a wall cap. Stages: plan+characters and keys (keys_bench), rows+elimination (rows_bench), units
# (units_bench), Gram (gram_bench), each against the old stage it replaces (units: old's catalog alone; Gram: old's gram
# stage alone; both from tools/old_step5_stages.tsv, at old's workers). The Gram cells read the keys and rows from a saved
# rows payload per cell (rows_dir below, gram_census MQM_SAVE_ROWS) when one exists: the Gram stage itself runs fresh.
# old = reference/<model>/stages.tsv (`characters` = old foundation, `keys`, `rows`) and, for the large cells, the old
# records cited in HANDOVER §3 (SU(2) L10/L12, SU(3) L10). Models without an old record (sym_qm) are timed
# against the baseline only.
#
# Usage: tools/stage_matrix.sh [--quick] [--gram] [RUN_DIR [BASELINE_TSV]]
#   --quick       skip the large cells (SU(2) L10/L12/L13, SU(3) L10, sym_qm L8)
#   --gram        the Gram cells only (the same cells, threads and old values as the full matrix)
#   RUN_DIR       default /private/tmp/generic_lattice_bootstrap/mqm_runs/matrix_<date>_<commit> (never in the repository)
#   BASELINE_TSV  a previous matrix.tsv; default: the newest file in ~/Documents/mqm_bootstrap_data/records/stage_matrix
# Writes RUN_DIR/matrix.tsv (one row per cell), RUN_DIR/summary.txt (cells slower than old; cells slower than the
# baseline by more than 10 % and 5 ms), and copies matrix.tsv to records/stage_matrix/<date>_<commit>.tsv.
# Builds nothing: run `cmake --build build -j` first. The binaries are copied into RUN_DIR before the first run.
set -u
here=$(cd "$(dirname "$0")/.." && pwd -P)
quick=0
gram_only=0
solve_only=0
[ "${1:-}" = "--quick" ] && { quick=1; shift; }
[ "${1:-}" = "--gram" ] && { gram_only=1; shift; }
[ "${1:-}" = "--solve" ] && { solve_only=1; gram_only=1; shift; }  # the post-Gram cells only (prepare, reduce, solve)
rows_dir=${MQM_MATRIX_ROWS:-$HOME/Documents/mqm_bootstrap_data/records/rows_payloads_20261007}
commit=$(git -C "$here" rev-parse --short HEAD)
dirty=$(git -C "$here" status --porcelain --untracked-files=no | head -1)
[ -n "$dirty" ] && commit="$commit+dirty"
stamp=$(date +%Y%m%d_%H%M)
tag=matrix; [ $gram_only -eq 1 ] && tag=matrix_gram; [ $solve_only -eq 1 ] && tag=matrix_solve
run=${1:-/private/tmp/generic_lattice_bootstrap/mqm_runs/${tag}_${stamp}_${commit}}
records=$HOME/Documents/mqm_bootstrap_data/records/stage_matrix
base=${2:-$(ls -t "$records"/*.tsv 2>/dev/null | head -1)}
cap_kb=${MQM_MATRIX_CAP_KB:-6291456}
R=$here/reference
mkdir -p "$run" "$records"
cp "$here/build/tests/unit/keys/keys_bench" "$run/keys_bench" || exit 2
cp "$here/build/tests/unit/rows/rows_bench" "$run/rows_bench" || exit 2
cp "$here/build/tests/unit/units/units_bench" "$run/units_bench" || exit 2
cp "$here/build/tests/unit/units/gram_bench" "$run/gram_bench" || exit 2
cd "$run" || exit 2

# capped OUT WALL_S CMD...: runs CMD with stdout+stderr to OUT, kills its process tree past cap_kb resident or WALL_S
# seconds, and appends peak_rss_kb=N
capped() {
  c_out=$1; c_wall=$2; shift 2
  "$@" > "$c_out" 2>&1 &
  c_pid=$!; c_peak=0; c_ticks=0
  while kill -0 $c_pid 2>/dev/null; do
    c_rss=$(ps -axo ppid,pid,rss | awk -v p=$c_pid '$1==p || $2==p {s+=$3} END {print s+0}')
    [ "$c_rss" -gt "$c_peak" ] && c_peak=$c_rss
    if [ "$c_rss" -gt "$cap_kb" ]; then echo "SELF-CAP: killed at ${c_rss} kB" >> "$c_out"; pkill -P $c_pid; kill $c_pid; fi
    if [ $c_ticks -ge $((2 * c_wall)) ]; then echo "WALL-CAP: stopped after ${c_wall} s" >> "$c_out"; pkill -P $c_pid; kill $c_pid; fi
    c_ticks=$((c_ticks + 1))
    sleep 0.5
  done
  wait $c_pid 2>/dev/null
  echo "peak_rss_kb=$c_peak" >> "$c_out"
}
failure() { f_why=$(grep -m1 -o 'SELF-CAP\|WALL-CAP\|terminating\|Abort\|error' "$1" | head -1); echo "FAIL:${f_why:-exit}"; }
minimum() { echo "$*" | awk '{m=""; for (i = 1; i <= NF; i++) if ($i !~ /^FAIL/ && (m == "" || $i + 0 < m + 0)) m = $i; print (m == "" ? $1 : m)}'; }
row() {  # stage model level threads ours old counts refcounts peak_kb runs
  awk -v s="$1" -v n="$2" -v L="$3" -v t="$4" -v u="$5" -v o="$6" -v k="$7" -v rk="$8" -v pk="$9" -v rn="${10}" 'BEGIN {
    if (o == "") o = "-"; if (rk == "") rk = "-"
    r = (o == "-" || u ~ /FAIL/) ? "-" : sprintf("%.2fx", o / u)
    printf "%s\t%s\tL%s\t%s\t%s\t%s\t%s\t%s\t%s\t%d\t[%s]\n", s, n, L, t, u, o, r, k, rk, pk / 1024, rn }'
}

# keys_cell MODEL SETTINGS LEVEL THREADS STATE REPS OLD_PLAN OLD_KEYS REF_KEYS WALL: two rows, plan+characters and keys
keys_cell() {
  [ $gram_only -eq 1 ] && return
  k_pt=; k_kt=; k_n=-; k_pk=0; k_i=0
  while [ $k_i -lt $6 ]; do
    capped k_one.out ${10} ./keys_bench $1 "$2" $3 $4 all $5
    k_line=$(grep 'plan+characters .* keys' k_one.out | tail -1)
    k_p=$(printf '%s' "$k_line" | sed -n 's/.*plan+characters \([0-9.]*\) s.*/\1/p')
    k_k=$(printf '%s' "$k_line" | sed -n 's/.*, keys \([0-9.]*\) s:.*/\1/p')
    k_n=$(printf '%s' "$k_line" | sed -n 's/.*sectors, \([0-9]*\) keys.*/\1/p')
    k_rss=$(sed -n 's/peak_rss_kb=//p' k_one.out | tail -1)
    [ "${k_rss:-0}" -gt $k_pk ] && k_pk=${k_rss:-0}
    if [ -z "$k_k" ]; then k_p=$(failure k_one.out); k_k=$k_p; fi
    k_pt="$k_pt $k_p"; k_kt="$k_kt $k_k"
    case "$k_k" in FAIL:*) break;; esac
    k_i=$((k_i + 1))
  done
  row plan+characters "$1:$2" "$3" "$4" "$(minimum $k_pt)" "$7" - - "$k_pk" "$k_pt"
  row keys "$1:$2" "$3" "$4" "$(minimum $k_kt)" "$8" "${k_n:--}" "$9" "$k_pk" "$k_kt"
}
# rows_cell MODEL SETTINGS LEVEL THREADS REPS OLD REF_RANK WALL
rows_cell() {
  [ $gram_only -eq 1 ] && return
  r_t=; r_rank=-; r_free=-; r_pk=0; r_i=0
  while [ $r_i -lt $5 ]; do
    capped r_one.out $8 ./rows_bench $1 "$2" $3 $4 all
    r_line=$(grep 'rows generated' r_one.out | tail -1)
    r_s=$(printf '%s' "$r_line" | sed -n 's/.*rows+elimination \([0-9.]*\) s.*/\1/p')
    r_rank=$(printf '%s' "$r_line" | sed -n 's/.*rank \([0-9]*\), free.*/\1/p')
    r_free=$(printf '%s' "$r_line" | sed -n 's/.*free \([0-9]*\) (.*/\1/p')
    r_rss=$(sed -n 's/peak_rss_kb=//p' r_one.out | tail -1)
    [ "${r_rss:-0}" -gt $r_pk ] && r_pk=${r_rss:-0}
    [ -z "$r_s" ] && r_s=$(failure r_one.out)
    r_t="$r_t $r_s"
    case "$r_s" in FAIL:*) break;; esac
    r_i=$((r_i + 1))
  done
  row rows+elimination "$1:$2" "$3" "$4" "$(minimum $r_t)" "$6" "rank ${r_rank:--} free ${r_free:--}" "$7" "$r_pk" "$r_t"
}
# units_cell MODEL SETTINGS LEVEL THREADS REPS OLD OLD_WHAT WALL: one row, units (step 5: plan, census and every block's
# units in fresh processes, wall); OLD_WHAT says what the old number covers (old:catalog, or old:step5 = catalog +
# quotient + Gram where no catalog-only record exists)
units_cell() {  # STATE in $9 (optional)
  [ $gram_only -eq 1 ] && return
  u_t=; u_n=-; u_pk=0; u_i=0
  while [ $u_i -lt $5 ]; do
    capped u_one.out $8 ./units_bench $1 "$2" $3 $4 ${9:-}
    u_line=$(grep ' units (real size ' u_one.out | tail -1)
    u_s=$(printf '%s' "$u_line" | sed -n 's/.*total \([0-9.]*\) s (wall).*/\1/p')
    u_n=$(printf '%s' "$u_line" | sed -n 's/.*contents, \([0-9]*\) units (real size.*/\1/p')
    u_f=$(printf '%s' "$u_line" | sed -n 's/.*, \([0-9]*\) failed.*/\1/p')
    u_rss=$(sed -n 's/peak_rss_kb=//p' u_one.out | tail -1)
    [ "${u_rss:-0}" -gt $u_pk ] && u_pk=${u_rss:-0}
    [ -n "$u_f" ] && [ "$u_f" != 0 ] && u_s="FAIL:${u_f}_failed"
    [ -z "$u_s" ] && u_s=$(failure u_one.out)
    u_t="$u_t $u_s"
    case "$u_s" in FAIL:*) break;; esac
    u_i=$((u_i + 1))
  done
  row units "$1:$2" "$3" "$4" "$(minimum $u_t)" "$6" "${u_n:--} units" "$7" "$u_pk" "$u_t"
}
# old step 5 by stage (tools/old_step5_stages.tsv: the fastest fresh old build per stage): MODEL SETTINGS LEVEL STAGE
# (catalog, quotient or gram) -> "seconds workers", or nothing
old5() {
  awk -F'\t' -v m="$1" -v s="$2" -v L="$3" -v st="$4" '$1 !~ /^#/ && $1 == m && $2 == s && $3 == L {
    c = st == "catalog" ? 5 : st == "quotient" ? 6 : 7; if ($c != "-") printf "%s %s", $c, $4; exit }' "$here/tools/old_step5_stages.tsv"
}
# units against old's catalog alone, at old's workers: MODEL SETTINGS LEVEL REPS WALL [STATE]
units_vs_catalog() {
  v_o=$(old5 $1 "$2" $3 catalog)
  [ -n "$v_o" ] && units_cell $1 "$2" $3 ${v_o#* } $4 "${v_o%% *}" old:catalog $5 ${6:-}
}
# a cell's rows payload name (gram_census's): MODEL SETTINGS LEVEL
payload() {
  case "$1:$2" in
    bfss:N=2) echo su2_L$3;; bfss:N=3) echo su3_L$3;; ym:*) echo ym_L$3;;
    bfss_deformed:*) echo def_L$3;; *) echo ${1}_L$3;;
  esac
}
# gram_cell MODEL SETTINGS LEVEL THREADS REPS OLD WALL [STATE]: one row, the EXACT Gram stage (gram_bench MQM_GRAM_EXACT=1:
# every coefficient reconstructed over primes, old's Gram is exact), timed as the SUM of its primes' passes -- each later
# prime's sectors and units included (gram_bench prints them "apart"; 2026-10-08: the one-prime "gram X s" was compared
# with old's exact Gram until then), fresh process; keys and rows from the cell's payload when there is one (else computed
# in the process, not timed); counts = primes and the exact entries' checksum (equal across builds unless the values
# changed)
gram_cell() {
  [ $solve_only -eq 1 ] && return
  g_t=; g_n=-; g_sum=-; g_pk=0; g_i=0
  g_pay="$rows_dir/$(payload $1 "$2" $3).rows"
  while [ $g_i -lt $5 ]; do
    if [ -f "$g_pay" ]; then capped g_one.out $7 env MQM_GRAM_EXACT=1 MQM_LOAD_ROWS="$g_pay" ./gram_bench $1 "$2" $3 $4 ${8:-}
    else capped g_one.out $7 env MQM_GRAM_EXACT=1 ./gram_bench $1 "$2" $3 $4 ${8:-}; fi
    g_s=$(grep -h -o 'exact: [0-9]* primes ([^;]*' g_one.out | tail -1 | sed 's/^exact: [0-9]* primes (//' | grep -o '[0-9.]* s' | awk '{s += $1} END {if (NR) printf "%.3f", s}')
    g_n=$(sed -n 's/^exact: \([0-9]*\) primes.*/\1 primes/p' g_one.out | tail -1)
    g_sum=$(sed -n 's/^exact checksum \([0-9a-f]*\).*/\1/p' g_one.out | tail -1)
    g_rss=$(sed -n 's/peak_rss_kb=//p' g_one.out | tail -1)
    [ "${g_rss:-0}" -gt $g_pk ] && g_pk=${g_rss:-0}
    [ -z "$g_s" ] && g_s=$(failure g_one.out)
    g_t="$g_t $g_s"
    case "$g_s" in FAIL:*) break;; esac
    g_i=$((g_i + 1))
  done
  row gram "$1:$2" "$3" "$4" "$(minimum $g_t)" "$6" "${g_n:--}, sum ${g_sum:--}" - "$g_pk" "$g_t"
}
# Gram against old's gram stage alone, at old's workers: MODEL SETTINGS LEVEL REPS WALL [STATE]
gram_vs_old() {
  [ $solve_only -eq 1 ] && return
  v_o=$(old5 $1 "$2" $3 gram)
  [ -n "$v_o" ] && gram_cell $1 "$2" $3 ${v_o#* } $4 "${v_o%% *}" $5 ${6:-}
}
# solve_cell MODEL SETTINGS LEVEL THREADS REPS OLD_REDUCE WALL [STATE]: the post-Gram stages of min x2 in a fresh process
# (gram_bench MQM_GRAM_STEP=1 MQM_PREPARE=x2:min MQM_SOLVE=1; keys and rows from the cell's payload when there is one,
# the exact Gram computed, neither timed). Two rows: prepare+reduce (the prepare step plus the solve's read, images,
# reductions and write) against old's `reduce` stage (prepare + compress, reference stages.tsv), and solve (SDPA-DD;
# counts = the status and the bound, to be equal to old's value)
solve_cell() {
  s_rt=; s_st=; s_b=-; s_pk=0; s_i=0; s_pay="$rows_dir/$(payload $1 "$2" $3).rows"
  while [ $s_i -lt $5 ]; do
    rm -rf "$run/solve_dir"
    if [ -f "$s_pay" ]; then capped s_one.out $7 env MQM_GRAM_STEP=1 MQM_PREPARE=x2:min MQM_SOLVE=1 MQM_SOLVE_DIR="$run/solve_dir" MQM_LOAD_ROWS="$s_pay" ./gram_bench $1 "$2" $3 $4 ${8:-}
    else capped s_one.out $7 env MQM_GRAM_STEP=1 MQM_PREPARE=x2:min MQM_SOLVE=1 MQM_SOLVE_DIR="$run/solve_dir" ./gram_bench $1 "$2" $3 $4 ${8:-}; fi
    s_p=$(sed -n 's/^prepare \([0-9.]*\) s .*/\1/p' s_one.out | tail -1)
    s_f=$(sed -n 's/^solve: .* form \([0-9.]*\) s, sdpa_dd \([0-9.]*\) s.*/\1/p' s_one.out | tail -1)
    s_s=$(sed -n 's/^solve: .* form \([0-9.]*\) s, sdpa_dd \([0-9.]*\) s.*/\2/p' s_one.out | tail -1)
    s_b=$(sed -n 's/^solve: \([a-z_]*\) ([A-Za-z_]*), bound \([0-9.eE+-]*\).*/\1 \2/p' s_one.out | tail -1)
    s_rss=$(sed -n 's/peak_rss_kb=//p' s_one.out | tail -1)
    [ "${s_rss:-0}" -gt $s_pk ] && s_pk=${s_rss:-0}
    if [ -z "$s_f" ] || [ -z "$s_p" ]; then s_r=$(failure s_one.out); s_x=$s_r
    else s_r=$(awk -v a="$s_p" -v b="$s_f" 'BEGIN {printf "%.3f", a + b}'); s_x=$s_s; fi
    s_rt="$s_rt $s_r"; s_st="$s_st $s_x"
    case "$s_r" in FAIL:*) break;; esac
    s_i=$((s_i + 1))
  done
  row prepare+reduce "$1:$2" "$3" "$4" "$(minimum $s_rt)" "$6" - - "$s_pk" "$s_rt"
  row solve "$1:$2" "$3" "$4" "$(minimum $s_st)" - "${s_b:--}" - "$s_pk" "$s_st"
}
# old value and threads of a stage in reference/REF/stages.tsv: "seconds threads", or nothing
old_of() { awk -F'\t' -v L=$2 -v S=$3 'NR > 1 && $1 == L && $2 == S {printf "%.3f %s", $4, $6; exit}' "$R/$1/stages.tsv"; }
size_of() { awk -F'\t' -v L=$2 -v Q=$3 '$1 == L && $3 == Q {print $4; exit}' "$R/$1/sizes.tsv"; }
# a model with old records: REF MODEL SETTINGS STATE LEVELS...
recorded() {
  m_ref=$1; m_model=$2; m_set=$3; m_state=$4; shift 4
  for m_L in "$@"; do
    m_ok=$(old_of $m_ref $m_L keys); m_or=$(old_of $m_ref $m_L rows); m_oc=$(old_of $m_ref $m_L characters)
    m_th=${m_ok#* }; [ -z "$m_ok" ] && m_th=${m_or#* }; [ -z "$m_th" ] && continue
    keys_cell $m_model "$m_set" $m_L $m_th $m_state 3 "${m_oc%% *}" "${m_ok%% *}" "$(size_of $m_ref $m_L keys_total)" 600
    [ -n "$m_or" ] && rows_cell $m_model "$m_set" $m_L ${m_or#* } 3 "${m_or%% *}" "$(size_of $m_ref $m_L rows_rank)" 600
    units_vs_catalog $m_model "$m_set" $m_L 3 600 $m_state
    gram_vs_old $m_model "$m_set" $m_L 3 600 $m_state
    m_od=$(old_of $m_ref $m_L reduce)
    if [ $gram_only -eq 0 ] || [ $solve_only -eq 1 ]; then
      [ -n "$m_od" ] && solve_cell $m_model "$m_set" $m_L ${m_od#* } 3 "${m_od%% *}" 600 $m_state
    fi
  done
}
load() { echo "# load $1: $(uptime)"; }

{
printf 'stage\tmodel\tlevel\tthreads\tours_s\told_s\told/ours\tcounts\tref\tpeak_MiB\truns\n'
echo "# commit $commit, binaries copied at $(date '+%Y-%m-%d %H:%M'), baseline ${base:-none}"
load start
recorded bfss_su2 bfss N=2 vacuum 4 5 6 7 8 9
recorded bfss_su3 bfss N=3 vacuum 4 5 6 7 8 9
recorded ym_su2 ym N=2,d=3 ground 4 6
recorded bfss_deformed_su2 bfss_deformed N=2,theta=0 bps_adjoint 4 5 6 7
for m in sym_qm_d3 sym_qm_d4 sym_qm_d6; do
  for L in 4 5 6 7; do
    keys_cell $m N=2 $L 1 "" 3 - - - 600; rows_cell $m N=2 $L 1 3 - - 600; units_cell $m N=2 $L 1 3 - - 600
    gram_cell $m N=2 $L 1 3 - 600
    if [ $gram_only -eq 0 ] || [ $solve_only -eq 1 ]; then solve_cell $m N=2 $L 1 3 - 600; fi
  done
done
if [ $quick -eq 0 ]; then
  load large
  for m in sym_qm_d3 sym_qm_d4 sym_qm_d6; do
    keys_cell $m N=2 8 1 "" 1 - - - 900; rows_cell $m N=2 8 1 1 - - 900; units_cell $m N=2 8 1 1 - - 900
    gram_cell $m N=2 8 1 1 - 900
  done
  keys_cell bfss N=2 10 4 "" 1 - 1.45 - 300
  rows_cell bfss N=2 10 4 1 8.2 - 300
  units_vs_catalog bfss N=2 10 1 300
  gram_vs_old bfss N=2 10 1 300 vacuum
  units_vs_catalog bfss N=2 11 1 600
  gram_vs_old bfss N=2 11 1 600 vacuum
  keys_cell bfss N=2 12 6 "" 1 - 826.2 - 1800
  rows_cell bfss N=2 12 6 1 604.9 - 1800
  rows_cell bfss N=2 13 4 1 - - 1800
  units_vs_catalog bfss N=2 12 1 900
  units_vs_catalog bfss N=2 13 1 1800
  gram_vs_old bfss N=2 12 1 1800 vacuum
  gram_vs_old bfss N=2 13 1 3600 vacuum
  keys_cell bfss N=3 10 4 "" 1 - 127.2 - 900
  rows_cell bfss N=3 10 4 1 398.5 - 1800
  units_vs_catalog bfss N=3 10 1 900
  gram_vs_old bfss N=3 10 1 1800 vacuum
  if [ $gram_only -eq 0 ] || [ $solve_only -eq 1 ]; then
    # old: compress 1.13 / 7.85 s (SU(2) L10 / L11, HANDOVER 05:35 bullet); SU(3) L10 graded compress 133.8 s at 6 threads
    solve_cell bfss N=2 10 1 1 1.13 900 vacuum
    solve_cell bfss N=2 11 1 1 7.85 1800 vacuum
    solve_cell bfss N=3 10 4 1 133.8 3600 vacuum
  fi
fi
load end
} > matrix.tsv 2>&1

# summary: slower than old anywhere; slower than the baseline by more than 10 % and 5 ms
{
echo "stage matrix $commit ($run)"
awk -F'\t' '$7 ~ /x$/ && $7 + 0 < 1 {print "SLOWER THAN OLD: " $1 " " $2 " " $3 " t" $4 ": " $5 " s vs old " $6 " s"} $5 ~ /^FAIL/ {print "FAILED: " $1 " " $2 " " $3 ": " $5}' matrix.tsv
if [ -n "$base" ] && [ -f "$base" ]; then
  awk -F'\t' 'NR == FNR {if ($1 !~ /^#/ && $5 !~ /^FAIL/) b[$1 FS $2 FS $3 FS $4] = $5; next}
    $1 !~ /^#/ && ($1 FS $2 FS $3 FS $4) in b && $5 !~ /^FAIL/ {
      k = $1 FS $2 FS $3 FS $4; if ($5 > 1.10 * b[k] && $5 - b[k] > 0.005)
        printf "SLOWER THAN BASELINE: %s %s %s t%s: %s s vs %s s (%.2fx)\n", $1, $2, $3, $4, $5, b[k], $5 / b[k] }' "$base" matrix.tsv
  echo "baseline: $base"
else
  echo "baseline: none"
fi
} > summary.txt
# a Gram-only run is no baseline for the full matrix: kept apart (records/stage_matrix/gram/)
if [ $gram_only -eq 1 ]; then mkdir -p "$records/gram" && cp matrix.tsv "$records/gram/${stamp}_${commit}.tsv"
else cp matrix.tsv "$records/${stamp}_${commit}.tsv"; fi
echo done > done
