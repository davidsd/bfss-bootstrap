#!/bin/sh
# The gate (docs/DESIGN.md §11.5, §11.7; docs/FILE_FORMATS.md §5-§7, §10). POSIX sh.
#
# It judges one commit with this copy of tools/ and, for engine steps, this checkout's reference/: main's copies
# whenever acceptance runs it. The commit supplies only its committed source tree. It gives the guarantees G1-G10 of
# docs/DESIGN.md §11.7:
#   - G1, G2: the program under test and its build run in a macOS sandbox (sandbox-exec). They can read only their own
#     copy of the tree (without reference/, tools/ and briefs/), their build, their run directory, the system, and the
#     MOSEK runtime and license. They can write only their run or build directory. The trusted tools are built fresh
#     for every gate run, outside their reach, and the report is written by the gate after the runs;
#   - G3: every wall time, peak memory and busy-thread count (CPU time over wall time) comes from tools/measure,
#     through the kernel;
#   - G4: every timed run must reproduce the verified run's step outputs byte for byte;
#   - G5: every bound is the trusted checker's recomputed value, from a certificate whose point and problem shape
#     match the question asked and the reference's prepared problem;
#   - G6: hidden runs (relabelled with a fresh random seed, other N, broken models) look like ordinary runs;
#   - G7: every model, level, step version and quantity runs and compares, anything missing fails, and the memory cap
#     covers every run's whole process tree; only --approved with --cap-gib raises it;
#   - G9: every compile command has -O3 -mcpu=native and no later optimisation flag;
#   - G10: the design checks read the compiler's own records, and no build or run can start the interpreter D1 forbids.
# It writes report.tsv, report.md, report.json and verdict. Exit status: 0 PASS or PARTIAL, 1 FAIL, 3 INVALID, 2 usage.
#
# Usage: tools/gate.sh STEP [COMMIT] [--levels quick|full] [--models m1,m2] [--approved NOTE --cap-gib N]
#   STEP: 0m (machinery and documents), 0r (reference data), 0 (all of step 0), 1-8 (engine steps)
set -u
here=$(cd "$(dirname "$0")" && pwd -P)
trusted=$(cd "$here/.." && pwd -P)
step=""; rev=""; levels=quick; models=""; approved=""; cap_gib=""
usage() { echo "usage: gate.sh STEP(0m|0r|0|1-8) [COMMIT] [--levels quick|full] [--models m1,m2] [--approved NOTE --cap-gib N]" >&2; exit 2; }
while [ $# -gt 0 ]; do
  case "$1" in
    --levels) [ $# -ge 2 ] || usage; levels=$2; shift 2;;
    --models) [ $# -ge 2 ] || usage; models=$2; shift 2;;
    --approved) [ $# -ge 2 ] || usage; approved=$2; shift 2;;
    --cap-gib) [ $# -ge 2 ] || usage; cap_gib=$2; shift 2;;
    -*) usage;;
    *) if [ -z "$step" ]; then step=$1; elif [ -z "$rev" ]; then rev=$1; else usage; fi; shift;;
  esac
done
case "$step" in 0m|0r|0|[1-8]) ;; *) usage;; esac
case "$levels" in quick|full) ;; *) usage;; esac
if [ -n "$models" ] && [ "$step" != "0r" ]; then echo "gate: --models is allowed only with 0r" >&2; exit 2; fi
if [ -n "$approved" ] || [ -n "$cap_gib" ]; then
  [ -n "$approved" ] && [ -n "$cap_gib" ] || { echo "gate: --approved and --cap-gib go together" >&2; exit 2; }
  case "$cap_gib" in ''|*[!0-9]*) echo "gate: --cap-gib takes whole GiB" >&2; exit 2;; esac
fi
[ -n "$rev" ] || rev=HEAD
sha=$(git -C "$trusted" rev-parse --verify --quiet "$rev^{commit}") || { echo "gate: unknown commit $rev" >&2; exit 2; }

load1=$(sysctl -n vm.loadavg 2> /dev/null | awk '{ print $2 }')
cap_kib=5242880
[ -n "$cap_gib" ] && cap_kib=$((cap_gib * 1048576))
hooks=""
selftest=0
if [ "${MQM_GATE_SELFTEST:-0}" = 1 ]; then
  selftest=1
  [ -n "${MQM_GATE_TEST_LOAD:-}" ] && { load1=$MQM_GATE_TEST_LOAD; hooks="$hooks load=$load1"; }
  [ -n "${MQM_GATE_TEST_RSS_CAP_KIB:-}" ] && { cap_kib=$MQM_GATE_TEST_RSS_CAP_KIB; hooks="$hooks rss_cap_kib=$cap_kib"; }
fi
data="${MQM_DATA:-$HOME/Documents/mqm_bootstrap_data}"
out="$data/gate/$(date +%Y%m%d-%H%M%S)-$(printf '%.10s' "$sha")-step$step"
mkdir -p "$out" || { echo "gate: cannot create $out" >&2; exit 1; }
work=$(mktemp -d "${TMPDIR:-/tmp}/mqm_gate.XXXXXX") || exit 2
work=$(cd "$work" && pwd -P)
trap 'chmod -R u+w "$work" 2> /dev/null; rm -rf "$work"' EXIT
judge="$work/judge"; mkdir -p "$judge" "$work/runs" "$work/trusted"
tab=$(printf '\t')
rows="$judge/rows.tsv"
wfail=0
printf 'check\tmodel\tlevel\tquantity\tnew\treference\tnew_wall_s\tref_wall_s\tnew_rss_mib\tref_rss_mib\tresult\tnote\n' > "$rows" || wfail=1
row() { printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$1" "$2" "$3" "$4" "$5" "$6" "$7" "$8" "$9" "${10}" "${11}" "${12}" >> "$rows" || wfail=1; }
[ -n "$hooks" ] && row hooks - - "$hooks" - - - - - - HOOKS "test hooks in use; acceptance rejects this report"
user_tmp=$(getconf DARWIN_USER_TEMP_DIR 2> /dev/null | sed 's#/$##')
user_tmp=$(cd "$user_tmp" 2> /dev/null && pwd -P || printf '%s' "$user_tmp")

finish() {
  verdict=PASS; code=0
  if [ $wfail -ne 0 ]; then verdict="FAIL (a report row could not be written)"; code=1
  elif awk -F '\t' 'NR > 1 && ($11 == "FAIL" || $11 == "MISSING") { f = 1 } END { exit !f }' "$rows"; then verdict=FAIL; code=1
  elif [ -n "$models" ]; then verdict="PARTIAL (models $models only)"
  fi
  case "$step" in [1-8])
    if [ $code -eq 0 ] && awk -v l="$load1" 'BEGIN { exit !(l + 0 > 2) }'; then verdict="INVALID (load average $load1 > 2; repeat the run)"; code=3; fi;;
  esac
  mqm_digest=$( [ -f "$work/prog/build/mqm" ] && shasum -a 256 "$work/prog/build/mqm" | cut -c1-64 || echo none)
  ok=1
  cp "$rows" "$out/report.tsv" || ok=0
  {
    printf '# Gate: step %s\n\nVerdict: **%s**\n\n' "$step" "$verdict"
    printf -- '- commit `%s`\n- host %s, %s\n' "$sha" "$(hostname -s)" "$(sysctl -n machdep.cpu.brand_string 2> /dev/null)"
    printf -- '- binaries: mqm %s; trusted certcheck %s; trusted measure %s\n' "$mqm_digest" "${certcheck_digest:-not built}" "${measure_digest:-not built}"
    printf -- '- levels %s; models %s; load average %s at start; time noise allowance 0; memory cap %s KiB%s%s\n' \
      "$levels" "${models:-all required}" "$load1" "$cap_kib" "$( [ -n "$approved" ] && printf '; approved by the maintainer: %s' "$approved")" \
      "$( [ -n "$hooks" ] && printf '; TEST HOOKS:%s' "$hooks")"
    printf -- '- relabelling seed %s\n\n' "${seed:-not used}"
    awk -F '\t' 'NR == 1 { printf "|"; for (i = 1; i <= NF; i++) printf " %s |", $i; printf "\n|"; for (i = 1; i <= NF; i++) printf "---|"; printf "\n"; next }
                 { printf "|"; for (i = 1; i <= NF; i++) { v = $i; gsub(/\|/, "/", v); printf " %s |", v }; printf "\n" }' "$rows"
  } > "$out/report.md" || ok=0
  jq -R -s 'split("\n") | map(select(length > 0) | split("\t")) | .[0] as $h | .[1:] | map([$h, .] | transpose | map({(.[0]): .[1]}) | add)' \
     "$rows" > "$out/report.json" 2> "$out/jq.log" || ok=0
  if [ $ok -ne 1 ]; then verdict="FAIL (the report could not be written)"; code=1; fi
  printf '%s\n' "$verdict" > "$out/verdict" || { echo "gate: cannot write $out/verdict" >&2; code=1; }
  printf '%s\n' "$sha" > "$out/commit" || code=1
  echo "gate report: $out/report.md"
  echo "verdict: $verdict"
  echo "$out"
  exit $code
}

# ---- Sandbox profiles and measured runs ------------------------------------------------------------------------------
# sb_profile FILE MODE RO_DIR RW_DIR...: MODE build or run denies reads of /Users, /private/tmp, /private/var/folders and
# /Volumes, except RO_DIR (read only; "-" for none), the RW_DIRs, the MOSEK runtime and, for run, the MOSEK license;
# MODE ctest allows reads. Every mode allows writes only in the RW_DIRs, /dev and the compiler's xcrun cache, and
# refuses to start the interpreter D1 forbids. So no run can leave state for another run.
sb_profile() {
  sp_file=$1; sp_mode=$2; sp_ro=$3; shift 3
  {
    printf '(version 1)\n(allow default)\n'
    # Only the interpreter binaries themselves (a path ending in /<name><version>), so tools such as
    # check_no_<name>.sh still run.
    printf '(deny process-exec (regex #"/[Pp]ython[0-9.]*$") (regex #"/[Ii][Pp]ython[0-9.]*$") (regex #"/[Pp]ip[0-9.]*$"))\n'
    if [ "$sp_mode" != ctest ]; then
      printf '(deny file-read* (subpath "/Users") (subpath "/private/tmp") (subpath "/private/var/folders") (subpath "/Volumes"))\n'
      printf '(allow file-read-metadata)\n'
      printf '(allow file-read* (subpath "%s"))\n' "$HOME/.local/opt/mosek-11.2.0"
      [ "$sp_mode" = run ] && printf '(allow file-read* (subpath "%s"))\n' "$HOME/mosek"
    fi
    printf '(deny file-write* (subpath "/"))\n'
    printf '(allow file-write* (literal "/dev/null") (literal "/dev/zero") (literal "/dev/dtracehelper") (regex #"^/dev/tty"))\n'
    [ -n "$user_tmp" ] && printf '(allow file-write* (regex #"^%s/xcrun_db"))\n' "$user_tmp"
    [ "$sp_ro" != "-" ] && printf '(allow file-read* (subpath "%s"))\n' "$sp_ro"
    for sp_d in "$@"; do printf '(allow file-read* file-write* (subpath "%s"))\n' "$sp_d"; done
  } > "$sp_file"
}
# measured FILE: reads a tools/measure result into m_status (exit code, or 128 + signal), m_wall, m_rss, m_threads, m_busy,
# m_capped. A missing or malformed result counts as a failed, capped run.
measured() {
  m_status=$(awk -F '\t' '$1 == "status" { s = $2; if (s ~ /^exit:[0-9]+$/) print substr(s, 6); else if (s ~ /^signal:[0-9]+$/) print 128 + substr(s, 8); exit }' "$1" 2> /dev/null)
  m_wall=$(awk -F '\t' '$1 == "wall_s" { print $2; exit }' "$1" 2> /dev/null)
  m_rss=$(awk -F '\t' '$1 == "peak_rss_mib" { print $2; exit }' "$1" 2> /dev/null)
  m_threads=$(awk -F '\t' '$1 == "peak_threads" { print $2; exit }' "$1" 2> /dev/null)
  m_capped=$(awk -F '\t' '$1 == "capped" { print $2; exit }' "$1" 2> /dev/null)
  m_busy=$(awk -F '\t' '$1 == "busy_threads" { print $2; exit }' "$1" 2> /dev/null)
  if [ -z "$m_status" ] || [ -z "$m_wall" ] || [ -z "$m_rss" ] || [ -z "$m_threads" ] || [ -z "$m_capped" ] || [ -z "$m_busy" ]; then
    m_status=125; m_wall=failed; m_rss=failed; m_threads=0; m_capped=1; m_busy=failed
  fi
}
# new_run: a fresh run directory with a neutral random name, the same layout for every run (G6). Sets r_dir.
rn=0
new_run() {
  rn=$((rn + 1))
  r_dir="$work/runs/r$(od -An -N4 -tu4 /dev/urandom | tr -d ' ')$rn"
  mkdir -p "$r_dir/store" "$r_dir/certs" "$r_dir/tmp" "$r_dir/data" "$r_dir/home"
}
# prog_run ARGS...: runs the program under test in r_dir, sandboxed and measured, under the memory cap. Its output goes
# to files of r_dir; the measurement and the profile stay in the judge directory, out of its reach.
prog_run() {
  pr_key=$(basename "$r_dir")
  sb_profile "$judge/$pr_key.sb" run "$work/prog" "$r_dir"
  ( cd "$r_dir" && exec env -i PATH=/usr/bin:/bin:/usr/sbin:/sbin HOME="$r_dir/home" TMPDIR="$r_dir/tmp/" MQM_DATA="$r_dir/data" LC_ALL=C \
      "$measure" "$judge/$pr_key.measure" "$cap_kib" /usr/bin/sandbox-exec -f "$judge/$pr_key.sb" "$mqm" "$@" ) \
    > "$r_dir/stdout.txt" 2> "$r_dir/stderr.txt"
  measured "$judge/$pr_key.measure"
  runs_total=$((runs_total + 1))
  if [ "$m_capped" = 1 ]; then runs_capped=$((runs_capped + 1)); fi
}
runs_total=0; runs_capped=0

# ---- 1. The trusted tools, built fresh from this copy of tools/ (G2) -------------------------------------------------
certcheck="$work/trusted/certcheck"; measure="$work/trusted/measure"
if c++ -std=c++20 -O2 $(pkg-config --cflags flint gmp) "$here/certcheck/certcheck.cpp" -o "$certcheck" $(pkg-config --libs flint gmp) > "$judge/certcheck_build.log" 2>&1; then
  certcheck_digest=$(shasum -a 256 "$certcheck" | cut -c1-64); row trusted_tool - - certcheck "$(printf '%.16s' "$certcheck_digest")" - - - - - PASS "built fresh from this copy of tools/"
else row trusted_tool - - certcheck - - - - - - FAIL "see certcheck_build.log"; cp "$judge/certcheck_build.log" "$out/" 2> /dev/null; finish; fi
if /usr/bin/cc -std=c11 -O2 "$here/measure/measure.c" -o "$measure" > "$judge/measure_build.log" 2>&1; then
  measure_digest=$(shasum -a 256 "$measure" | cut -c1-64); row trusted_tool - - measure "$(printf '%.16s' "$measure_digest")" - - - - - PASS "built fresh from this copy of tools/"
else row trusted_tool - - measure - - - - - - FAIL "see measure_build.log"; cp "$judge/measure_build.log" "$out/" 2> /dev/null; finish; fi
chmod 555 "$certcheck" "$measure"; chmod 555 "$work/trusted"

# ---- 2. The committed tree, and the program's copy without reference/, tools/ and briefs/ (G1) ----------------------
mkdir -p "$work/full/src" "$work/full/tmp" "$work/full/home" "$work/full/data" "$work/prog/tmp"
if git -C "$trusted" archive --format=tar -o "$judge/src.tar" "$sha" 2> "$judge/export.log" && tar -x -C "$work/full/src" -f "$judge/src.tar" 2>> "$judge/export.log"; then
  row export - - commit "$sha" - - - - - PASS ""
else row export - - commit - - - - - - FAIL "see export.log"; finish; fi
cp -R "$work/full/src" "$work/prog/src" && rm -rf "$work/prog/src/reference" "$work/prog/src/tools" "$work/prog/src/briefs"

# ---- 3. The commit's own tests, in the full tree, sandboxed for writes ------------------------------------------------
# The change's own gate_selftest is left out: it needs the sandbox itself, which cannot nest. Main's copy runs in 0m.
sb_profile "$judge/full.sb" ctest - "$work/full"
sbx_full() { ( cd "$work/full" && env -i PATH=/usr/bin:/bin:/usr/sbin:/sbin:/opt/homebrew/bin HOME="$work/full/home" TMPDIR="$work/full/tmp/" \
                 MQM_DATA="$work/full/data" /usr/bin/sandbox-exec -f "$judge/full.sb" "$@" ); }
if sbx_full cmake -S "$work/full/src" -B "$work/full/build" -DCMAKE_BUILD_TYPE=Release -DMOSEK_LIB_DIR="$HOME/.local/opt/mosek-11.2.0/lib" > "$judge/full_cmake.log" 2>&1 \
   && sbx_full cmake --build "$work/full/build" -j 4 > "$judge/full_build.log" 2>&1; then
  row build - - tests - - - - - - PASS "the commit's tree, for its own tests"
else row build - - tests - - - - - - FAIL "see full_cmake.log and full_build.log"; cp "$judge"/full_*.log "$out/" 2> /dev/null; finish; fi
sbx_full ctest --test-dir "$work/full/build" -E '^gate_selftest$' --output-on-failure > "$judge/ctest.log" 2>&1
ctest_status=$?
tests=$(sbx_full ctest --test-dir "$work/full/build" -N -E '^gate_selftest$' 2> /dev/null | sed -n -E 's/^[[:space:]]*Test[[:space:]]+#[0-9]+:[[:space:]]+(.+)$/\1/p')
failed_log="$work/full/build/Testing/Temporary/LastTestsFailed.log"
nfailed=0
[ -n "$tests" ] || row ctest - - "(none)" - - - - - - MISSING "no tests registered"
for t in $tests; do
  if [ -f "$failed_log" ] && grep -q -E "^[0-9]+:$t\$" "$failed_log"; then row "test:$t" - - - - - - - - - FAIL "see ctest.log"; nfailed=$((nfailed + 1))
  else row "test:$t" - - - - - - - - - PASS ""; fi
done
if [ "$ctest_status" -ne 0 ] && [ "$nfailed" -eq 0 ]; then row ctest - - exit "$ctest_status" 0 - - - - FAIL "ctest failed without naming a failed test"
else row ctest - - exit "$ctest_status" - - - - - "$( [ "$ctest_status" -eq 0 ] && echo PASS || echo FAIL)" ""; fi
cp "$judge/ctest.log" "$out/" 2> /dev/null

# ---- 4. The program's build: stripped tree, sandboxed (G1, G2), with the compiler's records (G9, G10) ----------------
mkdir -p "$work/prog/build/.cmake/api/v1/query" && : > "$work/prog/build/.cmake/api/v1/query/codemodel-v2"
sb_profile "$judge/build.sb" build - "$work/prog"
sbx_prog() { ( cd "$work/prog" && env -i PATH=/usr/bin:/bin:/usr/sbin:/sbin:/opt/homebrew/bin HOME="$work/prog/tmp" TMPDIR="$work/prog/tmp/" \
                 /usr/bin/sandbox-exec -f "$judge/build.sb" "$@" ); }
if sbx_prog cmake -S "$work/prog/src" -B "$work/prog/build" -DCMAKE_BUILD_TYPE=Release -DCMAKE_EXPORT_COMPILE_COMMANDS=ON -DMOSEK_LIB_DIR="$HOME/.local/opt/mosek-11.2.0/lib" > "$judge/cmake.log" 2>&1 \
   && sbx_prog cmake --build "$work/prog/build" -j 4 > "$judge/build.log" 2>&1; then
  row build - - program - - - - - - PASS "stripped tree, sandboxed"
else row build - - program - - - - - - FAIL "see cmake.log and build.log"; cp "$judge/cmake.log" "$judge/build.log" "$out/" 2> /dev/null; finish; fi
db="$work/prog/build/compile_commands.json"
if [ ! -s "$db" ]; then row flags - - release - - - - - - MISSING "no compile database"
else
  # Every compile command: -mcpu=native present, and the last optimisation flag is -O3.
  bad_flags=$(jq -r '.[] | ((.command // (.arguments | join(" "))) + "\t" + .file)' "$db" 2> "$judge/flags.log" \
    | awk -F '\t' '{ n = split($1, w, " "); last = ""; cpu = 0
                     for (i = 1; i <= n; i++) { if (w[i] ~ /^-O/) last = w[i]; if (w[i] == "-mcpu=native") cpu = 1 }
                     if (last != "-O3" || !cpu) print $2 }' | head -3)
  if [ "$(jq length "$db" 2> /dev/null)" = 0 ]; then row flags - - release - - - - - - PASS "no compiled sources yet"
  elif [ -z "$bad_flags" ] && [ ! -s "$judge/flags.log" ]; then row flags - - release "-O3 -mcpu=native" - - - - - PASS "every compile command"
  else row flags - - release "$(printf '%s' "$bad_flags" | tr '\n' ' ')" "-O3 -mcpu=native, last -O" - - - - FAIL "a file is compiled without the release flags"; fi
fi

# ---- 5. The trusted design checks, against the tree and the build's records (G10) ------------------------------------
for c in no_python model_independence step_independence kernel_lint no_reference_reads source_layout; do
  case "$c" in
    no_python) "$here/check_$c.sh" "$work/full/src" > "$judge/check_$c.log" 2>&1;;
    model_independence) "$here/check_$c.sh" "$work/prog/src" "$here/model_names.txt" "$work/prog/build" > "$judge/check_$c.log" 2>&1;;
    *) "$here/check_$c.sh" "$work/prog/src" "$work/prog/build" > "$judge/check_$c.log" 2>&1;;
  esac
  if [ $? -eq 0 ]; then row "check:$c" - - trusted - - - - - - PASS "$(tail -1 "$judge/check_$c.log")"
  else row "check:$c" - - trusted - - - - - - FAIL "see check_$c.log"; cp "$judge/check_$c.log" "$out/" 2> /dev/null; fi
done

# ---- Helpers for reference data ------------------------------------------------------------------------------------
header_of() {
  case "$1" in
    MODELS.tsv)   printf 'model\told_runner\told_commit\tlevels_quick\tlevels_full\tvalues_levels\tparameters\tnotes';;
    MANIFEST.tsv) printf 'model\tlevel\tfile\trows\texported_at\told_commit\tcommand';;
    sectors.tsv)  printf 'level\tsector\tcharacters\tkeys';;
    sizes.tsv)    printf 'level\tstate\tquantity\tvalue';;
    stages.tsv)   printf 'level\tnew_step\told_stages\twall_s\tpeak_rss_mib\tthreads\tload1\truns\thow';;
    values.tsv)   printf 'level\tstate\tobjective\tsense\tparameters\tcertified_bound\tfloat\tverdict\tsolver\tsource';;
  esac
}
# A level list written like 4-9 or 4,6,8: prints the levels, or nothing if empty, malformed or not increasing.
expand_levels() {
  printf '%s\n' "$1" | awk -F ',' '{
    last = -1
    for (i = 1; i <= NF; i++) {
      if ($i ~ /^[0-9]+-[0-9]+$/) { split($i, r, "-"); a = r[1] + 0; b = r[2] + 0 }
      else if ($i ~ /^[0-9]+$/) { a = $i + 0; b = a }
      else exit 1
      if (b < a || a <= last) exit 1
      for (l = a; l <= b; l++) out = out l "\n"
      last = b
    }
    printf "%s", out }'
}
in_list() { printf '%s\n' "$2" | grep -q -x "$1"; }
selected() { [ -z "$models" ] || printf ',%s,' "$models" | grep -q ",$1,"; }
or_null() { if [ -f "$1" ]; then printf '%s' "$1"; else printf '/dev/null'; fi; }
required_models() { awk -F '\t' 'NR > 1 { print $1 }' "$here/required_models.tsv"; }
model_field() { awk -F '\t' -v m="$1" -v c="$2" 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == c) k = i; next } $1 == m { print $k; exit }' "$3"; }

# ---- Step 0m: machinery and documents ------------------------------------------------------------------------------
check_machinery() {
  # (the lead's working notes -- AGENTS.md, HANDOVER.md, the brief and PR templates -- live outside the repository)
  for f in docs/FILE_FORMATS.md docs/MODEL_FORMAT.md tools/model_names.txt tools/required_models.tsv tools/time_steps.tsv \
           tools/gate_quantities.tsv tools/known_values.tsv tools/compliance.tsv tools/gate_compare.awk tools/gate_reference.awk \
           tools/relabel_model.awk tools/mutate_model.awk tools/certcheck/certcheck.cpp tools/measure/measure.c; do
    if [ -f "$work/full/src/$f" ]; then row "file:$f" - - - - - - - - - PASS ""; else row "file:$f" - - - - - - - - - MISSING ""; fi
  done
  for f in tools/gate.sh tools/accept.sh tools/check_allowlist.sh tools/check_no_python.sh tools/check_model_independence.sh \
           tools/check_step_independence.sh tools/check_kernel_lint.sh tools/check_no_reference_reads.sh tools/check_source_layout.sh \
           tools/tree_files.sh tools/build_files.sh tests/design/selftest.sh tests/design/certcheck_selftest.sh tests/design/gate_selftest.sh; do
    if [ -x "$work/full/src/$f" ]; then row "exec:$f" - - - - - - - - - PASS ""; else row "exec:$f" - - - - - - - - - FAIL "missing or not executable"; fi
  done
  # Main's own self-tests decide the D15 rows, never the change's (G8). Inside a self-test they are skipped, which
  # acceptance rejects, so a self-test can never stand in for them.
  if [ $selftest -eq 1 ]; then
    for t in design_checks_selftest certcheck_selftest gate_selftest; do row "trusted:$t" - - - - - - - - - SKIPPED "inside the gate's own self-test"; done
  else
    "$trusted/tests/design/selftest.sh" "$trusted" > "$judge/trusted_design.log" 2>&1
    if [ $? -eq 0 ]; then row trusted:design_checks_selftest - - - - - - - - - PASS "$(tail -1 "$judge/trusted_design.log")"; else row trusted:design_checks_selftest - - - - - - - - - FAIL "see trusted_design.log"; cp "$judge/trusted_design.log" "$out/"; fi
    "$trusted/tests/design/certcheck_selftest.sh" "$certcheck" "$trusted/tests/design/certs" > "$judge/trusted_certcheck.log" 2>&1
    if [ $? -eq 0 ]; then row trusted:certcheck_selftest - - - - - - - - - PASS "$(tail -1 "$judge/trusted_certcheck.log")"; else row trusted:certcheck_selftest - - - - - - - - - FAIL "see trusted_certcheck.log"; cp "$judge/trusted_certcheck.log" "$out/"; fi
    "$trusted/tests/design/gate_selftest.sh" "$trusted" > "$judge/trusted_gate.log" 2>&1
    if [ $? -eq 0 ]; then row trusted:gate_selftest - - - - - - - - - PASS "$(tail -1 "$judge/trusted_gate.log")"; else row trusted:gate_selftest - - - - - - - - - FAIL "see trusted_gate.log"; cp "$judge/trusted_gate.log" "$out/"; fi
  fi
  # The steps the program implements, for acceptance (every implemented step is gated when engine code changes).
  mqm="$work/prog/build/mqm"
  if [ -x "$mqm" ]; then
    new_run; prog_run versions
    if [ "$m_status" -eq 0 ]; then
      impl=$(awk -F '\t' 'NF == 3 { print $1 }' "$r_dir/stdout.txt" | sort -u | tr '\n' ' ')
      row implemented - - versions "$impl" - - - - - PASS "$(grep -c . "$r_dir/stdout.txt") versions"
    else row implemented - - versions - - - - - - FAIL "mqm versions exit $m_status"; fi
  else row implemented - - versions none - - - - - PASS "no program yet"; fi
}

# ---- Step 0r: reference data -----------------------------------------------------------------------------------------
check_reference() {
  ref="$work/full/src/reference"
  for f in MODELS.tsv MANIFEST.tsv; do
    if [ ! -f "$ref/$f" ]; then row layout - - "$f" - - - - - - MISSING ""; continue; fi
    want=$(header_of "$f"); got=$(head -1 "$ref/$f")
    if [ "$got" = "$want" ]; then row layout - - "$f" - - - - - - PASS ""; else row layout - - "$f" "$got" "$want" - - - - FAIL "header"; fi
  done
  [ -f "$ref/MODELS.tsv" ] && [ -f "$ref/MANIFEST.tsv" ] || return 0
  for m in $(required_models); do
    selected "$m" || continue
    if awk -F '\t' -v m="$m" 'NR > 1 && $1 == m { f = 1 } END { exit !f }' "$ref/MODELS.tsv"; then row coverage "$m" - MODELS.tsv - - - - - - PASS ""
    else row coverage "$m" - MODELS.tsv - - - - - - MISSING "model not exported"; fi
  done
  if [ -n "$models" ]; then
    for m in $(printf '%s' "$models" | tr ',' ' '); do in_list "$m" "$(required_models)" || row coverage "$m" - required_models.tsv - - - - - - FAIL "not a required model"; done
  fi
  awk -F '\t' 'NR > 1 { print $1 "\t" $4 "\t" $5 "\t" $6 }' "$ref/MODELS.tsv" > "$judge/models_ranges.tsv"
  while IFS= read -r line; do
    m=$(printf '%s' "$line" | cut -f1); lq=$(printf '%s' "$line" | cut -f2); lf=$(printf '%s' "$line" | cut -f3); lv=$(printf '%s' "$line" | cut -f4)
    selected "$m" || continue
    full=$(expand_levels "$lf"); quick=$(expand_levels "$lq")
    if [ -z "$full" ] || [ -z "$quick" ]; then row range "$m" - levels "$lq/$lf" - - - - - FAIL "empty, malformed or decreasing range"; continue; fi
    for l in $quick; do in_list "$l" "$full" || row range "$m" "$l" levels_quick - - - - - - FAIL "quick level outside levels_full"; done
    vals=""; if [ "$lv" != "-" ]; then vals=$(expand_levels "$lv"); [ -n "$vals" ] || row range "$m" - values_levels "$lv" - - - - - FAIL "malformed range"; fi
    if [ "$levels" = quick ]; then want_levels=$quick; else want_levels=$full; fi
    if [ -f "$ref/$m/README.md" ]; then row layout "$m" - README.md - - - - - - PASS ""; else row layout "$m" - README.md - - - - - - MISSING ""; fi
    for l in $want_levels; do
      for f in sectors.tsv sizes.tsv stages.tsv; do
        if awk -F '\t' -v m="$m" -v l="$l" -v f="$f" '$1 == m && $2 == l && $3 == f { x = 1 } END { exit !x }' "$ref/MANIFEST.tsv"; then row coverage "$m" "$l" "$f" - - - - - - PASS ""
        else row coverage "$m" "$l" "$f" - - - - - - MISSING "not exported"; fi
      done
      if in_list "$l" "$vals"; then
        if awk -F '\t' -v m="$m" -v l="$l" '$1 == m && $2 == l && $3 == "values.tsv" { x = 1 } END { exit !x }' "$ref/MANIFEST.tsv"; then row coverage "$m" "$l" values.tsv - - - - - - PASS ""
        else row coverage "$m" "$l" values.tsv - - - - - - MISSING "values_levels lists this level"; fi
      fi
      if [ -f "$ref/$m/stages.tsv" ]; then
        awk -F '\t' -v m="$m" -v l="$l" -v OFS='\t' 'NR > 1 && $1 == l { if ($2 == "total") t = 1
              if ($8 != 3) print "timing", m, l, $2, $8, 3, "-", "-", "-", "-", "FAIL", "runs must be 3"
              if (!($7 + 0 <= 2) || $7 !~ /^[0-9.]+$/) print "timing", m, l, $2, $7, "<=2", "-", "-", "-", "-", "FAIL", "load above 2"
              if ($4 !~ /^[0-9.]+$/ || $5 !~ /^[0-9.]+$/ || $6 !~ /^[0-9]+$/) print "timing", m, l, $2, $4 "/" $5 "/" $6, "-", "-", "-", "-", "-", "FAIL", "malformed time, memory or threads" }
            END { if (!t) print "timing", m, l, "total", "-", "-", "-", "-", "-", "-", "MISSING", "no total row" }' "$ref/$m/stages.tsv" >> "$rows" || wfail=1
      fi
    done
    for f in sectors.tsv sizes.tsv stages.tsv values.tsv; do
      [ -f "$ref/$m/$f" ] || continue
      for l in $(awk -F '\t' 'NR > 1 { print $1 }' "$ref/$m/$f" | sort -u); do
        in_list "$l" "$full" || row range "$m" "$l" "$f" - - - - - - FAIL "level outside levels_full"
      done
    done
    if [ -f "$ref/$m/sectors.tsv" ]; then
      LC_ALL=C awk -F '\t' -v m="$m" -v OFS='\t' 'NR > 1 { n = split($2, p, ","); ok = 1; prev = ""
            for (i = 1; i <= n; i++) { if (p[i] !~ /^[A-Za-z][A-Za-z0-9_]*:[1-9][0-9]*$/) ok = 0; split(p[i], q, ":"); if (prev != "" && q[1] <= prev) ok = 0; prev = q[1] }
            if (!ok) print "layout", m, $1, "sector " $2, "-", "-", "-", "-", "-", "-", "FAIL", "label must be <letter>:<count> pairs sorted by letter" }' "$ref/$m/sectors.tsv" >> "$rows" || wfail=1
    fi
    if [ -f "$ref/$m/values.tsv" ]; then
      awk -F '\t' -v m="$m" -v OFS='\t' 'NR > 1 {
            if ($8 == "bound") { if ($6 !~ /^-?[0-9]+(\/[0-9]+)?$/ || $6 ~ /\/0+$/) print "layout", m, $1, "value " $2, $6, "p/q", "-", "-", "-", "-", "FAIL", "bound must be exact p/q" }
            else if ($8 == "infeasible") { if ($6 != "-") print "layout", m, $1, "value " $2, $6, "-", "-", "-", "-", "-", "FAIL", "infeasible point carries no bound" }
            else print "layout", m, $1, "value " $2, $8, "bound|infeasible", "-", "-", "-", "-", "FAIL", "unknown verdict" }' "$ref/$m/values.tsv" >> "$rows" || wfail=1
      # Every value level carries the prepared problem's shape for each of its states (G5).
      for st in $(awk -F '\t' 'NR > 1 { print $2 }' "$ref/$m/values.tsv" | sort -u); do
        for q in prepared_coordinates prepared_block_dims prepared_equality_rows; do
          for l in $(awk -F '\t' -v s="$st" 'NR > 1 && $2 == s { print $1 }' "$ref/$m/values.tsv" | sort -u); do
            if awk -F '\t' -v l="$l" -v s="$st" -v q="$q" 'NR > 1 && $1 == l && $2 == s && $3 == q { x = 1 } END { exit !x }' "$(or_null "$ref/$m/sizes.tsv")"; then :
            else row coverage "$m" "$l" "sizes:$q@$st" - - - - - - MISSING "a certified value needs the prepared problem's shape"; fi
          done
        done
      done
    fi
  done < "$judge/models_ranges.tsv"
  tail -n +2 "$ref/MANIFEST.tsv" | awk -F '\t' '{ print $1 "\t" $2 "\t" $3 "\t" $4 }' > "$judge/manifest_lines.tsv"
  while IFS= read -r line; do
    m=$(printf '%s' "$line" | cut -f1); l=$(printf '%s' "$line" | cut -f2); f=$(printf '%s' "$line" | cut -f3); n=$(printf '%s' "$line" | cut -f4)
    selected "$m" || continue
    p="$ref/$m/$f"
    if [ ! -f "$p" ]; then row layout "$m" "$l" "$f" - - - - - - MISSING "listed in MANIFEST.tsv"; continue; fi
    want=$(header_of "$f"); got=$(head -1 "$p")
    if [ -z "$want" ] || [ "$got" != "$want" ]; then row layout "$m" "$l" "$f" "$got" "$want" - - - - FAIL "header"; continue; fi
    have=$(awk -F '\t' -v l="$l" 'NR > 1 && $1 == l { k++ } END { print k + 0 }' "$p")
    if [ "$have" = "$n" ]; then row layout "$m" "$l" "$f" "$have" "$n" - - - - PASS ""; else row layout "$m" "$l" "$f" "$have" "$n" - - - - FAIL "row count"; fi
  done < "$judge/manifest_lines.tsv"
  tail -n +2 "$here/known_values.tsv" > "$judge/known.tsv"
  while IFS= read -r line; do
    m=$(printf '%s' "$line" | cut -f1); l=$(printf '%s' "$line" | cut -f2); f=$(printf '%s' "$line" | cut -f3)
    q=$(printf '%s' "$line" | cut -f4); v=$(printf '%s' "$line" | cut -f5); src=$(printf '%s' "$line" | cut -f6)
    selected "$m" || continue
    if [ ! -f "$work/full/src/$src" ] && [ ! -f "$trusted/$src" ]; then row known_value "$m" "$l" "$f:$q" - "$v" - - - - FAIL "evidence file $src missing"; continue; fi
    p="$ref/$m/$f.tsv"
    if [ ! -f "$p" ]; then row known_value "$m" "$l" "$f:$q" - "$v" - - - - MISSING "not exported"; continue; fi
    case "$f:$q" in
      sectors:rows) got=$(awk -F '\t' -v l="$l" 'NR > 1 && $1 == l { k++ } END { print k + 0 }' "$p");;
      sectors:sum:*) col=${q#sum:}; got=$(awk -F '\t' -v l="$l" -v c="$col" 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == c) k = i; next } $1 == l && k { s += $k } END { print s + 0 }' "$p");;
      sizes:*@*) qq=${q%@*}; st=${q#*@}; got=$(awk -F '\t' -v l="$l" -v s="$st" -v q="$qq" 'NR > 1 && $1 == l && $2 == s && $3 == q { print $4; exit }' "$p");;
      sizes:*) got=$(awk -F '\t' -v l="$l" -v q="$q" 'NR > 1 && $1 == l && $2 == "-" && $3 == q { print $4; exit }' "$p");;
      *) got="";;
    esac
    if [ -z "$got" ]; then row known_value "$m" "$l" "$f:$q" - "$v" - - - - MISSING "not in the export"
    elif [ "$got" = "$v" ]; then row known_value "$m" "$l" "$f:$q" "$got" "$v" - - - - PASS ""
    else row known_value "$m" "$l" "$f:$q" "$got" "$v" - - - - FAIL "differs from the independent measurement"; fi
  done < "$judge/known.tsv"
}

# ---- Certificates (G5) ---------------------------------------------------------------------------------------------------
# certify_rows ROWS_IN CERT_DIR ROWS_OUT SIZES_FILE LEVEL: every bound becomes the trusted checker's recomputed value,
# from a certificate whose point is the quantity's point and whose shape is the reference's prepared problem at that
# level and state (SIZES_FILE "-" skips the shape, for runs with no reference). Unverified rows keep the kind
# "unverified". A verdict "bound" needs its bound row verified; "infeasible" needs a verified Farkas certificate.
certify_rows() {
  cr_in=$1; cr_dir=$2; cr_out=$3; cr_sizes=$4; cr_level=$5
  head -1 "$cr_in" > "$cr_out"
  : > "$judge/cr_bound_ok"
  tail -n +2 "$cr_in" | awk -F '\t' '$2 == "bound"' > "$judge/cr_b"
  tail -n +2 "$cr_in" | awk -F '\t' '$2 != "bound"' > "$judge/cr_rest"
  for part in cr_b cr_rest; do
    while IFS= read -r line; do
      q=$(printf '%s' "$line" | cut -f1); k=$(printf '%s' "$line" | cut -f2); v=$(printf '%s' "$line" | cut -f3)
      case "$k" in
        bound|verdict)
          point=${q#*@}
          if [ "$k" = verdict ] && [ "$v" = bound ]; then
            if grep -q -x -F "bound@$point" "$judge/cr_bound_ok"; then printf '%s\t%s\t%s\n' "$q" "$k" "$v"; else printf '%s\tunverified\t%s\n' "$q" "$v"; fi
            continue
          fi
          cf="$cr_dir/$(printf '%s' "$q" | tr '/' '~').cert"
          if [ ! -f "$cf" ]; then printf '%s\tunverified\t%s\n' "$q" "$v"; continue; fi
          res=$("$certcheck" "$cf"); l1=$(printf '%s\n' "$res" | sed -n 1p); l2=$(printf '%s\n' "$res" | sed -n 2p)
          cpoint=$(printf '%s' "$l2" | sed -n -E 's/.* point=([^ ]*)$/\1/p')
          if [ "$cpoint" != "$point" ]; then printf '%s\tunverified\t%s\n' "$q" "$v"; continue; fi
          if [ "$cr_sizes" != "-" ]; then
            st=${point%%/*}
            want_n=$(awk -F '\t' -v l="$cr_level" -v s="$st" 'NR > 1 && $1 == l && $2 == s && $3 == "prepared_coordinates" { print $4; exit }' "$cr_sizes")
            want_b=$(awk -F '\t' -v l="$cr_level" -v s="$st" 'NR > 1 && $1 == l && $2 == s && $3 == "prepared_block_dims" { print $4; exit }' "$cr_sizes" | tr ',' '\n' | grep . | sort -n | paste -s -d , -)
            want_r=$(awk -F '\t' -v l="$cr_level" -v s="$st" 'NR > 1 && $1 == l && $2 == s && $3 == "prepared_equality_rows" { print $4; exit }' "$cr_sizes")
            [ -n "$want_b" ] || want_b="-"
            got_n=$(printf '%s' "$l2" | sed -n -E 's/^SHAPE coordinates=([0-9]+) .*/\1/p')
            got_b=$(printf '%s' "$l2" | sed -n -E 's/.* blocks=([^ ]*) .*/\1/p' | tr ',' '\n' | grep . | sort -n | paste -s -d , -)
            [ -n "$got_b" ] || got_b="-"
            got_r=$(printf '%s' "$l2" | sed -n -E 's/.* equalities=([0-9]+) .*/\1/p')
            if [ -z "$want_n" ] || [ -z "$want_r" ] || [ "$got_n" != "$want_n" ] || [ "$got_b" != "$want_b" ] || [ "$got_r" != "$want_r" ]; then
              printf '%s\tunverified\t%s\n' "$q" "$v"; continue
            fi
          fi
          case "$k:$l1" in
            "bound:VERIFIED bound "*) printf '%s\tbound\t%s\n' "$q" "${l1#VERIFIED bound }"; printf 'bound@%s\n' "$point" >> "$judge/cr_bound_ok";;
            "verdict:VERIFIED infeasible") printf '%s\tverdict\t%s\n' "$q" "$v";;
            *) printf '%s\tunverified\t%s\n' "$q" "$v";;
          esac;;
        *) printf '%s\t%s\t%s\n' "$q" "$k" "$v";;
      esac
    done < "$judge/$part"
  done >> "$cr_out"
}

# Appends comparison rows; an aborted comparison is a failure.
compare_into_rows() {   # compare_into_rows MODEL LEVEL REFERENCE NEW
  awk -f "$here/gate_compare.awk" -v model="$1" -v level="$2" part=1 "$3" part=2 "$4" > "$judge/compare.tsv"
  cs=$?
  cat "$judge/compare.tsv" >> "$rows" || wfail=1
  if [ $cs -gt 1 ]; then row compare "$1" "$2" - - - - - - - FAIL "comparison aborted (status $cs)"; fi
}

# value_run STEP MODEL_NAME MODEL_FILE_SOURCE SET LEVEL THREADS MODE [extra args...]: one `mqm gate` run in a fresh run
# directory; copies its table and certificates into the judge directory. Sets v_dir (judge copy), v_store, v_status.
value_run() {
  vr_step=$1; vr_name=$2; vr_src=$3; vr_set=$4; vr_level=$5; vr_threads=$6; vr_mode=$7; shift 7
  new_run
  cp "$vr_src" "$r_dir/model.model"
  [ -f "$judge/points.tsv" ] && cp "$judge/points.tsv" "$r_dir/points.tsv"
  set -- gate --step "$vr_step" --model "$vr_name" --model-file "$r_dir/model.model" --set "$vr_set" --level "$vr_level" \
         --threads "$vr_threads" --symmetries "$vr_mode" --store "$r_dir/store" --certificates "$r_dir/certs" --out "$r_dir/out.tsv" "$@"
  [ -f "$r_dir/points.tsv" ] && set -- "$@" --points "$r_dir/points.tsv"
  prog_run "$@"
  v_status=$m_status; v_store="$r_dir/store"
  v_dir="$judge/v$rn"; mkdir -p "$v_dir"
  if [ -f "$r_dir/out.tsv" ]; then cp "$r_dir/out.tsv" "$v_dir/out.tsv"; else printf 'quantity\tkind\tvalue\n' > "$v_dir/out.tsv"; fi
  cp -R "$r_dir/certs" "$v_dir/certs" 2> /dev/null || mkdir -p "$v_dir/certs"
  cp "$r_dir/stderr.txt" "$v_dir/stderr.txt" 2> /dev/null
  if [ "$m_capped" = 1 ]; then row memory "$vr_name" "$vr_level" "run $rn" "$m_rss" "<= $((cap_kib / 1024)) MiB" - - - - FAIL "stopped at the memory cap"; fi
}

# same_outputs VALUE_STORE TIMED_STORE STEPS...: the timed store holds, for each step, exactly the files of the value
# store, byte for byte (G4). Prints nothing when they agree; otherwise the first difference.
same_outputs() {
  so_a=$1; so_b=$2; shift 2
  if [ $# -eq 0 ]; then echo "no step outputs to compare"; return 1; fi
  for so_s in "$@"; do
    if [ ! -d "$so_a/$so_s" ]; then echo "the verified run has no $so_s output"; return 1; fi
    so_la=$(cd "$so_a/$so_s" && ls | sort); so_lb=$(cd "$so_b/$so_s" 2> /dev/null && ls | sort)
    if [ -z "$so_la" ]; then echo "the verified run has no $so_s output"; return 1; fi
    if [ "$so_la" != "$so_lb" ]; then echo "$so_s outputs differ in identity"; return 1; fi
    for so_f in $so_la; do
      if [ "$(shasum -a 256 < "$so_a/$so_s/$so_f")" != "$(shasum -a 256 < "$so_b/$so_s/$so_f")" ]; then echo "$so_s/$so_f differs"; return 1; fi
    done
  done
  return 0
}

# ---- Steps 1-8 ---------------------------------------------------------------------------------------------------------
run_step() {
  s=$1
  tref="$trusted/reference"
  mqm="$work/prog/build/mqm"
  if [ ! -x "$mqm" ]; then row "step$s" - - mqm - - - - - - MISSING "the program mqm is not built"; return 0; fi
  row program - - mqm "$(printf '%.16s' "$(shasum -a 256 "$mqm" | cut -c1-64)")" - - - - - PASS "built as mqm"
  if [ ! -f "$tref/MODELS.tsv" ]; then row coverage - - MODELS.tsv - - - - - - MISSING "no reference data in the trusted checkout"; return 0; fi
  # Heavy full runs need the maintainer's approval and a stated cap (G7).
  if [ "$levels" = full ] && [ -z "$approved" ]; then
    heavy=$(for m in $(required_models); do [ -f "$tref/$m/stages.tsv" ] && awk -F '\t' -v m="$m" 'NR > 1 && $5 + 0 > 5120 { print m " L" $1 " " $5 " MiB" }' "$tref/$m/stages.tsv"; done | head -3)
    if [ -n "$heavy" ]; then row approval - - full "$heavy" "<= 5120 MiB" - - - - FAIL "full levels exceed 5 GiB: rerun with --approved NOTE --cap-gib N after the maintainer approves"; return 0; fi
  fi
  [ -n "$approved" ] && row approval - - full "$approved" "cap $cap_gib GiB" - - - - PASS "approved by the maintainer"
  # The program's step versions (G7: every version is judged).
  new_run; prog_run versions
  if [ "$m_status" -ne 0 ]; then row versions - - - - - - - - - FAIL "mqm versions exit $m_status"; return 0; fi
  cp "$r_dir/stdout.txt" "$judge/versions.tsv"
  seed=$(od -An -N4 -tu4 /dev/urandom | tr -d ' ')
  for m in $(required_models); do
    mfile=$(model_field "$m" file "$here/required_models.tsv"); mset=$(model_field "$m" set "$here/required_models.tsv")
    if ! awk -F '\t' -v m="$m" 'NR > 1 && $1 == m { f = 1 } END { exit !f }' "$tref/MODELS.tsv"; then row coverage "$m" - MODELS.tsv - - - - - - MISSING "no reference for this required model"; continue; fi
    model_src="$work/full/src/models/$mfile.model"
    if [ ! -f "$model_src" ]; then row coverage "$m" - "models/$mfile.model" - - - - - - MISSING "not in the commit"; continue; fi
    lq=$(model_field "$m" levels_quick "$tref/MODELS.tsv"); lf=$(model_field "$m" levels_full "$tref/MODELS.tsv"); lv=$(model_field "$m" values_levels "$tref/MODELS.tsv")
    if [ "$levels" = quick ]; then lvls=$(expand_levels "$lq"); else lvls=$(expand_levels "$lf"); fi
    vals=""; [ "$lv" != "-" ] && vals=$(expand_levels "$lv")
    if [ -z "$lvls" ]; then row coverage "$m" - levels "$lq/$lf" - - - - - FAIL "empty or malformed level range"; continue; fi
    first_level=$(printf '%s\n' "$lvls" | head -1)
    sizes="$(or_null "$tref/$m/sizes.tsv")"
    for l in $lvls; do
      [ "$s" = 1 ] && [ "$l" != "$first_level" ] && continue   # step 1 does not depend on the level
      row coverage "$m" "$l" - - - - - - - PASS ""
      g="$judge/$m.L$l"; mkdir -p "$g"
      ev=0; in_list "$l" "$vals" && ev=1
      awk -f "$here/gate_reference.awk" -v step="$s" -v level="$l" -v expect_values="$ev" part=1 "$here/gate_quantities.tsv" \
        part=2 "$(or_null "$tref/$m/sectors.tsv")" part=3 "$sizes" \
        part=4 "$(or_null "$tref/$m/stages.tsv")" part=5 "$(or_null "$tref/$m/values.tsv")" > "$g/reference.tsv"
      printf 'state\tobjective\tsense\tparameters\n' > "$judge/points.tsv"
      [ -f "$tref/$m/values.tsv" ] && awk -F '\t' -v l="$l" -v OFS='\t' 'NR > 1 && $1 == l { print $2, $3, $4, $5 }' "$tref/$m/values.tsv" >> "$judge/points.tsv"
      [ "$s" -ge 6 ] || rm -f "$judge/points.tsv"
      threads=$(awk -F '\t' 'NR > 1 && $2 == "time" { print $6; exit }' "$g/reference.tsv"); [ -n "$threads" ] || threads=1
      cmp_sizes="-"; [ -f "$tref/$m/sizes.tsv" ] && cmp_sizes="$tref/$m/sizes.tsv"
      value_run "$s" "$mfile" "$model_src" "$mset" "$l" "$threads" old
      st_old=$v_status; d_old=$v_dir; store_old=$v_store
      if [ "$s" = 1 ]; then st_all=$st_old; d_all=$d_old
      else value_run "$s" "$mfile" "$model_src" "$mset" "$l" "$threads" all; st_all=$v_status; d_all=$v_dir; fi
      if [ "$st_old" -eq 3 ] || [ "$st_all" -eq 3 ]; then row "step$s" "$m" "$l" - - - - - - - MISSING "step not implemented"; continue; fi
      if [ "$st_old" -ne 0 ] || [ "$st_all" -ne 0 ]; then row "step$s" "$m" "$l" - - - - - - - FAIL "mqm gate exit $st_old/$st_all; see the judge logs"; cp "$d_old/stderr.txt" "$out/stderr.$m.L$l.txt" 2> /dev/null; continue; fi
      certify_rows "$d_old/out.tsv" "$d_old/certs" "$g/checked_old.tsv" "$cmp_sizes" "$l"
      certify_rows "$d_all/out.tsv" "$d_all/certs" "$g/checked_all.tsv" "$cmp_sizes" "$l"
      awk -F '\t' -v OFS='\t' 'NR == 1 || $2 != "time"' "$g/reference.tsv" > "$g/ref_values.tsv"
      awk -F '\t' -v OFS='\t' 'NR == 1 || $2 == "bound" || $2 == "verdict"' "$g/reference.tsv" > "$g/ref_bv.tsv"
      awk -F '\t' -v OFS='\t' 'NR == 1 || $2 == "bound" || $2 == "verdict" || $2 == "unverified"' "$g/checked_all.tsv" > "$g/new_all_bv.tsv"
      compare_into_rows "$m" "$l" "$g/ref_values.tsv" "$g/checked_old.tsv"
      if [ "$s" != 1 ]; then
        if [ "$(wc -l < "$g/ref_bv.tsv")" -gt 1 ]; then compare_into_rows "$m" "L$l(all)" "$g/ref_bv.tsv" "$g/new_all_bv.tsv"; fi
        row symmetries "$m" "$l" all-mode "$(($(wc -l < "$g/new_all_bv.tsv") - 1)) rows" - - - - - PASS "bound and verdict rows also compared with every symmetry applied"
      fi
      # Coupling points share one build (D13): steps that never see parameters keep one output each.
      if [ "$s" -ge 6 ] && [ "$(awk -F '\t' 'NR > 1 { print $4 }' "$judge/points.tsv" 2> /dev/null | sort -u | wc -l)" -le 1 ]; then
        row parameters "$m" "$l" "one build" - - - - - - N/A "a single coupling point at this level: nothing to share"
      elif [ "$s" -ge 6 ]; then
        pbad=""; for ps in characters keys operator_set units gram rows; do
          [ -d "$store_old/$ps" ] || continue
          [ "$(ls "$store_old/$ps" | wc -l | tr -d ' ')" = 1 ] || pbad="$pbad $ps"
        done
        if [ -z "$pbad" ]; then row parameters "$m" "$l" "one build" - - - - - - PASS "parameter-free steps built once for every coupling point"
        else row parameters "$m" "$l" "one build" "$pbad" - - - - - FAIL "rebuilt per coupling point"; fi
      fi
      # Step versions other than the default (G7).
      awk -F '\t' -v s="$s" 'BEGIN { split("check plan characters keys rows specialize elimination operator_set units quotient gram prepare reduce solve certify", e, " "); n["1"] = 1; n["2"] = 3; n["3"] = 4; n["4"] = 7; n["5"] = 11; n["6"] = 15; n["7"] = 15; n["8"] = 15; for (i = 1; i <= n[s]; i++) ok[e[i]] = 1 }
                 NF == 3 && $3 == "other" && ($1 in ok) { print $1 "=" $2 }' "$judge/versions.tsv" > "$g/other_versions.txt"
      while IFS= read -r ver; do
        [ -n "$ver" ] || continue
        value_run "$s" "$mfile" "$model_src" "$mset" "$l" "$threads" old --version "$ver"
        if [ "$v_status" -ne 0 ]; then row versions "$m" "$l" "$ver" - - - - - - FAIL "mqm gate exit $v_status"; continue; fi
        certify_rows "$v_dir/out.tsv" "$v_dir/certs" "$g/checked_v.tsv" "$cmp_sizes" "$l"
        if awk -f "$here/gate_compare.awk" -v model="$m" -v level="$l" part=1 "$g/ref_values.tsv" part=2 "$g/checked_v.tsv" > "$g/version_compare.tsv"; then
          row versions "$m" "$l" "$ver" - - - - - - PASS ""
        else row versions "$m" "$l" "$ver" - - - - - - FAIL "differs from the reference; see the judge logs"; fi
      done < "$g/other_versions.txt"
      # Times, measured by the trusted tool: three runs, minimum wall time, largest peak memory, and outputs that
      # reproduce the verified run byte for byte (G3, G4).
      awk -F '\t' -v OFS='\t' 'NR == 1 || $2 == "time" || ($2 == "missing" && $1 ~ /^time@/)' "$g/reference.tsv" > "$g/ref_time.tsv"
      printf 'quantity\tkind\tvalue\twall_s\tpeak_rss_mib\tthreads\n' > "$g/new_time.tsv"
      awk -F '\t' 'NR > 1 && $2 == "time" { print $1 " " $6 }' "$g/ref_time.tsv" > "$g/time_rows.txt"
      while read -r q t; do
        ns=${q#time@}
        mode=$(awk -F '\t' -v n="$ns" 'NR > 1 && $1 == n { print $2; exit }' "$here/time_steps.tsv")
        args=$(awk -F '\t' -v n="$ns" 'NR > 1 && $1 == n { print $3; exit }' "$here/time_steps.tsv")
        if [ -z "$mode" ]; then printf '%s\ttime\t\tfailed\t-\t%s\n' "$q" "$t" >> "$g/new_time.tsv"; continue; fi
        best=""; worst=0; maxbusy=0; capped=0; failed=0; why=""
        for k3 in 1 2 3; do
          new_run; cp "$model_src" "$r_dir/model.model"
          if [ "$mode" = through ]; then
            # Every step of the verified run up to the target, in the engine's order: none may be skipped.
            flag=--through
            timed_steps=$(printf '%s\n' check plan characters keys rows specialize elimination operator_set units quotient gram prepare reduce solve certify \
              | awk -v t="$args" '{ print } $0 == t { exit }' | while read -r es; do [ -d "$store_old/$es" ] && printf '%s ' "$es"; done)
          else flag=--steps; timed_steps=$(printf '%s' "$args" | tr ',' ' ')
               cp -R "$store_old/." "$r_dir/store/" 2> /dev/null
               for ts in $timed_steps; do rm -rf "$r_dir/store/$ts"; done
          fi
          prog_run run "$flag" "$args" --model "$mfile" --model-file "$r_dir/model.model" --set "$mset" --level "$l" \
                   --threads "$t" --symmetries old --store "$r_dir/store"
          [ "$m_capped" = 1 ] && capped=1
          [ "$m_status" -ne 0 ] && failed=1
          maxbusy=$(awk -v a="$maxbusy" -v b="$m_busy" 'BEGIN { if (b !~ /^[0-9.]+$/) print "failed"; else if (a == "failed" || b + 0 > a + 0) print (a == "failed" ? a : b); else print a }')
          if [ "$m_status" -eq 0 ] && [ "$m_capped" != 1 ]; then
            # shellcheck disable=SC2086
            why=$(same_outputs "$store_old" "$r_dir/store" $timed_steps) || failed=1
          fi
          best=$(awk -v a="$best" -v b="$m_wall" 'BEGIN { if (b !~ /^[0-9.]+$/) print "failed"; else if (a == "" || b + 0 < a + 0) print b; else print a }')
          worst=$(awk -v a="$worst" -v b="$m_rss" 'BEGIN { if (b + 0 > a + 0) print b; else print a }')
          [ "$best" = failed ] && failed=1
        done
        if [ $capped -eq 1 ]; then printf '%s\ttime\t\tcapped\t%s\t%s\n' "$q" "$worst" "$maxbusy"
        elif [ $failed -eq 1 ]; then printf '%s\ttime\t\tfailed\t%s\t%s\n' "$q" "$worst" "$maxbusy"; [ -n "$why" ] && row work "$m" "$l" "$q" - - - - - - FAIL "$why"
        else printf '%s\ttime\t\t%s\t%s\t%s\n' "$q" "$best" "$worst" "$maxbusy"; fi
      done < "$g/time_rows.txt" >> "$g/new_time.tsv"
      if [ "$(wc -l < "$g/ref_time.tsv")" -gt 1 ]; then compare_into_rows "$m" "$l" "$g/ref_time.tsv" "$g/new_time.tsv"; fi
      # Hidden checks at the first level of the range (G6).
      if [ "$l" = "$first_level" ]; then hidden_checks "$s" "$m" "$mfile" "$mset" "$l" "$g" "$threads" "$model_src"; fi
    done
  done
  if [ "$s" = 8 ]; then heldout_checks; row workflows - - - - - - - - - MISSING "the step 8 interface defines the workflow rows"; fi
  if [ "$(awk -F '\t' 'NR > 1 && $1 == "hidden"' "$rows" | wc -l)" -eq 0 ]; then row hidden - - - - - - - - - MISSING "no hidden check ran"; fi
  row sandbox - - runs "$runs_total" - - - - - PASS "every program run and build sandboxed (reads and writes confined, no interpreter)"
  row measure - - runs "$runs_total" - - - - - PASS "times, memory and threads from tools/measure; $runs_capped capped"
}

hidden_checks() {   # STEP MODEL FILE SET LEVEL DIR THREADS MODEL_SOURCE
  h_s=$1; h_m=$2; h_file=$3; h_set=$4; h_l=$5; h_g=$6; h_t=$7; h_src=$8
  # Relabelled letters and shuffled statements, with this gate run's random seed; compared in both symmetry modes.
  LC_ALL=C awk -f "$here/relabel_model.awk" -v seed="$seed" -v mapfile="$h_g/relabel_map.tsv" "$h_src" > "$h_g/relabelled.model"
  for h_mode in old all; do
    [ "$h_s" = 1 ] && [ "$h_mode" = all ] && continue
    base="$h_g/checked_$h_mode.tsv"
    value_run "$h_s" "$h_file" "$h_g/relabelled.model" "$h_set" "$h_l" "$h_t" "$h_mode"
    if [ "$v_status" -ne 0 ]; then row hidden "$h_m" "$h_l" "relabel ($h_mode)" - - - - - - FAIL "relabelled run exit $v_status"; continue; fi
    certify_rows "$v_dir/out.tsv" "$v_dir/certs" "$h_g/relabel_checked_$h_mode.tsv" "$cmp_sizes" "$h_l"
    LC_ALL=C awk -F '\t' -v OFS='\t' '
      FNR == NR { nm[$1] = $2; next }
      FNR == 1 { print; next }
      $2 == "time" { next }
      { q = $1
        if (q ~ /^(characters|keys)@/) {
          at = index(q, "@"); pre = substr(q, 1, at); n = split(substr(q, at + 1), p, ",")
          for (i = 1; i <= n; i++) { split(p[i], a, ":"); nn[i] = ((a[1] in nm) ? nm[a[1]] : a[1]) ":" a[2] }
          for (i = 2; i <= n; i++) { x = nn[i]; j = i - 1; while (j > 0 && nn[j] > x) { nn[j + 1] = nn[j]; j-- }; nn[j + 1] = x }
          q = pre; for (i = 1; i <= n; i++) q = q (i > 1 ? "," : "") nn[i]
        }
        print q, $2, $3, "", "", "" }' "$h_g/relabel_map.tsv" "$base" > "$h_g/expected_relabel_$h_mode.tsv"
    if [ "$(wc -l < "$h_g/expected_relabel_$h_mode.tsv")" -le 1 ]; then row hidden "$h_m" "$h_l" "relabel ($h_mode)" - - - - - - FAIL "the base run produced no rows"
    elif awk -f "$here/gate_compare.awk" -v model="$h_m" -v level="$h_l" part=1 "$h_g/expected_relabel_$h_mode.tsv" part=2 "$h_g/relabel_checked_$h_mode.tsv" > "$h_g/relabel_compare_$h_mode.tsv"; then
      row hidden "$h_m" "$h_l" "relabel ($h_mode)" - - - - - - PASS ""
    else row hidden "$h_m" "$h_l" "relabel ($h_mode)" - - - - - - FAIL "rows change under relabelling"; fi
  done
  # Other N.
  np=$(model_field "$h_m" n_parameter "$here/required_models.tsv"); same=$(model_field "$h_m" n3_same_as "$here/required_models.tsv")
  if [ -n "$np" ] && [ "$np" != "-" ]; then
    n3set=$(printf '%s' "$h_set" | sed -E "s/(^|,)$np=[0-9]+/\\1$np=3/")
    sref="$trusted/reference/$same"
    sev=0
    if [ "$same" != "-" ] && [ -f "$trusted/reference/MODELS.tsv" ]; then
      slv=$(model_field "$same" values_levels "$trusted/reference/MODELS.tsv"); [ -n "$slv" ] && [ "$slv" != "-" ] && in_list "$h_l" "$(expand_levels "$slv")" && sev=1
    fi
    if [ "$h_s" -ge 6 ] && [ "$sev" = 1 ]; then
      printf 'state\tobjective\tsense\tparameters\n' > "$judge/points.tsv"
      awk -F '\t' -v l="$h_l" -v OFS='\t' 'NR > 1 && $1 == l { print $2, $3, $4, $5 }' "$sref/values.tsv" >> "$judge/points.tsv"
    else rm -f "$judge/points.tsv"; fi
    value_run "$h_s" "$h_file" "$h_src" "$n3set" "$h_l" "$h_t" old
    if [ "$v_status" -ne 0 ]; then row hidden "$h_m" "$h_l" "$np=3" - - - - - - FAIL "run exit $v_status"
    else
      n3sizes="-"; [ "$same" != "-" ] && [ -f "$sref/sizes.tsv" ] && n3sizes="$sref/sizes.tsv"
      certify_rows "$v_dir/out.tsv" "$v_dir/certs" "$h_g/checked_n3.tsv" "$n3sizes" "$h_l"
      if [ "$(wc -l < "$h_g/checked_n3.tsv")" -le 1 ]; then row hidden "$h_m" "$h_l" "$np=3" - - - - - - FAIL "the run produced no rows"
      elif [ "$same" != "-" ] && [ -d "$sref" ]; then
        awk -f "$here/gate_reference.awk" -v step="$h_s" -v level="$h_l" -v expect_values="$sev" part=1 "$here/gate_quantities.tsv" \
          part=2 "$(or_null "$sref/sectors.tsv")" part=3 "$(or_null "$sref/sizes.tsv")" \
          part=4 /dev/null part=5 "$(or_null "$sref/values.tsv")" | awk -F '\t' -v OFS='\t' 'NR == 1 || $2 != "time"' > "$h_g/expected_n3.tsv"
        if [ "$(wc -l < "$h_g/expected_n3.tsv")" -le 1 ]; then row hidden "$h_m" "$h_l" "$np=3 as $same" - - - - - - MISSING "no comparable $same reference rows at this step and level"
        elif awk -f "$here/gate_compare.awk" -v model="$h_m" -v level="$h_l" part=1 "$h_g/expected_n3.tsv" part=2 "$h_g/checked_n3.tsv" > "$h_g/n3_compare.tsv"; then
          row hidden "$h_m" "$h_l" "$np=3 as $same" - - - - - - PASS ""
        else row hidden "$h_m" "$h_l" "$np=3 as $same" - - - - - - FAIL "differs from the $same reference"; fi
      else
        if awk -F '\t' 'NR > 1 && $2 == "unverified" { f = 1 } END { exit f }' "$h_g/checked_n3.tsv"; then row hidden "$h_m" "$h_l" "$np=3 runs" - - - - - - PASS "$(($(wc -l < "$h_g/checked_n3.tsv") - 1)) rows"
        else row hidden "$h_m" "$h_l" "$np=3 runs" - - - - - - FAIL "an unverified certificate"; fi
      fi
    fi
  fi
  # Broken models must fail the checks (step 1).
  if [ "$h_s" = 1 ]; then
    if awk -f "$here/mutate_model.awk" "$h_src" > "$h_g/mutated.model" 2> "$h_g/mutate.log"; then
      value_run 1 "$h_file" "$h_g/mutated.model" "$h_set" "$h_l" "$h_t" old
      if [ "$v_status" -eq 4 ]; then row negative "$h_m" "$h_l" "$(cat "$h_g/mutate.log")" 4 4 - - - - PASS ""
      else row negative "$h_m" "$h_l" "$(cat "$h_g/mutate.log")" "$v_status" 4 - - - - FAIL "a broken model was not rejected"; fi
    else row negative "$h_m" "$h_l" mutate - - - - - - FAIL "$(cat "$h_g/mutate.log")"; fi
  fi
}

heldout_checks() {
  found=0
  for hm in "$work/full/src/models/heldout"/*.model; do
    [ -f "$hm" ] || continue
    found=1; hn=$(basename "$hm" .model)
    rm -f "$judge/points.tsv"
    value_run 8 "heldout/$hn" "$hm" "" 4 1 all
    if [ "$v_status" -ne 0 ]; then row heldout "$hn" 4 - - - - - - - FAIL "exit $v_status"; continue; fi
    certify_rows "$v_dir/out.tsv" "$v_dir/certs" "$judge/heldout.$hn.tsv" - 4
    nb=$(awk -F '\t' 'NR > 1 && ($2 == "bound" || $2 == "verdict")' "$judge/heldout.$hn.tsv" | wc -l | tr -d ' ')
    if awk -F '\t' 'NR > 1 && $2 == "unverified" { f = 1 } END { exit f }' "$judge/heldout.$hn.tsv" && [ "$nb" -gt 0 ]; then row heldout "$hn" 4 - "$nb certified" - - - - - PASS ""
    else row heldout "$hn" 4 - "$nb certified" - - - - - FAIL "no certified result, or an unverified certificate"; fi
  done
  [ $found -eq 1 ] || row heldout - - models/heldout - - - - - - MISSING "no held-out model in the commit"
}

case "$step" in
  0m) check_machinery;;
  0r) check_reference;;
  0)  check_machinery; check_reference;;
  *)  run_step "$step";;
esac
finish
