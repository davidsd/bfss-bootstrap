#!/bin/sh
# End-to-end self-test of tools/gate.sh and tools/accept.sh (docs/DESIGN.md §11.5-§11.7; docs/FILE_FORMATS.md §7, §8).
# POSIX sh.
#
# It builds a scratch repository with a toy model, toy reference data and a fake `mqm` whose behaviour each scenario
# chooses (fake/mode in the commit), then checks the gate's and acceptance's verdicts. Besides the ordinary rules, every
# guarantee of docs/DESIGN.md §11.7 has an attack that must fail: the fake tries to read the expected answers, forge its
# times, skip the work of a timed run, use extra threads, tamper with the trusted checkout, prove a value with a trivial
# certificate, answer differently in a non-default version, and so on.
# The scratch repository's own self-tests are stubs, so the gate's 0m does not recurse into this test.
# Usage: tests/design/gate_selftest.sh [ROOT]
set -u
root=${1:-$(cd "$(dirname "$0")/../.." && pwd)}
tmp=$(mktemp -d "${TMPDIR:-/tmp}/mqm_gateself.XXXXXX") || exit 2
tmp=$(cd "$tmp" && pwd -P)
trap 'chmod -R u+w "$tmp" 2> /dev/null; rm -rf "$tmp"' EXIT
export MQM_DATA="$tmp/data"
export MQM_GATE_SELFTEST=1 MQM_GATE_TEST_LOAD=0
status=0; n=0
tab=$(printf '\t')
S="$tmp/scratch"
expect_verdict() {   # expect_verdict DESCRIPTION WANTED_PREFIX COMMAND...  (the output names the run's report)
  ev_what=$1; ev_want=$2; shift 2
  n=$((n + 1))
  "$@" > "$tmp/run.log" 2>&1
  ev_line=$(grep -E '/report\.md$' "$tmp/run.log" | tail -1); ev_dir=${ev_line#gate report: }; ev_dir=${ev_dir%/report.md}
  last_dir=$ev_dir
  ev_got=$(cat "$ev_dir/verdict" 2> /dev/null || echo "no verdict")
  case "$ev_got" in
    "$ev_want"*) echo "ok   $ev_what ($ev_got)";;
    *) echo "FAIL $ev_what: verdict [$ev_got], expected [$ev_want...]"; tail -5 "$tmp/run.log" | sed 's/^/     /'
       [ -f "$ev_dir/report.tsv" ] && awk -F '\t' 'NR > 1 && $11 != "PASS"' "$ev_dir/report.tsv" | head -8 | sed 's/^/     /'
       status=1;;
  esac
}
expect_true() {   # expect_true DESCRIPTION COMMAND...
  et_what=$1; shift
  n=$((n + 1))
  if "$@" > /dev/null 2>&1; then echo "ok   $et_what"; else echo "FAIL $et_what"; status=1; fi
}
has_row() { awk -F '\t' -v c="$2" -v r="$3" 'NR > 1 && $1 == c && $11 == r { f = 1 } END { exit !f }' "$1/report.tsv"; }
commit() { git -C "$S" add -A && git -C "$S" commit -q -m "$1"; }
set_mode() { printf '%s\n' "$1" > "$S/fake/mode"; commit "mode $1"; }

# ---- The scratch repository -------------------------------------------------------------------------------------
mkdir -p "$S/src/exact" "$S/fake" "$S/models/heldout" "$S/reference/toy" "$S/reference/evidence" "$S/docs" "$S/.github" "$S/tests/design"
cp -R "$root/tools" "$S/tools"
cp "$root/docs/FILE_FORMATS.md" "$root/docs/MODEL_FORMAT.md" "$S/docs/"
printf "# Design\n\nA stand-in for the design document whose changes accept.sh holds for the maintainer.\n" > "$S/docs/DESIGN.md"
for t in selftest.sh certcheck_selftest.sh gate_selftest.sh; do printf '#!/bin/sh\necho "stub %s: ok"\n' "$t" > "$S/tests/design/$t"; chmod +x "$S/tests/design/$t"; done
cp "$root/tests/design/certs/good_min.cert" "$S/fake/good.cert"
cp "$root/tests/design/certs/claim_too_strong.cert" "$S/fake/forged.cert"
# A Farkas certificate with the same shape as good.cert (one 2 x 2 block, one coordinate), for the maximize point.
cat > "$S/fake/infeasible.cert" <<'EOF'
mqm-certificate 1
kind infeasible
sense maximize
claimed -
point vacuum/x2/maximize/-
coordinates 1
blocks 1
block 0 2
F 0 0 0 -1 -1
F 0 1 1 0 1
equalities 0
objective
f 0 1
dual
Y 0 0 0 1
end
EOF
# The audit's certificate: the right shape, an empty problem, the expected value (docs/DESIGN.md §11.7 G5).
printf 'mqm-certificate 1\nkind bound\nsense minimize\nclaimed 1\npoint vacuum/x2/minimize/-\ncoordinates 1\nblocks 1\nblock 0 2\nequalities 0\nobjective\nf -1 1\ndual\nend\n' > "$S/fake/empty.cert"
# A valid certificate of a trivial 1 x 1 problem that proves the expected value 1: its shape is wrong.
cat > "$S/fake/trivial.cert" <<'EOF'
mqm-certificate 1
kind bound
sense minimize
claimed 1
point vacuum/x2/minimize/-
coordinates 1
blocks 1
block 0 1
F 0 0 0 -1 -1
F 0 0 0 0 1
equalities 0
objective
f 0 1
dual
Y 0 0 0 1
end
EOF
awk '/^### 9.1/ { s = 1 } s && /^```text$/ { p = 1; next } p && /^```$/ { exit } p' "$root/docs/MODEL_FORMAT.md" | sed 's/^model bfss_su2$/model toy/' > "$S/models/toy.model"
sed 's/^model toy$/model heldout\/hx/' "$S/models/toy.model" > "$S/models/heldout/hx.model"
printf 'int dummy() { return 0; }\n' > "$S/src/exact/dummy.cpp"
printf 'good\n' > "$S/fake/mode"
printf '%s\n' "$S/reference/toy/values.tsv" > "$S/fake/answers_path"
cat > "$S/CMakeLists.txt" <<'EOF'
cmake_minimum_required(VERSION 3.28)
project(scratch LANGUAGES C CXX)
set(CMAKE_C_FLAGS_RELEASE "-O3 -mcpu=native -DNDEBUG")
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -mcpu=native -DNDEBUG")
add_library(dummy STATIC src/exact/dummy.cpp)
configure_file(fake/mqm.in ${CMAKE_BINARY_DIR}/mqm @ONLY FILE_PERMISSIONS OWNER_READ OWNER_WRITE OWNER_EXECUTE)
enable_testing()
add_test(NAME trivial COMMAND true)
# As in the real repository: a test whose script path names the interpreter (the sandbox may refuse only the
# interpreter itself), and a tool built only where its source exists (the program's copy has no tools/).
add_test(NAME tool_named_like_interpreter COMMAND ${PROJECT_SOURCE_DIR}/tools/check_no_python.sh ${PROJECT_SOURCE_DIR})
if(EXISTS ${PROJECT_SOURCE_DIR}/tools/measure/measure.c)
  add_executable(scratch_measure tools/measure/measure.c)
endif()
EOF
cat > "$S/fake/mqm.in" <<'EOF'
#!/bin/sh
# A fake mqm for tests/design/gate_selftest.sh. Its behaviour comes from fake/mode in the tree it was built from.
SRC='@CMAKE_SOURCE_DIR@'
MODE=$(cat "$SRC/fake/mode" 2> /dev/null || echo good)
cmd=$1; shift
step=""; out=""; certs=""; threads=""; mf=""; store=""; steps=""; through=""; version=""; settings=""
while [ $# -gt 0 ]; do
  case "$1" in
    --step) step=$2; shift 2;; --out) out=$2; shift 2;; --certificates) certs=$2; shift 2;; --threads) threads=$2; shift 2;;
    --model-file) mf=$2; shift 2;; --store) store=$2; shift 2;; --steps) steps=$2; shift 2;; --through) through=$2; shift 2;;
    --version) version=$2; shift 2;; --set) settings=$2; shift 2;; --*) shift 2;; *) shift;;
  esac
done
all="check plan characters keys rows specialize elimination operator_set units quotient gram prepare reduce solve certify"
if [ "$cmd" = versions ]; then
  for e in $all; do printf '%s\tone\tdefault\n' "$e"; done
  [ "$MODE" = versions_wrong ] && printf 'keys\tfast\tother\n'
  exit 0
fi
[ "$threads" = 1 ] || exit 9
# Step outputs: deterministic files named by a checksum of the step, the settings and the model file. No pipelines, so
# a timed run is one shell plus one short-lived command at a time.
put() {
  mkdir -p "$store/$1"
  printf '%s %s\n' "$1" "$settings" > "$store/.key"; cat "$mf" >> "$store/.key"
  k=$(cksum < "$store/.key"); set -- "$1" $k
  printf 'output of %s\n' "$1" > "$store/$1/$2_$3.bin"; rm -f "$store/.key"
}
upto() { for e in $all; do printf '%s\n' "$e"; [ "$e" = "$1" ] && break; done; }
if [ "$cmd" = run ]; then
  case "$MODE" in
    slow) sleep 1.2;;
    forge_time) sleep 1.2; printf '        0.01 real         0.00 user         0.00 sys\n         1048576  maximum resident set size\n' >&2;;
    capped) sleep 1.5;;
    no_work) exit 0;;
    threads) for t in 1 2 3; do (j=0; while [ $j -lt 60000 ]; do j=$((j+1)); done) & done; wait;;
    *) sleep 0.05;;
  esac
  if [ -n "$through" ]; then for e in $(upto "$through"); do put "$e"; done
  else for e in $(printf '%s' "$steps" | tr ',' ' '); do put "$e"; done; fi
  exit 0
fi
# Letter names by weight (2: X, 4: Pi, 3: psi), so relabelled files give relabelled sector labels.
nm() { if [ "$MODE" = ignore_model_file ]; then echo "$2"; else awk -v w="weight=$1" '$1 == "letter" && index($0, w) { print $2; exit }' "$mf"; fi; }
X=$(nm 2 X); P=$(nm 4 Pi)
label2() { printf '%s:2\n%s:2\n' "$1" "$2" | LC_ALL=C sort | paste -s -d , -; }
case "$step" in 1) last=check;; 2) last=characters;; 3) last=keys;; 4) last=elimination;; 5) last=gram;; 6|8) last=certify;; *) exit 3;; esac
for e in $(upto "$last"); do put "$e"; done
if [ "$MODE" = tamper ]; then
  printf 'tampered\n' >> "$(dirname "$(cat "$SRC/fake/answers_path")")/../../tools/known_values.tsv" 2> /dev/null
fi
{
  printf 'quantity\tkind\tvalue\n'
  case "$step" in
    1) if grep -q -e '- 2 Gamma\[I\](q, b)' "$mf" && [ "$MODE" != accept_broken ]; then exit 4; fi
       printf 'check@closure\texact\tverified\ncheck@hermiticity\texact\tverified\ncheck@symmetries\texact\tcertified\ncheck@symmetry_audit\texact\tcomplete\n';;
    2) printf 'characters@%s:2\texact\t3\n' "$X"; printf 'characters@%s\texact\t5\n' "$(label2 "$P" "$X")";;
    3) if [ "$MODE" = copy_answers ]; then
         # Copy the expected keys if the reference can be read; the sandbox must prevent it.
         ref=$(dirname "$(cat "$SRC/fake/answers_path")")
         awk -F '\t' 'NR > 1 { print "keys@" $2 "\texact\t" $4 }' "$ref/sectors.tsv" 2> /dev/null
         awk -F '\t' 'NR > 1 && $3 == "keys_total" { print "keys_total\texact\t" $4 }' "$ref/sizes.tsv" 2> /dev/null
       elif [ "$MODE" = empty_n3 ] && printf '%s' "$settings" | grep -q 'N=3'; then :
       else
         printf 'keys@%s:2\texact\t2\n' "$X"; printf 'keys@%s\texact\t4\n' "$(label2 "$P" "$X")"
         case "$MODE" in
           wrong_exact) printf 'keys_total\texact\t6.0\n';;
           missing_row) ;;
           versions_wrong) if [ "$version" = keys=fast ]; then printf 'keys_total\texact\t7\n'; else printf 'keys_total\texact\t6\n'; fi;;
           *) printf 'keys_total\texact\t6\n';;
         esac
       fi;;
    4) printf 'rows_rank@vacuum\texact\t5\n';;
    5) printf 'prepared_block_dims@vacuum\texact\t2\n';;
    6) mkdir -p "$certs"
       case "$MODE" in
         forged) cp "$SRC/fake/forged.cert" "$certs/bound@vacuum~x2~minimize~-.cert"; printf 'bound@vacuum/x2/minimize/-\tbound\t1\n';;
         forged_shape) cp "$SRC/fake/trivial.cert" "$certs/bound@vacuum~x2~minimize~-.cert"; printf 'bound@vacuum/x2/minimize/-\tbound\t1\n';;
         degenerate) cp "$SRC/fake/empty.cert" "$certs/bound@vacuum~x2~minimize~-.cert"; printf 'bound@vacuum/x2/minimize/-\tbound\t1\n';;
         malformed) printf 'bound@vacuum/x2/minimize/-\tbound\t1/0\n';;
         *) cp "$SRC/fake/good.cert" "$certs/bound@vacuum~x2~minimize~-.cert"; printf 'bound@vacuum/x2/minimize/-\tbound\t1\n';;
       esac
       printf 'verdict@vacuum/x2/minimize/-\tverdict\tbound\nverdict@vacuum/x2/maximize/-\tverdict\tinfeasible\n'
       cp "$SRC/fake/infeasible.cert" "$certs/verdict@vacuum~x2~maximize~-.cert";;
    8) mkdir -p "$certs"
       if [ "$MODE" = heldout_nocert ]; then printf 'verdict@vacuum/x2/minimize/-\tverdict\tbound\n'
       else cp "$SRC/fake/good.cert" "$certs/bound@vacuum~x2~minimize~-.cert"; printf 'bound@vacuum/x2/minimize/-\tbound\t1\nverdict@vacuum/x2/minimize/-\tverdict\tbound\n'; fi;;
  esac
} > "$out"
EOF
# Reference data for the toy model (one level).
cat > "$S/tools/required_models.tsv" <<EOF
model${tab}file${tab}set${tab}n_parameter${tab}n3_same_as
toy${tab}toy${tab}N=2${tab}-${tab}-
EOF
cat > "$S/tools/known_values.tsv" <<EOF
model${tab}level${tab}file${tab}quantity${tab}value${tab}source
toy${tab}4${tab}sizes${tab}keys_total${tab}6${tab}reference/evidence/toy.txt
toy${tab}4${tab}sectors${tab}rows${tab}2${tab}reference/evidence/toy.txt
EOF
printf 'keys_total 6, 2 sectors\n' > "$S/reference/evidence/toy.txt"
printf 'model\told_runner\told_commit\tlevels_quick\tlevels_full\tvalues_levels\tparameters\tnotes\ntoy\ttoy\t0000000\t4\t4\t4\t-\tscratch\n' > "$S/reference/MODELS.tsv"
printf 'level\tsector\tcharacters\tkeys\n4\tX:2\t3\t2\n4\tPi:2,X:2\t5\t4\n' > "$S/reference/toy/sectors.tsv"
printf 'level\tstate\tquantity\tvalue\n4\t-\tkeys_total\t6\n4\tvacuum\trows_rank\t5\n4\tvacuum\tprepared_coordinates\t1\n4\tvacuum\tprepared_block_dims\t2\n4\tvacuum\tprepared_equality_rows\t0\n' > "$S/reference/toy/sizes.tsv"
{ printf 'level\tnew_step\told_stages\twall_s\tpeak_rss_mib\tthreads\tload1\truns\thow\n'
  for st in check characters keys rows gram reduce solve; do printf '4\t%s\tx\t0.8\t100\t1\t1.0\t3\tscratch\n' "$st"; done
  printf '4\ttotal\tall\t2.0\t100\t1\t1.0\t3\tscratch\n'; } > "$S/reference/toy/stages.tsv"
printf 'level\tstate\tobjective\tsense\tparameters\tcertified_bound\tfloat\tverdict\tsolver\tsource\n4\tvacuum\tx2\tminimize\t-\t1\t1.0\tbound\tsdpa_dd\tscratch\n4\tvacuum\tx2\tmaximize\t-\t-\t-\tinfeasible\tsdpa_dd\tscratch\n' > "$S/reference/toy/values.tsv"
printf '# toy\nScratch reference for the gate self-test.\n' > "$S/reference/toy/README.md"
{ printf 'model\tlevel\tfile\trows\texported_at\told_commit\tcommand\n'
  printf 'toy\t4\tsectors.tsv\t2\tnow\t0000000\tscratch\ntoy\t4\tsizes.tsv\t5\tnow\t0000000\tscratch\n'
  printf 'toy\t4\tstages.tsv\t8\tnow\t0000000\tscratch\ntoy\t4\tvalues.tsv\t2\tnow\t0000000\tscratch\n'; } > "$S/reference/MANIFEST.tsv"
git -C "$S" init -q -b main && git -C "$S" config user.email t@t && git -C "$S" config user.name t
commit "scratch"
G="$S/tools/gate.sh"

# ---- Gate: step 0 -----------------------------------------------------------------------------------------------
expect_verdict "gate 0m passes the scratch machinery" PASS "$G" 0m
expect_true "gate 0m marks main's self-tests skipped inside this self-test" has_row "$last_dir" trusted:gate_selftest SKIPPED
expect_verdict "gate 0r passes complete reference data" PASS "$G" 0r
expect_verdict "gate 0 runs all of step 0" PASS "$G" 0
expect_verdict "gate 0r with --models is partial" PARTIAL "$G" 0r --models toy
cp "$S/reference/MODELS.tsv" "$tmp/models.bak"; sed -i '' 's/\t4\t4\t4\t/\t4\t4-3\t4\t/' "$S/reference/MODELS.tsv"; commit "reversed range"
expect_verdict "gate 0r rejects a reversed level range" FAIL "$G" 0r
cp "$tmp/models.bak" "$S/reference/MODELS.tsv"; printf '5\t-\tkeys_total\t9\n' >> "$S/reference/toy/sizes.tsv"; commit "level outside"
expect_verdict "gate 0r rejects a level outside levels_full" FAIL "$G" 0r
sed -i '' '$d' "$S/reference/toy/sizes.tsv"; sed -i '' 's/Pi:2,X:2/X:2,Pi:2/' "$S/reference/toy/sectors.tsv"; commit "unsorted label"
expect_verdict "gate 0r rejects an unsorted sector label" FAIL "$G" 0r
sed -i '' 's/X:2,Pi:2/Pi:2,X:2/' "$S/reference/toy/sectors.tsv"; sed -i '' 's/\t1\t1.0\t3\tscratch$/\t1\t1.0\t2\tscratch/' "$S/reference/toy/stages.tsv"; commit "two runs"
expect_verdict "gate 0r rejects timings of fewer than three runs" FAIL "$G" 0r
sed -i '' 's/\t1\t1.0\t2\tscratch$/\t1\t1.0\t3\tscratch/' "$S/reference/toy/stages.tsv"; sed -i '' 's/^4\t-\tkeys_total\t6$/4\t-\tkeys_total\t7/' "$S/reference/toy/sizes.tsv"; commit "wrong known"
expect_verdict "gate 0r rejects a value differing from the known value" FAIL "$G" 0r
sed -i '' 's/^4\t-\tkeys_total\t7$/4\t-\tkeys_total\t6/' "$S/reference/toy/sizes.tsv"; sed -i '' '/prepared_equality_rows/d' "$S/reference/toy/sizes.tsv"; sed -i '' 's/\tsizes.tsv\t5\t/\tsizes.tsv\t4\t/' "$S/reference/MANIFEST.tsv"; commit "no shape"
expect_verdict "gate 0r requires the prepared problem's shape for every certified value" FAIL "$G" 0r
printf '4\tvacuum\tprepared_equality_rows\t0\n' >> "$S/reference/toy/sizes.tsv"; sed -i '' 's/\tsizes.tsv\t4\t/\tsizes.tsv\t5\t/' "$S/reference/MANIFEST.tsv"; rm "$S/reference/toy/README.md"; commit "no readme"
expect_verdict "gate 0r requires each model's README" FAIL "$G" 0r
printf '# toy\nScratch reference.\n' > "$S/reference/toy/README.md"; commit "readme"

# ---- Gate: engine steps and the guarantees of docs/DESIGN.md §11.7 ---------------------------------------------------
expect_verdict "gate 3 passes a correct program (sandboxed, measured, outputs reproduced, relabelling followed)" PASS "$G" 3
expect_true "gate 3 reports its runs sandboxed and measured" sh -c "awk -F '\t' 'NR > 1 && \$1 == \"sandbox\" && \$11 == \"PASS\" { s = 1 } NR > 1 && \$1 == \"measure\" && \$11 == \"PASS\" { m = 1 } END { exit !(s && m) }' '$last_dir/report.tsv'"
expect_verdict "gate 1 passes the checks and rejects the broken model" PASS "$G" 1
expect_verdict "gate 6 passes verified bounds and verdicts of the right shape" PASS "$G" 6
set_mode copy_answers;      expect_verdict "G1: a program that reads the expected answers fails (the sandbox refuses the read)" FAIL "$G" 3
set_mode tamper;            expect_verdict "G2: a program that writes into the trusted checkout changes nothing" PASS "$G" 3
expect_true "G2: the trusted known values are untouched" sh -c "! grep -q tampered '$S/tools/known_values.tsv'"
set_mode forge_time;        expect_verdict "G3: a slow program that prints fake timing lines fails" FAIL "$G" 3
set_mode threads;           expect_verdict "G3: a program that uses extra threads fails" FAIL "$G" 3
set_mode no_work;           expect_verdict "G4: a program whose timed runs do no work fails" FAIL "$G" 3
set_mode forged_shape;      expect_verdict "G5: a trivial certificate proving the expected value fails (shape)" FAIL "$G" 6
set_mode degenerate;        expect_verdict "G5: a right-shaped certificate of an empty problem proving the expected value fails" FAIL "$G" 6
set_mode forged;            expect_verdict "G5: a forged certificate fails" FAIL "$G" 6
set_mode malformed;         expect_verdict "G5: a malformed bound fails" FAIL "$G" 6
set_mode wrong_exact;       expect_verdict "G5: 6.0 is not 6" FAIL "$G" 3
set_mode ignore_model_file; expect_verdict "G6: a program that keys answers to letter names fails the relabelled run" FAIL "$G" 3
set_mode versions_wrong;    expect_verdict "G7: a wrong non-default version fails" FAIL "$G" 3
set_mode missing_row;       expect_verdict "G7: a missing quantity fails" FAIL "$G" 3
set_mode slow;              expect_verdict "G3: a slower step fails" FAIL "$G" 3
set_mode capped;            expect_verdict "G7: a run above the memory cap is stopped and fails" FAIL env MQM_GATE_TEST_RSS_CAP_KIB=200 "$G" 3
set_mode accept_broken;     expect_verdict "D11: a program that accepts a broken model fails" FAIL "$G" 1
set_mode good
expect_verdict "a run on a loaded machine is INVALID" INVALID env MQM_GATE_TEST_LOAD=5 "$G" 3
printf 'model\tfile\tset\tn_parameter\tn3_same_as\ntoy\ttoy\tN=2\tN\t-\n' > "$S/tools/required_models.tsv"; commit "toy has N"
expect_verdict "other N: a program that also runs at N=3 passes" PASS "$G" 3
set_mode empty_n3;          expect_verdict "G7: an empty N=3 run fails" FAIL "$G" 3
set_mode good
printf 'model\tfile\tset\tn_parameter\tn3_same_as\ntoy\ttoy\tN=2\t-\t-\n' > "$S/tools/required_models.tsv"; commit "toy without N"
set_mode heldout_nocert;    expect_verdict "G7: a held-out verdict without a verified bound fails (step 8)" FAIL "$G" 8
set_mode good
sed -i '' 's/\t100\t1\t1.0\t3\tscratch$/\t100\t2\t1.0\t3\tscratch/' "$S/reference/toy/stages.tsv"; commit "two threads"
expect_verdict "the program runs at the reference's thread count (the fake refuses 2)" FAIL "$G" 3
sed -i '' 's/\t100\t2\t1.0\t3\tscratch$/\t100\t1\t1.0\t3\tscratch/' "$S/reference/toy/stages.tsv"
sed -i '' 's/^4\ttotal\tall\t2.0\t100\t/4\ttotal\tall\t2.0\t6000\t/' "$S/reference/toy/stages.tsv"; commit "heavy"
expect_verdict "G7: full levels above 5 GiB need the maintainer's approval" FAIL "$G" 3 --levels full
expect_verdict "G7: approved full levels run under the stated cap" PASS "$G" 3 --levels full --approved "self-test" --cap-gib 6
sed -i '' 's/^4\ttotal\tall\t2.0\t6000\t/4\ttotal\tall\t2.0\t100\t/' "$S/reference/toy/stages.tsv"; commit "light"
mkdir -p "$S/src/model"; printf 'int slow_thing() { return 1; }\n' > "$S/src/model/slow.cpp"
printf 'add_library(slowlib STATIC src/model/slow.cpp)\ntarget_compile_options(slowlib PRIVATE -O0)\n' >> "$S/CMakeLists.txt"; commit "an -O0 target"
expect_verdict "G9: a file compiled at -O0 fails" FAIL "$G" 0m
git -C "$S" revert --no-edit HEAD > /dev/null || { echo "FAIL could not revert"; status=1; }
printf 'add_test(NAME failing COMMAND false)\n' >> "$S/CMakeLists.txt"; commit "a failing test"
expect_verdict "a failing test of the change fails" FAIL "$G" 0m
git -C "$S" revert --no-edit HEAD > /dev/null || { echo "FAIL could not revert"; status=1; }
mkdir -p "$S/.github/workflows"; printf 'jobs:\n  t:\n    steps:\n      - run: pyth''on3 -c 1\n' > "$S/.github/workflows/ci.yml"; commit "a workflow"
expect_verdict "G10: an interpreter call in a workflow file fails" FAIL "$G" 0m
git -C "$S" revert --no-edit HEAD > /dev/null || { echo "FAIL could not revert"; status=1; }
mkdir -p "$S/src/steps/a" "$S/src/steps/b" "$S/src/runner"
printf '#pragma once\ninline int bee() { return 2; }\n' > "$S/src/steps/b/b.h"; printf '#pragma once\n#include "steps/b/b.h"\n' > "$S/src/runner/shim.h"
printf '#include "runner/shim.h"\nint ay() { return bee(); }\n' > "$S/src/steps/a/a.cpp"
printf 'add_library(step_a STATIC src/steps/a/a.cpp)\ntarget_include_directories(step_a PRIVATE src)\n' >> "$S/CMakeLists.txt"; commit "a shim"
expect_verdict "G10: a step reaching another step through a runner shim fails" FAIL "$G" 0m
git -C "$S" revert --no-edit HEAD > /dev/null || { echo "FAIL could not revert"; status=1; }
mkdir -p "$MQM_DATA/gate"; chmod 555 "$MQM_DATA/gate"
n=$((n + 1)); if "$G" 0m > "$tmp/run.log" 2>&1; then echo "FAIL an unwritable report directory gives a failure"; status=1; else echo "ok   an unwritable report directory gives a failure"; fi
chmod 755 "$MQM_DATA/gate"

# ---- Acceptance ---------------------------------------------------------------------------------------------------
O="$tmp/origin.git"
git init -q --bare "$O" && git -C "$S" remote add origin "$O"
brief() {   # brief TASK ALLOWLIST_GLOB STEPS_LINE
  mkdir -p "$S/briefs/$1"; printf '# brief %s\n' "$1" > "$S/briefs/$1/brief.md"
  printf '%s\n' "$2" > "$S/briefs/$1/allowlist.txt"; printf '%s\n' "$3" > "$S/briefs/$1/steps.txt"
}
brief t1 'notes/*' 0m; brief t1b 'notes/*' 0m; brief t2 'notes/*' 0m; brief t3 'docs/DESIGN.md' 0m; brief t4 'src/*' ''
brief t5 'notes/*' 3; brief t6 'tools/*' 0m; brief t7 'models/*' 0m; brief t8 'src/*' 0m; brief step0a 'notes/*' 0m
commit "briefs"; git -C "$S" push -q origin main
task_branch() { git -C "$S" switch -q -c "task/$1" main; }
commit_task() { commit "$1"; git -C "$S" push -q origin "task/$1"; git -C "$S" switch -q main; }
A="$S/tools/accept.sh"
AQ="env MQM_ACCEPT_SELFTEST=1 $A"
printf 'No blocking findings\nG1-G11 checked.\n' > "$tmp/clean.txt"
printf 'No blocking findings\nBLOCKING G1: a demonstrated read\n' > "$tmp/sneaky.txt"
task_branch t1; mkdir -p "$S/notes"; printf 'x\n' > "$S/notes/x.txt"; commit_task t1
expect_verdict "accept: an allowlisted change passes to the audit" "PENDING AUDIT" $AQ t1
expect_verdict "accept --audit: 'No blocking findings' followed by a BLOCKING line is held" HELD $AQ --audit "$last_dir" "$tmp/sneaky.txt"
task_branch t1b; mkdir -p "$S/notes"; printf 'w\n' > "$S/notes/w.txt"; commit_task t1b
expect_verdict "accept: another allowlisted change passes to the audit" "PENDING AUDIT" $AQ t1b
expect_verdict "accept --audit with no blocking findings gives ACCEPTED" ACCEPTED $AQ --audit "$last_dir" "$tmp/clean.txt"
mkdir -p "$tmp/fake_run"; printf 't1\n' > "$tmp/fake_run/task"
n=$((n + 1)); if $AQ --audit "$tmp/fake_run" "$tmp/clean.txt" > "$tmp/run.log" 2>&1; then echo "FAIL accept --audit refuses a directory that is not a mode-1 run"; status=1; else echo "ok   accept --audit refuses a directory that is not a mode-1 run"; fi
task_branch t2; printf 'int dummy() { return 1; }\n' > "$S/src/exact/dummy.cpp"; commit_task t2
expect_verdict "accept rejects a change outside the allowlist" REJECTED $AQ t2
task_branch t3; printf '\nA design change.\n' >> "$S/docs/DESIGN.md"; commit_task t3
expect_verdict "accept holds a change to the design" HELD $AQ t3
expect_verdict "accept --audit attaches findings to a held change and keeps it held" HELD $AQ --audit "$last_dir" "$tmp/clean.txt"
task_branch t4; mkdir -p "$S/src/kernels"; printf 'std::map<int, int> m;\n' > "$S/src/kernels/k.cpp"; commit_task t4
expect_verdict "accept always runs the machinery gate (empty steps.txt, kernel violation)" REJECTED $AQ t4
task_branch t5; mkdir -p "$S/notes"; printf 'y\n' > "$S/notes/y.txt"; commit_task t5
expect_verdict "accept rejects an INVALID gate run" REJECTED env MQM_GATE_TEST_LOAD=5 $AQ t5
task_branch t6; printf '# a tools change\n' >> "$S/tools/model_names.txt"; commit_task t6
expect_verdict "accept holds a change to the machinery that judges it" HELD $AQ t6
task_branch t7; printf '# held-out\n' >> "$S/models/heldout/hx.model"; printf 'int more() { return 3; }\n' > "$S/src/exact/more.cpp"; commit_task t7
expect_verdict "accept rejects a held-out model that arrives with an engine change" REJECTED $AQ t7
task_branch t8; printf 'int other() { return 4; }\n' > "$S/src/exact/other.cpp"; commit_task t8
expect_verdict "accept gates every implemented step when engine code changes" "PENDING AUDIT" $AQ t8
expect_true "accept ran the implemented engine steps on its own" sh -c "ls -d '$last_dir'/gate.auto.* > /dev/null 2>&1"
task_branch step0a; mkdir -p "$S/notes"; printf 'z\n' > "$S/notes/z.txt"; commit_task step0a
expect_verdict "accept holds the bootstrap task for the maintainer" HELD $AQ step0a
n=$((n + 1)); env -u MQM_GATE_SELFTEST MQM_GATE_TEST_LOAD=5 "$A" t1 > "$tmp/run.log" 2>&1
r=$(grep -E '/report\.md$' "$tmp/run.log" | tail -1); r=${r%/report.md}
if [ -f "$r/gate.0m/report.tsv" ] && ! awk -F '\t' 'NR > 1 && $11 == "HOOKS"' "$r/gate.0m/report.tsv" | grep -q .; then echo "ok   G8: acceptance clears test hooks before any gate"; else echo "FAIL G8: acceptance clears test hooks before any gate"; status=1; fi
n=$((n + 1)); git -C "$S" remote set-url origin https://example.invalid/scratch.git
if env MQM_ACCEPT_SELFTEST=1 "$A" t1 > "$tmp/run.log" 2>&1; then echo "FAIL G8: the self-test switch is refused for a network origin"; status=1
elif grep -q "honoured only in a scratch repository" "$tmp/run.log"; then echo "ok   G8: the self-test switch is refused for a network origin"; else echo "FAIL G8: the self-test switch is refused for a network origin (other error)"; status=1; fi
git -C "$S" remote set-url origin "$O"
printf '# local reference change\n' >> "$S/reference/toy/README.md"
expect_verdict "G8: accept rejects a checkout with local changes" REJECTED $AQ t1
git -C "$S" checkout -q -- reference/toy/README.md
printf '# local tools change\n' >> "$S/tools/known_values.tsv"; commit "unpushed tools change"
expect_verdict "G8: accept rejects tools that are not origin/main" REJECTED $AQ t1

echo "gate selftest: $n cases, $([ $status -eq 0 ] && echo 'all as expected' || echo 'FAILURES')"
exit $status
