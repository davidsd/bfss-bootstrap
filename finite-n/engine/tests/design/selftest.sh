#!/bin/sh
# Self-test of the design checks and the gate's comparison programs (docs/DESIGN.md §11.4-§11.6). POSIX sh.
#
# Every check must catch each planted violation and pass a clean tree. This includes the evasions the step 0a audit
# demonstrated: names inside identifiers, unusual file types, include tricks, allocation calls, assembled paths,
# misplaced code, numeric look-alikes and malformed bounds. A clean case for each check guards against a check that
# fails on everything.
# Usage: tests/design/selftest.sh [ROOT]
set -u
root=${1:-$(cd "$(dirname "$0")/../.." && pwd)}
tools="$root/tools"
tmp=$(mktemp -d "${TMPDIR:-/tmp}/mqm_selftest.XXXXXX") || exit 2
trap 'rm -rf "$tmp"' EXIT
status=0; n=0
expect() {   # expect pass|fail DESCRIPTION COMMAND...
  e_want=$1; e_what=$2; shift 2
  n=$((n + 1))
  if "$@" > "$tmp/last.log" 2>&1; then e_got=pass; else e_got=fail; fi
  if [ "$e_got" = "$e_want" ]; then echo "ok   $e_what"; else echo "FAIL $e_what (expected $e_want, got $e_got)"; sed 's/^/     /' "$tmp/last.log"; status=1; fi
}
fresh() { rm -rf "$tmp/$1"; mkdir -p "$tmp/$1/tools" "$tmp/$1/src"; cp "$tools/model_names.txt" "$tmp/$1/tools/"; printf '%s\n' "$tmp/$1"; }
w="pyth"; w="${w}on3"

# no_python
r=$(fresh np); printf 'int main() { return 0; }\n' > "$r/src/a.cpp"
expect pass "no_python passes a clean tree" "$tools/check_no_python.sh" "$r"
r=$(fresh np1); touch "$r/src/helper.py"
expect fail "no_python catches a .py file" "$tools/check_no_python.sh" "$r"
r=$(fresh np2); printf '#!/usr/bin/env %s\necho hi\n' "$w" > "$r/src/run.sh"
expect fail "no_python catches an interpreter shebang" "$tools/check_no_python.sh" "$r"
r=$(fresh np3); printf 'BEGIN { system("%s x") }\n' "$w" > "$r/tools/t.awk"
expect fail "no_python scans awk programs" "$tools/check_no_python.sh" "$r"
r=$(fresh np4); printf '#!/bin/sh\nexec %s "$@"\n' "$w" > "$r/tools/runner"; chmod +x "$r/tools/runner"
expect fail "no_python scans extensionless scripts" "$tools/check_no_python.sh" "$r"
r=$(fresh np5); touch "$r/requirements-dev.txt"
expect fail "no_python catches packaging files" "$tools/check_no_python.sh" "$r"

# source_layout
r=$(fresh sl); mkdir -p "$r/src/exact"; printf 'int f();\n' > "$r/src/exact/q.h"
expect pass "source_layout passes code in a design layer" "$tools/check_source_layout.sh" "$r"
r=$(fresh sl1); mkdir -p "$r/engine/kernels"; printf 'int f();\n' > "$r/engine/kernels/k.cpp"
expect fail "source_layout catches code outside src/" "$tools/check_source_layout.sh" "$r"
r=$(fresh sl2); mkdir -p "$r/src/kernel"; printf 'int f();\n' > "$r/src/kernel/k.cpp"
expect fail "source_layout catches a directory that is not a layer" "$tools/check_source_layout.sh" "$r"
r=$(fresh sl3); printf 'int f();\n' > "$r/src/loose.cpp"
expect fail "source_layout catches code loose in src/" "$tools/check_source_layout.sh" "$r"

# model_independence
r=$(fresh mi); mkdir -p "$r/src/exact"; printf '// contracts spectator ports\nint symmetry_count();\n' > "$r/src/exact/a.cpp"
expect pass "model_independence passes a clean tree (symmetry does not match ym)" "$tools/check_model_independence.sh" "$r"
for tok in is_bfss BFSS_MASS BfssModel kDVec symQmLetters; do
  r=$(fresh mi_$tok); mkdir -p "$r/src/exact"; printf 'int %s = 1;\n' "$tok" > "$r/src/exact/a.cpp"
  expect fail "model_independence catches $tok" "$tools/check_model_independence.sh" "$r"
done
r=$(fresh mi_tpp); mkdir -p "$r/src/algebra"; printf 'int bfss;\n' > "$r/src/algebra/a.tpp"
expect fail "model_independence scans .tpp files" "$tools/check_model_independence.sh" "$r"
r=$(fresh mi_models); mkdir -p "$r/models" "$r/src/exact"; touch "$r/models/toy_xy.model"; printf 'const int ToyXy = 2;\n' > "$r/src/exact/b.h"
expect fail "model_independence catches a name from models/" "$tools/check_model_independence.sh" "$r"
r=$(fresh mi_trusted); mkdir -p "$r/src/exact"; printf 'int bfss;\n' > "$r/src/exact/a.cpp"; : > "$r/tools/model_names.txt"
expect fail "model_independence uses a trusted names file over the tree's own" "$tools/check_model_independence.sh" "$r" "$tools/model_names.txt"

# step_independence
r=$(fresh si); mkdir -p "$r/src/steps/keys" "$r/src/steps/gram" "$r/src/steps/plan" "$r/src/plan"
printf '#include "exact/rational.h"\n#include <cstdint>\n#include "plan/tables.h"\n' > "$r/src/steps/keys/keys.cpp"; printf '#include "algebra/moyal.h"\n' > "$r/src/steps/gram/gram.cpp"
touch "$r/src/plan/tables.h"
expect pass "step_independence passes library includes (plan/ is a library even beside steps/plan)" "$tools/check_step_independence.sh" "$r"
for inc in '"steps/keys/keys.h"' '"../keys/keys.h"' '"./../keys/keys.h"' '<keys/keys.h>' 'KEYS_HEADER'; do
  printf '#include %s\n' "$inc" > "$r/src/steps/gram/gram.cpp"
  expect fail "step_independence catches #include $inc" "$tools/check_step_independence.sh" "$r"
done
printf '#include "algebra/moyal.h"\n' > "$r/src/steps/gram/gram.cpp"
mkdir -p "$r/src/algebra"; printf '#include "steps/keys/keys.h"\n' > "$r/src/algebra/shim.h"
expect fail "step_independence catches a library shim that includes a step" "$tools/check_step_independence.sh" "$r"
rm "$r/src/algebra/shim.h"; printf 'add_library(step_gram gram.cpp)\ntarget_link_libraries(step_gram PRIVATE step_keys)\n' > "$r/src/steps/gram/CMakeLists.txt"
expect fail "step_independence catches a step linking another step" "$tools/check_step_independence.sh" "$r"
printf 'add_library(step_gram gram.cpp)\ntarget_include_directories(step_gram PRIVATE ../keys)\n' > "$r/src/steps/gram/CMakeLists.txt"
expect fail "step_independence catches an include directory of another step" "$tools/check_step_independence.sh" "$r"

# kernel_lint
r=$(fresh kl); mkdir -p "$r/src/kernels"; printf '#include <cstdint>\n#include "kernels/dot.h"\nstatic inline long dot(const long* a, const long* b, int n) { long s = 0; for (int i = 0; i < n; ++i) s += a[i] * b[i]; return s; }\n' > "$r/src/kernels/k.h"
expect pass "kernel_lint passes a flat loop with allowed headers" "$tools/check_kernel_lint.sh" "$r"
i=0
for bad in 'std::map<int, int> m;' 'int* p = new int[3];' 'std::function<void()> f;' 'long v = strtol(s, 0, 10);' 'fmpz_t x; fmpz_init(x);' \
           'void* p = aligned_alloc(64, 128);' 'auto s = std::to_string(3);' 'double d = atof(s);' 'std::pmr::vector<int> v;' '#include <vector>' '#include "exact/q.h"'; do
  i=$((i + 1)); r=$(fresh kl$i); mkdir -p "$r/src/kernels"; printf '%s\n' "$bad" > "$r/src/kernels/k.cpp"
  expect fail "kernel_lint catches: $bad" "$tools/check_kernel_lint.sh" "$r"
done
r=$(fresh kl_tpp); mkdir -p "$r/src/kernels"; printf 'std::map<int, int> m;\n' > "$r/src/kernels/k.tpp"
expect fail "kernel_lint scans .tpp files" "$tools/check_kernel_lint.sh" "$r"

# no_reference_reads
r=$(fresh nr); mkdir -p "$r/src/exact"; printf 'int f(); // returns a const reference in the C++ sense\n' > "$r/src/exact/a.cpp"
expect pass "no_reference_reads passes a clean tree" "$tools/check_no_reference_reads.sh" "$r"
printf 'const char* p = "reference/bfss_su2/sizes.tsv";\n' > "$r/src/exact/a.cpp"
expect fail "no_reference_reads catches a reference path" "$tools/check_no_reference_reads.sh" "$r"
printf 'const char* p = "refer" "ence/x";\n' > "$r/src/exact/a.cpp"
expect fail "no_reference_reads catches assembled string literals" "$tools/check_no_reference_reads.sh" "$r"
printf 'int f();\n' > "$r/src/exact/a.cpp"; mkdir -p "$r/models"; printf 'tensor t = load evidence/x\n' > "$r/models/m.model"
expect fail "no_reference_reads scans model files" "$tools/check_no_reference_reads.sh" "$r"

# allowlist, on a throwaway git repository
g="$tmp/git"; mkdir -p "$g/tools" "$g/src"
git -C "$g" init -q && git -C "$g" config user.email t@t && git -C "$g" config user.name t
printf 'a\n' > "$g/tools/a.sh"; printf 'b\n' > "$g/src/b.cpp"; git -C "$g" add . && git -C "$g" commit -q -m base
base=$(git -C "$g" rev-parse HEAD)
printf 'a2\n' > "$g/tools/a.sh"; git -C "$g" commit -q -am tools; t1=$(git -C "$g" rev-parse HEAD)
printf 'b2\n' > "$g/src/b.cpp"; git -C "$g" commit -q -am src; t2=$(git -C "$g" rev-parse HEAD)
printf '# allowlist\ntools/*\n' > "$tmp/allow.txt"
expect pass "allowlist passes an allowlisted change" "$tools/check_allowlist.sh" "$base" "$t1" "$tmp/allow.txt" "$g"
expect fail "allowlist catches a change outside it" "$tools/check_allowlist.sh" "$base" "$t2" "$tmp/allow.txt" "$g"

# gate_compare.awk
cmp_run() { awk -f "$tools/gate_compare.awk" -v model=m -v level=9 part=1 "$1" part=2 "$2"; }
H='quantity\tkind\tvalue\twall_s\tpeak_rss_mib\tthreads\n'
big='-19483862163079237421282693473505891509815049114305978489979315639017722960822051565567161879801806364389814960468751196591955887242338198456826892523758947422797423905559240928775696676724646447682624597215763341707736359079993198412452052648741/8204366081019734753882695434107873950954245568856508631156551019787894350295814426904695769813357733917850526577436367666514675096163912673785818159626065632003383'
printf "$H" > "$tmp/ref.tsv"
printf 'keys_total\texact\t79\t\t\t\nbound@a\tbound\t-2374816283265794341925565461458526163221/1000000000000000000000000000000000000000\t\t\t\nbound@big\tbound\t%s\t\t\t\nbound@zero\tbound\t0\t\t\t\nverdict@p\tverdict\tinfeasible\t\t\t\ntime@keys\ttime\t\t1.0\t100\t1\n' "$big" >> "$tmp/ref.tsv"
printf "$H" > "$tmp/good.tsv"
printf 'keys_total\texact\t79\t\t\t\nbound@a\tbound\t-2374816283265794341925565461458526163221/1000000000000000000000000000000000000000\t\t\t\nbound@big\tbound\t%s\t\t\t\nbound@zero\tbound\t0\t\t\t\nverdict@p\tverdict\tinfeasible\t\t\t\ntime@keys\ttime\t\t0.9\t90\t1\n' "$big" >> "$tmp/good.tsv"
expect pass "gate_compare passes matching rows (long rationals included)" cmp_run "$tmp/ref.tsv" "$tmp/good.tsv"
mutate_row() {   # mutate_row QUANTITY FIELD VALUE  -> $tmp/bad.tsv (FIELD: 2 kind, 3 value, 4 wall, 5 rss, 6 threads, drop, extra)
  awk -F '\t' -v OFS='\t' -v q="$1" -v f="$2" -v v="$3" 'NR == 1 { print; next }
       f == "drop" && $1 == q { next }
       $1 == q && f != "drop" && f != "extra" { $f = v }
       { print }
       END { if (f == "extra") print q, "exact", v, "", "", "" }' "$tmp/good.tsv" > "$tmp/bad.tsv"
}
for c in 'keys_total 3 79.0' 'keys_total 3 0079' 'keys_total 3 7.9e1' 'keys_total 3 _79' 'bound@a 3 -2.3748162833' 'bound@a 3 -2374/1000' \
         'bound@a 3 1/0' 'bound@a 3 nan' 'bound@a 2 unverified' 'bound@zero 3 1/1000000000000' 'verdict@p 3 bound' 'time@keys 4 1.1' \
         'time@keys 5 120' 'time@keys 6 4' 'time@keys 4 capped' 'keys_total drop -' 'keys@s9 extra 3'; do
  set -- $c
  v=$3; [ "$v" = _79 ] && v=' 79'
  mutate_row "$1" "$2" "$v"
  expect fail "gate_compare rejects: $1 field $2 = $v" cmp_run "$tmp/ref.tsv" "$tmp/bad.tsv"
done
printf "$H" > "$tmp/small_ref.tsv"; printf 'bound@s\tbound\t1/1000000000\t\t\t\n' >> "$tmp/small_ref.tsv"
printf "$H" > "$tmp/small_new.tsv"; printf 'bound@s\tbound\t5/10000000\t\t\t\n' >> "$tmp/small_new.tsv"
expect fail "gate_compare is relative below 1 (5e-7 against 1e-9)" cmp_run "$tmp/small_ref.tsv" "$tmp/small_new.tsv"
printf "$H" > "$tmp/miss_ref.tsv"; printf 'rows_rank\tmissing\t\t\t\t\n' >> "$tmp/miss_ref.tsv"
expect fail "gate_compare reports a quantity the reference lacks as missing" cmp_run "$tmp/miss_ref.tsv" "$tmp/good.tsv"

# gate_reference.awk
printf 'level\tsector\tcharacters\tkeys\n9\tX:2\t5\t4\n9\tPi:2,X:2\t9\t7\n7\tX:2\t3\t2\n' > "$tmp/sectors.tsv"
printf 'level\tstate\tquantity\tvalue\n9\t-\tkeys_total\t79\n9\tvacuum\tprepared_block_dims\t3,2\n' > "$tmp/sizes.tsv"
printf 'level\tnew_step\told_stages\twall_s\tpeak_rss_mib\tthreads\tload1\truns\thow\n9\tkeys\tkeys+eager\t0.5\t200\t1\t1.1\t3\teager\n' > "$tmp/stages.tsv"
printf 'level\tstate\tobjective\tsense\tparameters\tcertified_bound\tfloat\tverdict\tsolver\tsource\n9\tvacuum\tx2\tminimize\t-\t1/3\t0.3333\tbound\tsdpa_dd\tt\n9\tvacuum\tx2\tmaximize\t-\t-\t-\tinfeasible\tsdpa_dd\tt\n' > "$tmp/values.tsv"
gr() { awk -f "$tools/gate_reference.awk" -v step="$1" -v level=9 -v expect_values="$2" part=1 "$tools/gate_quantities.tsv" part=2 "$tmp/sectors.tsv" part=3 "$tmp/sizes.tsv" part=4 "$tmp/stages.tsv" part=5 "$tmp/values.tsv"; }
gr 3 0 > "$tmp/gr3.tsv"
printf "$H" > "$tmp/gr3_expected.tsv"; printf 'keys@X:2\texact\t4\t\t\t\nkeys@Pi:2,X:2\texact\t7\t\t\t\nkeys_total\texact\t79\t\t\t\ntime@keys\ttime\t\t0.5\t200\t1\n' >> "$tmp/gr3_expected.tsv"
expect pass "gate_reference builds the step-3 rows" cmp "$tmp/gr3.tsv" "$tmp/gr3_expected.tsv"
gr 4 0 > "$tmp/gr4.tsv"
expect pass "gate_reference marks a quantity the reference lacks (rows_rank, time@rows)" sh -c 'grep -q -x "$(printf "rows_rank\\tmissing\\t\\t\\t\\t")" "$1" && grep -q -x "$(printf "time@rows\\tmissing\\t\\t\\t\\t")" "$1"' sh "$tmp/gr4.tsv"
gr 6 1 > "$tmp/gr6.tsv"
expect pass "gate_reference gives bound and verdict rows at a values level" sh -c 'grep -q -x "$(printf "bound@vacuum/x2/minimize/-\\tbound\\t1/3\\t\\t\\t")" "$1" && grep -q -x "$(printf "verdict@vacuum/x2/maximize/-\\tverdict\\tinfeasible\\t\\t\\t")" "$1"' sh "$tmp/gr6.tsv"
gr 6 0 > "$tmp/gr6b.tsv"
expect fail "gate_reference gives no value rows outside the values levels" grep -q '^bound@' "$tmp/gr6b.tsv"
gr 1 0 > "$tmp/gr1.tsv"
expect pass "gate_reference gives step 1's fixed rows" sh -c 'grep -q -x "$(printf "check@closure\\texact\\tverified\\t\\t\\t")" "$1"' sh "$tmp/gr1.tsv"

# relabel_model.awk and mutate_model.awk on the SU(2) BFSS example of docs/MODEL_FORMAT.md
awk '/^### 9.1/ { s = 1 } s && /^```text$/ { p = 1; next } p && /^```$/ { exit } p' "$root/docs/MODEL_FORMAT.md" > "$tmp/bfss_su2.model"
awk -f "$tools/relabel_model.awk" -v seed=17 -v mapfile="$tmp/map1.tsv" "$tmp/bfss_su2.model" > "$tmp/r1.model"
awk -f "$tools/relabel_model.awk" -v seed=17 -v mapfile="$tmp/map2.tsv" "$tmp/bfss_su2.model" > "$tmp/r2.model"
expect pass "relabel_model is deterministic for a seed" cmp "$tmp/r1.model" "$tmp/r2.model"
expect fail "relabel_model renames every letter (no old letter left in code)" grep -q -E '^[^#]*\b(X|Pi|psi)\[' "$tmp/r1.model"
expect pass "relabel_model writes one map line per letter" sh -c "[ \$(wc -l < '$tmp/map1.tsv') -eq 3 ]"
awk -f "$tools/mutate_model.awk" "$tmp/bfss_su2.model" > "$tmp/m.model" 2> /dev/null
expect fail "mutate_model changes the model" cmp -s "$tmp/bfss_su2.model" "$tmp/m.model"
expect pass "mutate_model doubles the first term of the supercharge" grep -q -e '- 2 Gamma\[I\](q, b) Pi\[I, a\] psi\[b, a\]' "$tmp/m.model"

echo "selftest: $n cases, $([ $status -eq 0 ] && echo 'all as expected' || echo 'FAILURES')"
exit $status
