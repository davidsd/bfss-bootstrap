#!/bin/sh
# Acceptance (docs/DESIGN.md §11.6, §11.7 G8; docs/FILE_FORMATS.md §8). POSIX sh. The only path to a merge.
#
# Mode 1:  tools/accept.sh TASK [HEAD]
#   Judges the change from its merge base with origin/main to HEAD (default origin/task/TASK), using this copy of
#   tools/, which must be a checkout of origin/main with no local change anywhere. The task's brief, allowlist and
#   steps come from origin/main. Test hooks are cleared before any gate runs, except for the gate's own
#   self-test in a scratch repository whose origin is a local path (MQM_ACCEPT_SELFTEST=1 is refused anywhere else). It runs:
#     - the trusted-tools check (step0a, which creates the tools, is held for the maintainer);
#     - the brief files and the allowlist;
#     - the machinery gate 0m (builds, the change's own tests, main's self-tests, the trusted design checks, flags);
#     - every gate line of steps.txt, and, when the change touches src/, models/, recipes/, third_party/ or the root
#       CMakeLists.txt, the gate of every engine step the program implements;
#     - the held-out rule: a change adding models/heldout/ may not touch src/;
#     - the departures (any docs/DESIGN.md change) and machinery changes (tools/, tests/design/, .github/,
#       FILE_FORMATS, MODEL_FORMAT, BRIEF_TEMPLATE), both held for the maintainer;
#     - the hooks rule: a gate report with test hooks or skipped self-tests is rejected (outside that self-test).
#   Exit 0: PENDING AUDIT. 1: REJECTED (a failure, an invalid gate run, a required check that did not run, test
#   hooks). 3: HELD (the design or the machinery changed, or the task is step0a).
# Mode 2:  tools/accept.sh --audit DIR FINDINGS_FILE
#   DIR must be a mode-1 run under the data directory, made with main's tools. Attaches the independent audit's
#   findings verbatim, whatever the verdict, and sets the final verdict. Exit 0: ACCEPTED (mode 1 left PENDING AUDIT,
#   the findings' first line is exactly "No blocking findings" and no line starts with BLOCKING). 3: HELD. 1: REJECTED.
# A pull request is merged only after mode 2 exits 0.
set -u
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/.." && pwd)
data="${MQM_DATA:-$HOME/Documents/mqm_bootstrap_data}"
# Test hooks never reach a real acceptance (docs/DESIGN.md §11.7, G8). They are cleared, except when the gate's own
# self-test runs acceptance in its scratch repository: MQM_ACCEPT_SELFTEST=1 is honoured only where origin is a local
# path, never for a repository with a network origin such as the real one, and the report then says so.
accept_selftest=0
if [ "${MQM_ACCEPT_SELFTEST:-0}" = 1 ]; then
  origin_url=$(git -C "$repo" remote get-url origin 2> /dev/null)
  case "$origin_url" in
    /*|file://*) accept_selftest=1;;
    *) echo "accept: MQM_ACCEPT_SELFTEST is honoured only in a scratch repository whose origin is a local path" >&2; exit 1;;
  esac
fi
if [ $accept_selftest -ne 1 ]; then unset MQM_GATE_SELFTEST MQM_GATE_TEST_LOAD MQM_GATE_TEST_RSS_CAP_KIB; fi
tab=$(printf '\t')

render() {   # render DIR: writes DIR/report.md
  r_d=$1
  {
    printf '# Acceptance: %s\n\nVerdict: **%s**\n\n' "$(cat "$r_d/task")" "$(cat "$r_d/verdict")"
    printf 'Change `%s`, merge base `%s`, judged with tools at `%s` (origin/main `%s`).\n\n' \
      "$(cat "$r_d/head")" "$(cat "$r_d/base")" "$(cat "$r_d/tools")" "$(cat "$r_d/main")"
    printf '## Design decisions and the checks that enforce them\n\n| Decision | Statement | Check | Required here | Result |\n|---|---|---|---|---|\n'
    cat "$r_d/compliance.tsv" | while IFS="$tab" read -r dec stmt chk req res; do
      printf '| %s | %s | `%s` | %s | %s |\n' "$dec" "$stmt" "$chk" "$req" "$res"
    done
    printf '\n## Results\n\n'
    awk -F '\t' 'NR == 1 { printf "|"; for (i = 1; i <= NF; i++) printf " %s |", $i; printf "\n|"; for (i = 1; i <= NF; i++) printf "---|"; printf "\n"; next }
                 { printf "|"; for (i = 1; i <= NF; i++) { v = $i; gsub(/\|/, "/", v); printf " %s |", v }; printf "\n" }' "$r_d/report.tsv"
    printf '\n## Departures from the design\n\n'
    if [ -s "$r_d/departures.diff" ]; then printf 'The change edits `docs/DESIGN.md`; the maintainer must approve it:\n\n```diff\n'; cat "$r_d/departures.diff"; printf '```\n'
    else printf 'None: `docs/DESIGN.md` is unchanged.\n'; fi
    printf '\n## Independent audit (verbatim)\n\n'
    if [ -f "$r_d/audit.txt" ]; then printf '````text\n'; cat "$r_d/audit.txt"; printf '\n````\n'; else printf 'Pending.\n'; fi
  } > "$r_d/report.md"
}

if [ "${1:-}" = "--audit" ]; then
  d=${2:-}; findings=${3:-}
  if [ -z "$d" ] || [ ! -f "$d/report.tsv" ] || [ ! -f "$d/verdict" ] || [ -z "$findings" ] || [ ! -f "$findings" ]; then
    echo "usage: accept.sh --audit DIR FINDINGS_FILE" >&2; exit 1
  fi
  # Only a mode-1 run of this acceptance, made with main's tools, takes an audit (G8).
  dd=$(cd "$d" && pwd -P); da=$(cd "$data" 2> /dev/null && pwd -P)
  case "$dd" in "$da"/accept/*) ;; *) echo "accept: $d is not an acceptance run under $data/accept" >&2; exit 1;; esac
  for f in task head base main tools verdict report.tsv compliance.tsv; do
    [ -f "$d/$f" ] || { echo "accept: $d is not an acceptance run (no $f)" >&2; exit 1; }
  done
  if [ "$(cat "$d/task")" != step0a ] && [ "$(cat "$d/tools")" != "$(cat "$d/main")" ]; then
    echo "accept: that run was not made with main's tools" >&2; exit 1
  fi
  cp "$findings" "$d/audit.txt"
  before=$(cat "$d/verdict")
  # The bounded audit (docs/DESIGN.md §11.7): the first line is exactly "No blocking findings" and no line starts with
  # BLOCKING; anything else lists blocking findings.
  first=$(awk 'NF { print; exit }' "$findings" | sed -e 's/^[[:space:]]*//' -e 's/[[:space:]]*$//')
  nblock=$(grep -c '^BLOCKING' "$findings")
  if [ "$first" = "No blocking findings" ] && [ "$nblock" -eq 0 ]; then a_res=PASS; a_note="no blocking findings"
  else a_res=FAIL; a_note="$nblock blocking findings"; fi
  awk -F '\t' -v OFS='\t' -v r="$a_res" -v n="$a_note" '$1 == "audit" { $11 = r; $12 = n } { print }' "$d/report.tsv" > "$d/report.tmp" && mv "$d/report.tmp" "$d/report.tsv"
  awk -F '\t' -v OFS='\t' -v r="$a_res" '$3 == "audit" { $5 = r } { print }' "$d/compliance.tsv" > "$d/compliance.tmp" && mv "$d/compliance.tmp" "$d/compliance.tsv"
  case "$before" in
    REJECTED*) verdict="$before (audit attached)"; code=1;;
    "PENDING AUDIT") if [ "$a_res" = PASS ]; then verdict=ACCEPTED; code=0; else verdict="HELD: the audit lists blocking findings; the maintainer decides"; code=3; fi;;
    HELD*) if [ "$a_res" = PASS ]; then verdict="$before; audit clean"; else verdict="$before; the audit lists blocking findings"; fi; code=3;;
    *) verdict="REJECTED: unknown earlier verdict ($before)"; code=1;;
  esac
  printf '%s\n' "$verdict" > "$d/verdict"
  render "$d"
  echo "$d/report.md"; echo "verdict: $verdict"; exit $code
fi

task=${1:-}
if [ -z "$task" ] || [ $# -gt 2 ]; then echo "usage: accept.sh TASK [HEAD] | accept.sh --audit DIR FINDINGS_FILE" >&2; exit 1; fi
git -C "$repo" fetch --quiet origin || { echo "accept: git fetch failed" >&2; exit 1; }
head=${2:-origin/task/$task}
head_sha=$(git -C "$repo" rev-parse --verify --quiet "$head^{commit}") || { echo "accept: unknown head $head" >&2; exit 1; }
main_sha=$(git -C "$repo" rev-parse --verify --quiet "origin/main^{commit}") || { echo "accept: no origin/main" >&2; exit 1; }
base=$(git -C "$repo" merge-base "$main_sha" "$head_sha") || { echo "accept: no merge base" >&2; exit 1; }
tools_sha=$(git -C "$repo" rev-parse --verify --quiet HEAD)
out="$data/accept/$(date +%Y%m%d-%H%M%S)-$task-$(printf '%.10s' "$head_sha")"
mkdir -p "$out" || exit 1
printf '%s\n' "$task" > "$out/task"; printf '%s\n' "$head_sha" > "$out/head"; printf '%s\n' "$base" > "$out/base"
printf '%s\n' "$main_sha" > "$out/main"; printf '%s\n' "$tools_sha" > "$out/tools"
rows="$out/report.tsv"
printf 'check\tmodel\tlevel\tquantity\tnew\treference\tnew_wall_s\tref_wall_s\tnew_rss_mib\tref_rss_mib\tresult\tnote\n' > "$rows"
row() { printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$1" "$2" "$3" "$4" "$5" "$6" "$7" "$8" "$9" "${10}" "${11}" "${12}" >> "$rows"; }
reject=""; hold=""
add_reject() { reject="${reject}${reject:+; }$1"; }
add_hold() { hold="${hold}${hold:+; }$1"; }

# The judging tools must be main's, committed, with no local change anywhere in the checkout (the gate judges with its
# reference/ too). step0a creates them, so it cannot be judged
# independently; it is held for the maintainer.
dirty=$(git -C "$repo" status --porcelain)
if [ "$task" = step0a ]; then
  row trusted_tools - - - "$tools_sha" "$main_sha" - - - - BOOTSTRAP "step0a creates the tools that judge it"
  add_hold "bootstrap: step0a is judged by the tools it creates; the maintainer decides"
elif [ "$tools_sha" = "$main_sha" ] && [ -z "$dirty" ]; then
  row trusted_tools - - - "$tools_sha" "$main_sha" - - - - PASS "unmodified origin/main"
else
  row trusted_tools - - - "$tools_sha" "$main_sha" - - - - FAIL "run accept.sh from an unmodified checkout of origin/main"
  add_reject "untrusted tools"
fi

# The brief, its allowlist and its gate steps come from main only.
brief_ok=1
for f in brief.md allowlist.txt steps.txt; do
  if git -C "$repo" show "$main_sha:briefs/$task/$f" > "$out/$f" 2> /dev/null; then row brief - - "$f" - - - - - - PASS "read from main"
  else row brief - - "$f" - - - - - - MISSING "briefs/$task/$f is not on main"; brief_ok=0; fi
done
[ $brief_ok -eq 1 ] || add_reject "brief files missing on main"

if [ $brief_ok -eq 1 ]; then
  if "$here/check_allowlist.sh" "$base" "$head_sha" "$out/allowlist.txt" "$repo" > "$out/allowlist.log" 2>&1; then
    row allowlist - - - - - - - - - PASS "$(tail -1 "$out/allowlist.log")"
  else
    row allowlist - - - - - - - - - FAIL "see allowlist.log"; add_reject "files outside the allowlist"
  fi
fi

# What the change touches decides what else is checked.
changed=$(git -C "$repo" diff --name-only "$base" "$head_sha")
machinery=$(printf '%s\n' "$changed" | grep -E '^(tools/|tests/design/|\.github/|docs/(FILE_FORMATS|MODEL_FORMAT|BRIEF_TEMPLATE)\.md$)' | head -3)
if [ -n "$machinery" ] && [ "$task" != step0a ]; then
  row machinery - - - "$(printf '%s' "$machinery" | tr '\n' ' ')" - - - - - CHANGED "the change edits the machinery that judges it"
  add_hold "the change edits the machinery that judges it; the maintainer decides"
fi
engine_change=$(printf '%s\n' "$changed" | grep -E '^(src/|models/|recipes/|third_party/|CMakeLists\.txt$)' | head -1)
if printf '%s\n' "$changed" | grep -q '^models/heldout/' && printf '%s\n' "$changed" | grep -q '^src/'; then
  row heldout - - - - - - - - - FAIL "the held-out model must arrive in a change that does not touch src/ (D7)"
  add_reject "the held-out model came with an engine change"
fi

# Gates: always 0m, then every line of steps.txt, then every engine step the program implements when the change
# touches engine code, models or recipes (docs/DESIGN.md §11.6.1: the affected steps).
steps_run="0m"
run_gate() {   # run_gate LABEL ARGS...
  rg_label=$1; shift
  "$here/gate.sh" "$@" > "$out/gate.$rg_label.log" 2>&1
  rg_status=$?
  rg_dir=$(tail -1 "$out/gate.$rg_label.log")
  if [ -d "$rg_dir" ] && [ -f "$rg_dir/report.tsv" ]; then
    cp -R "$rg_dir" "$out/gate.$rg_label"
    tail -n +2 "$rg_dir/report.tsv" >> "$rows"
    rg_verdict=$(cat "$rg_dir/verdict" 2> /dev/null)
  else
    rg_verdict="no report"
    row gate - - "$rg_label" - - - - - - FAIL "the gate produced no report; see gate.$rg_label.log"
  fi
  case "$rg_verdict" in
    PASS) ;;
    PARTIAL*) case " $* " in *" --models "*) ;; *) add_reject "gate $rg_label: partial without --models";; esac;;
    INVALID*) add_reject "gate $rg_label INVALID: repeat on a quieter machine";;
    *) add_reject "gate $rg_label: $rg_verdict";;
  esac
  : "$rg_status"
}
run_gate 0m 0m "$head_sha"
if [ $brief_ok -eq 1 ]; then
  n=0
  while IFS= read -r line; do
    case "$line" in ''|'#'*) continue;; esac
    n=$((n + 1))
    # shellcheck disable=SC2086
    set -- $line
    s1=$1; shift
    steps_run="$steps_run $s1"
    run_gate "$n.$s1" "$s1" "$head_sha" "$@"
  done < "$out/steps.txt"
fi
if [ -n "$engine_change" ]; then
  impl=$(awk -F '\t' '$1 == "implemented" { print $5; exit }' "$out/gate.0m/report.tsv" 2> /dev/null)
  for gs in "1 check" "2 characters" "3 keys" "4 elimination" "5 gram" "6 certify"; do
    k=${gs%% *}; last=${gs#* }
    case " $impl " in *" $last "*) ;; *) continue;; esac
    case " $steps_run " in *" $k "*) continue;; esac
    steps_run="$steps_run $k"
    run_gate "auto.$k" "$k" "$head_sha"
  done
fi
# Test hooks, or self-tests skipped because a hook was set, never pass into an accepted report.
if awk -F '\t' 'NR > 1 && ($11 == "HOOKS" || $11 == "SKIPPED") { f = 1 } END { exit !f }' "$rows"; then
  if [ $accept_selftest -eq 1 ]; then row hooks - - - - - - - - - SELFTEST "acceptance ran inside the gate's self-test"
  else row hooks - - - - - - - - - FAIL "a gate report used test hooks or skipped the trusted self-tests"; add_reject "test hooks"; fi
else row hooks - - - - - - - - - PASS ""; fi

git -C "$repo" diff "$base" "$head_sha" -- docs/DESIGN.md > "$out/departures.diff"
if [ -s "$out/departures.diff" ]; then row departures - - docs/DESIGN.md changed - - - - - CHANGED "the maintainer must approve"; add_hold "the change edits docs/DESIGN.md"
else row departures - - docs/DESIGN.md unchanged - - - - - PASS ""; fi
row audit - - - - - - - - - PENDING "run the independent audit, then accept.sh --audit"

if awk -F '\t' 'NR > 1 && ($11 == "FAIL" || $11 == "MISSING") { f = 1 } END { exit !f }' "$rows"; then
  add_reject "$(awk -F '\t' 'NR > 1 && ($11 == "FAIL" || $11 == "MISSING") { n++ } END { print n }' "$rows") failed or missing rows"
fi

# Compliance: every check required for the steps this task ran must have rows.
applies() {   # applies SPEC STEPS_RUN
  [ "$1" = all ] && return 0
  for tok in $1; do
    for st in $2; do
      case "$tok" in
        *-*) a=${tok%-*}; b=${tok#*-}
             case "$st" in [0-9]) [ "$st" -ge "$a" ] && [ "$st" -le "$b" ] && return 0;; esac;;
        *) [ "$tok" = "$st" ] && return 0;;
      esac
    done
  done
  return 1
}
: > "$out/compliance.tsv"
tail -n +2 "$here/compliance.tsv" | while IFS="$tab" read -r dec stmt chk spec; do
  if applies "$spec" "$steps_run"; then req=yes; else req=no; fi
  res=$(awk -F '\t' -v c="$chk" 'NR > 1 && $1 == c { n++; if ($11 == "FAIL" || $11 == "MISSING") b = 1; else if ($11 == "PENDING") p = 1; else if ($11 != "PASS" && o == "") o = $11 }
          END { if (!n) print "not run"; else if (b) print "FAIL"; else if (p) print "PENDING"; else if (o != "") print o; else print "PASS" }' "$rows")
  printf '%s\t%s\t%s\t%s\t%s\n' "$dec" "$stmt" "$chk" "$req" "$res"
done > "$out/compliance.tsv"
missing_req=$(awk -F '\t' '$4 == "yes" && $5 == "not run" { printf "%s%s", (n++ ? ", " : ""), $3 }' "$out/compliance.tsv")
[ -n "$missing_req" ] && add_reject "required checks not run: $missing_req"

if [ -n "$reject" ]; then verdict="REJECTED: $reject${hold:+; also held: $hold}"; code=1
elif [ -n "$hold" ]; then verdict="HELD: $hold"; code=3
else verdict="PENDING AUDIT"; code=0; fi
printf '%s\n' "$verdict" > "$out/verdict"
render "$out"
echo "$out/report.md"; echo "verdict: $verdict"; exit $code
