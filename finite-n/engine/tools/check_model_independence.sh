#!/bin/sh
# Fails if engine code names a model or a model-specific constant (docs/DESIGN.md D2, D7, §11.4, §11.7 G10).
#
# The names come from the model files in models/ and from tools/model_names.txt. Every identifier is split into parts
# at underscores, case changes and digits (BfssModel -> bfss model, kDVec -> k d vec, bfss9_dim -> bfss 9 dim), and
# fails when it contains a name's parts in order. So is_bfss, BFSS_MASS, BfssModel, kDVec and bfss9_dim are all
# caught, while symmetry does not match ym.
#
# Files: every file of src/ with a C or C++ extension (including .inl, .ipp, .mm) and every CMake file of the tree.
# With BUILD, also every file of ROOT the compiler read for that build (tools/build_files.sh), outside tests/,
# third_party/ and tools/, whatever its name.
#
# Limits: a bare number (9, 16) cannot be recognised as a model constant by text. The required models span spinor
# dimensions 16, 8, 4 and 2, vector dimensions 9, 5, 3 and 2, and gauge ranks N = 2 and 3 (the hidden other-N runs),
# so a hard-coded dimension fails one of their gates instead.
# Usage: check_model_independence.sh [ROOT] [NAMES_FILE] [BUILD]
#   NAMES_FILE defaults to ROOT/tools/model_names.txt; the gate passes main's trusted copy.
set -u
root=${1:-$(cd "$(dirname "$0")/.." && pwd)}
root=$(cd "$root" && pwd -P) || exit 2
names_file=${2:-$root/tools/model_names.txt}
build=${3:-}
here=$(cd "$(dirname "$0")" && pwd -P)
names=$( { find "$root/models" -type f -name '*.model' 2> /dev/null | sed -e 's#.*/##' -e 's#\.model$##'
           grep -v -e '^[[:space:]]*#' -e '^[[:space:]]*$' "$names_file" 2> /dev/null; } | sort -u )
if [ -z "$names" ]; then echo "model_independence: no names to check (tools/model_names.txt missing?)"; exit 1; fi
list=$(mktemp "${TMPDIR:-/tmp}/mqm_mi.XXXXXX") || exit 2
namefile=$(mktemp "${TMPDIR:-/tmp}/mqm_mi.XXXXXX") || exit 2
trap 'rm -f "$list" "$namefile"' EXIT
cxx='\.(c|cc|cpp|cxx|c\+\+|h|hh|hpp|hxx|h\+\+|inc|inl|ipp|tpp|ixx|cppm|mm|m)$'
{
  "$here/tree_files.sh" "$root" | awk -v r="$root/src/" -v x="$cxx" 'index($0, r) == 1 && $0 ~ x'
  "$here/tree_files.sh" "$root" | grep -E '/CMakeLists\.txt$|\.cmake$'
  if [ -n "$build" ]; then
    "$here/build_files.sh" "$root" "$build" | awk -v r="$root/" '{ rel = substr($0, length(r) + 1) } rel !~ /^(tests|third_party|tools)\// { print }' \
      || { echo "model_independence: cannot read the compiler's records in $build"; exit 2; }
  fi
} | sort -u > "$list"
if [ ! -s "$list" ]; then echo "model_independence: no engine sources yet; nothing to check ($(printf '%s\n' "$names" | grep -c .) names)"; exit 0; fi
printf '%s\n' "$names" > "$namefile"
awk '
  function cls(c) { if (c ~ /[a-z]/) return "l"; if (c ~ /[A-Z]/) return "u"; if (c ~ /[0-9]/) return "d"; return "o" }
  function parts(tok, out,   n, i, c, prev, nxt, cur) {
    n = 0; cur = ""; prev = ""
    for (i = 1; i <= length(tok); i++) {
      c = substr(tok, i, 1); nxt = substr(tok, i + 1, 1)
      if (c == "_") { if (cur != "") out[++n] = tolower(cur); cur = ""; prev = c; continue }
      if (cur != "" && ((cls(c) == "d") != (cls(prev) == "d"))) { out[++n] = tolower(cur); cur = "" }
      else if (c ~ /[A-Z]/ && cur != "" && (prev ~ /[a-z]/ || (prev ~ /[A-Z]/ && nxt ~ /[a-z]/))) { out[++n] = tolower(cur); cur = "" }
      cur = cur c; prev = c
    }
    if (cur != "") out[++n] = tolower(cur)
    return n
  }
  FNR == NR { nn++; delete np; k = parts($0, np); nlen[nn] = k; for (j = 1; j <= k; j++) npart[nn, j] = np[j]; nname[nn] = $0; next }
  {
    line = $0
    while (match(line, /[A-Za-z_][A-Za-z0-9_]*/)) {
      tok = substr(line, RSTART, RLENGTH); line = substr(line, RSTART + RLENGTH)
      delete tp; m = parts(tok, tp)
      for (q = 1; q <= nn; q++) {
        for (s = 1; s + nlen[q] - 1 <= m; s++) {
          ok = 1
          for (j = 1; j <= nlen[q]; j++) if (tp[s + j - 1] != npart[q, j]) { ok = 0; break }
          if (ok) { printf "model name \"%s\" in %s:%d: %s\n", nname[q], FILENAME, FNR, tok; bad = 1; break }
        }
      }
    }
  }
  END { exit bad ? 1 : 0 }' "$namefile" $(cat "$list")
status=$?
[ $status -eq 0 ] && echo "model_independence: ok ($(printf '%s\n' "$names" | grep -c .) names, $(grep -c . "$list") files)"
exit $status
