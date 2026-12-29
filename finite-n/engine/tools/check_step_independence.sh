#!/bin/sh
# Fails if one step depends on another step's code (docs/DESIGN.md D4, §3.2, §11.4, §11.7 G10).
#
# Text rules, on every C or C++ file of src/ (tools/tree_files.sh; #include and #import alike):
#   - a step includes only the libraries below it in §3.2 (exact, group, tensor, algebra, model, plan, kernels) and
#     its own files: never another step, and never runner, workflows or cli, so no header of a higher layer can
#     carry one step into another;
#   - inside a step, includes may not climb out with ".." and may not be computed by a macro;
#   - the libraries include no step at all;
#   - CMake files of a step may not name another step's directory or target (step_<name>), library CMake files name
#     no step, and no CMake file adds the steps directory itself to the include path.
# Build rules, with BUILD (the gate always passes it):
#   - includes: every header the compiler read for a translation unit of step <a>, directly or through other headers
#     (tools/build_files.sh --deps), lies outside every other step; a library's translation units read no step file;
#   - links: in CMake's own target graph (BUILD/.cmake/api/v1/reply, the file API), no target built from one step's
#     sources depends, directly or through other targets, on a target built from another step's sources, and no
#     library target depends on any step target.
# Usage: check_step_independence.sh [ROOT] [BUILD]
set -u
root=${1:-$(cd "$(dirname "$0")/.." && pwd)}
root=$(cd "$root" && pwd -P) || exit 2
build=${2:-}
here=$(cd "$(dirname "$0")" && pwd -P)
src="$root/src"
if [ ! -d "$src" ]; then echo "step_independence: no src/ yet; nothing to check"; exit 0; fi
steps=$(find "$src/steps" -mindepth 1 -maxdepth 1 -type d 2> /dev/null | sed 's#.*/##' | sort | tr '\n' ' ')
cxx='\.(c|cc|cpp|cxx|c\+\+|h|hh|hpp|hxx|h\+\+|inc|inl|ipp|tpp|ixx|cppm|mm|m)$'
files=$("$here/tree_files.sh" "$root" | awk -v r="$src/" -v x="$cxx" 'index($0, r) == 1 && $0 ~ x')
status=0
libs='exact group tensor algebra model plan kernels figures'
if [ -n "$files" ]; then
  # shellcheck disable=SC2086
  awk -v src="$src" -v steps="$steps" -v libs="$libs" '
    function norm(p,   n, a, out, i, k) {
      n = split(p, a, "/"); k = 0
      for (i = 1; i <= n; i++) {
        if (a[i] == "" || a[i] == ".") continue
        if (a[i] == "..") { if (k > 0) k--; else return "../OUTSIDE"; continue }
        out[++k] = a[i]
      }
      p = ""; for (i = 1; i <= k; i++) p = p (i > 1 ? "/" : "") out[i]
      return p
    }
    function exists(rel,   line, r) { r = (getline line < (src "/" rel)); close(src "/" rel); return r >= 0 }
    function owner(rel,   a) { if (split(rel, a, "/") >= 3 && a[1] == "steps") return a[2]; return "" }
    BEGIN { ns = split(steps, sname, " "); for (i = 1; i <= ns; i++) isstep[sname[i]] = 1
            nl = split(libs, ln, " "); for (i = 1; i <= nl; i++) lib[ln[i]] = 1 }
    FNR == 1 { rel = substr(FILENAME, length(src) + 2); split(rel, ra, "/"); layer = ra[1]; mine = owner(rel)
               dir = rel; sub(/\/[^\/]*$/, "", dir); if (dir == rel) dir = "" }
    /^[[:space:]]*#[[:space:]]*(include|import)/ {
      line = $0; sub(/^[[:space:]]*#[[:space:]]*(include|import)[[:space:]]*/, "", line)
      kind = substr(line, 1, 1)
      if (kind == "\"") { p = substr(line, 2); sub(/".*/, "", p) }
      else if (kind == "<") { p = substr(line, 2); sub(/>.*/, "", p) }
      else { if (layer == "steps") { printf "step_independence: computed include in %s:%d\n", FILENAME, FNR; bad = 1 }; next }
      if (layer == "steps" && p ~ /(^|\/)\.\.(\/|$)/) { printf "step_independence: include leaves the step (\"..\") in %s:%d: %s\n", FILENAME, FNR, p; bad = 1; next }
      cand = ""
      if (kind == "\"" && dir != "") { c1 = norm(dir "/" p); if (exists(c1)) cand = c1 }
      if (cand == "") {
        c2 = norm(p); split(c2, c2a, "/")
        if (exists(c2) || c2a[1] == "steps" || (c2a[1] in lib) || c2a[1] == "runner" || c2a[1] == "workflows" || c2a[1] == "cli") cand = c2
      }
      if (cand == "") {
        # Not a file of src/: a system or third-party header, unless it names a step through an include directory.
        split(norm(p), fa, "/")
        if (layer == "steps" && (fa[1] in isstep) && fa[1] != mine && !(fa[1] in lib)) {
          printf "step_independence: step %s reaches step %s through an include directory in %s:%d: %s\n", mine, fa[1], FILENAME, FNR, p; bad = 1 }
        next
      }
      split(cand, ca, "/"); tl = ca[1]; t = owner(cand)
      if (layer == "steps") {
        if (t != "" && t != mine) { printf "step_independence: step %s includes step %s in %s:%d: %s\n", mine, t, FILENAME, FNR, p; bad = 1 }
        else if (t == "" && !(tl in lib)) { printf "step_independence: step %s includes %s, a layer above the steps, in %s:%d: %s\n", mine, tl, FILENAME, FNR, p; bad = 1 }
      } else if ((layer in lib) && t != "") { printf "step_independence: library %s includes step %s in %s:%d: %s\n", layer, t, FILENAME, FNR, p; bad = 1 }
    }
    END { exit bad ? 1 : 0 }' $files || status=1
fi
# CMake files.
for cm in $("$here/tree_files.sh" "$root" | grep -E '/CMakeLists\.txt$|\.cmake$'); do
  if grep -n -E 'include_directories' "$cm" 2> /dev/null | grep -q -E 'steps([\"/ )]|$)'; then
    echo "step_independence: ${cm#"$root"/} adds a steps directory to the include path"; status=1
  fi
  case "$cm" in "$src"/*) ;; *) continue;; esac
  rel=${cm#"$src"/}; layer=${rel%%/*}
  case "$rel" in
    steps/*/*) mine=$(printf '%s' "$rel" | cut -d/ -f2)
               for t in $steps; do
                 [ "$t" = "$mine" ] && continue
                 if grep -n -E "(steps/|\.\./)$t([/ )\"]|\$)|step_$t([^A-Za-z0-9_]|\$)" "$cm" > /dev/null 2>&1; then
                   echo "step_independence: $rel names step $t"; status=1
                 fi
               done;;
    *) case " $libs " in *" $layer "*)
         if grep -n -E 'steps/|step_[A-Za-z]' "$cm" > /dev/null 2>&1; then echo "step_independence: library CMake $rel names a step"; status=1; fi;;
       esac;;
  esac
done
# Build records.
if [ -n "$build" ]; then
  deps=$("$here/build_files.sh" --deps "$root" "$build") || { echo "step_independence: cannot read the compiler's records in $build"; exit 1; }
  printf '%s\n' "$deps" | awk -F '\t' -v src="$src/" -v libs="$libs" '
    function owner(p,   rel, a) { if (index(p, src) != 1) return ""; rel = substr(p, length(src) + 1); if (split(rel, a, "/") >= 3 && a[1] == "steps") return a[2]; return "" }
    function layer(p,   rel, a) { if (index(p, src) != 1) return ""; rel = substr(p, length(src) + 1); split(rel, a, "/"); return a[1] }
    BEGIN { nl = split(libs, ln, " "); for (i = 1; i <= nl; i++) lib[ln[i]] = 1 }
    NF >= 1 { tu = $1; mine = owner(tu); ly = layer(tu); n = split($2, d, " ")
      for (i = 1; i <= n; i++) { t = owner(d[i])
        if (t == "") continue
        if (mine != "" && t != mine) { printf "step_independence: %s (step %s) reads %s (step %s)\n", tu, mine, d[i], t; bad = 1 }
        else if (mine == "" && (ly in lib)) { printf "step_independence: %s (library %s) reads %s (step %s)\n", tu, ly, d[i], t; bad = 1 }
      } }
    END { exit bad ? 1 : 0 }' || status=1
  reply="$build/.cmake/api/v1/reply"
  if [ ! -d "$reply" ] || ! ls "$reply"/target-*.json > /dev/null 2>&1; then
    if ls "$build"/compile_commands.json > /dev/null 2>&1 && [ -n "$(jq -r '.[].file' "$build/compile_commands.json" 2> /dev/null | grep "/src/")" ]; then
      echo "step_independence: no CMake target graph in $reply (the gate queries codemodel-v2 before configuring)"; status=1
    fi
  else
    # One line per target: id, step owner of its sources ("-" if none), library layer ("-" if none), direct dependency ids.
    for t in "$reply"/target-*.json; do
      jq -r --arg src "src/" '[.id,
          ([.sources[]?.path | select(startswith("src/steps/")) | split("/")[2]] | unique | join(",") | if . == "" then "-" else . end),
          ([.sources[]?.path | select(startswith("src/")) | split("/")[1] | select(. == "exact" or . == "group" or . == "tensor" or . == "algebra" or . == "model" or . == "plan" or . == "kernels" or . == "figures")] | unique | join(",") | if . == "" then "-" else . end),
          ([.dependencies[]?.id] | join(" ")), .name] | @tsv' "$t"
    done | awk -F '\t' '
      { id[NR] = $1; own[$1] = $2; lay[$1] = $3; dep[$1] = $4; nm[$1] = $5; n = NR }
      function reach(x, seen,   k, a, i) { k = split(dep[x], a, " "); for (i = 1; i <= k; i++) if (!(a[i] in seen)) { seen[a[i]] = 1; reach(a[i], seen) } }
      END {
        for (i = 1; i <= n; i++) {
          x = id[i]; if (own[x] == "-" && lay[x] == "-") continue
          delete seen; reach(x, seen)
          for (y in seen) {
            if (own[y] == "-" || !(y in own)) continue
            if (own[x] != "-" && own[y] != own[x]) { printf "step_independence: target %s (step %s) depends on target %s (step %s)\n", nm[x], own[x], nm[y], own[y]; bad = 1 }
            else if (own[x] == "-" && lay[x] != "-") { printf "step_independence: library target %s depends on step target %s\n", nm[x], nm[y]; bad = 1 }
          }
        }
        exit bad ? 1 : 0 }' || status=1
  fi
fi
[ $status -eq 0 ] && echo "step_independence: ok ($(printf '%s\n' "$steps" | wc -w | tr -d ' ') steps$( [ -n "$build" ] && printf ', build records checked'))"
exit $status
