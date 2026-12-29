#!/bin/sh
# Fails if engine code, model data or build files name the reference data (docs/DESIGN.md §11.4, §11.7 G1, G10).
#
# The guarantee is the gate's sandbox (docs/FILE_FORMATS.md §7.1): the program under test and its build cannot read
# reference data, the gate's files or anything else outside their own copy, whatever the code does. This text check
# catches the honest mistakes early, in the developer's own test run:
#   - string literals naming reference data, in engine code (src/);
#   - the gate's data tables and evidence files, named anywhere in engine code, models, recipes or CMake files;
#   - adjacent string literals in engine code, also across line breaks, which could assemble such a name;
#   - the word "reference" anywhere in a CMake file, a model or a recipe (the design gives them no reason to name it).
# Files: every file of the tree (tools/tree_files.sh) under src/, models/ and recipes/, and every CMake file; with
# BUILD, also every file the compiler read for that build outside tests/, third_party/ and tools/ (tools/build_files.sh).
# Usage: check_no_reference_reads.sh [ROOT] [BUILD]
set -u
root=${1:-$(cd "$(dirname "$0")/.." && pwd)}
root=$(cd "$root" && pwd -P) || exit 2
build=${2:-}
here=$(cd "$(dirname "$0")" && pwd -P)
status=0
cxx='\.(c|cc|cpp|cxx|c\+\+|h|hh|hpp|hxx|h\+\+|inc|inl|ipp|tpp|ixx|cppm|mm|m)$'
tree=$("$here/tree_files.sh" "$root")
src_files=$(printf '%s\n' "$tree" | awk -v r="$root/src/" 'index($0, r) == 1')
if [ -n "$build" ]; then
  more=$("$here/build_files.sh" "$root" "$build" | awk -v r="$root/" '{ rel = substr($0, length(r) + 1) } rel !~ /^(tests|third_party|tools)\// { print }') \
    || { echo "no_reference_reads: cannot read the compiler's records in $build"; exit 1; }
  src_files=$(printf '%s\n%s\n' "$src_files" "$more" | grep . | sort -u)
fi
data_files=$(printf '%s\n' "$tree" | awk -v m="$root/models/" -v r="$root/recipes/" 'index($0, m) == 1 || index($0, r) == 1 || /\/CMakeLists\.txt$/ || /\.cmake$/')
words='known_values|hidden_checks|required_models|gate_quantities|MQM_REFERENCE|reference/|evidence/'
if [ -n "$src_files" ]; then
  # shellcheck disable=SC2086
  hits=$(grep -n -E -e '"[^"]*[Rr][Ee][Ff][Ee][Rr][Ee][Nn][Cc][Ee][^"]*"' -e "$words" $src_files)
  if [ -n "$hits" ]; then echo "no_reference_reads: engine code names reference data:"; echo "$hits"; status=1; fi
  # Adjacent string literals, also across line breaks: each file is read as one line, without its // comments.
  for f in $src_files; do
    case "$f" in *.txt|*.cmake) continue;; esac
    if sed -e 's#//.*$##' "$f" | tr '\n' ' ' | grep -q -E '"[^"]*"[[:space:]]*"[^"]*"'; then
      echo "no_reference_reads: adjacent string literals in $f (could assemble a path)"; status=1
    fi
  done
fi
if [ -n "$data_files" ]; then
  # shellcheck disable=SC2086
  hits=$(grep -n -i -E -e "$words" -e '(^|[^A-Za-z0-9_])reference([^A-Za-z0-9_]|$)' $data_files)
  if [ -n "$hits" ]; then echo "no_reference_reads: model, recipe or build files name reference data:"; echo "$hits"; status=1; fi
fi
[ $status -eq 0 ] && echo "no_reference_reads: ok"
exit $status
