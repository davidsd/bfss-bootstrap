#!/bin/sh
# Fails if C or C++ code sits outside the places the design allows (docs/DESIGN.md §3.1, §11.7 G10), so engine code
# cannot escape the other design checks by living elsewhere:
#   - C/C++ files, by extension (including .inl, .ipp, .mm), only under src/, tests/, tools/certcheck/,
#     tools/measure/ and third_party/; every file of the tree is listed (tools/tree_files.sh), so no directory name
#     hides a file;
#   - src/ holds only the layers of §3.1 (exact, group, tensor, algebra, model, plan, kernels, steps, runner, workflows,
#     figures, cli) and CMakeLists.txt;
#   - with BUILD, every file of ROOT the compiler read for that build (tools/build_files.sh), whatever its name, lies
#     in one of those places too.
# Usage: check_source_layout.sh [ROOT] [BUILD]
set -u
root=${1:-$(cd "$(dirname "$0")/.." && pwd)}
root=$(cd "$root" && pwd -P) || exit 2
build=${2:-}
here=$(cd "$(dirname "$0")" && pwd -P)
status=0
cxx='\.(c|cc|cpp|cxx|c\+\+|h|hh|hpp|hxx|h\+\+|inc|inl|ipp|tpp|ixx|cppm|mm|m)$'
code=$("$here/tree_files.sh" "$root" | grep -E "$cxx")
if [ -n "$build" ]; then
  more=$("$here/build_files.sh" "$root" "$build") || { echo "source_layout: cannot read the compiler's records in $build"; exit 1; }
  code=$(printf '%s\n%s\n' "$code" "$more" | grep . | sort -u)
fi
for f in $code; do
  rel=${f#"$root"/}
  case "$rel" in
    src/*|tests/*|tools/certcheck/*|tools/measure/*|third_party/*|'old_SU(N)/'*) ;;   # old_SU(N): the previous engine's native kernels
    *) echo "source_layout: C/C++ outside the allowed places: $rel"; status=1;;
  esac
done
if [ -d "$root/src" ]; then
  for e in "$root"/src/* "$root"/src/.[!.]*; do
    [ -e "$e" ] || continue
    name=$(basename "$e")
    if [ -d "$e" ]; then
      case "$name" in
        exact|group|tensor|algebra|model|plan|kernels|steps|runner|workflows|figures|cli) ;;
        *) echo "source_layout: src/$name is not one of the engine's layers"; status=1;;
      esac
    else
      case "$name" in
        CMakeLists.txt) ;;
        *) echo "source_layout: src/$name: only layer directories and CMakeLists.txt belong in src/"; status=1;;
      esac
    fi
  done
fi
n=$(printf '%s\n' "$code" | grep -c .)
[ $status -eq 0 ] && echo "source_layout: ok ($n C/C++ files$( [ -n "$build" ] && printf ', build records checked'))"
exit $status
