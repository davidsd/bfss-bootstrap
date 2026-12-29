#!/bin/sh
# Fails if the kernels (src/kernels/) use what makes hot loops slow (docs/DESIGN.md §3.5, §11.4, §11.7 G10).
#   - Forbidden: maps and sets, std::function, allocating containers and smart pointers, strings and string
#     conversion, streams and stdio, regex, any/pmr, new/delete, the malloc family, parsing calls, FLINT/GMP object
#     initialisation (which allocates), and dispatch: virtual functions, function pointers, std::invoke and std::bind.
#   - Text is normalised first: whitespace around :: is removed, so `std :: map` reads as std::map. Aliases of std
#     (`namespace s = std;`) and `using namespace std` are refused, since they would hide the names above.
#   - Kernels include only the allowed standard headers below and other kernel headers. A quote-form include that
#     names no file next to the kernel ("vector") resolves to a standard header and must be on the allowed list.
# Files: every file of src/kernels/; C and C++ sources and headers by extension (including .inl, .ipp, .mm), and
# nothing else except CMakeLists.txt. With BUILD, also every file of src/kernels/ the compiler read for that build
# (tools/build_files.sh), whatever its name.
# Kernels take flat arrays and spans from the plan; the exact fallback lives outside the kernels (§3.7).
# Usage: check_kernel_lint.sh [ROOT] [BUILD]
set -u
root=${1:-$(cd "$(dirname "$0")/.." && pwd)}
root=$(cd "$root" && pwd -P) || exit 2
build=${2:-}
here=$(cd "$(dirname "$0")" && pwd -P)
k="$root/src/kernels"
cxx='\.(c|cc|cpp|cxx|c\+\+|h|hh|hpp|hxx|h\+\+|inc|inl|ipp|tpp|ixx|cppm|mm|m)$'
all=$("$here/tree_files.sh" "$root" | awk -v r="$k/" 'index($0, r) == 1')
compiled=""
if [ -n "$build" ]; then
  compiled=$("$here/build_files.sh" "$root" "$build" | awk -v r="$k/" 'index($0, r) == 1') || { echo "kernel_lint: cannot read the compiler's records in $build"; exit 1; }
  all=$(printf '%s\n%s\n' "$all" "$compiled" | grep . | sort -u)
fi
if [ -z "$all" ]; then echo "kernel_lint: no kernel files yet; nothing to check"; exit 0; fi
status=0
# A compiled file is code whatever its name.
files=$( { printf '%s\n' "$all" | grep -E "$cxx"; printf '%s\n' "$compiled"; } | grep . | sort -u)
other=$(printf '%s\n' "$all" | grep -v -E "$cxx" | grep -v -E '/CMakeLists\.txt$' | while IFS= read -r f; do
  [ -n "$f" ] && ! printf '%s\n' "$compiled" | grep -q -x -F "$f" && printf '%s\n' "$f"; done)
if [ -n "$other" ]; then echo "kernel_lint: unexpected files in src/kernels/:"; echo "$other"; status=1; fi
[ -z "$files" ] && { [ $status -eq 0 ] && echo "kernel_lint: ok (no kernel sources yet)"; exit $status; }
tmp=$(mktemp -d "${TMPDIR:-/tmp}/mqm_kl.XXXXXX") || exit 2
trap 'rm -rf "$tmp"' EXIT
pat='std::(map|multimap|unordered_map|unordered_multimap|set|multiset|unordered_set|unordered_multiset|function|move_only_function|string|wstring|u8string|basic_string|to_string|stoi|stol|stoll|stod|regex|stringstream|istringstream|ostringstream|ostream|istream|ifstream|ofstream|fstream|cout|cerr|clog|vector|deque|list|forward_list|shared_ptr|make_shared|unique_ptr|make_unique|any|pmr|format|print|invoke|bind)\b'
pat="$pat"'|\bnew\b|\bdelete\b|\bvirtual\b|\b(malloc|calloc|realloc|free|aligned_alloc|posix_memalign|valloc|alloca|strdup|strtol|strtoll|strtoul|strtoull|strtod|strtof|atoi|atol|atoll|atof|sscanf|scanf|fscanf|printf|fprintf|sprintf|snprintf|puts|fopen|fread|fwrite)\b'
pat="$pat"'|\b(fmpz|fmpq|fmpz_mat|fmpq_mat|nmod_mat|nmod_poly|mpz|mpq|mpfr)_init[0-9a-z_]*\b|\bflint_(malloc|calloc|realloc)\b'
pat="$pat"'|\bnamespace[[:space:]]+[A-Za-z_][A-Za-z0-9_]*[[:space:]]*=[[:space:]]*(::)?std\b|\busing[[:space:]]+namespace[[:space:]]+(::)?std\b'
pat="$pat"'|\([[:space:]]*\*[[:space:]]*[A-Za-z_][A-Za-z0-9_]*[[:space:]]*\)[[:space:]]*\('
allowed='cstdint|cstddef|cstring|climits|cfloat|cmath|limits|type_traits|span|array|bit|utility|algorithm|concepts|numeric|cassert|stdint\.h|stddef\.h|string\.h|limits\.h|float\.h|math\.h|assert\.h'
printf '%s\n' "$files" | while IFS= read -r f; do
  [ -n "$f" ] || continue
  sed -E 's/[[:space:]]*::[[:space:]]*/::/g' "$f" > "$tmp/n"
  grep -n -E -e "$pat" "$tmp/n" | sed "s#^#$f:#"
  grep -n -E '^[[:space:]]*#[[:space:]]*(include|import)' "$f" | while IFS= read -r line; do
    inc=$(printf '%s' "$line" | sed -E 's/^[0-9]+:[[:space:]]*#[[:space:]]*(include|import)[[:space:]]*//')
    case "$inc" in
      \<*) h=$(printf '%s' "$inc" | sed -E 's/^<([^>]*)>.*/\1/')
           printf '%s\n' "$h" | grep -q -x -E "$allowed" || echo "$f:$line: header <$h> not allowed in kernels";;
      \"*) h=$(printf '%s' "$inc" | sed -E 's/^"([^"]*)".*/\1/')
           case "$h" in
             *..*) echo "$f:$line: kernel include leaves src/kernels/";;
             kernels/*) ;;
             */*) echo "$f:$line: kernel includes a non-kernel header";;
             *) if [ ! -f "$(dirname "$f")/$h" ]; then
                  printf '%s\n' "$h" | grep -q -x -E "$allowed" || echo "$f:$line: \"$h\" is no kernel file, so it is the standard header <$h>, not allowed in kernels"
                fi;;
           esac;;
      *) echo "$f:$line: computed include in kernels";;
    esac
  done
done > "$tmp/hits"
if [ -s "$tmp/hits" ]; then echo "kernel_lint: forbidden in kernels:"; cat "$tmp/hits"; status=1; fi
[ $status -eq 0 ] && echo "kernel_lint: ok ($(printf '%s\n' "$files" | grep -c .) files)"
exit $status
