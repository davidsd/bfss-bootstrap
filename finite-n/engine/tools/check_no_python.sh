#!/bin/sh
# Fails if the repository contains anything of the interpreted language D1 forbids (docs/DESIGN.md D1, §11.7 G10;
# AGENTS.md). It scans every file of the tree (tools/tree_files.sh), whatever its directory or extension:
#   - no source, compiled, notebook or packaging files of that language, by name;
#   - no file whose first line is a shebang naming the interpreter;
#   - the interpreter's name, as a word, in no file except documentation (.md), data tables (.tsv), exported reference
#     data (reference/) and vendored headers (third_party/), which may record how old data was produced.
# The gate also runs every build and every program run in a sandbox that refuses to start the interpreter at all
# (docs/FILE_FORMATS.md §7.1).
# Usage: check_no_python.sh [ROOT]
set -u
root=${1:-$(cd "$(dirname "$0")/.." && pwd)}
root=$(cd "$root" && pwd -P) || exit 2
here=$(cd "$(dirname "$0")" && pwd -P)
tmp=$(mktemp "${TMPDIR:-/tmp}/mqm_np.XXXXXX") || exit 2
trap 'rm -f "$tmp"' EXIT
status=0
interp='pyth''on'
api='pybi''nd11|PyOb''ject|Py_Init''ialize'
"$here/tree_files.sh" "$root" > "$tmp" || { echo "no_python: cannot list the files of $root"; exit 2; }

bad=$(grep -E '\.(py|pyc|pyo|pyx|pxd|pyi|pyw|pyz|ipynb)$|/(pyproject\.toml|setup\.py|setup\.cfg|Pipfile|Pipfile\.lock|tox\.ini|requirements[^/]*\.txt|environment\.ya?ml|conda[^/]*\.ya?ml)$' "$tmp")
if [ -n "$bad" ]; then echo "no_python: files found:"; echo "$bad"; status=1; fi

n=0
while IFS= read -r f; do
  n=$((n + 1))
  first=$(head -c 200 "$f" 2> /dev/null | head -n 1)
  case "$first" in
    '#!'*"$interp"*) echo "no_python: interpreter shebang in $f"; status=1;;
  esac
  rel=${f#"$root"/}
  case "$rel" in
    *.md|*.tsv|reference/*|third_party/*|'old_SU(N)/'*) continue;;   # old_SU(N): the previous engine, kept as it was
  esac
  hits=$(grep -I -n -i -E "(^|[^A-Za-z0-9_])$interp[0-9.]*([^A-Za-z0-9_]|\$)|$api" "$f" 2> /dev/null)
  if [ -n "$hits" ]; then echo "no_python: $rel:"; printf '%s\n' "$hits" | head -5; status=1; fi
done < "$tmp"
[ $status -eq 0 ] && echo "no_python: ok ($n files scanned)"
exit $status
