#!/bin/sh
# Prints every file of a source tree, one absolute path per line (docs/DESIGN.md §11.7, G10).
#   - In a git checkout: the tracked files, plus untracked files that are not ignored. A developer's build directory
#     is left out by .gitignore, while anything committed is always listed, whatever its directory or extension.
#   - Elsewhere, such as the gate's export of a commit, which holds only committed files: every file.
# Usage: tree_files.sh ROOT
set -u
root=$(cd "${1:?usage: tree_files.sh ROOT}" && pwd -P) || exit 2
top=$(git -C "$root" rev-parse --show-toplevel 2> /dev/null || true)
if [ -n "$top" ] && [ "$(cd "$top" && pwd -P)" = "$root" ]; then
  git -C "$root" ls-files --cached --others --exclude-standard | while IFS= read -r f; do
    [ -f "$root/$f" ] && printf '%s/%s\n' "$root" "$f"
  done
else
  find "$root" -path "$root/.git" -prune -o -type f -print
fi
