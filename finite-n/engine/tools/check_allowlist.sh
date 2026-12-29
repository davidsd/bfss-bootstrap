#!/bin/sh
# Fails if a change touches a file outside a brief's allowlist (docs/DESIGN.md §11.6, docs/FILE_FORMATS.md §8).
# The allowlist holds one shell glob per line ('*' also matches '/'); blank lines and '#' comments are ignored.
# Usage: check_allowlist.sh BASE HEAD ALLOWLIST_FILE [REPO]
set -u
if [ $# -lt 3 ]; then
  echo "usage: check_allowlist.sh BASE HEAD ALLOWLIST_FILE [REPO]" >&2
  exit 2
fi
base=$1; head=$2; list=$3; repo=${4:-$(cd "$(dirname "$0")/.." && pwd)}
if [ ! -f "$list" ]; then
  echo "allowlist: file not found: $list" >&2
  exit 2
fi
changed=$(git -C "$repo" diff --name-only --no-renames "$base" "$head") || exit 2
status=0
count=0
while IFS= read -r f; do
  [ -z "$f" ] && continue
  count=$((count + 1))
  ok=0
  while IFS= read -r p; do
    case "$p" in ''|'#'*) continue;; esac
    case "$f" in $p) ok=1; break;; esac
  done < "$list"
  if [ $ok -eq 0 ]; then
    echo "outside the allowlist: $f"
    status=1
  fi
done <<EOF
$changed
EOF
if [ $status -eq 0 ]; then
  echo "allowlist: ok ($count files changed)"
fi
exit $status
