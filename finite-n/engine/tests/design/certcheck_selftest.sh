#!/bin/sh
# Self-test of tools/certcheck (docs/FILE_FORMATS.md §10): every fixture in tests/design/certs gives exactly its
# expected first line, second (SHAPE) line and exit status, including forged and malformed certificates that must be
# rejected: a repeated header line, a missing point, a point whose sense differs, a header statement after the
# objective.
# Usage: tests/design/certcheck_selftest.sh CERTCHECK_BINARY [FIXTURE_DIR]
set -u
bin=${1:?usage: certcheck_selftest.sh CERTCHECK_BINARY [FIXTURE_DIR]}
dir=${2:-$(cd "$(dirname "$0")" && pwd)/certs}
status=0
n=0
tab=$(printf '\t')
while IFS="$tab" read -r file want shape; do
  [ -z "$file" ] && continue
  n=$((n + 1))
  out=$("$bin" "$dir/$file")
  rc=$?
  got=$(printf '%s\n' "$out" | sed -n 1p)
  got2=$(printf '%s\n' "$out" | sed -n 2p)
  [ -n "$got2" ] || got2=-
  case "$want" in VERIFIED*) wrc=0;; *) wrc=1;; esac
  if [ "$got" = "$want" ] && [ "$got2" = "$shape" ] && [ "$rc" -eq "$wrc" ]; then
    echo "ok   $file"
  else
    echo "FAIL $file: got [$got] [$got2] exit $rc, expected [$want] [$shape] exit $wrc"
    status=1
  fi
done < "$dir/expected.tsv"
[ "$n" -gt 0 ] || { echo "FAIL no fixtures"; status=1; }
echo "certcheck selftest: $n cases, $([ $status -eq 0 ] && echo 'all as expected' || echo 'FAILURES')"
exit $status
