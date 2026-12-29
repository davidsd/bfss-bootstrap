#!/bin/sh
# Self-test of the trusted measuring tool (tools/measure; docs/DESIGN.md §11.7, G3). Its wall time must be exact below
# its 20 ms sampling period: the kernel wakes it when the program exits. Before this test existed, the tool polled for
# the exit every 20 ms, so it read about 21 ms even for /usr/bin/true and could never confirm a step faster than that.
#
# Usage: measure_selftest.sh REPO_ROOT
set -u
root=${1:?usage: measure_selftest.sh REPO_ROOT}
tmp=$(mktemp -d "${TMPDIR:-/tmp}/mqm_measure_selftest.XXXXXX") || exit 1
trap 'rm -rf "$tmp"' EXIT
if ! /usr/bin/cc -std=c11 -O2 "$root/tools/measure/measure.c" -o "$tmp/measure" > "$tmp/build.log" 2>&1; then
  echo "measure_selftest: FAIL: the tool does not build"; cat "$tmp/build.log"; exit 1
fi
fail=0
field() { awk -F '\t' -v k="$2" '$1 == k { print $2 }' "$1"; }

# A program that does nothing: the fastest of five runs must be under 10 ms (it is about 1.5 ms on an idle machine).
best=1
for i in 1 2 3 4 5; do
  "$tmp/measure" "$tmp/true.tsv" 1048576 /usr/bin/true || fail=1
  best=$(awk -v a="$best" -v b="$(field "$tmp/true.tsv" wall_s)" 'BEGIN { print (b < a ? b : a) }')
done
if awk -v w="$best" 'BEGIN { exit !(w < 0.010) }'; then echo "measure_selftest: /usr/bin/true $best s: ok"
else echo "measure_selftest: FAIL: /usr/bin/true took $best s at best, expected under 0.010"; fail=1; fi

# A 50 ms sleep: the fastest of three runs must lie in [0.045, 0.065).
best=1
for i in 1 2 3; do
  "$tmp/measure" "$tmp/sleep.tsv" 1048576 /bin/sleep 0.05 || fail=1
  best=$(awk -v a="$best" -v b="$(field "$tmp/sleep.tsv" wall_s)" 'BEGIN { print (b < a ? b : a) }')
done
if awk -v w="$best" 'BEGIN { exit !(w >= 0.045 && w < 0.065) }'; then echo "measure_selftest: sleep 0.05 $best s: ok"
else echo "measure_selftest: FAIL: sleep 0.05 took $best s at best, expected in [0.045, 0.065)"; fail=1; fi

# The exit status still comes through.
"$tmp/measure" "$tmp/exit.tsv" 1048576 /bin/sh -c 'exit 3' || fail=1
if [ "$(field "$tmp/exit.tsv" status)" = "exit:3" ]; then echo "measure_selftest: exit status: ok"
else echo "measure_selftest: FAIL: status $(field "$tmp/exit.tsv" status), expected exit:3"; fail=1; fi

[ "$fail" -eq 0 ] && echo "measure_selftest: ok"
exit "$fail"
