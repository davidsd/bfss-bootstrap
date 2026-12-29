# Compares one gate run with its reference rows (docs/FILE_FORMATS.md §7.4) and prints report rows:
#   check model level quantity new reference new_wall_s ref_wall_s new_rss_mib ref_rss_mib result note
# where check is the row's kind (exact, bound, verdict, time) and result is PASS, FAIL or MISSING.
#
# Usage: awk -f gate_compare.awk -v model=M -v level=L part=1 REFERENCE.tsv part=2 NEW.tsv
#
# Exit status: 0 all pass; 1 something failed or is missing; anything else means the comparison itself broke, and
# the gate treats that as a failure.
# Rules:
#   - exact and verdict values must be equal as strings ("79.0" is not "79");
#   - bounds must be exact p/q (no decimals, nonzero denominator) and within 1e-6 times |reference|, or exactly 0
#     when the reference is 0;
#   - times use no slack; the measured busy threads (CPU time over wall time) may exceed the reference's thread count
#     by at most 0.5;
#   - every comparison is written so that a malformed or NaN value fails.
BEGIN { FS = OFS = "\t" }
FNR == 1 { next }
part == 1 { rk[$1] = $2; rv[$1] = $3; rw[$1] = $4; rr[$1] = $5; rt[$1] = $6; order[++n] = $1; next }
part == 2 { nk[$1] = $2; nv[$1] = $3; nw[$1] = $4; nr[$1] = $5; nt[$1] = $6; seen[$1] = 1; next }
function isexact(s) { return s ~ /^-?[0-9]+$/ || (s ~ /^-?[0-9]+\/[0-9]+$/ && s !~ /\/0+$/) }
function isnum(s) { return s ~ /^[0-9]+(\.[0-9]+)?([eE][-+]?[0-9]+)?$/ }
# Exact p/q to a double from leading digits, so that long integers cannot overflow. Only called on isexact values.
function num(s,   a, p, q, sg, lp, lq, kp, kq) {
  sg = 1; if (substr(s, 1, 1) == "-") { sg = -1; s = substr(s, 2) }
  if (split(s, a, "/") == 2) { p = a[1]; q = a[2] } else { p = s; q = "1" }
  sub(/^0+/, "", p); if (p == "") return 0
  sub(/^0+/, "", q)
  lp = length(p); lq = length(q); kp = lp < 17 ? lp : 17; kq = lq < 17 ? lq : 17
  return sg * (substr(p, 1, kp) / substr(q, 1, kq)) * 10 ^ ((lp - kp) - (lq - kq))
}
function absv(x) { return x < 0 ? -x : x }
function out(chk, q, res, note) {
  print chk, model, level, q, nv[q], rv[q], nw[q], rw[q], nr[q], rr[q], res, note
  if (res != "PASS") bad = 1
}
END {
  bad = 0
  for (i = 1; i <= n; i++) {
    q = order[i]; k = rk[q]
    if (k == "missing") { out("exact", q, "MISSING", "the reference lacks this quantity"); continue }
    if (!(q in seen)) { out(k, q, "MISSING", "not produced"); continue }
    if (nk[q] != k) { out(k, q, "FAIL", "kind " nk[q] ", expected " k); continue }
    if (k == "exact" || k == "verdict") {
      if ((nv[q] "") == (rv[q] "")) out(k, q, "PASS", ""); else out(k, q, "FAIL", "differs")
    } else if (k == "bound") {
      if (!isexact(nv[q])) { out(k, q, "FAIL", "not an exact p/q"); continue }
      if (!isexact(rv[q])) { out(k, q, "FAIL", "reference is not an exact p/q"); continue }
      r = num(rv[q]); v = num(nv[q])
      if (r == 0) { if (v == 0 && (nv[q] ~ /^-?0+$/)) out(k, q, "PASS", ""); else out(k, q, "FAIL", "reference is exactly 0"); continue }
      d = absv(v - r) / absv(r)
      if (d <= 1e-6) out(k, q, "PASS", ""); else out(k, q, "FAIL", "relative difference " d)
    } else if (k == "time") {
      note = ""
      if (!isnum(nw[q]) || !isnum(rw[q]) || !(nw[q] + 0 <= rw[q] + 0)) note = "slower"
      if (!isnum(nr[q]) || !isnum(rr[q]) || !(nr[q] + 0 <= rr[q] + 0)) note = note (note == "" ? "" : "; ") "more memory"
      if (nt[q] !~ /^[0-9.]+$/ || rt[q] !~ /^[0-9]+$/ || nt[q] + 0 > rt[q] + 0.5) note = note (note == "" ? "" : "; ") "busy threads " nt[q] ", at most " (rt[q] + 0.5)
      out(k, q, note == "" ? "PASS" : "FAIL", note)
    } else {
      out(k, q, "FAIL", "unknown kind " k)
    }
  }
  for (q in seen) if (!(q in rk)) out(nk[q], q, "FAIL", "not in the reference")
  exit bad
}
