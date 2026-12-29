# Breaks a model file for the gate's step-1 negative controls (docs/FILE_FORMATS.md §7.3).
#
# Finds the first operator named in a `closure` relation, and doubles the coefficient of the first term of its
# definition: an explicit p/q becomes 2p/q in lowest terms, and an implicit coefficient gets a factor 2. The broken
# relation must then fail the engine's closure check. What changed is reported on standard error.
#
# Usage: awk -f mutate_model.awk MODEL > MUTATED
function code_of(s,   i) { i = index(s, "#"); return i ? substr(s, 1, i - 1) : s }
function gcd(a, b,   t) { if (a < 0) a = -a; if (b < 0) b = -b; while (b) { t = a % b; a = b; b = t }; return a }
function double_first_term(s,   pre, rest, num, p, q, g, a) {
  # s is the text of the first term: optional sign, optional number, factors.
  match(s, /^[[:space:]]*[-+]?[[:space:]]*/); pre = substr(s, 1, RLENGTH); rest = substr(s, RLENGTH + 1)
  if (match(rest, /^[0-9]+(\/[0-9]+)?/)) {
    num = substr(rest, 1, RLENGTH); rest = substr(rest, RLENGTH + 1)
    if (split(num, a, "/") == 2) { p = a[1] * 2; q = a[2] } else { p = num * 2; q = 1 }
    g = gcd(p, q); p = p / g; q = q / g
    return pre (q == 1 ? p : p "/" q) rest
  }
  return pre "2 " rest
}
{ line[++n] = $0
  c = code_of($0)
  if (target == "" && c ~ /^[[:space:]]*closure[[:space:]]/) {
    t = c; sub(/^[[:space:]]*closure[[:space:]]*[\{\[][[:space:]]*/, "", t); sub(/[^A-Za-z0-9_].*$/, "", t)
    target = t
  }
}
END {
  if (target == "") { print "mutate_model: no closure relation found" > "/dev/stderr"; exit 2 }
  done = 0
  for (i = 1; i <= n && !done; i++) {
    c = code_of(line[i])
    if (c !~ ("^[[:space:]]*operator[[:space:]]+" target "([^A-Za-z0-9_]|$)")) continue
    eq = index(c, "=")
    if (eq == 0) continue
    after = substr(line[i], eq + 1)
    if (after ~ /[^[:space:]]/) { line[i] = substr(line[i], 1, eq) double_first_term(after); done = i; break }
    for (j = i + 1; j <= n; j++) {
      if (code_of(line[j]) ~ /[^[:space:]]/) { line[j] = double_first_term(line[j]); done = j; break }
    }
  }
  if (!done) { print "mutate_model: operator " target " has no definition" > "/dev/stderr"; exit 2 }
  printf "mutate_model: doubled the first term of operator %s (line %d)\n", target, done > "/dev/stderr"
  for (i = 1; i <= n; i++) print line[i]
}
