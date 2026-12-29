# Relabels a model file for the gate's hidden checks (docs/FILE_FORMATS.md §7.3; docs/DESIGN.md §11.7, G6).
#
# - Every letter gets a new name L<ddd>q. The numbers are random (seeded by the gate, fresh for every gate run) and
#   assigned so that the sorted order of the new names is the reverse of the sorted order of the old names (byte
#   order). A program that keys anything to letter names, or to their order, gives different results.
# - Every statement except `model` moves to a random position. A statement is a line starting with a statement
#   keyword of docs/MODEL_FORMAT.md §3, with its continuation lines and everything inside its braces; comments and
#   blank lines travel with the statement after them. Model files resolve names after reading the whole file
#   (docs/MODEL_FORMAT.md §2), so the model itself is unchanged.
# - Identifiers are rewritten as whole tokens; comments are kept as they are.
# The renaming map (old, tab, new) goes to `mapfile`.
#
# Usage: LC_ALL=C awk -f relabel_model.awk -v seed=N -v mapfile=PATH MODEL > RELABELLED
function rnd() { state = (state * 1103515245 + 12345) % 2147483648; return state }
function code_of(s,   i) { i = index(s, "#"); return i ? substr(s, 1, i - 1) : s }
function comment_of(s,   i) { i = index(s, "#"); return i ? substr(s, i) : "" }
function rewrite(s,   out, tok) {
  out = ""
  while (match(s, /[A-Za-z_][A-Za-z0-9_]*/)) {
    tok = substr(s, RSTART, RLENGTH)
    out = out substr(s, 1, RSTART - 1) ((tok in newname) ? newname[tok] : tok)
    s = substr(s, RSTART + RLENGTH)
  }
  return out s
}
BEGIN {
  nk = split("model parameter group rep letter bracket tensor operator hamiltonian supercharges gauge_generators " \
             "global_generators flavour_generators closure symmetry observable state scaling", ka, " ")
  for (i = 1; i <= nk; i++) iskw[ka[i]] = 1
  ns = 0; depth = 0; pending = 0; nl = 0
}
{
  c = code_of($0)
  first = c; sub(/^[[:space:]]+/, "", first); sub(/[^A-Za-z0-9_].*$/, "", first)
  if (depth == 0 && (first in iskw)) {
    ns++; kind[ns] = first; nlines[ns] = 0
    for (i = 1; i <= pending; i++) body[ns, ++nlines[ns]] = pend[i]
    pending = 0
    body[ns, ++nlines[ns]] = $0
    if (first == "letter") { t = c; sub(/^[[:space:]]*letter[[:space:]]+/, "", t); sub(/[^A-Za-z0-9_].*$/, "", t); letters[++nl] = t }
  } else if (depth == 0 && c ~ /^[[:space:]]*$/) {
    pend[++pending] = $0
  } else if (ns == 0) {
    pend[++pending] = $0
  } else {
    body[ns, ++nlines[ns]] = $0
  }
  t = c; opens = gsub(/\{/, "{", t); closes = gsub(/\}/, "}", t); depth += opens - closes
  if (depth < 0) depth = 0
}
END {
  state = (seed + 0) % 2147483648; if (state < 0) state = -state
  # New names: distinct random numbers 100..999, sorted ascending, given to the old names in descending order.
  for (i = 1; i <= nl; i++) sorted_old[i] = letters[i]
  for (i = 2; i <= nl; i++) { x = sorted_old[i]; j = i - 1; while (j > 0 && sorted_old[j] > x) { sorted_old[j + 1] = sorted_old[j]; j-- }; sorted_old[j + 1] = x }
  k = 0
  while (k < nl) { v = rnd() % 900 + 100; if (!(v in used)) { used[v] = 1; num[++k] = v } }
  for (i = 2; i <= nl; i++) { x = num[i]; j = i - 1; while (j > 0 && num[j] > x) { num[j + 1] = num[j]; j-- }; num[j + 1] = x }
  for (i = 1; i <= nl; i++) {
    newname[sorted_old[i]] = "L" num[nl + 1 - i] "q"
    if (mapfile != "") printf "%s\t%s\n", sorted_old[i], newname[sorted_old[i]] > mapfile
  }
  # The model statement first; every other statement in a random order.
  m = 0
  for (i = 1; i <= ns; i++) if (kind[i] == "model") { order[++m] = i; break }
  for (i = 1; i <= ns; i++) if (kind[i] != "model") rest[++r] = i
  for (i = r; i > 1; i--) { j = rnd() % i + 1; t = rest[i]; rest[i] = rest[j]; rest[j] = t }
  for (i = 1; i <= r; i++) order[++m] = rest[i]
  for (o = 1; o <= m; o++) {
    s = order[o]
    for (i = 1; i <= nlines[s]; i++) print rewrite(code_of(body[s, i])) comment_of(body[s, i])
  }
  for (i = 1; i <= pending; i++) print rewrite(code_of(pend[i])) comment_of(pend[i])
}
