#!/bin/sh
# Structure checks of the model files of models/ (docs/MODEL_FORMAT.md). No engine code: the check step (step 1)
# verifies the algebra, Hermiticity and symmetries. This test checks, for every model file named in the file column of
# tools/required_models.tsv:
#   - the file exists, and its one `model` statement gives the file's name;
#   - an integer parameter for the n_parameter column (`N`), when there is one;
#   - `hamiltonian` names a declared operator, and so does every name listed by `supercharges`, `gauge_generators`,
#     `global_generators` and `flavour_generators`;
#   - the names declared by parameter, group, rep, letter, tensor, operator, observable and state statements are
#     distinct, and `i` is never used as an index;
#   - every letter gives weight= and dagger=; a complex letter names a declared conjugate letter that names it back;
#   - braces balance; every code line outside braces starts with a statement keyword or continues the statement above
#     with + or -, and no blank or comment line sits inside a statement;
#   - at least one `closure` and one `state`, and every state has a gauge clause;
#   - the marker `old` (docs/MODEL_FORMAT.md 10.12) appears only right after the head of a symmetry statement;
#   - tools/mutate_model.awk breaks exactly one line, and tools/relabel_model.awk renames every letter and keeps every
#     statement (the gate's hidden checks, docs/FILE_FORMATS.md 7.3).
# Usage: check_structure.sh ROOT
set -u
root=${1:?usage: check_structure.sh ROOT}
root=$(cd "$root" && pwd -P) || exit 2
tmp=$(mktemp -d "${TMPDIR:-/tmp}/mqm_models.XXXXXX") || exit 2
trap 'rm -rf "$tmp"' EXIT
LC_ALL=C
export LC_ALL
status=0
fail() { echo "models_structure: $1"; status=1; }

table=$root/tools/required_models.tsv
[ -f "$table" ] || { echo "models_structure: $table missing"; exit 2; }
files=$(awk -F '\t' 'NR > 1 && $2 != "" { if (!($2 in np) || np[$2] == "-") np[$2] = $4 }
  END { for (f in np) print f "\t" np[f] }' "$table" | sort)
[ -n "$files" ] || { echo "models_structure: no model files listed"; exit 2; }

keywords='model parameter group rep letter bracket tensor operator hamiltonian supercharges gauge_generators global_generators flavour_generators closure symmetry observable state scaling'

# The statement keywords of a file, one per statement, sorted.
count() {
  awk -v kw="$keywords" 'BEGIN { nk = split(kw, k, " "); for (j = 1; j <= nk; j++) iskw[k[j]] = 1 }
    { c = $0; i = index(c, "#"); if (i) c = substr(c, 1, i - 1); w = c; sub(/^[[:space:]]+/, "", w); sub(/[^A-Za-z0-9_].*$/, "", w)
      if (depth == 0 && (w in iskw)) print w
      t = c; depth += gsub(/[{]/, "{", t) - gsub(/[}]/, "}", t) }' "$1" | sort
}

n=0
for entry in $(printf '%s\n' "$files" | tr '\t' ':'); do
  name=${entry%%:*}; npar=${entry#*:}
  f=$root/models/$name.model
  n=$((n + 1))
  if [ ! -f "$f" ]; then fail "models/$name.model missing"; continue; fi

  # One awk pass over the code (comments removed) for the statement-level checks.
  msg=$(awk -v name="$name" -v npar="$npar" -v kw="$keywords" '
    function code(s,   k) { k = index(s, "#"); return k ? substr(s, 1, k - 1) : s }
    function first_word(s) { sub(/^[[:space:]]+/, "", s); sub(/[^A-Za-z0-9_].*$/, "", s); return s }
    function declare(nm, what) {
      if (nm == "") { printf "line %d: %s without a name\n", NR, what; bad = 1; return }
      if (nm in declared) { printf "line %d: %s %s repeats a %s name\n", NR, what, nm, declared[nm]; bad = 1 }
      declared[nm] = what
    }
    BEGIN { nk = split(kw, k, " "); for (j = 1; j <= nk; j++) iskw[k[j]] = 1; depth = 0; prev = "code" }
    {
      raw = $0; c = code(raw)
      blank = (c ~ /^[[:space:]]*$/)
      if (depth == 0 && !blank) {
        w = first_word(c)
        if (w in iskw) {
          kind = w; rest = c; sub(/^[[:space:]]*[A-Za-z_]+[[:space:]]*/, "", rest)
          if (kind == "model") { nmodel++; m = first_word(rest); if (m != name) { printf "line %d: model %s in %s.model\n", NR, m, name; bad = 1 } }
          else if (kind == "parameter") { p = first_word(rest); declare(p, kind); if (rest ~ /:[[:space:]]*integer/) intpar[p] = 1 }
          else if (kind == "group" || kind == "rep" || kind == "tensor" || kind == "observable" || kind == "state") {
            declare(first_word(rest), kind); if (kind == "state") { nstate++; instate = 1; hasgauge = 0 }
          }
          else if (kind == "letter") {
            l = first_word(rest); declare(l, kind); letters[l] = 1
            if (rest !~ /weight=/ || rest !~ /dagger=[+-]1/) { printf "line %d: letter %s without weight= or dagger=\n", NR, l; bad = 1 }
            if (rest ~ /[[:space:]]complex[[:space:]]/) {
              cj = rest; if (sub(/.*conjugate=/, "", cj)) conj[l] = first_word(cj); else { printf "line %d: complex letter %s without conjugate=\n", NR, l; bad = 1 }
            }
          }
          else if (kind == "operator") { o = first_word(rest); declare(o, kind); ops[o] = 1 }
          else if (kind == "hamiltonian" || kind == "supercharges" || kind ~ /_generators$/) {
            gsub(/,/, " ", rest); nr = split(rest, rr, " "); for (j = 1; j <= nr; j++) { roles[++nroles] = rr[j]; rolekind[nroles] = kind }
            if (kind == "hamiltonian") nham++
          }
          else if (kind == "closure") nclosure++
        } else if (c !~ /^[[:space:]]*[-+]/) {
          printf "line %d: neither a statement keyword nor a continuation (+ or -): %s\n", NR, c; bad = 1
        } else if (prev != "code") {
          printf "line %d: continuation after a blank or comment line\n", NR; bad = 1
        }
      }
      # The marker old (docs/MODEL_FORMAT.md 10.12) only on the first line of a symmetry statement, after its head.
      if (c ~ /(^|[^A-Za-z0-9_])old([^A-Za-z0-9_]|$)/) {
        if (depth > 0 || first_word(c) != "symmetry") { printf "line %d: old outside a symmetry statement\n", NR; bad = 1 }
        else if (c !~ /^[[:space:]]*symmetry[[:space:]]+([A-Za-z_][A-Za-z0-9_]*[[:space:]]+)?[A-Za-z_][A-Za-z0-9_]*[[:space:]]+old([[:space:]]|$)/) { printf "line %d: old not right after the symmetry head\n", NR; bad = 1 }
      }
      if (depth > 0 && instate && c ~ /^[[:space:]]*gauge[[:space:]]/) hasgauge = 1
      # i as an index: [i, ... ], (..., i) and the like.
      if (c ~ /[[(,][[:space:]]*i[[:space:]]*[],)]/) { printf "line %d: i used as an index\n", NR; bad = 1 }
      t = c; opens = gsub(/[{]/, "{", t); closes = gsub(/[}]/, "}", t); depth += opens - closes
      if (depth < 0) { printf "line %d: unbalanced }\n", NR; bad = 1; depth = 0 }
      if (depth == 0 && instate && closes > 0) { if (!hasgauge) { printf "line %d: state without a gauge clause\n", NR; bad = 1 }; instate = 0 }
      prev = blank ? "gap" : "code"
    }
    END {
      if (depth != 0) { print "unbalanced braces at the end"; bad = 1 }
      if (nmodel != 1) { printf "%d model statements\n", nmodel; bad = 1 }
      if (nham != 1) { printf "%d hamiltonian statements\n", nham; bad = 1 }
      if (nclosure < 1) { print "no closure relation"; bad = 1 }
      if (nstate < 1) { print "no state"; bad = 1 }
      if (npar != "" && npar != "-" && !(npar in intpar)) { printf "no integer parameter %s\n", npar; bad = 1 }
      for (j = 1; j <= nroles; j++) if (!(roles[j] in ops)) { printf "%s names %s, which is not an operator\n", rolekind[j], roles[j]; bad = 1 }
      for (l in conj) if (!(conj[l] in letters) || conj[conj[l]] != l) { printf "conjugate pair %s, %s is not mutual\n", l, conj[l]; bad = 1 }
      exit bad
    }' "$f")
  [ -z "$msg" ] || printf '%s\n' "$msg" | while IFS= read -r line; do echo "models_structure: $name: $line"; done
  [ -z "$msg" ] || status=1

  # The gate's broken copy: exactly one line changes.
  if awk -f "$root/tools/mutate_model.awk" "$f" > "$tmp/$name.mutated" 2> "$tmp/$name.mutate.log"; then
    changed=$(diff "$f" "$tmp/$name.mutated" | grep -c '^<')
    [ "$changed" -eq 1 ] || fail "$name: mutate_model changed $changed lines ($(cat "$tmp/$name.mutate.log"))"
  else
    fail "$name: mutate_model failed: $(cat "$tmp/$name.mutate.log")"
  fi

  # The gate's relabelled copy: every letter renamed, every statement kept.
  for seed in 17 4242; do
    if awk -f "$root/tools/relabel_model.awk" -v seed="$seed" -v mapfile="$tmp/$name.map" "$f" > "$tmp/$name.relabelled"; then
      [ "$(count "$f")" = "$(count "$tmp/$name.relabelled")" ] || fail "$name: relabelling (seed $seed) changed the statements"
      nl=$(awk '{ c = $0; i = index(c, "#"); if (i) c = substr(c, 1, i - 1) } c ~ /^[[:space:]]*letter[[:space:]]/' "$f" | grep -c .)
      nm=$(grep -c . "$tmp/$name.map")
      [ "$nl" -eq "$nm" ] || fail "$name: relabelling (seed $seed) renamed $nm of $nl letters"
      left=$(cut -f 1 "$tmp/$name.map" | while IFS= read -r old; do
               awk -v w="$old" '{ c = $0; i = index(c, "#"); if (i) c = substr(c, 1, i - 1)
                 while (match(c, /[A-Za-z_][A-Za-z0-9_]*/)) { if (substr(c, RSTART, RLENGTH) == w) { print w; exit } ; c = substr(c, RSTART + RLENGTH) } }' \
                 "$tmp/$name.relabelled"
             done)
      [ -z "$left" ] || fail "$name: relabelling (seed $seed) left letter names: $(printf '%s ' $left)"
    else
      fail "$name: relabel_model failed (seed $seed)"
    fi
  done
done
[ $status -eq 0 ] && echo "models_structure: ok ($n model files)"
exit $status
