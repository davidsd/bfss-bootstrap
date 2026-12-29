# Builds the reference rows of one gate check (docs/FILE_FORMATS.md §6, §7.4) for one step, model and level, from
# the trusted reference tables and the step-to-quantity map tools/gate_quantities.tsv.
#
# Usage: awk -f gate_reference.awk -v step=S -v level=L -v expect_values=0|1 part=1 gate_quantities.tsv \
#            part=2 sectors.tsv part=3 sizes.tsv part=4 stages.tsv part=5 values.tsv
# sizes.tsv has the columns level, state, quantity, value; a quantity of one state is named <quantity>@<state>, and a
# state-independent one (state "-") keeps its plain name.
# Pass /dev/null for a table that does not exist; files are told apart by part=N, so an empty file cannot be mistaken
# for another. Output columns: quantity, kind, value, wall_s, peak_rss_mib, threads.
#   - A mapped quantity that the reference lacks becomes a row of kind "missing", which the comparison reports as
#     MISSING: no check is ever dropped silently.
#   - `values` lines apply only when expect_values=1, i.e. at the levels listed in values_levels of MODELS.tsv.
BEGIN { FS = OFS = "\t"; print "quantity", "kind", "value", "wall_s", "peak_rss_mib", "threads" }
FNR == 1 { next }
part == 1 { if ($1 == step) { nq++; qf[nq] = $2; qc[nq] = $3; qk[nq] = $4; qv[nq] = $5 }; next }
part == 2 { if ($1 == level) { ns++; sec[ns] = $2; ch[ns] = $3; ky[ns] = $4 }; next }
part == 3 { if ($1 == level) { nsz++; szs[nsz] = $2; szq[nsz] = $3; szv[nsz] = $4 }; next }
part == 4 { if ($1 == level) { st[$2] = 1; sw[$2] = $4; sr[$2] = $5; sth[$2] = $6 }; next }
part == 5 { if ($1 == level) { nv++; vq[nv] = $2 "/" $3 "/" $4 "/" $5; vb[nv] = $6; vv[nv] = $8 }; next }
END {
  for (i = 1; i <= nq; i++) {
    f = qf[i]; c = qc[i]; k = qk[i]
    if (f == "fixed") { print c, k, qv[i], "", "", ""; continue }
    if (f == "sectors") {
      if (ns == 0) { print c "@*", "missing", "", "", "", ""; continue }
      for (j = 1; j <= ns; j++) print c "@" sec[j], k, (c == "characters" ? ch[j] : ky[j]), "", "", ""
      continue
    }
    if (f == "sizes") {
      found = 0
      for (j = 1; j <= nsz; j++) if (szq[j] == c) { print (szs[j] == "-" ? c : c "@" szs[j]), k, szv[j], "", "", ""; found = 1 }
      if (!found) print c, "missing", "", "", "", ""
      continue
    }
    if (f == "stages") {
      if (c in st) print "time@" c, "time", "", sw[c], sr[c], sth[c]; else print "time@" c, "missing", "", "", "", ""
      continue
    }
    if (f == "values") {
      if (expect_values != 1) continue
      if (nv == 0) { print (c == "verdict" ? "verdict@*" : "bound@*"), "missing", "", "", "", ""; continue }
      for (j = 1; j <= nv; j++) {
        if (c == "verdict") print "verdict@" vq[j], "verdict", vv[j], "", "", ""
        else if (vv[j] == "bound") print "bound@" vq[j], "bound", vb[j], "", "", ""
      }
      continue
    }
    print c, "missing", "", "", "", ""
  }
}
