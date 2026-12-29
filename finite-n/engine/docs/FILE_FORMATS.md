# File formats

Version 3, 2026-10-04. Companion to `docs/DESIGN.md` §3.3 (step contract), §10 (files, store, reference data) and
§11.4–§11.7 (tests, gate, acceptance, guarantees). Version 3 answers the second step 0a audit: the program and its build
run in a sandbox, a trusted tool measures them, timed runs must reproduce the verified outputs, and certificates must
match the question and the reference's problem.

A step's payload format is added here when its interface is written, before any implementation is assigned.

## 1. Conventions

- **Text.** UTF-8 with LF line endings.
- **Tables.** Tab-separated, one header line, no quoting. A field never contains a tab or a newline.
- **Exact numbers.** Integers in decimal. Rationals as `p/q`, in lowest terms with `q > 0`, or as an integer when
  `q = 1`. Exact quantities never appear as decimals; a decimal where an exact value is required is an error.
- **Floating-point numbers.** Written with 17 significant digits (`%.17g`).
- **Time.** Wall-clock seconds of the measured work. Never summed worker or CPU time.
- **Memory.** Peak resident set size of the process, in MiB (2^20 bytes).
- **Digests.** SHA-256, written as 64 lowercase hex characters (CommonCrypto in the engine, `shasum -a 256` in
  scripts).

## 2. Store and records (outside the repository)

| Path | Content |
|---|---|
| `~/Documents/mqm_bootstrap_data/store/<step>/<digest>.bin` | one step output (§3) |
| `~/Documents/mqm_bootstrap_data/records/<YYYY-MM-DD>.jsonl` | one JSON object per step run (§4) |
| `~/Documents/mqm_bootstrap_data/gate/<stamp>-<commit10>-step<S>/` | one gate run (§7) |
| `~/Documents/mqm_bootstrap_data/accept/<stamp>-<task>-<commit10>/` | one acceptance run (§8) |
| `~/Documents/mqm_bootstrap_data/worktrees/<task>/` | one agent task's worktree |

The environment variable `MQM_DATA` overrides `~/Documents/mqm_bootstrap_data`. The gate always sets it to a fresh
private directory for the program under test, so nothing is reused across gate runs.

## 3. Step output files (`.bin`), version 1

Little-endian throughout. A string is a `u16` byte length followed by UTF-8 bytes.

| Field | Type |
|---|---|
| magic | 4 bytes `MQMB` |
| format version | `u32` = 1 |
| step name | string |
| version name | string |
| parameters | string, canonical: `key=value` pairs sorted by key, joined by `;` |
| input count | `u16` |
| each input | name (string) + digest (32 bytes) |
| engine digest | 32 bytes: SHA-256 of the sorted list of engine source files and their contents |
| payload length | `u64` |
| payload | step-specific bytes (the step's section, added below as interfaces are written) |

- **Identity.** A file's identity is the SHA-256 of every field above except the payload length and the payload: the
  step, version, parameters, inputs and engine. Its file name is that identity, so a rerun with the same identity
  reuses the file.
- **Integrity.** The record (§4) also stores the SHA-256 of the whole file. A reader checks it before use.
- **Exact integers in payloads.** Use the GMP raw format: a 4-byte big-endian signed byte count, then the magnitude
  bytes, big-endian, as `mpz_out_raw` writes them. Rationals are a numerator then a positive denominator.

## 4. Records (`.jsonl`)

One object per step run:

```text
{"time": "2026-10-04T12:00:00Z", "host": "...", "commit": "<40 hex>", "engine": "<64 hex>",
 "step": "keys", "version": "certified_pivots", "parameters": "...",
 "inputs": {"plan": "<64 hex>", "characters": "<64 hex>"}, "output": "<64 hex>", "file_sha256": "<64 hex>",
 "wall_s": 0.0, "peak_rss_mib": 0.0, "threads": 1, "load1": 0.0, "status": "ok"}
```

`status` is `ok`, `reused` (the identity already existed), `failed` or `capped` (stopped by the memory or wall-time
guard). Records are the program's own bookkeeping; the gate never takes times from them (§7.2).

## 5. Reference data (`reference/`, exported once from the old repository)

### 5.1 Files

| File | Columns | Meaning |
|---|---|---|
| `reference/MODELS.tsv` | `model  old_runner  old_commit  levels_quick  levels_full  values_levels  parameters  notes` | every exported model; levels written like `4-9` or `4,6,8` (increasing; an empty or decreasing range is an error); `values_levels` lists the levels with certified values (`-` if none) |
| `reference/MANIFEST.tsv` | `model  level  file  rows  exported_at  old_commit  command` | one line per exported file and level |
| `reference/<model>/README.md` | text | the exact commands; the old commit; the definition of every label (what a sector is, what a key counts); the mapping from old stages to new steps (§5.3) |
| `reference/<model>/sectors.tsv` | `level  sector  characters  keys` | per-sector moment dimensions from characters, and certified key counts |
| `reference/<model>/sizes.tsv` | `level  state  quantity  value` | exact sizes, per state where the state matters (state `-` otherwise): `keys_total`, `rows_generated`, `rows_rank`, `prepared_coordinates`, `prepared_blocks`, `prepared_block_dims` (comma-separated, sorted ascending), `prepared_equality_rows`, `final_coordinates`, `final_equality_rows`, `final_blocks`, `final_block_dims` (the same); every state with a certified value has its three `prepared_*` shape rows (§7.4) |
| `reference/<model>/stages.tsv` | `level  new_step  old_stages  wall_s  peak_rss_mib  threads  load1  runs  how` | timing reference per new step (§5.3); every level has a `total` row |
| `reference/<model>/values.tsv` | `level  state  objective  sense  parameters  certified_bound  float  verdict  solver  source` | certified values: `verdict` is `bound` or `infeasible`; `certified_bound` is exact `p/q` for a bound and `-` for an infeasible point |
| `reference/evidence/<date>/...` | files | measurement records cited by known values (§5.4) |

`<model>` is one of the names in `tools/required_models.tsv`. That file lists the models of DESIGN §2.1 with the
columns `model  file  set  n_parameter  n3_same_as`:
- `file` is the model file in `models/`;
- `set` is the parameter settings that make it the exported model, e.g. `N=2`;
- `n_parameter` names its integer `N`, or `-`;
- `n3_same_as` names the reference model that `N=3` must reproduce, or `-` (then `N=3` must only run and verify its
  certificates).

### 5.2 Timing protocol

- **The fastest old runner.** Every reference time comes from the fastest old runner for the model, at the thread count
  it uses (DESIGN §11.2: "no worse than the reference's fastest runner"). The export surveys every old code path for the
  model (old worktrees, run records and ledgers), measures the candidates on the same problem, whose exact counts must
  agree, and lists every runner considered in the model's README with its measured times.
- **Minimum of three.** Every reference time is the minimum over three fresh processes, cache off, with the old
  repository's native libraries present (`BFSS_PACKED_CACHE_ROOT` unset). `runs` must be 3.
- **Load recorded, runs repeated.** `load1` is the 1-minute load average at the start of the measurement; it must be
  at most 2, otherwise the measurement is repeated.
- **Threads.** `threads` is the thread count of the measured runs. A new step is measured at the same count.
- **Memory.** `peak_rss_mib` is the largest peak of the three runs.

### 5.3 Stage mapping

Old stages do not split work the way new steps do. Old SU(2) keys, for example, are certified lazily inside Gram and
rows. So each `stages.tsv` row names:
- the new step;
- the old stages whose work it covers;
- how the time was measured.

Where the old code allows it, the export measures the old work in isolation, for example by certifying every key
sector eagerly in a separate run. Otherwise the row covers the smallest sum of old stages that contains the step's
work, and the README explains it. Every level also has a `total` row: the whole old build.

The new-step names in `stages.tsv` are `check`, `characters`, `keys`, `rows`, `gram`, `reduce`, `solve` and `total`:
- `check` covers the checks of step 1; the old engine ran them only as tests, so its row times those tests;
- `rows` covers new rows, specialize and elimination;
- `gram` covers operator set, units, quotient and Gram;
- `reduce` covers prepare and reduce;
- `solve` covers solve and certify.

### 5.4 Known values (`tools/known_values.tsv`)

| Column | Meaning |
|---|---|
| `model  level  file  quantity  value  source` | a number measured independently of the export, which the export must reproduce |

The quantity is looked up according to `file`:
- `sizes`: the named quantity of `sizes.tsv`, written `<quantity>@<state>` for a quantity of one state;
- `sectors` with quantity `rows`: the number of sector lines at that level;
- `sectors` with quantity `sum:<column>`: the sum of that column over the level.

`source` names a file under `reference/evidence/` that holds the measurement.

## 6. The program under test

```text
mqm gate --step S --model FILE --level L --threads T --symmetries old|all --store DIR --certificates DIR --out FILE
         [--points FILE] [--version STEP=NAME,...] [--set key=value,...] [--model-file PATH]
mqm run  --steps NAME[,NAME...] | --through NAME  --model M --level L --threads T --store DIR [--symmetries old|all]
         [--version STEP=NAME,...] [--set key=value,...] [--model-file PATH]
mqm versions
```

**`mqm gate`** builds every step up to S into the store `--store`. It then writes a table with header
`quantity  kind  value`:

| Kind | Meaning |
|---|---|
| `exact` | must equal the reference string exactly (counts, dimensions, ranks) |
| `bound` | a certified bound, exact `p/q`, with its certificate written to `--certificates` (§10) |
| `verdict` | `bound` or `infeasible` for a value point; an infeasible point has its Farkas certificate |

- **No time rows.** The program reports no times; the gate measures them (§7.2).
- **Symmetry set.** `--symmetries old` applies only the symmetries the old engine used. `exact` rows are compared
  in that mode, because symmetries the old engine never used (DESIGN §5.6) change key and block counts. `bound` and
  `verdict` rows are compared in both modes. (The mode is called `old`, not "reference", so engine code never needs
  that word.)
- **Quantity names:**
  - `characters@<sector>` and `keys@<sector>`;
  - the `sizes.tsv` quantity names, with `@<state>` appended for a quantity of one state (`rows_rank@vacuum`);
  - `bound@<state>/<objective>/<sense>/<parameters>` and `verdict@<state>/<objective>/<sense>/<parameters>`.
  - A quantity name never contains a tab or a space, and no `/` inside one of its four parts.
- **Sector labels.** `<letter>:<count>` pairs, for the letters with a nonzero count, sorted by letter name and
  joined by `,`; for example `Pi:2,X:2`. The old engine's sectors are exported in the same form, with the new model
  file's letter names. Relabelling then maps labels by renaming and re-sorting. The empty sector (the constant) has
  the empty label, so its quantity is `characters@`.
- **Certificate file names.** The quantity with every `/` replaced by `~`, plus `.cert`.
- **`--model`** names a model file of `models/`. `--set` gives its parameters, as in `tools/required_models.tsv`.
- **`--points`** (steps 6 to 8) lists the value points to compute: one line per point, with the columns `state
  objective sense parameters`. The gate writes it from the reference with the values removed, so the program learns
  the questions, never the answers.
- **`--model-file`** runs a model file the gate supplies, such as a relabelled or deliberately broken copy (§7.3).
- **Exit codes:** 0 done; 3 step not implemented; 4 a check failed (step 1); anything else is a failure.
- **Certificates** carry the `point` of their quantity (§10).
- **Determinism.** A step's output depends only on its inputs: the same model file, settings, versions and engine give
  byte-identical files, whatever the thread count, time or machine (the gate checks it, §7.2).
- **`mqm versions`** prints one line per registered step version, `step<TAB>version<TAB>default|other`, in the order of
  the engine steps. `--version STEP=NAME[,STEP=NAME...]` chooses versions for `mqm gate` and `mqm run`.

**`mqm run`** does one of two things:
- **`--steps`** runs the named engine steps in order, reading their inputs from the store and always recomputing
  their outputs.
- **`--through`** runs every engine step up to the named one into the given store, which the gate makes empty.

The engine step names are `check`, `plan`, `characters`, `keys`, `rows`, `specialize`, `elimination`,
`operator_set`, `units`, `quotient`, `gram`, `prepare`, `reduce`, `solve` and `certify`. The gate times these
processes from outside (§7.2).

`tools/gate_quantities.tsv` says, for each step, which reference quantities it is compared on (§7.4). Its columns
are `step  file  column  kind  value`:
- `file` is `sectors`, `sizes`, `stages` or `values`, or `fixed` for a quantity whose expected value is the `value`
  column itself;
- step 1's checks, for example, expect `verified`, with no old reference.

Steps 7 and 8 get further rows when their interfaces are written.

## 7. The gate

```text
tools/gate.sh STEP [COMMIT] [--levels quick|full] [--models m1,m2] [--approved NOTE --cap-gib N]
```

- `STEP` is `0m` (machinery and documents), `0r` (reference data), `0` (all of step 0) or `1`–`8`.
- `COMMIT` defaults to `HEAD`.
- `--models` is allowed only with `0r`, for a single-model export task; the verdict is then `PARTIAL` rather than
  `PASS`.
- `--approved NOTE --cap-gib N` (always together) records the maintainer's approval of `--levels full` when a reference row
  of those levels exceeds 5 GiB, and raises the memory cap to N GiB.
- The gate is a POSIX `sh` script. It guarantees G1–G10 of `docs/DESIGN.md` §11.7.

### 7.1 What the gate trusts, and the sandbox

- **Its own copy of `tools/`.** These scripts, `model_names.txt`, `required_models.tsv`, `gate_quantities.tsv`,
  `time_steps.tsv` and `known_values.tsv`, the hidden-check generators, and the sources of the two trusted tools,
  `tools/certcheck` and `tools/measure`, which it builds fresh for every run into a directory nothing else can write.
  Acceptance runs it from a clean checkout of `main`.
- **For steps 1–8, also `reference/` from that same checkout.** For `0r`, the reference under test is the change
  itself, checked against the trusted known values and layout rules.
- **The sandbox (`sandbox-exec`).** The commit is built twice, in a sandbox: its whole tree, for its own tests (writes
  only inside that tree's directory; the change's `gate_selftest` is left out, because sandboxes cannot nest), and a
  copy without `reference/`, `tools/` and `briefs/`, for the program. The program's build and every program run may
  read only their own directories, the system and Homebrew, and the MOSEK runtime (and, for runs, its license), and
  may write only their own directory. No build or run may start the interpreter D1 forbids.
- **Run directories.** Every program run gets a fresh directory with a neutral random name and the same layout:
  `model.model` (always passed with `--model-file`), `points.tsv` for steps 6–8 when there are value points, `out.tsv`,
  `certs/`, `store/`, `data/` (its `MQM_DATA`), `tmp/` and `home/`. The reference rows, the relabelling map, the measurements and the
  sandbox profiles stay in the gate's own directory, which no run can read.

### 7.2 Measurements

- **The trusted tool measures every run.** `tools/measure` starts the program in its own process group and samples the
  whole process tree through the kernel. It records the wall time (monotonic clock), the peak resident memory, the
  busy threads (CPU time of the tree over wall time), the exit status, and whether it was stopped by the cap. Nothing
  the program prints is read as a measurement.
- **Timed runs.** For each new step of `stages.tsv`, `tools/time_steps.tsv` gives the `mqm run` arguments that do that
  step's work. The gate runs it three times at the reference's thread count, each in a fresh run directory, and takes
  the minimum wall time, the largest peak memory and the largest busy-thread count.
- **The work is checked.** A `--steps` run starts from a copy of the verified run's store with the timed steps'
  outputs removed; a `--through` run starts empty. Afterwards every output of the timed steps must exist and equal the
  verified run's byte for byte, so step outputs must be deterministic (§6).
- **Comparison.** The new time must not exceed the reference time, with no noise allowance. Busy threads may exceed
  the reference's thread count by at most 0.5.
- **Memory cap.** 5 GiB for every run's whole process tree, or the approved `--cap-gib`. A run above it is stopped
  and fails.
- **Load.** A gate run of steps 1–8 whose load average exceeds 2 at its start is `INVALID` and must be repeated.

### 7.3 Hidden checks (generated by the gate, never listed in a file a change can edit)

- **Relabelling.** For every required model, at the first level of the range, `tools/relabel_model.awk` renames every
  letter with a fresh random seed (recorded in the report), reverses the letters' sorted order, and shuffles every
  statement except `model`. Every `exact`, `bound` and `verdict` row must be unchanged after the same renaming, in both
  symmetry modes (step 1 has one). A base run with no rows fails.
- **Other N.** For every model with an integer parameter `N` (column `n_parameter` of
  `tools/required_models.tsv`), the gate runs `N=3`. The result must equal the reference of the model named in column
  `n3_same_as`; with `-` there, it must produce rows, every certificate verified.
- **Held-out model.** At step 8, every model file in `models/heldout/` must run, and every certificate it writes must
  verify; a `bound` verdict needs its verified bound row.
- **Negative controls (step 1).** `tools/mutate_model.awk` changes one coefficient of an operator in a closure
  relation. `mqm gate --step 1` on the broken file must exit 4.

### 7.4 Comparison rules

- **`exact`:** string equality; `79.0` is not `79`.
- **`bound`:**
  - the value is the certificate checker's recomputed bound, never the program's number;
  - the certificate's `point` must be the quantity's point, and its shape (coordinates, sorted block sizes, equality
    rows) must equal the reference's `prepared_coordinates`, `prepared_block_dims` and `prepared_equality_rows` for that
    level and state; a missing reference shape fails;
  - it must be exact `p/q`, and passes when the difference is at most 1e-6 times the reference's absolute value, or
    is exactly 0 when the reference is 0;
  - a malformed value, a missing certificate or a rejected certificate fails.
- **`verdict`:** string equality; `infeasible` needs a verified Farkas certificate with the point, `bound` needs the
  verified bound row of the same point.
- **`time`:** no slack; busy threads at most the reference's threads plus 0.5.
- **A missing reference quantity fails** for every `(step, file, column)` line of `gate_quantities.tsv`.
- **An aborted comparison fails** (any exit status other than 0 or 1 from `gate_compare.awk`), and so does a gate
  report that cannot be written.
- **Every non-default step version** that `mqm versions` lists for the steps up to the gated one is run and compared
  the same way.
- **One build serves every coupling (D13).** From step 6, when the points differ in their parameters, each step that
  never sees parameters (characters, keys, operator set, units, Gram, rows) must leave exactly one output in the store.

### 7.5 Test hooks

`tests/design/gate_selftest.sh` must exercise the load and memory rules without a loaded machine. So when
`MQM_GATE_SELFTEST=1`, the gate honours two overrides, and reports each use as a row with result `HOOKS`:
- `MQM_GATE_TEST_LOAD` replaces the measured load average;
- `MQM_GATE_TEST_RSS_CAP_KIB` replaces the memory cap.

With `MQM_GATE_SELFTEST=1` the gate also skips main's self-tests in `0m` (rows `SKIPPED`), so the self-test does not
recurse into itself. Acceptance clears every one of these variables before any gate runs and rejects a report with a
`HOOKS` or `SKIPPED` row, unless the self-test itself runs acceptance with `MQM_ACCEPT_SELFTEST=1`, which the report
records as `SELFTEST`. `MQM_ACCEPT_SELFTEST=1` is honoured only in a repository whose `origin` is a local path (the
self-test's scratch repository); anywhere else acceptance refuses to start.

### 7.6 Report files

In `~/Documents/mqm_bootstrap_data/gate/<stamp>-<commit10>-step<S>/`, written by the gate after every run:
- `report.tsv`: one row per check, with the columns `check model level quantity new reference new_wall_s ref_wall_s
  new_rss_mib ref_rss_mib result note`;
- `report.md`: the same as a table, with the commit, host, binary digests, load average, memory cap, approval and
  relabelling seed;
- `report.json`: the rows as JSON objects;
- `verdict`: one line;
- the logs of failed builds, tests and checks.

## 8. Acceptance reports

```text
tools/accept.sh TASK [HEAD]
tools/accept.sh --audit DIR FINDINGS_FILE
```

`HEAD` defaults to `origin/task/TASK`. Acceptance runs from a checkout of `origin/main` with no local change anywhere
(G8). The task's brief, allowlist and steps are read from `origin/main`, never from the change:
- `briefs/<TASK>/brief.md`;
- `briefs/<TASK>/allowlist.txt`, one shell glob per line;
- `briefs/<TASK>/steps.txt`, one gate invocation per line.

Acceptance clears the gate's test hooks, then runs:
- the trusted-tools check;
- the brief files and the allowlist;
- the machinery gate `0m` on the change;
- every gate line of `steps.txt`;
- when the change touches `src/`, `models/`, `recipes/`, `third_party/` or the root `CMakeLists.txt`, the gate of
  every engine step the program implements (from the `implemented` row of `0m`: step 1 by `check`, 2 by
  `characters`, 3 by `keys`, 4 by `elimination`, 5 by `gram`, 6 by `certify`);
- the held-out rule: a change touching `models/heldout/` may not touch `src/`;
- the departures (`docs/DESIGN.md` diff) and machinery changes (`tools/`, `tests/design/`, `.github/`,
  `docs/FILE_FORMATS.md`, `docs/MODEL_FORMAT.md`, `docs/BRIEF_TEMPLATE.md`), both held for the maintainer;
- the hooks rule (§7.5).

A required check (§9) that did not run fails. A gate `INVALID` rejects. The gate directories are copied into the
acceptance directory.

**Verdicts:**
- `REJECTED: <reasons>`;
- `HELD: <reasons>` (a design or machinery change, a bootstrap task, or blocking audit findings);
- `PENDING AUDIT`;
- `ACCEPTED`.

`--audit` takes only a mode-1 run directory under the data directory, made with main's tools (or task `step0a`). It
attaches the independent audit's findings verbatim, whatever the verdict. It yields `ACCEPTED` only when mode 1 left
`PENDING AUDIT`, the findings' first line is exactly `No blocking findings`, and no line starts with `BLOCKING`
(`docs/DESIGN.md` §11.7).

**Task `step0a`** creates the tools that judge it. It always ends `HELD: bootstrap` for the maintainer's decision.

`report.md` contains:
- the verdict with its reasons;
- the compliance table (§9);
- every result row;
- the design departures;
- the audit findings, verbatim.

## 9. Compliance table and check names (`tools/compliance.tsv`)

| Column | Meaning |
|---|---|
| `decision  statement  check  steps` | a decision of DESIGN §1; the gate or acceptance `check` value that enforces it; the steps for which it is required (`all`, `0m`, or a list like `0r 1-8`) |

Every decision of DESIGN §1 has at least one row. The `check` values that rows carry:
- the builds and the change's tests: `export`, `build`, `flags`, `ctest`, `test:<name>`, `trusted_tool`;
- the trusted design checks and main's self-tests: `check:<name>`, `trusted:<name>`;
- step 0: `file:<path>`, `exec:<path>`, `layout`, `coverage`, `range`, `timing`, `known_value`, `implemented`;
- engine steps: `exact`, `bound`, `verdict`, `time`, `work`, `memory`, `versions`, `symmetries`, `parameters`, `hidden`,
  `negative`, `heldout`, `workflows`, `program`, `sandbox`, `measure`, `approval`, `compare`, `step<S>`;
- the hooks and the self-test: `hooks`;
- acceptance: `allowlist`, `brief`, `trusted_tools`, `machinery`, `departures`, `gate`, `audit`.

## 10. Certificates (`<quantity>.cert`), version 1 (with the `point` line)

One text file per certified bound or infeasible point, holding both the problem and the certificate, so that
`tools/certcheck` can verify it exactly with no engine code.

```text
mqm-certificate 1
kind bound | infeasible
sense minimize | maximize
claimed <p/q> | -
point <state>/<objective>/<sense>/<parameters>   # the quantity's point; its sense equals the sense line
coordinates <n>
blocks <m>
block <b> <dim>                 # one line per block, b = 0..m-1
F <b> <i> <j> <k> <p/q>         # entry (i, j), i >= j, of block b, for coordinate k (k = -1: the constant part)
equalities <r>
E <row> <k> <p/q>               # coefficient of coordinate k in equality row
rhs <row> <p/q>                 # the row reads: sum_k E[row][k] x_k = rhs[row]
objective
f <k> <p/q>                     # objective coefficient (k = -1: constant)
dual
Y <b> <i> <j> <p/q>             # entry (i, j), i >= j, of the symmetric dual matrix of block b
lambda <row> <p/q>              # multiplier of equality row
end
```

Absent entries are 0. Every header statement (`kind`, `sense`, `claimed`, `point`, `coordinates`, `blocks`,
`equalities`, and each `block`, `F`, `E`, `rhs` line) comes before `objective`, and `kind`, `sense`, `claimed`, `point`,
`coordinates`, `blocks`, `equalities`, `objective`, `dual` and `end` appear once each. The problem is: minimize (or
maximize) the objective over `x`, subject to every block
`F_b(x) = F_b0 + sum_k x_k F_bk` being positive semidefinite and every equality holding.

**What `tools/certcheck` verifies, exactly over the rationals (FLINT):**
1. Every `Y_b` is positive semidefinite, by exact symmetric elimination.
2. For every coordinate `k`, the stationarity identity holds exactly:

$$\sigma f_k = \sum_b \langle Y_b, F_{bk}\rangle + \sum_r \lambda_r E_{rk}$$

   - `σ` is 1 for minimize and −1 for maximize, and 0 for `infeasible`;
   - `⟨Y, F⟩` is the full trace inner product of the symmetric matrices.
3. **For a bound, the checker computes the certified bound.**

$$\beta = \sigma\Big(\sigma f_{-1} - \sum_b \langle Y_b, F_{b,-1}\rangle + \sum_r \lambda_r\,\mathrm{rhs}_r\Big)$$

   Every feasible point then satisfies `f(x) >= β` (minimize) or `f(x) <= β` (maximize). The claim must not be
   stronger than `β`.
4. **The problem is not degenerate.** For a bound, the objective depends on at least one coordinate; every block
   depends on at least one coordinate; every coordinate appears in some block or equality. A degenerate problem proves
   nothing about the model, whatever its shape, and is rejected.
5. **For `infeasible`**, the checker requires

$$\sum_b \langle Y_b, F_{b,-1}\rangle - \sum_r \lambda_r\,\mathrm{rhs}_r < 0,$$

   which contradicts positive semidefiniteness at any feasible point.

**Output.** The first line is `VERIFIED bound <β>`, `VERIFIED infeasible` or `REJECTED <reason>`, with exit status 0 for
verified and 1 for rejected. A verified certificate adds a second line,
`SHAPE coordinates=<n> blocks=<sizes sorted ascending, comma-separated, or -> equalities=<r> point=<point>`, which the
gate matches against the quantity's point and the reference's prepared problem (§7.4). The gate uses the printed `β`,
never the claim.

## 11. Step payloads (added with each step's interfaces)

### 11.0 Step 1 in the program

`mqm gate --step 1` runs the check step only. It ignores `--level`, `--symmetries` and `--points`. It writes the four
rows of `src/model/check.h` (`check@closure`, `check@hermiticity`, `check@symmetries`, `check@symmetry_audit`, kind
`exact`). It exits 4 when any row fails or the model file is malformed, with the reason on standard error. (`mqm
versions`, `--version`, the options of `mqm run` and determinism are in §6.)

### 11.1 The check step (`check`, version `one`)

Inputs: `model`, the SHA-256 of the model file's bytes. Parameters: the canonical settings (§3). The payload is a
sequence of sections, each a name (string), a `u64` byte length and the bytes, in this order:

| Section | Content |
|---|---|
| `model` | the model file's bytes, as read |
| `settings` | the settings, canonical: `key=value` pairs sorted by key, joined by `;` |
| `rows` | the four rows of §11.0, as a table with header `quantity  kind  value` |
| `report` | `CheckReport::text()`: every finding of the closure, Hermiticity, symmetry and audit checks, one per line |
| `gradings` | only when the model declares `symmetry gradings solve`: the sign gradings as solved and certified (`model::gradings_table`: header `name  signs`, one row per generator `gradings#k`, its signs 1 or -1 per letter joined by `,`) |
| `observables` | every observable's letter-parity patterns (`model::observables_table`: header `name  parities`, one row per observable, its distinct rows of 0 and 1 per letter joined by `,`) |

### 11.2 The plan step (`plan`, version `one`)

Inputs: `check`, the identity of the check step's output (its `model` and `settings` sections are the model; its
`gradings` and `observables` sections stand in for expanding the operators and observables again, so that the plan
expands only the model's setup, `model::ExpandScope::setup`). Parameters:
`level=<L>;state=<name>;symmetries=old|all`. The payload is `plan::encode` (`src/plan/plan.h`): sections as in §11.1, in
this order, each a table with one header line (§1):

| Section | Header | Rows |
|---|---|---|
| `run` | `key  value` | `model`, `state`, `level`, `symmetries`, `max_key_weight` |
| `factors` | `index  name  type  n  role` | every group factor, in declaration order (`type` as `group::GroupType`, lower case) |
| `restrictions` | `factor  blocks` | the state's subgroup: the factor's index and its block dimensions joined by `,` |
| `letters` | `index  name  fermion  weight  dagger  conjugate  parts` | `parts` as `factor:kind` (or `factor:charge:q`) joined by `,` |
| `symmetries` | `name  kind  applied  action  factors  reverses_fermions  charges  twist  reason` | fermion parity first, then the declared symmetries in file order; `factors` and `charges` one exact value per letter joined by `,` (`-` when not used); `twist` the gauge factors (indices joined by `,`) whose SU(n >= 3) adjoint a charge conjugation maps by theta(M) = -M^T, with `factors` then its scalar per letter next to theta (`-` for every other symmetry) |

### 11.3 The characters step (`characters`, version `one`)

Inputs: `plan`, the identity of the plan step's output. No parameters. The payload has two sections, and a third when a
charge conjugation acts on the invariants by no scalar:

| Section | Header | Rows |
|---|---|---|
| `sectors` | `label  counts  weight  characters  keys` | the listed sectors (`src/steps/characters/characters_step.h`), ordered by weight, then label; `counts` one per letter joined by `,`; `characters` the invariants, `keys` those even under the twisted charge conjugation (equal to `characters` without one) |
| `twisted` | `label  characters  trace  keys` | only with a twisted charge conjugation: per listed sector its trace on the invariants (`group::SectorSpaces::twisted_invariants`) and keys = (characters + trace) / 2 |
| `rows` | `quantity  kind  value` | the gate rows of §11.4 |

### 11.4 Step 2 in the program

`mqm gate --step 2` runs `check`, `plan` and `characters` in order into the store, and writes one row
`characters@<label>  exact  <count>` per listed sector. It honours `--level`, `--symmetries` and `--threads`, and plans
the model file's first state. It exits 4 when the checks of step 1 fail, and 3 when the characters step meets a symmetry
it cannot count yet (`NotImplemented`), with the reason on standard error. `mqm versions` lists `plan one` and
`characters one`; `mqm run --steps` and `--through` accept `plan` and `characters`.

### 11.5 The keys step (`keys`, version `one`)

Inputs: `plan` and `characters`. Parameters: `seed` (default 0x6B657973), `threads` (never changes the output), `method`
(`auto`: monomial pivots within half the dense method's expected time, else dense points; `points`, `pivots`, `grid`
on request). The payload has six sections:

| Section | Header | Rows |
|---|---|---|
| `field` | `key  value` | `prime` (the field of every value) and `seed` (the run seed; each sector's draws and points come from it and the sector label, `src/plan/sectors.h`) |
| `keys` | `label  characters  candidates  points  seconds  members` | one row per sector of the characters step, in its order; `members` the certified basis as family-draw seeds (or grid product ids) joined by `,` (empty for a sector of rank 0); `points` the number of probes |
| `values` | none (binary) | per sector, member by member, its values at the sector's probes modulo `prime`, u64 little-endian (E as certified) |
| `pivots` | `label  method  pivots  points` | how each sector is read: `points` (random points of the sector seed) or `pivots` (monomial pivots: per letter its components joined by `.`, letters by `/`, pivots by `,`; then `points` the indices of mixed point probes, joined by `,`) |
| `grids` | `label  factor  seed` | the sectors certified as grids of product draws (method `grid` only): the split factor and the grid seed (plan/factored.h) |
| `rows` | `quantity  kind  value` | the gate rows `keys@<label>  exact  <rank>` |

A later step regenerates a sector's basis exactly from these (`plan::read_keys`, `plan::SectorBasis`): the points from
the sector seed, each member's network from its draw seed or grid product id.

### 11.6 The rows step (`rows`, version `one`)

Inputs: `plan` and `keys`, the model text and settings. Parameters: `seed`, `threads` (never changes the output). The
payload has five sections:

| Section | Header | Rows |
|---|---|---|
| `field` | `key  value` | `prime` of the first pass |
| `families` | `family  generator  side  contents  multipliers  rank_gain` | one row per row family (docs/ROWS.md) |
| `exact` | `row  key  value` | the independent rows, exact: row index, key column (sector offset plus coordinate), value: a rational, or a Gaussian rational written as exact::QI::str (`1/2-3/4i`) when a generator has coefficients of both phases (X = X0 + i X1: rows over Q(i)) |
| `coordinates` | `label  keys  coordinates  probes  points  point_seed` | per sector in keys order: its number of keys, `dual` (the keys are the moments of the dual basis of the probes listed: monomials as in `pivots`, a coordinate i^-e(q) times the coefficient, plan::component_phases; then the indices of rational points of `point_seed`, plan::rational_points) or `members` (the keys step's members, coordinates E^-1 v) |
| `rows` | `quantity  kind  value` | `keys_total  exact  <n>`, `rows_rank  exact  <rank>` |

### 11.7 The elimination step (`elimination`, version `one`)

Input: the rows payload. Parameter: `threads` (primes reduced at once; never changes the output). The payload has three
sections: `free` (`key`: the free key columns, ascending), `solved` (`key  free  coefficient`: each pivot key as minus
the sum of its echelon entries times the free keys, exact rationals, or Gaussian rationals for rows over Q(i)) and
`rows` (`rows_rank  exact  <rank>`, `free_keys  exact  <n>`, `consistent  exact  0|1`: 0 when the rows solve the unit
moment to zero, so no state satisfies them). Rows over Q(i) are reduced modulo each prime under both square roots of
-1, which recovers the real and imaginary parts of the echelon form; the solved map is checked exactly by two random
combinations of the rows (a wrong map passes with probability at most 2^-60 over the weights).
