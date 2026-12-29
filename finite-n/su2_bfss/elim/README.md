# su2elim: the engine's exact elimination done with SparseRREF

The elimination step of the mqm_bootstrap engine (`mqm_bootstrap/src/steps/elimination/elimination_step.cpp`)
reduces the exact rows to reduced row echelon form over Q with dense modular arithmetic (one `nmod_mat_rref`
per prime). `su2elim.py` does the same step outside the engine with the sparse program
[SparseRREF](https://github.com/munuxi/SparseRREF) and writes an elimination payload in the engine's format,
which the driver loads with `MQM_LOAD_ELIM=<file>`. The engine is not changed.

| file | what |
|---|---|
| `su2elim.py` | the tool: `export`, `import`, `verify`, `compare`, `info`, `corrupt` (Python 3.8+, standard library only) |
| `elim_sym.sb` | the Slurm job for cluster B: export, SparseRREF, import, verify, compare, controls |
| `test_small.py` | a one-second logic test on a made-up 10-key system (optionally with the real SparseRREF binary) |

Deployed copy on cluster B: `~/su2bfss/elim/`; SparseRREF binaries (copies of
`~/opt/sparserref-gpu-f86da91/bin`, fork commit `f86da91`): `~/su2bfss/bin/sparserref-cpu` and
`~/su2bfss/bin/sparserref-profile`; data and logs: `/path/to/scratch/BFSS/su2/elim/<NAME>/`.

## Usage

One job does everything (cluster B, one AMD node; numerics never on a login node):

```bash
export PATH=/cm/shared/apps/slurm/current/bin:$PATH
cd ~/su2bfss/elim
sbatch -J su2-elim-NAME -p amddebugq --mem=200G -t 00:50:00 elim_sym.sb NAME ROWS_PAYLOAD [ENGINE_ELIM_PAYLOAD]
# result: /path/to/scratch/BFSS/su2/elim/NAME/elim_NAME.bin   log: /path/to/scratch/BFSS/su2/logs/su2-elim-NAME_<job>.out
```

Options are environment variables (`METHOD`, `T`, `POLICY`, `REPLAY_MB`, `VERBOSE`, `DIGITS`, `STEPS`, `SCR=local`,
`KEEP=1`), described at the top of `elim_sym.sb`. The faster route (measured below) is `METHOD=0`:

```bash
METHOD=0 SCR=local sbatch -J su2-elim-NAME -p amddebugq --mem=200G -t 00:50:00 elim_sym.sb NAME ROWS_PAYLOAD
# result: /path/to/scratch/BFSS/su2/elim/NAME/elim_NAME_m0.bin
```

The single steps, as the job runs them:

```bash
TOOL=~/su2bfss/elim/su2elim.py; BIN=~/su2bfss/bin/sparserref-cpu; O=/path/to/scratch/BFSS/su2/elim/NAME
python3 $TOOL export ROWS_PAYLOAD $O/NAME.mtx                       # also writes $O/NAME.mtx.perm
taskset -c <the cores of one socket> $BIN -F QQ -t 32 --method 1 --policy balanced --output-pivots \
        -o $O/NAME.rref $O/NAME.mtx                                  # also writes $O/NAME.rref.piv
python3 $TOOL import $O/NAME.rref $O/NAME.mtx.perm $O/elim_NAME.bin --pivots $O/NAME.rref.piv -t 64
python3 $TOOL verify ROWS_PAYLOAD $O/elim_NAME.bin -t 64             # exit 0 and "verify: PASS"
python3 $TOOL compare $O/elim_NAME.bin ENGINE_ELIM_PAYLOAD           # optional: against the engine's own payload
python3 $TOOL import ... $O/elim_NAME_d40.bin --digits 40            # optional: rounded coefficients
# the faster route: SparseRREF's own pivots, converted exactly to the engine's by the import
$BIN -F QQ -t 32 --method 0 --output-pivots -o $O/NAME.m0.rref $O/NAME.mtx       (same taskset, SPARSERREF_REPLAY_MB)
python3 $TOOL import $O/NAME.m0.rref $O/NAME.mtx.perm $O/elim_NAME_m0.bin --pivots $O/NAME.m0.rref.piv --repivot -t 64
```

Set `SPARSERREF_REPLAY_MB` (the job does: threads x (30 bytes x entries + 16 MB)). SparseRREF's default of 256 MB
allows 5 primes at a time at L14 by its own rule (24 bytes per entry of the input and of the result, per prime);
the run with the default kept about 5 of its 32 threads busy.

`--method 1` is SparseRREF's leftmost-pivot search: the standard reduced echelon form, so the engine's pivots.
`import` does not trust the option: without `--repivot` it refuses an output that is not the reduced echelon
form with the leftmost pivots for the exported column order.

## What each function does

**export.** Reads the sections `rows` (`keys_total`), `exact` (lines `row key value`) and `coordinates` of the
rows payload. Column order = the engine's default one (its "The column order" block): the keys read at
rational points last, each group in ascending key order; the unit key (the sector with an empty label and one
key) is recorded for the `consistent` flag. The points are found exactly as the engine finds them (per sector:
the keys after the probes, sectors marked `dual`; if the section does not add up to `keys_total`, no key is a
point). Each row is scaled to integers by the lcm of its denominators, as the engine does. The permutation file
lists `column key point`. The engine's other orders (`MQM_ELIM_ORDER=usage`, `usage_any`, `numerical`) are not
implemented; rows over Q(i) are refused (SparseRREF reduces over Q).

**import.** Reads SparseRREF's plain output (`nrow ncol nnz`, then 1-based `row col value` lines) and checks
that it is a reduced echelon form with leftmost pivots: every row's first entry is 1, no two rows lead in the
same column, no leading column has an entry in another row, the entry count equals the header's, and (with
`--pivots`) the leading columns are SparseRREF's pivot list. Then, as the engine: free keys = the keys of the
columns without a pivot, ascending; `solved` lines `key free coefficient` with coefficient = minus the echelon
entry, ascending by key then by free key, zeros left out; `rows` table `rows_rank`, `free_keys`, `consistent`
(0 when the unit key is solved to zero). Sections in the engine's order `free`, `solved`, `rows`. It prints the
largest numerator and denominator in bits, before any rounding.

`import --repivot` (needs `--pivots`) takes SparseRREF's output for another pivot choice (`--method 0` or `2`,
which choose pivots to limit fill-in) and converts the map exactly to the leftmost pivots. The kernel of the rows
is spanned by the columns of N' (keys x free): a unit row for each of SparseRREF's free columns, minus the echelon
row for each of its pivot columns. A column is free in the leftmost form exactly when its row of N' is independent
of the rows of the later columns; these are found modulo one 61-bit prime, scanning from the last column. With M
the rows of N' at those columns, N = N' M^-1 is the solved map (M^-1 by exact Gauss-Jordan on a free x free matrix,
the products in integers over a common denominator). The prime only chooses the free columns; the result is exact
and is accepted only if every solved key uses free keys after it in the column order, which holds for the leftmost
pivots and for no other choice (otherwise the next prime is tried).

`--digits D` rounds every coefficient to B = ceil(D log2 10) significant bits, to nearest, and writes it as
`m/2^s` (or an integer): the relative error is at most 2^-B <= 10^-D, i.e. at least D significant decimal
digits (a decimal rounding cannot be written with a power-of-two denominator). A rounded payload is not exact:
`verify` fails on it by construction; check it with `compare --tol 1e-D` against the exact payload.

**verify.** Exact integer arithmetic. Every row must vanish identically on the free keys once the solved keys
are substituted. Checked on `--trials` (default 2) random integer combinations of all rows (Freivalds, weights
in [1, 2^30]: a wrong map passes with probability at most 2^-30 per trial) and on `--full-rows` (default 8)
single rows, the first, the last and random ones. Also: the `rows` table agrees with the sections, the rank
equals the rows payload's `rows_rank`, the `consistent` flag follows from the unit key, and every solved key
uses only free keys after it in the engine's default column order (then the map is the reduced echelon form with
the leftmost pivots, which is unique, so the free keys are the engine's; `--any-order` drops this check). The
substitution shows that the rows lie in the span of the solved relations; that the solved relations lie in the
span of the rows rests on the rank equality, so on the rows payload's `rows_rank` (computed by the rows step), not
on a second computation here. The column order used by this check is computed by the same code as in `export`.

**compare.** Free keys, `rows` tables, and the solved maps as sets of (key, free, value) with the values as
exact rationals; says whether the solved sections and the files are byte-identical; `--tol` accepts relative
differences (for rounded payloads).

## Notes on the format

- Container (`src/plan/payload.cpp`): per section a u16 name length, the name, a u64 content length, the
  content; little-endian.
- The engine's readers of an elimination payload (`gram_step.cpp` `read_solved`, `solve_step.cpp`, the
  elimination's own cache reader) take the lines in any order. The Gram step hashes the payload's bytes into
  its batch layout name, so parts computed with two payloads that differ in any byte (for instance an exact and
  a rounded one) are not mixed.
- A position (row, key) listed twice in the `exact` section is summed here and counted in the export's log.
  The engine's reduction keeps one of the two values while its own check sums them (read in its source, not
  run), so such a payload would fail in the engine; none occurred in the test data.

## Measured (cluster B, one AMD node, EPYC 7543, 2026-11-24)

SparseRREF `sparserref-cpu` (fork commit `f86da91`), 32 threads on one socket, policy balanced. Engine figures
from its own logs (`su2-elim12_610377.out`, `su2-elim15_610381.out`: 32 threads). Memory = maximum resident set
of the process, in GiB (for the engine: the whole driver process).

| | L12 (1,298 x 1,322, 109,587 entries, 24 free keys) | L14 (5,699 x 5,737, 1,769,641 entries, 38 free keys) |
|---|---|---|
| engine, dense | 0.67 s, 0.8 GiB, 6 primes | 159.6 s, 13.3 GiB, 160 primes |
| SparseRREF `--method 1` | 1.77 s, 0.06 GiB, 8 primes | 326.8 s (321.8 s in another run), 4.5 GiB, 192 primes |
| SparseRREF `--method 0` (+ `--repivot`) | 0.63 s, 0.03 GiB, 8 primes | 82.3 s, 2.5 GiB, 160 primes |
| export / import / import `--repivot` / verify | 0.2 / 0.1 / 0.3 / 0.3 s | 2.9 / 0.5 / 2.2 / 4.3 s (64 workers) |
| largest numerator / denominator | 103 / 87 bits | 4,900 / 4,898 bits |
| payload against the engine's | byte-identical (both routes) | byte-identical (both routes) |
| `verify` | PASS | PASS |

Jobs: 610477 (L12), 610474 (L12, method 0), 610478 (L14), 610481 (L14, method 0); logs
`/path/to/scratch/BFSS/su2/logs/su2-elim-*_<job>.out` and `/path/to/scratch/BFSS/su2/elim/<NAME>/log/<job>/`.

At L14 one more prime costs: the engine 1.0 s of wall time on 32 threads; `--method 1` 2.5 s alone on 32 threads,
or 33 to 44 s on one thread when 4 to 32 primes run side by side; `--method 0` 1.07 s alone, 9.5 to 12 s side by
side. The echelon form of the first prime has 5.73 million entries with `--method 1` and 3.73 million with
`--method 0` (the matrix has 32.7 million positions): the system is not sparse enough for the sparse route to win
by much. With SparseRREF's default replay budget (256 MB) the `--method 1` run was not finished after 10.6 minutes
(job 610423, cancelled). In the `--method 0` run the replays of the 159 further primes took 78 of the 82 s
(`sparserref-profile`, job 610481).

`--digits 40` at L14: 7.5 MB instead of 92 MB, largest relative difference from the exact map 9.2e-41.

## Limits and what was not tested

- Rows over Q(i) are refused. The engine's other column orders are not implemented.
- The retry of `--repivot` with another prime (when the first misjudges the free columns) never ran.
- The imported payloads were not loaded through the engine's driver (`MQM_LOAD_ELIM`): at L12 and L14 they are
  byte-identical to the engine's own files. A `--digits` payload was only compared numerically with the exact one.
- Numbers above 4,300 decimal digits (14,285 bits) need Python's conversion limit lifted, which the tool does
  (`sys.set_int_max_str_digits(0)`); the test data stay below it (1,475 digits).
- `export` holds every row in memory when the lines of a row are not together in the `exact` section (they are
  together in both test payloads). `import` holds the whole solved section in memory (92 MB at L14).
- SparseRREF's command line has no checkpoint: a run must fit the partition's time limit (`amddebugq` 1 h,
  `amdq` 24 h).
- Both test payloads have exactly as many rows as their rank. A payload with more rows than its rank was only
  run at toy size (`test_small.py`: one dependent row).
- Not tried: more than 32 threads (both sockets), the policies `lean` and `fast`, SparseRREF's GPU build.
