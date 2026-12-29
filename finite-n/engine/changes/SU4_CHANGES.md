# The SU(4) engine: changes against the SU(3) engine

This is a copy of the SU(3) engine (the tree of the SU(3) level-12 runs) with the changes made for the SU(4) BFSS
runs. The full diff is 25 files, about +3,400 / -300 lines (at build n53), almost all of it in
`plan/gram.cpp`, `plan/monomials.cpp`, `plan/open_coordinates.cpp`, `plan/units.cpp`, `steps/keys/keys_step.cpp` and
`steps/rows/rows_step.cpp`.

## Provenance

The tree was build n53 (cluster A `su4/src_tar/engine_n53.tgz`, md5 `6991489c`), built with gcc 13.3 and FLINT from the
su2 dependencies, with `tests/unit/units/gram_bench.cpp` as the driver.

- Levels 4-11, all reported numbers: build n26 (the first valid one; see "Separating irreps" below).
- Gram speed-ups: builds n27-n48. Where tested, their Gram files are identical to n26's: L8 and L9 (n27, n28,
  n45-n47), L10 (n28, n33, n48) and L11 (n33 in four cooperating processes, n47 and n48 on one or two processes).
- L12 keys: n48, with n50-n52 for some sectors. The L12 rows listing: n53.
- This copy is n55 (2026-12-25): n53 with the stop of section 2 back and `MQM_CUBIC_PROJECTOR` removed (n54), and the
  cut options of section 7. No reported number depends on these changes: the runs of levels 5-11 with n26 never took
  the path that now stops, and the cut options are off by default. n55 gives the known x2 bounds to all 12 digits at
  SU(4) levels 6, 8 and 9, SU(3) level 9, and SU(2) levels 8, 9, 10 and 12.

Every new behaviour is either a correctness fix (sections 1-3) or opt-in through an environment variable, documented
at its `getenv`. Defaults reproduce n26.

## 1. Cartan generators (`plan/slot_weights.cpp`)

The weights of a slot come from commuting generators of each factor. The rule inherited from the engine takes the
generators that are diagonal on the factor's largest letter kind, else a forward greedy commuting set from the basis.
On the SU(N) adjoint (real basis) no generator is diagonal, and the forward greedy finds only 2 of the 3 Cartan
generators of SU(4) (the engine stopped at level 4). Fix: if both rules fall short, run the same greedy from the last
generator back (the last N - 1 generators of su(N) are its diagonal Cartan). SU(2), SU(3) and Spin(d) are unchanged.

## 2. Equal quadratic Casimirs (`plan/units.cpp`)

The units separate a block's irrep lambda by quadratic Casimirs inside the weight space of one of lambda's extremal
weights, and the engine stops on any other irrep sigma of the open content with lambda's Casimir values. SU(4) has such
pairs, e.g. (1 2 1), (4 0 0) and (0 0 4), so the stop was relaxed in n2: at an extremal weight of lambda such a sigma
can only occur if it lies above lambda in the dominance order.

**That relaxation was not safe, and builds n2-n53 have it.** The functionals do read lambda's part alone, but the units'
sigma parts are uncontrolled and the open coordinates span lambda and sigma, so the block is no Gram matrix. Section 3
separates the SU(N) pairs, so they no longer reach this rule. A pair that no operator separates still passed, with one
line on stderr ("units: degenerate quadratic Casimirs met"): Spin(9) pairs with one quadratic Casimir, such as
(0 2 0 2) with (1 0 0 4) and (1 2 1 0) with (4 0 0 2), both met at SU(2) level 16. n54 stops there again and names both
irreps.

The reported SU(4) numbers are not affected: the line is absent from the logs of every n26 run of levels 5-11 (it is
present in the logs of the builds before the cubic Casimir).

## 3. Separating irreps: the cubic Casimir (`plan/casimirs.*`, `plan/open_operators.*`, `plan/open_projector.cpp`, `plan/open_coordinates.cpp`, `plan/units.cpp`)

**Builds n2-n22, which had change 2 without this one, gave wrong Gram entries from level 6 up.** The closed-value and
landed-pair shortcuts of `OpenCoordinates::pure()` relied on the throw of change 2: in a block where lambda and sigma
share the quadratic Casimirs they took lambda's part alone, while the general pairing summed lambda's and sigma's.
Found when SU(4) level 11 came out infeasible. A smallest-trace infeasibility certificate (`../../su4_bfss/check/certsdp.py`) put
68 % of its weight on block (0 1 0 1)(1 2 1), fermion parity -1; that block's checksum with and without the
shortcuts differed. Wrong values of those builds, never to be quoted: level 8 0.254351866, level 9 0.258509827,
level 10 0.264673127, level 11 "infeasible".

Two builds in between were not valid either. n23 only switched the shortcuts off for such blocks: 4 of 71 entries at
level 8 still differed from the reference. n24 separated by the cubic Casimir but paired those factors through
`plan::OpenProjector`'s real columns: at level 10 the values at different primes were the residues of no rational
number. The cause inside that route was not found; it is no longer reachable for a cubic-separated factor.

Fix (n26): the square of SU(N)'s cubic Casimir as a further separating operator, kept in the weight coordinates
and used only for open contents with such a collision. Checks:
- at level 8, the engine's reference Gram (`MQM_GRAM_CHECK`): 0 of 71 entries differ;
- the default, no-shortcut (`MQM_GRAM_NO_CLOSED=1 MQM_GRAM_LANDED=0`) and no-orbit Gram checksums agree;
- blocks without a collision are bit-identical to the earlier builds';
- the exact driver with a fresh prime on every colliding block of level 10 and the one of level 11: 0 differ.

`MQM_GRAM_REF_OPEN_LIMIT` (n26) raises the open-content bound of the reference check. `MQM_NO_CUBIC=1`
leaves the operator out: with n54 a run at SU(4) level 6 or above must then stop at (1 2 1) (a test of section 2's
stop). `MQM_OPEN_PURE_OLD=1` brings back the old purity rule, for comparisons only. Build n27 writes the
cubic square in the root basis, like the quadratic Casimirs (`MQM_CUBIC_ROWS=1`: as n26).

SU(3) through level 12 and SU(2) through level 15 met no such pair. The evidence is the engine's own stop, which was
unconditional in the builds that computed those Grams and never fired. For the gauge factor it also follows from group
theory: SU(2) has no two irreps with one quadratic Casimir, and the first SU(3) pair, (6 6) with (10 1) and (1 10),
needs seven adjoint letters in one operator, i.e. level 14. For Spin(9) counting irreps does not decide it: pairs with
one quadratic Casimir exist from low levels, e.g. (2 0 0 0) and (0 0 1 0), and matter only when both occur in a block's
open letters and in one of its contents. SU(2) level 16 is the first case; see `../su2_bfss/README.md`.

## 4. Gram speed (`plan/gram.cpp`, `plan/sectors.*`, `plan/factored.*`, `plan/payload.cpp`, `steps/gram/gram_step.cpp`)

The whole level-11 Gram took 2,737 s with n26 on 64 threads. With n48 it takes 930 s in one process on 128 threads,
and 778 s in two cooperating 64-thread processes; `gram.bin` is identical in both. The changes:
- pair files and the probe search's echelon in threads (n28; `MQM_GRAM_PAIRS_SERIAL=1`,
  `MQM_GRAM_ECHELON_SERIAL=1`: serial as before);
- cooperating processes on one level, sharing sectors through the item cache (`MQM_GRAM_COOP`), and helpers that
  value sectors without holding the accumulated values (`MQM_GRAM_COOP_HELPER`, n34);
- the heap trimmed after every sector (n35, `MQM_GRAM_TRIM_GB`);
- a probe's chunks as residue classes of its splits (n37), task ranges (n39, `MQM_GRAM_TASK_RANGES`,
  `MQM_GRAM_ITEMS_PER_THREAD`), probes cut only where they would outlast the rest (`MQM_GRAM_FAIR_SPLIT`);
- inner tables freed after their last task, their storage kept per thread (n39, `MQM_GRAM_INNER_EVICT`,
  `MQM_GRAM_SPARE_MB`);
- the Gram in key coordinates in batches of blocks (n43);
- the inner tables' product in tiles, same products in the same order (n48, `MQM_GRAM_INNER_TILED=0`: as before).

## 5. Keys at level 12 (`plan/monomials.*`, `steps/keys/keys_step.cpp`)

- Pivot-search checkpoints (n51, `MQM_KEYS_CKPT`, `MQM_KEYS_CKPT_SECONDS`): a sector killed by the wall time or the
  memory limit resumes, with the same result as a search never stopped.
- `MQM_TAIL_FROM_START=1` (n50): tagged tail draws from the first draw (solved psi:8).
- `MQM_POOL_FACTOR` (n52): offer only the cheap part of a priced pool.
- `MQM_KEYS_METHOD_FOR`: the key method per sector.

## 6. Rows (`steps/rows/rows_step.cpp`)

n53:
- `MQM_ROWS_LIST_SPACES=1` lists the multiplier spaces with their counts and whether each is ready or must be
  certified, then stops. It does this without building the sectors' pivot bases; at level 12 that build took more
  than 3 h and 348 GB.
- `MQM_ROWS_KEEP_POINTS=1` reads every sector at the keys step's own probes.
- `MQM_PROGRESS` prints a line per sector read.

Earlier (n12-n16): faster point probes of the rows' grid terms, a state walk over a network's internal labels
(`MQM_GRID_WALK*`, `MQM_GRID_WALK_CHECK=1` compares with the old walk) and FLINT's inverse for large blocks.

## 7. Cut options (`plan/valley.h`, `steps/rows/rows_step.cpp`, `plan/gram.cpp`)

From the SU(2) tree (`su2_level16.patch`), added in n55. Both leave out constraints, so they can only weaken a bound. Off by default.

- `MQM_VALLEY=CUT2[,Q2[,H2]]` with `MQM_VALLEY_ALL_SIDES=1`: drops every relation of the generators Q and H whose
  multiplier has doubled growth 2 #X + #Pi of at least Q2 (Q) or H2 (H). CUT2 = 999 turns the cut on moments off.
  Without `MQM_VALLEY_ALL_SIDES` only the two-sided families are cut. Builds before n55 read two numbers and ignored
  the rest without a message; n55 stops on anything but one to three positive integers.
- `MQM_GRAM_SKIP_GROWTH2=N`: leaves out the Gram rows of unit contents with 4 #X + 2 #Pi >= N. Such pairs are neither read
  from nor written to the pair cache.
- A run with `MQM_VALLEY` has its own rows file in `MQM_STAGE_CACHE`.

Checked against the SU(2) tree at SU(2) level 12: same rank and same bounds to 12 digits with each option and
with both. At SU(2) level 14 the cut drops 119 relations and leaves rank 5,695 (5,699 without it), as there.
The SU(2) level-16 results were made with the SU(2) tree. This engine is not meant for level 16 and has not been run
there: two pairs of Spin(9) irreps with one quadratic Casimir occur, and it stops on them (section 2).

## 8. Build

`CMakeLists.txt`: `-mcpu=native` on aarch64 (a Linux VM on Apple M1); x86 flags unchanged.
