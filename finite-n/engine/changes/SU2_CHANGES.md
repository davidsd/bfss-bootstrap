# The extended engine: changes against `e690727`

*This file records the engine tree of the SU(2) runs as it was. The engine in this repository is a later copy that contains
these changes in part (the rest is `su2_level16.patch`); see `../README.md`. The full diffs are not included.*

This is a copy of the repository's engine at commit `e690727` with the changes made for the SU(2) BFSS runs to level
16. The full diff is 40 files, +6,294 / -423 lines. The main changes are in:

- `steps/rows/rows_step.cpp`;
- `plan/gram.cpp`, `plan/monomials.cpp`, `plan/open_coordinates.cpp`, `plan/units.cpp`;
- `steps/gram/gram_step.cpp`, `steps/elimination/elimination_step.cpp`, `steps/solve/solve_step.cpp`;
- `tensor/modp_graded.cpp`.

Five models are new:
- `bfss_valley.model`;
- `sym_qm_d6_exc.model`, `sym_qm_d6_hw.model`, `sym_qm_d6_hwn.model`;
- `ym_torus.model`.

The later commits `96def93` (SU(4) BFSS) and `27cd9a3` (the engine brought up to date) are not merged into this copy.

## Provenance

This tree is the one that produced the final results, combined from two cluster trees:

- **Cluster B, `src_g23`** (binary `gram_bench.g23s`): the level-16 Gram stage, including its row cut.
- **Cluster A, `engine_e8`** (binary `gram_bench.e8`): `steps/rows/rows_step.cpp`, the rows stage with the multiplier
  cut, used at levels 14-16.

The two `rows_step.cpp` versions differ only in the cut's 41 lines, so they merge without conflict. The merged tree
was compiled on cluster A on 2026-11-30 with gcc 13.3 and FLINT `383453d` (job 56162424; `gram_bench` md5 `b34f8d77`).
That compile used cluster A's own `CMakeLists.txt`. The copy here keeps the repository's `CMakeLists.txt`, which
requires cairo.

## Switches

Most of the new behaviour is switched on by environment variables. There are over 100 new ones, and each is
documented at its `getenv` in the source. The ones the SU(2) runs used:

**Rows stage**
- `MQM_VALLEY=CUT2,ROW2[,ROW2H]` with `MQM_VALLEY_ALL_SIDES=1`: the multiplier cut. A relation is dropped when
  its multiplier has 2g >= ROW2 (generator Q) or 2g >= ROW2H (generator H). The runs used `999,20,22`.
- `MQM_ROWS_SELECTION=FILE`: a candidate selection, which may list fewer candidates than the stage would choose.
- `MQM_ROWS_DUMP_CANDIDATES=FILE` and `MQM_ROWS_DUMP_ONLY=1`: write every candidate's family, generator, side,
  multiplier and 2g.
- `MQM_ROWS_FARM=DIR` and `MQM_ROWS_FARM_WORKER=1` (with further `MQM_ROWS_FARM_*` options): the rows stage
  shared out to workers as term files.
- `MQM_ROWS_INV_CACHE`: an inverse per sector, cached.
- `MQM_ROWS_EXACT_RESIDUES`.

**Elimination**
- `MQM_ELIM_FARM` (with `_WORKER` and `_PRIMES`): modular eliminations run by workers.
- `MQM_ELIM_DIXON`: p-adic (Dixon) lifting.
- `MQM_ELIM_BLOCKS`.

**Gram stage**
- `MQM_GRAM_PARTS=DIR` with `MQM_GRAM_PART=k`: one batch per run; a run without `MQM_GRAM_PART` assembles them.
- `MQM_GRAM_ONLY_SECTORS`: sector workers that fill a shared cache.
- `MQM_GRAM_CACHE_BOUND` and `MQM_OPEN_CACHE_ENTRIES`: cache sizes. Set the bound to 33554432 at L15 and above.
- `MQM_GRAM_PROBE_LIST`, `MQM_GRAM_PROBE_LIST_MOST`, `MQM_GRAM_PROBE_LIST_SECONDS`: when the sampler stalls, list
  the cheapest weight-0 monomials instead.
- `MQM_GRAM_OFFER_CHUNK`.
- `MQM_GRAM_SKIP_GROWTH2=N`: content pairs with 4#X + 2#Pi >= N get no task, which leaves out the Gram rows of
  growing operators. Level 16 used 20 in four batches.
- `MQM_GRAM_TASK_TIMES=DIR`: wall time of each task.

**Caches**
- `MQM_STAGE_CACHE` and `MQM_ITEM_CACHE`. The item cache is keyed by the SHA-256 of all source files, so a changed
  source starts a new cache.

Performance changes, with the same results:
- the thread pool (`exact/parallel.cpp`);
- batched kernel draws (`plan/open_coordinates.cpp`);
- graded modular arithmetic (`tensor/modp_graded.cpp`).

## Known issue: an irrep with the block's Casimir values (level 16)

Let λ be a Gram block's irrep. When another irrep σ ≠ λ of the open content has λ's quadratic Casimir values, the
open coordinates span λ and σ together. The SU(4) runs found that the engine then mixes two prescriptions:

- `OpenCoordinates::pure()` (`src/plan/open_coordinates.cpp`, lines 993-995) still reports the coordinates as pure
  unless σ is λ's conjugate.
- So the Gram stage's shortcuts (closed values and landed pairs in `src/plan/gram.cpp`, which keep λ's part alone)
  and its general pairing (λ's and σ's parts) can meet in one block. That block is then not a Gram matrix.

The units stage used to stop on such a σ. This copy lets it through when σ differs from λ on a factor whose Casimir
is compared (`src/plan/units.cpp`, "TEMP (2026-11-27)"; `MQM_UNITS_ORBIT=0` restores the stop). The
SU(4) runs showed that this test is not enough: the units are chosen by λ's part, and their σ parts stay
uncontrolled.

Which levels are affected:
- **Levels 4-15:** no such case. The check is the engine's own stop, not a separate listing: the builds that made
  these Gram files (up to `.e12`, 2026-11-26) still had it, unconditionally, and it never fired. The stop was first
  relaxed on 2026-11-27, for level 16. The Gram operators do not depend on the multiplier cut, so this covers the
  runs with the cut too.
- **Level 16:** ten blocks: λ = (0 2 0 2) with σ = (1 0 0 4) in (0 2 0 2)(0)-(6), and λ = (1 2 1 0) with
  σ = (4 0 0 2) in (1 2 1 0)(0)-(10) (SO(9) Dynkin labels).

The level-16 results leave these blocks out (`../../su2_bfss/README.md`, "Level 16: five Gram blocks left out").

Correction (2026-12-25): this note used to say that the repository's own engine (`/src`) has the same purity rule. The
line in `open_coordinates.cpp` is the same, but `/src` stops in `src/plan/units.cpp` when it meets such a σ whose
extremal norm is at least λ's, as in all ten blocks above, so it does not build a wrong block there. It also separates
SU(N) irreps by the squared cubic Casimir. The error described here is this copy's, not `/src`'s.

A fix, not made here, keeps one more separating operator in the weight coordinates: the SU(4) engine uses the
squared cubic Casimir, and for SO(9) the analogue is the quartic Casimir.
