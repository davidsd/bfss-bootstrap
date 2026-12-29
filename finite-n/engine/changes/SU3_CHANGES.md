# The extended engine: changes against `e690727`

*This file records the engine tree of the SU(3) runs as it was. The engine in this repository is a later copy that contains
these changes; see `../README.md`. The full diffs are not included.*

This is a copy of the repository's engine at commit `e690727` with the changes made for the SU(3) BFSS runs at
levels 10-12. The full diff is 41 files, about +5,560 / -670 lines. The main changes are in:

- `steps/solve/solve_step.cpp` (the probes of the presolve, exact images, the scan export);
- `plan/gram.cpp`, `plan/units.cpp`, `plan/monomials.cpp`, `plan/open_coordinates.cpp` (the Gram stage);
- `steps/rows/rows_step.cpp`, `steps/keys/keys_step.cpp`, `steps/gram/gram_step.cpp`;
- `tensor/modp*.cpp`, `exact/parallel.cpp`.

The tree starts from the su2 engine of 2026-11-24 (`su2_level16.patch` gives the later version of that line), so it
holds most of the su2 changes listed in `SU2_CHANGES.md`, and adds the SU(3) ones below. The later
commits of this repository (`96def93`, `27cd9a3`, `da8e57e`) are not merged in.

## Provenance

The tree is cluster A `~/su3bfss/src` as of 2026-11-28, from which the binaries of the L12 run were built (gcc 13.3,
FLINT from the su2 dependencies, `tests/unit/units/gram_bench.cpp` as the driver):

- keys and rows of L12: builds e6-e12 of this tree (`gram_bench.e12` for the final rows run);
- the L12 Gram stage and the prepare step: `gram_bench.e17` (bundle md5 `2b51b455`);
- the tree here is e18 = e17 + one opt-in switch (`MQM_GRAM_PROBE_REVERSE`), so it gives e17's results.

The item cache is keyed by the SHA-256 of the source files. A build of this tree therefore has its own digest;
`tests/unit/characters_step/item_cache.h` reads `<digest>.alias` files that send one digest to another's folder,
which is how the L12 builds e11-e18 shared one cache.

## Switches

Most of the new behaviour is opt-in through environment variables, each documented at its `getenv`. The SU(3)
additions used in the runs:

**Keys stage**
- `MQM_KEYS_FILL=forward|reverse|largest`: fill the item cache with key sectors only, in that order; each sector is
  claimed by an exclusive `<entry>.claim` file, so several processes (on several machines) share the work.
- `MQM_KEYS_PHASES`: the stage's timings.

**Rows stage**
- `MQM_ROWS_FILL=1`: the multiplier spaces certified by separate processes into the item cache.
- `MQM_ROWS_EXACT_SHARD=k/n`: the exact rounds of the open rows split into shards (one job each).
- `MQM_ROWS_ACCEPT_PARTIAL=f` (su2): a multiplier space short of its rank by at most the fraction f is accepted;
  L12 used 0.01 (fewer relations: a weaker, still valid relaxation).

**Gram stage**
- `MQM_GRAM_SECTOR_JOB=1` with `MQM_GRAM_ONLY_SECTORS=,s,`: value only the listed sectors at the first prime, write
  their sector-cache entries and stop; the main run reads them as its own.
- `MQM_GRAM_PROBE_SLICE=k1,k2,.../n`: only the probes of those cost ranks, their rows into the sector's row file
  (`../../su3_bfss/scripts/gramrow_merge.c` merges the files of several jobs).
- `MQM_GRAM_INNER_SECTORS=,s,`: a heavy sector's probes in chunks of tasks (memory), the same entries.
- `MQM_GRAM_PROBE_REVERSE=1`: cheapest probes first (a second job working from the cheap end).
- `MQM_GRAM_LATER_PRIME`, `MQM_GRAM_LATER_SECTORS`: the later primes of chosen sectors in a helper job.
- `MQM_GRAM_TASK_CENSUS`, `MQM_GRAM_PROBE_COSTS`: per sector its tasks and probe grids, nothing valued (sizing).
- `MQM_STALL_POINTS`, `MQM_EVAL_BY_DRAW`: the probe sampler's fallbacks.

**Presolve (solve step)**
- `MQM_PROBE_GRADED=1` (with `MQM_PROBE_GRADED_MIN`): probes restricted to the keys of each weight 2#X + 4#Pi + 3#psi
  before the general probe (the SU(3) recession directions are graded).
- `MQM_PROBE_PRIMES`, `MQM_PROBE_PRIME_BATCH`, `MQM_PROBE_EXACT_MAX`, `MQM_PROBE_TWO_STAGE`, `MQM_PROBE_FMPQ_IMAGES`,
  `MQM_PROBE_DOUBLE_IMAGES`, `MQM_PROBE_ALL_COLUMNS`: the probes' primes, exact images and their arithmetic.
- `MQM_LINEALITY_ALL_BLOCKS`, `MQM_LINEALITY_SERIAL`, `MQM_LINEALITY_FMPQ_CHECK`, `MQM_FRAME_FMPQ`, `MQM_VERIFY_FULL`.
- `MQM_SCAN_EXPORT=1` in a scan: the exact SDP of the scan's reductions written once (`problem_exact.dat-s` and
  `objective_{x,y}.txt`), the input of `svscan.py`.

**Arithmetic**
- `MQM_INVERT_SERIAL`: the serial fallback of the threaded exact inverse (`plan/modinv.h`, `exact::parallel_leaf`).

## Known limit

At SU(3) level 13 the Gram plan stops in `BlockUnits::select` (`plan/units.cpp`) on the open content
`#open0:1,#open1:3,#open2:2,#open3:5,Pi:1,X:3,psi:1`: "reached rank 5 of 7 after 10 products of 8323 parts". Products of
complete factor bases there span 5 of the 7 units the characters count. Levels 10-12 never meet it. L13 was not pursued.

## Irreps that share the quadratic Casimirs

The units isolate a block's irrep by quadratic Casimirs. `BlockUnits::select` (`src/plan/units.cpp`) stops the run if
another irrep of the block's open content has the same Casimir values and occurs in the content. This tree keeps that
stop, and the Gram stages of levels 9-12 finished without meeting it, so no reported SU(3) block is affected. The
closed-value and landed-pair shortcuts of `OpenCoordinates::pure()` (`src/plan/open_coordinates.cpp`) rely on the stop:
do not relax it without separating the irreps. The SU(4) runs met such pairs from level 6 on; the fix, a cubic Casimir,
is described in `SU4_CHANGES.md`.
