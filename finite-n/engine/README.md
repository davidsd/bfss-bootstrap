# The engine

It builds the bootstrap SDP of a matrix quantum mechanics model at finite N and solves it: the gauge- and
SO(9)-invariant operators (keys), the relations between them (rows), the Gram matrix, the presolve and the solve. A model is
a data file in `models/` (`docs/MODEL_FORMAT.md`); inputs and outputs are described in `docs/FILE_FORMATS.md`. The runs of
the paper use `models/bfss.model` and the driver `tests/unit/units/gram_bench.cpp`.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

It needs CMake 3.28 or newer, pkg-config, a C++ compiler, FLINT, GMP, MPFR and, on Linux, OpenSSL's libcrypto. The x86
Release flags are `-march=skylake`; change them in `CMakeLists.txt` for an older CPU. The solve step calls SDPA-DD
(`sdpa_dd`), which is not part of this folder. An example, the lower edge of x2 for SU(2) at level 9:

```sh
export MQM_SOLVE_BINARY=/path/to/sdpa_dd MQM_SOLVE_PROBE_BINARY=/path/to/sdpa_dd
MQM_GRAM_STEP=1 MQM_PREPARE=x2:min MQM_SOLVE=1 MQM_PROBE_GRADED=1 MQM_PROBE_PRIMES=80 \
  build/tests/unit/units/gram_bench bfss N=2 9 8 vacuum
```

The arguments are the model, N, the level, the number of threads and the state. It gives 0.275480747191. Set both variables:
the presolve's probes use the second one, and without them the driver looks for `$HOME/.local/bin/sdpa_dd`.

`ctest` in `build/` runs the unit and design tests: 74 of 82 passed on Linux. Of the other eight, three are style
checks of the source tree, one was stopped at a time limit, one lacks table rows for five models, one does not compile, and
one fails a peak-memory check. The last, `open_projector`, passes for BFSS and fails for the model `sym_qm_d3` at level 6; the cause is not known, and no
reported number uses that model. Comments in the source point to design documents (`DESIGN.md`, `GRAM.md` and others)
that are not included.

## Where it comes from

The engine was extended separately for the SU(2), SU(3) and SU(4) runs. The three lines of changes are recorded in `changes/SU2_CHANGES.md`, `SU3_CHANGES.md` and `SU4_CHANGES.md`. This copy (build n55,
2026-12-25) is the SU(4) line, which contains the SU(3) one, with the two cut options of the SU(2) runs added.

## Which build gave which reported number

| numbers | build | repeated with this copy |
|---|---|---|
| SU(2), levels 4-13 | SU(2) builds up to `e12` | levels 8, 9, 10 and 12: both x2 edges agree to all 12 digits |
| SU(2), levels 14 and 15 | SU(2) builds up to `e12` | level 14: the ranks of the relations agree (5,699; 5,695 with the cut) |
| SU(2), level 16 | the SU(2) tree of `changes/su2_level16.patch` | no: this copy stops there on purpose (below) |
| SU(3), levels 9-12 | the SU(3) tree | level 9: x2 min agrees to all 12 digits |
| SU(4), levels 4-11 | n26 | levels 6, 8 and 9: x2 min agrees to all 12 digits |

The level-14 test read cached SU(2) data through a test build that differs from this copy only in accepting the older file
format.

## The stop at SU(2) level 16

A Gram block belongs to one irrep. If another irrep that occurs in the same content has the same values of all the Casimirs
the engine uses, the engine cannot separate the two. This copy then stops and names both irreps. It happens at SU(2) level 16
for the Spin(9) irreps (0 2 0 2) with (1 0 0 4), and (1 2 1 0) with (4 0 0 2), which share the quadratic Casimir
(`changes/equal_casimir_pairs.txt` lists such pairs by group and level). It did
not happen in the other SU(2) runs, in SU(3) levels 9-12 or in SU(4) levels 4-11. (The SU(3) curves of levels 4-10 in the
figure come from an older engine, which is not covered by this statement.)

The SU(2) level-16 runs used a tree that let such pairs through, so the affected blocks could be wrong. The reported
level-16 results leave those blocks out, which gives a valid relaxation (`../su2_bfss/README.md`). To rebuild that tree:

```sh
patch -p1 < changes/su2_level16.patch      # in a copy of this folder
```

A separating operator for these pairs, for example the quartic Casimir of SO(9), would remove the stop. It is not
implemented.

## Options of the cut

- `MQM_VALLEY=999,20,22` with `MQM_VALLEY_ALL_SIDES=1`: the multiplier cut of SU(2) levels 14-16. It keeps the relations of
  Q multipliers with 2g < 20 and of H multipliers with 2g < 22, g = #X + #Pi/2.
- `MQM_GRAM_SKIP_GROWTH2=20`: no Gram rows for operators with 4 #X + 2 #Pi >= 20 (part of SU(2) level 16).

Tested in this copy at SU(2) level 12. Not tested: the cut together with a projected Gram (`MQM_GRAM_PROJECT`), with Gram
batches, or with cooperating processes.
