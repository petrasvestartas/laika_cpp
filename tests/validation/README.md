# Validation: laika_cpp booleans against other kernels

Two measurements, both linked against an existing build (`ninja point_minitest`; nothing is rebuilt) and both
leaving `src/` alone. Run them one at a time, at `--jobs 2`.

| | what | baseline (2026-12-03, main 3f7159d) |
|---|---|---|
| `score/` | `bop::apply` on real STEP parts, each result compared with OCCT's | key 28 / 28 / 29 of 30, subset 134 / 131 / 138 of 145 |
| `brepbench/` | [brep-bench](https://github.com/bmander/brep-bench): solids graded against closed-form volume and area | 146 pass of 221 built (581 cases) |

The scoreboard equals session_cpp 07827941 row for row; brep-bench stood at 114 pass, 6 wrong (25 as-is) there and on main 3f7159d.

## Data

Nothing here holds a machine path; the scripts take these as arguments or from the environment. Current values:

```
W=/tmp/claude-0/-home-user-wood-research/8b288b7c-72c4-56e2-9565-a39939e050f9/scratchpad
H=/tmp/claude-0/-home-user/8b288b7c-72c4-56e2-9565-a39939e050f9/scratchpad
export SCORE_DATA=$W/score                   # cases.tsv, ref.tsv, occt_operands.tsv, geo/ (OCCT's result shapes), smlib_ref.tsv
export SCORE_PY=$H/ocp/venv/bin/python       # a python with OCP (cadquery-ocp, OCCT 8.0.1)
BB_CLONE=$H/brepbench/repo  BB_BOARD=$H/brepbench/board.json
```

`cases.tsv` names its STEP files by absolute path, under `/home/user/session_data/brep_boolean_bench`. That corpus is
`laika_data/brep_boolean_bench` (the submodule, af6e9af): the 162 paths are the same and only `MANIFEST.md`,
`RESULTS.md` and files under `tools/` differ in content. The submodule need not be initialised for either measurement;
without it the unit suite fails `FileObj::Read Bunny` (1816 / 1817).

Only for rebuilding `$SCORE_DATA` from nothing (`prep.py`, run by `score.sh` when `ref.tsv` is missing):
`SCORE_BENCH=/home/user/session_data/brep_boolean_bench`, `SCORE_STEPFIX=$W/stepfix/operands.tsv`,
`SCORE_CX=$H/stepfix/cx/run/cases.tsv`, `SCORE_CX_OCCT=/home/user/wood_research/docs/validation/complex_bench/raw/raw_occt.txt`,
`SCORE_CX_ROOT=$W`. `judge.py` reads `$SCORE_STEPFIX`, by default `$SCORE_DATA/../stepfix/operands.tsv`.
Pictures: `SCORE_NODE_MODULES=$W/shots/node_modules` (`pics.py`), `VIEWER_DIST`, `PANEL_PB` (`viewer_pics.py`);
second oracle: `SMLIB_DRV` (`smlib_ref.py`, built by `smlib_build.sh`).

## score: the scoreboard against OCCT

```
bash score/score.sh <build dir> <out dir> key|subset|full bop [--jobs 2] [--timeout s] [--prev <run dir>] [--pics n]
```

`key` (`key.tsv`, 30 booleans, 20 s each, about 1.5 min), `subset` (`subset.tsv`, 150 booleans, 60 s each, about
10 min), `full` (every boolean of `cases.tsv`, 180 s each, hours). `bop` is the entry (`bop::apply`); `old` is
`brep_boolean`. `link.sh` links `score_drv.cpp` against the build, `run.py` runs one process per boolean (a rerun of
the same out dir resumes), `geo.py` compares each result's geometry with OCCT's stored shape, `judge.py` prints the
summary and writes `judged.tsv`; `--prev` lists what changed against an earlier run. It also writes
`operand_volumes.tsv`, the parts whose volume as measured in this run differs from OCCT's (the verdict on operands is
stepfix's, made once), and with `--prev` `operands_moved.tsv`, the parts whose measured volume moved. `pick_key.py` and
`pick_subset.py` chose the tiers once; `occt_ref.py` and `smlib_ref.py` made the references.

Every STEP operand in `cases.tsv` names its shell (`step=<path>#<i>`). Without the index the driver takes the shell of
largest volume, and refuses a file that holds equal copies of it: the reference was made on one of them.

The three numbers, of the booleans where OCCT gives a valid result and our operands match OCCT's (30 of 30, 143 of 150).
The rest is listed *apart*; so is every boolean of a case whose OCCT union is empty or whose OCCT volumes break
∪ = ∩ + (A−B) + (B−A), |A| = ∩ + (A−B), |B| = ∩ + (B−A), ∪ = |A| + |B| − ∩ or xor = (A−B) + (B−A) by over 1e-4
relative (|A|, |B| OCCT's operand volumes), counted per identity in the summary:

- **equal by counts**: valid, the same face, edge and vertex counts as OCCT, volume within 1e-6 relative (or the
  operands' own difference from OCCT's). Short of that: *volume-only* (volume agrees, counts or validity do not),
  *different* (volume does not), *fail* (no result).
- **equal by geometry**: as well, every vertex, edge and face area agrees with OCCT's within the tolerances the two
  results carry.
- **draws correctly**: the mesher gives every face of the result triangles of the right area.

| tier | equal by counts | equal by geometry | draws correctly | not equal |
|---|---|---|---|---|
| key | 28 / 30 | 28 / 30 | 29 / 30 | volume-only 2 |
| subset | 134 / 143 | 131 / 143 | 138 / 143 | volume-only 8, different 1 |

`score/baseline/` holds the summaries and `judged.tsv` of these two runs; the not-equal rows are the work list.

## brepbench: the brep-bench runner

```
bash brepbench/run.sh <build dir> <brep-bench clone> <board.json> <out dir>
```

About 4 min. `build.sh` links `bb_laika.cpp`, the runner holding every case (`bb_laika CASE OUT.stl [OUT.step]`,
`--list`); `setup_harness.py` adds the kernel to a copy of the clone (the clone is read, never run from or written);
the copy's `harness/run.py` runs all 581 cases twice and `report.py` writes `results.md` and `results.tsv` here, with
OCCT's and SMLib's outcomes from the board. The harness measures the STEP file the runner writes and grades it
against the case's closed-form volume and area at 1e-6 relative:

- **pass** / **wrong**: the measured solid has, or has not, that volume and area (open faces count as wrong).
- **refused**: no answer, with the reason: the runner does not build the case (no sweep, fillet, revolve…), or the
  kernel declined: an empty result, `BRep::offset` / `hollow` / `brep_thicken::face` throwing, or
  `bop::Report::failure` set.
- **timeout**: over 60 s. **crashed**: the runner died.

The two gradings differ in the last kind of refusal: by default a result that bop itself reports as failed is
refused; **as-is** (`BB_AS_IS=1`, the first runner's behaviour) writes it as the answer.

| cases | n | laika_cpp pass / refused / wrong / timeout | as-is | OCCT pass | SMLib pass |
|---|---|---|---|---|---|
| the first runner's (primitives, booleans) | 111 | 111 / 0 / 0 / 0 | 111 / 0 / 0 / 0 | 105 | 50 |
| built now | 221 | 146 / 75 / 0 / 0 | 146 / 75 / 0 / 0 | 180 | 50 |
| all | 581 | 146 / 435 / 0 / 0 | 146 / 435 / 0 / 0 | 432 | 85 |

No result is wrong and bop flags none, so the two gradings agree. On main 3f7159d the 111 stood at 81 / 24 / 6 / 0
(83 / 3 / 25 / 0 as-is): tangent contact, sections through a pole or an apex and shallow crossings, since fixed in
`src/bop_filler.cpp`, `bop_ff.cpp`, `bop.cpp` and `bop_builder_solid.cpp` (minitests `BRep BOP`); `offset/box-grown` and
`offset/tetrahedron-grown` ran over 60 s in `brep_offset_join.cpp` and take 25 s and 11 s.

Added to the first runner's 111: offset 43 (7 pass, 36 declined by the kernel), shell 43 (7 pass, 36
declined), thicken 11 (8 pass, 3 declined), NURBS faces 6 (6 pass: four blocks under a Bézier or B-spline patch,
two saddle drums), quadrics by scaling a primitive 5 (5 pass), one chamfer and one draft built from cones (2 pass).
`results.md` lists every built case with the kernel's reason.

How the runner builds what the kernel has no constructor for:

- a face of a solid, by a point on it (`face_through`), for `hollow`'s openings and as the one-face sheet
  `brep_thicken::face` takes; sheets of several faces are refused;
- a closed cavity as the solid less `offset(-t)` of itself: `hollow` with no opening returns the inner body alone;
- a block under a NURBS patch with BRep's low-level builders (`under_patch`: the patch as the top face, four walls,
  a floor), for non-rational patches that are graphs over a rectangle;
- no choice of join: `offset` and `hollow` are called the same for a case's rounded and sharp variants.

Pictures (`VIEWER_DIST`, `PANEL_PB`, `NODE_PATH` with Playwright): `python3 brepbench/bb_shots.py <build dir> <clone> brepbench/results.tsv
<out dir> [--occt $SCORE_PY] [--only case,...]` builds `bb_shots.cpp` (a hooked `bb_laika.cpp`) and writes per case inputs | result,
OCCT's below, with `index.md` and `contact_sheet.png`: the wrong and timed-out cases worst first, or the `--only` cases in that order.
