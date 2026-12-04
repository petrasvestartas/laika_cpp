# Booleans: state and how to continue

Goal: `bop::apply(a, b, bop::Operation, fuzzy, bop::Report*)` gives union, intersection, A-B, B-A and XOR on real
STEP parts and hard cases, as accurate and as fast as OCCT. OCCT and SMLib are oracles only, never linked. The code
is a close translation of OCCT BOPAlgo / IntTools into our own types; such files are listed in `NOTICE-OCCT.md`.

## State (f9d9c99, 2026-12-04)

| measure | value |
|---|---|
| unit suite, from the repo root | 1842 / 1843 (`FileObj::Read Bunny` needs `laika_data`) |
| score key (30 booleans) | 28 equal by counts / 28 by geometry / 29 draw correctly |
| score subset (143 judged) | 134 / 131 / 138 |
| brep-bench, 581 cases | 208 pass / 373 refused / 0 wrong / 0 timeout |
| 200 open rows of the full tier (`tests/validation/debug/open_rows.tsv`) | 50 equal / 28 volume-only / 60 different / 62 fail, 0 timeouts; 41 set apart (OCCT breaks a volume identity) |

The full tier has not been rerun since these fixes. Real parts run about 3 times slower than OCCT (median).

## Open, by cause

- main_block #box, #rot5z, #rot30x: PutEFPavesOnCurve is not translated (unused EF vertices of a face pair put on
  the section; OCCT's vertices are 0.066 to 0.078 wide, ours 0.04 to 0.06). 74 odd edges.
- fillet_17#rot5z, four operations: OCCT splits AE27/BE27 in 9 at the ends of the coincident stretch, ours in 4.
- screw_driver1 #rot5z, #rot30x: 4 fewer edges. cylinder600bore#rot5z: extra faces, micro-curves.
  dripmanifold#rot30x a-b: a vertex missing.
- linkrods#rot5z: 33 odd edges, classification conflicts. fillet_11#rot30x b-a, xor: not analysed.
- stock #rot30x, #rot5z: pleated faces from the STEP reader's pcurves.
- amacchina000#rot5z xor: returns a valid solid of volume 471.57 that is probably wrong (two domes tangent all
  over, the gap integrates to about 1300); a-b and b-a fail SolidInsideOut. It must be fixed or flagged.
- OCCT's reference is wrong (Monte Carlo): sample_round#rot30x, threaded_rod_cutter#rot5z, chamfer_12#rot5z,
  elem16_self.
- No unit test of their own: `coincident_part`, `on_parts`, same domain with edge tolerances, `cover_crossings`,
  the 2x vertex tolerance in `WireOpenUV`.
- Constructors (`brep_sweep`: face, extrude, revolve, loft, skin, along, slide, turn) exist. Missing: chamfer (40
  cases), draft (14), fillet (43), screw sweep, helix and spline paths, extrude or revolve up to a face, moving
  faces (52); about 60 are `BRep::offset` / `BRep::hollow` declines. `turn` often fails in the union of its pieces.
- `brep_check` reports thin curved solids as SolidInsideOut (a half disc revolved 140 degrees far from the axis);
  `brep_make::checked` and `brep_sew::solid` measure exactly before believing it. The fix belongs in `brep_check`.
- Later: healing at read as one step, the native interface without NURBS conversion (speed), history, removal of
  the old `brep_boolean` pipeline, proto, the Python and Rust ports.

## Method

For a failing row: dump OCCT's BOPDS_DS beside ours, find the first stage that differs (VV, VE, EE, VF, EF, FF,
paves, common blocks, face info, builder face, builder solid), reduce it to a unit test, translate the OCCT step
that is missing. No per-case branches, `brep_check` is not loosened, no test is skipped. A result that cannot be
trusted sets `Report::failure`; a wrong solid is never returned silently. When OCCT's volumes break an identity
(U = I + (A-B) + (B-A), |A| = I + (A-B), |B| = I + (B-A), U = |A| + |B| - I, X = (A-B) + (B-A)) or a Monte Carlo
count, the reference is wrong: say so and go on.

Tools in `tests/validation/debug/` (compile the `.cpp` like `score/link.sh` does `score_drv.cpp`, into `$TOOLS`):

| file | does |
|---|---|
| `dsd.cpp`, `occt_ds2.py`, `dscmp2.py` | our filled DS, OCCT's, and their difference |
| `one.cpp` | one boolean of one case with its report |
| `ffp.cpp` | the sections of one face pair |
| `chk.cpp` | `brep_check` and classification of a shape |
| `mc.py` | Monte Carlo volume with OCCT's classifier on the operands |
| `occt_pieces.py`, `occt_bool.py` | OCCT's pieces and result |
| `case.sh <tool> <case>` | runs a tool with the case's operands from `cases.tsv` |
| `rr.sh <out> <rows.tsv> [timeout]` | reruns and judges a set of rows |

## Setting up from nothing

1. Build: Release, Ninja, `ninja -j3 point_minitest` on a 4 core / 15 GB machine; run the suite from the repo root.
2. Oracle: a venv with `cadquery-ocp` 8.0.1 (`SCORE_PY`); OCCT source for reading from github.com/Open-Cascade-SAS/OCCT.
3. Score data: copy `tests/validation/score/data/*.tsv` into a directory (`SCORE_DATA`), `stepfix_operands.tsv` to
   `$SCORE_DATA/../stepfix/operands.tsv`. `cases.tsv` names STEP files under
   `/home/user/session_data/brep_boolean_bench`, which is `laika_data/brep_boolean_bench`: put it there or rewrite
   the paths, and replace `$COMPLEX` in `cases.tsv` by the full path of `tests/validation/score/data/complex`
   (OCCT-format operands of the hard cases). `geo/` (OCCT's result shapes, 198 MB, for "equal by geometry") is not in the repo: `occt_ref.py`
   writes it again.
4. brep-bench: clone github.com/bmander/brep-bench and fetch its board; see `tests/validation/brepbench/README.md`.
   Nothing is submitted to the public board without the owner's word.
5. Pictures: `laika_viewer` in github.com/petrasvestartas/laika; ours on top, OCCT below, differences in red.

## Gate before every commit

```
timeout 60m build/point_minitest | grep -E 'FAIL|passed'
timeout 15m bash tests/validation/score/score.sh build <out> key bop --jobs 2
timeout 40m bash tests/validation/score/score.sh build <out> subset bop --jobs 2
timeout 50m bash tests/validation/brepbench/run.sh build <brep-bench clone> <board.json> <out>
bash tests/validation/debug/rr.sh <out> tests/validation/debug/open_rows.tsv
```

No number may go down and no open row may get worse. `brepbench/run.sh` rewrites `results.{md,tsv}`: restore them
when only timings changed. A push is done when CI is green on Linux, macOS and Windows.

## Rules

- Commits by the repository owner only: no AI author, co-author or trailer. Stage named paths, never `git add -A`.
- Least code, least comments, no file headers, no `#include "tolerance.h"` in production code.
- One heavy command at a time, always under `timeout`.
- Report what a run showed, with the unresolved cases; geometry counts, not only vertex and edge numbers.
