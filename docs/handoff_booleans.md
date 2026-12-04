# Booleans: state and how to continue

Goal: `bop::apply(a, b, bop::Operation, fuzzy, bop::Report*)` gives union, intersection, A-B, B-A and XOR on real
STEP parts and hard cases, as accurate and as fast as OCCT. OCCT and SMLib are oracles only, never linked. The code
is a close translation of OCCT BOPAlgo / IntTools into our own types; such files are listed in `NOTICE-OCCT.md`.

## State (2026-12-04, after 9aa4fea)

| measure | value |
|---|---|
| unit suite, from the repo root | all but `FileObj::Read Bunny`, which needs `laika_data` |
| score key (30 booleans) | 28 equal by counts / 28 by geometry / 29 draw correctly |
| score subset (143 judged) | 134 / 131 / 138 |
| brep-bench, 581 cases | 301 pass / 280 refused / 0 wrong (last run, after chamfer, draft and fillet; not rerun after the merge with the boolean step) |
| 200 open rows of the full tier (`tests/validation/debug/open_rows.tsv`) | 69 equal / 31 volume-only / 59 different / 41 fail, 0 timeouts |

The full tier has not been rerun since these fixes. Real parts run about 3 times slower than OCCT (median).

## Open, by cause

The 41 failures:

| case | rows | first difference |
|---|---|---|
| main_block #box, #rot30x, #rot5z | 8 | OCCT's reference is wrong by Monte Carlo. First DS difference for #box is EF: TreatNewVertices fuses 9 EF vertices into one of tolerance 1.23, ours keeps them apart |
| stock #rot30x, #rot5z | 10 | the file's face 45 folds back 0.024 along its boundary; our reader reports pcurve deviation as edge tolerance (0.0248), OCCT keeps 9.7e-6 measured at 23 control points; a spurious EE vertex and three FF pairs without a block follow. Tolerance alone does not fix it |
| linkrods#rot5z | 5 | reader gives BE99 tolerance 3.837e-5, OCCT 3.47e-5, so an EE vertex where OCCT has none; then FF AF34 x BF33 has 8 fragments against OCCT's 2 curves |
| threaded_rod_cutter#rot5z, bottle_from_brep#rot5z | 10 | OCCT's reference fails or is inconsistent; not investigated |
| 00290572_chamfer_12#rot5z | 3 | STEP vertex 3.05 from its edge curve; our VV ball 5.68 against OCCT's 4.37 swallows 11 more vertices |
| joint34_rot | 3 | AE24/BE76 split 3 against 2, AF30 has an extra In block; cause not found |
| 00042148_fillet_11#rot30x | 2 | SolidInsideOut on a sane input; cause not found |

- The 59 "different" rows are not investigated; in 23 OCCT's reference fails or is inconsistent. The rest: 16P-03303,
  sample_round, doorlatch, 00015160_chamfer_12#sph, fillet_10#rot30x, 00290572_chamfer_12#cyl, Pump_TopCover, elem
  cases, cylinder600bore#rot5z, dripmanifold#rot30x.
- OCCT steps known to differ and not translated: IntTools_EdgeEdge::ComputeLineLine (two straight edges are coincident
  only when both ends of one lie on the other's line; two 0.16 boxes with tolerance 5e-4, one turned 1.5 degrees and
  lifted 2e-4, fail all four operations with us); IntTools_Context::IsVertexOnLine limits in PutPaveOnCurve;
  `make_in_blocks` wants the exact middle sample inside the face; `tolerant_ef` adds a pave where OCCT's MakeType
  absorbs it; `ef_point` lacks CheckFacePaves.
- amacchina000#rot5z equals OCCT now, but neither is exact: the two domes differ by up to 0.0212 and both kernels
  call them the same face.
- OCCT's reference is wrong (Monte Carlo): main_block, sample_round#rot30x, threaded_rod_cutter#rot5z,
  chamfer_12#rot5z, elem16_self. The judge skips identities for main_block.
- No unit test of their own: `coincident_part`, the IsCoincident stretch rule and pave rule of `tolerant_ef`.
- Constructors exist: `brep_sweep` (face, extrude, revolve, loft, skin, along, slide, turn), `brep_chamfer`,
  `brep_draft` (planes and cylinders), `brep_fillet` / `brep_blend` (rolling ball, constant or running radius, tangent
  chains, ball corners between planes), `brep_tweak` (faces replaced or moved, topology kept). The last three commits
  (1eea483, 0907d11, b609aa0) were cut off by a usage limit and are not reviewed: run the suite and the bench first.
  Missing: screw sweep, helix and spline paths, extrude or revolve up to a face, most `edit/*` cases; about 60 are
  `BRep::offset` / `BRep::hollow` declines. `turn` often fails in the union of its pieces.
- `brep_check` reports thin curved solids as SolidInsideOut (a half disc revolved 140 degrees far from the axis);
  `brep_make::checked` and `brep_sew::solid` measure exactly before believing it. The fix belongs in `brep_check`.
- Later: healing at read as one step, the native interface without NURBS conversion (speed), history, removal of
  the old `brep_boolean` pipeline, proto, the Python and Rust ports.

## Unfinished work

Branch `claude/brep-bench-wip` holds the next boolean step, cut off by a usage limit and not verified: edits to
`src/brep_check.{h,cpp}` and `src/file_step.cpp` (STEP edge tolerances as OCCT measures them, toward stock and
linkrods). Review, finish and gate it before taking it.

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
