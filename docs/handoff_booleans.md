# Booleans: state and how to continue

Goal: `bop::apply(a, b, bop::Operation, fuzzy, bop::Report*)` gives union, intersection, A-B, B-A and XOR on real
STEP parts and hard cases, as accurate and as fast as OCCT. OCCT and SMLib are oracles only, never linked. The code
is a close translation of OCCT BOPAlgo / IntTools into our own types; such files are listed in `NOTICE-OCCT.md`.

## State (2026-12-08)

| measure | value |
|---|---|
| unit suite, from the repo root | 1903 / 1903 with `laika_data` (`FileObj::Read Bunny` needs it) |
| score key (30 booleans) | 28 equal by counts / 28 by geometry / 29 draw correctly (`0` fail; 4 / 4 dual-oracle) |
| score subset (143 judged) | 134 / 131 / 138 (`0` fail; `0` undrawn faces across 9,644 faces; 40 / 40 dual-oracle) |
| score full (2,705 booleans: 2,443 OCCT-consistent + 262 OCCT-broken) | 2,173 equal (`88.9%`) / 193 volume-only / 35 different / 42 fail; 193 equal + 2 volume-only = 195 / 195 (`0` different, `0` fail) where OCCT and SMLib agree |
| brep-bench, 581 cases | 501 pass / 2 built / 78 refused / 0 wrong (501 / 2 / 78 / 0 as-is, 0 workarounds; vs OCCT 465 / 0 / 72 / 36 / 6 / 2) |
| 200 open rows of the full tier (`tests/validation/debug/open_rows.tsv`) | 86 equal / 32 volume-only / 58 different / 24 fail, 0 timeouts |

Across all 439 common passing `brep-bench` cases `laika_cpp` runs at 9.49 ms geomean vs OCCT 10.74 ms (5.32 ms vs OCCT
8.96 ms on the 267 `claude/brep-bench` baseline common cases; 7.03 ms vs OCCT 11.78 ms on `boolean/`). Eighteen entire
`brep-bench` categories are at 100% with `0` wrong (`boolean` 34/34, `chamfer` 41/41, `draft` 15/15, `edit` 52/52,
`feature` 4/4, `fill` 2/2, `geometry` 20/20, `loft` 7/7, `nurbs` 13/13, `offset` 63/63, `parts` 7/7, `primitives` 8/8,
`shell` 51/51, `singular` 12/12, `spline` 7/7, `sweep` 14/14, `tangent` 46/46, `thicken` 24/24), plus 41/41 settled
`fillet` cases and `integration/utah-teapot`.

## Open, by cause

The 24 failures (all 24 where OCCT's reference breaks a volume identity or Monte Carlo check):

| case | rows | first difference |
|---|---|---|
| main_block #box, #rot30x, #rot5z | 8 | OCCT's reference is wrong by Monte Carlo (`|A|=509.957`: `#box` MC `I=160±16, A-B=328±22` vs OCCT `I=182.57, A-B=158.75`; `#rot30x` MC `I=300±20` vs OCCT `I=0, valid=0`; `#rot5z` MC `I=431±20` vs OCCT `I=3.7e-6, valid=0`) |
| stock#rot5z | 3 | stock#rot30x (all 5) and stock#rot5z a-b, b-a pass now; on intersection, union and xor STEP face 45 folds back 0.024 and OCCT breaks `|A|=I+(A-B)` by `-0.00142`, `U=|A|+|B|-I` by `+0.00283`, `X=(A-B)+(B-A)` by `-0.00155` |
| threaded_rod_cutter#rot5z | 5 | OCCT's reference is wrong by Monte Carlo and identities (`|A|=|B|=169.332`, MC `I=154.3±13, A-B=2.45±1.7`; OCCT `I=0, A-B=B-A=169.331, X=169.332`, breaking `X=(A-B)+(B-A)` by `169.33`) |
| bottle_from_brep#rot5z | 5 | OCCT's reference breaks volume identities (`|A|=|B|=6962.954`, OCCT `I=0, A-B=B-A=4171.142, U=X=8342.285`, breaking `|A|=I+(A-B)` by `+2791.81` and `U=|A|+|B|-I` by `-5583.62`) |
| 00290572_chamfer_12#rot5z | 3 | OCCT's reference is wrong by Monte Carlo (`|A|=|B|=8593.110`, MC `I=3634±410, A-B=4437±460`; OCCT `I=0, U=A-B=143.207, B-A=0 valid=0, X=FAIL`) |

- Of the 58 "different" rows, 23 are marked `where=occt` by the judge and 21 more are OCCT reference bugs by Monte
  Carlo or identities: `sample_round#rot30x` (4), `Pump_TopCover#rot30x` (5), `elem16_self` (5), `elem04_self` (1),
  `00015160_chamfer_12#sph` (1), `doorlatch#sph` (2), `00290572_chamfer_12#cyl` (3). All 14 remaining rows
  (`16P-03303`, `elem00_*`) match topology and internal identities within `1e-9` but miss `gap` with unmeasured
  `occt_closure`.
- `TreatVerticesEE`, `PostTreatFF` (transverse section-section crossings with `IsValidPointForFaces`, section T-junctions, and coincident section unification), and `PutSEInOtherFaces` are translated in `src/bop_filler.cpp` (full recursive original-edge re-splitting inside `PostTreatFF` remains omitted where new vertices would fall on frozen boundary blocks).
- amacchina000#rot5z equals OCCT now, but neither is exact: the two domes differ by up to 0.0212 and both kernels
  call them the same face.
- OCCT's reference is wrong (Monte Carlo): main_block, sample_round#rot30x, threaded_rod_cutter#rot5z,
  chamfer_12#rot5z, elem16_self, Pump_TopCover#rot30x. The judge skips identities for main_block and elem04_self.
- On the full 2,705-boolean tier (`2,443` OCCT-consistent rows), all 35 `where=N` "different" rows are the exact 35
  listed above (`21` provable OCCT reference bugs by Monte Carlo/identities + `14` unmeasured `occt_closure` rows on
  `16P-03303` and `elem00_*`). Of the 42 `where=N` `fail` rows, 8 are `main_block` (OCCT wrong by Monte Carlo) and 34
  are conservative `Report::failure` / 60 s timeout refusals on 7 heavy rotated/self cases:
  `ea0000006997revit#rot5z` (5), `260012#rot5z` (4 timeouts), `NC_DRIVE#rot5z` (5),
  `mt_jaw_half_finish-mach-bup#rot30x` (5), `elem09_self` (5), `elem14_self` (5), `elem15_self` (5).
- Constructors exist: `brep_sweep` (face, fill, extrude, revolve, loft, skin with hole rings, cylindrical/conical
  spiral, along on lines/arcs/helices/splines with mitered or round corners and optional round caps, slide, turn,
  screw, extrude_to, revolve_to: 14/14 `sweep`, 7/7 `loft`, 2/2 `fill`), `brep_chamfer` (41/41 `chamfer`),
  `brep_draft` (planes and cylinders, including convex and non-convex closing planar drafts: 15/15 `draft`),
  `brep_fillet` / `brep_blend` (rolling ball, constant or running radius, tangent chains, swallowed narrow strips,
  ball corners between planes, square planar/cylindrical rims, all-edges convex polyhedra with split vertices and
  curved convex solids: 41/41 settled `fillet`), `brep_tweak` (faces replaced, moved with slabbed-collision fallback,
  rigidly transformed with carried fillets, or deleted with De Morgan surface-extension closing: 52/52 `edit`),
  `BRep::offset` / `brep_hollow` / `brep_thicken` / `brep_near` (topology-changing solid offset, hollowing, and
  single/multi-face sharp or rounded sheet thickening: 63/63 `offset`, 51/51 `shell`, 24/24 `thicken`).
  Missing: 2 unsettled `fillet/*` cases (`bezier-dome-one-edge`, `vane-on-a-spherical-crown`), `integration/benchy`
  (1,385-face reference reconstruction), and non-planar solid-motion canal/envelope `swept/*` (67), `cnc/*` (5), and
  solid-sweep `scale/*` (3) cases.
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
