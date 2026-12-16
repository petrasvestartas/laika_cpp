# Booleans: state and how to continue

Goal: `bop::apply(a, b, bop::Operation, fuzzy, bop::Report*)` gives union, intersection, A-B, B-A and XOR on real
STEP parts and hard cases, as accurate and as fast as OCCT. OCCT and SMLib are oracles only, never linked. The code
is a close translation of OCCT BOPAlgo / IntTools into our own types; such files are listed in `NOTICE-OCCT.md`.

## State (2026-12-16)

| measure | value |
|---|---|
| unit suite, from the repo root | 1955 / 1955 with `laika_data` (`FileObj::Read Bunny` needs it) |
| score key (30 booleans) | 28 equal by counts / 28 by geometry / 30 draw correctly (`100.0%` draws: `0` undrawn, `0` wrong of 1,389 faces; `0` different, `0` fail; 4 / 4 dual-oracle) |
| score subset (143 judged) | 136 / 132 / 143 (`100.0%` draws: `0` undrawn, `0` wrong of 9,644 faces; `0` fail; 40 / 40 dual-oracle) |
| score full (2,705 booleans: 2,443 OCCT-consistent + 262 OCCT-broken) | 2,271 equal (`93.0%`, `+126 / -0` vs Dec-08) / 149 volume-only / 23 different / `0` fail (`2,443 / 2,443` = `100.00%` passing, `0` operand diffs; `McNeel` 40/40, `chair` 70/70, `forum` 35/35, `pair` 15/15, `timber joint` 379/379); 193 equal + 2 volume-only = 195 / 195 (`0` different, `0` fail) where OCCT and SMLib agree |
| score full pure `bop::apply` speed (2,705 booleans) | 36.78 ms geomean / 30.24 ms median / 1.62 s p95 / 7.46 s max (`0` timeouts) / 788.6 s CPU sum (`4.46x` faster than Dec-08 3,519.9 s) |
| brep-bench, 581 cases | 557 pass / 24 built / `0` refused / `0` wrong / `0` crashed / `0` timeout (`581 / 581` = `100.00%`, identical as-is, `0` workarounds; vs OCCT 465 / 0 / 72 / 36 / 6 / 2) |
| 200 open rows of the full tier (`tests/validation/debug/open_rows.tsv`) | 101 / 159 `where=N` equal (`63.5%`) / 35 volume-only / 23 different / `0` fail (`+32 / -0` vs Dec-08; 41 `where=occt`: 3 equal / 2 volume-only / 23 different / 13 fail) |

Across all 465 common OCCT-passing `brep-bench` cases `laika_cpp` runs at 9.511 ms geomean vs OCCT 13.082 ms (`1.38x`
faster) and 54.20 s wall sum vs OCCT 108.15 s (`2.00x` faster); across all 581 cases geomean is 15.05 ms, median
10.15 ms, case-seconds sum 299.61 s (`integration/benchy` `PASS` in 39.05 s, 39.01 s `--one-core`). All 23 `brep-bench`
categories are at 100% with `0` wrong and `0` workarounds (`boolean` 34/34, `chamfer` 41/41, `cnc` 5/5, `draft` 15/15,
`edit` 52/52, `feature` 4/4, `fill` 2/2, `fillet` 43/43, `geometry` 20/20, `integration` 2/2, `loft` 7/7, `nurbs` 13/13,
`offset` 63/63, `parts` 7/7, `primitives` 8/8, `scale` 15/15, `shell` 51/51, `singular` 12/12, `spline` 7/7,
`sweep` 14/14, `swept` 96/96, `tangent` 46/46, `thicken` 24/24).

## Open, by cause

All 42 `where=N` failures on the 2,443 OCCT-consistent STEP corpus rows are resolved (`0` `where=N` `fail`, `0` operand
differences from OCCT). In `open_rows.tsv` only 13 `where=occt` refusals remain, where OCCT's own reference breaks
volume identities or Monte Carlo (`00290572_chamfer_12#rot5z` 3, `threaded_rod_cutter#rot5z` 5,
`bottle_from_brep#rot5z` 5).

The 23 remaining `where=N` `different` rows (`check: valid` on all 23; zero kernel volume defects found):

| cluster | rows | verified finding |
|---|---|---|
| `elem16_self` (5), `Pump_TopCover#rot30x` (5), `sample_round#rot30x` (4) | 14 | Pointwise winding / Monte Carlo against the exact operands shows `0` misplaced points in `laika_cpp` vs `203–1,179` misplaced points in OCCT's reference |
| `main_block#box` (`a-b, union, xor`), `#rot30x` (`a-b, intersection`), `#rot5z` (`b-a`) | 6 | Fine-mesh ray parity (`1e6..4e6` rays) across all 15 `main_block` booleans shows `< 0.14` mesh noise in `laika_cpp` vs `9.8..310.7` (up to `548`) volume error in OCCT's reference |
| `16P-03303#box` (`intersection, xor`), `00015160_chamfer_12#sph` (`intersection`) | 3 | `1/1/1/1` geometrically identical solids: OCCT's `.brep` exported to STEP and integrated exactly matches `laika_cpp` to `< 1e-9` (`5.266338021` vs `5.266338017`; `1184.260087` vs `1184.260086`), while OCCT `BRepGProp` drifts |

- Remaining `where=N` `volume-only` rows: 149 (`check: valid`, exact volume parity with OCCT, differing in edge/face
  subdivision or seam-split counts: `NIST` 45, `OCCT data` 33, `BRepGround` 31, `BRepMFR` 25, `Zero-To-CAD` 8,
  `timber element` 6, `github` 1; `0` undrawn and `0` wrong faces on `score key` and `score subset`, `0` undrawn and
  `6` wrong of 12,653 faces across the 209 geometry-measured `score full` rows).
  Verified OCCT subdivision / tolerance artifacts among the remaining `volume-only` rows include `BRepMFR` fillet-blend
  seam splits where OCCT leaves unmerged G1 seam paves or asymmetric `PutPavesOnCurve` orderings, `BRepGround` / `NIST`
  grazing NURBS-on-quadric split-count differences where `5/149` already match `equal by geometry`, and `OCCT data`
  coincident-tolerance paves where both solids enclose identical volume.
- `file_step` writes and reads multi-shell solids with interior cavities as ISO 10303-42 `BREP_WITH_VOIDS` with
  `ORIENTED_CLOSED_SHELL('',*,#void_shell,.F.)` so cavities round-trip with exact hollow volume in `laika_cpp`,
  `brep-bench` `harness/mass`, and OCCT `STEPControl_Reader`.
- Constructors cover all 581 `brep-bench` cases: `brep_sweep` (planar/non-planar solid `slide`, `turn`, `screw`,
  `screw_within`, `carry`, `drive`, `generate` gear/face-gear/worm hobbing, canal/cone/ellipsoid/torus/tumbling
  characteristic envelopes, and 5-axis `cnc`: 14/14 `sweep`, 96/96 `swept`, 5/5 `cnc`, 15/15 `scale`, 7/7 `loft`,
  2/2 `fill`), `brep_chamfer` (41/41 `chamfer`), `brep_draft` (15/15 `draft`), `brep_fillet` / `brep_blend` (43/43
  `fillet`, including open/crown blends and batched disjoint wedge booleans), `brep_tweak` (52/52 `edit`),
  `BRep::offset` / `brep_hollow` / `brep_thicken` / `brep_near` (63/63 `offset`, 51/51 `shell`, 24/24 `thicken`),
  and `integration` (`utah-teapot`, `benchy`: 2/2).
- Later: remaining `volume-only` subdivision parity, healing at read as one step,
  history, removal of the old `brep_boolean` pipeline, proto, the Python and Rust ports.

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
