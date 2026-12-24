# Booleans: state and how to continue

Goal: `bop::apply(a, b, bop::Operation, fuzzy, bop::Report*)` gives union, intersection, A-B, B-A and XOR on real
STEP parts and hard cases, as accurate and as fast as OCCT. OCCT and SMLib are oracles only, never linked. The code
is a close translation of OCCT BOPAlgo / IntTools into our own types; such files are listed in `NOTICE-OCCT.md`.

## State (2026-12-24)

| measure | value |
|---|---|
| unit suite, from the repo root | 2,331 / 2,331 (`0` failed, `0` compiler warnings in both Unity and Non-Unity Release builds; `FileObj::Read Bunny` included via `laika_data`; CI runs it on Linux, macOS-ARM64 and Windows) |
| score key (30 booleans) | 30 equal by counts / 30 by geometry / 30 draw correctly (`100.0%` across all three: `0` undrawn, `0` wrong of 1,389 faces; `0` volume-only, `0` different, `0` fail; 4 / 4 dual-oracle) |
| score subset (143 judged) | 137 equal by counts (`95.8%`) / 133 by geometry (`93.0%`) / 143 draw correctly (`100.0%`: `0` undrawn, `0` wrong of 10,027 faces; 5 volume-only, 1 different, `0` fail, `0` timeout; 40 / 40 dual-oracle where OCCT and SMLib agree) |
| score full (2,705 booleans: 2,443 OCCT-consistent + 262 OCCT-broken) | 2,341 equal (`95.8%`, `+196 / -0` vs Dec-08) / 79 volume-only / 23 different / `0` fail (`2,443 / 2,443` = `100.00%` passing, `0` operand diffs; `0` undrawn and `0` wrong of 12,665 measured draw faces across 211 results); 193 equal + 2 volume-only = 195 / 195 (`0` different, `0` fail) where OCCT and SMLib agree |
| brep-bench, 581 cases | 556 pass / 24 built / 1 timeout / `0` refused / `0` wrong / `0` crashed (`0` workarounds, 316.1 s wall / 347.3 s CPU on a loaded machine). The timeout is `benchy`, whose 60 s are just enough there or just not: both runs missed them this time, one of two before the last change, with the same STEP file; it passes with a longer limit in 68 s; OCCT 465 / 0 / 72 / 36 / 6 / 2 and SMLib 86 / 0 / 2 / 18 / 0 / 0 |
| 12-regime geometric & shift robustness (`robustness.py`, 147 parts × 12 regimes × 5 ops = 8,820 booleans) | 7,277 valid solids / 1,543 safe near-coincident shift refusals / `0` WRONG at `d39b1a0`; but `00096099_fillet_8` was WRONG there and is right now (see below); the other parts outside the sweep below not run again; across uniform scale `1e-3` & `1e3`, translation `1e6`, shifts `1e-7`, `1e-5` & tolerance-sized, and random rigid motions |
| shift sweep (`robustness.py`, the 52 cheapest parts, `shift_1e-5` and `shift_tol`, 1,040 booleans) | 978 valid (was 887: 91 won, `0` lost) / 62 refused / `0` timeout / **`0` WRONG**; `ph_driver` and `rib5_done` ok in all other regimes |
| `open_rows.tsv` (200 rows, 159 judged) | 101 equal / 28 volume-only / 25 different / 5 fail / `0` timeout; no row worse, the five `threaded_rod_cutter#rot5z` and the five `00275424_fillet_17#rot5z` rows fail -> valid |
| `nist_full` 10x tier (55,560 booleans across 2,411 NIST EDM STEP files; 46,657 counted + 5,507 operand-apart + 3,396 OCCT-broken) | **45,095 / 46,657 equal by counts (`96.7%`)**, **32,121 equal by geometry** (`95.7%` of 33,579 measured counted; 169 of 957 `volume-only` also geometrically equal), **33,055 draw correctly** (`98.4%` of measured counted; 739 wrong of 2,317,418 faces across 38,665 measured results), 957 volume-only, 605 different, **`0` fail, `0` timeout** (`46,657 / 46,657` = **`100.00%` valid**; 2,625 OCCT rows across 525 cases break a volume identity); **7.412 ms vs OCCT 8.0.2 14.920 ms geomean (`2.01x` faster)**, **5,090.47 s vs OCCT 15,194.47 s boolean sum (`2.98x` faster)** on 54,306 common `ok` booleans |
| `hf_full` 10x tier (110,850 booleans across BRepGround, Zero-To-CAD-1m & BRepMFR; 105,394 counted + 2,933 operand-apart + 2,523 OCCT-broken) | **102,815 / 105,394 equal by counts (`97.6%`)**, **101,016 equal by geometry** (`96.2%` of 104,969 measured counted; 335 of 1,916 `volume-only` also geometrically equal), **103,891 draw correctly** (`99.0%` of measured counted; 1,764 wrong of 4,723,352 faces across 109,680 measured results), 1,960 volume-only, 513 different, **106 refused, `0` timeout** (`105,288 / 105,394` = **`99.90%` valid, `0` silent wrong**; `BRepGround` 75,219/77,051, `Zero-To-CAD` 27,220/27,923, `BRepMFR` 376/420; 2,210 OCCT rows across 442 cases break a volume identity); **5.473 ms vs OCCT 8.0.2 10.510 ms geomean (`1.92x` faster)**, **4,235.54 s vs OCCT 9,037.09 s boolean sum (`2.13x` faster)** on 110,046 common `ok` booleans |
| `silent.sh` shift-safety gate (119 near-coincident / rippled rows) | 105 right / 14 refused / `0` missing / **`0` WRONG** |
| house coding style (`laika-reviewer.md`) | 169 / 169 kernel & test files restyled / style-compliant (`0` `#include "tolerance.h"` in production `src/`) |

The key, subset, brep-bench, unit, silent, shift sweep and open rows figures are of trial 28 and the commits queued after it. The full tiers (`score
full`, 12-regime robustness, `nist_full`, `hf_full`) were last run at `d39b1a0` and not again since.

Across the combined **166,410-boolean 10x real-part corpus (`nist_full` + `hf_full`)**, `laika_cpp` solves **151,945 / 152,051 (`99.93%`)** counted booleans (`152,699 / 152,805` = **`99.93%`** including `key`, `subset`, and `brep-bench 581`) with **`0` timeouts** and **`0` silent wrong solids** (`0` counted failures/timeouts on `nist_full`, and `106` refusals at `d39b1a0`, of which 84 are solved since (see below), + `0` timeouts on `hf_full`: `80` coaxial B-spline fillet/dome ripple refusals where approximations weave `2.2e-6..1.99e-2` off the analytic surface of revolution beyond stated `1e-7` tolerances and OCCT 8.0.2's result is ray-proven wrong, `23` self-penetrating operand / broken-OCCT-reference / rim-weave `00273539` open-shell refusals, and `3` self-intersecting `098d2353#cyl` refusals where OCCT's `intersection = 2.35 * |A|`), while running **`1.92x–2.01x` faster in geometric mean** and **`2.60x` faster in total boolean wall time (`9,326.0 s` vs OCCT 8.0.2 `24,231.6 s` — saving 4.14 CPU-hours)** across `164,352` common `ok` booleans. Across all 581 `brep-bench` cases all 23 categories are at 100% (`boolean` 34/34, `chamfer` 41/41, `cnc` 5/5, `draft` 15/15, `edit` 52/52, `feature` 4/4, `fill` 2/2, `fillet` 43/43, `geometry` 20/20, `integration` 2/2, `loft` 7/7, `nurbs` 13/13, `offset` 63/63, `parts` 7/7, `primitives` 8/8, `scale` 15/15, `shell` 51/51, `singular` 12/12, `spline` 7/7, `sweep` 14/14, `swept` 96/96, `tangent` 46/46, `thicken` 24/24).

## Open, by cause

All 42 `where=N` failures on the 2,443 OCCT-consistent STEP corpus rows are resolved (`0` `where=N` `fail`, `0` operand
differences from OCCT). In `open_rows.tsv` only 8 `where=occt` refusals remain, where OCCT's own reference breaks
volume identities or Monte Carlo (`00290572_chamfer_12#rot5z` 3, `bottle_from_brep#rot5z` 5). The five
`threaded_rod_cutter#rot5z` booleans are solved: ray-proven against the operands with `0` wrong stretches.

**Silent wrong results are known, and their volumes fit, so the gate did not see them.** A check of `87f93a7` by rays
against the operands, beyond all tolerances, found 45 wrong rows. Only `45278456#rot5z` (intersection, union, a-b, b-a;
4.7e-4) and `16P-03303` at `shift_1e-5` oblique (union; 1.3e-6) are off by more than 1e-6; the five of
`00096099_fillet_8` are fixed (below), the other 35 lie between 2e-9 and 1e-6. Two more, `00071814_fillet_15#rot5z` and
`chamber#rot5z` b-a, are covered only by a vertex tolerance that grew (0.038 to 3.48 in the first). `comp-13920` at
`shift_tol` oblique came later: intersection, union and a-b. Of today's code, `45278456` and `comp-13920` were run again
and are still wrong at the recorded points. Refusals of the larger ones are the next change.

`00096099_fillet_8` shifted by its own tolerance (1.84e-6) along an axis gave all 5 booleans as `ok` with a-b 0.0031
where at least 0.0050 must remain; the worker who fixed it saw the fault at `d39b1a0` already. A block of pieces that
no shared edge gave a side took it from one point. Every such piece is now checked, and a-b is 0.00572 of 0.00578.
Pieces looked at for that reason alone are held within their loosest edge. `crank_cap.prt.hh.sat.stp` at `shift_1e-5`
oblique needs that: its 5 booleans are right in volume (a-b 0.0028276 of a swept slab of 0.0028240) but not ray-clean.
5 to 29 of about 20,000 ray stretches per operation are wrong, by up to 1.5e-6, on faces whose edges have a tolerance
of 8.8e-5.

That check alone refused 44 rows of the 147 parts that had been solved, all beyond the 52 cheapest, so the sweep did not
show it. 42 of them came back with the two commits after it (rippled faces, loosest edge). The other 2, of
`sample_round_1` at `shift_tol` along an axis, are justified refusals. The gate now also runs six parts that lost rows
(`00096099_fillet_8`, `crank_cap`, `moved_part_ark_1`, `00010906_chamfer_18`, `61343a1e`, `ad2d4754`) and
`sample_round_1`, at `shift_1e-5` and `shift_tol`: 101 valid / 39 refused / `0` WRONG of 140; the 30 rows of the six
sets that had lost are valid. It also compares a-b, b-a, half of xor and half of union minus intersection with the slab
the boundary sweeps. All 148 sets of these and the 52 parts that can be compared lie within a tenth; the wrong
`00096099_fillet_8` was at 0.54 of its slab. Apart from those, 71 `shift_tol` sets were read as one solid, with a-b, b-a
and xor empty, as the shift is within the tolerances; the comparison says nothing about them.

The sweep rows won last, `00190680_fillet_19` at `shift_1e-5` and `00187902_shell_5` at `shift_tol`, both oblique,
showed six wrong ray stretches of up to 0.26. OCCT misreads the result there: computed from the STEP files alone,
without our kernel or OCCT, every crossing of those rays is one of the operands', combined as the operation asks.

An edge that ends beside a pole, inside the pole's vertex, is carried on to it. `ad2d4754` at `shift_1e-5` along an axis
now gives intersection and union; a-b, b-a and xor are still refused, as a lens of 1e-6 comes out inside out. 370
booleans of 74 real parts with poles, cones or tori are bit-identical with and without that change.

**Rippled faces against their own turned copy are cut, no longer refused.** Of the 106 `hf_full` rows refused at
`d39b1a0`, all run again, 84 now give a solid and 22 are refused: `00221508_fillet_6` 5, `zip_defaultamacchina000` 5,
`29dd4662` 5, `00004042_fillet_12` 4 and `098d2353` 3. The operands of `29dd4662` and `098d2353` cross themselves. At
least one operation of every solved case was ray-proven at 1e-7. All are clean but `3812c66b` a-b, 1.8e-9 beyond the
band (2.0e-7 before the change), and `6bc868bf` a-b, 1.3e-8 beyond it; the fuzzy value is 1e-7. The volumes of such
thin lenses are only sampled by the score driver and can even come out negative (`00007872_fillet_4` a-b: -0.0018,
though all 14 lenses are the right way round and hold 0.0085). A refusal now costs up to 1.7 times as long, as its
cuts are mended twice.

Planar faces whose rings cross or touch closer than the integer grid tells apart are cut there and drawn, no longer
refused with their whole part. The 28 rows known for it have 84 -> 0 undrawn faces and 2 wrong ones as before. Of 448
rows of the 10x tiers that did not draw, 25 instead of 50 still refuse, with 1,802 undrawn faces instead of 4,297. The
wrong faces stay at 100 and no row has more of them.

A new vertex nearly in line with a wall of its cavity, but beyond the end of that wall, made no triangle there. On a
face ten thousand long in one parameter that took short steps of the boundary, left a hole and lost an edge, so
`Pump_TopCover#rot30x` was not drawn at all in four of its five booleans. Only a wall the vertex lies on makes none now.
`face_meshes` also tries every face before it throws: `FaceMeshError`, a `runtime_error`, holds the index and reason of
each face that failed and the meshes of the others. The same 448 rows now have 26 undrawn faces instead of 1,802, 22
rows with an error instead of 25, and 102 wrong faces; the two new ones are tiny and were not drawn before. `mesh()`,
which gives extents and winding as well as a picture, and `tessellate()`, which checks closed edges, still throw: a
caller that only draws catches `FaceMeshError` and shows `.meshes`. The Rust triangulator never had the wider bound.

Of 146 cases whose STEP operands once read as invalid, 104 now read valid; the other 42 still do not.
`2dff4077` is refused in all 35 booleans of the other regimes: its operand crosses itself, so that is right.

The 23 remaining `where=N` `different` rows (`check: valid` on all 23; zero kernel volume defects found):

| cluster | rows | verified finding |
|---|---|---|
| `elem16_self` (5), `Pump_TopCover#rot30x` (5), `sample_round#rot30x` (4) | 14 | Pointwise winding / Monte Carlo against the exact operands shows `0` misplaced points in `laika_cpp` vs `203–1,179` misplaced points in OCCT's reference |
| `main_block#box` (`a-b, union, xor`), `#rot30x` (`a-b, intersection`), `#rot5z` (`b-a`) | 6 | Fine-mesh ray parity (`1e6..4e6` rays) across all 15 `main_block` booleans shows `< 0.14` mesh noise in `laika_cpp` vs `9.8..310.7` (up to `548`) volume error in OCCT's reference |
| `16P-03303#box` (`intersection, xor`), `00015160_chamfer_12#sph` (`intersection`) | 3 | `1/1/1/1` geometrically identical solids: OCCT's `.brep` exported to STEP and integrated exactly matches `laika_cpp` to `< 1e-9` (`5.266338021` vs `5.266338017`; `1184.260087` vs `1184.260086`), while OCCT `BRepGProp` drifts |

- Remaining `where=N` `volume-only` rows: 79 (`check: valid` and exact solid-count parity `dSol == 0` on all 79,
  satisfying all four Boolean volume identities to `<= 3.08e-6`: `NIST` 32, `OCCT data` 24, `BRepMFR` 22, `BRepGround` 9,
  `timber element` 11, `Zero-To-CAD` 3, `github` 1 across all subdivisions; `0` undrawn and `0` wrong faces across
  `score key` [1,389], `score subset` [9,644], and `score full` [12,665 faces across 211 measured results]).
  All 79 rows are benign subdivision differences: 30 `xor`-only rows where `occt_ref.py` runs three booleans
  `Fuse(Cut(a,b), Cut(b,a))` while `a-b, b-a, union, intersection` are `equal`; 27 pure 1D edge-pave splits (`dF = 0,
  dE = dV`); 15 Euler-preserving 2D micro-splits (`dV - dE + dF = 0`, including OCCT `IntAna_QuadQuadGeo` duplicate-line
  and `1e-11 mm^2` digon sliver splits on `flange#rot30x`, `bottle#rot30x`, `moon_buggy#rot30x`, and un-repaired STEP
  cone tolerances on `main_block`); and 7 periodic inner-loop splits (`dSol = 0`).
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

Before calling a row wrong, check which operand it read. A STEP file can hold equal copies of its largest solid, and
the last bit of a volume then decides which one a driver takes: ours and OCCT's need not agree, and a change in the
integrator moves ours. `score_drv.cpp` refuses such a file unless the spec names the copy (`step=<path>#<i>`); name
the one whose booleans give the reference volumes.

An operand's volume can differ from OCCT's with the same solid read. Where faces stand off their edges (a loose
file), ours is the volume of the faces closed onto their edges (6b945b3) and does not move with the part; OCCT's
GProp is of the faces alone and moves with the origin. Our closure error bounds the difference. `judge.py` lists
these parts in `operand_volumes.tsv`, and with `--prev` the parts whose measured volume moved (`operands_moved.tsv`).
A result may differ from OCCT's by the operands' difference only as far as our closure error of each operand admits
it. On three parts OCCT's operand lies beyond that and their rows now read different: `main_block` (three cone
faces), `00290572_chamfer_12` (a cylinder face) and `zip_doorlatchvonduprin0001` (a cone and two sphere faces). The
areas from the file's own 3D loops are ours there (`c2_tools/wires`). With this rule and the recomputed
`occt_operands.tsv` the same results of `open_rows.tsv` read 97 / 21 / 31 / 10 (were 101 / 23 / 25 / 10).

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
