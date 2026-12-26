# Booleans: state and how to continue

Goal: `bop::apply(a, b, bop::Operation, fuzzy, bop::Report*)` gives union, intersection, A-B, B-A and XOR on real
STEP parts and hard cases, as accurate and as fast as OCCT. OCCT and SMLib are oracles only, never linked. The code
is a close translation of OCCT BOPAlgo / IntTools into our own types; such files are listed in `NOTICE-OCCT.md`.

## State (2026-12-25)

| measure | value |
|---|---|
| unit suite, from the repo root | 2,345 / 2,345 (`0` failed, `0` compiler warnings in both Unity and Non-Unity Release builds; `FileObj::Read Bunny` included via `laika_data`; CI runs it on Linux, macOS-ARM64 and Windows) |
| score key (30 booleans) | 30 equal by counts / 30 by geometry / 30 draw correctly (`100.0%` across all three: `0` undrawn, `0` wrong of 1,389 faces; `0` volume-only, `0` different, `0` fail; 4 / 4 dual-oracle) |
| score subset (143 judged) | 136 equal by counts (`95.1%`) / 133 by geometry (`93.0%`) / 142 draw correctly (`99.3%`, one not drawn as it is refused: `0` undrawn, `0` wrong of 9,754 faces; 4 volume-only, 2 different, 1 refused, `0` timeout: `elem08_self` intersection was equal by counts and wrong; 40 / 40 dual-oracle where OCCT and SMLib agree) |
| score full (2,705 booleans: 2,443 OCCT-consistent + 262 OCCT-broken) | 2,341 equal (`95.8%`, `+196 / -0` vs Dec-08) / 79 volume-only / 23 different / `0` fail (`2,443 / 2,443` = `100.00%` passing, `0` operand diffs; `0` undrawn and `0` wrong of 12,665 measured draw faces across 211 results); 193 equal + 2 volume-only = 195 / 195 (`0` different, `0` fail) where OCCT and SMLib agree |
| brep-bench, 581 cases | 557 pass / 24 built / `0` timeout / `0` refused / `0` wrong / `0` crashed (`0` workarounds, 347.8 s wall / 376.4 s CPU on a loaded machine without turbo), run with a limit of 240 s a case (`BENCH_TIMEOUT=240`; the default is 60 s). `benchy` alone needs it: 82.1 s this time, 51.9 s the time before; OCCT 465 / 0 / 72 / 36 / 6 / 2 and SMLib 86 / 0 / 2 / 18 / 0 / 0 |
| 12-regime geometric & shift robustness (`robustness.py`, 147 parts × 12 regimes × 5 ops = 8,820 booleans) | 7,277 valid solids / 1,543 safe near-coincident shift refusals / `0` WRONG at `d39b1a0`; but `00096099_fillet_8` was WRONG there and is right now (see below); the other parts outside the sweep below not run again; across uniform scale `1e-3` & `1e3`, translation `1e6`, shifts `1e-7`, `1e-5` & tolerance-sized, and random rigid motions |
| shift sweep (`robustness.py`, the 52 cheapest parts, `shift_1e-5` and `shift_tol`, 1,040 booleans) | 961 valid (978 before the two rules below, 887 at `d39b1a0`) / 79 refused / `0` timeout / **`0` WRONG** by volume; `ph_driver` ok in all other regimes, `rib5_done` refused in 24 of 30 (at least the 4 baseline ones falsely, see below) |
| `open_rows.tsv` (200 rows, 159 judged) | 94 equal / 24 volume-only / 31 different / 10 fail / `0` timeout. By the sharper rule of `judge.py` the rows before read 97 / 26 / 31 / 5; the five of `screw_driver1#rot5z` are refused now, as they were wrong. The five `threaded_rod_cutter#rot5z` and the five `00275424_fillet_17#rot5z` rows fail -> valid |
| `nist_full` 10x tier (55,560 booleans across 2,411 NIST EDM STEP files; 46,657 counted + 5,507 operand-apart + 3,396 OCCT-broken) | **45,095 / 46,657 equal by counts (`96.7%`)**, **32,121 equal by geometry** (`95.7%` of 33,579 measured counted; 169 of 957 `volume-only` also geometrically equal), **33,055 draw correctly** (`98.4%` of measured counted; 739 wrong of 2,317,418 faces across 38,665 measured results), 957 volume-only, 605 different, **`0` fail, `0` timeout** (`46,657 / 46,657` = **`100.00%` valid**; 2,625 OCCT rows across 525 cases break a volume identity); **7.412 ms vs OCCT 8.0.2 14.920 ms geomean (`2.01x` faster)**, **5,090.47 s vs OCCT 15,194.47 s boolean sum (`2.98x` faster)** on 54,306 common `ok` booleans |
| `hf_full` 10x tier (110,850 booleans across BRepGround, Zero-To-CAD-1m & BRepMFR; 105,394 counted + 2,933 operand-apart + 2,523 OCCT-broken) | **102,815 / 105,394 equal by counts (`97.6%`)**, **101,016 equal by geometry** (`96.2%` of 104,969 measured counted; 335 of 1,916 `volume-only` also geometrically equal), **103,891 draw correctly** (`99.0%` of measured counted; 1,764 wrong of 4,723,352 faces across 109,680 measured results), 1,960 volume-only, 513 different, **106 refused, `0` timeout** (`105,288 / 105,394` = **`99.90%` valid**, wrong results in it are known, see below; `BRepGround` 75,219/77,051, `Zero-To-CAD` 27,220/27,923, `BRepMFR` 376/420; 2,210 OCCT rows across 442 cases break a volume identity); **5.473 ms vs OCCT 8.0.2 10.510 ms geomean (`1.92x` faster)**, **4,235.54 s vs OCCT 9,037.09 s boolean sum (`2.13x` faster)** on 110,046 common `ok` booleans |
| `silent.sh` shift-safety gate (119 near-coincident / rippled rows) | 105 right / 14 refused / `0` missing / **`0` WRONG** |
| house coding style (`laika-reviewer.md`) | 169 / 169 kernel & test files restyled / style-compliant (`0` `#include "tolerance.h"` in production `src/`) |

The key, subset, brep-bench, unit, silent, shift sweep and open rows figures are of trial 28 and the commits queued after it. The full tiers (`score
full`, 12-regime robustness, `nist_full`, `hf_full`) were last run at `d39b1a0` and not again since.

Across the combined **166,410-boolean 10x real-part corpus (`nist_full` + `hf_full`)**, `laika_cpp` solves **151,945 / 152,051 (`99.93%`)** counted booleans (`152,699 / 152,805` = **`99.93%`** including `key`, `subset`, and `brep-bench 581`) with **`0` timeouts** and no wrong volume (rays do find wrong solids, see below) (`0` counted failures/timeouts on `nist_full`, and `106` refusals at `d39b1a0`, of which 84 are solved since (see below), + `0` timeouts on `hf_full`: `80` coaxial B-spline fillet/dome ripple refusals where approximations weave `2.2e-6..1.99e-2` off the analytic surface of revolution beyond stated `1e-7` tolerances and OCCT 8.0.2's result is ray-proven wrong, `23` self-penetrating operand / broken-OCCT-reference / rim-weave `00273539` open-shell refusals, and `3` self-intersecting `098d2353#cyl` refusals where OCCT's `intersection = 2.35 * |A|`), while running **`1.92x–2.01x` faster in geometric mean** and **`2.60x` faster in total boolean wall time (`9,326.0 s` vs OCCT 8.0.2 `24,231.6 s` — saving 4.14 CPU-hours)** across `164,352` common `ok` booleans. Across all 581 `brep-bench` cases all 23 categories are at 100% (`boolean` 34/34, `chamfer` 41/41, `cnc` 5/5, `draft` 15/15, `edit` 52/52, `feature` 4/4, `fill` 2/2, `fillet` 43/43, `geometry` 20/20, `integration` 2/2, `loft` 7/7, `nurbs` 13/13, `offset` 63/63, `parts` 7/7, `primitives` 8/8, `scale` 15/15, `shell` 51/51, `singular` 12/12, `spline` 7/7, `sweep` 14/14, `swept` 96/96, `tangent` 46/46, `thicken` 24/24).

**Twin walls (2026-12-25).** Two pieces with the same bounds used to be one wall up to the tight gap (the two face
tolerances + the fuzzy value, at least 1e-7, + 1e-6), drawn by the first operand's piece at its own tolerance, so a result
could lie up to 1e-6 off the true wall. Now their gap is read with its sign: wholly on one side and farther apart than the
two face tolerances plus the fuzzy value, they are two walls; farther than the two face tolerances alone, the piece that
bounds the result is kept (the inner one of an intersection, the outer one of a union); where the gap has both signs the
face states it. The edge of the rule: up to the fuzzy value beyond the two face tolerances the walls count as one, and a
difference drops the sliver between them (`31bcd96c#rot5z` a-b, b-a, xor: 2.5e-8 beyond the face tolerances). That fuzzy
value is the one the caller passes (1e-7 in the score rows); the floor of 1e-7 is only in the pairing, not in this rule.
Proven: own rays at the 99 stray points of `31bcd96c`, `4f46de43`, `caf1206a`, `16cb20f1` `#rot5z` all right (all wrong
before); 278 solved HuggingFace rows: none lost, 8 difference rows gain sliver faces. Open: `bottle_from_brep` shift_1e-5_axis (3e-8).
`00221508_fillet_6#rot30x` stays refused in all 5 booleans. A change that draws a crossing beside a rim block with the
same ends (`c66b052`) solved them, but rays find all 5 wrong beside a corner, 7e-7 to 2e-6 beyond both operands, covered
only by an edge the boolean grew from 2e-7 to 5.4e-6; I, U, a-b and b-a do not close there. It is held. A drum whose
wall leaves a shared rim in lenses 5e-6 deep and 2 % of the height wide still loses them without a failure
(`rimlens.cpp`, with w8_aabb).

The rule changed 53 results of the gate, 33 in their counts and 20 in volume only, and 3 are refused now. A search by
`w8_cert` (3,000 rays a row beside the edges, votes at doubtful places) found no row wrong with the rule that is right
without it. Four rows are open at a place where they were right before, and right at others where they were wrong:
`s_bracket` shift_1e-5_axis U, b-a, xor (not closed, 2.0e-7, at 4.89959800494,0.300068339534,0.758736159878) and
`475-305-d` shift_1e-5_axis I (not closed, 1.4e-6, at 11.5584323899,-8.20280145934,0.960764383838). It is a search, not a
proof. The same 3 x 1,000 rays shot at both states of these 56 results call 39 wrong without the rule, and 12
of the remaining 53 with it. All 12 were caught without it too: 9 in rows of this table, `00193640`
shift_tol_oblique a-b by two walls that run on 1.1e-3 beyond the solid, as before, and two unions of `db132488`, open at
the same places before (see open). In key and subset the rays caught 4 rows, all known. At the places tested:

| row | without the rule | with it |
|---|---|---|
| `00010906` shift_1e-5_axis I, a-b, xor | wrong, returned as `ok` | right there; largest stray 7.3e-8, within the fuzzy value |
| `00096099` shift_tol_axis, 5 | wrong at 2 places (5.3e-7, 8.2e-7) | right there |
| `rib5_done` shift_1e-5_axis I, U | wrong by 1.4e-7 to 3.8e-7 | right at 6 places; the search is weak (tolerances up to 55, 744 rays not readable, half of the faces not judged for direction) |
| `db132488` shift_tol_axis | I, U, a-b, b-a wrong (3.7e-7) at two corners; I, a-b, xor at a third | the third corner is right; the other two are as before, with four corner triangles reversed in the differences |
| `00127717` shift_tol_oblique | I, U, a-b wrong (1.4e-7), I, a-b, xor at two more places (2.5e-7) | those two are right; the first is as before, xor not closed at one place as before |
| `61343a1e` shift_1e-5_oblique | I, U, a-b, b-a wrong (1.6e-6), I, a-b, xor at another place (2.5e-7) | that one is right; the first is as before |
| `crank_cap` shift_1e-5_oblique I, U, a-b, b-a | wrong (5.5e-7) | as before |
| `s_bracket` shift_1e-5_axis b-a, xor, U; `00193640` shift_tol_oblique b-a, xor; `00187902` xor, both shifts; `00127717` shift_1e-5_axis b-a, xor | caught by the rays (1.5e-7 to 4.5e-7) | not caught by the rays; the aimed search finds `s_bracket` open at the place above, and in `00193640` b-a two walls that run on up to 3.3e-3 beyond the solid, as before |
| `475-305-d` shift_1e-5_axis | all five not closed: U, b-a, xor by 4.1e-6 at 12.8589992411,7.00000424187,0.821959963961; I, a-b, xor by 9.6e-7 at 8.9904560086,8.78399926444,0.917139688457 | **a-b, b-a, xor refused**, rightly; U still open at the first place, I right at the second, open at the place above |

Open: `16cb20f1#rot5z` b-a and xor do not close at one place (1.4e-7), as U did not before; the unions of `db132488` at
shift_1e-5_oblique and shift_tol_oblique are covered only by a grown tolerance at one place each (2.4e-7 and 2.1e-7),
at the same places and by as much as before. And the band parts walls one fuzzy value too early: in `475-305-d` two walls and their
shifted copies enclose a wedge that ends 6.9e-8 beyond face tolerances and fuzzy value, where the results without the
rule lie within the fuzzy value. Parting them there leaves faces that do not meet, hence the refusal; the results it
refuses are wrong for another reason, but a right one could be lost the same way.

**Gaps beside a loose bound (2026-12-25).** Two pieces with the same bounds are held to cross where gaps between them lie on
both sides. A gap beside a bound of the piece, and no larger than the tolerance the operand gave that edge plus the fuzzy
value, now decides only where no other gap tells a side. In `linkrods` one such gap of 2,251 (8.8e-6, beside an edge of
tolerance 4.1e-4) sent all 159 pieces through the ray check: 18 to 28 s for a boolean at scale 1 and 1e3, now 1.1 to
1.7 s, with the same counts and volumes. The changes above are
none of its doing: all 70 booleans of 14 of their cases, and the 5 of `475-305-d`, have the same hash with and without it.
CPU time of both rules together against the state before is unchanged (median 0.999 of 103 rows, the worst 1.07).

## Open, by cause

All 42 `where=N` failures on the 2,443 OCCT-consistent STEP corpus rows are resolved (`0` `where=N` `fail`, `0`
operand differences from OCCT). Before the two rules below, `open_rows.tsv` had only 8 `where=occt` refusals, where
OCCT's own reference breaks volume identities or Monte Carlo (`00290572_chamfer_12#rot5z` 3, `bottle_from_brep#rot5z`
5). The five `threaded_rod_cutter#rot5z` booleans are solved: ray-proven against the operands with `0` wrong
stretches.

**Edges fused between loose ends (2026-12-25): the remark LOOSE END, and a rule not taken.** Two blocks of the two
operands between the same end vertices are one edge when they lie on each other within their own tolerances, the
fuzzy value and twice the larger tolerance of their end vertices, where they run alike at both ends and in the middle
(`Filler::make_commons`; the addition is OCCT's, in the kernel since the first import). The vertex tolerances are the
operands' own, not grown, but they are used along the whole edge. A part with exact edges between loose vertices,
moved by a hair, so fuses each edge with its copy: `475-305-d` `shift_1e-5` oblique has 58 such pairs, edges of 1e-7
lying 5e-6 to 1e-5 apart between vertices of 3e-4 to 1.3e-3; `crank_cap` `shift_tol` axis 56, up to 7.9e-5 apart;
`linkrods` `shift_1e-5` axis 22. The fused edge takes its tolerance from the distance and the strip of face between
the two edges is not drawn. Of 252 accepted shift rows (a sample: those once solved through a refusal) 153 have such
pairs: 39 of the 62 on the list of wrong rows and 114 of the 190 that are not on it, so the pairs do not mark the
wrong rows. The measure of a result stays strict, a vertex's tolerance covers its ball and an edge's its tube; a
place covered only by the given tolerance of an end vertex along such an edge stays counted as not closed or wrong,
with the remark LOOSE END; the join list, not the remark, shows that a fused edge is the cause. Without the addition
three unit tests fail (`Bar Turned And Tilted By A Hair`, `Flared Bar Beside A Straight One`, `Round Body Turned In
Itself`: rims of bodies that are one must stay one where they leave their own tolerance by a little), and for an edge
lying in a face the same narrowing refused right solids; what marked the wrong case there was that the edge crossed
the face.

Not taken (`ef20df9`, branch `w8_linkrods`): where the faces of a thin result are further from closing than its edges
allow, to excuse at each fused edge the widest gap its operand edges have between their own faces. It turned seven
refused shift rows into solids (`linkrods` `shift_1e-5` axis b-a, xor and oblique xor, `475-305-d` `shift_1e-5`
oblique b-a, `crank_cap` `shift_tol` axis a-b, b-a, xor) and passed the gate, the guard list and a search with 6,000
rays. A search told where to look found `475-305-d` b-a open, 6.1e-7 and 1.5e-6 beyond the given tolerances, at two
of the fused pairs above. The rule excused nothing there: it lowered the sum at other, loose edges until the whole
passed (4.03 to 1.47 against 3.29 allowed). All seven results hold 29 to 215 fused edges whose faces end further
apart than their operand edges' tolerances, so the judge cannot tell them apart and the seven stay refused. A search
with rays that is not told where to look is a first pass: name the fused edges whose gap is beyond the given
tolerances, not beyond the result's.

`drill_shaft` and `drill_shaft_bak` `shift_1e-5` oblique stood on the list of wrong rows with eight results. Seven
lie at one corner, 5.4e-5 to 6.0e-5 from an edge of each body given 5.15e-5. Five of them (I and U of both, a-b of
`drill_shaft_bak`) hold the edge the two make there (6.15e-5 against a given sum of 1.03e-4) and are legitimate by
the rule; the certificate confirmed them. The two b-a results hold no edge near the place and are right by the
signed distances to the walls: the two cylinder walls that meet at the edge cross 5.4e-5 before it, at 105 degrees,
and the place is 4.8e-6 and 4.6e-6 outside both walls of B. Rays through the faces had read it inside B, because
each face runs on past the crossing, one by 1e-5 to 3e-5 and the other by 5.5e-5 to 7e-5, and in the pocket
between those two flaps a ray through one flap counts one crossing too many. The eighth, `drill_shaft` a-b, is
right by the same measure: the place is 4.3e-7 and 3.6e-6 outside the two walls of A beside another such edge.
There our own classifier is the one that reads the pocket wrongly, A inside on both of its paths; four points on
each side of both walls, from 1e-5 to 1e-3 away, it reads as a convex corner, but for one more point in the pocket
of B. A reading by the classifier within 1e-5 of the line where two walls cross beside a loose convex edge needs
the wall distances before it counts.

`00068977_fillet_24` `shift` oblique holds four vertices of 0.003 to 0.049 that the fill grows when it puts a
tangent crossing of an edge with a face on a section. The edge lies 4e-8 off its own face, the crossed face is that
face moved by 7e-6, and the two meet at a sine of 1e-6, so two exact places lie on the edge 0.003 to 0.048 apart:
where the edge passes the moved face, which is also where the section of the neighbouring face with the moved face
crosses the edge, and where the section of the edge's own face with the moved face meets it. Moving the crossing
to the second place was tried and not taken: the intersection comes out with nothing looser than 1.4e-3, but in
the other results the edge and the section along it then cross at the first place beyond the vertex, a lens 5e-8
wide, and the vertex is rightly widened over it again. Both places need a vertex, with the piece of the edge
between them a block in the moved face: the piece runs inside that face's loops, 1.2e-6 to 2.1e-6 from its own
bound and at most 4.8e-8 off its surface. The rule that puts a second vertex where a section passes such a stretch
does not fire there, because it takes the moved face's own bound for near.

**Silent wrong results are known, and their counts and volumes fit, so the gate did not see them.** A check by rays
against the operands (`w8_cert`, at `87f93a7`, still growing) has 139 wrong rows in 39 cases, of which 36 rows are off
by more than 1e-5 beyond all tolerances, and 25 more rows that only a tolerance grown by the boolean covers. "Equal to
OCCT" does not mean right: `elem08_self` and `screw_driver1#rot5z` had OCCT's counts and volume with a sliver in the
wrong operand. Two rules now refuse such results:

- A result whose cuts were mended after a refusal has every piece without a twin checked at points.
- A piece is checked on both sides of every stretch of a section on its face that no edge draws. A tail no longer than
  the tolerance its end vertex was given is left out.

A result accepted after a further attempt says so: `bop::Report::attempts` names the attempts in order (`"cuts
mended"`, `"NURBS operands"`), and is empty for a first-pass result and for a refusal. The score and robustness
drivers close the free text of their last column with `attempts: ...`. Such results are the risky kind (of 65 mended
rows searched by rays, 16 were faulty), so a caller can now tell them apart. Decided: they stay accepted and carry the
mark; they are not refused by default. The report also names the loosest vertex and the loosest edge of an accepted
result (`loosest_vertex`, `loosest_edge`): index, tolerance, what the operands were given at that place, and the ratio
of the two. No limit is set on the ratio, and it is the largest tolerance, not the largest ratio. Open: the 19 calls
of `bop::apply` outside `bop.cpp` (draft, blend, tweak, near, fillet and the sweeps, 12 files) read the failure and
drop the rest of the report, and their functions return a BRep only, so a chain of booleans does not hand the marks
on.

| rows that were `ok` and are refused now | proven by rays |
|---|---|
| `45278456#rot5z`, 5 | I, U, a-b, b-a were wrong (4.7e-4); xor was right |
| `elem08_self`, 5 | I, U, a-b, b-a were wrong (9.0e-5); no stray in xor |
| `screw_driver1#rot5z`, 5 | I, U, a-b, b-a were wrong (3.4e-5); no stray in xor |
| `clamp_base` V18 and its V20 copy, `shift_tol` oblique, 5 each | V18: I, U, a-b, b-a were wrong (2.4e-3), no stray in xor; V20 not tested by itself |
| `5e6f6064`, `shift_tol` axis: I, U, a-b, xor | I, U, a-b were wrong (1.9e-3), no stray in xor; b-a was wrong too and is right now |
| `5e6f6064`, `shift_tol` oblique, 5 | first probe clean, a later one finds I, U, a-b, b-a wrong (1.7e-4) |
| `comp-13920`, `shift_tol` oblique: I, U, a-b, xor | I, U, a-b were wrong (1.7e-3); xor was right |
| `gicllarge`, `shift_1e-5` oblique, 5 | I, U, a-b were wrong (2.9e-3), b-a by 4e-8; xor not settled |
| `16P-03303`, `shift_1e-5` oblique: U | was wrong (1.4e-6) |
| `00010906_chamfer_18`, `shift_1e-5`: 5 oblique, b-a axis | U, b-a, xor were off by 5.2e-7, axis b-a by 7.7e-8; oblique I and a-b were probably right and are lost |
| `00121120_chamfer_20`, `shift_1e-5` oblique 5, `shift_tol` oblique I, U, a-b, xor | I, a-b, b-a of the first off by 7e-8, I, U, a-b of the second covered only by a grown tolerance (2.0e-6); the other three clean |
| `ad2d4754` `shift_tol` oblique b-a, `dcae13ba` `shift_tol` axis b-a | off by 4.2e-7 and 2.4e-7 |
| `crank_cap`, `shift_tol` oblique: I, U, a-b | I and a-b were off by 6.9e-7; no stray in U |
| `s_bracket`, `shift_1e-5` oblique: I, U, a-b, xor | I, U, a-b were wrong (1.6e-7); no stray known in xor, probably right and lost |
| `475-305-d`, `shift_1e-5` axis: a-b, b-a, xor | not closed, by 4.1e-6 and 9.6e-7 (see twin walls) |
| `rib5_done` without a shift, 24 of 30 | **false refusal**: baseline I, U, a-b, b-a are right at the witness, see below |

`rib5_done` (its loosest edge has a tolerance of 55 on a size of 5,821) is refused at baseline, scale 1e3, translation
and random motion, and since operands of a small fuzzy value are enlarged also at scale 1e-3. Its witness is a section tail 0.009 long beside a vertex grown from 0.0023 to
0.0275. On 40 rays through a point there, both operands and each result fit on 36 to 40. The rays that do not balance
are not traced yet. A change that puts the vertex on the corner is in work.

Still returned as `ok` and known wrong: `elem08_box` I and a-b (6.0e-5). `elem04_box` I, a-b and b-a are covered only
by an edge tolerance grown from 1e-6 to 1e-4 (5.7e-6 beyond the given one). The rest of the list was not run again.

The new checks cost 0.6 % of CPU time in the median over 103 rows of key and subset. Mended results cost more:
`threaded_rod_cutter#rot5z` union takes 5.3 s instead of 3.1 s, `5e6f6064` at `shift_1e-5` 3.2 to 7.0 s instead of 1.2
to 5.2 s. That is open as a speed task, as is the time of a refusal, which tries the mending first.

Two changes make that work cheaper with the same results (key, subset and open rows tables equal to `1ef24dc` line by
line; 191 result hashes equal). A ray root is tightened by one Krawczyk step on a box about the polished root, of the
size the tolerance and the surface speed give, instead of 4.7 steps on the whole cell. The seeds of a closest point
skip patches of the cached grid: neighbouring samples with middle `m` and step `e` differ in squared distance by
`2 <m - p, e>`, so a patch where that product, over the intervals of its middles and steps, keeps one sign in a
parameter has no low inside. On 14 slow shifted rows 137.5 s became 106.7 s of CPU, shifted `linkrods` a-b 125 s
became 93 s. With the gap rule `linkrods` times out in 8 of 60 robustness rows at 60 s instead of 39; ray
classification of every piece (50 to 62 %) and the closest points of the cut drawing (21 to 27 %) are what is left.

The readings of one boolean (first pass, mended, NURBS) now share the sides already told: the same point of the same
operand at the same looseness and tolerance is not classified again, and `bop::Report::recalled` counts such points.
Same results: the four shifted `linkrods` rows have the hashes of the tree that forgets the sides, and take 79.0, 75.8,
92.0 and 84.9 s of CPU instead of 98.2, 95.5, 124.3 and 118.9 s. Key and subset are neither faster nor slower.

The cut drawing of a mended boolean likewise keeps the nearest surface parameters it asked for on the operands' NURBS
faces, up to 80 MB: 1,116,150 of 1,845,366 such questions repeat on a shifted `linkrods` row. The four rows have the
same hashes and took 75.7, 88.5, 96.3 and 86.9 s instead of 93.8, 116.3, 120.3 and 112.6 s, with 46 to 57 MB more
memory.

An edge end that an operand itself holds off its vertex stays where it is, and only what the boolean adds to that gap
counts; one end moved alone opened loops that the operand closes. In 15,540 operand readings one part had such an end
moved before, `00316534_fillet_8`: 17 of its 30 booleans have another hash, with the same counts, the same volume to
1e-11 and an area moved by 3e-10 to 7e-10. That scan had no shifted copies: `ph9a` at `shift_tol` oblique changes too
(U, a-b, b-a, xor, same counts, volumes by 2e-11 at most). There an end stays 1.4e-5 from a vertex of tolerance 2.7e-4
instead of being moved by 1.2e-5. The rule takes the gap from the end held inside the curve's own domain. For an edge
that uses a curve beyond that domain the figure is far too large (27 on a tolerance of 1e-7), but the end stays put, as
before.

The `s_bracket` rows are refused since the pcurve of a shared edge is resampled (next paragraph); the others in the
table by the two rules, but for `475-305-d` (twin walls). `16cb20f1#rot5z` union is still returned as `ok` with a place covered only by a tolerance the
boolean grew from 2e-7 to 1.8e-6; it was so before.

**A shared edge keeps one curve, and the pcurve of the other body's face runs in step with it.** Where the two edges
are parametrized differently, the pcurve is resampled at the points of the curve kept for the block (`BRepLib::
SameParameter`). `b74881b9#rot5z` (5) and `ccb2c41f#rot5z` (union, xor) are won. All ten results of the two were tested
by 10,556 and 12,000 rays each, aimed beside every edge: no stray, none undecided, every face that could be judged
faces right.
No row of key, subset, sweep, `open_rows` or the seven parts changed its status or counts. 48 volumes of 16 parts moved:
by 8.5e-8 at most where they are measured exactly, by up to 3.2e-5 in 3 that are only sampled. CPU time is unchanged
(median 0.997 of 103 rows).

The certified trim test (`face_uv`, `Solid(brep)`) winds a pcurve over the range its edge uses, no longer over its whole
domain. It gave the wrong side where two edges share one curved pcurve. Booleans use the fast path, not this one.

**Not taken: a smaller floor for freeform sections at small fuzzy values (`8dcbe72`).** `linkrods` at scale 1e-3 with a
fuzzy value of 1e-10 is refused in all 5 booleans. With that change all 5 came back `ok`, with fitting volumes, and all
5 were wrong by rays with the tolerances scaled along: up to 1.2e-7 there, 1.2e-4 at full size. The full-size results
are right (5,107 rays each, no stray).

**Results at scale 1e-3 are computed at the tolerances of full size.** No length in the filler, the builder or the
mender follows the fuzzy value: about 110 fixed ones (a floor of 1e-7 on every vertex, edge, face and section tolerance,
a least reach of 5e-6 for a freeform section, and thresholds made from them) apply at any size. At scale 1e-3 they are
1e-4 and 5e-3 of the part at full size. A sample of 29 parts accepted there (fuzzy value 1e-10, 145 booleans, 4,000
rays each, tolerances scaled along) has no stray beyond the result's own tolerances, but 38 booleans in 10 parts have
strays of 1.2e-7 to 5.6e-6 at full size that only such a grown tolerance covers. None is within the passed value. The
same 30 pairs (with `linkrods`) at full size with a fuzzy value of 1e-7: 145 clean, no such stray, `linkrods` clean in
all 5; `rib5_done`, accepted at the small scale, is refused in all 5. So the small
scale loosens results. The list of lengths is in `scratch/nist_main/scale/fixed_lengths.md`,
the probes in `scratch/c6_nist/sc3`.

**Small operands are enlarged at the entry.** A fuzzy value above 0 and below 1e-7 states that the operands are that
much smaller than the size the fixed lengths are made for. `bop::apply` enlarges both about the origin by the power of
two that brings the fuzzy value nearest 1e-7 (1024 for 1e-10; none from 7.1e-8 on), says so in the report's log,
combines them there with the fuzzy value times that factor, and shrinks the result. At 1e-7, above it and at 0 the
factor is 1, no copy is made and nothing changes: key, subset and `open_rows` are the same row by row. The factor stops
growing where one ulp of the largest coordinate would pass 1e-9, the finest length the boolean compares: a part of size
100 with a fuzzy value of 1e-13 is enlarged by 2^14, not 2^20, and is combined more strictly than before but not as
strictly as asked (three parts tried so: 15 booleans clean). Enlarging and shrinking is not exact to the last digit: a
unit axis of an analytic curve or surface and the range of a line can move by an ulp, as under any motion.

| scale 1e-3, fuzzy value 1e-10 | before | after |
|---|---|---|
| sample of 29 parts and `linkrods`, rays scaled back | 145 `ok`, 38 with strays under a grown tolerance | 145 `ok`, none; corners of 16 parts clean |
| the 147 parts of the robustness bar, 735 booleans | 725 `ok`, 8 refused, 2 timeout | 725 `ok`, 10 refused |
| status as at full size | 725 | 735 |
| counts as at full size, of those `ok` in both | 702 of 720 | 725 of 725 |
| time of the 720 `ok` in both | 109.5 s | 117.3 s (120.1 s at full size) |

Won: `linkrods`, 5. Lost: `rib5_done`, 5, refused at full size too. That may be a loss of right
solids, not proven right, and stays on the open list: rays find no stray in the 5 old results (4,707 to 4,714
readable rays each), but 41 % of the rays could not be read
and 2 to 11 places each stay undecided. In `linkrods` 6,247 rays each, and rays at the places where `8dcbe72` was wrong,
find no stray, and no judged face is reversed. Refused
before and after: `2dff4077`, 5. The volumes agree with full size to 5.2e-9 of the volume at worst
(`bottle_from_brep` a-b), before as after. A caller who passes 0 or the default 1e-7 for a tiny part gains nothing:
there the fixed lengths stay as large as they are (`scale_1e-3_deftol` is that case).

**Not taken: a vertex where a section leaves a bound that lies in the other face
(`scratch/nist_main/final_reel_fix/final_reel_fix_v3.patch`, against `d43b2db`).** `final_reel#rot5z` is refused in all
5 booleans of both twins, and rightly: b-a and intersection were wrong by 6e-4. A blend face of B meets B's plane along
its own edge and dips under A's coplanar plane in two lenses. The sections of the lenses are found, but each ends in the
middle of that edge, and no vertex is made there, because the edge lies in A's plane and is taken to cover the end. The
sections lose a pave and are dropped. With a vertex at such an end all 10 rows are `ok` and proven by rays (1,583 to
2,432 rays each, no stray; 43 of 43 points right in each). Three rules for when to make the vertex were tried; each
loses rows elsewhere:

| rule | lost |
|---|---|
| the section leaves the bound in the face's parameters | `s_bracket` `shift_1e-5` oblique union: right, then still wrong; 48 ends differ |
| half-way along, the section is off the bound's block | `s_bracket` again; 86 ends differ in 20 of 2,308 cases |
| the same, unless the block is common with an edge of the other face | `62d1c441#rot5z`: 5 proven rows refused; `pair#sample_round_vs_1` intersection and union: not a closed solid |

What the losses have in common: a new vertex at a section's end needs the edge it closes with. Where the next section
or the bound's own split does not arrive at that vertex, the face is left open. The patch holds the third rule and a
test (`Section Leaving A Bound That Lies In The Other Face`, a slab whose top dips by 2e-3 to 2e-8). Before a fourth
rule: probe the stages of `62d1c441#rot5z` and `pair#sample_round_vs_1` with the patch and see which edge is missing.
The same blend face decides `final_reel` `shift_1e-5` axis (`w8_shift`): it is twinned with its copy 1e-7 to 3e-7
away, and the row is right today only because another conflict sends it through mending.

How this state was measured: the full gate ran with `8dcbe72` still in. It acts only on a fuzzy value above 0 and below
1e-7, which the score sets, the sweep, `open_rows` and brep-bench do not use. 90 results (key and three sweep parts)
are bit-identical with and without it. Both builds, the unit suite, `silent.sh` and the small-scale rows were run again
without it. Since then the gate also runs every row of the lists of known wrong and undecided results (186 rows: none
goes from refused to `ok`) and tests them at their known points. Of 190 points that can be compared, 175 read as before, 5
are right instead of wrong, 2 right instead of within the fuzzy value, 4 are two walls that run on beyond the solid
instead of a wrong volume, and 4 (`s_bracket`) are refused. 58 of all 221 points are still wrong. The old values are
from a build that still had `8dcbe72`; every changed row of the sweep and the score was run again on `1ef24dc` and is
the same there, and key, subset and `open_rows` equal its tables row by row.

`00096099_fillet_8` shifted by its own tolerance (1.84e-6) along an axis gave all 5 booleans as `ok` with a-b 0.0031
where at least 0.0050 must remain; the worker who fixed it saw the fault at `d39b1a0` already. A block of pieces that
no shared edge gave a side took it from one point. Every such piece is now checked, and a-b is 0.00572 of 0.00578.
Pieces looked at for that reason alone are held within their loosest edge. `crank_cap.prt.hh.sat.stp` at `shift_1e-5`
oblique needs that: its 5 booleans are right in volume (a-b 0.0028276 of a swept slab of 0.0028240) but not ray-clean.
5 to 29 of about 20,000 ray stretches per operation are wrong, by up to 1.5e-6, on faces whose edges have a tolerance
of 8.8e-5.

That check alone refused 44 rows of the 147 parts that had been solved, all beyond the 52 cheapest, so the sweep did
not show it. 42 of them came back with the two commits after it (rippled faces, loosest edge). The other 2, of
`sample_round_1` at `shift_tol` along an axis, are justified refusals. The gate now also runs six parts that lost rows
(`00096099_fillet_8`, `crank_cap`, `moved_part_ark_1`, `00010906_chamfer_18`, `61343a1e`, `ad2d4754`) and
`sample_round_1`, at `shift_1e-5` and `shift_tol`: 91 valid / 49 refused / `0` WRONG of 140 (101 before the two rules
above). It also compares a-b, b-a, half of xor and half of union minus intersection with the slab the boundary sweeps.
Before the two rules above all 148 sets of these and the 52 parts that can be compared lay within a tenth, and the
sets of the seven parts still do; the wrong `00096099_fillet_8` was at 0.54 of its slab. Apart from those, 71
`shift_tol` sets were read as one solid, with a-b, b-a and xor empty, as the shift is within the tolerances; the
comparison says nothing about them.

Rims that cross at a real point and run within their tolerances up to it are one there. A rounding that begins a
little before its apex (`00228305_chamfer_10`: 0.5 degrees, a torus about the axis of the shift) crosses its copy
moved by 1e-5 along that axis at the apex; before it the two seam arcs lie 8.7e-8 apart between the same two
vertices, and the builder had two edges where the tolerances allow one. The pieces that sections cut off edges of
both operands between the same two vertices are now made one common block where each lies on the other, ends
included, within the tolerance of its edge and the fuzzy value. All five rows of that part at `shift_1e-5` along
the axis are solids; a rod with such an end was refused in all five operations from 0.3 to 1.1 degrees before the
apex and is solved up to the 2e-7 the tolerances give. No other of the 58 shifted parts and no key, subset or open
row has such pieces. A told ray search of the five rows (360 places, 4,082 of 4,100 rays readable) finds no fault: I
and U have no stray, those of a-b, b-a and xor reach 1.9e-8 beyond the operands, within the fuzzy value. At
`shift_1e-5` oblique the part runs into 60 s in all five operations, before as after.

A cut that ends beside the seam of a cone a hair above its apex ends on that seam. There 5.4e-4 in u are 3.5e-9 in
space, but the reach of the vertex in u and v was its tolerance over the fastest speed of the surface at three places,
3.3e-7, so the cut stayed loose and the cone was not parted. Each end of an edge use now takes the speed of the surface
at that end; the old measure stays where the reach would span half the face. `c3454fac` at `shift_1e-5` oblique: U,
b-a and xor refused -> solid, I and a-b as before without the second attempt as NURBS. A told ray search (368 places,
3,052 of 3,060 rays readable) finds nothing in the five; the direction of 54 of 56 (I), 60 of 80 (U), 56 of 69 (a-b),
51 of 67 (b-a) and 115 of 136 (xor) faces could be judged, all right. Nothing found is not a proof: rays do not see a
missing narrow wall that lies on a face of an operand.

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

An operand's volume can differ from OCCT's with the same solid read. Where faces stand off their edges (a loose file),
ours is the volume of the faces closed onto their edges (6b945b3) and does not move with the part; OCCT's GProp is of
the faces alone and moves with the origin. Our closure error bounds the difference. `judge.py` lists these parts in
`operand_volumes.tsv`, and with `--prev` the parts whose measured volume moved (`operands_moved.tsv`). A result may
differ from OCCT's by the operands' difference only as far as our closure error of each operand admits it. On three
parts OCCT's operand lies beyond that and their rows now read different: `main_block` (three cone faces),
`00290572_chamfer_12` (a cylinder face) and `zip_doorlatchvonduprin0001` (a cone and two sphere faces). The areas from
the file's own 3D loops are ours there (`c2_tools/wires`). With this rule and the recomputed `occt_operands.tsv` the
same results of `open_rows.tsv` read 97 / 26 / 31 / 5 (were 101 / 28 / 25 / 5).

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
