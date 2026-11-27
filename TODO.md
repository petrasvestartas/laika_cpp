# TODO — BRep booleans

This holds the native BRep boolean work from the Claude Fable cloud session
(`session_cpp` branch `claude/clever-ramanujan-dkse3b`, last commit 2026-11-27),
merged with `main` and renamed from Session to Laika.

## Status at the last commit (2026-11-27)

| Benchmark | Result | Left |
|---|---|---|
| STEP corpus subset, equal to OCCT by counts | 134 / 145 | 11 |
| STEP corpus subset, equal to OCCT by geometry | 131 / 145 | 14 |
| STEP corpus subset, failing outright | 1 | 1 |
| STEP corpus subset, drawing correctly (2026-11-26) | 139 / 145 | 6 |
| Primitive rows equal to OCCT (2026-11-26) | 65 / 75 | 10 |
| Key real booleans equal to OCCT (2026-11-19) | 26 / 30 | 4 |

## Left to do

### Booleans
- [ ] Fix the 1 case in the 145-case subset that still fails.
- [ ] Close the remaining 11 cases that differ from OCCT by counts, then the 14 by geometry.
- [ ] Fix the 6 subset results that do not draw correctly.
- [ ] Bring the last 10 primitive rows and the last 4 key real booleans level with OCCT.
- [ ] Check `Pump_TopCover#rot5z` b−a: it stopped closing through the NURBS bridge on 2026-11-26.

### Open since the 2026-11-12 checkpoint
- [ ] `volume_exact` exceeds its fixed work budget on some torus results whose fitted pcurves have hundreds of spans.
- [ ] Speed: drilled block against torus takes about 280 s per mode.
- [ ] Viewer images of the chairs.

### Before calling it done
- [ ] Build and run the full suite. `main` was merged in; the one conflict
      (`src/remesh_cdt_test.cpp`, two new tests in the same place) was resolved by keeping both.
- [ ] CI green on Linux, Windows and macOS.

### Next
- [ ] Rerun `laika_data/brep_boolean_bench` to get the per-case list; the saved results are from 2026-11-14.
- [ ] Offsets, hollowing and thickening, once the booleans are accepted (paused by the plan).
- [ ] Port the analytic surface/curve types (`Surface`, `Curve`, `Curve2d`) and the boolean core to `laika_rs` and `laika_py`.
- [ ] Update `docs/native_brep_plan.md` with the final status, and remove its local machine paths (`C:/pc/tmp/...`).
