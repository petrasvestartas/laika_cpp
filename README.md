# laika_cpp

Undo, history and purge: [docs/history.md](docs/history.md).

## Fast Local Development

```bash
./bash/run_cpp_main.sh      # Build + run main.cpp (~6 sec)
./bash/test_cpp.sh          # Build + run tests (~8 sec)
./bash/test_cpp.sh --clean  # Force cmake reconfigure (after CMakeLists.txt changes)
```

**Note:** Scripts skip cmake configure if `build/` exists. Use `--clean` after modifying CMakeLists.txt.

## Build

```bash
cd laika_cpp
cmake -B build
cmake --build build --config Release --parallel
```

## Build Speed Optimizations

Two optimizations are enabled by default: **Unity Build** and **Precompiled Headers (PCH)**.

### Unity Build

Combines multiple `.cpp` files into single compilation units. Headers are parsed once per batch instead of once per file.

### Precompiled Headers

Stable STL headers are pre-parsed once and reused. Defined in `src/pch.h`.

### Active Development Workflow

Files under active development should be **excluded from Unity Build** for faster single-file iteration.

| Task | Action |
|------|--------|
| Start developing a class | Add `.cpp` to `UNITY_BUILD_EXCLUDE` in CMakeLists.txt |
| Finish developing a class | Remove from `UNITY_BUILD_EXCLUDE` |
| Modify `src/pch.h` | Delete `build/CMakeFiles` to force PCH rebuild |

### Disable Optimizations

```bash
cmake -B build -DENABLE_UNITY_BUILD=OFF -DENABLE_PCH=OFF
```

### PCH Guidelines

- Only add stable STL/external headers to `src/pch.h`
- Do NOT add project headers under active development
- Do NOT add headers that change frequently

## Unfinished BRep work

The native BRep booleans were written in a Claude Fable cloud session during the week of
2026-11-23. The session ran out of tokens before the work was done. Its last commit is from
2026-11-27, 02:09: *"bop: pcurves refined to the edge, section vertices cut existing blocks…"*.
The checklist is in [TODO.md](TODO.md).

### Where the booleans stand

| Benchmark | Result | Left |
|---|---|---|
| STEP corpus subset, equal to OCCT by counts | 134 / 145 | 11 |
| STEP corpus subset, equal to OCCT by geometry | 131 / 145 | 14 |
| STEP corpus subset, failing outright | 1 | 1 |
| STEP corpus subset, drawing correctly | 139 / 145 | 6 |
| Primitive rows equal to OCCT | 65 / 75 | 10 |
| Key real booleans equal to OCCT | 26 / 30 | 4 |

### What was not finished

1. **The remaining boolean cases** in the table above. `Pump_TopCover#rot5z` b−a stopped
   closing through the NURBS bridge on 2026-11-26 and was not checked again.
2. **The acceptance gates** from `docs/native_brep_plan.md`: public API, topology, full pcurves,
   volume and occupancy, Viewer images of the freeform chairs, and clean CI on Windows, Linux
   and macOS.
3. **Speed:** `volume_exact` runs past its work budget on some torus results, and drilled block
   against torus takes about 280 s per mode.
4. **Per-case results:** `laika_data/brep_boolean_bench/results` holds the 2026-11-14 run. The
   2026-11-26/27 numbers above exist only in commit messages, so the benchmark has to be rerun
   to see which cases are left.
5. **Offsets, hollowing and thickening:** paused by the plan until the booleans are accepted.
6. **Ports** of the analytic surfaces, curves and boolean core to `laika_rs` and `laika_py`.
