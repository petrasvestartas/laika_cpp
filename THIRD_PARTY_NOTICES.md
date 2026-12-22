# Third-Party Notices

See also `NOTICE-OCCT.md` for clean-room algorithmic translations from Open CASCADE Technology (LGPL-2.1 with Open CASCADE Exception 1.0).

## springrep

Clean-room C++23 algorithmic adaptations in `src/brep_near.*`, `src/brep_offset.cpp`, `src/brep_hollow.cpp`, `src/brep_thicken.cpp`, `src/brep_tweak.cpp`, `src/brep_draft.cpp`, `src/brep_sweep.cpp`, `src/brep_sweep_solid.cpp`, and `src/brep_sweep_contour.h` (Rossignac & Requicha 1986 Minkowski slab/tube/ball parallel-body offset, erosion, and colliding face-offset fallback, Farouki & Neff 1990 planar parallel-curve cusp and swallowtail trimming, moved-face plus rolling-ball blend solid offset and hollowing, sharp/rounded multi-face sheet thickening, neighbor-material surface-extension face deletion, half-space closing drafts, and steady-motion characteristic-curve solid sweeps with fold refusal and meeting-axis spherical circle revolution) reference algorithmic designs from `springrep` (<https://github.com/springcraft-ai/springrep>), licensed under either of Apache License, Version 2.0 or MIT License.

`src/brep_sweep_gear.cpp` (`brep_sweep::generate`: the solid swept under a general motion of one parameter, its boundary taken from the paths of corners, the envelopes of sides where the normal is square to the velocity, and the end positions, cut where they cross and fitted as NURBS) follows the same clean-room way the algorithmic design of `springrep`'s `src/sweep/solid/moving.rs` and `motion.rs`.

```text
MIT License

Copyright (c) 2026 Springcraft, Inc.

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```
