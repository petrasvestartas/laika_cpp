# Third-Party Notices

See also `NOTICE-OCCT.md` for clean-room algorithmic translations from Open CASCADE Technology (LGPL-2.1 with Open CASCADE Exception 1.0).

## springrep

Clean-room C++23 algorithmic adaptations in `src/brep_near.*`, `src/brep_offset.cpp`, `src/brep_hollow.cpp`, `src/brep_thicken.cpp`, `src/brep_tweak.cpp`, and `src/brep_draft.cpp` (Rossignac & Requicha 1986 Minkowski slab/tube/ball parallel-body offset, erosion, and colliding face-offset fallback, Farouki & Neff 1990 planar parallel-curve cusp and swallowtail trimming, moved-face plus rolling-ball blend solid offset and hollowing, sharp/rounded multi-face sheet thickening, neighbor-material surface-extension face deletion, and half-space closing drafts) reference algorithmic designs from `springrep` (<https://github.com/springcraft-ai/springrep>), licensed under either of Apache License, Version 2.0 or MIT License.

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
