#pragma once

#include "brep.h"

namespace laika_cpp::brep_thicken {

/// Thicken one regular trimmed open face using an offset support and exact ruled boundary walls.
BRep face(const BRep& source, double thickness, double tolerance = 1e-7);

/// Thicken a single- or multi-face sheet by `front` along its normals and `back` against them, with sharp or rounded convex creases.
BRep sheet(const BRep& source, double front, double back = 0.0, bool sharp = true, double tolerance = 1e-7);

}
