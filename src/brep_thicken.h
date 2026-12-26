#pragma once

#include "brep.h"

namespace laika_cpp::brep_thicken {

/// Thicken one trimmed open face into a solid with ruled walls along its boundary.
BRep face(const BRep& source, double thickness, double tolerance = 1e-7);

/// Thicken a sheet by `front` along its normals and `back` against them, creases sharp or rounded.
BRep sheet(
    const BRep& source,
    double front,
    double back = 0.0,
    bool sharp = true,
    double tolerance = 1e-7
);

}
