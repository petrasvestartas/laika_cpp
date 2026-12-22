#pragma once

#include "brep.h"

namespace laika_cpp::brep_hollow {

/// Hollow a solid to a wall thickness, open at the listed faces.
BRep shape(
    const BRep& source,
    const std::vector<int>& openings,
    double thickness,
    double tolerance,
    bool sharp = false
);

}
