#pragma once

#include "brep.h"
#include <vector>

namespace laika_cpp::brep_draft {

/// Return the solid with faces leaned by an angle from the pull about the neutral plane.
BRep draft(
    const BRep& solid,
    const std::vector<int>& faces,
    const Vector& pull,
    const Point& neutral,
    double angle,
    double tolerance = 1e-7
);

}
