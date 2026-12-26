#pragma once

#include "brep.h"
#include <vector>

namespace laika_cpp::brep_fillet {

/// Edge to round by a rolling ball whose radius runs linearly along it.
struct Edge {
    int edge = -1; // Edge index.
    double radius = 0.0; // Radius of the ball at the edge's start.
    double radius_end = -1.0; // Radius at the edge's end, negative to keep it.
};

/// Return the solid with the edges rounded by a rolling ball, or throw where none is valid.
BRep fillet(const BRep& solid, const std::vector<Edge>& edges, double tolerance = 1e-7);

/// Return the solid with an edge blended by a tangent conic of fullness rho in (0, 1).
BRep conic(
    const BRep& solid,
    int edge,
    double first,
    double second,
    double rho,
    int face = -1,
    double tolerance = 1e-7
);

}
