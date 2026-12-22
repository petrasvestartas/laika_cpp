#pragma once

#include "brep.h"
#include <string>
#include <vector>

namespace laika_cpp::brep_make {

/// One use of an edge by a loop, with the surface parameters where the use starts and ends.
struct Use {
    int edge = -1; // Edge index.
    BRepOrientation orientation = BRepOrientation::Forward; // Direction the loop runs the edge.
    Point from; // Surface parameters where the use starts.
    Point to; // Surface parameters where the use ends.
    bool straight = false; // Whether the edge runs evenly along the line between them.
    const Curve2d* given = nullptr; // Pcurve in the edge's own parameter, where the caller has it.
};

/// A face from loops walked with the face on the left as seen from outside the solid.
BRepRef face(
    BRep& b,
    int surface,
    std::vector<std::vector<Use>> loops,
    double tolerance = 1e-7
);

/// Throws with brep_check's report where `b` is not valid.
void checked(const BRep& b, const std::string& what);

/// The faces as one closed shell of a solid, checked.
void solid(BRep& b, const std::vector<BRepRef>& faces, const std::string& what);

}
