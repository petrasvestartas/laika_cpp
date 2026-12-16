#pragma once

#include "brep.h"
#include <string>
#include <vector>

namespace laika_cpp::brep_make {

/// One use of an edge by a loop, with the surface parameters where the use starts and ends, on the turn of a period the face lies on (a plane reads neither). `straight` says the edge runs evenly along the straight line between the two, as a degenerated edge always does.
struct Use {
    int edge = -1;
    BRepOrientation orientation = BRepOrientation::Forward;
    Point from, to;
    bool straight = false;
    const Curve2d* given = nullptr; // the pcurve itself, in the edge's own parameter, where the caller has it
};

/// A face on a surface of `b` from loops walked with the solid's outside toward the viewer and the face on the left. Every pcurve is made here: the exact image on a plane, the straight line of a straight use, true_pcurve elsewhere; an edge used both ways is a seam. The domain of a plane, cylinder, cone, sphere or torus becomes the loops' extent and the outer loop comes first. The reference carries the orientation under which the surface normal points out. Throws where an edge lies off the surface by more than the tolerance.
BRepRef face(BRep& b, int surface, std::vector<std::vector<Use>> loops, double tolerance = 1e-7);

/// Throws with brep_check's report where `b` is not valid.
void checked(const BRep& b, const std::string& what);

/// The faces as one closed shell of a solid, checked.
void solid(BRep& b, const std::vector<BRepRef>& faces, const std::string& what);

}
