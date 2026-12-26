#pragma once

#include "brep.h"
#include <vector>

namespace laika_cpp::brep_near {

/// Find a point within a face and the normal out of the solid there; false where there is none.
bool face_interior_sample(
    const BRep& brep,
    int face,
    Point& point,
    Vector& outward
);

/// The solid between a face and its parallel at a distance, below zero on the inner side.
BRep slab(
    const BRep& brep,
    int face,
    double by,
    double tolerance = 1e-7
);

/// The solid within a radius of an edge, cut square at its ends.
BRep tube(
    const BRep& brep,
    int edge,
    double radius,
    double tolerance = 1e-7
);

/// A solid grown by a distance, or shrunk below zero, its edges rounded or left sharp.
BRep offset_solid(
    const BRep& source,
    double distance,
    double tolerance = 1e-7,
    bool sharp = false
);

/// A convex solid of flat faces grown by a distance, its edges and corners rounded.
BRep grown_convex_polyhedron(const BRep& source, double distance, double tolerance = 1e-7);

/// The wall of a solid open at some faces, outside it for a thickness above zero.
BRep hollow_solid(
    const BRep& source,
    const std::vector<int>& openings,
    double thickness,
    double tolerance = 1e-7,
    bool sharp = false
);

/// A sheet made thick in front and behind, its convex creases sharp or rounded.
BRep thicken_sheet(
    const BRep& sheet,
    double front,
    double back = 0.0,
    bool sharp = true,
    double tolerance = 1e-7
);

}
