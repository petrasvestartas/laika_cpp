#pragma once

#include "brep.h"
#include <array>
#include <stdexcept>
#include <string>
#include <utility>

namespace laika_cpp::brep_edge_frame {

inline void require(bool ok, const std::string& why) {
    if (!ok)
        throw std::runtime_error(why);
}

/// An edge of a solid with the two faces it lies between: `out` is 1 where the surface's normal points out of the solid, `use` 1 where the face's loop runs the edge forward as seen from outside.
struct Spine {
    Curve curve;
    std::array<int, 2> face;
    std::array<Surface, 2> surface;
    std::array<double, 2> out, use;
};

/// A point of the edge with its unit tangent and, for each face, the normal out of the solid and the direction into the face square to the edge.
struct Station {
    Point e;
    Vector t;
    std::array<Vector, 2> n, g;
};

/// The one edge that passes through a point; throws where none or several do.
int edge_at(const BRep& b, const Point& point, double tolerance = 1e-7);

/// The edge with its faces, `first` leading where it is one of them.
Spine spine(const BRep& b, int edge, int first = -1);

Station station(const Spine& s, double t);

/// The parameters of the surface's point closest to x: Surface::closest_parameters, stepped on across a seam of a closed surface where it stops at one.
std::pair<double, double> foot(const Surface& s, const Point& x);

/// The point of face i at straight distance d from the edge's point, in the plane square to the edge.
Point reach(const Surface& s, const Station& st, int i, double d);

}
