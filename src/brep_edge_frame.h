#pragma once

#include "brep.h"
#include <array>
#include <stdexcept>
#include <string>
#include <utility>

namespace laika_cpp::brep_edge_frame {

/// Throw the reason where a condition does not hold.
inline void require(bool ok, const std::string& why) {
    if (!ok)
        throw std::runtime_error(why);
}

/// An edge of a solid with the two faces it lies between.
struct Spine {
    Curve curve; // Curve of the edge.
    std::array<int, 2> face; // Face indices.
    std::array<Surface, 2> surface; // Surfaces of the faces.
    std::array<double, 2> out; // 1 where the surface normal points out of the solid, else -1.
    std::array<double, 2> use; // 1 where the face's loop runs the edge forward, else -1.
};

/// A point of the edge with the directions of its faces.
struct Station {
    Point e; // Point of the edge.
    Vector t; // Unit tangent.
    std::array<Vector, 2> n; // Normal of each face out of the solid.
    std::array<Vector, 2> g; // Direction into each face, square to the edge.
};

/// The one edge that passes through a point; throws where none or several do.
int edge_at(const BRep& b, const Point& point, double tolerance = 1e-7);

/// The edge with its faces, `first` leading where it is one of them.
Spine spine(const BRep& b, int edge, int first = -1);

/// The point and directions of the edge at a parameter.
Station station(const Spine& s, double t);

/// The parameters of the surface's point closest to x, stepped on across a seam.
std::pair<double, double> foot(const Surface& s, const Point& x);

/// The point of face i at distance d from the edge's point, in the plane square to the edge.
Point reach(
    const Surface& s,
    const Station& st,
    int i,
    double d
);

}
