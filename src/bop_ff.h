#pragma once

#include "brep.h"
#include <array>
#include <memory>
#include <vector>

namespace laika_cpp::bop_ff {

struct FaceCache;

/// Make a cache of the faces of two operands, each face prepared once for all its pairs.
std::shared_ptr<FaceCache> make_cache(const BRep& a, const BRep& b);

/// A section curve and its pcurves on both faces over one parameter range.
struct Curve {
    laika_cpp::Curve curve; // Section, a line or conic where a closed form has one.
    Curve2d pcurve_a; // Pcurve on the first face, in the true parameters of its surface.
    Curve2d pcurve_b; // Pcurve on the second face, in the true parameters of its surface.
    double tolerance = 0.0; // Bound of the distance to both surfaces.
    bool closed = false; // Whether the section ends where it starts.
    std::array<bool, 2> bound{}; // Whether its start and its end are vertices whatever meets there.
    double tangential = 0.0; // How far along the faces the section of two shallow planes may lie.
};

/// An isolated point where two faces touch.
struct Point {
    laika_cpp::Point point; // The point.
    laika_cpp::Point uv_a; // Its parameters on the first face.
    laika_cpp::Point uv_b; // Its parameters on the second face.
    double tolerance = 0.0; // Gap between the surfaces there.
};

/// The sections and points of two faces.
struct Result {
    bool same_domain = false; // The faces lie on one surface, curves and points are empty.
    bool alike = false; // Freeform faces run along each other, no section of them is drawn.
    bool unwalked = false; // A point where the surfaces meet lies on no section.
    bool certified = false; // The curves are exact by construction.
    std::vector<Curve> curves; // Section curves.
    std::vector<Point> points; // Isolated points.
};

/// Intersect two faces, sections kept through the points given; never throws.
Result intersect(
    const BRep& a,
    int face_a,
    const BRep& b,
    int face_b,
    double fuzzy,
    const std::vector<laika_cpp::Point>& through = {},
    FaceCache* cache = nullptr
);

}
