#pragma once

#include "intersection_analytic.h"
#include <vector>

namespace laika_cpp::intersection_sweep {

/// Point where two curves of one plane meet.
struct Hit2d {
    Point point; // Meeting point.
    double a = 0.0; // Parameter on the first curve.
    double b = 0.0; // Parameter on the second curve.
    bool tangent = false; // Whether they touch without crossing.
};

/// Meeting points of two curves of one plane.
struct Result2d {
    bool done = false; // Whether the points are complete.
    bool coincident = false; // Whether the curves run along each other.
    std::vector<Hit2d> points; // Meeting points.
};

/// Intersect two curves of one plane, analytic ones whole in closed form, NURBS numerically.
Result2d curve_curve(const Curve2d& a, const Curve2d& b, double tolerance);

/// Intersect a revolution or extrusion with a surface in closed form, not done for other pairs.
intersection_analytic::Result surface_surface(
    const Surface& a,
    const Surface& b,
    double tolerance
);

}
