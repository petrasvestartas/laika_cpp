#pragma once

#include "curve.h"
#include "surface.h"
#include <functional>
#include <utility>
#include <vector>

namespace laika_cpp::intersection_analytic {

/// A section curve and its pcurves, all three on the parameter of the curve.
struct Section {
    Curve curve; // A conic, or a fitted curve of degree seven.
    Curve2d on_a; // Pcurve on the first surface.
    Curve2d on_b; // Pcurve on the second surface.
    bool tangent = false; // The surfaces touch along the curve.
    double fit = 0.0; // Measured distance of a fitted curve from both surfaces.
    double deviation_a = 0.0; // Measured distance of on_a from the curve.
    double deviation_b = 0.0; // Measured distance of on_b from the curve.
};

/// An isolated point of two surfaces, or of a curve and a surface.
struct Hit {
    Point point; // The point.
    double t = 0.0; // Parameter on the curve.
    std::pair<double, double> uv_a; // Parameters on the first or only surface.
    std::pair<double, double> uv_b; // Parameters on the second surface.
    bool tangent = false; // The inputs only touch there.
};

/// All sections and points of a pair.
struct Result {
    bool done = false; // A closed form applies and measures within the tolerance.
    int coincident =
        0; // One surface with equal (1) or opposite (-1) normals, or a curve on the surface (1).
    std::vector<Section> curves; // Section curves.
    std::vector<Hit> points; // Isolated points.
};

/// Intersect two analytic surfaces, without the conics wanted refuses, gaps up to slack touching.
Result surface_surface(
    const Surface& a,
    const Surface& b,
    double tolerance,
    double slack = 1e-13,
    const std::function<bool(const Curve&)>& wanted = {}
);

/// Whether two equal tori on parallel axes lie so close that four circles are their sections.
bool mirrored_tori(const Surface& a, const Surface& b, double tolerance);

/// Intersect a line, circle or ellipse with a plane, cylinder, cone, sphere or torus.
Result curve_surface(const Curve& curve, const Surface& surface, double tolerance);

}
