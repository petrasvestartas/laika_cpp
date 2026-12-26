#pragma once

#include "nurbscurve.h"
#include <string>
#include <vector>

namespace laika_cpp::curve_intersection {

/// A point two curves share.
struct Hit {
    Point point; // Midpoint of the two curve points.
    double a; // Parameter on the first curve.
    double b; // Parameter on the second curve.
    bool tangent; // The curves touch without crossing.
};

/// A range over which two curves coincide.
struct Overlap {
    double a0; // Start on the first curve.
    double a1; // End on the first curve.
    double b0; // Parameter on the second curve at a0.
    double b1; // Parameter on the second curve at a1, below b0 when the curves run opposite.
};

/// All shared points and ranges of two curves.
struct Result {
    std::vector<Hit> points; // Isolated shared points in order of the first curve.
    std::vector<Overlap> overlaps; // Shared ranges in order of the first curve.
    bool complete = true; // Every shared point and range was found.
    std::string failure; // Why the result is incomplete.
};

/// Intersect bounded positive rational curves, retaining both parameters and oriented overlap intervals.
Result intersect(const NurbsCurve& a, const NurbsCurve& b, double tolerance = 1e-7);

/// Cut [first, last] from the spans around it exactly as NurbsCurve::trim, false when the whole curve is needed.
bool trim_piece(
    const NurbsCurve& curve,
    double first,
    double last,
    NurbsCurve& piece
);

/// Cut [first, last] via trim_piece when possible, otherwise trim a copy of the whole curve.
inline bool trimmed_piece(
    const NurbsCurve& curve,
    double first,
    double last,
    NurbsCurve& out
) {

    if (trim_piece(
        curve,
        first,
        last,
        out
    ))
        return true;

    out = curve;

    return out.trim(first, last);
}

}
