#pragma once

#include "nurbscurve.h"
#include "nurbssurface.h"
#include <string>
#include <vector>

namespace laika_cpp::curve_surface_intersection {

/// A point on both the curve and the surface.
struct Hit {
    Point point; // Point on the curve.
    double t; // Parameter on the curve.
    double u; // First parameter on the surface.
    double v; // Second parameter on the surface.
    bool tangent; // The curve touches without crossing.
};

/// A range of the curve that lies on the surface.
struct Overlap {
    double t0; // Start on the curve.
    double t1; // End on the curve.
    NurbsCurve pcurve; // The range in surface parameters.
};

/// All shared points and ranges of a curve and a surface.
struct Result {
    std::vector<Hit> points; // Isolated shared points in order of the curve.
    std::vector<Overlap> overlaps; // Shared ranges.
    bool complete = true; // Every shared point and range was found.
    std::string failure; // Why the result is incomplete.
};

/// Answer to whether a curve and its pcurve agree.
enum class ParameterMatch {
    Matched, // Certified within the tolerance.
    Mismatched, // A certified point lies beyond the tolerance.
    Unresolved // Neither could be certified.
};

/// Where a certificate stopped, a proposal for refinement and never a proof.
struct ParameterFailure {

    /// Step that stopped the certificate.
    enum class Kind {
        None, // No failure.
        EndpointResidual, // An end lies beyond the tolerance.
        Partition, // No common partition of the parameters.
        PointResidual, // A point lies beyond the tolerance.
        Bound, // The bound of an interval exceeds the tolerance.
        RefinementLimit, // An interval was halved too often.
        WorkLimit // Too many intervals.
    };

    Kind kind = Kind::None; // Step that failed.
    bool has_interval = false; // The interval fields are set.
    bool has_point = false; // The point fields are set.
    double normalized_lo = 0; // Interval start in [0, 1].
    double normalized_hi = 0; // Interval end in [0, 1].
    double normalized_point = 0; // Point parameter in [0, 1].
    std::pair<double, double> curve_interval{}; // Interval in the domain of the curve, rounded.
    std::pair<double, double> pcurve_interval{}; // Interval in the domain of the pcurve, rounded.
    double curve_point = 0; // Point parameter on the curve, rounded.
    double pcurve_point = 0; // Point parameter on the pcurve, rounded.
};

namespace parameter_diagnostics {

/// Counts of the partition work of the certificates run while active points here.
struct Partition {
    size_t calls = 0; // Partitions asked for.
    size_t cuts = 0; // Cuts of the last one.
    size_t world_spans = 0; // Spans of its curve.
    size_t pcurve_spans = 0; // Spans of its pcurve.
    bool normalized = false; // Its domains could be normalized.
};

inline thread_local Partition* active = nullptr;

}

/// Certify that a curve and its pcurve agree at every normalized parameter.
ParameterMatch same_parameter(
    const NurbsCurve& curve,
    const NurbsCurve& pcurve,
    const NurbsSurface& surface,
    double tolerance = 1e-7,
    std::string* diagnostic = nullptr,
    ParameterFailure* failure = nullptr
);

/// Extend the certificate the active memo holds of a curve and its pcurve to a piece cut from them.
void inherit(
    const NurbsCurve& piece,
    const NurbsCurve& piece_pcurve,
    const NurbsCurve& curve,
    const NurbsCurve& pcurve,
    const NurbsSurface& surface,
    double tolerance
);

/// Intersect a bounded curve and surface with positive weights, on their own parameters.
Result intersect(const NurbsCurve& curve, const NurbsSurface& surface, double tolerance = 1e-7);

}
