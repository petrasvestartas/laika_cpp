#pragma once

#include "bop_ds.h"
#include "brep.h"
#include "brep_face_boundary.h"
#include "flat_bvh.h"
#include "surface_ray.h"
#include <array>
#include <optional>
#include <vector>

namespace laika_cpp::brep_classify {

// ═══════════════════════════════════════════════════════════════════════════
// Classification types
// ═══════════════════════════════════════════════════════════════════════════

/// Topological point or trim classification outcome.
enum class State {
    Outside, // Strictly outside the face or solid.
    Inside, // Strictly inside the face or solid.
    Boundary, // Within tolerance of a trimming curve, edge, or face.
    Unknown // Undecided due to degeneracy or tolerance limits.
};

/// Certified intersection of a directed ray with one trimmed BRep face.
struct RayHit {
    Point point; // World-space intersection point.
    double distance = 0.0; // Signed distance along unit ray direction.
    double u = 0.0; // Surface U parameter at hit.
    double v = 0.0; // Surface V parameter at hit.
    int face = -1; // Intersected BRep face index.
    int crossing = 0; // Oriented shell crossing sign (+1, -1, or 0).
    State trim = State::Unknown; // Face UV trim classification at hit.
    std::array<double, 2> distance_enclosure{}; // Certified [lo, hi] distance interval.
};

/// Complete or partial ray-BRep intersection result across all faces.
struct RayResult {
    std::vector<RayHit> hits; // Hits sorted by increasing ray distance.
    bool complete = true; // True when every candidate root and trim resolved.
    std::string failure; // Diagnostic message when complete is false.
    int unresolved_face = -1; // Face index where resolution failed, or -1.
    std::array<double, 4> unresolved_domain{}; // Parameter box [u0, u1, v0, v1] of failure.
};

/// End heights and cut pcurves of one loop of a face.
struct Loop {
    std::vector<std::array<double, 2>> ends; // Endpoint V heights per pcurve.
    std::vector<NurbsCurve> cuts; // Pcurves over their active intervals, empty where whole.
};

/// Prepared per-face boundary data and orientation for repeated queries.
struct Face {
    brep_face_boundary::Result boundary; // Extracted NURBS wire pcurve boundary.
    std::vector<Loop> loops; // End heights and cut pcurves per wire.
    std::optional<bop::Region> region; // Lazily built native UV loop classifier.
    BRepOrientation orientation = BRepOrientation::Forward; // Composed face orientation in solid.
    bool active = false; // True when face participates in solid boundary.
};

/// Pre-indexed BRep model with BVH and surface forms for repeated queries.
struct Solid {
    const BRep& brep; // Referenced immutable BRep model.
    bool solid = false; // True when model forms closed oriented solids.
    bool valid = false; // True when model passed topological validation.
    bool native = false; // True when using native analytic/UV region fast path.
    double tol = 1e-7; // Working 3D classification tolerance.
    mutable std::vector<Face> faces; // Prepared per-face boundary states.
    std::vector<std::array<xyz, 2>> boxes; // Per-surface 3D control-hull boxes.
    std::vector<int> canonical_support; // Canonical surface index deduplicating geometry.
    FlatBvh bvh; // Bounding-volume hierarchy over face boxes.
    mutable std::vector<std::optional<surface_ray::Form>> forms; // Cached implicit surface forms.

    /// Prepare BRep model with certified NURBS face boundaries.
    explicit Solid(const BRep& model, bool boundaries = true);

    /// Prepare BRep model for fast native analytic and UV region classification.
    Solid(const BRep& model, double tolerance, bool trusted_solid);
};

// ═══════════════════════════════════════════════════════════════════════════
// Point and ray queries
// ═══════════════════════════════════════════════════════════════════════════

/// Choose +X parity-ray V height near height avoiding all pcurve endpoints.
double clear_ray_height(
    const std::vector<const NurbsCurve*>& loop,
    double height,
    double tolerance
);

/// Classify UV point against NURBS trimming wires of face in brep.
State face_uv(
    const BRep& brep,
    int face,
    const Point& uv,
    double tolerance
);

/// Classify UV point against a pre-extracted face boundary.
State face_uv(
    const brep_face_boundary::Result& boundary,
    const Point& uv,
    double tolerance
);

/// Intersect forward ray with trimmed faces of brep.
RayResult ray(
    const BRep& brep,
    const Point& origin,
    const Vector& direction,
    double tolerance
);

/// Classify 3D point query against closed oriented solid shells of brep.
State point(const BRep& brep, const Point& query, double tolerance);

/// Classify UV point against face of a pre-indexed Solid.
State face_uv(
    const Solid& solid,
    int face,
    const Point& uv,
    double tolerance
);

/// Intersect forward ray with trimmed faces of a pre-indexed Solid.
RayResult ray(
    const Solid& solid,
    const Point& origin,
    const Vector& direction,
    double tolerance
);

/// Classify 3D point query against a pre-indexed Solid.
State point(const Solid& solid, const Point& query, double tolerance);

}
