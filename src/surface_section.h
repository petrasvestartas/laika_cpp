#pragma once

#include "nurbssurface.h"
#include "plane.h"
#include "surface_point_preimages.h"
#include <array>
#include <optional>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

namespace laika_cpp::surface_section {

/// Rulings and their pcurves on a plane holding the extrusion direction, none for other surfaces.
std::optional<std::vector<std::pair<NurbsCurve, NurbsCurve>>> ruling_plane(
    const NurbsSurface& surface,
    const Plane& plane,
    double tolerance
);

/// Exact sections of an extrusion by a plane and their pcurves, none for unsupported geometry.
std::optional<std::vector<std::pair<NurbsCurve, NurbsCurve>>> extrusion_plane(
    const NurbsSurface& surface,
    const Plane& plane,
    double tolerance = 1e-7
);

/// Both crossing lines of two bilinear graphs over one affine footprint, none where unproved.
std::optional<std::vector<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>>> bilinear_crossing(
    const NurbsSurface& first,
    const NurbsSurface& second,
    double tolerance
);

/// How much of two original domains a section is proved to cover.
enum class Coverage {
    Unverified, // Not examined.
    OriginalDomainExcluded, // Proved without contact.
    GlobalContactPoint, // Proved to touch in one point.
    LegacyLocusOnly, // Curves found, completeness unproved.
    CoincidentUnverified, // One surface, unproved.
    Unresolved, // A subdomain stayed undecided.
};

/// Whether a coverage is a proof over the full domains.
inline bool qualified(Coverage coverage) {
    return coverage == Coverage::OriginalDomainExcluded || coverage == Coverage::GlobalContactPoint;
}

/// Name of a coverage in snake case.
inline std::string_view coverage_name(Coverage coverage) {

    if (coverage == Coverage::OriginalDomainExcluded)
        return "original_domain_excluded";

    if (coverage == Coverage::GlobalContactPoint)
        return "global_contact_point";

    if (coverage == Coverage::LegacyLocusOnly)
        return "legacy_locus_only";

    if (coverage == Coverage::CoincidentUnverified)
        return "coincident_unverified";

    if (coverage == Coverage::Unresolved)
        return "unresolved";

    return "unverified";
}

/// A contact point of two surfaces.
struct PointEvent {
    Point point; // In space.
    Point first; // A parameter pair on the first surface, not every preimage.
    Point second; // A parameter pair on the second surface, not every preimage.
    std::array<double, 4> exact_witness{}; // Homogeneous control before rounding.
    surface_point_preimages::Result first_preimages{}; // Preimages on the first surface.
    surface_point_preimages::Result second_preimages{}; // Preimages on the second surface.
};

/// The section of two surfaces.
struct Result {
    std::vector<std::tuple<NurbsCurve, NurbsCurve, NurbsCurve>> curves; // Curve and two pcurves.
    std::vector<PointEvent> points; // Contact points.
    bool coincident = false; // Whether the two are one surface.
    bool complete = false; // Whether the search ran to its end; see coverage for proof.
    Coverage coverage = Coverage::Unverified; // Proof over the full domains.
    std::string failure; // Reason where not complete.
    std::array<double, 8> unresolved_domains{}; // Original u and v ranges left undecided.

    /// Whether the search ended with a proof over the full domains.
    bool world_coverage_complete() const {
        return complete && qualified(coverage);
    }
};

/// Section of two surfaces with its coverage; curves without a proof are marked as such.
Result intersect(const NurbsSurface& first, const NurbsSurface& second, double tolerance = 1e-7);

}
