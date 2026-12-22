#pragma once

#include "brep.h"
#include "surface_section.h"
#include <array>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace laika_cpp::brep_section {

/// A point where a curve meets a face.
struct CurveHit {
    Point point; // In space.
    int face; // Face met.
    double t; // Parameter on the curve.
    double u; // First parameter on the face.
    double v; // Second parameter on the face.
    bool tangent; // The curve touches without crossing.
};

/// A range of a curve that lies on a face.
struct CurveSpan {
    int face; // Face the range lies on.
    double first; // Start on the curve.
    double last; // End on the curve.
    NurbsCurve pcurve; // The range in face parameters.
};

/// All points and ranges a curve shares with the faces of a solid.
struct CurveResult {
    std::vector<CurveHit> points; // Points in order of the curve.
    std::vector<CurveSpan> overlaps; // Ranges.
    bool complete = true; // Whether all were found.
    std::string failure; // Reason where not complete.
};

/// A curve two faces share.
struct FaceCurve {
    int first_face; // Face of the first operand.
    int second_face; // Face of the second operand.
    NurbsCurve world; // In space.
    NurbsCurve first_pcurve; // In parameters of the first face.
    NurbsCurve second_pcurve; // In parameters of the second face.
    bool touching = false; // The surfaces part again either side, so it bounds no material.
    bool interior = false; // Strictly inside both faces at its middle.
    std::array<int, 2> nodes = {-1, -1}; // Node at each end, joint j as nodes.size() + j, else -1.
};

/// Two faces whose surfaces coincide, their common area not yet trimmed.
struct FaceOverlap {
    int first_face; // Face of the first operand.
    int second_face; // Face of the second operand.
};

/// One use of an edge by a wire of a face; both uses of a seam are kept.
struct EdgeUse {
    int face = -1; // Face.
    int wire = -1; // Wire of the face.
    int occurrence = -1; // Place in the wire.
    int pcurve = -1; // Curve in the parameters of the face.
    BRepOrientation orientation = BRepOrientation::Forward; // Of the edge in the wire.
    BRepOrientation wire_orientation = BRepOrientation::Forward; // Of the wire in the face.
};

/// Why an incidence stayed unresolved.
enum class FailureKind {
    None, // No failure.
    InactiveBoundaryUse, // An internal, external or pcurveless edge use.
    UnrepresentedDegenerateUse, // A pole or apex whose contact is undecided.
    CurvePointOwnership, // A point not proved to lie on its curve.
};

/// An edge use whose part in the section is not decided.
struct UnresolvedIncidence {
    FailureKind kind = FailureKind::None; // Reason.
    int operand = -1; // Operand of the edge.
    int edge = -1; // Edge.
    EdgeUse use; // Its use.
};

/// Failure of the inventory at one edge use.
struct InventoryError : std::runtime_error {
    UnresolvedIncidence incidence; // Where it failed.

    /// Construct from a message and the edge use.
    InventoryError(const std::string& message, UnresolvedIncidence source)
        : std::runtime_error(message),
        incidence(std::move(source)) {}
};

/// A section curve that passes through an event.
struct CurveOwnership {
    size_t curve = 0; // Section curve.
    double source_parameter = 0; // Parameter on the edge.
    double target_parameter = 0; // Parameter on the section curve.
};

/// A point where an edge of one operand meets a face of the other.
struct BoundaryEvent {
    int operand = -1; // Operand of the edge.
    int edge = -1; // Edge.
    int vertex = -1; // Vertex of that operand where the event is an end of the edge.
    CurveHit hit; // Where the edge meets the face.
    std::vector<EdgeUse> uses; // Uses of the edge by the face it was met from.
    std::vector<CurveOwnership> owners; // Section curves through it.
    bool isolated = true; // Whether no section curve passes through it.
    bool inside = false; // The edge crosses the face strictly inside it.
};

/// A single point two surfaces share.
struct SupportPoint {
    int first_face = -1; // Face of the first operand.
    int second_face = -1; // Face of the second operand.
    surface_section::PointEvent event; // The shared point.
    Point first_inside; // Its parameters inside the first face.
    Point second_inside; // Its parameters inside the second face.
    surface_point_preimages::Membership first_membership =
        surface_point_preimages::Membership::Unresolved; // Whether the first face holds it.
    surface_point_preimages::Membership second_membership =
        surface_point_preimages::Membership::Unresolved; // Whether the second face holds it.
    bool retained = false; // Whether both faces hold it.
    bool isolated = true; // Whether no section curve ends in it.
};

/// A degenerate edge, as a pole, met by a shared point.
struct UVOnlyIncidence {
    int operand = -1; // Operand of the edge.
    int edge = -1; // Degenerate edge.
    int vertex = -1; // Its vertex.
    size_t support_point = 0; // Shared point.
    std::vector<EdgeUse> uses; // Uses of the edge.
    std::vector<NurbsCurve> pcurves; // Pcurve of each use.
};

/// A degenerate edge at a node that no section curve has split yet.
struct UnrepresentedUVIncidence {
    int operand = -1; // Operand of the edge.
    int edge = -1; // Degenerate edge.
    int vertex = -1; // Its vertex.
    size_t node = 0; // Node at that vertex.
    EdgeUse use; // Use of the edge.
    std::pair<double, double> pcurve_domain{}; // Domain of the use's pcurve.
};

/// How far the section of one pair of faces is proved.
struct PairCoverage {
    int first_face = -1; // Face of the first operand.
    int second_face = -1; // Face of the second operand.
    surface_section::Coverage support = surface_section::Coverage::Unverified; // Of the surfaces.
    bool trim_ownership_complete = false; // Whether trimming to both faces is proved.
    std::array<double, 8> unresolved_domains{}; // Original u and v ranges left undecided.
    std::string failure{}; // Reason where not proved.

    /// Whether surfaces and trimming are both proved.
    bool qualified() const {
        return surface_section::qualified(support) && trim_ownership_complete;
    }
};

/// A point where events of the section meet.
struct PointNode {
    Point point; // In space.
    std::vector<size_t> boundary_events; // Events of edges.
    std::vector<size_t> support_points; // Shared points of surfaces.
    std::vector<size_t> uv_only_incidences; // Degenerate edges met by them.
    std::vector<size_t> unrepresented_uv_incidences; // Degenerate edges not split yet.
    bool isolated = true; // Whether no section curve passes through it.
};

/// A point where a section curve crosses the boundary of a face.
struct OriginalTrimEvent {
    int wire = -1; // Wire crossed.
    int occurrence = -1; // Place of the edge in the wire.
    int operand = -1; // Operand of the face.
    int face = -1; // Face.
    int edge = -1; // Edge crossed.
    int pcurve = -1; // Its pcurve.
    BRepOrientation orientation = BRepOrientation::Forward; // Of the edge in the wire.
    double section_parameter = 0; // Parameter on the section curve.
    double boundary_parameter = 0; // Parameter on the pcurve.
    bool overlap_endpoint = false; // Whether it ends a common range.
};

/// A section curve before trimming with every crossing of the two boundaries.
struct OriginalTrimLaw {
    FaceCurve original; // Untrimmed curve.
    std::vector<OriginalTrimEvent> events; // Crossings.
};

/// Everything the faces of two solids share.
struct FaceResult {
    std::vector<OriginalTrimLaw> original_trim_laws; // Section curves before trimming.
    std::vector<FaceCurve> curves; // Trimmed curves of every pair of faces.
    std::vector<FaceOverlap> overlaps; // Pairs on one surface.
    std::vector<BoundaryEvent> boundary_events; // Edges meeting faces, ends of curves too.
    std::vector<SupportPoint> support_points; // Single points surfaces share.
    std::vector<UVOnlyIncidence> uv_only_incidences; // Degenerate edges met by them.
    std::vector<UnrepresentedUVIncidence> unrepresented_uv_incidences; // Those not split yet.
    std::vector<PointNode> nodes; // Points where events meet.
    std::vector<PairCoverage> coverage; // Proof for each pair of faces.
    std::vector<UnresolvedIncidence> unresolved_incidences; // Where the inventory failed.
    std::vector<size_t> curve_representatives; // One curve of each group with one range.
    std::vector<size_t> curve_representative; // Representative of each curve.
    std::array<std::vector<int>, 2> overlapping_edges; // Sorted edges along the other's surfaces.
    std::vector<Point> joints; // Where curves of one pair meet end to end away from edges.
    size_t expected_pairs = 0; // Number of pairs of faces.
    bool boundary_ownership_complete = false; // Whether every event of an edge is placed.
    bool complete = true; // Whether the search ran to its end; see coverage_complete for proof.
    std::string failure; // Reason where not complete.

    /// Whether the section of every pair of faces is proved over the original domains.
    bool coverage_complete() const {

        if (!complete || !boundary_ownership_complete || coverage.size() != expected_pairs)
            return false;

        for (const PairCoverage& pair : coverage)
            if (!pair.qualified())
                return false;

        return true;
    }
};

/// Points and ranges a curve shares with the faces of a solid.
CurveResult curve(const NurbsCurve& curve, const BRep& brep, double tolerance);

/// Section curves and coincident pairs of the faces of two solids, without nodes or proof.
FaceResult faces(const BRep& first, const BRep& second, double tolerance);

/// Everything the faces of two solids share, with nodes and proof.
FaceResult interferences(const BRep& first, const BRep& second, double tolerance);

}
