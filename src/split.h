#pragma once

#include "brep.h"
#include "brep_classify.h"
#include "curve_self_intersection.h"
#include "nurbscurve.h"
#include "nurbssurface.h"
#include <array>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace laika_cpp {

class Line;
class Polyline;

}

namespace laika_cpp::split {

// ═══════════════════════════════════════════════════════════════════════════
// Split exception and diagnostic types
// ═══════════════════════════════════════════════════════════════════════════

/// Error thrown when adaptive trim polygon sampling exceeds the work budget.
struct SamplingError : std::invalid_argument {
    NurbsCurve curve; // Original source curve being sampled.
    NurbsCurve part; // Active curve piece when budget was exhausted.
    double tolerance; // Effective sampling flatness tolerance.
    size_t visited; // Number of subdivision steps visited.

    /// Construct sampling budget overflow error for source and active piece.
    SamplingError(
        const NurbsCurve& source,
        const NurbsCurve& active,
        double tol,
        size_t count
    )
        : std::invalid_argument("Trim sampling exceeds the bounded workload"),
          curve(source),
          part(active),
          tolerance(tol),
          visited(count) {
    }
};

/// Error thrown when 2D pcurve self-intersection search fails to complete.
struct SelfIntersectionError : std::invalid_argument {
    NurbsCurve world; // 3D edge or cutter curve.
    NurbsCurve pcurve; // 2D parameter-space curve.
    curve_self_intersection::Result events; // Incomplete self-intersection search state.
    size_t source; // Arrangement source index.
    int source_edge; // Owning BRep edge index, or -1 for a cutter.
    int section; // Section curve identifier, or -1 for a boundary edge.
    double tolerance; // 2D UV search tolerance.

    /// Construct self-intersection search failure error with curve and cell context.
    SelfIntersectionError(
        const NurbsCurve& geometry,
        const NurbsCurve& uv,
        const curve_self_intersection::Result& result,
        size_t index,
        int edge,
        int identity,
        double tol
    )
        : std::invalid_argument(describe(uv, result, edge, identity, tol)),
          world(geometry),
          pcurve(uv),
          events(result),
          source(index),
          source_edge(edge),
          section(identity),
          tolerance(tol) {
    }

    /// Format diagnostic message summarizing incomplete self-intersection state.
    static std::string describe(
        const NurbsCurve& uv,
        const curve_self_intersection::Result& result,
        int edge,
        int identity,
        double tol
    ) {
        std::string kind = "section ";
        int id = identity;
        if (edge >= 0) {
            kind = "edge ";
            id = edge;
        }

        std::string rat = ", ";
        if (uv.is_rational())
            rat = " rational, ";

        std::ostringstream text;
        text.precision(17);
        text << result.failure << "; " << kind << id
             << ", pcurve degree " << uv.degree() << rat << uv.cv_count()
             << " control points over [" << uv.domain_start() << ", " << uv.domain_end()
             << "], tolerance " << tol << ", " << result.cells << " cells";
        if (result.has_failure_pair) {
            text << ", stopped at depth " << result.failure_depth
                 << " on [" << result.failure_pair[0] << ", " << result.failure_pair[1]
                 << "] against [" << result.failure_pair[2] << ", " << result.failure_pair[3]
                 << "]";
        }
        return text.str();
    }
};

/// Error thrown when a cutter interval midpoint fails face-domain classification.
struct DomainError : std::invalid_argument {
    size_t source; // Arrangement source index.
    int source_edge; // Owning BRep edge index, or -1 for a cutter.
    int section; // Section curve identifier.
    double first; // Sub-interval start parameter.
    double last; // Sub-interval end parameter.
    Point query; // Evaluated 2D UV midpoint query.
    brep_classify::State state; // Classification result at query.
    std::pair<double, double> world_domain; // Full 3D curve parameter domain.
    std::pair<double, double> pcurve_domain; // Full 2D pcurve parameter domain.

    /// Construct cutter face-domain classification error.
    DomainError(
        size_t index,
        int edge,
        int identity,
        double lo,
        double hi,
        const Point& point,
        brep_classify::State classification,
        std::pair<double, double> world,
        std::pair<double, double> pcurve,
        const std::string& reason
    )
        : std::invalid_argument(reason),
          source(index),
          source_edge(edge),
          section(identity),
          first(lo),
          last(hi),
          query(point),
          state(classification),
          world_domain(world),
          pcurve_domain(pcurve) {
    }
};

/// 3D and 2D cutter curve pair with optional pre-placed topology endpoints.
struct FaceCut {
    NurbsCurve world; // 3D intersection or cutter curve.
    NurbsCurve pcurve; // 2D surface parameter-space pcurve.
    int section = -1; // Section curve provenance identifier.
    bool placed = false; // True when crossings with boundary and other families are pre-placed.
    int family = -1; // Section family id for mutual intersection within one surface pair.
    std::array<int, 2> vertices = {-1, -1}; // Boundary BRep vertex ids at start and end.
    std::array<int, 2> nodes = {-1, -1}; // Shared interior node ids at start and end.
};

/// Error thrown when a split edge 3D curve and 2D pcurve exceed deviation tolerance.
struct CurveError : std::invalid_argument {
    NurbsCurve curve; // 3D edge curve.
    NurbsCurve pcurve; // 2D surface pcurve.
    NurbsSurface surface; // Supporting NURBS surface.
    double parameter; // 2D parameter where worst deviation was observed.
    double distance; // Observed 3D deviation distance.
    double tolerance; // Maximum allowed 3D deviation tolerance.

    /// Construct 3D-to-2D curve correspondence error.
    CurveError(
        const NurbsCurve& world,
        const NurbsCurve& uv,
        const NurbsSurface& support,
        double at,
        double gap,
        double tol,
        const std::string& reason
    )
        : std::invalid_argument("Split curve/trim correspondence " + reason),
          curve(world),
          pcurve(uv),
          surface(support),
          parameter(at),
          distance(gap),
          tolerance(tol) {
    }
};

/// Provenance record mapping a split output BRep edge back to its source parameter range.
struct EdgePiece {
    int source_edge = -1; // Original BRep edge index, or -1 for a section cutter.
    int section = -1; // Section identifier, or -1 for a boundary edge.
    int edge = -1; // Output BRep edge index.
    double first = 0.0; // Start parameter on original 3D curve.
    double last = 0.0; // End parameter on original 3D curve.
    bool exact = false; // True when untouched by other-operand edges.
};

/// Required split parameter and optional existing vertex id on an original BRep edge.
struct EdgeEvent {
    int edge = -1; // Original owning BRep edge index.
    double parameter = 0.0; // Required raw parameter on original 3D curve.
    int vertex = -1; // Existing BRep vertex id, or -1 to allocate one.
};

/// Error thrown when a required raw edge partition cannot be represented or certified.
struct EdgeEventError : std::invalid_argument {
    int edge; // Original BRep edge index.
    double first; // Failing interval start parameter.
    double last; // Failing interval end parameter.

    /// Construct required edge-event partition error.
    EdgeEventError(
        int index,
        double lo,
        double hi,
        const std::string& reason
    )
        : std::invalid_argument(reason),
          edge(index),
          first(lo),
          last(hi) {
    }
};

/// Result of splitting BRep edges or partitioning a BRep face by pcurves.
struct FaceSplit {
    BRep brep; // Resulting BRep (empty for in-place splits).
    std::vector<int> faces; // Original and newly created face indices.
    std::vector<EdgePiece> edges; // Created edge pieces with source provenance.
    std::vector<EdgeEvent> edge_events{}; // Resolved owner-local vertex receipts per raw event.
    bool placed = false; // True when arrangement was assembled directly from placed cut ends.
};

/// Diagnostic record for one hole-in-outer cycle containment test.
struct ArrangementParentDiagnostic {
    size_t hole = 0; // Candidate hole cycle index.
    size_t outer = 0; // Candidate outer cycle index.
    bool shared = false; // True when hole and outer share an undirected graph edge.
    bool area_eligible = false; // True when outer area exceeds hole area.
    bool inside_evaluated = false; // True when point-in-loop test was evaluated.
    bool contained = false; // True when hole probe point lay inside outer loop.
};

/// Diagnostic record for one traced planar arrangement cycle.
struct ArrangementCycleDiagnostic {
    std::vector<Point> points; // Sampled 2D polygon vertices.
    std::vector<size_t> edges; // Sorted undirected graph edge indices.
    double area = 0.0; // Signed 2D parameter-space area.
    size_t runs = 0; // Number of merged curve runs around cycle.
    size_t first_source = 0; // Source index of first run.
    double first_parameter = 0.0; // Start parameter of first run.
    double last_parameter = 0.0; // End parameter of first run.
    bool probe_evaluated = false; // True when interior left-probe was evaluated.
    Point probe; // Interior 2D probe point.
    std::string disposition; // Disposition label ("retained", "area_tolerance", etc.).
};

/// Diagnostic record for one boundary-versus-cutter span intersection query.
struct ArrangementPairDiagnostic {
    size_t first_source = 0; // First source index.
    size_t second_source = 0; // Second source index.
    NurbsCurve first; // First span 2D curve.
    NurbsCurve second; // Second span 2D curve.
    std::vector<double> first_hits; // Intersection parameters on first span.
    std::vector<double> second_hits; // Intersection parameters on second span.
    size_t overlaps = 0; // Count of overlap intervals detected.
};

/// Diagnostic record for one knot-span 2D control box and expanded R-tree query box.
struct ArrangementSpanDiagnostic {
    size_t source = 0; // Source curve index.
    int edge = -1; // BRep edge index, or -1 for a cutter.
    int section = -1; // Section curve identifier.
    double a = 0.0; // Span start parameter.
    double b = 0.0; // Span end parameter.
    std::array<double, 2> lo{}; // Tight control-box lower UV corner.
    std::array<double, 2> hi{}; // Tight control-box upper UV corner.
    std::array<double, 2> query_lo{}; // Tolerance-expanded query lower UV corner.
    std::array<double, 2> query_hi{}; // Tolerance-expanded query upper UV corner.
};

/// Raw paired parameter incidence from a complete 2D curve-curve point intersection.
struct ArrangementPointIncidence {
    size_t source = 0; // Primary source index.
    size_t other_source = 0; // Paired source index.
    double parameter = 0.0; // Intersection parameter on primary source.
    double other_parameter = 0.0; // Intersection parameter on paired source.
    double first = 0.0; // Primary knot-span start parameter.
    double last = 0.0; // Primary knot-span end parameter.
    double other_first = 0.0; // Paired knot-span start parameter.
    double other_last = 0.0; // Paired knot-span end parameter.
};

/// Receipt certifying that a positive raw parameter interval belongs to one boundary vertex.
struct ArrangementVertexOwnership {
    size_t node = 0; // Arrangement graph vertex index.
    size_t source = 0; // Cutter source index.
    size_t boundary_source = 0; // Owning boundary source index.
    int source_edge = -1; // Cutter BRep edge index (-1 for cutter).
    int section = -1; // Cutter section identifier.
    double first = 0.0; // Certified interval start parameter.
    double last = 0.0; // Certified interval end parameter.
    double boundary_parameter = 0.0; // Matched parameter on boundary_source.
    Point vertex; // 2D UV coordinates of arrangement vertex.
    std::vector<double> raw_parameters; // Raw cut parameters inside [first, last].
    std::vector<ArrangementPointIncidence> incidences; // Point incidences attached to node.
};

/// Complete diagnostic snapshot of a planar UV face-splitting arrangement.
struct ArrangementDiagnostic {
    size_t sources = 0; // Total boundary and cutter sources.
    size_t spans = 0; // Total knot spans across sources.
    size_t nodes = 0; // Total merged graph vertices.
    size_t half_edges = 0; // Total directed graph half-edges.
    size_t retained_cycles = 0; // Cycles surviving area and loop-interior filters.
    size_t regions = 0; // Final nested face regions.
    double uv_tolerance = 0.0; // Effective 2D UV arrangement tolerance.
    std::vector<ArrangementCycleDiagnostic> cycles; // All traced cycles.
    std::vector<ArrangementVertexOwnership> vertex_owned_intervals; // Certified vertex intervals.
    std::vector<ArrangementParentDiagnostic> parent_tests; // Hole nesting evaluations.
    std::vector<ArrangementPairDiagnostic> boundary_cut_pairs; // Boundary-cutter pair hits.
    std::vector<ArrangementSpanDiagnostic> span_boxes; // Per-span R-tree boxes.
    std::vector<std::pair<size_t, size_t>> candidate_pairs; // Candidate span pairs tested.
    std::string first_discarded_reason; // Reason label of first discarded cycle.
    std::vector<Point> first_discarded_uv; // Sampled UV polygon of first discarded cycle.
};

// ═══════════════════════════════════════════════════════════════════════════
// BRep edge and face splitting
// ═══════════════════════════════════════════════════════════════════════════

/// Split BRep edges at required raw world parameters while updating all wires and pcurves.
FaceSplit split_brep_edges_at_events(
    const BRep& brep,
    const std::vector<EdgeEvent>& events,
    double tolerance
);

/// Partition one BRep face by 2D/3D FaceCut curves and return the updated BRep copy.
FaceSplit split_brep_face_by_pcurves(
    const BRep& brep,
    int face_index,
    const std::vector<FaceCut>& cutters,
    double tolerance
);

/// Partition one BRep face by FaceCut curves while recording arrangement diagnostics.
FaceSplit split_brep_face_by_pcurves(
    const BRep& brep,
    int face_index,
    const std::vector<FaceCut>& cutters,
    double tolerance,
    ArrangementDiagnostic* diagnostic
);

/// Partition one BRep face in place inside brep, certifying only newly added edges when validated.
FaceSplit split_brep_face_in_place(
    BRep& brep,
    int face_index,
    const std::vector<FaceCut>& cutters,
    double tolerance,
    bool validated
);

// ═══════════════════════════════════════════════════════════════════════════
// Geometric curve and surface splitting
// ═══════════════════════════════════════════════════════════════════════════

/// Split a NURBS curve at isolated 3D intersections with cutters, rejecting overlaps.
std::vector<NurbsCurve> split_curve_by_curves(
    const NurbsCurve& curve,
    const std::vector<NurbsCurve>& cutters,
    double tolerance
);

/// Partition one BRep face by projecting 3D cutter curves onto its supporting surface.
BRep split_brep_face_by_curves(
    const BRep& brep,
    int face_index,
    const std::vector<NurbsCurve>& cutters,
    double tolerance
);

/// Wrap a NURBS surface in its natural boundary BRep and partition it by 3D curves.
BRep split_surface_by_curves(
    const NurbsSurface& surface,
    const std::vector<NurbsCurve>& cutters,
    double tolerance
);

/// Split a 3D line segment at isolated intersections with cutters, preserving attributes.
std::vector<Line> split_line_by_curves(
    const Line& line,
    const std::vector<NurbsCurve>& cutters,
    double tolerance
);

/// Split a 3D polyline at isolated intersections with cutters, preserving corners and attributes.
std::vector<Polyline> split_polyline_by_curves(
    const Polyline& polyline,
    const std::vector<NurbsCurve>& cutters,
    double tolerance
);

}
