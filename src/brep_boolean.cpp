#include "brep_boolean.h"
#include "brep_assemble.h"
#include "brep_classify.h"
#include "brep_interference_internal.h"
#include "brep_section.h"
#include "curve_intersection.h"
#include "curve_surface_intersection.h"
#include "nurbs_bounds.h"
#include "nurbs_coincidence.h"
#include "nurbs_memo.h"
#include "split.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>

namespace laika_cpp::brep_boolean {
namespace {

constexpr BRepOrientation F = BRepOrientation::Forward;
constexpr BRepOrientation R = BRepOrientation::Reversed;

/// An operand with its edges and faces split along the sections.
struct Partition {
    BRep brep; // Split operand.
    std::vector<split::EdgePiece> pieces; // Source of each edge.
    int operand; // 0 for the first operand, 1 for the second.
    std::vector<std::vector<int>> node_vertices; // Vertices on each interference node.
};

/// Print a phase of the operation where progress is asked for.
void report_phase(const char* phase) {

    if (!std::getenv("LAIKA_BOOLEAN_PROGRESS"))
        return;

    std::fprintf(stderr, "boolean_progress phase=%s\n", phase);
    std::fflush(stderr);
}

/// Print the counts of the interferences where progress is asked for.
void report_interferences(const brep_section::FaceResult& sections) {

    if (!std::getenv("LAIKA_BOOLEAN_PROGRESS"))
        return;

    std::fprintf(
        stderr,
        "boolean_interferences execution_complete=1 coverage_complete=%d "
            "boundary_ownership_complete=%d pairs=%zu boundary_events=%zu nodes=%zu "
            "uv_only=%zu unrepresented_uv=%zu\n",
        int(sections.coverage_complete()),
        int(sections.boundary_ownership_complete),
        sections.coverage.size(),
        sections.boundary_events.size(),
        sections.nodes.size(),
        sections.uv_only_incidences.size(),
        sections.unrepresented_uv_incidences.size()
    );
    std::fflush(stderr);
}

/// Return the path an environment variable names, null where it is unset or empty.
const char* observation_path(const char* variable) {

    const char* path = std::getenv(variable);

    if (path && *path)
        return path;

    return nullptr;
}

/// Return whether the result fills a place the operands fill or not.
bool occupied(bool a, bool b, Operation operation) {

    switch (operation) {
    case Operation::Union:
        return a || b;
    case Operation::Intersection:
        return a && b;
    case Operation::Difference:
        return a && !b;
    case Operation::Xor:
        return a != b;
    }

    throw std::invalid_argument("Unknown native BRep Boolean operation");
}

// ═══════════════════════════════════════════════════════════════════════════
// Faces of an operand
// ═══════════════════════════════════════════════════════════════════════════

/// Return the faces its solids use on one side, in order.
std::vector<int> active_faces(const BRep& brep) {

    std::vector<int> result;

    for (const BRepSolid& solid : brep.m_solids)
        for (const BRepRef& shell : solid.shells)
            for (const BRepRef& face : brep.m_shells[shell.index].faces) {
                const BRepOrientation orientation = brep_compose(
                    shell.orientation,
                    face.orientation
                );

                if (orientation == F || orientation == R)
                    result.push_back(face.index);
            }

    std::sort(result.begin(), result.end());
    result.erase(std::unique(result.begin(), result.end()), result.end());

    return result;
}

/// Return the NURBS surface of a face.
const NurbsSurface& face_surface(const BRep& brep, int face) {
    return brep.m_surfaces[brep.m_faces[face].surface_index].nurbs();
}

/// Return the NURBS curve of an edge.
const NurbsCurve& edge_nurbs(const BRep& brep, int edge) {
    return brep.m_curves_3d[brep.m_edges[edge].curve_3d_index].nurbs();
}

/// Return a distance in space as a distance in the parameters of a surface.
double uv_tolerance(const NurbsSurface& surface, double tolerance) {
    return tolerance / nurbs_bounds::surface_metric(surface);
}

/// Return 1 where a trim has the face on its left, -1 where on its right, 0 where unknown.
int face_side(
    const brep_face_boundary::Result& boundary,
    const Point& uv,
    const Vector& left,
    double reach,
    double uv_tol
) {

    for (double share : {1e-2, 1e-3, 1e-4}) {
        const brep_classify::State on_left = brep_classify::face_uv(
            boundary,
            uv + left * (share * reach),
            uv_tol
        );
        const brep_classify::State on_right = brep_classify::face_uv(
            boundary,
            uv + left * (-share * reach),
            uv_tol
        );

        if (on_left == brep_classify::State::Inside && on_right == brep_classify::State::Outside)
            return 1;

        if (on_left == brep_classify::State::Outside && on_right == brep_classify::State::Inside)
            return -1;
    }

    return 0;
}

/// Return whether a face's outer wire keeps the face on its right in the parameters.
bool trim_against_use(const BRep& brep, int face, double tolerance) {

    const brep_face_boundary::Result boundary = brep_face_boundary::extract(brep, face);
    const double uv_tol = uv_tolerance(face_surface(brep, face), tolerance);

    for (const BRepRef& use : brep.wire_edges(brep.m_faces[face].wires.front())) {
        const int index = brep.pcurve_index(use.index, face, use.orientation);

        if (!boundary.complete || index < 0 || brep.m_edges[use.index].degenerated)
            continue;

        const NurbsCurve& curve = brep.m_curves_2d[index].nurbs();
        const Point uv = curve.point_at(curve.domain_middle());
        const Vector tangent = curve.evaluate(curve.domain_middle(), 1)[1];
        const double reach = tangent.magnitude() * (curve.domain_end() - curve.domain_start());
        Vector left(-tangent[1], tangent[0], 0);

        if (!left.normalize_self())
            continue;

        if (use.orientation == R)
            left *= -1.0;

        const int side = face_side(
            boundary,
            uv,
            left,
            reach,
            uv_tol
        );

        if (side != 0)
            return side < 0;
    }

    return false;
}

// ═══════════════════════════════════════════════════════════════════════════
// Cuts of a face
// ═══════════════════════════════════════════════════════════════════════════

/// Return whether a curve lies along another over its whole length.
bool covers(const NurbsCurve& candidate, const NurbsCurve& boundary, double tolerance) {

    const curve_intersection::Result events = curve_intersection::intersect(
        candidate,
        boundary,
        tolerance
    );

    if (!events.complete)
        throw std::runtime_error(events.failure);

    double last = candidate.domain_start();
    const double end = candidate.domain_end();
    const double largest = std::max({std::abs(last), std::abs(end), end - last});
    const double epsilon = 64 * std::numeric_limits<double>::epsilon() * largest;

    for (const curve_intersection::Overlap& overlap : events.overlaps) {
        if (overlap.a0 > last + epsilon)
            return false;

        last = std::max(last, overlap.a1);
    }

    return last >= end - epsilon;
}

/// Add a cut of a face unless it lies along a trim or another cut.
void append_cut(
    std::vector<split::FaceCut>& cuts,
    const BRep& brep,
    int face,
    split::FaceCut cut,
    double tolerance
) {

    const double uv_tol = uv_tolerance(face_surface(brep, face), tolerance);

    for (const BRepRef& wire : brep.m_faces[face].wires)
        for (const BRepRef& edge : brep.wire_edges(wire)) {
            const int index = brep.pcurve_index(edge.index, face, edge.orientation);

            if (index < 0)
                throw std::runtime_error("Native Boolean encountered a missing trim curve");

            if (covers(cut.pcurve, brep.m_curves_2d[index].nurbs(), uv_tol))
                return;
        }

    for (const split::FaceCut& previous : cuts)
        if (covers(cut.pcurve, previous.pcurve, uv_tol))
            return;

    cuts.push_back(std::move(cut));
}

/// Moves the ends of a face's cuts that lie within the tolerance of one another together.
struct CutEnds {
    const NurbsSurface& surface; // Surface of the face.
    double tolerance; // Tolerance in space.
    double merged; // Distance in the parameters that already counts as one point.
    double reach; // Largest distance in the parameters to move over.

    /// Prepare the distances for a surface.
    CutEnds(const NurbsSurface& support, double distance)
        : surface(support),
        tolerance(distance),
        merged(0.0),
        reach(64.0 * uv_tolerance(support, distance)) {

        const std::pair<double, double> u = surface.domain(0);
        const std::pair<double, double> v = surface.domain(1);
        const double largest_u = std::max(std::abs(u.first), std::abs(u.second));
        const double largest_v = std::max(std::abs(v.first), std::abs(v.second));
        const double largest = std::max({1.0, largest_u, largest_v});
        merged = 256.0 * std::numeric_limits<double>::epsilon() * largest;
    }

    /// Return the control point at an end of a cut's pcurve.
    static int control_index(const split::FaceCut& cut, int end) {

        if (end == 1)
            return cut.pcurve.cv_count() - 1;

        return 0;
    }

    /// Return the parameters at an end of a cut.
    static Point parameters(const split::FaceCut& cut, int end) {
        return cut.pcurve.get_cv(control_index(cut, end));
    }

    /// Return the point in space at an end of a cut.
    static Point position(const split::FaceCut& cut, int end) {

        if (end == 1)
            return cut.world.point_at_end();

        return cut.world.point_at_start();
    }

    /// Move an end of a cut's pcurve, its weight kept.
    static void move_end(split::FaceCut& cut, int end, const Point& uv) {

        const int index = control_index(cut, end);
        double weight = 1.0;

        if (cut.pcurve.is_rational())
            weight = cut.pcurve.weight(index);

        cut.pcurve.set_cv_4d(
            index,
            uv[0] * weight,
            uv[1] * weight,
            uv[2] * weight,
            weight
        );
    }

    /// Move an end of each of two cuts to their middle where they lie near.
    void join(
        split::FaceCut& one,
        int a,
        split::FaceCut& other,
        int b
    ) const {

        if (!one.pcurve.is_clamped() || !other.pcurve.is_clamped())
            return;

        const Point first = parameters(one, a);
        const Point second = parameters(other, b);
        const double gap = first.distance(second);

        if (gap <= merged || gap > reach ||
            position(one, a).distance(position(other, b)) > tolerance)
            return;

        const double u = (first[0] + second[0]) * 0.5;
        const double v = (first[1] + second[1]) * 0.5;
        const Point middle(u, v, (first[2] + second[2]) * 0.5);
        move_end(one, a, middle);
        move_end(other, b, middle);
    }

    /// Move an end of a cut to a corner of the face where it lies near.
    void snap(split::FaceCut& cut, int end, const Point& corner) const {

        const double gap = parameters(cut, end).distance(corner);

        if (!(gap > merged && gap <= reach))
            return;

        if (position(cut, end).distance(surface.point_at(corner[0], corner[1])) <= tolerance)
            move_end(cut, end, corner);
    }

    /// Move an end of a cut to the corners of a face it lies near.
    void snap_to_corners(
        split::FaceCut& cut,
        int end,
        const BRep& brep,
        int face
    ) const {
        for (const BRepRef& wire : brep.m_faces[face].wires)
            for (const BRepRef& edge : brep.wire_edges(wire)) {
                const int index = brep.pcurve_index(edge.index, face, edge.orientation);

                if (index < 0)
                    continue;

                const NurbsCurve& trim = brep.m_curves_2d[index].nurbs();
                snap(cut, end, trim.point_at_start());
                snap(cut, end, trim.point_at_end());
            }
    }
};

/// Move the ends of a face's cuts that are one point within the tolerance together.
void join_cut_ends(
    std::vector<split::FaceCut>& cuts,
    const BRep& brep,
    int face,
    double tolerance
) {

    const CutEnds ends(face_surface(brep, face), tolerance);

    for (size_t i = 0; i < cuts.size(); ++i)
        for (size_t j = i + 1; j < cuts.size(); ++j)
            for (int a = 0; a < 2; ++a)
                for (int b = 0; b < 2; ++b)
                    ends.join(
                        cuts[i],
                        a,
                        cuts[j],
                        b
                    );

    for (split::FaceCut& cut : cuts)
        for (int end = 0; end < 2 && cut.pcurve.is_clamped(); ++end)
            ends.snap_to_corners(
                cut,
                end,
                brep,
                face
            );
}

// ═══════════════════════════════════════════════════════════════════════════
// Cuts by coincident faces
// ═══════════════════════════════════════════════════════════════════════════

/// Add the edges of a coincident face as cuts, their pcurves mapped onto the target.
void mapped_parameter_cuts(
    std::vector<split::FaceCut>& cuts,
    const BRep& target,
    int face,
    const BRep& other,
    int other_face,
    const nurbs_coincidence::ParameterMap& mapping,
    double tolerance
) {

    const NurbsSurface& surface = face_surface(target, face);

    for (const BRepRef& wire : other.m_faces[other_face].wires)
        for (const BRepRef& use : other.wire_edges(wire)) {
            if (other.m_edges[use.index].degenerated)
                continue;

            const int index = other.pcurve_index(use.index, other_face, use.orientation);

            if (index < 0)
                throw std::runtime_error("Native Boolean encountered a missing coincident pcurve");

            NurbsCurve pcurve = other.m_curves_2d[index].nurbs();

            if (!nurbs_coincidence::map_pcurve(mapping, pcurve))
                throw std::runtime_error(
                    "Native Boolean could not map a coincident boundary pcurve"
                );

            NurbsCurve world = edge_nurbs(other, use.index);

            if (!world.set_domain(pcurve.domain_start(), pcurve.domain_end()))
                throw std::runtime_error(
                    "Native Boolean could not synchronize a coincident boundary"
                );

            const curve_surface_intersection::ParameterMatch match =
                curve_surface_intersection::same_parameter(
                    world,
                    pcurve,
                    surface,
                    tolerance
                );

            if (match != curve_surface_intersection::ParameterMatch::Matched)
                throw std::runtime_error(
                    "Native Boolean mapped boundary lacks a same-parameter certificate"
                );

            append_cut(
                cuts,
                target,
                face,
                {world, pcurve, -1},
                tolerance
            );
        }
}

/// Add the parts of an edge that lie on a face as cuts.
void overlap_cuts(
    std::vector<split::FaceCut>& cuts,
    const BRep& target,
    int face,
    const NurbsCurve& world,
    double tolerance
) {

    const curve_surface_intersection::Result events = curve_surface_intersection::intersect(
        world,
        face_surface(target, face),
        tolerance
    );

    if (!events.complete)
        throw std::runtime_error(events.failure);

    for (const curve_surface_intersection::Overlap& overlap : events.overlaps) {
        NurbsCurve part = world;

        if (!part.trim(overlap.t0, overlap.t1))
            throw std::runtime_error("Native Boolean could not trim a coincident boundary");

        append_cut(
            cuts,
            target,
            face,
            {std::move(part), overlap.pcurve, -1},
            tolerance
        );
    }
}

/// Find the map of a surface's parameters onto a coincident one's; return whether there is one.
bool maps_onto(
    const NurbsSurface& support,
    const NurbsSurface& surface,
    double tolerance,
    nurbs_coincidence::ParameterMap& mapping
) {
    return nurbs_coincidence::same_parameters(surface, support, tolerance) ||
        nurbs_coincidence::parameter_mapping(
            support,
            surface,
            tolerance,
            mapping
        ) ||
        nurbs_coincidence::common_basis_agreement(support, surface, tolerance);
}

/// Add the edges of a face to a list, each once.
void add_edges(const BRep& brep, int face, std::vector<int>& edges) {
    for (const BRepRef& wire : brep.m_faces[face].wires)
        for (const BRepRef& edge : brep.wire_edges(wire))
            if (std::find(edges.begin(), edges.end(), edge.index) == edges.end())
                edges.push_back(edge.index);
}

/// Add the edges of the other operand's faces that lie on the surface of a face as cuts.
void coincident_cuts(
    std::vector<split::FaceCut>& cuts,
    const BRep& target,
    int face,
    const BRep& other,
    const brep_section::FaceResult& sections,
    bool second,
    double tolerance
) {

    const NurbsSurface& surface = face_surface(target, face);
    std::vector<int> edges;

    for (const brep_section::FaceOverlap& overlap : sections.overlaps) {
        int own_face = overlap.first_face;
        int other_face = overlap.second_face;

        if (second)
            std::swap(own_face, other_face);

        if (own_face != face)
            continue;

        const NurbsSurface& support = face_surface(other, other_face);
        nurbs_coincidence::ParameterMap mapping;

        if (maps_onto(
            support,
            surface,
            tolerance,
            mapping
        )) {
            mapped_parameter_cuts(
                cuts,
                target,
                face,
                other,
                other_face,
                mapping,
                tolerance
            );
            continue;
        }

        if (!nurbs_coincidence::coplanar(surface, support, tolerance))
            throw std::runtime_error(
                "Native Boolean has unsupported coincident surface parameterizations"
            );

        add_edges(other, other_face, edges);
    }

    for (int edge : edges)
        if (!other.m_edges[edge].degenerated)
            overlap_cuts(
                cuts,
                target,
                face,
                edge_nurbs(other, edge),
                tolerance
            );
}

// ═══════════════════════════════════════════════════════════════════════════
// Edges split at interference nodes
// ═══════════════════════════════════════════════════════════════════════════

/// Record the source of the edges a split added.
void retain_lineage(Partition& result, const std::vector<split::EdgePiece>& edges) {

    const size_t old_size = result.pieces.size();
    result.pieces.resize(result.brep.m_edges.size());

    for (size_t i = old_size; i < result.pieces.size(); ++i)
        result.pieces[i].edge = static_cast<int>(i);

    for (split::EdgePiece piece : edges) {
        if (piece.source_edge >= 0) {
            if (piece.source_edge >= static_cast<int>(old_size))
                throw std::runtime_error("Native Boolean split has an unresolved parent edge");

            const split::EdgePiece& parent = result.pieces[piece.source_edge];
            piece.source_edge = parent.source_edge;
            piece.section = parent.section;
        }

        result.pieces[piece.edge] = piece;
    }
}

/// Take the model of a split and record the source of its edges.
void retain_lineage(Partition& result, split::FaceSplit next) {

    result.brep = std::move(next.brep);
    retain_lineage(result, next.edges);
}

/// Return whether an event comes before another by edge and parameter.
bool event_before(const split::EdgeEvent& a, const split::EdgeEvent& b) {

    if (a.edge != b.edge)
        return a.edge < b.edge;

    return a.parameter < b.parameter;
}

/// What lies at an interference node in one connected part of an operand.
struct LocalNode {
    int vertex = -1; // Vertex, -1 where none is there yet.
    std::vector<const brep_section::BoundaryEvent*> events = {}; // Events on its edges.
};

/// Vertex dropped for another when two events were joined.
struct MergedVertex {
    int dropped; // Vertex dropped.
    int kept; // Vertex kept.
};

/// Splits the edges of an operand where the other operand meets them.
struct EventSplitter {
    Partition& partition; // Operand.
    const brep_section::FaceResult& inventory; // Interferences.
    int operand; // Index of the operand.
    double tolerance; // Tolerance of the operation.
    std::vector<int> component; // Connected part of each vertex.
    int original_vertices; // Number of vertices before the split.
    std::vector<split::EdgeEvent> events = {}; // Places to split at.
    std::vector<MergedVertex> merged = {}; // Vertices dropped.

    /// Give the part of a vertex that vertex at the node.
    void retain_vertex(std::map<int, LocalNode>& groups, int vertex) const {

        LocalNode& local = groups[component[vertex]];

        if (local.vertex >= 0 && local.vertex != vertex)
            throw std::runtime_error(
                "Interference node has distinct existing owner-local vertices"
            );

        local.vertex = vertex;
    }

    /// Return what lies at a node by connected part.
    std::map<int, LocalNode> groups_at(const brep_section::PointNode& node) const {

        std::map<int, LocalNode> groups;

        for (size_t index : node.uv_only_incidences) {
            const brep_section::UVOnlyIncidence& use = inventory.uv_only_incidences[index];

            if (use.operand == operand)
                retain_vertex(groups, use.vertex);
        }

        for (size_t index : node.boundary_events) {
            const brep_section::BoundaryEvent& event = inventory.boundary_events[index];

            if (event.operand != operand)
                continue;

            const int start = partition.brep.m_edges[event.edge].start_vertex;
            groups[component[start]].events.push_back(&event);

            if (event.vertex >= 0)
                retain_vertex(groups, event.vertex);
        }

        return groups;
    }

    /// Collect the events of every node, each at a vertex of its connected part.
    void collect() {

        partition.node_vertices.assign(inventory.nodes.size(), {});

        for (size_t i = 0; i < inventory.nodes.size(); ++i) {
            std::map<int, LocalNode> groups = groups_at(inventory.nodes[i]);

            for (std::pair<const int, LocalNode>& group : groups) {
                LocalNode& local = group.second;

                if (local.vertex < 0 && !local.events.empty())
                    local.vertex = partition.brep.add_vertex(inventory.nodes[i].point, tolerance);

                if (local.vertex >= 0)
                    partition.node_vertices[i].push_back(local.vertex);

                for (const brep_section::BoundaryEvent* event : local.events)
                    events.push_back({event->edge, event->hit.t, local.vertex});
            }
        }

        std::sort(events.begin(), events.end(), event_before);
    }

    /// Return whether two events lie at one place of one edge.
    bool same_place(const split::EdgeEvent& a, const split::EdgeEvent& b) const {

        if (a.edge != b.edge || partition.brep.m_edges[b.edge].degenerated)
            return false;

        const NurbsCurve& curve = edge_nurbs(partition.brep, b.edge);

        return curve.point_at(a.parameter).distance(curve.point_at(b.parameter)) <= tolerance;
    }

    /// Join an event to the one kept before it, an original vertex over a new one.
    void merge(split::EdgeEvent& kept, const split::EdgeEvent& event) {

        const int other = kept.vertex;

        if (event.vertex < original_vertices && kept.vertex >= original_vertices)
            kept = event;
        else if (event.vertex >= original_vertices && kept.vertex >= original_vertices)
            kept.parameter = (kept.parameter + event.parameter) * 0.5;

        int dropped = other;

        if (kept.vertex == other)
            dropped = event.vertex;

        merged.push_back({dropped, kept.vertex});
    }

    /// Join the events that lie at one place of one edge.
    void join() {

        std::vector<split::EdgeEvent> joined;

        for (const split::EdgeEvent& event : events) {
            if (!joined.empty() && same_place(joined.back(), event))
                merge(joined.back(), event);
            else
                joined.push_back(event);
        }

        events = std::move(joined);
    }

    /// Give the nodes of dropped vertices the vertices kept for them.
    void note_merged() {
        for (std::vector<int>& vertices : partition.node_vertices)
            for (const MergedVertex& m : merged) {
                if (m.dropped == m.kept ||
                    std::find(vertices.begin(), vertices.end(), m.dropped) == vertices.end())
                    continue;

                if (std::find(vertices.begin(), vertices.end(), m.kept) == vertices.end())
                    vertices.push_back(m.kept);
            }
    }

    /// Return whether a split made an event at its vertex.
    static bool has_receipt(const split::FaceSplit& made, const split::EdgeEvent& event) {

        for (const split::EdgeEvent& receipt : made.edge_events)
            if (receipt.edge == event.edge && receipt.parameter == event.parameter &&
                receipt.vertex == event.vertex)
                return true;

        return false;
    }

    /// Split the edges; return whether there was anything to split.
    bool split_edges() {

        if (events.empty())
            return false;

        split::FaceSplit made = split::split_brep_edges_at_events(
            partition.brep,
            events,
            tolerance
        );

        for (const split::EdgeEvent& event : events)
            if (!has_receipt(made, event))
                throw std::runtime_error(
                    "Original edge event receipt lost its canonical owner-local vertex"
                );

        retain_lineage(partition, std::move(made));

        return true;
    }
};

/// Split the edges of an operand at the interference nodes; return whether any was split.
bool split_original_events(
    Partition& partition,
    const brep_section::FaceResult& inventory,
    double tolerance
) {

    EventSplitter splitter{
        partition,
        inventory,
        partition.operand,
        tolerance,
        brep_section::detail::active_components(partition.brep, active_faces(partition.brep)),
        static_cast<int>(partition.brep.m_vertices.size())
    };
    splitter.collect();
    splitter.join();
    splitter.note_merged();

    return splitter.split_edges();
}

// ═══════════════════════════════════════════════════════════════════════════
// Observations
// ═══════════════════════════════════════════════════════════════════════════

/// Return the coordinates of a point as a JSON array.
nlohmann::ordered_json coordinates(const Point& p) {
    return nlohmann::ordered_json(std::array<double, 3>{p[0], p[1], p[2]});
}

/// Return the cuts of a face as JSON.
nlohmann::ordered_json cuts_json(const std::vector<split::FaceCut>& cuts) {

    nlohmann::ordered_json rows = nlohmann::ordered_json::array();

    for (const split::FaceCut& cut : cuts) {
        nlohmann::ordered_json row;
        row["world"] = cut.world.jsondump();
        row["pcurve"] = cut.pcurve.jsondump();
        row["section"] = cut.section;
        rows.push_back(std::move(row));
    }

    return rows;
}

/// Return the crossings of cuts with the boundary as JSON.
nlohmann::ordered_json pairs_json(const split::ArrangementDiagnostic& diagnostic) {

    nlohmann::ordered_json rows = nlohmann::ordered_json::array();

    for (const split::ArrangementPairDiagnostic& pair : diagnostic.boundary_cut_pairs) {
        nlohmann::ordered_json row;
        row["first_source"] = pair.first_source;
        row["second_source"] = pair.second_source;
        row["first"] = pair.first.jsondump();
        row["second"] = pair.second.jsondump();
        row["first_hits"] = pair.first_hits;
        row["second_hits"] = pair.second_hits;
        row["overlaps"] = pair.overlaps;
        rows.push_back(std::move(row));
    }

    return rows;
}

/// Return the cycles of an arrangement as JSON.
nlohmann::ordered_json cycles_json(const split::ArrangementDiagnostic& diagnostic) {

    nlohmann::ordered_json rows = nlohmann::ordered_json::array();

    for (const split::ArrangementCycleDiagnostic& cycle : diagnostic.cycles) {
        nlohmann::ordered_json points = nlohmann::ordered_json::array();

        for (const Point& p : cycle.points)
            points.push_back(coordinates(p));

        nlohmann::ordered_json row;
        row["area"] = cycle.area;
        row["points"] = std::move(points);
        row["edge_ids"] = cycle.edges;
        row["disposition"] = cycle.disposition;
        row["runs"] = cycle.runs;
        row["first_source"] = cycle.first_source;
        row["probe_evaluated"] = cycle.probe_evaluated;
        row["probe"] = coordinates(cycle.probe);
        rows.push_back(std::move(row));
    }

    return rows;
}

/// Return the tests of holes against outer cycles as JSON.
nlohmann::ordered_json parents_json(const split::ArrangementDiagnostic& diagnostic) {

    nlohmann::ordered_json rows = nlohmann::ordered_json::array();

    for (const split::ArrangementParentDiagnostic& test : diagnostic.parent_tests) {
        nlohmann::ordered_json row;
        row["hole_retained_index"] = test.hole;
        row["outer_retained_index"] = test.outer;
        row["shared_edge"] = test.shared;
        row["area_eligible"] = test.area_eligible;
        row["inside_evaluated"] = test.inside_evaluated;
        row["inside"] = test.contained;
        rows.push_back(std::move(row));
    }

    return rows;
}

/// Where the split of a face is recorded.
struct PartitionObserver {
    const char* path; // File to append to.
    int operand; // Index of the operand.
    int face; // Face index.
    double tolerance; // Tolerance of the operation.

    /// Append what the split of a face was given and found.
    void record(
        const BRep& source,
        const std::vector<split::FaceCut>& cuts,
        const split::ArrangementDiagnostic& diagnostic,
        const char* stage
    ) const {

        nlohmann::ordered_json row;
        row["operand"] = operand;
        row["face"] = face;
        row["stage"] = stage;
        row["tolerance"] = tolerance;
        row["shape"] = source.jsondump();
        row["cuts"] = cuts_json(cuts);
        row["boundary_cut_pairs"] = pairs_json(diagnostic);
        row["uv_tolerance"] = diagnostic.uv_tolerance;
        row["sources"] = diagnostic.sources;
        row["spans"] = diagnostic.spans;
        row["nodes"] = diagnostic.nodes;
        row["half_edges"] = diagnostic.half_edges;
        row["retained_cycles"] = diagnostic.retained_cycles;
        row["regions"] = diagnostic.regions;
        row["cycles"] = cycles_json(diagnostic);
        row["parent_tests"] = parents_json(diagnostic);
        std::ofstream output(path, std::ios::app);

        if (!output)
            throw std::runtime_error(
                std::string("Cannot open dodecahedron partition observation: ") + path
            );

        output << row.dump() << '\n';
        output.flush();

        if (!output)
            throw std::runtime_error(
                std::string("Cannot write dodecahedron partition observation: ") + path
            );
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Faces split along the sections
// ═══════════════════════════════════════════════════════════════════════════

/// Name an end of a section curve: the boundary vertex its node became, or the node itself.
void place_end(
    split::FaceCut& cut,
    int end,
    int node,
    const std::vector<std::vector<int>>& node_vertices,
    const std::vector<int>& corners
) {

    if (node < static_cast<int>(node_vertices.size()))
        for (int vertex : node_vertices[node]) {
            if (std::find(corners.begin(), corners.end(), vertex) == corners.end())
                continue;

            cut.placed = cut.placed && (cut.vertices[end] < 0 || cut.vertices[end] == vertex);
            cut.vertices[end] = vertex;
        }

    if (cut.vertices[end] < 0)
        cut.nodes[end] = node;
}

/// Name the ends of a section curve that lies strictly inside its faces.
void place_cut(
    split::FaceCut& cut,
    const brep_section::FaceCurve& section,
    const std::vector<std::vector<int>>& node_vertices,
    const std::vector<int>& corners
) {

    cut.placed = (section.nodes[0] < 0) == (section.nodes[1] < 0);

    for (int end = 0; end < 2 && cut.placed; ++end)
        if (section.nodes[end] >= 0)
            place_end(
                cut,
                end,
                section.nodes[end],
                node_vertices,
                corners
            );
}

/// Return whether a node lies on an edge or vertex of the other operand.
bool meets_other_edge(
    const brep_section::PointNode& node,
    const brep_section::FaceResult& sections,
    int operand
) {

    if (!node.support_points.empty())
        return true;

    for (size_t index : node.boundary_events) {
        const brep_section::BoundaryEvent& event = sections.boundary_events[index];

        if (event.operand != operand || !event.inside)
            return true;
    }

    return false;
}

/// Mark the edges of a partition that their source and range alone place in an assembly.
void mark_exact(Partition& result, const BRep& source, const brep_section::FaceResult& sections) {

    std::vector<bool> met(source.edge_count(), false);

    for (int edge : sections.overlapping_edges[result.operand])
        met[edge] = true;

    for (const brep_section::PointNode& node : sections.nodes) {
        if (!meets_other_edge(node, sections, result.operand))
            continue;

        for (size_t index : node.boundary_events)
            if (sections.boundary_events[index].operand == result.operand)
                met[sections.boundary_events[index].edge] = true;
    }

    for (split::EdgePiece& piece : result.pieces) {
        if (piece.section >= 0)
            piece.exact = sections.curves[piece.section].interior;
        else
            piece.exact = piece.source_edge >= 0 && !met[piece.source_edge];
    }
}

/// Splits one operand along its sections with the other.
struct Partitioner {
    const BRep& source; // Operand.
    const BRep& other; // Other operand.
    const brep_section::FaceResult& sections; // Interferences.
    double tolerance; // Tolerance of the operation.
    Partition result; // Split operand.
    bool validated = false; // Whether a split has certified the whole model.

    /// Return whether the operand is the second.
    bool second() const {
        return result.operand == 1;
    }

    /// List every edge as its own source.
    void list_edges() {
        for (int i = 0; i < source.edge_count(); ++i) {
            std::pair<double, double> domain{0, 1};

            if (!source.m_edges[i].degenerated)
                domain = edge_nurbs(source, i).domain();

            result.pieces.push_back({i, -1, i, domain.first, domain.second});
        }
    }

    /// Return the vertices of a face's edges.
    std::vector<int> corners_of(int face) const {

        std::vector<int> corners;

        for (const BRepRef& wire : result.brep.m_faces[face].wires)
            for (const BRepRef& edge : result.brep.wire_edges(wire)) {
                corners.push_back(result.brep.m_edges[edge.index].start_vertex);
                corners.push_back(result.brep.m_edges[edge.index].end_vertex);
            }

        return corners;
    }

    /// Return the cuts of a face along its sections and coincident edges.
    std::vector<split::FaceCut> cuts_of(int face) const {

        std::vector<split::FaceCut> cuts;
        const std::vector<int> corners = corners_of(face);

        for (size_t i = 0; i < sections.curves.size(); ++i) {
            const brep_section::FaceCurve& section = sections.curves[i];
            int own_face = section.first_face;
            int other_face = section.second_face;
            const NurbsCurve* pcurve = &section.first_pcurve;

            if (second()) {
                std::swap(own_face, other_face);
                pcurve = &section.second_pcurve;
            }

            if (section.touching || own_face != face)
                continue;

            split::FaceCut cut{section.world, *pcurve, static_cast<int>(i)};

            if (!section.interior) {
                append_cut(
                    cuts,
                    result.brep,
                    face,
                    std::move(cut),
                    tolerance
                );
                continue;
            }

            place_cut(
                cut,
                section,
                result.node_vertices,
                corners
            );
            cut.family = other_face;
            cuts.push_back(std::move(cut));
        }

        coincident_cuts(
            cuts,
            result.brep,
            face,
            other,
            sections,
            second(),
            tolerance
        );
        join_cut_ends(
            cuts,
            result.brep,
            face,
            tolerance
        );

        return cuts;
    }

    /// Split a face and record how it went, at every stage or only where it fails.
    void split_observed(
        const PartitionObserver& observer,
        const std::vector<split::FaceCut>& cuts,
        bool every_stage
    ) {

        split::ArrangementDiagnostic diagnostic;

        if (every_stage)
            observer.record(
                result.brep,
                cuts,
                diagnostic,
                "input"
            );

        try {
            split::FaceSplit next = split::split_brep_face_by_pcurves(
                result.brep,
                observer.face,
                cuts,
                tolerance,
                &diagnostic
            );

            if (every_stage)
                observer.record(
                    result.brep,
                    cuts,
                    diagnostic,
                    "complete"
                );

            retain_lineage(result, std::move(next));
        } catch (...) {
            observer.record(
                result.brep,
                cuts,
                diagnostic,
                "exception"
            );
            throw;
        }
    }

    /// Split a face along its cuts.
    void split_face(int face, const std::vector<split::FaceCut>& cuts) {

        const char* dodecahedra = observation_path("LAIKA_DODECA_PARTITION_OBSERVATION");
        const char* general = observation_path("LAIKA_BOOLEAN_PARTITION_OBSERVATION");
        const bool twelve = source.face_count() == 12 && other.face_count() == 12;

        if (dodecahedra && !second() && face == 5 && twelve) {
            split_observed({dodecahedra, 0, 5, tolerance}, cuts, true);
        } else if (general) {
            split_observed({general, result.operand, face, tolerance}, cuts, false);
        } else {
            const split::FaceSplit next = split::split_brep_face_in_place(
                result.brep,
                face,
                cuts,
                tolerance,
                validated
            );
            retain_lineage(result, next.edges);
            validated = validated || next.faces.size() > 1;
        }
    }

    /// Split the edges and faces.
    void split_all() {

        list_edges();
        validated = split_original_events(result, sections, tolerance);

        for (int face : active_faces(source)) {
            const std::vector<split::FaceCut> cuts = cuts_of(face);

            if (!cuts.empty())
                split_face(face, cuts);
        }

        mark_exact(result, source, sections);
    }
};

/// Return an operand split along its sections with the other.
Partition partition(
    const BRep& source,
    const BRep& other,
    const brep_section::FaceResult& sections,
    int operand,
    double tolerance
) {

    Partitioner partitioner{source, other, sections, tolerance, {source, {}, operand, {}}};
    partitioner.split_all();

    return std::move(partitioner.result);
}

// ═══════════════════════════════════════════════════════════════════════════
// Witness of a face
// ═══════════════════════════════════════════════════════════════════════════

/// Finds a point inside a face, off the boundary of another solid where one is given.
struct WitnessSearch {
    const brep_classify::Solid& solid; // Solid of the face.
    int face; // Face index.
    double tolerance; // Tolerance in space.
    const brep_classify::Solid* avoid; // Solid whose boundary to stay off, null for none.
    const NurbsSurface& surface; // Surface of the face.
    double uv_tol; // Tolerance in the parameters.
    std::vector<const NurbsCurve*> boundaries = {}; // Pcurves of the face.
    Point lo = Point(
        std::numeric_limits<double>::infinity(),
        std::numeric_limits<double>::infinity(),
        0
    ); // Lowest parameters.
    Point hi = Point(
        -std::numeric_limits<double>::infinity(),
        -std::numeric_limits<double>::infinity(),
        0
    ); // Highest parameters.

    /// Collect the pcurves and the box of their control points.
    void read_boundaries() {

        const BRep& brep = solid.brep;

        for (const BRepRef& wire : brep.m_faces[face].wires)
            for (const BRepRef& edge : brep.wire_edges(wire)) {
                const int index = brep.pcurve_index(edge.index, face, edge.orientation);

                if (index < 0)
                    throw std::runtime_error("Native Boolean encountered an untrimmed face");

                const NurbsCurve& curve = brep.m_curves_2d[index].nurbs();
                boundaries.push_back(&curve);

                for (int i = 0; i < curve.cv_count(); ++i) {
                    const Point cv = curve.get_cv(i);

                    for (int d = 0; d < 2; ++d) {
                        lo[d] = std::min(lo[d], cv[d]);
                        hi[d] = std::max(hi[d], cv[d]);
                    }
                }
            }
    }

    /// Return whether parameters are a witness.
    bool accepts(const Point& uv) const {

        if (brep_classify::face_uv(
            solid,
            face,
            uv,
            uv_tol
        ) != brep_classify::State::Inside)
            return false;

        if (!avoid)
            return true;

        const brep_classify::State state = brep_classify::point(
            *avoid,
            surface.point_at(uv[0], uv[1]),
            tolerance
        );

        if (state == brep_classify::State::Unknown)
            throw std::runtime_error(
                "Native Boolean interior witness classification is unresolved"
            );

        return state != brep_classify::State::Boundary;
    }

    /// Look on ever finer grids; return whether a witness was found.
    bool on_grid(Point& uv) const {

        for (int n : {2, 4, 8, 16})
            for (int i = 1; i < n; ++i)
                for (int j = 1; j < n; ++j) {
                    const double u = lo[0] + (hi[0] - lo[0]) * i / n;
                    const double v = lo[1] + (hi[1] - lo[1]) * j / n;
                    uv = Point(u, v, 0);

                    if (accepts(uv))
                        return true;
                }

        return false;
    }

    /// Look beside the middle of a pcurve; return whether a witness was found.
    bool beside(const NurbsCurve& boundary, Point& uv) const {

        const double t = (boundary.domain_start() + boundary.domain_end()) * 0.5;
        const std::vector<Vector> derivatives = boundary.evaluate(t, 1);
        Vector normal(-derivatives[1][1], derivatives[1][0], 0);

        if (!normal.normalize_self())
            return false;

        for (double fraction : {1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 0.1})
            for (double sign : {-1.0, 1.0}) {
                uv = boundary.point_at(t) + normal * (sign * fraction * lo.distance(hi));

                if (accepts(uv))
                    return true;
            }

        return false;
    }

    /// Return the parameters of a witness.
    Point find() {

        read_boundaries();
        Point uv;

        if (on_grid(uv))
            return uv;

        for (const NurbsCurve* boundary : boundaries)
            if (beside(*boundary, uv))
                return uv;

        const std::string why = "Native Boolean has no resolved interior witness "
            "or has unsupported coincidence";
        throw std::runtime_error(why);
    }
};

/// Return the parameters of a point inside a face, off the boundary of a solid where one is given.
Point interior(
    const brep_classify::Solid& solid,
    int face,
    double tolerance,
    const brep_classify::Solid* avoid
) {

    const NurbsSurface& surface = face_surface(solid.brep, face);
    WitnessSearch search{solid, face, tolerance, avoid, surface, uv_tolerance(surface, tolerance)};

    return search.find();
}

// ═══════════════════════════════════════════════════════════════════════════
// Coincident faces
// ═══════════════════════════════════════════════════════════════════════════

/// Return the curves of a face's edges.
std::vector<const NurbsCurve*> boundary_curves(const BRep& brep, int face) {

    std::vector<const NurbsCurve*> result;

    for (const BRepRef& wire : brep.m_faces[face].wires)
        for (const BRepRef& use : brep.wire_edges(wire))
            if (!brep.m_edges[use.index].degenerated)
                result.push_back(&edge_nurbs(brep, use.index));

    return result;
}

/// Return whether curves together lie along the whole of another.
bool curve_covered(
    const std::vector<const NurbsCurve*>& target,
    const NurbsCurve& curve,
    double tolerance
) {

    std::vector<std::pair<double, double>> intervals;

    for (const NurbsCurve* candidate : target) {
        const curve_intersection::Result events = curve_intersection::intersect(
            curve,
            *candidate,
            tolerance
        );

        if (!events.complete)
            throw std::runtime_error(events.failure);

        for (const curve_intersection::Overlap& overlap : events.overlaps)
            intervals.push_back({overlap.a0, overlap.a1});
    }

    std::sort(intervals.begin(), intervals.end());
    double last = curve.domain_start();
    const double end = curve.domain_end();
    const double largest = std::max({std::abs(last), std::abs(end), end - last});
    const double epsilon = 128.0 * std::numeric_limits<double>::epsilon() * largest;

    for (const std::pair<double, double>& interval : intervals) {
        if (interval.first > last + epsilon)
            return false;

        last = std::max(last, interval.second);
    }

    return !(last < end - epsilon);
}

/// Return whether the curves of a boundary lie along the whole of another boundary.
bool boundary_covers(
    const std::vector<const NurbsCurve*>& target,
    const std::vector<const NurbsCurve*>& source,
    double tolerance
) {

    for (const NurbsCurve* curve : source)
        if (!curve_covered(target, *curve, tolerance))
            return false;

    return true;
}

/// Find the parameters of a point on another surface; return whether the surfaces coincide there.
bool coincides_at(
    const NurbsSurface& a,
    const NurbsSurface& b,
    const Point& uv,
    double tolerance,
    Point& at
) {

    nurbs_coincidence::ParameterMap mapping;
    const bool mapped = nurbs_coincidence::same_parameters(a, b, tolerance) ||
        nurbs_coincidence::parameter_mapping(
            a,
            b,
            tolerance,
            mapping
        ) ||
        nurbs_coincidence::common_basis_agreement(a, b, tolerance);

    if (!mapped && !nurbs_coincidence::coplanar(a, b, tolerance))
        return false;

    const Point point = a.point_at(uv[0], uv[1]);
    at = mapping.apply(uv);

    if (!mapped) {
        const std::pair<double, double> closest = b.closest_parameters(point);
        at = Point(closest.first, closest.second, 0);
    }

    at[2] = 0;

    return !(b.point_at(at[0], at[1]).distance(point) > tolerance);
}

/// Return the face of a solid that coincides with a face at a point, -1 for none.
int coincident_region(
    const BRep& source,
    int face,
    const brep_classify::Solid& solid,
    const Point& uv,
    Point& other_uv,
    double tolerance
) {

    const BRep& other = solid.brep;
    const NurbsSurface& a = face_surface(source, face);

    for (int candidate : active_faces(other)) {
        Point at;

        if (!coincides_at(
            a,
            face_surface(other, candidate),
            uv,
            tolerance,
            at
        ))
            continue;

        const double uv_tol = uv_tolerance(face_surface(other, candidate), tolerance);

        if (brep_classify::face_uv(
            solid,
            candidate,
            at,
            uv_tol
        ) != brep_classify::State::Inside)
            continue;

        const std::vector<const NurbsCurve*> first = boundary_curves(source, face);
        const std::vector<const NurbsCurve*> second = boundary_curves(other, candidate);

        if (!boundary_covers(first, second, tolerance) ||
            !boundary_covers(second, first, tolerance))
            throw std::runtime_error(
                "Native Boolean same-domain regions have unmatched partition boundaries"
            );

        other_uv = at;

        return candidate;
    }

    return -1;
}

/// Return the unit normal of a face out of its solid.
Vector oriented_normal(const BRep& brep, int face, const Point& uv) {

    const std::vector<Vector> derivatives = face_surface(brep, face).evaluate(uv[0], uv[1], 1);
    Vector normal = derivatives[2].cross(derivatives[1]);

    if (!normal.normalize_self())
        throw std::runtime_error("Native Boolean coincident region has a singular normal");

    if (brep.face_orientation(face) == R)
        normal *= -1.0;

    return normal;
}

// ═══════════════════════════════════════════════════════════════════════════
// Selection of faces
// ═══════════════════════════════════════════════════════════════════════════

/// Where a face lies against the other solid.
struct FaceState {
    brep_classify::State state = brep_classify::State::Unknown; // Side of the other solid.
    Point uv; // Parameters of its witness.
    int coincident = -1; // Face it coincides with, -1 for none.
    Point other_uv; // Parameters of the witness there.
};

/// Whether the result fills the sides of a face.
struct Sides {
    bool minus = false; // Behind the face.
    bool plus = false; // In front of the face.
};

/// Selects the faces of one operand that bound the result.
struct Selector {
    const Partition& partition; // Split operand.
    const brep_classify::Solid& own; // The same, prepared for queries.
    const brep_classify::Solid& solid; // Other operand, prepared for queries.
    Operation operation; // Operation.
    double tolerance; // Tolerance of the operation.
    std::vector<std::vector<int>> around = {}; // Faces joined across each edge.
    std::vector<brep_classify::State> known = {}; // State of each face, Unknown where not decided.

    /// Return whether the operand is the second.
    bool second() const {
        return partition.operand == 1;
    }

    /// Return whether faces across each edge lie on one side of the other solid.
    std::vector<bool> open_edges() const {

        const BRep& source = partition.brep;
        std::vector<bool> open(source.edge_count(), false);
        std::vector<bool> seen(source.edge_count(), false);

        for (const split::EdgePiece& piece : partition.pieces) {
            if (piece.edge < 0 || piece.edge >= source.edge_count() || seen[piece.edge])
                continue;

            seen[piece.edge] = true;
            open[piece.edge] = piece.section < 0 && piece.exact &&
                !source.m_edges[piece.edge].degenerated;
        }

        return open;
    }

    /// List the faces joined across every open edge.
    void prepare(const std::vector<int>& faces) {

        const BRep& source = partition.brep;
        const std::vector<bool> open = open_edges();
        around.resize(source.edge_count());
        known.assign(source.face_count(), brep_classify::State::Unknown);

        for (int face : faces)
            for (const BRepRef& wire : source.m_faces[face].wires)
                for (const BRepRef& edge : source.wire_edges(wire))
                    if (open[edge.index])
                        around[edge.index].push_back(face);
    }

    /// Return the side of the other solid a face lies on, by a witness.
    FaceState classify(int face) const {

        const NurbsSurface& surface = face_surface(partition.brep, face);
        FaceState found;
        found.uv = interior(
            own,
            face,
            tolerance,
            nullptr
        );
        const Point p = surface.point_at(found.uv[0], found.uv[1]);
        found.state = brep_classify::point(solid, p, tolerance);

        if (found.state == brep_classify::State::Unknown)
            throw ClassificationError(
                solid.brep,
                p,
                face,
                second(),
                tolerance
            );

        if (found.state != brep_classify::State::Boundary)
            return found;

        found.coincident = coincident_region(
            partition.brep,
            face,
            solid,
            found.uv,
            found.other_uv,
            tolerance
        );

        if (found.coincident >= 0)
            return found;

        found.uv = interior(
            own,
            face,
            tolerance,
            &solid
        );
        found.state = brep_classify::point(
            solid,
            surface.point_at(found.uv[0], found.uv[1]),
            tolerance
        );

        if (found.state != brep_classify::State::Inside &&
            found.state != brep_classify::State::Outside)
            throw std::runtime_error("Native Boolean interior witness remained unresolved");

        return found;
    }

    /// Give the state of a face to the faces joined with it across open edges.
    void spread(int face, brep_classify::State state) {

        const BRep& source = partition.brep;
        known[face] = state;

        if (state == brep_classify::State::Boundary)
            return;

        std::vector<int> joined{face};

        for (size_t i = 0; i < joined.size(); ++i)
            for (const BRepRef& wire : source.m_faces[joined[i]].wires)
                for (const BRepRef& edge : source.wire_edges(wire))
                    for (int next : around[edge.index])
                        if (known[next] == brep_classify::State::Unknown) {
                            known[next] = state;
                            joined.push_back(next);
                        }
    }

    /// Return the sides of a face off the other solid's boundary that the result fills.
    Sides sides_apart(brep_classify::State state) const {

        const bool inside = state == brep_classify::State::Inside;

        if (second())
            return {occupied(inside, true, operation), occupied(inside, false, operation)};

        return {occupied(true, inside, operation), occupied(false, inside, operation)};
    }

    /// Return the sides of a coincident face that the result fills.
    Sides sides_coincident(int face, const FaceState& found) const {

        const Vector own_normal = oriented_normal(partition.brep, face, found.uv);
        const double sense = own_normal.dot(
            oriented_normal(solid.brep, found.coincident, found.other_uv)
        );

        if (!std::isfinite(sense) || std::abs(sense) < 1.0 - 1e-8)
            throw std::runtime_error(
                "Native Boolean could not resolve coincident face orientation"
            );

        return {occupied(true, sense > 0.0, operation), occupied(false, sense < 0.0, operation)};
    }

    /// Add the faces that bound the result, coincident ones for the first operand only.
    void select(std::vector<brep_assemble::FaceUse>& uses) {

        const std::vector<int> faces = active_faces(partition.brep);
        prepare(faces);

        for (int face : faces) {
            FaceState found;
            found.state = known[face];

            if (found.state == brep_classify::State::Unknown) {
                found = classify(face);
                spread(face, found.state);
            }

            Sides sides;

            if (found.state != brep_classify::State::Boundary)
                sides = sides_apart(found.state);
            else if (second())
                continue;
            else
                sides = sides_coincident(face, found);

            if (sides.minus != sides.plus) {
                brep_assemble::FaceUse use;
                use.brep = &partition.brep;
                use.face = face;
                use.reversed = sides.plus;
                use.pieces = &partition.pieces;
                use.operand = partition.operand;
                uses.push_back(use);
            }
        }
    }
};

/// Return the faces of both operands that bound the result.
std::vector<brep_assemble::FaceUse> select_faces(
    const Partition& a,
    const Partition& b,
    Operation operation,
    double tolerance
) {

    std::vector<brep_assemble::FaceUse> selected;
    report_phase("select_a");
    const brep_classify::Solid solid_a(a.brep);
    const brep_classify::Solid solid_b(b.brep);
    Selector{a, solid_a, solid_b, operation, tolerance}.select(selected);
    report_phase("select_b");
    Selector{b, solid_b, solid_a, operation, tolerance}.select(selected);

    return selected;
}

// ═══════════════════════════════════════════════════════════════════════════
// Edges joined at a vertex
// ═══════════════════════════════════════════════════════════════════════════

/// Edge that starts or ends at a vertex.
struct EdgeEnd {
    int edge; // Edge index.
    bool last; // Whether it ends there.
};

/// Places of two edges in a wire.
struct WireUse {
    int wire; // Wire index.
    int first; // Place of the first edge.
    int second; // Place of the second edge.
};

/// Two edges that meet at a vertex.
struct EdgeJoint {
    int e1 = -1; // Edge that is kept.
    int e2 = -1; // Edge that is dropped.
    bool flip1 = false; // Whether the first starts at the vertex.
    bool flip2 = false; // Whether the second ends at the vertex.
    bool analytic = false; // Whether they are ranges of one line or conic.
    std::pair<double, double> d1 = {0.0, 0.0}; // Range of the first.
    std::pair<double, double> d2 = {0.0, 0.0}; // Range of the second.
};

/// Return whether two curves are one line or conic.
bool same_conic(const Curve& p, const Curve& q, double tolerance) {

    if (p.kind() != q.kind() || p.kind() == Curve::Kind::Nurbs)
        return false;

    if (!(p.origin().distance(q.origin()) <= tolerance && p.x().dot(q.x()) >= 1.0 - 1e-12))
        return false;

    if (p.kind() != Curve::Kind::Line && !(p.y().dot(q.y()) >= 1.0 - 1e-12))
        return false;

    return std::abs(p.radius() - q.radius()) <= tolerance &&
        std::abs(p.minor() - q.minor()) <= tolerance;
}

/// Return whether a range starts where another ends, moving it by the whole periods between them.
bool make_adjacent(
    const std::pair<double, double>& first,
    std::pair<double, double>& second,
    double period
) {

    const double gap = second.first - first.second;
    double turns = 0.0;

    if (period > 0.0)
        turns = std::round(gap / period) * period;

    const double largest = std::max({1.0, std::abs(first.second), std::abs(second.first)});

    if (std::abs(gap - turns) > 1e-9 * largest)
        return false;

    second = {second.first - turns, second.second - turns};

    return true;
}

/// Join the curves of two edges end to start; return whether they meet.
bool joined_curve(
    NurbsCurve a,
    NurbsCurve b,
    const EdgeJoint& joint,
    double tolerance,
    NurbsCurve& out
) {

    if (joint.flip1)
        a.reverse();

    if (joint.flip2)
        b.reverse();

    if (!a.set_domain(joint.d1.first, joint.d1.second) ||
        !b.set_domain(joint.d2.first, joint.d2.second))
        return false;

    const std::vector<NurbsCurve> joined = NurbsCurve::join({a, b}, tolerance);

    if (joined.size() != 1 || joined[0].domain().first != joint.d1.first)
        return false;

    if (joined[0].point_at_start().distance(a.point_at_start()) > tolerance)
        return false;

    if (joined[0].point_at_end().distance(b.point_at_end()) > tolerance)
        return false;

    out = joined[0];

    return true;
}

/// Keep the items that are not dropped; return the new index of each, -1 where dropped.
template <typename T>
std::vector<int> keep_items(std::vector<T>& items, const std::vector<bool>& drop) {

    std::vector<int> index(items.size(), -1);
    std::vector<T> kept;

    for (size_t i = 0; i < items.size(); ++i)
        if (!drop[i]) {
            index[i] = static_cast<int>(kept.size());
            kept.push_back(std::move(items[i]));
        }

    items = std::move(kept);

    return index;
}

/// Set whether the pcurves of an edge are unused.
void mark_pcurves(const BRepEdge& e, std::vector<bool>& stale, bool value) {
    for (const BRepCurveOnSurface& p : e.pcurves) {
        if (p.curve_2d_index >= 0)
            stale[p.curve_2d_index] = value;

        if (p.curve_2d_index_2 >= 0)
            stale[p.curve_2d_index_2] = value;
    }
}

/// Replace an index by its new one, -1 kept.
void renumber(int& index, const std::vector<int>& renumbered) {
    if (index >= 0)
        index = renumbered[index];
}

/// Joins edges at vertices that no other edge meets.
struct EdgeJoiner {
    BRep& b; // BRep.
    double tolerance; // Largest gap to join over.
    std::vector<bool> dropped_edge = {}; // Edges joined into others.
    std::vector<bool> dropped_vertex = {}; // Vertices joined over.
    std::vector<bool> stale_3d = {}; // Curves replaced.
    std::vector<bool> stale_2d = {}; // Pcurves replaced.

    /// Start with nothing dropped.
    void prepare() {

        dropped_edge.assign(b.edge_count(), false);
        dropped_vertex.assign(b.vertex_count(), false);
        stale_3d.assign(b.m_curves_3d.size(), false);
        stale_2d.assign(b.m_curves_2d.size(), false);
    }

    /// Return the edge ends at a vertex.
    std::vector<EdgeEnd> ends_at(int v) const {

        std::vector<EdgeEnd> ends;

        for (int e = 0; e < b.edge_count(); ++e) {
            if (dropped_edge[e])
                continue;

            if (b.m_edges[e].start_vertex == v)
                ends.push_back({e, false});

            if (b.m_edges[e].end_vertex == v)
                ends.push_back({e, true});
        }

        return ends;
    }

    /// Return whether an edge and its pcurves are all NURBS.
    bool freeform(const BRepEdge& e) const {

        if (b.m_curves_3d[e.curve_3d_index].kind() != Curve::Kind::Nurbs)
            return false;

        for (const BRepCurveOnSurface& p : e.pcurves) {
            if (p.curve_2d_index >= 0 &&
                b.m_curves_2d[p.curve_2d_index].kind() != Curve::Kind::Nurbs)
                return false;

            if (p.curve_2d_index_2 >= 0 &&
                b.m_curves_2d[p.curve_2d_index_2].kind() != Curve::Kind::Nurbs)
                return false;
        }

        return true;
    }

    /// Find the two edges that alone meet at a vertex; return whether their kinds can be joined.
    bool find_joint(int v, EdgeJoint& joint) const {

        std::vector<EdgeEnd> ends = ends_at(v);

        if (ends.size() != 2 || ends[0].edge == ends[1].edge)
            return false;

        const int curve = b.m_edges[ends[0].edge].curve_3d_index;
        const bool leaves_first = !ends[0].last && ends[1].last;

        if (leaves_first && curve >= 0 && b.m_curves_3d[curve].kind() != Curve::Kind::Nurbs)
            std::swap(ends[0], ends[1]);

        joint.e1 = ends[0].edge;
        joint.e2 = ends[1].edge;
        joint.flip1 = !ends[0].last;
        joint.flip2 = ends[1].last;
        const BRepEdge& x = b.m_edges[joint.e1];
        const BRepEdge& y = b.m_edges[joint.e2];

        if (x.degenerated || y.degenerated || x.pcurves.size() != y.pcurves.size())
            return false;

        const Curve& cx = b.m_curves_3d[x.curve_3d_index];
        const Curve& cy = b.m_curves_3d[y.curve_3d_index];
        joint.analytic = cx.kind() != Curve::Kind::Nurbs || cy.kind() != Curve::Kind::Nurbs;

        if (joint.analytic)
            return !joint.flip1 && !joint.flip2 && same_conic(cx, cy, tolerance);

        return freeform(x) && freeform(y);
    }

    /// Return whether a use has a direction.
    static bool runs(const BRepRef& ref) {
        return ref.orientation == F || ref.orientation == R;
    }

    /// Return whether a wire that uses two edges runs one right after the other, once each.
    static bool consecutive(
        const std::vector<BRepRef>& refs,
        const EdgeJoint& joint,
        WireUse& use,
        bool& uses_them
    ) {

        const int n = static_cast<int>(refs.size());
        int count1 = 0;
        int count2 = 0;

        for (int i = 0; i < n; ++i) {
            if (refs[i].index == joint.e1) {
                use.first = i;
                ++count1;
            } else if (refs[i].index == joint.e2) {
                use.second = i;
                ++count2;
            }
        }

        uses_them = count1 != 0 || count2 != 0;

        if (!uses_them)
            return true;

        if (count1 != 1 || count2 != 1 || !runs(refs[use.first]) || !runs(refs[use.second]))
            return false;

        const bool toward = (refs[use.first].orientation == F) != joint.flip1;
        int next = (use.first + n - 1) % n;

        if (toward)
            next = (use.first + 1) % n;

        return use.second == next && ((refs[use.second].orientation == F) != joint.flip2) == toward;
    }

    /// Find the wires that use two edges; return whether all run one right after the other.
    bool find_uses(const EdgeJoint& joint, std::vector<WireUse>& uses) const {

        for (int w = 0; w < static_cast<int>(b.m_wires.size()); ++w) {
            WireUse use{w, -1, -1};
            bool uses_them = false;

            if (!consecutive(
                b.m_wires[w].edges,
                joint,
                use,
                uses_them
            ))
                return false;

            if (uses_them)
                uses.push_back(use);
        }

        return !uses.empty();
    }

    /// Join the pcurves of one direction of a seam or face use; return whether they meet.
    bool join_pcurve(
        const EdgeJoint& joint,
        const BRepCurveOnSurface& p,
        const BRepCurveOnSurface& q,
        bool second,
        BRepCurveOnSurface& joined,
        std::vector<NurbsCurve>& curves_2d
    ) const {

        const bool a = second != joint.flip1 && p.curve_2d_index_2 >= 0;
        const bool c = second != joint.flip2 && q.curve_2d_index_2 >= 0;
        int ia = p.curve_2d_index;
        int ic = q.curve_2d_index;

        if (a)
            ia = p.curve_2d_index_2;

        if (c)
            ic = q.curve_2d_index_2;

        int index = ia;
        std::array<double, 2> range = {0.0, 0.0};
        const Curve& ca = b.m_curves_2d[ia];
        const Curve& cc = b.m_curves_2d[ic];

        if (ca.kind() != Curve::Kind::Nurbs || cc.kind() != Curve::Kind::Nurbs) {
            const std::pair<double, double> r1 = b.pcurve_range(p, a);
            std::pair<double, double> r2 = b.pcurve_range(q, c);

            if (!same_conic(ca, cc, tolerance) || !make_adjacent(r1, r2, ca.period()))
                return false;

            range = {r1.first, r2.second};
        } else {
            NurbsCurve pcurve;

            if (!joined_curve(
                b.pcurve(p, a).nurbs(),
                b.pcurve(q, c).nurbs(),
                joint,
                tolerance,
                pcurve
            ))
                return false;

            index = static_cast<int>(b.m_curves_2d.size() + curves_2d.size());
            curves_2d.push_back(pcurve);
        }

        if (second) {
            joined.curve_2d_index_2 = index;
            joined.range_2 = range;
        } else {
            joined.curve_2d_index = index;
            joined.range = range;
        }

        return true;
    }

    /// Join the pcurves of two edges surface by surface; return whether all meet.
    bool join_pcurves(
        const EdgeJoint& joint,
        std::vector<BRepCurveOnSurface>& pcurves,
        std::vector<NurbsCurve>& curves_2d
    ) const {

        for (const BRepCurveOnSurface& p : b.m_edges[joint.e1].pcurves) {
            const BRepCurveOnSurface* q = nullptr;

            for (const BRepCurveOnSurface& c : b.m_edges[joint.e2].pcurves)
                if (!q && c.surface_index == p.surface_index)
                    q = &c;

            const bool seam = p.curve_2d_index_2 >= 0;

            if (!q || seam != (q->curve_2d_index_2 >= 0))
                return false;

            BRepCurveOnSurface joined{p.surface_index, -1, -1};

            if (!join_pcurve(
                joint,
                p,
                *q,
                false,
                joined,
                curves_2d
            ))
                return false;

            if (seam &&
                !join_pcurve(
                    joint,
                    p,
                    *q,
                    true,
                    joined,
                    curves_2d
                ))
                return false;

            pcurves.push_back(joined);
        }

        return true;
    }

    /// Let the wires run the joined edge where they ran the two.
    void replace_uses(const EdgeJoint& joint, const std::vector<WireUse>& uses) {
        for (const WireUse& use : uses) {
            std::vector<BRepRef>& refs = b.m_wires[use.wire].edges;
            const bool toward = (refs[use.first].orientation == F) != joint.flip1;
            refs[use.first] = {joint.e1, R};

            if (toward)
                refs[use.first].orientation = F;

            refs.erase(refs.begin() + use.second);
        }
    }

    /// Give the first edge the vertices, tolerance and range of both.
    void extend_edge(const EdgeJoint& joint) {

        BRepEdge& x = b.m_edges[joint.e1];
        const BRepEdge& y = b.m_edges[joint.e2];

        if (joint.flip1)
            x.start_vertex = x.end_vertex;

        x.end_vertex = y.end_vertex;

        if (joint.flip2)
            x.end_vertex = y.start_vertex;

        x.tolerance = std::max(x.tolerance, y.tolerance);
        x.range = {0.0, 0.0};

        if (joint.analytic)
            x.range = {joint.d1.first, joint.d2.second};
    }

    /// Join the edges at a vertex where they can be.
    void join_at(int v) {

        EdgeJoint joint;
        std::vector<WireUse> uses;

        if (!find_joint(v, joint) || !find_uses(joint, uses))
            return;

        joint.d1 = b.edge_range(joint.e1);
        joint.d2 = b.edge_range(joint.e2);
        NurbsCurve curve;
        bool meet = false;

        if (joint.analytic)
            meet = make_adjacent(
                joint.d1,
                joint.d2,
                b.m_curves_3d[b.m_edges[joint.e1].curve_3d_index].period()
            );
        else
            meet = joined_curve(
                b.edge_nurbs(joint.e1),
                b.edge_nurbs(joint.e2),
                joint,
                tolerance,
                curve
            );

        std::vector<BRepCurveOnSurface> pcurves;
        std::vector<NurbsCurve> curves_2d;

        if (!meet || !join_pcurves(joint, pcurves, curves_2d))
            return;

        for (int e : {joint.e1, joint.e2}) {
            stale_3d[b.m_edges[e].curve_3d_index] = true;
            mark_pcurves(b.m_edges[e], stale_2d, true);
        }

        replace_uses(joint, uses);
        extend_edge(joint);

        if (!joint.analytic) {
            b.m_edges[joint.e1].curve_3d_index = b.add_curve_3d(curve);
            stale_3d.push_back(false);
        }

        b.m_edges[joint.e1].pcurves = pcurves;
        b.m_curves_2d.insert(b.m_curves_2d.end(), curves_2d.begin(), curves_2d.end());
        stale_2d.resize(b.m_curves_2d.size(), false);
        dropped_edge[joint.e2] = true;
        dropped_vertex[v] = true;
    }

    /// Remove what was dropped or replaced and is used no more.
    void compact() {

        for (int e = 0; e < b.edge_count(); ++e) {
            if (dropped_edge[e])
                continue;

            if (b.m_edges[e].curve_3d_index >= 0)
                stale_3d[b.m_edges[e].curve_3d_index] = false;

            mark_pcurves(b.m_edges[e], stale_2d, false);
        }

        const std::vector<int> curve_3d = keep_items(b.m_curves_3d, stale_3d);
        const std::vector<int> curve_2d = keep_items(b.m_curves_2d, stale_2d);
        const std::vector<int> vertex = keep_items(b.m_vertices, dropped_vertex);
        const std::vector<int> edge = keep_items(b.m_edges, dropped_edge);

        for (BRepEdge& e : b.m_edges) {
            e.start_vertex = vertex[e.start_vertex];
            e.end_vertex = vertex[e.end_vertex];
            renumber(e.curve_3d_index, curve_3d);

            for (BRepCurveOnSurface& p : e.pcurves) {
                renumber(p.curve_2d_index, curve_2d);
                renumber(p.curve_2d_index_2, curve_2d);
            }
        }

        for (BRepWire& w : b.m_wires)
            for (BRepRef& r : w.edges)
                r.index = edge[r.index];
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Record of a failed assembly
// ═══════════════════════════════════════════════════════════════════════════

/// Operands and split operands of an assembly that failed.
struct FailedAssembly {
    const BRep& first; // First operand.
    const BRep& second; // Second operand.
    const Partition& a; // First operand, split.
    const Partition& b; // Second operand, split.
    const std::vector<brep_assemble::FaceUse>& selected; // Faces selected.
    Operation operation; // Operation.
    double tolerance; // Tolerance of the operation.
};

/// Return the attempts to nest shells as JSON.
nlohmann::ordered_json containment_json(const brep_assemble::TopologyError& error) {

    nlohmann::ordered_json rows = nlohmann::ordered_json::array();

    for (const brep_assemble::ContainmentAttempt& attempt : error.containment_attempts) {
        nlohmann::ordered_json row;
        row["shell"] = attempt.shell;
        row["reference_shell"] = attempt.reference_shell;
        row["face"] = attempt.face;
        row["uv"] = coordinates(attempt.uv);
        row["point"] = coordinates(attempt.point);
        row["state"] = static_cast<int>(attempt.state);
        rows.push_back(std::move(row));
    }

    return rows;
}

/// Return the hits of a ray as JSON.
nlohmann::ordered_json hits_json(const brep_classify::RayResult& ray) {

    nlohmann::ordered_json rows = nlohmann::ordered_json::array();

    for (const brep_classify::RayHit& hit : ray.hits) {
        nlohmann::ordered_json row;
        row["point"] = coordinates(hit.point);
        row["distance"] = hit.distance;
        row["distance_enclosure"] = hit.distance_enclosure;
        row["face"] = hit.face;
        row["uv"] = std::array<double, 2>{hit.u, hit.v};
        row["trim"] = static_cast<int>(hit.trim);
        row["crossing"] = hit.crossing;
        rows.push_back(std::move(row));
    }

    return rows;
}

/// Return the attempts to orient shells as JSON.
nlohmann::ordered_json orientation_json(const brep_assemble::TopologyError& error) {

    nlohmann::ordered_json rows = nlohmann::ordered_json::array();

    for (const brep_assemble::OrientationAttempt& attempt : error.orientation_attempts) {
        nlohmann::ordered_json row;
        row["shell"] = attempt.shell;
        row["face"] = attempt.face;
        row["axis"] = attempt.axis;
        row["side"] = attempt.side;
        row["uv"] = coordinates(attempt.uv);
        row["origin"] = coordinates(attempt.origin);
        row["target"] = coordinates(attempt.target);
        row["complete"] = attempt.ray.complete;
        row["failure"] = attempt.ray.failure;
        row["unresolved_face"] = attempt.ray.unresolved_face;
        row["unresolved_domain"] = attempt.ray.unresolved_domain;
        row["hits"] = hits_json(attempt.ray);
        row["crossing"] = attempt.crossing;
        row["decision"] = attempt.reason;
        rows.push_back(std::move(row));
    }

    return rows;
}

/// Return a split operand as JSON.
nlohmann::ordered_json shape_json(const Partition& partition) {

    nlohmann::ordered_json pieces = nlohmann::ordered_json::array();

    for (const split::EdgePiece& piece : partition.pieces) {
        nlohmann::ordered_json row;
        row["source_edge"] = piece.source_edge;
        row["section"] = piece.section;
        row["edge"] = piece.edge;
        row["first"] = piece.first;
        row["last"] = piece.last;
        pieces.push_back(std::move(row));
    }

    nlohmann::ordered_json shape;
    shape["brep"] = partition.brep.jsondump();
    shape["operand"] = partition.operand;
    shape["pieces"] = std::move(pieces);

    return shape;
}

/// Return the selected faces as JSON.
nlohmann::ordered_json faces_json(const FailedAssembly& failed) {

    nlohmann::ordered_json rows = nlohmann::ordered_json::array();

    for (const brep_assemble::FaceUse& face : failed.selected) {
        if (face.brep != &failed.a.brep && face.brep != &failed.b.brep)
            throw std::runtime_error("Assembly failure has an unknown selected shape owner");

        nlohmann::ordered_json row;
        row["shape"] = int(face.brep != &failed.a.brep);
        row["face"] = face.face;
        row["reversed"] = face.reversed;
        row["operand"] = face.operand;
        rows.push_back(std::move(row));
    }

    return rows;
}

/// Return the images of the edges as JSON.
nlohmann::ordered_json images_json(const brep_assemble::TopologyError& error) {

    nlohmann::ordered_json rows = nlohmann::ordered_json::array();

    for (const brep_assemble::TopologyImage& image : error.images) {
        nlohmann::ordered_json row;
        row["input"] = image.input;
        row["local_edge"] = image.local_edge;
        row["original_edge"] = image.original_edge;
        row["section"] = image.section;
        row["output_edge"] = image.output_edge;
        row["first"] = image.first;
        row["last"] = image.last;
        row["reversed"] = image.reversed;
        rows.push_back(std::move(row));
    }

    return rows;
}

/// Return a failed assembly as JSON.
nlohmann::ordered_json failure_json(
    const FailedAssembly& failed,
    const brep_assemble::TopologyError& error
) {

    nlohmann::ordered_json orientations = nlohmann::ordered_json::array();

    for (BRepOrientation orientation : error.face_orientations)
        orientations.push_back(static_cast<int>(orientation));

    nlohmann::ordered_json operands = nlohmann::ordered_json::array();
    operands.push_back(failed.first.jsondump());
    operands.push_back(failed.second.jsondump());
    nlohmann::ordered_json shapes = nlohmann::ordered_json::array();
    shapes.push_back(shape_json(failed.a));
    shapes.push_back(shape_json(failed.b));
    nlohmann::ordered_json row;
    row["schema"] = "native_boolean_assembly_failure_v1";
    row["failure"] = error.what();
    row["operation"] = static_cast<int>(failed.operation);
    row["tolerance"] = failed.tolerance;
    row["operands"] = std::move(operands);
    row["assembly_shapes"] = std::move(shapes);
    row["assembly_faces"] = faces_json(failed);
    row["partial"] = error.partial.jsondump();
    row["face_orientations"] = std::move(orientations);
    row["images"] = images_json(error);
    row["input_index_contract"] = "image.input is the first selected FaceUse for its BRep owner; "
        "assembly_faces[input].shape identifies its unique owner";
    row["assembly_stage"] = error.stage;
    row["orientation_attempts"] = orientation_json(error);
    row["containment_attempts"] = containment_json(error);

    return row;
}

/// Append a failed assembly to a file.
void observe_failure(
    const char* path,
    const FailedAssembly& failed,
    const brep_assemble::TopologyError& error
) {

    const nlohmann::ordered_json row = failure_json(failed, error);
    std::ofstream output(path, std::ios::app | std::ios::binary);

    if (!output || !(output << row.dump() << '\n'))
        throw std::runtime_error(
            std::string("Cannot write Boolean assembly failure observation: ") + path
        );

    output.flush();

    if (!output)
        throw std::runtime_error(
            std::string("Cannot flush Boolean assembly failure observation: ") + path
        );

    output.close();

    if (!output)
        throw std::runtime_error(
            std::string("Cannot close Boolean assembly failure observation: ") + path
        );
}

/// Record a failed assembly where that is asked for; never throws.
void try_observe_failure(const FailedAssembly& failed, const brep_assemble::TopologyError& error) {

    const char* path = observation_path("LAIKA_BOOLEAN_FAILURE_OBSERVATION");

    if (!path)
        return;

    try {
        observe_failure(path, failed, error);
    } catch (const std::exception& capture_error) {
        std::fprintf(stderr, "Boolean failure observation failed: %s\n", capture_error.what());
        std::fflush(stderr);
    } catch (...) {
        std::fprintf(stderr, "Boolean failure observation failed with unknown error\n");
        std::fflush(stderr);
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// Operands of an operation
// ═══════════════════════════════════════════════════════════════════════════

/// Return whether a BRep has nothing in it.
bool empty(const BRep& brep) {
    return brep.m_faces.empty() && brep.m_vertices.empty() && brep.m_edges.empty() &&
        brep.m_wires.empty() && brep.m_shells.empty() && brep.m_solids.empty();
}

/// Return the result where an operand is empty.
BRep empty_operation(const BRep& first, const BRep& second, Operation operation) {

    switch (operation) {
    case Operation::Union:
    case Operation::Xor:
        if (empty(first))
            return second;
        return first;
    case Operation::Intersection:
        return {};
    case Operation::Difference:
        if (empty(first))
            return {};
        return first;
    }

    throw std::invalid_argument("Unknown native BRep Boolean operation");
}

/// Throw where an operand is no closed solid.
void check_solid(const BRep& input) {
    if (!empty(input) && (!input.is_valid() || !input.is_solid()))
        throw std::invalid_argument("Native BRep Booleans require closed oriented solid operands");
}

/// Throw where the outer trim of a face runs against its orientation.
void check_trims(const BRep& input, double tolerance) {
    for (int face : active_faces(input))
        if (trim_against_use(input, face, tolerance))
            throw std::invalid_argument(
                "Native BRep Boolean operand face " + std::to_string(face) +
                    " has its outer trim running against its orientation"
            );
}

/// Throw where the operands or the tolerance cannot be used.
void check_operands(const BRep& first, const BRep& second, double tolerance) {

    if (!std::isfinite(tolerance) || tolerance <= 0.0)
        throw std::invalid_argument("Native BRep Boolean tolerance must be finite and positive");

    check_solid(first);
    check_solid(second);
    check_trims(first, tolerance);
    check_trims(second, tolerance);
}

}

BRep joined_edges(BRep b, double tolerance, const std::vector<bool>& keep) {

    EdgeJoiner joiner{b, tolerance};
    joiner.prepare();

    for (int v = 0; v < b.vertex_count(); ++v)
        if (v >= static_cast<int>(keep.size()) || !keep[v])
            joiner.join_at(v);

    joiner.compact();

    return b;
}

BRep apply(
    const BRep& first,
    const BRep& second,
    Operation operation,
    double tolerance
) {

    if (!first.is_nurbs() || !second.is_nurbs())
        return apply(
            first.as_nurbs(),
            second.as_nurbs(),
            operation,
            tolerance
        );

    check_operands(first, second, tolerance);

    if (empty(first) || empty(second))
        return empty_operation(first, second, operation);

    nurbs_memo::Scope reuse;
    report_phase("section");
    const brep_section::FaceResult sections = brep_section::interferences(first, second, tolerance);

    if (!sections.complete)
        throw std::runtime_error(sections.failure);

    report_interferences(sections);
    report_phase("partition_a");
    const Partition a = partition(
        first,
        second,
        sections,
        0,
        tolerance
    );
    report_phase("partition_b");
    const Partition b = partition(
        second,
        first,
        sections,
        1,
        tolerance
    );
    const std::vector<brep_assemble::FaceUse> selected = select_faces(
        a,
        b,
        operation,
        tolerance
    );
    report_phase("assemble");

    try {
        BRep result = joined_edges(brep_assemble::assemble(selected, tolerance), tolerance);
        report_phase("complete");

        return result;
    } catch (const brep_assemble::TopologyError& error) {
        try_observe_failure({first, second, a, b, selected, operation, tolerance}, error);
        throw;
    }
}

}
