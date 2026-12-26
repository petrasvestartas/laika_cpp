#pragma once

#include "brep.h"
#include <string>
#include <utility>
#include <vector>

namespace laika_cpp::brep_face_boundary {

/// One use of an edge by a loop of a face.
struct Use {
    BRepRef edge; // Edge with the direction the loop runs it.
    int pcurve = -1; // Index of its pcurve on the face, -1 without one.
    int first_vertex = -1; // Vertex where the use starts.
    int last_vertex = -1; // Vertex where the use ends.
    bool degenerated = false; // Whether the edge is a point.
    bool has_world_domain = false; // Whether the edge has a curve.
    std::pair<double, double> world_domain{}; // Domain of the curve.
    std::pair<double, double> pcurve_domain{}; // Domain of the pcurve.
};

/// A loop of a face.
struct Wire {
    BRepRef reference; // Wire with its orientation in the face.
    std::vector<Use> uses; // Uses in the order they are walked.
};

/// The loops of a face or why they could not be read.
struct Result {
    const BRep* owner = nullptr; // BRep of the face.
    int face = -1; // Face index.
    std::vector<Wire> wires; // Loops of the face.
    bool complete = false; // Whether every loop was read and is closed.
    std::string failure; // Reason where not.
};

namespace detail {

/// Return whether a use bounds material.
inline bool active(BRepOrientation orientation) {
    return orientation == BRepOrientation::Forward || orientation == BRepOrientation::Reversed;
}

/// Return whether an index lies within a pool.
template <typename Item>
bool within(int index, const std::vector<Item>& pool) {
    return index >= 0 && index < static_cast<int>(pool.size());
}

/// Return whether an active use of an edge has one pcurve only on a surface.
inline bool unique_association(const BRepEdge& edge, int support, BRepOrientation orientation) {

    int associated = -1;

    for (const BRepCurveOnSurface& image : edge.pcurves) {
        if (image.surface_index != support)
            continue;

        int selected = image.curve_2d_index;

        if (orientation == BRepOrientation::Reversed && image.curve_2d_index_2 >= 0)
            selected = image.curve_2d_index_2;

        if (associated >= 0 && selected != associated && active(orientation))
            return false;

        associated = selected;
    }

    return true;
}

/// Read the vertices and curve of a use; return why they cannot be read, empty where they can.
inline std::string extract_edge(const BRep& brep, const BRepRef& ref, Use& use) {

    if (!within(ref.index, brep.m_edges))
        return "Boundary edge index is invalid";

    const BRepEdge& edge = brep.m_edges[ref.index];

    if (!within(edge.start_vertex, brep.m_vertices) || !within(edge.end_vertex, brep.m_vertices))
        return "Boundary vertex index is invalid";

    use.edge = ref;
    use.degenerated = edge.degenerated;
    use.first_vertex = edge.start_vertex;
    use.last_vertex = edge.end_vertex;

    if (ref.orientation == BRepOrientation::Reversed)
        std::swap(use.first_vertex, use.last_vertex);

    if (edge.degenerated && edge.start_vertex != edge.end_vertex)
        return "Degenerated boundary has distinct vertex identities";

    if (!edge.degenerated) {
        if (!within(edge.curve_3d_index, brep.m_curves_3d))
            return "Boundary world curve index is invalid";

        use.has_world_domain = true;
        use.world_domain = brep.m_curves_3d[edge.curve_3d_index].nurbs().domain();
    }

    return "";
}

/// Read the pcurve of a use on its face; return why it cannot be read, empty where it can.
inline std::string extract_pcurve(
    const BRep& brep,
    int face,
    const BRepRef& ref,
    Use& use
) {

    if (!unique_association(
        brep.m_edges[ref.index],
        brep.m_faces[face].surface_index,
        ref.orientation
    ))
        return "Boundary has ambiguous pcurve associations on one support";

    use.pcurve = brep.pcurve_index(ref.index, face, ref.orientation);

    if (use.pcurve >= static_cast<int>(brep.m_curves_2d.size()))
        return "Boundary pcurve index is invalid";

    if (use.pcurve >= 0)
        use.pcurve_domain = brep.m_curves_2d[use.pcurve].nurbs().domain();

    if (active(ref.orientation) && use.pcurve < 0)
        return "Boundary use has no pcurve on its support";

    return "";
}

/// Read a loop of a face; return why it cannot be read or is open, empty where it is closed.
inline std::string extract_wire(
    const BRep& brep,
    int face,
    const BRepRef& ref,
    Wire& wire
) {

    if (!within(ref.index, brep.m_wires))
        return "Boundary wire index is invalid";

    wire.reference = ref;
    const std::vector<BRepRef> edges = brep.wire_edges(ref);

    if (edges.empty())
        return "Boundary wire is empty";

    int first = -1;
    int previous = -1;

    for (const BRepRef& edge : edges) {
        Use use;
        std::string failure = extract_edge(brep, edge, use);

        if (failure.empty())
            failure = extract_pcurve(
                brep,
                face,
                edge,
                use
            );

        if (!failure.empty())
            return failure;

        if (active(edge.orientation)) {
            if (previous >= 0 && previous != use.first_vertex)
                return "Boundary vertex chain is open";

            if (first < 0)
                first = use.first_vertex;

            previous = use.last_vertex;
        }

        wire.uses.push_back(use);
    }

    if (first >= 0 && previous != first)
        return "Boundary vertex chain is not closed";

    return "";
}

}

/// Return the loops of a face as edge uses that close at their vertices.
inline Result extract(const BRep& brep, int face) {

    Result result;
    result.owner = &brep;
    result.face = face;

    if (!detail::within(face, brep.m_faces)) {
        result.failure = "Face index is invalid";

        return result;
    }

    const BRepFace& boundary = brep.m_faces[face];

    if (!detail::within(boundary.surface_index, brep.m_surfaces)) {
        result.failure = "Face support index is invalid";

        return result;
    }

    if (boundary.wires.empty()) {
        result.failure = "Face has no boundary wires";

        return result;
    }

    for (const BRepRef& reference : boundary.wires) {
        Wire wire;
        result.failure = detail::extract_wire(
            brep,
            face,
            reference,
            wire
        );

        if (!result.failure.empty())
            return result;

        result.wires.push_back(std::move(wire));
    }

    result.complete = true;

    return result;
}

}
