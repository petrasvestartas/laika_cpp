#pragma once

#include "brep.h"
#include <algorithm>
#include <map>
#include <set>
#include <utility>
#include <vector>

namespace laika_cpp::brep_acceptance {

/// Whether the faces around every vertex of a shell form one closed fan.
enum class VertexLinks {
    Matched, // They do.
    NonManifold, // They do not at some vertex.
    Unsupported, // The shell has uses this cannot judge.
};

/// Edge ends around a vertex, each with the ends its faces lead to.
struct VertexLink {
    std::map<std::pair<int, int>, std::vector<std::pair<int, int>>> neighbours; // By edge and end.
};

/// Return whether the edge ends around a vertex form one cycle.
inline bool link_cycle(const VertexLink& link) {

    if (link.neighbours.empty())
        return false;

    for (const std::pair<const std::pair<int, int>, std::vector<std::pair<int, int>>>& node :
        link.neighbours)
        if (node.second.size() != 2)
            return false;

    std::set<std::pair<int, int>> visited;
    std::vector<std::pair<int, int>> queue{link.neighbours.begin()->first};
    visited.insert(queue.front());

    for (size_t i = 0; i < queue.size(); ++i)
        for (const std::pair<int, int>& next : link.neighbours.at(queue[i]))
            if (visited.insert(next).second)
                queue.push_back(next);

    return visited.size() == link.neighbours.size();
}

/// Return the vertex where a use starts or ends.
inline int use_vertex(const BRep& brep, const BRepRef& use, bool end) {

    const BRepEdge& edge = brep.m_edges[use.index];

    if ((use.orientation == BRepOrientation::Forward) == end)
        return edge.end_vertex;

    return edge.start_vertex;
}

/// Orient the uses of a loop as the shell sees them; return whether all bound material.
inline bool orient_uses(const BRepRef& face, std::vector<BRepRef>& uses) {

    if (face.orientation == BRepOrientation::Reversed)
        std::reverse(uses.begin(), uses.end());

    for (BRepRef& use : uses) {
        use.orientation = brep_compose(face.orientation, use.orientation);

        if (use.orientation != BRepOrientation::Forward &&
            use.orientation != BRepOrientation::Reversed)
            return false;
    }

    return !uses.empty();
}

/// Collect the uses of a loop that have a curve and note its vertices.
inline VertexLinks regular_sector(
    const BRep& brep,
    const BRepRef& face,
    const BRepRef& wire,
    std::vector<BRepRef>& regular,
    std::map<int, VertexLink>& links
) {

    std::vector<BRepRef> uses = brep.wire_edges(wire);

    if (!orient_uses(face, uses))
        return VertexLinks::Unsupported;

    for (size_t i = 0; i < uses.size(); ++i) {
        const BRepRef& next = uses[(i + 1) % uses.size()];
        const BRepEdge& edge = brep.m_edges[uses[i].index];

        if (edge.degenerated && edge.start_vertex != edge.end_vertex)
            return VertexLinks::Unsupported;

        if (use_vertex(brep, uses[i], true) != use_vertex(brep, next, false))
            return VertexLinks::NonManifold;

        links.try_emplace(edge.start_vertex);
        links.try_emplace(edge.end_vertex);

        if (!edge.degenerated)
            regular.push_back(uses[i]);
    }

    if (regular.empty())
        return VertexLinks::Unsupported;

    return VertexLinks::Matched;
}

/// Link the edge ends that meet at every corner of a loop.
inline void append_sector(
    const BRep& brep,
    const std::vector<BRepRef>& regular,
    std::map<int, VertexLink>& links
) {
    for (size_t i = 0; i < regular.size(); ++i) {
        const BRepRef& a = regular[i];
        const BRepRef& b = regular[(i + 1) % regular.size()];
        const std::pair<int, int> first{a.index, int(a.orientation == BRepOrientation::Forward)};
        const std::pair<int, int> second{b.index, int(b.orientation != BRepOrientation::Forward)};
        VertexLink& link = links[use_vertex(brep, a, true)];
        link.neighbours[first].push_back(second);
        link.neighbours[second].push_back(first);
    }
}

/// Return whether the faces around every vertex of a closed shell form one fan.
inline VertexLinks shell_vertex_links(const BRep& brep, const BRepShell& shell) {

    std::map<int, VertexLink> links;

    for (const BRepRef& face : shell.faces) {
        if (face.orientation != BRepOrientation::Forward &&
            face.orientation != BRepOrientation::Reversed)
            return VertexLinks::Unsupported;

        for (const BRepRef& wire : brep.m_faces[face.index].wires) {
            std::vector<BRepRef> regular;
            const VertexLinks status = regular_sector(
                brep,
                face,
                wire,
                regular,
                links
            );

            if (status != VertexLinks::Matched)
                return status;

            append_sector(brep, regular, links);
        }
    }

    for (const std::pair<const int, VertexLink>& vertex : links)
        if (!link_cycle(vertex.second))
            return VertexLinks::NonManifold;

    return VertexLinks::Matched;
}

}
