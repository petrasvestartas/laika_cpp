#pragma once

#include "brep_face_boundary.h"
#include "nurbs_interval.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace laika_cpp::brep_section::detail {

/// Return the representative of a vertex in a forest of parents.
inline int root_of(const std::vector<int>& parent, int vertex) {

    while (parent[vertex] != vertex)
        vertex = parent[vertex];

    return vertex;
}

/// Join the vertices of every edge use that bounds a face.
inline void join_boundary(
    const BRep& owner,
    const brep_face_boundary::Result& boundary,
    std::vector<int>& parent
) {
    for (const brep_face_boundary::Wire& wire : boundary.wires) {
        if (!brep_face_boundary::detail::active(wire.reference.orientation))
            continue;

        for (const brep_face_boundary::Use& use : wire.uses) {
            if (!brep_face_boundary::detail::active(use.edge.orientation))
                continue;

            const BRepEdge& edge = owner.m_edges[use.edge.index];
            const int a = root_of(parent, edge.start_vertex);
            const int b = root_of(parent, edge.end_vertex);

            if (a != b)
                parent[b] = a;
        }
    }
}

/// Return a representative vertex for each vertex, one per part the faces connect.
inline std::vector<int> active_components(const BRep& owner, const std::vector<int>& faces) {

    std::vector<int> parent(owner.vertex_count());
    std::iota(parent.begin(), parent.end(), 0);

    for (int face : faces) {
        const brep_face_boundary::Result boundary = brep_face_boundary::extract(owner, face);

        if (!boundary.complete)
            throw std::runtime_error(boundary.failure);

        join_boundary(owner, boundary, parent);
    }

    for (int& vertex : parent)
        vertex = root_of(parent, vertex);

    return parent;
}

/// Extend a box by control point i of a curve seen from a point; false where it is not usable.
inline bool extend_control_box(
    const NurbsCurve& curve,
    int i,
    const Point& point,
    std::array<nurbs_interval::Interval, 3>& box
) {

    const double weight = curve.weight(i);

    if (!std::isfinite(weight) || !(weight > 0))
        return false;

    const nurbs_interval::Interval divisor(weight);

    for (int d = 0; d < 3; ++d) {
        const double control = curve.cv(i)[d];

        if (!std::isfinite(control))
            return false;

        const nurbs_interval::Interval offset = divisor * nurbs_interval::Interval(point[d]);
        const nurbs_interval::Interval x = (nurbs_interval::Interval(control) - offset) / divisor;

        if (!nurbs_interval::finite(x))
            return false;

        if (i == 0)
            box[d] = x;
        else
            box[d] = nurbs_interval::Interval(std::min(box[d].lo, x.lo), std::max(box[d].hi, x.hi));
    }

    return true;
}

/// Return the smallest magnitude in an interval.
inline double least_magnitude(const nurbs_interval::Interval& x) {

    if (x.lo > 0)
        return x.lo;

    if (x.hi < 0)
        return -x.hi;

    return 0.0;
}

/// Return whether the control hull of a curve proves it farther than a tolerance from a point.
inline bool curve_excludes_point(const NurbsCurve& curve, const Point& point, double tolerance) {

    if (!curve.is_valid() || curve.dimension() != 3 || !std::isfinite(tolerance) ||
        !(tolerance > 0))
        return false;

    for (int d = 0; d < 3; ++d)
        if (!std::isfinite(point[d]))
            return false;

    std::array<nurbs_interval::Interval, 3> box;

    for (int i = 0; i < curve.cv_count(); ++i)
        if (!extend_control_box(
            curve,
            i,
            point,
            box
        ))
            return false;

    nurbs_interval::Interval squared;

    for (const nurbs_interval::Interval& x : box) {
        const nurbs_interval::Interval nearest(least_magnitude(x));
        squared = squared + nearest * nearest;
    }

    const nurbs_interval::Interval allowed = nurbs_interval::Interval(tolerance) *
        nurbs_interval::Interval(tolerance);

    return nurbs_interval::finite(squared) && nurbs_interval::finite(allowed) &&
        squared.lo > allowed.hi;
}

/// Return whether a curve is proven to pass a point at a parameter within a tolerance.
inline bool owns_point(
    const NurbsCurve& target,
    double parameter,
    const Point& point,
    double tolerance
) {

    if (!std::isfinite(parameter) || !(parameter >= target.domain_start()) ||
        !(parameter <= target.domain_end()))
        return false;

    return nurbs_interval::curve_within_ball(
        target,
        {parameter, parameter},
        {point[0], point[1], point[2]},
        tolerance
    );
}

}
