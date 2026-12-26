#pragma once

#include "brep_hollow_affine.h"
#include "nurbs_normal_sweep.h"

namespace laika_cpp::brep_hollow::source_working {

// ═══════════════════════════════════════════════════════════════════════════
// Exact arithmetic
// ═══════════════════════════════════════════════════════════════════════════

/// An extension whose controls or knots are not exact.
struct UnsupportedExtension : std::runtime_error {

    /// Hold the reason.
    explicit UnsupportedExtension(const std::string& message) : std::runtime_error(message) {}
};

/// Refuse an extension where a condition fails.
inline void representable(bool condition, std::string_view message) {
    if (!condition)
        throw UnsupportedExtension(std::string(message));
}

/// A product, required exact.
inline double product(double a, double b) {

    const double value = a * b;
    const bool is_exact = std::isfinite(value) &&
        nurbs_coincidence::exact_products_equal(
            a,
            b,
            value,
            1
        );
    representable(is_exact, "Hollow polynomial source extension has an unrepresentable product");

    return value;
}

/// A sum, required exact.
inline double sum(double a, double b) {

    const double value = a + b;
    double recovered = 0;
    const bool is_exact = std::isfinite(value) &&
        nurbs_coincidence::exact_difference(value, a, recovered) && recovered == b;
    representable(is_exact, "Hollow polynomial source extension has an unrepresentable sum");

    return value;
}

// ═══════════════════════════════════════════════════════════════════════════
// Graph
// ═══════════════════════════════════════════════════════════════════════════

/// A bilinear patch as its exact differences, a graph over two coordinate axes.
struct Graph {
    std::array<double, 3> first{}; // Side along the first parameter.
    std::array<double, 3> second{}; // Side along the second parameter.
    std::array<double, 3> mixed{}; // Twist.
    std::array<int, 2> axes = {-1, -1}; // Coordinate that follows each parameter alone.

    /// Read the patch, false where a difference is not exact or no axes are found.
    bool read(const NurbsSurface& surface) {

        if (!affine_working::is_bilinear(surface))
            return false;

        const Point origin = surface.get_cv(0, 0);
        const Point right = surface.get_cv(1, 0);
        const Point up = surface.get_cv(0, 1);
        const Point last = surface.get_cv(1, 1);

        for (int d = 0; d < 3; ++d) {
            double opposite = 0;

            if (!nurbs_coincidence::exact_difference(right[d], origin[d], first[d]) ||
                !nurbs_coincidence::exact_difference(up[d], origin[d], second[d]) ||
                !nurbs_coincidence::exact_difference(last[d], right[d], opposite) ||
                !nurbs_coincidence::exact_difference(opposite, second[d], mixed[d]))
                return false;

            if (mixed[d] == 0 && second[d] == 0 && first[d] != 0)
                axes[0] = d;

            if (mixed[d] == 0 && first[d] == 0 && second[d] != 0)
                axes[1] = d;
        }

        return axes[0] >= 0 && axes[1] >= 0;
    }

    /// Whether the patch has no twist.
    bool is_flat() const {
        return mixed[0] == 0 && mixed[1] == 0 && mixed[2] == 0;
    }

    /// The exact point at two fractions from an origin.
    Point at(const Point& origin, double u, double v) const {

        Point point;

        for (int d = 0; d < 3; ++d) {
            const double along = sum(origin[d], product(u, first[d]));
            const double across = sum(along, product(v, second[d]));
            point[d] = sum(across, product(u * v, mixed[d]));
        }

        return point;
    }
};

/// The patch extended by its own size on every side, with the parameter rectangle it then covers.
inline NurbsSurface extend(
    const NurbsSurface& source,
    const Graph& graph,
    std::array<double, 4>& rectangle
) {

    for (int d = 0; d < 2; ++d) {
        const std::pair<double, double> domain = source.domain(d);
        double width = 0;
        const bool is_exact =
            nurbs_coincidence::exact_difference(domain.second, domain.first, width) && width > 0;
        representable(is_exact, "Hollow polynomial source chart width is not exact");
        rectangle[2 * d] = sum(domain.first, -width);
        rectangle[2 * d + 1] = sum(domain.second, width);
    }

    const Point origin = source.get_cv(0, 0);
    std::vector<Point> controls;

    for (double u : {-1.0, 2.0})
        for (double v : {-1.0, 2.0})
            controls.push_back(graph.at(origin, u, v));

    const std::pair<double, double> u(rectangle[0], rectangle[1]);
    const std::pair<double, double> v(rectangle[2], rectangle[3]);
    NurbsSurface result = NurbsSurface::create(
        false,
        false,
        1,
        1,
        2,
        2,
        controls
    );
    const bool is_set = result.set_domain(0, u.first, u.second) &&
        result.set_domain(1, v.first, v.second);
    representable(is_set, "Hollow polynomial source chart extension failed");
    representable(
        result.domain(0) == u && result.domain(1) == v,
        "Hollow polynomial source chart endpoint remapping was inexact"
    );

    return result;
}

// ═══════════════════════════════════════════════════════════════════════════
// Working face
// ═══════════════════════════════════════════════════════════════════════════

/// Bound the controls of a solid along an axis, false where a control is unusable.
inline bool axis_extent(const BRep& source, int axis, nurbs_interval::Interval& bounds) {

    bool first = true;

    for (const NurbsSurface& surface : nurbs(source.m_surfaces))
        for (int i = 0; i < surface.cv_count(0); ++i)
            for (int j = 0; j < surface.cv_count(1); ++j) {
                const double weight = surface.weight(i, j);

                if (surface.dimension() < 2 || surface.dimension() > 3 || !std::isfinite(weight) ||
                    weight <= 0)
                    return false;

                const nurbs_interval::Interval value = affine_working::coordinate(
                    surface,
                    i,
                    j,
                    axis
                );

                if (!nurbs_interval::finite(value))
                    return false;

                if (first)
                    bounds = value;
                else
                    bounds = affine_working::hull(bounds, value);

                first = false;
            }

    return !first;
}

/// Whether an extended patch reaches past a solid grown by twice a distance.
inline bool covers_extent(
    const BRep& original,
    const NurbsSurface& extended,
    const std::array<int, 2>& axes,
    double distance
) {

    const nurbs_interval::Interval growth(-2 * std::abs(distance), 2 * std::abs(distance));

    for (int axis : axes) {
        nurbs_interval::Interval required;

        if (!axis_extent(original, axis, required))
            return false;

        required = required + growth;
        const double a = extended.get_cv(0, 0)[axis];
        const double b = extended.get_cv(1, 1)[axis];

        if (!nurbs_interval::finite(required) ||
            !(std::min(a, b) < required.lo && std::max(a, b) > required.hi))
            return false;
    }

    return true;
}

/// Trim predicate of an untrimmed patch.
inline bool is_inside(double, double) {
    return true;
}

/// Whether a patch provably does not fold when offset.
inline bool is_regular(
    const NurbsSurface& surface,
    const std::array<double, 4>& rectangle,
    double distance
) {

    const normal_sweep::Result sweep = normal_sweep::check(
        surface,
        rectangle,
        distance,
        4096,
        is_inside
    );

    return sweep.state == normal_sweep::State::Regular;
}

/// Put an extended patch under a rectangular face and move its edges to the new border.
inline BRep extended_face(
    const BRep& working,
    const std::vector<BRepRef>& edges,
    const NurbsSurface& extended,
    const std::array<double, 4>& rectangle,
    double tolerance
) {

    const int surface_index = working.m_faces[0].surface_index;
    const NurbsSurface& old = working.m_surfaces[surface_index].nurbs();
    BRep result = working;
    result.m_surfaces[surface_index] = extended;
    std::map<int, Point> vertices;
    affine_working::BorderCurves curves;

    for (const BRepRef& use : edges) {
        const bool is_own = curves.claim(result.m_edges[use.index]);
        affine_working::require(is_own, "Hollow polynomial source rectangle aliases curve storage");
        affine_working::enlarge_border(
            result,
            use.index,
            old,
            rectangle,
            tolerance,
            vertices
        );
    }

    affine_working::move_vertices(result, vertices);
    affine_working::require(result.is_valid(), "Hollow polynomial source working face is invalid");

    return result;
}

/// Extend a twisted rectangular face past its solid, false where inexact or folding.
inline bool prepare(
    const BRep& original,
    brep_offset::OffsetFace& working,
    double signed_distance,
    double tolerance
) {

    affine_working::require(
        working.brep.is_valid() && working.brep.face_count() == 1,
        "Hollow polynomial source working face is invalid or ambiguous"
    );
    const BRepFace& face = working.brep.m_faces[0];
    const NurbsSurface& old = working.brep.m_surfaces[face.surface_index].nurbs();
    Graph graph;

    if (!graph.read(old) || graph.is_flat() || face.wires.size() != 1)
        return false;

    const std::vector<BRepRef> edges = working.brep.wire_edges(face.wires[0]);

    if (edges.size() != 4 || !affine_working::rectangular_wire(working.brep, old, edges))
        return false;

    std::array<double, 4> rectangle{};
    NurbsSurface extended;

    try {
        extended = extend(old, graph, rectangle);
    } catch (const UnsupportedExtension&) {
        return false;
    }

    if (!covers_extent(
        original,
        extended,
        graph.axes,
        signed_distance
    ))
        return false;

    if (!is_regular(extended, rectangle, signed_distance))
        return false;

    working.brep = extended_face(
        working.brep,
        edges,
        extended,
        rectangle,
        tolerance
    );

    return true;
}

}
