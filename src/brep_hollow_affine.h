#pragma once

#include "brep_offset_join.h"
#include "nurbs_coincidence.h"
#include "nurbs_interval.h"
#include "curve_surface_intersection.h"
#include <array>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <numeric>
#include <cmath>
#include <algorithm>

namespace laika_cpp::brep_hollow::affine_working {

/// Throw a message where a condition fails.
inline void require(bool condition, std::string_view message) {
    if (!condition)
        throw std::runtime_error(std::string(message));
}

/// Parameter direction a segment runs along, -1 where it is oblique.
inline int varying_direction(const Point& a, const Point& b) {

    if (a[0] == b[0])
        return 1;

    if (a[1] == b[1])
        return 0;

    return -1;
}

// ═══════════════════════════════════════════════════════════════════════════
// Frame
// ═══════════════════════════════════════════════════════════════════════════

/// Bounds on the dot product of two vectors.
inline nurbs_interval::Interval dot(
    const std::array<nurbs_interval::Interval, 3>& a,
    const std::array<nurbs_interval::Interval, 3>& b
) {

    nurbs_interval::Interval result(0);

    for (int d = 0; d < 3; ++d)
        result = result + a[d] * b[d];

    return result;
}

/// Corner and exact sides of a parallelogram.
struct Frame {
    Point origin; // Corner.
    std::array<nurbs_interval::Interval, 3> first; // Side along the first parameter.
    std::array<nurbs_interval::Interval, 3> second; // Side along the second parameter.
};

/// Whether a surface is one polynomial bilinear patch in space.
inline bool is_bilinear(const NurbsSurface& surface) {
    return surface.dimension() == 3 && !surface.is_rational() && surface.degree(0) == 1 &&
        surface.degree(1) == 1 && surface.cv_count(0) == 2 && surface.cv_count(1) == 2;
}

/// Read the frame of a surface that is exactly a parallelogram.
inline bool exact_frame(const NurbsSurface& surface, Frame& frame) {

    if (!is_bilinear(surface))
        return false;

    frame.origin = surface.get_cv(0, 0);
    const Point right = surface.get_cv(1, 0);
    const Point up = surface.get_cv(0, 1);
    const Point last = surface.get_cv(1, 1);

    for (int d = 0; d < 3; ++d) {
        double a = 0;
        double b = 0;
        double c = 0;

        if (!nurbs_coincidence::exact_difference(right[d], frame.origin[d], a) ||
            !nurbs_coincidence::exact_difference(up[d], frame.origin[d], b) ||
            !nurbs_coincidence::exact_difference(last[d], right[d], c) || b != c)
            return false;

        frame.first[d] = nurbs_interval::Interval(a);
        frame.second[d] = nurbs_interval::Interval(b);
    }

    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
// Extent
// ═══════════════════════════════════════════════════════════════════════════

/// Bounds on one coordinate of a control point, zero beyond the dimension of the surface.
inline nurbs_interval::Interval coordinate(
    const NurbsSurface& surface,
    int i,
    int j,
    int axis
) {

    if (axis >= surface.dimension())
        return nurbs_interval::Interval(0);

    return nurbs_interval::Interval(surface.cv(i, j)[axis]) /
        nurbs_interval::Interval(surface.weight(i, j));
}

/// The smallest interval around two.
inline nurbs_interval::Interval hull(
    const nurbs_interval::Interval& a,
    const nurbs_interval::Interval& b
) {
    return nurbs_interval::Interval(std::min(a.lo, b.lo), std::max(a.hi, b.hi));
}

/// Bounds on the controls of all surfaces of a solid.
inline std::array<nurbs_interval::Interval, 3> source_extent(const BRep& source) {

    std::array<nurbs_interval::Interval, 3> world;
    bool first = true;

    for (const NurbsSurface& support : nurbs(source.m_surfaces)) {
        require(
            support.dimension() >= 2 && support.dimension() <= 3,
            "Hollow working extent requires two or three dimensional source supports"
        );

        for (int i = 0; i < support.cv_count(0); ++i)
            for (int j = 0; j < support.cv_count(1); ++j) {
                const double weight = support.weight(i, j);
                require(
                    std::isfinite(weight) && weight > 0,
                    "Hollow working extent requires finite positive source weights"
                );

                for (int d = 0; d < 3; ++d) {
                    const nurbs_interval::Interval point = coordinate(
                        support,
                        i,
                        j,
                        d
                    );
                    require(
                        nurbs_interval::finite(point),
                        "Hollow working extent has nonfinite source controls"
                    );

                    if (first)
                        world[d] = point;
                    else
                        world[d] = hull(world[d], point);
                }

                first = false;
            }
    }

    require(!first, "Hollow working extent has no source controls");

    return world;
}

/// Parameter rectangle of a plane that covers a solid grown by a distance.
inline std::array<double, 4> extent(
    const BRep& source,
    const NurbsSurface& surface,
    const Frame& frame,
    double distance
) {

    const nurbs_interval::Interval growth(-std::abs(distance), std::abs(distance));
    std::array<nurbs_interval::Interval, 3> world = source_extent(source);

    for (int d = 0; d < 3; ++d)
        world[d] = world[d] + growth - nurbs_interval::Interval(frame.origin[d]);

    const nurbs_interval::Interval aa = dot(frame.first, frame.first);
    const nurbs_interval::Interval ab = dot(frame.first, frame.second);
    const nurbs_interval::Interval bb = dot(frame.second, frame.second);
    const nurbs_interval::Interval determinant = aa * bb - ab * ab;
    require(
        nurbs_interval::finite(determinant) && determinant.lo > 0,
        "Hollow working plane has unresolved rank"
    );
    const nurbs_interval::Interval x = dot(frame.first, world);
    const nurbs_interval::Interval y = dot(frame.second, world);
    const std::array<nurbs_interval::Interval, 2> projected = {
        (bb * x - ab * y) / determinant,
        (aa * y - ab * x) / determinant
    };
    std::array<double, 4> result{};

    for (int d = 0; d < 2; ++d) {
        const std::pair<double, double> domain = surface.domain(d);
        const nurbs_interval::Interval start(domain.first);
        const nurbs_interval::Interval end(domain.second);
        const nurbs_interval::Interval parameter = start + projected[d] * (end - start);
        require(nurbs_interval::finite(parameter), "Hollow working plane extent is nonfinite");
        result[2 * d] = std::min(domain.first, parameter.lo);
        result[2 * d + 1] = std::max(domain.second, parameter.hi);
    }

    return result;
}

// ═══════════════════════════════════════════════════════════════════════════
// Enlarged surface
// ═══════════════════════════════════════════════════════════════════════════

/// Bounds on the fraction of a range at a parameter.
inline nurbs_interval::Interval fraction(double parameter, const std::pair<double, double>& range) {

    const nurbs_interval::Interval start(range.first);
    const nurbs_interval::Interval end(range.second);

    return (nurbs_interval::Interval(parameter) - start) / (end - start);
}

/// The point of a frame at two fractions, required exact to a small part of the tolerance.
inline Point frame_point(
    const Frame& frame,
    const nurbs_interval::Interval& u,
    const nurbs_interval::Interval& v,
    double tolerance
) {

    Point point;
    nurbs_interval::Interval squared(0);

    for (int d = 0; d < 3; ++d) {
        const nurbs_interval::Interval exact = nurbs_interval::Interval(frame.origin[d]) +
            u * frame.first[d] + v * frame.second[d];
        require(nurbs_interval::finite(exact), "Hollow working plane has nonfinite corners");
        point[d] = std::midpoint(exact.lo, exact.hi);
        const nurbs_interval::Interval error(
            nurbs_interval::magnitude(exact - nurbs_interval::Interval(point[d]))
        );
        squared = squared + error * error;
    }

    const nurbs_interval::Interval allowed(tolerance * 0.0625);
    const nurbs_interval::Interval limit = allowed * allowed;
    require(
        nurbs_interval::finite(squared) && squared.hi <= limit.lo,
        "Hollow working plane extension exceeds its roundoff allowance"
    );

    return point;
}

/// The plane of a frame over a parameter rectangle whose bounds become its knots unrounded.
inline NurbsSurface enlarged_surface(
    const NurbsSurface& surface,
    const Frame& frame,
    const std::array<double, 4>& rectangle,
    double tolerance
) {

    std::vector<Point> controls;

    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) {
            const nurbs_interval::Interval u = fraction(rectangle[i], surface.domain(0));
            const nurbs_interval::Interval v = fraction(rectangle[2 + j], surface.domain(1));
            controls.push_back(frame_point(
                frame,
                u,
                v,
                tolerance
            ));
        }

    NurbsSurface result = NurbsSurface::create(
        false,
        false,
        1,
        1,
        2,
        2,
        controls
    );
    result.m_nurbsknot[0] = {rectangle[0], rectangle[1]};
    result.m_nurbsknot[1] = {rectangle[2], rectangle[3]};
    require(result.is_valid(), "Hollow working plane domain construction failed");
    const bool is_kept = result.domain(0) == std::make_pair(rectangle[0], rectangle[1]) &&
        result.domain(1) == std::make_pair(rectangle[2], rectangle[3]);
    require(is_kept, "Hollow working plane changed the requested raw chart");

    return result;
}

// ═══════════════════════════════════════════════════════════════════════════
// Border
// ═══════════════════════════════════════════════════════════════════════════

/// Whether a parameter curve is a segment with equal weights and exact controls.
inline bool straight_pcurve(const NurbsCurve& curve) {

    if (curve.degree() != 1 || curve.cv_count() != 2 || curve.dimension() < 2 ||
        curve.dimension() > 3 || !std::isfinite(curve.weight(0)) || curve.weight(0) <= 0 ||
        curve.weight(0) != curve.weight(1))
        return false;

    for (int i = 0; i < 2; ++i)
        for (int d = 0; d < curve.dimension(); ++d)
            if (!nurbs_coincidence::exact_products_equal(
                curve.get_cv(i)[d],
                curve.weight(i),
                curve.cv(i)[d],
                1
            ))
                return false;

    return true;
}

/// The corner of the enlarged rectangle for a corner of the original one.
inline Point enlarged_corner(
    const Point& corner,
    const NurbsSurface& old,
    const std::array<double, 4>& rectangle
) {

    Point result = corner;

    for (int d = 0; d < 2; ++d) {
        const std::pair<double, double> domain = old.domain(d);
        require(
            corner[d] == domain.first || corner[d] == domain.second,
            "Hollow affine working border is not an original rectangle side"
        );

        if (corner[d] == domain.second)
            result[d] = rectangle[2 * d + 1];
        else
            result[d] = rectangle[2 * d];
    }

    return result;
}

/// Record where a vertex moves, required the same for both edges that end there.
inline void move_vertex(
    std::map<int, Point>& vertices,
    int vertex,
    const Point& point,
    double tolerance
) {

    const auto found = vertices.find(vertex);

    if (found == vertices.end())
        vertices.emplace(vertex, point);
    else
        require(
            found->second.distance(point) <= tolerance,
            "Hollow affine working border lost shared corners"
        );
}

/// The iso curve of a surface between two parameter points over a range.
inline NurbsCurve side_curve(
    const NurbsSurface& surface,
    const Point& first,
    const Point& last,
    const std::pair<double, double>& range
) {

    const int direction = varying_direction(first, last);
    require(
        direction >= 0 && first[direction] != last[direction],
        "Hollow affine working border is not a side"
    );
    NurbsCurve result = surface.iso_curve(direction, first[1 - direction]);

    if (first[direction] > last[direction])
        require(result.reverse(), "Hollow affine working border reversal failed");

    require(
        result.set_domain(range.first, range.second),
        "Hollow affine working border domain failed"
    );

    return result;
}

/// Move one edge of a rectangular face to the border of its enlarged surface.
inline void enlarge_border(
    BRep& working,
    int edge_index,
    const NurbsSurface& old,
    const std::array<double, 4>& rectangle,
    double tolerance,
    std::map<int, Point>& vertices
) {

    const BRepEdge& edge = working.m_edges[edge_index];
    const int surface_index = working.m_faces[0].surface_index;
    const bool is_plain = !edge.degenerated && edge.pcurves.size() == 1 &&
        edge.pcurves[0].curve_2d_index_2 < 0 && edge.pcurves[0].surface_index == surface_index;
    require(is_plain, "Hollow affine working border does not support seams or poles");
    NurbsEdit<Curve2d> edited = edit(working.m_curves_2d[edge.pcurves[0].curve_2d_index]);
    NurbsCurve& pc = *edited;
    require(straight_pcurve(pc), "Hollow affine working border requires an exactly affine pcurve");
    require(
        edge.curve_3d_index >= 0 &&
            pc.domain() == working.m_curves_3d[edge.curve_3d_index].nurbs().domain(),
        "Hollow affine working border requires identical raw domains"
    );
    const Point first = enlarged_corner(pc.get_cv(0), old, rectangle);
    const Point last = enlarged_corner(pc.get_cv(1), old, rectangle);
    const NurbsSurface& surface = working.m_surfaces[surface_index].nurbs();
    NurbsCurve world = side_curve(
        surface,
        first,
        last,
        pc.domain()
    );
    require(pc.set_cv(0, first), "Hollow affine working pcurve construction failed");
    move_vertex(
        vertices,
        edge.start_vertex,
        world.point_at_start(),
        tolerance * 0.125
    );
    require(pc.set_cv(1, last), "Hollow affine working pcurve construction failed");
    move_vertex(
        vertices,
        edge.end_vertex,
        world.point_at_end(),
        tolerance * 0.125
    );
    const curve_surface_intersection::ParameterMatch match =
        curve_surface_intersection::same_parameter(
            world,
            pc,
            surface,
            tolerance * 0.25
        );
    require(
        match == curve_surface_intersection::ParameterMatch::Matched,
        "Hollow affine working border lacks a full parameter certificate"
    );
    working.m_curves_3d[edge.curve_3d_index] = std::move(world);
}

// ═══════════════════════════════════════════════════════════════════════════
// Rectangle
// ═══════════════════════════════════════════════════════════════════════════

/// Whether a point lies at a corner of the parameter domain of a surface.
inline bool is_corner(const NurbsSurface& surface, const Point& point) {

    for (int d = 0; d < 2; ++d) {
        const std::pair<double, double> domain = surface.domain(d);

        if (point[d] != domain.first && point[d] != domain.second)
            return false;
    }

    return true;
}

/// Find the direction and end of the domain side an edge covers, false where it covers none.
inline bool rectangle_side(
    const BRep& working,
    const NurbsSurface& surface,
    int edge_index,
    std::pair<int, int>& side
) {

    const BRepEdge& edge = working.m_edges[edge_index];

    if (edge.pcurves.size() != 1 || edge.pcurves[0].curve_2d_index_2 >= 0)
        return false;

    const NurbsCurve& pc = working.m_curves_2d[edge.pcurves[0].curve_2d_index].nurbs();

    if (!straight_pcurve(pc))
        return false;

    const Point a = pc.get_cv(0);
    const Point b = pc.get_cv(1);
    const int direction = varying_direction(a, b);

    if (direction < 0 || a[direction] == b[direction] || !is_corner(surface, a) ||
        !is_corner(surface, b))
        return false;

    side = {direction, a[1 - direction] == surface.domain(1 - direction).second};

    return true;
}

/// Whether edges run once around the parameter domain of a surface.
inline bool rectangular_wire(
    const BRep& working,
    const NurbsSurface& surface,
    const std::vector<BRepRef>& edges
) {

    std::set<std::pair<int, int>> sides;
    std::set<std::array<double, 2>> corners;
    std::array<double, 2> first{};
    std::array<double, 2> previous{};

    for (size_t i = 0; i < edges.size(); ++i) {
        const BRepRef& use = edges[i];
        std::pair<int, int> side;

        if (!rectangle_side(
            working,
            surface,
            use.index,
            side
        ) ||
            !sides.insert(side).second)
            return false;

        if (use.orientation != BRepOrientation::Forward &&
            use.orientation != BRepOrientation::Reversed)
            return false;

        const int index = working.m_edges[use.index].pcurves[0].curve_2d_index;
        const NurbsCurve& pc = working.m_curves_2d[index].nurbs();
        Point start = pc.get_cv(0);
        Point end = pc.get_cv(1);

        if (use.orientation == BRepOrientation::Reversed)
            std::swap(start, end);

        const std::array<double, 2> uv = {start[0], start[1]};

        if (!corners.insert(uv).second || (i > 0 && previous != uv))
            return false;

        if (i == 0)
            first = uv;

        previous = {end[0], end[1]};
    }

    return sides.size() == 4 && corners.size() == 4 && previous == first;
}

/// The curves the edges of a face have claimed.
struct BorderCurves {
    std::set<int> worlds{}; // Curves in space.
    std::set<int> pcurves{}; // Parameter curves.

    /// Claim the curves of an edge, false where another edge has them or it is a seam.
    bool claim(const BRepEdge& edge) {
        return edge.pcurves.size() == 1 && worlds.insert(edge.curve_3d_index).second &&
            pcurves.insert(edge.pcurves[0].curve_2d_index).second;
    }
};

/// Set the new positions of vertices.
inline void move_vertices(BRep& brep, const std::map<int, Point>& positions) {
    for (const std::pair<const int, Point>& position : positions)
        brep.m_vertices[position.first].point = position.second;
}

/// Grow a flat rectangular face until it covers a solid grown by a distance, others unchanged.
inline void enlarge(
    const BRep& source,
    brep_offset::OffsetFace& displaced,
    double distance,
    double tolerance
) {

    BRep working = displaced.brep;
    require(working.face_count() == 1, "Hollow affine working face is ambiguous");
    const int surface_index = working.m_faces[0].surface_index;
    const NurbsSurface old = working.m_surfaces[surface_index].nurbs();
    Frame frame;

    if (!exact_frame(old, frame) || working.m_faces[0].wires.size() != 1)
        return;

    const std::vector<BRepRef> edges = working.wire_edges(working.m_faces[0].wires[0]);

    if (edges.size() != 4 || !rectangular_wire(working, old, edges))
        return;

    const std::array<double, 4> rectangle = extent(
        source,
        old,
        frame,
        distance
    );
    working.m_surfaces[surface_index] = enlarged_surface(
        old,
        frame,
        rectangle,
        tolerance
    );
    std::map<int, Point> vertices;
    std::set<int> visited;
    BorderCurves curves;

    for (const BRepRef& edge : edges) {
        require(
            visited.insert(edge.index).second,
            "Hollow affine working rectangle repeats an edge"
        );
        const bool is_own = curves.claim(working.m_edges[edge.index]);
        require(is_own, "Hollow affine working rectangle aliases boundary curve storage");
        enlarge_border(
            working,
            edge.index,
            old,
            rectangle,
            tolerance,
            vertices
        );
    }

    require(vertices.size() == 4, "Hollow affine working rectangle has invalid corner incidence");

    move_vertices(working, vertices);
    require(working.is_valid(), "Hollow affine working rectangle is invalid");
    displaced.brep = std::move(working);
}

}
