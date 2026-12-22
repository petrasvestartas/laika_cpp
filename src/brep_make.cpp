#include "brep_make.h"
#include "brep_check.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <stdexcept>
#include <utility>

namespace laika_cpp::brep_make {
namespace {

constexpr BRepOrientation F = BRepOrientation::Forward;
constexpr BRepOrientation R = BRepOrientation::Reversed;

/// Surface parameters along the straight line between two points as a curve parameter runs.
struct StraightGuess {
    Point from; // Parameters at the start of the domain.
    Point to; // Parameters at the end of the domain.
    std::pair<double, double> domain; // Domain of the curve.

    /// Return the parameters at t.
    Point operator()(double t) const {

        const double f = (t - domain.first) / (domain.second - domain.first);

        return Point(from[0] + (to[0] - from[0]) * f, from[1] + (to[1] - from[1]) * f, 0.0);
    }
};

/// A loop's pcurves and the polygon through points on them.
struct Outline {
    std::vector<Curve2d> pcurves; // Pcurve of each use.
    std::vector<Point> polygon; // Points along the uses in the order they are walked.
};

/// Return the pcurve of a use, its edge's parameter running from a to c on the surface.
Curve2d use_pcurve(
    const BRep& b,
    const Surface& s,
    const Use& use,
    const Point& a,
    const Point& c,
    double tolerance
) {

    const bool plane = s.kind() == Surface::Kind::Plane;

    if (use.given)
        return *use.given;

    if (b.m_edges[use.edge].curve_3d_index < 0 || (use.straight && !plane)) {
        if (s.kind() == Surface::Kind::Nurbs)
            return Curve2d(NurbsCurve::create(false, 1, {a, c}));

        return Curve2d::line(
            a[0],
            a[1],
            c[0],
            c[1]
        );
    }

    const Curve world = b.edge_curve(use.edge);

    if (plane)
        return plane_pcurve(s, world);

    double deviation = 0.0;
    const Curve2d pcurve = true_pcurve(
        s,
        world,
        StraightGuess{a, c, world.domain()},
        deviation
    );

    if (deviation > tolerance)
        throw std::runtime_error(
            "An edge lies " + std::to_string(deviation) + " off the surface of its face"
        );

    return pcurve;
}

/// Append 16 points of a pcurve in the direction it is walked.
void append_points(const Curve2d& pcurve, bool forward, std::vector<Point>& polygon) {

    const std::pair<double, double> domain = pcurve.domain();
    const double span = domain.second - domain.first;

    for (int k = 0; k < 16; ++k) {
        double t = domain.second - span * k / 16;

        if (forward)
            t = domain.first + span * k / 16;

        polygon.push_back(pcurve.point_at(t));
    }
}

/// Extend a parameter box by the extent of a pcurve.
void extend_box(const Curve2d& pcurve, std::array<double, 4>& box) {

    const AABB extent = pcurve.aabb();
    box[0] = std::min(box[0], extent.cx - extent.hx);
    box[1] = std::max(box[1], extent.cx + extent.hx);
    box[2] = std::min(box[2], extent.cy - extent.hy);
    box[3] = std::max(box[3], extent.cy + extent.hy);
}

/// Return the pcurves and polygon of a loop, extending the box by them.
Outline outline_of(
    const BRep& b,
    const Surface& s,
    const std::vector<Use>& loop,
    double tolerance,
    std::array<double, 4>& box
) {

    Outline outline;

    for (const Use& use : loop) {
        const bool forward = use.orientation == F;
        Point a = use.from;
        Point c = use.to;

        if (!forward)
            std::swap(a, c);

        const Curve2d pcurve = use_pcurve(
            b,
            s,
            use,
            a,
            c,
            tolerance
        );
        append_points(pcurve, forward, outline.polygon);
        extend_box(pcurve, box);
        outline.pcurves.push_back(pcurve);
    }

    return outline;
}

/// Return the signed area of a polygon.
double signed_area(const std::vector<Point>& polygon) {

    double area = 0.0;

    for (size_t i = 0; i < polygon.size(); ++i) {
        const Point& p = polygon[i];
        const Point& q = polygon[(i + 1) % polygon.size()];
        area += 0.5 * (p[0] * q[1] - q[0] * p[1]);
    }

    return area;
}

/// Add the wire of a loop and note its pcurves by edge, the forward use first.
BRepRef add_loop(
    BRep& b,
    const std::vector<Use>& loop,
    const std::vector<Curve2d>& pcurves,
    bool reversed,
    std::map<int, std::array<int, 2>>& slots
) {

    std::vector<BRepRef> refs;

    for (size_t k = 0; k < loop.size(); ++k) {
        BRepOrientation orientation = loop[k].orientation;

        if (reversed)
            orientation = brep_reverse(orientation);

        const int index = b.add_curve_2d(pcurves[k]);
        std::array<int, 2>& slot = slots.try_emplace(loop[k].edge, std::array<int, 2>{-1, -1})
            .first->second;
        slot[int(orientation != F)] = index;
        refs.push_back({loop[k].edge, orientation});
    }

    if (reversed)
        std::reverse(refs.begin(), refs.end());

    return {b.add_wire(refs), F};
}

/// Return the index of the first value of the largest magnitude.
size_t largest(const std::vector<double>& values) {

    size_t index = 0;

    for (size_t i = 1; i < values.size(); ++i)
        if (std::abs(values[index]) < std::abs(values[i]))
            index = i;

    return index;
}

/// Add the noted pcurves of every edge on a surface.
void add_pcurves(BRep& b, int surface, const std::map<int, std::array<int, 2>>& slots) {
    for (const std::pair<const int, std::array<int, 2>>& entry : slots) {
        const std::array<int, 2>& slot = entry.second;

        if (slot[0] >= 0 && slot[1] >= 0)
            b.add_pcurve(
                entry.first,
                surface,
                slot[0],
                slot[1]
            );
        else
            b.add_pcurve(entry.first, surface, std::max(slot[0], slot[1]));
    }
}

/// Return whether the domain of a surface is set to the extent of its loops.
bool bounded_by_loops(const Surface& s) {
    return s.kind() != Surface::Kind::Nurbs && s.kind() != Surface::Kind::Revolution &&
        s.kind() != Surface::Kind::Extrusion;
}

}

BRepRef face(
    BRep& b,
    int surface,
    std::vector<std::vector<Use>> loops,
    double tolerance
) {

    const Surface s = b.m_surfaces[surface];
    std::array<double, 4> box = {1e300, -1e300, 1e300, -1e300};
    std::vector<Outline> outlines;
    std::vector<double> areas;

    for (const std::vector<Use>& loop : loops) {
        outlines.push_back(outline_of(
            b,
            s,
            loop,
            tolerance,
            box
        ));
        areas.push_back(signed_area(outlines.back().polygon));
    }

    const size_t outer = largest(areas);
    const bool reversed = areas[outer] < 0.0;
    std::swap(loops[0], loops[outer]);
    std::swap(outlines[0], outlines[outer]);
    std::map<int, std::array<int, 2>> slots;
    std::vector<BRepRef> wires;

    for (size_t l = 0; l < loops.size(); ++l)
        wires.push_back(add_loop(
            b,
            loops[l],
            outlines[l].pcurves,
            reversed,
            slots
        ));

    add_pcurves(b, surface, slots);

    for (int d = 0; bounded_by_loops(s) && d < 2; ++d)
        b.m_surfaces[surface].set_domain(d, box[2 * d], box[2 * d + 1]);

    const int index = b.add_face(surface, wires);

    if (reversed)
        return {index, R};

    return {index, F};
}

void checked(const BRep& b, const std::string& what) {

    const brep_check::Report report = brep_check::check(b);

    if (!report.valid())
        throw std::runtime_error(what + " is not valid: " + report.summary());
}

void solid(BRep& b, const std::vector<BRepRef>& faces, const std::string& what) {

    b.add_solid({{b.add_shell(faces), F}});
    checked(b, what);
}

}
