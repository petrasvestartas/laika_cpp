#include "bop_ff.h"
#include "bop_ds.h"
#include "closest.h"
#include "curve_intersection.h"
#include "flat_bvh.h"
#include "intersection_analytic.h"
#include "nurbs_coincidence.h"
#include "nurbs_implicit.h"
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>
#include <optional>
#include <unordered_map>
#include <utility>

namespace laika_cpp::bop_ff {
namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Shared measures
// ═══════════════════════════════════════════════════════════════════════════

/// A distance larger than any.
constexpr double infinity = std::numeric_limits<double>::infinity();

/// A full turn.
constexpr double full_turn = 6.28318530717958647692;

/// The share of a range golden section search keeps.
const double golden = 0.5 * (std::sqrt(5.0) - 1.0);

/// A vector scaled to unit length, or as it is where it has none.
xyz unit(const xyz& v) {

    const double l = v.length();

    if (l > 0)
        return v / l;

    return v;
}

/// A vector scaled to unit length, or as it is where it has no direction.
Vector direction(const Vector& v) {

    Vector scaled = v;

    if (scaled.normalize_self())
        return scaled;

    return v;
}

/// A value moved by whole spans into the span from lo.
double wrapped_into(double value, double lo, double span) {
    return lo + std::fmod(std::fmod(value - lo, span) + span, span);
}

/// Widen one direction of a box to hold a range.
void widen(std::array<double, 4>& box, int d, const std::pair<double, double>& range) {

    box[2 * d] = std::min(box[2 * d], range.first);
    box[2 * d + 1] = std::max(box[2 * d + 1], range.second);
}

/// The diagonal of a box given as three ranges.
double box_diagonal(const std::array<double, 6>& box) {
    return std::hypot(box[1] - box[0], box[3] - box[2], box[5] - box[4]);
}

/// The first fundamental form of a surface at a point.
struct Metric {
    double e = 0.0; // Su . Su.
    double f = 0.0; // Su . Sv.
    double g = 0.0; // Sv . Sv.
    double det = 0.0; // Determinant.

    /// The form of two derivatives.
    Metric(const xyz& du, const xyz& dv)
        : e(du.dot(du)),
        f(du.dot(dv)),
        g(dv.dot(dv)),
        det(e * g - f * f) {
    }

    /// Whether the surface is regular there.
    bool regular() const {
        return det > 1e-30 * e * g;
    }

    /// The parameter step of a vector, given its products with both derivatives.
    std::array<double, 2> step(double p, double q) const {
        return {(g * p - f * q) / det, (e * q - f * p) / det};
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Sides
// ═══════════════════════════════════════════════════════════════════════════
}

namespace side_detail {

/// The most the derivatives of a NURBS surface reach over each of its spans.
struct Paces {
    std::array<std::vector<double>, 2> knots; // Knots between the spans, per direction.
    std::vector<std::array<double, 5>>
        most; // Bounds of |Su|, |Sv|, |Suu|, |Suv| and |Svv| per span.
};

/// The longest of the vectors from a point to the control points of a surface.
Vector longest_reach(const NurbsSurface& a, const laika_cpp::Point& origin) {

    Vector axis;

    for (int i = 0; i < a.cv_count(0); ++i)
        for (int j = 0; j < a.cv_count(1); ++j) {
            const Vector candidate = a.get_cv(i, j) - origin;

            if (candidate.magnitude() > axis.magnitude())
                axis = candidate;
        }

    return axis;
}

/// The longest normal of the triangles over an axis from a point and the control points.
Vector widest_normal(const NurbsSurface& a, const laika_cpp::Point& origin, const Vector& axis) {

    Vector normal;

    for (int i = 0; i < a.cv_count(0); ++i)
        for (int j = 0; j < a.cv_count(1); ++j) {
            const Vector candidate = axis.cross(a.get_cv(i, j) - origin);

            if (candidate.magnitude() > normal.magnitude())
                normal = candidate;
        }

    return normal;
}

/// How far the control points of a surface lie off one plane, infinite where that tells nothing.
double hull_flatness(const NurbsSurface& a) {

    const laika_cpp::Point origin = a.get_cv(0, 0);
    Vector normal = widest_normal(a, origin, longest_reach(a, origin));

    if (!normal.normalize_self())
        return infinity;

    double worst = 0.0;

    for (int i = 0; i < a.cv_count(0); ++i)
        for (int j = 0; j < a.cv_count(1); ++j) {
            const double d = std::abs((a.get_cv(i, j) - origin).dot(normal));

            if (!(a.weight(i, j) > 0.0) || !std::isfinite(d))
                return infinity;

            worst = std::max(worst, d);
        }

    return worst;
}

/// Cube lattice indexing the 8-per-span locate seed grid of one side.
struct LocateGrid {
    std::vector<xyz> points; // Sampled 3D points in row-major grid order.
    std::array<double, 3> lo{}; // Lower corner of the sampled grid box.
    double cell = 1.0; // Cube cell edge length.
    std::array<int, 3> n{}; // Lattice cell counts along x, y, z.
    std::vector<int> starts; // Prefix offsets into order per cell.
    std::vector<int> order; // Point indices grouped by lattice cell.
};

/// A grid of cells over a side.
struct Grid {
    std::array<int, 2> n{}; // Cells per direction.
    std::vector<std::array<double, 6>> boxes{}; // Box of each cell in space.
    std::vector<std::array<double, 2>> centres{}; // Parameters of each cell's middle.
};

/// One face of a pair, its surface over the box of its pcurves.
struct Side {
    const Surface* raw = nullptr; // Surface of the face.
    mutable const NurbsSurface* full = nullptr; // NURBS of the whole surface, once asked for.
    mutable NurbsSurface surface; // NURBS over the box, once asked for.
    mutable bool has_surface = false; // Whether surface is made.
    mutable double hull_flat = -1.0; // Flatness of the control points, once asked for.
    mutable Paces paces; // Bounds of the derivatives, once asked for.
    mutable LocateGrid grid; // Cached locate seed lattice, once asked for.
    mutable std::vector<xyz> facets; // Cached parallel-check sample grid, once asked for.
    mutable std::vector<std::array<double, 6>> hulls; // Control-hull boxes over span blocks.
    mutable bool hulls_made = false; // Whether hulls have been built.
    mutable Grid cells; // Cached ungrown seed-search cells, once asked for.
    mutable bool cells_made = false; // Whether cells have been built.
    Surface form; // Analytic surface over the box.
    bool analytic = false; // Whether the surface is analytic.
    std::array<double, 4> box{}; // Box of the face in u and v.
    std::array<bool, 2> closed{}; // Whether the face runs all the way around, per direction.
    nurbs_implicit::Implicit implicit; // Implicit form, kind 0 where it has none.
    double size = 0.0; // Diagonal in space.

    /// The NURBS of the whole surface.
    const NurbsSurface& full_nurbs() const {

        if (!full)
            full = &raw->nurbs();

        return *full;
    }

    /// The NURBS over the box.
    const NurbsSurface& nurbs() const {

        if (!has_surface) {
            surface = form.nurbs();
            has_surface = true;
        }

        return surface;
    }

    /// How far the control points lie off one plane.
    double flatness() const {

        if (!(hull_flat >= 0.0))
            hull_flat = hull_flatness(full_nurbs());

        return hull_flat;
    }

    /// Whether the surface is a plane, cylinder, cone, sphere or torus.
    bool elementary() const {
        return analytic && form.kind() <= Surface::Kind::Torus;
    }

    /// The true parameters under parameters of the NURBS.
    laika_cpp::Point true_uv(double u, double v) const {

        if (analytic)
            return bop::true_parameters(form, u, v);

        return laika_cpp::Point(u, v, 0);
    }

    /// The point at true parameters.
    laika_cpp::Point at(const laika_cpp::Point& uv) const {

        if (analytic)
            return form.point_at(uv[0], uv[1]);

        return full_nurbs().point_at(uv[0], uv[1]);
    }
};

}

namespace {
using namespace side_detail;

/// The diagonal of the box of a surface's control points.
double diagonal(const NurbsSurface& s) {

    std::array<double, 6> hull = {infinity, -infinity, infinity, -infinity, infinity, -infinity};

    for (int i = 0; i < s.cv_count(0); ++i)
        for (int j = 0; j < s.cv_count(1); ++j) {
            const laika_cpp::Point q = s.get_cv(i, j);

            for (int k = 0; k < 3; ++k) {
                hull[2 * k] = std::min(hull[2 * k], q[k]);
                hull[2 * k + 1] = std::max(hull[2 * k + 1], q[k]);
            }
        }

    return box_diagonal(hull);
}

// ═══════════════════════════════════════════════════════════════════════════
// Boxes of faces
// ═══════════════════════════════════════════════════════════════════════════

/// The range of a coordinate of a curve kept for the next face that asks for it.
struct KeptRange {
    std::array<int, 6> layout{}; // Dimension, rationality, order, counts and coordinate.
    std::vector<double> knots; // Knots of the curve.
    std::vector<double> cv; // Control points of the curve.
    std::pair<double, double> range; // The range.
};

/// A hash of the layout and the values of a curve.
std::uint64_t curve_hash(const NurbsCurve& c, const std::array<int, 6>& layout) {

    constexpr std::uint64_t prime = 1099511628211ull;
    std::uint64_t hash = 1469598103934665603ull;

    for (int v : layout)
        hash = (hash ^ static_cast<std::uint64_t>(v)) * prime;

    for (const std::vector<double>* values : {&c.m_nurbsknot, &c.m_cv})
        for (double v : *values)
            hash = (hash ^ std::bit_cast<std::uint64_t>(v)) * prime;

    return hash;
}

/// The largest value of a coordinate of a curve times sign, by samples and golden section.
double extreme(const NurbsCurve& c, int d, double sign) {

    const int n = 8 * c.span_count();
    const double t0 = c.domain_start();
    const double dt = (c.domain_end() - t0) / n;
    int at = 0;

    for (int i = 1; i <= n; ++i)
        if (sign * c.point_at(t0 + i * dt)[d] > sign * c.point_at(t0 + at * dt)[d])
            at = i;

    double lo = t0 + std::max(at - 1, 0) * dt;
    double hi = t0 + std::min(at + 1, n) * dt;

    for (int it = 0; it < 40; ++it) {
        const double m1 = hi - golden * (hi - lo);
        const double m2 = lo + golden * (hi - lo);

        if (sign * c.point_at(m1)[d] > sign * c.point_at(m2)[d])
            hi = m2;
        else
            lo = m1;
    }

    return c.point_at(0.5 * (lo + hi))[d];
}

/// The range of one coordinate of a pcurve.
std::pair<double, double> extent(const NurbsCurve& c, int d) {

    std::pair<double, double> range = {infinity, -infinity};

    if (c.degree() == 1) {
        for (int i = 0; i < c.cv_count(); ++i)
            range = {std::min(range.first, c.get_cv(i)[d]), std::max(range.second, c.get_cv(i)[d])};

        return range;
    }

    thread_local std::unordered_map<std::uint64_t, std::vector<KeptRange>> kept;
    const std::array<int, 6> layout =
        {c.m_dim, static_cast<int>(c.m_is_rat), c.m_order, c.m_cv_count, c.m_cv_stride, d};

    if (kept.size() > 8192)
        kept.clear();

    std::vector<KeptRange>& same = kept[curve_hash(c, layout)];

    for (const KeptRange& k : same)
        if (k.layout == layout && k.knots == c.m_nurbsknot && k.cv == c.m_cv)
            return k.range;

    for (double sign : {-1.0, 1.0}) {
        const double value = extreme(c, d, sign);
        range = {std::min(range.first, value), std::max(range.second, value)};
    }

    same.push_back({layout, c.m_nurbsknot, c.m_cv, range});

    return range;
}

/// The second radius of a circle or ellipse.
double second_radius(const laika_cpp::Curve& c) {

    if (c.kind() == laika_cpp::Curve::Kind::Ellipse)
        return c.minor();

    return c.radius();
}

/// Whether a curve is a circle or an ellipse.
bool is_conic(const laika_cpp::Curve& c) {
    return c.kind() == laika_cpp::Curve::Kind::Circle ||
        c.kind() == laika_cpp::Curve::Kind::Ellipse;
}

/// The range of a coordinate over a span of a circle or ellipse.
std::pair<double, double> conic_extent(const bop::Span& p, int d) {

    const laika_cpp::Curve& c = *p.curve;
    const double lo = std::min(p.t0, p.t1);
    const double hi = std::max(p.t0, p.t1);
    const double a0 = c.point_at(lo)[d] + p.shift[d];
    const double a1 = c.point_at(hi)[d] + p.shift[d];
    std::pair<double, double> range{std::min(a0, a1), std::max(a0, a1)};
    const double rx = c.radius() * c.x()[d];
    const double ry = second_radius(c) * c.y()[d];

    if (!(std::hypot(rx, ry) > 1e-15))
        return range;

    const double angle = std::atan2(ry, rx);

    for (double candidate : {angle, angle + 0.5 * full_turn}) {
        const double t = wrapped_into(candidate, lo, full_turn);

        if (!(t <= hi))
            continue;

        const double v = c.point_at(t)[d] + p.shift[d];
        range = {std::min(range.first, v), std::max(range.second, v)};
    }

    return range;
}

/// The range of a coordinate over a span of a pcurve, loose where it widens nothing beyond known.
std::pair<double, double> span_extent(
    const bop::Span& p,
    int d,
    const std::pair<double, double>& known
) {

    const laika_cpp::Curve& c = *p.curve;

    if (c.kind() == laika_cpp::Curve::Kind::Line) {
        const double a = p.at(0.0)[d];
        const double b = p.at(1.0)[d];

        return {std::min(a, b), std::max(a, b)};
    }

    if (is_conic(c))
        return conic_extent(p, d);

    const NurbsCurve& nurbs = c.nurbs();
    std::pair<double, double> hull = {infinity, -infinity};

    for (int i = 0; i < nurbs.cv_count(); ++i) {
        const double v = nurbs.get_cv(i)[d] + p.shift[d];
        hull = {std::min(hull.first, v), std::max(hull.second, v)};
    }

    if (hull.first >= known.first && hull.second <= known.second)
        return hull;

    const double start = nurbs.domain_start();
    const double end = nurbs.domain_end();
    const double off = std::abs(std::min(p.t0, p.t1) - start) +
        std::abs(std::max(p.t0, p.t1) - end);

    if (!(off <= 1e-12 * std::max(1.0, end - start)))
        return extent(p.copy().nurbs(), d);

    const std::pair<double, double> range = extent(nurbs, d);

    return {range.first + p.shift[d], range.second + p.shift[d]};
}

/// Widen a box by the pcurves of one edge use on an analytic face.
void widen_by_edge(
    const BRep& brep,
    int edge,
    int face,
    std::array<double, 4>& box
) {

    const bop::Span forward = bop::pcurve_span(
        brep,
        edge,
        face,
        BRepOrientation::Forward
    );
    const bop::Span reversed = bop::pcurve_span(
        brep,
        edge,
        face,
        BRepOrientation::Reversed
    );
    const bool one = forward.curve && reversed.curve && forward.curve.get() == reversed.curve.get();
    const bool same = one && forward.shift == reversed.shift &&
        std::minmax(forward.t0, forward.t1) == std::minmax(reversed.t0, reversed.t1);

    for (const bop::Span* p : {&forward, &reversed}) {
        if (!p->curve || (same && p == &reversed))
            continue;

        for (int d = 0; d < 2; ++d)
            widen(box, d, span_extent(*p, d, {box[2 * d], box[2 * d + 1]}));
    }
}

/// The box of the pcurves of an analytic face, an angle over no more than its turn.
std::array<double, 4> analytic_uv_box(const BRep& brep, int face, const Surface& form) {

    std::array<double, 4> box = {infinity, -infinity, infinity, -infinity};

    for (const BRepRef& w : brep.m_faces[face].wires)
        for (const BRepRef& e : brep.m_wires[w.index].edges)
            widen_by_edge(
                brep,
                e.index,
                face,
                box
            );

    for (int d = 0; d < 2; ++d) {
        if (!(box[2 * d + 1] - box[2 * d] > 1e-12)) {
            box[2 * d] = form.domain(d).first;
            box[2 * d + 1] = form.domain(d).second;
        }

        const double period = form.period(d);

        if (period > 0.0 && box[2 * d + 1] - box[2 * d] > period * (1.0 - 1e-9))
            box[2 * d + 1] = box[2 * d] + period;
    }

    return box;
}

/// The box of the pcurves of one edge on a surface.
void widen_by_pcurves(
    const BRep& brep,
    int edge,
    int surface,
    std::array<double, 4>& box
) {

    const BRepCurveOnSurface* on = brep.find_pcurve(edge, surface);

    if (!on)
        return;

    for (int index : {on->curve_2d_index, on->curve_2d_index_2})
        for (int d = 0; d < 2 && index >= 0; ++d)
            widen(box, d, extent(brep.m_curves_2d[index].nurbs(), d));
}

/// The box of a face's pcurves, the whole domain where they leave it.
std::array<double, 4> uv_box(const BRep& brep, int face) {

    const BRepFace& f = brep.m_faces[face];
    const Surface& form = brep.m_surfaces[f.surface_index];

    if (form.kind() != Surface::Kind::Nurbs)
        return analytic_uv_box(brep, face, form);

    const NurbsSurface& s = form.nurbs();
    std::array<double, 4> box =
        {s.domain(0).first, s.domain(0).second, s.domain(1).first, s.domain(1).second};
    std::array<double, 4> found = {infinity, -infinity, infinity, -infinity};

    for (const BRepRef& w : f.wires)
        for (const BRepRef& e : brep.m_wires[w.index].edges)
            widen_by_pcurves(
                brep,
                e.index,
                f.surface_index,
                found
            );

    for (int d = 0; d < 2; ++d) {
        const double span = box[2 * d + 1] - box[2 * d];
        const double lo = found[2 * d];
        const double hi = found[2 * d + 1];

        if (!(hi - lo > 1e-9 * span) || lo < box[2 * d] - 0.01 * span ||
            hi > box[2 * d + 1] + 0.01 * span)
            continue;

        box[2 * d] = std::max(box[2 * d], lo);
        box[2 * d + 1] = std::min(box[2 * d + 1], hi);
    }

    return box;
}

// ═══════════════════════════════════════════════════════════════════════════
// Preparing sides
// ═══════════════════════════════════════════════════════════════════════════

/// The coordinates of a point.
std::array<double, 3> coordinates(const laika_cpp::Point& p) {
    return {p[0], p[1], p[2]};
}

/// The coordinates of a vector.
std::array<double, 3> coordinates(const Vector& v) {
    return {v[0], v[1], v[2]};
}

/// The implicit form of an analytic surface, kind 0 where it has none.
nurbs_implicit::Implicit analytic_implicit(const Surface& s) {

    const laika_cpp::Point o = s.origin();
    const Vector z = s.z().normalized();

    switch (s.kind()) {
    case Surface::Kind::Plane:
        return {1, coordinates(o), coordinates(z), 0.0, 0.0};
    case Surface::Kind::Sphere:
        return {2, coordinates(o), coordinates(z), s.radius(), 0.0};
    case Surface::Kind::Cylinder:
        return {3, coordinates(o), coordinates(z), s.radius(), 0.0};
    case Surface::Kind::Cone:
        return {
            4,
            coordinates(o - z * (s.radius() / std::tan(s.minor()))),
            coordinates(z),
            std::abs(s.minor()),
            0.0
        };
    case Surface::Kind::Torus:
        if (s.radius() >= s.minor())
            return {5, coordinates(o), coordinates(z), s.radius(), s.minor()};
        return {};
    default:
        return {};
    }
}

/// The diagonal of an analytic surface over a box.
double analytic_diagonal(const Surface& s, const std::array<double, 4>& box) {

    bop::Box out;
    bop::analytic_surface_box(
        s,
        box,
        0.0,
        out
    );
    const laika_cpp::Point lo(out.lo[0], out.lo[1], out.lo[2]);

    return lo.distance(laika_cpp::Point(out.hi[0], out.hi[1], out.hi[2]));
}

/// Take a plane, cylinder, cone, sphere or torus over a box, its NURBS made when asked for.
void take_elementary(
    Side& side,
    const Surface& form,
    const std::array<double, 4>& box,
    double tol
) {

    side.form = form;

    for (int d = 0; d < 2; ++d) {
        side.form.set_domain(d, box[2 * d], box[2 * d + 1]);
        side.closed[d] = form.period(d) > 0.0 &&
            box[2 * d + 1] - box[2 * d] >= form.period(d) * (1.0 - 1e-9);
    }

    side.box = box;
    side.implicit = analytic_implicit(form);
    side.size = analytic_diagonal(side.form, box);

    if (!side.implicit.kind)
        side.implicit = nurbs_implicit::recognize(side.nurbs(), tol);
}

/// Take a surface of revolution or extrusion over a box, with its NURBS.
void take_swept(Side& side, const Surface& form, const std::array<double, 4>& box) {

    side.form = form;

    for (int d = 0; d < 2; ++d) {
        side.form.set_domain(d, box[2 * d], box[2 * d + 1]);
        const std::pair<double, double> domain = side.full->domain(d);

        if (form.period(d) > 0.0)
            side.closed[d] = box[2 * d + 1] - box[2 * d] >= form.period(d) * (1.0 - 1e-9);
        else
            side.closed[d] = box[2 * d] <= domain.first && box[2 * d + 1] >= domain.second &&
                side.full->is_closed(d);
    }

    side.surface = side.form.nurbs().bare();
    side.box = box;
    side.implicit = analytic_implicit(form);
}

/// Take a NURBS surface trimmed to a box.
void take_nurbs(Side& side, const std::array<double, 4>& box) {

    side.surface = side.full->bare();

    for (int d = 0; d < 2; ++d) {
        const std::pair<double, double> domain = side.full->domain(d);
        const bool whole = box[2 * d] <= domain.first && box[2 * d + 1] >= domain.second;
        NurbsSurface trimmed;

        if (!whole && side.surface.trimmed_bare(d, {box[2 * d], box[2 * d + 1]}, trimmed))
            side.surface = std::move(trimmed);

        side.box[2 * d] = side.surface.domain(d).first;
        side.box[2 * d + 1] = side.surface.domain(d).second;
        side.closed[d] = whole && side.full->is_closed(d);
    }
}

/// Prepare a face over the box of its pcurves.
Side make_side(
    const BRep& brep,
    int face,
    const std::array<double, 4>& box,
    double tol
) {

    Side side;
    const Surface& form = brep.m_surfaces[brep.m_faces[face].surface_index];
    side.raw = &form;
    side.analytic = form.kind() != Surface::Kind::Nurbs;

    if (side.analytic && form.kind() <= Surface::Kind::Torus) {
        take_elementary(
            side,
            form,
            box,
            tol
        );

        return side;
    }

    side.full = &form.nurbs();

    if (side.analytic)
        take_swept(side, form, box);
    else
        take_nurbs(side, box);

    side.has_surface = true;

    if (!side.implicit.kind)
        side.implicit = nurbs_implicit::recognize(side.surface, tol);

    side.size = diagonal(side.surface);

    return side;
}

// ═══════════════════════════════════════════════════════════════════════════
// Faces on one surface
// ═══════════════════════════════════════════════════════════════════════════

/// The distance of a point from a plane, sphere, cylinder, cone or torus.
double implicit_gap(const nurbs_implicit::Implicit& f, const xyz& p) {

    const xyz axis{f.axis[0], f.axis[1], f.axis[2]};
    const xyz d = p - xyz{f.point[0], f.point[1], f.point[2]};
    const double z = d.dot(axis);
    const double rho = (d - axis * z).length();

    switch (f.kind) {
    case 1:
        return std::abs(z);
    case 2:
        return std::abs(d.length() - f.radius);
    case 3:
        return std::abs(rho - f.radius);
    case 4:
        return d.length() *
            std::abs(
                std::sin(std::min(std::atan2(rho, std::abs(z)) - f.radius, std::numbers::pi / 2))
            );
    default:
        return std::min(
            std::abs(std::hypot(rho - f.radius, z) - f.minor),
            std::abs(std::hypot(rho + f.radius, z) - f.minor)
        );
    }
}

/// The point of a side at parameters in its box.
xyz side_point(const Side& a, double u, double v) {

    if (a.elementary())
        return xyz(a.form.point_at(u, v));

    return a.nurbs().point(u, v);
}

/// Whether parameters lie well inside the box of a side.
bool well_inside(const Side& b, double u, double v) {

    const double eu = 1e-9 * (b.box[1] - b.box[0]);
    const double ev = 1e-9 * (b.box[3] - b.box[2]);

    return !(u <= b.box[0] + eu || u >= b.box[1] - eu || v <= b.box[2] + ev || v >= b.box[3] - ev);
}

/// The number of samples over a box of a within tol of b, -1 once one lies farther.
int covered(
    const Side& a,
    const std::array<double, 4>& box,
    const Side& b,
    double tol
) {

    constexpr int n = 9;
    int inside = 0;

    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            const double u = box[0] + ((i + n / 2) % n + 0.5) / n * (box[1] - box[0]);
            const double v = box[2] + ((j + n / 2) % n + 0.5) / n * (box[3] - box[2]);
            const xyz p = side_point(a, u, v);
            double gap = 0.0;

            if (b.implicit.kind) {
                gap = implicit_gap(b.implicit, p);
            } else {
                const std::tuple<double, double, double> foot = Closest::surface_point(
                    b.nurbs(),
                    laika_cpp::Point(p)
                );

                if (!well_inside(b, std::get<0>(foot), std::get<1>(foot)))
                    continue;

                gap = std::get<2>(foot);
            }

            if (gap > tol)
                return -1;

            ++inside;
        }

    return inside;
}

/// The point at the middle of a surface's domain.
xyz middle_point(const NurbsSurface& s) {
    return s.point(
        0.5 * (s.domain(0).first + s.domain(0).second),
        0.5 * (s.domain(1).first + s.domain(1).second)
    );
}

/// Whether two surfaces are one by their control points.
bool same_nurbs(const Side& a, const Side& b, double tol) {

    const NurbsSurface& fa = a.full_nurbs();
    const NurbsSurface& fb = b.full_nurbs();
    const bool same_domains = fa.domain(0) == fb.domain(0) && fa.domain(1) == fb.domain(1);
    const bool near = same_domains && (middle_point(fa) - middle_point(fb)).length() <= tol;
    nurbs_coincidence::ParameterMap mapping;

    if (nurbs_coincidence::same_parameters(fa, fb, tol) ||
        nurbs_coincidence::parameter_mapping(
            fa,
            fb,
            tol,
            mapping
        ))
        return true;

    if (near && nurbs_coincidence::common_basis_agreement(fa, fb, tol))
        return true;

    return a.flatness() <= 0.125 * tol && b.flatness() <= 0.125 * tol &&
        nurbs_coincidence::coplanar(fa, fb, tol);
}

/// Build or reuse control-hull boxes over blocks of up to 16x16 spans when weights are positive.
const std::vector<std::array<double, 6>>& span_hulls(const Side& side) {

    if (side.hulls_made)
        return side.hulls;

    side.hulls_made = true;
    const NurbsSurface& ns = side.nurbs();
    const int ou = ns.order(0);
    const int ov = ns.order(1);
    const int nu = ns.cv_count(0);
    const int nv = ns.cv_count(1);

    if (!ns.is_valid())
        return side.hulls;

    for (int i = 0; i < nu; ++i)
        for (int j = 0; j < nv; ++j)
            if (!(ns.weight(i, j) > 0.0))
                return side.hulls;

    const int su = nu - ou + 1;
    const int sv = nv - ov + 1;
    const int bu = (su + 15) / 16;
    const int bv = (sv + 15) / 16;

    for (int i = 0; i < su; i += bu)
        for (int j = 0; j < sv; j += bv) {
            std::array<double, 6> box = {
                infinity,
                -infinity,
                infinity,
                -infinity,
                infinity,
                -infinity
            };

            for (int a = i; a < std::min(su, i + bu) + ou - 1; ++a)
                for (int b = j; b < std::min(sv, j + bv) + ov - 1; ++b) {
                    const laika_cpp::Point q = ns.get_cv(a, b);

                    for (int k = 0; k < 3; ++k) {
                        box[2 * k] = std::min(box[2 * k], q[k]);
                        box[2 * k + 1] = std::max(box[2 * k + 1], q[k]);
                    }
                }

            side.hulls.push_back(box);
        }

    return side.hulls;
}

/// Return whether p lies within reach of at least one control-hull box.
bool hits_any_hull(
    const std::vector<std::array<double, 6>>& hulls,
    const xyz& p,
    double reach
) {

    for (const std::array<double, 6>& h : hulls) {
        double d2 = 0.0;

        for (int k = 0; k < 3; ++k) {
            const double out = std::max({h[2 * k] - p[k], p[k] - h[2 * k + 1], 0.0});
            d2 += out * out;
        }

        if (std::sqrt(d2) <= reach)
            return true;
    }

    return false;
}

/// Count up to nine samples of side a that lie within tol of side b's control-hull boxes.
int near_hulls(const Side& a, const Side& b, double tol) {

    const std::vector<std::array<double, 6>>& hulls = span_hulls(b);
    const int n = 9;

    if (hulls.empty())
        return n * n;

    const bool a_elem = a.elementary();
    int count = 0;

    for (int i = 0; i < n && count < n; ++i)
        for (int j = 0; j < n && count < n; ++j) {
            const double u_s = a.box[0] + (i + 0.5) / n * (a.box[1] - a.box[0]);
            const double v_s = a.box[2] + (j + 0.5) / n * (a.box[3] - a.box[2]);
            xyz p{};

            if (a_elem)
                p = xyz(a.form.point_at(u_s, v_s));
            else
                p = a.nurbs().point(u_s, v_s);

            const double reach =
                tol + 1e-12 * (std::abs(p[0]) + std::abs(p[1]) + std::abs(p[2]) + b.size);

            if (hits_any_hull(hulls, p, reach))
                ++count;
        }

    return count;
}

/// Whether one surface lies within tol of the other wherever the faces' boxes lie over each other.
bool same_domain(const Side& a, const Side& b, double tol) {

    const bool implicit = a.implicit.kind && b.implicit.kind;

    if (implicit && a.implicit.kind != b.implicit.kind)
        return false;

    if (implicit && a.analytic && b.analytic)
        return covered(
            a,
            a.box,
            b,
            tol
        ) > 0;

    if (same_nurbs(a, b, tol))
        return true;

    if (implicit)
        return covered(
            a,
            a.box,
            b,
            tol
        ) > 0;

    if (!a.implicit.kind && !b.implicit.kind && near_hulls(a, b, tol) < 9 &&
        near_hulls(b, a, tol) < 9)
        return false;

    const int ab = covered(
        a,
        a.box,
        b,
        tol
    );

    if (ab < 0)
        return false;

    const int ba = covered(
        b,
        b.box,
        a,
        tol
    );

    return ba >= 0 && std::max(ab, ba) >= 9;
}

// ═══════════════════════════════════════════════════════════════════════════
// Points on both surfaces
// ═══════════════════════════════════════════════════════════════════════════

/// A point of a surface with its first derivatives.
struct Jet {
    xyz p; // Point.
    xyz du; // Derivative in u.
    xyz dv; // Derivative in v.
};

/// A point of a section.
struct Node {
    std::array<double, 4> uv; // Parameters on the first and the second surface.
    xyz p; // Point midway between the surfaces.
};

/// Two sides and the measures the search for their sections works with.
struct Context {
    const Side& a; // First side.
    const Side& b; // Second side.
    double tol = 0.0; // Working tolerance.
    double size = 0.0; // Size of the larger side.
    double eps = 0.0; // Gap that is rounding.
    double h0 = 0.0; // First step of a walk.
    double hmin = 0.0; // Shortest step of a walk.
    double hmax = 0.0; // Longest step of a walk.
    double flat = 1e-6; // Sine under which the surfaces are tangent.
    std::vector<xyz> through{}; // Points a section is known to pass.
};

/// What fixes a point along a section.
struct Constraint {
    int k = -2; // -2 none, -1 a plane, else the parameter held at value.
    double value = 0.0; // Value of the parameter held.
    xyz origin{}; // Origin of the plane.
    xyz dir{}; // Normal of the plane.
    double h = 0.0; // Height over the plane.
    int k2 = -1; // Second parameter held, or -1.
    double value2 = 0.0; // Value of the second parameter held.
};

/// The constraint to a height over a plane.
Constraint on_plane(const xyz& origin, const xyz& dir, double h) {

    Constraint con;
    con.k = -1;
    con.origin = origin;
    con.dir = dir;
    con.h = h;

    return con;
}

/// The constraint to a value of a parameter.
Constraint on_value(int k, double value) {

    Constraint con;
    con.k = k;
    con.value = value;

    return con;
}

/// The point and derivatives of a surface.
Jet jet(const NurbsSurface& s, double u, double v) {

    std::array<xyz, 6> d{};
    s.jet(
        u,
        v,
        1,
        d
    );

    return {d[0], d[2], d[1]};
}

/// The point and derivatives of one surface of a pair.
Jet jet_on(const Context& c, const std::array<double, 4>& x, int s) {

    if (s)
        return jet(c.b.nurbs(), x[2], x[3]);

    return jet(c.a.nurbs(), x[0], x[1]);
}

/// The side a parameter belongs to.
const Side& side_of(const Context& c, int k) {

    if (k < 2)
        return c.a;

    return c.b;
}

/// The lower or upper bound of a parameter.
double bound(const Context& c, int k, int end) {
    return side_of(c, k).box[2 * (k % 2) + end];
}

/// Whether a parameter runs all the way around.
bool closes(const Context& c, int k) {
    return side_of(c, k).closed[k % 2];
}

/// Move parameters into the boxes, around the seam of a closed face when wrap is set.
void clamp(const Context& c, std::array<double, 4>& x, bool wrap = false) {
    for (int k = 0; k < 4; ++k) {
        const double lo = bound(c, k, 0);
        const double hi = bound(c, k, 1);

        if (wrap && closes(c, k))
            x[k] = wrapped_into(x[k], lo, hi - lo);
        else
            x[k] = std::clamp(x[k], lo, hi);
    }
}

/// The point midway between the two surfaces.
xyz point(const Context& c, const std::array<double, 4>& x) {
    return (c.a.nurbs().point(x[0], x[1]) + c.b.nurbs().point(x[2], x[3])) * 0.5;
}

/// The vector from the second surface to the first.
xyz between(const Context& c, const std::array<double, 4>& x) {
    return c.a.nurbs().point(x[0], x[1]) - c.b.nurbs().point(x[2], x[3]);
}

/// How far the midway point is from each surface.
double half_gap(const Context& c, const std::array<double, 4>& x) {
    return 0.5 * between(c, x).length();
}

/// Whether the surfaces meet at parameters but for rounding.
bool met(const Context& c, const std::array<double, 4>& x) {
    return half_gap(c, x) <= 1e3 * c.eps;
}

/// The length on its surface of a step of one parameter.
double travel(
    const Context& c,
    const std::array<double, 4>& x,
    int k,
    double dk
) {

    const Jet j = jet_on(c, x, k / 2);

    if (k % 2)
        return j.dv.length() * std::abs(dk);

    return j.du.length() * std::abs(dk);
}

/// The unit direction of the section and the sine of the angle between the surfaces.
xyz tangent(const Context& c, const std::array<double, 4>& x, double& sine) {

    const Jet ja = jet_on(c, x, 0);
    const Jet jb = jet_on(c, x, 1);
    const xyz t = unit(ja.du.cross(ja.dv)).cross(unit(jb.du.cross(jb.dv)));
    sine = t.length();

    return unit(t);
}

/// The parameters moved so that both surfaces move by a step in space, first order.
std::array<double, 4> predict(const Context& c, const std::array<double, 4>& x, const xyz& step) {

    std::array<double, 4> y = x;

    for (int s = 0; s < 2; ++s) {
        const Jet j = jet_on(c, x, s);
        const Metric metric(j.du, j.dv);

        if (!metric.regular())
            continue;

        const std::array<double, 2> by = metric.step(j.du.dot(step), j.dv.dot(step));
        y[2 * s] += by[0];
        y[2 * s + 1] += by[1];
    }

    return y;
}

// ═══════════════════════════════════════════════════════════════════════════
// Correction onto both surfaces
// ═══════════════════════════════════════════════════════════════════════════

/// How far parameters are from both surfaces meeting under a constraint.
struct Residue {
    std::array<double, 4> r{}; // Gap between the surfaces, then the constraint's.
    std::array<std::array<double, 4>, 4> J{}; // Derivatives of r, a row each.
    double gap = 0.0; // Distance between the surfaces.
    double norm = 0.0; // Sum of the squares of r.

    /// The sine of the angle between the surfaces.
    double sine() const {

        const xyz na = unit(xyz{J[0][0], J[1][0], J[2][0]}.cross(xyz{J[0][1], J[1][1], J[2][1]}));
        const xyz nb = unit(xyz{J[0][2], J[1][2], J[2][2]}.cross(xyz{J[0][3], J[1][3], J[2][3]}));

        return na.cross(nb).length();
    }
};

/// The residue at parameters.
Residue residue(const Context& c, const std::array<double, 4>& x, const Constraint& con) {

    Residue at;
    const Jet ja = jet_on(c, x, 0);
    const Jet jb = jet_on(c, x, 1);
    const xyz f = ja.p - jb.p;
    const std::array<xyz, 4> columns = {ja.du, ja.dv, -jb.du, -jb.dv};

    for (int i = 0; i < 3; ++i) {
        at.r[i] = f[i];

        for (int j = 0; j < 4; ++j)
            at.J[i][j] = columns[j][i];
    }

    if (con.k == -1) {
        at.r[3] = (ja.p - con.origin).dot(con.dir) - con.h;
        at.J[3] = {ja.du.dot(con.dir), ja.dv.dot(con.dir), 0, 0};
    } else if (con.k >= 0) {
        const double speed = std::max(columns[con.k].length(), 1e-12 * c.size);
        at.r[3] = (x[con.k] - con.value) * speed;
        at.J[3][con.k] = speed;
    }

    at.gap = f.length();
    at.norm = at.r[0] * at.r[0] + at.r[1] * at.r[1] + at.r[2] * at.r[2] + at.r[3] * at.r[3];

    return at;
}

/// A pair of parameters measured by residue() and what it gave there.
struct Measured {
    std::array<double, 4> uv{}; // Parameters on both surfaces.
    Residue at{}; // Residue there.
    bool valid = false; // Whether uv has been measured.
};

/// Measure a point unless it is the one measured last.
const Residue& measure(
    const Context& c,
    const std::array<double, 4>& x,
    const Constraint& con,
    Measured& last
) {

    if (last.valid && last.uv == x) {
        return last.at;
    }

    last.uv = x;
    last.at = residue(c, x, con);
    last.valid = true;

    return last.at;
}

/// Solve four linear equations by elimination, false where they are singular.
bool solve(std::array<std::array<double, 5>, 4>& m, std::array<double, 4>& out) {

    for (int i = 0; i < 4; ++i) {
        int pivot = i;

        for (int k = i + 1; k < 4; ++k)
            if (std::abs(m[k][i]) > std::abs(m[pivot][i]))
                pivot = k;

        if (!(std::abs(m[pivot][i]) > 1e-300))
            return false;

        std::swap(m[i], m[pivot]);

        for (int k = i + 1; k < 4; ++k) {
            const double f = m[k][i] / m[i][i];

            for (int j = i; j < 5; ++j)
                m[k][j] -= f * m[i][j];
        }
    }

    for (int i = 3; i >= 0; --i) {
        double s = m[i][4];

        for (int j = i + 1; j < 4; ++j)
            s -= m[i][j] * out[j];

        out[i] = s / m[i][i];
    }

    return std::isfinite(out[0] + out[1] + out[2] + out[3]);
}

/// The normal equations of a residue, parameters held left out.
struct NormalEquations {
    std::array<std::array<double, 5>, 4> m{}; // Matrix and right side.
    double scale = 0.0; // Largest entry on the diagonal.

    /// Set up the equations.
    NormalEquations(const Residue& at, const std::array<bool, 4>& held) {
        for (int i = 0; i < 4; ++i) {
            if (held[i])
                continue;

            for (int j = 0; j < 4; ++j)
                for (int k = 0; k < 4 && !held[j]; ++k)
                    m[i][j] += at.J[k][i] * at.J[k][j];

            for (int k = 0; k < 4; ++k)
                m[i][4] -= at.J[k][i] * at.r[k];

            scale = std::max(scale, m[i][i]);
        }
    }
};

/// Parameters moved by a step into the boxes.
std::array<double, 4> stepped_into(
    const Context& c,
    const std::array<double, 4>& x,
    const std::array<double, 4>& dx,
    bool wrap
) {

    std::array<double, 4> y = {x[0] + dx[0], x[1] + dx[1], x[2] + dx[2], x[3] + dx[3]};
    clamp(c, y, wrap);

    return y;
}

/// Levenberg-Marquardt steps toward where both surfaces and a constraint meet.
struct Corrector {
    const Context& c; // The pair.
    const Constraint& con; // The constraint.
    bool wrap = false; // Whether steps run over seams.
    std::array<double, 4>& x; // Parameters, moved step by step.
    Residue at; // Residue at x.
    double lambda = 1e-9; // Damping.
    std::array<bool, 4> held{}; // Parameters held at their bounds in this step.
    std::array<double, 4> dx{}; // The step.
    Measured stepped{}; // Last trial step measured.
    Measured bent{}; // Last return-to-floor step measured.

    /// Whether the residue is rounding.
    bool settled() const {
        return at.norm <= c.eps * c.eps;
    }

    /// Hold the parameters the step would push out of their bounds; false where it pushes none.
    bool hold_pushed() {

        bool more = false;

        for (int k = 0; k < 4; ++k) {
            if (held[k] || (wrap && closes(c, k)))
                continue;

            if ((x[k] <= bound(c, k, 0) && dx[k] < 0) || (x[k] >= bound(c, k, 1) && dx[k] > 0)) {
                held[k] = true;
                more = true;
            }
        }

        return more;
    }

    /// Find the damped step; false where the equations are singular.
    bool find_step() {

        held = {};

        if (con.k2 >= 0)
            held[con.k2] = true;

        for (int pass = 0; pass < 4; ++pass) {
            NormalEquations n(at, held);

            for (int i = 0; i < 4; ++i) {
                if (held[i])
                    n.m[i][i] = 1.0;
                else
                    n.m[i][i] = n.m[i][i] + lambda * (n.m[i][i] + 1e-12 * n.scale);
            }

            if (!solve(n.m, dx))
                return false;

            if (!hold_pushed())
                return true;
        }

        return true;
    }

    /// Stiffen normal equations along the step taken, and damp them a little.
    void stiffen(NormalEquations& n, const std::array<double, 4>& w, double denom) const {

        const double mu = std::min(lambda, 1e-9);

        for (int i = 0; i < 4; ++i) {
            if (held[i]) {
                n.m[i][i] = 1.0;
                continue;
            }

            for (int j = 0; j < 4; ++j)
                if (!held[j])
                    n.m[i][j] += w[i] * w[j] / denom;

            n.m[i][i] += mu * (n.m[i][i] + 1e-12 * n.scale);
        }
    }

    /// Bring a step that bent off a curved tangent valley back to its floor.
    void return_to_floor(std::array<double, 4>& y, Residue& next) {

        if (!(at.sine() < 0.1))
            return;

        NormalEquations n(next, held);
        std::array<double, 4> w{};
        double denom = 0.0;

        for (int i = 0; i < 4; ++i) {
            double step = y[i] - x[i];

            if (wrap && closes(c, i))
                step = dx[i];

            w[i] = n.m[i][i] * step;
            denom += w[i] * step;
        }

        if (!(denom > 0.0))
            return;

        stiffen(n, w, denom);
        std::array<double, 4> back{};

        if (!solve(n.m, back))
            return;

        const std::array<double, 4> z = stepped_into(
            c,
            y,
            back,
            wrap
        );
        const Residue& third = measure(
            c,
            z,
            con,
            bent
        );

        if (third.norm < at.norm) {
            y = z;
            next = third;
        }
    }

    /// Take a better step; false where it moved nothing.
    bool take(const std::array<double, 4>& y, const Residue& next) {

        bool still = true;

        for (int k = 0; k < 4; ++k)
            still = still && std::abs(y[k] - x[k]) <= 1e-15 * (bound(c, k, 1) - bound(c, k, 0));

        x = y;
        at = next;
        lambda = std::max(lambda * 0.1, 1e-15);

        return !still;
    }

    /// One iteration; false where the search is over.
    bool advance() {

        if (settled() && (con.k < 0 || at.sine() >= 1e-2))
            return false;

        if (!find_step()) {
            lambda *= 10;

            return !settled();
        }

        std::array<double, 4> y = stepped_into(
            c,
            x,
            dx,
            wrap
        );

        if (y == x) {
            stepped = {x, at, true};
        }

        Residue next = measure(
            c,
            y,
            con,
            stepped
        );

        if (next.norm >= at.norm && lambda <= 1e-5 && at.gap <= 1e-2 * c.size)
            return_to_floor(y, next);

        if (next.norm < at.norm)
            return take(y, next);

        lambda *= 10;

        return !settled() && !(lambda > 1e10);
    }
};

/// Correct parameters onto both surfaces and a constraint; gap is the distance left between them.
bool correct(
    const Context& c,
    std::array<double, 4>& x,
    const Constraint& con,
    double& gap,
    bool wrap = false
) {

    if (con.k2 >= 0)
        x[con.k2] = con.value2;

    Corrector corrector{c, con, wrap, x, residue(c, x, con)};

    for (int it = 0; it < 60 && corrector.at.norm > 0.0; ++it)
        if (!corrector.advance())
            break;

    gap = corrector.at.gap;

    return gap <= c.tol && std::abs(corrector.at.r[3]) <= c.tol;
}

/// A line in space.
struct Line3 {
    xyz p; // Point of the line.
    xyz dir; // Unit direction.

    /// The distance of a point from the line.
    double distance(const xyz& q) const {
        return (q - p).cross(dir).length();
    }
};

/// Move a nearly tangent point on a bound to a corner in reach, along the line if given.
void snap_corner(
    const Context& c,
    int k,
    std::array<double, 4>& y,
    double& gap,
    const Line3* along = nullptr
) {

    double sine = 0.0;
    tangent(c, y, sine);

    if (sine >= 1e-2)
        return;

    const xyz p = point(c, y);

    for (int i = 0; i < 4; ++i)
        for (int end = 0; end < 2; ++end) {
            const double b = bound(c, i, end);

            if (i == k ||
                travel(
                    c,
                    y,
                    i,
                    b - y[i]
                ) > std::sqrt(c.tol * c.size))
                continue;

            std::array<double, 4> z = y;
            Constraint con = on_value(k, y[k]);
            con.k2 = i;
            con.value2 = b;
            double left = 0.0;

            if (!correct(
                c,
                z,
                con,
                left
            ) ||
                left > std::max(2.0 * gap, 100.0 * c.eps))
                continue;

            if (along && along->distance(point(c, z)) > along->distance(p) + c.tol)
                continue;

            y = z;
            gap = left;

            return;
        }
}

/// Find the point of a section a share of the way between two; false where there is none.
bool between_nodes(
    const Context& c,
    const Node& a,
    const Node& b,
    double f,
    Node& mid
) {

    std::array<double, 4> x;

    for (int k = 0; k < 4; ++k)
        x[k] = (1.0 - f) * a.uv[k] + f * b.uv[k];

    const xyz chord = b.p - a.p;
    double gap = 0.0;
    const bool found = correct(
        c,
        x,
        on_plane(a.p, unit(chord), f * chord.length()),
        gap
    );
    mid = {x, point(c, x)};

    return found;
}

/// The point halfway between two of a section, corrected onto both surfaces.
Node midpoint(const Context& c, const Node& a, const Node& b) {

    Node mid;
    between_nodes(
        c,
        a,
        b,
        0.5,
        mid
    );

    return mid;
}

// ═══════════════════════════════════════════════════════════════════════════
// Tangent points
// ═══════════════════════════════════════════════════════════════════════════

/// The gap between two surfaces over their common tangent plane, to second order.
struct Contact {
    double l1 = 0.0; // First principal value.
    double l2 = 0.0; // Second principal value.
    xyz v1{}; // First principal direction.
    xyz v2{}; // Second principal direction.
    double g1 = 0.0; // Slope of the gap along the first direction.
    double g2 = 0.0; // Slope of the gap along the second direction.
};

/// Find the second fundamental form in a frame of the tangent plane; false where singular.
bool second_form(
    const std::array<xyz, 6>& j,
    const xyz& n,
    const std::array<xyz, 2>& frame,
    std::array<double, 3>& form
) {

    const Metric metric(j[3], j[1]);

    if (!metric.regular())
        return false;

    const std::array<double, 2> a = metric.step(j[3].dot(frame[0]), j[1].dot(frame[0]));
    const std::array<double, 2> b = metric.step(j[3].dot(frame[1]), j[1].dot(frame[1]));
    const double uu = n.dot(j[5]);
    const double uv = n.dot(j[4]);
    const double vv = n.dot(j[2]);
    form[0] = uu * a[0] * a[0] + uv * (a[0] * a[1] + a[1] * a[0]) + vv * a[1] * a[1];
    form[1] = uu * a[0] * b[0] + uv * (a[0] * b[1] + a[1] * b[0]) + vv * a[1] * b[1];
    form[2] = uu * b[0] * b[0] + uv * (b[0] * b[1] + b[1] * b[0]) + vv * b[1] * b[1];

    return true;
}

/// Set the principal values of a form given in a frame, and their directions.
void set_principal(
    const std::array<double, 3>& form,
    const std::array<xyz, 2>& frame,
    Contact& k
) {

    const double angle = 0.5 * std::atan2(2 * form[1], form[0] - form[2]);
    const double cs = std::cos(angle);
    const double sn = std::sin(angle);
    k.v1 = frame[0] * cs + frame[1] * sn;
    k.v2 = frame[1] * cs - frame[0] * sn;
    k.l1 = form[0] * cs * cs + 2 * form[1] * cs * sn + form[2] * sn * sn;
    k.l2 = form[0] * sn * sn - 2 * form[1] * cs * sn + form[2] * cs * cs;
}

/// Measure the contact of the surfaces at a point; false where one is singular.
bool contact(const Context& c, const std::array<double, 4>& x, Contact& k) {

    std::array<xyz, 6> ja{};
    std::array<xyz, 6> jb{};

    if (!c.a.nurbs().jet(
        x[0],
        x[1],
        2,
        ja
    ) ||
        !c.b.nurbs().jet(
            x[2],
            x[3],
            2,
            jb
        ))
        return false;

    const xyz n = unit(ja[3].cross(ja[1]));
    const xyz e1 = unit(ja[3]);
    const xyz e2 = n.cross(e1);
    std::array<double, 3> fa{};
    std::array<double, 3> fb{};

    if (!second_form(
        ja,
        n,
        {e1, e2},
        fa
    ) ||
        !second_form(
            jb,
            n,
            {e1, e2},
            fb
        ))
        return false;

    std::array<double, 3> D{};

    for (int i = 0; i < 3; ++i) {
        D[i] += fa[i];
        D[i] -= fb[i];
    }

    set_principal(D, {e1, e2}, k);
    const xyz nb = unit(jb[3].cross(jb[1]));
    const double w = nb.dot(k.v1.cross(k.v2));
    k.g1 = nb.dot(k.v1) / w;
    k.g2 = nb.dot(k.v2) / w;

    return true;
}

/// Move a node to where the surfaces touch and two branches cross; false where they part.
bool touch(const Context& c, Node& n) {

    std::array<double, 4>& x = n.uv;

    for (int it = 0; it < 5; ++it) {
        Contact k;

        if (!contact(c, x, k) || !(k.l1 * k.l2 < 0))
            return false;

        const double off1 = k.g1 / k.l1;
        const double off2 = k.g2 / k.l2;

        if (it == 0 && !(std::max(std::abs(k.g1 * off1), std::abs(k.g2 * off2)) <= 2 * c.tol))
            return false;

        x = predict(c, x, k.v1 * -off1 - k.v2 * off2);
        const std::array<double, 4> foot = predict(c, x, between(c, x));
        x[2] = foot[2];
        x[3] = foot[3];
    }

    std::array<double, 4> in = x;
    clamp(c, in);
    double sine = 0.0;
    tangent(c, x, sine);
    n.p = point(c, x);

    return in == x && sine < c.flat && met(c, x);
}

/// Whether the surfaces meet so flat at a point that the section has no direction of its own.
bool level(const Context& c, const std::array<double, 4>& x, double sine) {

    Contact k;

    if (!(sine < c.flat))
        return false;

    return !contact(c, x, k) || sine <= 0.01 * c.h0 * std::max(std::abs(k.l1), std::abs(k.l2));
}

/// The directions a section may leave a tangent point in, and the shortest step that tells one.
std::vector<xyz> branches(const Context& c, const std::array<double, 4>& x, double& reach) {

    Contact k;
    reach = 0.0;

    if (!contact(c, x, k))
        return {};

    const double weak = std::min(std::abs(k.l1), std::abs(k.l2));
    const double strong = std::max(std::abs(k.l1), std::abs(k.l2));
    double sine = 0.0;
    const xyz along = tangent(c, x, sine);

    if (sine > 0.25 * c.h0 * strong)
        return {along};

    if (k.l1 * k.l2 < 0 && weak > 1e-6 * strong) {
        const xyz a = k.v1 * std::sqrt(std::abs(k.l2));
        const xyz b = k.v2 * std::sqrt(std::abs(k.l1));
        const std::vector<xyz> both = {unit(a + b), unit(a - b)};

        for (const xyz& dir : both)
            if (sine > 0.01 * c.h0 * strong && std::abs(dir.dot(along)) > 0.99)
                return {dir};

        return both;
    }

    if (weak > 0)
        reach = std::sqrt(8 * c.tol / weak);

    if (std::abs(k.l1) < std::abs(k.l2))
        return {k.v1};

    return {k.v2};
}

/// Step from a tangent point along a direction onto both surfaces; false where no step does.
bool leaves(
    const Context& c,
    const Node& seed,
    const xyz& dir,
    double reach,
    Node& out
) {

    for (double h = 0.25 * c.h0; h >= 1e-3 * c.h0; h *= 0.25) {
        std::array<double, 4> y = predict(c, seed.uv, dir * h);
        clamp(c, y);
        double gap = 0.0;

        if (correct(
            c,
            y,
            on_plane(seed.p, dir, h),
            gap
        )) {
            out = {y, point(c, y)};

            return true;
        }

        if (0.25 * h < reach)
            break;
    }

    return false;
}

// ═══════════════════════════════════════════════════════════════════════════
// Walking a section
// ═══════════════════════════════════════════════════════════════════════════

/// Why a walk ended.
enum class Stop {
    Stuck, // No step converged.
    Closed, // It came back to its start.
    Exit, // It reached a bound.
};

/// What became of a step that may have landed on another branch.
enum class Cut {
    None, // It is on its own branch.
    Shorter, // It is to be tried again, shorter.
    Taken, // The walk moved to the end of its own branch.
};

/// How a walk ended.
struct Walked {
    Stop stop = Stop::Stuck; // Why it ended.
    int exit = -1; // Parameter whose bound it reached.
    xyz last{}; // Direction of its last step.
};

/// Where a straight move of the parameters first crosses a bound.
struct BoundCrossing {
    double f = 2.0; // Fraction of the move, 2 where it crosses none.
    int k = -1; // Parameter, or -1.
    double value = 0.0; // Value of the bound.
};

/// The first bound the straight move from x to y crosses.
BoundCrossing crossing(
    const Context& c,
    const std::array<double, 4>& x,
    const std::array<double, 4>& y
) {

    BoundCrossing first;

    for (int i = 0; i < 4; ++i)
        for (int end = 0; end < 2; ++end) {
            const double b = bound(c, i, end);
            const bool beyond = (end && y[i] > b) || (!end && y[i] < b);

            if (!beyond)
                continue;

            const double f = (b - x[i]) / (y[i] - x[i]);

            if (f < first.f)
                first = {std::max(f, 0.0), i, b};
        }

    return first;
}

/// The parameter whose bound y reached from x, -1 when it reached none.
int touched(const Context& c, const std::array<double, 4>& x, const std::array<double, 4>& y) {

    for (int k = 0; k < 4; ++k)
        for (int end = 0; end < 2; ++end) {
            const double b = bound(c, k, end);
            const double e = 1e-12 * std::abs(bound(c, k, 1) - bound(c, k, 0));

            if (std::abs(y[k] - b) <= e && std::abs(x[k] - b) > e)
                return k;
        }

    return -1;
}

/// Minimum outward parameter slope to treat a bound crossing as an exit.
double bound_heading(const Context& c, int i) {

    if (closes(c, i))
        return 1e-6;

    return 1e-2;
}

/// Whether the section at y heads back into the domain over any bound it lies on.
bool heads_into_domain(
    const Context& c,
    const Node& cur,
    const std::array<double, 4>& y,
    double h
) {

    double angle = 0.0;
    const xyz to = tangent(c, y, angle);

    if (angle < c.flat)
        return false;

    xyz step = to * h;

    if (to.dot(point(c, y) - cur.p) < 0.0)
        step = -to * h;

    const std::array<double, 4> on = predict(c, y, step);

    for (int i = 0; i < 4; ++i)
        for (int end = 0; end < 2; ++end) {
            const bool inward = (end && on[i] < y[i]) || (!end && on[i] > y[i]);

            if (!inward ||
                !(travel(
                    c,
                    y,
                    i,
                    y[i] - bound(c, i, end)
                ) <= c.eps))
                continue;

            if (travel(
                c,
                y,
                i,
                on[i] - y[i]
            ) > bound_heading(c, i) * h)
                return true;
        }

    return false;
}

/// Marches along a section from the last of its nodes.
struct Walker {
    const Context& c; // The pair.
    std::vector<Node>& nodes; // Nodes walked so far.
    const Node* loop = nullptr; // Start of a section that may close, or null.
    xyz start_dir; // Direction the walk started in.
    xyz dir; // Direction to go on in.
    double h = 0.0; // Length of the next step.
    Walked end; // How the walk ended.
    Node cur{}; // Node the step starts from.
    xyz t{}; // Direction of the step.
    double sine = 0.0; // Sine of the angle between the surfaces at cur.
    bool against = false; // Whether the normals' cross product points back.
    bool moved = false; // Whether the walk left cur.
    bool deep = false; // Whether the surfaces were seen to cut deeper than the tolerance.
    double last_squared = 0.0; // Square of the sine at the node before cur.
    size_t mark = 0; // Node a walk that circles is to come back to.
    xyz mark_dir{}; // Direction the walk left it in.

    /// Take the last node to step from, and the direction there.
    void start_step() {

        const double step = (nodes.back().p - cur.p).length();
        cur = nodes.back();
        moved = false;
        t = tangent(c, cur.uv, sine);
        against = t.dot(dir) < 0;

        if (level(c, cur.uv, sine) || (sine < c.flat && std::abs(t.dot(dir)) < 0.98))
            t = dir;
        else if (against)
            t = -t;

        slow_down(step);
        set_mark();
    }

    /// Go on to a point near a node where the surfaces touch and two branches cross, if any.
    bool cross_touch(const Node& from) {

        Node at = from;

        if (!touch(c, at) || !((at.p - cur.p).dot(t) > c.hmin))
            return false;

        end.last = unit(at.p - cur.p);
        move_to(at, end.last * (2 * t.dot(end.last)) - t);

        return true;
    }

    /// Shorten the next step to end before surfaces that cut into each other turn parallel.
    void slow_down(double step) {

        Contact k;
        const double squared = sine * sine;
        const double before = std::exchange(last_squared, squared);
        deep = deep || sine >= 0.1;

        if (sine < c.flat || sine >= 0.1 || !contact(c, cur.uv, k))
            return;

        const double fall = -2 * (k.g1 * k.l1 * k.v1.dot(t) + k.g2 * k.l2 * k.v2.dot(t));
        deep = deep || squared > 2 * c.tol * std::max(std::abs(k.l1), std::abs(k.l2));

        if (!deep || !(fall > 0.0) || (nodes.size() > 1 && before - squared < 0.25 * fall * step))
            return;

        if (!cross_touch(cur))
            h = std::max(c.hmin, std::min(h, 0.5 * squared / fall));
    }

    /// Mark a node each time the walk has doubled, to tell when it circles past its start.
    void set_mark() {

        const size_t last = nodes.size() - 1;

        if (last < 256 || (last & (last - 1)) != 0)
            return;

        mark = last;
        mark_dir = t;
    }

    /// Move on to a node, and the direction after it.
    void move_to(const Node& node, const xyz& next) {

        nodes.push_back(node);
        dir = next;
        moved = true;
    }

    /// Whether a direction of the section has the sense of this branch.
    bool own_sense(const xyz& to) const {
        return (to.dot(t) < 0) == against;
    }

    /// Whether a step to y may be on the branch it started from.
    bool same_branch(const std::array<double, 4>& y) const {

        double at = 0.0;
        const xyz to = tangent(c, y, at);

        if (sine < c.flat)
            return true;

        if (at < c.flat)
            return met(c, y) || !met_at_start();

        return own_sense(to);
    }

    /// Whether the surfaces meet at the node the step starts from.
    bool met_at_start() const {
        return !(half_gap(c, cur.uv) > 1e3 * c.eps);
    }

    /// Halve to the last node of this branch; false where the surfaces touch on the way.
    bool part_branches(Node& own, Node& other) const {

        bool apart = true;
        double at = 0.0;

        for (int it = 0; it < 48 && (other.p - own.p).length() > c.eps; ++it) {
            const Node mid = midpoint(c, own, other);
            const xyz to = tangent(c, mid.uv, at);
            const bool on = met(c, mid.uv);
            apart = apart && (!on || at >= c.flat);

            if (on && own_sense(to))
                own = mid;
            else
                other = mid;
        }

        return apart;
    }

    /// Move a node straight across its branch onto it, where that finds the branch.
    void center(Node& own) const {

        std::array<double, 4> on = own.uv;
        double at = 0.0;
        double left = 0.0;

        if (!correct(
            c,
            on,
            on_plane(own.p, tangent(c, own.uv, at), 0.0),
            left
        ))
            return;

        const xyz to = tangent(c, on, at);

        if (met(c, on) && at >= c.flat && own_sense(to))
            own = {on, point(c, on)};
    }

    /// Cut a step that landed on another branch back to the end of its own.
    Cut cut_back(const std::array<double, 4>& y, const xyz& p) {

        if (same_branch(y))
            return Cut::None;

        Node own = cur;
        Node other{y, p};
        const bool apart = part_branches(own, other);

        if (cross_touch(own))
            return Cut::Taken;

        if (!apart)
            return Cut::None;

        double angle = 0.0;

        if (met(c, other.uv) && std::abs(tangent(c, own.uv, angle).dot(t)) < 0.05)
            return Cut::Shorter;

        center(own);

        if ((own.p - cur.p).length() <= c.hmin)
            return Cut::Shorter;

        xyz to = tangent(c, own.uv, angle);

        if (against)
            to = -to;

        move_to(own, to);
        end.last = unit(own.p - cur.p);
        h = std::max(c.hmin, std::min(h, (other.p - own.p).length()));

        return Cut::Taken;
    }

    /// Whether a step was cut back, the next one halved where it is to be tried again.
    bool was_cut(const std::array<double, 4>& y, const xyz& p) {

        const Cut cut = cut_back(y, p);

        if (cut == Cut::Shorter)
            h *= 0.5;

        return cut != Cut::None;
    }

    /// How far parameter i moves on its surface along the step at y.
    double pace(const std::array<double, 4>& y, int i) const {
        return travel(
            c,
            y,
            i,
            predict(c, y, t)[i] - y[i]
        );
    }

    /// Whether a point lies along the section from y.
    bool lies_along(const std::array<double, 4>& y, const std::array<double, 4>& x) const {

        double at = 0.0;
        xyz to = tangent(c, y, at);
        const xyz d = point(c, x) - point(c, y);

        if (at < c.flat)
            to = t;

        return d.length() <= c.tol || std::abs(unit(d).dot(to)) >= 0.98;
    }

    /// Move an end on a bound to a second bound in reach that the section crosses more squarely.
    void square_end(std::array<double, 4>& y, int& k, double& gap) const {
        for (int i = 0; i < 4; ++i)
            for (int side = 0; side < 2; ++side) {
                std::array<double, 4> z = y;
                z[i] = bound(c, i, side);
                double left = 0.0;

                if (i == k ||
                    !(travel(
                        c,
                        y,
                        i,
                        z[i] - y[i]
                    ) <= std::sqrt(c.tol * c.size)) ||
                    !(pace(y, i) > pace(y, k)))
                    continue;

                if (!correct(
                    c,
                    z,
                    on_value(i, z[i]),
                    left
                ) ||
                    !(left <= std::max(2.0 * gap, 100.0 * c.eps)))
                    continue;

                if (!lies_along(y, z))
                    continue;

                y = z;
                k = i;
                gap = left;
            }
    }

    /// Step onto the bound a guess crosses, but once from on it; true where the section ends there.
    bool step_to_bound(const std::array<double, 4>& guess, const BoundCrossing& at) {

        std::array<double, 4> y;

        for (int i = 0; i < 4; ++i)
            y[i] = cur.uv[i] + at.f * (guess[i] - cur.uv[i]);

        clamp(c, y);
        double gap = 0.0;

        if (correct(
            c,
            y,
            on_value(at.k, at.value),
            gap
        ) &&
            !heads_into_domain(
                c,
                cur,
                y,
                h
            )) {
            int k = at.k;
            square_end(y, k, gap);
            const Line3 line{cur.p, t};
            snap_corner(
                c,
                k,
                y,
                gap,
                &line
            );
            const xyz p = point(c, y);
            const xyz d = p - cur.p;

            if (d.dot(t) > 0.5 * d.length() && in_reach(p) && d.length() > 0) {
                if (was_cut(y, p))
                    return false;

                nodes.push_back({y, p});
                end = {Stop::Exit, k, unit(d)};

                return true;
            }

            std::array<double, 4> held = guess;
            clamp(c, held);

            if (!closes(c, at.k) && !in_reach(p) && at.f > 0.0 && !leaves_slowly(guess, held))
                return step_inside(held);
        }

        h *= 0.5;

        if (!(at.f > 0.0))
            h = 0.0;

        return false;
    }

    /// Whether a step passes the start of the section.
    bool passes_start(const xyz& d, double len) const {

        if (!loop || nodes.size() <= 2 || !(start_dir.dot(d) > 0))
            return false;

        const double along = (loop->p - cur.p).dot(d) / (len * len);

        return along >= 0 && along <= 1 &&
            (cur.p + d * along - loop->p).length() <= 0.05 * len + 2 * c.tol;
    }

    /// Whether a step to y runs through the marked node, the section there but once.
    bool passes_mark(const std::array<double, 4>& y, const xyz& p) const {

        const xyz d = p - cur.p;

        if (mark == 0 || nodes.size() < mark + 3 || !(mark_dir.dot(d) > 0.9 * d.length()))
            return false;

        const double f = (nodes[mark].p - cur.p).dot(d) / d.dot(d);

        if (!(f >= 0.0 && f <= 1.0) ||
            (cur.p + d * f - nodes[mark].p).length() > 0.05 * d.length() + 2 * c.tol)
            return false;

        Node at;

        return between_nodes(
            c,
            cur,
            {y, p},
            f,
            at
        ) &&
            (at.p - nodes[mark].p).length() <= 2 * c.tol;
    }

    /// Whether a step closes a loop, at the start or at the marked node; the loop alone is kept.
    bool closes_loop(const std::array<double, 4>& y, const xyz& p) {

        const xyz d = p - cur.p;

        if (passes_start(d, d.length())) {
            nodes.push_back(*loop);
        } else if (passes_mark(y, p)) {
            nodes.erase(nodes.begin(), nodes.begin() + mark);
            nodes.push_back(nodes.front());
        } else {
            return false;
        }

        end.stop = Stop::Closed;

        return true;
    }

    /// Whether a point is no farther off than a step may land.
    bool in_reach(const xyz& p) const {
        return (p - cur.p).length() <= 2 * h;
    }

    /// Correct a guess a step away onto both surfaces, and onto a seam or a bound in reach it met.
    bool land(std::array<double, 4>& y) const {

        double gap = 0.0;

        if (!correct(
            c,
            y,
            on_plane(cur.p, t, h),
            gap
        ))
            return false;

        const int on = touched(c, cur.uv, y);

        if (on < 0)
            return true;

        std::array<double, 4> held = y;

        if (!correct(
            c,
            held,
            on_value(on, y[on]),
            gap
        ))
            return false;

        if (closes(c, on) || in_reach(point(c, held)))
            y = held;

        return true;
    }

    /// Whether a surface turns back along a step on the way there, as where it folds.
    bool folds(const std::array<double, 4>& y, const xyz& p) const {

        const xyz d = p - cur.p;
        std::array<xyz, 2> last = {cur.p, cur.p};

        for (int k = 1; k < 8; ++k) {
            std::array<double, 4> x;

            for (int i = 0; i < 4; ++i)
                x[i] = std::lerp(cur.uv[i], y[i], k / 8.0);

            const std::array<xyz, 2> on = {
                c.a.nurbs().point(x[0], x[1]),
                c.b.nurbs().point(x[2], x[3])
            };

            for (int s = 0; s < 2; ++s)
                if ((on[s] - last[s]).dot(d) < -c.tol * d.length())
                    return true;

            last = on;
        }

        return false;
    }

    /// Find the direction after a step to y; false where the section turns too far.
    bool turn(const std::array<double, 4>& y, const xyz& chord, xyz& next) const {

        double at = 0.0;
        next = tangent(c, y, at);

        if (level(c, y, at)) {
            next = chord;

            return true;
        }

        if (next.dot(t) < 0)
            next = -next;

        return !(next.dot(t) < 0.98);
    }

    /// Step inside the bounds; true where the section ends.
    bool step_inside(std::array<double, 4> y) {

        if (!land(y)) {
            h *= 0.5;

            return false;
        }

        const xyz p = point(c, y);
        const xyz d = p - cur.p;
        const double len = d.length();

        if (!(len > 0) || d.dot(t) < 0.98 * len || folds(y, p)) {
            h *= 0.5;

            return false;
        }

        if (was_cut(y, p))
            return false;

        xyz next;

        if (!turn(y, d / len, next)) {
            h *= 0.5;

            return false;
        }

        if (closes_loop(y, p))
            return true;

        move_to({y, p}, next);
        end.last = d / len;
        const int k = touched(c, cur.uv, y);

        if (k >= 0 &&
            travel(
                c,
                cur.uv,
                k,
                y[k] - cur.uv[k]
            ) > bound_heading(c, k) * len) {
            end.stop = Stop::Exit;
            end.exit = k;

            return true;
        }

        if (next.dot(t) > 0.995)
            h = std::min(1.5 * h, c.hmax);

        return false;
    }

    /// Whether the section leaves over a bound at a narrow angle, though it may be back at y.
    bool leaves_slowly(const std::array<double, 4>& ahead, std::array<double, 4> y) const {

        const std::array<double, 4> held = y;
        const bool landed = land(y);
        const Node next{y, point(c, y)};

        if (landed && folds(y, next.p))
            return false;

        for (int i = 0; i < 4; ++i) {
            const double out = std::abs(ahead[i] - cur.uv[i]);
            const double back = std::abs(ahead[i] - y[i]);
            Node top;

            if (!(travel(
                c,
                cur.uv,
                i,
                ahead[i] - held[i]
            ) > c.tol))
                continue;

            if (!landed || (out < 2 * back &&
                !between_nodes(
                    c,
                    cur,
                    next,
                    0.5 * out / back,
                    top
                )))
                return true;
        }

        return false;
    }

    /// End a section that leaves over a bound at a narrow angle on it, or step there first.
    bool leave_over(const std::array<double, 4>& ahead) {

        const BoundCrossing at = crossing(c, cur.uv, ahead);

        if (at.f > 0.0)
            return step_to_bound(ahead, at);

        end.stop = Stop::Exit;
        end.exit = at.k;

        return true;
    }

    /// Try one step; true where the section ends.
    bool step() {

        const std::array<double, 4> ahead = predict(c, cur.uv, t * h);
        std::array<double, 4> guess = ahead;

        for (int i = 0; i < 4; ++i) {
            const bool out = guess[i] < bound(c, i, 0) || guess[i] > bound(c, i, 1);

            if (out &&
                travel(
                    c,
                    cur.uv,
                    i,
                    guess[i] - cur.uv[i]
                ) <= bound_heading(c, i) * h)
                guess[i] = std::clamp(guess[i], bound(c, i, 0), bound(c, i, 1));
        }

        const BoundCrossing at = crossing(c, cur.uv, guess);

        if (at.k >= 0)
            return step_to_bound(guess, at);

        if (guess != ahead && leaves_slowly(ahead, guess))
            return leave_over(ahead);

        return step_inside(guess);
    }
};

/// Walk from the last node along dir to a bound, to the start of a loop, or until stuck.
Walked walk(
    const Context& c,
    std::vector<Node>& nodes,
    const xyz& dir,
    const Node* loop
) {

    Walker walker{c, nodes, loop, dir, dir, c.h0, {Stop::Stuck, -1, dir}};

    while (nodes.size() < 20000) {
        walker.start_step();

        while (!walker.moved && walker.h >= c.hmin)
            if (walker.step())
                return walker.end;

        if (!walker.moved)
            return walker.end;
    }

    return walker.end;
}

// ═══════════════════════════════════════════════════════════════════════════
// Known lines
// ═══════════════════════════════════════════════════════════════════════════

/// The distance of a point from a segment.
double segment_gap(const xyz& p, const xyz& a, const xyz& b) {

    const xyz ab = b - a;
    const double l2 = ab.dot(ab);
    double f = 0.0;

    if (l2 > 0)
        f = std::clamp((p - a).dot(ab) / l2, 0.0, 1.0);

    return (a + ab * f - p).length();
}

/// A walked section.
struct MarchedLine {
    std::vector<Node> nodes; // Its nodes.
    mutable std::vector<std::optional<xyz>> mids{}; // Points halfway between nodes, once asked for.
    bool bridge = false; // Whether it runs from bound to bound.

    /// The length of the line.
    double length() const {

        double sum = 0.0;

        for (size_t i = 1; i < nodes.size(); ++i)
            sum += (nodes[i].p - nodes[i - 1].p).length();

        return sum;
    }

    /// The point halfway along a step.
    const xyz& mid(const Context& c, size_t i) const {

        if (mids.size() < nodes.size())
            mids.resize(nodes.size());

        if (!mids[i])
            mids[i] = midpoint(c, nodes[i - 1], nodes[i]).p;

        return *mids[i];
    }
};

/// Which points a line is asked for.
struct Nearness {
    double reach = infinity; // Length of the line the point is on, infinite for a lone point.
    bool own = false; // Whether it must be a point of the line itself, not of a branch nearby.
};

/// Whether a point lies on one step of a line, its bend measured by the point halfway.
bool on_step(
    const Context& c,
    const MarchedLine& line,
    size_t i,
    const xyz& p,
    const Nearness& to
) {

    const Node& from = line.nodes[i - 1];
    const Node& next = line.nodes[i];
    const xyz a = from.p;
    const xyz ab = next.p - a;
    const double length = ab.length();
    const double gap = segment_gap(p, a, next.p);
    const double near = 0.05 * std::min(length, to.reach) + std::min(2 * c.tol, 0.25 * to.reach);
    const bool close = gap <= 0.25 * length;

    if (gap <= near && !(to.own && close))
        return true;

    if (to.own && close && gap <= std::min(2 * c.tol, 0.25 * to.reach))
        return true;

    if (!close)
        return false;

    const xyz mid = line.mid(c, i);
    const double f = std::clamp((p - a).dot(ab) / (length * length), 0.0, 1.0);
    const double off = (a + ab * f + (mid - a - ab * 0.5) * (4 * f * (1 - f)) - p).length();

    if (!to.own)
        return off <= near;

    if (off <= std::min(2 * c.tol + 1e-3 * length, near))
        return true;

    if (!(std::min(gap, off) <= near))
        return false;

    Node at;

    if (between_nodes(
        c,
        from,
        next,
        f,
        at
    ))
        return (at.p - p).length() <= std::min(2 * c.tol, 0.25 * to.reach);

    return gap <= near;
}

/// Whether a point of the section lies on one of the known lines.
bool on_lines(
    const Context& c,
    const std::vector<MarchedLine>& lines,
    const xyz& p,
    const Nearness& to = {}
) {

    for (const MarchedLine& line : lines)
        for (size_t i = 1; i < line.nodes.size(); ++i)
            if (on_step(
                c,
                line,
                i,
                p,
                to
            ))
                return true;

    return false;
}

// ═══════════════════════════════════════════════════════════════════════════
// Bounds of the derivatives
// ═══════════════════════════════════════════════════════════════════════════

/// The control nets of a NURBS surface and of its derivatives, homogeneous.
struct ControlNets {
    std::array<int, 2> n{}; // Control points per direction.
    std::array<int, 2> p{}; // Degrees.
    std::array<std::vector<std::array<double, 4>>, 6> nets{}; // S, Su, Sv, Suu, Suv and Svv.

    /// The orders of derivation of a net.
    static std::array<int, 2> order(int k) {

        constexpr std::array<std::array<int, 2>, 6> orders = {
            {{0, 0}, {1, 0}, {0, 1}, {2, 0}, {1, 1}, {0, 2}}
        };

        return orders[k];
    }

    /// Take the control points of a surface and derive its nets.
    explicit ControlNets(const NurbsSurface& s)
        : n{s.cv_count(0), s.cv_count(1)},
        p{s.degree(0), s.degree(1)} {

        nets.fill(std::vector<std::array<double, 4>>(n[0] * n[1]));

        for (int i = 0; i < n[0]; ++i)
            for (int j = 0; j < n[1]; ++j) {
                const double* cv = s.m_cv.data() + i * s.m_cv_stride[0] + j * s.m_cv_stride[1];
                nets[0][i * n[1] + j] = {cv[0], cv[1], cv[2], 1.0};

                if (s.m_is_rat)
                    nets[0][i * n[1] + j][3] = cv[3];
            }

        for (int k = 1; k < 6; ++k)
            derive(s, k);
    }

    /// Make net k from net (k - 1) / 2 by a derivative in u or in v.
    void derive(const NurbsSurface& s, int k) {

        const std::array<int, 2> by = order(k);
        const std::vector<std::array<double, 4>>& from = nets[(k - 1) / 2];
        int d = 1;

        if (k == 1 || k == 3)
            d = 0;

        const int times = by[d] - 1;

        for (int i = 0; i < n[0] - by[0]; ++i)
            for (int j = 0; j < n[1] - by[1]; ++j) {
                const std::array<int, 2> at = {i, j};
                const double* knot = s.m_nurbsknot[d].data() + at[d];
                const double span = knot[p[d]] - knot[times];
                double f = 0.0;

                if (span > 0.0)
                    f = (p[d] - times) / span;

                const std::array<double, 4>& lo = from[i * n[1] + j];
                const std::array<double, 4>& hi = from[(i + 1 - d) * n[1] + j + d];

                for (int l = 0; l < 4; ++l)
                    nets[k][i * n[1] + j][l] = (hi[l] - lo[l]) * f;
            }
    }

    /// The control points of net k over the span that starts at (i0, j0).
    std::vector<std::array<double, 4>> over(int k, int i0, int j0) const {

        const std::array<int, 2> by = order(k);
        std::vector<std::array<double, 4>> found;

        for (int i = i0; i <= i0 + p[0] - by[0]; ++i)
            for (int j = j0; j <= j0 + p[1] - by[1]; ++j)
                found.push_back(nets[k][i * n[1] + j]);

        return found;
    }

    /// The bounds of |Su|, |Sv|, |Suu|, |Suv| and |Svv| over a span, by the quotient rule.
    std::array<double, 5> bounds(int i0, int j0) const {

        const std::vector<std::array<double, 4>> points = over(0, i0, j0);
        xyz o{};
        double least = infinity;
        double r = 0.0;

        for (const std::array<double, 4>& h : points) {
            o += xyz{h[0], h[1], h[2]} / (h[3] * (p[0] + 1) * (p[1] + 1));
            least = std::min(least, h[3]);
        }

        for (const std::array<double, 4>& h : points)
            r = std::max(r, (xyz{h[0], h[1], h[2]} / h[3] - o).length());

        std::array<double, 6> a{};
        std::array<double, 6> w{};

        for (int k = 1; k < 6; ++k)
            for (const std::array<double, 4>& h : over(k, i0, j0)) {
                a[k] = std::max(
                    a[k],
                    (xyz{h[0], h[1], h[2]} - o * h[3]).length() + r * std::abs(h[3])
                );
                w[k] = std::max(w[k], std::abs(h[3]));
            }

        std::array<double, 5> most{};
        most.fill(infinity);

        if (!(least > 0.0))
            return most;

        const double su = a[1] / least;
        const double sv = a[2] / least;
        most = {
            su,
            sv,
            (a[3] + 2.0 * w[1] * su) / least,
            (a[4] + w[1] * sv + w[2] * su) / least,
            (a[5] + 2.0 * w[2] * sv) / least
        };

        return most;
    }
};

/// The bounds of a side's derivatives per span, made when first asked for.
const Paces& paces(const Side& side) {

    Paces& out = side.paces;

    if (!out.most.empty())
        return out;

    const NurbsSurface& s = side.nurbs();
    const ControlNets nets(s);
    std::array<std::vector<int>, 2> spans;

    for (int d = 0; d < 2; ++d)
        for (int i = 0; i + nets.p[d] < nets.n[d]; ++i) {
            const double* knot = s.m_nurbsknot[d].data() + i + nets.p[d];

            if (!(knot[0] > knot[-1]))
                continue;

            if (spans[d].empty())
                out.knots[d].push_back(knot[-1]);

            out.knots[d].push_back(knot[0]);
            spans[d].push_back(i);
        }

    for (int i : spans[0])
        for (int j : spans[1])
            out.most.push_back(nets.bounds(i, j));

    return out;
}

// ═══════════════════════════════════════════════════════════════════════════
// Surfaces apart
// ═══════════════════════════════════════════════════════════════════════════

/// A piece of a patch, near a parallelogram about its middle.
struct Piece {
    std::array<double, 4> box{}; // Its box in u and v.
    xyz p{}; // Its middle.
    std::array<xyz, 2> d{}; // Half sides of the parallelogram.
    std::array<double, 2> bend{}; // How far it may lie off the parallelogram, per direction.
};

/// The bounds of the derivatives of an elementary surface over a box.
std::array<double, 5> elementary_paces(const Surface& f, const std::array<double, 4>& box) {

    const double r = std::abs(f.radius());
    const double q = std::abs(f.minor());
    const double s = std::sin(f.minor());
    const double rho = std::max(
        std::abs(f.radius() + box[2] * s),
        std::abs(f.radius() + box[3] * s)
    );

    switch (f.kind()) {
    case Surface::Kind::Plane:
        return {1, 1, 0, 0, 0};
    case Surface::Kind::Cylinder:
        return {r, 1, r, 0, 0};
    case Surface::Kind::Cone:
        return {rho, 1, rho, std::abs(s), 0};
    case Surface::Kind::Sphere:
        return {r, r, r, r, r};
    default:
        return {r + q, q, r + q, q, q};
    }
}

/// The bounds of the derivatives of a NURBS side over a box; smooth where that lies in one span.
std::array<double, 5> nurbs_paces(
    const Side& side,
    const std::array<double, 4>& box,
    bool& smooth
) {

    const Paces& own = paces(side);
    std::array<std::pair<size_t, size_t>, 2> over;
    smooth = true;

    for (int d = 0; d < 2; ++d) {
        const std::vector<double>& k = own.knots[d];
        const std::ptrdiff_t first = std::upper_bound(k.begin(), k.end(), box[2 * d]) - k.begin() -
            1;
        const std::ptrdiff_t last = std::lower_bound(k.begin(), k.end(), box[2 * d + 1]) -
            k.begin() - 1;
        const std::ptrdiff_t end = k.size() - 2;
        over[d].first = std::clamp<std::ptrdiff_t>(first, 0, end);
        over[d].second = std::clamp<std::ptrdiff_t>(last, over[d].first, end);
        smooth = smooth && over[d].first == over[d].second;
    }

    std::array<double, 5> most{};

    for (size_t a = over[0].first; a <= over[0].second; ++a)
        for (size_t b = over[1].first; b <= over[1].second; ++b)
            for (int k = 0; k < 5; ++k)
                most[k] = std::max(most[k], own.most[a * (own.knots[1].size() - 1) + b][k]);

    return most;
}

/// The piece of a side over a box.
Piece piece(const Side& side, const std::array<double, 4>& box) {

    const double hu = 0.5 * (box[1] - box[0]);
    const double hv = 0.5 * (box[3] - box[2]);
    std::array<double, 5> most{};
    std::array<xyz, 6> j{};
    bool smooth = true;

    if (side.elementary()) {
        most = elementary_paces(side.form, box);
        side.form.jet(
            box[0] + hu,
            box[2] + hv,
            1,
            j
        );
    } else {
        most = nurbs_paces(side, box, smooth);
        side.nurbs().jet(
            box[0] + hu,
            box[2] + hv,
            1,
            j
        );
    }

    const double twist = 0.5 * most[3] * hu * hv;
    const std::array<double, 2> bend = {
        0.5 * most[2] * hu * hu + twist,
        0.5 * most[4] * hv * hv + twist
    };
    const std::array<double, 2> ball = {most[0] * hu, most[1] * hv};

    if (smooth && bend[0] + bend[1] < 0.5 * (ball[0] + ball[1]))
        return {box, j[0], {j[2] * hu, j[1] * hv}, bend};

    return {box, j[0], {}, ball};
}

/// Two pieces not yet parted.
struct PiecePair {
    std::array<Piece, 2> pieces; // A piece of either side.
    xyz axis{}; // Direction that parts them best.
    double gap = -infinity; // Gap along it, negative where they overlap.
};

/// A place to halve a pair of pieces.
struct Halving {
    int s = 0; // Side of the piece to halve.
    int d = 0; // Direction to halve it in.
    double size = 0.0; // Size of both pieces.
};

/// Parts two patches by halving their pieces.
struct Separation {
    const Context& c; // The pair.
    double clear = 0.0; // Distance the patches must keep.
    std::vector<PiecePair> open{}; // Pairs of pieces left to part.

    /// Keep a pair of pieces unless it is parted between their middles or across one of them.
    void meet(const std::array<Piece, 2>& pieces) {

        const Piece& a = pieces[0];
        const Piece& b = pieces[1];
        const xyz middle = b.p - a.p;
        PiecePair pair{pieces};

        for (const xyz& n : {middle, a.d[0].cross(a.d[1]), b.d[0].cross(b.d[1])}) {
            const double l = std::sqrt(n.length_squared());

            if (!(l > 0.0))
                continue;

            const double reach = std::abs(n.dot(a.d[0])) + std::abs(n.dot(a.d[1])) +
                std::abs(n.dot(b.d[0])) + std::abs(n.dot(b.d[1]));
            const double gap = (std::abs(n.dot(middle)) - reach) / l - a.bend[0] - a.bend[1] -
                b.bend[0] - b.bend[1];

            if (gap > clear)
                return;

            if (gap > pair.gap) {
                pair.gap = gap;
                pair.axis = n / l;
            }
        }

        open.push_back(pair);
    }

    /// Where a pair reaches farthest along its axis.
    static Halving farthest(const PiecePair& pair) {

        Halving at;
        double most = 0.0;

        for (int i = 0; i < 4; ++i) {
            const Piece& own = pair.pieces[i / 2];
            const double length = std::sqrt(own.d[i % 2].length_squared());
            const double reach = std::abs(pair.axis.dot(own.d[i % 2])) + own.bend[i % 2] +
                0.1 * length;
            at.size += length + own.bend[i % 2];

            if (reach > most) {
                most = reach;
                at.s = i / 2;
                at.d = i % 2;
            }
        }

        return at;
    }

    /// The knot of a side nearest the middle of a range, else the middle.
    double cut_between(
        int s,
        int d,
        double lo,
        double hi
    ) const {

        const double middle = 0.5 * (lo + hi);
        double cut = lo;

        for (double knot : side_of(c, 2 * s).paces.knots[d])
            if (knot > lo && knot < hi && std::abs(knot - middle) < std::abs(cut - middle))
                cut = knot;

        if (cut == lo)
            return middle;

        return cut;
    }

    /// Halve a piece of a pair, the nearer half to be looked at first.
    void halve(const PiecePair& pair, const Halving& at) {

        const std::array<double, 4> box = pair.pieces[at.s].box;
        const double cut = cut_between(
            at.s,
            at.d,
            box[2 * at.d],
            box[2 * at.d + 1]
        );
        const size_t before = open.size();

        for (int half = 0; half < 2; ++half) {
            std::array<Piece, 2> pieces = pair.pieces;
            std::array<double, 4> part = box;
            part[2 * at.d + 1 - half] = cut;
            pieces[at.s] = piece(side_of(c, 2 * at.s), part);
            meet(pieces);
        }

        if (open.size() == before + 2 && open[before].gap < open[before + 1].gap)
            std::swap(open[before], open[before + 1]);
    }
};

/// Whether two patches surely stay farther apart than clear, within a budget of halvings.
bool apart(
    const Context& c,
    const std::array<double, 4>& box_a,
    const std::array<double, 4>& box_b,
    double clear,
    int budget
) {

    Separation separation{c, clear};
    separation.meet({piece(c.a, box_a), piece(c.b, box_b)});

    for (int left = budget; !separation.open.empty(); --left) {
        const PiecePair pair = separation.open.back();
        separation.open.pop_back();
        const Halving at = Separation::farthest(pair);

        if (left <= 0 || !(at.size > std::max(4.0 * clear, 1e-3 * c.size)) ||
            !std::isfinite(at.size))
            return false;

        separation.halve(pair, at);
    }

    return true;
}

/// The halvings apart may take over two whole faces: more where knots cut them into many spans.
int parting_budget(const NurbsSurface& a, const NurbsSurface& b) {

    const double spans_a = static_cast<double>(a.span_count(0)) * a.span_count(1);
    const double spans_b = static_cast<double>(b.span_count(0)) * b.span_count(1);

    return static_cast<int>(std::clamp(8.0 * spans_a * spans_b, 6400.0, 262144.0));
}

// ═══════════════════════════════════════════════════════════════════════════
// Seeds
// ═══════════════════════════════════════════════════════════════════════════

/// A point both surfaces meet at, to walk from.
struct Seed {
    Node node; // The point.
    double sine = 0.0; // Sine of the angle between the surfaces.
};

/// Whether the surfaces cross at a wider angle at one seed than at another.
bool steeper(const Seed& l, const Seed& r) {
    return l.sine > r.sine;
}

/// The i-th of n + 1 even parameters of a side in one direction.
double grid_line(
    const Side& side,
    int d,
    int i,
    int n
) {
    return side.box[2 * d] + i * (side.box[2 * d + 1] - side.box[2 * d]) / n;
}

/// The length of a cell across the middle of a side, over n cells.
double cell_length(const Side& side, int d, int n) {

    const NurbsSurface& s = side.nurbs();
    std::array<double, 2> at{0.5 * (side.box[0] + side.box[1]), 0.5 * (side.box[2] + side.box[3])};
    double size = 0.0;

    for (int i = 0; i <= 8; ++i) {
        const xyz before = s.point(at[0], at[1]);
        at[d] = grid_line(
            side,
            d,
            i,
            8
        );

        if (i)
            size += (s.point(at[0], at[1]) - before).length() / n;
    }

    return size;
}

/// The cells of a side per direction, none much longer than wide.
std::array<int, 2> cell_counts(const Side& side) {

    const NurbsSurface& s = side.nurbs();
    std::array<int, 2> n{};
    std::array<double, 2> size{};

    for (int d = 0; d < 2; ++d) {
        int cap = 128;

        if (s.span_count(1 - d) > 16)
            cap = 32;

        n[d] = std::max(std::clamp(2 * s.span_count(d) + 4, 6, 16), std::min(s.span_count(d), cap));
        size[d] = cell_length(side, d, n[d]);
    }

    for (int d = 0; d < 2; ++d)
        if (size[d] > 4 * size[1 - d] && size[1 - d] > 0) {
            const int wanted = static_cast<int>(std::ceil(n[d] * size[d] / (4 * size[1 - d])));
            n[d] = std::max(n[d], std::min(64, wanted));
        }

    return n;
}

/// The ungrown bounding box of nine sampled points of a cell.
std::array<double, 6> raw_cell_box(const NurbsSurface& s, const std::array<double, 4>& cell) {

    std::array<double, 6> box = {infinity, -infinity, infinity, -infinity, infinity, -infinity};

    for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b) {
            const xyz p = s.point(
                cell[0] + 0.5 * a * (cell[1] - cell[0]),
                cell[2] + 0.5 * b * (cell[3] - cell[2])
            );

            for (int k = 0; k < 3; ++k) {
                box[2 * k] = std::min(box[2 * k], p[k]);
                box[2 * k + 1] = std::max(box[2 * k + 1], p[k]);
            }
        }

    return box;
}

/// Build or reuse the ungrown seed cells and centres of a side.
const Grid& seed_cells(const Side& side) {

    if (side.cells_made)
        return side.cells;

    side.cells_made = true;
    Grid& g = side.cells;
    g.n = cell_counts(side);

    for (int i = 0; i < g.n[0]; ++i)
        for (int j = 0; j < g.n[1]; ++j) {
            const std::array<double, 4> cell = {
                grid_line(
                    side,
                    0,
                    i,
                    g.n[0]
                ),
                grid_line(
                    side,
                    0,
                    i + 1,
                    g.n[0]
                ),
                grid_line(
                    side,
                    1,
                    j,
                    g.n[1]
                ),
                grid_line(
                    side,
                    1,
                    j + 1,
                    g.n[1]
                )
            };
            g.boxes.push_back(raw_cell_box(side.nurbs(), cell));
            g.centres.push_back({0.5 * (cell[0] + cell[1]), 0.5 * (cell[2] + cell[3])});
        }

    return g;
}

/// The grid of a side with each cell box grown by a quarter of its diagonal and tol.
Grid make_grid(const Side& side, double tol) {

    Grid g = seed_cells(side);

    for (std::array<double, 6>& box : g.boxes) {
        const double grow = 0.25 * box_diagonal(box) + tol;

        for (int k = 0; k < 3; ++k) {
            box[2 * k] -= grow;
            box[2 * k + 1] += grow;
        }
    }

    return g;
}

/// The cells of a grid whose boxes hold a point, the nearest first.
std::vector<int> cells_near(const Grid& g, const xyz& p) {

    std::vector<std::pair<double, int>> cells;

    for (size_t i = 0; i < g.boxes.size(); ++i) {
        const std::array<double, 6>& b = g.boxes[i];
        double d2 = 0.0;
        bool inside = true;

        for (int k = 0; k < 3; ++k) {
            inside = inside && b[2 * k] <= p[k] && p[k] <= b[2 * k + 1];
            const double m = p[k] - 0.5 * (b[2 * k] + b[2 * k + 1]);
            d2 += m * m;
        }

        if (inside)
            cells.push_back({d2, static_cast<int>(i)});
    }

    std::sort(cells.begin(), cells.end());
    std::vector<int> ids;

    for (const std::pair<double, int>& cell : cells)
        ids.push_back(cell.second);

    return ids;
}

/// Finds points both surfaces meet at from a grid of each.
struct Seeder {
    const Context& c; // The pair.
    std::array<Grid, 2> grids; // Grid of either side.
    std::vector<Seed> found{}; // Seeds found.

    /// Whether a cell is one tried or next to one.
    static bool beside_tried(const std::vector<int>& tried, int cell, int n) {

        for (int t : tried)
            if (std::abs(cell / n - t / n) <= 1 && std::abs(cell % n - t % n) <= 1)
                return true;

        return false;
    }

    /// Whether a seed is known at a point.
    bool known(const xyz& p) const {

        for (const Seed& seed : found)
            if ((seed.node.p - p).length() <= 1e-9 * c.size)
                return true;

        return false;
    }

    /// Look for a seed from parameters of side s; false where no cell opposite holds the point.
    bool attempt(int s, const std::array<double, 2>& own, const Constraint& con) {

        const Grid& g = grids[1 - s];
        std::vector<int> tried;

        for (int cell : cells_near(g, side_of(c, 2 * s).nurbs().point(own[0], own[1]))) {
            if (beside_tried(tried, cell, g.n[1]))
                continue;

            tried.push_back(cell);
            const std::array<double, 2>& other = g.centres[cell];
            std::array<double, 4> x{own[0], own[1], other[0], other[1]};

            if (s)
                x = {other[0], other[1], own[0], own[1]};

            double gap = 0.0;

            if (!correct(
                c,
                x,
                con,
                gap,
                true
            ))
                continue;

            if (con.k >= 0 && (con.value == bound(c, con.k, 0) || con.value == bound(c, con.k, 1)))
                snap_corner(
                    c,
                    con.k,
                    x,
                    gap
                );

            const xyz p = point(c, x);

            if (known(p))
                break;

            double sine = 0.0;
            tangent(c, x, sine);
            found.push_back({{x, p}, sine});
            break;
        }

        return !tried.empty();
    }

    /// Whether a grid line of side s stays clear of the other side.
    bool line_apart(int s, int d, const std::array<double, 2>& own) const {

        const Side& side = side_of(c, 2 * s);
        double value = own[d];

        if (side.elementary())
            value = side.true_uv(own[0], own[1])[d];

        std::array<std::array<double, 4>, 2> boxes = {c.a.box, c.b.box};
        boxes[s][2 * d] = value;
        boxes[s][2 * d + 1] = value;

        return apart(
            c,
            boxes[0],
            boxes[1],
            3.0 * c.tol + 1e-9 * c.size,
            4 * grids[s].n[1 - d]
        );
    }

    /// Look for seeds along one grid line of side s, at its ends too where those cells miss.
    void search_line(int s, int d, int i) {

        const Side& side = side_of(c, 2 * s);
        std::array<double, 2> own{side.box[0], side.box[2]};
        own[d] = grid_line(
            side,
            d,
            i,
            grids[s].n[d]
        );

        if (line_apart(s, d, own))
            return;

        const Constraint con = on_value(2 * s + d, own[d]);
        const int last = grids[s].n[1 - d] - 1;

        for (int j = 0; j <= last; ++j) {
            own[1 - d] = grid_line(
                side,
                1 - d,
                j,
                last + 1
            ) +
                0.5 * (side.box[3 - 2 * d] - side.box[2 - 2 * d]) / (last + 1);

            if (attempt(s, own, con) || (j > 0 && j < last))
                continue;

            own[1 - d] = side.box[2 - 2 * d + (j > 0)];
            attempt(s, own, con);
        }
    }
};

/// Seeds from the cell centres and the grid lines of both sides, the steepest crossing first.
std::vector<Seed> seeds(const Context& c) {

    Seeder seeder{c, {make_grid(c.a, c.tol), make_grid(c.b, c.tol)}};

    for (int s = 0; s < 2; ++s) {
        for (const std::array<double, 2>& centre : seeder.grids[s].centres)
            seeder.attempt(s, centre, {});

        for (int d = 0; d < 2; ++d)
            for (int i = 0; i <= seeder.grids[s].n[d]; ++i)
                seeder.search_line(s, d, i);
    }

    std::stable_sort(seeder.found.begin(), seeder.found.end(), steeper);

    return seeder.found;
}

// ═══════════════════════════════════════════════════════════════════════════
// Curves and their tolerance
// ═══════════════════════════════════════════════════════════════════════════

/// The number of control points of a curve, or as many as a conic is worth.
int point_count(const laika_cpp::Curve& c) {

    if (c.kind() == laika_cpp::Curve::Kind::Line)
        return 2;

    if (c.kind() == laika_cpp::Curve::Kind::Nurbs)
        return c.nurbs().cv_count();

    return 9;
}

/// The largest distance found between a curve and a surface along its pcurve.
struct Deviation {
    const laika_cpp::Curve& curve; // Curve in space.
    const Curve2d& on; // Its pcurve.
    const Side& side; // Side of the surface.
    double t0 = 0.0; // Start of the curve.
    double t1 = 0.0; // End of the curve.
    double p0 = 0.0; // Start of the pcurve.
    double p1 = 0.0; // End of the pcurve.
    double worst = -1.0; // Largest distance found.
    double lo = 0.0; // Start of the range around it.
    double hi = 0.0; // End of the range around it.

    /// Take a curve, its pcurve and its side.
    Deviation(const laika_cpp::Curve& c3d, const Curve2d& pcurve, const Side& s)
        : curve(c3d),
        on(pcurve),
        side(s) {

        t0 = curve.domain().first;
        t1 = curve.domain().second;
        p0 = on.domain().first;
        p1 = on.domain().second;
        lo = t0;
        hi = t1;
    }

    /// The distance at a parameter of the curve.
    double gap(double t) const {

        const xyz uv = on.point(p0 + (t - t0) / (t1 - t0) * (p1 - p0));

        if (side.analytic)
            return curve.point(t).distance(side.form.point(uv[0], uv[1]));

        return curve.point(t).distance(xyz(side.full_nurbs().point_at(uv[0], uv[1])));
    }

    /// Look at a parameter, with the range around it to refine in.
    void probe(double t, double a, double b) {

        const double d = gap(t);

        if (!(d > worst))
            return;

        worst = d;
        lo = std::max(t0, a);
        hi = std::min(t1, b);
    }

    /// Look at every span of a curve that runs from s0 to s1.
    void probe_spans(const laika_cpp::Curve& c, double s0, double s1) {

        if (c.kind() != laika_cpp::Curve::Kind::Nurbs || s1 == s0)
            return;

        const std::vector<double> knots = c.nurbs().get_span_vector();

        for (size_t k = 0; k + 1 < knots.size(); ++k) {
            const double a = t0 + (knots[k] - s0) / (s1 - s0) * (t1 - t0);
            const double b = t0 + (knots[k + 1] - s0) / (s1 - s0) * (t1 - t0);
            const double left = std::max(t0, std::min(a, b));
            const double right = std::min(t1, std::max(a, b));

            if (right <= left)
                continue;

            for (double q : {0.25, 0.5, 0.75})
                probe(left + (right - left) * q, left, right);

            probe(right, left, right);
        }
    }

    /// The largest distance, by even samples, every span and golden section.
    double measure() {

        int points = point_count(curve);

        if (curve.kind() != laika_cpp::Curve::Kind::Nurbs)
            points = std::max(points, point_count(on));

        const int n = std::clamp(16 * points, 64, 2048);
        const double h = (t1 - t0) / n;

        for (int i = 0; i <= n; ++i) {
            const double t = t0 + (t1 - t0) * i / n;
            probe(t, t - h, t + h);
        }

        probe_spans(curve, t0, t1);
        probe_spans(on, p0, p1);

        for (int it = 0; it < 40; ++it) {
            const double m1 = hi - golden * (hi - lo);
            const double m2 = lo + golden * (hi - lo);

            if (gap(m1) > gap(m2))
                hi = m2;
            else
                lo = m1;
        }

        return std::max(worst, gap(0.5 * (lo + hi)));
    }
};

/// Grow a section's tolerance to its deviation from both surfaces, with a small margin.
void grow_tolerance(const Context& c, Curve& curve) {

    curve.tolerance = std::max(
        curve.tolerance,
        (1.0 + 1e-5) * Deviation(curve.curve, curve.pcurve_a, c.a).measure()
    );
    curve.tolerance = std::max(
        curve.tolerance,
        (1.0 + 1e-5) * Deviation(curve.curve, curve.pcurve_b, c.b).measure()
    );
}

/// The section of a curve and its pcurves, its tolerance measured.
Curve make_curve(
    const Context& c,
    const laika_cpp::Curve& c3d,
    const Curve2d& on_a,
    const Curve2d& on_b
) {

    Curve curve{c3d, on_a, on_b, c.eps, false};
    grow_tolerance(c, curve);
    const laika_cpp::Point start = curve.curve.point_at(curve.curve.domain().first);
    const laika_cpp::Point end = curve.curve.point_at(curve.curve.domain().second);
    curve.closed = start.distance(end) <= std::max(curve.tolerance, 1e-7);

    return curve;
}

/// Trim a section and its pcurves to a range; false where one refuses.
bool trim(Curve& curve, double t0, double t1) {
    return curve.curve.set_domain(t0, t1) && curve.pcurve_a.set_domain(t0, t1) &&
        curve.pcurve_b.set_domain(t0, t1);
}

// ═══════════════════════════════════════════════════════════════════════════
// Two planes
// ═══════════════════════════════════════════════════════════════════════════

/// A plane o + u U + v V.
struct Plane3 {
    xyz o; // Point at the parameters 0, 0.
    xyz u; // Derivative in u.
    xyz v; // Derivative in v.
    xyz n; // Unit normal.
};

/// One planar face of a pair.
struct PlaneFace {
    std::array<double, 4> box{}; // Box of the face in u and v.
    bool analytic = false; // Whether the surface is analytic.
    Plane3 plane{}; // The plane.
    double tolerance = 0.0; // Tolerance of the face.
};

/// The plane of an analytic surface; false where it is none.
bool analytic_plane(const Surface& form, Plane3& plane) {

    if (form.kind() != Surface::Kind::Plane)
        return false;

    plane.o = xyz(form.origin());
    plane.u = xyz(form.x());
    plane.v = xyz(form.y());
    plane.n = unit(plane.u.cross(plane.v));

    return plane.n.length() > 0;
}

/// Whether a NURBS surface is a patch of one span with equal weights.
bool one_flat_span(const NurbsSurface& s) {

    if (s.degree(0) != 1 || s.degree(1) != 1 || s.cv_count(0) != 2 || s.cv_count(1) != 2)
        return false;

    const double w = s.weight(0, 0);

    return !s.is_rational() || (w == s.weight(1, 0) && w == s.weight(0, 1) && w == s.weight(1, 1));
}

/// The plane of a side whose parameters are linear on it; false where it has none.
bool affine_plane(const Side& side, Plane3& plane) {

    if (side.analytic)
        return analytic_plane(side.form, plane);

    const NurbsSurface& s = side.nurbs();

    if (side.implicit.kind != 1 || !one_flat_span(s))
        return false;

    const std::pair<double, double> u = s.domain(0);
    const std::pair<double, double> v = s.domain(1);
    const xyz p00 = s.point(u.first, v.first);
    const xyz p10 = s.point(u.second, v.first);
    const xyz p01 = s.point(u.first, v.second);
    const xyz p11 = s.point(u.second, v.second);
    plane.u = (p10 - p00) / (u.second - u.first);
    plane.v = (p01 - p00) / (v.second - v.first);
    plane.o = p00 - plane.u * u.first - plane.v * v.first;
    plane.n = unit(plane.u.cross(plane.v));
    const double skew = (p11 - p10 - p01 + p00).length();

    return plane.n.length() > 0 && skew <= 1e-12 * ((p10 - p00).length() + (p01 - p00).length());
}

/// The parameters of a direction in a plane.
std::array<double, 2> plane_uv(const Plane3& plane, const xyz& d) {
    return Metric(plane.u, plane.v).step(plane.u.dot(d), plane.v.dot(d));
}

/// The line between two points over a range, as a line or as a NURBS of degree one.
laika_cpp::Curve line_between(
    const laika_cpp::Point& p,
    const laika_cpp::Point& q,
    const std::array<double, 2>& range,
    bool exact
) {

    if (exact)
        return laika_cpp::Curve::line(
            p + (p - q) * (range[0] / (range[1] - range[0])),
            q - p,
            range[0],
            range[1]
        );

    NurbsCurve curve = NurbsCurve::create(false, 1, {p, q});
    curve.set_domain(range[0], range[1]);

    return laika_cpp::Curve(curve);
}

/// A line in the parameters of a plane.
struct LineInPlane {
    std::array<double, 2> origin{}; // Point of the line.
    std::array<double, 2> dir{}; // Direction of the line.

    /// The point at a parameter.
    laika_cpp::Point at(double t) const {
        return laika_cpp::Point(origin[0] + t * dir[0], origin[1] + t * dir[1], 0);
    }

    /// The pcurve over a range.
    laika_cpp::Curve over(const std::array<double, 2>& range, bool exact) const {
        return line_between(
            at(range[0]),
            at(range[1]),
            range,
            exact
        );
    }
};

/// Find the range of a line within a face's box; false where that is no more than tol.
bool line_range(
    const PlaneFace& face,
    const LineInPlane& line,
    double tol,
    std::array<double, 2>& range
) {

    const std::array<double, 4>& box = face.box;
    const Plane3& plane = face.plane;
    const xyz along = plane.u * line.dir[0] + plane.v * line.dir[1];
    const xyz across = plane.n.cross(along);
    const double a = plane.u.dot(across);
    const double b = plane.v.dot(across);
    const std::array<std::array<double, 2>, 4> corners = {
        {{box[0], box[2]}, {box[0], box[3]}, {box[1], box[3]}, {box[1], box[2]}}
    };
    std::array<double, 5> gap{};
    std::array<double, 5> at{};

    for (int i = 0; i < 5; ++i) {
        const double du = corners[i % 4][0] - line.origin[0];
        const double dv = corners[i % 4][1] - line.origin[1];
        gap[i] = a * du + b * dv;
        at[i] = (plane.u * du + plane.v * dv).dot(along);
    }

    std::array<double, 2> par{};
    int n = 0;

    for (int i = 0; i < 4 && n < 2; ++i) {
        const bool on1 = std::abs(gap[i]) <= tol;
        const bool on2 = std::abs(gap[i + 1]) <= tol;

        if (i && on1)
            continue;

        if (on1 && on2) {
            par = {at[i], at[i + 1]};
            n = 2;
        } else if (on1 || on2 || (gap[i] < 0) != (gap[i + 1] < 0)) {
            par[n] = (corners[i][i % 2] - line.origin[i % 2]) / line.dir[i % 2];
            ++n;
        }
    }

    range = {std::min(par[0], par[1]), std::max(par[0], par[1])};

    return n == 2 && range[1] - range[0] > tol;
}

/// How far along two planar faces their section may lie, given the sine and cosine between them.
double tangential_tolerance(
    double sine,
    double cosine,
    double tol_a,
    double tol_b
) {

    const double angle = std::atan2(sine, std::abs(cosine));
    double along = tol_b;

    if (!(angle > 0.5 * std::numbers::pi - 1e-12))
        along = tol_a / std::tan(angle) + tol_b / std::sin(angle);

    return std::hypot(along, tol_a);
}

/// The line through a point over a range.
laika_cpp::Curve shared_line(
    const xyz& origin,
    const xyz& dir,
    const std::array<double, 2>& range,
    bool exact
) {

    const laika_cpp::Point start(origin + dir * range[0]);
    const laika_cpp::Point end(origin + dir * range[1]);

    return line_between(
        start,
        end,
        range,
        exact
    );
}

/// The point of the line two planes share that is nearest to a point.
xyz nearest_shared(const Plane3& pa, const Plane3& pb, const xyz& ref) {

    const double cosine = pa.n.dot(pb.n);
    const double h1 = pa.n.dot(pa.o - ref);
    const double h2 = pb.n.dot(pb.o - ref);
    const double det = 1.0 - cosine * cosine;

    return ref + pa.n * ((h1 - h2 * cosine) / det) + pb.n * ((h2 - h1 * cosine) / det);
}

/// The middle of the box of a planar face.
xyz box_middle(const PlaneFace& face) {

    const Plane3& plane = face.plane;

    return plane.o + plane.u * (0.5 * (face.box[0] + face.box[1])) +
        plane.v * (0.5 * (face.box[2] + face.box[3]));
}

/// Intersect two planar faces: one domain, a line over both boxes, or nothing.
void perform_planes(const PlaneFace& a, const PlaneFace& b, Result& result) {

    const Plane3& pa = a.plane;
    const Plane3& pb = b.plane;
    const double tol = a.tolerance + b.tolerance;
    const xyz cross = pa.n.cross(pb.n);

    if (cross.length() <= 1e-8) {
        result.same_domain = std::abs((pb.o - pa.o).dot(pa.n)) <= tol;

        return;
    }

    const xyz dir = unit(cross);
    const xyz origin = nearest_shared(pa, pb, box_middle(a));
    const LineInPlane on_a{plane_uv(pa, origin - pa.o), plane_uv(pa, dir)};
    const LineInPlane on_b{plane_uv(pb, origin - pb.o), plane_uv(pb, dir)};
    std::array<double, 2> in_a{};
    std::array<double, 2> in_b{};

    if (!line_range(
        a,
        on_a,
        tol,
        in_a
    ) ||
        !line_range(
            b,
            on_b,
            tol,
            in_b
        ))
        return;

    const std::array<double, 2> range = {std::max(in_a[0], in_b[0]), std::min(in_a[1], in_b[1])};

    if (range[1] - range[0] <= tol)
        return;

    Curve curve;
    curve.curve = shared_line(
        origin,
        dir,
        range,
        a.analytic && b.analytic
    );
    curve.pcurve_a = on_a.over(range, a.analytic);
    curve.pcurve_b = on_b.over(range, b.analytic);
    curve.tolerance = std::max(a.tolerance, b.tolerance);
    curve.tangential = tangential_tolerance(
        cross.length(),
        pa.n.dot(pb.n),
        a.tolerance,
        b.tolerance
    );
    result.curves.push_back(std::move(curve));
    result.certified = true;
}

// ═══════════════════════════════════════════════════════════════════════════
// Curves through walked points
// ═══════════════════════════════════════════════════════════════════════════

/// Fits a section and its pcurves through walked points, more of them where the fit is poor.
struct LineFit {
    const Context& c; // The pair.
    std::vector<Node> kept{}; // Points fitted.
    std::vector<double> t{}; // Their parameters, by chord length.
    NurbsCurve c3d{}; // Section.
    NurbsCurve on_a{}; // Pcurve on the first side.
    NurbsCurve on_b{}; // Pcurve on the second side.

    /// Fit the curves through points; false where one is not valid.
    bool interpolate(const std::vector<Node>& nodes) {

        std::vector<laika_cpp::Point> p3;
        std::vector<laika_cpp::Point> pa;
        std::vector<laika_cpp::Point> pb;
        t = {0.0};

        for (size_t i = 0; i < nodes.size(); ++i) {
            const std::array<double, 4>& x = nodes[i].uv;

            if (i)
                t.push_back(t.back() + (nodes[i].p - nodes[i - 1].p).length());

            p3.push_back(laika_cpp::Point(nodes[i].p));
            pa.push_back(c.a.true_uv(x[0], x[1]));
            pb.push_back(c.b.true_uv(x[2], x[3]));
        }

        c3d = NurbsCurve::create_interpolated(p3, t);
        on_a = NurbsCurve::create_interpolated(pa, t);
        on_b = NurbsCurve::create_interpolated(pb, t);

        return c3d.is_valid() && on_a.is_valid() && on_b.is_valid();
    }

    /// Whether a point lies off the section beside a next one that lies on it.
    bool off(const Node& node, const Node& next) const {
        return half_gap(c, node.uv) > 1e3 * c.eps && met(c, next.uv) &&
            (next.p - node.p).length() <= c.tol;
    }

    /// The longest step between points.
    static double longest_step(const std::vector<Node>& nodes) {

        double longest = 0.0;

        for (size_t i = 1; i < nodes.size(); ++i)
            longest = std::max(longest, (nodes[i].p - nodes[i - 1].p).length());

        return longest;
    }

    /// Take the walked points an interpolation can tell apart; false where they make no curve.
    bool take(const std::vector<Node>& nodes) {

        const double least = std::max(1e-9 * c.size, 4e-8 * longest_step(nodes));
        size_t from = 0;
        size_t to = nodes.size();

        if (to > 2 && off(nodes[0], nodes[1]))
            ++from;

        if (to - from > 2 && off(nodes[to - 1], nodes[to - 2]))
            --to;

        kept = {nodes[from]};

        for (size_t i = from + 1; i < to; ++i) {
            const bool last = i + 1 == to;
            const bool apart = (nodes[i].p - kept.back().p).length() > least;

            if (last || (apart && !off(nodes[i], nodes[i - 1]) && !off(nodes[i], nodes[i + 1])))
                kept.push_back(nodes[i]);
        }

        if (kept.size() < 2 ||
            ((kept.back().p - kept.front().p).length() <= least && kept.size() < 4))
            return false;

        if ((kept[kept.size() - 1].p - kept[kept.size() - 2].p).length() <= least)
            kept.erase(kept.end() - 2);

        while (kept.size() < 5) {
            std::vector<Node> more = {kept.front()};

            for (size_t i = 1; i < kept.size(); ++i) {
                more.push_back(midpoint(c, kept[i - 1], kept[i]));
                more.push_back(kept[i]);
            }

            kept = std::move(more);
        }

        return true;
    }

    /// The larger half gap at the ends of a step.
    double gap_at_ends(size_t i) const {
        return std::max(half_gap(c, kept[i - 1].uv), half_gap(c, kept[i].uv));
    }

    /// The larger distance of the fitted curve from the surfaces at a parameter.
    double off_surfaces(double at) const {

        const laika_cpp::Point p = c3d.point_at(at);

        return std::max(
            p.distance(c.a.at(on_a.point_at(at))),
            p.distance(c.b.at(on_b.point_at(at)))
        );
    }

    /// Add points where the middle of a step leaves the surfaces; false where a fit fails.
    bool refine(double target) {

        for (int round = 0; round < 8; ++round) {
            std::vector<Node> more = {kept.front()};

            for (size_t i = 1; i < kept.size(); ++i) {
                const double limit = target + gap_at_ends(i);
                Node mid;

                if (kept.size() + more.size() < 8000 &&
                    off_surfaces(0.5 * (t[i - 1] + t[i])) > limit)
                    if (between_nodes(
                        c,
                        kept[i - 1],
                        kept[i],
                        0.5,
                        mid
                    ))
                        more.push_back(mid);

                more.push_back(kept[i]);
            }

            if (more.size() == kept.size())
                return true;

            kept = std::move(more);

            if (!interpolate(kept))
                return false;
        }

        return true;
    }

    /// Which steps are the up to eight worst that miss the surfaces.
    std::vector<bool> worst_steps(double target, double tolerance) const {

        std::vector<std::pair<double, size_t>> bad;

        for (size_t i = 1; i < kept.size(); ++i) {
            double worst = 0.0;

            for (double f : {0.25, 0.5, 0.75})
                worst = std::max(worst, off_surfaces(t[i - 1] + f * (t[i] - t[i - 1])));

            if (worst > std::max(target + gap_at_ends(i), 0.2 * tolerance))
                bad.push_back({worst, i});
        }

        if (bad.size() > 8) {
            std::partial_sort(
                bad.begin(),
                bad.begin() + 8,
                bad.end(),
                farther
            );
            bad.resize(8);
        }

        std::vector<bool> chosen(kept.size(), false);

        for (const std::pair<double, size_t>& step : bad)
            chosen[step.second] = true;

        return chosen;
    }

    /// Whether one step misses the surfaces by more than another.
    static bool farther(const std::pair<double, size_t>& a, const std::pair<double, size_t>& b) {
        return a.first > b.first;
    }

    /// Halve the worst steps and fit again; false where none is left or the fit fails.
    bool halve_worst(double target, double tolerance) {

        const std::vector<bool> chosen = worst_steps(target, tolerance);
        const double least = 1e-11 * c.size;
        std::vector<Node> more = {kept.front()};

        for (size_t i = 1; i < kept.size(); ++i) {
            Node mid;

            if (chosen[i] && kept.size() + more.size() < 8000 &&
                between_nodes(
                    c,
                    kept[i - 1],
                    kept[i],
                    0.5,
                    mid
                ))
                if ((mid.p - kept[i - 1].p).length() > least &&
                    (kept[i].p - mid.p).length() > least)
                    more.push_back(mid);

            more.push_back(kept[i]);
        }

        if (more.size() == kept.size() || !interpolate(more))
            return false;

        kept = std::move(more);

        return true;
    }
};

/// Fit a section through the points of a walk; false where they make none.
bool line_curve(const Context& c, const std::vector<Node>& nodes, Curve& out) {

    LineFit fit{c};

    if (!fit.take(nodes))
        return false;

    const double target = std::min(0.1 * c.tol, 1e-7 * std::max(1.0, c.size));

    if (!fit.interpolate(fit.kept) || !fit.refine(target))
        return false;

    out = make_curve(
        c,
        fit.c3d,
        fit.on_a,
        fit.on_b
    );

    if (c.a.implicit.kind != 1 && c.b.implicit.kind != 1)
        return true;

    for (int round = 0; round < 12 && out.tolerance > std::max(10.0 * c.tol, 1e-5); ++round) {
        if (!fit.halve_worst(target, out.tolerance))
            break;

        Curve better = make_curve(
            c,
            fit.c3d,
            fit.on_a,
            fit.on_b
        );

        if (better.tolerance < out.tolerance)
            out = std::move(better);
    }

    return true;
}

/// Whether parameters lie on a non-closed bound of either surface.
bool on_open_bound(const Context& c, const std::array<double, 4>& uv) {

    for (int k = 0; k < 4; ++k) {
        if (closes(c, k))
            continue;

        for (int end = 0; end < 2; ++end)
            if (travel(
                c,
                uv,
                k,
                uv[k] - bound(c, k, end)
            ) <= c.tol)
                return true;
    }

    return false;
}

/// Project a node onto a parameter bound where the surfaces meet at a shallow angle.
bool bound_projection(
    const Context& c,
    const Node& node,
    int k,
    double b,
    xyz& at
) {

    std::array<double, 4> y = node.uv;
    y[k] = b;
    double sine = 0.0;
    double gap = 0.0;
    tangent(c, node.uv, sine);

    if (!(sine < 1e-3) ||
        !correct(
            c,
            y,
            on_value(k, b),
            gap
        ))
        return false;

    at = point(c, y);

    return (at - node.p).length() <= c.h0;
}

/// Whether a line is longer than the surfaces stay within the tolerance beside it.
bool stands_out(const Context& c, const MarchedLine& line) {

    double sine = 0.0;
    tangent(c, line.nodes[line.nodes.size() / 2].uv, sine);

    return sine * line.length() > c.tol;
}

/// Whether a line runs beside a bound that lies on the other surface, both tangent there.
bool beside_bound(
    const Context& c,
    const MarchedLine& line,
    int k,
    double b
) {

    const std::vector<Node>& nodes = line.nodes;
    const size_t last = nodes.size() - 1;
    const size_t step = std::max<size_t>(1, nodes.size() / 16);
    const double span = bound(c, k, 1) - bound(c, k, 0);
    const bool across = line.bridge && stands_out(c, line);
    xyz first_at{};
    xyz prev_at{};
    double on_bound = 0.0;

    for (size_t sample = 0; sample < nodes.size(); ++sample) {
        const size_t i = std::min(last, sample * step);

        if (across && !(std::abs(nodes[i].uv[k] - b) < 0.5 * span))
            return false;

        xyz at{};

        if (!bound_projection(
            c,
            nodes[i],
            k,
            b,
            at
        ))
            return false;

        if (i == 0)
            first_at = at;
        else
            on_bound += (at - prev_at).length();

        prev_at = at;

        if (i == last)
            break;
    }

    if (!across)
        return true;

    const double chord = (nodes.back().p - nodes.front().p).length();

    return on_bound >= 0.5 * line.length() && (prev_at - first_at).length() >= 0.5 * chord;
}

/// Whether a line is an edge of one face lying on the other, for edges against faces to find.
bool restriction(const Context& c, const MarchedLine& line) {

    for (int k = 0; k < 4; ++k)
        for (int end = 0; end < 2 && !closes(c, k); ++end)
            if (beside_bound(
                c,
                line,
                k,
                bound(c, k, end)
            ))
                return true;

    return false;
}

// ═══════════════════════════════════════════════════════════════════════════
// Faces that run along each other
// ═══════════════════════════════════════════════════════════════════════════

/// The strongest bend between the surfaces at the first, the middle and the last seed.
double strongest_bend(const Context& c, const std::vector<Seed>& found) {

    double strong = 0.0;

    for (size_t i : {size_t(0), found.size() / 2, found.size() - 1}) {
        Contact k;

        if (contact(c, found[i].node.uv, k))
            strong = std::max({strong, std::abs(k.l1), std::abs(k.l2)});
    }

    return strong;
}

/// Whether the surfaces are nearly parallel at every seed.
bool all_parallel(const std::vector<Seed>& found) {

    for (const Seed& seed : found)
        if (!(seed.sine < 4.5e-5))
            return false;

    return true;
}

/// The box of the seeds in the parameters of side s.
std::array<double, 4> seed_box(const std::vector<Seed>& found, int s) {

    std::array<double, 4> box = {infinity, -infinity, infinity, -infinity};

    for (const Seed& seed : found)
        for (int d = 0; d < 2; ++d)
            widen(box, d, {seed.node.uv[2 * s + d], seed.node.uv[2 * s + d]});

    return box;
}

/// Whether a leaves b by more than tol on a way out of a box, before the bounds of b.
bool parts_on_way(
    const Side& a,
    const std::array<double, 4>& box,
    const std::array<int, 2>& way,
    const Side& b,
    double tol
) {

    std::array<double, 2> middle{};
    std::array<double, 2> half{};
    double stride = infinity;

    for (int d = 0; d < 2; ++d) {
        const double width = a.box[2 * d + 1] - a.box[2 * d];
        middle[d] = 0.5 * (box[2 * d] + box[2 * d + 1]);
        half[d] = 0.5 * way[d] * (box[2 * d + 1] - box[2 * d]);

        if (half[d] != 0.0)
            stride = std::min(stride, width / (9.0 * std::abs(half[d])));
    }

    double reach = 1.0;

    for (int i = 0; i < 64; ++i) {
        reach += std::min(0.5 * reach, stride);
        const double u = middle[0] + reach * half[0];
        const double v = middle[1] + reach * half[1];

        if (!well_inside(a, u, v))
            return false;

        const laika_cpp::Point p(a.nurbs().point(u, v));
        const std::tuple<double, double, double> foot = Closest::surface_point(b.nurbs(), p);

        if (!well_inside(b, std::get<0>(foot), std::get<1>(foot)))
            return false;

        if (std::get<2>(foot) > tol)
            return true;
    }

    return false;
}

/// Whether the surfaces part over each other on some way out of where the seeds lie.
bool parts_beyond(const Context& c, const std::vector<Seed>& found) {

    for (int s = 0; s < 2; ++s) {
        const std::array<double, 4> box = seed_box(found, s);

        for (int i = -1; i <= 1; ++i)
            for (int j = -1; j <= 1; ++j)
                if ((i != 0 || j != 0) &&
                    parts_on_way(
                        side_of(c, 2 * s),
                        box,
                        {i, j},
                        side_of(c, 2 - 2 * s),
                        c.tol
                    ))
                    return true;
    }

    return false;
}

/// Whether two faces share a part of one surface; rippled where they only cross in ripples.
bool overlap(const Context& c, const std::vector<Seed>& found, bool& rippled) {

    rippled = false;

    if (found.size() < 3)
        return false;

    const std::array<double, 4> box = seed_box(found, 0);
    const NurbsSurface& s = c.a.nurbs();
    const double um = 0.5 * (box[0] + box[1]);
    const double vm = 0.5 * (box[2] + box[3]);
    const xyz middle = s.point(um, vm);
    const double along = (s.point(box[0], vm) - middle).length() +
        (s.point(box[1], vm) - middle).length();
    const double across = (s.point(um, box[2]) - middle).length() +
        (s.point(um, box[3]) - middle).length();

    if (std::min(along, across) <= 1000 * c.tol)
        return false;

    const double strong = strongest_bend(c, found);

    if (strong * (along * along + across * across) < 2 * c.tol &&
        covered(
            c.a,
            box,
            c.b,
            c.tol
        ) >= 9 &&
        !parts_beyond(c, found))
        return true;

    rippled = !c.a.analytic && !c.b.analytic && all_parallel(found) &&
        covered(
            c.a,
            box,
            c.b,
            4.5e-5 * std::hypot(along, across)
        ) >= 9;

    return false;
}

/// A triangle of a face.
struct Facet {
    std::array<xyz, 3> p{}; // Corners.
    std::array<double, 3> lo{}; // Lower corner of its box.
    std::array<double, 3> hi{}; // Upper corner of its box.
    xyz normal{}; // Normal, twice its area long.
    xyz centre{}; // Centre.
    double reach = 0.0; // Distance of the farthest corner from the centre.

    /// Make a triangle of three corners.
    explicit Facet(const std::array<xyz, 3>& corners) : p(corners) {

        for (int k = 0; k < 3; ++k) {
            lo[k] = std::min({p[0][k], p[1][k], p[2][k]});
            hi[k] = std::max({p[0][k], p[1][k], p[2][k]});
        }

        normal = (p[1] - p[0]).cross(p[2] - p[0]);
        centre = (p[0] + p[1] + p[2]) * (1.0 / 3.0);

        for (const xyz& corner : p)
            reach = std::max(reach, (corner - centre).length());
    }
};

/// The cells of a mesh in one direction, more where the other direction has few.
int mesh_count(const NurbsSurface& s, int d) {

    int cap = 1024;

    if (s.span_count(1 - d) * s.degree(1 - d) > 32)
        cap = 256;

    return std::clamp(s.span_count(d) * s.degree(d), 32, cap);
}

/// The triangles of a side over a grid.
std::vector<Facet> facets(const Side& side) {

    const NurbsSurface& s = side.nurbs();
    const int nu = mesh_count(s, 0);
    const int nv = mesh_count(s, 1);
    std::vector<xyz>& grid = side.facets;

    if (grid.empty()) {
        grid.reserve(static_cast<size_t>(nu + 1) * (nv + 1));

        for (int i = 0; i <= nu; ++i)
            for (int j = 0; j <= nv; ++j)
                grid.push_back(s.point(
                    grid_line(
                        side,
                        0,
                        i,
                        nu
                    ),
                    grid_line(
                        side,
                        1,
                        j,
                        nv
                    )
                ));
    }

    std::vector<Facet> mesh;
    mesh.reserve(2 * nu * nv);

    for (int i = 0; i < nu; ++i)
        for (int j = 0; j < nv; ++j) {
            const int k = i * (nv + 1) + j;
            mesh.push_back(Facet({grid[k], grid[k + nv + 1], grid[k + nv + 2]}));
            mesh.push_back(Facet({grid[k], grid[k + nv + 2], grid[k + 1]}));
        }

    return mesh;
}

/// Whether the segment from p to q passes through a triangle.
bool pierces(const xyz& p, const xyz& q, const Facet& t) {

    const double a = t.normal.dot(p - t.p[0]);
    const double b = t.normal.dot(q - t.p[0]);

    if (a * b > 0 || a == b)
        return false;

    const xyz x = p + (q - p) * (a / (a - b));

    for (int i = 0; i < 3; ++i)
        if ((t.p[(i + 1) % 3] - t.p[i]).cross(x - t.p[i]).dot(t.normal) < 0)
            return false;

    return true;
}

/// Counts the triangles of a mesh that meet one of another.
struct Couples {
    const std::vector<Facet>& mesh; // The mesh.
    const Facet* s = nullptr; // Triangle of the other mesh.
    size_t met = 0; // Pairs that meet.
    size_t alike = 0; // Pairs that meet nearly parallel.

    /// Whether two triangles meet.
    static bool meet(const Facet& s, const Facet& t) {

        if (!((s.centre - t.centre).length() <= s.reach + t.reach))
            return false;

        for (int i = 0; i < 3; ++i)
            if (pierces(s.p[i], s.p[(i + 1) % 3], t) || pierces(t.p[i], t.p[(i + 1) % 3], s))
                return true;

        return false;
    }

    /// Take a triangle whose box meets that of the other.
    void operator()(int id) {

        const Facet& t = mesh[id];

        if (!meet(*s, t))
            return;

        ++met;

        if (std::abs(s->normal.dot(t.normal)) > 0.996 * s->normal.length() * t.normal.length())
            ++alike;
    }
};

/// Whether two freeform faces run along each other, by triangles that meet nearly parallel.
bool parallel(const Context& c) {

    if (c.a.analytic || c.b.analytic)
        return false;

    const std::vector<Facet> first = facets(c.a);
    const std::vector<Facet> second = facets(c.b);
    std::vector<FlatBvh::Item> items;
    items.reserve(second.size());

    for (size_t i = 0; i < second.size(); ++i)
        items.push_back({second[i].lo, second[i].hi, static_cast<int>(i)});

    FlatBvh bvh;
    bvh.build(std::move(items));
    Couples couples{second};

    for (const Facet& facet : first) {
        couples.s = &facet;
        bvh.query_box(
            facet.lo,
            facet.hi,
            0.0,
            couples
        );
    }

    return couples.met > 200 && couples.alike >= std::min(first.size(), second.size());
}

// ═══════════════════════════════════════════════════════════════════════════
// Marching
// ═══════════════════════════════════════════════════════════════════════════

/// A place to walk from.
struct Start {
    Node node; // The place.
    xyz dir; // Direction to walk in.
    bool both = false; // Whether to walk the other way too.
};

/// Walks sections from seeds, across the seams of closed faces.
struct Marcher {
    const Context& c; // The pair.
    std::vector<MarchedLine> lines{}; // Lines walked.
    std::vector<MarchedLine> repeats{}; // Walks that came to lie on those lines.
    std::vector<Node> touching{}; // Points where the surfaces only touch.
    std::vector<xyz> flats{}; // Places taken where the surfaces run parallel.
    std::vector<Start> queue{}; // Places left to walk from.
    std::vector<std::pair<xyz, double>> stuck{}; // Non-hyperbolic stuck grazing balls.

    /// Record a grazing ball when a walk takes no step at a non-hyperbolic contact.
    void record_stuck(const Node& node) {

        double s_ang = 0.0;
        tangent(c, node.uv, s_ang);

        if (!(s_ang < 1e-2)) {
            return;
        }

        Contact k_at;
        const bool has_k = contact(c, node.uv, k_at);
        const double weak = std::min(std::abs(k_at.l1), std::abs(k_at.l2));
        const double strong = std::max(std::abs(k_at.l1), std::abs(k_at.l2));
        const bool saddle = has_k && k_at.l1 * k_at.l2 < 0.0 && weak > 1e-6 * strong;

        if (!saddle) {
            const double blur_r = 2.0 * c.tol / std::max(s_ang, c.flat);
            const double radius = std::min(0.25 * c.h0, std::max(2.0 * c.tol, blur_r));
            stuck.push_back({node.p, radius});
        }
    }

    /// Whether a shallow non-flat seed lies inside a recorded stuck grazing ball.
    bool on_stuck(const Seed& seed) const {

        if (seed.sine < c.flat || !(seed.sine < 1e-2)) {
            return false;
        }

        for (const std::pair<xyz, double>& ball : stuck) {
            if ((seed.node.p - ball.first).length() <= ball.second) {
                return true;
            }
        }

        return false;
    }

    /// Whether a seed the surfaces cross at lies on a line, or on a walk that repeated one.
    bool walked(const Seed& seed) const {

        if (seed.sine < c.flat)
            return false;

        const Nearness itself = {infinity, true};

        return on_lines(
            c,
            lines,
            seed.node.p,
            itself
        ) ||
            on_lines(
                c,
                repeats,
                seed.node.p,
                itself
            );
    }

    /// Go on across a seam a walk ended at.
    void wrap(const Node& end, const Walked& walked) {

        const int k = walked.exit;

        if (walked.stop != Stop::Exit || k < 0 || !closes(c, k))
            return;

        Node next = end;
        const double lo = bound(c, k, 0);
        const double hi = bound(c, k, 1);
        next.uv[k] = lo;

        if (std::abs(end.uv[k] - lo) < std::abs(end.uv[k] - hi))
            next.uv[k] = hi;

        queue.push_back({next, walked.last, false});
    }

    /// Whether a place the surfaces run parallel at was taken before, but for the tolerance.
    bool taken(const xyz& p) const {

        for (const xyz& flat : flats)
            if ((flat - p).length() <= c.tol)
                return true;

        return false;
    }

    /// Take a seed on no known line to walk from, or as a point where the surfaces touch.
    void take(const Seed& seed) {

        double angle = 0.0;
        double reach = 0.0;

        if (seed.sine >= c.flat) {
            queue.push_back({seed.node, tangent(c, seed.node.uv, angle), true});

            return;
        }

        if (taken(seed.node.p))
            return;

        flats.push_back(seed.node.p);

        for (const xyz& dir : branches(c, seed.node.uv, reach)) {
            Node ahead;
            Node behind;
            const bool forward = leaves(
                c,
                seed.node,
                dir,
                reach,
                ahead
            ) &&
                !on_lines(c, lines, ahead.p);
            const bool backward = leaves(
                c,
                seed.node,
                -dir,
                reach,
                behind
            ) &&
                !on_lines(c, lines, behind.p);

            if (forward)
                queue.push_back({seed.node, dir, backward});
            else if (backward)
                queue.push_back({seed.node, -dir, false});
        }

        if (queue.empty() && !on_lines(c, lines, seed.node.p))
            touching.push_back(seed.node);
    }

    /// Whether the point at a share of the length of a walk lies on a line already walked.
    bool known(
        const std::vector<Node>& nodes,
        const std::vector<double>& at,
        double share,
        bool exact
    ) const {

        const double length = share * at.back();
        const size_t i = std::lower_bound(at.begin() + 1, at.end() - 1, length) - at.begin();
        Node mid;
        between_nodes(
            c,
            nodes[i - 1],
            nodes[i],
            (length - at[i - 1]) / (at[i] - at[i - 1]),
            mid
        );

        return on_lines(
            c,
            lines,
            mid.p,
            {at.back(), exact}
        );
    }

    /// The nodes of a walk ahead and one behind in order, a loop's alone where one closed.
    static std::vector<Node> joined(
        std::vector<Node> forward,
        const Walked& ahead,
        const std::vector<Node>& backward,
        const Walked& behind
    ) {

        if (ahead.stop == Stop::Closed)
            return forward;

        if (behind.stop == Stop::Closed)
            return backward;

        std::vector<Node> nodes(backward.rbegin(), backward.rend());
        nodes.insert(nodes.end(), forward.begin() + 1, forward.end());

        return nodes;
    }

    /// Whether the surfaces cross at a node that is on no line already walked.
    bool fresh(const Node& node, double length) const {

        double sine = 0.0;
        tangent(c, node.uv, sine);

        return sine >= c.flat && met(c, node.uv) &&
            !on_lines(
                c,
                lines,
                node.p,
                {length, false}
            );
    }

    /// Whether a walk ends inside both faces and nowhere on it surfaces at an angle meet anew.
    bool leads_nowhere(
        const std::vector<Node>& nodes,
        const Walked& ahead,
        const Walked& behind
    ) const {

        for (const Walked* side : {&ahead, &behind})
            if (side->stop == Stop::Exit || side->stop == Stop::Closed)
                return false;

        for (const Node& node : nodes) {
            double sine = 0.0;
            tangent(c, node.uv, sine);

            if (sine < c.flat || (met(c, node.uv) && !walked({node, sine})))
                return false;
        }

        return true;
    }

    /// The end of a line already walked on the step between two nodes, or the first of them.
    Node junction(const Node& from, const Node& next) const {

        for (const MarchedLine& line : lines)
            for (const Node& end : {line.nodes.front(), line.nodes.back()})
                if (segment_gap(end.p, from.p, next.p) <= 0.05 * (next.p - from.p).length())
                    return end;

        return from;
    }

    /// Keep the stretches of a repeated walk where the surfaces cross off every line.
    void keep_fresh(
        const std::vector<Node>& nodes,
        double length,
        const Walked& ahead,
        const Walked& behind
    ) {

        std::vector<MarchedLine> kept;

        for (size_t i = 0; i < nodes.size(); ++i) {
            if (!fresh(nodes[i], length))
                continue;

            std::vector<Node> stretch;

            if (i > 0)
                stretch.push_back(junction(nodes[i - 1], nodes[i]));
            else
                wrap(nodes.front(), behind);

            while (i < nodes.size() && fresh(nodes[i], length))
                stretch.push_back(nodes[i++]);

            if (i < nodes.size())
                stretch.push_back(junction(nodes[i], nodes[i - 1]));
            else
                wrap(nodes.back(), ahead);

            kept.push_back({std::move(stretch)});
        }

        lines.insert(lines.end(), kept.begin(), kept.end());
    }

    /// Whether one leg of a walk ended on a bound or started on an open one without stepping.
    bool leg_at_bound(const std::vector<Node>& leg, const Walked& walked) const {
        return walked.stop == Stop::Exit ||
            (leg.size() == 1 && on_open_bound(c, leg.front().uv));
    }

    /// Walk from a place both ways; the line, and how each end came about.
    MarchedLine walk_both(const Start& start, Walked& ahead, Walked& behind) const {

        std::vector<Node> forward = {start.node};
        std::vector<Node> backward = {start.node};
        const Node* loop = nullptr;

        if (start.both)
            loop = &start.node;

        ahead = walk(
            c,
            forward,
            start.dir,
            loop
        );

        if (ahead.stop != Stop::Closed && start.both)
            behind = walk(
                c,
                backward,
                -start.dir,
                nullptr
            );

        if (behind.stop == Stop::Closed)
            ahead.exit = -1;

        const bool bridge = ahead.stop != Stop::Closed && leg_at_bound(forward, ahead) &&
            (!start.both || leg_at_bound(backward, behind));

        return {
            joined(
                std::move(forward),
                ahead,
                backward,
                behind
            ),
            {},
            bridge
        };
    }

    /// Walk from a place both ways and keep what of the line is not known.
    void walk_from(const Start& start, bool exact) {

        Walked ahead;
        Walked behind;
        MarchedLine line = walk_both(start, ahead, behind);
        const std::vector<Node>& nodes = line.nodes;
        std::vector<double> at = {0.0};

        for (size_t i = 1; i < nodes.size(); ++i)
            at.push_back(at.back() + (nodes[i].p - nodes[i - 1].p).length());

        if (!(at.back() > 0.0)) {
            record_stuck(start.node);

            return;
        }

        const bool repeated = known(
            nodes,
            at,
            0.5,
            exact
        ) &&
            known(
                nodes,
                at,
                0.25,
                exact
            );

        if (repeated || leads_nowhere(nodes, ahead, behind)) {
            keep_fresh(
                nodes,
                at.back(),
                ahead,
                behind
            );
            repeats.push_back(std::move(line));

            return;
        }

        wrap(nodes.back(), ahead);
        wrap(nodes.front(), behind);
        lines.push_back(std::move(line));
    }

    /// Whether a line runs through a point a section is known to pass.
    bool passes_known(const MarchedLine& line) const {

        const double near = std::max(10 * c.tol, 1e-5 * c.size);

        for (const xyz& p : c.through)
            for (const Node& n : line.nodes)
                if ((n.p - p).length() <= near)
                    return true;

        return false;
    }

    /// Fit the lines, those too short to tell from a touch taken as points.
    void fit(Result& result) {

        std::vector<MarchedLine> kept;

        for (MarchedLine& line : lines) {
            const double length = line.length();
            const bool edge = restriction(c, line);
            const bool brief = length < std::max(10 * c.tol, 1e-5 * c.size);

            if (brief && !((line.bridge || passes_known(line)) && length > 2 * c.tol)) {
                if (!edge)
                    touching.push_back(line.nodes[line.nodes.size() / 2]);

                continue;
            }

            Curve curve;

            if (!edge && line_curve(c, line.nodes, curve))
                result.curves.push_back(std::move(curve));

            kept.push_back(std::move(line));
        }

        lines = std::move(kept);
    }

    /// Put the points where the surfaces only touch into the result, the closest of those nearby.
    void put_points(Result& result) const {
        for (const Node& n : touching) {
            double sine = 0.0;
            tangent(c, n.uv, sine);

            if (sine > 1e-2 || on_lines(c, lines, n.p))
                continue;

            const double gap = between(c, n.uv).length();
            const Point at{
                laika_cpp::Point(n.p),
                c.a.true_uv(n.uv[0], n.uv[1]),
                c.b.true_uv(n.uv[2], n.uv[3]),
                (1.0 + 1e-5) * gap
            };
            bool seen = false;

            for (Point& q : result.points) {
                if (!((xyz(q.point) - n.p).length() <= 1e-4 * c.size + c.tol))
                    continue;

                seen = true;

                if (gap < q.tolerance)
                    q = at;
            }

            if (!seen)
                result.points.push_back(at);
        }
    }
};

/// Walk every seed not yet on a line both ways; seeds where the surfaces only touch are points.
void march(const Context& c, const std::vector<Seed>& found, Result& result) {

    Marcher marcher{c};

    for (const Seed& seed : found) {
        if (marcher.on_stuck(seed) || marcher.walked(seed)) {
            continue;
        }

        marcher.take(seed);

        while (!marcher.queue.empty() && marcher.lines.size() < 512) {
            const Start start = marcher.queue.back();
            marcher.queue.pop_back();
            marcher.walk_from(start, seed.sine >= 1e-3);
        }
    }

    marcher.fit(result);
    marcher.put_points(result);
}

// ═══════════════════════════════════════════════════════════════════════════
// Points of a section on a side
// ═══════════════════════════════════════════════════════════════════════════

/// Return the linear lattice cell index holding a grid point.
int lattice_cell(const LocateGrid& g, const xyz& q) {

    int cell = 0;

    for (int k = 0; k < 3; ++k) {
        const int at = std::clamp(
            static_cast<int>(std::floor((q[k] - g.lo[k]) / g.cell)),
            0,
            g.n[k] - 1
        );
        cell = cell * g.n[k] + at;
    }

    return cell;
}

/// Partition sampled grid points into cube lattice buckets of roughly four points per cell.
void index_locate_grid(LocateGrid& g) {

    std::array<double, 3> hi = g.lo;

    for (const xyz& q : g.points)
        for (int k = 0; k < 3; ++k) {
            g.lo[k] = std::min(g.lo[k], q[k]);
            hi[k] = std::max(hi[k], q[k]);
        }

    const double extent = std::max({hi[0] - g.lo[0], hi[1] - g.lo[1], hi[2] - g.lo[2]});
    const int m = std::max(1, static_cast<int>(std::cbrt(g.points.size() / 4.0)));
    g.cell = 1.0;

    if (extent > 0.0 && std::isfinite(extent))
        g.cell = extent / m;

    for (int k = 0; k < 3; ++k)
        g.n[k] = std::clamp(static_cast<int>((hi[k] - g.lo[k]) / g.cell) + 1, 1, m);

    g.starts.assign(static_cast<size_t>(g.n[0]) * g.n[1] * g.n[2] + 1, 0);
    std::vector<int> cells(g.points.size());

    for (size_t i = 0; i < g.points.size(); ++i) {
        cells[i] = lattice_cell(g, g.points[i]);
        ++g.starts[cells[i] + 1];
    }

    for (size_t c = 1; c < g.starts.size(); ++c)
        g.starts[c] += g.starts[c - 1];

    std::vector<int> fill(g.starts.begin(), g.starts.end() - 1);
    g.order.resize(g.points.size());

    for (size_t i = 0; i < g.points.size(); ++i)
        g.order[fill[cells[i]]++] = static_cast<int>(i);
}

/// Build or reuse the 8-per-span locate seed lattice of a side.
const LocateGrid& locate_grid(const Side& side, int nu, int nv) {

    LocateGrid& g = side.grid;

    if (!g.points.empty())
        return g;

    const NurbsSurface& ns = side.nurbs();
    g.points.reserve(static_cast<size_t>(nu + 1) * (nv + 1));

    for (int i = 0; i <= nu; ++i)
        for (int k = 0; k <= nv; ++k)
            g.points.push_back(ns.point(
                grid_line(
                    side,
                    0,
                    i,
                    nu
                ),
                grid_line(
                    side,
                    1,
                    k,
                    nv
                )
            ));

    for (int k = 0; k < 3; ++k)
        g.lo[k] = g.points[0][k];

    index_locate_grid(g);

    return g;
}

/// Update best and found with any closer grid point in one lattice cell.
void scan_locate_cell(
    const LocateGrid& g,
    int cell,
    const xyz& p,
    double& best,
    int& found
) {

    for (int s = g.starts[cell]; s < g.starts[cell + 1]; ++s) {
        const int index = g.order[s];
        const xyz off = g.points[index] - p;
        const double apart = std::max({std::abs(off[0]), std::abs(off[1]), std::abs(off[2])});

        if (apart > best * (1.0 + 1e-12))
            continue;

        const double d = off.length();

        if (d < best || (d == best && index < found)) {
            best = d;
            found = index;
        }
    }
}

/// Return the first-in-grid-order index of the seed point nearest to p via ring expansion.
int nearest_seed(const LocateGrid& g, const xyz& p) {

    std::array<int, 3> c{};
    int rings = 0;

    for (int k = 0; k < 3; ++k) {
        c[k] = static_cast<int>(std::floor((p[k] - g.lo[k]) / g.cell));
        rings = std::max({rings, c[k], g.n[k] - 1 - c[k]});
    }

    double best = infinity;
    int found = -1;

    for (int r = 0; r <= rings; ++r) {
        if (r > 0 && (r - 1) * g.cell > best * (1.0 + 1e-12))
            break;

        for (int i = std::max(0, c[0] - r); i <= std::min(g.n[0] - 1, c[0] + r); ++i)
            for (int j = std::max(0, c[1] - r); j <= std::min(g.n[1] - 1, c[1] + r); ++j)
                for (int k = std::max(0, c[2] - r); k <= std::min(g.n[2] - 1, c[2] + r); ++k) {
                    if (std::max({std::abs(i - c[0]), std::abs(j - c[1]), std::abs(k - c[2])}) != r)
                        continue;

                    scan_locate_cell(
                        g,
                        (i * g.n[1] + j) * g.n[2] + k,
                        p,
                        best,
                        found
                    );
                }
    }

    return found;
}

/// The parameters of the point of a grid over a side nearest to a point.
std::array<double, 2> grid_nearest(const Side& side, const xyz& p) {

    const NurbsSurface& s = side.nurbs();
    const int nu = 8 * s.span_count(0);
    const int nv = 8 * s.span_count(1);
    std::array<double, 2> uv{};
    const int found = nearest_seed(locate_grid(side, nu, nv), p);

    if (found >= 0) {
        const int i = found / (nv + 1);
        const int k = found % (nv + 1);
        uv = {
            grid_line(
                side,
                0,
                i,
                nu
            ),
            grid_line(
                side,
                1,
                k,
                nv
            )
        };
    }

    return uv;
}

/// Bring parameters to the foot of a point by Newton steps, around the seams when wrap is set.
void newton_foot(
    const Side& side,
    const xyz& p,
    bool wrap,
    std::array<double, 2>& uv
) {

    const std::array<double, 4>& box = side.box;

    for (int it = 0; it < 30; ++it) {
        const Jet j = jet(side.nurbs(), uv[0], uv[1]);
        const xyz r = p - j.p;
        const Metric metric(j.du, j.dv);

        if (!metric.regular())
            return;

        const std::array<double, 2> by = metric.step(j.du.dot(r), j.dv.dot(r));
        uv = {uv[0] + by[0], uv[1] + by[1]};

        for (int d = 0; d < 2; ++d) {
            const double lo = box[2 * d];
            const double hi = box[2 * d + 1];

            if (wrap && side.closed[d])
                uv[d] = wrapped_into(uv[d], lo, hi - lo);
            else
                uv[d] = std::clamp(uv[d], lo, hi);
        }

        if (std::abs(by[0]) <= 1e-15 * (box[1] - box[0]) &&
            std::abs(by[1]) <= 1e-15 * (box[3] - box[2]))
            return;
    }
}

/// The parameters of a point of a section, from those of the point before it or else from a grid.
std::array<double, 2> locate(
    const Side& side,
    const xyz& p,
    const std::array<double, 2>* near,
    double tol
) {

    std::array<double, 2> uv{};

    if (near) {
        uv = *near;
        newton_foot(
            side,
            p,
            false,
            uv
        );

        if ((side.nurbs().point(uv[0], uv[1]) - p).length() <= tol)
            return uv;
    }

    uv = grid_nearest(side, p);
    newton_foot(
        side,
        p,
        true,
        uv
    );

    return uv;
}

/// The true parameters of a point on an analytic side, on the turn of the point before it.
std::pair<double, double> analytic_uv(
    const Side& side,
    const laika_cpp::Point& p,
    const std::array<double, 2>* near
) {

    std::pair<double, double> uv = side.form.closest_parameters(p);

    if (!near)
        return side.form.adjusted(uv.first, uv.second, side.box);

    const std::vector<Vector> d = side.form.evaluate(uv.first, uv.second, 1);
    const std::array<double, 2>& before = *near;

    if (d[2].magnitude() <= 1e-9 * d[1].magnitude())
        uv.first = before[0];

    uv = side.form.adjusted(uv.first, uv.second, {before[0], before[0], before[1], before[1]});
    std::array<double, 2> value = {uv.first, uv.second};

    for (int k = 0; k < 2; ++k) {
        if (!side.closed[k] || side.form.period(k) > 0.0)
            continue;

        const double lo = side.box[2 * k];
        const double hi = side.box[2 * k + 1];
        const double span = hi - lo;
        value[k] = std::clamp(value[k] - std::round((value[k] - before[k]) / span) * span, lo, hi);
    }

    return {value[0], value[1]};
}

/// The true parameters of a point on a side, near those of the point before it, if given.
laika_cpp::Point uv_at(
    const Side& side,
    const laika_cpp::Point& p,
    std::array<double, 2>* near,
    double tol
) {

    std::array<double, 2> uv{};

    if (side.analytic) {
        const std::pair<double, double> on = analytic_uv(side, p, near);
        uv = {on.first, on.second};
    } else {
        uv = locate(
            side,
            xyz(p),
            near,
            tol
        );
    }

    if (near)
        *near = uv;

    return laika_cpp::Point(uv[0], uv[1], 0);
}

// ═══════════════════════════════════════════════════════════════════════════
// Exact sections
// ═══════════════════════════════════════════════════════════════════════════

/// Cut a piece of a closed-form pcurve, moved into its box; false past its ends.
bool pcurve_piece(
    const Curve2d& whole,
    const Side& side,
    double a,
    double b,
    Curve2d& out
) {

    const std::pair<double, double> domain = whole.domain();
    const double e = 1e-12 * std::max(1.0, domain.second - domain.first);
    out = whole;

    if (whole.kind() == laika_cpp::Curve::Kind::Nurbs) {
        if (a < domain.first - e || b > domain.second + e)
            return false;

        const bool part = a > domain.first + e || b < domain.second - e;

        if (part && !out.set_domain(std::max(a, domain.first), std::min(b, domain.second)))
            return false;
    } else if (!out.set_domain(a, b)) {
        return false;
    }

    const laika_cpp::Point mid = out.point_at(0.5 * (out.domain().first + out.domain().second));
    const std::pair<double, double> in = side.form.adjusted(mid[0], mid[1], side.box);

    if (in.first != mid[0] || in.second != mid[1])
        out = out.shifted(in.first - mid[0], in.second - mid[1]);

    return true;
}

/// Fits the pcurves an exact section lacks through the parameters of its points.
struct PcurveFit {
    const Context& c; // The pair.
    const laika_cpp::Curve& c3d; // The section.
    const std::array<const Curve2d*, 2>&
        given; // Pcurves of the closed form, null where it has none.
    double fit = 0.0; // Distance the section may be off the surfaces.
    std::vector<double> t{}; // Parameters fitted at.
    std::array<Curve2d, 2> on{}; // The pcurves.

    /// Start with four parameters per span of the section.
    void start() {

        const std::vector<double> spans = c3d.nurbs().get_span_vector();
        t = {spans.front()};

        for (size_t i = 0; i + 1 < spans.size(); ++i)
            for (int k = 1; k <= 4; ++k) {
                const double next = spans[i] + 0.25 * k * (spans[i + 1] - spans[i]);

                if (next > t.back() + 1e-9 * (spans.back() - spans.front()))
                    t.push_back(next);
            }

        t.back() = spans.back();

        for (int s = 0; s < 2; ++s)
            if (given[s])
                on[s] = *given[s];
    }

    /// Find the parameters of one point on a side; false where the point is off its surface.
    bool locate_point(
        const Side& side,
        size_t i,
        std::array<double, 2>* near,
        laika_cpp::Point& uv
    ) const {

        const laika_cpp::Point p = c3d.point_at(t[i]);
        uv = uv_at(
            side,
            p,
            near,
            c.tol
        );
        const double limit = std::max(c.tol, 1e-6 * c.size) + 2.0 * fit;

        return side.analytic || !(p.distance(side.at(uv)) > limit);
    }

    /// Fit the pcurve on a side from the middle out; false where a point is off its surface.
    bool fit_side(int s) {

        const Side& side = side_of(c, 2 * s);
        const size_t n = t.size();
        const size_t mid = n / 2;
        std::vector<laika_cpp::Point> uv(n);
        laika_cpp::Point first;

        if (!locate_point(
            side,
            mid,
            nullptr,
            first
        ))
            return false;

        std::array<double, 2> last = {first[0], first[1]};

        for (size_t i = mid; i < n; ++i)
            if (!locate_point(
                side,
                i,
                &last,
                uv[i]
            ))
                return false;

        last = {first[0], first[1]};

        for (size_t i = mid; i-- > 0;)
            if (!locate_point(
                side,
                i,
                &last,
                uv[i]
            ))
                return false;

        const NurbsCurve fitted = NurbsCurve::create_interpolated(uv, t);

        if (!fitted.is_valid())
            return false;

        on[s] = fitted;

        return true;
    }

    /// Add parameters where a pcurve leaves the section by more than target; false where none does.
    bool refine(double target) {

        const size_t n = t.size();
        std::vector<double> more = {t.front()};

        for (size_t i = 1; i < n; ++i) {
            const double m = 0.5 * (t[i - 1] + t[i]);
            const laika_cpp::Point p = c3d.point_at(m);
            double apart = 0.0;

            for (int s = 0; s < 2; ++s)
                if (!given[s])
                    apart = std::max(apart, p.distance(side_of(c, 2 * s).at(on[s].point_at(m))));

            if (n + more.size() < 4000 && apart > target)
                more.push_back(m);

            more.push_back(t[i]);
        }

        if (more.size() == n)
            return false;

        t = std::move(more);

        return true;
    }
};

/// Make an exact section with its pcurves, given or fitted; false where a fit fails.
bool exact_curve(
    const Context& c,
    const laika_cpp::Curve& c3d,
    const std::array<const Curve2d*, 2>& given,
    double fit,
    Curve& out
) {

    if (given[0] && given[1]) {
        out = make_curve(
            c,
            c3d,
            *given[0],
            *given[1]
        );

        return true;
    }

    PcurveFit pcurves{c, c3d, given, fit};
    pcurves.start();
    const double target = std::min(0.1 * c.tol, 1e-9 * c.size) + 2.0 * fit;

    for (int round = 0; round < 25; ++round) {
        for (int s = 0; s < 2; ++s)
            if (!given[s] && !pcurves.fit_side(s))
                return false;

        if (!pcurves.refine(target))
            break;
    }

    out = make_curve(
        c,
        c3d,
        pcurves.on[0],
        pcurves.on[1]
    );

    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
// Angle origins
// ═══════════════════════════════════════════════════════════════════════════

/// Whether a surface is a sphere, a cylinder or a cone.
bool is_quadric(const Surface& s) {
    return s.kind() == Surface::Kind::Sphere || s.kind() == Surface::Kind::Cylinder ||
        s.kind() == Surface::Kind::Cone;
}

/// The discriminant of the line of a cylinder or cone at an angle against a quadric.
double line_discriminant(const Surface& own, const nurbs_implicit::Implicit& f, double angle) {

    const xyz centre{f.point[0], f.point[1], f.point[2]};
    const xyz axis{f.axis[0], f.axis[1], f.axis[2]};
    const xyz p(own.point_at(angle, 0.0));
    const xyz d = xyz(own.point_at(angle, 1.0)) - p;
    const xyz w = p - centre;

    if (f.kind == 2)
        return w.dot(d) * w.dot(d) - d.dot(d) * (w.dot(w) - f.radius * f.radius);

    double c2 = 0.0;

    if (f.kind == 4)
        c2 = std::cos(f.radius) * std::cos(f.radius);

    const double a = d.dot(axis) * d.dot(axis) - c2 * d.dot(d);
    const double b = w.dot(axis) * d.dot(axis) - c2 * w.dot(d);
    const double c = w.dot(axis) * w.dot(axis) - c2 * w.dot(w);

    return b * b - a * c;
}

/// Whether the middle of three even samples or a parabola through them dips under zero.
bool dips(double y0, double y1, double y2) {

    if (y1 < 0.0)
        return true;

    if (!(y1 <= y0 && y1 <= y2 && y0 + y2 > 2.0 * y1))
        return false;

    return y1 < (y2 - y0) * (y2 - y0) / (8.0 * (y0 + y2 - 2.0 * y1)) - 1e-12 * std::max(y0, y2);
}

/// Whether the section of a cylinder or cone with a quadric is there at every angle.
bool all_around(const Surface& own, const nurbs_implicit::Implicit& f) {

    constexpr int n = 360;
    const double h = 2.0 * std::numbers::pi / n;

    for (int k = 0; k < n; ++k) {
        const double y0 = line_discriminant(own, f, (k - 1) * h);
        const double y1 = line_discriminant(own, f, k * h);
        const double y2 = line_discriminant(own, f, (k + 1) * h);

        if (dips(y0, y1, y2))
            return false;
    }

    return true;
}

/// Whether a walked section is cut at the angle origin of side s in direction d where it passes it.
bool origin_cut(
    const Side& side,
    const Surface& other,
    int s,
    int d
) {

    if (!side.analytic || !(side.form.period(d) > 0))
        return false;

    const double period = side.form.period(d);
    const std::pair<double, double> domain = side.form.domain(d);

    if (std::floor((domain.second - 1e-9) / period) < std::ceil((domain.first + 1e-9) / period))
        return false;

    if (!is_quadric(side.form) || !is_quadric(other))
        return side.closed[d];

    const Surface::Kind own = side.form.kind();
    const Surface::Kind kind = other.kind();

    if (d != 0)
        return false;

    if (own == Surface::Kind::Cylinder && kind == Surface::Kind::Cylinder)
        return true;

    const bool swept_cone = kind == Surface::Kind::Sphere ||
        (kind == Surface::Kind::Cone && s == 0);

    if (own != Surface::Kind::Cylinder && !(own == Surface::Kind::Cone && swept_cone))
        return false;

    return all_around(side.form, analytic_implicit(other));
}

// ═══════════════════════════════════════════════════════════════════════════
// Crossings of sections
// ═══════════════════════════════════════════════════════════════════════════

/// Add a point unless it is the one before it.
void add_apart(std::vector<laika_cpp::Point>& out, const laika_cpp::Point& p, double tol) {
    if (out.empty() || out.back().distance(p) > tol)
        out.push_back(p);
}

/// The point where two lines meet, if they do.
std::vector<laika_cpp::Point> line_line_hits(
    const laika_cpp::Curve& a,
    const laika_cpp::Curve& b,
    double tol
) {

    const Vector da = a.x();
    const Vector db = b.x();
    const Vector w = a.origin() - b.origin();
    const double ab = da.dot(db);
    const double denom = 1.0 - ab * ab;

    if (!(denom > 1e-12))
        return {};

    const laika_cpp::Point pa = a.origin() + da * ((ab * w.dot(db) - w.dot(da)) / denom);
    const laika_cpp::Point pb = b.origin() + db * ((w.dot(db) - ab * w.dot(da)) / denom);

    if (!(pa.distance(pb) <= tol))
        return {};

    return {pa + (pb - pa) * 0.5};
}

/// The points where a line meets a circle or an ellipse.
std::vector<laika_cpp::Point> line_conic_hits(
    const laika_cpp::Curve& line,
    const laika_cpp::Curve& conic,
    double tol
) {

    const double R = conic.radius();
    const double rm = second_radius(conic);
    const Vector d = line.x();
    const Vector v = line.origin() - conic.origin();
    const double dx = d.dot(conic.x()) / R;
    const double dy = d.dot(conic.y()) / rm;
    const double vx = v.dot(conic.x()) / R;
    const double vy = v.dot(conic.y()) / rm;
    const double aq = dx * dx + dy * dy;
    const double bq = vx * dx + vy * dy;
    const double cq = vx * vx + vy * vy - 1.0;
    const double disc = bq * bq - aq * cq;

    if (!(aq > 1e-12) || !(disc >= -aq * (2.0 * tol / std::max(std::min(R, rm), 1e-30))))
        return {};

    const double root = std::sqrt(std::max(0.0, disc));
    std::vector<laika_cpp::Point> out;

    for (double s : {(-bq - root) / aq, (-bq + root) / aq}) {
        const laika_cpp::Point p = line.origin() + d * s;

        if (std::abs((p - conic.origin()).dot(conic.z())) <= tol)
            add_apart(out, p, tol);
    }

    return out;
}

/// The points where circles or ellipses in crossing planes meet.
std::vector<laika_cpp::Point> crossing_conic_hits(
    const laika_cpp::Curve& a,
    const laika_cpp::Curve& b,
    double height,
    double tol
) {

    const Vector na = a.z();
    const double A = b.radius() * b.x().dot(na);
    const double B = second_radius(b) * b.y().dot(na);
    const double R = std::hypot(A, B);

    if (!(std::abs(height) <= R + tol) || !(R > 1e-15))
        return {};

    const double ratio = std::clamp(-height / R, -1.0, 1.0);
    std::vector<laika_cpp::Point> out;

    for (double sign : {-1.0, 1.0}) {
        const laika_cpp::Point p = b.point_at(std::atan2(B, A) + sign * std::acos(ratio));
        const double ta = bop::parameter(
            a,
            p,
            0.0,
            full_turn
        );

        if (a.point_at(ta).distance(p) <= tol)
            add_apart(out, p, tol);
    }

    return out;
}

/// The points where two circles of one plane meet.
std::vector<laika_cpp::Point> coplanar_circle_hits(
    const laika_cpp::Curve& a,
    const laika_cpp::Curve& b,
    double height,
    double tol
) {

    const Vector na = a.z();
    const Vector offset = b.origin() - a.origin() - na * height;
    const double d = offset.magnitude();
    const double ra = a.radius();
    const double rb = b.radius();

    if (!(d > tol && d <= ra + rb + tol && d >= std::abs(ra - rb) - tol))
        return {};

    const Vector along = direction(offset);
    const Vector across = na.cross(along);
    const double k = std::clamp((ra * ra - rb * rb + d * d) / (2.0 * d), -ra, ra);
    const double h = std::sqrt(std::max(ra * ra - k * k, 0.0));
    std::vector<laika_cpp::Point> out;

    for (double sign : {-1.0, 1.0})
        add_apart(out, a.origin() + along * k + across * (sign * h), tol);

    return out;
}

/// Where two curves meet, found on their NURBS.
std::vector<curve_intersection::Hit> nurbs_crossings(
    const laika_cpp::Curve& a,
    const laika_cpp::Curve& b,
    double tol
) {
    if (!bop::nurbs_spans_overlap(a.nurbs(), b.nurbs(), tol))
        return {};

    return curve_intersection::intersect(a.nurbs(), b.nurbs(), tol).points;
}

/// The points where two curves meet, found on their NURBS.
std::vector<laika_cpp::Point> nurbs_hits(
    const laika_cpp::Curve& a,
    const laika_cpp::Curve& b,
    double tol
) {

    std::vector<laika_cpp::Point> out;

    for (const curve_intersection::Hit& hit : nurbs_crossings(a, b, tol))
        out.push_back(hit.point);

    return out;
}

/// The points where two sections meet, by closed form for lines, circles and ellipses.
std::vector<laika_cpp::Point> conic_hits(
    const laika_cpp::Curve& a,
    const laika_cpp::Curve& b,
    double tol
) {

    const bool line_a = a.kind() == laika_cpp::Curve::Kind::Line;
    const bool line_b = b.kind() == laika_cpp::Curve::Kind::Line;

    if (line_a && line_b)
        return line_line_hits(a, b, tol);

    if (line_a && is_conic(b))
        return line_conic_hits(a, b, tol);

    if (is_conic(a) && line_b)
        return line_conic_hits(b, a, tol);

    if (!is_conic(a) || !is_conic(b))
        return nurbs_hits(a, b, tol);

    const double height = (b.origin() - a.origin()).dot(a.z());
    const double tilt = a.z().cross(b.z()).magnitude();

    if (tilt > 1e-6)
        return crossing_conic_hits(
            a,
            b,
            height,
            tol
        );

    if (!(tilt <= 1e-9))
        return nurbs_hits(a, b, tol);

    if (std::abs(height) > tol)
        return {};

    if (a.kind() == laika_cpp::Curve::Kind::Circle && b.kind() == laika_cpp::Curve::Kind::Circle)
        return coplanar_circle_hits(
            a,
            b,
            height,
            tol
        );

    return nurbs_hits(a, b, tol);
}

// ═══════════════════════════════════════════════════════════════════════════
// How fast parameters move along a section
// ═══════════════════════════════════════════════════════════════════════════

/// Vectors whose hull, with their opposites, holds every derivative of a curve.
std::vector<xyz> hodograph(const laika_cpp::Curve& c) {

    if (c.kind() == laika_cpp::Curve::Kind::Line)
        return {xyz(c.x())};

    if (is_conic(c)) {
        const xyz a = xyz(c.x()) * c.radius();
        const xyz b = xyz(c.y()) * second_radius(c);

        return {a + b, a - b};
    }

    if (c.kind() != laika_cpp::Curve::Kind::Nurbs || c.nurbs().is_rational())
        return {{1e150, 0, 0}, {0, 1e150, 0}, {0, 0, 1e150}};

    const NurbsCurve& n = c.nurbs();
    std::vector<xyz> out;

    for (int i = 0; i + 1 < n.cv_count(); ++i) {
        const double span = n.m_nurbsknot[i + n.degree()] - n.m_nurbsknot[i];

        if (span > 0.0)
            out.push_back((xyz(n.get_cv(i + 1)) - xyz(n.get_cv(i))) * (n.degree() / span));
    }

    return out;
}

/// The most the distance from an axis changes along a circle, at most across.
double circle_drift(const Surface& f, const laika_cpp::Curve& c, double across) {

    const xyz z(f.z());
    const xyz d = xyz(c.origin()) - xyz(f.origin());
    const double off = (d - z * d.dot(z)).length();
    const double tilt = xyz(c.z()).cross(z).length();

    if (off < 0.25 * c.radius() && tilt < 0.5)
        return std::min(across, 2.0 * (off + c.radius() * tilt * tilt));

    return across;
}

/// The most each parameter's foot on a surface moves per unit of the parameter of a curve on it.
std::array<double, 2> foot_paces(const Surface& f, const laika_cpp::Curve& c) {

    const xyz x(f.x());
    const xyz y(f.y());
    const xyz z(f.z());
    xyz most{};
    double across = 0.0;

    for (const xyz& h : hodograph(c)) {
        const xyz v{std::abs(h.dot(x)), std::abs(h.dot(y)), std::abs(h.dot(z))};
        most = {std::max(most[0], v[0]), std::max(most[1], v[1]), std::max(most[2], v[2])};
        across = std::max(across, std::hypot(v[0], v[1]));
    }

    if (f.kind() == Surface::Kind::Plane)
        return {most[0], most[1]};

    if (f.kind() == Surface::Kind::Cylinder)
        return {across, most[2]};

    double out = across;

    if (c.kind() == laika_cpp::Curve::Kind::Circle)
        out = circle_drift(f, c, across);

    if (f.kind() == Surface::Kind::Cone)
        return {
            across,
            out * std::abs(std::sin(f.minor())) + most[2] * std::abs(std::cos(f.minor()))
        };

    return {across, std::hypot(out, most[2])};
}

// ═══════════════════════════════════════════════════════════════════════════
// Closed-form sections trimmed to both faces
// ═══════════════════════════════════════════════════════════════════════════

/// Where a section is cut.
struct SectionCuts {
    std::vector<double> cuts{}; // Parameters to cut at.
    std::vector<double> kept{}; // Cuts that keep a vertex.
    bool seamed = false; // Whether the section crosses a seam where its range starts.
    bool has_inside = false; // Whether any of it lies in both faces.
};

/// A line of constant parameter a section is cut at.
struct Seam {
    int side = 0; // Side it is on.
    int d = 0; // Direction of the parameter.
    double angle = 0.0; // Value of the parameter.
    bool walked = false; // Whether only walked sections are cut, and keep a vertex.
};

/// The range of a parameter of a face.
struct ParameterRange {
    double lo = 0.0; // Lower bound.
    double hi = 0.0; // Upper bound.
    double period = 0.0; // Period, or 0.
    double slack = 0.0; // Distance from a bound that is rounding.
};

/// Trims closed-form sections of two recognised surfaces to both faces.
struct AnalyticTrim {
    static constexpr int grid_n = 256; // Samples along a section.
    const Context& c; // The pair.
    std::array<Surface, 2> form{}; // Analytic forms.
    std::vector<Seam> seams{}; // Seams sections are cut at.
    std::array<std::array<ParameterRange, 2>, 2> box{}; // Ranges of both faces.
    double rec_fit = 0.0; // Distance the recognised forms may be off the surfaces.

    /// Take the forms, their ranges and seams; false where a surface has no form.
    bool init() {

        for (int s = 0; s < 2; ++s) {
            const Side& side = side_of(c, 2 * s);

            if (side.analytic) {
                form[s] = side.form;
            } else {
                form[s] = Surface::recognized(side.nurbs(), 1e-10 * side.size);
                rec_fit += 1e-10 * side.size;
            }

            if (form[s].kind() == Surface::Kind::Nurbs)
                return false;
        }

        for (int s = 0; s < 2; ++s)
            for (int d = 0; d < 2; ++d) {
                const Side& side = side_of(c, 2 * s);
                const std::pair<double, double> domain = form[s].domain(d);
                const double span = domain.second - domain.first;
                const double period = form[s].period(d);

                if (period > 0 && span > 0.9 * period && !(side.analytic && !side.closed[d]))
                    seams.push_back({s, d, domain.first, false});

                if (origin_cut(
                    side,
                    form[1 - s],
                    s,
                    d
                ))
                    seams.push_back({s, d, 0.0, true});

                box[s][d] = {domain.first, domain.second, period, 1e-9 * span};
            }

        return true;
    }

    /// One of two parameters.
    static double value_of(const std::pair<double, double>& uv, int d) {

        if (d)
            return uv.second;

        return uv.first;
    }

    /// How far a parameter lies inside its range, negative outside.
    double inside(int s, int d, const std::pair<double, double>& uv) const {

        const ParameterRange& range = box[s][d];
        const double w = value_of(uv, d);

        if (range.period > 0 && w > range.hi)
            return range.slack + -std::min(w - range.hi, range.lo + range.period - w);

        return range.slack + std::min(w - range.lo, range.hi - w);
    }

    /// The parameters of a point on both forms.
    std::array<std::pair<double, double>, 2> parameters(const xyz& p) const {
        return {form[0].closest_parameters(p), form[1].closest_parameters(p)};
    }

    /// How far a point lies inside both faces, negative outside.
    double least(const std::array<std::pair<double, double>, 2>& uv) const {

        const double a = std::min(inside(0, 0, uv[0]), inside(0, 1, uv[0]));
        const double b = std::min(inside(1, 0, uv[1]), inside(1, 1, uv[1]));

        return std::min(a, b);
    }

    /// Whether a point lies inside both faces by more than rounding.
    bool strictly(const std::array<std::pair<double, double>, 2>& uv) const {

        for (int s = 0; s < 2; ++s)
            for (int d = 0; d < 2; ++d)
                if (!(inside(s, d, uv[s]) > box[s][d].slack))
                    return false;

        return true;
    }

    /// How far the point of a section at t lies inside both faces.
    double both(const intersection_analytic::Section& s, double t) const {
        return least(parameters(s.curve.point(t)));
    }

    /// Which bound of a face a point lies on in a direction, 0 the lower, 1 the upper, else -1.
    int beside(int s, int d, const xyz& p) const {

        const ParameterRange& range = box[s][d];
        const double w = value_of(form[s].closest_parameters(p), d);
        double turn = 1e300;

        if (range.period > 0)
            turn = range.period;

        if (std::abs(std::remainder(w - range.lo, turn)) <= range.slack)
            return 0;

        if (std::abs(std::remainder(w - range.hi, turn)) <= range.slack)
            return 1;

        return -1;
    }

    /// The radius a parameter turns about.
    double arm_of(int s, int d, const std::pair<double, double>& uv) const {

        const Surface& f = form[s];
        const Surface::Kind kind = f.kind();

        if (kind == Surface::Kind::Cylinder)
            return f.radius();

        if (kind == Surface::Kind::Cone)
            return std::abs(f.radius() + uv.second * std::sin(f.minor()));

        if (d && kind == Surface::Kind::Torus)
            return f.minor();

        if (d)
            return f.radius();

        if (kind == Surface::Kind::Sphere)
            return f.radius() * std::cos(uv.second);

        return std::abs(f.radius() + f.minor() * std::cos(uv.second));
    }

    /// The least distance in space between a point and one whose parameter is off by a step.
    double travel(
        int s,
        int d,
        const std::pair<double, double>& uv,
        double by
    ) const {

        const Surface::Kind kind = form[s].kind();
        const bool ruled = kind == Surface::Kind::Cylinder || kind == Surface::Kind::Cone;

        if (kind == Surface::Kind::Plane || (d && ruled))
            return std::abs(by);

        const double arm = arm_of(s, d, uv);

        if (!(arm > 1e3 * c.tol))
            return 0.0;

        return 0.99 * arm * std::sin(std::min(std::abs(by), std::numbers::pi / 2));
    }

    /// Whether a section cannot close a gap of one parameter within reach of a sample.
    bool far(
        double pace,
        int side,
        int d,
        const std::pair<double, double>& uv,
        double by,
        double reach
    ) const {
        return travel(
            side,
            d,
            uv,
            by
        ) > 1.001 * pace * reach + 1e-3 * c.tol;
    }

    /// 1 where a section stays in both faces near a sample, -1 where it stays out, else 0.
    int stays(
        const std::array<std::array<double, 2>, 2>& pace,
        const std::array<std::pair<double, double>, 2>& uv,
        double reach
    ) const {

        bool in = true;

        for (int side = 0; side < 2; ++side)
            for (int d = 0; d < 2; ++d) {
                const ParameterRange& range = box[side][d];
                const double by = inside(side, d, uv[side]);
                const bool whole = range.period > 0 && range.hi - range.lo >= range.period;
                const bool settled = whole ||
                    far(
                        pace[side][d],
                        side,
                        d,
                        uv[side],
                        by,
                        reach
                    );

                if (settled && by < 0)
                    return -1;

                in = in && settled;
            }

        if (in)
            return 1;

        return 0;
    }

    /// The most the feet on both faces move per unit of the parameter of a curve.
    std::array<std::array<double, 2>, 2> paces_along(const laika_cpp::Curve& curve) const {
        return {foot_paces(form[0], curve), foot_paces(form[1], curve)};
    }

    /// Whether a section comes into both faces anywhere.
    bool enters_boxes(const laika_cpp::Curve& section) const {

        const std::array<std::array<double, 2>, 2> pace = paces_along(section);
        const double step = (section.domain().second - section.domain().first) / grid_n;
        std::vector<std::pair<double, double>> open = {section.domain()};

        while (!open.empty()) {
            const std::pair<double, double> range = open.back();
            open.pop_back();
            const double t = 0.5 * (range.first + range.second);
            const std::array<std::pair<double, double>, 2> uv = parameters(section.point(t));

            if (least(uv) >= 0 || range.second - range.first < step)
                return true;

            if (stays(pace, uv, 0.5 * (range.second - range.first)) == 0)
                open.insert(open.end(), {{range.first, t}, {t, range.second}});
        }

        return false;
    }

    /// How far in space a parameter lies inside its range, given its foot.
    double length_margin(
        int side,
        int d,
        const std::pair<double, double>& uv,
        const xyz& foot
    ) const {

        const double step = 1e-3 * (box[side][d].hi - box[side][d].lo);
        std::array<double, 2> next = {uv.first, uv.second};
        next[d] += step;
        const double length = form[side].point(next[0], next[1]).distance(foot);

        return (inside(side, d, uv) - box[side][d].slack) * length / step;
    }

    /// How far in space each parameter lies inside its range at t of a section.
    std::array<double, 4> length_margins(const intersection_analytic::Section& s, double t) const {

        const std::array<std::pair<double, double>, 2> uv = parameters(s.curve.point(t));
        std::array<double, 4> margins{};

        for (int side = 0; side < 2; ++side) {
            const xyz foot = form[side].point(uv[side].first, uv[side].second);

            for (int d = 0; d < 2; ++d)
                margins[2 * side + d] = length_margin(
                    side,
                    d,
                    uv[side],
                    foot
                );
        }

        return margins;
    }

    /// The parameter, of the four on both faces, that lies least inside its range at t.
    int shortest_at(const intersection_analytic::Section& s, double t, double& margin) const {

        const std::array<double, 4> margins = length_margins(s, t);
        const int k = static_cast<int>(
            std::min_element(margins.begin(), margins.end()) - margins.begin()
        );
        margin = margins[k];

        return k;
    }

    /// How far in space parameter k of the four lies inside its range at t.
    double own_margin(const intersection_analytic::Section& s, int k, double t) const {

        const std::pair<double, double> uv = form[k / 2].closest_parameters(s.curve.point(t));

        return length_margin(
            k / 2,
            k % 2,
            uv,
            form[k / 2].point(uv.first, uv.second)
        );
    }

    /// Whether one of the surfaces is singular at a point.
    bool singular(const laika_cpp::Point& p) const {

        for (const Surface& f : form) {
            const std::pair<double, double> uv = f.closest_parameters(p);
            const std::vector<Vector> d = f.evaluate(uv.first, uv.second, 1);

            if (std::min(d[1].magnitude(), d[2].magnitude()) <=
                1e-9 * std::max(d[1].magnitude(), d[2].magnitude()))
                return true;
        }

        return false;
    }
};

/// Tells whether a closed-form section is wanted, as it comes into both faces.
struct EntersBoxes {
    const AnalyticTrim& trim; // The trim.

    /// Whether a section comes into both faces.
    bool operator()(const laika_cpp::Curve& section) const {
        return trim.enters_boxes(section);
    }
};

/// Tells whether every parameter of a section lies inside its range by a length.
struct MarginAbove {
    const AnalyticTrim& trim; // The trim.
    const intersection_analytic::Section& s; // The section.
    double limit = 0.0; // The length.

    /// Whether that holds at t.
    bool operator()(double t) const {

        double margin = 0.0;
        trim.shortest_at(s, t, margin);

        return margin >= limit;
    }
};

/// Tells whether a section lies in both faces.
struct InBoth {
    const AnalyticTrim& trim; // The trim.
    const intersection_analytic::Section& s; // The section.

    /// Whether that holds at t.
    bool operator()(double t) const {
        return trim.both(s, t) >= 0;
    }
};

/// Tells whether one parameter of a section lies inside its range.
struct OwnInside {
    const AnalyticTrim& trim; // The trim.
    const intersection_analytic::Section& s; // The section.
    int k = 0; // The parameter, of the four on both faces.

    /// Whether that holds at t.
    bool operator()(double t) const {
        return trim.own_margin(s, k, t) >= 0;
    }
};

/// The parameter where a condition that holds at lo stops holding before hi.
template <class Low>
double bisect(double lo, double hi, const Low& low) {

    for (int it = 0; it < 60; ++it) {
        const double middle = 0.5 * (lo + hi);

        if (low(middle)) {
            if (lo == middle)
                break;

            lo = middle;
        } else {
            if (hi == middle)
                break;

            hi = middle;
        }
    }

    return 0.5 * (lo + hi);
}

/// How a section stays in or out of both faces near a sample.
struct StaysInBoxes {
    const AnalyticTrim& trim; // The trim.
    const std::array<std::array<double, 2>, 2>& pace; // How fast its feet move.

    /// 1 where it stays in within reach, -1 where it stays out, else 0.
    int operator()(const std::array<std::pair<double, double>, 2>& uv, double reach) const {
        return trim.stays(pace, uv, reach);
    }
};

/// The signed distance of parameters from a seam.
struct SeamDistance {
    const AnalyticTrim& trim; // The trim.
    const Seam& seam; // The seam.

    /// The distance at the parameters of a sample.
    double operator()(const std::array<std::pair<double, double>, 2>& uv) const {

        const double w = AnalyticTrim::value_of(uv[seam.side], seam.d);

        return std::remainder(w - seam.angle, trim.box[seam.side][seam.d].period);
    }
};

/// Tells whether a section stays clear of a seam near a sample.
struct ClearOfSeam {
    const SeamDistance& off; // Distance from the seam.
    double pace = 0.0; // How fast the parameter's foot moves.

    /// 1 where it stays clear within reach, else 0.
    int operator()(const std::array<std::pair<double, double>, 2>& uv, double reach) const {

        const Seam& seam = off.seam;

        return static_cast<int>(off.trim.far(
            pace,
            seam.side,
            seam.d,
            uv[seam.side],
            off(uv),
            reach
        ));
    }
};

/// Tells whether a section is on the side of a seam it started on.
struct SameSide {
    const SeamDistance& off; // Distance from the seam.
    const intersection_analytic::Section& s; // The section.
    bool under = false; // Whether it started under the seam.

    /// Whether that holds at t.
    bool operator()(double t) const {
        return (off(off.trim.parameters(s.curve.point(t))) < 0) == under;
    }
};

/// Finds where a closed-form section leaves the faces and crosses their seams.
struct CutCollector {
    const AnalyticTrim& trim; // The trim.
    const intersection_analytic::Section& s; // The section.
    SectionCuts& sc; // Cuts found.
    double t0 = 0.0; // Start of the section.
    double t1 = 0.0; // End of the section.
    std::array<std::array<double, 2>, 2> pace{}; // How fast its feet move.
    std::vector<std::optional<std::array<std::pair<double, double>, 2>>>
        samples{}; // Feet of the samples asked for.
    std::vector<int> sign{}; // 1 at samples known inside both faces, -1 outside, else 0.

    /// Take a section.
    CutCollector(
        const AnalyticTrim& trimmed,
        const intersection_analytic::Section& section,
        SectionCuts& cuts
    )
        : trim(trimmed),
        s(section),
        sc(cuts),
        pace(trimmed.paces_along(section.curve)),
        samples(AnalyticTrim::grid_n + 1) {

        t0 = s.curve.domain().first;
        t1 = s.curve.domain().second;
    }

    /// The parameter of a sample.
    double at(int k) const {
        return t0 + (t1 - t0) * k / AnalyticTrim::grid_n;
    }

    /// The feet of a sample.
    const std::array<std::pair<double, double>, 2>& sample(int k) {

        if (!samples[k])
            samples[k] = trim.parameters(s.curve.point(at(k)));

        return *samples[k];
    }

    /// What a rule tells of the samples, each asked for as many around it as it can.
    template <class Settles>
    std::vector<int> settled(const Settles& settles) {

        constexpr int n = AnalyticTrim::grid_n;
        std::vector<int> found(n + 1, 0);
        std::vector<std::array<int, 2>> open = {{0, n}};

        while (!open.empty()) {
            const std::array<int, 2> range = open.back();
            open.pop_back();

            if (range[0] > range[1])
                continue;

            const int k = (range[0] + range[1]) / 2;
            const double reach = (std::max(k - range[0], range[1] - k) + 1) * (t1 - t0) / n;
            const int told = settles(sample(k), reach);

            if (told)
                std::fill(found.begin() + range[0], found.begin() + range[1] + 1, told);
            else
                open.insert(open.end(), {{range[0], k - 1}, {k + 1, range[1]}});
        }

        return found;
    }

    /// Whether a sample lies in both faces.
    bool within(int k) {

        if (sign[k])
            return sign[k] > 0;

        return trim.least(sample(k)) >= 0;
    }

    /// Cut where the section leaves the faces between a parameter inside and one outside.
    void add_exit(double in, double out) {

        const double limit = -0.1 * trim.c.tol;
        double end = 0.0;

        if (MarginAbove{trim, s, limit}(out))
            end = bisect(in, out, InBoth{trim, s});
        else
            end = bisect(in, out, MarginAbove{trim, s, limit});

        double margin = 0.0;
        const int k = trim.shortest_at(s, end, margin);

        if (trim.own_margin(s, k, in) >= -1e-12 * trim.c.size)
            end = bisect(in, end, OwnInside{trim, s, k});

        sc.cuts.push_back(end);
    }

    /// Whether the section comes nearer the faces at a sample than at its neighbours.
    bool peaks(int k) {

        const double here = trim.least(sample(k));
        double before = -1e300;
        double after = -1e300;

        if (k > 0)
            before = trim.least(sample(k - 1));

        if (k < AnalyticTrim::grid_n)
            after = trim.least(sample(k + 1));

        return here >= before && here >= after && (here > before || here > after);
    }

    /// Cut where the section dips into the faces around a sample outside them.
    void dip_in(int k) {

        const double first = at(std::max(k - 1, 0));
        const double last = at(std::min(k + 1, AnalyticTrim::grid_n));
        double lo = first;
        double hi = last;

        for (int it = 0; it < 60; ++it) {
            const double m1 = hi - golden * (hi - lo);
            const double m2 = lo + golden * (hi - lo);
            const std::array<std::pair<double, double>, 2> uv = trim.parameters(s.curve.point(m1));

            if (trim.stays(pace, uv, hi - m1) < 0)
                return;

            if (trim.least(uv) > trim.both(s, m2))
                hi = m2;
            else
                lo = m1;
        }

        const double top = 0.5 * (lo + hi);

        if (!(trim.both(s, top) >= 0))
            return;

        sc.has_inside = true;
        add_exit(top, first);
        add_exit(top, last);
    }

    /// Cut where the section leaves the faces.
    void cut_exits() {

        constexpr int n = AnalyticTrim::grid_n;
        sign = settled(StaysInBoxes{trim, pace});

        for (int k = 0; k <= n; ++k)
            sc.has_inside = sc.has_inside || within(k);

        for (int k = 0; k <= n; ++k) {
            const bool in = within(k);

            if (k < n && in && !within(k + 1))
                add_exit(at(k), at(k + 1));
            else if (k < n && !in && within(k + 1))
                add_exit(at(k + 1), at(k));

            if (!sign[k] && !in && peaks(k))
                dip_in(k);
        }
    }

    /// A stretch of the section with its distances from a seam.
    struct SeamStretch {
        double lo = 0.0; // Start.
        double g0 = 0.0; // Distance from the seam at the start.
        double hi = 0.0; // End.
        double g1 = 0.0; // Distance from the seam at the end.
        int depth = 0; // Times halved.
    };

    /// Cut where a stretch crosses a seam, halved while it is far off and turns fast.
    void cross_seam(const SeamDistance& off, const SeamStretch& whole) {

        std::vector<SeamStretch> open = {whole};
        const double period = trim.box[off.seam.side][off.seam.d].period;

        while (!open.empty()) {
            const SeamStretch at = open.back();
            open.pop_back();
            const bool near = std::abs(at.g0) < 1.0 && std::abs(at.g1) < 1.0;
            const bool distant = std::max(std::abs(at.g0), std::abs(at.g1)) >= 1.0;

            if (distant && std::abs(std::remainder(at.g1 - at.g0, period)) > 0.5 && at.depth < 40) {
                const double mid = 0.5 * (at.lo + at.hi);
                const double gm = off(trim.parameters(s.curve.point(mid)));
                open.push_back({mid, gm, at.hi, at.g1, at.depth + 1});
                open.push_back({at.lo, at.g0, mid, gm, at.depth + 1});
            } else if (near && (at.g0 < 0) != (at.g1 < 0)) {
                sc.cuts.push_back(bisect(at.lo, at.hi, SameSide{off, s, at.g0 < 0}));

                if (off.seam.walked)
                    sc.kept.push_back(sc.cuts.back());
            }
        }
    }

    /// Cut where the section crosses a seam.
    void cut_seam(const Seam& seam) {

        constexpr int n = AnalyticTrim::grid_n;
        const SeamDistance off{trim, seam};
        const double first = off(sample(0));
        const double last = off(sample(n));
        const bool turns = s.curve.is_closed() && std::abs(first) < 1.0 &&
            (first < 0) != (last < 0);
        sc.seamed = sc.seamed || std::abs(first) <= 1e-9 || turns;

        if (seam.walked && std::abs(first) <= 1e-9)
            sc.kept.push_back(t0);

        if (seam.walked && std::abs(last) <= 1e-9)
            sc.kept.push_back(t1);

        const std::vector<int> clear = settled(ClearOfSeam{off, pace[seam.side][seam.d]});

        for (int k = 0; k < n; ++k)
            if (!clear[k] && !clear[k + 1])
                cross_seam(off, {at(k), off(sample(k)), at(k + 1), off(sample(k + 1)), 0});
    }

    /// Find every cut.
    void collect() {

        sc.cuts = {t0, t1};
        cut_exits();

        for (const Seam& seam : trim.seams)
            if (!seam.walked || s.curve.kind() == laika_cpp::Curve::Kind::Nurbs)
                cut_seam(seam);
    }
};

/// Puts the pieces of a cut section that lie in both faces into a result.
struct PieceEmitter {
    const AnalyticTrim& trim; // The trim.
    const Context& c; // The pair.
    const intersection_analytic::Section& s; // The section.
    SectionCuts& sc; // Its cuts.
    double first = 0.0; // Start of the section.
    double last = 0.0; // End of the section.
    bool analytic = false; // Whether both faces are analytic.
    bool origin = false; // Whether the section has an origin of its own.
    double start = 0.0; // That origin.
    bool swept = false; // Whether the section was swept from its ends.

    /// Whether the section is an ellipse two cylinders share.
    bool shared_ellipse() const {

        const bool cylinders = trim.form[0].kind() == Surface::Kind::Cylinder &&
            trim.form[1].kind() == Surface::Kind::Cylinder;

        return analytic && cylinders && s.curve.kind() == laika_cpp::Curve::Kind::Ellipse;
    }

    /// Whether the section is cut nowhere but at its ends.
    bool uncut() const {

        for (double t : sc.cuts)
            if (!(std::min(t - first, last - t) <= 1e-8 * (last - first)))
                return false;

        return true;
    }

    /// Cut the section at its origin.
    void cut_at_origin(double t) {

        origin = true;
        start = t;
        sc.cuts.push_back(t);
        std::sort(sc.cuts.begin(), sc.cuts.end());
    }

    /// The origin of an ellipse two cylinders share, toward the bisector of their axes.
    double ellipse_origin() const {

        const Vector sum = direction(trim.form[0].z() + trim.form[1].z());
        const Vector difference = direction(trim.form[0].z() - trim.form[1].z());
        Vector x = sum;

        if (std::abs(s.curve.z().dot(sum)) > std::abs(s.curve.z().dot(difference)))
            x = difference;

        const laika_cpp::Point o = s.curve.origin();
        const double r = s.curve.radius();
        const laika_cpp::Point toward(o[0] + x[0] * r, o[1] + x[1] * r, o[2] + x[2] * r);

        return laika_cpp::Curve::wrapped(
            s.curve.closest_parameter(toward),
            first,
            s.curve.period()
        );
    }

    /// The kind of implicit form of a sphere, cylinder or cone, else 0.
    static int round_kind(const Surface& f) {

        if (is_quadric(f))
            return analytic_implicit(f).kind;

        return 0;
    }

    /// Cut a whole conic of a plane and a quadric at its origin.
    void cut_at_conic_origin() {

        if (!analytic || sc.seamed || !uncut() || !(s.curve.period() > 0) || !s.curve.is_closed())
            return;

        for (int flat = 0; flat < 2 && !origin; ++flat) {
            const Surface& plane = trim.form[flat];
            const Surface& round = trim.form[1 - flat];
            laika_cpp::Point at;

            if (plane.kind() != Surface::Kind::Plane)
                continue;

            if (!bop::conic_origin(
                plane.origin(),
                plane.z(),
                round_kind(round),
                round.origin(),
                round.z(),
                round.radius(),
                s.curve.point_at(first),
                at
            ))
                continue;

            const double t = laika_cpp::Curve::wrapped(
                s.curve.closest_parameter(at),
                first,
                s.curve.period()
            );

            if (!(s.curve.point_at(t).distance(at) > c.tol))
                cut_at_origin(t);
        }
    }

    /// Whether a closed section of two quadrics was swept from its ends over the angle of one.
    bool is_swept() const {

        const Surface& a = trim.form[0];
        const Surface& b = trim.form[1];

        if (s.curve.kind() != laika_cpp::Curve::Kind::Nurbs || (!c.a.analytic && !c.b.analytic))
            return false;

        if (!is_quadric(a) || !is_quadric(b))
            return false;

        if (a.kind() == Surface::Kind::Cylinder && b.kind() == Surface::Kind::Cylinder)
            return false;

        if (!(s.curve.point_at(first).distance(s.curve.point_at(last)) <= c.tol))
            return false;

        return uncut() || trim.singular(s.curve.point_at(first));
    }

    /// Join the first and the last piece of a closed section that is cut elsewhere only.
    void join_ends() {

        std::vector<double>& cuts = sc.cuts;

        if (cuts.size() <= 2 || sc.seamed || !(s.curve.period() > 0) || !s.curve.is_closed())
            return;

        if (!(std::min(cuts[1] - first, last - cuts[cuts.size() - 2]) > 1e-8 * (last - first)))
            return;

        if (trim.singular(s.curve.point_at(first)))
            return;

        cuts.erase(cuts.begin());
        cuts.back() = cuts.front() + s.curve.period();
    }

    /// Whether the section has a vertex at a cut whatever else meets there.
    bool keeps_vertex(double t) const {

        if (origin && std::abs(std::remainder(t - start, s.curve.period())) <= 1e-12)
            return true;

        if (swept && (t == first || t == last))
            return true;

        return std::find(sc.kept.begin(), sc.kept.end(), t) != sc.kept.end();
    }

    /// Whether a tangent piece runs along one bound of a face.
    bool along_bound(double a, double b) const {

        if (!s.tangent)
            return false;

        for (int side = 0; side < 2; ++side)
            for (int d = 0; d < 2; ++d) {
                const std::pair<double, double> domain = trim.form[side].domain(d);
                const double period = trim.form[side].period(d);
                const int bound = trim.beside(side, d, s.curve.point(a));
                bool along = bound >= 0 &&
                    !(period > 0 && domain.second - domain.first >= (1.0 - 1e-9) * period);

                for (int m = 1; m <= 8 && along; ++m)
                    along = trim.beside(side, d, s.curve.point(a + (b - a) * m / 8)) == bound;

                if (along)
                    return true;
            }

        return false;
    }

    /// Whether a piece is no section of the faces: too short, outside, or along a bound.
    bool dropped(double a, double b) const {

        const double mid = 0.5 * (a + b);

        if (b - a <= 1e-8 * (last - first) && !trim.strictly(trim.parameters(s.curve.point(mid))))
            return true;

        if (trim.both(s, mid) < 0)
            return true;

        const laika_cpp::Point middle = s.curve.point_at(mid);

        if (s.curve.point_at(a).distance(middle) + s.curve.point_at(b).distance(middle) <= c.tol)
            return true;

        return along_bound(a, b);
    }

    /// Whether a pcurve ends where the section does on a side.
    bool ends_there(
        const Side& side,
        const Curve2d& p,
        double a,
        double b
    ) const {

        const double size = std::hypot(side.box[1] - side.box[0], side.box[3] - side.box[2]);

        for (double t : {a, b}) {
            const laika_cpp::Point uv = p.point_at(t);
            std::array<double, 2> near{uv[0], uv[1]};

            if (uv_at(
                side,
                s.curve.point_at(t),
                &near,
                c.tol
            )
                .distance(uv) > 1e-6 * size)
                return false;
        }

        return true;
    }

    /// Put the piece between two cuts into the result; false where it cannot be made.
    bool emit_piece(double a, double b, Result& result) const {

        laika_cpp::Curve piece = s.curve;

        if (!piece.set_domain(a, b))
            return false;

        if (!c.a.analytic && !c.b.analytic)
            piece = laika_cpp::Curve(piece.nurbs());

        const std::array<const Curve2d*, 2> whole = {&s.on_a, &s.on_b};
        std::array<Curve2d, 2> on;
        std::array<const Curve2d*, 2> given{};

        for (int k = 0; k < 2; ++k) {
            const Side& side = side_of(c, 2 * k);

            if (side.analytic &&
                pcurve_piece(
                    *whole[k],
                    side,
                    a,
                    b,
                    on[k]
                ) &&
                ends_there(
                    side,
                    on[k],
                    a,
                    b
                ))
                given[k] = &on[k];
        }

        Curve curve;

        if (!exact_curve(
            c,
            piece,
            given,
            s.fit + trim.rec_fit,
            curve
        ))
            return false;

        if (curve.tolerance > std::max(c.tol, 1e-6 * c.size))
            return false;

        curve.bound = {keeps_vertex(a), keeps_vertex(b)};
        result.curves.push_back(std::move(curve));

        return true;
    }

    /// Put every piece into the result; false where one cannot be made.
    bool emit(Result& result) {

        std::sort(sc.cuts.begin(), sc.cuts.end());

        if (shared_ellipse()) {
            cut_at_origin(ellipse_origin());
        } else {
            cut_at_conic_origin();
            swept = is_swept();
        }

        join_ends();

        for (size_t k = 0; k + 1 < sc.cuts.size(); ++k)
            if (!dropped(sc.cuts[k], sc.cuts[k + 1]) &&
                !emit_piece(sc.cuts[k], sc.cuts[k + 1], result))
                return false;

        return true;
    }
};

/// Where two sections cross each other, with the parameters on both.
std::vector<curve_intersection::Hit> crossings(
    const laika_cpp::Curve& a,
    const laika_cpp::Curve& b,
    double tol
) {
    if (a.kind() == laika_cpp::Curve::Kind::Nurbs && b.kind() == laika_cpp::Curve::Kind::Nurbs)
        return nurbs_crossings(a, b, tol);

    std::vector<curve_intersection::Hit> out;

    for (const laika_cpp::Point& p : conic_hits(a, b, tol))
        out.push_back({p, a.closest_parameter(p), b.closest_parameter(p), false});

    return out;
}

/// Cut two sections where they cross each other; a search that fails cuts them no further.
void cut_where_crossing(
    const laika_cpp::Curve& a,
    const laika_cpp::Curve& b,
    double tol,
    SectionCuts& in_a,
    SectionCuts& in_b
) {
    try {
        for (const curve_intersection::Hit& hit : crossings(a, b, tol)) {
            in_a.cuts.push_back(laika_cpp::Curve::wrapped(hit.a, a.domain().first, a.period()));
            in_b.cuts.push_back(laika_cpp::Curve::wrapped(hit.b, b.domain().first, b.period()));
        }
    } catch (const std::exception&) {
        return;
    }
}

/// Where every section is cut, by the faces, their seams and the other sections.
std::vector<SectionCuts> cut_sections(
    const AnalyticTrim& trim,
    const std::vector<intersection_analytic::Section>& curves
) {

    std::vector<SectionCuts> sections(curves.size());

    for (size_t i = 0; i < curves.size(); ++i) {
        CutCollector(trim, curves[i], sections[i]).collect();

        for (size_t j = 0; j < i && sections[i].has_inside; ++j)
            if (sections[j].has_inside)
                cut_where_crossing(
                    curves[i].curve,
                    curves[j].curve,
                    trim.c.tol,
                    sections[i],
                    sections[j]
                );
    }

    return sections;
}

/// Put the points where two recognised surfaces touch inside both faces into a result.
void put_touches(
    const AnalyticTrim& trim,
    const Context& c,
    const std::vector<intersection_analytic::Hit>& hits,
    Result& result
) {
    for (const intersection_analytic::Hit& hit : hits)
        if (trim.least(trim.parameters(hit.point)) >= 0)
            result.points.push_back({
                hit.point,
                uv_at(
                    c.a,
                    hit.point,
                    nullptr,
                    c.tol
                ),
                uv_at(
                    c.b,
                    hit.point,
                    nullptr,
                    c.tol
                ),
                c.tol
            });
}

/// Put the closed-form sections of two recognised surfaces into a result; false where none applies.
bool closed_form(const Context& c, Result& result) {

    AnalyticTrim trim{c};

    if (!trim.init())
        return false;

    const double slack = std::clamp(trim.rec_fit, 1e-13, c.tol);
    const intersection_analytic::Result exact = intersection_analytic::surface_surface(
        trim.form[0],
        trim.form[1],
        c.tol,
        slack,
        EntersBoxes{trim}
    );

    if (!exact.done || exact.coincident)
        return false;

    std::vector<SectionCuts> sections = cut_sections(trim, exact.curves);

    for (size_t i = 0; i < exact.curves.size(); ++i) {
        const intersection_analytic::Section& s = exact.curves[i];
        const bool analytic = c.a.analytic && c.b.analytic;
        PieceEmitter pieces{
            trim,
            c,
            s,
            sections[i],
            s.curve.domain().first,
            s.curve.domain().second,
            analytic
        };

        if (!pieces.emit(result))
            return false;
    }

    put_touches(
        trim,
        c,
        exact.points,
        result
    );
    result.certified = true;

    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
// Walked sections cut
// ═══════════════════════════════════════════════════════════════════════════

/// A walked section as a polyline.
struct Polyline {
    std::vector<xyz> points{}; // Even samples.
    xyz lo{infinity, infinity, infinity}; // Lower corner of its box.
    xyz hi{-infinity, -infinity, -infinity}; // Upper corner of its box.
    double step = 0.0; // Longest half distance between a sample's neighbours.

    /// Sample a curve at n + 1 places.
    Polyline(const laika_cpp::Curve& curve, int n) {

        const std::pair<double, double> domain = curve.domain();
        points.reserve(n + 1);

        for (int k = 0; k <= n; ++k) {
            const xyz p(curve.point_at(domain.first + (domain.second - domain.first) * k / n));
            points.push_back(p);

            for (int a = 0; a < 3; ++a) {
                lo[a] = std::min(lo[a], p[a]);
                hi[a] = std::max(hi[a], p[a]);
            }
        }

        for (int k = 1; k < n; ++k)
            step = std::max(step, half_step(k));
    }

    /// Half the distance between the neighbours of a sample.
    double half_step(int k) const {
        return 0.5 * (points[k + 1] - points[k - 1]).length();
    }

    /// Whether another polyline is farther away than a step of this one.
    bool clear_of(const Polyline& other) const {

        for (int a = 0; a < 3; ++a)
            if (lo[a] - other.hi[a] > step || other.lo[a] - hi[a] > step)
                return true;

        return false;
    }

    /// The distance of a point from the polyline.
    double distance(const xyz& p) const {

        double least = infinity;

        for (size_t m = 0; m + 1 < points.size(); ++m)
            least = std::min(least, segment_gap(p, points[m], points[m + 1]));

        return least;
    }
};

/// Find where two sections cross near a parameter of the first; false where they do not.
bool find_crossing(
    const Curve& first,
    const Curve& second,
    double step,
    double& t
) {

    const NurbsCurve& a = first.curve.nurbs();
    const NurbsCurve& b = second.curve.nurbs();
    const double tol = first.tolerance + second.tolerance + 1e-7;
    double s = 0.0;
    double gap = infinity;

    for (int it = 0; it < 30 && gap > 0.1 * tol; ++it) {
        const double before = gap;
        s = b.closest_parameter(a.point_at(t));
        t = std::clamp(a.closest_parameter(b.point_at(s)), t - step, t + step);
        gap = a.point_at(t).distance(b.point_at(s));

        if (std::abs(before - gap) <= 1e-11 * (1.0 + gap))
            break;
    }

    const Vector ta = direction(a.tangent_at(t));
    const Vector tb = direction(b.tangent_at(s));

    if (!(gap <= tol) || !(ta.cross(tb).magnitude() > 0.1))
        return false;

    return std::min(s - b.domain_start(), b.domain_end() - s) >
        1e-3 * (b.domain_end() - b.domain_start());
}

/// Whether the distances at three samples dip as at a crossing, not as beside a curve.
bool dips_sharply(const std::vector<double>& d, int k, double length) {
    return !(
        d[k] > d[k - 1] || d[k] > d[k + 1] || d[k] > length ||
            std::max(d[k - 1], d[k + 1]) < 0.2 * length
    );
}

/// Add the parameters where a section is crossed by another.
void add_crossings(
    const std::vector<Curve>& curves,
    const std::vector<Polyline>& lines,
    size_t i,
    size_t j,
    std::vector<double>& cuts
) {

    const std::vector<xyz>& points = lines[i].points;
    const int n = static_cast<int>(points.size()) - 1;
    std::vector<double> d;

    for (const xyz& p : points)
        d.push_back(lines[j].distance(p));

    const NurbsCurve& a = curves[i].curve.nurbs();
    const double step = (a.domain_end() - a.domain_start()) / n;

    for (int k = 1; k < n; ++k) {
        if (!dips_sharply(d, k, lines[i].half_step(k)))
            continue;

        double t = a.domain_start() + k * step;

        if (find_crossing(
            curves[i],
            curves[j],
            step,
            t
        ))
            cuts.push_back(t);
    }
}

/// Put a section into a list in pieces between its cuts, or whole where it has none or one fails.
void put_pieces(
    const Context* c,
    const Curve& curve,
    const std::vector<double>& at,
    std::vector<Curve>& result
) {

    bool whole = at.size() <= 2;

    for (size_t k = 0; k + 1 < at.size() && !whole; ++k) {
        Curve piece = curve;
        whole = !trim(piece, at[k], at[k + 1]);

        if (whole)
            break;

        piece.closed = false;

        if (c) {
            piece.bound = {k > 0 || curve.bound[0], k + 2 < at.size() || curve.bound[1]};
            grow_tolerance(*c, piece);
        }

        result.push_back(std::move(piece));
    }

    if (whole)
        result.push_back(curve);
}

/// Cut walked sections of one pair that cross each other away from their ends.
void cut_crossings(std::vector<Curve>& curves) {

    std::vector<Polyline> lines;

    for (const Curve& curve : curves)
        lines.push_back(Polyline(curve.curve, 64));

    std::vector<std::vector<double>> cuts(curves.size());

    for (size_t i = 0; i < curves.size(); ++i)
        for (size_t j = 0; j < curves.size(); ++j)
            if (i != j && !lines[i].clear_of(lines[j]))
                add_crossings(
                    curves,
                    lines,
                    i,
                    j,
                    cuts[i]
                );

    std::vector<Curve> result;

    for (size_t i = 0; i < curves.size(); ++i) {
        const std::pair<double, double> domain = curves[i].curve.domain();
        const double e = 1e-3 * (domain.second - domain.first);
        std::vector<double> at = {domain.first};
        std::sort(cuts[i].begin(), cuts[i].end());

        for (double t : cuts[i])
            if (t > at.back() + e && t < domain.second - e)
                at.push_back(t);

        at.push_back(domain.second);
        put_pieces(
            nullptr,
            curves[i],
            at,
            result
        );
    }

    curves = std::move(result);
}

/// The signed distance of a pcurve's parameter from the angle origin.
double origin_distance(
    const Curve2d& on,
    int d,
    double period,
    double t
) {
    return std::remainder(on.point_at(t)[d], period);
}

/// Add the parameters where a pcurve passes the angle origin in direction d.
void add_origin_crossings(
    const Curve2d& on,
    int d,
    double period,
    const std::pair<double, double>& domain,
    std::vector<double>& at
) {

    constexpr int n = 64;
    const double span = domain.second - domain.first;

    for (int k = 0; k < n; ++k) {
        double a = domain.first + span * k / n;
        double b = domain.first + span * (k + 1) / n;
        const double g0 = origin_distance(
            on,
            d,
            period,
            a
        );
        const double g1 = origin_distance(
            on,
            d,
            period,
            b
        );

        if ((g0 < 0) == (g1 < 0) || std::abs(g0) > 1.0 || std::abs(g1) > 1.0 ||
            std::abs(g1 - g0) <= 1e-9 * period)
            continue;

        for (int it = 0; it < 60; ++it) {
            const double mid = 0.5 * (a + b);

            if ((origin_distance(
                on,
                d,
                period,
                mid
            ) < 0) == (g0 < 0))
                a = mid;
            else
                b = mid;
        }

        at.push_back(0.5 * (a + b));
    }
}

/// Cut walked sections where they pass an angle origin that keeps a vertex.
void cut_origins(const Context& c, std::vector<Curve>& curves) {

    std::vector<Curve> result;

    for (const Curve& curve : curves) {
        const std::pair<double, double> domain = curve.curve.domain();
        const std::array<const Curve2d*, 2> on = {&curve.pcurve_a, &curve.pcurve_b};
        std::vector<double> found;

        for (int s = 0; s < 2; ++s)
            for (int d = 0; d < 2; ++d) {
                const Side& side = side_of(c, 2 * s);

                if (origin_cut(
                    side,
                    side_of(c, 2 - 2 * s).form,
                    s,
                    d
                ))
                    add_origin_crossings(
                        *on[s],
                        d,
                        side.form.period(d),
                        domain,
                        found
                    );
            }

        std::sort(found.begin(), found.end());
        std::vector<double> at = {domain.first};

        for (double t : found)
            if (!(std::min(t - domain.first, domain.second - t) <=
                1e-6 * (domain.second - domain.first)))
                at.push_back(t);

        at.push_back(domain.second);
        put_pieces(
            &c,
            curve,
            at,
            result
        );
    }

    curves = std::move(result);
}

// ═══════════════════════════════════════════════════════════════════════════
// Where a closed form is trusted
// ═══════════════════════════════════════════════════════════════════════════

/// Whether two directions are parallel to rounding.
bool parallel_axes(const Vector& a, const Vector& b) {
    return a.cross(b).magnitude() <= 1e-12;
}

/// Whether a torus and another surface meet in circles alone, about one axis or mirrored.
bool exact_torus(const Surface& t, const Surface& o, double tol) {

    const Vector z = t.z().normalized();

    if (o.kind() == Surface::Kind::Plane)
        return parallel_axes(z, o.z().normalized());

    if (intersection_analytic::mirrored_tori(t, o, tol))
        return true;

    if (o.kind() != Surface::Kind::Sphere && !parallel_axes(z, o.z().normalized()))
        return false;

    const Vector d = o.origin() - t.origin();

    return (d - z * d.dot(z)).magnitude() <= 0.5 * tol;
}

/// Whether a vector is parallel to an axis, to rounding.
bool on_axis(const Vector& d, const Vector& axis) {
    return (d - axis * d.dot(axis)).magnitude() <= 1e-9 * (1.0 + d.magnitude());
}

/// Whether two cylinders or cones meet in lines and conics alone.
bool exact_round(const Surface& a, const Surface& b, double tol) {

    const bool cylinders = a.kind() == Surface::Kind::Cylinder &&
        b.kind() == Surface::Kind::Cylinder;
    const Vector d = b.origin() - a.origin();
    const Vector za = a.z().normalized();
    const Vector cross = za.cross(b.z().normalized());

    if (cross.magnitude() <= 1e-9)
        return cylinders || on_axis(d, za);

    if (!cylinders ||
        !(std::abs(a.radius() - b.radius()) <= 1e-13 * std::max(a.radius(), b.radius())))
        return false;

    return std::abs(d.dot(cross.normalized())) <= std::min(0.5 * tol, 1e-7);
}

/// Whether two analytic surfaces meet in lines and conics alone.
bool exact_algebraic(const Side& sa, const Side& sb, double tol) {

    if (!sa.elementary() || !sb.elementary())
        return false;

    const Surface& a = sa.form;
    const Surface& b = sb.form;

    if (a.kind() == Surface::Kind::Torus)
        return exact_torus(a, b, tol);

    if (b.kind() == Surface::Kind::Torus)
        return exact_torus(b, a, tol);

    if (a.kind() == Surface::Kind::Plane || b.kind() == Surface::Kind::Plane)
        return true;

    const bool sphere_a = a.kind() == Surface::Kind::Sphere;
    const bool sphere_b = b.kind() == Surface::Kind::Sphere;

    if (sphere_a && sphere_b)
        return true;

    if (sphere_a)
        return on_axis(b.origin() - a.origin(), b.z().normalized());

    if (sphere_b)
        return on_axis(b.origin() - a.origin(), a.z().normalized());

    return exact_round(a, b, tol);
}

/// A border of a face, or the point it shrinks to.
struct Border {
    laika_cpp::Curve curve; // The border.
    bool has_curve = false; // Whether there is one.
    laika_cpp::Point single; // The point.
    bool has_single = false; // Whether it is a point.
};

/// The circle about an axis at a height over a surface's origin, or the point it shrinks to.
Border circle_about(
    const Surface& f,
    double height,
    double rho,
    const std::pair<double, double>& range
) {

    Border border;
    const laika_cpp::Point centre = f.origin() + f.z() * height;

    if (std::abs(rho) <= 1e-12) {
        border.single = centre;
        border.has_single = true;

        return border;
    }

    Vector x = f.x();
    Vector y = f.y();

    if (!(rho >= 0.0)) {
        x = x * -1.0;
        y = y * -1.0;
    }

    border.curve = laika_cpp::Curve::circle(
        centre,
        x,
        y,
        std::abs(rho),
        range.first,
        range.second
    );
    border.has_curve = true;

    return border;
}

/// The line or circle of constant u of an elementary surface.
laika_cpp::Curve border_along_v(
    const Surface& f,
    double u,
    const std::pair<double, double>& range
) {

    const laika_cpp::Point o = f.origin();
    const Vector z = f.z();

    if (f.kind() == Surface::Kind::Plane)
        return laika_cpp::Curve::line(
            o + f.x() * u,
            f.y(),
            range.first,
            range.second
        );

    const Vector e = f.x() * std::cos(u) + f.y() * std::sin(u);

    if (f.kind() == Surface::Kind::Cylinder)
        return laika_cpp::Curve::line(
            o + e * f.radius(),
            z,
            range.first,
            range.second
        );

    if (f.kind() == Surface::Kind::Sphere)
        return laika_cpp::Curve::circle(
            o,
            e,
            z,
            f.radius(),
            range.first,
            range.second
        );

    if (f.kind() == Surface::Kind::Torus)
        return laika_cpp::Curve::circle(
            o + e * f.radius(),
            e,
            z,
            f.minor(),
            range.first,
            range.second
        );

    const Vector along = e * std::sin(f.minor()) + z * std::cos(f.minor());

    return laika_cpp::Curve::line(
        o + e * f.radius(),
        along,
        range.first,
        range.second
    );
}

/// The line or circle of constant v of an elementary surface.
Border border_along_u(const Surface& f, double v, const std::pair<double, double>& range) {

    const double r = f.radius();
    const double m = f.minor();
    Border border;
    border.has_curve = true;

    switch (f.kind()) {
    case Surface::Kind::Plane:
        border.curve = laika_cpp::Curve::line(
            f.origin() + f.y() * v,
            f.x(),
            range.first,
            range.second
        );
        return border;
    case Surface::Kind::Cylinder:
        border.curve = laika_cpp::Curve::circle(
            f.origin() + f.z() * v,
            f.x(),
            f.y(),
            r,
            range.first,
            range.second
        );
        return border;
    case Surface::Kind::Cone:
        return circle_about(
            f,
            v * std::cos(m),
            r + v * std::sin(m),
            range
        );
    case Surface::Kind::Sphere:
        return circle_about(
            f,
            r * std::sin(v),
            r * std::cos(v),
            range
        );
    default:
        return circle_about(
            f,
            m * std::sin(v),
            r + m * std::cos(v),
            range
        );
    }
}

/// The border of a side at a value of the parameter in direction d.
Border border_of(const Side& side, int d, double value) {

    const std::pair<double, double> range = {side.box[2 - 2 * d], side.box[3 - 2 * d]};
    Border border;

    if (!(range.second > range.first) || !side.elementary())
        return border;

    if (d)
        return border_along_u(side.form, value, range);

    border.curve = border_along_v(side.form, value, range);
    border.has_curve = true;

    return border;
}

/// Whether the control points of a curve tell that it stays farther from a point than reach.
bool hull_beyond(const NurbsCurve& curve, const laika_cpp::Point& p, double reach) {

    std::array<double, 3> lo{infinity, infinity, infinity};
    std::array<double, 3> hi{-infinity, -infinity, -infinity};

    for (int i = 0; i < curve.cv_count(); ++i) {
        if (!(curve.weight(i) > 0.0))
            return false;

        const laika_cpp::Point cv = curve.get_cv(i);

        for (int d = 0; d < 3; ++d) {
            lo[d] = std::min(lo[d], cv[d]);
            hi[d] = std::max(hi[d], cv[d]);
        }
    }

    for (int d = 0; d < 3; ++d)
        if (p[d] < lo[d] - reach || p[d] > hi[d] + reach)
            return true;

    return false;
}

/// Whether a curve comes within reach of a point.
bool curve_reaches(const laika_cpp::Curve& curve, const laika_cpp::Point& p, double reach) {

    const bool nurbs = curve.kind() == laika_cpp::Curve::Kind::Nurbs;

    if (nurbs && hull_beyond(curve.nurbs(), p, reach))
        return false;

    const std::pair<double, double> domain = curve.domain();

    if (curve
        .point_at(
            bop::parameter(
                curve,
                p,
                domain.first,
                domain.second
            )
        )
        .distance(p) <= reach)
        return true;

    if (!nurbs)
        return false;

    const std::vector<double> knots = curve.nurbs().get_span_vector();

    for (size_t s = 0; s + 1 < knots.size(); ++s)
        if (curve.point_at(0.5 * (knots[s] + knots[s + 1])).distance(p) <= reach)
            return true;

    return false;
}

/// Whether a section comes within reach of a point.
bool any_curve_reaches(const Result& result, const laika_cpp::Point& p, double reach) {

    for (const Curve& curve : result.curves)
        if (curve_reaches(curve.curve, p, reach))
            return true;

    return false;
}

/// Whether a section or a point of a result comes within reach of a point.
bool result_reaches(const Result& result, const laika_cpp::Point& p, double reach) {

    if (any_curve_reaches(result, p, reach))
        return true;

    for (const Point& at : result.points)
        if (at.point.distance(p) <= reach)
            return true;

    return false;
}

/// How far a section may be from a point both surfaces pass, at any angle.
double base_reach(const Context& c) {
    return std::max(100 * c.tol, 1e-6 * c.size);
}

/// A point of one side with its nearest point on the other within that side's box.
struct Foot {
    std::pair<double, double> uv; // Parameters of the nearest point.
    laika_cpp::Point point; // The nearest point.
    double distance = 0.0; // Distance between the two.
};

/// The nearest point of a side's box to a point.
Foot foot_in_box(const Side& side, const laika_cpp::Point& p) {

    std::pair<double, double> uv = side.form.closest_parameters(p);
    uv = side.form.adjusted(uv.first, uv.second, side.box);
    uv.first = std::clamp(uv.first, side.box[0], side.box[1]);
    uv.second = std::clamp(uv.second, side.box[2], side.box[3]);
    const laika_cpp::Point foot = side.form.point_at(uv.first, uv.second);

    return {uv, foot, foot.distance(p)};
}

/// Whether parameters lie inside a side's box by a ten-thousandth of it.
bool clearly_inside(const Side& side, const std::pair<double, double>& uv) {

    const std::array<double, 4>& box = side.box;
    const double eu = 1e-4 * (box[1] - box[0]);
    const double ev = 1e-4 * (box[3] - box[2]);
    const bool in_u = side.closed[0] || (uv.first > box[0] + eu && uv.first < box[1] - eu);
    const bool in_v = side.closed[1] || (uv.second > box[2] + ev && uv.second < box[3] - ev);

    return in_u && in_v;
}

/// The most the parameters of an elementary side move it.
std::array<double, 2> speeds(const Side& side) {

    const double r = std::abs(side.form.radius());
    const double m = std::abs(side.form.minor());

    switch (side.form.kind()) {
    case Surface::Kind::Plane:
        return {1.0, 1.0};
    case Surface::Kind::Cylinder:
        return {r, 1.0};
    case Surface::Kind::Cone:
        return {r + std::max(std::abs(side.box[2]), std::abs(side.box[3])), 1.0};
    case Surface::Kind::Sphere:
        return {r, r};
    default:
        return {r + m, m};
    }
}

/// Checks that a result of a closed form has a section wherever one side meets the other.
struct Verifier {
    static constexpr int n = 12; // Cells of the grid over a side, per direction.
    const Context& c; // The pair.
    const Result& result; // The result.
    int s = 0; // Side looked at.
    const Side& own; // That side.
    const Side& other; // The other side.

    /// Whether the result has a point both sides pass, given its parameters on both.
    bool has(
        const laika_cpp::Point& p,
        const std::pair<double, double>& on_own,
        const std::pair<double, double>& on_other,
        bool interior
    ) const {

        const std::vector<Vector> da = own.form.evaluate(on_own.first, on_own.second, 1);
        const std::vector<Vector> db = other.form.evaluate(on_other.first, on_other.second, 1);
        const Vector ca = da[2].cross(da[1]);
        const Vector cb = db[2].cross(db[1]);
        const double ma = ca.magnitude();
        const double mb = cb.magnitude();
        const double base = base_reach(c);

        if (!(ma > 1e-15) || !(mb > 1e-15))
            return result_reaches(result, p, base);

        const double sine = (ca * (1.0 / ma)).cross(cb * (1.0 / mb)).magnitude();

        if (sine < c.flat) {
            const bool empty = result.curves.empty() && result.points.empty();

            return !(interior && empty) || result_reaches(result, p, base);
        }

        return any_curve_reaches(result, p, std::max(base, 2.0 * c.tol / sine));
    }

    /// Whether the result has a point of this side if the other passes there.
    bool has_if_met(const laika_cpp::Point& p, const std::pair<double, double>& uv) const {

        const Foot foot = foot_in_box(other, p);

        return !(foot.distance <= c.tol) ||
            has(
                p,
                uv,
                foot.uv,
                false
            );
    }

    /// Whether the result has every corner of the side that lies on the other.
    bool has_corners() const {

        for (double u : {own.box[0], own.box[1]})
            for (double v : {own.box[2], own.box[3]})
                if (!has_if_met(own.form.point_at(u, v), {u, v}))
                    return false;

        return true;
    }

    /// The parameters of a point of a border.
    static std::pair<double, double> on_border(int d, double value, double t) {

        if (d)
            return {t, value};

        return {value, t};
    }

    /// Whether the result has every point where a border of the side meets the other.
    bool has_border(int d, double value) const {

        const Border border = border_of(own, d, value);

        if (border.has_single) {
            const bool on = foot_in_box(other, border.single).distance <= c.tol;

            return !on || result_reaches(result, border.single, base_reach(c));
        }

        if (!border.has_curve)
            return true;

        const double a = own.box[2 - 2 * d];
        const double b = own.box[3 - 2 * d];
        const intersection_analytic::Result hits = intersection_analytic::curve_surface(
            border.curve,
            other.form,
            c.tol
        );

        if (!hits.done)
            return false;

        if (hits.coincident) {
            for (double f : {0.25, 0.5, 0.75}) {
                const double t = a + f * (b - a);

                if (!has_if_met(border.curve.point_at(t), on_border(d, value, t)))
                    return false;
            }

            return true;
        }

        for (const intersection_analytic::Hit& hit : hits.points) {
            const double t = bop::parameter(
                border.curve,
                hit.point,
                a,
                b
            );
            const laika_cpp::Point p = border.curve.point_at(t);

            if (!(p.distance(hit.point) > c.tol) && !has_if_met(p, on_border(d, value, t)))
                return false;
        }

        return true;
    }

    /// Whether the result has every point where the borders of the side meet the other.
    bool has_borders() const {

        for (int d = 0; d < 2; ++d) {
            if (!has_border(d, own.box[2 * d]))
                return false;

            if (!own.closed[d] && !has_border(d, own.box[2 * d + 1]))
                return false;
        }

        return true;
    }

    /// Move parameters of the side toward the other by Newton steps on their distance.
    std::pair<double, double> approach(double u, double v) const {

        for (int it = 0; it < 8; ++it) {
            const std::vector<Vector> d = own.form.evaluate(u, v, 1);
            const laika_cpp::Point p(d[0][0], d[0][1], d[0][2]);
            const Foot foot = foot_in_box(other, p);
            const Vector diff = p - foot.point;

            if (diff.magnitude() <= 0.5 * c.tol)
                break;

            const Vector normal = other.form.normal_at(foot.uv.first, foot.uv.second).normalized();
            const double err = diff.dot(normal);
            const double gu = d[2].dot(normal);
            const double gv = d[1].dot(normal);
            const double denom = gu * gu + gv * gv;

            if (!(denom > 1e-30))
                break;

            u = std::clamp(u - err * gu / denom, own.box[0], own.box[1]);
            v = std::clamp(v - err * gv / denom, own.box[2], own.box[3]);
        }

        return {u, v};
    }

    /// Whether a place of the grid is no farther from the other side than its neighbours.
    static bool lowest(const std::array<std::array<double, n + 1>, n + 1>& gaps, int i, int j) {

        for (int di = std::max(0, i - 1); di <= std::min(n, i + 1); ++di)
            for (int dj = std::max(0, j - 1); dj <= std::min(n, j + 1); ++dj)
                if (!(gaps[di][dj] >= gaps[i][j]))
                    return false;

        return true;
    }

    /// Whether the result has the point the side comes to from parameters near the other.
    bool has_near(double u, double v) const {

        const std::pair<double, double> uv = approach(u, v);
        const laika_cpp::Point p = own.form.point_at(uv.first, uv.second);
        const Foot foot = foot_in_box(other, p);

        if (foot.distance > c.tol)
            return true;

        const bool interior = clearly_inside(own, uv) && clearly_inside(other, foot.uv);
        const laika_cpp::Point mid((xyz(p) + xyz(foot.point)) * 0.5);

        return has(
            mid,
            uv,
            foot.uv,
            interior
        );
    }

    /// Whether the result has every point a grid of the side finds near the other.
    bool has_interior() const {

        const std::array<double, 2> speed = speeds(own);
        const double du = (own.box[1] - own.box[0]) / n;
        const double dv = (own.box[3] - own.box[2]) / n;
        const double near = 0.5 * (speed[0] * du + speed[1] * dv) + 10.0 * c.tol;
        std::array<std::array<double, n + 1>, n + 1> gaps{};

        for (int i = 0; i <= n; ++i)
            for (int j = 0; j <= n; ++j)
                gaps[i][j] = implicit_gap(
                    other.implicit,
                    xyz(own.form.point_at(own.box[0] + i * du, own.box[2] + j * dv))
                );

        for (int i = 0; i <= n; ++i)
            for (int j = 0; j <= n; ++j) {
                if (gaps[i][j] > near || !lowest(gaps, i, j))
                    continue;

                if (!has_near(own.box[0] + i * du, own.box[2] + j * dv))
                    return false;
            }

        return true;
    }
};

/// Whether a result of a closed form has a section wherever the faces are found to meet.
bool analytic_verified(const Context& c, const Result& result) {

    for (const xyz& p : c.through)
        if (!result_reaches(result, laika_cpp::Point(p), base_reach(c)))
            return false;

    for (int s = 0; s < 2; ++s) {
        const Verifier verifier{c, result, s, side_of(c, 2 * s), side_of(c, 2 - 2 * s)};

        if (!verifier.other.implicit.kind)
            return false;

        if (!verifier.has_corners() || !verifier.has_borders() || !verifier.has_interior())
            return false;
    }

    return true;
}

}

// ═══════════════════════════════════════════════════════════════════════════
// Faces kept for all their pairs
// ═══════════════════════════════════════════════════════════════════════════

/// The faces of two operands, each prepared once.
struct FaceCache {

    /// One face.
    struct Entry {
        bool box_ready = false; // Whether raw_box is made.
        std::array<double, 4> raw_box{}; // Box of its pcurves.
        std::unique_ptr<side_detail::Side> side{}; // Its side, once asked for.
        double rec_tol = -1.0; // Tolerance its implicit form was recognised within.
    };

    std::array<const BRep*, 2> operands{}; // The operands.
    std::array<std::vector<Entry>, 2> entries{}; // Their faces.

    /// Whether a face is one of an operand.
    bool holds(int o, const BRep& brep, int face) const {
        return operands[o] == &brep && face >= 0 && face < static_cast<int>(entries[o].size());
    }

    /// The box of a face's pcurves.
    const std::array<double, 4>& get_box(int o, const BRep& brep, int face) {

        Entry& e = entries[o][face];

        if (!e.box_ready) {
            e.raw_box = uv_box(brep, face);
            e.box_ready = true;
        }

        return e.raw_box;
    }

    /// The side of a face, its implicit form recognised within tol.
    const Side& get_side(
        int o,
        const BRep& brep,
        int face,
        double tol
    ) {

        Entry& e = entries[o][face];

        if (!e.side) {
            e.side = std::make_unique<Side>(make_side(
                brep,
                face,
                get_box(o, brep, face),
                tol
            ));
            e.rec_tol = tol;
        } else if (!e.side->analytic && e.rec_tol != tol) {
            e.side->implicit = nurbs_implicit::recognize(e.side->nurbs(), tol);
            e.rec_tol = tol;
        }

        return *e.side;
    }
};

/// Make a cache of the faces of two operands, each face prepared once for all its pairs.
std::shared_ptr<FaceCache> make_cache(const BRep& a, const BRep& b) {

    std::shared_ptr<FaceCache> cache = std::make_shared<FaceCache>();
    cache->operands = {&a, &b};
    cache->entries[0].resize(a.face_count());
    cache->entries[1].resize(b.face_count());

    return cache;
}

namespace {

// ═══════════════════════════════════════════════════════════════════════════
// A pair of faces
// ═══════════════════════════════════════════════════════════════════════════

/// One face of a pair as given.
struct FaceRef {
    const BRep& brep; // Its operand.
    int face = -1; // Its index.
    int o = 0; // Which operand, 0 or 1.
    FaceCache* cache = nullptr; // Cache that holds the face, or null.
    double tolerance = 0.0; // Its tolerance with half the fuzzy value.

    /// Take a face, within at least the precision of points.
    FaceRef(
        const BRep& b,
        int f,
        int operand,
        FaceCache* kept,
        double fuzz
    )
        : brep(b),
        face(f),
        o(operand) {

        tolerance = std::max(brep.m_faces[face].tolerance, 1e-7) + fuzz;

        if (kept && kept->holds(o, brep, face))
            cache = kept;
    }

    /// Its surface.
    const Surface& form() const {
        return brep.m_surfaces[brep.m_faces[face].surface_index];
    }

    /// The box of its pcurves.
    std::array<double, 4> box() const {

        if (cache)
            return cache->get_box(o, brep, face);

        return uv_box(brep, face);
    }

    /// Its side, from the cache or made in own.
    const Side& side(double tol, Side& own) const {

        if (cache)
            return cache->get_side(
                o,
                brep,
                face,
                tol
            );

        own = make_side(
            brep,
            face,
            uv_box(brep, face),
            tol
        );

        return own;
    }
};

/// The measures for a pair of sides.
Context make_context(
    const Side& a,
    const Side& b,
    double tol,
    const std::vector<laika_cpp::Point>& through
) {

    const double small = std::max(1e-300, std::min(a.size, b.size));
    Context c{a, b};
    c.tol = tol;
    c.size = std::max(a.size, b.size);
    c.eps = 1e-14 * std::max(1.0, c.size);
    c.h0 = 0.02 * small;
    c.hmin = 1e-9 * small;
    c.hmax = 0.1 * small;
    c.through = std::vector<xyz>(through.begin(), through.end());

    return c;
}

/// How far a section may be from a seed, as the angle between the surfaces blurs it.
double seed_reach(const Context& c, const Seed& seed) {
    return std::max({100 * c.tol, 1e-6 * c.size, 2.0 * c.tol / std::max(seed.sine, c.flat)});
}

/// Whether a seed lies on none of the sections.
bool any_unwalked(const Context& c, const std::vector<Seed>& found, const Result& result) {

    for (const Seed& seed : found) {
        const double reach = seed_reach(c, seed);
        const laika_cpp::Point p(seed.node.p);
        bool on = false;

        for (size_t k = 0; k < result.curves.size() && !on; ++k)
            on = curve_reaches(result.curves[k].curve, p, reach + result.curves[k].tolerance);

        if (!on)
            return true;
    }

    return false;
}

/// Take the closed form where lines and conics are all there is; false where it does not stand.
bool take_algebraic(const Context& c, Result& result) {
    try {
        if (!closed_form(c, result))
            return false;

        for (const xyz& p : c.through)
            if (!result_reaches(result, laika_cpp::Point(p), base_reach(c)))
                return false;

        return true;
    } catch (const std::exception&) {
        return false;
    }
}

/// Take the closed form of two quadrics where it is verified; false where it does not stand.
bool take_verified(const Context& c, Result& result) {
    try {
        return closed_form(c, result) && analytic_verified(c, result);
    } catch (const std::exception&) {
        return false;
    }
}

/// Take the closed form where the seeds lie on its sections; false where it does not stand.
bool take_seeded(const Context& c, const std::vector<Seed>& found, Result& result) {
    try {
        if (!closed_form(c, result))
            return false;

        for (size_t i = 0; i < found.size(); i += found.size() / 24 + 1) {
            const Seed& seed = found[i];

            if (!(seed.sine < c.flat) &&
                !any_curve_reaches(result, laika_cpp::Point(seed.node.p), seed_reach(c, seed)))
                return false;
        }

        result.unwalked = any_unwalked(c, found, result);

        return true;
    } catch (const std::exception&) {
        return false;
    }
}

/// Whether a side is a plane, cylinder, cone or sphere.
bool plane_or_quadric(const Side& side) {
    return side.analytic && side.form.kind() <= Surface::Kind::Sphere;
}

/// Whether two analytic surfaces of one kind part nowhere by more than a fifth above the tolerance.
bool nearly_one(const Side& a, const Side& b, double tol) {

    if (!a.analytic || !b.analytic || !a.implicit.kind || a.implicit.kind != b.implicit.kind)
        return false;

    return covered(
        a,
        a.box,
        b,
        1.2 * tol
    ) > 0;
}

/// Add the points a section is known to pass to the seeds.
void add_through(
    const Context& c,
    const std::vector<laika_cpp::Point>& through,
    std::vector<Seed>& found
) {
    for (const laika_cpp::Point& p : through) {
        const std::pair<double, double> on_a = c.a.nurbs().closest_parameters(p);
        const std::pair<double, double> on_b = c.b.nurbs().closest_parameters(p);
        std::array<double, 4> x{on_a.first, on_a.second, on_b.first, on_b.second};
        double gap = 0.0;
        double sine = 0.0;

        if (!correct(
            c,
            x,
            {},
            gap,
            true
        ))
            continue;

        tangent(c, x, sine);
        found.push_back({{x, point(c, x)}, sine});
    }
}

/// Whether a side is an analytic plane.
bool is_plane(const Side& side) {
    return side.analytic && side.form.kind() == Surface::Kind::Plane;
}

/// Walk the sections of two sides from their seeds, unless they run along each other.
void walk_sections(const Context& c, const std::vector<Seed>& found, Result& result) {

    bool rippled = false;

    if (overlap(c, found, rippled)) {
        result.same_domain = true;

        return;
    }

    result.alike = rippled || parallel(c);

    if (result.alike)
        return;

    march(c, found, result);
    cut_crossings(result.curves);

    if (!is_plane(c.a) && !is_plane(c.b))
        cut_origins(c, result.curves);

    result.unwalked = any_unwalked(c, found, result);
}

/// Intersect two sides that lie on different surfaces.
void intersect_sides(
    const Context& c,
    const std::vector<laika_cpp::Point>& through,
    Result& result
) {

    if (exact_algebraic(c.a, c.b, c.tol)) {
        if (take_algebraic(c, result))
            return;

        result = {};
    }

    const bool is_apart = apart(
        c,
        c.a.box,
        c.b.box,
        c.tol + 1e-9 * c.size,
        parting_budget(c.a.nurbs(), c.b.nurbs())
    );

    if (is_apart && through.empty())
        return;

    const bool quadrics = plane_or_quadric(c.a) && plane_or_quadric(c.b);

    if (quadrics) {
        if (take_verified(c, result))
            return;

        result = {};
    }

    if (!is_apart && nearly_one(c.a, c.b, c.tol)) {
        result.same_domain = true;

        return;
    }

    std::vector<Seed> found;

    if (!is_apart)
        found = seeds(c);

    add_through(c, through, found);

    if (!quadrics) {
        if (take_seeded(c, found, result))
            return;

        result = {};
    }

    walk_sections(c, found, result);
}

/// Intersect two faces: planes by formula, one domain, else the sections of their sides.
void intersect_faces(
    const FaceRef& a,
    const FaceRef& b,
    const std::vector<laika_cpp::Point>& through,
    Result& result
) {

    Plane3 pa;
    Plane3 pb;

    if (analytic_plane(a.form(), pa) && analytic_plane(b.form(), pb)) {
        perform_planes({a.box(), true, pa, a.tolerance}, {b.box(), true, pb, b.tolerance}, result);

        return;
    }

    const double tol = a.tolerance + b.tolerance;
    Side own_a;
    Side own_b;
    const Side& sa = a.side(tol, own_a);
    const Side& sb = b.side(tol, own_b);

    if (affine_plane(sa, pa) && affine_plane(sb, pb)) {
        perform_planes(
            {sa.box, sa.analytic, pa, a.tolerance},
            {sb.box, sb.analytic, pb, b.tolerance},
            result
        );

        return;
    }

    if (same_domain(sa, sb, tol)) {
        result.same_domain = true;

        return;
    }

    intersect_sides(
        make_context(
            sa,
            sb,
            tol,
            through
        ),
        through,
        result
    );
}

}

/// Intersect two faces, sections kept through the points given; never throws.
Result intersect(
    const BRep& a,
    int face_a,
    const BRep& b,
    int face_b,
    double fuzzy,
    const std::vector<laika_cpp::Point>& through,
    FaceCache* cache
) {

    Result result;

    try {
        const double fuzz = 0.5 * std::max(fuzzy, 1e-7);
        const FaceRef first(
            a,
            face_a,
            0,
            cache,
            fuzz
        );
        const FaceRef second(
            b,
            face_b,
            1,
            cache,
            fuzz
        );
        intersect_faces(
            first,
            second,
            through,
            result
        );
    } catch (const std::exception&) {
        return result;
    }

    return result;
}

}
