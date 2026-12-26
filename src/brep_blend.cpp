#include "brep_blend.h"
#include "bop.h"
#include "brep_check.h"
#include "brep_classify.h"
#include "brep_make.h"
#include "brep_sew.h"
#include "brep_sweep.h"
#include "primitives.h"
#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace laika_cpp::brep_blend {
namespace {

constexpr double TURN = 2.0 * std::numbers::pi;

// ═══════════════════════════════════════════════════════════════════════════
// Section curves
// ═══════════════════════════════════════════════════════════════════════════
/// Return the foot of a point on the axis through origin.
Point axis_foot(const Point& origin, const Vector& axis, const Point& p) {
    return origin + axis * (p - origin).dot(axis);
}

/// Return the polygon in the half plane of an axis on the side radial points to.
std::vector<Point> clipped(
    const std::vector<Point>& polygon,
    const Point& origin,
    const Vector& axis,
    const Vector& radial
) {

    std::vector<Point> out;

    for (size_t i = 0; i < polygon.size(); ++i) {
        const Point& a = polygon[i];
        const Point& b = polygon[(i + 1) % polygon.size()];
        const double ra = (a - origin).dot(radial);
        const double rb = (b - origin).dot(radial);

        if (ra > 1e-12)
            out.push_back(a);
        else if (ra > -1e-12)
            out.push_back(axis_foot(origin, axis, a));

        if ((ra > 1e-12 && rb < -1e-12) || (ra < -1e-12 && rb > 1e-12)) {
            const Point crossing = a + (b - a) * (ra / (ra - rb));
            out.push_back(axis_foot(origin, axis, crossing));
        }
    }

    return out;
}

/// Return the conic from a to b through a weighted control point w, a circle's arc as a circle.
Curve conic(
    const Point& a,
    const Point& w,
    double weight,
    const Point& b
) {

    const Point m = a + (b - a) * 0.5;
    const double sagitta = weight / (1.0 + weight);
    const bool even = std::abs(a.distance(w) - b.distance(w)) < 1e-8 * a.distance(b);

    if (even && weight < 1.0 && std::abs(weight - a.distance(m) / a.distance(w)) < 1e-8)
        return brep_sweep::arc(a, m + (w - m) * sagitta, b);

    NurbsCurve c(
        3,
        true,
        3,
        3
    );

    for (int i = 0; i < 2; ++i) {
        c.set_nurbsknot(i, 0.0);
        c.set_nurbsknot(i + 2, 1.0);
    }

    c.set_cv(0, a);
    c.set_cv_4d(
        1,
        w[0] * weight,
        w[1] * weight,
        w[2] * weight,
        weight
    );
    c.set_cv(2, b);

    return Curve(c);
}

/// Return the outline of a wedge's section, the blend from the first face to the second first.
std::vector<Curve> outline(const std::vector<Point>& x) {

    if (x[4][0] <= 0.0)
        return brep_sweep::polygon({x[0], x[1], x[2]});

    const Curve blend = conic(
        x[0],
        x[3],
        x[4][0],
        x[1]
    );

    return {blend, Curve::line(x[1], x[2]), Curve::line(x[2], x[0])};
}

/// Return the third corner of a wedge's section, at factor k beyond the edge.
Point apex(const Cross& x, double k) {

    const Point middle = x.p + (x.q - x.p) * 0.5;
    Point from = x.e;

    if (x.weight > 0.0)
        from = x.w;

    return from + (from - middle) * k;
}

// ═══════════════════════════════════════════════════════════════════════════
// Queries
// ═══════════════════════════════════════════════════════════════════════════
/// Return whether a point lies on an edge of the face other than the given one.
bool on_rim(
    const BRep& b,
    int face,
    int except,
    const Point& x,
    double tolerance
) {

    for (const BRepRef& w : b.m_faces[face].wires) {
        for (const BRepRef& e : b.m_wires[w.index].edges) {
            if (e.index == except || b.m_edges[e.index].curve_3d_index < 0)
                continue;

            const Curve c = b.edge_curve(e.index);
            const std::pair<double, double> domain = c.domain();
            const double t = std::clamp(c.closest_parameter(x), domain.first, domain.second);

            if (c.point_at(t).distance(x) < tolerance)
                return true;
        }
    }

    return false;
}

/// Return whether a point lies strictly inside a triangle seen along a normal.
bool inside_triangle(const std::array<Point, 3>& tri, const Point& x, const Vector& normal) {

    double least = 1e300;
    double most = -1e300;

    for (int i = 0; i < 3; ++i) {
        const Vector side = tri[(i + 1) % 3] - tri[i];
        const double turn = side.cross(x - tri[i]).dot(normal);
        least = std::min(least, turn);
        most = std::max(most, turn);
    }

    return least > 0.0 || most < 0.0;
}

/// Return how far apart two points lie in distance from an axis and height along it.
double polar_distance(
    const Point& a,
    const Point& b,
    const Point& o,
    const Vector& z
) {

    const double height_a = (a - o).dot(z);
    const double height_b = (b - o).dot(z);
    const double radius_a = ((a - o) - z * height_a).magnitude();
    const double radius_b = ((b - o) - z * height_b).magnitude();

    return std::hypot(radius_a - radius_b, height_a - height_b);
}

/// Return the first derivative of point i at an end by five weighted samples a step du apart.
Vector end_derivative(
    const std::array<std::vector<Point>, 5>& samples,
    const std::array<double, 5>& weights,
    int i,
    double du
) {

    Vector sum = Vector(samples[0][i][0], samples[0][i][1], samples[0][i][2]) * weights[0];

    for (int m = 1; m < 5; ++m) {
        const Point& x = samples[m][i];
        sum = sum + Vector(x[0], x[1], x[2]) * weights[m];
    }

    return sum * (1.0 / (12.0 * du));
}

/// Return the conic surface over the rails of its control points, the middle one weighted.
NurbsSurface conic_surface(const std::array<NurbsCurve, 5>& rails) {

    const int count = rails[0].cv_count();
    NurbsSurface conics(
        3,
        true,
        rails[0].order(),
        3,
        count,
        3
    );

    for (int i = 0; i < conics.nurbsknot_count(0); ++i)
        conics.set_nurbsknot(0, i, rails[0].nurbsknot(i));

    for (int j = 0; j < 2; ++j) {
        conics.set_nurbsknot(1, j, 0.0);
        conics.set_nurbsknot(1, j + 2, 1.0);
    }

    for (int i = 0; i < count; ++i) {
        const Point w = rails[3].get_cv(i);
        const double omega = rails[4].get_cv(i)[0];
        brep_edge_frame::require(omega > 0.0, "A blend's sections do not run into one surface");
        conics.set_cv(i, 0, rails[0].get_cv(i));
        conics.set_cv(i, 1, Point(w[0] / omega, w[1] / omega, w[2] / omega));
        conics.set_cv(i, 2, rails[1].get_cv(i));
        conics.set_weight(i, 1, omega);
    }

    return conics;
}

// ═══════════════════════════════════════════════════════════════════════════
// Rail fitting
// ═══════════════════════════════════════════════════════════════════════════
/// Section sampled midway between two stations of a rail.
struct Probe {
    int station = 0; // Station before the probe.
    double t = 0.0; // Edge parameter of the probe.
    std::vector<Point> section; // Section points, a conic's control point weighted.
};

/// Stretch of the edge over which one set of rails runs.
struct Stretch {
    double u0 = 0.0; // Edge parameter at the start.
    double u1 = 0.0; // Edge parameter at the end.

    /// Return the edge parameter at k of n equal steps.
    double at(double k, int n) const {
        return u0 + (u1 - u0) * k / n;
    }
};

/// Return the largest distance of rail i, taken as candidate, from the probed sections.
double rail_error(
    const NurbsCurve& candidate,
    const NurbsCurve& weights,
    const std::vector<Probe>& probes,
    int i,
    bool weighted
) {

    double most = 0.0;

    for (const Probe& probe : probes) {
        const Point on = candidate.point_at(probe.t);
        const std::vector<Point>& x = probe.section;

        if (i != 3 || !weighted) {
            most = std::max(most, on.distance(x[i]));
            continue;
        }

        const double omega = std::max(1e-12, weights.point_at(probe.t)[0]);
        const double given = std::max(1e-12, x[4][0]);
        const Point fitted(on[0] / omega, on[1] / omega, on[2] / omega);
        const Point wanted(x[3][0] / given, x[3][1] / given, x[3][2] / given);
        most = std::max(most, fitted.distance(wanted));
    }

    return most;
}

/// Return the rail error accepted at n stations, looser the more there are.
double accepted_error(int n, double tolerance) {

    if (n >= 512)
        return 25.0 * tolerance;

    if (n >= 256)
        return 2.5 * tolerance;

    if (n >= 128)
        return 0.25 * tolerance;

    return 0.01 * tolerance;
}

// ═══════════════════════════════════════════════════════════════════════════
// Wedge
// ═══════════════════════════════════════════════════════════════════════════
/// Builder of the wedge between an edge and its blend.
struct WedgeBuilder {
    const BRep& b; // Solid that is blended.
    const brep_edge_frame::Spine& s; // Edge with its two faces.
    int edge; // Edge index.
    const std::function<Cross(double)>& cross; // Section of the blend at an edge parameter.
    double tolerance; // Tolerance of the wedge.
    const brep_classify::Solid& classified; // Solid prepared for point classification.
    double t0 = 0.0; // Start of the edge.
    double t1 = 0.0; // End of the edge.
    double ta = 0.0; // Start of the wedge.
    double tb = 0.0; // End of the wedge.
    bool closed = false; // Whether the edge closes on itself.
    double weight = 0.0; // Weight of the middle section.
    double beyond = 0.0; // Factor of the apex beyond the edge.
    std::array<double, 2> past{0.0, 0.0}; // How far a straight section runs on past each face.
    Tool tool{}; // Wedge being built.

    /// Return the section's ends on both faces, its apex, its control point and its weight.
    std::vector<Point> profile(double t) const {

        const Cross x = cross(t);
        const Point p = x.p + (x.p - x.q) * past[0];
        const Point q = x.q + (x.q - x.p) * past[1];

        return {p, q, apex(x, beyond), x.w, Point(x.weight, 0, 0)};
    }

    /// Return the profile with the control point of a conic weighted.
    std::vector<Point> weighted_profile(double t) const {

        std::vector<Point> x = profile(t);

        if (weight > 0.0) {
            const double omega = x[4][0];
            x[3] = Point(x[3][0] * omega, x[3][1] * omega, x[3][2] * omega);
        }

        return x;
    }

    /// Return the state of the points where the wedge changes nothing.
    brep_classify::State harmless() const {

        if (tool.convex)
            return brep_classify::State::Outside;

        return brep_classify::State::Inside;
    }

    /// Return whether the apex at factor k leaves the wedge room beside its edge.
    bool has_room(
        const brep_edge_frame::Station& mid,
        const Cross& m,
        double k,
        double reach
    ) const {

        const Point corner = apex(m, k);

        if (brep_classify::point(classified, corner, reach) != harmless())
            return false;

        const Point p = m.p + (m.p - m.q) * 0.25;
        const Point q = m.q + (m.q - m.p) * 0.25;
        const std::array<double, 2> widths{m.e.distance(m.p), m.e.distance(m.q)};

        for (int i = 0; i < 2; ++i) {
            for (double f : {0.25, 0.5, 0.75}) {
                const Point on = brep_edge_frame::reach(
                    s.surface[i],
                    mid,
                    i,
                    f * widths[i]
                );

                if (!inside_triangle({p, q, corner}, on, mid.t))
                    return false;
            }
        }

        return true;
    }

    /// Return the tolerance of the edge and its vertices, at least that of the wedge.
    double edge_tolerance() const {

        const BRepEdge& e = b.m_edges[edge];
        const double start = b.m_vertices[e.start_vertex].tolerance;
        const double end = b.m_vertices[e.end_vertex].tolerance;

        return std::max({tolerance, e.tolerance, start, end});
    }

    /// Run a straight section on past its faces where that changes nothing.
    void run_past_faces(const Cross& m, double reach) {

        if (weight > 0.0)
            return;

        const std::array<Point, 2> ends{m.p, m.q};

        for (int i = 0; i < 2; ++i) {
            const Point on = ends[i] + (ends[i] - ends[1 - i]) * 0.125;

            if (brep_classify::point(classified, on, reach) == harmless())
                past[i] = 0.125;
        }
    }

    /// Measure the middle section and find the room for the wedge beside the edge.
    void find_section() {

        const std::pair<double, double> domain = s.curve.domain();
        t0 = domain.first;
        t1 = domain.second;
        const double tm = 0.5 * (t0 + t1);
        const brep_edge_frame::Station mid = brep_edge_frame::station(s, tm);
        const double bend = mid.g[1].dot(mid.n[0]);
        brep_edge_frame::require(
            std::abs(bend) > 1e-9,
            "The faces of a blended edge are tangent along it"
        );
        tool.convex = bend < 0.0;
        tool.ends = {cross(t0), cross(t1)};

        const Cross m = cross(tm);
        const double reach = edge_tolerance();
        weight = m.weight;
        brep_edge_frame::require(
            m.p.distance(m.q) > tolerance,
            "A blend needs a width on either face"
        );

        for (const Point& on : {m.p, m.q}) {
            const brep_classify::State state = brep_classify::point(classified, on, reach);
            brep_edge_frame::require(
                state == brep_classify::State::Boundary,
                "A blend runs off a face of its edge"
            );
        }

        run_past_faces(m, reach);

        for (double k : {1.0, 2.0, 4.0, 0.5, 0.25, 0.15, 0.1, 0.05}) {
            const bool room = has_room(
                mid,
                m,
                k,
                reach
            );

            if (room) {
                beyond = k;
                break;
            }
        }

        brep_edge_frame::require(
            beyond > 0.0,
            "A blend finds no room beside its edge for the wedge it bounds"
        );
    }

    /// Run the wedge on past an end of an analytic edge where that changes nothing.
    void run_past_end(int end) {

        const Cross& x = tool.ends[end];
        double t = t0;
        double sign = -1.0;

        if (end == 1) {
            t = t1;
            sign = 1.0;
        }

        const Vector d = s.curve.evaluate(t, 1)[1] * sign;
        const double reach = std::max(x.e.distance(x.p), x.e.distance(x.q));

        if (reach <= tolerance)
            return;

        const Point on = x.p + (x.q - x.p) * 0.5 + d.normalized() * (0.01 * reach);

        if (brep_classify::point(classified, on, tolerance) != harmless())
            return;

        if (end == 1)
            tb += reach / d.magnitude();
        else
            ta -= reach / d.magnitude();
    }

    /// Set the ends of the wedge and mark those where a face of the edge goes on.
    void find_ends() {

        closed = b.m_edges[edge].start_vertex == b.m_edges[edge].end_vertex;
        ta = t0;
        tb = t1;

        if (closed)
            return;

        if (s.curve.kind() != Curve::Kind::Nurbs) {
            run_past_end(0);
            run_past_end(1);
        }

        const std::array<bool, 2> moved{ta != t0, tb != t1};

        for (int end = 0; end < 2; ++end) {
            const Cross& x = tool.ends[end];

            if (moved[end] || x.p.distance(x.q) <= tolerance)
                continue;

            const bool first_ends = on_rim(
                b,
                s.face[0],
                edge,
                x.p,
                tolerance
            );
            const bool both_end = first_ends && on_rim(
                b,
                s.face[1],
                edge,
                x.q,
                tolerance
            );
            tool.open[end] = !both_end;
        }
    }

    /// Return whether the section keeps its place about an axis along the wedge.
    bool is_turned(
        const std::vector<Point>& first,
        const Point& o,
        const Vector& z,
        double radius
    ) const {

        const std::array<std::vector<Point>, 2> others{profile(0.5 * (ta + tb)), profile(tb)};
        const double slack = 1e-7 * (1.0 + radius);

        for (const std::vector<Point>& other : others) {
            for (int i = 0; i < 4; ++i) {
                const double distance = polar_distance(
                    first[i],
                    other[i],
                    o,
                    z
                );

                if (!(distance < slack))
                    return false;
            }

            if (!(std::abs(first[4][0] - other[4][0]) < slack))
                return false;
        }

        return true;
    }

    /// Return the angle of an edge point about an axis, from radial toward tangent.
    double turn_at(
        double t,
        const Point& o,
        const Vector& radial,
        const Vector& tangent
    ) const {

        const Vector r = s.curve.point_at(t) - o;
        double angle = std::atan2(r.dot(tangent), r.dot(radial));

        if (angle < -1e-12)
            angle += TURN;

        return std::max(0.0, angle);
    }

    /// Return the angle the wedge turns by about an axis.
    double turn_of_wedge(const Point& o, const Vector& radial, const Vector& tangent) const {

        if (closed)
            return TURN;

        const double middle = turn_at(
            0.5 * (ta + tb),
            o,
            radial,
            tangent
        );
        double last = turn_at(
            tb,
            o,
            radial,
            tangent
        );

        if (last + 1e-9 < middle)
            last += TURN;

        return std::min(last, TURN - 1e-3);
    }

    /// Turn the wedge about the axis of a circular edge and return whether it can be.
    bool build_turned() {

        Curve circle = s.curve;

        if (s.curve.kind() == Curve::Kind::Nurbs)
            circle = Curve::recognized(s.curve.nurbs(), 1e-8);

        if (circle.kind() != Curve::Kind::Circle)
            return false;

        if (s.curve.kind() == Curve::Kind::Circle)
            tb = std::min(tb, ta + TURN - 1e-3);

        const Point o = circle.origin();
        const Point start = s.curve.point_at(ta);
        const Vector along = s.curve.evaluate(ta, 1)[1];
        Vector z = circle.z().normalized();

        if ((start - o).cross(along).dot(z) < 0.0)
            z = z * -1.0;

        const std::vector<Point> first = profile(ta);
        const bool turned = is_turned(
            first,
            o,
            z,
            circle.radius()
        );

        if (!turned)
            return false;

        const Vector radial = ((start - o) - z * (start - o).dot(z)).normalized();
        const double turn = turn_of_wedge(o, radial, z.cross(radial));

        if (turn <= 1e-6)
            return false;

        std::vector<Curve> section;

        if (weight <= 0.0)
            section = brep_sweep::polygon(clipped(
                {first[0], first[1], first[2]},
                o,
                z,
                radial
            ));
        else
            section = outline(first);

        tool.solid = brep_sweep::revolve(
            brep_sweep::face(section, {}, tolerance),
            o,
            z,
            turn,
            tolerance
        );
        tool.turned = true;

        return true;
    }

    /// Return whether the section's points run straight along the wedge.
    bool is_straight(const std::vector<Point>& a, const std::vector<Point>& e) const {

        const std::vector<Point> h = profile(0.5 * (ta + tb));
        const std::vector<Point> q = profile(0.25 * ta + 0.75 * tb);

        if (closed)
            return false;

        for (size_t i = 0; i < a.size(); ++i) {
            const double slack = 1e-8 * (1.0 + a[i].distance(e[i]));

            if (!((a[i] + (e[i] - a[i]) * 0.5).distance(h[i]) < slack))
                return false;

            if (!((a[i] + (e[i] - a[i]) * 0.75).distance(q[i]) < slack))
                return false;
        }

        return std::abs(a[4][0] - e[4][0]) < 1e-8;
    }

    /// Return whether the wedge is its first section pushed along a line.
    bool is_pushed(const std::vector<Point>& a, const std::vector<Point>& e) const {

        if (closed || s.curve.kind() != Curve::Kind::Line)
            return false;

        const Vector push = e[0] - a[0];
        const double slack = 1e-8 * (1.0 + a[0].distance(e[0]));

        for (int i = 0; i < 4; ++i)
            if (!(((e[i] - a[i]) - push).magnitude() < slack))
                return false;

        return a[4].distance(e[4]) < slack;
    }

    /// Return the parameters between which rails run, the knots a rail cannot run on across.
    std::vector<double> rail_breaks(bool straight) const {

        if (straight)
            return {ta, tb};

        std::vector<double> knots{ta};

        if (s.curve.kind() == Curve::Kind::Nurbs) {
            const NurbsCurve& spine = s.curve.nurbs();
            const std::vector<double>& all = spine.m_nurbsknot;
            const double gap = 1e-9 * (tb - ta);

            for (double knot : spine.get_span_vector()) {
                if (knot <= knots.back() + gap || knot >= tb - gap)
                    continue;

                if (std::count(all.begin(), all.end(), knot) > spine.degree() - 3)
                    knots.push_back(knot);
            }
        }

        if (knots.size() == 1)
            knots.push_back(0.5 * (ta + tb));

        knots.push_back(tb);

        return knots;
    }

    /// Return the straight rails over a stretch.
    std::array<NurbsCurve, 5> straight_rails(const Stretch& stretch) const {

        const std::vector<Point> first = weighted_profile(stretch.at(0, 1));
        const std::vector<Point> last = weighted_profile(stretch.at(1, 1));
        std::array<NurbsCurve, 5> rails;

        for (int i = 0; i < 5; ++i)
            rails[i] = NurbsCurve::create(false, 1, {first[i], last[i]});

        return rails;
    }

    /// Return the derivatives of the section's points at both ends of a stretch.
    std::array<std::array<Vector, 5>, 2> end_derivatives(const Stretch& stretch) const {

        const double du = 1e-3 * (stretch.u1 - stretch.u0);
        std::array<std::vector<Point>, 5> first;
        std::array<std::vector<Point>, 5> last;

        for (int m = 0; m < 5; ++m) {
            first[m] = weighted_profile(stretch.u0 + m * du);
            last[m] = weighted_profile(stretch.u1 - m * du);
        }

        std::array<std::array<Vector, 5>, 2> derivatives;

        for (int i = 0; i < 5; ++i) {
            derivatives[0][i] = end_derivative(
                first,
                {-25.0, 48.0, -36.0, 16.0, -3.0},
                i,
                du
            );
            derivatives[1][i] = end_derivative(
                last,
                {25.0, -48.0, 36.0, -16.0, 3.0},
                i,
                du
            );
        }

        return derivatives;
    }

    /// Return at most sixteen or so sections midway between n stations.
    std::vector<Probe> probe_stretch(const Stretch& stretch, int n) const {

        const int step = std::max(1, n / 16);
        std::vector<Probe> probes;

        for (int k = 0; k < n; k += step) {
            const double t = stretch.at(k + 0.5, n);
            probes.push_back({k, t, weighted_profile(t)});
        }

        return probes;
    }

    /// Fit the rails through the stations and return their largest error at the probes.
    double fit_rails(
        const std::vector<std::vector<Point>>& stations,
        const Stretch& stretch,
        const std::array<std::array<Vector, 5>, 2>& derivatives,
        const std::vector<Probe>& probes,
        std::array<NurbsCurve, 5>& rails
    ) const {

        const int n = static_cast<int>(stations.size()) - 1;
        std::vector<double> parameters(n + 1);

        for (int k = 0; k <= n; ++k)
            parameters[k] = stretch.at(k, n);

        double off = 0.0;

        for (int i = 4; i >= 0; --i) {
            std::vector<Point> points(n + 1);

            for (int k = 0; k <= n; ++k)
                points[k] = stations[k][i];

            const double error = fit_rail(
                points,
                parameters,
                derivatives,
                probes,
                i,
                rails
            );

            if (i != 2)
                off = std::max(off, error);
            else if (error >= tolerance)
                off = std::max(off, error * 0.01);
        }

        return off;
    }

    /// Fit rail i with end derivatives, or without where that is nearer, and return its error.
    double fit_rail(
        const std::vector<Point>& points,
        const std::vector<double>& parameters,
        const std::array<std::array<Vector, 5>, 2>& derivatives,
        const std::vector<Probe>& probes,
        int i,
        std::array<NurbsCurve, 5>& rails
    ) const {

        rails[i] = NurbsCurve::create_interpolated_with_end_derivatives(
            points,
            parameters,
            derivatives[0][i],
            derivatives[1][i]
        );
        const double error = rail_error(
            rails[i],
            rails[4],
            probes,
            i,
            weight > 0.0
        );
        double allowed = 0.01 * tolerance;

        if (i == 2)
            allowed = tolerance;

        const bool valid = rails[i].is_valid();

        if (valid && !(error >= allowed))
            return error;

        NurbsCurve other = NurbsCurve::create_interpolated(points, parameters);

        if (!other.is_valid())
            return error;

        const double other_error = rail_error(
            other,
            rails[4],
            probes,
            i,
            weight > 0.0
        );

        if (valid && !(other_error < error))
            return error;

        rails[i] = std::move(other);

        return other_error;
    }

    /// Return the stations at half the spacing, the probed sections taken over.
    std::vector<std::vector<Point>> halved_stations(
        std::vector<std::vector<Point>>& stations,
        std::vector<Probe>& probes,
        const Stretch& stretch
    ) const {

        const int n = static_cast<int>(stations.size()) - 1;
        std::vector<std::vector<Point>> next(2 * n + 1);

        for (int k = 0; k <= n; ++k)
            next[2 * k] = std::move(stations[k]);

        for (Probe& probe : probes)
            next[2 * probe.station + 1] = std::move(probe.section);

        for (int k = 0; k < n; ++k)
            if (next[2 * k + 1].empty())
                next[2 * k + 1] = weighted_profile(stretch.at(k + 0.5, n));

        return next;
    }

    /// Return the rails over a stretch, stations doubled until they meet the tolerance.
    std::array<NurbsCurve, 5> curved_rails(const Stretch& stretch) const {

        const std::array<std::array<Vector, 5>, 2> derivatives = end_derivatives(stretch);
        std::vector<std::vector<Point>> stations(9);

        for (int k = 0; k <= 8; ++k)
            stations[k] = weighted_profile(stretch.at(k, 8));

        std::array<NurbsCurve, 5> rails;
        double previous = 1e300;

        for (int n = 8; n <= 2048; n *= 2) {
            std::vector<Probe> probes = probe_stretch(stretch, n);
            const double off = fit_rails(
                stations,
                stretch,
                derivatives,
                probes,
                rails
            );
            const bool stalled = n >= 32 && off < 10.0 * tolerance && off > 0.5 * previous;

            if (off < accepted_error(n, tolerance) || stalled)
                return rails;

            previous = off;
            stations = halved_stations(stations, probes, stretch);
        }

        throw std::runtime_error("A blend's surface is not met within the tolerance");
    }

    /// Append the three faces over the rails of a stretch, looking out of the wedge.
    void add_sheets(
        const Stretch& stretch,
        std::array<NurbsCurve, 5>& rails,
        std::vector<BRep>& sheets
    ) const {

        const double um = 0.5 * (stretch.u0 + stretch.u1);
        const Point p = rails[0].point_at(um);
        const Point q = rails[1].point_at(um);
        const Point r = rails[2].point_at(um);
        const Vector d0 = rails[0].evaluate(um, 1)[1];
        const Vector d1 = rails[1].evaluate(um, 1)[1];
        const Vector d2 = rails[2].evaluate(um, 1)[1];

        if ((d0 + d1 + d2).dot((q - p).cross(r - q)) > 0.0)
            std::swap(rails[0], rails[1]);

        NurbsSurface blend;

        if (weight <= 0.0)
            blend = Primitives::create_ruled(rails[0], rails[1]);
        else
            blend = conic_surface(rails);

        const NurbsSurface second = Primitives::create_ruled(rails[1], rails[2]);
        const NurbsSurface first = Primitives::create_ruled(rails[2], rails[0]);
        sheets.push_back(brep_sew::face(blend, tolerance));
        sheets.push_back(brep_sew::face(second, tolerance));
        sheets.push_back(brep_sew::face(first, tolerance));
    }

    /// Sew the wedge of faces over rails, closed by its end sections.
    void build_sewn(bool straight, const std::vector<Point>& a, const std::vector<Point>& e) {

        const std::vector<double> breaks = rail_breaks(straight);
        std::vector<BRep> sheets;

        for (size_t piece = 0; piece + 1 < breaks.size(); ++piece) {
            const Stretch stretch{breaks[piece], breaks[piece + 1]};
            std::array<NurbsCurve, 5> rails;

            if (straight)
                rails = straight_rails(stretch);
            else
                rails = curved_rails(stretch);

            add_sheets(stretch, rails, sheets);
        }

        if (!closed)
            for (const std::vector<Point>& end : {a, e})
                if (end[0].distance(end[1]) > tolerance)
                    sheets.push_back(brep_sweep::face(outline(end), {}, tolerance));

        tool.solid = brep_sew::solid(sheets, tolerance);
    }

    /// Build the wedge turned, pushed, skinned or sewn, the first that fits.
    Tool build() {

        find_section();
        find_ends();

        if (build_turned())
            return std::move(tool);

        const std::vector<Point> a = profile(ta);
        const std::vector<Point> e = profile(tb);
        const bool straight = is_straight(a, e);

        if (straight && is_pushed(a, e)) {
            const BRep section = brep_sweep::face(outline(a), {}, tolerance);
            tool.solid = brep_sweep::extrude(section, e[0] - a[0], tolerance);
        } else if (straight && weight <= 0.0) {
            std::vector<Curve> lines;

            for (int i = 0; i < 3; ++i)
                lines.push_back(Curve::line(a[i], e[i]));

            tool.solid = brep_sweep::skin(lines, tolerance);
        } else {
            build_sewn(straight, a, e);
        }

        return std::move(tool);
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Application
// ═══════════════════════════════════════════════════════════════════════════
/// Bounds of a solid's vertices and surface control points.
struct Extent {
    std::array<double, 3> lo{1e300, 1e300, 1e300}; // Smallest coordinates.
    std::array<double, 3> hi{-1e300, -1e300, -1e300}; // Largest coordinates.

    /// Grow to hold a point.
    void add(const Point& p) {

        for (int d = 0; d < 3; ++d) {
            lo[d] = std::min(lo[d], p[d]);
            hi[d] = std::max(hi[d], p[d]);
        }
    }

    /// Return whether two extents come within pad of each other.
    bool overlaps(const Extent& other, double pad) const {

        for (int d = 0; d < 3; ++d)
            if (lo[d] - pad > other.hi[d] || other.lo[d] - pad > hi[d])
                return false;

        return true;
    }
};

/// Return the extent of a solid.
Extent extent_of(const BRep& b) {

    Extent extent;

    for (const BRepVertex& v : b.m_vertices)
        extent.add(v.point);

    for (const Surface& surface : b.m_surfaces) {
        const NurbsSurface& nurbs = surface.nurbs();

        for (int i = 0; i < nurbs.cv_count(0); ++i)
            for (int j = 0; j < nurbs.cv_count(1); ++j)
                extent.add(nurbs.get_cv(i, j));
    }

    return extent;
}

/// Return the volume of a solid, integrated exactly where the check's is not finite.
double volume_of(const BRep& s) {

    const double volume = brep_check::solid_volume(s);

    if (std::isfinite(volume))
        return volume;

    return s.volume_exact(1e-4);
}

/// Return references moved by an offset.
std::vector<BRepRef> moved_refs(std::vector<BRepRef> refs, size_t offset) {

    for (BRepRef& r : refs)
        r.index += static_cast<int>(offset);

    return refs;
}

/// Append the edges of a solid whose geometry and vertices are not appended yet.
void append_edges(BRep& dst, const BRep& src) {

    const int curves = static_cast<int>(dst.m_curves_3d.size());
    const int pcurves = static_cast<int>(dst.m_curves_2d.size());
    const int surfaces = static_cast<int>(dst.m_surfaces.size());
    const int vertices = static_cast<int>(dst.m_vertices.size());

    for (BRepEdge e : src.m_edges) {
        if (e.curve_3d_index >= 0)
            e.curve_3d_index += curves;

        e.start_vertex += vertices;
        e.end_vertex += vertices;

        for (BRepCurveOnSurface& pc : e.pcurves) {
            pc.surface_index += surfaces;

            if (pc.curve_2d_index >= 0)
                pc.curve_2d_index += pcurves;

            if (pc.curve_2d_index_2 >= 0)
                pc.curve_2d_index_2 += pcurves;
        }

        dst.m_edges.push_back(std::move(e));
    }
}

/// Append a solid that touches no other to a BRep.
void append_disjoint(BRep& dst, const BRep& src) {

    const size_t edges = dst.m_edges.size();
    const size_t wires = dst.m_wires.size();
    const size_t faces = dst.m_faces.size();
    const size_t shells = dst.m_shells.size();
    const int surfaces = static_cast<int>(dst.m_surfaces.size());
    append_edges(dst, src);

    for (const Surface& surface : src.m_surfaces)
        dst.m_surfaces.push_back(surface);

    for (const Curve& curve : src.m_curves_3d)
        dst.m_curves_3d.push_back(curve);

    for (const Curve2d& curve : src.m_curves_2d)
        dst.m_curves_2d.push_back(curve);

    for (const BRepVertex& vertex : src.m_vertices)
        dst.m_vertices.push_back(vertex);

    for (BRepWire wire : src.m_wires) {
        wire.edges = moved_refs(wire.edges, edges);
        dst.m_wires.push_back(std::move(wire));
    }

    for (BRepFace face : src.m_faces) {
        face.surface_index += surfaces;
        face.wires = moved_refs(face.wires, wires);
        dst.m_faces.push_back(std::move(face));
    }

    for (BRepShell shell : src.m_shells) {
        shell.faces = moved_refs(shell.faces, faces);
        dst.m_shells.push_back(std::move(shell));
    }

    for (BRepSolid solid : src.m_solids) {
        solid.shells = moved_refs(solid.shells, shells);
        dst.m_solids.push_back(std::move(solid));
    }
}

/// Return the wedges in turn, the turned ones first in a run that all cut or all join.
std::vector<size_t> step_order(const std::vector<Tool>& tools) {

    std::vector<size_t> order;
    size_t last = 0;

    for (size_t first = 0; first < tools.size(); first = last) {
        while (last < tools.size() && tools[last].convex == tools[first].convex)
            ++last;

        for (size_t i = first; i < last; ++i)
            if (tools[i].turned)
                order.push_back(i);

        for (size_t i = first; i < last; ++i)
            if (!tools[i].turned)
                order.push_back(i);
    }

    return order;
}

/// Return whether two sections are one, taken either way round.
bool same_section(const Cross& x, const Cross& y, double tolerance) {

    if (!(x.w.distance(y.w) < tolerance))
        return false;

    if (x.p.distance(y.p) < tolerance && x.q.distance(y.q) < tolerance)
        return true;

    return x.p.distance(y.q) < tolerance && x.q.distance(y.p) < tolerance;
}

/// Return whether an end of wedge i is closed or met by another wedge.
bool is_end_met(
    const std::vector<Tool>& tools,
    size_t i,
    int end,
    double tolerance
) {

    if (!tools[i].open[end])
        return true;

    for (size_t j = 0; j < tools.size(); ++j) {
        if (j == i)
            continue;

        for (const Cross& y : tools[j].ends)
            if (same_section(tools[i].ends[end], y, tolerance))
                return true;
    }

    return false;
}

/// Solid that wedges are cut from and joined to one after another.
struct Assembly {
    BRep result; // Solid so far.
    double volume = 0.0; // Volume of the solid so far.
    std::string what; // Name of the result in failures.
    double tolerance = 0.0; // Tolerance of the wedges.

    /// Cut or join one wedge, throwing where that fails or changes nothing.
    void apply_one(const BRep& tool, bool cut) {

        bop::Operation operation = bop::Operation::Union;
        std::string done = "joined: ";

        if (cut) {
            operation = bop::Operation::Difference;
            done = "cut: ";
        }

        bop::Report report;
        result = bop::apply(
            result,
            tool,
            operation,
            0.0,
            &report
        );
        brep_edge_frame::require(
            report.failure.empty(),
            what + ": a wedge is not " + done + report.failure
        );
        const double after = volume_of(result);
        brep_edge_frame::require(is_changed(after, cut), what + ": a wedge changes nothing");
        volume = after;
    }

    /// Return whether a volume is smaller after a cut or larger after a join.
    bool is_changed(double after, bool cut) const {

        if (cut)
            return after < volume;

        return after > volume;
    }

    /// Cut or join wedges that keep apart in one operation and return whether that works.
    bool apply_packed(
        const std::vector<std::pair<BRep, bool>>& steps,
        const std::vector<size_t>& group,
        bool cut
    ) {

        BRep packed = steps[group[0]].first;

        for (size_t k = 1; k < group.size(); ++k)
            append_disjoint(packed, steps[group[k]].first);

        bop::Operation operation = bop::Operation::Union;

        if (cut)
            operation = bop::Operation::Difference;

        bop::Report report;
        BRep candidate = bop::apply(
            result,
            packed,
            operation,
            0.0,
            &report
        );

        if (!report.failure.empty())
            return false;

        const double after = volume_of(candidate);

        if (!is_changed(after, cut))
            return false;

        result = std::move(candidate);
        volume = after;

        return true;
    }

    /// Return the steps of a run in groups whose extents keep apart.
    std::vector<std::vector<size_t>> separate_groups(
        const std::vector<std::pair<BRep, bool>>& steps,
        size_t first,
        size_t last
    ) const {

        const double pad = std::max(1e-3, 100.0 * tolerance);
        std::vector<Extent> extents;

        for (size_t i = first; i < last; ++i)
            extents.push_back(extent_of(steps[i].first));

        std::vector<std::vector<size_t>> groups;

        for (size_t i = first; i < last; ++i) {
            size_t home = 0;

            for (; home < groups.size(); ++home) {
                bool clash = false;

                for (size_t k : groups[home])
                    clash = clash || extents[i - first].overlaps(extents[k - first], pad);

                if (!clash)
                    break;
            }

            if (home == groups.size())
                groups.emplace_back();

            groups[home].push_back(i);
        }

        return groups;
    }

    /// Apply a run of steps that all cut or all join, those that keep apart together.
    void apply_run(
        const std::vector<std::pair<BRep, bool>>& steps,
        size_t first,
        size_t last
    ) {

        const bool cut = steps[first].second;

        if (last - first < 2) {
            apply_one(steps[first].first, cut);
            return;
        }

        for (const std::vector<size_t>& group : separate_groups(steps, first, last)) {
            if (group.size() > 1 && apply_packed(steps, group, cut))
                continue;

            for (size_t i : group)
                apply_one(steps[i].first, cut);
        }
    }
};

}

Tool wedge(
    const BRep& b,
    const brep_edge_frame::Spine& s,
    int edge,
    const std::function<Cross(double)>& cross,
    double tolerance,
    const brep_classify::Solid* classified
) {

    if (classified) {
        WedgeBuilder builder{
            .b = b,
            .s = s,
            .edge = edge,
            .cross = cross,
            .tolerance = tolerance,
            .classified = *classified
        };
        return builder.build();
    }

    BRep nurbs;
    const BRep* solid = &b;

    if (!b.is_nurbs()) {
        nurbs = b.as_nurbs(false);
        solid = &nurbs;
    }

    const brep_classify::Solid own(*solid, false);

    return wedge(
        b,
        s,
        edge,
        cross,
        tolerance,
        &own
    );
}

BRep applied(
    const BRep& solid,
    const std::vector<Tool>& tools,
    const std::vector<std::pair<BRep, bool>>& closing,
    const std::string& what,
    double tolerance
) {

    std::vector<std::pair<BRep, bool>> steps;

    for (size_t i : step_order(tools)) {
        steps.push_back({tools[i].solid, tools[i].convex});

        for (int end = 0; end < 2; ++end) {
            const bool met = is_end_met(
                tools,
                i,
                end,
                tolerance
            );
            brep_edge_frame::require(
                met,
                what + ": a blend ends where its faces go on, "
                       "and no other takes it on with the same section"
            );
        }
    }

    steps.insert(steps.end(), closing.begin(), closing.end());
    Assembly assembly{solid, volume_of(solid), what, tolerance};
    size_t last = 0;

    for (size_t first = 0; first < steps.size(); first = last) {
        while (last < steps.size() && steps[last].second == steps[first].second)
            ++last;

        assembly.apply_run(steps, first, last);
    }

    brep_make::checked(assembly.result, what);

    return std::move(assembly.result);
}

}
