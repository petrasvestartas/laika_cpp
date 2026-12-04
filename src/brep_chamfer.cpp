#include "brep_chamfer.h"
#include "bop.h"
#include "brep_classify.h"
#include "brep_edge_frame.h"
#include "brep_make.h"
#include "brep_sew.h"
#include "brep_sweep.h"
#include "primitives.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>

namespace laika_cpp::brep_chamfer {
namespace {

using brep_edge_frame::require;
using brep_edge_frame::Spine;
using brep_edge_frame::Station;
using brep_classify::State;

/// Where the ray from p along w first crosses the surface, within `reach`.
Point hit(const Surface& s, const Point& p, const Vector& w, double reach) {
    const auto side = [&](double x) {
        const Point q = p + w * x;
        const auto [u, v] = s.closest_parameters(q);
        return (q - s.point_at(u, v)).dot(s.normal_at(u, v));
    };
    constexpr int steps = 512;
    double a = reach / steps, fa = side(a);
    for (int k = 2; k <= steps; ++k) {
        double b = reach * k / steps, fb = side(b);
        if (fa * fb <= 0.0) {
            for (int i = 0; i < 80; ++i) {
                const double c = 0.5 * (a + b), fc = side(c);
                (fa * fc <= 0.0 ? b : a) = c;
                if (fa * fc > 0.0)
                    fa = fc;
            }
            return p + w * (0.5 * (a + b));
        }
        a = b;
        fa = fb;
    }
    throw std::runtime_error("A chamfer at an angle does not reach the other face");
}

/// The edge's point, the chamfer's on the first face and on the second, at an edge parameter.
std::array<Point, 3> section(const Spine& s, const Edge& c, double t) {
    const auto [t0, t1] = s.curve.domain();
    const double f = (t - t0) / (t1 - t0);
    const double first = c.first_end < 0.0 ? c.first : c.first + (c.first_end - c.first) * f;
    const double second = c.second_end < 0.0 ? c.second : c.second + (c.second_end - c.second) * f;
    const Station st = brep_edge_frame::station(s, t);
    const Point p = brep_edge_frame::reach(s.surface[0], st, 0, first);
    if (!c.angle)
        return {st.e, p, brep_edge_frame::reach(s.surface[1], st, 1, second)};
    const Vector a = (st.e - p).normalized();
    Vector m = st.t.cross(a);
    if (m.dot(st.g[1]) < 0.0)
        m = -m;
    return {st.e, p, hit(s.surface[1], p, a * std::cos(second) + m * std::sin(second), 16.0 * first)};
}

/// The polygon in the half plane of an axis through `origin`, on the side `radial` points to.
std::vector<Point> clipped(const std::vector<Point>& polygon, const Point& origin, const Vector& axis, const Vector& radial) {
    std::vector<Point> out;
    const auto rho = [&](const Point& p) { return (p - origin).dot(radial); };
    const auto on_axis = [&](const Point& p) { return origin + axis * (p - origin).dot(axis); };
    for (size_t i = 0; i < polygon.size(); ++i) {
        const Point &a = polygon[i], &b = polygon[(i + 1) % polygon.size()];
        const double ra = rho(a), rb = rho(b);
        if (ra > 1e-12)
            out.push_back(a);
        else if (ra > -1e-12)
            out.push_back(on_axis(a));
        if ((ra > 1e-12 && rb < -1e-12) || (ra < -1e-12 && rb > 1e-12))
            out.push_back(on_axis(a + (b - a) * (ra / (ra - rb))));
    }
    return out;
}

struct Tool {
    BRep solid;
    bool convex;
    std::array<std::array<Point, 3>, 2> ends; // The sections at the edge's start and end.
};

/// The wedge a chamfer bounds, wider than what it takes or fills wherever that changes nothing.
Tool wedge(const BRep& b, const Edge& c, double tolerance) {
    const Spine s = brep_edge_frame::spine(b, c.edge, c.face);
    const auto [t0, t1] = s.curve.domain();
    const double tm = 0.5 * (t0 + t1);
    const Station mid = brep_edge_frame::station(s, tm);
    const double bend = mid.g[1].dot(mid.n[0]);
    require(std::abs(bend) > 1e-9, "The faces of a chamfered edge are tangent along it");
    Tool tool{{}, bend < 0.0, {section(s, c, t0), section(s, c, t1)}};
    const State harmless = tool.convex ? State::Outside : State::Inside;
    const std::array<Point, 3> m = section(s, c, tm);
    require(m[1].distance(m[2]) > tolerance, "A chamfer needs a distance on either face");
    // Past its two faces the chamfer runs on where that changes nothing, so that it crosses them rather than ends on them.
    std::array<double, 2> past{0.0, 0.0};
    for (int i = 0; i < 2; ++i)
        if (brep_classify::point(b, m[1 + i] + (m[1 + i] - m[2 - i]) * 0.125, tolerance) == harmless)
            past[i] = 0.125;
    const auto inside = [&](const std::array<Point, 3>& tri, const Point& x) {
        double least = 1e300, most = -1e300;
        for (int i = 0; i < 3; ++i) {
            const double side = (tri[(i + 1) % 3] - tri[i]).cross(x - tri[i]).dot(mid.t);
            least = std::min(least, side), most = std::max(most, side);
        }
        return least > 0.0 || most < 0.0;
    };
    double beyond = 0.0;
    for (double k : {1.0, 2.0, 4.0, 0.5, 0.25}) {
        const Point apex = m[0] + (m[0] - (m[1] + (m[2] - m[1]) * 0.5)) * k;
        bool ok = brep_classify::point(b, apex, tolerance) == harmless;
        const std::array<Point, 3> tri{m[1] + (m[1] - m[2]) * 0.25, m[2] + (m[2] - m[1]) * 0.25, apex};
        for (int i = 0; i < 2 && ok; ++i)
            for (double f : {0.25, 0.5, 0.75})
                ok = ok && inside(tri, brep_edge_frame::reach(s.surface[i], mid, i, f * m[0].distance(m[1 + i])));
        if (ok) {
            beyond = k;
            break;
        }
    }
    require(beyond > 0.0, "A chamfer finds no room beside its edge for the wedge it bounds");
    const auto profile = [&](double t) {
        const std::array<Point, 3> x = section(s, c, t);
        return std::vector<Point>{x[1] + (x[1] - x[2]) * past[0], x[2] + (x[2] - x[1]) * past[1], x[0] + (x[0] - (x[1] + (x[2] - x[1]) * 0.5)) * beyond};
    };
    // Past an end the wedge runs on where that changes nothing: off the solid where it cuts, into it where it fills.
    const bool closed = b.m_edges[c.edge].start_vertex == b.m_edges[c.edge].end_vertex;
    double ta = t0, tb = t1;
    if (!closed && s.curve.kind() != Curve::Kind::Nurbs)
        for (int end = 0; end < 2; ++end) {
            const std::array<Point, 3>& x = tool.ends[end];
            const Vector d = s.curve.evaluate(end ? t1 : t0, 1)[1] * (end ? 1.0 : -1.0);
            const double reach = std::max(x[0].distance(x[1]), x[0].distance(x[2]));
            if (brep_classify::point(b, x[1] + (x[2] - x[1]) * 0.5 + d.normalized() * (0.01 * reach), tolerance) == harmless)
                (end ? tb : ta) += (end ? 1.0 : -1.0) * reach / d.magnitude();
        }
    constexpr double turn = 2.0 * 3.14159265358979323846;
    if (s.curve.kind() == Curve::Kind::Circle) {
        tb = std::min(tb, ta + turn - 1e-3);
        const Point o = s.curve.origin();
        const Vector z = s.curve.z();
        const auto polar = [&](const Point& p) { return std::array<double, 2>{((p - o) - z * (p - o).dot(z)).magnitude(), (p - o).dot(z)}; };
        bool turned = true;
        const std::vector<Point> first = profile(ta);
        for (double t : {0.5 * (ta + tb), tb}) {
            const std::vector<Point> other = profile(t);
            for (int i = 0; i < 3; ++i)
                turned = turned && std::hypot(polar(first[i])[0] - polar(other[i])[0], polar(first[i])[1] - polar(other[i])[1]) < 1e-11 * (1.0 + s.curve.radius());
        }
        if (turned) {
            const Vector radial = ((s.curve.point_at(ta) - o) - z * (s.curve.point_at(ta) - o).dot(z)).normalized();
            tool.solid = brep_sweep::revolve(brep_sweep::face(brep_sweep::polygon(clipped(first, o, z, radial)), {}, tolerance), o, z, closed ? turn : tb - ta, tolerance);
            return tool;
        }
    }
    // Three rails: straight where the wedge's corners run straight, else through as many stations as the tolerance asks, piece by piece between the edge curve's knots.
    const std::vector<Point> a = profile(ta), h = profile(0.5 * (ta + tb)), q = profile(0.25 * ta + 0.75 * tb), e = profile(tb);
    bool straight = !closed;
    for (int i = 0; i < 3; ++i)
        straight = straight && (a[i] + (e[i] - a[i]) * 0.5).distance(h[i]) < 1e-12 * (1.0 + a[i].distance(e[i])) && (a[i] + (e[i] - a[i]) * 0.75).distance(q[i]) < 1e-12 * (1.0 + a[i].distance(e[i]));
    if (straight) {
        tool.solid = brep_sweep::skin({Curve::line(a[0], e[0]), Curve::line(a[1], e[1]), Curve::line(a[2], e[2])}, tolerance);
        return tool;
    }
    std::vector<double> breaks{ta, 0.5 * (ta + tb), tb};
    if (s.curve.kind() == Curve::Kind::Nurbs) {
        breaks = {ta};
        for (double knot : s.curve.nurbs().get_span_vector())
            if (knot > breaks.back() + 1e-9 * (tb - ta) && knot < tb - 1e-9 * (tb - ta))
                breaks.push_back(knot);
        breaks.push_back(tb);
    }
    std::vector<BRep> sheets;
    for (size_t piece = 0; piece + 1 < breaks.size(); ++piece) {
        const double u0 = breaks[piece], u1 = breaks[piece + 1];
        std::array<Curve, 3> rails;
        for (int n = 8;; n *= 2) {
            require(n <= 2048, "A chamfer's surface is not met within the tolerance");
            std::array<std::vector<Point>, 3> points;
            std::vector<double> parameters;
            for (int k = 0; k <= n; ++k) {
                parameters.push_back(u0 + (u1 - u0) * k / n);
                const std::vector<Point> x = profile(parameters.back());
                for (int i = 0; i < 3; ++i)
                    points[i].push_back(x[i]);
            }
            for (int i = 0; i < 3; ++i)
                rails[i] = Curve(NurbsCurve::create_interpolated(points[i], parameters));
            double off = 0.0;
            for (int k = 0; k < n; k += std::max(1, n / 16)) {
                const double t = u0 + (u1 - u0) * (k + 0.5) / n;
                const std::vector<Point> x = profile(t);
                for (int i = 0; i < 3; ++i)
                    off = std::max(off, rails[i].point_at(t).distance(x[i]));
            }
            if (off < 0.01 * tolerance)
                break;
        }
        for (int i = 0; i < 3; ++i)
            sheets.push_back(brep_sew::face(Primitives::create_ruled(rails[i].nurbs(), rails[(i + 1) % 3].nurbs()), tolerance));
    }
    if (!closed)
        for (const std::vector<Point>& end : {a, e})
            sheets.push_back(brep_sweep::face(brep_sweep::polygon(end), {}, tolerance));
    tool.solid = brep_sew::solid(sheets, tolerance);
    return tool;
}

/// The block past the plane through the corners a vertex's faces are left with, where every edge at the vertex, three or more, is chamfered.
std::vector<BRep> corners(const BRep& b, const std::vector<Edge>& edges, const std::vector<Tool>& tools, double tolerance) {
    std::map<int, std::vector<std::pair<int, int>>> at; // vertex -> (chamfer, end)
    for (size_t i = 0; i < edges.size(); ++i) {
        const BRepEdge& e = b.m_edges[edges[i].edge];
        if (e.start_vertex != e.end_vertex)
            for (int end = 0; end < 2; ++end)
                at[end ? e.end_vertex : e.start_vertex].push_back({int(i), end});
    }
    std::vector<BRep> blocks;
    for (const auto& [vertex, uses] : at) {
        int incident = 0;
        for (const BRepEdge& e : b.m_edges)
            incident += !e.degenerated && (e.start_vertex == vertex || e.end_vertex == vertex);
        if (uses.size() < 3 || int(uses.size()) != incident || std::any_of(uses.begin(), uses.end(), [&](const auto& u) { return !tools[u.first].convex; }))
            continue;
        // Each face at the vertex lies between two of the edges: its corner is where their chamfers' lines on it cross.
        const Point v = b.m_vertices[vertex].point;
        std::map<int, std::vector<std::pair<Vector, double>>> faces; // face -> (edge direction from the vertex, distance on the face)
        for (const auto& [i, end] : uses) {
            const Spine s = brep_edge_frame::spine(b, edges[i].edge, edges[i].face);
            const auto [t0, t1] = s.curve.domain();
            const Vector away = s.curve.tangent_at(end ? t1 : t0) * (end ? -1.0 : 1.0);
            for (int k = 0; k < 2; ++k) {
                require(s.surface[k].kind() == Surface::Kind::Plane, "A corner of chamfers is cut between planar faces only");
                faces[s.face[k]].push_back({away, tools[i].ends[end][0].distance(tools[i].ends[end][1 + k])});
            }
        }
        std::vector<Point> points;
        Vector mean(0, 0, 0);
        for (const auto& [face, sides] : faces) {
            require(sides.size() == 2, "A corner of chamfers needs each face between two of its edges");
            const double sine = sides[0].first.cross(sides[1].first).magnitude();
            points.push_back(v + sides[0].first * (sides[1].second / sine) + sides[1].first * (sides[0].second / sine));
            mean = mean + (points.back() - v) * (1.0 / faces.size());
        }
        const Point centre = v + mean;
        Vector n(0, 0, 0);
        for (size_t i = 0; i < points.size(); ++i)
            for (size_t j = 0; j < points.size(); ++j)
                if ((points[i] - centre).cross(points[j] - centre).magnitude() > n.magnitude())
                    n = (points[i] - centre).cross(points[j] - centre);
        n = n.normalized() * (n.dot(mean) < 0.0 ? 1.0 : -1.0);
        const Vector x = (points[0] - centre).normalized(), y = n.cross(x);
        for (const Point& p : points)
            require(std::abs((p - centre).dot(n)) < tolerance, "The corners a vertex's faces are left with lie in no plane");
        std::sort(points.begin(), points.end(), [&](const Point& p, const Point& q) { return std::atan2((p - centre).dot(y), (p - centre).dot(x)) < std::atan2((q - centre).dot(y), (q - centre).dot(x)); });
        for (Point& p : points)
            p = centre + (p - centre) * 2.0;
        blocks.push_back(brep_sweep::extrude(brep_sweep::face(brep_sweep::polygon(points), {}, tolerance), n * (-2.0 * mean.dot(n)), tolerance));
    }
    return blocks;
}

}

BRep chamfer(const BRep& solid, const std::vector<Edge>& edges, Corner corner, double tolerance) {
    require(solid.is_solid(), "A chamfer needs a solid");
    require(!edges.empty(), "A chamfer needs an edge");
    std::vector<Tool> tools;
    for (const Edge& e : edges)
        tools.push_back(wedge(solid, e, tolerance));
    std::vector<std::pair<BRep, bool>> steps;
    for (const Tool& t : tools)
        steps.push_back({t.solid, t.convex});
    if (corner == Corner::Cut)
        for (const BRep& block : corners(solid, edges, tools, tolerance))
            steps.push_back({block, true});
    BRep result = solid;
    double volume = solid.volume_exact();
    for (const auto& [tool, convex] : steps) {
        bop::Report report;
        result = bop::apply(result, tool, convex ? bop::Operation::Difference : bop::Operation::Union, 0.0, &report);
        require(report.failure.empty(), "A chamfer's wedge is not " + std::string(convex ? "cut: " : "joined: ") + report.failure);
        const double after = result.volume_exact();
        require(convex ? after < volume : after > volume, "A chamfer's wedge changes nothing");
        volume = after;
    }
    brep_make::checked(result, "A chamfered solid");
    return result;
}

}
