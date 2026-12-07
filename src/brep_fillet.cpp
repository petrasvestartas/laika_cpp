#include "brep_fillet.h"
#include "bop.h"
#include "brep_blend.h"
#include "brep_classify.h"
#include "brep_sew.h"
#include "brep_sweep.h"
#include "xform.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <tuple>

namespace laika_cpp::brep_fillet {
namespace {

using brep_blend::Cross;
using brep_blend::Tool;
using brep_edge_frame::require;
using brep_edge_frame::Spine;
using brep_edge_frame::Station;

/// The distance of a point from face i's surface along the normal out of the solid, and that normal.
double off(const Spine& s, int i, const Point& x, const Point& e, Vector& n) {
    const Surface& surface = s.surface[i];
    auto [u, v] = brep_edge_frame::foot(surface, x);
    if (surface.kind() == Surface::Kind::Cylinder) {
        // On the axis every point round it is as close: the one toward the edge.
        const Vector z = surface.z(), w = (x - surface.origin()) - z * (x - surface.origin()).dot(z);
        if (w.magnitude() < 1e-9 * surface.radius())
            std::tie(u, v) = surface.closest_parameters(x + ((e - x) - z * (e - x).dot(z)) * 0.5);
    }
    n = surface.normal_at(u, v) * s.out[i];
    return (x - surface.point_at(u, v)).dot(n);
}

/// The rolling ball's section at an edge parameter: its centre in the plane square to the edge, the ball's radius from both faces, in the solid at a convex edge and outside it at a concave one.
Cross ball(const Spine& s, double t, double radius, bool convex) {
    const Station st = brep_edge_frame::station(s, t);
    if (radius <= 0.0)
        return {st.e, st.e, st.e, st.e, std::sqrt(0.5 * std::max(0.0, 1.0 + st.n[0].dot(st.n[1])))};
    const double side = convex ? -radius : radius;
    Point c = st.e + (st.n[0] + st.n[1]) * (side / (1.0 + st.n[0].dot(st.n[1])));
    std::array<Vector, 2> n{st.n[0], st.n[1]};
    double worst = 1e300;
    for (int k = 0; k < 60 && worst > 1e-14 * radius; ++k) {
        const std::array<double, 3> f{off(s, 0, c, st.e, n[0]) - side, off(s, 1, c, st.e, n[1]) - side, (c - st.e).dot(st.t)};
        worst = std::max({std::abs(f[0]), std::abs(f[1]), std::abs(f[2])});
        if (worst <= 1e-14 * radius)
            break;
        const Vector a = n[1].cross(st.t), b = st.t.cross(n[0]), d = n[0].cross(n[1]);
        const double det = n[0].dot(a);
        require(std::abs(det) > 1e-12, "No ball of the radius touches both faces of a rounded edge");
        c = c - (a * f[0] + b * f[1] + d * f[2]) * (1.0 / det);
    }
    require(worst < 1e-9 * radius, "No ball of the radius touches both faces of a rounded edge");
    const Point p = c - n[0] * side, q = c - n[1] * side, m = p + (q - p) * 0.5;
    const double reach = c.distance(m);
    require(reach > 1e-9 * radius, "The faces of a rounded edge are tangent along it");
    return {st.e, p, q, c + (m - c) * (radius * radius / (reach * reach)), reach / radius};
}

/// A block on the side of a plane its normal points to, wide enough to hold a ball of this size about the point.
BRep half(const Point& on, const Vector& normal, double size) {
    const Vector z = normal.normalized();
    const Point centre = on + z * size;
    BRep b = BRep::create_box(2 * size, 2 * size, 2 * size);
    if (z[2] < 1.0 - 1e-15)
        b.transform(z[2] < -1.0 + 1e-15 ? Xform::rotation_x(3.14159265358979323846) : Xform::rotation(Vector(-z[1], z[0], 0.0), std::atan2(std::hypot(z[0], z[1]), z[2])));
    b.transform(Xform::translation(centre[0], centre[1], centre[2]));
    return b;
}

BRep combined(const BRep& a, const BRep& b, bop::Operation operation) {
    bop::Report report;
    BRep result = bop::apply(a, b, operation, 0.0, &report);
    require(report.failure.empty(), "A rounded corner's block is not built: " + report.failure);
    return result;
}

bool halfspace_solid(const std::vector<std::pair<Point, Vector>>& keep, double size, double tolerance, BRep& out) {
    struct Half {
        Point on;
        Vector out;
    };
    std::vector<Half> planes;
    planes.reserve(keep.size());
    for (const auto& [on, inward] : keep) {
        const double len = inward.magnitude();
        if (len <= 1e-15)
            return false;
        planes.push_back({on, inward * (-1.0 / len)});
    }
    const double eps = std::max(tolerance, 1e-9 * size);
    std::vector<Point> pts;
    for (size_t i = 0; i < planes.size(); ++i)
        for (size_t j = i + 1; j < planes.size(); ++j)
            for (size_t k = j + 1; k < planes.size(); ++k) {
                const Vector &a = planes[i].out, &b = planes[j].out, &c = planes[k].out;
                const double det = a.dot(b.cross(c));
                if (std::abs(det) < 1e-10)
                    continue;
                const Point o = planes[i].on;
                const Point p = o + (c.cross(a) * b.dot(planes[j].on - o) + a.cross(b) * c.dot(planes[k].on - o)) * (1.0 / det);
                bool ok = true;
                for (const Half& h : planes)
                    if (h.out.dot(p - h.on) > 10.0 * eps) {
                        ok = false;
                        break;
                    }
                for (const Point& prev : pts)
                    if (prev.distance(p) <= 10.0 * eps) {
                        ok = false;
                        break;
                    }
                if (ok)
                    pts.push_back(p);
            }
    if (pts.size() < 4)
        return false;
    std::vector<BRep> sheets;
    for (const Half& h : planes) {
        std::vector<Point> ring;
        for (const Point& p : pts)
            if (std::abs(h.out.dot(p - h.on)) <= 10.0 * eps)
                ring.push_back(p);
        if (ring.size() < 3)
            continue;
        Point cm(0, 0, 0);
        for (const Point& p : ring)
            cm += Vector(p[0], p[1], p[2]) * (1.0 / ring.size());
        const Vector ref = std::abs(h.out[0]) < 0.9 ? Vector(1, 0, 0) : Vector(0, 1, 0);
        const Vector ux = (ref - h.out * ref.dot(h.out)).normalized(), uy = h.out.cross(ux);
        std::vector<std::pair<double, Point>> sorted;
        sorted.reserve(ring.size());
        for (const Point& p : ring)
            sorted.push_back({std::atan2((p - cm).dot(uy), (p - cm).dot(ux)), p});
        std::sort(sorted.begin(), sorted.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
        std::vector<Point> poly;
        for (const auto& [ang, p] : sorted)
            if (poly.empty() || poly.back().distance(p) > 10.0 * eps)
                poly.push_back(p);
        if (poly.size() >= 3 && poly.front().distance(poly.back()) <= 10.0 * eps)
            poly.pop_back();
        if (poly.size() >= 3)
            sheets.push_back(brep_sweep::face(brep_sweep::polygon(poly), {}, tolerance));
    }
    if (sheets.size() < 4)
        return false;
    try {
        out = brep_sew::solid(sheets, std::max(tolerance, 20.0 * eps));
        return out.is_solid();
    } catch (const std::exception&) {
        return false;
    }
}

/// What a ball that touches every face at a vertex leaves of the corner past the rounds' ends, where every edge at the vertex, three or more, is rounded to one radius and they are all convex or all concave.
std::vector<std::pair<BRep, bool>> corners(const BRep& b, const std::vector<Edge>& edges, const std::vector<Tool>& tools, double tolerance) {
    std::map<int, std::vector<std::pair<int, int>>> at; // vertex -> (round, end)
    for (size_t i = 0; i < edges.size(); ++i) {
        const BRepEdge& e = b.m_edges[edges[i].edge];
        if (e.start_vertex != e.end_vertex)
            for (int end = 0; end < 2; ++end)
                at[end ? e.end_vertex : e.start_vertex].push_back({int(i), end});
    }
    std::vector<std::pair<BRep, bool>> blocks;
    for (const auto& [vertex, uses] : at) {
        int incident = 0;
        for (const BRepEdge& e : b.m_edges)
            incident += !e.degenerated && (e.start_vertex == vertex || e.end_vertex == vertex);
        if (uses.size() < 3 || int(uses.size()) != incident)
            continue;
        const bool convex = tools[uses[0].first].convex;
        const double radius = edges[uses[0].first].radius;
        const Point v = b.m_vertices[vertex].point;
        // The ball's centre: the radius from every face, found from the centres the rounds end on.
        Point centre(0, 0, 0);
        std::vector<Vector> away;
        std::map<int, std::pair<Point, Vector>> planes;
        for (const auto& [i, end] : uses) {
            require(tools[i].convex == convex && edges[i].radius_end < 0.0 && std::abs(edges[i].radius - radius) < tolerance, "Rounds that meet at a vertex are closed where they are of one radius and all convex or all concave");
            const Spine s = brep_edge_frame::spine(b, edges[i].edge);
            const auto [t0, t1] = s.curve.domain();
            const Station st = brep_edge_frame::station(s, end ? t1 : t0);
            away.push_back(st.t * (end ? -1.0 : 1.0));
            for (int k = 0; k < 2; ++k) {
                require(s.surface[k].kind() == Surface::Kind::Plane, "Rounds that meet at a vertex are closed between planar faces");
                planes[s.face[k]] = {st.e, st.n[k]};
            }
        }
        // Least squares over the planes moved by the radius: three or more that cross in a point.
        double a[3][3] = {}, rhs[3] = {};
        for (const auto& [face, plane] : planes) {
            const Vector& n = plane.second;
            const double d = (plane.first - Point(0, 0, 0)).dot(n) + (convex ? -radius : radius);
            for (int r = 0; r < 3; ++r) {
                rhs[r] += d * n[r];
                for (int c = 0; c < 3; ++c)
                    a[r][c] += n[r] * n[c];
            }
        }
        const auto det3 = [](const double m[3][3]) { return m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]); };
        const double det = det3(a);
        require(std::abs(det) > 1e-10, "The faces at a rounded vertex do not cross in a point");
        for (int k = 0; k < 3; ++k) {
            double m[3][3];
            for (int r = 0; r < 3; ++r)
                for (int c = 0; c < 3; ++c)
                    m[r][c] = c == k ? rhs[r] : a[r][c];
            centre[k] = det3(m) / det;
        }
        for (const auto& [face, plane] : planes)
            require(std::abs(std::abs((centre - plane.first).dot(plane.second)) - radius) < tolerance, "No ball of the radius touches every face at a rounded vertex");
        // The corner past the planes through the centre square to each edge, less the ball.
        const double size = 4.0 * (centre.distance(v) + radius);
        if (!convex) {
            Point deepest = v;
            for (const auto& [face, plane] : planes)
                deepest = deepest - plane.second * (0.125 * radius);
            require(brep_classify::point(b, deepest, tolerance) == brep_classify::State::Inside, "A rounded inside corner has no solid behind it");
        }
        std::vector<std::pair<Point, Vector>> keep = {
            {centre - Vector(size, 0, 0), Vector(1, 0, 0)}, {centre + Vector(size, 0, 0), Vector(-1, 0, 0)},
            {centre - Vector(0, size, 0), Vector(0, 1, 0)}, {centre + Vector(0, size, 0), Vector(0, -1, 0)},
            {centre - Vector(0, 0, size), Vector(0, 0, 1)}, {centre + Vector(0, 0, size), Vector(0, 0, -1)}
        };
        for (const Vector& w : away)
            keep.push_back({centre, w * -1.0});
        if (!convex)
            for (const auto& [face, plane] : planes)
                keep.push_back({v - plane.second * (0.125 * radius), plane.second});
        BRep block;
        if (!halfspace_solid(keep, size, tolerance, block)) {
            block = half(centre, away[0] * -1.0, size);
            for (size_t i = 1; i < away.size(); ++i)
                block = combined(block, half(centre, away[i] * -1.0, size), bop::Operation::Intersection);
            if (!convex)
                for (const auto& [face, plane] : planes)
                    block = combined(block, half(v - plane.second * (0.125 * radius), plane.second, size), bop::Operation::Intersection);
        }
        BRep sphere = BRep::create_sphere(radius);
        sphere.transform(Xform::translation(centre[0], centre[1], centre[2]));
        blocks.push_back({combined(block, sphere, bop::Operation::Difference), convex});
    }
    return blocks;
}

}

BRep fillet(const BRep& solid, const std::vector<Edge>& edges, double tolerance) {
    require(solid.is_solid(), "A fillet needs a solid");
    require(!edges.empty(), "A fillet needs an edge");
    const brep_classify::Solid classified(solid, false);
    std::vector<Tool> tools;
    for (const Edge& e : edges) {
        require(e.radius > 0.0 || e.radius_end > 0.0, "A fillet needs a radius");
        const Spine s = brep_edge_frame::spine(solid, e.edge);
        const auto [t0, t1] = s.curve.domain();
        const Station mid = brep_edge_frame::station(s, 0.5 * (t0 + t1));
        const bool convex = mid.g[1].dot(mid.n[0]) < 0.0;
        tools.push_back(brep_blend::wedge(solid, s, e.edge, [&](double t) { return ball(s, t, e.radius_end < 0.0 ? e.radius : e.radius + (e.radius_end - e.radius) * (t - t0) / (t1 - t0), convex); }, tolerance, &classified));
    }
    return brep_blend::applied(solid, tools, corners(solid, edges, tools, tolerance), "A rounded solid", tolerance);
}

BRep conic(const BRep& solid, int edge, double first, double second, double rho, int face, double tolerance) {
    require(solid.is_solid() && rho > 0.0 && rho < 1.0 && first > 0.0 && second > 0.0, "A conic blend needs a solid, two distances and a fullness between 0 and 1");
    const Spine s = brep_edge_frame::spine(solid, edge, face);
    const Tool tool = brep_blend::wedge(solid, s, edge, [&](double t) {
        const Station st = brep_edge_frame::station(s, t);
        const Point p = brep_edge_frame::reach(s.surface[0], st, 0, first), q = brep_edge_frame::reach(s.surface[1], st, 1, second);
        // Where the faces' tangents at p and q cross, in the plane square to the edge: 2 x 2 in that plane.
        Vector n[2];
        for (int i = 0; i < 2; ++i) {
            const auto [u, v] = s.surface[i].closest_parameters(i ? q : p);
            n[i] = s.surface[i].normal_at(u, v);
        }
        const Vector d0 = n[0].cross(st.t), d1 = n[1].cross(st.t), between = q - p;
        const double det = d0.cross(d1).dot(st.t);
        brep_edge_frame::require(std::abs(det) > 1e-12, "The faces of a blended edge are tangent along it");
        return Cross{st.e, p, q, p + d0 * (between.cross(d1).dot(st.t) / det), rho / (1.0 - rho)};
    }, tolerance);
    return brep_blend::applied(solid, {tool}, {}, "A solid with a conic blend", tolerance);
}

}
