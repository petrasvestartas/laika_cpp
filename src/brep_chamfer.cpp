#include "brep_chamfer.h"
#include "brep_blend.h"
#include "brep_classify.h"
#include "brep_sweep.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>

namespace laika_cpp::brep_chamfer {
namespace {

using brep_edge_frame::require;
using brep_edge_frame::Spine;
using brep_edge_frame::Station;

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

/// The chamfer's section at an edge parameter.
brep_blend::Cross cross(const Spine& s, const Edge& c, double t) {
    const std::array<Point, 3> x = section(s, c, t);
    return {x[0], x[1], x[2], x[0], 0.0};
}

using brep_blend::Tool;

Tool wedge(const BRep& b, const Edge& c, double tolerance, const brep_classify::Solid& classified) {
    const Spine s = brep_edge_frame::spine(b, c.edge, c.face);
    return brep_blend::wedge(b, s, c.edge, [&](double t) { return cross(s, c, t); }, tolerance, &classified);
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
                faces[s.face[k]].push_back({away, tools[i].ends[end].e.distance(k ? tools[i].ends[end].q : tools[i].ends[end].p)});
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
    const brep_classify::Solid classified(solid, false);
    std::vector<Tool> tools;
    for (const Edge& e : edges)
        tools.push_back(wedge(solid, e, tolerance, classified));
    std::vector<std::pair<BRep, bool>> closing;
    if (corner == Corner::Cut)
        for (const BRep& block : corners(solid, edges, tools, tolerance))
            closing.push_back({block, true});
    return brep_blend::applied(solid, tools, closing, "A chamfered solid", tolerance);
}

}
