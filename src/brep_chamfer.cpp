#include "brep_chamfer.h"
#include "brep_blend.h"
#include "brep_classify.h"
#include "brep_sweep.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <stdexcept>
#include <utility>

namespace laika_cpp::brep_chamfer {
namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Sections
// ═══════════════════════════════════════════════════════════════════════════
/// Return the signed distance of a point from the surface along the normal at its foot.
double side(const Surface& s, const Point& q) {

    const std::pair<double, double> uv = s.closest_parameters(q);

    return (q - s.point_at(uv.first, uv.second)).dot(s.normal_at(uv.first, uv.second));
}

/// Return the point where the ray from p along w crosses the surface between a and b.
Point bisected(
    const Surface& s,
    const Point& p,
    const Vector& w,
    double a,
    double b
) {

    double fa = side(s, p + w * a);

    for (int i = 0; i < 80; ++i) {
        const double c = 0.5 * (a + b);
        const double fc = side(s, p + w * c);

        if (fa * fc <= 0.0) {
            b = c;
        } else {
            a = c;
            fa = fc;
        }
    }

    return p + w * (0.5 * (a + b));
}

/// Return where the ray from p along w first crosses the surface within reach.
Point hit(
    const Surface& s,
    const Point& p,
    const Vector& w,
    double reach
) {

    constexpr int steps = 512;
    double a = reach / steps;
    double fa = side(s, p + w * a);

    for (int k = 2; k <= steps; ++k) {
        const double b = reach * k / steps;
        const double fb = side(s, p + w * b);

        if (fa * fb <= 0.0)
            return bisected(
                s,
                p,
                w,
                a,
                b
            );

        a = b;
        fa = fb;
    }

    throw std::runtime_error("A chamfer at an angle does not reach the other face");
}

/// Return a distance at fraction f of the edge, running linearly to its end value where given.
double distance_at(double start, double end, double f) {

    if (end < 0.0)
        return start;

    return start + (end - start) * f;
}

/// Return the chamfer's section at an edge parameter.
brep_blend::Cross section(const brep_edge_frame::Spine& s, const Edge& c, double t) {

    const std::pair<double, double> domain = s.curve.domain();
    const double f = (t - domain.first) / (domain.second - domain.first);
    const double first = distance_at(c.first, c.first_end, f);
    const double second = distance_at(c.second, c.second_end, f);
    const brep_edge_frame::Station st = brep_edge_frame::station(s, t);
    const Point p = brep_edge_frame::reach(
        s.surface[0],
        st,
        0,
        first
    );

    if (!c.angle) {
        const Point q = brep_edge_frame::reach(
            s.surface[1],
            st,
            1,
            second
        );
        return {st.e, p, q, st.e, 0.0};
    }

    const Vector a = (st.e - p).normalized();
    Vector m = st.t.cross(a);

    if (m.dot(st.g[1]) < 0.0)
        m = -m;

    const Point q = hit(
        s.surface[1],
        p,
        a * std::cos(second) + m * std::sin(second),
        16.0 * first
    );

    return {st.e, p, q, st.e, 0.0};
}

/// Section of one chamfer as a function of the edge parameter.
struct SectionAt {
    const brep_edge_frame::Spine& spine; // Edge with its two faces.
    const Edge& edge; // Edge to chamfer.

    /// Return the section at an edge parameter.
    brep_blend::Cross operator()(double t) const {
        return section(spine, edge, t);
    }
};

/// Return the wedge a chamfer cuts away or fills in.
brep_blend::Tool wedge(
    const BRep& b,
    const Edge& c,
    double tolerance,
    const brep_classify::Solid& classified
) {

    const brep_edge_frame::Spine s = brep_edge_frame::spine(b, c.edge, c.face);

    return brep_blend::wedge(
        b,
        s,
        c.edge,
        SectionAt{s, c},
        tolerance,
        &classified
    );
}

// ═══════════════════════════════════════════════════════════════════════════
// Corners
// ═══════════════════════════════════════════════════════════════════════════
/// End of a chamfered edge at a vertex.
struct EdgeEnd {
    int chamfer = -1; // Chamfer index.
    int end = 0; // 0 at the edge's start, 1 at its end.
};

/// Side of a face at a vertex, along a chamfered edge.
struct FaceSide {
    Vector away; // Edge direction from the vertex.
    double distance = 0.0; // Chamfer distance on the face.
};

/// Counterclockwise order of points about a center in the plane of x and y.
struct AngleOrder {
    Point center; // Center of the points.
    Vector x; // First axis of the plane.
    Vector y; // Second axis of the plane.

    /// Return the angle of a point about the center.
    double angle(const Point& p) const {
        return std::atan2((p - center).dot(y), (p - center).dot(x));
    }

    /// Return whether p comes before q.
    bool operator()(const Point& p, const Point& q) const {
        return angle(p) < angle(q);
    }
};

/// Return the chamfered edge ends at every vertex.
std::map<int, std::vector<EdgeEnd>> ends_by_vertex(
    const BRep& b,
    const std::vector<Edge>& edges
) {

    std::map<int, std::vector<EdgeEnd>> at;

    for (size_t i = 0; i < edges.size(); ++i) {
        const BRepEdge& e = b.m_edges[edges[i].edge];

        if (e.start_vertex == e.end_vertex)
            continue;

        at[e.start_vertex].push_back({static_cast<int>(i), 0});
        at[e.end_vertex].push_back({static_cast<int>(i), 1});
    }

    return at;
}

/// Return whether three or more edges meet at a vertex, all chamfered and convex.
bool is_cut_corner(
    const BRep& b,
    int vertex,
    const std::vector<EdgeEnd>& uses,
    const std::vector<brep_blend::Tool>& tools
) {

    int incident = 0;

    for (const BRepEdge& e : b.m_edges)
        if (!e.degenerated && (e.start_vertex == vertex || e.end_vertex == vertex))
            ++incident;

    if (uses.size() < 3 || static_cast<int>(uses.size()) != incident)
        return false;

    for (const EdgeEnd& use : uses)
        if (!tools[use.chamfer].convex)
            return false;

    return true;
}

/// Return the two chamfered sides of every face at a vertex.
std::map<int, std::vector<FaceSide>> sides_by_face(
    const BRep& b,
    const std::vector<Edge>& edges,
    const std::vector<brep_blend::Tool>& tools,
    const std::vector<EdgeEnd>& uses
) {

    std::map<int, std::vector<FaceSide>> faces;

    for (const EdgeEnd& use : uses) {
        const Edge& edge = edges[use.chamfer];
        const brep_edge_frame::Spine s = brep_edge_frame::spine(b, edge.edge, edge.face);
        const std::pair<double, double> domain = s.curve.domain();
        const brep_blend::Cross& cross = tools[use.chamfer].ends[use.end];
        const std::array<double, 2> widths{cross.e.distance(cross.p), cross.e.distance(cross.q)};
        Vector away = s.curve.tangent_at(domain.first);

        if (use.end == 1)
            away = s.curve.tangent_at(domain.second) * -1.0;

        for (int k = 0; k < 2; ++k) {
            brep_edge_frame::require(
                s.surface[k].kind() == Surface::Kind::Plane,
                "A corner of chamfers is cut between planar faces only"
            );
            faces[s.face[k]].push_back({away, widths[k]});
        }
    }

    return faces;
}

/// Return the normal of the widest triangle of a center and two points, against the mean offset.
Vector corner_normal(const std::vector<Point>& points, const Point& center, const Vector& mean) {

    Vector n(0, 0, 0);

    for (const Point& p : points) {
        for (const Point& q : points) {
            const Vector turn = (p - center).cross(q - center);

            if (turn.magnitude() > n.magnitude())
                n = turn;
        }
    }

    if (n.dot(mean) < 0.0)
        return n.normalized();

    return n.normalized() * -1.0;
}

/// Return the block past the plane through the corners a vertex's faces are left with.
BRep corner_block(
    const Point& v,
    const std::map<int, std::vector<FaceSide>>& faces,
    double tolerance
) {

    std::vector<Point> points;
    Vector mean(0, 0, 0);

    for (const std::pair<const int, std::vector<FaceSide>>& entry : faces) {
        const std::vector<FaceSide>& sides = entry.second;
        brep_edge_frame::require(
            sides.size() == 2,
            "A corner of chamfers needs each face between two of its edges"
        );
        const Vector& a = sides[0].away;
        const Vector& b = sides[1].away;
        const double sine = a.cross(b).magnitude();
        points.push_back(v + a * (sides[1].distance / sine) + b * (sides[0].distance / sine));
        mean = mean + (points.back() - v) * (1.0 / faces.size());
    }

    const Point center = v + mean;
    const Vector n = corner_normal(points, center, mean);
    const Vector x = (points[0] - center).normalized();

    for (const Point& p : points)
        brep_edge_frame::require(
            std::abs((p - center).dot(n)) < tolerance,
            "The corners a vertex's faces are left with lie in no plane"
        );

    std::sort(points.begin(), points.end(), AngleOrder{center, x, n.cross(x)});

    for (Point& p : points)
        p = center + (p - center) * 2.0;

    const BRep base = brep_sweep::face(brep_sweep::polygon(points), {}, tolerance);

    return brep_sweep::extrude(base, n * (-2.0 * mean.dot(n)), tolerance);
}

/// Return the block of every vertex whose edges, three or more, are all chamfered.
std::vector<BRep> corners(
    const BRep& b,
    const std::vector<Edge>& edges,
    const std::vector<brep_blend::Tool>& tools,
    double tolerance
) {

    std::vector<BRep> blocks;
    const std::map<int, std::vector<EdgeEnd>> at = ends_by_vertex(b, edges);

    for (const std::pair<const int, std::vector<EdgeEnd>>& entry : at) {
        const bool cut = is_cut_corner(
            b,
            entry.first,
            entry.second,
            tools
        );

        if (!cut)
            continue;

        const std::map<int, std::vector<FaceSide>> faces = sides_by_face(
            b,
            edges,
            tools,
            entry.second
        );
        blocks.push_back(corner_block(b.m_vertices[entry.first].point, faces, tolerance));
    }

    return blocks;
}

}

BRep chamfer(
    const BRep& solid,
    const std::vector<Edge>& edges,
    Corner corner,
    double tolerance
) {

    brep_edge_frame::require(solid.is_solid(), "A chamfer needs a solid");
    brep_edge_frame::require(!edges.empty(), "A chamfer needs an edge");
    const brep_classify::Solid classified(solid, false);
    std::vector<brep_blend::Tool> tools;

    for (const Edge& e : edges)
        tools.push_back(wedge(
            solid,
            e,
            tolerance,
            classified
        ));

    std::vector<std::pair<BRep, bool>> closing;

    if (corner == Corner::Cut) {
        const std::vector<BRep> blocks = corners(
            solid,
            edges,
            tools,
            tolerance
        );

        for (const BRep& block : blocks)
            closing.push_back({block, true});
    }

    return brep_blend::applied(
        solid,
        tools,
        closing,
        "A chamfered solid",
        tolerance
    );
}

}
