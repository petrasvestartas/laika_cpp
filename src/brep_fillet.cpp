#include "brep_fillet.h"
#include "aabb.h"
#include "bop.h"
#include "brep_blend.h"
#include "brep_check.h"
#include "brep_classify.h"
#include "brep_make.h"
#include "brep_near.h"
#include "brep_sew.h"
#include "brep_sweep.h"
#include "brep_tweak.h"
#include "primitives.h"
#include "xform.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <set>

namespace laika_cpp::brep_fillet {
namespace {

constexpr double UNSET = 1e300;
constexpr double WIDE = 1e5;
const std::string NO_BALL = "No ball of the radius touches both faces of a rounded edge";

// ═══════════════════════════════════════════════════════════════════════════
// Rolling ball
// ═══════════════════════════════════════════════════════════════════════════
/// Return 1 where a condition holds and -1 where it does not.
double sign_of(bool positive) {

    if (positive)
        return 1.0;

    return -1.0;
}

/// Return the larger of the magnitudes of three residuals.
double largest(const std::array<double, 3>& f) {
    return std::max({std::abs(f[0]), std::abs(f[1]), std::abs(f[2])});
}

/// Compute one damped 2D Newton step on a NURBS surface jet, false when converged or singular.
bool step_refined_foot(
    const xyz& q,
    const std::array<xyz, 6>& d,
    double& du,
    double& dv
) {

    const xyz r = q - d[0];
    const double gu = d[3].dot(r);
    const double gv = d[1].dot(r);

    if (std::abs(gu) < 1e-14 && std::abs(gv) < 1e-14)
        return false;

    double huu = d[3].dot(d[3]) - r.dot(d[5]);
    double huv = d[3].dot(d[1]) - r.dot(d[4]);
    double hvv = d[1].dot(d[1]) - r.dot(d[2]);
    double det = huu * hvv - huv * huv;

    if (det <= 1e-20) {
        huu = d[3].dot(d[3]);
        huv = d[3].dot(d[1]);
        hvv = d[1].dot(d[1]);
        det = huu * hvv - huv * huv;

        if (det <= 1e-30)
            return false;
    }

    du = (hvv * gu - huv * gv) / det;
    dv = (huu * gv - huv * gu) / det;

    return true;
}

/// Return the parameters of the foot of a point on a freeform surface, stepped on by Newton.
std::pair<double, double> refined_foot(
    const Surface& surface,
    const Point& x,
    const std::pair<double, double>& start
) {

    const NurbsSurface& ns = surface.nurbs();
    const std::pair<double, double> u_range = surface.domain(0);
    const std::pair<double, double> v_range = surface.domain(1);
    const xyz q{x[0], x[1], x[2]};
    double u = std::clamp(start.first, u_range.first, u_range.second);
    double v = std::clamp(start.second, v_range.first, v_range.second);
    std::array<xyz, 6> d{};

    for (int k = 0; k < 8; ++k) {
        double du = 0.0;
        double dv = 0.0;

        if (!ns.jet(
            u,
            v,
            2,
            d
        ) ||
            !step_refined_foot(
                q,
                d,
                du,
                dv
            ))
            break;

        const double un = std::clamp(u + du, u_range.first, u_range.second);
        const double vn = std::clamp(v + dv, v_range.first, v_range.second);

        if (std::abs(un - u) < 1e-15 * (u_range.second - u_range.first) &&
            std::abs(vn - v) < 1e-15 * (v_range.second - v_range.first))
            break;

        u = un;
        v = vn;
    }

    return {u, v};
}

/// Check whether a warm-started NURBS foot is orthogonal and interior within max_reach.
bool warm_nurbs_foot_valid(
    const Surface& surface,
    const Point& x,
    const std::pair<double, double>& uv,
    double max_reach,
    Point& foot_out,
    Vector& normal_out
) {

    const std::pair<double, double> u_dom = surface.domain(0);
    const std::pair<double, double> v_dom = surface.domain(1);
    const double eps_u = 1e-11 * (u_dom.second - u_dom.first);
    const double eps_v = 1e-11 * (v_dom.second - v_dom.first);

    if (uv.first <= u_dom.first + eps_u || uv.first >= u_dom.second - eps_u ||
        uv.second <= v_dom.first + eps_v || uv.second >= v_dom.second - eps_v)
        return false;

    std::array<xyz, 6> d{};

    if (!surface.nurbs().jet(
        uv.first,
        uv.second,
        1,
        d
    ))
        return false;

    foot_out = Point(d[0][0], d[0][1], d[0][2]);

    if (foot_out.distance(x) > max_reach)
        return false;

    const xyz r = xyz{x[0], x[1], x[2]} - d[0];

    if (std::abs(d[2].dot(r)) > 1e-11 * (1.0 + d[2].length()) ||
        std::abs(d[1].dot(r)) > 1e-11 * (1.0 + d[1].length()))
        return false;

    const xyz cr = d[2].cross(d[1]);
    const double len = cr.length();

    if (!(len > 1e-12))
        return false;

    normal_out = Vector(cr[0] / len, cr[1] / len, cr[2] / len);

    return true;
}

/// Return the distance of a point off face i, using a warm-started NURBS foot hint when valid.
double off_hinted(
    const brep_edge_frame::Spine& s,
    int i,
    const Point& x,
    const Point& e,
    double max_reach,
    std::pair<double, double>& uv_hint,
    bool& has_hint,
    Vector& n
) {

    const Surface& surface = s.surface[i];

    if (surface.kind() == Surface::Kind::Nurbs && has_hint) {
        const std::pair<double, double> cand = refined_foot(surface, x, uv_hint);
        Point foot_pt;
        Vector unit_n;

        if (warm_nurbs_foot_valid(
            surface,
            x,
            cand,
            max_reach,
            foot_pt,
            unit_n
        )) {
            uv_hint = cand;
            n = unit_n * s.out[i];
            return (x - foot_pt).dot(n);
        }
    }

    std::pair<double, double> uv = brep_edge_frame::foot(surface, x);

    if (surface.kind() == Surface::Kind::Nurbs) {
        uv = refined_foot(surface, x, uv);
        uv_hint = uv;
        has_hint = true;
    }

    if (surface.kind() == Surface::Kind::Cylinder) {
        const Vector z = surface.z();
        const Vector w = (x - surface.origin()) - z * (x - surface.origin()).dot(z);

        if (w.magnitude() < 1e-6 * surface.radius()) {
            const Vector toward = e - x;
            uv = surface.closest_parameters(x + (toward - z * toward.dot(z)) * 0.5);
        }
    }

    n = surface.normal_at(uv.first, uv.second) * s.out[i];

    return (x - surface.point_at(uv.first, uv.second)).dot(n);
}

/// Return the distance of a point off face i along the normal out of the solid, and that normal.
double off(
    const brep_edge_frame::Spine& s,
    int i,
    const Point& x,
    const Point& e,
    Vector& n
) {

    std::pair<double, double> uv{0.0, 0.0};
    bool has_hint = false;

    return off_hinted(
        s,
        i,
        x,
        e,
        0.0,
        uv,
        has_hint,
        n
    );
}

/// Newton step of a ball's centre held to two faces and to the plane square to a direction.
struct BallStep {
    Vector a; // Direction that moves off the first face alone.
    Vector b; // Direction that moves off the second face alone.
    Vector d; // Direction that moves along both faces.
    double det; // Volume of the two normals and the direction.

    /// Build the step from the normals of the faces and the direction.
    BallStep(const Vector& n0, const Vector& n1, const Vector& t)
        : a(n1.cross(t)),
        b(t.cross(n0)),
        d(n0.cross(n1)),
        det(n0.dot(a)) {}

    /// Return the step that undoes the residuals, damped.
    Vector undo(const std::array<double, 3>& f, double damp) const {
        return (a * f[0] + b * f[1] + d * f[2]) * (damp / det);
    }
};

/// Return the centre of a ball that touches the tangent planes of both faces at a station.
Point tangent_centre(const Point& from, const std::array<Vector, 2>& n, double side) {
    return from + (n[0] + n[1]) * (side / (1.0 + n[0].dot(n[1])));
}

/// Return the section of a ball that touches two faces with these normals.
brep_blend::Cross cross_from_ball(
    const Point& c,
    const Vector& n0,
    const Vector& n1,
    double r,
    double side
) {

    const Point p = c - n0 * side;
    const Point q = c - n1 * side;
    const Point m = p + (q - p) * 0.5;
    const double reach = c.distance(m);
    brep_edge_frame::require(reach > 1e-9 * r, "The faces of a rounded edge are tangent along it");
    const Point w = c + (m - c) * (r * r / (reach * reach));

    return {w, p, q, w, reach / r};
}

/// Return how far a ball is off both faces and its centre off the plane square to a direction.
std::array<double, 3> ball_gaps(
    const brep_edge_frame::Spine& s,
    const Point& c,
    const Point& from,
    const Vector& direction,
    double side,
    Vector& n0,
    Vector& n1
) {

    const double f0 = off(
        s,
        0,
        c,
        from,
        n0
    ) -
        side;
    const double f1 = off(
        s,
        1,
        c,
        from,
        n1
    ) -
        side;

    return {f0, f1, (c - from).dot(direction)};
}

/// Evaluate the ball centre's signed face offsets and section-plane residual with UV hints.
std::array<double, 3> ball_residual_hinted(
    const brep_edge_frame::Spine& s,
    const brep_edge_frame::Station& st,
    const Point& c,
    double side,
    double reach,
    std::array<std::pair<double, double>, 2>& uv_hint,
    std::array<bool, 2>& has_hint,
    std::array<Vector, 2>& n
) {

    const double f0 = off_hinted(
        s,
        0,
        c,
        st.e,
        reach,
        uv_hint[0],
        has_hint[0],
        n[0]
    ) -
        side;
    const double f1 = off_hinted(
        s,
        1,
        c,
        st.e,
        reach,
        uv_hint[1],
        has_hint[1],
        n[1]
    ) -
        side;

    return {f0, f1, (c - st.e).dot(st.t)};
}

/// Return the section of the rolling ball at a parameter of the edge.
brep_blend::Cross ball(
    const brep_edge_frame::Spine& s,
    double t,
    double radius,
    bool convex
) {

    const brep_edge_frame::Station st = brep_edge_frame::station(s, t);

    if (radius <= 0.0)
        return {st.e, st.e, st.e, st.e, std::sqrt(0.5 * std::max(0.0, 1.0 + st.n[0].dot(st.n[1])))};

    const double side = radius * sign_of(!convex);
    const double reach = 2.5 * radius + 1e-6;
    Point c = tangent_centre(st.e, st.n, side);
    std::array<Vector, 2> n = st.n;
    std::array<std::pair<double, double>, 2> uv_hint{{{0.0, 0.0}, {0.0, 0.0}}};
    std::array<bool, 2> has_hint{false, false};
    double worst = UNSET;

    for (int k = 0; k < 60 && worst > 1e-14 * radius; ++k) {
        const std::array<double, 3> f = ball_residual_hinted(
            s,
            st,
            c,
            side,
            reach,
            uv_hint,
            has_hint,
            n
        );
        worst = largest(f);

        if (worst <= 1e-14 * radius)
            break;

        const BallStep step(n[0], n[1], st.t);
        brep_edge_frame::require(std::abs(step.det) > 1e-12, NO_BALL);
        c = c - step.undo(f, 1.0);
    }

    brep_edge_frame::require(worst < 1e-9 * radius, NO_BALL);
    brep_blend::Cross x = cross_from_ball(
        c,
        n[0],
        n[1],
        radius,
        side
    );
    x.e = st.e;

    return x;
}

/// Section of a ball of one radius as a function of the edge's parameter.
struct BallAt {
    const brep_edge_frame::Spine& spine; // Edge with its faces.
    double radius; // Radius of the ball.
    bool convex; // Whether the edge is convex.

    /// Return the section at a parameter.
    brep_blend::Cross operator()(double t) const {
        return ball(
            spine,
            t,
            radius,
            convex
        );
    }
};

/// Section of a ball whose radius runs linearly along the edge.
struct VaryingBallAt {
    const brep_edge_frame::Spine& spine; // Edge with its faces.
    Edge edge; // Radii at the ends.
    std::pair<double, double> range; // Domain of the edge.
    bool convex; // Whether the edge is convex.

    /// Return the radius at a parameter.
    double radius(double t) const {

        if (edge.radius_end < 0.0)
            return edge.radius;

        return edge.radius +
            (edge.radius_end - edge.radius) * (t - range.first) / (range.second - range.first);
    }

    /// Return the section at a parameter.
    brep_blend::Cross operator()(double t) const {
        return ball(
            spine,
            t,
            radius(t),
            convex
        );
    }
};

/// Return the corner of a wedge beyond the middle control point of its section.
Point apex_of(const brep_blend::Cross& x, double beyond) {

    const Point middle = x.p + (x.q - x.p) * 0.5;

    return x.w + (x.w - middle) * beyond;
}

/// Return whether an edge between two faces is convex, from the station at its middle.
bool convex_at(const brep_edge_frame::Station& mid) {
    return mid.g[1].dot(mid.n[0]) < 0.0;
}

/// Return the station at the middle of an edge's domain.
brep_edge_frame::Station middle_station(const brep_edge_frame::Spine& s) {

    const std::pair<double, double> t_range = s.curve.domain();
    const double t0 = t_range.first;
    const double t1 = t_range.second;

    return brep_edge_frame::station(s, 0.5 * (t0 + t1));
}

/// Return the normal of a face out of the solid at the point of its surface closest to a point.
Vector outward_at(const BRep& solid, int face, const Point& x) {

    const Surface& surface = solid.m_surfaces[solid.m_faces[face].surface_index];
    const std::pair<double, double> uv = surface.closest_parameters(x);
    const double u = uv.first;
    const double v = uv.second;
    const double side = sign_of(solid.face_orientation(face) == BRepOrientation::Forward);

    return (surface.normal_at(u, v) * side).normalized();
}

/// Return whether a vertex is an end of an edge.
bool ends_at(const BRepEdge& e, int vertex) {
    return e.start_vertex == vertex || e.end_vertex == vertex;
}

/// Return whether an edge of a face ends at a vertex.
bool face_meets_vertex(const BRep& solid, int face, int vertex) {

    for (const BRepRef& w : solid.m_faces[face].wires)
        for (const BRepRef& e : solid.m_wires[w.index].edges)
            if (ends_at(solid.m_edges[e.index], vertex))
                return true;

    return false;
}

// ═══════════════════════════════════════════════════════════════════════════
// Half spaces
// ═══════════════════════════════════════════════════════════════════════════
/// A plane with the half space it bounds.
struct HalfSpace {
    Point on; // Point of the plane.
    Vector normal; // Normal of the plane.
};

/// Return a direction in the plane square to a unit normal.
Vector plane_axis(const Vector& n) {

    Vector ref(0, 1, 0);

    if (std::abs(n[0]) < 0.9)
        ref = Vector(1, 0, 0);

    return (ref - n * ref.dot(n)).normalized();
}

/// Return a block on the side of a plane its normal points to, wide enough for a size.
BRep half(const Point& on, const Vector& normal, double size) {

    const Vector z = normal.normalized();
    const Point centre = on + z * size;
    BRep b = BRep::create_box(2 * size, 2 * size, 2 * size);

    if (z[2] < -1.0 + 1e-15)
        b.transform(Xform::rotation_x(Tolerance::PI));
    else if (z[2] < 1.0 - 1e-15)
        b.transform(
            Xform::rotation(Vector(-z[1], z[0], 0.0), std::atan2(std::hypot(z[0], z[1]), z[2]))
        );

    b.transform(Xform::translation(centre[0], centre[1], centre[2]));

    return b;
}

/// Return a boolean of two solids, throwing where it fails.
BRep combined(const BRep& a, const BRep& b, bop::Operation operation) {

    bop::Report report;
    BRep result = bop::apply(
        a,
        b,
        operation,
        0.0,
        &report
    );
    brep_edge_frame::require(
        report.failure.empty(),
        "A rounded corner's block is not built: " + report.failure
    );

    return result;
}

/// Return whether a point lies in every half space within a distance.
bool in_all(const std::vector<HalfSpace>& planes, const Point& p, double reach) {

    for (const HalfSpace& h : planes)
        if (h.normal.dot(p - h.on) > reach)
            return false;

    return true;
}

/// Return whether a point lies within a distance of one in a list.
bool near_any(const std::vector<Point>& points, const Point& p, double reach) {

    for (const Point& other : points)
        if (other.distance(p) <= reach)
            return true;

    return false;
}

/// Return the corners of the body the half spaces hold in common.
std::vector<Point> body_corners(const std::vector<HalfSpace>& planes, double reach) {

    std::vector<Point> corners;

    for (size_t i = 0; i < planes.size(); ++i)
        for (size_t j = i + 1; j < planes.size(); ++j)
            for (size_t k = j + 1; k < planes.size(); ++k) {
                const Vector& a = planes[i].normal;
                const Vector& b = planes[j].normal;
                const Vector& c = planes[k].normal;
                const double det = a.dot(b.cross(c));

                if (std::abs(det) < 1e-10)
                    continue;

                const Point o = planes[i].on;
                const double db = b.dot(planes[j].on - o);
                const double dc = c.dot(planes[k].on - o);
                const Point p = o + (c.cross(a) * db + a.cross(b) * dc) * (1.0 / det);

                if (in_all(planes, p, reach) && !near_any(corners, p, reach))
                    corners.push_back(p);
            }

    return corners;
}

/// Return whether an angle comes before another.
bool angle_before(const std::pair<double, Point>& a, const std::pair<double, Point>& b) {
    return a.first < b.first;
}

/// Return the corners on a plane in turn about its normal, none where they are fewer than three.
std::vector<Point> plane_outline(
    const HalfSpace& h,
    const std::vector<Point>& corners,
    double reach
) {

    std::vector<Point> ring;

    for (const Point& p : corners)
        if (std::abs(h.normal.dot(p - h.on)) <= reach)
            ring.push_back(p);

    if (ring.size() < 3)
        return {};

    Point centre(0, 0, 0);

    for (const Point& p : ring)
        centre += Vector(p[0], p[1], p[2]) * (1.0 / ring.size());

    const Vector ux = plane_axis(h.normal);
    const Vector uy = h.normal.cross(ux);
    std::vector<std::pair<double, Point>> sorted;
    sorted.reserve(ring.size());

    for (const Point& p : ring)
        sorted.push_back({std::atan2((p - centre).dot(uy), (p - centre).dot(ux)), p});

    std::sort(sorted.begin(), sorted.end(), angle_before);
    std::vector<Point> outline;

    for (const std::pair<double, Point>& corner : sorted)
        if (outline.empty() || outline.back().distance(corner.second) > reach)
            outline.push_back(corner.second);

    if (outline.size() >= 3 && outline.front().distance(outline.back()) <= reach)
        outline.pop_back();

    if (outline.size() < 3)
        return {};

    return outline;
}

/// Sew the body that half spaces, given with their inward normals, hold in common.
bool halfspace_solid(
    const std::vector<HalfSpace>& keep,
    double size,
    double tolerance,
    BRep& out
) {

    std::vector<HalfSpace> planes;
    planes.reserve(keep.size());

    for (const HalfSpace& inward : keep) {
        const double length = inward.normal.magnitude();

        if (length <= 1e-15)
            return false;

        planes.push_back({inward.on, inward.normal * (-1.0 / length)});
    }

    const double eps = std::max(tolerance, 1e-9 * size);
    const std::vector<Point> corners = body_corners(planes, 10.0 * eps);

    if (corners.size() < 4)
        return false;

    std::vector<BRep> sheets;

    for (const HalfSpace& h : planes) {
        const std::vector<Point> outline = plane_outline(h, corners, 10.0 * eps);

        if (!outline.empty())
            sheets.push_back(brep_sweep::face(brep_sweep::polygon(outline), {}, tolerance));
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

// ═══════════════════════════════════════════════════════════════════════════
// Corners
// ═══════════════════════════════════════════════════════════════════════════
/// Return the determinant of a matrix of three rows.
double determinant(const std::array<std::array<double, 3>, 3>& m) {
    return m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) -
        m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) +
        m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
}

/// A vertex whose rounded edges are closed by the ball that touches every face there.
struct RoundedCorner {
    const BRep& solid; // Solid to round.
    const std::vector<Edge>& edges; // Rounded edges.
    const std::vector<brep_blend::Tool>& tools; // Wedge of each edge.
    double tolerance; // Working tolerance.
    double radius; // Radius of every round.
    bool convex; // Whether the edges are convex.
    Point vertex; // Position of the vertex.
    Point centre{0, 0, 0}; // Centre of the ball.
    std::vector<Vector> away{}; // Directions of the edges out of the vertex.
    std::map<int, HalfSpace> planes{}; // Plane of each face at the vertex.

    /// Collect the edges' directions and the faces' planes from the rounds and their ends.
    void gather(const std::vector<std::pair<int, int>>& uses) {
        for (const std::pair<int, int>& use : uses) {
            const Edge& edge = edges[use.first];
            const bool alike = tools[use.first].convex == convex && edge.radius_end < 0.0 &&
                std::abs(edge.radius - radius) < tolerance;
            brep_edge_frame::require(
                alike,
                "Rounds that meet at a vertex are closed where they are of one radius and all "
                    "convex or all concave"
            );
            const brep_edge_frame::Spine s = brep_edge_frame::spine(solid, edge.edge);
            const std::pair<double, double> t_range = s.curve.domain();
            const double t0 = t_range.first;
            const double t1 = t_range.second;
            double t;

            if (use.second)
                t = t1;
            else
                t = t0;

            const brep_edge_frame::Station st = brep_edge_frame::station(s, t);
            away.push_back(st.t * sign_of(use.second == 0));

            for (int k = 0; k < 2; ++k) {
                brep_edge_frame::require(
                    s.surface[k].kind() == Surface::Kind::Plane,
                    "Rounds that meet at a vertex are closed between planar faces"
                );
                planes[s.face[k]] = {st.e, st.n[k]};
            }
        }
    }

    /// Find the centre by least squares over the planes moved by the radius.
    void solve_centre() {

        std::array<std::array<double, 3>, 3> a{};
        std::array<double, 3> rhs{};

        for (const std::pair<const int, HalfSpace>& entry : planes) {
            const Vector& n = entry.second.normal;
            const double d = (entry.second.on - Point(0, 0, 0)).dot(n) + radius * sign_of(!convex);

            for (int r = 0; r < 3; ++r) {
                rhs[r] += d * n[r];

                for (int c = 0; c < 3; ++c)
                    a[r][c] += n[r] * n[c];
            }
        }

        const double det = determinant(a);
        brep_edge_frame::require(
            std::abs(det) > 1e-10,
            "The faces at a rounded vertex do not cross in a point"
        );

        for (int k = 0; k < 3; ++k) {
            std::array<std::array<double, 3>, 3> m = a;

            for (int r = 0; r < 3; ++r)
                m[r][k] = rhs[r];

            centre[k] = determinant(m) / det;
        }

        for (const std::pair<const int, HalfSpace>& entry : planes) {
            const double distance = std::abs((centre - entry.second.on).dot(entry.second.normal));
            brep_edge_frame::require(
                std::abs(distance - radius) < tolerance,
                "No ball of the radius touches every face at a rounded vertex"
            );
        }
    }

    /// Throw where the solid does not go on behind an inside corner.
    void check_behind(const brep_classify::Solid& classified) const {

        if (convex)
            return;

        Point deepest = vertex;

        for (const std::pair<const int, HalfSpace>& entry : planes)
            deepest = deepest - entry.second.normal * (0.125 * radius);

        const brep_classify::State state = brep_classify::point(classified, deepest, tolerance);
        brep_edge_frame::require(
            state == brep_classify::State::Inside,
            "A rounded inside corner has no solid behind it"
        );
    }

    /// Return the half space outside a face, moved a little into the solid.
    HalfSpace behind(const Vector& normal) const {
        return {vertex - normal * (0.125 * radius), normal};
    }

    /// Return the half spaces, with inward normals, that bound the corner past the rounds' ends.
    std::vector<HalfSpace> bounds(double size) const {

        std::vector<HalfSpace> keep = {
            {centre - Vector(size, 0, 0), Vector(1, 0, 0)},
            {centre + Vector(size, 0, 0), Vector(-1, 0, 0)},
            {centre - Vector(0, size, 0), Vector(0, 1, 0)},
            {centre + Vector(0, size, 0), Vector(0, -1, 0)},
            {centre - Vector(0, 0, size), Vector(0, 0, 1)},
            {centre + Vector(0, 0, size), Vector(0, 0, -1)}
        };

        for (const Vector& w : away)
            keep.push_back({centre, w * -1.0});

        if (!convex)
            for (const std::pair<const int, HalfSpace>& entry : planes)
                keep.push_back(behind(entry.second.normal));

        return keep;
    }

    /// Return the corner past the rounds' ends by booleans of blocks.
    BRep block_of_halves(double size) const {

        BRep block = half(centre, away[0] * -1.0, size);

        for (size_t i = 1; i < away.size(); ++i)
            block = combined(
                block,
                half(centre, away[i] * -1.0, size),
                bop::Operation::Intersection
            );

        if (!convex)
            for (const std::pair<const int, HalfSpace>& entry : planes) {
                const BRep behind = half(
                    vertex - entry.second.normal * (0.125 * radius),
                    entry.second.normal,
                    size
                );
                block = combined(block, behind, bop::Operation::Intersection);
            }

        return block;
    }

    /// Return the corner past the rounds' ends less the ball.
    BRep piece() const {

        const double size = 4.0 * (centre.distance(vertex) + radius);
        BRep block;

        if (!halfspace_solid(
            bounds(size),
            size,
            tolerance,
            block
        ))
            block = block_of_halves(size);

        BRep sphere = BRep::create_sphere(radius);
        sphere.transform(Xform::translation(centre[0], centre[1], centre[2]));

        return combined(block, sphere, bop::Operation::Difference);
    }
};

/// Return the edges that are not degenerated and end at a vertex.
int incident_edges(const BRep& b, int vertex) {

    int count = 0;

    for (const BRepEdge& e : b.m_edges)
        if (!e.degenerated && ends_at(e, vertex))
            ++count;

    return count;
}

/// Return what the ball leaves of each corner whose edges are all rounded, and whether it is cut.
std::vector<std::pair<BRep, bool>> corners(
    const BRep& b,
    const brep_classify::Solid& classified,
    const std::vector<Edge>& edges,
    const std::vector<brep_blend::Tool>& tools,
    double tolerance
) {

    std::map<int, std::vector<std::pair<int, int>>> at;

    for (size_t i = 0; i < edges.size(); ++i) {
        const BRepEdge& e = b.m_edges[edges[i].edge];

        if (e.start_vertex == e.end_vertex)
            continue;

        at[e.start_vertex].push_back({static_cast<int>(i), 0});
        at[e.end_vertex].push_back({static_cast<int>(i), 1});
    }

    std::vector<std::pair<BRep, bool>> blocks;

    for (const std::pair<const int, std::vector<std::pair<int, int>>>& entry : at) {
        const std::vector<std::pair<int, int>>& uses = entry.second;

        if (uses.size() < 3 || static_cast<int>(uses.size()) != incident_edges(b, entry.first))
            continue;

        const int first = uses[0].first;
        RoundedCorner corner{
            b,
            edges,
            tools,
            tolerance,
            edges[first].radius,
            tools[first].convex,
            b.m_vertices[entry.first].point
        };
        corner.gather(uses);
        corner.solve_centre();
        corner.check_behind(classified);
        blocks.push_back({corner.piece(), corner.convex});
    }

    return blocks;
}

// ═══════════════════════════════════════════════════════════════════════════
// Recognized forms
// ═══════════════════════════════════════════════════════════════════════════
/// Return the curve of an edge, as the elementary curve it lies on where it is one.
Curve recognized_curve(const BRep& b, int e) {

    const Curve raw = b.edge_curve(e);

    if (raw.kind() == Curve::Kind::Nurbs)
        return Curve::recognized(raw.nurbs(), 1e-10);

    return raw;
}

/// Return the surface of a face, as the elementary surface a NURBS lies on where it is one.
Surface recognized_surface(const BRep& b, int f) {

    const Surface& raw = b.m_surfaces[b.m_faces[f].surface_index];

    if (raw.kind() != Surface::Kind::Nurbs)
        return raw;

    const Surface form = Surface::recognized(raw.nurbs(), 1e-9);

    if (form.kind() == Surface::Kind::Nurbs)
        return raw;

    return form;
}

/// Return whether a surface has no form of its own and is taken through its NURBS.
bool freeform(const Surface& s) {
    return s.kind() == Surface::Kind::Nurbs || s.kind() == Surface::Kind::Extrusion ||
        s.kind() == Surface::Kind::Revolution;
}

/// Return the surface of a face, as the elementary surface it lies on where it is one.
Surface elementary_surface(const BRep& b, int f) {

    const Surface& raw = b.m_surfaces[b.m_faces[f].surface_index];

    if (!freeform(raw))
        return raw;

    const Surface form = Surface::recognized(raw.nurbs(), 1e-9);

    if (form.kind() == Surface::Kind::Nurbs)
        return raw;

    return form;
}

/// Widen a surface's domain both ways.
void widen(Surface& s) {

    s.set_domain(0, -WIDE, WIDE);
    s.set_domain(1, -WIDE, WIDE);
}

// ═══════════════════════════════════════════════════════════════════════════
// Face samples
// ═══════════════════════════════════════════════════════════════════════════
/// Outline of a face in the parameters of its surface.
struct FaceOutline {
    std::vector<std::pair<Point, Point>> segments{}; // Segments of the loops.
    std::array<double, 2> low{UNSET, UNSET}; // Least parameters.
    std::array<double, 2> high{-UNSET, -UNSET}; // Greatest parameters.

    /// Add a corner of a loop.
    void add(std::vector<Point>& loop, const Point& uv) {

        for (int i = 0; i < 2; ++i) {
            low[i] = std::min(low[i], uv[i]);
            high[i] = std::max(high[i], uv[i]);
        }

        loop.push_back(uv);
    }

    /// Return the crossings of the line where one parameter has a value, in order.
    std::vector<double> crossings(int axis, double cut) const {

        const int other = 1 - axis;
        std::vector<double> hits;

        for (const std::pair<Point, Point>& segment : segments) {
            const Point& a = segment.first;
            const Point& b = segment.second;

            if ((a[axis] <= cut && b[axis] > cut) || (b[axis] <= cut && a[axis] > cut))
                hits.push_back(
                    a[other] + (b[other] - a[other]) * (cut - a[axis]) / (b[axis] - a[axis])
                );
        }

        if (hits.size() % 2 == 0)
            std::sort(hits.begin(), hits.end());

        return hits;
    }
};

/// Return the pcurve of an edge on a surface, null where it has none.
const BRepCurveOnSurface* pcurve_on(const BRepEdge& e, int surface) {

    for (const BRepCurveOnSurface& pc : e.pcurves)
        if (pc.surface_index == surface)
            return &pc;

    return nullptr;
}

/// Add an edge of a loop to a face's outline, false where its pcurve cannot be read.
bool add_edge_outline(
    const BRep& b,
    const BRepRef& use,
    int surface,
    std::vector<Point>& loop,
    FaceOutline& outline
) {

    if (use.orientation == BRepOrientation::Internal ||
        use.orientation == BRepOrientation::External)
        return true;

    const BRepCurveOnSurface* pc = pcurve_on(b.m_edges[use.index], surface);

    if (!pc)
        return false;

    const bool reversed = use.orientation == BRepOrientation::Reversed;
    const bool second = reversed && pc->curve_2d_index_2 >= 0;
    int index;

    if (second)
        index = pc->curve_2d_index_2;
    else
        index = pc->curve_2d_index;

    if (index < 0)
        return false;

    const std::pair<double, double> s_range = b.pcurve_range(*pc, second);
    const double s0 = s_range.first;
    const double s1 = s_range.second;

    if (!(s1 > s0))
        return false;

    const Curve2d& curve = b.m_curves_2d[index];
    int count;

    if (curve.kind() == Curve::Kind::Line)
        count = 1;
    else
        count = 16;

    for (int k = 0; k < count; ++k) {
        double t;

        if (reversed)
            t = s1 - (s1 - s0) * k / count;
        else
            t = s0 + (s1 - s0) * k / count;

        outline.add(loop, curve.point_at(t));
    }

    return true;
}

/// Read the outline of a face in its surface's parameters, false where a pcurve cannot be read.
bool read_outline(const BRep& b, const BRepFace& face, FaceOutline& outline) {

    for (const BRepRef& wire : face.wires) {
        std::vector<Point> loop;

        for (const BRepRef& use : b.wire_edges(wire))
            if (!add_edge_outline(
                b,
                use,
                face.surface_index,
                loop,
                outline
            ))
                return false;

        if (loop.size() >= 2)
            for (size_t i = 0; i < loop.size(); ++i)
                outline.segments.push_back({loop[i], loop[(i + 1) % loop.size()]});
    }

    return !outline.segments.empty() && outline.high[0] > outline.low[0] &&
        outline.high[1] > outline.low[1];
}

/// Find the middle of the widest stretch a line has inside a face, false where it has none.
bool widest_middle(const std::vector<double>& hits, double& middle) {

    if (hits.size() < 2 || hits.size() % 2 != 0)
        return false;

    size_t best = 0;
    double width = -1.0;

    for (size_t k = 0; k + 1 < hits.size(); k += 2)
        if (hits[k + 1] - hits[k] > width) {
            width = hits[k + 1] - hits[k];
            best = k;
        }

    middle = 0.5 * (hits[best] + hits[best + 1]);

    return width > 1e-12;
}

/// Find a point inside a face and the normal out of the solid there, false where there is none.
bool sample_face_outward(
    const BRep& b,
    int face,
    Point& point,
    Vector& outward
) {

    if (face < 0 || face >= b.face_count())
        return false;

    const BRepFace& on = b.m_faces[face];
    const Surface& s = b.m_surfaces[on.surface_index];
    const double side = sign_of(b.face_orientation(face) == BRepOrientation::Forward);
    FaceOutline outline;

    if (!read_outline(b, on, outline))
        return false;

    for (int axis : {1, 0})
        for (double part : {0.5137, 0.3179, 0.7193, 0.2131, 0.8173}) {
            const double cut = outline.low[axis] + part * (outline.high[axis] - outline.low[axis]);
            double middle = 0.0;

            if (!widest_middle(outline.crossings(axis, cut), middle))
                continue;

            double u = cut;
            double v = middle;

            if (axis == 1) {
                u = middle;
                v = cut;
            }

            const Vector n = s.normal_at(u, v) * side;

            if (n.magnitude() > 0.5) {
                point = s.point_at(u, v);
                outward = n;

                return true;
            }
        }

    return false;
}

// ═══════════════════════════════════════════════════════════════════════════
// Square rims
// ═══════════════════════════════════════════════════════════════════════════
/// An edge of a rim walked with the cap on its left.
struct RimEdge {
    int edge = -1; // Edge of the solid.
    int wall = -1; // Face of the wall below it.
    Curve curve; // Its curve.
    Point start; // Where the walk enters it.
    Point end; // Where the walk leaves it.
    Vector tangent_start; // Unit tangent at the start.
    Vector tangent_end; // Unit tangent at the end.
    Vector wall_start; // Normal of the wall at the start.
    Vector wall_end; // Normal of the wall at the end.
    bool is_circle = false; // Whether it is an arc.
    Point centre; // Centre of the arc on the cap.
    double radius = 0.0; // Radius of the arc.
    double sweep = 0.0; // Angle the arc turns.
    double turn = 1.0; // 1 where the arc turns about the cap's normal.
    double spine = 0.0; // Radius of the arc the round leaves on the cap.
};

/// A wire of a cap whose edges are all rounded.
struct RimWire {
    int cap = -1; // Face of the cap.
    int wire = -1; // Index of the wire on it.
    double side = -1.0; // -1 at convex edges, 1 at concave ones.
    Vector normal; // Normal of the cap out of the solid.
    Vector axis; // Direction from the wall up to the cap, or down at a concave rim.
    std::vector<RimEdge> edges; // Its edges in turn.
    std::vector<int> vertices; // Vertex each edge starts at.
    std::vector<int> on_wall; // New vertex on the wall at each edge's start.
    std::vector<int> on_cap; // New vertex on the cap at each edge's start.
    std::vector<int> arcs; // Section of the round at each edge's start.
    std::vector<bool> mitered; // Whether two rounds meet in a miter there.
};

/// Four edges and corners of a blend face, from the cap to the wall and back.
struct RimPatch {
    std::array<int, 4> edges; // Section, wall edge, next section and cap edge.
    std::array<Point, 4> corners; // Parameters where each of them starts.
    bool first_straight; // Whether the section is straight in the parameters.
    bool last_straight; // Whether the next section is.
};

/// An edge of a wall in the order of its walk.
struct WallEdge {
    int edge; // New edge.
    BRepOrientation orientation; // Orientation in the walk.
};

/// The rounds of whole rims of flat caps whose walls are square to them, built face by face.
struct SquareRims {
    const BRep& solid; // Solid to round.
    double r; // Radius of the rounds.
    double tolerance; // Working tolerance.
    std::set<int> picked{}; // Rounded edges.
    std::vector<Surface> surfaces{}; // Recognized surface of each face.
    std::vector<Point> samples{}; // Point inside each face.
    std::vector<Vector> normals{}; // Normal out of the solid there.
    std::map<int, std::set<int>> caps{}; // Rounded wires of each cap.
    std::set<int> walls{}; // Faces of the walls.
    std::map<int, std::pair<int, int>> beside{}; // Cap and wall of each rounded edge.
    std::map<int, bool> convex{}; // Whether each rounded edge is convex.
    std::map<int, Vector> shifts{}; // How far each vertex of a rim moves along the wall.
    std::set<int> uprights{}; // Edges of the walls square to the cap.
    std::vector<RimWire> rims{}; // Rounded wires.
    BRep out{}; // Rounded solid.
    std::map<int, int> new_vertices{}; // New vertex of each old one.
    std::map<int, int> new_edges{}; // New edge of each old one not rounded.
    std::map<int, int> wall_edges{}; // New edge on the wall below each rounded edge.
    std::map<std::pair<int, int>, std::vector<brep_make::Use>>
        cap_loops{}; // New loop of each rounded wire.
    std::vector<BRepRef> faces{}; // New faces.

    /// Take the edges in, throwing where they are not of one radius.
    void pick(const std::vector<Edge>& edges) {
        for (const Edge& e : edges) {
            const bool valid = e.edge >= 0 && e.edge < solid.edge_count() &&
                !solid.m_edges[e.edge].degenerated;
            brep_edge_frame::require(valid, "Invalid picked edge");
            brep_edge_frame::require(
                e.radius_end < 0.0 && std::abs(e.radius - r) <= 1e-12,
                "Varying fillet radii"
            );
            brep_edge_frame::require(picked.insert(e.edge).second, "Duplicate picked edge");
        }
    }

    /// Recognize every surface and sample every face.
    void sample_faces() {

        const int count = solid.face_count();
        surfaces.resize(count);
        samples.resize(count);
        normals.resize(count);

        for (int f = 0; f < count; ++f) {
            surfaces[f] = recognized_surface(solid, f);
            brep_edge_frame::require(
                sample_face_outward(
                    solid,
                    f,
                    samples[f],
                    normals[f]
                ),
                "Face sample missing"
            );
        }
    }

    /// Return the uses of edges by a wire of a face.
    const std::vector<BRepRef>& wire_uses(int face, size_t wire) const {
        return solid.m_wires[solid.m_faces[face].wires[wire].index].edges;
    }

    /// Return the uses of edges by a wire of a face, walked with the face on the left.
    std::vector<BRepRef> walk(int face, size_t wire) const {

        std::vector<BRepRef> uses = wire_uses(face, wire);
        const BRepOrientation turn = brep_compose(
            solid.face_orientation(face),
            solid.m_faces[face].wires[wire].orientation
        );
        const bool reversed = turn == BRepOrientation::Reversed;

        if (reversed)
            std::reverse(uses.begin(), uses.end());

        for (BRepRef& use : uses) {
            const bool forward = (use.orientation == BRepOrientation::Forward) != reversed;
            use.orientation = BRepOrientation::Reversed;

            if (forward)
                use.orientation = BRepOrientation::Forward;
        }

        return uses;
    }

    /// Find the flat faces that have wires rounded whole and none rounded in part.
    void find_caps() {

        for (int f = 0; f < solid.face_count(); ++f) {
            if (surfaces[f].kind() != Surface::Kind::Plane)
                continue;

            bool partial = false;
            std::set<int> whole;

            for (size_t w = 0; w < solid.m_faces[f].wires.size(); ++w) {
                const std::vector<BRepRef>& uses = wire_uses(f, w);
                size_t count = 0;

                for (const BRepRef& use : uses)
                    count += picked.count(use.index);

                if (count == uses.size() && count > 0)
                    whole.insert(static_cast<int>(w));
                else if (count > 0)
                    partial = true;
            }

            if (!whole.empty() && !partial)
                caps[f] = whole;
        }

        brep_edge_frame::require(!caps.empty(), "No complete cap rim wire");
    }

    /// Throw where a wall is not square to its cap.
    void check_square(int wall, int cap) const {

        const Surface::Kind kind = surfaces[wall].kind();

        if (kind == Surface::Kind::Plane)
            brep_edge_frame::require(
                std::abs(normals[wall].dot(normals[cap])) <= 1e-6,
                "Planar wall not square to cap"
            );
        else if (kind == Surface::Kind::Cylinder)
            brep_edge_frame::require(
                surfaces[wall].z().cross(normals[cap]).magnitude() <= 1e-6,
                "Cylindrical wall not square to cap"
            );
        else
            throw std::runtime_error("Unsupported wall surface kind");
    }

    /// Find the cap and the wall beside each rounded edge.
    void find_walls() {
        for (int e : picked) {
            const std::vector<BRepRef> ef = solid.edge_faces(e);
            brep_edge_frame::require(
                ef.size() == 2 && ef[0].index != ef[1].index,
                "Non-manifold picked edge"
            );
            const bool first = caps.count(ef[0].index) > 0;
            brep_edge_frame::require(
                first != (caps.count(ef[1].index) > 0),
                "Picked edge must lie between one cap face and one wall face"
            );
            int cap = ef[1].index;
            int wall = ef[0].index;

            if (first)
                std::swap(cap, wall);

            beside[e] = {cap, wall};
            walls.insert(wall);
            const brep_edge_frame::Station st = middle_station(brep_edge_frame::spine(solid, e));
            const double bend = st.g[1].dot(st.n[0]);
            brep_edge_frame::require(std::abs(bend) > 1e-6, "Tangent edge");
            convex[e] = bend < 0.0;
            check_square(wall, cap);
        }
    }

    /// Return the cap over a wall.
    int cap_over(const std::vector<BRepRef>& uses) const {

        for (const BRepRef& use : uses)
            if (picked.count(use.index))
                return beside.at(use.index).first;

        throw std::runtime_error("A wall has no rounded edge");
    }

    /// Return whether an edge is a line along a direction.
    bool runs_along(int edge, const Vector& direction) const {

        const Curve curve = recognized_curve(solid, edge);

        if (curve.kind() != Curve::Kind::Line)
            return false;

        const std::pair<double, double> t_range = curve.domain();
        const double t0 = t_range.first;
        const double t1 = t_range.second;
        const Vector along = (curve.point_at(t1) - curve.point_at(t0)).normalized();

        return along.cross(direction).magnitude() <= 1e-6;
    }

    /// Find the edges of the walls that the rounds shorten.
    void find_uprights() {
        for (int wall : walls) {
            brep_edge_frame::require(
                solid.m_faces[wall].wires.size() == 1,
                "Wall face has inner loops"
            );
            const std::vector<BRepRef>& uses = wire_uses(wall, 0);
            brep_edge_frame::require(uses.size() == 4, "Wall face does not have 4 coedges");
            const Vector& up = normals[cap_over(uses)];
            int count = 0;

            for (const BRepRef& use : uses) {
                if (picked.count(use.index))
                    ++count;
                else if (runs_along(use.index, up))
                    uprights.insert(use.index);
            }

            brep_edge_frame::require(
                count == 1 || count == 2,
                "Unexpected picked edge count on wall"
            );
        }
    }

    /// Read a straight edge of a rim.
    void read_line(RimEdge& it, const Vector& normal) const {

        const double length = it.start.distance(it.end);
        brep_edge_frame::require(length > 10.0 * tolerance, "Short line in rim");
        it.tangent_start = (it.end - it.start) * (1.0 / length);
        it.tangent_end = it.tangent_start;
        it.wall_start = it.tangent_start.cross(normal).normalized();
        it.wall_end = it.wall_start;
        brep_edge_frame::require(
            surfaces[it.wall].kind() == Surface::Kind::Plane,
            "Line rim edge on non-planar wall"
        );
    }

    /// Return the angle an arc turns from one radial direction to another.
    double turned_angle(
        const RimEdge& it,
        const Vector& normal,
        const Vector& from,
        const Vector& to
    ) const {

        const Vector y = (normal * it.turn).cross(from);
        double angle = std::atan2(to.dot(y), to.dot(from));

        if (angle <= 1e-9)
            angle += Tolerance::TWO_PI;

        brep_edge_frame::require(
            angle < Tolerance::TWO_PI - 1e-5,
            "Full circle in multi-edge wire"
        );

        return angle;
    }

    /// Read an arc of a rim, or a whole circle where it closes the rim alone.
    void read_circle(
        RimEdge& it,
        const Vector& normal,
        int cap,
        bool forward,
        bool alone
    ) const {

        it.is_circle = true;
        it.centre = it.curve.origin() + normal * (samples[cap] - it.curve.origin()).dot(normal);
        it.radius = it.curve.radius();
        brep_edge_frame::require(
            it.curve.z().cross(normal).magnitude() <= 1e-6,
            "Circle rim not in cap plane"
        );
        const Curve raw = solid.edge_curve(it.edge);
        std::pair<double, double> range = raw.domain();

        if (!forward)
            std::swap(range.first, range.second);

        it.tangent_start = raw.evaluate(range.first, 1)[1].normalized() * sign_of(forward);
        it.tangent_end = raw.evaluate(range.second, 1)[1].normalized() * sign_of(forward);
        const Vector from = (it.start - it.centre) * (1.0 / it.radius);
        const Vector to = (it.end - it.centre) * (1.0 / it.radius);
        it.turn = sign_of(normal.cross(from).dot(it.tangent_start) >= 0.0);
        it.sweep = Tolerance::TWO_PI;

        if (!alone)
            it.sweep = turned_angle(
                it,
                normal,
                from,
                to
            );

        it.wall_start = from * it.turn;
        it.wall_end = to * it.turn;
        it.spine = it.radius - it.turn * r;
        brep_edge_frame::require(
            it.spine >= -10.0 * tolerance,
            "Fillet radius exceeds convex arc radius"
        );
        brep_edge_frame::require(
            surfaces[it.wall].kind() == Surface::Kind::Cylinder,
            "Circle rim edge on non-cylindrical wall"
        );
    }

    /// Move a vertex of a rim along the wall, throwing where it was moved another way before.
    void shift_vertex(int vertex, const Vector& shift) {

        if (shifts.count(vertex))
            brep_edge_frame::require(
                (shifts[vertex] - shift).magnitude() <= 10.0 * tolerance,
                "Conflicting vertex wall shifts"
            );

        shifts[vertex] = shift;
    }

    /// Read one edge of a rim.
    void read_edge(RimWire& rim, const BRepRef& use, bool alone) {

        const BRepEdge& edge = solid.m_edges[use.index];
        brep_edge_frame::require(
            sign_of(!convex[use.index]) == rim.side,
            "Mixed convex/concave edges in cap wire"
        );
        const bool forward = use.orientation == BRepOrientation::Forward;
        int start = edge.end_vertex;
        int end = edge.start_vertex;

        if (forward)
            std::swap(start, end);

        rim.vertices.push_back(start);
        brep_edge_frame::require(
            alone == (start == end),
            "A rim's edge does not close as its wire does"
        );
        RimEdge it;
        it.edge = use.index;
        it.wall = beside[use.index].second;
        it.curve = recognized_curve(solid, use.index);
        it.start = solid.m_vertices[start].point;
        it.end = solid.m_vertices[end].point;

        if (it.curve.kind() == Curve::Kind::Line) {
            brep_edge_frame::require(!alone, "Single line cannot close wire");
            read_line(it, rim.normal);
        } else if (it.curve.kind() == Curve::Kind::Circle) {
            read_circle(
                it,
                rim.normal,
                rim.cap,
                forward,
                alone
            );
        } else
            throw std::runtime_error("Rim edge is neither line nor circle");

        const Vector shift = rim.axis * (-r);
        shift_vertex(start, shift);
        shift_vertex(end, shift);
        rim.edges.push_back(it);
    }

    /// Return whether a rim runs on smoothly from one edge into the next.
    static bool smooth(const RimEdge& a, const RimEdge& b) {
        return !(a.tangent_end.dot(b.tangent_start) < 1.0 - 1e-5) &&
            !(a.wall_end.dot(b.wall_start) < 1.0 - 1e-5);
    }

    /// Read every rounded wire of the caps.
    void read_rims() {
        for (const std::pair<const int, std::set<int>>& entry : caps)
            for (int w : entry.second) {
                const std::vector<BRepRef> uses = walk(entry.first, w);
                RimWire rim;
                rim.cap = entry.first;
                rim.wire = w;
                rim.side = sign_of(!convex[wire_uses(entry.first, w)[0].index]);
                rim.normal = normals[entry.first].normalized();
                rim.axis = rim.normal * (-rim.side);

                for (const BRepRef& use : uses)
                    read_edge(rim, use, uses.size() == 1);

                check_corners(rim);
                rims.push_back(std::move(rim));
            }
    }

    /// Throw where two edges of a rim meet in a corner that no miter closes.
    static void check_corners(const RimWire& rim) {

        const size_t m = rim.edges.size();

        for (size_t k = 0; k < m && m >= 2; ++k) {
            const RimEdge& before = rim.edges[(k + m - 1) % m];
            const RimEdge& after = rim.edges[k];
            const Vector& a = before.wall_end;
            const Vector& b = after.wall_start;

            if (before.tangent_end.dot(after.tangent_start) >= 1.0 - 1e-5 && a.dot(b) >= 1.0 - 1e-5)
                continue;

            brep_edge_frame::require(
                rim.normal.dot(a.cross(b)) > 1e-6 && a.dot(b) > -0.5,
                "Rim wire has non-miter sharp corner"
            );
        }
    }

    /// Return where a vertex goes.
    Point moved(int vertex) const {

        const auto it = shifts.find(vertex);

        if (it == shifts.end())
            return solid.m_vertices[vertex].point + Vector(0, 0, 0);

        return solid.m_vertices[vertex].point + it->second;
    }

    /// Throw where a wall is too low for the rounds or another edge ends on a rim.
    void check_room() const {

        for (int e : uprights) {
            const BRepEdge& edge = solid.m_edges[e];
            const Vector before = solid.m_vertices[edge.end_vertex].point -
                solid.m_vertices[edge.start_vertex].point;
            const Point a = moved(edge.start_vertex);
            const Point b = moved(edge.end_vertex);
            brep_edge_frame::require(
                a.distance(b) > 10.0 * tolerance && (b - a).dot(before) > 0.0,
                "Wall too shallow for fillet radius"
            );
        }

        for (int e = 0; e < solid.edge_count(); ++e) {
            const BRepEdge& edge = solid.m_edges[e];

            if (edge.degenerated || picked.count(e) || uprights.count(e))
                continue;

            const bool apart = !shifts.count(edge.start_vertex) && !shifts.count(edge.end_vertex);
            brep_edge_frame::require(apart, "Unpicked non-upright edge meets filleted rim vertex");
        }
    }

    /// Add an edge along a curve and return its index.
    int add_edge(
        const Curve& c,
        double t0,
        double t1,
        int start,
        int end
    ) {

        BRepEdge edge;
        edge.curve_3d_index = out.add_curve_3d(c);
        edge.start_vertex = start;
        edge.end_vertex = end;
        edge.range = {t0, t1};
        edge.tolerance = tolerance;
        out.m_edges.push_back(edge);

        return static_cast<int>(out.m_edges.size()) - 1;
    }

    /// Add a degenerated edge at a vertex and return its index.
    int add_pole(int vertex, const std::array<double, 2>& range, double tol) {

        BRepEdge edge;
        edge.degenerated = true;
        edge.start_vertex = vertex;
        edge.end_vertex = vertex;
        edge.range = range;
        edge.tolerance = tol;
        out.m_edges.push_back(edge);

        return static_cast<int>(out.m_edges.size()) - 1;
    }

    /// Return the new vertex of an old one.
    int vertex_of(int old) {

        const auto it = new_vertices.find(old);

        if (it != new_vertices.end())
            return it->second;

        const int added = out.add_vertex(moved(old));
        new_vertices[old] = added;

        return added;
    }

    /// Return the new edge of an old one that is not rounded.
    int edge_of(int old) {

        const auto it = new_edges.find(old);

        if (it != new_edges.end())
            return it->second;

        const BRepEdge& edge = solid.m_edges[old];
        const int start = vertex_of(edge.start_vertex);
        int added = -1;

        if (edge.degenerated)
            added = add_pole(start, edge.range, std::max(tolerance, edge.tolerance));
        else {
            const int end = vertex_of(edge.end_vertex);

            if (uprights.count(old)) {
                const Point a = out.m_vertices[start].point;
                const Point b = out.m_vertices[end].point;
                added = add_edge(
                    Curve::line(a, b),
                    0.0,
                    a.distance(b),
                    start,
                    end
                );
            } else
                added = add_edge(
                    solid.edge_curve(old),
                    edge.range[0],
                    edge.range[1],
                    start,
                    end
                );
        }

        new_edges[old] = added;

        return added;
    }

    /// Copy an edge's pcurves on an old surface to the new one, where it has none yet.
    void copy_pcurves(
        int old_edge,
        int old_surface,
        int new_edge,
        int new_surface
    ) {

        if (pcurve_on(out.m_edges[new_edge], new_surface))
            return;

        for (const BRepCurveOnSurface& pc : solid.m_edges[old_edge].pcurves) {
            if (pc.surface_index != old_surface)
                continue;

            BRepCurveOnSurface copy = pc;
            copy.surface_index = new_surface;

            if (pc.curve_2d_index >= 0)
                copy.curve_2d_index = out.add_curve_2d(solid.m_curves_2d[pc.curve_2d_index]);

            if (pc.curve_2d_index_2 >= 0)
                copy.curve_2d_index_2 = out.add_curve_2d(solid.m_curves_2d[pc.curve_2d_index_2]);

            out.m_edges[new_edge].pcurves.push_back(copy);
        }
    }

    /// Copy the faces that no round touches.
    void copy_faces() {
        for (int f = 0; f < solid.face_count(); ++f) {
            if (caps.count(f) || walls.count(f))
                continue;

            const int old_surface = solid.m_faces[f].surface_index;
            const int new_surface = out.add_surface(solid.m_surfaces[old_surface]);
            std::vector<BRepRef> wires;

            for (const BRepRef& wire : solid.m_faces[f].wires) {
                std::vector<BRepRef> uses;

                for (const BRepRef& use : solid.m_wires[wire.index].edges) {
                    const int edge = edge_of(use.index);
                    uses.push_back({edge, use.orientation});
                    copy_pcurves(
                        use.index,
                        old_surface,
                        edge,
                        new_surface
                    );
                }

                wires.push_back({out.add_wire(uses), wire.orientation});
            }

            const int face = out.add_face(new_surface, wires);
            out.m_faces[face].tolerance = std::max(tolerance, solid.m_faces[f].tolerance);
            faces.push_back({face, solid.face_orientation(f)});
        }
    }

    /// Return how far a point is off an edge's round at a height, and the direction it grows in.
    std::pair<double, Vector> miter_gap(
        const RimWire& rim,
        const RimEdge& it,
        const Point& p,
        double inset
    ) const {

        if (!it.is_circle)
            return {(p - it.start).dot(it.wall_start) + inset, it.wall_start};

        const Vector q = (p - it.centre) - rim.normal * (p - it.centre).dot(rim.normal);
        const double rho = q.magnitude();
        brep_edge_frame::require(rho > 10.0 * tolerance, "Miter circle collapsed");

        return {it.turn * (rho - it.radius) + inset, q * (it.turn / rho)};
    }

    /// Return the point where the rounds on both sides of a corner meet, at an angle down them.
    Point miter_point(const RimWire& rim, size_t k, double theta) const {

        const size_t m = rim.edges.size();
        const RimEdge& before = rim.edges[(k + m - 1) % m];
        const RimEdge& after = rim.edges[k];
        const double inset = r * (1.0 - std::sin(theta));
        const double drop = r * (1.0 - std::cos(theta));
        Point p = after.start;

        for (int i = 0; i < 15; ++i) {
            const std::pair<double, Vector> f0 = miter_gap(
                rim,
                before,
                p,
                inset
            );
            const std::pair<double, Vector> f1 = miter_gap(
                rim,
                after,
                p,
                inset
            );

            if (std::max(std::abs(f0.first), std::abs(f1.first)) <= 1e-14 * r)
                break;

            const double det = rim.normal.dot(f0.second.cross(f1.second));
            brep_edge_frame::require(std::abs(det) > 1e-8, "Singular miter corner");
            p = p -
                (f1.second.cross(rim.normal) * f0.first + rim.normal.cross(f0.second) * f1.first) *
                (1.0 / det);
        }

        return p - rim.axis * drop;
    }

    /// Add the curve two rounds meet in at a corner.
    void add_miter(RimWire& rim, size_t k) {

        constexpr int count = 32;
        rim.mitered[k] = true;
        std::vector<Point> points(count + 1);
        points[0] = miter_point(rim, k, 0.0);
        rim.on_cap[k] = out.add_vertex(points[0]);

        for (int j = 1; j < count; ++j)
            points[j] = miter_point(rim, k, (Tolerance::HALF_PI * j) / 32.0);

        points[count] = out.m_vertices[rim.on_wall[k]].point;
        const NurbsCurve curve = NurbsCurve::create_interpolated(
            points,
            CurveNurbsKnotStyle::Chord,
            CurveInterpStyle::Occt
        );
        const std::pair<double, double> t_range = curve.domain();
        const double t0 = t_range.first;
        const double t1 = t_range.second;
        rim.arcs[k] = add_edge(
            Curve(curve),
            t0,
            t1,
            rim.on_cap[k],
            rim.on_wall[k]
        );
    }

    /// Return whether an arc of a rim is as small as the round, which is a sphere there.
    bool is_sphere(const RimEdge& it) const {
        return it.is_circle && std::abs(it.spine) <= 10.0 * tolerance;
    }

    /// Add the section of the rounds between two edges that run on into one another.
    void add_section(RimWire& rim, size_t k) {

        const size_t m = rim.edges.size();
        const size_t prev = (k + m - 1) % m;
        const RimEdge& before = rim.edges[prev];
        const RimEdge& after = rim.edges[k];

        if (is_sphere(after))
            rim.on_cap[k] = out.add_vertex(after.centre);
        else if (is_sphere(before) && k > 0)
            rim.on_cap[k] = rim.on_cap[prev];
        else if (is_sphere(before))
            rim.on_cap[k] = out.add_vertex(before.centre);
        else
            rim.on_cap[k] = out.add_vertex(after.start - after.wall_start * r);

        const Point centre = after.start - rim.axis * r - after.wall_start * r;
        const Curve arc = Curve::circle(
            centre,
            rim.axis,
            after.wall_start,
            r,
            0.0,
            Tolerance::HALF_PI
        );
        rim.arcs[k] = add_edge(
            arc,
            0.0,
            Tolerance::HALF_PI,
            rim.on_cap[k],
            rim.on_wall[k]
        );
    }

    /// Add the sections at the start of every edge of a rim.
    void add_sections(RimWire& rim) {

        const size_t m = rim.edges.size();
        rim.on_wall.resize(m);
        rim.on_cap.resize(m);
        rim.arcs.resize(m);
        rim.mitered.assign(m, false);

        for (size_t k = 0; k < m; ++k) {
            rim.on_wall[k] = vertex_of(rim.vertices[k]);

            if (m >= 2 && !smooth(rim.edges[(k + m - 1) % m], rim.edges[k]))
                add_miter(rim, k);
            else
                add_section(rim, k);
        }

        if (m >= 2 && !rim.mitered[0] && is_sphere(rim.edges[m - 1]) &&
            rim.on_cap[0] != rim.on_cap[m - 1]) {
            rim.on_cap[m - 1] = rim.on_cap[0];
            out.m_edges[rim.arcs[m - 1]].start_vertex = rim.on_cap[0];
        }
    }

    /// Return the position of a new vertex.
    Point position(int vertex) const {
        return out.m_vertices[vertex].point;
    }

    /// Add the edge a round leaves on the wall below an edge of a rim.
    int add_wall_edge(const RimWire& rim, size_t k) {

        const RimEdge& it = rim.edges[k];
        const int start = rim.on_wall[k];
        const int end = rim.on_wall[(k + 1) % rim.edges.size()];
        const Point a = position(start);
        const Point b = position(end);

        if (!it.is_circle)
            return add_edge(
                Curve::line(a, b),
                0.0,
                a.distance(b),
                start,
                end
            );

        const Point centre = it.centre - rim.axis * r;
        const Vector x = (a - centre) * (1.0 / it.radius);
        const Vector y = (rim.normal * it.turn).cross(x);

        return add_edge(
            Curve::circle(
                centre,
                x,
                y,
                it.radius,
                0.0,
                it.sweep
            ),
            0.0,
            it.sweep,
            start,
            end
        );
    }

    /// Return the edges of the round of a rim's edge, given those on the wall and on the cap.
    static RimPatch patch_of(const RimWire& rim, size_t k, const std::array<int, 2>& along) {

        const size_t next = (k + 1) % rim.edges.size();
        RimPatch patch;
        patch.edges = {rim.arcs[k], along[0], rim.arcs[next], along[1]};
        patch.first_straight = !rim.mitered[k];
        patch.last_straight = !rim.mitered[next];

        return patch;
    }

    /// Add the face of a round from its four edges.
    void add_patch(int surface, const RimPatch& patch) {

        const std::array<Point, 4>& c = patch.corners;
        const BRepOrientation along = BRepOrientation::Forward;
        const BRepOrientation against = BRepOrientation::Reversed;
        std::vector<brep_make::Use> loop;
        loop.push_back({patch.edges[0], along, c[0], c[1], patch.first_straight});
        loop.push_back({patch.edges[1], along, c[1], c[2], true});
        loop.push_back({patch.edges[2], against, c[2], c[3], patch.last_straight});
        loop.push_back({patch.edges[3], against, c[3], c[0], true});
        faces.push_back(
            brep_make::face(
                out,
                surface,
                {loop},
                tolerance
            )
        );
    }

    /// Add the cylinder that rounds a straight edge of a rim and return its edge on the cap.
    int add_cylinder(const RimWire& rim, size_t k, int wall_edge) {

        const size_t next = (k + 1) % rim.edges.size();
        const RimEdge& it = rim.edges[k];
        const Point a = position(rim.on_cap[k]);
        const Point b = position(rim.on_cap[next]);
        const double length = a.distance(b);
        brep_edge_frame::require(
            length > 10.0 * tolerance && (b - a).dot(it.tangent_start) > 0.0,
            "Cap line collapsed or reversed"
        );
        const int cap_edge = add_edge(
            Curve::line(a, b),
            0.0,
            length,
            rim.on_cap[k],
            rim.on_cap[next]
        );
        Point from;

        if (rim.side < 0.0)
            from = it.start;
        else
            from = it.end;

        const Point origin = from - rim.axis * r - it.wall_start * r;
        const Vector z = it.tangent_start * (-rim.side);
        const double w0 = (position(rim.on_wall[k]) - origin).dot(z);
        const double w1 = (position(rim.on_wall[next]) - origin).dot(z);
        const double c0 = (a - origin).dot(z);
        const double c1 = (b - origin).dot(z);
        const double low = std::min({w0, w1, c0, c1});
        const double high = std::max({w0, w1, c0, c1});
        const int surface = out.add_surface(
            Surface::cylinder(
                origin,
                z,
                rim.axis,
                r,
                {0.0, Tolerance::HALF_PI, low, high}
            )
        );
        RimPatch patch = patch_of(rim, k, {wall_edge, cap_edge});
        patch.corners = {
            Point(0.0, c0, 0.0),
            Point(Tolerance::HALF_PI, w0, 0.0),
            Point(Tolerance::HALF_PI, w1, 0.0),
            Point(0.0, c1, 0.0)
        };
        add_patch(surface, patch);

        return cap_edge;
    }

    /// Return the angle about the torus of a rim's arc where a section of its round stands.
    static double torus_angle(
        const RimEdge& it,
        const Vector& x,
        const Vector& y,
        const Point& p
    ) {
        return std::atan2((p - it.centre).dot(y), (p - it.centre).dot(x));
    }

    /// Return the angles about the torus of a rim's arc where its edge on the cap starts and ends.
    std::pair<double, double> arc_angles(
        const RimWire& rim,
        size_t k,
        const Vector& x,
        const Vector& y
    ) const {

        const size_t next = (k + 1) % rim.edges.size();
        const RimEdge& it = rim.edges[k];
        double u0 = 0.0;
        double u1 = it.sweep;

        if (rim.mitered[k]) {
            u0 = torus_angle(
                it,
                x,
                y,
                position(rim.on_cap[k])
            );

            if (u0 < -Tolerance::HALF_PI)
                u0 += Tolerance::TWO_PI;
        }

        if (rim.mitered[next]) {
            u1 = torus_angle(
                it,
                x,
                y,
                position(rim.on_cap[next])
            );

            if (u1 < u0)
                u1 += Tolerance::TWO_PI;
        }

        return {u0, u1};
    }

    /// Return the domain of a torus that spans the angles about its axis and about its tube.
    static std::array<double, 4> torus_domain(
        const std::array<double, 4>& around,
        const std::pair<double, double>& tube
    ) {

        const double low = *std::min_element(around.begin(), around.end());
        const double high = *std::max_element(around.begin(), around.end());

        return {low, high, std::min(tube.first, tube.second), std::max(tube.first, tube.second)};
    }

    /// Return the angles about a torus's tube on the cap and on the wall.
    static std::pair<double, double> tube_angles(const RimWire& rim, const RimEdge& it) {

        if (it.turn > 0.0)
            return {Tolerance::HALF_PI * sign_of(-rim.side > 0.0), 0.0};

        if (-rim.side < 0.0)
            return {Tolerance::HALF_PI, Tolerance::PI};

        return {1.5 * Tolerance::PI, Tolerance::PI};
    }

    /// Add the torus that rounds an arc of a rim and return its edge on the cap.
    int add_torus(const RimWire& rim, size_t k, int wall_edge) {

        const size_t next = (k + 1) % rim.edges.size();
        const RimEdge& it = rim.edges[k];
        const Vector x = (it.start - it.centre) * (1.0 / it.radius);
        const Vector z = rim.normal * it.turn;
        const Vector y = z.cross(x);
        const std::pair<double, double> angles = arc_angles(
            rim,
            k,
            x,
            y
        );
        const double u0 = angles.first;
        const double u1 = angles.second;
        const double turned = u1 - u0;
        brep_edge_frame::require(
            turned > 1e-7 && turned < Tolerance::TWO_PI,
            "Cap arc collapsed or reversed"
        );
        const Vector start = x * std::cos(u0) + y * std::sin(u0);
        const Curve arc = Curve::circle(
            it.centre,
            start,
            z.cross(start),
            it.spine,
            0.0,
            turned
        );
        const int cap_edge = add_edge(
            arc,
            0.0,
            turned,
            rim.on_cap[k],
            rim.on_cap[next]
        );
        const std::pair<double, double> tube = tube_angles(rim, it);
        const double cap = tube.first;
        const double wall = tube.second;
        const std::array<double, 4> domain = torus_domain({0.0, it.sweep, u0, u1}, tube);
        const int surface = out.add_surface(
            Surface::torus(
                it.centre - rim.axis * r,
                z,
                x,
                it.spine,
                r,
                domain
            )
        );
        RimPatch patch = patch_of(rim, k, {wall_edge, cap_edge});
        patch.corners = {
            Point(u0, cap, 0.0),
            Point(0.0, wall, 0.0),
            Point(it.sweep, wall, 0.0),
            Point(u1, cap, 0.0)
        };
        add_patch(surface, patch);

        return cap_edge;
    }

    /// Add the sphere that rounds an arc as small as the round.
    void add_sphere(const RimWire& rim, size_t k, int wall_edge) {

        const size_t next = (k + 1) % rim.edges.size();
        const RimEdge& it = rim.edges[k];
        const bool closed = rim.on_cap[k] == rim.on_cap[next] && it.turn > 0.0 &&
            rim.edges.size() >= 2;
        brep_edge_frame::require(closed, "Invalid sphere corner");
        const int pole = add_pole(rim.on_cap[k], {0.0, it.sweep}, tolerance);
        const Vector x = (it.start - it.centre) * (1.0 / it.radius);
        const double cap = Tolerance::HALF_PI * sign_of(-rim.side > 0.0);
        const std::array<double, 4> domain{0.0, it.sweep, std::min(0.0, cap), std::max(0.0, cap)};
        const int surface = out.add_surface(
            Surface::sphere(
                it.centre - rim.axis * r,
                rim.normal,
                x,
                r,
                domain
            )
        );
        RimPatch patch;
        patch.edges = {rim.arcs[k], wall_edge, rim.arcs[next], pole};
        patch.corners = {
            Point(0.0, cap, 0.0),
            Point(0.0, 0.0, 0.0),
            Point(it.sweep, 0.0, 0.0),
            Point(it.sweep, cap, 0.0)
        };
        patch.first_straight = true;
        patch.last_straight = true;
        add_patch(surface, patch);
    }

    /// Add the rounds of a rim and the loop they leave on its cap.
    void add_rounds(RimWire& rim) {

        add_sections(rim);
        std::vector<brep_make::Use> loop;

        for (size_t k = 0; k < rim.edges.size(); ++k) {
            const RimEdge& it = rim.edges[k];
            const int wall_edge = add_wall_edge(rim, k);
            wall_edges[it.edge] = wall_edge;
            int cap_edge = -1;

            if (!it.is_circle)
                cap_edge = add_cylinder(rim, k, wall_edge);
            else if (it.spine > 10.0 * tolerance)
                cap_edge = add_torus(rim, k, wall_edge);
            else
                add_sphere(rim, k, wall_edge);

            if (cap_edge >= 0)
                loop.push_back({cap_edge, BRepOrientation::Forward, {}, {}, false});
        }

        brep_edge_frame::require(!loop.empty(), "Cap wire collapsed completely");
        cap_loops[{rim.cap, rim.wire}] = std::move(loop);
    }

    /// Add the caps with the loops the rounds leave on them.
    void add_caps() {
        for (const std::pair<const int, std::set<int>>& entry : caps) {
            const int cap = entry.first;
            const Vector normal = normals[cap].normalized();
            const int surface = out.add_surface(
                Surface::plane(samples[cap], normal, plane_axis(normal))
            );
            std::vector<std::vector<brep_make::Use>> loops;

            for (size_t w = 0; w < solid.m_faces[cap].wires.size(); ++w) {
                const auto it = cap_loops.find({cap, static_cast<int>(w)});

                if (it != cap_loops.end()) {
                    loops.push_back(it->second);
                    continue;
                }

                std::vector<brep_make::Use> loop;

                for (const BRepRef& use : walk(cap, w))
                    loop.push_back({edge_of(use.index), use.orientation, {}, {}, false});

                loops.push_back(std::move(loop));
            }

            faces.push_back(
                brep_make::face(
                    out,
                    surface,
                    std::move(loops),
                    tolerance
                )
            );
        }
    }

    /// Return the edges of a wall, the rounded ones replaced by those the rounds leave on it.
    std::vector<WallEdge> wall_walk(int wall) {

        std::vector<WallEdge> edges;

        for (const BRepRef& use : walk(wall, 0)) {
            if (picked.count(use.index))
                edges.push_back({wall_edges[use.index], BRepOrientation::Reversed});
            else
                edges.push_back({edge_of(use.index), use.orientation});
        }

        return edges;
    }

    /// Add a flat wall.
    void add_flat_wall(int wall, const std::vector<WallEdge>& edges) {

        const Vector normal = normals[wall].normalized();
        const int surface = out.add_surface(
            Surface::plane(samples[wall], normal, plane_axis(normal))
        );
        std::vector<brep_make::Use> loop;

        for (const WallEdge& it : edges)
            loop.push_back({it.edge, it.orientation, {}, {}, false});

        faces.push_back(
            brep_make::face(
                out,
                surface,
                {loop},
                tolerance
            )
        );
    }

    /// Return whether a new edge runs evenly in the parameters of a cylinder it lies on.
    bool runs_evenly(int edge) const {
        return out.edge_curve(edge).kind() != Curve::Kind::Nurbs;
    }

    /// Return the point where the walk enters an edge, or where it leaves it.
    Point walk_end(const WallEdge& it, bool entering) const {

        const BRepEdge& edge = out.m_edges[it.edge];

        if ((it.orientation == BRepOrientation::Forward) == entering)
            return position(edge.start_vertex);

        return position(edge.end_vertex);
    }

    /// Return the middle of the first of a wall's edges that is not straight.
    Point arc_middle(int wall, const std::vector<WallEdge>& edges) const {

        for (const WallEdge& it : edges) {
            const Curve curve = out.edge_curve(it.edge);

            if (curve.kind() == Curve::Kind::Line)
                continue;

            const std::pair<double, double> t_range = curve.domain();
            const double t0 = t_range.first;
            const double t1 = t_range.second;

            return curve.point_at(0.5 * (t0 + t1));
        }

        return samples[wall];
    }

    /// Add a wall that is part of a cylinder, its seam across from the middle of its arc.
    void add_partial_cylinder(int wall, const std::vector<WallEdge>& edges) {

        const Surface& form = surfaces[wall];
        const Vector z = form.z().normalized();
        const Vector from_axis = arc_middle(wall, edges) - form.origin();
        const Vector x = (from_axis - z * from_axis.dot(z)).normalized() * -1.0;
        const int index = out.add_surface(
            Surface::cylinder(
                form.origin(),
                z,
                x,
                form.radius()
            )
        );
        const Surface& surface = out.m_surfaces[index];
        std::vector<brep_make::Use> loop;

        for (const WallEdge& it : edges) {
            const std::pair<double, double> uv0 = surface.closest_parameters(walk_end(it, true));
            const double u0 = uv0.first;
            const double v0 = uv0.second;
            const std::pair<double, double> uv1 = surface.closest_parameters(walk_end(it, false));
            const double u1 = uv1.first;
            const double v1 = uv1.second;
            loop.push_back({
                it.edge,
                it.orientation,
                Point(u0, v0, 0.0),
                Point(u1, v1, 0.0),
                runs_evenly(it.edge)
            });
        }

        faces.push_back(
            brep_make::face(
                out,
                index,
                {loop},
                tolerance
            )
        );
    }

    /// Return the derivative of an edge at its start as a wire runs along it.
    Vector tangent_along(const WallEdge& edge) const {

        const Curve curve = out.edge_curve(edge.edge);
        const std::pair<double, double> t_range = curve.domain();
        const double t0 = t_range.first;
        const double t1 = t_range.second;
        const bool forward = edge.orientation == BRepOrientation::Forward;
        double t;

        if (forward)
            t = t0;
        else
            t = t1;

        return curve.evaluate(t, 1)[1] * sign_of(forward);
    }

    /// Add a wall that is a whole cylinder, its second and fourth edges the seam.
    void add_whole_cylinder(int wall, std::vector<WallEdge> edges) {

        if (edges[0].edge == edges[2].edge)
            std::rotate(edges.begin(), edges.begin() + 1, edges.end());

        brep_edge_frame::require(edges[1].edge == edges[3].edge, "Cylinder wall seam mismatch");
        const Surface& form = surfaces[wall];
        const Vector z = form.z().normalized();
        const Point origin = form.origin();
        const Vector from_axis = position(out.m_edges[edges[1].edge].start_vertex) - origin;
        const Vector x = (from_axis - z * from_axis.dot(z)).normalized();
        const Vector y = z.cross(x);
        const int surface = out.add_surface(
            Surface::cylinder(
                origin,
                z,
                x,
                form.radius()
            )
        );
        const Vector tangent = tangent_along(edges[0]);
        double u0 = Tolerance::TWO_PI;
        double u1 = 0.0;

        if (tangent.dot(y) > 0.0)
            std::swap(u0, u1);

        const double v0 = (position(out.m_edges[edges[0].edge].start_vertex) - origin).dot(z);
        const double v1 = (position(out.m_edges[edges[2].edge].start_vertex) - origin).dot(z);
        const std::array<Point, 5> corners{
            Point(u0, v0, 0.0),
            Point(u1, v0, 0.0),
            Point(u1, v1, 0.0),
            Point(u0, v1, 0.0),
            Point(u0, v0, 0.0)
        };
        std::vector<brep_make::Use> loop;

        for (int i = 0; i < 4; ++i)
            loop.push_back({
                edges[i].edge,
                edges[i].orientation,
                corners[i],
                corners[i + 1],
                runs_evenly(edges[i].edge)
            });

        faces.push_back(
            brep_make::face(
                out,
                surface,
                {loop},
                tolerance
            )
        );
    }

    /// Add the walls, shortened by the rounds.
    void add_walls() {
        for (int wall : walls) {
            const std::vector<WallEdge> edges = wall_walk(wall);
            const bool whole = edges[0].edge == edges[2].edge || edges[1].edge == edges[3].edge;

            if (surfaces[wall].kind() == Surface::Kind::Plane)
                add_flat_wall(wall, edges);
            else if (whole)
                add_whole_cylinder(wall, edges);
            else
                add_partial_cylinder(wall, edges);
        }
    }
};

/// Return the solid with whole rims of flat caps rounded, throwing where a rim is of another kind.
BRep fillet_square_rims(const BRep& solid, const std::vector<Edge>& edges, double tolerance) {

    const bool single = solid.solid_count() == 1 && solid.m_solids[0].shells.size() == 1;
    brep_edge_frame::require(single && !edges.empty(), "Not single-shell solid");
    const double r = edges[0].radius;
    brep_edge_frame::require(
        r > 10.0 * tolerance && edges[0].radius_end < 0.0,
        "Non-constant radius"
    );
    SquareRims rims{solid, r, tolerance};
    rims.pick(edges);
    rims.sample_faces();
    rims.find_caps();
    rims.find_walls();
    rims.find_uprights();
    rims.read_rims();
    rims.check_room();
    rims.copy_faces();

    for (RimWire& rim : rims.rims)
        rims.add_rounds(rim);

    rims.add_caps();
    rims.add_walls();
    brep_make::solid(rims.out, rims.faces, "Square rim fillet");

    return std::move(rims.out);
}

// ═══════════════════════════════════════════════════════════════════════════
// Convex solids
// ═══════════════════════════════════════════════════════════════════════════
/// Return whether a solid is one shell of a single solid.
bool one_shell(const BRep& solid) {
    return solid.solid_count() == 1 && solid.m_solids[0].shells.size() == 1;
}

/// Return whether a solid is a convex body of flat faces with straight edges.
bool all_planar_convex(const BRep& solid, double tol) {

    if (!one_shell(solid) || solid.face_count() < 4)
        return false;

    for (int e = 0; e < solid.edge_count(); ++e) {
        if (solid.m_edges[e].degenerated)
            continue;

        if (solid.m_edges[e].curve_3d_index < 0 || solid.edge_curve(e).kind() != Curve::Kind::Line)
            return false;
    }

    for (int f = 0; f < solid.face_count(); ++f) {
        if (solid.m_faces[f].wires.size() != 1)
            return false;

        const Surface& s = solid.m_surfaces[solid.m_faces[f].surface_index];

        if (s.kind() != Surface::Kind::Plane)
            return false;

        const Vector n = s.normal_at(0, 0) *
            sign_of(solid.face_orientation(f) == BRepOrientation::Forward);

        for (const BRepVertex& v : solid.m_vertices)
            if (n.dot(v.point - s.origin()) > 10.0 * tol)
                return false;
    }

    return true;
}

/// Return whether every face is a plane, or a cylinder, sphere or cone bulging outward.
bool faces_bulge_outward(const BRep& solid) {

    for (int f = 0; f < solid.face_count(); ++f) {
        const Surface& raw = solid.m_surfaces[solid.m_faces[f].surface_index];
        Surface form;

        if (raw.kind() == Surface::Kind::Nurbs)
            form = Surface::recognized(raw.nurbs(), 1e-8);
        else
            form = raw;

        if (form.kind() == Surface::Kind::Plane)
            continue;

        const bool round = form.kind() == Surface::Kind::Cylinder ||
            form.kind() == Surface::Kind::Sphere || form.kind() == Surface::Kind::Cone;

        if (!round ||
            (solid.face_orientation(f) == BRepOrientation::Forward) != form.right_handed())
            return false;
    }

    return true;
}

/// Return whether every sharp edge, three or more, is convex and rounded.
bool sharp_edges_picked(const BRep& solid, const std::set<int>& picked) {

    int count = 0;

    for (int e = 0; e < solid.edge_count(); ++e) {
        if (solid.m_edges[e].degenerated || solid.m_edges[e].curve_3d_index < 0)
            continue;

        const std::vector<BRepRef> beside = solid.edge_faces(e);

        if (beside.size() != 2 || beside[0].index == beside[1].index)
            continue;

        const brep_edge_frame::Station mid = middle_station(brep_edge_frame::spine(solid, e));

        if (mid.n[0].cross(mid.n[1]).magnitude() <= 1e-6)
            continue;

        if (!picked.count(e) || mid.g[1].dot(mid.n[0]) >= -1e-6)
            return false;

        ++count;
    }

    return count >= 3;
}

/// Find the one radius that rounds every sharp edge of a convex solid, false where there is none.
bool all_convex_sharp_edges_rounded(
    const BRep& solid,
    const std::vector<Edge>& edges,
    double& radius,
    double tol
) {

    if (!one_shell(solid) || edges.empty())
        return false;

    const double r = edges[0].radius;

    if (r <= 10.0 * tol)
        return false;

    std::set<int> picked;

    for (const Edge& e : edges) {
        if (e.radius_end >= 0.0 || std::abs(e.radius - r) > 1e-12)
            return false;

        picked.insert(e.edge);
    }

    if (!faces_bulge_outward(solid) || !sharp_edges_picked(solid, picked))
        return false;

    radius = r;

    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
// Narrow faces
// ═══════════════════════════════════════════════════════════════════════════
/// A narrow face between two rounded edges that one ball passes clear of.
struct NarrowFace {
    int middle = -1; // The narrow face.
    int first = -1; // Face past the first edge.
    int second = -1; // Face past the second edge.
};

/// Find the face two edges share and the faces beyond, false where they are not three.
bool narrow_face(const std::vector<BRepRef>& a, const std::vector<BRepRef>& b, NarrowFace& found) {

    if (b.size() != 2 || b[0].index == b[1].index)
        return false;

    for (const BRepRef& r1 : a)
        for (const BRepRef& r2 : b)
            if (r1.index == r2.index)
                found.middle = r1.index;

    if (found.middle < 0)
        return false;

    if (a[0].index == found.middle)
        found.first = a[1].index;
    else
        found.first = a[0].index;

    if (b[0].index == found.middle)
        found.second = b[1].index;
    else
        found.second = b[0].index;

    return found.first != found.second;
}

/// Return whether an edge other than two of the rounded ones bounds a face.
bool third_edge_on(
    const BRep& solid,
    const std::vector<Edge>& edges,
    size_t i,
    size_t j,
    int face
) {

    for (size_t k = 0; k < edges.size(); ++k) {
        if (k == i || k == j)
            continue;

        for (const BRepRef& r : solid.edge_faces(edges[k].edge))
            if (r.index == face)
                return true;
    }

    return false;
}

/// Find where two faces cross in the plane square to a curve at a parameter, if they do.
bool faces_cross(
    const brep_edge_frame::Spine& faces,
    const Curve& curve,
    double t,
    Point& crossing
) {

    const Point e = curve.point_at(t);
    const Vector tangent = curve.evaluate(t, 1)[1].normalized();
    Point p = e;
    Vector n0;
    Vector n1;
    double worst = UNSET;

    for (int i = 0; i < 30 && worst > 1e-13; ++i) {
        const std::array<double, 3> f{
            off(
                faces,
                0,
                p,
                e,
                n0
            ),
            off(
                faces,
                1,
                p,
                e,
                n1
            ),
            (p - e).dot(tangent)
        };
        worst = largest(f);

        if (worst <= 1e-13)
            break;

        const BallStep step(n0, n1, tangent);

        if (std::abs(step.det) <= 1e-12)
            return false;

        p = p - step.undo(f, 1.0);
    }

    crossing = p;

    return worst <= 1e-9;
}

/// Find the curve two faces would cross in along an edge, false where they do not.
bool crossing_curve(
    const brep_edge_frame::Spine& faces,
    const Curve& along,
    double tol,
    Curve& crossing
) {

    const std::pair<double, double> t_range = along.domain();
    const double t0 = t_range.first;
    const double t1 = t_range.second;
    const bool flat = faces.surface[0].kind() == Surface::Kind::Plane &&
        faces.surface[1].kind() == Surface::Kind::Plane;

    if (along.kind() == Curve::Kind::Line && flat) {
        Point a;
        Point b;

        if (!faces_cross(
            faces,
            along,
            t0,
            a
        ) ||
            !faces_cross(
                faces,
                along,
                t1,
                b
            ) ||
            a.distance(b) <= tol)
            return false;

        crossing = Curve::line(a, b);

        return true;
    }

    std::vector<Point> points;
    std::vector<double> parameters;

    for (int k = 0; k <= 16; ++k) {
        const double t = t0 + (t1 - t0) * k / 16.0;
        Point p;

        if (!faces_cross(
            faces,
            along,
            t,
            p
        ))
            return false;

        points.push_back(p);
        parameters.push_back(t);
    }

    crossing = Curve::recognized(NurbsCurve::create_interpolated(points, parameters), 1e-8);

    return true;
}

/// Return the first index of two whose face it is.
int slot_of(const brep_edge_frame::Spine& s, int face) {

    if (s.face[0] == face)
        return 0;

    return 1;
}

/// Find the edge the faces past a narrow one would cross in, false where they do not.
bool merged_spine(
    const brep_edge_frame::Spine& a,
    const brep_edge_frame::Spine& b,
    const NarrowFace& narrow,
    double tol,
    brep_edge_frame::Spine& merged
) {

    const int ka = slot_of(a, narrow.first);
    const int kb = slot_of(b, narrow.second);
    const std::pair<double, double> ta_range = a.curve.domain();
    const double ta0 = ta_range.first;
    const double ta1 = ta_range.second;
    const std::pair<double, double> tb_range = b.curve.domain();
    const double tb0 = tb_range.first;
    const double tb1 = tb_range.second;
    const Vector along_a = a.curve.evaluate(0.5 * (ta0 + ta1), 1)[1];
    const Vector along_b = b.curve.evaluate(0.5 * (tb0 + tb1), 1)[1];
    merged.face = {narrow.first, narrow.second};
    merged.surface = {a.surface[ka], b.surface[kb]};

    for (Surface& s : merged.surface)
        if (s.kind() == Surface::Kind::Plane)
            widen(s);

    merged.out = {a.out[ka], b.out[kb]};
    merged.use = {a.use[ka], b.use[kb]};

    if (!(along_a.dot(along_b) >= 0.0))
        merged.use[1] = -b.use[kb];

    return crossing_curve(
        merged,
        a.curve,
        tol,
        merged.curve
    );
}

/// Return whether a ball along the merged edge passes clear of the narrow face.
bool ball_clears(
    const BRep& solid,
    const brep_edge_frame::Spine& a,
    const brep_edge_frame::Spine& merged,
    int middle,
    double radius,
    double tol
) {

    Point inside;
    Vector normal;

    if (!brep_near::face_interior_sample(
        solid,
        middle,
        inside,
        normal
    )) {
        const std::pair<double, double> t_range = a.curve.domain();
        const double t0 = t_range.first;
        const double t1 = t_range.second;
        inside = a.curve.point_at(0.5 * (t0 + t1));
    }

    const std::pair<double, double> m_range = merged.curve.domain();
    const double m0 = m_range.first;
    const double m1 = m_range.second;
    const double tm = 0.5 * (m0 + m1);
    const brep_edge_frame::Station st = brep_edge_frame::station(merged, tm);
    const bool convex = convex_at(st);
    const brep_blend::Cross section = ball(
        merged,
        tm,
        radius,
        convex
    );
    const std::pair<double, double> uv = merged.surface[0].closest_parameters(section.p);
    const double u = uv.first;
    const double v = uv.second;
    const Vector n = merged.surface[0].normal_at(u, v) * merged.out[0];
    const Point centre = section.p + n * (radius * sign_of(!convex));
    const Point projected = inside - st.t * (inside - centre).dot(st.t);
    const double toward = (projected - centre).dot(st.n[0] + st.n[1]) * sign_of(convex);

    return !(projected.distance(centre) <= radius + tol || toward <= 0.0);
}

/// Return the rounded edges but two, found again by their middles on another solid.
std::vector<Edge> remaining_edges(
    const BRep& solid,
    const BRep& next,
    const std::vector<Edge>& edges,
    size_t i,
    size_t j,
    double tol
) {

    std::vector<Edge> remaining;

    for (size_t k = 0; k < edges.size(); ++k) {
        if (k == i || k == j)
            continue;

        const Curve curve = solid.edge_curve(edges[k].edge);
        const std::pair<double, double> t_range = curve.domain();
        const double t0 = t_range.first;
        const double t1 = t_range.second;
        const int edge = brep_edge_frame::edge_at(
            next,
            curve.point_at(0.5 * (t0 + t1)),
            100.0 * tol
        );
        remaining.push_back({edge, edges[k].radius, edges[k].radius_end});
    }

    return remaining;
}

/// Return a solid with one edge rounded across the narrow face beside it.
BRep round_across(
    const BRep& solid,
    const brep_classify::Solid& classified,
    const brep_edge_frame::Spine& merged,
    const Edge& edge,
    double tol
) {

    const BallAt section{merged, edge.radius, convex_at(middle_station(merged))};
    const brep_blend::Tool tool = brep_blend::wedge(
        solid,
        merged,
        edge.edge,
        section,
        tol,
        &classified
    );

    return brep_blend::applied(
        solid,
        {tool},
        {},
        "A rounded solid",
        tol
    );
}

/// Round two edges by one ball that swallows the narrow face between them, false where it cannot.
bool swallow_pair(
    const BRep& solid,
    const brep_classify::Solid& classified,
    const std::vector<Edge>& edges,
    size_t i,
    size_t j,
    const NarrowFace& narrow,
    double tol,
    BRep& out
) {
    try {
        const double radius = edges[i].radius;
        const brep_edge_frame::Spine a = brep_edge_frame::spine(solid, edges[i].edge);
        const brep_edge_frame::Spine b = brep_edge_frame::spine(solid, edges[j].edge);
        brep_edge_frame::Spine merged;

        if (!merged_spine(
            a,
            b,
            narrow,
            tol,
            merged
        ))
            return false;

        if (!ball_clears(
            solid,
            a,
            merged,
            narrow.middle,
            radius,
            tol
        ))
            return false;

        const BRep next = round_across(
            solid,
            classified,
            merged,
            edges[i],
            tol
        );

        if (edges.size() == 2) {
            out = next;

            return true;
        }

        const std::vector<Edge> left = remaining_edges(
            solid,
            next,
            edges,
            i,
            j,
            tol
        );
        out = fillet(next, left, tol);

        return true;
    } catch (const std::exception&) {
        return false;
    }
}

/// Round an edge together with one across a narrow face, false where no such pair is rounded.
bool try_swallow_narrow_face(
    const BRep& solid,
    const brep_classify::Solid& classified,
    const std::vector<Edge>& edges,
    size_t i,
    double tol,
    BRep& out
) {

    const Edge& edge = edges[i];

    if (edge.radius_end >= 0.0 || edge.radius <= 10.0 * tol)
        return false;

    const std::vector<BRepRef> beside = solid.edge_faces(edge.edge);

    if (beside.size() != 2 || beside[0].index == beside[1].index)
        return false;

    for (size_t j = 0; j < edges.size(); ++j) {
        const Edge& other = edges[j];

        if (j == i || other.edge == edge.edge || other.radius_end >= 0.0 ||
            std::abs(other.radius - edge.radius) > 1e-12)
            continue;

        NarrowFace narrow;

        if (!narrow_face(beside, solid.edge_faces(other.edge), narrow) ||
            third_edge_on(
                solid,
                edges,
                i,
                j,
                narrow.middle
            ))
            continue;

        if (swallow_pair(
            solid,
            classified,
            edges,
            i,
            j,
            narrow,
            tol,
            out
        ))
            return true;
    }

    return false;
}

// ═══════════════════════════════════════════════════════════════════════════
// Extensions
// ═══════════════════════════════════════════════════════════════════════════
/// Return the place of a control point's first coordinate, given along and across a direction.
int cv_offset(
    const NurbsSurface& s,
    int dir,
    int along,
    int across
) {

    if (dir == 0)
        return along * s.m_cv_stride[0] + across * s.m_cv_stride[1];

    return across * s.m_cv_stride[0] + along * s.m_cv_stride[1];
}

/// Return a surface's control points as one curve along a direction.
NurbsCurve rows_along(const NurbsSurface& s, int dir) {

    const int across = s.m_cv_count[1 - dir];
    const int size = s.cv_size();
    NurbsCurve rows(
        size * across,
        false,
        s.m_order[dir],
        s.m_cv_count[dir]
    );
    rows.m_nurbsknot = s.m_nurbsknot[dir];
    double* to = rows.m_cv.data();

    for (int i = 0; i < s.m_cv_count[dir]; ++i)
        for (int j = 0; j < across; ++j) {
            std::copy_n(
                &s.m_cv[cv_offset(
                    s,
                    dir,
                    i,
                    j
                )],
                size,
                to
            );
            to += size;
        }

    return rows;
}

/// Extend a surface in one direction by a part of its domain at both ends.
void extend_direction(NurbsSurface& s, int dir, double part) {

    const std::pair<double, double> d_range = s.domain(dir);
    const double d0 = d_range.first;
    const double d1 = d_range.second;
    const double pad = part * (d1 - d0);

    if (pad <= 0.0)
        return;

    const int across = s.m_cv_count[1 - dir];
    const int size = s.cv_size();
    NurbsCurve rows = rows_along(s, dir);

    if (!rows.extend(d0 - pad, d1 + pad))
        return;

    const int count = rows.m_cv_count;
    std::vector<double> cvs(static_cast<size_t>(count) * across * size);
    s.m_order[dir] = rows.m_order;
    s.m_cv_count[dir] = count;
    s.m_cv_stride[0] = size * s.m_cv_count[1];
    s.m_cv_stride[1] = size;

    for (int i = 0; i < count; ++i) {
        const double* from = rows.cv(i);

        for (int j = 0; j < across; ++j)
            std::copy_n(
                &from[j * size],
                size,
                &cvs[cv_offset(
                    s,
                    dir,
                    i,
                    j
                )]
            );
    }

    s.m_nurbsknot[dir] = rows.m_nurbsknot;
    s.m_cv = std::move(cvs);
    s.m_mesh = Mesh();
    s.m_mesh_key.clear();
}

/// Return a surface extended by a part of its domain on every side that is not closed.
NurbsSurface extend_nurbs_surface(NurbsSurface s, double part) {

    if (!s.is_valid())
        return s;

    for (int dir = 0; dir < 2; ++dir)
        if (!s.is_closed(dir) && !s.is_periodic(dir))
            extend_direction(s, dir, part);

    return s;
}

/// Return whether a point lies on an edge of a face other than the given one.
bool on_face_rim(
    const BRep& b,
    int face,
    int except,
    const Point& x,
    double tol
) {

    for (const BRepRef& w : b.m_faces[face].wires)
        for (const BRepRef& e : b.m_wires[w.index].edges) {
            if (e.index == except || b.m_edges[e.index].curve_3d_index < 0)
                continue;

            const Curve c = b.edge_curve(e.index);
            const std::pair<double, double> t_range = c.domain();
            const double t0 = t_range.first;
            const double t1 = t_range.second;

            if (c.point_at(std::clamp(c.closest_parameter(x), t0, t1)).distance(x) < tol)
                return true;
        }

    return false;
}

/// Return the parameters at which an edge is compared with the faces it runs on.
std::vector<double> check_parameters(const Curve& c) {

    std::vector<double> at;

    if (c.kind() != Curve::Kind::Nurbs) {
        const std::pair<double, double> t_range = c.domain();
        const double t0 = t_range.first;
        const double t1 = t_range.second;

        for (int q = 1; q < 32; ++q)
            at.push_back(t0 + (t1 - t0) * q / 32);

        return at;
    }

    const std::vector<double>& knots = c.nurbs().m_nurbsknot;

    for (size_t i = 1; i < knots.size(); ++i)
        for (int q = 1; q < 4 && knots[i - 1] < knots[i]; ++q)
            at.push_back(knots[i - 1] + (knots[i] - knots[i - 1]) * q / 4);

    return at;
}

/// Return control-hull boxes of NURBS faces with positive weights, invalid elsewhere.
std::vector<AABB> rail_face_hulls(const std::vector<Surface>& faces) {

    std::vector<AABB> hulls(
        faces.size(),
        AABB(
            0.0,
            0.0,
            0.0,
            -1.0,
            -1.0,
            -1.0
        )
    );

    for (size_t f = 0; f < faces.size(); ++f) {
        if (faces[f].kind() != Surface::Kind::Nurbs)
            continue;

        const NurbsSurface& ns = faces[f].nurbs();
        bool positive = ns.is_valid();

        for (int i = 0; i < ns.cv_count(0) && positive; ++i)
            for (int j = 0; j < ns.cv_count(1) && positive; ++j)
                positive = ns.weight(i, j) > 0.0;

        if (positive)
            hulls[f] = AABB::from_nurbssurface(ns);
    }

    return hulls;
}

/// Return distance from x to the nearest face, pruning NURBS faces by control-hull distance.
double least_rail_distance(
    const std::vector<Surface>& faces,
    const std::vector<AABB>& hulls,
    const Point& x
) {

    double least = UNSET;

    for (size_t f = 0; f < faces.size(); ++f)
        if (faces[f].kind() != Surface::Kind::Nurbs)
            least = std::min(least, faces[f].distance(x));

    for (size_t f = 0; f < faces.size(); ++f) {
        if (faces[f].kind() != Surface::Kind::Nurbs)
            continue;

        if (hulls[f].is_valid()) {
            const double scale =
                std::max({std::abs(x[0]), std::abs(x[1]), std::abs(x[2]), hulls[f].diagonal()});

            if (hulls[f].closest_point(x).distance(x) > least + 1e-12 * scale)
                continue;
        }

        least = std::min(least, faces[f].distance(x));
    }

    return least;
}

/// Hold each edge of a sewn wedge to twice its distance off the nearest face a rail may run on.
void hold_rails_to_faces(BRep& wedge, const std::vector<Surface>& faces, double tol) {

    const std::vector<AABB> hulls = rail_face_hulls(faces);

    for (int k = 0; k < wedge.edge_count(); ++k) {
        BRepEdge& e = wedge.m_edges[k];

        if (e.curve_3d_index < 0)
            continue;

        const Curve c = wedge.edge_curve(k);
        double worst = 0.0;

        for (double t : check_parameters(c))
            worst = std::max(worst, least_rail_distance(faces, hulls, c.point_at(t)));

        if (worst > tol && worst < 1e-3)
            e.tolerance = std::max(e.tolerance, 2.0 * worst);
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// Wedge segments
// ═══════════════════════════════════════════════════════════════════════════
constexpr int MAX_SPANS = 512;
constexpr int RAILS = 5;

/// A stretch of a blend fitted by rails: both contacts, the apex, the conic's middle and weight.
struct WedgeSegment {
    const std::function<brep_blend::Cross(double)>& cross; // Section at a parameter.
    double u0; // Start of the stretch.
    double u1; // End of the stretch.
    double beyond; // How far the apex lies past the conic's middle control point.
    double tol; // Working tolerance.
    int depth; // How often the stretch was split at a kink.
    const bool* split_kinks; // Whether it may be split there, read after the sections are found.
    std::array<Vector, RAILS> slopes_start{}; // Derivatives of the rails at the start.
    std::array<Vector, RAILS> slopes_end{}; // Derivatives of the rails at the end.
    std::array<NurbsCurve, RAILS> rails{}; // Fitted rails.
    std::vector<double> parameters{}; // Where the rails interpolate.
    std::vector<std::vector<Point>> rows{}; // Rail points there.
    std::vector<std::vector<Point>> middles{}; // Rail points at the middle of each span.
    std::vector<bool> split{}; // Spans to split.
    double worst = 0.0; // Greatest error of a span.
    int worst_span = 0; // Span that has it.

    /// Return the least length of a span that is split.
    double least_span() const {
        return (u1 - u0) / MAX_SPANS;
    }

    /// Return the points of the rails at a parameter, the conic's middle weighted.
    std::vector<Point> rail_points(double u) const {

        const brep_blend::Cross x = cross(u);
        const Point weighted(x.w[0] * x.weight, x.w[1] * x.weight, x.w[2] * x.weight);

        return {x.p, x.q, apex_of(x, beyond), weighted, Point(x.weight, 0.0, 0.0)};
    }

    /// Return a rail's derivative at an end by a one-sided difference over five points.
    static Vector end_slope(
        const std::array<std::vector<Point>, 5>& points,
        int rail,
        double sign,
        double step
    ) {

        constexpr std::array<double, 5> weights{-25.0, 48.0, -36.0, 16.0, -3.0};
        const Point& first = points[0][rail];
        Vector sum = Vector(first[0], first[1], first[2]) * (weights[0] * sign);

        for (int j = 1; j < 5; ++j) {
            const Point& p = points[j][rail];
            sum = sum + Vector(p[0], p[1], p[2]) * (weights[j] * sign);
        }

        return sum * (1.0 / (12.0 * step));
    }

    /// Find the rails' derivatives at both ends.
    void find_slopes() {

        const double step = 1e-3 * (u1 - u0);
        std::array<std::vector<Point>, 5> first;
        std::array<std::vector<Point>, 5> last;

        for (int j = 0; j < 5; ++j) {
            first[j] = rail_points(u0 + j * step);
            last[j] = rail_points(u1 - j * step);
        }

        for (int i = 0; i < RAILS; ++i) {
            slopes_start[i] = end_slope(
                first,
                i,
                1.0,
                step
            );
            slopes_end[i] = end_slope(
                last,
                i,
                -1.0,
                step
            );
        }
    }

    /// Choose the first parameters, with the stretch's own ends apart from its extensions.
    void start_parameters() {

        const bool before = u0 < -1e-5 && u1 > 1e-5;
        const bool after = u0 < 1.0 - 1e-5 && u1 > 1.0 + 1e-5;
        double a = u0;
        double b = u1;

        if (before) {
            a = 0.0;
            parameters.push_back(u0);

            if (-u0 > 2.0 * least_span())
                parameters.push_back(0.5 * u0);
        }

        if (after)
            b = 1.0;

        for (int j = 0; j <= 8; ++j)
            parameters.push_back(a + (b - a) * j / 8);

        if (after) {
            if (u1 - 1.0 > 2.0 * least_span())
                parameters.push_back(0.5 * (1.0 + u1));

            parameters.push_back(u1);
        }

        rows.resize(parameters.size());

        for (size_t j = 0; j < parameters.size(); ++j)
            rows[j] = rail_points(parameters[j]);
    }

    /// Return the number of spans.
    int spans() const {
        return static_cast<int>(parameters.size()) - 1;
    }

    /// Return the middle parameter of a span.
    double middle(int span) const {
        return 0.5 * (parameters[span] + parameters[span + 1]);
    }

    /// Return how far a rail's curve is off at the middle of a span, the conic's middle unweighted.
    double rail_gap(int rail, const NurbsCurve& curve, int span) const {

        const std::vector<Point>& x = middles[span];
        const double u = middle(span);

        if (rail != 3)
            return curve.point_at(u).distance(x[rail]);

        const Point p = curve.point_at(u);
        const double a = std::max(1e-12, rails[4].point_at(u)[0]);
        const double b = std::max(1e-12, x[4][0]);

        return Point(p[0] / a, p[1] / a, p[2] / a)
            .distance(Point(x[3][0] / b, x[3][1] / b, x[3][2] / b));
    }

    /// Return the greatest gap of a rail's curve over the spans.
    double rail_error(int rail, const NurbsCurve& curve) const {

        double error = 0.0;

        for (int j = 0; j < spans(); ++j)
            error = std::max(error, rail_gap(rail, curve, j));

        return error;
    }

    /// Fit the rails through their points, without end derivatives where that comes closer.
    void fit_rails() {

        const int count = spans();
        std::array<std::vector<Point>, RAILS> points;

        for (int i = 0; i < RAILS; ++i) {
            points[i].resize(count + 1);

            for (int j = 0; j <= count; ++j)
                points[i][j] = rows[j][i];

            rails[i] = NurbsCurve::create_interpolated_with_end_derivatives(
                points[i],
                parameters,
                slopes_start[i],
                slopes_end[i]
            );
        }

        middles.assign(count, {});

        for (int j = 0; j < count; ++j)
            middles[j] = rail_points(middle(j));

        for (int i = RAILS - 1; i >= 0; --i) {
            double allowed;

            if (i == 2)
                allowed = 100.0 * tol;
            else
                allowed = 0.15 * tol;

            const double error = rail_error(i, rails[i]);

            if (!(error >= allowed) && rails[i].is_valid())
                continue;

            NurbsCurve free = NurbsCurve::create_interpolated(points[i], parameters);

            if (!free.is_valid())
                continue;

            const double free_error = rail_error(i, free);

            if (!rails[i].is_valid() || free_error < error)
                rails[i] = std::move(free);
        }
    }

    /// Return the error of a span over the rails, the apex counted a thousandth.
    double span_error(int span) const {

        double error = 0.0;

        for (int i = 0; i < RAILS; ++i) {
            const double gap = rail_gap(i, rails[i], span);

            if (i != 2)
                error = std::max(error, gap);
            else if (gap >= 100.0 * tol)
                error = std::max(error, gap * 0.001);
        }

        return error;
    }

    /// Mark the spans to split in a round and return whether there are any.
    bool mark_spans(int round) {

        constexpr std::array<double, 7> slack{0.15, 0.15, 0.15, 0.5, 2.0, 10.0, 25.0};
        const double accept = slack[std::min(round, 6)] * tol;
        worst = 0.0;
        worst_span = 0;
        split.assign(spans(), false);
        bool any = false;

        for (int j = 0; j < spans(); ++j) {
            const double error = span_error(j);

            if (error > worst) {
                worst = error;
                worst_span = j;
            }

            if (error >= accept && (parameters[j + 1] - parameters[j]) > 1.01 * least_span()) {
                split[j] = true;
                any = true;
            }
        }

        return any;
    }

    /// Mark the neighbours of split spans that are more than twice as long.
    void grade_spans() {

        const int count = spans();
        bool graded = true;

        for (int pass = 0; pass <= count && graded; ++pass) {
            graded = false;

            for (int j = 0; j < count; ++j) {
                if (!split[j])
                    continue;

                const double length = parameters[j + 1] - parameters[j];

                if (j > 0 && !split[j - 1] && (parameters[j] - parameters[j - 1]) > 2.01 * length) {
                    split[j - 1] = true;
                    graded = true;
                }

                if (j + 1 < count && !split[j + 1] &&
                    (parameters[j + 2] - parameters[j + 1]) > 2.01 * length) {
                    split[j + 1] = true;
                    graded = true;
                }
            }
        }
    }

    /// Split the marked spans at their middles.
    void refine() {

        const int count = spans();
        std::vector<double> next_parameters;
        std::vector<std::vector<Point>> next_rows;
        next_parameters.reserve(2 * count + 1);
        next_rows.reserve(2 * count + 1);

        for (int j = 0; j < count; ++j) {
            next_parameters.push_back(parameters[j]);
            next_rows.push_back(std::move(rows[j]));

            if (split[j]) {
                next_parameters.push_back(middle(j));
                next_rows.push_back(std::move(middles[j]));
            }
        }

        next_parameters.push_back(parameters[count]);
        next_rows.push_back(std::move(rows[count]));
        parameters = std::move(next_parameters);
        rows = std::move(next_rows);
    }

    /// Return the slopes of the contacts and the conic's middle between two parameters.
    std::array<Vector, 3> chord_slopes(double a, double b) const {

        const brep_blend::Cross from = cross(a);
        const brep_blend::Cross to = cross(b);
        const double inverse = 1.0 / (b - a);

        return {(to.p - from.p) * inverse, (to.q - from.q) * inverse, (to.w - from.w) * inverse};
    }

    /// Return the differences of two sets of slopes.
    static std::array<Vector, 3> difference(
        const std::array<Vector, 3>& a,
        const std::array<Vector, 3>& b
    ) {
        return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
    }

    /// Return the dot product of two sets of slopes.
    static double product(const std::array<Vector, 3>& a, const std::array<Vector, 3>& b) {
        return a[0].dot(b[0]) + a[1].dot(b[1]) + a[2].dot(b[2]);
    }

    /// Find by bisection where the slopes change halfway between two parameters.
    double kink_between(
        double a,
        double b,
        double delta,
        const std::array<Vector, 3>& before,
        const std::array<Vector, 3>& change
    ) const {

        const double half_change = 0.5 * product(change, change);

        for (int i = 0; i < 18; ++i) {
            const double mid = 0.5 * (a + b);
            const std::array<Vector, 3> slopes = chord_slopes(mid - delta, mid + delta);

            if (product(difference(slopes, before), change) < half_change)
                a = mid;
            else
                b = mid;
        }

        return 0.5 * (a + b);
    }

    /// Return whether a kink is far enough from both ends to split the stretch there.
    bool kink_apart(double kink, double local) const {

        const brep_blend::Cross start = cross(u0);
        const brep_blend::Cross at = cross(kink);
        const brep_blend::Cross end = cross(u1);
        const double arm = std::min(
            std::max(at.p.distance(start.p), at.q.distance(start.q)),
            std::max(at.p.distance(end.p), at.q.distance(end.q))
        );
        const double least = 0.25 * std::max(at.p.distance(at.q), 100.0 * tol);
        const double margin = std::max(2.0 * least_span(), 2.0 * local);

        return arm >= least && kink > u0 + margin && kink < u1 - margin;
    }

    /// Fit both sides of a kink near the worst span apart, false where there is none.
    bool split_at_kink(std::vector<BRep>& sheets) const;

    /// Fit the rails, splitting spans until they hold; done where the stretch was split at a kink.
    bool fit(std::vector<BRep>& sheets, bool& done) {

        find_slopes();
        start_parameters();
        double previous = UNSET;

        for (int round = 0; round <= MAX_SPANS; ++round) {
            if (spans() > MAX_SPANS)
                return false;

            fit_rails();
            const bool any = mark_spans(round);

            if (!any || (round >= 3 && worst < 20.0 * tol && worst > 0.65 * previous)) {
                const bool kinked = !any && depth < 3 && worst >= 30.0 * tol && spans() >= 4;

                if (kinked && split_kinks && *split_kinks && split_at_kink(sheets)) {
                    done = true;

                    return true;
                }

                return worst < std::max(500.0 * tol, 1e-3);
            }

            previous = worst;
            grade_spans();
            refine();
        }

        return false;
    }

    /// Append the conics and the two ruled sides of the fitted stretch.
    bool append_sheets(std::vector<BRep>& sheets);
};

/// The ends of a stretch of a blend that close in a point.
struct SegmentEnds {
    brep_blend::Cross first; // Section at the start.
    brep_blend::Cross last; // Section at the end.
    bool pinch_first; // Whether the section at the start is a point.
    bool pinch_last; // Whether the section at the end is a point.
    bool pole_p = false; // Whether the contact on the first face stands still.
    bool pole_q = false; // Whether the contact on the second face stands still.

    /// Read the ends of a stretch.
    SegmentEnds(
        const brep_blend::Cross& a,
        const brep_blend::Cross& mid,
        const brep_blend::Cross& b,
        double tol
    )
        : first(a),
        last(b),
        pinch_first(a.p.distance(a.q) <= tol),
        pinch_last(b.p.distance(b.q) <= tol) {

        if (pinch_first || pinch_last)
            return;

        pole_p = a.p.distance(b.p) <= tol && a.p.distance(mid.p) <= tol;
        pole_q = !pole_p && a.q.distance(b.q) <= tol && a.q.distance(mid.q) <= tol;
    }

    /// Move the rails onto the points the ends close in.
    void close_rails(std::array<NurbsCurve, RAILS>& rails, const WedgeSegment& segment) const {

        if (pole_p || pole_q) {
            NurbsCurve line =
                Curve::line(apex_of(first, segment.beyond), apex_of(last, segment.beyond)).nurbs();
            line.set_domain(segment.u0, segment.u1);
            rails[2] = line;
            Point pole;

            if (pole_q)
                pole = first.q;
            else
                pole = first.p;

            int fixed;

            if (pole_q)
                fixed = 1;
            else
                fixed = 0;

            for (int i = 0; i < rails[0].cv_count(); ++i)
                rails[fixed].set_cv(i, pole);
        }

        for (int i = 0; i < 3 && pinch_first; ++i)
            rails[i].set_cv(0, first.p);

        const int end = rails[0].cv_count() - 1;

        for (int i = 0; i < 3 && pinch_last; ++i)
            rails[i].set_cv(end, last.p);
    }
};

/// Set a row of a conic surface to one point.
void collapse_row(NurbsSurface& conics, int row, const Point& p) {

    for (int j = 0; j < 3; ++j)
        conics.set_cv(row, j, p);

    conics.set_weight(row, 1, 1.0);
}

/// Return a surface of conics along a rail, its control points still to be set.
NurbsSurface conics_along(const NurbsCurve& rail) {

    NurbsSurface conics(
        3,
        true,
        rail.order(),
        3,
        rail.cv_count(),
        3
    );

    for (int i = 0; i < conics.nurbsknot_count(0); ++i)
        conics.set_nurbsknot(0, i, rail.nurbsknot(i));

    for (int j = 0; j < 2; ++j) {
        conics.set_nurbsknot(1, j, 0.0);
        conics.set_nurbsknot(1, j + 2, 1.0);
    }

    return conics;
}

/// Loft the conics over the rails, false where a weight is not positive.
bool loft_conics(
    const std::array<NurbsCurve, RAILS>& rails,
    const SegmentEnds& ends,
    NurbsSurface& conics
) {

    const int count = rails[0].cv_count();
    conics = conics_along(rails[0]);

    for (int i = 0; i < count; ++i) {
        if (ends.pinch_first && i == 0) {
            collapse_row(conics, i, ends.first.p);
            continue;
        }

        if (ends.pinch_last && i + 1 == count) {
            collapse_row(conics, i, ends.last.p);
            continue;
        }

        const Point w = rails[3].get_cv(i);
        const double weight = rails[4].get_cv(i)[0];

        if (weight <= 0.0)
            return false;

        Point p;

        if (ends.pole_p)
            p = ends.first.p;
        else
            p = rails[0].get_cv(i);

        Point q;

        if (ends.pole_q)
            q = ends.first.q;
        else
            q = rails[1].get_cv(i);

        conics.set_cv(i, 0, p);
        conics.set_cv(i, 1, Point(w[0] / weight, w[1] / weight, w[2] / weight));
        conics.set_cv(i, 2, q);
        conics.set_weight(i, 1, weight);
    }

    return true;
}

bool WedgeSegment::append_sheets(std::vector<BRep>& sheets) {

    const brep_blend::Cross first = cross(u0);
    const brep_blend::Cross mid = cross(0.5 * (u0 + u1));
    const brep_blend::Cross last = cross(u1);
    const SegmentEnds ends(
        first,
        mid,
        last,
        tol
    );
    ends.close_rails(rails, *this);
    NurbsSurface conics;

    if (!loft_conics(rails, ends, conics))
        return false;

    const Point apex_first = apex_of(first, beyond);
    const Point apex_last = apex_of(last, beyond);
    sheets.push_back(brep_sew::face(conics, tol));

    if (ends.pole_q)
        sheets.push_back(
            brep_sweep::face(brep_sweep::polygon({first.q, apex_first, apex_last}), {}, tol)
        );
    else
        sheets.push_back(brep_sew::face(Primitives::create_ruled(rails[1], rails[2]), tol));

    if (ends.pole_p)
        sheets.push_back(
            brep_sweep::face(brep_sweep::polygon({first.p, apex_last, apex_first}), {}, tol)
        );
    else
        sheets.push_back(brep_sew::face(Primitives::create_ruled(rails[2], rails[0]), tol));

    return true;
}

/// Append the sheets of a wedge along a stretch of a blend, false where they cannot be fitted.
bool append_wedge_segment(
    const std::function<brep_blend::Cross(double)>& cross,
    double u0,
    double u1,
    double beyond,
    double tol,
    std::vector<BRep>& sheets,
    int depth = 0,
    const bool* split_kinks = nullptr
) {

    WedgeSegment segment{cross, u0, u1, beyond, tol, depth, split_kinks};
    bool done = false;

    if (!segment.fit(sheets, done))
        return false;

    return done || segment.append_sheets(sheets);
}

bool WedgeSegment::split_at_kink(std::vector<BRep>& sheets) const {

    double a = parameters[std::max(0, worst_span - 2)];
    double b = parameters[std::min(spans(), worst_span + 3)];
    const double eps = 0.05 * (b - a);

    if (!(eps > 1e-12))
        return false;

    const std::array<Vector, 3> before = chord_slopes(a, a + eps);
    const std::array<Vector, 3> change = difference(chord_slopes(b - eps, b), before);
    const double size = product(change, change);

    if (!(size > 1e-4))
        return false;

    const double delta = std::max(1e-5 * (u1 - u0), 1e-7);
    const double kink = kink_between(
        a + eps,
        b - eps,
        delta,
        before,
        change
    );
    const double local = std::max(0.1 * least_span(), 4.0 * delta);

    if (!kink_apart(kink, local))
        return false;

    const std::array<Vector, 3> left = chord_slopes(kink - 2.0 * local, kink - local);
    const std::array<Vector, 3> right = chord_slopes(kink + local, kink + 2.0 * local);
    const std::array<Vector, 3> jump = difference(right, left);

    if (!(product(jump, jump) >= 0.25 * size))
        return false;

    std::vector<BRep> parts;

    for (const std::pair<double, double>& part :
        {std::pair<double, double>(u0, kink), std::pair<double, double>(kink, u1)})
        if (!append_wedge_segment(
            cross,
            part.first,
            part.second,
            beyond,
            tol,
            parts,
            depth + 1,
            split_kinks
        ))
            return false;

    for (BRep& sheet : parts)
        sheets.push_back(std::move(sheet));

    return true;
}

/// Return the arc or conic of a section.
Curve end_conic_arc(const brep_blend::Cross& x) {

    const Point m = x.p + (x.q - x.p) * 0.5;
    const double sagitta = x.weight / (1.0 + x.weight);
    const bool even = std::abs(x.p.distance(x.w) - x.q.distance(x.w)) < 1e-8 * x.p.distance(x.q);

    if (even && x.weight < 1.0 && std::abs(x.weight - x.p.distance(m) / x.p.distance(x.w)) < 1e-8)
        return brep_sweep::arc(x.p, m + (x.w - m) * sagitta, x.q);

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

    c.set_cv(0, x.p);
    c.set_cv_4d(
        1,
        x.w[0] * x.weight,
        x.w[1] * x.weight,
        x.w[2] * x.weight,
        x.weight
    );
    c.set_cv(2, x.q);

    return Curve(c);
}

/// Append the flat end of a wedge, unless its section is a point.
void append_end(
    const brep_blend::Cross& x,
    double beyond,
    double tol,
    std::vector<BRep>& sheets
) {

    const Point apex = apex_of(x, beyond);

    if (x.p.distance(x.q) > tol)
        sheets.push_back(
            brep_sweep::face(
                {end_conic_arc(x), Curve::line(x.q, apex), Curve::line(apex, x.p)},
                {},
                tol
            )
        );
}

// ═══════════════════════════════════════════════════════════════════════════
// Open ends
// ═══════════════════════════════════════════════════════════════════════════
/// Replace a spine's surface by its recognized form, the normal on the same side at a point.
void take_form(
    brep_edge_frame::Spine& s,
    int k,
    const Surface& form,
    const Point& x
) {

    const std::pair<double, double> uv0 = s.surface[k].closest_parameters(x);
    const double u0 = uv0.first;
    const double v0 = uv0.second;
    const Vector n = s.surface[k].normal_at(u0, v0) * s.out[k];
    const std::pair<double, double> uv1 = form.closest_parameters(x);
    const double u1 = uv1.first;
    const double v1 = uv1.second;
    s.out[k] = sign_of(form.normal_at(u1, v1).dot(n) >= 0.0);
    s.surface[k] = form;
}

/// The wedge of a round run on past the ends of its edge, through a flat face it ends at.
struct OpenEndWedge {
    const BRep& solid; // Solid to round.
    const brep_classify::Solid& classified; // The same prepared for point queries.
    const std::vector<Edge>& edges; // Rounded edges.
    size_t index; // Which of them this is.
    const brep_edge_frame::Spine& spine; // Edge with its faces.
    bool convex; // Whether it is convex.
    double tol; // Working tolerance.
    double r; // Radius of the round.
    double t0; // Start of the edge.
    double t1; // End of the edge.
    std::array<brep_blend::Cross, 2> ends{}; // Sections at the ends of the edge.
    std::array<bool, 2> open{false, false}; // Whether a face goes on past each end.
    std::array<bool, 2> extended{false, false}; // Whether the round runs on past each end.
    std::array<double, 2> length{0.0, 0.0}; // How far in the edge's parameter.
    std::array<HalfSpace, 2> caps{}; // Flat face at each end with its normal out of the solid.
    brep_edge_frame::Spine longer{}; // Edge and faces run on past the ends.

    /// Return where the wedge's free side may lie.
    brep_classify::State harmless() const {

        if (convex)
            return brep_classify::State::Outside;

        return brep_classify::State::Inside;
    }

    /// Return whether a point lies where the wedge does no harm.
    bool is_harmless(const Point& p) const {
        return brep_classify::point(classified, p, tol) == harmless();
    }

    /// Return the parameter of an end.
    double end_parameter(int end) const {

        if (end)
            return t1;

        return t0;
    }

    /// Return the edge's derivative at an end, out of the edge.
    Vector out_of(int end) const {
        return spine.curve.evaluate(end_parameter(end), 1)[1] * sign_of(end == 1);
    }

    /// Return whether a face of the edge goes on past an end of the round.
    bool is_open(int end) const {

        const brep_blend::Cross& x = ends[end];

        if (x.p.distance(x.q) <= tol)
            return false;

        if (spine.curve.kind() != Curve::Kind::Nurbs) {
            const Vector d = out_of(end);
            const double reach = std::max(x.e.distance(x.p), x.e.distance(x.q));

            if (reach > tol &&
                is_harmless(x.p + (x.q - x.p) * 0.5 + d.normalized() * (0.01 * reach)))
                return false;
        }

        const int edge = edges[index].edge;

        return !on_face_rim(
            solid,
            spine.face[0],
            edge,
            x.p,
            tol
        ) ||
            !on_face_rim(
                solid,
                spine.face[1],
                edge,
                x.q,
                tol
            );
    }

    /// Return whether another rounded edge ends at a vertex.
    bool shared(int vertex) const {

        for (size_t j = 0; j < edges.size(); ++j)
            if (j != index && ends_at(solid.m_edges[edges[j].edge], vertex))
                return true;

        return false;
    }

    /// Return the faces that meet each face of the edge at a vertex.
    std::array<std::set<int>, 2> faces_beside(int vertex) const {

        std::array<std::set<int>, 2> beside;

        for (int e = 0; e < solid.edge_count(); ++e) {
            if (e == edges[index].edge || solid.m_edges[e].degenerated ||
                !ends_at(solid.m_edges[e], vertex))
                continue;

            const std::vector<BRepRef> ef = solid.edge_faces(e);

            for (int k = 0; k < 2; ++k) {
                bool on = false;

                for (const BRepRef& f : ef)
                    on = on || f.index == spine.face[k];

                for (const BRepRef& f : ef)
                    if (on && f.index != spine.face[0] && f.index != spine.face[1])
                        beside[k].insert(f.index);
            }
        }

        return beside;
    }

    /// Find the flat face across an end of the edge, false where there is none.
    bool find_cap(int vertex, const Vector& direction, HalfSpace& cap) const {

        const std::array<std::set<int>, 2> beside = faces_beside(vertex);
        const Point x = solid.m_vertices[vertex].point;

        for (int f : beside[0]) {
            if (!beside[1].count(f) || elementary_surface(solid, f).kind() != Surface::Kind::Plane)
                continue;

            const Vector n = outward_at(solid, f, x);

            if (n.dot(direction) > 0.1) {
                cap = {x, n};

                return true;
            }
        }

        return false;
    }

    /// Find how far the round runs on past an end, false where the edge stands still there.
    bool extend_end(int end) {

        const BRepEdge& edge = solid.m_edges[edges[index].edge];
        int vertex;

        if (end)
            vertex = edge.end_vertex;
        else
            vertex = edge.start_vertex;

        if (shared(vertex))
            return true;

        const Vector velocity = out_of(end);
        const double speed = velocity.magnitude();

        if (speed <= 1e-12)
            return false;

        const Vector direction = velocity * (1.0 / speed);
        HalfSpace cap;

        if (!find_cap(vertex, direction, cap))
            return true;

        const brep_blend::Cross& x = ends[end];
        const double reach = std::max({r, x.e.distance(x.p), x.e.distance(x.q), x.e.distance(x.w)});
        double behind = 0.0;

        for (const Point& p : {x.e, x.p, x.q, x.w})
            behind = std::max(behind, -(p - cap.on).dot(cap.normal));

        length[end] = (behind + 0.75 * reach) / (speed * cap.normal.dot(direction));
        caps[end] = cap;
        extended[end] = true;

        return true;
    }

    /// Run a face of the edge on past its bounds.
    void extend_face(int k) {

        Surface& surface = longer.surface[k];

        if (surface.kind() == Surface::Kind::Plane) {
            widen(surface);

            return;
        }

        if (!freeform(surface))
            return;

        const Surface form = Surface::recognized(surface.nurbs(), 1e-9);

        if (form.kind() == Surface::Kind::Nurbs) {
            surface = Surface(extend_nurbs_surface(surface.nurbs(), 0.35));

            return;
        }

        take_form(
            longer,
            k,
            form,
            spine.curve.point_at(0.5 * (t0 + t1))
        );

        if (surface.kind() == Surface::Kind::Plane)
            widen(surface);
    }

    /// Return whether an end of the longer round is clear of the cap and of the solid.
    bool end_clears(int end, double t) const {

        const brep_blend::Cross x = ball(
            longer,
            t,
            r,
            convex
        );

        for (const Point& p : {x.e, x.p, x.q, x.w})
            if ((p - caps[end].on).dot(caps[end].normal) <= 10.0 * tol)
                return false;

        const Point middle = x.p + (x.q - x.p) * 0.5;
        Point top = middle;

        if (x.weight > 0.0)
            top = middle + (x.w - middle) * (x.weight / (1.0 + x.weight));

        for (const Point& p : {x.p, x.q, middle, top, x.w})
            if (!is_harmless(p))
                return false;

        return true;
    }

    /// Return how far beyond the round the wedge's apex may lie, zero where there is no room.
    double apex_reach(double ta, double tb) const {

        const brep_blend::Cross mid = ball(
            longer,
            0.5 * (ta + tb),
            r,
            convex
        );

        for (double reach : {1.0, 0.5, 2.0, 0.25}) {
            if (!is_harmless(apex_of(mid, reach)))
                continue;

            if (!is_harmless(apex_of(
                ball(
                    longer,
                    ta,
                    r,
                    convex
                ),
                reach
            )))
                continue;

            if (is_harmless(apex_of(
                ball(
                    longer,
                    tb,
                    r,
                    convex
                ),
                reach
            )))
                return reach;
        }

        return 0.0;
    }

    /// Return the ends of the longer edge and the corners between them.
    static std::vector<double> corner_parameters(const NurbsCurve& curve, double ta, double tb) {

        std::vector<double> corners{ta};
        const double step = 1e-7 * (tb - ta);

        for (double knot : curve.get_span_vector()) {
            if (!(knot > corners.back() + 10.0 * step && knot < tb - 10.0 * step))
                continue;

            const Vector before = curve.evaluate(knot - step, 1)[1].normalized();
            const Vector after = curve.evaluate(knot + step, 1)[1].normalized();

            if (before.dot(after) < 1.0 - 1e-8)
                corners.push_back(knot);
        }

        corners.push_back(tb);

        return corners;
    }

    /// Run the edge and its faces on to two parameters, false where they do not reach.
    bool lengthen(double ta, double tb, NurbsCurve& curve) {

        const double tm = 0.5 * (ta + tb);

        if (tm <= t0 + 0.05 * (t1 - t0) || tm >= t1 - 0.05 * (t1 - t0))
            return false;

        curve = spine.curve.nurbs();

        if (!curve.extend(ta, tb))
            return false;

        longer.curve = Curve(curve);
        const brep_blend::Cross mid = ball(
            longer,
            tm,
            r,
            convex
        );

        for (const Point& p : {mid.p, mid.q})
            if (brep_classify::point(classified, p, tol) != brep_classify::State::Boundary)
                return false;

        return true;
    }

    /// Append the sheets of the longer round and its ends, false where one cannot be fitted.
    bool append_sheets(
        const std::vector<double>& corners,
        double beyond,
        std::vector<BRep>& sheets
    ) const {

        const std::function<brep_blend::Cross(double)> section = BallAt{longer, r, convex};

        for (size_t i = 0; i + 1 < corners.size(); ++i)
            if (!append_wedge_segment(
                section,
                corners[i],
                corners[i + 1],
                beyond,
                tol,
                sheets
            ))
                return false;

        for (double t : {corners.front(), corners.back()})
            append_end(
                ball(
                    longer,
                    t,
                    r,
                    convex
                ),
                beyond,
                tol,
                sheets
            );

        return true;
    }

    /// Sew the wedge of the longer round, false where it cannot be built clear of the solid.
    bool build(brep_blend::Tool& tool) {

        longer = spine;

        for (int k = 0; k < 2; ++k)
            extend_face(k);

        double ta;

        if (extended[0])
            ta = t0 - length[0];
        else
            ta = t0;

        double tb;

        if (extended[1])
            tb = t1 + length[1];
        else
            tb = t1;

        NurbsCurve curve;

        if (!lengthen(ta, tb, curve))
            return false;

        if ((extended[0] && !end_clears(0, ta)) || (extended[1] && !end_clears(1, tb)))
            return false;

        const double beyond = apex_reach(ta, tb);
        std::vector<BRep> sheets;

        if (beyond <= 0.0 || !append_sheets(corner_parameters(curve, ta, tb), beyond, sheets))
            return false;

        tool = {brep_sew::solid(sheets, tol), convex, ends, open};

        for (int end = 0; end < 2; ++end)
            if (extended[end])
                tool.open[end] = false;

        return true;
    }
};

/// Build the wedge of a round that runs on through a flat face, false where it does not.
bool try_open_end_capped_wedge(
    const BRep& solid,
    const brep_classify::Solid& classified,
    const std::vector<Edge>& edges,
    size_t i,
    const brep_edge_frame::Spine& s,
    bool convex,
    brep_blend::Tool& tool,
    double tol
) {

    if (edges[i].radius_end >= 0.0 || edges[i].radius <= 10.0 * tol)
        return false;

    const BRepEdge& edge = solid.m_edges[edges[i].edge];

    if (edge.start_vertex == edge.end_vertex)
        return false;

    const std::pair<double, double> t_range = s.curve.domain();
    const double t0 = t_range.first;
    const double t1 = t_range.second;
    OpenEndWedge wedge{solid, classified, edges, i, s, convex, tol, edges[i].radius, t0, t1};
    wedge.ends = {
        ball(
            s,
            t0,
            wedge.r,
            convex
        ),
        ball(
            s,
            t1,
            wedge.r,
            convex
        )
    };

    for (int end = 0; end < 2; ++end)
        wedge.open[end] = wedge.is_open(end);

    for (int end = 0; end < 2; ++end)
        if (wedge.open[end] && !wedge.extend_end(end))
            return false;

    if (!wedge.extended[0] && !wedge.extended[1])
        return false;

    try {
        return wedge.build(tool);
    } catch (const std::exception&) {
        return false;
    }
}

/// Return an edge with its faces, each as the elementary surface it lies on where it is one.
brep_edge_frame::Spine recognized_spine(const BRep& solid, int edge) {

    brep_edge_frame::Spine s = brep_edge_frame::spine(solid, edge);
    const std::pair<double, double> t_range = s.curve.domain();
    const double t0 = t_range.first;
    const double t1 = t_range.second;
    const Point mid = s.curve.point_at(0.5 * (t0 + t1));

    for (int k = 0; k < 2; ++k) {
        const Surface form = elementary_surface(solid, s.face[k]);

        if (form.kind() != Surface::Kind::Nurbs && form.kind() != s.surface[k].kind())
            take_form(
                s,
                k,
                form,
                mid
            );

        if (s.surface[k].kind() == Surface::Kind::Plane) {
            widen(s.surface[k]);
        } else if (s.surface[k].kind() == Surface::Kind::Cylinder) {
            s.surface[k].set_domain(0, 0.0, Tolerance::TWO_PI);
            s.surface[k].set_domain(1, -WIDE, WIDE);
        }
    }

    return s;
}

// ═══════════════════════════════════════════════════════════════════════════
// Wall slabs
// ═══════════════════════════════════════════════════════════════════════════
/// Return the mean speed of a surface along a parameter about a point.
double mean_speed(
    const NurbsSurface& s,
    int dir,
    double u,
    double v
) {

    const std::pair<double, double> d_range = s.domain(dir);
    const double d0 = d_range.first;
    const double d1 = d_range.second;
    const double step = std::max(1e-8, 1e-4 * (d1 - d0));
    double at;

    if (dir == 0)
        at = u;
    else
        at = v;

    const double low = std::max(d0, at - step);
    const double high = std::min(d1, at + step);
    const double length = std::max(1e-12, high - low);

    if (dir == 0)
        return s.point_at(high, v).distance(s.point_at(low, v)) / length;

    return s.point_at(u, high).distance(s.point_at(u, low)) / length;
}

/// Trim a surface in one direction to a reach about a parameter.
void trim_about(
    NurbsSurface& s,
    int dir,
    double at,
    double reach
) {

    const std::pair<double, double> d_range = s.domain(dir);
    const double d0 = d_range.first;
    const double d1 = d_range.second;

    if (at - reach > d0 || at + reach < d1)
        s.trim(dir, {std::max(d0, at - reach), std::min(d1, at + reach)});
}

/// Return the part of a face's surface, run on past its bounds, within a reach of a point.
NurbsSurface wall_patch(
    const Surface& form,
    const Surface& raw,
    const Point& x,
    double reach
) {

    if (form.kind() == Surface::Kind::Cylinder) {
        const std::pair<double, double> uv = form.closest_parameters(x);
        const double u = uv.first;
        const double v = uv.second;
        const double du = std::min(1.2, (2.0 * reach) / std::max(1e-3, form.radius()));
        const double dv = 2.0 * reach;
        const std::array<double, 4> domain{u - du, u + du, v - dv, v + dv};

        return Surface::cylinder(
            form.origin(),
            form.z(),
            form.x(),
            form.radius(),
            domain
        )
            .nurbs();
    }

    NurbsSurface patch = extend_nurbs_surface(raw.nurbs(), 0.25);
    const std::pair<double, double> uv = patch.closest_parameters(x);
    const double u = uv.first;
    const double v = uv.second;
    const double du = (2.0 * reach) /
        std::max(1e-4,
            mean_speed(
                patch,
                0,
                u,
                v
            ));
    const double dv = (2.0 * reach) /
        std::max(1e-4,
            mean_speed(
                patch,
                1,
                u,
                v
            ));
    trim_about(
        patch,
        0,
        u,
        du
    );
    trim_about(
        patch,
        1,
        v,
        dv
    );

    return patch;
}

/// Build the slab on one side of a face about a point, false where it is not built.
bool make_local_wall_slab(
    const BRep& solid,
    int face,
    const Point& x,
    double reach,
    bool inside,
    double tol,
    BRep& slab
) {
    try {
        const Surface form = elementary_surface(solid, face);
        const Surface& raw = solid.m_surfaces[solid.m_faces[face].surface_index];
        const Vector n = outward_at(solid, face, x) * sign_of(!inside);

        if (form.kind() == Surface::Kind::Plane) {
            const std::pair<double, double> uv = raw.closest_parameters(x);
            const double u = uv.first;
            const double v = uv.second;
            slab = half(raw.point_at(u, v), n, 2.0 * reach);

            return slab.is_solid();
        }

        const NurbsSurface front = wall_patch(
            form,
            raw,
            x,
            reach
        );
        const double depth = 2.5 * reach;
        NurbsSurface back = front;
        back.transform(Xform::translation(n[0] * depth, n[1] * depth, n[2] * depth));
        std::vector<BRep> sheets = {brep_sew::face(front, tol), brep_sew::face(back, tol)};

        for (int dir : {1, 0}) {
            const std::pair<double, double> d_range = front.domain(1 - dir);
            const double d0 = d_range.first;
            const double d1 = d_range.second;

            for (double at : {d0, d1})
                sheets.push_back(
                    brep_sew::face(
                        Primitives::create_ruled(front.iso_curve(dir, at), back.iso_curve(dir, at)),
                        tol
                    )
                );
        }

        slab = brep_sew::solid(sheets, tol);

        return slab.is_solid();
    } catch (const std::exception&) {
        return false;
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// Chains
// ═══════════════════════════════════════════════════════════════════════════
/// Edges that run on into one another from vertex to vertex.
struct Chain {
    std::vector<size_t> order{}; // Rounded edges in turn.
    std::vector<int> vertices{}; // Vertex each edge starts at.
    std::vector<bool> forward{}; // Whether each edge runs along the chain.
    int last = -1; // Vertex the chain ends at.
    bool closed = true; // Whether it returns to its start.
};

/// Rounded edges of one radius with the faces beside every edge of the solid.
struct ChainEdges {
    const BRep& solid; // Solid to round.
    const brep_classify::Solid& classified; // The same prepared for point queries.
    const std::vector<Edge>& edges; // Rounded edges.
    double tol; // Working tolerance.
    double r; // Radius of the rounds.
    std::set<int> picked{}; // Rounded edges of the solid.
    std::map<int, std::vector<size_t>> at{}; // Rounded edges at each vertex.
    std::vector<std::array<int, 3>>
        beside{}; // The first two faces of each edge and how many it has.

    /// Return the vertex a chain that starts with an edge starts at, -1 where none does.
    int start_vertex(size_t i, bool closed) {

        const BRepEdge& edge = solid.m_edges[edges[i].edge];

        if (closed || at[edge.start_vertex].size() == 1)
            return edge.start_vertex;

        if (at[edge.end_vertex].size() == 1)
            return edge.end_vertex;

        return -1;
    }

    /// Follow a chain from its first edge, false where it runs into one already used.
    bool follow(
        size_t first,
        int vertex,
        std::vector<bool>& used,
        Chain& chain
    ) {

        size_t current = first;
        int from = vertex;

        for (size_t step = 0; step < edges.size(); ++step) {
            used[current] = true;
            const BRepEdge& edge = solid.m_edges[edges[current].edge];
            const bool forward = edge.start_vertex == from;
            chain.order.push_back(current);
            chain.vertices.push_back(from);
            chain.forward.push_back(forward);
            int next;

            if (forward)
                next = edge.end_vertex;
            else
                next = edge.start_vertex;

            const std::vector<size_t>& meeting = at[next];

            if ((chain.closed && next == vertex) || (!chain.closed && meeting.size() == 1)) {
                chain.last = next;

                return !chain.closed || chain.order.size() >= 2;
            }

            size_t after;

            if (meeting[0] == current)
                after = meeting[1];
            else
                after = meeting[0];

            if (used[after])
                return false;

            current = after;
            from = next;
        }

        return false;
    }

    /// Part the edges into chains, the open ones first.
    bool find_chains(std::vector<Chain>& chains) {

        std::vector<bool> used(edges.size(), false);

        for (bool closed : {false, true})
            for (size_t i = 0; i < edges.size(); ++i) {
                if (used[i])
                    continue;

                const int vertex = start_vertex(i, closed);

                if (vertex < 0)
                    continue;

                Chain chain;
                chain.closed = closed;

                if (!follow(
                    i,
                    vertex,
                    used,
                    chain
                ))
                    return false;

                chains.push_back(std::move(chain));
            }

        return true;
    }

    /// Find the faces beside every edge.
    void find_faces() {

        beside.assign(solid.edge_count(), {-1, -1, 0});

        for (int f = 0; f < solid.face_count(); ++f)
            for (const BRepRef& wire : solid.m_faces[f].wires)
                for (const BRepRef& use : solid.m_wires[wire.index].edges) {
                    if (use.orientation != BRepOrientation::Forward &&
                        use.orientation != BRepOrientation::Reversed)
                        continue;

                    std::array<int, 3>& faces = beside[use.index];

                    if (faces[0] == f || faces[1] == f)
                        continue;

                    if (faces[2] < 2)
                        faces[faces[2]] = f;

                    ++faces[2];
                }
    }
};

/// Collect the rounded edges at each vertex, false where they are not of one radius or branch.
bool chained_edges(
    const BRep& solid,
    const std::vector<Edge>& edges,
    double tol,
    std::map<int, std::vector<size_t>>& at
) {

    if (edges.empty() || edges[0].radius <= 10.0 * tol)
        return false;

    for (size_t i = 0; i < edges.size(); ++i) {
        const int e = edges[i].edge;

        if (e < 0 || e >= solid.edge_count() || solid.m_edges[e].degenerated)
            return false;

        const BRepEdge& edge = solid.m_edges[e];

        if (edges[i].radius_end >= 0.0 || std::abs(edges[i].radius - edges[0].radius) > 1e-12 ||
            edge.start_vertex == edge.end_vertex)
            return false;

        at[edge.start_vertex].push_back(i);
        at[edge.end_vertex].push_back(i);
    }

    for (const std::pair<const int, std::vector<size_t>>& entry : at)
        if (entry.second.size() > 2)
            return false;

    return true;
}

/// Return whether two rounds end in one section.
bool same_section(const brep_blend::Cross& x, const brep_blend::Cross& y, double tol) {

    const bool straight = x.p.distance(y.p) < tol && x.q.distance(y.q) < tol;
    const bool crossed = x.p.distance(y.q) < tol && x.q.distance(y.p) < tol;

    return x.w.distance(y.w) < tol && (straight || crossed);
}

/// Return the sections at both ends of every rounded edge.
std::vector<std::array<brep_blend::Cross, 2>> sections_at_ends(
    const BRep& solid,
    const std::vector<Edge>& edges
) {

    const double r = edges[0].radius;
    std::vector<std::array<brep_blend::Cross, 2>> ends(edges.size());

    for (size_t i = 0; i < edges.size(); ++i) {
        const brep_edge_frame::Spine s = brep_edge_frame::spine(solid, edges[i].edge);
        const std::pair<double, double> t_range = s.curve.domain();
        const double t0 = t_range.first;
        const double t1 = t_range.second;
        const bool convex = convex_at(middle_station(s));
        ends[i] = {
            ball(
                s,
                t0,
                r,
                convex
            ),
            ball(
                s,
                t1,
                r,
                convex
            )
        };
    }

    return ends;
}

/// Return whether chained rounds meet somewhere in two different sections.
bool needs_g1_closed_loop(const BRep& solid, const std::vector<Edge>& edges, double tol) {

    std::map<int, std::vector<size_t>> at;

    if (edges.size() < 2 ||
        !chained_edges(
            solid,
            edges,
            tol,
            at
        ))
        return false;

    try {
        const std::vector<std::array<brep_blend::Cross, 2>> ends = sections_at_ends(solid, edges);

        for (const std::pair<const int, std::vector<size_t>>& entry : at) {
            if (entry.second.size() != 2)
                continue;

            const size_t a = entry.second[0];
            const size_t b = entry.second[1];
            int end_a;

            if (solid.m_edges[edges[a].edge].end_vertex == entry.first)
                end_a = 1;
            else
                end_a = 0;

            int end_b;

            if (solid.m_edges[edges[b].edge].end_vertex == entry.first)
                end_b = 1;
            else
                end_b = 0;

            if (!same_section(ends[a][end_a], ends[b][end_b], tol))
                return true;
        }
    } catch (const std::exception&) {
        return true;
    }

    return false;
}

/// A joint where the ball turns about a point of the seam between two faces.
struct Pivot {
    bool active = false; // Whether the ball turns there.
    int changing = 0; // Side whose face changes.
    Curve seam{}; // Edge between the two faces of that side.
    std::pair<double, double> range{}; // Domain of the seam.
    double from = 0.0; // Parameter of the seam where the turn starts.
    double to = 0.0; // Parameter of the seam where it ends.
    Vector normal_from{}; // Normal at the start.
    Vector normal_to{}; // Normal at the end.
};

/// A joint where two rounds of a chain meet in a miter.
struct Miter {
    bool active = false; // Whether the chain is cut there.
    bool reentrant = false; // Whether the wall turns away from the ball.
    int changing = -1; // Side whose face changes, -1 at an end that is not mitered.
    double extension = 0.0; // How far the rounds run on to meet.
};

/// A ball at a joint, held to the seam on one side and to the face on the other.
struct SeamBall {
    double parameter = 0.0; // Parameter of the seam.
    Point centre{}; // Centre of the ball.
    Vector changing{}; // Normal on the side whose face changes.
    Vector opposite{}; // Normal on the other side.
    double gap = UNSET; // How far the other side's face is off.
};

/// Return the section of a ball given its normals on the changing side and the other.
brep_blend::Cross cross_from_sides(
    const SeamBall& b,
    int changing,
    double r,
    double side
) {

    if (changing == 0)
        return cross_from_ball(
            b.centre,
            b.changing,
            b.opposite,
            r,
            side
        );

    return cross_from_ball(
        b.centre,
        b.opposite,
        b.changing,
        r,
        side
    );
}

/// The seam between the faces of one side at a joint.
struct SeamJoint {
    int changing = 0; // Side whose face changes.
    Curve seam{}; // Edge between the two faces of that side.
    std::pair<double, double> range{}; // Domain of the seam.
    double start = 0.0; // Parameter of the seam at the joint.
    double tolerance = 0.0; // Tolerance the balls meet at.
};

/// Return the parameters one difference step either side of one, within the curve where freeform.
std::pair<double, double> difference_step(
    const Curve& c,
    double u,
    const std::pair<double, double>& range
) {

    const double step = std::max(1e-8, 1e-6 * (range.second - range.first));

    if (c.kind() == Curve::Kind::Nurbs)
        return {std::max(range.first, u - step), std::min(range.second, u + step)};

    return {u - step, u + step};
}

/// Return whether two unit normals agree closely.
bool alike(const Vector& a, const Vector& b, double slack = 1e-4) {
    return a.dot(b) > 1.0 - slack;
}

constexpr int WITHIN = -2;

/// Where a ball of a chain's round is looked for.
struct Roll {
    size_t k = 0; // Place of the edge in the chain.
    int changing = WITHIN; // Side that runs on past its face, -1 for both, WITHIN for neither.
    Point from{}; // Point of the plane the centre is held to.
    Vector direction{}; // Normal of that plane.
};

/// The rounds of one chain: a ball that rolls along its edges and over smooth seams of their faces.
struct ChainBlend {
    const ChainEdges& in; // Rounded edges of the solid.
    const Chain& chain; // Their order.
    size_t m; // Number of edges.
    std::vector<brep_edge_frame::Spine> spines{}; // Each edge with its faces.
    std::vector<brep_edge_frame::Spine>
        longer{}; // The same with the faces run on past their bounds.
    std::vector<double> starts{}; // Parameter each edge starts at along the chain.
    std::vector<double> stops{}; // Parameter each edge stops at.
    std::vector<brep_edge_frame::Station> first{}; // Station at the start of each edge.
    std::vector<brep_edge_frame::Station> last{}; // Station at the end of each edge.
    bool convex = false; // Whether the edges are convex.
    double side = 0.0; // Signed radius of the ball.
    double loose = 0.0; // Greatest tolerance of the edges and their vertices.
    double bound = 0.0; // Tolerance at a face's bounds.
    std::map<int, std::vector<brep_edge_frame::Spine>> smooth{}; // Faces reached over smooth seams.
    std::map<int, std::vector<Curve>> seams{}; // Those seams.
    std::vector<Surface> rail_faces{}; // Faces the contacts may run on.
    bool strayed = false; // Whether a contact ran on a face other than its own.
    std::array<int, 2> contact{-1, -1}; // Face under each contact of the last ball, -2 for an edge.
    std::vector<Pivot> pivots{}; // Turns at the start of each edge.
    std::vector<Miter> miters{}; // Miters at the start of each edge.
    std::vector<Point> centre_first{}; // Centre of the ball at the start of each edge.
    std::vector<Point> centre_last{}; // Centre of the ball at the end of each edge.
    std::vector<brep_blend::Cross> cross_first{}; // Section at the start of each edge.
    std::vector<brep_blend::Cross> cross_last{}; // Section at the end of each edge.
    std::vector<NurbsCurve> guides{}; // Path of the centre along each edge.
    std::vector<int> poles{}; // Side whose contact moves while the ball stands still, -1 elsewhere.
    double beyond = 0.0; // How far the wedge's apex lies past the conic's middle control point.

    /// Return the index of the edge before one.
    size_t before(size_t k) const {
        return (k + m - 1) % m;
    }

    /// Return the edge of the solid at a place of the chain.
    int edge_at(size_t k) const {
        return in.edges[chain.order[k]].edge;
    }

    /// Return the tangent of a station along the chain.
    Vector along(size_t k, const brep_edge_frame::Station& st) const {
        return st.t * sign_of(chain.forward[k]);
    }

    /// Swap the two sides of an edge.
    void swap_sides(size_t k) {

        std::swap(spines[k].face[0], spines[k].face[1]);
        std::swap(spines[k].surface[0], spines[k].surface[1]);
        std::swap(spines[k].out[0], spines[k].out[1]);
        std::swap(spines[k].use[0], spines[k].use[1]);

        for (brep_edge_frame::Station* st : {&first[k], &last[k]}) {
            std::swap(st->n[0], st->n[1]);
            std::swap(st->g[0], st->g[1]);
        }
    }

    /// Return whether the sides of an edge lie the other way round than those of the one before.
    bool sides_crossed(size_t k) const {

        const std::array<Vector, 2>& a = last[k - 1].n;
        const std::array<Vector, 2>& b = first[k].n;
        const std::array<int, 2>& fa = spines[k - 1].face;
        const std::array<int, 2>& fb = spines[k].face;

        if (alike(a[0], b[0]) && alike(a[1], b[1]))
            return false;

        if (alike(a[0], b[1]) && alike(a[1], b[0]))
            return true;

        if (fa[0] == fb[0] || fa[1] == fb[1])
            return false;

        if (fa[0] == fb[1] || fa[1] == fb[0])
            return true;

        return std::max(a[0].dot(b[1]), a[1].dot(b[0])) > std::max(a[0].dot(b[0]), a[1].dot(b[1]));
    }

    /// Read the edges with matching sides, false where they do not run on smoothly on one side.
    bool read_spines() {

        spines.resize(m);
        starts.resize(m);
        stops.resize(m);
        first.resize(m);
        last.resize(m);

        for (size_t k = 0; k < m; ++k) {
            spines[k] = recognized_spine(in.solid, edge_at(k));
            const std::pair<double, double> t_range = spines[k].curve.domain();
            const double t0 = t_range.first;
            const double t1 = t_range.second;

            if (chain.forward[k])
                starts[k] = t0;
            else
                starts[k] = t1;

            if (chain.forward[k])
                stops[k] = t1;
            else
                stops[k] = t0;

            const brep_edge_frame::Station mid = middle_station(spines[k]);
            const double bend = mid.g[1].dot(mid.n[0]);

            if (std::abs(bend) <= 1e-6)
                return false;

            if (k == 0)
                convex = bend < 0.0;
            else if ((bend < 0.0) != convex)
                return false;

            first[k] = brep_edge_frame::station(spines[k], starts[k]);
            last[k] = brep_edge_frame::station(spines[k], stops[k]);

            if (k == 0)
                continue;

            if (sides_crossed(k))
                swap_sides(k);

            if (!alike(last[k - 1].n[0], first[k].n[0]) && !alike(last[k - 1].n[1], first[k].n[1]))
                return false;
        }

        side = in.r * sign_of(!convex);

        return !chain.closed || alike(last[m - 1].n[0], first[0].n[0]) ||
            alike(last[m - 1].n[1], first[0].n[1]);
    }

    /// Take the tolerances from the edges and their vertices.
    void read_tolerances() {

        loose = in.tol;

        for (size_t k = 0; k < m; ++k) {
            const BRepEdge& edge = in.solid.m_edges[edge_at(k)];
            loose = std::max({
                loose,
                edge.tolerance,
                in.solid.m_vertices[edge.start_vertex].tolerance,
                in.solid.m_vertices[edge.end_vertex].tolerance
            });
        }

        bound = std::max(10.0 * loose, 1e-5);
    }

    /// Return the face past a smooth seam as a spine of one side.
    static brep_edge_frame::Spine one_side(const brep_edge_frame::Spine& seam, int face) {

        const int slot = slot_of(seam, face);
        brep_edge_frame::Spine alone;
        alone.face[0] = face;
        alone.surface[0] = seam.surface[slot];
        const Surface& form = seam.surface[slot];

        if (form.kind() == Surface::Kind::Cylinder)
            alone.surface[0] = Surface::cylinder(
                form.origin(),
                form.z(),
                form.x(),
                form.radius()
            );

        alone.out[0] = seam.out[slot];

        return alone;
    }

    /// Collect the faces reached from one over smooth seams, and the seams.
    void collect_smooth(int root) {

        std::vector<brep_edge_frame::Spine>& found = smooth[root];
        std::vector<Curve>& crossed = seams[root];
        std::set<int> visited{root};
        std::set<int> seen;
        std::vector<int> queue{root};

        for (size_t i = 0; i < queue.size() && queue.size() <= 64; ++i)
            for (const BRepRef& wire : in.solid.m_faces[queue[i]].wires)
                for (const BRepRef& use : in.solid.m_wires[wire.index].edges) {
                    const int e = use.index;
                    const std::array<int, 3>& faces = in.beside[e];

                    if (in.solid.m_edges[e].degenerated || in.picked.count(e) || faces[2] != 2)
                        continue;

                    const brep_edge_frame::Spine seam = recognized_spine(in.solid, e);
                    const brep_edge_frame::Station st = middle_station(seam);

                    if (st.n[0].dot(st.n[1]) < 1.0 - 1e-3)
                        continue;

                    if (seen.insert(e).second)
                        crossed.push_back(in.solid.edge_curve(e));

                    int next;

                    if (faces[0] == queue[i])
                        next = faces[1];
                    else
                        next = faces[0];

                    if (!visited.insert(next).second)
                        continue;

                    queue.push_back(next);
                    found.push_back(one_side(seam, next));
                }
    }

    /// Collect the faces the contacts may run on.
    void collect_faces() {

        for (size_t k = 0; k < m; ++k)
            for (int face : spines[k].face)
                if (!smooth.count(face))
                    collect_smooth(face);

        std::set<int> known;

        for (size_t k = 0; k < m; ++k)
            for (int slot = 0; slot < 2; ++slot) {
                if (known.insert(spines[k].face[slot]).second)
                    rail_faces.push_back(spines[k].surface[slot]);

                for (const brep_edge_frame::Spine& other : smooth[spines[k].face[slot]])
                    if (known.insert(other.face[0]).second)
                        rail_faces.push_back(other.surface[0]);
            }
    }

    /// Return the surface of a face as the classifier holds it.
    const Surface& classified_surface(int face) const {

        const BRep& b = in.classified.brep;

        return b.m_surfaces[b.m_faces[face].surface_index];
    }

    /// Return whether parameters lie in a face or on its bounds.
    bool in_face(
        int face,
        double u,
        double v,
        double tolerance
    ) const {

        const brep_classify::State state = brep_classify::face_uv(
            in.classified,
            face,
            Point(u, v, 0.0),
            tolerance
        );

        return state == brep_classify::State::Inside || state == brep_classify::State::Boundary;
    }

    /// Return whether a point lies on a face within its bounds.
    bool foot_on_face(int face, const Point& foot) const {

        const Surface& surface = classified_surface(face);
        const std::pair<double, double> uv = surface.closest_parameters(foot);
        const double u = uv.first;
        const double v = uv.second;

        if (surface.point_at(u, v).distance(foot) > bound)
            return false;

        std::array<xyz, 6> jet;
        double tolerance = bound;

        if (surface.nurbs().jet(
            u,
            v,
            1,
            jet
        )) {
            const double speed = std::max(jet[1].length(), jet[2].length());

            if (std::isfinite(speed) && speed > 1e-6)
                tolerance = bound / speed;
        }

        if (in_face(
            face,
            u,
            v,
            tolerance
        ))
            return true;

        if (!surface.nurbs().is_closed(0))
            return false;

        const std::pair<double, double> d_range = surface.domain(0);
        const double d0 = d_range.first;
        const double d1 = d_range.second;
        const double period = d1 - d0;

        return in_face(
            face,
            u + period,
            v,
            tolerance
        ) ||
            in_face(
                face,
                u - period,
                v,
                tolerance
            );
    }

    /// Return whether a point lies within a reach of a face's box.
    bool near_box(int face, const Point& x, double reach) const {

        const std::array<xyz, 2>& box = in.classified
            .boxes[in.classified.brep.m_faces[face].surface_index];

        for (int i = 0; i < 3; ++i)
            if (x[i] < box[0][i] - reach || x[i] > box[1][i] + reach)
                return false;

        return true;
    }

    /// Find the closest foot of a point over the smooth seams of a face, false where there is none.
    bool off_neighbour(
        int face,
        const Point& foot,
        const Point& x,
        const Point& e,
        Vector& n,
        double& distance,
        int& on
    ) const {

        const auto it = smooth.find(face);

        if (it == smooth.end())
            return false;

        double closest = UNSET;
        Vector normal;

        for (const brep_edge_frame::Spine& other : it->second) {
            if (!near_box(other.face[0], foot, std::min(closest, 3.0 * in.r)))
                continue;

            Vector n_other;
            const double d = off(
                other,
                0,
                x,
                e,
                n_other
            );

            if (n_other.dot(n) <= 0.0)
                continue;

            const Point foot_other = x - n_other * d;
            const double apart = foot.distance(foot_other);

            if (apart < closest && foot_on_face(other.face[0], foot_other)) {
                closest = apart;
                distance = d;
                on = other.face[0];
                normal = n_other;
            }
        }

        if (closest >= 1e200)
            return false;

        n = normal;

        return true;
    }

    /// Find the closest smooth seam of a face to a point ahead of it, false where there is none.
    bool off_seam(
        int face,
        const Point& x,
        Vector& n,
        double& distance
    ) const {

        const auto it = seams.find(face);

        if (it == seams.end())
            return false;

        double closest = UNSET;
        Point at;

        for (const Curve& seam : it->second) {
            const std::pair<double, double> range = seam.domain();
            const Point p = seam.point_at(
                std::clamp(seam.closest_parameter(x), range.first, range.second)
            );
            const double d = x.distance(p);

            if (d < closest && d > 1e-12) {
                closest = d;
                at = p;
            }
        }

        if (!(closest < 3.0 * in.r))
            return false;

        const Vector toward = (at - x) * (1.0 / closest);

        if (!(toward.dot(n) * sign_of(convex) > 0.5))
            return false;

        if (convex)
            n = toward;
        else
            n = toward * -1.0;

        if (convex)
            distance = -closest;
        else
            distance = closest;

        return true;
    }

    /// Return the distance of a point off a side of an edge, over smooth seams where it runs off.
    double off_chain(
        size_t k,
        int slot,
        const Point& x,
        const Point& e,
        Vector& n
    ) {

        const int face = spines[k].face[slot];
        double distance = off(
            spines[k],
            slot,
            x,
            e,
            n
        );
        const Point foot = x - n * distance;
        contact[slot] = face;

        if (foot_on_face(face, foot))
            return distance;

        if (off_neighbour(
            face,
            foot,
            x,
            e,
            n,
            distance,
            contact[slot]
        )) {
            strayed = true;
        } else if (
            off_seam(
                face,
                x,
                n,
                distance
            )
        ) {
            strayed = true;
            contact[slot] = -2;
        }

        return distance;
    }

    /// Return whether a ball touches the faces of its edge where these go on smoothly.
    bool feet_on_faces(
        size_t k,
        const Point& c,
        const Point& from,
        Vector& n0,
        Vector& n1
    ) const {

        const std::array<int, 2>& face = spines[k].face;
        const double d0 = off(
            spines[k],
            0,
            c,
            from,
            n0
        );
        const double d1 = off(
            spines[k],
            1,
            c,
            from,
            n1
        );

        if (!smooth.at(face[0]).empty() && !foot_on_face(face[0], c - n0 * d0))
            return false;

        return smooth.at(face[1]).empty() || foot_on_face(face[1], c - n1 * d1);
    }

    /// Find the ball square to a direction on the faces' surfaces, false where it leaves them.
    bool solve_on_faces(
        size_t k,
        const Point& from,
        const Vector& direction,
        Point& c,
        Vector& n0,
        Vector& n1
    ) {

        const double r = in.r;
        double worst = UNSET;
        c = from;

        for (int i = 0; i < 60 && worst > 1e-14 * r; ++i) {
            const std::array<double, 3> f = ball_gaps(
                spines[k],
                c,
                from,
                direction,
                side,
                n0,
                n1
            );
            worst = largest(f);

            if (worst <= 1e-14 * r)
                break;

            const BallStep step(n0, n1, direction);

            if (std::abs(step.det) <= 1e-12)
                return false;

            c = c - step.undo(f, 1.0);
        }

        if (!(worst < 1e-9 * r) ||
            !feet_on_faces(
                k,
                c,
                from,
                n0,
                n1
            ))
            return false;

        contact = spines[k].face;

        return true;
    }

    /// Return the ball beside an edge that is smooth at the foot of a point.
    Point smooth_ball(
        size_t k,
        const Point& from,
        Vector& n0,
        Vector& n1
    ) const {

        const Curve& curve = spines[k].curve;
        const std::pair<double, double> t_range = curve.domain();
        const double t0 = t_range.first;
        const double t1 = t_range.second;
        const Point e = curve.point_at(std::clamp(curve.closest_parameter(from), t0, t1));
        n0 = (n0 + n1).normalized();
        n1 = n0;

        return e + n0 * side;
    }

    /// Return the distance of a point off a side, on the longer face where the round runs on.
    double off_side(
        const Roll& roll,
        int slot,
        const Point& x,
        Vector& n
    ) {

        const bool within = roll.changing == WITHIN;

        if (!within && (roll.changing < 0 || slot == roll.changing))
            return off(
                longer[roll.k],
                slot,
                x,
                roll.from,
                n
            );

        return off_chain(
            roll.k,
            slot,
            x,
            roll.from,
            n
        );
    }

    /// Return how far a ball is off both sides and its centre off the plane it is held to.
    std::array<double, 3> roll_gaps(const Roll& roll, const Point& c, std::array<Vector, 2>& n) {

        const double f0 = off_side(
            roll,
            0,
            c,
            n[0]
        ) -
            side;
        const double f1 = off_side(
            roll,
            1,
            c,
            n[1]
        ) -
            side;

        return {f0, f1, (c - roll.from).dot(roll.direction)};
    }

    /// Return the share of a step to take, less where steps have not settled.
    static double damping(int step) {

        if (step >= 20)
            return 0.5;

        return 1.0;
    }

    /// Return the centre of the closest ball that damped steps find square to a direction.
    Point roll_ball(const Roll& roll, std::array<Vector, 2>& n) {

        const double r = in.r;
        Point c = roll.from;
        Point best = roll.from;
        double least = UNSET;
        double worst = UNSET;

        for (int i = 0; i < 60 && worst > 1e-14 * r; ++i) {
            const std::array<double, 3> f = roll_gaps(roll, c, n);
            worst = largest(f);

            if (worst < least) {
                least = worst;
                best = c;
            }

            if (worst <= 1e-14 * r)
                break;

            const BallStep step(n[0], n[1], roll.direction);
            const bool flat = std::abs(step.det) <= 1e-12;

            if (flat && roll.changing == WITHIN && n[0].dot(n[1]) > 1.0 - 1e-8)
                return smooth_ball(
                    roll.k,
                    roll.from,
                    n[0],
                    n[1]
                );

            brep_edge_frame::require(std::abs(step.det) > 1e-12, NO_BALL);
            c = c - step.undo(f, damping(i));
        }

        brep_edge_frame::require(least < std::max(1e-6 * r, 10.0 * loose), NO_BALL);
        roll_gaps(roll, best, n);

        return best;
    }

    /// Return the centre of the ball square to a direction, and its normals.
    Point solve_ball(
        size_t k,
        const Point& from,
        const Vector& direction,
        Vector& n0,
        Vector& n1
    ) {

        Point c;

        if (solve_on_faces(
            k,
            from,
            direction,
            c,
            n0,
            n1
        ))
            return c;

        std::array<Vector, 2> n;
        c = roll_ball({k, WITHIN, from, direction}, n);
        n0 = n[0];
        n1 = n[1];

        return c;
    }

    /// Return whether a face at a vertex turns away from both sides of a station.
    bool turned_face_at(int vertex, const brep_edge_frame::Station& st) const {

        const Point x = in.solid.m_vertices[vertex].point;

        for (int f = 0; f < in.solid.face_count(); ++f) {
            if (!face_meets_vertex(in.solid, f, vertex))
                continue;

            const Vector n = outward_at(in.solid, f, x);

            if (n.dot(st.n[0]) < 1.0 - 1e-2 && n.dot(st.n[1]) < 1.0 - 1e-2)
                return true;
        }

        return false;
    }

    /// Return whether a curve starts at a point rather than ends there.
    static bool starts_at(const Curve& c, const Point& x) {

        const std::pair<double, double> t_range = c.domain();
        const double t0 = t_range.first;
        const double t1 = t_range.second;

        return c.point_at(t0).distance(x) <= c.point_at(t1).distance(x);
    }

    /// Return whether an edge goes on from a vertex as an end of the chain does.
    bool continues(
        int e,
        const Point& x,
        const Vector& direction,
        const brep_edge_frame::Station& end
    ) const {

        const brep_edge_frame::Spine other = recognized_spine(in.solid, e);
        const std::pair<double, double> t_range = other.curve.domain();
        const double t0 = t_range.first;
        const double t1 = t_range.second;
        const bool starting = starts_at(other.curve, x);
        double t;

        if (starting)
            t = t0;
        else
            t = t1;

        const brep_edge_frame::Station st = brep_edge_frame::station(other, t);

        if (st.n[0].dot(st.n[1]) > 1.0 - 1e-2)
            return false;

        const Vector onward = st.t * sign_of(starting);

        if (onward.dot(direction) < 1.0 - 1e-3)
            return false;

        const bool straight = alike(st.n[0], end.n[0], 1e-3) && alike(st.n[1], end.n[1], 1e-3);

        return straight || (alike(st.n[0], end.n[1], 1e-3) && alike(st.n[1], end.n[0], 1e-3));
    }

    /// Return the station at an end of an edge.
    const brep_edge_frame::Station& station_at(size_t k, bool at_last) const {

        if (at_last)
            return last[k];

        return first[k];
    }

    /// Return whether an edge that is not rounded goes on smoothly from an end of the chain.
    bool goes_on(size_t k, bool at_last) const {

        const brep_edge_frame::Station& end = station_at(k, at_last);
        int vertex;

        if (at_last)
            vertex = chain.last;
        else
            vertex = chain.vertices[0];

        if (end.n[0].dot(end.n[1]) > 1.0 - 1e-2 || turned_face_at(vertex, end))
            return false;

        const Point x = in.solid.m_vertices[vertex].point;
        const Vector direction = end.t * sign_of(!starts_at(spines[k].curve, x));

        for (int e = 0; e < in.solid.edge_count(); ++e) {
            const BRepEdge& edge = in.solid.m_edges[e];

            if (in.picked.count(e) || edge.degenerated || in.beside[e][2] != 2 ||
                !ends_at(edge, vertex))
                continue;

            if (continues(
                e,
                x,
                direction,
                end
            ))
                return true;
        }

        return false;
    }

    /// Find the ball at an open end of the chain.
    void solve_open_end(size_t k, bool at_last) {

        const brep_edge_frame::Station& st = station_at(k, at_last);
        int vertex;

        if (at_last)
            vertex = chain.last;
        else
            vertex = chain.vertices[0];

        const Point x = in.solid.m_vertices[vertex].point;
        Point centre;
        brep_blend::Cross section;

        if (st.n[0].dot(st.n[1]) > 1.0 - 1e-2) {
            centre = x + (st.n[0] + st.n[1]).normalized() * side;
            section = {x, x, x, x, 1.0};
        } else {
            Vector n0;
            Vector n1;
            centre = solve_ball(
                k,
                tangent_centre(x, st.n, side),
                along(k, st),
                n0,
                n1
            );
            section = cross_from_ball(
                centre,
                n0,
                n1,
                in.r,
                side
            );
        }

        if (at_last) {
            centre_last[k] = centre;
            cross_last[k] = section;
        } else {
            centre_first[k] = centre;
            cross_first[k] = section;
        }
    }

    /// Give the round before a joint and the one after it one section.
    void join(size_t k, const Point& centre, const brep_blend::Cross& section) {

        const size_t prev = before(k);
        centre_last[prev] = centre;
        centre_first[k] = centre;
        cross_last[prev] = section;
        cross_first[k] = section;
    }

    /// Return whether two edges run on smoothly at a joint with both faces.
    bool is_smooth(size_t k, double slack) const {

        const size_t prev = before(k);
        const double turn = along(prev, last[prev]).dot(along(k, first[k]));

        return turn >= 1.0 - slack && alike(last[prev].n[0], first[k].n[0], slack) &&
            alike(last[prev].n[1], first[k].n[1], slack);
    }

    /// Find the edge between the faces of one side at a joint, -1 where there is none.
    int seam_at(size_t k, int changing) const {

        const size_t prev = before(k);
        const int a = spines[prev].face[changing];
        const int b = spines[k].face[changing];

        for (int e = 0; e < in.solid.edge_count(); ++e) {
            const BRepEdge& edge = in.solid.m_edges[e];

            if (edge.degenerated || e == edge_at(prev) || e == edge_at(k) ||
                !ends_at(edge, chain.vertices[k]))
                continue;

            const std::array<int, 3>& faces = in.beside[e];

            if (faces[2] == 2 &&
                ((faces[0] == a && faces[1] == b) || (faces[1] == a && faces[0] == b)))
                return e;
        }

        return -1;
    }

    /// Return the ball that touches the seam at a parameter as a face's side does.
    SeamBall ball_on_side(size_t k, const SeamJoint& joint, double u) {

        const int changing = joint.changing;
        SeamBall b;
        b.parameter = u;
        const Point p = joint.seam.point_at(u);
        const double d = off(
            spines[k],
            changing,
            p,
            p,
            b.changing
        );
        b.centre = p - b.changing * d + b.changing * side;
        b.gap = off_chain(
            k,
            1 - changing,
            b.centre,
            p,
            b.opposite
        ) -
            side;

        return b;
    }

    /// Return whether a ball at a joint touches the other side's face within the seam's bounds.
    bool settled(const SeamJoint& joint, double gap, double u) const {

        const double slack = 10.0 * joint.tolerance;

        if (std::abs(gap) > std::max(1e-9 * in.r, joint.tolerance))
            return false;

        return !(u < joint.range.first - slack || u > joint.range.second + slack);
    }

    /// Find where the ball on one side of a mitered joint reaches the seam, false where none does.
    bool solve_side(size_t k, const SeamJoint& joint, SeamBall& b) {

        double u = joint.start;

        for (int i = 0; i < 40; ++i) {
            b = ball_on_side(k, joint, u);

            if (std::abs(b.gap) <= 1e-13 * in.r)
                break;

            const std::pair<double, double> step = difference_step(joint.seam, u, joint.range);

            if (step.second - step.first <= 1e-15)
                return false;

            const double after = ball_on_side(k, joint, step.second).gap;
            const double prior = ball_on_side(k, joint, step.first).gap;
            const double slope = (after - prior) / (step.second - step.first);

            if (std::abs(slope) <= 1e-12)
                return false;

            u -= b.gap / slope;
        }

        b.parameter = u;

        return settled(joint, b.gap, u);
    }

    /// Return how far two rounds run on past a miter until their sides opposite it meet.
    double miter_extension(size_t k, int changing) const {

        const size_t prev = before(k);
        Point a = cross_last[prev].p;
        Point b = cross_first[k].p;

        if (changing == 0) {
            a = cross_last[prev].q;
            b = cross_first[k].q;
        }

        const Vector ta = along(prev, last[prev]).normalized();
        const Vector tb = (along(k, first[k]) * -1.0).normalized();
        const Vector between = b - a;
        const double cosine = ta.dot(tb);
        const double sine = 1.0 - cosine * cosine;

        if (sine <= 1e-4)
            return 0.0;

        const double sa = (between.dot(ta) - cosine * between.dot(tb)) / sine;
        const double sb = (cosine * between.dot(ta) - between.dot(tb)) / sine;

        return std::min(4.0 * in.r, std::max({0.0, sa, sb}));
    }

    /// Join two rounds at a corner by a turn or a miter about the seam, false where neither fits.
    bool join_corner(size_t k, const SeamJoint& joint) {

        const size_t prev = before(k);
        const int changing = joint.changing;
        const Vector& a = last[prev].n[changing];
        const Vector& b = first[k].n[changing];
        const double corner = along(prev, last[prev]).dot(b) * side;

        if (std::abs(corner) <= 1e-6 || a.dot(b) < -0.5)
            return false;

        SeamBall from;
        SeamBall to;

        if (!solve_side(prev, joint, from) || !solve_side(k, joint, to))
            return false;

        centre_last[prev] = from.centre;
        centre_first[k] = to.centre;
        cross_last[prev] = cross_from_sides(
            from,
            changing,
            in.r,
            side
        );
        cross_first[k] = cross_from_sides(
            to,
            changing,
            in.r,
            side
        );

        if (corner > 1e-6 && a.dot(b) > 0.85)
            pivots[k] = {
                true,
                changing,
                joint.seam,
                joint.range,
                from.parameter,
                to.parameter,
                from.changing,
                to.changing
            };
        else
            miters[k] = {true, corner > 1e-6, changing, miter_extension(k, changing)};

        return true;
    }

    /// Find the ball at a parameter of a smooth seam, false where the faces part there.
    bool ball_on_seam(
        size_t k,
        const SeamJoint& joint,
        double u,
        SeamBall& b
    ) {

        const int changing = joint.changing;
        const Point p = joint.seam.point_at(u);
        Vector na;
        Vector nb;
        const double da = off_chain(
            before(k),
            changing,
            p,
            p,
            na
        );
        const double db = off_chain(
            k,
            changing,
            p,
            p,
            nb
        );

        if (na.dot(nb) < 1.0 - 1e-3)
            return false;

        b.parameter = u;
        b.changing = (na + nb).normalized();
        b.centre = p - (na * da + nb * db) * 0.5 + b.changing * side;
        b.gap = off_chain(
            k,
            1 - changing,
            b.centre,
            p,
            b.opposite
        ) -
            side;

        return true;
    }

    /// Return whether a ball touches both faces before a joint and both after it.
    bool touches_all(size_t k, const Point& centre, double tolerance) {

        const Point x = in.solid.m_vertices[chain.vertices[k]].point;
        Vector n;

        for (size_t at : {before(k), k})
            for (int slot = 0; slot < 2; ++slot)
                if (std::abs(
                    off_chain(
                        at,
                        slot,
                        centre,
                        x,
                        n
                    ) -
                        side
                ) > tolerance)
                    return false;

        return true;
    }

    /// Find the ball that touches a smooth seam and the other side, false where there is none.
    bool find_seam_ball(size_t k, const SeamJoint& joint, SeamBall& b) {

        double u = joint.start;

        for (int i = 0; i < 40; ++i) {
            if (!ball_on_seam(
                k,
                joint,
                u,
                b
            ))
                return false;

            if (std::abs(b.gap) <= 1e-13 * in.r)
                break;

            const std::pair<double, double> step = difference_step(joint.seam, u, joint.range);
            const double width = step.second - step.first;
            SeamBall after;
            SeamBall prior;

            if (width <= 1e-15 ||
                !ball_on_seam(
                    k,
                    joint,
                    step.second,
                    after
                ) ||
                !ball_on_seam(
                    k,
                    joint,
                    step.first,
                    prior
                ))
                return false;

            const double slope = (after.gap - prior.gap) / width;

            if (std::abs(slope) <= 1e-12)
                return false;

            u -= b.gap / slope;
        }

        return settled(joint, b.gap, u);
    }

    /// Join two rounds whose faces go on smoothly, or both change, false where they turn.
    bool join_edges(size_t k, const Point& x, double slack) {

        if (!is_smooth(k, slack))
            return false;

        Vector n0;
        Vector n1;
        const Point centre = solve_ball(
            k,
            tangent_centre(x, first[k].n, side),
            along(k, first[k]),
            n0,
            n1
        );
        join(
            k,
            centre,
            cross_from_ball(
                centre,
                n0,
                n1,
                in.r,
                side
            )
        );

        return true;
    }

    /// Return the seam a contact passes where an edge starts.
    SeamJoint seam_joint(size_t k, int changing, int e) const {

        const BRepVertex& vertex = in.solid.m_vertices[chain.vertices[k]];
        SeamJoint joint;
        joint.changing = changing;
        joint.seam = in.solid.edge_curve(e);
        joint.range = joint.seam.domain();
        joint.start = joint.range.second;

        if (starts_at(joint.seam, vertex.point))
            joint.start = joint.range.first;

        const double held = in.solid.m_edges[e].tolerance;
        joint.tolerance = std::max({1e-7 * in.r, 2.0 * in.tol, 2.0 * vertex.tolerance, 2.0 * held});

        return joint;
    }

    /// Find the balls at the joint where an edge starts, false where the rounds do not meet.
    bool solve_joint(size_t k) {

        const size_t prev = before(k);
        const Point x = in.solid.m_vertices[chain.vertices[k]].point;
        const bool first_changes = spines[prev].face[0] != spines[k].face[0];
        const bool second_changes = spines[prev].face[1] != spines[k].face[1];

        if (first_changes == second_changes) {
            double slack;

            if (first_changes)
                slack = 1e-3;
            else
                slack = 1e-4;

            return join_edges(k, x, slack);
        }

        int changing;

        if (first_changes)
            changing = 0;
        else
            changing = 1;

        if (!alike(last[prev].n[1 - changing], first[k].n[1 - changing]))
            return false;

        const int e = seam_at(k, changing);

        if (e < 0)
            return false;

        const SeamJoint joint = seam_joint(k, changing, e);

        if (!is_smooth(k, 1e-4))
            return join_corner(k, joint);

        SeamBall b;

        if (!find_seam_ball(k, joint, b) || !touches_all(k, b.centre, joint.tolerance))
            return false;

        join(
            k,
            b.centre,
            cross_from_sides(
                b,
                changing,
                in.r,
                side
            )
        );

        return true;
    }

    /// Find the balls at the ends and joints, false where a chain goes on past a rejected end.
    bool solve_joints(bool reject_uncapped) {

        pivots.resize(m);
        miters.resize(m);
        centre_first.resize(m);
        centre_last.resize(m);
        cross_first.resize(m);
        cross_last.resize(m);
        size_t from = 0;

        if (!chain.closed) {
            if (reject_uncapped && (goes_on(0, false) || goes_on(m - 1, true)))
                return false;

            solve_open_end(0, false);
            solve_open_end(m - 1, true);
            from = 1;
        }

        for (size_t k = from; k < m; ++k)
            if (!solve_joint(k))
                return false;

        return true;
    }

    /// Return the side whose contact moves along an edge while the ball stands still, else -1.
    int pole_side(size_t k) const {

        const double still = 100.0 * loose;

        if (!(centre_first[k].distance(centre_last[k]) <= still))
            return -1;

        const double dp = cross_first[k].p.distance(cross_last[k].p);
        const double dq = cross_first[k].q.distance(cross_last[k].q);

        if ((dp <= still) == (dq <= still))
            return -1;

        if (dp > dq)
            return 0;

        return 1;
    }

    /// Return points on the path of the ball's centre along an edge at even parameters.
    std::vector<Point> centre_points(size_t k, int count) {

        std::vector<Point> seeds(count + 1);

        for (int j = 0; j <= count; ++j) {
            const double t = starts[k] + (stops[k] - starts[k]) * (static_cast<double>(j) / count);
            const brep_edge_frame::Station st = brep_edge_frame::station(spines[k], t);
            seeds[j] = tangent_centre(st.e, st.n, side);
        }

        const Vector d0 = centre_first[k] - seeds[0];
        const Vector d1 = centre_last[k] - seeds[count];

        for (int j = 0; j <= count; ++j) {
            const double u = static_cast<double>(j) / count;
            seeds[j] = seeds[j] + d0 * (1.0 - u) + d1 * u;
        }

        seeds[0] = centre_first[k];
        seeds[count] = centre_last[k];
        std::vector<Point> points = seeds;

        for (int j = 1; j < count; ++j) {
            const Vector direction = (seeds[j + 1] - seeds[j - 1]).normalized();
            Vector n0;
            Vector n1;
            points[j] = solve_ball(
                k,
                seeds[j],
                direction,
                n0,
                n1
            );
        }

        return points;
    }

    /// Return the cubic through the ends of points at even parameters, by least squares between.
    static NurbsCurve cubic_through(const std::vector<Point>& points) {

        const int count = static_cast<int>(points.size()) - 1;
        const Point& a = points[0];
        const Point& b = points[count];
        double a11 = 0.0;
        double a12 = 0.0;
        double a22 = 0.0;
        Vector rhs1(0, 0, 0);
        Vector rhs2(0, 0, 0);

        for (int j = 1; j < count; ++j) {
            const Point& p = points[j];
            const double t = static_cast<double>(j) / count;
            const double s = 1.0 - t;
            const double b0 = s * s * s;
            const double b1 = 3.0 * s * s * t;
            const double b2 = 3.0 * s * t * t;
            const double b3 = t * t * t;
            const Vector rest = Vector(p[0], p[1], p[2]) - Vector(a[0], a[1], a[2]) * b0 -
                Vector(b[0], b[1], b[2]) * b3;
            a11 += b1 * b1;
            a12 += b1 * b2;
            a22 += b2 * b2;
            rhs1 += rest * b1;
            rhs2 += rest * b2;
        }

        const double det = a11 * a22 - a12 * a12;
        const Vector v1 = (rhs1 * a22 - rhs2 * a12) * (1.0 / det);
        const Vector v2 = (rhs2 * a11 - rhs1 * a12) * (1.0 / det);

        return NurbsCurve::create(
            false,
            3,
            {a, Point(v1[0], v1[1], v1[2]), Point(v2[0], v2[1], v2[2]), b}
        );
    }

    /// Find the path of the ball's centre along every edge, false where one is not valid.
    bool find_guides() {

        guides.resize(m);
        poles.assign(m, -1);

        for (size_t k = 0; k < m; ++k) {
            poles[k] = pole_side(k);

            if (poles[k] >= 0)
                continue;

            guides[k] = cubic_through(centre_points(k, 8));
            guides[k].set_domain(0.0, 1.0);

            if (!guides[k].is_valid())
                return false;
        }

        return true;
    }

    /// Return the contact of a section on a side.
    static const Point& contact_of(const brep_blend::Cross& x, int slot) {

        if (slot == 0)
            return x.p;

        return x.q;
    }

    /// Return the section where the ball stands still and one contact moves round it.
    brep_blend::Cross pole_section(size_t k, double u) const {

        const int moving = poles[k];
        const Point centre = centre_first[k] + (centre_last[k] - centre_first[k]) * u;
        const double inverse = 1.0 / side;
        const Vector still = ((centre - contact_of(cross_first[k], 1 - moving)) * inverse)
            .normalized();
        const Vector a = ((centre_first[k] - contact_of(cross_first[k], moving)) * inverse)
            .normalized();
        const Vector b = ((centre_last[k] - contact_of(cross_last[k], moving)) * inverse)
            .normalized();
        const double angle = std::acos(std::clamp(a.dot(b), -1.0, 1.0));
        double wa = 1.0 - u;
        double wb = u;

        if (angle > 1e-8) {
            wa = std::sin((1.0 - u) * angle) / std::sin(angle);
            wb = std::sin(u * angle) / std::sin(angle);
        }

        const Vector n = (a * wa + b * wb).normalized();

        if (moving == 0)
            return cross_from_ball(
                centre,
                n,
                still,
                in.r,
                side
            );

        return cross_from_ball(
            centre,
            still,
            n,
            in.r,
            side
        );
    }

    /// Return the section along an edge at a parameter from 0 to 1.
    brep_blend::Cross section(size_t k, double u) {

        if (u <= 1e-15)
            return cross_first[k];

        if (u >= 1.0 - 1e-15)
            return cross_last[k];

        if (poles[k] >= 0)
            return pole_section(k, u);

        const std::vector<Vector> path = guides[k].evaluate(u, 1);
        const Point from(path[0][0], path[0][1], path[0][2]);
        Vector n0;
        Vector n1;
        const Point centre = solve_ball(
            k,
            from,
            path[1].normalized(),
            n0,
            n1
        );

        return cross_from_ball(
            centre,
            n0,
            n1,
            in.r,
            side
        );
    }

    /// Return the ball that touches a pivot's seam at a parameter, square to it near a direction.
    SeamBall ball_about(size_t k, const Vector& toward, double u) {

        const Pivot& pivot = pivots[k];
        const std::vector<Vector> at = pivot.seam.evaluate(u, 1);
        const Point p(at[0][0], at[0][1], at[0][2]);
        const Vector tangent = at[1].normalized();
        SeamBall b;
        b.parameter = u;
        b.changing = (toward - tangent * toward.dot(tangent)).normalized();
        b.centre = p + b.changing * side;
        b.gap = off_chain(
            k,
            1 - pivot.changing,
            b.centre,
            p,
            b.opposite
        ) -
            side;

        return b;
    }

    /// Return the section of a turn about a seam at a parameter from 0 to 1.
    brep_blend::Cross pivot_section(size_t k, double w) {

        if (w <= 1e-15)
            return cross_last[before(k)];

        if (w >= 1.0 - 1e-15)
            return cross_first[k];

        const Pivot& pivot = pivots[k];
        const Vector toward = pivot.normal_from * (1.0 - w) + pivot.normal_to * w;
        double u = pivot.from * (1.0 - w) + pivot.to * w;
        SeamBall b;

        for (int i = 0; i < 30; ++i) {
            b = ball_about(k, toward, u);

            if (std::abs(b.gap) <= 1e-13 * in.r)
                break;

            const std::pair<double, double> step = difference_step(pivot.seam, u, pivot.range);
            const double after = ball_about(k, toward, step.second).gap;
            const double prior = ball_about(k, toward, step.first).gap;
            const double slope = (after - prior) / std::max(1e-15, step.second - step.first);

            if (std::abs(slope) <= 1e-12)
                break;

            u -= b.gap / slope;
        }

        return cross_from_sides(
            b,
            pivot.changing,
            in.r,
            side
        );
    }

    /// Return where the wedge's free side may lie.
    brep_classify::State harmless() const {

        if (convex)
            return brep_classify::State::Outside;

        return brep_classify::State::Inside;
    }

    /// Return whether a point lies where the wedge does no harm.
    bool is_harmless(const Point& p, double tolerance) const {
        return brep_classify::point(in.classified, p, tolerance) == harmless();
    }

    /// Return whether a contact lies on its side's face, on one over a smooth seam or on the solid.
    bool contact_holds(size_t k, int slot, const Point& p) const {

        const int face = spines[k].face[slot];

        if (foot_on_face(face, p))
            return true;

        const auto it = smooth.find(face);

        if (it != smooth.end())
            for (const brep_edge_frame::Spine& other : it->second)
                if (near_box(other.face[0], p, bound) && foot_on_face(other.face[0], p))
                    return true;

        return brep_classify::point(in.classified, p, bound) == brep_classify::State::Boundary;
    }

    /// Check the contacts along every edge and collect the middle sections, false where one is off.
    bool check_contacts(std::vector<brep_blend::Cross>& middles) {

        for (size_t k = 0; k < m; ++k)
            for (double u : {0.15, 0.5, 0.85}) {
                const brep_blend::Cross x = section(k, u);

                if (u == 0.5)
                    middles.push_back(x);

                if (!contact_holds(k, 0, x.p) || !contact_holds(k, 1, x.q))
                    return false;
            }

        return true;
    }

    /// Return whether the wedge has room for its apex at a reach, false where no section tells.
    bool apex_fits(const std::vector<brep_blend::Cross>& sections, double reach) const {

        bool any = false;

        for (const brep_blend::Cross& x : sections) {
            const Point middle = x.p + (x.q - x.p) * 0.5;

            if (x.p.distance(x.q) <= 10.0 * loose || x.w.distance(middle) * reach <= 4.0 * loose)
                continue;

            any = true;

            if (!is_harmless(apex_of(x, reach), loose))
                return false;
        }

        return any;
    }

    /// Find how far beyond the rounds the wedges' apex lies, false where there is no room.
    bool find_apex() {

        std::vector<brep_blend::Cross> sections;

        if (!check_contacts(sections))
            return false;

        sections.insert(sections.end(), cross_first.begin(), cross_first.end());

        for (double reach : {0.5, 1.0, 0.25, 2.0, 0.15, 0.1, 0.05})
            if (apex_fits(sections, reach)) {
                beyond = reach;

                return true;
            }

        return false;
    }

    /// Return the section of an edge run on past its ends, one side or both on the longer faces.
    brep_blend::Cross extended_section(size_t k, double u, int changing) {

        if (u >= 0.0 && u <= 1.0)
            return section(k, u);

        brep_edge_frame::require(poles[k] < 0, "Cannot extend pole segment");
        double end = 1.0;
        double past = u - 1.0;
        Point from = centre_last[k];

        if (u < 0.0) {
            end = 0.0;
            past = u;
            from = centre_first[k];
        }

        const Vector velocity = guides[k].evaluate(end, 1)[1];
        from = from + velocity * past;
        const Vector direction = velocity.normalized();
        std::array<Vector, 2> n;
        const Point centre = roll_ball({k, changing, from, direction}, n);

        return cross_from_ball(
            centre,
            n[0],
            n[1],
            in.r,
            side
        );
    }

    /// Return whether the contact at a parameter lies strictly inside a face.
    bool contact_inside(
        size_t k,
        int slot,
        int face,
        double u
    ) {

        const brep_blend::Cross x = section(k, u);
        const std::pair<double, double> fuv = classified_surface(face).closest_parameters(
            contact_of(x, slot)
        );
        const double fu = fuv.first;
        const double fv = fuv.second;
        const brep_classify::State state = brep_classify::face_uv(
            in.classified,
            face,
            Point(fu, fv, 0.0),
            1e-12
        );

        return state == brep_classify::State::Inside;
    }

    /// Return the parameter where a contact passes from one face to another.
    double seam_crossing(
        size_t k,
        int slot,
        double ua,
        double ub,
        int from,
        int to
    ) {

        const bool leaving = from >= 0;
        int face;

        if (leaving)
            face = from;
        else
            face = to;

        double a = ua;
        double b = ub;

        if (contact_inside(
            k,
            slot,
            face,
            a
        ) != leaving)
            a = std::max(0.0, ua - (ub - ua));

        for (int i = 0; i < 48 && b - a > 1e-13; ++i) {
            const double mid = 0.5 * (a + b);

            if (contact_inside(
                k,
                slot,
                face,
                mid
            ) == leaving)
                a = mid;
            else
                b = mid;
        }

        return 0.5 * (a + b);
    }

    /// Return the faces under the contacts of a section.
    std::array<int, 2> contacts_at(size_t k, double u) {

        section(k, u);

        return contact;
    }

    /// Return the parameters in order where a contact passes from one face to another.
    std::vector<double> seam_crossings(size_t k, double ua, double ub) {

        constexpr int count = 32;
        std::vector<double> cuts;
        const double low = std::max(ua, 0.0);
        const double high = std::min(ub, 1.0);

        if (poles[k] >= 0)
            return cuts;

        std::array<double, count + 1> at;

        for (int i = 0; i <= count; ++i)
            at[i] = std::clamp(low + (high - low) * i / count, low + 1e-9, high - 1e-9);

        std::array<int, 2> prev = contacts_at(k, at[0]);

        for (int i = 1; i <= count && high > low; ++i) {
            const std::array<int, 2> next = contacts_at(k, at[i]);

            for (int slot = 0; slot < 2; ++slot)
                if (next[slot] != prev[slot])
                    cuts.push_back(seam_crossing(
                        k,
                        slot,
                        at[i - 1],
                        at[i],
                        prev[slot],
                        next[slot]
                    ));

            prev = next;
        }

        std::sort(cuts.begin(), cuts.end());

        return cuts;
    }
};

/// Section of a chain's round along one edge, run on past its ends where asked.
struct SectionAt {
    ChainBlend& blend; // Chain it belongs to.
    size_t k; // Place of the edge in it.
    int before; // Side that changes before the start, -1 for both.
    int after; // Side that changes past the end, -1 for both.

    /// Return the section at a parameter.
    brep_blend::Cross operator()(double u) const {

        if (u < 0.0)
            return blend.extended_section(k, u, before);

        if (u > 1.0)
            return blend.extended_section(k, u, after);

        return blend.section(k, u);
    }
};

/// Section of a chain's round as it turns about a seam.
struct PivotAt {
    ChainBlend& blend; // Chain it belongs to.
    size_t k; // Edge the turn leads into.

    /// Return the section at a parameter.
    brep_blend::Cross operator()(double w) const {
        return blend.pivot_section(k, w);
    }
};

/// A part of a chain between two miters or ends.
struct SubChain {
    size_t first = 0; // Its first edge.
    size_t last = 0; // Its last edge.
    Miter low{}; // Miter at its start.
    Miter high{}; // Miter at its end.
    size_t split_high = 0; // Edge that starts at the miter at its end.
};

/// Append the sheets along one edge of a chain, cut where a contact passes from face to face.
bool append_edge(
    const SectionAt& section,
    double ua,
    double ub,
    std::vector<BRep>& sheets
) {

    ChainBlend& blend = section.blend;
    const std::function<brep_blend::Cross(double)> cross = section;
    const double tol = blend.in.tol;
    const double least = 1e-4 * (ub - ua);
    blend.strayed = false;
    double from = ua;

    for (double cut : blend.seam_crossings(section.k, ua, ub)) {
        if (cut - from < least || ub - cut < least)
            continue;

        if (!append_wedge_segment(
            cross,
            from,
            cut,
            blend.beyond,
            tol,
            sheets,
            0,
            &blend.strayed
        ))
            return false;

        from = cut;
    }

    return append_wedge_segment(
        cross,
        from,
        ub,
        blend.beyond,
        tol,
        sheets,
        0,
        &blend.strayed
    );
}

/// Append the sheets of the turn about a seam where an edge starts, if there is one.
bool append_pivot(ChainBlend& blend, size_t k, std::vector<BRep>& sheets) {

    if (!blend.pivots[k].active)
        return true;

    return append_wedge_segment(
        PivotAt{blend, k},
        0.0,
        1.0,
        blend.beyond,
        blend.in.tol,
        sheets
    );
}

/// The wedge of a part of a chain, run on past its ends clear of the solid.
struct SubChainWedge {
    ChainBlend& blend; // Chain it belongs to.
    const SubChain& part; // Its edges.
    double low = 0.0; // Parameter of the first edge it starts at.
    double high = 1.0; // Parameter of the last edge it ends at.
    std::array<bool, 2> open{false, false}; // Whether a face goes on past each end.
    std::array<brep_blend::Cross, 2> ends{}; // Sections at both ends.
    std::vector<BRep> clippers{}; // Slabs that cut it off at a face.

    /// Return the edge at an end.
    size_t edge(bool at_high) const {

        if (at_high)
            return part.last;

        return part.first;
    }

    /// Set the parameter of an end.
    void set_end(bool at_high, double u) {
        if (at_high)
            high = u;
        else
            low = u;
    }

    /// Return the section at an end of the chain's edges.
    const brep_blend::Cross& base(bool at_high) const {

        if (at_high)
            return blend.cross_last[part.last];

        return blend.cross_first[part.first];
    }

    /// Return the parameter a distance past an end, no more than a number of edges on.
    double past(bool at_high, double distance, double most) const {

        double end;

        if (at_high)
            end = 1.0;
        else
            end = 0.0;

        const Vector velocity = blend.guides[edge(at_high)].evaluate(end, 1)[1];
        const double step = std::min(most, distance / std::max(1e-6, velocity.magnitude()));

        if (at_high)
            return 1.0 + step;

        return -step;
    }

    /// Return whether the round can run on to a parameter.
    bool runs_to(size_t k, double u, int changing) const {
        try {
            blend.extended_section(k, u, changing);

            return true;
        } catch (const std::exception&) {
            return false;
        }
    }

    /// Return whether a round runs on to a parameter clear of the solid on the side that changes.
    bool side_clears(size_t k, double u, int changing) const {
        try {
            const brep_blend::Cross x = blend.extended_section(k, u, changing);

            return blend.is_harmless(blend.contact_of(x, changing), blend.in.tol) &&
                blend.is_harmless(apex_of(x, blend.beyond), blend.loose);
        } catch (const std::exception&) {
            return false;
        }
    }

    /// Return whether a round runs on to a parameter clear of the solid all over.
    bool section_clears(size_t k, double u) const {
        try {
            const brep_blend::Cross x = blend.extended_section(k, u, -1);
            const Point middle = x.p + (x.q - x.p) * 0.5;
            const Point top = middle + (x.w - middle) * (x.weight / (1.0 + x.weight));

            for (const Point& p : {x.p, x.q, top})
                if (!blend.is_harmless(p, blend.in.tol))
                    return false;

            return blend.is_harmless(apex_of(x, blend.beyond), blend.loose);
        } catch (const std::exception&) {
            return false;
        }
    }

    /// Run a mitered end on until it passes the other round, false where it cannot.
    bool resolve_miter(bool at_high, const Miter& miter) {

        const size_t k = edge(at_high);
        const double r = blend.in.r;

        if (miter.reentrant) {
            for (double pad : {0.35 * r, 0.25 * r, 0.15 * r, 0.08 * r}) {
                const double u = past(at_high, miter.extension + pad, 5.0);

                if (runs_to(k, u, miter.changing)) {
                    set_end(at_high, u);

                    return true;
                }
            }

            return false;
        }

        std::vector<double> distances{miter.extension};

        if (miter.extension > 0.0)
            distances.push_back(0.0);

        for (double distance : distances)
            for (double pad : {0.25 * r, 0.15 * r, 0.08 * r, 0.03 * r}) {
                const double u = past(at_high, distance + pad, 5.0);

                if (side_clears(k, u, miter.changing)) {
                    set_end(at_high, u);

                    return true;
                }
            }

        return false;
    }

    /// Return whether both contacts of an end lie on edges of their faces.
    bool on_rims(bool at_high) const {

        const size_t k = edge(at_high);
        const brep_blend::Cross& x = base(at_high);
        const std::array<int, 2>& face = blend.spines[k].face;
        const BRep& solid = blend.in.solid;
        const int e = blend.edge_at(k);

        return on_face_rim(
            solid,
            face[0],
            e,
            x.p,
            blend.in.tol
        ) &&
            on_face_rim(
                solid,
                face[1],
                e,
                x.q,
                blend.in.tol
            );
    }

    /// Return the face across an end of the chain, -1 where there is none.
    int face_across(bool at_high, int vertex) const {

        const size_t k = edge(at_high);
        const BRep& solid = blend.in.solid;
        Vector tangent;

        if (at_high)
            tangent = blend.last[k].t;
        else
            tangent = blend.first[k].t;

        const Vector out = tangent * sign_of(blend.chain.forward[k] == at_high);
        const Point x = solid.m_vertices[vertex].point;
        int found = -1;
        double most = 0.15;

        for (int f = 0; f < solid.face_count(); ++f) {
            if (f == blend.spines[k].face[0] || f == blend.spines[k].face[1] ||
                !face_meets_vertex(solid, f, vertex))
                continue;

            const double along = outward_at(solid, f, x).dot(out);

            if (along > most) {
                most = along;
                found = f;
            }
        }

        return found;
    }

    /// Run an inside round on through the face across its end and cut it off there.
    bool clip_end(bool at_high) {

        const double r = blend.in.r;
        int vertex;

        if (at_high)
            vertex = blend.chain.last;
        else
            vertex = blend.chain.vertices[0];

        const int face = face_across(at_high, vertex);

        if (face < 0)
            return false;

        BRep slab;
        const Point x = blend.in.solid.m_vertices[vertex].point;

        if (!make_local_wall_slab(
            blend.in.solid,
            face,
            x,
            3.0 * r,
            true,
            blend.in.tol,
            slab
        ))
            return false;

        for (double distance : {1.2 * r, 0.8 * r, 0.5 * r, 0.3 * r, 0.15 * r, 0.08 * r, 0.04 * r}) {
            const double u = past(at_high, distance, 4.0);

            if (runs_to(edge(at_high), u, -1)) {
                set_end(at_high, u);
                clippers.push_back(std::move(slab));

                return true;
            }
        }

        return false;
    }

    /// Return the miter at an end.
    const Miter& miter_at(bool at_high) const {

        if (at_high)
            return part.high;

        return part.low;
    }

    /// Find where the wedge ends, false where it cannot be run on clear of the solid.
    bool resolve_end(bool at_high) {

        const Miter& miter = miter_at(at_high);
        const size_t k = edge(at_high);
        const double r = blend.in.r;
        const brep_blend::Cross& x = base(at_high);

        if (!miter.active && x.p.distance(x.q) <= 10.0 * blend.loose)
            return true;

        if (blend.poles[k] >= 0) {
            if (miter.active)
                return false;

            open[at_high] = !on_rims(at_high);

            return !open[at_high];
        }

        if (miter.active)
            return resolve_miter(at_high, miter);

        for (double distance :
            {0.15 * r, 0.3 * r, 0.5 * r, 0.8 * r, 1.1 * r, 1.5 * r, 2.0 * r, 2.6 * r, 3.2 * r}) {
            const double u = past(at_high, distance, 6.0);

            if (section_clears(k, u)) {
                set_end(at_high, u);

                return true;
            }
        }

        if (on_rims(at_high))
            return true;

        return !blend.convex && clip_end(at_high);
    }

    /// Append the sheets of an edge, run on past the ends of the part where it is one of them.
    bool append_run(
        size_t k,
        bool starting,
        bool ending,
        std::vector<BRep>& sheets
    ) const {

        const SectionAt section{blend, k, part.low.changing, part.high.changing};
        const double tol = blend.in.tol;
        double from = 0.0;
        double to = 1.0;

        if (starting && !part.low.reentrant)
            from = low;

        if (ending && !part.high.reentrant)
            to = high;

        if (starting && part.low.reentrant && low < -1e-9 &&
            !append_wedge_segment(
                section,
                low,
                0.0,
                blend.beyond,
                tol,
                sheets
            ))
            return false;

        if (!append_edge(
            section,
            from,
            to,
            sheets
        ))
            return false;

        if (ending && part.high.reentrant && high > 1.0 + 1e-9)
            return append_wedge_segment(
                section,
                1.0,
                high,
                blend.beyond,
                tol,
                sheets
            );

        return true;
    }

    /// Append the sheets along the edges and the turns between them.
    bool append_edges(std::vector<BRep>& sheets) const {

        const size_t count = (part.last + blend.m - part.first) % blend.m + 1;

        for (size_t i = 0; i < count; ++i) {
            const size_t k = (part.first + i) % blend.m;

            if (i > 0 && !append_pivot(blend, k, sheets))
                return false;

            if (!append_run(
                k,
                i == 0,
                i + 1 == count,
                sheets
            ))
                return false;
        }

        return true;
    }

    /// Sew the wedge, false where it cannot be built.
    bool build(BRep& wedge) {

        if (!resolve_end(false) || !resolve_end(true))
            return false;

        std::vector<BRep> sheets;

        if (!append_edges(sheets))
            return false;

        ends = {base(false), base(true)};

        if (low < 0.0)
            ends[0] = blend.extended_section(part.first, low, part.low.changing);

        if (high > 1.0)
            ends[1] = blend.extended_section(part.last, high, part.high.changing);

        for (const brep_blend::Cross& x : ends)
            append_end(
                x,
                blend.beyond,
                blend.in.tol,
                sheets
            );

        wedge = brep_sew::solid(sheets, blend.in.tol);
        hold_rails_to_faces(wedge, blend.rail_faces, blend.in.tol);

        for (const BRep& clipper : clippers)
            wedge = combined(wedge, clipper, bop::Operation::Intersection);

        return true;
    }
};

/// Return the parts of a chain between its miters.
std::vector<SubChain> sub_chains(const ChainBlend& blend, const std::vector<size_t>& splits) {

    const size_t m = blend.m;
    std::vector<SubChain> parts;

    if (blend.chain.closed) {
        for (size_t i = 0; i < splits.size(); ++i) {
            const size_t from = splits[i];
            const size_t to = splits[(i + 1) % splits.size()];
            parts.push_back({from, blend.before(to), blend.miters[from], blend.miters[to], to});
        }

        return parts;
    }

    std::vector<size_t> bounds{0};
    bounds.insert(bounds.end(), splits.begin(), splits.end());
    bounds.push_back(m);

    for (size_t i = 0; i + 1 < bounds.size(); ++i) {
        SubChain part;
        part.first = bounds[i];
        part.last = bounds[i + 1] - 1;

        if (i > 0)
            part.low = blend.miters[bounds[i]];

        if (i + 2 < bounds.size()) {
            part.high = blend.miters[bounds[i + 1]];
            part.split_high = bounds[i + 1];
        }

        parts.push_back(part);
    }

    return parts;
}

/// Run the faces at the ends of a chain's parts on past their bounds.
void lengthen_faces(ChainBlend& blend, const std::vector<SubChain>& parts) {

    blend.longer = blend.spines;
    std::set<size_t> ends;

    for (const SubChain& part : parts) {
        ends.insert(part.first);
        ends.insert(part.last);
    }

    for (size_t k : ends)
        for (Surface& surface : blend.longer[k].surface)
            if (freeform(surface))
                surface = Surface(extend_nurbs_surface(surface.nurbs(), 0.25));
}

/// Cut two wedges that meet in a reentrant miter off at one another's walls.
bool cut_miter(
    const ChainBlend& blend,
    const SubChain& a,
    const SubChain& b,
    const std::array<const BRep*, 2>& raw,
    const std::array<BRep*, 2>& cut
) {

    const BRep& solid = blend.in.solid;
    const double r = blend.in.r;
    const double tol = blend.in.tol;
    const Miter& miter = blend.miters[a.split_high];
    const Point x = solid.m_vertices[blend.chain.vertices[a.split_high]].point;
    const int wall_a = blend.spines[a.last].face[miter.changing];
    const int wall_b = blend.spines[b.first].face[miter.changing];
    const double reach = std::max(2.5 * r, miter.extension + 1.5 * r);
    BRep slab_a;
    BRep slab_b;

    if (!make_local_wall_slab(
        solid,
        wall_a,
        x,
        reach,
        blend.convex,
        tol,
        slab_a
    ) ||
        !make_local_wall_slab(
            solid,
            wall_b,
            x,
            reach,
            blend.convex,
            tol,
            slab_b
        ))
        return false;

    const BRep keep_b = combined(slab_b, *raw[1], bop::Operation::Difference);
    const BRep keep_a = combined(slab_a, *raw[0], bop::Operation::Difference);
    *cut[0] = combined(*cut[0], keep_b, bop::Operation::Difference);
    *cut[1] = combined(*cut[1], keep_a, bop::Operation::Difference);

    return true;
}

/// Append one closed wedge along a whole chain, false where it cannot be built.
bool append_ring(ChainBlend& blend, std::vector<brep_blend::Tool>& tools) {

    std::vector<BRep> sheets;

    for (size_t k = 0; k < blend.m; ++k)
        if (!append_pivot(blend, k, sheets) ||
            !append_edge(
                SectionAt{blend, k, -1, -1},
                0.0,
                1.0,
                sheets
            ))
            return false;

    BRep ring = brep_sew::solid(sheets, blend.in.tol);
    hold_rails_to_faces(ring, blend.rail_faces, blend.in.tol);
    tools.push_back({
        std::move(ring),
        blend.convex,
        {blend.cross_first[0], blend.cross_first[0]},
        {false, false}
    });

    return true;
}

/// Append the wedges of a chain, false where one cannot be built.
bool append_chain(ChainBlend& blend, std::vector<brep_blend::Tool>& tools) {

    std::vector<size_t> splits;

    for (size_t k = 0; k < blend.m; ++k)
        if (blend.miters[k].active)
            splits.push_back(k);

    if (blend.chain.closed && splits.empty())
        return append_ring(blend, tools);

    const std::vector<SubChain> parts = sub_chains(blend, splits);
    lengthen_faces(blend, parts);
    std::vector<brep_blend::Tool> wedges;

    for (const SubChain& part : parts) {
        SubChainWedge wedge{blend, part};
        BRep solid;

        if (!wedge.build(solid))
            return false;

        wedges.push_back({std::move(solid), blend.convex, wedge.ends, wedge.open});
    }

    std::vector<BRep> raw;

    for (const brep_blend::Tool& wedge : wedges)
        raw.push_back(wedge.solid);

    for (size_t i = 0; i < parts.size(); ++i) {
        size_t j;

        if (blend.chain.closed)
            j = (i + 1) % parts.size();
        else
            j = i + 1;

        if (!parts[i].high.active || !parts[i].high.reentrant || j >= parts.size())
            continue;

        if (!cut_miter(
            blend,
            parts[i],
            parts[j],
            {&raw[i], &raw[j]},
            {&wedges[i].solid, &wedges[j].solid}
        ))
            return false;
    }

    for (brep_blend::Tool& wedge : wedges)
        tools.push_back(std::move(wedge));

    return true;
}

/// Append the wedges of a chain whose rounds are still to be found, false where one is missing.
bool blend_chain(
    const ChainEdges& in,
    const Chain& chain,
    bool reject_uncapped,
    std::vector<brep_blend::Tool>& tools
) {

    ChainBlend blend{in, chain, chain.order.size()};

    if (!blend.read_spines())
        return false;

    blend.read_tolerances();
    blend.collect_faces();

    if (!blend.solve_joints(reject_uncapped) || !blend.find_guides() || !blend.find_apex())
        return false;

    return append_chain(blend, tools);
}

/// Round chains of edges by balls that roll over smooth seams and corners, false where they cannot.
bool try_g1_closed_loop(
    const BRep& solid,
    const brep_classify::Solid& classified,
    const std::vector<Edge>& edges,
    double tol,
    BRep& out,
    bool reject_uncapped = false
) {

    std::map<int, std::vector<size_t>> at;

    if (!chained_edges(
        solid,
        edges,
        tol,
        at
    ))
        return false;

    ChainEdges in{solid, classified, edges, tol, edges[0].radius};
    in.at = std::move(at);

    for (const Edge& e : edges)
        if (!in.picked.insert(e.edge).second)
            return false;

    try {
        std::vector<Chain> chains;

        if (!in.find_chains(chains))
            return false;

        in.find_faces();
        std::vector<brep_blend::Tool> tools;

        for (const Chain& chain : chains)
            if (!blend_chain(
                in,
                chain,
                reject_uncapped,
                tools
            ))
                return false;

        out = brep_blend::applied(
            solid,
            tools,
            {},
            "A rounded solid",
            tol
        );

        return true;
    } catch (const std::exception&) {
        return false;
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// Strategies
// ═══════════════════════════════════════════════════════════════════════════
/// Return whether every edge of a solid is rounded by one radius.
bool every_edge_alike(const BRep& solid, const std::vector<Edge>& edges, double tolerance) {

    const double r = edges[0].radius;

    if (static_cast<int>(edges.size()) != solid.edge_count() || !one_shell(solid) ||
        !(r > 10.0 * tolerance))
        return false;

    for (const Edge& e : edges)
        if (!(e.radius_end < 0.0 && std::abs(e.radius - r) <= 1e-12))
            return false;

    return true;
}

/// Return a solid with every face moved inward by a distance.
BRep shrunk(
    const BRep& solid,
    double r,
    bool polyhedron,
    double tolerance
) {

    if (polyhedron)
        return solid.offset_convex(-r, tolerance);

    try {
        std::map<int, double> moves;

        for (int f = 0; f < solid.face_count(); ++f)
            moves[f] = -r;

        return brep_tweak::move(solid, moves, tolerance);
    } catch (const std::exception&) {
        return solid.offset_convex(-r, tolerance);
    }
}

/// Round every edge of a convex body of flat faces by shrinking and growing it.
bool try_grown_polyhedron(
    const BRep& solid,
    const std::vector<Edge>& edges,
    double tolerance,
    BRep& out
) {

    if (!every_edge_alike(solid, edges, tolerance))
        return false;

    const double r = edges[0].radius;
    const bool polyhedron = all_planar_convex(solid, tolerance);

    try {
        const BRep inner = shrunk(
            solid,
            r,
            polyhedron,
            tolerance
        );
        const bool same = inner.face_count() == solid.face_count() &&
            inner.edge_count() == solid.edge_count() &&
            inner.vertex_count() == solid.vertex_count();

        if (!same && !(polyhedron && inner.is_solid() && inner.face_count() >= 4))
            return false;

        out = brep_near::grown_convex_polyhedron(inner, r, tolerance);

        return true;
    } catch (const std::exception&) {
        if (polyhedron)
            throw;

        return false;
    }
}

/// Round every sharp edge of a convex solid by shrinking and growing it.
bool try_grown_solid(
    const BRep& solid,
    const std::vector<Edge>& edges,
    double tolerance,
    BRep& out
) {

    double r = 0.0;

    if (!all_convex_sharp_edges_rounded(
        solid,
        edges,
        r,
        tolerance
    ))
        return false;

    const BRep inner = brep_near::offset_solid(solid, -r, tolerance);
    const bool fits = inner.is_solid() && inner.face_count() >= 2 &&
        brep_check::check(inner).valid();
    brep_edge_frame::require(fits, "No ball of the radius fits inside the solid");
    out = brep_near::offset_solid(inner, r, tolerance);
    brep_edge_frame::require(
        out.is_solid() && brep_check::check(out).valid(),
        "The rounded convex solid is not valid"
    );

    return true;
}

/// Return the wedge of one rounded edge.
brep_blend::Tool edge_wedge(
    const BRep& solid,
    const brep_classify::Solid& classified,
    const std::vector<Edge>& edges,
    size_t i,
    const brep_edge_frame::Spine& s,
    bool convex,
    double tolerance
) {

    brep_blend::Tool tool;

    if (try_open_end_capped_wedge(
        solid,
        classified,
        edges,
        i,
        s,
        convex,
        tool,
        tolerance
    ))
        return tool;

    const VaryingBallAt section{s, edges[i], s.curve.domain(), convex};

    return brep_blend::wedge(
        solid,
        s,
        edges[i].edge,
        section,
        tolerance,
        &classified
    );
}

/// Return whether an error says that a blend runs off a face.
bool runs_off_face(const std::runtime_error& err) {
    return std::string(err.what()) == "A blend runs off a face of its edge";
}

/// Throw where an edge has no radius.
void require_radius(const Edge& edge) {
    brep_edge_frame::require(edge.radius > 0.0 || edge.radius_end > 0.0, "A fillet needs a radius");
}

/// Round each edge by its own wedge and close the corners where they are all rounded.
BRep round_edges(
    const BRep& solid,
    const brep_classify::Solid& classified,
    const std::vector<Edge>& edges,
    double tolerance
) {

    std::vector<brep_blend::Tool> tools;

    for (size_t i = 0; i < edges.size(); ++i) {
        require_radius(edges[i]);
        const brep_edge_frame::Spine s = brep_edge_frame::spine(solid, edges[i].edge);
        const bool convex = convex_at(middle_station(s));

        try {
            tools.push_back(edge_wedge(
                solid,
                classified,
                edges,
                i,
                s,
                convex,
                tolerance
            ));
        } catch (const std::runtime_error& err) {
            BRep swallowed;

            if (runs_off_face(err) &&
                try_swallow_narrow_face(
                    solid,
                    classified,
                    edges,
                    i,
                    tolerance,
                    swallowed
                ))
                return swallowed;

            throw;
        }
    }

    const std::vector<std::pair<BRep, bool>> closing = corners(
        solid,
        classified,
        edges,
        tools,
        tolerance
    );

    return brep_blend::applied(
        solid,
        tools,
        closing,
        "A rounded solid",
        tolerance
    );
}

/// Round the edges by wedges, chained where their rounds do not meet in one section.
BRep fillet_by_wedges(const BRep& solid, const std::vector<Edge>& edges, double tolerance) {

    BRep freeform_solid;

    if (solid.is_nurbs())
        freeform_solid = solid;
    else
        freeform_solid = solid.as_nurbs(false);

    const brep_classify::Solid classified(freeform_solid, false);
    const bool chained = needs_g1_closed_loop(solid, edges, tolerance);
    BRep looped;

    if (chained &&
        try_g1_closed_loop(
            solid,
            classified,
            edges,
            tolerance,
            looped
        ))
        return looped;

    try {
        return round_edges(
            solid,
            classified,
            edges,
            tolerance
        );
    } catch (const std::runtime_error& err) {
        const bool unmet_end = std::string(err.what()).find("takes it on with the same section") !=
            std::string::npos;

        if (!chained &&
            try_g1_closed_loop(
                solid,
                classified,
                edges,
                tolerance,
                looped,
                unmet_end
            ))
            return looped;

        throw;
    }
}

/// Section of a conic blend as a function of the edge's parameter.
struct ConicAt {
    const brep_edge_frame::Spine& spine; // Edge with its faces.
    std::array<double, 2> distances; // Distance from the edge on each face.
    double rho; // Fullness of the conic.

    /// Return the section at a parameter.
    brep_blend::Cross operator()(double t) const {

        const brep_edge_frame::Station st = brep_edge_frame::station(spine, t);
        const Point p = brep_edge_frame::reach(
            spine.surface[0],
            st,
            0,
            distances[0]
        );
        const Point q = brep_edge_frame::reach(
            spine.surface[1],
            st,
            1,
            distances[1]
        );
        const std::pair<double, double> uv0 = spine.surface[0].closest_parameters(p);
        const double u0 = uv0.first;
        const double v0 = uv0.second;
        const std::pair<double, double> uv1 = spine.surface[1].closest_parameters(q);
        const double u1 = uv1.first;
        const double v1 = uv1.second;
        const Vector d0 = spine.surface[0].normal_at(u0, v0).cross(st.t);
        const Vector d1 = spine.surface[1].normal_at(u1, v1).cross(st.t);
        const double det = d0.cross(d1).dot(st.t);
        brep_edge_frame::require(
            std::abs(det) > 1e-12,
            "The faces of a blended edge are tangent along it"
        );
        const Point w = p + d0 * ((q - p).cross(d1).dot(st.t) / det);

        return {st.e, p, q, w, rho / (1.0 - rho)};
    }
};

}

BRep fillet(const BRep& solid, const std::vector<Edge>& edges, double tolerance) {

    brep_edge_frame::require(solid.is_solid(), "A fillet needs a solid");
    brep_edge_frame::require(!edges.empty(), "A fillet needs an edge");
    BRep grown;

    if (try_grown_polyhedron(
        solid,
        edges,
        tolerance,
        grown
    ))
        return grown;

    try {
        return fillet_square_rims(solid, edges, tolerance);
    } catch (const std::exception&) {
    }

    try {
        return fillet_by_wedges(solid, edges, tolerance);
    } catch (const std::runtime_error&) {
        if (try_grown_solid(
            solid,
            edges,
            tolerance,
            grown
        ))
            return grown;

        throw;
    }
}

BRep conic(
    const BRep& solid,
    int edge,
    double first,
    double second,
    double rho,
    int face,
    double tolerance
) {

    const bool valid = solid.is_solid() && rho > 0.0 && rho < 1.0 && first > 0.0 && second > 0.0;
    brep_edge_frame::require(
        valid,
        "A conic blend needs a solid, two distances and a fullness between 0 and 1"
    );
    const brep_edge_frame::Spine s = brep_edge_frame::spine(solid, edge, face);
    const ConicAt section{s, {first, second}, rho};
    const brep_blend::Tool tool = brep_blend::wedge(
        solid,
        s,
        edge,
        section,
        tolerance
    );

    return brep_blend::applied(
        solid,
        {tool},
        {},
        "A solid with a conic blend",
        tolerance
    );
}

}
