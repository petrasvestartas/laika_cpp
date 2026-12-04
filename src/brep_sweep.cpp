#include "brep_sweep.h"
#include "brep_make.h"
#include "brep_sew.h"
#include "primitives.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace laika_cpp::brep_sweep {
namespace {

using brep_make::Use;
constexpr BRepOrientation F = BRepOrientation::Forward, R = BRepOrientation::Reversed;
constexpr double PI = 3.14159265358979323846;

void require(bool ok, const char* why) {
    if (!ok)
        throw std::runtime_error(why);
}

/// A slide along the unit axis by a length, or a turn about the line through origin along it by an angle.
struct Motion {
    bool turn = false;
    Point origin;
    Vector axis;
    double amount = 0.0;
    bool whole = false;

    /// From the axis to a point, square to the axis.
    Vector off(const Point& p) const {
        const Vector d = p - origin;
        return d - axis * d.dot(axis);
    }

    Vector velocity(const Point& p) const { return turn ? axis.cross(p - origin) : axis; }

    Xform end() const {
        if (!turn)
            return Xform::translation(axis[0] * amount, axis[1] * amount, axis[2] * amount);
        return Xform::translation(origin[0], origin[1], origin[2]) * (Xform::rotation(axis, amount) * Xform::translation(-origin[0], -origin[1], -origin[2]));
    }
};

/// The surface a curve sweeps. Of its two parameters one is the slide or the turn, the other runs along the curve as p0 + k (t - t0); a plane takes both from the points instead.
struct Swept {
    Surface surface;
    bool flat = false;
    double p0 = 0.0, k = 1.0, t0 = 0.0;
};

Swept along(const Surface& s, int dir, const Curve& c) {
    const auto [t0, t1] = c.domain();
    const auto p = [&](double t) {
        const std::pair<double, double> uv = s.closest_parameters(c.point_at(t));
        return dir == 0 ? uv.first : uv.second;
    };
    const double p0 = p(t0);
    double d = p(t0 + 1e-3 * (t1 - t0)) - p0;
    if (s.period(dir) > 0.0)
        d = std::remainder(d, s.period(dir));
    return {s, false, p0, d > 0.0 ? 1.0 : -1.0, t0};
}

Swept swept(const Curve& c, const Motion& m, double tolerance) {
    const auto [t0, t1] = c.domain();
    const bool line = c.kind() == Curve::Kind::Line, circle = c.kind() == Curve::Kind::Circle;
    if (!m.turn) {
        if (line) {
            const Vector n = c.x().cross(m.axis);
            require(n.magnitude() > 1e-12, "An edge of the profile lies along the direction of the extrusion");
            return {Surface::plane(c.point_at(t0), n.normalized(), c.x()), true};
        }
        if (circle && c.z().cross(m.axis).magnitude() < 1e-12)
            return along(Surface::cylinder(c.origin(), m.axis, c.x(), c.radius()), 0, c);
        // A curve in a plane the direction lies in sweeps that plane: every control point of its NURBS lies in it.
        Vector n(0, 0, 0);
        for (int i = 1; i <= 8 && n.magnitude() < 1e-9; ++i)
            n = (c.point_at(t0 + (t1 - t0) * i / 8) - c.point_at(t0)).cross(m.axis);
        bool flat = n.magnitude() >= 1e-9;
        const NurbsCurve& net = c.nurbs();
        for (int i = 0; i < net.cv_count() && flat; ++i)
            flat = std::abs((net.get_cv(i) - c.point_at(t0)).dot(n.normalized())) < 1e-10;
        if (flat)
            return {Surface::plane(c.point_at(t0), n.normalized(), m.axis), true};
        return {Surface::extrusion(c, m.axis, 0.0, m.amount), false, t0, 1.0, t0};
    }
    // The curve in one half plane through the axis, x pointing into it: there a line or a circle turns into an analytic surface.
    Vector x(0, 0, 0);
    for (double f : {0.5, 0.0, 1.0, 0.25})
        if (x.magnitude() <= tolerance)
            x = m.off(c.point_at(t0 + (t1 - t0) * f));
    x = x.normalized();
    bool meridian = line || circle;
    for (int i = 0; i <= 4 && meridian; ++i) {
        const Vector q = m.off(c.point_at(t0 + (t1 - t0) * i / 4));
        meridian = (q - x * q.dot(x)).magnitude() <= tolerance && q.dot(x) >= -tolerance;
    }
    const auto on_axis = [&](const Point& p) { return m.origin + m.axis * (p - m.origin).dot(m.axis); };
    if (meridian && line) {
        const double axial = c.x().dot(m.axis), radial = c.x().dot(x);
        const Point p0 = c.point_at(t0), p1 = c.point_at(t1);
        if (std::abs(radial) < 1e-12)
            return along(Surface::cylinder(on_axis(p0), m.axis, x, m.off(p0).magnitude()), 1, c);
        if (std::abs(axial) < 1e-12)
            return {Surface::plane(on_axis(p0), m.axis, x), true};
        const Point& widest = m.off(p0).magnitude() > m.off(p1).magnitude() ? p0 : p1;
        return along(Surface::cone(on_axis(widest), m.axis, x, m.off(widest).magnitude(), std::atan2(axial > 0.0 ? radial : -radial, std::abs(axial))), 1, c);
    }
    if (meridian && circle && std::abs(c.z().dot(m.axis)) < 1e-12 && std::abs(c.z().dot(x)) < 1e-12) {
        const double major = m.off(c.origin()).dot(x);
        if (std::abs(major) <= tolerance)
            return along(Surface::sphere(c.origin(), m.axis, x, c.radius()), 1, c);
        if (major > c.radius() + tolerance)
            return along(Surface::torus(on_axis(c.origin()), m.axis, x, major, c.radius()), 1, c);
    }
    return {Surface::revolution(m.origin, m.axis, c, 0.0, m.amount), false, t0, 1.0, t0};
}

BRep sweep(const BRep& sheet, const Motion& m, double tolerance) {
    const int nv = sheet.vertex_count(), ne = sheet.edge_count(), nf = sheet.face_count();
    require(nf > 0 && sheet.solid_count() == 0, "The profile is no sheet");
    std::vector<BRepOrientation> turned(nf, F);
    for (const BRepShell& shell : sheet.m_shells)
        for (const BRepRef& r : shell.faces)
            turned[r.index] = r.orientation;
    std::vector<bool> fixed(nv);
    for (int i = 0; i < nv; ++i)
        fixed[i] = m.turn && m.off(sheet.m_vertices[i].point).magnitude() <= tolerance;
    const auto still = [&](int i) {
        const BRepEdge& e = sheet.m_edges[i];
        if (e.degenerated || !fixed[e.start_vertex] || !fixed[e.end_vertex])
            return false;
        const auto [t0, t1] = sheet.edge_range(i);
        return m.off(sheet.m_curves_3d[e.curve_3d_index].point_at(0.5 * (t0 + t1))).magnitude() <= tolerance;
    };
    // Which way the faces look along the motion, and the edges only one face uses: the rim.
    std::vector<int> uses(ne, 0);
    double least = 0.0, most = 0.0;
    for (int f = 0; f < nf; ++f) {
        const BRepFace& face = sheet.m_faces[f];
        const Surface& s = sheet.m_surfaces[face.surface_index];
        for (const BRepRef& w : face.wires)
            for (const BRepRef& r : sheet.m_wires[w.index].edges) {
                const BRepEdge& e = sheet.m_edges[r.index];
                if (e.degenerated)
                    continue;
                ++uses[r.index];
                for (const BRepCurveOnSurface& use : e.pcurves) {
                    if (use.surface_index != face.surface_index)
                        continue;
                    const Curve2d pc = sheet.pcurve(use);
                    const auto [p0, p1] = pc.domain();
                    for (double t : {0.2, 0.5, 0.8}) {
                        const Point uv = pc.point_at(p0 + (p1 - p0) * t);
                        const double d = s.normal_at(uv[0], uv[1]).dot(m.velocity(s.point_at(uv[0], uv[1]))) * (turned[f] == F ? 1.0 : -1.0);
                        least = std::min(least, d);
                        most = std::max(most, d);
                    }
                }
            }
    }
    // Where the rims tell nothing (a face that ends on its contact with the motion), points within the faces do.
    if (most <= tolerance && least >= -tolerance) {
        const std::vector<Mesh> meshes = sheet.face_meshes();
        for (int f = 0; f < nf; ++f) {
            const Surface& s = sheet.m_surfaces[sheet.m_faces[f].surface_index];
            const auto [points, triangles] = meshes[f].to_vertices_and_faces();
            for (const auto& t : triangles) {
                const std::pair<double, double> uv = s.closest_parameters(points[t[0]] + ((points[t[1]] - points[t[0]]) + (points[t[2]] - points[t[0]])) * (1.0 / 3.0));
                const double d = s.normal_at(uv.first, uv.second).dot(m.velocity(s.point_at(uv.first, uv.second))) * (turned[f] == F ? 1.0 : -1.0);
                least = std::min(least, d);
                most = std::max(most, d);
            }
        }
    }
    require(most > tolerance || least < -tolerance, "The profile lies along its own motion");
    require(!(most > tolerance && least < -tolerance), m.turn ? "The profile crosses the axis it is turned about" : "The profile's faces look both ways along the direction");
    const bool ahead = most > tolerance;

    BRep b;
    b.name = m.turn ? "revolution" : "extrusion";
    const Xform end = m.end();
    std::array<std::vector<int>, 2> vertices{std::vector<int>(nv, -1), std::vector<int>(nv, -1)}, edges{std::vector<int>(ne, -1), std::vector<int>(ne, -1)};
    std::vector<int> rails(nv, -1);
    const auto vertex = [&](int i, int last) {
        if (last && (m.whole || fixed[i]))
            last = 0;
        if (vertices[last][i] < 0) {
            const BRepVertex& v = sheet.m_vertices[i];
            vertices[last][i] = b.add_vertex(last ? end.transform_point(v.point) : v.point, v.tolerance);
        }
        return vertices[last][i];
    };
    const auto edge = [&](int i, int last) {
        if (last && (m.whole || still(i)))
            last = 0;
        if (edges[last][i] < 0) {
            const BRepEdge& e = sheet.m_edges[i];
            int curve = -1;
            if (!e.degenerated) {
                Curve c = sheet.m_curves_3d[e.curve_3d_index];
                if (last)
                    c.transform(end);
                curve = b.add_curve_3d(c);
            }
            edges[last][i] = b.add_edge(curve, vertex(e.start_vertex, last), vertex(e.end_vertex, last), e.tolerance, e.range);
        }
        return edges[last][i];
    };
    // The edge a vertex draws, -1 where it stays on the axis.
    const auto rail = [&](int i) {
        if (fixed[i] || rails[i] >= 0)
            return rails[i];
        const Point p = sheet.m_vertices[i].point;
        const Vector q = m.off(p);
        const Curve c = m.turn ? Curve::circle(p - q, q.normalized(), m.axis.cross(q), q.magnitude(), 0.0, m.amount) : Curve::line(p, m.axis, 0.0, m.amount);
        return rails[i] = b.add_edge(b.add_curve_3d(c), vertex(i, 0), vertex(i, 1));
    };
    const auto cap = [&](int f, int last) {
        const BRepFace& face = sheet.m_faces[f];
        Surface s = sheet.m_surfaces[face.surface_index];
        if (last)
            s.transform(end);
        const int si = b.add_surface(s);
        std::vector<BRepRef> wires;
        for (const BRepRef& w : face.wires) {
            std::vector<BRepRef> refs;
            for (const BRepRef& r : sheet.m_wires[w.index].edges) {
                const int made = edge(r.index, last);
                for (const BRepCurveOnSurface& pc : sheet.m_edges[r.index].pcurves)
                    if (pc.surface_index == face.surface_index)
                        b.add_pcurve(made, si, b.add_curve_2d(sheet.m_curves_2d[pc.curve_2d_index]), pc.curve_2d_index_2 < 0 ? -1 : b.add_curve_2d(sheet.m_curves_2d[pc.curve_2d_index_2]), pc.range, pc.range_2);
                refs.push_back({made, r.orientation});
            }
            wires.push_back({b.add_wire(refs), w.orientation});
        }
        return b.add_face(si, wires, face.tolerance);
    };

    std::vector<BRepRef> faces;
    for (int f = 0; f < nf && !m.whole; ++f) {
        faces.push_back({cap(f, 0), ahead ? brep_reverse(turned[f]) : turned[f]});
        faces.push_back({cap(f, 1), ahead ? turned[f] : brep_reverse(turned[f])});
    }
    for (int f = 0; f < nf; ++f)
        for (const BRepRef& w : sheet.m_faces[f].wires)
            for (const BRepRef& r : sheet.wire_edges(w)) {
                if (sheet.m_edges[r.index].degenerated || uses[r.index] != 1 || still(r.index))
                    continue;
                // The side face takes the edge the other way than the cap before it does.
                const BRepOrientation o = (brep_compose(turned[f], r.orientation) == F) == ahead ? F : R;
                const BRepEdge& e = sheet.m_edges[r.index];
                const int a = o == F ? e.start_vertex : e.end_vertex, c = o == F ? e.end_vertex : e.start_vertex;
                const Curve curve = sheet.edge_curve(r.index);
                const auto [t0, t1] = curve.domain();
                const double ta = o == F ? t0 : t1, tc = o == F ? t1 : t0;
                const Swept sw = swept(curve, m, tolerance);
                const int si = b.add_surface(sw.surface);
                const auto uv = [&](double t, int vertex_index, bool last) {
                    if (sw.flat) {
                        const Point p = sheet.m_vertices[vertex_index].point;
                        const std::pair<double, double> q = sw.surface.closest_parameters(last ? end.transform_point(p) : p);
                        return Point(q.first, q.second, 0.0);
                    }
                    const double p = sw.p0 + sw.k * (t - sw.t0), s = last ? m.amount : 0.0;
                    return m.turn ? Point(s, p, 0.0) : Point(p, s, 0.0);
                };
                const Point a0 = uv(ta, a, false), c0 = uv(tc, c, false), c1 = uv(tc, c, true), a1 = uv(ta, a, true);
                const int ra = rail(a), rc = rail(c);
                std::vector<std::vector<Use>> loops;
                if (m.whole && sw.flat) {
                    if (rc >= 0)
                        loops.push_back({{rc, F, c0, c1, true}});
                    if (ra >= 0)
                        loops.push_back({{ra, R, a1, a0, true}});
                } else {
                    // A vertex on the axis is a corner of a plane and a pole of any other surface.
                    std::vector<Use> loop{{edge(r.index, 0), o, a0, c0, true}};
                    if (rc >= 0 || !sw.flat)
                        loop.push_back({rc >= 0 ? rc : b.add_edge(-1, vertex(c, 0), vertex(c, 0)), F, c0, c1, true});
                    loop.push_back({edge(r.index, 1), brep_reverse(o), c1, a1, true});
                    if (ra >= 0 || !sw.flat)
                        loop.push_back({ra >= 0 ? ra : b.add_edge(-1, vertex(a, 0), vertex(a, 0)), R, a1, a0, true});
                    loops.push_back(loop);
                }
                faces.push_back(brep_make::face(b, si, loops, tolerance));
            }
    brep_make::solid(b, faces, m.turn ? "The revolved profile" : "The extruded profile");
    return b;
}

}

Curve arc(const Point& start, const Point& through, const Point& end) {
    const Vector a = through - start, c = end - start, n = a.cross(c);
    require(n.magnitude() > 1e-14 * a.magnitude() * c.magnitude(), "The three points of an arc lie on a line");
    // The centre: at equal distances from the three points, in their plane.
    const Vector to_centre = (n.cross(a) * c.dot(c) + c.cross(n) * a.dot(a)) * (0.5 / n.dot(n));
    const Point centre = start + to_centre;
    const Vector x = (start - centre).normalized(), y = n.normalized().cross(x), d = end - centre;
    double angle = std::atan2(d.dot(y), d.dot(x));
    if (angle <= 0.0)
        angle += 2.0 * PI;
    return Curve::circle(centre, x, y, to_centre.magnitude(), 0.0, angle);
}

std::vector<Curve> polygon(const std::vector<Point>& points) {
    std::vector<Curve> sides;
    for (size_t i = 0; i < points.size(); ++i)
        sides.push_back(Curve::line(points[i], points[(i + 1) % points.size()]));
    return sides;
}

BRep face(const std::vector<Curve>& outline, const std::vector<std::vector<Curve>>& holes, double tolerance) {
    require(!outline.empty(), "A face needs an outline");
    const auto samples = [](const std::vector<Curve>& curves) {
        std::vector<Point> points;
        for (const Curve& c : curves) {
            require(c.is_valid(), "A curve of the outline is not valid");
            const auto [t0, t1] = c.domain();
            for (int k = 0; k < 16; ++k)
                points.push_back(c.point_at(t0 + (t1 - t0) * k / 16));
        }
        return points;
    };
    // The plane: Newell's normal of the outline about its mean, which the outline then runs anticlockwise about.
    const std::vector<Point> rim = samples(outline);
    Vector mean(0, 0, 0), n(0, 0, 0);
    for (const Point& p : rim)
        mean += Vector(p[0], p[1], p[2]) * (1.0 / rim.size());
    const Point centre(mean[0], mean[1], mean[2]);
    for (size_t i = 0; i < rim.size(); ++i)
        n += (rim[i] - centre).cross(rim[(i + 1) % rim.size()] - centre);
    require(n.magnitude() > tolerance * tolerance, "The outline encloses no area");
    n = n.normalized();
    const Vector w = std::abs(n[0]) <= std::abs(n[1]) && std::abs(n[0]) <= std::abs(n[2]) ? Vector(1, 0, 0) : std::abs(n[1]) <= std::abs(n[2]) ? Vector(0, 1, 0) : Vector(0, 0, 1);
    const Surface plane = Surface::plane(centre, n, (w - n * w.dot(n)).normalized());

    BRep b;
    b.name = "face";
    const int si = b.add_surface(plane);
    std::array<double, 4> box = {1e300, -1e300, 1e300, -1e300};
    const auto loop = [&](const std::vector<Curve>& curves, bool hole) -> BRepRef {
        for (const Point& p : samples(curves))
            require(std::abs((p - centre).dot(n)) <= tolerance, "The curves of a face do not lie in one plane");
        std::vector<BRepRef> refs;
        double area = 0.0;
        for (size_t i = 0; i < curves.size(); ++i) {
            // A hyperbola's NURBS does not run at its own parameter, and a periodic NURBS is clamped: its edge then ends on knots.
            Curve c = curves[i];
            if (c.kind() == Curve::Kind::Hyperbola || (c.kind() == Curve::Kind::Nurbs && !c.nurbs().is_clamped())) {
                NurbsCurve clamped = c.nurbs();
                clamped.clamp_end(2);
                c = Curve(clamped);
            }
            const Curve& next = curves[(i + 1) % curves.size()];
            const Point from = c.point_at(c.domain().first), to = c.point_at(c.domain().second);
            require(to.distance(next.point_at(next.domain().first)) <= tolerance, "The curves of a loop do not join end to start");
            std::array<int, 2> ends{-1, -1};
            for (int k = 0; k < 2; ++k) {
                const Point& p = k == 0 ? from : to;
                for (int v = 0; v < b.vertex_count() && ends[k] < 0; ++v)
                    if (b.m_vertices[v].point.distance(p) <= tolerance)
                        ends[k] = v;
                if (ends[k] < 0)
                    ends[k] = b.add_vertex(p);
            }
            const int e = b.add_edge(b.add_curve_3d(c), ends[0], ends[1]);
            const Curve2d pc = plane_pcurve(plane, c);
            b.add_pcurve(e, si, b.add_curve_2d(pc));
            refs.push_back({e, F});
            const auto [t0, t1] = pc.domain();
            for (int k = 0; k < 16; ++k) {
                const Point p = pc.point_at(t0 + (t1 - t0) * k / 16), q = pc.point_at(t0 + (t1 - t0) * (k + 1) / 16);
                area += 0.5 * (p[0] * q[1] - q[0] * p[1]);
            }
            const AABB extent = pc.aabb();
            box = {std::min(box[0], extent.cx - extent.hx), std::max(box[1], extent.cx + extent.hx), std::min(box[2], extent.cy - extent.hy), std::max(box[3], extent.cy + extent.hy)};
        }
        if ((area < 0.0) != hole) {
            std::reverse(refs.begin(), refs.end());
            for (BRepRef& r : refs)
                r.orientation = R;
        }
        return {b.add_wire(refs), F};
    };
    std::vector<BRepRef> wires{loop(outline, false)};
    for (const std::vector<Curve>& hole : holes)
        wires.push_back(loop(hole, true));
    for (int d = 0; d < 2; ++d)
        b.m_surfaces[si].set_domain(d, box[2 * d], box[2 * d + 1]);
    b.add_shell({{b.add_face(si, wires), F}});
    brep_make::checked(b, "The face");
    return b;
}

namespace {

bool is_point(const Curve& c, double tolerance) {
    const auto [t0, t1] = c.domain();
    return c.point_at(t0).distance(c.point_at(t1)) <= tolerance && c.point_at(t0).distance(c.point_at(0.5 * (t0 + t1))) <= tolerance;
}

/// The face ruled between two curves that run the same way, a planar face where the whole of it is flat.
BRep ruled(const Curve& a, const Curve& b, double tolerance) {
    const NurbsSurface s = Primitives::create_ruled(a.nurbs(), b.nurbs());
    require(s.is_valid(), "Two curves of a loft take no ruled surface between them");
    std::vector<Point> net;
    for (int i = 0; i < s.cv_count(0); ++i)
        for (int j = 0; j < s.cv_count(1); ++j)
            net.push_back(s.get_cv(i, j));
    Vector n(0, 0, 0);
    for (const Point& p : net)
        for (const Point& q : net)
            if ((p - net[0]).cross(q - net[0]).magnitude() > n.magnitude())
                n = (p - net[0]).cross(q - net[0]);
    require(n.magnitude() > tolerance * tolerance, "Two curves of a loft lie on one line");
    bool flat = !is_point(a, tolerance) && !a.is_closed() ? true : !is_point(b, tolerance) && !b.is_closed();
    for (const Point& p : net)
        flat = flat && std::abs((p - net[0]).dot(n.normalized())) < 1e-10;
    if (!flat)
        return brep_sew::face(s, tolerance);
    std::array<NurbsCurve, 4> sides{s.iso_curve(0, s.domain(1).first), s.iso_curve(1, s.domain(0).second), s.iso_curve(0, s.domain(1).second), s.iso_curve(1, s.domain(0).first)};
    sides[2].reverse();
    sides[3].reverse();
    std::vector<Curve> outline;
    for (const NurbsCurve& side : sides)
        if (!is_point(Curve(side), tolerance))
            outline.push_back(Curve::recognized(side));
    return face(outline, {}, tolerance);
}

/// The loops of a one-face planar sheet as curves, each running the way its loop does, the outer loop first.
std::vector<std::vector<Curve>> rim(const BRep& sheet) {
    require(sheet.face_count() == 1 && sheet.m_surfaces[sheet.m_faces[0].surface_index].kind() == Surface::Kind::Plane, "A mitered sweep takes a profile of one planar face");
    std::vector<std::vector<Curve>> loops;
    for (const BRepRef& w : sheet.m_faces[0].wires) {
        loops.emplace_back();
        for (const BRepRef& r : sheet.wire_edges(w)) {
            NurbsCurve c = sheet.edge_curve(r.index).nurbs();
            if (r.orientation == R)
                c.reverse();
            loops.back().push_back(Curve(c));
        }
    }
    return loops;
}

Xform about(const Point& p, const Vector& axis, double angle) {
    return Xform::translation(p[0], p[1], p[2]) * (Xform::rotation(axis, angle) * Xform::translation(-p[0], -p[1], -p[2]));
}

/// The projection along d onto the plane through p square to n.
Xform onto(const Point& p, const Vector& n, const Vector& d) {
    const double s = 1.0 / n.dot(d), k = (p - Point(0, 0, 0)).dot(n) * s;
    return Xform::from_matrix({1 - d[0] * n[0] * s, -d[1] * n[0] * s, -d[2] * n[0] * s, 0, -d[0] * n[1] * s, 1 - d[1] * n[1] * s, -d[2] * n[1] * s, 0,
                               -d[0] * n[2] * s, -d[1] * n[2] * s, 1 - d[2] * n[2] * s, 0, d[0] * k, d[1] * k, d[2] * k, 1});
}

}

Curve point(const Point& p) {
    return Curve(NurbsCurve::create(false, 1, {p, p}));
}

BRep loft(const std::vector<Curve>& lower, const std::vector<Curve>& upper, double tolerance) {
    require(lower.size() == upper.size() && lower.size() >= 2, "A loft joins two sections of as many curves each");
    std::vector<BRep> sheets;
    for (size_t i = 0; i < lower.size(); ++i)
        sheets.push_back(ruled(lower[i], upper[i], tolerance));
    for (const std::vector<Curve>* section : {&lower, &upper}) {
        std::vector<Curve> outline;
        for (const Curve& c : *section)
            if (!is_point(c, tolerance))
                outline.push_back(c);
        if (!outline.empty())
            sheets.push_back(face(outline, {}, tolerance));
    }
    return brep_sew::solid(sheets, tolerance);
}

BRep skin(const std::vector<Curve>& rails, double tolerance) {
    require(rails.size() >= 3, "A skin needs three rails or more");
    std::vector<BRep> sheets;
    std::array<std::vector<Point>, 2> ends;
    for (size_t i = 0; i < rails.size(); ++i) {
        sheets.push_back(ruled(rails[i], rails[(i + 1) % rails.size()], tolerance));
        ends[0].push_back(rails[i].point_at(rails[i].domain().first));
        ends[1].push_back(rails[i].point_at(rails[i].domain().second));
    }
    for (const std::vector<Point>& end : ends)
        if (std::any_of(end.begin(), end.end(), [&](const Point& p) { return p.distance(end[0]) > tolerance; }))
            sheets.push_back(face(polygon(end), {}, tolerance));
    return brep_sew::solid(sheets, tolerance);
}

BRep along(const BRep& profile, const std::vector<Curve>& path, double tolerance) {
    const int n = int(path.size()), nf = profile.face_count();
    require(n > 0, "A sweep needs a path");
    struct Span {
        Point from, to;
        Vector in, out;
        Motion motion;
    };
    std::vector<Span> spans;
    for (const Curve& c : path) {
        const auto [t0, t1] = c.domain();
        const bool line = c.kind() == Curve::Kind::Line;
        require(line || c.kind() == Curve::Kind::Circle, "A sweep runs along lines and arcs of circles");
        const auto tangent = [&](double t) { return line ? c.x() : c.z().cross(c.point_at(t) - c.origin()).normalized(); };
        spans.push_back({c.point_at(t0), c.point_at(t1), tangent(t0), tangent(t1), line ? Motion{false, Point(0, 0, 0), c.x(), c.point_at(t0).distance(c.point_at(t1)), false}
                                                                                         : Motion{true, c.origin(), c.z(), t1 - t0, std::abs(t1 - t0) >= 2.0 * PI - 1e-12}});
    }
    if (n == 1 && spans[0].motion.whole)
        return sweep(profile, spans[0].motion, tolerance);
    for (int k = 0; k + 1 < n; ++k)
        require(spans[k].to.distance(spans[k + 1].from) <= tolerance, "The curves of a sweep's path join end to start");
    const bool closed = spans[n - 1].to.distance(spans[0].from) <= tolerance;
    const auto kink = [](const Vector& a, const Vector& b) { return a.cross(b).magnitude() > 1e-9 || a.dot(b) < 0.0; };

    Xform place = Xform::identity();
    std::vector<BRep> sheets;
    for (int k = 0; k < n; ++k) {
        const Span& span = spans[k];
        const bool first = !closed && k == 0, last = !closed && k == n - 1;
        const Vector before = first ? span.in : spans[(k + n - 1) % n].out, after = last ? span.out : spans[(k + 1) % n].in;
        BRep section = profile;
        section.transform(place);
        if (!kink(before, span.in) && !kink(span.out, after)) {
            const BRep solid = sweep(section, span.motion, tolerance);
            std::vector<int> chosen;
            for (int f = 0; f < solid.face_count(); ++f)
                if (f >= 2 * nf || (f % 2 == 0 ? first : last))
                    chosen.push_back(f);
            sheets.push_back(brep_sew::faces(solid, chosen));
        } else {
            // A run between miters: each curve of the rim carried along the run onto the planes that halve the corners, and ruled between the two.
            require(!span.motion.turn, "A sweep is mitered between straight runs only");
            require(before.dot(span.in) > -1.0 + 1e-9 && span.out.dot(after) > -1.0 + 1e-9, "A sweep's path turns straight back on itself");
            const std::array<Xform, 2> ends{onto(span.from, before + span.in, span.in), onto(span.to, span.out + after, span.in)};
            std::array<std::vector<std::vector<Curve>>, 2> rings;
            for (const std::vector<Curve>& loop : rim(section)) {
                for (int e = 0; e < 2; ++e)
                    rings[e].emplace_back();
                for (const Curve& c : loop) {
                    for (int e = 0; e < 2; ++e)
                        rings[e].back().push_back(Curve::recognized(c.nurbs().transformed(ends[e])));
                    sheets.push_back(ruled(rings[0].back().back(), rings[1].back().back(), tolerance));
                }
            }
            for (int e = 0; e < 2; ++e)
                if (e == 0 ? first : last)
                    sheets.push_back(face(rings[e][0], {rings[e].begin() + 1, rings[e].end()}, tolerance));
        }
        place = span.motion.end() * place;
        if (kink(span.out, after))
            place = about(span.to, span.out.cross(after).normalized(), std::atan2(span.out.cross(after).magnitude(), span.out.dot(after))) * place;
    }
    return brep_sew::solid(sheets, tolerance);
}

BRep extrude(const BRep& profile, const Vector& direction, double tolerance) {
    const double length = direction.magnitude();
    require(length > tolerance, "An extrusion needs a direction with a length");
    return sweep(profile, {false, Point(0, 0, 0), direction * (1.0 / length), length, false}, tolerance);
}

BRep revolve(const BRep& profile, const Point& origin, const Vector& axis, double angle, double tolerance) {
    require(axis.magnitude() > 0.0 && std::abs(angle) > 1e-12 && std::abs(angle) <= 2.0 * PI + 1e-12, "A revolution needs an axis and an angle of at most a whole turn");
    const bool whole = std::abs(angle) >= 2.0 * PI - 1e-12;
    return sweep(profile, {true, origin, axis.normalized() * (angle < 0.0 ? -1.0 : 1.0), whole ? 2.0 * PI : std::abs(angle), whole}, tolerance);
}

}
