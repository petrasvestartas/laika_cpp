#include "brep_sweep.h"
#include "bop.h"
#include "bop_ds.h"
#include "brep_make.h"
#include "brep_sew.h"
#include "nurbs_hermite.h"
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
    bool solid = false;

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
    bool spherical = false;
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
    if (m.solid && circle && c.z().cross(m.axis).magnitude() > 1e-9) {
        const Vector n = c.z().normalized(), w = c.origin() - m.origin;
        const double b = n.dot(m.axis), denom = 1.0 - b * b, d = n.dot(w), e = m.axis.dot(w);
        const Point center = m.origin + m.axis * ((e - b * d) / denom);
        const Vector mid = m.off(c.point_at(0.5 * (t0 + t1)));
        if (center.distance(c.origin() + n * ((b * e - d) / denom)) <= tolerance && mid.magnitude() > tolerance) {
            const Vector ux = mid.normalized(), uy = m.axis.cross(ux);
            const Surface probe = Surface::sphere(center, m.axis, ux, c.point_at(t0).distance(center));
            bool clear = true;
            double u_lo = 1e300, u_hi = -1e300;
            for (int i = 0; i <= 64 && clear; ++i) {
                const Point q = c.point_at(t0 + (t1 - t0) * i / 64);
                const double u = std::remainder(probe.closest_parameters(q).first, 2.0 * PI);
                clear = m.off(q).magnitude() > tolerance && std::abs(u) < PI - 1e-3;
                u_lo = std::min(u_lo, u), u_hi = std::max(u_hi, u);
            }
            if (clear && (u_hi - u_lo) + m.amount < 2.0 * PI - 2e-3) {
                const double u_base = u_lo - 1e-3;
                const Vector sx = ux * std::cos(u_base) + uy * std::sin(u_base);
                return {Surface::sphere(center, m.axis, sx, c.point_at(t0).distance(center)), false, 0.0, 1.0, t0, true};
            }
        }
    }
    if (!m.whole && !c.is_closed()) {
        const Point p0 = c.point_at(t0), p1 = c.point_at(t1);
        const double r0 = m.off(p0).magnitude(), r1 = m.off(p1).magnitude();
        const NurbsCurve& net = c.nurbs();
        bool level = std::abs(r1 - r0) > tolerance;
        for (int i = 0; i < net.cv_count() && level; ++i)
            level = std::abs((net.get_cv(i) - p0).dot(m.axis)) < 1e-10;
        if (level) {
            const double sign = r1 > r0 ? 1.0 : -1.0;
            for (int i = 0; i <= 32 && level; ++i) {
                const double t = t0 + (t1 - t0) * i / 32;
                const Vector q = m.off(c.point_at(t)), dq = c.tangent_at(t);
                const double bound = (i == 0 || i == 32 ? -1e-12 : 1e-6) * q.magnitude() * dq.magnitude();
                level = sign * q.dot(dq) >= bound;
            }
            if (level)
                return {Surface::plane(on_axis(p0), m.axis, x), true};
        }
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
    const double slack = std::max(tolerance, 1e-5 * (most - least));
    require(most > tolerance || least < -tolerance, "The profile lies along its own motion");
    require(!(most > slack && least < -slack), m.turn ? "The profile crosses the axis it is turned about" : "The profile's faces look both ways along the direction");
    const bool ahead = most > -least;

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
                    if (sw.spherical) {
                        const std::pair<double, double> q = sw.surface.closest_parameters(curve.point_at(t));
                        return Point(q.first + (last ? m.amount : 0.0), q.second, 0.0);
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
                    std::vector<Use> loop{{edge(r.index, 0), o, a0, c0, !sw.spherical}};
                    if (rc >= 0 || !sw.flat)
                        loop.push_back({rc >= 0 ? rc : b.add_edge(-1, vertex(c, 0), vertex(c, 0)), F, c0, c1, true});
                    loop.push_back({edge(r.index, 1), brep_reverse(o), c1, a1, !sw.spherical});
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

BRep fill(const std::vector<Curve>& sides, double tolerance) {
    require(sides.size() == 4, "A Coons fill takes four boundary curves");
    const NurbsSurface s = Primitives::create_edge(sides[0].nurbs(), sides[1].nurbs(), sides[2].nurbs(), sides[3].nurbs());
    require(s.is_valid(), "The four curves do not close a Coons patch");
    return brep_sew::face(s, tolerance);
}

BRep skin(const std::vector<Curve>& rails, const std::vector<std::vector<Curve>>& holes, double tolerance) {
    require(rails.size() >= 3, "A skin needs three rails or more");
    std::vector<BRep> sheets;
    std::array<std::vector<Point>, 2> ends;
    for (size_t i = 0; i < rails.size(); ++i) {
        sheets.push_back(ruled(rails[i], rails[(i + 1) % rails.size()], tolerance));
        ends[0].push_back(rails[i].point_at(rails[i].domain().first));
        ends[1].push_back(rails[i].point_at(rails[i].domain().second));
    }
    std::array<std::vector<std::vector<Curve>>, 2> hole_ends;
    for (const std::vector<Curve>& hole : holes) {
        require(hole.size() >= 3, "A skin's hole needs three rails or more");
        std::array<std::vector<Point>, 2> hend;
        for (size_t i = 0; i < hole.size(); ++i) {
            sheets.push_back(ruled(hole[i], hole[(i + 1) % hole.size()], tolerance));
            hend[0].push_back(hole[i].point_at(hole[i].domain().first));
            hend[1].push_back(hole[i].point_at(hole[i].domain().second));
        }
        for (int e = 0; e < 2; ++e)
            if (std::any_of(hend[e].begin(), hend[e].end(), [&](const Point& p) { return p.distance(hend[e][0]) > tolerance; }))
                hole_ends[e].push_back(polygon(hend[e]));
    }
    for (int e = 0; e < 2; ++e)
        if (std::any_of(ends[e].begin(), ends[e].end(), [&](const Point& p) { return p.distance(ends[e][0]) > tolerance; }))
            sheets.push_back(face(polygon(ends[e]), hole_ends[e], tolerance));
    return brep_sew::solid(sheets, tolerance);
}

BRep skin(const std::vector<Curve>& rails, double tolerance) {
    return skin(rails, {}, tolerance);
}

Curve spiral(const Point& origin, const Vector& axis, double pitch, double angle, const Point& start, double radial) {
    require(axis.magnitude() > 0.0 && std::abs(angle) > 1e-12, "A spiral needs an axis and an angle");
    const double total = std::abs(angle), lead = pitch / (2.0 * PI), grow = radial / (2.0 * PI);
    const Vector w = axis.normalized() * (angle < 0.0 ? -1.0 : 1.0);
    const Point base = origin + w * (start - origin).dot(w);
    const Vector rx = start - base, ry = w.cross(rx);
    const double r0 = rx.magnitude();
    const bool tapered = std::abs(grow) > 1e-15 && r0 > 1e-12;
    const Vector ux = tapered ? rx * (1.0 / r0) : Vector(0, 0, 0), uy = tapered ? w.cross(ux) : Vector(0, 0, 0);
    const int m = std::max(4, int(std::ceil(total / (PI / 16.0) - 1e-9)));
    const double h = total / m;
    std::vector<nurbs_hermite::QuinticSpan> spans(m);
    Point kp;
    Vector dp, ddp;
    double kt = 0.0;
    for (int k = 0; k <= m; ++k) {
        const double nt = k * h, c = std::cos(nt), s = std::sin(nt);
        Point np;
        Vector ndp, nddp;
        if (!tapered) {
            np = k == 0 ? start : base + rx * c + ry * s + w * (lead * nt);
            ndp = rx * (-s) + ry * c + w * lead;
            nddp = rx * (-c) + ry * (-s);
        } else {
            const double r = r0 + grow * nt;
            require(r >= -1e-12, "A spiral crosses its own axis");
            const Vector er = ux * c + uy * s, et = ux * (-s) + uy * c;
            np = k == 0 ? start : base + er * r + w * (lead * nt);
            ndp = er * grow + et * r + w * lead;
            nddp = et * (2.0 * grow) - er * r;
        }
        if (k > 0)
            spans[k - 1] = {kt, nt, kp, np, dp, ndp, ddp, nddp};
        kt = nt, kp = np, dp = ndp, ddp = nddp;
    }
    return Curve(nurbs_hermite::quintic(spans));
}

namespace {

BRep along_rmf(const BRep& profile, const std::vector<Curve>& path, double tolerance, bool round) {
    require(profile.face_count() == 1 && profile.solid_count() == 0, "A freeform sweep takes a profile of one planar face");
    const Surface& ps = profile.m_surfaces[profile.m_faces[0].surface_index];
    require(ps.kind() == Surface::Kind::Plane, "A freeform sweep takes a planar profile");

    std::vector<Curve> segs;
    for (const Curve& c : path) {
        require(c.is_valid(), "A curve of the sweep's path is not valid");
        if (c.kind() == Curve::Kind::Nurbs) {
            NurbsCurve nc = c.nurbs();
            if (!nc.is_clamped())
                nc.clamp_end(2);
            const std::vector<double> sv = nc.get_span_vector();
            std::vector<double> cuts{sv.front()};
            for (size_t i = 1; i + 1 < sv.size(); ++i) {
                int mult = 0;
                for (int k = 0; k < nc.nurbsknot_count(); ++k)
                    mult += std::abs(nc.nurbsknot(k) - sv[i]) <= 1e-12 * (sv.back() - sv.front());
                if (mult > std::max(0, nc.degree() - 2) || int(i) % 32 == 0)
                    cuts.push_back(sv[i]);
            }
            cuts.push_back(sv.back());
            for (size_t i = 0; i + 1 < cuts.size(); ++i) {
                NurbsCurve piece = nc;
                require(piece.trim(cuts[i], cuts[i + 1]), "A span of the sweep's path could not be trimmed");
                segs.push_back(Curve(piece));
            }
        } else
            segs.push_back(c);
    }
    const int ns = int(segs.size());
    const auto end_pt = [&](int k, bool last) { return segs[k].point_at(last ? segs[k].domain().second : segs[k].domain().first); };
    const auto end_tan = [&](int k, bool last) {
        const Vector v = segs[k].tangent_at(last ? segs[k].domain().second : segs[k].domain().first);
        require(v.magnitude() > 1e-12, "The sweep's path has a stationary point");
        return v.normalized();
    };
    for (int k = 0; k + 1 < ns; ++k) {
        require(end_pt(k, true).distance(end_pt(k + 1, false)) <= tolerance, "The curves of a sweep's path join end to start");
        const Vector a = end_tan(k, true), b = end_tan(k + 1, false);
        require(a.cross(b).magnitude() <= 1e-5 && a.dot(b) > 0.0, "A freeform sweep's path has a corner");
    }
    const Point p_start = end_pt(0, false), p_end = end_pt(ns - 1, true);
    const Vector t_start = end_tan(0, false), t_end = end_tan(ns - 1, true);
    const bool closed = p_end.distance(p_start) <= tolerance;
    if (closed) {
        require(!round, "A closed sweep has no ends to round");
        require(t_end.cross(t_start).magnitude() <= 1e-5 && t_end.dot(t_start) > 0.0, "A closed freeform sweep's path has a corner");
    }
    require(ps.z().cross(t_start).magnitude() <= 1e-5 && std::abs((p_start - ps.origin()).dot(ps.z())) <= tolerance, "The profile is not square to the start of the path");
    const Vector r1_start = (ps.x() - t_start * ps.x().dot(t_start)).normalized(), r2_start = t_start.cross(r1_start).normalized();

    std::vector<std::vector<NurbsCurve>> loops2d;
    std::vector<std::array<double, 2>> rim_samples;
    double r_max = 0.0;
    for (const std::vector<Curve>& loop : rim(profile)) {
        loops2d.emplace_back();
        for (const Curve& c : loop) {
            NurbsCurve nc = c.nurbs();
            if (!nc.is_clamped())
                nc.clamp_end(2);
            for (int i = 0; i < nc.cv_count(); ++i) {
                const Vector d = nc.get_cv(i) - p_start;
                const double x = d.dot(r1_start), y = d.dot(r2_start), w = nc.weight(i);
                if (nc.is_rational())
                    nc.set_cv_4d(i, x * w, y * w, 0.0, w);
                else
                    nc.set_cv(i, Point(x, y, 0.0));
            }
            const auto [u0, u1] = nc.domain();
            for (int k = 0; k < 16; ++k) {
                const Point q = nc.point_at(u0 + (u1 - u0) * k / 16);
                rim_samples.push_back({q[0], q[1]});
                r_max = std::max(r_max, std::hypot(q[0], q[1]));
            }
            loops2d.back().push_back(std::move(nc));
        }
    }
    double area0 = 0.0;
    for (const NurbsCurve& nc : loops2d[0]) {
        const auto [u0, u1] = nc.domain();
        for (int k = 0; k < 16; ++k) {
            const Point a = nc.point_at(u0 + (u1 - u0) * k / 16), b = nc.point_at(u0 + (u1 - u0) * (k + 1) / 16);
            area0 += 0.5 * (a[0] * b[1] - b[0] * a[1]);
        }
    }
    if (area0 < 0.0)
        for (std::vector<NurbsCurve>& loop : loops2d) {
            std::reverse(loop.begin(), loop.end());
            for (NurbsCurve& nc : loop)
                nc.reverse();
        }

    double round_r = 0.0;
    if (round) {
        require(loops2d.size() == 1 && loops2d[0].size() == 1, "Rounded ends take a single circular disk profile");
        const Curve recognized = Curve::recognized(loops2d[0][0]);
        require(recognized.kind() == Curve::Kind::Circle && recognized.origin().distance(Point(0, 0, 0)) <= tolerance, "Rounded ends take a circular disk centered on the path");
        round_r = recognized.radius();
    }

    bop::Region reg2d;
    for (const std::vector<NurbsCurve>& loop : loops2d) {
        std::vector<Point> poly;
        for (const NurbsCurve& nc : loop) {
            const auto [u0, u1] = nc.domain();
            for (int k = 0; k < 16; ++k)
                poly.push_back(nc.point_at(u0 + (u1 - u0) * k / 16));
        }
        poly.push_back(poly.front());
        reg2d.add_loop(std::move(poly));
    }

    struct Station {
        Point p;
        Vector t, r1, r2;
        double arc;
    };
    std::vector<Station> stations;
    double arc_total = 0.0;
    Point prev_p = p_start;
    Vector prev_t = t_start, r1 = r1_start, r2 = r2_start;

    std::vector<BRep> sheets;
    for (int si = 0; si < ns; ++si) {
        const Curve& seg = segs[si];
        const auto [a, b] = seg.domain();
        const int m = seg.kind() == Curve::Kind::Nurbs ? (seg.nurbs().degree() >= 5 ? std::max(8, seg.nurbs().span_count()) : std::clamp(8 * seg.nurbs().span_count(), 32, 64)) : 32;
        const double h = (b - a) / m;
        std::vector<nurbs_hermite::QuinticSpan> sp(m), sr1(m), sr2(m);
        Point kp, kr1, kr2;
        Vector dp, ddp, dr1, ddr1, dr2, ddr2;
        const auto advance_rmf = [&](const Point& p, const Vector& tan) {
            const Vector v1 = p - prev_p;
            const double c1 = v1.dot(v1);
            if (c1 > 1e-24) {
                const Vector r1_l = r1 - v1 * (2.0 * v1.dot(r1) / c1);
                const Vector t_l = prev_t - v1 * (2.0 * v1.dot(prev_t) / c1);
                const Vector v2 = tan - t_l;
                const double c2 = v2.dot(v2);
                r1 = c2 > 1e-24 ? r1_l - v2 * (2.0 * v2.dot(r1_l) / c2) : r1_l;
            }
            r1 = (r1 - tan * r1.dot(tan)).normalized();
            r2 = tan.cross(r1).normalized();
            arc_total += p.distance(prev_p);
            prev_p = p;
            prev_t = tan;
        };
        for (int k = 0; k <= m; ++k) {
            if (k > 0)
                for (int s = 1; s < 4; ++s) {
                    const double ts = a + (k - 1 + 0.25 * s) * h;
                    const Vector tv = seg.tangent_at(ts);
                    if (tv.magnitude() > 1e-12)
                        advance_rmf(seg.point_at(ts), tv.normalized());
                }
            const double t = k == m ? b : a + k * h;
            const std::vector<Vector> d = seg.evaluate(t, 3);
            const Point p(d[0][0], d[0][1], d[0][2]);
            const double speed = d[1].magnitude();
            require(speed > 1e-12, "The sweep's path has a stationary point");
            const Vector tan = d[1] * (1.0 / speed);
            if (si > 0 || k > 0)
                advance_rmf(p, tan);
            if (si == 0 || k > 0)
                stations.push_back({p, tan, r1, r2, arc_total});
            const double sa = tan.dot(d[2]);
            const Vector dt = (d[2] - tan * sa) * (1.0 / speed);
            const Vector ddt = (d[3] - tan * tan.dot(d[3]) - dt * (2.0 * sa)) * (1.0 / speed) - tan * dt.dot(dt);
            for (const auto& [px, py] : rim_samples)
                require(1.0 - (r1 * px + r2 * py).dot(dt) / speed > 1e-4, "A sweep folds over itself at a tight bend");
            const Point np = p, nr1(r1[0], r1[1], r1[2]), nr2(r2[0], r2[1], r2[2]);
            const Vector ndp = d[1], nddp = d[2];
            const Vector ndr1 = tan * (-r1.dot(dt)), nddr1 = tan * (-r1.dot(ddt)) - dt * r1.dot(dt);
            const Vector ndr2 = tan * (-r2.dot(dt)), nddr2 = tan * (-r2.dot(ddt)) - dt * r2.dot(dt);
            if (k > 0) {
                sp[k - 1] = {a + (k - 1) * h, a + k * h, kp, np, dp, ndp, ddp, nddp};
                sr1[k - 1] = {a + (k - 1) * h, a + k * h, kr1, nr1, dr1, ndr1, ddr1, nddr1};
                sr2[k - 1] = {a + (k - 1) * h, a + k * h, kr2, nr2, dr2, ndr2, ddr2, nddr2};
            }
            kp = np, dp = ndp, ddp = nddp;
            kr1 = nr1, dr1 = ndr1, ddr1 = nddr1;
            kr2 = nr2, dr2 = ndr2, ddr2 = nddr2;
        }
        const NurbsCurve cp = nurbs_hermite::quintic(sp), cr1 = nurbs_hermite::quintic(sr1), cr2 = nurbs_hermite::quintic(sr2);
        for (const std::vector<NurbsCurve>& loop : loops2d)
            for (const NurbsCurve& uc : loop) {
                NurbsSurface surf;
                surf.create_raw(3, uc.is_rational(), uc.order(), cp.order(), uc.cv_count(), cp.cv_count());
                for (int k = 0; k < uc.nurbsknot_count(); ++k)
                    surf.set_nurbsknot(0, k, uc.nurbsknot(k));
                for (int k = 0; k < cp.nurbsknot_count(); ++k)
                    surf.set_nurbsknot(1, k, cp.nurbsknot(k));
                std::vector<Point> net;
                for (int i = 0; i < uc.cv_count(); ++i) {
                    const Point q = uc.get_cv(i);
                    const double wi = uc.weight(i);
                    for (int j = 0; j < cp.cv_count(); ++j) {
                        const Point pr1 = cr1.get_cv(j), pr2 = cr2.get_cv(j);
                        const Point cv = cp.get_cv(j) + Vector(pr1[0], pr1[1], pr1[2]) * q[0] + Vector(pr2[0], pr2[1], pr2[2]) * q[1];
                        surf.set_cv_4d(i, j, cv[0] * wi, cv[1] * wi, cv[2] * wi, wi);
                        net.push_back(cv);
                    }
                }
                Vector n(0, 0, 0);
                for (const Point& p : net)
                    for (const Point& q : net)
                        if ((p - net[0]).cross(q - net[0]).magnitude() > n.magnitude())
                            n = (p - net[0]).cross(q - net[0]);
                bool flat = !uc.is_closed() && n.magnitude() > tolerance * tolerance;
                for (const Point& p : net)
                    flat = flat && std::abs((p - net[0]).dot(n.normalized())) < 1e-9;
                if (flat) {
                    std::array<NurbsCurve, 4> sides{surf.iso_curve(0, surf.domain(1).first), surf.iso_curve(1, surf.domain(0).second), surf.iso_curve(0, surf.domain(1).second), surf.iso_curve(1, surf.domain(0).first)};
                    sides[2].reverse();
                    sides[3].reverse();
                    std::vector<Curve> outline;
                    for (const NurbsCurve& side : sides)
                        if (!is_point(Curve(side), tolerance))
                            outline.push_back(Curve::recognized(side));
                    sheets.push_back(face(outline, {}, tolerance));
                } else
                    sheets.push_back(brep_sew::face(surf, tolerance));
            }
    }
    if (closed)
        require((r1 - r1_start).magnitude() <= 1e-4, "A closed space path twists the profile's frame");

    for (size_t i = 0; i < stations.size(); ++i)
        for (size_t j = i + 2; j < stations.size(); ++j) {
            if (stations[j].arc - stations[i].arc <= PI * r_max)
                continue;
            if (closed && arc_total - (stations[j].arc - stations[i].arc) <= PI * r_max)
                continue;
            if (stations[i].p.distance(stations[j].p) >= 2.0 * r_max)
                continue;
            const double slab = 0.5 * std::max(stations[j].arc - stations[j - 1].arc, tolerance);
            for (const auto& [px, py] : rim_samples) {
                const Point wp = stations[i].p + stations[i].r1 * px + stations[i].r2 * py;
                const Vector d = wp - stations[j].p;
                if (std::abs(d.dot(stations[j].t)) <= slab)
                    require(reg2d.state(Point(d.dot(stations[j].r1), d.dot(stations[j].r2), 0.0)) < 0, "The swept profile crosses another part of its path");
            }
        }

    if (!closed) {
        if (round) {
            const auto dome = [&](const Point& c, const Vector& out, const Vector& e1, const Vector& e2) {
                const NurbsCurve& uc = loops2d[0][0];
                NurbsSurface surf;
                surf.create_raw(3, true, uc.order(), 3, uc.cv_count(), 3);
                for (int k = 0; k < uc.nurbsknot_count(); ++k)
                    surf.set_nurbsknot(0, k, uc.nurbsknot(k));
                const double kv[4] = {0.0, 0.0, 1.0, 1.0};
                for (int k = 0; k < 4; ++k)
                    surf.set_nurbsknot(1, k, kv[k]);
                const double wv[3] = {1.0, std::sqrt(0.5), 1.0};
                for (int i = 0; i < uc.cv_count(); ++i) {
                    const Point q = uc.get_cv(i);
                    const double wi = uc.weight(i);
                    const Point eq = c + e1 * q[0] + e2 * q[1], pole = c + out * round_r;
                    const Point cvs[3] = {eq, eq + out * round_r, pole};
                    for (int j = 0; j < 3; ++j) {
                        const double w = wi * wv[j];
                        surf.set_cv_4d(i, j, cvs[j][0] * w, cvs[j][1] * w, cvs[j][2] * w, w);
                    }
                }
                return brep_sew::face(surf, tolerance);
            };
            sheets.push_back(dome(p_start, t_start * -1.0, r1_start, r2_start));
            sheets.push_back(dome(p_end, t_end, r1, r2));
        } else {
            const auto cap_at = [&](const Point& c, const Vector& e1, const Vector& e2) {
                std::vector<std::vector<Curve>> cap_loops;
                for (const std::vector<NurbsCurve>& loop : loops2d) {
                    cap_loops.emplace_back();
                    for (const NurbsCurve& uc : loop) {
                        NurbsCurve mapped = uc;
                        for (int i = 0; i < mapped.cv_count(); ++i) {
                            const Point q = mapped.get_cv(i), m = c + e1 * q[0] + e2 * q[1];
                            const double w = mapped.weight(i);
                            if (mapped.is_rational())
                                mapped.set_cv_4d(i, m[0] * w, m[1] * w, m[2] * w, w);
                            else
                                mapped.set_cv(i, m);
                        }
                        cap_loops.back().push_back(Curve::recognized(mapped));
                    }
                }
                return face(cap_loops[0], {cap_loops.begin() + 1, cap_loops.end()}, tolerance);
            };
            sheets.push_back(cap_at(p_start, r1_start, r2_start));
            sheets.push_back(cap_at(p_end, r1, r2));
        }
    }
    return brep_sew::solid(sheets, tolerance);
}

}

BRep along(const BRep& profile, const std::vector<Curve>& path, double tolerance, bool round, bool round_corners) {
    const int n = int(path.size()), nf = profile.face_count();
    require(n > 0, "A sweep needs a path");
    if (round || std::any_of(path.begin(), path.end(), [](const Curve& c) { return c.kind() != Curve::Kind::Line && c.kind() != Curve::Kind::Circle; }))
        return along_rmf(profile, path, tolerance, round);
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

    bool has_kink = false;
    for (int k = 0; k < n && !has_kink; ++k) {
        const bool last = !closed && k == n - 1;
        if (!last && kink(spans[k].out, spans[(k + 1) % n].in))
            has_kink = true;
    }
    if (round_corners && has_kink) {
        Xform place = Xform::identity();
        std::vector<BRep> runs, joints;
        for (int k = 0; k < n; ++k) {
            const Span& span = spans[k];
            const bool last = !closed && k == n - 1;
            const Vector after = last ? span.out : spans[(k + 1) % n].in;
            BRep section = profile;
            section.transform(place);
            runs.push_back(sweep(section, span.motion, tolerance));
            place = span.motion.end() * place;
            if (!last && kink(span.out, after)) {
                require(span.out.dot(after) > -1.0 + 1e-9, "A sweep's path turns straight back on itself");
                const Point c_pt = span.to;
                const Vector omega = span.out.cross(after).normalized();
                const double theta = std::atan2(span.out.cross(after).magnitude(), span.out.dot(after));
                const Vector outward = span.out.cross(omega).normalized();
                BRep end_sec = profile;
                end_sec.transform(place);
                const std::vector<std::vector<Curve>> loops = rim(end_sec);
                bool built_joint = false;
                if (loops.size() == 1 && loops[0].size() == 1) {
                    const Curve rec = Curve::recognized(loops[0][0].nurbs(), 1e-8);
                    if (rec.kind() == Curve::Kind::Circle && rec.origin().distance(c_pt) <= tolerance) {
                        const double r = rec.radius();
                        const BRep half_disk = face({arc(c_pt - omega * r, c_pt + outward * r, c_pt + omega * r), Curve::line(c_pt + omega * r, c_pt - omega * r)}, {}, tolerance);
                        joints.push_back(revolve(half_disk, c_pt, omega, theta, tolerance));
                        built_joint = true;
                    }
                }
                if (!built_joint && loops.size() == 1) {
                    std::vector<Point> poly;
                    bool all_lines = true;
                    for (const Curve& c : loops[0]) {
                        const Curve rec = Curve::recognized(c.nurbs(), 1e-8);
                        if (rec.kind() != Curve::Kind::Line) {
                            all_lines = false;
                            break;
                        }
                        poly.push_back(rec.point_at(rec.domain().first));
                    }
                    if (all_lines && poly.size() >= 3) {
                        std::vector<Point> clipped;
                        for (size_t i = 0; i < poly.size(); ++i) {
                            const Point &a = poly[i], &b = poly[(i + 1) % poly.size()];
                            const double da = (a - c_pt).dot(outward), db = (b - c_pt).dot(outward);
                            if (da >= -tolerance)
                                clipped.push_back(da < 0.0 ? a - outward * da : a);
                            if ((da > tolerance && db < -tolerance) || (da < -tolerance && db > tolerance))
                                clipped.push_back(a + (b - a) * (da / (da - db)));
                        }
                        std::vector<Point> clean;
                        for (const Point& p : clipped)
                            if (clean.empty() || clean.back().distance(p) > tolerance)
                                clean.push_back(p);
                        if (clean.size() >= 3 && clean.front().distance(clean.back()) <= tolerance)
                            clean.pop_back();
                        if (clean.size() >= 3) {
                            joints.push_back(revolve(face(polygon(clean), {}, tolerance), c_pt, omega, theta, tolerance));
                            built_joint = true;
                        } else
                            built_joint = true;
                    }
                }
                require(built_joint, "A round-cornered sweep takes a centered circular or polygonal profile");
                place = about(span.to, omega, theta) * place;
            }
        }
        BRep out = runs[0];
        const auto unite = [&](const BRep& part) {
            bop::Report rep;
            out = bop::apply(out, part, bop::Operation::Union, 0.0, &rep);
            require(rep.failure.empty(), ("A round-cornered sweep union failed: " + rep.failure).c_str());
        };
        for (size_t i = 1; i < runs.size(); ++i)
            unite(runs[i]);
        for (const BRep& j : joints)
            unite(j);
        brep_make::checked(out, "The round-cornered sweep");
        return out;
    }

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

BRep revolve_turn(const BRep& profile, const Point& origin, const Vector& axis, double angle, double tolerance) {
    require(axis.magnitude() > 0.0 && std::abs(angle) > 1e-12 && std::abs(angle) <= 2.0 * PI + 1e-12, "A revolution needs an axis and an angle of at most a whole turn");
    const bool whole = std::abs(angle) >= 2.0 * PI - 1e-12;
    return sweep(profile, {true, origin, axis.normalized() * (angle < 0.0 ? -1.0 : 1.0), whole ? 2.0 * PI : std::abs(angle), whole, true}, tolerance);
}

}
