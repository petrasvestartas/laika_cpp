#include "brep_tweak.h"
#include "brep_make.h"
#include "xform.h"
#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>

namespace laika_cpp::brep_tweak {
namespace {

constexpr BRepOrientation F = BRepOrientation::Forward, R = BRepOrientation::Reversed;
constexpr double TURN = 2.0 * 3.14159265358979323846;

void require(bool ok, const std::string& why) {
    if (!ok)
        throw std::runtime_error(why);
}

/// The distance of a point from a surface along its normal there.
double off(const Surface& s, const Point& x, Vector* normal = nullptr) {
    const auto [u, v] = s.closest_parameters(x);
    const Vector n = s.normal_at(u, v);
    if (normal)
        *normal = n;
    return (x - s.point_at(u, v)).dot(n);
}

bool lies(const Curve& c, const Surface& s, double tolerance) {
    const auto [t0, t1] = c.domain();
    for (int k = 0; k <= 8; ++k)
        if (std::abs(off(s, c.point_at(t0 + (t1 - t0) * k / 8))) > tolerance)
            return false;
    return true;
}

/// The point nearest x on all the surfaces: three or more that cross there.
Point meet(Point x, const std::vector<const Surface*>& surfaces, double tolerance) {
    double worst = 1e300;
    for (int i = 0; i < 60 && worst > 1e-14; ++i) {
        double a[3][3] = {}, b[3] = {};
        worst = 0.0;
        for (const Surface* s : surfaces) {
            Vector n(0, 0, 0);
            const double f = off(*s, x, &n);
            worst = std::max(worst, std::abs(f));
            for (int r = 0; r < 3; ++r) {
                b[r] -= f * n[r];
                for (int c = 0; c < 3; ++c)
                    a[r][c] += n[r] * n[c];
            }
        }
        const double det = a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0]) + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]);
        require(std::abs(det) > 1e-10, "The faces at a vertex do not cross in a point");
        const auto solved = [&](int k) {
            double m[3][3];
            for (int r = 0; r < 3; ++r)
                for (int c = 0; c < 3; ++c)
                    m[r][c] = c == k ? b[r] : a[r][c];
            return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])) / det;
        };
        x = x + Vector(solved(0), solved(1), solved(2));
    }
    require(worst < 0.01 * tolerance, "A vertex finds no point on all its faces");
    return x;
}

/// Where a curve crosses a surface, nearest its parameter t.
Point cross(const Curve& c, double t, const Surface& s, double tolerance) {
    double f = 1e300;
    for (int i = 0; i < 60 && std::abs(f) > 1e-14; ++i) {
        Vector n(0, 0, 0);
        f = off(s, c.point_at(t), &n);
        const double slope = n.dot(c.evaluate(t, 1)[1]);
        require(std::abs(slope) > 1e-12, "An edge runs along the face it should end on");
        t -= f / slope;
    }
    require(std::abs(f) < 0.01 * tolerance, "An edge does not reach the face it should end on");
    return c.point_at(t);
}

/// The circle or ellipse a plane cuts from a cylinder, a sphere or (square to its axis) a cone, turning as `turn` does and starting at `start`; invalid where it is none of these.
Curve conic(const Surface& plane, const Surface& other, const Vector& turn, const Point& start) {
    const Vector n = plane.z() * (plane.z().dot(turn) < 0.0 ? -1.0 : 1.0), axis = other.z();
    const double lean = axis.dot(n);
    Point centre = other.origin();
    double major = 0.0, minor = 0.0;
    if (other.kind() == Surface::Kind::Sphere) {
        const double d = (plane.origin() - centre).dot(n);
        if (std::abs(d) >= other.radius())
            return Curve();
        centre = centre + n * d;
        major = minor = std::sqrt(other.radius() * other.radius() - d * d);
    } else if (other.kind() == Surface::Kind::Cylinder || (other.kind() == Surface::Kind::Cone && std::abs(std::abs(lean) - 1.0) < 1e-12)) {
        if (std::abs(lean) < 1e-9)
            return Curve();
        const double h = (plane.origin() - centre).dot(n) / lean;
        centre = centre + axis * h;
        minor = other.kind() == Surface::Kind::Cylinder ? other.radius() : other.radius() + h * std::tan(other.minor());
        major = minor / std::abs(lean);
    } else
        return Curve();
    if (minor <= 0.0)
        return Curve();
    if (major - minor < 1e-12 * major) {
        const Vector x = (start - centre).normalized();
        return Curve::circle(centre, x, n.cross(x), minor);
    }
    const Vector y = axis.cross(n).normalized(), x = y.cross(n);
    Curve whole = Curve::ellipse(centre, x, y, major, minor);
    const double t = whole.closest_parameter(start);
    return Curve::ellipse(centre, x, y, major, minor, t, t + TURN);
}

}

BRep replace(const BRep& solid, const std::map<int, Surface>& surfaces, const std::map<int, Curve>& curves, double tolerance) {
    require(solid.is_solid(), "Faces are replaced on a solid");
    const int nv = solid.vertex_count(), ne = solid.edge_count(), nf = solid.face_count();
    std::vector<Surface> surface(nf);
    for (int f = 0; f < nf; ++f)
        surface[f] = solid.m_surfaces[solid.m_faces[f].surface_index];
    for (const auto& [f, s] : surfaces) {
        require(f >= 0 && f < nf && s.is_valid(), "A face to replace is not of the solid or its surface not valid");
        surface[f] = s;
    }
    // The faces beside each edge; the curve a vertex is held on: a named one, or a seam's line on its face.
    std::vector<std::vector<int>> beside(ne), around(nv);
    std::vector<Curve> held(ne);
    for (int e = 0; e < ne; ++e) {
        if (solid.m_edges[e].curve_3d_index < 0)
            continue;
        for (const BRepRef& f : solid.edge_faces(e))
            beside[e].push_back(f.index);
        require(beside[e].size() == 2, "An edge of the solid is not between two faces");
        for (int v : {solid.m_edges[e].start_vertex, solid.m_edges[e].end_vertex})
            for (int f : beside[e])
                if (std::find(around[v].begin(), around[v].end(), f) == around[v].end())
                    around[v].push_back(f);
        const Curve old = solid.edge_curve(e);
        if (curves.count(e))
            held[e] = curves.at(e);
        else if (beside[e][0] == beside[e][1]) {
            const int f = beside[e][0];
            if (!surfaces.count(f))
                held[e] = old;
            else {
                // The same line of the new surface: at the old one's parameter round the axis.
                const Surface& before = solid.m_surfaces[solid.m_faces[f].surface_index];
                const auto [t0, t1] = old.domain();
                const auto [u, v0] = before.closest_parameters(old.point_at(0.5 * (t0 + t1)));
                const Point a = surface[f].point_at(u, 0.0), b = surface[f].point_at(u, 1.0);
                require(before.period(0) > 0.0 && surface[f].period(0) > 0.0 && a.distance(b) > 1e-12, "A seam is kept on a surface closed round an axis");
                held[e] = Curve::line(a, b);
            }
        }
    }
    std::vector<Point> point(nv);
    for (int v = 0; v < nv; ++v) {
        point[v] = solid.m_vertices[v].point;
        if (std::none_of(around[v].begin(), around[v].end(), [&](int f) { return surfaces.count(f) > 0; }))
            continue;
        int holder = -1;
        for (int e = 0; e < ne && holder < 0; ++e)
            if (held[e].is_valid() && (solid.m_edges[e].start_vertex == v || solid.m_edges[e].end_vertex == v))
                holder = e;
        if (holder < 0) {
            std::vector<const Surface*> all;
            for (int f : around[v])
                all.push_back(&surface[f]);
            require(all.size() >= 3, "A vertex between two faces has no curve to stay on");
            point[v] = meet(point[v], all, tolerance);
            continue;
        }
        const Curve& c = held[holder];
        const double t = c.closest_parameter(point[v]);
        const Vector d = c.evaluate(t, 1)[1].normalized();
        int ends_on = -1;
        double steepest = 1e-6;
        for (int f : around[v]) {
            Vector n(0, 0, 0);
            off(surface[f], c.point_at(t), &n);
            if (f != beside[holder][0] && f != beside[holder][1] && std::abs(n.dot(d)) > steepest)
                steepest = std::abs(n.dot(d)), ends_on = f;
        }
        require(ends_on >= 0, "An edge held on its curve ends on no face");
        point[v] = cross(c, t, surface[ends_on], tolerance);
    }
    BRep b;
    for (int f = 0; f < nf; ++f)
        b.add_surface(surface[f]);
    for (int v = 0; v < nv; ++v)
        b.add_vertex(point[v], solid.m_vertices[v].tolerance);
    for (int e = 0; e < ne; ++e) {
        const BRepEdge& edge = solid.m_edges[e];
        if (edge.curve_3d_index < 0) {
            b.add_edge(-1, edge.start_vertex, edge.end_vertex, edge.tolerance);
            continue;
        }
        const Point &from = point[edge.start_vertex], &to = point[edge.end_vertex];
        const bool closed = edge.start_vertex == edge.end_vertex;
        const Surface &s0 = surface[beside[e][0]], &s1 = surface[beside[e][1]];
        const Curve old = solid.edge_curve(e);
        const auto [t0, t1] = old.domain();
        Curve c;
        if (old.point_at(t0).distance(from) <= tolerance && old.point_at(t1).distance(to) <= tolerance && lies(old, s0, tolerance) && lies(old, s1, tolerance))
            c = old;
        else if (!closed && old.kind() == Curve::Kind::Line)
            c = Curve::line(from, to);
        else if (old.kind() == Curve::Kind::Circle || old.kind() == Curve::Kind::Ellipse) {
            const bool first = s0.kind() == Surface::Kind::Plane;
            if (first || s1.kind() == Surface::Kind::Plane)
                c = conic(first ? s0 : s1, first ? s1 : s0, old.z(), from);
            if (c.is_valid() && !closed) {
                const double a = c.domain().first, w = Curve::wrapped(c.closest_parameter(to), a, TURN);
                c.set_domain(a, w > a + 1e-12 ? w : w + TURN);
            }
        }
        require(c.is_valid() && lies(c, s0, tolerance) && lies(c, s1, tolerance) && c.point_at(c.domain().first).distance(from) <= tolerance && c.point_at(c.domain().second).distance(to) <= tolerance,
                "An edge finds no curve where its faces now cross");
        b.add_edge(b.add_curve_3d(c), edge.start_vertex, edge.end_vertex, edge.tolerance);
    }
    // Each face keeps its loops; a use's parameters stay on the turn of the period its old pcurve was on.
    std::vector<BRepRef> made(nf);
    for (int f = 0; f < nf; ++f) {
        const BRepFace& face = solid.m_faces[f];
        const bool out = solid.face_orientation(f) == F;
        std::vector<std::vector<brep_make::Use>> loops;
        for (const BRepRef& w : face.wires) {
            std::vector<brep_make::Use> loop;
            for (const BRepRef& r : solid.wire_edges(w)) {
                const BRepEdge& edge = solid.m_edges[r.index];
                const auto use = std::find_if(edge.pcurves.begin(), edge.pcurves.end(), [&](const BRepCurveOnSurface& p) { return p.surface_index == face.surface_index; });
                require(use != edge.pcurves.end(), "An edge of the solid has no pcurve on its face");
                const Curve2d pc = solid.pcurve(*use, r.orientation == R && use->curve_2d_index_2 >= 0);
                const auto at = [&](bool end) {
                    const Point before = pc.point_at(end ? pc.domain().second : pc.domain().first);
                    const auto [u, v] = surface[f].closest_parameters(point[end ? edge.end_vertex : edge.start_vertex]);
                    Point uv(edge.curve_3d_index < 0 ? before[0] : u, v, 0.0);
                    for (int d = 0; d < 2; ++d)
                        if (const double period = surface[f].period(d); period > 0.0)
                            uv[d] += std::round((before[d] - uv[d]) / period) * period;
                    return uv;
                };
                const bool forward = r.orientation == F;
                loop.push_back({r.index, out ? r.orientation : brep_reverse(r.orientation), at(forward == out ? false : true), at(forward == out ? true : false), edge.curve_3d_index < 0});
            }
            if (!out)
                std::reverse(loop.begin(), loop.end());
            loops.push_back(loop);
        }
        made[f] = brep_make::face(b, f, loops, tolerance);
    }
    for (const BRepSolid& s : solid.m_solids) {
        std::vector<BRepRef> shells;
        for (const BRepRef& sh : s.shells) {
            std::vector<BRepRef> faces;
            for (const BRepRef& f : solid.m_shells[sh.index].faces)
                faces.push_back(made[f.index]);
            shells.push_back({b.add_shell(faces), sh.orientation});
        }
        b.add_solid(shells);
    }
    brep_make::checked(b, "A solid with faces replaced");
    return b;
}

BRep move(const BRep& solid, const std::map<int, double>& distances, double tolerance) {
    std::map<int, Surface> surfaces;
    for (const auto& [f, d] : distances) {
        require(f >= 0 && f < solid.face_count(), "A face to move is not of the solid");
        const Surface& s = solid.m_surfaces[solid.m_faces[f].surface_index];
        const double out = (solid.face_orientation(f) == F ? 1.0 : -1.0) * d, away = out * (s.right_handed() ? 1.0 : -1.0);
        if (s.kind() == Surface::Kind::Plane)
            surfaces[f] = s.transformed(Xform::translation(s.normal_at(0, 0)[0] * out, s.normal_at(0, 0)[1] * out, s.normal_at(0, 0)[2] * out));
        else if (s.kind() == Surface::Kind::Cylinder || s.kind() == Surface::Kind::Sphere) {
            // The same surface scaled about a point of its axis: its frame and its hand stay.
            const double k = (s.radius() + away) / s.radius();
            require(k * s.radius() > tolerance, "A face moved past its own axis");
            const Point o = s.origin();
            surfaces[f] = s.transformed(Xform::translation(o[0], o[1], o[2]) * (Xform::scale_xyz(k, k, k) * Xform::translation(-o[0], -o[1], -o[2])));
        } else
            throw std::runtime_error("A face is moved on a plane, a cylinder or a sphere");
    }
    return replace(solid, surfaces, {}, tolerance);
}

}
