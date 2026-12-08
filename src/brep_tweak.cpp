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

int normal_rank(const Point& x, const std::vector<const Surface*>& surfaces) {
    std::vector<Vector> ns;
    for (const Surface* s : surfaces) {
        Vector n(0, 0, 0);
        off(*s, x, &n);
        if (n.magnitude() > 0.5)
            ns.push_back(n.normalized());
    }
    if (ns.empty())
        return 0;
    int rank = 1;
    Vector e0 = ns[0], e1(0, 0, 0);
    for (const Vector& n : ns) {
        const Vector r1 = n - e0 * n.dot(e0);
        if (rank == 1 && r1.magnitude() > 1e-4) {
            e1 = r1.normalized();
            rank = 2;
        } else if (rank == 2) {
            const Vector r2 = r1 - e1 * r1.dot(e1);
            if (r2.magnitude() > 1e-4)
                return 3;
        }
    }
    return rank;
}

void jacobi3(double a[3][3], double v[3][3], double d[3]) {
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            v[i][j] = (i == j ? 1.0 : 0.0);
    for (int it = 0; it < 25; ++it) {
        int p = 0, q = 1;
        if (std::abs(a[0][2]) > std::abs(a[p][q])) { p = 0; q = 2; }
        if (std::abs(a[1][2]) > std::abs(a[p][q])) { p = 1; q = 2; }
        if (std::abs(a[p][q]) <= 1e-15)
            break;
        const double tau = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
        const double t = (tau >= 0.0 ? 1.0 : -1.0) / (std::abs(tau) + std::sqrt(1.0 + tau * tau));
        const double cs = 1.0 / std::sqrt(1.0 + t * t), sn = t * cs;
        const double app = a[p][p] - t * a[p][q], aqq = a[q][q] + t * a[p][q];
        a[p][p] = app; a[q][q] = aqq; a[p][q] = a[q][p] = 0.0;
        for (int r = 0; r < 3; ++r) {
            if (r != p && r != q) {
                const double arp = a[r][p], arq = a[r][q];
                a[r][p] = a[p][r] = cs * arp - sn * arq;
                a[r][q] = a[q][r] = sn * arp + cs * arq;
            }
            const double vrp = v[r][p], vrq = v[r][q];
            v[r][p] = cs * vrp - sn * vrq;
            v[r][q] = sn * vrp + cs * vrq;
        }
    }
    for (int i = 0; i < 3; ++i)
        d[i] = a[i][i];
}

/// The point nearest x on all the surfaces: three or more that cross there (or two where coplanar split faces share a vertex).
Point meet(Point x, const std::vector<const Surface*>& surfaces, int min_rank, double tolerance) {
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
        double v[3][3], lam[3];
        jacobi3(a, v, lam);
        int rank = 0;
        for (int k = 0; k < 3; ++k)
            if (lam[k] > 1e-7)
                ++rank;
        require(rank >= min_rank, "The faces at a vertex do not cross in a point");
        double dx[3] = {};
        for (int k = 0; k < 3; ++k) {
            if (lam[k] <= 1e-7)
                continue;
            const double vb = (v[0][k] * b[0] + v[1][k] * b[1] + v[2][k] * b[2]) / lam[k];
            for (int r = 0; r < 3; ++r)
                dx[r] += v[r][k] * vb;
        }
        x = x + Vector(dx[0], dx[1], dx[2]);
    }
    require(worst < 0.01 * tolerance, "A vertex finds no point on all its faces");
    return x;
}

/// Where a curve crosses or touches a surface, nearest its parameter t.
Point cross(const Curve& c, double t, const Surface& s, double tolerance) {
    double f = 1e300;
    for (int i = 0; i < 60 && std::abs(f) > 1e-14; ++i) {
        Vector n(0, 0, 0);
        f = off(s, c.point_at(t), &n);
        if (std::abs(f) <= 1e-14)
            break;
        const double slope = n.dot(c.evaluate(t, 1)[1]);
        if (std::abs(slope) <= 1e-12)
            break;
        t -= f / slope;
    }
    if (std::abs(f) >= 0.01 * tolerance && s.kind() == Surface::Kind::Sphere && c.kind() == Curve::Kind::Line) {
        const double tc = c.closest_parameter(s.origin());
        const double fc = off(s, c.point_at(tc));
        if (std::abs(fc) < 0.01 * tolerance) {
            t = tc;
            f = fc;
        }
    }
    require(std::abs(f) < 0.01 * tolerance, "An edge does not reach the face it should end on");
    return c.point_at(t);
}

bool rev_axis(const Surface& s, Point& o, Vector& z) {
    if (s.kind() == Surface::Kind::Cylinder || s.kind() == Surface::Kind::Cone || s.kind() == Surface::Kind::Torus) {
        o = s.origin();
        z = s.z().normalized();
        return true;
    }
    return false;
}

Curve coaxial_circle(const Surface& s0, const Surface& s1, const Vector& turn, const Point& start, double tolerance) {
    Point o(0, 0, 0);
    Vector z(0, 0, 1);
    if (!rev_axis(s0, o, z) && !rev_axis(s1, o, z)) {
        if (s0.kind() == Surface::Kind::Sphere && s1.kind() == Surface::Kind::Sphere) {
            const Vector d = s1.origin() - s0.origin();
            if (d.magnitude() <= 1e-12)
                return Curve();
            o = s0.origin();
            z = d.normalized();
        } else
            return Curve();
    }
    for (const Surface* s : {&s0, &s1}) {
        if (s->kind() == Surface::Kind::Sphere) {
            if ((s->origin() - o).cross(z).magnitude() > tolerance)
                return Curve();
        } else if (s->kind() == Surface::Kind::Cylinder || s->kind() == Surface::Kind::Cone || s->kind() == Surface::Kind::Torus) {
            if (s->z().cross(z).magnitude() > 1e-7 || (s->origin() - o).cross(z).magnitude() > tolerance)
                return Curve();
        } else
            return Curve();
    }
    const Point centre = o + z * (start - o).dot(z);
    const Vector rad = start - centre;
    const double r = rad.magnitude();
    if (r <= tolerance)
        return Curve();
    const Vector n = z * (z.dot(turn) < 0.0 ? -1.0 : 1.0);
    const Vector x = rad * (1.0 / r);
    Curve c = Curve::circle(centre, x, n.cross(x), r);
    return lies(c, s0, tolerance) && lies(c, s1, tolerance) ? c : Curve();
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

double seg_dist_sq(const Point& a0, const Point& a1, const Point& b0, const Point& b1) {
    const Vector u = a1 - a0, v = b1 - b0, w = a0 - b0;
    const double a = u.dot(u), b = u.dot(v), c = v.dot(v), d = u.dot(w), e = v.dot(w);
    const double D = a * c - b * b;
    double sc, sN, sD = D, tc, tN, tD = D;
    if (D < 1e-15) {
        sN = 0.0; sD = 1.0; tN = e; tD = c;
    } else {
        sN = b * e - c * d;
        tN = a * e - b * d;
        if (sN < 0.0) { sN = 0.0; tN = e; tD = c; }
        else if (sN > sD) { sN = sD; tN = e + b; tD = c; }
    }
    if (tN < 0.0) {
        tN = 0.0;
        if (-d < 0.0) sN = 0.0;
        else if (-d > a) sN = sD;
        else { sN = -d; sD = a; }
    } else if (tN > tD) {
        tN = tD;
        if ((-d + b) < 0.0) sN = 0.0;
        else if ((-d + b) > a) sN = sD;
        else { sN = -d + b; sD = a; }
    }
    sc = std::abs(sN) < 1e-15 ? 0.0 : sN / sD;
    tc = std::abs(tN) < 1e-15 ? 0.0 : tN / tD;
    const Vector dp = w + u * sc - v * tc;
    return dp.dot(dp);
}

bool edges_clear(const BRep& b, double tolerance) {
    const int ne = b.edge_count();
    std::vector<std::vector<Point>> samples(ne);
    for (int e = 0; e < ne; ++e) {
        if (b.m_edges[e].curve_3d_index < 0)
            continue;
        const Curve c = b.edge_curve(e);
        const Curve rec = c.kind() == Curve::Kind::Nurbs ? Curve::recognized(c.nurbs(), 1e-10) : c;
        const auto [t0, t1] = c.domain();
        const int n = rec.kind() == Curve::Kind::Line ? 1 : 16;
        samples[e].reserve(n + 1);
        for (int k = 0; k <= n; ++k)
            samples[e].push_back(c.point_at(t0 + (t1 - t0) * k / n));
    }
    const double eps2 = (0.5 * tolerance) * (0.5 * tolerance);
    for (int i = 0; i < ne; ++i) {
        if (samples[i].empty())
            continue;
        const BRepEdge& ei = b.m_edges[i];
        for (int j = i + 1; j < ne; ++j) {
            if (samples[j].empty())
                continue;
            const BRepEdge& ej = b.m_edges[j];
            const bool share_i0 = (ei.start_vertex == ej.start_vertex || ei.start_vertex == ej.end_vertex);
            const bool share_i1 = (ei.end_vertex == ej.start_vertex || ei.end_vertex == ej.end_vertex);
            const bool share_j0 = (ej.start_vertex == ei.start_vertex || ej.start_vertex == ei.end_vertex);
            const bool share_j1 = (ej.end_vertex == ei.start_vertex || ej.end_vertex == ei.end_vertex);
            for (size_t si = 0; si + 1 < samples[i].size(); ++si) {
                for (size_t sj = 0; sj + 1 < samples[j].size(); ++sj) {
                    if ((si == 0 && share_i0 && ((sj == 0 && share_j0) || (sj + 2 == samples[j].size() && share_j1)))
                        || (si + 2 == samples[i].size() && share_i1 && ((sj == 0 && share_j0) || (sj + 2 == samples[j].size() && share_j1)))) {
                        // Two distinct straight edges sharing one vertex must not overlap collinearly along the same ray.
                        if (samples[i].size() == 2 && samples[j].size() == 2) {
                            const Point& shared = (si == 0 && share_i0 && (ei.start_vertex == ej.start_vertex || ei.start_vertex == ej.end_vertex))
                                ? b.m_vertices[ei.start_vertex].point : b.m_vertices[ei.end_vertex].point;
                            const Point& oi = shared.distance(samples[i][0]) <= tolerance ? samples[i][1] : samples[i][0];
                            const Point& oj = shared.distance(samples[j][0]) <= tolerance ? samples[j][1] : samples[j][0];
                            const Vector di = (oi - shared).normalized(), dj = (oj - shared).normalized();
                            if (di.dot(dj) > 1.0 - 1e-9)
                                return false;
                        }
                        continue;
                    }
                    if (seg_dist_sq(samples[i][si], samples[i][si + 1], samples[j][sj], samples[j][sj + 1]) <= eps2)
                        return false;
                }
            }
        }
    }
    return true;
}

void widen_analytic(Surface& s, double reach) {
    if (s.kind() == Surface::Kind::Plane) {
        s.set_domain(0, -reach, reach);
        s.set_domain(1, -reach, reach);
    } else if (s.kind() == Surface::Kind::Cylinder) {
        const auto [v0, v1] = s.domain(1);
        s.set_domain(0, 0.0, TURN);
        s.set_domain(1, v0 - reach, v1 + reach);
    } else if (s.kind() == Surface::Kind::Sphere) {
        s.set_domain(0, 0.0, TURN);
        s.set_domain(1, -0.25 * TURN, 0.25 * TURN);
    } else if (s.kind() == Surface::Kind::Torus) {
        s.set_domain(0, 0.0, TURN);
        s.set_domain(1, 0.0, TURN);
    } else if (s.kind() == Surface::Kind::Cone) {
        const double sa = std::sin(s.minor());
        if (std::abs(sa) > 1e-9) {
            const double va = -s.radius() / sa;
            const auto [v0, v1] = s.domain(1);
            s.set_domain(0, 0.0, TURN);
            if (sa > 0.0)
                s.set_domain(1, va, std::max(v1, va) + reach);
            else
                s.set_domain(1, std::min(v0, va) - reach, va);
        }
    }
}

}

BRep replace(const BRep& solid, const std::map<int, Surface>& surfaces, const std::map<int, Curve>& curves, double tolerance) {
    require(solid.is_solid(), "Faces are replaced on a solid");
    const int nv = solid.vertex_count(), ne = solid.edge_count(), nf = solid.face_count();
    Point lo(1e300, 1e300, 1e300), hi(-1e300, -1e300, -1e300);
    for (const BRepVertex& v : solid.m_vertices)
        for (int d = 0; d < 3; ++d)
            lo[d] = std::min(lo[d], v.point[d]), hi[d] = std::max(hi[d], v.point[d]);
    for (const auto& [f, s] : surfaces)
        for (int d = 0; d < 3; ++d)
            lo[d] = std::min(lo[d], s.origin()[d]), hi[d] = std::max(hi[d], s.origin()[d]);
    const double reach = 4.0 * lo.distance(hi) + 100.0;
    std::vector<Surface> surface(nf), old_surface(nf);
    for (int f = 0; f < nf; ++f)
        old_surface[f] = surface[f] = solid.m_surfaces[solid.m_faces[f].surface_index];
    for (const auto& [f, s] : surfaces) {
        require(f >= 0 && f < nf && s.is_valid(), "A face to replace is not of the solid or its surface not valid");
        surface[f] = s;
    }
    for (int f = 0; f < nf; ++f)
        widen_analytic(surface[f], reach);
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
                // The same meridian/seam curve of the new surface: at the old one's parameter round the axis.
                const Surface before_rec = old_surface[f].kind() == Surface::Kind::Nurbs
                    ? Surface::recognized(old_surface[f].nurbs(), 1e-9)
                    : old_surface[f];
                const Surface& param_srf = before_rec.period(0) > 0.0 ? before_rec : surface[f];
                const auto [t0, t1] = old.domain();
                const auto [u, v0] = param_srf.closest_parameters(old.point_at(0.5 * (t0 + t1)));
                require(surface[f].period(0) > 0.0, "A seam is kept on a surface closed round an axis");
                if (surface[f].kind() == Surface::Kind::Sphere) {
                    const Vector eu = (surface[f].point_at(u, 0.0) - surface[f].origin()).normalized();
                    held[e] = Curve::circle(surface[f].origin(), eu, surface[f].z(), surface[f].radius(), -0.5 * TURN, 0.5 * TURN);
                } else if (surface[f].kind() == Surface::Kind::Torus) {
                    const Curve old_rec = old.kind() == Curve::Kind::Nurbs ? Curve::recognized(old.nurbs(), 1e-10) : old;
                    if (old_rec.kind() == Curve::Kind::Circle && before_rec.kind() == Surface::Kind::Torus
                        && std::abs(old_rec.radius() - before_rec.minor()) <= 1e-6 * (1.0 + before_rec.radius())) {
                        const Vector eu = ((surface[f].point_at(u, 0.0) - surface[f].origin()) - surface[f].z() * (surface[f].point_at(u, 0.0) - surface[f].origin()).dot(surface[f].z())).normalized();
                        held[e] = Curve::circle(surface[f].origin() + eu * surface[f].radius(), eu, surface[f].z(), surface[f].minor());
                    } else {
                        const Point pv = surface[f].point_at(0.0, v0);
                        const Point c = surface[f].origin() + surface[f].z() * (pv - surface[f].origin()).dot(surface[f].z());
                        held[e] = Curve::circle(c, surface[f].x(), surface[f].y(), pv.distance(c));
                    }
                } else {
                    const auto [vl, vh] = surface[f].domain(1);
                    const Point a = surface[f].point_at(u, vl), b = surface[f].point_at(u, vh);
                    require(a.distance(b) > 1e-12, "A seam is kept on a surface closed round an axis");
                    held[e] = Curve::line(a, b);
                }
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
            std::vector<const Surface*> all, before_all;
            for (int f : around[v]) {
                all.push_back(&surface[f]);
                before_all.push_back(&old_surface[f]);
            }
            require(all.size() >= 3, "A vertex between two faces has no curve to stay on");
            const int min_rank = std::max(1, std::min(3, normal_rank(point[v], before_all)));
            point[v] = meet(point[v], all, min_rank, tolerance);
            continue;
        }
        const Curve& c = held[holder];
        const double t = c.closest_parameter(point[v]);
        const Vector d = c.evaluate(t, 1)[1].normalized();
        int ends_on = -1, fallback_on = -1, second_holder = -1;
        for (int e = 0; e < ne; ++e)
            if (e != holder && held[e].is_valid() && (solid.m_edges[e].start_vertex == v || solid.m_edges[e].end_vertex == v))
                second_holder = e;
        double steepest = 1e-6;
        for (int f : around[v]) {
            if (f == beside[holder][0] || f == beside[holder][1])
                continue;
            fallback_on = f;
            Vector n(0, 0, 0);
            off(surface[f], c.point_at(t), &n);
            if (std::abs(n.dot(d)) > steepest)
                steepest = std::abs(n.dot(d)), ends_on = f;
        }
        if (ends_on < 0)
            ends_on = fallback_on;
        if (ends_on < 0 && around[v].size() == 1 && surface[around[v][0]].kind() == Surface::Kind::Sphere) {
            const Surface& sp = surface[around[v][0]];
            const double sgn = (point[v] - sp.origin()).dot(sp.z()) >= 0.0 ? 1.0 : -1.0;
            point[v] = sp.origin() + sp.z().normalized() * (sgn * sp.radius());
            continue;
        }
        if (ends_on < 0 && second_holder >= 0) {
            point[v] = c.point_at(t);
            continue;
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
        const Curve old_rec = old.kind() == Curve::Kind::Nurbs ? Curve::recognized(old.nurbs(), 1e-10) : old;
        const auto [t0, t1] = old.domain();
        Curve c;
        if (old.point_at(t0).distance(from) <= tolerance && old.point_at(t1).distance(to) <= tolerance && lies(old, s0, tolerance) && lies(old, s1, tolerance))
            c = old;
        else if (held[e].is_valid()) {
            const Curve h_rec = held[e].kind() == Curve::Kind::Nurbs ? Curve::recognized(held[e].nurbs(), 1e-10) : held[e];
            if (!closed && h_rec.kind() == Curve::Kind::Line) {
                require(from.distance(to) > tolerance && (to - from).dot(old.point_at(t1) - old.point_at(t0)) > 0.0,
                    "A moved seam shrinks to nothing or reverses direction");
                c = Curve::line(from, to);
            } else if (h_rec.kind() == Curve::Kind::Circle) {
                const Vector old_dir = old.evaluate(0.5 * (t0 + t1), 1)[1];
                const Point o = h_rec.origin();
                const double r = h_rec.radius();
                if (closed) {
                    const Vector x = (from - o).normalized();
                    Vector z = h_rec.z().normalized();
                    if (z.cross(x).dot(old.evaluate(t0, 1)[1]) < 0.0)
                        z = z * -1.0;
                    c = Curve::circle(o, x, z.cross(x), r);
                } else {
                    const Vector x = (from - o).normalized();
                    Vector z = h_rec.z().normalized();
                    Curve cand = Curve::circle(o, x, z.cross(x), r);
                    double w = Curve::wrapped(cand.closest_parameter(to), 0.0, TURN);
                    if (w <= 1e-12)
                        w += TURN;
                    if (cand.evaluate(0.5 * w, 1)[1].dot(old_dir) < 0.0) {
                        z = z * -1.0;
                        cand = Curve::circle(o, x, z.cross(x), r);
                        w = Curve::wrapped(cand.closest_parameter(to), 0.0, TURN);
                        if (w <= 1e-12)
                            w += TURN;
                    }
                    cand.set_domain(0.0, w);
                    c = cand;
                }
            }
        } else if (!closed && old_rec.kind() == Curve::Kind::Line) {
            require(from.distance(to) > tolerance && (to - from).dot(old.point_at(t1) - old.point_at(t0)) > 0.0,
                "A moved edge shrinks to nothing or reverses direction");
            c = Curve::line(from, to);
        } else {
            Vector turn = (old_rec.kind() == Curve::Kind::Circle || old_rec.kind() == Curve::Kind::Ellipse)
                ? old_rec.z()
                : (old.point_at(t0 + (t1 - t0) / 3.0) - old.point_at(t0)).cross(old.point_at(t0 + 2.0 * (t1 - t0) / 3.0) - old.point_at(t0 + (t1 - t0) / 3.0));
            if (turn.magnitude() > 1e-15) {
                turn = turn.normalized();
                const bool first = s0.kind() == Surface::Kind::Plane;
                if (first || s1.kind() == Surface::Kind::Plane)
                    c = conic(first ? s0 : s1, first ? s1 : s0, turn, from);
                else
                    c = coaxial_circle(s0, s1, turn, from, tolerance);
                if (c.is_valid() && !closed) {
                    const double a = c.domain().first, w = Curve::wrapped(c.closest_parameter(to), a, TURN);
                    c.set_domain(a, w > a + 1e-12 ? w : w + TURN);
                }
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
        const bool upgraded = old_surface[f].kind() == Surface::Kind::Nurbs && surface[f].kind() != Surface::Kind::Nurbs;
        std::vector<std::vector<brep_make::Use>> loops;
        for (const BRepRef& w : face.wires) {
            std::vector<brep_make::Use> loop;
            const std::vector<BRepRef> we = solid.wire_edges(w);
            if (upgraded && surface[f].kind() != Surface::Kind::Plane) {
                const int m = int(we.size());
                std::vector<Point> uv_from(m), uv_to(m);
                std::vector<bool> is_deg(m, false);
                Point prev(0, 0, 0);
                bool has_prev = false;
                for (int k = 0; k < m; ++k) {
                    const BRepRef& r = we[k];
                    const BRepEdge& edge = b.m_edges[r.index];
                    if (edge.curve_3d_index < 0) {
                        is_deg[k] = true;
                        continue;
                    }
                    const Curve ec = b.edge_curve(r.index);
                    const auto [e0, e1] = ec.domain();
                    const bool rev = (r.orientation == F) != out;
                    const double ts = rev ? e1 : e0, te = rev ? e0 : e1;
                    Point cur(0, 0, 0);
                    for (int j = 0; j <= 16; ++j) {
                        const auto [u, v] = surface[f].closest_parameters(ec.point_at(ts + (te - ts) * j / 16.0));
                        Point q(u, v, 0.0);
                        if (j == 0 && has_prev) {
                            for (int d = 0; d < 2; ++d)
                                if (const double period = surface[f].period(d); period > 0.0)
                                    q[d] += std::round((prev[d] - q[d]) / period) * period;
                        } else if (j > 0) {
                            for (int d = 0; d < 2; ++d)
                                if (const double period = surface[f].period(d); period > 0.0)
                                    q[d] += std::round((cur[d] - q[d]) / period) * period;
                        }
                        cur = q;
                        if (j == 0)
                            uv_from[k] = cur;
                    }
                    uv_to[k] = prev = cur;
                    has_prev = true;
                }
                for (int k = 0; k < m; ++k) {
                    if (!is_deg[k])
                        continue;
                    const int prv = (k + m - 1) % m, nxt = (k + 1) % m;
                    const auto [up, vp] = surface[f].closest_parameters(b.m_vertices[b.m_edges[we[k].index].start_vertex].point);
                    (void)up;
                    uv_from[k] = Point(!is_deg[prv] ? uv_to[prv][0] : 0.0, vp, 0.0);
                    double u_end = !is_deg[nxt] ? uv_from[nxt][0] : uv_from[k][0] + surface[f].period(0);
                    if (const double period = surface[f].period(0); period > 0.0 && std::abs(u_end - uv_from[k][0]) < 1e-6 && m == 1)
                        u_end += period;
                    uv_to[k] = Point(u_end, vp, 0.0);
                }
                for (int k = 0; k < m; ++k) {
                    const BRepRef& r = we[k];
                    loop.push_back({r.index, out ? r.orientation : brep_reverse(r.orientation), uv_from[k], uv_to[k], is_deg[k]});
                }
            } else {
                for (const BRepRef& r : we) {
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
    require(edges_clear(b, tolerance), "Moved faces cross or overlap another edge of the solid");
    return b;
}

BRep move(const BRep& solid, const std::map<int, double>& distances, double tolerance) {
    std::map<int, Surface> surfaces;
    for (int f = 0; f < solid.face_count(); ++f) {
        const Surface& raw = solid.m_surfaces[solid.m_faces[f].surface_index];
        if (raw.kind() == Surface::Kind::Nurbs) {
            Surface rec = Surface::recognized(raw.nurbs(), 1e-9);
            if (rec.kind() == Surface::Kind::Plane || rec.kind() == Surface::Kind::Cylinder
                || rec.kind() == Surface::Kind::Sphere || rec.kind() == Surface::Kind::Cone
                || rec.kind() == Surface::Kind::Torus) {
                const auto [u0, u1] = raw.domain(0);
                const auto [v0, v1] = raw.domain(1);
                const Point pm = raw.point_at(0.5 * (u0 + u1), 0.5 * (v0 + v1));
                const Vector nr = raw.normal_at(0.5 * (u0 + u1), 0.5 * (v0 + v1));
                const auto [ur, vr] = rec.closest_parameters(pm);
                if (nr.magnitude() > 0.5 && rec.normal_at(ur, vr).dot(nr) < 0.0)
                    rec.reverse(0);
                surfaces[f] = rec;
            }
        }
    }
    for (const auto& [f, d] : distances) {
        require(f >= 0 && f < solid.face_count(), "A face to move is not of the solid");
        const Surface s = surfaces.count(f) ? surfaces.at(f) : solid.m_surfaces[solid.m_faces[f].surface_index];
        const double out = (solid.face_orientation(f) == F ? 1.0 : -1.0) * d, away = out * (s.right_handed() ? 1.0 : -1.0);
        if (s.kind() == Surface::Kind::Plane)
            surfaces[f] = s.transformed(Xform::translation(s.normal_at(0, 0)[0] * out, s.normal_at(0, 0)[1] * out, s.normal_at(0, 0)[2] * out));
        else if (s.kind() == Surface::Kind::Cylinder || s.kind() == Surface::Kind::Sphere) {
            const double k = (s.radius() + away) / s.radius();
            require(k * s.radius() > tolerance, "A face moved past its own axis");
            const Point o = s.origin();
            surfaces[f] = s.transformed(Xform::translation(o[0], o[1], o[2]) * (Xform::scale_xyz(k, k, k) * Xform::translation(-o[0], -o[1], -o[2])));
        } else if (s.kind() == Surface::Kind::Cone) {
            const double shift = away / std::sin(s.minor()), dv = away / std::tan(s.minor());
            Surface moved = s.transformed(Xform::translation(-s.z()[0] * shift, -s.z()[1] * shift, -s.z()[2] * shift));
            const auto [v0, v1] = moved.domain(1);
            moved.set_domain(1, std::min(v0, v0 + dv) - std::abs(dv) - 1.0, std::max(v1, v1 + dv) + std::abs(dv) + 1.0);
            surfaces[f] = moved;
        } else if (s.kind() == Surface::Kind::Torus) {
            const double r_new = s.minor() + away;
            require(r_new > tolerance && r_new < s.radius() - tolerance, "A torus face moved past its tube or axis");
            Surface moved = Surface::torus(s.origin(), s.z(), s.x(), s.radius(), r_new,
                {s.domain(0).first, s.domain(0).second, s.domain(1).first, s.domain(1).second});
            if (moved.right_handed() != s.right_handed())
                moved.reverse(0);
            surfaces[f] = moved;
        } else
            throw std::runtime_error("A face is moved on an analytic surface");
    }
    return replace(solid, surfaces, {}, tolerance);
}

}
