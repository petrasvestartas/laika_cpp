#include "brep_tweak.h"
#include "bop.h"
#include "brep_check.h"
#include "brep_classify.h"
#include "brep_make.h"
#include "brep_near.h"
#include "xform.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <optional>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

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
            Vector turn = (old.point_at(t0 + (t1 - t0) / 3.0) - old.point_at(t0)).cross(old.point_at(t0 + 2.0 * (t1 - t0) / 3.0) - old.point_at(t0 + (t1 - t0) / 3.0));
            if (turn.magnitude() <= 1e-15 && (old_rec.kind() == Curve::Kind::Circle || old_rec.kind() == Curve::Kind::Ellipse))
                turn = old_rec.z();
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

namespace {

std::map<int, Surface> recognize_analytic_surfaces(const BRep& solid, double tol = 1e-8) {
    std::map<int, Surface> surfaces;
    for (int f = 0; f < solid.face_count(); ++f) {
        const Surface& raw = solid.m_surfaces[solid.m_faces[f].surface_index];
        if (raw.kind() == Surface::Kind::Nurbs) {
            Surface rec = Surface::recognized(raw.nurbs(), tol);
            if (rec.kind() == Surface::Kind::Plane || rec.kind() == Surface::Kind::Cylinder
                || rec.kind() == Surface::Kind::Sphere || rec.kind() == Surface::Kind::Cone
                || rec.kind() == Surface::Kind::Torus) {
                Point pm;
                Vector out_n;
                if (brep_near::face_interior_sample(solid, f, pm, out_n)) {
                    const double sgn = solid.face_orientation(f) == F ? 1.0 : -1.0;
                    const Vector nr = out_n * sgn;
                    const auto [ur, vr] = rec.closest_parameters(pm);
                    if (nr.magnitude() > 0.5 && rec.normal_at(ur, vr).dot(nr) < 0.0)
                        rec.reverse(0);
                } else {
                    const auto [u0, u1] = raw.domain(0);
                    const auto [v0, v1] = raw.domain(1);
                    const Point p0 = raw.point_at(0.5 * (u0 + u1), 0.5 * (v0 + v1));
                    const Vector nr = raw.normal_at(0.5 * (u0 + u1), 0.5 * (v0 + v1));
                    const auto [ur, vr] = rec.closest_parameters(p0);
                    if (nr.magnitude() > 0.5 && rec.normal_at(ur, vr).dot(nr) < 0.0)
                        rec.reverse(0);
                }
                surfaces[f] = rec;
            }
        }
    }
    return surfaces;
}

BRep bop_op(const BRep& a, const BRep& b, bop::Operation op) {
    bop::Report report;
    BRep out = bop::apply(a, b, op, 0.0, &report);
    require(report.failure.empty(), "Boolean operation failed: " + report.failure);
    return out;
}

Xform z_to_dir(const Vector& dir) {
    const Vector d = dir.normalized();
    if (d[2] > 1.0 - 1e-15)
        return Xform::identity();
    if (d[2] < -1.0 + 1e-15)
        return Xform::rotation_x(0.5 * TURN);
    return Xform::rotation(Vector(-d[1], d[0], 0.0), std::atan2(std::hypot(d[0], d[1]), d[2]));
}

Vector face_outward_at(const BRep& b, int f, const Point& p) {
    const Surface& s = b.m_surfaces[b.m_faces[f].surface_index];
    const auto [u, v] = s.closest_parameters(p);
    Vector n = s.normal_at(u, v);
    if (n.magnitude() < 0.5) {
        Point pm;
        Vector nm;
        if (brep_near::face_interior_sample(b, f, pm, nm))
            return nm.normalized();
    }
    return n.normalized() * (b.face_orientation(f) == F ? 1.0 : -1.0);
}

bool point_in_face(const brep_classify::Solid& cls, const BRep& b, int f, const Point& p, double tol) {
    const Surface& raw = b.m_surfaces[b.m_faces[f].surface_index];
    const auto [u0, v0] = raw.closest_parameters(p);
    if (raw.point_at(u0, v0).distance(p) > tol)
        return false;
    const double p0 = raw.period(0), p1 = raw.period(1);
    const std::vector<int> ks = p0 > 0.0 ? std::vector<int>{0, -1, 1} : std::vector<int>{0};
    const std::vector<int> js = p1 > 0.0 ? std::vector<int>{0, -1, 1} : std::vector<int>{0};
    for (int k : ks)
        for (int j : js) {
            const brep_classify::State st = brep_classify::face_uv(cls, f, Point(u0 + k * p0, v0 + j * p1, 0.0), tol);
            if (st == brep_classify::State::Inside || st == brep_classify::State::Boundary)
                return true;
        }
    return false;
}

bool point_strictly_in_face(const brep_classify::Solid& cls, const BRep& b, int f, const Point& p, double tol) {
    const Surface& raw = b.m_surfaces[b.m_faces[f].surface_index];
    const auto [u0, v0] = raw.closest_parameters(p);
    if (raw.point_at(u0, v0).distance(p) > tol)
        return false;
    const double p0 = raw.period(0), p1 = raw.period(1);
    const std::vector<int> ks = p0 > 0.0 ? std::vector<int>{0, -1, 1} : std::vector<int>{0};
    const std::vector<int> js = p1 > 0.0 ? std::vector<int>{0, -1, 1} : std::vector<int>{0};
    for (int k : ks)
        for (int j : js)
            if (brep_classify::face_uv(cls, f, Point(u0 + k * p0, v0 + j * p1, 0.0), tol) == brep_classify::State::Inside)
                return true;
    return false;
}

BRep move_slabbed(const BRep& solid, const std::map<int, double>& distances, double tolerance) {
    const brep_classify::Solid cls(solid, false);
    for (int e = 0; e < solid.edge_count(); ++e) {
        if (solid.m_edges[e].curve_3d_index < 0 || solid.m_edges[e].degenerated)
            continue;
        const std::vector<BRepRef> ef = solid.edge_faces(e);
        require(ef.size() == 2, "Moving faces on non-manifold edge");
        const int f = ef[0].index, g = ef[1].index;
        const double df = distances.count(f) ? distances.at(f) : 0.0;
        const double dg = distances.count(g) ? distances.at(g) : 0.0;
        if (f == g || (df == 0.0 && dg == 0.0))
            continue;
        const Curve ec = solid.edge_curve(e);
        const auto [t0, t1] = ec.domain();
        if (df != 0.0 && dg != 0.0) {
            require(std::abs(df - dg) <= 1e-12, "Moving adjacent faces by unequal distances whose slabs do not make the moved solid");
            BRepOrientation co_ori = F;
            for (const BRepRef& wr : solid.m_faces[f].wires)
                for (const BRepRef& r : solid.wire_edges(wr))
                    if (r.index == e)
                        co_ori = r.orientation;
            const double dir_sgn = (co_ori == F) == (solid.face_orientation(f) == F) ? 1.0 : -1.0;
            for (int k = 0; k <= 4; ++k) {
                const double t = t0 + (t1 - t0) * k / 4.0;
                const Point p = ec.point_at(t);
                const Vector te = ec.evaluate(t, 1)[1].normalized() * dir_sgn;
                const Vector nf = face_outward_at(solid, f, p), ng = face_outward_at(solid, g, p);
                const double turn_dot = te.cross(nf).dot(ng);
                const bool tangent = nf.cross(ng).magnitude() <= 1e-4;
                const bool sharp_ok = df < 0.0 ? (turn_dot > 1e-5) : (turn_dot < -1e-5);
                require(tangent || sharp_ok, "Moving faces whose slabs do not make the moved solid");
            }
        } else {
            for (int k = 0; k <= 4; ++k) {
                const Point p = ec.point_at(t0 + (t1 - t0) * k / 4.0);
                require(std::abs(face_outward_at(solid, f, p).dot(face_outward_at(solid, g, p))) <= 1e-4,
                    "Moving faces whose slabs do not meet stationary neighbors square");
            }
            const int moved = df != 0.0 ? f : g, stays = df != 0.0 ? g : f;
            const double d = df != 0.0 ? df : dg;
            bool whole = false;
            for (const BRepRef& wr : solid.m_faces[stays].wires) {
                const std::vector<BRepRef> wes = solid.wire_edges(wr);
                bool has_e = false, all_eq = true;
                for (const BRepRef& r : wes) {
                    if (r.index == e)
                        has_e = true;
                    if (solid.m_edges[r.index].degenerated || solid.m_edges[r.index].curve_3d_index < 0)
                        continue;
                    bool ok_h = false;
                    for (const BRepRef& kf : solid.edge_faces(r.index))
                        if (kf.index != stays && distances.count(kf.index) && std::abs(distances.at(kf.index) - d) <= 1e-12)
                            ok_h = true;
                    if (!ok_h)
                        all_eq = false;
                }
                if (has_e && all_eq)
                    whole = true;
            }
            const double dom_tol = std::max(10.0 * tolerance, 1e-5);
            for (int k = 0; k <= 4; ++k) {
                const Point p = ec.point_at(t0 + (t1 - t0) * k / 4.0);
                const Vector n = face_outward_at(solid, moved, p);
                const bool out_end = !point_in_face(cls, solid, stays, p + n * d, dom_tol);
                if (!out_end)
                    continue;
                bool any_in = false;
                if (whole) {
                    for (int j = 1; j < 8; ++j)
                        if (point_in_face(cls, solid, stays, p + n * (d * j / 8.0), dom_tol))
                            any_in = true;
                }
                require(whole && !any_in, "A face moved past the face it meets");
            }
        }
    }
    std::vector<BRep> grow, cut;
    for (const auto& [f, d] : distances) {
        if (std::abs(d) <= tolerance)
            continue;
        if (d > 0.0)
            grow.push_back(brep_near::slab(solid, f, d, tolerance));
        else
            cut.push_back(brep_near::slab(solid, f, d, tolerance));
    }
    BRep out = solid;
    for (const BRep& g : grow)
        out = bop_op(out, g, bop::Operation::Union);
    if (!cut.empty()) {
        BRep rem = cut[0];
        for (size_t i = 1; i < cut.size(); ++i)
            rem = bop_op(rem, cut[i], bop::Operation::Union);
        out = bop_op(out, rem, bop::Operation::Difference);
    }
    require(out.face_count() > 0 && out.is_solid(), "Moved slabs did not build a valid solid");
    return out;
}

BRep solids_of(const BRep& brep, const std::vector<int>& keep_sids) {
    BRep part;
    std::map<int, int> surf_map, c3_map, c2_map, v_map, e_map, f_map;
    const auto map_v = [&](int v) {
        if (v < 0)
            return -1;
        auto [it, added] = v_map.emplace(v, int(part.m_vertices.size()));
        if (added)
            part.m_vertices.push_back(brep.m_vertices[v]);
        return it->second;
    };
    const auto map_s = [&](int s) {
        auto [it, added] = surf_map.emplace(s, int(part.m_surfaces.size()));
        if (added)
            part.m_surfaces.push_back(brep.m_surfaces[s]);
        return it->second;
    };
    const auto map_c2 = [&](int c) {
        if (c < 0)
            return -1;
        auto [it, added] = c2_map.emplace(c, int(part.m_curves_2d.size()));
        if (added)
            part.m_curves_2d.push_back(brep.m_curves_2d[c]);
        return it->second;
    };
    for (int sid : keep_sids)
        for (const BRepRef& sh : brep.m_solids[sid].shells)
            for (const BRepRef& fr : brep.m_shells[sh.index].faces)
                map_s(brep.m_faces[fr.index].surface_index);
    for (int sid : keep_sids) {
        std::vector<BRepRef> shells;
        for (const BRepRef& sh : brep.m_solids[sid].shells) {
            std::vector<BRepRef> faces;
            for (const BRepRef& fr : brep.m_shells[sh.index].faces) {
                auto [fit, fadd] = f_map.emplace(fr.index, part.face_count());
                if (fadd) {
                    BRepFace f = brep.m_faces[fr.index];
                    f.surface_index = map_s(f.surface_index);
                    for (BRepRef& wire : f.wires) {
                        BRepWire w = brep.m_wires[wire.index];
                        for (BRepRef& use : w.edges) {
                            auto [eit, added] = e_map.emplace(use.index, int(part.m_edges.size()));
                            if (added) {
                                BRepEdge e = brep.m_edges[use.index];
                                if (e.curve_3d_index >= 0) {
                                    auto [cit, cadd] = c3_map.emplace(e.curve_3d_index, int(part.m_curves_3d.size()));
                                    if (cadd)
                                        part.m_curves_3d.push_back(brep.m_curves_3d[e.curve_3d_index]);
                                    e.curve_3d_index = cit->second;
                                }
                                e.start_vertex = map_v(e.start_vertex);
                                e.end_vertex = map_v(e.end_vertex);
                                std::vector<BRepCurveOnSurface> pcs;
                                for (BRepCurveOnSurface pc : e.pcurves)
                                    if (const auto sit = surf_map.find(pc.surface_index); sit != surf_map.end()) {
                                        pc.surface_index = sit->second;
                                        pc.curve_2d_index = map_c2(pc.curve_2d_index);
                                        pc.curve_2d_index_2 = map_c2(pc.curve_2d_index_2);
                                        pcs.push_back(pc);
                                    }
                                e.pcurves = std::move(pcs);
                                part.m_edges.push_back(std::move(e));
                            }
                            use.index = eit->second;
                        }
                        wire.index = int(part.m_wires.size());
                        part.m_wires.push_back(std::move(w));
                    }
                    part.m_faces.push_back(std::move(f));
                }
                faces.push_back({fit->second, fr.orientation});
            }
            shells.push_back({part.add_shell(faces), sh.orientation});
        }
        part.add_solid(shells);
    }
    return part;
}

std::optional<BRep> direct_drop_planar_inner_loops(const BRep& solid, const std::vector<bool>& gone, double tolerance) {
    if (solid.solid_count() != 1 || solid.m_solids[0].shells.size() != 1)
        return std::nullopt;
    std::set<std::pair<int, size_t>> drop_wires;
    for (int e = 0; e < solid.edge_count(); ++e) {
        if (solid.m_edges[e].degenerated || solid.m_edges[e].curve_3d_index < 0)
            continue;
        const std::vector<BRepRef> ef = solid.edge_faces(e);
        if (ef.size() != 2)
            return std::nullopt;
        const bool g0 = gone[ef[0].index], g1 = gone[ef[1].index];
        if (g0 == g1)
            continue;
        const int stay = g0 ? ef[1].index : ef[0].index;
        const Surface& raw = solid.m_surfaces[solid.m_faces[stay].surface_index];
        const Surface rec = raw.kind() == Surface::Kind::Nurbs ? Surface::recognized(raw.nurbs(), 1e-8) : raw;
        if (rec.kind() != Surface::Kind::Plane)
            return std::nullopt;
        bool found_inner = false;
        for (size_t wi = 1; wi < solid.m_faces[stay].wires.size(); ++wi) {
            for (const BRepRef& r : solid.m_wires[solid.m_faces[stay].wires[wi].index].edges)
                if (r.index == e) {
                    drop_wires.insert({stay, wi});
                    found_inner = true;
                }
        }
        if (!found_inner)
            return std::nullopt;
    }
    if (drop_wires.empty())
        return std::nullopt;
    for (const auto& [stay, wi] : drop_wires) {
        for (const BRepRef& r : solid.m_wires[solid.m_faces[stay].wires[wi].index].edges) {
            if (solid.m_edges[r.index].degenerated)
                continue;
            bool touches_gone = false;
            for (const BRepRef& fr : solid.edge_faces(r.index))
                if (gone[fr.index])
                    touches_gone = true;
            if (!touches_gone)
                return std::nullopt;
        }
    }
    BRep cand;
    std::map<int, int> surf_map, c3_map, c2_map, v_map, e_map;
    const auto map_v = [&](int v) {
        if (v < 0)
            return -1;
        auto [it, added] = v_map.emplace(v, int(cand.m_vertices.size()));
        if (added)
            cand.m_vertices.push_back(solid.m_vertices[v]);
        return it->second;
    };
    const auto map_s = [&](int s) {
        auto [it, added] = surf_map.emplace(s, int(cand.m_surfaces.size()));
        if (added)
            cand.m_surfaces.push_back(solid.m_surfaces[s]);
        return it->second;
    };
    const auto map_c2 = [&](int c) {
        if (c < 0)
            return -1;
        auto [it, added] = c2_map.emplace(c, int(cand.m_curves_2d.size()));
        if (added)
            cand.m_curves_2d.push_back(solid.m_curves_2d[c]);
        return it->second;
    };
    for (const BRepRef& fr : solid.m_shells[solid.m_solids[0].shells[0].index].faces)
        if (!gone[fr.index])
            map_s(solid.m_faces[fr.index].surface_index);
    std::vector<BRepRef> shell_faces;
    for (const BRepRef& fr : solid.m_shells[solid.m_solids[0].shells[0].index].faces) {
        if (gone[fr.index])
            continue;
        BRepFace f = solid.m_faces[fr.index];
        f.surface_index = map_s(f.surface_index);
        std::vector<BRepRef> kept_wires;
        for (size_t wi = 0; wi < f.wires.size(); ++wi) {
            if (drop_wires.count({fr.index, wi}))
                continue;
            BRepRef wr = f.wires[wi];
            BRepWire w = solid.m_wires[wr.index];
            for (BRepRef& use : w.edges) {
                auto [eit, added] = e_map.emplace(use.index, int(cand.m_edges.size()));
                if (added) {
                    BRepEdge e = solid.m_edges[use.index];
                    if (e.curve_3d_index >= 0) {
                        auto [cit, cadd] = c3_map.emplace(e.curve_3d_index, int(cand.m_curves_3d.size()));
                        if (cadd)
                            cand.m_curves_3d.push_back(solid.m_curves_3d[e.curve_3d_index]);
                        e.curve_3d_index = cit->second;
                    }
                    e.start_vertex = map_v(e.start_vertex);
                    e.end_vertex = map_v(e.end_vertex);
                    std::vector<BRepCurveOnSurface> pcs;
                    for (BRepCurveOnSurface pc : e.pcurves)
                        if (const auto sit = surf_map.find(pc.surface_index); sit != surf_map.end()) {
                            pc.surface_index = sit->second;
                            pc.curve_2d_index = map_c2(pc.curve_2d_index);
                            pc.curve_2d_index_2 = map_c2(pc.curve_2d_index_2);
                            pcs.push_back(pc);
                        }
                    e.pcurves = std::move(pcs);
                    cand.m_edges.push_back(std::move(e));
                }
                use.index = eit->second;
            }
            wr.index = int(cand.m_wires.size());
            cand.m_wires.push_back(std::move(w));
            kept_wires.push_back(wr);
        }
        f.wires = std::move(kept_wires);
        const int nf = cand.face_count();
        cand.m_faces.push_back(std::move(f));
        shell_faces.push_back({nf, fr.orientation});
    }
    cand.add_solid({{cand.add_shell(shell_faces), solid.m_solids[0].shells[0].orientation}});
    if (brep_check::check(cand).valid() && cand.is_solid() && cand.volume_exact() > tolerance)
        return cand;
    return std::nullopt;
}

}

BRep move(const BRep& solid, const std::map<int, double>& distances, double tolerance) {
    std::map<int, Surface> surfaces = recognize_analytic_surfaces(solid, 1e-9);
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
    try {
        return replace(solid, surfaces, {}, tolerance);
    } catch (const std::runtime_error& err) {
        try {
            return move_slabbed(solid, distances, tolerance);
        } catch (const std::exception&) {
            throw err;
        }
    }
}

BRep transform(const BRep& solid, const std::vector<int>& faces, const Xform& motion, double tolerance) {
    require(solid.is_solid() && !faces.empty(), "Faces are transformed on a solid");
    const Vector cx = motion.transform_vector(Vector(1, 0, 0));
    const Vector cy = motion.transform_vector(Vector(0, 1, 0));
    const Vector cz = motion.transform_vector(Vector(0, 0, 1));
    require(std::abs(cx.magnitude() - 1.0) <= 1e-6 && std::abs(cy.magnitude() - 1.0) <= 1e-6 && std::abs(cz.magnitude() - 1.0) <= 1e-6
        && std::abs(cx.dot(cy)) <= 1e-6 && std::abs(cy.dot(cz)) <= 1e-6 && std::abs(cz.dot(cx)) <= 1e-6
        && std::abs(cx.cross(cy).dot(cz) - 1.0) <= 1e-6
        && std::abs(motion(3, 0)) <= 1e-9 && std::abs(motion(3, 1)) <= 1e-9 && std::abs(motion(3, 2)) <= 1e-9 && std::abs(motion(3, 3) - 1.0) <= 1e-9,
        "Faces move by a rigid motion");
    std::map<int, Surface> surfaces = recognize_analytic_surfaces(solid, 1e-8);
    std::set<int> moved_set;
    for (int f : faces) {
        require(f >= 0 && f < solid.face_count(), "A face to transform is not of the solid");
        moved_set.insert(f);
    }
    for (int f : moved_set) {
        const Surface base = surfaces.count(f) ? surfaces.at(f) : solid.m_surfaces[solid.m_faces[f].surface_index];
        surfaces[f] = base.transformed(motion);
    }
    Point lo(1e300, 1e300, 1e300), hi(-1e300, -1e300, -1e300);
    for (const BRepVertex& v : solid.m_vertices)
        for (int d = 0; d < 3; ++d)
            lo[d] = std::min(lo[d], v.point[d]), hi[d] = std::max(hi[d], v.point[d]);
    for (const auto& [f, s] : surfaces)
        for (int d = 0; d < 3; ++d)
            lo[d] = std::min(lo[d], s.origin()[d]), hi[d] = std::max(hi[d], s.origin()[d]);
    const double reach = 4.0 * lo.distance(hi) + 100.0;
    const auto srf_of = [&](int f) {
        Surface s = surfaces.count(f) ? surfaces.at(f) : solid.m_surfaces[solid.m_faces[f].surface_index];
        widen_analytic(s, reach);
        return s;
    };
    std::map<int, Curve> curves;
    for (int e = 0; e < solid.edge_count(); ++e) {
        if (solid.m_edges[e].curve_3d_index < 0 || solid.m_edges[e].degenerated)
            continue;
        const std::vector<BRepRef> ef = solid.edge_faces(e);
        if (ef.size() != 2 || ef[0].index == ef[1].index)
            continue;
        const int f0 = ef[0].index, f1 = ef[1].index;
        if (!moved_set.count(f0) && !moved_set.count(f1))
            continue;
        const Curve c_new = solid.edge_curve(e).transformed(motion);
        const Surface s0 = srf_of(f0), s1 = srf_of(f1);
        if (!lies(c_new, s0, tolerance) || !lies(c_new, s1, tolerance))
            continue;
        const auto [t0, t1] = c_new.domain();
        const Point pm = c_new.point_at(0.5 * (t0 + t1));
        Vector n0(0, 0, 0), n1(0, 0, 0);
        off(s0, pm, &n0);
        off(s1, pm, &n1);
        const bool tangent = n0.magnitude() > 0.5 && n1.magnitude() > 0.5 && n0.normalized().cross(n1.normalized()).magnitude() <= 1e-4;
        if (tangent || s0.kind() == Surface::Kind::Nurbs || s1.kind() == Surface::Kind::Nurbs)
            curves[e] = c_new;
    }
    return replace(solid, surfaces, curves, tolerance);
}

BRep delete_faces(const BRep& solid, const std::vector<int>& faces, double tolerance) {
    require(solid.is_solid() && !faces.empty(), "Faces are deleted on a solid");
    const int nf = solid.face_count();
    std::vector<bool> gone(nf, false);
    std::vector<int> del;
    for (int f : faces) {
        require(f >= 0 && f < nf, "A face to delete is not of the solid");
        if (!gone[f]) {
            gone[f] = true;
            del.push_back(f);
        }
    }
    require(int(del.size()) < nf, "Deleting every face of a solid");

    if (const auto direct = direct_drop_planar_inner_loops(solid, gone, tolerance))
        return *direct;

    struct FaceGeom {
        Surface surf;
        double out_sign = 1.0;
        Point sample_p{0, 0, 0};
        Vector sample_out{0, 0, 1};
    };
    std::vector<FaceGeom> fg(nf);
    for (int f = 0; f < nf; ++f) {
        const Surface& raw = solid.m_surfaces[solid.m_faces[f].surface_index];
        require(brep_near::face_interior_sample(solid, f, fg[f].sample_p, fg[f].sample_out), "Face has no interior point");
        fg[f].sample_out = fg[f].sample_out.normalized();
        fg[f].surf = raw;
        fg[f].out_sign = solid.face_orientation(f) == F ? 1.0 : -1.0;
        if (raw.kind() == Surface::Kind::Nurbs) {
            const Surface rec = Surface::recognized(raw.nurbs(), 1e-8);
            if (rec.kind() == Surface::Kind::Plane || rec.kind() == Surface::Kind::Cylinder
                || rec.kind() == Surface::Kind::Sphere || rec.kind() == Surface::Kind::Cone
                || rec.kind() == Surface::Kind::Torus) {
                const auto [ur, vr] = rec.closest_parameters(fg[f].sample_p);
                if (rec.point_at(ur, vr).distance(fg[f].sample_p) <= 1e-5 && rec.normal_at(ur, vr).magnitude() > 0.5) {
                    fg[f].surf = rec;
                    fg[f].out_sign = rec.normal_at(ur, vr).dot(fg[f].sample_out) >= 0.0 ? 1.0 : -1.0;
                }
            }
        }
    }

    std::vector<std::pair<int, std::vector<int>>> near;
    for (int f : del) {
        for (const BRepRef& wr : solid.m_faces[f].wires)
            for (const BRepRef& r : solid.m_wires[wr.index].edges) {
                if (solid.m_edges[r.index].degenerated)
                    continue;
                for (const BRepRef& o : solid.edge_faces(r.index)) {
                    if (gone[o.index])
                        continue;
                    auto it = std::find_if(near.begin(), near.end(), [&](const auto& p) { return p.first == o.index; });
                    if (it == near.end())
                        near.push_back({o.index, {f}});
                    else if (std::find(it->second.begin(), it->second.end(), f) == it->second.end())
                        it->second.push_back(f);
                }
            }
    }
    require(!near.empty(), "The faces to delete border no other face");

    Point lo(1e300, 1e300, 1e300), hi(-1e300, -1e300, -1e300);
    for (const BRepVertex& v : solid.m_vertices)
        for (int d = 0; d < 3; ++d)
            lo[d] = std::min(lo[d], v.point[d]), hi[d] = std::max(hi[d], v.point[d]);
    for (const Surface& s : solid.m_surfaces) {
        const AABB sb = s.aabb();
        for (int d = 0; d < 3; ++d)
            lo[d] = std::min(lo[d], sb.min_point()[d]), hi[d] = std::max(hi[d], sb.max_point()[d]);
    }
    const double diag = std::max(lo.distance(hi), 1.0);
    const double pad = 0.5 * diag + 1.0;
    const Point blo(lo[0] - pad, lo[1] - pad, lo[2] - pad), bhi(hi[0] + pad, hi[1] + pad, hi[2] + pad);
    const Point mid(0.5 * (blo[0] + bhi[0]), 0.5 * (blo[1] + bhi[1]), 0.5 * (blo[2] + bhi[2]));
    const double reach = blo.distance(bhi) + 10.0;

    const auto make_bound_box = [&]() {
        BRep b = BRep::create_box(bhi[0] - blo[0], bhi[1] - blo[1], bhi[2] - blo[2]);
        b.transform(Xform::translation(mid[0], mid[1], mid[2]));
        return b;
    };
    const auto make_half_space = [&](const Point& on_plane, const Vector& inside_dir) {
        const Vector in_n = inside_dir.normalized();
        const Point mp = mid - in_n * (mid - on_plane).dot(in_n);
        BRep b = BRep::create_box(2.0 * reach, 2.0 * reach, 2.0 * reach);
        b.transform(z_to_dir(in_n));
        const Point c = mp + in_n * reach;
        b.transform(Xform::translation(c[0], c[1], c[2]));
        return b;
    };

    const brep_classify::Solid cls_s(solid, false);
    const auto face_samples = [&](int f) {
        std::vector<Point> pts = {fg[f].sample_p};
        const BRepFace& bf = solid.m_faces[f];
        const Surface& raw = solid.m_surfaces[bf.surface_index];
        double umin = 1e300, umax = -1e300, vmin = 1e300, vmax = -1e300;
        for (const BRepRef& wr : bf.wires)
            for (const BRepRef& r : solid.wire_edges(wr)) {
                const BRepEdge& e = solid.m_edges[r.index];
                if (e.curve_3d_index >= 0 && !e.degenerated) {
                    const Curve ec = solid.edge_curve(r.index);
                    const auto [t0, t1] = ec.domain();
                    for (double fn : {0.25, 0.5, 0.75})
                        pts.push_back(ec.point_at(t0 + (t1 - t0) * fn));
                }
                for (const BRepCurveOnSurface& pc : e.pcurves)
                    if (pc.surface_index == bf.surface_index && pc.curve_2d_index >= 0) {
                        const auto [s0, s1] = solid.pcurve_range(pc, false);
                        for (int k = 0; k <= 4; ++k) {
                            const Point uv = solid.m_curves_2d[pc.curve_2d_index].point_at(s0 + (s1 - s0) * k / 4.0);
                            umin = std::min(umin, uv[0]); umax = std::max(umax, uv[0]);
                            vmin = std::min(vmin, uv[1]); vmax = std::max(vmax, uv[1]);
                        }
                    }
            }
        if (umax > umin && vmax > vmin) {
            for (int i = 1; i <= 3; ++i)
                for (int j = 1; j <= 3; ++j) {
                    const double u = umin + (umax - umin) * i / 4.0, v = vmin + (vmax - vmin) * j / 4.0;
                    if (brep_classify::face_uv(cls_s, f, Point(u, v, 0.0), tolerance) == brep_classify::State::Inside)
                        pts.push_back(raw.point_at(u, v));
                }
        }
        return pts;
    };

    const auto surf_coincident = [&](const Surface& a, const Surface& b) {
        Surface wa = a, wb = b;
        widen_analytic(wa, reach);
        widen_analytic(wb, reach);
        return wa.coincident(wb, std::max(10.0 * tolerance, 1e-6)) != 0;
    };

    enum class Side { Within, Beyond };
    const auto side_of = [&](int n, const std::vector<int>& beside) -> Side {
        Surface sn = fg[n].surf;
        widen_analytic(sn, reach);
        const auto [u_ref, v_ref] = sn.closest_parameters(fg[n].sample_p);
        (void)u_ref;
        const double eps = std::max(10.0 * tolerance, 1e-7 * diag);
        int w_cnt = 0, b_cnt = 0;
        for (int d : beside) {
            for (const Point& p : face_samples(d)) {
                const auto [u, v] = sn.closest_parameters(p);
                Vector nrm = sn.normal_at(u, v);
                if (nrm.magnitude() < 0.5)
                    nrm = sn.normal_at(u, v_ref);
                if (nrm.magnitude() < 0.5)
                    continue;
                const Vector out = nrm.normalized() * fg[n].out_sign;
                const double h = (p - sn.point_at(u, v)).dot(out);
                if (h < -eps)
                    ++w_cnt;
                else if (h > eps)
                    ++b_cnt;
            }
        }
        require((w_cnt > 0 && b_cnt == 0) || (b_cnt > 0 && w_cnt == 0),
            "Deleted faces cross or lie on the surface of an adjacent face");
        return w_cnt > 0 ? Side::Within : Side::Beyond;
    };

    const auto material_inside = [&](int n) -> bool {
        const Surface& sn = fg[n].surf;
        auto away_vec = [&](const Point& p) -> Vector {
            if (sn.kind() == Surface::Kind::Cylinder || sn.kind() == Surface::Kind::Cone) {
                const Vector d = p - sn.origin(), z = sn.z().normalized();
                return d - z * d.dot(z);
            }
            if (sn.kind() == Surface::Kind::Sphere)
                return p - sn.origin();
            if (sn.kind() == Surface::Kind::Torus) {
                const Vector d = p - sn.origin(), z = sn.z().normalized();
                const Vector rdir = d - z * d.dot(z);
                const Point ring = sn.origin() + (rdir.magnitude() > 1e-12 ? rdir.normalized() : sn.x()) * sn.radius();
                return p - ring;
            }
            return fg[n].sample_out;
        };
        Point best_p = fg[n].sample_p;
        Vector best_out = fg[n].sample_out;
        double best_r = away_vec(best_p).magnitude();
        Surface sw = sn;
        widen_analytic(sw, reach);
        for (const Point& p : face_samples(n)) {
            const double r = away_vec(p).magnitude();
            if (r > best_r) {
                const auto [u, v] = sw.closest_parameters(p);
                const Vector nm = sw.normal_at(u, v);
                if (nm.magnitude() > 0.5) {
                    best_r = r;
                    best_p = p;
                    best_out = nm.normalized() * fg[n].out_sign;
                }
            }
        }
        return away_vec(best_p).dot(best_out) > 0.0;
    };

    const auto material = [&](int n) -> std::pair<BRep, bool> {
        const Surface& sn = fg[n].surf;
        if (sn.kind() == Surface::Kind::Plane)
            return {make_half_space(fg[n].sample_p, fg[n].sample_out * -1.0), false};
        if (sn.kind() == Surface::Kind::Cylinder) {
            const Vector cz = sn.z().normalized();
            const double len = reach + mid.distance(sn.origin());
            const Point base = sn.origin() - cz * len;
            BRep tool = BRep::create_cylinder(sn.radius(), 2.0 * len);
            tool.transform(z_to_dir(cz));
            tool.transform(Xform::translation(base[0], base[1], base[2]));
            return {std::move(tool), !material_inside(n)};
        }
        if (sn.kind() == Surface::Kind::Sphere) {
            BRep tool = BRep::create_sphere(sn.radius());
            tool.transform(z_to_dir(sn.z()));
            tool.transform(Xform::translation(sn.origin()[0], sn.origin()[1], sn.origin()[2]));
            return {std::move(tool), !material_inside(n)};
        }
        if (sn.kind() == Surface::Kind::Torus) {
            require(sn.radius() > sn.minor() + tolerance, "Closing a gap against a torus whose tube reaches its axis");
            BRep tool = BRep::create_torus(sn.radius(), sn.minor());
            tool.transform(z_to_dir(sn.z()));
            tool.transform(Xform::translation(sn.origin()[0], sn.origin()[1], sn.origin()[2]));
            return {std::move(tool), !material_inside(n)};
        }
        if (sn.kind() == Surface::Kind::Cone) {
            const double slope = std::tan(sn.minor());
            require(std::abs(slope) >= 1e-9, "Closing a gap against a cone with no taper");
            const Vector cz = sn.z().normalized();
            const Point apex = sn.origin() - cz * (sn.radius() / slope);
            const Vector up = slope > 0.0 ? cz : cz * -1.0;
            const double len = reach + mid.distance(apex);
            const Point base_c = apex + up * len;
            BRep tool = BRep::create_cone(len * std::abs(slope), len);
            tool.transform(z_to_dir(up * -1.0));
            tool.transform(Xform::translation(base_c[0], base_c[1], base_c[2]));
            return {std::move(tool), !material_inside(n)};
        }
        throw std::runtime_error("Closing a gap against an unsupported freeform neighbor surface");
    };

    const auto sector_cut = [&](int n) -> std::optional<BRep> {
        const Surface& sn = fg[n].surf;
        if (sn.kind() != Surface::Kind::Cylinder || !material_inside(n))
            return std::nullopt;
        const Vector cz = sn.z().normalized();
        std::vector<Point> samples = {fg[n].sample_p};
        for (const Point& p : face_samples(n))
            samples.push_back(p);
        std::optional<BRep> sector;
        for (const BRepRef& wr : solid.m_faces[n].wires)
            for (const BRepRef& r : solid.m_wires[wr.index].edges) {
                const BRepEdge& e = solid.m_edges[r.index];
                if (e.degenerated || e.curve_3d_index < 0)
                    continue;
                const Curve raw_c = solid.edge_curve(r.index);
                const Curve ec = raw_c.kind() == Curve::Kind::Nurbs ? Curve::recognized(raw_c.nurbs(), 1e-8) : raw_c;
                if (ec.kind() != Curve::Kind::Line)
                    continue;
                const Vector dir = ec.evaluate(ec.domain().first, 1)[1].normalized();
                if (dir.cross(cz).magnitude() > 1e-6)
                    continue;
                const std::vector<BRepRef> across = solid.edge_faces(r.index);
                if (std::any_of(across.begin(), across.end(), [&](const BRepRef& g) { return gone[g.index]; }))
                    continue;
                if (std::all_of(across.begin(), across.end(), [&](const BRepRef& g) { return surf_coincident(fg[g.index].surf, fg[n].surf); }))
                    continue;
                const Point pe = raw_c.point_at(raw_c.domain().first);
                const Vector radial = (pe - sn.origin()) - cz * (pe - sn.origin()).dot(cz);
                Vector m = cz.cross(radial);
                if (m.magnitude() <= 1e-12)
                    continue;
                m = m.normalized();
                const double eps_s = 1e-7 * diag;
                int up_cnt = 0, dn_cnt = 0;
                for (const Point& p : samples) {
                    const double h = (p - sn.origin()).dot(m);
                    if (h > eps_s)
                        ++up_cnt;
                    else if (h < -eps_s)
                        ++dn_cnt;
                }
                require((up_cnt > 0 && dn_cnt == 0) || (dn_cnt > 0 && up_cnt == 0),
                    "Closing a gap against a cylinder turning more than half way round between straight edges");
                const Vector towards = up_cnt > 0 ? m : m * -1.0;
                BRep half = make_half_space(sn.origin(), towards);
                sector = sector ? bop_op(*sector, half, bop::Operation::Intersection) : std::move(half);
            }
        if (!sector)
            return std::nullopt;
        const auto [cyl, out_flag] = material(n);
        (void)out_flag;
        return bop_op(*sector, cyl, bop::Operation::Difference);
    };

    struct SeenEntry {
        Surface surf;
        Vector out_ref;
        Side side;
    };
    std::vector<SeenEntry> seen;
    std::vector<BRep> within_planes, within_curved, within_outside, beyond, cuts;
    std::vector<int> holders;
    std::vector<Surface> run_on_surfaces;

    for (const auto& [n, beside] : near) {
        for (int d : del)
            require(!surf_coincident(fg[d].surf, fg[n].surf), "Deleting a face that lies on the surface of a face beside it");
        const Side side = side_of(n, beside);
        Surface sw = fg[n].surf;
        widen_analytic(sw, reach);
        run_on_surfaces.push_back(sw);
        if (side == Side::Within) {
            holders.push_back(n);
            if (auto cut = sector_cut(n)) {
                cuts.push_back(std::move(*cut));
                continue;
            }
        }
        bool dup = false;
        for (const SeenEntry& se : seen) {
            if (se.side == side && surf_coincident(se.surf, fg[n].surf)) {
                const auto [u, v] = sw.closest_parameters(fg[n].sample_p);
                const Vector nm = sw.normal_at(u, v) * fg[n].out_sign;
                const auto [us, vs] = se.surf.closest_parameters(fg[n].sample_p);
                (void)us; (void)vs;
                if (nm.dot(fg[n].sample_out) * se.out_ref.dot(fg[n].sample_out) > 0.0) {
                    dup = true;
                    break;
                }
            }
        }
        if (dup)
            continue;
        seen.push_back({sw, fg[n].sample_out, side});
        auto [tool, out_flag] = material(n);
        if (side == Side::Within && !out_flag) {
            if (fg[n].surf.kind() == Surface::Kind::Plane)
                within_planes.push_back(std::move(tool));
            else
                within_curved.push_back(std::move(tool));
        } else if (side == Side::Within && out_flag) {
            within_outside.push_back(std::move(tool));
        } else if (side == Side::Beyond && !out_flag) {
            beyond.push_back(std::move(tool));
        } else {
            beyond.push_back(bop_op(make_bound_box(), tool, bop::Operation::Difference));
        }
    }

    std::optional<BRep> q_opt;
    if (!within_planes.empty() || !within_curved.empty() || !within_outside.empty() || !cuts.empty()) {
        std::vector<BRep> all_within;
        for (BRep& t : within_planes)
            all_within.push_back(std::move(t));
        for (BRep& t : within_curved)
            all_within.push_back(std::move(t));
        BRep w = all_within.empty() ? make_bound_box() : std::move(all_within[0]);
        for (size_t i = 1; i < all_within.size(); ++i)
            w = bop_op(w, all_within[i], bop::Operation::Intersection);
        for (const BRep& t : within_outside)
            w = bop_op(w, t, bop::Operation::Difference);
        for (const BRep& c : cuts)
            w = bop_op(w, c, bop::Operation::Difference);
        q_opt = std::move(w);
    }
    if (!beyond.empty()) {
        BRep u = std::move(beyond[0]);
        for (size_t i = 1; i < beyond.size(); ++i)
            u = bop_op(u, beyond[i], bop::Operation::Union);
        q_opt = q_opt ? bop_op(*q_opt, u, bop::Operation::Intersection) : std::move(u);
    }
    require(q_opt.has_value() && q_opt->face_count() > 0 && q_opt->is_solid(), "Neighbor tools did not bound a valid region");
    const BRep& q = *q_opt;

    const double tol_match = std::max(50.0 * tolerance, 1e-5);
    const auto x_face_points = [](const BRep& x, int fx, Point& p_in, Vector& n_in) {
        std::vector<Point> pts;
        if (brep_near::face_interior_sample(x, fx, p_in, n_in)) {
            n_in = n_in.normalized();
            pts.push_back(p_in);
        }
        for (const BRepRef& wr : x.m_faces[fx].wires)
            for (const BRepRef& r : x.m_wires[wr.index].edges) {
                const BRepEdge& e = x.m_edges[r.index];
                if (e.degenerated || e.curve_3d_index < 0)
                    continue;
                const Curve ec = x.edge_curve(r.index);
                const auto [t0, t1] = ec.domain();
                pts.push_back(ec.point_at(0.5 * (t0 + t1)));
            }
        return pts;
    };
    const auto matches_solid_faces = [&](const BRep& x, int fx, const std::vector<int>& set) {
        Point p_in;
        Vector n_in;
        const std::vector<Point> pts = x_face_points(x, fx, p_in, n_in);
        if (pts.empty())
            return false;
        for (int d : set) {
            Surface sd = fg[d].surf;
            widen_analytic(sd, reach);
            const auto [u, v] = sd.closest_parameters(p_in);
            if (sd.point_at(u, v).distance(p_in) > tol_match)
                continue;
            const Vector nd = sd.normal_at(u, v);
            if (nd.magnitude() > 0.5 && std::abs(nd.normalized().dot(n_in)) < 1.0 - 2e-3)
                continue;
            if (!point_strictly_in_face(cls_s, solid, d, p_in, tol_match))
                continue;
            bool all_on = true;
            for (const Point& pt : pts)
                if (sd.distance(pt) > 2.0 * tol_match) {
                    all_on = false;
                    break;
                }
            if (all_on)
                return true;
        }
        return false;
    };
    const auto matches_run_on = [&](const BRep& x, int fx) {
        Point p_in;
        Vector n_in;
        const std::vector<Point> pts = x_face_points(x, fx, p_in, n_in);
        if (pts.empty())
            return false;
        for (const Surface& sr : run_on_surfaces) {
            const auto [u, v] = sr.closest_parameters(p_in);
            if (sr.point_at(u, v).distance(p_in) > tol_match)
                continue;
            const Vector nr = sr.normal_at(u, v);
            if (nr.magnitude() > 0.5 && std::abs(nr.normalized().dot(n_in)) < 1.0 - 2e-3)
                continue;
            bool all_on = true;
            for (const Point& pt : pts)
                if (sr.distance(pt) > 2.0 * tol_match) {
                    all_on = false;
                    break;
                }
            if (all_on)
                return true;
        }
        return false;
    };

    const auto partition_pieces = [&](const BRep& x, bool holders_ok) {
        std::vector<int> keep, rest;
        for (int sid = 0; sid < x.solid_count(); ++sid) {
            std::vector<int> fs;
            for (const BRepRef& sh : x.m_solids[sid].shells)
                for (const BRepRef& fr : x.m_shells[sh.index].faces)
                    fs.push_back(fr.index);
            const bool has_gone = std::any_of(fs.begin(), fs.end(), [&](int fx) { return matches_solid_faces(x, fx, del); });
            if (!has_gone) {
                rest.push_back(sid);
                continue;
            }
            for (int fx : fs) {
                const bool ok = matches_solid_faces(x, fx, del)
                    || matches_run_on(x, fx)
                    || (holders_ok && matches_solid_faces(x, fx, holders));
                require(ok, "The faces round the gap do not close it alone: their surfaces run on into other faces of the solid");
            }
            keep.push_back(sid);
        }
        return std::pair{keep, rest};
    };

    if (solid.solid_count() == 1 && solid.m_solids[0].shells.size() == 1
        && q.solid_count() == 1 && beyond.empty() && int(holders.size()) == nf - int(del.size())) {
        bool all_q_run_on = true;
        for (int fq = 0; fq < q.face_count(); ++fq) {
            if (!matches_run_on(q, fq) || matches_solid_faces(q, fq, del)) {
                all_q_run_on = false;
                break;
            }
        }
        if (all_q_run_on && q.volume_exact() > solid.volume_exact() + tolerance) {
            const brep_classify::Solid cls_q(q, false);
            bool all_inside = true;
            for (int d : del)
                if (brep_classify::point(cls_q, fg[d].sample_p, tolerance) != brep_classify::State::Inside)
                    all_inside = false;
            for (int h : holders)
                if (brep_classify::point(cls_q, fg[h].sample_p, tol_match) == brep_classify::State::Outside)
                    all_inside = false;
            for (const BRepVertex& v : solid.m_vertices)
                if (brep_classify::point(cls_q, v.point, tol_match) == brep_classify::State::Outside)
                    all_inside = false;
            if (all_inside)
                return q;
        }
    }

    const BRep diff_sq = bop_op(solid, q, bop::Operation::Difference);
    const BRep diff_qs = bop_op(q, solid, bop::Operation::Difference);
    const auto [lost_keep, lost_rest] = partition_pieces(diff_sq, true);
    const auto [gain_keep, gain_rest] = partition_pieces(diff_qs, false);
    require(!lost_keep.empty() || !gain_keep.empty(), "The faces round the gap run on along the deleted faces themselves");

    BRep out;
    if (lost_rest.empty() && gain_rest.empty()) {
        out = q;
    } else {
        bool built = false;
        try {
            BRep cand = q;
            if (!gain_rest.empty())
                cand = bop_op(cand, solids_of(diff_qs, gain_rest), bop::Operation::Difference);
            if (!lost_rest.empty())
                cand = bop_op(cand, solids_of(diff_sq, lost_rest), bop::Operation::Union);
            if (cand.face_count() > 0 && cand.is_solid()) {
                out = std::move(cand);
                built = true;
            }
        } catch (const std::exception&) {
        }
        if (!built) {
            out = solid;
            if (!lost_keep.empty())
                out = bop_op(out, solids_of(diff_sq, lost_keep), bop::Operation::Difference);
            if (!gain_keep.empty())
                out = bop_op(out, solids_of(diff_qs, gain_keep), bop::Operation::Union);
        }
    }

    for (int fx = 0; fx < out.face_count(); ++fx)
        require(!matches_solid_faces(out, fx, del), "The faces round the gap do not close it: part of a deleted face is left");
    require(out.face_count() > 0 && out.is_solid() && out.volume_exact() > tolerance, "Closing the gap leaves no valid solid");
    return out;
}

}
