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

constexpr BRepOrientation F = BRepOrientation::Forward;
constexpr BRepOrientation R = BRepOrientation::Reversed;
constexpr double TURN = 2.0 * Tolerance::PI;

/// Throw the reason where a condition does not hold.
void require(bool ok, const std::string& why) {
    if (!ok)
        throw std::runtime_error(why);
}

/// Return -1 for a negative value and 1 for any other.
double sign_of(double value) {

    if (value < 0.0)
        return -1.0;

    return 1.0;
}

/// Return 1 where a condition holds and -1 where not.
double sign_if(bool condition) {

    if (condition)
        return 1.0;

    return -1.0;
}

// ═══════════════════════════════════════════════════════════════════════════
// Surfaces and curves
// ═══════════════════════════════════════════════════════════════════════════

/// Return a surface in analytic form where a NURBS surface has one within a tolerance.
Surface analytic_form(const Surface& s, double tolerance) {

    if (s.kind() == Surface::Kind::Nurbs)
        return Surface::recognized(s.nurbs(), tolerance);

    return s;
}

/// Return a curve in analytic form where a NURBS curve has one within a tolerance.
Curve analytic_form(const Curve& c, double tolerance) {

    if (c.kind() == Curve::Kind::Nurbs)
        return Curve::recognized(c.nurbs(), tolerance);

    return c;
}

/// Return whether a surface has an axis it turns about.
bool has_axis(const Surface& s) {
    return s.kind() == Surface::Kind::Cylinder || s.kind() == Surface::Kind::Cone ||
        s.kind() == Surface::Kind::Torus;
}

/// Return whether a surface is a plane, cylinder, sphere, cone or torus.
bool elementary(const Surface& s) {
    return s.kind() == Surface::Kind::Plane || s.kind() == Surface::Kind::Sphere || has_axis(s);
}

/// The distance of a point from a surface along its normal there.
double off(const Surface& s, const Point& x, Vector* normal = nullptr) {

    const std::pair<double, double> uv = s.closest_parameters(x);
    const Vector n = s.normal_at(uv.first, uv.second);

    if (normal)
        *normal = n;

    return (x - s.point_at(uv.first, uv.second)).dot(n);
}

/// Return whether nine points of a curve lie on a surface within a tolerance.
bool lies(const Curve& c, const Surface& s, double tolerance) {

    const std::pair<double, double> domain = c.domain();

    for (int k = 0; k <= 8; ++k) {
        const double t = domain.first + (domain.second - domain.first) * k / 8;

        if (std::abs(off(s, c.point_at(t))) > tolerance)
            return false;
    }

    return true;
}

/// Shift parameters by whole periods of a surface to the turn nearest others.
void shift_to_turn(const Surface& s, const Point& near, Point& uv) {
    for (int d = 0; d < 2; ++d) {
        const double period = s.period(d);

        if (period > 0.0)
            uv[d] += std::round((near[d] - uv[d]) / period) * period;
    }
}

/// Extend the domain of a cone along its axis, stopping at the apex.
void widen_cone(Surface& s, double reach) {

    const double slope = std::sin(s.minor());

    if (std::abs(slope) <= 1e-9)
        return;

    const double apex = -s.radius() / slope;
    const std::pair<double, double> range = s.domain(1);
    s.set_domain(0, 0.0, TURN);

    if (slope > 0.0)
        s.set_domain(1, apex, std::max(range.second, apex) + reach);
    else
        s.set_domain(1, std::min(range.first, apex) - reach, apex);
}

/// Extend the domain of an analytic surface to whole turns and by `reach` along its lines.
void widen_analytic(Surface& s, double reach) {
    if (s.kind() == Surface::Kind::Plane) {
        s.set_domain(0, -reach, reach);
        s.set_domain(1, -reach, reach);
    } else if (s.kind() == Surface::Kind::Cylinder) {
        const std::pair<double, double> range = s.domain(1);
        s.set_domain(0, 0.0, TURN);
        s.set_domain(1, range.first - reach, range.second + reach);
    } else if (s.kind() == Surface::Kind::Sphere) {
        s.set_domain(0, 0.0, TURN);
        s.set_domain(1, -0.25 * TURN, 0.25 * TURN);
    } else if (s.kind() == Surface::Kind::Torus) {
        s.set_domain(0, 0.0, TURN);
        s.set_domain(1, 0.0, TURN);
    } else if (s.kind() == Surface::Kind::Cone) {
        widen_cone(s, reach);
    }
}

/// Box around points.
struct Extent {
    Point lo = Point(1e300, 1e300, 1e300); // Lowest coordinates.
    Point hi = Point(-1e300, -1e300, -1e300); // Highest coordinates.

    /// Extend the box to hold a box with these corners.
    void add(const Point& low, const Point& high) {
        for (int d = 0; d < 3; ++d) {
            lo[d] = std::min(lo[d], low[d]);
            hi[d] = std::max(hi[d], high[d]);
        }
    }

    /// Extend the box to hold the vertices of a solid.
    void add_vertices(const BRep& solid) {
        for (const BRepVertex& v : solid.m_vertices)
            add(v.point, v.point);
    }
};

/// Return a length past the vertices of a solid and the origins of surfaces.
double reach_of(const BRep& solid, const std::map<int, Surface>& surfaces) {

    Extent extent;
    extent.add_vertices(solid);

    for (const std::pair<const int, Surface>& entry : surfaces)
        extent.add(entry.second.origin(), entry.second.origin());

    return 4.0 * extent.lo.distance(extent.hi) + 100.0;
}

// ═══════════════════════════════════════════════════════════════════════════
// Points where surfaces meet
// ═══════════════════════════════════════════════════════════════════════════

/// Return how many independent directions the normals of surfaces at a point span.
int normal_rank(const Point& x, const std::vector<const Surface*>& surfaces) {

    std::vector<Vector> normals;

    for (const Surface* s : surfaces) {
        Vector n(0, 0, 0);
        off(*s, x, &n);

        if (n.magnitude() > 0.5)
            normals.push_back(n.normalized());
    }

    if (normals.empty())
        return 0;

    int rank = 1;
    const Vector e0 = normals[0];
    Vector e1(0, 0, 0);

    for (const Vector& n : normals) {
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

/// Eigenvalues and eigenvectors of a symmetric 3 x 3 matrix by Jacobi rotations.
struct Eigen3 {
    std::array<std::array<double, 3>, 3> a =
        {}; // Matrix, its eigenvalues on the diagonal once solved.
    std::array<std::array<double, 3>, 3> v = {}; // Eigenvectors in columns.

    /// Turn the matrix so that its entry at (p, q) vanishes.
    void rotate(int p, int q) {

        const double tau = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
        const double t = sign_of(tau) / (std::abs(tau) + std::sqrt(1.0 + tau * tau));
        const double cs = 1.0 / std::sqrt(1.0 + t * t);
        const double sn = t * cs;
        const double app = a[p][p] - t * a[p][q];
        const double aqq = a[q][q] + t * a[p][q];
        a[p][p] = app;
        a[q][q] = aqq;
        a[p][q] = 0.0;
        a[q][p] = 0.0;

        for (int r = 0; r < 3; ++r) {
            if (r != p && r != q) {
                const double arp = a[r][p];
                const double arq = a[r][q];
                a[p][r] = cs * arp - sn * arq;
                a[r][p] = a[p][r];
                a[q][r] = sn * arp + cs * arq;
                a[r][q] = a[q][r];
            }

            const double vrp = v[r][p];
            const double vrq = v[r][q];
            v[r][p] = cs * vrp - sn * vrq;
            v[r][q] = sn * vrp + cs * vrq;
        }
    }

    /// Rotate the largest entry beside the diagonal away until all vanish.
    void solve() {

        for (int i = 0; i < 3; ++i)
            v[i][i] = 1.0;

        for (int it = 0; it < 25; ++it) {
            int p = 0;
            int q = 1;

            if (std::abs(a[0][2]) > std::abs(a[p][q]))
                q = 2;

            if (std::abs(a[1][2]) > std::abs(a[p][q])) {
                p = 1;
                q = 2;
            }

            if (std::abs(a[p][q]) <= 1e-15)
                break;

            rotate(p, q);
        }
    }

    /// Return the number of eigenvalues above 1e-7.
    int rank() const {

        int count = 0;

        for (int k = 0; k < 3; ++k)
            if (a[k][k] > 1e-7)
                ++count;

        return count;
    }

    /// Return the least-squares solution for a right-hand side, over eigenvalues above 1e-7.
    Vector solution(const std::array<double, 3>& b) const {

        std::array<double, 3> x = {};

        for (int k = 0; k < 3; ++k) {
            if (a[k][k] <= 1e-7)
                continue;

            const double along = (v[0][k] * b[0] + v[1][k] * b[1] + v[2][k] * b[2]) / a[k][k];

            for (int r = 0; r < 3; ++r)
                x[r] += v[r][k] * along;
        }

        return Vector(x[0], x[1], x[2]);
    }
};

/// The point nearest x on all the surfaces, whose normals there span `min_rank` directions.
Point meet(
    Point x,
    const std::vector<const Surface*>& surfaces,
    int min_rank,
    double tolerance
) {

    double worst = 1e300;

    for (int i = 0; i < 60 && worst > 1e-14; ++i) {
        Eigen3 normal_matrix;
        std::array<double, 3> b = {};
        worst = 0.0;

        for (const Surface* s : surfaces) {
            Vector n(0, 0, 0);
            const double f = off(*s, x, &n);
            worst = std::max(worst, std::abs(f));

            for (int r = 0; r < 3; ++r) {
                b[r] -= f * n[r];

                for (int c = 0; c < 3; ++c)
                    normal_matrix.a[r][c] += n[r] * n[c];
            }
        }

        normal_matrix.solve();
        require(normal_matrix.rank() >= min_rank, "The faces at a vertex do not cross in a point");
        x = x + normal_matrix.solution(b);
    }

    require(worst < 0.01 * tolerance, "A vertex finds no point on all its faces");

    return x;
}

/// Where a curve crosses or touches a surface, nearest its parameter t.
Point cross(
    const Curve& c,
    double t,
    const Surface& s,
    double tolerance
) {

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

    if (std::abs(f) >= 0.01 * tolerance && s.kind() == Surface::Kind::Sphere &&
        c.kind() == Curve::Kind::Line) {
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

// ═══════════════════════════════════════════════════════════════════════════
// Curves where surfaces cross
// ═══════════════════════════════════════════════════════════════════════════

/// Axis two surfaces of revolution share.
struct Axis {
    Point origin = Point(0, 0, 0); // Point on the axis.
    Vector z = Vector(0, 0, 1); // Unit direction.
};

/// Return whether two surfaces give an axis, from the first that has one or two sphere centres.
bool axis_of(const Surface& s0, const Surface& s1, Axis& axis) {

    if (has_axis(s0)) {
        axis = {s0.origin(), s0.z().normalized()};

        return true;
    }

    if (has_axis(s1)) {
        axis = {s1.origin(), s1.z().normalized()};

        return true;
    }

    if (s0.kind() != Surface::Kind::Sphere || s1.kind() != Surface::Kind::Sphere)
        return false;

    const Vector d = s1.origin() - s0.origin();

    if (d.magnitude() <= 1e-12)
        return false;

    axis = {s0.origin(), d.normalized()};

    return true;
}

/// Return whether a surface turns about an axis.
bool turns_about(const Surface& s, const Axis& axis, double tolerance) {

    if (s.kind() != Surface::Kind::Sphere && !has_axis(s))
        return false;

    if (has_axis(s) && s.z().cross(axis.z).magnitude() > 1e-7)
        return false;

    return !((s.origin() - axis.origin).cross(axis.z).magnitude() > tolerance);
}

/// The circle where two surfaces about one axis cross, from `start`; invalid where there is none.
Curve coaxial_circle(
    const Surface& s0,
    const Surface& s1,
    const Vector& turn,
    const Point& start,
    double tolerance
) {

    Axis axis;

    if (!axis_of(s0, s1, axis) || !turns_about(s0, axis, tolerance) ||
        !turns_about(s1, axis, tolerance))
        return Curve();

    const Point centre = axis.origin + axis.z * (start - axis.origin).dot(axis.z);
    const Vector arm = start - centre;
    const double r = arm.magnitude();

    if (r <= tolerance)
        return Curve();

    const Vector n = axis.z * sign_of(axis.z.dot(turn));
    const Vector x = arm * (1.0 / r);
    const Curve c = Curve::circle(
        centre,
        x,
        n.cross(x),
        r
    );

    if (lies(c, s0, tolerance) && lies(c, s1, tolerance))
        return c;

    return Curve();
}

/// Centre and radii of a circle or ellipse.
struct ConicSize {
    Point centre; // Centre.
    double major = 0.0; // Radius along the long axis.
    double minor = 0.0; // Radius along the short axis.
};

/// Return whether a plane with normal n cuts another surface in a circle or ellipse.
bool conic_size(
    const Surface& plane,
    const Surface& other,
    const Vector& n,
    ConicSize& size
) {

    const Vector axis = other.z();
    const double lean = axis.dot(n);
    size.centre = other.origin();

    if (other.kind() == Surface::Kind::Sphere) {
        const double d = (plane.origin() - size.centre).dot(n);

        if (std::abs(d) >= other.radius())
            return false;

        size.centre = size.centre + n * d;
        size.minor = std::sqrt(other.radius() * other.radius() - d * d);
        size.major = size.minor;

        return !(size.minor <= 0.0);
    }

    const bool cylinder = other.kind() == Surface::Kind::Cylinder;
    const bool square_cone = other.kind() == Surface::Kind::Cone &&
        std::abs(std::abs(lean) - 1.0) < 1e-12;

    if ((!cylinder && !square_cone) || std::abs(lean) < 1e-9)
        return false;

    const double h = (plane.origin() - size.centre).dot(n) / lean;
    size.centre = size.centre + axis * h;
    size.minor = other.radius();

    if (!cylinder)
        size.minor = other.radius() + h * std::tan(other.minor());

    size.major = size.minor / std::abs(lean);

    return !(size.minor <= 0.0);
}

/// The circle or ellipse a plane cuts, turning as `turn` does and from `start`; else invalid.
Curve conic(
    const Surface& plane,
    const Surface& other,
    const Vector& turn,
    const Point& start
) {

    const Vector n = plane.z() * sign_of(plane.z().dot(turn));
    ConicSize size;

    if (!conic_size(
        plane,
        other,
        n,
        size
    ))
        return Curve();

    if (size.major - size.minor < 1e-12 * size.major) {
        const Vector x = (start - size.centre).normalized();

        return Curve::circle(
            size.centre,
            x,
            n.cross(x),
            size.minor
        );
    }

    const Vector y = other.z().cross(n).normalized();
    const Vector x = y.cross(n);
    const Curve whole = Curve::ellipse(
        size.centre,
        x,
        y,
        size.major,
        size.minor
    );
    const double t = whole.closest_parameter(start);

    return Curve::ellipse(
        size.centre,
        x,
        y,
        size.major,
        size.minor,
        t,
        t + TURN
    );
}

// ═══════════════════════════════════════════════════════════════════════════
// Clearance of edges
// ═══════════════════════════════════════════════════════════════════════════

/// Set a fraction to x / length, held between 0 and 1.
void set_fraction(
    double x,
    double length,
    double& numerator,
    double& denominator
) {
    if (x < 0.0) {
        numerator = 0.0;
    } else if (x > length) {
        numerator = denominator;
    } else {
        numerator = x;
        denominator = length;
    }
}

/// Return a quotient, zero where its numerator vanishes.
double quotient(double numerator, double denominator) {

    if (std::abs(numerator) < 1e-15)
        return 0.0;

    return numerator / denominator;
}

/// Return the squared distance between segments a0 a1 and b0 b1.
double segment_distance_squared(
    const Point& a0,
    const Point& a1,
    const Point& b0,
    const Point& b1
) {

    const Vector u = a1 - a0;
    const Vector v = b1 - b0;
    const Vector w = a0 - b0;
    const double a = u.dot(u);
    const double b = u.dot(v);
    const double c = v.dot(v);
    const double d = u.dot(w);
    const double e = v.dot(w);
    const double det = a * c - b * b;
    double s_top = 0.0;
    double s_bottom = 1.0;
    double t_top = e;
    double t_bottom = c;

    if (!(det < 1e-15)) {
        s_top = b * e - c * d;
        s_bottom = det;

        if (s_top < 0.0) {
            s_top = 0.0;
        } else if (s_top > s_bottom) {
            s_top = s_bottom;
            t_top = e + b;
        } else {
            t_top = a * e - b * d;
            t_bottom = det;
        }
    }

    if (t_top < 0.0) {
        t_top = 0.0;
        set_fraction(
            -d,
            a,
            s_top,
            s_bottom
        );
    } else if (t_top > t_bottom) {
        t_top = t_bottom;
        set_fraction(
            -d + b,
            a,
            s_top,
            s_bottom
        );
    }

    const Vector apart = w + u * quotient(s_top, s_bottom) - v * quotient(t_top, t_bottom);

    return apart.dot(apart);
}

/// Return points along an edge: the ends of a line, 17 of any other curve, none without a curve.
std::vector<Point> edge_path(const BRep& b, int e) {

    std::vector<Point> path;

    if (b.m_edges[e].curve_3d_index < 0)
        return path;

    const Curve c = b.edge_curve(e);
    const std::pair<double, double> domain = c.domain();
    int n = 16;

    if (analytic_form(c, 1e-10).kind() == Curve::Kind::Line)
        n = 1;

    path.reserve(n + 1);

    for (int k = 0; k <= n; ++k)
        path.push_back(c.point_at(domain.first + (domain.second - domain.first) * k / n));

    return path;
}

/// Return whether a vertex is an end of an edge.
bool ends_at(const BRepEdge& e, int vertex) {
    return vertex == e.start_vertex || vertex == e.end_vertex;
}

/// Return the end of a straight path away from a shared point.
const Point& far_end(const std::vector<Point>& path, const Point& shared, double tolerance) {

    if (shared.distance(path[0]) <= tolerance)
        return path[1];

    return path[0];
}

/// Two edges as paths, checked for distance away from the vertices they share.
struct EdgePair {
    const BRep& b; // Solid of the edges.
    const BRepEdge& ei; // First edge.
    const BRepEdge& ej; // Second edge.
    const std::vector<Point>& pi; // Path of the first edge.
    const std::vector<Point>& pj; // Path of the second edge.
    double tolerance; // Tolerance of the solid.

    /// Return whether two straight paths leave a shared vertex in one direction.
    bool overlap_from(int vertex) const {

        if (pi.size() != 2 || pj.size() != 2)
            return false;

        const Point& shared = b.m_vertices[vertex].point;
        const Vector di = (far_end(pi, shared, tolerance) - shared).normalized();
        const Vector dj = (far_end(pj, shared, tolerance) - shared).normalized();

        return di.dot(dj) > 1.0 - 1e-9;
    }

    /// Return whether the paths keep apart except at shared vertices.
    bool clear() const {

        const double least = (0.5 * tolerance) * (0.5 * tolerance);
        const bool start_i = ends_at(ej, ei.start_vertex);
        const bool end_i = ends_at(ej, ei.end_vertex);
        const bool start_j = ends_at(ei, ej.start_vertex);
        const bool end_j = ends_at(ei, ej.end_vertex);

        for (size_t si = 0; si + 1 < pi.size(); ++si) {
            const bool from_start = si == 0 && start_i;
            const bool shared_i = from_start || (si + 2 == pi.size() && end_i);

            for (size_t sj = 0; sj + 1 < pj.size(); ++sj) {
                const bool shared_j = (sj == 0 && start_j) || (sj + 2 == pj.size() && end_j);

                if (shared_i && shared_j) {
                    int vertex = ei.end_vertex;

                    if (from_start)
                        vertex = ei.start_vertex;

                    if (overlap_from(vertex))
                        return false;

                    continue;
                }

                if (segment_distance_squared(
                    pi[si],
                    pi[si + 1],
                    pj[sj],
                    pj[sj + 1]
                ) <= least)
                    return false;
            }
        }

        return true;
    }
};

/// Return whether no two edges touch or overlap away from the vertices they share.
bool edges_clear(const BRep& b, double tolerance) {

    const int count = b.edge_count();
    std::vector<std::vector<Point>> paths;
    paths.reserve(count);

    for (int e = 0; e < count; ++e)
        paths.push_back(edge_path(b, e));

    for (int i = 0; i < count; ++i) {
        if (paths[i].empty())
            continue;

        for (int j = i + 1; j < count; ++j) {
            if (paths[j].empty())
                continue;

            if (!EdgePair{b, b.m_edges[i], b.m_edges[j], paths[i], paths[j], tolerance}.clear())
                return false;
        }
    }

    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
// Replacement of surfaces
// ═══════════════════════════════════════════════════════════════════════════

/// Return the circle about `centre` through the direction x.
Curve circle_about(
    const Point& centre,
    const Vector& x,
    const Vector& z,
    double radius
) {
    return Curve::circle(
        centre,
        x,
        z.cross(x),
        radius
    );
}

/// Return the angle a circle runs from its start to a point, a whole turn where it is the start.
double angle_to(const Curve& circle, const Point& to) {

    const double w = Curve::wrapped(circle.closest_parameter(to), 0.0, TURN);

    if (w <= 1e-12)
        return w + TURN;

    return w;
}

/// Return the arc of a circle between two points that runs along a direction at its middle.
Curve arc_between(
    const Curve& circle,
    const Point& from,
    const Point& to,
    const Vector& along
) {

    const Vector x = (from - circle.origin()).normalized();
    const Vector z = circle.z().normalized();
    Curve arc = circle_about(
        circle.origin(),
        x,
        z,
        circle.radius()
    );
    double w = angle_to(arc, to);

    if (arc.evaluate(0.5 * w, 1)[1].dot(along) < 0.0) {
        arc = circle_about(
            circle.origin(),
            x,
            z * -1.0,
            circle.radius()
        );
        w = angle_to(arc, to);
    }

    arc.set_domain(0.0, w);

    return arc;
}

/// Return the whole circle from a point, turned to run along a direction there.
Curve circle_from(const Curve& circle, const Point& from, const Vector& along) {

    const Vector x = (from - circle.origin()).normalized();
    Vector z = circle.z().normalized();

    if (z.cross(x).dot(along) < 0.0)
        z = z * -1.0;

    return circle_about(
        circle.origin(),
        x,
        z,
        circle.radius()
    );
}

/// Return the line between two points; throws where it vanishes or turns against the old curve.
Curve line_along(
    const Point& from,
    const Point& to,
    const Curve& old,
    double tolerance,
    const std::string& why
) {

    const std::pair<double, double> domain = old.domain();
    const Vector before = old.point_at(domain.second) - old.point_at(domain.first);
    require(from.distance(to) > tolerance && (to - from).dot(before) > 0.0, why);

    return Curve::line(from, to);
}

/// Return whether a curve runs between two points.
bool runs_between(
    const Curve& c,
    const Point& from,
    const Point& to,
    double tolerance
) {

    const std::pair<double, double> domain = c.domain();

    return c.point_at(domain.first).distance(from) <= tolerance &&
        c.point_at(domain.second).distance(to) <= tolerance;
}

/// Return the seam of a torus at the parameters its old seam had.
Curve torus_seam(
    const Surface& torus,
    const Surface& before,
    const Curve& old,
    const std::pair<double, double>& at
) {

    const Point o = torus.origin();
    const Vector z = torus.z();
    const Curve old_form = analytic_form(old, 1e-10);
    const bool round_tube = old_form.kind() == Curve::Kind::Circle &&
        before.kind() == Surface::Kind::Torus &&
        std::abs(old_form.radius() - before.minor()) <= 1e-6 * (1.0 + before.radius());

    if (round_tube) {
        const Vector arm = torus.point_at(at.first, 0.0) - o;
        const Vector x = (arm - z * arm.dot(z)).normalized();

        return Curve::circle(
            o + x * torus.radius(),
            x,
            z,
            torus.minor()
        );
    }

    const Point p = torus.point_at(0.0, at.second);
    const Point centre = o + z * (p - o).dot(z);

    return Curve::circle(
        centre,
        torus.x(),
        torus.y(),
        p.distance(centre)
    );
}

/// Return the seam of a new surface where the old seam ran round the axis.
Curve moved_seam(const Surface& now, const Surface& old_surface, const Curve& old) {

    const Surface before = analytic_form(old_surface, 1e-9);
    const Surface* measured = &now;

    if (before.period(0) > 0.0)
        measured = &before;

    const std::pair<double, double> domain = old.domain();
    const Point middle = old.point_at(0.5 * (domain.first + domain.second));
    const std::pair<double, double> at = measured->closest_parameters(middle);
    require(now.period(0) > 0.0, "A seam is kept on a surface closed round an axis");

    if (now.kind() == Surface::Kind::Sphere) {
        const Vector x = (now.point_at(at.first, 0.0) - now.origin()).normalized();

        return Curve::circle(
            now.origin(),
            x,
            now.z(),
            now.radius(),
            -0.5 * TURN,
            0.5 * TURN
        );
    }

    if (now.kind() == Surface::Kind::Torus)
        return torus_seam(
            now,
            before,
            old,
            at
        );

    const std::pair<double, double> range = now.domain(1);
    const Point a = now.point_at(at.first, range.first);
    const Point b = now.point_at(at.first, range.second);
    require(a.distance(b) > 1e-12, "A seam is kept on a surface closed round an axis");

    return Curve::line(a, b);
}

/// Return the first pcurve of an edge on a surface; throws where it has none.
const BRepCurveOnSurface& pcurve_on(const BRepEdge& edge, int surface) {

    for (const BRepCurveOnSurface& p : edge.pcurves)
        if (p.surface_index == surface)
            return p;

    throw std::runtime_error("An edge of the solid has no pcurve on its face");
}

/// Surface parameters of a loop's uses in the order they are walked.
struct LoopParameters {
    std::vector<Point> from; // Parameters where each use starts.
    std::vector<Point> to; // Parameters where each use ends.
    std::vector<bool> degenerate; // Whether each use has no curve.
};

/// A solid rebuilt on new surfaces with its topology kept.
struct Replacement {
    const BRep& solid; // Solid to rebuild.
    const std::map<int, Surface>& surfaces; // New surfaces by face.
    const std::map<int, Curve>& curves; // New curves by edge.
    double tolerance; // Tolerance of the result.
    std::vector<Surface> surface = {}; // Surface of each face of the result.
    std::vector<Surface> old_surface = {}; // Surface of each face of the solid.
    std::vector<std::vector<int>> beside = {}; // Faces beside each edge.
    std::vector<std::vector<int>> around = {}; // Faces around each vertex.
    std::vector<Curve> held = {}; // Curve the ends of an edge stay on: a named one or a seam.
    std::vector<Point> point = {}; // Point of each vertex of the result.
    BRep b = BRep(); // Result.

    /// Set the old and new surface of every face.
    void set_surfaces() {

        const int count = solid.face_count();
        const double reach = reach_of(solid, surfaces);

        for (int f = 0; f < count; ++f)
            old_surface.push_back(solid.m_surfaces[solid.m_faces[f].surface_index]);

        surface = old_surface;

        for (const std::pair<const int, Surface>& entry : surfaces) {
            const bool known = entry.first >= 0 && entry.first < count && entry.second.is_valid();
            require(known, "A face to replace is not of the solid or its surface not valid");
            surface[entry.first] = entry.second;
        }

        for (Surface& s : surface)
            widen_analytic(s, reach);
    }

    /// Return the curve the ends of an edge stay on, invalid where there is none.
    Curve holding_curve(int e) const {

        const std::map<int, Curve>::const_iterator named = curves.find(e);

        if (named != curves.end())
            return named->second;

        const int f = beside[e][0];

        if (f != beside[e][1])
            return Curve();

        const Curve old = solid.edge_curve(e);

        if (!surfaces.count(f))
            return old;

        return moved_seam(surface[f], old_surface[f], old);
    }

    /// Note the faces beside every edge and around every vertex, and the curves that hold vertices.
    void note_neighbors() {

        beside.resize(solid.edge_count());
        held.resize(solid.edge_count());
        around.resize(solid.vertex_count());

        for (int e = 0; e < solid.edge_count(); ++e) {
            const BRepEdge& edge = solid.m_edges[e];

            if (edge.curve_3d_index < 0)
                continue;

            for (const BRepRef& f : solid.edge_faces(e))
                beside[e].push_back(f.index);

            require(beside[e].size() == 2, "An edge of the solid is not between two faces");

            for (int v : {edge.start_vertex, edge.end_vertex})
                for (int f : beside[e])
                    if (std::find(around[v].begin(), around[v].end(), f) == around[v].end())
                        around[v].push_back(f);

            held[e] = holding_curve(e);
        }
    }

    /// Return whether a face around a vertex has a new surface.
    bool near_replaced(int v) const {

        for (int f : around[v])
            if (surfaces.count(f) > 0)
                return true;

        return false;
    }

    /// Return the first edge other than `except` whose curve holds a vertex, -1 where none does.
    int holder_of(int v, int except) const {

        for (int e = 0; e < solid.edge_count(); ++e)
            if (e != except && held[e].is_valid() && ends_at(solid.m_edges[e], v))
                return e;

        return -1;
    }

    /// Return where all faces around a vertex meet.
    Point meeting_point(int v) const {

        const Point& before = solid.m_vertices[v].point;
        std::vector<const Surface*> now;
        std::vector<const Surface*> old;

        for (int f : around[v]) {
            now.push_back(&surface[f]);
            old.push_back(&old_surface[f]);
        }

        require(now.size() >= 3, "A vertex between two faces has no curve to stay on");
        const int min_rank = std::max(1, std::min(3, normal_rank(before, old)));

        return meet(
            before,
            now,
            min_rank,
            tolerance
        );
    }

    /// Return the face around a vertex that a holder's curve crosses most steeply at t, else -1.
    int face_ended_on(int v, int holder, double t) const {

        const Curve& c = held[holder];
        const Vector d = c.evaluate(t, 1)[1].normalized();
        int ends_on = -1;
        int fallback = -1;
        double steepest = 1e-6;

        for (int f : around[v]) {
            if (f == beside[holder][0] || f == beside[holder][1])
                continue;

            fallback = f;
            Vector n(0, 0, 0);
            off(surface[f], c.point_at(t), &n);

            if (std::abs(n.dot(d)) > steepest) {
                steepest = std::abs(n.dot(d));
                ends_on = f;
            }
        }

        if (ends_on < 0)
            return fallback;

        return ends_on;
    }

    /// Return the point of the result at a vertex of the solid.
    Point moved_vertex(int v) const {

        const Point& before = solid.m_vertices[v].point;

        if (!near_replaced(v))
            return before;

        const int holder = holder_of(v, -1);

        if (holder < 0)
            return meeting_point(v);

        const Curve& c = held[holder];
        const double t = c.closest_parameter(before);
        const int ends_on = face_ended_on(v, holder, t);

        if (ends_on >= 0)
            return cross(
                c,
                t,
                surface[ends_on],
                tolerance
            );

        const Surface& only = surface[around[v][0]];

        if (around[v].size() == 1 && only.kind() == Surface::Kind::Sphere) {
            const double side = sign_of((before - only.origin()).dot(only.z()));

            return only.origin() + only.z().normalized() * (side * only.radius());
        }

        require(holder_of(v, holder) >= 0, "An edge held on its curve ends on no face");

        return c.point_at(t);
    }

    /// Return the part of an edge's holding curve between its new ends, invalid where it has none.
    Curve held_curve(int e, const Curve& old) const {

        const Point& from = point[solid.m_edges[e].start_vertex];
        const Point& to = point[solid.m_edges[e].end_vertex];
        const bool closed = solid.m_edges[e].start_vertex == solid.m_edges[e].end_vertex;
        const Curve form = analytic_form(held[e], 1e-10);
        const std::pair<double, double> domain = old.domain();

        if (!closed && form.kind() == Curve::Kind::Line)
            return line_along(
                from,
                to,
                old,
                tolerance,
                "A moved seam shrinks to nothing or reverses direction"
            );

        if (form.kind() != Curve::Kind::Circle)
            return Curve();

        if (closed)
            return circle_from(form, from, old.evaluate(domain.first, 1)[1]);

        return arc_between(
            form,
            from,
            to,
            old.evaluate(0.5 * (domain.first + domain.second), 1)[1]
        );
    }

    /// Return the circle or ellipse where the faces of an edge cross, turning as the old curve.
    Curve crossing_curve(int e, const Curve& old, const Curve& old_form) const {

        const Point& from = point[solid.m_edges[e].start_vertex];
        const Point& to = point[solid.m_edges[e].end_vertex];
        const Surface& s0 = surface[beside[e][0]];
        const Surface& s1 = surface[beside[e][1]];
        const double t0 = old.domain().first;
        const double t1 = old.domain().second;
        const Point first = old.point_at(t0);
        const Point second = old.point_at(t0 + (t1 - t0) / 3.0);
        const Point third = old.point_at(t0 + 2.0 * (t1 - t0) / 3.0);
        Vector turn = (second - first).cross(third - second);
        const bool round = old_form.kind() == Curve::Kind::Circle ||
            old_form.kind() == Curve::Kind::Ellipse;

        if (turn.magnitude() <= 1e-15 && round)
            turn = old_form.z();

        if (!(turn.magnitude() > 1e-15))
            return Curve();

        turn = turn.normalized();
        Curve c;

        if (s0.kind() == Surface::Kind::Plane)
            c = conic(
                s0,
                s1,
                turn,
                from
            );
        else if (s1.kind() == Surface::Kind::Plane)
            c = conic(
                s1,
                s0,
                turn,
                from
            );
        else
            c = coaxial_circle(
                s0,
                s1,
                turn,
                from,
                tolerance
            );

        if (c.is_valid() && solid.m_edges[e].start_vertex != solid.m_edges[e].end_vertex) {
            const double a = c.domain().first;
            double w = Curve::wrapped(c.closest_parameter(to), a, TURN);

            if (!(w > a + 1e-12))
                w = w + TURN;

            c.set_domain(a, w);
        }

        return c;
    }

    /// Return the curve of an edge of the result; throws where its faces cross in none.
    Curve moved_curve(int e) const {

        const Point& from = point[solid.m_edges[e].start_vertex];
        const Point& to = point[solid.m_edges[e].end_vertex];
        const bool closed = solid.m_edges[e].start_vertex == solid.m_edges[e].end_vertex;
        const Surface& s0 = surface[beside[e][0]];
        const Surface& s1 = surface[beside[e][1]];
        const Curve old = solid.edge_curve(e);

        if (runs_between(
            old,
            from,
            to,
            tolerance
        ) &&
            lies(old, s0, tolerance) && lies(old, s1, tolerance))
            return old;

        const Curve old_form = analytic_form(old, 1e-10);
        Curve c;

        if (held[e].is_valid())
            c = held_curve(e, old);
        else if (!closed && old_form.kind() == Curve::Kind::Line)
            c = line_along(
                from,
                to,
                old,
                tolerance,
                "A moved edge shrinks to nothing or reverses direction"
            );
        else
            c = crossing_curve(e, old, old_form);

        const bool crossing = c.is_valid() && lies(c, s0, tolerance) && lies(c, s1, tolerance) &&
            runs_between(
                c,
                from,
                to,
                tolerance
            );
        require(crossing, "An edge finds no curve where its faces now cross");

        return c;
    }

    /// Add the surfaces, vertices and edges of the result.
    void add_edges() {

        for (const Surface& s : surface)
            b.add_surface(s);

        for (int v = 0; v < solid.vertex_count(); ++v)
            b.add_vertex(point[v], solid.m_vertices[v].tolerance);

        for (int e = 0; e < solid.edge_count(); ++e) {
            const BRepEdge& edge = solid.m_edges[e];
            int curve = -1;

            if (edge.curve_3d_index >= 0)
                curve = b.add_curve_3d(moved_curve(e));

            b.add_edge(
                curve,
                edge.start_vertex,
                edge.end_vertex,
                edge.tolerance
            );
        }
    }

    /// Trace the surface parameters along a use, from the turn the last use ended on.
    void trace_use(
        int f,
        const BRepRef& r,
        const Point* last,
        Point& from,
        Point& to
    ) const {

        const Curve c = b.edge_curve(r.index);
        double start = c.domain().first;
        double end = c.domain().second;

        if ((r.orientation == F) != (solid.face_orientation(f) == F))
            std::swap(start, end);

        for (int j = 0; j <= 16; ++j) {
            const Point p = c.point_at(start + (end - start) * j / 16.0);
            const std::pair<double, double> uv = surface[f].closest_parameters(p);
            Point q(uv.first, uv.second, 0.0);

            if (j > 0)
                shift_to_turn(surface[f], to, q);
            else if (last)
                shift_to_turn(surface[f], *last, q);

            to = q;

            if (j == 0)
                from = to;
        }
    }

    /// Set the parameters of a use without a curve from those of the uses beside it.
    void bridge_use(
        int f,
        const std::vector<BRepRef>& uses,
        int k,
        LoopParameters& loop
    ) const {

        const int count = int(uses.size());
        const int before = (k + count - 1) % count;
        const int after = (k + 1) % count;
        const Point& pole = b.m_vertices[b.m_edges[uses[k].index].start_vertex].point;
        const double v = surface[f].closest_parameters(pole).second;
        const double period = surface[f].period(0);
        double start = 0.0;

        if (!loop.degenerate[before])
            start = loop.to[before][0];

        loop.from[k] = Point(start, v, 0.0);
        double end = loop.from[k][0] + period;

        if (!loop.degenerate[after])
            end = loop.from[after][0];

        if (period > 0.0 && std::abs(end - loop.from[k][0]) < 1e-6 && count == 1)
            end += period;

        loop.to[k] = Point(end, v, 0.0);
    }

    /// Return the uses of a loop traced along the new surface of its face.
    std::vector<brep_make::Use> traced_loop(int f, const std::vector<BRepRef>& uses) const {

        const size_t count = uses.size();
        LoopParameters loop{
            std::vector<Point>(count),
            std::vector<Point>(count),
            std::vector<bool>(count, false)
        };
        const Point* last = nullptr;

        for (size_t k = 0; k < count; ++k) {
            loop.degenerate[k] = b.m_edges[uses[k].index].curve_3d_index < 0;

            if (loop.degenerate[k])
                continue;

            trace_use(
                f,
                uses[k],
                last,
                loop.from[k],
                loop.to[k]
            );
            last = &loop.to[k];
        }

        for (size_t k = 0; k < count; ++k)
            if (loop.degenerate[k])
                bridge_use(
                    f,
                    uses,
                    int(k),
                    loop
                );

        std::vector<brep_make::Use> made;

        for (size_t k = 0; k < count; ++k) {
            brep_make::Use use;
            use.edge = uses[k].index;
            use.orientation = walked(f, uses[k]);
            use.from = loop.from[k];
            use.to = loop.to[k];
            use.straight = loop.degenerate[k];
            made.push_back(use);
        }

        return made;
    }

    /// Return the direction of a use as seen from outside the solid.
    BRepOrientation walked(int f, const BRepRef& r) const {

        if (solid.face_orientation(f) == F)
            return r.orientation;

        return brep_reverse(r.orientation);
    }

    /// Return the parameters of an end of an edge on the turn its old pcurve was on.
    Point end_parameters(
        int f,
        const BRepEdge& edge,
        const Curve2d& pcurve,
        bool end
    ) const {

        double t = pcurve.domain().first;
        int vertex = edge.start_vertex;

        if (end) {
            t = pcurve.domain().second;
            vertex = edge.end_vertex;
        }

        const Point before = pcurve.point_at(t);
        const std::pair<double, double> now = surface[f].closest_parameters(point[vertex]);
        Point uv(now.first, now.second, 0.0);

        if (edge.curve_3d_index < 0)
            uv[0] = before[0];

        shift_to_turn(surface[f], before, uv);

        return uv;
    }

    /// Return the uses of a loop with their ends placed by their old pcurves.
    std::vector<brep_make::Use> kept_loop(int f, const std::vector<BRepRef>& uses) const {

        const bool out = solid.face_orientation(f) == F;
        std::vector<brep_make::Use> made;

        for (const BRepRef& r : uses) {
            const BRepEdge& edge = solid.m_edges[r.index];
            const BRepCurveOnSurface& on = pcurve_on(edge, solid.m_faces[f].surface_index);
            const Curve2d pcurve = solid.pcurve(on, r.orientation == R && on.curve_2d_index_2 >= 0);
            const bool along = (r.orientation == F) == out;
            const Point from = end_parameters(
                f,
                edge,
                pcurve,
                !along
            );
            const Point to = end_parameters(
                f,
                edge,
                pcurve,
                along
            );
            made.push_back({r.index, walked(f, r), from, to, edge.curve_3d_index < 0});
        }

        return made;
    }

    /// Add a face of the result with the loops it had.
    BRepRef add_face(int f) {

        const Surface::Kind kind = surface[f].kind();
        const bool upgraded = old_surface[f].kind() == Surface::Kind::Nurbs &&
            kind != Surface::Kind::Nurbs;
        std::vector<std::vector<brep_make::Use>> loops;

        for (const BRepRef& w : solid.m_faces[f].wires) {
            const std::vector<BRepRef> uses = solid.wire_edges(w);
            std::vector<brep_make::Use> loop;

            if (upgraded && kind != Surface::Kind::Plane)
                loop = traced_loop(f, uses);
            else
                loop = kept_loop(f, uses);

            if (solid.face_orientation(f) != F)
                std::reverse(loop.begin(), loop.end());

            loops.push_back(loop);
        }

        return brep_make::face(
            b,
            f,
            loops,
            tolerance
        );
    }

    /// Add the faces of the result and its solids and shells.
    void add_solids() {

        std::vector<BRepRef> made;

        for (int f = 0; f < solid.face_count(); ++f)
            made.push_back(add_face(f));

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
    }
};

}

BRep replace(
    const BRep& solid,
    const std::map<int, Surface>& surfaces,
    const std::map<int, Curve>& curves,
    double tolerance
) {

    require(solid.is_solid(), "Faces are replaced on a solid");
    Replacement made{solid, surfaces, curves, tolerance};
    made.set_surfaces();
    made.note_neighbors();

    for (int v = 0; v < solid.vertex_count(); ++v)
        made.point.push_back(made.moved_vertex(v));

    made.add_edges();
    made.add_solids();
    brep_make::checked(made.b, "A solid with faces replaced");
    require(
        edges_clear(made.b, tolerance),
        "Moved faces cross or overlap another edge of the solid"
    );

    return made.b;
}

namespace {

/// Reverse a surface where its normal at a point runs against another.
void align_normal(Surface& s, const Point& at, const Vector& normal) {

    const std::pair<double, double> uv = s.closest_parameters(at);

    if (normal.magnitude() > 0.5 && s.normal_at(uv.first, uv.second).dot(normal) < 0.0)
        s.reverse(0);
}

/// Return the analytic surfaces of NURBS faces that have one, their normals as before.
std::map<int, Surface> recognize_analytic_surfaces(const BRep& solid, double tolerance) {

    std::map<int, Surface> surfaces;

    for (int f = 0; f < solid.face_count(); ++f) {
        const Surface& raw = solid.m_surfaces[solid.m_faces[f].surface_index];

        if (raw.kind() != Surface::Kind::Nurbs)
            continue;

        Surface form = Surface::recognized(raw.nurbs(), tolerance);

        if (!elementary(form))
            continue;

        Point inside;
        Vector outward;

        if (brep_near::face_interior_sample(
            solid,
            f,
            inside,
            outward
        )) {
            align_normal(form, inside, outward * sign_if(solid.face_orientation(f) == F));
        } else {
            const double u = 0.5 * (raw.domain(0).first + raw.domain(0).second);
            const double v = 0.5 * (raw.domain(1).first + raw.domain(1).second);
            align_normal(form, raw.point_at(u, v), raw.normal_at(u, v));
        }

        surfaces[f] = form;
    }

    return surfaces;
}

/// Return the new surface of a face, or its old one where it has none.
Surface surface_of(const BRep& solid, const std::map<int, Surface>& surfaces, int f) {

    const std::map<int, Surface>::const_iterator found = surfaces.find(f);

    if (found != surfaces.end())
        return found->second;

    return solid.m_surfaces[solid.m_faces[f].surface_index];
}

/// Return the boolean of two solids; throws where it fails.
BRep boolean(const BRep& a, const BRep& b, bop::Operation op) {

    bop::Report report;
    BRep out = bop::apply(
        a,
        b,
        op,
        0.0,
        &report
    );
    require(report.failure.empty(), "Boolean operation failed: " + report.failure);

    return out;
}

// ═══════════════════════════════════════════════════════════════════════════
// Faces moved by slabs
// ═══════════════════════════════════════════════════════════════════════════

/// Return the outward normal of a face at a point.
Vector face_outward_at(const BRep& b, int f, const Point& p) {

    const Surface& s = b.m_surfaces[b.m_faces[f].surface_index];
    const std::pair<double, double> uv = s.closest_parameters(p);
    const Vector n = s.normal_at(uv.first, uv.second);

    if (n.magnitude() < 0.5) {
        Point inside;
        Vector outward;

        if (brep_near::face_interior_sample(
            b,
            f,
            inside,
            outward
        ))
            return outward.normalized();
    }

    return n.normalized() * sign_if(b.face_orientation(f) == F);
}

/// Return the turns of a period to look at.
std::vector<int> turns_of(double period) {

    if (period > 0.0)
        return {0, -1, 1};

    return {0};
}

/// Return whether a point lies in a face, its boundary counting unless `strictly`.
bool point_in_face(
    const brep_classify::Solid& cls,
    const BRep& b,
    int f,
    const Point& p,
    double tolerance,
    bool strictly
) {

    const Surface& raw = b.m_surfaces[b.m_faces[f].surface_index];
    const std::pair<double, double> uv = raw.closest_parameters(p);

    if (raw.point_at(uv.first, uv.second).distance(p) > tolerance)
        return false;

    const double period_u = raw.period(0);
    const double period_v = raw.period(1);

    for (int k : turns_of(period_u))
        for (int j : turns_of(period_v)) {
            const Point at(uv.first + k * period_u, uv.second + j * period_v, 0.0);
            const brep_classify::State state = brep_classify::face_uv(
                cls,
                f,
                at,
                tolerance
            );

            if (state == brep_classify::State::Inside)
                return true;

            if (!strictly && state == brep_classify::State::Boundary)
                return true;
        }

    return false;
}

/// Faces moved by adding or cutting the slab between each and its new place.
struct SlabMove {
    const BRep& solid; // Solid to change.
    const std::map<int, double>& distances; // Distance along the outward normal by face.
    double tolerance; // Tolerance of the result.
    brep_classify::Solid cls; // Classifier of the solid.

    /// Return the distance a face moves.
    double distance_of(int f) const {

        const std::map<int, double>::const_iterator found = distances.find(f);

        if (found != distances.end())
            return found->second;

        return 0.0;
    }

    /// Return the direction the last use of an edge in a face runs, seen from outside.
    double direction_in(int f, int e) const {

        BRepOrientation orientation = F;

        for (const BRepRef& w : solid.m_faces[f].wires)
            for (const BRepRef& r : solid.wire_edges(w))
                if (r.index == e)
                    orientation = r.orientation;

        return sign_if((orientation == F) == (solid.face_orientation(f) == F));
    }

    /// Require that the slabs of two moved faces meet along their edge.
    void check_both(int e, int f, int g) const {

        const double distance = distance_of(f);
        const bool equal = std::abs(distance - distance_of(g)) <= 1e-12;
        require(
            equal,
            "Moving adjacent faces by unequal distances whose slabs do not make the moved solid"
        );
        const Curve c = solid.edge_curve(e);
        const std::pair<double, double> domain = c.domain();
        const double direction = direction_in(f, e);

        for (int k = 0; k <= 4; ++k) {
            const double t = domain.first + (domain.second - domain.first) * k / 4.0;
            const Point p = c.point_at(t);
            const Vector tangent = c.evaluate(t, 1)[1].normalized() * direction;
            const Vector nf = face_outward_at(solid, f, p);
            const Vector ng = face_outward_at(solid, g, p);
            const double turn = tangent.cross(nf).dot(ng);
            const bool smooth = nf.cross(ng).magnitude() <= 1e-4;
            bool sharp = turn < -1e-5;

            if (distance < 0.0)
                sharp = turn > 1e-5;

            require(smooth || sharp, "Moving faces whose slabs do not make the moved solid");
        }
    }

    /// Return whether an edge of a staying face borders a face that moves by a distance.
    bool borders_moved(int e, int stays, double distance) const {

        for (const BRepRef& f : solid.edge_faces(e))
            if (f.index != stays && distances.count(f.index) &&
                std::abs(distances.at(f.index) - distance) <= 1e-12)
                return true;

        return false;
    }

    /// Return whether a loop of a staying face with an edge borders only faces moved by a distance.
    bool whole_loop(int e, int stays, double distance) const {

        for (const BRepRef& w : solid.m_faces[stays].wires) {
            bool holds = false;
            bool equal = true;

            for (const BRepRef& r : solid.wire_edges(w)) {
                const BRepEdge& edge = solid.m_edges[r.index];
                holds = holds || r.index == e;

                if (!edge.degenerated && edge.curve_3d_index >= 0 &&
                    !borders_moved(r.index, stays, distance))
                    equal = false;
            }

            if (holds && equal)
                return true;
        }

        return false;
    }

    /// Require that a moved face stays square to, and within, the staying face it meets.
    void check_one(int e, int moved, int stays) const {

        const double distance = distance_of(moved);
        const Curve c = solid.edge_curve(e);
        const std::pair<double, double> domain = c.domain();
        std::array<Point, 5> points;

        for (int k = 0; k <= 4; ++k) {
            points[k] = c.point_at(domain.first + (domain.second - domain.first) * k / 4.0);
            const Vector n = face_outward_at(solid, moved, points[k]);
            const bool square = std::abs(n.dot(face_outward_at(solid, stays, points[k]))) <= 1e-4;
            require(square, "Moving faces whose slabs do not meet stationary neighbors square");
        }

        const bool whole = whole_loop(e, stays, distance);
        const double within = std::max(10.0 * tolerance, 1e-5);

        for (const Point& p : points) {
            const Vector n = face_outward_at(solid, moved, p);

            if (point_in_face(
                cls,
                solid,
                stays,
                p + n * distance,
                within,
                false
            ))
                continue;

            require(whole, "A face moved past the face it meets");

            for (int j = 1; j < 8; ++j) {
                const bool inside = point_in_face(
                    cls,
                    solid,
                    stays,
                    p + n * (distance * j / 8.0),
                    within,
                    false
                );
                require(!inside, "A face moved past the face it meets");
            }
        }
    }

    /// Require that slabs make the moved solid at every edge of a moved face.
    void check_edges() const {
        for (int e = 0; e < solid.edge_count(); ++e) {
            if (solid.m_edges[e].curve_3d_index < 0 || solid.m_edges[e].degenerated)
                continue;

            const std::vector<BRepRef> faces = solid.edge_faces(e);
            require(faces.size() == 2, "Moving faces on non-manifold edge");
            const int f = faces[0].index;
            const int g = faces[1].index;
            const bool moves_f = distance_of(f) != 0.0;
            const bool moves_g = distance_of(g) != 0.0;

            if (f == g || (!moves_f && !moves_g))
                continue;

            if (moves_f && moves_g)
                check_both(e, f, g);
            else if (moves_f)
                check_one(e, f, g);
            else
                check_one(e, g, f);
        }
    }

    /// Return the solid with the slabs added and cut.
    BRep moved() const {

        std::vector<BRep> grow;
        std::vector<BRep> cut;

        for (const std::pair<const int, double>& entry : distances) {
            if (std::abs(entry.second) <= tolerance)
                continue;

            BRep slab = brep_near::slab(
                solid,
                entry.first,
                entry.second,
                tolerance
            );

            if (entry.second > 0.0)
                grow.push_back(std::move(slab));
            else
                cut.push_back(std::move(slab));
        }

        BRep out = solid;

        for (const BRep& slab : grow)
            out = boolean(out, slab, bop::Operation::Union);

        if (!cut.empty()) {
            BRep removed = cut[0];

            for (size_t i = 1; i < cut.size(); ++i)
                removed = boolean(removed, cut[i], bop::Operation::Union);

            out = boolean(out, removed, bop::Operation::Difference);
        }

        require(out.face_count() > 0 && out.is_solid(), "Moved slabs did not build a valid solid");

        return out;
    }
};

/// Return the solid with faces moved by slabs; throws where slabs do not make it.
BRep move_slabbed(const BRep& solid, const std::map<int, double>& distances, double tolerance) {

    const SlabMove slabs{solid, distances, tolerance, brep_classify::Solid(solid, false)};
    slabs.check_edges();

    return slabs.moved();
}

// ═══════════════════════════════════════════════════════════════════════════
// Moved surfaces
// ═══════════════════════════════════════════════════════════════════════════

/// Return the translation along a direction by a length.
Xform translation_along(const Vector& direction, double length) {
    return Xform::translation(direction[0] * length, direction[1] * length, direction[2] * length);
}

/// Return a surface scaled about its origin.
Surface scaled(const Surface& s, double factor) {

    const Point o = s.origin();
    const Xform from_origin = Xform::translation(o[0], o[1], o[2]);
    const Xform to_origin = Xform::translation(-o[0], -o[1], -o[2]);

    return s.transformed(from_origin * (Xform::scale_xyz(factor, factor, factor) * to_origin));
}

/// Return a cone moved away from its axis, its domain extended to match.
Surface moved_cone(const Surface& s, double away) {

    const double shift = away / std::sin(s.minor());
    const double dv = away / std::tan(s.minor());
    const Vector z = s.z();
    Surface moved = s.transformed(Xform::translation(-z[0] * shift, -z[1] * shift, -z[2] * shift));
    const std::pair<double, double> range = moved.domain(1);
    const double low = std::min(range.first, range.first + dv) - std::abs(dv) - 1.0;
    const double high = std::max(range.second, range.second + dv) + std::abs(dv) + 1.0;
    moved.set_domain(1, low, high);

    return moved;
}

/// Return a torus with its tube grown.
Surface moved_torus(const Surface& s, double away, double tolerance) {

    const double tube = s.minor() + away;
    const bool open = tube > tolerance && tube < s.radius() - tolerance;
    require(open, "A torus face moved past its tube or axis");
    const std::pair<double, double> range_u = s.domain(0);
    const std::pair<double, double> range_v = s.domain(1);
    Surface moved = Surface::torus(
        s.origin(),
        s.z(),
        s.x(),
        s.radius(),
        tube,
        {range_u.first, range_u.second, range_v.first, range_v.second}
    );

    if (moved.right_handed() != s.right_handed())
        moved.reverse(0);

    return moved;
}

/// Return a surface moved along its own normal.
Surface moved_surface(const Surface& s, double distance, double tolerance) {

    const double away = distance * sign_if(s.right_handed());

    if (s.kind() == Surface::Kind::Plane)
        return s.transformed(translation_along(s.normal_at(0, 0), distance));

    if (s.kind() == Surface::Kind::Cylinder || s.kind() == Surface::Kind::Sphere) {
        const double factor = (s.radius() + away) / s.radius();
        require(factor * s.radius() > tolerance, "A face moved past its own axis");

        return scaled(s, factor);
    }

    if (s.kind() == Surface::Kind::Cone)
        return moved_cone(s, away);

    if (s.kind() == Surface::Kind::Torus)
        return moved_torus(s, away, tolerance);

    throw std::runtime_error("A face is moved on an analytic surface");
}

/// Return whether a transform turns and shifts without scaling, shearing or mirroring.
bool rigid(const Xform& motion) {

    const Vector x = motion.transform_vector(Vector(1, 0, 0));
    const Vector y = motion.transform_vector(Vector(0, 1, 0));
    const Vector z = motion.transform_vector(Vector(0, 0, 1));

    for (const Vector& axis : {x, y, z})
        if (!(std::abs(axis.magnitude() - 1.0) <= 1e-6))
            return false;

    for (int d = 0; d < 3; ++d)
        if (!(std::abs(motion(3, d)) <= 1e-9))
            return false;

    const bool square = std::abs(x.dot(y)) <= 1e-6 && std::abs(y.dot(z)) <= 1e-6 &&
        std::abs(z.dot(x)) <= 1e-6;
    const bool turned = std::abs(x.cross(y).dot(z) - 1.0) <= 1e-6;

    return square && turned && std::abs(motion(3, 3) - 1.0) <= 1e-9;
}

/// Return whether two surfaces have one tangent plane at a point.
bool tangent_at(const Surface& s0, const Surface& s1, const Point& p) {

    Vector n0(0, 0, 0);
    Vector n1(0, 0, 0);
    off(s0, p, &n0);
    off(s1, p, &n1);

    if (!(n0.magnitude() > 0.5 && n1.magnitude() > 0.5))
        return false;

    return n0.normalized().cross(n1.normalized()).magnitude() <= 1e-4;
}

/// Return the carried curves of edges whose faces do not give them: tangent or freeform ones.
std::map<int, Curve> carried_curves(
    const BRep& solid,
    const std::map<int, Surface>& surfaces,
    const std::set<int>& moved,
    const Xform& motion,
    double tolerance
) {

    const double reach = reach_of(solid, surfaces);
    std::map<int, Curve> curves;

    for (int e = 0; e < solid.edge_count(); ++e) {
        if (solid.m_edges[e].curve_3d_index < 0 || solid.m_edges[e].degenerated)
            continue;

        const std::vector<BRepRef> faces = solid.edge_faces(e);

        if (faces.size() != 2 || faces[0].index == faces[1].index)
            continue;

        if (!moved.count(faces[0].index) && !moved.count(faces[1].index))
            continue;

        const Curve c = solid.edge_curve(e).transformed(motion);
        Surface s0 = surface_of(solid, surfaces, faces[0].index);
        Surface s1 = surface_of(solid, surfaces, faces[1].index);
        widen_analytic(s0, reach);
        widen_analytic(s1, reach);

        if (!lies(c, s0, tolerance) || !lies(c, s1, tolerance))
            continue;

        const Point middle = c.point_at(0.5 * (c.domain().first + c.domain().second));
        const bool freeform = s0.kind() == Surface::Kind::Nurbs ||
            s1.kind() == Surface::Kind::Nurbs;

        if (freeform || tangent_at(s0, s1, middle))
            curves[e] = c;
    }

    return curves;
}

}

BRep move(const BRep& solid, const std::map<int, double>& distances, double tolerance) {

    std::map<int, Surface> surfaces = recognize_analytic_surfaces(solid, 1e-9);

    for (const std::pair<const int, double>& entry : distances) {
        const int f = entry.first;
        require(f >= 0 && f < solid.face_count(), "A face to move is not of the solid");
        const double along = sign_if(solid.face_orientation(f) == F) * entry.second;
        surfaces[f] = moved_surface(surface_of(solid, surfaces, f), along, tolerance);
    }

    try {
        return replace(
            solid,
            surfaces,
            {},
            tolerance
        );
    } catch (const std::runtime_error& err) {
        try {
            return move_slabbed(solid, distances, tolerance);
        } catch (const std::exception&) {
            throw err;
        }
    }
}

BRep transform(
    const BRep& solid,
    const std::vector<int>& faces,
    const Xform& motion,
    double tolerance
) {

    require(solid.is_solid() && !faces.empty(), "Faces are transformed on a solid");
    require(rigid(motion), "Faces move by a rigid motion");
    std::map<int, Surface> surfaces = recognize_analytic_surfaces(solid, 1e-8);
    std::set<int> moved;

    for (int f : faces) {
        require(f >= 0 && f < solid.face_count(), "A face to transform is not of the solid");
        moved.insert(f);
    }

    for (int f : moved)
        surfaces[f] = surface_of(solid, surfaces, f).transformed(motion);

    const std::map<int, Curve> curves = carried_curves(
        solid,
        surfaces,
        moved,
        motion,
        tolerance
    );

    return replace(
        solid,
        surfaces,
        curves,
        tolerance
    );
}

namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Copies of parts
// ═══════════════════════════════════════════════════════════════════════════

/// Return the new index of an item, appending a copy of it the first time it is asked for.
template <typename Item>
int copied(
    int index,
    const std::vector<Item>& source,
    std::vector<Item>& target,
    std::map<int, int>& known
) {

    if (index < 0)
        return -1;

    const std::pair<std::map<int, int>::iterator, bool> entry = known.emplace(
        index,
        int(target.size())
    );

    if (entry.second)
        target.push_back(source[index]);

    return entry.first->second;
}

/// Copies parts of a solid into a new one, each item once.
struct Copier {
    const BRep& source; // Solid to copy from.
    BRep part = BRep(); // Solid copied to.
    std::map<int, int> surfaces = {}; // New index by old index of a surface.
    std::map<int, int> curves_3d = {}; // New index by old index of a curve.
    std::map<int, int> curves_2d = {}; // New index by old index of a pcurve.
    std::map<int, int> vertices = {}; // New index by old index of a vertex.
    std::map<int, int> edges = {}; // New index by old index of an edge.

    /// Copy a surface.
    int surface(int index) {
        return copied(
            index,
            source.m_surfaces,
            part.m_surfaces,
            surfaces
        );
    }

    /// Return the pcurves of an edge on surfaces already copied.
    std::vector<BRepCurveOnSurface> pcurves(const BRepEdge& e) {

        std::vector<BRepCurveOnSurface> kept;

        for (BRepCurveOnSurface p : e.pcurves) {
            const std::map<int, int>::const_iterator found = surfaces.find(p.surface_index);

            if (found == surfaces.end())
                continue;

            p.surface_index = found->second;
            p.curve_2d_index = copied(
                p.curve_2d_index,
                source.m_curves_2d,
                part.m_curves_2d,
                curves_2d
            );
            p.curve_2d_index_2 = copied(
                p.curve_2d_index_2,
                source.m_curves_2d,
                part.m_curves_2d,
                curves_2d
            );
            kept.push_back(p);
        }

        return kept;
    }

    /// Copy an edge with its curve, vertices and pcurves.
    int edge(int index) {

        const std::pair<std::map<int, int>::iterator, bool> entry = edges.emplace(
            index,
            int(part.m_edges.size())
        );

        if (entry.second) {
            BRepEdge e = source.m_edges[index];

            if (e.curve_3d_index >= 0)
                e.curve_3d_index = copied(
                    e.curve_3d_index,
                    source.m_curves_3d,
                    part.m_curves_3d,
                    curves_3d
                );

            e.start_vertex = copied(
                e.start_vertex,
                source.m_vertices,
                part.m_vertices,
                vertices
            );
            e.end_vertex = copied(
                e.end_vertex,
                source.m_vertices,
                part.m_vertices,
                vertices
            );
            e.pcurves = pcurves(e);
            part.m_edges.push_back(std::move(e));
        }

        return entry.first->second;
    }

    /// Copy a wire with its edges.
    int wire(int index) {

        BRepWire w = source.m_wires[index];

        for (BRepRef& use : w.edges)
            use.index = edge(use.index);

        part.m_wires.push_back(std::move(w));

        return int(part.m_wires.size()) - 1;
    }

    /// Copy a face with the loops not named in `dropped` by face and loop index.
    int face(int index, const std::set<std::pair<int, size_t>>& dropped) {

        BRepFace f = source.m_faces[index];
        f.surface_index = surface(f.surface_index);
        std::vector<BRepRef> kept;

        for (size_t i = 0; i < f.wires.size(); ++i) {
            if (dropped.count({index, i}))
                continue;

            BRepRef w = f.wires[i];
            w.index = wire(w.index);
            kept.push_back(w);
        }

        f.wires = std::move(kept);
        part.m_faces.push_back(std::move(f));

        return part.face_count() - 1;
    }
};

/// Return some solids of a BRep as a BRep of their own.
BRep solids_of(const BRep& brep, const std::vector<int>& kept) {

    Copier copier{brep};

    for (int index : kept)
        for (const BRepRef& sh : brep.m_solids[index].shells)
            for (const BRepRef& f : brep.m_shells[sh.index].faces)
                copier.surface(brep.m_faces[f.index].surface_index);

    std::map<int, int> known;

    for (int index : kept) {
        std::vector<BRepRef> shells;

        for (const BRepRef& sh : brep.m_solids[index].shells) {
            std::vector<BRepRef> faces;

            for (const BRepRef& f : brep.m_shells[sh.index].faces) {
                if (!known.count(f.index))
                    known[f.index] = copier.face(f.index, {});

                faces.push_back({known.at(f.index), f.orientation});
            }

            shells.push_back({copier.part.add_shell(faces), sh.orientation});
        }

        copier.part.add_solid(shells);
    }

    return copier.part;
}

// ═══════════════════════════════════════════════════════════════════════════
// Deleted faces inside loops of planes
// ═══════════════════════════════════════════════════════════════════════════

/// Note the inner loops of a face that hold an edge; return whether there is one.
bool note_inner_loops(
    const BRep& solid,
    int face,
    int edge,
    std::set<std::pair<int, size_t>>& dropped
) {

    bool found = false;
    const std::vector<BRepRef>& wires = solid.m_faces[face].wires;

    for (size_t i = 1; i < wires.size(); ++i)
        for (const BRepRef& r : solid.m_wires[wires[i].index].edges)
            if (r.index == edge) {
                dropped.insert({face, i});
                found = true;
            }

    return found;
}

/// Note the loops the deleted faces border; false where one is no inner loop of a plane.
bool note_bordering_loops(
    const BRep& solid,
    const std::vector<bool>& gone,
    std::set<std::pair<int, size_t>>& dropped
) {

    for (int e = 0; e < solid.edge_count(); ++e) {
        if (solid.m_edges[e].degenerated || solid.m_edges[e].curve_3d_index < 0)
            continue;

        const std::vector<BRepRef> faces = solid.edge_faces(e);

        if (faces.size() != 2)
            return false;

        if (gone[faces[0].index] == gone[faces[1].index])
            continue;

        int stays = faces[0].index;

        if (gone[stays])
            stays = faces[1].index;

        const Surface& raw = solid.m_surfaces[solid.m_faces[stays].surface_index];

        if (analytic_form(raw, 1e-8).kind() != Surface::Kind::Plane)
            return false;

        if (!note_inner_loops(
            solid,
            stays,
            e,
            dropped
        ))
            return false;
    }

    return !dropped.empty();
}

/// Return whether an edge borders a deleted face.
bool borders_gone(const BRep& solid, const std::vector<bool>& gone, int edge) {

    for (const BRepRef& f : solid.edge_faces(edge))
        if (gone[f.index])
            return true;

    return false;
}

/// Return whether every edge of the loops borders a deleted face.
bool loops_border_gone(
    const BRep& solid,
    const std::vector<bool>& gone,
    const std::set<std::pair<int, size_t>>& dropped
) {

    for (const std::pair<int, size_t>& loop : dropped)
        for (const BRepRef& r :
            solid.m_wires[solid.m_faces[loop.first].wires[loop.second].index].edges)
            if (!solid.m_edges[r.index].degenerated && !borders_gone(solid, gone, r.index))
                return false;

    return true;
}

/// Return the solid without faces inside loops of planes, where that is all there is to close.
std::optional<BRep> drop_planar_inner_loops(
    const BRep& solid,
    const std::vector<bool>& gone,
    double tolerance
) {

    if (solid.solid_count() != 1 || solid.m_solids[0].shells.size() != 1)
        return std::nullopt;

    std::set<std::pair<int, size_t>> dropped;

    if (!note_bordering_loops(solid, gone, dropped) || !loops_border_gone(solid, gone, dropped))
        return std::nullopt;

    const BRepRef& shell = solid.m_solids[0].shells[0];
    const std::vector<BRepRef>& faces = solid.m_shells[shell.index].faces;
    Copier copier{solid};

    for (const BRepRef& f : faces)
        if (!gone[f.index])
            copier.surface(solid.m_faces[f.index].surface_index);

    std::vector<BRepRef> kept;

    for (const BRepRef& f : faces)
        if (!gone[f.index])
            kept.push_back({copier.face(f.index, dropped), f.orientation});

    BRep& made = copier.part;
    made.add_solid({{made.add_shell(kept), shell.orientation}});

    if (brep_check::check(made).valid() && made.is_solid() && made.volume_exact() > tolerance)
        return made;

    return std::nullopt;
}

// ═══════════════════════════════════════════════════════════════════════════
// Gap left by deleted faces
// ═══════════════════════════════════════════════════════════════════════════

/// Return the rotation of the z axis to a direction.
Xform z_to_direction(const Vector& direction) {

    const Vector d = direction.normalized();

    if (d[2] > 1.0 - 1e-15)
        return Xform::identity();

    if (d[2] < -1.0 + 1e-15)
        return Xform::rotation_x(0.5 * TURN);

    return Xform::rotation(Vector(-d[1], d[0], 0.0), std::atan2(std::hypot(d[0], d[1]), d[2]));
}

/// Return a tool turned from the z axis to a direction and moved from the origin to a point.
BRep placed(BRep tool, const Vector& direction, const Point& at) {

    tool.transform(z_to_direction(direction));
    tool.transform(Xform::translation(at[0], at[1], at[2]));

    return tool;
}

/// A face with its analytic surface and a point inside it.
struct FaceGeometry {
    Surface surface; // Surface, analytic where recognized.
    double out_sign = 1.0; // 1 where the surface normal points out of the solid, else -1.
    Point sample = Point(0, 0, 0); // Point inside the face.
    Vector sample_out = Vector(0, 0, 1); // Outward unit normal at the sample.
};

/// Return the geometry of a face; throws where it has no interior point.
FaceGeometry face_geometry(const BRep& solid, int f) {

    const Surface& raw = solid.m_surfaces[solid.m_faces[f].surface_index];
    FaceGeometry g;
    const bool sampled = brep_near::face_interior_sample(
        solid,
        f,
        g.sample,
        g.sample_out
    );
    require(sampled, "Face has no interior point");
    g.sample_out = g.sample_out.normalized();
    g.surface = raw;
    g.out_sign = sign_if(solid.face_orientation(f) == F);

    if (raw.kind() != Surface::Kind::Nurbs)
        return g;

    const Surface form = Surface::recognized(raw.nurbs(), 1e-8);

    if (!elementary(form))
        return g;

    const std::pair<double, double> uv = form.closest_parameters(g.sample);
    const Vector normal = form.normal_at(uv.first, uv.second);

    if (form.point_at(uv.first, uv.second).distance(g.sample) <= 1e-5 && normal.magnitude() > 0.5) {
        g.surface = form;
        g.out_sign = sign_of(normal.dot(g.sample_out));
    }

    return g;
}

/// A face that stays and the deleted faces it borders.
struct Neighbor {
    int face; // Face that stays.
    std::vector<int> deleted; // Deleted faces across its edges.
};

/// Note that a face borders a deleted face.
void note_neighbor(int face, int deleted, std::vector<Neighbor>& neighbors) {

    for (Neighbor& n : neighbors) {
        if (n.face != face)
            continue;

        if (std::find(n.deleted.begin(), n.deleted.end(), deleted) == n.deleted.end())
            n.deleted.push_back(deleted);

        return;
    }

    neighbors.push_back({face, {deleted}});
}

/// Return the faces beside the deleted ones in the order their loops meet them.
std::vector<Neighbor> neighbors_of(
    const BRep& solid,
    const std::vector<int>& deleted,
    const std::vector<bool>& gone
) {

    std::vector<Neighbor> neighbors;

    for (int f : deleted)
        for (const BRepRef& w : solid.m_faces[f].wires)
            for (const BRepRef& r : solid.m_wires[w.index].edges) {
                if (solid.m_edges[r.index].degenerated)
                    continue;

                for (const BRepRef& other : solid.edge_faces(r.index))
                    if (!gone[other.index])
                        note_neighbor(other.index, f, neighbors);
            }

    require(!neighbors.empty(), "The faces to delete border no other face");

    return neighbors;
}

/// Box well past a solid and its surfaces.
struct Bounds {
    Point lo; // Lowest corner.
    Point hi; // Highest corner.
    Point middle; // Centre.
    double diagonal; // Diagonal of the solid, at least 1.
    double reach; // Length past the box from any point in it.

    /// Return the box as a solid.
    BRep solid() const {

        BRep b = BRep::create_box(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]);
        b.transform(Xform::translation(middle[0], middle[1], middle[2]));

        return b;
    }

    /// Return a box reaching past the bounds on one side of a plane.
    BRep half_space(const Point& on_plane, const Vector& inside) const {

        const Vector n = inside.normalized();
        const Point foot = middle - n * (middle - on_plane).dot(n);

        return placed(BRep::create_box(2.0 * reach, 2.0 * reach, 2.0 * reach), n, foot + n * reach);
    }
};

/// Return the bounds of a solid.
Bounds bounds_of(const BRep& solid) {

    Extent extent;
    extent.add_vertices(solid);

    for (const Surface& s : solid.m_surfaces) {
        const AABB box = s.aabb();
        extent.add(box.min_point(), box.max_point());
    }

    const Point& lo = extent.lo;
    const Point& hi = extent.hi;
    Bounds bounds;
    bounds.diagonal = std::max(lo.distance(hi), 1.0);
    const double pad = 0.5 * bounds.diagonal + 1.0;
    bounds.lo = Point(lo[0] - pad, lo[1] - pad, lo[2] - pad);
    bounds.hi = Point(hi[0] + pad, hi[1] + pad, hi[2] + pad);

    for (int d = 0; d < 3; ++d)
        bounds.middle[d] = 0.5 * (bounds.lo[d] + bounds.hi[d]);

    bounds.reach = bounds.lo.distance(bounds.hi) + 10.0;

    return bounds;
}

/// Side of a neighbor's surface the deleted faces lie on.
enum class Side {
    Within, // Inside its material.
    Beyond, // Outside its material.
};

/// Solid bounded by a neighbor's surface.
struct Tool {
    BRep solid; // Solid inside the surface.
    bool outside; // Whether the material lies outside of it.
};

/// Return the vector to a point from the axis, centre or tube its surface turns about.
Vector away_from_axis(const FaceGeometry& g, const Point& p) {

    const Surface& s = g.surface;

    if (s.kind() == Surface::Kind::Sphere)
        return p - s.origin();

    if (!has_axis(s))
        return g.sample_out;

    const Vector d = p - s.origin();
    const Vector z = s.z().normalized();
    const Vector radial = d - z * d.dot(z);

    if (s.kind() != Surface::Kind::Torus)
        return radial;

    Vector direction = s.x();

    if (radial.magnitude() > 1e-12)
        direction = radial.normalized();

    return p - (s.origin() + direction * s.radius());
}

/// A solid with the faces to delete and those beside them.
struct Gap {
    const BRep& solid; // Solid to change.
    double tolerance; // Tolerance of the result.
    std::vector<bool> gone; // Whether each face is deleted.
    std::vector<int> deleted; // Faces to delete in the order given.
    std::vector<FaceGeometry> geometry; // Geometry of each face.
    std::vector<Neighbor> neighbors; // Faces beside the deleted ones.
    Bounds bounds; // Bounds of the solid.
    brep_classify::Solid cls; // Classifier of the solid.

    /// Return the surface of a face widened past the bounds.
    Surface wide_surface(int f) const {

        Surface s = geometry[f].surface;
        widen_analytic(s, bounds.reach);

        return s;
    }

    /// Return whether two surfaces, widened past the bounds, are one.
    bool coincident(const Surface& a, const Surface& b) const {

        Surface wide_a = a;
        Surface wide_b = b;
        widen_analytic(wide_a, bounds.reach);
        widen_analytic(wide_b, bounds.reach);

        return wide_a.coincident(wide_b, std::max(10.0 * tolerance, 1e-6)) != 0;
    }

    /// Append three points of every edge of a face.
    void append_edge_points(int f, std::vector<Point>& points) const {
        for (const BRepRef& w : solid.m_faces[f].wires)
            for (const BRepRef& r : solid.wire_edges(w)) {
                if (solid.m_edges[r.index].curve_3d_index < 0 || solid.m_edges[r.index].degenerated)
                    continue;

                const Curve c = solid.edge_curve(r.index);
                const std::pair<double, double> domain = c.domain();

                for (double fraction : {0.25, 0.5, 0.75})
                    points.push_back(
                        c.point_at(domain.first + (domain.second - domain.first) * fraction)
                    );
            }
    }

    /// Return the parameter box of points on the pcurves of a face.
    Extent parameter_box(int f) const {

        Extent box;
        const int surface = solid.m_faces[f].surface_index;

        for (const BRepRef& w : solid.m_faces[f].wires)
            for (const BRepRef& r : solid.wire_edges(w))
                for (const BRepCurveOnSurface& p : solid.m_edges[r.index].pcurves) {
                    if (p.surface_index != surface || p.curve_2d_index < 0)
                        continue;

                    const std::pair<double, double> range = solid.pcurve_range(p, false);
                    const Curve2d& pcurve = solid.m_curves_2d[p.curve_2d_index];

                    for (int k = 0; k <= 4; ++k) {
                        const Point uv = pcurve.point_at(
                            range.first + (range.second - range.first) * k / 4.0
                        );
                        box.add(uv, uv);
                    }
                }

        return box;
    }

    /// Return points of a face: its sample, points of its edges and a grid inside it.
    std::vector<Point> face_samples(int f) const {

        std::vector<Point> points = {geometry[f].sample};
        append_edge_points(f, points);
        const Extent box = parameter_box(f);

        if (!(box.hi[0] > box.lo[0] && box.hi[1] > box.lo[1]))
            return points;

        const Surface& raw = solid.m_surfaces[solid.m_faces[f].surface_index];

        for (int i = 1; i <= 3; ++i)
            for (int j = 1; j <= 3; ++j) {
                const double u = box.lo[0] + (box.hi[0] - box.lo[0]) * i / 4.0;
                const double v = box.lo[1] + (box.hi[1] - box.lo[1]) * j / 4.0;

                if (brep_classify::face_uv(
                    cls,
                    f,
                    Point(u, v, 0.0),
                    tolerance
                ) == brep_classify::State::Inside)
                    points.push_back(raw.point_at(u, v));
            }

        return points;
    }

    /// Return the side of a neighbor's surface its deleted faces lie on; throws where on both.
    Side side_of(const Neighbor& neighbor) const {

        const FaceGeometry& g = geometry[neighbor.face];
        const Surface s = wide_surface(neighbor.face);
        const double v_sample = s.closest_parameters(g.sample).second;
        const double least = std::max(10.0 * tolerance, 1e-7 * bounds.diagonal);
        bool within = false;
        bool beyond = false;

        for (int d : neighbor.deleted)
            for (const Point& p : face_samples(d)) {
                const std::pair<double, double> uv = s.closest_parameters(p);
                Vector normal = s.normal_at(uv.first, uv.second);

                if (normal.magnitude() < 0.5)
                    normal = s.normal_at(uv.first, v_sample);

                if (normal.magnitude() < 0.5)
                    continue;

                const Vector out = normal.normalized() * g.out_sign;
                const double height = (p - s.point_at(uv.first, uv.second)).dot(out);
                within = within || height < -least;
                beyond = beyond || height > least;
            }

        require(within != beyond, "Deleted faces cross or lie on the surface of an adjacent face");

        if (within)
            return Side::Within;

        return Side::Beyond;
    }

    /// Return whether the material of a curved face lies on the side of its axis.
    bool material_inside(int f) const {

        const FaceGeometry& g = geometry[f];
        Point farthest = g.sample;
        Vector out = g.sample_out;
        double distance = away_from_axis(g, farthest).magnitude();
        const Surface s = wide_surface(f);

        for (const Point& p : face_samples(f)) {
            const double r = away_from_axis(g, p).magnitude();

            if (!(r > distance))
                continue;

            const std::pair<double, double> uv = s.closest_parameters(p);
            const Vector normal = s.normal_at(uv.first, uv.second);

            if (normal.magnitude() > 0.5) {
                distance = r;
                farthest = p;
                out = normal.normalized() * g.out_sign;
            }
        }

        return away_from_axis(g, farthest).dot(out) > 0.0;
    }

    /// Return the cylinder of a cylindrical face, past the bounds at both ends.
    BRep cylinder_tool(const Surface& s) const {

        const Vector z = s.z().normalized();
        const double length = bounds.reach + bounds.middle.distance(s.origin());

        return placed(BRep::create_cylinder(s.radius(), 2.0 * length), z, s.origin() - z * length);
    }

    /// Return the cone of a conical face from its apex past the bounds.
    BRep cone_tool(const Surface& s) const {

        const double slope = std::tan(s.minor());
        require(std::abs(slope) >= 1e-9, "Closing a gap against a cone with no taper");
        const Vector z = s.z().normalized();
        const Point apex = s.origin() - z * (s.radius() / slope);
        Vector up = z * -1.0;

        if (slope > 0.0)
            up = z;

        const double length = bounds.reach + bounds.middle.distance(apex);

        return placed(
            BRep::create_cone(length * std::abs(slope), length),
            up * -1.0,
            apex + up * length
        );
    }

    /// Return the solid bounded by the surface of a face; throws where it is freeform.
    Tool tool_of(int f) const {

        const FaceGeometry& g = geometry[f];
        const Surface& s = g.surface;

        if (s.kind() == Surface::Kind::Plane)
            return {bounds.half_space(g.sample, g.sample_out * -1.0), false};

        if (s.kind() == Surface::Kind::Cylinder)
            return {cylinder_tool(s), !material_inside(f)};

        if (s.kind() == Surface::Kind::Sphere)
            return {
                placed(BRep::create_sphere(s.radius()), s.z(), s.origin()),
                !material_inside(f)
            };

        if (s.kind() == Surface::Kind::Torus) {
            const bool open = s.radius() > s.minor() + tolerance;
            require(open, "Closing a gap against a torus whose tube reaches its axis");

            return {
                placed(BRep::create_torus(s.radius(), s.minor()), s.z(), s.origin()),
                !material_inside(f)
            };
        }

        if (s.kind() == Surface::Kind::Cone)
            return {cone_tool(s), !material_inside(f)};

        throw std::runtime_error("Closing a gap against an unsupported freeform neighbor surface");
    }

    /// Return whether an edge is a line along a cylinder with another staying surface across it.
    bool ends_sector(int f, int e) const {

        const BRepEdge& edge = solid.m_edges[e];

        if (edge.degenerated || edge.curve_3d_index < 0)
            return false;

        const Curve c = analytic_form(solid.edge_curve(e), 1e-8);

        if (c.kind() != Curve::Kind::Line)
            return false;

        const Vector direction = c.evaluate(c.domain().first, 1)[1].normalized();

        if (direction.cross(geometry[f].surface.z().normalized()).magnitude() > 1e-6)
            return false;

        if (borders_gone(solid, gone, e))
            return false;

        for (const BRepRef& other : solid.edge_faces(e))
            if (!coincident(geometry[other.index].surface, geometry[f].surface))
                return true;

        return false;
    }

    /// Return the half space through a cylinder's axis and an edge that holds points of its face.
    std::optional<BRep> sector_half(
        const Surface& s,
        int e,
        const std::vector<Point>& samples
    ) const {

        const Curve c = solid.edge_curve(e);
        const Vector z = s.z().normalized();
        const Vector arm = c.point_at(c.domain().first) - s.origin();
        Vector side = z.cross(arm - z * arm.dot(z));

        if (side.magnitude() <= 1e-12)
            return std::nullopt;

        side = side.normalized();
        const double least = 1e-7 * bounds.diagonal;
        bool above = false;
        bool below = false;

        for (const Point& p : samples) {
            const double height = (p - s.origin()).dot(side);
            above = above || height > least;
            below = below || height < -least;
        }

        const std::string why = "Closing a gap against a cylinder turning more than half way round "
            "between straight edges";
        require(above != below, why);

        if (!above)
            side = side * -1.0;

        return bounds.half_space(s.origin(), side);
    }

    /// Return what lies outside a convex cylinder within the sector its straight edges bound.
    std::optional<BRep> sector_cut(int f) const {

        const Surface& s = geometry[f].surface;

        if (s.kind() != Surface::Kind::Cylinder || !material_inside(f))
            return std::nullopt;

        const std::vector<Point> samples = face_samples(f);
        std::optional<BRep> sector;

        for (const BRepRef& w : solid.m_faces[f].wires)
            for (const BRepRef& r : solid.m_wires[w.index].edges) {
                if (!ends_sector(f, r.index))
                    continue;

                const std::optional<BRep> half = sector_half(s, r.index, samples);

                if (half && sector)
                    sector = boolean(*sector, *half, bop::Operation::Intersection);
                else if (half)
                    sector = half;
            }

        if (!sector)
            return std::nullopt;

        return boolean(*sector, tool_of(f).solid, bop::Operation::Difference);
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Region the neighbors bound
// ═══════════════════════════════════════════════════════════════════════════

/// A neighbor surface already used.
struct UsedSurface {
    Surface surface; // Widened surface.
    Vector out; // Outward normal of its face.
    Side side; // Side the deleted faces lie on.
};

/// Tools of the neighbors, by how they bound the region.
struct Region {
    const Gap& gap; // Gap to close.
    std::vector<UsedSurface> used = {}; // Surfaces already used.
    std::vector<BRep> planes = {}; // Half spaces that hold the region.
    std::vector<BRep> curved = {}; // Curved tools that hold the region.
    std::vector<BRep> outside = {}; // Tools the region lies outside of.
    std::vector<BRep> beyond = {}; // Tools the region is the sum of.
    std::vector<BRep> cuts = {}; // Sector parts outside the region.
    std::vector<int> holders = {}; // Neighbors whose material holds the deleted faces.
    std::vector<Surface> run_on = {}; // Widened surfaces of the neighbors.

    /// Return whether a surface with the same outward side is already used.
    bool already_used(int f, Side side, const Surface& wide) const {

        const FaceGeometry& g = gap.geometry[f];

        for (const UsedSurface& u : used) {
            if (u.side != side || !gap.coincident(u.surface, g.surface))
                continue;

            const std::pair<double, double> uv = wide.closest_parameters(g.sample);
            const Vector normal = wide.normal_at(uv.first, uv.second) * g.out_sign;

            if (normal.dot(g.sample_out) * u.out.dot(g.sample_out) > 0.0)
                return true;
        }

        return false;
    }

    /// Add the tool of a face to the list for its side.
    void add_tool(int f, Side side) {

        Tool tool = gap.tool_of(f);

        if (side == Side::Beyond) {
            if (tool.outside)
                beyond.push_back(
                    boolean(gap.bounds.solid(), tool.solid, bop::Operation::Difference)
                );
            else
                beyond.push_back(std::move(tool.solid));
        } else if (tool.outside) {
            outside.push_back(std::move(tool.solid));
        } else if (gap.geometry[f].surface.kind() == Surface::Kind::Plane) {
            planes.push_back(std::move(tool.solid));
        } else {
            curved.push_back(std::move(tool.solid));
        }
    }

    /// Add the bounds a neighbor gives.
    void add(const Neighbor& neighbor) {

        const int f = neighbor.face;

        for (int d : gap.deleted)
            require(
                !gap.coincident(gap.geometry[d].surface, gap.geometry[f].surface),
                "Deleting a face that lies on the surface of a face beside it"
            );

        const Side side = gap.side_of(neighbor);
        run_on.push_back(gap.wide_surface(f));

        if (side == Side::Within) {
            holders.push_back(f);
            std::optional<BRep> cut = gap.sector_cut(f);

            if (cut) {
                cuts.push_back(std::move(*cut));

                return;
            }
        }

        if (already_used(f, side, run_on.back()))
            return;

        used.push_back({run_on.back(), gap.geometry[f].sample_out, side});
        add_tool(f, side);
    }

    /// Return the region within the neighbors that hold it, none where no neighbor does.
    std::optional<BRep> held_region() const {

        if (planes.empty() && curved.empty() && outside.empty() && cuts.empty())
            return std::nullopt;

        std::optional<BRep> region;

        for (const std::vector<BRep>* tools : {&planes, &curved})
            for (const BRep& tool : *tools) {
                if (region)
                    region = boolean(*region, tool, bop::Operation::Intersection);
                else
                    region = tool;
            }

        if (!region)
            region = gap.bounds.solid();

        for (const std::vector<BRep>* tools : {&outside, &cuts})
            for (const BRep& tool : *tools)
                region = boolean(*region, tool, bop::Operation::Difference);

        return region;
    }

    /// Return the solid all neighbors bound; throws where they bound none.
    BRep solid() const {

        std::optional<BRep> region = held_region();

        if (!beyond.empty()) {
            BRep sum = beyond[0];

            for (size_t i = 1; i < beyond.size(); ++i)
                sum = boolean(sum, beyond[i], bop::Operation::Union);

            if (region)
                region = boolean(*region, sum, bop::Operation::Intersection);
            else
                region = std::move(sum);
        }

        const bool bounded = region && region->face_count() > 0 && region->is_solid();
        require(bounded, "Neighbor tools did not bound a valid region");

        return *region;
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Faces of a result matched with the solid
// ═══════════════════════════════════════════════════════════════════════════

/// Points of a face to compare with surfaces.
struct FacePoints {
    Point inside; // Point inside the face.
    Vector normal; // Normal there.
    std::vector<Point> points = {}; // Inside point and edge middles.
};

/// Return the points of a face of x.
FacePoints face_points(const BRep& x, int f) {

    FacePoints out;

    if (brep_near::face_interior_sample(
        x,
        f,
        out.inside,
        out.normal
    )) {
        out.normal = out.normal.normalized();
        out.points.push_back(out.inside);
    }

    for (const BRepRef& w : x.m_faces[f].wires)
        for (const BRepRef& r : x.m_wires[w.index].edges) {
            if (x.m_edges[r.index].degenerated || x.m_edges[r.index].curve_3d_index < 0)
                continue;

            const Curve c = x.edge_curve(r.index);
            const std::pair<double, double> domain = c.domain();
            out.points.push_back(c.point_at(0.5 * (domain.first + domain.second)));
        }

    return out;
}

/// Solids of a BRep by whether they fill the gap.
struct Pieces {
    std::vector<int> kept; // Solids that hold part of a deleted face.
    std::vector<int> rest; // Other solids.
};

/// Compares faces of results with faces and surfaces of the solid.
struct Matcher {
    const Gap& gap; // Gap to close.
    const Region& region; // Region the neighbors bound.
    double within; // Distance that counts as matching.

    /// Return whether a surface passes a face's inside point along the face.
    bool touches(const Surface& s, const FacePoints& face) const {

        const std::pair<double, double> uv = s.closest_parameters(face.inside);

        if (s.point_at(uv.first, uv.second).distance(face.inside) > within)
            return false;

        const Vector n = s.normal_at(uv.first, uv.second);

        return !(n.magnitude() > 0.5 && std::abs(n.normalized().dot(face.normal)) < 1.0 - 2e-3);
    }

    /// Return whether all points of a face lie on a surface.
    bool holds(const Surface& s, const FacePoints& face) const {

        for (const Point& p : face.points)
            if (s.distance(p) > 2.0 * within)
                return false;

        return true;
    }

    /// Return whether a face of x lies in one of some faces of the solid.
    bool in_faces(const BRep& x, int fx, const std::vector<int>& faces) const {

        const FacePoints face = face_points(x, fx);

        if (face.points.empty())
            return false;

        for (int d : faces) {
            const Surface s = gap.wide_surface(d);

            if (!touches(s, face))
                continue;

            if (point_in_face(
                gap.cls,
                gap.solid,
                d,
                face.inside,
                within,
                true
            ) &&
                holds(s, face))
                return true;
        }

        return false;
    }

    /// Return whether a face of x lies on the surface of a neighbor.
    bool runs_on(const BRep& x, int fx) const {

        const FacePoints face = face_points(x, fx);

        if (face.points.empty())
            return false;

        for (const Surface& s : region.run_on)
            if (touches(s, face) && holds(s, face))
                return true;

        return false;
    }

    /// Return whether one of some faces of x lies in a deleted face.
    bool any_deleted(const BRep& x, const std::vector<int>& faces) const {

        for (int fx : faces)
            if (in_faces(x, fx, gap.deleted))
                return true;

        return false;
    }

    /// Return whether a face of x lies in a deleted face, on a neighbor's surface or in a holder.
    bool closes(const BRep& x, int fx, bool holders_count) const {

        if (in_faces(x, fx, gap.deleted) || runs_on(x, fx))
            return true;

        return holders_count && in_faces(x, fx, region.holders);
    }

    /// Return the solids of x that fill the gap; throws where other faces bound one of them.
    Pieces pieces(const BRep& x, bool holders_count) const {

        Pieces out;

        for (int index = 0; index < x.solid_count(); ++index) {
            std::vector<int> faces;

            for (const BRepRef& sh : x.m_solids[index].shells)
                for (const BRepRef& f : x.m_shells[sh.index].faces)
                    faces.push_back(f.index);

            if (!any_deleted(x, faces)) {
                out.rest.push_back(index);
                continue;
            }

            const std::string why = "The faces round the gap do not close it alone: "
                "their surfaces run on into other faces of the solid";

            for (int fx : faces)
                require(closes(x, fx, holders_count), why);

            out.kept.push_back(index);
        }

        return out;
    }

    /// Return whether every face of a region lies on a neighbor and in no deleted face.
    bool bounded_by_neighbors(const BRep& q) const {

        for (int fq = 0; fq < q.face_count(); ++fq)
            if (!runs_on(q, fq) || in_faces(q, fq, gap.deleted))
                return false;

        return true;
    }

    /// Return whether a region holds the deleted faces, the holders and the vertices of the solid.
    bool holds_solid(const BRep& q) const {

        const brep_classify::Solid cls(q, false);

        for (int d : gap.deleted)
            if (brep_classify::point(cls, gap.geometry[d].sample, gap.tolerance) !=
                brep_classify::State::Inside)
                return false;

        for (int h : region.holders)
            if (brep_classify::point(cls, gap.geometry[h].sample, within) ==
                brep_classify::State::Outside)
                return false;

        for (const BRepVertex& v : gap.solid.m_vertices)
            if (brep_classify::point(cls, v.point, within) == brep_classify::State::Outside)
                return false;

        return true;
    }

    /// Return whether a region is the solid with its gap closed already.
    bool complete(const BRep& q) const {

        const BRep& solid = gap.solid;

        if (solid.solid_count() != 1 || solid.m_solids[0].shells.size() != 1)
            return false;

        if (q.solid_count() != 1 || !region.beyond.empty())
            return false;

        if (int(region.holders.size()) != solid.face_count() - int(gap.deleted.size()))
            return false;

        if (!bounded_by_neighbors(q) || !(q.volume_exact() > solid.volume_exact() + gap.tolerance))
            return false;

        return holds_solid(q);
    }
};

/// What the solid and the region the neighbors bound have alone.
struct Differences {
    BRep lost; // Solid without the region.
    BRep gained; // Region without the solid.
    Pieces lost_pieces; // Pieces of the first by whether they fill the gap.
    Pieces gained_pieces; // Pieces of the second by whether they fill the gap.
};

/// Return the region with the pieces away from the gap undone, none where a boolean fails.
std::optional<BRep> corrected_region(const BRep& q, const Differences& d) {

    try {
        BRep out = q;

        if (!d.gained_pieces.rest.empty())
            out = boolean(
                out,
                solids_of(d.gained, d.gained_pieces.rest),
                bop::Operation::Difference
            );

        if (!d.lost_pieces.rest.empty())
            out = boolean(out, solids_of(d.lost, d.lost_pieces.rest), bop::Operation::Union);

        if (out.face_count() > 0 && out.is_solid())
            return out;
    } catch (const std::exception&) {
        return std::nullopt;
    }

    return std::nullopt;
}

/// Return the solid with the pieces at the gap taken away and added.
BRep corrected_solid(const BRep& solid, const Differences& d) {

    BRep out = solid;

    if (!d.lost_pieces.kept.empty())
        out = boolean(out, solids_of(d.lost, d.lost_pieces.kept), bop::Operation::Difference);

    if (!d.gained_pieces.kept.empty())
        out = boolean(out, solids_of(d.gained, d.gained_pieces.kept), bop::Operation::Union);

    return out;
}

/// Return the solid with its gap closed by the region its neighbors bound.
BRep closed_solid(const BRep& solid, const BRep& q, const Matcher& matcher) {

    Differences d;
    d.lost = boolean(solid, q, bop::Operation::Difference);
    d.gained = boolean(q, solid, bop::Operation::Difference);
    d.lost_pieces = matcher.pieces(d.lost, true);
    d.gained_pieces = matcher.pieces(d.gained, false);
    const bool changed = !d.lost_pieces.kept.empty() || !d.gained_pieces.kept.empty();
    require(changed, "The faces round the gap run on along the deleted faces themselves");

    if (d.lost_pieces.rest.empty() && d.gained_pieces.rest.empty())
        return q;

    const std::optional<BRep> corrected = corrected_region(q, d);

    if (corrected)
        return *corrected;

    return corrected_solid(solid, d);
}

/// Return the geometry of every face of a solid.
std::vector<FaceGeometry> face_geometries(const BRep& solid) {

    std::vector<FaceGeometry> geometry;

    for (int f = 0; f < solid.face_count(); ++f)
        geometry.push_back(face_geometry(solid, f));

    return geometry;
}

}

BRep delete_faces(const BRep& solid, const std::vector<int>& faces, double tolerance) {

    require(solid.is_solid() && !faces.empty(), "Faces are deleted on a solid");
    std::vector<bool> gone(solid.face_count(), false);
    std::vector<int> deleted;

    for (int f : faces) {
        require(f >= 0 && f < solid.face_count(), "A face to delete is not of the solid");

        if (!gone[f])
            deleted.push_back(f);

        gone[f] = true;
    }

    require(int(deleted.size()) < solid.face_count(), "Deleting every face of a solid");
    const std::optional<BRep> direct = drop_planar_inner_loops(solid, gone, tolerance);

    if (direct)
        return *direct;

    const Gap gap{
        solid,
        tolerance,
        gone,
        deleted,
        face_geometries(solid),
        neighbors_of(solid, deleted, gone),
        bounds_of(solid),
        brep_classify::Solid(solid, false),
    };
    Region region{gap};

    for (const Neighbor& neighbor : gap.neighbors)
        region.add(neighbor);

    const BRep q = region.solid();
    const Matcher matcher{gap, region, std::max(50.0 * tolerance, 1e-5)};

    if (matcher.complete(q))
        return q;

    const BRep out = closed_solid(solid, q, matcher);

    for (int fx = 0; fx < out.face_count(); ++fx) {
        const bool left = matcher.in_faces(out, fx, deleted);
        require(!left, "The faces round the gap do not close it: part of a deleted face is left");
    }

    const bool valid = out.face_count() > 0 && out.is_solid() && out.volume_exact() > tolerance;
    require(valid, "Closing the gap leaves no valid solid");

    return out;
}

}
