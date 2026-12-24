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
#include <optional>
#include <stdexcept>
#include <utility>

namespace laika_cpp::brep_sweep {
namespace {

constexpr BRepOrientation F = BRepOrientation::Forward;
constexpr BRepOrientation R = BRepOrientation::Reversed;
constexpr double PI = Tolerance::PI;

/// Throw the reason where a condition does not hold.
void require(bool ok, const char* why) {
    if (!ok)
        throw std::runtime_error(why);
}

/// Return 1 for a forward orientation and -1 for any other.
double sign_of(BRepOrientation orientation) {

    if (orientation == F)
        return 1.0;

    return -1.0;
}

// ═══════════════════════════════════════════════════════════════════════════
// Motions
// ═══════════════════════════════════════════════════════════════════════════

/// Return the turn about the line through a point along an axis.
Xform about(const Point& p, const Vector& axis, double angle) {

    const Xform there = Xform::translation(p[0], p[1], p[2]);
    const Xform back = Xform::translation(-p[0], -p[1], -p[2]);

    return there * (Xform::rotation(axis, angle) * back);
}

/// A slide along an axis or a turn about the line through a point along it.
struct Motion {
    bool turn = false; // Whether it is a turn.
    Point origin; // Point on the axis of a turn.
    Vector axis; // Unit axis.
    double amount = 0.0; // Length of a slide or angle of a turn.
    bool whole = false; // Whether it is a whole turn.
    bool solid = false; // Whether spheres are made of circles off the axis.

    /// Return the vector from the axis to a point, square to the axis.
    Vector off(const Point& p) const {

        const Vector d = p - origin;

        return d - axis * d.dot(axis);
    }

    /// Return the point of the axis nearest a point.
    Point on_axis(const Point& p) const {
        return origin + axis * (p - origin).dot(axis);
    }

    /// Return the velocity of a point.
    Vector velocity(const Point& p) const {

        if (turn)
            return axis.cross(p - origin);

        return axis;
    }

    /// Return the transform of the whole motion.
    Xform end() const {

        if (turn)
            return about(origin, axis, amount);

        return Xform::translation(axis[0] * amount, axis[1] * amount, axis[2] * amount);
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Surfaces a curve sweeps
// ═══════════════════════════════════════════════════════════════════════════

/// The surface a curve sweeps, one parameter the motion and the other running along the curve.
struct Swept {
    Surface surface; // Surface.
    bool flat = false; // Whether it is a plane, its parameters taken from points.
    double p0 = 0.0; // Parameter along the curve at its start.
    double k = 1.0; // Direction of that parameter.
    double t0 = 0.0; // Curve parameter at its start.
    bool spherical = false; // Whether it is a sphere swept by a circle off its meridians.
};

/// Return a surface with its parameter in one direction measured along a curve on it.
Swept run_along(const Surface& s, int direction, const Curve& c) {

    const double t0 = c.domain().first;
    const double t1 = c.domain().second;
    const std::pair<double, double> start = s.closest_parameters(c.point_at(t0));
    const std::pair<double, double> next = s.closest_parameters(c.point_at(t0 + 1e-3 * (t1 - t0)));
    double p0 = start.first;
    double d = next.first - p0;

    if (direction != 0) {
        p0 = start.second;
        d = next.second - p0;
    }

    if (s.period(direction) > 0.0)
        d = std::remainder(d, s.period(direction));

    double k = -1.0;

    if (d > 0.0)
        k = 1.0;

    return {s, false, p0, k, t0};
}

/// Return whether every control point of a curve lies in the plane through a point with a normal.
bool net_in_plane(const Curve& c, const Point& p, const Vector& normal) {

    const NurbsCurve& net = c.nurbs();

    for (int i = 0; i < net.cv_count(); ++i)
        if (!(std::abs((net.get_cv(i) - p).dot(normal)) < 1e-10))
            return false;

    return true;
}

/// Return the surface a curve sweeps in a slide.
Swept slid(const Curve& c, const Motion& m) {

    const double t0 = c.domain().first;
    const double t1 = c.domain().second;
    const Point start = c.point_at(t0);

    if (c.kind() == Curve::Kind::Line) {
        const Vector n = c.x().cross(m.axis);
        require(
            n.magnitude() > 1e-12,
            "An edge of the profile lies along the direction of the extrusion"
        );

        return {Surface::plane(start, n.normalized(), c.x()), true};
    }

    if (c.kind() == Curve::Kind::Circle && c.z().cross(m.axis).magnitude() < 1e-12)
        return run_along(
            Surface::cylinder(
                c.origin(),
                m.axis,
                c.x(),
                c.radius()
            ),
            0,
            c
        );

    Vector n(0, 0, 0);

    for (int i = 1; i <= 8 && n.magnitude() < 1e-9; ++i)
        n = (c.point_at(t0 + (t1 - t0) * i / 8) - start).cross(m.axis);

    if (n.magnitude() >= 1e-9 && net_in_plane(c, start, n.normalized()))
        return {Surface::plane(start, n.normalized(), m.axis), true};

    return {
        Surface::extrusion(
            c,
            m.axis,
            0.0,
            m.amount
        ),
        false,
        t0,
        1.0,
        t0
    };
}

/// Return the unit vector from the axis to the first of four points of a curve that is off it.
Vector half_plane(const Curve& c, const Motion& m, double tolerance) {

    const std::pair<double, double> domain = c.domain();
    Vector x(0, 0, 0);

    for (double fraction : {0.5, 0.0, 1.0, 0.25})
        if (x.magnitude() <= tolerance)
            x = m.off(c.point_at(domain.first + (domain.second - domain.first) * fraction));

    return x.normalized();
}

/// Return whether a line or circle lies in the half plane through the axis along x.
bool is_meridian(
    const Curve& c,
    const Motion& m,
    const Vector& x,
    double tolerance
) {

    if (c.kind() != Curve::Kind::Line && c.kind() != Curve::Kind::Circle)
        return false;

    const std::pair<double, double> domain = c.domain();

    for (int i = 0; i <= 4; ++i) {
        const Vector q = m.off(c.point_at(domain.first + (domain.second - domain.first) * i / 4));

        if (!((q - x * q.dot(x)).magnitude() <= tolerance && q.dot(x) >= -tolerance))
            return false;
    }

    return true;
}

/// Return the cylinder, plane or cone a line in the half plane along x turns into.
Swept turned_line(const Curve& c, const Motion& m, const Vector& x) {

    const double axial = c.x().dot(m.axis);
    const double radial = c.x().dot(x);
    const Point start = c.point_at(c.domain().first);
    const Point end = c.point_at(c.domain().second);

    if (std::abs(radial) < 1e-12)
        return run_along(
            Surface::cylinder(
                m.on_axis(start),
                m.axis,
                x,
                m.off(start).magnitude()
            ),
            1,
            c
        );

    if (std::abs(axial) < 1e-12)
        return {Surface::plane(m.on_axis(start), m.axis, x), true};

    Point widest = end;

    if (m.off(start).magnitude() > m.off(end).magnitude())
        widest = start;

    double rise = -radial;

    if (axial > 0.0)
        rise = radial;

    const double half_angle = std::atan2(rise, std::abs(axial));
    const double radius = m.off(widest).magnitude();

    return run_along(
        Surface::cone(
            m.on_axis(widest),
            m.axis,
            x,
            radius,
            half_angle
        ),
        1,
        c
    );
}

/// Return the sphere or torus a circle in the half plane along x turns into, if it is one.
std::optional<Swept> turned_circle(
    const Curve& c,
    const Motion& m,
    const Vector& x,
    double tolerance
) {

    if (!(std::abs(c.z().dot(m.axis)) < 1e-12 && std::abs(c.z().dot(x)) < 1e-12))
        return std::nullopt;

    const double major = m.off(c.origin()).dot(x);

    if (std::abs(major) <= tolerance)
        return run_along(
            Surface::sphere(
                c.origin(),
                m.axis,
                x,
                c.radius()
            ),
            1,
            c
        );

    if (major > c.radius() + tolerance)
        return run_along(
            Surface::torus(
                m.on_axis(c.origin()),
                m.axis,
                x,
                major,
                c.radius()
            ),
            1,
            c
        );

    return std::nullopt;
}

/// Longitudes of a curve on a sphere.
struct Longitudes {
    double low = 1e300; // Lowest.
    double high = -1e300; // Highest.
    bool clear = true; // Whether the curve keeps off the axis and the seam.
};

/// Return the longitudes of 65 points of a curve on a sphere about the axis.
Longitudes longitudes_of(
    const Curve& c,
    const Motion& m,
    const Surface& sphere,
    double tolerance
) {

    const std::pair<double, double> domain = c.domain();
    Longitudes range;

    for (int i = 0; i <= 64 && range.clear; ++i) {
        const Point q = c.point_at(domain.first + (domain.second - domain.first) * i / 64);
        const double u = std::remainder(sphere.closest_parameters(q).first, 2.0 * PI);
        range.clear = m.off(q).magnitude() > tolerance && std::abs(u) < PI - 1e-3;
        range.low = std::min(range.low, u);
        range.high = std::max(range.high, u);
    }

    return range;
}

/// Return the sphere a circle off the axis turns on, where one about the axis holds it.
std::optional<Swept> turned_on_sphere(const Curve& c, const Motion& m, double tolerance) {

    if (!(m.solid && c.kind() == Curve::Kind::Circle && c.z().cross(m.axis).magnitude() > 1e-9))
        return std::nullopt;

    const double t0 = c.domain().first;
    const double t1 = c.domain().second;
    const Vector n = c.z().normalized();
    const Vector w = c.origin() - m.origin;
    const double b = n.dot(m.axis);
    const double denominator = 1.0 - b * b;
    const double d = n.dot(w);
    const double e = m.axis.dot(w);
    const Point centre = m.origin + m.axis * ((e - b * d) / denominator);
    const Point on_circle_axis = c.origin() + n * ((b * e - d) / denominator);
    const Vector middle = m.off(c.point_at(0.5 * (t0 + t1)));

    if (!(centre.distance(on_circle_axis) <= tolerance && middle.magnitude() > tolerance))
        return std::nullopt;

    const Vector ux = middle.normalized();
    const Vector uy = m.axis.cross(ux);
    const double radius = c.point_at(t0).distance(centre);
    const Longitudes range = longitudes_of(
        c,
        m,
        Surface::sphere(
            centre,
            m.axis,
            ux,
            radius
        ),
        tolerance
    );

    if (!(range.clear && (range.high - range.low) + m.amount < 2.0 * PI - 2e-3))
        return std::nullopt;

    const double base = range.low - 1e-3;
    const Vector x = ux * std::cos(base) + uy * std::sin(base);

    return Swept{
        Surface::sphere(
            centre,
            m.axis,
            x,
            radius
        ),
        false,
        0.0,
        1.0,
        t0,
        true
    };
}

/// Return whether an open curve lies in a plane square to the axis and only leaves or nears it.
bool turns_in_plane(const Curve& c, const Motion& m, double tolerance) {

    if (m.whole || c.is_closed())
        return false;

    const double t0 = c.domain().first;
    const double t1 = c.domain().second;
    const Point start = c.point_at(t0);
    const double r0 = m.off(start).magnitude();
    const double r1 = m.off(c.point_at(t1)).magnitude();

    if (!(std::abs(r1 - r0) > tolerance) || !net_in_plane(c, start, m.axis))
        return false;

    double sign = -1.0;

    if (r1 > r0)
        sign = 1.0;

    for (int i = 0; i <= 32; ++i) {
        const double t = t0 + (t1 - t0) * i / 32;
        const Vector q = m.off(c.point_at(t));
        const Vector dq = c.tangent_at(t);
        double least = 1e-6;

        if (i == 0 || i == 32)
            least = -1e-12;

        const double bound = least * q.magnitude() * dq.magnitude();

        if (!(sign * q.dot(dq) >= bound))
            return false;
    }

    return true;
}

/// Return the surface a curve sweeps in a turn, analytic where it is one.
Swept turned(const Curve& c, const Motion& m, double tolerance) {

    const Vector x = half_plane(c, m, tolerance);
    const bool meridian = is_meridian(
        c,
        m,
        x,
        tolerance
    );

    if (meridian && c.kind() == Curve::Kind::Line)
        return turned_line(c, m, x);

    std::optional<Swept> made;

    if (meridian)
        made = turned_circle(
            c,
            m,
            x,
            tolerance
        );

    if (!made)
        made = turned_on_sphere(c, m, tolerance);

    if (made)
        return *made;

    const double t0 = c.domain().first;

    if (turns_in_plane(c, m, tolerance))
        return {Surface::plane(m.on_axis(c.point_at(t0)), m.axis, x), true};

    return {
        Surface::revolution(
            m.origin,
            m.axis,
            c,
            0.0,
            m.amount
        ),
        false,
        t0,
        1.0,
        t0
    };
}

/// Return the surface a curve sweeps in a motion.
Swept swept(const Curve& c, const Motion& m, double tolerance) {

    if (m.turn)
        return turned(c, m, tolerance);

    return slid(c, m);
}

// ═══════════════════════════════════════════════════════════════════════════
// Solid a sheet sweeps
// ═══════════════════════════════════════════════════════════════════════════

/// Least and most a sheet faces along a motion.
struct Slant {
    double least = 0.0; // Least part of the velocity along a normal.
    double most = 0.0; // Most part of it.

    /// Extend the range by a value.
    void add(double value) {

        least = std::min(least, value);
        most = std::max(most, value);
    }
};

/// End of a curve on the surface it sweeps.
struct SideEnd {
    int vertex = -1; // Vertex of the sheet.
    Point before; // Parameters before the motion.
    Point after; // Parameters after it.
};

/// Builds the solid a sheet sweeps.
struct Sweeper {
    const BRep& sheet; // Sheet to move.
    const Motion& m; // Motion.
    double tolerance; // Tolerance of the result.
    std::vector<BRepOrientation> turned = {}; // Orientation of each face in its shell.
    std::vector<bool> fixed = {}; // Whether each vertex stays on the axis.
    std::vector<int> uses = {}; // Uses of each edge by faces.
    bool ahead = false; // Whether the faces look along the motion.
    Xform end = Xform::identity(); // Transform of the whole motion.
    BRep b = BRep(); // Result.
    std::array<std::vector<int>, 2> vertices = {}; // New vertices at the start and the end.
    std::array<std::vector<int>, 2> edges = {}; // New edges at the start and the end.
    std::vector<int> rails = {}; // Edge each vertex draws.
    std::vector<BRepRef> faces = {}; // Faces of the result.

    /// Set what the sheet gives before anything moves.
    void prepare() {

        turned.assign(sheet.face_count(), F);

        for (const BRepShell& shell : sheet.m_shells)
            for (const BRepRef& r : shell.faces)
                turned[r.index] = r.orientation;

        for (const BRepVertex& v : sheet.m_vertices)
            fixed.push_back(m.turn && m.off(v.point).magnitude() <= tolerance);

        uses.assign(sheet.edge_count(), 0);

        for (const BRepFace& face : sheet.m_faces)
            for (const BRepRef& w : face.wires)
                for (const BRepRef& r : sheet.m_wires[w.index].edges)
                    if (!sheet.m_edges[r.index].degenerated)
                        ++uses[r.index];

        for (int last = 0; last < 2; ++last) {
            vertices[last].assign(sheet.vertex_count(), -1);
            edges[last].assign(sheet.edge_count(), -1);
        }

        rails.assign(sheet.vertex_count(), -1);
        end = m.end();
        b.name = "extrusion";

        if (m.turn)
            b.name = "revolution";
    }

    /// Return whether an edge stays on the axis.
    bool still(int i) const {

        const BRepEdge& e = sheet.m_edges[i];

        if (e.degenerated || !fixed[e.start_vertex] || !fixed[e.end_vertex])
            return false;

        const std::pair<double, double> range = sheet.edge_range(i);
        const Point middle = sheet.m_curves_3d[e.curve_3d_index].point_at(
            0.5 * (range.first + range.second)
        );

        return m.off(middle).magnitude() <= tolerance;
    }

    /// Return how far a face looks along the motion at its parameters (u, v).
    double slant_at(int f, double u, double v) const {

        const Surface& s = sheet.m_surfaces[sheet.m_faces[f].surface_index];

        return s.normal_at(u, v).dot(m.velocity(s.point_at(u, v))) * sign_of(turned[f]);
    }

    /// Extend a slant by three points of every edge of a face.
    void add_rim_slant(int f, Slant& slant) const {

        const BRepFace& face = sheet.m_faces[f];

        for (const BRepRef& w : face.wires)
            for (const BRepRef& r : sheet.m_wires[w.index].edges) {
                const BRepEdge& e = sheet.m_edges[r.index];

                if (e.degenerated)
                    continue;

                for (const BRepCurveOnSurface& use : e.pcurves) {
                    if (use.surface_index != face.surface_index)
                        continue;

                    const Curve2d pcurve = sheet.pcurve(use);
                    const std::pair<double, double> domain = pcurve.domain();

                    for (double fraction : {0.2, 0.5, 0.8}) {
                        const Point uv = pcurve.point_at(
                            domain.first + (domain.second - domain.first) * fraction
                        );
                        slant.add(slant_at(f, uv[0], uv[1]));
                    }
                }
            }
    }

    /// Extend a slant by the middle of every triangle of a face's mesh.
    void add_mesh_slant(int f, const Mesh& mesh, Slant& slant) const {

        const Surface& s = sheet.m_surfaces[sheet.m_faces[f].surface_index];
        const std::pair<std::vector<Point>, std::vector<std::vector<size_t>>> data =
            mesh.to_vertices_and_faces();

        for (const std::vector<size_t>& t : data.second) {
            const Point& corner = data.first[t[0]];
            const Vector sides = (data.first[t[1]] - corner) + (data.first[t[2]] - corner);
            const std::pair<double, double> uv = s.closest_parameters(corner + sides * (1.0 / 3.0));
            slant.add(slant_at(f, uv.first, uv.second));
        }
    }

    /// Note which way the sheet looks along the motion; throws where it looks both ways or neither.
    void set_direction() {

        Slant slant;

        for (int f = 0; f < sheet.face_count(); ++f)
            add_rim_slant(f, slant);

        if (slant.most <= tolerance && slant.least >= -tolerance) {
            const std::vector<Mesh> meshes = sheet.face_meshes();

            for (int f = 0; f < sheet.face_count(); ++f)
                add_mesh_slant(f, meshes[f], slant);
        }

        const double slack = std::max(tolerance, 1e-5 * (slant.most - slant.least));
        const bool moves = slant.most > tolerance || slant.least < -tolerance;
        require(moves, "The profile lies along its own motion");
        const bool one_way = !(slant.most > slack && slant.least < -slack);

        if (m.turn)
            require(one_way, "The profile crosses the axis it is turned about");
        else
            require(one_way, "The profile's faces look both ways along the direction");

        ahead = slant.most > -slant.least;
    }

    /// Return the new vertex of a vertex at the start or the end.
    int vertex(int i, int last) {

        if (m.whole || fixed[i])
            last = 0;

        if (vertices[last][i] < 0) {
            const BRepVertex& v = sheet.m_vertices[i];
            Point p = v.point;

            if (last)
                p = end.transform_point(v.point);

            vertices[last][i] = b.add_vertex(p, v.tolerance);
        }

        return vertices[last][i];
    }

    /// Return the new edge of an edge at the start or the end.
    int edge(int i, int last) {

        if (last && (m.whole || still(i)))
            last = 0;

        if (edges[last][i] >= 0)
            return edges[last][i];

        const BRepEdge& e = sheet.m_edges[i];
        int curve = -1;

        if (!e.degenerated) {
            Curve c = sheet.m_curves_3d[e.curve_3d_index];

            if (last)
                c.transform(end);

            curve = b.add_curve_3d(c);
        }

        const int end_vertex = vertex(e.end_vertex, last);
        const int start_vertex = vertex(e.start_vertex, last);
        edges[last][i] = b.add_edge(
            curve,
            start_vertex,
            end_vertex,
            e.tolerance,
            e.range
        );

        return edges[last][i];
    }

    /// Return the edge a vertex draws, -1 where it stays on the axis.
    int rail(int i) {

        if (fixed[i] || rails[i] >= 0)
            return rails[i];

        const Point p = sheet.m_vertices[i].point;
        const Vector q = m.off(p);
        Curve c;

        if (m.turn)
            c = Curve::circle(
                p - q,
                q.normalized(),
                m.axis.cross(q),
                q.magnitude(),
                0.0,
                m.amount
            );
        else
            c = Curve::line(
                p,
                m.axis,
                0.0,
                m.amount
            );

        const int end_vertex = vertex(i, 1);
        const int start_vertex = vertex(i, 0);
        rails[i] = b.add_edge(b.add_curve_3d(c), start_vertex, end_vertex);

        return rails[i];
    }

    /// Copy the pcurves an edge has on a surface to a new edge and surface.
    void copy_pcurves(
        int old_edge,
        int old_surface,
        int new_edge,
        int new_surface
    ) {
        for (const BRepCurveOnSurface& p : sheet.m_edges[old_edge].pcurves) {
            if (p.surface_index != old_surface)
                continue;

            int second = -1;

            if (p.curve_2d_index_2 >= 0)
                second = b.add_curve_2d(sheet.m_curves_2d[p.curve_2d_index_2]);

            const int first = b.add_curve_2d(sheet.m_curves_2d[p.curve_2d_index]);
            b.add_pcurve(
                new_edge,
                new_surface,
                first,
                second,
                p.range,
                p.range_2
            );
        }
    }

    /// Return a new face where a face of the sheet starts or ends.
    int cap(int f, int last) {

        const BRepFace& face = sheet.m_faces[f];
        Surface s = sheet.m_surfaces[face.surface_index];

        if (last)
            s.transform(end);

        const int surface = b.add_surface(s);
        std::vector<BRepRef> wires;

        for (const BRepRef& w : face.wires) {
            std::vector<BRepRef> refs;

            for (const BRepRef& r : sheet.m_wires[w.index].edges) {
                const int made = edge(r.index, last);
                copy_pcurves(
                    r.index,
                    face.surface_index,
                    made,
                    surface
                );
                refs.push_back({made, r.orientation});
            }

            wires.push_back({b.add_wire(refs), w.orientation});
        }

        return b.add_face(surface, wires, face.tolerance);
    }

    /// Add the faces where the sheet starts and ends.
    void add_caps() {
        for (int f = 0; f < sheet.face_count() && !m.whole; ++f) {
            BRepOrientation at_start = turned[f];
            BRepOrientation at_end = brep_reverse(turned[f]);

            if (ahead)
                std::swap(at_start, at_end);

            faces.push_back({cap(f, 0), at_start});
            faces.push_back({cap(f, 1), at_end});
        }
    }

    /// Return the parameters on a swept surface of a curve's end before or after the motion.
    Point side_parameters(
        const Swept& on,
        const Curve& curve,
        double t,
        int vertex_index,
        bool last
    ) const {

        double moved = 0.0;

        if (last)
            moved = m.amount;

        if (on.flat) {
            Point p = sheet.m_vertices[vertex_index].point;

            if (last)
                p = end.transform_point(p);

            const std::pair<double, double> uv = on.surface.closest_parameters(p);

            return Point(uv.first, uv.second, 0.0);
        }

        if (on.spherical) {
            const std::pair<double, double> uv = on.surface.closest_parameters(curve.point_at(t));

            return Point(uv.first + moved, uv.second, 0.0);
        }

        const double p = on.p0 + on.k * (t - on.t0);

        if (m.turn)
            return Point(moved, p, 0.0);

        return Point(p, moved, 0.0);
    }

    /// Return the edge a vertex draws, or an edge without a curve where it is a pole.
    int rail_or_pole(int rail_edge, int i) {

        if (rail_edge >= 0)
            return rail_edge;

        const int pole = vertex(i, 0);

        return b.add_edge(-1, pole, pole);
    }

    /// Return an end of a curve with its parameters on the swept surface.
    SideEnd side_end(
        const Swept& on,
        const Curve& curve,
        double t,
        int vertex_index
    ) const {

        SideEnd side;
        side.vertex = vertex_index;
        side.before = side_parameters(
            on,
            curve,
            t,
            vertex_index,
            false
        );
        side.after = side_parameters(
            on,
            curve,
            t,
            vertex_index,
            true
        );

        return side;
    }

    /// Return the loops of the face an edge sweeps, run from its end a to its end c.
    std::vector<std::vector<brep_make::Use>> side_loops(
        const Swept& on,
        const BRepRef& use,
        const SideEnd& a,
        const SideEnd& c
    ) {

        const int ra = rail(a.vertex);
        const int rc = rail(c.vertex);
        std::vector<std::vector<brep_make::Use>> loops;

        if (m.whole && on.flat) {
            if (rc >= 0)
                loops.push_back({{rc, F, c.before, c.after, true}});

            if (ra >= 0)
                loops.push_back({{ra, R, a.after, a.before, true}});

            return loops;
        }

        const bool straight = !on.spherical;
        std::vector<brep_make::Use> loop{
            {edge(use.index, 0), use.orientation, a.before, c.before, straight}
        };

        if (rc >= 0 || !on.flat)
            loop.push_back({rail_or_pole(rc, c.vertex), F, c.before, c.after, true});

        const BRepOrientation back = brep_reverse(use.orientation);
        loop.push_back({edge(use.index, 1), back, c.after, a.after, straight});

        if (ra >= 0 || !on.flat)
            loop.push_back({rail_or_pole(ra, a.vertex), R, a.after, a.before, true});

        loops.push_back(loop);

        return loops;
    }

    /// Add the face an edge at the rim of a face of the sheet sweeps.
    void add_side(int f, const BRepRef& r) {

        const BRepEdge& e = sheet.m_edges[r.index];
        const Curve curve = sheet.edge_curve(r.index);
        const Swept on = swept(curve, m, tolerance);
        const int surface = b.add_surface(on.surface);
        BRepRef use{r.index, F};
        SideEnd a = side_end(
            on,
            curve,
            curve.domain().first,
            e.start_vertex
        );
        SideEnd c = side_end(
            on,
            curve,
            curve.domain().second,
            e.end_vertex
        );

        if ((brep_compose(turned[f], r.orientation) == F) != ahead) {
            use.orientation = R;
            std::swap(a, c);
        }

        faces.push_back(
            brep_make::face(
                b,
                surface,
                side_loops(
                    on,
                    use,
                    a,
                    c
                ),
                tolerance
            )
        );
    }

    /// Add the faces the rim of the sheet sweeps.
    void add_sides() {
        for (int f = 0; f < sheet.face_count(); ++f)
            for (const BRepRef& w : sheet.m_faces[f].wires)
                for (const BRepRef& r : sheet.wire_edges(w))
                    if (!sheet.m_edges[r.index].degenerated && uses[r.index] == 1 &&
                        !still(r.index))
                        add_side(f, r);
    }
};

/// Return the solid a sheet sweeps in a motion.
BRep sweep(const BRep& sheet, const Motion& m, double tolerance) {

    require(sheet.face_count() > 0 && sheet.solid_count() == 0, "The profile is no sheet");
    Sweeper sweeper{sheet, m, tolerance};
    sweeper.prepare();
    sweeper.set_direction();
    sweeper.add_caps();
    sweeper.add_sides();

    if (m.turn)
        brep_make::solid(sweeper.b, sweeper.faces, "The revolved profile");
    else
        brep_make::solid(sweeper.b, sweeper.faces, "The extruded profile");

    return sweeper.b;
}

// ═══════════════════════════════════════════════════════════════════════════
// Planar faces from curves
// ═══════════════════════════════════════════════════════════════════════════

/// Return 16 points of every curve; throws where one is not valid.
std::vector<Point> outline_points(const std::vector<Curve>& curves) {

    std::vector<Point> points;

    for (const Curve& c : curves) {
        require(c.is_valid(), "A curve of the outline is not valid");
        const std::pair<double, double> domain = c.domain();

        for (int k = 0; k < 16; ++k)
            points.push_back(c.point_at(domain.first + (domain.second - domain.first) * k / 16));
    }

    return points;
}

/// Add the area between the origin and 16 chords of a plane curve.
template <typename PlaneCurve>
void add_area(const PlaneCurve& c, double& area) {

    const std::pair<double, double> domain = c.domain();
    const double span = domain.second - domain.first;

    for (int k = 0; k < 16; ++k) {
        const Point p = c.point_at(domain.first + span * k / 16);
        const Point q = c.point_at(domain.first + span * (k + 1) / 16);
        area += 0.5 * (p[0] * q[1] - q[0] * p[1]);
    }
}

/// Return the coordinate axis farthest from a direction.
Vector axis_across(const Vector& n) {

    if (std::abs(n[0]) <= std::abs(n[1]) && std::abs(n[0]) <= std::abs(n[2]))
        return Vector(1, 0, 0);

    if (std::abs(n[1]) <= std::abs(n[2]))
        return Vector(0, 1, 0);

    return Vector(0, 0, 1);
}

/// Plane of an outline.
struct OutlinePlane {
    Point centre; // Mean of the outline's points.
    Vector normal; // Unit normal the outline runs anticlockwise about.
    Surface surface; // Plane.
};

/// Return the plane of an outline; throws where it encloses no area.
OutlinePlane plane_of(const std::vector<Curve>& outline, double tolerance) {

    const std::vector<Point> rim = outline_points(outline);
    Vector mean(0, 0, 0);
    Vector n(0, 0, 0);

    for (const Point& p : rim)
        mean += Vector(p[0], p[1], p[2]) * (1.0 / rim.size());

    const Point centre(mean[0], mean[1], mean[2]);

    for (size_t i = 0; i < rim.size(); ++i)
        n += (rim[i] - centre).cross(rim[(i + 1) % rim.size()] - centre);

    require(n.magnitude() > tolerance * tolerance, "The outline encloses no area");
    const Vector unit = n.normalized();
    const Vector normal(unit[0], unit[1], unit[2]);
    const Vector w = axis_across(normal);
    const Vector x = (w - normal * w.dot(normal)).normalized();

    return {centre, normal, Surface::plane(centre, normal, x)};
}

/// Return a curve whose NURBS runs at its own parameter from end to end.
Curve end_to_end(const Curve& c) {

    const bool open_knots = c.kind() == Curve::Kind::Nurbs && !c.nurbs().is_clamped();

    if (c.kind() != Curve::Kind::Hyperbola && !open_knots)
        return c;

    NurbsCurve clamped = c.nurbs();
    clamped.clamp_end(2);

    return Curve(clamped);
}

/// Builds a planar face from loops of curves.
struct FaceBuilder {
    const OutlinePlane& plane; // Plane of the face.
    double tolerance; // Tolerance of the face.
    BRep b = BRep(); // Face so far.
    int surface = -1; // Index of the plane.
    std::array<double, 4> box = {1e300, -1e300, 1e300, -1e300}; // Parameter box of the loops.

    /// Return the vertex at a point, a new one where there is none.
    int vertex_at(const Point& p) {

        for (int v = 0; v < b.vertex_count(); ++v)
            if (b.m_vertices[v].point.distance(p) <= tolerance)
                return v;

        return b.add_vertex(p);
    }

    /// Extend the parameter box by a pcurve.
    void extend_box(const Curve2d& pcurve) {

        const AABB extent = pcurve.aabb();
        box[0] = std::min(box[0], extent.cx - extent.hx);
        box[1] = std::max(box[1], extent.cx + extent.hx);
        box[2] = std::min(box[2], extent.cy - extent.hy);
        box[3] = std::max(box[3], extent.cy + extent.hy);
    }

    /// Return the wire of a loop, run anticlockwise unless it is a hole.
    BRepRef loop(const std::vector<Curve>& curves, bool hole) {

        for (const Point& p : outline_points(curves))
            require(
                std::abs((p - plane.centre).dot(plane.normal)) <= tolerance,
                "The curves of a face do not lie in one plane"
            );

        std::vector<BRepRef> refs;
        double area = 0.0;

        for (size_t i = 0; i < curves.size(); ++i) {
            const Curve c = end_to_end(curves[i]);
            const Curve& next = curves[(i + 1) % curves.size()];
            const Point from = c.point_at(c.domain().first);
            const Point to = c.point_at(c.domain().second);
            const double gap = to.distance(next.point_at(next.domain().first));
            require(gap <= tolerance, "The curves of a loop do not join end to start");
            const int start = vertex_at(from);
            const int end = vertex_at(to);
            const int e = b.add_edge(b.add_curve_3d(c), start, end);
            const Curve2d pcurve = plane_pcurve(plane.surface, c);
            b.add_pcurve(e, surface, b.add_curve_2d(pcurve));
            refs.push_back({e, F});
            add_area(pcurve, area);
            extend_box(pcurve);
        }

        if ((area < 0.0) != hole) {
            std::reverse(refs.begin(), refs.end());

            for (BRepRef& r : refs)
                r.orientation = R;
        }

        return {b.add_wire(refs), F};
    }
};

}

Curve arc(const Point& start, const Point& through, const Point& end) {

    const Vector a = through - start;
    const Vector c = end - start;
    const Vector n = a.cross(c);
    const bool bent = n.magnitude() > 1e-14 * a.magnitude() * c.magnitude();
    require(bent, "The three points of an arc lie on a line");
    const Vector to_centre = (n.cross(a) * c.dot(c) + c.cross(n) * a.dot(a)) * (0.5 / n.dot(n));
    const Point centre = start + to_centre;
    const Vector x = (start - centre).normalized();
    const Vector y = n.normalized().cross(x);
    const Vector d = end - centre;
    double angle = std::atan2(d.dot(y), d.dot(x));

    if (angle <= 0.0)
        angle += 2.0 * PI;

    return Curve::circle(
        centre,
        x,
        y,
        to_centre.magnitude(),
        0.0,
        angle
    );
}

std::vector<Curve> polygon(const std::vector<Point>& points) {

    std::vector<Curve> sides;

    for (size_t i = 0; i < points.size(); ++i)
        sides.push_back(Curve::line(points[i], points[(i + 1) % points.size()]));

    return sides;
}

BRep face(
    const std::vector<Curve>& outline,
    const std::vector<std::vector<Curve>>& holes,
    double tolerance
) {

    require(!outline.empty(), "A face needs an outline");
    const OutlinePlane plane = plane_of(outline, tolerance);
    FaceBuilder builder{plane, tolerance};
    BRep& b = builder.b;
    b.name = "face";
    builder.surface = b.add_surface(plane.surface);
    std::vector<BRepRef> wires{builder.loop(outline, false)};

    for (const std::vector<Curve>& hole : holes)
        wires.push_back(builder.loop(hole, true));

    for (int d = 0; d < 2; ++d)
        b.m_surfaces[builder.surface].set_domain(d, builder.box[2 * d], builder.box[2 * d + 1]);

    b.add_shell({{b.add_face(builder.surface, wires), F}});
    brep_make::checked(b, "The face");

    return b;
}

namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Ruled faces and profiles
// ═══════════════════════════════════════════════════════════════════════════

/// Return whether the ends and the middle of a curve are one point.
bool is_point(const Curve& c, double tolerance) {

    const std::pair<double, double> domain = c.domain();
    const Point start = c.point_at(domain.first);
    const Point middle = c.point_at(0.5 * (domain.first + domain.second));

    return start.distance(c.point_at(domain.second)) <= tolerance &&
        start.distance(middle) <= tolerance;
}

/// Return the longest cross product of vectors from the first point to two others.
Vector widest_normal(const std::vector<Point>& net) {

    Vector n(0, 0, 0);

    if (net.size() < 3)
        return n;

    double best = 0.0;

    if (net.size() <= 64) {
        for (const Point& p : net)
            for (const Point& q : net) {
                const Vector candidate = (p - net[0]).cross(q - net[0]);
                const double sq = candidate.dot(candidate);

                if (sq > best) {
                    best = sq;
                    n = candidate;
                }
            }

        return n;
    }

    Vector far_vec(0, 0, 0);
    double far_sq = 0.0;

    for (const Point& p : net) {
        const Vector d = p - net[0];
        const double sq = d.dot(d);

        if (sq > far_sq) {
            far_sq = sq;
            far_vec = d;
        }
    }

    for (size_t i = 0; i < net.size(); ++i) {
        const Vector c0 = far_vec.cross(net[i] - net[0]);
        const double sq0 = c0.dot(c0);

        if (sq0 > best) {
            best = sq0;
            n = c0;
        }

        if (i + 1 < net.size()) {
            const Vector c1 = (net[i] - net[0]).cross(net[i + 1] - net[0]);
            const double sq1 = c1.dot(c1);

            if (sq1 > best) {
                best = sq1;
                n = c1;
            }
        }
    }

    return n;
}

/// Return whether points lie in the plane through the first with a normal.
bool in_plane(const std::vector<Point>& net, const Vector& normal, double within) {

    for (const Point& p : net)
        if (!(std::abs((p - net[0]).dot(normal)) < within))
            return false;

    return true;
}

/// Return the planar face bounded by the four sides of a flat surface.
BRep flat_patch(const NurbsSurface& s, double tolerance) {

    std::array<NurbsCurve, 4> sides{
        s.iso_curve(0, s.domain(1).first),
        s.iso_curve(1, s.domain(0).second),
        s.iso_curve(0, s.domain(1).second),
        s.iso_curve(1, s.domain(0).first),
    };
    sides[2].reverse();
    sides[3].reverse();
    std::vector<Curve> outline;

    for (const NurbsCurve& side : sides)
        if (!is_point(Curve(side), tolerance))
            outline.push_back(Curve::recognized(side));

    return face(outline, {}, tolerance);
}

/// Return whether a curve is open and no point.
bool has_two_ends(const Curve& c, double tolerance) {
    return !is_point(c, tolerance) && !c.is_closed();
}

/// Return the face ruled between two curves that run the same way, planar where it is flat.
BRep ruled(const Curve& a, const Curve& b, double tolerance) {

    const NurbsSurface s = Primitives::create_ruled(a.nurbs(), b.nurbs());
    require(s.is_valid(), "Two curves of a loft take no ruled surface between them");
    std::vector<Point> net;

    for (int i = 0; i < s.cv_count(0); ++i)
        for (int j = 0; j < s.cv_count(1); ++j)
            net.push_back(s.get_cv(i, j));

    const Vector n = widest_normal(net);
    require(n.magnitude() > tolerance * tolerance, "Two curves of a loft lie on one line");
    const bool open = has_two_ends(a, tolerance) || has_two_ends(b, tolerance);

    if (open && in_plane(net, n.normalized(), 1e-10))
        return flat_patch(s, tolerance);

    return brep_sew::face(s, tolerance);
}

/// Return the loops of a planar one-face sheet as curves run the way the loops do, the outer first.
std::vector<std::vector<Curve>> rim(const BRep& sheet) {

    const bool planar = sheet.face_count() == 1 &&
        sheet.m_surfaces[sheet.m_faces[0].surface_index].kind() == Surface::Kind::Plane;
    require(planar, "A mitered sweep takes a profile of one planar face");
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

/// Return the projection along d onto the plane through p square to n.
Xform onto(const Point& p, const Vector& n, const Vector& d) {

    const double s = 1.0 / n.dot(d);
    const double k = (p - Point(0, 0, 0)).dot(n) * s;

    return Xform::from_matrix({
        1 - d[0] * n[0] * s,
        -d[1] * n[0] * s,
        -d[2] * n[0] * s,
        0,
        -d[0] * n[1] * s,
        1 - d[1] * n[1] * s,
        -d[2] * n[1] * s,
        0,
        -d[0] * n[2] * s,
        -d[1] * n[2] * s,
        1 - d[2] * n[2] * s,
        0,
        d[0] * k,
        d[1] * k,
        d[2] * k,
        1,
    });
}

/// Return whether some point lies farther than a tolerance from the first.
bool spread(const std::vector<Point>& points, double tolerance) {

    for (const Point& p : points)
        if (p.distance(points[0]) > tolerance)
            return true;

    return false;
}

/// Add the ruled faces between neighbors of a ring of rails and note the rails' ends.
void add_ring(
    const std::vector<Curve>& rails,
    double tolerance,
    std::vector<BRep>& sheets,
    std::array<std::vector<Point>, 2>& ends
) {
    for (size_t i = 0; i < rails.size(); ++i) {
        sheets.push_back(ruled(rails[i], rails[(i + 1) % rails.size()], tolerance));
        ends[0].push_back(rails[i].point_at(rails[i].domain().first));
        ends[1].push_back(rails[i].point_at(rails[i].domain().second));
    }
}

}

Curve point(const Point& p) {
    return Curve(NurbsCurve::create(false, 1, {p, p}));
}

BRep loft(const std::vector<Curve>& lower, const std::vector<Curve>& upper, double tolerance) {

    const bool paired = lower.size() == upper.size() && lower.size() >= 2;
    require(paired, "A loft joins two sections of as many curves each");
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
    const NurbsSurface s = Primitives::create_edge(
        sides[0].nurbs(),
        sides[1].nurbs(),
        sides[2].nurbs(),
        sides[3].nurbs()
    );
    require(s.is_valid(), "The four curves do not close a Coons patch");

    return brep_sew::face(s, tolerance);
}

BRep skin(
    const std::vector<Curve>& rails,
    const std::vector<std::vector<Curve>>& holes,
    double tolerance
) {

    require(rails.size() >= 3, "A skin needs three rails or more");
    std::vector<BRep> sheets;
    std::array<std::vector<Point>, 2> ends;
    add_ring(
        rails,
        tolerance,
        sheets,
        ends
    );
    std::array<std::vector<std::vector<Curve>>, 2> hole_ends;

    for (const std::vector<Curve>& hole : holes) {
        require(hole.size() >= 3, "A skin's hole needs three rails or more");
        std::array<std::vector<Point>, 2> points;
        add_ring(
            hole,
            tolerance,
            sheets,
            points
        );

        for (int e = 0; e < 2; ++e)
            if (spread(points[e], tolerance))
                hole_ends[e].push_back(polygon(points[e]));
    }

    for (int e = 0; e < 2; ++e)
        if (spread(ends[e], tolerance))
            sheets.push_back(face(polygon(ends[e]), hole_ends[e], tolerance));

    return brep_sew::solid(sheets, tolerance);
}

BRep skin(const std::vector<Curve>& rails, double tolerance) {
    return skin(rails, {}, tolerance);
}

namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Spirals
// ═══════════════════════════════════════════════════════════════════════════

/// Point of a curve with its first two derivatives.
struct Jet {
    Point p; // Point.
    Vector d; // First derivative.
    Vector dd; // Second derivative.
};

/// Quintic spans between points of a curve given one after another.
struct JetChain {
    std::vector<nurbs_hermite::QuinticSpan> spans = {}; // Spans so far.
    Jet last = {}; // Last point.
    double at = 0.0; // Its parameter.
    bool started = false; // Whether there is a last point.

    /// Add a point at a parameter.
    void add(double t, const Jet& next) {

        if (started)
            spans.push_back({at, t, last.p, next.p, last.d, next.d, last.dd, next.dd});

        at = t;
        last = next;
        started = true;
    }
};

/// A helix or conical spiral by its angle.
struct Spiral {
    Point start; // Point at angle 0.
    Point base; // Point of the axis level with the start.
    Vector w; // Unit axis, the turn right-handed about it.
    double lead; // Advance along the axis per radian.
    double grow; // Advance away from the axis per radian.

    /// Return the spiral of constant radius at an angle.
    Jet helix_at(double angle) const {

        const Vector rx = start - base;
        const Vector ry = w.cross(rx);
        const double c = std::cos(angle);
        const double s = std::sin(angle);
        Jet jet;
        jet.p = base + rx * c + ry * s + w * (lead * angle);
        jet.d = rx * (-s) + ry * c + w * lead;
        jet.dd = rx * (-c) + ry * (-s);

        return jet;
    }

    /// Return the spiral of growing radius at an angle; throws where it crosses the axis.
    Jet cone_at(double angle) const {

        const Vector rx = start - base;
        const double r0 = rx.magnitude();
        const Vector ux = rx * (1.0 / r0);
        const Vector uy = w.cross(ux);
        const double c = std::cos(angle);
        const double s = std::sin(angle);
        const double r = r0 + grow * angle;
        require(r >= -1e-12, "A spiral crosses its own axis");
        const Vector er = ux * c + uy * s;
        const Vector et = ux * (-s) + uy * c;
        Jet jet;
        jet.p = base + er * r + w * (lead * angle);
        jet.d = er * grow + et * r + w * lead;
        jet.dd = et * (2.0 * grow) - er * r;

        return jet;
    }
};

}

Curve spiral(
    const Point& origin,
    const Vector& axis,
    double pitch,
    double angle,
    const Point& start,
    double radial
) {

    const bool usable = axis.magnitude() > 0.0 && std::abs(angle) > 1e-12;
    require(usable, "A spiral needs an axis and an angle");
    const double total = std::abs(angle);
    double side = 1.0;

    if (angle < 0.0)
        side = -1.0;

    const Vector w = axis.normalized() * side;
    const Point base = origin + w * (start - origin).dot(w);
    const Spiral spiral{start, base, w, pitch / (2.0 * PI), radial / (2.0 * PI)};
    const bool tapered = std::abs(spiral.grow) > 1e-15 && (start - base).magnitude() > 1e-12;
    const int m = std::max(4, int(std::ceil(total / (PI / 16.0) - 1e-9)));
    const double h = total / m;
    JetChain chain;

    for (int k = 0; k <= m; ++k) {
        Jet jet;

        if (tapered)
            jet = spiral.cone_at(k * h);
        else
            jet = spiral.helix_at(k * h);

        if (k == 0)
            jet.p = start;

        chain.add(k * h, jet);
    }

    return Curve(nurbs_hermite::quintic(chain.spans));
}

namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Path of a freeform sweep
// ═══════════════════════════════════════════════════════════════════════════

/// Return whether a span vector entry is a knot where a curve loses its second derivative.
bool breaks_at(const NurbsCurve& c, double t, double span) {

    int count = 0;

    for (int k = 0; k < c.nurbsknot_count(); ++k)
        if (std::abs(c.nurbsknot(k) - t) <= 1e-12 * span)
            ++count;

    return count > std::max(0, c.degree() - 2);
}

/// Append a path curve in pieces smooth to the second derivative, of 32 spans at most.
void append_segments(const Curve& c, std::vector<Curve>& segments) {

    require(c.is_valid(), "A curve of the sweep's path is not valid");

    if (c.kind() != Curve::Kind::Nurbs) {
        segments.push_back(c);

        return;
    }

    NurbsCurve whole = c.nurbs();

    if (!whole.is_clamped())
        whole.clamp_end(2);

    const std::vector<double> knots = whole.get_span_vector();
    std::vector<double> cuts{knots.front()};

    for (size_t i = 1; i + 1 < knots.size(); ++i)
        if (breaks_at(whole, knots[i], knots.back() - knots.front()) || int(i) % 32 == 0)
            cuts.push_back(knots[i]);

    cuts.push_back(knots.back());

    for (size_t i = 0; i + 1 < cuts.size(); ++i) {
        NurbsCurve piece = whole;
        require(
            piece.trim(cuts[i], cuts[i + 1]),
            "A span of the sweep's path could not be trimmed"
        );
        segments.push_back(Curve(piece));
    }
}

/// Return the parameter where a curve starts or ends.
double end_parameter(const Curve& c, bool last) {

    if (last)
        return c.domain().second;

    return c.domain().first;
}

/// Return the point where a curve starts or ends.
Point end_point(const Curve& c, bool last) {
    return c.point_at(end_parameter(c, last));
}

/// Return the unit tangent where a curve starts or ends; throws where it has none.
Vector end_tangent(const Curve& c, bool last) {

    const Vector v = c.tangent_at(end_parameter(c, last));
    require(v.magnitude() > 1e-12, "The sweep's path has a stationary point");

    return v.normalized();
}

/// Return whether two unit tangents run the same way.
bool same_way(const Vector& a, const Vector& b) {
    return a.cross(b).magnitude() <= 1e-5 && a.dot(b) > 0.0;
}

/// Return the pieces of a path; throws where it has a gap or a corner.
std::vector<Curve> smooth_segments(const std::vector<Curve>& path, double tolerance) {

    std::vector<Curve> segments;

    for (const Curve& c : path)
        append_segments(c, segments);

    for (size_t k = 0; k + 1 < segments.size(); ++k) {
        const double gap = end_point(segments[k], true).distance(end_point(segments[k + 1], false));
        require(gap <= tolerance, "The curves of a sweep's path join end to start");
        const bool smooth = same_way(
            end_tangent(segments[k], true),
            end_tangent(segments[k + 1], false)
        );
        require(smooth, "A freeform sweep's path has a corner");
    }

    return segments;
}

/// Frame that rides a path without turning about it.
struct Frame {
    Point p; // Point of the path.
    Vector t; // Unit tangent.
    Vector r1; // First axis square to it.
    Vector r2; // Second axis square to it.
    double arc = 0.0; // Length of the path so far.

    /// Move the frame to the next point by two reflections.
    void advance(const Point& next, const Vector& tangent) {

        const Vector v1 = next - p;
        const double c1 = v1.dot(v1);

        if (c1 > 1e-24) {
            const Vector r1_reflected = r1 - v1 * (2.0 * v1.dot(r1) / c1);
            const Vector t_reflected = t - v1 * (2.0 * v1.dot(t) / c1);
            const Vector v2 = tangent - t_reflected;
            const double c2 = v2.dot(v2);
            r1 = r1_reflected;

            if (c2 > 1e-24)
                r1 = r1_reflected - v2 * (2.0 * v2.dot(r1_reflected) / c2);
        }

        r1 = (r1 - tangent * r1.dot(tangent)).normalized();
        r2 = tangent.cross(r1).normalized();
        arc += next.distance(p);
        p = next;
        t = tangent;
    }

    /// Return the point at coordinates in the plane square to the path.
    Point at(double x, double y) const {
        return p + r1 * x + r2 * y;
    }
};

/// Return the frame where a path starts, its axes those of the profile's plane.
Frame start_frame(const Curve& first, const Surface& plane, double tolerance) {

    Frame frame;
    frame.p = end_point(first, false);
    frame.t = end_tangent(first, false);
    const bool square = plane.z().cross(frame.t).magnitude() <= 1e-5 &&
        std::abs((frame.p - plane.origin()).dot(plane.z())) <= tolerance;
    require(square, "The profile is not square to the start of the path");
    frame.r1 = (plane.x() - frame.t * plane.x().dot(frame.t)).normalized();
    frame.r2 = frame.t.cross(frame.r1).normalized();

    return frame;
}

// ═══════════════════════════════════════════════════════════════════════════
// Section of a freeform sweep
// ═══════════════════════════════════════════════════════════════════════════

/// A profile in the coordinates of the frame that carries it.
struct Section {
    std::vector<std::vector<NurbsCurve>> loops = {}; // Loops, the outer anticlockwise.
    std::vector<std::array<double, 2>> rim = {}; // Points of all loops.
    double reach = 0.0; // Farthest of them from the path.
};

/// Return a curve in the coordinates of a frame.
NurbsCurve in_frame(const Curve& c, const Frame& frame) {

    NurbsCurve flat = c.nurbs();

    if (!flat.is_clamped())
        flat.clamp_end(2);

    for (int i = 0; i < flat.cv_count(); ++i) {
        const Vector d = flat.get_cv(i) - frame.p;
        const double x = d.dot(frame.r1);
        const double y = d.dot(frame.r2);
        const double w = flat.weight(i);

        if (flat.is_rational())
            flat.set_cv_4d(
                i,
                x * w,
                y * w,
                0.0,
                w
            );
        else
            flat.set_cv(i, Point(x, y, 0.0));
    }

    return flat;
}

/// Turn all loops round where the outer one runs clockwise.
void orient_loops(std::vector<std::vector<NurbsCurve>>& loops) {

    double area = 0.0;

    for (const NurbsCurve& c : loops[0])
        add_area(c, area);

    if (!(area < 0.0))
        return;

    for (std::vector<NurbsCurve>& loop : loops) {
        std::reverse(loop.begin(), loop.end());

        for (NurbsCurve& c : loop)
            c.reverse();
    }
}

/// Return the section of a profile in the frame where its path starts.
Section section_of(const BRep& profile, const Frame& frame) {

    Section section;

    for (const std::vector<Curve>& loop : rim(profile)) {
        section.loops.emplace_back();

        for (const Curve& c : loop) {
            const NurbsCurve flat = in_frame(c, frame);
            const std::pair<double, double> domain = flat.domain();

            for (int k = 0; k < 16; ++k) {
                const Point q = flat.point_at(
                    domain.first + (domain.second - domain.first) * k / 16
                );
                section.rim.push_back({q[0], q[1]});
                section.reach = std::max(section.reach, std::hypot(q[0], q[1]));
            }

            section.loops.back().push_back(flat);
        }
    }

    orient_loops(section.loops);

    return section;
}

/// Return the radius of a section that is one disk about the path; throws where it is not.
double disk_radius(const Section& section, double tolerance) {

    const bool single = section.loops.size() == 1 && section.loops[0].size() == 1;
    require(single, "Rounded ends take a single circular disk profile");
    const Curve circle = Curve::recognized(section.loops[0][0]);
    const bool centred = circle.kind() == Curve::Kind::Circle &&
        circle.origin().distance(Point(0, 0, 0)) <= tolerance;
    require(centred, "Rounded ends take a circular disk centered on the path");

    return circle.radius();
}

/// Return the region within the loops of a section.
bop::Region region_of(const Section& section) {

    bop::Region region;

    for (const std::vector<NurbsCurve>& loop : section.loops) {
        std::vector<xyz> points;

        for (const NurbsCurve& c : loop) {
            const std::pair<double, double> domain = c.domain();

            for (int k = 0; k < 16; ++k)
                points.push_back(c.point(domain.first + (domain.second - domain.first) * k / 16));
        }

        points.push_back(points.front());
        region.add_loop(std::move(points));
    }

    return region;
}

// ═══════════════════════════════════════════════════════════════════════════
// Freeform sweep
// ═══════════════════════════════════════════════════════════════════════════

/// Return the number of quintic spans a path piece is followed in.
int steps_of(const Curve& c) {

    if (c.kind() != Curve::Kind::Nurbs)
        return 32;

    if (c.nurbs().degree() >= 5)
        return std::max(8, c.nurbs().span_count());

    return std::clamp(8 * c.nurbs().span_count(), 32, 64);
}

/// Unit tangent of a path with its derivatives.
struct Bend {
    double speed = 0.0; // Length of the path's derivative.
    Vector t; // Unit tangent.
    Vector dt; // First derivative of the tangent.
    Vector ddt; // Second derivative of the tangent.
};

/// Return the bend of a path from its first three derivatives; throws where it stands still.
Bend bend_of(const std::vector<Vector>& d) {

    Bend bend;
    bend.speed = d[1].magnitude();
    require(bend.speed > 1e-12, "The sweep's path has a stationary point");
    const double scale = 1.0 / bend.speed;
    bend.t = d[1] * scale;
    const double gain = bend.t.dot(d[2]);
    bend.dt = (d[2] - bend.t * gain) * scale;
    const Vector across = d[3] - bend.t * bend.t.dot(d[3]) - bend.dt * (2.0 * gain);
    bend.ddt = across * scale - bend.t * bend.dt.dot(bend.dt);

    return bend;
}

/// Return an axis of the frame as a jet along a path.
Jet axis_jet(const Vector& r, const Bend& bend) {

    Jet jet;
    jet.p = Point(r[0], r[1], r[2]);
    jet.d = bend.t * (-r.dot(bend.dt));
    jet.dd = bend.t * (-r.dot(bend.ddt)) - bend.dt * r.dot(bend.dt);

    return jet;
}

/// Path and frame axes along one piece as quintic curves.
struct Spine {
    NurbsCurve centre; // Path.
    NurbsCurve r1; // First axis.
    NurbsCurve r2; // Second axis.
};

/// Return the surface a section curve sweeps along a spine and its control points.
NurbsSurface swept_surface(const NurbsCurve& c, const Spine& spine, std::vector<Point>& net) {

    const NurbsCurve& path = spine.centre;
    NurbsSurface s;
    s.create_raw(
        3,
        c.is_rational(),
        c.order(),
        path.order(),
        c.cv_count(),
        path.cv_count()
    );

    for (int k = 0; k < c.nurbsknot_count(); ++k)
        s.set_nurbsknot(0, k, c.nurbsknot(k));

    for (int k = 0; k < path.nurbsknot_count(); ++k)
        s.set_nurbsknot(1, k, path.nurbsknot(k));

    for (int i = 0; i < c.cv_count(); ++i) {
        const Point q = c.get_cv(i);
        const double w = c.weight(i);

        for (int j = 0; j < path.cv_count(); ++j) {
            const Point a1 = spine.r1.get_cv(j);
            const Point a2 = spine.r2.get_cv(j);
            const Vector x = Vector(a1[0], a1[1], a1[2]) * q[0];
            const Vector y = Vector(a2[0], a2[1], a2[2]) * q[1];
            const Point p = path.get_cv(j) + x + y;
            s.set_cv_4d(
                i,
                j,
                p[0] * w,
                p[1] * w,
                p[2] * w,
                w
            );
            net.push_back(p);
        }
    }

    return s;
}

/// Carries a section along a smooth path square to it.
struct FreeformSweep {
    const std::vector<Curve>& segments; // Smooth pieces of the path.
    const Section& section; // Section to carry.
    double tolerance; // Tolerance of the result.
    Frame frame; // Frame at the point reached.
    std::vector<Frame> stations = {}; // Frames along the path.
    std::vector<BRep> sheets = {}; // Faces of the result.

    /// Advance the frame over three points between two stations.
    void advance_between(
        const Curve& c,
        double start,
        int k,
        double h
    ) {
        for (int s = 1; s < 4; ++s) {
            const double t = start + (k - 1 + 0.25 * s) * h;
            const Vector tangent = c.tangent_at(t);

            if (tangent.magnitude() > 1e-12)
                frame.advance(c.point_at(t), tangent.normalized());
        }
    }

    /// Require that the section does not reach past the centre of a bend.
    void check_bend(const Bend& bend) const {
        for (const std::array<double, 2>& q : section.rim) {
            const double left = 1.0 - (frame.r1 * q[0] + frame.r2 * q[1]).dot(bend.dt) / bend.speed;
            require(left > 1e-4, "A sweep folds over itself at a tight bend");
        }
    }

    /// Advance the frame to a station, unless it is where the path starts.
    void advance_to(
        const Point& p,
        const Vector& tangent,
        bool start_of_piece,
        bool start_of_path
    ) {

        if (!start_of_path)
            frame.advance(p, tangent);

        if (start_of_piece && !start_of_path)
            return;

        stations.push_back(frame);
        stations.back().p = p;
        stations.back().t = tangent;
    }

    /// Follow a piece of the path; return it with the frame's axes as quintic curves.
    Spine follow(const Curve& c, bool first) {

        const double start = c.domain().first;
        const double end = c.domain().second;
        const int m = steps_of(c);
        const double h = (end - start) / m;
        std::array<JetChain, 3> chains;

        for (int k = 0; k <= m; ++k) {
            if (k > 0)
                advance_between(
                    c,
                    start,
                    k,
                    h
                );

            double t = start + k * h;

            if (k == m)
                t = end;

            const std::vector<Vector> d = c.evaluate(t, 3);
            const Point p(d[0][0], d[0][1], d[0][2]);
            const Bend bend = bend_of(d);
            advance_to(
                p,
                bend.t,
                k == 0,
                first && k == 0
            );
            check_bend(bend);
            const double at = start + k * h;
            chains[0].add(at, {p, d[1], d[2]});
            chains[1].add(at, axis_jet(frame.r1, bend));
            chains[2].add(at, axis_jet(frame.r2, bend));
        }

        return {
            nurbs_hermite::quintic(chains[0].spans),
            nurbs_hermite::quintic(chains[1].spans),
            nurbs_hermite::quintic(chains[2].spans),
        };
    }

    /// Add the faces the section sweeps along a spine.
    void add_sides(const Spine& spine) {
        for (const std::vector<NurbsCurve>& loop : section.loops)
            for (const NurbsCurve& c : loop) {
                std::vector<Point> net;
                const NurbsSurface s = swept_surface(c, spine, net);
                bool flat = false;

                if (!c.is_closed()) {
                    const Vector n = widest_normal(net);
                    flat = n.magnitude() > tolerance * tolerance &&
                        in_plane(net, n.normalized(), 1e-9);
                }

                if (flat)
                    sheets.push_back(flat_patch(s, tolerance));
                else
                    sheets.push_back(brep_sew::face(s, tolerance));
            }
    }

    /// Require that the section at one station keeps out of that at another.
    void check_apart(
        const Frame& one,
        const Frame& other,
        double slab,
        const bop::Region& region
    ) const {
        for (const std::array<double, 2>& q : section.rim) {
            const Vector d = one.at(q[0], q[1]) - other.p;

            if (std::abs(d.dot(other.t)) > slab)
                continue;

            const Point at(d.dot(other.r1), d.dot(other.r2), 0.0);
            require(region.state(at) < 0, "The swept profile crosses another part of its path");
        }
    }

    /// Require that no two parts of the path away from each other sweep one place.
    void check_crossings(bool closed) const {

        const bop::Region region = region_of(section);
        const double turn = PI * section.reach;

        for (size_t i = 0; i < stations.size(); ++i)
            for (size_t j = i + 2; j < stations.size(); ++j) {
                const double between = stations[j].arc - stations[i].arc;

                if (between <= turn || (closed && frame.arc - between <= turn))
                    continue;

                if (stations[i].p.distance(stations[j].p) >= 2.0 * section.reach)
                    continue;

                const double slab = 0.5 *
                    std::max(stations[j].arc - stations[j - 1].arc, tolerance);
                check_apart(
                    stations[i],
                    stations[j],
                    slab,
                    region
                );
            }
    }

    /// Return the half sphere that closes a circular section at a frame.
    BRep dome(const Frame& at, const Vector& out, double radius) const {

        const NurbsCurve& c = section.loops[0][0];
        const std::array<double, 4> knots = {0.0, 0.0, 1.0, 1.0};
        const std::array<double, 3> weights = {1.0, std::sqrt(0.5), 1.0};
        NurbsSurface s;
        s.create_raw(
            3,
            true,
            c.order(),
            3,
            c.cv_count(),
            3
        );

        for (int k = 0; k < c.nurbsknot_count(); ++k)
            s.set_nurbsknot(0, k, c.nurbsknot(k));

        for (int k = 0; k < 4; ++k)
            s.set_nurbsknot(1, k, knots[k]);

        for (int i = 0; i < c.cv_count(); ++i) {
            const Point q = c.get_cv(i);
            const Point equator = at.at(q[0], q[1]);
            const std::array<Point, 3> points =
                {equator, equator + out * radius, at.p + out * radius};

            for (int j = 0; j < 3; ++j) {
                const double w = c.weight(i) * weights[j];
                s.set_cv_4d(
                    i,
                    j,
                    points[j][0] * w,
                    points[j][1] * w,
                    points[j][2] * w,
                    w
                );
            }
        }

        return brep_sew::face(s, tolerance);
    }

    /// Return the planar face of the section at a frame.
    BRep cap(const Frame& at) const {

        std::vector<std::vector<Curve>> loops;

        for (const std::vector<NurbsCurve>& loop : section.loops) {
            loops.emplace_back();

            for (const NurbsCurve& c : loop) {
                NurbsCurve mapped = c;

                for (int i = 0; i < mapped.cv_count(); ++i) {
                    const Point q = mapped.get_cv(i);
                    const Point p = at.at(q[0], q[1]);
                    const double w = mapped.weight(i);

                    if (mapped.is_rational())
                        mapped.set_cv_4d(
                            i,
                            p[0] * w,
                            p[1] * w,
                            p[2] * w,
                            w
                        );
                    else
                        mapped.set_cv(i, p);
                }

                loops.back().push_back(Curve::recognized(mapped));
            }
        }

        return face(loops[0], {loops.begin() + 1, loops.end()}, tolerance);
    }
};

/// Return whether a path ends where it starts; throws where that is a corner or to be rounded.
bool closes_smoothly(const std::vector<Curve>& segments, double tolerance, bool round) {

    if (!(end_point(segments.back(), true).distance(end_point(segments.front(), false)) <=
        tolerance))
        return false;

    require(!round, "A closed sweep has no ends to round");
    const bool smooth = same_way(
        end_tangent(segments.back(), true),
        end_tangent(segments.front(), false)
    );
    require(smooth, "A closed freeform sweep's path has a corner");

    return true;
}

/// Return the solid a planar profile sweeps square to a smooth path, its ends round where asked.
BRep along_smooth(
    const BRep& profile,
    const std::vector<Curve>& path,
    double tolerance,
    bool round
) {

    const bool single = profile.face_count() == 1 && profile.solid_count() == 0;
    require(single, "A freeform sweep takes a profile of one planar face");
    const Surface& plane = profile.m_surfaces[profile.m_faces[0].surface_index];
    require(plane.kind() == Surface::Kind::Plane, "A freeform sweep takes a planar profile");
    const std::vector<Curve> segments = smooth_segments(path, tolerance);
    const bool closed = closes_smoothly(segments, tolerance, round);
    const Frame start = start_frame(segments.front(), plane, tolerance);
    const Section section = section_of(profile, start);
    double radius = 0.0;

    if (round)
        radius = disk_radius(section, tolerance);

    FreeformSweep sweep{segments, section, tolerance, start};

    for (size_t i = 0; i < segments.size(); ++i)
        sweep.add_sides(sweep.follow(segments[i], i == 0));

    if (closed)
        require(
            (sweep.frame.r1 - start.r1).magnitude() <= 1e-4,
            "A closed space path twists the profile's frame"
        );

    sweep.check_crossings(closed);
    Frame end = sweep.frame;
    end.p = end_point(segments.back(), true);

    if (round) {
        sweep.sheets.push_back(sweep.dome(start, start.t * -1.0, radius));
        sweep.sheets.push_back(sweep.dome(end, end_tangent(segments.back(), true), radius));
    } else if (!closed) {
        sweep.sheets.push_back(sweep.cap(start));
        sweep.sheets.push_back(sweep.cap(end));
    }

    return brep_sew::solid(sweep.sheets, tolerance);
}

// ═══════════════════════════════════════════════════════════════════════════
// Sweep along lines and arcs
// ═══════════════════════════════════════════════════════════════════════════

/// One line or arc of a path.
struct Span {
    Point from; // Point where it starts.
    Point to; // Point where it ends.
    Vector in; // Unit tangent where it starts.
    Vector out; // Unit tangent where it ends.
    Motion motion; // Motion along it.
};

/// Return the unit tangent of a line or circle at a parameter.
Vector tangent_of(const Curve& c, double t) {

    if (c.kind() == Curve::Kind::Line)
        return c.x();

    return c.z().cross(c.point_at(t) - c.origin()).normalized();
}

/// Return a line or arc as a span of a path; throws for any other curve.
Span span_of(const Curve& c) {

    const double t0 = c.domain().first;
    const double t1 = c.domain().second;
    const bool line = c.kind() == Curve::Kind::Line;
    require(
        line || c.kind() == Curve::Kind::Circle,
        "A sweep runs along lines and arcs of circles"
    );
    Span span;
    span.from = c.point_at(t0);
    span.to = c.point_at(t1);
    span.in = tangent_of(c, t0);
    span.out = tangent_of(c, t1);

    if (line)
        span.motion = {false, Point(0, 0, 0), c.x(), span.from.distance(span.to), false};
    else
        span.motion = {true, c.origin(), c.z(), t1 - t0, std::abs(t1 - t0) >= 2.0 * PI - 1e-12};

    return span;
}

/// Return whether two unit tangents meet in a corner.
bool kink(const Vector& a, const Vector& b) {
    return a.cross(b).magnitude() > 1e-9 || a.dot(b) < 0.0;
}

/// Spans of a path in order.
struct Route {
    std::vector<Span> spans; // Spans.
    bool closed = false; // Whether the last ends where the first starts.

    /// Return whether a span is the first of an open path.
    bool first(size_t k) const {
        return !closed && k == 0;
    }

    /// Return whether a span is the last of an open path.
    bool last(size_t k) const {
        return !closed && k + 1 == spans.size();
    }

    /// Return the tangent that arrives at the start of a span, its own where none does.
    Vector before(size_t k) const {

        if (first(k))
            return spans[k].in;

        return spans[(k + spans.size() - 1) % spans.size()].out;
    }

    /// Return the tangent that leaves the end of a span, its own where none does.
    Vector after(size_t k) const {

        if (last(k))
            return spans[k].out;

        return spans[(k + 1) % spans.size()].in;
    }

    /// Return whether some span meets the next in a corner.
    bool has_corner() const {

        for (size_t k = 0; k < spans.size(); ++k)
            if (!last(k) && kink(spans[k].out, after(k)))
                return true;

        return false;
    }
};

/// A corner of a path.
struct Corner {
    Point at; // Point of the corner.
    Vector axis; // Unit axis square to both spans.
    double angle; // Angle between them.
    Vector outward; // Unit vector to the outer side, square to the span that arrives.
};

/// Return the corner between a span and the tangent that follows it.
Corner corner_of(const Span& span, const Vector& after) {

    const Vector turn = span.out.cross(after);
    const Vector axis = turn.normalized();
    const double angle = std::atan2(turn.magnitude(), span.out.dot(after));

    return {span.to, axis, angle, span.out.cross(axis).normalized()};
}

/// Return the corners of a loop of lines, none where a curve is no line.
std::vector<Point> corners_of(const std::vector<Curve>& loop) {

    std::vector<Point> points;

    for (const Curve& c : loop) {
        const Curve line = Curve::recognized(c.nurbs(), 1e-8);

        if (line.kind() != Curve::Kind::Line)
            return {};

        points.push_back(line.point_at(line.domain().first));
    }

    return points;
}

/// Return the part of a polygon on the outer side of a corner's axis.
std::vector<Point> outer_part(
    const std::vector<Point>& points,
    const Corner& corner,
    double tolerance
) {

    std::vector<Point> clipped;

    for (size_t i = 0; i < points.size(); ++i) {
        const Point& a = points[i];
        const Point& b = points[(i + 1) % points.size()];
        const double da = (a - corner.at).dot(corner.outward);
        const double db = (b - corner.at).dot(corner.outward);

        if (da >= 0.0)
            clipped.push_back(a);
        else if (da >= -tolerance)
            clipped.push_back(a - corner.outward * da);

        if ((da > tolerance && db < -tolerance) || (da < -tolerance && db > tolerance))
            clipped.push_back(a + (b - a) * (da / (da - db)));
    }

    std::vector<Point> clean;

    for (const Point& p : clipped)
        if (clean.empty() || clean.back().distance(p) > tolerance)
            clean.push_back(p);

    if (clean.size() >= 3 && clean.front().distance(clean.back()) <= tolerance)
        clean.pop_back();

    return clean;
}

/// Add what the outer half of a disk or polygon sweeps about a corner; false for other profiles.
bool add_joint(
    const BRep& section,
    const Corner& corner,
    double tolerance,
    std::vector<BRep>& joints
) {

    const std::vector<std::vector<Curve>> loops = rim(section);

    if (loops.size() != 1)
        return false;

    if (loops[0].size() == 1) {
        const Curve circle = Curve::recognized(loops[0][0].nurbs(), 1e-8);

        if (circle.kind() == Curve::Kind::Circle &&
            circle.origin().distance(corner.at) <= tolerance) {
            const double r = circle.radius();
            const Point low = corner.at - corner.axis * r;
            const Point high = corner.at + corner.axis * r;
            const Curve half = arc(low, corner.at + corner.outward * r, high);
            const BRep half_disk = face({half, Curve::line(high, low)}, {}, tolerance);
            joints.push_back(revolve(
                half_disk,
                corner.at,
                corner.axis,
                corner.angle,
                tolerance
            ));

            return true;
        }
    }

    const std::vector<Point> points = corners_of(loops[0]);

    if (points.size() < 3)
        return false;

    const std::vector<Point> outer = outer_part(points, corner, tolerance);

    if (outer.size() >= 3) {
        const BRep part = face(polygon(outer), {}, tolerance);
        joints.push_back(revolve(
            part,
            corner.at,
            corner.axis,
            corner.angle,
            tolerance
        ));
    }

    return true;
}

/// Return the union of the runs of a sweep and the joints between them.
BRep united(const std::vector<BRep>& runs, const std::vector<BRep>& joints) {

    std::vector<const BRep*> parts;

    for (size_t i = 1; i < runs.size(); ++i)
        parts.push_back(&runs[i]);

    for (const BRep& joint : joints)
        parts.push_back(&joint);

    BRep out = runs[0];

    for (const BRep* part : parts) {
        bop::Report report;
        out = bop::apply(
            out,
            *part,
            bop::Operation::Union,
            0.0,
            &report
        );
        const std::string why = "A round-cornered sweep union failed: " + report.failure;
        require(report.failure.empty(), why.c_str());
    }

    brep_make::checked(out, "The round-cornered sweep");

    return out;
}

/// Return the solid a profile sweeps along a route, turned about its corners.
BRep along_rounded(const BRep& profile, const Route& route, double tolerance) {

    Xform place = Xform::identity();
    std::vector<BRep> runs;
    std::vector<BRep> joints;

    for (size_t k = 0; k < route.spans.size(); ++k) {
        const Span& span = route.spans[k];
        const Vector after = route.after(k);
        BRep section = profile;
        section.transform(place);
        runs.push_back(sweep(section, span.motion, tolerance));
        place = span.motion.end() * place;

        if (route.last(k) || !kink(span.out, after))
            continue;

        require(span.out.dot(after) > -1.0 + 1e-9, "A sweep's path turns straight back on itself");
        const Corner corner = corner_of(span, after);
        BRep end_section = profile;
        end_section.transform(place);
        const bool joined = add_joint(
            end_section,
            corner,
            tolerance,
            joints
        );
        require(joined, "A round-cornered sweep takes a centered circular or polygonal profile");
        place = about(span.to, corner.axis, corner.angle) * place;
    }

    return united(runs, joints);
}

/// Return the faces a run between smooth joints adds: its sides and the caps at open ends.
BRep smooth_run(
    const BRep& section,
    const Route& route,
    size_t k,
    double tolerance
) {

    const BRep solid = sweep(section, route.spans[k].motion, tolerance);
    std::vector<int> chosen;

    for (int f = 0; f < solid.face_count(); ++f) {
        bool open = route.last(k);

        if (f % 2 == 0)
            open = route.first(k);

        if (f >= 2 * section.face_count() || open)
            chosen.push_back(f);
    }

    return brep_sew::faces(solid, chosen);
}

/// Add the faces of a straight run between the planes that halve its corners.
void add_mitered_run(
    const BRep& section,
    const Route& route,
    size_t k,
    double tolerance,
    std::vector<BRep>& sheets
) {

    const Span& span = route.spans[k];
    const Vector before = route.before(k);
    const Vector after = route.after(k);
    require(!span.motion.turn, "A sweep is mitered between straight runs only");
    const bool forward = before.dot(span.in) > -1.0 + 1e-9 && span.out.dot(after) > -1.0 + 1e-9;
    require(forward, "A sweep's path turns straight back on itself");
    const std::array<Xform, 2> ends{
        onto(span.from, before + span.in, span.in),
        onto(span.to, span.out + after, span.in),
    };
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

    const std::array<bool, 2> open{route.first(k), route.last(k)};

    for (int e = 0; e < 2; ++e)
        if (open[e])
            sheets.push_back(face(rings[e][0], {rings[e].begin() + 1, rings[e].end()}, tolerance));
}

/// Return the solid a profile sweeps along a route, mitered at its corners.
BRep along_mitered(const BRep& profile, const Route& route, double tolerance) {

    Xform place = Xform::identity();
    std::vector<BRep> sheets;

    for (size_t k = 0; k < route.spans.size(); ++k) {
        const Span& span = route.spans[k];
        const Vector after = route.after(k);
        BRep section = profile;
        section.transform(place);

        if (kink(route.before(k), span.in) || kink(span.out, after))
            add_mitered_run(
                section,
                route,
                k,
                tolerance,
                sheets
            );
        else
            sheets.push_back(smooth_run(
                section,
                route,
                k,
                tolerance
            ));

        place = span.motion.end() * place;

        if (kink(span.out, after)) {
            const Corner corner = corner_of(span, after);
            place = about(span.to, corner.axis, corner.angle) * place;
        }
    }

    return brep_sew::solid(sheets, tolerance);
}

/// Return whether every curve is a line or a circle.
bool lines_and_arcs(const std::vector<Curve>& path) {

    for (const Curve& c : path)
        if (c.kind() != Curve::Kind::Line && c.kind() != Curve::Kind::Circle)
            return false;

    return true;
}

/// Return the turn by an angle of either sign, `solid` allowing spheres off the profile's meridian.
Motion turn_by(
    const Point& origin,
    const Vector& axis,
    double angle,
    bool solid
) {

    const bool usable = axis.magnitude() > 0.0 && std::abs(angle) > 1e-12 &&
        std::abs(angle) <= 2.0 * PI + 1e-12;
    require(usable, "A revolution needs an axis and an angle of at most a whole turn");
    Motion motion{
        true,
        origin,
        axis.normalized(),
        std::abs(angle),
        std::abs(angle) >= 2.0 * PI - 1e-12,
        solid
    };

    if (motion.whole)
        motion.amount = 2.0 * PI;

    if (angle < 0.0)
        motion.axis = motion.axis * -1.0;

    return motion;
}

}

BRep along(
    const BRep& profile,
    const std::vector<Curve>& path,
    double tolerance,
    bool round,
    bool round_corners
) {

    require(!path.empty(), "A sweep needs a path");

    if (round || !lines_and_arcs(path))
        return along_smooth(
            profile,
            path,
            tolerance,
            round
        );

    Route route;

    for (const Curve& c : path)
        route.spans.push_back(span_of(c));

    if (path.size() == 1 && route.spans[0].motion.whole)
        return sweep(profile, route.spans[0].motion, tolerance);

    for (size_t k = 0; k + 1 < path.size(); ++k) {
        const double gap = route.spans[k].to.distance(route.spans[k + 1].from);
        require(gap <= tolerance, "The curves of a sweep's path join end to start");
    }

    route.closed = route.spans.back().to.distance(route.spans.front().from) <= tolerance;

    if (round_corners && route.has_corner())
        return along_rounded(profile, route, tolerance);

    return along_mitered(profile, route, tolerance);
}

BRep extrude(const BRep& profile, const Vector& direction, double tolerance) {

    const double length = direction.magnitude();
    require(length > tolerance, "An extrusion needs a direction with a length");

    return sweep(
        profile,
        {false, Point(0, 0, 0), direction * (1.0 / length), length, false},
        tolerance
    );
}

BRep revolve(
    const BRep& profile,
    const Point& origin,
    const Vector& axis,
    double angle,
    double tolerance
) {
    return sweep(
        profile,
        turn_by(
            origin,
            axis,
            angle,
            false
        ),
        tolerance
    );
}

/// Return what `revolve` makes, with spheres where circles off the meridian lie on them.
BRep revolve_turn(
    const BRep& profile,
    const Point& origin,
    const Vector& axis,
    double angle,
    double tolerance
) {
    return sweep(
        profile,
        turn_by(
            origin,
            axis,
            angle,
            true
        ),
        tolerance
    );
}

}
