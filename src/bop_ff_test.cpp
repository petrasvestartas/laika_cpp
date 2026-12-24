#include "bop.h"
#include "bop_ds.h"
#include "bop_ff.h"
#include "brep_sweep.h"
#include "closest.h"
#include "intersection_analytic.h"
#include "mini_test.h"
#include "tolerance.h"
#include "xform.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <ctime>
#include <numeric>
#include <random>

using namespace laika_cpp;
using namespace laika_cpp::mini_test;

namespace {

/// The face whose surface passes nearest to p.
int face_near(const BRep& brep, const Point& p) {
    int best = -1;
    double nearest = 1e300;

    for (int f = 0; f < brep.face_count(); ++f) {
        const double d = std::get<2>(
            Closest::surface_point(brep.m_surfaces[brep.m_faces[f].surface_index].nurbs(), p)
        );

        if (d < nearest) {
            nearest = d;
            best = f;
        }
    }

    return best;
}

/// The largest distance of a curve to both surfaces along its pcurves, over its tolerance.
double worst_fit(
    const BRep& a,
    int fa,
    const BRep& b,
    int fb,
    const bop_ff::Result& r
) {
    const Surface& sa = a.m_surfaces[a.m_faces[fa].surface_index];
    const Surface& sb = b.m_surfaces[b.m_faces[fb].surface_index];
    double worst = 0.0;

    for (const bop_ff::Curve& c : r.curves)
        for (int i = 0; i <= 50; ++i) {
            const double t = c.curve.domain().first +
                (c.curve.domain().second - c.curve.domain().first) * i / 50;
            const Point p = c.curve.point_at(t);
            const Point ua = c.pcurve_a.point_at(t);
            const Point ub = c.pcurve_b.point_at(t);
            worst = std::max({
                worst,
                p.distance(sa.point_at(ua[0], ua[1])) / c.tolerance,
                p.distance(sb.point_at(ub[0], ub[1])) / c.tolerance
            });
        }

    return worst;
}

/// The distance from p to the nearest curve of a section.
double nearest_on_curves(const bop_ff::Result& r, const Point& p) {
    double best = 1e300;

    for (const bop_ff::Curve& c : r.curves)
        best = std::min(best, Closest::curve_point(c.curve.nurbs(), p).second);

    return best;
}

/// The length of all curves of a section.
double length(const bop_ff::Result& r) {
    double total = 0.0;

    for (const bop_ff::Curve& c : r.curves)
        for (int i = 1; i <= 2000; ++i) {
            const double t0 = c.curve.domain().first;
            const double t1 = c.curve.domain().second;
            total += c.curve.point_at(t0 + (t1 - t0) * (i - 1) / 2000)
                .distance(c.curve.point_at(t0 + (t1 - t0) * i / 2000));
        }

    return total;
}

/// A straight edge between two vertices.
struct Line {
    int from; // First vertex.
    int to; // Last vertex.
    double tolerance; // Tolerance of the edge.
};

/// Where an edge runs straight on a surface.
struct Side {
    int edge; // The edge.
    Point from; // Its first point in uv.
    Point to; // Its last point in uv.
};

/// The bilinear surface over four corners.
NurbsSurface bilinear(const std::vector<Point>& corners) {
    return NurbsSurface::create(
        false,
        false,
        1,
        1,
        2,
        2,
        corners
    );
}

/// Edges that all run forwards.
std::vector<BRepRef> forward(const std::vector<int>& edges) {
    std::vector<BRepRef> uses;

    for (int edge : edges)
        uses.push_back({edge, BRepOrientation::Forward});

    return uses;
}

/// The model with all its faces in one solid.
BRep solid_of(BRep b) {
    std::vector<int> faces;

    for (int f = 0; f < b.face_count(); ++f)
        faces.push_back(f);

    const int shell = b.add_shell(forward(faces));
    b.add_solid({{shell, BRepOrientation::Forward}});

    return b;
}

/// Add a straight edge to a model.
int add_line(BRep& b, const Line& line) {
    const std::vector<Point> ends = {b.m_vertices[line.from].point, b.m_vertices[line.to].point};
    const int curve = b.add_curve_3d(NurbsCurve::create(false, 1, ends));

    return b.add_edge(
        curve,
        line.from,
        line.to,
        line.tolerance
    );
}

/// Add the pcurves of edges that run straight on a surface, over their own parameters.
void lay(BRep& b, int surface, const std::vector<Side>& sides) {
    for (const Side& side : sides) {
        NurbsCurve line = NurbsCurve::create(false, 1, {side.from, side.to});
        const NurbsCurve& world = b.m_curves_3d[b.m_edges[side.edge].curve_3d_index].nurbs();
        line.set_domain(world.domain_start(), world.domain_end());
        b.add_pcurve(side.edge, surface, b.add_curve_2d(line));
    }
}

/// The parameter that varies between two corners of a uv box.
int varying(const Point& p, const Point& q) {
    if (p[1] == q[1])
        return 0;

    return 1;
}

/// The part of an iso curve of a surface from one uv corner to the next.
NurbsCurve iso_side(const NurbsSurface& s, const Point& p, const Point& q) {
    const int dir = varying(p, q);
    NurbsCurve world = s.iso_curve(dir, p[1 - dir]);
    world.trim(std::min(p[dir], q[dir]), std::max(p[dir], q[dir]));

    if (q[dir] < p[dir])
        world.reverse();

    return world;
}

/// A face over the whole of a surface.
BRep patch(const NurbsSurface& s, BRep brep = {}) {
    const int surface = brep.add_surface(s);
    const std::pair<double, double> u = s.domain(0);
    const std::pair<double, double> v = s.domain(1);
    const std::array<Point, 4> corners = {
        Point(u.first, v.first, 0),
        Point(u.second, v.first, 0),
        Point(u.second, v.second, 0),
        Point(u.first, v.second, 0)
    };
    std::vector<int> vertices;

    for (const Point& corner : corners)
        vertices.push_back(brep.add_vertex(s.point_at(corner[0], corner[1])));

    std::vector<int> edges;

    for (int i = 0; i < 4; ++i) {
        const int next = (i + 1) % 4;
        const Point& p = corners[i];
        const Point& q = corners[next];
        const int dir = varying(p, q);
        NurbsCurve world = s.iso_curve(dir, p[1 - dir]);

        if (q[dir] < p[dir])
            world.reverse();

        const int curve = brep.add_curve_3d(world);
        edges.push_back(brep.add_edge(curve, vertices[i], vertices[next]));
        lay(brep, surface, {{edges[i], p, q}});
    }

    const int wire = brep.add_wire(forward(edges));
    brep.add_face(surface, {{wire, BRepOrientation::Forward}});

    return brep;
}

/// A face over the whole of an analytic surface.
BRep patch(const Surface& s) {
    BRep brep = patch(s.nurbs());
    brep.m_surfaces[0] = s;

    return brep;
}

/// A face over a surface given by its degrees, knots and control points x, y, z, w.
BRep face(
    int degree_u,
    int degree_v,
    const std::vector<double>& knots_u,
    const std::vector<double>& knots_v,
    const std::vector<std::array<double, 4>>& cvs
) {
    NurbsSurface s;
    const int count_u = int(knots_u.size()) - degree_u + 1;
    const int count_v = int(knots_v.size()) - degree_v + 1;
    s.create_raw(
        3,
        true,
        degree_u + 1,
        degree_v + 1,
        count_u,
        count_v
    );

    for (size_t i = 0; i < knots_u.size(); ++i)
        s.set_nurbsknot(0, int(i), knots_u[i]);

    for (size_t i = 0; i < knots_v.size(); ++i)
        s.set_nurbsknot(1, int(i), knots_v[i]);

    for (int i = 0; i < count_u; ++i)
        for (int j = 0; j < count_v; ++j) {
            const std::array<double, 4>& q = cvs[i * count_v + j];
            s.set_cv_4d(
                i,
                j,
                q[0] * q[3],
                q[1] * q[3],
                q[2] * q[3],
                q[3]
            );
        }

    return patch(s);
}

/// A wall over a floor a gap below or above it: the edge they share is that loose.
BRep wall_on_floor(double gap, double side) {
    const double ux = 0.01583;
    const double uy = 0.02551;
    const double h = 0.045;
    const double nx = side * 0.03 * uy / std::hypot(ux, uy);
    const double ny = -side * 0.03 * ux / std::hypot(ux, uy);
    const std::vector<Point> at = {
        Point(0, 0, 0),
        Point(ux, uy, 0),
        Point(ux, uy, -h),
        Point(0, 0, -h),
        Point(ux + nx, uy + ny, -h),
        Point(nx, ny, -h)
    };
    const std::vector<double> loose = {0.0, 0.0, gap, gap, gap, gap};
    const Vector down(0, 0, -gap);
    BRep b;
    const int wall = b.add_surface(bilinear({at[0], at[3], at[1], at[2]}));
    const int floor = b.add_surface(
        bilinear({at[3] + down, at[5] + down, at[2] + down, at[4] + down})
    );

    for (size_t i = 0; i < at.size(); ++i)
        b.add_vertex(at[i], loose[i]);

    const int top = add_line(b, {0, 1, 0.0});
    const int right = add_line(b, {1, 2, 0.0});
    const int shared = add_line(b, {2, 3, gap});
    const int left = add_line(b, {3, 0, 0.0});
    const int back = add_line(b, {2, 4, gap});
    const int far = add_line(b, {4, 5, gap});
    const int front = add_line(b, {5, 3, gap});
    const Point p00(0, 0, 0);
    const Point p10(1, 0, 0);
    const Point p11(1, 1, 0);
    const Point p01(0, 1, 0);
    lay(b, wall, {{top, p00, p10}, {right, p10, p11}, {shared, p11, p01}, {left, p01, p00}});
    lay(b, floor, {{shared, p10, p00}, {back, p10, p11}, {far, p11, p01}, {front, p01, p00}});
    std::vector<BRepRef> around = forward({shared, back, far, front});
    around[0].orientation = BRepOrientation::Reversed;
    b.add_face(wall, {{b.add_wire(forward({top, right, shared, left})), BRepOrientation::Forward}});
    b.add_face(floor, {{b.add_wire(around), BRepOrientation::Forward}});

    return solid_of(b);
}

/// The first wall of a corner and the second, which share an upright edge a gap off both.
std::array<NurbsSurface, 2> corner_walls(const std::vector<Point>& at, double sy, double angle) {
    const double phi = angle * Tolerance::TO_RADIANS;
    const Point low(sy * std::sin(phi), sy * std::cos(phi), 0);
    const Point high(low[0], low[1], at[1][2]);

    return {
        bilinear({Point(0, sy, 0), Point(0, sy, at[1][2]), at[2], at[3]}),
        bilinear({high, low, at[5], at[4]})
    };
}

/// Two walls at an angle, each past the other by a gap, on one loose upright edge.
BRep corner(double gap, double tolerance, double angle) {
    const double phi = angle * Tolerance::TO_RADIANS;
    const double l = 0.03;
    const double h = 0.045;
    const double sy = -gap / std::tan(phi / 2);
    const double ux = std::sin(phi);
    const double uy = std::cos(phi);
    const std::vector<Point> at = {
        Point(-gap, sy, 0),
        Point(-gap, sy, h),
        Point(0, l, 0),
        Point(0, l, h),
        Point(l * ux, l * uy, 0),
        Point(l * ux, l * uy, h)
    };
    const std::vector<double> loose = {tolerance, tolerance, 0.0, 0.0, 0.0, 0.0};
    const std::array<NurbsSurface, 2> walls = corner_walls(at, sy, angle);
    BRep b;
    const int first = b.add_surface(walls[0]);
    const int second = b.add_surface(walls[1]);

    for (size_t i = 0; i < at.size(); ++i)
        b.add_vertex(at[i], loose[i]);

    const int shared = add_line(b, {0, 1, tolerance});
    const int low1 = add_line(b, {0, 2, tolerance});
    const int far1 = add_line(b, {2, 3, 0.0});
    const int top1 = add_line(b, {1, 3, tolerance});
    const int low2 = add_line(b, {0, 4, tolerance});
    const int far2 = add_line(b, {4, 5, 0.0});
    const int top2 = add_line(b, {1, 5, tolerance});
    const Point p00(0, 0, 0);
    const Point p10(1, 0, 0);
    const Point p11(1, 1, 0);
    const Point p01(0, 1, 0);
    lay(b, first, {{shared, p00, p01}, {low1, p00, p10}, {far1, p10, p11}, {top1, p01, p11}});
    lay(b, second, {{shared, p01, p00}, {low2, p01, p11}, {far2, p11, p10}, {top2, p00, p10}});
    std::vector<BRepRef> loop1 = forward({low1, far1, top1, shared});
    loop1[2].orientation = BRepOrientation::Reversed;
    loop1[3].orientation = BRepOrientation::Reversed;
    std::vector<BRepRef> loop2 = forward({top2, far2, low2, shared});
    loop2[1].orientation = BRepOrientation::Reversed;
    loop2[2].orientation = BRepOrientation::Reversed;
    b.add_face(first, {{b.add_wire(loop1), BRepOrientation::Forward}});
    b.add_face(second, {{b.add_wire(loop2), BRepOrientation::Forward}});

    return solid_of(b);
}

/// A level face at height 0.02 or a cylinder along the walls' bisector that tops out there.
BRep cutter(double angle, bool round) {
    if (!round)
        return solid_of(patch(bilinear({
            Point(-0.01, -0.01, 0.02),
            Point(-0.01, 0.04, 0.02),
            Point(0.04, -0.01, 0.02),
            Point(0.04, 0.04, 0.02)
        })));

    const double half = angle * Tolerance::PI / 360;
    const Surface tube = Surface::cylinder(
        Point(0, 0, -0.03),
        Vector(std::sin(half), std::cos(half), 0),
        Vector(0, 0, 1),
        0.05,
        {-1.0, 1.0, -0.02, 0.06}
    );

    return solid_of(patch(tube.nurbs()));
}

/// The length of the section of a quarter tube around a half ring and its turned copy.
double turned_tubes(
    double angle,
    double x,
    double y,
    double z
) {
    const BRep a = patch(
        Surface::torus(
            Point(0, 0, 0),
            Vector(0, -1, 0),
            Vector(-1, 0, 0),
            6.25,
            0.5,
            {-Tolerance::PI, 0, 0, Tolerance::HALF_PI}
        )
    );
    const BRep b = a.transformed(
        Xform::translation(x, y + 23.6, z) * Xform::rotation_z(angle, true) *
            Xform::translation(0, -23.6, 0)
    );
    const bop_ff::Result r = bop_ff::intersect(
        a,
        0,
        b,
        0,
        1e-7
    );

    if (worst_fit(
        a,
        0,
        b,
        0,
        r
    ) <= 1.0)
        return length(r);

    return 0.0;
}

/// A cubic patch of five by five control points over a wave.
NurbsSurface bump() {
    std::vector<Point> points;

    for (int i = 0; i < 5; ++i)
        for (int j = 0; j < 5; ++j)
            points.push_back(Point(i, j, 0.3 * std::sin(i + 0.7 * j)));

    return NurbsSurface::create(
        false,
        false,
        3,
        3,
        5,
        5,
        points
    );
}

/// The point at an angle and a radius about the z axis, z off the middle of a ramp.
Point about_axis(double angle, double r, double z) {
    return Point(r * std::cos(angle), r * std::sin(angle), 13.0 / 3 + z);
}

/// The square [-1, 1] x [-1, 1] at height z.
BRep level(double z) {
    return face(
        1,
        1,
        {-1, 1},
        {-1, 1},
        {{-1, -1, z, 1}, {-1, 1, z, 1}, {1, -1, z, 1}, {1, 1, z, 1}}
    );
}

/// An upright square that leans by d across the x axis.
BRep skewed(double d) {
    return face(
        1,
        1,
        {0, 1},
        {0, 1},
        {{-d, 0, -1, 1}, {-d, 0, 1, 1}, {d, 1, -1, 1}, {d, 1, 1, 1}}
    );
}

/// A dome of many spans, flat to third order at its pole on the origin.
BRep pole_dome() {
    std::vector<Point> points;

    for (int i = 0; i <= 8; ++i) {
        const double theta = 0.75 * Tolerance::PI * i / 8.0;

        for (int j = 0; j <= 48; ++j) {
            if (j == 0) {
                points.push_back(Point(0.0, 0.0, 0.0));
            } else if (j == 1) {
                points.push_back(Point(0.15 * std::cos(theta), 0.15 * std::sin(theta), 0.0));
            } else {
                const double phi = 1.2 * (j - 1) / 47.0;
                const double rho = 10.0 * std::sin(phi);
                const double z = 10.0 * (1.0 - std::cos(phi));
                points.push_back(Point(rho * std::cos(theta), rho * std::sin(theta), z));
            }
        }
    }

    return patch(
        NurbsSurface::create(
            false,
            false,
            2,
            3,
            9,
            49,
            points
        )
    );
}

/// A shallow dome with a ripple in its net.
NurbsSurface dome(double ripple) {
    std::vector<Point> points;

    for (int i = 0; i < 9; ++i)
        for (int j = 0; j < 9; ++j) {
            double wave = -ripple;

            if ((i + j) % 2)
                wave = ripple;

            const double height = -0.02 * ((i - 4) * (i - 4) + (j - 4) * (j - 4));
            points.push_back(Point(i - 4, j - 4, height + wave));
        }

    return NurbsSurface::create(
        false,
        false,
        3,
        3,
        9,
        9,
        points
    );
}

/// A corner cut at its loose edge: 1 where the sections meet there, 0 where not, else -1.
int corner_crossings(double angle, bool round) {
    const bop::DS ds = bop::fill(corner(1e-4, 1.2e-4, angle), cutter(angle, round), 0.0);
    int at_corner = 0;
    int sections = 0;

    for (int i = 0; i < static_cast<int>(ds.vertices.size()); ++i)
        if (ds.real(i) == i && ds.vertices[i].point.distance(Point(0, 0, 0.02)) < 1e-9)
            ++at_corner;

    for (const bop::PaveBlock& k : ds.blocks)
        if (k.curve >= 0)
            ++sections;

    if (at_corner == 1 && sections == 4)
        return 1;

    if (at_corner == 0 && sections == 2)
        return 0;

    return -1;
}

/// The vertex that splits a loose edge in two, or the first one.
int split_vertex(const bop::DS& ds, int edge) {
    const std::vector<int>& blocks = ds.edges[edge].blocks;

    if (blocks.size() == 2)
        return ds.blocks[blocks[0]].last.vertex;

    return 0;
}

/// A quarter tube around half a ring that ends beside its crossing with the other half.
BRep outer_half_ring(double u) {
    return patch(
        Surface::torus(
            Point(0.67, 0, 0),
            Vector(-1, 0, 0),
            Vector(0, 0, 1),
            1.26,
            0.24,
            {u, u + Tolerance::PI, -Tolerance::HALF_PI, 0}
        )
    );
}

/// A fillet around half a ring that starts at u.
BRep fillet_half_ring(double radius, double tube, double u) {
    return patch(
        Surface::torus(
            Point(0, 0, -0.25 * radius),
            Vector(0, 0, 1),
            Vector(1, 0, 0),
            radius,
            tube,
            {u, u + Tolerance::PI, Tolerance::PI, 1.5 * Tolerance::PI}
        )
    );
}

/// The inner quarter tube around half a small ring that starts at u.
BRep inner_half_ring(double u) {
    return patch(
        Surface::torus(
            Point(0, 0, 0),
            Vector(0, 0, 1),
            Vector(1, 0, 0),
            1.995,
            0.025,
            {u, u + Tolerance::PI, Tolerance::HALF_PI, Tolerance::PI}
        )
    );
}

/// The length of the section of two half rings, one turned about an axis at height z.
double touching_length(double angle, const Vector& axis, double z) {
    const BRep a = inner_half_ring(0);
    const BRep b = inner_half_ring(Tolerance::PI)
        .transformed(
            Xform::translation(0, 0, z) * Xform::rotation(axis, angle, true) *
                Xform::translation(0, 0, -z)
        );
    const bop_ff::Result r = bop_ff::intersect(
        a,
        0,
        b,
        0,
        1e-7
    );

    if (worst_fit(
        a,
        0,
        b,
        0,
        r
    ) <= 1.0)
        return length(r);

    return 0.0;
}

/// How near the section of two crossing cylinders comes to where their axes nearly meet.
double cylinder_crossing(double gap, double radius) {
    const BRep a = BRep::create_cylinder(10, 60).transformed(Xform::translation(0, 0, -30));
    const BRep b = BRep::create_cylinder(radius, 60)
        .transformed(
            Xform::translation(gap, 0, 0) * Xform::rotation_x(90, true) *
                Xform::translation(0, 0, -30)
        );
    const int fa = face_near(a, Point(0, 10, 20));
    const int fb = face_near(b, Point(0, 20, 10));
    const bop_ff::Result r = bop_ff::intersect(
        a,
        fa,
        b,
        fb,
        0.0
    );

    if (worst_fit(
        a,
        fa,
        b,
        fb,
        r
    ) <= 1.0)
        return nearest_on_curves(r, Point(10, 0, 0));

    return -1.0;
}

/// The heights of the control points of a + b t + c t^2 over a range of t.
std::vector<double> parabola(
    const std::array<double, 3>& terms,
    const std::array<double, 2>& range
) {
    const double from = range[0];
    const double to = range[1];

    return {
        terms[0] + from * (terms[1] + terms[2] * from),
        terms[0] + 0.5 * terms[1] * (from + to) + terms[2] * from * to,
        terms[0] + to * (terms[1] + terms[2] * to)
    };
}

/// A patch over a rectangle whose height is the sum of a profile along x and one along y.
BRep sum_patch(
    const std::array<double, 4>& box,
    int degree,
    const std::vector<double>& along,
    const std::vector<double>& across
) {
    const int rows = static_cast<int>(along.size());
    const int columns = static_cast<int>(across.size());
    std::vector<Point> points;

    for (int i = 0; i < rows; ++i)
        for (int j = 0; j < columns; ++j)
            points.push_back(Point(
                box[0] + (box[1] - box[0]) * i / (rows - 1),
                box[2] + (box[3] - box[2]) * j / (columns - 1),
                along[i] + across[j]
            ));

    return patch(
        NurbsSurface::create(
            false,
            false,
            degree,
            columns - 1,
            rows,
            columns,
            points
        )
    );
}

/// A sheet of 40 spans and a ridge whose foot ripples through it, cutting five ovals.
std::array<BRep, 2> rippled_ridge(double wave, double ripple, double curvature) {
    std::vector<double> sheet;
    std::vector<double> foot;

    for (int i = 0; i < 43; ++i) {
        sheet.push_back(wave * std::sin(Tolerance::PI * i / 8));
        foot.push_back(sheet.back() + ripple * std::sin(Tolerance::PI * i / 4));
    }

    return {
        sum_patch(
            {0, 20, -1, 1},
            3,
            foot,
            parabola({0, 0, curvature}, {-1, 1})
        ),
        sum_patch(
            {0, 20, -5, 5},
            3,
            sheet,
            {0, 0}
        )
    };
}

/// The length of the ovals a ridge cuts in a sheet, from how deep its foot lies below it.
double oval_length(const std::array<BRep, 2>& pair, double curvature) {
    const NurbsSurface ridge = pair[0].m_surfaces[0].nurbs();
    const NurbsSurface sheet = pair[1].m_surfaces[0].nurbs();
    const double end = sheet.domain(0).second;
    Point last = sheet.point_at(0, 0.5);
    double sum = 0.0;

    for (int i = 0; i <= 20000; ++i) {
        const Point low = sheet.point_at(end * i / 20000, 0.5);
        const double depth = low[2] - ridge.point_at(end * i / 20000, 0.5)[2];
        const Point p(low[0], std::sqrt(std::max(0.0, depth) / curvature), low[2]);

        if (p[1] > 0.0 || last[1] > 0.0)
            sum += p.distance(last);

        last = p;
    }

    return 2 * sum;
}

/// The sections of two patches that cross at a slope where y meets a parabola along x.
bop_ff::Result crossed_along(
    const std::array<double, 3>& path,
    const std::array<double, 2>& range,
    double slope,
    const Xform& pose
) {
    const BRep tilted = sum_patch(
        {0, 10, 0, 1.5},
        2,
        parabola({-slope * path[0], -slope * path[1], -slope * path[2]}, range),
        parabola({0, slope, 0.02}, {0, 1.5})
    );
    const BRep sheet = sum_patch(
        {0, 10, 0, 1},
        2,
        {0, 0, 0},
        parabola({0, 0, 0.02}, {0, 1})
    );

    return bop_ff::intersect(
        tilted.transformed(pose),
        0,
        sheet.transformed(pose),
        0,
        3e-7
    );
}

/// A sheet sloping down to z = 0 at its bound of high u, which doubles back along x.
NurbsSurface folded_sheet(double fold, double slope) {
    std::vector<Point> points;

    for (int row = 0; row < 2; ++row)
        for (int i = 0; i < 14; ++i) {
            const double x = 10.0 * i / 13;
            const double back = row * fold * ((i == 6) - (i == 7));
            const double y = row + 0.03 * (x - 5) * (x - 5);
            points.push_back(Point(x + back, y, (1 - row) * slope));
        }

    return NurbsSurface::create(
        false,
        false,
        1,
        3,
        2,
        14,
        points
    );
}

/// The length of the bound of high u.
double bound_length(const NurbsSurface& s) {
    const double u = s.domain(0).second;
    const double end = s.domain(1).second;
    double sum = 0.0;

    for (int i = 0; i < 20000; ++i)
        sum += s.point_at(u, end * i / 20000).distance(s.point_at(u, end * (i + 1) / 20000));

    return sum;
}

/// A few ways to lie in space.
std::vector<Xform> poses() {
    std::vector<Xform> out;

    for (double turn : {0.0, 33.0, 74.0, 121.0})
        out.push_back(Xform::rotation_x(turn, true) * Xform::rotation_z(0.6 * turn, true));

    return out;
}

}

MINI_TEST("Bop FF", "Plane Plane Coincident Offset") {
    const BRep a = BRep::create_box(2, 2, 2);
    const BRep b = BRep::create_box(2, 2, 2).transformed(Xform::translation(1, 0.5, 2 + 1e-6));
    const int fa = face_near(a, Point(0, 0, 1));
    const int fb = face_near(b, Point(1, 0.5, 1 + 1e-6));
    const bop_ff::Result loose = bop_ff::intersect(
        a,
        fa,
        b,
        fb,
        2e-6
    );
    const bop_ff::Result tight = bop_ff::intersect(
        a,
        fa,
        b,
        fb,
        0.0
    );

    MINI_CHECK(loose.same_domain);
    MINI_CHECK(loose.curves.empty());
    MINI_CHECK(loose.points.empty());
    MINI_CHECK(!tight.same_domain);
    MINI_CHECK(tight.curves.empty());
    MINI_CHECK(tight.points.empty());
}

MINI_TEST("Bop FF", "Cylinder Cylinder Equal Radius 5 Degrees") {
    const BRep a = BRep::create_cylinder(1, 4).transformed(Xform::translation(0, 0, -2));
    const BRep b = a.transformed(Xform::rotation_x(5, true));
    const int fa = face_near(a, Point(0, 1, 0.5));
    const int fb = face_near(b, Point(0, 1, 0.5));
    const bop_ff::Result r = bop_ff::intersect(
        a,
        fa,
        b,
        fb,
        0.0
    );

    MINI_CHECK(!r.same_domain);
    MINI_CHECK(r.curves.size() >= 3);
    MINI_CHECK(
        worst_fit(
            a,
            fa,
            b,
            fb,
            r
        ) <= 1.0
    );
    MINI_CHECK(nearest_on_curves(r, Point(1, 0, 0)) < 1e-6);
    MINI_CHECK(nearest_on_curves(r, Point(-1, 0, 0)) < 1e-6);
    MINI_CHECK(nearest_on_curves(r, Point(0, 1, std::tan(2.5 * Tolerance::TO_RADIANS))) < 1e-6);
}

MINI_TEST("Bop FF", "Sphere Sphere Touching") {
    const BRep a = BRep::create_sphere(1);
    const BRep b = a.transformed(Xform::translation(2, 0, 0));
    const bop_ff::Result r = bop_ff::intersect(
        a,
        0,
        b,
        0,
        0.0
    );

    MINI_CHECK(!r.same_domain);
    MINI_CHECK(r.curves.empty());
    MINI_CHECK(r.points.size() == 1);
    MINI_CHECK(r.points.size() == 1);
    MINI_CHECK(r.points[0].point.distance(Point(1, 0, 0)) < 1e-6);
    MINI_CHECK(r.points[0].tolerance < 1e-6);
}

MINI_TEST("Bop FF", "Cone Plane Through Apex") {
    const BRep cone = BRep::create_cone(1, 2);
    const BRep box = BRep::create_box(4, 4, 4).transformed(Xform::translation(2, 0, 1));
    const int fa = face_near(cone, Point(0.5, 0, 1));
    const int fb = face_near(box, Point(0, 0, 1));
    const bop_ff::Result r = bop_ff::intersect(
        cone,
        fa,
        box,
        fb,
        0.0
    );

    MINI_CHECK(!r.same_domain);
    MINI_CHECK(!r.curves.empty());
    MINI_CHECK(
        worst_fit(
            cone,
            fa,
            box,
            fb,
            r
        ) <= 1.0
    );
    MINI_CHECK(std::abs(length(r) - 2 * std::sqrt(5.0)) < 1e-3);
    MINI_CHECK(nearest_on_curves(r, Point(0, 0, 2)) < 1e-6);
    MINI_CHECK(nearest_on_curves(r, Point(0, 1, 0)) < 1e-6);
}

MINI_TEST("Bop FF", "Freeform Patches Coincident") {
    const BRep a = patch(bump());
    NurbsSurface flipped = bump();
    flipped.reverse(0);
    NurbsSurface part = bump();
    part.trim(0, {0.3, 1.4});
    part.trim(1, {0.2, 1.1});
    NurbsSurface lifted = bump();
    lifted.transform(Xform::translation(0, 0, 1e-3));

    MINI_CHECK(
        bop_ff::intersect(
            a,
            0,
            patch(flipped),
            0,
            0.0
        )
            .same_domain
    );
    MINI_CHECK(
        bop_ff::intersect(
            a,
            0,
            patch(part),
            0,
            0.0
        )
            .same_domain
    );

    const bop_ff::Result apart = bop_ff::intersect(
        a,
        0,
        patch(lifted),
        0,
        0.0
    );

    MINI_CHECK(!apart.same_domain);
    MINI_CHECK(apart.curves.empty());
    MINI_CHECK(apart.points.empty());

    NurbsSurface left = bump();
    NurbsSurface right = bump();
    left.trim(0, {0.0, 1.05});
    right.trim(0, {1.0, 2.0});

    MINI_CHECK(
        bop_ff::intersect(
            patch(left),
            0,
            patch(right),
            0,
            0.0
        )
            .same_domain
    );

    right.transform(Xform::translation(0, 0, 1e-5));
    const bop_ff::Result strip = bop_ff::intersect(
        patch(left),
        0,
        patch(right),
        0,
        0.0
    );

    MINI_CHECK(!strip.same_domain);
    MINI_CHECK(strip.curves.empty());
    MINI_CHECK(strip.points.empty());
    MINI_CHECK(
        bop_ff::intersect(
            patch(left),
            0,
            patch(right),
            0,
            4e-5
        )
            .same_domain
    );
}

MINI_TEST("Bop FF", "Face Against Rotated Copy") {
    const BRep box = BRep::create_box(2, 2, 2).as_nurbs();
    const BRep turned = box.transformed(Xform::rotation_z(1e-3));

    MINI_CHECK(
        bop_ff::intersect(
            box,
            face_near(box, Point(0, 0, 1)),
            turned,
            face_near(turned, Point(0, 0, 1)),
            0.0
        )
            .same_domain
    );

    const int fa = face_near(box, Point(1, 0, 0));
    const int fb = face_near(turned, Point(1, 0, 0));
    const bop_ff::Result side = bop_ff::intersect(
        box,
        fa,
        turned,
        fb,
        0.0
    );

    MINI_CHECK(!side.same_domain);
    MINI_CHECK(side.curves.size() == 1);
    MINI_CHECK(
        worst_fit(
            box,
            fa,
            turned,
            fb,
            side
        ) <= 1.0
    );
    MINI_CHECK(std::abs(length(side) - 2.0) < 1e-6);
    MINI_CHECK(nearest_on_curves(side, Point(1, std::tan(5e-4), 0)) < 1e-9);

    const BRep cylinder = BRep::create_cylinder(1, 4).as_nurbs().transformed(
        Xform::translation(0, 0, -2)
    );
    const int fc = face_near(cylinder, Point(0, 1, 0.5));

    MINI_CHECK(
        bop_ff::intersect(
            cylinder,
            fc,
            cylinder.transformed(Xform::rotation_z(1e-3)),
            fc,
            0.0
        )
            .same_domain
    );

    const BRep tilted = cylinder.transformed(Xform::rotation_x(1e-3));
    const bop_ff::Result near = bop_ff::intersect(
        cylinder,
        fc,
        tilted,
        fc,
        0.0
    );

    MINI_CHECK(!near.same_domain);
    MINI_CHECK(!near.curves.empty());
    MINI_CHECK(
        worst_fit(
            cylinder,
            fc,
            tilted,
            fc,
            near
        ) <= 1.0
    );
    MINI_CHECK(nearest_on_curves(near, Point(0, 1, 5e-4)) < 1e-6);
}

MINI_TEST("Bop FF", "Corpus Hull Pair Tangent Cylinders") {
    const BRep a = face(
        2,
        1,
        {0, 0, 1, 1, 2, 2},
        {-19.94870090963, 90.66829909034},
        {
            {19.94870090963, 198.12, 85.9155, 1},
            {-90.66829909034, 198.12, 85.9155, 1},
            {19.94870090963, 284.0355, 85.9155, 0.707106781186548},
            {-90.66829909034, 284.0355, 85.9155, 0.707106781186548},
            {19.94870090963, 284.0355, 5.26080710360722e-15, 1},
            {-90.66829909034, 284.0355, 5.26080710360722e-15, 1},
            {19.94870090963, 284.0355, -85.9155, 0.707106781186548},
            {-90.66829909034, 284.0355, -85.9155, 0.707106781186548},
            {19.94870090963, 198.12, -85.9155, 1},
            {-90.66829909034, 198.12, -85.9155, 1}
        }
    );
    const BRep b = face(
        2,
        1,
        {0, 0, 1, 1, 2, 2},
        {-19.94870090963, 90.66829909034},
        {
            {18.7777432450378, 198.269339816959, -85.9155, 1},
            {-91.418325673747, 188.628433021444, -85.9155, 1},
            {26.2657724610742, 112.680774233057, -85.9155, 0.707106781186548},
            {-83.9302964577105, 103.039867437542, -85.9155, 0.707106781186548},
            {26.2657724610742, 112.680774233057, 5.26080710360722e-15, 1},
            {-83.9302964577105, 103.039867437542, 5.26080710360722e-15, 1},
            {26.2657724610742, 112.680774233057, 85.9155, 0.707106781186548},
            {-83.9302964577105, 103.039867437542, 85.9155, 0.707106781186548},
            {18.7777432450378, 198.269339816959, 85.9155, 1},
            {-91.418325673747, 188.628433021444, 85.9155, 1}
        }
    );
    const bop_ff::Result r = bop_ff::intersect(
        a,
        0,
        b,
        0,
        0.0
    );

    MINI_CHECK(!r.same_domain);
    MINI_CHECK(r.curves.size() == 2);
    MINI_CHECK(r.points.empty());
    MINI_CHECK(
        worst_fit(
            a,
            0,
            b,
            0,
            r
        ) <= 1.0
    );
    MINI_CHECK(std::abs(length(r) - 3.42) < 0.02);
    MINI_CHECK(nearest_on_curves(r, Point(17.0709946, 198.12, 85.9155)) < 1e-4);
    MINI_CHECK(nearest_on_curves(r, Point(17.0709946, 198.12, -85.9155)) < 1e-4);
}

MINI_TEST("Bop FF", "Corpus Fitted Section Apart") {
    const BRep a = face(
        2,
        1,
        {0, 0, 1, 1},
        {485.9281818448, 514.7571818448},
        {
            {-87.757, 349.885, 195.58, 1},
            {-87.757, 349.885, 166.751, 1},
            {-87.757, 368.935, 195.58, 0.707106781186548},
            {-87.757, 368.935, 166.751, 0.707106781186548},
            {-68.707, 368.935, 195.58, 1},
            {-68.707, 368.935, 166.751, 1}
        }
    );
    const BRep b = face(
        2,
        1,
        {0, 0, 1, 1},
        {19.92075494779, 91.04075494352},
        {
            {-13.3020177426756, 363.743081967679, 198.755, 1},
            {-84.1513846667068, 357.544565543838, 198.755, 1},
            {-13.5787372258995, 366.906000134121, 198.755, 0.707106781186548},
            {-84.4281041499306, 360.707483710279, 198.755, 0.707106781186548},
            {-13.5787372258995, 366.906000134121, 195.58, 1},
            {-84.4281041499306, 360.707483710279, 195.58, 1}
        }
    );
    const bop_ff::Result r = bop_ff::intersect(
        a,
        0,
        b,
        0,
        0.0
    );

    MINI_CHECK(!r.same_domain);
    MINI_CHECK(r.curves.empty());
    MINI_CHECK(r.points.empty());
}

MINI_TEST("Bop FF", "Corpus Plane Section Refinement") {
    const BRep a = face(
        2,
        1,
        {
            0.124902495638994,
            0.124902495638994,
            1,
            1,
            2,
            2,
            2.87509750436092,
            2.87509750436092
        },
        {-2.98945604133257e-13, 0.707106781187944},
        {
            {-27.78750262642, -0.409090909090579, 0.500000000000211, 0.935972451502903},
            {-27.2958365434012, -0.499999999999782, -1.21136434216851e-12, 0.935972451502903},
            {-28.1278868377398, -2.24999999999979, 0.500000000000211, 0.743689875172086},
            {-27.71186169057, -2.75000000000076, -1.21136434216851e-12, 0.743689875172086},
            {-30, -2.24999999999979, 0.500000000000211, 1},
            {-30, -2.75000000000076, -1.21136434216851e-12, 1},
            {-32.2499999999998, -2.24999999999979, 0.500000000000211, 0.707106781186548},
            {-32.7500000000008, -2.75000000000076, -1.21136434216851e-12, 0.707106781186548},
            {-32.2499999999998, 1.37772764904064e-16, 0.500000000000211, 1},
            {-32.7500000000008, 1.68388934882808e-16, -1.21136434216851e-12, 1},
            {-32.2499999999998, 1.87211316225997, 0.500000000000211, 0.743689875172111},
            {-32.7500000000008, 2.28813830942971, -1.21136434216851e-12, 0.743689875172111},
            {-30.4090909090909, 2.21249737357997, 0.500000000000211, 0.935972451502864},
            {-30.5000000000001, 2.70416345659874, -1.21136434216851e-12, 0.935972451502864}
        }
    );
    const BRep b = face(
        1,
        1,
        {-9.295836543402, -0.5},
        {-0.353553390593274, 0.353553390593274},
        {
            {-30.6196216663691, 0.0356231444328011, 1.43114686768087e-16, 1},
            {-30.1215243173232, 0.0792010158066303, 0.5, 1},
            {-31.3862293333963, 8.7979888742515, 1.43114686768087e-16, 1},
            {-30.8881319843504, 8.84156674562533, 0.5, 1}
        }
    );
    const bop_ff::Result r = bop_ff::intersect(
        a,
        0,
        b,
        0,
        0.0
    );

    MINI_CHECK(!r.same_domain);
    MINI_CHECK(r.curves.size() == 1);
    MINI_CHECK(r.points.empty());
    MINI_CHECK(
        worst_fit(
            a,
            0,
            b,
            0,
            r
        ) <= 1.0
    );
    MINI_CHECK(r.curves[0].tolerance < 1e-6);
    MINI_CHECK(std::abs(length(r) - 0.641514) < 1e-5);
}

MINI_TEST("Bop FF", "Corpus Surface Interpolation") {
    const BRep a = face(
        1,
        1,
        {0, 56.5},
        {-97.05, 16.82},
        {
            {-28.25, 97.05, -28.91, 1},
            {-28.25, -16.82, -28.91, 1},
            {28.25, 97.05, -28.91, 1},
            {28.25, -16.82, -28.91, 1}
        }
    );
    const BRep b = face(
        2,
        1,
        {0.34979452972231, 0.34979452972231, 1, 1, 2, 2, 2.195065535095, 2.195065535095},
        {1.68170353804285, 11.9783888733001},
        {
            {-28.2153995102973, 3.23782158665552, -31.2594095247211, 0.866769718681234},
            {-35.4406745499118, 9.09426655026443, -26.8413577048071, 0.866769718681234},
            {-26.2240030485669, -4.77422013975465, -17.3821461822168, 0.809559226920253},
            {-32.9393300669362, -0.969463477814271, -9.4104659825182, 0.809559226920253},
            {-11.4418423442201, -8.02324442719889, -11.7546710413381, 1},
            {-14.3718188581705, -5.05048357232142, -2.34193183212227, 1},
            {14.5867646039764, -13.744165599309, -1.84574490514698, 0.707106781186548},
            {18.3220789369661, -12.2363930014067, 10.1044283976417, 0.707106781186548},
            {26.0286069481966, -0.729862125210675, -24.3871797474054, 1},
            {32.6938977951366, 4.11055589616162, -18.2093176416787, 1},
            {27.7024365366376, 1.17400314163599, -27.6847711203495, 0.942866627546458},
            {34.7963542807979, 6.50195458199518, -22.3513416666959, 0.942866627546458},
            {28.2153995102974, 3.23782158665576, -31.2594095247215, 0.90802275883178},
            {35.4406745499119, 9.09426655026473, -26.8413577048076, 0.90802275883178}
        }
    );
    const bop_ff::Result r = bop_ff::intersect(
        a,
        0,
        b,
        0,
        0.0
    );

    MINI_CHECK(!r.same_domain);
    MINI_CHECK(r.curves.size() == 2);
    MINI_CHECK(r.points.empty());
    MINI_CHECK(
        worst_fit(
            a,
            0,
            b,
            0,
            r
        ) <= 1.0
    );
    MINI_CHECK(std::abs(length(r) - 1.435) < 1e-3);
}

MINI_TEST("Bop FF", "Corpus Constant Input Sphere Plane") {
    const BRep a = face(
        1,
        1,
        {-90, 90},
        {-75, 75},
        {{0, 0, 0, 1}, {0, 150, 0, 1}, {180, 0, 0, 1}, {180, 150, 0, 1}}
    );
    const BRep b = BRep::create_sphere(6).transformed(Xform::translation(36, 30, 4));
    const bop_ff::Result r = bop_ff::intersect(
        a,
        0,
        b,
        0,
        0.0
    );

    MINI_CHECK(!r.same_domain);
    MINI_CHECK(!r.curves.empty());
    MINI_CHECK(r.points.empty());
    MINI_CHECK(
        worst_fit(
            a,
            0,
            b,
            0,
            r
        ) <= 1.0
    );
    MINI_CHECK(std::abs(length(r) - Tolerance::TWO_PI * std::sqrt(20.0)) < 1e-4);
}

MINI_TEST("Bop FF", "Cylinder Plane Tangent") {
    const BRep cylinder = BRep::create_cylinder(1, 4);
    const int fc = face_near(cylinder, Point(1, 0, 2));
    const BRep plane = face(
        1,
        1,
        {-3, 3},
        {-1, 5},
        {{1, -3, -1, 1}, {1, -3, 5, 1}, {1, 3, -1, 1}, {1, 3, 5, 1}}
    );
    const bop_ff::Result touching = bop_ff::intersect(
        cylinder,
        fc,
        plane,
        0,
        0.0
    );

    MINI_CHECK(!touching.same_domain);
    MINI_CHECK(touching.curves.size() == 1);
    MINI_CHECK(touching.points.empty());
    MINI_CHECK(
        worst_fit(
            cylinder,
            fc,
            plane,
            0,
            touching
        ) <= 1.0
    );
    MINI_CHECK(touching.curves[0].tolerance < 1e-6);
    MINI_CHECK(std::abs(length(touching) - 4.0) < 1e-3);

    const BRep lifted = plane.transformed(Xform::translation(1e-6, 0, 0));

    const bop_ff::Result exact = bop_ff::intersect(
        cylinder,
        fc,
        lifted,
        0,
        0.0
    );

    MINI_CHECK(exact.curves.empty());

    const bop_ff::Result fuzzy = bop_ff::intersect(
        cylinder,
        fc,
        lifted,
        0,
        4e-6
    );

    MINI_CHECK(fuzzy.curves.size() == 1);
    MINI_CHECK(
        worst_fit(
            cylinder,
            fc,
            lifted,
            0,
            fuzzy
        ) <= 1.0
    );
    MINI_CHECK(fuzzy.curves[0].tolerance >= 0.5e-6);
    MINI_CHECK(fuzzy.curves[0].tolerance < 5e-6);
}

MINI_TEST("Bop FF", "Freeform Patches Tangent All Over") {
    const BRep a = patch(bump());
    std::vector<Point> points;

    for (int i = 0; i < 5; ++i)
        for (int j = 0; j < 5; ++j) {
            double ripple = -1e-5;

            if ((i + j) % 2)
                ripple = 1e-5;

            points.push_back(Point(i, j, 0.3 * std::sin(i + 0.7 * j) + ripple));
        }

    const BRep b = patch(
        NurbsSurface::create(
            false,
            false,
            3,
            3,
            5,
            5,
            points
        )
    );
    const bop_ff::Result r = bop_ff::intersect(
        a,
        0,
        b,
        0,
        0.0
    );

    MINI_CHECK(!r.same_domain);
    MINI_CHECK(r.curves.empty());
}

MINI_TEST("Bop FF", "Planes At A Shallow Angle") {
    const BRep a = BRep::create_box(2, 2, 2);
    const BRep b = a.transformed(Xform::rotation_x(1e-3));
    const bop_ff::Result r = bop_ff::intersect(
        a,
        face_near(a, Point(0, 0, 1)),
        b,
        face_near(b, Point(0, 0, 1)),
        0.0
    );

    MINI_CHECK(!r.same_domain);
    MINI_CHECK(r.curves.size() == 1);
    MINI_CHECK(std::abs(r.curves[0].tangential - 3e-4) < 1e-6);
    MINI_CHECK(r.curves[0].tolerance < 1e-6);
}

MINI_TEST("Bop FF", "Saddle Against A Plane") {
    const std::vector<std::array<double, 4>> saddle = {
        {-1, -1, 0, 1},
        {-1, 0, 2, 1},
        {-1, 1, 0, 1},
        {0, -1, -2, 1},
        {0, 0, 0, 1},
        {0, 1, -2, 1},
        {1, -1, 0, 1},
        {1, 0, 2, 1},
        {1, 1, 0, 1}
    };
    const BRep a = face(
        2,
        2,
        {-1, -1, 1, 1},
        {-1, -1, 1, 1},
        saddle
    );
    const BRep touching = level(0);
    const BRep apart = level(1e-8);
    const bop_ff::Result crossed = bop_ff::intersect(
        a,
        0,
        touching,
        0,
        0.0
    );
    const bop_ff::Result passed = bop_ff::intersect(
        a,
        0,
        apart,
        0,
        0.0
    );

    MINI_CHECK(crossed.curves.size() == 4);
    MINI_CHECK(nearest_on_curves(crossed, Point(0, 0, 0)) < 1e-7);
    MINI_CHECK(passed.curves.size() == 2);
    MINI_CHECK(std::abs(nearest_on_curves(passed, Point(0, 0, 1e-8)) - 1e-4) < 1e-6);
    MINI_CHECK(
        worst_fit(
            a,
            0,
            apart,
            0,
            passed
        ) <= 1.0
    );
    MINI_CHECK(std::abs(length(passed) - length(crossed)) < 1e-3);
}

MINI_TEST("Bop FF", "Section Across A Corner") {
    const NurbsSurface s = bump();
    const BRep a = patch(s);
    const Point p = s.point_at(1e-5, 0);
    const Point q = s.point_at(0, 1e-5);
    Vector along(q[0] - p[0], q[1] - p[1], q[2] - p[2]);
    Vector up = s.normal_at(0, 0);
    along.normalize_self();
    up.normalize_self();
    std::vector<std::array<double, 4>> cvs;

    for (double i : {-1.0, 1.0})
        for (double j : {-1.0, 1.0})
            cvs.push_back({
                p[0] + i * along[0] + j * up[0],
                p[1] + i * along[1] + j * up[1],
                p[2] + i * along[2] + j * up[2],
                1
            });

    const BRep b = face(
        1,
        1,
        {-1, 1},
        {-1, 1},
        cvs
    );

    const bop_ff::Result alone = bop_ff::intersect(
        a,
        0,
        b,
        0,
        0.0
    );

    MINI_CHECK(std::abs(length(alone) - p.distance(q)) < 1e-7);

    const bop_ff::Result r = bop_ff::intersect(
        a,
        0,
        b,
        0,
        0.0,
        {p, q}
    );

    MINI_CHECK(r.curves.size() == 1);
    MINI_CHECK(std::abs(length(r) - p.distance(q)) < 1e-7);
    MINI_CHECK(
        worst_fit(
            a,
            0,
            b,
            0,
            r
        ) <= 1.0
    );
}

MINI_TEST("Bop FF", "Helicoid Against A Plane Through Its Axis") {
    const double angle = Tolerance::PI / 3;
    std::vector<Point> points;

    for (int i = 0; i < 2; ++i)
        for (int j = 0; j <= 40; ++j)
            points.push_back(Point(
                (4 + 2 * i) * std::cos(0.25 * Tolerance::PI * j),
                (4 + 2 * i) * std::sin(0.25 * Tolerance::PI * j),
                0.25 * j
            ));

    const BRep a = patch(
        NurbsSurface::create(
            false,
            false,
            1,
            3,
            2,
            41,
            points
        )
    );
    const BRep b = patch(bilinear({
        about_axis(angle, 3.5, -0.5),
        about_axis(angle, 3.5, 0.5),
        about_axis(angle, 6.5, -0.5),
        about_axis(angle, 6.5, 0.5)
    }));
    const bop_ff::Result r = bop_ff::intersect(
        a,
        0,
        b,
        0,
        0.0
    );

    MINI_CHECK(r.curves.size() == 1);
    MINI_CHECK(std::abs(length(r) - 1.8) < 0.01);
    MINI_CHECK(nearest_on_curves(r, about_axis(angle, 4.5, 0)) < 1e-3);
}

MINI_TEST("Bop FF", "Thin Half Rings Crossing At Their Ends") {
    for (double radius : {2.7, 20.0}) {
        const double over = 0.4 / radius;
        const BRep a = patch(
            Surface::torus(
                Point(0, 0, 0),
                Vector(0, 0, 1),
                Vector(1, 0, 0),
                radius,
                0.0625,
                {-over, Tolerance::PI + over, 0.0, Tolerance::HALF_PI}
            )
                .nurbs()
        );
        const BRep b =
            patch(
                Surface::torus(
                    Point(0, 0, 0),
                    Vector(0, 0, 1),
                    Vector(1, 0, 0),
                    radius,
                    0.0625,
                    {Tolerance::PI - over, Tolerance::TWO_PI + over, 0.0, Tolerance::HALF_PI}
                )
                    .nurbs()
            )
            .transformed(Xform::rotation_x(5, true));
        const bop_ff::Result r = bop_ff::intersect(
            a,
            0,
            b,
            0,
            0.0
        );

        MINI_CHECK(!r.same_domain);
        MINI_CHECK(r.curves.size() == 2);
        MINI_CHECK(
            worst_fit(
                a,
                0,
                b,
                0,
                r
            ) <= 1.0
        );
        MINI_CHECK(nearest_on_curves(r, Point(radius + 0.0625, 0, 0)) < 1e-6);
        MINI_CHECK(nearest_on_curves(r, Point(-radius - 0.0625, 0, 0)) < 1e-6);
    }
}

MINI_TEST("Bop FF", "Rippled Domes Start No Line") {
    const BRep a = patch(dome(0.0));
    const BRep b = patch(dome(1e-3)).transformed(Xform::rotation_z(5, true));
    const BRep c = a.transformed(Xform::translation(4, 0, 0));
    const bop_ff::Result along = bop_ff::intersect(
        a,
        0,
        b,
        0,
        0.0
    );
    const bop_ff::Result across = bop_ff::intersect(
        a,
        0,
        c,
        0,
        0.0
    );

    MINI_CHECK(!along.same_domain);
    MINI_CHECK(along.curves.empty());
    MINI_CHECK(!across.same_domain);
    MINI_CHECK(across.curves.size() == 1);
    MINI_CHECK(nearest_on_curves(across, Point(2, 0, -0.08)) < 0.05);
}

MINI_TEST("Bop FF", "Plane Across Grazing Envelope End") {
    std::vector<Point> pts;

    for (int i = 0; i <= 16; ++i) {
        const double u = 0.01 + 3.12 * i / 16.0;

        for (int j = 0; j <= 16; ++j) {
            const double v = 1.5 * j / 16.0;
            const double x = 10.0 + std::cos(u);
            const double y = std::sin(u);
            pts.push_back(
                Point(x * std::cos(v) - y * std::sin(v), x * std::sin(v) + y * std::cos(v), 0.3 * v)
            );
        }
    }

    const BRep env = patch(
        NurbsSurface::create(
            false,
            false,
            3,
            3,
            17,
            17,
            pts
        )
    );
    const double c60 = 0.5;
    const double s60 = 0.5 * std::sqrt(3.0);
    const BRep axial = patch(bilinear({
        Point(8 * c60, 8 * s60, -1),
        Point(8 * c60, 8 * s60, 1),
        Point(12 * c60, 12 * s60, -1),
        Point(12 * c60, 12 * s60, 1)
    }));
    const bop_ff::Result r = bop_ff::intersect(
        axial,
        0,
        env,
        0,
        0.0
    );

    MINI_CHECK(r.curves.size() == 1);
    MINI_CHECK(r.curves[0].tolerance < 1e-6);
    MINI_CHECK(
        worst_fit(
            axial,
            0,
            env,
            0,
            r
        ) <= 1.0
    );
}

MINI_TEST("Bop FF", "Line Along A Box Side") {
    const BRep a = face(
        1,
        1,
        {0, 1},
        {0, 1},
        {{0, 0, 0, 1}, {0, 1, 0, 1}, {1, 0, 0, 1}, {1, 1, 0, 1}}
    );
    const BRep within = skewed(1e-8);
    const BRep beyond = skewed(1e-6);
    const bop_ff::Result whole = bop_ff::intersect(
        a,
        0,
        within,
        0,
        0.0
    );
    const bop_ff::Result half = bop_ff::intersect(
        a,
        0,
        beyond,
        0,
        0.0
    );

    MINI_CHECK(whole.curves.size() == 1);
    MINI_CHECK(std::abs(length(whole) - 1.0) < 1e-9);
    MINI_CHECK(half.curves.size() == 1);
    MINI_CHECK(std::abs(length(half) - 0.5) < 1e-9);
}

MINI_TEST("Bop FF", "Section Ending On A Loose Edge That Lies In The Other Face") {
    for (double side : {-1.0, 1.0}) {
        const BRep a = wall_on_floor(5e-4, side);
        const BRep b = a.transformed(
            Xform::translation(-0.009159, -0.016017, -0.006071) *
                Xform::rotation(Vector(0.78168, -0.5549, 0.2847), 15, true)
        );
        const bop::DS ds = bop::fill(a, b, 0.0);
        const std::vector<int>& loose = ds.edges[2].blocks;

        MINI_CHECK(loose.size() == 3);
        MINI_CHECK(ds.edges[6].blocks.size() == 1);

        int cut;

        if (loose.size() == 3)
            cut = ds.blocks[loose[1]].last.vertex;
        else
            cut = 0;

        int sections = 0;
        int from_cut = 0;

        for (const bop::PaveBlock& k : ds.blocks)
            if (k.curve >= 0 && ds.curves[k.curve].face_a == 0 && ds.curves[k.curve].face_b == 2) {
                ++sections;

                if (k.first.vertex == cut || k.last.vertex == cut)
                    ++from_cut;
            }

        MINI_CHECK(sections == 1);
        MINI_CHECK(from_cut == 1);
        MINI_CHECK(
            ds.vertices[cut].point.distance(Point(0.00218408398, 0.00351964513, -0.045)) < 1e-9
        );
        MINI_CHECK(ds.vertices[cut].tolerance < 5.1e-4);
    }
}

MINI_TEST("Bop FF", "Sections Crossing Beside A Vertex They Share") {
    MINI_CHECK(corner_crossings(90, false) == 0);
    MINI_CHECK(corner_crossings(6, false) == 0);
    MINI_CHECK(corner_crossings(90, true) == 0);
    MINI_CHECK(corner_crossings(6, true) == 1);
}

MINI_TEST("Bop FF", "Vertex Of Two Crossings Reaches Its Section") {
    const double h = 0.02;
    const double nz = 0.25;
    const Point foot(-1e-4, -1e-4, h);
    const Vector along(0, 1, 0);
    const Vector rise(nz, 0, -std::sqrt(1 - nz * nz));
    BRep b = patch(
        bilinear({
            Point(-0.01, -0.01, h),
            Point(-0.01, 0.04, h),
            Point(0.04, -0.01, h),
            Point(0.04, 0.04, h)
        }),
        patch(bilinear({
            foot - along * 0.02 - rise * 0.02,
            foot - along * 0.02 + rise * 0.02,
            foot + along * 0.05 - rise * 0.02,
            foot + along * 0.05 + rise * 0.02
        }))
    );
    b = solid_of(b);
    const bop::DS ds = bop::fill(corner(1e-4, 1.2e-4, 90), b, 0.0);
    const int cut = split_vertex(ds, 0);
    int sections = 0;
    int from_cut = 0;

    for (const bop::PaveBlock& k : ds.blocks)
        if (k.curve >= 0) {
            ++sections;

            if (k.first.vertex == cut || k.last.vertex == cut)
                ++from_cut;
        }

    MINI_CHECK(sections == 4);
    MINI_CHECK(from_cut == 4);
    MINI_CHECK(ds.vertices[cut].point.distance(Point(-1e-4, -1e-4, h)) < 1e-9);
    MINI_CHECK(std::abs(ds.vertices[cut].tolerance - 4e-4) < 1e-8);
}

MINI_TEST("Bop FF", "Vertex Of Crossing Edges Reaches Their Faces' Sections") {
    for (double sine : {0.25, 0.1}) {
        const BRep box = BRep::create_box(0.1, 0.1, 0.1)
            .transformed(
                Xform::translation(-1e-4, 0, 0.02) *
                    Xform::rotation_y(-std::asin(sine)) *
                    Xform::translation(0.05, 0, -0.05)
            );
        const bop::DS ds = bop::fill(corner(1e-4, 1.2e-4, 90), box, 0.0);
        const int cut = split_vertex(ds, 0);
        int sections = 0;
        int from_cut = 0;

        for (const bop::PaveBlock& k : ds.blocks)
            if (k.curve >= 0) {
                ++sections;

                if (k.first.vertex == cut || k.last.vertex == cut)
                    ++from_cut;
            }

        MINI_CHECK(sections == 4);
        MINI_CHECK(from_cut == 4);
    }
}

MINI_TEST("Bop FF", "Branches Beside Others Are Drawn") {
    const BRep a = outer_half_ring(-Tolerance::TWO_PI);
    const BRep b = outer_half_ring(-Tolerance::PI).transformed(Xform::rotation_z(5, true));

    MINI_CHECK(
        std::abs(
            length(
                bop_ff::intersect(
                    a,
                    0,
                    b,
                    0,
                    1e-7
                )
            ) -
                0.8915929
        ) < 1e-4
    );

    for (double y : {-3e-7, -1e-7, 3e-7})
        MINI_CHECK(
            std::abs(
                turned_tubes(
                    2,
                    0,
                    y,
                    0
                ) -
                    4.600
            ) < 0.01
        );
}

MINI_TEST("Bop FF", "Walk Cut Back Onto Its Own Branch") {
    for (const std::array<double, 4>& entry :
        {
            std::array{5.0, 1e-8, 0.0, 2.2999},
            std::array{5.0, -3e-8, 0.0, 2.2999},
            std::array{6.0, 0.0, 1e-8, 2.0515},
            std::array{15.0, 0.0, -3e-8, 1.3708}
        }) {
        const double angle = entry[0];
        const double x = entry[1];
        const double z = entry[2];
        const double whole = entry[3];

        MINI_CHECK(
            std::abs(
                turned_tubes(
                    angle,
                    x,
                    0,
                    z
                ) -
                    whole
            ) < 0.01
        );
    }
}

MINI_TEST("Bop FF", "Half Rings Turned By Little") {
    for (const std::pair<double, double>& entry :
        {std::pair(83.5, 12.0), std::pair(1.995, 0.025), std::pair(1.26, 0.24)}) {
        const double radius = entry.first;
        const double tube = entry.second;

        for (double angle : {0.5, 2.0, 5.0, 20.0}) {
            size_t lines = 0;

            for (double u : {0.0, Tolerance::PI})
                for (double w : {0.0, Tolerance::PI}) {
                    const BRep a = fillet_half_ring(radius, tube, u);
                    const BRep b = fillet_half_ring(radius, tube, w)
                        .transformed(Xform::rotation_x(angle, true));
                    const bop_ff::Result r = bop_ff::intersect(
                        a,
                        0,
                        b,
                        0,
                        1e-7
                    );
                    lines += r.curves.size();

                    MINI_CHECK(
                        worst_fit(
                            a,
                            0,
                            b,
                            0,
                            r
                        ) <= 1.0
                    );
                }

            MINI_CHECK(lines == 2);
        }
    }
}

MINI_TEST("Bop FF", "Cylinders Parting At One End") {
    const BRep wall = patch(
        Surface::cylinder(
            Point(0, 0, 0),
            Vector(0, 0, 1),
            Vector(1, 0, 0),
            6.5,
            {0, Tolerance::TWO_PI, 0, 230}
        )
    );
    const BRep turned = wall.transformed(
        Xform::translation(3.5e-7, 0, 0) * Xform::rotation_y(-6.3e-7 / 230) *
            Xform::rotation_z(30, true)
    );
    const bop_ff::Result r = bop_ff::intersect(
        wall,
        0,
        turned,
        0,
        1e-7
    );

    MINI_CHECK(r.same_domain);
    MINI_CHECK(r.curves.empty());
    MINI_CHECK(r.points.empty());
}

MINI_TEST("Bop FF", "Walk Straight On Where The Surfaces Touch") {
    for (const std::pair<int, double>& entry :
        {
            std::pair(20, 0.1760),
            std::pair(30, 0.1452),
            std::pair(45, 0.1265),
            std::pair(75, 0.1193)
        }) {
        const int angle = entry.first;
        const double expected = entry.second;

        MINI_CHECK(std::abs(touching_length(angle, Vector(1, 0, 0), 0.345) - expected) < 1e-3);
    }

    for (const std::pair<int, double>& entry :
        {std::pair(3, 0.0833), std::pair(4, 0.0723), std::pair(5, 0.0657), std::pair(7, 0.0582)}) {
        const int angle = entry.first;
        const double expected = entry.second;

        MINI_CHECK(std::abs(touching_length(angle, Vector(-1, 0, 1), 0.0325) - expected) < 1e-3);
    }
}

MINI_TEST("Bop FF", "Section Ending On The First Bound It Meets") {
    const BRep tube = patch(
        Surface::torus(
            Point(0, 27, 0),
            Vector(0, 1, 0),
            Vector(1, 0, 0),
            9.5,
            0.5,
            {0, Tolerance::TWO_PI, 0, Tolerance::HALF_PI}
        )
    );

    for (double off : {5e-8, 1e-7, 2e-7, 3e-7}) {
        const bop_ff::Result r = bop_ff::intersect(
            tube,
            0,
            tube.transformed(
                Xform::translation(0, 0, off) * Xform::rotation_x(30, true) *
                    Xform::translation(0, 0, -off)
            ),
            0,
            1e-7
        );

        MINI_CHECK(r.curves.size() == 4);
        MINI_CHECK(std::abs(length(r) - 3.0855) < 2e-3);

        for (const bop_ff::Curve& c : r.curves)
            MINI_CHECK(c.tolerance < 3e-7);
    }
}

MINI_TEST("Bop FF", "Section Over Two Bounds A Hair Apart") {
    const BRep tube = patch(
        Surface::torus(
            Point(0, 0, 0),
            Vector(0, -0.5, std::sqrt(0.75)),
            Vector(1, 0, 0),
            4,
            1.5,
            {0, Tolerance::PI, -Tolerance::HALF_PI, 0}
        )
    );
    const Vector out(std::cos(5.9), std::sin(5.9), 0);

    for (double hair : {5e-8, 1e-7, 2e-7}) {
        const BRep shaft = patch(
            Surface::cylinder(
                tube.m_surfaces[0].point_at(2.5, -Tolerance::HALF_PI) - out * 6.5 -
                    Vector(0, 0, hair),
                Vector(0, 0, 1),
                Vector(out[1], -out[0], 0),
                6.5,
                {0, Tolerance::PI, 0, 4}
            )
        );
        const bop_ff::Result r = bop_ff::intersect(
            shaft,
            0,
            tube,
            0,
            1e-7
        );

        MINI_CHECK(r.curves.size() == 1);
        MINI_CHECK(r.curves[0].tolerance < 1e-6);
        MINI_CHECK(std::abs(length(r) - 3.1644267) < 1e-6);
    }
}

MINI_TEST("Bop FF", "Torus Moved By A Hair Meets Itself Along Four Circles") {
    const BRep ring = BRep::create_torus(30, 8);

    for (int degrees : {40, 90, 130, 230, 270, 310}) {
        const double angle = degrees * Tolerance::TO_RADIANS;
        const bop_ff::Result r = bop_ff::intersect(
            ring,
            0,
            ring.transformed(
                Xform::translation(1e-5 * std::cos(angle), 1e-5 * std::sin(angle), 0)
            ),
            0,
            1e-7
        );

        MINI_CHECK(std::abs(length(r) - 4 * Tolerance::PI * (30 + 8)) < 0.01);
    }
}

MINI_TEST("Bop FF", "Quadrics Swept Through The Angle Origin") {
    const BRep part = patch(
        Surface::cylinder(
            Point(0, 0, 0),
            Vector(0, 0, 1),
            Vector(1, 0, 0),
            1,
            {-1, 1, -1, 1}
        )
    );
    const BRep ball = patch(
        Surface::sphere(
            Point(1, 0.05, 0),
            Vector(0, 0, 1),
            Vector(1, 0, 0),
            0.3
        )
    );
    const BRep cone = patch(
        Surface::cone(
            Point(0, 0, 0),
            Vector(0, 0, 1),
            Vector(1, 0, 0),
            1,
            0.25 * Tolerance::PI,
            {Tolerance::PI, 3 * Tolerance::PI, -0.8, 0.8}
        )
    );
    const BRep drill = patch(
        Surface::cylinder(
            Point(0.5, 0.05, 0),
            Vector(1, 0, 0),
            Vector(0, 1, 0),
            0.2,
            {0, Tolerance::TWO_PI, 0, 1}
        )
    );

    for (const std::pair<BRep, BRep>& pair :
        {std::pair(part, ball), std::pair(cone, drill), std::pair(drill, cone)}) {
        const BRep& a = pair.first;
        const BRep& b = pair.second;
        const bop_ff::Result r = bop_ff::intersect(
            a,
            0,
            b,
            0,
            0.0
        );

        MINI_CHECK(r.curves.size() == 1);
        MINI_CHECK(
            r.curves[0].curve.nurbs().point_at_start().distance(
                r.curves[0].curve.nurbs().point_at_end()
            ) < 1e-6
        );
        MINI_CHECK(
            worst_fit(
                a,
                0,
                b,
                0,
                r
            ) <= 1.0
        );
    }
}

MINI_TEST("Bop FF", "Equal Cylinders Whose Axes Miss") {
    const double met = cylinder_crossing(5e-8, 10);
    const double missed = cylinder_crossing(2e-7, 10);
    const double wider = cylinder_crossing(0, 10 + 1e-7);

    MINI_CHECK(met >= 0);
    MINI_CHECK(met < 1e-6);
    MINI_CHECK(missed > 1e-4);
    MINI_CHECK(wider > 1e-4);
}

MINI_TEST("Bop FF", "Torus Patch Grazed Past Its Crest") {
    const BRep torus = patch(
        Surface::torus(
            Point(1.73e-12, 0, 0),
            Vector(1, 0, -9e-15),
            Vector(0, 1, 0),
            177.8,
            12.7,
            {0, Tolerance::HALF_PI, 0, Tolerance::HALF_PI}
        )
    );
    const BRep plane = patch(
        Surface::plane(
            Point(12.7, 500, -250),
            Vector(1, 0, 0),
            Vector(0, 1, 0),
            {-700, -300, 50, 450}
        )
    );
    const bop_ff::Result r = bop_ff::intersect(
        torus,
        0,
        plane,
        0,
        1e-7
    );

    MINI_CHECK(!r.same_domain);
    MINI_CHECK(r.curves.size() == 1);
    MINI_CHECK(r.curves[0].curve.kind() == Curve::Kind::Circle);
    MINI_CHECK(r.curves.size() == 1);
    MINI_CHECK(r.curves[0].curve.radius() > 177.8 + 6e-6);
    MINI_CHECK(
        worst_fit(
            torus,
            0,
            plane,
            0,
            r
        ) <= 1.0
    );

    for (const std::pair<double, double>& radii :
        std::vector<std::pair<double, double>>{{10, 2.5}, {25.4, 5.08}, {177.8, 12.7}}) {
        const double major = radii.first;
        const double minor = radii.second;
        const BRep tube = patch(
            Surface::torus(
                Point(0, 0, 0),
                Vector(0, 0, 1),
                Vector(1, 0, 0),
                major,
                minor,
                {0, Tolerance::TWO_PI, 0, Tolerance::HALF_PI}
            )
                .nurbs()
        );
        const BRep cap = patch(
            Surface::plane(
                Point(0, 0, minor),
                Vector(0, 0, 1),
                Vector(1, 0, 0),
                {-2 * major, 2 * major, -2 * major, 2 * major}
            )
                .nurbs()
        );
        const bop_ff::Result fitted = bop_ff::intersect(
            tube,
            0,
            cap,
            0,
            1e-7
        );

        MINI_CHECK(!fitted.same_domain);
        MINI_CHECK(fitted.curves.empty());
    }
}

/// Whether the nearest point of a surface to p lies in its domain.
bool in_domain(const Surface& s, const Point& p) {
    const std::pair<double, double> uv = s.closest_parameters(p);
    const std::pair<double, double> u = s.domain(0);
    const std::pair<double, double> v = s.domain(1);

    if (uv.first > u.second || uv.first < u.first)
        return false;

    if (s.period(1) <= 0 && uv.second < v.first)
        return false;

    return Curve::wrapped(uv.second, v.first, s.period(1)) <= v.second;
}

/// The length of the sections of two surfaces where samples lie in both their domains.
double length_inside(const Surface& a, const Surface& b) {
    double sum = 0.0;

    for (const intersection_analytic::Section& s :
        intersection_analytic::surface_surface(a, b, 1e-7).curves) {
        const int n = 60000;
        const std::pair<double, double> domain_t = s.curve.domain();
        const double t0 = domain_t.first;
        const double t1 = domain_t.second;

        for (int k = 0; k < n; ++k) {
            const Point p = s.curve.point_at(t0 + (t1 - t0) * (k + 0.5) / n);

            if (!in_domain(a, p) || !in_domain(b, p))
                continue;

            const Point from = s.curve.point_at(t0 + (t1 - t0) * k / n);
            sum += from.distance(s.curve.point_at(t0 + (t1 - t0) * (k + 1) / n));
        }
    }

    return sum;
}

MINI_TEST("Bop FF", "Sections Lie Where Dense Samples Are In Both Boxes") {
    const Point o(0.1, -0.2, 0.05);
    const Vector z(0.1, 0.2, 1);
    const Vector x(1, 0, 0);
    const std::vector<Surface> rounds = {
        Surface::cylinder(
            o,
            z,
            x,
            1,
            {0.4, 2.9, -0.7, 0.9}
        ),
        Surface::cone(
            o,
            z,
            x,
            1,
            0.4,
            {0.4, 5.1, -0.9, 0.8}
        ),
        Surface::sphere(
            o,
            z,
            x,
            1,
            {0.4, 4.2, -0.8, 1.1}
        ),
        Surface::torus(
            o,
            z,
            x,
            1,
            0.3,
            {0.4, 5.5, -1, 2.5}
        )
    };

    for (const Surface& round : rounds)
        for (int i = 0; i < 16; ++i) {
            const double tilt = 0.21 * i;
            const Surface plane = Surface::plane(
                Point(0.1, 0.2, 0.7 * std::sin(1.7 * i)),
                Vector(std::sin(tilt), 0.3, std::cos(tilt)),
                Vector(0, 1, 0.1),
                {-1.5, 0.8, -1.2, 1.4}
            );
            const bop_ff::Result r = bop_ff::intersect(
                patch(round),
                0,
                patch(plane),
                0,
                0.0
            );

            MINI_CHECK(std::abs(length(r) - length_inside(round, plane)) < 3e-3);
            MINI_CHECK(
                worst_fit(
                    patch(round),
                    0,
                    patch(plane),
                    0,
                    r
                ) <= 1.0
            );
        }

    const BRep drum = patch(
        Surface::cylinder(
            Point(0, 0, 0),
            Vector(0, 0, 1),
            Vector(0, 1, 0),
            1,
            {0, Tolerance::TWO_PI, 0, 2}
        )
    );

    for (double depth : {1e-3, 1e-5, 1e-6, -1e-6, -1e-3}) {
        const bop_ff::Result r = bop_ff::intersect(
            drum,
            0,
            patch(
                Surface::plane(
                    Point(0, 0, 3 - depth),
                    Vector(1, 0.2, std::hypot(1.0, 0.2)),
                    Vector(0, 1, 0),
                    {-3, 3, -3, 3}
                )
            ),
            0,
            0.0
        );

        MINI_CHECK(r.curves.empty() == (depth <= 0));
        MINI_CHECK(r.curves.size() <= 1);

        const double half = std::acos(1 - std::max(depth, 0.0));

        MINI_CHECK(std::abs(length(r) - 2 * half - half * half * half / 3) < 2e-5);
    }
}

MINI_TEST("Bop FF", "Parabolas And Hyperbolas Leave And Enter A Box Along Any Axis") {
    const Surface cone = Surface::cone(
        Point(0, 0, 0),
        Vector(0, 0, 1),
        Vector(1, 0, 0),
        1,
        Tolerance::PI / 4,
        {0.1, 6.2, -1.3, 6}
    );
    int parabolas = 0;
    int hyperbolas = 0;

    for (const std::pair<Vector, Vector>& entry :
        {
            std::pair{Vector(-1, 0, -1), Vector(0, 1, 0)},
            {Vector(1, 1, 0), Vector(1, -1, 0)},
            {Vector(1, 1, 1), Vector(1, 0, -1)},
            {Vector(0, 1, 0), Vector(1, 0, 1)}
        }) {
        const Vector& z = entry.first;
        const Vector& x = entry.second;

        for (const std::array<double, 4>& box :
            {
                std::array{-3.0, 3.0, -2.0, 3.0},
                {-3.0, 3.0, 0.4, 1.1},
                {0.3, 1.2, -3.0, 3.0},
                {-1.2, -0.3, -3.0, -0.4}
            }) {
            const Surface plane = Surface::plane(
                Point(0.2, 0.3, 0.1),
                z,
                x,
                box
            );

            for (const intersection_analytic::Section& s :
                intersection_analytic::surface_surface(cone, plane, 1e-7).curves) {
                if (s.curve.kind() == Curve::Kind::Parabola)
                    ++parabolas;
                else if (s.curve.kind() > Curve::Kind::Parabola)
                    ++hyperbolas;
            }

            const bop_ff::Result r = bop_ff::intersect(
                patch(cone),
                0,
                patch(plane),
                0,
                0.0
            );

            MINI_CHECK(std::abs(length(r) - length_inside(cone, plane)) < 3e-3);
            MINI_CHECK(
                worst_fit(
                    patch(cone),
                    0,
                    patch(plane),
                    0,
                    r
                ) <= 1.0
            );
        }
    }

    MINI_CHECK(parabolas > 0);
    MINI_CHECK(hyperbolas > 0);
}

MINI_TEST("Bop FF", "Short Pieces At Both Ends Of A Hyperbola") {
    const Surface band = Surface::cone(
        Point(0, 0, 0),
        Vector(0, 0, 1),
        Vector(0, 1, 0),
        43,
        0.66,
        {0, Tolerance::TWO_PI, 0, 2.46}
    );

    for (const Surface& other :
        {
            Surface::plane(
                Point(1e-3, 0, 0),
                Vector(1, 0, 0),
                Vector(0, 1, 0),
                {-60, 60, -60, 60}
            ),
            band.transformed(Xform::translation(2e-3, 0, 0) * Xform::rotation_z(1))
        }) {
        const bop_ff::Result r = bop_ff::intersect(
            patch(band),
            0,
            patch(other),
            0,
            0.0
        );

        MINI_CHECK(!r.same_domain);
        MINI_CHECK(r.curves.size() == 2);
        MINI_CHECK(std::abs(length(r) - 2 * 2.46) < 1e-3);
        MINI_CHECK(
            worst_fit(
                patch(band),
                0,
                patch(other),
                0,
                r
            ) <= 1.0
        );
    }
}

/// A random number between two limits.
double number(std::mt19937& random, double lo, double hi) {
    return lo + (hi - lo) * random() / 4294967295.0;
}

/// A random height field over the unit square, creased where a knot is as multiple as the degree.
NurbsSurface height_field(std::mt19937& random) {
    const int degree = 1 + random() % 3;
    const int multiple = 1 + random() % degree;
    std::vector<double> knots(degree, 0.0);

    for (double inner : {0.3, 0.6})
        knots.insert(knots.end(), multiple, inner);

    knots.insert(knots.end(), degree, 1.0);
    std::vector<double> at;

    for (size_t i = 0; i + degree <= knots.size(); ++i)
        at.push_back(std::accumulate(knots.begin() + i, knots.begin() + i + degree, 0.0) / degree);

    std::vector<std::array<double, 4>> cvs;

    for (double x : at)
        for (double y : at)
            cvs.push_back({x, y, number(random, -0.2, 0.2), 1.0});

    return face(
        degree,
        degree,
        knots,
        knots,
        cvs
    )
        .m_surfaces[0]
        .nurbs();
}

MINI_TEST("Bop FF", "Patches Clear Of Each Other And Patches That Cross") {
    std::mt19937 random(5);

    for (int i = 0; i < 40; ++i) {
        const NurbsSurface low = height_field(random);
        const NurbsSurface high = height_field(random);
        double most = -1e300;

        for (int j = 0; j <= 120; ++j)
            for (int k = 0; k <= 120; ++k)
                most = std::max(
                    most,
                    low.point_at(j / 120.0, k / 120.0)[2] - high.point_at(j / 120.0, k / 120.0)[2]
                );

        for (double gap : {0.002, -0.03}) {
            const BRep a = patch(low);
            const BRep b = patch(high.transformed(Xform::translation(0, 0, most + gap)));
            const bop_ff::Result r = bop_ff::intersect(
                a,
                0,
                b,
                0,
                0.0
            );

            MINI_CHECK(r.points.empty());
            MINI_CHECK(!r.same_domain);
            MINI_CHECK(r.curves.empty() == (gap > 0));
            MINI_CHECK(
                worst_fit(
                    a,
                    0,
                    b,
                    0,
                    r
                ) <= 1.0
            );
        }
    }

    const Point o(0.1, -0.2, 0.05);
    const Vector z(0.1, 0.2, 1);
    const Vector x(1, 0, 0);
    const Curve arc = Curve::ellipse(
        Point(1, 0, 0),
        Vector(1, 0, 0),
        Vector(0, 0, 1),
        0.5,
        0.3,
        0.2,
        2.6
    );

    for (const Surface& s :
        {
            Surface::plane(
                o,
                z,
                x,
                {-1, 1, -1, 1}
            ),
            Surface::cylinder(
                o,
                z,
                x,
                1,
                {0.4, 2.9, -0.7, 0.9}
            ),
            Surface::cone(
                o,
                z,
                x,
                1,
                0.4,
                {0.4, 5.1, -0.9, 0.8}
            ),
            Surface::sphere(
                o,
                z,
                x,
                1,
                {0.4, 4.2, -0.8, 1.1}
            ),
            Surface::torus(
                o,
                z,
                x,
                1,
                0.3,
                {0.4, 5.5, -1, 2.5}
            ),
            Surface::extrusion(
                arc,
                Vector(0, 1, 0),
                0,
                1
            ),
            Surface::revolution(
                Point(0, 0, 0),
                Vector(0, 0, 1),
                arc,
                0.3,
                5.0
            )
        }) {
        const BRep whole = patch(s);

        for (int i = 0; i < 8; ++i) {
            const double u = number(random, s.domain(0).first, s.domain(0).second);
            const double v = number(random, s.domain(1).first, s.domain(1).second);
            const double turn = number(random, 0, 3);
            const Vector n = s.normal_at(u, v);
            Vector axis(0, 1, 0);

            if (std::abs(n[0]) < 0.9)
                axis = Vector(1, 0, 0);

            const Vector e = axis.cross(n).normalized();
            const Vector t = e * std::cos(turn) + n.cross(e) * std::sin(turn);
            const Point p = s.point_at(u, v);

            for (double lift : {0.0, 0.06}) {
                const Point q = p + n * lift;
                const BRep small = patch(bilinear({
                    q - t * 0.05 - n * 0.05,
                    q - t * 0.05 + n * 0.05,
                    q + t * 0.05 - n * 0.05,
                    q + t * 0.05 + n * 0.05
                }));
                const bop_ff::Result r = bop_ff::intersect(
                    whole,
                    0,
                    small,
                    0,
                    0.0
                );

                if (lift > 0)
                    MINI_CHECK(r.curves.empty());
                else
                    MINI_CHECK(nearest_on_curves(r, p) < 1e-7);
            }
        }
    }
}

MINI_TEST("Bop FF", "A Contact Inside A Common Block Makes No Vertex") {
    std::vector<Point> points;

    for (int i = 0; i < 10; ++i) {
        double weave = 9.4e-4;

        if (i / 2 % 2)
            weave = -9.4e-4;

        points.push_back({2.5 * (i / 2), 0, weave - 1.5e-4 - 5 * (i % 2)});
    }

    BRep sheet = patch(bilinear({{0, 0, 0}, {0, 5, 0}, {10, 0, 0}, {10, 5, 0}}));
    BRep wall = patch(
        NurbsSurface::create(
            false,
            false,
            4,
            1,
            5,
            2,
            points
        )
    );

    for (BRep* b : {&sheet, &wall}) {
        b->m_edges[0].tolerance = 1e-4;
        *b = solid_of(*b);
    }

    for (const bop::DS& ds : {bop::fill(sheet, wall, 0.0), bop::fill(wall, sheet, 0.0)}) {
        const std::vector<int>& rim = ds.edges[0].blocks;
        const std::vector<int>& top = ds.edges[4].blocks;

        MINI_CHECK(ds.ef_vertices.empty());
        MINI_CHECK(rim.size() == 3);
        MINI_CHECK(top.size() == 3);
        MINI_CHECK(ds.commons.size() == 1);
        MINI_CHECK(ds.blocks[rim[1]].common == 0);
        MINI_CHECK(ds.blocks[top[1]].common == 0);
    }
}

MINI_TEST("Bop FF", "Spheres Cut Beside Their Poles") {
    const BRep a = BRep::create_sphere(12.5);

    for (const Vector& step : {Vector(1e-5, 0, 0), Vector(0, 1e-5, 0), Vector(6e-6, 8e-6, 0)}) {
        const BRep b = a.transformed(Xform::translation(step[0], step[1], step[2]));
        const bop_ff::Result r = bop_ff::intersect(
            a,
            0,
            b,
            0,
            0.0
        );
        double worst = 0.0;

        for (const bop_ff::Curve& c : r.curves)
            for (double s = 0.5; s > 1e-9; s *= 0.7)
                for (double t :
                    {
                        c.curve.domain().first +
                            s * (c.curve.domain().second - c.curve.domain().first),
                        c.curve.domain().second -
                            s * (c.curve.domain().second - c.curve.domain().first)
                    }) {
                    const Point p = c.curve.point_at(t);
                    const Point ua = c.pcurve_a.point_at(t);
                    const Point ub = c.pcurve_b.point_at(t);
                    worst = std::max({
                        worst,
                        p.distance(a.m_surfaces[0].point_at(ua[0], ua[1])),
                        p.distance(b.m_surfaces[0].point_at(ub[0], ub[1]))
                    });
                }

        MINI_CHECK(std::abs(length(r) - 25 * Tolerance::PI) < 1e-4);
        MINI_CHECK(worst < 1e-7);
    }
}

MINI_TEST("Bop FF", "A Point Held At A Bound Beside The End Of The Section") {
    const std::vector<Point> cvs = {
        Point(-2.5, -7.599342076785, 9.4),
        Point(-2.5, -7.599342076785, 8.824041346842),
        Point(-2.471727806625, -7.5134020493, 8.248083655693),
        Point(-2.415182683336, -7.34151975544, 7.689884270794),
        Point(-2.331820320233, -7.088120110021, 7.167230692092),
        Point(-2.224541908298, -6.762021970119, 6.69599443211),
        Point(-1.970001739966, -5.988286845544, 5.881465893448),
        Point(-1.822740408721, -5.540651153221, 5.538174975253),
        Point(-1.659411165377, -5.044173236694, 5.271415413324),
        Point(-1.484973857596, -4.513929727582, 5.090471018798),
        Point(-1.304987079112, -3.966817287983, 5),
        Point(-1.125, -3.419703934553, 5)
    };
    NurbsCurve arc(
        3,
        false,
        7,
        12
    );

    for (int i = 0; i < 12; ++i)
        arc.set_cv(i, cvs[i]);

    for (int k = 0; k < 17; ++k) {
        double knot = 0.0;

        if (k >= 11)
            knot = 1.570796326795;
        else if (k >= 6)
            knot = 0.785398163397;

        arc.set_nurbsknot(k, knot);
    }

    const BRep ball = patch(
        Surface::sphere(
            Point(-4.8, -4.8, 4.99999994),
            Vector(0, 0, 1),
            Vector(1, 0, 0),
            4.8
        )
    );
    const BRep turned = patch(
        Surface::revolution(
            Point(0, 0, 9.4),
            Vector(0, 0, -1),
            Curve(arc),
            -7.3686565325154794,
            -5.8333614896995245
        )
    );

    for (const bop_ff::Result& r :
        {
            bop_ff::intersect(
                ball,
                0,
                turned,
                0,
                0.0
            ),
            bop_ff::intersect(
                turned,
                0,
                ball,
                0,
                0.0
            )
        }) {
        MINI_CHECK(r.curves.size() == 2);

        for (const bop_ff::Curve& c : r.curves)
            MINI_CHECK(c.tolerance < 1e-7);
    }
}

MINI_TEST("Bop FF", "Needles Turned About A Line Through Their Seams") {
    const double h = 6.0355339;
    const Curve arc = Curve::circle(
        Point(7, 0, 5),
        Vector(-7, 0, 1).normalized(),
        Vector(1, 0, 7).normalized(),
        std::sqrt(50.0),
        0.0,
        std::atan2(0.8, -0.6)
    );
    const BRep a = patch(Surface::revolution(Point(0, 0, 0), Vector(0, 0, 1), arc));
    const BRep b = a.transformed(
        Xform::translation(0, 0, h) * Xform::rotation_x(30, true) * Xform::translation(0, 0, -h)
    );
    const Point corner(7 - std::sqrt(50 - (h - 5) * (h - 5)), 0, h);

    for (const bop_ff::Result& r :
        {
            bop_ff::intersect(
                a,
                0,
                b,
                0,
                0.0
            ),
            bop_ff::intersect(
                b,
                0,
                a,
                0,
                0.0
            )
        }) {
        int ends = 0;
        double worst = 0.0;

        for (const bop_ff::Curve& c : r.curves) {
            worst = std::max(worst, c.tolerance);

            for (double t : {c.curve.domain().first, c.curve.domain().second})
                if (c.curve.point_at(t).distance(corner) < 1e-4)
                    ++ends;
        }

        MINI_CHECK(r.curves.size() == 7);
        MINI_CHECK(ends == 2);
        MINI_CHECK(worst < 1e-7);
    }
}

/// The loose half circle beside the straight side of a cylinder.
NurbsCurve loose_bite() {
    const Curve bite = Curve::circle(
        Point(-3.469, -0.1844, 0.25),
        Vector(-1, 0, 0),
        Vector(0, 0, 1),
        0.04776,
        0,
        Tolerance::PI
    );

    return bite.nurbs();
}

/// Half a cylinder whose straight side runs along a loose half circle for a stretch.
BRep bitten_cylinder() {
    const Surface cyl = Surface::cylinder(
        Point(-3.781, 0, 0.25),
        Vector(1, 0, 0),
        Vector(0, 1, 0),
        0.1875,
        {0, Tolerance::PI, 0, 0.625}
    );
    const std::array<Point, 6> uv = {
        Point(0, 0, 0),
        Point(Tolerance::PI, 0, 0),
        Point(Tolerance::PI, 0.26424, 0),
        Point(Tolerance::PI, 0.35976, 0),
        Point(Tolerance::PI, 0.625, 0),
        Point(0, 0.625, 0)
    };
    BRep b;
    const int surface = b.add_surface(cyl);

    for (const Point& corner : uv)
        b.add_vertex(cyl.point_at(corner[0], corner[1]));

    std::vector<int> wire;

    for (int i = 0; i < 6; ++i) {
        const int j = (i + 1) % 6;

        if (i != 2) {
            const int curve = b.add_curve_3d(iso_side(cyl.nurbs(), uv[i], uv[j]));
            wire.push_back(b.add_edge(
                curve,
                i,
                j,
                0.0
            ));
            lay(b, surface, {{wire[i], uv[i], uv[j]}});
            continue;
        }

        const NurbsCurve world = loose_bite();
        NurbsCurve bulge = NurbsCurve::create(
            false,
            2,
            {uv[i], Point(Tolerance::PI - 0.52, 0.312, 0), uv[j]}
        );
        bulge.set_domain(world.domain_start(), world.domain_end());
        wire.push_back(b.add_edge(
            b.add_curve_3d(world),
            i,
            j,
            0.014
        ));
        b.add_pcurve(wire[i], surface, b.add_curve_2d(bulge));
    }

    b.add_face(surface, {{b.add_wire(forward(wire)), BRepOrientation::Forward}});

    return solid_of(b);
}

MINI_TEST("Bop FF", "Interior Pave Is Not Kept At A Split Section End Past Its Reach") {
    BRep a = patch(
        Surface::cone(
            Point(-3.469, 0.515, 0.25),
            Vector(0, -1, 0),
            Vector(-1, 0, 0),
            0.0547472,
            0.0099484,
            {Tolerance::PI, 3 * Tolerance::PI, 0.69287, 1.03339}
        )
    );
    a = solid_of(a);
    const BRep b = bitten_cylinder();
    const bop::DS ds = bop::fill(a, b.transformed(Xform::rotation_z(5, true)), 1e-7);
    double max_vtol = 0.0;

    for (const bop::Vertex& vt : ds.vertices)
        max_vtol = std::max(max_vtol, vt.tolerance);

    MINI_CHECK(ds.curves.size() == 2);
    MINI_CHECK(ds.curves[0].paves.size() == 3);
    MINI_CHECK(ds.curves[1].paves.size() == 2);
    MINI_CHECK(max_vtol < 0.015);
}

MINI_TEST("Bop FF", "Symmetric Step Over Saddle Retries Off Perpendicular Branch") {
    const BRep t0 = patch(
        Surface::torus(
            Point(0, 0, 0),
            Vector(0, -1, 0),
            Vector(-1, 0, 0),
            6.25,
            0.5,
            {-Tolerance::PI, Tolerance::PI, 0, Tolerance::HALF_PI}
        )
    );
    const BRep t1 = t0.transformed(
        Xform::translation(-3e-8, 23.6, 0) * Xform::rotation_z(5.0, true) *
            Xform::translation(0, -23.6, 0)
    );
    const bop_ff::Result rt = bop_ff::intersect(
        t0,
        0,
        t1,
        0,
        1e-7
    );
    int south_neg = 0;
    int south_pos = 0;

    for (const bop_ff::Curve& c : rt.curves)
        for (double t : {c.curve.domain().first, c.curve.domain().second}) {
            if (c.curve.point_at(t).distance(Point(1.05223, -0.5, -6.16079)) < 1e-4)
                ++south_neg;

            if (c.curve.point_at(t).distance(Point(1.05223, -0.5, 6.16079)) < 1e-4)
                ++south_pos;
        }

    MINI_CHECK(rt.curves.size() == 4);
    MINI_CHECK(south_neg == 1);
    MINI_CHECK(south_pos == 1);

    const BRep a = patch(
        Surface::torus(
            Point(0, 205.2789, 0),
            Vector(0, -1, 0),
            Vector(0, 0, -1),
            56.75,
            0.5,
            {0, Tolerance::PI, 0, Tolerance::PI}
        )
    );
    const BRep b = patch(
        Surface::torus(
            Point(0, 205.2789, 0),
            Vector(0, -1, 0),
            Vector(0, 0, -1),
            56.75,
            0.5,
            {Tolerance::PI, Tolerance::TWO_PI, 0, Tolerance::HALF_PI}
        )
    )
        .transformed(
            Xform::translation(4.9999997e-8, 212.2789, 0) *
                Xform::rotation_z(5.0, true) *
                Xform::translation(-4.9999997e-8, -212.2789, 0)
        );
    const bop_ff::Result r = bop_ff::intersect(
        a,
        0,
        b,
        0,
        1e-7
    );
    int north = 0;

    for (const bop_ff::Curve& c : r.curves)
        for (double t : {c.curve.domain().first, c.curve.domain().second})
            if (c.curve.point_at(t).distance(Point(0.305627, 205.2789, 57.249184)) < 1e-4)
                ++north;

    MINI_CHECK(north == 1);
}

/// The sheet z = y^2 g(x), g linear from g0 to g1.
BRep opening_sheet(double g0, double g1) {
    return solid_of(patch(
        NurbsSurface::create(
            false,
            false,
            1,
            2,
            2,
            3,
            {{0, 0, 0}, {0, 2.5, 0}, {0, 5, 25 * g0}, {10, 0, 0}, {10, 2.5, 0}, {10, 5, 25 * g1}}
        )
    ));
}

/// The two ends of a pave block.
std::array<Point, 2> block_ends(const bop::DS& ds, int block) {
    const int first = ds.real(ds.blocks[block].first.vertex);
    const int last = ds.real(ds.blocks[block].last.vertex);

    return {ds.vertices[first].point, ds.vertices[last].point};
}

MINI_TEST("Bop FF", "A Section That Ends Inside A Rim Both Sheets Share Cuts It") {
    const BRep a = opening_sheet(0.1, 0.3);
    const BRep b = opening_sheet(0.3, 0.1);
    const bop::DS ds = bop::fill(a, b, 0.0);
    const std::vector<int>& rim_a = ds.edges[0].blocks;
    const std::vector<int>& rim_b = ds.edges[4].blocks;
    const std::vector<int>& piece = ds.faces[0].sc_blocks;

    MINI_CHECK(rim_a.size() == 2);
    MINI_CHECK(rim_b.size() == 2);
    MINI_CHECK(ds.blocks[rim_a[0]].common >= 0);
    MINI_CHECK(ds.blocks[rim_a[1]].common >= 0);
    MINI_CHECK(piece.size() == 1);
    MINI_CHECK(ds.faces[1].sc_blocks == piece);

    for (int k : piece) {
        const std::array<Point, 2> ends = block_ends(ds, k);
        const double onward = ends[0].distance(Point(5, 0, 0)) + ends[1].distance(Point(5, 5, 5));
        const double backward = ends[1].distance(Point(5, 0, 0)) + ends[0].distance(Point(5, 5, 5));

        MINI_CHECK(std::min(onward, backward) < 1e-6);
    }
}

MINI_TEST(
    "Bop FF",
    "A Section Along A Crest Keeps Its Piece To The Corner Whichever Way It Is Turned"
) {
    const BRep cove = solid_of(patch(
        Surface::cylinder(
            Point(-131.3299561565, 0, 137.45012512981),
            Vector(0, 1, 0),
            Vector(0.21859165775292608, 0, -0.97581642082967),
            137.60797857412,
            {5.235988279406582, 6.283185307179586, -9.53, 9.53}
        )
    ));

    for (double turn : {5.0, -5.0}) {
        const BRep dome = solid_of(
            patch(
                Surface::cylinder(
                    Point(0.0001916174731917, 0, -5.238346375478),
                    Vector(0, 1, 0),
                    Vector(-1.8860294485824176e-06, 0, 0.9999999999982214),
                    101.59834637565,
                    {0.0, 1.4879427829132097, -19.05, 19.05}
                )
            )
                .transformed(Xform::rotation_z(turn, true))
        );
        const bop::DS ds = bop::fill(cove, dome, 0.0);
        int corner = 0;

        for (const std::vector<int>* blocks : {&ds.faces[1].sc_blocks, &ds.faces[1].in_blocks})
            for (int k : *blocks)
                for (const bop::Pave& p : {ds.blocks[k].first, ds.blocks[k].last})
                    if (ds.vertices[ds.real(p.vertex)].point.distance(Point(0, 0, 96.36)) < 1e-6)
                        ++corner;

        MINI_CHECK(ds.faces[1].sc_blocks.size() + ds.faces[1].in_blocks.size() == 2);
        MINI_CHECK(corner == 1);
    }
}

/// The surface z = sign (x - 5) (0.002 + y^2) / 2 over [4, 6] x [-1, 1].
NurbsSurface opening_twist(double sign) {
    const std::array<double, 2> halves = {-0.5, 0.5};
    const std::array<double, 3> bends = {1.0, -1.0, 1.0};
    std::vector<Point> points;

    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 3; ++j) {
            const double z = sign * halves[i] * (0.002 + bends[j]);
            points.push_back(Point(4.0 + 2.0 * i, -1.0 + j, z));
        }

    return NurbsSurface::create(
        false,
        false,
        1,
        2,
        2,
        3,
        points
    );
}

/// A twist without its part right of x = 4.5 below y = 0, held loosely along that notch.
BRep notched_sheet(double sign) {
    const NurbsSurface s = opening_twist(sign);
    const std::array<Point, 6> uv = {
        Point(0, 0, 0),
        Point(0.25, 0, 0),
        Point(0.25, 0.5, 0),
        Point(1, 0.5, 0),
        Point(1, 1, 0),
        Point(0, 1, 0)
    };
    BRep b;
    const int surface = b.add_surface(s);

    for (int i = 0; i < 6; ++i) {
        const Point p = s.point_at(uv[i][0], uv[i][1]);

        if (i == 2 || i == 3)
            b.add_vertex(Point(p[0], p[1], 0.0), 0.0011);
        else
            b.add_vertex(p);
    }

    std::vector<int> edges;

    for (int i = 0; i < 6; ++i) {
        const int j = (i + 1) % 6;

        if (i == 2)
            edges.push_back(add_line(b, {i, j, 0.0011}));
        else
            edges.push_back(b.add_edge(
                b.add_curve_3d(iso_side(s, uv[i], uv[j])),
                i,
                j,
                0.0
            ));

        lay(b, surface, {{edges[i], uv[i], uv[j]}});
    }

    b.add_face(surface, {{b.add_wire(forward(edges)), BRepOrientation::Forward}});

    return solid_of(b);
}

MINI_TEST("Bop FF", "A Section That Crosses A Bound Both Sheets Share Is Cut There") {
    const BRep a = notched_sheet(1.0);
    const BRep b = notched_sheet(-1.0);
    const bop::DS ds = bop::fill(a, b, 0.0);
    const std::vector<int>& shared_a = ds.edges[2].blocks;
    const std::vector<int>& shared_b = ds.edges[8].blocks;
    const std::vector<int>& piece = ds.faces[0].sc_blocks;

    MINI_CHECK(shared_a.size() == 2);
    MINI_CHECK(shared_b.size() == 2);
    MINI_CHECK(ds.blocks[shared_a[0]].common >= 0);
    MINI_CHECK(ds.blocks[shared_a[1]].common >= 0);
    MINI_CHECK(piece.size() == 1);
    MINI_CHECK(ds.faces[1].sc_blocks == piece);

    for (int k : piece) {
        const std::array<Point, 2> ends = block_ends(ds, k);
        const double onward = ends[0].distance(Point(5, 0, 0)) + ends[1].distance(Point(5, 1, 0));
        const double backward = ends[1].distance(Point(5, 0, 0)) + ends[0].distance(Point(5, 1, 0));

        MINI_CHECK(std::min(onward, backward) < 1e-6);
    }
}

MINI_TEST("Bop FF", "Helical Thread Flanks And Curved Fillets Crossing At Five Degrees") {
    std::vector<Point> up;
    std::vector<Point> down;

    for (int i = 0; i < 2; ++i)
        for (int j = 0; j <= 128; ++j) {
            const double ang = 0.25 * Tolerance::PI * j;
            const double r = 13.0 + 2.0 * i;
            up.push_back(Point(r * std::cos(ang), r * std::sin(ang), 0.08 * j + 0.04 * i));
            down.push_back(Point(r * std::cos(ang), r * std::sin(ang), 0.08 * j + 0.04 * (1 - i)));
        }

    const BRep flank_a = patch(
        NurbsSurface::create(
            false,
            false,
            1,
            3,
            2,
            129,
            up
        )
    );
    const BRep flank_b = patch(
        NurbsSurface::create(
            false,
            false,
            1,
            3,
            2,
            129,
            down
        )
    )
        .transformed(Xform::rotation_z(5, true));
    const bop_ff::Result helix = bop_ff::intersect(
        flank_a,
        0,
        flank_b,
        0,
        0.0
    );

    MINI_CHECK(!helix.alike);
    MINI_CHECK(helix.curves.size() == 1);
    MINI_CHECK(
        worst_fit(
            flank_a,
            0,
            flank_b,
            0,
            helix
        ) <= 1.0
    );

    const std::vector<std::array<double, 4>> cvs_a = {
        {0.0, -14.01707838328, 12.7, 1.0},
        {0.298874488404, -13.99342909782, 12.7, 1.0},
        {0.597748976808, -13.97781047494, 12.7, 1.0},
        {0.896623465211, -13.97, 12.7, 1.0},
        {1.195497953615, -13.97, 12.7, 1.0},
        {0.0, -18.44814282226, 12.7, 0.753600282528},
        {0.303409861111, -18.57975322187, 12.7, 0.742335460281},
        {0.604073850805, -18.72376357476, 12.7, 0.730846069114},
        {0.901613143339, -18.88037986934, 12.7, 0.719112285099},
        {1.195497953615, -19.05, 12.7, 0.707106781187},
        {0.0, -19.05, 17.09, 1.0},
        {0.298874488404, -19.05, 17.2625, 1.0},
        {0.597748976808, -19.05, 17.435, 1.0},
        {0.896623465211, -19.05, 17.6075, 1.0},
        {1.195497953615, -19.05, 17.78, 1.0}
    };
    std::vector<std::array<double, 4>> cvs_b;

    for (int i = 0; i < 3; ++i)
        for (int j = 4; j >= 0; --j) {
            std::array<double, 4> q = cvs_a[i * 5 + j];
            q[0] = -q[0];
            cvs_b.push_back(q);
        }

    const BRep fillet_a = face(
        2,
        4,
        {0, 0, 1, 1},
        {0, 0, 0, 0, 1, 1, 1, 1},
        cvs_a
    );
    const BRep fillet_b = face(
        2,
        4,
        {0, 0, 1, 1},
        {0, 0, 0, 0, 1, 1, 1, 1},
        cvs_b
    )
        .transformed(Xform::rotation_z(5, true));
    const bop_ff::Result cross = bop_ff::intersect(
        fillet_a,
        0,
        fillet_b,
        0,
        0.0
    );

    MINI_CHECK(!cross.alike);
    MINI_CHECK(!cross.curves.empty());
    MINI_CHECK(
        worst_fit(
            fillet_a,
            0,
            fillet_b,
            0,
            cross
        ) <= 1.0
    );
}

/// The sheet z = 4e-5 sign (x - 50) y / 5 over [0, 100] x [0, 5].
BRep twisted_sheet(double sign) {
    return solid_of(
        patch(bilinear({{0, 0, 0}, {0, 5, -2e-3 * sign}, {100, 0, 0}, {100, 5, 2e-3 * sign}}))
    );
}

MINI_TEST("Bop FF", "A Crease Section Ending On A Shared Rim Does Not Cut It") {
    const bop::DS ds = bop::fill(twisted_sheet(1.0), twisted_sheet(-1.0), 1e-7);

    MINI_CHECK(ds.edges[0].blocks.size() == 1);
    MINI_CHECK(ds.edges[4].blocks.size() == 1);
    MINI_CHECK(ds.faces[0].sc_blocks.empty());
}

MINI_TEST("Bop FF", "Multi Span Extruded Spline Seeds Narrow Lobe") {
    std::vector<Point> wall_pts;
    std::vector<Point> arch_pts;

    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 99; ++j) {
            const double x = 0.2 * j;
            double y;

            if (j == 32 || j == 33)
                y = 0.3;
            else
                y = -0.2;

            wall_pts.push_back(Point(x, y, 4.0 * i));
        }

    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            arch_pts.push_back(Point(10.0 * j, 0.05 * i * (2 - i), 2.0 * i));

    const BRep wall = patch(
        NurbsSurface::create(
            false,
            false,
            1,
            3,
            2,
            99,
            wall_pts
        )
    );
    const BRep arch = patch(
        NurbsSurface::create(
            false,
            false,
            2,
            2,
            3,
            3,
            arch_pts
        )
    );
    const bop_ff::Result r = bop_ff::intersect(
        wall,
        0,
        arch,
        0,
        1e-7
    );

    MINI_CHECK(r.curves.size() == 2);
    MINI_CHECK(
        worst_fit(
            wall,
            0,
            arch,
            0,
            r
        ) <= 1.0
    );
}

MINI_TEST("Bop FF", "Recognized Nurbs Cylinders Keep Unbroken Ellipse Arc") {
    const BRep a = patch(
        Surface::cylinder(
            Point(15, -10, 0),
            Vector(0, 1, 0),
            Vector(1, 0, -0.25).normalized(),
            1.5,
            {-1.2, 0.0, 0.0, 20.0}
        )
            .nurbs()
    );
    const BRep b = a.transformed(Xform::rotation_z(5.0, true));
    const bop_ff::Result r = bop_ff::intersect(
        a,
        0,
        b,
        0,
        1e-7
    );

    MINI_CHECK(r.curves.size() == 1);
}

MINI_TEST("Bop FF", "A Crease Section Along A Shared Circular Bound Does Not Cut It") {
    const double cx = 11.8786796564404;
    const double s = 1.5 / std::sqrt(2.0);
    const double x0 = 14.0 - s;
    const Point p0(cx, 0, -1.5);
    const Point p1(cx, 0, 1.5);
    const Point q0(x0, 0, 0);
    const Point q1(x0, s, 0);
    const Point q2(cx, 2.0 * s, 0);
    const Point q3(cx, 0, 0);
    const BRep ball = brep_sweep::revolve(
        brep_sweep::face({
            Curve::circle(
                Point(cx, 0, 0),
                Vector(0, 0, -1),
                Vector(1, 0, 0),
                1.5,
                0.0,
                Tolerance::PI
            ),
            Curve::line(p1, p0)
        }),
        Point(cx, 0, 0),
        Vector(0, 0, 1),
        Tolerance::TWO_PI
    );
    const std::vector<Curve> outline =
        {Curve::line(q0, q1), Curve::line(q1, q2), Curve::line(q2, q3), Curve::line(q3, q0)};
    const BRep cone = brep_sweep::revolve(
        brep_sweep::face(outline),
        Point(13, 0, 0),
        Vector(-1, 0, 0),
        Tolerance::TWO_PI
    );
    const BRep nose = bop::apply(
        ball,
        cone,
        bop::Operation::Union,
        1e-7
    );
    const Xform turn = Xform::translation(0, -5e-8, 5e-8) * Xform::rotation_x(30, true) *
        Xform::translation(0, 5e-8, -5e-8);
    const bop::DS ds = bop::fill(nose, nose.transformed(turn), 1e-7);
    int spurious = 0;

    for (const bop::Section& c : ds.curves)
        if (c.paves.size() > 3)
            ++spurious;

    MINI_CHECK(!ds.curves.empty());
    MINI_CHECK(spurious == 0);
}

MINI_TEST("Bop FF", "Flat Spline Turned Is Still A Plane") {
    std::vector<Point> pts;

    for (const Point& foot : {Point(-2.906, -6.366, 0), Point(-1.6, -5.783, 0)})
        for (double z : {83.672, 81.836, 40.0, -1.836, -3.672})
            pts.push_back(foot + Vector(0, 0, z));

    const NurbsSurface wall = NurbsSurface::create(
        false,
        false,
        1,
        2,
        2,
        5,
        pts
    );
    const BRep a = patch(wall);

    for (int angle = 5; angle < 90; angle += 5) {
        const Xform spin = Xform::translation(0, 0, 40) * Xform::rotation_x(angle, true) *
            Xform::translation(0, 0, -40);
        const BRep b = a.transformed(spin);
        const bop_ff::Result r = bop_ff::intersect(
            a,
            0,
            b,
            0,
            1e-7
        );
        const double fit = worst_fit(
            a,
            0,
            b,
            0,
            r
        );

        MINI_CHECK(b.m_surfaces[0].nurbs().is_planar(nullptr, 1e-7));
        MINI_CHECK(!r.same_domain);
        MINI_CHECK(r.curves.size() == 1);
        MINI_CHECK(fit <= 1.0);
    }
}

MINI_TEST("Bop FF", "A Section That Dips Out Of A Face Before Its Corner Ends Where It Leaves") {
    const std::array<std::array<double, 4>, 3> cases{
        {{2.4, 0.22, 0.2375, 1.8}, {2.3, 0.39, 0.26, 1.7}, {2.3, 0.28, 0.23, 1.7}}
    };

    for (const std::array<double, 4>& row : cases) {
        const double l = row[0];
        const double dip = row[1];
        const double k = row[2];
        const double c = row[3];
        const double r = l - dip;
        std::vector<Point> wall;

        for (int i = 0; i < 4; ++i)
            for (double z : {-15.0, 15.0}) {
                double cubic;

                if (i == 3)
                    cubic = l * l * l;
                else
                    cubic = 0.0;

                const double y = k *
                    (cubic - (c + r + l) * i * (i - 1) / 6 * l * l +
                    (c * r + c * l + r * l) * i * l / 3 - c * r * l);
                wall.push_back(Point(i * l / 3, y, z));
            }

        const NurbsSurface wall_srf = NurbsSurface::create(
            false,
            false,
            3,
            1,
            4,
            2,
            wall
        );
        const NurbsSurface floor_srf = bilinear({{0, 0, 0}, {0, 30, 1}, {l, 0, 0}, {l, 30, -1}});
        const BRep a = patch(wall_srf);
        const BRep b = patch(floor_srf);
        const bop_ff::Result found = bop_ff::intersect(
            a,
            0,
            b,
            0,
            1e-7
        );

        MINI_CHECK(found.curves.size() == 1);
        MINI_CHECK(found.curves[0].tolerance < 1e-6);
        MINI_CHECK(nearest_on_curves(found, Point(r, 0, 0)) < 1e-6);
        MINI_CHECK(nearest_on_curves(found, Point(l, 0, 0)) > 0.9 * dip);
    }
}

MINI_TEST("Bop FF", "High Degree Multi Turn Thread Flank Runout") {
    std::vector<Point> pts;

    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 173; ++j) {
            const double ang = (16.0 * Tolerance::PI * j) / 172.0;
            const double r = 36.5 + 5.0 * i;
            const double end = std::max(0, j - 150);
            pts.push_back(
                Point(r * std::cos(ang), r * std::sin(ang), 0.32 * j + 4.0 * i - 0.02 * end * end)
            );
        }

    const BRep a = patch(
        NurbsSurface::create(
            false,
            false,
            1,
            3,
            2,
            173,
            pts
        )
    );
    const BRep b = a.transformed(Xform::rotation_z(-5.0, true));
    const bop_ff::Result r = bop_ff::intersect(
        a,
        0,
        b,
        0,
        1e-7
    );

    MINI_CHECK(!r.alike);
    MINI_CHECK(!r.curves.empty());
    MINI_CHECK(
        worst_fit(
            a,
            0,
            b,
            0,
            r
        ) <= 1.0
    );
}

MINI_TEST("Bop FF", "Walk Along Waves Of High Degree With Refused Steps") {
    std::vector<Point> waves;

    for (int i = 0; i < 6; ++i) {
        for (int j = 0; j < 24; ++j) {
            waves.push_back(Point(i, 0.5 * j, 0.4 * std::sin(0.9 * j) * std::cos(0.5 * i)));
        }
    }

    const NurbsSurface wavy = NurbsSurface::create(
        false,
        false,
        2,
        10,
        6,
        24,
        waves
    );
    const NurbsSurface level = NurbsSurface::create(
        false,
        false,
        1,
        1,
        2,
        2,
        {{-1, -1, 0.01}, {-1, 13, 0.02}, {6, -1, 0.02}, {6, 13, 0.01}}
    );
    const BRep a = patch(wavy);
    const BRep b = patch(level);
    const BRep above = patch(level.transformed(Xform::translation(0.0, 0.0, 0.5)));
    const bop_ff::Result found = bop_ff::intersect(
        a,
        0,
        b,
        0,
        1e-7
    );
    const bop_ff::Result missed = bop_ff::intersect(
        a,
        0,
        above,
        0,
        1e-7
    );
    const double fit = worst_fit(
        a,
        0,
        b,
        0,
        found
    );

    MINI_CHECK(!found.same_domain);
    MINI_CHECK(!found.unwalked);
    MINI_CHECK(found.curves.size() > 2);
    MINI_CHECK(fit <= 1.0);
    MINI_CHECK(!missed.same_domain);
    MINI_CHECK(missed.curves.empty());
    MINI_CHECK(missed.points.empty());
}

/// Two lines 0.1 apart across a trough 30 wide are both drawn despite 1/20 walk-step proximity.
MINI_TEST("Bop FF", "Two Branches Nearer Than The Walk Steps Tell Are Both Drawn") {
    std::vector<Point> trough_pts;
    std::vector<Point> sheet_pts;

    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            double height = 225.0;

            if (j == 1) {
                height = -225.0;
            }

            trough_pts.push_back(Point(15.0 * i, 15.0 * (j - 1), 0.1 * (height - 0.0025)));
            sheet_pts.push_back(Point(15.0 * i, 15.0 * (j - 1), 0.0));
        }
    }

    const BRep trough = patch(
        NurbsSurface::create(
            false,
            false,
            2,
            2,
            3,
            3,
            trough_pts
        )
    );
    const BRep sheet = patch(
        NurbsSurface::create(
            false,
            false,
            2,
            2,
            3,
            3,
            sheet_pts
        )
    );
    const bop_ff::Result r = bop_ff::intersect(
        trough,
        0,
        sheet,
        0,
        1e-7
    );

    MINI_CHECK(r.curves.size() == 2);
    MINI_CHECK(!r.unwalked);
    MINI_CHECK(nearest_on_curves(r, Point(15, 0.05, 0)) <= 1e-6);
    MINI_CHECK(nearest_on_curves(r, Point(15, -0.05, 0)) <= 1e-6);
}

/// A sheet z = slope * x * y over y in [0, 2], a solid of one face.
static BRep shared_rim_sheet(double slope) {
    const std::vector<Point> points = {
        Point(-10, 0, 0),
        Point(-10, 2, -20 * slope),
        Point(10, 0, 0),
        Point(10, 2, 20 * slope)
    };
    BRep b = patch(
        NurbsSurface::create(
            false,
            false,
            1,
            1,
            2,
            2,
            points
        )
    );
    const int shell = b.add_shell({{0, BRepOrientation::Forward}});
    b.add_solid({{shell, BRepOrientation::Forward}});

    return b;
}

/// Two sheets that cross along x = 0 cut the rim they share where the section begins.
MINI_TEST("Bop FF", "A Section That Begins On A Shared Bound Cuts It") {
    const bop::DS ds = bop::fill(shared_rim_sheet(4e-5), shared_rim_sheet(-4e-5), 1e-7);

    MINI_CHECK(ds.edges[0].blocks.size() == 2);
    MINI_CHECK(ds.edges[4].blocks.size() == 2);
    MINI_CHECK(ds.faces[0].sc_blocks.size() == 1);
    MINI_CHECK(ds.faces[1].sc_blocks.size() == 1);
}

/// A thread flank lifted off itself is told apart in far less time than a turned one is crossed.
MINI_TEST("Bop FF", "Lifted Thread Flanks Of Many Spans Are Told Apart") {
    std::vector<Point> points;

    for (int i = 0; i < 2; ++i) {
        for (int j = 0; j < 173; ++j) {
            const double angle = 16.0 * Tolerance::PI * j / 172.0;
            const double radius = 36.5 + 5.0 * i;
            const double height = 0.32 * j + 4.0 * i;
            points.push_back(Point(radius * std::cos(angle), radius * std::sin(angle), height));
        }
    }

    const BRep flank = patch(
        NurbsSurface::create(
            false,
            false,
            1,
            3,
            2,
            173,
            points
        )
    );
    const BRep lifted = flank.transformed(Xform::translation(0, 0, 0.08));
    const BRep turned = flank.transformed(Xform::rotation_z(5, true));

    const std::clock_t start = std::clock();
    const bop_ff::Result crossed = bop_ff::intersect(
        flank,
        0,
        turned,
        0,
        1e-7
    );
    const std::clock_t middle = std::clock();
    const bop_ff::Result parted = bop_ff::intersect(
        flank,
        0,
        lifted,
        0,
        1e-7
    );
    const std::clock_t end = std::clock();

    MINI_CHECK(!crossed.curves.empty());
    MINI_CHECK(parted.curves.empty());
    MINI_CHECK(parted.points.empty());
    MINI_CHECK(!parted.alike);
    MINI_CHECK(!parted.same_domain);
    MINI_CHECK(2 * (end - middle) < middle - start);
}

/// Coaxial rims rotated and shifted within tolerance are pruned without spurious section cuts.
MINI_TEST("Bop FF", "Coaxial Rims Shifted Within Fuzzy Tolerance Prune Parallel Bound Cuts") {
    const BRep a = BRep::create_cylinder(150.0, 40.0);
    const Xform move = Xform::translation(0.0, 0.0, 8e-7) * Xform::rotation_z(5.0, true);
    const BRep b = a.transformed(move);
    const std::clock_t start = std::clock();
    const bop::DS ds = bop::fill(a, b, 1.2e-6);
    const double elapsed_ms = 1000.0 * (std::clock() - start) / CLOCKS_PER_SEC;

    MINI_CHECK(elapsed_ms < 200.0);
    for (const bop::Section& sec : ds.curves) {
        for (const bop::Pave& p : sec.paves)
            MINI_CHECK(!ds.vertices[ds.real(p.vertex)].joint);
    }
}

/// Multi-span dome with a degenerate pole grazing an analytic plane returns one touch quickly.
MINI_TEST("Bop FF", "One-Sided Multi-Span Dome Pole Grazing Analytic Plane") {
    const BRep dome_face = pole_dome();
    const BRep floor_box = BRep::create_box(20.0, 20.0, 2.0)
        .transformed(Xform::translation(0.0, 0.0, -1.0));
    const int floor_face = face_near(floor_box, Point(0.0, 0.0, 0.0));

    const std::clock_t start = std::clock();
    const bop_ff::Result r = bop_ff::intersect(
        dome_face,
        0,
        floor_box,
        floor_face,
        3e-7
    );
    const double elapsed_ms = 1000.0 * (std::clock() - start) / CLOCKS_PER_SEC;

    MINI_CHECK(!r.same_domain);
    MINI_CHECK(!r.alike);
    MINI_CHECK(r.curves.empty());
    MINI_CHECK(r.points.size() == 1);
    MINI_CHECK(r.points[0].point.distance(Point(0.0, 0.0, 0.0)) < 5e-3);
    MINI_CHECK(elapsed_ms < 250.0);
}

/// Seeds crowded in the flat pole of a dome never make it one surface with the plane it leaves.
MINI_TEST("Bop FF", "Turned Dome Pole Is Never One Surface With The Plane") {
    const BRep dome_face = pole_dome();
    const BRep floor_box = BRep::create_box(20.0, 20.0, 2.0)
        .transformed(Xform::translation(0.0, 0.0, -1.0));
    const int floor_face = face_near(floor_box, Point(0.0, 0.0, 0.0));

    for (double tolerance : {3e-7, 1e-6, 3e-6})
        for (int degrees = 0; degrees < 10; ++degrees) {
            const bop_ff::Result r = bop_ff::intersect(
                dome_face.transformed(Xform::rotation_z(degrees, true)),
                0,
                floor_box,
                floor_face,
                tolerance
            );

            MINI_CHECK(!r.same_domain);
            MINI_CHECK(!r.alike);
            MINI_CHECK(r.curves.empty());
            MINI_CHECK(r.points.size() == 1);
            MINI_CHECK(r.points[0].point.distance(Point(0.0, 0.0, 0.0)) < 2e-2);
        }
}

/// A sheet folded back over a plane still shares the leg that lies on it.
MINI_TEST("Bop FF", "Folded Sheet Shares The Leg On A Plane") {
    std::vector<Point> points;

    for (double y : {-4.0, 4.0}) {
        for (int i = 0; i <= 10; ++i)
            points.push_back(Point(i, y, 0.0));

        points.push_back(Point(12.0, y, 0.0));
        points.push_back(Point(13.0, y, 2.0));
        points.push_back(Point(12.0, y, 4.0));

        for (int i = 10; i >= 0; --i)
            points.push_back(Point(i, y, 4.0));
    }

    const BRep sheet = patch(
        NurbsSurface::create(
            false,
            false,
            1,
            3,
            2,
            25,
            points
        )
    );
    const BRep block = BRep::create_box(6.0, 6.0, 2.0)
        .transformed(Xform::translation(3.5, 0.0, -1.0));
    const int top = face_near(block, Point(3.5, 0.0, 0.0));

    for (double tolerance : {1e-7, 3e-6}) {
        const bop_ff::Result r = bop_ff::intersect(
            sheet,
            0,
            block,
            top,
            tolerance
        );

        MINI_CHECK(r.same_domain);
    }
}

/// A ridge that barely cuts a sheet leaves an oval at each ripple, none run into the next.
MINI_TEST("Bop FF", "Ovals Along A Rippled Ridge Are Drawn One By One") {
    const Xform hair = Xform::translation(8.7e-8, 4.4e-8, -2.2e-8);
    const std::vector<std::array<double, 2>> feet = {{3e-6, 0.5}, {1e-5, 0.5}, {1e-5, 0.05}};

    for (double wave : {0.0, 0.5})
        for (const std::array<double, 2>& foot : feet) {
            const std::array<BRep, 2> pair = rippled_ridge(wave, foot[0], foot[1]);
            const double expected = oval_length(pair, foot[1]);

            for (const Xform& pose : poses())
                for (const Xform& move : {Xform::identity(), hair}) {
                    const BRep ridge = pair[0].transformed(pose);
                    const BRep sheet = pair[1].transformed(pose * move);
                    const bop_ff::Result r = bop_ff::intersect(
                        ridge,
                        0,
                        sheet,
                        0,
                        3e-7
                    );

                    const double fit = worst_fit(
                        ridge,
                        0,
                        sheet,
                        0,
                        r
                    );
                    int ovals = 0;

                    for (const bop_ff::Curve& curve : r.curves)
                        ovals += curve.closed;

                    MINI_CHECK(ovals == 5);
                    MINI_CHECK(std::abs(length(r) - expected) < 0.01 * expected);
                    MINI_CHECK(fit <= 1.0);
                }
        }
}

/// Faces of many spans moved by 1e-7 against each other are crossed without circling.
MINI_TEST("Bop FF", "Multi Span Ridge Moved By 1e-7 Is Crossed In Time") {
    const std::array<BRep, 2> pair = rippled_ridge(0.5, 1e-5, 0.05);
    const Xform hair = Xform::translation(8.7e-8, 4.4e-8, -2.2e-8);

    for (const Xform& pose : poses()) {
        const BRep ridge = pair[0].transformed(pose);
        const BRep sheet = pair[1].transformed(pose * hair);
        const std::clock_t start = std::clock();
        const bop_ff::Result r = bop_ff::intersect(
            ridge,
            0,
            sheet,
            0,
            3e-7
        );
        const double elapsed_ms = 1000.0 * (std::clock() - start) / CLOCKS_PER_SEC;

        MINI_CHECK(r.curves.size() == 5);
        MINI_CHECK(elapsed_ms < 250.0);
    }
}

/// A section that leaves a face over a bound it nearly runs along ends where it leaves.
MINI_TEST("Bop FF", "A Section Leaving Over A Bound At A Narrow Angle Is Kept") {
    for (double bend : {0.0, 2e-4})
        for (double climb : {1e-3, 3e-3, 6e-3, 9e-3, 2e-2}) {
            const double inside = std::min(6.0, climb / std::max(bend, 1e-9));

            for (double slope : {0.1, 1e-3})
                for (const Xform& pose : poses()) {
                    const bop_ff::Result r = crossed_along(
                        {1.0, climb, bend},
                        {-6, 4},
                        slope,
                        pose
                    );

                    MINI_CHECK(r.curves.size() == 1);
                    MINI_CHECK(std::abs(length(r) - inside) < 5e-3);
                }
        }
}

/// A section that bulges out over a bound and comes back is two, none along the bound.
MINI_TEST("Bop FF", "A Section Bulging Out Over A Bound Is Cut In Two") {
    const std::vector<std::array<double, 2>> bulges = {{1e-4, 0.1}, {2e-3, 0.1}, {2e-3, 1e-3}};

    for (const std::array<double, 2>& bulge : bulges)
        for (double ratio : {2.0, 6.0})
            for (const Xform& pose : poses()) {
                const double under = bulge[0];
                const bop_ff::Result r = crossed_along(
                    {1.0 + under * (ratio - 1.0), 0.0, -under * ratio / 25},
                    {-5, 5},
                    bulge[1],
                    pose
                );
                const double expected = 10 * (1 - std::sqrt(1 - 1 / ratio));

                MINI_CHECK(r.curves.size() == 2);
                MINI_CHECK(std::abs(length(r) - expected) < 0.01 * expected);
            }
}

/// Build a curved strip over [-10, 10] by [y0, y1] tilted by slope along x.
static BRep shallow_bridge_strip(double y0, double y1, double slope) {

    std::vector<Point> points;

    for (int i = 0; i <= 6; ++i) {
        const double x = -10.0 + 20.0 * i / 6.0;
        const double z = 0.02 * x * x + slope * x;
        points.push_back(Point(x, y0, z));
        points.push_back(Point(x, y1, z));
    }

    return patch(
        NurbsSurface::create(
            false,
            false,
            3,
            1,
            7,
            2,
            points
        )
    );
}

/// A shallow crossing across a band narrower than one walk step is a section, not a bound edge.
MINI_TEST("Bop FF", "Shallow Bridge Across A Narrow Band Is Never A Bound Restriction") {
    const BRep band_base = shallow_bridge_strip(0.0, 0.08, 0.0);
    const BRep wide_base = shallow_bridge_strip(-2.0, 2.0, 5e-4);

    for (double scale : {0.25, 1.0, 8.0})
        for (int angle : {0, 30, 135}) {
            const Xform pose = Xform::translation(3.0 * scale, -2.0 * scale, 1.5 * scale) *
                Xform::rotation_x(25.0, true) *
                Xform::rotation_z(angle, true) *
                Xform::scale_xyz(scale, scale, scale);
            const BRep band = band_base.transformed(pose);
            const BRep wide = wide_base.transformed(pose);
            const std::array<const BRep*, 2> pair = {&band, &wide};

            for (int swap = 0; swap < 2; ++swap) {
                const BRep& first = *pair[swap];
                const BRep& second = *pair[1 - swap];
                const bop_ff::Result r = bop_ff::intersect(
                    first,
                    0,
                    second,
                    0,
                    1e-7 * scale
                );

                MINI_CHECK(!r.same_domain);
                MINI_CHECK(!r.alike);
                MINI_CHECK(!r.unwalked);
                MINI_CHECK(r.curves.size() == 1);
                MINI_CHECK(std::abs(length(r) - 0.08 * scale) < 1e-5 * scale);
                MINI_CHECK(
                    worst_fit(
                        first,
                        0,
                        second,
                        0,
                        r
                    ) <= 1.0
                );
            }
        }
}

/// A crossing too short to tell from a touch, beside a bound, is taken for that bound.
MINI_TEST("Bop FF", "Shallow Crossing Of A Hairline Band Is No Section") {
    const BRep wide_base = shallow_bridge_strip(-2.0, 2.0, 5e-4);

    for (double width : {2e-6, 1e-5, 5e-5})
        for (int angle : {0, 30, 135}) {
            const Xform pose = Xform::translation(3.0, -2.0, 1.5) *
                Xform::rotation_x(25.0, true) *
                Xform::rotation_z(angle, true);
            const BRep band = shallow_bridge_strip(0.0, width, 0.0).transformed(pose);
            const BRep wide = wide_base.transformed(pose);
            const std::array<const BRep*, 2> pair = {&band, &wide};

            for (int swap = 0; swap < 2; ++swap) {
                const bop_ff::Result r = bop_ff::intersect(
                    *pair[swap],
                    0,
                    *pair[1 - swap],
                    0,
                    1e-7
                );

                MINI_CHECK(r.curves.empty());
            }
        }
}

/// A section along a bound that doubles back is walked round its folds, not across them.
MINI_TEST("Bop FF", "A Section Along A Folded Bound Is Followed Round The Folds") {
    const BRep sheet = sum_patch(
        {-1, 12, -3, 3},
        1,
        {0, 0},
        {0, 0}
    );

    for (double fold : {0.8, 1.2, 2.0})
        for (double slope : {2e-3, 1e-2, 0.1, 0.5}) {
            const NurbsSurface folded = folded_sheet(fold, slope);
            const double expected = bound_length(folded);

            for (const Xform& pose : poses()) {
                const bop_ff::Result r = bop_ff::intersect(
                    patch(folded).transformed(pose),
                    0,
                    sheet.transformed(pose),
                    0,
                    3e-7
                );

                MINI_CHECK(r.curves.size() == 1);
                MINI_CHECK(r.curves[0].tolerance < 1e-6);
                MINI_CHECK(std::abs(length(r) - expected) < 1e-3 * expected);
            }
        }
}

/// The side of a solid over a curve closed by its chord.
static BRep walled(const NurbsCurve& top) {
    return brep_sweep::extrude(
        brep_sweep::face({Curve(top), Curve::line(top.point_at_end(), top.point_at_start())}),
        Vector(0, 0, 3)
    );
}

/// Two long walls a few tolerances apart meet at the noise of their curves, not in sections.
MINI_TEST("Bop FF", "Walls A Hair Apart Are Not Crossed Ruling By Ruling") {
    for (double size : {60.0, 80.0}) {
        NurbsCurve top = NurbsCurve::create(
            false,
            3,
            {
                Point(5 * size, 0, 0),
                Point(5 * size, 6 * size, 0),
                Point(-5 * size, 6 * size, 0),
                Point(-5 * size, 0, 0)
            }
        );
        top.set_domain(0, 1);
        const BRep whole = walled(top);
        top.transform(Xform::translation(0, -4e-7, 1));

        for (int k = -2; k <= 2; ++k)
            top.insert_nurbsknot(0.3 + 5e-4 * k, 1);

        top.set_cv(4, top.get_cv(4) + Vector(0, 0.06 * size, 0));
        top.trim(0.05, 0.95);
        const BRep bar = walled(top);

        for (double tol : {1e-7, 3e-7})
            for (int i = 0; i < bar.face_count(); ++i)
                for (int j = 0; j < whole.face_count(); ++j) {
                    const bop_ff::Result r = bop_ff::intersect(
                        bar,
                        i,
                        whole,
                        j,
                        tol
                    );

                    MINI_CHECK(r.curves.size() <= 3);
                }
    }
}

/// A section that keeps just inside two bounds is walked to its end, not lost where it nears one.
MINI_TEST("Bop FF", "A Section A Hair Inside Two Bounds Is Drawn Whole") {
    for (double size : {1.0, 3.0})
        for (double gap : {8e-8, 2e-7})
            for (double lap : {5e-7, 5e-6}) {
                const double tilt = 2.4e-6;
                std::vector<double> foot;
                std::vector<double> over;

                for (int i = 0; i < 6; ++i) {
                    foot.push_back(0.02 * i * (i - 1) * size);
                    over.push_back(foot.back() + gap * (1 - i / 5.0));
                }

                const BRep a = sum_patch(
                    {0, size, -1, 0},
                    3,
                    foot,
                    {0, 0, 0}
                );
                const BRep b = sum_patch(
                    {0, size, -lap, 1},
                    3,
                    over,
                    {tilt * lap, 0.5 * tilt * (lap - 1), -tilt}
                );
                const double expected = 1.1046 * size;

                for (const Xform& pose : poses()) {
                    const bop_ff::Result r = bop_ff::intersect(
                        a.transformed(pose),
                        0,
                        b.transformed(pose),
                        0,
                        3e-7
                    );

                    MINI_CHECK(!r.unwalked);
                    MINI_CHECK(r.curves.size() == 1);
                    MINI_CHECK(std::abs(length(r) - expected) < 1e-3 * expected);
                }
            }
}
