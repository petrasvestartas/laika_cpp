#include "bop.h"
#include "brep_area.h"
#include "brep_check.h"
#include "brep_edge_frame.h"
#include "brep_fillet.h"
#include "brep_sew.h"
#include "brep_sweep.h"
#include "mini_test.h"
#include "tolerance.h"
#include "xform.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <stdexcept>

using namespace laika_cpp;
using namespace laika_cpp::mini_test;

namespace {

/// A valid solid of this volume and, where given, area, each to a relative 1e-8.
bool measures(const BRep& b, double volume, double area = 0.0) {
    return brep_check::check(b).valid() && b.is_solid() &&
        std::abs(b.volume_exact(1e-9) - volume) <= 1e-8 * volume &&
        (area == 0.0 || std::abs(brep_area::area(b) - area) <= 1e-8 * area);
}

/// The number of faces on surfaces of a kind.
int count(const BRep& b, Surface::Kind kind) {
    int n = 0;

    for (const BRepFace& f : b.m_faces)
        if (b.m_surfaces[f.surface_index].kind() == kind)
            ++n;

    return n;
}

/// Whether the fillet of these edges throws.
bool refuses(const BRep& b, const std::vector<brep_fillet::Edge>& edges) {
    try {
        brep_fillet::fillet(b, edges);
    } catch (const std::runtime_error&) {
        return true;
    }

    return false;
}

/// A box with one corner at the origin.
BRep box(double x, double y, double z) {
    return BRep::create_box(x, y, z).transformed(Xform::translation(x / 2, y / 2, z / 2));
}

/// Every edge with radius r.
std::vector<brep_fillet::Edge> every_edge(const BRep& b, double r) {
    std::vector<brep_fillet::Edge> edges;

    for (int e = 0; e < b.edge_count(); ++e)
        edges.push_back({e, r});

    return edges;
}

/// The solid with every edge rounded to r.
BRep all_edges(const BRep& b, double r) {
    return brep_fillet::fillet(b, every_edge(b, r));
}

/// Whether the point lies inside the outline that holds the pocket.
bool in_pocket(const Point& p) {
    return p[0] > 3 && p[0] < 17 && p[1] > 3 && p[1] < 17;
}

/// Whether the point lies on the floor of the pocket.
bool on_floor(const Point& p) {
    return std::abs(p[2] - 4) < 1e-9;
}

/// Whether the point lies on the rim of the pocket.
bool on_rim(const Point& p) {
    return std::abs(p[2] - 10) < 1e-9 && in_pocket(p);
}

/// Whether the point lies on the pocket's corner nearest the origin.
bool on_corner(const Point& p) {
    return std::abs(p[0] - p[1]) < 1e-7 && p[0] < 10 && in_pocket(p);
}

/// The area added at height z between the arc about height h and the ball on the post.
double added_ring(double z, double h) {
    double ball = 0.0;

    if (z < 10)
        ball = std::sqrt(100 - z * z);

    double outer = 4.0;

    if (z < h)
        outer = 6 - std::sqrt(4 - (z - h) * (z - h));

    return Tolerance::PI * (std::max(outer * outer, ball * ball) - std::max(16.0, ball * ball));
}

/// The same curve run backwards.
NurbsCurve backwards(NurbsCurve curve) {
    curve.reverse();

    return curve;
}

/// The edges in the plane z = h.
std::vector<brep_fillet::Edge> at_height(const BRep& b, double h, double r) {
    std::vector<brep_fillet::Edge> edges;

    for (int e = 0; e < b.edge_count(); ++e) {
        const Curve c = b.edge_curve(e);
        const std::pair<double, double> domain_t = c.domain();
        const double t0 = domain_t.first;
        const double t1 = domain_t.second;

        if (std::abs(c.point_at(t0)[2] - h) < 1e-9 &&
            std::abs(c.point_at(0.5 * (t0 + t1))[2] - h) < 1e-9 &&
            std::abs(c.point_at(t1)[2] - h) < 1e-9)
            edges.push_back({e, r});
    }

    return edges;
}

/// A square of half side h at height z, centred on (10, 10).
std::vector<Curve> pocket_square(double h, double z) {
    return brep_sweep::polygon({
        Point(10 - h, 10 - h, z),
        Point(10 + h, 10 - h, z),
        Point(10 + h, 10 + h, z),
        Point(10 - h, 10 + h, z)
    });
}

/// The edges whose ends and middle all satisfy where, each with radius r.
std::vector<brep_fillet::Edge> edges_where(
    const BRep& b,
    const std::function<bool(const Point&)>& where,
    double r
) {
    std::vector<brep_fillet::Edge> edges;

    for (int e = 0; e < b.edge_count(); ++e) {
        if (b.m_edges[e].degenerated || b.m_edges[e].curve_3d_index < 0)
            continue;

        const Curve c = b.edge_curve(e);
        const std::pair<double, double> dom = c.domain();

        if (where(c.point_at(dom.first)) && where(c.point_at(0.5 * (dom.first + dom.second))) &&
            where(c.point_at(dom.second)))
            edges.push_back({e, r});
    }

    return edges;
}

}

/// A round between planes is a quarter cylinder in place of the corner's square.
MINI_TEST("BRep Fillet", "Edge Between Planes") {
    const BRep cube = box(10, 10, 10);
    const int edge = brep_edge_frame::edge_at(cube, Point(10, 10, 5));
    const BRep one = brep_fillet::fillet(cube, {{edge, 2}});

    MINI_CHECK(measures(
        one,
        1000 - (4 - Tolerance::PI) * 10,
        600 - 40 + 10 * Tolerance::PI - 2 * (4 - Tolerance::PI)
    ));
    MINI_CHECK(one.face_count() == 7);
    MINI_CHECK(count(one, Surface::Kind::Cylinder) == 1);
    MINI_CHECK(refuses(cube, {{edge, 0}}));
    MINI_CHECK(refuses(cube, {{edge, 11}}));

    const BRep slab = box(10, 4, 6);
    const BRep half = brep_fillet::fillet(
        slab,
        {
            {brep_edge_frame::edge_at(slab, Point(5, 0, 6)), 2},
            {brep_edge_frame::edge_at(slab, Point(5, 4, 6)), 2}
        }
    );

    MINI_CHECK(measures(
        half,
        10 * (4 * 4 + Tolerance::TWO_PI),
        2 * (16 + Tolerance::TWO_PI) + 10 * (4 + 4 + 4 + Tolerance::TWO_PI)
    ));

    const BRep plate = box(20, 10, 2);
    const double r = 0.9999;
    const BRep strip = brep_fillet::fillet(
        plate,
        {
            {brep_edge_frame::edge_at(plate, Point(10, 10, 0)), r},
            {brep_edge_frame::edge_at(plate, Point(10, 10, 2)), r}
        }
    );

    MINI_CHECK(measures(
        strip,
        20 * (20 - 2 * (1 - Tolerance::PI / 4) * r * r),
        40 * (10 - r) + 20 * (2 - 2 * r) + 40 + 2 * (20 - 2 * (1 - Tolerance::PI / 4) * r * r) +
            20 * Tolerance::PI * r
    ));
    MINI_CHECK(strip.face_count() == 8);
}

/// The round of an inside edge fills the corner, the ball outside the solid.
MINI_TEST("BRep Fillet", "Concave Edge") {
    const std::vector<Point> section = {
        Point(0, 0, 0),
        Point(10, 0, 0),
        Point(10, 0, 3),
        Point(3, 0, 3),
        Point(3, 0, 10),
        Point(0, 0, 10)
    };
    const BRep block = brep_sweep::extrude(
        brep_sweep::face(brep_sweep::polygon(section)),
        Vector(0, 10, 0)
    );
    const BRep filled = brep_fillet::fillet(
        block,
        {{brep_edge_frame::edge_at(block, Point(3, 5, 3)), 2}}
    );

    MINI_CHECK(measures(
        filled,
        510 + 10 * (4 - Tolerance::PI),
        502 + 2 * (4 - Tolerance::PI) - 40 + 10 * Tolerance::PI
    ));
    MINI_CHECK(count(filled, Surface::Kind::Cylinder) == 1);
}

/// A rim's round is a torus, or a half ball at the cylinder's own radius.
MINI_TEST("BRep Fillet", "Rim Of A Cylinder") {
    const BRep can = BRep::create_cylinder(5, 10);
    const int rim = brep_edge_frame::edge_at(can, Point(0, 5, 10));
    const double R = 5;
    const double H = 10;
    const double r = 1;
    const BRep rounded = brep_fillet::fillet(can, {{rim, r}});

    MINI_CHECK(measures(
        rounded,
        Tolerance::PI * R * R * H -
            Tolerance::TWO_PI * ((R - r) * (1 - Tolerance::PI / 4) * r * r + r * r * r / 6),
        Tolerance::PI * (R - r) * (R - r) + Tolerance::TWO_PI * R * (H - r) +
            Tolerance::PI * R * R + Tolerance::TWO_PI * r * ((R - r) * Tolerance::HALF_PI + r)
    ));
    MINI_CHECK(count(rounded, Surface::Kind::Torus) == 1);

    const BRep dome = brep_fillet::fillet(can, {{rim, R}});

    MINI_CHECK(measures(
        dome,
        Tolerance::PI * R * R * (H - R) + Tolerance::TWO_PI * R * R * R / 3,
        Tolerance::PI * R * R + Tolerance::TWO_PI * R * (H - R) + Tolerance::TWO_PI * R * R
    ));
    MINI_CHECK(dome.face_count() == 3);
    MINI_CHECK(count(dome, Surface::Kind::Sphere) == 1);
}

/// Rounds that meet at a corner are closed by the ball that touches every face there.
MINI_TEST("BRep Fillet", "Rounds Meeting At Vertices") {
    const BRep cube = all_edges(box(10, 10, 10), 1);

    MINI_CHECK(measures(
        cube,
        512 + 384 + 24 * Tolerance::PI + 4 * Tolerance::PI / 3,
        384 + 48 * Tolerance::PI + 4 * Tolerance::PI
    ));
    MINI_CHECK(count(cube, Surface::Kind::Sphere) == 8);
    MINI_CHECK(count(cube, Surface::Kind::Cylinder) == 12);

    bop::Report report;
    const BRep notched = bop::apply(
        box(20, 20, 20),
        box(11, 11, 11).transformed(Xform::translation(10, 10, 10)),
        bop::Operation::Difference,
        0.0,
        &report
    );
    const BRep inside = brep_fillet::fillet(
        notched,
        {
            {brep_edge_frame::edge_at(notched, Point(15, 10, 10)), 3},
            {brep_edge_frame::edge_at(notched, Point(10, 15, 10)), 3},
            {brep_edge_frame::edge_at(notched, Point(10, 10, 15)), 3}
        }
    );

    MINI_CHECK(measures(inside, 8000 - 784 - 51.75 * Tolerance::PI, 2274 + 29.25 * Tolerance::PI));

    const std::array<Point, 4> base =
        {Point(10, -6, 0), Point(10, 6, 0), Point(-10, 6, 0), Point(-10, -6, 0)};
    std::vector<BRep> sheets{
        brep_sweep::face(brep_sweep::polygon({base[0], base[1], base[2], base[3]}))
    };

    for (int i = 0; i < 4; ++i)
        sheets.push_back(
            brep_sweep::face(brep_sweep::polygon({base[i], base[(i + 1) % 4], Point(0, 0, 12)}))
        );

    const BRep pyr = brep_sew::solid(sheets);
    const double pr = 1.5;
    const double ap = (35.0 - std::sqrt(61.0)) / 4.0;
    const double bp = (21.0 - 3.0 * std::sqrt(5.0)) / 4.0;
    const double xp = (5.0 * std::sqrt(5.0) - std::sqrt(61.0)) / 4.0;
    const double hp = (21.0 - 3.0 * std::sqrt(5.0)) / 2.0;
    const double vp = (2.0 / 3.0) * hp * bp * (2.0 * ap + xp);
    const double sp = 4.0 * ap * bp + 2.0 * bp * std::hypot(ap - xp, hp) +
        2.0 * (ap + xp) * std::hypot(bp, hp);
    const double mp = 2.0 * ap * std::acos(-1.0 / std::sqrt(5.0)) +
        2.0 * bp * std::acos(-5.0 / std::sqrt(61.0)) +
        2.0 * std::hypot(std::hypot(ap - xp, bp), hp) * std::acos(5.0 / std::sqrt(305.0)) +
        xp * std::acos(-0.6);

    MINI_CHECK(measures(
        all_edges(pyr, pr),
        vp + sp * pr + mp * pr * pr + 4.0 * Tolerance::PI * pr * pr * pr / 3.0,
        sp + 2.0 * mp * pr + 4.0 * Tolerance::PI * pr * pr
    ));
    MINI_CHECK(refuses(pyr, every_edge(pyr, 6.0)));

    const double flat = 0.0001;
    const BRep pent = brep_sweep::extrude(
        brep_sweep::face(
            brep_sweep::polygon({
                Point(0, 0, 0),
                Point(10, 0, 0),
                Point(10, 10 - flat, 0),
                Point(10 - flat, 10, 0),
                Point(0, 10, 0)
            })
        ),
        Vector(0, 0, 5)
    );
    const BRep swallowed = brep_fillet::fillet(
        pent,
        {
            {brep_edge_frame::edge_at(pent, Point(10, 10 - flat, 2.5)), 1.0},
            {brep_edge_frame::edge_at(pent, Point(10 - flat, 10, 2.5)), 1.0}
        }
    );

    MINI_CHECK(measures(
        swallowed,
        5.0 * (100.0 - (1.0 - Tolerance::PI / 4.0)),
        2.0 * (100.0 - (1.0 - Tolerance::PI / 4.0)) + 5.0 * (38.0 + Tolerance::HALF_PI)
    ));

    const BRep hcyl = bop::apply(
        BRep::create_cylinder(5, 10).transformed(Xform::rotation_z(-Tolerance::HALF_PI)),
        BRep::create_box(6, 12, 12).transformed(Xform::translation(3, 0, 5)),
        bop::Operation::Intersection
    );
    const double rho = 4.0;
    const double hc_h = 8.0;
    const double hc_a = rho * rho * std::acos(1.0 / rho) - std::sqrt(15.0);
    const double hc_p = 2.0 * rho * std::acos(1.0 / rho) + 2.0 * std::sqrt(15.0);
    const BRep hcyl_round = all_edges(hcyl, 1.0);

    MINI_CHECK(brep_check::check(hcyl_round).valid());
    MINI_CHECK(hcyl_round.is_solid());
    MINI_CHECK(
        std::abs(
            hcyl_round.volume_exact(1e-7) -
                (hc_h * (hc_a + hc_p + Tolerance::PI) +
                2.0 * (hc_a + 0.25 * Tolerance::PI * hc_p + Tolerance::TWO_PI / 3.0))
        ) < 1e-4
    );
}

/// Each round of a tangent chain is taken on by the next.
MINI_TEST("BRep Fillet", "Chain Of Tangent Edges") {
    BRep block = box(20, 12, 5);
    block = brep_fillet::fillet(
        block,
        {
            {brep_edge_frame::edge_at(block, Point(0, 0, 2)), 3},
            {brep_edge_frame::edge_at(block, Point(20, 0, 2)), 3},
            {brep_edge_frame::edge_at(block, Point(20, 12, 2)), 3},
            {brep_edge_frame::edge_at(block, Point(0, 12, 2)), 3}
        }
    );
    const double area = 240 - 9 * (4 - Tolerance::PI);
    const double length = 40 + 6 * Tolerance::PI;
    const double r = 1;
    const double sliver = (1 - Tolerance::PI / 4) * r * r;

    MINI_CHECK(measures(block, 5 * area));

    const std::vector<brep_fillet::Edge> rim = at_height(block, 5, r);

    MINI_CHECK(rim.size() == 8);

    const BRep rounded = brep_fillet::fillet(block, rim);
    const double in = r - r * r * r / (6 * sliver);

    MINI_CHECK(measures(
        rounded,
        5 * area - sliver * (length - Tolerance::TWO_PI * in),
        area + length * (5 - r) + (area - length * r + Tolerance::PI * r * r) +
            r * ((length - Tolerance::TWO_PI * r) * Tolerance::HALF_PI + Tolerance::TWO_PI * r)
    ));
    MINI_CHECK(count(rounded, Surface::Kind::Torus) == 4);
    MINI_CHECK(refuses(block, {rim[0]}));
}

/// A rail fitted across a jump of the wall's curvature still lies on the wall for the boolean.
MINI_TEST("BRep Fillet", "Chain Rail Across A Bend In A Wall's Parameters") {
    const double L = 30;
    const double W = 10;
    const double H = 6;
    const double r = 1;
    NurbsCurve wall(
        3,
        false,
        4,
        6
    );
    wall.m_nurbsknot = {0, 0, 0, 0.5, 0.5, 1, 1, 1};
    const Point cv[6]{
        Point(0, 0, 0),
        Point(3, 0, 0),
        Point(10, 0.6, 0),
        Point(20, -0.6, 0),
        Point(L - 3, 0, 0),
        Point(L, 0, 0)
    };

    for (int i = 0; i < 6; ++i)
        wall.set_cv(i, cv[i]);

    const BRep block = brep_sweep::extrude(
        brep_sweep::face({
            Curve(wall),
            brep_sweep::arc(Point(L, 0, 0), Point(L + W / 2, W / 2, 0), Point(L, W, 0)),
            Curve::line(Point(L, W, 0), Point(0, W, 0)),
            brep_sweep::arc(Point(0, W, 0), Point(-W / 2, W / 2, 0), Point(0, 0, 0))
        }),
        Vector(0, 0, H)
    );
    const std::vector<brep_fillet::Edge> rim = at_height(block, H, r);

    MINI_CHECK(block.is_solid());
    MINI_CHECK(rim.size() >= 4);

    const BRep rounded = brep_fillet::fillet(block, rim);
    double perimeter = 0.0;

    for (const brep_fillet::Edge& e : rim)
        perimeter += block.edge_curve(e.edge).nurbs().length();

    const double sliver = (1 - Tolerance::PI / 4) * r * r * perimeter;

    MINI_CHECK(brep_check::check(rounded).valid());
    MINI_CHECK(rounded.is_solid());
    MINI_CHECK(
        std::abs(block.volume_exact(1e-9) - rounded.volume_exact(1e-9) - sliver) < 0.1 * sliver
    );
}

MINI_TEST("BRep Fillet", "Chain Whose Contact Crosses Onto A Tangent Neighbour") {
    bop::Report report;
    const BRep frustum = brep_sweep::loft(pocket_square(3, 4), pocket_square(5.5, 10.5));
    BRep pocket = bop::apply(
        box(20, 20, 10),
        frustum,
        bop::Operation::Difference,
        0.0,
        &report
    );

    MINI_CHECK(report.failure.empty());
    MINI_CHECK(pocket.is_solid());

    pocket = brep_fillet::fillet(pocket, edges_where(pocket, on_floor, 1.0));
    pocket = brep_fillet::fillet(pocket, edges_where(pocket, on_rim, 0.5));
    const std::vector<brep_fillet::Edge> corner = edges_where(pocket, on_corner, 0.6);

    MINI_CHECK(corner.size() == 3);

    const BRep rounded = brep_fillet::fillet(pocket, corner);
    const double fill = rounded.volume_exact(1e-9) - pocket.volume_exact(1e-9);

    MINI_CHECK(brep_check::check(rounded).valid());
    MINI_CHECK(rounded.is_solid());
    MINI_CHECK(fill > 0.2);
    MINI_CHECK(fill < 0.6);
}

/// The sliver cut away is (1 - pi/4) r^2 summed along the edge.
MINI_TEST("BRep Fillet", "Radius Running Along An Edge") {
    const BRep cube = box(10, 10, 10);
    const int edge = brep_edge_frame::edge_at(cube, Point(10, 10, 5));
    const bool up = cube.edge_curve(edge).point_at(cube.edge_curve(edge).domain().first)[2] < 5;
    brep_fillet::Edge widening{edge, 2.0, 1.0};
    brep_fillet::Edge narrowing{edge, 0.0, 2.0};

    if (up) {
        widening = {edge, 1.0, 2.0};
        narrowing = {edge, 2.0, 0.0};
    }

    const BRep growing = brep_fillet::fillet(cube, {widening});

    MINI_CHECK(measures(growing, 1000 - (1 - Tolerance::PI / 4) * 70 / 3));

    const BRep vanishing = brep_fillet::fillet(cube, {narrowing});

    MINI_CHECK(measures(vanishing, 1000 - (1 - Tolerance::PI / 4) * 40 / 3));

    for (const BRepFace& f : vanishing.m_faces)
        if (vanishing.m_surfaces[f.surface_index].kind() == Surface::Kind::Nurbs)
            MINI_CHECK(vanishing.m_surfaces[f.surface_index].nurbs().cv_count(0) == 2);
}

/// A parabola or an ellipse in place of the circular section.
MINI_TEST("BRep Fillet", "Conic Section") {
    const BRep block = box(20, 10, 10);
    const BRep parabolic = brep_fillet::conic(
        block,
        brep_edge_frame::edge_at(block, Point(20, 5, 10)),
        3,
        3,
        0.5
    );

    MINI_CHECK(measures(parabolic, 2000 - 15));

    const BRep can = BRep::create_cylinder(5, 10);
    const int rim = brep_edge_frame::edge_at(can, Point(0, 5, 10));
    int top = -1;

    for (const BRepRef& f : can.edge_faces(rim))
        if (can.m_surfaces[can.m_faces[f.index].surface_index].kind() == Surface::Kind::Plane)
            top = f.index;

    const BRep elliptic = brep_fillet::conic(
        can,
        rim,
        1,
        3,
        std::sqrt(2.0) - 1,
        top
    );

    MINI_CHECK(measures(
        elliptic,
        250 * Tolerance::PI - Tolerance::TWO_PI * (4 * (3 - 3 * Tolerance::PI / 4) + 0.5)
    ));

    bool refused = false;

    try {
        brep_fillet::conic(
            block,
            brep_edge_frame::edge_at(block, Point(20, 5, 10)),
            3,
            3,
            1.0
        );
    } catch (const std::runtime_error&) {
        refused = true;
    }

    MINI_CHECK(refused);
}

/// Rounds where a post meets a pipe and a ball.
MINI_TEST("BRep Fillet", "Faces That Are Not Planes") {
    const BRep pipe = BRep::create_cylinder(6, 40).transformed(
        Xform::translation(-20, 0, 0) * Xform::rotation_y(Tolerance::HALF_PI)
    );
    const BRep tee = bop::apply(pipe, BRep::create_cylinder(3, 15), bop::Operation::Union);
    const BRep saddle = brep_fillet::fillet(
        tee,
        {{brep_edge_frame::edge_at(tee, Point(-3, 0, 6)), 1}}
    );

    MINI_CHECK(brep_check::check(saddle).valid());
    MINI_CHECK(saddle.is_solid());
    MINI_CHECK(saddle.volume_exact(1e-9) > tee.volume_exact(1e-9));
    MINI_CHECK(count(saddle, Surface::Kind::Nurbs) <= 2);

    bop::Report report;
    BRep post = BRep::create_cylinder(4, 15);
    const BRep part = bop::apply(
        BRep::create_sphere(10),
        post,
        bop::Operation::Union,
        0.0,
        &report
    );
    const BRep rounded = brep_fillet::fillet(
        part,
        {{brep_edge_frame::edge_at(part, Point(0, 4, std::sqrt(84.0))), 2}}
    );
    const double h = std::sqrt(108.0);
    const double zs = 10 * h / 12;
    double added = 0;
    const int n = 200000;

    for (int i = 0; i < n; ++i)
        added += added_ring(zs + (h - zs) * (i + 0.5) / n, h) * (h - zs) / n;

    MINI_CHECK(brep_check::check(rounded).valid());
    MINI_CHECK(std::abs(rounded.volume_exact(1e-9) - part.volume_exact(1e-9) - added) < 1e-6);
    MINI_CHECK(count(rounded, Surface::Kind::Torus) == 1);
}

/// A round is trimmed by the walls at both ends of its edge.
MINI_TEST("BRep Fillet", "Open Edge Trimmed By Side Planes") {
    const std::vector<Point> ramp_xz =
        {Point(0, 0, 0), Point(10, 0, 0), Point(10, 0, 7), Point(0, 0, 4)};
    const BRep ramp = brep_sweep::extrude(
        brep_sweep::face(brep_sweep::polygon(ramp_xz)),
        Vector(0, 10, 0)
    );
    const BRep ramp_round = brep_fillet::fillet(
        ramp,
        {{brep_edge_frame::edge_at(ramp, Point(5, 0, 5.5)), 1.0}}
    );
    const double s = std::sqrt(1.09);

    MINI_CHECK(measures(ramp_round, 550.0 - 10.0 * s * (1.0 - Tolerance::PI / 4.0)));

    const double z[4][4] = {{4, 6, 7, 5}, {6, 14, 12, 7}, {5, 13, 16, 8}, {3, 6, 8, 6}};
    std::vector<Point> pts;

    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            pts.push_back(Point(20.0 * i / 3.0, 20.0 * j / 3.0, z[i][j]));

    const NurbsSurface top_srf = NurbsSurface::create(
        false,
        false,
        3,
        3,
        4,
        4,
        pts
    );
    const std::pair<double, double> domain_u = top_srf.domain(0);
    const double u0 = domain_u.first;
    const double u1 = domain_u.second;
    const std::pair<double, double> domain_v = top_srf.domain(1);
    const double v0 = domain_v.first;
    const double v1 = domain_v.second;
    const std::array<Point, 4> corners =
        {Point(0, 0, 0), Point(20, 0, 0), Point(20, 20, 0), Point(0, 20, 0)};
    const std::array<NurbsCurve, 4> rims = {
        top_srf.iso_curve(0, v0),
        top_srf.iso_curve(1, u1),
        backwards(top_srf.iso_curve(0, v1)),
        backwards(top_srf.iso_curve(1, u0))
    };
    const std::array<Point, 4> tops = {
        top_srf.point_at(u0, v0),
        top_srf.point_at(u1, v0),
        top_srf.point_at(u1, v1),
        top_srf.point_at(u0, v1)
    };
    std::vector<BRep> dome_sheets{
        brep_sew::face(top_srf),
        brep_sweep::face(brep_sweep::polygon({corners[0], corners[3], corners[2], corners[1]}))
    };

    for (int i = 0; i < 4; ++i) {
        const int j = (i + 1) % 4;

        dome_sheets.push_back(
            brep_sweep::face({
                Curve::line(corners[i], corners[j]),
                Curve::line(corners[j], tops[j]),
                Curve(backwards(rims[i])),
                Curve::line(tops[i], corners[i])
            })
        );
    }

    const BRep dome_block = brep_sew::solid(dome_sheets);
    const BRep dome_round = brep_fillet::fillet(
        dome_block,
        {{brep_edge_frame::edge_at(dome_block, Point(10, 0, 5)), 1.0}}
    );

    MINI_CHECK(brep_check::check(dome_round).valid());
    MINI_CHECK(dome_round.is_solid());
    MINI_CHECK(dome_round.face_count() == 7);
    MINI_CHECK(std::abs(dome_round.volume_exact(1e-8) - 3149.1707131597) < 1e-5);
}

/// The foot of an obround vane on a spherical crown is one closed tangent loop.
MINI_TEST("BRep Fillet", "Closed Tangent Loop On Sloped Sphere") {
    const double R = 800.0;
    const double cz = 3.0 - std::sqrt(R * R - 100.0 * 100.0);
    const double peak = cz + R;
    const BRep section = brep_sweep::face({
        Curve::line(Point(0, 0, 0), Point(100, 0, 0)),
        Curve::line(Point(100, 0, 0), Point(100, 0, 3)),
        brep_sweep::arc(
            Point(100, 0, 3),
            Point(50, 0, cz + std::sqrt(R * R - 2500.0)),
            Point(0, 0, peak)
        ),
        Curve::line(Point(0, 0, peak), Point(0, 0, 0))
    });
    const BRep disc = brep_sweep::revolve(
        section,
        Point(0, 0, 0),
        Vector(0, 0, 1),
        Tolerance::TWO_PI
    );
    const BRep vane = brep_sweep::extrude(
        brep_sweep::face({
            Curve::line(Point(22, -2, 1), Point(88, -2, 1)),
            brep_sweep::arc(Point(88, -2, 1), Point(90, 0, 1), Point(88, 2, 1)),
            Curve::line(Point(88, 2, 1), Point(22, 2, 1)),
            brep_sweep::arc(Point(22, 2, 1), Point(20, 0, 1), Point(22, -2, 1))
        }),
        Vector(0, 0, 30)
    );
    const BRep body = bop::apply(disc, vane, bop::Operation::Union);
    std::vector<brep_fillet::Edge> foot;

    for (int e = 0; e < body.edge_count(); ++e) {
        if (body.m_edges[e].curve_3d_index < 0 || body.m_edges[e].degenerated)
            continue;

        const Curve c = body.edge_curve(e);
        const std::pair<double, double> domain_t = c.domain();
        const double t0 = domain_t.first;
        const double t1 = domain_t.second;
        const Point p = c.point_at(0.5 * (t0 + t1));
        const double along = std::clamp(p[0], 22.0, 88.0);

        if (std::abs(p.distance(Point(0, 0, cz)) - R) < 1e-6 &&
            std::abs(std::hypot(p[0] - along, p[1]) - 2.0) < 1e-6)
            foot.push_back({e, 2.0});
    }

    const BRep rounded = brep_fillet::fillet(body, foot);

    MINI_CHECK(brep_check::check(rounded).valid());
    MINI_CHECK(rounded.is_solid());
    MINI_CHECK(std::abs(rounded.volume_exact(1e-7) - 199664.87595429) < 1e-3);
}

/// A freeform periodic spline boss rim rounded across parameterized radii.
MINI_TEST("BRep Fillet", "Freeform Spline Rim Parameterized Radii") {
    const Curve loop(NurbsCurve::create(
        true,
        3,
        {
            Point(-10, -5, 0),
            Point(0, -7, 0),
            Point(10, -5, 0),
            Point(12, 4, 0),
            Point(4, 7, 0),
            Point(0, 3, 0),
            Point(-4, 7, 0),
            Point(-12, 4, 0)
        }
    ));
    const BRep boss = brep_sweep::extrude(brep_sweep::face({loop}), Vector(0, 0, 6));
    double prev_volume = boss.volume_exact(1e-8);
    const std::array<double, 2> radii{0.5, 1.0};

    for (double radius : radii) {
        const std::vector<brep_fillet::Edge> rim = at_height(boss, 6.0, radius);
        const BRep rounded = brep_fillet::fillet(boss, rim);
        const double vol = rounded.volume_exact(1e-8);

        MINI_CHECK(brep_check::check(rounded).valid());
        MINI_CHECK(rounded.is_solid());
        MINI_CHECK(vol < prev_volume);
        prev_volume = vol;
    }

    MINI_CHECK(std::abs(prev_volume - 1280.739036) < 1e-3);
}
