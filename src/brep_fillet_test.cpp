#include "bop.h"
#include "brep_area.h"
#include "brep_check.h"
#include "brep_edge_frame.h"
#include "brep_fillet.h"
#include "brep_sew.h"
#include "brep_sweep.h"
#include "mini_test.h"
#include "xform.h"
#include <cmath>
#include <functional>
#include <stdexcept>

using namespace laika_cpp;
using namespace laika_cpp::mini_test;
using brep_edge_frame::edge_at;
using brep_fillet::fillet;

namespace {

const double pi = 3.14159265358979323846;

/// A valid solid of this volume and, where given, area, each to a relative 1e-8.
bool measures(const BRep& b, double volume, double area = 0.0) {
    return brep_check::check(b).valid() && b.is_solid() && std::abs(b.volume_exact(1e-9) - volume) <= 1e-8 * volume && (area == 0.0 || std::abs(brep_area::area(b) - area) <= 1e-8 * area);
}

int count(const BRep& b, Surface::Kind kind) {
    int n = 0;
    for (const BRepFace& f : b.m_faces)
        n += b.m_surfaces[f.surface_index].kind() == kind;
    return n;
}

template <class F>
bool throws(F f) {
    try {
        f();
    } catch (const std::runtime_error&) {
        return true;
    }
    return false;
}

BRep box(double x, double y, double z) {
    return BRep::create_box(x, y, z).transformed(Xform::translation(x / 2, y / 2, z / 2));
}

BRep all_edges(const BRep& b, double r) {
    std::vector<brep_fillet::Edge> edges;
    for (int e = 0; e < b.edge_count(); ++e)
        edges.push_back({e, r});
    return fillet(b, edges);
}

/// The edges in the plane z = h.
std::vector<brep_fillet::Edge> at_height(const BRep& b, double h, double r) {
    std::vector<brep_fillet::Edge> edges;
    for (int e = 0; e < b.edge_count(); ++e) {
        const Curve c = b.edge_curve(e);
        const auto [t0, t1] = c.domain();
        if (std::abs(c.point_at(t0)[2] - h) < 1e-9 && std::abs(c.point_at(0.5 * (t0 + t1))[2] - h) < 1e-9 && std::abs(c.point_at(t1)[2] - h) < 1e-9)
            edges.push_back({e, r});
    }
    return edges;
}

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
std::vector<brep_fillet::Edge> edges_where(const BRep& b, const std::function<bool(const Point&)>& where, double r) {
    std::vector<brep_fillet::Edge> edges;

    for (int e = 0; e < b.edge_count(); ++e) {
        if (b.m_edges[e].degenerated || b.m_edges[e].curve_3d_index < 0)
            continue;

        const Curve c = b.edge_curve(e);
        const std::pair<double, double> dom = c.domain();

        if (where(c.point_at(dom.first)) && where(c.point_at(0.5 * (dom.first + dom.second))) && where(c.point_at(dom.second)))
            edges.push_back({e, r});
    }

    return edges;
}

MINI_TEST("BRep Fillet", "Edge Between Planes") {
    // A cube's edge rounded to radius 2: a quarter cylinder in place of the corner's square.
    const BRep cube = box(10, 10, 10);
    const int edge = edge_at(cube, Point(10, 10, 5));
    const BRep one = fillet(cube, {{edge, 2}});
    MINI_CHECK(measures(one, 1000 - (4 - pi) * 10, 600 - 40 + 10 * pi - 2 * (4 - pi)));
    MINI_CHECK(one.face_count() == 7 && count(one, Surface::Kind::Cylinder) == 1);
    // No radius, and a radius the faces are not wide enough for.
    MINI_CHECK(throws([&] { return fillet(cube, {{edge, 0}}); }));
    MINI_CHECK(throws([&] { return fillet(cube, {{edge, 11}}); }));
    // Two rounds that meet along the middle of a face leave none of it: a half cylinder on a slab.
    const BRep slab = box(10, 4, 6);
    const BRep half = fillet(slab, {{edge_at(slab, Point(5, 0, 6)), 2}, {edge_at(slab, Point(5, 4, 6)), 2}});
    MINI_CHECK(measures(half, 10 * (4 * 4 + 2 * pi), 2 * (16 + 2 * pi) + 10 * (4 + 4 + 4 + 2 * pi)));
    // Two rounds two ten-thousandths short of meeting leave a narrow strip between them.
    const BRep plate = box(20, 10, 2);
    const double r = 0.9999;
    const BRep strip = fillet(plate, {{edge_at(plate, Point(10, 10, 0)), r}, {edge_at(plate, Point(10, 10, 2)), r}});
    MINI_CHECK(measures(strip, 20 * (20 - 2 * (1 - pi / 4) * r * r), 40 * (10 - r) + 20 * (2 - 2 * r) + 40 + 2 * (20 - 2 * (1 - pi / 4) * r * r) + 20 * pi * r) && strip.face_count() == 8);
}

MINI_TEST("BRep Fillet", "Concave Edge") {
    // The inside edge of an L: the round fills the corner, the ball outside the solid.
    const std::vector<Point> section{Point(0, 0, 0), Point(10, 0, 0), Point(10, 0, 3), Point(3, 0, 3), Point(3, 0, 10), Point(0, 0, 10)};
    const BRep block = brep_sweep::extrude(brep_sweep::face(brep_sweep::polygon(section)), Vector(0, 10, 0));
    const BRep filled = fillet(block, {{edge_at(block, Point(3, 5, 3)), 2}});
    MINI_CHECK(measures(filled, 510 + 10 * (4 - pi), 502 + 2 * (4 - pi) - 40 + 10 * pi));
    MINI_CHECK(count(filled, Surface::Kind::Cylinder) == 1);
}

MINI_TEST("BRep Fillet", "Rim Of A Cylinder") {
    // Round a cylinder's rim: a torus; to the cylinder's own radius, a half ball.
    const BRep can = BRep::create_cylinder(5, 10);
    const int rim = edge_at(can, Point(0, 5, 10));
    const double R = 5, H = 10, r = 1;
    const BRep rounded = fillet(can, {{rim, r}});
    MINI_CHECK(measures(rounded, pi * R * R * H - 2 * pi * ((R - r) * (1 - pi / 4) * r * r + r * r * r / 6), pi * (R - r) * (R - r) + 2 * pi * R * (H - r) + pi * R * R + 2 * pi * r * ((R - r) * pi / 2 + r)));
    MINI_CHECK(count(rounded, Surface::Kind::Torus) == 1);
    const BRep dome = fillet(can, {{rim, R}});
    MINI_CHECK(measures(dome, pi * R * R * (H - R) + 2 * pi * R * R * R / 3, pi * R * R + 2 * pi * R * (H - R) + 2 * pi * R * R));
    MINI_CHECK(dome.face_count() == 3 && count(dome, Surface::Kind::Sphere) == 1);
}

MINI_TEST("BRep Fillet", "Rounds Meeting At Vertices") {
    // Every edge of a cube to radius 1: the cube of side 8 grown by a ball, an eighth of it at each corner.
    const BRep cube = all_edges(box(10, 10, 10), 1);
    MINI_CHECK(measures(cube, 512 + 384 + 24 * pi + 4 * pi / 3, 384 + 48 * pi + 4 * pi));
    MINI_CHECK(count(cube, Surface::Kind::Sphere) == 8 && count(cube, Surface::Kind::Cylinder) == 12);
    // The three inside edges of a cube with a corner cut out of it, radius 3: what is left of the cut is its far corner's box grown by the ball.
    bop::Report report;
    const BRep notched = bop::apply(box(20, 20, 20), box(11, 11, 11).transformed(Xform::translation(10, 10, 10)), bop::Operation::Difference, 0.0, &report);
    const BRep inside = fillet(notched, {{edge_at(notched, Point(15, 10, 10)), 3}, {edge_at(notched, Point(10, 15, 10)), 3}, {edge_at(notched, Point(10, 10, 15)), 3}});
    MINI_CHECK(measures(inside, 8000 - 784 - 51.75 * pi, 2274 + 29.25 * pi));
    // A corner where no one ball touches every face: a pyramid's apex over a rectangle splits into a short ridge.
    const std::array<Point, 4> base{Point(10, -6, 0), Point(10, 6, 0), Point(-10, 6, 0), Point(-10, -6, 0)};
    std::vector<BRep> sheets{brep_sweep::face(brep_sweep::polygon({base[0], base[1], base[2], base[3]}))};
    for (int i = 0; i < 4; ++i)
        sheets.push_back(brep_sweep::face(brep_sweep::polygon({base[i], base[(i + 1) % 4], Point(0, 0, 12)})));
    const BRep pyr = brep_sew::solid(sheets);
    const double pr = 1.5, ap = (35.0 - std::sqrt(61.0)) / 4.0, bp = (21.0 - 3.0 * std::sqrt(5.0)) / 4.0;
    const double xp = (5.0 * std::sqrt(5.0) - std::sqrt(61.0)) / 4.0, hp = (21.0 - 3.0 * std::sqrt(5.0)) / 2.0;
    const double vp = (2.0 / 3.0) * hp * bp * (2.0 * ap + xp);
    const double sp = 4.0 * ap * bp + 2.0 * bp * std::hypot(ap - xp, hp) + 2.0 * (ap + xp) * std::hypot(bp, hp);
    const double mp = 2.0 * ap * std::acos(-1.0 / std::sqrt(5.0)) + 2.0 * bp * std::acos(-5.0 / std::sqrt(61.0))
        + 2.0 * std::hypot(std::hypot(ap - xp, bp), hp) * std::acos(5.0 / std::sqrt(305.0)) + xp * std::acos(-0.6);
    MINI_CHECK(measures(all_edges(pyr, pr), vp + sp * pr + mp * pr * pr + 4.0 * pi * pr * pr * pr / 3.0, sp + 2.0 * mp * pr + 4.0 * pi * pr * pr));
    MINI_CHECK(throws([&] { return all_edges(pyr, 6.0); }));

    // A narrow broken-edge flat swallowed by two equal fillets of radius 1.
    const double flat = 0.0001;
    const BRep pent = brep_sweep::extrude(brep_sweep::face(brep_sweep::polygon({Point(0, 0, 0), Point(10, 0, 0), Point(10, 10 - flat, 0), Point(10 - flat, 10, 0), Point(0, 10, 0)})), Vector(0, 0, 5));
    const BRep swallowed = fillet(pent, {{edge_at(pent, Point(10, 10 - flat, 2.5)), 1.0}, {edge_at(pent, Point(10 - flat, 10, 2.5)), 1.0}});
    MINI_CHECK(measures(swallowed, 5.0 * (100.0 - (1.0 - pi / 4.0)), 2.0 * (100.0 - (1.0 - pi / 4.0)) + 5.0 * (38.0 + pi / 2.0)));

    // Half-cylinder with every sharp edge rounded to radius 1.
    const BRep hcyl = bop::apply(BRep::create_cylinder(5, 10).transformed(Xform::rotation_z(-pi / 2)),
        BRep::create_box(6, 12, 12).transformed(Xform::translation(3, 0, 5)), bop::Operation::Intersection);
    const double rho = 4.0, hc_h = 8.0, hc_a = rho * rho * std::acos(1.0 / rho) - std::sqrt(15.0), hc_p = 2.0 * rho * std::acos(1.0 / rho) + 2.0 * std::sqrt(15.0);
    const BRep hcyl_round = all_edges(hcyl, 1.0);
    MINI_CHECK(brep_check::check(hcyl_round).valid() && hcyl_round.is_solid()
        && std::abs(hcyl_round.volume_exact(1e-7) - (hc_h * (hc_a + hc_p + pi) + 2.0 * (hc_a + 0.25 * pi * hc_p + 2.0 * pi / 3.0))) < 1e-4);
}

MINI_TEST("BRep Fillet", "Chain Of Tangent Edges") {
    // A block with its upright edges rounded to 3, then its top rim to 1: lines and arcs, each round taken on by the next.
    BRep block = box(20, 12, 5);
    block = fillet(block, {{edge_at(block, Point(0, 0, 2)), 3}, {edge_at(block, Point(20, 0, 2)), 3}, {edge_at(block, Point(20, 12, 2)), 3}, {edge_at(block, Point(0, 12, 2)), 3}});
    const double area = 240 - 9 * (4 - pi), length = 40 + 6 * pi, r = 1, sliver = (1 - pi / 4) * r * r;
    MINI_CHECK(measures(block, 5 * area));
    const std::vector<brep_fillet::Edge> rim = at_height(block, 5, r);
    MINI_CHECK(rim.size() == 8);
    const BRep rounded = fillet(block, rim);
    // The sliver between the square corner and the arc, along the outline moved in to the sliver's centroid.
    const double in = r - r * r * r / (6 * sliver);
    MINI_CHECK(measures(rounded, 5 * area - sliver * (length - 2 * pi * in), area + length * (5 - r) + (area - length * r + pi * r * r) + r * ((length - 2 * pi * r) * pi / 2 + 2 * pi * r)));
    MINI_CHECK(count(rounded, Surface::Kind::Torus) == 4);
    // One edge of the chain alone ends where the top goes on past it: nothing takes the round on.
    MINI_CHECK(throws([&] { return fillet(block, {rim[0]}); }));
}

MINI_TEST("BRep Fillet", "Chain Rail Across A Bend In A Wall's Parameters") {
    // A stadium block whose straight wall is a cubic with a double knot: it stays tangent to its half cylinders but its curvature jumps half way. The top rim, one closed tangent chain, is rounded to 1: the round's rail fitted along the wall lags the exact contact across the jump and lies a few tolerances off the wall, which the wedge's edge must carry for the boolean to take the rail as lying on it.
    const double L = 30, W = 10, H = 6, r = 1;
    NurbsCurve wall(3, false, 4, 6);
    wall.m_nurbsknot = {0, 0, 0, 0.5, 0.5, 1, 1, 1};
    const Point cv[6]{Point(0, 0, 0), Point(3, 0, 0), Point(10, 0.6, 0), Point(20, -0.6, 0), Point(L - 3, 0, 0), Point(L, 0, 0)};
    for (int i = 0; i < 6; ++i)
        wall.set_cv(i, cv[i]);
    const BRep block = brep_sweep::extrude(brep_sweep::face({Curve(wall), brep_sweep::arc(Point(L, 0, 0), Point(L + W / 2, W / 2, 0), Point(L, W, 0)), Curve::line(Point(L, W, 0), Point(0, W, 0)), brep_sweep::arc(Point(0, W, 0), Point(-W / 2, W / 2, 0), Point(0, 0, 0))}), Vector(0, 0, H));
    const std::vector<brep_fillet::Edge> rim = at_height(block, H, r);
    MINI_CHECK(block.is_solid() && rim.size() >= 4);
    const BRep rounded = fillet(block, rim);
    double perimeter = 0.0;
    for (const brep_fillet::Edge& e : rim)
        perimeter += block.edge_curve(e.edge).nurbs().length();
    const double sliver = (1 - pi / 4) * r * r * perimeter;
    MINI_CHECK(brep_check::check(rounded).valid() && rounded.is_solid() && std::abs(block.volume_exact(1e-9) - rounded.volume_exact(1e-9) - sliver) < 0.1 * sliver);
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

    const auto in_pocket = [](const Point& p) {
        return p[0] > 3 && p[0] < 17 && p[1] > 3 && p[1] < 17;
    };
    const auto on_floor = [](const Point& p) {
        return std::abs(p[2] - 4) < 1e-9;
    };
    const auto on_rim = [&](const Point& p) {
        return std::abs(p[2] - 10) < 1e-9 && in_pocket(p);
    };
    const auto on_corner = [&](const Point& p) {
        return std::abs(p[0] - p[1]) < 1e-7 && p[0] < 10 && in_pocket(p);
    };
    pocket = fillet(pocket, edges_where(pocket, on_floor, 1.0));
    pocket = fillet(pocket, edges_where(pocket, on_rim, 0.5));
    const std::vector<brep_fillet::Edge> corner = edges_where(pocket, on_corner, 0.6);
    MINI_CHECK(corner.size() == 3);

    const BRep rounded = fillet(pocket, corner);
    const double fill = rounded.volume_exact(1e-9) - pocket.volume_exact(1e-9);
    MINI_CHECK(brep_check::check(rounded).valid());
    MINI_CHECK(rounded.is_solid());
    MINI_CHECK(fill > 0.2);
    MINI_CHECK(fill < 0.6);
}

MINI_TEST("BRep Fillet", "Radius Running Along An Edge") {
    // From 1 to 2 up a cube's edge, and from 2 to nothing: the sliver's area (1 - pi/4) r^2 summed along it.
    const BRep cube = box(10, 10, 10);
    const int edge = edge_at(cube, Point(10, 10, 5));
    const bool up = cube.edge_curve(edge).point_at(cube.edge_curve(edge).domain().first)[2] < 5;
    const BRep growing = fillet(cube, {{edge, up ? 1.0 : 2.0, up ? 2.0 : 1.0}});
    MINI_CHECK(measures(growing, 1000 - (1 - pi / 4) * 70 / 3));
    const BRep vanishing = fillet(cube, {{edge, up ? 2.0 : 0.0, up ? 0.0 : 2.0}});
    MINI_CHECK(measures(vanishing, 1000 - (1 - pi / 4) * 40 / 3));
    for (const BRepFace& f : vanishing.m_faces)
        if (vanishing.m_surfaces[f.surface_index].kind() == Surface::Kind::Nurbs)
            MINI_CHECK(vanishing.m_surfaces[f.surface_index].nurbs().cv_count(0) == 2);
}

MINI_TEST("BRep Fillet", "Conic Section") {
    // A parabola between tangents 3 long: a third of their triangle lies outside it.
    const BRep block = box(20, 10, 10);
    const BRep parabolic = brep_fillet::conic(block, edge_at(block, Point(20, 5, 10)), 3, 3, 0.5);
    MINI_CHECK(measures(parabolic, 2000 - 15));
    // A quarter ellipse, 1 across the top of a cylinder and 3 down its side.
    const BRep can = BRep::create_cylinder(5, 10);
    const int rim = edge_at(can, Point(0, 5, 10));
    int top = -1;
    for (const BRepRef& f : can.edge_faces(rim))
        if (can.m_surfaces[can.m_faces[f.index].surface_index].kind() == Surface::Kind::Plane)
            top = f.index;
    const BRep elliptic = brep_fillet::conic(can, rim, 1, 3, std::sqrt(2.0) - 1, top);
    MINI_CHECK(measures(elliptic, 250 * pi - 2 * pi * (4 * (3 - 3 * pi / 4) + 0.5)));
    MINI_CHECK(throws([&] { return brep_fillet::conic(block, edge_at(block, Point(20, 5, 10)), 3, 3, 1.0); }));
}

MINI_TEST("BRep Fillet", "Faces That Are Not Planes") {
    // A post on a pipe, radius 3 on radius 6: their saddle runs smooth across its knots, and its round is two faces, not one a knot.
    const BRep pipe = BRep::create_cylinder(6, 40).transformed(Xform::translation(-20, 0, 0) * Xform::rotation_y(pi / 2));
    const BRep tee = bop::apply(pipe, BRep::create_cylinder(3, 15), bop::Operation::Union);
    const BRep saddle = fillet(tee, {{edge_at(tee, Point(-3, 0, 6)), 1}});
    MINI_CHECK(brep_check::check(saddle).valid() && saddle.is_solid() && saddle.volume_exact(1e-9) > tee.volume_exact(1e-9) && count(saddle, Surface::Kind::Nurbs) <= 2);
    // A ball on a post, radius 10 on radius 4: the root rounded to 2 is a torus about the post, tangent to both.
    bop::Report report;
    BRep post = BRep::create_cylinder(4, 15);
    const BRep part = bop::apply(BRep::create_sphere(10), post, bop::Operation::Union, 0.0, &report);
    const BRep rounded = fillet(part, {{edge_at(part, Point(0, 4, std::sqrt(84.0))), 2}});
    // The ball's centre of radius 2 lies 6 from the axis and 12 from the ball's centre: at height sqrt(108).
    const double h = std::sqrt(108.0), zs = 10 * h / 12; // the height at which the round leaves the ball
    // What is added, ring by ring: from the ball or the post out to the arc.
    const auto ring = [&](double z) {
        const double ball = z < 10 ? std::sqrt(100 - z * z) : 0.0, outer = z < h ? 6 - std::sqrt(4 - (z - h) * (z - h)) : 4.0;
        return pi * (std::max(outer * outer, ball * ball) - std::max(16.0, ball * ball));
    };
    double added = 0;
    const int n = 200000;
    for (int i = 0; i < n; ++i)
        added += ring(zs + (h - zs) * (i + 0.5) / n) * (h - zs) / n;
    MINI_CHECK(brep_check::check(rounded).valid() && std::abs(rounded.volume_exact(1e-9) - part.volume_exact(1e-9) - added) < 1e-6);
    MINI_CHECK(count(rounded, Surface::Kind::Torus) == 1);
}

MINI_TEST("BRep Fillet", "Open Edge Trimmed By Side Planes") {
    // A sloped ramp edge (0, 0, 4) -> (10, 0, 7) rounded to radius 1: trimmed obliquely by the vertical side walls x = 0 and x = 10.
    const std::vector<Point> ramp_xz{Point(0, 0, 0), Point(10, 0, 0), Point(10, 0, 7), Point(0, 0, 4)};
    const BRep ramp = brep_sweep::extrude(brep_sweep::face(brep_sweep::polygon(ramp_xz)), Vector(0, 10, 0));
    const BRep ramp_round = fillet(ramp, {{edge_at(ramp, Point(5, 0, 5.5)), 1.0}});
    const double s = std::sqrt(1.09);
    MINI_CHECK(measures(ramp_round, 550.0 - 10.0 * s * (1.0 - pi / 4.0)));

    // Bicubic Bezier dome block [0, 20] x [0, 20] with its single cubic top edge at y = 0 rounded to radius 1 and trimmed by x = 0 and x = 20.
    const double z[4][4] = {{4, 6, 7, 5}, {6, 14, 12, 7}, {5, 13, 16, 8}, {3, 6, 8, 6}};
    std::vector<Point> pts;
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            pts.push_back(Point(20.0 * i / 3.0, 20.0 * j / 3.0, z[i][j]));
    const NurbsSurface top_srf = NurbsSurface::create(false, false, 3, 3, 4, 4, pts);
    const auto [u0, u1] = top_srf.domain(0);
    const auto [v0, v1] = top_srf.domain(1);
    const std::array<Point, 4> corners{Point(0, 0, 0), Point(20, 0, 0), Point(20, 20, 0), Point(0, 20, 0)};
    const std::array<NurbsCurve, 4> rims{
        top_srf.iso_curve(0, v0), top_srf.iso_curve(1, u1),
        [&] { NurbsCurve c = top_srf.iso_curve(0, v1); c.reverse(); return c; }(),
        [&] { NurbsCurve c = top_srf.iso_curve(1, u0); c.reverse(); return c; }()
    };
    std::vector<BRep> dome_sheets{brep_sew::face(top_srf), brep_sweep::face(brep_sweep::polygon({corners[0], corners[3], corners[2], corners[1]}))};
    for (int i = 0; i < 4; ++i) {
        const int j = (i + 1) % 4;
        const Point ti = top_srf.point_at(i == 1 || i == 2 ? u1 : u0, i >= 2 ? v1 : v0);
        const Point tj = top_srf.point_at(j == 1 || j == 2 ? u1 : u0, j >= 2 ? v1 : v0);
        NurbsCurve rev_rim = rims[i];
        rev_rim.reverse();
        dome_sheets.push_back(brep_sweep::face({Curve::line(corners[i], corners[j]), Curve::line(corners[j], tj), Curve(rev_rim), Curve::line(ti, corners[i])}));
    }
    const BRep dome_block = brep_sew::solid(dome_sheets);
    const BRep dome_round = fillet(dome_block, {{edge_at(dome_block, Point(10, 0, 5)), 1.0}});
    MINI_CHECK(brep_check::check(dome_round).valid() && dome_round.is_solid() && dome_round.face_count() == 7);
    MINI_CHECK(std::abs(dome_round.volume_exact(1e-8) - 3149.1707131597) < 1e-5);
}

MINI_TEST("BRep Fillet", "Closed Tangent Loop On Sloped Sphere") {
    // An upright obround vane united with a spherical crown (R = 800): the 4-part G1 concave foot loop rounded to radius 2.
    const double R = 800.0, cz = 3.0 - std::sqrt(R * R - 100.0 * 100.0), peak = cz + R;
    const BRep section = brep_sweep::face({
        Curve::line(Point(0, 0, 0), Point(100, 0, 0)),
        Curve::line(Point(100, 0, 0), Point(100, 0, 3)),
        brep_sweep::arc(Point(100, 0, 3), Point(50, 0, cz + std::sqrt(R * R - 2500.0)), Point(0, 0, peak)),
        Curve::line(Point(0, 0, peak), Point(0, 0, 0))
    });
    const BRep disc = brep_sweep::revolve(section, Point(0, 0, 0), Vector(0, 0, 1), 2.0 * pi);
    const BRep vane = brep_sweep::extrude(brep_sweep::face({
        Curve::line(Point(22, -2, 1), Point(88, -2, 1)),
        brep_sweep::arc(Point(88, -2, 1), Point(90, 0, 1), Point(88, 2, 1)),
        Curve::line(Point(88, 2, 1), Point(22, 2, 1)),
        brep_sweep::arc(Point(22, 2, 1), Point(20, 0, 1), Point(22, -2, 1))
    }), Vector(0, 0, 30));
    const BRep body = bop::apply(disc, vane, bop::Operation::Union);
    std::vector<brep_fillet::Edge> foot;
    for (int e = 0; e < body.edge_count(); ++e) {
        if (body.m_edges[e].curve_3d_index < 0 || body.m_edges[e].degenerated)
            continue;
        const Curve c = body.edge_curve(e);
        const auto [t0, t1] = c.domain();
        const Point p = c.point_at(0.5 * (t0 + t1));
        const double along = std::clamp(p[0], 22.0, 88.0);
        if (std::abs(p.distance(Point(0, 0, cz)) - R) < 1e-6 && std::abs(std::hypot(p[0] - along, p[1]) - 2.0) < 1e-6)
            foot.push_back({e, 2.0});
    }
    const BRep rounded = fillet(body, foot);
    MINI_CHECK(brep_check::check(rounded).valid() && rounded.is_solid());
    MINI_CHECK(std::abs(rounded.volume_exact(1e-7) - 199664.87595429) < 1e-3);
}
