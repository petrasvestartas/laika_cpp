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
