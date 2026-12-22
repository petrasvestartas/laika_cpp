#include "bop.h"
#include "brep_area.h"
#include "brep_chamfer.h"
#include "brep_check.h"
#include "brep_edge_frame.h"
#include "brep_sweep.h"
#include "mini_test.h"
#include "xform.h"
#include <cmath>
#include <stdexcept>

using namespace laika_cpp;
using namespace laika_cpp::mini_test;
using brep_chamfer::chamfer;
using brep_chamfer::Corner;
using brep_edge_frame::edge_at;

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

/// The face of an edge on a surface of a kind.
int face_of(const BRep& b, int edge, Surface::Kind kind) {
    for (const BRepRef& f : b.edge_faces(edge))
        if (b.m_surfaces[b.m_faces[f.index].surface_index].kind() == kind)
            return f.index;
    return -1;
}

BRep all_edges(const BRep& b, double d, Corner corner) {
    std::vector<brep_chamfer::Edge> edges;
    for (int e = 0; e < b.edge_count(); ++e)
        edges.push_back({e, d, d});
    return chamfer(b, edges, corner);
}

}

MINI_TEST("BRep Chamfer", "Edge Between Planes") {
    const BRep cube = box(10, 10, 10);
    const int e = edge_at(cube, Point(10, 10, 5));
    const BRep even = chamfer(cube, {{e, 2, 2}});
    MINI_CHECK(measures(even, 980, 600 - 40 - 4 + 20 * std::sqrt(2.0)) && even.face_count() == 7 && count(even, Surface::Kind::Plane) == 7);
    // 2 on the first face and 30 degrees from it: 2 tan 30 on the other.
    const double other = 2 * std::tan(pi / 6);
    MINI_CHECK(measures(chamfer(cube, {{e, 2, pi / 6, -1, true}}), 1000 - 10 * other, 600 - 10 * (2 + other) - 2 * other + 10 * std::hypot(2, other)));
    MINI_CHECK(throws([&] { chamfer(cube, {{e, 2, 0}}); }));
    MINI_CHECK(throws([&] { chamfer(cube, {}); }));
    MINI_CHECK(throws([&] { chamfer(cube, {{e, 2, 2, 99}}); }));
    MINI_CHECK(throws([&] { chamfer(brep_sweep::face(brep_sweep::polygon({Point(0, 0, 0), Point(1, 0, 0), Point(0, 1, 0)})), {{0, 0.1, 0.1}}); }));
}

MINI_TEST("BRep Chamfer", "Chamfers Meeting") {
    // Two chamfers that take the whole top: a ridge.
    const BRep block = box(10, 4, 6);
    const BRep ridge = chamfer(block, {{edge_at(block, Point(5, 0, 6)), 2, 2}, {edge_at(block, Point(5, 4, 6)), 2, 2}});
    MINI_CHECK(measures(ridge, 200, 40 + 2 * 20 + 2 * 40 + 40 * std::sqrt(2.0)) && ridge.face_count() == 7);
    // 1 across the top and 2 down each side: the top's corners mitered.
    const BRep slab = box(20, 10, 6);
    std::vector<brep_chamfer::Edge> rim;
    for (const Point& p : {Point(10, 0, 6), Point(10, 10, 6), Point(0, 5, 6), Point(20, 5, 6)}) {
        const int e = edge_at(slab, p);
        int top = -1;
        for (const BRepRef& f : slab.edge_faces(e))
            if (std::abs(slab.m_surfaces[slab.m_faces[f.index].surface_index].z()[2]) > 0.5)
                top = f.index;
        rim.push_back({e, 1, 2, top});
    }
    MINI_CHECK(measures(chamfer(slab, rim), 1200 - (120 - 68 + 16.0 / 3), 200 + 144 + 240 + 56 * std::sqrt(5.0)));
    // Every edge of a cube: three chamfers run on into a point, or the corner is cut by a triangle.
    const BRep mitered = all_edges(box(10, 10, 10), 2, Corner::Mitered);
    MINI_CHECK(measures(mitered, 808, 216 + 168 * std::sqrt(2.0)) && mitered.face_count() == 18);
    const BRep cut = all_edges(box(10, 10, 10), 2, Corner::Cut);
    MINI_CHECK(measures(cut, 808 - 16.0 / 3, 216 + 144 * std::sqrt(2.0) + 16 * std::sqrt(3.0)) && cut.face_count() == 26);
}

MINI_TEST("BRep Chamfer", "Concave Edge") {
    const std::vector<Point> l{Point(0, 0, 0), Point(10, 0, 0), Point(10, 0, 3), Point(3, 0, 3), Point(3, 0, 10), Point(0, 0, 10)};
    const BRep block = brep_sweep::extrude(brep_sweep::face(brep_sweep::polygon(l)), Vector(0, 10, 0));
    const int inside = edge_at(block, Point(3, 5, 3));
    MINI_CHECK(measures(chamfer(block, {{inside, 2, 2}}), 530, 2 * 53 + 10 * (40 - 4 + 2 * std::sqrt(2.0))));
    // The whole of both faces: they are gone.
    MINI_CHECK(measures(chamfer(block, {{inside, 7, 7}}), 755, 2 * 75.5 + 10 * (26 + 7 * std::sqrt(2.0))));
}

MINI_TEST("BRep Chamfer", "Rim Of A Cylinder") {
    const BRep cylinder = BRep::create_cylinder(5, 10);
    const int rim = edge_at(cylinder, Point(0, 5, 10));
    const BRep even = chamfer(cylinder, {{rim, 1, 1}});
    MINI_CHECK(measures(even, pi * (250 - 25 + 61.0 / 3), pi * (25 + 90 + 16 + 9 * std::sqrt(2.0))) && count(even, Surface::Kind::Cone) == 1);
    MINI_CHECK(measures(chamfer(cylinder, {{rim, 1, pi / 4, face_of(cylinder, rim, Surface::Kind::Plane), true}}), pi * (250 - 25 + 61.0 / 3), pi * (25 + 90 + 16 + 9 * std::sqrt(2.0))));
    // The radius across the top: the top is gone, the chamfer a cone to its apex.
    const BRep pointed = chamfer(cylinder, {{rim, 5, 5}});
    MINI_CHECK(measures(pointed, pi * 125 * 4 / 3, pi * (25 + 50 + 25 * std::sqrt(2.0))) && pointed.face_count() == 3);
    // A bore's rim: the chamfer cuts a countersink.
    const BRep bored = BRep::create_block_with_hole(10, 10, 4, 2);
    MINI_CHECK(measures(chamfer(bored, {{edge_at(bored, Point(0, 2, 2)), 1, 1}}), 400 - 16 * pi - pi * (19.0 / 3 - 4)));
}

MINI_TEST("BRep Chamfer", "Narrow Beside A Round Face Cut At A General Angle") {
    const BRep low = box(40, 40, 10).transformed(Xform::translation(-20, -40, -5));
    for (double turn : {0.35, 0.52, 1.2}) {
        const BRep high = box(40, 40, 10).transformed(Xform::translation(-20, 0, -5)).transformed(Xform::rotation_z(turn));
        const BRep part = bop::apply(bop::apply(BRep::create_cylinder(10, 4), low, bop::Operation::Difference), high, bop::Operation::Difference);
        const int edge = edge_at(part, Point(10 * std::cos(turn), 10 * std::sin(turn), 0.5));
        for (double d : {0.01, 0.03, 0.1}) {
            // What lies over the chord of the round side and the triangle below it
            const double over = 2.0 * std::asin(d / 20.0);
            MINI_CHECK(measures(chamfer(part, {{edge, d, d}}), 4.0 * (50.0 * turn - 5.0 * d * std::sin(over) - 50.0 * (over - std::sin(over)))));
        }
    }
}

MINI_TEST("BRep Chamfer", "Rim Of A Hemisphere") {
    bop::Report report;
    BRep half = bop::apply(BRep::create_sphere(5), BRep::create_box(40, 40, 20).transformed(Xform::translation(0, 0, 10)), bop::Operation::Intersection, 0.0, &report);
    const int rim = edge_at(half, Point(0, 5, 0));
    // 2 across the flat and a chord of 1 on the ball: a cone from radius 3 up to radius 4.9 at h.
    const double h = 3 * std::sqrt(11.0) / 10, cap = 5 - h;
    const BRep two = chamfer(half, {{rim, 2, 1, face_of(half, rim, Surface::Kind::Plane)}});
    MINI_CHECK(measures(two, pi * cap * cap * (15 - cap) / 3 + pi * h * (9 + 14.7 + 24.01) / 3, pi * 9 + pi * 7.9 * std::hypot(1.9, h) + 10 * pi * cap));
    MINI_CHECK(count(two, Surface::Kind::Cone) == 1 && count(two, Surface::Kind::Sphere) == 1 && two.face_count() == 3);
    // 1 across the flat and 45 degrees from it: the cone z = rho - 4 meets the ball at rho = 2 + sqrt(8.5).
    const double rho = 2 + std::sqrt(8.5), z = rho - 4, top = 5 - z;
    MINI_CHECK(measures(chamfer(half, {{rim, 1, pi / 4, face_of(half, rim, Surface::Kind::Plane), true}}), pi * top * top * (15 - top) / 3 + pi * z * (16 + 4 * rho + rho * rho) / 3,
                        pi * 16 + pi * (4 + rho) * z * std::sqrt(2.0) + 10 * pi * top));
}

MINI_TEST("BRep Chamfer", "Ruled Chamfers") {
    // One distance growing along the edge: a hyperbolic paraboloid between two skew lines.
    const BRep cube = box(10, 10, 10);
    const int e = edge_at(cube, Point(10, 10, 5));
    const BRep grown = chamfer(cube, {{e, 1, 2, -1, false, 3}});
    MINI_CHECK(measures(grown, 980) && count(grown, Surface::Kind::Nurbs) == 1 && grown.face_count() == 7);
    // The rim of an elliptic cylinder: with L the ellipse's length the band 2 wide inside it has area 2 L - 4 pi, and under the chamfer's slope lies L d^2 / 2 - pi d^3 / 3.
    auto ellint_2 = [](double k) {
        double a = 1, b = std::sqrt(1 - k * k), sum = k * k / 2, w = 0.5;
        while (a - b > 1e-15) {
            const double c = (a - b) / 2, m = (a + b) / 2;
            b = std::sqrt(a * b);
            a = m;
            w *= 2;
            sum += w * c * c;
        }
        return pi / (2 * a) * (1 - sum);
    };
    const double length = 4 * 10 * ellint_2(0.8), band = 2 * length - 4 * pi;
    const BRep elliptic = brep_sweep::extrude(brep_sweep::face({Curve::ellipse(Point(0, 0, 0), Vector(1, 0, 0), Vector(0, 1, 0), 10, 6)}), Vector(0, 0, 8));
    int rim = -1;
    for (int k = 0; k < elliptic.edge_count(); ++k)
        if (elliptic.m_edges[k].curve_3d_index >= 0 && elliptic.edge_curve(k).kind() == Curve::Kind::Ellipse && elliptic.edge_curve(k).origin()[2] > 7)
            rim = k;
    const BRep ruled = chamfer(elliptic, {{rim, 2, 2}});
    const double volume = 60 * pi * 8 - (2 * length - 8 * pi / 3), area = 60 * pi + (60 * pi - band) + 6 * length + band * std::sqrt(2.0);
    MINI_CHECK(brep_check::check(ruled).valid() && std::abs(ruled.volume_exact(1e-9) - volume) < 1e-7 * volume && std::abs(brep_area::area(ruled) - area) < 1e-7 * area);
}
