#include "bop.h"
#include "brep_area.h"
#include "brep_chamfer.h"
#include "brep_check.h"
#include "brep_edge_frame.h"
#include "brep_sweep.h"
#include "mini_test.h"
#include "tolerance.h"
#include "xform.h"
#include <cmath>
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
        n += b.m_surfaces[f.surface_index].kind() == kind;

    return n;
}

/// Whether the edges of a model cannot be chamfered.
bool refuses(const BRep& b, const std::vector<brep_chamfer::Edge>& edges) {
    try {
        brep_chamfer::chamfer(b, edges);
    } catch (const std::runtime_error&) {
        return true;
    }

    return false;
}

/// A box with a corner at the origin.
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

/// The complete elliptic integral of the second kind.
double complete_elliptic(double k) {
    double a = 1;
    double b = std::sqrt(1 - k * k);
    double sum = k * k / 2;
    double w = 0.5;

    for (int i = 0; i < 64 && a - b > 1e-15; ++i) {
        const double c = (a - b) / 2;
        const double m = (a + b) / 2;
        b = std::sqrt(a * b);
        a = m;
        w *= 2;
        sum += w * c * c;
    }

    return Tolerance::PI / (2 * a) * (1 - sum);
}

/// Every edge chamfered by the same distance.
BRep all_edges(const BRep& b, double d, brep_chamfer::Corner corner) {
    std::vector<brep_chamfer::Edge> edges;

    for (int e = 0; e < b.edge_count(); ++e)
        edges.push_back({e, d, d});

    return brep_chamfer::chamfer(b, edges, corner);
}

}

MINI_TEST("BRep Chamfer", "Edge Between Planes") {
    const BRep cube = box(10, 10, 10);
    const int e = brep_edge_frame::edge_at(cube, Point(10, 10, 5));
    const BRep even = brep_chamfer::chamfer(cube, {{e, 2, 2}});

    MINI_CHECK(measures(even, 980, 600 - 40 - 4 + 20 * std::sqrt(2.0)));
    MINI_CHECK(even.face_count() == 7);
    MINI_CHECK(count(even, Surface::Kind::Plane) == 7);

    const double other = 2 * std::tan(Tolerance::PI / 6);

    MINI_CHECK(measures(
        brep_chamfer::chamfer(cube, {{e, 2, Tolerance::PI / 6, -1, true}}),
        1000 - 10 * other,
        600 - 10 * (2 + other) - 2 * other + 10 * std::hypot(2, other)
    ));
    MINI_CHECK(refuses(cube, {{e, 2, 0}}));
    MINI_CHECK(refuses(cube, {}));
    MINI_CHECK(refuses(cube, {{e, 2, 2, 99}}));
    MINI_CHECK(refuses(
        brep_sweep::face(brep_sweep::polygon({Point(0, 0, 0), Point(1, 0, 0), Point(0, 1, 0)})),
        {{0, 0.1, 0.1}}
    ));
}

/// Chamfers that meet in a ridge, in mitered corners and in corners cut by triangles.
MINI_TEST("BRep Chamfer", "Chamfers Meeting") {
    const BRep block = box(10, 4, 6);
    const BRep ridge = brep_chamfer::chamfer(
        block,
        {
            {brep_edge_frame::edge_at(block, Point(5, 0, 6)), 2, 2},
            {brep_edge_frame::edge_at(block, Point(5, 4, 6)), 2, 2}
        }
    );

    MINI_CHECK(measures(ridge, 200, 40 + 2 * 20 + 2 * 40 + 40 * std::sqrt(2.0)));
    MINI_CHECK(ridge.face_count() == 7);

    const BRep slab = box(20, 10, 6);
    std::vector<brep_chamfer::Edge> rim;

    for (const Point& p : {Point(10, 0, 6), Point(10, 10, 6), Point(0, 5, 6), Point(20, 5, 6)}) {
        const int e = brep_edge_frame::edge_at(slab, p);
        int top = -1;

        for (const BRepRef& f : slab.edge_faces(e))
            if (std::abs(slab.m_surfaces[slab.m_faces[f.index].surface_index].z()[2]) > 0.5)
                top = f.index;

        rim.push_back({e, 1, 2, top});
    }

    MINI_CHECK(measures(
        brep_chamfer::chamfer(slab, rim),
        1200 - (120 - 68 + 16.0 / 3),
        200 + 144 + 240 + 56 * std::sqrt(5.0)
    ));

    const BRep mitered = all_edges(box(10, 10, 10), 2, brep_chamfer::Corner::Mitered);

    MINI_CHECK(measures(mitered, 808, 216 + 168 * std::sqrt(2.0)));
    MINI_CHECK(mitered.face_count() == 18);

    const BRep cut = all_edges(box(10, 10, 10), 2, brep_chamfer::Corner::Cut);

    MINI_CHECK(measures(cut, 808 - 16.0 / 3, 216 + 144 * std::sqrt(2.0) + 16 * std::sqrt(3.0)));
    MINI_CHECK(cut.face_count() == 26);
}

/// A chamfer that fills an inner edge, then one that takes the whole of both faces.
MINI_TEST("BRep Chamfer", "Concave Edge") {
    const std::vector<Point> l{
        Point(0, 0, 0),
        Point(10, 0, 0),
        Point(10, 0, 3),
        Point(3, 0, 3),
        Point(3, 0, 10),
        Point(0, 0, 10)
    };
    const BRep block = brep_sweep::extrude(
        brep_sweep::face(brep_sweep::polygon(l)),
        Vector(0, 10, 0)
    );
    const int inside = brep_edge_frame::edge_at(block, Point(3, 5, 3));

    MINI_CHECK(measures(
        brep_chamfer::chamfer(block, {{inside, 2, 2}}),
        530,
        2 * 53 + 10 * (40 - 4 + 2 * std::sqrt(2.0))
    ));
    MINI_CHECK(measures(
        brep_chamfer::chamfer(block, {{inside, 7, 7}}),
        755,
        2 * 75.5 + 10 * (26 + 7 * std::sqrt(2.0))
    ));
}

/// A cone around the top, one up to its apex, and a countersink in a bore.
MINI_TEST("BRep Chamfer", "Rim Of A Cylinder") {
    const BRep cylinder = BRep::create_cylinder(5, 10);
    const int rim = brep_edge_frame::edge_at(cylinder, Point(0, 5, 10));
    const BRep even = brep_chamfer::chamfer(cylinder, {{rim, 1, 1}});

    MINI_CHECK(measures(
        even,
        Tolerance::PI * (250 - 25 + 61.0 / 3),
        Tolerance::PI * (25 + 90 + 16 + 9 * std::sqrt(2.0))
    ));
    MINI_CHECK(count(even, Surface::Kind::Cone) == 1);
    MINI_CHECK(measures(
        brep_chamfer::chamfer(
            cylinder,
            {{rim, 1, Tolerance::PI / 4, face_of(cylinder, rim, Surface::Kind::Plane), true}}
        ),
        Tolerance::PI * (250 - 25 + 61.0 / 3),
        Tolerance::PI * (25 + 90 + 16 + 9 * std::sqrt(2.0))
    ));

    const BRep pointed = brep_chamfer::chamfer(cylinder, {{rim, 5, 5}});

    MINI_CHECK(measures(
        pointed,
        Tolerance::PI * 125 * 4 / 3,
        Tolerance::PI * (25 + 50 + 25 * std::sqrt(2.0))
    ));
    MINI_CHECK(pointed.face_count() == 3);

    const BRep bored = BRep::create_block_with_hole(
        10,
        10,
        4,
        2
    );

    MINI_CHECK(measures(
        brep_chamfer::chamfer(bored, {{brep_edge_frame::edge_at(bored, Point(0, 2, 2)), 1, 1}}),
        400 - 16 * Tolerance::PI - Tolerance::PI * (19.0 / 3 - 4)
    ));
}

/// What goes is a triangle and what lies over the chord of the round side.
MINI_TEST("BRep Chamfer", "Narrow Beside A Round Face Cut At A General Angle") {
    const BRep low = box(40, 40, 10).transformed(Xform::translation(-20, -40, -5));

    for (double turn : {0.35, 0.52, 1.2}) {
        const BRep high = box(40, 40, 10)
            .transformed(Xform::translation(-20, 0, -5))
            .transformed(Xform::rotation_z(turn));
        const BRep part = bop::apply(
            bop::apply(BRep::create_cylinder(10, 4), low, bop::Operation::Difference),
            high,
            bop::Operation::Difference
        );
        const int edge = brep_edge_frame::edge_at(
            part,
            Point(10 * std::cos(turn), 10 * std::sin(turn), 0.5)
        );

        for (double d : {0.01, 0.03, 0.1}) {
            const double over = 2.0 * std::asin(d / 20.0);

            MINI_CHECK(measures(
                brep_chamfer::chamfer(part, {{edge, d, d}}),
                4.0 * (50.0 * turn - 5.0 * d * std::sin(over) - 50.0 * (over - std::sin(over)))
            ));
        }
    }
}

/// A cone between the flat and the ball, by two distances and by an angle.
MINI_TEST("BRep Chamfer", "Rim Of A Hemisphere") {
    bop::Report report;
    BRep half = bop::apply(
        BRep::create_sphere(5),
        BRep::create_box(40, 40, 20).transformed(Xform::translation(0, 0, 10)),
        bop::Operation::Intersection,
        0.0,
        &report
    );
    const int rim = brep_edge_frame::edge_at(half, Point(0, 5, 0));
    const double h = 3 * std::sqrt(11.0) / 10;
    const double cap = 5 - h;
    const BRep two = brep_chamfer::chamfer(
        half,
        {{rim, 2, 1, face_of(half, rim, Surface::Kind::Plane)}}
    );

    MINI_CHECK(measures(
        two,
        Tolerance::PI * cap * cap * (15 - cap) / 3 + Tolerance::PI * h * (9 + 14.7 + 24.01) / 3,
        Tolerance::PI * 9 + Tolerance::PI * 7.9 * std::hypot(1.9, h) + 10 * Tolerance::PI * cap
    ));
    MINI_CHECK(count(two, Surface::Kind::Cone) == 1);
    MINI_CHECK(count(two, Surface::Kind::Sphere) == 1);
    MINI_CHECK(two.face_count() == 3);

    const double rho = 2 + std::sqrt(8.5);
    const double z = rho - 4;
    const double top = 5 - z;

    MINI_CHECK(measures(
        brep_chamfer::chamfer(
            half,
            {{rim, 1, Tolerance::PI / 4, face_of(half, rim, Surface::Kind::Plane), true}}
        ),
        Tolerance::PI * top * top * (15 - top) / 3 +
            Tolerance::PI * z * (16 + 4 * rho + rho * rho) / 3,
        Tolerance::PI * 16 + Tolerance::PI * (4 + rho) * z * std::sqrt(2.0) +
            10 * Tolerance::PI * top
    ));
}

/// A distance that grows along a straight edge, and the rim of an elliptic cylinder.
MINI_TEST("BRep Chamfer", "Ruled Chamfers") {
    const BRep cube = box(10, 10, 10);
    const int e = brep_edge_frame::edge_at(cube, Point(10, 10, 5));
    const BRep grown = brep_chamfer::chamfer(cube, {{e, 1, 2, -1, false, 3}});

    MINI_CHECK(measures(grown, 980));
    MINI_CHECK(count(grown, Surface::Kind::Nurbs) == 1);
    MINI_CHECK(grown.face_count() == 7);

    const double length = 4 * 10 * complete_elliptic(0.8);
    const double band = 2 * length - 4 * Tolerance::PI;
    const BRep elliptic = brep_sweep::extrude(
        brep_sweep::face({Curve::ellipse(
            Point(0, 0, 0),
            Vector(1, 0, 0),
            Vector(0, 1, 0),
            10,
            6
        )}),
        Vector(0, 0, 8)
    );
    int rim = -1;

    for (int k = 0; k < elliptic.edge_count(); ++k)
        if (elliptic.m_edges[k].curve_3d_index >= 0 &&
            elliptic.edge_curve(k).kind() == Curve::Kind::Ellipse &&
            elliptic.edge_curve(k).origin()[2] > 7)
            rim = k;

    const BRep ruled = brep_chamfer::chamfer(elliptic, {{rim, 2, 2}});
    const double volume = 60 * Tolerance::PI * 8 - (2 * length - 8 * Tolerance::PI / 3);
    const double area = 60 * Tolerance::PI + (60 * Tolerance::PI - band) + 6 * length +
        band * std::sqrt(2.0);

    MINI_CHECK(brep_check::check(ruled).valid());
    MINI_CHECK(std::abs(ruled.volume_exact(1e-9) - volume) < 1e-7 * volume);
    MINI_CHECK(std::abs(brep_area::area(ruled) - area) < 1e-7 * area);
}
