#include "brep_area.h"
#include "brep_check.h"
#include "brep_sew.h"
#include "brep_sweep.h"
#include "mini_test.h"
#include "primitives.h"
#include <cmath>
#include <stdexcept>

using namespace laika_cpp;
using namespace laika_cpp::mini_test;

namespace {

const double pi = 3.14159265358979323846;

bool measures(const BRep& b, double volume, double area) {
    return brep_check::check(b).valid() && b.is_solid() && std::abs(b.volume_exact(1e-9) - volume) <= 1e-8 * volume && std::abs(brep_area::area(b) - area) <= 1e-8 * area;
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

BRep quad(const Point& a, const Point& b, const Point& c, const Point& d) {
    return brep_sweep::face(brep_sweep::polygon({a, b, c, d}));
}

std::vector<BRep> box_faces(bool lid) {
    const Point a(0, 0, 0), b(2, 0, 0), c(2, 3, 0), d(0, 3, 0), e(0, 0, 4), f(2, 0, 4), g(2, 3, 4), h(0, 3, 4);
    std::vector<BRep> faces{quad(a, b, c, d), quad(a, b, f, e), quad(b, c, g, f), quad(c, d, h, g), quad(d, a, e, h)};
    if (lid)
        faces.push_back(quad(e, f, g, h));
    return faces;
}

}

MINI_TEST("BRep Sew", "Planar Faces") {
    const BRep box = brep_sew::solid(box_faces(true));
    MINI_CHECK(measures(box, 24, 52) && box.face_count() == 6 && box.edge_count() == 12 && box.vertex_count() == 8);
    MINI_CHECK(throws([] { brep_sew::solid(box_faces(false)); }));
}

MINI_TEST("BRep Sew", "Faces On NURBS Surfaces") {
    // A ball that is one face of the rational biquadratic sphere: a seam and two poles.
    const BRep skin = brep_sew::face(Primitives::sphere_surface(1, 2, 3, 5));
    MINI_CHECK(skin.face_count() == 1 && skin.edge_count() == 3 && skin.vertex_count() == 2);
    MINI_CHECK(measures(brep_sew::solid({skin}), 500 * pi / 3, 100 * pi));
    // A cone's NURBS side and the disk under it: the rim, a rational circle, becomes the disk's edge too.
    const BRep side = brep_sew::face(Primitives::cone_surface(0, 0, 0, 3, 4));
    const BRep disk = brep_sweep::face({Curve::circle(Point(0, 0, 0), Vector(1, 0, 0), Vector(0, 1, 0), 3)});
    const BRep cone = brep_sew::solid({side, disk});
    MINI_CHECK(measures(cone, 12 * pi, 24 * pi) && cone.face_count() == 2 && cone.edge_count() == 3);
    // A torus: closed both ways, two seams and one vertex.
    const BRep ring = brep_sew::solid({brep_sew::face(Primitives::torus_surface(0, 0, 0, 5, 2))});
    MINI_CHECK(measures(ring, 40 * pi * pi, 40 * pi * pi) && ring.edge_count() == 2 && ring.vertex_count() == 1);
    // Half of the patch z = x * x over 0 <= x <= 2, 0 <= y <= 3, moved straight down: its four walls are planes.
    NurbsSurface patch = NurbsSurface::create(false, false, 2, 1, 3, 2, {Point(0, 0, 0), Point(0, 3, 0), Point(1, 0, 0), Point(1, 3, 0), Point(2, 0, 4), Point(2, 3, 4)});
    patch.set_domain(0, 0, 1), patch.set_domain(1, 0, 1);
    const BRep slab = brep_sweep::extrude(brep_sew::face(patch, {0.5, 1}, {0, 1}), Vector(0, 0, -10));
    const double length = std::sqrt(17.0) + std::asinh(4.0) / 4 - std::sqrt(5.0) / 2 - std::asinh(2.0) / 4;
    int planes = 0;
    for (const BRepFace& f : slab.m_faces)
        planes += slab.m_surfaces[f.surface_index].kind() == Surface::Kind::Plane;
    MINI_CHECK(measures(slab, 30, 6 * length + 80) && planes == 4);
    MINI_CHECK(throws([&] { brep_sew::face(patch, {0.5, 2}, {0, 1}); }));
}

MINI_TEST("BRep Sew", "Faces Of A Solid") {
    // A cylinder whose side is exchanged for the NURBS of the same cylinder.
    const BRep cylinder = BRep::create_cylinder(3, 4);
    std::vector<int> flat;
    for (int f = 0; f < cylinder.face_count(); ++f)
        if (cylinder.m_surfaces[cylinder.m_faces[f].surface_index].kind() == Surface::Kind::Plane)
            flat.push_back(f);
    MINI_CHECK(flat.size() == 2);
    const BRep sewn = brep_sew::solid({brep_sew::faces(cylinder, flat), brep_sew::face(Primitives::cylinder_surface(0, 0, 0, 3, 4))});
    MINI_CHECK(measures(sewn, 36 * pi, 42 * pi) && sewn.face_count() == 3 && sewn.edge_count() == 3);
    // A block under a Bezier patch: the patch, four upright walls on its rims and a floor.
    const double z[3][3] = {{4, 6, 4}, {6, 10, 6}, {4, 6, 4}};
    std::vector<Point> net;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            net.push_back(Point(5.0 * i, 5.0 * j, z[i][j]));
    const NurbsSurface patch = NurbsSurface::create(false, false, 2, 2, 3, 3, net);
    const BRep top = brep_sew::face(patch);
    std::vector<BRep> sheets{top, quad(Point(0, 0, 0), Point(10, 0, 0), Point(10, 10, 0), Point(0, 10, 0))};
    for (int e = 0; e < top.edge_count(); ++e) {
        const Curve rim = top.edge_curve(e);
        const Point a = rim.point_at(rim.domain().first), c = rim.point_at(rim.domain().second);
        sheets.push_back(brep_sweep::face({rim, Curve::line(c, Point(c[0], c[1], 0)), Curve::line(Point(c[0], c[1], 0), Point(a[0], a[1], 0)), Curve::line(Point(a[0], a[1], 0), a)}));
    }
    const BRep block = brep_sew::solid(sheets);
    // The mean height of a Bezier patch over an even grid is the mean of its control heights: 50 / 9.
    MINI_CHECK(brep_check::check(block).valid() && block.face_count() == 6 && block.edge_count() == 12 && std::abs(block.volume_exact(1e-9) - 100 * 50.0 / 9) < 1e-5);
}
