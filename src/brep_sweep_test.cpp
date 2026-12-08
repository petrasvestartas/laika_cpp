#include "bop.h"
#include "brep_area.h"
#include "brep_check.h"
#include "brep_sew.h"
#include "brep_sweep.h"
#include "mini_test.h"
#include "xform.h"
#include <cmath>
#include <map>
#include <stdexcept>

using namespace laika_cpp;
using namespace laika_cpp::mini_test;

namespace {

const double pi = 3.14159265358979323846;

/// A valid solid of this volume and area, each to a relative 1e-8.
bool measures(const BRep& b, double volume, double area) {
    return brep_check::check(b).valid() && b.is_solid() && std::abs(b.volume_exact(1e-9) - volume) <= 1e-8 * volume && std::abs(brep_area::area(b) - area) <= 1e-8 * area;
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

Curve circle_xy(double x, double y, double r) {
    return Curve::circle(Point(x, y, 0), Vector(1, 0, 0), Vector(0, 1, 0), r);
}

/// The points (x, z) as a polygon of the xz plane.
std::vector<Curve> xz(const std::vector<std::array<double, 2>>& points) {
    std::vector<Point> p;
    for (const auto& q : points)
        p.push_back(Point(q[0], 0, q[1]));
    return brep_sweep::polygon(p);
}

const Point O(0, 0, 0);
const Vector Z(0, 0, 1);

}

MINI_TEST("BRep Sweep", "Area Of Primitives") {
    MINI_CHECK(std::abs(brep_area::area(BRep::create_box(2, 3, 4)) - 52) < 52e-10);
    MINI_CHECK(std::abs(brep_area::area(BRep::create_cylinder(2, 5)) - 28 * pi) < 28e-10 * pi);
    MINI_CHECK(std::abs(brep_area::area(BRep::create_sphere(3)) - 36 * pi) < 36e-10 * pi);
    MINI_CHECK(std::abs(brep_area::area(BRep::create_cone(3, 4)) - 24 * pi) < 24e-10 * pi);
    MINI_CHECK(std::abs(brep_area::area(BRep::create_torus(5, 2)) - 40 * pi * pi) < 40e-10 * pi * pi);
    MINI_CHECK(std::abs(brep_area::area(BRep::create_block_with_hole(4, 4, 2, 1)) - (64 - 2 * pi + 4 * pi)) < 1e-8);
}

MINI_TEST("BRep Sweep", "Face") {
    const BRep square = brep_sweep::face(brep_sweep::polygon({Point(0, 0, 0), Point(2, 0, 0), Point(2, 2, 0), Point(0, 2, 0)}), {{circle_xy(1, 1, 0.5)}});
    MINI_CHECK(square.face_count() == 1 && square.solid_count() == 0 && square.m_faces[0].wires.size() == 2);
    MINI_CHECK(std::abs(brep_area::area(square) - (4 - 0.25 * pi)) < 1e-9);
    const Curve bulge = brep_sweep::arc(Point(1, 0, 0), Point(0, 1, 0), Point(-1, 0, 0));
    MINI_CHECK(bulge.kind() == Curve::Kind::Circle && std::abs(bulge.radius() - 1) < 1e-14 && bulge.point_at(bulge.domain().second).distance(Point(-1, 0, 0)) < 1e-14);
    MINI_CHECK(std::abs(brep_area::area(brep_sweep::face({bulge, Curve::line(Point(-1, 0, 0), Point(1, 0, 0))})) - 0.5 * pi) < 1e-9);
    MINI_CHECK(throws([] { brep_sweep::face({Curve::line(Point(0, 0, 0), Point(1, 0, 0)), Curve::line(Point(1, 0, 0), Point(1, 1, 0))}); }));
    MINI_CHECK(throws([] { brep_sweep::face(brep_sweep::polygon({Point(0, 0, 0), Point(1, 0, 0), Point(1, 1, 1), Point(0, 1, 0)})); }));
    MINI_CHECK(throws([] { brep_sweep::face(brep_sweep::polygon({Point(0, 0, 0), Point(1, 1, 0), Point(1, 0, 0), Point(0, 1, 0)})); }));
}

MINI_TEST("BRep Sweep", "Extrude") {
    const std::vector<Point> l{Point(0, 0, 0), Point(20, 0, 0), Point(20, 5, 0), Point(5, 5, 0), Point(5, 15, 0), Point(0, 15, 0)};
    const BRep prism = brep_sweep::extrude(brep_sweep::face(brep_sweep::polygon(l)), Vector(0, 0, 8));
    MINI_CHECK(measures(prism, 150 * 8, 2 * 150 + 70 * 8) && prism.face_count() == 8 && count(prism, Surface::Kind::Plane) == 8);
    // Downward and from an outline given clockwise: the same solid.
    std::vector<Point> clockwise(l.rbegin(), l.rend());
    MINI_CHECK(measures(brep_sweep::extrude(brep_sweep::face(brep_sweep::polygon(clockwise)), Vector(0, 0, -8)), 150 * 8, 2 * 150 + 70 * 8));
    // Aslant: the volume is the base times the height, each side a parallelogram.
    const BRep aslant = brep_sweep::extrude(brep_sweep::face(brep_sweep::polygon({Point(0, 0, 0), Point(2, 0, 0), Point(2, 3, 0), Point(0, 3, 0)})), Vector(1, 0, 4));
    MINI_CHECK(measures(aslant, 24, 12 + 2 * 3 * std::sqrt(17.0) + 2 * 2 * 4));

    const BRep cylinder = brep_sweep::extrude(brep_sweep::face({circle_xy(1, 2, 3)}), Vector(0, 0, 5));
    MINI_CHECK(measures(cylinder, 45 * pi, 18 * pi + 30 * pi) && cylinder.face_count() == 3 && count(cylinder, Surface::Kind::Cylinder) == 1);
    MINI_CHECK(measures(brep_sweep::extrude(brep_sweep::face({circle_xy(1, 2, 3)}), Vector(0, 0, -5)), 45 * pi, 48 * pi));

    // A slot: two half circles joined by lines, and a round hole through it.
    const std::vector<Curve> slot{Curve::line(Point(-4, -2, 0), Point(4, -2, 0)), brep_sweep::arc(Point(4, -2, 0), Point(6, 0, 0), Point(4, 2, 0)),
        Curve::line(Point(4, 2, 0), Point(-4, 2, 0)), brep_sweep::arc(Point(-4, 2, 0), Point(-6, 0, 0), Point(-4, -2, 0))};
    const BRep plate = brep_sweep::extrude(brep_sweep::face(slot, {{circle_xy(0, 0, 1)}}), Vector(0, 0, 3));
    const double base = 32 + 4 * pi - pi;
    MINI_CHECK(measures(plate, base * 3, 2 * base + (16 + 4 * pi + 2 * pi) * 3) && count(plate, Surface::Kind::Cylinder) == 3 && plate.face_count() == 7);

    // An ellipse keeps a surface of extrusion; its area is the perimeter (Ramanujan would not do: integrated here) times the height.
    const BRep elliptic = brep_sweep::extrude(brep_sweep::face({Curve::ellipse(O, Vector(1, 0, 0), Vector(0, 1, 0), 5, 3)}), Vector(0, 0, 10));
    MINI_CHECK(brep_check::check(elliptic).valid() && count(elliptic, Surface::Kind::Extrusion) == 1 && std::abs(elliptic.volume_exact(1e-9) - 150 * pi) < 150e-8 * pi);
    MINI_CHECK(std::abs(brep_area::area(elliptic) - (30 * pi + 10 * 25.526998863398131)) < 1e-6);

    // The periodic quadratic B-spline on a square: four parabolic arcs, the square less a third of each corner's 10 x 10.
    const NurbsCurve rounded = NurbsCurve::create(true, 2, {Point(10, 10, 0), Point(-10, 10, 0), Point(-10, -10, 0), Point(10, -10, 0)});
    const BRep spline = brep_sweep::extrude(brep_sweep::face({Curve(rounded)}), Vector(0, 0, 10));
    MINI_CHECK(brep_check::check(spline).valid() && spline.is_solid() && std::abs(spline.volume_exact(1e-9) - 10000.0 / 3) < 1e-4);
    MINI_CHECK(throws([] { brep_sweep::extrude(brep_sweep::face({circle_xy(0, 0, 1)}), Vector(1, 0, 0)); }));
    MINI_CHECK(throws([&] { brep_sweep::extrude(prism, Vector(0, 0, 1)); }));
}

MINI_TEST("BRep Sweep", "Revolve") {
    const BRep section = brep_sweep::face(xz({{6, 0}, {10, 0}, {10, 4}, {6, 4}}));
    const BRep washer = brep_sweep::revolve(section, O, Z);
    MINI_CHECK(measures(washer, 256 * pi, 256 * pi) && washer.face_count() == 4 && count(washer, Surface::Kind::Cylinder) == 2 && count(washer, Surface::Kind::Plane) == 2);
    const BRep sector = brep_sweep::revolve(section, O, Z, 0.5 * pi);
    MINI_CHECK(measures(sector, 64 * pi, 64 * pi + 32) && sector.face_count() == 6);
    // The other way round, and about an axis that does not pass through the origin.
    MINI_CHECK(measures(brep_sweep::revolve(section, O, Z, -0.75 * pi), 96 * pi, 96 * pi + 32));
    MINI_CHECK(measures(brep_sweep::revolve(section, Point(5, 0, 0), Vector(0, 0, -1), 2 * pi), pi * (25 - 1) * 4, 2 * pi * 24 + 2 * pi * 6 * 4));

    // A triangle with a side on the axis: a cone and its base, the apex a pole.
    const BRep cone = brep_sweep::revolve(brep_sweep::face(xz({{0, 0}, {3, 0}, {0, 4}})), O, Z);
    MINI_CHECK(measures(cone, 12 * pi, 24 * pi) && cone.face_count() == 2 && count(cone, Surface::Kind::Cone) == 1);
    MINI_CHECK(measures(brep_sweep::revolve(brep_sweep::face(xz({{0, 0}, {3, 0}, {0, 4}})), O, Z, pi / 3), 2 * pi, 4 * pi + 12));
    // A frustum and a double cone, each line its own cone.
    MINI_CHECK(measures(brep_sweep::revolve(brep_sweep::face(xz({{0, 0}, {5, 0}, {2, 6}, {0, 6}})), O, Z), 78 * pi, 29 * pi + 7 * pi * std::sqrt(45.0)));
    MINI_CHECK(measures(brep_sweep::revolve(brep_sweep::face(xz({{0, -4}, {3, 0}, {0, 4}})), O, Z), 24 * pi, 30 * pi));

    // A half disk about its diameter: a sphere; a quarter of it: an orange segment with two flat sides.
    const std::vector<Curve> half{brep_sweep::arc(Point(0, 0, -5), Point(5, 0, 0), Point(0, 0, 5)), Curve::line(Point(0, 0, 5), Point(0, 0, -5))};
    const BRep ball = brep_sweep::revolve(brep_sweep::face(half), O, Z);
    MINI_CHECK(measures(ball, 500 * pi / 3, 100 * pi) && ball.face_count() == 1 && count(ball, Surface::Kind::Sphere) == 1);
    MINI_CHECK(measures(brep_sweep::revolve(brep_sweep::face(half), O, Z, 0.5 * pi), 125 * pi / 3, 25 * pi + 25 * pi));

    // A disk off the axis: a torus, whole and half.
    const Curve tube = Curve::circle(Point(10, 0, 0), Vector(1, 0, 0), Vector(0, 0, 1), 2);
    const BRep torus = brep_sweep::revolve(brep_sweep::face({tube}), O, Z);
    MINI_CHECK(measures(torus, 80 * pi * pi, 80 * pi * pi) && torus.face_count() == 1 && count(torus, Surface::Kind::Torus) == 1);
    MINI_CHECK(measures(brep_sweep::revolve(brep_sweep::face({tube}), O, Z, pi), 40 * pi * pi, 40 * pi * pi + 8 * pi));

    // A lemon (brep-bench geometry/lemon): the segment of the disk about (-3, 0, 0) beyond the axis, a surface of revolution with two sharp poles.
    const double theta = std::acos(0.6);
    const BRep lemon = brep_sweep::revolve(brep_sweep::face({brep_sweep::arc(Point(0, 0, -4), Point(2, 0, 0), Point(0, 0, 4)), Curve::line(Point(0, 0, 4), Point(0, 0, -4))}), O, Z);
    MINI_CHECK(measures(lemon, 2 * pi * (236.0 / 3 - 75 * theta), 20 * pi * (4 - 3 * theta)) && count(lemon, Surface::Kind::Revolution) == 1);

    // A paraboloid x^2 + y^2 = 8 z up to z = 8 (geometry/paraboloid) and a hyperboloid of one sheet (geometry/hyperboloid).
    const Curve parabola = Curve::parabola(O, Vector(0, 0, 1), Vector(1, 0, 0), 2, 0, 8);
    const BRep paraboloid = brep_sweep::revolve(brep_sweep::face({parabola, Curve::line(Point(8, 0, 8), Point(0, 0, 8)), Curve::line(Point(0, 0, 8), O)}), O, Z);
    MINI_CHECK(measures(paraboloid, 256 * pi, 32 * pi / 3 * (5 * std::sqrt(5.0) - 1) + 64 * pi) && paraboloid.face_count() == 2);
    const double reach = std::asinh(1.0);
    const Curve hyperbola = Curve::hyperbola(O, Vector(1, 0, 0), Vector(0, 0, 1), 4, 6, -reach, reach);
    const double r = 4 * std::sqrt(2.0);
    const BRep hyperboloid = brep_sweep::revolve(brep_sweep::face({hyperbola, Curve::line(Point(r, 0, 6), Point(0, 0, 6)), Curve::line(Point(0, 0, 6), Point(0, 0, -6)), Curve::line(Point(0, 0, -6), Point(r, 0, -6))}), O, Z);
    MINI_CHECK(brep_check::check(hyperboloid).valid() && std::abs(hyperboloid.volume_exact(1e-9) - 256 * pi) < 256e-8 * pi);
    MINI_CHECK(std::abs(brep_area::area(hyperboloid) - 564.4508882371365) < 1e-6);

    // A half disk square to its way, thin and far from the axis: the angle times its moment about its diameter.
    const BRep far = brep_sweep::revolve(brep_sweep::face({brep_sweep::arc(Point(20, 0, -0.5), Point(20, 0.5, 0), Point(20, 0, 0.5)), Curve::line(Point(20, 0, 0.5), Point(20, 0, -0.5))}), O, Z, 7 * pi / 9);
    MINI_CHECK(brep_check::check(far).valid() && far.is_solid() && std::abs(far.volume_exact(1e-9) - 7 * pi / 108) < 1e-8);

    MINI_CHECK(throws([] { brep_sweep::revolve(brep_sweep::face(xz({{-1, 0}, {3, 0}, {3, 4}})), O, Z); }));
    MINI_CHECK(throws([] { brep_sweep::revolve(brep_sweep::face({circle_xy(5, 0, 1)}), O, Z); }));
}

MINI_TEST("BRep Sweep", "Loft") {
    const auto square = [](double half, double z, double turn = 0.0) {
        std::vector<Point> p;
        for (int i = 0; i < 4; ++i)
            p.push_back(Point(half * std::sqrt(2.0) * std::cos(turn + pi / 4 + i * pi / 2), half * std::sqrt(2.0) * std::sin(turn + pi / 4 + i * pi / 2), z));
        return p;
    };
    // A frustum of a square pyramid, section to section and rail to rail: six planes either way.
    const BRep frustum = brep_sweep::loft(brep_sweep::polygon(square(2, 0)), brep_sweep::polygon(square(1, 3)));
    MINI_CHECK(measures(frustum, 28, 20 + 12 * std::sqrt(10.0)) && count(frustum, Surface::Kind::Plane) == 6);
    std::vector<Curve> rails, twisted;
    for (int i = 0; i < 4; ++i) {
        rails.push_back(Curve::line(square(2, 0)[i], square(1, 3)[i]));
        twisted.push_back(Curve::line(square(2, 0)[i], square(1, 3, pi / 4)[i]));
    }
    const BRep skinned = brep_sweep::skin(rails);
    MINI_CHECK(measures(skinned, 28, 20 + 12 * std::sqrt(10.0)) && count(skinned, Surface::Kind::Plane) == 6);
    // Rails that meet in an apex: a pyramid of four triangles on its base.
    std::vector<Curve> ridges;
    for (int i = 0; i < 4; ++i)
        ridges.push_back(Curve::line(square(2, 0)[i], Point(0, 0, 3)));
    const BRep pyramid = brep_sweep::skin(ridges);
    MINI_CHECK(measures(pyramid, 16, 16 + 8 * std::sqrt(13.0)) && pyramid.face_count() == 5);
    // The top turned an eighth: four ruled sides, and a middle section of area 5 + 2 sqrt(2) (Simpson's rule is exact for a ruled solid).
    const BRep duct = brep_sweep::skin(twisted);
    MINI_CHECK(brep_check::check(duct).valid() && count(duct, Surface::Kind::Nurbs) == 4 && std::abs(duct.volume_exact(1e-9) - (16 + 4 * (5 + 2 * std::sqrt(2.0)) + 4) / 2) < 1e-7);
    // A cone as the loft of a circle to its apex: four fans with a pole each.
    std::vector<Curve> arcs, apex;
    for (int i = 0; i < 4; ++i) {
        arcs.push_back(Curve::circle(Point(0, 0, 0), Vector(1, 0, 0), Vector(0, 1, 0), 3, i * pi / 2, (i + 1) * pi / 2));
        apex.push_back(brep_sweep::point(Point(0, 0, 4)));
    }
    const BRep cone = brep_sweep::loft(arcs, apex);
    MINI_CHECK(measures(cone, 12 * pi, 24 * pi) && cone.face_count() == 5);
    // A square to a circle: a triangle from each side to the circle, a fan from each corner to a quarter of it.
    std::vector<Curve> lower, upper;
    for (int i = 0; i < 4; ++i) {
        const double a = i * pi / 2;
        const Point touch(15 * std::cos(a), 15 * std::sin(a), 30), next(15 * std::cos(a + pi / 2), 15 * std::sin(a + pi / 2), 30);
        lower.push_back(Curve::line(square(20, 0, -pi / 2)[i], square(20, 0)[i]));
        upper.push_back(brep_sweep::point(touch));
        lower.push_back(brep_sweep::point(square(20, 0)[i]));
        upper.push_back(brep_sweep::arc(touch, Point(15 * std::cos(a + pi / 4), 15 * std::sin(a + pi / 4), 30), next));
    }
    const BRep transition = brep_sweep::loft(lower, upper);
    MINI_CHECK(brep_check::check(transition).valid() && transition.face_count() == 10 && std::abs(transition.volume_exact(1e-9) - (28000 + 2250 * pi)) < 1e-4);
    MINI_CHECK(throws([&] { brep_sweep::loft(arcs, {apex[0]}); }));
}

MINI_TEST("BRep Sweep", "Along A Path") {
    const std::vector<Curve> bar = brep_sweep::polygon({Point(0, -1, -1), Point(0, 1, -1), Point(0, 1, 1), Point(0, -1, 1)});
    const Curve disc = Curve::circle(Point(0, 0, 0), Vector(0, 1, 0), Vector(0, 0, 1), 1);
    const Point a(0, 0, 0), b(10, 0, 0), c(10, 10, 0), d(0, 10, 0);
    // One arc: a quarter of a torus.
    const BRep quarter = brep_sweep::along(brep_sweep::face({disc}), {Curve::circle(Point(0, 5, 0), Vector(0, -1, 0), Vector(1, 0, 0), 5, 0, pi / 2)});
    MINI_CHECK(measures(quarter, 2.5 * pi * pi, 5 * pi * pi + 2 * pi) && count(quarter, Surface::Kind::Torus) == 1);
    // A run, a quarter bend and a run, tangent throughout: cylinder, torus, cylinder under one pair of caps.
    const BRep bend = brep_sweep::along(brep_sweep::face({disc}), {Curve::line(a, b), Curve::circle(Point(10, 5, 0), Vector(0, -1, 0), Vector(1, 0, 0), 5, 0, pi / 2), Curve::line(Point(15, 5, 0), Point(15, 9, 0))});
    const double length = 14 + 2.5 * pi;
    MINI_CHECK(measures(bend, pi * length, 2 * pi * length + 2 * pi) && bend.face_count() == 5);
    // A square bar and a round one mitered round a right corner, and a bar mitered round a square into a frame.
    const BRep elbow = brep_sweep::along(brep_sweep::face(bar), {Curve::line(a, b), Curve::line(b, c)});
    MINI_CHECK(measures(elbow, 80, 168) && elbow.face_count() == 10 && count(elbow, Surface::Kind::Plane) == 10);
    const BRep pipe = brep_sweep::along(brep_sweep::face({disc}), {Curve::line(a, b), Curve::line(b, c), Curve::line(c, Point(10, 10, 10))});
    MINI_CHECK(measures(pipe, 30 * pi, 62 * pi) && pipe.face_count() == 5);
    const BRep frame = brep_sweep::along(brep_sweep::face(bar), {Curve::line(a, b), Curve::line(b, c), Curve::line(c, d), Curve::line(d, a)});
    MINI_CHECK(measures(frame, 160, 320) && frame.face_count() == 16);
    MINI_CHECK(throws([&] { brep_sweep::along(brep_sweep::face(bar), {Curve::line(a, b), Curve::line(b, a)}); }));
    MINI_CHECK(throws([&] { brep_sweep::along(brep_sweep::face(bar), {Curve::line(a, b), Curve::line(c, d)}); }));
}

MINI_TEST("BRep Sweep", "Solid Slid And Turned") {
    // A cube slid aslant: the cube and the three faces that lead, a prism each.
    const BRep cube = brep_sweep::slide(BRep::create_box(10, 10, 10), Vector(3, 4, 5));
    MINI_CHECK(measures(cube, 2200, 600 + 20 * (std::sqrt(41.0) + std::sqrt(34.0) + 5)));
    // A ball slid: cut along its great circle square to the slide, the half that leads sweeps a capsule.
    const BRep capsule = brep_sweep::slide(BRep::create_sphere(2), Vector(0, 0, 5));
    MINI_CHECK(measures(capsule, 32 * pi / 3 + 20 * pi, 36 * pi));
    // A cylinder slid across its axis: cut along the plane through its axis, a stadium prism.
    const BRep stadium = brep_sweep::slide(BRep::create_cylinder(2, 8), Vector(5, 0, 0));
    MINI_CHECK(measures(stadium, 32 * pi + 160, 40 * pi + 120));
    // A ball turned a quarter about an axis beside it: a quarter torus between two half balls.
    BRep ball = BRep::create_sphere(1);
    ball.transform(Xform::translation(5, 0, 0));
    const BRep sausage = brep_sweep::turn(ball, Point(0, 0, 0), Vector(0, 0, 1), pi / 2);
    MINI_CHECK(measures(sausage, 4 * pi / 3 + 2.5 * pi * pi, 4 * pi + 5 * pi * pi));
    BRep drum = BRep::create_cylinder(1, 2);
    drum.transform(Xform::translation(5, 0, -1));
    const BRep slot = brep_sweep::turn(drum, O, Z, pi / 2);
    MINI_CHECK(measures(slot, 12 * pi, 26 * pi) && count(slot, Surface::Kind::Revolution) == 0);
    MINI_CHECK(throws([&] { brep_sweep::slide(BRep::create_torus(5, 1), Vector(1, 0, 0)); }));
}

MINI_TEST("BRep Sweep", "Helix And Spline Paths") {
    const Curve helix = brep_sweep::spiral(O, Z, 5, 6 * pi, Point(10, 0, 0));
    const Vector t0 = Vector(0, 10, 5.0 / (2 * pi)).normalized();
    const Vector e1(1, 0, 0), e2 = t0.cross(e1);
    const BRep disk = brep_sweep::face({Curve::circle(Point(10, 0, 0), e1, e2, 1)});
    const double L = std::sqrt(3600 * pi * pi + 225);
    const BRep coil = brep_sweep::along(disk, {helix});
    MINI_CHECK(measures(coil, pi * L, 2 * pi * (L + 1)));
    const BRep rounded = brep_sweep::along(disk, {helix}, 1e-7, true);
    MINI_CHECK(measures(rounded, pi * (L + 4.0 / 3.0), 2 * pi * (L + 2)));

    // Pythagorean-hodograph cubics: exact arc lengths 52, 40, and 40.
    const Curve planar(NurbsCurve::create(false, 3, {O, Point(12, -16, 0), Point(32, -16, 0), Point(44, 0, 0)}));
    const Vector tp = Vector(3, -4, 0).normalized(), ep1(0, 0, 1), ep2 = tp.cross(ep1);
    const BRep planar_pipe = brep_sweep::along(brep_sweep::face({Curve::circle(O, ep1, ep2, 20)}), {planar});
    MINI_CHECK(measures(planar_pipe, 20800 * pi, 2880 * pi));
    MINI_CHECK(throws([&] { brep_sweep::along(brep_sweep::face({Curve::circle(O, ep1, ep2, 30)}), {planar}); }));

    const Curve twisted(NurbsCurve::create(false, 3, {O, Point(12, 16, 0), Point(26, 8, 0), Point(24, 0, 16)}));
    const Vector tt = Vector(3, 4, 0).normalized(), et1(0, 0, 1), et2 = tt.cross(et1);
    const BRep twisted_pipe = brep_sweep::along(brep_sweep::face({Curve::circle(O, et1, et2, 8)}), {twisted});
    MINI_CHECK(measures(twisted_pipe, 2560 * pi, 768 * pi));

    const Curve rail(NurbsCurve::create(false, 3, {O, Point(16, 12, 0), Point(18, 26, 0), Point(12, 34, 0)}));
    const Vector u(-0.6, 0.8, 0), v(0, 0, 1);
    const BRep sq = brep_sweep::face(brep_sweep::polygon({O - u * 10 - v * 10, O + u * 10 - v * 10, O + u * 10 + v * 10, O - u * 10 + v * 10}));
    const BRep bar = brep_sweep::along(sq, {rail});
    MINI_CHECK(measures(bar, 16000, 4000) && count(bar, Surface::Kind::Plane) == 4);
}

MINI_TEST("BRep Sweep", "Solid Screwed") {
    BRep ball = BRep::create_sphere(1);
    ball.transform(Xform::translation(5, 0, 0));
    const BRep worm = brep_sweep::screw(ball, O, Z, 4, 2 * pi);
    const double L = std::sqrt(100 * pi * pi + 16);
    MINI_CHECK(measures(worm, pi * (L + 4.0 / 3.0), 2 * pi * (L + 2)));

    BRep big_ball = BRep::create_sphere(2);
    big_ball.transform(Xform::translation(1.5, 0, 0));
    MINI_CHECK(throws([&] { brep_sweep::screw(big_ball, O, Z, 1, 2 * pi); }));

    BRep tool = BRep::create_box(1, 1, 1);
    tool.transform(Xform::translation(3, 0, 2.5));
    const BRep rod = BRep::create_cylinder(5, 20);
    bop::Report report;
    const BRep cavity = bop::apply(rod, brep_sweep::screw(tool, O, Z, 4, 4 * pi), bop::Operation::Difference, 0.0, &report);
    MINI_CHECK(report.failure.empty() && brep_check::check(cavity).valid() && cavity.shell_count() == 2);
    MINI_CHECK(std::abs(cavity.volume_exact(1e-7) - 1522.316218895) < 1e-6 * 1522.316218895);
    MINI_CHECK(std::abs(brep_area::area(cavity) - 961.1374881545) < 1e-6 * 961.1374881545);
}

MINI_TEST("BRep Sweep", "Extrude And Revolve Up To Face") {
    // Orthogonal planar arm chosen ahead of a farther arm below it.
    BRep bracket = brep_sweep::extrude(brep_sweep::face(xz({{0, 0}, {40, 0}, {40, 6}, {6, 6}, {6, 24}, {40, 24}, {40, 30}, {0, 30}})), Vector(0, 20, 0));
    bracket.transform(Xform::translation(0, -10, 0));
    const BRep hole_profile = brep_sweep::face({Curve::circle(Point(28, 0, 30), Vector(1, 0, 0), Vector(0, 1, 0), 4)});
    const BRep plug = brep_sweep::extrude_to(hole_profile, Vector(0, 0, -1), bracket);
    MINI_CHECK(measures(plug, 96 * pi, 80 * pi));

    // Square extruded down onto a horizontal cylinder of radius 10 along X.
    BRep cyl = BRep::create_cylinder(10, 40);
    cyl.transform(Xform::translation(-20, 0, 0) * Xform::rotation_y(pi / 2));
    const BRep sq = brep_sweep::face(brep_sweep::polygon({Point(-3, -3, 15), Point(3, -3, 15), Point(3, 3, 15), Point(-3, 3, 15)}));
    const BRep pad = brep_sweep::extrude_to(sq, Vector(0, 0, -1), cyl);
    const double pad_v = 6 * (90 - (3 * std::sqrt(91.0) + 100 * std::asin(0.3)));
    MINI_CHECK(brep_check::check(pad).valid() && pad.is_solid() && std::abs(pad.volume_exact(1e-8) - pad_v) <= 1e-7 * pad_v);

    // Circular disk extruded up to the inner sphere (R = 18) of a dome.
    BRep outer = BRep::create_sphere(20), inner = BRep::create_sphere(18), half = BRep::create_box(60, 60, 30);
    half.transform(Xform::translation(0, 0, -15));
    const BRep dome = bop::apply(bop::apply(outer, inner, bop::Operation::Difference), half, bop::Operation::Difference);
    const BRep post = brep_sweep::extrude_to(brep_sweep::face({circle_xy(0, 0, 3)}), Z, dome);
    const double z1 = std::sqrt(315.0), h = 18 - z1;
    MINI_CHECK(measures(post, 9 * pi * z1 + pi * h * h * (54 - h) / 3, 9 * pi + 6 * pi * z1 + 36 * pi * h));

    // Rib revolved up to an axial stop at 120 degrees, and up to an offset wall y = 4.
    BRep stop = brep_sweep::revolve(brep_sweep::face(xz({{0, 0}, {25, 0}, {25, 10}, {0, 10}})), O, Z, pi / 12);
    stop.transform(Xform::rotation_z(2 * pi / 3));
    const BRep rib = brep_sweep::revolve_to(brep_sweep::face(xz({{5, 0}, {20, 0}, {20, 4}, {5, 4}})), O, Z, stop);
    MINI_CHECK(measures(rib, 500 * pi, 120 + 950 * pi / 3));

    BRep wall = BRep::create_box(30, 4, 10);
    wall.transform(Xform::translation(0, 6, 5));
    const BRep fin = brep_sweep::revolve_to(brep_sweep::face(xz({{5, 0}, {8, 0}, {8, 2}, {5, 2}})), O, Z, wall);
    const double fin_v = 64 * (pi / 6) + 4 * std::sqrt(48.0) - 25 * std::asin(0.8) - 12;
    MINI_CHECK(brep_check::check(fin).valid() && fin.is_solid() && std::abs(fin.volume_exact(1e-8) - fin_v) <= 1e-7 * fin_v);
}

MINI_TEST("BRep Sweep", "Swung Drum Planar Slot") {
    const BRep ring = brep_sweep::revolve(brep_sweep::face(xz({{8, -1}, {12, -1}, {12, 1}, {8, 1}})), O, Z, pi / 3);
    BRep drum = BRep::create_cylinder(1, 1);
    drum.transform(Xform::rotation_z(-140 * pi / 180) * Xform::translation(10, 0, -0.5));
    bop::Report report;
    const BRep slotted = bop::apply(ring, brep_sweep::turn(drum, O, Z, 170 * pi / 180), bop::Operation::Difference, 0.0, &report);
    MINI_CHECK(report.failure.empty() && slotted.face_count() == 11 && count(slotted, Surface::Kind::Plane) == 6 && count(slotted, Surface::Kind::Cylinder) == 5);
    MINI_CHECK(measures(slotted, 137 * pi / 6, 52 * pi + 14));
}

MINI_TEST("BRep Sweep", "Turn Enclosing Axis And Scaled Screw") {
    BRep ball = BRep::create_sphere(2);
    ball.transform(Xform::translation(1, 0, 0));
    const BRep swung_ball = brep_sweep::turn(ball, O, Z, 2 * pi / 3);
    MINI_CHECK(brep_check::check(swung_ball).valid() && swung_ball.is_solid());
    MINI_CHECK(std::abs(swung_ball.volume_exact(1e-7) - 59.3331943493) < 1e-4);
    MINI_CHECK(std::abs(brep_area::area(swung_ball) - 75.5328704563) < 1e-4);

    BRep tool100 = BRep::create_box(100, 100, 100);
    tool100.transform(Xform::translation(300, 0, 250));
    const BRep screwed100 = brep_sweep::screw(tool100, O, Z, 400, 2 * pi / 3);
    MINI_CHECK(brep_check::check(screwed100).valid() && screwed100.is_solid());
}

MINI_TEST("BRep Sweep", "Coons Fill Conical Spiral Hollow Skin And Round Corner Pipe") {
    // Bilinear Coons fill of four straight edges z = 5 + x y / 10 over [0, 10]^2.
    const std::array<Point, 4> top{Point(0, 0, 5), Point(10, 0, 5), Point(10, 10, 15), Point(0, 10, 5)};
    const std::array<Point, 4> low{Point(0, 0, 0), Point(10, 0, 0), Point(10, 10, 0), Point(0, 10, 0)};
    const std::vector<Curve> rim = brep_sweep::polygon({top[0], top[1], top[2], top[3]});
    std::vector<BRep> coons_sheets{brep_sweep::fill(rim), brep_sweep::face(brep_sweep::polygon({low[0], low[3], low[2], low[1]}))};
    for (int i = 0; i < 4; ++i) {
        const int j = (i + 1) % 4;
        NurbsCurve rev = rim[i].nurbs();
        rev.reverse();
        coons_sheets.push_back(brep_sweep::face({Curve::line(low[i], low[j]), Curve::line(low[j], top[j]), Curve(rev), Curve::line(top[i], low[i])}));
    }
    const BRep coons_solid = brep_sew::solid(coons_sheets);
    const double coons_I = std::sqrt(3.0) / 3.0 + (2.0 / 3.0) * std::log(2.0 + std::sqrt(3.0)) - pi / 18.0;
    MINI_CHECK(measures(coons_solid, 750.0, 400.0 + 100.0 * coons_I));

    // Tapering square column on four conical spirals (side 30 -> 10 over z = 0..40, half turn).
    std::vector<Curve> taper_rails;
    for (const Point& p : {Point(15, -15, 0), Point(15, 15, 0), Point(-15, 15, 0), Point(-15, -15, 0)})
        taper_rails.push_back(brep_sweep::spiral(O, Z, 80.0, pi, p, -20.0 * std::sqrt(2.0)));
    const BRep tapered = brep_sweep::skin(taper_rails);
    MINI_CHECK(brep_check::check(tapered).valid() && tapered.is_solid() && std::abs(tapered.volume_exact(1e-7) - 52000.0 / 3.0) < 1e-3);

    // Hollow narrowing bend: quarter turn of radius 30, outer half-width 9 -> 6, wall 2.
    const auto bend_ring = [&](double h0) {
        std::vector<Curve> r;
        for (const auto& [sr, sz] : std::vector<std::pair<double, double>>{{-1, -1}, {1, -1}, {1, 1}, {-1, 1}})
            r.push_back(brep_sweep::spiral(O, Z, -12.0 * sz, pi / 2.0, Point(30.0 + sr * h0, 0.0, sz * h0), -12.0 * sr));
        return r;
    };
    const BRep duct = brep_sweep::skin(bend_ring(9.0), {bend_ring(7.0)});
    MINI_CHECK(brep_check::check(duct).valid() && duct.is_solid() && std::abs(duct.volume_exact(1e-7) - 1560.0 * pi) < 1e-2);

    // Round-cornered circular pipe of radius 3 from (-30, 0, 0) -> (0, 0, 0) -> (0, 30, 0).
    const BRep disk = brep_sweep::face({Curve::circle(Point(-30, 0, 0), Vector(0, 1, 0), Vector(0, 0, 1), 3.0)});
    const BRep pipe = brep_sweep::along(disk, {Curve::line(Point(-30, 0, 0), O), Curve::line(O, Point(0, 30, 0))}, 1e-7, false, true);
    MINI_CHECK(measures(pipe, 549.0 * pi - 36.0, 387.0 * pi - 36.0));
}



