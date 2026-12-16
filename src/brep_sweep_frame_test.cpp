#include "bop.h"
#include "brep_check.h"
#include "brep_sew.h"
#include "brep_sweep.h"
#include "mini_test.h"
#include "xform.h"
#include <cmath>
#include <stdexcept>

using namespace laika_cpp;
using namespace laika_cpp::mini_test;

namespace {

const double pi = 3.14159265358979323846;

Curve bezier(const std::vector<Point>& p) {
    return Curve(NurbsCurve::create_from_parameters(p, {1, 1, 1, 1}, {0, 1}, {4, 4}, 3));
}

const std::vector<Point> bend{Point(0, 0, 0), Point(10, 0, 0), Point(20, 20, 0), Point(30, 20, 0)};

BRep box(double x0, double y0, double z0, double x1, double y1, double z1) {
    BRep b = BRep::create_box(x1 - x0, y1 - y0, z1 - z0);
    b.transform(Xform::translation(0.5 * (x0 + x1), 0.5 * (y0 + y1), 0.5 * (z0 + z1)));
    return b;
}

/// A mill about the z axis from z = 0 to `top`: a cylinder of radius major + minor, its lower corner rounded to minor.
BRep mill(double major, double minor, double top) {
    const auto xz = [](double x, double z) { return Point(x, 0, z); };
    const double s = minor * std::sqrt(0.5);
    return brep_sweep::revolve(brep_sweep::face({Curve::line(xz(0, 0), xz(major, 0)), brep_sweep::arc(xz(major, 0), xz(major + s, minor - s), xz(major + minor, minor)),
                                                 Curve::line(xz(major + minor, minor), xz(major + minor, top)), Curve::line(xz(major + minor, top), xz(0, top)), Curve::line(xz(0, top), xz(0, 0))}),
                               Point(0, 0, 0), Vector(0, 0, 1));
}

double cut_volume(const BRep& block, const BRep& tool, bool& valid) {
    bop::Report report;
    const BRep left = bop::apply(block, tool, bop::Operation::Difference, 0.0, &report);
    valid = report.failure.empty() && left.is_solid() && brep_check::check(left).valid();
    return left.volume_exact(1e-9);
}

template <typename F>
bool throws(F f) {
    try {
        f();
    } catch (const std::runtime_error&) {
        return true;
    }
    return false;
}

}

MINI_TEST("BRep Sweep Frame", "Carry Prism") {
    // A key carried along a spline, cut from a block: the volume two other kernels agree on to twelve figures.
    const BRep swept = brep_sweep::carry(box(-1.5, -0.8, -1.5, 1.5, 0.8, 2.5), bezier(bend), Vector(0, 0, 1));
    MINI_CHECK(swept.is_solid() && brep_check::check(swept).valid());
    bool valid = false;
    MINI_CHECK(std::abs(cut_volume(box(-6, -6, -8, 36, 26, 0), swept, valid) - 10652.8799891) < 1e-6 && valid);
    // Along a quarter circle a box sweeps the ring sector out to its far corners; beyond either end, half the box and the sliver its far corner sweeps past it.
    const BRep ring = brep_sweep::carry(box(-1, -0.5, 0, 1, 0.5, 2), Curve::circle(Point(0, 10, 0), Vector(0, -1, 0), Vector(1, 0, 0), 10, 0, 0.5 * pi), Vector(0, 0, 1));
    const double outer = std::hypot(10.5, 1.0), lead = std::atan2(1.0, 10.5);
    const double area = 0.25 * pi * (outer * outer - 9.5 * 9.5) + 2 * (1.0 + 0.5 * outer * outer * lead - 0.5 * 10.5);
    MINI_CHECK(ring.is_solid() && brep_check::check(ring).valid() && std::abs(ring.volume_exact(1e-9) - 2 * area) < 1e-7);
    MINI_CHECK(throws([] { brep_sweep::carry(BRep::create_sphere(1), bezier(bend), Vector(0, 0, 1)); }));
    MINI_CHECK(throws([] { brep_sweep::carry(BRep::create_box(1, 1, 1), bezier({Point(0, 0, 0), Point(10, 0, 0), Point(20, 20, 5), Point(30, 20, 0)}), Vector(0, 0, 1)); }));
}

MINI_TEST("BRep Sweep Frame", "Carry Revolved") {
    // An upright mill sweeps, at each height, the region within its radius of the path: 2 r L + pi r^2 where the path bends wider than r.
    const Curve path = bezier(bend);
    const double length = path.nurbs().length(1e-12);
    const BRep drum = brep_sweep::carry(BRep::create_cylinder(2, 3), path, Vector(0, 0, 1));
    MINI_CHECK(drum.is_solid() && brep_check::check(drum).valid() && std::abs(drum.volume_exact(1e-9) - 3 * (4 * length + 4 * pi)) < 1e-6);
    const BRep nosed = brep_sweep::carry(mill(1.5, 0.5, 3), path, Vector(0, 0, 1));
    // The torus's heights add the integral of 2 r L + pi r^2 over r = 1.5 + 0.5 cos v, dz = 0.5 cos v dv.
    const double corner = 2 * length * (1.5 * 0.5 + 0.25 * pi / 4) + pi * (2.25 * 0.5 + 1.5 * 0.25 * pi / 2 + 0.125 * 2.0 / 3.0);
    MINI_CHECK(nosed.is_solid() && brep_check::check(nosed).valid() && std::abs(nosed.volume_exact(1e-9) - (2.5 * (4 * length + 4 * pi) + corner)) < 1e-6);
}

MINI_TEST("BRep Sweep Frame", "Carry Looping") {
    // Along a spline that crosses itself in a loop tighter than the mill, the rounded corner leaves a peak standing inside the loop: its volume as a raster of the distance to the path gives it.
    const BRep mill = brep_sweep::revolve(brep_sweep::face({Curve::line(Point(0, 0, -1.5), Point(1.5, 0, -1.5)), brep_sweep::arc(Point(1.5, 0, -1.5), Point(1.5 + 0.5 * std::sqrt(0.5), 0, -1 - 0.5 * std::sqrt(0.5)), Point(2, 0, -1)),
                                                            Curve::line(Point(2, 0, -1), Point(2, 0, 5)), Curve::line(Point(2, 0, 5), Point(0, 0, 5)), Curve::line(Point(0, 0, 5), Point(0, 0, -1.5))}),
                                          Point(0, 0, 0), Vector(0, 0, 1));
    const BRep swept = brep_sweep::carry(mill, bezier({Point(0, 0, 0), Point(30, 20, 0), Point(-10, 20, 0), Point(20, 0, 0)}), Vector(0, 0, 1));
    MINI_CHECK(swept.is_solid() && brep_check::check(swept).valid());
    bool valid = false;
    MINI_CHECK(std::abs(cut_volume(box(8.6, 9.6, -1.5, 11.4, 14.4, -1.2), swept, valid) - 0.0411616) < 1e-6 && valid);
    MINI_CHECK(std::abs(cut_volume(box(-10, -10, -8, 30, 25, 0), swept, valid) - 10956.9858) < 2e-3 && valid);
}

MINI_TEST("BRep Sweep Frame", "Carry Mill") {
    // A bull-nose mill leaning 30 degrees the way it goes, carried along a spline and cut from a block: the volume two other kernels agree on.
    BRep leaning = mill(1.5, 0.5, 3);
    leaning.transform(Xform::rotation_y(pi / 6));
    leaning.transform(Xform::translation(0, 0, -1));
    const BRep swept = brep_sweep::carry(leaning, bezier(bend), Vector(0, 0, 1));
    MINI_CHECK(swept.is_solid() && brep_check::check(swept).valid());
    bool valid = false;
    MINI_CHECK(std::abs(cut_volume(box(-6, -6, -8, 36, 26, 0), swept, valid) - 10507.5864133) < 1e-4 && valid);
    // Leaning back, its flat end leads: not swept.
    BRep back = mill(1.5, 0.5, 3);
    back.transform(Xform::rotation_y(-pi / 6));
    MINI_CHECK(throws([&] { brep_sweep::carry(back, bezier(bend), Vector(0, 0, 1)); }));
}

MINI_TEST("BRep Sweep Frame", "Carry Ring") {
    // A ring standing across a spline like a wheel, cut from a block: the volume another kernel builds. Its front and back halves sweep walls a little apart, so a sliver of the inner wall and a piece of the ring's flank bound the solid at either end: ten faces.
    BRep wheel = BRep::create_torus(1.5, 0.5);
    wheel.transform(Xform::rotation_x(pi / 2));
    wheel.transform(Xform::translation(0, 0, 0.5));
    const BRep swept = brep_sweep::carry(wheel, bezier(bend), Vector(0, 0, 1));
    MINI_CHECK(swept.is_solid() && swept.face_count() == 10 && brep_check::check(swept).valid());
    bool valid = false;
    MINI_CHECK(std::abs(cut_volume(box(-6, -6, -8, 36, 26, 0), swept, valid) - 10696.4617716) < 1e-4 && valid);
    // Along a line the two halves sweep one wall: the ring, its outline seen along the line (a 4 R r rectangle and a circle of radius r) times the way, and its hole, which the back half fills.
    const BRep straight = brep_sweep::carry(wheel, Curve::line(Point(0, 0, 0), Point(10, 0, 0)), Vector(0, 0, 1));
    MINI_CHECK(straight.is_solid() && straight.face_count() == 8 && brep_check::check(straight).valid());
    const double hole = pi * (2 * 0.5 * 2.25 - pi * 1.5 * 0.25 + 4.0 / 3.0 * 0.125);
    MINI_CHECK(std::abs(straight.volume_exact(1e-9) - (2 * pi * pi * 1.5 * 0.25 + 10 * (4 * 1.5 * 0.5 + pi * 0.25) + hole)) < 1e-6);
    // Where the path's bend grows and then lessens the two walls cross between its ends, and a ring whose axis lies along the path is no wheel: not swept.
    MINI_CHECK(throws([&] { brep_sweep::carry(wheel, bezier({Point(0, 0, 0), Point(8, 0, 0), Point(16, 8, 0), Point(16, 16, 0)}), Vector(0, 0, 1)); }));
    BRep along = BRep::create_torus(1.5, 0.5);
    along.transform(Xform::rotation_y(pi / 2));
    MINI_CHECK(throws([&] { brep_sweep::carry(along, bezier(bend), Vector(0, 0, 1)); }));
}

MINI_TEST("BRep Sweep Frame", "Drive") {
    // Slid aslant, a box sweeps itself and each leading face's area times the way along its normal.
    const BRep slid = brep_sweep::drive(box(0, 0, 0, 10, 6, 4), [](double t) { return Xform::translation(8 * t, 5 * t, 3 * t); }, 0, 1);
    MINI_CHECK(slid.is_solid() && brep_check::check(slid).valid() && std::abs(slid.volume_exact(1e-9) - 812) < 1e-6);
    // A tilted bar turned and screwed about an axis far beside it, as turn and screw sweep it.
    BRep bar = box(4, -1, 0, 6, 1, 3);
    bar.transform(Xform::rotation(Vector(1, 2, 0.5), 0.4));
    BRep far = bar;
    far.transform(Xform::translation(20, 0, 0));
    const BRep turned = brep_sweep::drive(far, [](double t) { return Xform::rotation_z(t); }, 0, 1.0);
    MINI_CHECK(turned.is_solid() && brep_check::check(turned).valid());
    MINI_CHECK(std::abs(turned.volume_exact(1e-9) - brep_sweep::turn(far, Point(0, 0, 0), Vector(0, 0, 1), 1.0).volume_exact(1e-9)) < 1e-6);
    const BRep screwed = brep_sweep::drive(far, [](double t) { return Xform::translation(0, 0, 0.5 * t) * Xform::rotation_z(t); }, 0, 1.0);
    MINI_CHECK(screwed.is_solid() && brep_check::check(screwed).valid());
    MINI_CHECK(std::abs(screwed.volume_exact(1e-9) - brep_sweep::screw(far, Point(0, 0, 0), Vector(0, 0, 1), pi, 1.0).volume_exact(1e-9)) < 1e-6);
    // Near the axis the bar passes back over what a face swept, and its leading and trailing parts meet along more than one line: self-trimmed to what turn and screw sweep.
    const BRep near_turned = brep_sweep::drive(bar, [](double t) { return Xform::rotation_z(t); }, 0, 2.0);
    MINI_CHECK(near_turned.is_solid() && brep_check::check(near_turned).valid());
    MINI_CHECK(std::abs(near_turned.volume_exact(1e-9) - brep_sweep::turn(bar, Point(0, 0, 0), Vector(0, 0, 1), 2.0).volume_exact(1e-9)) < 1e-5);
    const BRep near_screwed = brep_sweep::drive(bar, [](double t) { return Xform::translation(0, 0, 0.5 * t) * Xform::rotation_z(t); }, 0, 2.0);
    MINI_CHECK(near_screwed.is_solid() && brep_check::check(near_screwed).valid());
    MINI_CHECK(std::abs(near_screwed.volume_exact(1e-9) - brep_sweep::screw(bar, Point(0, 0, 0), Vector(0, 0, 1), pi, 2.0).volume_exact(1e-9)) < 1e-5);
    // A tumbling cube whose faces graze along lines through their middles and whose edge sheets cross themselves.
    const auto tumble = [](double t) { return Xform::translation(0, 0.5, 0.5) * Xform::rotation_x(-t) * Xform::translation(0, -0.5, -0.5) * Xform::translation(2, 0, 0) * Xform::rotation_z(t / 4) * Xform::translation(-2, 0, 0); };
    const BRep tumbled = brep_sweep::drive(box(2.4, -0.6, 1.4, 3.6, 0.6, 2.6), tumble, -75 * pi / 180, 75 * pi / 180);
    MINI_CHECK(tumbled.is_solid() && brep_check::check(tumbled).valid() && std::abs(tumbled.volume_exact(1e-9) - 11.099319390759) < 1e-6);
    // A hypoid pinion tooth driven across its mate's blank by two skew turns at once.
    const double r5 = std::sqrt(5.0), cone = 15 * r5, tan20 = std::tan(pi / 9);
    const Vector g(2 / r5, 0, 1 / r5), d(-1 / r5, 0, 2 / r5);
    const auto on = [&](double s, double u) { return Point(0, 0, 0) + g * s + d * u; };
    const BRep blank = brep_sweep::revolve(brep_sweep::face(brep_sweep::polygon({on(cone, -2), on(cone, 6), on(cone - 10, 6), on(cone - 10, -2 * (cone - 10) / cone)})), Point(0, 0, 0), Vector(0, 0, 1));
    const auto corner = [&](double u, double side, double far_r) {
        const Point p = Point(30, 0, 15) + d * u + Vector(0, 1, 0) * (side * (pi / 2 - u * tan20));
        return Point(p[0] * far_r / cone, p[1] * far_r / cone, p[2] * far_r / cone);
    };
    std::vector<Point> in, out;
    for (auto [u, side] : {std::pair{-2.5, -1.0}, std::pair{-2.5, 1.0}, std::pair{2.5, 1.0}, std::pair{2.5, -1.0}})
        in.push_back(corner(u, side, cone - 12)), out.push_back(corner(u, side, cone + 2));
    std::vector<BRep> sides{brep_sweep::face(brep_sweep::polygon(in)), brep_sweep::face(brep_sweep::polygon(out))};
    for (int i = 0; i < 4; ++i)
        sides.push_back(brep_sweep::face(brep_sweep::polygon({in[i], in[(i + 1) % 4], out[(i + 1) % 4], out[i]})));
    BRep tooth = brep_sew::solid(sides);
    tooth.transform(Xform::rotation_z(std::asin(24 / (75 - 5 * r5))));
    const auto hypoid = [](double t) { return Xform::rotation_z(7 * t / 15) * Xform::translation(0, 12, 0) * Xform::rotation_x(t) * Xform::translation(0, -12, 0); };
    const BRep swept_tooth = brep_sweep::drive(tooth, hypoid, -70 * pi / 180, 70 * pi / 180);
    MINI_CHECK(swept_tooth.is_solid() && brep_check::check(swept_tooth).valid());
    bool valid = false;
    MINI_CHECK(std::abs(cut_volume(blank, swept_tooth, valid) - 11792.2464578) < 1e-4 && valid);
    // A face that slides in its own plane, an empty span, and a solid that is no convex solid with flat faces.
    MINI_CHECK(throws([] { brep_sweep::drive(box(4, -1, 0, 6, 1, 3), [](double t) { return Xform::rotation_z(t); }, 0, 2.0); }));
    MINI_CHECK(throws([] { brep_sweep::drive(box(0, 0, 0, 2, 2, 2), [](double t) { return Xform::translation(t, t, t); }, 1, 1); }));
    MINI_CHECK(throws([] { brep_sweep::drive(BRep::create_cylinder(1, 2), [](double t) { return Xform::translation(t, 0, 0); }, 0, 1); }));
}
