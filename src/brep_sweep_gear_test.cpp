#include "bop.h"
#include "brep_area.h"
#include "brep_check.h"
#include "brep_sweep.h"
#include "mini_test.h"
#include "xform.h"
#include <cmath>

using namespace laika_cpp;
using namespace laika_cpp::mini_test;

namespace {

const double pi = 3.14159265358979323846;

bool measures(const BRep& b, double volume, double area, double within) {
    return brep_check::check(b).valid() && b.is_solid() && std::abs(b.volume_exact(1e-9) - volume) <= within * volume && std::abs(brep_area::area(b) - area) <= within * area;
}

BRep prism(const std::vector<Point>& section, const Vector& length) {
    return brep_sweep::extrude(brep_sweep::face(brep_sweep::polygon(section)), length);
}

MINI_TEST("BRep Sweep", "Generate") {
    // A square bar on a planet carrier: brep-bench swept/square-on-a-planet-carrier, settled by three kernels.
    const BRep bar = prism({Point(4, -1, 0), Point(6, -1, 0), Point(6, 1, 0), Point(4, 1, 0)}, Vector(0, 0, 2));
    const auto planet = [](double t) { return Xform::rotation_z(t) * Xform::translation(5, 0, 0) * Xform::rotation_z(-3.0 * t) * Xform::translation(-5, 0, 0); };
    const BRep carried = brep_sweep::generate(bar, planet, 0.0, 2.0 * pi);
    MINI_CHECK(measures(carried, 155.3366775343, 282.1927120073, 1e-8));

    // A square slid along its diagonal is a hexagon; turned a quarter about its corner, a quarter disk between two half squares.
    const BRep square = prism({Point(0, 0, 0), Point(1, 0, 0), Point(1, 1, 0), Point(0, 1, 0)}, Vector(0, 0, 1));
    const BRep slid = brep_sweep::generate(square, [](double t) { return Xform::translation(t, t, 0); }, 0.0, 2.0);
    MINI_CHECK(measures(slid, 5.0, 2.0 * 5.0 + 4.0 + 4.0 * std::sqrt(2.0), 1e-9));
    const BRep turned = brep_sweep::generate(square, [](double t) { return Xform::rotation_z(t); }, 0.0, 0.5 * pi);
    MINI_CHECK(measures(turned, 1.0 + 0.5 * pi, 2.0 * (1.0 + 0.5 * pi) + 4.0 + std::sqrt(2.0) * 0.5 * pi, 1e-8));

    // No prism, or a motion out of its planes, is refused.
    bool refused = false;
    try {
        brep_sweep::generate(square, [](double t) { return Xform::translation(0, 0, t); }, 0.0, 1.0);
    } catch (const std::runtime_error&) {
        refused = true;
    }
    MINI_CHECK(refused);
}

MINI_TEST("BRep Sweep", "Generate Thread") {
    // A bar's end within reach of a rod, turned about the rod's axis while it rises 6s + 0.3s^2 at s turns: brep-bench swept/square-thread-at-a-growing-lead.
    const BRep bar = bop::apply(BRep::create_box(8, 16, 2).transformed(Xform::translation(8, 0, 0)), BRep::create_cylinder(6, 4).transformed(Xform::translation(0, 0, -2)), bop::Operation::Intersection);
    const auto risen = [](double t) { return Xform::translation(0, 0, 6 * t / (2 * pi) + 0.3 * t * t / (4 * pi * pi)) * Xform::rotation_z(t); };
    const BRep swept = brep_sweep::generate(bar, risen, -0.5 * pi, 7.0 * pi);
    // At radius r the bar spans 2 acos(4/r) and is 2 high, so a point is covered over a rise of 2 and of what the bar rises while it passes.
    const double turned = 7.5 * pi, rise = 24.675 + 1.48125, spans = 18.0 * std::acos(2.0 / 3.0) - 2.0 * std::sqrt(20.0);
    MINI_CHECK(brep_check::check(swept).valid() && swept.is_solid() && swept.face_count() == 16);
    MINI_CHECK(std::abs(swept.volume_exact(1e-9) - (20.0 * turned + (4.0 + 2.0 * rise) * spans)) < 1e-7);
    bop::Report report;
    const BRep rod = bop::apply(BRep::create_cylinder(5, 20), swept, bop::Operation::Difference, 0.0, &report);
    MINI_CHECK(report.failure.empty() && measures(rod, 1324.478271075, 808.437626175, 1e-7));
}

MINI_TEST("BRep Sweep", "Generate Pointed") {
    // A bevel pinion's tooth between two spheres about the apex, turned about x while its gear turns half as fast about z: brep-bench swept/straight-bevel-gear-cut-by-its-pinion.
    const double q = std::sqrt(5.0), far = 15.0 * q, lean = std::tan(pi / 9.0), inner = far - 11.0, outer = far + 1.5;
    const auto on = [&](double s, double u, double w) { return Point((2 * s - u) / q, w, (s + 2 * u) / q); };
    std::vector<Point> section;
    for (const auto& [u, side] : {std::pair{2.5, -1.0}, {2.5, 1.0}, {-2.5, 1.0}, {-2.5, -1.0}})
        section.push_back(Point(0, 0, 0) + (on(far, u, side * (0.5 * pi - u * lean)) - Point(0, 0, 0)) * 1.2);
    const BRep pyramid = brep_sweep::loft(std::vector<Curve>(4, brep_sweep::point(Point(0, 0, 0))), brep_sweep::polygon(section));
    const BRep shell = bop::apply(BRep::create_sphere(outer), BRep::create_sphere(inner), bop::Operation::Difference);
    const BRep tooth = bop::apply(pyramid, shell, bop::Operation::Intersection);
    const BRep swept = brep_sweep::generate(tooth, [](double t) { return Xform::rotation_z(0.5 * t) * Xform::rotation_x(t); }, -pi / 3.0, pi / 3.0);
    MINI_CHECK(brep_check::check(swept).valid() && swept.is_solid());
    // A cone from the apex between the spheres: both ends subtend the solid angle the volume gives.
    const double angle = 3.0 * swept.volume_exact(1e-9) / (outer * outer * outer - inner * inner * inner);
    int ends = 0;
    for (int f = 0; f < swept.face_count(); ++f) {
        const Surface& s = swept.m_surfaces[swept.m_faces[f].surface_index];
        if (s.kind() != Surface::Kind::Sphere)
            continue;
        ++ends;
        MINI_CHECK(std::abs(brep_area::face(swept, f) / (s.radius() * s.radius()) - angle) < 1e-8 * angle);
    }
    MINI_CHECK(ends == 2);
    // Cut from the gear's blank: the volume and area cadrs gives, to a relative 1e-10 here.
    const auto corner = [&](double s, double u) { return Point((2 * s - u) / q, 0, (s + 2 * u) / q); };
    const BRep blank = brep_sweep::revolve(brep_sweep::face(brep_sweep::polygon({corner(far, -2), corner(far, 6), corner(far - 10, 6), corner(far - 10, -2 * (far - 10) / far)})), Point(0, 0, 0), Vector(0, 0, 1));
    bop::Report report;
    const BRep gear = bop::apply(blank, swept, bop::Operation::Difference, 0.0, &report);
    MINI_CHECK(report.failure.empty() && measures(gear, 11803.804464511666, 5510.103282296842, 1e-8));

    std::vector<Point> in_sec, out_sec;
    for (const Point& p : section) {
        const double ri = (far - 12.0) / (1.2 * far), ro = (far + 2.0) / (1.2 * far);
        in_sec.push_back(Point(ri * p[0], ri * p[1], ri * p[2]));
        out_sec.push_back(Point(ro * p[0], ro * p[1], ro * p[2]));
    }
    const BRep frustum_tooth = brep_sweep::loft(brep_sweep::polygon(in_sec), brep_sweep::polygon(out_sec));
    const BRep swept_within = brep_sweep::generate_within(frustum_tooth, [](double t) { return Xform::rotation_z(0.5 * t) * Xform::rotation_x(t); }, -pi / 3.0, pi / 3.0, Point(0, 0, 0), far - 11.0, far + 1.5);
    bop::Report report2;
    const BRep gear2 = bop::apply(blank, swept_within, bop::Operation::Difference, 0.0, &report2);
    MINI_CHECK(report2.failure.empty() && measures(gear2, 11803.804464511666, 5510.103282296842, 1e-8));
}


MINI_TEST("BRep Sweep", "Hob") {
    // A worm wheel hobbed by its worm: brep-bench swept/worm-wheel-hobbed-by-its-worm, the volume and area cadrs gives.
    const BRep blank = brep_sweep::extrude(brep_sweep::face({Curve::circle(Point(0, 0, -6), Vector(1, 0, 0), Vector(0, 1, 0), 32)}), Vector(0, 0, 12));
    const BRep wheel = brep_sweep::hob(blank, Point(0, 0, 0), Vector(0, 0, 1), 30, Point(0, 40, 0), Vector(1, 0, 0), -20, 20, 2 * pi, 10, pi, 2.5, 2.5, pi / 9);
    MINI_CHECK(wheel.face_count() == 182 && measures(wheel, 34429.34922122754, 10356.511065918847, 1e-8));
    // A blank other than a disc is cut by the gear built a little past it: here the disc bored through, its area exact, its volume tessellated.
    bop::Report report;
    const BRep bore = brep_sweep::extrude(brep_sweep::face({Curve::circle(Point(0, 0, -7), Vector(1, 0, 0), Vector(0, 1, 0), 5)}), Vector(0, 0, 14));
    const BRep bored = bop::apply(blank, bore, bop::Operation::Difference, 0.0, &report);
    const BRep ring = brep_sweep::hob(bored, Point(0, 0, 0), Vector(0, 0, 1), 30, Point(0, 40, 0), Vector(1, 0, 0), -20, 20, 2 * pi, 10, pi, 2.5, 2.5, pi / 9);
    const double volume = 34429.34922122754 - 300 * pi, area = 10356.511065918847 + 70 * pi;
    MINI_CHECK(report.failure.empty() && brep_check::check(ring).valid() && std::abs(brep_area::area(ring) - area) <= 1e-8 * area && std::abs(ring.volume() - volume) <= 1e-3 * volume);
    // A helicon face gear and a spiroid face gear hobbed over a ring blank by cylindrical and conical worms: the volumes and areas cadrs gives.
    const BRep hel_blank = brep_sweep::revolve(brep_sweep::face(brep_sweep::polygon({Point(40, 0, -6), Point(52, 0, -6), Point(52, 0, 2), Point(40, 0, 2)})), Point(0, 0, 0), Vector(0, 0, 1));
    const BRep helicon = brep_sweep::hob(hel_blank, Point(0, 0, 0), Vector(0, 0, 1), 30, Point(0, 30, 10), Vector(1, 0, 0), 0, 52, 2 * pi, 10, pi, 2.5, 2.5, pi / 9, 0.0);
    MINI_CHECK(helicon.face_count() == 153 && measures(helicon, 18610.42262365402, 13235.171671251415, 1e-7));

    const BRep spi_blank = brep_sweep::revolve(brep_sweep::face(brep_sweep::polygon({Point(40, 0, -9), Point(52, 0, -9), Point(52, 0, -1.7), Point(40, 0, -0.3)})), Point(0, 0, 0), Vector(0, 0, 1));
    const BRep spiroid = brep_sweep::hob(spi_blank, Point(0, 0, 0), Vector(0, 0, 1), 30, Point(0, 30, 6), Vector(1, 0, 0), 0, 52, 2 * pi, 6, pi, 2.5, 2.5, pi / 9, pi / 36);
    MINI_CHECK(spiroid.face_count() == 183 && measures(spiroid, 19123.820876361762, 13497.013292381618, 1e-7));

    // A worm beside a disc on a cone, or a worm whose ends and core cut into a solid disc, is refused.
    for (double height : {0.0, 10.0}) {
        bool refused = false;
        try {
            brep_sweep::hob(blank, Point(0, 0, 0), Vector(0, 0, 1), 30, Point(0, 40 - height, height), Vector(1, 0, 0), -20, 20, 2 * pi, 10, pi, 2.5, 2.5, pi / 9, height > 0.0 ? 0.0 : pi / 36);
        } catch (const std::runtime_error&) {
            refused = true;
        }
        MINI_CHECK(refused);
    }
}

}
