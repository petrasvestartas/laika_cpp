#include "bop.h"
#include "brep_check.h"
#include "brep_sweep.h"
#include "brep_sweep_char.h"
#include "mini_test.h"
#include "xform.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

using namespace laika_cpp;
using namespace laika_cpp::mini_test;

namespace {

const double pi = 3.14159265358979323846;
const Point O(0, 0, 0);
const Vector Z(0, 0, 1);

/// The cylinder of a radius from a point along a vector.
BRep drum(double radius, const Point& from, const Vector& along) {
    BRep b = BRep::create_cylinder(radius, along.magnitude());
    const Vector d = along.normalized();
    b.transform(Xform::translation(from[0], from[1], from[2]) * Xform::rotation(Vector(-d[1], d[0], 0), std::atan2(std::hypot(d[0], d[1]), d[2])));
    return b;
}

/// A solid about z set about a direction at a point.
BRep set(BRep b, const Vector& d, const Point& p) {
    b.transform(Xform::translation(p[0], p[1], p[2]) * Xform::rotation(Vector(-d[1], d[0], 0), std::atan2(std::hypot(d[0], d[1]), d[2])));
    return b;
}

BRep cut(const BRep& a, const BRep& b) {
    bop::Report report;
    BRep result = bop::apply(a, b, bop::Operation::Difference, 0.0, &report);
    if (!report.failure.empty())
        throw std::runtime_error(report.failure);
    return result;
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

}

MINI_TEST("BRep Sweep Char", "Split Along Contact") {
    // A cylinder of radius 1.2 about the x axis under the screw about z rising 6 a turn: on its side the contact is x y + (3 / pi) z = 0.
    const BRep tool = drum(1.2, Point(4, 0, 0), Vector(8, 0, 0));
    const double c = 3 / pi;
    const auto velocity = [&](const Point& p) { return Z.cross(p - O) + Z * c; };
    std::vector<int> leading;
    bool sinks = false;
    const BRep split = brep_sweep::split_along_contact(tool, velocity, leading, 1e-7, &sinks);
    MINI_CHECK(brep_check::check(split).valid() && split.is_solid() && split.face_count() == 7 && leading.size() == 3);
    MINI_CHECK(std::abs(split.volume_exact(1e-9) - 1.44 * pi * 8) < 1e-8);
    int contacts = 0;
    double off = 0.0;
    for (int e = 0; e < split.edge_count(); ++e) {
        const Curve curve = split.edge_curve(e);
        if (curve.kind() != Curve::Kind::Nurbs)
            continue;
        ++contacts;
        const auto [t0, t1] = curve.domain();
        for (int k = 0; k <= 50; ++k) {
            const Point p = curve.point_at(t0 + (t1 - t0) * k / 50.0);
            // How far the point lies from the contact along the side, and from the side.
            off = std::max({off, std::abs(p[0] * p[1] + c * p[2]) / std::hypot(p[0], c), std::abs(std::hypot(p[1], p[2]) - 1.2)});
        }
    }
    MINI_CHECK(contacts == 2 && off < 1e-7);
    // The far end of the cylinder is swept twice: no shell is made of it.
    MINI_CHECK(sinks && brep_sweep::curved_contact(tool, velocity));
    MINI_CHECK(throws([&] { brep_sweep::screw(tool, O, Z, 6, 8 * pi); }));
    MINI_CHECK(!brep_sweep::curved_contact(BRep::create_box(2, 3, 4), velocity));
}

MINI_TEST("BRep Sweep Char", "Slide Turn And Screw Along A Curved Contact") {
    // brep-bench swept/bull-nose-pushed-in-at-a-lean: a quarter torus leads a slide along a curve that is no plane's.
    const double h = 0.5 * std::sqrt(0.5);
    const auto xz = [](double x, double z) { return Point(x, 0, z); };
    BRep mill = brep_sweep::revolve(brep_sweep::face({Curve::line(xz(0, 0), xz(1.5, 0)), brep_sweep::arc(xz(1.5, 0), xz(1.5 + h, 0.5 - h), xz(2, 0.5)), Curve::line(xz(2, 0.5), xz(2, 3)),
                                                      Curve::line(xz(2, 3), xz(0, 3)), Curve::line(xz(0, 3), xz(0, 0))}), O, Z);
    mill.transform(Xform::translation(0, 0, 4) * Xform::rotation(Vector(0, 1, 0), pi / 6));
    BRep block = BRep::create_box(16, 16, 8);
    block.transform(Xform::translation(0, 0, -4));
    const BRep bored = cut(block, brep_sweep::slide(mill, Vector(0, 0, -8)));
    MINI_CHECK(brep_check::check(bored).valid() && std::abs(bored.volume_exact(1e-9) - 1986.59022325) < 1986.6e-8);

    // swept/drum-leaning-across-a-turn: a leaning cylinder turned about z inside a ring.
    const double lean = 25 * pi / 180;
    const Vector a(std::sin(lean), 0, std::cos(lean));
    const BRep ring = cut(drum(8, Point(0, 0, -2.5), Vector(0, 0, 5)), drum(3, Point(0, 0, -3), Vector(0, 0, 6)));
    const BRep channel = cut(ring, brep_sweep::turn(drum(1, Point(5, 1.2, 0) - a * 1.5, a * 3), O, Z, 100 * pi / 180));
    MINI_CHECK(brep_check::check(channel).valid() && std::abs(channel.volume_exact(1e-9) - 798.14204226) < 798.2e-8);

    // swept/drum-leaning-to-a-screw, the sweep alone: the screw of a leaning cylinder is one closed shell.
    const Vector b(0, std::sin(lean), std::cos(lean));
    BRep leaning = drum(0.8, Point(10, 0, 0) - b * 1.5, b * 3);
    leaning.transform(Xform::translation(0, 0, -140.0 / 360) * Xform::rotation_z(-140 * pi / 180));
    const BRep groove = brep_sweep::screw(leaning, O, Z, 1, 280 * pi / 180);
    MINI_CHECK(brep_check::check(groove).valid() && groove.is_solid() && groove.volume_exact(1e-9) > leaning.volume_exact(1e-9));
}

MINI_TEST("BRep Sweep Char", "Screw Within A Reach") {
    // brep-bench swept/drum-end-screwed-through-rod: the mill reaches out to 12, the rod to 5; within 6 of the axis the screw is one shell.
    const auto lowered = [](BRep tool, double pitch) {
        tool.transform(Xform::translation(0, 0, -pitch / 4) * Xform::rotation_z(-pi / 2));
        return tool;
    };
    const BRep rod = drum(5, O, Vector(0, 0, 20));
    const BRep threaded = cut(rod, brep_sweep::screw_within(lowered(drum(1.2, Point(4, 0, 0), Vector(8, 0, 0)), 6), O, Z, 6, 8 * pi, 6));
    MINI_CHECK(brep_check::check(threaded).valid() && std::abs(threaded.volume_exact(1e-9) - 1339.548902297) < 1339.6e-7);

    // swept/spline-bar-screwed-through-rod: the bar's wall is cut where it crosses the reach and closed by the cylinder's own faces; no swept face is heavy.
    const BRep section = brep_sweep::face({Curve(NurbsCurve::create(true, 3, {Point(3.5, -8, 0), Point(4.5, -8, -1.5), Point(8, -8, -1.5), Point(12, -8, -1), Point(12, -8, 1), Point(8, -8, 1.5), Point(4.5, -8, 1.5)}))});
    const BRep swept = brep_sweep::screw_within(lowered(brep_sweep::extrude(section, Vector(0, 16, 0)), 6), O, Z, 6, 8 * pi, 5.5);
    int round = 0, heaviest = 0;
    for (int f = 0; f < swept.face_count(); ++f) {
        const Surface& s = swept.m_surfaces[swept.m_faces[f].surface_index];
        round += s.kind() == Surface::Kind::Cylinder && std::abs(s.radius() - 5.5) < 1e-12;
        if (s.kind() == Surface::Kind::Nurbs)
            heaviest = std::max(heaviest, s.nurbs().cv_count(0) * s.nurbs().cv_count(1));
    }
    MINI_CHECK(brep_check::check(swept).valid() && round > 0 && heaviest < 12000);
    const BRep splined = cut(rod, swept);
    MINI_CHECK(brep_check::check(splined).valid() && std::abs(splined.volume_exact(1e-9) - 1335.319592427) < 1335.4e-7);
    // A solid wholly within the reach is screwed as it is.
    const BRep near = lowered(drum(0.5, Point(2, 0, 0), Vector(1, 0, 0)), 6);
    MINI_CHECK(throws([&] { brep_sweep::screw_within(near, O, Z, 6, 8 * pi, 0.0); }));
}

MINI_TEST("BRep Sweep Char", "Screw And Turn Within A Reach Of A Wheel") {
    // brep-bench swept/torus-screwed-through-rod: a wheel set at the helix angle reaches the rod with its rim alone, along a contact that is a circle.
    const BRep rod = drum(5, O, Vector(0, 0, 20));
    const double h = std::atan(2 * pi * 5.5 / 30);
    BRep wheel = set(BRep::create_torus(6, 2), Vector(0, std::cos(h), -std::sin(h)), Point(11.5, 0, 0));
    wheel.transform(Xform::translation(0, 0, -9) * Xform::rotation_z(-108 * pi / 180));
    const BRep threaded = cut(rod, brep_sweep::screw_within(wheel, O, Z, 30, 456 * pi / 180, 5.5));
    MINI_CHECK(brep_check::check(threaded).valid() && std::abs(threaded.volume_exact(1e-9) - 1460.630002527) < 1460.630002527 * 1e-7);

    // swept/v-wheel-screwed-through-rod: a wheel with a rim of two cones.
    const double g = std::atan(2 * pi * 4.5 / 30), half = 2.5 * std::tan(pi / 6);
    const Vector along(0, std::cos(g), -std::sin(g));
    BRep vee = brep_sweep::revolve(brep_sweep::face(brep_sweep::polygon({Point(4, 0, 0), Point(6.5, 0, 0) + along * half, Point(6.5, 0, 0) - along * half})), Point(14, 0, 0), along);
    vee.transform(Xform::translation(0, 0, -12) * Xform::rotation_z(-144 * pi / 180));
    const BRep grooved = cut(rod, brep_sweep::screw_within(vee, O, Z, 30, 528 * pi / 180, 5.5));
    MINI_CHECK(brep_check::check(grooved).valid() && std::abs(grooved.volume_exact(1e-9) - 1554.38096569) < 1554.38096569 * 1e-7);

    // swept/torus-turned-across-block: a leaning torus turned past a block that only its far side reaches.
    const double lean = 25 * pi / 180;
    const auto xz = [](double x, double z) { return Point(x, 0, z); };
    const BRep block = brep_sweep::revolve(brep_sweep::face(brep_sweep::polygon({xz(8, -1), xz(12, -1), xz(12, 1), xz(8, 1)})), O, Z, pi / 3);
    BRep cutter = set(BRep::create_torus(2.5, 2), Vector(0, std::sin(lean), std::cos(lean)), Point(5, 0, 0));
    cutter.transform(Xform::rotation_z(-140 * pi / 180));
    const BRep channel = cut(block, brep_sweep::turn_within(cutter, O, Z, 280 * pi / 180, 7.5, 12.5));
    MINI_CHECK(brep_check::check(channel).valid() && std::abs(channel.volume_exact(1e-9) - 57.5718996751) < 57.5718996751 * 1e-7);
}

MINI_TEST("BRep Sweep Char", "Slide Within Two Planes") {
    // brep-bench swept/coil-spring-pushed-aslant-through-plate: the coils cast loops that overlap one another; the plate loses the room over their outline.
    BRep bead = BRep::create_sphere(0.4);
    bead.transform(Xform::translation(2, 0, -12));
    const BRep spring = brep_sweep::screw(bead, O, Z, 1.5, 6 * pi);
    BRep plate = BRep::create_box(30, 30, 4);
    plate.transform(Xform::translation(0, 0, 2));
    const BRep punched = cut(plate, brep_sweep::slide_within(spring, Vector(3, 1, 18), O, Z, 0, 4));
    MINI_CHECK(brep_check::check(punched).valid() && std::abs(punched.volume_exact(1e-9) - 3541.93797038) < 3541.94e-7);
    // The slide must cross the planes.
    MINI_CHECK(throws([&] { brep_sweep::slide_within(spring, Vector(3, 1, 0), O, Z, 0, 4); }));
}
