#include "bop.h"
#include "brep_check.h"
#include "brep_sweep.h"
#include "brep_sweep_char.h"
#include "mini_test.h"
#include "tolerance.h"
#include "xform.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

using namespace laika_cpp;
using namespace laika_cpp::mini_test;

namespace {

const Point O(0, 0, 0);
const Vector Z(0, 0, 1);

/// The point (x, z) of the xz plane.
Point xz(double x, double z) {
    return Point(x, 0, z);
}

/// The velocity of a point under the screw about z rising 6 a turn.
Vector screw_velocity(const Point& p) {
    return Z.cross(p - O) + Z * (3 / Tolerance::PI);
}

/// A tool a quarter turn back along its screw.
BRep lowered(BRep tool, double pitch) {
    tool.transform(Xform::translation(0, 0, -pitch / 4) * Xform::rotation_z(-Tolerance::HALF_PI));

    return tool;
}

/// The cylinder of a radius from a point along a vector.
BRep drum(double radius, const Point& from, const Vector& along) {
    BRep b = BRep::create_cylinder(radius, along.magnitude());
    const Vector d = along.normalized();
    b.transform(
        Xform::translation(from[0], from[1], from[2]) *
            Xform::rotation(Vector(-d[1], d[0], 0), std::atan2(std::hypot(d[0], d[1]), d[2]))
    );

    return b;
}

/// A solid about z set about a direction at a point.
BRep set(BRep b, const Vector& d, const Point& p) {
    b.transform(
        Xform::translation(p[0], p[1], p[2]) *
            Xform::rotation(Vector(-d[1], d[0], 0), std::atan2(std::hypot(d[0], d[1]), d[2]))
    );

    return b;
}

/// What a tool leaves of a solid; throws when the boolean fails.
BRep cut(const BRep& a, const BRep& b) {
    bop::Report report;
    BRep result = bop::apply(
        a,
        b,
        bop::Operation::Difference,
        0.0,
        &report
    );

    if (!report.failure.empty())
        throw std::runtime_error(report.failure);

    return result;
}

}

/// A cylinder under a screw is cut along its curved contact and swept twice at its far end.
MINI_TEST("BRep Sweep Char", "Split Along Contact") {
    const BRep tool = drum(1.2, Point(4, 0, 0), Vector(8, 0, 0));
    const double c = 3 / Tolerance::PI;
    std::vector<int> leading;
    bool sinks = false;
    const BRep split = brep_sweep::split_along_contact(
        tool,
        screw_velocity,
        leading,
        1e-7,
        &sinks
    );

    MINI_CHECK(brep_check::check(split).valid());
    MINI_CHECK(split.is_solid());
    MINI_CHECK(split.face_count() == 7);
    MINI_CHECK(leading.size() == 3);
    MINI_CHECK(std::abs(split.volume_exact(1e-9) - 1.44 * Tolerance::PI * 8) < 1e-8);

    int contacts = 0;
    double off = 0.0;

    for (int e = 0; e < split.edge_count(); ++e) {
        const Curve curve = split.edge_curve(e);

        if (curve.kind() != Curve::Kind::Nurbs)
            continue;

        ++contacts;
        const std::pair<double, double> domain_t = curve.domain();
        const double t0 = domain_t.first;
        const double t1 = domain_t.second;

        for (int k = 0; k <= 50; ++k) {
            const Point p = curve.point_at(t0 + (t1 - t0) * k / 50.0);
            off = std::max({
                off,
                std::abs(p[0] * p[1] + c * p[2]) / std::hypot(p[0], c),
                std::abs(std::hypot(p[1], p[2]) - 1.2)
            });
        }
    }

    MINI_CHECK(contacts == 2);
    MINI_CHECK(off < 1e-7);
    MINI_CHECK(sinks);
    MINI_CHECK(brep_sweep::curved_contact(tool, screw_velocity));

    bool rejected = false;

    try {
        brep_sweep::screw(
            tool,
            O,
            Z,
            6,
            8 * Tolerance::PI
        );
    } catch (const std::runtime_error&) {
        rejected = true;
    }

    MINI_CHECK(rejected);
    MINI_CHECK(!brep_sweep::curved_contact(BRep::create_box(2, 3, 4), screw_velocity));
}

/// A bull-nose mill slid, a leaning drum turned in a ring, and one screwed into a groove.
MINI_TEST("BRep Sweep Char", "Slide Turn And Screw Along A Curved Contact") {
    const double h = 0.5 * std::sqrt(0.5);
    BRep mill = brep_sweep::revolve(
        brep_sweep::face({
            Curve::line(xz(0, 0), xz(1.5, 0)),
            brep_sweep::arc(xz(1.5, 0), xz(1.5 + h, 0.5 - h), xz(2, 0.5)),
            Curve::line(xz(2, 0.5), xz(2, 3)),
            Curve::line(xz(2, 3), xz(0, 3)),
            Curve::line(xz(0, 3), xz(0, 0))
        }),
        O,
        Z
    );
    mill.transform(
        Xform::translation(0, 0, 4) * Xform::rotation(Vector(0, 1, 0), Tolerance::PI / 6)
    );
    BRep block = BRep::create_box(16, 16, 8);
    block.transform(Xform::translation(0, 0, -4));
    const BRep bored = cut(block, brep_sweep::slide(mill, Vector(0, 0, -8)));

    MINI_CHECK(brep_check::check(bored).valid());
    MINI_CHECK(std::abs(bored.volume_exact(1e-9) - 1986.59022325) < 1986.6e-8);

    const double lean = 25 * Tolerance::TO_RADIANS;
    const Vector a(std::sin(lean), 0, std::cos(lean));
    const BRep ring = cut(
        drum(8, Point(0, 0, -2.5), Vector(0, 0, 5)),
        drum(3, Point(0, 0, -3), Vector(0, 0, 6))
    );
    const BRep channel = cut(
        ring,
        brep_sweep::turn(
            drum(1, Point(5, 1.2, 0) - a * 1.5, a * 3),
            O,
            Z,
            100 * Tolerance::TO_RADIANS
        )
    );

    MINI_CHECK(brep_check::check(channel).valid());
    MINI_CHECK(std::abs(channel.volume_exact(1e-9) - 798.14204226) < 798.2e-8);

    const Vector b(0, std::sin(lean), std::cos(lean));
    BRep leaning = drum(0.8, Point(10, 0, 0) - b * 1.5, b * 3);
    leaning.transform(
        Xform::translation(0, 0, -140.0 / 360) * Xform::rotation_z(-140 * Tolerance::TO_RADIANS)
    );
    const BRep groove = brep_sweep::screw(
        leaning,
        O,
        Z,
        1,
        280 * Tolerance::TO_RADIANS
    );

    MINI_CHECK(brep_check::check(groove).valid());
    MINI_CHECK(groove.is_solid());
    MINI_CHECK(groove.volume_exact(1e-9) > leaning.volume_exact(1e-9));
}

/// A mill and a spline bar screwed through a rod; a tool wholly within the reach is refused.
MINI_TEST("BRep Sweep Char", "Screw Within A Reach") {
    const BRep rod = drum(5, O, Vector(0, 0, 20));
    const BRep threaded = cut(
        rod,
        brep_sweep::screw_within(
            lowered(drum(1.2, Point(4, 0, 0), Vector(8, 0, 0)), 6),
            O,
            Z,
            6,
            8 * Tolerance::PI,
            6
        )
    );

    MINI_CHECK(brep_check::check(threaded).valid());
    MINI_CHECK(std::abs(threaded.volume_exact(1e-9) - 1339.548902297) < 1339.6e-7);

    const BRep section = brep_sweep::face({Curve(
        NurbsCurve::create(
            true,
            3,
            {
                Point(3.5, -8, 0),
                Point(4.5, -8, -1.5),
                Point(8, -8, -1.5),
                Point(12, -8, -1),
                Point(12, -8, 1),
                Point(8, -8, 1.5),
                Point(4.5, -8, 1.5)
            }
        )
    )});
    const BRep swept = brep_sweep::screw_within(
        lowered(brep_sweep::extrude(section, Vector(0, 16, 0)), 6),
        O,
        Z,
        6,
        8 * Tolerance::PI,
        5.5
    );
    int round = 0;
    int heaviest = 0;

    for (int f = 0; f < swept.face_count(); ++f) {
        const Surface& s = swept.m_surfaces[swept.m_faces[f].surface_index];
        round += s.kind() == Surface::Kind::Cylinder && std::abs(s.radius() - 5.5) < 1e-12;

        if (s.kind() == Surface::Kind::Nurbs)
            heaviest = std::max(heaviest, s.nurbs().cv_count(0) * s.nurbs().cv_count(1));
    }

    MINI_CHECK(brep_check::check(swept).valid());
    MINI_CHECK(round > 0);
    MINI_CHECK(heaviest < 12000);

    const BRep splined = cut(rod, swept);

    MINI_CHECK(brep_check::check(splined).valid());
    MINI_CHECK(std::abs(splined.volume_exact(1e-9) - 1335.319592427) < 1335.4e-7);

    const BRep near = lowered(drum(0.5, Point(2, 0, 0), Vector(1, 0, 0)), 6);

    bool rejected = false;

    try {
        brep_sweep::screw_within(
            near,
            O,
            Z,
            6,
            8 * Tolerance::PI,
            0.0
        );
    } catch (const std::runtime_error&) {
        rejected = true;
    }

    MINI_CHECK(rejected);
}

/// A torus and a vee wheel screwed through a rod, and a torus turned past a block.
MINI_TEST("BRep Sweep Char", "Screw And Turn Within A Reach Of A Wheel") {
    const BRep rod = drum(5, O, Vector(0, 0, 20));
    const double h = std::atan(Tolerance::TWO_PI * 5.5 / 30);
    BRep wheel = set(
        BRep::create_torus(6, 2),
        Vector(0, std::cos(h), -std::sin(h)),
        Point(11.5, 0, 0)
    );
    wheel.transform(Xform::translation(0, 0, -9) * Xform::rotation_z(-108 * Tolerance::TO_RADIANS));
    const BRep threaded = cut(
        rod,
        brep_sweep::screw_within(
            wheel,
            O,
            Z,
            30,
            456 * Tolerance::TO_RADIANS,
            5.5
        )
    );

    MINI_CHECK(brep_check::check(threaded).valid());
    MINI_CHECK(std::abs(threaded.volume_exact(1e-9) - 1460.630002527) < 1460.630002527 * 1e-7);

    const double g = std::atan(Tolerance::TWO_PI * 4.5 / 30);
    const double half = 2.5 * std::tan(Tolerance::PI / 6);
    const Vector along(0, std::cos(g), -std::sin(g));
    BRep vee = brep_sweep::revolve(
        brep_sweep::face(
            brep_sweep::polygon({
                Point(4, 0, 0),
                Point(6.5, 0, 0) + along * half,
                Point(6.5, 0, 0) - along * half
            })
        ),
        Point(14, 0, 0),
        along
    );
    vee.transform(Xform::translation(0, 0, -12) * Xform::rotation_z(-144 * Tolerance::TO_RADIANS));
    const BRep grooved = cut(
        rod,
        brep_sweep::screw_within(
            vee,
            O,
            Z,
            30,
            528 * Tolerance::TO_RADIANS,
            5.5
        )
    );

    MINI_CHECK(brep_check::check(grooved).valid());
    MINI_CHECK(std::abs(grooved.volume_exact(1e-9) - 1554.38096569) < 1554.38096569 * 1e-7);

    const double lean = 25 * Tolerance::TO_RADIANS;
    const BRep block = brep_sweep::revolve(
        brep_sweep::face(brep_sweep::polygon({xz(8, -1), xz(12, -1), xz(12, 1), xz(8, 1)})),
        O,
        Z,
        Tolerance::PI / 3
    );
    BRep cutter = set(
        BRep::create_torus(2.5, 2),
        Vector(0, std::sin(lean), std::cos(lean)),
        Point(5, 0, 0)
    );
    cutter.transform(Xform::rotation_z(-140 * Tolerance::TO_RADIANS));
    const BRep channel = cut(
        block,
        brep_sweep::turn_within(
            cutter,
            O,
            Z,
            280 * Tolerance::TO_RADIANS,
            7.5,
            12.5
        )
    );

    MINI_CHECK(brep_check::check(channel).valid());
    MINI_CHECK(std::abs(channel.volume_exact(1e-9) - 57.5718996751) < 57.5718996751 * 1e-7);
}

/// A coil spring pushed aslant through a plate; a slide must cross the planes.
MINI_TEST("BRep Sweep Char", "Slide Within Two Planes") {
    BRep bead = BRep::create_sphere(0.4);
    bead.transform(Xform::translation(2, 0, -12));
    const BRep spring = brep_sweep::screw(
        bead,
        O,
        Z,
        1.5,
        6 * Tolerance::PI
    );
    BRep plate = BRep::create_box(30, 30, 4);
    plate.transform(Xform::translation(0, 0, 2));
    const BRep punched = cut(
        plate,
        brep_sweep::slide_within(
            spring,
            Vector(3, 1, 18),
            O,
            Z,
            0,
            4
        )
    );

    MINI_CHECK(brep_check::check(punched).valid());
    MINI_CHECK(std::abs(punched.volume_exact(1e-9) - 3541.93797038) < 3541.94e-7);

    bool rejected = false;

    try {
        brep_sweep::slide_within(
            spring,
            Vector(3, 1, 0),
            O,
            Z,
            0,
            4
        );
    } catch (const std::runtime_error&) {
        rejected = true;
    }

    MINI_CHECK(rejected);
}
