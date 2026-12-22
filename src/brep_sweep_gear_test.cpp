#include "bop.h"
#include "brep_area.h"
#include "brep_check.h"
#include "brep_sweep.h"
#include "mini_test.h"
#include "tolerance.h"
#include "xform.h"
#include <cmath>

using namespace laika_cpp;
using namespace laika_cpp::mini_test;

namespace {

/// Whether a valid solid has a volume and an area to within a relative error.
bool measures(
    const BRep& b,
    double volume,
    double area,
    double within
) {
    return brep_check::check(b).valid() && b.is_solid() &&
        std::abs(b.volume_exact(1e-9) - volume) <= within * volume &&
        std::abs(brep_area::area(b) - area) <= within * area;
}

/// The prism over a polygon.
BRep prism(const std::vector<Point>& section, const Vector& length) {
    return brep_sweep::extrude(brep_sweep::face(brep_sweep::polygon(section)), length);
}

/// The motion of a planet carrier: a turn about z while the planet turns back three times as fast.
Xform planet(double t) {
    return Xform::rotation_z(t) * Xform::translation(5, 0, 0) * Xform::rotation_z(-3.0 * t) *
        Xform::translation(-5, 0, 0);
}

/// A slide along the diagonal of the xy plane.
Xform slid_diagonally(double t) {
    return Xform::translation(t, t, 0);
}

/// A turn about the z axis.
Xform turned_about_z(double t) {
    return Xform::rotation_z(t);
}

/// A slide along the z axis.
Xform raised(double t) {
    return Xform::translation(0, 0, t);
}

/// A turn about the z axis that rises with a growing lead.
Xform threaded(double t) {
    return Xform::translation(
        0,
        0,
        6 * t / Tolerance::TWO_PI + 0.3 * t * t / (4 * Tolerance::PI * Tolerance::PI)
    ) *
        Xform::rotation_z(t);
}

/// The roll of a bevel pinion about x while its gear turns half as fast about z.
Xform rolled(double t) {
    return Xform::rotation_z(0.5 * t) * Xform::rotation_x(t);
}

/// The point `s` along the pitch cone of the bevel gear, `u` square to it and `w` along y.
Point cone_point(double s, double u, double w) {
    const double q = std::sqrt(5.0);

    return Point((2 * s - u) / q, w, (s + 2 * u) / q);
}

/// A square bar on a planet carrier, a slid and a turned square; a raised one is refused.
MINI_TEST("BRep Sweep", "Generate") {
    const BRep bar = prism(
        {Point(4, -1, 0), Point(6, -1, 0), Point(6, 1, 0), Point(4, 1, 0)},
        Vector(0, 0, 2)
    );

    const BRep carried = brep_sweep::generate(
        bar,
        planet,
        0.0,
        Tolerance::TWO_PI
    );

    MINI_CHECK(measures(
        carried,
        155.3366775343,
        282.1927120073,
        1e-8
    ));

    const BRep square = prism(
        {Point(0, 0, 0), Point(1, 0, 0), Point(1, 1, 0), Point(0, 1, 0)},
        Vector(0, 0, 1)
    );
    const BRep slid = brep_sweep::generate(
        square,
        slid_diagonally,
        0.0,
        2.0
    );

    MINI_CHECK(measures(
        slid,
        5.0,
        2.0 * 5.0 + 4.0 + 4.0 * std::sqrt(2.0),
        1e-9
    ));

    const BRep turned = brep_sweep::generate(
        square,
        turned_about_z,
        0.0,
        Tolerance::HALF_PI
    );

    MINI_CHECK(measures(
        turned,
        1.0 + Tolerance::HALF_PI,
        2.0 * (1.0 + Tolerance::HALF_PI) + 4.0 + std::sqrt(2.0) * Tolerance::HALF_PI,
        1e-8
    ));

    bool refused = false;

    try {
        brep_sweep::generate(
            square,
            raised,
            0.0,
            1.0
        );
    } catch (const std::runtime_error&) {
        refused = true;
    }

    MINI_CHECK(refused);
}

/// A bar turned about a rod's axis at a growing lead, then cut from the rod.
MINI_TEST("BRep Sweep", "Generate Thread") {
    const BRep bar = bop::apply(
        BRep::create_box(8, 16, 2).transformed(Xform::translation(8, 0, 0)),
        BRep::create_cylinder(6, 4).transformed(Xform::translation(0, 0, -2)),
        bop::Operation::Intersection
    );
    const BRep swept = brep_sweep::generate(
        bar,
        threaded,
        -Tolerance::HALF_PI,
        7.0 * Tolerance::PI
    );
    const double turned = 7.5 * Tolerance::PI;
    const double rise = 24.675 + 1.48125;
    const double spans = 18.0 * std::acos(2.0 / 3.0) - 2.0 * std::sqrt(20.0);

    MINI_CHECK(brep_check::check(swept).valid());
    MINI_CHECK(swept.is_solid());
    MINI_CHECK(swept.face_count() == 16);
    MINI_CHECK(
        std::abs(swept.volume_exact(1e-9) - (20.0 * turned + (4.0 + 2.0 * rise) * spans)) < 1e-7
    );

    bop::Report report;
    const BRep rod = bop::apply(
        BRep::create_cylinder(5, 20),
        swept,
        bop::Operation::Difference,
        0.0,
        &report
    );

    MINI_CHECK(report.failure.empty());
    MINI_CHECK(measures(
        rod,
        1324.478271075,
        808.437626175,
        1e-7
    ));
}

/// A bevel pinion's tooth between two spheres about the apex, cut from its gear's blank.
MINI_TEST("BRep Sweep", "Generate Pointed") {
    const double q = std::sqrt(5.0);
    const double far = 15.0 * q;
    const double lean = std::tan(Tolerance::PI / 9.0);
    const double inner = far - 11.0;
    const double outer = far + 1.5;
    std::vector<Point> section;

    for (const std::pair<double, double>& corner :
        {std::pair{2.5, -1.0}, {2.5, 1.0}, {-2.5, 1.0}, {-2.5, -1.0}}) {
        const double u = corner.first;
        const double side = corner.second;
        section.push_back(
            Point(0, 0, 0) +
                (cone_point(far, u, side * (Tolerance::HALF_PI - u * lean)) - Point(0, 0, 0)) * 1.2
        );
    }

    const BRep pyramid = brep_sweep::loft(
        std::vector<Curve>(4, brep_sweep::point(Point(0, 0, 0))),
        brep_sweep::polygon(section)
    );
    const BRep shell = bop::apply(
        BRep::create_sphere(outer),
        BRep::create_sphere(inner),
        bop::Operation::Difference
    );
    const BRep tooth = bop::apply(pyramid, shell, bop::Operation::Intersection);
    const BRep swept = brep_sweep::generate(
        tooth,
        rolled,
        -Tolerance::PI / 3.0,
        Tolerance::PI / 3.0
    );

    MINI_CHECK(brep_check::check(swept).valid());
    MINI_CHECK(swept.is_solid());

    const double angle = 3.0 * swept.volume_exact(1e-9) /
        (outer * outer * outer - inner * inner * inner);
    int ends = 0;

    for (int f = 0; f < swept.face_count(); ++f) {
        const Surface& s = swept.m_surfaces[swept.m_faces[f].surface_index];

        if (s.kind() != Surface::Kind::Sphere)
            continue;

        ++ends;

        MINI_CHECK(
            std::abs(brep_area::face(swept, f) / (s.radius() * s.radius()) - angle) < 1e-8 * angle
        );
    }

    MINI_CHECK(ends == 2);

    const BRep blank = brep_sweep::revolve(
        brep_sweep::face(
            brep_sweep::polygon({
                cone_point(far, -2, 0),
                cone_point(far, 6, 0),
                cone_point(far - 10, 6, 0),
                cone_point(far - 10, -2 * (far - 10) / far, 0)
            })
        ),
        Point(0, 0, 0),
        Vector(0, 0, 1)
    );
    bop::Report report;
    const BRep gear = bop::apply(
        blank,
        swept,
        bop::Operation::Difference,
        0.0,
        &report
    );

    MINI_CHECK(report.failure.empty());
    MINI_CHECK(measures(
        gear,
        11803.804464511666,
        5510.103282296842,
        1e-8
    ));

    std::vector<Point> in_sec;
    std::vector<Point> out_sec;

    for (const Point& p : section) {
        const double ri = (far - 12.0) / (1.2 * far);
        const double ro = (far + 2.0) / (1.2 * far);
        in_sec.push_back(Point(ri * p[0], ri * p[1], ri * p[2]));
        out_sec.push_back(Point(ro * p[0], ro * p[1], ro * p[2]));
    }

    const BRep frustum_tooth = brep_sweep::loft(
        brep_sweep::polygon(in_sec),
        brep_sweep::polygon(out_sec)
    );
    const BRep swept_within = brep_sweep::generate_within(
        frustum_tooth,
        rolled,
        -Tolerance::PI / 3.0,
        Tolerance::PI / 3.0,
        Point(0, 0, 0),
        far - 11.0,
        far + 1.5
    );
    bop::Report report2;
    const BRep gear2 = bop::apply(
        blank,
        swept_within,
        bop::Operation::Difference,
        0.0,
        &report2
    );

    MINI_CHECK(report2.failure.empty());
    MINI_CHECK(measures(
        gear2,
        11803.804464511666,
        5510.103282296842,
        1e-8
    ));
}

/// A worm wheel, a bored one, a helicon and a spiroid gear; worms that cannot cut are refused.
MINI_TEST("BRep Sweep", "Hob") {
    const BRep blank = brep_sweep::extrude(
        brep_sweep::face({Curve::circle(
            Point(0, 0, -6),
            Vector(1, 0, 0),
            Vector(0, 1, 0),
            32
        )}),
        Vector(0, 0, 12)
    );
    const BRep wheel = brep_sweep::hob(
        blank,
        Point(0, 0, 0),
        Vector(0, 0, 1),
        30,
        Point(0, 40, 0),
        Vector(1, 0, 0),
        -20,
        20,
        Tolerance::TWO_PI,
        10,
        Tolerance::PI,
        2.5,
        2.5,
        Tolerance::PI / 9
    );

    MINI_CHECK(wheel.face_count() == 182);
    MINI_CHECK(measures(
        wheel,
        34429.34922122754,
        10356.511065918847,
        1e-8
    ));

    bop::Report report;
    const BRep bore = brep_sweep::extrude(
        brep_sweep::face({Curve::circle(
            Point(0, 0, -7),
            Vector(1, 0, 0),
            Vector(0, 1, 0),
            5
        )}),
        Vector(0, 0, 14)
    );
    const BRep bored = bop::apply(
        blank,
        bore,
        bop::Operation::Difference,
        0.0,
        &report
    );
    const BRep ring = brep_sweep::hob(
        bored,
        Point(0, 0, 0),
        Vector(0, 0, 1),
        30,
        Point(0, 40, 0),
        Vector(1, 0, 0),
        -20,
        20,
        Tolerance::TWO_PI,
        10,
        Tolerance::PI,
        2.5,
        2.5,
        Tolerance::PI / 9
    );
    const double volume = 34429.34922122754 - 300 * Tolerance::PI;
    const double area = 10356.511065918847 + 70 * Tolerance::PI;

    MINI_CHECK(report.failure.empty());
    MINI_CHECK(brep_check::check(ring).valid());
    MINI_CHECK(std::abs(brep_area::area(ring) - area) <= 1e-8 * area);
    MINI_CHECK(std::abs(ring.volume() - volume) <= 1e-3 * volume);

    const BRep hel_blank = brep_sweep::revolve(
        brep_sweep::face(
            brep_sweep::polygon({
                Point(40, 0, -6),
                Point(52, 0, -6),
                Point(52, 0, 2),
                Point(40, 0, 2)
            })
        ),
        Point(0, 0, 0),
        Vector(0, 0, 1)
    );
    const BRep helicon = brep_sweep::hob(
        hel_blank,
        Point(0, 0, 0),
        Vector(0, 0, 1),
        30,
        Point(0, 30, 10),
        Vector(1, 0, 0),
        0,
        52,
        Tolerance::TWO_PI,
        10,
        Tolerance::PI,
        2.5,
        2.5,
        Tolerance::PI / 9,
        0.0
    );

    MINI_CHECK(helicon.face_count() == 153);
    MINI_CHECK(measures(
        helicon,
        18610.42262365402,
        13235.171671251415,
        1e-7
    ));

    const BRep spi_blank = brep_sweep::revolve(
        brep_sweep::face(
            brep_sweep::polygon({
                Point(40, 0, -9),
                Point(52, 0, -9),
                Point(52, 0, -1.7),
                Point(40, 0, -0.3)
            })
        ),
        Point(0, 0, 0),
        Vector(0, 0, 1)
    );
    const BRep spiroid = brep_sweep::hob(
        spi_blank,
        Point(0, 0, 0),
        Vector(0, 0, 1),
        30,
        Point(0, 30, 6),
        Vector(1, 0, 0),
        0,
        52,
        Tolerance::TWO_PI,
        6,
        Tolerance::PI,
        2.5,
        2.5,
        Tolerance::PI / 9,
        Tolerance::PI / 36
    );

    MINI_CHECK(spiroid.face_count() == 183);
    MINI_CHECK(measures(
        spiroid,
        19123.820876361762,
        13497.013292381618,
        1e-7
    ));

    for (double height : {0.0, 10.0}) {
        double taper = Tolerance::PI / 36;

        if (height > 0.0)
            taper = 0.0;

        bool refused = false;

        try {
            brep_sweep::hob(
                blank,
                Point(0, 0, 0),
                Vector(0, 0, 1),
                30,
                Point(0, 40 - height, height),
                Vector(1, 0, 0),
                -20,
                20,
                Tolerance::TWO_PI,
                10,
                Tolerance::PI,
                2.5,
                2.5,
                Tolerance::PI / 9,
                taper
            );
        } catch (const std::runtime_error&) {
            refused = true;
        }

        MINI_CHECK(refused);
    }
}

}
