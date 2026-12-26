#include "bop.h"
#include "brep_check.h"
#include "brep_sew.h"
#include "brep_sweep.h"
#include "mini_test.h"
#include "tolerance.h"
#include "xform.h"
#include <cmath>
#include <stdexcept>

using namespace laika_cpp;
using namespace laika_cpp::mini_test;

namespace {

/// The cubic Bezier curve of four points.
Curve bezier(const std::vector<Point>& p) {
    return Curve(
        NurbsCurve::create_from_parameters(
            p,
            {1, 1, 1, 1},
            {0, 1},
            {4, 4},
            3
        )
    );
}

const std::vector<Point> bend{Point(0, 0, 0), Point(10, 0, 0), Point(20, 20, 0), Point(30, 20, 0)};

/// The box between two opposite corners.
BRep box(
    double x0,
    double y0,
    double z0,
    double x1,
    double y1,
    double z1
) {
    BRep b = BRep::create_box(x1 - x0, y1 - y0, z1 - z0);
    b.transform(Xform::translation(0.5 * (x0 + x1), 0.5 * (y0 + y1), 0.5 * (z0 + z1)));

    return b;
}

/// The point (x, z) of the xz plane.
Point xz(double x, double z) {
    return Point(x, 0, z);
}

/// A mill about z up to `top`, of radius major + minor, its lower corner rounded to minor.
BRep mill(double major, double minor, double top) {
    const double s = minor * std::sqrt(0.5);

    return brep_sweep::revolve(
        brep_sweep::face({
            Curve::line(xz(0, 0), xz(major, 0)),
            brep_sweep::arc(xz(major, 0), xz(major + s, minor - s), xz(major + minor, minor)),
            Curve::line(xz(major + minor, minor), xz(major + minor, top)),
            Curve::line(xz(major + minor, top), xz(0, top)),
            Curve::line(xz(0, top), xz(0, 0))
        }),
        Point(0, 0, 0),
        Vector(0, 0, 1)
    );
}

/// A slide aslant to all axes.
Xform slid_aslant(double t) {
    return Xform::translation(8 * t, 5 * t, 3 * t);
}

/// A slide along the diagonal of space.
Xform slid_diagonally(double t) {
    return Xform::translation(t, t, t);
}

/// A slide along the x axis.
Xform slid_along_x(double t) {
    return Xform::translation(t, 0, 0);
}

/// A turn about the z axis.
Xform turned_about_z(double t) {
    return Xform::rotation_z(t);
}

/// A screw about the z axis that rises pi a turn.
Xform screwed_about_z(double t) {
    return Xform::translation(0, 0, 0.5 * t) * Xform::rotation_z(t);
}

/// A tumble about an axis along x while a second axis turns a quarter as fast.
Xform tumble(double t) {
    return Xform::translation(0, 0.5, 0.5) * Xform::rotation_x(-t) *
        Xform::translation(0, -0.5, -0.5) * Xform::translation(2, 0, 0) * Xform::rotation_z(t / 4) *
        Xform::translation(-2, 0, 0);
}

/// The motion of a hypoid pinion against its mate, about two skew axes 12 apart.
Xform hypoid(double t) {
    return Xform::rotation_z(7 * t / 15) * Xform::translation(0, 12, 0) * Xform::rotation_x(t) *
        Xform::translation(0, -12, 0);
}

/// The point `s` along the pitch cone of the hypoid gear and `u` square to it.
Point cone_point(double s, double u) {
    const double r5 = std::sqrt(5.0);
    const Vector along(2 / r5, 0, 1 / r5);
    const Vector square(-1 / r5, 0, 2 / r5);

    return Point(0, 0, 0) + along * s + square * u;
}

/// A corner of the pinion's tooth at height `u` on a side, scaled out to a distance from the apex.
Point tooth_corner(double u, double side, double reach) {
    const double r5 = std::sqrt(5.0);
    const double cone = 15 * r5;
    const Vector square(-1 / r5, 0, 2 / r5);
    const double width = Tolerance::HALF_PI - u * std::tan(Tolerance::PI / 9);
    const Point p = Point(30, 0, 15) + square * u + Vector(0, 1, 0) * (side * width);

    return Point(p[0] * reach / cone, p[1] * reach / cone, p[2] * reach / cone);
}

/// The volume a tool leaves of a block; `valid` tells whether the rest is a sound solid.
double cut_volume(const BRep& block, const BRep& tool, bool& valid) {
    bop::Report report;
    const BRep left = bop::apply(
        block,
        tool,
        bop::Operation::Difference,
        0.0,
        &report
    );
    valid = report.failure.empty() && left.is_solid() && brep_check::check(left).valid();

    return left.volume_exact(1e-9);
}

}

/// A key carried along a spline and a circle; a ball or a path out of its plane is refused.
MINI_TEST("BRep Sweep Frame", "Carry Prism") {
    const BRep swept = brep_sweep::carry(
        box(
            -1.5,
            -0.8,
            -1.5,
            1.5,
            0.8,
            2.5
        ),
        bezier(bend),
        Vector(0, 0, 1)
    );

    MINI_CHECK(swept.is_solid());
    MINI_CHECK(brep_check::check(swept).valid());

    bool valid = false;

    MINI_CHECK(
        std::abs(
            cut_volume(
                box(
                    -6,
                    -6,
                    -8,
                    36,
                    26,
                    0
                ),
                swept,
                valid
            ) -
                10652.8799891
        ) < 1e-6
    );
    MINI_CHECK(valid);

    const BRep ring = brep_sweep::carry(
        box(
            -1,
            -0.5,
            0,
            1,
            0.5,
            2
        ),
        Curve::circle(
            Point(0, 10, 0),
            Vector(0, -1, 0),
            Vector(1, 0, 0),
            10,
            0,
            Tolerance::HALF_PI
        ),
        Vector(0, 0, 1)
    );
    const double outer = std::hypot(10.5, 1.0);
    const double lead = std::atan2(1.0, 10.5);
    const double area = 0.25 * Tolerance::PI * (outer * outer - 9.5 * 9.5) +
        2 * (1.0 + 0.5 * outer * outer * lead - 0.5 * 10.5);
    MINI_CHECK(ring.is_solid());
    MINI_CHECK(brep_check::check(ring).valid());
    MINI_CHECK(std::abs(ring.volume_exact(1e-9) - 2 * area) < 1e-7);

    bool rejected = false;

    try {
        brep_sweep::carry(BRep::create_sphere(1), bezier(bend), Vector(0, 0, 1));
    } catch (const std::runtime_error&) {
        rejected = true;
    }

    MINI_CHECK(rejected);

    rejected = false;

    try {
        brep_sweep::carry(
            BRep::create_box(1, 1, 1),
            bezier({Point(0, 0, 0), Point(10, 0, 0), Point(20, 20, 5), Point(30, 20, 0)}),
            Vector(0, 0, 1)
        );
    } catch (const std::runtime_error&) {
        rejected = true;
    }

    MINI_CHECK(rejected);
}

/// An upright drum and a rounded mill sweep all that lies within their radius of the path.
MINI_TEST("BRep Sweep Frame", "Carry Revolved") {
    const Curve path = bezier(bend);
    const double length = path.nurbs().length(1e-12);
    const BRep drum = brep_sweep::carry(BRep::create_cylinder(2, 3), path, Vector(0, 0, 1));

    MINI_CHECK(drum.is_solid());
    MINI_CHECK(brep_check::check(drum).valid());
    MINI_CHECK(std::abs(drum.volume_exact(1e-9) - 3 * (4 * length + 4 * Tolerance::PI)) < 1e-6);

    const BRep nosed = brep_sweep::carry(mill(1.5, 0.5, 3), path, Vector(0, 0, 1));
    const double corner = 2 * length * (1.5 * 0.5 + 0.25 * Tolerance::PI / 4) +
        Tolerance::PI * (2.25 * 0.5 + 1.5 * 0.25 * Tolerance::HALF_PI + 0.125 * 2.0 / 3.0);
    MINI_CHECK(nosed.is_solid());
    MINI_CHECK(brep_check::check(nosed).valid());
    MINI_CHECK(
        std::abs(nosed.volume_exact(1e-9) - (2.5 * (4 * length + 4 * Tolerance::PI) + corner)) <
            1e-6
    );
}

/// A path that loops tighter than the mill leaves a peak standing inside the loop.
MINI_TEST("BRep Sweep Frame", "Carry Looping") {
    const BRep mill = brep_sweep::revolve(
        brep_sweep::face({
            Curve::line(Point(0, 0, -1.5), Point(1.5, 0, -1.5)),
            brep_sweep::arc(
                Point(1.5, 0, -1.5),
                Point(1.5 + 0.5 * std::sqrt(0.5), 0, -1 - 0.5 * std::sqrt(0.5)),
                Point(2, 0, -1)
            ),
            Curve::line(Point(2, 0, -1), Point(2, 0, 5)),
            Curve::line(Point(2, 0, 5), Point(0, 0, 5)),
            Curve::line(Point(0, 0, 5), Point(0, 0, -1.5))
        }),
        Point(0, 0, 0),
        Vector(0, 0, 1)
    );
    const BRep swept = brep_sweep::carry(
        mill,
        bezier({Point(0, 0, 0), Point(30, 20, 0), Point(-10, 20, 0), Point(20, 0, 0)}),
        Vector(0, 0, 1)
    );

    MINI_CHECK(swept.is_solid());
    MINI_CHECK(brep_check::check(swept).valid());

    bool valid = false;

    MINI_CHECK(
        std::abs(
            cut_volume(
                box(
                    8.6,
                    9.6,
                    -1.5,
                    11.4,
                    14.4,
                    -1.2
                ),
                swept,
                valid
            ) -
                0.0411616
        ) < 1e-6
    );
    MINI_CHECK(valid);
    MINI_CHECK(
        std::abs(
            cut_volume(
                box(
                    -10,
                    -10,
                    -8,
                    30,
                    25,
                    0
                ),
                swept,
                valid
            ) -
                10956.9858
        ) < 2e-3
    );
    MINI_CHECK(valid);
}

/// A bull-nose mill leaning the way it goes; leaning back its flat end leads and it is refused.
MINI_TEST("BRep Sweep Frame", "Carry Mill") {
    BRep leaning = mill(1.5, 0.5, 3);
    leaning.transform(Xform::rotation_y(Tolerance::PI / 6));
    leaning.transform(Xform::translation(0, 0, -1));
    const BRep swept = brep_sweep::carry(leaning, bezier(bend), Vector(0, 0, 1));

    MINI_CHECK(swept.is_solid());
    MINI_CHECK(brep_check::check(swept).valid());

    bool valid = false;

    MINI_CHECK(
        std::abs(
            cut_volume(
                box(
                    -6,
                    -6,
                    -8,
                    36,
                    26,
                    0
                ),
                swept,
                valid
            ) -
                10507.5864133
        ) < 1e-4
    );
    MINI_CHECK(valid);

    BRep back = mill(1.5, 0.5, 3);
    back.transform(Xform::rotation_y(-Tolerance::PI / 6));

    bool rejected = false;

    try {
        brep_sweep::carry(back, bezier(bend), Vector(0, 0, 1));
    } catch (const std::runtime_error&) {
        rejected = true;
    }

    MINI_CHECK(rejected);
}

/// A ring rolled like a wheel along a spline and a line; other bends and axes are refused.
MINI_TEST("BRep Sweep Frame", "Carry Ring") {
    BRep wheel = BRep::create_torus(1.5, 0.5);
    wheel.transform(Xform::rotation_x(Tolerance::HALF_PI));
    wheel.transform(Xform::translation(0, 0, 0.5));
    const BRep swept = brep_sweep::carry(wheel, bezier(bend), Vector(0, 0, 1));

    MINI_CHECK(swept.is_solid());
    MINI_CHECK(swept.face_count() == 10);
    MINI_CHECK(brep_check::check(swept).valid());

    bool valid = false;

    MINI_CHECK(
        std::abs(
            cut_volume(
                box(
                    -6,
                    -6,
                    -8,
                    36,
                    26,
                    0
                ),
                swept,
                valid
            ) -
                10696.4617716
        ) < 1e-4
    );
    MINI_CHECK(valid);

    const BRep straight = brep_sweep::carry(
        wheel,
        Curve::line(Point(0, 0, 0), Point(10, 0, 0)),
        Vector(0, 0, 1)
    );

    MINI_CHECK(straight.is_solid());
    MINI_CHECK(straight.face_count() == 8);
    MINI_CHECK(brep_check::check(straight).valid());

    const double hole = Tolerance::PI *
        (2 * 0.5 * 2.25 - Tolerance::PI * 1.5 * 0.25 + 4.0 / 3.0 * 0.125);

    MINI_CHECK(
        std::abs(
            straight.volume_exact(1e-9) -
                (Tolerance::TWO_PI * Tolerance::PI * 1.5 * 0.25 +
                10 * (4 * 1.5 * 0.5 + Tolerance::PI * 0.25) + hole)
        ) < 1e-6
    );

    bool rejected = false;

    try {
        brep_sweep::carry(
            wheel,
            bezier({Point(0, 0, 0), Point(8, 0, 0), Point(16, 8, 0), Point(16, 16, 0)}),
            Vector(0, 0, 1)
        );
    } catch (const std::runtime_error&) {
        rejected = true;
    }

    MINI_CHECK(rejected);

    BRep along = BRep::create_torus(1.5, 0.5);
    along.transform(Xform::rotation_y(Tolerance::HALF_PI));

    rejected = false;

    try {
        brep_sweep::carry(along, bezier(bend), Vector(0, 0, 1));
    } catch (const std::runtime_error&) {
        rejected = true;
    }

    MINI_CHECK(rejected);
}

/// Convex solids under slides, turns, screws and tumbles, and a hypoid tooth cut from its blank.
MINI_TEST("BRep Sweep Frame", "Drive") {
    const BRep slid = brep_sweep::drive(
        box(
            0,
            0,
            0,
            10,
            6,
            4
        ),
        slid_aslant,
        0,
        1
    );

    MINI_CHECK(slid.is_solid());
    MINI_CHECK(brep_check::check(slid).valid());
    MINI_CHECK(std::abs(slid.volume_exact(1e-9) - 812) < 1e-6);

    BRep bar = box(
        4,
        -1,
        0,
        6,
        1,
        3
    );
    bar.transform(Xform::rotation(Vector(1, 2, 0.5), 0.4));
    BRep far = bar;
    far.transform(Xform::translation(20, 0, 0));
    const BRep turned = brep_sweep::drive(
        far,
        turned_about_z,
        0,
        1.0
    );

    MINI_CHECK(turned.is_solid());
    MINI_CHECK(brep_check::check(turned).valid());
    MINI_CHECK(
        std::abs(
            turned.volume_exact(1e-9) -
                brep_sweep::turn(
                    far,
                    Point(0, 0, 0),
                    Vector(0, 0, 1),
                    1.0
                )
                .volume_exact(1e-9)
        ) < 1e-6
    );

    const BRep screwed = brep_sweep::drive(
        far,
        screwed_about_z,
        0,
        1.0
    );

    MINI_CHECK(screwed.is_solid());
    MINI_CHECK(brep_check::check(screwed).valid());
    MINI_CHECK(
        std::abs(
            screwed.volume_exact(1e-9) -
                brep_sweep::screw(
                    far,
                    Point(0, 0, 0),
                    Vector(0, 0, 1),
                    Tolerance::PI,
                    1.0
                )
                .volume_exact(1e-9)
        ) < 1e-6
    );

    const BRep near_turned = brep_sweep::drive(
        bar,
        turned_about_z,
        0,
        2.0
    );

    MINI_CHECK(near_turned.is_solid());
    MINI_CHECK(brep_check::check(near_turned).valid());
    MINI_CHECK(
        std::abs(
            near_turned.volume_exact(1e-9) -
                brep_sweep::turn(
                    bar,
                    Point(0, 0, 0),
                    Vector(0, 0, 1),
                    2.0
                )
                .volume_exact(1e-9)
        ) < 1e-5
    );

    const BRep near_screwed = brep_sweep::drive(
        bar,
        screwed_about_z,
        0,
        2.0
    );

    MINI_CHECK(near_screwed.is_solid());
    MINI_CHECK(brep_check::check(near_screwed).valid());
    MINI_CHECK(
        std::abs(
            near_screwed.volume_exact(1e-9) -
                brep_sweep::screw(
                    bar,
                    Point(0, 0, 0),
                    Vector(0, 0, 1),
                    Tolerance::PI,
                    2.0
                )
                .volume_exact(1e-9)
        ) < 1e-5
    );

    const BRep tumbled = brep_sweep::drive(
        box(
            2.4,
            -0.6,
            1.4,
            3.6,
            0.6,
            2.6
        ),
        tumble,
        -75 * Tolerance::TO_RADIANS,
        75 * Tolerance::TO_RADIANS
    );

    MINI_CHECK(tumbled.is_solid());
    MINI_CHECK(brep_check::check(tumbled).valid());
    MINI_CHECK(std::abs(tumbled.volume_exact(1e-9) - 11.099319390759) < 1e-6);

    const double r5 = std::sqrt(5.0);
    const double cone = 15 * r5;

    const BRep blank = brep_sweep::revolve(
        brep_sweep::face(
            brep_sweep::polygon({
                cone_point(cone, -2),
                cone_point(cone, 6),
                cone_point(cone - 10, 6),
                cone_point(cone - 10, -2 * (cone - 10) / cone)
            })
        ),
        Point(0, 0, 0),
        Vector(0, 0, 1)
    );
    std::vector<Point> in;
    std::vector<Point> out;

    for (const std::pair<double, double>& corner :
        {std::pair{-2.5, -1.0}, std::pair{-2.5, 1.0}, std::pair{2.5, 1.0}, std::pair{2.5, -1.0}}) {
        const double u = corner.first;
        const double side = corner.second;
        in.push_back(tooth_corner(u, side, cone - 12));
        out.push_back(tooth_corner(u, side, cone + 2));
    }

    std::vector<BRep> sides{
        brep_sweep::face(brep_sweep::polygon(in)),
        brep_sweep::face(brep_sweep::polygon(out))
    };

    for (int i = 0; i < 4; ++i)
        sides.push_back(
            brep_sweep::face(
                brep_sweep::polygon({in[i], in[(i + 1) % 4], out[(i + 1) % 4], out[i]})
            )
        );

    BRep tooth = brep_sew::solid(sides);
    tooth.transform(Xform::rotation_z(std::asin(24 / (75 - 5 * r5))));
    const BRep swept_tooth = brep_sweep::drive(
        tooth,
        hypoid,
        -70 * Tolerance::TO_RADIANS,
        70 * Tolerance::TO_RADIANS
    );

    MINI_CHECK(swept_tooth.is_solid());
    MINI_CHECK(brep_check::check(swept_tooth).valid());

    bool valid = false;

    MINI_CHECK(std::abs(cut_volume(blank, swept_tooth, valid) - 11792.2464578) < 1e-4);
    MINI_CHECK(valid);

    bool rejected = false;

    try {
        brep_sweep::drive(
            box(
                4,
                -1,
                0,
                6,
                1,
                3
            ),
            turned_about_z,
            0,
            2.0
        );
    } catch (const std::runtime_error&) {
        rejected = true;
    }

    MINI_CHECK(rejected);

    rejected = false;

    try {
        brep_sweep::drive(
            box(
                0,
                0,
                0,
                2,
                2,
                2
            ),
            slid_diagonally,
            1,
            1
        );
    } catch (const std::runtime_error&) {
        rejected = true;
    }

    MINI_CHECK(rejected);

    rejected = false;

    try {
        brep_sweep::drive(
            BRep::create_cylinder(1, 2),
            slid_along_x,
            0,
            1
        );
    } catch (const std::runtime_error&) {
        rejected = true;
    }

    MINI_CHECK(rejected);
}
