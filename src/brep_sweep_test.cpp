#include "bop.h"
#include "brep_area.h"
#include "brep_check.h"
#include "brep_sew.h"
#include "brep_sweep.h"
#include "mini_test.h"
#include "tolerance.h"
#include "xform.h"
#include <cmath>
#include <map>
#include <stdexcept>

using namespace laika_cpp;
using namespace laika_cpp::mini_test;

namespace {

const Point O(0, 0, 0);
const Vector Z(0, 0, 1);

/// A valid solid of this volume and area, each to a relative 1e-8.
bool measures(const BRep& b, double volume, double area) {
    return brep_check::check(b).valid() && b.is_solid() &&
        std::abs(b.volume_exact(1e-9) - volume) <= 1e-8 * volume &&
        std::abs(brep_area::area(b) - area) <= 1e-8 * area;
}

/// The number of faces on surfaces of a kind.
int count(const BRep& b, Surface::Kind kind) {
    int n = 0;

    for (const BRepFace& f : b.m_faces)
        n += b.m_surfaces[f.surface_index].kind() == kind;

    return n;
}

/// The circle of a radius about (x, y) in the xy plane.
Curve circle_xy(double x, double y, double r) {
    return Curve::circle(
        Point(x, y, 0),
        Vector(1, 0, 0),
        Vector(0, 1, 0),
        r
    );
}

/// The points (x, z) as a polygon of the xz plane.
std::vector<Curve> xz(const std::vector<std::array<double, 2>>& points) {
    std::vector<Point> p;

    for (const std::array<double, 2>& q : points)
        p.push_back(Point(q[0], 0, q[1]));

    return brep_sweep::polygon(p);
}

/// The corners of a square at height z, of half a side, turned about z.
std::vector<Point> square_corners(double half, double z, double turn = 0.0) {
    const double reach = half * std::sqrt(2.0);
    std::vector<Point> corners;

    for (int i = 0; i < 4; ++i) {
        const double angle = turn + Tolerance::PI / 4 + i * Tolerance::HALF_PI;
        corners.push_back(Point(reach * std::cos(angle), reach * std::sin(angle), z));
    }

    return corners;
}

/// Four spirals from the corners of a square of half a side, narrowing round a quarter turn.
std::vector<Curve> bend_ring(double half) {
    const std::vector<std::pair<double, double>> corners = {{-1, -1}, {1, -1}, {1, 1}, {-1, 1}};
    std::vector<Curve> ring;

    for (const std::pair<double, double>& corner : corners)
        ring.push_back(
            brep_sweep::spiral(
                O,
                Z,
                -12.0 * corner.second,
                Tolerance::HALF_PI,
                Point(30.0 + corner.first * half, 0.0, corner.second * half),
                -12.0 * corner.first
            )
        );

    return ring;
}

/// A ring at (cx, cz) tumbled by a turn about z and one about an axis that tilts and leans.
BRep tumbled_ring(
    double cx,
    double cz,
    double minor,
    double rate,
    double lean,
    double tilt,
    double arm,
    double roll,
    double seen = -1.0
) {
    const Vector axis(
        std::cos(tilt),
        std::sin(tilt) * std::cos(lean),
        std::sin(tilt) * std::sin(lean)
    );

    return brep_sweep::tumble(
        BRep::create_torus(1.0, minor).transformed(Xform::translation(cx, 0, cz)),
        Point(2, 0, 0),
        Z,
        rate,
        Point(0, arm * std::cos(lean), arm * std::sin(lean)),
        axis,
        seen,
        -roll,
        roll
    );
}

}

/// The areas of the primitives against their formulas.
MINI_TEST("BRep Sweep", "Area Of Primitives") {
    MINI_CHECK(std::abs(brep_area::area(BRep::create_box(2, 3, 4)) - 52) < 52e-10);
    MINI_CHECK(
        std::abs(brep_area::area(BRep::create_cylinder(2, 5)) - 28 * Tolerance::PI) <
            28e-10 * Tolerance::PI
    );
    MINI_CHECK(
        std::abs(brep_area::area(BRep::create_sphere(3)) - 36 * Tolerance::PI) <
            36e-10 * Tolerance::PI
    );
    MINI_CHECK(
        std::abs(brep_area::area(BRep::create_cone(3, 4)) - 24 * Tolerance::PI) <
            24e-10 * Tolerance::PI
    );
    MINI_CHECK(
        std::abs(brep_area::area(BRep::create_torus(5, 2)) - 40 * Tolerance::PI * Tolerance::PI) <
            40e-10 * Tolerance::PI * Tolerance::PI
    );
    MINI_CHECK(
        std::abs(
            brep_area::area(
                BRep::create_block_with_hole(
                    4,
                    4,
                    2,
                    1
                )
            ) -
                (64 - Tolerance::TWO_PI + 4 * Tolerance::PI)
        ) < 1e-8
    );
}

/// A square with a round hole and a half disk; open, bent and crossed outlines are refused.
MINI_TEST("BRep Sweep", "Face") {
    const BRep square = brep_sweep::face(
        brep_sweep::polygon({Point(0, 0, 0), Point(2, 0, 0), Point(2, 2, 0), Point(0, 2, 0)}),
        {{circle_xy(1, 1, 0.5)}}
    );

    MINI_CHECK(square.face_count() == 1);
    MINI_CHECK(square.solid_count() == 0);
    MINI_CHECK(square.m_faces[0].wires.size() == 2);
    MINI_CHECK(std::abs(brep_area::area(square) - (4 - 0.25 * Tolerance::PI)) < 1e-9);

    const Curve bulge = brep_sweep::arc(Point(1, 0, 0), Point(0, 1, 0), Point(-1, 0, 0));

    MINI_CHECK(bulge.kind() == Curve::Kind::Circle);
    MINI_CHECK(std::abs(bulge.radius() - 1) < 1e-14);
    MINI_CHECK(bulge.point_at(bulge.domain().second).distance(Point(-1, 0, 0)) < 1e-14);
    MINI_CHECK(
        std::abs(
            brep_area::area(
                brep_sweep::face({bulge, Curve::line(Point(-1, 0, 0), Point(1, 0, 0))})
            ) -
                Tolerance::HALF_PI
        ) < 1e-9
    );

    bool rejected = false;

    try {
        brep_sweep::face({
            Curve::line(Point(0, 0, 0), Point(1, 0, 0)),
            Curve::line(Point(1, 0, 0), Point(1, 1, 0))
        });
    } catch (const std::runtime_error&) {
        rejected = true;
    }

    MINI_CHECK(rejected);

    rejected = false;

    try {
        brep_sweep::face(
            brep_sweep::polygon({Point(0, 0, 0), Point(1, 0, 0), Point(1, 1, 1), Point(0, 1, 0)})
        );
    } catch (const std::runtime_error&) {
        rejected = true;
    }

    MINI_CHECK(rejected);

    rejected = false;

    try {
        brep_sweep::face(
            brep_sweep::polygon({Point(0, 0, 0), Point(1, 1, 0), Point(1, 0, 0), Point(0, 1, 0)})
        );
    } catch (const std::runtime_error&) {
        rejected = true;
    }

    MINI_CHECK(rejected);
}

/// Polygons, circles, slots, an ellipse and a spline; a flat way or a solid is refused.
MINI_TEST("BRep Sweep", "Extrude") {
    const std::vector<Point> l{
        Point(0, 0, 0),
        Point(20, 0, 0),
        Point(20, 5, 0),
        Point(5, 5, 0),
        Point(5, 15, 0),
        Point(0, 15, 0)
    };
    const BRep prism = brep_sweep::extrude(
        brep_sweep::face(brep_sweep::polygon(l)),
        Vector(0, 0, 8)
    );

    MINI_CHECK(measures(prism, 150 * 8, 2 * 150 + 70 * 8));
    MINI_CHECK(prism.face_count() == 8);
    MINI_CHECK(count(prism, Surface::Kind::Plane) == 8);

    std::vector<Point> clockwise(l.rbegin(), l.rend());

    MINI_CHECK(measures(
        brep_sweep::extrude(brep_sweep::face(brep_sweep::polygon(clockwise)), Vector(0, 0, -8)),
        150 * 8,
        2 * 150 + 70 * 8
    ));

    const BRep aslant = brep_sweep::extrude(
        brep_sweep::face(
            brep_sweep::polygon({Point(0, 0, 0), Point(2, 0, 0), Point(2, 3, 0), Point(0, 3, 0)})
        ),
        Vector(1, 0, 4)
    );

    MINI_CHECK(measures(aslant, 24, 12 + 2 * 3 * std::sqrt(17.0) + 2 * 2 * 4));

    const BRep cylinder = brep_sweep::extrude(
        brep_sweep::face({circle_xy(1, 2, 3)}),
        Vector(0, 0, 5)
    );

    MINI_CHECK(measures(cylinder, 45 * Tolerance::PI, 18 * Tolerance::PI + 30 * Tolerance::PI));
    MINI_CHECK(cylinder.face_count() == 3);
    MINI_CHECK(count(cylinder, Surface::Kind::Cylinder) == 1);
    MINI_CHECK(measures(
        brep_sweep::extrude(brep_sweep::face({circle_xy(1, 2, 3)}), Vector(0, 0, -5)),
        45 * Tolerance::PI,
        48 * Tolerance::PI
    ));

    const std::vector<Curve> slot{
        Curve::line(Point(-4, -2, 0), Point(4, -2, 0)),
        brep_sweep::arc(Point(4, -2, 0), Point(6, 0, 0), Point(4, 2, 0)),
        Curve::line(Point(4, 2, 0), Point(-4, 2, 0)),
        brep_sweep::arc(Point(-4, 2, 0), Point(-6, 0, 0), Point(-4, -2, 0))
    };
    const BRep plate = brep_sweep::extrude(
        brep_sweep::face(slot, {{circle_xy(0, 0, 1)}}),
        Vector(0, 0, 3)
    );
    const double base = 32 + 4 * Tolerance::PI - Tolerance::PI;

    MINI_CHECK(
        measures(plate, base * 3, 2 * base + (16 + 4 * Tolerance::PI + Tolerance::TWO_PI) * 3)
    );
    MINI_CHECK(count(plate, Surface::Kind::Cylinder) == 3);
    MINI_CHECK(plate.face_count() == 7);

    const BRep elliptic = brep_sweep::extrude(
        brep_sweep::face({Curve::ellipse(
            O,
            Vector(1, 0, 0),
            Vector(0, 1, 0),
            5,
            3
        )}),
        Vector(0, 0, 10)
    );

    MINI_CHECK(brep_check::check(elliptic).valid());
    MINI_CHECK(count(elliptic, Surface::Kind::Extrusion) == 1);
    MINI_CHECK(
        std::abs(elliptic.volume_exact(1e-9) - 150 * Tolerance::PI) < 150e-8 * Tolerance::PI
    );
    MINI_CHECK(
        std::abs(brep_area::area(elliptic) - (30 * Tolerance::PI + 10 * 25.526998863398131)) < 1e-6
    );

    const NurbsCurve rounded = NurbsCurve::create(
        true,
        2,
        {Point(10, 10, 0), Point(-10, 10, 0), Point(-10, -10, 0), Point(10, -10, 0)}
    );
    const BRep spline = brep_sweep::extrude(brep_sweep::face({Curve(rounded)}), Vector(0, 0, 10));

    MINI_CHECK(brep_check::check(spline).valid());
    MINI_CHECK(spline.is_solid());
    MINI_CHECK(std::abs(spline.volume_exact(1e-9) - 10000.0 / 3) < 1e-4);

    bool rejected = false;

    try {
        brep_sweep::extrude(brep_sweep::face({circle_xy(0, 0, 1)}), Vector(1, 0, 0));
    } catch (const std::runtime_error&) {
        rejected = true;
    }

    MINI_CHECK(rejected);

    rejected = false;

    try {
        brep_sweep::extrude(prism, Vector(0, 0, 1));
    } catch (const std::runtime_error&) {
        rejected = true;
    }

    MINI_CHECK(rejected);
}

/// Washers, cones, balls, tori, lemons and conics about an axis; none may cross it.
MINI_TEST("BRep Sweep", "Revolve") {
    const BRep section = brep_sweep::face(xz({{6, 0}, {10, 0}, {10, 4}, {6, 4}}));
    const BRep washer = brep_sweep::revolve(section, O, Z);

    MINI_CHECK(measures(washer, 256 * Tolerance::PI, 256 * Tolerance::PI));
    MINI_CHECK(washer.face_count() == 4);
    MINI_CHECK(count(washer, Surface::Kind::Cylinder) == 2);
    MINI_CHECK(count(washer, Surface::Kind::Plane) == 2);

    const BRep sector = brep_sweep::revolve(
        section,
        O,
        Z,
        Tolerance::HALF_PI
    );

    MINI_CHECK(measures(sector, 64 * Tolerance::PI, 64 * Tolerance::PI + 32));
    MINI_CHECK(sector.face_count() == 6);
    MINI_CHECK(measures(
        brep_sweep::revolve(
            section,
            O,
            Z,
            -0.75 * Tolerance::PI
        ),
        96 * Tolerance::PI,
        96 * Tolerance::PI + 32
    ));
    MINI_CHECK(measures(
        brep_sweep::revolve(
            section,
            Point(5, 0, 0),
            Vector(0, 0, -1),
            Tolerance::TWO_PI
        ),
        Tolerance::PI * (25 - 1) * 4,
        Tolerance::TWO_PI * 24 + Tolerance::TWO_PI * 6 * 4
    ));

    const BRep cone = brep_sweep::revolve(brep_sweep::face(xz({{0, 0}, {3, 0}, {0, 4}})), O, Z);

    MINI_CHECK(measures(cone, 12 * Tolerance::PI, 24 * Tolerance::PI));
    MINI_CHECK(cone.face_count() == 2);
    MINI_CHECK(count(cone, Surface::Kind::Cone) == 1);
    MINI_CHECK(measures(
        brep_sweep::revolve(
            brep_sweep::face(xz({{0, 0}, {3, 0}, {0, 4}})),
            O,
            Z,
            Tolerance::PI / 3
        ),
        Tolerance::TWO_PI,
        4 * Tolerance::PI + 12
    ));
    MINI_CHECK(measures(
        brep_sweep::revolve(brep_sweep::face(xz({{0, 0}, {5, 0}, {2, 6}, {0, 6}})), O, Z),
        78 * Tolerance::PI,
        29 * Tolerance::PI + 7 * Tolerance::PI * std::sqrt(45.0)
    ));
    MINI_CHECK(measures(
        brep_sweep::revolve(brep_sweep::face(xz({{0, -4}, {3, 0}, {0, 4}})), O, Z),
        24 * Tolerance::PI,
        30 * Tolerance::PI
    ));

    const std::vector<Curve> half{
        brep_sweep::arc(Point(0, 0, -5), Point(5, 0, 0), Point(0, 0, 5)),
        Curve::line(Point(0, 0, 5), Point(0, 0, -5))
    };
    const BRep ball = brep_sweep::revolve(brep_sweep::face(half), O, Z);

    MINI_CHECK(measures(ball, 500 * Tolerance::PI / 3, 100 * Tolerance::PI));
    MINI_CHECK(ball.face_count() == 1);
    MINI_CHECK(count(ball, Surface::Kind::Sphere) == 1);
    MINI_CHECK(measures(
        brep_sweep::revolve(
            brep_sweep::face(half),
            O,
            Z,
            Tolerance::HALF_PI
        ),
        125 * Tolerance::PI / 3,
        25 * Tolerance::PI + 25 * Tolerance::PI
    ));

    const Curve tube = Curve::circle(
        Point(10, 0, 0),
        Vector(1, 0, 0),
        Vector(0, 0, 1),
        2
    );
    const BRep torus = brep_sweep::revolve(brep_sweep::face({tube}), O, Z);

    MINI_CHECK(
        measures(torus, 80 * Tolerance::PI * Tolerance::PI, 80 * Tolerance::PI * Tolerance::PI)
    );
    MINI_CHECK(torus.face_count() == 1);
    MINI_CHECK(count(torus, Surface::Kind::Torus) == 1);
    MINI_CHECK(measures(
        brep_sweep::revolve(
            brep_sweep::face({tube}),
            O,
            Z,
            Tolerance::PI
        ),
        40 * Tolerance::PI * Tolerance::PI,
        40 * Tolerance::PI * Tolerance::PI + 8 * Tolerance::PI
    ));

    const double theta = std::acos(0.6);
    const BRep lemon = brep_sweep::revolve(
        brep_sweep::face({
            brep_sweep::arc(Point(0, 0, -4), Point(2, 0, 0), Point(0, 0, 4)),
            Curve::line(Point(0, 0, 4), Point(0, 0, -4))
        }),
        O,
        Z
    );

    MINI_CHECK(measures(
        lemon,
        Tolerance::TWO_PI * (236.0 / 3 - 75 * theta),
        20 * Tolerance::PI * (4 - 3 * theta)
    ));
    MINI_CHECK(count(lemon, Surface::Kind::Revolution) == 1);

    const Curve parabola = Curve::parabola(
        O,
        Vector(0, 0, 1),
        Vector(1, 0, 0),
        2,
        0,
        8
    );
    const BRep paraboloid = brep_sweep::revolve(
        brep_sweep::face({
            parabola,
            Curve::line(Point(8, 0, 8), Point(0, 0, 8)),
            Curve::line(Point(0, 0, 8), O)
        }),
        O,
        Z
    );

    MINI_CHECK(measures(
        paraboloid,
        256 * Tolerance::PI,
        32 * Tolerance::PI / 3 * (5 * std::sqrt(5.0) - 1) + 64 * Tolerance::PI
    ));
    MINI_CHECK(paraboloid.face_count() == 2);

    const double reach = std::asinh(1.0);
    const Curve hyperbola = Curve::hyperbola(
        O,
        Vector(1, 0, 0),
        Vector(0, 0, 1),
        4,
        6,
        -reach,
        reach
    );
    const double r = 4 * std::sqrt(2.0);
    const BRep hyperboloid = brep_sweep::revolve(
        brep_sweep::face({
            hyperbola,
            Curve::line(Point(r, 0, 6), Point(0, 0, 6)),
            Curve::line(Point(0, 0, 6), Point(0, 0, -6)),
            Curve::line(Point(0, 0, -6), Point(r, 0, -6))
        }),
        O,
        Z
    );

    MINI_CHECK(brep_check::check(hyperboloid).valid());
    MINI_CHECK(
        std::abs(hyperboloid.volume_exact(1e-9) - 256 * Tolerance::PI) < 256e-8 * Tolerance::PI
    );
    MINI_CHECK(std::abs(brep_area::area(hyperboloid) - 564.4508882371365) < 1e-6);

    const BRep far = brep_sweep::revolve(
        brep_sweep::face({
            brep_sweep::arc(Point(20, 0, -0.5), Point(20, 0.5, 0), Point(20, 0, 0.5)),
            Curve::line(Point(20, 0, 0.5), Point(20, 0, -0.5))
        }),
        O,
        Z,
        7 * Tolerance::PI / 9
    );

    MINI_CHECK(brep_check::check(far).valid());
    MINI_CHECK(far.is_solid());
    MINI_CHECK(std::abs(far.volume_exact(1e-9) - 7 * Tolerance::PI / 108) < 1e-8);

    bool rejected = false;

    try {
        brep_sweep::revolve(brep_sweep::face(xz({{-1, 0}, {3, 0}, {3, 4}})), O, Z);
    } catch (const std::runtime_error&) {
        rejected = true;
    }

    MINI_CHECK(rejected);

    rejected = false;

    try {
        brep_sweep::revolve(brep_sweep::face({circle_xy(5, 0, 1)}), O, Z);
    } catch (const std::runtime_error&) {
        rejected = true;
    }

    MINI_CHECK(rejected);
}

/// Frusta, a pyramid, a twisted duct, a cone and a square to a circle; counts must match.
MINI_TEST("BRep Sweep", "Loft") {
    const BRep frustum = brep_sweep::loft(
        brep_sweep::polygon(square_corners(2, 0)),
        brep_sweep::polygon(square_corners(1, 3))
    );

    MINI_CHECK(measures(frustum, 28, 20 + 12 * std::sqrt(10.0)));
    MINI_CHECK(count(frustum, Surface::Kind::Plane) == 6);

    std::vector<Curve> rails;
    std::vector<Curve> twisted;

    for (int i = 0; i < 4; ++i) {
        rails.push_back(Curve::line(square_corners(2, 0)[i], square_corners(1, 3)[i]));
        twisted.push_back(
            Curve::line(square_corners(2, 0)[i], square_corners(1, 3, Tolerance::PI / 4)[i])
        );
    }

    const BRep skinned = brep_sweep::skin(rails);

    MINI_CHECK(measures(skinned, 28, 20 + 12 * std::sqrt(10.0)));
    MINI_CHECK(count(skinned, Surface::Kind::Plane) == 6);

    std::vector<Curve> ridges;

    for (int i = 0; i < 4; ++i)
        ridges.push_back(Curve::line(square_corners(2, 0)[i], Point(0, 0, 3)));

    const BRep pyramid = brep_sweep::skin(ridges);

    MINI_CHECK(measures(pyramid, 16, 16 + 8 * std::sqrt(13.0)));
    MINI_CHECK(pyramid.face_count() == 5);

    const BRep duct = brep_sweep::skin(twisted);

    MINI_CHECK(brep_check::check(duct).valid());
    MINI_CHECK(count(duct, Surface::Kind::Nurbs) == 4);
    MINI_CHECK(
        std::abs(duct.volume_exact(1e-9) - (16 + 4 * (5 + 2 * std::sqrt(2.0)) + 4) / 2) < 1e-7
    );

    std::vector<Curve> arcs;
    std::vector<Curve> apex;

    for (int i = 0; i < 4; ++i) {
        arcs.push_back(
            Curve::circle(
                Point(0, 0, 0),
                Vector(1, 0, 0),
                Vector(0, 1, 0),
                3,
                i * Tolerance::HALF_PI,
                (i + 1) * Tolerance::HALF_PI
            )
        );
        apex.push_back(brep_sweep::point(Point(0, 0, 4)));
    }

    const BRep cone = brep_sweep::loft(arcs, apex);

    MINI_CHECK(measures(cone, 12 * Tolerance::PI, 24 * Tolerance::PI));
    MINI_CHECK(cone.face_count() == 5);

    std::vector<Curve> lower;
    std::vector<Curve> upper;

    for (int i = 0; i < 4; ++i) {
        const double a = i * Tolerance::HALF_PI;
        const Point touch(15 * std::cos(a), 15 * std::sin(a), 30);
        const Point next(
            15 * std::cos(a + Tolerance::HALF_PI),
            15 * std::sin(a + Tolerance::HALF_PI),
            30
        );
        lower.push_back(
            Curve::line(square_corners(20, 0, -Tolerance::HALF_PI)[i], square_corners(20, 0)[i])
        );
        upper.push_back(brep_sweep::point(touch));
        lower.push_back(brep_sweep::point(square_corners(20, 0)[i]));
        upper.push_back(
            brep_sweep::arc(
                touch,
                Point(
                    15 * std::cos(a + Tolerance::PI / 4),
                    15 * std::sin(a + Tolerance::PI / 4),
                    30
                ),
                next
            )
        );
    }

    const BRep transition = brep_sweep::loft(lower, upper);

    MINI_CHECK(brep_check::check(transition).valid());
    MINI_CHECK(transition.face_count() == 10);
    MINI_CHECK(std::abs(transition.volume_exact(1e-9) - (28000 + 2250 * Tolerance::PI)) < 1e-4);

    bool rejected = false;

    try {
        brep_sweep::loft(arcs, {apex[0]});
    } catch (const std::runtime_error&) {
        rejected = true;
    }

    MINI_CHECK(rejected);
}

/// Bars and pipes round arcs and mitered corners; paths that fold or break are refused.
MINI_TEST("BRep Sweep", "Along A Path") {
    const std::vector<Curve> bar = brep_sweep::polygon({
        Point(0, -1, -1),
        Point(0, 1, -1),
        Point(0, 1, 1),
        Point(0, -1, 1)
    });
    const Curve disc = Curve::circle(
        Point(0, 0, 0),
        Vector(0, 1, 0),
        Vector(0, 0, 1),
        1
    );
    const Point a(0, 0, 0);
    const Point b(10, 0, 0);
    const Point c(10, 10, 0);
    const Point d(0, 10, 0);
    const BRep quarter = brep_sweep::along(
        brep_sweep::face({disc}),
        {Curve::circle(
            Point(0, 5, 0),
            Vector(0, -1, 0),
            Vector(1, 0, 0),
            5,
            0,
            Tolerance::HALF_PI
        )}
    );

    MINI_CHECK(measures(
        quarter,
        2.5 * Tolerance::PI * Tolerance::PI,
        5 * Tolerance::PI * Tolerance::PI + Tolerance::TWO_PI
    ));
    MINI_CHECK(count(quarter, Surface::Kind::Torus) == 1);

    const BRep bend = brep_sweep::along(
        brep_sweep::face({disc}),
        {
            Curve::line(a, b),
            Curve::circle(
                Point(10, 5, 0),
                Vector(0, -1, 0),
                Vector(1, 0, 0),
                5,
                0,
                Tolerance::HALF_PI
            ),
            Curve::line(Point(15, 5, 0), Point(15, 9, 0))
        }
    );
    const double length = 14 + 2.5 * Tolerance::PI;

    MINI_CHECK(
        measures(bend, Tolerance::PI * length, Tolerance::TWO_PI * length + Tolerance::TWO_PI)
    );
    MINI_CHECK(bend.face_count() == 5);

    const BRep elbow = brep_sweep::along(
        brep_sweep::face(bar),
        {Curve::line(a, b), Curve::line(b, c)}
    );

    MINI_CHECK(measures(elbow, 80, 168));
    MINI_CHECK(elbow.face_count() == 10);
    MINI_CHECK(count(elbow, Surface::Kind::Plane) == 10);

    const BRep pipe = brep_sweep::along(
        brep_sweep::face({disc}),
        {Curve::line(a, b), Curve::line(b, c), Curve::line(c, Point(10, 10, 10))}
    );

    MINI_CHECK(measures(pipe, 30 * Tolerance::PI, 62 * Tolerance::PI));
    MINI_CHECK(pipe.face_count() == 5);

    const BRep frame = brep_sweep::along(
        brep_sweep::face(bar),
        {Curve::line(a, b), Curve::line(b, c), Curve::line(c, d), Curve::line(d, a)}
    );

    MINI_CHECK(measures(frame, 160, 320));
    MINI_CHECK(frame.face_count() == 16);

    bool rejected = false;

    try {
        brep_sweep::along(brep_sweep::face(bar), {Curve::line(a, b), Curve::line(b, a)});
    } catch (const std::runtime_error&) {
        rejected = true;
    }

    MINI_CHECK(rejected);

    rejected = false;

    try {
        brep_sweep::along(brep_sweep::face(bar), {Curve::line(a, b), Curve::line(c, d)});
    } catch (const std::runtime_error&) {
        rejected = true;
    }

    MINI_CHECK(rejected);
}

/// A cube, balls, drums and rings slid and turned, one ring over itself.
MINI_TEST("BRep Sweep", "Solid Slid And Turned") {
    const BRep cube = brep_sweep::slide(BRep::create_box(10, 10, 10), Vector(3, 4, 5));

    MINI_CHECK(measures(cube, 2200, 600 + 20 * (std::sqrt(41.0) + std::sqrt(34.0) + 5)));

    const BRep capsule = brep_sweep::slide(BRep::create_sphere(2), Vector(0, 0, 5));

    MINI_CHECK(measures(capsule, 32 * Tolerance::PI / 3 + 20 * Tolerance::PI, 36 * Tolerance::PI));

    const BRep stadium = brep_sweep::slide(BRep::create_cylinder(2, 8), Vector(5, 0, 0));

    MINI_CHECK(measures(stadium, 32 * Tolerance::PI + 160, 40 * Tolerance::PI + 120));

    BRep ball = BRep::create_sphere(1);
    ball.transform(Xform::translation(5, 0, 0));
    const BRep sausage = brep_sweep::turn(
        ball,
        Point(0, 0, 0),
        Vector(0, 0, 1),
        Tolerance::HALF_PI
    );

    MINI_CHECK(measures(
        sausage,
        4 * Tolerance::PI / 3 + 2.5 * Tolerance::PI * Tolerance::PI,
        4 * Tolerance::PI + 5 * Tolerance::PI * Tolerance::PI
    ));

    BRep drum = BRep::create_cylinder(1, 2);
    drum.transform(Xform::translation(5, 0, -1));
    const BRep slot = brep_sweep::turn(
        drum,
        O,
        Z,
        Tolerance::HALF_PI
    );

    MINI_CHECK(measures(slot, 12 * Tolerance::PI, 26 * Tolerance::PI));
    MINI_CHECK(count(slot, Surface::Kind::Revolution) == 0);

    const BRep slid_ring = brep_sweep::slide(BRep::create_torus(6, 2), Vector(15, 0, 0));

    MINI_CHECK(measures(
        slid_ring,
        Tolerance::TWO_PI * 2 * 36 + Tolerance::PI * Tolerance::PI * 6 * 4 +
            4 * Tolerance::PI * 8 / 3.0 + 30 * (24 + Tolerance::TWO_PI),
        2 * (36 * Tolerance::PI + 180) + 4 * Tolerance::PI * (6 * Tolerance::PI + 4) +
            60 * Tolerance::PI
    ));

    BRep leaning_ring = BRep::create_torus(3, 1);
    leaning_ring.transform(
        Xform::translation(0, 0, 4) * Xform::rotation_y(65 * Tolerance::TO_RADIANS)
    );

    bool rejected = false;

    try {
        brep_sweep::slide(leaning_ring, Vector(0, 0, -2));
    } catch (const std::runtime_error&) {
        rejected = true;
    }

    MINI_CHECK(rejected);

    const BRep slid_folded = brep_sweep::slide(leaning_ring, Vector(0, 0, -8));

    MINI_CHECK(brep_check::check(slid_folded).valid());
    MINI_CHECK(slid_folded.is_solid());

    bop::Report fold_rep;
    const BRep punched = bop::apply(
        brep_sweep::extrude(
            brep_sweep::face(
                brep_sweep::polygon({
                    Point(-8, -8, -8),
                    Point(8, -8, -8),
                    Point(8, 8, -8),
                    Point(-8, 8, -8)
                })
            ),
            Vector(0, 0, 8)
        ),
        slid_folded,
        bop::Operation::Difference,
        0.0,
        &fold_rep
    );

    MINI_CHECK(fold_rep.failure.empty());
    MINI_CHECK(brep_check::check(punched).valid());
    MINI_CHECK(punched.is_solid());
    MINI_CHECK(std::abs(punched.volume_exact(1e-7) - 1907.00212) < 1e-4);
    MINI_CHECK(std::abs(brep_area::area(punched) - 1164.56867) < 1e-4);
}

/// Pipes along a helix and along Pythagorean-hodograph cubics of known length.
MINI_TEST("BRep Sweep", "Helix And Spline Paths") {
    const Curve helix = brep_sweep::spiral(
        O,
        Z,
        5,
        6 * Tolerance::PI,
        Point(10, 0, 0)
    );
    const Vector t0 = Vector(0, 10, 5.0 / Tolerance::TWO_PI).normalized();
    const Vector e1(1, 0, 0);
    const Vector e2 = t0.cross(e1);
    const BRep disk = brep_sweep::face({Curve::circle(
        Point(10, 0, 0),
        e1,
        e2,
        1
    )});
    const double L = std::sqrt(3600 * Tolerance::PI * Tolerance::PI + 225);
    const BRep coil = brep_sweep::along(disk, {helix});

    MINI_CHECK(measures(coil, Tolerance::PI * L, Tolerance::TWO_PI * (L + 1)));

    const BRep rounded = brep_sweep::along(
        disk,
        {helix},
        1e-7,
        true
    );

    MINI_CHECK(measures(rounded, Tolerance::PI * (L + 4.0 / 3.0), Tolerance::TWO_PI * (L + 2)));

    const Curve planar(
        NurbsCurve::create(false, 3, {O, Point(12, -16, 0), Point(32, -16, 0), Point(44, 0, 0)})
    );
    const Vector tp = Vector(3, -4, 0).normalized();
    const Vector ep1(0, 0, 1);
    const Vector ep2 = tp.cross(ep1);
    const BRep planar_pipe = brep_sweep::along(
        brep_sweep::face({Curve::circle(
            O,
            ep1,
            ep2,
            20
        )}),
        {planar}
    );

    MINI_CHECK(measures(planar_pipe, 20800 * Tolerance::PI, 2880 * Tolerance::PI));

    bool rejected = false;

    try {
        brep_sweep::along(
            brep_sweep::face({Curve::circle(
                O,
                ep1,
                ep2,
                30
            )}),
            {planar}
        );
    } catch (const std::runtime_error&) {
        rejected = true;
    }

    MINI_CHECK(rejected);

    const Curve twisted(
        NurbsCurve::create(false, 3, {O, Point(12, 16, 0), Point(26, 8, 0), Point(24, 0, 16)})
    );
    const Vector tt = Vector(3, 4, 0).normalized();
    const Vector et1(0, 0, 1);
    const Vector et2 = tt.cross(et1);
    const BRep twisted_pipe = brep_sweep::along(
        brep_sweep::face({Curve::circle(
            O,
            et1,
            et2,
            8
        )}),
        {twisted}
    );

    MINI_CHECK(measures(twisted_pipe, 2560 * Tolerance::PI, 768 * Tolerance::PI));

    const Curve rail(
        NurbsCurve::create(false, 3, {O, Point(16, 12, 0), Point(18, 26, 0), Point(12, 34, 0)})
    );
    const Vector u(-0.6, 0.8, 0);
    const Vector v(0, 0, 1);
    const BRep sq = brep_sweep::face(
        brep_sweep::polygon({
            O - u * 10 - v * 10,
            O + u * 10 - v * 10,
            O + u * 10 + v * 10,
            O - u * 10 + v * 10
        })
    );
    const BRep bar = brep_sweep::along(sq, {rail});

    MINI_CHECK(measures(bar, 16000, 4000));
    MINI_CHECK(count(bar, Surface::Kind::Plane) == 4);
}

/// A ball beside and across the axis, and a box screwed inside a rod.
MINI_TEST("BRep Sweep", "Solid Screwed") {
    BRep ball = BRep::create_sphere(1);
    ball.transform(Xform::translation(5, 0, 0));
    const BRep worm = brep_sweep::screw(
        ball,
        O,
        Z,
        4,
        Tolerance::TWO_PI
    );
    const double L = std::sqrt(100 * Tolerance::PI * Tolerance::PI + 16);

    MINI_CHECK(measures(worm, Tolerance::PI * (L + 4.0 / 3.0), Tolerance::TWO_PI * (L + 2)));

    BRep big_ball = BRep::create_sphere(2);
    big_ball.transform(Xform::translation(1.5, 0, 0));
    const BRep tight = brep_sweep::screw(
        big_ball,
        O,
        Z,
        3,
        4 * Tolerance::PI
    );

    MINI_CHECK(brep_check::check(tight).valid());
    MINI_CHECK(tight.is_solid());
    MINI_CHECK(std::abs(tight.volume_exact(1e-7) - 253.449373663) < 1e-6 * 253.449373663);
    MINI_CHECK(std::abs(brep_area::area(tight) - 220.3147392925) < 1e-6 * 220.3147392925);

    BRep tool = BRep::create_box(1, 1, 1);
    tool.transform(Xform::translation(3, 0, 2.5));
    const BRep rod = BRep::create_cylinder(5, 20);
    bop::Report report;
    const BRep cavity = bop::apply(
        rod,
        brep_sweep::screw(
            tool,
            O,
            Z,
            4,
            4 * Tolerance::PI
        ),
        bop::Operation::Difference,
        0.0,
        &report
    );

    MINI_CHECK(report.failure.empty());
    MINI_CHECK(brep_check::check(cavity).valid());
    MINI_CHECK(cavity.shell_count() == 2);
    MINI_CHECK(std::abs(cavity.volume_exact(1e-7) - 1522.316218895) < 1e-6 * 1522.316218895);
    MINI_CHECK(std::abs(brep_area::area(cavity) - 961.1374881545) < 1e-6 * 961.1374881545);
}

/// Profiles raised or turned up to a plane, a cylinder, a dome and a wall.
MINI_TEST("BRep Sweep", "Extrude And Revolve Up To Face") {
    BRep bracket = brep_sweep::extrude(
        brep_sweep::face(
            xz({{0, 0}, {40, 0}, {40, 6}, {6, 6}, {6, 24}, {40, 24}, {40, 30}, {0, 30}})
        ),
        Vector(0, 20, 0)
    );
    bracket.transform(Xform::translation(0, -10, 0));
    const BRep hole_profile = brep_sweep::face({Curve::circle(
        Point(28, 0, 30),
        Vector(1, 0, 0),
        Vector(0, 1, 0),
        4
    )});
    const BRep plug = brep_sweep::extrude_to(hole_profile, Vector(0, 0, -1), bracket);

    MINI_CHECK(measures(plug, 96 * Tolerance::PI, 80 * Tolerance::PI));

    BRep cyl = BRep::create_cylinder(10, 40);
    cyl.transform(Xform::translation(-20, 0, 0) * Xform::rotation_y(Tolerance::HALF_PI));
    const BRep sq = brep_sweep::face(
        brep_sweep::polygon({
            Point(-3, -3, 15),
            Point(3, -3, 15),
            Point(3, 3, 15),
            Point(-3, 3, 15)
        })
    );
    const BRep pad = brep_sweep::extrude_to(sq, Vector(0, 0, -1), cyl);
    const double pad_v = 6 * (90 - (3 * std::sqrt(91.0) + 100 * std::asin(0.3)));

    MINI_CHECK(brep_check::check(pad).valid());
    MINI_CHECK(pad.is_solid());
    MINI_CHECK(std::abs(pad.volume_exact(1e-8) - pad_v) <= 1e-7 * pad_v);

    BRep outer = BRep::create_sphere(20);
    BRep inner = BRep::create_sphere(18);
    BRep half = BRep::create_box(60, 60, 30);
    half.transform(Xform::translation(0, 0, -15));
    const BRep dome = bop::apply(
        bop::apply(outer, inner, bop::Operation::Difference),
        half,
        bop::Operation::Difference
    );
    const BRep post = brep_sweep::extrude_to(brep_sweep::face({circle_xy(0, 0, 3)}), Z, dome);
    const double z1 = std::sqrt(315.0);
    const double h = 18 - z1;

    MINI_CHECK(measures(
        post,
        9 * Tolerance::PI * z1 + Tolerance::PI * h * h * (54 - h) / 3,
        9 * Tolerance::PI + 6 * Tolerance::PI * z1 + 36 * Tolerance::PI * h
    ));

    BRep stop = brep_sweep::revolve(
        brep_sweep::face(xz({{0, 0}, {25, 0}, {25, 10}, {0, 10}})),
        O,
        Z,
        Tolerance::PI / 12
    );
    stop.transform(Xform::rotation_z(Tolerance::TWO_PI / 3));
    const BRep rib = brep_sweep::revolve_to(
        brep_sweep::face(xz({{5, 0}, {20, 0}, {20, 4}, {5, 4}})),
        O,
        Z,
        stop
    );

    MINI_CHECK(measures(rib, 500 * Tolerance::PI, 120 + 950 * Tolerance::PI / 3));

    BRep wall = BRep::create_box(30, 4, 10);
    wall.transform(Xform::translation(0, 6, 5));
    const BRep fin = brep_sweep::revolve_to(
        brep_sweep::face(xz({{5, 0}, {8, 0}, {8, 2}, {5, 2}})),
        O,
        Z,
        wall
    );
    const double fin_v = 64 * (Tolerance::PI / 6) + 4 * std::sqrt(48.0) - 25 * std::asin(0.8) - 12;

    MINI_CHECK(brep_check::check(fin).valid());
    MINI_CHECK(fin.is_solid());
    MINI_CHECK(std::abs(fin.volume_exact(1e-8) - fin_v) <= 1e-7 * fin_v);
}

/// An upright drum swung through a sector of a ring leaves a planar slot.
MINI_TEST("BRep Sweep", "Swung Drum Planar Slot") {
    const BRep ring = brep_sweep::revolve(
        brep_sweep::face(xz({{8, -1}, {12, -1}, {12, 1}, {8, 1}})),
        O,
        Z,
        Tolerance::PI / 3
    );
    BRep drum = BRep::create_cylinder(1, 1);
    drum.transform(
        Xform::rotation_z(-140 * Tolerance::TO_RADIANS) * Xform::translation(10, 0, -0.5)
    );
    bop::Report report;
    const BRep slotted = bop::apply(
        ring,
        brep_sweep::turn(
            drum,
            O,
            Z,
            170 * Tolerance::TO_RADIANS
        ),
        bop::Operation::Difference,
        0.0,
        &report
    );

    MINI_CHECK(report.failure.empty());
    MINI_CHECK(slotted.face_count() == 11);
    MINI_CHECK(count(slotted, Surface::Kind::Plane) == 6);
    MINI_CHECK(count(slotted, Surface::Kind::Cylinder) == 5);
    MINI_CHECK(measures(slotted, 137 * Tolerance::PI / 6, 52 * Tolerance::PI + 14));
}

/// A ball that holds the axis turned, and a large box screwed.
MINI_TEST("BRep Sweep", "Turn Enclosing Axis And Scaled Screw") {
    BRep ball = BRep::create_sphere(2);
    ball.transform(Xform::translation(1, 0, 0));
    const BRep swung_ball = brep_sweep::turn(
        ball,
        O,
        Z,
        Tolerance::TWO_PI / 3
    );

    MINI_CHECK(brep_check::check(swung_ball).valid());
    MINI_CHECK(swung_ball.is_solid());
    MINI_CHECK(std::abs(swung_ball.volume_exact(1e-7) - 59.3331943493) < 1e-4);
    MINI_CHECK(std::abs(brep_area::area(swung_ball) - 75.5328704563) < 1e-4);

    BRep tool100 = BRep::create_box(100, 100, 100);
    tool100.transform(Xform::translation(300, 0, 250));
    const BRep screwed100 = brep_sweep::screw(
        tool100,
        O,
        Z,
        400,
        Tolerance::TWO_PI / 3
    );

    MINI_CHECK(brep_check::check(screwed100).valid());
    MINI_CHECK(screwed100.is_solid());
}

/// A filled rim, a twisted taper, a narrowing duct and a pipe with a round corner.
MINI_TEST("BRep Sweep", "Coons Fill Conical Spiral Hollow Skin And Round Corner Pipe") {
    const std::array<Point, 4> top =
        {Point(0, 0, 5), Point(10, 0, 5), Point(10, 10, 15), Point(0, 10, 5)};
    const std::array<Point, 4> low =
        {Point(0, 0, 0), Point(10, 0, 0), Point(10, 10, 0), Point(0, 10, 0)};
    const std::vector<Curve> rim = brep_sweep::polygon({top[0], top[1], top[2], top[3]});
    std::vector<BRep> coons_sheets{
        brep_sweep::fill(rim),
        brep_sweep::face(brep_sweep::polygon({low[0], low[3], low[2], low[1]}))
    };

    for (int i = 0; i < 4; ++i) {
        const int j = (i + 1) % 4;
        NurbsCurve rev = rim[i].nurbs();
        rev.reverse();
        coons_sheets.push_back(
            brep_sweep::face({
                Curve::line(low[i], low[j]),
                Curve::line(low[j], top[j]),
                Curve(rev),
                Curve::line(top[i], low[i])
            })
        );
    }

    const BRep coons_solid = brep_sew::solid(coons_sheets);
    const double coons_I = std::sqrt(3.0) / 3.0 + (2.0 / 3.0) * std::log(2.0 + std::sqrt(3.0)) -
        Tolerance::PI / 18.0;
    MINI_CHECK(measures(coons_solid, 750.0, 400.0 + 100.0 * coons_I));

    std::vector<Curve> taper_rails;

    for (const Point& p :
        {Point(15, -15, 0), Point(15, 15, 0), Point(-15, 15, 0), Point(-15, -15, 0)})
        taper_rails.push_back(
            brep_sweep::spiral(
                O,
                Z,
                80.0,
                Tolerance::PI,
                p,
                -20.0 * std::sqrt(2.0)
            )
        );

    const BRep tapered = brep_sweep::skin(taper_rails);

    MINI_CHECK(brep_check::check(tapered).valid());
    MINI_CHECK(tapered.is_solid());
    MINI_CHECK(std::abs(tapered.volume_exact(1e-7) - 52000.0 / 3.0) < 1e-3);

    const BRep duct = brep_sweep::skin(bend_ring(9.0), {bend_ring(7.0)});

    MINI_CHECK(brep_check::check(duct).valid());
    MINI_CHECK(duct.is_solid());
    MINI_CHECK(std::abs(duct.volume_exact(1e-7) - 1560.0 * Tolerance::PI) < 1e-2);

    const BRep disk = brep_sweep::face({Curve::circle(
        Point(-30, 0, 0),
        Vector(0, 1, 0),
        Vector(0, 0, 1),
        3.0
    )});
    const BRep pipe = brep_sweep::along(
        disk,
        {Curve::line(Point(-30, 0, 0), O), Curve::line(O, Point(0, 30, 0))},
        1e-7,
        false,
        true
    );

    MINI_CHECK(measures(pipe, 549.0 * Tolerance::PI - 36.0, 387.0 * Tolerance::PI - 36.0));
}

/// An ellipsoid slid, a cube, a coin and a cone spun, and balls along paths.
MINI_TEST("BRep Sweep", "Ellipsoid Slide Spun Polyhedron Cone And Canal Paths") {
    BRep ell = BRep::create_sphere(1.0);
    ell.transform(Xform::translation(-2, -1.5, -4) * Xform::scale_xyz(3.0, 2.0, 1.5));
    const BRep slid_ell = brep_sweep::slide(ell, Vector(4, 3, 12));

    MINI_CHECK(brep_check::check(slid_ell).valid());
    MINI_CHECK(slid_ell.is_solid());
    MINI_CHECK(
        std::abs(
            slid_ell.volume_exact(1e-7) -
                (12.0 * Tolerance::PI + Tolerance::HALF_PI * std::sqrt(22041.0))
        ) < 1e-4
    );

    const BRep cube = BRep::create_box(2.0, 2.0, 2.0);
    const BRep spun_cube = brep_sweep::turn(
        cube,
        Point(-1, -1, -1),
        Vector(1, 1, 1),
        Tolerance::TWO_PI
    );
    const double cube_area = 4.0 * Tolerance::PI * std::sqrt(8.0 / 3.0) +
        Tolerance::TWO_PI * std::sqrt(2.0 / 3.0) * (std::sqrt(2.0) + std::asinh(1.0));
    MINI_CHECK(measures(spun_cube, 8.0 * Tolerance::PI / std::sqrt(3.0), cube_area));

    BRep coin = BRep::create_cylinder(2.0, 0.5);
    coin.transform(Xform::translation(2, 0, 0) * Xform::rotation_x(-Tolerance::HALF_PI));
    const BRep spun_coin = brep_sweep::turn(
        coin,
        O,
        Z,
        Tolerance::HALF_PI
    );

    MINI_CHECK(brep_check::check(spun_coin).valid());
    MINI_CHECK(spun_coin.is_solid());
    MINI_CHECK(std::abs(spun_coin.volume_exact(1e-7) - 46.5470010749) < 1e-5);
    MINI_CHECK(std::abs(brep_area::area(spun_coin) - 71.4550571539) < 1e-5);

    const Vector wc(std::cos(Tolerance::PI / 6.0), 0.0, std::sin(Tolerance::PI / 6.0));
    const Vector dc = wc * -1.0;
    BRep slant_cone = BRep::create_cone(7.0 * std::tan(25.0 * Tolerance::TO_RADIANS), 7.0);
    slant_cone.transform(
        Xform::translation(5.0 * wc[0], 0.0, 5.0 * wc[2]) *
            Xform::rotation(Vector(-dc[1], dc[0], 0.0), std::atan2(std::hypot(dc[0], dc[1]), dc[2]))
    );
    const BRep spun_cone = brep_sweep::turn(
        slant_cone,
        O,
        Z,
        150.0 * Tolerance::TO_RADIANS
    );

    MINI_CHECK(brep_check::check(spun_cone).valid());
    MINI_CHECK(spun_cone.is_solid());
    MINI_CHECK(std::abs(spun_cone.volume_exact(1e-7) - 288.495056967) < 1e-5);
    MINI_CHECK(std::abs(brep_area::area(spun_cone) - 267.008823656) < 1e-5);

    const Curve ph_cubic(
        NurbsCurve::create(false, 3, {O, Point(12, -16, 0), Point(32, -16, 0), Point(44, 0, 0)})
    );
    const BRep groove_ball = brep_sweep::along_solid(BRep::create_sphere(3.0), {ph_cubic});

    MINI_CHECK(measures(groove_ball, 504.0 * Tolerance::PI, 348.0 * Tolerance::PI));

    BRep arm_ball = BRep::create_sphere(1.0);
    arm_ball.transform(Xform::translation(5, 0, 0));
    const BRep trochoid = brep_sweep::turn_slide(
        arm_ball,
        O,
        Z,
        Tolerance::PI,
        Vector(25, 0, 0)
    );

    MINI_CHECK(measures(trochoid, 61.32537597321975, 126.8395421512259));
}

/// Rings, a rod and a spheroid whose contacts meet or leave a plane.
MINI_TEST("BRep Sweep", "Torus Turn Meeting Cylinder And NonPlanar Contour") {
    BRep flat_ring = BRep::create_torus(3, 1);
    flat_ring.transform(Xform::translation(8, 0, 0));
    const BRep stadium_ring = brep_sweep::turn(
        flat_ring,
        O,
        Z,
        Tolerance::TWO_PI
    );

    MINI_CHECK(measures(
        stadium_ring,
        16 * Tolerance::PI * (12 + Tolerance::PI),
        16 * Tolerance::PI * (12 + Tolerance::TWO_PI)
    ));

    BRep rod = BRep::create_cylinder(0.5, 8.0);
    rod.transform(Xform::translation(-3, 0, 0) * Xform::rotation_y(Tolerance::HALF_PI));
    const BRep spun = brep_sweep::turn(
        rod,
        O,
        Z,
        Tolerance::TWO_PI / 3
    );

    MINI_CHECK(brep_check::check(spun).valid());
    MINI_CHECK(spun.is_solid());
    MINI_CHECK(count(spun, Surface::Kind::Sphere) >= 2);

    BRep tilted_ring = BRep::create_torus(3, 1);
    tilted_ring.transform(Xform::rotation_y(35 * Tolerance::TO_RADIANS));
    const BRep slid_lean = brep_sweep::slide(tilted_ring, Vector(0, 0, -4));

    MINI_CHECK(brep_check::check(slid_lean).valid());
    MINI_CHECK(slid_lean.is_solid());
    MINI_CHECK(slid_lean.volume_exact(1e-6) > 6 * Tolerance::PI * Tolerance::PI + 40.0);

    const double h = std::atan(Tolerance::TWO_PI * 4.75 / 30.0);
    const Point c(10.5, 0, 0);
    const Vector along(0, std::cos(h), -std::sin(h));
    const BRep spheroid = brep_sweep::revolve(
        brep_sweep::face({
            Curve::ellipse(
                c,
                Vector(1, 0, 0),
                along,
                6.0,
                1.5,
                -Tolerance::HALF_PI,
                Tolerance::HALF_PI
            ),
            Curve::line(c + along * 1.5, c - along * 1.5)
        }),
        c,
        along
    );
    const BRep screwed_spheroid = brep_sweep::screw(
        spheroid,
        O,
        Z,
        30.0,
        Tolerance::PI / 3
    );

    MINI_CHECK(brep_check::check(screwed_spheroid).valid());
    MINI_CHECK(screwed_spheroid.is_solid());
    MINI_CHECK(screwed_spheroid.face_count() == 3);
}

/// A ring under two turns at once, from one that stays a torus to ones that cross themselves.
MINI_TEST("BRep Sweep", "Torus Tumbled By Two Turns") {
    const double major = 1.0;
    const double tube = 0.3;
    const double arm = 4.0;
    const double angle = 1.2;
    const Xform stood = Xform::translation(arm, 0, 0) * Xform::rotation_x(Tolerance::HALF_PI);
    const BRep ring = BRep::create_torus(major, tube).transformed(stood);
    const double volume = 4.0 * Tolerance::PI * tube * major * arm * angle +
        Tolerance::TWO_PI * Tolerance::PI * major * tube * tube;
    const double area = 4.0 * Tolerance::PI * major * arm * angle +
        4.0 * Tolerance::PI * Tolerance::PI * major * tube;
    const BRep one = brep_sweep::tumble(
        ring,
        O,
        Z,
        1.0,
        Point(9, 9, 9),
        Vector(1, 2, 3),
        0.0,
        0.0,
        angle
    );

    MINI_CHECK(measures(one, volume, area));
    MINI_CHECK(one.face_count() == 16);
    MINI_CHECK(count(one, Surface::Kind::Torus) == 8);

    const BRep two = brep_sweep::tumble(
        ring,
        O,
        Z,
        0.25,
        Point(0, 0, 5),
        Z,
        0.5,
        -0.8,
        0.8
    );

    MINI_CHECK(measures(two, volume, area));

    const double thin = 0.2;
    const double radius = 2.0;
    const double half = Tolerance::PI / 3.0;
    double swept = 0.0;
    const int n = 2000;

    for (int i = 0; i < n; ++i)
        for (int j = 0; j <= n; ++j) {
            const double theta = Tolerance::TWO_PI * i / n;
            const double t = half * (2.0 * j / n - 1.0);
            double weight = 2.0;

            if (j == 0 || j == n)
                weight = 1.0;
            else if (j % 2 == 1)
                weight = 4.0;

            swept += weight / 3.0 *
                std::sqrt(
                    std::cos(theta) * std::cos(theta) +
                        std::sin(theta) * std::sin(theta) * std::cos(t) * std::cos(t)
                );
        }

    swept *= major * radius * (Tolerance::TWO_PI / n) * (2.0 * half / n);
    const BRep slid = brep_sweep::tumble(
        BRep::create_torus(major, thin).transformed(stood),
        Point(2, 0, 0),
        Z,
        -1.0,
        O,
        Z,
        1.0,
        -half,
        half
    );

    MINI_CHECK(measures(
        slid,
        2.0 * thin * swept + Tolerance::TWO_PI * Tolerance::PI * major * thin * thin,
        2.0 * swept + 4.0 * Tolerance::PI * Tolerance::PI * major * thin
    ));

    const BRep folded = tumbled_ring(
        3,
        2,
        0.16,
        0.375,
        Tolerance::PI / 6,
        Tolerance::PI / 9,
        0.7071,
        Tolerance::HALF_PI
    );

    MINI_CHECK(brep_check::check(folded).valid());
    MINI_CHECK(folded.is_solid());
    MINI_CHECK(folded.face_count() == 17);
    MINI_CHECK(std::abs(folded.volume_exact(1e-9) - 12.2377154547) < 1e-7 * 12.2377154547);
    MINI_CHECK(std::abs(brep_area::area(folded) - 79.6439922584) < 1e-7 * 79.6439922584);

    const BRep lenses = tumbled_ring(
        3,
        2,
        0.5,
        0.25,
        Tolerance::PI / 4,
        0.0,
        std::sqrt(0.5),
        75.0 * Tolerance::TO_RADIANS
    );

    MINI_CHECK(brep_check::check(lenses).valid());
    MINI_CHECK(lenses.is_solid());
    MINI_CHECK(lenses.face_count() == 12);
    MINI_CHECK(std::abs(lenses.volume_exact(1e-9) - 25.2750727387) < 1e-6 * 25.2750727387);
    MINI_CHECK(std::abs(brep_area::area(lenses) - 59.1796086441) < 1e-6 * 59.1796086441);

    const BRep spliced = tumbled_ring(
        2.02,
        1,
        0.08,
        1.01,
        Tolerance::TO_RADIANS,
        89.0 * Tolerance::TO_RADIANS,
        0.0,
        Tolerance::PI
    );

    MINI_CHECK(brep_check::check(spliced).valid());
    MINI_CHECK(spliced.is_solid());
    MINI_CHECK(spliced.shell_count() == 2);
    MINI_CHECK(std::abs(spliced.volume_exact(1e-9) - 13.5124801870) < 1e-6 * 13.5124801870);
    MINI_CHECK(std::abs(brep_area::area(spliced) - 168.9055172428) < 1e-6 * 168.9055172428);

    const BRep full_turn = tumbled_ring(
        3,
        2,
        0.16,
        0.375,
        Tolerance::PI / 6,
        Tolerance::PI / 9,
        0.7071,
        Tolerance::PI
    );

    MINI_CHECK(brep_check::check(full_turn).valid());
    MINI_CHECK(full_turn.is_solid());
    MINI_CHECK(full_turn.shell_count() == 1);
    MINI_CHECK(std::abs(full_turn.volume_exact(1e-7) - 23.6738854158) < 1e-6 * 23.6738854158);
    MINI_CHECK(std::abs(brep_area::area(full_turn) - 149.3881786355) < 1e-6 * 149.3881786355);

    const BRep crossed = tumbled_ring(
        3,
        2,
        0.22,
        0.7,
        Tolerance::PI / 4,
        Tolerance::PI / 9,
        0.7071,
        100.0 * Tolerance::TO_RADIANS
    );

    MINI_CHECK(brep_check::check(crossed).valid());
    MINI_CHECK(crossed.is_solid());
    MINI_CHECK(crossed.shell_count() == 1);
    MINI_CHECK(std::abs(crossed.volume_exact(1e-7) - 16.61099977) < 1e-6 * 16.61099977);
    MINI_CHECK(std::abs(brep_area::area(crossed) - 79.33189610) < 1e-6 * 79.33189610);

    const BRep crossed_rev = tumbled_ring(
        3,
        2,
        0.22,
        0.7,
        Tolerance::PI / 4,
        Tolerance::PI / 9,
        0.7071,
        100.0 * Tolerance::TO_RADIANS,
        1.0
    );

    MINI_CHECK(brep_check::check(crossed_rev).valid());
    MINI_CHECK(crossed_rev.is_solid());
    MINI_CHECK(crossed_rev.shell_count() == 1);
    MINI_CHECK(std::abs(crossed_rev.volume_exact(1e-7) - 13.78984764) < 1e-6 * 13.78984764);
    MINI_CHECK(std::abs(brep_area::area(crossed_rev) - 66.74839014) < 1e-6 * 66.74839014);

    bool rejected = false;

    try {
        brep_sweep::tumble(
            BRep::create_box(1, 1, 1),
            O,
            Z,
            1.0,
            O,
            Z,
            0.0,
            0.0,
            1.0
        );
    } catch (const std::runtime_error&) {
        rejected = true;
    }

    MINI_CHECK(rejected);
}

/// A thin ring tumbled and two near-orthogonal rings enclosing a toroidal void.
MINI_TEST("BRep Sweep", "Tumble Thin Tube And Weyl Void Scaling") {
    const BRep thin = tumbled_ring(
        3,
        2,
        0.015,
        0.25,
        Tolerance::PI / 4,
        0.0,
        std::sqrt(0.5),
        75.0 * Tolerance::TO_RADIANS
    );

    MINI_CHECK(brep_check::check(thin).valid());
    MINI_CHECK(thin.is_solid());
    MINI_CHECK(thin.face_count() == 19);
    MINI_CHECK(std::abs(thin.volume_exact(1e-9) - 0.6963027941) < 1e-6);

    const std::array<double, 2> radii{0.08, 0.16};
    const std::array<double, 2> volumes{13.51248020, 27.02491502};

    for (size_t i = 0; i < radii.size(); ++i) {
        const BRep voided = tumbled_ring(
            2.02,
            1.0,
            radii[i],
            1.01,
            Tolerance::TO_RADIANS,
            89.0 * Tolerance::TO_RADIANS,
            0.0,
            Tolerance::PI
        );

        MINI_CHECK(brep_check::check(voided).valid());
        MINI_CHECK(voided.is_solid());
        MINI_CHECK(voided.shell_count() == 2);
        MINI_CHECK(std::abs(voided.volume_exact(1e-9) - volumes[i]) < 1e-5);
        MINI_CHECK(std::abs(brep_area::area(voided) - 168.90545) < 2e-3);
    }
}
