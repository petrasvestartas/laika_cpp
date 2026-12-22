#include "intersection_sweep.h"
#include "mini_test.h"
#include "tolerance.h"
#include <cmath>

using namespace laika_cpp;
using namespace laika_cpp::intersection_analytic;
using namespace laika_cpp::mini_test;

namespace {

const Point O(0, 0, 0);
const Vector X(1, 0, 0);
const Vector Y(0, 1, 0);
const Vector Z(0, 0, 1);

/// Whether the result has curves of the expected kinds in order and as many points.
bool kinds(const Result& r, std::initializer_list<Curve::Kind> expected, size_t points = 0) {

    if (!r.done || r.coincident || r.curves.size() != expected.size() || r.points.size() != points)
        return false;

    size_t i = 0;

    for (Curve::Kind k : expected)
        if (r.curves[i++].curve.kind() != k)
            return false;

    return true;
}

/// The largest distance of the sections and points from the surface points under their parameters.
double worst(const Surface& a, const Surface& b, const Result& r) {

    double w = 0.0;

    for (const Section& s : r.curves) {
        for (int i = 0; i <= 24; ++i) {
            const std::pair<double, double> domain = s.curve.domain();
            const double t = domain.first + (domain.second - domain.first) * i / 24;
            const Point p = s.curve.point_at(t);
            const Point ua = s.on_a.point_at(t);
            const Point ub = s.on_b.point_at(t);
            const Point on_a = a.point_at(ua[0], ua[1]);
            const Point on_b = b.point_at(ub[0], ub[1]);
            w = std::max({w, on_a.distance(p), on_b.distance(p)});
        }

        w = std::max({w, s.deviation_a, s.deviation_b});
    }

    for (const Hit& h : r.points)
        w = std::max({
            w,
            a.point_at(h.uv_a.first, h.uv_a.second).distance(h.point),
            b.point_at(h.uv_b.first, h.uv_b.second).distance(h.point)
        });

    return w;
}

/// Whether both orders, here and moved rigidly, give the expected kinds within the tolerance.
bool both(
    const Surface& a,
    const Surface& b,
    std::initializer_list<Curve::Kind> expected,
    size_t points = 0,
    double within = 1e-9
) {

    const Xform move = Xform::translation(1.0, -4.0, 2.0) * Xform::rotation_z(0.8) *
        Xform::rotation_x(-0.3);
    const Surface ma = a.transformed(move);
    const Surface mb = b.transformed(move);
    const Result r = surface_surface(a, b, 1e-7);
    const Result s = surface_surface(b, a, 1e-7);
    const Result mr = surface_surface(ma, mb, 1e-7);
    const Result ms = surface_surface(mb, ma, 1e-7);

    return kinds(r, expected, points) && kinds(s, expected, points) &&
        kinds(mr, expected, points) && kinds(ms, expected, points) && worst(a, b, r) < within &&
        worst(b, a, s) < within && worst(ma, mb, mr) < within && worst(mb, ma, ms) < within;
}

/// Whether both orders of two plane curves meet in `count` points, `tangent` of them touching.
bool meets(
    const Curve2d& a,
    const Curve2d& b,
    size_t count,
    size_t tangent = 0
) {

    for (int order = 0; order < 2; ++order) {
        const Curve2d* first = &a;
        const Curve2d* second = &b;

        if (order == 1)
            std::swap(first, second);

        const intersection_sweep::Result2d r = intersection_sweep::curve_curve(
            *first,
            *second,
            1e-7
        );
        size_t touching = 0;

        for (const intersection_sweep::Hit2d& h : r.points) {
            touching += h.tangent;

            double within = 1e-11;

            if (h.tangent)
                within = 1e-6;

            if (first->point_at(h.a).distance(h.point) > within ||
                second->point_at(h.b).distance(h.point) > within)
                return false;
        }

        if (!r.done || r.coincident || r.points.size() != count || touching != tangent)
            return false;
    }

    return true;
}

const Curve2d line = Curve::line(
    Point(-3, 0.5, 0),
    Vector(1, 0.2, 0),
    -5.0,
    5.0
);
const Curve2d circle = Curve::circle(
    Point(1, 0, 0),
    X,
    Y,
    2.0
);
const Curve2d ellipse = Curve::ellipse(
    Point(0, 0.5, 0),
    Vector(1, 1, 0),
    Vector(-1, 1, 0),
    3.0,
    1.0
);
const Curve2d parabola = Curve::parabola(
    Point(-1, -1, 0),
    Y,
    X,
    0.5,
    -3.0,
    3.0
);
const Curve2d hyperbola = Curve::hyperbola(
    Point(-2, 0, 0),
    X,
    Y,
    1.0,
    0.8,
    -2.0,
    2.0
);
const Curve2d freeform(
    NurbsCurve::create(
        false,
        3,
        {Point(-3, -2, 0), Point(-1, 2.5, 0), Point(1, -2.5, 0), Point(3, 2, 0)}
    )
);

const Surface bowl = Surface::revolution(
    O,
    Z,
    Curve::parabola(
        O,
        Z,
        X,
        0.5,
        0.0,
        3.0
    )
);
const Surface funnel = Surface::revolution(
    O,
    Z,
    Curve::line(Point(2, 0, 0), Point(1, 0, 3)),
    1.0,
    5.0
);
const Surface barrel = Surface::revolution(
    O,
    Z,
    Curve(
        NurbsCurve::create(
            false,
            3,
            {Point(1, 0, 0), Point(2.5, 0, 1), Point(1.5, 0, 2), Point(2, 0, 3)}
        )
    )
);
const Surface waist = Surface::revolution(O, Z, Curve::line(Point(1, -2, -2), Point(1, 2, 2)));
const Surface wall = Surface::extrusion(
    Curve::ellipse(
        O,
        X,
        Y,
        3.0,
        2.0
    ),
    Z,
    -2.0,
    4.0
);
const Surface trough = Surface::extrusion(
    Curve::parabola(
        Point(0, -1, 0),
        Y,
        X,
        0.5,
        -2.0,
        2.0
    ),
    Vector(0.3, 0, 1),
    -3.0,
    3.0
);
const Surface sheet = Surface::extrusion(
    Curve::line(Point(-4, 0.5, 0), Point(4, 1.5, 0)),
    Z,
    -2.0,
    4.0
);
const Surface ribbon = Surface::extrusion(
    freeform,
    Z,
    -1.0,
    1.0
);

/// The plane through o with the normal z, 20 wide.
Surface plane(const Point& o, const Vector& z) {

    Vector side = Y.cross(z);

    if (std::abs(z[0]) < 0.9)
        side = X.cross(z);

    return Surface::plane(
        o,
        z,
        side,
        {-10, 10, -10, 10}
    );
}

}

MINI_TEST("Intersection Sweep", "Curve Curve") {
    MINI_CHECK(meets(
        line,
        Curve2d::line(
            0,
            -3,
            1,
            4
        ),
        1
    ));
    MINI_CHECK(meets(line, circle, 2));
    MINI_CHECK(meets(line, ellipse, 2));
    MINI_CHECK(meets(line, parabola, 2));
    MINI_CHECK(meets(line, hyperbola, 1));
    MINI_CHECK(meets(circle, ellipse, 2));
    MINI_CHECK(meets(
        circle,
        Curve::ellipse(
            Point(1, 0.2, 0),
            Vector(1, 1, 0),
            Vector(-1, 1, 0),
            3.0,
            1.0
        ),
        4
    ));
    MINI_CHECK(meets(circle, parabola, 2));
    MINI_CHECK(meets(ellipse, parabola, 2));
    MINI_CHECK(meets(ellipse, hyperbola, 2));
    MINI_CHECK(meets(parabola, hyperbola, 2));
    MINI_CHECK(meets(
        circle,
        hyperbola,
        3,
        1
    ));
    MINI_CHECK(meets(
        circle,
        Curve::circle(
            Point(6, 0, 0),
            X,
            Y,
            1.0
        ),
        0
    ));
    MINI_CHECK(meets(
        line,
        Curve::line(
            Point(0, 3, 0),
            Vector(1, 0.2, 0),
            0.0,
            1.0
        ),
        0
    ));
    MINI_CHECK(meets(
        Curve::line(
            Point(3, -4, 0),
            Y,
            0.0,
            1.0
        ),
        circle,
        1,
        1
    ));
    MINI_CHECK(meets(
        Curve::line(
            Point(-5, -1, 0),
            X,
            0.0,
            1.0
        ),
        parabola,
        1,
        1
    ));
    MINI_CHECK(meets(
        circle,
        Curve::circle(
            Point(4, 0, 0),
            Y,
            X,
            1.0
        ),
        1,
        1
    ));
    MINI_CHECK(meets(
        circle,
        Curve::circle(
            Point(2, 0, 0),
            X,
            Y,
            1.0
        ),
        1,
        1
    ));
    MINI_CHECK(meets(
        circle,
        Curve::ellipse(
            Point(1, 0, 0),
            Y,
            X,
            2.0,
            1.0
        ),
        2,
        2
    ));

    const intersection_sweep::Result2d same = intersection_sweep::curve_curve(
        circle,
        Curve::circle(
            Point(1, 0, 0),
            Y,
            X,
            2.0,
            1.0,
            2.0
        ),
        1e-7
    );

    MINI_CHECK(same.done);
    MINI_CHECK(same.coincident);
    MINI_CHECK(same.points.empty());
    MINI_CHECK(meets(
        freeform,
        Curve::line(
            Point(-9, 0, 0),
            X,
            0.0,
            1.0
        ),
        3
    ));
    MINI_CHECK(meets(freeform, circle, 2));
    MINI_CHECK(meets(freeform, parabola, 2));
    MINI_CHECK(meets(freeform, Curve2d(freeform.transformed(Xform::scale_xyz(-1.0, 1.0, 1.0))), 3));

    const intersection_sweep::Result2d around = intersection_sweep::curve_curve(
        Curve::line(
            Point(0, 0, 0),
            X,
            0.0,
            1.0
        ),
        Curve::circle(
            O,
            X,
            Y,
            1.0,
            3.0,
            4.0
        ),
        1e-7
    );

    MINI_CHECK(around.points.size() == 2);
    MINI_CHECK(around.points[0].b >= 3.0);
    MINI_CHECK(around.points[1].b < 3.0 + Tolerance::TWO_PI);
    MINI_CHECK(std::abs(std::abs(around.points[0].a) - 1.0) < 1e-12);
}

/// Across the axis every profile point gives a circle, through the axis the profile itself.
MINI_TEST("Intersection Sweep", "Revolution Plane") {
    const Result ring = surface_surface(bowl, plane(Point(0, 0, 2), Z), 1e-7);

    MINI_CHECK(kinds(ring, {Curve::Kind::Circle}));
    MINI_CHECK(std::abs(ring.curves[0].curve.radius() - 2.0) < 1e-12);
    MINI_CHECK(ring.curves[0].on_a.kind() == Curve::Kind::Line);
    MINI_CHECK(ring.curves[0].on_b.kind() == Curve::Kind::Circle);
    MINI_CHECK(both(bowl, plane(Point(0, 0, 2), Z), {Curve::Kind::Circle}));
    MINI_CHECK(both(funnel, plane(Point(3, 1, 1.5), Z * -1.0), {Curve::Kind::Circle}));
    MINI_CHECK(both(barrel, plane(Point(0, 0, 1.2), Z), {Curve::Kind::Circle}));
    MINI_CHECK(both(bowl, plane(Point(0, 0, -1), Z), {}));
    MINI_CHECK(both(
        bowl,
        plane(O, Z),
        {},
        1
    ));

    const Result vertex = surface_surface(bowl, plane(O, Z), 1e-7);

    MINI_CHECK(vertex.points[0].tangent);
    MINI_CHECK(vertex.points[0].point.distance(O) < 1e-9);

    const Result neck = surface_surface(plane(O, Z), waist, 1e-7);

    MINI_CHECK(kinds(neck, {Curve::Kind::Circle}));
    MINI_CHECK(std::abs(neck.curves[0].curve.radius() - 1.0) < 1e-12);
    MINI_CHECK(neck.curves[0].on_b.kind() == Curve::Kind::Line);
    MINI_CHECK(both(waist, plane(Point(0, 0, 1), Z), {Curve::Kind::Circle}));

    const Result halves = surface_surface(bowl, plane(O, Vector(1, 2, 0)), 1e-7);

    MINI_CHECK(kinds(halves, {Curve::Kind::Parabola, Curve::Kind::Parabola}));
    MINI_CHECK(halves.curves[0].on_a.kind() == Curve::Kind::Line);
    MINI_CHECK(halves.curves[0].on_b.kind() == Curve::Kind::Parabola);
    MINI_CHECK(halves.curves[0].curve.domain() == bowl.domain(1));
    MINI_CHECK(
        both(bowl, plane(O, Vector(1, 2, 0)), {Curve::Kind::Parabola, Curve::Kind::Parabola})
    );
    MINI_CHECK(both(funnel, plane(Point(0, 0, 5), Y), {Curve::Kind::Line, Curve::Kind::Line}));
    MINI_CHECK(both(barrel, plane(O, X), {Curve::Kind::Nurbs, Curve::Kind::Nurbs}));

    const Surface ball = Surface::revolution(
        O,
        Z,
        Curve::circle(
            O,
            X,
            Z,
            2.0
        )
    );

    MINI_CHECK(both(ball, plane(O, Y), {Curve::Kind::Circle}));
    MINI_CHECK(both(
        Surface::revolution(
            O,
            Z,
            Curve::circle(
                O,
                X,
                Z,
                2.0,
                -0.5 * Tolerance::PI,
                0.5 * Tolerance::PI
            )
        ),
        plane(O, Y),
        {Curve::Kind::Circle, Curve::Kind::Circle}
    ));
    MINI_CHECK(!surface_surface(bowl, plane(Point(0, 0, 2), Vector(0.2, 0, 1)), 1e-7).done);
    MINI_CHECK(!surface_surface(waist, plane(O, X), 1e-7).done);
}

/// Surfaces about one axis meet in circles, and touch where the profiles touch.
MINI_TEST("Intersection Sweep", "Revolution Coaxial") {
    const Surface cylinder = Surface::cylinder(
        Point(0, 0, 7),
        Z * -1.0,
        Y,
        1.5,
        {0, Tolerance::TWO_PI, -10, 10}
    );
    const Surface cone = Surface::cone(
        Point(0, 0, 1),
        Z,
        X,
        1.0,
        0.3,
        {0, Tolerance::TWO_PI, -10, 10}
    );
    const Surface sphere = Surface::sphere(
        Point(0, 0, 1),
        Z,
        X,
        2.0
    );
    const Surface tilted = Surface::sphere(
        Point(0, 0, 1),
        Vector(1, 2, 2),
        X,
        2.0
    );
    const Surface torus = Surface::torus(
        Point(0, 0, 2),
        Z,
        X,
        2.0,
        0.5
    );
    const Result ring = surface_surface(bowl, cylinder, 1e-7);

    MINI_CHECK(kinds(ring, {Curve::Kind::Circle}));
    MINI_CHECK(std::abs(ring.curves[0].curve.origin()[2] - 1.125) < 1e-12);
    MINI_CHECK(ring.curves[0].on_a.kind() == Curve::Kind::Line);
    MINI_CHECK(ring.curves[0].on_b.kind() == Curve::Kind::Line);
    MINI_CHECK(both(bowl, cylinder, {Curve::Kind::Circle}));
    MINI_CHECK(both(bowl, cone, {Curve::Kind::Circle, Curve::Kind::Circle}));
    MINI_CHECK(both(bowl, sphere, {Curve::Kind::Circle}));
    MINI_CHECK(both(bowl, torus, {Curve::Kind::Circle, Curve::Kind::Circle}));
    MINI_CHECK(both(funnel, sphere, {Curve::Kind::Circle, Curve::Kind::Circle}));
    MINI_CHECK(both(barrel, cylinder, {Curve::Kind::Circle}));
    MINI_CHECK(both(barrel, funnel, {Curve::Kind::Circle}));
    MINI_CHECK(both(funnel, cylinder, {Curve::Kind::Circle, Curve::Kind::Circle}));
    MINI_CHECK(both(bowl, funnel, {Curve::Kind::Circle, Curve::Kind::Circle}));

    const Result fitted = surface_surface(bowl, tilted, 1e-7);

    MINI_CHECK(kinds(fitted, {Curve::Kind::Circle}));
    MINI_CHECK(fitted.curves[0].on_b.kind() == Curve::Kind::Nurbs);
    MINI_CHECK(fitted.curves[0].deviation_b < 1e-8);
    MINI_CHECK(worst(bowl, tilted, fitted) < 1e-8);

    const Result inside = surface_surface(
        bowl,
        Surface::sphere(
            Point(0, 0, 3),
            Z,
            X,
            std::sqrt(5.0)
        ),
        1e-7
    );

    MINI_CHECK(kinds(inside, {Curve::Kind::Circle}));
    MINI_CHECK(inside.curves[0].tangent);
    MINI_CHECK(std::abs(inside.curves[0].curve.radius() - 2.0) < 1e-6);
    MINI_CHECK(!surface_surface(bowl, cylinder, 1e-7).curves[0].tangent);

    const Surface beside = Surface::cylinder(
        Point(1, 0, 0),
        Z,
        X,
        1.5
    );

    MINI_CHECK(!surface_surface(bowl, beside, 1e-7).done);
    MINI_CHECK(!surface_surface(bowl, wall, 1e-7).done);

    const Result one = surface_surface(
        Surface::revolution(O, Z, Curve::line(Point(1.5, 0, -1), Point(1.5, 0, 4))),
        cylinder,
        1e-7
    );

    MINI_CHECK(one.done);
    MINI_CHECK(one.coincident == 1);
    MINI_CHECK(one.curves.empty());
}

/// Across the direction a plane cuts an image of the profile, along it lines.
MINI_TEST("Intersection Sweep", "Extrusion Plane") {
    const Result level = surface_surface(wall, plane(Point(0, 0, 1), Z), 1e-7);

    MINI_CHECK(kinds(level, {Curve::Kind::Ellipse}));
    MINI_CHECK(level.curves[0].on_a.kind() == Curve::Kind::Line);
    MINI_CHECK(level.curves[0].on_b.kind() == Curve::Kind::Ellipse);
    MINI_CHECK(level.curves[0].curve.is_closed());

    const Result tilted = surface_surface(wall, plane(Point(0, 0, 1), Vector(0.2, 0.1, 1)), 1e-7);

    MINI_CHECK(kinds(tilted, {Curve::Kind::Ellipse}));
    MINI_CHECK(tilted.curves[0].on_a.kind() == Curve::Kind::Nurbs);
    MINI_CHECK(tilted.curves[0].on_b.kind() == Curve::Kind::Ellipse);
    MINI_CHECK(tilted.curves[0].deviation_a < 1e-8);
    MINI_CHECK(both(wall, plane(Point(0, 0, 1), Z), {Curve::Kind::Ellipse}));
    MINI_CHECK(both(
        wall,
        plane(Point(0, 0, 1), Vector(0.2, 0.1, 1)),
        {Curve::Kind::Ellipse},
        0,
        1e-8
    ));

    const Result arc = surface_surface(trough, plane(Point(0, 0, 1), Vector(0.1, 0.3, 1)), 1e-7);

    MINI_CHECK(kinds(arc, {Curve::Kind::Parabola}));
    MINI_CHECK(arc.curves[0].on_a.kind() == Curve::Kind::Nurbs);
    MINI_CHECK(arc.curves[0].on_a.nurbs().cv_count() == 3);
    MINI_CHECK(arc.curves[0].deviation_a < 1e-12);
    MINI_CHECK(arc.curves[0].on_b.kind() == Curve::Kind::Parabola);
    MINI_CHECK(both(trough, plane(Point(0, 0, 1), Vector(0.1, 0.3, 1)), {Curve::Kind::Parabola}));
    MINI_CHECK(both(sheet, plane(Point(0, 0, 1), Vector(0.1, 0.3, 1)), {Curve::Kind::Line}));
    MINI_CHECK(both(
        ribbon,
        plane(O, Vector(0.1, 0.3, 1)),
        {Curve::Kind::Nurbs},
        0,
        1e-8
    ));
    MINI_CHECK(both(
        Surface::extrusion(
            Curve::circle(
                O,
                X,
                Y,
                2.0
            ),
            Vector(0.3, 0, 1)
        ),
        plane(O, Z),
        {Curve::Kind::Circle}
    ));
    MINI_CHECK(both(
        Surface::extrusion(hyperbola, Z),
        plane(O, Vector(0.3, 0, 1)),
        {Curve::Kind::Hyperbola},
        0,
        1e-8
    ));

    const Result lines = surface_surface(wall, plane(Point(1, 0, 0), X), 1e-7);

    MINI_CHECK(kinds(lines, {Curve::Kind::Line, Curve::Kind::Line}));
    MINI_CHECK(lines.curves[0].on_a.kind() == Curve::Kind::Line);
    MINI_CHECK(lines.curves[0].on_b.kind() == Curve::Kind::Line);
    MINI_CHECK(lines.curves[0].curve.domain() == wall.domain(1));
    MINI_CHECK(both(wall, plane(Point(1, 0, 0), X), {Curve::Kind::Line, Curve::Kind::Line}));
    MINI_CHECK(both(trough, plane(Point(0, 0.5, 0), Y), {Curve::Kind::Line, Curve::Kind::Line}));
    MINI_CHECK(
        both(ribbon, plane(O, Y), {Curve::Kind::Line, Curve::Kind::Line, Curve::Kind::Line})
    );

    const Result touch = surface_surface(wall, plane(Point(3, 0, 0), X), 1e-7);

    MINI_CHECK(kinds(touch, {Curve::Kind::Line}));
    MINI_CHECK(touch.curves[0].tangent);
    MINI_CHECK(both(wall, plane(Point(3.5, 0, 0), X), {}));
}

MINI_TEST("Intersection Sweep", "Extrusion Parallel") {
    const Surface cylinder = Surface::cylinder(
        Point(2, 0, 9),
        Z * -1.0,
        Y,
        2.0,
        {0, Tolerance::TWO_PI, 0, 10}
    );
    const Result lines = surface_surface(wall, cylinder, 1e-7);

    MINI_CHECK(kinds(lines, {Curve::Kind::Line, Curve::Kind::Line}));
    MINI_CHECK(lines.curves[0].on_a.kind() == Curve::Kind::Line);
    MINI_CHECK(lines.curves[0].on_b.kind() == Curve::Kind::Line);
    MINI_CHECK(!lines.curves[0].tangent);
    MINI_CHECK(both(wall, cylinder, {Curve::Kind::Line, Curve::Kind::Line}));
    MINI_CHECK(both(
        wall,
        Surface::cylinder(
            Point(0, 0, 0),
            Z,
            X,
            2.5,
            {0, Tolerance::TWO_PI, -1, 1}
        ),
        {Curve::Kind::Line, Curve::Kind::Line, Curve::Kind::Line, Curve::Kind::Line}
    ));
    MINI_CHECK(both(wall, sheet, {Curve::Kind::Line, Curve::Kind::Line}));
    MINI_CHECK(both(sheet, ribbon, {Curve::Kind::Line}));
    MINI_CHECK(both(wall, ribbon, {Curve::Kind::Line, Curve::Kind::Line}));
    MINI_CHECK(both(
        trough,
        Surface::extrusion(
            Curve::circle(
                Point(0, -0.5, 0),
                X,
                Y,
                1.0
            ),
            Vector(-0.3, 0, -1),
            -3.0,
            3.0
        ),
        {Curve::Kind::Line, Curve::Kind::Line}
    ));

    const Result touch = surface_surface(
        wall,
        Surface::cylinder(
            Point(4, 0, 0),
            Z,
            X,
            1.0
        ),
        1e-7
    );

    MINI_CHECK(kinds(touch, {Curve::Kind::Line}));
    MINI_CHECK(touch.curves[0].tangent);

    const Surface leaning = Surface::cylinder(
        O,
        Vector(0.1, 0, 1),
        X,
        1.0
    );

    MINI_CHECK(!surface_surface(wall, leaning, 1e-7).done);
    MINI_CHECK(!surface_surface(wall, trough, 1e-7).done);

    const Surface ball = Surface::sphere(
        O,
        Z,
        X,
        2.5
    );

    MINI_CHECK(!surface_surface(wall, ball, 1e-7).done);

    const Result one = surface_surface(
        Surface::extrusion(
            Curve::circle(
                Point(2, 0, 0),
                X,
                Y,
                2.0
            ),
            Z
        ),
        cylinder,
        1e-7
    );

    MINI_CHECK(one.done);
    MINI_CHECK(one.coincident == 1);
    MINI_CHECK(one.curves.empty());
}
