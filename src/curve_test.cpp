#include "curve.h"
#include "mini_test.h"
#include "primitives.h"
#include "tolerance.h"
#include <array>
#include <cmath>

using namespace laika_cpp::mini_test;

namespace laika_cpp {

namespace {

const Point O(3.0, -2.0, 5.0);
const Vector X(2.0, -1.0, 0.0);
const Vector Y(1.0, 2.0, 2.0);

/// The point of a curve as a vector.
Vector position(const Curve& c, double t) {
    const Point p = c.point_at(t);

    return Vector(p[0], p[1], p[2]);
}

/// Lines, circles and ellipses in a tilted frame, whole and cut.
std::vector<Curve> analytic_curves() {
    return {
        Curve::line(
            O,
            Y,
            -2.0,
            7.0
        ),
        Curve::line(O, O + X),
        Curve::circle(
            O,
            X,
            Y,
            2.5
        ),
        Curve::circle(
            O,
            X,
            Y,
            2.5,
            5.0,
            8.5
        ),
        Curve::ellipse(
            O,
            X,
            Y,
            4.0,
            1.5
        ),
        Curve::ellipse(
            O,
            X,
            Y,
            4.0,
            1.5,
            -1.0,
            0.4
        )
    };
}

}

MINI_TEST("Curve", "Nurbs") {
    for (const Curve& c : analytic_curves()) {
        const NurbsCurve& n = c.nurbs();

        MINI_CHECK(c.is_valid());
        MINI_CHECK(n.is_valid());
        MINI_CHECK(n.domain() == c.domain());
        MINI_CHECK(&c.nurbs() == &n);

        const std::pair<double, double> domain_t = c.domain();
        const double t0 = domain_t.first;
        const double t1 = domain_t.second;
        double worst = 0.0;

        for (int i = 0; i <= 64; ++i) {
            const Point p = n.point_at(t0 + (t1 - t0) * i / 64);
            worst = std::max(worst, c.closest_point(p).distance(p));
        }

        MINI_CHECK(worst <= 1e-12 * 10.0);
        MINI_CHECK(n.point_at(t0).distance(c.point_at(t0)) <= 1e-12 * 10.0);
        MINI_CHECK(n.point_at(t1).distance(c.point_at(t1)) <= 1e-12 * 10.0);

        if (c.kind() == Curve::Kind::Line)
            MINI_CHECK(
                n.point_at(0.3 * t0 + 0.7 * t1).distance(c.point_at(0.3 * t0 + 0.7 * t1)) <=
                    1e-12 * 10.0
            );

        MINI_CHECK(c.is_closed() == (c.kind() != Curve::Kind::Line && t1 - t0 > 6.0));
        MINI_CHECK(std::abs(c.aabb().hx - AABB::from_nurbscurve(n, 0.0, true).hx) < 1e-12);
    }
}

MINI_TEST("Curve", "Evaluate") {
    for (const Curve& c : analytic_curves()) {
        const double t = 0.5 * (c.domain().first + c.domain().second) + 0.1;
        const double h = 1e-4;
        const std::vector<Vector> d = c.evaluate(t, 2);

        MINI_CHECK(d.size() == 3);
        MINI_CHECK(c.evaluate(t, 1).size() == 2);
        MINI_CHECK(c.evaluate(t).size() == 1);

        const Vector before = position(c, t - h);
        const Vector here = position(c, t);
        const Vector after = position(c, t + h);

        MINI_CHECK(((after - before) * (0.5 / h) - d[1]).magnitude() < 1e-6);
        MINI_CHECK(((after + before - here * 2.0) * (1.0 / (h * h)) - d[2]).magnitude() < 1e-5);
        MINI_CHECK((c.tangent_at(t) * d[1].magnitude() - d[1]).magnitude() < 1e-12);
        MINI_CHECK(c.kind() != Curve::Kind::Line || std::abs(d[1].magnitude() - 1.0) < 1e-15);
    }
}

MINI_TEST("Curve", "Bare Coordinates") {
    const Curve ellipse = Curve::ellipse(
        O,
        X,
        Y,
        4.0,
        1.5
    );
    std::vector<Curve> all = analytic_curves();
    all.insert(
        all.end(),
        {
            Curve::parabola(
                O,
                X,
                Y,
                0.6,
                -1.0,
                2.0
            ),
            Curve::hyperbola(
                O,
                X,
                Y,
                2.0,
                1.5,
                -1.0,
                1.0
            ),
            Curve(ellipse.nurbs())
        }
    );

    for (const Curve& c : all)
        for (double f : {0.0, 0.3, 0.8, 1.0}) {
            const double t = c.domain().first + f * (c.domain().second - c.domain().first);
            const std::vector<Vector> d = c.evaluate(t, 2);
            std::array<xyz, 3> bare;
            c.jet(t, 2, bare);

            MINI_CHECK((c.point(t) - xyz(c.point_at(t))).length() == 0.0);

            for (int k = 0; k < 3; ++k)
                MINI_CHECK((bare[k] - xyz(d[k])).length() <= 1e-12 * (1.0 + d[k].magnitude()));
        }

    for (double t : {-20.0, -Tolerance::TWO_PI, -1e-18, 0.0, 3.0, Tolerance::TWO_PI, 20.0}) {
        const double moved = Curve::wrapped(t, 0.0, Tolerance::TWO_PI);

        MINI_CHECK(moved >= 0.0);
        MINI_CHECK(moved < Tolerance::TWO_PI);
        MINI_CHECK(std::abs(std::remainder(moved - t, Tolerance::TWO_PI)) < 1e-14);
    }
}

MINI_TEST("Curve", "Closest Parameter") {
    for (const Curve& c : analytic_curves()) {
        const std::pair<double, double> domain_t = c.domain();
        const double t0 = domain_t.first;
        const double t1 = domain_t.second;
        Vector normal;

        if (c.kind() == Curve::Kind::Line)
            normal = c.x().cross(Vector(0.3, 0.1, 1.0));
        else
            normal = c.z();

        for (int i = 1; i < 16; ++i) {
            const double t = t0 + (t1 - t0) * i / 16.3;

            MINI_CHECK(std::abs(c.closest_parameter(c.point_at(t)) - t) < 1e-12);
            MINI_CHECK(std::abs(c.closest_parameter(c.point_at(t) + normal * 0.5) - t) < 1e-12);
        }

        if (c.kind() == Curve::Kind::Line)
            continue;

        const double t = t0 + 0.37 * (t1 - t0);
        const Vector out = c.evaluate(t, 1)[1].cross(c.z());

        MINI_CHECK(
            std::abs(c.closest_parameter(c.point_at(t) + out * (0.2 / out.magnitude())) - t) < 1e-12
        );
    }
}

/// Inside the evolute a point has four feet, of which the nearest is taken.
MINI_TEST("Curve", "Closest Parameter Near An Ellipse's Centre") {
    const Curve c = Curve::ellipse(
        O,
        X,
        Y,
        4.0,
        1.5
    );
    const Vector x = c.x();
    const Vector y = c.y();

    const std::vector<std::pair<double, double>> inside = {
        {0.0, 0.0},
        {0.3, 0.1},
        {-0.5, 0.05},
        {1.0, -0.2},
        {-2.0, 0.4},
        {3.9, 0.0},
        {0.0, 1.4},
        {1e-9, -1e-9}
    };

    for (const std::pair<double, double>& uv : inside) {
        const Point p = O + x * uv.first + y * uv.second;
        const double found = c.closest_point(p).distance(p);
        double least = 1e300;

        for (int i = 0; i < 20000; ++i)
            least = std::min(least, c.point_at(Tolerance::TWO_PI * i / 20000).distance(p));

        MINI_CHECK(found <= least + 1e-12);
        MINI_CHECK(found >= least - 1e-6);
    }
}

MINI_TEST("Curve", "Period") {
    for (const Curve& c : analytic_curves()) {
        const bool round = c.kind() != Curve::Kind::Line;

        double period = 0.0;

        if (round)
            period = Tolerance::TWO_PI;

        MINI_CHECK(c.period() == period);
        MINI_CHECK(c.point_at(0.7 + c.period()).distance(c.point_at(0.7)) < 1e-12 * 10.0);

        const double start = c.domain().first;
        const double t = c.closest_parameter(c.point_at(start - 0.25));

        MINI_CHECK(std::abs(t - (start - 0.25 + c.period())) < 1e-12);
    }

    MINI_CHECK(Curve::wrapped(7.0, 0.0, Tolerance::TWO_PI) == 7.0 - Tolerance::TWO_PI);
    MINI_CHECK(Curve::wrapped(-1.0, 5.0, Tolerance::TWO_PI) == -1.0 + Tolerance::TWO_PI);
    MINI_CHECK(Curve::wrapped(5.0, 5.0, Tolerance::TWO_PI) == 5.0);
    MINI_CHECK(Curve::wrapped(7.0, 0.0, 0.0) == 7.0);
    MINI_CHECK(Curve::wrapped(5.0 - 1e-17, 5.0, Tolerance::TWO_PI) >= 5.0);
    MINI_CHECK(
        Curve::wrapped(5.0 + Tolerance::TWO_PI, 5.0, Tolerance::TWO_PI) < 5.0 + Tolerance::TWO_PI
    );
}

/// A curve cut a few ulps past a knot can be cut again up to its own end.
MINI_TEST("Curve", "Domain Snapped To A Knot Trims Again") {
    Curve c(
        NurbsCurve::create(
            false,
            3,
            {
                Point(0, 0, 0),
                Point(1, 2, 0),
                Point(2, -1, 0),
                Point(3, 1, 0),
                Point(4, 0, 0),
                Point(5, 2, 0)
            }
        )
    );
    const std::vector<double>& knots = c.nurbs().m_nurbsknot;
    const double knot = knots[knots.size() / 2];
    const double past = knot + 3.0 * std::numeric_limits<double>::epsilon() * c.domain().second;

    MINI_CHECK(past > knot);
    MINI_CHECK(c.set_domain(c.domain().first, past));
    MINI_CHECK(c.domain().second == c.nurbs().domain().second);

    Curve piece = c;
    const double t = 0.5 * (c.domain().first + c.domain().second);

    MINI_CHECK(piece.set_domain(t, c.domain().second));
    MINI_CHECK(piece.nurbs().point_at_end().distance(c.point_at(c.domain().second)) < 1e-12);
}

MINI_TEST("Curve", "Transform") {
    const Xform rigid = Xform::translation(1.0, -4.0, 2.0) * Xform::rotation_z(0.8) *
        Xform::rotation_x(-0.3);
    const Xform mirror = Xform::scale_xyz(1.0, -1.0, 1.0);
    const Xform stretch = Xform::scale_xyz(1.0, 2.0, 1.0);

    for (const Curve& c : analytic_curves()) {
        const double t = 0.5 * (c.domain().first + c.domain().second);

        for (const Xform& x : {rigid, mirror}) {
            const Curve moved = c.transformed(x);

            MINI_CHECK(moved.kind() == c.kind());
            MINI_CHECK(moved.point_at(t).distance(x.transform_point(c.point_at(t))) < 1e-12 * 10.0);
            MINI_CHECK(
                moved.nurbs()
                    .point_at(moved.domain().first)
                    .distance(x.transform_point(c.point_at(c.domain().first))) < 1e-12 * 10.0
            );
        }

        const Curve stretched = c.transformed(stretch);
        Curve::Kind kind = Curve::Kind::Nurbs;

        if (c.kind() == Curve::Kind::Line)
            kind = Curve::Kind::Line;

        MINI_CHECK(stretched.kind() == kind);
        MINI_CHECK(
            stretched.point_at(stretched.domain().second)
                .distance(stretch.transform_point(c.point_at(c.domain().second))) < 1e-12 * 10.0
        );

        Curve back = c;
        back.reverse();

        MINI_CHECK(back.point_at(-t).distance(c.point_at(t)) < 1e-12 * 10.0);
        MINI_CHECK(back.tangent_at(-t).dot(c.tangent_at(t)) < -1.0 + 1e-12);
        MINI_CHECK(back.domain().first == -c.domain().second);
        MINI_CHECK(back.domain().second == -c.domain().first);
        MINI_CHECK(back.nurbs().point_at_start().distance(c.nurbs().point_at_end()) < 1e-12 * 10.0);

        Curve part = c;

        MINI_CHECK(part.set_domain(t, c.domain().second));
        MINI_CHECK(part.nurbs().point_at_start().distance(c.point_at(t)) < 1e-12 * 10.0);
        MINI_CHECK(!part.set_domain(1.0, 1.0));
    }
}

MINI_TEST("Curve", "Recognized") {
    const Curve circle = Curve::recognized(
        Primitives::circle(
            1,
            2,
            3,
            2.0
        )
    );

    MINI_CHECK(circle.kind() == Curve::Kind::Circle);
    MINI_CHECK(std::abs(circle.radius() - 2.0) < 1e-12);
    MINI_CHECK(circle.origin().distance(Point(1, 2, 3)) < 1e-12);
    MINI_CHECK(circle.z().dot(Vector(0, 0, 1)) > 1.0 - 1e-12);
    MINI_CHECK(
        std::abs(circle.domain().second - circle.domain().first - Tolerance::TWO_PI) < 1e-12
    );

    const Curve ellipse = Curve::recognized(
        Primitives::ellipse(
            1,
            2,
            3,
            2.0,
            5.0
        )
    );

    MINI_CHECK(ellipse.kind() == Curve::Kind::Ellipse);
    MINI_CHECK(std::abs(ellipse.radius() - 5.0) < 1e-9);
    MINI_CHECK(std::abs(ellipse.minor() - 2.0) < 1e-9);
    MINI_CHECK(std::abs(ellipse.x().dot(Vector(0, 1, 0))) > 1.0 - 1e-9);
    MINI_CHECK(
        Curve::recognized(NurbsCurve::create(false, 1, {Point(0, 0, 0), Point(1, 2, 3)})).kind() ==
            Curve::Kind::Line
    );
    MINI_CHECK(
        Curve::recognized(
            NurbsCurve::create(
                false,
                3,
                {Point(0, 0, 0), Point(1, 2, 0), Point(2, -1, 0), Point(3, 0, 1)}
            )
        )
            .kind() == Curve::Kind::Nurbs
    );

    for (const Curve& c : analytic_curves()) {
        const Curve again = Curve::recognized(c.nurbs());

        MINI_CHECK(again.kind() == c.kind());
        MINI_CHECK(
            std::abs(
                (again.domain().second - again.domain().first) -
                    (c.domain().second - c.domain().first)
            ) < 1e-8
        );

        for (double f : {0.0, 0.3, 1.0}) {
            const double a = again.domain().first +
                f * (again.domain().second - again.domain().first);
            const double b = c.domain().first + f * (c.domain().second - c.domain().first);

            MINI_CHECK(again.point_at(a).distance(c.point_at(b)) < 1e-8);
        }
    }
}

MINI_TEST("Curve", "Json") {
    std::vector<Curve> all = analytic_curves();
    all.push_back(Curve(
        Primitives::circle(
            0,
            0,
            0,
            1
        )
    ));

    for (const Curve& c : all) {
        const Curve loaded = Curve::jsonload(nlohmann::json::parse(c.jsondump().dump()));

        MINI_CHECK(loaded.kind() == c.kind());
        MINI_CHECK(loaded.domain() == c.domain());
        MINI_CHECK(
            loaded.point_at(c.domain().second).distance(c.point_at(c.domain().second)) < 1e-12
        );
    }

    MINI_CHECK(!Curve().is_valid());
    MINI_CHECK(!Curve::jsonload(Curve().jsondump()).is_valid());
}

MINI_TEST("Curve2d", "Line And Arc") {
    const Curve2d line = Curve2d::line(
        5.0,
        1.0,
        8.0,
        2.0
    );

    MINI_CHECK(line.kind() == Curve::Kind::Line);
    MINI_CHECK(line.point_at(0.0).distance(Point(5, 1, 0)) < 1e-15);
    MINI_CHECK(line.point_at(line.domain().second).distance(Point(8, 2, 0)) < 1e-15);

    const Curve2d back = line.shifted(-Tolerance::TWO_PI, 0.0);

    MINI_CHECK(back.kind() == Curve::Kind::Line);
    MINI_CHECK(std::abs(back.domain().second - line.domain().second) < 1e-15);
    MINI_CHECK(std::abs(back.point_at(0.0)[0] - (5.0 - Tolerance::TWO_PI)) < 1e-15);
    MINI_CHECK(back.point_at(0.0)[1] == 1.0);

    const Curve2d arc = Curve::circle(
        Point(1, 2, 0),
        Vector(1, 0, 0),
        Vector(0, -1, 0),
        3.0,
        0.0,
        Tolerance::PI
    );

    MINI_CHECK(arc.kind() == Curve::Kind::Circle);
    MINI_CHECK(arc.point_at(Tolerance::HALF_PI).distance(Point(1, -1, 0)) < 1e-15);
    MINI_CHECK(arc.z()[2] == -1.0);
    MINI_CHECK(arc.nurbs().is_valid());
    MINI_CHECK(arc.nurbs().point_at(Tolerance::PI).distance(Point(-2, 2, 0)) < 1e-12);

    const Curve2d freeform(NurbsCurve::create(false, 1, {Point(0, 0, 0), Point(1, 1, 0)}));

    MINI_CHECK(freeform.kind() == Curve::Kind::Nurbs);
    MINI_CHECK(
        freeform.shifted(1.0, 0.0).point_at(freeform.domain().first).distance(Point(1, 0, 0)) <
            1e-15
    );
}

namespace {

/// Two parabolas and two hyperbolas in a tilted frame.
std::vector<Curve> open_conics() {
    return {
        Curve::parabola(
            O,
            X,
            Y,
            1.5,
            -2.0,
            3.0
        ),
        Curve::parabola(
            O,
            X,
            Y,
            0.4,
            1.0,
            2.5
        ),
        Curve::hyperbola(
            O,
            X,
            Y,
            2.0,
            1.2,
            -1.0,
            1.5
        ),
        Curve::hyperbola(
            O,
            X,
            Y,
            0.7,
            3.0,
            0.5,
            4.2
        )
    };
}

}

MINI_TEST("Curve", "Parabola And Hyperbola") {
    for (const Curve& c : open_conics()) {
        const bool parabola = c.kind() == Curve::Kind::Parabola;
        const std::pair<double, double> domain_t = c.domain();
        const double t0 = domain_t.first;
        const double t1 = domain_t.second;
        const NurbsCurve& n = c.nurbs();

        MINI_CHECK(c.is_valid());
        MINI_CHECK(n.is_valid());
        MINI_CHECK(n.domain() == c.domain());
        MINI_CHECK(&c.nurbs() == &n);
        MINI_CHECK(c.period() == 0.0);
        MINI_CHECK(!c.is_closed());
        MINI_CHECK(n.degree() == 2);
        MINI_CHECK(n.is_rational() == !parabola);

        double size = 0.0;
        double worst = 0.0;
        double same = 0.0;
        double implicit = 0.0;

        for (int i = 0; i <= 64; ++i)
            size = std::max(size, c.point_at(t0 + (t1 - t0) * i / 64).distance(O));

        for (int i = 0; i <= 64; ++i) {
            const double t = t0 + (t1 - t0) * i / 64;
            const Point p = n.point_at(t);
            worst = std::max(worst, c.closest_point(p).distance(p));
            same = std::max(same, p.distance(c.point_at(t)));
            const double a = (p - O).dot(c.x());
            const double b = (p - O).dot(c.y());
            double off = 0.0;

            if (parabola)
                off = std::abs(b * b - 4.0 * c.radius() * a);
            else
                off = std::abs(
                    a * a / (c.radius() * c.radius()) - b * b / (c.minor() * c.minor()) - 1.0
                );

            implicit = std::max(implicit, off);

            MINI_CHECK(std::abs((p - O).dot(c.z())) <= 1e-12 * size);
            MINI_CHECK(parabola || a > 0.0);
        }

        MINI_CHECK(worst <= 1e-12 * size);
        MINI_CHECK(implicit <= 1e-12 * size * size);
        MINI_CHECK(!parabola || same <= 1e-12 * size);
        MINI_CHECK(n.point_at(t0).distance(c.point_at(t0)) <= 1e-12 * size);
        MINI_CHECK(n.point_at(t1).distance(c.point_at(t1)) <= 1e-12 * size);

        const double t = 0.5 * (t0 + t1) + 0.1;
        const double h = 1e-4;
        const std::vector<Vector> d = c.evaluate(t, 2);
        const Vector before = position(c, t - h);
        const Vector here = position(c, t);
        const Vector after = position(c, t + h);

        MINI_CHECK(d.size() == 3);
        MINI_CHECK(((after - before) * (0.5 / h) - d[1]).magnitude() < 1e-6 * size);
        MINI_CHECK(
            ((after + before - here * 2.0) * (1.0 / (h * h)) - d[2]).magnitude() < 1e-5 * size
        );
        MINI_CHECK((c.tangent_at(t) * d[1].magnitude() - d[1]).magnitude() < 1e-12 * size);

        for (int i = 0; i <= 16; ++i) {
            const double at = t0 + (t1 - t0) * i / 16.3;
            const Vector out = c.evaluate(at, 1)[1].cross(c.z());

            MINI_CHECK(std::abs(c.closest_parameter(c.point_at(at)) - at) < 1e-12 * size);
            MINI_CHECK(
                std::abs(c.closest_parameter(c.point_at(at) + c.z() * 0.5) - at) < 1e-12 * size
            );

            for (double side : {-0.2, 0.2})
                MINI_CHECK(
                    std::abs(
                        c.closest_parameter(c.point_at(at) + out * (side / out.magnitude())) - at
                    ) < 1e-10 * size
                );
        }

        const Xform rigid = Xform::translation(1.0, -4.0, 2.0) * Xform::rotation_z(0.8) *
            Xform::rotation_x(-0.3);

        for (const Xform& x : {rigid, Xform::scale_xyz(1.0, -1.0, 1.0)}) {
            const Curve moved = c.transformed(x);

            MINI_CHECK(moved.kind() == c.kind());
            MINI_CHECK(std::abs(moved.domain().second - t1) < 1e-12);
            MINI_CHECK(moved.point_at(t).distance(x.transform_point(c.point_at(t))) < 1e-12 * size);
        }

        const Xform grow = Xform::scale_xyz(2.0, 2.0, 2.0);
        const Xform stretch = Xform::scale_xyz(1.0, 2.0, 1.0);
        const Curve grown = c.transformed(grow);
        double growth = 1.0;

        if (parabola)
            growth = 2.0;

        MINI_CHECK(grown.kind() == c.kind());
        MINI_CHECK(grown.radius() == 2.0 * c.radius());
        MINI_CHECK(grown.domain().second == growth * t1);
        MINI_CHECK(
            grown.point_at(growth * t).distance(grow.transform_point(c.point_at(t))) < 1e-12 * size
        );

        const Curve stretched = c.transformed(stretch);

        MINI_CHECK(stretched.kind() == Curve::Kind::Nurbs);
        MINI_CHECK(
            stretched.point_at(t1).distance(stretch.transform_point(c.point_at(t1))) < 1e-12 * size
        );

        Curve back = c;
        back.reverse();

        MINI_CHECK(back.point_at(-t).distance(c.point_at(t)) < 1e-12 * size);
        MINI_CHECK(back.tangent_at(-t).dot(c.tangent_at(t)) < -1.0 + 1e-12);
        MINI_CHECK(back.domain().first == -t1);
        MINI_CHECK(back.domain().second == -t0);
        MINI_CHECK(back.nurbs().point_at_start().distance(c.nurbs().point_at_end()) < 1e-12 * size);

        Curve part = c;

        MINI_CHECK(part.set_domain(t, t1));
        MINI_CHECK(part.nurbs().point_at_start().distance(c.point_at(t)) < 1e-12 * size);

        const Curve loaded = Curve::jsonload(nlohmann::json::parse(c.jsondump().dump()));

        MINI_CHECK(loaded.kind() == c.kind());
        MINI_CHECK(loaded.domain() == c.domain());
        MINI_CHECK(loaded.point_at(t1).distance(c.point_at(t1)) < 1e-12);
        MINI_CHECK(std::abs(c.aabb().hx - AABB::from_nurbscurve(n, 0.0, true).hx) < 1e-12);
    }

    const Curve wide = Curve::hyperbola(
        O,
        X,
        Y,
        1.0,
        1.0,
        -3.2,
        3.2
    );

    MINI_CHECK(wide.nurbs().cv_count() == 15);
    MINI_CHECK(
        wide.closest_point(wide.nurbs().point_at(2.9)).distance(wide.nurbs().point_at(2.9)) < 1e-11
    );

    const Curve bowl = Curve::parabola(
        Point(0, 0, 0),
        Vector(1, 0, 0),
        Vector(0, 1, 0),
        0.25,
        -3.0,
        3.0
    );

    MINI_CHECK(std::abs(bowl.closest_parameter(Point(4.0, 0.5, 0)) - 1.9056) < 1e-3);
    MINI_CHECK(std::abs(bowl.closest_parameter(Point(4.0, -0.5, 0)) + 1.9056) < 1e-3);
}

MINI_TEST("Curve2d", "Parabola And Hyperbola") {
    const Curve2d parabola = Curve::parabola(
        Point(1, 2, 0),
        Vector(0, 1, 0),
        Vector(1, 0, 0),
        0.5,
        -1.0,
        2.0
    );

    MINI_CHECK(parabola.kind() == Curve::Kind::Parabola);
    MINI_CHECK(parabola.point_at(2.0).distance(Point(3, 4, 0)) < 1e-15);
    MINI_CHECK(parabola.z()[2] == -1.0);
    MINI_CHECK(
        parabola.shifted(Tolerance::TWO_PI, 0.0)
            .point_at(2.0)
            .distance(Point(3 + Tolerance::TWO_PI, 4, 0)) < 1e-14
    );
    MINI_CHECK(parabola.nurbs().point_at(0.5).distance(parabola.point_at(0.5)) < 1e-14);

    const Curve2d hyperbola = Curve::hyperbola(
        Point(1, 2, 0),
        Vector(1, 0, 0),
        Vector(0, 1, 0),
        3.0,
        2.0,
        -1.0,
        1.0
    );

    MINI_CHECK(hyperbola.kind() == Curve::Kind::Hyperbola);
    MINI_CHECK(hyperbola.point_at(0.0).distance(Point(4, 2, 0)) < 1e-15);
    MINI_CHECK(std::abs(hyperbola.closest_parameter(hyperbola.point_at(0.7)) - 0.7) < 1e-13);
}

}
