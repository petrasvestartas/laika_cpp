#include "intersection_analytic.h"
#include "mini_test.h"
#include "tolerance.h"
#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <utility>
#include <vector>

using namespace laika_cpp;
using namespace laika_cpp::intersection_analytic;
using namespace laika_cpp::mini_test;

namespace {

/// Unit vector normal to z.
Vector normal_to(const Vector& z) {

    Vector x = Vector(0, 1, 0).cross(z);

    if (std::abs(z[0]) < 0.9)
        x = Vector(1, 0, 0).cross(z);

    x.normalize_self();

    return x;
}

Surface surface(
    Surface::Kind kind,
    const Point& o,
    const Point& axis,
    double radius = 0.0,
    double minor = 0.0
) {

    Vector z(axis[0], axis[1], axis[2]);
    z.normalize_self();
    const Vector x = normal_to(z);

    switch (kind) {
    case Surface::Kind::Plane:
        return Surface::plane(
            o,
            z,
            x,
            {-10, 10, -10, 10}
        );
    case Surface::Kind::Cylinder:
        return Surface::cylinder(
            o,
            z,
            x,
            radius,
            {0, 2 * Tolerance::PI, -10, 10}
        );
    case Surface::Kind::Cone:
        return Surface::cone(
            o,
            z,
            x,
            radius,
            minor,
            {0, 2 * Tolerance::PI, -10, 10}
        );
    case Surface::Kind::Sphere:
        return Surface::sphere(
            o,
            z,
            x,
            radius
        );
    default:
        return Surface::torus(
            o,
            z,
            x,
            radius,
            minor
        );
    }
}

/// Largest distance from the section to the surface points under its pcurves, over its domain.
double fit(const Surface& a, const Surface& b, const Section& s) {

    double largest = 0.0;

    for (double f : {0.0, 0.13, 0.4, 0.77, 1.0}) {
        const double t = s.curve.domain().first +
            f * (s.curve.domain().second - s.curve.domain().first);
        const Point p = s.curve.point_at(t);
        const Point ua = s.on_a.point_at(t);
        const Point ub = s.on_b.point_at(t);
        const double off_a = a.point_at(ua[0], ua[1]).distance(p);
        const double off_b = b.point_at(ub[0], ub[1]).distance(p);
        largest = std::max({largest, off_a, off_b});
    }

    return largest;
}

bool kinds(const Result& r, std::initializer_list<Curve::Kind> expected, size_t points = 0) {

    if (!r.done || r.coincident || r.curves.size() != expected.size() || r.points.size() != points)
        return false;

    size_t i = 0;

    for (Curve::Kind k : expected)
        if (r.curves[i++].curve.kind() != k)
            return false;

    return true;
}

double worst(const Surface& a, const Surface& b, const Result& r) {

    double w = 0.0;

    for (const Section& s : r.curves)
        w = std::max(w, fit(a, b, s));

    return w;
}

bool straight(const Curve2d& on) {
    return on.kind() == Curve::Kind::Line;
}

/// Whether every measure the sections carry is within the limit.
bool within(const Result& r, double limit) {

    for (const Section& s : r.curves)
        if (std::max({s.fit, s.deviation_a, s.deviation_b}) > limit)
            return false;

    return r.done;
}

int heaviest(const Result& r) {

    int count = 0;

    for (const Section& s : r.curves)
        for (const Curve* c :
            {&s.curve, static_cast<const Curve*>(&s.on_a), static_cast<const Curve*>(&s.on_b)})
            if (c->kind() == Curve::Kind::Nurbs)
                count = std::max(count, c->nurbs().cv_count());

    return count;
}

/// Whether the pcurve reaches the north pole of the sphere at t with the angle of the section.
bool ends_at_pole(const Surface& sphere, const Section& section, double t) {

    const Point uv = section.on_a.point_at(t);
    const Point pole = sphere.point_at(uv[0], 0.5 * Tolerance::PI);

    return std::abs(uv[1] - 0.5 * Tolerance::PI) < 1e-12 &&
        pole.distance(section.curve.point_at(t)) < 1e-12;
}

Curve curve_of_kind(
    int kind,
    const Point& o,
    const Vector& x,
    const Vector& y
) {

    if (kind == 0)
        return Curve::line(
            o,
            x,
            -9,
            9
        );

    if (kind == 1)
        return Curve::circle(
            o,
            x,
            y,
            2.7
        );

    return Curve::ellipse(
        o,
        x,
        y,
        3.4,
        1.2
    );
}

/// Whether a point lies outside the tube of a torus of major radius 3.
bool outside(const Surface& torus, double minor, const Point& p) {

    const Vector d = p - torus.origin();
    const double h = d.dot(torus.z());

    return std::hypot((d - torus.z() * h).magnitude() - 3, h) > minor;
}

size_t hits_between(const Result& r, double first, double last) {

    size_t count = 0;

    for (const Hit& hit : r.points)
        if (hit.t >= first && hit.t <= last)
            ++count;

    return count;
}

const Point Z(0, 0, 1);
const Point X(1, 0, 0);
const Vector Xv(1, 0, 0);
const Vector Yv(0, 1, 0);
const Vector Zv(0, 0, 1);

void check_cylinder_crossing_and_grazing(const Surface& a) {

    const Surface turned = surface(
        Surface::Kind::Cylinder,
        Point(0, 0, 0),
        Point(0, std::sin(5 * Tolerance::PI / 180), std::cos(5 * Tolerance::PI / 180)),
        1
    );
    const Result ellipses = surface_surface(a, turned, 1e-7);
    MINI_CHECK(kinds(ellipses, {Curve::Kind::Ellipse, Curve::Kind::Ellipse}));
    MINI_CHECK(worst(a, turned, ellipses) < 1e-8);
    const Surface through = surface(
        Surface::Kind::Cylinder,
        Point(0, 0, 0),
        X,
        0.5
    );
    const Result loops = surface_surface(a, through, 1e-7);
    MINI_CHECK(kinds(loops, {Curve::Kind::Nurbs, Curve::Kind::Nurbs}));
    MINI_CHECK(worst(a, through, loops) < 1e-7);
    MINI_CHECK(loops.curves[0].fit < 1e-7);
    MINI_CHECK(loops.curves[0].deviation_a < 1e-7);
    MINI_CHECK(loops.curves[0].deviation_b < 1e-7);
    MINI_CHECK(loops.curves[0].curve.is_closed());
    const Surface grazing = surface(
        Surface::Kind::Cylinder,
        Point(1.5, 0, 0),
        Point(0, 1, 0),
        0.5
    );
    const Result touch_point = surface_surface(a, grazing, 1e-7);
    MINI_CHECK(kinds(touch_point, {}, 1));
    MINI_CHECK(touch_point.points[0].tangent);
    MINI_CHECK(touch_point.points[0].point.distance(Point(1, 0, 0)) < 1e-6);
    MINI_CHECK(kinds(
        surface_surface(
            a,
            surface(
                Surface::Kind::Cylinder,
                Point(1.6, 0, 0),
                Point(0, 1, 0),
                0.5
            ),
            1e-7
        ),
        {}
    ));
}

void check_moved_equal_torus(const Surface& torus, const Point& axis) {

    const Surface moved = surface(
        Surface::Kind::Torus,
        Point(1e-5, 0, 0),
        axis,
        43.5,
        1.5
    );
    const Result near = surface_surface(torus, moved, 1e-7);
    MINI_CHECK(kinds(
        near,
        {Curve::Kind::Circle, Curve::Kind::Circle, Curve::Kind::Circle, Curve::Kind::Circle}
    ));
    MINI_CHECK(within(near, 1e-8));
    MINI_CHECK(worst(torus, moved, near) < 1e-8);

    for (size_t i = 0; i < near.curves.size(); ++i) {
        const Curve& s = near.curves[i].curve;
        const Point p = s.point_at(0.3);

        if (i < 2) {
            MINI_CHECK(std::abs(p[0] - 5e-6) < 1e-12);
            MINI_CHECK(std::abs(s.radius() - 1.5) < 1e-12);
        } else {
            MINI_CHECK(std::abs(std::abs(p[2]) - 1.5) < 1e-12);
            MINI_CHECK(std::abs(s.radius() - 43.5) < 1e-12);
        }
    }
}

void check_sphere_cylinder_pairs(const Surface& sphere) {

    const Surface cylinder = surface(
        Surface::Kind::Cylinder,
        Point(1.2, 0, 0),
        Z,
        0.5
    );
    const Result loops = surface_surface(sphere, cylinder, 1e-7);
    MINI_CHECK(kinds(loops, {Curve::Kind::Nurbs, Curve::Kind::Nurbs}));
    MINI_CHECK(loops.curves[0].curve.is_closed());
    MINI_CHECK(loops.curves[0].fit < 1e-7);
    MINI_CHECK(worst(sphere, cylinder, loops) < 1e-7);
    MINI_CHECK(loops.curves[0].deviation_a < 1e-7);
    MINI_CHECK(loops.curves[1].deviation_b < 1e-7);
    const Surface wide = surface(
        Surface::Kind::Cylinder,
        Point(1.8, 0, 0),
        Z,
        0.5
    );
    const Result one = surface_surface(wide, sphere, 1e-7);
    MINI_CHECK(kinds(one, {Curve::Kind::Nurbs}));
    MINI_CHECK(one.curves[0].curve.is_closed());
    MINI_CHECK(worst(wide, sphere, one) < 1e-7);
}

void check_cone_winding_and_eight(const Surface& cone, const Point& apex) {

    const Surface first = surface(
        Surface::Kind::Cone,
        Point(-4.135657, -0.347133, 1.967461),
        Point(-0.103541, -0.077841, 0.991575),
        0.920141,
        0.538084
    );
    const Surface second = surface(
        Surface::Kind::Cone,
        Point(-4.432875, -0.056893, 2.160909),
        Point(-0.460488, 0.722611, 0.515543),
        0.984918,
        0.444715
    );
    const Result winding = surface_surface(first, second, 1e-7);
    MINI_CHECK(!winding.curves.empty());
    MINI_CHECK(within(winding, 1e-8));
    MINI_CHECK(worst(first, second, winding) < 1e-8);
    MINI_CHECK(heaviest(winding) <= 300);
    const Surface ball = surface(
        Surface::Kind::Sphere,
        Point(1, 0, apex[2]),
        Z,
        1
    );
    const Result eight = surface_surface(ball, cone, 1e-7);
    MINI_CHECK(kinds(eight, {Curve::Kind::Nurbs, Curve::Kind::Nurbs}));
    MINI_CHECK(within(eight, 1e-8));
    MINI_CHECK(heaviest(eight) <= 60);

    for (const Section& s : eight.curves) {
        MINI_CHECK(s.curve.point_at(s.curve.domain().first).distance(apex) < 1e-9);
        MINI_CHECK(s.curve.point_at(s.curve.domain().second).distance(apex) < 1e-9);
    }
}

void check_large_cylinder_rounding_loop() {

    const Result loop = surface_surface(
        surface(
            Surface::Kind::Cylinder,
            Point(0, 0, 0),
            Z,
            1000
        ),
        surface(
            Surface::Kind::Cylinder,
            Point(2000 - 1e-10, 0, 0),
            Point(0, 1, 0),
            1000
        ),
        3e-7
    );
    MINI_CHECK(kinds(loop, {Curve::Kind::Nurbs}));
    const Point start = loop.curves[0].curve.point_at(loop.curves[0].curve.domain().first);
    MINI_CHECK(std::abs(start.distance(Point(1000, 0, 0)) - std::sqrt(2e-7)) < 2e-6);
}

void check_upright_and_leaning_cones() {

    const Surface upright = surface(
        Surface::Kind::Cone,
        Point(0, 0, 0),
        Z,
        1,
        0.4
    );
    const Vector slant(std::sin(0.5), 0, std::cos(0.5));
    const Point foot = Point(0, 0, -1 / std::tan(0.4)) + slant * (0.5 / std::tan(0.3));
    const Surface leaning = Surface::cone(
        foot,
        slant,
        Yv,
        0.5,
        0.3,
        {0, 2 * Tolerance::PI, -10, 10}
    );
    const Result rulings = surface_surface(upright, leaning, 1e-7);
    MINI_CHECK(
        kinds(rulings, {Curve::Kind::Line, Curve::Kind::Line, Curve::Kind::Line, Curve::Kind::Line})
    );
    MINI_CHECK(within(rulings, 1e-12));
    MINI_CHECK(straight(rulings.curves[0].on_a));
    MINI_CHECK(straight(rulings.curves[0].on_b));
}

void check_line_surface_analytic(
    const Surface& sphere,
    const Surface& cylinder,
    const Surface& torus
) {

    const Curve line = Curve::line(
        Point(-5, 0, 0),
        Xv,
        0,
        10
    );
    const Result through = curve_surface(line, sphere, 1e-7);
    MINI_CHECK(through.points.size() == 2);
    MINI_CHECK(std::abs(through.points[0].t - 3) < 1e-12);
    MINI_CHECK(std::abs(through.points[1].t - 7) < 1e-12);
    MINI_CHECK(
        sphere.point_at(through.points[0].uv_a.first, through.points[0].uv_a.second)
            .distance(Point(-2, 0, 0)) < 1e-12
    );
    const Result graze = curve_surface(
        Curve::line(
            Point(-5, 2, 0),
            Xv,
            0,
            10
        ),
        sphere,
        1e-7
    );
    MINI_CHECK(graze.points.size() == 1 && graze.points[0].tangent);
    MINI_CHECK(
        curve_surface(
            Curve::line(
                Point(1, 0, 0),
                Zv,
                0,
                1
            ),
            cylinder,
            1e-7
        )
            .coincident == 1
    );
    MINI_CHECK(curve_surface(line, torus, 1e-7).points.size() == 4);
}

}

MINI_TEST("Intersection Analytic", "Plane Plane") {
    const Surface a = surface(Surface::Kind::Plane, Point(0, 0, 0), Z);
    const Surface b = surface(Surface::Kind::Plane, Point(1, 2, 3), Point(1, 1, 0));
    const Result r = surface_surface(a, b, 1e-7);
    MINI_CHECK(kinds(r, {Curve::Kind::Line}));
    MINI_CHECK(worst(a, b, r) < 1e-12);
    MINI_CHECK(straight(r.curves[0].on_a));
    MINI_CHECK(straight(r.curves[0].on_b));
    MINI_CHECK(
        surface_surface(a, surface(Surface::Kind::Plane, Point(4, 5, 0), Point(0, 0, -1)), 1e-7)
            .coincident != 0
    );
    MINI_CHECK(
        kinds(surface_surface(a, surface(Surface::Kind::Plane, Point(4, 5, 1), Z), 1e-7), {})
    );
}

MINI_TEST("Intersection Analytic", "Plane Sphere") {
    const Surface s = surface(
        Surface::Kind::Sphere,
        Point(0, 0, 0),
        Z,
        2
    );
    const Surface cut = surface(Surface::Kind::Plane, Point(0, 0, 1), Z);
    const Result r = surface_surface(cut, s, 1e-7);
    MINI_CHECK(kinds(r, {Curve::Kind::Circle}));
    MINI_CHECK(std::abs(r.curves[0].curve.radius() - std::sqrt(3.0)) < 1e-12);
    MINI_CHECK(worst(cut, s, r) < 1e-12);
    MINI_CHECK(straight(r.curves[0].on_b));
    const Result touch = surface_surface(surface(Surface::Kind::Plane, Point(0, 0, 2), Z), s, 1e-7);
    MINI_CHECK(kinds(touch, {}, 1));
    MINI_CHECK(touch.points[0].tangent);
    MINI_CHECK(touch.points[0].point.distance(Point(0, 0, 2)) < 1e-9);
    MINI_CHECK(
        kinds(surface_surface(surface(Surface::Kind::Plane, Point(0, 0, 2.1), Z), s, 1e-7), {})
    );
}

MINI_TEST("Intersection Analytic", "Plane Cylinder") {
    const Surface c = surface(
        Surface::Kind::Cylinder,
        Point(0, 0, 0),
        Z,
        1
    );
    const Surface tilted = surface(Surface::Kind::Plane, Point(0, 0, 1), Point(1, 0, 1));
    const Result ellipse = surface_surface(tilted, c, 1e-7);
    MINI_CHECK(kinds(ellipse, {Curve::Kind::Ellipse}));
    MINI_CHECK(std::abs(ellipse.curves[0].curve.radius() - std::sqrt(2.0)) < 1e-12);
    MINI_CHECK(std::abs(ellipse.curves[0].curve.minor() - 1) < 1e-12);
    MINI_CHECK(worst(tilted, c, ellipse) < 1e-8 && !straight(ellipse.curves[0].on_b));
    const Result circle = surface_surface(
        c,
        surface(Surface::Kind::Plane, Point(0, 0, 1), Z),
        1e-7
    );
    MINI_CHECK(kinds(circle, {Curve::Kind::Circle}) && straight(circle.curves[0].on_a));
    MINI_CHECK(kinds(
        surface_surface(surface(Surface::Kind::Plane, Point(0.5, 0, 0), X), c, 1e-7),
        {Curve::Kind::Line, Curve::Kind::Line}
    ));
    const Result touch = surface_surface(surface(Surface::Kind::Plane, Point(1, 0, 0), X), c, 1e-7);
    MINI_CHECK(kinds(touch, {Curve::Kind::Line}));
    MINI_CHECK(touch.curves[0].tangent);
    MINI_CHECK(straight(touch.curves[0].on_b));
    MINI_CHECK(
        kinds(surface_surface(surface(Surface::Kind::Plane, Point(1.1, 0, 0), X), c, 1e-7), {})
    );
}

MINI_TEST("Intersection Analytic", "Plane Cone") {
    const double a = Tolerance::PI / 6;
    const Surface c = surface(
        Surface::Kind::Cone,
        Point(0, 0, 0),
        Z,
        1,
        a
    );
    const Point apex(0, 0, -1 / std::tan(a));
    const Point steep(std::cos(a), 0, -std::sin(a));
    const std::vector<std::pair<Point, Curve::Kind>> cuts = {
        {Point(0.2, 0, 1), Curve::Kind::Ellipse},
        {Z, Curve::Kind::Circle},
        {steep, Curve::Kind::Parabola}
    };

    for (const std::pair<Point, Curve::Kind>& cut : cuts) {
        const Curve::Kind kind = cut.second;
        const Surface p = surface(Surface::Kind::Plane, Point(0.3, 0, 1), cut.first);
        const Result r = surface_surface(p, c, 1e-7);
        MINI_CHECK(kinds(r, {kind}) && worst(p, c, r) < 1e-8 && r.curves[0].on_a.kind() == kind);
    }

    const Surface along = surface(Surface::Kind::Plane, Point(0.5, 0, 0), X);
    const Result hyperbola = surface_surface(along, c, 1e-7);
    MINI_CHECK(kinds(hyperbola, {Curve::Kind::Hyperbola, Curve::Kind::Hyperbola}));
    MINI_CHECK(worst(along, c, hyperbola) < 1e-8);
    MINI_CHECK(hyperbola.curves[1].on_a.kind() == Curve::Kind::Hyperbola);
    const Result point = surface_surface(surface(Surface::Kind::Plane, apex, Z), c, 1e-7);
    MINI_CHECK(kinds(point, {}, 1));
    MINI_CHECK(!point.points[0].tangent);
    MINI_CHECK(point.points[0].point.distance(apex) < 1e-9);
    MINI_CHECK(kinds(
        surface_surface(surface(Surface::Kind::Plane, apex, X), c, 1e-7),
        {Curve::Kind::Line, Curve::Kind::Line, Curve::Kind::Line, Curve::Kind::Line}
    ));
    const Result ruling = surface_surface(surface(Surface::Kind::Plane, apex, steep), c, 1e-7);
    MINI_CHECK(kinds(ruling, {Curve::Kind::Line, Curve::Kind::Line}));
    MINI_CHECK(ruling.curves[0].tangent);
    MINI_CHECK(straight(ruling.curves[0].on_b));
    MINI_CHECK(ruling.curves[0].deviation_b < 1e-12);
}

MINI_TEST("Intersection Analytic", "Plane Torus") {
    const Surface t = surface(
        Surface::Kind::Torus,
        Point(0, 0, 0),
        Z,
        3,
        1
    );
    const Surface level = surface(Surface::Kind::Plane, Point(0, 0, 0.6), Z);
    const Result two = surface_surface(level, t, 1e-7);
    MINI_CHECK(kinds(two, {Curve::Kind::Circle, Curve::Kind::Circle}));
    MINI_CHECK(worst(level, t, two) < 1e-12);
    const Result top = surface_surface(surface(Surface::Kind::Plane, Point(0, 0, 1), Z), t, 1e-7);
    MINI_CHECK(kinds(top, {Curve::Kind::Circle}));
    MINI_CHECK(top.curves[0].tangent);
    MINI_CHECK(std::abs(top.curves[0].curve.radius() - 3) < 1e-9);
    const Surface grazing = surface(Surface::Kind::Plane, Point(0, 0, 1 - 1e-11), Z);
    const Result merged = surface_surface(
        grazing,
        t,
        1e-7,
        1e-10
    );
    MINI_CHECK(
        kinds(surface_surface(grazing, t, 1e-7), {Curve::Kind::Circle, Curve::Kind::Circle})
    );
    MINI_CHECK(kinds(merged, {Curve::Kind::Circle}));
    MINI_CHECK(merged.curves[0].tangent);
    const Surface through = surface(Surface::Kind::Plane, Point(0, 0, 0), X);
    const Result tubes = surface_surface(through, t, 1e-7);
    MINI_CHECK(kinds(tubes, {Curve::Kind::Circle, Curve::Kind::Circle}));
    MINI_CHECK(worst(through, t, tubes) < 1e-12);
    const Surface general = surface(Surface::Kind::Plane, Point(0, 0, 0.2), Point(1, 0, 1));
    const Result spiric = surface_surface(general, t, 1e-7);
    MINI_CHECK(kinds(spiric, {Curve::Kind::Nurbs, Curve::Kind::Nurbs}));
    MINI_CHECK(worst(general, t, spiric) < 1e-7);
    MINI_CHECK(spiric.curves[0].fit < 1e-7);
    MINI_CHECK(spiric.curves[0].deviation_b < 1e-7);
    const double tilt = std::asin(1.0 / 3);
    const Point leaning(std::sin(tilt), 0, std::cos(tilt));
    const Surface villarceau = surface(Surface::Kind::Plane, Point(0, 0, 0), leaning);
    const Result circles = surface_surface(villarceau, t, 1e-7);
    MINI_CHECK(kinds(circles, {Curve::Kind::Circle, Curve::Kind::Circle}));
    MINI_CHECK(worst(villarceau, t, circles) < 1e-8);
}

MINI_TEST("Intersection Analytic", "Sphere Sphere") {
    const Surface a = surface(
        Surface::Kind::Sphere,
        Point(0, 0, 0),
        Z,
        2
    );
    const Surface b = surface(
        Surface::Kind::Sphere,
        Point(3, 0, 0),
        X,
        2
    );
    const Result r = surface_surface(a, b, 1e-7);
    MINI_CHECK(kinds(r, {Curve::Kind::Circle}));
    MINI_CHECK(std::abs(r.curves[0].curve.radius() - std::sqrt(1.75)) < 1e-12);
    MINI_CHECK(worst(a, b, r) < 1e-8);
    const Result touch = surface_surface(
        a,
        surface(
            Surface::Kind::Sphere,
            Point(4, 0, 0),
            Z,
            2
        ),
        1e-7
    );
    MINI_CHECK(kinds(touch, {}, 1));
    MINI_CHECK(touch.points[0].tangent);
    MINI_CHECK(touch.points[0].point.distance(Point(2, 0, 0)) < 1e-9);
    MINI_CHECK(
        surface_surface(
            a,
            surface(
                Surface::Kind::Sphere,
                Point(0, 0, 0),
                X,
                2
            ),
            1e-7
        )
            .coincident != 0
    );
    MINI_CHECK(kinds(
        surface_surface(
            a,
            surface(
                Surface::Kind::Sphere,
                Point(5, 0, 0),
                Z,
                2
            ),
            1e-7
        ),
        {}
    ));
}

MINI_TEST("Intersection Analytic", "Cylinder Cylinder") {
    const Surface a = surface(
        Surface::Kind::Cylinder,
        Point(0, 0, 0),
        Z,
        1
    );
    const Surface beside = surface(
        Surface::Kind::Cylinder,
        Point(1.5, 0, 0),
        Z,
        1
    );
    const Result lines = surface_surface(a, beside, 1e-7);
    MINI_CHECK(kinds(lines, {Curve::Kind::Line, Curve::Kind::Line}));
    MINI_CHECK(worst(a, beside, lines) < 1e-12);
    MINI_CHECK(straight(lines.curves[0].on_a));
    const Result touch = surface_surface(
        a,
        surface(
            Surface::Kind::Cylinder,
            Point(2, 0, 0),
            Z,
            1
        ),
        1e-7
    );
    MINI_CHECK(kinds(touch, {Curve::Kind::Line}) && touch.curves[0].tangent);
    MINI_CHECK(
        surface_surface(
            a,
            surface(
                Surface::Kind::Cylinder,
                Point(0, 0, 5),
                Point(0, 0, -1),
                1
            ),
            1e-7
        )
            .coincident != 0
    );
    check_cylinder_crossing_and_grazing(a);
}

MINI_TEST("Intersection Analytic", "Coaxial") {
    const Surface cylinder = surface(
        Surface::Kind::Cylinder,
        Point(0, 0, 0),
        Z,
        1
    );
    const Surface cone = surface(
        Surface::Kind::Cone,
        Point(0, 0, 0),
        Z,
        0.5,
        Tolerance::PI / 4
    );
    const Surface sphere = surface(
        Surface::Kind::Sphere,
        Point(0, 0, 0.5),
        X,
        2
    );
    const Surface torus = surface(
        Surface::Kind::Torus,
        Point(0, 0, 0),
        Z,
        3,
        1.5
    );
    const Result one = surface_surface(cylinder, cone, 1e-7);
    MINI_CHECK(kinds(one, {Curve::Kind::Circle, Curve::Kind::Circle}));
    MINI_CHECK(worst(cylinder, cone, one) < 1e-12);
    MINI_CHECK(straight(one.curves[0].on_a));
    MINI_CHECK(straight(one.curves[0].on_b));
    const Result two = surface_surface(cylinder, sphere, 1e-7);
    MINI_CHECK(kinds(two, {Curve::Kind::Circle, Curve::Kind::Circle}));
    MINI_CHECK(worst(cylinder, sphere, two) < 1e-8);
    const Result three = surface_surface(sphere, cone, 1e-7);
    MINI_CHECK(three.done && three.curves.size() == 2 && worst(sphere, cone, three) < 1e-8);
    const Result four = surface_surface(sphere, torus, 1e-7);
    MINI_CHECK(four.done && four.curves.size() == 2 && worst(sphere, torus, four) < 1e-8);
    const Result rim = surface_surface(
        surface(
            Surface::Kind::Cylinder,
            Point(0, 0, 0),
            Z,
            1.5
        ),
        torus,
        1e-7
    );
    MINI_CHECK(kinds(rim, {Curve::Kind::Circle}) && rim.curves[0].tangent);
}

/// Two circles once their chord half-width exceeds the tolerance, as in IntAna_QuadQuadGeo.
MINI_TEST("Intersection Analytic", "Grazing Coaxial Meridians") {
    const Surface torus = surface(
        Surface::Kind::Torus,
        Point(0, 0, 0),
        Point(0, 9e-15, 1),
        3,
        1
    );
    const Result split = surface_surface(
        Surface::plane(
            Point(0, 500, 1 - 1e-12),
            Zv,
            Xv,
            {-10, 10, -510, -490}
        ),
        torus,
        1e-7
    );
    MINI_CHECK(kinds(split, {Curve::Kind::Circle, Curve::Kind::Circle}));
    MINI_CHECK(!split.curves[0].tangent);
    MINI_CHECK(!split.curves[1].tangent);
    const double gap = std::abs(split.curves[1].curve.radius() - split.curves[0].curve.radius());
    MINI_CHECK(std::abs(gap - 2 * std::sqrt(2e-12)) < 1e-9);
    const Result touch = surface_surface(
        surface(Surface::Kind::Plane, Point(0, 0, 1 - 1e-15), Z),
        torus,
        1e-7
    );
    MINI_CHECK(kinds(touch, {Curve::Kind::Circle}) && touch.curves[0].tangent);
    const Result pair = surface_surface(
        torus,
        surface(
            Surface::Kind::Torus,
            Point(0, 0, 2 - 1e-11),
            Z,
            3,
            1
        ),
        1e-7
    );
    MINI_CHECK(kinds(pair, {Curve::Kind::Circle, Curve::Kind::Circle}));
    MINI_CHECK(!pair.curves[0].tangent);
    MINI_CHECK(!pair.curves[1].tangent);
    const Result kiss = surface_surface(
        torus,
        surface(
            Surface::Kind::Torus,
            Point(0, 0, 2),
            Z,
            3,
            1
        ),
        1e-7
    );
    MINI_CHECK(kinds(kiss, {Curve::Kind::Circle}) && kiss.curves[0].tangent);
}

MINI_TEST("Intersection Analytic", "Equal Tori Moved Across Their Axes") {
    const Surface torus = surface(
        Surface::Kind::Torus,
        Point(0, 0, 0),
        Z,
        43.5,
        1.5
    );

    for (const Point& axis : {Point(0, 0, 1), Point(0, 0, -1)})
        check_moved_equal_torus(torus, axis);

    const Surface border = surface(
        Surface::Kind::Torus,
        Point(1e-3, 0, 0),
        Z,
        43.5,
        1.5
    );
    const Result edge = surface_surface(torus, border, 1e-7);
    MINI_CHECK(kinds(
        edge,
        {Curve::Kind::Circle, Curve::Kind::Circle, Curve::Kind::Circle, Curve::Kind::Circle}
    ));
    MINI_CHECK(within(edge, 1e-7));
    MINI_CHECK(worst(torus, border, edge) <= 1e-7);
    MINI_CHECK(!surface_surface(
        torus,
        surface(
            Surface::Kind::Torus,
            Point(1.2e-3, 0, 0),
            Z,
            43.5,
            1.5
        ),
        1e-7
    )
        .done);
}

MINI_TEST("Intersection Analytic", "Quadric Pairs") {
    const Surface sphere = surface(
        Surface::Kind::Sphere,
        Point(0, 0, 0),
        Z,
        2
    );
    check_sphere_cylinder_pairs(sphere);
    const Surface cone = surface(
        Surface::Kind::Cone,
        Point(0, 0, 0),
        Z,
        1,
        Tolerance::PI / 6
    );
    const Surface drill = surface(
        Surface::Kind::Cylinder,
        Point(0.2, 0, 1),
        X,
        0.4
    );
    const Result pierced = surface_surface(cone, drill, 1e-7);
    MINI_CHECK(kinds(pierced, {Curve::Kind::Nurbs, Curve::Kind::Nurbs}));
    MINI_CHECK(worst(cone, drill, pierced) < 1e-7);
    MINI_CHECK(pierced.curves[0].fit < 1e-7);
    const Result touching = surface_surface(
        sphere,
        surface(
            Surface::Kind::Cylinder,
            Point(2.5, 0, 0),
            Z,
            0.5
        ),
        1e-7
    );
    MINI_CHECK(kinds(touching, {}, 1));
    MINI_CHECK(touching.points[0].tangent);
    MINI_CHECK(touching.points[0].point.distance(Point(2, 0, 0)) < 1e-6);
    const Surface upright = surface(Surface::Kind::Plane, Point(0, 0, 0), X);
    const Result meridians = surface_surface(upright, sphere, 1e-7);
    MINI_CHECK(kinds(meridians, {Curve::Kind::Circle, Curve::Kind::Circle}));
    MINI_CHECK(straight(meridians.curves[0].on_b));
    MINI_CHECK(straight(meridians.curves[1].on_b));
    MINI_CHECK(meridians.curves[0].deviation_b < 1e-6 && meridians.curves[1].deviation_b < 1e-6);
}

MINI_TEST("Intersection Analytic", "Villarceau") {
    const Surface torus = surface(
        Surface::Kind::Torus,
        Point(0, 0, 0),
        Z,
        3,
        1
    );
    const Surface plane = surface(
        Surface::Kind::Plane,
        Point(0, 0, 0),
        Point(1.0 / 3, 0, std::sqrt(8.0) / 3)
    );

    for (double turn : {0.0, 0.7, 1.9, 2.6, 4.1, 5.3}) {
        const Xform motion = Xform::translation(1.3 * turn, -2.1, 0.7) *
            Xform::rotation(Vector(0.3, -0.5 + turn, 0.8), turn);
        const Surface p = plane.transformed(motion);
        const Surface t = torus.transformed(motion);
        const Result r = surface_surface(p, t, 1e-7);
        const Result swapped = surface_surface(t, p, 1e-7);
        MINI_CHECK(kinds(r, {Curve::Kind::Circle, Curve::Kind::Circle}));
        MINI_CHECK(kinds(swapped, {Curve::Kind::Circle, Curve::Kind::Circle}));
        MINI_CHECK(within(r, 1e-8));
        MINI_CHECK(within(swapped, 1e-8));
        MINI_CHECK(worst(p, t, r) < 1e-8);
        MINI_CHECK(std::abs(r.curves[0].curve.radius() - 3) < 1e-12);
        MINI_CHECK(
            std::abs(r.curves[0].curve.origin().distance(r.curves[1].curve.origin()) - 2) < 1e-9
        );
    }

    const Result near = surface_surface(
        surface(Surface::Kind::Plane, Point(0, 0, 1e-4), Point(1.0 / 3, 0, std::sqrt(8.0) / 3)),
        torus,
        1e-7
    );
    MINI_CHECK(kinds(near, {Curve::Kind::Nurbs}));
    MINI_CHECK(near.curves[0].curve.is_closed());
    MINI_CHECK(within(near, 1e-8));
}

MINI_TEST("Intersection Analytic", "Apex") {
    const Surface cone = surface(
        Surface::Kind::Cone,
        Point(0, 0, 0),
        Z,
        1,
        Tolerance::PI / 6
    );
    const Point apex(0, 0, -std::sqrt(3.0));
    check_cone_winding_and_eight(cone, apex);

    const Result alone = surface_surface(
        surface(
            Surface::Kind::Sphere,
            Point(0.6, 0, apex[2] + 0.8),
            Z,
            1
        ),
        cone,
        1e-7
    );
    MINI_CHECK(kinds(alone, {Curve::Kind::Nurbs}, 1));
    MINI_CHECK(within(alone, 1e-8));
    MINI_CHECK(!alone.points[0].tangent);
    MINI_CHECK(alone.points[0].point.distance(apex) < 1e-9);
    const Surface by = surface(
        Surface::Kind::Cylinder,
        Point(0, 0.4 + 1e-5, apex[2]),
        X,
        0.4
    );
    const Result past = surface_surface(by, cone, 1e-7);
    MINI_CHECK(past.curves.size() >= 2 && within(past, 1e-8) && worst(by, cone, past) < 1e-8);

    for (const Section& s : past.curves)
        MINI_CHECK(s.curve.closest_point(apex).distance(apex) > 5e-6);
}

MINI_TEST("Intersection Analytic", "Pole") {
    const Surface sphere = surface(
        Surface::Kind::Sphere,
        Point(0, 0, 0),
        Z,
        2
    );
    const Surface cylinder = surface(
        Surface::Kind::Cylinder,
        Point(0, 0, 1.3),
        Point(1, 0.3, 0),
        0.7
    );

    for (double turn : {0.0, 1.3, 2.9}) {
        const Xform motion = Xform::translation(0.4, turn, -1.1) *
            Xform::rotation(Vector(0.6, 0.2, -0.3 + turn), turn);
        const Surface s = sphere.transformed(motion);
        const Surface c = cylinder.transformed(motion);
        const Result r = surface_surface(s, c, 1e-7);
        MINI_CHECK(kinds(r, {Curve::Kind::Nurbs, Curve::Kind::Nurbs}));
        MINI_CHECK(within(r, 1e-8));
        MINI_CHECK(worst(s, c, r) < 1e-8);
        MINI_CHECK(heaviest(r) <= 60);
        int ends = 0;

        for (const Section& section : r.curves)
            for (double t : {section.curve.domain().first, section.curve.domain().second})
                if (ends_at_pole(s, section, t))
                    ++ends;

        MINI_CHECK(ends == 4);
    }

    const Surface half = surface(
        Surface::Kind::Cylinder,
        Point(1, 0, 0),
        Z,
        1
    );
    const Result viviani = surface_surface(sphere, half, 1e-7);
    MINI_CHECK(viviani.curves.size() == 4 && within(viviani, 1e-8) && heaviest(viviani) <= 40);
}

MINI_TEST("Intersection Analytic", "Light Sections") {
    const Surface sphere = surface(
        Surface::Kind::Sphere,
        Point(0.1, 0, 0),
        Z,
        2
    );
    const Surface thin = surface(
        Surface::Kind::Cylinder,
        Point(0, 0, 0),
        Z,
        0.7
    );
    const Result loops = surface_surface(sphere, thin, 1e-7);
    MINI_CHECK(kinds(loops, {Curve::Kind::Nurbs, Curve::Kind::Nurbs}));
    MINI_CHECK(within(loops, 1e-8));
    MINI_CHECK(heaviest(loops) <= 40);
    const Surface wide = surface(
        Surface::Kind::Cylinder,
        Point(0, 0, 0),
        Z,
        1.5
    );
    const Surface through = surface(
        Surface::Kind::Cylinder,
        Point(0.1, 0, 0.3),
        Point(1, 0.2, 0.1),
        0.6
    );
    const Result pierced = surface_surface(wide, through, 1e-7);
    MINI_CHECK(kinds(pierced, {Curve::Kind::Nurbs, Curve::Kind::Nurbs}));
    MINI_CHECK(within(pierced, 1e-8));
    MINI_CHECK(heaviest(pierced) <= 60);
    const Surface torus = surface(
        Surface::Kind::Torus,
        Point(0, 0, 0),
        Z,
        3,
        1
    );
    const Surface slanted = surface(Surface::Kind::Plane, Point(0, 0, 0.2), Point(1, 0, 1));
    const Result spiric = surface_surface(slanted, torus, 1e-7);
    MINI_CHECK(kinds(spiric, {Curve::Kind::Nurbs, Curve::Kind::Nurbs}));
    MINI_CHECK(within(spiric, 1e-8));
    MINI_CHECK(heaviest(spiric) <= 80);
    const Result ellipse = surface_surface(
        surface(Surface::Kind::Plane, Point(0, 0, 0.3), Point(1, 0, 1)),
        wide,
        1e-7
    );
    MINI_CHECK(kinds(ellipse, {Curve::Kind::Ellipse}));
    MINI_CHECK(within(ellipse, 1e-8));
    MINI_CHECK(heaviest(ellipse) <= 40);
}

MINI_TEST("Intersection Analytic", "Torus Loop Through Its Start") {
    for (double side : {-1.0, 1.0}) {
        double from = 0.1;
        double to = 0.4;

        if (side < 0) {
            from = -0.4;
            to = -0.1;
        }

        const Surface patch = Surface::torus(
            Point(0, 0, 0),
            Vector(0, 0, 1),
            Vector(1, 0, 0),
            4.8,
            0.2,
            {from, to, Tolerance::PI, 1.5 * Tolerance::PI}
        );
        const Surface plane = Surface::plane(
            Point(4.6, side * 1.39, -0.1),
            Vector(-0.17, side * 0.98, 0.09),
            Vector(0.98, side * 0.17, 0)
        );
        const Result cut = surface_surface(patch, plane, 1e-7);
        MINI_CHECK(kinds(cut, {Curve::Kind::Nurbs}) && within(cut, 1e-8));
    }
}

MINI_TEST("Intersection Analytic", "Touch Met With Rounding") {
    const Surface torus = surface(
        Surface::Kind::Torus,
        Point(0, 0, 0),
        Z,
        25,
        5
    );
    const Surface plane = surface(Surface::Kind::Plane, Point(30, 0, 0), X);
    const Surface post = surface(
        Surface::Kind::Cylinder,
        Point(0, 0, 0),
        Z,
        5
    );
    const Surface bar = surface(
        Surface::Kind::Cylinder,
        Point(8, 0, 0),
        Point(0, 1, 0),
        3
    );

    for (double turn : {0.1, 0.7, 1.9, 2.6, 4.1, 5.3}) {
        const Xform motion = Xform::translation(124 * turn, -215, 5.5) *
            Xform::rotation(Vector(0.3, -0.5 + turn, 0.8), turn);
        const Result flat = surface_surface(
            torus.transformed(motion),
            plane.transformed(motion),
            3e-7
        );
        const Result round = surface_surface(
            post.transformed(motion),
            bar.transformed(motion),
            3e-7
        );
        MINI_CHECK(kinds(flat, {}, 1));
        MINI_CHECK(flat.points[0].tangent);
        MINI_CHECK(flat.points[0].point.distance(Point(30, 0, 0).transformed(motion)) < 3e-7);
        MINI_CHECK(kinds(round, {}, 1));
        MINI_CHECK(round.points[0].tangent);
        MINI_CHECK(round.points[0].point.distance(Point(5, 0, 0).transformed(motion)) < 3e-7);
    }

    check_large_cylinder_rounding_loop();
}

MINI_TEST("Intersection Analytic", "Exact Sections") {
    const double a = Tolerance::PI / 6;
    const Surface cylinder = surface(
        Surface::Kind::Cylinder,
        Point(0, 0, 0),
        Z,
        1
    );
    const Vector tilt(std::sin(0.8), 0, std::cos(0.8));
    const Point base = Point(0, 0, 0) + tilt * (-1 / std::sin(a) + 0.5 / std::tan(a));
    const Surface around = Surface::cone(
        base,
        tilt,
        Yv,
        0.5,
        a,
        {0, 2 * Tolerance::PI, -10, 10}
    );
    const Result ellipses = surface_surface(cylinder, around, 1e-7);
    MINI_CHECK(kinds(ellipses, {Curve::Kind::Ellipse, Curve::Kind::Ellipse}));
    MINI_CHECK(within(ellipses, 1e-8));
    MINI_CHECK(worst(cylinder, around, ellipses) < 1e-8);
    const Vector lean(-std::sin(a), 0, std::cos(a));
    const Surface touching = Surface::cone(
        Point(1, 0, -2) + lean * (0.5 / std::tan(a)),
        lean,
        Yv,
        0.5,
        a,
        {0, 2 * Tolerance::PI, -10, 10}
    );
    const Result ruling = surface_surface(
        cylinder.transformed(Xform::rotation_z(0.3)),
        touching.transformed(Xform::rotation_z(0.3)),
        1e-7
    );
    MINI_CHECK(kinds(ruling, {Curve::Kind::Ellipse, Curve::Kind::Line, Curve::Kind::Line}));
    MINI_CHECK(!ruling.curves[0].tangent);
    MINI_CHECK(ruling.curves[1].tangent);
    MINI_CHECK(ruling.curves[2].tangent);
    MINI_CHECK(within(ruling, 1e-8));
    check_upright_and_leaning_cones();
}

MINI_TEST("Intersection Analytic", "Cone Against Its Copy Turned About A Point Of Its Axis") {
    for (double size : {1.0, 1000.0})
        for (double turn : {5.0, 30.0})
            for (double miss : {0.0, 1e-10}) {
                const Surface a = Surface::cone(
                    Point(0, 0, 0),
                    Zv,
                    Yv,
                    2.69 * size,
                    0.2685,
                    {0, 2 * Tolerance::PI, 0, 3.09 * size}
                );
                const Xform there = Xform::translation(miss, 0, 1.6 * size);
                const Xform back = Xform::translation(0, 0, -1.6 * size);
                const Surface b = a.transformed(there * Xform::rotation(Xv, turn, true) * back);

                for (double tolerance : {1e-7, 2e-7}) {
                    const Result r = surface_surface(a, b, tolerance);
                    MINI_CHECK(kinds(r, {Curve::Kind::Ellipse, Curve::Kind::Hyperbola}));
                    MINI_CHECK(within(r, 0.5 * tolerance));
                    MINI_CHECK(worst(a, b, r) < 0.5 * tolerance);
                }
            }
}

MINI_TEST("Intersection Analytic", "Cone Beside Its Copy") {
    const Surface a = Surface::cone(
        Point(0, 0, 0),
        Zv,
        Yv,
        4.0,
        0.66,
        {0, 2 * Tolerance::PI, 0, 20}
    );

    for (double apart : {2e-5, 2e-3, 0.5})
        for (double turn : {0.0, 1.0}) {
            const Xform spin = Xform::rotation_z(turn);
            const Surface beside = a.transformed(Xform::translation(apart, 0, 0.5 * apart) * spin);
            const Surface within_it = a.transformed(
                Xform::translation(0.3 * apart, 0, 2 * apart) * spin
            );
            const Result r = surface_surface(a, beside, 1e-7);
            MINI_CHECK(kinds(r, {Curve::Kind::Hyperbola}));
            MINI_CHECK(within(r, 0.5e-7));
            MINI_CHECK(worst(a, beside, r) < 0.5e-7);
            MINI_CHECK(kinds(surface_surface(a, within_it, 1e-7), {}));
        }
}

/// The cones of zip_ea0000006992revit against its turned copy.
MINI_TEST("Intersection Analytic", "Cones Along Their Rulings") {
    const Vector axis(-std::sin(Tolerance::PI / 36), std::cos(Tolerance::PI / 36), 0);
    const Surface a = Surface::cone(
        Point(0, -61.722, 0),
        Yv,
        Zv,
        46.99,
        Tolerance::PI / 4,
        {-Tolerance::PI, 0, -5.388153673, 5.388153673}
    );
    const Surface b = Surface::cone(
        Point(-1.616042, -61.792558, 0),
        axis,
        Zv,
        46.99,
        Tolerance::PI / 4,
        {0, Tolerance::PI, -5.388153673, 5.388153673}
    );
    const Result r = surface_surface(a, b, 1e-7);
    MINI_CHECK(r.done);
    MINI_CHECK(kinds(r, {Curve::Kind::Nurbs, Curve::Kind::Nurbs}));
    MINI_CHECK(within(r, 1e-8));
    MINI_CHECK(worst(a, b, r) < 1e-8);
    MINI_CHECK(std::abs(r.curves[0].curve.domain().second - 10.886) < 1e-3);
    MINI_CHECK(std::abs(r.curves[1].curve.domain().second - 10.886) < 1e-3);
}

/// Faces 8 and 15 of 00089757_fillet_16 against its copy turned 30 degrees.
MINI_TEST("Intersection Analytic", "Cylinders Touching Where Branches Cross") {
    const Surface a = Surface::cylinder(
        Point(14.5, -4, 0.58),
        Vector(0, 0, -1),
        Vector(0, -1, 0),
        1.0,
        {0, 0.5 * Tolerance::PI, 0, 6}
    );
    const Surface b = Surface::cylinder(
        Point(16.5, -19.090508075688774, -8.5545241084474721),
        Vector(0, 0.86602540378443871, 0.5),
        Vector(-1, 0, 0),
        3.0,
        {-0.5 * Tolerance::PI, 0, 0, 21}
    );
    const Point touch(
        13.5,
        -4,
        -8.5545241084474721 + 0.5 * (19.090508075688774 - 4) / 0.86602540378443871
    );
    const Result r = surface_surface(a, b, 1e-7);
    int ends = 0;

    for (const Section& s : r.curves)
        for (int end = 0; end < 2; ++end) {
            const double t0 = s.curve.domain().first;
            const double t1 = s.curve.domain().second;
            double endpoint = t0;

            if (end != 0)
                endpoint = t1;

            if (s.curve.point_at(endpoint).distance(touch) > 1e-9)
                continue;

            ++ends;

            for (double step : {1e-5, 1e-4}) {
                double t_step = t0 + step;

                if (end != 0)
                    t_step = t1 - step;

                const Point p = s.curve.point_at(t_step);
                const double y = p[1] - touch[1];
                const double w = -0.5 * y + 0.86602540378443871 * (p[2] - touch[2]);
                MINI_CHECK(std::abs(std::sqrt(3.0) * std::abs(y) - std::abs(w)) < 1e-3 * step);
            }
        }

    MINI_CHECK(r.done && ends == 4);
}

/// Faces 4 and 2 of 00288650_chamfer_12 against its turned copy.
MINI_TEST("Intersection Analytic", "Cylinders Touching Where The Sweep Starts") {
    for (int turn = 5; turn < 90; turn += 5) {
        const Surface a = Surface::cylinder(
            Point(-3, 0, 0),
            Xv,
            Zv,
            8,
            {-0.2, 0.2, 0, 6}
        );
        const Surface b = Surface::cylinder(
            Point(0, -3, 7),
            Yv,
            Zv,
            1,
            {-0.5, 0.5, 0, 6}
        )
            .transformed(Xform::rotation_z(turn * Tolerance::PI / 180));
        const Result r = surface_surface(a, b, 1e-7);
        int ends = 0;

        for (const Section& s : r.curves)
            for (double t : {s.curve.domain().first, s.curve.domain().second})
                if (s.curve.point_at(t).distance(Point(0, 0, 8)) < 1e-9)
                    ++ends;

        MINI_CHECK(kinds(
            r,
            {Curve::Kind::Nurbs, Curve::Kind::Nurbs, Curve::Kind::Nurbs, Curve::Kind::Nurbs}
        ));
        MINI_CHECK(ends == 4);
    }
}

MINI_TEST("Intersection Analytic", "Torus Saddle Crossing Not Wrapped Across Cut") {
    const Surface plane = Surface::plane(
        Point(0, 0, 3),
        Zv,
        Xv,
        {-5, 5, -5, 5}
    );
    const Surface torus = Surface::torus(
        Point(0, 0, 2.5),
        Yv * -1.0,
        Xv * -1.0,
        1.0,
        0.5,
        {-0.5 * Tolerance::PI, 0.0, 0.5 * Tolerance::PI, Tolerance::PI}
    );
    const Result r = surface_surface(
        plane,
        torus,
        2e-7,
        1e-13
    );
    int at_saddle = 0;

    for (const Section& s : r.curves)
        for (double t : {s.curve.domain().first, s.curve.domain().second})
            if (s.curve.point_at(t).distance(Point(0, 0, 3)) < 1e-9)
                ++at_saddle;

    MINI_CHECK(r.done && at_saddle == 4);
}

MINI_TEST("Intersection Analytic", "Crossing Equal Cylinders Within Recognition Slack") {
    const Surface a = Surface::cylinder(
        Point(0, 0, 1.5),
        Xv,
        Zv * -1.0,
        1.5,
        {-0.5 * Tolerance::PI, 0.5 * Tolerance::PI, -2, 2}
    );
    const Surface b = Surface::cylinder(
        Point(0, 0, 1.5 + 5e-10),
        Vector(std::cos(0.4), std::sin(0.4), 0),
        Zv * -1.0,
        1.5 + 5e-10,
        {-0.5 * Tolerance::PI, 0.5 * Tolerance::PI, -2, 2}
    );
    const Result r = surface_surface(
        a,
        b,
        2e-7,
        1e-9
    );
    MINI_CHECK(kinds(r, {Curve::Kind::Ellipse, Curve::Kind::Ellipse}) && worst(a, b, r) < 1e-8);
}

MINI_TEST("Intersection Analytic", "Curve Torus Touching") {
    const Surface torus = surface(
        Surface::Kind::Torus,
        Point(0, 0, 0),
        Z,
        3,
        1
    );

    for (double turn : {0.0, 0.9, 2.2}) {
        const Xform motion = Xform::translation(turn, 0.5, -0.2) *
            Xform::rotation(Vector(0.1 + turn, 0.4, 0.7), turn);
        const Surface t = torus.transformed(motion);
        const std::vector<Curve> curves = {
            Curve::circle(
                Point(5.5, 0, 0),
                Xv * -1.0,
                Yv,
                1.5
            ),
            Curve::ellipse(
                Point(6.5, 0, 0),
                Xv * -1.0,
                Yv,
                2.5,
                1.1
            ),
            Curve::line(
                Point(4, -3, -1.5),
                Vector(0, 2, 1),
                0,
                8
            )
        };

        for (const Curve& c : curves) {
            const Result touch = curve_surface(c.transformed(motion), t, 1e-7);
            MINI_CHECK(touch.done);
            MINI_CHECK(touch.points.size() == 1);
            MINI_CHECK(touch.points[0].tangent);
            MINI_CHECK(touch.points[0].point.distance(Point(4, 0, 0).transformed(motion)) < 1e-6);
        }

        const Result crossing = curve_surface(
            Curve::circle(
                Point(5.5 - 1e-5, 0, 0),
                Xv * -1.0,
                Yv,
                1.5
            )
                .transformed(motion),
            t,
            1e-7
        );
        MINI_CHECK(crossing.points.size() == 2);
        MINI_CHECK(!crossing.points[0].tangent);
        MINI_CHECK(!crossing.points[1].tangent);
        MINI_CHECK(crossing.points[0].point.distance(crossing.points[1].point) < 0.02);
    }
}

MINI_TEST("Intersection Analytic", "Curve Torus Crossings") {
    for (double minor : {1.0, 0.02})
        for (int i = 0; i < 90; ++i) {
            const Surface torus = surface(
                Surface::Kind::Torus,
                Point(0.2, 0.1, -0.3),
                Point(std::sin(i), 0.4, std::cos(i)),
                3,
                minor
            );
            const Vector x = Vector(std::sin(1.3 * i), std::cos(1.3 * i), std::sin(2.1 * i))
                .normalized();
            const Vector y = x.cross(Vector(0.2, std::cos(0.7 * i), 0.9)).normalized();
            const Point o(
                1.5 * std::sin(2.9 * i),
                1.5 * std::cos(1.9 * i),
                0.8 * std::sin(0.3 * i)
            );
            const Curve c = curve_of_kind(
                i % 3,
                o,
                x,
                y
            );
            const Result r = curve_surface(c, torus, 1e-7);
            const int n = 40000;
            const double t0 = c.domain().first;
            const double t1 = c.domain().second;
            size_t crossings = 0;
            bool held = true;

            for (int k = 0; k < n; ++k) {
                const double a = t0 + (t1 - t0) * k / n;
                const double b = t0 + (t1 - t0) * (k + 1) / n;

                if (outside(torus, minor, c.point_at(a)) != outside(torus, minor, c.point_at(b))) {
                    ++crossings;
                    held = held && hits_between(r, a, b) == 1;
                }
            }

            MINI_CHECK(r.done && held && r.points.size() == crossings);
        }
}

MINI_TEST("Intersection Analytic", "Curve Surface") {
    const Surface sphere = surface(
        Surface::Kind::Sphere,
        Point(0, 0, 0),
        Z,
        2
    );
    const Surface cylinder = surface(
        Surface::Kind::Cylinder,
        Point(0, 0, 0),
        Z,
        1
    );
    const Surface plane = surface(Surface::Kind::Plane, Point(0, 0, 0), Z);
    const Surface torus = surface(
        Surface::Kind::Torus,
        Point(0, 0, 0),
        Z,
        3,
        1
    );
    check_line_surface_analytic(sphere, cylinder, torus);
    const Curve circle = Curve::circle(
        Point(0, 0, 0),
        Xv,
        Yv,
        1.5
    );
    const Curve upright = Curve::circle(
        Point(0, 0, 0),
        Xv,
        Zv,
        1.5
    );
    MINI_CHECK(curve_surface(circle, plane, 1e-7).coincident == 1);
    MINI_CHECK(curve_surface(upright, plane, 1e-7).points.size() == 2);
    const Result on_cylinder = curve_surface(upright, cylinder, 1e-7);
    MINI_CHECK(on_cylinder.points.size() == 4);
    MINI_CHECK(std::abs(cylinder.distance(on_cylinder.points[0].point)) < 1e-12);
    const Curve ellipse = Curve::ellipse(
        Point(0, 0, 0),
        Xv,
        Yv,
        3,
        1
    );
    MINI_CHECK(curve_surface(ellipse, sphere, 1e-7).points.size() == 4);
    MINI_CHECK(curve_surface(ellipse, cylinder, 1e-7).points.size() == 2);
    MINI_CHECK(curve_surface(ellipse, cylinder, 1e-7).points[0].tangent);
    const NurbsCurve freeform = NurbsCurve::create(false, 1, {Point(0, 0, 0), Point(1, 1, 1)});
    MINI_CHECK(!curve_surface(Curve(freeform), plane, 1e-7).done);
}

MINI_TEST("Intersection Analytic", "Shifted Quadric And Far Origin") {
    const Surface cyl = surface(
        Surface::Kind::Cylinder,
        Point(0, 0, 1e7),
        Z,
        2500.0
    );
    const Result line_hits = curve_surface(
        Curve::line(
            Point(-5000, 1000, 0),
            Xv,
            -1e4,
            1e4
        ),
        cyl,
        1e-4
    );
    MINI_CHECK(line_hits.done && line_hits.points.size() == 2);

    for (const Hit& h : line_hits.points)
        MINI_CHECK(cyl.distance(h.point) < 1e-9);

    const Result arc_hits = curve_surface(
        Curve::circle(
            Point(0, 0, 0),
            Xv,
            Zv,
            3000.0
        ),
        cyl,
        1e-4
    );
    MINI_CHECK(arc_hits.done && arc_hits.points.size() == 4);

    for (const Hit& h : arc_hits.points)
        MINI_CHECK(cyl.distance(h.point) < 1e-9);

    const double s = std::sin(Tolerance::PI / 6);
    const double c = std::cos(Tolerance::PI / 6);
    const Surface cone = Surface::cone(
        Point(0, 0, 0),
        Zv,
        Xv,
        100.0,
        Tolerance::PI / 6,
        {0, 2 * Tolerance::PI, -200, 200}
    );
    const Result ruling = curve_surface(
        Curve::line(
            Point(100 + 1e5 * s, 0, 1e5 * c),
            Vector(s, 0, c),
            -2e5,
            2e5
        ),
        cone,
        1e-7
    );
    MINI_CHECK(ruling.done && ruling.coincident == 1);
}

MINI_TEST("Intersection Analytic", "Section Starting Off The Surfaces") {
    const Surface cylinder = Surface::cylinder(
        Point(1.8104298603195801, -83.362577624347793, 12.7552824160811),
        Vector(1, 0, 0),
        Vector(0, 1, 0),
        6.0,
        {-0.080162218203702729, 1.6509585449985993, -27.129198042142882, -0.56352273229097982}
    );
    const double tilt = Tolerance::PI / 36 + 1e-13;
    const Surface cone = Surface::cone(
        Point(3.0421886230338906, -43.852623916521395, 50.000000000000099),
        Vector(std::cos(tilt), std::sin(tilt), 0),
        Vector(-std::sin(tilt), std::cos(tilt), 0),
        49.003805301908301,
        0.087266462599999831,
        {1.5707963267948823, 5.4260638166535147, -48.358329529132547, -0.087488663525924618}
    );
    const Result r = surface_surface(cylinder, cone, 3e-7);
    MINI_CHECK(!r.done);
    MINI_CHECK(!r.curves.empty());
    MINI_CHECK(heaviest(r) < 1000);
}

MINI_TEST("Intersection Analytic", "Plane Tangent To Sphere With Far Origin") {
    const Surface plane = Surface::plane(
        Point(0.0, 50.8, 25.4),
        Vector(-1.0, 0.0, 0.0),
        Vector(0.0, 1.0, 0.0)
    );
    const Surface sphere = Surface::sphere(
        Point(15.24, 20.32, 10.16),
        Vector(0.0, 0.0, 1.0),
        Vector(1.0, 0.0, 0.0),
        15.24
    );
    const Point touch(0.0, 20.32, 10.16);

    for (double turn : {0.0, 0.5, 1.4, 2.3, 3.7, 5.0}) {
        const Xform motion = Xform::translation(110.0 * turn, -180.0, 12.5) *
            Xform::rotation(Vector(0.3, -0.5 + 0.2 * turn, 0.8), turn);
        const Result r = surface_surface(
            plane.transformed(motion),
            sphere.transformed(motion),
            1e-7
        );
        MINI_CHECK(r.done && kinds(r, {}, 1));

        if (!r.points.empty()) {
            MINI_CHECK(r.points[0].tangent);
            MINI_CHECK(r.points[0].point.distance(touch.transformed(motion)) < 1e-7);
        }
    }
}

MINI_TEST("Intersection Analytic", "Sweep Section Split At Grazing Periodic Seam") {
    const double pi = Tolerance::PI;
    const Surface cyl = Surface::cylinder(
        Point(0.0, -88.0, -7.0),
        Vector(1.0, 0.0, 0.0),
        Vector(0.0, 1.0, 0.0),
        8.0,
        {0.0, 2.0 * pi, -15.6, 15.6}
    );
    const Surface sph = Surface::sphere(
        Point(-30.0, -80.0, -21.0),
        Vector(0.0, 0.0, 1.0),
        Vector(1.0, 0.0, 0.0),
        21.0,
        {0.0, 2.0 * pi, -0.5 * pi, 0.5 * pi}
    );
    const Point graze(-30.0 + std::sqrt(245.0), -80.0, -7.0);

    for (double turn : {0.0, 0.6, 1.5, 2.4, 3.9, 5.2}) {
        const Xform motion = Xform::translation(15.0 * turn, -12.0, 8.0) *
            Xform::rotation(Vector(0.5, -0.3 + 0.2 * turn, 0.7), turn);
        const Surface a = cyl.transformed(motion);
        const Surface b = sph.transformed(motion);
        const Result r = surface_surface(a, b, 1e-7);
        const Point target = graze.transformed(motion);
        MINI_CHECK(r.done && r.curves.size() >= 2 && within(r, 1e-8));
        int hits = 0;

        for (const Section& s : r.curves) {
            const std::pair<double, double> dom = s.curve.domain();

            if (s.curve.point_at(dom.first).distance(target) < 1e-8)
                ++hits;

            if (s.curve.point_at(dom.second).distance(target) < 1e-8)
                ++hits;
        }

        MINI_CHECK(hits == 2);
    }
}
