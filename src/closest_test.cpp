#include "mini_test.h"
#include "aabb.h"
#include "closest.h"
#include "line.h"
#include "mesh.h"
#include "nurbscurve.h"
#include "nurbssurface.h"
#include "point.h"
#include "pointcloud.h"
#include "polyline.h"
#include "primitives.h"
#include "tolerance.h"
#include "xform.h"
#include <array>
#include <cmath>
#include <limits>
#include <tuple>

using namespace laika_cpp::mini_test;

namespace laika_cpp {

MINI_TEST("Closest", "Curve Point") {
    // using laika_cpp::Closest;
    // using laika_cpp::NurbsCurve;
    // using laika_cpp::Point;

    const std::vector<Point> pts = {
        Point(0.0, 0.0, 0.0),
        Point(1.0, 2.0, 0.0),
        Point(3.0, 2.0, 0.0),
        Point(4.0, 0.0, 0.0),
    };
    const NurbsCurve crv = NurbsCurve::create(false, 3, pts);

    double t = 0.0;
    double dist = 0.0;
    std::tie(t, dist) = Closest::curve_point(crv, Point(2.0, 3.0, 0.0));

    MINI_CHECK(dist < 1.6);

    const Point cp = crv.point_at(t);

    MINI_CHECK(TOLERANCE.is_close(cp.distance(Point(2.0, 3.0, 0.0)), dist));

    const double dist2 = Closest::curve_point(crv, Point(0.0, 0.0, 0.0)).second;

    MINI_CHECK(dist2 < 0.01);
}

MINI_TEST("Closest", "Curve Point On A Straight Piece") {
    // using laika_cpp::Closest;
    // using laika_cpp::NurbsCurve;
    // using laika_cpp::Point;

    NurbsCurve crv = NurbsCurve::create(
        false,
        1,
        {Point(2000.0, 0.0, 0.0), Point(2004.0, 3.0, 0.0)}
    );

    MINI_CHECK(crv.set_domain(2.0, 12.0));

    double t = 0.0;
    double dist = 0.0;
    std::tie(t, dist) = Closest::curve_point(crv, Point(2002.0 - 3.0, 1.5 + 4.0, 0.0));

    MINI_CHECK(t == 7.0 && std::abs(dist - 5.0) < 1e-12);

    std::tie(t, dist) = Closest::curve_point(crv, Point(1990.0, 0.0, 1.0));

    MINI_CHECK(t == 2.0 && std::abs(dist - std::sqrt(101.0)) < 1e-12);

    std::tie(t, dist) = Closest::curve_point(crv, Point(2010.0, 3.0, 0.0));

    MINI_CHECK(t == 12.0 && std::abs(dist - 6.0) < 1e-12);

    std::tie(t, dist) = Closest::curve_point(
        crv,
        Point(2002.0, 1.5, 0.0),
        8.0,
        10.0
    );

    MINI_CHECK(t == 8.0 && std::abs(dist - 0.5) < 1e-12);

    NurbsCurve tiny = NurbsCurve::create(false, 1, {Point(0.0, 0.0, 0.0), Point(1e-6, 0.0, 0.0)});

    MINI_CHECK(tiny.set_domain(0.0, 1.0));
    MINI_CHECK(std::abs(Closest::curve_point(tiny, Point(2.6e-7, 1e-7, 0.0)).first - 0.26) < 1e-12);
}

MINI_TEST("Closest", "Curve Curve") {
    // using laika_cpp::Closest;
    // using laika_cpp::NurbsCurve;
    // using laika_cpp::Point;

    const NurbsCurve curve0 = NurbsCurve::create(
        false,
        1,
        {Point(0.0, 0.0, 0.0), Point(10.0, 0.0, 0.0)}
    );
    const NurbsCurve curve1 = NurbsCurve::create(
        false,
        1,
        {Point(5.0, -5.0, 1.0), Point(5.0, 5.0, 1.0)}
    );

    double u = 0.0;
    double v = 0.0;
    double dist = 0.0;
    std::tie(u, v, dist) = Closest::curve_curve(curve0, curve1);
    const Point p0 = curve0.point_at(u);
    const Point p1 = curve1.point_at(v);

    MINI_CHECK(TOLERANCE.is_close(dist, 1.0));
    MINI_CHECK(TOLERANCE.is_close(p0[0], 5.0));
    MINI_CHECK(TOLERANCE.is_close(p1[1], 0.0));
    MINI_CHECK(TOLERANCE.is_close(p0.distance(p1), dist));
}

MINI_TEST("Closest", "Curve Curve Held At An End Or Swinging At A Kink") {
    const NurbsCurve line = NurbsCurve::create(false, 1, {{0, 0, 0}, {1, 0, 0}});
    const NurbsCurve arc = NurbsCurve::create(false, 2, {{2, 1, 0}, {1.5, 0, 0}, {2, -1, 0}});
    double u = 0.0;
    double v = 0.0;
    double dist = 0.0;
    std::tie(u, v, dist) = Closest::curve_curve(line, arc);

    MINI_CHECK(u == line.domain_end());
    MINI_CHECK(TOLERANCE.is_close(dist, 0.75));
    MINI_CHECK(arc.point_at(v).distance(Point(1.75, 0, 0)) < 1e-9);

    const NurbsCurve kinked = NurbsCurve::create(false, 1, {{-1, 1, 0}, {0, 0, 0}, {1, 1, 0}});
    const NurbsCurve below = NurbsCurve::create(false, 1, {{-1.5, -1, 0}, {1.5, -1, 0}});
    std::tie(u, v, dist) = Closest::curve_curve(kinked, below);

    MINI_CHECK(kinked.point_at(u).distance(Point(0, 0, 0)) < 1e-9);
    MINI_CHECK(dist > 1.0 - 1e-12);
    MINI_CHECK(dist < 1.2);
    MINI_CHECK(std::abs(kinked.point_at(u).distance(below.point_at(v)) - dist) < 1e-12);
}

MINI_TEST("Closest", "Line Point") {
    // using laika_cpp::Closest;
    // using laika_cpp::Line;
    // using laika_cpp::Point;

    const Line line(
        0.0,
        0.0,
        0.0,
        10.0,
        0.0,
        0.0
    );

    Point cp1;
    double t1 = 0.0;
    double d1 = 0.0;
    std::tie(cp1, t1, d1) = Closest::line_point(line, Point(5.0, 5.0, 0.0));

    MINI_CHECK(TOLERANCE.is_close(cp1[0], 5.0));
    MINI_CHECK(TOLERANCE.is_close(cp1[1], 0.0));
    MINI_CHECK(TOLERANCE.is_close(t1, 0.5));
    MINI_CHECK(TOLERANCE.is_close(d1, 5.0));

    Point cp2;
    double t2 = 0.0;
    double d2 = 0.0;
    std::tie(cp2, t2, d2) = Closest::line_point(line, Point(-5.0, 0.0, 0.0));

    MINI_CHECK(TOLERANCE.is_close(cp2[0], 0.0));
    MINI_CHECK(TOLERANCE.is_close(t2, 0.0));
    MINI_CHECK(TOLERANCE.is_close(d2, 5.0));

    Point cp3;
    double t3 = 0.0;
    double d3 = 0.0;
    std::tie(cp3, t3, d3) = Closest::line_point(line, Point(15.0, 0.0, 0.0));

    MINI_CHECK(TOLERANCE.is_close(cp3[0], 10.0));
    MINI_CHECK(TOLERANCE.is_close(t3, 1.0));
    MINI_CHECK(TOLERANCE.is_close(d3, 5.0));
}

MINI_TEST("Closest", "Polyline Point") {
    // using laika_cpp::Closest;
    // using laika_cpp::Polyline;
    // using laika_cpp::Point;

    const Polyline pl({
        Point(0.0, 0.0, 0.0),
        Point(10.0, 0.0, 0.0),
        Point(10.0, 10.0, 0.0),
    });

    const double d1 = std::get<2>(Closest::polyline_point(pl, Point(5.0, 5.0, 0.0)));

    MINI_CHECK(TOLERANCE.is_close(d1, 5.0));

    Point cp2;
    double d2 = 0.0;
    std::tie(cp2, std::ignore, d2) = Closest::polyline_point(pl, Point(10.0, 5.0, 0.0));

    MINI_CHECK(TOLERANCE.is_close(cp2[0], 10.0));
    MINI_CHECK(TOLERANCE.is_close(cp2[1], 5.0));
    MINI_CHECK(TOLERANCE.is_close(d2, 0.0));
}

MINI_TEST("Closest", "Surface Point") {
    // using laika_cpp::Closest;
    // using laika_cpp::NurbsSurface;
    // using laika_cpp::Point;

    const std::vector<Point> pts = {
        Point(0.0, 0.0, 0.0),
        Point(1.0, 0.0, 0.0),
        Point(2.0, 0.0, 0.0),
        Point(3.0, 0.0, 0.0),
        Point(0.0, 1.0, 0.0),
        Point(1.0, 1.0, 1.0),
        Point(2.0, 1.0, 1.0),
        Point(3.0, 1.0, 0.0),
        Point(0.0, 2.0, 0.0),
        Point(1.0, 2.0, 1.0),
        Point(2.0, 2.0, 1.0),
        Point(3.0, 2.0, 0.0),
        Point(0.0, 3.0, 0.0),
        Point(1.0, 3.0, 0.0),
        Point(2.0, 3.0, 0.0),
        Point(3.0, 3.0, 0.0),
    };
    const NurbsSurface srf = NurbsSurface::create(
        false,
        false,
        3,
        3,
        4,
        4,
        pts
    );

    double u = 0.0;
    double v = 0.0;
    double dist = 0.0;
    std::tie(u, v, dist) = Closest::surface_point(srf, Point(1.5, 1.5, 2.0));

    MINI_CHECK(dist < 1.5);

    const Point cp = srf.point_at(u, v);

    MINI_CHECK(TOLERANCE.is_close(cp.distance(Point(1.5, 1.5, 2.0)), dist));

    const double dist2 = std::get<2>(Closest::surface_point(srf, Point(0.0, 0.0, 0.0)));

    MINI_CHECK(dist2 < 0.01);
}

MINI_TEST("Closest", "Surface Point On A Flat Patch") {
    // using laika_cpp::Closest;
    // using laika_cpp::NurbsSurface;
    // using laika_cpp::Point;

    NurbsSurface srf = NurbsSurface::create(
        false,
        false,
        1,
        1,
        2,
        2,
        {
            Point(2000.0, 0.0, 5.0),
            Point(2000.0, 2.0, 5.0),
            Point(2004.0, 0.0, 5.0),
            Point(2004.0, 2.0, 5.0)
        }
    );

    MINI_CHECK(srf.set_domain(0, 10.0, 18.0) && srf.set_domain(1, -1.0, 1.0));

    double u = 0.0;
    double v = 0.0;
    double dist = 0.0;
    std::tie(u, v, dist) = Closest::surface_point(srf, Point(2001.0, 1.5, 8.0));

    MINI_CHECK(u == 12.0 && v == 0.5 && dist == 3.0);

    std::tie(u, v, dist) = Closest::surface_point(srf, Point(2007.0, -4.0, 5.0));

    MINI_CHECK(u == 18.0 && v == -1.0 && dist == 5.0);

    std::tie(u, v, dist) = Closest::surface_point(
        srf,
        Point(2001.0, 1.5, 5.0),
        14.0,
        16.0,
        0.75,
        1.0
    );

    MINI_CHECK(u == 14.0 && v == 0.75 && std::abs(dist - std::sqrt(1.0625)) < 1e-12);

    const NurbsSurface tiny = NurbsSurface::create(
        false,
        false,
        1,
        1,
        2,
        2,
        {Point(0.0, 0.0, 0.0), Point(0.0, 1e-4, 0.0), Point(1e-4, 0.0, 0.0), Point(1e-4, 1e-4, 0.0)}
    );
    std::tie(u, v, dist) = Closest::surface_point(tiny, Point(2.6e-5, 7.3e-5, 1e-5));

    MINI_CHECK(
        std::abs(u - 0.26) < 1e-12 && std::abs(v - 0.73) < 1e-12 && std::abs(dist - 1e-5) < 1e-15
    );
}

MINI_TEST("Closest", "Surface Point Beside A Closed Seam") {
    const NurbsSurface cylinder = Primitives::cylinder_surface(
        0.0,
        0.0,
        -1.0,
        0.5,
        2.0
    );

    for (int i = 0; i <= 256; ++i) {
        const Point point = cylinder.point_at(4.0 * i / 256.0, 0.5);

        MINI_CHECK(std::get<2>(Closest::surface_point(cylinder, point)) < 1e-9);
    }
}

namespace {

void check_cylinder_pcurves(
    const std::vector<NurbsCurve>& pcurves,
    double u0,
    double u1,
    double v0,
    double v1
) {

    int on_border = 0;
    bool inside = true;

    for (const NurbsCurve& pcurve : pcurves) {
        MINI_CHECK(pcurve.is_valid());

        for (double e : {0.0, 1.0}) {
            const Point p2 = pcurve.point_at(e);

            if (std::abs(p2[0] - u0) < 1e-9 || std::abs(p2[0] - u1) < 1e-9)
                on_border += 1;
        }

        for (int i = 0; i < 17; i++) {
            const Point p2 = pcurve.point_at(i / 16.0);

            if (p2[0] < u0 - 1e-6 || p2[0] > u1 + 1e-6 || p2[1] < v0 - 1e-6 || p2[1] > v1 + 1e-6)
                inside = false;
        }
    }

    MINI_CHECK(on_border == 2);
    MINI_CHECK(inside);
}

}

MINI_TEST("Closest", "Surface Curve") {
    // using laika_cpp::Closest;
    // using laika_cpp::NurbsCurve;
    // using laika_cpp::Point;
    // using laika_cpp::Primitives;
    // using laika_cpp::NurbsSurface;

    const NurbsSurface cyl = Primitives::cylinder_surface(
        0.0,
        0.0,
        0.0,
        1.0,
        4.0
    );
    double u0 = 0.0;
    double u1 = 0.0;
    double v0 = 0.0;
    double v1 = 0.0;
    std::tie(u0, u1) = cyl.domain(0);
    std::tie(v0, v1) = cyl.domain(1);
    const Point ps = cyl.point_at(u0, 0.5);
    const double seam_ang = std::atan2(ps[1], ps[0]);
    std::vector<Point> crv_pts;

    for (int i = 0; i < 21; i++) {
        const double a = seam_ang - 0.8 + 1.6 * i / 20.0;
        const double z = 1.0 + 2.0 * i / 20.0;
        crv_pts.push_back(Point(std::cos(a), std::sin(a), z));
    }

    const NurbsCurve crv = NurbsCurve::create_interpolated(crv_pts);
    const std::vector<NurbsCurve> pcurves = Closest::surface_curve(cyl, crv);

    MINI_CHECK(pcurves.size() == 2);

    check_cylinder_pcurves(
        pcurves,
        u0,
        u1,
        v0,
        v1
    );

    const NurbsCurve off = NurbsCurve::create(
        false,
        1,
        {Point(20.0, 20.0, 20.0), Point(30.0, 30.0, 30.0)}
    );

    MINI_CHECK(Closest::surface_curve(cyl, off).size() == 0);
}

MINI_TEST("Closest", "Mesh Point") {
    // using laika_cpp::Closest;
    // using laika_cpp::Primitives;
    // using laika_cpp::Point;
    // using laika_cpp::Mesh;

    const Mesh m = Primitives::cube(2.0);

    Point cp1;
    double d1 = 0.0;
    std::tie(cp1, std::ignore, d1) = Closest::mesh_point(m, Point(0.0, 0.0, 2.0));

    MINI_CHECK(TOLERANCE.is_close(cp1[2], 1.0));
    MINI_CHECK(TOLERANCE.is_close(d1, 1.0));

    const double d2 = std::get<2>(Closest::mesh_point(m, Point(1.0, 1.0, 1.0)));

    MINI_CHECK(TOLERANCE.is_close(d2, 0.0));
}

MINI_TEST("Closest", "Mesh Point AABB") {
    // using laika_cpp::Closest;
    // using laika_cpp::Primitives;
    // using laika_cpp::Point;
    // using laika_cpp::Mesh;

    const Mesh m = Primitives::cube(2.0);

    Point cp1;
    double d1 = 0.0;
    std::tie(cp1, std::ignore, d1) = Closest::mesh_point_aabb(m, Point(0.0, 0.0, 2.0));

    MINI_CHECK(TOLERANCE.is_close(cp1[2], 1.0));
    MINI_CHECK(TOLERANCE.is_close(d1, 1.0));

    const double d2 = std::get<2>(Closest::mesh_point_aabb(m, Point(1.0, 1.0, 1.0)));

    MINI_CHECK(TOLERANCE.is_close(d2, 0.0));
}

MINI_TEST("Closest", "Pointcloud Point") {
    // using laika_cpp::Closest;
    // using laika_cpp::PointCloud;
    // using laika_cpp::Point;

    const PointCloud pc(
        {
            Point(0.0, 0.0, 0.0),
            Point(5.0, 0.0, 0.0),
            Point(10.0, 0.0, 0.0),
            Point(10.0, 10.0, 0.0),
        },
        {},
        {}
    );

    Point cp1;
    size_t i1 = 0;
    double d1 = 0.0;
    std::tie(cp1, i1, d1) = Closest::pointcloud_point(pc, Point(4.0, 0.0, 0.0));

    MINI_CHECK(TOLERANCE.is_close(cp1[0], 5.0));
    MINI_CHECK(i1 == 1);
    MINI_CHECK(TOLERANCE.is_close(d1, 1.0));

    size_t i2 = 0;
    double d2 = 0.0;
    std::tie(std::ignore, i2, d2) = Closest::pointcloud_point(pc, Point(10.0, 10.0, 0.0));

    MINI_CHECK(TOLERANCE.is_close(d2, 0.0));
    MINI_CHECK(i2 == 3);
}

MINI_TEST("Closest", "Pointcloud Point SpatialKDTree") {
    // using laika_cpp::Closest;
    // using laika_cpp::PointCloud;
    // using laika_cpp::Point;

    const PointCloud pc(
        {
            Point(0.0, 0.0, 0.0),
            Point(5.0, 0.0, 0.0),
            Point(10.0, 0.0, 0.0),
            Point(10.0, 10.0, 0.0),
        },
        {},
        {}
    );

    Point cp1;
    size_t i1 = 0;
    double d1 = 0.0;
    std::tie(cp1, i1, d1) = Closest::pointcloud_point_kdtree(pc, Point(4.0, 0.0, 0.0));

    MINI_CHECK(TOLERANCE.is_close(cp1[0], 5.0));
    MINI_CHECK(i1 == 1);
    MINI_CHECK(TOLERANCE.is_close(d1, 1.0));

    size_t i2 = 0;
    double d2 = 0.0;
    std::tie(std::ignore, i2, d2) = Closest::pointcloud_point_kdtree(pc, Point(10.0, 10.0, 0.0));

    MINI_CHECK(TOLERANCE.is_close(d2, 0.0));
    MINI_CHECK(i2 == 3);
}

MINI_TEST("Closest", "Lines Closest") {
    // using laika_cpp::Closest;
    // using laika_cpp::Line;

    const std::vector<Line> lines = {
        Line(
            0.0,
            0.0,
            0.0,
            5.0,
            0.0,
            0.0
        ),
        Line(
            5.0,
            0.0,
            0.0,
            10.0,
            0.0,
            0.0
        ),
        Line(
            100.0,
            0.0,
            0.0,
            110.0,
            0.0,
            0.0
        ),
    };

    const std::vector<std::pair<size_t, size_t>> pairs = Closest::lines_closest(lines, 0.01);

    MINI_CHECK(pairs.size() == 1);
    MINI_CHECK(pairs[0].first == 0);
    MINI_CHECK(pairs[0].second == 1);
}

MINI_TEST("Closest", "Polylines Closest") {
    // using laika_cpp::Closest;
    // using laika_cpp::Polyline;
    // using laika_cpp::Point;

    const std::vector<Polyline> pls = {
        Polyline({Point(0.0, 0.0, 0.0), Point(5.0, 0.0, 0.0)}),
        Polyline({Point(5.0, 0.0, 0.0), Point(10.0, 0.0, 0.0)}),
        Polyline({Point(100.0, 0.0, 0.0), Point(110.0, 0.0, 0.0)}),
    };

    const std::vector<std::pair<size_t, size_t>> pairs = Closest::polylines_closest(pls, 0.01);

    MINI_CHECK(pairs.size() == 1);
    MINI_CHECK(pairs[0].first == 0);
    MINI_CHECK(pairs[0].second == 1);
}

MINI_TEST("Closest", "Nurbscurves Closest") {
    // using laika_cpp::Closest;
    // using laika_cpp::NurbsCurve;
    // using laika_cpp::Point;

    const std::vector<NurbsCurve> curves = {
        NurbsCurve::create(false, 1, {Point(0.0, 0.0, 0.0), Point(5.0, 0.0, 0.0)}),
        NurbsCurve::create(false, 1, {Point(5.0, 0.0, 0.0), Point(10.0, 0.0, 0.0)}),
        NurbsCurve::create(false, 1, {Point(100.0, 0.0, 0.0), Point(110.0, 0.0, 0.0)}),
    };

    const std::vector<std::pair<size_t, size_t>> pairs = Closest::nurbscurves_closest(curves, 0.01);

    MINI_CHECK(pairs.size() == 1);
    MINI_CHECK(pairs[0].first == 0);
    MINI_CHECK(pairs[0].second == 1);
}

MINI_TEST("Closest", "Surface Of Many Turns") {
    std::vector<Point> points;

    for (int i = 0; i < 2; ++i)
        for (int j = 0; j <= 40; ++j)
            points.push_back(Point(
                (4 + 2 * i) * std::cos(0.25 * Tolerance::PI * j),
                (4 + 2 * i) * std::sin(0.25 * Tolerance::PI * j),
                0.25 * j
            ));

    const NurbsSurface s = NurbsSurface::create(
        false,
        false,
        1,
        3,
        2,
        41,
        points
    );
    const std::pair<double, double> u = s.domain(0);
    const std::pair<double, double> v = s.domain(1);
    double worst = 0.0;

    for (int i = 1; i < 200; ++i) {
        const Point p = s.point_at(
            0.5 * (u.first + u.second),
            v.first + (v.second - v.first) * i / 200.0
        );
        worst = std::max(worst, s.closest_point(p).distance(p));
    }

    MINI_CHECK(worst < 1e-6);
}

MINI_TEST("Closest", "Boxes Closest") {
    // using laika_cpp::AABB;
    // using laika_cpp::Closest;

    const std::vector<AABB> boxes = {
        AABB(
            0.0,
            0.0,
            0.0,
            1.0,
            1.0,
            1.0
        ),
        AABB(
            2.0,
            0.0,
            0.0,
            1.0,
            1.0,
            1.0
        ),
        AABB(
            20.0,
            0.0,
            0.0,
            1.0,
            1.0,
            1.0
        ),
    };

    const std::vector<std::pair<size_t, size_t>> pairs = Closest::boxes_closest(boxes, 0.01);

    MINI_CHECK(pairs.size() == 1);
    MINI_CHECK(pairs[0].first == 0);
    MINI_CHECK(pairs[0].second == 1);
    MINI_CHECK(Closest::boxes_closest(boxes, -0.01).empty());
}

MINI_TEST("Closest", "Closed Curve Near Seam End") {
    std::vector<Point> pts;

    for (int i = 0; i <= 32; ++i) {
        const double a = Tolerance::TWO_PI * (i % 32) / 32.0;
        pts.push_back(Point(20.0 * std::cos(a), 18.0 * std::sin(a), 0.0));
    }

    const NurbsCurve c = NurbsCurve::create(false, 3, pts);
    const double t0 = c.domain_start();
    const double t1 = c.domain_end();
    const double target = t1 - 0.00025 * (t1 - t0);
    const Point p = c.point_at(target);
    double t = 0.0;
    double d = 0.0;
    std::tie(t, d) = Closest::curve_point(c, p);

    MINI_CHECK(d < 1e-8);
    MINI_CHECK(std::abs(t - target) < 1e-6 * (t1 - t0));
}

MINI_TEST("Closest", "Closed Curve Shifted Domain Near Seam Start") {
    std::vector<Point> pts;

    for (int i = 0; i < 22; ++i) {
        const double a = Tolerance::TWO_PI * i / 21.0;
        pts.push_back(Point(160.0 * std::cos(a), 160.0 * std::sin(a), 0.0));
    }

    pts.back() = pts.front();
    NurbsCurve c = NurbsCurve::create(false, 3, pts);

    MINI_CHECK(c.set_domain(2.848630236469e-14, 1005.309649149));

    const double target = 0.617;
    const Point p = c.point_at(target);
    double t = 0.0;
    double d = 0.0;
    std::tie(t, d) = Closest::curve_point(c, p);

    MINI_CHECK(d < 1e-8);
    MINI_CHECK(std::abs(t - target) < 1e-6);
}

MINI_TEST("Closest", "Scaled Surface And Curve Curve") {
    NurbsSurface cyl = Primitives::cylinder_surface(
        0.0,
        0.0,
        0.0,
        1.0,
        2.0
    );
    cyl.set_domain(0, 0.0, 80.0);
    cyl.set_domain(1, -3.0, 76.0);
    cyl.transform(Xform::scale_uniform(Point(0, 0, 0), 1e-3));
    const double a = 0.713;
    const Point q(1.5e-3 * std::cos(a), 1.5e-3 * std::sin(a), 0.7e-3);
    double u = 0.0;
    double v = 0.0;
    double ds = 0.0;
    std::tie(u, v, ds) = Closest::surface_point(cyl, q);

    MINI_CHECK(std::abs(ds - 0.5e-3) < 1e-12);

    const Point foot(1e-3 * std::cos(a), 1e-3 * std::sin(a), 0.7e-3);

    MINI_CHECK(cyl.point_at(u, v).distance(foot) < 1e-11);

    std::vector<Point> pts0;
    std::vector<Point> pts1;
    std::vector<Point> ref0;
    std::vector<Point> ref1;

    for (int i = -4; i <= 4; ++i) {
        const double t = 0.25 * i;
        pts0.push_back(Point(t * 1e-3, 0.0, 0.2e-3 * t * t * t));
        pts1.push_back(Point(0.0, t * 1e-3, 0.5e-3 + 0.2e-3 * t * t * t));
        ref0.push_back(Point(t, 0.0, 0.2 * t * t * t));
        ref1.push_back(Point(0.0, t, 0.5 + 0.2 * t * t * t));
    }

    NurbsCurve c0 = NurbsCurve::create(false, 3, pts0);
    NurbsCurve c1 = NurbsCurve::create(false, 3, pts1);
    NurbsCurve r0 = NurbsCurve::create(false, 3, ref0);
    NurbsCurve r1 = NurbsCurve::create(false, 3, ref1);
    c0.set_domain(0.0, 100.0);
    c1.set_domain(0.0, 100.0);
    r0.set_domain(0.0, 100.0);
    r1.set_domain(0.0, 100.0);
    double u0 = 0.0;
    double u1 = 0.0;
    double dcc = 0.0;
    double ru0 = 0.0;
    double ru1 = 0.0;
    double rdcc = 0.0;
    std::tie(u0, u1, dcc) = Closest::curve_curve(c0, c1);
    std::tie(ru0, ru1, rdcc) = Closest::curve_curve(r0, r1);

    MINI_CHECK(dcc > 0.4e-3 && dcc < 0.5e-3);
    MINI_CHECK(std::abs(dcc - 1e-3 * rdcc) < 1e-13);
    MINI_CHECK(std::abs(u0 - ru0) < 1e-8 && std::abs(u1 - ru1) < 1e-8);
}


MINI_TEST("Closest", "Surface Seeds Skip Patches The Distance Runs Through") {
    std::vector<Point> points;

    for (int i = 0; i < 43; ++i)
        for (int j = 0; j < 43; ++j)
            points.push_back({0.5 * i, 0.5 * j, 0.4 * std::sin(0.7 * i) * std::cos(0.5 * j)});

    const std::array<Xform, 3> poses = {
        Xform::identity(),
        Xform::rotation_y(30, true) * Xform::translation(7, -3, 2),
        Xform::rotation_z(-20, true) * Xform::rotation_x(45, true) * Xform::translation(-50, 9, 1)
    };

    for (const Xform& pose : poses) {
        const NurbsSurface surface = NurbsSurface::create(
            false,
            false,
            3,
            3,
            43,
            43,
            points
        ).transformed(pose);
        const std::pair<double, double> span_u = surface.domain(0);
        const std::pair<double, double> span_v = surface.domain(1);
        const std::size_t before = Closest::seed_samples();

        for (int k = 0; k < 25; ++k) {
            const double u = std::lerp(span_u.first, span_u.second, 0.03 + 0.038 * k);
            const double v = std::lerp(span_v.first, span_v.second, 0.97 - 0.031 * k);
            const double lift = 0.01 * (k % 3) + 1e-5;
            const Point p = surface.point_at(u, v) + surface.normal_at(u, v).normalized() * lift;
            const std::tuple<double, double, double> foot = Closest::surface_point(surface, p);
            double least = std::numeric_limits<double>::infinity();

            for (int i = 0; i <= 160; ++i)
                for (int j = 0; j <= 160; ++j)
                    least = std::min(
                        least,
                        surface.point_at(
                            std::lerp(span_u.first, span_u.second, i / 160.0),
                            std::lerp(span_v.first, span_v.second, j / 160.0)
                        ).distance(p)
                    );

            MINI_CHECK(std::get<2>(foot) <= lift + 1e-9);
            MINI_CHECK(std::get<2>(foot) <= least + 1e-9);
            MINI_CHECK(
                std::abs(
                    surface.point_at(std::get<0>(foot), std::get<1>(foot)).distance(p) -
                    std::get<2>(foot)
                ) <= 1e-12
            );
        }

        MINI_CHECK(Closest::seed_samples() - before < 25 * 41 * 41 / 4);
    }
}

}
