#include "mini_test.h"
#include "aabb.h"
#include "brep_area.h"
#include "brep_sweep.h"
#include "color.h"
#include "line.h"
#include "mesh.h"
#include "nurbscurve.h"
#include "nurbssurface.h"
#include "point.h"
#include "pointcloud.h"
#include "polyline.h"
#include "primitives.h"
#include "tolerance.h"
#include "vector.h"
#include "xform.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <string>
#include <vector>

using namespace laika_cpp::mini_test;

namespace laika_cpp {

    MINI_TEST("AABB", "Constructor") {
        // using laika_cpp::AABB;
        // using laika_cpp::Point;
        // using laika_cpp::Line;

        const AABB a(0.0, 0.0, 0.0, 1.0, 2.0, 3.0);
        const AABB empty;
        const AABB inside(0.5, 0.0, 0.0, 0.5, 0.5, 0.5);
        const AABB outside(10.0, 0.0, 0.0, 0.5, 0.5, 0.5);

        const std::string astr = a.str();
        const std::string arepr = a.repr();
        const std::array<Point, 8> corners = a.get_corners();
        const std::vector<Line> edges = a.get_edges();

        const AABB b(5.0, 0.0, 0.0, 1.0, 1.0, 1.0);
        AABB grown(0.0, 0.0, 0.0, 1.0, 2.0, 3.0);
        grown.union_with(b);

        const AABB c = AABB::merge(AABB(0.0, 0.0, 0.0, 1.0, 1.0, 1.0), AABB(4.0, 0.0, 0.0, 1.0, 1.0, 1.0));

        MINI_CHECK(empty == AABB(0.0, 0.0, 0.0, 0.0, 0.0, 0.0));
        MINI_CHECK(a == AABB(0.0, 0.0, 0.0, 1.0, 2.0, 3.0));
        MINI_CHECK(a != empty);
        MINI_CHECK(astr == "0.000000, 0.000000, 0.000000, 1.000000, 2.000000, 3.000000");
        MINI_CHECK(arepr == "AABB(0.000000, 0.000000, 0.000000, 1.000000, 2.000000, 3.000000)");
        MINI_CHECK(TOLERANCE.is_close(a.area(), 88.0));
        MINI_CHECK(a.center() == Point(0.0, 0.0, 0.0));
        MINI_CHECK(TOLERANCE.is_close(a.diagonal(), 2.0 * std::sqrt(14.0)));
        MINI_CHECK(a.is_valid());
        MINI_CHECK(TOLERANCE.is_close(a.volume(), 48.0));
        MINI_CHECK(a.closest_point(Point(0.0, 0.0, 0.0)) == Point(0.0, 0.0, 0.0));
        MINI_CHECK(a.closest_point(Point(10.0, 0.0, 0.0)) == Point(1.0, 0.0, 0.0));
        MINI_CHECK(a.contains(Point(0.0, 0.0, 0.0)));
        MINI_CHECK(!a.contains(Point(10.0, 0.0, 0.0)));
        MINI_CHECK(a.corner(false, false, false) == Point(-1.0, -2.0, -3.0));
        MINI_CHECK(a.corner(true, true, true) == Point(1.0, 2.0, 3.0));
        MINI_CHECK(corners.size() == 8);
        MINI_CHECK(edges.size() == 12);
        MINI_CHECK(a.point_at(1.0, 0.0, 0.0) == Point(1.0, 0.0, 0.0));
        MINI_CHECK(a.point_at(0.0, 0.0, 0.0) == Point(0.0, 0.0, 0.0));
        MINI_CHECK(a.intersects(inside));
        MINI_CHECK(!a.intersects(outside));
        MINI_CHECK(grown.min_point() == Point(-1.0, -2.0, -3.0));
        MINI_CHECK(grown.max_point() == Point(6.0, 2.0, 3.0));
        MINI_CHECK(c.min_point() == Point(-1.0, -1.0, -1.0));
        MINI_CHECK(c.max_point() == Point(5.0, 1.0, 1.0));
    }

    MINI_TEST("AABB", "Empty") {
        // using laika_cpp::AABB;
        // using laika_cpp::Point;

        AABB a = AABB::empty();
        const bool empty_valid = a.is_valid();
        const double empty_diagonal = a.diagonal();

        a.union_with(AABB::empty());
        const bool merged_valid = a.is_valid();

        a.union_with_point(1.0, 2.0, 3.0);
        const bool point_valid = a.is_valid();
        const Point point_min = a.min_point();
        const Point point_max = a.max_point();

        a.union_with_point(-1.0, 0.0, 5.0);
        const Point grown_min = a.min_point();
        const Point grown_max = a.max_point();

        a.union_with(AABB::empty());
        const AABB b = AABB::merge(AABB::empty(), AABB(4.0, 0.0, 0.0, 1.0, 1.0, 1.0));

        MINI_CHECK(!empty_valid);
        MINI_CHECK(TOLERANCE.is_close(empty_diagonal, 0.0));
        MINI_CHECK(!merged_valid);
        MINI_CHECK(point_valid);
        MINI_CHECK(point_min == Point(1.0, 2.0, 3.0));
        MINI_CHECK(point_max == Point(1.0, 2.0, 3.0));
        MINI_CHECK(grown_min == Point(-1.0, 0.0, 3.0));
        MINI_CHECK(grown_max == Point(1.0, 2.0, 5.0));
        MINI_CHECK(a.max_point() == Point(1.0, 2.0, 5.0));
        MINI_CHECK(b.min_point() == Point(3.0, -1.0, -1.0));
        MINI_CHECK(b.max_point() == Point(5.0, 1.0, 1.0));
    }

    MINI_TEST("AABB", "Transform") {
        // using laika_cpp::AABB;
        // using laika_cpp::Point;
        // using laika_cpp::Xform;

        AABB a(0.0, 0.0, 0.0, 1.0, 2.0, 3.0);
        const AABB moved = a.transformed(Xform::translation(1.0, 2.0, 3.0));
        const AABB turned = a.transformed(Xform::rotation_z(90.0, true));
        const AABB empty = AABB::empty().transformed(Xform::translation(1.0, 0.0, 0.0));
        a.transform(Xform::scale_xyz(2.0, 2.0, 2.0));

        MINI_CHECK(moved.min_point() == Point(0.0, 0.0, 0.0));
        MINI_CHECK(moved.max_point() == Point(2.0, 4.0, 6.0));
        MINI_CHECK(turned.min_point() == Point(-2.0, -1.0, -3.0));
        MINI_CHECK(turned.max_point() == Point(2.0, 1.0, 3.0));
        MINI_CHECK(a.max_point() == Point(2.0, 4.0, 6.0));
        MINI_CHECK(!empty.is_valid());
    }

    MINI_TEST("AABB", "From Geometry") {
        // using laika_cpp::AABB;
        // using laika_cpp::Color;
        // using laika_cpp::Line;
        // using laika_cpp::NurbsCurve;
        // using laika_cpp::NurbsSurface;
        // using laika_cpp::Point;
        // using laika_cpp::PointCloud;
        // using laika_cpp::Polyline;
        // using laika_cpp::Primitives;
        // using laika_cpp::Vector;
        // using laika_cpp::Mesh;

        const AABB a_pt = AABB::from_point(Point(1.0, 2.0, 3.0), 0.5);

        const AABB a_pts = AABB::from_points(
            {
                Point(0.0, 0.0, 0.0),
                Point(3.0, 4.0, 5.0),
            },
            0.0
        );

        const AABB a_negative = AABB::from_points(
            {
                Point(-5.0, -4.0, -3.0),
                Point(-1.0, -2.0, -1.0),
            },
            0.0
        );

        const Line ln(0.0, 0.0, 0.0, 4.0, 0.0, 0.0);
        const AABB a_line = AABB::from_line(ln, 1.0);

        const Polyline pl({
            Point(0.0, 0.0, 0.0),
            Point(2.0, 0.0, 0.0),
            Point(2.0, 2.0, 0.0),
        });
        const AABB a_pl = AABB::from_polyline(pl, 0.0);

        const Mesh cube = Primitives::cube(2.0);
        const AABB a_mesh = AABB::from_mesh(cube, 0.0);

        const PointCloud pc(
            {
                Point(0.0, 0.0, 0.0),
                Point(4.0, 2.0, 6.0),
            },
            {
                Vector(0.0, 0.0, 1.0),
                Vector(0.0, 0.0, 1.0),
            },
            {
                Color(255, 0, 0, 255),
                Color(0, 255, 0, 255),
            }
        );
        const AABB a_pc = AABB::from_pointcloud(pc, 0.0);

        const NurbsCurve curve = NurbsCurve::create(
            false,
            2,
            {
                Point(0.0, 0.0, 0.0),
                Point(1.0, 0.0, 0.0),
                Point(2.0, 0.0, 0.0),
                Point(3.0, 0.0, 0.0),
            }
        );
        const AABB a_nc = AABB::from_nurbscurve(curve, 0.5, false);

        const NurbsSurface surf = NurbsSurface::create(
            false,
            false,
            1,
            1,
            2,
            2,
            {
                Point(0.0, 0.0, 0.0),
                Point(2.0, 0.0, 0.0),
                Point(0.0, 2.0, 0.0),
                Point(2.0, 2.0, 2.0),
            }
        );
        const AABB a_ns = AABB::from_nurbssurface(surf, 0.0);

        MINI_CHECK(a_pt.center() == Point(1.0, 2.0, 3.0));
        MINI_CHECK(TOLERANCE.is_close(a_pt.hx, 0.5));
        MINI_CHECK(a_pts.min_point() == Point(0.0, 0.0, 0.0));
        MINI_CHECK(a_pts.max_point() == Point(3.0, 4.0, 5.0));
        MINI_CHECK(a_negative.min_point() == Point(-5.0, -4.0, -3.0));
        MINI_CHECK(a_negative.max_point() == Point(-1.0, -2.0, -1.0));
        MINI_CHECK(a_line.min_point() == Point(-1.0, -1.0, -1.0));
        MINI_CHECK(a_line.max_point() == Point(5.0, 1.0, 1.0));
        MINI_CHECK(a_pl.min_point() == Point(0.0, 0.0, 0.0));
        MINI_CHECK(a_pl.max_point() == Point(2.0, 2.0, 0.0));
        MINI_CHECK(a_mesh.min_point() == Point(-1.0, -1.0, -1.0));
        MINI_CHECK(a_mesh.max_point() == Point(1.0, 1.0, 1.0));
        MINI_CHECK(a_pc.min_point() == Point(0.0, 0.0, 0.0));
        MINI_CHECK(a_pc.max_point() == Point(4.0, 2.0, 6.0));
        MINI_CHECK(a_nc.is_valid());
        MINI_CHECK(a_nc.contains(Point(1.5, 0.0, 0.0)));
        MINI_CHECK(a_ns.is_valid());
        MINI_CHECK(TOLERANCE.is_close(a_ns.volume(), 8.0));
    }

    MINI_TEST("AABB", "From Nurbscurve Tight") {
        // using laika_cpp::AABB;
        // using laika_cpp::NurbsCurve;
        // using laika_cpp::Point;

        const NurbsCurve bulge = NurbsCurve::create(
            false,
            2,
            {
                Point(0.0, 0.0, 0.0),
                Point(1.0, 2.0, 0.0),
                Point(2.0, 1.0, 0.0),
            }
        );
        const NurbsCurve arch = NurbsCurve::create(
            false,
            2,
            {
                Point(0.0, 0.0, 0.0),
                Point(1.0, 2.0, 0.0),
                Point(2.0, 0.0, 0.0),
            }
        );
        const AABB hull = AABB::from_nurbscurve(bulge, 0.0, false);
        const AABB tight = AABB::from_nurbscurve(bulge, 0.0, true);
        const AABB boundary = AABB::from_nurbscurve(arch, 0.0, true);

        MINI_CHECK(TOLERANCE.is_close(hull.max_point()[1], 2.0));
        MINI_CHECK(TOLERANCE.is_close(tight.max_point()[1], 4.0 / 3.0));
        MINI_CHECK(TOLERANCE.is_close(boundary.hy, 0.5));
        MINI_CHECK(TOLERANCE.is_close(boundary.cy, 0.5));
    }

    /// The most a curve leaves a box by, sampled in every span.
    static double leaves(const AABB& box, const NurbsCurve& curve) {

        const Point low = box.min_point();
        const Point high = box.max_point();
        const std::vector<double> knots = curve.get_span_vector();
        double most = 0.0;

        for (size_t s = 1; s < knots.size(); s++)
            for (int k = 0; k <= 50; k++) {
                const double t = knots[s - 1] + (knots[s] - knots[s - 1]) * k / 50;
                const Point p = curve.point_at(t);

                for (int d = 0; d < 3; d++)
                    most = std::max({most, low[d] - p[d], p[d] - high[d]});
            }

        return most;
    }

    /// A symmetric curve of one span that turns back along x halfway.
    static NurbsCurve bulb(int degree, double middle, double side) {

        std::vector<Point> points = {Point(0.0, -2.0, 0.0)};

        for (int i = 1; i < degree; i++) {
            if (2 * i < degree)
                points.push_back(Point(4.0, -side, 0.0));
            else if (2 * i > degree)
                points.push_back(Point(4.0, side, 0.0));
            else
                points.push_back(Point(middle, 0.0, 0.0));
        }

        points.push_back(Point(0.0, 2.0, 0.0));

        return NurbsCurve::create(false, degree, points);
    }

    /// A curve that runs along x over spans of even length and waves along y and z.
    static NurbsCurve wave(int degree, int count) {

        std::vector<Point> points;

        for (int i = 0; i < count; i++)
            points.push_back(Point(i, 3.0 + std::sin(2.1 * i), std::cos(1.3 * i)));

        return NurbsCurve::create(false, degree, points);
    }

    MINI_TEST("AABB", "From Nurbscurve Tight Halfway Turn") {
        for (int degree = 3; degree <= 8; degree++)
            for (int middle = 1; middle <= 12; middle++)
                for (int side = 1; side <= 12; side++)
                    for (double end : {1.0, 1.3, 1.7}) {
                        NurbsCurve curve = bulb(degree, middle, side);

                        MINI_CHECK(curve.set_domain(0.0, end));
                        MINI_CHECK(leaves(AABB::from_nurbscurve(curve, 0.0, true), curve) < 1e-9);
                    }

        const AABB exact = AABB::from_nurbscurve(bulb(4, 6.0, 5.0), 0.0, true);

        MINI_CHECK(TOLERANCE.is_close(exact.max_point()[0], 4.25));
        MINI_CHECK(TOLERANCE.is_close(exact.max_point()[1], std::sqrt(8.0)));
        MINI_CHECK(TOLERANCE.is_close(exact.min_point()[0], 0.0));
    }

    MINI_TEST("AABB", "From Nurbscurve Tight Many Spans") {
        for (int degree = 2; degree <= 5; degree++)
            for (int count : {8, 24, 48, 96}) {
                const NurbsCurve curve = wave(degree, count);
                const AABB hull = AABB::from_nurbscurve(curve, 0.0, false);
                const AABB tight = AABB::from_nurbscurve(curve, 0.0, true);

                MINI_CHECK(leaves(tight, curve) < 1e-9);
                MINI_CHECK(tight.hy < hull.hy);
            }
    }

    MINI_TEST("AABB", "From Nurbscurve Tight Turn Before A Kink") {
        for (double rise : {1.001, 1.005, 1.02}) {
            const NurbsCurve curve = NurbsCurve::create_from_parameters(
                {
                    Point(0.0, 0.0, 0.0),
                    Point(1.0, rise, 0.0),
                    Point(2.0, 1.0, 0.0),
                    Point(3.0, 1.0 + 1e-9, 0.0),
                    Point(4.0, 0.0, 0.0),
                },
                std::vector<double>(5, 1.0),
                {0.0, 0.5, 1.0},
                {3, 2, 3},
                2
            );
            const AABB tight = AABB::from_nurbscurve(curve, 0.0, true);
            const double top = rise * rise / (2.0 * rise - 1.0);

            MINI_CHECK(std::abs(tight.max_point()[1] - top) < 1e-12);
        }
    }

    MINI_TEST("AABB", "Swept Volume") {
        const Curve back = Curve::line(Point(0.0, 2.0, 0.0), Point(0.0, -2.0, 0.0));
        const BRep narrow = brep_sweep::face({Curve(bulb(4, 6.0, 5.0)), back});
        const BRep wide = brep_sweep::face({Curve(bulb(4, 8.0, 6.0)), back});
        const BRep narrow_bar = brep_sweep::extrude(narrow, Vector(0.0, 0.0, 3.0));
        const BRep wide_bar = brep_sweep::extrude(wide, Vector(0.0, 0.0, 3.0));

        MINI_CHECK(std::abs(narrow_bar.volume_exact(1e-9) - 3.0 * 712.0 / 35.0) < 1e-6);
        MINI_CHECK(std::abs(wide_bar.volume_exact(1e-9) - 3.0 * 928.0 / 35.0) < 1e-6);

        for (int count : {24, 48}) {
            NurbsCurve top = wave(3, count);

            MINI_CHECK(top.transform(Xform::scale_xyz(1.0, 1.0, 0.0)));

            const Point first = top.point_at_start();
            const Point last = top.point_at_end();
            const Point right(last[0], 0.0, 0.0);
            const Point left(first[0], 0.0, 0.0);
            const BRep profile = brep_sweep::face({
                Curve(top),
                Curve::line(last, right),
                Curve::line(right, left),
                Curve::line(left, first),
            });
            const BRep bar = brep_sweep::extrude(profile, Vector(0.0, 0.0, 2.0));
            const double area = brep_area::face(profile, 0);

            MINI_CHECK(std::abs(bar.volume_exact(1e-9) - 2.0 * area) < 1e-6);
        }
    }

} // namespace laika_cpp
