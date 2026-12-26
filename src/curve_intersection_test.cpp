#include "curve_intersection.h"
#include "mini_test.h"
#include "primitives.h"
#include <array>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <vector>

using namespace laika_cpp::mini_test;

namespace laika_cpp {
namespace {

NurbsCurve curve_from_points(const std::vector<Point>& points, int degree = 1) {

    NurbsCurve curve = NurbsCurve::create(false, degree, points);

    if (!curve.set_domain(0.0, 1.0))
        throw std::runtime_error("Could not normalize test curve");

    return curve;
}

NurbsCurve segment(const Point& start, const Point& end) {
    return curve_from_points({start, end});
}

/// Quarter circle of the radius about the origin as one rational quadratic span.
NurbsCurve quarter_arc(double radius) {

    const std::vector<Point> points = {{radius, 0, 0}, {radius, radius, 0}, {0, radius, 0}};
    const std::vector<double> weights = {1.0, std::sqrt(0.5), 1.0};

    return NurbsCurve::create_from_parameters(
        points,
        weights,
        {0.0, 1.0},
        {3, 3},
        2
    );
}

/// Cubic Bezier pieces fitted to the quarter circle, each lifted radially by its own offset.
NurbsCurve quarter_fit(double radius, const std::vector<double>& lifts) {

    const int pieces = static_cast<int>(lifts.size());
    const double sweep = 0.5 * std::acos(-1.0) / pieces;
    const double handle = 4.0 / 3.0 * std::tan(0.25 * sweep);
    std::vector<Point> points;
    std::vector<double> knots;
    std::vector<int> mults;

    for (int i = 0; i < pieces; ++i) {
        const double r = radius + lifts[i];
        const double start = i * sweep;
        const double end = start + sweep;
        const Point p0(r * std::cos(start), r * std::sin(start), 0);
        const Point p3(r * std::cos(end), r * std::sin(end), 0);
        const Vector t0(-std::sin(start), std::cos(start), 0);
        const Vector t3(-std::sin(end), std::cos(end), 0);

        if (i == 0)
            points.push_back(p0);

        points.push_back(p0 + t0 * (handle * r));
        points.push_back(p3 - t3 * (handle * r));
        points.push_back(p3);
        knots.push_back(i);
        mults.push_back(3);
    }

    knots.push_back(pieces);
    mults.push_back(4);
    mults[0] = 4;

    return NurbsCurve::create_from_parameters(
        points,
        std::vector<double>(points.size(), 1.0),
        knots,
        mults,
        3
    );
}

/// Curve of degree two on five homogeneous control points.
NurbsCurve five_point_arc(
    const std::vector<std::array<double, 4>>& cvs,
    const std::vector<double>& knots
) {

    std::vector<Point> points;
    std::vector<double> weights;

    for (const std::array<double, 4>& cv : cvs) {
        points.push_back(Point(cv[0] / cv[3], cv[1] / cv[3], cv[2] / cv[3]));
        weights.push_back(cv[3]);
    }

    NurbsCurve curve = NurbsCurve::create_from_parameters(
        points,
        weights,
        knots,
        {3, 2, 3},
        2
    );

    for (int i = 0; i < 5; ++i)
        MINI_CHECK(curve.set_cv_4d(
            i,
            cvs[i][0],
            cvs[i][1],
            cvs[i][2],
            cvs[i][3]
        ));

    return curve;
}

/// Crossings of a circle with the line x + y = sum, moved by shift along both axes.
curve_intersection::Result across(const NurbsCurve& circle, double sum, double shift) {

    const Point start(sum + 1 + shift, -1 + shift, 0);
    const Point end(-1 + shift, sum + 1 + shift, 0);

    return curve_intersection::intersect(circle, segment(start, end), 1e-7);
}

void check_events(
    const NurbsCurve& a,
    const NurbsCurve& b,
    const curve_intersection::Result& result,
    double tolerance
) {

    MINI_CHECK(result.complete);

    for (const curve_intersection::Hit& hit : result.points) {
        MINI_CHECK(hit.a >= a.domain_start() && hit.a <= a.domain_end());
        MINI_CHECK(hit.b >= b.domain_start() && hit.b <= b.domain_end());
        MINI_CHECK(a.point_at(hit.a).distance(b.point_at(hit.b)) <= tolerance);
        MINI_CHECK(a.point_at(hit.a).distance(hit.point) <= tolerance);
    }

    for (const curve_intersection::Overlap& shared : result.overlaps) {
        MINI_CHECK(shared.a1 > shared.a0);
        MINI_CHECK(a.point_at(shared.a0).distance(b.point_at(shared.b0)) <= tolerance);
        MINI_CHECK(a.point_at(shared.a1).distance(b.point_at(shared.b1)) <= tolerance);
    }
}

nlohmann::ordered_json sample_curve_points(
    const NurbsCurve& curve,
    double t0,
    double t1,
    int steps
) {

    nlohmann::ordered_json samples = nlohmann::ordered_json::array();

    for (int i = 0; i <= steps; ++i) {
        const Point p = curve.point_at(t0 + i * (t1 - t0) / static_cast<double>(steps));
        samples.push_back({p[0], p[1], p[2]});
    }

    return samples;
}

void save_case(
    const std::string& name,
    const NurbsCurve& a,
    const NurbsCurve& b,
    const curve_intersection::Result& result
) {

    static nlohmann::ordered_json cases = nlohmann::ordered_json::object();
    nlohmann::ordered_json item;
    item["complete"] = result.complete;
    item["failure"] = result.failure;
    item["a"] = sample_curve_points(
        a,
        a.domain_start(),
        a.domain_end(),
        256
    );
    item["b"] = sample_curve_points(
        b,
        b.domain_start(),
        b.domain_end(),
        256
    );
    item["points"] = nlohmann::ordered_json::array();

    for (const curve_intersection::Hit& hit : result.points)
        item["points"].push_back({
            {"point", {hit.point[0], hit.point[1], hit.point[2]}},
            {"a", hit.a},
            {"b", hit.b},
            {"tangent", hit.tangent}
        });

    item["overlaps"] = nlohmann::ordered_json::array();

    for (const curve_intersection::Overlap& shared : result.overlaps) {
        const nlohmann::ordered_json samples = sample_curve_points(
            a,
            shared.a0,
            shared.a1,
            64
        );
        item["overlaps"].push_back({
            {"a0", shared.a0},
            {"a1", shared.a1},
            {"b0", shared.b0},
            {"b1", shared.b1},
            {"samples", samples}
        });
    }

    cases[name] = item;
    std::filesystem::create_directories("build/native-geometry-tests");
    std::ofstream("build/native-geometry-tests/curve_intersection_cases.json") << cases.dump(2);
}

void check_rational_circle_tangency(const NurbsCurve& a) {

    const NurbsCurve c = Primitives::circle(
        0,
        2,
        0,
        1
    );
    const curve_intersection::Result tangent = curve_intersection::intersect(a, c);
    check_events(
        a,
        c,
        tangent,
        1e-7
    );
    save_case(
        "Rational Circle Tangency",
        a,
        c,
        tangent
    );
    MINI_CHECK(tangent.points.size() == 1);
    MINI_CHECK(tangent.overlaps.empty());
    MINI_CHECK(tangent.points[0].tangent);
    MINI_CHECK(tangent.points[0].point.distance({0, 1, 0}) < 1e-6);

    const curve_intersection::Result precise = curve_intersection::intersect(a, c, 1e-10);
    check_events(
        a,
        c,
        precise,
        1e-10
    );
    MINI_CHECK(precise.points.size() == 1);
    MINI_CHECK(precise.overlaps.empty());
}

void check_hollow_boundary_direction(
    const NurbsCurve& boundary,
    const NurbsCurve& cut,
    size_t i,
    double tolerance,
    bool reversed
) {

    const NurbsCurve* a = &boundary;
    const NurbsCurve* b = &cut;

    if (reversed) {
        a = &cut;
        b = &boundary;
    }

    const curve_intersection::Result result = curve_intersection::intersect(
        *a,
        *b,
        tolerance
    );
    check_events(
        *a,
        *b,
        result,
        tolerance
    );
    MINI_CHECK(result.points.size() == 1);
    MINI_CHECK(result.overlaps.empty());

    if (result.points.size() == 1) {
        const curve_intersection::Hit& hit = result.points[0];
        double endpoint = cut.domain_start();

        if (i == 0)
            endpoint = cut.domain_end();

        double hit_cut = hit.b;
        double hit_boundary = hit.a;

        if (reversed) {
            hit_cut = hit.a;
            hit_boundary = hit.b;
        }

        MINI_CHECK(std::abs(hit_cut - endpoint) < 1e-12);
        MINI_CHECK(boundary.point_at(hit_boundary).distance(cut.point_at(endpoint)) <= tolerance);
    }
}

void check_hollow_boundary_cut(
    const nlohmann::json& fixture,
    size_t i,
    const std::array<double, 2>& bound,
    double tolerance
) {

    NurbsCurve boundary = NurbsCurve::create(
        false,
        1,
        {{bound[0], 0, 0}, {bound[1], 0, 0}},
        2
    );
    double dom0 = 42.0;
    double dom1 = 43.0;

    if (i == 0) {
        dom0 = 31.0;
        dom1 = 32.0;
    }

    MINI_CHECK(boundary.set_domain(dom0, dom1));
    NurbsCurve cut = NurbsCurve::jsonload(fixture["cuts"][i]["pcurve"]);
    const std::vector<double> spans = cut.get_span_vector();
    double trim0 = spans[0];
    double trim1 = spans[1];

    if (i == 0) {
        trim0 = spans[spans.size() - 2];
        trim1 = spans.back();
    }

    MINI_CHECK(cut.trim(trim0, trim1));

    for (bool reversed : {false, true})
        check_hollow_boundary_direction(
            boundary,
            cut,
            i,
            tolerance,
            reversed
        );
}

bool has_clipped_flat_overlap(
    const std::vector<curve_intersection::Overlap>& overlaps,
    double scale,
    double tolerance,
    bool swapped
) {

    for (const curve_intersection::Overlap& shared : overlaps) {
        double a0 = shared.a0;
        double a1 = shared.a1;
        double b0 = shared.b0;
        double b1 = shared.b1;

        if (swapped) {
            a0 = shared.b0;
            a1 = shared.b1;
            b0 = shared.a0;
            b1 = shared.a1;
        }

        const bool bounded = a0 >= 0 && a1 <= 1 && b0 >= 0 && b1 <= 1;
        const bool covers = a0 <= 0.25 && a1 >= 0.75 && b0 <= 5.0 / 12 && b1 >= 7.0 / 12;
        const double shift = std::max(
            std::abs(a0 - (-1 + 3 * b0)),
            std::abs(a1 - (-1 + 3 * b1))
        );

        if (bounded && covers && std::hypot(shift, 3 * scale / 16) <= tolerance)
            return true;
    }

    return false;
}

void check_extended_flat_branch_direction(
    const NurbsCurve& a,
    const NurbsCurve& b,
    double scale,
    double tolerance,
    bool swapped
) {

    const NurbsCurve* first = &a;
    const NurbsCurve* second = &b;

    if (swapped) {
        first = &b;
        second = &a;
    }

    const curve_intersection::Result result = curve_intersection::intersect(
        *first,
        *second,
        tolerance
    );
    check_events(
        *first,
        *second,
        result,
        tolerance
    );
    bool first_root = false;
    bool second_root = false;

    for (const curve_intersection::Hit& hit : result.points) {
        double ta = hit.a;
        double tb = hit.b;

        if (swapped) {
            ta = hit.b;
            tb = hit.a;
        }

        first_root = first_root ||
            (std::abs(ta - 0.25) <= tolerance && std::abs(tb - 5.0 / 12) <= tolerance);
        second_root = second_root ||
            (std::abs(ta - 0.75) <= tolerance && std::abs(tb - 7.0 / 12) <= tolerance);
    }

    const bool clipped_range = has_clipped_flat_overlap(
        result.overlaps,
        scale,
        tolerance,
        swapped
    );
    MINI_CHECK((first_root && second_root) || clipped_range);
}

void check_clipped_raw_domain_direction(
    const NurbsCurve& a,
    const NurbsCurve& b,
    double tolerance,
    bool swapped
) {

    const NurbsCurve* first = &a;
    const NurbsCurve* second = &b;

    if (swapped) {
        first = &b;
        second = &a;
    }

    const curve_intersection::Result result = curve_intersection::intersect(
        *first,
        *second,
        tolerance
    );
    check_events(
        *first,
        *second,
        result,
        tolerance
    );
    MINI_CHECK(result.overlaps.size() == 1);

    if (result.overlaps.size() == 1) {
        const curve_intersection::Overlap& shared = result.overlaps[0];
        double exp_a0 = -7.0;
        double exp_a1 = 13.0;
        double exp_b0 = 34.0;
        double exp_b1 = 33.0;

        if (swapped) {
            exp_a0 = 33.0;
            exp_a1 = 34.0;
            exp_b0 = 13.0;
            exp_b1 = -7.0;
        }

        MINI_CHECK(std::abs(shared.a0 - exp_a0) <= tolerance);
        MINI_CHECK(std::abs(shared.a1 - exp_a1) <= tolerance);
        MINI_CHECK(std::abs(shared.b0 - exp_b0) <= tolerance);
        MINI_CHECK(std::abs(shared.b1 - exp_b1) <= tolerance);
    }
}

void check_straight_crossings_and_misses(const NurbsCurve& a) {

    const curve_intersection::Result crossing = curve_intersection::intersect(
        a,
        segment({1, -1, 0}, {1, 1, 0})
    );
    MINI_CHECK(crossing.complete && crossing.points.size() == 1 && crossing.overlaps.empty());
    MINI_CHECK(crossing.points[0].a == 0.5);
    MINI_CHECK(crossing.points[0].b == 0.5);
    MINI_CHECK(!crossing.points[0].tangent);
    MINI_CHECK(crossing.points[0].point.distance({1, 0, 0}) == 0.0);

    const curve_intersection::Result corner = curve_intersection::intersect(
        a,
        segment({2, 0, 0}, {3, 1, 0})
    );
    MINI_CHECK(corner.complete);
    MINI_CHECK(corner.points.size() == 1);
    MINI_CHECK(corner.points[0].a == 1.0);
    MINI_CHECK(corner.points[0].b == 0.0);
    const curve_intersection::Result end_on_side = curve_intersection::intersect(
        a,
        segment({0.5, 0, 0}, {0.5, 1, 0})
    );
    MINI_CHECK(end_on_side.points.size() == 1);
    MINI_CHECK(end_on_side.points[0].a == 0.25);
    MINI_CHECK(end_on_side.points[0].b == 0.0);
    const curve_intersection::Result within = curve_intersection::intersect(
        a,
        segment({0.5, 5e-8, 0}, {0.5, 1, 0})
    );
    MINI_CHECK(within.complete && within.points.size() == 1 && within.points[0].b == 0.0);
    const curve_intersection::Result beyond = curve_intersection::intersect(
        a,
        segment({0.5, 2e-7, 0}, {0.5, 1, 0})
    );
    MINI_CHECK(beyond.complete && beyond.points.empty() && beyond.overlaps.empty());
    const curve_intersection::Result apart = curve_intersection::intersect(
        a,
        segment({0, 1, 0}, {2, 1, 0})
    );
    MINI_CHECK(apart.complete && apart.points.empty() && apart.overlaps.empty());
}

void check_straight_overlaps_and_collinear(const NurbsCurve& a) {

    const curve_intersection::Result shared = curve_intersection::intersect(
        a,
        segment({1, 0, 0}, {3, 0, 0})
    );
    MINI_CHECK(shared.complete && shared.points.empty() && shared.overlaps.size() == 1);
    MINI_CHECK(shared.overlaps[0].a0 == 0.5);
    MINI_CHECK(shared.overlaps[0].a1 == 1.0);
    MINI_CHECK(shared.overlaps[0].b0 == 0.0);
    MINI_CHECK(shared.overlaps[0].b1 == 0.5);
    const curve_intersection::Result against = curve_intersection::intersect(
        a,
        segment({3, 0, 0}, {1, 0, 0})
    );
    MINI_CHECK(against.overlaps.size() == 1);
    MINI_CHECK(against.overlaps[0].b0 == 1.0);
    MINI_CHECK(against.overlaps[0].b1 == 0.5);
    const curve_intersection::Result inside = curve_intersection::intersect(
        a,
        segment({0.5, 0, 0}, {1.5, 0, 0})
    );
    MINI_CHECK(inside.points.empty() && inside.overlaps.size() == 1);
    MINI_CHECK(inside.overlaps[0].a0 == 0.25);
    MINI_CHECK(inside.overlaps[0].a1 == 0.75);
    MINI_CHECK(inside.overlaps[0].b0 == 0.0);
    MINI_CHECK(inside.overlaps[0].b1 == 1.0);
    const curve_intersection::Result in_a_row = curve_intersection::intersect(
        a,
        segment({2, 0, 0}, {3, 0, 0})
    );
    MINI_CHECK(in_a_row.complete && in_a_row.overlaps.empty() && in_a_row.points.size() == 1);
    MINI_CHECK(in_a_row.points[0].a == 1.0);
    MINI_CHECK(in_a_row.points[0].b == 0.0);
    MINI_CHECK(in_a_row.points[0].tangent);

    const curve_intersection::Result constant = curve_intersection::intersect(
        a,
        segment({1, 0, 0}, {1, 0, 0})
    );
    MINI_CHECK(!constant.complete && !constant.failure.empty());
}

void check_straight_distant_and_weighted(const NurbsCurve& a) {

    const Vector far(2000, -2000, 2000);
    NurbsCurve first = segment(Point(0, 0, 0) + far, Point(2, 0, 0) + far);
    NurbsCurve second = segment(Point(1, -1, 0) + far, Point(1, 3, 0) + far);
    MINI_CHECK(first.set_domain(-3, 5) && second.set_domain(10, 14));
    const curve_intersection::Result distant = curve_intersection::intersect(first, second);
    MINI_CHECK(distant.complete);
    MINI_CHECK(distant.points.size() == 1);
    MINI_CHECK(distant.points[0].a == 1.0);
    MINI_CHECK(distant.points[0].b == 11.0);
    MINI_CHECK(distant.points[0].point.distance(Point(1, 0, 0) + far) < 1e-12);
    const NurbsCurve small = segment({0, 0, 0}, {2e-3, 0, 0});
    const NurbsCurve upright = segment({1e-3, -1e-3, 0}, {1e-3, 1e-3, 0});
    const curve_intersection::Result tiny = curve_intersection::intersect(small, upright, 1e-10);
    MINI_CHECK(tiny.complete);
    MINI_CHECK(tiny.points.size() == 1);
    MINI_CHECK(tiny.points[0].a == 0.5);
    MINI_CHECK(tiny.points[0].b == 0.5);

    NurbsCurve weighted = a;
    NurbsCurve flat(
        2,
        false,
        2,
        2
    );
    MINI_CHECK(weighted.to_rational());
    MINI_CHECK(weighted.set_cv_4d(
        0,
        0,
        0,
        0,
        2
    ));
    MINI_CHECK(weighted.set_cv_4d(
        1,
        4,
        0,
        0,
        2
    ));
    MINI_CHECK(flat.set_nurbsknot(0, 0.0));
    MINI_CHECK(flat.set_nurbsknot(1, 1.0));
    MINI_CHECK(flat.set_cv(0, {1, -1, 0}));
    MINI_CHECK(flat.set_cv(1, {1, 1, 0}));
    const curve_intersection::Result mixed = curve_intersection::intersect(weighted, flat);
    MINI_CHECK(mixed.complete);
    MINI_CHECK(mixed.points.size() == 1);
    MINI_CHECK(mixed.points[0].a == 0.5);
    MINI_CHECK(mixed.points[0].b == 0.5);
}

void check_curve_trim_pieces(const NurbsCurve& curve) {

    const std::vector<double> spans = curve.get_span_vector();
    MINI_CHECK(spans.size() > 4);
    const double lo = spans.front();
    const double hi = spans.back();
    const std::vector<std::pair<double, double>> ranges = {
        {spans[1], spans[2]},
        {std::lerp(spans[1], spans[2], 0.3), spans[2]},
        {lo, std::lerp(lo, spans[1], 0.5)},
        {std::lerp(spans[1], spans[2], 0.25), std::lerp(spans[2], spans[3], 0.75)},
        {std::lerp(spans[spans.size() - 2], hi, 0.5), hi}
    };
    size_t made = 0;

    for (const std::pair<double, double>& range : ranges) {
        const double first = range.first;
        const double last = range.second;
        NurbsCurve piece;
        NurbsCurve whole = curve;
        MINI_CHECK(whole.trim(first, last));

        if (curve_intersection::trim_piece(
            curve,
            first,
            last,
            piece
        )) {
            MINI_CHECK(piece.m_cv == whole.m_cv);
            MINI_CHECK(piece.m_nurbsknot == whole.m_nurbsknot);
            MINI_CHECK(piece.m_cv_count == whole.m_cv_count);
            ++made;
        }
    }

    MINI_CHECK(made + 1 >= ranges.size());
    NurbsCurve piece;
    const double inside = std::lerp(spans[1], spans[2], 0.4);
    MINI_CHECK(!curve_intersection::trim_piece(
        curve,
        lo,
        hi,
        piece
    ));
    MINI_CHECK(!curve_intersection::trim_piece(
        curve,
        std::nextafter(spans[1], hi),
        spans[2],
        piece
    ));
    MINI_CHECK(!curve_intersection::trim_piece(
        curve,
        inside,
        std::nextafter(inside, hi),
        piece
    ));
}

void check_curved_partial_overlap_piece(const NurbsCurve& wave, bool reversed) {

    NurbsCurve piece = wave;
    MINI_CHECK(piece.trim(0.2, 0.75) && (!reversed || piece.reverse()));

    for (int i = 0; i < piece.cv_count(); ++i)
        MINI_CHECK(piece.set_cv(i, piece.get_cv(i) + Vector(0, 0, 1e-8)));

    const curve_intersection::Result shared = curve_intersection::intersect(wave, piece, 1e-6);
    MINI_CHECK(shared.complete);
    MINI_CHECK(shared.overlaps.size() == 1);

    if (shared.overlaps.size() == 1) {
        double exp_b0 = piece.domain_start();
        double exp_b1 = piece.domain_end();

        if (reversed) {
            exp_b0 = piece.domain_end();
            exp_b1 = piece.domain_start();
        }

        MINI_CHECK(std::abs(shared.overlaps[0].a0 - 0.2) < 1e-7);
        MINI_CHECK(std::abs(shared.overlaps[0].a1 - 0.75) < 1e-7);
        MINI_CHECK(std::abs(shared.overlaps[0].b0 - exp_b0) < 1e-9);
        MINI_CHECK(std::abs(shared.overlaps[0].b1 - exp_b1) < 1e-9);
    }
}

void check_two_arcs_written_apart_direction(
    const NurbsCurve& section,
    const NurbsCurve& edge,
    bool swapped
) {

    const NurbsCurve* first = &section;
    const NurbsCurve* second = &edge;

    if (swapped) {
        first = &edge;
        second = &section;
    }

    const std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
    const curve_intersection::Result result = curve_intersection::intersect(
        *first,
        *second,
        3e-7
    );
    const std::chrono::steady_clock::duration elapsed = std::chrono::steady_clock::now() - t0;
    const double ms = std::chrono::duration<double, std::milli>(elapsed).count();

    MINI_CHECK(result.complete);
    MINI_CHECK(result.points.empty());
    MINI_CHECK(result.overlaps.size() == 1);
    MINI_CHECK(ms < 500.0);

    if (result.overlaps.size() != 1)
        return;

    const curve_intersection::Overlap& shared = result.overlaps[0];
    double on_edge = shared.b0;
    double on_section = shared.a0;

    if (swapped) {
        on_edge = shared.a0;
        on_section = shared.b0;
    }

    MINI_CHECK(std::abs(on_edge - edge.domain_start()) < 1e-9);
    MINI_CHECK(on_section > 0.42);
    MINI_CHECK(on_section < 0.43);
    MINI_CHECK(std::abs(shared.a1 - 0.9207369529960578) < 1e-9);
    MINI_CHECK(std::abs(shared.b1 - 0.9207369529960578) < 1e-9);
}

}

MINI_TEST("CurveIntersection", "Crossing And Skew Miss") {
    const NurbsCurve a = curve_from_points({{-1, 0, 0}, {1, 0, 0}});
    const NurbsCurve b = curve_from_points({{0, -1, 0}, {0, 1, 0}});
    const curve_intersection::Result crossing = curve_intersection::intersect(a, b);
    check_events(
        a,
        b,
        crossing,
        1e-7
    );
    MINI_CHECK(crossing.points.size() == 1);
    MINI_CHECK(crossing.overlaps.empty());
    MINI_CHECK(std::abs(crossing.points[0].a - 0.5) < 1e-12);
    MINI_CHECK(std::abs(crossing.points[0].b - 0.5) < 1e-12);
    MINI_CHECK(!crossing.points[0].tangent);
    save_case(
        "Crossing",
        a,
        b,
        crossing
    );

    const NurbsCurve c = curve_from_points({{0, -1, 1e-4}, {0, 1, 1e-4}});
    const curve_intersection::Result miss = curve_intersection::intersect(a, c);
    check_events(
        a,
        c,
        miss,
        1e-7
    );
    MINI_CHECK(miss.points.empty());
    MINI_CHECK(miss.overlaps.empty());
    save_case(
        "Skew Miss",
        a,
        c,
        miss
    );
}

MINI_TEST("CurveIntersection", "Endpoint And Disjoint") {
    const NurbsCurve a = curve_from_points({{0, 0, 0}, {1, 0, 0}});
    const NurbsCurve b = curve_from_points({{1, 0, 0}, {2, 1, 0}});
    const curve_intersection::Result endpoint = curve_intersection::intersect(a, b);
    check_events(
        a,
        b,
        endpoint,
        1e-7
    );
    MINI_CHECK(endpoint.points.size() == 1);
    MINI_CHECK(std::abs(endpoint.points[0].a - 1.0) < 1e-12);
    MINI_CHECK(std::abs(endpoint.points[0].b) < 1e-12);

    const NurbsCurve c = curve_from_points({{2, 0, 0}, {3, 0, 0}});
    const curve_intersection::Result disjoint = curve_intersection::intersect(a, c);
    check_events(
        a,
        c,
        disjoint,
        1e-7
    );
    MINI_CHECK(disjoint.points.empty());
    MINI_CHECK(disjoint.overlaps.empty());
}

MINI_TEST("CurveIntersection", "Tangency And Near Miss") {
    const NurbsCurve parabola = curve_from_points({{-1, 1, 0}, {0, -1, 0}, {1, 1, 0}}, 2);
    const NurbsCurve tangent = curve_from_points({{-1, 0, 0}, {1, 0, 0}});
    const curve_intersection::Result result = curve_intersection::intersect(parabola, tangent);
    check_events(
        parabola,
        tangent,
        result,
        1e-7
    );
    MINI_CHECK(result.points.size() == 1);
    MINI_CHECK(result.overlaps.empty());
    MINI_CHECK(result.points[0].tangent);
    MINI_CHECK(std::abs(result.points[0].a - 0.5) < 1e-6);
    save_case(
        "Parabola Tangency",
        parabola,
        tangent,
        result
    );

    const NurbsCurve miss = curve_from_points({{-1, -1e-5, 0}, {1, -1e-5, 0}});
    const curve_intersection::Result absent = curve_intersection::intersect(parabola, miss);
    check_events(
        parabola,
        miss,
        absent,
        1e-7
    );
    MINI_CHECK(absent.points.empty());
    MINI_CHECK(absent.overlaps.empty());

    const NurbsCurve near = curve_from_points({{-1, 1e-10, 0}, {1, 1e-10, 0}});
    const curve_intersection::Result close_roots = curve_intersection::intersect(
        parabola,
        near,
        1e-12
    );
    check_events(
        parabola,
        near,
        close_roots,
        1e-12
    );
    MINI_CHECK(close_roots.points.size() == 2);
    MINI_CHECK(close_roots.overlaps.empty());
    MINI_CHECK(close_roots.points[1].a - close_roots.points[0].a > 9e-6);
}

MINI_TEST("CurveIntersection", "Rational Circle And Seam") {
    const NurbsCurve circle = Primitives::circle(
        0,
        0,
        0,
        1
    );
    const NurbsCurve line = curve_from_points({{-2, 0, 0}, {2, 0, 0}});
    const curve_intersection::Result result = curve_intersection::intersect(circle, line);
    check_events(
        circle,
        line,
        result,
        1e-7
    );
    MINI_CHECK(result.points.size() == 3);
    MINI_CHECK(result.overlaps.empty());
    MINI_CHECK(std::abs(result.points.front().a - circle.domain_start()) < 1e-10);
    MINI_CHECK(std::abs(result.points.back().a - circle.domain_end()) < 1e-10);
    save_case(
        "Rational Circle Seam",
        circle,
        line,
        result
    );
}

MINI_TEST("CurveIntersection", "Linear Rational Overlap") {
    const NurbsCurve a = curve_from_points({{0, 0, 0}, {3, 0, 0}});
    NurbsCurve b = curve_from_points({{4, 0, 0}, {1, 0, 0}});
    MINI_CHECK(b.to_rational());
    MINI_CHECK(b.set_cv_4d(
        1,
        4.0,
        0.0,
        0.0,
        4.0
    ));
    const curve_intersection::Result result = curve_intersection::intersect(a, b);
    check_events(
        a,
        b,
        result,
        1e-7
    );
    MINI_CHECK(result.points.empty());
    MINI_CHECK(result.overlaps.size() == 1);
    MINI_CHECK(std::abs(result.overlaps[0].a0 - 1.0 / 3.0) < 1e-10);
    MINI_CHECK(std::abs(result.overlaps[0].a1 - 1.0) < 1e-10);
    MINI_CHECK(result.overlaps[0].b1 < result.overlaps[0].b0);
    save_case(
        "Rational Line Overlap",
        a,
        b,
        result
    );
}

MINI_TEST("CurveIntersection", "Rational Circle Crossing And Tangency") {
    const NurbsCurve a = Primitives::circle(
        0,
        0,
        0,
        1
    );
    const NurbsCurve b = Primitives::circle(
        1,
        0,
        0,
        1
    );
    const curve_intersection::Result crossing = curve_intersection::intersect(a, b);
    check_events(
        a,
        b,
        crossing,
        1e-7
    );
    MINI_CHECK(crossing.points.size() == 2);
    MINI_CHECK(crossing.overlaps.empty());

    for (const curve_intersection::Hit& hit : crossing.points) {
        MINI_CHECK(std::abs(hit.point[0] - 0.5) < 1e-7);
        MINI_CHECK(std::abs(std::abs(hit.point[1]) - std::sqrt(0.75)) < 1e-7);
    }

    save_case(
        "Rational Circle Crossing",
        a,
        b,
        crossing
    );
    check_rational_circle_tangency(a);
}

MINI_TEST("CurveIntersection", "Projective Curved Coincidence") {
    NurbsCurve a = Primitives::circle(
        0,
        0,
        0,
        1
    );
    MINI_CHECK(a.set_domain(0.0, 1.0));
    MINI_CHECK(a.trim(0.0, 0.25));
    NurbsCurve b = a;

    for (int i = 0; i < b.cv_count(); ++i) {
        const Point point = b.get_cv(i);
        const double weight = b.weight(i) * std::pow(3.0, i);
        MINI_CHECK(b.set_cv_4d(
            i,
            point[0] * weight,
            point[1] * weight,
            point[2] * weight,
            weight
        ));
    }

    MINI_CHECK(b.set_domain(10.0, 20.0));
    MINI_CHECK(b.trim(12.0, 18.0));
    const curve_intersection::Result result = curve_intersection::intersect(a, b);
    check_events(
        a,
        b,
        result,
        1e-7
    );
    save_case(
        "Projective Curved Coincidence",
        a,
        b,
        result
    );
    MINI_CHECK(result.points.empty());
    MINI_CHECK(result.overlaps.size() == 1);
    MINI_CHECK(std::abs(result.overlaps[0].b0 - 12.0) < 1e-9);
    MINI_CHECK(std::abs(result.overlaps[0].b1 - 18.0) < 1e-9);
}

MINI_TEST("CurveIntersection", "Full Reversed Curved Overlap") {
    const NurbsCurve a = curve_from_points({{-2, 0, 0}, {-1, 2, 1}, {1, -1, 1}, {2, 0, 0}}, 3);
    NurbsCurve b = a;
    MINI_CHECK(b.reverse());
    MINI_CHECK(b.set_domain(17.0, 24.0));
    const curve_intersection::Result result = curve_intersection::intersect(a, b);
    check_events(
        a,
        b,
        result,
        1e-7
    );
    MINI_CHECK(result.points.empty());
    MINI_CHECK(result.overlaps.size() == 1);
    MINI_CHECK(std::abs(result.overlaps[0].a0) < 1e-10);
    MINI_CHECK(std::abs(result.overlaps[0].a1 - 1.0) < 1e-10);
    MINI_CHECK(std::abs(result.overlaps[0].b0 - 24.0) < 1e-10);
    MINI_CHECK(std::abs(result.overlaps[0].b1 - 17.0) < 1e-10);
    save_case(
        "Reversed Curved Overlap",
        a,
        b,
        result
    );
}

MINI_TEST("CurveIntersection", "Partial Curved Overlap") {
    NurbsCurve a = curve_from_points({{-2, 0, 0}, {-1, 2, 1}, {1, -1, 1}, {2, 0, 0}}, 3);
    NurbsCurve b = a;
    MINI_CHECK(a.trim(0.1, 0.75));
    MINI_CHECK(b.trim(0.5, 0.9));
    MINI_CHECK(b.reverse());
    const curve_intersection::Result result = curve_intersection::intersect(a, b);
    check_events(
        a,
        b,
        result,
        1e-7
    );
    MINI_CHECK(result.points.empty());
    MINI_CHECK(result.overlaps.size() == 1);
    MINI_CHECK(std::abs(result.overlaps[0].a0 - 0.5) < 1e-9);
    MINI_CHECK(std::abs(result.overlaps[0].a1 - 0.75) < 1e-9);
    save_case(
        "Partial Curved Overlap",
        a,
        b,
        result
    );
}

MINI_TEST("CurveIntersection", "Degree Elevated Rational Coincidence") {
    NurbsCurve a = Primitives::circle(
        0,
        0,
        0,
        1
    );
    MINI_CHECK(a.set_domain(0.0, 1.0));
    MINI_CHECK(a.trim(0.03, 0.68));
    NurbsCurve b = a;
    MINI_CHECK(b.increase_degree(4));
    MINI_CHECK(b.insert_nurbsknot(0.32, 2));
    const curve_intersection::Result result = curve_intersection::intersect(a, b);
    check_events(
        a,
        b,
        result,
        1e-7
    );
    MINI_CHECK(result.points.empty());
    MINI_CHECK(result.overlaps.size() == 1);
    MINI_CHECK(std::abs(result.overlaps[0].a0 - 0.03) < 1e-9);
    MINI_CHECK(std::abs(result.overlaps[0].a1 - 0.68) < 1e-9);
    save_case(
        "Elevated Rational Coincidence",
        a,
        b,
        result
    );

    const NurbsCurve circle = Primitives::circle(
        0,
        0,
        0,
        1
    );
    NurbsCurve reversed = circle;
    MINI_CHECK(reversed.reverse());
    const curve_intersection::Result closed = curve_intersection::intersect(circle, reversed);
    check_events(
        circle,
        reversed,
        closed,
        1e-7
    );
    MINI_CHECK(closed.points.empty());
    MINI_CHECK(closed.overlaps.size() == 1);
    MINI_CHECK(closed.overlaps[0].b1 < closed.overlaps[0].b0);
}

MINI_TEST("CurveIntersection", "Shared Endpoints Are Not Coincidence") {
    const NurbsCurve a = curve_from_points({{-1, 0, 0}, {0, 1, 0}, {1, 0, 0}}, 2);
    const NurbsCurve b = curve_from_points({{-1, 0, 0}, {0, -1, 0}, {1, 0, 0}}, 2);
    const curve_intersection::Result result = curve_intersection::intersect(a, b);
    check_events(
        a,
        b,
        result,
        1e-7
    );
    MINI_CHECK(result.points.size() == 2);
    MINI_CHECK(result.overlaps.empty());
    save_case(
        "Shared Endpoints",
        a,
        b,
        result
    );
}

MINI_TEST("CurveIntersection", "Repeated Knots And Repeated World Point") {
    const NurbsCurve a = curve_from_points({{-1, 0, 0}, {1, 0, 0}, {-1, 0, 0}, {1, 0, 0}});
    const NurbsCurve b = curve_from_points({{0, -1, 0}, {0, 1, 0}});
    const curve_intersection::Result result = curve_intersection::intersect(a, b);
    check_events(
        a,
        b,
        result,
        1e-7
    );
    MINI_CHECK(result.points.size() == 3);
    MINI_CHECK(result.overlaps.empty());
    MINI_CHECK(result.points[1].a - result.points[0].a > 0.2);
    MINI_CHECK(result.points[2].a - result.points[1].a > 0.2);
    save_case(
        "Repeated World Point",
        a,
        b,
        result
    );

    NurbsCurve smooth = curve_from_points({{-1, 1, 0}, {0, -1, 0}, {1, 1, 0}}, 2);
    MINI_CHECK(smooth.insert_nurbsknot(0.5, 2));
    const NurbsCurve tangent = curve_from_points({{-1, 0, 0}, {1, 0, 0}});
    const curve_intersection::Result knot = curve_intersection::intersect(smooth, tangent);
    check_events(
        smooth,
        tangent,
        knot,
        1e-7
    );
    MINI_CHECK(knot.points.size() == 1);
    MINI_CHECK(knot.overlaps.empty());
}

MINI_TEST("CurveIntersection", "Different Domains And Scales") {
    for (const double scale : {1e-5, 1.0, 1e5}) {
        NurbsCurve a = curve_from_points({{-scale, 0, 0}, {scale, 0, 0}});
        NurbsCurve b = curve_from_points({{0, -scale, 0}, {0, scale, 0}});
        MINI_CHECK(a.set_domain(1e6, 1e6 + 2.0));
        MINI_CHECK(b.set_domain(-1e-10, 3e-10));
        const double tolerance = scale * 1e-7;
        const curve_intersection::Result result = curve_intersection::intersect(a, b, tolerance);
        check_events(
            a,
            b,
            result,
            tolerance
        );
        MINI_CHECK(result.points.size() == 1);
        MINI_CHECK(std::abs(result.points[0].a - (1e6 + 1.0)) < 1e-9);
        MINI_CHECK(std::abs(result.points[0].b - 1e-10) < 1e-20);
    }
}

MINI_TEST("CurveIntersection", "Uniform Rational Weight Scales") {
    const NurbsCurve reference = Primitives::circle(
        0,
        0,
        0,
        1
    );
    const NurbsCurve line = curve_from_points({{-2, 0, 0}, {2, 0, 0}});

    for (const double scale : {1e-150, 1e150}) {
        NurbsCurve curve = reference;

        for (int i = 0; i < curve.cv_count(); ++i) {
            const Point point = reference.get_cv(i);
            const double weight = reference.weight(i) * scale;
            MINI_CHECK(curve.set_cv_4d(
                i,
                point[0] * weight,
                point[1] * weight,
                point[2] * weight,
                weight
            ));
        }

        const curve_intersection::Result crossing = curve_intersection::intersect(curve, line);
        check_events(
            curve,
            line,
            crossing,
            1e-7
        );
        MINI_CHECK(crossing.points.size() == 3);
        MINI_CHECK(crossing.overlaps.empty());
        const curve_intersection::Result overlap = curve_intersection::intersect(curve, reference);
        check_events(
            curve,
            reference,
            overlap,
            1e-7
        );
        MINI_CHECK(overlap.points.empty());
        MINI_CHECK(overlap.overlaps.size() == 1);
    }
}

MINI_TEST("CurveIntersection", "Invalid Inputs Are Explicit") {
    const NurbsCurve a = curve_from_points({{0, 0, 0}, {1, 0, 0}});

    for (const double tolerance : {0.0, -1.0, std::numeric_limits<double>::infinity()}) {
        bool rejected = false;

        try {
            curve_intersection::intersect(a, a, tolerance);
        } catch (const std::invalid_argument&) {
            rejected = true;
        }

        MINI_CHECK(rejected);
    }

    NurbsCurve rational = a;
    MINI_CHECK(rational.to_rational());
    MINI_CHECK(rational.set_weight(0, -1.0));
    const curve_intersection::Result unsupported = curve_intersection::intersect(a, rational);
    MINI_CHECK(!unsupported.complete);
    MINI_CHECK(!unsupported.failure.empty());

    const NurbsCurve far = curve_from_points({{1e12, 0, 0}, {1e12 + 1, 0, 0}});
    const curve_intersection::Result resolution = curve_intersection::intersect(far, far, 1e-7);
    MINI_CHECK(!resolution.complete);
    MINI_CHECK(!resolution.failure.empty());
}

MINI_TEST("CurveIntersection", "Preserved Dense Chair Boundary Endpoints") {
    const std::filesystem::path root = std::filesystem::path(__FILE__).parent_path().parent_path();
    std::ifstream input(root / "tests/fixtures/native_chair_face_zero_cuts.json");
    MINI_CHECK(input.good());
    const nlohmann::json fixture = nlohmann::json::parse(input);
    const double tolerance = 6.954173602564384e-8;
    const std::array<std::array<double, 2>, 2> bounds = {
        {{37.523025442843874, 37.93079963218852}, {42.00854152563501, 42.41631571497966}}
    };

    for (size_t i = 0; i < bounds.size(); ++i)
        check_hollow_boundary_cut(
            fixture,
            i,
            bounds[i],
            tolerance
        );
}

MINI_TEST("CurveIntersection", "Near Parallel Singleton Endpoint") {
    const NurbsCurve a = curve_from_points({{0, 0, 0}, {1, 0, 0}});
    const Point rising(71.0 / 64, std::ldexp(1.0, -26), 0);
    const NurbsCurve b = curve_from_points({{7.0 / 64, 0, 0}, rising});
    const double tolerance = 1e-10;

    for (bool reversed : {false, true}) {
        const NurbsCurve* first = &a;
        const NurbsCurve* second = &b;

        if (reversed) {
            first = &b;
            second = &a;
        }

        const curve_intersection::Result result = curve_intersection::intersect(
            *first,
            *second,
            tolerance
        );
        check_events(
            *first,
            *second,
            result,
            tolerance
        );
        MINI_CHECK(result.overlaps.empty());
        MINI_CHECK(result.points.size() == 1);

        if (result.points.size() == 1)
            MINI_CHECK(result.points[0].point.distance({7.0 / 64, 0, 0}) <= tolerance);
    }
}

MINI_TEST("CurveIntersection", "Near Parallel Interior Crossing") {
    const NurbsCurve a = curve_from_points({{0, 0, 0}, {1, 0, 0}});
    const Point below(0, -std::ldexp(7.0, -32), 0);
    const Point above(1, std::ldexp(57.0, -32), 0);
    const NurbsCurve b = curve_from_points({below, above});
    const double tolerance = 1e-10;

    for (bool reversed : {false, true}) {
        const NurbsCurve* first = &a;
        const NurbsCurve* second = &b;

        if (reversed) {
            first = &b;
            second = &a;
        }

        const curve_intersection::Result result = curve_intersection::intersect(
            *first,
            *second,
            tolerance
        );
        check_events(
            *first,
            *second,
            result,
            tolerance
        );
        MINI_CHECK(result.overlaps.empty());
        MINI_CHECK(result.points.size() == 1);

        if (result.points.size() == 1)
            MINI_CHECK(result.points[0].point.distance({7.0 / 64, 0, 0}) <= tolerance);
    }
}

MINI_TEST("CurveIntersection", "Preserved Windows Dodecahedron Boundary Endpoint") {
    const std::filesystem::path root = std::filesystem::path(__FILE__).parent_path().parent_path();
    std::ifstream input(root / "tests/fixtures/native_windows_dodeca_endpoint20_pair.json");
    MINI_CHECK(input.good());
    const nlohmann::json fixture = nlohmann::json::parse(input);
    const NurbsCurve boundary = NurbsCurve::jsonload(fixture["boundary"]);
    const NurbsCurve cut = NurbsCurve::jsonload(fixture["cut"]);
    const double tolerance = fixture["tolerance"];
    const double endpoint = cut.domain_end();

    for (bool reversed : {false, true}) {
        const NurbsCurve* a = &boundary;
        const NurbsCurve* b = &cut;

        if (reversed) {
            a = &cut;
            b = &boundary;
        }

        const curve_intersection::Result result = curve_intersection::intersect(*a, *b, tolerance);
        check_events(
            *a,
            *b,
            result,
            tolerance
        );
        MINI_CHECK(result.points.size() == 1);
        MINI_CHECK(result.overlaps.empty());

        if (result.points.size() == 1) {
            const curve_intersection::Hit& hit = result.points[0];
            double on_cut = hit.b;
            double on_boundary = hit.a;

            if (reversed) {
                on_cut = hit.a;
                on_boundary = hit.b;
            }

            MINI_CHECK(std::abs(on_cut - endpoint) < 1e-12);
            MINI_CHECK(on_boundary > boundary.domain_start());
            MINI_CHECK(on_boundary < boundary.domain_end());
            MINI_CHECK(
                boundary.point_at(on_boundary).distance(cut.point_at(endpoint)) <= tolerance
            );
        }
    }
}

MINI_TEST("CurveIntersection", "Flat Single Span Distinct Parameter Crossings") {
    const double tolerance = std::ldexp(1.0, -20);
    const double scale = std::ldexp(1.0, -24);
    const NurbsCurve a = curve_from_points(
        {{0, 3 * scale / 16, 0}, {0.5, -5 * scale / 16, 0}, {1, 3 * scale / 16, 0}},
        2
    );
    const NurbsCurve b = curve_from_points({{0, 0, 0}, {1, 0, 0}});
    MINI_CHECK(scale / 2 < tolerance * 0.05);

    for (bool reversed : {false, true}) {
        const NurbsCurve* first_curve = &a;
        const NurbsCurve* second_curve = &b;

        if (reversed) {
            first_curve = &b;
            second_curve = &a;
        }

        const curve_intersection::Result result = curve_intersection::intersect(
            *first_curve,
            *second_curve,
            tolerance
        );
        check_events(
            *first_curve,
            *second_curve,
            result,
            tolerance
        );
        bool first = false;
        bool second = false;
        bool range = false;

        for (const curve_intersection::Hit& hit : result.points) {
            first = first ||
                (std::abs(hit.a - 0.25) <= tolerance && std::abs(hit.b - 0.25) <= tolerance);
            second = second ||
                (std::abs(hit.a - 0.75) <= tolerance && std::abs(hit.b - 0.75) <= tolerance);
        }

        for (const curve_intersection::Overlap& shared : result.overlaps) {
            const bool covers = shared.a0 <= 0.25 && shared.a1 >= 0.75 && shared.b0 <= 0.25 &&
                shared.b1 >= 0.75;
            const bool bounded = shared.a0 >= 0 && shared.a1 <= 1 && shared.b0 >= 0 &&
                shared.b1 <= 1;
            const double shift = std::max(
                std::abs(shared.a0 - shared.b0),
                std::abs(shared.a1 - shared.b1)
            );
            const bool correspondence = std::hypot(shift, 3 * scale / 16) <= tolerance;
            range = range || (covers && bounded && correspondence);
        }

        MINI_CHECK((first && second) || range);
    }
}

MINI_TEST("CurveIntersection", "Certified Flat Range Raw Domains And Reversal") {
    const double tolerance = std::ldexp(1.0, -20);
    const double scale = std::ldexp(1.0, -24);
    NurbsCurve a = curve_from_points(
        {{0, 3 * scale / 16, 0}, {0.5, -5 * scale / 16, 0}, {1, 3 * scale / 16, 0}},
        2
    );
    NurbsCurve b = curve_from_points({{0, 0, 0}, {1, 0, 0}});
    MINI_CHECK(a.to_rational() && b.to_rational());

    for (NurbsCurve* curve : {&a, &b})
        for (int i = 0; i < curve->cv_count(); ++i) {
            const Point point = curve->get_cv(i);
            double weight = 3.0;

            if (curve == &a)
                weight = 2.0;

            MINI_CHECK(curve->set_cv_4d(
                i,
                point[0] * weight,
                point[1] * weight,
                0,
                weight
            ));
        }

    MINI_CHECK(a.set_domain(-7, 13) && b.set_domain(32, 35));
    MINI_CHECK(b.reverse());

    for (bool swapped : {false, true}) {
        const NurbsCurve* first = &a;
        const NurbsCurve* second = &b;

        if (swapped) {
            first = &b;
            second = &a;
        }

        const curve_intersection::Result result = curve_intersection::intersect(
            *first,
            *second,
            tolerance
        );
        check_events(
            *first,
            *second,
            result,
            tolerance
        );
        MINI_CHECK(result.points.empty());
        MINI_CHECK(result.overlaps.size() == 1);

        if (result.overlaps.size() == 1) {
            const curve_intersection::Overlap& range = result.overlaps[0];
            MINI_CHECK(range.a0 == first->domain_start() && range.a1 == first->domain_end());
            MINI_CHECK(range.b0 == second->domain_end() && range.b1 == second->domain_start());
        }
    }
}

MINI_TEST("CurveIntersection", "Flat Range Beyond Tolerance Is Rejected") {
    const double tolerance = std::ldexp(1.0, -20);
    const NurbsCurve a = curve_from_points({{0, 0, 0}, {1, 0, 0}});

    for (bool crossing : {false, true}) {
        double start_y = 2 * tolerance;
        size_t expected_hits = 0;

        if (crossing) {
            start_y = -2 * tolerance;
            expected_hits = 1;
        }

        const Point start(0, start_y, 0);
        const NurbsCurve b = curve_from_points({start, {1, 2 * tolerance, 0}});

        for (bool swapped : {false, true}) {
            const NurbsCurve* first = &a;
            const NurbsCurve* second = &b;

            if (swapped) {
                first = &b;
                second = &a;
            }

            const curve_intersection::Result result = curve_intersection::intersect(
                *first,
                *second,
                tolerance
            );
            check_events(
                *first,
                *second,
                result,
                tolerance
            );
            MINI_CHECK(result.overlaps.empty());
            MINI_CHECK(result.points.size() == expected_hits);

            if (crossing && result.points.size() == 1)
                MINI_CHECK(result.points[0].point.distance({0.5, 0, 0}) <= tolerance);
        }
    }
}

MINI_TEST("CurveIntersection", "Extended Line Retains Both Flat Parameter Branches") {
    const double tolerance = std::ldexp(1.0, -20);
    const double scale = std::ldexp(1.0, -24);
    const NurbsCurve a = curve_from_points(
        {{0, 3 * scale / 16, 0}, {0.5, -5 * scale / 16, 0}, {1, 3 * scale / 16, 0}},
        2
    );
    const NurbsCurve b = curve_from_points({{-1, 0, 0}, {2, 0, 0}});
    MINI_CHECK(scale / 2 < tolerance * 0.05);

    for (bool swapped : {false, true})
        check_extended_flat_branch_direction(
            a,
            b,
            scale,
            tolerance,
            swapped
        );
}

MINI_TEST("CurveIntersection", "Clipped Range Keeps Raw Domains And Reversal") {
    const double tolerance = std::ldexp(1.0, -20);
    const double scale = std::ldexp(1.0, -24);
    NurbsCurve a = curve_from_points(
        {{0, 3 * scale / 16, 0}, {0.5, -5 * scale / 16, 0}, {1, 3 * scale / 16, 0}},
        2
    );
    NurbsCurve b = curve_from_points({{-1, 0, 0}, {2, 0, 0}});
    MINI_CHECK(a.to_rational() && b.to_rational());

    for (NurbsCurve* curve : {&a, &b})
        for (int i = 0; i < curve->cv_count(); ++i) {
            const Point point = curve->get_cv(i);
            double weight = 3.0;

            if (curve == &a)
                weight = 2.0;

            MINI_CHECK(curve->set_cv_4d(
                i,
                point[0] * weight,
                point[1] * weight,
                0,
                weight
            ));
        }

    MINI_CHECK(a.set_domain(-7, 13) && b.set_domain(32, 35) && b.reverse());

    for (bool swapped : {false, true})
        check_clipped_raw_domain_direction(
            a,
            b,
            tolerance,
            swapped
        );
}

MINI_TEST("CurveIntersection", "Close Endpoints Cannot Certify Distant Interior") {
    const double tolerance = std::ldexp(1.0, -20);
    const double end = 127 * tolerance / 128;
    const double middle = 133 * tolerance / 128;
    const NurbsCurve a = curve_from_points({{0, end, 0}, {0.5, middle, 0}, {1, end, 0}}, 2);
    const NurbsCurve b = curve_from_points({{-1, 0, 0}, {2, 0, 0}});
    MINI_CHECK(end < tolerance && middle - end < tolerance * 0.05);
    MINI_CHECK(a.point_at(0.5).distance({0.5, 0, 0}) > tolerance);

    for (bool swapped : {false, true}) {
        const NurbsCurve* first = &a;
        const NurbsCurve* second = &b;

        if (swapped) {
            first = &b;
            second = &a;
        }

        const curve_intersection::Result result = curve_intersection::intersect(
            *first,
            *second,
            tolerance
        );
        check_events(
            *first,
            *second,
            result,
            tolerance
        );
        MINI_CHECK(result.overlaps.empty());
    }
}

MINI_TEST("CurveIntersection", "Dense Knot Spans Preserve Sparse Events") {
    for (int variant = 0; variant < 3; ++variant) {
        std::vector<Point> horizontal;
        std::vector<Point> vertical;

        for (int i = 0; i <= 512; ++i) {
            const double t = -1 + i / 256.0;
            horizontal.push_back({t, 0, 0});

            if (variant == 1)
                vertical.push_back(Point(t, 0, 1));
            else
                vertical.push_back(Point(.125, t, 0));
        }

        NurbsCurve a = curve_from_points(horizontal, 3);
        NurbsCurve b = curve_from_points(vertical, 3);
        MINI_CHECK(a.get_span_vector().size() > 500 && b.get_span_vector().size() > 500);
        MINI_CHECK(a.set_domain(-7, 13) && b.set_domain(32, 35));

        if (variant == 2) {
            MINI_CHECK(b.reverse() && a.to_rational() && b.to_rational());

            for (NurbsCurve* curve : {&a, &b})
                for (int i = 0; i < curve->cv_count(); ++i) {
                    const Point point = curve->get_cv(i);
                    MINI_CHECK(curve->set_cv_4d(
                        i,
                        2 * point[0],
                        2 * point[1],
                        2 * point[2],
                        2
                    ));
                }
        }

        const curve_intersection::Result result = curve_intersection::intersect(a, b, 1e-7);
        check_events(
            a,
            b,
            result,
            1e-7
        );
        MINI_CHECK(result.overlaps.empty());
        size_t expected_points = 1;

        if (variant == 1)
            expected_points = 0;

        MINI_CHECK(result.points.size() == expected_points);

        if (variant != 1 && result.points.size() == 1) {
            MINI_CHECK(result.points[0].point.distance({.125, 0, 0}) <= 1e-7);
            MINI_CHECK(!result.points[0].tangent);
        }
    }
}

MINI_TEST("CurveIntersection", "Certified Disjoint Before Coordinate Resolution") {
    const std::filesystem::path root = std::filesystem::path(__FILE__).parent_path().parent_path();
    std::ifstream input(root / "tests/fixtures/native_hollow_affine_disjoint_curve_pair.json");
    MINI_CHECK(input.good());
    const nlohmann::ordered_json fixture = nlohmann::ordered_json::parse(input);
    const NurbsCurve a = NurbsCurve::jsonload(fixture.at("section_pcurve"));
    const NurbsCurve b = NurbsCurve::jsonload(fixture.at("boundary_pcurve"));
    const double tolerance = fixture.at("uv_tolerance");
    MINI_CHECK(a.cv_count() == 2053 && b.cv_count() == 2);

    for (int i = 0; i < a.cv_count(); ++i)
        MINI_CHECK(a.get_cv(i)[1] - b.get_cv(0)[1] > 0.1);

    for (bool swapped : {false, true}) {
        const NurbsCurve* left = &a;
        const NurbsCurve* right = &b;

        if (swapped) {
            left = &b;
            right = &a;
        }

        const curve_intersection::Result events = curve_intersection::intersect(
            *left,
            *right,
            tolerance
        );
        MINI_CHECK(events.complete && events.failure.empty());
        MINI_CHECK(events.points.empty() && events.overlaps.empty());
    }

    NurbsCurve first = NurbsCurve::create(false, 1, {{0x1p40, 0, 0}, {0x1p40 + 1, 0, 0}});
    NurbsCurve second = NurbsCurve::create(false, 1, {{0x1p40, 1, 0}, {0x1p40 + 1, 1, 0}});
    MINI_CHECK(second.to_rational());

    for (int i = 0; i < second.cv_count(); ++i) {
        const Point point = second.get_cv(i);
        double weight = 2.0;

        if (i != 0)
            weight = 3.0;

        MINI_CHECK(second.set_cv_4d(
            i,
            point[0] * weight,
            point[1] * weight,
            0,
            weight
        ));
    }

    const curve_intersection::Result absent = curve_intersection::intersect(first, second, 1e-7);
    MINI_CHECK(absent.complete && absent.points.empty() && absent.overlaps.empty());
    const curve_intersection::Result unresolved = curve_intersection::intersect(first, first, 1e-7);
    MINI_CHECK(!unresolved.complete && !unresolved.failure.empty());
}

MINI_TEST("CurveIntersection", "Long Diagonal Across A Fine Circle") {
    const NurbsCurve circle = Primitives::circle(
        0.5,
        0.5,
        0,
        0.5
    );
    const NurbsCurve line = NurbsCurve::create(false, 1, {Point(0.05, 0.88, 0), Point(0.61, 0, 0)});
    const curve_intersection::Result events = curve_intersection::intersect(line, circle, 9e-11);
    MINI_CHECK(events.complete && events.points.size() == 2);

    for (const curve_intersection::Hit& hit : events.points)
        MINI_CHECK(std::abs(hit.point.distance(Point(0.5, 0.5, 0)) - 0.5) < 1e-9);
}

MINI_TEST("CurveIntersection", "Mapped Parameters Stay In Their Domains") {
    NurbsCurve first = NurbsCurve::create(false, 1, {Point(0, 0, 0), Point(10, 0, 0)});
    NurbsCurve second = NurbsCurve::create(false, 1, {Point(10, 0, 0), Point(10, 10, 0)});
    MINI_CHECK(first.set_domain(0.088838268792710812, 0.38963737487215816));
    MINI_CHECK(second.set_domain(0.19174646686048263, 0.81571622934461618));
    const curve_intersection::Result events = curve_intersection::intersect(first, second, 1e-7);
    MINI_CHECK(events.complete && events.points.size() == 1);
    MINI_CHECK(events.points[0].a <= first.domain_end());
    MINI_CHECK(events.points[0].b >= second.domain_start());
}

MINI_TEST("CurveIntersection", "Copies Of A Section Overlap On Every Span") {
    NurbsCurve section(
        3,
        true,
        3,
        5
    );
    const std::vector<double> knots = {
        0.6620535187772069,
        0.6620535187772069,
        0.75,
        0.75,
        0.8325880516319826,
        0.8325880516319826
    };

    for (size_t i = 0; i < knots.size(); ++i)
        MINI_CHECK(section.set_nurbsknot(static_cast<int>(i), knots[i]));

    MINI_CHECK(section.set_cv_4d(
        0,
        -44.62401154788048,
        -74.26682656964599,
        -160.2879964898795,
        0.8664216026479974
    ));
    MINI_CHECK(section.set_cv_4d(
        1,
        -24.87502130165296,
        -89.69642881253571,
        -165.93839330319105,
        0.896964288125357
    ));
    MINI_CHECK(section.set_cv_4d(
        2,
        0.0,
        -100.0,
        -185.0,
        1.0
    ));
    MINI_CHECK(section.set_cv_4d(
        3,
        23.35942854158384,
        -90.32420788879081,
        -167.09978459426299,
        0.9032420788879081
    ));
    MINI_CHECK(section.set_cv_4d(
        4,
        42.19843759506744,
        -76.12799628948137,
        -161.02632050174694,
        0.8704125432526861
    ));
    const curve_intersection::Result events = curve_intersection::intersect(section, section, 1e-7);
    MINI_CHECK(events.complete && events.points.empty() && events.overlaps.size() == 1);
    MINI_CHECK(events.overlaps[0].a0 == section.domain_start());
    MINI_CHECK(events.overlaps[0].a1 == section.domain_end());
}

MINI_TEST("CurveIntersection", "Straight Pairs In Closed Form") {
    const NurbsCurve a = segment({0, 0, 0}, {2, 0, 0});
    check_straight_crossings_and_misses(a);
    check_straight_overlaps_and_collinear(a);
    check_straight_distant_and_weighted(a);
}

MINI_TEST("CurveIntersection", "Trim Piece Is The Trim Of The Whole Curve") {
    std::vector<Point> points;

    for (int i = 0; i <= 12; ++i)
        points.push_back(Point(i, std::sin(0.7 * i), 0.1 * i * i));

    const std::vector<NurbsCurve> curves = {
        NurbsCurve::create_interpolated(points),
        Primitives::circle(
            1,
            2,
            3,
            4
        ),
        NurbsCurve::create(false, 2, points)
    };

    for (const NurbsCurve& curve : curves)
        check_curve_trim_pieces(curve);
}

MINI_TEST("CurveIntersection", "Spans Apart By Their Control Boxes Are Passed By") {
    const NurbsCurve circle = Primitives::circle(
        0,
        0,
        0,
        1
    );
    const std::vector<std::pair<double, size_t>> expected = {{2.5, 0}, {1.9, 0}, {1.2, 2}};

    for (const std::pair<double, size_t>& item : expected) {
        const curve_intersection::Result events = across(circle, item.first, 0.0);
        MINI_CHECK(events.complete);
        MINI_CHECK(events.overlaps.empty());
        MINI_CHECK(events.points.size() == item.second);
    }

    const curve_intersection::Result touching = across(circle, std::sqrt(2.0), 0.0);
    MINI_CHECK(touching.complete && touching.points.size() == 1 && touching.points[0].tangent);
    MINI_CHECK(touching.points[0].point.distance({std::sqrt(0.5), std::sqrt(0.5), 0}) < 1e-7);
    MINI_CHECK(across(circle, std::sqrt(2.0), 2e-7).points.empty());
    MINI_CHECK(across(circle, std::sqrt(2.0), 2e-8).points.size() == 1);
}

MINI_TEST("CurveIntersection", "Ends Away From The Other Curve Are Not Matched And Overlaps Stay") {
    const NurbsCurve wave = curve_from_points(
        {{0, 0, 0}, {1, 1, 0}, {2, -1, 0}, {3, 1, 0}, {4, 0, 0}},
        3
    );
    const curve_intersection::Result crossed = curve_intersection::intersect(
        wave,
        curve_from_points({{2, -3, 0}, {2, 3, 0}}),
        1e-7
    );
    MINI_CHECK(crossed.complete && crossed.overlaps.empty() && crossed.points.size() == 1);
    const curve_intersection::Result inside = curve_intersection::intersect(
        wave,
        curve_from_points({{2, -3, 0}, {2, 0.4, 0}}),
        1e-7
    );
    MINI_CHECK(inside.complete && inside.overlaps.empty() && inside.points.size() == 1);

    for (const bool reversed : {false, true}) {
        NurbsCurve piece = wave;
        MINI_CHECK(piece.trim(0.2, 0.7) && (!reversed || piece.reverse()));
        const curve_intersection::Result shared = curve_intersection::intersect(wave, piece, 1e-7);
        MINI_CHECK(shared.complete && shared.overlaps.size() == 1);
        MINI_CHECK(std::abs(shared.overlaps[0].a0 - 0.2) < 1e-9);
        MINI_CHECK(std::abs(shared.overlaps[0].a1 - 0.7) < 1e-9);
    }
}

MINI_TEST("CurveIntersection", "Arcs Of One Circle With Ends A Rounding Apart Overlap Whole") {
    const std::vector<std::array<double, 4>> edge_cvs = {
        {70.0, -3.391901413832837e-14, -10.0, 1.0},
        {49.49747468305835, 3.5355339059327133, -7.0710678118654755, 0.7071067811865476},
        {65.00000000000004, 5.0, -10.0, 1.0},
        {42.42640687119288, 3.5355339059327635, -7.0710678118654755, 0.7071067811865476},
        {60.0, 3.675178358715236e-14, -10.0, 1.0}
    };
    const std::vector<std::array<double, 4>> arc_cvs = {
        {60.0, 0.0, -10.0, 1.0},
        {42.42640687119285, 3.5355339059327378, -7.0710678118654755, 0.7071067811865476},
        {65.0, 5.0, -10.0, 1.0},
        {54.86148313645389, 4.042251898497687, -8.084503796995373, 0.8084503796995373},
        {60.122493330932436, 2.198698493396876, -8.674443341932768, 0.8674443341932769}
    };
    const NurbsCurve edge = five_point_arc(
        edge_cvs,
        {3.1415926535897865, 4.712388980384683, 6.283185307179579}
    );
    const NurbsCurve arc = five_point_arc(arc_cvs, {0.0, 0.5, 0.8269956557486283});
    const curve_intersection::Result shared = curve_intersection::intersect(edge, arc, 1e-7);
    MINI_CHECK(shared.complete && shared.points.empty() && shared.overlaps.size() == 1);
    MINI_CHECK(shared.overlaps[0].a1 == edge.domain_end());
    MINI_CHECK(std::abs(shared.overlaps[0].b0 - arc.domain_end()) < 1e-12);
}

MINI_TEST("CurveIntersection", "Curved Partial Overlap Within Tolerance And High Degree Crossing") {
    const NurbsCurve wave = curve_from_points(
        {{0, 0, 0}, {1, 0.6, 0.2}, {2, -0.5, 0.1}, {3, 0.4, -0.2}, {4, 0, 0}},
        3
    );

    for (const bool reversed : {false, true})
        check_curved_partial_overlap_piece(wave, reversed);

    std::vector<Point> pa;
    std::vector<Point> pb;
    const double ang = 0.07;

    for (int i = 0; i <= 14; ++i) {
        const double s = -5.0 + 10.0 * i / 14.0;
        const double bend = 0.15 * std::sin(0.5 * s);
        const Point q(s - bend, s + bend, 0.05 * s * s);
        pa.push_back(q);
        pb.push_back(Point(
            q[0] * std::cos(ang) - q[1] * std::sin(ang),
            q[0] * std::sin(ang) + q[1] * std::cos(ang),
            q[2]
        ));
    }

    const NurbsCurve high_a = NurbsCurve::create(false, 14, pa);
    const NurbsCurve high_b = NurbsCurve::create(false, 14, pb);
    const std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
    const curve_intersection::Result crossed = curve_intersection::intersect(high_a, high_b, 1e-4);
    const double ms =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    MINI_CHECK(crossed.complete && crossed.overlaps.empty() && crossed.points.size() == 1);
    MINI_CHECK(ms < 50.0);
}

MINI_TEST("CurveIntersection", "Two Arcs Of One Circle Written Apart") {
    NurbsCurve section = curve_from_points({{0, 0, 0}, {0, 0, 0}, {0, 0, 0}}, 2);
    NurbsCurve edge = curve_from_points({{0, 0, 0}, {0, 0, 0}, {0, 0, 0}}, 2);

    MINI_CHECK(section.to_rational());
    MINI_CHECK(edge.to_rational());
    MINI_CHECK(section.set_cv_4d(
        0,
        -217.14621981363265,
        -75.81239490116069,
        24.99999999993236,
        1.0
    ));
    MINI_CHECK(section.set_cv_4d(
        1,
        -186.07390870623772,
        -135.19060802726912,
        23.938738017041967,
        0.9575495206842695
    ));
    MINI_CHECK(section.set_cv_4d(
        2,
        -139.2037443733802,
        -183.09100893389225,
        24.99999999993236,
        1.0
    ));
    MINI_CHECK(edge.set_cv_4d(
        0,
        -209.7124273019161,
        -94.44944592287743,
        25.0,
        1.0
    ));
    MINI_CHECK(edge.set_cv_4d(
        1,
        -179.99987607605496,
        -143.17836642665281,
        24.230306381424224,
        0.969212255256969
    ));
    MINI_CHECK(edge.set_cv_4d(
        2,
        -139.20374437338023,
        -183.09100893389225,
        25.0,
        1.0
    ));
    MINI_CHECK(section.set_domain(0.3359001084398625, 0.9207369529960578));
    MINI_CHECK(edge.set_domain(0.42316657103957933, 0.9207369529960577));

    for (bool swapped : {false, true})
        check_two_arcs_written_apart_direction(section, edge, swapped);
}

MINI_TEST("CurveIntersection", "A Dense Cubic Along A High Degree Curve Overlaps It Whole") {
    std::vector<Point> controls;

    for (int i = 0; i <= 8; ++i) {
        const double angle = 0.4 * i;
        controls.push_back(Point(2.0 * std::cos(angle), 2.0 * std::sin(angle), 0.15 * i * i));
    }

    const NurbsCurve edge = NurbsCurve::create(false, 8, controls);
    std::vector<Point> samples;
    const std::pair<double, double> domain = edge.domain();

    for (int i = 0; i <= 400; ++i)
        samples.push_back(edge.point_at(domain.first + (domain.second - domain.first) * i / 400.0));

    const NurbsCurve section = NurbsCurve::create_interpolated(samples);

    MINI_CHECK(edge.is_valid());
    MINI_CHECK(section.is_valid());
    MINI_CHECK(section.cv_count() > 400);

    const std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
    const curve_intersection::Result result = curve_intersection::intersect(section, edge, 1e-6);
    const std::chrono::steady_clock::duration taken = std::chrono::steady_clock::now() - t0;
    const double ms = std::chrono::duration<double, std::milli>(taken).count();

    MINI_CHECK(result.complete);
    MINI_CHECK(!result.overlaps.empty());
    MINI_CHECK(result.points.size() <= 2);
    MINI_CHECK(ms < 1000.0);

    double covered = 0.0;

    for (const curve_intersection::Overlap& shared : result.overlaps)
        covered += shared.a1 - shared.a0;

    MINI_CHECK(std::abs(covered - (section.domain_end() - section.domain_start())) < 1e-6);
}

MINI_TEST("CurveIntersection", "Cubic Fit Of An Arc Coincides With The Rational Arc") {
    const NurbsCurve arc = quarter_arc(10.0);
    const NurbsCurve fit = quarter_fit(10.0, std::vector<double>(8, 0.0));
    double apart = 0.0;

    for (int i = 0; i <= 64; ++i) {
        const Point p = fit.point_at(i / 8.0);
        apart = std::max(apart, std::abs(p.distance({0, 0, 0}) - 10.0));
    }

    MINI_CHECK(apart > 1e-10 && apart < 5e-8);

    for (bool swapped : {false, true}) {
        const NurbsCurve* first = &fit;
        const NurbsCurve* second = &arc;

        if (swapped) {
            first = &arc;
            second = &fit;
        }

        const curve_intersection::Result result = curve_intersection::intersect(
            *first,
            *second,
            1e-7
        );
        check_events(
            *first,
            *second,
            result,
            1e-7
        );
        MINI_CHECK(result.overlaps.size() == 1);
        const curve_intersection::Overlap& shared = result.overlaps[0];
        MINI_CHECK(shared.a0 == first->domain_start());
        MINI_CHECK(shared.a1 == first->domain_end());
        MINI_CHECK(std::min(shared.b0, shared.b1) == second->domain_start());
        MINI_CHECK(std::max(shared.b0, shared.b1) == second->domain_end());

        for (const curve_intersection::Hit& hit : result.points)
            MINI_CHECK(hit.tangent);
    }
}

MINI_TEST("CurveIntersection", "Cubic Fit Beside Or Weaving About An Arc Is No Overlap") {
    const NurbsCurve arc = quarter_arc(10.0);
    const NurbsCurve beside = quarter_fit(10.0, std::vector<double>(8, 5e-7));
    std::vector<double> lifts(8, 3e-7);

    for (int i = 1; i < 8; i += 2)
        lifts[i] = -3e-7;

    const NurbsCurve weaving = quarter_fit(10.0, lifts);

    for (const NurbsCurve* fit : {&beside, &weaving}) {
        const curve_intersection::Result result = curve_intersection::intersect(*fit, arc, 1e-7);
        check_events(
            *fit,
            arc,
            result,
            1e-7
        );
        MINI_CHECK(result.overlaps.empty());
        MINI_CHECK((fit == &beside) == result.points.empty());
    }
}
}
