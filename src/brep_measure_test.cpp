#include "bop.h"
#include "brep_check.h"
#include "brep_classify.h"
#include "brep_assemble.h"
#include "tolerance.h"
#include "brep_measure.h"
#include "brep_measure_polynomial.h"
#include "brep_measure_plane.h"
#include "brep_sweep.h"
#include "file_step.h"
#include "mini_test.h"
#include "xform.h"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>

using namespace laika_cpp;
using namespace laika_cpp::mini_test;

namespace {

/// The plane of a surface as a cubic of 128 uneven spans each way.
NurbsSurface dense_plane(const NurbsSurface& source) {
    NurbsSurface result(
        3,
        false,
        4,
        4,
        131,
        131
    );

    const std::array<double, 2> powers = {1.7, 1.3};

    for (int dir = 0; dir < 2; ++dir) {
        const std::pair<double, double> domain = source.domain(dir);
        std::vector<double>& knots = result.m_nurbsknot[dir];
        knots.assign(3, domain.first);

        for (int i = 1; i < 128; ++i)
            knots.push_back(
                domain.first + (domain.second - domain.first) * std::pow(i / 128.0, powers[dir])
            );

        knots.insert(knots.end(), 3, domain.second);
    }

    for (int i = 0; i < 131; ++i)
        for (int j = 0; j < 131; ++j) {
            const std::vector<double>& u = result.m_nurbsknot[0];
            const std::vector<double>& v = result.m_nurbsknot[1];
            const Point point = source.point_at(
                (u[i] + u[i + 1] + u[i + 2]) / 3,
                (v[j] + v[j + 1] + v[j + 2]) / 3
            );

            MINI_CHECK(result.set_cv(i, j, point));
        }

    return result;
}

/// The plane of a surface as a raised rational surface of uneven rows.
NurbsSurface rational_plane(const NurbsSurface& source) {
    NurbsSurface result(
        3,
        true,
        3,
        2,
        3,
        5
    );
    const std::pair<double, double> u = source.domain(0);
    const std::pair<double, double> v = source.domain(1);
    const std::array<double, 5> shares = {0, 0.17, 0.43, 0.81, 1};
    result.m_nurbsknot[0] = {u.first, u.first, u.second, u.second};

    for (int j = 0; j < 5; ++j) {
        const double parameter = v.first + (v.second - v.first) * shares[j];
        result.m_nurbsknot[1][j] = parameter;
        const Point a = source.point_at(u.first, parameter);
        const Point b = source.point_at(u.second, parameter);
        const std::array<Point, 3> controls = {a, a + (b - a) * 0.25, b};

        for (int i = 0; i < 3; ++i)
            MINI_CHECK(result.set_cv_4d(
                i,
                j,
                controls[i][0] * (i + 1),
                controls[i][1] * (i + 1),
                controls[i][2] * (i + 1),
                i + 1
            ));
    }

    MINI_CHECK(result.increase_degree(0, 6));

    return result;
}

/// Write a record with the seconds since the start.
void save_record(
    nlohmann::ordered_json& record,
    const std::filesystem::path& path,
    const std::chrono::steady_clock::time_point& started
) {
    const std::chrono::duration<double> taken = std::chrono::steady_clock::now() - started;
    record["elapsed_seconds"] = taken.count();
    std::ofstream(path) << record.dump(2);
}

/// The volume of a model, written with its record beside the build.
double measured_fixture(const BRep& source, const std::string& name) {
    const std::filesystem::path folder = "build/native-geometry-tests";
    const std::filesystem::path path = folder / (name + ".measure.json");
    std::filesystem::create_directories(folder);
    source.file_json_dump((folder / (name + ".brep.json")).string());
    const std::chrono::steady_clock::time_point started = std::chrono::steady_clock::now();
    nlohmann::ordered_json record = {{"stage", "volume"}, {"tolerance", 1e-8}};
    save_record(record, path, started);

    try {
        const double value = brep_measure::volume(source, 1e-8);
        record["volume"] = value;
        record["stage"] = "complete";
        save_record(record, path, started);

        return value;
    } catch (const std::exception& error) {
        record["failure"] = error.what();
        record["stage"] = "failed";
        save_record(record, path, started);
        throw;
    }
}

/// Weigh the far end of every line by four.
template <class T>
void weigh_ends(std::vector<T>& curves) {
    for (T& item : curves) {
        NurbsEdit<T> curve = edit(item);

        MINI_CHECK(curve->cv_count() == 2);
        MINI_CHECK(curve->to_rational());

        for (int d = 0; d < curve->cv_size(); ++d)
            curve->cv(1)[d] *= 4;
    }
}

/// Counts the work of a cache and throws past the budget.
struct Charge {
    size_t& work; // The work counted so far.

    /// Count one step.
    void operator()() const {
        if (++work > 200000)
            throw std::runtime_error("test cache budget");
    }
};

/// Counts no work.
void no_charge() {
}

/// Whether two intervals have the same ends.
bool same(const nurbs_interval::Interval& a, const nurbs_interval::Interval& b) {
    return a.lo == b.lo && a.hi == b.hi;
}

/// The widest gap any vertex of the model covers.
double widest_gap(const BRep& b) {
    return std::ranges::max(brep_measure::vertex_gaps(b));
}

/// Drop the uses whose index is listed.
void drop_uses(std::vector<BRepRef>& uses, const std::vector<int>& listed) {
    std::vector<BRepRef> kept;

    for (const BRepRef& use : uses)
        if (std::find(listed.begin(), listed.end(), use.index) == listed.end())
            kept.push_back(use);

    uses = kept;
}

}

MINI_TEST("BRep Native Measure", "Analytical Primitive Volumes") {
    const std::vector<std::pair<BRep, double>> cases = {
        {BRep::create_box(2, 3, 4), 24},
        {BRep::create_sphere(2), 32 * Tolerance::PI / 3},
        {BRep::create_cylinder(2, 3), 12 * Tolerance::PI},
        {BRep::create_cone(2, 3), 4 * Tolerance::PI},
        {BRep::create_torus(3, 0.5), 1.5 * Tolerance::PI * Tolerance::PI},
        {
            BRep::create_block_with_hole(
                4,
                4,
                2,
                1
            ),
            32 - Tolerance::TWO_PI
        }
    };

    for (const std::pair<BRep, double>& entry : cases) {
        const BRep& shape = entry.first;
        const double expected = entry.second;
        const double measured = shape.volume_exact(1e-8);

        MINI_CHECK(std::abs(measured - expected) <= std::abs(expected) * 1e-8);
    }
}

MINI_TEST("BRep Native Measure", "Passes Share Sums Of One Support Only") {
    BRep pair = BRep::create_sphere(1.0).boolean_union(
        BRep::create_sphere(2.0).transformed(Xform::translation(5, 0, 0))
    );

    MINI_CHECK(pair.is_valid());
    MINI_CHECK(pair.is_solid());
    MINI_CHECK(pair.m_surfaces.size() == 2);

    for (double tolerance : {1e-6, 1e-8, 1e-10})
        MINI_CHECK(
            std::abs(pair.volume_exact(tolerance) - 12 * Tolerance::PI) <=
                12 * Tolerance::PI * tolerance
        );

    const BRep torus = BRep::create_torus(3, 0.5).transformed(Xform::translation(0.3, -0.2, 0.1));

    for (double tolerance : {1e-6, 1e-8, 1e-10})
        MINI_CHECK(
            std::abs(torus.volume_exact(tolerance) - 1.5 * Tolerance::PI * Tolerance::PI) <=
                1.5 * Tolerance::PI * Tolerance::PI * tolerance
        );
}

MINI_TEST("BRep Native Measure", "Translation Scale And Inactive Geometry") {
    const BRep original = BRep::create_sphere(2);
    const double expected = 32 * Tolerance::PI / 3;

    for (double scale : {0.001, 1.0, 1000.0}) {
        BRep shape = original.transformed(Xform::scale_xyz(scale, scale, scale));
        shape.transform(Xform::translation(1e5, -2e5, 3e5));
        const double measured = shape.volume_exact(1e-7);

        MINI_CHECK(std::abs(measured / (scale * scale * scale) - expected) < expected * 1e-6);
    }

    BRep extra = original;
    extra.add_surface(BRep::create_box(100, 100, 100).m_surfaces[0].nurbs());

    MINI_CHECK(std::abs(brep_measure::volume(extra, 1e-8) - expected) < expected * 1e-8);
}

MINI_TEST("BRep Native Measure", "Original Rhino Chair Volumes") {
    const std::filesystem::path root = std::filesystem::path(__FILE__).parent_path().parent_path();
    const std::vector<BRep> chairs = file_step::read_file_step_breps(
        (root / "tests/fixtures/solidbrep.stp").string()
    );

    MINI_CHECK(chairs.size() == 2);

    const std::array<double, 2> expected = {2944.704344237949, 2944.7043442379395};
    nlohmann::ordered_json values = nlohmann::ordered_json::array();

    for (size_t i = 0; i < chairs.size(); ++i) {
        const double measured = chairs[i].volume_exact(1e-8);

        MINI_CHECK(std::abs(measured - expected[i]) <= expected[i] * 1e-7);

        nlohmann::ordered_json value;
        value["chair"] = i;
        value["native_volume"] = measured;
        value["occt_direct_step_volume"] = expected[i];
        values.push_back(value);
    }

    std::ofstream(root / "build/native-geometry-tests/chair_native_volumes.json") << values.dump(2);
}

MINI_TEST("BRep Native Measure", "Nonuniform Dense Polynomial Support") {
    BRep source = BRep::create_box(2, 3, 4);
    const NurbsSurface original = source.m_surfaces[0].nurbs();
    source.m_surfaces[0] = dense_plane(original);

    for (int i = 0; i <= 9; ++i)
        for (int j = 0; j <= 11; ++j) {
            const double u = original.domain(0).first +
                (original.domain(0).second - original.domain(0).first) * i / 9.0;
            const double v = original.domain(1).first +
                (original.domain(1).second - original.domain(1).first) * j / 11.0;

            MINI_CHECK(
                source.m_surfaces[0].nurbs().point_at(u, v).distance(original.point_at(u, v)) <
                    1e-12
            );
        }

    MINI_CHECK(std::abs(measured_fixture(source, "native_measure_dense_polynomial") - 24) < 1e-7);
}

/// Every knot line a quintic pcurve crosses bends the integrand and starts a piece of its own.
MINI_TEST("BRep Native Measure", "Curved Pcurves Split Where They Cross Support Knots") {
    BRep source = BRep::create_box(2, 3, 4);
    source.m_surfaces[0] = dense_plane(source.m_surfaces[0].nurbs());

    for (const BRepRef& wire : source.m_faces[0].wires)
        for (const BRepRef& edge : source.wire_edges(wire))
            MINI_CHECK(
                edit(source.m_curves_2d[source.pcurve_index(edge.index, 0, edge.orientation)])
                    ->increase_degree(5)
            );

    MINI_CHECK(std::abs(brep_measure::volume(source, 1e-8) - 24) < 24e-14);
}

MINI_TEST("BRep Native Measure", "Exact Rational Walls And Weighted Boundary Parameters") {
    BRep source = BRep::create_box(2, 3, 4);

    for (Surface& item : source.m_surfaces) {
        NurbsSurface surface = item.nurbs();
        surface = rational_plane(surface);
        item = surface;
    }

    weigh_ends(source.m_curves_3d);
    weigh_ends(source.m_curves_2d);

    MINI_CHECK(std::abs(measured_fixture(source, "native_measure_rational_walls") - 24) < 1e-7);
}

MINI_TEST("BRep Native Measure", "Preserved Rational Thickening Span Growth") {
    const std::filesystem::path root = std::filesystem::path(__FILE__).parent_path().parent_path();
    std::ifstream input(root / "tests/fixtures/native_thicken_rational_saddle_result.brep.json");

    MINI_CHECK(input.good());

    const BRep source = BRep::jsonload(nlohmann::json::parse(input));

    MINI_CHECK(source.m_surfaces[1].nurbs().cv_count(0) == 131);
    MINI_CHECK(source.m_surfaces[1].nurbs().cv_count(1) == 131);

    for (size_t i = 2; i < source.m_surfaces.size(); ++i) {
        MINI_CHECK(source.m_surfaces[i].nurbs().degree(0) == 6);
        MINI_CHECK(source.m_surfaces[i].nurbs().is_rational());
    }

    MINI_CHECK(
        std::abs(
            measured_fixture(source, "native_measure_rational_thickening") - 0.4052333254726519
        ) < 3e-5
    );
}

MINI_TEST("BRep Native Measure", "Polynomial Rectangle Orientation And Partial Trim") {
    BRep source = BRep::create_box(2, 3, 4);
    source.m_solids[0].shells[0].orientation = BRepOrientation::Reversed;

    MINI_CHECK(std::abs(measured_fixture(source, "native_measure_reversed_rectangle") + 24) < 1e-7);

    source.m_solids[0].shells[0].orientation = BRepOrientation::Forward;
    const NurbsSurface original = source.m_surfaces[0].nurbs();
    const std::pair<double, double> u = original.domain(0);
    const std::pair<double, double> v = original.domain(1);

    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) {
            const double x = u.first + (2 * i - 0.5) * (u.second - u.first);
            const double y = v.first + (2 * j - 0.5) * (v.second - v.first);

            MINI_CHECK(edit(source.m_surfaces[0])->set_cv(i, j, original.point_at(x, y)));
        }

    for (const BRepEdge& edge : source.m_edges)
        for (const BRepCurveOnSurface& relation : edge.pcurves)
            if (relation.surface_index == 0) {
                NurbsEdit<Curve2d> edited = edit(source.m_curves_2d[relation.curve_2d_index]);
                NurbsCurve& pc = *edited;

                for (int i = 0; i < pc.cv_count(); ++i) {
                    const Point point = pc.get_cv(i);

                    MINI_CHECK(pc.set_cv(
                        i,
                        {
                            u.first + 0.25 * (u.second - u.first) + 0.5 * (point[0] - u.first),
                            v.first + 0.25 * (v.second - v.first) + 0.5 * (point[1] - v.first),
                            0
                        }
                    ));
                }
            }

    MINI_CHECK(std::abs(measured_fixture(source, "native_measure_partial_rectangle") - 24) < 1e-7);
}

MINI_TEST("BRep Native Measure", "Signed Polynomial Primitive And Span Sides") {
    NurbsSurface plane(
        3,
        false,
        2,
        2,
        2,
        2
    );
    plane.m_nurbsknot[0] = {0, 1};
    plane.m_nurbsknot[1] = {0, 1};

    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j)
            MINI_CHECK(plane.set_cv(i, j, {double(i), double(j), 1}));

    size_t work = 0;
    const Charge charge{work};
    const brep_measure::polynomial::Primitive positive(plane, 200000 - work, charge);

    for (double u : {0.125, 0.375, 0.875}) {
        const nurbs_interval::Interval value = positive.at(u, .375);

        MINI_CHECK(nurbs_interval::finite(value));
        MINI_CHECK(value.lo > 0);
        MINI_CHECK(value.lo <= u / 3);
        MINI_CHECK(value.hi >= u / 3);
    }

    NurbsSurface corner(
        3,
        false,
        2,
        2,
        2,
        3
    );
    corner.m_nurbsknot[0] = {-2, 3};
    corner.m_nurbsknot[1] = {0, 1, 2};
    const std::array<double, 2> sides = {-2, 3};
    const std::array<double, 3> heights = {2, 2, 4};

    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 3; ++j)
            MINI_CHECK(corner.set_cv(i, j, {sides[i], double(j), heights[j]}));

    const brep_measure::polynomial::Primitive sided(corner, 200000 - work, charge);
    const nurbs_interval::Interval left = sided.at(-.5, .5);
    const nurbs_interval::Interval knot = sided.at(-.5, 1);
    const nurbs_interval::Interval right = sided.at(-.5, 1.5);

    MINI_CHECK(left.lo <= 1);
    MINI_CHECK(left.hi >= 1);
    MINI_CHECK(knot.lo <= 0);
    MINI_CHECK(knot.hi >= 0);
    MINI_CHECK(nurbs_interval::magnitude(knot) < 1e-12);
    MINI_CHECK(right.lo <= 0);
    MINI_CHECK(right.hi >= 0);
    MINI_CHECK(nurbs_interval::magnitude(right) < 1e-12);
    MINI_CHECK(work > 0);
    MINI_CHECK(work < 200000);

    const size_t before = work;
    bool rejected = false;

    try {
        const brep_measure::polynomial::Primitive insufficient(corner, 1, charge);
    } catch (const std::runtime_error&) {
        rejected = true;
    }

    MINI_CHECK(rejected);
    MINI_CHECK(work == before);
}

MINI_TEST("BRep Native Measure", "Cached Primitive Bias Remains In Error Check") {
    const nurbs_interval::Interval biased(1 - 1e-4, 1 + 1e-4);

    MINI_CHECK(!brep_measure::polynomial::resolved(biased, biased, 1e-6));
    MINI_CHECK(
        brep_measure::polynomial::resolved(
            nurbs_interval::Interval(1),
            nurbs_interval::Interval(1),
            1e-6
        )
    );
}

MINI_TEST("BRep Native Measure", "Curved Trim Representation And Reversed Volume") {
    BRep shape = BRep::create_box(2, 3, 4);

    for (Curve2d& item : shape.m_curves_2d) {
        NurbsCurve curve = item.nurbs();

        MINI_CHECK(curve.increase_degree(2));

        item = curve;
    }

    MINI_CHECK(std::abs(brep_measure::volume(shape, 1e-8) - 24) < 24e-8);

    for (Curve2d& item : shape.m_curves_2d) {
        NurbsCurve curve = item.nurbs();
        const std::pair<double, double> domain = curve.domain();

        MINI_CHECK(curve.insert_nurbsknot(domain.first + (domain.second - domain.first) * .25));
        MINI_CHECK(curve.insert_nurbsknot(domain.first + (domain.second - domain.first) * .75));

        item = curve;
    }

    MINI_CHECK(std::abs(brep_measure::volume(shape, 1e-8) - 24) < 24e-8);

    shape.m_solids.front().shells.front().orientation = BRepOrientation::Reversed;

    MINI_CHECK(std::abs(brep_measure::volume(shape, 1e-8) + 24) < 24e-8);
}

MINI_TEST("BRep Native Measure", "Analytic Saddle Primitive Off Node And Reversed Domain") {
    NurbsSurface source(
        3,
        false,
        2,
        2,
        2,
        2
    );
    source.m_nurbsknot[0] = {-2, 3};
    source.m_nurbsknot[1] = {1, 5};

    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) {
            const double u = -2 + 5 * i;
            const double v = 1 + 4 * j;

            MINI_CHECK(source.set_cv(i, j, {u, v, u * v + 32}));
        }

    MINI_CHECK(!source.is_planar(nullptr, 1e-12));

    NurbsSurface reversed = source;

    MINI_CHECK(reversed.reverse(0));
    MINI_CHECK(reversed.set_domain(0, 4, 14));
    MINI_CHECK(reversed.set_domain(1, -8, 8));

    size_t work = 0;
    const Charge charge{work};
    const brep_measure::polynomial::Primitive original_cache(source, 200000 - work, charge);
    const brep_measure::polynomial::Primitive reversed_cache(reversed, 200000 - work, charge);

    for (double u : {-1.75, -.25, 1.75, 2.5})
        for (double v : {1.5, 2.25, 4.5}) {
            const double expected = (32 * (u + 2) - v * (u * u - 4) * .5) / 3;
            const double expected_reversed = (32 * (u - 3) - v * (u * u - 9) * .5) / 12;
            const nurbs_interval::Interval forward = original_cache.at(u, v);
            const nurbs_interval::Interval backward = reversed_cache.at(10 - 2 * u, 4 * v - 12);

            MINI_CHECK(nurbs_interval::finite(forward));
            MINI_CHECK(forward.lo > 0);
            MINI_CHECK(nurbs_interval::finite(backward));
            MINI_CHECK(backward.hi < 0);
            MINI_CHECK(forward.lo <= expected);
            MINI_CHECK(forward.hi >= expected);
            MINI_CHECK(backward.lo <= expected_reversed);
            MINI_CHECK(backward.hi >= expected_reversed);
            MINI_CHECK(forward.hi - forward.lo < 1e-10 * std::abs(expected));
            MINI_CHECK(backward.hi - backward.lo < 1e-10 * std::abs(expected_reversed));
        }
}

MINI_TEST("BRep Native Measure", "Repeated Bicubic Primitive Fits Shared Work Budget") {
    NurbsSurface surface(
        3,
        false,
        2,
        2,
        2,
        2
    );
    surface.m_nurbsknot[0] = {0, 1};
    surface.m_nurbsknot[1] = {0, 1};

    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j)
            MINI_CHECK(surface.set_cv(i, j, {double(i), double(j), 1 + double(i * j)}));

    for (int direction = 0; direction < 2; ++direction) {
        MINI_CHECK(surface.increase_degree(direction, 3));

        for (int k = 1; k < 8; ++k)
            MINI_CHECK(surface.insert_nurbsknot(direction, k / 8.0));
    }

    size_t work = 0;
    const Charge charge{work};

    for (int face = 0; face < 6; ++face) {
        const brep_measure::polynomial::Primitive primitive(surface, 200000 - work, charge);

        for (double u : {.17, .43, .91}) {
            const double v = .37;
            const double expected = (u - v * u * u / 2) / 3;
            const nurbs_interval::Interval value = primitive.at(u, v);

            MINI_CHECK(nurbs_interval::finite(value));
            MINI_CHECK(value.lo <= expected);
            MINI_CHECK(value.hi >= expected);
            MINI_CHECK(value.hi - value.lo < 1e-9);
        }
    }

    MINI_CHECK(work < 200000);
}

/// A trim over half a dense support, whose cache is past the budget.
MINI_TEST("BRep Native Measure", "Unaffordable Dense Cache Keeps Trimmed Adaptive Volume") {
    BRep shape = BRep::create_box(2, 3, 4);
    const NurbsSurface original = shape.m_surfaces[0].nurbs();
    const std::pair<double, double> u = original.domain(0);
    const std::pair<double, double> v = original.domain(1);
    NurbsSurface extended = original;

    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j)
            MINI_CHECK(extended.set_cv(
                i,
                j,
                original.point_at(
                    u.first + (2 * i - .5) * (u.second - u.first),
                    v.first + (2 * j - .5) * (v.second - v.first)
                )
            ));

    NurbsSurface dense(
        3,
        false,
        4,
        4,
        7,
        104
    );

    const std::array<int, 2> span_counts = {4, 101};

    for (int dir = 0; dir < 2; ++dir) {
        const std::pair<double, double> domain = extended.domain(dir);
        const int spans = span_counts[dir];
        std::vector<double>& knots = dense.m_nurbsknot[dir];
        knots.assign(3, domain.first);

        for (int i = 1; i < spans; ++i)
            knots.push_back(domain.first + (domain.second - domain.first) * i / spans);

        knots.insert(knots.end(), 3, domain.second);
    }

    for (int i = 0; i < dense.cv_count(0); ++i)
        for (int j = 0; j < dense.cv_count(1); ++j) {
            const std::vector<double>& a = dense.m_nurbsknot[0];
            const std::vector<double>& b = dense.m_nurbsknot[1];
            const double x = (a[i] + a[i + 1] + a[i + 2]) / 3;
            const double y = (b[j] + b[j + 1] + b[j + 2]) / 3;

            MINI_CHECK(dense.set_cv(i, j, extended.point_at(x, y)));
        }

    MINI_CHECK(dense.is_valid());

    const size_t estimate = 404 * (54 * 3 * 3 + 3 * 3 + 3 * 3);

    MINI_CHECK(estimate > 200000);

    shape.m_surfaces[0] = dense;

    for (const BRepEdge& edge : shape.m_edges)
        for (const BRepCurveOnSurface& relation : edge.pcurves)
            if (relation.surface_index == 0) {
                NurbsEdit<Curve2d> edited = edit(shape.m_curves_2d[relation.curve_2d_index]);
                NurbsCurve& pc = *edited;

                for (int i = 0; i < pc.cv_count(); ++i) {
                    const Point point = pc.get_cv(i);

                    MINI_CHECK(pc.set_cv(
                        i,
                        {
                            u.first + .25 * (u.second - u.first) + .5 * (point[0] - u.first),
                            v.first + .25 * (v.second - v.first) + .5 * (point[1] - v.first),
                            0
                        }
                    ));
                }
            }

    MINI_CHECK(shape.is_valid());
    MINI_CHECK(shape.is_solid());
    MINI_CHECK(std::abs(shape.volume_exact(1e-8) - 24) <= 24e-8);

    shape.m_solids[0].shells[0].orientation = BRepOrientation::Reversed;

    MINI_CHECK(std::abs(shape.volume_exact(1e-8) + 24) <= 24e-8);
}

/// Cells of a C1 surface share derivatives; those of a crease or a mosaic never do.
MINI_TEST("BRep Native Measure", "Plane Primitive Reuses Certified C1 Derivative Edges") {
    NurbsSurface surface(
        3,
        false,
        3,
        3,
        23,
        22
    );

    for (int dir = 0; dir < 2; ++dir) {
        const int spans = 21 - dir;
        std::vector<double>& knots = surface.m_nurbsknot[dir];
        knots = {0, 0};

        for (int i = 1; i < spans; ++i)
            knots.push_back(i / 32.);

        knots.push_back(spans / 32.);
        knots.push_back(spans / 32.);

        if (dir)
            knots[11] -= 1 / 64.;
        else
            knots[10] += 1 / 64.;
    }

    for (int i = 0; i < surface.cv_count(0); ++i)
        for (int j = 0; j < surface.cv_count(1); ++j) {
            const std::vector<double>& u = surface.m_nurbsknot[0];
            const std::vector<double>& v = surface.m_nurbsknot[1];
            const double x = (u[i] + u[i + 1]) * .5;
            const double y = (v[j] + v[j + 1]) * .5;

            MINI_CHECK(surface.set_cv(i, j, {x, y, 32 + x * y}));
        }

    MINI_CHECK(surface.is_valid());
    MINI_CHECK(brep_measure::plane::c1(surface));

    size_t charged = 0;
    const brep_measure::plane::Primitive cache(
        surface,
        {0, 21 / 32., 0, 20 / 32.},
        200000,
        Charge{charged}
    );

    MINI_CHECK(cache.shared);
    MINI_CHECK(cache.cells.size() == 420);

    const size_t expected_charge = 3 * (22 * 41 + 43 * 21) + 420 * 192;

    MINI_CHECK(charged == expected_charge);

    for (double u : {5 / 128., 41 / 128., 79 / 128.})
        for (double v : {7 / 128., 31 / 128., 73 / 128.}) {
            const nurbs_interval::Interval value = cache.at(u, v);
            const double exact = (32 * u - v * u * u * .5) / 3;

            MINI_CHECK(nurbs_interval::finite(value));
            MINI_CHECK(value.lo <= exact);
            MINI_CHECK(value.hi >= exact);
            MINI_CHECK(value.hi - value.lo < 1e-9);
        }

    NurbsSurface linear(
        3,
        false,
        2,
        2,
        3,
        2
    );
    linear.m_nurbsknot[0] = {0, .5, 1};
    linear.m_nurbsknot[1] = {0, 1};
    const std::array<double, 3> steps = {2, 2, 4};

    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 2; ++j)
            MINI_CHECK(linear.set_cv(i, j, {i * .5, double(j), steps[i]}));

    const brep_measure::plane::Primitive no_share(
        linear,
        {0, 1, 0, 1},
        200000,
        no_charge
    );

    MINI_CHECK(!no_share.shared);
    MINI_CHECK(no_share.cells.size() == 2);
    MINI_CHECK(!brep_measure::plane::c1(linear));

    NurbsSurface crease(
        3,
        false,
        3,
        3,
        5,
        3
    );
    crease.m_nurbsknot[0] = {0, 0, .5, .5, 1, 1};
    crease.m_nurbsknot[1] = {0, 0, 1, 1};
    const std::array<double, 5> ridge = {2, 2, 2, 3, 4};

    for (int i = 0; i < 5; ++i)
        for (int j = 0; j < 3; ++j)
            MINI_CHECK(crease.set_cv(i, j, {i * .25, j * .5, ridge[i]}));

    MINI_CHECK(crease.is_valid());
    MINI_CHECK(!brep_measure::plane::c1(crease));

    const brep_measure::plane::Primitive c0(
        crease,
        {0, 1, 0, 1},
        200000,
        no_charge
    );

    MINI_CHECK(!c0.shared);
    MINI_CHECK(c0.cells.size() == 2);

    const nurbs_interval::Interval beyond = c0.at(.75, .25);

    MINI_CHECK(beyond.lo <= 1 / 3. + 1e-15);
    MINI_CHECK(beyond.hi >= 1 / 3. - 1e-15);
}

/// A gap of one ulp between two pcurves survives a far rotation.
MINI_TEST("BRep Native Measure", "Trim Gauge Preserves Tolerance Closed Rotated Boundary") {
    BRep shape = BRep::create_box(2, 3, 4);
    const NurbsSurface original = shape.m_surfaces[0].nurbs();
    const std::pair<double, double> u = original.domain(0);
    const std::pair<double, double> v = original.domain(1);
    NurbsSurface extended(
        3,
        false,
        2,
        2,
        5,
        5
    );
    extended.m_nurbsknot[0] = {
        u.first,
        u.first + .25 * (u.second - u.first),
        u.first + .5 * (u.second - u.first),
        u.first + .75 * (u.second - u.first),
        u.second
    };
    extended.m_nurbsknot[1] = {
        v.first,
        v.first + .25 * (v.second - v.first),
        v.first + .5 * (v.second - v.first),
        v.first + .75 * (v.second - v.first),
        v.second
    };

    for (int i = 0; i < 5; ++i)
        for (int j = 0; j < 5; ++j)
            MINI_CHECK(extended.set_cv(
                i,
                j,
                original.point_at(
                    u.first + (3 * i / 4. - 1) * (u.second - u.first),
                    v.first + (3 * j / 4. - 1) * (v.second - v.first)
                )
            ));

    shape.m_surfaces[0] = extended;
    int altered = -1;

    for (const BRepEdge& edge : shape.m_edges)
        for (const BRepCurveOnSurface& relation : edge.pcurves)
            if (relation.surface_index == 0) {
                NurbsEdit<Curve2d> edited = edit(shape.m_curves_2d[relation.curve_2d_index]);
                NurbsCurve& pc = *edited;

                for (int i = 0; i < pc.cv_count(); ++i) {
                    const Point point = pc.get_cv(i);

                    MINI_CHECK(pc.set_cv(
                        i,
                        {
                            u.first + ((point[0] - u.first) + (u.second - u.first)) / 3,
                            v.first + ((point[1] - v.first) + (v.second - v.first)) / 3,
                            0
                        }
                    ));
                }

                altered = relation.curve_2d_index;
            }

    MINI_CHECK(altered >= 0);

    {
        NurbsEdit<Curve2d> pc = edit(shape.m_curves_2d[altered]);
        const double before = pc->cv(0)[1];
        pc->cv(0)[1] = std::nextafter(before, std::numeric_limits<double>::infinity());

        MINI_CHECK(pc->cv(0)[1] != before);
    }

    MINI_CHECK(shape.is_valid());
    MINI_CHECK(shape.is_solid());
    MINI_CHECK(std::abs(shape.volume_exact(1e-8) - 24) <= 24e-8);

    BRep rotated = shape.transformed(Xform::rotation({1, 2, 3}, .73));
    rotated = rotated.transformed(Xform::translation(1048576, -524288, 262144));

    MINI_CHECK(std::abs(rotated.volume_exact(1e-8) - 24) <= 24e-8);

    rotated.m_solids[0].shells[0].orientation = BRepOrientation::Reversed;

    MINI_CHECK(std::abs(rotated.volume_exact(1e-8) + 24) <= 24e-8);
}

MINI_TEST("BRep Native Measure", "Loop Open In UV Is Closed Along The Gap") {
    BRep shape = BRep::create_box(2, 3, 4);
    int altered = -1;

    for (const BRepEdge& edge : shape.m_edges)
        for (const BRepCurveOnSurface& relation : edge.pcurves)
            if (relation.surface_index == 0 && altered < 0) {
                NurbsEdit<Curve2d> pc = edit(shape.m_curves_2d[relation.curve_2d_index]);
                const Point first = pc->get_cv(0);
                const Point last = pc->get_cv(pc->cv_count() - 1);

                if (first[1] == last[1])
                    continue;

                MINI_CHECK(pc->set_cv(pc->cv_count() - 1, last + (first - last) * 1e-5));

                altered = relation.curve_2d_index;
            }

    MINI_CHECK(altered >= 0);
    MINI_CHECK(shape.is_valid());
    MINI_CHECK(shape.is_solid());

    const brep_measure::Volume measured = brep_measure::volume_closure(shape, 1e-10);

    MINI_CHECK(std::abs(measured.value - 24) <= 24e-10);
}

MINI_TEST("BRep Native Measure", "Internal Slit Bounds Nothing") {
    BRep box = BRep::create_box(2, 3, 4);
    const int surface = box.m_faces[0].surface_index;
    const Surface plane = box.m_surfaces[surface];
    const std::pair<double, double> u = plane.domain(0);
    const std::pair<double, double> v = plane.domain(1);
    const Point origin(u.first, v.first, 0);
    const Vector across(u.second - u.first, 0, 0);
    const Vector up(0, v.second - v.first, 0);
    const std::vector<Point> uv = {
        origin + across * 0.25 + up * 0.25,
        origin + across * 0.25 + up * 0.75,
        origin + across * 0.75 + up * 0.75
    };
    std::vector<Point> points;

    for (const Point& p : uv)
        points.push_back(plane.point_at(p[0], p[1]));

    const int slit = box.add_edge(
        box.add_curve_3d(Curve(NurbsCurve::create(false, 2, points))),
        box.add_vertex(points[0]),
        box.add_vertex(points[2])
    );
    box.add_pcurve(slit, surface, box.add_curve_2d(Curve2d(NurbsCurve::create(false, 2, uv))));
    box.add_pcurve(
        slit,
        box.m_faces[1].surface_index,
        box.add_curve_2d(Curve2d(NurbsCurve::create(false, 2, uv)))
    );
    const int wire = box.add_wire({{slit, BRepOrientation::Internal}});
    box.m_faces[0].wires.push_back({wire, BRepOrientation::Forward});
    const brep_measure::Volume measured = brep_measure::volume_closure(box, 1e-10);

    MINI_CHECK(box.is_solid());
    MINI_CHECK(std::abs(measured.value - 24) <= 24e-10);
    MINI_CHECK(measured.closure_error <= 24e-10);
}

MINI_TEST("BRep Native Measure", "Loose Face Is Closed To Its Edges") {
    const BRep box = BRep::create_box(2, 3, 4);
    const Point centre = box.m_vertices[0].point +
        (box.m_vertices[6].point - box.m_vertices[0].point) * 0.5;

    for (int face = 0; face < 6; ++face) {
        BRep loose = box;
        Surface& plane = loose.m_surfaces[loose.m_faces[face].surface_index];
        const std::pair<double, double> u = plane.domain(0);
        const std::pair<double, double> v = plane.domain(1);
        const Point middle = plane.point_at(0.5 * (u.first + u.second), 0.5 * (v.first + v.second));
        const Vector out = (middle - centre) * 0.02;
        plane.transform(Xform::translation(out[0], out[1], out[2]));

        MINI_CHECK(std::abs(brep_measure::volume(loose, 1e-10) - 24 * 1.01) <= 24e-10);
    }
}

/// Arcs of a thin sector whose pcurves bulge over their cylinders' lower bound.
MINI_TEST("BRep Native Measure", "Short Arc Crossing A Bound Right At Its Start") {
    BRep sector = brep_sweep::revolve(
        brep_sweep::face(
            brep_sweep::polygon({Point(1, 0, 0), Point(2, 0, 0), Point(2, 0, 1), Point(1, 0, 1)})
        ),
        Point(0, 0, 0),
        Vector(0, 0, 1),
        1e-4
    );
    int altered = 0;

    for (const BRepEdge& edge : sector.m_edges)
        for (const BRepCurveOnSurface& use : edge.pcurves) {
            const Curve2d& pcurve = sector.m_curves_2d[use.curve_2d_index];
            const std::pair<double, double> domain = pcurve.domain();
            const Point a = pcurve.point_at(domain.first);
            const Point b = pcurve.point_at(domain.second);

            if (sector.m_surfaces[use.surface_index].kind() != Surface::Kind::Cylinder ||
                a[1] != 0.0 || b[1] != 0.0)
                continue;

            NurbsCurve bulge = NurbsCurve::create(
                false,
                2,
                {Point(a[0], -2e-16, 0), Point(0.5 * (a[0] + b[0]), 2e-8, 0), Point(b[0], 0, 0)}
            );
            bulge.set_domain(domain.first, domain.second);
            sector.m_curves_2d[use.curve_2d_index] = Curve2d(bulge);
            ++altered;
        }

    MINI_CHECK(altered == 2);
    MINI_CHECK(std::abs(sector.volume_exact() - 1.5e-4) < 1.5e-11);
}

MINI_TEST("BRep Native Measure", "Volume Closure") {
    BRep shape = BRep::create_box(2, 3, 4);
    const brep_measure::Volume closed = brep_measure::volume_closure(shape, 1e-10);

    MINI_CHECK(std::abs(closed.value - 24) <= 24e-13);
    MINI_CHECK(closed.closure_error <= 24e-13);

    const NurbsSurface original = shape.m_surfaces[0].nurbs();
    const std::pair<double, double> u = original.domain(0);
    const std::pair<double, double> v = original.domain(1);
    NurbsSurface leaky(
        3,
        false,
        2,
        2,
        2,
        2
    );
    leaky.m_nurbsknot[0] = {u.first, u.second};
    leaky.m_nurbsknot[1] = {v.first, v.second};
    const std::array<double, 2> us = {u.first, u.second};
    const std::array<double, 2> vs = {v.first, v.second};

    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j)
            MINI_CHECK(leaky.set_cv(
                i,
                j,
                original.point_at(us[i], vs[j]) + Vector(.03, .02, .05) * (i * j)
            ));

    shape.m_surfaces[0] = leaky;
    const brep_measure::Volume measured = brep_measure::volume_closure(shape, 1e-10);
    BRep rotated = shape.transformed(Xform::rotation({1, 2, 3}, .73));
    rotated.transform(Xform::translation(100, -50, 25));
    const brep_measure::Volume moved = brep_measure::volume_closure(rotated, 1e-10);

    MINI_CHECK(measured.closure_error > 1e-3);
    MINI_CHECK(
        std::abs(measured.closure_error - moved.closure_error) <= measured.closure_error * 1e-9
    );
    MINI_CHECK(std::abs(measured.value - moved.value) <= 24e-10);
}

/// The closure error alone is that of volume_closure, to the bit.
MINI_TEST("BRep Native Measure", "Closure Without The Volume") {
    BRep leaky = BRep::create_box(2, 3, 4);
    const NurbsSurface original = leaky.m_surfaces[0].nurbs();
    const std::pair<double, double> u = original.domain(0);
    const std::pair<double, double> v = original.domain(1);
    NurbsSurface lifted(
        3,
        false,
        2,
        2,
        2,
        2
    );
    lifted.m_nurbsknot[0] = {u.first, u.second};
    lifted.m_nurbsknot[1] = {v.first, v.second};
    const std::array<double, 2> us = {u.first, u.second};
    const std::array<double, 2> vs = {v.first, v.second};

    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j)
            MINI_CHECK(lifted.set_cv(
                i,
                j,
                original.point_at(us[i], vs[j]) + Vector(.03, .02, .05) * (i * j)
            ));

    leaky.m_surfaces[0] = lifted;
    const Xform turned = Xform::translation(7, -3, 2) * Xform::rotation({1, 2, 3}, .73);

    const std::vector<BRep> shapes = {
        leaky,
        BRep::create_sphere(2).transformed(turned),
        BRep::create_cylinder(1, 3).transformed(turned),
        BRep::create_torus(3, 1).transformed(turned)
    };

    for (const BRep& shape : shapes)
        for (bool all : {false, true}) {
            const std::vector<bool> given(shape.edge_count(), all);
            const double alone = brep_measure::closure(shape, given);
            const double with = brep_measure::volume_closure(shape, 1e-3, given).closure_error;

            MINI_CHECK(alone == with);
            MINI_CHECK(std::signbit(alone) == std::signbit(with));
            MINI_CHECK(
                brep_measure::solid_volume(shape, 0, 1e-3) ==
                    brep_measure::solid_volume_closure(shape, 0, 1e-3).value
            );
        }

    MINI_CHECK(brep_measure::closure(leaky) > 1e-3);

    bool rough = false;
    const double coarse = brep_measure::solid_volume(
        leaky,
        0,
        1e-2,
        &rough
    );
    const double fine = brep_measure::solid_volume(leaky, 0, 1e-2);

    MINI_CHECK(rough);
    MINI_CHECK(std::abs(coarse - fine) <= 1e-6 * fine);

    BRep layers = BRep::create_box(1, 1, 1e-9);

    const double quick = brep_measure::solid_volume(
        layers,
        0,
        1e-2,
        &rough
    );

    MINI_CHECK(!(quick != brep_measure::solid_volume(layers, 0, 1e-2)));
    MINI_CHECK(!rough);

    BRep bare = BRep::create_box(1, 1, 1);
    bare.m_edges[0].pcurves.clear();
    bool both = false;

    try {
        brep_measure::closure(bare);
    } catch (const std::exception&) {
        try {
            brep_measure::volume_closure(bare, 1e-3);
        } catch (const std::exception&) {
            both = true;
        }
    }

    MINI_CHECK(both);
}

MINI_TEST("BRep Native Measure", "Dense Rational Sphere Lens Inner Integration") {
    const std::filesystem::path root = std::filesystem::path(__FILE__).parent_path().parent_path();
    const BRep source = BRep::file_json_load(
        (root / "tests/fixtures/native_sphere_lens_nesting_boundary_targets.json").string()
    );
    const nlohmann::ordered_json before = source.jsondump();

    MINI_CHECK(source.is_valid());
    MINI_CHECK(source.is_solid());
    MINI_CHECK(std::abs(source.volume_exact(1e-8) - 5 * Tolerance::PI / 12) < 1e-8);

    BRep reversed = source;
    reversed.m_solids.front().shells.front().orientation = BRepOrientation::Reversed;

    MINI_CHECK(std::abs(reversed.volume_exact(1e-8) + 5 * Tolerance::PI / 12) < 1e-8);
    MINI_CHECK(source.jsondump() == before);
}

/// Each unit crescent holds 4 pi / 3 less the overlap of 5 pi / 12.
MINI_TEST("BRep Native Measure", "Sphere Xor Shared Support Primitive Reuse") {
    const std::filesystem::path root = std::filesystem::path(__FILE__).parent_path().parent_path();
    const BRep source = BRep::file_json_load(
        (root / "tests/fixtures/native_sphere_xor_containment_boundary_target.json").string()
    );
    const nlohmann::ordered_json before = source.jsondump();
    std::vector<brep_assemble::FaceUse> uses;

    for (int face = 0; face < source.face_count(); ++face)
        uses.push_back({&source, face, false});

    const BRep result = brep_assemble::assemble(uses, 1e-7);

    MINI_CHECK(result.is_valid());
    MINI_CHECK(result.is_solid());
    MINI_CHECK(result.solid_count() == 2);

    MINI_CHECK(std::abs(result.volume_exact(1e-8) - 11 * Tolerance::PI / 6) < 1e-8);
    MINI_CHECK(brep_classify::point(result, {-.25, 0, 0}, 1e-7) == brep_classify::State::Inside);
    MINI_CHECK(brep_classify::point(result, {.5, .25, .25}, 1e-7) == brep_classify::State::Outside);

    for (const BRepSolid& solid : result.m_solids) {
        BRep component = result;
        component.m_solids = {solid};

        MINI_CHECK(std::abs(component.volume_exact(1e-8) - 11 * Tolerance::PI / 12) < 1e-8);

        for (BRepRef& shell : component.m_solids.front().shells)
            shell.orientation = brep_reverse(shell.orientation);

        MINI_CHECK(std::abs(component.volume_exact(1e-8) + 11 * Tolerance::PI / 12) < 1e-8);
    }

    MINI_CHECK(source.jsondump() == before);
}

MINI_TEST("BRep Native Measure", "Volume Keeps Its Value On Spans That Are Not Bezier Patches") {
    const std::vector<BRep> shapes =
        {BRep::create_sphere(2), BRep::create_torus(3, 0.5), BRep::create_cylinder(2, 3)};

    for (BRep shape : shapes) {
        const double before = shape.volume_exact(1e-9);
        BRep raised = shape;

        for (BRep* changed : {&shape, &raised})
            for (Surface& item : changed->m_surfaces) {
                NurbsSurface surface = item.nurbs();

                for (int dir = 0; dir < 2; ++dir) {
                    const std::pair<double, double> domain = surface.domain(dir);

                    if (surface.degree(dir) < 2)
                        continue;

                    if (changed == &raised)
                        MINI_CHECK(surface.increase_degree(dir, 3));

                    for (double share : {0.3, 0.71})
                        MINI_CHECK(surface.insert_nurbsknot(
                            dir,
                            std::lerp(domain.first, domain.second, share),
                            1
                        ));
                }

                item = surface;
            }

        for (const BRep* changed : {&shape, &raised}) {
            MINI_CHECK(changed->is_valid());
            MINI_CHECK(changed->is_solid());
            MINI_CHECK(std::abs(changed->volume_exact(1e-9) - before) <= std::abs(before) * 1e-9);
        }
    }
}

/// A point is enclosed by equal controls, those of its own span alone.
MINI_TEST("BRep Native Measure", "Enclosure Of A Point Is One Control") {
    const std::array<double, 3> origin = {0.1, 0.2, 0.3};
    const BRep torus = BRep::create_torus(1.0, 0.25);
    const NurbsSurface& surface = torus.m_surfaces[0].nurbs();
    const NurbsCurve& curve = torus.m_curves_3d[0].nurbs();

    for (double share : {0.0, 0.137, 0.25, 0.61, 1.0}) {
        const double t = std::lerp(curve.domain_start(), curve.domain_end(), share);
        const std::vector<nurbs_interval::Homogeneous> controls = nurbs_interval::curve_controls(
            curve,
            {t, t},
            origin
        );
        nurbs_interval::CurveBounds bounds;

        MINI_CHECK(static_cast<int>(controls.size()) == curve.order());
        MINI_CHECK(
            nurbs_interval::curve_bounds(
                curve,
                {t, t},
                origin,
                bounds
            )
        );

        const Point point = curve.point_at(t);

        for (int d = 0; d < 3 && !controls.empty(); ++d) {
            for (const nurbs_interval::Homogeneous& control : controls)
                MINI_CHECK(same(control[d], controls[0][d]));

            const nurbs_interval::Interval value = controls[0][d] / controls[0][3];

            MINI_CHECK(same(bounds.point[d], value));
            MINI_CHECK(value.hi - value.lo < 1e-13);
            MINI_CHECK(value.lo <= point[d] - origin[d] + 1e-14);
            MINI_CHECK(value.hi >= point[d] - origin[d] - 1e-14);
        }

        const double u = std::lerp(surface.domain(0).first, surface.domain(0).second, share);
        const double v = std::lerp(surface.domain(1).first, surface.domain(1).second, 1.0 - share);
        const std::vector<nurbs_interval::Homogeneous> net = nurbs_interval::surface_controls(
            surface,
            {u, u, v, v},
            origin
        );
        nurbs_interval::SurfaceBounds box;

        MINI_CHECK(net.size() == 9);
        MINI_CHECK(
            nurbs_interval::surface_bounds(
                surface,
                {u, u, v, v},
                origin,
                box,
                false
            )
        );

        const Point on = surface.point_at(u, v);

        for (int d = 0; d < 3 && !net.empty(); ++d) {
            for (const nurbs_interval::Homogeneous& control : net)
                MINI_CHECK(same(control[d], net[0][d]));

            const nurbs_interval::Interval value = net[0][d] / net[0][3];

            MINI_CHECK(same(box.point[d], value));
            MINI_CHECK(value.hi - value.lo < 1e-13);
            MINI_CHECK(value.lo <= on[d] - origin[d] + 1e-14);
            MINI_CHECK(value.hi >= on[d] - origin[d] - 1e-14);
        }

        const double beyond = std::min(v + 0.01, surface.domain(1).second);
        const std::vector<nurbs_interval::Homogeneous> rows = nurbs_interval::surface_controls(
            surface,
            {u, u, std::min(v, beyond - 0.005), beyond},
            origin,
            true
        );

        for (size_t k = 3; k < rows.size(); ++k)
            for (int d = 0; d < 4; ++d)
                MINI_CHECK(same(rows[k][d], rows[k % 3][d]));
    }

    NurbsCurve broken = NurbsCurve::create(
        false,
        3,
        {{0, 0, 0}, {1, 2, 0.5}, {2, -1, 1}, {4, 0.5, 0}, {5, 3, 2}, {7, 1, 1}, {8, 0, 3}}
    );
    const std::vector<double> spans = broken.get_span_vector();
    broken.m_cv.back() = std::numeric_limits<double>::infinity();
    nurbs_interval::CurveBounds piece;

    MINI_CHECK(spans.size() > 2);
    MINI_CHECK(!broken.is_valid());
    MINI_CHECK(
        nurbs_interval::curve_bounds(
            broken,
            {spans[0], std::midpoint(spans[0], spans[1])},
            origin,
            piece
        )
    );
    MINI_CHECK(!nurbs_interval::curve_bounds(
        broken,
        {spans[0], std::midpoint(spans[1], spans[2])},
        origin,
        piece
    ));
}

/// A face of a box holds its pyramid to the centre.
MINI_TEST("BRep Native Measure", "Faces Area And Volume Share") {
    const BRep box = BRep::create_box(2, 3, 4);
    const std::vector<std::array<double, 2>> sides = brep_measure::faces(box);
    double area = 0.0;
    double volume = 0.0;

    for (const std::array<double, 2>& side : sides) {
        area += side[0];
        volume += side[1];

        MINI_CHECK(
            std::abs(side[0] - 6.0) < 1e-9 || std::abs(side[0] - 8.0) < 1e-9 ||
                std::abs(side[0] - 12.0) < 1e-9
        );
        MINI_CHECK(std::abs(side[1] - 4.0) < 1e-9);
    }

    MINI_CHECK(sides.size() == 6);
    MINI_CHECK(std::abs(area - 52.0) < 1e-9);
    MINI_CHECK(std::abs(volume - 24.0) < 1e-9);
    MINI_CHECK(std::abs(volume - box.volume_exact()) < 1e-12);

    const BRep cylinder = BRep::create_cylinder(1.5, 4);
    const std::vector<std::array<double, 2>> parts = brep_measure::faces(cylinder);
    area = 0.0;
    volume = 0.0;

    for (const std::array<double, 2>& part : parts) {
        area += part[0];
        volume += part[1];
    }

    MINI_CHECK(parts.size() == 3);
    MINI_CHECK(std::abs(volume - Tolerance::PI * 9.0) < 1e-6);
    MINI_CHECK(std::abs(area - (Tolerance::TWO_PI * 2.25 + Tolerance::TWO_PI * 1.5 * 4.0)) < 0.6);
}

/// A vertex reaching over the triangle of a cut corner keeps the volume but shows the gap.
MINI_TEST("BRep Measure", "Face Swallowed By A Vertex") {
    const double leg = 0.3;
    const double area = std::sqrt(3.0) / 2 * leg * leg;
    const BRep half = BRep::create_box(40, 40, 40)
        .transformed(
            Xform::rotation_z(45, true) *
                Xform::rotation_y(std::atan(std::sqrt(2.0))) *
                Xform::translation(0, 0, 20 + (6 - leg) / std::sqrt(3.0))
        );
    const BRep cut = bop::apply(BRep::create_box(4, 4, 4), half, bop::Operation::Difference);

    MINI_CHECK(cut.face_count() == 7);
    MINI_CHECK(widest_gap(cut) < 1e-12);

    BRep body = cut;
    int triangle = -1;

    for (int f = 0; f < body.face_count(); ++f)
        if (triangle < 0 && body.m_wires[body.m_faces[f].wires[0].index].edges.size() == 3)
            triangle = f;

    MINI_CHECK(triangle >= 0);

    std::vector<int> edges;
    std::vector<int> corners;

    for (const BRepRef& use : body.m_wires[body.m_faces[triangle].wires[0].index].edges) {
        edges.push_back(use.index);

        if (use.orientation == BRepOrientation::Reversed)
            corners.push_back(body.m_edges[use.index].end_vertex);
        else
            corners.push_back(body.m_edges[use.index].start_vertex);
    }

    drop_uses(body.m_shells[0].faces, {triangle});

    for (const BRepRef& face : body.m_shells[0].faces)
        for (const BRepRef& wire : body.m_faces[face.index].wires)
            drop_uses(body.m_wires[wire.index].edges, edges);

    for (BRepEdge& edge : body.m_edges)
        for (int* v : {&edge.start_vertex, &edge.end_vertex})
            if (std::find(corners.begin(), corners.end(), *v) != corners.end())
                *v = corners[0];

    Point mean(0, 0, 0);

    for (int v : corners)
        mean += (body.m_vertices[v].point - Point(0, 0, 0)) / 3.0;

    body.m_vertices[corners[0]].point = mean;
    body.m_vertices[corners[0]].tolerance = leg;

    MINI_CHECK(brep_check::check(body).valid());
    MINI_CHECK(std::abs(body.volume_exact() - cut.volume_exact()) < 1e-9);
    MINI_CHECK(std::abs(widest_gap(body) - area) < 1e-9);
}

/// Build a box whose spline faces have cells knot spans along u and pcurves shifted by shift.
static BRep dense_box(int cells, double shift) {
    BRep box = BRep::create_box(2, 3, 4).as_nurbs();

    for (int index = 0; index < static_cast<int>(box.m_surfaces.size()); ++index) {
        NurbsSurface surface = box.m_surfaces[index].nurbs();
        const std::pair<double, double> domain = surface.domain(0);

        for (int k = 1; k < cells; ++k)
            surface.insert_nurbsknot(0, domain.first + (domain.second - domain.first) * k / cells);

        box.m_surfaces[index] = Surface(surface);
    }

    for (int index = 0; index < static_cast<int>(box.m_curves_2d.size()); index += 2) {
        NurbsCurve curve = box.m_curves_2d[index].nurbs();

        for (int k = 0; k < curve.cv_count(); ++k)
            curve.set_cv(k, curve.get_cv(k) + Vector(0, shift, 0));

        box.m_curves_2d[index] = Curve(curve);
    }

    return box;
}

/// Measure milliseconds volume_exact takes on brep at tolerance.
static double measure_ms(const BRep& brep, double tolerance, double* volume) {
    const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
    *volume = brep.volume_exact(tolerance);
    const std::chrono::steady_clock::duration taken = std::chrono::steady_clock::now() - start;

    return std::chrono::duration<double, std::milli>(taken).count();
}

MINI_TEST("BRep Measure", "Loose Pcurves On Dense Surfaces Replay Their Sums") {
    const BRep loose = dense_box(1024, 1e-4);
    const BRep tight = dense_box(1024, 0.0);

    MINI_CHECK(loose.is_solid());
    MINI_CHECK(tight.is_solid());

    double loose_volume = 0.0;
    double tight_volume = 0.0;
    const double tight_ms = measure_ms(tight, 1e-10, &tight_volume);
    const double loose_ms = measure_ms(loose, 1e-10, &loose_volume);

    MINI_CHECK(std::abs(tight_volume - 24.0) < 1e-9);
    MINI_CHECK(std::abs(loose_volume - 24.0) < 1e-6);
    MINI_CHECK(std::abs(loose.volume_exact(1e-6) - loose_volume) < 1e-6);
    MINI_CHECK(loose_ms < 12.0 * tight_ms);
}

/// Thin-walled trimmed cylinder and cone shell integrates accurately and resolves outward sign.
MINI_TEST("BRep Measure", "Thin Trimmed Ruled Cylindrical Cone Shell Volume And Outward") {
    const double r_out = 20.0;
    const double r_in = 19.7;
    const double h = 15.0;
    const BRep outer = BRep::create_cylinder(r_out, h);
    const BRep inner = BRep::create_cylinder(r_in, h);
    BRep tube = bop::apply(outer, inner, bop::Operation::Difference);
    const BRep notch = BRep::create_cone(6.0, 12.0).transformed(
        Xform::translation(r_out, 0.0, 2.0) * Xform::rotation_y(-25.0, true)
    );
    tube = bop::apply(tube, notch, bop::Operation::Difference);
    const BRep cross_bore = BRep::create_cylinder(3.5, 50.0).transformed(
        Xform::translation(0.0, 25.0, 7.5) * Xform::rotation_x(90.0, true)
    );
    tube = bop::apply(tube, cross_bore, bop::Operation::Difference);
    MINI_CHECK(tube.is_solid());

    const double v_tight = tube.volume_exact(1e-9);
    const double v_med = tube.volume_exact(1e-6);
    MINI_CHECK(v_tight > 0.0);
    MINI_CHECK(std::abs(v_tight - v_med) <= 1e-6 * v_tight);

    double outward_vol = 0.0;
    MINI_CHECK(!brep_measure::outward(tube, &outward_vol).has_value());

    BRep inverted = tube;
    for (BRepShell& shell : inverted.m_shells) {
        for (BRepRef& face : shell.faces) {
            face.orientation = brep_reverse(face.orientation);
        }
    }
    const std::optional<BRep> fixed = brep_measure::outward(inverted, &outward_vol);
    MINI_CHECK(fixed.has_value());
    if (fixed.has_value()) {
        MINI_CHECK(std::abs(fixed->volume_exact(1e-8) - v_tight) <= 1e-8 * v_tight);
    }
}

/// A thin slab with dense knots along u on every face, whose coarse volume passes repeat.
static BRep dense_slab(int cells, double thickness) {
    BRep slab = BRep::create_box(2, 3, thickness).as_nurbs();

    for (int index = 0; index < static_cast<int>(slab.m_surfaces.size()); ++index) {
        NurbsSurface surface = slab.m_surfaces[index].nurbs();
        const std::pair<double, double> domain = surface.domain(0);

        for (int k = 1; k < cells; ++k)
            surface.insert_nurbsknot(0, domain.first + (domain.second - domain.first) * k / cells);

        slab.m_surfaces[index] = Surface(surface);
    }

    return slab;
}

MINI_TEST("BRep Measure", "Thin Dense Slab Measures The Same Over Its Passes") {
    const std::array<Xform, 3> poses = {
        Xform::identity(),
        Xform::rotation_x(30, true) * Xform::translation(5, -3, 2),
        Xform::rotation_z(-20, true) * Xform::rotation_y(45, true) * Xform::translation(-40, 9, 1)
    };

    for (const Xform& pose : poses) {
        const BRep slab = dense_slab(256, 0.004).transformed(pose);

        MINI_CHECK(slab.is_solid());
        MINI_CHECK(std::abs(slab.volume_exact(1e-6) - 0.024) <= 1e-6 * 0.024);
        MINI_CHECK(std::abs(brep_measure::volume(slab, 1e-2) - 0.024) <= 1e-2 * 0.024);

        double volume = 0.0;
        MINI_CHECK(!brep_measure::outward(slab, &volume).has_value());
    }
}
