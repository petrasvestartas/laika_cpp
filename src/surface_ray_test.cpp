#include "surface_ray.h"
#include "brep.h"
#include "curve_surface_intersection.h"
#include "mini_test.h"
#include "nurbs_interval.h"
#include "tolerance.h"
#include <algorithm>
#include <cmath>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <limits>
#include <numeric>
#include <optional>
#include <stdexcept>

using namespace laika_cpp;
using namespace laika_cpp::mini_test;

namespace {

/// Write a surface, a ray and the roots found on it.
void save(
    const std::string& name,
    const NurbsSurface& surface,
    const Point& origin,
    const Vector& direction,
    double tolerance,
    const surface_ray::Result& result
) {
    const std::filesystem::path folder = std::filesystem::path(
        "build/native-geometry-tests/surface-ray"
    );
    std::filesystem::create_directories(folder);
    nlohmann::ordered_json record = {
        {"surface", surface.jsondump()},
        {"origin", {origin[0], origin[1], origin[2]}},
        {"direction", {direction[0], direction[1], direction[2]}},
        {"tolerance", tolerance},
        {"complete", result.complete},
        {"failure", result.failure},
        {"cells", result.cells},
        {"roots", nlohmann::ordered_json::array()}
    };

    for (const surface_ray::Root& root : result.roots)
        record["roots"].push_back({
            {"point", {root.point[0], root.point[1], root.point[2]}},
            {"uv", {root.u, root.v}},
            {"distance", root.distance},
            {"enclosure", root.enclosure},
            {"chart", root.chart},
            {"distance_enclosure", root.distance_enclosure},
            {"crossing", root.crossing}
        });

    std::ofstream output(folder / (name + ".json"));

    if (!(output << record.dump(2)))
        throw std::runtime_error("Could not preserve certified surface-ray fixture");
}

/// Intersect a ray with a surface and write what was found.
surface_ray::Result run(
    const std::string& name,
    const NurbsSurface& surface,
    const Point& origin,
    const Vector& direction,
    double tolerance = 1e-7,
    const surface_ray::Options& options = {}
) {
    const surface_ray::Result result = surface_ray::intersect(
        surface,
        origin,
        direction,
        tolerance,
        options
    );
    save(
        name,
        surface,
        origin,
        direction,
        tolerance,
        result
    );

    return result;
}

/// Stop with the reason of an incomplete result.
void complete(const surface_ray::Result& result) {
    if (!result.complete)
        throw std::runtime_error(result.failure + "; cells=" + std::to_string(result.cells));
}

/// Check that a root lies on the surface and the ray, inside its own enclosures.
void verify(
    const NurbsSurface& surface,
    const Point& origin,
    const Vector& direction,
    const surface_ray::Root& root,
    double tolerance
) {
    MINI_CHECK(root.point.distance(surface.point_at(root.u, root.v)) <= tolerance);

    const Vector unit = direction.normalized();

    MINI_CHECK(root.point.distance(origin + unit * root.distance) <= tolerance * 2.0);
    MINI_CHECK(root.distance_enclosure[0] > 0.0);
    MINI_CHECK(root.distance >= root.distance_enclosure[0]);
    MINI_CHECK(root.distance <= root.distance_enclosure[1]);
    MINI_CHECK(root.enclosure[0] >= root.chart[0]);
    MINI_CHECK(root.enclosure[1] <= root.chart[1]);
    MINI_CHECK(root.enclosure[2] >= root.chart[2]);
    MINI_CHECK(root.enclosure[3] <= root.chart[3]);
    MINI_CHECK(root.u >= root.chart[0]);
    MINI_CHECK(root.u <= root.chart[1]);
    MINI_CHECK(root.v >= root.chart[2]);
    MINI_CHECK(root.v <= root.chart[3]);
    MINI_CHECK(root.crossing == -1 || root.crossing == 1);
}

/// A square of side two at height two.
NurbsSurface plane() {
    return NurbsSurface::create(
        false,
        false,
        1,
        1,
        2,
        2,
        {{-1, -1, 2}, {-1, 1, 2}, {1, -1, 2}, {1, 1, 2}}
    );
}

/// The paraboloid z = x^2 + y^2 over a square.
NurbsSurface bowl() {
    const std::array<double, 3> linear = {-1, 0, 1};
    const std::array<double, 3> quadratic = {1, -1, 1};
    std::vector<Point> points;

    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            points.push_back({linear[i], linear[j], quadratic[i] + quadratic[j]});

    return NurbsSurface::create(
        false,
        false,
        2,
        2,
        3,
        3,
        points
    );
}

}

MINI_TEST("Surface Ray", "Saved Grazing Crossing") {
    const std::filesystem::path folder =
        std::filesystem::path(__FILE__).parent_path().parent_path();
    std::ifstream input(folder / "tests/fixtures/native_rotated_cube_classification_failure.json");

    MINI_CHECK(input.good());

    const nlohmann::json fixture = nlohmann::json::parse(input);
    const NurbsSurface source = NurbsSurface::jsonload(fixture["shape"]["surfaces"][4]);
    const Point original(fixture["query"][0], fixture["query"][1], fixture["query"][2]);
    const Vector direction(-0.217, 1, 0.413);
    int index = 0;

    for (double scale : {0.001, 1.0, 1000.0}) {
        const Xform transform = Xform::translation(31 * scale, -17 * scale, 13 * scale) *
            Xform::scale_xyz(scale, scale, scale);
        const NurbsSurface surface = source.transformed(transform);
        const Point origin = original.transformed(transform);
        const double tolerance = scale * 1e-7;
        const surface_ray::Result result = run(
            "saved_grazing_" + std::to_string(index++),
            surface,
            origin,
            direction,
            tolerance
        );
        complete(result);

        MINI_CHECK(result.roots.size() == 1);
        MINI_CHECK(std::abs(result.roots[0].distance - scale * 0.5486470850147471) <= tolerance);

        verify(
            surface,
            origin,
            direction,
            result.roots[0],
            tolerance
        );
    }
}

MINI_TEST("Surface Ray", "Affine Nonuniform Domains") {
    NurbsSurface surface = NurbsSurface::create(
        false,
        false,
        1,
        1,
        2,
        2,
        {{-1, -1, 1.5}, {-1, 1, 2.1}, {1, -1, 1.9}, {1, 1, 2.5}}
    );

    MINI_CHECK(surface.set_domain(0, 17.0, 17.001));
    MINI_CHECK(surface.set_domain(1, -4e-6, 9e-6));

    const Point origin(-0.3, 0.4, -2);
    const Vector direction(0, 0, 7);
    const surface_ray::Result result = run(
        "nonuniform_domains",
        surface,
        origin,
        direction,
        1e-8
    );
    complete(result);

    MINI_CHECK(result.roots.size() == 1);
    MINI_CHECK(result.roots[0].point.distance({-0.3, 0.4, 2.06}) <= 1e-8);

    verify(
        surface,
        origin,
        direction,
        result.roots[0],
        1e-8
    );
    const surface_ray::Result miss = run(
        "affine_miss",
        surface,
        {1.01, 0.4, -2},
        direction,
        1e-8
    );
    complete(miss);

    MINI_CHECK(miss.roots.empty());
}

MINI_TEST("Surface Ray", "Rational Sphere Generic Rays") {
    const NurbsSurface surface = BRep::create_sphere(1.0).m_surfaces[0].nurbs();
    const Point origin(-2, 0.13, 0.21);
    const Vector direction(3, 0, 0);
    const surface_ray::Result result = run(
        "rational_sphere",
        surface,
        origin,
        direction
    );
    complete(result);

    MINI_CHECK(result.roots.size() == 2);

    const double x = std::sqrt(1.0 - 0.13 * 0.13 - 0.21 * 0.21);

    MINI_CHECK(std::abs(result.roots[0].distance - (2.0 - x)) <= 1e-7);
    MINI_CHECK(std::abs(result.roots[1].distance - (2.0 + x)) <= 1e-7);

    for (const surface_ray::Root& root : result.roots)
        verify(
            surface,
            origin,
            direction,
            root,
            1e-7
        );
}

MINI_TEST("Surface Ray", "Positive Near Tangent Gap") {
    const NurbsSurface surface = bowl();
    const Vector direction(1, 0, 0);

    for (double gap : {1e-5, 1e-8}) {
        const surface_ray::Result result = run(
            "positive_gap_" + std::to_string(gap == 1e-8),
            surface,
            {-2, 0, -gap},
            direction
        );
        complete(result);

        MINI_CHECK(result.roots.empty());
    }

    const surface_ray::Result tangent = run(
        "tangent_bowl",
        surface,
        {-2, 0, 0},
        direction,
        1e-7,
        {4096, 64}
    );

    MINI_CHECK(!tangent.complete);
    MINI_CHECK(!tangent.failure.empty());
}

MINI_TEST("Surface Ray", "Compressed Distinct Parameter Branches") {
    const double lambda = 1e8;
    const std::vector<std::vector<Point>> points = {
        {{0.25, -1, 0}, {-0.25, -1, 0.5}, {0.25, -1, 1}},
        {{0.25, 1, 0}, {-0.25, 1, 0.5}, {0.25, 1, 1}}
    };
    const std::vector<std::vector<double>> weights(2, {1, lambda, lambda * lambda});
    const NurbsSurface surface = NurbsSurface::create_from_parameters(
        points,
        weights,
        {0, 1},
        {0, 1},
        {3, 3},
        {2, 2},
        2,
        1
    );
    const Point origin(0.0625, 0.17, -1);
    const Vector direction(0, 0, 1);
    const surface_ray::Result result = run(
        "compressed_branches",
        surface,
        origin,
        direction
    );
    complete(result);

    MINI_CHECK(result.roots.size() == 2);

    const std::array<double, 2> parameters = {0.25, 0.75};
    const std::array<double, 2> distances = {1.25, 1.75};
    const std::array<int, 2> crossings = {-1, 1};

    for (int i = 0; i < 2; ++i) {
        const surface_ray::Root& root = result.roots[i];
        const double s = lambda * root.u / (1.0 + (lambda - 1.0) * root.u);

        MINI_CHECK(std::abs(s - parameters[i]) <= 1e-7);
        MINI_CHECK(std::abs(root.distance - distances[i]) <= 1e-7);
        MINI_CHECK(root.crossing == crossings[i]);

        verify(
            surface,
            origin,
            direction,
            root,
            1e-7
        );
    }

    MINI_CHECK(result.roots[1].u - result.roots[0].u < 1e-7);
    MINI_CHECK(result.roots[0].enclosure[1] < result.roots[1].enclosure[0]);
}

MINI_TEST("Surface Ray", "Original Knot Boundary Root") {
    const NurbsSurface surface = NurbsSurface::create(
        false,
        false,
        1,
        1,
        3,
        2,
        {{-1, -1, 2}, {-1, 1, 2}, {0, -1, 2}, {0, 1, 2}, {1, -1, 2}, {1, 1, 2}}
    );
    const surface_ray::Result result = run(
        "internal_knot_root",
        surface,
        {0, 0.3, -1},
        {0, 0, 1}
    );
    complete(result);

    MINI_CHECK(result.roots.size() == 1);
    MINI_CHECK(std::abs(result.roots[0].distance - 3.0) <= 1e-7);
    MINI_CHECK(result.roots[0].chart[0] < result.roots[0].u);
    MINI_CHECK(result.roots[0].chart[1] > result.roots[0].u);
}

MINI_TEST("Surface Ray", "Same World Point Distinct Branches") {
    const double lambda = 1e8;
    const std::vector<std::vector<Point>> points = {
        {{0.25, -1, 0}, {-0.25, -1, 0}, {0.25, -1, 0}},
        {{0.25, 1, 0}, {-0.25, 1, 0}, {0.25, 1, 0}}
    };
    const std::vector<std::vector<double>> weights(2, {1, lambda, lambda * lambda});
    const NurbsSurface surface = NurbsSurface::create_from_parameters(
        points,
        weights,
        {0, 1},
        {0, 1},
        {3, 3},
        {2, 2},
        2,
        1
    );
    const surface_ray::Result result = run(
        "same_world_branches",
        surface,
        {0.0625, 0.17, -1},
        {0, 0, 1}
    );
    complete(result);

    MINI_CHECK(result.roots.size() == 2);

    std::vector<double> parameters;

    for (const surface_ray::Root& root : result.roots) {
        parameters.push_back(lambda * root.u / (1.0 + (lambda - 1.0) * root.u));

        int crossing = 1;

        if (parameters.back() < 0.5)
            crossing = -1;

        MINI_CHECK(root.crossing == crossing);
        MINI_CHECK(std::abs(root.distance - 1.0) <= 1e-7);
        MINI_CHECK(root.point.distance({0.0625, 0.17, 0}) <= 1e-7);
    }

    std::sort(parameters.begin(), parameters.end());

    MINI_CHECK(std::abs(parameters[0] - 0.25) <= 1e-7);
    MINI_CHECK(std::abs(parameters[1] - 0.75) <= 1e-7);
}

MINI_TEST("Surface Ray", "Boundary Coincidence And Budget Are Explicit") {
    const NurbsSurface surface = plane();
    const surface_ray::Result boundary = run(
        "natural_boundary",
        surface,
        {-1, 0, -1},
        {0, 0, 1},
        1e-7,
        {4096, 64}
    );

    MINI_CHECK(!boundary.complete);
    MINI_CHECK(!boundary.failure.empty());

    const surface_ray::Result coincident = run(
        "coincident_line",
        surface,
        {-2, 0, 2},
        {1, 0, 0}
    );

    MINI_CHECK(!coincident.complete);
    MINI_CHECK(!coincident.failure.empty());

    const surface_ray::Result limited = run(
        "zero_depth_tangency",
        bowl(),
        {-2, 0, 0},
        {1, 0, 0},
        1e-7,
        {1, 0}
    );

    MINI_CHECK(!limited.complete);
    MINI_CHECK(!limited.failure.empty());

    const surface_ray::Result behind = run(
        "behind_origin",
        surface,
        {0, 0, 3},
        {0, 0, 1}
    );
    complete(behind);

    MINI_CHECK(behind.roots.empty());

    const surface_ray::Result at_origin = run(
        "root_at_origin",
        surface,
        {0, 0, 2},
        {0, 0, 1},
        1e-7,
        {4096, 64}
    );

    MINI_CHECK(!at_origin.complete);
    MINI_CHECK(!at_origin.failure.empty());
}

MINI_TEST("Surface Ray", "Certified Crossing And Orientation") {
    for (int dominant = 0; dominant < 3; ++dominant) {
        std::array<int, 2> transverse;
        int index = 0;

        for (int d = 0; d < 3; ++d)
            if (d != dominant)
                transverse[index++] = d;

        Point target;
        target[dominant] = 2.0;
        std::vector<Point> points;

        for (double u : {-1.0, 1.0})
            for (double v : {-1.0, 1.0}) {
                Point point = target;
                point[transverse[0]] = u;
                point[transverse[1]] = v;
                points.push_back(point);
            }

        const NurbsSurface source = NurbsSurface::create(
            false,
            false,
            1,
            1,
            2,
            2,
            points
        );

        for (int direction_sign : {-1, 1})
            for (int orientation = 0; orientation < 3; ++orientation) {
                NurbsSurface surface = source;

                if (orientation == 1)
                    MINI_CHECK(surface.reverse(0));

                if (orientation == 2)
                    MINI_CHECK(surface.transpose());

                Vector direction(0.2, 0.3, 0.4);
                direction[dominant] = direction_sign * 2.0;
                const Point origin = target - direction.normalized() * 3.0;
                const surface_ray::Result result = run(
                    "orientation_" + std::to_string(dominant) + "_" +
                        std::to_string(direction_sign) + "_" + std::to_string(orientation),
                    surface,
                    origin,
                    direction
                );
                complete(result);

                MINI_CHECK(result.roots.size() == 1);

                int expected = direction_sign;

                if (dominant % 2 == 1)
                    expected = -expected;

                if (orientation != 0)
                    expected = -expected;

                MINI_CHECK(result.roots[0].crossing == expected);
                MINI_CHECK(result.roots[0].point.distance(target) <= 1e-7);

                verify(
                    surface,
                    origin,
                    direction,
                    result.roots[0],
                    1e-7
                );
            }
    }
}

MINI_TEST("Surface Ray", "Origin Candidates Before Trim Classification") {
    const NurbsSurface surface = plane();
    const surface_ray::Options options{200000, 96, true};

    for (double sign : {-1.0, 1.0}) {
        const surface_ray::Result result = run(
            "origin_candidate_" + std::to_string(sign),
            surface,
            {0, 0, 2},
            {0.2, 0.3, sign},
            1e-7,
            options
        );
        complete(result);

        MINI_CHECK(result.roots.size() == 1);

        const surface_ray::Root& root = result.roots.front();

        MINI_CHECK(root.distance_enclosure[0] <= 0.0);
        MINI_CHECK(root.distance_enclosure[1] >= 0.0);
        MINI_CHECK(root.point.distance({0, 0, 2}) <= 1e-7);
        MINI_CHECK(root.crossing == static_cast<int>(sign));
    }

    const surface_ray::Result behind = run(
        "origin_option_behind",
        surface,
        {0, 0, 2.0000002},
        {0, 0, 1},
        1e-7,
        options
    );
    complete(behind);

    MINI_CHECK(behind.roots.empty());

    const surface_ray::Result forward = run(
        "origin_option_forward",
        surface,
        {0, 0, 1.9999998},
        {0, 0, 1},
        1e-7,
        options
    );
    complete(forward);

    MINI_CHECK(forward.roots.size() == 1);
    MINI_CHECK(forward.roots.front().distance_enclosure[0] > 0.0);

    const surface_ray::Result coincident = run(
        "origin_option_coincident",
        surface,
        {0, 0, 2},
        {1, 0, 0},
        1e-7,
        {4096, 64, true}
    );

    MINI_CHECK(!coincident.complete);
    MINI_CHECK(!coincident.failure.empty());
}

MINI_TEST("Surface Ray", "Bore Supporting Plane Origin Candidates") {
    const BRep solid = BRep::create_block_with_hole(
        4,
        4,
        2,
        1
    );
    const NurbsSurface& surface = solid.m_surfaces[solid.m_faces.back().surface_index].nurbs();
    const std::array<Vector, 7> directions = {
        Vector(1.0, 0.371, 0.529),
        Vector(-0.217, 1.0, 0.413),
        Vector(0.319, -0.271, 1.0),
        Vector(-1.0, 0.723, -0.219),
        Vector(0.613, -1.0, -0.417),
        Vector(-0.531, -0.337, -1.0),
        Vector(1.0, 1.0, 1.0)
    };
    int index = 0;

    for (const Vector& direction : directions) {
        const surface_ray::Result result = run(
            "bore_origin_candidate_" + std::to_string(index++),
            surface,
            {0, 0, 1},
            direction,
            1e-7,
            {200000, 96, true}
        );
        complete(result);

        MINI_CHECK(result.roots.size() == 1);

        const surface_ray::Root& root = result.roots.front();

        MINI_CHECK(root.distance_enclosure[0] <= 0.0);
        MINI_CHECK(root.distance_enclosure[1] >= 0.0);
        MINI_CHECK(root.point.distance({0, 0, 1}) <= 1e-7);
    }
}

MINI_TEST("Surface Ray", "Flat Patches In Closed Form") {
    const NurbsSurface surface = plane();
    const Vector up(0, 0, 1);
    const surface_ray::Result inside = run(
        "flat_inside",
        surface,
        {0.3, -0.2, -1},
        up
    );
    complete(inside);

    MINI_CHECK(inside.cells == 1);
    MINI_CHECK(inside.roots.size() == 1);
    MINI_CHECK(inside.roots[0].crossing == 1);
    MINI_CHECK(std::abs(inside.roots[0].distance - 3.0) < 1e-12);
    MINI_CHECK(inside.roots[0].point.distance({0.3, -0.2, 2}) < 1e-12);

    verify(
        surface,
        {0.3, -0.2, -1},
        up,
        inside.roots[0],
        1e-7
    );
    const surface_ray::Result outside = run(
        "flat_outside",
        surface,
        {1.5, 0, -1},
        up
    );

    MINI_CHECK(outside.complete);
    MINI_CHECK(outside.cells == 1);
    MINI_CHECK(outside.roots.empty());

    const surface_ray::Result edge = run(
        "flat_edge",
        surface,
        {-1, 0.25, -1},
        up
    );

    MINI_CHECK(!edge.complete);
    MINI_CHECK(edge.cells == 1);
    MINI_CHECK(edge.roots.empty());

    const surface_ray::Result corner = run(
        "flat_corner",
        surface,
        {1, 1, -1},
        up
    );

    MINI_CHECK(!corner.complete);
    MINI_CHECK(corner.cells == 1);
    MINI_CHECK(corner.roots.empty());

    const surface_ray::Result edge_behind = run(
        "flat_edge_behind",
        surface,
        {-1, 0.25, 3},
        up
    );

    MINI_CHECK(edge_behind.complete);
    MINI_CHECK(edge_behind.roots.empty());

    const surface_ray::Result in_plane = run(
        "flat_in_plane",
        surface,
        {-2, 0, 2},
        {1, 0, 0}
    );

    MINI_CHECK(!in_plane.complete);
    MINI_CHECK(in_plane.cells == 1);

    const surface_ray::Result beside = run(
        "flat_beside",
        surface,
        {-2, 0, 1},
        {1, 0, 0}
    );

    MINI_CHECK(beside.complete);
    MINI_CHECK(beside.cells == 1);
    MINI_CHECK(beside.roots.empty());

    const surface_ray::Result on_plane = run(
        "flat_on_plane",
        surface,
        {0, 0, 2},
        {0.2, 0.3, 1},
        1e-7,
        {200000, 96, true}
    );
    complete(on_plane);

    MINI_CHECK(on_plane.cells == 1);
    MINI_CHECK(on_plane.roots.size() == 1);
    MINI_CHECK(on_plane.roots[0].distance_enclosure[0] <= 0.0);
    MINI_CHECK(on_plane.roots[0].distance_enclosure[1] >= 0.0);

    const Xform placed = Xform::translation(2000, -2000, 2000) *
        Xform::rotation(Vector(1, 2, 3), 0.7);
    const NurbsSurface turned = surface.transformed(placed);
    const Point origin = Point(0.3, -0.2, -1).transformed(placed);
    const Vector direction = Point(0.3, -0.2, 2).transformed(placed) - origin;
    const surface_ray::Result far = run(
        "flat_far",
        turned,
        origin,
        direction
    );
    complete(far);

    MINI_CHECK(far.cells == 1);
    MINI_CHECK(far.roots.size() == 1);
    MINI_CHECK(std::abs(far.roots[0].distance - 3.0) < 1e-9);

    verify(
        turned,
        origin,
        direction,
        far.roots[0],
        1e-7
    );

    const NurbsSurface triangle = NurbsSurface::create(
        false,
        false,
        1,
        1,
        2,
        2,
        {{-1, -1, 2}, {0, 1, 2}, {1, -1, 2}, {0, 1, 2}}
    );
    const surface_ray::Result in_triangle = run(
        "triangle_inside",
        triangle,
        {0.1, -0.5, -1},
        up
    );
    complete(in_triangle);

    MINI_CHECK(in_triangle.cells == 1);
    MINI_CHECK(in_triangle.roots.size() == 1);
    MINI_CHECK(in_triangle.roots[0].point.distance({0.1, -0.5, 2}) < 1e-12);

    verify(
        triangle,
        {0.1, -0.5, -1},
        up,
        in_triangle.roots[0],
        1e-7
    );
    const surface_ray::Result off_triangle = run(
        "triangle_outside",
        triangle,
        {0.9, 0.5, -1},
        up
    );

    MINI_CHECK(off_triangle.complete);
    MINI_CHECK(off_triangle.cells == 1);
    MINI_CHECK(off_triangle.roots.empty());

    const surface_ray::Result triangle_base = run(
        "triangle_base",
        triangle,
        {0.25, -1, -1},
        up
    );

    MINI_CHECK(!triangle_base.complete);
    MINI_CHECK(triangle_base.cells == 1);
}

MINI_TEST("Surface Ray", "Recognised Forms Beside The Search") {
    const Xform placed = Xform::translation(3, -2, 1) * Xform::rotation(Vector(1, 2, 3), 0.7);
    const std::array<BRep, 4> solids = {
        BRep::create_sphere(0.9),
        BRep::create_cylinder(0.6, 1.2),
        BRep::create_cone(0.7, 1.1),
        BRep::create_torus(0.8, 0.25)
    };

    for (int kind = 0; kind < 4; ++kind) {
        const NurbsSurface surface = solids[kind].m_surfaces[0].nurbs().transformed(placed);
        std::optional<surface_ray::Form> form;
        surface_ray::Options options{200000, 96, true};
        options.form = &form;
        size_t roots = 0;

        for (int k = 0; k < 40; ++k) {
            const Point origin = Point(
                0.9 * std::sin(k),
                0.9 * std::cos(3.0 * k),
                0.4 + 0.5 * std::sin(7.0 * k)
            )
                .transformed(placed);
            const Vector direction(std::cos(5.0 * k), std::sin(2.0 * k), std::cos(11.0 * k));
            const surface_ray::Result search = surface_ray::intersect(
                surface,
                origin,
                direction,
                1e-7,
                {200000, 96, true}
            );
            const surface_ray::Result found = surface_ray::intersect(
                surface,
                origin,
                direction,
                1e-7,
                options
            );

            MINI_CHECK(found.complete == search.complete);
            MINI_CHECK(found.failure == search.failure);
            MINI_CHECK(found.roots.size() == search.roots.size());

            for (size_t i = 0; i < std::min(found.roots.size(), search.roots.size()); ++i) {
                const surface_ray::Root& a = found.roots[i];
                const surface_ray::Root& b = search.roots[i];

                MINI_CHECK(a.crossing == b.crossing);
                MINI_CHECK(a.distance_enclosure[0] <= b.distance_enclosure[1]);
                MINI_CHECK(b.distance_enclosure[0] <= a.distance_enclosure[1]);
                MINI_CHECK(a.point.distance(b.point) <= 1e-7);
            }

            roots += found.roots.size();
        }

        MINI_CHECK(form);
        MINI_CHECK(form->implicit.kind == kind + 2);
        MINI_CHECK(form->band <= form->gauge * 1e-7);
        MINI_CHECK(roots >= 10);
    }
}

MINI_TEST("Surface Ray", "Controls Clear The Ray") {
    const NurbsSurface sphere = BRep::create_sphere(1.0).m_surfaces[0].nurbs();
    const surface_ray::Result beside = run(
        "controls_beside",
        sphere,
        {3, 0, 0},
        {0, 1, 0}
    );

    MINI_CHECK(beside.complete);
    MINI_CHECK(beside.roots.empty());
    MINI_CHECK(beside.cells == 0);

    const surface_ray::Result behind = run(
        "controls_behind",
        sphere,
        {3, 0.1, 0.2},
        {1, 0, 0}
    );

    MINI_CHECK(behind.complete);
    MINI_CHECK(behind.roots.empty());
    MINI_CHECK(behind.cells == 0);

    const surface_ray::Result through = run(
        "controls_through",
        sphere,
        {-3, 0.1, 0.2},
        {1, 0, 0}
    );

    MINI_CHECK(through.complete);
    MINI_CHECK(through.roots.size() == 2);
    MINI_CHECK(through.cells > 0);
}

MINI_TEST("Surface Ray", "Disjoint Spans Clear The Ray Without Blossoming") {
    NurbsSurface dome = plane();

    MINI_CHECK(dome.increase_degree(0, 3));
    MINI_CHECK(dome.increase_degree(1, 3));

    for (int dir : {0, 1}) {
        const std::pair<double, double> kept_closure = dome.domain(dir);
        const double a = kept_closure.first;
        const double b = kept_closure.second;

        for (int k = 1; k < 20; ++k)
            MINI_CHECK(dome.insert_nurbsknot(dir, a + (b - a) * k / 20.0, 1));
    }

    for (int i = 0; i < dome.cv_count(0); ++i)
        for (int j = 0; j < dome.cv_count(1); ++j) {
            const Point p = dome.get_cv(i, j);

            MINI_CHECK(
                dome.set_cv(i, j, Point(p[0], p[1], p[2] + 0.1 * (p[0] * p[0] + p[1] * p[1])))
            );
        }

    const surface_ray::Result hit = surface_ray::intersect(
        dome,
        {0.03, 0.03, -1.0},
        {0.0, 0.0, 1.0},
        1e-7
    );

    MINI_CHECK(hit.complete);
    MINI_CHECK(hit.roots.size() == 1);
    MINI_CHECK(hit.cells > 0);
    MINI_CHECK(hit.cells < 20);
}

MINI_TEST("Surface Ray", "Many Spans Seen Once Along Each Ray") {
    NurbsSurface dome = plane();

    MINI_CHECK(dome.increase_degree(0, 4) && dome.increase_degree(1, 4));

    for (int dir = 0; dir < 2; ++dir) {
        const std::pair<double, double> domain = dome.domain(dir);
        const double step = (domain.second - domain.first) / 40.0;

        for (int k = 1; k < 40; ++k)
            MINI_CHECK(dome.insert_nurbsknot(dir, domain.first + step * k, 1));
    }

    for (int i = 0; i < dome.cv_count(0); ++i)
        for (int j = 0; j < dome.cv_count(1); ++j) {
            const Point p = dome.get_cv(i, j);
            MINI_CHECK(dome.set_cv(i, j, {p[0], p[1], 0.2 * (p[0] * p[0] + p[1] * p[1])}));
        }

    for (int k = 0; k < 12; ++k) {
        const Point low(0.7 * std::sin(k + 0.3), 0.7 * std::cos(2.0 * k), -1.0);
        const surface_ray::Result up = surface_ray::intersect(dome, low, {0, 0, 1});
        const surface_ray::Result down = surface_ray::intersect(dome, low, {0, 0, -1});
        const surface_ray::Result past = surface_ray::intersect(dome, low, {1, 0, 0});

        MINI_CHECK(up.complete && up.roots.size() == 1);
        MINI_CHECK(down.complete && down.roots.empty() && down.cells == 0);
        MINI_CHECK(past.complete && past.roots.empty() && past.cells == 0);

        const Point hit = dome.point_at(up.roots[0].u, up.roots[0].v);

        MINI_CHECK(std::hypot(hit[0] - low[0], hit[1] - low[1]) < 1e-9);
    }
}

MINI_TEST("Surface Ray", "Thread Flank Of Many High Degree Spans") {
    constexpr int count = 290;
    std::vector<double> knots(10, 0.0);

    for (int k = 1; k < 32; ++k)
        knots.insert(knots.end(), 9, k);

    knots.insert(knots.end(), 10, 32.0);

    std::vector<Point> points;

    for (double radius : {8.0, 10.0})
        for (int j = 0; j < count; ++j) {
            const double turn = std::accumulate(knots.begin() + j, knots.begin() + j + 10, 0.0) /
                320.0;
            const double angle = 4.0 * Tolerance::TWO_PI * turn;
            points.push_back({
                radius * std::cos(angle),
                radius * std::sin(angle),
                6.0 * turn + 0.05 * (radius - 8.0)
            });
        }

    NurbsSurface flank = NurbsSurface::create(
        false,
        false,
        1,
        10,
        2,
        count,
        points
    );
    flank.m_nurbsknot[1] = knots;

    MINI_CHECK(flank.is_valid());
    MINI_CHECK(flank.get_span_vector(1).size() == 33);

    std::vector<Point> origins;
    std::vector<Vector> directions;

    for (int k = 0; k < 400; ++k) {
        const double height = 3.0 + 2.4 * std::sin(7.0 * k);
        origins.push_back({9.0 * std::sin(k), 9.0 * std::cos(3.0 * k), height});
        directions.push_back(
            Vector(std::cos(5.0 * k), std::sin(2.0 * k), 0.3 * std::cos(11.0 * k)).normalized()
        );
    }

    std::optional<surface_ray::Form> form;
    surface_ray::Options options{200000, 96, true};
    options.form = &form;
    std::vector<surface_ray::Result> results;
    std::array<nurbs_interval::Homogeneous, 22> controls{};
    double blossoms = std::numeric_limits<double>::infinity();

    for (int round = 0; round < 5; ++round) {
        form.reset();
        results.clear();
        const std::clock_t start = std::clock();

        for (int k = 0; k < 400; ++k)
            results.push_back(
                surface_ray::intersect(
                    flank,
                    origins[k],
                    directions[k],
                    1e-7,
                    options
                )
            );

        const std::clock_t blossoming = std::clock();

        for (int k = 0; k < 4000; ++k) {
            const double span = static_cast<double>(k % 32);

            MINI_CHECK(
                nurbs_interval::surface_controls(
                    flank,
                    {0.25, 0.5, span + 0.25, span + 0.5},
                    {0.0, 0.0, 0.0},
                    false,
                    controls.data()
                )
            );
        }

        const double each = static_cast<double>(std::clock() - blossoming) / 4000.0;

        blossoms = std::min(blossoms, static_cast<double>(blossoming - start) / each);
    }

    MINI_CHECK(blossoms < 7000.0);

    std::size_t roots = 0;
    std::size_t cells = 0;

    for (const surface_ray::Result& result : results) {
        MINI_CHECK(result.complete);

        roots += result.roots.size();
        cells += result.cells;
    }

    MINI_CHECK(roots == 123);
    MINI_CHECK(cells < 4000);

    for (int k = 0; k < 400; k += 10) {
        const NurbsCurve line = NurbsCurve::create(
            false,
            1,
            {origins[k], origins[k] + directions[k] * 60.0}
        );
        const curve_surface_intersection::Result crossings = curve_surface_intersection::intersect(
            line,
            flank,
            1e-7
        );

        MINI_CHECK(crossings.complete);
        MINI_CHECK(crossings.points.size() == results[k].roots.size());

        for (const surface_ray::Root& root : results[k].roots)
            verify(
                flank,
                origins[k],
                directions[k],
                root,
                1e-7
            );
    }
}

MINI_TEST("Surface Ray", "Knots A Hair Apart Do Not Slice The Other Parameter") {
    NurbsSurface scroll = plane();

    MINI_CHECK(scroll.increase_degree(0, 4) && scroll.increase_degree(1, 6));

    for (int k = 1; k < 9; ++k)
        MINI_CHECK(scroll.insert_nurbsknot(1, scroll.domain(1).first + 0.4 + 2e-8 * k, 6));

    const int last = scroll.cv_count(1) - 1;

    for (int i = 0; i < scroll.cv_count(0); ++i)
        for (int j = 0; j <= last; ++j) {
            const double turn = 3.0 * Tolerance::TWO_PI * j / last;
            const double radius = 1.0 + 0.1 * turn + 0.05 * i * i;
            const Point control(i, radius * std::cos(turn), radius * std::sin(turn));
            MINI_CHECK(scroll.set_cv(i, j, control));
        }

    for (int k = 0; k < 24; ++k) {
        const Xform pose = Xform::rotation_x(0.7 * k) * Xform::rotation_z(1.1 * k);
        const Point origin = Point(1.0 + 0.08 * k, 0.0, 0.0).transformed(pose);
        const Vector across(0.1, std::cos(k + 0.5), std::sin(k + 0.5));
        const surface_ray::Result hit = surface_ray::intersect(
            scroll.transformed(pose),
            origin,
            across.transformed(pose)
        );

        MINI_CHECK(hit.complete && hit.roots.size() == 3);
        MINI_CHECK(hit.cells < 1000);
    }
}

MINI_TEST("Surface Ray", "Invalid Inputs") {
    for (double tolerance : {0.0, -1.0, std::numeric_limits<double>::quiet_NaN()}) {
        bool rejected = false;

        try {
            static_cast<void>(surface_ray::intersect(
                plane(),
                {},
                {0, 0, 1},
                tolerance
            ));
        } catch (const std::invalid_argument&) {
            rejected = true;
        }

        MINI_CHECK(rejected);
    }
}

MINI_TEST("Surface Ray", "A Root Is Tightened About Its Polished Place In One Step") {
    const std::array<Xform, 3> poses = {
        Xform::identity(),
        Xform::rotation_y(30, true) * Xform::translation(7, -3, 2),
        Xform::rotation_z(-20, true) * Xform::rotation_x(45, true) * Xform::translation(-50, 9, 1)
    };

    for (const Xform& pose : poses) {
        const NurbsSurface surface = bowl().transformed(pose);

        for (int k = 0; k < 8; ++k) {
            const Point origin = pose.transform_point(Point(0.3 + 0.05 * k, 0.07 * k - 0.4, 3));
            const Vector direction = Vector(0.1, 0.05, -1).transformed(pose);
            const surface_ray::Result hit = surface_ray::intersect(
                surface,
                origin,
                direction,
                1e-9
            );

            MINI_CHECK(hit.complete && hit.roots.size() == 1);

            if (hit.roots.size() != 1)
                continue;

            const surface_ray::Root& root = hit.roots[0];
            MINI_CHECK(root.tightenings <= 1);
            MINI_CHECK(root.point.distance(surface.point_at(root.u, root.v)) <= 1e-9);
            MINI_CHECK(root.enclosure[0] <= root.u && root.u <= root.enclosure[1]);
            MINI_CHECK(root.enclosure[2] <= root.v && root.v <= root.enclosure[3]);
            MINI_CHECK(root.distance_enclosure[1] - root.distance_enclosure[0] <= 1e-9);
        }
    }
}
