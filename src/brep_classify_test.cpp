#include "bop.h"
#include "bop_builder_solid.h"
#include "brep_check.h"
#include "brep_classify.h"
#include "brep_face_boundary.h"
#include "nurbs_memo.h"
#include "primitives.h"
#include "file_step.h"
#include "mini_test.h"
#include "tolerance.h"
#include <array>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <tuple>

using namespace laika_cpp;
using namespace laika_cpp::mini_test;

namespace {

/// The state of the point at an angle and a radius about the z axis.
brep_classify::State state_about_z(
    const brep_classify::Solid& solid,
    double angle,
    double radius,
    double height
) {
    const Point query(radius * std::cos(angle), radius * std::sin(angle), height);

    return brep_classify::point(solid, query, 1e-7);
}

/// Write a model, a point and the rays that decided its state.
void save_failure(
    const BRep& shape,
    const Point& query,
    double tolerance,
    brep_classify::State state
) {
    const std::array<Vector, 7> directions = {
        Vector(1.0, 0.371, 0.529),
        Vector(-0.217, 1.0, 0.413),
        Vector(0.319, -0.271, 1.0),
        Vector(-1.0, 0.723, -0.219),
        Vector(0.613, -1.0, -0.417),
        Vector(-0.531, -0.337, -1.0),
        Vector(1.0, 1.0, 1.0)
    };
    nlohmann::ordered_json rays = nlohmann::ordered_json::array();

    for (const Vector& direction : directions) {
        const brep_classify::RayResult result = brep_classify::ray(
            shape,
            query,
            direction,
            tolerance
        );
        nlohmann::ordered_json hits = nlohmann::ordered_json::array();

        for (const brep_classify::RayHit& hit : result.hits)
            hits.push_back({
                {"face", hit.face},
                {"u", hit.u},
                {"v", hit.v},
                {"distance", hit.distance},
                {"distance_enclosure", hit.distance_enclosure},
                {"crossing", hit.crossing},
                {"trim", static_cast<int>(hit.trim)}
            });

        rays.push_back({
            {"direction", {direction[0], direction[1], direction[2]}},
            {"complete", result.complete},
            {"failure", result.failure},
            {"unresolved_face", result.unresolved_face},
            {"unresolved_domain", result.unresolved_domain},
            {"hits", hits}
        });
    }

    const nlohmann::ordered_json report = {
        {"shape", shape.jsondump()},
        {"query", {query[0], query[1], query[2]}},
        {"tolerance", tolerance},
        {"state", static_cast<int>(state)},
        {"rays", rays}
    };
    const std::filesystem::path folder =
        std::filesystem::path(__FILE__).parent_path().parent_path() / "build/native-geometry-tests";
    std::filesystem::create_directories(folder);
    std::ofstream(folder / "classification_bore_origin_failure.json") << report.dump(2);
}

}

MINI_TEST("BRep Native Classification", "Narrow Parameter Subdivision") {
    const NurbsCurve source = NurbsCurve::create(false, 2, {{0, 0, 0}, {1, 2, 0}, {2, 0, 0}});

    for (double width : {1e-6, 1e-9, 1e-12}) {
        NurbsCurve curve = source;

        MINI_CHECK(curve.trim(0.5, 0.5 + width));
        MINI_CHECK(curve.domain_start() == 0.5);
        MINI_CHECK(curve.domain_end() == 0.5 + width);

        const std::pair<NurbsCurve, NurbsCurve> pieces = curve.split(0.5 + width * 0.5);

        MINI_CHECK(pieces.first.is_valid());
        MINI_CHECK(pieces.second.is_valid());
        MINI_CHECK(
            pieces.first.point_at_end().distance(source.point_at(0.5 + width * 0.5)) < 1e-12
        );
        MINI_CHECK(pieces.second.point_at_start().distance(pieces.first.point_at_end()) < 1e-12);
    }

    NurbsCurve tiny = source;

    MINI_CHECK(tiny.set_domain(0.0, 1e-12));
    MINI_CHECK(tiny.trim(2e-13, 7e-13));
    MINI_CHECK(tiny.point_at_start().distance(source.point_at(source.domain_end() * 0.2)) < 1e-12);
    MINI_CHECK(tiny.point_at_end().distance(source.point_at(source.domain_end() * 0.7)) < 1e-12);
}

MINI_TEST("BRep Native Classification", "Box And Boundary") {
    const BRep box = BRep::create_box(2, 2, 2);

    MINI_CHECK(brep_classify::point(box, {0, 0, 0}, 1e-7) == brep_classify::State::Inside);
    MINI_CHECK(brep_classify::point(box, {2, 0, 0}, 1e-7) == brep_classify::State::Outside);
    MINI_CHECK(brep_classify::point(box, {1, 0, 0}, 1e-7) == brep_classify::State::Boundary);
    MINI_CHECK(brep_classify::point(box, {1, 1, 0}, 1e-7) == brep_classify::State::Boundary);
    MINI_CHECK(brep_classify::point(box, {1, 1, 1}, 1e-7) == brep_classify::State::Boundary);
    MINI_CHECK(brep_classify::point(BRep(), {0, 0, 0}, 1e-7) == brep_classify::State::Outside);
}

MINI_TEST("BRep Native Classification", "Grazing Ray Has One Root Per Face") {
    const std::filesystem::path root = std::filesystem::path(__FILE__).parent_path().parent_path();
    std::ifstream input(root / "tests/fixtures/native_rotated_cube_classification_failure.json");

    MINI_CHECK(input.good());

    const nlohmann::json fixture = nlohmann::json::parse(input);
    const BRep source = BRep::jsonload(fixture["shape"]);
    const Point original(fixture["query"][0], fixture["query"][1], fixture["query"][2]);
    const double reference = fixture["unique_grazing_root_distance"];

    for (double scale : {0.001, 1.0, 1000.0}) {
        const Xform transform = Xform::translation(31 * scale, -17 * scale, 13 * scale) *
            Xform::scale_xyz(scale, scale, scale);
        const BRep shape = source.transformed(transform);
        const Point query = original.transformed(transform);
        const double tolerance = scale * 1e-7;
        const brep_classify::RayResult ray = brep_classify::ray(
            shape,
            query,
            {-0.217, 1, 0.413},
            tolerance
        );

        MINI_CHECK(ray.complete);
        MINI_CHECK(ray.hits.size() == 2);
        MINI_CHECK(ray.hits[0].face == 4);
        MINI_CHECK(ray.hits[0].crossing == -1);
        MINI_CHECK(ray.hits[1].crossing == 1);
        MINI_CHECK(std::abs(ray.hits[0].distance - scale * reference) <= tolerance);
        MINI_CHECK(brep_classify::point(shape, query, tolerance) == brep_classify::State::Outside);
    }
}

MINI_TEST("BRep Native Classification", "Boundary Tolerance Band") {
    const BRep box = BRep::create_box(2, 2, 2);

    for (int axis = 0; axis < 3; ++axis)
        for (double sign : {-1.0, 1.0})
            for (double offset : {-0.5e-6, 0.5e-6}) {
                Point query;
                query[axis] = sign * (1.0 + offset);

                MINI_CHECK(
                    brep_classify::point(box, query, 1e-6) == brep_classify::State::Boundary
                );

                query[axis] = sign * (1.0 + offset * 4.0);
                brep_classify::State expected;

                if (offset < 0.0)
                    expected = brep_classify::State::Inside;
                else
                    expected = brep_classify::State::Outside;

                MINI_CHECK(brep_classify::point(box, query, 1e-6) == expected);
            }

    const BRep sphere = BRep::create_sphere(1.0);

    MINI_CHECK(
        brep_classify::point(sphere, {0, 0, 1.0 + 0.5e-6}, 1e-6) == brep_classify::State::Boundary
    );
    MINI_CHECK(
        brep_classify::point(sphere, {0, 0, 1.0 + 2e-6}, 1e-6) == brep_classify::State::Outside
    );
}

MINI_TEST("BRep Native Classification", "Rational Sphere Rays") {
    const BRep sphere = BRep::create_sphere(1.0);
    const brep_classify::RayResult ray = brep_classify::ray(
        sphere,
        {-2, 0.13, 0.21},
        {3, 0, 0},
        1e-7
    );

    if (!ray.complete)
        throw std::runtime_error(ray.failure);

    MINI_CHECK(ray.complete);
    MINI_CHECK(ray.hits.size() == 2);

    const double x = std::sqrt(1.0 - 0.13 * 0.13 - 0.21 * 0.21);

    MINI_CHECK(std::abs(ray.hits[0].distance - (2.0 - x)) < 1e-7);
    MINI_CHECK(std::abs(ray.hits[1].distance - (2.0 + x)) < 1e-7);
    MINI_CHECK(ray.hits[0].crossing == -1);
    MINI_CHECK(ray.hits[1].crossing == 1);
    MINI_CHECK(brep_classify::point(sphere, {0, 0, 0}, 1e-7) == brep_classify::State::Inside);
    MINI_CHECK(brep_classify::point(sphere, {0, 0, 1.1}, 1e-7) == brep_classify::State::Outside);
    MINI_CHECK(brep_classify::point(sphere, {0, 0, 1}, 1e-7) == brep_classify::State::Boundary);
    MINI_CHECK(brep_classify::point(sphere, {1, 0, 0}, 1e-7) == brep_classify::State::Boundary);
}

MINI_TEST("BRep Native Classification", "Bore Trims") {
    const BRep solid = BRep::create_block_with_hole(
        4,
        4,
        2,
        1
    );
    const brep_classify::RayResult bore = brep_classify::ray(
        solid,
        {0, 0, -3},
        {0, 0, 1},
        1e-7
    );

    if (!bore.complete)
        throw std::runtime_error(bore.failure);

    MINI_CHECK(bore.complete);
    MINI_CHECK(bore.hits.empty());

    const brep_classify::RayResult wall = brep_classify::ray(
        solid,
        {-3, 0.2, 0},
        {1, 0, 0},
        1e-7
    );

    MINI_CHECK(wall.complete);
    MINI_CHECK(wall.hits.size() == 4);
    MINI_CHECK(brep_classify::point(solid, {0, 0, 0}, 1e-7) == brep_classify::State::Outside);
    MINI_CHECK(brep_classify::point(solid, {1.5, 0, 0}, 1e-7) == brep_classify::State::Inside);
    MINI_CHECK(brep_classify::point(solid, {1, 0, 0}, 1e-7) == brep_classify::State::Boundary);

    const brep_classify::State state = brep_classify::point(solid, {0, 0, 1}, 1e-7);

    if (state != brep_classify::State::Outside)
        save_failure(
            solid,
            {0, 0, 1},
            1e-7,
            state
        );

    MINI_CHECK(state == brep_classify::State::Outside);
    MINI_CHECK(brep_classify::point(solid, {1.5, 0, 1}, 1e-7) == brep_classify::State::Boundary);
}

/// A ray through the gap between a wall and its loose lid crosses neither.
MINI_TEST("BRep Native Classification", "Ray Through The Gap Of A Loose Edge") {
    BRep can = BRep::create_cylinder(1.0, 2.0);
    double top = -INFINITY;

    for (const BRepVertex& v : can.m_vertices)
        top = std::max(top, v.point[2]);

    for (BRepEdge& edge : can.m_edges)
        if (edge.start_vertex == edge.end_vertex &&
            can.m_vertices[edge.start_vertex].point[2] == top) {
            can.m_vertices[edge.start_vertex].tolerance = 0.01;
            edge.tolerance = 0.01;
        }

    for (Surface& surface : can.m_surfaces)
        if (surface.kind() == Surface::Kind::Plane && std::abs(surface.origin()[2] - top) < 1e-9)
            surface = surface.transformed(Xform::translation(0, 0, 0.01));

    const brep_classify::Solid solid(can, 1e-7, true);
    const Vector along(1.0, 0.371, 0.529);
    const double across = std::hypot(along[0], along[1]);
    const Point leaves(along[0] / across, along[1] / across, top + 0.005);
    const Point enters(-leaves[0], -leaves[1], leaves[2]);

    MINI_CHECK(
        brep_classify::point(solid, leaves + along * -0.8, 1e-7) == brep_classify::State::Inside
    );
    MINI_CHECK(
        brep_classify::point(solid, enters + along * -0.5, 1e-7) == brep_classify::State::Outside
    );
}

MINI_TEST("BRep Native Classification", "Thin Torus And Cone") {
    const BRep torus = BRep::create_torus(2.0, 0.01);

    MINI_CHECK(brep_classify::point(torus, {0, 0, 0}, 1e-7) == brep_classify::State::Outside);
    MINI_CHECK(brep_classify::point(torus, {2, 0, 0}, 1e-7) == brep_classify::State::Inside);
    MINI_CHECK(brep_classify::point(torus, {2, 0, 0.02}, 1e-7) == brep_classify::State::Outside);
    MINI_CHECK(brep_classify::point(torus, {2.01, 0, 0}, 1e-7) == brep_classify::State::Boundary);

    const BRep cone = BRep::create_cone(1.0, 2.0);

    MINI_CHECK(brep_classify::point(cone, {0, 0, 1}, 1e-7) == brep_classify::State::Inside);
    MINI_CHECK(brep_classify::point(cone, {0, 0, 2}, 1e-7) == brep_classify::State::Boundary);
    MINI_CHECK(brep_classify::point(cone, {0.75, 0, 1}, 1e-7) == brep_classify::State::Outside);
}

MINI_TEST("BRep Native Classification", "Recognised Forms Kept On The Solid") {
    const BRep torus = BRep::create_torus(0.8, 0.25).as_nurbs();
    const brep_classify::Solid solid(torus);

    MINI_CHECK(solid.forms.size() == 1);
    MINI_CHECK(!solid.forms[0]);
    MINI_CHECK(brep_classify::point(solid, {0.8, 0.1, 0.05}, 1e-7) == brep_classify::State::Inside);
    MINI_CHECK(solid.forms[0]);
    MINI_CHECK(solid.forms[0]->implicit.kind == 5);

    const surface_ray::Form* kept = &*solid.forms[0];

    MINI_CHECK(brep_classify::point(solid, {0.1, 0.1, 0}, 1e-7) == brep_classify::State::Outside);
    MINI_CHECK(brep_classify::point(solid, {0.3, -0.7, 0.2}, 1e-7) == brep_classify::State::Inside);
    MINI_CHECK(
        brep_classify::point(solid, {0.3, -0.7, 0.3}, 1e-7) == brep_classify::State::Outside
    );
    MINI_CHECK(&*solid.forms[0] == kept);
}

/// Two models with one surface share one form in the scope.
MINI_TEST("BRep Native Classification", "Recognised Forms Laid Out Once In A Scope") {
    const BRep sphere = BRep::create_sphere(0.8).as_nurbs();
    const BRep copy = sphere;
    const nurbs_memo::Scope scope;
    const brep_classify::Solid first(sphere);
    const brep_classify::Solid second(copy);

    MINI_CHECK(brep_classify::point(first, {0.1, 0.2, 0.3}, 1e-7) == brep_classify::State::Inside);
    MINI_CHECK(
        brep_classify::point(second, {0.9, 0.2, 0.3}, 1e-7) == brep_classify::State::Outside
    );
    MINI_CHECK(scope.forms.size() == 1);
    MINI_CHECK(scope.forms.begin()->second->form);
    MINI_CHECK(scope.forms.begin()->second->form->implicit.kind == 2);
    MINI_CHECK(!first.forms[0]);
    MINI_CHECK(!second.forms[0]);
}

/// A cut round face, whose trims are laid in an angle and not the NURBS's parameter.
MINI_TEST("BRep Native Classification", "Round Faces Cut At A General Angle") {
    const double turn = 0.4;
    const BRep low = BRep::create_box(40, 40, 40).transformed(Xform::translation(0, -20, 0));
    const BRep high = BRep::create_box(40, 40, 40)
        .transformed(Xform::translation(0, 20, 0))
        .transformed(Xform::rotation_z(turn));
    const std::vector<BRep> rounds = {
        BRep::create_cylinder(10, 4),
        BRep::create_cone(10, 8),
        BRep::create_sphere(10),
        BRep::create_torus(8, 2)
    };
    const std::vector<double> heights = {2, 4, 0, 0};
    const std::vector<double> radii = {10, 5, 10, 10};

    for (size_t k = 0; k < rounds.size(); ++k) {
        const double height = heights[k];
        const double radius = radii[k];
        const BRep part = bop::apply(
            bop::apply(rounds[k], low, bop::Operation::Difference),
            high,
            bop::Operation::Difference
        );

        MINI_CHECK(part.is_solid());
        MINI_CHECK(!part.is_nurbs());

        const brep_classify::Solid prepared(part, false);

        for (double angle : {0.005, 0.01, 0.1, 0.2})
            for (double side : {0.0, turn}) {
                double inside = angle;
                double outside = -angle;

                if (side > 0.0) {
                    inside = turn - angle;
                    outside = turn + angle;
                }

                MINI_CHECK(
                    state_about_z(
                        prepared,
                        inside,
                        radius,
                        height
                    ) == brep_classify::State::Boundary
                );
                MINI_CHECK(
                    state_about_z(
                        prepared,
                        outside,
                        radius,
                        height
                    ) == brep_classify::State::Outside
                );
                MINI_CHECK(
                    state_about_z(
                        prepared,
                        inside,
                        radius - 0.01,
                        height
                    ) == brep_classify::State::Inside
                );
                MINI_CHECK(
                    state_about_z(
                        prepared,
                        inside,
                        radius + 0.01,
                        height
                    ) == brep_classify::State::Outside
                );
            }
    }
}

MINI_TEST("BRep Native Classification", "Scale And Translation") {
    for (double scale : {0.001, 1.0, 1000.0}) {
        const BRep sphere = BRep::create_sphere(scale);

        MINI_CHECK(
            brep_classify::point(sphere, {0.25 * scale, 0, 0}, scale * 1e-7) ==
                brep_classify::State::Inside
        );
        MINI_CHECK(
            brep_classify::point(sphere, {1.01 * scale, 0, 0}, scale * 1e-7) ==
                brep_classify::State::Outside
        );
    }

    const BRep shifted = BRep::create_sphere(1.0).transformed(Xform::translation(1e6, -1e6, 1e6));

    MINI_CHECK(
        brep_classify::point(shifted, {1e6, -1e6, 1e6}, 1e-6) == brep_classify::State::Inside
    );
    MINI_CHECK(
        brep_classify::point(shifted, {1e6 + 1.01, -1e6, 1e6}, 1e-6) ==
            brep_classify::State::Outside
    );
    MINI_CHECK(
        brep_classify::point(shifted, {1e6, -1e6, 1e6}, 1e-12) == brep_classify::State::Unknown
    );
}

MINI_TEST("BRep Native Classification", "Invalid Inputs") {
    const BRep box = BRep::create_box(2, 2, 2);

    for (double tolerance : {0.0, -1.0, std::numeric_limits<double>::quiet_NaN()}) {
        bool rejected = false;

        try {
            static_cast<void>(brep_classify::point(box, {0, 0, 0}, tolerance));
        } catch (const std::invalid_argument&) {
            rejected = true;
        }

        MINI_CHECK(rejected);
    }

    BRep open = box;
    open.m_shells[0].faces.pop_back();
    bool rejected = false;

    try {
        static_cast<void>(brep_classify::point(open, {0, 0, 0}, 1e-7));
    } catch (const std::invalid_argument&) {
        rejected = true;
    }

    MINI_CHECK(rejected);
}

MINI_TEST("BRep Native Classification", "Cavity And Unused Faces") {
    std::vector<Polyline> faces = BRep::create_box(4, 4, 4).face_polylines();
    const std::vector<Polyline> inner = BRep::create_box(2, 2, 2).face_polylines();
    faces.insert(faces.end(), inner.begin(), inner.end());
    BRep cavity = BRep::from_polylines(faces);

    MINI_CHECK(cavity.shell_count() == 2);

    cavity.m_solids = {{{{0, BRepOrientation::Forward}, {1, BRepOrientation::Reversed}}}};

    MINI_CHECK(cavity.is_solid());
    MINI_CHECK(brep_classify::point(cavity, {0, 0, 0}, 1e-7) == brep_classify::State::Outside);
    MINI_CHECK(brep_classify::point(cavity, {1.5, 0, 0}, 1e-7) == brep_classify::State::Inside);
    MINI_CHECK(brep_classify::point(cavity, {1, 0, 0}, 1e-7) == brep_classify::State::Boundary);
    MINI_CHECK(brep_classify::point(cavity, {3, 0, 0}, 1e-7) == brep_classify::State::Outside);

    cavity.m_solids[0].shells.pop_back();

    MINI_CHECK(brep_classify::point(cavity, {0, 0, 0}, 1e-7) == brep_classify::State::Inside);
}

MINI_TEST("BRep Native Classification", "Rhino Freeform Face Sides") {
    const std::filesystem::path root = std::filesystem::path(__FILE__).parent_path().parent_path();
    const std::vector<BRep> chairs = file_step::read_file_step_breps(
        (root / "tests/fixtures/solidbrep.stp").string()
    );

    MINI_CHECK(chairs.size() == 2);

    nlohmann::ordered_json report = nlohmann::ordered_json::array();

    for (size_t ci = 0; ci < chairs.size(); ++ci) {
        const BRep& chair = chairs[ci];
        int checked = 0;

        for (int fi = 0; fi < chair.face_count(); ++fi) {
            const NurbsSurface& surface = chair.m_surfaces[chair.m_faces[fi].surface_index].nurbs();
            const std::pair<double, double> du = surface.domain(0);
            const std::pair<double, double> dv = surface.domain(1);
            bool found = false;

            for (int i = 1; i < 8 && !found; ++i)
                for (int j = 1; j < 8 && !found; ++j) {
                    const double u = du.first + (du.second - du.first) * i / 8.0;
                    const double v = dv.first + (dv.second - dv.first) * j / 8.0;

                    if (brep_classify::face_uv(
                        chair,
                        fi,
                        {u, v, 0},
                        1e-8
                    ) != brep_classify::State::Inside)
                        continue;

                    const Point p = surface.point_at(u, v);
                    Vector normal = surface.normal_at(u, v);

                    if (chair.face_orientation(fi) == BRepOrientation::Reversed)
                        normal = normal * -1.0;

                    if (!normal.normalize_self())
                        continue;

                    const brep_classify::State inside = brep_classify::point(
                        chair,
                        p - normal * 1e-3,
                        1e-6
                    );
                    const brep_classify::State outside = brep_classify::point(
                        chair,
                        p + normal * 1e-3,
                        1e-6
                    );
                    report.push_back({
                        {"chair", ci},
                        {"face", fi},
                        {"point", {p[0], p[1], p[2]}},
                        {"normal", {normal[0], normal[1], normal[2]}},
                        {"inside", static_cast<int>(inside)},
                        {"outside", static_cast<int>(outside)}
                    });
                    std::filesystem::create_directories(root / "build/native-geometry-tests");
                    std::ofstream(root / "build/native-geometry-tests/chair_classification.json")
                        << report.dump(2);
                    MINI_CHECK(inside == brep_classify::State::Inside);
                    MINI_CHECK(outside == brep_classify::State::Outside);

                    ++checked;
                    found = true;
                }
        }

        MINI_CHECK(checked == chair.face_count());
    }
}

MINI_TEST("BRep Native Classification", "Face Boundary Keeps Independent Raw Domains") {
    BRep box = BRep::create_box(2, 2, 2);
    const BRepRef edge = box.wire_edges(box.m_faces[0].wires[0]).front();
    const int pc = box.pcurve_index(edge.index, 0, edge.orientation);

    MINI_CHECK(edit(box.m_curves_2d[pc])->set_domain(-7, 13));
    MINI_CHECK(edit(box.m_curves_3d[box.m_edges[edge.index].curve_3d_index])->set_domain(32, 35));

    const nlohmann::ordered_json frozen = box.jsondump();
    const brep_face_boundary::Result boundary = brep_face_boundary::extract(box, 0);

    MINI_CHECK(boundary.complete);

    const brep_face_boundary::Use& use = boundary.wires.front().uses.front();

    MINI_CHECK(use.edge.index == edge.index);
    MINI_CHECK(use.pcurve == pc);
    MINI_CHECK(use.pcurve_domain == std::make_pair(-7.0, 13.0));
    MINI_CHECK(use.has_world_domain);
    MINI_CHECK(use.world_domain == std::make_pair(32.0, 35.0));
    MINI_CHECK(
        brep_classify::face_uv(
            box,
            0,
            Point(.5, .5, 0),
            1e-7
        ) == brep_classify::State::Inside
    );
    MINI_CHECK(box.jsondump() == frozen);
}

MINI_TEST("BRep Native Classification", "Face Boundary Preserves Pole And Seam Uses") {
    BRep sphere = BRep::create_sphere(2);

    for (bool reverse : {false, true}) {
        if (reverse)
            sphere.m_faces[0].wires[0].orientation = BRepOrientation::Reversed;
        else
            sphere.m_faces[0].wires[0].orientation = BRepOrientation::Forward;

        const brep_face_boundary::Result boundary = brep_face_boundary::extract(sphere, 0);

        MINI_CHECK(boundary.complete);
        MINI_CHECK(boundary.wires.size() == 1);

        size_t poles = 0;
        size_t ordinary = 0;
        int seam = -1;
        int first_pc = -1;

        for (const brep_face_boundary::Use& use : boundary.wires[0].uses) {
            if (use.degenerated) {
                MINI_CHECK(!use.has_world_domain);
                MINI_CHECK(use.first_vertex == use.last_vertex);

                ++poles;
            } else {
                MINI_CHECK(use.has_world_domain);

                if (seam < 0) {
                    seam = use.edge.index;
                    first_pc = use.pcurve;
                } else {
                    MINI_CHECK(use.edge.index == seam);
                    MINI_CHECK(use.pcurve != first_pc);

                    const Point a = sphere.m_curves_2d[first_pc].nurbs().point_at_start();
                    const Point b = sphere.m_curves_2d[use.pcurve].nurbs().point_at_start();

                    MINI_CHECK(a.distance(b) > 1);
                }

                ++ordinary;
            }
        }

        MINI_CHECK(poles == 2);
        MINI_CHECK(ordinary == 2);
        MINI_CHECK(
            brep_classify::face_uv(
                sphere,
                0,
                Point(2, 1, 0),
                1e-7
            ) == brep_classify::State::Inside
        );
    }
}

MINI_TEST("BRep Native Classification", "Face Boundary Reports Missing Associated PC") {
    BRep box = BRep::create_box(2, 2, 2);
    const int edge = box.wire_edges(box.m_faces[0].wires[0]).front().index;
    std::vector<BRepCurveOnSurface>& images = box.m_edges[edge].pcurves;
    const int support = box.m_faces[0].surface_index;

    for (int i = static_cast<int>(images.size()) - 1; i >= 0; --i)
        if (images[i].surface_index == support)
            images.erase(images.begin() + i);

    MINI_CHECK(box.is_valid());

    const brep_face_boundary::Result boundary = brep_face_boundary::extract(box, 0);

    MINI_CHECK(!boundary.complete);
    MINI_CHECK(boundary.failure == "Boundary use has no pcurve on its support");
    MINI_CHECK(
        brep_classify::face_uv(
            box,
            0,
            Point(.5, .5, 0),
            1e-7
        ) == brep_classify::State::Unknown
    );
}

MINI_TEST("BRep Native Classification", "Face Boundary Retains Internal Uses And Checks Vertex Chain") {
    BRep box = BRep::create_box(2, 2, 2);
    BRepWire& wire = box.m_wires[box.m_faces[0].wires[0].index];
    wire.edges.push_back({wire.edges[0].index, BRepOrientation::Internal});
    const brep_face_boundary::Result boundary = brep_face_boundary::extract(box, 0);

    MINI_CHECK(boundary.complete);
    MINI_CHECK(boundary.wires[0].uses.size() == 5);
    MINI_CHECK(boundary.wires[0].uses.back().edge.orientation == BRepOrientation::Internal);
    MINI_CHECK(
        brep_classify::face_uv(
            box,
            0,
            Point(.5, .5, 0),
            1e-7
        ) == brep_classify::State::Inside
    );

    wire.edges.erase(wire.edges.begin());

    MINI_CHECK(!brep_face_boundary::extract(box, 0).complete);
    MINI_CHECK(!box.is_valid());
}

MINI_TEST("BRep Native Classification", "Face Boundary Detects Ambiguous Support Association") {
    BRep box = BRep::create_box(2, 2, 2);
    const BRepRef use = box.wire_edges(box.m_faces[0].wires[0]).front();
    std::vector<BRepCurveOnSurface>& images = box.m_edges[use.index].pcurves;
    const int support = box.m_faces[0].surface_index;
    const int selected = box.pcurve_index(use.index, 0, use.orientation);
    images.push_back({support, selected, -1});

    MINI_CHECK(brep_face_boundary::extract(box, 0).complete);

    const int other = (selected + 1) % static_cast<int>(box.m_curves_2d.size());
    images.push_back({support, other, -1});

    MINI_CHECK(box.is_valid());

    const brep_face_boundary::Result boundary = brep_face_boundary::extract(box, 0);

    MINI_CHECK(!boundary.complete);
    MINI_CHECK(boundary.failure == "Boundary has ambiguous pcurve associations on one support");
    MINI_CHECK(
        brep_classify::face_uv(
            box,
            0,
            Point(.5, .5, 0),
            1e-7
        ) == brep_classify::State::Unknown
    );
}

namespace {

/// The disk of radius one with a hole of radius `inner`, or whole at zero.
BRep prepared_domain_annulus(double inner) {
    BRep shape;
    NurbsSurface surface = NurbsSurface::create(
        false,
        false,
        1,
        1,
        2,
        2,
        {Point(-2, -2, 0), Point(-2, 2, 0), Point(2, -2, 0), Point(2, 2, 0)}
    );

    MINI_CHECK(surface.set_domain(0, -2, 2));
    MINI_CHECK(surface.set_domain(1, -2, 2));

    const int support = shape.add_surface(surface);
    std::vector<BRepRef> wires;

    for (double radius : {1.0, inner}) {
        if (radius <= 0)
            continue;

        const NurbsCurve circle = Primitives::circle(
            0,
            0,
            0,
            radius
        );
        const int vertex = shape.add_vertex(circle.point_at_start());
        const int edge = shape.add_edge(shape.add_curve_3d(circle), vertex, vertex);
        shape.add_pcurve(edge, support, shape.add_curve_2d(circle));
        const int wire = shape.add_wire({{edge, BRepOrientation::Forward}});
        wires.push_back({wire, BRepOrientation::Forward});
    }

    shape.add_face(support, wires);

    MINI_CHECK(shape.is_valid());

    return shape;
}
}

MINI_TEST("BRep Native Classification", "Prepared Actual Circle Distinguishes Chord Sagitta") {
    const BRep disk = prepared_domain_annulus(0);
    const brep_face_boundary::Result boundary = brep_face_boundary::extract(disk, 0);
    const NurbsCurve& circle = disk.m_curves_2d.front().nurbs();
    const Point a = circle.point_at(0);
    const Point b = circle.point_at(1.0 / 32);
    const Point arc = circle.point_at(1.0 / 64);
    const Point chord((a[0] + b[0]) * .5, (a[1] + b[1]) * .5, 0);
    const Point query((arc[0] + chord[0]) * .5, (arc[1] + chord[1]) * .5, 0);
    const double radius = std::hypot(query[0], query[1]);

    MINI_CHECK(radius < 1);
    MINI_CHECK(1 - radius < .001);

    const Vector normal(a[0] + b[0], a[1] + b[1], 0);

    MINI_CHECK(
        query[0] * normal[0] + query[1] * normal[1] > chord[0] * normal[0] + chord[1] * normal[1]
    );
    MINI_CHECK(brep_classify::face_uv(boundary, query, .001) == brep_classify::State::Boundary);
    MINI_CHECK(
        brep_classify::face_uv(
            disk,
            0,
            query,
            .001
        ) == brep_classify::face_uv(boundary, query, .001)
    );
}

MINI_TEST("BRep Native Classification", "Prepared Annulus Keeps Holes Raw Domains And Reversal") {
    BRep annulus = prepared_domain_annulus(.5);

    for (Curve2d& pc_ : annulus.m_curves_2d) {
        NurbsCurve pc = pc_.nurbs();

        MINI_CHECK(pc.set_domain(-7, 13));

        pc_ = pc;
    }

    for (bool reversed : {false, true}) {
        for (BRepRef& wire : annulus.m_faces[0].wires) {
            if (reversed)
                wire.orientation = BRepOrientation::Reversed;
            else
                wire.orientation = BRepOrientation::Forward;
        }

        const brep_face_boundary::Result boundary = brep_face_boundary::extract(annulus, 0);
        const std::array<Point, 4> probes =
            {Point(0, 0, 0), Point(.75, 0, 0), Point(1.5, 0, 0), Point(1, 0, 0)};
        const std::array<brep_classify::State, 4> expected = {
            brep_classify::State::Outside,
            brep_classify::State::Inside,
            brep_classify::State::Outside,
            brep_classify::State::Boundary
        };

        for (size_t i = 0; i < probes.size(); ++i) {
            MINI_CHECK(brep_classify::face_uv(boundary, probes[i], 1e-5) == expected[i]);
            MINI_CHECK(
                brep_classify::face_uv(
                    annulus,
                    0,
                    probes[i],
                    1e-5
                ) == expected[i]
            );
        }
    }

    const BRep narrow = prepared_domain_annulus(1 - 6e-5);
    const brep_face_boundary::Result boundary = brep_face_boundary::extract(narrow, 0);

    MINI_CHECK(
        brep_classify::face_uv(boundary, Point(1 - 3e-5, 0, 0), 1e-5) ==
            brep_classify::State::Inside
    );
}

MINI_TEST("BRep Native Classification", "Parity Ray Stays Clear Of Corner Gaps") {
    const double corner = 0.75;
    const double last_bits = std::nextafter(corner, 1.0);
    const NurbsCurve first = NurbsCurve::create(false, 1, {Point(1, 0, 0), Point(1, corner, 0)});
    const NurbsCurve second = NurbsCurve::create(
        false,
        1,
        {Point(1, last_bits, 0), Point(1, 2, 0)}
    );
    const double height = brep_classify::clear_ray_height({&first, &second}, corner, 1e-10);

    MINI_CHECK(height != corner);
    MINI_CHECK(std::abs(height - corner) < 1e-10);
    MINI_CHECK(brep_classify::clear_ray_height({&first, &second}, 0.5, 1e-10) == 0.5);
}

MINI_TEST("BRep Native Classification", "Parity Ray Crosses The Gap Between Pcurves") {
    BRep shape;
    NurbsSurface surface = NurbsSurface::create(
        false,
        false,
        1,
        1,
        2,
        2,
        {Point(-2, -2, 0), Point(-2, 2, 0), Point(2, -2, 0), Point(2, 2, 0)}
    );

    MINI_CHECK(surface.set_domain(0, -2, 2));
    MINI_CHECK(surface.set_domain(1, -2, 2));

    const int support = shape.add_surface(surface);
    const std::vector<Point> corners =
        {Point(1, -1, 0), Point(1, 1, 0), Point(-1, 1, 0), Point(-1, 0, 0), Point(-1, -1, 0)};

    for (const Point& corner : corners)
        shape.add_vertex(corner);

    std::vector<BRepRef> edges;

    for (int i = 0; i < 5; ++i) {
        const Point& a = corners[i];
        const Point& b = corners[(i + 1) % 5];
        const int edge = shape.add_edge(
            shape.add_curve_3d(NurbsCurve::create(false, 1, {a, b})),
            i,
            (i + 1) % 5
        );
        Point start = a;

        if (i == 3)
            start[1] += 7e-12;

        shape.add_pcurve(
            edge,
            support,
            shape.add_curve_2d(NurbsCurve::create(false, 1, {start, b}))
        );
        edges.push_back({edge, BRepOrientation::Forward});
    }

    shape.add_face(support, {{shape.add_wire(edges), BRepOrientation::Forward}});
    const brep_face_boundary::Result boundary = brep_face_boundary::extract(shape, 0);

    MINI_CHECK(
        brep_classify::face_uv(boundary, Point(-1.5, 0, 0), 1e-12) == brep_classify::State::Outside
    );
    MINI_CHECK(
        brep_classify::face_uv(boundary, Point(0, 0, 0), 1e-12) == brep_classify::State::Inside
    );
    MINI_CHECK(
        brep_classify::face_uv(
            shape,
            0,
            Point(-1.5, 0, 0),
            1e-12
        ) == brep_classify::State::Outside
    );
}

/// A notch narrower than the even samples of its edge lies outside the face.
MINI_TEST("BRep Native Classification", "A Turn Within Knot Spans Between Two Even Samples") {
    BRep shape;
    NurbsSurface surface = NurbsSurface::create(
        false,
        false,
        1,
        1,
        2,
        2,
        {Point(-2, -12, 0), Point(-2, 2, 0), Point(2, -12, 0), Point(2, 2, 0)}
    );

    MINI_CHECK(surface.set_domain(0, -2, 2));
    MINI_CHECK(surface.set_domain(1, -12, 2));

    const int support = shape.add_surface(surface);
    const std::vector<Point> cvs = {
        Point(1, 1, 0),
        Point(0.8, 1, 0),
        Point(0.6, 1, 0),
        Point(0.52, 1, 0),
        Point(0.5, -5, 0),
        Point(0.48, 1, 0),
        Point(0.3, 1, 0),
        Point(0, 1, 0)
    };
    const std::vector<double> knots = {0, 0, 1, 1.0005, 1.001, 1.0015, 1.002, 2, 2};
    NurbsCurve top(
        3,
        false,
        3,
        8
    );

    for (int i = 0; i < 8; ++i)
        top.set_cv(i, cvs[i]);

    for (int i = 0; i < 9; ++i)
        top.set_nurbsknot(i, knots[i]);

    const std::vector<Point> corners =
        {Point(0, -10, 0), Point(1, -10, 0), Point(1, 1, 0), Point(0, 1, 0)};

    for (const Point& corner : corners)
        shape.add_vertex(corner);

    std::vector<BRepRef> edges;

    for (int i = 0; i < 4; ++i) {
        NurbsCurve curve;

        if (i == 2)
            curve = top;
        else
            curve = NurbsCurve::create(false, 1, {corners[i], corners[(i + 1) % 4]});

        const int edge = shape.add_edge(shape.add_curve_3d(curve), i, (i + 1) % 4);
        shape.add_pcurve(edge, support, shape.add_curve_2d(curve));
        edges.push_back({edge, BRepOrientation::Forward});
    }

    shape.add_face(support, {{shape.add_wire(edges), BRepOrientation::Forward}});
    const brep_classify::Solid prepared(shape, 1e-7, true);

    MINI_CHECK(
        brep_classify::face_uv(
            shape,
            0,
            Point(0.5, -2, 0),
            1e-7
        ) == brep_classify::State::Outside
    );

    for (const Point& uv : {Point(0.5, -2, 0), Point(0.5, -8, 0), Point(0.25, -2, 0)})
        MINI_CHECK(
            brep_classify::face_uv(
                prepared,
                0,
                uv,
                1e-7
            ) ==
                brep_classify::face_uv(
                    shape,
                    0,
                    uv,
                    1e-7
                )
        );
}

/// A point met at one parameter and again a turn on is one crossing.
MINI_TEST("BRep Native Classification", "A Ray Meets A Surface Once Where Its Domain Runs More Than A Turn") {
    BRep shape;
    const Surface cylinder = Surface::revolution(
        Point(0, 0, 0),
        Vector(0, 0, 1),
        Curve(NurbsCurve::create(false, 1, {Point(1, 0, 0), Point(1, 0, 1)})),
        0.0,
        Tolerance::TWO_PI + 1.0
    );
    const int support = shape.add_surface(cylinder);
    const std::vector<Point> uv =
        {Point(0.2, 0.2, 0), Point(0.8, 0.2, 0), Point(0.8, 0.8, 0), Point(0.2, 0.8, 0)};

    for (const Point& q : uv)
        shape.add_vertex(cylinder.point_at(q[0], q[1]));

    std::vector<BRepRef> edges;

    for (int i = 0; i < 4; ++i) {
        const Point& a = uv[i];
        const Point& b = uv[(i + 1) % 4];
        const int edge = shape.add_edge(
            shape.add_curve_3d(
                NurbsCurve::create(
                    false,
                    1,
                    {cylinder.point_at(a[0], a[1]), cylinder.point_at(b[0], b[1])}
                )
            ),
            i,
            (i + 1) % 4
        );
        shape.add_pcurve(edge, support, shape.add_curve_2d(NurbsCurve::create(false, 1, {a, b})));
        edges.push_back({edge, BRepOrientation::Forward});
    }

    shape.add_face(support, {{shape.add_wire(edges), BRepOrientation::Forward}});
    const brep_classify::Solid prepared(shape, 1e-7, true);
    const Point at = cylinder.point_at(0.5, 0.5);
    const brep_classify::RayResult r = brep_classify::ray(
        prepared,
        Point(2.0 * at[0], 2.0 * at[1], 0.5),
        Vector(-at[0], -at[1], 0.0),
        1e-7
    );

    MINI_CHECK(r.complete);

    int crossings = 0;

    for (const brep_classify::RayHit& hit : r.hits)
        if (hit.face == 0)
            ++crossings;

    MINI_CHECK(crossings == 1);
}

MINI_TEST("BRep Native Classification", "Prepared Solid Answers As The Model") {
    const std::vector<BRep> shapes = {
        BRep::create_box(2, 2, 2),
        BRep::create_sphere(1.0),
        BRep::create_torus(1.0, 0.25),
        BRep::create_block_with_hole(
            2,
            2,
            1,
            0.3
        )
            .transformed(Xform::rotation(Vector(1, 2, 3), 0.7))
    };
    const std::vector<Point> queries = {
        {0, 0, 0},
        {0.9, 0.1, 0.2},
        {1, 0, 0},
        {1, 1, 0},
        {0.31, -0.47, 0.13},
        {3, 0.2, -0.1},
        {1.25, 0, 0}
    };

    for (const BRep& shape : shapes) {
        const brep_classify::Solid solid(shape);
        const brep_classify::Solid asked(shape, false);

        MINI_CHECK(solid.valid);
        MINI_CHECK(solid.solid);
        MINI_CHECK(static_cast<int>(solid.faces.size()) == shape.face_count());
        MINI_CHECK(asked.valid);
        MINI_CHECK(asked.solid);
        MINI_CHECK(!asked.faces[0].boundary.owner);
        MINI_CHECK(solid.faces[0].boundary.complete);

        for (const Point& query : queries) {
            MINI_CHECK(
                brep_classify::point(solid, query, 1e-7) == brep_classify::point(shape, query, 1e-7)
            );

            const brep_classify::RayResult prepared = brep_classify::ray(
                solid,
                query,
                Vector(0.319, -0.271, 1.0),
                1e-7
            );
            const brep_classify::RayResult direct = brep_classify::ray(
                shape,
                query,
                Vector(0.319, -0.271, 1.0),
                1e-7
            );

            MINI_CHECK(prepared.complete == direct.complete);
            MINI_CHECK(prepared.hits.size() == direct.hits.size());

            for (size_t i = 0; i < prepared.hits.size() && i < direct.hits.size(); ++i) {
                MINI_CHECK(prepared.hits[i].face == direct.hits[i].face);
                MINI_CHECK(prepared.hits[i].distance == direct.hits[i].distance);
                MINI_CHECK(prepared.hits[i].crossing == direct.hits[i].crossing);
                MINI_CHECK(prepared.hits[i].trim == direct.hits[i].trim);
            }
        }

        for (int face = 0; face < shape.face_count(); ++face) {
            const NurbsSurface& surface = shape.m_surfaces[shape.m_faces[face].surface_index]
                .nurbs();

            for (double s : {-0.1, 0.0, 0.3, 0.5, 1.0})
                for (double t : {0.25, 0.5, 1.2}) {
                    const Point uv(
                        std::lerp(surface.domain(0).first, surface.domain(0).second, s),
                        std::lerp(surface.domain(1).first, surface.domain(1).second, t),
                        0
                    );

                    MINI_CHECK(
                        brep_classify::face_uv(
                            solid,
                            face,
                            uv,
                            1e-7
                        ) ==
                            brep_classify::face_uv(
                                shape,
                                face,
                                uv,
                                1e-7
                            )
                    );
                    MINI_CHECK(
                        brep_classify::face_uv(
                            asked,
                            face,
                            uv,
                            1e-7
                        ) ==
                            brep_classify::face_uv(
                                shape,
                                face,
                                uv,
                                1e-7
                            )
                    );
                }
        }
    }

    BRep open = shapes[0];
    open.m_shells[0].faces.pop_back();
    const brep_classify::Solid sheet(open);

    MINI_CHECK(sheet.valid);
    MINI_CHECK(!sheet.solid);
    MINI_CHECK(
        brep_classify::ray(
            sheet,
            {0, 0, 0},
            Vector(1, 0, 0),
            1e-7
        )
            .hits.size() == 1
    );

    BRep broken = shapes[0];
    edit(broken.m_curves_2d[0])->m_cv[0] = std::numeric_limits<double>::quiet_NaN();
    const brep_classify::Solid invalid(broken);
    int rejected = 0;

    for (int query = 0; query < 4; ++query)
        try {
            if (query == 0)
                static_cast<void>(brep_classify::point(sheet, {0, 0, 0}, 1e-7));

            if (query == 1)
                static_cast<void>(brep_classify::point(invalid, {0, 0, 0}, 1e-7));

            if (query == 2)
                static_cast<void>(brep_classify::ray(
                    invalid,
                    {0, 0, 0},
                    Vector(1, 0, 0),
                    1e-7
                ));

            if (query == 3)
                static_cast<void>(brep_classify::face_uv(
                    invalid,
                    0,
                    {0.5, 0.5, 0},
                    1e-7
                ));
        } catch (const std::invalid_argument&) {
            ++rejected;
        }

    MINI_CHECK(!invalid.valid);
    MINI_CHECK(rejected == 4);
}

/// A face lying in a face of the other solid is decided by itself, not its neighbours.
MINI_TEST("BRep Native Classification", "One Witness Decides Faces Joined Off The Other Solid") {
    const BRep outer = BRep::create_box(4, 4, 4);
    const BRep inner = BRep::create_sphere(1.0).transformed(Xform::translation(0.3, -0.2, 0.1));
    const double ball = 4.0 * Tolerance::PI / 3.0;

    MINI_CHECK(std::abs(outer.boolean_union(inner).volume_exact() - 64.0) < 1e-6);
    MINI_CHECK(std::abs(outer.boolean_intersection(inner).volume_exact() - ball) < 1e-6);

    const BRep hollow = outer.boolean_difference(inner);

    MINI_CHECK(hollow.face_count() == 7);
    MINI_CHECK(hollow.shell_count() == 2);
    MINI_CHECK(std::abs(hollow.volume_exact() - (64.0 - ball)) < 1e-6);
    MINI_CHECK(inner.boolean_difference(outer).face_count() == 0);

    const BRep stacked = BRep::create_box(2, 2, 2).transformed(Xform::translation(0, 0, 3));
    const BRep tower = outer.boolean_union(stacked);

    MINI_CHECK(tower.is_solid());
    MINI_CHECK(std::abs(tower.volume_exact() - 72.0) < 1e-6);
    MINI_CHECK(outer.boolean_intersection(stacked).face_count() == 0);

    const BRep sunk = BRep::create_box(2, 2, 2).transformed(Xform::translation(0, 0, 1));

    MINI_CHECK(std::abs(outer.boolean_union(sunk).volume_exact() - 64.0) < 1e-6);
    MINI_CHECK(std::abs(outer.boolean_difference(sunk).volume_exact() - 56.0) < 1e-6);
}

MINI_TEST("BRep Native Classification", "Faces Left Active Answer As Their Shell Alone") {
    const BRep hollow = BRep::create_box(4, 4, 4).boolean_difference(
        BRep::create_sphere(1.0).transformed(Xform::translation(0.3, -0.2, 0.1))
    );

    MINI_CHECK(hollow.shell_count() == 2);

    brep_classify::Solid solid(hollow);
    const std::vector<Point> queries = {
        {0.3, -0.2, 0.1},
        {1.3, -0.2, 0.1},
        {1.8, 0, 0},
        {2, 0.5, 0.5},
        {5, 0, 0},
        {0.3, 0.8, 0.1 + 1e-8}
    };
    int centre = 0;
    int beside = 0;

    for (int shell = 0; shell < 2; ++shell) {
        BRep alone = hollow;
        alone.m_solids.clear();
        alone.add_solid({{shell, BRepOrientation::Forward}});

        for (brep_classify::Face& face : solid.faces)
            face.active = false;

        for (const BRepRef& face : hollow.m_shells[shell].faces)
            solid.faces[face.index].active = true;

        for (const Point& query : queries)
            MINI_CHECK(
                brep_classify::point(solid, query, 1e-7) == brep_classify::point(alone, query, 1e-7)
            );

        centre += brep_classify::point(solid, queries[0], 1e-7) == brep_classify::State::Inside;
        beside += brep_classify::point(solid, queries[2], 1e-7) == brep_classify::State::Inside;
    }

    MINI_CHECK(centre == 2);
    MINI_CHECK(beside == 1);
}

namespace {

/// Boehm's insertion of one knot on copies of the arrays.
void insert_once(NurbsCurve& curve, double value) {
    const int p = curve.degree();
    const int stride = curve.m_cv_stride;
    const int span_index = nurbsknot::find_span(
        curve.order(),
        curve.cv_count(),
        curve.m_nurbsknot,
        value
    );
    const int k = span_index + p;
    std::vector<double> full = curve.m_nurbsknot;
    full.insert(full.begin(), full.front());
    full.push_back(full.back());
    std::vector<double> cv(curve.m_cv.begin(), curve.m_cv.begin() + (k - p + 1) * stride);

    for (int i = k - p + 1; i <= k; ++i) {
        const double span = full[i + p] - full[i];
        double alpha;

        if (span != 0.0)
            alpha = (value - full[i]) / span;
        else
            alpha = 0.0;

        for (int d = 0; d < stride; ++d) {
            const double before = curve.m_cv[(i - 1) * stride + d];
            const double here = curve.m_cv[i * stride + d];
            double mixed = (1.0 - alpha) * before + alpha * here;

            if (std::isfinite(here) && here != 0.0 && before == here)
                mixed = here;

            cv.push_back(mixed);
        }
    }

    cv.insert(cv.end(), curve.m_cv.begin() + k * stride, curve.m_cv.end());
    curve.m_cv = cv;
    curve.m_cv_count++;
    curve.m_nurbsknot.insert(curve.m_nurbsknot.begin() + k, value);
}

}

/// The curve's own insertion gives the bits of the one written out on copies.
MINI_TEST("BRep Native Classification", "Knot Inserted In Place As With Fresh Arrays") {
    NurbsCurve plain = NurbsCurve::create(
        false,
        3,
        {{0, 0, 0}, {1, 2, 0.5}, {2, -1, 1}, {4, 0.5, 0}, {5, 3, 2}, {7, 1, 1}, {8, 0, 3}}
    );
    NurbsCurve weighted = Primitives::circle(
        0.3,
        -0.2,
        0.1,
        1.7
    );

    for (const NurbsCurve* source : {&plain, &weighted})
        for (double share : {0.137, 0.41, 0.86})
            for (int times = 1; times <= source->degree(); ++times) {
                const double value = std::lerp(source->domain_start(), source->domain_end(), share);
                NurbsCurve inserted = *source;

                MINI_CHECK(inserted.insert_nurbsknot(value, times));

                NurbsCurve expected = *source;

                for (int pass = 0; pass < times; ++pass)
                    insert_once(expected, value);

                MINI_CHECK(inserted.cv_count() == source->cv_count() + times);
                MINI_CHECK(inserted.is_valid());
                MINI_CHECK(inserted.m_cv == expected.m_cv);
                MINI_CHECK(inserted.m_nurbsknot == expected.m_nurbsknot);
                MINI_CHECK(inserted.insert_nurbsknot(value, times));
                MINI_CHECK(inserted.m_cv == expected.m_cv);
            }
}

MINI_TEST("BRep Native Classification", "Duplicate NURBS Supports Share One Canonical Slot") {
    BRep cut =
        BRep::create_sphere(2.0).boolean_intersection(BRep::create_box(2.4, 2.4, 2.4)).as_nurbs();
    const int base_srf = cut.m_faces[0].surface_index;
    int duplicated = 0;

    for (int i = 1; i < cut.face_count(); ++i)
        if (cut.m_faces[i].surface_index == base_srf) {
            const int dup = cut.add_surface(cut.m_surfaces[base_srf]);

            for (BRepEdge& e : cut.m_edges)
                for (size_t k = 0, n = e.pcurves.size(); k < n; ++k)
                    if (e.pcurves[k].surface_index == base_srf)
                        e.pcurves.push_back({
                            dup,
                            e.pcurves[k].curve_2d_index,
                            e.pcurves[k].curve_2d_index_2,
                            e.pcurves[k].range,
                            e.pcurves[k].range_2
                        });

            cut.m_faces[i].surface_index = dup;

            MINI_CHECK(brep_classify::Solid(cut, 1e-7, true).canonical_support[dup] == base_srf);

            ++duplicated;
        }

    MINI_CHECK(duplicated > 0);

    const brep_classify::Solid solid(cut, 1e-7, true);

    MINI_CHECK(brep_classify::point(solid, {0.1, -0.1, 0.2}, 1e-7) == brep_classify::State::Inside);
    MINI_CHECK(brep_classify::point(solid, {3.0, 0.0, 0.0}, 1e-7) == brep_classify::State::Outside);
}

namespace {

/// Own 2D line segment from p to q in owned and append its samples to loop and arcs.
void append_crescent_cap(
    const Point& p,
    const Point& q,
    std::vector<std::shared_ptr<Curve>>& owned,
    std::vector<xyz>& loop,
    std::vector<bop::Region::Arc>& arcs
) {
    const std::array<double, 2> zero_turn{0.0, 0.0};
    owned.push_back(std::make_shared<Curve>(Curve2d::line(
        p[0],
        p[1],
        q[0],
        q[1]
    )));
    const Curve& cap = *owned.back();
    bop::sample(
        cap,
        cap.domain().first,
        cap.domain().second,
        zero_turn,
        loop,
        arcs
    );
}

/// Own circular 2D arc in owned and append its samples from t0 to t1 onto loop and arcs.
void append_crescent_arc(
    const Point& origin,
    double r,
    double t0,
    double t1,
    std::vector<std::shared_ptr<Curve>>& owned,
    std::vector<xyz>& loop,
    std::vector<bop::Region::Arc>& arcs
) {
    const std::array<double, 2> zero_turn{0.0, 0.0};
    const double lo = std::min(t0, t1);
    const double hi = std::max(t0, t1);
    owned.push_back(std::make_shared<Curve>(Curve::circle(
        origin,
        Vector(1.0, 0.0, 0.0),
        Vector(0.0, 1.0, 0.0),
        r,
        lo,
        hi
    )));
    bop::sample(
        *owned.back(),
        t0,
        t1,
        zero_turn,
        loop,
        arcs
    );
}

/// Build a crescent UV region whose underlying 2D curves are kept alive in owned.
bop::Region build_shifted_crescent_region(
    double r,
    double delta,
    double angle,
    std::vector<std::shared_ptr<Curve>>& owned
) {
    const double t_lo = angle + 0.6 * Tolerance::PI;
    const double t_hi = angle + 1.4 * Tolerance::PI;
    const Point c0(0.0, 0.0, 0.0);
    const Point c1(delta * std::cos(angle), delta * std::sin(angle), 0.0);
    std::vector<xyz> loop;
    std::vector<bop::Region::Arc> arcs;

    append_crescent_arc(
        c0,
        r,
        t_lo,
        t_hi,
        owned,
        loop,
        arcs
    );
    const Curve& outer = *owned[0];
    const Point q_hi(c1[0] + r * std::cos(t_hi), c1[1] + r * std::sin(t_hi), 0.0);
    const Point q_lo(c1[0] + r * std::cos(t_lo), c1[1] + r * std::sin(t_lo), 0.0);
    append_crescent_cap(
        outer.point_at(t_hi),
        q_hi,
        owned,
        loop,
        arcs
    );
    append_crescent_arc(
        c1,
        r,
        t_hi,
        t_lo,
        owned,
        loop,
        arcs
    );
    append_crescent_cap(
        q_lo,
        outer.point_at(t_lo),
        owned,
        loop,
        arcs
    );
    if (bop::met(loop.back(), loop.front()))
        loop.pop_back();

    bop::Region region;
    region.eps = 1e-7;
    region.add_loop(std::move(loop), -1, std::move(arcs));
    return region;
}

}

MINI_TEST("BRep Native Classification", "Pole Of Inaccessibility Finds Crescent Interior") {
    const double r = 10.0;
    const double delta = 1e-5;
    for (double angle : {0.0, 0.5, Tolerance::HALF_PI, 2.3, 3.9, 5.4}) {
        std::vector<std::shared_ptr<Curve>> owned;
        const bop::Region region = build_shifted_crescent_region(
            r,
            delta,
            angle,
            owned
        );
        Point pole;
        std::vector<Point> spread;

        MINI_CHECK(region.interior(pole));
        MINI_CHECK(region.state(pole) == 1);

        const double dist_outer = std::abs(std::hypot(pole[0], pole[1]) - r);
        const double dx = pole[0] - delta * std::cos(angle);
        const double dy = pole[1] - delta * std::sin(angle);
        const double dist_inner = std::abs(std::hypot(dx, dy) - r);

        MINI_CHECK(std::min(dist_outer, dist_inner) >= 2.5e-6);
        MINI_CHECK(region.interior(pole, &spread));
        MINI_CHECK(!spread.empty());

        for (const Point& sample_pt : spread)
            MINI_CHECK(region.state(sample_pt) == 1);
    }

    bop::Region pocket;
    pocket.eps = 1e-7;
    pocket.add_loop({
        xyz{0.0, 0.0, 0.0},
        xyz{10.0, 0.0, 0.0},
        xyz{10.0, 4e-7, 0.0},
        xyz{1e-3, 4e-7, 0.0},
        xyz{1e-3, 1e-3, 0.0},
        xyz{0.0, 1e-3, 0.0}
    });
    Point pocket_pole;

    MINI_CHECK(pocket.interior(pocket_pole));
    MINI_CHECK(pocket.state(pocket_pole) == 1);
    MINI_CHECK(pocket_pole[0] > 2e-4 && pocket_pole[0] < 8e-4);
    MINI_CHECK(pocket_pole[1] > 2e-4 && pocket_pole[1] < 8e-4);
}

MINI_TEST("BRep Native Classification", "Loose Seam Edge Stays On Boundary Across Poses") {
    const std::array<Xform, 3> poses = {
        Xform::identity(),
        Xform::translation(12.5, -7.25, 4.0) * Xform::rotation(Vector(1.0, 2.0, 3.0), 0.65),
        Xform::translation(-45.0, 19.0, 83.0) * Xform::rotation_z(1.1)
    };

    for (const Xform& pose : poses) {
        BRep cube = BRep::create_box(2.0, 2.0, 2.0).as_nurbs();
        for (int fi = 0; fi < cube.face_count(); ++fi) {
            NurbsSurface ns = cube.m_surfaces[cube.m_faces[fi].surface_index].nurbs();
            if (std::abs(ns.point_at(0.5, 0.5)[2] - 1.0) < 1e-9) {
                ns.transform(Xform::translation(0.0, 0.0, 5e-5));
                cube.m_surfaces[cube.m_faces[fi].surface_index] = Surface(ns);
                cube.m_faces[fi].tolerance = 1e-4;
            }
        }
        for (BRepEdge& edge : cube.m_edges)
            edge.tolerance = 1e-4;
        for (BRepVertex& vertex : cube.m_vertices)
            vertex.tolerance = 1e-4;

        cube.transform(pose);

        const brep_classify::Solid native_solid(cube, 1e-7, true);
        const brep_classify::Solid cert_solid(cube, false);
        const Point on_edge = Point(1.0, 0.2, 1.0 + 1e-7).transformed(pose);
        const Point deep_in = Point(0.2, -0.3, 0.5).transformed(pose);
        const Point deep_out = Point(0.2, -0.3, 1.5).transformed(pose);

        MINI_CHECK(
            brep_classify::point(native_solid, on_edge, 2e-7) == brep_classify::State::Boundary
        );
        MINI_CHECK(
            brep_classify::point(cert_solid, on_edge, 2e-7) == brep_classify::State::Boundary
        );
        MINI_CHECK(
            brep_classify::point(native_solid, deep_in, 2e-7) == brep_classify::State::Inside
        );
        MINI_CHECK(
            brep_classify::point(native_solid, deep_out, 2e-7) == brep_classify::State::Outside
        );
    }
}

MINI_TEST("BRep Native Classification", "Cotangent Sliver Shells Separate Under Xor Across Poses") {
    const std::array<Xform, 3> poses = {
        Xform::identity(),
        Xform::translation(7.0, -3.5, 2.25) * Xform::rotation(Vector(1.0, -1.0, 2.0), 0.42),
        Xform::translation(-15.0, 9.0, -6.0) * Xform::rotation_x(0.85)
    };

    for (const Xform& pose : poses) {
        const BRep a = BRep::create_cylinder(2.0, 4.0).transformed(pose);
        const Vector shift = pose.transform_vector(Vector(1e-5, 0.0, 0.0));
        const BRep b = a.transformed(Xform::translation(shift[0], shift[1], shift[2]));

        bop::Report rep_ab;
        const BRep ab = bop::apply(
            a,
            b,
            bop::Operation::Difference,
            1e-7,
            &rep_ab
        );
        bop::Report rep_xor;
        const BRep xr = bop::apply(
            a,
            b,
            bop::Operation::Xor,
            1e-7,
            &rep_xor
        );

        MINI_CHECK(rep_ab.failure.empty());
        MINI_CHECK(rep_xor.failure.empty());
        MINI_CHECK(rep_xor.solid);
        MINI_CHECK(brep_check::check(xr).valid());
        MINI_CHECK(xr.m_solids.size() == 2);

        const double vol_ab = brep_check::solid_volume(ab);
        const double vol_xr = brep_check::solid_volume(xr);

        MINI_CHECK(vol_ab > 0.0);
        MINI_CHECK(std::abs(vol_xr - 2.0 * vol_ab) <= 1e-3 * vol_xr);
    }
}

MINI_TEST("BRep Native Classification", "Duplicate Elementary Supports Share One Canonical Slot") {
    const std::array<Xform, 3> poses = {
        Xform::identity(),
        Xform::rotation_z(30, true) * Xform::translation(5, -3, 2),
        Xform::rotation_x(5, true) * Xform::translation(-100, 20, 7)
    };

    for (const Xform& pose : poses) {
        BRep cut = bop::apply(
            BRep::create_sphere(2.0),
            BRep::create_box(2.4, 2.4, 2.4),
            bop::Operation::Intersection
        );
        cut.transform(pose);
        const int base_srf = cut.m_faces[0].surface_index;
        int duplicated = 0;

        MINI_CHECK(cut.m_surfaces[base_srf].kind() == Surface::Kind::Sphere);

        for (int i = 1; i < cut.face_count(); ++i)
            if (cut.m_faces[i].surface_index == base_srf) {
                const int dup = cut.add_surface(cut.m_surfaces[base_srf]);

                for (BRepEdge& e : cut.m_edges)
                    for (size_t k = 0, n = e.pcurves.size(); k < n; ++k)
                        if (e.pcurves[k].surface_index == base_srf)
                            e.pcurves.push_back({
                                dup,
                                e.pcurves[k].curve_2d_index,
                                e.pcurves[k].curve_2d_index_2,
                                e.pcurves[k].range,
                                e.pcurves[k].range_2
                            });

                cut.m_faces[i].surface_index = dup;

                MINI_CHECK(
                    brep_classify::Solid(cut, 1e-7, true).canonical_support[dup] == base_srf
                );

                ++duplicated;
            }

        MINI_CHECK(duplicated > 0);

        const brep_classify::Solid solid(cut, 1e-7, true);
        const Point inside = pose.transform_point(Point(0.1, -0.1, 0.2));
        const Point outside = pose.transform_point(Point(3.0, 0.0, 0.0));

        MINI_CHECK(brep_classify::point(solid, inside, 1e-7) == brep_classify::State::Inside);
        MINI_CHECK(brep_classify::point(solid, outside, 1e-7) == brep_classify::State::Outside);
    }
}

MINI_TEST("BRep Native Classification", "Queries Beside Conic Edges Keep Their States") {
    const std::array<Xform, 3> poses = {
        Xform::identity(),
        Xform::rotation_y(30, true) * Xform::translation(7, -3, 2),
        Xform::rotation_z(-20, true) * Xform::rotation_x(45, true) * Xform::translation(-50, 9, 1)
    };

    for (const Xform& pose : poses) {
        BRep plate = bop::apply(
            BRep::create_box(10, 10, 2),
            BRep::create_cylinder(2, 6).transformed(Xform::translation(0, 0, -3)),
            bop::Operation::Difference
        );
        plate.transform(pose);
        const brep_classify::Solid solid(plate, 1e-7, true);
        const Point on_rim = pose.transform_point(Point(2, 0, 1));
        const Point beside_rim = pose.transform_point(Point(2 + 0.5e-7, 0, 1));
        const Point off_rim = pose.transform_point(Point(2 + 1e-3, 0, 1 + 1e-3));
        const Point in_hole = pose.transform_point(Point(1.5, 0.2, 0));
        const Point in_plate = pose.transform_point(Point(3.5, 0.2, 0));

        MINI_CHECK(brep_classify::point(solid, on_rim, 1e-7) == brep_classify::State::Boundary);
        MINI_CHECK(brep_classify::point(solid, beside_rim, 1e-7) == brep_classify::State::Boundary);
        MINI_CHECK(brep_classify::point(solid, off_rim, 1e-7) == brep_classify::State::Outside);
        MINI_CHECK(brep_classify::point(solid, in_hole, 1e-7) == brep_classify::State::Outside);
        MINI_CHECK(brep_classify::point(solid, in_plate, 1e-7) == brep_classify::State::Inside);
    }
}

/// Split an edge at its middle into two edges that share its curves over half ranges.
static void halve_edge(BRep& b, int index) {
    const std::pair<double, double> span = b.edge_range(index);
    const double middle = std::midpoint(span.first, span.second);
    const Curve& curve = b.m_curves_3d[b.m_edges[index].curve_3d_index];
    const int vertex = b.add_vertex(curve.point_at(middle));
    BRepEdge rest = b.m_edges[index];
    BRepEdge& first = b.m_edges[index];

    for (size_t i = 0; i < first.pcurves.size(); ++i) {
        const std::pair<double, double> range = b.pcurve_range(first.pcurves[i], false);
        const double half = std::midpoint(range.first, range.second);
        first.pcurves[i].range = {range.first, half};
        rest.pcurves[i].range = {half, range.second};
    }

    first.range = {span.first, middle};
    first.end_vertex = vertex;
    rest.range = {middle, span.second};
    rest.start_vertex = vertex;
    b.m_edges.push_back(rest);
    const int added = static_cast<int>(b.m_edges.size()) - 1;

    for (BRepWire& wire : b.m_wires) {
        for (size_t i = 0; i < wire.edges.size(); ++i) {
            if (wire.edges[i].index != index)
                continue;

            const BRepOrientation way = wire.edges[i].orientation;
            int second = added;

            if (way == BRepOrientation::Reversed) {
                wire.edges[i].index = added;
                second = index;
            }

            wire.edges.insert(wire.edges.begin() + i + 1, {second, way});
            ++i;
        }
    }
}

/// Count the places of a grid over each face where two models of one solid bound differently.
static int trim_differences(const BRep& a, const BRep& b) {
    const brep_classify::Solid whole(a);
    const brep_classify::Solid halved(b);
    int differences = 0;

    for (int face = 0; face < a.face_count(); ++face) {
        const BRepRef& use = a.m_wires[a.m_faces[face].wires[0].index].edges[0];
        const Curve2d& bound = a.m_curves_2d[a.pcurve_index(use.index, face, use.orientation)];
        const Point from = bound.point_at(bound.domain().first);

        for (int i = 0; i < 900; ++i) {
            const Point uv(from[0] + 0.74 * (i % 30) - 11.1, from[1] + 0.74 * (i / 30) - 11.1, 0);
            const brep_classify::State want = brep_classify::face_uv(
                whole,
                face,
                uv,
                1e-9
            );

            if (brep_classify::face_uv(halved, face, uv, 1e-9) != want)
                ++differences;

            if (brep_classify::face_uv(b, face, uv, 1e-9) != want)
                ++differences;
        }
    }

    return differences;
}

MINI_TEST("BRep Native Classification", "Edges Sharing A Pcurve Over Ranges Bound As One") {
    const std::array<Xform, 3> poses = {
        Xform::identity(),
        Xform::rotation_y(30, true) * Xform::translation(7, -3, 2),
        Xform::rotation_z(-20, true) * Xform::rotation_x(45, true) * Xform::translation(-50, 9, 1)
    };

    for (const Xform& pose : poses) {
        BRep whole = bop::apply(
            BRep::create_box(10, 10, 2),
            BRep::create_cylinder(2, 6).transformed(Xform::translation(5, 0, -3)),
            bop::Operation::Difference
        );
        whole.transform(pose);
        BRep halved = whole;

        for (int edge = 0; edge < whole.edge_count(); ++edge) {
            if (whole.m_edges[edge].start_vertex != whole.m_edges[edge].end_vertex)
                halve_edge(halved, edge);
        }

        MINI_CHECK(halved.is_valid());
        MINI_CHECK(halved.has_ranges());
        MINI_CHECK(trim_differences(whole, halved) == 0);

        const brep_classify::Solid solid(halved);

        for (int i = 0; i < 27; ++i) {
            const Point q(1.7 * (i % 3) + 2.1, 1.3 * (i / 3 % 3) - 1.2, 0.9 * (i / 9) - 0.8);
            const Point moved = pose.transform_point(q);
            MINI_CHECK(
                brep_classify::point(solid, moved, 1e-7) ==
                brep_classify::point(whole, moved, 1e-7)
            );
        }
    }
}
