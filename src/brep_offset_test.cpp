#include "brep_offset.h"
#include "brep_check.h"
#include "brep_sweep.h"
#include "brep_assemble.h"
#include "brep_classify.h"
#include "brep_measure.h"
#include "mini_test.h"
#include "mesh.h"
#include "primitives.h"
#include "session.h"
#include "split.h"
#include "tolerance.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>

namespace laika_cpp {
namespace {

constexpr BRepOrientation Forward = BRepOrientation::Forward;
constexpr BRepOrientation Reversed = BRepOrientation::Reversed;

/// A bicubic saddle over a square.
NurbsSurface brep_offset_saddle() {
    std::vector<Point> controls;

    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            controls.push_back({double(i), double(j), 0.3 * (i - 1.5) * (j - 1.5)});

    return NurbsSurface::create(
        false,
        false,
        3,
        3,
        4,
        4,
        controls
    );
}

/// The face of a whole surface, its edges on domains of their own.
BRep natural_face(const NurbsSurface& surface) {
    BRep result;
    const int si = result.add_surface(surface);
    const std::pair<double, double> u = surface.domain(0);
    const std::pair<double, double> v = surface.domain(1);
    const std::array<Point, 4> uv = {
        Point(u.first, v.first, 0),
        Point(u.second, v.first, 0),
        Point(u.second, v.second, 0),
        Point(u.first, v.second, 0)
    };

    for (const Point& point : uv)
        result.add_vertex(surface.point_at(point[0], point[1]));

    const std::array<double, 4> at = {v.first, u.second, v.second, u.first};
    std::vector<BRepRef> edges;

    for (int i = 0; i < 4; ++i) {
        NurbsCurve world = surface.iso_curve(i % 2, at[i]);

        if (i >= 2)
            MINI_CHECK(world.reverse());

        NurbsCurve pcurve = NurbsCurve::create(false, 1, {uv[i], uv[(i + 1) % 4]});

        MINI_CHECK(pcurve.set_domain(-7.0, -3.0));
        MINI_CHECK(world.set_domain(-7.0, -3.0));

        const int edge = result.add_edge(result.add_curve_3d(world), i, (i + 1) % 4);
        result.add_pcurve(edge, si, result.add_curve_2d(pcurve));
        edges.push_back({edge, Forward});
    }

    result.add_face(si, {{result.add_wire(edges), Forward}});

    return result;
}

/// Checks that every edge follows its parameter curves within a tolerance.
void check_offset_boundaries(const BRep& result, double tolerance) {
    MINI_CHECK(result.is_valid());

    for (const BRepEdge& edge : result.m_edges) {
        for (const BRepCurveOnSurface& relation : edge.pcurves) {
            const NurbsSurface& surface = result.m_surfaces[relation.surface_index].nurbs();

            for (int index : {relation.curve_2d_index, relation.curve_2d_index_2}) {
                if (index < 0)
                    continue;

                const NurbsCurve& pcurve = result.m_curves_2d[index].nurbs();

                for (int i = 0; i <= 401; ++i) {
                    const double t = pcurve.domain_start() +
                        (pcurve.domain_end() - pcurve.domain_start()) * i / 401.0;
                    const Point uv = pcurve.point_at(t);
                    const Point expected = surface.point_at(uv[0], uv[1]);
                    Point actual;

                    if (edge.degenerated)
                        actual = result.m_vertices[edge.start_vertex].point;
                    else
                        actual = result.m_curves_3d[edge.curve_3d_index].nurbs().point_at(t);

                    MINI_CHECK(actual.distance(expected) < tolerance);
                }
            }
        }
    }
}

/// Checks the first surface against points moved along the normals of the source.
void check_offset_surface(
    const BRep& source,
    const BRep& result,
    double distance,
    double tolerance
) {
    const NurbsSurface& a = source.m_surfaces[source.m_faces[0].surface_index].nurbs();
    const NurbsSurface& b = result.m_surfaces[0].nurbs();
    const std::pair<double, double> u = a.domain(0);
    const std::pair<double, double> v = a.domain(1);

    MINI_CHECK(u == b.domain(0));
    MINI_CHECK(v == b.domain(1));

    double sign;

    if (source.face_orientation(0) == Reversed)
        sign = -1.0;
    else
        sign = 1.0;

    for (int i = 1; i < 37; ++i)
        for (int j = 1; j < 31; ++j) {
            const double x = u.first + (u.second - u.first) * i / 37.0;
            const double y = v.first + (v.second - v.first) * j / 31.0;
            const Point expected = a.point_at(x, y) + a.normal_at(x, y) * (sign * distance);

            MINI_CHECK(expected.distance(b.point_at(x, y)) < tolerance);
        }
}

/// Whether the offset of a shape throws.
bool offset_rejected(const BRep& source, double distance, double tolerance = 1e-7) {
    try {
        brep_offset::shape(source, distance, tolerance);

        return false;
    } catch (const std::exception&) {
        return true;
    }
}

/// Writes a shape for the viewer.
void save_offset(const std::string& name, const BRep& source) {
    const std::filesystem::path folder = "build/native-geometry-tests/viewer";
    std::filesystem::create_directories(folder);
    BRep geometry = source;
    geometry.name = name;
    geometry.surfacecolor = Color(180 / 255.f, 110 / 255.f, 155 / 255.f);
    geometry.file_json_dump((folder / (name + ".brep.json")).string());
    Session scene(name);
    scene.add_brep(geometry);
    scene.pb_dump((folder / (name + ".pb")).string());
}

/// The offset of a shape; a parameter failure is written to a file and thrown on.
BRep offset_fixture(
    const BRep& source,
    double distance,
    double tolerance,
    const std::string& name
) {
    try {
        return brep_offset::shape(source, distance, tolerance);
    } catch (const brep_assemble::ParameterError& error) {
        const nlohmann::ordered_json fixture = {
            {"curve", error.curve.jsondump()},
            {"pcurve", error.pcurve.jsondump()},
            {"surface", error.surface.jsondump()},
            {"tolerance", error.tolerance},
            {"match", static_cast<int>(error.match)},
            {"distance", distance},
            {"failure", error.what()}
        };
        std::ofstream("build/native-geometry-tests/viewer/" + name + "_parameter_failure.json")
            << fixture.dump(2);
        throw;
    }
}

/// A point lifted by a saddle over the xy plane.
Point lifted(const Point& p) {
    return Point(p[0], p[1], p[2] + 0.16 * p[0] * p[1]);
}

/// A point moved along each axis by the product of the other two.
Point skewed(const Point& p) {
    return Point(p[0] + 0.12 * p[1] * p[2], p[1] + 0.09 * p[0] * p[2], p[2] + 0.16 * p[0] * p[1]);
}

/// A box whose top and bottom are saddles.
BRep offset_saddle_solid() {
    BRep result = BRep::create_box(2, 2, 2);

    for (BRepVertex& vertex : result.m_vertices)
        vertex.point = lifted(vertex.point);

    for (Curve& curve_ : result.m_curves_3d) {
        NurbsCurve curve = curve_.nurbs();

        for (int i = 0; i < curve.cv_count(); ++i)
            curve.set_cv(i, lifted(curve.get_cv(i)));

        curve_ = curve;
    }

    for (Surface& surface_ : result.m_surfaces) {
        NurbsSurface surface = surface_.nurbs();

        for (int i = 0; i < surface.cv_count(0); ++i)
            for (int j = 0; j < surface.cv_count(1); ++j)
                surface.set_cv(i, j, lifted(surface.get_cv(i, j)));

        surface_ = surface;
    }

    return result;
}

/// Carries the parameter curves on a surface from its former domains to its new ones.
void rescale_pcurves(
    BRep& result,
    int index,
    const std::array<std::pair<double, double>, 2>& before,
    const std::array<std::pair<double, double>, 2>& after
) {
    for (const BRepEdge& edge : result.m_edges)
        for (const BRepCurveOnSurface& relation : edge.pcurves) {
            if (relation.surface_index != index)
                continue;

            for (int pc_index : {relation.curve_2d_index, relation.curve_2d_index_2}) {
                if (pc_index < 0)
                    continue;

                NurbsEdit<Curve2d> pc_ = edit(result.m_curves_2d[pc_index]);
                NurbsCurve& pc = *pc_;

                MINI_CHECK(!pc.is_rational());

                for (int i = 0; i < pc.cv_count(); ++i) {
                    Point uv = pc.get_cv(i);

                    for (int dir = 0; dir < 2; ++dir)
                        uv[dir] = after[dir].first +
                            (uv[dir] - before[dir].first) * (after[dir].second - after[dir].first) /
                            (before[dir].second - before[dir].first);

                    MINI_CHECK(pc.set_cv(i, uv));
                }
            }
        }
}

/// A box with six curved faces, on domains of their own when asked.
BRep inward_freeform_fixture(bool nonzero_domains) {
    BRep result = BRep::create_box(2, 2, 2);

    for (BRepVertex& vertex : result.m_vertices)
        vertex.point = skewed(vertex.point);

    for (Curve& curve_ : result.m_curves_3d) {
        NurbsCurve curve = curve_.nurbs();

        for (int i = 0; i < curve.cv_count(); ++i)
            MINI_CHECK(curve.set_cv(i, skewed(curve.get_cv(i))));

        curve_ = curve;
    }

    for (size_t index = 0; index < result.m_surfaces.size(); ++index) {
        NurbsEdit<Surface> surface_ = edit(result.m_surfaces[index]);
        NurbsSurface& surface = *surface_;

        for (int i = 0; i < surface.cv_count(0); ++i)
            for (int j = 0; j < surface.cv_count(1); ++j)
                MINI_CHECK(surface.set_cv(i, j, skewed(surface.get_cv(i, j))));

        if (!nonzero_domains)
            continue;

        const std::array<std::pair<double, double>, 2> before = {
            surface.domain(0),
            surface.domain(1)
        };
        const std::array<std::pair<double, double>, 2> after = {
            std::pair<double, double>{3.0 + index, 7.0 + index},
            {-2.0 - index * 0.5, 4.0 + index * 0.25}
        };

        for (int dir = 0; dir < 2; ++dir)
            MINI_CHECK(surface.set_domain(dir, after[dir].first, after[dir].second));

        rescale_pcurves(
            result,
            static_cast<int>(index),
            before,
            after
        );
    }

    return result;
}

/// Notes which offset of the crease test is under way.
void save_stage(const std::string& name) {
    std::ofstream("build/native-geometry-tests/viewer/native_offset_c0_stage.json")
        << nlohmann::ordered_json({{"stage", name}}).dump(2);
}

/// The faces at each edge and at each corner of a solid.
nlohmann::ordered_json inward_incidence(const BRep& source) {
    std::vector<std::vector<int>> faces(source.edge_count());
    std::vector<std::vector<int>> vertices(source.vertex_count());

    for (int face = 0; face < source.face_count(); ++face)
        for (const BRepRef& wire : source.m_faces[face].wires)
            for (const BRepRef& use : source.wire_edges(wire)) {
                faces[use.index].push_back(face);
                const BRepEdge& edge = source.m_edges[use.index];
                vertices[edge.start_vertex].push_back(face);
                vertices[edge.end_vertex].push_back(face);
            }

    nlohmann::ordered_json result = {
        {"edges", nlohmann::ordered_json::array()},
        {"triple_vertices", nlohmann::ordered_json::array()}
    };

    for (int i = 0; i < source.edge_count(); ++i) {
        MINI_CHECK(faces[i].size() == 2);

        result["edges"].push_back({
            {"source_edge", i},
            {"faces", faces[i]},
            {"vertices", {source.m_edges[i].start_vertex, source.m_edges[i].end_vertex}}
        });
    }

    for (int i = 0; i < source.vertex_count(); ++i) {
        std::vector<int>& incident = vertices[i];
        std::sort(incident.begin(), incident.end());
        incident.erase(std::unique(incident.begin(), incident.end()), incident.end());

        MINI_CHECK(incident.size() == 3);

        result["triple_vertices"].push_back({{"source_vertex", i}, {"faces", incident}});
    }

    return result;
}

}

/// A disk with a round hole keeps its trims on either side.
MINI_TEST("BRepOffset", "Trimmed Planar Face With Curved Hole") {
    NurbsCurve outer = Primitives::circle(
        0,
        0,
        0,
        2
    );
    NurbsCurve hole = Primitives::circle(
        0.3,
        0.2,
        0,
        0.4
    );

    MINI_CHECK(hole.reverse());

    const BRep source = BRep::from_nurbscurves({outer}, {{hole}});

    MINI_CHECK(source.is_valid());
    MINI_CHECK(source.face_count() == 1);

    for (double distance : {-0.3, 0.3}) {
        const BRep result = brep_offset::shape(source, distance, 1e-7);

        MINI_CHECK(result.wire_count() == 2);
        MINI_CHECK(result.edge_count() == source.edge_count());
        MINI_CHECK(result.solid_count() == 0);

        check_offset_surface(
            source,
            result,
            distance,
            1e-11
        );
        check_offset_boundaries(result, 1e-7);

        for (size_t i = 0; i < source.m_curves_2d.size(); ++i)
            MINI_CHECK(source.m_curves_2d[i].nurbs().m_cv == result.m_curves_2d[i].nurbs().m_cv);
    }
}

/// A saddle offset both ways under both orientations keeps its domains.
MINI_TEST("BRepOffset", "Doubly Curved Oriented Open Shell") {
    NurbsSurface surface = brep_offset_saddle();

    MINI_CHECK(surface.set_domain(0, 11.0, 17.0));
    MINI_CHECK(surface.set_domain(1, -8.0, -2.0));

    BRep source = natural_face(surface);
    const int shell = source.add_shell({{0, Forward}});

    for (BRepOrientation orientation : {Forward, Reversed}) {
        source.m_shells[shell].faces[0].orientation = orientation;

        for (double distance : {-0.15, 0.15}) {
            const BRep result = brep_offset::shape(source, distance, 2e-6);

            MINI_CHECK(result.shell_count() == 1);
            MINI_CHECK(result.solid_count() == 0);
            MINI_CHECK(result.face_orientation(0) == orientation);

            check_offset_surface(
                source,
                result,
                distance,
                2e-6
            );
            check_offset_boundaries(result, 2e-6);

            for (const NurbsCurve& curve : nurbs(result.m_curves_3d)) {
                MINI_CHECK(curve.domain_start() == -7.0);
                MINI_CHECK(curve.domain_end() == -3.0);
            }
        }
    }
}

/// A sphere keeps its seam and poles, and points near it are told apart.
MINI_TEST("BRepOffset", "Sphere Solid Seams Poles And Classification") {
    const BRep source = BRep::create_sphere(2.0);

    for (double distance : {-0.4, 0.4}) {
        const BRep result = brep_offset::shape(source, distance, 1e-7);

        MINI_CHECK(result.is_solid());
        MINI_CHECK(result.vertex_count() == 2);
        MINI_CHECK(result.edge_count() == 3);

        int poles = 0;
        int seams = 0;

        for (const BRepEdge& edge : result.m_edges) {
            if (edge.degenerated)
                ++poles;

            if (edge.pcurves[0].curve_2d_index_2 >= 0)
                ++seams;
        }

        MINI_CHECK(poles == 2);
        MINI_CHECK(seams == 1);

        check_offset_boundaries(result, 1e-10);
        check_offset_surface(
            source,
            result,
            distance,
            1e-10
        );

        MINI_CHECK(brep_classify::point(result, {0, 0, 0}, 1e-7) == brep_classify::State::Inside);
        MINI_CHECK(
            brep_classify::point(result, {0, 0, 2.0 + distance}, 1e-7) ==
                brep_classify::State::Boundary
        );
        MINI_CHECK(
            brep_classify::point(result, {2.01 + distance, 0, 0}, 1e-7) ==
                brep_classify::State::Outside
        );
    }
}

/// A torus keeps its two seams, also turned and moved.
MINI_TEST("BRepOffset", "Torus Solid Double Seam And Placement") {
    BRep source = BRep::create_torus(2.0, 0.5);

    for (double distance : {-0.1, 0.1}) {
        const BRep result = brep_offset::shape(source, distance, 1e-7);

        MINI_CHECK(result.is_solid());
        MINI_CHECK(result.vertex_count() == 1);
        MINI_CHECK(result.edge_count() == 2);

        for (const BRepEdge& edge : result.m_edges)
            MINI_CHECK(edge.pcurves[0].curve_2d_index_2 >= 0);

        check_offset_boundaries(result, 1e-10);
        check_offset_surface(
            source,
            result,
            distance,
            1e-10
        );

        MINI_CHECK(brep_classify::point(result, {0, 0, 0}, 1e-7) == brep_classify::State::Outside);
        MINI_CHECK(brep_classify::point(result, {2, 0, 0}, 1e-7) == brep_classify::State::Inside);
        MINI_CHECK(
            brep_classify::point(result, {2.51 + distance, 0, 0}, 1e-7) ==
                brep_classify::State::Outside
        );
    }

    source.transform(Xform::rotation_x(0.4));
    source.transform(Xform::translation(3, -4, 5));
    const BRep placed = brep_offset::shape(source, 0.1, 1e-7);

    MINI_CHECK(placed.is_solid());

    check_offset_surface(
        source,
        placed,
        0.1,
        1e-10
    );
    check_offset_boundaries(placed, 1e-10);
}

/// Offsets that use up a sphere, a torus or a box are refused.
MINI_TEST("BRepOffset", "Collapsed Solids And Unresolved Inward Joins") {
    const BRep sphere = BRep::create_sphere(2.0);

    MINI_CHECK(offset_rejected(sphere, -2.0));
    MINI_CHECK(offset_rejected(sphere, -3.0));

    const BRep torus = BRep::create_torus(2.0, 0.5);

    MINI_CHECK(offset_rejected(torus, -0.5));
    MINI_CHECK(offset_rejected(torus, 1.5));

    const BRep box = BRep::create_box(2, 2, 2);

    MINI_CHECK(offset_rejected(box, -1.0));
    MINI_CHECK(offset_rejected(box, -1.1));
    MINI_CHECK(sphere.m_vertices[0].point.distance({0, 0, -2}) < 1e-12);
    MINI_CHECK(box.is_solid());
}

/// A sphere split along its equator stays two smooth faces.
MINI_TEST("BRepOffset", "Smooth Partitioned Sphere Both Signs") {
    const BRep sphere = BRep::create_sphere(2.0);
    const NurbsSurface& surface = sphere.m_surfaces[0].nurbs();
    const std::pair<double, double> u = surface.domain(0);
    const std::pair<double, double> v = surface.domain(1);
    const double middle = (v.first + v.second) * 0.5;
    NurbsCurve world = surface.iso_curve(0, middle);
    NurbsCurve pcurve = NurbsCurve::create(false, 1, {{u.first, middle, 0}, {u.second, middle, 0}});

    MINI_CHECK(pcurve.set_domain(world.domain_start(), world.domain_end()));

    const BRep source = split::split_brep_face_by_pcurves(
        sphere,
        0,
        {{world, pcurve, 0}},
        1e-7
    )
        .brep;
    MINI_CHECK(source.is_solid());
    MINI_CHECK(source.face_count() == 2);

    save_offset("native_offset_partitioned_sphere_source", source);

    for (double distance : {-0.2, 0.2}) {
        const BRep result = brep_offset::shape(source, distance, 1e-6);

        MINI_CHECK(result.is_solid());
        MINI_CHECK(result.face_count() == 2);

        check_offset_boundaries(result, 1e-6);
        const double radius = 2.0 + distance;

        MINI_CHECK(
            std::abs(
                brep_measure::volume(result, 1e-8) -
                    4.0 * Tolerance::PI * radius * radius * radius / 3.0
            ) < 1e-6
        );

        std::string name = "native_offset_partitioned_sphere_negative";

        if (distance > 0.0)
            name = "native_offset_partitioned_sphere_positive";

        save_offset(name, result);
    }
}

/// An outward box gains tubes along its edges and spheres at its corners.
MINI_TEST("BRepOffset", "Rounded Box Edge Tubes And Vertex Spheres") {
    const BRep source = BRep::create_box(2, 2, 2);
    const double distance = 0.2;
    const double tolerance = 2e-5;
    save_offset("native_offset_rounded_box_source", source);
    const BRep result = offset_fixture(
        source,
        distance,
        tolerance,
        "native_offset_rounded_box"
    );

    MINI_CHECK(result.is_solid());
    MINI_CHECK(result.solid_count() == 1);
    MINI_CHECK(result.face_count() == 42);

    check_offset_boundaries(result, tolerance);
    const double expected = 8.0 + 24.0 * distance + 6.0 * Tolerance::PI * distance * distance +
        4.0 * Tolerance::PI * distance * distance * distance / 3.0;
    MINI_CHECK(std::abs(brep_measure::volume(result, 1e-6) - expected) < 2e-4);
    MINI_CHECK(
        brep_classify::point(result, {1.19, 0, 0}, tolerance) == brep_classify::State::Inside
    );
    MINI_CHECK(
        brep_classify::point(result, {1.15, 1.15, 0}, tolerance) == brep_classify::State::Outside
    );

    save_offset("native_offset_rounded_box_result", result);
}

/// The vertex patches are checked without validating the whole surface again, within a minute.
MINI_TEST("BRepOffset", "Rounded Box At The Default Tolerance") {
    const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
    const BRep result = BRep::create_box(10, 8, 6).offset(1);

    MINI_CHECK(
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count() < 60.0
    );
    MINI_CHECK(result.is_solid());
    MINI_CHECK(result.face_count() == 42);

    const double expected = 480 + 2 * 188 + 24 * Tolerance::PI + 4.0 * Tolerance::PI / 3.0;

    MINI_CHECK(std::abs(brep_measure::volume(result, 1e-9) - expected) < 1e-6 * expected);
}

/// The two round rims of a cylinder each gain a face.
MINI_TEST("BRepOffset", "Closed Curved Sharp Edges On Cylinder") {
    const BRep source = BRep::create_cylinder(1.0, 2.0);
    const double tolerance = 2e-5;
    save_offset("native_offset_cylinder_solid_source", source);
    const BRep result = offset_fixture(
        source,
        0.15,
        tolerance,
        "native_offset_cylinder_solid"
    );

    MINI_CHECK(result.is_solid());
    MINI_CHECK(result.solid_count() == 1);
    MINI_CHECK(result.face_count() == source.face_count() + 2);

    check_offset_boundaries(result, tolerance);

    MINI_CHECK(brep_measure::volume(result, 1e-6) > brep_measure::volume(source, 1e-6));

    save_offset("native_offset_cylinder_solid_result", result);
}

/// A box with saddles gains round joins, its faces at the distance asked.
MINI_TEST("BRepOffset", "Doubly Curved Sharp Join Solid") {
    const BRep source = offset_saddle_solid();
    const double distance = 0.08;
    const double tolerance = 3e-5;

    MINI_CHECK(source.is_solid());

    save_offset("native_offset_saddle_solid_source", source);
    const BRep result = offset_fixture(
        source,
        distance,
        tolerance,
        "native_offset_saddle_solid"
    );

    MINI_CHECK(result.is_solid());
    MINI_CHECK(result.solid_count() == 1);
    MINI_CHECK(result.face_count() == 42);

    check_offset_boundaries(result, tolerance);

    MINI_CHECK(brep_measure::volume(result, 1e-6) > 8.0);

    for (int face = 0; face < source.face_count(); ++face) {
        const NurbsSurface& surface = source.m_surfaces[source.m_faces[face].surface_index].nurbs();
        const std::pair<double, double> u = surface.domain(0);
        const std::pair<double, double> v = surface.domain(1);
        const double x = u.first + 0.43 * (u.second - u.first);
        const double y = v.first + 0.37 * (v.second - v.first);
        double sign;

        if (source.face_orientation(face) == Reversed)
            sign = -1.0;
        else
            sign = 1.0;

        const Point expected = surface.point_at(x, y) + surface.normal_at(x, y) * (sign * distance);

        MINI_CHECK(
            brep_classify::point(result, expected, tolerance * 2.0) ==
                brep_classify::State::Boundary
        );
    }

    save_offset("native_offset_saddle_solid_result", result);
}

/// The curved box is a sound solid of known volume, each face bent like a saddle.
MINI_TEST("BRepOffset", "Inward Adjacent Freeform Fixture Prerequisites") {
    for (bool nonzero_domains : {false, true}) {
        const BRep source = inward_freeform_fixture(nonzero_domains);
        std::string name;

        if (nonzero_domains)
            name = "native_offset_inward_freeform_nonzero_domains";
        else
            name = "native_offset_inward_freeform";

        save_offset(name + "_source", source);

        MINI_CHECK(source.is_solid());
        MINI_CHECK(source.face_count() == 6);
        MINI_CHECK(source.edge_count() == 12);
        MINI_CHECK(source.vertex_count() == 8);

        const double expected = 8 * (1 - (0.12 * 0.09 + 0.12 * 0.16 + 0.09 * 0.16) / 3);
        const double volume = brep_measure::volume(source, 1e-9);

        MINI_CHECK(std::abs(volume - expected) < 1e-8);

        check_offset_boundaries(source, 1e-10);
        nlohmann::ordered_json record = inward_incidence(source);
        record["scope"] =
            "source fixture prerequisites only; inward intersection cleanup is not implemented";
        record["warp_coefficients"] = {0.12, 0.09, 0.16};
        record["jacobian_lower_bound"] = 0.952144;
        record["expected_source_volume"] = expected;
        record["source_volume"] = volume;
        record["planned_distances"] = {-0.04, -0.16};
        record["planned_tolerance"] = 3e-5;
        record["face_curvatures"] = nlohmann::ordered_json::array();

        for (const NurbsSurface& surface : nurbs(source.m_surfaces)) {
            MINI_CHECK(!surface.is_planar());

            const std::pair<double, double> u = surface.domain(0);
            const std::pair<double, double> v = surface.domain(1);
            const double curvature = surface.gaussian_curvature(
                (u.first + u.second) * 0.5,
                (v.first + v.second) * 0.5
            );

            MINI_CHECK(curvature < -1e-4);

            record["face_curvatures"].push_back(curvature);
        }

        std::ofstream("build/native-geometry-tests/viewer/" + name + ".prerequisites.json")
            << record.dump(2);
    }
}

/// Each Platonic solid shrinks in proportion, and past its center it is refused.
MINI_TEST("BRepOffset", "Inward Convex Platonic Solids And Collapse") {
    const std::array<Mesh, 5> meshes = {
        Primitives::tetrahedron(),
        Primitives::cube(),
        Primitives::octahedron(),
        Mesh::create_dodecahedron(),
        Primitives::icosahedron()
    };

    for (size_t i = 0; i < meshes.size(); ++i) {
        std::vector<Polyline> polygons;

        for (const std::pair<const size_t, std::vector<size_t>>& face : meshes[i].face)
            polygons.push_back(meshes[i].face_polygon(face.first).value());

        const BRep source = BRep::from_polylines(polygons);
        const std::vector<Plane> planes = source.face_planes();
        const double radius = planes[0].z_axis().dot(planes[0].origin() - Point());
        save_offset("native_offset_inward_platonic_source_" + std::to_string(i), source);
        const BRep result = brep_offset::shape(source, -0.2 * radius, 1e-7);

        MINI_CHECK(result.is_solid());
        MINI_CHECK(result.solid_count() == 1);
        MINI_CHECK(result.face_count() == source.face_count());
        MINI_CHECK(
            std::abs(
                brep_measure::volume(result, 1e-8) / brep_measure::volume(source, 1e-8) - 0.512
            ) < 1e-7
        );

        check_offset_boundaries(result, 1e-7);

        MINI_CHECK(offset_rejected(source, -1.1 * radius));

        save_offset("native_offset_inward_platonic_result_" + std::to_string(i), result);
    }
}

/// Two boxes that touch at a corner within one shell are refused.
MINI_TEST("BRepOffset", "Disconnected Pinched Shell Rejected") {
    const BRep first = BRep::create_box(2, 2, 2);
    const BRep second = first.transformed(Xform::translation(2, 2, 2));
    std::vector<brep_assemble::FaceUse> faces;

    for (int face = 0; face < first.face_count(); ++face) {
        faces.push_back({&first, face});
        faces.push_back({&second, face});
    }

    BRep source = brep_assemble::assemble(faces, 1e-7);

    MINI_CHECK(source.shell_count() == 2);
    MINI_CHECK(source.solid_count() == 2);

    const std::vector<BRepRef> extra = source.m_shells[1].faces;
    source.m_shells[0].faces.insert(source.m_shells[0].faces.end(), extra.begin(), extra.end());
    source.m_shells.resize(1);
    source.m_solids.resize(1);
    source.m_solids[0].shells = {{0, Forward}};

    MINI_CHECK(source.is_solid());

    save_offset("native_offset_pinched_disconnected_shell", source);

    MINI_CHECK(offset_rejected(source, 0.1));
}

/// A folded surface is refused; a flat one with a knot as sharp, and round solids, are not.
MINI_TEST("BRepOffset", "C0 Creases And Smooth Rational Seams") {
    NurbsSurface crease(
        3,
        false,
        2,
        2,
        3,
        2
    );
    crease.m_nurbsknot[0] = {3, 4, 7};
    crease.m_nurbsknot[1] = {-2, 4};

    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 2; ++j)
            crease.set_cv(i, j, {double(i - 1), double(j), double(std::abs(i - 1))});

    const BRep folded = natural_face(crease);
    save_offset("native_offset_c0_crease_source", folded);
    nlohmann::ordered_json records = nlohmann::ordered_json::array();

    for (double tolerance : {1e-5, 0.1})
        for (double distance : {-0.01, 0.01}) {
            std::string failure;

            try {
                brep_offset::shape(folded, distance, tolerance);
            } catch (const std::exception& error) {
                failure = error.what();
            }

            records.push_back({
                {"distance", distance},
                {"tolerance", tolerance},
                {"failure", failure}
            });
            std::ofstream(
                "build/native-geometry-tests/viewer/native_offset_c0_crease.assertions.json"
            ) << records.dump(2);

            MINI_CHECK(failure.find("discontinuous one-sided normals") != std::string::npos);
        }

    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 2; ++j)
            crease.set_cv(i, j, {double(i - 1), double(j), 0});

    const BRep flat = natural_face(crease);
    save_offset("native_offset_c0_parameter_speed_source", flat);
    save_stage("piecewise_planar_offset");
    const BRep shifted = brep_offset::shape(flat, 0.1, 1e-7);
    check_offset_surface(
        flat,
        shifted,
        0.1,
        1e-10
    );
    check_offset_boundaries(shifted, 1e-9);
    save_offset("native_offset_c0_parameter_speed_plane", shifted);

    for (const BRep& source : {BRep::create_sphere(1), BRep::create_cylinder(1, 2)}) {
        std::string name = "cylinder_offset";

        if (source.face_count() == 1)
            name = "sphere_offset";

        save_stage(name);
        const BRep result = brep_offset::shape(source, 0.1, 2e-5);

        MINI_CHECK(result.is_solid());

        check_offset_boundaries(result, 2e-5);
    }

    save_stage("complete");
}

/// Reversed solids and unused surfaces are handled; bad distances and shapes are refused.
MINI_TEST("BRepOffset", "Active Topology Orientation And Input Validation") {
    BRep source = BRep::create_sphere(2.0);
    source.m_solids[0].shells[0].orientation = Reversed;
    source.m_shells[0].faces[0].orientation = Reversed;
    source.add_surface(brep_offset_saddle());
    const BRep result = brep_offset::shape(source, 0.2, 1e-7);

    MINI_CHECK(result.is_solid());
    MINI_CHECK(result.m_surfaces.size() == 1);

    check_offset_surface(
        source,
        result,
        0.2,
        1e-10
    );
    const BRep unchanged = brep_offset::shape(source, 0.0, 1e-7);

    MINI_CHECK(unchanged.m_surfaces.size() == source.m_surfaces.size());
    MINI_CHECK(unchanged.m_surfaces[0].nurbs().m_cv == source.m_surfaces[0].nurbs().m_cv);
    MINI_CHECK(offset_rejected(source, 0.1, 0.0));
    MINI_CHECK(offset_rejected(source, std::numeric_limits<double>::infinity()));

    BRep open = natural_face(brep_offset_saddle());
    open.add_shell({{0, Forward}, {0, Reversed}});

    MINI_CHECK(offset_rejected(open, 0.1));

    BRep invalid = BRep::create_torus(2.0, 0.5);

    {
        NurbsEdit<Surface> surface = edit(invalid.m_surfaces[0]);

        for (double& value : surface->m_cv)
            value *= -1.0;
    }

    MINI_CHECK(offset_rejected(invalid, 0.1));

    invalid = BRep::create_torus(2.0, 0.5);
    invalid.transform(Xform::translation(1e12, 0, 0));

    MINI_CHECK(offset_rejected(invalid, 0.1, 1e-8));

    const NurbsCurve circle = Primitives::circle(
        0,
        0,
        0,
        2
    );
    invalid = BRep::from_nurbscurves({circle});

    {
        NurbsEdit<Curve2d> curve = edit(invalid.m_curves_2d[0]);

        for (double& value : curve->m_cv)
            value *= -1.0;
    }

    MINI_CHECK(invalid.m_curves_2d[0].nurbs().is_rational());
    MINI_CHECK(offset_rejected(invalid, 0.1));
}

/// A horn torus, a sharp box, and a dumbbell that shrinks into two solids.
MINI_TEST("BRepOffset", "Horn Torus Sharp Polyhedron And Multi-Body Split") {
    const BRep horn = BRep::create_torus(3.0, 1.0).offset(2.0, 1e-7);

    MINI_CHECK(horn.is_solid());
    MINI_CHECK(brep_check::check(horn).valid());
    MINI_CHECK(std::abs(horn.volume_exact() - 54.0 * Tolerance::PI * Tolerance::PI) <= 1e-5);

    const BRep sharp_box = BRep::create_box(4.0, 6.0, 8.0).offset(1.0, 1e-7, true);

    MINI_CHECK(sharp_box.is_solid());
    MINI_CHECK(brep_check::check(sharp_box).valid());
    MINI_CHECK(std::abs(sharp_box.volume_exact() - 6.0 * 8.0 * 10.0) <= 1e-6);

    const std::vector<Point> poly = {
        {0, 0, 0},
        {10, 0, 0},
        {10, 4, 0},
        {14, 4, 0},
        {14, 0, 0},
        {24, 0, 0},
        {24, 10, 0},
        {14, 10, 0},
        {14, 6, 0},
        {10, 6, 0},
        {10, 10, 0},
        {0, 10, 0}
    };
    const BRep dumbbell = brep_sweep::extrude(
        brep_sweep::face(brep_sweep::polygon(poly)),
        Vector(0, 0, 6)
    );
    const BRep split = dumbbell.offset(-1.5, 1e-7);

    MINI_CHECK(split.solid_count() == 2);
    MINI_CHECK(brep_check::check(split).valid());

    const double bulge = 3.0 - 0.5 * std::sqrt(5.0) - 2.25 * std::asin(2.0 / 3.0);

    MINI_CHECK(std::abs(split.volume_exact() - 6.0 * (49.0 + bulge)) <= 1e-4);
}

/// An elliptic cylinder shrunk before and past its tightest focal curvature.
MINI_TEST("BRepOffset", "Inward Elliptic Cylinder Past Focal Curvature") {
    const BRep source =
        BRep::create_cylinder(1.0, 10.0).transformed(Xform::scale_xyz(5.0, 3.0, 1.0));
    const std::array<double, 2> distances{-1.0, -2.5};
    const std::array<double, 2> min_vols{150.0, 15.0};

    for (size_t i = 0; i < distances.size(); ++i) {
        const BRep shrunk = source.offset(distances[i], 1e-7);

        MINI_CHECK(shrunk.is_solid());
        MINI_CHECK(shrunk.solid_count() == 1);
        MINI_CHECK(brep_check::check(shrunk).valid());
        MINI_CHECK(shrunk.volume_exact(1e-9) > min_vols[i]);
        MINI_CHECK(
            brep_classify::point(shrunk, {0, 0, 5}, 1e-7) == brep_classify::State::Inside
        );
    }

    const BRep swallowed = source.offset(-2.5, 1e-7);

    MINI_CHECK(std::abs(swallowed.volume_exact(1e-9) - 15.3133847320) <= 1e-5);
    MINI_CHECK(
        brep_classify::point(swallowed, {2.35, 0, 5}, 1e-7) == brep_classify::State::Outside
    );
}

}
