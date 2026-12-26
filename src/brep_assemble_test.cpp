#include <iostream>
#include <chrono>
#include "brep_assemble.h"
#include "curve_surface_intersection.h"
#include "nurbs_interval.h"
#include "brep_acceptance.h"
#include "xform.h"
#include "tolerance.h"
#include <map>
#include <set>
#include "brep_classify.h"
#include "file_step.h"
#include "mini_test.h"
#include "split.h"
#include <cmath>
#include <filesystem>
#include <fstream>
#include <stdexcept>

using namespace laika_cpp::mini_test;

namespace laika_cpp {
namespace {

/// Every face of a model as an input of the assembly.
void append_faces(
    std::vector<brep_assemble::FaceUse>& faces,
    const BRep& brep,
    bool reversed = false
) {
    for (int i = 0; i < brep.face_count(); ++i)
        faces.push_back({&brep, i, reversed});
}

/// Write a model and its mesh.
void save_assembly(const std::string& name, const BRep& brep) {
    const std::filesystem::path root = std::filesystem::path(__FILE__).parent_path().parent_path();
    const std::filesystem::path folder = root / "build/native-geometry-tests";
    std::filesystem::create_directories(folder);
    brep.file_json_dump((folder / (name + ".assembly.brep.json")).string());
    brep.mesh().file_json_dump((folder / (name + ".assembly.mesh.json")).string());
}

/// The volume of a mesh from an origin, negative when it is inside out.
double signed_volume(const Mesh& mesh, const Point& origin) {
    double volume = 0.0;

    for (const std::pair<const size_t, std::vector<size_t>>& item : mesh.face) {
        const std::vector<size_t>& indices = item.second;

        if (indices.size() < 3)
            continue;

        const Vector first = *mesh.vertex_point(indices.front()) - origin;

        for (size_t i = 1; i + 1 < indices.size(); ++i)
            volume += first.dot((*mesh.vertex_point(indices[i]) - origin)
                .cross(*mesh.vertex_point(indices[i + 1]) - origin));
    }

    return volume / 6.0;
}

/// The counts, volumes and state of a mesh.
nlohmann::ordered_json mesh_diagnostic(const Mesh& mesh, const Point& origin) {
    return {
        {"vertices", mesh.number_of_vertices()},
        {"triangles", mesh.number_of_faces()},
        {"volume", mesh.volume()},
        {"signed_volume", signed_volume(mesh, origin)},
        {"valid", mesh.is_valid()},
        {"closed", mesh.is_closed()}
    };
}

/// The mean of three points.
Point mean(const std::array<Point, 3>& points) {
    Point center;

    for (int d = 0; d < 3; ++d)
        center[d] = (points[0][d] + points[1][d] + points[2][d]) / 3;

    return center;
}

/// The corners of a triangle and their parameters, and how many were projected.
int triangle_parameters(
    const Mesh& mesh,
    const NurbsSurface& surface,
    const std::vector<size_t>& polygon,
    std::array<Point, 3>& uv,
    std::array<Point, 3>& points
) {
    int projected = 0;

    for (int i = 0; i < 3; ++i) {
        const VertexData& vertex = mesh.vertex.at(polygon[i]);
        points[i] = vertex.position();

        if (vertex.attributes.find("u") != vertex.attributes.end() &&
            vertex.attributes.find("v") != vertex.attributes.end())
            uv[i] = Point(vertex.attributes.at("u"), vertex.attributes.at("v"), 0);
        else {
            const std::pair<double, double> parameters = surface.closest_parameters(points[i]);
            uv[i] = Point(parameters.first, parameters.second, 0);
            ++projected;
        }
    }

    return projected;
}

/// Raise the gaps of a triangle's edges from the lifted middles of their parameters.
void edge_gaps(
    const NurbsSurface& surface,
    const std::array<Point, 3>& uv,
    const std::array<Point, 3>& points,
    double& midpoint_gap,
    double& line_deflection
) {
    for (int i = 0; i < 3; ++i) {
        const int j = (i + 1) % 3;

        Point center;

        for (int d = 0; d < 3; ++d)
            center[d] = (points[i][d] + points[j][d]) / 2;

        const Point midpoint = surface.point_at(
            (uv[i][0] + uv[j][0]) / 2,
            (uv[i][1] + uv[j][1]) / 2
        );
        midpoint_gap = std::max(midpoint_gap, center.distance(midpoint));
        const Vector edge = points[j] - points[i];

        if (edge.magnitude() > 0)
            line_deflection = std::max(
                line_deflection,
                (midpoint - points[i]).cross(edge).magnitude() / edge.magnitude()
            );
    }
}

/// The largest distances of a mesh's vertices, centers and edges from its surface.
nlohmann::ordered_json surface_mesh_diagnostic(const Mesh& mesh, const NurbsSurface& surface) {
    double vertex_gap = 0;
    double centroid_gap = 0;
    double midpoint_gap = 0;
    double normal_deflection = 0;
    double line_deflection = 0;
    int projected_parameters = 0;

    for (const std::pair<const size_t, std::vector<size_t>>& entry : mesh.face) {
        const std::vector<size_t>& polygon = entry.second;

        if (polygon.size() != 3)
            continue;

        std::array<Point, 3> uv;
        std::array<Point, 3> points;
        projected_parameters += triangle_parameters(
            mesh,
            surface,
            polygon,
            uv,
            points
        );

        for (int i = 0; i < 3; ++i)
            vertex_gap = std::max(
                vertex_gap,
                points[i].distance(surface.point_at(uv[i][0], uv[i][1]))
            );

        const Point center = mean(points);
        const Point parameter = mean(uv);
        const Point lifted = surface.point_at(parameter[0], parameter[1]);
        centroid_gap = std::max(centroid_gap, center.distance(lifted));
        const Vector normal = (points[1] - points[0]).cross(points[2] - points[0]);

        if (normal.magnitude() > 0)
            normal_deflection = std::max(
                normal_deflection,
                std::abs((lifted - points[0]).dot(normal)) / normal.magnitude()
            );

        edge_gaps(
            surface,
            uv,
            points,
            midpoint_gap,
            line_deflection
        );
    }

    return {
        {"vertex_lift_error", vertex_gap},
        {"centroid_parameter_interpolation_gap", centroid_gap},
        {"edge_parameter_interpolation_gap", midpoint_gap},
        {"centroid_normal_deflection", normal_deflection},
        {"edge_line_deflection", line_deflection},
        {"projected_parameter_uses", projected_parameters}
    };
}

/// The domain and five points of every pcurve.
nlohmann::ordered_json pcurve_diagnostics(const BRep& brep) {
    nlohmann::ordered_json rows = nlohmann::ordered_json::array();

    for (int face = 0; face < brep.face_count(); ++face)
        for (const BRepRef& wire : brep.m_faces[face].wires)
            for (const BRepRef& use : brep.m_wires[wire.index].edges) {
                const int index = brep.pcurve_index(use.index, face, use.orientation);

                if (index < 0)
                    continue;

                const NurbsCurve& curve = brep.m_curves_2d[index].nurbs();
                const BRepEdge& edge = brep.m_edges[use.index];
                nlohmann::ordered_json row = {
                    {"face", face},
                    {"wire", wire.index},
                    {"edge", use.index},
                    {"orientation", static_cast<int>(use.orientation)},
                    {"pcurve", index},
                    {"domain", {curve.domain_start(), curve.domain_end()}},
                    {"normalized_uv", nlohmann::ordered_json::array()}
                };

                for (int sample = 0; sample <= 4; ++sample) {
                    const double t = curve.domain_start() +
                        (curve.domain_end() - curve.domain_start()) * sample / 4.0;
                    const Point uv = curve.point_at(t);
                    row["normalized_uv"].push_back({uv[0], uv[1]});
                }

                if (edge.curve_3d_index >= 0) {
                    const NurbsCurve& world = brep.m_curves_3d[edge.curve_3d_index].nurbs();
                    row["world_domain"] = {world.domain_start(), world.domain_end()};
                }

                rows.push_back(std::move(row));
            }

    return rows;
}

/// The gaps between two pcurves divided by equal lengths.
nlohmann::ordered_json sample_comparison(
    const NurbsCurve& a,
    const NurbsCurve& b,
    const NurbsSurface& surface
) {
    const int count = std::min(std::max(a.cv_count() * 4, 24), 4096);
    const std::pair<std::vector<Point>, std::vector<double>> first = a.divide_by_count(count, true);
    const std::pair<std::vector<Point>, std::vector<double>> second = b.divide_by_count(
        count,
        true
    );
    double uv_gap = 0.0;
    double world_gap = 0.0;
    double fraction_gap = 0.0;

    for (size_t i = 0; i < first.first.size() && i < second.first.size(); ++i) {
        const Point& p = first.first[i];
        const Point& q = second.first[i];
        uv_gap = std::max(uv_gap, p.distance(q));
        world_gap = std::max(
            world_gap,
            surface.point_at(p[0], p[1]).distance(surface.point_at(q[0], q[1]))
        );
        const double ta = (first.second[i] - a.domain_start()) /
            (a.domain_end() - a.domain_start());
        const double tb = (second.second[i] - b.domain_start()) /
            (b.domain_end() - b.domain_start());
        fraction_gap = std::max(fraction_gap, std::abs(ta - tb));
    }

    return {
        {"count", count},
        {"original_count", first.first.size()},
        {"result_count", second.first.size()},
        {"max_uv_gap", uv_gap},
        {"max_world_gap", world_gap},
        {"max_normalized_parameter_gap", fraction_gap}
    };
}

/// The gaps between the pcurves of three faces of a chair and its assembly.
nlohmann::ordered_json sampling_diagnostics(const BRep& source, const BRep& result) {
    nlohmann::ordered_json rows = nlohmann::ordered_json::array();

    for (const int face : {1, 12, 14}) {
        const BRepFace& a = source.m_faces[face];
        const BRepFace& b = result.m_faces[face];

        for (size_t wire = 0; wire < a.wires.size(); ++wire) {
            const std::vector<BRepRef>& first = source.m_wires[a.wires[wire].index].edges;
            const std::vector<BRepRef>& second = result.m_wires[b.wires[wire].index].edges;

            for (size_t use = 0; use < first.size(); ++use) {
                const int ai = source.pcurve_index(first[use].index, face, first[use].orientation);
                const int bi = result
                    .pcurve_index(second[use].index, face, second[use].orientation);
                nlohmann::ordered_json row = sample_comparison(
                    source.m_curves_2d[ai].nurbs(),
                    result.m_curves_2d[bi].nurbs(),
                    source.m_surfaces[a.surface_index].nurbs()
                );
                row["face"] = face;
                row["original_edge"] = first[use].index;
                row["result_edge"] = second[use].index;
                row["original_pcurve"] = ai;
                row["result_pcurve"] = bi;
                rows.push_back(std::move(row));
            }
        }
    }

    return rows;
}

/// The distances of a face's mesh from its surface.
nlohmann::ordered_json face_mesh_diagnostic(const Mesh& mesh, const BRep& brep, size_t face) {
    return surface_mesh_diagnostic(mesh, brep.m_surfaces[brep.m_faces[face].surface_index].nurbs());
}

/// Write two chairs, their meshes and how they differ.
nlohmann::ordered_json save_chair_diagnostics(
    const std::string& name,
    const BRep& source,
    const BRep& result
) {
    const std::filesystem::path root = std::filesystem::path(__FILE__).parent_path().parent_path();
    const std::filesystem::path folder = root / "build/native-geometry-tests";
    std::filesystem::create_directories(folder);
    const Mesh original_mesh = source.mesh();
    const Mesh result_mesh = result.mesh();
    source.file_json_dump((folder / (name + ".original.brep.json")).string());
    original_mesh.file_json_dump((folder / (name + ".original.mesh.json")).string());
    result.file_json_dump((folder / (name + ".assembly.brep.json")).string());
    result_mesh.file_json_dump((folder / (name + ".assembly.mesh.json")).string());
    const Point origin = source.m_vertices.front().point;
    nlohmann::ordered_json data = {
        {"original", mesh_diagnostic(original_mesh, origin)},
        {"result", mesh_diagnostic(result_mesh, origin)},
        {"faces", nlohmann::ordered_json::array()},
        {"surface_integral_volume", {source.volume_exact(1e-8), result.volume_exact(1e-8)}},
        {"original_pcurves", pcurve_diagnostics(source)},
        {"result_pcurves", pcurve_diagnostics(result)},
        {"arc_length_sampling", sampling_diagnostics(source, result)}
    };
    const std::vector<Mesh> original_faces = source.face_meshes();
    const std::vector<Mesh> result_faces = result.face_meshes();

    for (size_t face = 0; face < original_faces.size() && face < result_faces.size(); ++face)
        data["faces"].push_back({
            {"face", face},
            {"original", mesh_diagnostic(original_faces[face], origin)},
            {"result", mesh_diagnostic(result_faces[face], origin)},
            {"original_surface_error", face_mesh_diagnostic(original_faces[face], source, face)},
            {"result_surface_error", face_mesh_diagnostic(result_faces[face], result, face)},
            {
                "original_orientation",
                static_cast<int>(source.face_orientation(static_cast<int>(face)))
            },
            {
                "result_orientation",
                static_cast<int>(result.face_orientation(static_cast<int>(face)))
            }
        });

    std::ofstream output(folder / (name + ".diagnostic.json"));
    output << data.dump(2);

    return data;
}

}

MINI_TEST("BRepAssemble", "Independent Box Faces") {
    const BRep box = BRep::create_box(2, 2, 2);
    const std::vector<BRep> copies(6, box);
    std::vector<brep_assemble::FaceUse> faces;

    for (int i = 0; i < 6; ++i)
        faces.push_back({&copies[i], i});

    const BRep result = brep_assemble::assemble(faces);

    MINI_CHECK(result.is_valid());
    MINI_CHECK(result.is_solid());
    MINI_CHECK(result.face_count() == 6);
    MINI_CHECK(result.edge_count() == 12);
    MINI_CHECK(result.vertex_count() == 8);
    MINI_CHECK(result.shell_count() == 1);
    MINI_CHECK(result.solid_count() == 1);
    MINI_CHECK(std::abs(result.volume() - 8.0) < 1e-9);

    save_assembly("reassembled_box", result);
}

/// The number of edges without a 3D curve.
static int degenerated_count(const BRep& brep) {
    int count = 0;

    for (const BRepEdge& edge : brep.m_edges)
        count += edge.degenerated;

    return count;
}

MINI_TEST("BRepAssemble", "Seams And Degenerated Edges") {
    const std::vector<BRep> sources = {
        BRep::create_sphere(1),
        BRep::create_cone(1, 2),
        BRep::create_cylinder(1, 2),
        BRep::create_torus(2, 0.5)
    };

    for (const BRep& source : sources) {
        std::vector<brep_assemble::FaceUse> faces;
        append_faces(faces, source);
        const BRep result = brep_assemble::assemble(faces);

        MINI_CHECK(result.is_valid());
        MINI_CHECK(result.is_solid());
        MINI_CHECK(result.face_count() == source.face_count());
        MINI_CHECK(result.edge_count() == source.edge_count());
        MINI_CHECK(result.solid_count() == 1);
        MINI_CHECK(degenerated_count(result) == degenerated_count(source));
    }
}

MINI_TEST("BRepAssemble", "Disjoint Solids") {
    const BRep a = BRep::create_box(2, 2, 2);
    BRep b = a;
    b.transform(Xform::translation(4, 0, 0));
    std::vector<brep_assemble::FaceUse> faces;
    append_faces(faces, a);
    append_faces(faces, b);
    const BRep result = brep_assemble::assemble(faces);

    MINI_CHECK(result.is_solid());
    MINI_CHECK(result.shell_count() == 2);
    MINI_CHECK(result.solid_count() == 2);
    MINI_CHECK(std::abs(result.volume() - 16.0) < 1e-9);
    MINI_CHECK(brep_classify::point(result, {0, 0, 0}, 1e-7) == brep_classify::State::Inside);
    MINI_CHECK(brep_classify::point(result, {4, 0, 0}, 1e-7) == brep_classify::State::Inside);
    MINI_CHECK(brep_classify::point(result, {2, 0, 0}, 1e-7) == brep_classify::State::Outside);

    save_assembly("reassembled_disjoint", result);
}

MINI_TEST("BRepAssemble", "Cavity And Nested Island") {
    const BRep outer = BRep::create_box(4, 4, 4);
    const BRep inner = BRep::create_box(2, 2, 2);
    const BRep island = BRep::create_box(0.5, 0.5, 0.5);
    std::vector<brep_assemble::FaceUse> faces;
    append_faces(faces, outer);
    append_faces(faces, inner, true);
    const BRep cavity = brep_assemble::assemble(faces);

    MINI_CHECK(cavity.is_solid());
    MINI_CHECK(cavity.shell_count() == 2);
    MINI_CHECK(cavity.solid_count() == 1);
    MINI_CHECK(cavity.m_solids[0].shells.size() == 2);
    MINI_CHECK(std::abs(cavity.volume() - 56.0) < 1e-9);
    MINI_CHECK(brep_classify::point(cavity, {0, 0, 0}, 1e-7) == brep_classify::State::Outside);
    MINI_CHECK(brep_classify::point(cavity, {1.5, 0, 0}, 1e-7) == brep_classify::State::Inside);

    save_assembly("reassembled_cavity", cavity);

    append_faces(faces, island);
    const BRep nested = brep_assemble::assemble(faces);

    MINI_CHECK(nested.is_solid());
    MINI_CHECK(nested.shell_count() == 3);
    MINI_CHECK(nested.solid_count() == 2);
    MINI_CHECK(std::abs(nested.volume() - 56.125) < 1e-9);
    MINI_CHECK(brep_classify::point(nested, {0, 0, 0}, 1e-7) == brep_classify::State::Inside);
    MINI_CHECK(brep_classify::point(nested, {0.75, 0, 0}, 1e-7) == brep_classify::State::Outside);
}

MINI_TEST("BRepAssemble", "Partial Shared Edge Partitions") {
    const BRep box = BRep::create_box(2, 2, 2);
    const NurbsSurface& surface = box.m_surfaces[box.m_faces[0].surface_index].nurbs();
    const std::pair<double, double> u = surface.domain(0);
    const std::pair<double, double> v = surface.domain(1);
    const double middle = (u.first + u.second) * 0.5;
    const NurbsCurve world = NurbsCurve::create(
        false,
        1,
        {surface.point_at(middle, v.first), surface.point_at(middle, v.second)}
    );
    const NurbsCurve pcurve = NurbsCurve::create(
        false,
        1,
        {{middle, v.first, 0}, {middle, v.second, 0}}
    );
    const split::FaceSplit parts = split::split_brep_face_by_pcurves(
        box,
        0,
        {{world, pcurve, 17}},
        1e-7
    );

    MINI_CHECK(parts.faces.size() == 2);

    std::vector<brep_assemble::FaceUse> faces;

    for (const int face : parts.faces)
        faces.push_back({&parts.brep, face, false, &parts.edges, 0});

    for (int i = 1; i < box.face_count(); ++i)
        faces.push_back({&box, i});

    const BRep result = brep_assemble::assemble(faces);

    MINI_CHECK(result.is_solid());
    MINI_CHECK(result.face_count() == 7);
    MINI_CHECK(result.edge_count() == 15);
    MINI_CHECK(result.vertex_count() == 10);
    MINI_CHECK(std::abs(result.volume() - 8.0) < 1e-9);

    save_assembly("reassembled_split_box", result);
}

MINI_TEST("BRepAssemble", "Open And Nonmanifold Inputs") {
    const BRep box = BRep::create_box(2, 2, 2);
    bool open = false;

    try {
        brep_assemble::assemble({{&box, 0}});
    } catch (const std::runtime_error&) {
        open = true;
    }

    MINI_CHECK(open);

    bool duplicate = false;

    try {
        brep_assemble::assemble({{&box, 0}, {&box, 0}});
    } catch (const std::runtime_error&) {
        duplicate = true;
    }

    MINI_CHECK(duplicate);

    const BRep copy = box;
    std::vector<brep_assemble::FaceUse> faces;
    append_faces(faces, box);
    append_faces(faces, copy);
    bool nonmanifold = false;

    try {
        brep_assemble::assemble(faces);
    } catch (const std::runtime_error&) {
        nonmanifold = true;
    }

    MINI_CHECK(nonmanifold);
    MINI_CHECK(brep_assemble::assemble({}).face_count() == 0);
}

MINI_TEST("BRepAssemble", "Pcurve Parameter Repair And Invalid Interior") {
    BRep source = BRep::create_box(2, 2, 2);

    for (Curve& curve_ : source.m_curves_3d) {
        NurbsCurve curve = curve_.nurbs();

        MINI_CHECK(curve.set_domain(-5, 7));

        curve_ = curve;
    }

    for (Curve2d& curve_ : source.m_curves_2d) {
        NurbsCurve curve = curve_.nurbs();

        MINI_CHECK(curve.set_domain(10, 20));

        curve_ = curve;
    }

    {
        NurbsEdit<Curve2d> weighted = edit(source.m_curves_2d.front());
        const Point last = weighted->point_at_end();

        MINI_CHECK(weighted->to_rational());
        MINI_CHECK(weighted->set_cv_4d(
            1,
            last[0] * 4,
            last[1] * 4,
            0,
            4
        ));
    }

    std::vector<brep_assemble::FaceUse> faces;
    append_faces(faces, source);
    const BRep result = brep_assemble::assemble(faces);

    MINI_CHECK(result.is_solid());
    MINI_CHECK(std::abs(result.volume() - 8.0) < 1e-9);

    for (const BRepEdge& edge : result.m_edges)
        for (const BRepCurveOnSurface& record : edge.pcurves)
            for (const int index : {record.curve_2d_index, record.curve_2d_index_2})
                if (index >= 0) {
                    MINI_CHECK(result.m_curves_2d[index].nurbs().domain_start() == -5.0);
                    MINI_CHECK(result.m_curves_2d[index].nurbs().domain_end() == 7.0);
                }

    BRep invalid = BRep::create_box(2, 2, 2);
    const Point first = invalid.m_curves_2d.front().nurbs().point_at_start();
    const Point end = invalid.m_curves_2d.front().nurbs().point_at_end();
    const Vector tangent = end - first;
    const Point middle = first + tangent * 0.5 + Vector(-tangent[1], tangent[0], 0) * 0.1;
    invalid.m_curves_2d.front() = NurbsCurve::create(false, 2, {first, middle, end});
    const std::filesystem::path root = std::filesystem::path(__FILE__).parent_path().parent_path();
    std::filesystem::create_directories(root / "build/native-geometry-tests");
    invalid.file_json_dump(
        (root / "build/native-geometry-tests/invalid_pcurve_interior.brep.json").string()
    );
    faces.clear();
    append_faces(faces, invalid);
    bool rejected = false;

    try {
        brep_assemble::assemble(faces);
    } catch (const std::runtime_error&) {
        rejected = true;
    }

    MINI_CHECK(rejected);
}

MINI_TEST("BRepAssemble", "Freeform Chair Reconstruction") {
    const std::filesystem::path root = std::filesystem::path(__FILE__).parent_path().parent_path();
    const std::vector<BRep> chairs = file_step::read_file_step_breps(
        (root / "tests/fixtures/solidbrep.stp").string()
    );

    MINI_CHECK(chairs.size() == 2);

    for (size_t i = 0; i < chairs.size(); ++i) {
        const BRep& chair = chairs[i];
        std::vector<brep_assemble::FaceUse> faces;
        append_faces(faces, chair);
        const BRep result = brep_assemble::assemble(faces, 1e-6);

        MINI_CHECK(result.is_solid());
        MINI_CHECK(result.face_count() == chair.face_count());
        MINI_CHECK(result.edge_count() == chair.edge_count());
        MINI_CHECK(result.vertex_count() == chair.vertex_count());
        MINI_CHECK(result.solid_count() == 1);

        const nlohmann::ordered_json diagnostic = save_chair_diagnostics(
            "reassembled_chair_" + std::to_string(i),
            chair,
            result
        );
        const double original_volume = diagnostic["surface_integral_volume"][0].get<double>();
        const double result_volume = diagnostic["surface_integral_volume"][1].get<double>();

        MINI_CHECK(std::abs(result_volume - original_volume) <= std::abs(original_volume) * 1e-6);
        MINI_CHECK(std::abs(result_volume - 2944.704344237944) <= 2944.704344237944 * 1e-9);
        MINI_CHECK(diagnostic["original"]["valid"].get<bool>());
        MINI_CHECK(diagnostic["original"]["closed"].get<bool>());
        MINI_CHECK(diagnostic["result"]["valid"].get<bool>());
        MINI_CHECK(diagnostic["result"]["closed"].get<bool>());

        for (int face = 0; face < chair.face_count(); ++face) {
            MINI_CHECK(
                chair.m_surfaces[chair.m_faces[face].surface_index].nurbs() ==
                    result.m_surfaces[result.m_faces[face].surface_index].nurbs()
            );
            MINI_CHECK(chair.face_orientation(face) == result.face_orientation(face));
        }
    }
}

namespace {

/// Whether every pcurve starts exactly where the one before it ends.
bool closed_periodic_fixture_loops(const BRep& shape) {
    for (int face = 0; face < shape.face_count(); ++face)
        for (const BRepRef& wire : shape.m_faces[face].wires) {
            const std::vector<BRepRef> uses = shape.wire_edges(wire);

            if (uses.empty())
                return false;

            std::vector<std::pair<Point, Point>> ends;

            for (const BRepRef& use : uses) {
                const int pc = shape.pcurve_index(use.index, face, use.orientation);

                if (pc < 0)
                    return false;

                const NurbsCurve& curve = shape.m_curves_2d[pc].nurbs();
                std::pair<Point, Point> run(curve.point_at_start(), curve.point_at_end());

                if (use.orientation == BRepOrientation::Reversed)
                    std::swap(run.first, run.second);

                ends.push_back(run);
            }

            for (size_t i = 0; i < ends.size(); ++i)
                for (int d = 0; d < 2; ++d)
                    if (ends[i].second[d] != ends[(i + 1) % ends.size()].first[d])
                        return false;
        }

    return true;
}

/// Turn every use in the wires, faces and shells around.
void reverse_uses(BRep& shape) {
    for (BRepFace& face : shape.m_faces)
        for (BRepRef& wire : face.wires)
            wire.orientation = brep_reverse(wire.orientation);

    for (BRepShell& shell : shape.m_shells)
        for (BRepRef& face : shell.faces)
            face.orientation = brep_reverse(face.orientation);
}

/// The same solid with the second parameter of every surface reversed.
BRep reverse_support_v(BRep shape) {
    std::vector<NurbsSurface> original;

    for (const Surface& surface : shape.m_surfaces)
        original.push_back(surface.nurbs());

    for (Surface& surface_ : shape.m_surfaces) {
        NurbsSurface surface = surface_.nurbs();

        MINI_CHECK(surface.reverse(1));

        surface_ = surface;
    }

    for (BRepEdge& edge : shape.m_edges)
        for (BRepCurveOnSurface& relation : edge.pcurves) {
            const std::pair<double, double> domain = original[relation.surface_index].domain(1);

            for (int* index : {&relation.curve_2d_index, &relation.curve_2d_index_2})
                if (*index >= 0) {
                    NurbsCurve mapped = shape.m_curves_2d[*index].nurbs();

                    for (int i = 0; i < mapped.cv_count(); ++i) {
                        double x;
                        double y;
                        double z;
                        double w;

                        MINI_CHECK(mapped.get_cv_4d(
                            i,
                            x,
                            y,
                            z,
                            w
                        ));
                        MINI_CHECK(mapped.set_cv_4d(
                            i,
                            x,
                            (domain.first + domain.second) * w - y,
                            z,
                            w
                        ));
                    }

                    *index = shape.add_curve_2d(mapped);
                }

            if (relation.curve_2d_index_2 >= 0)
                std::swap(relation.curve_2d_index, relation.curve_2d_index_2);
        }

    reverse_uses(shape);

    return shape;
}

}

/// Write what a failed assembly had and was given; a failure to write is ignored.
static void save_tangent_failure(
    const brep_assemble::TopologyError& error,
    const std::vector<brep_assemble::FaceUse>& faces,
    const BRep& a,
    const BRep& b,
    int variant
) {
    try {
        const nlohmann::ordered_json none = nlohmann::ordered_json::array();
        nlohmann::ordered_json evidence = {
            {"failure", error.what()},
            {"tolerance", 1e-7},
            {"stage", "build_shells"},
            {"variant", variant},
            {"partial", error.partial.jsondump()},
            {"face_orientations", none},
            {"canonical_images", none},
            {"assembly_owners", none},
            {"assembly_inputs", none}
        };

        for (const BRep* owner : {&a, &b})
            evidence["assembly_owners"].push_back({{"brep", owner->jsondump()}, {"pieces", none}});

        for (const brep_assemble::FaceUse& use : faces)
            evidence["assembly_inputs"].push_back({
                {"owner", static_cast<int>(use.brep != &a)},
                {"face", use.face},
                {"reversed", use.reversed},
                {"operand", use.operand}
            });

        for (BRepOrientation orientation : error.face_orientations)
            evidence["face_orientations"].push_back(static_cast<int>(orientation));

        for (const brep_assemble::TopologyImage& image : error.images)
            evidence["canonical_images"].push_back({
                {"input", image.input},
                {"local_edge", image.local_edge},
                {"original_edge", image.original_edge},
                {"section", image.section},
                {"output_edge", image.output_edge},
                {"first", image.first},
                {"last", image.last},
                {"reversed", image.reversed}
            });

        const std::filesystem::path folder =
            std::filesystem::path(__FILE__).parent_path().parent_path() /
            "build/native-geometry-tests/viewer";
        std::filesystem::create_directories(folder);
        const std::string name = "native_tangent_sectors_variant_" + std::to_string(variant);
        std::ofstream(folder / (name + ".failure.json")) << evidence.dump(2);
    } catch (...) {
    }
}

/// A point of the plain cylinders carried by the affine map of the odd variants.
static Point variant_point(const Point& p, int variant) {
    if (variant & 1)
        return Point(p[0] + p[1], 2 * p[1], 2 * p[2]);

    return p;
}

MINI_TEST("BRepAssemble", "Tangent Cylinders Preserve Distinct Seam Sectors") {
    for (int variant : {0, 1, 2, 3}) {
        const BRep source = BRep::create_cylinder(1, 2).as_nurbs();
        Xform turn = Xform::scale_xyz(-1, -1, 1);
        turn(0, 3) = 2;
        Xform affine = Xform::identity();

        if (variant & 1) {
            affine(0, 1) = 1;
            affine(1, 1) = 2;
            affine(2, 2) = 2;
        }

        BRep a = source.transformed(affine);
        BRep b = source.transformed(turn).transformed(affine);

        if (variant & 2) {
            a = reverse_support_v(a);
            b = reverse_support_v(b);
        }

        MINI_CHECK(a.is_valid());
        MINI_CHECK(b.is_valid());
        MINI_CHECK(a.is_solid());
        MINI_CHECK(b.is_solid());
        MINI_CHECK(closed_periodic_fixture_loops(a));
        MINI_CHECK(closed_periodic_fixture_loops(b));

        std::vector<brep_assemble::FaceUse> faces;

        for (int i = 0; i < a.face_count(); ++i)
            faces.push_back({&a, i, false, nullptr, 0});

        for (int i = 0; i < b.face_count(); ++i)
            faces.push_back({&b, i, false, nullptr, 1});

        BRep result;

        try {
            result = brep_assemble::assemble(faces, 1e-7);
        } catch (const brep_assemble::TopologyError& error) {
            save_tangent_failure(
                error,
                faces,
                a,
                b,
                variant
            );
            throw;
        }

        MINI_CHECK(result.is_valid());
        MINI_CHECK(result.is_solid());

        std::set<int> owned_faces;

        for (const BRepShell& shell : result.m_shells) {
            MINI_CHECK(
                brep_acceptance::shell_vertex_links(result, shell) ==
                    brep_acceptance::VertexLinks::Matched
            );

            std::map<int, std::pair<int, int>> incidence;

            for (const BRepRef& face : shell.faces) {
                MINI_CHECK(owned_faces.insert(face.index).second);

                for (const BRepRef& wire : result.m_faces[face.index].wires)
                    for (const BRepRef& use : result.wire_edges(wire))
                        if (!result.m_edges[use.index].degenerated) {
                            ++incidence[use.index].first;

                            if (brep_compose(face.orientation, use.orientation) ==
                                BRepOrientation::Forward)
                                incidence[use.index].second += 1;
                            else
                                incidence[use.index].second += -1;
                        }
            }

            for (const std::pair<const int, std::pair<int, int>>& item : incidence) {
                MINI_CHECK(item.second.first == 2);
                MINI_CHECK(item.second.second == 0);
            }
        }

        MINI_CHECK(owned_faces.size() == result.m_faces.size());
        MINI_CHECK(result.solid_count() == 2);
        MINI_CHECK(result.shell_count() == 2);

        double expected = 4 * Tolerance::PI;

        if (variant & 1)
            expected = 16 * Tolerance::PI;

        MINI_CHECK(std::abs(result.volume_exact(1e-8) - expected) < expected * 1e-7);

        for (const Point& center : {Point(0, 0, 1), Point(2, 0, 1)})
            MINI_CHECK(
                brep_classify::point(result, variant_point(center, variant), 1e-7) ==
                    brep_classify::State::Inside
            );

        for (const Point& outside : {Point(1, .25, 1), Point(1, -.25, 1), Point(4, 0, 1)})
            MINI_CHECK(
                brep_classify::point(result, variant_point(outside, variant), 1e-7) ==
                    brep_classify::State::Outside
            );

        for (const BRepEdge& edge : result.m_edges)
            if (!edge.degenerated)
                for (const BRepCurveOnSurface& relation : edge.pcurves)
                    for (int index : {relation.curve_2d_index, relation.curve_2d_index_2})
                        if (index >= 0)
                            MINI_CHECK(
                                curve_surface_intersection::same_parameter(
                                    result.m_curves_3d[edge.curve_3d_index].nurbs(),
                                    result.m_curves_2d[index].nurbs(),
                                    result.m_surfaces[relation.surface_index].nurbs(),
                                    1e-7
                                ) == curve_surface_intersection::ParameterMatch::Matched
                            );
    }
}

MINI_TEST("BRepAssemble", "Coincident And Nested Tangent Seam Fans Are Rejected") {
    const BRep a = BRep::create_cylinder(1, 2);

    for (double radius : {1.0, 2.0}) {
        const BRep b = BRep::create_cylinder(radius, 2).transformed(
            Xform::translation(1 - radius, 0, 0)
        );

        MINI_CHECK(a.is_valid());
        MINI_CHECK(b.is_valid());
        MINI_CHECK(a.is_solid());
        MINI_CHECK(b.is_solid());

        std::vector<brep_assemble::FaceUse> faces;

        for (int i = 0; i < a.face_count(); ++i)
            faces.push_back({&a, i, false, nullptr, 0});

        for (int i = 0; i < b.face_count(); ++i)
            faces.push_back({&b, i, false, nullptr, 1});

        bool rejected = false;

        try {
            brep_assemble::assemble(faces, 1e-7);
        } catch (const brep_assemble::TopologyError& error) {
            rejected = std::string(error.what()).find("ambiguous tangent faces") !=
                std::string::npos;
        }

        MINI_CHECK(rejected);
    }
}

MINI_TEST("BRepAssemble", "Resolved Small Solid Orientation Probe") {
    const double tolerance = std::ldexp(1.0, -20);
    const double extent = 32 * tolerance;
    const BRep source = BRep::create_box(extent, extent, extent);

    for (bool reverse : {false, true}) {
        std::vector<brep_assemble::FaceUse> faces;
        append_faces(faces, source, reverse);
        const BRep result = brep_assemble::assemble(faces, tolerance);

        MINI_CHECK(result.is_valid());
        MINI_CHECK(result.is_solid());
        MINI_CHECK(result.solid_count() == 1);
        MINI_CHECK(result.shell_count() == 1);
        MINI_CHECK(result.face_count() == 6);
        MINI_CHECK(
            brep_acceptance::shell_vertex_links(result, result.m_shells[0]) ==
                brep_acceptance::VertexLinks::Matched
        );
        MINI_CHECK(
            brep_classify::point(result, {0, 0, 0}, tolerance) == brep_classify::State::Inside
        );
        MINI_CHECK(
            brep_classify::point(result, {2 * extent, 0, 0}, tolerance) ==
                brep_classify::State::Outside
        );

        const double expected = extent * extent * extent;

        MINI_CHECK(std::abs(result.volume_exact(1e-8) - expected) < expected * 1e-7);
    }
}

MINI_TEST("BRepAssemble", "Small Void Shell Orientation") {
    const double tolerance = std::ldexp(1.0, -20);
    const double extent = 32 * tolerance;
    const BRep outer = BRep::create_box(4 * extent, 4 * extent, 4 * extent);
    const BRep inner = BRep::create_box(extent, extent, extent);

    for (bool reverse : {false, true}) {
        std::vector<brep_assemble::FaceUse> faces;
        append_faces(faces, outer, reverse);
        append_faces(faces, inner, !reverse);
        const BRep result = brep_assemble::assemble(faces, tolerance);

        MINI_CHECK(result.is_valid());
        MINI_CHECK(result.is_solid());
        MINI_CHECK(result.solid_count() == 1);
        MINI_CHECK(result.shell_count() == 2);
        MINI_CHECK(result.face_count() == 12);
        MINI_CHECK(
            brep_classify::point(result, {0, 0, 0}, tolerance) == brep_classify::State::Outside
        );
        MINI_CHECK(
            brep_classify::point(result, {extent, 0, 0}, tolerance) == brep_classify::State::Inside
        );

        const double expected = 63 * extent * extent * extent;

        MINI_CHECK(std::abs(result.volume_exact(1e-8) - expected) < expected * 1e-7);

        for (const BRepShell& shell : result.m_shells)
            MINI_CHECK(
                brep_acceptance::shell_vertex_links(result, shell) ==
                    brep_acceptance::VertexLinks::Matched
            );
    }
}

MINI_TEST("BRepAssemble", "Reversed Periodic Trim Occurrence Prerequisite") {
    const BRep original = BRep::create_cylinder(1, 2);
    BRep mapped = reverse_support_v(original);

    MINI_CHECK(closed_periodic_fixture_loops(original));
    MINI_CHECK(closed_periodic_fixture_loops(mapped));

    bool seam = false;

    for (BRepEdge& edge : mapped.m_edges)
        for (BRepCurveOnSurface& relation : edge.pcurves)
            if (relation.curve_2d_index_2 >= 0) {
                std::swap(relation.curve_2d_index, relation.curve_2d_index_2);
                seam = true;
            }

    MINI_CHECK(seam);
    MINI_CHECK(!closed_periodic_fixture_loops(mapped));
}

/// Carry the parameters t of every curve to 20 t - 7.
template <typename Item>
static void rescale(std::vector<Item>& curves) {
    for (Item& item : curves) {
        NurbsEdit<Item> curve = edit(item);
        const std::pair<double, double> domain = curve->domain();

        MINI_CHECK(curve->set_domain(20 * domain.first - 7, 20 * domain.second - 7));
    }
}

MINI_TEST("BRepAssemble", "Preserved Chair Shared Edge Vertex Cap") {
    const std::filesystem::path root = std::filesystem::path(__FILE__).parent_path().parent_path();
    std::ifstream input(root / "tests/fixtures/native_chair_ba_vertex_cap_faces.json");

    MINI_CHECK(input.good());

    const nlohmann::json fixture = nlohmann::json::parse(input);
    const double tolerance = fixture["tolerance"];

    for (int variant = 0; variant < 9; ++variant) {
        std::vector<BRep> shapes;
        std::vector<std::vector<split::EdgePiece>> lineage;

        for (const nlohmann::json& owner : fixture["assembly_shapes"]) {
            shapes.push_back(BRep::jsonload(owner["brep"]));
            lineage.push_back({});

            for (const nlohmann::json& piece : owner["pieces"])
                lineage.back().push_back({
                    piece["source_edge"],
                    piece["section"],
                    piece["edge"],
                    piece["first"],
                    piece["last"]
                });
        }

        const bool outside_cap = variant == 8;

        if (outside_cap)
            for (split::EdgePiece& piece : lineage[0])
                if (piece.section == 15) {
                    BRepEdge& edge = shapes[0].m_edges[piece.edge];
                    NurbsEdit<Curve> world_ = edit(shapes[0].m_curves_3d[edge.curve_3d_index]);
                    NurbsCurve& world = *world_;
                    const double first = 2e-7;
                    const double last = world.domain_end();

                    MINI_CHECK(world.trim(first, last));

                    for (const BRepCurveOnSurface& relation : edge.pcurves)
                        for (int pc : {relation.curve_2d_index, relation.curve_2d_index_2})
                            if (pc >= 0)
                                MINI_CHECK(edit(shapes[0].m_curves_2d[pc])->trim(first, last));

                    piece.first = first;
                }

        if (variant & 1)
            for (size_t owner = 0; owner < shapes.size(); ++owner) {
                rescale(shapes[owner].m_curves_3d);
                rescale(shapes[owner].m_curves_2d);

                for (split::EdgePiece& piece : lineage[owner]) {
                    piece.first = 20 * piece.first - 7;
                    piece.last = 20 * piece.last - 7;
                }
            }

        if (variant & 2)
            for (const split::EdgePiece& piece : lineage[1])
                if (piece.section == 15) {
                    BRepEdge& edge = shapes[1].m_edges[piece.edge];

                    MINI_CHECK(edit(shapes[1].m_curves_3d[edge.curve_3d_index])->reverse());

                    for (const BRepCurveOnSurface& relation : edge.pcurves)
                        for (int pc : {relation.curve_2d_index, relation.curve_2d_index_2})
                            if (pc >= 0)
                                MINI_CHECK(edit(shapes[1].m_curves_2d[pc])->reverse());

                    std::swap(edge.start_vertex, edge.end_vertex);

                    for (BRepWire& wire : shapes[1].m_wires)
                        for (BRepRef& use : wire.edges)
                            if (use.index == piece.edge)
                                use.orientation = brep_reverse(use.orientation);
                }

        std::vector<brep_assemble::FaceUse> faces;

        for (const nlohmann::json& face : fixture["assembly_faces"]) {
            const size_t owner = face["shape"];

            MINI_CHECK(shapes[owner].is_valid());

            const int index = face["face"];
            const bool reversed = face["reversed"];
            const int operand = face["operand"];
            faces.push_back({&shapes[owner], index, reversed, &lineage[owner], operand});
        }

        if (variant & 4)
            std::reverse(faces.begin(), faces.end());

        bool open_exterior = false;

        try {
            brep_assemble::assemble(faces, tolerance);
        } catch (const brep_assemble::TopologyError& error) {
            open_exterior = true;

            MINI_CHECK(error.partial.is_valid());

            std::set<int> section_edges;
            size_t section_images = 0;

            for (const brep_assemble::TopologyImage& image : error.images)
                if (image.section == 15) {
                    section_edges.insert(image.output_edge);
                    ++section_images;
                }

            if (outside_cap) {
                MINI_CHECK(section_edges.size() >= 2);
                MINI_CHECK(section_images >= 3);
            } else {
                MINI_CHECK(section_images == 2);
                MINI_CHECK(section_edges.size() == 1);

                if (section_edges.size() == 1) {
                    int uses = 0;
                    int balance = 0;

                    for (size_t f = 0; f < error.partial.m_faces.size(); ++f)
                        for (const BRepRef& wire : error.partial.m_faces[f].wires)
                            for (const BRepRef& edge : error.partial.wire_edges(wire))
                                if (edge.index == *section_edges.begin()) {
                                    ++uses;

                                    if (brep_compose(
                                        error.face_orientations[f],
                                        edge.orientation
                                    ) == BRepOrientation::Forward)
                                        balance += 1;
                                    else
                                        balance += -1;
                                }

                    MINI_CHECK(uses == 2);
                    MINI_CHECK(balance == 0);

                    for (const split::EdgePiece& piece : lineage[1])
                        if (piece.section == 15) {
                            const BRepEdge& source_edge = shapes[1].m_edges[piece.edge];
                            const NurbsCurve& full =
                                shapes[1].m_curves_3d[source_edge.curve_3d_index].nurbs();
                            const std::pair<double, double> domain = full.domain();
                            const double fraction = fixture["prefix_fraction"];
                            const double width = (domain.second - domain.first) * fraction;
                            double first = domain.first;
                            double last = domain.first + width;

                            if (variant & 2) {
                                first = domain.second - width;
                                last = domain.second;
                            }

                            const BRepEdge& canonical = error.partial
                                .m_edges[*section_edges.begin()];
                            const BRepVertex& start = error.partial
                                .m_vertices[canonical.start_vertex];
                            const BRepVertex& end = error.partial.m_vertices[canonical.end_vertex];
                            const Point endpoint = full.point_at(first);
                            BRepVertex vertex = start;

                            if (endpoint.distance(end.point) < endpoint.distance(start.point))
                                vertex = end;

                            MINI_CHECK(
                                nurbs_interval::curve_within_ball(
                                    full,
                                    {first, last},
                                    {vertex.point[0], vertex.point[1], vertex.point[2]},
                                    std::min(vertex.tolerance, tolerance * 0.25)
                                )
                            );
                        }
                }
            }

            for (const BRepEdge& edge : error.partial.m_edges)
                if (!edge.degenerated)
                    for (const BRepCurveOnSurface& relation : edge.pcurves)
                        for (int pc : {relation.curve_2d_index, relation.curve_2d_index_2})
                            if (pc >= 0)
                                MINI_CHECK(
                                    curve_surface_intersection::same_parameter(
                                        error.partial.m_curves_3d[edge.curve_3d_index]
                                            .nurbs(),
                                        error.partial.m_curves_2d[pc].nurbs(),
                                        error.partial.m_surfaces[relation.surface_index]
                                            .nurbs(),
                                        tolerance
                                    ) == curve_surface_intersection::ParameterMatch::Matched
                                );
        }

        MINI_CHECK(open_exterior);
    }
}

MINI_TEST("BRepAssemble", "Certified Vertex Ball Rejects Interior Excursion") {
    for (const Point& center : {Point(0, 0, 0), Point(8, -4, 2)})
        for (bool rational : {false, true}) {
            NurbsCurve outside = NurbsCurve::create(
                false,
                2,
                {center, center + Vector(0, 4, 0), center}
            );
            NurbsCurve inside = NurbsCurve::create(
                false,
                2,
                {center, center + Vector(0.25, 0.25, 0), center + Vector(0.5, 0, 0)}
            );

            for (NurbsCurve* curve : {&outside, &inside}) {
                if (rational) {
                    MINI_CHECK(curve->to_rational());

                    for (int i = 0; i < curve->cv_count(); ++i) {
                        const Point point = curve->get_cv(i);
                        double weight;

                        if (i == 1)
                            weight = 2;
                        else
                            weight = 1;

                        MINI_CHECK(curve->set_cv_4d(
                            i,
                            point[0] * weight,
                            point[1] * weight,
                            point[2] * weight,
                            weight
                        ));
                    }
                }

                MINI_CHECK(curve->set_domain(-7, 13));
            }

            const std::array<double, 3> origin = {center[0], center[1], center[2]};

            MINI_CHECK(outside.point_at_start().distance(center) < 1.0);
            MINI_CHECK(outside.point_at_end().distance(center) < 1.0);
            MINI_CHECK(outside.point_at(3).distance(center) > 1.0);
            MINI_CHECK(!nurbs_interval::curve_within_ball(
                outside,
                {-7, 13},
                origin,
                1.0
            ));
            MINI_CHECK(
                nurbs_interval::curve_within_ball(
                    inside,
                    {-7, 13},
                    origin,
                    1.0
                )
            );

            if (center[0] != 0)
                MINI_CHECK(!nurbs_interval::curve_within_ball(
                    inside,
                    {-7, 13},
                    {0, 0, 0},
                    1.0
                ));
        }
}

/// Unit spheres one apart meet in a lens of volume 5 pi / 12.
MINI_TEST("BRepAssemble", "Sphere Lens Orientation Retries Boundary Targets") {
    const std::filesystem::path root = std::filesystem::path(__FILE__).parent_path().parent_path();
    const BRep source = BRep::file_json_load(
        (root / "tests/fixtures/native_sphere_lens_nesting_boundary_targets.json").string()
    );
    const nlohmann::ordered_json before = source.jsondump();

    MINI_CHECK(source.is_valid());
    MINI_CHECK(source.is_solid());
    MINI_CHECK(source.face_count() == 3);

    for (int variant = 0; variant < 4; ++variant) {
        std::vector<brep_assemble::FaceUse> faces;
        append_faces(faces, source, (variant & 1) != 0);

        if (variant & 2)
            std::rotate(faces.begin(), faces.begin() + 1, faces.end());

        const BRep result = brep_assemble::assemble(faces, 1e-7);

        MINI_CHECK(result.is_valid());
        MINI_CHECK(result.is_solid());
        MINI_CHECK(result.face_count() == 3);
        MINI_CHECK(result.shell_count() == 1);
        MINI_CHECK(result.solid_count() == 1);

        std::map<int, std::pair<int, int>> incidence;

        for (const BRepRef& face : result.m_shells.front().faces)
            for (const BRepRef& wire : result.m_faces[face.index].wires)
                for (const BRepRef& edge : result.wire_edges(wire))
                    if (!result.m_edges[edge.index].degenerated) {
                        ++incidence[edge.index].first;

                        if (brep_compose(face.orientation, edge.orientation) ==
                            BRepOrientation::Forward)
                            incidence[edge.index].second += 1;
                        else
                            incidence[edge.index].second += -1;
                    }

        for (const std::pair<const int, std::pair<int, int>>& entry : incidence) {
            MINI_CHECK(entry.second.first == 2);
            MINI_CHECK(entry.second.second == 0);
        }

        MINI_CHECK(
            brep_acceptance::shell_vertex_links(result, result.m_shells.front()) ==
                brep_acceptance::VertexLinks::Matched
        );
        MINI_CHECK(std::abs(result.volume_exact(1e-8) - 5 * Tolerance::PI / 12) < 1e-7);

        for (const Point& inside : {Point(.25, 0, 0), Point(.5, .25, .25), Point(.75, 0, 0)})
            MINI_CHECK(brep_classify::point(result, inside, 1e-7) == brep_classify::State::Inside);

        for (const Point& outside : {Point(-.25, 0, 0), Point(1.25, 0, 0), Point(.5, 1, 0)})
            MINI_CHECK(
                brep_classify::point(result, outside, 1e-7) == brep_classify::State::Outside
            );

        for (const BRepEdge& edge : result.m_edges)
            if (!edge.degenerated)
                for (const BRepCurveOnSurface& relation : edge.pcurves)
                    for (int pc : {relation.curve_2d_index, relation.curve_2d_index_2})
                        if (pc >= 0) {
                            const NurbsCurve& world = result.m_curves_3d[edge.curve_3d_index]
                                .nurbs();
                            const NurbsCurve& uv = result.m_curves_2d[pc].nurbs();

                            MINI_CHECK(world.domain() == uv.domain());
                            MINI_CHECK(
                                curve_surface_intersection::same_parameter(
                                    world,
                                    uv,
                                    result.m_surfaces[relation.surface_index].nurbs(),
                                    1e-7
                                ) == curve_surface_intersection::ParameterMatch::Matched
                            );
                        }
    }

    MINI_CHECK(source.jsondump() == before);
}

/// Report and write a result whose counts are wrong.
static void save_count_failure(
    const std::filesystem::path& root,
    int variant,
    const BRep& source,
    const BRep& result
) {
    std::cerr << "[xor-counts-failure] variant=" << variant
        << " extra_reversed=" << ((variant & 1) != 0)
        << " rotated_order=" << ((variant & 2) != 0) << " faces=" << result.face_count()
        << " shells=" << result.shell_count() << " solids=" << result.solid_count()
        << std::endl;
    const nlohmann::ordered_json witness = {
        {"variant", variant},
        {"extra_reversed", (variant & 1) != 0},
        {"rotated_order", (variant & 2) != 0},
        {"tolerance", 1e-7},
        {"expected_counts", {5, 2, 2}},
        {"actual_counts", {result.face_count(), result.shell_count(), result.solid_count()}},
        {"source", source.jsondump()},
        {"result", result.jsondump()}
    };
    const std::string bytes = witness.dump() + "\n";

    if (bytes.size() > 8 * 1024 * 1024)
        throw std::runtime_error(
            "XOR count witness exceeds its diagnostic byte bound; counts retained in log"
        );

    const std::filesystem::path parent = root / "build/native-geometry-tests/xor-count-failures";
    std::filesystem::create_directories(parent);
    const long stamp = std::chrono::system_clock::now().time_since_epoch().count();
    const std::filesystem::path folder = parent /
        ("variant-" + std::to_string(variant) + "-" + std::to_string(stamp));

    if (!std::filesystem::create_directory(folder))
        throw std::runtime_error("XOR count witness folder already exists");

    const std::filesystem::path output_path = folder / "failure.json";
    std::ofstream output(output_path, std::ios::binary);

    output.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));

    if (!output)
        throw std::runtime_error("Cannot write XOR count witness");

    output.flush();

    if (!output)
        throw std::runtime_error("Cannot flush XOR count witness");

    output.close();

    if (!output)
        throw std::runtime_error("Cannot close XOR count witness");

    std::cerr << "[xor-counts-witness] " << output_path.string() << std::endl;
}

/// Each crescent holds 11 pi / 12; the circles they share make neither a cavity.
MINI_TEST("BRepAssemble", "Sphere Xor Containment Retries Shared Boundary Targets") {
    const std::filesystem::path root = std::filesystem::path(__FILE__).parent_path().parent_path();
    const BRep source = BRep::file_json_load(
        (root / "tests/fixtures/native_sphere_xor_containment_boundary_target.json").string()
    );
    const nlohmann::ordered_json before = source.jsondump();

    MINI_CHECK(source.is_valid());
    MINI_CHECK(source.is_solid());
    MINI_CHECK(source.face_count() == 5);
    MINI_CHECK(source.shell_count() == 2);

    const std::array<BRepOrientation, 5> captured = {
        BRepOrientation::Forward,
        BRepOrientation::Reversed,
        BRepOrientation::Reversed,
        BRepOrientation::Forward,
        BRepOrientation::Reversed
    };

    for (int face = 0; face < source.face_count(); ++face)
        MINI_CHECK(source.face_orientation(face) == captured[face]);

    for (int variant = 0; variant < 4; ++variant) {
        std::vector<brep_assemble::FaceUse> faces;

        for (int face = 0; face < source.face_count(); ++face)
            faces.push_back({&source, face, (variant & 1) != 0});

        if (variant & 2)
            std::rotate(faces.begin(), faces.begin() + 1, faces.end());

        const BRep result = brep_assemble::assemble(faces, 1e-7);

        MINI_CHECK(result.is_valid());
        MINI_CHECK(result.is_solid());

        if (result.face_count() != 5 || result.shell_count() != 2 || result.solid_count() != 2) {
            save_count_failure(
                root,
                variant,
                source,
                result
            );
        }

        MINI_CHECK(result.face_count() == 5);
        MINI_CHECK(result.shell_count() == 2);
        MINI_CHECK(result.solid_count() == 2);

        for (const BRepShell& shell : result.m_shells) {
            std::map<int, std::pair<int, int>> incidence;

            for (const BRepRef& face : shell.faces)
                for (const BRepRef& wire : result.m_faces[face.index].wires)
                    for (const BRepRef& edge : result.wire_edges(wire))
                        if (!result.m_edges[edge.index].degenerated) {
                            ++incidence[edge.index].first;

                            if (brep_compose(face.orientation, edge.orientation) ==
                                BRepOrientation::Forward)
                                incidence[edge.index].second += 1;
                            else
                                incidence[edge.index].second += -1;
                        }

            for (const std::pair<const int, std::pair<int, int>>& entry : incidence) {
                MINI_CHECK(entry.second.first == 2);
                MINI_CHECK(entry.second.second == 0);
            }

            MINI_CHECK(
                brep_acceptance::shell_vertex_links(result, shell) ==
                    brep_acceptance::VertexLinks::Matched
            );
        }

        MINI_CHECK(std::abs(result.volume_exact(1e-8) - 11 * Tolerance::PI / 6) < 1e-7);

        for (const BRepSolid& solid : result.m_solids) {
            BRep component = result;
            component.m_solids = {solid};

            MINI_CHECK(std::abs(component.volume_exact(1e-8) - 11 * Tolerance::PI / 12) < 1e-7);
        }

        for (const Point& point : {Point(-.25, 0, 0), Point(1.25, 0, 0)})
            MINI_CHECK(brep_classify::point(result, point, 1e-7) == brep_classify::State::Inside);

        for (const Point& point : {Point(.25, 0, 0), Point(.5, .25, .25), Point(.5, 1.1, 0)})
            MINI_CHECK(brep_classify::point(result, point, 1e-7) == brep_classify::State::Outside);

        for (const BRepEdge& edge : result.m_edges)
            if (!edge.degenerated)
                for (const BRepCurveOnSurface& relation : edge.pcurves)
                    for (int pc : {relation.curve_2d_index, relation.curve_2d_index_2})
                        if (pc >= 0) {
                            const NurbsCurve& world = result.m_curves_3d[edge.curve_3d_index]
                                .nurbs();
                            const NurbsCurve& uv = result.m_curves_2d[pc].nurbs();

                            MINI_CHECK(world.domain() == uv.domain());
                            MINI_CHECK(
                                curve_surface_intersection::same_parameter(
                                    world,
                                    uv,
                                    result.m_surfaces[relation.surface_index].nurbs(),
                                    1e-7
                                ) == curve_surface_intersection::ParameterMatch::Matched
                            );
                        }
    }

    MINI_CHECK(source.jsondump() == before);
}

/// Only the shells and solids may change, not the chain or the numbers.
MINI_TEST("BRepAssemble", "Material Shell Reconstruction Preserves Exact Boundary Chain") {
    const std::filesystem::path root = std::filesystem::path(__FILE__).parent_path().parent_path();
    const BRep source = BRep::file_json_load(
        (root / "tests/fixtures/native_sphere_xor_containment_boundary_target.json").string()
    );
    const nlohmann::ordered_json before = source.jsondump();
    std::vector<brep_assemble::FaceUse> faces;
    append_faces(faces, source, true);
    const BRep result = brep_assemble::assemble(faces, 1e-7);

    MINI_CHECK(result.is_solid());
    MINI_CHECK(result.solid_count() == 2);
    MINI_CHECK(result.shell_count() == 2);

    for (int face = 0; face < source.face_count(); ++face)
        MINI_CHECK(result.face_orientation(face) == source.face_orientation(face));

    const nlohmann::ordered_json after = result.jsondump();

    const std::vector<std::string> pools =
        {"surfaces", "curves_3d", "curves_2d", "vertices", "edges", "wires", "faces"};
    const std::vector<std::string> keys = {
        "control_points", "nurbsknots",  "nurbsknots_u", "nurbsknots_v", "order",
        "order_u",        "order_v",     "cv_count",     "cv_count_u",   "cv_count_v",
        "dimension",      "is_rational", "point",        "tolerance",    "curve_3d_index",
        "start_vertex",   "end_vertex",  "pcurves",      "degenerated",  "edges",
        "surface_index",  "wires"
    };

    for (const std::string& pool : pools) {
        MINI_CHECK(before.at(pool).size() == after.at(pool).size());

        for (size_t i = 0; i < before.at(pool).size(); ++i)
            for (const std::string& key : keys)
                if (before.at(pool).at(i).contains(key))
                    MINI_CHECK(before.at(pool).at(i).at(key) == after.at(pool).at(i).at(key));
    }

    for (const BRepSolid& solid : result.m_solids) {
        BRepShell boundary;
        std::map<int, std::pair<int, int>> edges;

        for (const BRepRef& shell : solid.shells)
            for (const BRepRef& face : result.m_shells[shell.index].faces) {
                const BRepOrientation orientation = brep_compose(
                    shell.orientation,
                    face.orientation
                );
                boundary.faces.push_back({face.index, orientation});

                for (const BRepRef& wire : result.m_faces[face.index].wires)
                    for (const BRepRef& edge : result.wire_edges(wire))
                        if (!result.m_edges[edge.index].degenerated) {
                            ++edges[edge.index].first;

                            if (brep_compose(orientation, edge.orientation) ==
                                BRepOrientation::Forward)
                                edges[edge.index].second += 1;
                            else
                                edges[edge.index].second += -1;
                        }
            }

        for (const std::pair<const int, std::pair<int, int>>& edge : edges) {
            MINI_CHECK(edge.second.first == 2);
            MINI_CHECK(edge.second.second == 0);
        }

        MINI_CHECK(
            brep_acceptance::shell_vertex_links(result, boundary) ==
                brep_acceptance::VertexLinks::Matched
        );
    }

    MINI_CHECK(source.jsondump() == before);
}

MINI_TEST("BRepAssemble", "Shells Apart Are Told By Their Boxes And A Cavity By Its Rays") {
    const BRep block = BRep::create_box(2, 2, 2);
    BRep beside = BRep::create_box(2, 2, 2);
    BRep within = BRep::create_box(1, 1, 1);
    beside.transform(Xform::translation(5, 0, 0));
    within.transform(Xform::translation(0.1, 0.2, 0.3));
    const BRep apart = block.boolean_union(beside);

    MINI_CHECK(apart.is_valid());
    MINI_CHECK(apart.is_solid());
    MINI_CHECK(apart.shell_count() == 2);
    MINI_CHECK(apart.solid_count() == 2);

    const BRep hollow = block.boolean_difference(within);

    MINI_CHECK(hollow.is_valid());
    MINI_CHECK(hollow.is_solid());
    MINI_CHECK(hollow.shell_count() == 2);
    MINI_CHECK(hollow.solid_count() == 1);
    MINI_CHECK(std::abs(apart.volume_exact() - 16.0) < 1e-9);
    MINI_CHECK(std::abs(hollow.volume_exact() - 7.0) < 1e-9);
}

MINI_TEST("BRepAssemble", "Shells Laid Along The Axes Are Oriented Off Their Seams") {
    const BRep block = BRep::create_box(4, 4, 4);
    const BRep bore = BRep::create_cylinder(0.5, 1);
    const BRep ball = BRep::create_sphere(0.2).transformed(Xform::translation(0, 0, 0.5));

    for (bool reverse : {false, true}) {
        std::vector<brep_assemble::FaceUse> alone;
        std::vector<brep_assemble::FaceUse> nested;
        append_faces(alone, bore, reverse);
        append_faces(nested, block, reverse);
        append_faces(nested, bore, !reverse);
        append_faces(nested, ball, reverse);
        const BRep cylinder = brep_assemble::assemble(alone);
        const BRep result = brep_assemble::assemble(nested);

        MINI_CHECK(cylinder.is_solid());
        MINI_CHECK(std::abs(cylinder.volume_exact() - Tolerance::PI / 4) < 1e-9);
        MINI_CHECK(result.is_solid());
        MINI_CHECK(result.shell_count() == 3);
        MINI_CHECK(result.solid_count() == 2);
        MINI_CHECK(
            std::abs(result.volume_exact() - (64 - Tolerance::PI / 4 + Tolerance::PI * 0.032 / 3)) <
                1e-9
        );
        MINI_CHECK(
            brep_classify::point(result, {0, 0.1, 0.5}, 1e-7) == brep_classify::State::Inside
        );
        MINI_CHECK(
            brep_classify::point(result, {0.4, 0, 0.5}, 1e-7) == brep_classify::State::Outside
        );
        MINI_CHECK(brep_classify::point(result, {1.5, 0, 0}, 1e-7) == brep_classify::State::Inside);
    }
}

}
