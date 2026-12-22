#include "brep.h"
#include "brep_acceptance.h"
#include "brep_check.h"
#include "brep_classify.h"
#include "brep_hollow_affine.h"
#include "brep_hollow_source_extension.h"
#include "brep_measure.h"
#include "brep_offset_inward.h"
#include "closest.h"
#include "curve_surface_intersection.h"
#include "mini_test.h"
#include "tolerance.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>

using namespace laika_cpp::mini_test;

namespace laika_cpp {
namespace {

/// The records of the edge pieces of a split.
nlohmann::ordered_json piece_records(const std::vector<split::EdgePiece>& pieces) {
    nlohmann::ordered_json records = nlohmann::ordered_json::array();

    for (const split::EdgePiece& piece : pieces)
        records.push_back({
            {"source_edge", piece.source_edge},
            {"section", piece.section},
            {"edge", piece.edge},
            {"first", piece.first},
            {"last", piece.last}
        });

    return records;
}

/// Adds the two supports and the curves and overlaps their faces share.
void add_sections(const brep_offset::InwardError& error, nlohmann::ordered_json& fixture) {
    if (error.first_support.face_count() == 0)
        return;

    fixture["first_support"] = error.first_support.jsondump();
    fixture["second_support"] = error.second_support.jsondump();
    fixture["section_complete"] = error.section_result.complete;
    fixture["section_failure"] = error.section_result.failure;
    fixture["candidate_sections"] = nlohmann::ordered_json::array();
    fixture["overlaps"] = nlohmann::ordered_json::array();

    for (const brep_section::FaceCurve& curve : error.section_result.curves)
        fixture["candidate_sections"].push_back({
            {"first_face", curve.first_face},
            {"second_face", curve.second_face},
            {"world", curve.world.jsondump()},
            {"first_pcurve", curve.first_pcurve.jsondump()},
            {"second_pcurve", curve.second_pcurve.jsondump()}
        });

    for (const brep_section::FaceOverlap& overlap : error.section_result.overlaps)
        fixture["overlaps"].push_back({
            {"first_face", overlap.first_face},
            {"second_face", overlap.second_face}
        });
}

/// Adds the support whose arrangement failed, with its cuts.
void add_arrangement(const brep_offset::InwardError& error, nlohmann::ordered_json& fixture) {
    if (error.support_index < 0)
        return;

    fixture["support_index"] = error.support_index;
    fixture["arrangement_tolerance"] = error.arrangement_tolerance;
    fixture["arrangement_support"] = error.arrangement_support.jsondump();
    fixture["arrangement_cuts"] = nlohmann::ordered_json::array();

    for (const split::FaceCut& cut : error.arrangement_cuts)
        fixture["arrangement_cuts"].push_back({
            {"section", cut.section},
            {"world", cut.world.jsondump()},
            {"pcurve", cut.pcurve.jsondump()}
        });
}

/// Adds the faces handed to the assembly.
void add_assembly(const brep_offset::InwardError& error, nlohmann::ordered_json& fixture) {
    if (error.assembly_parts.empty())
        return;

    fixture["assembly_inputs"] = nlohmann::ordered_json::array();

    for (size_t i = 0; i < error.assembly_parts.size(); ++i) {
        const split::FaceSplit& part = error.assembly_parts[i];
        fixture["assembly_inputs"].push_back({
            {"brep", part.brep.jsondump()},
            {"face", error.assembly_faces.at(i)},
            {"reversed", false},
            {"operand", -1},
            {"pieces", piece_records(part.edges)}
        });
    }
}

/// All an inward failure tells.
nlohmann::ordered_json hollow_failure(const brep_offset::InwardError& error, double tolerance) {
    nlohmann::ordered_json fixture = {
        {"failure", error.what()},
        {"stage", error.stage},
        {"tolerance", tolerance},
        {"source_edge", error.source_edge},
        {"source_vertex", error.source_vertex},
        {"source_face", error.source_face},
        {"candidate_faces", error.candidate_faces},
        {"source_faces", error.source_faces},
        {"section_edges", error.section_edges},
        {"surfaces", nlohmann::ordered_json::array()},
        {"sections", nlohmann::ordered_json::array()}
    };

    for (const NurbsSurface& surface : error.surfaces)
        fixture["surfaces"].push_back(surface.jsondump());

    for (size_t i = 0; i < error.curves.size(); ++i)
        fixture["sections"].push_back({
            {"world", error.curves[i].jsondump()},
            {"first_pcurve", error.first_pcurves.at(i).jsondump()},
            {"second_pcurve", error.second_pcurves.at(i).jsondump()}
        });

    add_sections(error, fixture);
    add_arrangement(error, fixture);
    add_assembly(error, fixture);

    if (error.partition.face_count() > 0) {
        fixture["partition"] = error.partition.jsondump();
        fixture["pieces"] = piece_records(error.pieces);
    }

    return fixture;
}

/// Writes a text to a new folder; throws, naming what it writes, when any step fails.
void write_capture(
    const std::filesystem::path& capture,
    const std::string& file,
    const std::string& bytes,
    const std::string& what
) {
    if (!std::filesystem::create_directory(capture))
        throw std::runtime_error("Hollow " + what + " already exists");

    std::ofstream output(capture / file, std::ios::binary);

    if (!output || !output.write(bytes.data(), static_cast<std::streamsize>(bytes.size())))
        throw std::runtime_error("Cannot write hollow " + what);

    output.flush();

    if (!output)
        throw std::runtime_error("Cannot flush hollow " + what);

    output.close();

    if (!output)
        throw std::runtime_error("Cannot close hollow " + what);
}

/// The time now as a text, to tell one capture from the next.
std::string time_stamp() {
    return std::to_string(std::chrono::system_clock::now().time_since_epoch().count());
}

/// Writes a hollow solid and its source to the folder the environment names, if any.
void observe_result(
    const BRep& source,
    const BRep& result,
    const std::vector<int>& openings,
    double thickness,
    const std::string& label
) {
    if (std::getenv("LAIKA_HOLLOW_RESULT_OBSERVATION") == nullptr)
        return;

    const std::string path = std::getenv("LAIKA_HOLLOW_RESULT_OBSERVATION");

    if (path.empty())
        return;

    const nlohmann::ordered_json witness = {
        {"label", label},
        {"source", source.jsondump()},
        {"result", result.jsondump()},
        {"openings", openings},
        {"thickness", thickness},
        {"tolerance", 1e-7}
    };
    const std::filesystem::path folder(path);
    std::filesystem::create_directories(folder);
    write_capture(
        folder / (label + "-" + time_stamp()),
        "result.json",
        witness.dump() + "\n",
        "result observation"
    );
}

/// Writes a failure to hollow a solid to a file; reports when that fails too.
void capture_failure(
    const brep_offset::InwardError& error,
    const BRep& source,
    const std::vector<int>& openings,
    double thickness,
    const std::string& label
) {
    try {
        nlohmann::ordered_json fixture = hollow_failure(error, 1e-7);
        fixture["source"] = source.jsondump();
        fixture["openings"] = openings;
        fixture["thickness"] = thickness;
        const std::filesystem::path root = "build/native-geometry-tests/hollow-failures";
        const std::filesystem::path folder = root / label;
        std::filesystem::create_directories(folder);
        write_capture(
            folder / time_stamp(),
            "failure.json",
            fixture.dump(2),
            "failure capture"
        );
    } catch (const std::exception& capture_error) {
        std::cerr << "Hollow failure capture: " << capture_error.what() << '\n';
    }
}

/// A solid hollowed; its result or its failure is written to a file.
BRep captured_hollow(
    const BRep& source,
    const std::vector<int>& openings,
    double thickness,
    const std::string& label
) {
    try {
        const BRep result = source.hollow(openings, thickness);
        observe_result(
            source,
            result,
            openings,
            thickness,
            label
        );

        return result;
    } catch (const brep_offset::InwardError& error) {
        capture_failure(
            error,
            source,
            openings,
            thickness,
            label
        );
        throw;
    }
}

/// Checks one sound solid whose edges match their parameter curves.
void hollow_boundary(const BRep& shape) {
    MINI_CHECK(shape.is_valid());
    MINI_CHECK(shape.is_solid());
    MINI_CHECK(shape.solid_count() == 1);

    for (const BRepShell& shell : shape.m_shells)
        MINI_CHECK(
            brep_acceptance::shell_vertex_links(shape, shell) ==
                brep_acceptance::VertexLinks::Matched
        );

    for (const BRepEdge& edge : shape.m_edges)
        for (const BRepCurveOnSurface& relation : edge.pcurves)
            for (int pc : {relation.curve_2d_index, relation.curve_2d_index_2})
                if (pc >= 0)
                    MINI_CHECK(
                        curve_surface_intersection::same_parameter(
                            shape.m_curves_3d[edge.curve_3d_index].nurbs(),
                            shape.m_curves_2d[pc].nurbs(),
                            shape.m_surfaces[relation.surface_index].nurbs(),
                            1e-7
                        ) == curve_surface_intersection::ParameterMatch::Matched
                    );
}

/// A point lifted by a saddle over the xy plane.
Point lifted(const Point& point) {
    return Point(point[0], point[1], point[2] + .125 * point[0] * point[1]);
}

/// The distance from a point to the nearest edge of a wire.
double wire_distance(const BRep& result, const BRepRef& wire, const Point& point) {
    double distance = std::numeric_limits<double>::infinity();

    for (const BRepRef& use : result.wire_edges(wire)) {
        const BRepEdge& edge = result.m_edges[use.index];

        MINI_CHECK(!edge.degenerated);
        MINI_CHECK(edge.curve_3d_index >= 0);

        if (edge.degenerated || edge.curve_3d_index < 0)
            continue;

        const NurbsCurve& curve = result.m_curves_3d[edge.curve_3d_index].nurbs();
        distance = std::min(distance, Closest::curve_point(curve, point).second);
    }

    return distance;
}

/// A box whose top and bottom are saddles.
BRep hollow_warped_box() {
    BRep result = BRep::create_box(2, 2, 2);

    for (BRepVertex& vertex : result.m_vertices)
        vertex.point = lifted(vertex.point);

    for (Curve& curve_ : result.m_curves_3d) {
        NurbsCurve curve = curve_.nurbs();

        for (int i = 0; i < curve.cv_count(); ++i)
            MINI_CHECK(curve.set_cv(i, lifted(curve.get_cv(i))));

        curve_ = curve;
    }

    for (Surface& surface_ : result.m_surfaces) {
        NurbsSurface surface = surface_.nurbs();

        for (int i = 0; i < surface.cv_count(0); ++i)
            for (int j = 0; j < surface.cv_count(1); ++j)
                MINI_CHECK(surface.set_cv(i, j, lifted(surface.get_cv(i, j))));

        surface_ = surface;
    }

    hollow_boundary(result);

    return result;
}

/// A solid under construction with its edges by their corners.
struct Prism {
    BRep brep;
    std::map<std::pair<int, int>, int> edges;
    std::vector<BRepRef> faces;
};

/// Forward or reversed.
BRepOrientation orientation_of(bool forward) {
    if (forward)
        return BRepOrientation::Forward;

    return BRepOrientation::Reversed;
}

/// The straight edge between two corners, made when it is not there yet.
int edge_between(Prism& prism, int first, int last) {
    const std::pair<int, int> key = std::minmax(first, last);

    if (!prism.edges.count(key)) {
        const NurbsCurve curve = NurbsCurve::create(
            false,
            1,
            {prism.brep.m_vertices[first].point, prism.brep.m_vertices[last].point}
        );
        prism.edges[key] = prism.brep.add_edge(prism.brep.add_curve_3d(curve), first, last);
    }

    return prism.edges.at(key);
}

/// Adds a face on a bilinear surface, sharing the edges already there.
void append_face(
    Prism& prism,
    const std::vector<Point>& controls,
    const std::vector<int>& vertices,
    const std::vector<Point>& uv,
    BRepOrientation orientation
) {
    const int support = prism.brep.add_surface(
        NurbsSurface::create(
            false,
            false,
            1,
            1,
            2,
            2,
            controls
        )
    );
    std::vector<BRepRef> uses;

    for (size_t i = 0; i < vertices.size(); ++i) {
        const size_t next = (i + 1) % vertices.size();
        const int first = vertices[i];
        const int last = vertices[next];
        const int edge = edge_between(prism, first, last);
        const bool forward = prism.brep.m_edges[edge].start_vertex == first;
        std::vector<Point> ends = {uv[i], uv[next]};

        if (!forward)
            std::swap(ends[0], ends[1]);

        const NurbsCurve pc = NurbsCurve::create(false, 1, ends);
        prism.brep.add_pcurve(edge, support, prism.brep.add_curve_2d(pc));
        uses.push_back({edge, orientation_of(forward)});
    }

    const int face = prism.brep.add_face(
        support,
        {{prism.brep.add_wire(uses), BRepOrientation::Forward}}
    );
    prism.faces.push_back({face, orientation});
}

/// A prism over an L.
BRep hollow_concave_prism() {
    const std::vector<Point> profile =
        {{0, 0, 0}, {2, 0, 0}, {2, 1, 0}, {1, 1, 0}, {1, 2, 0}, {0, 2, 0}};
    Prism prism;

    for (double z : {0.0, 2.0})
        for (const Point& point : profile)
            prism.brep.add_vertex({point[0], point[1], z});

    for (int cap = 0; cap < 2; ++cap) {
        const double z = 2.0 * cap;
        std::vector<int> vertices;
        std::vector<Point> uv;

        for (int i = 0; i < 6; ++i) {
            vertices.push_back(i + 6 * cap);
            uv.push_back({profile[i][0] * .5, profile[i][1] * .5, 0});
        }

        append_face(
            prism,
            {{0, 0, z}, {0, 2, z}, {2, 0, z}, {2, 2, z}},
            vertices,
            uv,
            orientation_of(cap == 1)
        );
    }

    for (int i = 0; i < 6; ++i) {
        const int next = (i + 1) % 6;
        const Point& a = profile[i];
        const Point& b = profile[next];
        append_face(
            prism,
            {a, {a[0], a[1], 2}, b, {b[0], b[1], 2}},
            {i, next, next + 6, i + 6},
            {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}},
            BRepOrientation::Forward
        );
    }

    prism.brep.add_solid({{prism.brep.add_shell(prism.faces), BRepOrientation::Forward}});

    return prism.brep;
}

}

/// A box open on one side, with a rim round its mouth.
MINI_TEST("BRep Native Hollow", "Original Solid With Opening Contract") {
    const BRep box = BRep::create_box(2, 2, 2);
    const BRep hollow = captured_hollow(
        box,
        {0},
        -.2,
        "original-box"
    );
    hollow_boundary(hollow);

    MINI_CHECK(hollow.shell_count() == 1);
    MINI_CHECK(hollow.face_count() == 11);
    MINI_CHECK(std::abs(hollow.volume_exact() - (8 - 1.6 * 1.6 * 1.8)) < 1e-5);
    MINI_CHECK(brep_classify::point(hollow, {0, 0, 0}, 1e-7) == brep_classify::State::Outside);

    int rims = 0;

    for (const BRepFace& face : hollow.m_faces)
        rims += face.wires.size() == 2;

    MINI_CHECK(rims == 1);
}

/// A box open through both of its curved faces.
MINI_TEST("BRep Native Hollow", "Two Curved Opening Rims") {
    const BRep source = hollow_warped_box();
    std::vector<int> openings;

    for (int face = 0; face < source.face_count(); ++face)
        if (!source.m_surfaces[source.m_faces[face].surface_index].nurbs().is_planar())
            openings.push_back(face);

    MINI_CHECK(openings.size() == 2);

    const BRep hollow = captured_hollow(
        source,
        openings,
        -.2,
        "curved-two-mouths"
    );
    hollow_boundary(hollow);

    MINI_CHECK(hollow.shell_count() == 1);
    MINI_CHECK(std::abs(hollow.volume_exact() - (8 - 1.6 * 1.6 * 2)) < 1e-5);

    int curved_rims = 0;

    for (const BRepFace& face : hollow.m_faces)
        curved_rims += face.wires.size() == 2 &&
            !hollow.m_surfaces[face.surface_index].nurbs().is_planar();

    MINI_CHECK(curved_rims == 2);
}

/// A box open on a flat side keeps its curved walls.
MINI_TEST("BRep Native Hollow", "Curved Retained Walls") {
    const BRep source = hollow_warped_box();
    int opening = -1;

    for (int face = 0; face < source.face_count(); ++face)
        if (source.m_surfaces[source.m_faces[face].surface_index].nurbs().is_planar()) {
            opening = face;
            break;
        }

    MINI_CHECK(opening >= 0);

    const BRep hollow = captured_hollow(
        source,
        {opening},
        -.1,
        "curved-retained-walls"
    );
    hollow_boundary(hollow);

    MINI_CHECK(hollow.shell_count() == 1);

    const double volume = hollow.volume_exact();

    MINI_CHECK(volume > 0);
    MINI_CHECK(volume < 8);

    int curved = 0;

    for (const NurbsSurface& surface : nurbs(hollow.m_surfaces))
        curved += !surface.is_planar();

    MINI_CHECK(curved >= 4);
}

/// With no opening the inner solid is left; bad faces and thicknesses are refused.
MINI_TEST("BRep Native Hollow", "No Closing Faces And Original Argument Validation") {
    const BRep source = BRep::create_box(2, 2, 2);
    const BRep cavity = source.hollow({}, -.2);
    hollow_boundary(cavity);

    MINI_CHECK(cavity.shell_count() == 1);
    MINI_CHECK(std::abs(cavity.volume_exact() - (1.6 * 1.6 * 1.6)) < 1e-5);

    bool invalid_index = false;

    try {
        source.hollow({source.face_count()}, -.2);
    } catch (const std::out_of_range&) {
        invalid_index = true;
    }

    MINI_CHECK(invalid_index);

    for (double value :
        {0.0, std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()}) {
        bool invalid_thickness = false;

        try {
            source.hollow({0}, value);
        } catch (const std::invalid_argument&) {
            invalid_thickness = true;
        }

        MINI_CHECK(invalid_thickness);
    }
}

/// Domains far from the unit square leave the mouth where it was.
MINI_TEST("BRep Native Hollow", "Affine Opening Chart Keeps Physical Mouth") {
    BRep source = BRep::create_box(2, 2, 2);

    for (Surface& surface_ : source.m_surfaces) {
        NurbsSurface surface = surface_.nurbs();
        const std::pair<double, double> u = surface.domain(0);
        const std::pair<double, double> v = surface.domain(1);

        MINI_CHECK(surface.set_domain(0, 1024 + 8 * u.first, 1024 + 8 * u.second));
        MINI_CHECK(surface.set_domain(1, -32 + .125 * v.first, -32 + .125 * v.second));

        surface_ = surface;
    }

    for (Curve2d& pc_ : source.m_curves_2d) {
        NurbsCurve pc = pc_.nurbs();

        for (int i = 0; i < pc.cv_count(); ++i) {
            pc.cv(i)[0] = 1024 * pc.weight(i) + 8 * pc.cv(i)[0];
            pc.cv(i)[1] = -32 * pc.weight(i) + .125 * pc.cv(i)[1];
        }

        pc_ = pc;
    }

    hollow_boundary(source);
    const BRep hollow = captured_hollow(
        source,
        {0},
        -.2,
        "affine-opening-chart"
    );
    hollow_boundary(hollow);

    MINI_CHECK(std::abs(hollow.volume_exact() - 3.392) < 1e-5);
}

/// Parameter curves of two dimensions serve, with weights or without.
MINI_TEST("BRep Native Hollow", "Two Dimensional Rational And Polynomial Mouth Charts") {
    for (bool rational : {false, true}) {
        BRep source = BRep::create_box(2, 2, 2);

        for (Curve2d& original_ : source.m_curves_2d) {
            NurbsCurve original = original_.nurbs();
            NurbsCurve pc(
                2,
                rational,
                original.degree() + 1,
                original.cv_count()
            );
            pc.m_nurbsknot = original.m_nurbsknot;

            for (int i = 0; i < pc.cv_count(); ++i) {
                const Point point = original.get_cv(i);
                double weight;

                if (rational)
                    weight = 2.0;
                else
                    weight = 1.0;

                pc.cv(i)[0] = point[0] * weight;
                pc.cv(i)[1] = point[1] * weight;

                if (rational)
                    pc.cv(i)[2] = weight;
            }

            MINI_CHECK(pc.dimension() == 2);
            MINI_CHECK(pc.is_rational() == rational);

            original = std::move(pc);
            original_ = original;
        }

        hollow_boundary(source);
        std::string label = "dimension2-polynomial";

        if (rational)
            label = "dimension2-rational";

        const BRep result = captured_hollow(
            source,
            {0},
            -.2,
            label
        );
        hollow_boundary(result);

        MINI_CHECK(std::abs(result.volume_exact() - 3.392) < 1e-5);
    }
}

/// A line is straight in its parameter only while its weights are equal.
MINI_TEST("BRep Native Hollow", "Affine Pcurve Requires Constant Weight Parameter Law") {
    NurbsCurve curve(
        2,
        true,
        2,
        2
    );
    curve.m_nurbsknot = {0, 1};
    curve.cv(0)[0] = 0;
    curve.cv(0)[1] = 0;
    curve.cv(0)[2] = 2;
    curve.cv(1)[0] = 2;
    curve.cv(1)[1] = 0;
    curve.cv(1)[2] = 2;

    MINI_CHECK(curve.is_valid());
    MINI_CHECK(curve.point_at(.5).distance({.5, 0, 0}) < 1e-15);
    MINI_CHECK(brep_hollow::affine_working::straight_pcurve(curve));

    curve.cv(1)[0] = 3;
    curve.cv(1)[2] = 3;

    MINI_CHECK(curve.is_valid());
    MINI_CHECK(curve.point_at(.5).distance({.6, 0, 0}) < 1e-15);
    MINI_CHECK(!brep_hollow::affine_working::straight_pcurve(curve));
}

/// Curved walls, moved domains and weighted curves at once keep the wall thickness at the mouth.
MINI_TEST("BRep Native Hollow", "Curved Walls Affine Two Dimensional Rational Mouth") {
    const double tolerance = 1e-7;
    const double thickness = 0.1;
    BRep source = hollow_warped_box();
    int opening = -1;

    for (int face = 0; face < source.face_count(); ++face) {
        const NurbsSurface& surface = source.m_surfaces[source.m_faces[face].surface_index].nurbs();
        bool plane = true;

        for (int i = 0; i < surface.cv_count(0); ++i)
            for (int j = 0; j < surface.cv_count(1); ++j)
                plane = plane && surface.get_cv(i, j)[0] == -1;

        if (plane)
            opening = face;
    }

    MINI_CHECK(opening >= 0);

    if (opening < 0)
        return;

    for (Surface& surface_ : source.m_surfaces) {
        NurbsSurface surface = surface_.nurbs();
        const std::pair<double, double> u = surface.domain(0);
        const std::pair<double, double> v = surface.domain(1);

        MINI_CHECK(surface.set_domain(0, 1024 + 8 * u.first, 1024 + 8 * u.second));
        MINI_CHECK(surface.set_domain(1, -32 + 0.125 * v.first, -32 + 0.125 * v.second));

        surface_ = surface;
    }

    for (Curve2d& original_ : source.m_curves_2d) {
        NurbsCurve original = original_.nurbs();
        NurbsCurve curve(
            2,
            true,
            original.degree() + 1,
            original.cv_count()
        );
        curve.m_nurbsknot = original.m_nurbsknot;

        for (int i = 0; i < curve.cv_count(); ++i) {
            const Point point = original.get_cv(i);

            MINI_CHECK(curve.set_cv_4d(
                i,
                2 * (1024 + 8 * point[0]),
                2 * (-32 + 0.125 * point[1]),
                0,
                2
            ));
        }

        original = std::move(curve);
        original_ = original;
    }

    hollow_boundary(source);
    const nlohmann::ordered_json original = source.jsondump();
    const BRep result = captured_hollow(
        source,
        {opening},
        -thickness,
        "curved-affine-rational-mouth"
    );

    MINI_CHECK(source.jsondump() == original);

    hollow_boundary(result);

    MINI_CHECK(result.shell_count() == 1);

    const double volume = result.volume_exact();

    MINI_CHECK(volume > 0);
    MINI_CHECK(volume < 8);

    int rim = -1;
    int rims = 0;

    for (int face = 0; face < result.face_count(); ++face) {
        if (result.m_faces[face].wires.size() != 2)
            continue;

        const NurbsSurface& surface = result.m_surfaces[result.m_faces[face].surface_index].nurbs();
        bool plane = true;

        for (int i = 0; i < surface.cv_count(0); ++i)
            for (int j = 0; j < surface.cv_count(1); ++j)
                plane = plane && std::abs(surface.get_cv(i, j)[0] + 1) <= tolerance;

        if (plane) {
            rim = face;
            ++rims;
        }
    }

    MINI_CHECK(rims == 1);

    if (rim < 0)
        return;

    const BRepRef& outer = result.m_faces[rim].wires[0];
    const BRepRef& inner = result.m_faces[rim].wires[1];

    for (const BRepRef& use : source.wire_edges(source.m_faces[opening].wires[0])) {
        const NurbsCurve& curve = source.m_curves_3d[source.m_edges[use.index].curve_3d_index]
            .nurbs();

        for (double fraction : {0.0, 0.5, 1.0})
            MINI_CHECK(
                wire_distance(
                    result,
                    outer,
                    curve.point_at(
                        curve.domain_start() +
                            fraction * (curve.domain_end() - curve.domain_start())
                    )
                ) <= tolerance
            );
    }

    double minimum_y = std::numeric_limits<double>::infinity();
    double maximum_y = -minimum_y;

    for (const BRepRef& use : result.wire_edges(inner)) {
        const NurbsCurve& curve = result.m_curves_3d[result.m_edges[use.index].curve_3d_index]
            .nurbs();

        for (int i = 0; i < curve.cv_count(); ++i)
            MINI_CHECK(std::abs(curve.get_cv(i)[0] + 1) <= tolerance);

        for (const Point& point : {curve.point_at_start(), curve.point_at_end()}) {
            minimum_y = std::min(minimum_y, point[1]);
            maximum_y = std::max(maximum_y, point[1]);
        }
    }

    MINI_CHECK(std::abs(minimum_y + 1 - thickness) <= tolerance);
    MINI_CHECK(std::abs(maximum_y - 1 + thickness) <= tolerance);

    const double normal_length = std::sqrt(1 + 0.125 * 0.125);

    for (double side : {-1.0, 1.0}) {
        const Point foot(-1, 0, side);
        const Point displaced(
            -1,
            -side * thickness * 0.125 / normal_length,
            side * (1 - thickness / normal_length)
        );

        MINI_CHECK(std::abs(displaced.distance(foot) - thickness) <= tolerance);
        MINI_CHECK(wire_distance(result, inner, displaced) <= tolerance);
    }

    MINI_CHECK(brep_classify::point(result, {0, 0, 0}, tolerance) == brep_classify::State::Outside);
    MINI_CHECK(
        brep_classify::point(result, {-0.95, 0, 0}, tolerance) == brep_classify::State::Outside
    );
    MINI_CHECK(
        brep_classify::point(result, {0.95, 0, 0}, tolerance) == brep_classify::State::Inside
    );
    MINI_CHECK(
        brep_classify::point(result, {0, 0.95, 0}, tolerance) == brep_classify::State::Inside
    );
}

/// A face that cannot be extended is left as it was.
MINI_TEST("BRep Native Hollow", "Unsupported Source Extension Preserves Working Face") {
    const BRep source = hollow_warped_box();
    const nlohmann::ordered_json original = source.jsondump();
    int curved = -1;

    for (int face = 0; face < source.face_count(); ++face)
        if (!source.m_surfaces[source.m_faces[face].surface_index].nurbs().is_planar()) {
            curved = face;
            break;
        }

    MINI_CHECK(curved >= 0);

    if (curved < 0)
        return;

    const brep_offset::OffsetFace support = brep_offset::displaced_face(
        source,
        curved,
        0,
        1e-7 * 0.125
    );

    for (bool rational : {false, true}) {
        brep_offset::OffsetFace working = support;

        if (rational) {
            MINI_CHECK(
                edit(working.brep.m_surfaces[working.brep.m_faces[0].surface_index])->to_rational()
            );
        }

        MINI_CHECK(working.brep.is_valid());

        const nlohmann::ordered_json before = working.brep.jsondump();
        const std::map<int, int> ancestry = working.edges;

        double thickness = -2;

        if (rational)
            thickness = -0.1;

        MINI_CHECK(!brep_hollow::source_working::prepare(
            source,
            working,
            thickness,
            1e-7 * 0.125
        ));
        MINI_CHECK(working.brep.jsondump() == before);
        MINI_CHECK(working.edges == ancestry);
        MINI_CHECK(working.source == support.source);
        MINI_CHECK(source.jsondump() == original);
    }
}

/// The mouth at y = 1, and a cavity that rounds the inner edge at (1, 1).
MINI_TEST("BRep Native Hollow", "Concave Prism Physical Semicylinder Mouth") {
    const BRep source = hollow_concave_prism();
    const nlohmann::ordered_json original = source.jsondump();
    const double tolerance = 1e-7;

    for (double h : {.1, .2}) {
        const BRep result = captured_hollow(
            source,
            {4},
            -h,
            "concave-context-prism"
        );

        MINI_CHECK(source.jsondump() == original);

        hollow_boundary(result);
        const double area = 3 - 7 * h + (4 - Tolerance::HALF_PI) * h * h;
        const double expected = 6 - (2 - 2 * h) * area;
        const double actual = result.volume_exact(tolerance * .1);

        MINI_CHECK(actual > 0);
        MINI_CHECK(expected > 0);
        MINI_CHECK(std::abs(actual - expected) <= tolerance * std::max(1., expected));

        const std::vector<Point> outside = {
            Point(.5, 1.5, 1),
            Point(1.5, .5, 1),
            Point(1.5, 1.5, 1),
            Point(1 + .8 * h, 1 - .8 * h, 1),
            Point(1 - 1.1 * h, 1.2, 1)
        };
        const std::vector<Point> inside =
            {Point(1 + .6 * h, 1 - .6 * h, 1), Point(1 - .5 * h, 1.2, 1), Point(.5, h * .5, 1)};

        for (const Point& p : outside)
            MINI_CHECK(brep_classify::point(result, p, tolerance) == brep_classify::State::Outside);

        for (const Point& p : inside)
            MINI_CHECK(brep_classify::point(result, p, tolerance) == brep_classify::State::Inside);

        int mouths = 0;

        for (int face = 0; face < result.face_count(); ++face) {
            const BRepFace& f = result.m_faces[face];

            if (f.wires.size() != 2)
                continue;

            const NurbsSurface& surface = result.m_surfaces[f.surface_index].nurbs();
            bool plane = true;

            for (int i = 0; i < surface.cv_count(0); ++i)
                for (int j = 0; j < surface.cv_count(1); ++j)
                    plane = plane && std::abs(surface.get_cv(i, j)[1] - 1) <= tolerance;

            if (!plane)
                continue;

            ++mouths;

            for (int loop = 0; loop < 2; ++loop) {
                const double inset = loop * h;
                double xmin = 1e100;
                double xmax = -1e100;
                double zmin = 1e100;
                double zmax = -1e100;

                for (const BRepRef& use : result.wire_edges(f.wires[loop])) {
                    const BRepEdge& edge = result.m_edges[use.index];
                    const NurbsCurve& world = result.m_curves_3d[edge.curve_3d_index].nurbs();

                    MINI_CHECK(world.is_linear(tolerance));

                    for (int i = 0; i < world.cv_count(); ++i) {
                        const Point p = world.get_cv(i);

                        MINI_CHECK(std::abs(p[1] - 1) <= tolerance);

                        xmin = std::min(xmin, p[0]);
                        xmax = std::max(xmax, p[0]);
                        zmin = std::min(zmin, p[2]);
                        zmax = std::max(zmax, p[2]);
                    }
                }

                MINI_CHECK(std::abs(xmin - (1 + inset)) <= tolerance);
                MINI_CHECK(std::abs(xmax - (2 - inset)) <= tolerance);
                MINI_CHECK(std::abs(zmin - inset) <= tolerance);
                MINI_CHECK(std::abs(zmax - (2 - inset)) <= tolerance);
            }
        }

        MINI_CHECK(mouths == 1);
    }
}

}

/// A patch ends where asked, though a + (b - a) does not give b back.
MINI_TEST("BRep Native Hollow Context", "Bilinear Working Patch Keeps Prescribed Raw Ends") {
    using namespace laika_cpp;

    const std::array<double, 4> rectangle =
        {-1.2000000000000013, 1.200000000000002, -0.10000000000000009, 1.1000000000000012};
    MINI_CHECK(rectangle[0] + (rectangle[1] - rectangle[0]) != rectangle[1]);

    const NurbsSurface plane = NurbsSurface::create(
        false,
        false,
        1,
        1,
        2,
        2,
        {{.8, 1, 0}, {.8, 1, 2}, {.8, 2, 0}, {.8, 2, 2}}
    );
    brep_hollow::affine_working::Frame frame;

    MINI_CHECK(brep_hollow::affine_working::exact_frame(plane, frame));

    const NurbsSurface extended = brep_hollow::affine_working::enlarged_surface(
        plane,
        frame,
        rectangle,
        1.25e-8
    );

    MINI_CHECK(extended.is_valid());
    MINI_CHECK(extended.domain(0) == std::make_pair(rectangle[0], rectangle[1]));
    MINI_CHECK(extended.domain(1) == std::make_pair(rectangle[2], rectangle[3]));

    for (double u : {rectangle[0], 0.0, rectangle[1]})
        for (double v : {rectangle[2], 0.5, rectangle[3]})
            MINI_CHECK(extended.point_at(u, v).distance(Point(.8, 1 + u, 2 * v)) < 1e-12);
}

/// A box hollowed outward with sharp edges, and a cone open at its base.
MINI_TEST("BRep Native Hollow", "Outward Sharp And Cone Open Base") {
    using namespace laika_cpp;

    const BRep box = BRep::create_box(10.0, 8.0, 6.0);
    int top = -1;

    for (int f = 0; f < box.face_count(); ++f) {
        const Surface& s = box.m_surfaces[box.m_faces[f].surface_index];

        if (s.point_at(0.5, 0.5)[2] > 2.9)
            top = f;
    }

    MINI_CHECK(top >= 0);

    const BRep out_sharp = box.hollow(
        {top},
        1.0,
        1e-7,
        true
    );

    MINI_CHECK(out_sharp.is_solid());
    MINI_CHECK(brep_check::check(out_sharp).valid());
    MINI_CHECK(std::abs(out_sharp.volume_exact() - (12.0 * 10.0 * 7.0 - 10.0 * 8.0 * 6.0)) <= 1e-6);

    const BRep cone = BRep::create_cone(3.0, 4.0);
    int base = -1;

    for (int f = 0; f < cone.face_count(); ++f)
        if (cone.m_surfaces[cone.m_faces[f].surface_index].kind() == Surface::Kind::Plane)
            base = f;

    MINI_CHECK(base >= 0);

    const BRep cone_shell = cone.hollow(
        {base},
        -1.0,
        1e-7,
        true
    );

    MINI_CHECK(cone_shell.is_solid());
    MINI_CHECK(brep_check::check(cone_shell).valid());

    const double h_in = 4.0 - 5.0 / 3.0;
    const double r_in = 0.75 * h_in;
    const double expected = (Tolerance::PI / 3.0) * (9.0 * 4.0 - r_in * r_in * h_in);

    MINI_CHECK(std::abs(cone_shell.volume_exact() - expected) <= 1e-4);
}
