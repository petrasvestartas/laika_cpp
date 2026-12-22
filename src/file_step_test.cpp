#include "mini_test.h"
#include "bop.h"
#include "brep_check.h"
#include "brep_sweep.h"
#include "file_step.h"
#include "nurbscurve.h"
#include "nurbssurface.h"
#include "nurbssurface_trimmed.h"
#include "remesh_nurbssurface_grid.h"
#include "brep.h"
#include "brep_measure.h"
#include "brep_acceptance.h"
#include "brep_classify.h"
#include "curve_self_intersection.h"
#include "curve_surface_intersection.h"
#include <algorithm>
#include "tolerance.h"
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <numbers>
#include <sstream>
#include <string>
#include <vector>

using namespace laika_cpp::mini_test;

namespace laika_cpp {

    /// Path of a file in the serialization folder, created when missing.
    static std::string serialization_path(const std::string& name) {

        std::filesystem::create_directories("serialization");

        return "serialization/" + name;
    }

    /// STEP BReps as the NURBS their consumers read.
    static std::vector<BRep> nurbs_breps(std::vector<BRep> breps) {
        for (BRep& b : breps)
            b = b.as_nurbs();
        return breps;
    }

    MINI_TEST("FileStep", "NurbsCurve Round Trip") {
        // using laika_cpp::NurbsCurve;
        // using laika_cpp::Point;
        // using laika_cpp::file_step;

        const std::string path = serialization_path("test_step_nurbscurve.step");
        const std::vector<Point> pts = {
            Point(0, 0, 0),
            Point(1, 2, 0),
            Point(2, 2, 0),
            Point(3, 0, 0),
        };
        const NurbsCurve nc = NurbsCurve::create(false, 3, pts);

        MINI_CHECK(nc.is_valid());
        MINI_CHECK(nc.degree() == 3);
        MINI_CHECK(nc.cv_count() == 4);

        MINI_CHECK(file_step::write_file_step_nurbscurves({nc}, path));
        MINI_CHECK(!file_step::write_file_step_nurbscurves({nc}, serialization_path("missing/test_step_nurbscurve.step")));
        MINI_CHECK(std::filesystem::exists(path));

        const std::vector<NurbsCurve> curves = file_step::read_file_step_nurbscurves(path);

        MINI_CHECK(curves.size() >= 1);

        const NurbsCurve& back = curves[0];

        MINI_CHECK(back.is_valid());
        MINI_CHECK(back.degree() == 3);
        MINI_CHECK(back.cv_count() == 4);
        MINI_CHECK(back.m_is_rat == 0);

        const std::vector<double> kn_orig = nc.get_nurbsknots();
        const std::vector<double> kn_back = back.get_nurbsknots();

        MINI_CHECK(kn_orig.size() == kn_back.size());

        for (size_t i = 0; i < kn_orig.size() && i < kn_back.size(); i++)
            MINI_CHECK(std::abs(kn_orig[i] - kn_back[i]) < 1e-10);

        for (int i = 0; i < 4; i++) {
            const Point p_orig = nc.get_cv(i);
            const Point p_back = back.get_cv(i);

            MINI_CHECK(std::abs(p_orig[0] - p_back[0]) < 1e-10);
            MINI_CHECK(std::abs(p_orig[1] - p_back[1]) < 1e-10);
            MINI_CHECK(std::abs(p_orig[2] - p_back[2]) < 1e-10);
        }

        std::filesystem::remove(path);
    }

    MINI_TEST("FileStep", "NurbsCurve Rational Round Trip") {
        // using laika_cpp::NurbsCurve;
        // using laika_cpp::file_step;

        const std::string path = serialization_path("test_step_nurbscurve_rat.step");
        NurbsCurve nc(3, true, 3, 3);
        const double w_mid = std::cos(Tolerance::PI / 4.0);
        nc.m_nurbsknot = {0.0, 0.0, 1.0, 1.0};
        double* cv = nc.cv_array();
        cv[0] = 1.0;
        cv[1] = 0.0;
        cv[2] = 0.0;
        cv[3] = 1.0;
        cv[4] = w_mid * 1.0;
        cv[5] = w_mid * 1.0;
        cv[6] = 0.0;
        cv[7] = w_mid;
        cv[8] = 0.0;
        cv[9] = 1.0;
        cv[10] = 0.0;
        cv[11] = 1.0;

        MINI_CHECK(nc.is_valid());
        MINI_CHECK(nc.degree() == 2);
        MINI_CHECK(nc.cv_count() == 3);
        MINI_CHECK(nc.m_is_rat == 1);

        MINI_CHECK(file_step::write_file_step_nurbscurves({nc}, path));
        MINI_CHECK(std::filesystem::exists(path));

        const std::vector<NurbsCurve> curves = file_step::read_file_step_nurbscurves(path);

        MINI_CHECK(curves.size() >= 1);

        const NurbsCurve& back = curves[0];

        MINI_CHECK(back.is_valid());
        MINI_CHECK(back.degree() == 2);
        MINI_CHECK(back.cv_count() == 3);
        MINI_CHECK(back.m_is_rat == 1);

        const double* cv_back = back.m_cv.data();
        const int s = back.m_cv_stride;

        for (int i = 0; i < 3; i++) {
            const double w_orig = cv[i * 4 + 3];
            const double w_back = cv_back[i * s + 3];

            MINI_CHECK(std::abs(w_orig - w_back) < 1e-10);

            if (std::abs(w_orig) > 1e-12 && std::abs(w_back) > 1e-12) {
                MINI_CHECK(std::abs(cv[i * 4 + 0] / w_orig - cv_back[i * s + 0] / w_back) < 1e-10);
                MINI_CHECK(std::abs(cv[i * 4 + 1] / w_orig - cv_back[i * s + 1] / w_back) < 1e-10);
            }
        }

        std::filesystem::remove(path);
    }

    MINI_TEST("FileStep", "NurbsSurface Round Trip") {
        // using laika_cpp::NurbsSurface;
        // using laika_cpp::Point;
        // using laika_cpp::file_step;

        const std::string path = serialization_path("test_step_nurbssurface.step");
        std::vector<Point> pts;

        for (int u = 0; u < 4; u++)
            for (int v = 0; v < 4; v++)
                pts.emplace_back((double)u, (double)v, std::sin(u + v) * 0.5);

        const NurbsSurface srf = NurbsSurface::create(false, false, 3, 3, 4, 4, pts);

        MINI_CHECK(srf.is_valid());
        MINI_CHECK(srf.degree(0) == 3);
        MINI_CHECK(srf.degree(1) == 3);
        MINI_CHECK(srf.cv_count(0) == 4);
        MINI_CHECK(srf.cv_count(1) == 4);

        MINI_CHECK(file_step::write_file_step_nurbssurfaces({srf}, path));
        MINI_CHECK(std::filesystem::exists(path));

        const std::vector<NurbsSurface> surfaces = file_step::read_file_step_nurbssurfaces(path);

        MINI_CHECK(surfaces.size() >= 1);

        const NurbsSurface& back = surfaces[0];

        MINI_CHECK(back.is_valid());
        MINI_CHECK(back.degree(0) == 3);
        MINI_CHECK(back.degree(1) == 3);
        MINI_CHECK(back.cv_count(0) == 4);
        MINI_CHECK(back.cv_count(1) == 4);
        MINI_CHECK(back.m_is_rat == 0);

        const std::vector<double> ku_orig = srf.m_nurbsknot[0];
        const std::vector<double> kv_orig = srf.m_nurbsknot[1];
        const std::vector<double> ku_back = back.m_nurbsknot[0];
        const std::vector<double> kv_back = back.m_nurbsknot[1];

        MINI_CHECK(ku_orig.size() == ku_back.size());
        MINI_CHECK(kv_orig.size() == kv_back.size());

        for (size_t i = 0; i < ku_orig.size() && i < ku_back.size(); i++)
            MINI_CHECK(std::abs(ku_orig[i] - ku_back[i]) < 1e-10);

        for (int u = 0; u < 4; u++)
            for (int v = 0; v < 4; v++) {
                const Point p_orig = srf.get_cv(u, v);
                const Point p_back = back.get_cv(u, v);

                MINI_CHECK(std::abs(p_orig[0] - p_back[0]) < 1e-10);
                MINI_CHECK(std::abs(p_orig[1] - p_back[1]) < 1e-10);
                MINI_CHECK(std::abs(p_orig[2] - p_back[2]) < 1e-10);
            }

        std::filesystem::remove(path);
    }

    MINI_TEST("FileStep", "NurbsSurface Rational Round Trip") {
        // using laika_cpp::NurbsSurface;
        // using laika_cpp::file_step;

        const std::string path = serialization_path("test_step_nurbssurface_rat.step");
        NurbsSurface srf(3, true, 3, 3, 3, 3);
        srf.m_nurbsknot[0] = {0.0, 0.0, 1.0, 1.0};
        srf.m_nurbsknot[1] = {0.0, 0.0, 1.0, 1.0};

        const double w = 0.8;

        for (int u = 0; u < 3; u++)
            for (int v = 0; v < 3; v++) {
                const double x = (double)u;
                const double y = (double)v;
                const double z = std::sin(u + v) * 0.3;
                srf.set_cv_4d(u, v, w * x, w * y, w * z, w);
            }

        MINI_CHECK(srf.is_valid());
        MINI_CHECK(srf.m_is_rat == 1);

        MINI_CHECK(file_step::write_file_step_nurbssurfaces({srf}, path));
        MINI_CHECK(std::filesystem::exists(path));

        const std::vector<NurbsSurface> surfaces = file_step::read_file_step_nurbssurfaces(path);

        MINI_CHECK(surfaces.size() >= 1);

        const NurbsSurface& back = surfaces[0];

        MINI_CHECK(back.is_valid());
        MINI_CHECK(back.degree(0) == 2);
        MINI_CHECK(back.degree(1) == 2);
        MINI_CHECK(back.cv_count(0) == 3);
        MINI_CHECK(back.cv_count(1) == 3);
        MINI_CHECK(back.m_is_rat == 1);

        for (int u = 0; u < 3; u++)
            for (int v = 0; v < 3; v++) {
                double x1 = 0.0;
                double y1 = 0.0;
                double z1 = 0.0;
                double w1 = 0.0;
                double x2 = 0.0;
                double y2 = 0.0;
                double z2 = 0.0;
                double w2 = 0.0;
                srf.get_cv_4d(u, v, x1, y1, z1, w1);
                back.get_cv_4d(u, v, x2, y2, z2, w2);

                MINI_CHECK(std::abs(w1 - w2) < 1e-10);

                if (std::abs(w1) > 1e-12 && std::abs(w2) > 1e-12) {
                    MINI_CHECK(std::abs(x1 / w1 - x2 / w2) < 1e-10);
                    MINI_CHECK(std::abs(y1 / w1 - y2 / w2) < 1e-10);
                }
            }

        std::filesystem::remove(path);
    }

    MINI_TEST("FileStep", "NurbsSurfaceTrimmed Round Trip") {
        // using laika_cpp::NurbsCurve;
        // using laika_cpp::NurbsSurface;
        // using laika_cpp::NurbsSurfaceTrimmed;
        // using laika_cpp::Point;
        // using laika_cpp::file_step;

        const std::string path = serialization_path("test_step_nurbssurface_trimmed.step");
        std::vector<Point> pts;

        for (int u = 0; u < 4; u++)
            for (int v = 0; v < 4; v++)
                pts.emplace_back((double)u, (double)v, 0.0);

        const NurbsSurface srf = NurbsSurface::create(false, false, 3, 3, 4, 4, pts);
        const std::vector<Point> loop_pts = {
            Point(0, 0, 0),
            Point(1, 0, 0),
            Point(1, 1, 0),
            Point(0, 1, 0),
            Point(0, 0, 0),
        };
        NurbsCurve outer(2, false, 2, 5);
        outer.m_nurbsknot = {0.0, 1.0, 2.0, 3.0, 4.0};
        double* cv = outer.cv_array();

        for (int i = 0; i < 5; i++) {
            cv[i * 2 + 0] = loop_pts[i][0];
            cv[i * 2 + 1] = loop_pts[i][1];
        }

        MINI_CHECK(outer.is_valid());

        const NurbsSurfaceTrimmed trimmed = NurbsSurfaceTrimmed::create(srf, outer);

        MINI_CHECK(trimmed.m_surface.is_valid());

        MINI_CHECK(file_step::write_file_step_nurbssurfaces_trimmed({trimmed}, path));
        MINI_CHECK(std::filesystem::exists(path));

        const std::vector<NurbsSurface> surfaces = file_step::read_file_step_nurbssurfaces(path);

        MINI_CHECK(surfaces.size() >= 1);

        const NurbsSurface& back_srf = surfaces[0];

        MINI_CHECK(back_srf.is_valid());
        MINI_CHECK(back_srf.degree(0) == 3);
        MINI_CHECK(back_srf.degree(1) == 3);
        MINI_CHECK(back_srf.cv_count(0) == 4);
        MINI_CHECK(back_srf.cv_count(1) == 4);

        const std::vector<NurbsCurve> ncurves = file_step::read_file_step_nurbscurves(path);

        MINI_CHECK(ncurves.size() >= 1);

        std::filesystem::remove(path);
    }

    MINI_TEST("FileStep", "NurbsSurfaceTrimmed Read Vertex") {
        // using laika_cpp::file_step;
        // using laika_cpp::NurbsSurfaceTrimmed;
        // using laika_cpp::Point;

        const std::string path = serialization_path("test_step_trimmed_vertex.step");
        const std::string text =
            "ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n"
            "#1=CARTESIAN_POINT('',(0.,0.,0.));\n"
            "#2=CARTESIAN_POINT('',(0.,1.,0.));\n"
            "#3=CARTESIAN_POINT('',(1.,0.,0.));\n"
            "#4=CARTESIAN_POINT('',(1.,1.,0.));\n"
            "#5=B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#1,#2),(#3,#4)),.UNSPECIFIED.,.F.,.F.,.F.,(2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.);\n"
            "#6=CARTESIAN_POINT('',(2.,3.,0.));\n"
            "#7=CARTESIAN_POINT('',(4.,5.,0.));\n"
            "#8=VERTEX_POINT('',#6);\n"
            "#9=VERTEX_POINT('',#7);\n"
            "#10=DIRECTION('',(1.,1.,0.));\n"
            "#11=VECTOR('',#10,1.);\n"
            "#12=LINE('',#6,#11);\n"
            "#13=EDGE_CURVE('',#8,#9,#12,.T.);\n"
            "#14=ORIENTED_EDGE('',*,*,#13,.T.);\n"
            "#15=EDGE_LOOP('',(#14));\n"
            "#16=FACE_OUTER_BOUND('',#15,.T.);\n"
            "#17=ADVANCED_FACE('',(#16),#5,.T.);\n"
            "ENDSEC;\nEND-ISO-10303-21;\n";

        MINI_CHECK((std::ofstream(path) << text).good());

        const std::vector<NurbsSurfaceTrimmed> trimmed = file_step::read_file_step_nurbssurfaces_trimmed(path);

        MINI_CHECK(trimmed.size() == 1);
        MINI_CHECK(trimmed[0].m_outer_loop.cv_count() == 2);

        const Point start = trimmed[0].m_outer_loop.get_cv(0);
        const Point end = trimmed[0].m_outer_loop.get_cv(1);

        MINI_CHECK(std::abs(start[0] - 2.0) < 1e-10);
        MINI_CHECK(std::abs(start[1] - 3.0) < 1e-10);
        MINI_CHECK(std::abs(end[0] - 4.0) < 1e-10);
        MINI_CHECK(std::abs(end[1] - 5.0) < 1e-10);

        std::filesystem::remove(path);
    }

    MINI_TEST("FileStep", "BRep Read Schoring") {
        // using laika_cpp::file_step;
        // using laika_cpp::BRep;
        // using laika_cpp::BRepEdge;
        // using laika_cpp::Point;

        const std::filesystem::path step_path = std::filesystem::path(__FILE__).parent_path().parent_path().parent_path() /
            "laika_data" / "elements" / "schoring_foot_0.step";

        if (!std::filesystem::exists(step_path))
            return;

        const std::vector<BRep> breps = nurbs_breps(file_step::read_file_step_breps(step_path.string()));

        MINI_CHECK(breps.size() == 4);

        size_t total_faces = 0;
        size_t total_edges = 0;
        size_t total_verts = 0;

        for (const BRep& b : breps) {
            total_faces += b.face_count();
            total_edges += b.edge_count();
            total_verts += b.vertex_count();
        }

        MINI_CHECK(total_faces == 38);
        MINI_CHECK(total_edges == 103);
        MINI_CHECK(total_verts == 74);

        for (const BRep& b : breps) {
            MINI_CHECK(b.is_valid());
            MINI_CHECK(b.m_surfaces.size() == (size_t)b.face_count());
            MINI_CHECK(b.m_curves_3d.size() == (size_t)b.edge_count());
            MINI_CHECK(b.shell_count() == 1 && b.solid_count() == 1);

            for (const BRepEdge& e : b.m_edges)
                MINI_CHECK(!e.pcurves.empty());
        }

        const std::vector<Point> pts = file_step::read_file_step_points(step_path.string());

        MINI_CHECK(pts.size() == 350);
    }

    MINI_TEST("FileStep", "BRep Round Trip") {
        // using laika_cpp::BRep;
        // using laika_cpp::file_step;

        const std::string path = serialization_path("test_brep_roundtrip.step");
        BRep cyl = BRep::create_cylinder(1.0, 2.0);
        cyl.name = "cylinder";

        MINI_CHECK(file_step::write_file_step_brep(cyl, path));

        const std::vector<BRep> breps = nurbs_breps(file_step::read_file_step_breps(path));

        MINI_CHECK(breps.size() == 1);
        MINI_CHECK(breps[0].is_valid());
        MINI_CHECK(breps[0].face_count() == 3);
        MINI_CHECK(breps[0].edge_count() == 3);
        MINI_CHECK(breps[0].vertex_count() == 2);
        MINI_CHECK(breps[0].is_solid());
        MINI_CHECK(std::abs(breps[0].volume() - cyl.volume()) < 0.05 * cyl.volume());

        std::filesystem::remove(path);
    }

} // namespace laika_cpp

namespace laika_cpp {
namespace {
void rhino_step_whole_pcurves(const BRep& shape) {
    size_t images = 0;
    for (const auto& edge : shape.m_edges) {
        MINI_CHECK(!edge.pcurves.empty());
        NurbsCurve world;
        if (edge.degenerated) {
            MINI_CHECK(edge.start_vertex == edge.end_vertex);
            const auto& point = shape.m_vertices.at(edge.start_vertex).point;
            world = NurbsCurve(3, false, 2, 2);
            world.m_nurbsknot={0, 1};
            world.set_cv(0, point);
            world.set_cv(1, point);
        } else
            world = shape.m_curves_3d.at(edge.curve_3d_index).nurbs();
        for (const auto& image : edge.pcurves) {
            MINI_CHECK(image.curve_2d_index>=0);
            const auto& surface = shape.m_surfaces.at(image.surface_index).nurbs();
            for (int pc_index : {image.curve_2d_index, image.curve_2d_index_2}) {
                if (pc_index < 0)
                    continue;
                const auto& pc = shape.m_curves_2d.at(pc_index).nurbs();
                // The contract is normalized raw-parameter correspondence;
                // imported world and UV domains need not be identical.
                MINI_CHECK(curve_surface_intersection::same_parameter(world, pc, surface, 0.001) == curve_surface_intersection::ParameterMatch::Matched);
                ++images;
            }
        }
    }
    MINI_CHECK(images>0);
}

void rhino_step_input_contract(const std::string& family) {
    const auto root = std::filesystem::path(__FILE__).parent_path().parent_path()/"tests"/"fixtures"/"rhino_booleans";
    std::ifstream manifest_stream(root/"manifest.json"),reference_stream(root/"compact-reference.json");
    MINI_CHECK(manifest_stream.good());
    MINI_CHECK(reference_stream.good());
    nlohmann::json manifest,reference;
    manifest_stream>>manifest;
    reference_stream>>reference;
    const auto family_it = std::find_if(reference["families"].begin(),reference["families"].end(),[&](const auto& f){
            return f["family"] == family;
        });
    MINI_CHECK(family_it != reference["families"].end());
    const auto& oracle = *family_it;
    MINI_CHECK(oracle["compact_probes"].size() == 32);
    for(int operand = 0;operand<2;++operand) {
        const auto& identity = oracle["input_order"][operand];
        MINI_CHECK(identity["object_table_index"] == operand);
        const std::string relative = identity["qualified_step"];
        const auto evidence = std::find_if(manifest["files"].begin(),manifest["files"].end(),[&](const auto& f){
            return f["relative_step"] == relative;
        });
        MINI_CHECK(evidence != manifest["files"].end());
        MINI_CHECK((*evidence)["roundtrip_evidence_qualified"] == true);
        MINI_CHECK((*evidence)["original_object_guid"] == identity["object_guid"]);
        const auto imported = nurbs_breps(file_step::read_file_step_breps((root/relative).string(),0.001));
        MINI_CHECK(imported.size() == 1);
        const auto& shape = imported.at(0);
        MINI_CHECK(shape.is_valid());
        MINI_CHECK(shape.is_solid());
        for (const auto& shell : shape.m_shells) {
            MINI_CHECK(brep_acceptance::shell_vertex_links(shape, shell) ==
                       brep_acceptance::VertexLinks::Matched);
        }
        rhino_step_whole_pcurves(shape);
        const double expected = identity["signed_volume"].get<double>();
        const double allowance = 1e-7*std::abs(expected)+std::abs(identity["reported_volume_error"].get<double>())+(*evidence)["volume_delta"].get<double>();
        const double actual = brep_measure::volume(shape,1e-7);
        MINI_CHECK(std::isfinite(actual));
    MINI_CHECK(actual>0);
        MINI_CHECK(std::abs(actual-expected)<=allowance);
        for (const auto& probe : oracle["compact_probes"]) {
            const auto& xyz = probe["point"];
            const auto actual_state = brep_classify::point(shape,Point(xyz[0].get<double>(),xyz[1].get<double>(),xyz[2].get<double>()),0.001);
            const bool inside = probe["states"][operand].get<int>() == 1;
            MINI_CHECK(actual_state==(inside?brep_classify::State::Inside:brep_classify::State::Outside));
        }
    }
}
}
MINI_TEST("FileStep", "Rhino Boxes Strict Native Import") {
    rhino_step_input_contract("Boxes");
}
MINI_TEST("FileStep", "Rhino Cones Strict Native Import") {
    rhino_step_input_contract("Cones");
}
MINI_TEST("FileStep", "Rhino Cylinders Strict Native Import") {
    rhino_step_input_contract("Cylinders");
}
MINI_TEST("FileStep", "Rhino Pyramids Strict Native Import") {
    rhino_step_input_contract("Pyramids");
}
MINI_TEST("FileStep", "Rhino Spheres Strict Native Import") {
    rhino_step_input_contract("Spheres");
}
MINI_TEST("FileStep", "Rhino Torus Strict Native Import") {
    rhino_step_input_contract("Torus");
}
MINI_TEST("FileStep", "Rhino Twisted Strict Native Import") {
    rhino_step_input_contract("Twisted");
}

MINI_TEST("FileStep", "Oblique Affine Support Preserves Raw Chart") {
    // This determinant-one shear preserves the independent box volume eight.
    const auto shear = [](const Point& p) {
        return Point(32.0 + p[0] + 0.5 * p[1], -16.0 + p[1] + 0.25 * p[2], 8.0 + p[2]);
    };
    for (bool rational : {false, true}) {
        BRep source = BRep::create_box(2.0, 2.0, 2.0).as_nurbs();
        for (auto& vertex : source.m_vertices)
            vertex.point = shear(vertex.point);
        for (Curve& curve_ : source.m_curves_3d) {
            NurbsCurve curve = curve_.nurbs();
            for (int i = 0; i < curve.cv_count(); ++i)
                MINI_CHECK(curve.set_cv(i, shear(curve.get_cv(i))));
            curve_ = curve;
        }
        for (Surface& surface_ : source.m_surfaces) { NurbsSurface surface = surface_.nurbs();
            MINI_CHECK(surface.domain(0) == std::make_pair(0.0, 1.0));
            MINI_CHECK(surface.domain(1) == std::make_pair(0.0, 1.0));
            for (int i = 0; i < surface.cv_count(0); ++i)
                for (int j = 0; j < surface.cv_count(1); ++j)
                    MINI_CHECK(surface.set_cv(i, j, shear(surface.get_cv(i, j))));
            MINI_CHECK(surface.set_domain(0, -7.0, 13.0));
            MINI_CHECK(surface.set_domain(1, 32.0, 35.0));
            if (rational) {
                MINI_CHECK(surface.to_rational());
                for (int i = 0; i < 2; ++i)
                    for (int j = 0; j < 2; ++j) {
                        const Point p = surface.get_cv(i, j);
                        MINI_CHECK(surface.set_cv_4d(i, j, 2 * p[0], 2 * p[1], 2 * p[2], 2));
                    }
            }
        surface_ = surface; }
        for (Curve2d& curve_ : source.m_curves_2d) { NurbsCurve curve = curve_.nurbs(); for (int i = 0; i < curve.cv_count(); ++i) {
                const Point uv = curve.get_cv(i);
                MINI_CHECK(curve.set_cv(i, Point(-7.0 + 20.0 * uv[0], 32.0 + 3.0 * uv[1], 0.0)));
            } curve_ = curve; }
        const auto& support = source.m_surfaces.front().nurbs();
        const Vector eu = support.get_cv(1, 0) - support.get_cv(0, 0);
        const Vector ev = support.get_cv(0, 1) - support.get_cv(0, 0);
        MINI_CHECK(std::abs(eu.dot(ev)) > 0.0); // The Gram cross term is required.
        const auto frozen = source.jsondump();
        const std::string path = serialization_path(rational ? "oblique_raw_rational.step" : "oblique_raw.step");
        MINI_CHECK(file_step::write_file_step_brep(source, path));
        const auto imported = nurbs_breps(file_step::read_file_step_breps(path, 1e-7));
        MINI_CHECK(imported.size() == 1);
        const BRep& result = imported.front();
        MINI_CHECK(result.is_valid());
        MINI_CHECK(result.is_solid());
        MINI_CHECK(result.face_count() == 6);
        for (const auto& shell : result.m_shells)
            MINI_CHECK(brep_acceptance::shell_vertex_links(result, shell) == brep_acceptance::VertexLinks::Matched);
        size_t checked = 0;
        for (const auto& edge : result.m_edges) {
            MINI_CHECK(!edge.degenerated);
            const auto& world = result.m_curves_3d.at(edge.curve_3d_index).nurbs();
            for (const auto& image : edge.pcurves)
                for (int index : {image.curve_2d_index, image.curve_2d_index_2}) {
                    if (index < 0)
                        continue;
                    MINI_CHECK(curve_surface_intersection::same_parameter(
                        world, result.m_curves_2d.at(index).nurbs(), result.m_surfaces.at(image.surface_index).nurbs(), 1e-7) ==
                        curve_surface_intersection::ParameterMatch::Matched);
                    ++checked;
                }
        }
        MINI_CHECK(checked == 24);
        MINI_CHECK(std::abs(brep_measure::volume(result, 1e-8) - 8.0) < 1e-6);
        MINI_CHECK(source.jsondump() == frozen);
        std::filesystem::remove(path);
    }
}

}

namespace laika_cpp {
namespace {
std::string step_original_fixture(const std::string& name) {
    const auto path = std::filesystem::path(__FILE__).parent_path().parent_path() /
        "tests/fixtures/rhino_booleans/inputs" / (name + ".step");
    std::ifstream input(path);
    MINI_CHECK(input.good());
    return std::string(std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>());
}
void step_replace_original(std::string& text, const std::string& from, const std::string& to) {
    const auto at = text.find(from);
    MINI_CHECK(at != std::string::npos);
    if (at != std::string::npos) text.replace(at, from.size(), to);
}
std::vector<BRep> step_import_proposal(const std::string& text, const std::string& name) {
    const auto path = serialization_path(name);
    std::ofstream output(path); output << text; output.close();
    MINI_CHECK(output.good());
    const auto shapes = nurbs_breps(file_step::read_file_step_breps(path, .001));
    std::filesystem::remove(path);
    return shapes;
}
}
MINI_TEST("FileStep", "Original Like Seam PC Selection Ignores Association Order") {
    for (const std::string family : {"Cones", "Torus"}) {
        auto source = step_original_fixture("Input" + family + "-object-0");
        const auto baseline = step_import_proposal(source, "source_pc_before_" + family + ".step");
        if (family == "Cones")
            step_replace_original(source, "(#36,#38),.PCURVE_S1.", "(#38,#36),.PCURVE_S1.");
        else {
            step_replace_original(source, "(#31,#33),.PCURVE_S1.", "(#33,#31),.PCURVE_S1.");
            step_replace_original(source, "(#32,#34),.PCURVE_S1.", "(#34,#32),.PCURVE_S1.");
        }
        const auto reordered = step_import_proposal(source, "source_pc_after_" + family + ".step");
        MINI_CHECK(baseline.size() == 1 && reordered.size() == 1);
        if (baseline.size() != 1 || reordered.size() != 1) continue;
        const auto& a = baseline.front(); const auto& b = reordered.front();
        MINI_CHECK(a.is_valid() && a.is_solid() && b.is_valid() && b.is_solid());
        rhino_step_whole_pcurves(a); rhino_step_whole_pcurves(b);
        MINI_CHECK(a.edge_count() == b.edge_count() && a.face_count() == b.face_count());
        int aliases = 0;
        for (const auto& edge : b.m_edges) for (const auto& image : edge.pcurves) {
            const auto& surface = b.m_surfaces.at(image.surface_index).nurbs();
            if (surface.degree(0) != 2) continue;
            for (int index : {image.curve_2d_index, image.curve_2d_index_2}) if (index >= 0) {
                const auto& pc = b.m_curves_2d.at(index).nurbs();
                MINI_CHECK(pc.degree() == 1 && pc.cv_count() == 2);
            }
            if (image.curve_2d_index_2 < 0) continue;
            const auto& pc = b.m_curves_2d.at(image.curve_2d_index).nurbs();
            const auto& other = b.m_curves_2d.at(image.curve_2d_index_2).nurbs();
            const auto first = pc.point_at_start(), second = other.point_at_start();
            // Two distinct ORIGINAL chart aliases, not two copies of a projected trace.
            MINI_CHECK(first.distance(second) > 1);
            ++aliases;
        }
        MINI_CHECK(aliases == (family == "Cones" ? 1 : 2));
        for (const auto& shell : b.m_shells)
            MINI_CHECK(brep_acceptance::shell_vertex_links(b, shell) == brep_acceptance::VertexLinks::Matched);
        // The exact 3D curve control data does not depend on associated-PC ordering.
        MINI_CHECK(a.m_curves_3d.size() == b.m_curves_3d.size());
        for (size_t i = 0; i < a.m_curves_3d.size() && i < b.m_curves_3d.size(); ++i) {
            MINI_CHECK(a.m_curves_3d[i].nurbs().m_cv == b.m_curves_3d[i].nurbs().m_cv);
            MINI_CHECK(a.m_curves_3d[i].nurbs().m_nurbsknot == b.m_curves_3d[i].nurbs().m_nurbsknot);
        }
    }
}
} // namespace laika_cpp

namespace laika_cpp {
MINI_TEST("FileStep", "Original Trimmed Sphere Circle Retains Exact Sense") {
    const auto path = std::filesystem::path(__FILE__).parent_path().parent_path() /
        "tests/fixtures/rhino_booleans/inputs/InputSpheres-object-0.step";
    std::ifstream input(path); MINI_CHECK(input.good());
    const std::string original(std::istreambuf_iterator<char>(input), {});
    for (int variant = 0; variant < 3; ++variant) {
        std::string text = original;
        if (variant > 0) {
            const std::string from = "TRIMMED_CURVE($,#38,(#119),(#120),.T.,.CARTESIAN.)";
            const std::string to = variant == 1 ?
                "TRIMMED_CURVE($,#38,(#120),(#119),.F.,.CARTESIAN.)" :
                "TRIMMED_CURVE($,#38,(#119),(#120),.F.,.CARTESIAN.)";
            const auto at = text.find(from); MINI_CHECK(at != std::string::npos);
            if (at != std::string::npos) text.replace(at, from.size(), to);
            if (variant == 1) {
                const std::string edge = "EDGE_CURVE('',#39,#40,#35,.T.)";
                const auto at_edge = text.find(edge); MINI_CHECK(at_edge != std::string::npos);
                if (at_edge != std::string::npos)
                    text.replace(at_edge, edge.size(), "EDGE_CURVE('',#39,#40,#35,.F.)");
            }
        }
        const auto temporary = serialization_path("original_trimmed_circle_" + std::to_string(variant) + ".step");
        std::ofstream output(temporary); output << text; output.close(); MINI_CHECK(output.good());
        const auto shapes = nurbs_breps(file_step::read_file_step_breps(temporary, .001));
        std::filesystem::remove(temporary);
        MINI_CHECK(shapes.size() == 1); if (shapes.size() != 1) continue;
        const auto& shape = shapes.front();
        MINI_CHECK(std::count_if(shape.m_edges.begin(), shape.m_edges.end(), [](const auto& edge) { return !edge.degenerated; }) == 1);
        const auto& curve = shape.m_curves_3d.at(std::find_if(shape.m_edges.begin(), shape.m_edges.end(), [](const auto& edge) { return !edge.degenerated; })->curve_3d_index).nurbs();
        MINI_CHECK(curve.degree() == 2 && curve.m_is_rat != 0 && curve.cv_count() == 5);
        const Point center(-8.31850601603522, 164.175382362864, 0);
        const double radius = 16.1387051137751;
        MINI_CHECK(curve.point_at_start().distance(center + Vector(0,0,-radius)) < 1e-10);
        MINI_CHECK(curve.point_at_end().distance(center + Vector(0,0,radius)) < 1e-10);
        // Independent circle basis from original STEP axis: N cross X = (-ny,nx,0).
        const double nx = .871147005504842, ny = .491022295624085;
        const double norm = std::sqrt(nx*nx + ny*ny);
        const Vector side(-ny / norm, nx / norm, 0);
        const Point middle = center + side * (variant == 2 ? -radius : radius);
        MINI_CHECK(curve.point_at(curve.domain_middle()).distance(middle) < 1e-10);
        for (int k = 0; k <= 8; ++k) {
            const Point p = curve.point_at(curve.domain_start() +
                (curve.domain_end() - curve.domain_start()) * k / 8.);
            MINI_CHECK(std::abs(p.distance(center) - radius) < 1e-10);
        }
        // Variant2 deliberately changes the physical hemisphere; its stale PCs must
        // not be counted as a successful import of the original sphere.
    }
}

MINI_TEST("FileStep", "Original Circle Cap Retains Rational World Law") {
    const std::string original = step_original_fixture("InputCylinders-object-0");
    NurbsCurve original_world, original_cap;
    NurbsSurface original_support;
    for (int variant = 0; variant < 4; ++variant) {
        std::string text = original;
        if (variant == 1 || variant == 2)
            step_replace_original(text, "#103=DIRECTION('',(0.,1.,0.));",
                "#103=DIRECTION('',(1.,0.,0.));");
        if (variant == 1)
            step_replace_original(text,
                "#99=DIRECTION('',(-0.765256854353062,0.643725055334696,0.));",
                "#99=DIRECTION('',(-0.643725055334696,-0.765256854353062,0.));");
        if (variant == 3) {
            // Compensate the 2D frame's positive normal by reversing the world
            // circle normal. This checks the cap law, not whole-solid orientation.
            step_replace_original(text, "#98=DIRECTION('',(0.,0.,1.));",
                "#98=DIRECTION('',(0.,0.,-1.));");
            step_replace_original(text, "#93=AXIS2_PLACEMENT_3D($,#149,#102,#103);",
                "#93=AXIS2_PLACEMENT_2D($,#149,#103);");
            step_replace_original(text, "#149=CARTESIAN_POINT('',(0.,0.,0.));",
                "#149=CARTESIAN_POINT('',(0.,0.));");
            step_replace_original(text, "#103=DIRECTION('',(0.,1.,0.));",
                "#103=DIRECTION('',(0.,1.));");
        }
        const auto shapes = step_import_proposal(text, "original_circle_cap_" + std::to_string(variant) + ".step");
        MINI_CHECK(shapes.size() == 1);
        const auto& shape = shapes.front();
        MINI_CHECK(shape.is_valid() == (variant != 3)); // #98 reverses circle #62 of edge #59 but its pcurve #52 on the cylinder runs as before.
        const auto& edge = shape.m_edges.at(0);
        const auto& world = shape.m_curves_3d.at(edge.curve_3d_index).nurbs();
        MINI_CHECK(world.is_rational());
        MINI_CHECK(world.cv_count() == 9);
        size_t cap_images = 0;
        for (const auto& image : edge.pcurves) {
            if (image.surface_index != 1) continue;
            const auto match = curve_surface_intersection::same_parameter(world,
                shape.m_curves_2d.at(image.curve_2d_index).nurbs(), shape.m_surfaces.at(image.surface_index).nurbs(), .001);
            if (variant == 0) {
                original_world = world;
                original_cap = shape.m_curves_2d.at(image.curve_2d_index).nurbs();
                original_support = shape.m_surfaces.at(image.surface_index).nurbs();
            }
            if (variant != 2)
                MINI_CHECK(match == curve_surface_intersection::ParameterMatch::Matched);
            if (variant == 2) {
                // Original PC frame N=-Z, X=+Y becomes X=+X: (u,v)->(v,-u).
                // This explicit candidate changes raw phase, not the circle locus.
                // A future importer may repair it; do not pin fallback failure.
                NurbsCurve shifted = original_cap;
                for (int i = 0; i < shifted.cv_count(); ++i) {
                    double x, y, z, w;
                    MINI_CHECK(shifted.get_cv_4d(i, x, y, z, w));
                    MINI_CHECK(shifted.set_cv_4d(i, y, -x, z, w));
                }
                MINI_CHECK(curve_surface_intersection::same_parameter(original_world,
                    shifted, original_support, .001) !=
                    curve_surface_intersection::ParameterMatch::Matched);
            }
            ++cap_images;
        }
        MINI_CHECK(cap_images == 1);
        if (variant < 2) rhino_step_whole_pcurves(shape);
    }
}

} // namespace laika_cpp

namespace laika_cpp {
MINI_TEST("FileStep", "Rounded Trimmed Sphere Quarter Proposal Preserves Original PCs") {
    const auto path = std::filesystem::path(__FILE__).parent_path().parent_path() /
        "tests/fixtures/rhino_booleans/inputs/InputSpheres-object-1.step";
    const auto shapes = nurbs_breps(file_step::read_file_step_breps(path.string(), .001));
    MINI_CHECK(shapes.size() == 1);
    if (shapes.size() != 1) return;
    const auto& shape = shapes.front();
    MINI_CHECK(shape.is_valid() && shape.is_solid() &&
        std::count_if(shape.m_edges.begin(), shape.m_edges.end(), [](const auto& edge) { return !edge.degenerated; }) == 1);
    rhino_step_whole_pcurves(shape);
    const auto seam = std::find_if(shape.m_edges.begin(), shape.m_edges.end(), [](const auto& edge) { return !edge.degenerated; });
    const auto& world = shape.m_curves_3d.at(seam->curve_3d_index).nurbs();
    MINI_CHECK(world.degree() == 2 && world.m_is_rat != 0 && world.cv_count() == 5);
    const Point center(2.15514933833421, 167.204904258093, 3.49070132425338);
    const double radius = 16.1387051137751;
    for (int k = 0; k <= 12; ++k) {
        const auto point = world.point_at(world.domain_start() +
            (world.domain_end() - world.domain_start()) * k / 12.);
        MINI_CHECK(std::abs(point.distance(center) - radius) < 1e-10);
    }
    int aliases = 0;
    for (const auto& image : seam->pcurves)
        for (int index : {image.curve_2d_index, image.curve_2d_index_2}) if (index >= 0) {
            const auto& pc = shape.m_curves_2d.at(index).nurbs();
            MINI_CHECK(pc.degree() == 1 && pc.cv_count() == 2);
            MINI_CHECK(pc.domain_start() == -25.3506187119439);
            MINI_CHECK(pc.domain_end() == 25.3506187119439);
            ++aliases;
        }
    MINI_CHECK(aliases == 2);
}

MINI_TEST("FileStep", "Trimmed Circle Quarter Proposal Keeps Distinct Small And Nonquarter Arcs") {
    // OPEN import diagnostics: no closed-solid or unchanged-PC acceptance claim.
    for (double angle : {Tolerance::PI + .01, 1e-11}) {
        std::ostringstream step;
        step << std::setprecision(17)
             << "ISO-10303-21;\nHEADER;ENDSEC;DATA;\n"
             << "#1=CARTESIAN_POINT('',(0.,0.,0.));\n"
             << "#2=DIRECTION('',(0.,0.,1.));#3=DIRECTION('',(1.,0.,0.));\n"
             << "#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);#5=CIRCLE('',#4,1.);\n"
             << "#6=CARTESIAN_POINT('',(1.,0.,0.));\n"
             << "#7=CARTESIAN_POINT('',(" << std::cos(angle) << ',' << std::sin(angle) << ",0.));\n"
             << "#8=TRIMMED_CURVE('',#5,(#6),(#7),.T.,.CARTESIAN.);\n"
             << "#9=VERTEX_POINT('',#6);#10=VERTEX_POINT('',#7);\n"
             << "#11=EDGE_CURVE('',#9,#10,#8,.T.);#12=ORIENTED_EDGE('',*,*,#11,.T.);\n"
             << "#13=EDGE_LOOP('',(#12));#14=FACE_OUTER_BOUND('',#13,.T.);\n"
             << "#15=PLANE('',#4);#16=ADVANCED_FACE('',(#14),#15,.T.);\n"
             << "#17=OPEN_SHELL('',(#16));#18=SHELL_BASED_SURFACE_MODEL('',(#17));\n"
             << "ENDSEC;END-ISO-10303-21;\n";
        const auto temporary = serialization_path(angle > 1 ? "trim_nonquarter.step" : "trim_small_open.step");
        std::ofstream output(temporary);
        output << step.str();
        output.close();
        MINI_CHECK(output.good());
        const auto shapes = file_step::read_file_step_breps(temporary, 1e-7);
        std::filesystem::remove(temporary);
        MINI_CHECK(shapes.size() == 1);
        if (shapes.size() != 1) continue;
        const auto& shape = shapes.front();
        MINI_CHECK(shape.edge_count() == 1);
        // The edge runs over its range of the file's circle, in the angle from the reference direction.
        MINI_CHECK(shape.m_curves_3d.at(shape.m_edges.front().curve_3d_index).kind() == Curve::Kind::Circle && shape.edge_range(0).first == 0.0);
        const NurbsCurve curve = shape.edge_nurbs(0);
        MINI_CHECK(curve.degree() == 2 && curve.m_is_rat != 0);
        MINI_CHECK(curve.cv_count() == (angle > 1 ? 7 : 3));
        MINI_CHECK(std::abs((curve.domain_end() - curve.domain_start()) - angle) < 1e-14);
        MINI_CHECK(curve.point_at_start().distance(Point(1,0,0)) < 1e-14);
        MINI_CHECK(curve.point_at_end().distance(Point(std::cos(angle),std::sin(angle),0)) < 1e-14);
        const auto middle = curve.point_at(curve.domain_middle());
        MINI_CHECK(middle.distance(Point(std::cos(angle*.5),std::sin(angle*.5),0)) < 1e-13);
        if (angle < 1) MINI_CHECK(curve.domain_end() - curve.domain_start() < 1e-9);
    }
}
} // namespace laika_cpp

namespace laika_cpp {
MINI_TEST("FileStep", "Original Sphere And Cone Pole Bridges Are Certified") {
    for (const std::string family : {"Spheres", "Cones"}) {
        for (int operand = 0; operand < 2; ++operand) {
            const auto text = step_original_fixture("Input" + family + "-object-" + std::to_string(operand));
            const auto shapes = step_import_proposal(text, "certified_poles_" + family + std::to_string(operand) + ".step");
            MINI_CHECK(shapes.size() == 1);
            const auto& shape = shapes.front();
            MINI_CHECK(shape.is_valid() && shape.is_solid());
            MINI_CHECK(std::count_if(shape.m_edges.begin(), shape.m_edges.end(),
                [](const auto& edge) { return edge.degenerated; }) == (family == "Spheres" ? 2 : 1));
            rhino_step_whole_pcurves(shape);
            for (const auto& face : shape.m_faces) {
                for (const auto& wire : face.wires) {
                    const auto edges = shape.wire_edges(wire);
                    for (size_t i = 0; i < edges.size(); ++i) {
                        const auto& first = edges[i];
                        const auto& next = edges[(i + 1) % edges.size()];
                        const auto& a = shape.m_curves_2d.at(shape.pcurve_index(first.index,
                            static_cast<int>(&face - shape.m_faces.data()), first.orientation)).nurbs();
                        const auto& b = shape.m_curves_2d.at(shape.pcurve_index(next.index,
                            static_cast<int>(&face - shape.m_faces.data()), next.orientation)).nurbs();
                        const Point end = first.orientation == BRepOrientation::Forward ? a.point_at_end() : a.point_at_start();
                        const Point start = next.orientation == BRepOrientation::Forward ? b.point_at_start() : b.point_at_end();
                        MINI_CHECK(end.distance(start) < 1e-10);
                    }
                }
            }
        }
    }
}
MINI_TEST("FileStep", "Noncollapsed Cylinder Boundary Is Not A Pole Bridge") {
    BRep source = BRep::create_cylinder(2, 3);
    const auto& support = source.m_surfaces.front().nurbs();
    const auto u = support.domain(0), v = support.domain(1);
    const Point point = support.point_at(u.first, v.first);
    NurbsCurve constant(3, false, 2, 2);
    constant.m_nurbsknot = {0, 1};
    MINI_CHECK(constant.set_cv(0, point));
    MINI_CHECK(constant.set_cv(1, point));
    const auto bridge = NurbsCurve::create(false, 1,
        {Point(u.first, v.first, 0), Point(u.second, v.first, 0)});
    MINI_CHECK(curve_surface_intersection::same_parameter(constant, bridge, support, .001) !=
        curve_surface_intersection::ParameterMatch::Matched);
    // Keep only the two opposite uses of the body seam. Its missing circular
    // boundaries are not collapsed, even though their endpoints share vertex IDs.
    auto& wire = source.m_wires.at(source.m_faces.front().wires.front().index);
    wire.edges.erase(std::remove_if(wire.edges.begin(), wire.edges.end(), [&](const auto& use) {
        const auto& edge = source.m_edges.at(use.index);
        return edge.start_vertex == edge.end_vertex;
    }), wire.edges.end());
    MINI_CHECK(wire.edges.size() == 2);
    source.m_shells.front().faces = {{0, BRepOrientation::Forward}};
    source.m_faces.erase(source.m_faces.begin() + 1, source.m_faces.end());
    const auto path = serialization_path("noncollapsed_cylinder_gap.step");
    MINI_CHECK(file_step::write_file_step_brep(source, path));
    const auto imported = nurbs_breps(file_step::read_file_step_breps(path, .001));
    std::filesystem::remove(path);
    MINI_CHECK(imported.size() == 1);
    MINI_CHECK(std::none_of(imported.front().m_edges.begin(), imported.front().m_edges.end(),
        [](const auto& edge) { return edge.degenerated; }));
}
}

namespace laika_cpp {
namespace {
std::string step_fixture(const std::string& name) {
    std::ifstream input(std::filesystem::path(__FILE__).parent_path().parent_path() / "tests/fixtures/step" / name);
    MINI_CHECK(input.good());
    return std::string(std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>());
}
std::vector<BRep> step_read_text(const std::string& text, const std::string& name) {
    const auto path = serialization_path(name);
    std::ofstream(path) << text;
    std::vector<BRep> shapes;
    try {
        shapes = nurbs_breps(file_step::read_file_step_breps(path));
    } catch (...) {
        std::filesystem::remove(path);
        throw;
    }
    std::filesystem::remove(path);
    return shapes;
}
// whether the cube fixture as a product of the representation #914 these entities define reads as unit cubes with these x and y ranges
bool step_cubes_at(const std::string& entities, const std::vector<std::array<double, 4>>& boxes) {
    std::string text = step_fixture("senses_cube.step");
    text.insert(text.rfind("ENDSEC;"),
        "#900=CARTESIAN_POINT('',(0.,0.,0.));#901=DIRECTION('',(0.,0.,1.));#902=DIRECTION('',(1.,0.,0.));#903=AXIS2_PLACEMENT_3D('',#900,#901,#902);\n"
        "#906=CARTESIAN_POINT('',(0.,5.,0.));#907=DIRECTION('',(0.,1.,0.));#908=AXIS2_PLACEMENT_3D('',#906,#901,#907);\n"
        "#911=PRODUCT_DEFINITION('cube','',$,$);#913=PRODUCT_DEFINITION_SHAPE('','',#911);#916=SHAPE_DEFINITION_REPRESENTATION(#913,#914);\n" + entities + "\n");
    const auto shapes = step_read_text(text, "placed_cube.step");
    bool same = shapes.size() == boxes.size();
    for (size_t i = 0; same && i < shapes.size(); i++) {
        double box[4] = {INFINITY, -INFINITY, INFINITY, -INFINITY};
        for (const auto& v : shapes[i].m_vertices)
            for (int d = 0; d < 2; d++) {
                box[2 * d] = std::min(box[2 * d], v.point[d]);
                box[2 * d + 1] = std::max(box[2 * d + 1], v.point[d]);
            }
        for (int k = 0; k < 4; k++)
            same = same && std::abs(box[k] - boxes[i][k]) < 1e-12;
        same = same && shapes[i].is_solid() && std::abs(shapes[i].volume_exact() - 1.0) < 1e-12;
    }
    return same;
}
int step_uncertified_pcurves(const BRep& shape) {
    int failed = 0;
    for (const auto& edge : shape.m_edges)
        for (const auto& image : edge.pcurves)
            for (int index : {image.curve_2d_index, image.curve_2d_index_2})
                if (index >= 0 && !edge.degenerated)
                    failed += curve_surface_intersection::same_parameter(shape.m_curves_3d.at(edge.curve_3d_index).nurbs(), shape.m_curves_2d.at(index).nurbs(),
                        shape.m_surfaces.at(image.surface_index).nurbs(), 1e-7) != curve_surface_intersection::ParameterMatch::Matched;
    return failed;
}
}
MINI_TEST("FileStep", "BRep Read Bound And Face Senses") {
    // DATA in a header string, FACE_BOUND .F. loops, ADVANCED_FACE .F. on inward planes and a FACE_SURFACE
    const auto shapes = step_read_text(step_fixture("senses_cube.step"), "senses_cube.step");
    MINI_CHECK(shapes.size() == 1);
    MINI_CHECK(shapes[0].face_count() == 6);
    MINI_CHECK(shapes[0].is_valid() && shapes[0].is_solid());
    MINI_CHECK(std::abs(shapes[0].volume_exact() - 1.0) < 1e-12);
    MINI_CHECK(step_uncertified_pcurves(shapes[0]) == 0);
}
MINI_TEST("FileStep", "BRep Read Unsupported Surface Throws") {
    std::string text = step_fixture("senses_cube.step");
    const size_t at = text.rfind("PLANE('',#");
    const size_t end = text.find(')', at);
    text.replace(end, 1, ",#35,.F.,.T.)");
    text.replace(at, 5, "RECTANGULAR_TRIMMED_SURFACE");
    bool thrown = false;
    try {
        step_read_text(text, "offset_cube.step");
    } catch (const std::runtime_error&) {
        thrown = true;
    }
    MINI_CHECK(thrown);
}
MINI_TEST("FileStep", "BRep Read Ellipse On Cylinder Exact") {
    const auto shapes = step_read_text(step_fixture("oblique_cylinder.step"), "oblique_cylinder.step");
    MINI_CHECK(shapes.size() == 1);
    MINI_CHECK(shapes[0].is_valid() && shapes[0].is_solid());
    const auto [volume, leak] = brep_measure::volume_closure(shapes[0]);
    MINI_CHECK(leak < 1e-8 && std::abs(volume - 2.0 * Tolerance::PI) < 1e-12 + leak);
    MINI_CHECK(step_uncertified_pcurves(shapes[0]) == 0);
}
MINI_TEST("FileStep", "BRep Read Loose Vertex Carries Tolerance") {
    std::string text = step_fixture("senses_cube.step");
    text.replace(text.find("(1.,1.,1.)"), 10, "(1.,1.,1.00001)");
    const auto shapes = step_read_text(text, "loose_cube.step");
    MINI_CHECK(shapes.size() == 1 && shapes[0].is_solid());
    double edge = 0.0;
    for (const auto& e : shapes[0].m_edges)
        edge = std::max(edge, e.tolerance);
    MINI_CHECK(edge > 1e-5 - 1e-12 && edge < 1.0001e-5);
    const auto [volume, leak] = brep_measure::volume_closure(shapes[0]);
    MINI_CHECK(leak < 1e-5 && std::abs(volume - 1.0) < 1e-12 + leak);
}
MINI_TEST("FileStep", "BRep Primitives Round Trip Exact") {
    for (const BRep& shape : {BRep::create_cylinder(1.0, 2.0), BRep::create_cone(1.0, 2.0), BRep::create_sphere(1.5), BRep::create_torus(2.0, 0.5),
                              BRep::create_block_with_hole(2.0, 2.0, 1.0, 0.3)}) {
        const std::string path = serialization_path("round_trip_" + shape.name + ".step");
        MINI_CHECK(file_step::write_file_step_brep(shape, path));
        const auto read = nurbs_breps(file_step::read_file_step_breps(path));
        MINI_CHECK(read.size() == 1 && read[0].is_solid());
        MINI_CHECK(std::abs(read[0].volume_exact() - shape.volume_exact()) < 1e-12 * shape.volume_exact());
        MINI_CHECK(step_uncertified_pcurves(read[0]) == 0);
        std::filesystem::remove(path);
    }
}
MINI_TEST("FileStep", "BRep Write Pcurves Round Trip Exact") {
    // SURFACE_CURVE and SEAM_CURVE carry the pcurves, so a second round trip reads the first one's BRep again
    const std::string first = serialization_path("pcurves_first.step");
    const std::string second = serialization_path("pcurves_second.step");
    MINI_CHECK(file_step::write_file_step_brep(BRep::create_cylinder(1.0, 2.0).as_nurbs(), first));
    std::ifstream input(first);
    const std::string text((std::istreambuf_iterator<char>(input)), std::istreambuf_iterator<char>());
    input.close();
    MINI_CHECK(text.find("SEAM_CURVE(") != std::string::npos && text.find("PCURVE(") != std::string::npos);
    const auto once = nurbs_breps(file_step::read_file_step_breps(first));
    MINI_CHECK(once.size() == 1 && file_step::write_file_step_brep(once[0], second));
    const auto twice = nurbs_breps(file_step::read_file_step_breps(second));
    MINI_CHECK(twice.size() == 1 && twice[0].is_solid());
    MINI_CHECK(twice[0].volume_exact() == once[0].volume_exact());
    MINI_CHECK(twice[0].m_curves_2d.size() == once[0].m_curves_2d.size());
    std::filesystem::remove(first);
    std::filesystem::remove(second);
}
MINI_TEST("FileStep", "BRep Read Seamless Loops Seam At Angle Nearest Zero") {
    // circles with vertices at angles 0.3 and -2: the seam runs from the first, the second is split there
    const std::string path = serialization_path("seamless_cylinder.step");
    std::ofstream(path) << step_fixture("seamless_cylinder.step");
    std::vector<file_step::StepIds> ids;
    const auto shapes = nurbs_breps(file_step::read_file_step_breps(path, 1e-7, &ids));
    std::filesystem::remove(path);
    MINI_CHECK(shapes.size() == 1 && ids.size() == 1);
    MINI_CHECK(shapes[0].is_valid() && shapes[0].is_solid());
    MINI_CHECK(std::abs(shapes[0].volume_exact() - 2.0 * Tolerance::PI) < 1e-12);
    MINI_CHECK(step_uncertified_pcurves(shapes[0]) == 0);
    const auto& side = shapes[0].m_faces[1];
    std::vector<int> wire;
    for (const auto& edge : shapes[0].wire_edges(side.wires[0]))
        wire.push_back(ids[0].edges[edge.index]);
    std::sort(wire.begin(), wire.end());
    MINI_CHECK(ids[0].faces == std::vector<int>({25, 46, 34}));
    MINI_CHECK(wire == std::vector<int>({-16, -16, 0, 0, 8}));
}
MINI_TEST("FileStep", "BRep Read Hole Across The Seam Joins The Loop") {
    // a window across the seam angle 0.3, closed by a face of its own: its arcs are split on the seam, which runs up to it and on from it
    const std::string path = serialization_path("seamless_window.step");
    std::ofstream(path) << step_fixture("seamless_window.step");
    std::vector<file_step::StepIds> ids;
    const auto shapes = nurbs_breps(file_step::read_file_step_breps(path, 1e-7, &ids));
    std::filesystem::remove(path);
    MINI_CHECK(shapes.size() == 1 && shapes[0].is_valid() && shapes[0].is_solid());
    MINI_CHECK(std::abs(shapes[0].volume_exact() - 2.0 * Tolerance::PI) < 1e-12);
    MINI_CHECK(step_uncertified_pcurves(shapes[0]) == 0);
    const auto& side = shapes[0].m_faces[1];
    std::vector<int> wire;
    for (const auto& edge : shapes[0].wire_edges(side.wires[0]))
        wire.push_back(ids[0].edges[edge.index]);
    std::sort(wire.begin(), wire.end());
    MINI_CHECK(ids[0].faces == std::vector<int>({25, 89, 34, 82}) && side.wires.size() == 1);
    MINI_CHECK(wire == std::vector<int>({-64, -64, -53, -53, -16, -16, 0, 0, 0, 0, 8, 58, 69}));
}
MINI_TEST("FileStep", "BRep Read Edge Split On A Seam Leaves Its Pieces Only") {
    const auto shapes = step_read_text(step_fixture("seamless_window.step"), "seamless_window_pieces.step");
    MINI_CHECK(shapes.size() == 1 && shapes[0].is_solid());
    std::vector<int> uses(shapes[0].m_edges.size(), 0);
    for (const BRepWire& wire : shapes[0].m_wires)
        for (const BRepRef& edge : wire.edges)
            uses[edge.index]++;
    MINI_CHECK(std::count(uses.begin(), uses.end(), 2) == 11 && uses.size() == 11);
}
MINI_TEST("FileStep", "BRep Read Loose Circle On Cone Carries Its Distance") {
    // a circle 1e-4 wider than the cone is 1e-4 cos(semi-angle) from it along the normal, enlarged by BRepLib_ValidateEdge::UpdateTolerance
    const auto shapes = step_read_text(step_fixture("loose_cone.step"), "loose_cone.step");
    MINI_CHECK(shapes.size() == 1 && shapes[0].is_solid());
    double edge = 0.0;
    for (const auto& e : shapes[0].m_edges)
        edge = std::max(edge, e.tolerance);
    MINI_CHECK(std::abs(edge - 1.00001 * 1e-4 * std::cos(std::atan(0.5))) < 1e-12);
}
MINI_TEST("FileStep", "BRep Read Cone Through Its Circles Where They Miss It Out Of Proportion") {
    // a semi-angle of atan(-0.75) turned to radians twice: the top circle is 0.74 from that cone, over half of the 1.25 between the circles
    std::string text = step_fixture("loose_cone.step");
    for (const auto& [from, to] : {std::pair<std::string, std::string>{"0.5001", "0.25"}, {"-0.4636476090008061", "-0.011231213"}})
        for (size_t at = text.find(from); at != std::string::npos; at = text.find(from, at + to.size()))
            text.replace(at, from.size(), to);
    const auto shapes = step_read_text(text, "unit_cone.step");
    MINI_CHECK(shapes.size() == 1 && shapes[0].is_valid() && shapes[0].is_solid());
    double edge = 0.0;
    for (const auto& e : shapes[0].m_edges)
        edge = std::max(edge, e.tolerance);
    MINI_CHECK(edge < 1e-9);
    const auto [volume, leak] = brep_measure::volume_closure(shapes[0]);
    MINI_CHECK(leak < 1e-8 && std::abs(volume - Tolerance::PI * 1.3125 / 3.0) < 1e-12 + leak);
}
MINI_TEST("FileStep", "BRep Read Cone Through Its Circles A File's Scatter Off Its Axis") {
    // as above, with the top circle 1e-5 off the cone's axis as a file's points scatter (nist main_blocka_new): read through the circles all the same,
    // the circle carrying its distance from that cone, 1e-5 cos(atan(0.75)) along the normal
    std::string text = step_fixture("loose_cone.step");
    for (const auto& [from, to] : {std::pair<std::string, std::string>{"0.5001", "0.25"}, {"-0.4636476090008061", "-0.011231213"}, {"#9=CARTESIAN_POINT('',(0.25,", "#9=CARTESIAN_POINT('',(0.25001,"},
             {"#11=CARTESIAN_POINT('',(0.0,", "#11=CARTESIAN_POINT('',(0.00001,"}})
        for (size_t at = text.find(from); at != std::string::npos; at = text.find(from, at + to.size()))
            text.replace(at, from.size(), to);
    const auto shapes = step_read_text(text, "scattered_cone.step");
    MINI_CHECK(shapes.size() == 1 && shapes[0].is_valid() && shapes[0].is_solid());
    double edge = 0.0;
    for (const auto& e : shapes[0].m_edges)
        edge = std::max(edge, e.tolerance);
    MINI_CHECK(std::abs(edge - 1.00001 * 1e-5 * std::cos(std::atan(0.75))) < 1e-12);
    const auto [volume, leak] = brep_measure::volume_closure(shapes[0]);
    MINI_CHECK(leak < 1e-5 && std::abs(volume - Tolerance::PI * 1.3125 / 3.0) < 1e-9);
}
MINI_TEST("FileStep", "BRep Read Entity Ids And Counts") {
    const std::string path = serialization_path("ids_cube.step");
    std::ofstream(path) << step_fixture("senses_cube.step");
    std::vector<file_step::StepIds> ids;
    const auto shapes = nurbs_breps(file_step::read_file_step_breps(path, 1e-7, &ids));
    const auto counts = file_step::read_file_step_entity_counts(path);
    std::filesystem::remove(path);
    MINI_CHECK(shapes.size() == 1 && ids.size() == 1);
    MINI_CHECK(ids[0].faces == std::vector<int>({44, 72, 92, 108, 124, 136}));
    MINI_CHECK(ids[0].edges.size() == shapes[0].m_edges.size());
    MINI_CHECK(std::count(ids[0].edges.begin(), ids[0].edges.end(), 0) == 0);
    MINI_CHECK(counts.at("ADVANCED_FACE") == 5 && counts.at("FACE_SURFACE") == 1);
}
MINI_TEST("FileStep", "BRep Read Assembly Places Each Instance") {
    // the cube placed twice under an assembly, the second turned a quarter about z, as STEPControl_ActorRead transfers it
    std::string text = step_fixture("senses_cube.step");
    text.insert(text.rfind("ENDSEC;"),
        "#900=CARTESIAN_POINT('',(0.,0.,0.));#901=DIRECTION('',(0.,0.,1.));#902=DIRECTION('',(1.,0.,0.));#903=AXIS2_PLACEMENT_3D('',#900,#901,#902);\n"
        "#904=CARTESIAN_POINT('',(10.,0.,0.));#905=AXIS2_PLACEMENT_3D('',#904,#901,#902);\n"
        "#906=CARTESIAN_POINT('',(0.,5.,0.));#907=DIRECTION('',(0.,1.,0.));#908=AXIS2_PLACEMENT_3D('',#906,#901,#907);\n"
        "#910=PRODUCT_DEFINITION('assembly','',$,$);#911=PRODUCT_DEFINITION('cube','',$,$);\n"
        "#912=PRODUCT_DEFINITION_SHAPE('','',#910);#913=PRODUCT_DEFINITION_SHAPE('','',#911);\n"
        "#914=SHAPE_REPRESENTATION('',(#903,#905,#908),#143);\n"
        "#915=SHAPE_DEFINITION_REPRESENTATION(#912,#914);#916=SHAPE_DEFINITION_REPRESENTATION(#913,#144);\n"
        "#917=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#910,#911,$);#918=PRODUCT_DEFINITION_SHAPE('','',#917);\n"
        "#919=ITEM_DEFINED_TRANSFORMATION('','',#903,#905);\n"
        "#920=(REPRESENTATION_RELATIONSHIP('','',#144,#914)REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#919)SHAPE_REPRESENTATION_RELATIONSHIP());\n"
        "#921=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#920,#918);\n"
        "#922=NEXT_ASSEMBLY_USAGE_OCCURRENCE('2','','',#910,#911,$);#923=PRODUCT_DEFINITION_SHAPE('','',#922);\n"
        "#924=ITEM_DEFINED_TRANSFORMATION('','',#903,#908);\n"
        "#925=(REPRESENTATION_RELATIONSHIP('','',#144,#914)REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#924)SHAPE_REPRESENTATION_RELATIONSHIP());\n"
        "#926=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#925,#923);\n");
    const auto shapes = step_read_text(text, "assembly_cube.step");
    MINI_CHECK(shapes.size() == 2);
    const std::array<std::array<double, 4>, 2> boxes = {{{10, 11, 0, 1}, {-1, 0, 5, 6}}};
    for (size_t i = 0; i < shapes.size(); i++) {
        double box[4] = {INFINITY, -INFINITY, INFINITY, -INFINITY};
        for (const auto& v : shapes[i].m_vertices)
            for (int d = 0; d < 2; d++) {
                box[2 * d] = std::min(box[2 * d], v.point[d]);
                box[2 * d + 1] = std::max(box[2 * d + 1], v.point[d]);
            }
        for (int k = 0; k < 4; k++)
            MINI_CHECK(std::abs(box[k] - boxes[i][k]) < 1e-12);
        MINI_CHECK(shapes[i].is_solid() && std::abs(shapes[i].volume_exact() - 1.0) < 1e-12);
    }
}
MINI_TEST("FileStep", "BRep Read Representation Placed By Its Own Axis") {
    // STEPControl_ActorRead moves a root product's representation by its AXIS2_PLACEMENT_3D, unless an ITEM_DEFINED_TRANSFORMATION takes the axis
    const std::string placed = "#914=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#138,#908),#143);";
    MINI_CHECK(step_cubes_at(placed, {{-1, 0, 5, 6}}));
    MINI_CHECK(step_cubes_at(placed + "#919=ITEM_DEFINED_TRANSFORMATION('','',#903,#908);", {{0, 1, 0, 1}}));
}
MINI_TEST("FileStep", "BRep Read Mapped Items Place Their Representation") {
    // the cube's representation mapped onto an axis and by an operator, then both moved by the axis of the representation holding them
    const std::string mapped =
        "#920=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#138,#903),#143);#930=REPRESENTATION_MAP(#903,#920);#931=MAPPED_ITEM('',#930,#908);\n"
        "#932=CARTESIAN_POINT('',(0.,7.,0.));#933=DIRECTION('',(-1.,0.,0.));#934=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','','',#907,#933,#932,1.,#901);\n"
        "#935=MAPPED_ITEM('',#930,#934);\n";
    MINI_CHECK(step_cubes_at(mapped + "#914=SHAPE_REPRESENTATION('',(#931,#935,#903),#143);", {{-1, 0, 5, 6}, {-1, 0, 7, 8}}));
    MINI_CHECK(step_cubes_at(mapped + "#914=SHAPE_REPRESENTATION('',(#931,#908),#143);", {{-6, -5, 4, 5}}));
}
MINI_TEST("FileStep", "BRep Write Assembly Places Each Instance") {
    // one cube written once and placed twice, the second turned a quarter about z; read back with its part and placements, each
    // instance the cube as a file of its own reads it, placed
    const auto cube = step_read_text(step_fixture("senses_cube.step"), "senses_cube.step");
    const Xform moved = Xform::translation(10, 0, 0);
    const Xform turned = Xform::from_matrix({0, 1, 0, 0, -1, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 1});
    const std::string path = serialization_path("assembly_written.step");
    MINI_CHECK(file_step::write_file_step_brep(cube[0], path));
    const auto alone = nurbs_breps(file_step::read_file_step_breps(path));
    MINI_CHECK(file_step::write_file_step_assembly(cube, {{0, moved}, {0, turned}}, "assembly", path));
    MINI_CHECK(!file_step::write_file_step_assembly(cube, {{1, moved}}, "assembly", path));
    std::vector<BRep> parts;
    std::vector<std::pair<int, Xform>> instances;
    const auto shapes = nurbs_breps(file_step::read_file_step_breps(path, 1e-7, nullptr, &parts, &instances));
    std::filesystem::remove(path);
    MINI_CHECK(shapes.size() == 2 && parts.size() == 1 && instances.size() == 2);
    MINI_CHECK(instances[0].first == 0 && instances[1].first == 0 && instances[0].second.m == moved.m && instances[1].second.m == turned.m);
    for (size_t i = 0; i < shapes.size(); i++) {
        const BRep expected = alone[0].transformed(i == 0 ? moved : turned);
        for (size_t k = 0; k < expected.m_vertices.size(); k++)
            MINI_CHECK(shapes[i].m_vertices[k].point.distance(expected.m_vertices[k].point) == 0.0);
        MINI_CHECK(shapes[i].is_solid() && shapes[i].volume_exact() == expected.volume_exact());
    }
}
MINI_TEST("FileStep", "BRep Read Geometric Curve Set As Vertices And Edges") {
    std::string text = step_fixture("senses_cube.step");
    text.insert(text.rfind("ENDSEC;"), "#930=CARTESIAN_POINT('',(1.,2.,3.));#931=GEOMETRIC_CURVE_SET('',(#930));\n");
    const auto shapes = step_read_text(text, "curve_set_cube.step");
    MINI_CHECK(shapes.size() == 2 && shapes[1].face_count() == 0 && shapes[1].m_vertices.size() == 1);
    MINI_CHECK(shapes[1].m_vertices[0].point.distance(Point(1, 2, 3)) == 0.0);
}
MINI_TEST("FileStep", "BRep Read Face Of Two Outer Loops As Two Faces") {
    // two disjoint counterclockwise loops bound a face each, as ShapeFix_Face::FixSplitFace splits them
    const auto shapes = step_read_text(step_fixture("two_patches.step"), "two_patches.step");
    MINI_CHECK(shapes.size() == 1 && shapes[0].face_count() == 2);
    for (const auto& face : shapes[0].m_faces)
        MINI_CHECK(face.wires.size() == 1);
}
MINI_TEST("FileStep", "BRep Read Clockwise Loop Outside The Others As A Face") {
    // the second patch turned around: it lies in no other loop, so it bounds a face and is no hole, as ShapeFix_Face::FixOrientation turns it
    std::string text = step_fixture("two_patches.step");
    text.replace(text.find("#68=FACE_BOUND('',#67,.T.)"), 26, "#68=FACE_BOUND('',#67,.F.)");
    const auto shapes = step_read_text(text, "turned_patch.step");
    MINI_CHECK(shapes.size() == 1 && shapes[0].face_count() == 2);
    for (const auto& face : shapes[0].m_faces)
        MINI_CHECK(face.wires.size() == 1);
}
MINI_TEST("FileStep", "BRep Read Hole Drawn Outside Its Boundary As A Hole") {
    // a hole of a torus patch across the angle where the tube's begins, so drawn a turn away from the boundary, and one of a disc closer to the rim than the chords of a coarse polygon
    const auto shapes = step_read_text(step_fixture("holes_apart.step"), "holes_apart.step");
    MINI_CHECK(shapes.size() == 1 && shapes[0].face_count() == 2);
    for (const auto& face : shapes[0].m_faces)
        MINI_CHECK(face.wires.size() == 2);
}
MINI_TEST("FileStep", "BRep Read Loop Back Through Its Vertex As Two Wires") {
    // one loop around a square and on from the same vertex around a clockwise triangle: the boundary and a hole touching it, as
    // ShapeFix_Face::FixLoopWire splits them
    const auto shapes = step_read_text(step_fixture("keyhole_loop.step"), "keyhole_loop.step");
    MINI_CHECK(shapes.size() == 1 && shapes[0].face_count() == 1 && shapes[0].m_faces[0].wires.size() == 2);
    MINI_CHECK(shapes[0].wire_edges(shapes[0].m_faces[0].wires[0]).size() == 5 && shapes[0].wire_edges(shapes[0].m_faces[0].wires[1]).size() == 3);
}
MINI_TEST("FileStep", "BRep Read Degenerated Edge Only Where A Gap Spans No Length") {
    // a projected gap at a collapsed row takes a degenerated edge; one along the surface between edge ends around their vertex does not,
    // as ShapeFix_Wire::FixLacking asks ShapeAnalysis_Surface::IsDegenerated at ratio 10
    const auto shapes = step_read_text(step_fixture("lacking_gaps.step"), "lacking_gaps.step");
    MINI_CHECK(shapes.size() == 1 && shapes[0].face_count() == 2);
    std::array<int, 2> degenerated = {0, 0}, edges = {0, 0};
    for (int f = 0; f < 2; f++)
        for (const auto& wire : shapes[0].m_faces[f].wires)
            for (const auto& edge : shapes[0].wire_edges(wire)) {
                edges[f]++;
                degenerated[f] += shapes[0].m_edges[edge.index].degenerated;
            }
    MINI_CHECK(edges[0] == 4 && degenerated[0] == 1 && edges[1] == 3 && degenerated[1] == 0);
}
MINI_TEST("FileStep", "BRep Read Degenerated Edge At A Pole Off Its Vertex") {
    // the apex 0.6 off its edges' ends: the side of the surface that shrinks to a point takes its edge whatever the vertex's tolerance, as in OCCT's read
    // (ShapeFix_Wire::FixDegenerated)
    std::string text = step_fixture("lacking_gaps.step");
    text.replace(text.find("#10=CARTESIAN_POINT('',(0.5,1.0,0.0));"), 38, "#10=CARTESIAN_POINT('',(0.5,1.6,0.0));");
    const auto shapes = step_read_text(text, "lacking_reach.step");
    MINI_CHECK(shapes.size() == 1 && shapes[0].edge_count() == 7);
    MINI_CHECK(std::count_if(shapes[0].m_edges.begin(), shapes[0].m_edges.end(), [](const auto& edge) { return edge.degenerated; }) == 1);
}
MINI_TEST("FileStep", "BRep Read Degenerated Edge At The Apex Of A Spindle Torus") {
    // The upper half of a torus that crosses its axis, cut by two planes through it: the meridians meet at the apex 120 degrees up the tube, half a turn apart in u.
    const auto shapes = step_read_text(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n"
        "#1=CARTESIAN_POINT('',(0.,0.,0.));#2=CARTESIAN_POINT('',(3.,0.,0.));#3=CARTESIAN_POINT('',(-3.,0.,0.));\n"
        "#4=CARTESIAN_POINT('',(0.,0.,1.7320508075688772));#5=CARTESIAN_POINT('',(-1.,0.,0.));#6=CARTESIAN_POINT('',(1.,0.,0.));\n"
        "#7=DIRECTION('',(0.,0.,1.));#8=DIRECTION('',(1.,0.,0.));#9=DIRECTION('',(-1.,0.,0.));#10=DIRECTION('',(0.,1.,0.));#11=DIRECTION('',(0.,-1.,0.));\n"
        "#12=AXIS2_PLACEMENT_3D('',#1,#7,#8);#13=AXIS2_PLACEMENT_3D('',#5,#10,#9);#14=AXIS2_PLACEMENT_3D('',#6,#11,#8);#15=AXIS2_PLACEMENT_3D('',#1,#11,#8);\n"
        "#16=TOROIDAL_SURFACE('',#12,1.,2.);#17=PLANE('',#12);#18=PLANE('',#15);\n"
        "#19=CIRCLE('',#12,3.);#20=CIRCLE('',#13,2.);#21=CIRCLE('',#14,2.);#22=VECTOR('',#9,1.);#23=LINE('',#2,#22);\n"
        "#24=VERTEX_POINT('',#2);#25=VERTEX_POINT('',#3);#26=VERTEX_POINT('',#4);\n"
        "#27=EDGE_CURVE('',#24,#25,#19,.T.);#28=EDGE_CURVE('',#25,#26,#20,.T.);#29=EDGE_CURVE('',#24,#26,#21,.T.);#30=EDGE_CURVE('',#24,#25,#23,.T.);\n"
        "#31=ORIENTED_EDGE('',*,*,#27,.T.);#32=ORIENTED_EDGE('',*,*,#28,.T.);#33=ORIENTED_EDGE('',*,*,#29,.F.);#34=ORIENTED_EDGE('',*,*,#27,.F.);\n"
        "#35=ORIENTED_EDGE('',*,*,#30,.T.);#36=ORIENTED_EDGE('',*,*,#30,.F.);#37=ORIENTED_EDGE('',*,*,#29,.T.);#38=ORIENTED_EDGE('',*,*,#28,.F.);\n"
        "#39=EDGE_LOOP('',(#31,#32,#33));#40=EDGE_LOOP('',(#34,#35));#41=EDGE_LOOP('',(#36,#37,#38));\n"
        "#42=FACE_OUTER_BOUND('',#39,.T.);#43=FACE_OUTER_BOUND('',#40,.T.);#44=FACE_OUTER_BOUND('',#41,.T.);\n"
        "#45=ADVANCED_FACE('',(#42),#16,.T.);#46=ADVANCED_FACE('',(#43),#17,.F.);#47=ADVANCED_FACE('',(#44),#18,.T.);\n"
        "#48=CLOSED_SHELL('',(#45,#46,#47));#49=MANIFOLD_SOLID_BREP('',#48);\nENDSEC;\nEND-ISO-10303-21;\n", "spindle_torus.step");
    const double pi = std::numbers::pi;
    MINI_CHECK(shapes.size() == 1 && shapes[0].is_solid());
    MINI_CHECK(std::count_if(shapes[0].m_edges.begin(), shapes[0].m_edges.end(), [](const auto& edge) { return edge.degenerated; }) == 1);
    MINI_CHECK(std::abs(shapes[0].volume_exact() - (4.0 * pi * pi / 3.0 + 1.5 * std::sqrt(3.0) * pi)) < 1e-6);
    // The half of the torus the face covers is the one its meridians bound: a drill through it ends on the dome. The volume is the dome's height integrated over the drill's disc.
    const BRep drill = BRep::create_cylinder(0.4, 4.0).transformed(Xform::translation(0.1, 0.5, -1.0));
    MINI_CHECK(std::abs(brep_measure::volume(bop::apply(shapes[0], drill, bop::Operation::Intersection)) - 0.974457025083) < 1e-6);
}
MINI_TEST("FileStep", "BRep Read Degenerated Edges Where The Surface's Resolution Opens A Gap") {
    // a face of screw_driver1.stp, a rational surface: BSplSLib::Resolution closes the gaps of 6e-9 in uv at two vertices and opens those of 7e-6 and 2e-5 at two others
    const auto shapes = step_read_text(step_fixture("collapsed_corners.step"), "collapsed_corners.step");
    MINI_CHECK(shapes.size() == 1 && shapes[0].edge_count() == 8);
    std::vector<double> z;
    for (const auto& edge : shapes[0].m_edges)
        if (edge.degenerated)
            z.push_back(shapes[0].m_vertices[edge.start_vertex].point[2]);
    MINI_CHECK(z.size() == 2 && std::abs(z[0] - 101.93) < 0.01 && std::abs(z[1] - 101.93) < 0.01);
}
MINI_TEST("FileStep", "BRep Read File Pcurves Cut At The Ends Of Their Curves") {
    // a face of 00290572_chamfer_12.step, its pcurves up to 0.05 off their curves: cut at the points nearest to the curves' ends (ShapeFix_EdgeProjAux) they leave
    // a gap at each of its three vertices, the uv of the ends as OCCT reads them
    const auto shapes = step_read_text(step_fixture("collapsed_chamfer.step"), "collapsed_chamfer.step");
    MINI_CHECK(shapes.size() == 1 && shapes[0].edge_count() == 6);
    const std::array<std::array<double, 4>, 3> occt = {{{0.703158, 0.736711, 0.697465, 0.741793}, {-2.68748, -0.842798, 0.2513, -0.235003}, {0.650671, -0.965542, 0.650722, -0.964195}}};
    size_t found = 0;
    for (const auto& edge : shapes[0].m_edges)
        if (edge.degenerated) {
            const Curve2d& c = shapes[0].m_curves_2d[edge.pcurves[0].curve_2d_index];
            const Point a = c.point_at(c.domain().first), b = c.point_at(c.domain().second);
            found += std::any_of(occt.begin(), occt.end(), [&](const auto& g) {
                return std::max({std::abs(a[0] - g[0]), std::abs(a[1] - g[1]), std::abs(b[0] - g[2]), std::abs(b[1] - g[3])}) < 1e-5;
            });
        }
    MINI_CHECK(found == 3);
}
MINI_TEST("FileStep", "BRep Read Uv Gap On A Cylinder Closed By Tolerance") {
    // a vertex 7e-10 off the arc it starts, read at tolerance 1e-12: the line and the arc meet 7e-10 apart in uv on a surface without a pole or an apex,
    // so no degenerated edge (ShapeFix_Wire::FixLacking asks ShapeAnalysis_Surface::IsDegenerated)
    const auto path = std::filesystem::path(__FILE__).parent_path().parent_path() / "tests/fixtures/step/quarter_cylinder.step";
    const auto shapes = file_step::read_file_step_breps(path.string(), 1e-12);
    MINI_CHECK(shapes.size() == 1 && shapes[0].edge_count() == 4);
    MINI_CHECK(std::none_of(shapes[0].m_edges.begin(), shapes[0].m_edges.end(), [](const auto& edge) { return edge.degenerated; }));
}
MINI_TEST("FileStep", "BRep Read Arc Without Pcurve Carries Its Straight Pcurve Distance") {
    // a rational quarter arc on a cylinder without a pcurve in the file: OCCT projects it as the straight pcurve linear in the arc's parameter and
    // ShapeFix_Edge::FixSameParameter leaves the edge their distance at the same parameter, 0.016 under a file's uncertainty of 0.05
    std::string text = step_fixture("quarter_cylinder.step");
    text.insert(text.find("ENDSEC;\nEND-ISO"), "#37=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.05),$,'','');\n");
    const auto shapes = step_read_text(text, "quarter_cylinder_loose.step");
    double arc = 0.0;
    for (const auto& e : shapes[0].m_edges)
        arc = std::max(arc, e.tolerance);
    MINI_CHECK(std::abs(arc - 0.016008624439243925) < 1e-9);
}

MINI_TEST("FileStep", "BRep Read Seam Given One Line Twice And Hole At The Turn") {
    // two faces of nist_edm/chamber.stp: a tube closed in v whose seam edge has both its pcurves on the line v = 0 in the file, and a full-turn
    // cylinder with a hole next to its seam: the seam's second pcurve lies a period across, the hole in the turn of the outer loop
    const auto shapes = step_read_text(step_fixture("seam_on_one_line.step"), "seam_on_one_line.step");
    MINI_CHECK(shapes.size() == 1 && shapes[0].face_count() == 2);
    const BRep& b = shapes[0];
    const auto [v0, v1] = b.m_surfaces[b.m_faces[0].surface_index].domain(1);
    int seams = 0;
    for (const BRepEdge& e : b.m_edges)
        for (const BRepCurveOnSurface& pc : e.pcurves)
            if (pc.surface_index == b.m_faces[0].surface_index && pc.curve_2d_index_2 >= 0) {
                const double a = b.m_curves_2d[pc.curve_2d_index].point_at(b.pcurve_range(pc, false).first)[1];
                const double z = b.m_curves_2d[pc.curve_2d_index_2].point_at(b.pcurve_range(pc, true).first)[1];
                seams += std::abs(std::abs(a - z) - (v1 - v0)) < 1e-9;
            }
    MINI_CHECK(seams == 1);
    std::array<double, 2> lo = {1e300, 1e300}, hi = {-1e300, -1e300};
    for (size_t w = 0; w < b.m_faces[1].wires.size() && w < 2; w++)
        for (const BRepRef& use : b.wire_edges(b.m_faces[1].wires[w]))
            for (const BRepCurveOnSurface& pc : b.m_edges[use.index].pcurves)
                if (pc.surface_index == b.m_faces[1].surface_index)
                    for (int k = 0; k <= 8; k++) {
                        const auto [t0, t1] = b.pcurve_range(pc, false);
                        const double u = b.m_curves_2d[pc.curve_2d_index].point_at(t0 + (t1 - t0) * k / 8.0)[0];
                        lo[w] = std::min(lo[w], u);
                        hi[w] = std::max(hi[w], u);
                    }
    MINI_CHECK(b.m_faces[1].wires.size() == 2 && lo[0] < lo[1] && hi[1] < hi[0]);
    const std::vector<Mesh> meshes = b.face_meshes();
    MINI_CHECK(meshes.size() == 2 && meshes[0].number_of_faces() > 0 && meshes[1].number_of_faces() > 0);
}

MINI_TEST("FileStep", "Analytic Entities Kept And Written") {
    const std::filesystem::path dir = std::filesystem::temp_directory_path() / "session_step_analytic";
    std::filesystem::create_directories(dir);
    const double pi = 3.14159265358979323846;
    const std::vector<std::tuple<BRep, double, std::string, Surface::Kind>> solids = {
        {BRep::create_cylinder(1.5, 4), pi * 9.0, "CYLINDRICAL_SURFACE", Surface::Kind::Cylinder}, {BRep::create_cone(1.5, 4), pi * 3.0, "CONICAL_SURFACE", Surface::Kind::Cone},
        {BRep::create_frustum(2, 1, 3), pi * 7.0, "CONICAL_SURFACE", Surface::Kind::Cone}, {BRep::create_sphere(1.5), pi * 4.5, "SPHERICAL_SURFACE", Surface::Kind::Sphere},
        {BRep::create_torus(3, 1), 6.0 * pi * pi, "TOROIDAL_SURFACE", Surface::Kind::Torus}, {BRep::create_box(2, 3, 4), 24.0, "PLANE", Surface::Kind::Plane},
        {BRep::create_block_with_hole(4, 4, 2, 1), 32.0 - 2.0 * pi, "CYLINDRICAL_SURFACE", Surface::Kind::Cylinder}};
    const Xform move = Xform::translation(3, -2, 5) * Xform::rotation_z(0.7) * Xform::rotation_x(0.4);
    for (const auto& [solid, volume, entity, kind] : solids)
        for (const Xform& placed : {Xform::identity(), move, Xform::scale_xyz(1, -1, 1)}) {
            const BRep source = solid.transformed(placed);
            const std::string path = (dir / (solid.name + ".step")).string();
            MINI_CHECK(file_step::write_file_step_brep(source, path));
            std::stringstream text;
            text << std::ifstream(path).rdbuf();
            MINI_CHECK(text.str().find(entity + "(") != std::string::npos && text.str().find("B_SPLINE_SURFACE") == std::string::npos);
            MINI_CHECK(text.str().find("B_SPLINE_CURVE") == std::string::npos && text.str().find("PCURVE") == std::string::npos);
            MINI_CHECK(kind == Surface::Kind::Plane || kind == Surface::Kind::Sphere || kind == Surface::Kind::Torus || text.str().find("CIRCLE(") != std::string::npos);
            const std::vector<BRep> read = file_step::read_file_step_breps(path);
            MINI_CHECK(read.size() == 1);
            const BRep& b = read[0];
            MINI_CHECK(std::any_of(b.m_surfaces.begin(), b.m_surfaces.end(), [&](const Surface& s) { return s.kind() == kind; }));
            for (const BRepFace& f : b.m_faces)
                MINI_CHECK(b.m_surfaces[f.surface_index].kind() != Surface::Kind::Nurbs);
            for (int e = 0; e < b.edge_count(); ++e)
                MINI_CHECK(b.m_edges[e].degenerated || b.m_curves_3d[b.m_edges[e].curve_3d_index].kind() == Curve::Kind::Line || b.m_curves_3d[b.m_edges[e].curve_3d_index].kind() == Curve::Kind::Circle);
            // The file's placement is kept: a face's surface is one of the source's, whatever window it was read in.
            for (const BRepFace& f : b.m_faces)
                MINI_CHECK(std::any_of(source.m_surfaces.begin(), source.m_surfaces.end(), [&](const Surface& s) { return s.coincident(b.m_surfaces[f.surface_index], 1e-9) != 0; }));
            // A mirrored solid is inside out, its volume negative: the file's is read as the body it bounds.
            MINI_CHECK(std::abs(std::abs(source.volume_exact()) - volume) < 1e-7);
            MINI_CHECK(b.is_valid() && b.is_solid() && std::abs(b.volume_exact() - volume) < 1e-7);
            // Along every edge its pcurve on the surface, in true parameters, is the 3D curve.
            double gap = 0.0;
            for (int e = 0; e < b.edge_count(); ++e)
                for (const BRepCurveOnSurface& use : b.m_edges[e].pcurves)
                    for (int k = 0; k < (use.curve_2d_index_2 >= 0 ? 2 : 1) && !b.m_edges[e].degenerated; ++k)
                        for (double f : {0.0, 0.3, 0.5, 0.8, 1.0}) {
                            const Curve world = b.edge_curve(e);
                            const Curve2d pc = b.pcurve(use, k == 1);
                            const Point uv = pc.point_at(pc.domain().first + f * (pc.domain().second - pc.domain().first));
                            gap = std::max(gap, b.m_surfaces[use.surface_index].point_at(uv[0], uv[1]).distance(world.point_at(world.domain().first + f * (world.domain().second - world.domain().first))));
                        }
            MINI_CHECK(gap < 1e-9);
            const BRep plain = b.as_nurbs();
            MINI_CHECK(plain.is_nurbs() && plain.is_valid() && plain.is_solid() && std::abs(plain.volume_exact() - volume) < 1e-7);
        }
    const std::string bellow = "/home/user/laika_data/brep_boolean_bench/nist_edm/bellow.stp";
    if (std::filesystem::exists(bellow)) {
        int cones = 0;
        for (const BRep& b : file_step::read_file_step_breps(bellow))
            for (const Surface& s : b.m_surfaces)
                cones += s.kind() == Surface::Kind::Cone;
        MINI_CHECK(cones == 64);
    }
}

MINI_TEST("FileStep", "Sphere Cap With Its Seam To The Pole Round Trips") {
    // A cap of a sphere above a latitude: its loop runs the circle, up the seam to the pole and back down it. Read back, the seam is the loop's own: no second one is made to the pole.
    const double pi = 3.14159265358979323846, r = 2.0, v0 = 0.4, z0 = r * std::sin(v0), rho = r * std::cos(v0);
    const BRepOrientation F = BRepOrientation::Forward, R = BRepOrientation::Reversed;
    BRep b;
    const Point o(0, 0, 0);
    const Vector x(1, 0, 0), y(0, 1, 0), z(0, 0, 1);
    const int a = b.add_vertex(Point(rho, 0, z0)), n = b.add_vertex(Point(0, 0, r));
    const int e_circle = b.add_edge(b.add_curve_3d(Curve::circle(Point(0, 0, z0), x, y, rho)), a, a);
    const int e_seam = b.add_edge(b.add_curve_3d(Curve::circle(o, x, z, r, v0, 0.5 * pi)), a, n);
    const int e_pole = b.add_edge(-1, n, n);
    const int sphere = b.add_surface(Surface::sphere(o, z, x, r, {0.0, 2.0 * pi, v0, 0.5 * pi}));
    b.add_pcurve(e_circle, sphere, b.add_curve_2d(Curve2d::line(0, v0, 2.0 * pi, v0)));
    b.add_pcurve(e_seam, sphere, b.add_curve_2d(Curve::line(Point(2.0 * pi, 0, 0), Vector(0, 1, 0), v0, 0.5 * pi)), b.add_curve_2d(Curve::line(Point(0, 0, 0), Vector(0, 1, 0), v0, 0.5 * pi)));
    b.add_pcurve(e_pole, sphere, b.add_curve_2d(Curve2d::line(0, 0.5 * pi, 2.0 * pi, 0.5 * pi)));
    const int f_cap = b.add_face(sphere, {{b.add_wire({{e_circle, F}, {e_seam, F}, {e_pole, R}, {e_seam, R}}), F}});
    const int plane = b.add_surface(Surface::plane(Point(0, 0, z0), z * -1.0, x, {-r, r, -r, r}));
    b.add_pcurve(e_circle, plane, b.add_curve_2d(plane_pcurve(b.m_surfaces[plane], b.m_curves_3d[b.m_edges[e_circle].curve_3d_index])));
    const int f_disc = b.add_face(plane, {{b.add_wire({{e_circle, R}}), F}});
    b.add_solid({{b.add_shell({{f_cap, F}, {f_disc, F}}), F}});
    const double h = r - z0, volume = pi * h * h * (3.0 * r - h) / 3.0;
    MINI_CHECK(b.is_valid() && b.is_solid() && std::abs(b.volume_exact() - volume) < 1e-8);
    const std::string path = (std::filesystem::temp_directory_path() / "sphere_cap_seam.step").string();
    MINI_CHECK(file_step::write_file_step_brep(b, path));
    const std::vector<BRep> read = file_step::read_file_step_breps(path);
    MINI_CHECK(read.size() == 1 && read[0].face_count() == 2 && read[0].is_valid() && read[0].is_solid());
    MINI_CHECK(read.size() == 1 && std::abs(read[0].volume_exact() - volume) < 1e-8);
    MINI_CHECK(read.size() == 1 && std::count_if(read[0].m_surfaces.begin(), read[0].m_surfaces.end(), [](const Surface& s) { return s.kind() == Surface::Kind::Sphere; }) == 1);
}
MINI_TEST("FileStep", "BRep Read Circle Beside The Pole Of A Swept Surface") {
    // a quarter of a ball of revolution cut 0.002 beside its pole, about which the circle of the cut turns by half a turn within a hundredth of its range
    const auto shapes = step_read_text(step_fixture("ball_beside_pole.step"), "ball_beside_pole.step");
    MINI_CHECK(shapes.size() == 1 && shapes[0].is_valid() && shapes[0].is_solid());
    MINI_CHECK(std::abs(shapes[0].volume_exact() - Tolerance::PI * (2.0 / 3 - 0.002 + 0.002 * 0.002 * 0.002 / 3) / 2) < 1e-9);
    for (const BRepEdge& e : shapes[0].m_edges)
        MINI_CHECK(e.tolerance < 1e-8);
}
MINI_TEST("FileStep", "BRep Read Tolerance Of A Pcurve No Longer Its Edge's") {
    // the rim of the ball with the file's straight pcurve, within an uncertainty of 0.01: 0.0156 off the rim's rational curve at one parameter, but on the circle it is read as
    std::string text = step_fixture("ball_beside_pole.step");
    text.replace(text.find("1.E-07"), 6, "0.01");
    for (const BRepEdge& e : step_read_text(text, "ball_loose_rim.step")[0].m_edges)
        MINI_CHECK(e.tolerance < 1e-8);
}
MINI_TEST("FileStep", "BRep Read Arcs At The Closing Point Of Their Circle") {
    // pieces of a cylinder, the wall a surface of revolution whose arcs lie on closed B-spline circles, their pcurves given over the whole circles:
    // three quarters whose arcs end at the closing point, which is at both ends of the pcurves, and a half whose arcs run across it
    for (const auto& [name, share] : {std::pair{"arcs_to_closing_point.step", 0.75}, std::pair{"arcs_across_closing_point.step", 0.5}}) {
        const auto shapes = step_read_text(step_fixture(name), name);
        MINI_CHECK(shapes.size() == 1 && shapes[0].is_valid() && shapes[0].is_solid());
        MINI_CHECK(std::abs(shapes[0].volume_exact() - share * Tolerance::PI) < 1e-9);
        for (const BRepEdge& e : shapes[0].m_edges)
            MINI_CHECK(e.tolerance < 1e-8);
    }
}
MINI_TEST("FileStep", "BRep Read Face Whose Pcurves Run On Past Where Its Surface Closes") {
    // half a cylinder whose wall is a rational B-spline closed, not periodic, over v in [0, 1]: the wall's pcurves run over [0.75, 1.25], across where it closes
    const auto shapes = step_read_text(step_fixture("half_across_closure.step"), "half_across_closure.step");
    MINI_CHECK(shapes.size() == 1 && shapes[0].is_valid() && shapes[0].is_solid());
    MINI_CHECK(shapes.size() == 1 && std::abs(shapes[0].volume_exact() - 0.5 * Tolerance::PI) < 1e-9);
    for (const BRep& shape : shapes)
        for (const BRepEdge& e : shape.m_edges)
            MINI_CHECK(e.tolerance < 1e-8);
}
MINI_TEST("FileStep", "BRep Read Circles Whose Curves Run A Period From Their Pcurves") {
    // a fillet of revolution about a hole, its profile a B-spline over [4.958, 2 pi]: the original curves of two meridian circles run over [-1.325, 0], and the
    // refit of their pcurves took its guesses from the pcurves outside their span; one fell on another branch and the edge 1e16 off
    const auto shapes = step_read_text(step_fixture("meridians_a_period_apart.step"), "meridians_a_period_apart.step");
    MINI_CHECK(shapes.size() == 1 && shapes[0].is_valid() && shapes[0].is_solid());
    MINI_CHECK(shapes.size() == 1 && std::abs(shapes[0].volume_exact() - 470.3966) < 1e-3);
    for (const BRep& shape : shapes)
        for (const BRepEdge& e : shape.m_edges)
            MINI_CHECK(e.tolerance < 1e-6);
}
MINI_TEST("FileStep", "BRep Read Loop Of A Plane Edge Cut Out") {
    // a cubic edge of a plane face that crosses itself at 0.5 -+ sqrt(21)/14, more than a unit from its vertices: ShapeFix_Wire::FixSelfIntersectingEdge cuts the loop out
    // a tenth of BSplCLib::Resolution(1) = 1/27 beyond the two parameters and lays a segment across
    const auto shapes = step_read_text(step_fixture("looped_edge.step"), "looped_edge.step");
    MINI_CHECK(shapes.size() == 1 && shapes[0].edge_count() == 2);
    int cubics = 0;
    for (const BRepEdge& e : shapes[0].m_edges) {
        const Curve& c = shapes[0].m_curves_3d[e.curve_3d_index];
        if (c.kind() != Curve::Kind::Nurbs || c.nurbs().degree() != 3)
            continue;
        cubics++;
        const NurbsCurve& n = c.nurbs();
        const double t1 = 0.5 - std::sqrt(21.0) / 14 - 0.1 / 27;
        MINI_CHECK(n.cv_count() == 10 && curve_self_intersection::intersect(n, 1e-10).points.empty());
        MINI_CHECK(std::abs(n.m_nurbsknot[3] - t1) < 1e-9 && std::abs(n.m_nurbsknot[6] - (1 - t1)) < 1e-9);
        MINI_CHECK(n.point_at(0.5).distance(Point(2, 9 * t1 * (1 - t1), 0)) < 1e-9 && n.point_at(0.1).distance(Point(1.408, 0.81, 0)) < 1e-9);
    }
    MINI_CHECK(cubics == 1);
}
MINI_TEST("FileStep", "BRep Read Edge Tolerance At Twenty Three Control Points") {
    NurbsSurface srf(3, false, 2, 2, 45, 2);
    srf.m_nurbsknot[1] = {0.0, 1.0};
    for (int j = 0; j <= 44; ++j) {
        const double u = j / 44.0;
        srf.m_nurbsknot[0][j] = u;
        srf.set_cv(j, 0, Point(u, 0.0, (j % 2) * 0.02));
        srf.set_cv(j, 1, Point(u, 1.0, 0.1 * u));
    }
    BRep b;
    const auto F = BRepOrientation::Forward;
    const int v0 = b.add_vertex(Point(0, 0, 0)), v1 = b.add_vertex(Point(1, 0, 0)), v2 = b.add_vertex(Point(1, 1, 0.1)), v3 = b.add_vertex(Point(0, 1, 0));
    const int e0 = b.add_edge(b.add_curve_3d(Curve::line(Point(0, 0, 0), Vector(1, 0, 0), 0.0, 1.0)), v0, v1);
    const int e1 = b.add_edge(b.add_curve_3d(Curve::line(Point(1, 0, 0), Vector(0, 1, 0.1), 0.0, 1.0)), v1, v2);
    const int e2 = b.add_edge(b.add_curve_3d(Curve::line(Point(1, 1, 0.1), Vector(-1, 0, -0.1), 0.0, 1.0)), v2, v3);
    const int e3 = b.add_edge(b.add_curve_3d(Curve::line(Point(0, 1, 0), Vector(0, -1, 0), 0.0, 1.0)), v3, v0);
    const int si = b.add_surface(Surface(srf));
    b.add_pcurve(e0, si, b.add_curve_2d(Curve2d::line(0, 0, 1, 0)));
    b.add_pcurve(e1, si, b.add_curve_2d(Curve2d::line(1, 0, 1, 1)));
    b.add_pcurve(e2, si, b.add_curve_2d(Curve2d::line(1, 1, 0, 1)));
    b.add_pcurve(e3, si, b.add_curve_2d(Curve2d::line(0, 1, 0, 0)));
    b.add_shell({{b.add_face(si, {{b.add_wire({{e0, F}, {e1, F}, {e2, F}, {e3, F}}), F}}), F}});
    const std::string path = serialization_path("control_23_fold.step");
    MINI_CHECK(file_step::write_file_step_brep(b, path));
    const std::vector<BRep> read = file_step::read_file_step_breps(path);
    std::filesystem::remove(path);
    MINI_CHECK(read.size() == 1 && read[0].edge_count() == 4);
    for (const BRepEdge& e : read[0].m_edges)
        MINI_CHECK(e.tolerance < 1e-6);
}
MINI_TEST("FileStep", "Hollow Solid Writes And Reads Back As BRepWithVoids") {
    const BRep hollow = bop::apply(BRep::create_box(10, 10, 10), BRep::create_box(6, 6, 6), bop::Operation::Difference);
    MINI_CHECK(hollow.is_valid() && hollow.is_solid() && hollow.solid_count() == 1 && hollow.shell_count() == 2);
    MINI_CHECK(std::abs(hollow.volume_exact() - 784.0) < 1e-8);
    const std::string path = serialization_path("hollow_box_voids.step");
    MINI_CHECK(file_step::write_file_step_brep(hollow, path));
    const auto counts = file_step::read_file_step_entity_counts(path);
    MINI_CHECK(counts.count("BREP_WITH_VOIDS") && counts.at("BREP_WITH_VOIDS") == 1);
    MINI_CHECK(counts.count("ORIENTED_CLOSED_SHELL") && counts.at("ORIENTED_CLOSED_SHELL") == 1);
    MINI_CHECK(!counts.count("MANIFOLD_SOLID_BREP"));
    const std::vector<BRep> read = file_step::read_file_step_breps(path);
    std::filesystem::remove(path);
    MINI_CHECK(read.size() == 1 && read[0].is_valid() && read[0].is_solid());
    MINI_CHECK(read[0].solid_count() == 1 && read[0].shell_count() == 2 && read[0].face_count() == 12);
    MINI_CHECK(std::abs(read[0].volume_exact() - 784.0) < 1e-8 && std::abs(read[0].volume() - 784.0) < 1e-4);
}
MINI_TEST("FileStep", "BRep Read Edge Through The Poles Of A Ball") {
    // Half a unit ball whose rim is one circle through both poles with its vertex beside them: the circle is split at each pole, where a degenerated edge joins its pieces, and no seam is laid over it.
    const double pi = 3.14159265358979323846;
    const std::vector<BRep> read = step_read_text(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n"
        "#1=CARTESIAN_POINT('',(0.,0.,0.));#2=DIRECTION('',(1.,0.,0.));#3=DIRECTION('',(0.,1.,0.));#4=DIRECTION('',(0.,0.,1.));#5=DIRECTION('',(0.,-1.,0.));\n"
        "#6=AXIS2_PLACEMENT_3D('',#1,#4,#2);#7=SPHERICAL_SURFACE('',#6,1.);#8=AXIS2_PLACEMENT_3D('',#1,#3,#2);#9=PLANE('',#8);\n"
        "#10=CARTESIAN_POINT('',(0.8,0.,0.6));#11=VERTEX_POINT('',#10);#12=AXIS2_PLACEMENT_3D('',#1,#5,#2);#13=CIRCLE('',#12,1.);#14=EDGE_CURVE('',#11,#11,#13,.T.);\n"
        "#15=ORIENTED_EDGE('',*,*,#14,.T.);#16=EDGE_LOOP('',(#15));#17=FACE_OUTER_BOUND('',#16,.T.);#18=ADVANCED_FACE('',(#17),#7,.T.);\n"
        "#19=ORIENTED_EDGE('',*,*,#14,.F.);#20=EDGE_LOOP('',(#19));#21=FACE_OUTER_BOUND('',#20,.T.);#22=ADVANCED_FACE('',(#21),#9,.T.);\n"
        "#23=CLOSED_SHELL('',(#18,#22));#24=MANIFOLD_SOLID_BREP('',#23);\nENDSEC;\nEND-ISO-10303-21;\n", "half_ball.step");
    MINI_CHECK(read.size() == 1 && read[0].is_valid() && read[0].is_solid());
    MINI_CHECK(read[0].face_count() == 2 && read[0].edge_count() == 5 && read[0].vertex_count() == 3 && std::abs(read[0].volume_exact() - pi * 2.0 / 3.0) < 1e-8);
    // With itself turned by 30 degrees about an axis across the poles it leaves and fills wedges.
    const BRep turned = read[0].transformed(Xform::rotation_x(30, true));
    for (const auto& [operation, share] : {std::pair{bop::Operation::Intersection, 150.0}, std::pair{bop::Operation::Union, 210.0}, std::pair{bop::Operation::Difference, 30.0}}) {
        bop::Report report;
        const BRep result = bop::apply(read[0], turned, operation, 0.0, &report);
        MINI_CHECK(report.solid && report.failure.empty() && std::abs(result.volume_exact() - share / 270.0 * pi) < 1e-8);
    }
}

MINI_TEST("FileStep", "BRep Read An Edge From The Seam Whose Pcurve Runs The Whole Curve") {
    // A rounded square tube with caps, its side face's loop starting with a bottom edge that runs from the seam over the first quarter of a curve the file gives the pcurve of for the whole curve, the bottom's other edge with none: projected, that edge started on the far side of the seam, and the loop with it
    const std::vector<BRep> read = step_read_text(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n"
        "#1=CARTESIAN_POINT('',(1.,0.,0.));#2=CARTESIAN_POINT('',(0.,-1.,0.));#3=CARTESIAN_POINT('',(1.,0.,1.));\n"
        "#11=VERTEX_POINT('',#1);#12=VERTEX_POINT('',#2);#13=VERTEX_POINT('',#3);\n"
        "#20=CARTESIAN_POINT('',(1.,0.,0.));#21=CARTESIAN_POINT('',(1.,-1.,0.));#22=CARTESIAN_POINT('',(-1.,-1.,0.));#23=CARTESIAN_POINT('',(-1.,1.,0.));#24=CARTESIAN_POINT('',(1.,1.,0.));#25=CARTESIAN_POINT('',(1.,0.,0.));\n"
        "#26=B_SPLINE_CURVE_WITH_KNOTS('',2,(#20,#21,#22,#23,#24,#25),.UNSPECIFIED.,.F.,.F.,(3,1,1,1,3),(0.,1.,2.,3.,4.),.UNSPECIFIED.);\n"
        "#30=CARTESIAN_POINT('',(1.,0.,0.));#31=CARTESIAN_POINT('',(1.,0.,1.));#32=CARTESIAN_POINT('',(1.,1.,0.));#33=CARTESIAN_POINT('',(1.,1.,1.));#34=CARTESIAN_POINT('',(-1.,1.,0.));#35=CARTESIAN_POINT('',(-1.,1.,1.));\n"
        "#36=CARTESIAN_POINT('',(-1.,-1.,0.));#37=CARTESIAN_POINT('',(-1.,-1.,1.));#38=CARTESIAN_POINT('',(1.,-1.,0.));#39=CARTESIAN_POINT('',(1.,-1.,1.));#40=CARTESIAN_POINT('',(1.,0.,0.));#41=CARTESIAN_POINT('',(1.,0.,1.));\n"
        "#42=B_SPLINE_SURFACE_WITH_KNOTS('',2,1,((#30,#31),(#32,#33),(#34,#35),(#36,#37),(#38,#39),(#40,#41)),.UNSPECIFIED.,.T.,.F.,.F.,(3,1,1,1,3),(2,2),(0.,1.,2.,3.,4.),(0.,1.),.UNSPECIFIED.);\n"
        "#43=( GEOMETRIC_REPRESENTATION_CONTEXT(2) PARAMETRIC_REPRESENTATION_CONTEXT() REPRESENTATION_CONTEXT('2D SPACE','') );\n"
        "#44=CARTESIAN_POINT('',(4.,0.));#45=CARTESIAN_POINT('',(0.,0.));#46=B_SPLINE_CURVE_WITH_KNOTS('',1,(#44,#45),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,4.),.UNSPECIFIED.);\n"
        "#47=DEFINITIONAL_REPRESENTATION('',(#46),#43);#48=PCURVE('',#42,#47);#49=SURFACE_CURVE('',#26,(#48),.CURVE_3D.);\n"
        "#50=CARTESIAN_POINT('',(1.,0.,0.));#51=CARTESIAN_POINT('',(1.,1.,0.));#52=CARTESIAN_POINT('',(-1.,1.,0.));#53=CARTESIAN_POINT('',(-1.,-1.,0.));#54=CARTESIAN_POINT('',(0.,-1.,0.));\n"
        "#55=B_SPLINE_CURVE_WITH_KNOTS('',2,(#50,#51,#52,#53,#54),.UNSPECIFIED.,.F.,.F.,(3,1,1,3),(0.,1.,2.,3.),.UNSPECIFIED.);\n"
        "#56=CARTESIAN_POINT('',(1.,0.,1.));#57=CARTESIAN_POINT('',(1.,1.,1.));#58=CARTESIAN_POINT('',(-1.,1.,1.));#59=CARTESIAN_POINT('',(-1.,-1.,1.));#60=CARTESIAN_POINT('',(1.,-1.,1.));#61=CARTESIAN_POINT('',(1.,0.,1.));\n"
        "#62=B_SPLINE_CURVE_WITH_KNOTS('',2,(#56,#57,#58,#59,#60,#61),.UNSPECIFIED.,.T.,.F.,(3,1,1,1,3),(0.,1.,2.,3.,4.),.UNSPECIFIED.);\n"
        "#63=DIRECTION('',(0.,0.,1.));#64=DIRECTION('',(0.,0.,-1.));#65=DIRECTION('',(1.,0.,0.));#66=VECTOR('',#63,1.);#67=LINE('',#1,#66);\n"
        "#70=CARTESIAN_POINT('',(4.,0.));#71=CARTESIAN_POINT('',(4.,1.));#72=B_SPLINE_CURVE_WITH_KNOTS('',1,(#70,#71),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);#73=DEFINITIONAL_REPRESENTATION('',(#72),#43);#74=PCURVE('',#42,#73);#75=SURFACE_CURVE('',#67,(#74),.CURVE_3D.);\n"
        "#76=CARTESIAN_POINT('',(0.,1.));#77=CARTESIAN_POINT('',(4.,1.));#78=B_SPLINE_CURVE_WITH_KNOTS('',1,(#76,#77),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,4.),.UNSPECIFIED.);#79=DEFINITIONAL_REPRESENTATION('',(#78),#43);#80=PCURVE('',#42,#79);#85=SURFACE_CURVE('',#62,(#80),.CURVE_3D.);\n"
        "#81=EDGE_CURVE('',#11,#12,#49,.T.);#82=EDGE_CURVE('',#11,#12,#55,.T.);#83=EDGE_CURVE('',#11,#13,#75,.T.);#84=EDGE_CURVE('',#13,#13,#85,.T.);\n"
        "#90=ORIENTED_EDGE('',*,*,#82,.T.);#91=ORIENTED_EDGE('',*,*,#81,.F.);#92=ORIENTED_EDGE('',*,*,#83,.T.);#93=ORIENTED_EDGE('',*,*,#84,.F.);#94=ORIENTED_EDGE('',*,*,#83,.F.);\n"
        "#95=EDGE_LOOP('',(#91,#92,#93,#94,#90));#96=FACE_OUTER_BOUND('',#95,.T.);#97=ADVANCED_FACE('',(#96),#42,.T.);\n"
        "#100=AXIS2_PLACEMENT_3D('',#2,#64,#65);#101=PLANE('',#100);\n"
        "#102=ORIENTED_EDGE('',*,*,#81,.T.);#103=ORIENTED_EDGE('',*,*,#82,.F.);#104=EDGE_LOOP('',(#102,#103));#105=FACE_OUTER_BOUND('',#104,.T.);#106=ADVANCED_FACE('',(#105),#101,.T.);\n"
        "#110=AXIS2_PLACEMENT_3D('',#3,#63,#65);#111=PLANE('',#110);\n"
        "#112=ORIENTED_EDGE('',*,*,#84,.T.);#113=EDGE_LOOP('',(#112));#114=FACE_OUTER_BOUND('',#113,.T.);#115=ADVANCED_FACE('',(#114),#111,.T.);\n"
        "#130=CLOSED_SHELL('',(#97,#106,#115));#131=MANIFOLD_SOLID_BREP('',#130);\n"
        "ENDSEC;\nEND-ISO-10303-21;\n", "seam_start.step");
    MINI_CHECK(read.size() == 1 && read[0].is_valid() && read[0].is_solid() && read[0].face_count() == 3);
    MINI_CHECK(read.size() == 1 && std::abs(read[0].volume_exact() - 10.0 / 3.0) < 1e-9);
}

MINI_TEST("FileStep", "BRep Read Sphere And Torus Bounded By Holes Alone") {
    // a unit sphere cut at x = 1/2, the circle across the sphere's angle 0: its sense on the sphere tells the cap from the ball, with or without a VERTEX_LOOP
    const double pi = 3.14159265358979323846;
    const std::string cut =
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n"
        "#1=CARTESIAN_POINT('',(0.,0.,0.));#2=CARTESIAN_POINT('',(0.5,0.,0.));#3=CARTESIAN_POINT('',(0.5,0.,0.8660254037844386));#4=DIRECTION('',(0.,0.,1.));\n"
        "#5=DIRECTION('',(1.,0.,0.));#6=AXIS2_PLACEMENT_3D('',#1,#4,#5);#7=AXIS2_PLACEMENT_3D('',#2,#5,#4);#8=SPHERICAL_SURFACE('',#6,1.);#9=PLANE('',#7);\n"
        "#10=CIRCLE('',#7,0.8660254037844386);#11=VERTEX_POINT('',#3);#12=EDGE_CURVE('',#11,#11,#10,.T.);#13=ORIENTED_EDGE('',*,*,#12,.F.);\n"
        "#14=ORIENTED_EDGE('',*,*,#12,.T.);#15=EDGE_LOOP('',(#13));#16=EDGE_LOOP('',(#14));#17=CARTESIAN_POINT('',(0.,0.,1.));#18=VERTEX_POINT('',#17);\n"
        "#19=VERTEX_LOOP('',#18);#20=FACE_BOUND('',#19,.T.);#21=FACE_BOUND('',#15,.T.);#22=FACE_BOUND('',#16,.T.);#23=CLOSED_SHELL('',(#24,#25));\n"
        "#26=MANIFOLD_SOLID_BREP('',#23);\n";
    const std::string end = "ENDSEC;\nEND-ISO-10303-21;\n", disc = "#25=ADVANCED_FACE('',(#22),#9,.T.);\n";
    const std::pair<std::string, double> solids[] = {{"#24=ADVANCED_FACE('',(#22),#8,.T.);#25=ADVANCED_FACE('',(#21),#9,.F.);\n", 5.0 * pi / 24.0},
        {"#24=ADVANCED_FACE('',(#21),#8,.T.);" + disc, 9.0 * pi / 8.0}, {"#24=ADVANCED_FACE('',(#20,#21),#8,.T.);" + disc, 9.0 * pi / 8.0}};
    for (const auto& [faces, volume] : solids) {
        const std::vector<BRep> read = step_read_text(cut + faces + end, "cut_sphere.step");
        MINI_CHECK(read.size() == 1 && read[0].is_valid() && read[0].is_solid() && read[0].face_count() == 2);
        MINI_CHECK(std::abs(read[0].volume_exact() - volume) < 1e-8);
    }
    // a dent on top of a torus, off both its seams, which the writer gives as a VERTEX_LOOP
    const BRep dented = bop::apply(BRep::create_torus(2, 0.5), BRep::create_sphere(0.25).transformed(Xform::translation(-2, 0, 0.5)), bop::Operation::Difference);
    const std::string path = serialization_path("dented_torus.step");
    MINI_CHECK(file_step::write_file_step_brep(dented, path));
    const std::vector<BRep> read = file_step::read_file_step_breps(path);
    std::filesystem::remove(path);
    MINI_CHECK(read.size() == 1 && read[0].is_valid() && read[0].is_solid() && read[0].face_count() == 2);
    MINI_CHECK(dented.volume_exact() > 9.8 && std::abs(read[0].volume_exact() - dented.volume_exact()) < 1e-7);
}
MINI_TEST("FileStep", "SurfaceOfRevolution With Circle And Line Profiles") {
    const double pi = 3.14159265358979323846;
    const auto read_inline = [](const std::string& name, const std::string& data) {
        const std::string path = serialization_path(name);
        std::ofstream(path) << "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n"
                            << data << "ENDSEC;\nEND-ISO-10303-21;\n";
        const std::vector<BRep> res = file_step::read_file_step_breps(path);
        std::filesystem::remove(path);
        return res;
    };
    const std::vector<BRep> half_torus = read_inline("rev_circle.step",
        "#1=CARTESIAN_POINT('',(0.,0.,0.));#2=DIRECTION('',(0.,0.,1.));#3=DIRECTION('',(1.,0.,0.));#4=DIRECTION('',(0.,-1.,0.));\n"
        "#5=AXIS1_PLACEMENT('',#1,#2);#6=CARTESIAN_POINT('',(3.,0.,0.));#7=AXIS2_PLACEMENT_3D('',#6,#4,#3);#8=CIRCLE('',#7,1.);\n"
        "#9=SURFACE_OF_REVOLUTION('',#8,#5);#10=AXIS2_PLACEMENT_3D('',#1,#2,#3);#11=PLANE('',#10);\n"
        "#12=CIRCLE('',#10,4.);#13=CIRCLE('',#10,2.);#14=CARTESIAN_POINT('',(4.,0.,0.));#15=CARTESIAN_POINT('',(2.,0.,0.));\n"
        "#16=VERTEX_POINT('',#14);#17=VERTEX_POINT('',#15);#18=EDGE_CURVE('',#16,#16,#12,.T.);#19=EDGE_CURVE('',#17,#17,#13,.T.);\n"
        "#20=ORIENTED_EDGE('',*,*,#18,.T.);#21=ORIENTED_EDGE('',*,*,#19,.F.);#22=ORIENTED_EDGE('',*,*,#18,.F.);#23=ORIENTED_EDGE('',*,*,#19,.T.);\n"
        "#24=EDGE_LOOP('',(#20));#25=EDGE_LOOP('',(#21));#26=FACE_OUTER_BOUND('',#24,.T.);#27=FACE_BOUND('',#25,.T.);\n"
        "#28=EDGE_LOOP('',(#22));#29=EDGE_LOOP('',(#23));#30=FACE_OUTER_BOUND('',#28,.T.);#31=FACE_BOUND('',#29,.T.);\n"
        "#32=ADVANCED_FACE('',(#26,#27),#9,.T.);#33=ADVANCED_FACE('',(#30,#31),#11,.F.);\n"
        "#34=CLOSED_SHELL('',(#32,#33));#35=MANIFOLD_SOLID_BREP('',#34);\n");
    MINI_CHECK(half_torus.size() == 1 && half_torus[0].is_valid() && half_torus[0].is_solid());
    MINI_CHECK(std::any_of(half_torus[0].m_surfaces.begin(), half_torus[0].m_surfaces.end(), [](const Surface& s) {
        return s.kind() == Surface::Kind::Revolution && s.profile().kind() == Curve::Kind::Circle;
    }));
    MINI_CHECK(std::abs(half_torus[0].volume_exact() - 3.0 * pi * pi) < 1e-6);

    const std::vector<BRep> frustum = read_inline("rev_line.step",
        "#1=CARTESIAN_POINT('',(0.,0.,0.));#2=CARTESIAN_POINT('',(0.,0.,2.));#3=DIRECTION('',(0.,0.,1.));#4=DIRECTION('',(1.,0.,0.));\n"
        "#5=AXIS1_PLACEMENT('',#1,#3);#6=CARTESIAN_POINT('',(2.,0.,0.));#7=DIRECTION('',(-0.6,0.,0.8));#8=VECTOR('',#7,5.);#9=LINE('',#6,#8);\n"
        "#10=SURFACE_OF_REVOLUTION('',#9,#5);#11=AXIS2_PLACEMENT_3D('',#1,#3,#4);#12=AXIS2_PLACEMENT_3D('',#2,#3,#4);\n"
        "#13=PLANE('',#11);#14=PLANE('',#12);#15=CIRCLE('',#11,2.);#16=CIRCLE('',#12,0.5);\n"
        "#17=CARTESIAN_POINT('',(0.5,0.,2.));#18=VERTEX_POINT('',#6);#19=VERTEX_POINT('',#17);\n"
        "#20=EDGE_CURVE('',#18,#18,#15,.T.);#21=EDGE_CURVE('',#19,#19,#16,.T.);\n"
        "#22=ORIENTED_EDGE('',*,*,#20,.T.);#23=ORIENTED_EDGE('',*,*,#21,.F.);#24=ORIENTED_EDGE('',*,*,#20,.F.);#25=ORIENTED_EDGE('',*,*,#21,.T.);\n"
        "#26=EDGE_LOOP('',(#22));#27=EDGE_LOOP('',(#23));#28=FACE_OUTER_BOUND('',#26,.T.);#29=FACE_BOUND('',#27,.T.);\n"
        "#30=EDGE_LOOP('',(#24));#31=EDGE_LOOP('',(#25));#32=FACE_OUTER_BOUND('',#30,.T.);#33=FACE_OUTER_BOUND('',#31,.T.);\n"
        "#34=ADVANCED_FACE('',(#28,#29),#10,.T.);#35=ADVANCED_FACE('',(#32),#13,.F.);#36=ADVANCED_FACE('',(#33),#14,.T.);\n"
        "#37=CLOSED_SHELL('',(#34,#35,#36));#38=MANIFOLD_SOLID_BREP('',#37);\n");
    MINI_CHECK(frustum.size() == 1 && frustum[0].is_valid() && frustum[0].is_solid());
    MINI_CHECK(std::any_of(frustum[0].m_surfaces.begin(), frustum[0].m_surfaces.end(), [](const Surface& s) {
        return s.kind() == Surface::Kind::Revolution && s.profile().kind() == Curve::Kind::Line;
    }));
    MINI_CHECK(std::abs(frustum[0].volume_exact() - 3.5 * pi) < 1e-6);
}
MINI_TEST("FileStep", "Circle On A Swept Surface Whose Seam Starts Off Its Vertex") {
    const std::string path = serialization_path("loose_seam.step");
    std::ofstream(path) << "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n"
        "#1=CARTESIAN_POINT('',(0.,0.,0.));#2=CARTESIAN_POINT('',(0.,0.,2.));#3=DIRECTION('',(0.,0.,1.));#4=DIRECTION('',(1.,0.,0.));\n"
        "#5=AXIS1_PLACEMENT('',#1,#3);#6=CARTESIAN_POINT('',(2.,0.,0.));#7=CARTESIAN_POINT('',(2.,0.,2.));#8=VECTOR('',#3,1.);#9=LINE('',#6,#8);\n"
        "#10=SURFACE_OF_REVOLUTION('',#9,#5);#11=AXIS2_PLACEMENT_3D('',#1,#3,#4);#12=AXIS2_PLACEMENT_3D('',#2,#3,#4);\n"
        "#13=PLANE('',#11);#14=PLANE('',#12);#15=CIRCLE('',#11,2.);#16=CIRCLE('',#12,2.);#17=CARTESIAN_POINT('',(2.,0.,0.05));\n"
        "#18=B_SPLINE_CURVE_WITH_KNOTS('',1,(#17,#7),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);#19=VERTEX_POINT('',#6);#20=VERTEX_POINT('',#7);\n"
        "#21=EDGE_CURVE('',#19,#19,#15,.T.);#22=EDGE_CURVE('',#20,#20,#16,.T.);#23=EDGE_CURVE('',#19,#20,#18,.T.);\n"
        "#24=ORIENTED_EDGE('',*,*,#21,.T.);#25=ORIENTED_EDGE('',*,*,#23,.T.);#26=ORIENTED_EDGE('',*,*,#22,.F.);#27=ORIENTED_EDGE('',*,*,#23,.F.);\n"
        "#28=ORIENTED_EDGE('',*,*,#21,.F.);#29=ORIENTED_EDGE('',*,*,#22,.T.);\n"
        "#30=EDGE_LOOP('',(#24,#25,#26,#27));#31=EDGE_LOOP('',(#28));#32=EDGE_LOOP('',(#29));\n"
        "#33=FACE_OUTER_BOUND('',#30,.T.);#34=FACE_OUTER_BOUND('',#31,.T.);#35=FACE_OUTER_BOUND('',#32,.T.);\n"
        "#36=ADVANCED_FACE('',(#33),#10,.T.);#37=ADVANCED_FACE('',(#34),#13,.F.);#38=ADVANCED_FACE('',(#35),#14,.T.);\n"
        "#39=CLOSED_SHELL('',(#36,#37,#38));#40=MANIFOLD_SOLID_BREP('',#39);\nENDSEC;\nEND-ISO-10303-21;\n";
    const std::vector<BRep> read = file_step::read_file_step_breps(path);
    std::filesystem::remove(path);
    MINI_CHECK(read.size() == 1 && read[0].is_valid() && read[0].is_solid() && read[0].face_count() == 3);
    MINI_CHECK(std::all_of(read[0].m_edges.begin(), read[0].m_edges.end(), [](const BRepEdge& e) { return e.tolerance < 0.0501; }));
    MINI_CHECK(std::abs(read[0].volume_exact() - 25.1327412287) < 0.06);
}
MINI_TEST("FileStep", "Edge Beside One That Ends Short Of Their Vertex") {
    // The edge from (1, 0, 0) to the origin stops at x = 0.05: its vertex covers that, and the edges it meets there keep to their own lines.
    std::string text = step_fixture("senses_cube.step");
    text.replace(text.find("#34=LINE('',#2,#33);"), 20, "#34=B_SPLINE_CURVE_WITH_KNOTS('',1,(#2,#200),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);\n#200=CARTESIAN_POINT('',(0.05,0.,0.));");
    const std::vector<BRep> read = step_read_text(text, "short_edge.step");
    MINI_CHECK(read.size() == 1 && read[0].is_valid() && read[0].is_solid());
    MINI_CHECK(std::all_of(read[0].m_edges.begin(), read[0].m_edges.end(), [](const BRepEdge& e) { return e.tolerance < 1e-6; }));
    MINI_CHECK(std::any_of(read[0].m_vertices.begin(), read[0].m_vertices.end(), [](const BRepVertex& v) { return std::abs(v.tolerance - 0.05) < 1e-6; }));
}

MINI_TEST("FileStep", "BRep Read Clockwise Loop That Closes At A Vertex Over A Gap") {
    // an edge that stops 0.05 short of its vertex, last in the loop or amid it and far from the origin of its plane: the gap does not keep the reader from telling which way the loop runs, as ShapeFix_Face::FixOrientation does
    const auto read = [](const std::string& line, const std::string& poles, const std::string& origin, const std::string& sense) {
        std::string text = step_fixture("senses_cube.step");
        const auto put = [&](const std::string& from, const std::string& to) { text.replace(text.find(from), from.size(), to); };
        put(line + "=LINE(", line + "=B_SPLINE_CURVE_WITH_KNOTS('',1,(" + poles + "),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);\n#201=LINE(");
        put("#39=CARTESIAN_POINT('',(0.,0.,0.));", "#39=CARTESIAN_POINT('',(" + origin + "));\n#200=CARTESIAN_POINT('',(0.05,0.,0.));\n#202=CARTESIAN_POINT('',(0.95,1.,0.));");
        put("#38=FACE_OUTER_BOUND('',#37,.T.)", "#38=FACE_OUTER_BOUND('',#37," + sense + ")");
        const std::vector<BRep> cubes = step_read_text(text, "turned_short_edge.step");
        return cubes.size() == 1 && cubes[0].is_solid() && !brep_check::check(cubes[0]).has(brep_check::Status::LoopOrientation);
    };
    for (const std::string sense : {".T.", ".F."}) {
        MINI_CHECK(read("#34", "#2,#200", "0.,0.,0.", sense));
        MINI_CHECK(read("#24", "#4,#202", "-100.,-100.,0.", sense));
        MINI_CHECK(read("#24", "#4,#202", "100.,100.,0.", sense));
    }
}
MINI_TEST("FileStep", "Parabola Edge Curve And SurfaceOfLinearExtrusion") {
    const double pi = 3.14159265358979323846;
    const auto read_inline = [](const std::string& name, const std::string& data) {
        const std::string path = serialization_path(name);
        std::ofstream(path) << "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n"
                            << data << "ENDSEC;\nEND-ISO-10303-21;\n";
        const std::vector<BRep> res = file_step::read_file_step_breps(path);
        std::filesystem::remove(path);
        return res;
    };
    const std::vector<BRep> para = read_inline("parabola_prism.step",
        "#1=CARTESIAN_POINT('',(0.,0.,0.));#2=CARTESIAN_POINT('',(0.,0.,3.));#3=CARTESIAN_POINT('',(1.,-2.,0.));#4=CARTESIAN_POINT('',(1.,2.,0.));\n"
        "#5=CARTESIAN_POINT('',(1.,-2.,3.));#6=CARTESIAN_POINT('',(1.,2.,3.));#7=DIRECTION('',(0.,0.,1.));#8=DIRECTION('',(1.,0.,0.));#9=DIRECTION('',(0.,1.,0.));\n"
        "#10=AXIS2_PLACEMENT_3D('',#1,#7,#8);#11=AXIS2_PLACEMENT_3D('',#2,#7,#8);#12=AXIS2_PLACEMENT_3D('',#3,#8,#9);\n"
        "#13=PARABOLA('',#10,1.);#14=PARABOLA('',#11,1.);#15=VECTOR('',#7,3.);#16=SURFACE_OF_LINEAR_EXTRUSION('',#13,#15);\n"
        "#17=PLANE('',#10);#18=PLANE('',#11);#19=PLANE('',#12);\n"
        "#20=VECTOR('',#9,1.);#21=LINE('',#3,#20);#22=LINE('',#5,#20);#23=LINE('',#3,#15);#24=LINE('',#4,#15);\n"
        "#25=VERTEX_POINT('',#3);#26=VERTEX_POINT('',#4);#27=VERTEX_POINT('',#5);#28=VERTEX_POINT('',#6);\n"
        "#30=EDGE_CURVE('',#25,#26,#13,.T.);#31=EDGE_CURVE('',#25,#26,#21,.T.);#32=EDGE_CURVE('',#27,#28,#14,.T.);#33=EDGE_CURVE('',#27,#28,#22,.T.);\n"
        "#34=EDGE_CURVE('',#25,#27,#23,.T.);#35=EDGE_CURVE('',#26,#28,#24,.T.);\n"
        "#40=ORIENTED_EDGE('',*,*,#30,.T.);#41=ORIENTED_EDGE('',*,*,#31,.F.);\n"
        "#42=ORIENTED_EDGE('',*,*,#32,.T.);#43=ORIENTED_EDGE('',*,*,#33,.F.);\n"
        "#44=ORIENTED_EDGE('',*,*,#30,.F.);#45=ORIENTED_EDGE('',*,*,#34,.T.);#46=ORIENTED_EDGE('',*,*,#32,.T.);#47=ORIENTED_EDGE('',*,*,#35,.F.);\n"
        "#48=ORIENTED_EDGE('',*,*,#31,.T.);#49=ORIENTED_EDGE('',*,*,#35,.T.);#50=ORIENTED_EDGE('',*,*,#33,.F.);#51=ORIENTED_EDGE('',*,*,#34,.F.);\n"
        "#60=EDGE_LOOP('',(#40,#41));#61=EDGE_LOOP('',(#42,#43));#62=EDGE_LOOP('',(#44,#45,#46,#47));#63=EDGE_LOOP('',(#48,#49,#50,#51));\n"
        "#70=FACE_OUTER_BOUND('',#60,.T.);#71=FACE_OUTER_BOUND('',#61,.T.);#72=FACE_OUTER_BOUND('',#62,.T.);#73=FACE_OUTER_BOUND('',#63,.T.);\n"
        "#80=ADVANCED_FACE('',(#70),#17,.F.);#81=ADVANCED_FACE('',(#71),#18,.T.);#82=ADVANCED_FACE('',(#72),#16,.F.);#83=ADVANCED_FACE('',(#73),#19,.T.);\n"
        "#90=CLOSED_SHELL('',(#80,#81,#82,#83));#91=MANIFOLD_SOLID_BREP('',#90);\n");
    MINI_CHECK(para.size() == 1 && para[0].is_valid() && para[0].is_solid());
    MINI_CHECK(std::count_if(para[0].m_curves_3d.begin(), para[0].m_curves_3d.end(), [](const Curve& c) { return c.kind() == Curve::Kind::Parabola; }) == 2);
    MINI_CHECK(std::abs(para[0].volume_exact() - 8.0) < 1e-6);

    const std::vector<BRep> ext = read_inline("extrusion_ellipse_mag.step",
        "#1=CARTESIAN_POINT('',(0.,0.,0.));#2=CARTESIAN_POINT('',(0.,0.,5.));#3=CARTESIAN_POINT('',(3.,0.,0.));#4=CARTESIAN_POINT('',(3.,0.,5.));\n"
        "#5=DIRECTION('',(0.,0.,1.));#6=DIRECTION('',(1.,0.,0.));#7=AXIS2_PLACEMENT_3D('',#1,#5,#6);#8=AXIS2_PLACEMENT_3D('',#2,#5,#6);\n"
        "#9=ELLIPSE('',#7,3.,2.);#10=ELLIPSE('',#8,3.,2.);#11=VECTOR('',#5,5.);#12=SURFACE_OF_LINEAR_EXTRUSION('',#9,#11);\n"
        "#13=PLANE('',#7);#14=PLANE('',#8);#15=VERTEX_POINT('',#3);#16=VERTEX_POINT('',#4);#17=LINE('',#3,#11);\n"
        "#18=(GEOMETRIC_REPRESENTATION_CONTEXT(2)PARAMETRIC_REPRESENTATION_CONTEXT()REPRESENTATION_CONTEXT('2D',''));\n"
        "#19=CARTESIAN_POINT('',(0.,0.));#20=CARTESIAN_POINT('',(6.283185307179586,0.));#21=CARTESIAN_POINT('',(0.,1.));\n"
        "#22=DIRECTION('',(1.,0.));#23=DIRECTION('',(0.,1.));#24=VECTOR('',#22,1.);#25=VECTOR('',#23,1.);\n"
        "#26=LINE('',#19,#24);#27=LINE('',#21,#24);#28=LINE('',#19,#25);#29=LINE('',#20,#25);\n"
        "#30=DEFINITIONAL_REPRESENTATION('',(#26),#18);#31=DEFINITIONAL_REPRESENTATION('',(#27),#18);\n"
        "#32=DEFINITIONAL_REPRESENTATION('',(#28),#18);#33=DEFINITIONAL_REPRESENTATION('',(#29),#18);\n"
        "#34=PCURVE('',#12,#30);#35=PCURVE('',#12,#31);#36=PCURVE('',#12,#32);#37=PCURVE('',#12,#33);\n"
        "#38=SURFACE_CURVE('',#9,(#34),.PCURVE_S1.);#39=SURFACE_CURVE('',#10,(#35),.PCURVE_S1.);#40=SEAM_CURVE('',#17,(#37,#36),.PCURVE_S1.);\n"
        "#41=EDGE_CURVE('',#15,#15,#38,.T.);#42=EDGE_CURVE('',#16,#16,#39,.T.);#43=EDGE_CURVE('',#15,#16,#40,.T.);\n"
        "#44=ORIENTED_EDGE('',*,*,#41,.T.);#45=ORIENTED_EDGE('',*,*,#43,.T.);#46=ORIENTED_EDGE('',*,*,#42,.F.);#47=ORIENTED_EDGE('',*,*,#43,.F.);\n"
        "#48=ORIENTED_EDGE('',*,*,#41,.F.);#49=ORIENTED_EDGE('',*,*,#42,.T.);\n"
        "#50=EDGE_LOOP('',(#44,#45,#46,#47));#51=EDGE_LOOP('',(#48));#52=EDGE_LOOP('',(#49));\n"
        "#53=FACE_OUTER_BOUND('',#50,.T.);#54=FACE_OUTER_BOUND('',#51,.T.);#55=FACE_OUTER_BOUND('',#52,.T.);\n"
        "#56=ADVANCED_FACE('',(#53),#12,.T.);#57=ADVANCED_FACE('',(#54),#13,.F.);#58=ADVANCED_FACE('',(#55),#14,.T.);\n"
        "#59=CLOSED_SHELL('',(#56,#57,#58));#60=MANIFOLD_SOLID_BREP('',#59);\n");
    MINI_CHECK(ext.size() == 1 && ext[0].is_valid() && ext[0].is_solid());
    MINI_CHECK(std::any_of(ext[0].m_surfaces.begin(), ext[0].m_surfaces.end(), [](const Surface& s) {
        return s.kind() == Surface::Kind::Extrusion && s.profile().kind() == Curve::Kind::Ellipse;
    }));
    MINI_CHECK(std::abs(ext[0].volume_exact() - 30.0 * pi) < 1e-6);
}
MINI_TEST("FileStep", "VertexLoop Apex Bound On Seamless Cone") {
    const double pi = 3.14159265358979323846;
    const std::string path = serialization_path("vertex_loop_cone.step");
    std::ofstream(path)
        << "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n"
        << "#1=CARTESIAN_POINT('',(0.,0.,0.));#2=CARTESIAN_POINT('',(3.,0.,0.));#3=CARTESIAN_POINT('',(0.,0.,4.));\n"
        << "#4=DIRECTION('',(0.,0.,1.));#5=DIRECTION('',(1.,0.,0.));#6=AXIS2_PLACEMENT_3D('',#1,#4,#5);\n"
        << "#7=CONICAL_SURFACE('',#6,3.,-0.6435011087932844);#8=PLANE('',#6);#9=CIRCLE('',#6,3.);\n"
        << "#10=VERTEX_POINT('',#2);#11=VERTEX_POINT('',#3);#12=EDGE_CURVE('',#10,#10,#9,.T.);\n"
        << "#13=ORIENTED_EDGE('',*,*,#12,.T.);#14=ORIENTED_EDGE('',*,*,#12,.F.);\n"
        << "#15=EDGE_LOOP('',(#13));#16=VERTEX_LOOP('',#11);#17=EDGE_LOOP('',(#14));\n"
        << "#18=FACE_OUTER_BOUND('',#15,.T.);#19=FACE_BOUND('',#16,.T.);#20=FACE_OUTER_BOUND('',#17,.T.);\n"
        << "#21=ADVANCED_FACE('',(#18,#19),#7,.T.);#22=ADVANCED_FACE('',(#20),#8,.F.);\n"
        << "#23=CLOSED_SHELL('',(#21,#22));#24=MANIFOLD_SOLID_BREP('',#23);\nENDSEC;\nEND-ISO-10303-21;\n";
    const std::vector<BRep> read = file_step::read_file_step_breps(path);
    std::filesystem::remove(path);
    MINI_CHECK(read.size() == 1 && read[0].is_valid() && read[0].is_solid());
    MINI_CHECK(std::count_if(read[0].m_surfaces.begin(), read[0].m_surfaces.end(), [](const Surface& s) { return s.kind() == Surface::Kind::Cone; }) == 1);
    MINI_CHECK(std::count_if(read[0].m_edges.begin(), read[0].m_edges.end(), [](const BRepEdge& e) { return e.degenerated; }) == 1);
    MINI_CHECK(std::abs(read[0].volume_exact() - 12.0 * pi) < 1e-6);
}
MINI_TEST("FileStep", "TrimmedTo File Uncertainty Closed And Reversed Open BSpline") {
    const std::string path = serialization_path("trimmed_to_bspline.step");
    std::ofstream(path)
        << "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n"
        << "#1=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-04),$,'','');\n"
        << "#2=CARTESIAN_POINT('',(0.,0.,0.));#3=DIRECTION('',(0.,0.,1.));#4=DIRECTION('',(1.,0.,0.));#5=AXIS2_PLACEMENT_3D('',#2,#3,#4);#6=PLANE('',#5);\n"
        << "#10=CARTESIAN_POINT('',(1.,0.,0.));#11=CARTESIAN_POINT('',(0.,1.,0.));#12=CARTESIAN_POINT('',(-1.,0.,0.));\n"
        << "#13=CARTESIAN_POINT('',(0.,-1.,0.));#14=CARTESIAN_POINT('',(1.,5.E-05,0.));\n"
        << "#15=B_SPLINE_CURVE_WITH_KNOTS('',2,(#10,#11,#12,#13,#14),.UNSPECIFIED.,.F.,.F.,(3,1,1,3),(0.,1.,2.,3.),.UNSPECIFIED.);\n"
        << "#16=VERTEX_POINT('',#10);#17=EDGE_CURVE('',#16,#16,#15,.T.);#18=ORIENTED_EDGE('',*,*,#17,.T.);#19=EDGE_LOOP('',(#18));\n"
        << "#20=FACE_OUTER_BOUND('',#19,.T.);#21=ADVANCED_FACE('',(#20),#6,.T.);#22=OPEN_SHELL('',(#21));#23=SHELL_BASED_SURFACE_MODEL('',(#22));\n"
        << "#30=CARTESIAN_POINT('',(2.,0.,1.));#31=CARTESIAN_POINT('',(-1.,0.,1.));#32=CARTESIAN_POINT('',(0.,0.,1.));\n"
        << "#33=CARTESIAN_POINT('',(1.,0.,1.));#34=CARTESIAN_POINT('',(0.,1.,1.));#35=AXIS2_PLACEMENT_3D('',#32,#3,#4);#36=PLANE('',#35);\n"
        << "#37=B_SPLINE_CURVE_WITH_KNOTS('',1,(#30,#31),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);\n"
        << "#38=DIRECTION('',(-1.,1.,0.));#39=DIRECTION('',(0.,-1.,0.));#40=VECTOR('',#38,1.);#41=VECTOR('',#39,1.);\n"
        << "#42=LINE('',#33,#40);#43=LINE('',#34,#41);#44=VERTEX_POINT('',#32);#45=VERTEX_POINT('',#33);#46=VERTEX_POINT('',#34);\n"
        << "#47=EDGE_CURVE('',#44,#45,#37,.T.);#48=EDGE_CURVE('',#45,#46,#42,.T.);#49=EDGE_CURVE('',#46,#44,#43,.T.);\n"
        << "#50=ORIENTED_EDGE('',*,*,#47,.T.);#51=ORIENTED_EDGE('',*,*,#48,.T.);#52=ORIENTED_EDGE('',*,*,#49,.T.);\n"
        << "#53=EDGE_LOOP('',(#50,#51,#52));#54=FACE_OUTER_BOUND('',#53,.T.);#55=ADVANCED_FACE('',(#54),#36,.T.);\n"
        << "#56=OPEN_SHELL('',(#55));#57=SHELL_BASED_SURFACE_MODEL('',(#56));\nENDSEC;\nEND-ISO-10303-21;\n";
    const std::vector<BRep> read = file_step::read_file_step_breps(path);
    std::filesystem::remove(path);
    MINI_CHECK(read.size() == 2 && read[0].is_valid() && read[1].is_valid() && read[1].edge_count() == 3);
    const Curve trimmed = read[1].edge_curve(0);
    MINI_CHECK(trimmed.point_at(trimmed.domain().first).distance(Point(0, 0, 1)) < 1e-12 && trimmed.point_at(trimmed.domain().second).distance(Point(1, 0, 1)) < 1e-12);
}
MINI_TEST("FileStep", "PreStandard Degree Cone And Empty Surface Remesh Guard") {
    const double pi = 3.14159265358979323846;
    const Mesh empty = RemeshNurbsSurfaceGrid::from_u_v_q(NurbsSurface(), 0, 0, 20.0, 0.005);
    MINI_CHECK(empty.number_of_vertices() == 0 && empty.number_of_faces() == 0);

    const std::string path = serialization_path("unitless_degree_cone.step");
    std::ofstream(path)
        << "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('CONFIG_CONTROL_DESIGN'));\nENDSEC;\nDATA;\n"
        << "#1=CARTESIAN_POINT('',(0.,0.,0.));#2=CARTESIAN_POINT('',(0.,0.,1.));#3=CARTESIAN_POINT('',(2.,0.,0.));#4=CARTESIAN_POINT('',(3.,0.,1.));\n"
        << "#5=DIRECTION('',(0.,0.,1.));#6=DIRECTION('',(1.,0.,0.));#7=AXIS2_PLACEMENT_3D('',#1,#5,#6);#8=AXIS2_PLACEMENT_3D('',#2,#5,#6);\n"
        << "#9=CONICAL_SURFACE('',#7,2.,45.);#10=PLANE('',#7);#11=PLANE('',#8);#12=CIRCLE('',#7,2.);#13=CIRCLE('',#8,3.);\n"
        << "#14=VERTEX_POINT('',#3);#15=VERTEX_POINT('',#4);#16=EDGE_CURVE('',#14,#14,#12,.T.);#17=EDGE_CURVE('',#15,#15,#13,.T.);\n"
        << "#18=ORIENTED_EDGE('',*,*,#16,.T.);#19=ORIENTED_EDGE('',*,*,#17,.F.);#20=ORIENTED_EDGE('',*,*,#16,.F.);#21=ORIENTED_EDGE('',*,*,#17,.T.);\n"
        << "#22=EDGE_LOOP('',(#18));#23=EDGE_LOOP('',(#19));#24=FACE_BOUND('',#22,.T.);#25=FACE_BOUND('',#23,.T.);\n"
        << "#26=EDGE_LOOP('',(#20));#27=EDGE_LOOP('',(#21));#28=FACE_BOUND('',#26,.T.);#29=FACE_BOUND('',#27,.T.);\n"
        << "#30=FACE_SURFACE('',(#24,#25),#9,.T.);#31=FACE_SURFACE('',(#28),#10,.F.);#32=FACE_SURFACE('',(#29),#11,.T.);\n"
        << "#33=CLOSED_SHELL('',(#30,#31,#32));#34=MANIFOLD_SOLID_BREP('',#33);\nENDSEC;\nEND-ISO-10303-21;\n";
    const std::vector<BRep> read = file_step::read_file_step_breps(path);
    std::filesystem::remove(path);
    MINI_CHECK(read.size() == 1 && read[0].is_valid() && read[0].is_solid());
    MINI_CHECK(std::count_if(read[0].m_surfaces.begin(), read[0].m_surfaces.end(), [](const Surface& s) { return s.kind() == Surface::Kind::Cone; }) == 1);
    MINI_CHECK(std::abs(read[0].volume_exact() - 19.0 * pi / 3.0) < 1e-6);
}
MINI_TEST("FileStep", "OffsetSurface Analytic Swept And BSpline") {
    const double pi = 3.14159265358979323846;
    auto check_vol = [](const std::string& name, const std::string& body, double expected, double tol) {
        const std::string path = serialization_path(name);
        std::ofstream(path)
            << "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n"
            << body << "ENDSEC;\nEND-ISO-10303-21;\n";
        const std::vector<BRep> read = file_step::read_file_step_breps(path);
        std::filesystem::remove(path);
        MINI_CHECK(read.size() == 1 && read[0].is_valid() && read[0].is_solid());
        MINI_CHECK(std::abs(read[0].volume_exact() - expected) < tol);
    };
    check_vol("offset_cyl.step",
        "#1=CARTESIAN_POINT('',(0.,0.,0.));#2=CARTESIAN_POINT('',(0.,0.,4.));#3=CARTESIAN_POINT('',(3.,0.,0.));#4=CARTESIAN_POINT('',(3.,0.,4.));\n"
        "#5=DIRECTION('',(0.,0.,1.));#6=DIRECTION('',(1.,0.,0.));#7=AXIS2_PLACEMENT_3D('',#1,#5,#6);#8=AXIS2_PLACEMENT_3D('',#2,#5,#6);\n"
        "#9=PLANE('',#7);#10=OFFSET_SURFACE('',#9,0.,.F.);#11=OFFSET_SURFACE('',#9,4.,.F.);\n"
        "#12=CYLINDRICAL_SURFACE('',#7,2.);#13=OFFSET_SURFACE('',#12,1.,.F.);\n"
        "#14=CIRCLE('',#7,3.);#15=CIRCLE('',#8,3.);#16=VERTEX_POINT('',#3);#17=VERTEX_POINT('',#4);\n"
        "#18=EDGE_CURVE('',#16,#16,#14,.T.);#19=EDGE_CURVE('',#17,#17,#15,.T.);\n"
        "#20=ORIENTED_EDGE('',#18,.T.);#21=ORIENTED_EDGE('',#19,.F.);#22=ORIENTED_EDGE('',#18,.F.);#23=ORIENTED_EDGE('',#19,.T.);\n"
        "#24=EDGE_LOOP('',(#20));#25=EDGE_LOOP('',(#21));#26=EDGE_LOOP('',(#22));#27=EDGE_LOOP('',(#23));\n"
        "#28=FACE_OUTER_BOUND('',#24,.T.);#29=FACE_BOUND('',#25,.T.);#30=FACE_OUTER_BOUND('',#26,.T.);#31=FACE_OUTER_BOUND('',#27,.T.);\n"
        "#32=ADVANCED_FACE('',(#28,#29),#13,.T.);#33=ADVANCED_FACE('',(#30),#10,.F.);#34=ADVANCED_FACE('',(#31),#11,.T.);\n"
        "#35=CLOSED_SHELL('',(#32,#33,#34));#36=MANIFOLD_SOLID_BREP('',#35);\n", 36.0 * pi, 1e-6);
    check_vol("offset_cone.step",
        "#1=CARTESIAN_POINT('',(0.,0.,0.));#2=CARTESIAN_POINT('',(0.,0.,4.));#3=CARTESIAN_POINT('',(3.,0.,0.));#4=CARTESIAN_POINT('',(6.,0.,4.));\n"
        "#5=DIRECTION('',(0.,0.,1.));#6=DIRECTION('',(1.,0.,0.));#7=AXIS2_PLACEMENT_3D('',#1,#5,#6);#8=AXIS2_PLACEMENT_3D('',#2,#5,#6);\n"
        "#9=CONICAL_SURFACE('',#7,2.,0.6435011087932844);#10=OFFSET_SURFACE('',#9,0.8,.F.);#11=PLANE('',#7);#12=PLANE('',#8);\n"
        "#13=CIRCLE('',#7,3.);#14=CIRCLE('',#8,6.);#15=VERTEX_POINT('',#3);#16=VERTEX_POINT('',#4);\n"
        "#17=EDGE_CURVE('',#15,#15,#13,.T.);#18=EDGE_CURVE('',#16,#16,#14,.T.);\n"
        "#19=ORIENTED_EDGE('',#17,.T.);#20=ORIENTED_EDGE('',#18,.F.);#21=ORIENTED_EDGE('',#17,.F.);#22=ORIENTED_EDGE('',#18,.T.);\n"
        "#23=EDGE_LOOP('',(#19));#24=EDGE_LOOP('',(#20));#25=EDGE_LOOP('',(#21));#26=EDGE_LOOP('',(#22));\n"
        "#27=FACE_OUTER_BOUND('',#23,.T.);#28=FACE_BOUND('',#24,.T.);#29=FACE_OUTER_BOUND('',#25,.T.);#30=FACE_OUTER_BOUND('',#26,.T.);\n"
        "#31=ADVANCED_FACE('',(#27,#28),#10,.T.);#32=ADVANCED_FACE('',(#29),#11,.F.);#33=ADVANCED_FACE('',(#30),#12,.T.);\n"
        "#34=CLOSED_SHELL('',(#31,#32,#33));#35=MANIFOLD_SOLID_BREP('',#34);\n", 84.0 * pi, 1e-6);
    check_vol("offset_sphere.step",
        "#1=CARTESIAN_POINT('',(0.,0.,0.));#2=CARTESIAN_POINT('',(0.,0.,-2.5));#3=CARTESIAN_POINT('',(0.,0.,2.5));\n"
        "#4=DIRECTION('',(0.,0.,1.));#5=DIRECTION('',(1.,0.,0.));#6=AXIS2_PLACEMENT_3D('',#1,#4,#5);\n"
        "#7=SPHERICAL_SURFACE('',#6,2.);#8=OFFSET_SURFACE('',#7,0.5,.F.);\n"
        "#9=VERTEX_POINT('',#2);#10=VERTEX_POINT('',#3);#11=VERTEX_LOOP('',#9);#12=VERTEX_LOOP('',#10);\n"
        "#13=FACE_BOUND('',#11,.T.);#14=FACE_BOUND('',#12,.T.);#15=ADVANCED_FACE('',(#13,#14),#8,.T.);\n"
        "#16=CLOSED_SHELL('',(#15));#17=MANIFOLD_SOLID_BREP('',#16);\n", 125.0 * pi / 6.0, 1e-6);
    check_vol("offset_torus.step",
        "#1=CARTESIAN_POINT('',(0.,0.,0.));#2=CARTESIAN_POINT('',(5.5,0.,0.));#3=DIRECTION('',(0.,0.,1.));#4=DIRECTION('',(1.,0.,0.));\n"
        "#5=AXIS2_PLACEMENT_3D('',#1,#3,#4);#6=TOROIDAL_SURFACE('',#5,4.,1.);#7=OFFSET_SURFACE('',#6,0.5,.F.);\n"
        "#8=VERTEX_POINT('',#2);#9=VERTEX_LOOP('',#8);#10=FACE_BOUND('',#9,.T.);#11=ADVANCED_FACE('',(#10),#7,.T.);\n"
        "#12=CLOSED_SHELL('',(#11));#13=MANIFOLD_SOLID_BREP('',#12);\n", 18.0 * pi * pi, 1e-6);

    const std::string swept_bs_path = serialization_path("offset_swept_bspline.step");
    std::ofstream(swept_bs_path)
        << "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n"
        << "#1=CARTESIAN_POINT('',(0.,0.,0.));#2=DIRECTION('',(1.,0.,0.));#3=DIRECTION('',(1.,0.,2.));#4=VECTOR('',#2,1.);#5=VECTOR('',#3,1.);\n"
        << "#6=LINE('',#1,#4);#7=SURFACE_OF_LINEAR_EXTRUSION('',#6,#5);#8=OFFSET_SURFACE('',#7,1.,.F.);\n"
        << "#10=CARTESIAN_POINT('',(0.,1.,0.));#11=CARTESIAN_POINT('',(2.,1.,0.));#12=CARTESIAN_POINT('',(3.,1.,2.));#13=CARTESIAN_POINT('',(1.,1.,2.));\n"
        << "#14=VERTEX_POINT('',#10);#15=VERTEX_POINT('',#11);#16=VERTEX_POINT('',#12);#17=VERTEX_POINT('',#13);\n"
        << "#18=DIRECTION('',(0.4472135954999579,0.,0.8944271909999159));#20=VECTOR('',#18,1.);\n"
        << "#21=LINE('',#10,#4);#22=LINE('',#11,#20);#23=LINE('',#13,#4);#24=LINE('',#10,#20);\n"
        << "#25=EDGE_CURVE('',#14,#15,#21,.T.);#26=EDGE_CURVE('',#15,#16,#22,.T.);#27=EDGE_CURVE('',#17,#16,#23,.T.);#28=EDGE_CURVE('',#14,#17,#24,.T.);\n"
        << "#29=ORIENTED_EDGE('',*,*,#25,.T.);#30=ORIENTED_EDGE('',*,*,#26,.T.);#31=ORIENTED_EDGE('',*,*,#27,.F.);#32=ORIENTED_EDGE('',*,*,#28,.F.);\n"
        << "#33=EDGE_LOOP('',(#29,#30,#31,#32));#34=FACE_OUTER_BOUND('',#33,.T.);#35=ADVANCED_FACE('',(#34),#8,.T.);\n"
        << "#36=OPEN_SHELL('',(#35));#37=SHELL_BASED_SURFACE_MODEL('',(#36));\n"
        << "#40=CARTESIAN_POINT('',(0.,0.,0.));#41=CARTESIAN_POINT('',(1.,0.,0.2));#42=CARTESIAN_POINT('',(2.,0.,0.));\n"
        << "#43=CARTESIAN_POINT('',(0.,1.,0.));#44=CARTESIAN_POINT('',(1.,1.,0.2));#45=CARTESIAN_POINT('',(2.,1.,0.));\n"
        << "#46=CARTESIAN_POINT('',(0.,2.,0.));#47=CARTESIAN_POINT('',(1.,2.,0.2));#48=CARTESIAN_POINT('',(2.,2.,0.));\n"
        << "#49=B_SPLINE_SURFACE_WITH_KNOTS('',2,2,((#40,#43,#46),(#41,#44,#47),(#42,#45,#48)),.UNSPECIFIED.,.F.,.F.,.F.,(3,3),(3,3),(0.,1.),(0.,1.),.UNSPECIFIED.);\n"
        << "#50=OFFSET_SURFACE('',#49,0.5,.F.);\n"
        << "#57=CARTESIAN_POINT('',(0.,0.,0.5));#58=CARTESIAN_POINT('',(2.,0.,0.5));\n"
        << "#59=CARTESIAN_POINT('',(2.,2.,0.5));#60=CARTESIAN_POINT('',(0.,2.,0.5));\n"
        << "#61=CARTESIAN_POINT('',(1.,0.,0.6));#62=CARTESIAN_POINT('',(1.,2.,0.6));\n"
        << "#63=DIRECTION('',(0.,1.,0.));#64=DIRECTION('',(0.,-1.,0.));#65=VECTOR('',#63,1.);#66=VECTOR('',#64,1.);\n"
        << "#67=LINE('',#58,#65);#68=LINE('',#57,#66);\n"
        << "#69=B_SPLINE_CURVE_WITH_KNOTS('',2,(#57,#61,#58),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),.UNSPECIFIED.);\n"
        << "#70=B_SPLINE_CURVE_WITH_KNOTS('',2,(#59,#62,#60),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),.UNSPECIFIED.);\n"
        << "#71=VERTEX_POINT('',#57);#72=VERTEX_POINT('',#58);#73=VERTEX_POINT('',#59);#74=VERTEX_POINT('',#60);\n"
        << "#75=EDGE_CURVE('',#71,#72,#69,.T.);#76=EDGE_CURVE('',#72,#73,#67,.T.);#77=EDGE_CURVE('',#73,#74,#70,.T.);#78=EDGE_CURVE('',#74,#71,#68,.T.);\n"
        << "#79=ORIENTED_EDGE('',*,*,#75,.T.);#80=ORIENTED_EDGE('',*,*,#76,.T.);#81=ORIENTED_EDGE('',*,*,#77,.T.);#82=ORIENTED_EDGE('',*,*,#78,.T.);\n"
        << "#83=EDGE_LOOP('',(#79,#80,#81,#82));#84=FACE_OUTER_BOUND('',#83,.T.);#85=ADVANCED_FACE('',(#84),#50,.T.);\n"
        << "#86=OPEN_SHELL('',(#85));#87=SHELL_BASED_SURFACE_MODEL('',(#86));\nENDSEC;\nEND-ISO-10303-21;\n";
    const std::vector<BRep> off_shells = file_step::read_file_step_breps(swept_bs_path);
    std::filesystem::remove(swept_bs_path);
    MINI_CHECK(off_shells.size() == 2 && off_shells[0].is_valid() && off_shells[1].is_valid());
    MINI_CHECK(std::abs(off_shells[0].m_surfaces[0].point_at(1.0, 0.5)[1] + 1.0) < 1e-6);
    MINI_CHECK(std::abs(off_shells[1].m_surfaces[0].point_at(0.5, 0.5)[2] - 0.6) < 1e-4);
}
MINI_TEST("FileStep", "SweptSurface Periodic Seam Unwrap And Shifted PCurve") {
    const double pi = 3.14159265358979323846;
    const std::string path = serialization_path("swept_shifted_pcurve.step");
    std::ofstream(path)
        << "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n"
        << "#1=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-02),$,'','');\n"
        << "#2=CARTESIAN_POINT('',(0.,0.,0.));#3=CARTESIAN_POINT('',(0.,0.,1.));#4=DIRECTION('',(0.,0.,1.));#5=DIRECTION('',(1.,0.,0.));#6=DIRECTION('',(0.,1.,0.));\n"
        << "#7=DIRECTION('',(0.999999875,0.0005,0.));#8=AXIS2_PLACEMENT_3D('',#2,#4,#5);#9=AXIS2_PLACEMENT_3D('',#3,#4,#5);#10=AXIS2_PLACEMENT_3D('',#2,#4,#7);\n"
        << "#11=DIRECTION('',(0.,-1.,0.));#12=DIRECTION('',(-1.,0.,0.));#13=AXIS2_PLACEMENT_3D('',#2,#11,#5);#14=AXIS2_PLACEMENT_3D('',#2,#12,#6);\n"
        << "#15=AXIS1_PLACEMENT('',#2,#4);#16=CARTESIAN_POINT('',(2.,0.,0.));#17=CARTESIAN_POINT('',(2.3333333333333335,0.,0.3333333333333333));\n"
        << "#18=CARTESIAN_POINT('',(2.6666666666666665,0.,0.6666666666666666));#19=CARTESIAN_POINT('',(3.,0.,1.));\n"
        << "#20=B_SPLINE_CURVE_WITH_KNOTS('',3,(#16,#17,#18,#19),.UNSPECIFIED.,.F.,.F.,(4,4),(0.,1.),.UNSPECIFIED.);\n"
        << "#21=SURFACE_OF_REVOLUTION('',#20,#15);#22=CYLINDRICAL_SURFACE('',#8,1.);#23=PLANE('',#8);#24=PLANE('',#9);#25=PLANE('',#13);#26=PLANE('',#14);\n"
        << "#30=CARTESIAN_POINT('',(1.,0.,0.));#31=CARTESIAN_POINT('',(0.,1.,0.));#32=CARTESIAN_POINT('',(0.,2.,0.));\n"
        << "#33=CARTESIAN_POINT('',(1.,0.,1.));#34=CARTESIAN_POINT('',(0.,1.,1.));#35=CARTESIAN_POINT('',(0.,3.,1.));\n"
        << "#36=VERTEX_POINT('',#30);#37=VERTEX_POINT('',#31);#38=VERTEX_POINT('',#16);#39=VERTEX_POINT('',#32);\n"
        << "#40=VERTEX_POINT('',#33);#41=VERTEX_POINT('',#34);#42=VERTEX_POINT('',#19);#43=VERTEX_POINT('',#35);\n"
        << "#44=DIRECTION('',(1.,0.,0.));#45=DIRECTION('',(0.,1.,0.));#46=DIRECTION('',(0.,0.,1.));\n"
        << "#49=VECTOR('',#44,1.);#50=VECTOR('',#45,1.);#51=VECTOR('',#46,1.);\n"
        << "#54=CIRCLE('',#8,1.);#55=CIRCLE('',#9,1.);#56=CIRCLE('',#10,2.);#57=CIRCLE('',#9,3.);\n"
        << "#58=LINE('',#30,#49);#59=LINE('',#31,#50);#60=LINE('',#33,#49);#61=LINE('',#34,#50);#62=LINE('',#30,#51);#63=LINE('',#31,#51);\n"
        << "#64=B_SPLINE_CURVE_WITH_KNOTS('',3,(#16,#17,#18,#19),.UNSPECIFIED.,.F.,.F.,(4,4),(0.,1.),.UNSPECIFIED.);\n"
        << "#65=CARTESIAN_POINT('',(0.,2.,0.));#66=CARTESIAN_POINT('',(0.,2.3333333333333335,0.3333333333333333));\n"
        << "#67=CARTESIAN_POINT('',(0.,2.6666666666666665,0.6666666666666666));#68=CARTESIAN_POINT('',(0.,3.,1.));\n"
        << "#69=B_SPLINE_CURVE_WITH_KNOTS('',3,(#65,#66,#67,#68),.UNSPECIFIED.,.F.,.F.,(4,4),(0.,1.),.UNSPECIFIED.);\n"
        << "#70=CARTESIAN_POINT('',(0.,0.));#73=DIRECTION('',(1.,0.));#74=DIRECTION('',(0.,1.));#71=VECTOR('',#73,1.);#72=LINE('',#70,#71);\n"
        << "#75=GEOMETRIC_REPRESENTATION_CONTEXT(2);\n"
        << "#76=DEFINITIONAL_REPRESENTATION('',(#72),#75);#77=PCURVE('',#21,#76);\n"
        << "#78=CARTESIAN_POINT('',(0.,1.));#79=LINE('',#78,#71);#80=DEFINITIONAL_REPRESENTATION('',(#79),#75);#81=PCURVE('',#21,#80);\n"
        << "#82=VECTOR('',#74,1.);#83=LINE('',#70,#82);#84=DEFINITIONAL_REPRESENTATION('',(#83),#75);#85=PCURVE('',#21,#84);\n"
        << "#86=CARTESIAN_POINT('',(1.5707963267948966,0.));#87=LINE('',#86,#82);#88=DEFINITIONAL_REPRESENTATION('',(#87),#75);#89=PCURVE('',#21,#88);\n"
        << "#90=SURFACE_CURVE('',#56,(#77),.PCURVE_S1.);#91=SURFACE_CURVE('',#57,(#81),.PCURVE_S1.);\n"
        << "#92=SURFACE_CURVE('',#64,(#85),.PCURVE_S1.);#93=SURFACE_CURVE('',#69,(#89),.PCURVE_S1.);\n"
        << "#100=EDGE_CURVE('',#36,#37,#54,.T.);#101=EDGE_CURVE('',#40,#41,#55,.T.);#102=EDGE_CURVE('',#36,#38,#58,.T.);#103=EDGE_CURVE('',#37,#39,#59,.T.);\n"
        << "#104=EDGE_CURVE('',#40,#42,#60,.T.);#105=EDGE_CURVE('',#41,#43,#61,.T.);#106=EDGE_CURVE('',#36,#40,#62,.T.);#107=EDGE_CURVE('',#37,#41,#63,.T.);\n"
        << "#108=EDGE_CURVE('',#38,#39,#90,.T.);#109=EDGE_CURVE('',#42,#43,#91,.T.);#110=EDGE_CURVE('',#38,#42,#92,.T.);#111=EDGE_CURVE('',#39,#43,#93,.T.);\n"
        << "#120=ORIENTED_EDGE('',*,*,#108,.T.);#121=ORIENTED_EDGE('',*,*,#111,.T.);#122=ORIENTED_EDGE('',*,*,#109,.F.);#123=ORIENTED_EDGE('',*,*,#110,.F.);\n"
        << "#124=EDGE_LOOP('',(#120,#121,#122,#123));#125=FACE_OUTER_BOUND('',#124,.T.);#126=ADVANCED_FACE('',(#125),#21,.T.);\n"
        << "#127=ORIENTED_EDGE('',*,*,#100,.F.);#128=ORIENTED_EDGE('',*,*,#106,.T.);#129=ORIENTED_EDGE('',*,*,#101,.T.);#130=ORIENTED_EDGE('',*,*,#107,.F.);\n"
        << "#131=EDGE_LOOP('',(#127,#128,#129,#130));#132=FACE_OUTER_BOUND('',#131,.T.);#133=ADVANCED_FACE('',(#132),#22,.F.);\n"
        << "#134=ORIENTED_EDGE('',*,*,#102,.T.);#135=ORIENTED_EDGE('',*,*,#108,.T.);#136=ORIENTED_EDGE('',*,*,#103,.F.);#137=ORIENTED_EDGE('',*,*,#100,.F.);\n"
        << "#138=EDGE_LOOP('',(#134,#135,#136,#137));#139=FACE_OUTER_BOUND('',#138,.T.);#140=ADVANCED_FACE('',(#139),#23,.F.);\n"
        << "#141=ORIENTED_EDGE('',*,*,#104,.T.);#142=ORIENTED_EDGE('',*,*,#109,.T.);#143=ORIENTED_EDGE('',*,*,#105,.F.);#144=ORIENTED_EDGE('',*,*,#101,.F.);\n"
        << "#145=EDGE_LOOP('',(#141,#142,#143,#144));#146=FACE_OUTER_BOUND('',#145,.T.);#147=ADVANCED_FACE('',(#146),#24,.T.);\n"
        << "#148=ORIENTED_EDGE('',*,*,#106,.F.);#149=ORIENTED_EDGE('',*,*,#102,.T.);#150=ORIENTED_EDGE('',*,*,#110,.T.);#151=ORIENTED_EDGE('',*,*,#104,.F.);\n"
        << "#152=EDGE_LOOP('',(#148,#149,#150,#151));#153=FACE_OUTER_BOUND('',#152,.T.);#154=ADVANCED_FACE('',(#153),#25,.T.);\n"
        << "#155=ORIENTED_EDGE('',*,*,#107,.T.);#156=ORIENTED_EDGE('',*,*,#105,.T.);#157=ORIENTED_EDGE('',*,*,#111,.F.);#158=ORIENTED_EDGE('',*,*,#103,.F.);\n"
        << "#159=EDGE_LOOP('',(#155,#156,#157,#158));#160=FACE_OUTER_BOUND('',#159,.T.);#161=ADVANCED_FACE('',(#160),#26,.T.);\n"
        << "#162=CLOSED_SHELL('',(#126,#133,#140,#147,#154,#161));#163=MANIFOLD_SOLID_BREP('',#162);\nENDSEC;\nEND-ISO-10303-21;\n";
    const std::vector<BRep> read = file_step::read_file_step_breps(path);
    std::filesystem::remove(path);
    MINI_CHECK(read.size() == 1 && read[0].is_valid() && read[0].is_solid());
    MINI_CHECK(std::abs(read[0].volume_exact() - 4.0 * pi / 3.0) < 1e-4);
    const brep_measure::Volume vm = brep_measure::solid_volume_closure(read[0], 0);
    MINI_CHECK(vm.closure_error < 0.02);
    const std::vector<Mesh> meshes = read[0].face_meshes();
    MINI_CHECK((int)meshes.size() == read[0].face_count());
    for (const Mesh& m : meshes)
        MINI_CHECK(m.number_of_faces() > 0);
}
MINI_TEST("FileStep", "PoleLune HoleOrientation And BSplineGapClosure") {
    const double pi = 3.14159265358979323846;
    const std::string hole_path = serialization_path("cw_outer_and_hole.step");
    std::ofstream(hole_path)
        << "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n"
        << "#1=CARTESIAN_POINT('',(0.,0.,0.));#2=DIRECTION('',(0.,0.,1.));#3=DIRECTION('',(1.,0.,0.));#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);#5=PLANE('',#4);\n"
        << "#10=CARTESIAN_POINT('',(0.,0.,0.));#11=CARTESIAN_POINT('',(0.,4.,0.));#12=CARTESIAN_POINT('',(4.,4.,0.));#13=CARTESIAN_POINT('',(4.,0.,0.));\n"
        << "#14=CARTESIAN_POINT('',(1.,1.,0.));#15=CARTESIAN_POINT('',(2.,1.,0.));#16=CARTESIAN_POINT('',(1.,2.,0.));\n"
        << "#20=VERTEX_POINT('',#10);#21=VERTEX_POINT('',#11);#22=VERTEX_POINT('',#12);#23=VERTEX_POINT('',#13);\n"
        << "#24=VERTEX_POINT('',#14);#25=VERTEX_POINT('',#15);#26=VERTEX_POINT('',#16);\n"
        << "#30=B_SPLINE_CURVE_WITH_KNOTS('',1,(#10,#11),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);\n"
        << "#31=B_SPLINE_CURVE_WITH_KNOTS('',1,(#11,#12),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);\n"
        << "#32=B_SPLINE_CURVE_WITH_KNOTS('',1,(#12,#13),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);\n"
        << "#33=B_SPLINE_CURVE_WITH_KNOTS('',1,(#13,#10),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);\n"
        << "#34=B_SPLINE_CURVE_WITH_KNOTS('',1,(#14,#15),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);\n"
        << "#35=B_SPLINE_CURVE_WITH_KNOTS('',1,(#15,#16),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);\n"
        << "#36=B_SPLINE_CURVE_WITH_KNOTS('',1,(#16,#14),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);\n"
        << "#40=EDGE_CURVE('',#20,#21,#30,.T.);#41=EDGE_CURVE('',#21,#22,#31,.T.);#42=EDGE_CURVE('',#22,#23,#32,.T.);#43=EDGE_CURVE('',#23,#20,#33,.T.);\n"
        << "#44=EDGE_CURVE('',#24,#25,#34,.T.);#45=EDGE_CURVE('',#25,#26,#35,.T.);#46=EDGE_CURVE('',#26,#24,#36,.T.);\n"
        << "#50=ORIENTED_EDGE('',*,*,#40,.T.);#51=ORIENTED_EDGE('',*,*,#41,.T.);#52=ORIENTED_EDGE('',*,*,#42,.T.);#53=ORIENTED_EDGE('',*,*,#43,.T.);\n"
        << "#54=ORIENTED_EDGE('',*,*,#44,.F.);#55=ORIENTED_EDGE('',*,*,#46,.F.);#56=ORIENTED_EDGE('',*,*,#45,.F.);\n"
        << "#60=EDGE_LOOP('',(#50,#51,#52,#53));#61=EDGE_LOOP('',(#54,#55,#56));\n"
        << "#62=FACE_OUTER_BOUND('',#60,.T.);#63=FACE_BOUND('',#61,.T.);#64=ADVANCED_FACE('',(#62,#63),#5,.T.);\n"
        << "#65=OPEN_SHELL('',(#64));#66=SHELL_BASED_SURFACE_MODEL('',(#65));\nENDSEC;\nEND-ISO-10303-21;\n";
    const std::vector<BRep> hole = file_step::read_file_step_breps(hole_path);
    std::filesystem::remove(hole_path);
    MINI_CHECK(hole.size() == 1 && hole[0].is_valid());
    const std::string lune_path = serialization_path("pole_lune_face_bound.step");
    std::ofstream(lune_path)
        << "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n"
        << "#1=CARTESIAN_POINT('',(0.,0.,0.));#2=DIRECTION('',(0.,0.,1.));#3=DIRECTION('',(1.,0.,0.));#4=DIRECTION('',(0.,1.,0.));#5=DIRECTION('',(0.,-1.,0.));\n"
        << "#6=AXIS2_PLACEMENT_3D('',#1,#2,#3);#7=AXIS2_PLACEMENT_3D('',#1,#5,#3);#8=AXIS2_PLACEMENT_3D('',#1,#3,#4);\n"
        << "#9=SPHERICAL_SURFACE('',#6,2.);#10=PLANE('',#7);#11=PLANE('',#8);\n"
        << "#12=CARTESIAN_POINT('',(0.,0.,2.));#13=CARTESIAN_POINT('',(0.,0.,-2.));#14=VERTEX_POINT('',#12);#15=VERTEX_POINT('',#13);\n"
        << "#16=CIRCLE('',#7,2.);#17=CIRCLE('',#8,2.);#18=DIRECTION('',(0.,0.,-1.));#19=VECTOR('',#18,1.);#20=LINE('',#12,#19);\n"
        << "#21=EDGE_CURVE('',#15,#14,#16,.T.);#22=EDGE_CURVE('',#14,#15,#17,.T.);#23=EDGE_CURVE('',#14,#15,#20,.T.);\n"
        << "#24=ORIENTED_EDGE('',*,*,#21,.T.);#25=ORIENTED_EDGE('',*,*,#22,.T.);#26=EDGE_LOOP('',(#24,#25));\n"
        << "#27=ORIENTED_EDGE('',*,*,#21,.F.);#28=ORIENTED_EDGE('',*,*,#23,.F.);#29=EDGE_LOOP('',(#27,#28));\n"
        << "#30=ORIENTED_EDGE('',*,*,#22,.F.);#31=ORIENTED_EDGE('',*,*,#23,.T.);#32=EDGE_LOOP('',(#30,#31));\n"
        << "#33=FACE_BOUND('',#26,.T.);#34=FACE_BOUND('',#29,.T.);#35=FACE_BOUND('',#32,.T.);\n"
        << "#36=ADVANCED_FACE('',(#33),#9,.T.);#37=ADVANCED_FACE('',(#34),#10,.T.);#38=ADVANCED_FACE('',(#35),#11,.F.);\n"
        << "#39=CLOSED_SHELL('',(#36,#37,#38));#40=MANIFOLD_SOLID_BREP('',#39);\nENDSEC;\nEND-ISO-10303-21;\n";
    const std::vector<BRep> lune = file_step::read_file_step_breps(lune_path);
    std::filesystem::remove(lune_path);
    MINI_CHECK(lune.size() == 1 && lune[0].is_valid() && lune[0].is_solid());
    MINI_CHECK(std::abs(lune[0].volume_exact() - 8.0 * pi / 3.0) < 1e-6);

    const std::string gap_path = serialization_path("bspline_vertex_gap_closure.step");
    std::ofstream(gap_path)
        << "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n"
        << "#1=CARTESIAN_POINT('',(0.,0.,0.));#2=CARTESIAN_POINT('',(2.,0.,0.));#3=CARTESIAN_POINT('',(0.,2.,0.));#4=CARTESIAN_POINT('',(2.,2.,0.));\n"
        << "#5=B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#1,#3),(#2,#4)),.UNSPECIFIED.,.F.,.F.,.F.,(2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.);\n"
        << "#6=CARTESIAN_POINT('',(1.,0.,0.));#7=CARTESIAN_POINT('',(1.,1.,0.));#8=CARTESIAN_POINT('',(0.,1.,0.));\n"
        << "#9=CARTESIAN_POINT('',(0.998,1.004,0.));#10=CARTESIAN_POINT('',(1.004,0.998,0.));\n"
        << "#11=VERTEX_POINT('',#1);#12=VERTEX_POINT('',#6);#13=VERTEX_POINT('',#7);#14=VERTEX_POINT('',#8);\n"
        << "#15=DIRECTION('',(1.,0.,0.));#18=DIRECTION('',(0.,-1.,0.));#19=VECTOR('',#15,1.);#22=VECTOR('',#18,1.);\n"
        << "#23=LINE('',#1,#19);#24=B_SPLINE_CURVE_WITH_KNOTS('',1,(#6,#9),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);\n"
        << "#25=B_SPLINE_CURVE_WITH_KNOTS('',1,(#10,#8),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);#26=LINE('',#8,#22);\n"
        << "#27=EDGE_CURVE('',#11,#12,#23,.T.);#28=EDGE_CURVE('',#12,#13,#24,.T.);#29=EDGE_CURVE('',#13,#14,#25,.T.);#30=EDGE_CURVE('',#14,#11,#26,.T.);\n"
        << "#31=ORIENTED_EDGE('',*,*,#27,.T.);#32=ORIENTED_EDGE('',*,*,#28,.T.);#33=ORIENTED_EDGE('',*,*,#29,.T.);#34=ORIENTED_EDGE('',*,*,#30,.T.);\n"
        << "#35=EDGE_LOOP('',(#31,#32,#33,#34));#36=FACE_OUTER_BOUND('',#35,.T.);#37=ADVANCED_FACE('',(#36),#5,.T.);\n"
        << "#38=OPEN_SHELL('',(#37));#39=SHELL_BASED_SURFACE_MODEL('',(#38));\nENDSEC;\nEND-ISO-10303-21;\n";
    const std::vector<BRep> gap = file_step::read_file_step_breps(gap_path);
    std::filesystem::remove(gap_path);
    MINI_CHECK(gap.size() == 1 && gap[0].is_valid());
}
MINI_TEST("FileStep", "Curve Cut Beside A Knot Round Trips") {
    // the knot 1 twice, the cut 1e-13 past it: merged with the four of the end they would be six of a cubic
    NurbsCurve curve(3, false, 4, 6);
    curve.m_nurbsknot = {0, 0, 0, 1, 1, 2, 2, 2};
    const Point poles[] = {Point(0, 0, 0), Point(1, 2, 0), Point(2, 2, 1), Point(4, 1, 0), Point(5, 0, 2), Point(6, 3, 0)};
    for (int i = 0; i < 6; ++i)
        curve.set_cv(i, poles[i]);
    for (const auto& [t0, t1] : {std::pair{0.0, 1.0 + 1e-13}, std::pair{1.0 - 1e-13, 2.0}}) {
        NurbsCurve cut = curve;
        MINI_CHECK(cut.trim(t0, t1));
        const std::string path = serialization_path("cut_beside_knot.step");
        MINI_CHECK(file_step::write_file_step_nurbscurves({cut}, path));
        const std::vector<NurbsCurve> read = file_step::read_file_step_nurbscurves(path);
        std::filesystem::remove(path);
        MINI_CHECK(read.size() == 1 && read[0].is_valid() && read[0].cv_count() == cut.cv_count());
        MINI_CHECK(read[0].point_at_start().distance(curve.point_at(t0)) < 1e-12 && read[0].point_at_end().distance(curve.point_at(t1)) < 1e-12);
    }
}
MINI_TEST("FileStep", "Curve With An End Knot Above Its Order Loses The Surplus Poles") {
    const std::string path = serialization_path("surplus_end_knots.step");
    std::ofstream(path) << "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n"
                        << "#1=CARTESIAN_POINT('',(9.,9.,9.));#2=CARTESIAN_POINT('',(1.,2.,0.));#3=CARTESIAN_POINT('',(2.,2.,0.));#4=CARTESIAN_POINT('',(3.,0.,1.));\n"
                        << "#5=(BOUNDED_CURVE()B_SPLINE_CURVE(2,(#1,#2,#3,#4,#1,#1),.UNSPECIFIED.,.F.,.U.)B_SPLINE_CURVE_WITH_KNOTS((4,5),(0.,1.),.UNSPECIFIED.)\n"
                        << "CURVE()GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE((5.,1.,2.,1.,5.,5.))REPRESENTATION_ITEM(''));\nENDSEC;\nEND-ISO-10303-21;\n";
    const std::vector<NurbsCurve> read = file_step::read_file_step_nurbscurves(path);
    std::filesystem::remove(path);
    MINI_CHECK(read.size() == 1 && read[0].is_valid() && read[0].cv_count() == 3);
    MINI_CHECK(read[0].point_at_start().distance(Point(1, 2, 0)) < 1e-15 && read[0].point_at_end().distance(Point(3, 0, 1)) < 1e-15);
    MINI_CHECK(read[0].point_at_middle().distance(Point(2, 5.0 / 3.0, 1.0 / 6.0)) < 1e-15);
}
MINI_TEST("FileStep", "BRep Read Closed Shell Around Its Outside Turned Over") {
    std::string text = step_fixture("senses_cube.step");
    for (const std::string type : {"ADVANCED_FACE(", "FACE_SURFACE(", "FACE_BOUND(", "FACE_OUTER_BOUND("})
        for (size_t at = text.find(type); at != std::string::npos; at = text.find(type, at + 1)) {
            char& sense = text[text.rfind('.', text.find(';', at)) - 1];
            sense = sense == 'T' ? 'F' : 'T';
        }
    const auto shapes = step_read_text(text, "inside_out_cube.step");
    MINI_CHECK(shapes.size() == 1 && shapes[0].is_valid() && shapes[0].is_solid());
    MINI_CHECK(std::abs(brep_measure::volume_closure(shapes[0]).value - 1.0) < 1e-12);
    const BRep common = bop::apply(shapes[0], BRep::create_box(1, 1, 1), bop::Operation::Intersection);
    MINI_CHECK(common.is_solid() && std::abs(common.volume_exact() - 0.125) < 1e-12);
}
MINI_TEST("FileStep", "BRep Read Quarter Of A Tube Between Two Circles On The Side They Turn To") {
    // the tube of radius 1 around the circle of radius 3, below z = 0: its quarter inside that circle or outside it, without a seam
    const double pi = 3.14159265358979323846;
    for (const std::string tube : {"TOROIDAL_SURFACE('',#10,3.,1.)", "SURFACE_OF_REVOLUTION('',#8,#5)"})
        for (const bool inner : {true, false}) {
            const std::string top = inner ? "2." : "4.", sense = inner ? ".F." : ".T.";
            const auto shapes = step_read_text(
                "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n"
                "#1=CARTESIAN_POINT('',(0.,0.,0.));#2=DIRECTION('',(0.,0.,1.));#3=DIRECTION('',(1.,0.,0.));#4=DIRECTION('',(0.,-1.,0.));#5=AXIS1_PLACEMENT('',#1,#2);\n"
                "#6=CARTESIAN_POINT('',(3.,0.,0.));#7=AXIS2_PLACEMENT_3D('',#6,#4,#3);#8=CIRCLE('',#7,1.);#9=" + tube + ";#10=AXIS2_PLACEMENT_3D('',#1,#2,#3);\n"
                "#11=CARTESIAN_POINT('',(0.,0.,-1.));#12=AXIS2_PLACEMENT_3D('',#11,#2,#3);#13=PLANE('',#10);#14=PLANE('',#12);#15=CIRCLE('',#10," + top + ");#16=CIRCLE('',#12,3.);\n"
                "#17=CARTESIAN_POINT('',(" + top + ",0.,0.));#18=CARTESIAN_POINT('',(3.,0.,-1.));#19=VERTEX_POINT('',#17);#20=VERTEX_POINT('',#18);\n"
                "#21=EDGE_CURVE('',#19,#19,#15,.T.);#22=EDGE_CURVE('',#20,#20,#16,.T.);#23=ORIENTED_EDGE('',*,*,#21,.F.);#24=ORIENTED_EDGE('',*,*,#22,.T.);\n"
                "#25=ORIENTED_EDGE('',*,*,#21,.T.);#26=ORIENTED_EDGE('',*,*,#22,.F.);#27=EDGE_LOOP('',(#23));#28=EDGE_LOOP('',(#24));#29=EDGE_LOOP('',(#25));#30=EDGE_LOOP('',(#26));\n"
                "#31=FACE_BOUND('',#27,.T.);#32=FACE_BOUND('',#28,.T.);#33=FACE_BOUND('',#29,.T.);#34=FACE_BOUND('',#30,.T.);\n"
                "#35=ADVANCED_FACE('',(#31,#32),#9," + sense + ");#36=ADVANCED_FACE('',(#33),#13,.T.);#37=ADVANCED_FACE('',(#34),#14,.F.);\n"
                "#38=CLOSED_SHELL('',(#35,#36,#37));#39=MANIFOLD_SOLID_BREP('',#38);\nENDSEC;\nEND-ISO-10303-21;\n", "tube_quarter.step");
            MINI_CHECK(shapes.size() == 1 && shapes[0].is_valid() && shapes[0].is_solid());
            MINI_CHECK(std::abs(brep_measure::volume_closure(shapes[0]).value - pi * (29.0 / 3.0 + (inner ? -1.5 : 1.5) * pi)) < 1e-9);
        }
}
MINI_TEST("FileStep", "BRep Read Seam To An Apex Off Its Vertex Keeps Its Angle") {
    // the apex vertex and the seam's end 5e-8 beside the apex, where an angle of its own means nothing
    for (BRep cone : {BRep::create_cone(1.0, 2.0), BRep::create_cone(1.0, 2.0).as_nurbs()}) {
        const auto beside = [](const Point& p) { return std::hypot(p[0], p[1]) < 1e-9 ? Point(p[0] - 4e-8, p[1] + 3e-8, p[2]) : p; };
        for (BRepVertex& v : cone.m_vertices)
            v.point = beside(v.point);
        for (BRepEdge& e : cone.m_edges) {
            e.pcurves.clear();
            if (!e.degenerated && e.start_vertex != e.end_vertex) {
                NurbsCurve seam = cone.m_curves_3d[e.curve_3d_index].nurbs();
                for (int i = 0; i < seam.cv_count(); ++i)
                    seam.set_cv(i, beside(seam.get_cv(i)));
                cone.m_curves_3d[e.curve_3d_index] = Curve(seam);
            }
        }
        const std::string path = serialization_path("apex_beside_vertex.step");
        MINI_CHECK(file_step::write_file_step_brep(cone, path));
        const auto read = nurbs_breps(file_step::read_file_step_breps(path));
        std::filesystem::remove(path);
        MINI_CHECK(read.size() == 1 && read[0].is_valid() && read[0].is_solid());
        double off = 0.0;
        for (const BRepEdge& e : read[0].m_edges)
            for (const BRepCurveOnSurface& pc : e.pcurves)
                for (const int image : {pc.curve_2d_index, pc.curve_2d_index_2})
                    for (int i = 0; i <= 1000 && image >= 0 && !e.degenerated; ++i) {
                        const NurbsCurve &world = read[0].m_curves_3d[e.curve_3d_index].nurbs(), &flat = read[0].m_curves_2d[image].nurbs();
                        const Point uv = flat.point_at(flat.domain_start() + (flat.domain_end() - flat.domain_start()) * i / 1000);
                        off = std::max(off, read[0].m_surfaces[pc.surface_index].point_at(uv[0], uv[1]).distance(world.point_at(world.domain_start() + (world.domain_end() - world.domain_start()) * i / 1000)));
                    }
        MINI_CHECK(off < 1e-7);
    }
}

MINI_TEST("FileStep", "BRep Read Line Beside Its Vertex Stays Where It Is") {
    // Corners of a box written 5e-4 beside its edges: their lines are the file's and the corners reach them, but a line as far from both its ends is shifted onto them.
    const BRep box = BRep::create_box(1, 2, 3);
    for (int corners : {1, 2}) {
        BRep beside = box;
        const BRepEdge& shifted = box.m_edges[0];
        for (int v : {shifted.start_vertex, shifted.end_vertex})
            if (corners == 2 || v == shifted.start_vertex) {
                const Vector along = box.m_vertices[shifted.end_vertex].point - box.m_vertices[shifted.start_vertex].point;
                beside.m_vertices[v].point = box.m_vertices[v].point + Vector(along[1] + along[2], along[2] + along[0], along[0] + along[1]) * (5e-4 / (std::sqrt(2.0) * along.magnitude()));
            }
        const std::string path = serialization_path("line_beside_vertex.step");
        MINI_CHECK(file_step::write_file_step_brep(beside, path));
        const auto read = file_step::read_file_step_breps(path);
        std::filesystem::remove(path);
        MINI_CHECK(read.size() == 1 && read[0].is_valid() && read[0].is_solid());
        int moved = 0;
        for (int i = 0; i < read[0].edge_count(); ++i) {
            const Curve edge = read[0].edge_curve(i);
            const Point middle = edge.point_at(0.5 * (edge.domain().first + edge.domain().second));
            double off = INFINITY;
            for (int k = 0; k < box.edge_count(); ++k)
                off = std::min(off, box.edge_curve(k).closest_point(middle).distance(middle));
            MINI_CHECK(off < 1e-12 || std::abs(off - 5e-4) < 1e-12);
            moved += off > 1e-12;
        }
        MINI_CHECK(moved == corners - 1);
    }
}

MINI_TEST("FileStep", "BRep Read Two Half Cones Whose Apex Vertex Lies Beside The Apex") {
    // The lines from the base to the apex are the file's: they end 1.85e-7 down their generators, short of a vertex 7.5e-7 beside the apex. Within the file's
    // uncertainty that vertex is the apex all the same: the angle is free there (ShapeFix_Wire::FixShifted) and a degenerated edge closes each half (FixDegenerated).
    const std::vector<BRep> read = step_read_text(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n"
        "#1=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-06),$,'','');\n"
        "#2=CARTESIAN_POINT('',(0.,0.,0.));#3=DIRECTION('',(0.,0.,1.));#4=DIRECTION('',(1.,0.,0.));#5=AXIS2_PLACEMENT_3D('',#2,#3,#4);\n"
        "#6=CONICAL_SURFACE('',#5,6.,1.0471975511965976);#7=PLANE('',#5);#8=CIRCLE('',#5,6.);\n"
        "#9=CARTESIAN_POINT('',(0.,-6.,0.));#10=CARTESIAN_POINT('',(0.,6.,0.));#11=CARTESIAN_POINT('',(6.5E-07,0.,-3.4641012451377545));\n"
        "#12=DIRECTION('',(0.,0.8660254037844386,-0.5));#13=DIRECTION('',(0.,-0.8660254037844386,-0.5));#14=VECTOR('',#12,1.);#15=VECTOR('',#13,1.);\n"
        "#16=LINE('',#9,#14);#17=LINE('',#10,#15);#18=VERTEX_POINT('',#9);#19=VERTEX_POINT('',#10);#20=VERTEX_POINT('',#11);\n"
        "#21=EDGE_CURVE('',#18,#19,#8,.T.);#22=EDGE_CURVE('',#19,#18,#8,.T.);#23=EDGE_CURVE('',#18,#20,#16,.T.);#24=EDGE_CURVE('',#19,#20,#17,.T.);\n"
        "#25=ORIENTED_EDGE('',*,*,#21,.T.);#26=ORIENTED_EDGE('',*,*,#22,.T.);#27=ORIENTED_EDGE('',*,*,#23,.T.);#28=ORIENTED_EDGE('',*,*,#24,.F.);\n"
        "#29=ORIENTED_EDGE('',*,*,#21,.F.);#30=ORIENTED_EDGE('',*,*,#24,.T.);#31=ORIENTED_EDGE('',*,*,#23,.F.);#32=ORIENTED_EDGE('',*,*,#22,.F.);\n"
        "#33=EDGE_LOOP('',(#25,#26));#34=EDGE_LOOP('',(#27,#28,#29));#35=EDGE_LOOP('',(#30,#31,#32));\n"
        "#36=FACE_OUTER_BOUND('',#33,.T.);#37=FACE_OUTER_BOUND('',#34,.T.);#38=FACE_OUTER_BOUND('',#35,.T.);\n"
        "#39=ADVANCED_FACE('',(#36),#7,.T.);#40=ADVANCED_FACE('',(#37),#6,.T.);#41=ADVANCED_FACE('',(#38),#6,.T.);\n"
        "#42=CLOSED_SHELL('',(#39,#40,#41));#43=MANIFOLD_SOLID_BREP('',#42);\nENDSEC;\nEND-ISO-10303-21;\n",
        "half_cones.step");
    MINI_CHECK(read.size() == 1 && read[0].is_valid() && read[0].is_solid() && read[0].face_count() == 3);
    MINI_CHECK(std::count_if(read[0].m_edges.begin(), read[0].m_edges.end(), [](const BRepEdge& e) { return e.degenerated; }) == 2);
    MINI_CHECK(std::abs(read[0].volume_exact() - 12.0 * std::numbers::pi * 6.0 / std::tan(std::numbers::pi / 3.0)) < 1e-6);
}
MINI_TEST("FileStep", "BRep Read Degenerated Edges Across A Whole Turn Where A Revolved Face Ends At A Small Circle") {
    // The sides of a wedge run up the profile at u 0 and u pi/2 to one vertex on the circle of radius 0.002 that ends the surface, whose pcurve takes a whole
    // turn from u pi/4. Within the vertex's reach of that circle each side meets it across a gap in u that a degenerated edge spans (ShapeFix_Wire::FixDegenerated).
    const std::vector<BRep> read = step_read_text(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n"
        "#1=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-02),$,'','');\n"
        "#2=CARTESIAN_POINT('',(0.,0.,0.));#3=CARTESIAN_POINT('',(0.,0.,1.));#4=DIRECTION('',(0.,0.,1.));#5=DIRECTION('',(1.,0.,0.));\n"
        "#6=DIRECTION('',(0.70710678118654757,0.70710678118654746,0.));#7=AXIS1_PLACEMENT('',#2,#4);#8=AXIS2_PLACEMENT_3D('',#2,#4,#5);#9=AXIS2_PLACEMENT_3D('',#3,#4,#6);\n"
        "#10=CARTESIAN_POINT('',(1.,0.,0.));#11=CARTESIAN_POINT('',(0.002,0.,1.));#12=CARTESIAN_POINT('',(0.,1.,0.));\n"
        "#13=CARTESIAN_POINT('',(0.0014142135623730963,0.0014142135623730961,1.));\n"
        "#14=B_SPLINE_CURVE_WITH_KNOTS('',1,(#10,#11),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);#15=SURFACE_OF_REVOLUTION('',#14,#7);\n"
        "#16=VERTEX_POINT('',#10);#17=VERTEX_POINT('',#12);#18=VERTEX_POINT('',#13);#19=CIRCLE('',#8,1.);#20=CIRCLE('',#9,0.002);\n"
        "#21=DIRECTION('',(-0.70639861268408788,0.,0.70781424116642078));#22=DIRECTION('',(0.,-0.70639861268408788,0.70781424116642078));\n"
        "#23=VECTOR('',#21,1.4128000566251404);#24=VECTOR('',#22,1.4128000566251404);#25=LINE('',#10,#23);#26=LINE('',#12,#24);\n"
        "#27=DIRECTION('',(1.,0.));#28=DIRECTION('',(0.,1.));#29=VECTOR('',#27,1.);#30=VECTOR('',#28,1.);\n"
        "#31=CARTESIAN_POINT('',(0.,0.));#32=CARTESIAN_POINT('',(0.78539816339744828,1.));#33=CARTESIAN_POINT('',(1.5707963267948966,0.));\n"
        "#34=LINE('',#31,#29);#35=LINE('',#32,#29);#36=LINE('',#31,#30);#37=LINE('',#33,#30);#38=GEOMETRIC_REPRESENTATION_CONTEXT(2);\n"
        "#39=DEFINITIONAL_REPRESENTATION('',(#34),#38);#40=DEFINITIONAL_REPRESENTATION('',(#35),#38);#41=DEFINITIONAL_REPRESENTATION('',(#36),#38);\n"
        "#42=DEFINITIONAL_REPRESENTATION('',(#37),#38);#43=PCURVE('',#15,#39);#44=PCURVE('',#15,#40);#45=PCURVE('',#15,#41);#46=PCURVE('',#15,#42);\n"
        "#47=SURFACE_CURVE('',#19,(#43),.PCURVE_S1.);#48=SURFACE_CURVE('',#20,(#44),.PCURVE_S1.);#49=SURFACE_CURVE('',#25,(#45),.PCURVE_S1.);\n"
        "#50=SURFACE_CURVE('',#26,(#46),.PCURVE_S1.);#51=EDGE_CURVE('',#16,#17,#47,.T.);#52=EDGE_CURVE('',#16,#18,#49,.T.);#53=EDGE_CURVE('',#17,#18,#50,.T.);\n"
        "#54=EDGE_CURVE('',#18,#18,#48,.T.);#55=ORIENTED_EDGE('',*,*,#51,.T.);#56=ORIENTED_EDGE('',*,*,#53,.T.);#57=ORIENTED_EDGE('',*,*,#54,.F.);\n"
        "#58=ORIENTED_EDGE('',*,*,#52,.F.);#59=EDGE_LOOP('',(#55,#56,#57,#58));#60=FACE_OUTER_BOUND('',#59,.T.);#61=ADVANCED_FACE('',(#60),#15,.T.);\n"
        "#62=OPEN_SHELL('',(#61));#63=SHELL_BASED_SURFACE_MODEL('',(#62));\nENDSEC;\nEND-ISO-10303-21;\n",
        "revolved_small_end.step");
    MINI_CHECK(read.size() == 1 && read[0].is_valid() && read[0].face_count() == 1);
    MINI_CHECK(std::count_if(read[0].m_edges.begin(), read[0].m_edges.end(), [](const BRepEdge& e) { return e.degenerated; }) == 2);
    const brep_classify::Solid prepared(read[0], 1e-7, true);
    for (const Point& uv : {Point(0.785, 0.5, 0), Point(0.1, 0.05, 0), Point(3.9, 0.5, 0)})
        MINI_CHECK(brep_classify::face_uv(prepared, 0, uv, 1e-7) == brep_classify::face_uv(read[0], 0, uv, 1e-7));
    MINI_CHECK(brep_classify::face_uv(read[0], 0, Point(0.785, 0.5, 0), 1e-7) == brep_classify::State::Inside);
}
MINI_TEST("FileStep", "BRep Read A Lune Whose Curves Cross Beside One Vertex Keeps The Gap At The Other") {
    // The two curves of a lune cross 0.007 from one of their vertices and end 0.01 and 0.008 beside the other. The crossing is the first vertex's
    // (ShapeAnalysis_Wire::CheckIntersectingEdges): the gap at the second stays open, its vertex covers it, and the curves keep the tolerance they run at.
    const std::vector<BRep> read = step_read_text(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n"
        "#1=CARTESIAN_POINT('',(0.,0.,0.));#2=DIRECTION('',(0.,0.,1.));#3=DIRECTION('',(1.,0.,0.));#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);#5=PLANE('',#4);\n"
        "#6=CARTESIAN_POINT('',(1.,0.,0.));#7=VERTEX_POINT('',#1);#8=VERTEX_POINT('',#6);\n"
        "#9=CARTESIAN_POINT('',(0.,-0.001,0.));#10=CARTESIAN_POINT('',(0.5,0.1,0.));#11=CARTESIAN_POINT('',(1.,0.01,0.));\n"
        "#12=CARTESIAN_POINT('',(0.,0.002,0.));#13=CARTESIAN_POINT('',(0.5,-0.1,0.));#14=CARTESIAN_POINT('',(1.,-0.008,0.));\n"
        "#15=B_SPLINE_CURVE_WITH_KNOTS('',1,(#9,#10,#11),.UNSPECIFIED.,.F.,.F.,(2,1,2),(0.,0.5,1.),.UNSPECIFIED.);\n"
        "#16=B_SPLINE_CURVE_WITH_KNOTS('',1,(#12,#13,#14),.UNSPECIFIED.,.F.,.F.,(2,1,2),(0.,0.5,1.),.UNSPECIFIED.);\n"
        "#17=EDGE_CURVE('',#7,#8,#15,.T.);#18=EDGE_CURVE('',#7,#8,#16,.T.);#19=ORIENTED_EDGE('',*,*,#18,.T.);#20=ORIENTED_EDGE('',*,*,#17,.F.);\n"
        "#21=EDGE_LOOP('',(#19,#20));#22=FACE_OUTER_BOUND('',#21,.T.);#23=ADVANCED_FACE('',(#22),#5,.T.);\n"
        "#24=OPEN_SHELL('',(#23));#25=SHELL_BASED_SURFACE_MODEL('',(#24));\nENDSEC;\nEND-ISO-10303-21;\n",
        "lune_crossing_at_one_vertex.step");
    MINI_CHECK(read.size() == 1 && read[0].is_valid() && read[0].face_count() == 1 && read[0].edge_count() == 2);
    for (const BRepEdge& e : read[0].m_edges)
        MINI_CHECK(e.tolerance < 0.003);
    for (const BRepVertex& v : read[0].m_vertices)
        MINI_CHECK(v.point.distance(Point(1, 0, 0)) < 1e-9 ? v.tolerance >= 0.01 : v.tolerance < 0.003);
}


MINI_TEST("FileStep", "BRep Read A Line And A Circle Crossing Beside Their Vertex Keep Their Pcurves And Raise Their Edges As OCCT") {
    // A half disc's corner at (1, 0) written 1e-5 beside it: the line runs past the circle and the circle starts below the line, so their pcurves cross there.
    // OCCT 8.0.2 keeps both pcurves and gives the line 6.36397e-6 and the circle 6.36393e-6, 9e-6 / sqrt(2) off the chord from the crossing to the vertex.
    const auto shapes = step_read_text(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n"
        "#1=CARTESIAN_POINT('',(0.,0.,0.));#2=DIRECTION('',(0.,0.,1.));#3=DIRECTION('',(1.,0.,0.));#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);#5=PLANE('',#4);#6=CIRCLE('',#4,1.);\n"
        "#7=CARTESIAN_POINT('',(-1.,0.,0.));#8=CARTESIAN_POINT('',(1.00001,-0.00001,0.));#9=VERTEX_POINT('',#7);#10=VERTEX_POINT('',#8);#11=VECTOR('',#3,1.);#12=LINE('',#7,#11);\n"
        "#13=EDGE_CURVE('',#9,#10,#12,.T.);#14=EDGE_CURVE('',#10,#9,#6,.T.);#15=ORIENTED_EDGE('',*,*,#13,.T.);#16=ORIENTED_EDGE('',*,*,#14,.T.);#17=EDGE_LOOP('',(#15,#16));\n"
        "#18=FACE_OUTER_BOUND('',#17,.T.);#19=ADVANCED_FACE('',(#18),#5,.T.);#20=OPEN_SHELL('',(#19));#21=SHELL_BASED_SURFACE_MODEL('',(#20));\nENDSEC;\nEND-ISO-10303-21;\n",
        "circle_crossed_beside_vertex.step");
    MINI_CHECK(shapes.size() == 1 && shapes[0].is_valid() && shapes[0].edge_count() == 2);
    for (int i = 0; i < shapes[0].edge_count(); ++i)
        MINI_CHECK(std::abs(shapes[0].m_edges[i].tolerance - 6.3639e-6) < 1e-9 && brep_check::deviation(shapes[0], i) < 1e-9);
}

MINI_TEST("FileStep", "BRep Read Freeform Edge Keeps Its Tolerance On Analytic Face") {
    // A B-spline edge of a conical face keeps its Nurbs 3d curve in to_analytic, so the tolerance from its NURBS pcurve fit is not dropped as a replaced rational arc's is.
    const auto shapes = step_read_text(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n"
        "#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));#2=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));#3=(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT());\n"
        "#4=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.E-05),#1,'','');#5=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#4))GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2,#3))REPRESENTATION_CONTEXT('',''));\n"
        "#10=CARTESIAN_POINT('',(0.,0.,14.98));#11=DIRECTION('',(0.,0.,-1.));#12=DIRECTION('',(0.,1.,0.));#13=AXIS2_PLACEMENT_3D('',#10,#11,#12);#14=CONICAL_SURFACE('',#13,22.96,1.565016044351);\n"
        "#15=DIRECTION('',(0.,0.,1.));#16=DIRECTION('',(0.13052619222,0.991444861374,0.));#17=AXIS2_PLACEMENT_3D('',#10,#15,#16);#18=CIRCLE('',#17,22.96);\n"
        "#20=CARTESIAN_POINT('',(-2.996881373372,22.763574017143,14.98));#21=CARTESIAN_POINT('',(-2.623575273267,19.928032671961,14.996531844622));\n"
        "#22=CARTESIAN_POINT('',(2.623575113908,19.928031461508,14.99653185168));#23=CARTESIAN_POINT('',(2.996881373372,22.763574017143,14.98));\n"
        "#24=VERTEX_POINT('',#20);#25=VERTEX_POINT('',#21);#26=VERTEX_POINT('',#22);#27=VERTEX_POINT('',#23);\n"
        "#28=DIRECTION('',(0.130524011677,-0.991428298508,5.780250255572E-03));#29=DIRECTION('',(-0.130524011677,-0.991428298508,5.780250255572E-03));\n"
        "#30=VECTOR('',#28,1.);#31=VECTOR('',#29,1.);#32=LINE('',#20,#30);#33=LINE('',#23,#31);\n"
        "#40=CARTESIAN_POINT('',(2.933291227477,19.887256640249,14.996531851236));#41=CARTESIAN_POINT('',(2.855862180245,19.897450348044,14.996531851347));\n"
        "#42=CARTESIAN_POINT('',(2.778433133014,19.907644055839,14.996531851458));#43=CARTESIAN_POINT('',(2.701004085783,19.917837763634,14.996531851569));\n"
        "#44=CARTESIAN_POINT('',(1.319286298673,20.09974401046,14.996531853549));#45=CARTESIAN_POINT('',(3.569476686227E-06,20.15763293781,14.99653187537));\n"
        "#46=CARTESIAN_POINT('',(-1.319293393803,20.099744741223,14.996531844045));#47=CARTESIAN_POINT('',(-2.701004340441,19.91783893581,14.996531844657));\n"
        "#48=CARTESIAN_POINT('',(-2.778433384342,19.907645202723,14.996531844691));#49=CARTESIAN_POINT('',(-2.855862428244,19.897451469636,14.996531844725));\n"
        "#50=CARTESIAN_POINT('',(-2.933291472145,19.887257736549,14.996531844759));\n"
        "#51=B_SPLINE_CURVE_WITH_KNOTS('',4,(#40,#41,#42,#43,#44,#45,#46,#47,#48,#49,#50),.UNSPECIFIED.,.F.,.F.,(5,3,3,5),(-0.303063826952,-5.869394110074E-07,5.105085754112,5.408150569772),.UNSPECIFIED.);\n"
        "#60=EDGE_CURVE('',#24,#25,#32,.T.);#61=EDGE_CURVE('',#26,#25,#51,.T.);#62=EDGE_CURVE('',#27,#26,#33,.T.);#63=EDGE_CURVE('',#27,#24,#18,.T.);\n"
        "#64=ORIENTED_EDGE('',*,*,#60,.T.);#65=ORIENTED_EDGE('',*,*,#61,.F.);#66=ORIENTED_EDGE('',*,*,#62,.F.);#67=ORIENTED_EDGE('',*,*,#63,.T.);\n"
        "#68=EDGE_LOOP('',(#64,#65,#66,#67));#69=FACE_BOUND('',#68,.F.);#70=ADVANCED_FACE('',(#69),#14,.F.);#71=OPEN_SHELL('',(#70));\n"
        "#72=SHELL_BASED_SURFACE_MODEL('',(#71));#73=SHAPE_DEFINITION_REPRESENTATION(#74,#75);#74=PRODUCT_DEFINITION_SHAPE('','',#76);\n"
        "#75=MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#72),#5);#76=PRODUCT_DEFINITION('','',#77,#78);#77=PRODUCT_DEFINITION_FORMATION('','',#79);\n"
        "#78=PRODUCT_DEFINITION_CONTEXT('',#80,'design');#79=PRODUCT('','','',(#81));#80=APPLICATION_CONTEXT('');#81=PRODUCT_CONTEXT('',#80,'mechanical');\n"
        "ENDSEC;\nEND-ISO-10303-21;\n",
        "freeform_edge_keeps_tol.step");
    MINI_CHECK(shapes.size() == 1 && shapes[0].is_valid() && shapes[0].edge_count() == 4);
    double max_tol = 0.0;
    for (const BRepEdge& e : shapes[0].m_edges)
        max_tol = std::max(max_tol, e.tolerance);
    MINI_CHECK(max_tol > 7e-6 && max_tol < 8e-6);
}

MINI_TEST("FileStep", "BRep Read A Line And A Circle Meeting At Their Vertex And Crossing Beside It Raise The Circle") {
    // A circle centered at (-0.004, -1) of radius hypot(1, 0.004) meets the top line y = 0 with zero gap at (0, 0) and crosses it again at (-0.008, 0),
    // bowing 8e-6 above the chord between: OCCT 8.0.2 FixIntersectingEdges raises the circle to 7.999976e-6 while keeping the straight lines tight.
    const auto shapes = step_read_text(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n"
        "#10=CARTESIAN_POINT('',(0.,0.,0.));#11=DIRECTION('',(0.,0.,1.));#12=DIRECTION('',(1.,0.,0.));#13=AXIS2_PLACEMENT_3D('',#10,#11,#12);#14=PLANE('',#13);\n"
        "#15=CARTESIAN_POINT('',(-0.004,-1.,0.));#16=AXIS2_PLACEMENT_3D('',#15,#11,#12);#17=CIRCLE('',#16,1.0000079999680002);\n"
        "#18=CARTESIAN_POINT('',(-2.,0.,0.));#19=CARTESIAN_POINT('',(0.,-2.,0.));#20=CARTESIAN_POINT('',(-2.,-2.,0.));\n"
        "#21=VERTEX_POINT('',#18);#22=VERTEX_POINT('',#10);#23=VERTEX_POINT('',#19);#24=VERTEX_POINT('',#20);\n"
        "#25=DIRECTION('',(-1.,0.,0.));#26=DIRECTION('',(0.,1.,0.));#27=VECTOR('',#12,1.);#28=VECTOR('',#25,1.);#29=VECTOR('',#26,1.);\n"
        "#30=LINE('',#18,#27);#31=LINE('',#19,#28);#32=LINE('',#20,#29);\n"
        "#33=EDGE_CURVE('',#21,#22,#30,.T.);#34=EDGE_CURVE('',#22,#23,#17,.T.);#35=EDGE_CURVE('',#23,#24,#31,.T.);#36=EDGE_CURVE('',#24,#21,#32,.T.);\n"
        "#37=ORIENTED_EDGE('',*,*,#33,.T.);#38=ORIENTED_EDGE('',*,*,#34,.T.);#39=ORIENTED_EDGE('',*,*,#35,.T.);#40=ORIENTED_EDGE('',*,*,#36,.T.);\n"
        "#41=EDGE_LOOP('',(#37,#38,#39,#40));#42=FACE_OUTER_BOUND('',#41,.T.);#43=ADVANCED_FACE('',(#42),#14,.T.);\n"
        "#44=OPEN_SHELL('',(#43));#45=SHELL_BASED_SURFACE_MODEL('',(#44));\nENDSEC;\nEND-ISO-10303-21;\n",
        "circle_meeting_vertex_crossing_beside.step");
    MINI_CHECK(shapes.size() == 1 && shapes[0].is_valid() && shapes[0].edge_count() == 4);
    MINI_CHECK(shapes[0].m_edges[0].tolerance < 1e-9 && std::abs(shapes[0].m_edges[1].tolerance - 7.999976e-6) < 1e-9);
}

MINI_TEST("FileStep", "BRep Read Closed BSpline Face Split At Seam Without Seam Edge") {
    // Half an elliptical cylinder (semi-axes 2 and 1, volume pi) whose wall is a clamped closed B-spline over v in [0, 1] with no seam edge, its top and bottom arcs split right at the closing line (2, 0, z) into pcurves on [0.75, 1] and [0, 0.25] while leaving (0.25, 0.75) uncovered: seam_off_pcurves moves the seam into (0.25, 0.75) so the loop closes continuously across v = 1 without inverting the trim.
    const auto shapes = step_read_text(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n"
        "#1=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),$,'','');\n"
        "#2=DIRECTION('',(1.,0.,0.));#3=DIRECTION('',(0.,1.,0.));#4=DIRECTION('',(0.,0.,1.));#5=DIRECTION('',(-1.,0.,0.));#6=DIRECTION('',(0.,0.,-1.));\n"
        "#7=CARTESIAN_POINT('',(0.,1.,0.));#8=VERTEX_POINT('',#7);#9=CARTESIAN_POINT('',(0.,-1.,0.));#10=VERTEX_POINT('',#9);\n"
        "#11=CARTESIAN_POINT('',(0.,1.,1.));#12=VERTEX_POINT('',#11);#13=CARTESIAN_POINT('',(0.,-1.,1.));#14=VERTEX_POINT('',#13);\n"
        "#15=CARTESIAN_POINT('',(2.,0.,0.));#16=CARTESIAN_POINT('',(2.,1.,0.));#17=CARTESIAN_POINT('',(0.,1.,0.));#18=CARTESIAN_POINT('',(-2.,1.,0.));#19=CARTESIAN_POINT('',(-2.,0.,0.));#20=CARTESIAN_POINT('',(-2.,-1.,0.));#21=CARTESIAN_POINT('',(0.,-1.,0.));#22=CARTESIAN_POINT('',(2.,-1.,0.));#23=CARTESIAN_POINT('',(2.,0.,0.));\n"
        "#24=CARTESIAN_POINT('',(2.,0.,1.));#25=CARTESIAN_POINT('',(2.,1.,1.));#26=CARTESIAN_POINT('',(0.,1.,1.));#27=CARTESIAN_POINT('',(-2.,1.,1.));#28=CARTESIAN_POINT('',(-2.,0.,1.));#29=CARTESIAN_POINT('',(-2.,-1.,1.));#30=CARTESIAN_POINT('',(0.,-1.,1.));#31=CARTESIAN_POINT('',(2.,-1.,1.));#32=CARTESIAN_POINT('',(2.,0.,1.));\n"
        "#33=(BOUNDED_SURFACE()B_SPLINE_SURFACE(1,2,((#15,#16,#17,#18,#19,#20,#21,#22,#23),(#24,#25,#26,#27,#28,#29,#30,#31,#32)),.UNSPECIFIED.,.F.,.T.,.F.)B_SPLINE_SURFACE_WITH_KNOTS((2,2),(3,2,2,2,3),(0.,1.),(0.,0.25,0.5,0.75,1.),.UNSPECIFIED.)GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(((1.,0.7071067811865476,1.,0.7071067811865476,1.,0.7071067811865476,1.,0.7071067811865476,1.),(1.,0.7071067811865476,1.,0.7071067811865476,1.,0.7071067811865476,1.,0.7071067811865476,1.)))REPRESENTATION_ITEM('')SURFACE());\n"
        "#34=GEOMETRIC_REPRESENTATION_CONTEXT(2);#35=VERTEX_POINT('',#15);#36=VERTEX_POINT('',#24);\n"
        "#40=(BOUNDED_CURVE()B_SPLINE_CURVE(2,(#21,#22,#23),.UNSPECIFIED.,.F.,.F.)B_SPLINE_CURVE_WITH_KNOTS((3,3),(0.75,1.),.UNSPECIFIED.)CURVE()GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE((1.,0.7071067811865476,1.))REPRESENTATION_ITEM(''));\n"
        "#41=CARTESIAN_POINT('',(0.,0.75));#42=CARTESIAN_POINT('',(0.,1.));#43=B_SPLINE_CURVE_WITH_KNOTS('',1,(#41,#42),.UNSPECIFIED.,.F.,.F.,(2,2),(0.75,1.),.UNSPECIFIED.);\n"
        "#44=DEFINITIONAL_REPRESENTATION('',(#43),#34);#45=PCURVE('',#33,#44);#46=SURFACE_CURVE('',#40,(#45),.PCURVE_S1.);#47=EDGE_CURVE('',#10,#35,#46,.T.);\n"
        "#140=(BOUNDED_CURVE()B_SPLINE_CURVE(2,(#15,#16,#17),.UNSPECIFIED.,.F.,.F.)B_SPLINE_CURVE_WITH_KNOTS((3,3),(0.,0.25),.UNSPECIFIED.)CURVE()GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE((1.,0.7071067811865476,1.))REPRESENTATION_ITEM(''));\n"
        "#141=CARTESIAN_POINT('',(0.,0.));#142=CARTESIAN_POINT('',(0.,0.25));#143=B_SPLINE_CURVE_WITH_KNOTS('',1,(#141,#142),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,0.25),.UNSPECIFIED.);\n"
        "#144=DEFINITIONAL_REPRESENTATION('',(#143),#34);#145=PCURVE('',#33,#144);#146=SURFACE_CURVE('',#140,(#145),.PCURVE_S1.);#147=EDGE_CURVE('',#35,#8,#146,.T.);\n"
        "#48=DIRECTION('',(0.,-1.,0.));#49=VECTOR('',#48,2.);#50=LINE('',#7,#49);#51=EDGE_CURVE('',#8,#10,#50,.T.);\n"
        "#57=(BOUNDED_CURVE()B_SPLINE_CURVE(2,(#30,#31,#32),.UNSPECIFIED.,.F.,.F.)B_SPLINE_CURVE_WITH_KNOTS((3,3),(0.75,1.),.UNSPECIFIED.)CURVE()GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE((1.,0.7071067811865476,1.))REPRESENTATION_ITEM(''));\n"
        "#58=CARTESIAN_POINT('',(1.,0.75));#59=CARTESIAN_POINT('',(1.,1.));#60=B_SPLINE_CURVE_WITH_KNOTS('',1,(#58,#59),.UNSPECIFIED.,.F.,.F.,(2,2),(0.75,1.),.UNSPECIFIED.);\n"
        "#61=DEFINITIONAL_REPRESENTATION('',(#60),#34);#62=PCURVE('',#33,#61);#63=SURFACE_CURVE('',#57,(#62),.PCURVE_S1.);#64=EDGE_CURVE('',#14,#36,#63,.T.);\n"
        "#157=(BOUNDED_CURVE()B_SPLINE_CURVE(2,(#24,#25,#26),.UNSPECIFIED.,.F.,.F.)B_SPLINE_CURVE_WITH_KNOTS((3,3),(0.,0.25),.UNSPECIFIED.)CURVE()GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE((1.,0.7071067811865476,1.))REPRESENTATION_ITEM(''));\n"
        "#158=CARTESIAN_POINT('',(1.,0.));#159=CARTESIAN_POINT('',(1.,0.25));#160=B_SPLINE_CURVE_WITH_KNOTS('',1,(#158,#159),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,0.25),.UNSPECIFIED.);\n"
        "#161=DEFINITIONAL_REPRESENTATION('',(#160),#34);#162=PCURVE('',#33,#161);#163=SURFACE_CURVE('',#157,(#162),.PCURVE_S1.);#164=EDGE_CURVE('',#36,#12,#163,.T.);\n"
        "#65=DIRECTION('',(0.,-1.,0.));#66=VECTOR('',#65,2.);#67=LINE('',#11,#66);#68=EDGE_CURVE('',#12,#14,#67,.T.);\n"
        "#69=VECTOR('',#4,1.);#70=LINE('',#7,#69);#71=CARTESIAN_POINT('',(0.,0.25));#72=CARTESIAN_POINT('',(1.,0.25));#73=B_SPLINE_CURVE_WITH_KNOTS('',1,(#71,#72),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);\n"
        "#74=DEFINITIONAL_REPRESENTATION('',(#73),#34);#75=PCURVE('',#33,#74);#76=SURFACE_CURVE('',#70,(#75),.PCURVE_S1.);#77=EDGE_CURVE('',#8,#12,#76,.T.);\n"
        "#78=VECTOR('',#4,1.);#79=LINE('',#9,#78);#80=CARTESIAN_POINT('',(0.,0.75));#81=CARTESIAN_POINT('',(1.,0.75));#82=B_SPLINE_CURVE_WITH_KNOTS('',1,(#80,#81),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);\n"
        "#83=DEFINITIONAL_REPRESENTATION('',(#82),#34);#84=PCURVE('',#33,#83);#85=SURFACE_CURVE('',#79,(#84),.PCURVE_S1.);#86=EDGE_CURVE('',#10,#14,#85,.T.);\n"
        "#87=ORIENTED_EDGE('',*,*,#47,.T.);#187=ORIENTED_EDGE('',*,*,#147,.T.);#88=ORIENTED_EDGE('',*,*,#77,.T.);#189=ORIENTED_EDGE('',*,*,#164,.F.);#89=ORIENTED_EDGE('',*,*,#64,.F.);#90=ORIENTED_EDGE('',*,*,#86,.F.);\n"
        "#91=EDGE_LOOP('',(#87,#187,#88,#189,#89,#90));#92=FACE_OUTER_BOUND('',#91,.T.);#93=ADVANCED_FACE('',(#92),#33,.F.);\n"
        "#94=AXIS2_PLACEMENT_3D('',#9,#5,#3);#95=PLANE('',#94);#96=ORIENTED_EDGE('',*,*,#86,.T.);#97=ORIENTED_EDGE('',*,*,#68,.F.);#98=ORIENTED_EDGE('',*,*,#77,.F.);#99=ORIENTED_EDGE('',*,*,#51,.T.);\n"
        "#100=EDGE_LOOP('',(#96,#97,#98,#99));#101=FACE_OUTER_BOUND('',#100,.T.);#102=ADVANCED_FACE('',(#101),#95,.T.);\n"
        "#103=AXIS2_PLACEMENT_3D('',#9,#6,#2);#104=PLANE('',#103);#105=ORIENTED_EDGE('',*,*,#51,.F.);#106=ORIENTED_EDGE('',*,*,#147,.F.);#206=ORIENTED_EDGE('',*,*,#47,.F.);\n"
        "#107=EDGE_LOOP('',(#105,#106,#206));#108=FACE_OUTER_BOUND('',#107,.T.);#109=ADVANCED_FACE('',(#108),#104,.T.);\n"
        "#110=AXIS2_PLACEMENT_3D('',#13,#4,#2);#111=PLANE('',#110);#112=ORIENTED_EDGE('',*,*,#64,.T.);#212=ORIENTED_EDGE('',*,*,#164,.T.);#113=ORIENTED_EDGE('',*,*,#68,.T.);\n"
        "#114=EDGE_LOOP('',(#112,#212,#113));#115=FACE_OUTER_BOUND('',#114,.T.);#116=ADVANCED_FACE('',(#115),#111,.T.);\n"
        "#117=CLOSED_SHELL('',(#93,#102,#109,#116));#118=MANIFOLD_SOLID_BREP('',#117);\nENDSEC;\nEND-ISO-10303-21;\n",
        "closed_bspline_split_at_seam.step");
    MINI_CHECK(shapes.size() == 1 && shapes[0].is_valid() && shapes[0].is_solid());
    MINI_CHECK(!shapes[0].mesh().is_empty() && std::abs(shapes[0].volume_exact() - Tolerance::PI) < 1e-7);
}

MINI_TEST("FileStep", "BRep Round Trip Keeps Surface Of Revolution And Linear Extrusion") {
    const Curve arc(NurbsCurve::create(false, 2, {Point(2, 0, 0), Point(3, 0, 1), Point(2, 0, 2)}));
    const BRep rev = brep_sweep::revolve(brep_sweep::face({arc, Curve::line(Point(2, 0, 2), Point(2, 0, 0))}), Point(0, 0, 0), Vector(0, 0, 1), 2.0 * Tolerance::PI);
    const BRep ext = brep_sweep::extrude(brep_sweep::face({arc, Curve::line(Point(2, 0, 2), Point(2, 0, 0))}), Vector(0, 3, 0));
    const std::string p_rev = serialization_path("test_rev_roundtrip.step"), p_ext = serialization_path("test_ext_roundtrip.step");
    MINI_CHECK(file_step::write_file_step_brep(rev, p_rev) && file_step::write_file_step_brep(ext, p_ext));
    const std::vector<BRep> r_rev = file_step::read_file_step_breps(p_rev, 1e-7), r_ext = file_step::read_file_step_breps(p_ext, 1e-7);
    MINI_CHECK(r_rev.size() == 1 && r_rev[0].is_valid() && r_rev[0].is_solid() && std::abs(r_rev[0].volume_exact() - rev.volume_exact()) < 1e-6);
    MINI_CHECK(r_ext.size() == 1 && r_ext[0].is_valid() && r_ext[0].is_solid() && std::abs(r_ext[0].volume_exact() - ext.volume_exact()) < 1e-6);
    const auto has_kind = [](const BRep& b, Surface::Kind k) {
        return std::any_of(b.m_surfaces.begin(), b.m_surfaces.end(), [&](const Surface& s) { return s.kind() == k; });
    };
    MINI_CHECK(has_kind(r_rev[0], Surface::Kind::Revolution) && has_kind(r_ext[0], Surface::Kind::Extrusion));

    // Reversed swept faces (such as a subtracted elliptic extrusion hole) emit forward (.T.) face bounds with reversed head-to-tail edge loops.
    BRep block = BRep::create_box(30.0, 20.0, 4.0);
    block.transform(Xform::translation(-15.0, -10.0, 0.0));
    const BRep tool = brep_sweep::extrude(brep_sweep::face({Curve::ellipse(Point(0, 0, -1), Vector(1, 0, 0), Vector(0, 1, 0), 6.0, 3.0)}), Vector(0, 0, 6));
    const BRep drilled = bop::apply(block, tool, bop::Operation::Difference, 1e-7);
    const std::string p_hole = serialization_path("test_rev_bound_ext_hole.step");
    MINI_CHECK(file_step::write_file_step_brep(drilled, p_hole));
    std::ifstream in(p_hole);
    const std::string written((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    MINI_CHECK(written.find("FACE_OUTER_BOUND(") != std::string::npos && written.find(",.F.);\n") != std::string::npos);
    MINI_CHECK(written.find("FACE_OUTER_BOUND('',#") != std::string::npos);
    for (size_t pos = 0; (pos = written.find("FACE_OUTER_BOUND(", pos)) != std::string::npos; pos += 17)
        MINI_CHECK(written.substr(pos, written.find(';', pos) - pos).find(",.T.)") != std::string::npos);
    for (size_t pos = 0; (pos = written.find("FACE_BOUND(", pos)) != std::string::npos; pos += 11)
        MINI_CHECK(written.substr(pos, written.find(';', pos) - pos).find(",.T.)") != std::string::npos);
    const std::vector<BRep> r_hole = file_step::read_file_step_breps(p_hole, 1e-7);
    MINI_CHECK(r_hole.size() == 1 && r_hole[0].is_valid() && r_hole[0].is_solid() && std::abs(r_hole[0].volume_exact() - drilled.volume_exact()) < 1e-6);
}
}
