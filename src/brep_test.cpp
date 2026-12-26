#include <iostream>
#include "bop.h"
#include "brep_assemble.h"
#include "mini_test.h"
#include "brep.h"
#include "brep.pb.h"
#include "brep_check.h"
#include "brep_sweep.h"
#include "file_step.h"
#include "nurbssurface.h"
#include "nurbscurve.h"
#include "polyline.h"
#include "point.h"
#include "vector.h"
#include "xform.h"
#include "mesh.h"
#include "color.h"
#include "primitives.h"
#include "remesh_nurbssurface_grid.h"
#include "tolerance.h"

#include <cmath>
#include <array>
#include <map>
#include <limits>
#include <algorithm>
#include <filesystem>
#include <fstream>

using namespace laika_cpp::mini_test;

namespace laika_cpp {

/// Save the tested BRep and its rendering mesh.
static void save_brep_geometry(const std::string& name, const BRep& brep) {
    const std::filesystem::path folder = std::filesystem::path("build") / "geometry-tests";
    std::filesystem::create_directories(folder);
    brep.file_json_dump((folder / (name + ".brep.json")).string());
    const Mesh mesh = brep.mesh();
    mesh.file_json_dump((folder / (name + ".mesh.json")).string());
}

/// Whether every edge with a 3D curve is used by two faces in opposite directions.
static bool edges_manifold(const BRep& b) {
    for (int ei = 0; ei < b.edge_count(); ++ei) {
        if (b.m_edges[ei].degenerated)
            continue;

        const std::vector<BRepRef> uses = b.edge_faces(ei);

        if (uses.size() != 2)
            return false;

        if (uses[0].orientation == uses[1].orientation)
            return false;
    }

    return true;
}

/// The coordinates of a point as a key, without negative zeros.
static std::array<double, 3> point_key(const Point& p) {
    return {p[0] + 0.0, p[1] + 0.0, p[2] + 0.0};
}

/// Forward or reversed.
static BRepOrientation orientation_of(bool forward) {
    if (forward)
        return BRepOrientation::Forward;

    return BRepOrientation::Reversed;
}

/// Sorted positions of the mesh vertices on the v = 0 side.
static std::vector<std::array<double, 3>> boundary_points(const Mesh& mesh) {
    std::vector<std::array<double, 3>> points;

    for (const std::pair<const size_t, VertexData>& entry : mesh.vertex)
        if (entry.second.attributes.at("v") == 0.0)
            points.push_back(point_key(entry.second.position()));

    std::sort(points.begin(), points.end());

    return points;
}

/// Add a unit square face with straight edges and pcurves; the index of the face.
static int build_quad_face(BRep& b) {
    NurbsSurface srf(
        3,
        false,
        2,
        2,
        2,
        2
    );
    srf.set_cv(0, 0, Point(0, 0, 0));
    srf.set_cv(1, 0, Point(1, 0, 0));
    srf.set_cv(0, 1, Point(0, 1, 0));
    srf.set_cv(1, 1, Point(1, 1, 0));
    const int si = b.add_surface(srf);
    const Point corners[4] = {
        Point(0, 0, 0),
        Point(1, 0, 0),
        Point(1, 1, 0),
        Point(0, 1, 0),
    };

    for (int i = 0; i < 4; ++i)
        b.add_vertex(corners[i]);

    std::vector<BRepRef> refs;

    for (int i = 0; i < 4; ++i) {
        const int j = (i + 1) % 4;
        const int ci = b.add_curve_3d(NurbsCurve::create(false, 1, {corners[i], corners[j]}));
        const int ei = b.add_edge(ci, i, j);
        const int c2 = b.add_curve_2d(NurbsCurve::create(false, 1, {corners[i], corners[j]}));
        b.add_pcurve(ei, si, c2);
        refs.push_back({ei, BRepOrientation::Forward});
    }

    const int wi = b.add_wire(refs);

    return b.add_face(si, {{wi, BRepOrientation::Forward}});
}

/// Quarter arc of the given radius in the xz plane at y, from (r, y, 0) to (0, y, r).
static NurbsCurve quarter_arc(double radius, double y) {
    const double c = radius * std::sqrt(0.5);

    return Primitives::arc(Point(radius, y, 0.0), Point(c, y, c), Point(0.0, y, radius));
}

/// 1 when face i is reversed beside face j in a shell, 0 when not, -1 without a shared edge.
static int shell_orientation(
    const BRep& b,
    int fi,
    int fj,
    BRepOrientation oj
) {
    for (const BRepRef& er : b.wire_edges(b.m_faces[fi].wires[0]))
        for (const BRepRef& es : b.wire_edges(b.m_faces[fj].wires[0])) {
            if (er.index != es.index)
                continue;

            const bool direction_j = (es.orientation == BRepOrientation::Forward) !=
                (oj == BRepOrientation::Reversed);
            const bool reversed_i = (er.orientation == BRepOrientation::Forward) == direction_j;

            if (reversed_i)
                return 1;

            return 0;
        }

    return -1;
}

/// Add the vertices, arcs and rulings of six patches; the edges by their vertices.
static std::map<std::pair<int, int>, int> six_patch_edges(
    BRep& b,
    const std::array<NurbsCurve, 4>& arcs
) {
    std::map<std::pair<int, int>, int> edges;

    for (int k = 0; k < 4; ++k) {
        b.add_vertex(arcs[k].point_at(arcs[k].domain_start()));
        b.add_vertex(arcs[k].point_at(arcs[k].domain_end()));
        edges[{2 * k, 2 * k + 1}] = b.add_edge(b.add_curve_3d(arcs[k]), 2 * k, 2 * k + 1);
    }

    const std::array<std::pair<int, int>, 4> rulings = {{{0, 2}, {4, 6}, {0, 4}, {2, 6}}};

    for (int end = 0; end < 2; ++end)
        for (const std::pair<int, int>& ruling : rulings) {
            const int start = ruling.first + end;
            const int stop = ruling.second + end;
            const std::vector<Point> ends = {b.m_vertices[start].point, b.m_vertices[stop].point};
            edges[{start, stop}] = b.add_edge(
                b.add_curve_3d(NurbsCurve::create(false, 1, ends)),
                start,
                stop
            );
        }

    return edges;
}

/// Add the faces of six patches, each with the outline of its unit square.
static void six_patch_faces(
    BRep& b,
    const std::array<NurbsSurface, 6>& patches,
    const std::map<std::pair<int, int>, int>& edges
) {
    const std::array<std::array<int, 4>, 6> corners = {{
        {0, 1, 3, 2},
        {4, 5, 7, 6},
        {0, 1, 5, 4},
        {2, 3, 7, 6},
        {0, 2, 6, 4},
        {1, 3, 7, 5},
    }};
    const std::array<Point, 4> uv = {
        Point(0.0, 0.0, 0.0),
        Point(1.0, 0.0, 0.0),
        Point(1.0, 1.0, 0.0),
        Point(0.0, 1.0, 0.0),
    };

    for (int i = 0; i < 6; ++i) {
        const int si = b.add_surface(patches[i]);
        std::vector<BRepRef> wire;

        for (int k = 0; k < 4; ++k) {
            const int next = (k + 1) % 4;
            const int a = std::min(corners[i][k], corners[i][next]);
            const int z = std::max(corners[i][k], corners[i][next]);
            const int edge = edges.at({a, z});
            const bool forward = b.m_edges[edge].start_vertex == corners[i][k];
            std::vector<Point> pcurve;

            if (forward)
                pcurve = std::vector<Point>{uv[k], uv[next]};
            else
                pcurve = std::vector<Point>{uv[next], uv[k]};

            b.add_pcurve(edge, si, b.add_curve_2d(NurbsCurve::create(false, 1, pcurve)));
            wire.push_back({edge, orientation_of(forward)});
        }

        b.add_face(si, {{b.add_wire(wire), BRepOrientation::Forward}});
    }
}

/// The six faces turned outwards: the outer by its distance from the inner, the rest beside it.
static std::vector<BRepRef> six_patch_shell(
    const BRep& b,
    const std::array<NurbsSurface, 6>& patches
) {
    const Vector away = patches[0].point_at(0.5, 0.5) - patches[1].point_at(0.5, 0.5);
    std::array<int, 6> oriented = {0, -1, -1, -1, -1, -1};

    if (patches[0].normal_at(0.5, 0.5).dot(away) <= 0.0)
        oriented[0] = 1;

    for (int pass = 0; pass < 6; ++pass)
        for (int i = 1; i < 6; ++i)
            for (int j = 0; j < 6 && oriented[i] < 0; ++j)
                if (oriented[j] >= 0)
                    oriented[i] = shell_orientation(
                        b,
                        i,
                        j,
                        orientation_of(oriented[j] != 1)
                    );

    std::vector<BRepRef> shell;

    for (int i = 0; i < 6; ++i)
        shell.push_back({i, orientation_of(oriented[i] != 1)});

    return shell;
}

/// Solid of six ruled patches between four arcs: outer a, outer b, inner a, inner b.
static BRep build_six_patch(const std::array<NurbsCurve, 4>& arcs) {
    BRep b;
    const std::map<std::pair<int, int>, int> edges = six_patch_edges(b, arcs);
    const std::array<NurbsSurface, 6> patches = {
        Primitives::create_ruled(arcs[0], arcs[1]),
        Primitives::create_ruled(arcs[2], arcs[3]),
        Primitives::create_ruled(arcs[0], arcs[2]),
        Primitives::create_ruled(arcs[1], arcs[3]),
        Primitives::create_ruled(
            b.m_curves_3d[edges.at({0, 2})].nurbs(),
            b.m_curves_3d[edges.at({4, 6})].nurbs()
        ),
        Primitives::create_ruled(
            b.m_curves_3d[edges.at({1, 3})].nurbs(),
            b.m_curves_3d[edges.at({5, 7})].nurbs()
        ),
    };
    six_patch_faces(b, patches, edges);
    const std::vector<BRepRef> shell = six_patch_shell(b, patches);
    b.add_solid({{b.add_shell(shell), BRepOrientation::Forward}});

    return b;
}

/// A quarter ring between the radii ro and ri, from y = 0 to y = width.
static BRep build_ring_sector(double ro, double ri, double width) {
    const NurbsCurve outer = quarter_arc(ro, 0.0);
    const NurbsCurve inner = quarter_arc(ri, 0.0);

    return build_six_patch({outer, quarter_arc(ro, width), inner, quarter_arc(ri, width)});
}

MINI_TEST("BRep", "Shared Grid Boundary") {
    // using laika_cpp::BRep;
    // using laika_cpp::BRepOrientation;
    // using laika_cpp::BRepRef;
    // using laika_cpp::NurbsSurface;
    // using laika_cpp::NurbsCurve;
    // using laika_cpp::Point;
    // using laika_cpp::RemeshNurbsSurfaceGrid;
    // using laika_cpp::Tolerance::PI;
    // using laika_cpp::Mesh;
    // using laika_cpp::Vector;

    BRep b;
    std::vector<NurbsSurface> surfaces;

    for (int face = 0; face < 2; ++face) {
        std::vector<Point> points;
        double side = -1.0;

        if (face == 0)
            side = 1.0;

        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 2; ++j) {
                double z;

                if (i != 1)
                    z = 0.0;
                else if (j == 0 || face == 0)
                    z = 0.5;
                else
                    z = 4.0;

                points.push_back(Point(i * 0.5, j * side, z));
            }

        const NurbsSurface surface = NurbsSurface::create(
            false,
            false,
            2,
            1,
            3,
            2,
            points
        );
        const int si = b.add_surface(surface);
        const std::array<double, 2> corners[4] = {{0, 0}, {1, 0}, {1, 1}, {0, 1}};
        std::vector<int> vertices;

        for (int side = 0; side < 4; ++side)
            vertices.push_back(b.add_vertex(surface.point_at(corners[side][0], corners[side][1])));

        std::vector<BRepRef> edges;

        for (int side = 0; side < 4; ++side) {
            const std::array<double, 2> a = corners[side];
            const std::array<double, 2> z = corners[(side + 1) % 4];
            int edge = 0;

            if (side != 0 || face != 1) {
                int dir;

                if (a[0] != z[0])
                    dir = 0;
                else
                    dir = 1;

                NurbsCurve curve = surface.iso_curve(dir, a[1 - dir]);

                if (a[dir] > z[dir])
                    curve.reverse();

                edge = b.add_edge(b.add_curve_3d(curve), vertices[side], vertices[(side + 1) % 4]);
            }

            const NurbsCurve pc = NurbsCurve::create(
                false,
                1,
                {Point(a[0], a[1], 0), Point(z[0], z[1], 0)}
            );
            b.add_pcurve(edge, si, b.add_curve_2d(pc));
            edges.push_back({edge, BRepOrientation::Forward});
        }

        b.add_face(si, {{b.add_wire(edges), BRepOrientation::Forward}}, 1e-8);
        surfaces.push_back(surface);
    }

    std::vector<Mesh> original;

    for (const NurbsSurface& s : surfaces)
        original.push_back(
            RemeshNurbsSurfaceGrid::from_u_v_q(
                s,
                0,
                0,
                20.0,
                0.005
            )
        );

    MINI_CHECK(boundary_points(original[0]).size() == 7);
    MINI_CHECK(boundary_points(original[1]).size() == 11);

    std::vector<Mesh> meshes = b.face_meshes_q(true, 20.0, 0.005);
    std::vector<std::array<double, 3>> first = boundary_points(meshes[0]);
    const std::vector<std::array<double, 3>> second = boundary_points(meshes[1]);

    MINI_CHECK(first == second);
    MINI_CHECK(first.size() >= 7);
    MINI_CHECK(meshes[0].face.size() == 2 * (first.size() - 1));
    MINI_CHECK(meshes[1].face.size() == meshes[0].face.size());

    double maximum = 0.0;

    for (size_t i = 0; i + 1 < first.size(); ++i) {
        const std::array<double, 3> a = first[i];
        const std::array<double, 3> z = first[i + 1];
        const Point actual = surfaces[0].point_at((a[0] + z[0]) * 0.5, 0.0);
        double sag = 0.0;

        for (int d = 0; d < 3; ++d)
            sag += std::pow(actual[d] - (a[d] + z[d]) * 0.5, 2);

        maximum = std::max(maximum, std::sqrt(sag));
    }

    MINI_CHECK(maximum <= 0.005 * 1.5);

    meshes = b.face_meshes_q(true, 5.0, 0.001);
    first = boundary_points(meshes[0]);

    MINI_CHECK(first == boundary_points(meshes[1]));
    MINI_CHECK(meshes[0].face.size() == 2 * (first.size() - 1));

    const double cosine = std::cos(5.0 * Tolerance::PI / 180.0);

    for (size_t i = 0; i + 1 < first.size(); ++i) {
        const Vector a = surfaces[0].normal_at(first[i][0], 0.0);
        const Vector z = surfaces[0].normal_at(first[i + 1][0], 0.0);

        MINI_CHECK(a.dot(z) >= cosine - 64.0 * std::numeric_limits<double>::epsilon());
    }
}

MINI_TEST("BRep", "Constructor") {
    // using laika_cpp::BRep;

    BRep b;

    const std::string sstr = b.str();
    const std::string srepr = b.repr();

    BRep bcopy = b;

    MINI_CHECK(!b.is_valid());
    MINI_CHECK(b.face_count() == 0);
    MINI_CHECK(b.name == "my_brep");
    MINI_CHECK(!b.guid().empty());
    MINI_CHECK(sstr.find("BRep") != std::string::npos);
    MINI_CHECK(srepr.find("name=my_brep") != std::string::npos);
    MINI_CHECK(bcopy.guid() != b.guid());
    MINI_CHECK(bcopy == b);
    MINI_CHECK(!(bcopy != b));
}

MINI_TEST("BRep", "Create Box") {
    // using laika_cpp::BRep;

    const BRep box = BRep::create_box(2.0, 3.0, 4.0);

    MINI_CHECK(box.is_valid());
    MINI_CHECK(box.face_count() == 6);
    MINI_CHECK(box.edge_count() == 12);
    MINI_CHECK(box.vertex_count() == 8);
    MINI_CHECK(box.is_solid());
    MINI_CHECK(box.name == "box");
}

MINI_TEST("BRep", "Accessors") {
    // using laika_cpp::BRep;
    // using laika_cpp::Point;

    const BRep box = BRep::create_box(2.0, 3.0, 4.0);

    const int vc = box.vertex_count();
    const int ec = box.edge_count();
    const int wc = box.wire_count();
    const int fc = box.face_count();
    const int sc = box.shell_count();
    const int oc = box.solid_count();
    const std::vector<Point> pts = box.vertex_points();

    MINI_CHECK(vc == 8);
    MINI_CHECK(ec == 12);
    MINI_CHECK(wc == 6);
    MINI_CHECK(fc == 6);
    MINI_CHECK(sc == 1);
    MINI_CHECK(oc == 1);
    MINI_CHECK(pts.size() == 8);
    MINI_CHECK(std::abs(pts[0][0] + 1.0) < 1e-9);
    MINI_CHECK(box.m_surfaces.size() == 6);
    MINI_CHECK(box.m_curves_3d.size() == 12);
    MINI_CHECK(box.m_curves_2d.size() == 24);
}

MINI_TEST("BRep", "Add Face") {
    // using laika_cpp::BRep;
    // using laika_cpp::BRepOrientation;
    // using laika_cpp::BRepRef;
    // using laika_cpp::NurbsSurface;
    // using laika_cpp::NurbsCurve;
    // using laika_cpp::Point;
    // using laika_cpp::Mesh;

    BRep b;
    NurbsSurface srf(
        3,
        false,
        2,
        2,
        2,
        2
    );
    srf.set_cv(0, 0, Point(0, 0, 0));
    srf.set_cv(1, 0, Point(1, 0, 0));
    srf.set_cv(0, 1, Point(0, 1, 0));
    srf.set_cv(1, 1, Point(1, 1, 0));
    const int si = b.add_surface(srf);

    const Point corners[4] = {
        Point(0, 0, 0),
        Point(1, 0, 0),
        Point(1, 1, 0),
        Point(0, 1, 0),
    };
    std::vector<BRepRef> refs;

    for (int i = 0; i < 4; ++i)
        b.add_vertex(corners[i]);

    for (int i = 0; i < 4; ++i) {
        const int j = (i + 1) % 4;
        const int ci = b.add_curve_3d(NurbsCurve::create(false, 1, {corners[i], corners[j]}));
        const int ei = b.add_edge(ci, i, j);
        const int c2 = b.add_curve_2d(NurbsCurve::create(false, 1, {corners[i], corners[j]}));
        b.add_pcurve(ei, si, c2);
        refs.push_back({ei, BRepOrientation::Forward});
    }

    const int wi = b.add_wire(refs);
    const int fi = b.add_face(si, {{wi, BRepOrientation::Forward}});
    const Mesh m = b.mesh();

    MINI_CHECK(b.is_valid());
    MINI_CHECK(fi == 0);
    MINI_CHECK(b.face_count() == 1);
    MINI_CHECK(b.wire_count() == 1);
    MINI_CHECK(b.edge_count() == 4);
    MINI_CHECK(b.vertex_count() == 4);
    MINI_CHECK(b.m_edges[0].pcurves.size() == 1);
    MINI_CHECK(b.pcurve_index(0, 0, BRepOrientation::Forward) == 0);
    MINI_CHECK(!b.is_solid());
    MINI_CHECK(!m.is_empty());
}

MINI_TEST("BRep", "Mesh") {
    // using laika_cpp::BRep;
    // using laika_cpp::Mesh;

    const BRep box = BRep::create_box(2.0, 3.0, 4.0);
    const Mesh m = box.mesh();
    const std::vector<Mesh> fm = box.face_meshes();

    MINI_CHECK(!m.is_empty());
    MINI_CHECK(m.number_of_vertices() > 0);
    MINI_CHECK(m.number_of_faces() > 0);
    MINI_CHECK(fm.size() == 6);
    MINI_CHECK(!fm[0].is_empty());
}

MINI_TEST("BRep", "Mesh Cache Fresh") {
    // using laika_cpp::BRep;
    // using laika_cpp::Mesh;

    const BRep cylinder = BRep::create_cylinder(1.0, 2.0);
    const BRep fresh = BRep::create_cylinder(1.0, 2.0);
    const bool before = cylinder.has_mesh();
    const std::string guid = cylinder.mesh().guid();
    const Mesh& cached = cylinder.mesh();
    const Mesh& rebuilt = fresh.mesh();

    MINI_CHECK(!before);
    MINI_CHECK(cylinder.has_mesh());
    MINI_CHECK(cached.guid() == guid);
    MINI_CHECK(cached.number_of_vertices() == rebuilt.number_of_vertices());
    MINI_CHECK(cached.number_of_faces() == rebuilt.number_of_faces());
    MINI_CHECK(std::abs(cached.area() - rebuilt.area()) < 1e-12);
    MINI_CHECK(std::abs(cached.volume() - rebuilt.volume()) < 1e-12);
}

MINI_TEST("BRep", "Mesh Cache Reuse") {
    // using laika_cpp::BRep;

    const BRep brep = BRep::create_box(2.0, 3.0, 4.0);
    const BRep other = BRep::create_box(2.0, 3.0, 4.0);
    const std::string first = brep.mesh().guid();
    const std::string second = brep.mesh().guid();
    const std::string third = other.mesh().guid();

    MINI_CHECK(brep.has_mesh());
    MINI_CHECK(first == second);
    MINI_CHECK(first != third);
}

MINI_TEST("BRep", "Mesh Cache Mutation") {
    // using laika_cpp::BRep;

    BRep brep = BRep::create_box(2.0, 3.0, 4.0);
    const std::string first = brep.mesh().guid();
    brep.add_vertex({5.0, 5.0, 5.0});
    const bool added = brep.has_mesh();
    const std::string second = brep.mesh().guid();
    brep.m_vertices[0].tolerance = 0.5;
    const bool written = brep.has_mesh();
    const std::string third = brep.mesh().guid();

    MINI_CHECK(!added);
    MINI_CHECK(!written);
    MINI_CHECK(first != second);
    MINI_CHECK(second != third);
    MINI_CHECK(brep.has_mesh());
}

MINI_TEST("BRep", "Mesh Cache Transform") {
    // using laika_cpp::BRep;
    // using laika_cpp::Point;
    // using laika_cpp::Xform;

    BRep brep = BRep::create_box(2.0, 3.0, 4.0);
    const std::string first = brep.mesh().guid();
    brep.transform(Xform::translation(10.0, 0.0, 0.0));
    const bool moved = brep.has_mesh();
    const std::string second = brep.mesh().guid();
    const Point centroid = brep.mesh().centroid();

    MINI_CHECK(!moved);
    MINI_CHECK(first != second);
    MINI_CHECK(std::abs(centroid[0] - 10.0) < 1e-9);
    MINI_CHECK(std::abs(centroid[1]) < 1e-9);
    MINI_CHECK(std::abs(centroid[2]) < 1e-9);
}

MINI_TEST("BRep", "Mesh Cache Serialization") {
    // using laika_cpp::BRep;

    const BRep brep = BRep::create_box(2.0, 3.0, 4.0);
    const std::string json_before = brep.file_json_dumps();
    const std::string proto_before = brep.pb_dumps();
    const std::string guid = brep.mesh().guid();
    const BRep loaded_proto = BRep::pb_loads(brep.pb_dumps());
    const BRep loaded_json = BRep::file_json_loads(brep.file_json_dumps());

    MINI_CHECK(brep.has_mesh());
    MINI_CHECK(brep.file_json_dumps() == json_before);
    MINI_CHECK(brep.pb_dumps() == proto_before);
    MINI_CHECK(!loaded_proto.has_mesh());
    MINI_CHECK(!loaded_json.has_mesh());
    MINI_CHECK(loaded_proto.mesh().guid() != guid);
    MINI_CHECK(loaded_json.mesh().guid() != guid);
}

MINI_TEST("BRep", "Mesh Cache Copy") {
    // using laika_cpp::BRep;
    // using laika_cpp::Xform;

    const BRep brep = BRep::create_box(2.0, 3.0, 4.0);
    const std::string guid = brep.mesh().guid();
    BRep copy = brep;
    const bool carried = copy.has_mesh();
    copy.transform(Xform::translation(1.0, 0.0, 0.0));

    MINI_CHECK(carried);
    MINI_CHECK(!copy.has_mesh());
    MINI_CHECK(brep.has_mesh());
    MINI_CHECK(brep.mesh().guid() == guid);
}

MINI_TEST("BRep", "Face Meshes Direct Write") {
    // using laika_cpp::BRep;
    // using laika_cpp::NurbsSurface;
    // using laika_cpp::Point;

    BRep sphere = BRep::create_sphere(1.0);
    BRep fresh = BRep::create_sphere(1.0);
    const Point before = sphere.face_meshes()[0].centroid();

    {
        NurbsEdit<Surface> surface = edit(sphere.m_surfaces[0]);
        NurbsEdit<Surface> reference = edit(fresh.m_surfaces[0]);
        const size_t stride = surface->cv_size();

        for (size_t k = 0; k < surface->m_cv.size(); k += stride) {
            surface->m_cv[k] *= 2.0;
            reference->m_cv[k] *= 2.0;
        }
    }

    const Point after = sphere.face_meshes()[0].centroid();
    const Point expected = fresh.face_meshes()[0].centroid();

    MINI_CHECK(std::abs(after[0] - before[0]) > 1e-3);
    MINI_CHECK(std::abs(after[0] - expected[0]) < 1e-12);
    MINI_CHECK(std::abs(after[1] - expected[1]) < 1e-12);
    MINI_CHECK(std::abs(after[2] - expected[2]) < 1e-12);
}

/// The parameters of a face are its surface's own: on a box, lengths from a corner.
MINI_TEST("BRep", "Point At") {
    // using laika_cpp::BRep;
    // using laika_cpp::Point;
    // using laika_cpp::Vector;

    const BRep box = BRep::create_box(2.0, 3.0, 4.0);
    const Surface& bottom = box.m_surfaces[box.m_faces[0].surface_index];
    const Point pt = box.point_at(0, 0.5 * bottom.domain(0).second, 0.5 * bottom.domain(1).second);
    const Vector n = box.normal_at(0, 0.5, 0.5);
    const Vector n_top = box.normal_at(1, 0.5, 0.5);

    MINI_CHECK(std::abs(pt[2] + 2.0) < 1e-9);
    MINI_CHECK(std::abs(pt[0]) < 1e-9);
    MINI_CHECK(std::abs(pt[1]) < 1e-9);
    MINI_CHECK(n[2] < -0.99);
    MINI_CHECK(n_top[2] > 0.99);
}

MINI_TEST("BRep", "Is Solid") {
    // using laika_cpp::BRep;
    // using laika_cpp::Point;
    // using laika_cpp::Polyline;

    const BRep box = BRep::create_box(2.0, 3.0, 4.0);
    const BRep cyl = BRep::create_cylinder(1.0, 2.0);
    const BRep sph = BRep::create_sphere(1.0);
    const BRep cone = BRep::create_cone(1.0, 2.0);
    const BRep pyr = BRep::create_pyramid(2.0, 1.0);
    const BRep tor = BRep::create_torus(2.0, 0.5);
    const BRep blk = BRep::create_block_with_hole(
        4.0,
        4.0,
        2.0,
        1.0
    );

    const Polyline quad(
        std::vector<Point>{
            Point(0, 0, 0),
            Point(1, 0, 0),
            Point(1, 1, 0),
            Point(0, 1, 0),
            Point(0, 0, 0),
        }
    );
    const BRep sheet = BRep::from_polylines({quad});

    MINI_CHECK(box.is_solid());
    MINI_CHECK(edges_manifold(box));
    MINI_CHECK(cyl.is_solid());
    MINI_CHECK(edges_manifold(cyl));
    MINI_CHECK(sph.is_solid());
    MINI_CHECK(edges_manifold(sph));
    MINI_CHECK(cone.is_solid());
    MINI_CHECK(edges_manifold(cone));
    MINI_CHECK(pyr.is_solid());
    MINI_CHECK(edges_manifold(pyr));
    MINI_CHECK(tor.is_solid());
    MINI_CHECK(edges_manifold(tor));
    MINI_CHECK(blk.is_solid());
    MINI_CHECK(edges_manifold(blk));
    MINI_CHECK(!sheet.is_solid());
    MINI_CHECK(sheet.solid_count() == 0);
}

MINI_TEST("BRep", "Is Closed") {
    // using laika_cpp::BRep;

    const BRep box = BRep::create_box(2.0, 3.0, 4.0);
    BRep open = box;
    open.m_shells[0].faces.pop_back();

    MINI_CHECK(box.is_closed(0));
    MINI_CHECK(!box.is_closed(1));
    MINI_CHECK(!open.is_closed(0));
    MINI_CHECK(!open.is_solid());
}

MINI_TEST("BRep", "Invalid Topology") {
    const BRep box = BRep::create_box(2.0, 3.0, 4.0);
    BRep empty = box;
    empty.m_solids[0].shells.clear();

    MINI_CHECK(!empty.is_valid());
    MINI_CHECK(!empty.is_solid());

    BRep broken = box;
    broken.m_shells[0].faces[0].index = broken.face_count();

    MINI_CHECK(!broken.is_valid());
    MINI_CHECK(!broken.is_closed(0));
    MINI_CHECK(!broken.is_solid());

    broken = box;
    broken.m_faces[0].wires[0].index = broken.wire_count();

    MINI_CHECK(!broken.is_closed(0));

    broken = box;
    broken.m_wires[0].edges[0].index = broken.edge_count();

    MINI_CHECK(!broken.is_closed(0));

    broken = box;
    broken.m_edges[0].degenerated = true;

    MINI_CHECK(!broken.is_valid());

    broken = box;
    broken.m_vertices[0].point[0] = std::numeric_limits<double>::quiet_NaN();

    MINI_CHECK(!broken.is_valid());

    broken = box;
    broken.m_edges[0].tolerance = -1.0;

    MINI_CHECK(!broken.is_valid());

    broken = box;
    edit(broken.m_curves_3d[0])->m_nurbsknot[0] = std::numeric_limits<double>::quiet_NaN();

    MINI_CHECK(!broken.is_valid());

    broken = box;
    edit(broken.m_surfaces[0])->m_cv[0] = std::numeric_limits<double>::infinity();

    MINI_CHECK(!broken.is_valid());

    broken = box;

    {
        NurbsEdit<Surface> surface = edit(broken.m_surfaces[0]);

        for (double& knot : surface->m_nurbsknot[0])
            knot = 0.0;
    }

    MINI_CHECK(!broken.is_valid());
}

MINI_TEST("BRep", "Disconnected Boundary Wire") {
    BRep box = BRep::create_box(2.0, 3.0, 4.0);
    std::swap(box.m_wires[0].edges[0], box.m_wires[0].edges[1]);

    MINI_CHECK(!box.is_valid());
    MINI_CHECK(!box.is_solid());
}

MINI_TEST("BRep", "Inconsistent Shell Orientation") {
    BRep box = BRep::create_box(2.0, 3.0, 4.0);
    box.m_shells[0].faces[0].orientation = BRepOrientation::Reversed;

    MINI_CHECK(box.is_closed(0));
    MINI_CHECK(!box.is_solid());
}

MINI_TEST("BRep", "Shell Boundary Orientations") {
    BRep box = BRep::create_box(2.0, 3.0, 4.0);
    box.m_shells[0].faces.push_back({0, BRepOrientation::Internal});

    MINI_CHECK(box.is_closed(0));

    box.m_shells[0].faces.back().orientation = BRepOrientation::External;

    MINI_CHECK(box.is_closed(0));

    for (BRepRef& face : box.m_shells[0].faces)
        face.orientation = BRepOrientation::Internal;

    MINI_CHECK(!box.is_closed(0));
}

MINI_TEST("BRep", "Reversed Solid Shell") {
    BRep box = BRep::create_box(2.0, 3.0, 4.0);
    const Vector normal = box.normal_at(0, 0.5, 0.5);
    box.m_solids[0].shells[0].orientation = BRepOrientation::Reversed;
    const Vector reversed = box.normal_at(0, 0.5, 0.5);

    MINI_CHECK(box.face_orientation(0) == BRepOrientation::Reversed);
    MINI_CHECK(normal.dot(reversed) < -0.99);
    MINI_CHECK(box.is_solid());
}

MINI_TEST("BRep", "Offset Convex Box") {
    const BRep box = BRep::create_box(2.0, 3.0, 4.0);
    const BRep outward = box.offset_convex(0.25);
    const BRep inward = box.offset_convex(-0.25);

    MINI_CHECK(outward.is_valid());
    MINI_CHECK(outward.is_solid());
    MINI_CHECK(edges_manifold(outward));
    MINI_CHECK(inward.is_valid());
    MINI_CHECK(inward.is_solid());
    MINI_CHECK(edges_manifold(inward));
    MINI_CHECK(std::abs(outward.volume() - 2.5 * 3.5 * 4.5) < 1e-8);
    MINI_CHECK(std::abs(inward.volume() - 1.5 * 2.5 * 3.5) < 1e-8);
    MINI_CHECK(box.offset_convex(-1.0).face_count() == 0);
    MINI_CHECK(box.offset_convex(-2.0).face_count() == 0);
    MINI_CHECK(box.offset_convex(0.0) == box);

    save_brep_geometry("offset_box_original", box);
    save_brep_geometry("offset_box_outward", outward);
    save_brep_geometry("offset_box_inward", inward);
}

MINI_TEST("BRep", "Offset Convex Platonic Solids") {
    const std::array<Mesh, 5> meshes = {
        Primitives::tetrahedron(),
        Primitives::cube(),
        Primitives::octahedron(),
        Mesh::create_dodecahedron(),
        Primitives::icosahedron()
    };
    const std::array<std::string, 5> names =
        {"tetrahedron", "cube", "octahedron", "dodecahedron", "icosahedron"};

    for (size_t i = 0; i < meshes.size(); ++i) {
        std::vector<Polyline> polygons;

        for (const std::pair<const size_t, std::vector<size_t>>& face : meshes[i].face)
            polygons.push_back(meshes[i].face_polygon(face.first).value());

        const BRep solid = BRep::from_polylines(polygons);
        const std::vector<Plane> planes = solid.face_planes();
        const double radius = planes[0].z_axis().dot(planes[0].origin() - Point());
        const double volume = solid.volume();
        const BRep outward = solid.offset_convex(radius * 0.2);
        const BRep inward = solid.offset_convex(-radius * 0.2);

        MINI_CHECK(solid.is_solid());
        MINI_CHECK(outward.is_solid());
        MINI_CHECK(edges_manifold(outward));
        MINI_CHECK(inward.is_solid());
        MINI_CHECK(edges_manifold(inward));
        MINI_CHECK(outward.face_count() == solid.face_count());
        MINI_CHECK(inward.face_count() == solid.face_count());
        MINI_CHECK(std::abs(outward.volume() / volume - 1.728) < 1e-8);
        MINI_CHECK(std::abs(inward.volume() / volume - 0.512) < 1e-8);
        MINI_CHECK(solid.offset_convex(-radius * 1.1).face_count() == 0);

        save_brep_geometry("offset_" + names[i] + "_original", solid);
        save_brep_geometry("offset_" + names[i] + "_outward", outward);
        save_brep_geometry("offset_" + names[i] + "_inward", inward);
    }
}

MINI_TEST("BRep", "Offset Convex Face Disappears") {
    const BRep box = BRep::create_box(2.0, 2.0, 2.0);
    const Plane bevel = Plane::from_point_normal({2.8 / 3.0, 2.8 / 3.0, 2.8 / 3.0}, {-1, -1, -1});
    const BRep clipped = box.cut_by_plane(bevel);
    const BRep offset = clipped.offset_convex(-0.5);

    MINI_CHECK(clipped.face_count() == 7);
    MINI_CHECK(offset.face_count() == 6);
    MINI_CHECK(offset.is_solid());
    MINI_CHECK(edges_manifold(offset));
    MINI_CHECK(std::abs(offset.volume() - 1.0) < 1e-8);

    save_brep_geometry("offset_bevel_original", clipped);
    save_brep_geometry("offset_bevel_inward", offset);
}

MINI_TEST("BRep", "Offset Convex Unsupported Surface") {
    bool rejected = false;

    try {
        BRep::create_sphere(1.0).offset_convex(0.1);
    } catch (const std::invalid_argument&) {
        rejected = true;
    }

    MINI_CHECK(rejected);
}

MINI_TEST("BRep", "Singular And Periodic Solid Boundaries") {
    const std::array<BRep, 5> solids = {
        BRep::create_sphere(1.0),
        BRep::create_cone(1.0, 2.0),
        BRep::create_torus(2.0, 0.25),
        BRep::create_block_with_hole(
            4.0,
            4.0,
            1.0,
            1.8
        ),
        build_ring_sector(2.0, 1.98, 0.3)
    };
    const std::array<std::string, 5> names =
        {"sphere_poles", "cone_apex", "torus_seams", "thin_bore_walls", "thin_rational_shell"};

    for (size_t i = 0; i < solids.size(); ++i) {
        const BRep& solid = solids[i];

        MINI_CHECK(solid.is_valid());
        MINI_CHECK(solid.is_solid());
        MINI_CHECK(edges_manifold(solid));
        MINI_CHECK(solid.volume() > 0.0);

        const BRep restored = BRep::pb_loads(solid.pb_dumps());

        MINI_CHECK(restored.is_valid());
        MINI_CHECK(restored.is_solid());
        MINI_CHECK(std::abs(restored.volume() - solid.volume()) < 1e-9);

        save_brep_geometry(names[i], solid);
    }
}

MINI_TEST("BRep", "Rhino Freeform Chairs Import") {
    const std::filesystem::path source =
        std::filesystem::path(__FILE__).parent_path().parent_path();
    const std::vector<BRep> chairs = file_step::read_file_step_breps(
        (source / "tests/fixtures/solidbrep.stp").string()
    );

    MINI_CHECK(chairs.size() == 2);

    for (size_t i = 0; i < chairs.size(); ++i) {
        const BRep& chair = chairs[i];

        MINI_CHECK(chair.face_count() == 20);
        MINI_CHECK(chair.is_valid());
        MINI_CHECK(chair.is_solid());
        MINI_CHECK(edges_manifold(chair));

        int curved = 0;

        for (const NurbsSurface& surface : nurbs(chair.m_surfaces))
            if (surface.degree(0) > 1 && surface.degree(1) > 1 && !surface.is_planar())
                ++curved;

        MINI_CHECK(curved > 0);

        save_brep_geometry("rhino_chair_" + std::to_string(i), chair);
    }
}

MINI_TEST("BRep", "Boolean OCCT Box Configurations") {
    const std::filesystem::path source =
        std::filesystem::path(__FILE__).parent_path().parent_path();
    std::ifstream input(source / "tests/fixtures/occt_boolean_boxes.json");
    const nlohmann::json fixtures = nlohmann::json::parse(input);
    nlohmann::ordered_json report = nlohmann::ordered_json::array();

    MINI_CHECK(fixtures["cases"].size() == 38);

    for (const nlohmann::json& fixture : fixtures["cases"]) {
        std::array<BRep, 2> boxes;
        std::array<double, 2> volumes;

        for (int i = 0; i < 2; ++i) {
            const std::vector<double> values = fixture["boxes"][i].get<std::vector<double>>();
            boxes[i] = BRep::create_box(values[3], values[4], values[5])
                .transformed(
                    Xform::translation(
                        values[0] + values[3] / 2,
                        values[1] + values[4] / 2,
                        values[2] + values[5] / 2
                    )
                );
            volumes[i] = values[3] * values[4] * values[5];
        }

        const BRep& a = boxes[0];
        const BRep& b = boxes[1];
        const double overlap = fixture["intersection_volume"];
        const std::array<BRep, 5> results = {
            a.boolean_intersection(b),
            a.boolean_union(b),
            a.boolean_difference(b),
            b.boolean_difference(a),
            a.boolean_xor(b)
        };
        const std::array<double, 5> expected = {
            overlap,
            volumes[0] + volumes[1] - overlap,
            volumes[0] - overlap,
            volumes[1] - overlap,
            volumes[0] + volumes[1] - 2 * overlap
        };
        std::vector<double> measured;

        for (size_t i = 0; i < results.size(); ++i) {
            MINI_CHECK(results[i].face_count() == 0 || results[i].is_solid());

            measured.push_back(results[i].volume_exact());

            MINI_CHECK(std::abs(measured.back() - expected[i]) < std::max(1.0, expected[i]) * 1e-6);
        }

        const nlohmann::json& sources = fixture["sources"];
        report.push_back({{"sources", sources}, {"expected", expected}, {"volumes", measured}});
    }

    std::ofstream("build/geometry-tests/occt_boolean_boxes_report.json") << report.dump(2);
}

MINI_TEST("BRep", "Boolean Platonic Solids") {
    const std::array<Mesh, 5> meshes = {
        Primitives::tetrahedron(),
        Primitives::cube(),
        Primitives::octahedron(),
        Mesh::create_dodecahedron(),
        Primitives::icosahedron()
    };
    const std::array<std::string, 5> names =
        {"tetrahedron", "cube", "octahedron", "dodecahedron", "icosahedron"};

    for (size_t i = 0; i < meshes.size(); ++i) {
        std::vector<Polyline> polygons;

        for (const std::pair<const size_t, std::vector<size_t>>& face : meshes[i].face)
            polygons.push_back(meshes[i].face_polygon(face.first).value());

        const BRep a = BRep::from_polylines(polygons);
        const BRep b = a.transformed(Xform::rotation({1, 2, 3}, 23.0, true));
        const BRep common = a.boolean_intersection(b);
        const BRep united = a.boolean_union(b);
        const BRep cut = a.boolean_difference(b);
        const BRep exclusive = a.boolean_xor(b);
        const double volume = a.volume_exact();
        const double overlap = common.volume_exact();

        MINI_CHECK(common.is_solid());
        MINI_CHECK(united.is_solid());
        MINI_CHECK(cut.is_solid());
        MINI_CHECK(exclusive.is_solid());
        MINI_CHECK(overlap > 0);
        MINI_CHECK(overlap < volume);
        MINI_CHECK(std::abs(united.volume_exact() + overlap - 2 * volume) < volume * 1e-6);
        MINI_CHECK(std::abs(cut.volume_exact() + overlap - volume) < volume * 1e-6);
        MINI_CHECK(std::abs(exclusive.volume_exact() + 2 * overlap - 2 * volume) < volume * 1e-6);

        save_brep_geometry("boolean_platonic_" + names[i] + "_intersection", common);
        save_brep_geometry("boolean_platonic_" + names[i] + "_difference", cut);
    }
}

MINI_TEST("BRep", "Boolean Curved Seams And Poles") {
    const BRep sphere = BRep::create_sphere(1.0);
    const double sphere_volume = 4.0 * Tolerance::PI / 3.0;

    MINI_CHECK(std::abs(sphere.volume_exact() - sphere_volume) < 1e-6);

    for (double distance : {0.0, 1.0, 1.999, 2.0, 2.001}) {
        const BRep other = sphere.transformed(Xform::translation(distance, 0.0, 0.0));
        double overlap;

        if (distance < 2.0)
            overlap = Tolerance::PI * (4.0 + distance) * std::pow(2.0 - distance, 2) / 12.0;
        else
            overlap = 0.0;

        const BRep common = sphere.boolean_intersection(other);
        const BRep united = sphere.boolean_union(other);
        const BRep cut = sphere.boolean_difference(other);
        const BRep exclusive = sphere.boolean_xor(other);

        MINI_CHECK(distance >= 2.0 || common.is_solid());
        MINI_CHECK(std::abs(common.volume_exact() - overlap) < 1e-5);
        MINI_CHECK(std::abs(united.volume_exact() - 2.0 * sphere_volume + overlap) < 1e-5);
        MINI_CHECK(std::abs(cut.volume_exact() - sphere_volume + overlap) < 1e-5);
        MINI_CHECK(std::abs(exclusive.volume_exact() - 2.0 * sphere_volume + 2.0 * overlap) < 1e-5);

        if (distance == 1.0) {
            save_brep_geometry("boolean_spheres_intersection", common);
            save_brep_geometry("boolean_spheres_difference", cut);
            save_brep_geometry("boolean_spheres_xor", exclusive);
        }
    }

    const BRep torus = BRep::create_torus(2.0, 0.1);
    const BRep cutter = BRep::create_box(6.0, 6.0, 1.0)
        .transformed(Xform::translation(0.0, 0.0, 0.5));
    const BRep half = torus.boolean_intersection(cutter);
    const double expected = Tolerance::PI * Tolerance::PI * 2.0 * 0.1 * 0.1;

    MINI_CHECK(half.is_solid());
    MINI_CHECK(std::abs(half.volume_exact() - expected) < 1e-6);

    save_brep_geometry("boolean_torus_half", half);
}

/// OCCT's counts: the section is not cut where it crosses a knot line.
MINI_TEST("BRep", "Boolean Section Edges Whole") {
    const BRep cylinder = BRep::create_cylinder(0.4, 1.3);
    const BRep sphere = BRep::create_sphere(0.5).transformed(Xform::translation(-0.1, -0.3, 0.1));
    const BRep common = cylinder.boolean_intersection(sphere);
    const BRep united = cylinder.boolean_union(sphere);
    const BRep cut = cylinder.boolean_difference(sphere);
    const BRep cut_other = sphere.boolean_difference(cylinder);

    MINI_CHECK(common.is_solid());
    MINI_CHECK(common.face_count() == 3);
    MINI_CHECK(common.edge_count() == 6);
    MINI_CHECK(common.vertex_count() == 4);
    MINI_CHECK(united.is_solid());
    MINI_CHECK(united.face_count() == 4);
    MINI_CHECK(united.edge_count() == 9);
    MINI_CHECK(united.vertex_count() == 6);
    MINI_CHECK(cut.is_solid());
    MINI_CHECK(cut.face_count() == 4);
    MINI_CHECK(cut.edge_count() == 9);
    MINI_CHECK(cut.vertex_count() == 6);
    MINI_CHECK(cut_other.is_solid());
    MINI_CHECK(cut_other.face_count() == 3);
    MINI_CHECK(cut_other.edge_count() == 6);
    MINI_CHECK(cut_other.vertex_count() == 4);
    MINI_CHECK(
        std::abs(common.volume_exact() + cut.volume_exact() - cylinder.volume_exact()) < 1e-6
    );
    MINI_CHECK(std::abs(united.volume_exact() - cut.volume_exact() - sphere.volume_exact()) < 1e-6);
}

/// The common part of two solids; where a parameter does not match, the pair is printed.
static BRep observed_common(const BRep& a, const BRep& b, const std::string& stage) {
    try {
        return a.boolean_intersection(b);
    } catch (const brep_assemble::ParameterError& error) {
        std::string diagnostic;
        const curve_surface_intersection::ParameterMatch repeated =
            curve_surface_intersection::same_parameter(
                error.curve,
                error.pcurve,
                error.surface,
                error.tolerance,
                &diagnostic
            );
        const nlohmann::ordered_json witness = {
            {"stage", stage},
            {"failure", error.what()},
            {"tolerance", error.tolerance},
            {"match", static_cast<int>(error.match)},
            {"repeat_match", static_cast<int>(repeated)},
            {"diagnostic", diagnostic},
            {"world", error.curve.jsondump()},
            {"pcurve", error.pcurve.jsondump()},
            {"surface", error.surface.jsondump()}
        };
        std::cerr << "[public-scale-parameter-witness] " << witness.dump() << std::endl;
        throw;
    }
}

MINI_TEST("BRep", "Boolean Scale And Translation") {
    for (double scale : {0.001, 1.0, 1000.0}) {
        const BRep first = BRep::create_box(2 * scale, 2 * scale, 2 * scale);
        const BRep second = first.transformed(Xform::translation(scale, scale, scale));
        const BRep common = observed_common(first, second, "scale=" + std::to_string(scale));

        MINI_CHECK(common.is_solid());
        MINI_CHECK(std::abs(common.volume_exact() / (scale * scale * scale) - 1.0) < 1e-5);
    }

    const BRep first = BRep::create_box(2, 2, 2).transformed(Xform::translation(1e6, -1e6, 1e6));
    const BRep second = first.transformed(Xform::translation(1, 1, 1));
    const BRep common = observed_common(first, second, "translation=1000000,-1000000,1000000");

    MINI_CHECK(common.is_solid());
    MINI_CHECK(std::abs(common.volume_exact() - 1.0) < 1e-5);
}

MINI_TEST("BRep", "Boolean Solid Configurations") {
    const BRep box = BRep::create_box(2.0, 2.0, 2.0);
    const std::array<double, 5> translations = {0.0, 0.75, 2.0, 2.5, -0.75};

    for (double shift : translations) {
        const BRep other = box.transformed(Xform::translation(shift, 0.0, 0.0));
        const double common = std::max(0.0, 2.0 - std::abs(shift)) * 4.0;
        const BRep united = box.boolean_union(other);
        const BRep intersected = box.boolean_intersection(other);
        const BRep difference = box.boolean_difference(other);
        const BRep exclusive = box.boolean_xor(other);

        MINI_CHECK(std::abs(united.volume_exact() - (16.0 - common)) < 1e-6);
        MINI_CHECK(std::abs(intersected.volume_exact() - common) < 1e-6);
        MINI_CHECK(std::abs(difference.volume_exact() - (8.0 - common)) < 1e-6);
        MINI_CHECK(std::abs(exclusive.volume_exact() - (16.0 - 2.0 * common)) < 1e-6);

        for (const BRep* result : {&united, &intersected, &difference, &exclusive})
            MINI_CHECK(result->face_count() == 0 || (result->is_valid() && result->is_solid()));
    }

    const BRep inner = BRep::create_box(1.0, 1.0, 1.0);
    const BRep cavity = box.boolean_difference(inner);

    MINI_CHECK(cavity.solid_count() == 1);
    MINI_CHECK(cavity.shell_count() == 2);
    MINI_CHECK(std::abs(cavity.volume_exact() - 7.0) < 1e-6);

    save_brep_geometry("boolean_box_cavity", cavity);
}

MINI_TEST("BRep", "Rhino Freeform Chairs Booleans") {
    const std::filesystem::path source =
        std::filesystem::path(__FILE__).parent_path().parent_path();
    const std::vector<BRep> chairs = file_step::read_file_step_breps(
        (source / "tests/fixtures/solidbrep.stp").string()
    );

    MINI_CHECK(chairs.size() == 2);

    const BRep& a = chairs[0];
    const BRep& b = chairs[1];
    const double va = a.volume_exact();
    const double vb = b.volume_exact();
    const double tolerance = (va + vb) * 1e-6;
    const std::array<BRep, 5> results = {
        a.boolean_intersection(b),
        a.boolean_union(b),
        a.boolean_difference(b),
        b.boolean_difference(a),
        a.boolean_xor(b)
    };
    const std::array<std::string, 5> names =
        {"intersection", "union", "difference_ab", "difference_ba", "xor"};
    std::array<double, 5> volumes;
    nlohmann::ordered_json report = {
        {"input_volumes", {va, vb}},
        {"results", nlohmann::ordered_json::array()}
    };

    for (size_t i = 0; i < results.size(); ++i) {
        const BRep& result = results[i];

        MINI_CHECK(result.is_valid());
        MINI_CHECK(result.is_solid());

        int curved = 0;

        for (const NurbsSurface& surface : nurbs(result.m_surfaces))
            if (surface.degree(0) > 1 && surface.degree(1) > 1 && !surface.is_planar())
                ++curved;

        MINI_CHECK(curved > 0);

        double maximum_gap = 0.0;
        double maximum_tolerance = 0.0;

        for (const BRepEdge& edge : result.m_edges) {
            maximum_tolerance = std::max(maximum_tolerance, edge.tolerance);

            if (edge.degenerated)
                continue;

            const NurbsCurve& curve = result.m_curves_3d[edge.curve_3d_index].nurbs();

            for (const BRepCurveOnSurface& representation : edge.pcurves) {
                const NurbsSurface& surface = result.m_surfaces[representation.surface_index]
                    .nurbs();

                for (int index : {representation.curve_2d_index, representation.curve_2d_index_2}) {
                    if (index < 0)
                        continue;

                    const NurbsCurve& pcurve = result.m_curves_2d[index].nurbs();

                    for (int j = 0; j <= 32; ++j) {
                        const double fraction = j / 32.0;
                        const Point point = curve.point_at(
                            curve.domain_start() +
                                (curve.domain_end() - curve.domain_start()) * fraction
                        );
                        const Point uv = pcurve.point_at(
                            pcurve.domain_start() +
                                (pcurve.domain_end() - pcurve.domain_start()) * fraction
                        );
                        maximum_gap = std::max(
                            maximum_gap,
                            point.distance(surface.point_at(uv[0], uv[1]))
                        );
                    }
                }
            }
        }

        MINI_CHECK(maximum_tolerance < 2e-5);
        MINI_CHECK(maximum_gap < 2e-5);

        volumes[i] = result.volume_exact();

        MINI_CHECK(volumes[i] > 0.0);

        const BRep restored = BRep::pb_loads(result.pb_dumps());

        MINI_CHECK(restored.is_solid());
        MINI_CHECK(std::abs(restored.volume_exact() - volumes[i]) < tolerance);

        save_brep_geometry("rhino_chairs_" + names[i], result);
        report["results"].push_back({
            {"operation", names[i]},
            {"volume", volumes[i]},
            {"faces", result.face_count()},
            {"solids", result.solid_count()},
            {"doubly_curved_faces", curved},
            {"maximum_edge_tolerance", maximum_tolerance},
            {"maximum_edge_surface_gap", maximum_gap}
        });
    }

    MINI_CHECK(volumes[0] < std::min(va, vb));
    MINI_CHECK(std::abs(volumes[1] + volumes[0] - va - vb) < tolerance);
    MINI_CHECK(std::abs(volumes[2] + volumes[0] - va) < tolerance);
    MINI_CHECK(std::abs(volumes[3] + volumes[0] - vb) < tolerance);
    MINI_CHECK(std::abs(volumes[4] - volumes[2] - volumes[3]) < tolerance);
    MINI_CHECK(std::abs(volumes[4] - volumes[1] + volumes[0]) < tolerance);

    std::ofstream("build/geometry-tests/rhino_chairs_report.json") << report.dump(2);
}

MINI_TEST("BRep", "Wire Edges") {
    // using laika_cpp::BRep;
    // using laika_cpp::BRepOrientation;
    // using laika_cpp::BRepRef;
    // using laika_cpp::brep_compose;
    // using laika_cpp::brep_reverse;

    const BRep box = BRep::create_box(2.0, 3.0, 4.0);
    const BRepRef fwd{0, BRepOrientation::Forward};
    const BRepRef rev{0, BRepOrientation::Reversed};
    const std::vector<BRepRef> a = box.wire_edges(fwd);
    const std::vector<BRepRef> c = box.wire_edges(rev);

    MINI_CHECK(a.size() == 4);
    MINI_CHECK(c.size() == 4);
    MINI_CHECK(a[0].index == c[3].index);
    MINI_CHECK(a[0].orientation == brep_reverse(c[3].orientation));
    MINI_CHECK(
        brep_compose(BRepOrientation::Reversed, BRepOrientation::Reversed) ==
            BRepOrientation::Forward
    );
    MINI_CHECK(
        brep_compose(BRepOrientation::Forward, BRepOrientation::Reversed) ==
            BRepOrientation::Reversed
    );
    MINI_CHECK(
        brep_compose(BRepOrientation::Internal, BRepOrientation::Reversed) ==
            BRepOrientation::Internal
    );
}

MINI_TEST("BRep", "Edge Faces") {
    // using laika_cpp::BRep;
    // using laika_cpp::BRepOrientation;
    // using laika_cpp::BRepRef;

    const BRep cyl = BRep::create_cylinder(1.0, 2.0);
    const std::vector<BRepRef> bot = cyl.edge_faces(0);
    const std::vector<BRepRef> seam = cyl.edge_faces(2);
    const int pc_f = cyl.pcurve_index(2, 0, BRepOrientation::Forward);
    const int pc_r = cyl.pcurve_index(2, 0, BRepOrientation::Reversed);

    MINI_CHECK(bot.size() == 2);
    MINI_CHECK(bot[0].index == 0);
    MINI_CHECK(bot[1].index == 1);
    MINI_CHECK(bot[0].orientation != bot[1].orientation);
    MINI_CHECK(seam.size() == 2);
    MINI_CHECK(seam[0].index == 0);
    MINI_CHECK(seam[1].index == 0);
    MINI_CHECK(pc_f >= 0);
    MINI_CHECK(pc_r >= 0);
    MINI_CHECK(pc_f != pc_r);
    MINI_CHECK(cyl.pcurve_index(2, 1, BRepOrientation::Forward) == -1);
    MINI_CHECK(cyl.face_orientation(0) == BRepOrientation::Forward);
}

MINI_TEST("BRep", "Update Tolerances") {
    // using laika_cpp::BRep;
    // using laika_cpp::Point;

    BRep box = BRep::create_box(2.0, 3.0, 4.0);
    const double worst = box.update_tolerances();
    BRep bent = box;
    bent.m_vertices[0].point = Point(-1.0, -1.5, -2.01);
    const double worst_bent = bent.update_tolerances();
    double worst_prims = 0.0;

    for (BRep p :
        {
            BRep::create_cylinder(1.0, 2.0),
            BRep::create_sphere(1.0),
            BRep::create_cone(1.0, 2.0),
            BRep::create_pyramid(2.0, 1.0),
            BRep::create_torus(2.0, 0.5),
            BRep::create_block_with_hole(
                4.0,
                4.0,
                2.0,
                1.0
            )
        })
        worst_prims = std::max(worst_prims, p.update_tolerances());

    int loose = 0;

    for (const BRepVertex& v : bent.m_vertices)
        loose += v.tolerance > 1e-9;

    MINI_CHECK(worst < 1e-9);
    MINI_CHECK(box.m_edges[0].tolerance < 1e-9);
    MINI_CHECK(std::abs(worst_bent - 0.01) < 1e-9);
    MINI_CHECK(std::abs(bent.m_vertices[0].tolerance - 0.01) < 1e-9);
    MINI_CHECK(bent.m_vertices[6].tolerance < 1e-9);
    MINI_CHECK(loose == 1);
    MINI_CHECK(worst_prims < 1e-6);
}

MINI_TEST("BRep", "Transformation") {
    // using laika_cpp::BRep;
    // using laika_cpp::Xform;
    // using laika_cpp::Point;

    const BRep box = BRep::create_box(2.0, 3.0, 4.0);
    const Xform box_xf = Xform::translation(10.0, 20.0, 30.0);
    const BRep moved = box.transformed(box_xf);

    const Point pt = moved.point_at(0, 0.0, 0.0);
    const Point pt_orig = box.point_at(0, 0.0, 0.0);

    MINI_CHECK(std::abs(pt[0] - pt_orig[0] - 10.0) < 0.01);
    MINI_CHECK(std::abs(pt[1] - pt_orig[1] - 20.0) < 0.01);
    MINI_CHECK(std::abs(pt[2] - pt_orig[2] - 30.0) < 0.01);
    MINI_CHECK(std::abs(moved.m_vertices[0].point[0] - box.m_vertices[0].point[0] - 10.0) < 0.01);
}

MINI_TEST("BRep", "Transform Roundtrip") {
    // using laika_cpp::BRep;
    // using laika_cpp::Vector;
    // using laika_cpp::Xform;
    // using laika_cpp::Point;

    const Vector axis(0.3, 0.5, 0.81);
    const Xform rot = Xform::rotation(axis, 37.0, true);
    const Xform tr = Xform::translation(10.0, -5.0, 3.0);
    const BRep box = BRep::create_box(2.0, 3.0, 4.0);
    const BRep moved = box.transformed(rot).transformed(tr);

    bool match = true;

    for (size_t i = 0; i < box.m_vertices.size(); ++i) {
        const Point expect = tr.transform_point(rot.transform_point(box.m_vertices[i].point));

        if (moved.m_vertices[i].point.distance(expect) > 1e-9)
            match = false;
    }

    BRep back = moved.transformed(tr.inverse().value()).transformed(rot.inverse().value());

    bool restored = true;

    for (size_t i = 0; i < box.m_vertices.size(); ++i)
        if (back.m_vertices[i].point.distance(box.m_vertices[i].point) > 1e-9)
            restored = false;

    MINI_CHECK(match);
    MINI_CHECK(restored);
    MINI_CHECK(back.is_solid());
    MINI_CHECK(back.update_tolerances() < 1e-9);
}

MINI_TEST("BRep", "Cut By Plane") {
    // using laika_cpp::BRep;
    // using laika_cpp::Plane;
    // using laika_cpp::Point;
    // using laika_cpp::Vector;
    // using laika_cpp::Xform;

    const BRep box = BRep::create_box(2.0, 2.0, 2.0);
    const BRep half = box.cut_by_plane(
        Plane::from_point_normal(Point(0.0, 0.0, 0.0), Vector(0.0, 0.0, 1.0))
    );

    const Xform far = Xform::translation(100000.0, 200000.0, 30000.0) *
        Xform::rotation(Vector(1.0, 2.0, 3.0), 40.0, true);
    const BRep beam = BRep::create_box(200.0, 100.0, 600.0).transformed(far);
    const BRep piece = beam.cut_by_plane(
        Plane::from_point_normal(
            far.transform_point(Point(0.0, 0.0, 0.0)),
            far.transform_vector(Vector(0.0, 0.0, 1.0))
        )
    );

    MINI_CHECK(half.is_solid());
    MINI_CHECK(half.vertex_count() == 8);
    MINI_CHECK(half.edge_count() == 12);
    MINI_CHECK(half.face_count() == 6);
    MINI_CHECK(std::abs(half.volume() - 4.0) < 1e-9);
    MINI_CHECK(piece.is_solid());
    MINI_CHECK(piece.face_count() == 6);
    MINI_CHECK(std::abs(piece.volume() / 6000000.0 - 1.0) < 1e-6);
}

MINI_TEST("BRep", "Json Roundtrip") {
    // using laika_cpp::BRep;
    // using laika_cpp::BRepOrientation;
    // using laika_cpp::Color;

    BRep box = BRep::create_cylinder(1.0, 2.0);
    box.name = "test_brep";
    box.width = 2.0;
    box.surfacecolor = Color(
        255,
        128,
        64,
        255
    );

    const nlohmann::ordered_json json = box.jsondump();
    const BRep loaded_json = BRep::jsonload(json);

    const std::string json_string = box.file_json_dumps();
    const BRep loaded_json_string = BRep::file_json_loads(json_string);

    const std::string filename = (std::filesystem::path(__FILE__).parent_path().parent_path() /
        "serialization" / "test_brep.json")
        .string();
    box.file_json_dump(filename);
    const BRep loaded_from_file = BRep::file_json_load(filename);

    MINI_CHECK(loaded_json == box);
    MINI_CHECK(loaded_json_string == box);
    MINI_CHECK(loaded_from_file == box);
    MINI_CHECK(loaded_from_file.is_solid());
    MINI_CHECK(loaded_from_file.m_edges[2].pcurves[0].curve_2d_index_2 >= 0);
    MINI_CHECK(loaded_from_file.m_wires[0].edges[2].orientation == BRepOrientation::Reversed);
}

MINI_TEST("BRep", "Create Cylinder") {
    // using laika_cpp::BRep;
    // using laika_cpp::Mesh;

    const BRep cyl = BRep::create_cylinder(1.0, 2.0);
    const Mesh m = cyl.mesh();

    MINI_CHECK(cyl.is_valid());
    MINI_CHECK(cyl.face_count() == 3);
    MINI_CHECK(cyl.edge_count() == 3);
    MINI_CHECK(cyl.vertex_count() == 2);
    MINI_CHECK(cyl.is_solid());
    MINI_CHECK(cyl.name == "cylinder");
    MINI_CHECK(!m.is_empty());
}

MINI_TEST("BRep", "Create Sphere") {
    // using laika_cpp::BRep;
    // using laika_cpp::Mesh;

    const BRep sph = BRep::create_sphere(1.0);
    const Mesh m = sph.mesh();

    MINI_CHECK(sph.is_valid());
    MINI_CHECK(sph.face_count() == 1);
    MINI_CHECK(sph.edge_count() == 3);
    MINI_CHECK(sph.vertex_count() == 2);
    MINI_CHECK(sph.m_edges[1].degenerated);
    MINI_CHECK(sph.m_edges[2].degenerated);
    MINI_CHECK(sph.is_solid());
    MINI_CHECK(sph.name == "sphere");
    MINI_CHECK(!m.is_empty());
}

MINI_TEST("BRep", "Create Cone") {
    // using laika_cpp::BRep;
    // using laika_cpp::Mesh;

    const BRep cone = BRep::create_cone(1.0, 2.0);
    const Mesh m = cone.mesh();

    MINI_CHECK(cone.is_valid());
    MINI_CHECK(cone.face_count() == 2);
    MINI_CHECK(cone.edge_count() == 3);
    MINI_CHECK(cone.vertex_count() == 2);
    MINI_CHECK(cone.is_solid());
    MINI_CHECK(cone.name == "cone");
    MINI_CHECK(!m.is_empty());
}

MINI_TEST("BRep", "Create Frustum") {
    // using laika_cpp::BRep;
    // using laika_cpp::Mesh;
    // using laika_cpp::Tolerance;

    const BRep frustum = BRep::create_frustum(2.0, 1.0, 3.0);
    const Mesh m = frustum.mesh();

    MINI_CHECK(frustum.is_valid());
    MINI_CHECK(frustum.face_count() == 3);
    MINI_CHECK(frustum.edge_count() == 3);
    MINI_CHECK(frustum.vertex_count() == 2);
    MINI_CHECK(frustum.is_solid());
    MINI_CHECK(frustum.name == "frustum");
    MINI_CHECK(!m.is_empty());
    MINI_CHECK(
        std::abs(frustum.volume_exact() - Tolerance::PI * 3.0 * (4.0 + 2.0 + 1.0) / 3.0) < 1e-9
    );
    MINI_CHECK(BRep::create_frustum(1.0, 2.0, 3.0).is_solid());
    MINI_CHECK(BRep::create_frustum(1.0, 0.0, 2.0).name == "cone");
}

MINI_TEST("BRep", "Create Pyramid") {
    // using laika_cpp::BRep;
    // using laika_cpp::Mesh;

    const BRep pyr = BRep::create_pyramid(2.0, 1.0);
    const Mesh m = pyr.mesh();

    MINI_CHECK(pyr.is_valid());
    MINI_CHECK(pyr.face_count() == 5);
    MINI_CHECK(pyr.edge_count() == 8);
    MINI_CHECK(pyr.vertex_count() == 5);
    MINI_CHECK(pyr.is_solid());
    MINI_CHECK(pyr.name == "pyramid");
    MINI_CHECK(!m.is_empty());
}

MINI_TEST("BRep", "Create Torus") {
    // using laika_cpp::BRep;
    // using laika_cpp::Mesh;

    const BRep tor = BRep::create_torus(2.0, 0.5);
    const Mesh m = tor.mesh();

    MINI_CHECK(tor.is_valid());
    MINI_CHECK(tor.face_count() == 1);
    MINI_CHECK(tor.edge_count() == 2);
    MINI_CHECK(tor.vertex_count() == 1);
    MINI_CHECK(tor.is_solid());
    MINI_CHECK(tor.name == "torus");
    MINI_CHECK(!m.is_empty());
}

MINI_TEST("BRep", "Create Block With Hole") {
    // using laika_cpp::BRep;
    // using laika_cpp::BRepOrientation;
    // using laika_cpp::Mesh;

    const BRep bh = BRep::create_block_with_hole(
        8.0,
        6.0,
        4.0,
        1.5
    );
    const Mesh m = bh.mesh();

    MINI_CHECK(bh.is_valid());
    MINI_CHECK(bh.face_count() == 7);
    MINI_CHECK(bh.edge_count() == 15);
    MINI_CHECK(bh.vertex_count() == 10);
    MINI_CHECK(bh.m_faces[6].wires.size() == 2);
    MINI_CHECK(bh.face_orientation(4) == BRepOrientation::Reversed);
    MINI_CHECK(bh.is_solid());
    MINI_CHECK(bh.name == "block_with_hole");
    MINI_CHECK(!m.is_empty());
}

MINI_TEST("BRep", "From Polylines") {
    // using laika_cpp::BRep;
    // using laika_cpp::Point;
    // using laika_cpp::Polyline;
    // using laika_cpp::Mesh;

    const double hx = 1.0;
    const double hy = 1.5;
    const double hz = 2.0;
    const Point c[8] = {
        Point(-hx, -hy, -hz),
        Point(hx, -hy, -hz),
        Point(hx, hy, -hz),
        Point(-hx, hy, -hz),
        Point(-hx, -hy, hz),
        Point(hx, -hy, hz),
        Point(hx, hy, hz),
        Point(-hx, hy, hz),
    };

    const Polyline bottom(
        std::vector<Point>{
            c[0],
            c[3],
            c[2],
            c[1],
            c[0],
        }
    );
    const Polyline top(
        std::vector<Point>{
            c[4],
            c[5],
            c[6],
            c[7],
            c[4],
        }
    );
    const Polyline front(
        std::vector<Point>{
            c[0],
            c[1],
            c[5],
            c[4],
            c[0],
        }
    );
    const Polyline right(
        std::vector<Point>{
            c[1],
            c[2],
            c[6],
            c[5],
            c[1],
        }
    );
    const Polyline back(
        std::vector<Point>{
            c[2],
            c[3],
            c[7],
            c[6],
            c[2],
        }
    );
    const Polyline left(
        std::vector<Point>{
            c[3],
            c[0],
            c[4],
            c[7],
            c[3],
        }
    );

    const BRep b = BRep::from_polylines({bottom, top, front, right, back, left});
    const Mesh m = b.mesh();

    MINI_CHECK(b.is_valid());
    MINI_CHECK(b.face_count() == 6);
    MINI_CHECK(b.edge_count() == 12);
    MINI_CHECK(b.vertex_count() == 8);
    MINI_CHECK(b.shell_count() == 1);
    MINI_CHECK(b.is_solid());
    MINI_CHECK(edges_manifold(b));
    MINI_CHECK(std::abs(b.volume() - 24.0) < 1e-6);
    MINI_CHECK(!m.is_empty());
    MINI_CHECK(m.number_of_faces() > 0);
}

MINI_TEST("BRep", "From Nurbscurves") {
    // using laika_cpp::BRep;
    // using laika_cpp::Point;
    // using laika_cpp::NurbsCurve;
    // using laika_cpp::Mesh;

    const double hx = 1.0;
    const double hy = 1.5;
    const double hz = 2.0;
    const Point c[8] = {
        Point(-hx, -hy, -hz),
        Point(hx, -hy, -hz),
        Point(hx, hy, -hz),
        Point(-hx, hy, -hz),
        Point(-hx, -hy, hz),
        Point(hx, -hy, hz),
        Point(hx, hy, hz),
        Point(-hx, hy, hz),
    };

    const NurbsCurve bottom = NurbsCurve::create(
        false,
        1,
        {
            c[0],
            c[3],
            c[2],
            c[1],
            c[0],
        }
    );
    const NurbsCurve top = NurbsCurve::create(
        false,
        1,
        {
            c[4],
            c[5],
            c[6],
            c[7],
            c[4],
        }
    );
    const NurbsCurve front = NurbsCurve::create(
        false,
        1,
        {
            c[0],
            c[1],
            c[5],
            c[4],
            c[0],
        }
    );
    const NurbsCurve right = NurbsCurve::create(
        false,
        1,
        {
            c[1],
            c[2],
            c[6],
            c[5],
            c[1],
        }
    );
    const NurbsCurve back = NurbsCurve::create(
        false,
        1,
        {
            c[2],
            c[3],
            c[7],
            c[6],
            c[2],
        }
    );
    const NurbsCurve left = NurbsCurve::create(
        false,
        1,
        {
            c[3],
            c[0],
            c[4],
            c[7],
            c[3],
        }
    );

    const BRep b = BRep::from_nurbscurves({bottom, top, front, right, back, left});
    const Mesh m = b.mesh();

    MINI_CHECK(b.is_valid());
    MINI_CHECK(b.face_count() == 6);
    MINI_CHECK(b.edge_count() == 6);
    MINI_CHECK(b.vertex_count() == 5);
    MINI_CHECK(!b.is_solid());
    MINI_CHECK(!m.is_empty());
    MINI_CHECK(m.number_of_faces() > 0);
}

MINI_TEST("BRep", "From Nurbscurves Holes") {
    // using laika_cpp::BRep;
    // using laika_cpp::Point;
    // using laika_cpp::NurbsCurve;
    // using laika_cpp::Primitives;
    // using laika_cpp::Tolerance::PI;
    // using laika_cpp::Mesh;

    const NurbsCurve outer = NurbsCurve::create(
        false,
        1,
        {
            Point(-5, -5, 0),
            Point(5, -5, 0),
            Point(5, 5, 0),
            Point(-5, 5, 0),
            Point(-5, -5, 0),
        }
    );
    const NurbsCurve hole = Primitives::circle(
        0.0,
        0.0,
        0.0,
        2.0
    );

    const BRep b = BRep::from_nurbscurves({outer}, {{hole}});
    const Mesh m = b.mesh();

    MINI_CHECK(b.is_valid());
    MINI_CHECK(b.face_count() == 1);
    MINI_CHECK(b.wire_count() == 2);
    MINI_CHECK(b.m_faces[0].wires.size() == 2);
    MINI_CHECK(b.m_faces[0].wires[1].index == 1);
    MINI_CHECK(!m.is_empty());
    MINI_CHECK(std::abs(m.area() - (100.0 - Tolerance::PI * 4.0)) < 0.5);
}

/// Closed ring at height z through the (x, y) corners.
static Polyline ring(const std::vector<std::pair<double, double>>& pts, double z) {
    std::vector<Point> v;

    for (const std::pair<double, double>& p : pts)
        v.emplace_back(p.first, p.second, z);

    v.emplace_back(pts[0].first, pts[0].second, z);

    return Polyline(v);
}

/// The faces of a 4 x 4 x 2 box with a 1 x 1 hole through it along z.
static void box_with_square_hole(
    std::vector<Polyline>& faces,
    std::vector<std::vector<Polyline>>& holes
) {
    const std::vector<std::pair<double, double>> outer{{-2, -2}, {2, -2}, {2, 2}, {-2, 2}};
    const std::vector<std::pair<double, double>>
        inner{{-0.5, -0.5}, {0.5, -0.5}, {0.5, 0.5}, {-0.5, 0.5}};
    faces = {ring(outer, 0.0), ring(outer, 2.0)};
    holes = {{ring(inner, 0.0)}, {ring(inner, 2.0)}};

    for (const std::vector<std::pair<double, double>>& pts : {outer, inner})
        for (size_t i = 0; i < 4; ++i) {
            const std::pair<double, double>& a = pts[i];
            const std::pair<double, double>& b = pts[(i + 1) % 4];
            faces.push_back(Polyline(
                std::vector<Point>{
                    Point(a.first, a.second, 0.0),
                    Point(b.first, b.second, 0.0),
                    Point(b.first, b.second, 2.0),
                    Point(a.first, a.second, 2.0),
                    Point(a.first, a.second, 0.0),
                }
            ));
            holes.push_back({});
        }
}

MINI_TEST("BRep", "From Polylines Holes") {
    // using laika_cpp::BRep;
    // using laika_cpp::Polyline;

    std::vector<Polyline> faces;
    std::vector<std::vector<Polyline>> holes;
    box_with_square_hole(faces, holes);
    const BRep b = BRep::from_polylines(faces, holes);

    MINI_CHECK(b.face_count() == 10);
    MINI_CHECK(b.m_faces[0].wires.size() == 2);
    MINI_CHECK(b.is_solid());
    MINI_CHECK(std::abs(b.mesh().volume() - 30.0) < 1e-6);
}

MINI_TEST("BRep", "Planar Fast Path") {
    // using laika_cpp::BRep;
    // using laika_cpp::Polyline;
    // using laika_cpp::Mesh;
    // using laika_cpp::VertexData;

    std::vector<Polyline> faces;
    std::vector<std::vector<Polyline>> holes;
    box_with_square_hole(faces, holes);
    const BRep b = BRep::from_polylines(faces, holes);
    const std::vector<Mesh> fm = b.face_meshes();
    double total = 0.0;

    for (const Mesh& m : fm)
        total += m.area();

    int tagged = 0;

    for (const std::pair<const size_t, VertexData>& entry : fm[0].vertex)
        for (const std::pair<const std::string, double>& attribute : entry.second.attributes)
            if (attribute.first.rfind("brep_edge/", 0) == 0) {
                tagged++;
                break;
            }

    MINI_CHECK(fm.size() == 10);
    MINI_CHECK(fm[0].vertex.size() == 8);
    MINI_CHECK(fm[0].face.size() == 8);
    MINI_CHECK(fm[2].vertex.size() == 4);
    MINI_CHECK(fm[2].face.size() == 2);
    MINI_CHECK(std::abs(total - 70.0) < 1e-6);
    MINI_CHECK(tagged == 8);
}

MINI_TEST("BRep", "Strip Fast Path") {
    // using laika_cpp::BRep;
    // using laika_cpp::Mesh;
    // using laika_cpp::Point;
    // using laika_cpp::VertexData;
    // using laika_cpp::Tolerance::PI;

    const BRep bh = BRep::create_block_with_hole(
        8.0,
        6.0,
        4.0,
        1.5
    );
    const std::vector<Mesh> fm = bh.face_meshes_q(true, 10.0, 0.005);
    const Mesh& bore = fm[4];
    int round = 0;
    int rim = 0;
    int seam = 0;
    int shared = 0;

    for (const std::pair<const size_t, VertexData>& entry : bore.vertex) {
        const Point p = entry.second.position();

        if (std::abs(std::sqrt(p[0] * p[0] + p[1] * p[1]) - 1.5) < 1e-9 &&
            entry.second.attributes.count("u") && entry.second.attributes.count("v"))
            round++;

        for (const std::pair<const std::string, double>& attribute : entry.second.attributes) {
            if (attribute.first.rfind("brep_edge/12/0/", 0) == 0)
                rim++;

            if (attribute.first.rfind("brep_edge/14/", 0) == 0)
                seam++;
        }

        bool on_cap = false;

        for (const int cap : {5, 6})
            for (const std::pair<const size_t, VertexData>& other : fm[cap].vertex)
                on_cap = on_cap || other.second.position().distance(p) == 0.0;

        if (on_cap)
            shared++;
    }

    const std::vector<Mesh> body = BRep::create_cylinder(1.0, 2.0).face_meshes();
    const double volume = bh.mesh().volume();
    const double ref = 8.0 * 6.0 * 4.0 - Tolerance::PI * 1.5 * 1.5 * 4.0;

    MINI_CHECK(bore.face.size() == 64);
    MINI_CHECK(bore.vertex.size() == 66);
    MINI_CHECK(round == 66);
    MINI_CHECK(rim == 33);
    MINI_CHECK(seam == 4);
    MINI_CHECK(shared == 66);
    MINI_CHECK(body[0].face.size() == 72);
    MINI_CHECK(body[0].vertex.size() == 74);
    MINI_CHECK(std::abs(volume - ref) / ref < 0.005);
}

MINI_TEST("BRep", "Strip Step Share") {
    const std::vector<Mesh> body = BRep::create_cylinder(150.0, 400.0)
        .face_meshes_q(true, 5.0, 0.001);
    const std::vector<Mesh> bore = BRep::create_block_with_hole(
        100.0,
        100.0,
        50.0,
        10.0
    )
        .face_meshes_q(true, 5.0, 0.001);
    const std::vector<Mesh> rib = BRep::create_block_with_hole(
        4000.0,
        200.0,
        100.0,
        10.0
    )
        .face_meshes_q(true, 5.0, 0.001);

    MINI_CHECK(body[0].face.size() == 144);
    MINI_CHECK(body[0].vertex.size() == 146);
    MINI_CHECK(bore[4].face.size() == 64);
    MINI_CHECK(bore[4].vertex.size() == 66);
    MINI_CHECK(rib[4].face.size() == 64);
    MINI_CHECK(rib[4].vertex.size() == 66);
    MINI_CHECK(rib[5].vertex.size() == 36);
    MINI_CHECK(rib[6].vertex.size() == 36);
}

MINI_TEST("BRep", "Mesh Watertight") {
    const std::vector<BRep> bodies = {
        BRep::create_box(8.0, 6.0, 4.0),
        BRep::create_cylinder(2.0, 5.0),
        BRep::create_sphere(2.0),
        BRep::create_cone(2.0, 5.0),
        BRep::create_torus(4.0, 1.0),
        BRep::create_block_with_hole(
            8.0,
            6.0,
            4.0,
            1.5
        ),
    };
    int empty = 0;
    int open = 0;
    int missing = 0;

    for (const BRep& b : bodies) {
        const std::vector<Mesh> fms = b.face_meshes_q(true, 10.0, 0.005);
        std::map<std::pair<std::array<double, 3>, std::array<double, 3>>, int> edges;

        for (const Mesh& fm : fms) {
            if (fm.face.empty())
                ++empty;

            std::map<std::pair<std::array<double, 3>, std::array<double, 3>>, int> local;

            for (const std::pair<const size_t, std::vector<size_t>>& face : fm.face) {
                const size_t n = face.second.size();

                for (size_t i = 0; i < n; ++i) {
                    const std::array<double, 3> a = point_key(
                        fm.vertex.at(face.second[i]).position()
                    );
                    const std::array<double, 3> c = point_key(
                        fm.vertex.at(face.second[(i + 1) % n]).position()
                    );
                    local[{a, c}] += 1;
                    local[{c, a}] -= 1;
                }
            }

            for (const std::pair<
                const std::pair<std::array<double, 3>, std::array<double, 3>>,
                int>& entry : local)
                if (entry.second > 0)
                    edges[entry.first] += entry.second;
        }

        for (const std::pair<const std::pair<std::array<double, 3>, std::array<double, 3>>, int>&
            entry : edges) {
            const std::pair<std::array<double, 3>, std::array<double, 3>> back(
                entry.first.second,
                entry.first.first
            );

            if (edges.count(back) == 0 || edges.at(back) != entry.second)
                ++open;
        }

        for (int ei = 0; ei < b.edge_count(); ++ei) {
            if (b.m_edges[ei].degenerated)
                continue;

            for (const BRepRef& fr : b.edge_faces(ei)) {
                for (const int vi : {b.m_edges[ei].start_vertex, b.m_edges[ei].end_vertex}) {
                    const std::array<double, 3> p = point_key(b.m_vertices[vi].point);
                    bool found = false;

                    for (const std::pair<const size_t, VertexData>& vd : fms[fr.index].vertex)
                        found = found || point_key(vd.second.position()) == p;

                    if (!found)
                        ++missing;
                }
            }
        }
    }

    MINI_CHECK(empty == 0);
    MINI_CHECK(open == 0);
    MINI_CHECK(missing == 0);
}

/// The point at an angle on a circle of radius r about the y axis.
static Point arc_point(double r, double y, double degrees) {
    return Point(
        r * std::cos(degrees * Tolerance::PI / 180.0),
        y,
        r * std::sin(degrees * Tolerance::PI / 180.0)
    );
}

/// The attribute of a vertex, or a value where it has none.
static double attribute_or(const Attributes& attributes, const std::string& name, double other) {
    if (attributes.count(name))
        return attributes.at(name);

    return other;
}

MINI_TEST("BRep", "Ruled Watertight") {
    const std::array<NurbsCurve, 4> meridians = {
        Primitives::arc(
            arc_point(1000.0, 0.0, 165.0),
            arc_point(1000.0, 0.0, 90.0),
            arc_point(1000.0, 0.0, 15.0)
        ),
        Primitives::arc(
            arc_point(1300.0, 300.0, 165.0),
            arc_point(1300.0, 300.0, 90.0),
            arc_point(1300.0, 300.0, 15.0)
        ),
        Primitives::arc(
            arc_point(880.0, 0.0, 165.0),
            arc_point(880.0, 0.0, 90.0),
            arc_point(880.0, 0.0, 15.0)
        ),
        Primitives::arc(
            arc_point(1180.0, 300.0, 165.0),
            arc_point(1180.0, 300.0, 90.0),
            arc_point(1180.0, 300.0, 15.0)
        ),
    };
    const BRep b = build_six_patch(meridians);
    const std::vector<Mesh> fms = b.face_meshes();
    std::map<std::pair<std::array<double, 3>, std::array<double, 3>>, int> directed;
    int empty = 0;
    int inward = 0;
    int spanning = 0;
    int open = 0;

    for (size_t fi = 0; fi < fms.size(); ++fi) {
        const Mesh& fm = fms[fi];

        if (fm.face.empty())
            ++empty;

        for (const std::pair<const size_t, std::vector<size_t>>& face : fm.face) {
            const Point a = fm.vertex.at(face.second[0]).position();
            const Point c = fm.vertex.at(face.second[1]).position();
            const Point d = fm.vertex.at(face.second[2]).position();
            double u = 0.0;
            double v = 0.0;
            std::vector<double> stations;

            for (const size_t vk : face.second) {
                const Attributes& attributes = fm.vertex.at(vk).attributes;
                const double station = attribute_or(attributes, "u", 0.5);
                u += station / 3.0;
                v += attribute_or(attributes, "v", 0.5) / 3.0;
                stations.push_back(station);
            }

            std::sort(stations.begin(), stations.end());

            if (stations[1] - stations[0] > 1e-6 && stations[2] - stations[1] > 1e-6 && fi < 4)
                ++spanning;

            if ((c - a).cross(d - a).dot(b.normal_at((int)fi, u, v)) <= 0.0)
                ++inward;

            for (size_t i = 0; i < 3; ++i) {
                const std::array<double, 3> from = point_key(
                    fm.vertex.at(face.second[i]).position()
                );
                const std::array<double, 3> to = point_key(
                    fm.vertex.at(face.second[(i + 1) % 3]).position()
                );
                directed[{from, to}] += 1;
            }
        }
    }

    for (const std::pair<const std::pair<std::array<double, 3>, std::array<double, 3>>, int>&
        entry : directed) {
        const std::pair<std::array<double, 3>, std::array<double, 3>> back(
            entry.first.second,
            entry.first.first
        );

        if (entry.second != 1 || directed.count(back) == 0 || directed.at(back) != 1)
            ++open;
    }

    std::vector<std::vector<Point>> polygons;

    for (const Mesh& fm : b.face_meshes_q(true, 2.0, 0.0005))
        for (const std::pair<const size_t, std::vector<size_t>>& face : fm.face)
            polygons.push_back({
                fm.vertex.at(face.second[0]).position(),
                fm.vertex.at(face.second[1]).position(),
                fm.vertex.at(face.second[2]).position()
            });

    const double volume = b.volume();
    const double fine = Mesh::from_polylines(polygons, 1e-6).volume();
    const double outer = (double)fms[0].face.size();
    const double inner = (double)fms[1].face.size();

    MINI_CHECK(b.is_solid());
    MINI_CHECK(empty == 0);
    MINI_CHECK(open == 0);
    MINI_CHECK(inward == 0);
    MINI_CHECK(spanning == 0);
    MINI_CHECK(std::abs(fine - 1.0273e8) / 1.0273e8 < 0.01);
    MINI_CHECK(std::abs(volume - fine) / fine < 0.05);
    MINI_CHECK(outer / inner > 0.5);
    MINI_CHECK(outer / inner < 2.0);
}

MINI_TEST("BRep", "Mesh Orientation") {
    // using laika_cpp::BRep;
    // using laika_cpp::Tolerance::PI;

    const BRep bh = BRep::create_block_with_hole(
        8.0,
        6.0,
        4.0,
        1.5
    );
    const double vol = bh.mesh().volume();
    const double ref = 8.0 * 6.0 * 4.0 - Tolerance::PI * 1.5 * 1.5 * 4.0;

    MINI_CHECK(std::abs(vol - ref) / ref < 0.02);
}

MINI_TEST("BRep", "Protobuf Roundtrip") {
    // using laika_cpp::BRep;
    // using laika_cpp::BRepOrientation;
    // using laika_cpp::Color;

    BRep box = BRep::create_cylinder(1.0, 2.0);
    box.name = "test_brep";
    box.width = 2.0;
    box.surfacecolor = Color(
        255,
        128,
        64,
        255
    );

    const BRep loaded_proto = BRep::from_proto(box.to_proto());

    const std::string proto_string = box.pb_dumps();
    const BRep loaded_proto_string = BRep::pb_loads(proto_string);

    const std::string filename = (std::filesystem::path(__FILE__).parent_path().parent_path() /
        "serialization" / "test_brep.bin")
        .string();
    box.pb_dump(filename);
    const BRep loaded = BRep::pb_load(filename);

    MINI_CHECK(loaded_proto == box);
    MINI_CHECK(loaded_proto_string == box);
    MINI_CHECK(loaded == box);
    MINI_CHECK(loaded.is_solid());
    MINI_CHECK(loaded.m_edges[2].pcurves[0].curve_2d_index_2 >= 0);
    MINI_CHECK(loaded.m_wires[0].edges[2].orientation == BRepOrientation::Reversed);
}

MINI_TEST("BRep", "Protobuf Exact Geometry") {
    BRep revolved = BRep::create_cylinder(1.5, 4);
    BRep extruded = BRep::create_cylinder(1.5, 4);

    for (int i = 0; i < (int)revolved.m_surfaces.size(); ++i)
        if (revolved.m_surfaces[i].kind() == Surface::Kind::Cylinder) {
            revolved.m_surfaces[i] = Surface::revolution(
                {0, 0, 0},
                {0, 0, 1},
                Curve::line(Point(1.5, 0, 0), Point(1.5, 0, 4))
            );
            extruded.m_surfaces[i] = Surface::extrusion(
                Curve::circle(
                    {0, 0, 0},
                    {1, 0, 0},
                    {0, 1, 0},
                    1.5
                ),
                {0, 0, 1},
                0.0,
                4.0
            );
        }

    const std::vector<std::pair<BRep, double>> solids = {
        {BRep::create_box(2, 3, 4), 24.0},
        {BRep::create_cylinder(1.5, 4), Tolerance::PI * 9.0},
        {BRep::create_sphere(1.5), Tolerance::PI * 4.5},
        {BRep::create_cone(1.5, 4), Tolerance::PI * 3.0},
        {BRep::create_torus(3, 1), 6.0 * Tolerance::PI * Tolerance::PI},
        {revolved, Tolerance::PI * 9.0},
        {extruded, Tolerance::PI * 9.0}
    };

    for (const std::pair<BRep, double>& entry : solids) {
        const BRep& solid = entry.first;
        const double volume = entry.second;
        const nlohmann::ordered_json json = solid.jsondump();
        const BRep from_json = BRep::jsonload(nlohmann::json::parse(json.dump()));
        const BRep from_proto = BRep::pb_loads(solid.pb_dumps());

        MINI_CHECK(!solid.is_nurbs());
        MINI_CHECK(from_json.jsondump() == json);
        MINI_CHECK(from_proto.jsondump() == json);
        MINI_CHECK(from_proto == solid);

        for (int i = 0; i < (int)solid.m_surfaces.size(); ++i)
            MINI_CHECK(from_proto.m_surfaces[i].kind() == solid.m_surfaces[i].kind());

        for (int i = 0; i < (int)solid.m_curves_3d.size(); ++i)
            MINI_CHECK(from_proto.m_curves_3d[i].kind() == solid.m_curves_3d[i].kind());

        for (int i = 0; i < (int)solid.m_curves_2d.size(); ++i)
            MINI_CHECK(from_proto.m_curves_2d[i].kind() == solid.m_curves_2d[i].kind());

        MINI_CHECK(from_proto.is_solid());
        MINI_CHECK(std::abs(from_proto.volume_exact() - volume) < 1e-8);
    }

    MINI_CHECK(
        revolved.m_surfaces[1].kind() == Surface::Kind::Revolution ||
            revolved.m_surfaces[0].kind() == Surface::Kind::Revolution
    );
    MINI_CHECK(
        extruded.m_surfaces[1].kind() == Surface::Kind::Extrusion ||
            extruded.m_surfaces[0].kind() == Surface::Kind::Extrusion
    );

    laika_proto::BRep proto = solids[1].first.to_proto();
    proto.clear_exact();
    const BRep plain = BRep::from_proto(proto);

    MINI_CHECK(plain.is_nurbs());
    MINI_CHECK(plain.is_solid());
    MINI_CHECK(std::abs(plain.volume_exact() - Tolerance::PI * 9.0) < 1e-8);
}

MINI_TEST("BRep", "Element Identity") {
    BRep box = BRep::create_box(2, 2, 2);
    box.units = "mm";
    box.m_vertices[0].guid = "9ce80834-27a0-4105-9330-4329fced650e";
    box.m_edges[1].guid = "1f0b7a52-3c1d-4e8a-9b6f-2d4c5e6f7a8b";
    box.m_edges[1].attributes_json = "{\"weld\":true}";
    box.m_faces[2].guid = "6a5b4c3d-2e1f-4a0b-8c9d-0e1f2a3b4c5d";
    box.m_faces[2].attributes_json = "{\"material\":\"steel\",\"zones\":[1,3]}";

    const BRep from_json = BRep::file_json_loads(box.file_json_dumps());
    const BRep from_proto = BRep::pb_loads(box.pb_dumps());

    MINI_CHECK(from_json == box);
    MINI_CHECK(from_json.units == "mm");
    MINI_CHECK(from_json.m_vertices[0].guid == box.m_vertices[0].guid);
    MINI_CHECK(from_json.m_edges[1].guid == box.m_edges[1].guid);
    MINI_CHECK(from_json.m_edges[1].attributes_json == box.m_edges[1].attributes_json);
    MINI_CHECK(from_json.m_faces[2].attributes_json == box.m_faces[2].attributes_json);
    MINI_CHECK(from_json.m_faces[3].guid.empty());
    MINI_CHECK(from_proto == box);
    MINI_CHECK(from_proto.units == "mm");
    MINI_CHECK(from_proto.m_vertices[0].guid == box.m_vertices[0].guid);
    MINI_CHECK(from_proto.m_edges[1].guid == box.m_edges[1].guid);
    MINI_CHECK(from_proto.m_edges[1].attributes_json == box.m_edges[1].attributes_json);
    MINI_CHECK(from_proto.m_faces[2].attributes_json == box.m_faces[2].attributes_json);
    MINI_CHECK(from_proto.m_faces[3].guid.empty());
    MINI_CHECK(BRep::create_box(2, 2, 2) != box);
}

MINI_TEST("BRep", "Protobuf Legacy File") {
    const std::string path = (std::filesystem::path(__FILE__).parent_path().parent_path() /
        "tests" / "fixtures" / "brep_legacy.pb")
        .string();
    const BRep loaded = BRep::pb_load(path);

    MINI_CHECK(loaded.name == "legacy_cylinder");
    MINI_CHECK(loaded.units.empty());
    MINI_CHECK(loaded.face_count() == 3);
    MINI_CHECK(loaded.edge_count() == 3);
    MINI_CHECK(loaded.vertex_count() == 2);
    MINI_CHECK(loaded.m_faces[0].guid.empty());
    MINI_CHECK(loaded.is_solid());
    MINI_CHECK(std::abs(loaded.volume() - Tolerance::PI * 9.0) < 0.5);
    MINI_CHECK(BRep::pb_loads(loaded.pb_dumps()) == loaded);
}

MINI_TEST("BRep", "Distance To Brep") {
    const BRep box = BRep::create_box(2, 2, 2);
    const BRep far_box = box.transformed(Xform::translation(5, 0, 0));
    const BRep sphere = BRep::create_sphere(1.0).transformed(Xform::translation(0, 0, 5));
    const BRep big_sphere = BRep::create_sphere(2.0).transformed(Xform::translation(3, 4, 12));
    const BRep cylinder = BRep::create_cylinder(1.0, 4.0);
    const BRep crossing = BRep::create_cylinder(0.5, 4.0).transformed(
        Xform::translation(-2, 3, 2) * Xform::rotation_y(0.5 * Tolerance::PI)
    );
    const BRep torus = BRep::create_torus(3.0, 1.0);
    const BRep touching = box.transformed(Xform::translation(2, 0, 0));
    const BRep inner = BRep::create_sphere(0.5).transformed(Xform::translation(0.2, 0.1, 0));
    const BRep legacy = BRep::pb_load((std::filesystem::path(__FILE__).parent_path().parent_path() /
        "tests" / "fixtures" / "brep_legacy.pb")
        .string());
    const BRep above = BRep::create_sphere(1.0).transformed(Xform::translation(3, 4, 6));

    const std::tuple<double, Point, Point> gap0 = box.distance_to_brep(far_box);
    const double d0 = std::get<0>(gap0);
    const Point& a0 = std::get<1>(gap0);
    const Point& b0 = std::get<2>(gap0);
    const std::tuple<double, Point, Point> gap1 = box.distance_to_brep(sphere);
    const double d1 = std::get<0>(gap1);
    const Point& a1 = std::get<1>(gap1);
    const Point& b1 = std::get<2>(gap1);
    const std::tuple<double, Point, Point> gap2 = BRep::create_sphere(1.0).distance_to_brep(
        big_sphere
    );
    const double d2 = std::get<0>(gap2);
    const Point& a2 = std::get<1>(gap2);
    const Point& b2 = std::get<2>(gap2);
    const std::tuple<double, Point, Point> gap3 = cylinder.distance_to_brep(crossing);
    const double d3 = std::get<0>(gap3);
    const Point& a3 = std::get<1>(gap3);
    const Point& b3 = std::get<2>(gap3);
    const std::tuple<double, Point, Point> gap4 = BRep::create_sphere(1.0).distance_to_brep(torus);
    const double d4 = std::get<0>(gap4);
    const std::tuple<double, Point, Point> gap5 = box.distance_to_brep(touching);
    const double d5 = std::get<0>(gap5);
    const std::tuple<double, Point, Point> gap6 = inner.distance_to_brep(box);
    const double d6 = std::get<0>(gap6);
    const std::tuple<double, Point, Point> gap7 = box.distance_to_brep(inner);
    const double d7 = std::get<0>(gap7);
    const std::tuple<double, Point, Point> gap8 = legacy.distance_to_brep(above);
    const double d8 = std::get<0>(gap8);
    const Point& a8 = std::get<1>(gap8);

    MINI_CHECK(std::abs(d0 - 3.0) < 1e-6);
    MINI_CHECK(std::abs(a0[0] - 1.0) < 1e-6);
    MINI_CHECK(std::abs(b0[0] - 4.0) < 1e-6);
    MINI_CHECK(std::abs(d1 - 3.0) < 1e-6);
    MINI_CHECK(a1.distance(Point(0, 0, 1)) < 1e-6);
    MINI_CHECK(b1.distance(Point(0, 0, 4)) < 1e-6);
    MINI_CHECK(std::abs(d2 - 10.0) < 1e-6);
    MINI_CHECK(a2.distance(Point(3.0 / 13.0, 4.0 / 13.0, 12.0 / 13.0)) < 1e-5);
    MINI_CHECK(std::abs(a2.distance(b2) - d2) < 1e-9);
    MINI_CHECK(std::abs(d3 - 1.5) < 1e-6);
    MINI_CHECK(a3.distance(Point(0, 1, 2)) < 1e-4);
    MINI_CHECK(b3.distance(Point(0, 2.5, 2)) < 1e-4);
    MINI_CHECK(std::abs(d4 - 1.0) < 1e-6);
    MINI_CHECK(d5 == 0.0);
    MINI_CHECK(d6 == 0.0);
    MINI_CHECK(d7 == 0.0);
    MINI_CHECK(std::abs(d8 - (std::sqrt(16.25) - 1.0)) < 1e-6);
    MINI_CHECK(a8.distance(Point(0.9, 1.2, 4)) < 1e-6);
}

MINI_TEST("BRep", "Volume") {
    // using laika_cpp::BRep;
    // using laika_cpp::Tolerance::PI;

    const BRep box = BRep::create_box(2, 3, 4);
    const BRep cyl = BRep::create_cylinder(1.0, 4.0);
    const BRep sph = BRep::create_sphere(2.0);
    const double vbox = box.volume();
    const double vcyl = cyl.volume();
    const double vsph = sph.volume();

    MINI_CHECK(std::abs(vbox - 24.0) < 1e-9);
    MINI_CHECK(std::abs(vcyl - 4 * Tolerance::PI) / (4 * Tolerance::PI) < 0.05);
    MINI_CHECK(
        std::abs(vsph - (4.0 / 3.0) * Tolerance::PI * 8) / ((4.0 / 3.0) * Tolerance::PI * 8) < 0.05
    );
}

MINI_TEST("BRep", "Volume Far From Origin") {
    // using laika_cpp::BRep;
    // using laika_cpp::Xform;

    const Xform far = Xform::translation(1000000.1, 1000000.2, 1000000.3);
    const BRep box = BRep::create_box(2.0, 3.0, 4.0).transformed(far);

    MINI_CHECK(std::abs(box.volume() / 24.0 - 1.0) < 1e-9);
}

MINI_TEST("BRep", "Volume Planar Curved Boundary") {
    // using laika_cpp::BRep;
    // using laika_cpp::Mesh;
    // using laika_cpp::Tolerance::PI;

    const BRep sector = build_ring_sector(2000.0, 1880.0, 600.0);
    const std::vector<Mesh> fm = sector.face_meshes();
    const Mesh m = sector.mesh();
    const double ref = Tolerance::PI / 4.0 * (2000.0 * 2000.0 - 1880.0 * 1880.0) * 600.0;

    MINI_CHECK(sector.is_solid());
    MINI_CHECK(fm.size() == 6);
    MINI_CHECK(fm[2].face.size() > 2);
    MINI_CHECK(fm[3].face.size() > 2);
    MINI_CHECK(m.is_closed());
    MINI_CHECK(std::abs(sector.volume() - ref) / ref < 0.01);
}

/// A range short of a tenth at its start or at its end.
static std::array<double, 2> shortened(const std::pair<double, double>& range, bool at_start) {
    const double cut = 0.1 * (range.second - range.first);

    if (at_start)
        return {range.first + cut, range.second};

    return {range.first, range.second - cut};
}

/// The parameters of a point of the unit square laid on the middle half of a surface.
static Point middle_uv(const NurbsSurface& surface, double x, double y) {
    const std::pair<double, double> u = surface.domain(0);
    const std::pair<double, double> v = surface.domain(1);

    return Point(
        u.first + (u.second - u.first) * (0.25 + 0.5 * x),
        v.first + (v.second - v.first) * (0.25 + 0.5 * y),
        0.0
    );
}

/// The point of a surface at the parameters `uv`.
static Point lifted(const NurbsSurface& surface, const Point& uv) {
    return surface.point_at(uv[0], uv[1]);
}

/// Vertices far from their edges' ends, but inside their tolerance, leave the trims as they are.
MINI_TEST("BRep", "Face Meshes Loose Vertex") {
    // using laika_cpp::BRep;
    // using laika_cpp::Curve;
    // using laika_cpp::Mesh;
    // using laika_cpp::Point;

    BRep box = BRep::create_box(1.0, 1.0, 1.0);
    BRepVertex& corner = box.m_vertices[0];
    corner.point = Point(corner.point[0] * 1.2, corner.point[1] * 1.4, corner.point[2] * 1.6);
    corner.tolerance = 0.5;

    for (const Mesh& m : box.face_meshes())
        MINI_CHECK(std::abs(m.area() - 1.0) < 1e-9);

    MINI_CHECK(box.mesh().is_closed());

    for (BRepEdge& e : box.m_edges) {
        if (e.start_vertex != 0 && e.end_vertex != 0)
            continue;

        e.range = shortened(box.m_curves_3d[e.curve_3d_index].domain(), e.start_vertex == 0);

        for (BRepCurveOnSurface& use : e.pcurves)
            use.range = shortened(
                box.m_curves_2d[use.curve_2d_index].domain(),
                e.start_vertex == 0
            );

        break;
    }

    double area = 0.0;

    for (const Mesh& m : box.face_meshes())
        area += m.area();

    MINI_CHECK(area > 6.0);
    MINI_CHECK(area < 6.1);
    MINI_CHECK(box.mesh().is_closed());

    BRep sheet;
    const int plane = sheet.add_surface(BRep::create_box(2.0, 2.0, 2.0).as_nurbs().m_surfaces[0]);
    const NurbsSurface patch = sheet.m_surfaces[plane].nurbs();
    const std::array<Point, 4> vertices = {
        middle_uv(patch, 0, 0),
        middle_uv(patch, 1.03, -0.03),
        middle_uv(patch, 1, 1),
        middle_uv(patch, 0, 1)
    };
    const std::array<std::array<Point, 2>, 4> lines = {
        {
            {middle_uv(patch, 0, 0), middle_uv(patch, 1.02, 0)},
            {middle_uv(patch, 1, -0.02), middle_uv(patch, 1, 1)},
            {middle_uv(patch, 1, 1), middle_uv(patch, 0, 1)},
            {middle_uv(patch, 0, 1), middle_uv(patch, 0, 0)}
        }
    };
    std::vector<BRepRef> wire;

    for (const Point& v : vertices)
        sheet.add_vertex(lifted(patch, v), 0.05);

    for (int k = 0; k < 4; ++k) {
        const int edge = sheet.add_edge(
            sheet.add_curve_3d(
                Curve::line(lifted(patch, lines[k][0]), lifted(patch, lines[k][1]))
            ),
            k,
            (k + 1) % 4,
            1e-7
        );
        sheet.add_pcurve(
            edge,
            plane,
            sheet.add_curve_2d(
                Curve2d::line(
                    lines[k][0][0],
                    lines[k][0][1],
                    lines[k][1][0],
                    lines[k][1][1]
                )
            )
        );
        wire.push_back({edge, BRepOrientation::Forward});
    }

    sheet.add_face(plane, {{sheet.add_wire(wire), BRepOrientation::Forward}});

    MINI_CHECK(std::abs(sheet.face_meshes()[0].area() - 1.0) < 1e-3);

    const int bridge = sheet.add_edge(
        -1,
        1,
        1,
        1e-7
    );
    sheet.m_edges[bridge].degenerated = true;
    sheet.add_pcurve(
        bridge,
        plane,
        sheet.add_curve_2d(
            Curve2d::line(
                lines[0][1][0],
                lines[0][1][1],
                lines[1][0][0],
                lines[1][0][1]
            )
        )
    );
    wire.insert(wire.begin() + 1, {bridge, BRepOrientation::Forward});
    sheet.m_wires[0].edges = wire;

    MINI_CHECK(std::abs(sheet.face_meshes()[0].area() - 1.0) < 1e-3);
}

/// The parameters of a point of the rectangle from (-1, -1.5) to (2, 1.5) a surface covers.
static Point flat_uv(const NurbsSurface& surface, const Point& p) {
    const std::pair<double, double> u = surface.domain(0);
    const std::pair<double, double> v = surface.domain(1);

    return Point(
        u.first + (u.second - u.first) * (p[0] + 1.0) / 3.0,
        v.first + (v.second - v.first) * (p[1] + 1.5) / 3.0,
        0.0
    );
}

/// The closest points of an edge running to and fro fold back; its parameters do not.
MINI_TEST("BRep", "Face Meshes Loose Edge") {
    // using laika_cpp::BRep;
    // using laika_cpp::Curve2d;
    // using laika_cpp::Mesh;
    // using laika_cpp::NurbsCurve;
    // using laika_cpp::NurbsSurface;

    std::vector<Point> flat;
    std::vector<Point> bumped;

    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            flat.push_back(Point(1.5 * i - 1.0, 1.5 * j - 1.5, 0.0));
            bumped.push_back(flat.back());
        }

    bumped[4][2] = 0.2;

    BRep b;
    const std::array<int, 2> surfaces = {
        b.add_surface(
            NurbsSurface::create(
                false,
                false,
                2,
                2,
                3,
                3,
                flat
            )
        ),
        b.add_surface(
            NurbsSurface::create(
                false,
                false,
                2,
                2,
                3,
                3,
                bumped
            )
        )
    };
    const NurbsSurface surface = b.m_surfaces[surfaces[1]].nurbs();
    const std::vector<Point> wave =
        {Point(0, 0, 0), Point(1.5, 0.6, 0), Point(-0.5, -0.6, 0), Point(1, 0, 0)};
    const std::vector<Point> corners = {
        Point(0, 0, 0),
        Point(1, 0, 0),
        Point(1, 1, 0),
        Point(0, 1, 0),
        Point(0, -1, 0),
        Point(1, -1, 0)
    };

    for (const Point& p : corners)
        b.add_vertex(p, 0.2);

    const int shared = b.add_edge(
        b.add_curve_3d(NurbsCurve::create(false, 3, wave)),
        0,
        1,
        0.5
    );
    const std::vector<Point> wave_uv = {
        flat_uv(surface, wave[0]),
        flat_uv(surface, wave[1]),
        flat_uv(surface, wave[2]),
        flat_uv(surface, wave[3])
    };
    b.add_pcurve(
        shared,
        surfaces[0],
        b.add_curve_2d(Curve2d(NurbsCurve::create(false, 3, wave_uv)))
    );
    b.add_pcurve(
        shared,
        surfaces[1],
        b.add_curve_2d(
            Curve2d::line(
                flat_uv(surface, wave[0])[0],
                flat_uv(surface, wave[0])[1],
                flat_uv(surface, wave[3])[0],
                flat_uv(surface, wave[3])[1]
            )
        )
    );
    const std::array<std::array<int, 4>, 2> rings = {{{1, 2, 3, 0}, {0, 4, 5, 1}}};

    for (int f = 0; f < 2; ++f) {
        std::vector<BRepRef> wire = {{shared, orientation_of(f == 0)}};

        for (int k = 0; k < 3; ++k) {
            const Point& p = corners[rings[f][k]];
            const Point& q = corners[rings[f][k + 1]];
            wire.push_back({
                b.add_edge(
                    b.add_curve_3d(Curve::line(p, q)),
                    rings[f][k],
                    rings[f][k + 1],
                    0.2
                ),
                BRepOrientation::Forward
            });
            b.add_pcurve(
                wire.back().index,
                surfaces[f],
                b.add_curve_2d(
                    Curve2d::line(
                        flat_uv(surface, p)[0],
                        flat_uv(surface, p)[1],
                        flat_uv(surface, q)[0],
                        flat_uv(surface, q)[1]
                    )
                )
            );
        }

        b.add_face(surfaces[f], {{b.add_wire(wire), BRepOrientation::Forward}});
    }

    const std::vector<Mesh> meshes = b.face_meshes();

    MINI_CHECK(std::abs(meshes[0].area() - 1.0) < 1e-2);
    MINI_CHECK(std::abs(meshes[1].area() - 1.0) < 0.25);
}

/// Add a straight edge between two vertices, with its pcurve from `from` to `to`.
static BRepRef add_side(
    BRep& b,
    int surface,
    const std::array<int, 2>& ends,
    const std::array<double, 2>& from,
    const std::array<double, 2>& to
) {
    const Curve line = Curve::line(b.m_vertices[ends[0]].point, b.m_vertices[ends[1]].point);
    const int edge = b.add_edge(
        b.add_curve_3d(line),
        ends[0],
        ends[1],
        1e-7
    );
    const Curve2d pcurve = Curve2d::line(
        from[0],
        from[1],
        to[0],
        to[1]
    );
    b.add_pcurve(edge, surface, b.add_curve_2d(pcurve));

    return {edge, BRepOrientation::Forward};
}

/// One face keeps its trim over the bridged gap, the other caps its chord to the bridge.
MINI_TEST("BRep", "Face Meshes Degenerated Bridge") {
    BRep b;
    const int s0 = b.add_surface(
        NurbsSurface::create(
            false,
            false,
            2,
            1,
            3,
            2,
            {
                Point(0, 0, 0),
                Point(0, 1, 0),
                Point(0.5, -0.4, 0),
                Point(0.5, 1, 0),
                Point(1, 0, 0),
                Point(1, 1, 0)
            }
        )
    );
    const int s1 = b.add_surface(
        NurbsSurface::create(
            false,
            false,
            1,
            1,
            2,
            2,
            {Point(0, 0, -1), Point(0, 0, 0), Point(1, 0, -1), Point(1, 0, 0)}
        )
    );
    const NurbsSurface& top = b.m_surfaces[s0].nurbs();
    const NurbsSurface& wall = b.m_surfaces[s1].nurbs();
    const std::pair<double, double> domain_u = top.domain(0);
    const double u0 = domain_u.first;
    const double u1 = domain_u.second;
    const std::pair<double, double> domain_v = top.domain(1);
    const double v0 = domain_v.first;
    const double v1 = domain_v.second;
    const std::pair<double, double> domain_w = wall.domain(0);
    const double w0 = domain_w.first;
    const double w1 = domain_w.second;
    const std::pair<double, double> domain_z = wall.domain(1);
    const double z0 = domain_z.first;
    const double z1 = domain_z.second;
    const double uc = u0 + 0.6 * (u1 - u0);
    const double wc = w0 + 0.6 * (w1 - w0);
    const std::array<Point, 6> pts = {
        Point(0, 0, 0),
        Point(1, 0, 0),
        Point(1, 1, 0),
        Point(0, 1, 0),
        Point(0, 0, -1),
        Point(1, 0, -1)
    };

    for (size_t i = 0; i < pts.size(); ++i)
        b.add_vertex(pts[i], 1e-7);

    b.m_vertices[0].tolerance = 0.7;

    const int deg = b.add_edge(
        -1,
        0,
        0,
        1e-7
    );
    b.m_edges[deg].degenerated = true;
    b.add_pcurve(
        deg,
        s0,
        b.add_curve_2d(
            Curve2d::line(
                u0,
                v0,
                uc,
                v0
            )
        )
    );

    const int shared = b.add_edge(
        b.add_curve_3d(Curve::line(top.point_at(uc, v0), pts[1])),
        0,
        1,
        0.1
    );
    b.add_pcurve(
        shared,
        s0,
        b.add_curve_2d(
            Curve2d::line(
                uc,
                v0,
                u1,
                v0
            )
        )
    );
    b.add_pcurve(
        shared,
        s1,
        b.add_curve_2d(
            Curve2d::line(
                wc,
                z1,
                w1,
                z1
            )
        )
    );

    b.add_face(
        s0,
        {{
            b.add_wire({
                {deg, BRepOrientation::Forward},
                {shared, BRepOrientation::Forward},
                add_side(
                    b,
                    s0,
                    {1, 2},
                    {u1, v0},
                    {u1, v1}
                ),
                add_side(
                    b,
                    s0,
                    {2, 3},
                    {u1, v1},
                    {u0, v1}
                ),
                add_side(
                    b,
                    s0,
                    {3, 0},
                    {u0, v1},
                    {u0, v0}
                )
            }),
            BRepOrientation::Forward
        }}
    );
    b.add_face(
        s1,
        {{
            b.add_wire({
                add_side(
                    b,
                    s1,
                    {0, 4},
                    {w0, z1},
                    {w0, z0}
                ),
                add_side(
                    b,
                    s1,
                    {4, 5},
                    {w0, z0},
                    {w1, z0}
                ),
                add_side(
                    b,
                    s1,
                    {5, 1},
                    {w1, z0},
                    {w1, z1}
                ),
                {shared, BRepOrientation::Reversed}
            }),
            BRepOrientation::Forward
        }}
    );

    const std::vector<Mesh> meshes = b.face_meshes();

    MINI_CHECK(std::abs(meshes[0].area() - 17.0 / 15.0) < 5e-3);

    const std::pair<std::vector<Point>, std::vector<std::vector<size_t>>> faceted =
        b.mesh().to_vertices_and_faces();
    const std::vector<Point>& vs = faceted.first;
    const std::vector<std::vector<size_t>>& fs = faceted.second;
    std::map<std::array<double, 3>, size_t> id;

    for (const Point& p : vs)
        id.emplace(std::array<double, 3>{p[0], p[1], p[2]}, id.size());

    std::set<std::pair<size_t, size_t>> he;

    for (const std::vector<size_t>& f : fs)
        for (size_t k = 0; k < f.size(); ++k)
            he.insert({
                id[{vs[f[k]][0], vs[f[k]][1], vs[f[k]][2]}],
                id[{
                    vs[f[(k + 1) % f.size()]][0],
                    vs[f[(k + 1) % f.size()]][1],
                    vs[f[(k + 1) % f.size()]][2]
                }]
            });

    int open_seam = 0;

    for (const std::pair<size_t, size_t>& halfedge : he) {
        const size_t u = halfedge.first;
        const size_t v = halfedge.second;

        if (!he.count({v, u}))
            for (const Point& p : vs)
                if (id[{p[0], p[1], p[2]}] == u && p[1] < -1e-6)
                    ++open_seam;
    }

    MINI_CHECK(open_seam == 0);
}

MINI_TEST("BRep", "Face Polylines Box") {
    // using laika_cpp::BRep;
    // using laika_cpp::Polyline;
    // using laika_cpp::Plane;
    // using laika_cpp::Vector;

    const BRep b = BRep::create_box(2.0, 2.0, 2.0);
    const std::vector<Polyline> pls = b.face_polylines();
    const std::vector<Plane> pls_planes = b.face_planes();

    MINI_CHECK(pls.size() == 6);
    MINI_CHECK(pls_planes.size() == pls.size());

    bool seen[3][2] = {{false, false}, {false, false}, {false, false}};

    for (size_t fi = 0; fi < pls.size(); ++fi) {
        const Polyline& p = pls[fi];
        const Plane& pl = pls_planes[fi];

        MINI_CHECK(p.point_count() == 5);
        MINI_CHECK(p.get_point(0) == p.get_point(4));

        int axis = -1;
        double sign = 0.0;

        for (int a = 0; a < 3; ++a) {
            bool constant = true;

            for (size_t i = 1; i < p.point_count(); ++i)
                if (std::fabs(p.get_point(i)[a] - p.get_point(0)[a]) > 1e-9) {
                    constant = false;
                    break;
                }

            if (constant && std::fabs(std::fabs(p.get_point(0)[a]) - 1.0) < 1e-9) {
                axis = a;

                if (p.get_point(0)[a] > 0)
                    sign = 1.0;
                else
                    sign = -1.0;

                break;
            }
        }

        MINI_CHECK(axis >= 0);
        MINI_CHECK(std::fabs(pl.origin()[axis] - sign) < 1e-9);

        const Vector& n = pl.z_axis();

        MINI_CHECK(std::fabs(std::fabs(n[axis]) - 1.0) < 1e-6);

        for (int a2 = 0; a2 < 3; ++a2)
            if (a2 != axis)
                MINI_CHECK(std::fabs(n[a2]) < 1e-6);

        int normal_sign;

        if (n[axis] > 0.0)
            normal_sign = 1;
        else
            normal_sign = 0;

        MINI_CHECK(!seen[axis][normal_sign]);

        seen[axis][normal_sign] = true;
    }

    for (int a = 0; a < 3; ++a)
        for (int s = 0; s < 2; ++s)
            MINI_CHECK(seen[a][s]);
}

MINI_TEST("BRep", "Face Polylines Cylinder Caps Only") {
    // using laika_cpp::BRep;

    const BRep b = BRep::create_cylinder(1.0, 4.0);

    MINI_CHECK(b.face_count() == 3);
    MINI_CHECK(b.face_polylines().size() == 2);
    MINI_CHECK(b.face_planes().size() == 2);
}

MINI_TEST("BRep", "Face Polylines Ignores Holes") {
    // using laika_cpp::BRep;
    // using laika_cpp::Polyline;
    // using laika_cpp::Point;

    const BRep b = BRep::create_block_with_hole(
        4.0,
        4.0,
        2.0,
        1.0
    );
    const std::vector<Polyline> pls = b.face_polylines();

    MINI_CHECK(pls.size() == 6);
    MINI_CHECK(pls.size() == b.face_planes().size());

    for (const Polyline& p : pls) {
        MINI_CHECK(p.point_count() == 5);

        for (size_t i = 0; i < p.point_count(); ++i) {
            const Point pt = p.get_point(i);
            const bool on_bounds = std::fabs(std::fabs(pt[0]) - 2.0) < 1e-6 ||
                std::fabs(std::fabs(pt[1]) - 2.0) < 1e-6 ||
                std::fabs(std::fabs(pt[2]) - 1.0) < 1e-6;
            MINI_CHECK(on_bounds);

            const double radius_to_z_axis = std::sqrt(pt[0] * pt[0] + pt[1] * pt[1]);

            MINI_CHECK(radius_to_z_axis > 1.0 + 1e-6);
        }
    }
}

MINI_TEST("BRep", "Face Polylines No Planar Faces") {
    // using laika_cpp::BRep;

    const BRep b = BRep::create_sphere(1.0);

    MINI_CHECK(b.face_polylines().empty());
    MINI_CHECK(b.face_planes().empty());
}

MINI_TEST("BRep", "Face Planes Reversed Flip") {
    // using laika_cpp::BRep;
    // using laika_cpp::BRepOrientation;
    // using laika_cpp::Plane;
    // using laika_cpp::Vector;

    BRep b;
    const int fi_forward = build_quad_face(b);
    b.add_shell({{fi_forward, BRepOrientation::Forward}});
    const int fi_reversed = build_quad_face(b);
    b.add_shell({{fi_reversed, BRepOrientation::Reversed}});

    MINI_CHECK(b.face_orientation(fi_forward) == BRepOrientation::Forward);
    MINI_CHECK(b.face_orientation(fi_reversed) == BRepOrientation::Reversed);

    const std::vector<Plane> planes = b.face_planes();

    MINI_CHECK(planes.size() == 2);

    const Vector& n_forward = planes[0].z_axis();
    const Vector& n_reversed = planes[1].z_axis();

    MINI_CHECK(std::fabs(n_forward[0] + n_reversed[0]) < 1e-9);
    MINI_CHECK(std::fabs(n_forward[1] + n_reversed[1]) < 1e-9);
    MINI_CHECK(std::fabs(n_forward[2] + n_reversed[2]) < 1e-9);
}

MINI_TEST("BRep", "Face Planes Point Outward") {
    // using laika_cpp::BRep;
    // using laika_cpp::Plane;
    // using laika_cpp::Point;
    // using laika_cpp::Vector;

    const BRep box = BRep::create_box(2.0, 2.0, 2.0);
    const std::vector<Plane> box_planes = box.face_planes();

    MINI_CHECK(box_planes.size() == 6);

    for (const Plane& pl : box_planes) {
        const Point& o = pl.origin();
        const Vector& n = pl.z_axis();
        const double d = o[0] * n[0] + o[1] * n[1] + o[2] * n[2];

        MINI_CHECK(d > 0.0);
    }

    const BRep cyl = BRep::create_cylinder(1.0, 4.0);
    const std::vector<Plane> cyl_planes = cyl.face_planes();

    MINI_CHECK(cyl_planes.size() == 2);

    for (const Plane& pl : cyl_planes) {
        const Point& o = pl.origin();
        const Vector& n = pl.z_axis();
        const double mid_z = 2.0;

        MINI_CHECK((o[2] - mid_z) * n[2] > 0.0);
    }
}

MINI_TEST("BRep", "Face Planes Outward Block With Hole") {
    // using laika_cpp::BRep;
    // using laika_cpp::Point;
    // using laika_cpp::Plane;
    // using laika_cpp::Vector;

    const BRep b = BRep::create_block_with_hole(
        4.0,
        4.0,
        2.0,
        1.0
    );

    MINI_CHECK(b.is_solid());

    const Point solid_centroid = Point::centroid(b.vertex_points());
    const std::vector<Plane> planes = b.face_planes();

    MINI_CHECK(planes.size() == 6);

    for (const Plane& pl : planes) {
        const Point& o = pl.origin();
        const Vector& n = pl.z_axis();
        const double d = (o[0] - solid_centroid[0]) * n[0] + (o[1] - solid_centroid[1]) * n[1] +
            (o[2] - solid_centroid[2]) * n[2];
        MINI_CHECK(d > 0.0);
    }
}

MINI_TEST("BRep", "Face Planes Outward Under Mirrored Winding") {
    // using laika_cpp::BRep;
    // using laika_cpp::BRepOrientation;
    // using laika_cpp::Point;
    // using laika_cpp::Xform;
    // using laika_cpp::Polyline;
    // using laika_cpp::Plane;
    // using laika_cpp::Vector;
    // using laika_cpp::BRepRef;
    // using laika_cpp::BRepEdge;

    const Xform mirror = Xform::scale_xyz(-1.0, 1.0, 1.0);
    const BRep b = BRep::create_box(2.0, 2.0, 2.0).transformed(mirror);

    MINI_CHECK(b.is_solid());

    const std::vector<Polyline> pls = b.face_polylines();
    const std::vector<Plane> planes = b.face_planes();

    MINI_CHECK(pls.size() == 6);
    MINI_CHECK(planes.size() == 6);

    const Point solid_centroid = Point::centroid(b.vertex_points());

    for (size_t fi = 0; fi < pls.size(); ++fi) {
        const Point& o = planes[fi].origin();
        const Vector& n = planes[fi].z_axis();
        const double d = (o[0] - solid_centroid[0]) * n[0] + (o[1] - solid_centroid[1]) * n[1] +
            (o[2] - solid_centroid[2]) * n[2];
        MINI_CHECK(d > 0.0);

        std::vector<Point> expected;

        for (const BRepRef& er : b.wire_edges(b.m_faces[(int)fi].wires[0])) {
            const BRepEdge& edge = b.m_edges[er.index];
            const bool reversed = (er.orientation == BRepOrientation::Reversed);
            int start;

            if (reversed)
                start = edge.end_vertex;
            else
                start = edge.start_vertex;

            expected.push_back(b.m_vertices[start].point);
        }

        expected.push_back(expected.front());

        const std::vector<Point> actual = pls[fi].get_points();

        MINI_CHECK(actual.size() == expected.size());

        for (size_t k = 0; k < actual.size(); ++k)
            MINI_CHECK(actual[k] == expected[k]);
    }
}

MINI_TEST("BRep", "Is Visible Round Trip") {
    // using laika_cpp::BRep;

    BRep hidden = BRep::create_box(1.0, 1.0, 1.0);

    MINI_CHECK(hidden.is_visible);

    hidden.is_visible = false;
    const BRep json = BRep::file_json_loads(hidden.file_json_dumps());
    const BRep proto = BRep::pb_loads(hidden.pb_dumps());

    MINI_CHECK(!json.is_visible);
    MINI_CHECK(!proto.is_visible);
}

MINI_TEST("BRep", "Is Locked Round Trip") {
    // using laika_cpp::BRep;

    BRep locked = BRep::create_box(1.0, 1.0, 1.0);

    MINI_CHECK(!locked.is_locked);

    locked.is_locked = true;
    const BRep json = BRep::file_json_loads(locked.file_json_dumps());
    const BRep proto = BRep::pb_loads(locked.pb_dumps());

    MINI_CHECK(json.is_locked);
    MINI_CHECK(proto.is_locked);
}

/// The corners of this outline average to a normal against its winding.
MINI_TEST("BRep", "From Polylines Concave Outline Runs Counter Clockwise In Its Patch") {
    const std::vector<Point> outline = {
        Point(42, 96, 0),    Point(60, 96, 0),   Point(60, 112, 0),   Point(-60, 112, 0),
        Point(-60, 96, 0),   Point(-42, 96, 0),  Point(-42, 42, 0),   Point(-96, 42, 0),
        Point(-96, 60, 0),   Point(-112, 60, 0), Point(-112, -60, 0), Point(-96, -60, 0),
        Point(-96, -42, 0),  Point(-42, -42, 0), Point(-42, -96, 0),  Point(-60, -96, 0),
        Point(-60, -112, 0), Point(60, -112, 0), Point(60, -96, 0),   Point(42, -96, 0),
        Point(42, -42, 0),   Point(96, -42, 0),  Point(96, -60, 0),   Point(112, -60, 0),
        Point(112, 60, 0),   Point(96, 60, 0),   Point(96, 42, 0),    Point(42, 42, 0)
    };

    for (const bool reversed : {false, true}) {
        std::vector<Point> points = outline;

        if (reversed)
            std::reverse(points.begin(), points.end());

        points.push_back(points.front());
        const BRep brep = BRep::from_polylines({Polyline(points)});
        double area = 0.0;

        for (const BRepRef& use : brep.wire_edges(brep.m_faces[0].wires[0])) {
            NurbsCurve pcurve = brep.m_curves_2d[brep.pcurve_index(use.index, 0, use.orientation)]
                .nurbs();

            if (use.orientation == BRepOrientation::Reversed)
                MINI_CHECK(pcurve.reverse());

            const Point a = pcurve.point_at_start();
            const Point b = pcurve.point_at_end();
            area += a[0] * b[1] - a[1] * b[0];
        }

        MINI_CHECK(area > 0.0);
    }
}

/// Two corners a millionth apart, as a polygon union rounded to six decimals leaves them.
MINI_TEST("BRep", "From Polylines Welds Near Corners Into One") {
    const std::vector<std::array<double, 2>> outline =
        {{0, 0}, {10, 0}, {10, 10}, {5.0000005, 10.0000004}, {5, 10}, {0, 10}};
    std::vector<Point> bottom;
    std::vector<Point> top;
    std::vector<Polyline> faces;

    for (const std::array<double, 2>& point : outline) {
        bottom.push_back(Point(point[0], point[1], 0));
        top.push_back(Point(point[0], point[1], 5));
    }

    bottom.push_back(bottom.front());
    top.push_back(top.front());
    faces.emplace_back(bottom);
    faces.emplace_back(top);

    for (size_t i = 0; i + 1 < bottom.size(); ++i)
        faces.emplace_back(
            std::vector<Point>{bottom[i], bottom[i + 1], top[i + 1], top[i], bottom[i]}
        );

    const BRep brep = BRep::from_polylines(faces);

    MINI_CHECK(brep.is_solid());
    MINI_CHECK(brep.face_count() == 7);
    MINI_CHECK(std::abs(brep.volume_exact() - 500.0) < 1e-3);
}

/// Corners 140 m out are rounded at the size of their coordinates and still give planes.
MINI_TEST("BRep", "From Polylines Small Faces Far From The Origin Are Planes") {
    const Point o(18623.4, 137363.7, 11097.2);
    const Vector u = Vector(1, 2, 3).normalized();
    const Vector v = u.cross(Vector(0, 0, 1)).normalized();
    const Vector w = u.cross(v);
    std::vector<Point> c;

    for (const std::array<double, 3>& k : std::vector<std::array<double, 3>>{
        {0, 0, 0},
        {2, 0, 0},
        {2, 0.1, 0},
        {0, 0.1, 0},
        {0, 0, 0.05},
        {2, 0, 0.05},
        {2, 0.1, 0.05},
        {0, 0.1, 0.05}
    })
        c.push_back(o + u * k[0] + v * k[1] + w * k[2]);

    std::vector<Polyline> faces;

    for (const std::array<int, 4>& f : std::vector<std::array<int, 4>>{
        {0, 3, 2, 1},
        {4, 5, 6, 7},
        {0, 1, 5, 4},
        {1, 2, 6, 5},
        {2, 3, 7, 6},
        {3, 0, 4, 7}
    })
        faces.emplace_back(std::vector<Point>{c[f[0]], c[f[1]], c[f[2]], c[f[3]], c[f[0]]});

    const BRep brep = BRep::from_polylines(faces);

    MINI_CHECK(brep.is_solid());

    for (const BRepFace& face : brep.m_faces)
        MINI_CHECK(brep.m_surfaces[face.surface_index].kind() == Surface::Kind::Plane);

    MINI_CHECK(std::abs(std::abs(brep.volume_exact()) - 0.01) < 1e-6);
}

/// A line three times as long over [0, 3], the given one its middle third.
static NurbsCurve tripled(const NurbsCurve& c) {
    const Point a = c.point_at_start();
    const Point b = c.point_at_end();
    NurbsCurve line = NurbsCurve::create(false, 1, {a + (a - b), b + (b - a)});
    line.set_domain(0.0, 3.0);

    return line;
}

/// Every edge and pcurve lies on a line three times as long.
MINI_TEST("BRep", "Edge Ranges") {
    const BRep box = BRep::create_box(2, 2, 2);
    BRep shared = box;

    for (BRepEdge& e : shared.m_edges) {
        e.curve_3d_index = shared.add_curve_3d(tripled(box.m_curves_3d[e.curve_3d_index].nurbs()));
        e.range = {1.0, 2.0};

        for (BRepCurveOnSurface& pc : e.pcurves) {
            pc.curve_2d_index = shared.add_curve_2d(
                tripled(box.m_curves_2d[pc.curve_2d_index].nurbs())
            );
            pc.range = {1.0, 2.0};
        }
    }

    MINI_CHECK(!box.has_ranges());
    MINI_CHECK(shared.has_ranges());
    MINI_CHECK(box.edge_range(0) == box.m_curves_3d[box.m_edges[0].curve_3d_index].domain());
    MINI_CHECK(shared.edge_range(0) == std::make_pair(1.0, 2.0));
    MINI_CHECK(shared.pcurve_range(shared.m_edges[0].pcurves[0]) == std::make_pair(1.0, 2.0));

    for (int e = 0; e < shared.edge_count(); ++e) {
        const NurbsCurve part = shared.edge_nurbs(e);

        MINI_CHECK(part.domain() == std::make_pair(1.0, 2.0));
        MINI_CHECK(
            part.point_at_start().distance(
                shared.m_vertices[shared.m_edges[e].start_vertex].point
            ) < 1e-12
        );
        MINI_CHECK(
            part.point_at_end().distance(shared.m_vertices[shared.m_edges[e].end_vertex].point) <
                1e-12
        );

        const NurbsCurve uv = shared.pcurve_nurbs(shared.m_edges[e].pcurves[0]);

        MINI_CHECK(
            uv.point_at_start().distance(
                box.m_curves_2d[box.m_edges[e].pcurves[0].curve_2d_index].nurbs().point_at_start()
            ) < 1e-12
        );
    }

    const BRep plain = shared.unshared();

    MINI_CHECK(!plain.has_ranges());
    MINI_CHECK(plain.edge_count() == shared.edge_count());
    MINI_CHECK(plain.is_valid());
    MINI_CHECK(plain.is_solid());
    MINI_CHECK(shared.is_valid());
    MINI_CHECK(shared.is_solid());
    MINI_CHECK(std::abs(shared.volume_exact() - 8.0) < 1e-9);
    MINI_CHECK(std::abs(shared.volume() - 8.0) < 1e-9);
    MINI_CHECK(std::abs(shared.mesh().volume() - 8.0) < 1e-9);

    const BRep cut = shared.boolean_difference(BRep::create_box(1, 1, 4));

    MINI_CHECK(cut.is_solid());
    MINI_CHECK(std::abs(cut.volume_exact() - 6.0) < 1e-9);

    const BRep loaded = BRep::jsonload(nlohmann::json::parse(shared.jsondump().dump()));

    MINI_CHECK(loaded.has_ranges());
    MINI_CHECK(loaded.m_edges[3].range == shared.m_edges[3].range);
    MINI_CHECK(loaded.m_edges[3].pcurves[1].range == shared.m_edges[3].pcurves[1].range);
    MINI_CHECK(std::abs(loaded.volume_exact() - 8.0) < 1e-9);
    MINI_CHECK(!BRep::jsonload(nlohmann::json::parse(box.jsondump().dump())).has_ranges());
    MINI_CHECK(!box.jsondump().dump().contains("range"));

    const BRep restored = BRep::pb_loads(shared.pb_dumps());

    MINI_CHECK(restored.has_ranges());
    MINI_CHECK(restored.m_edges[3].pcurves[1].range == shared.m_edges[3].pcurves[1].range);
    MINI_CHECK(std::abs(restored.volume_exact() - 8.0) < 1e-9);
}

/// The edge rises 2.2e-5 over a small part of its length, and its pcurve with it.
MINI_TEST("BRep", "As NURBS Keeps A Narrow Rise Of An Edge On A Plane") {
    for (double width : {0.0005, 0.03}) {
        NurbsCurve top = NurbsCurve::create(
            false,
            3,
            {Point(5, 0, 0), Point(5, 6, 0), Point(-5, 6, 0), Point(-5, 0, 0)}
        );
        top.set_domain(0, 1);

        for (int k = -2; k <= 2; ++k)
            top.insert_nurbsknot(0.6 + width * k, 1);

        top.set_cv(4, top.get_cv(4) + Vector(0, 3.3e-5, 0));
        top.trim(0.15, 0.9);
        const Point a = top.point_at_start();
        const Point b = top.point_at_end();
        const Point c(b[0], 0.5, 0);
        const Point d(a[0], 0.5, 0);
        const Curve right = Curve::line(b, c);
        const Curve bottom = Curve::line(c, d);
        const BRep face = brep_sweep::face({Curve(top), right, bottom, Curve::line(d, a)});
        const BRep plain = face.as_nurbs();

        MINI_CHECK(plain.is_nurbs());
        MINI_CHECK(brep_check::check(plain).valid());

        for (int e = 0; e < plain.edge_count(); ++e)
            MINI_CHECK(brep_check::deviation(plain, e, 4096) < 1e-9);
    }
}

/// The distance of a pcurve on its surface from its edge at a share of their ranges.
static double share_gap(
    const Surface& surface,
    const Curve& world,
    const Curve2d& pcurve,
    double share
) {
    const std::pair<double, double> range = world.domain();
    const std::pair<double, double> image = pcurve.domain();
    const Point uv = pcurve.point_at(image.first + share * (image.second - image.first));
    const Point point = world.point_at(range.first + share * (range.second - range.first));

    return surface.point_at(uv[0], uv[1]).distance(point);
}

/// The same distance read as NURBS, both curves at one parameter.
static double nurbs_share_gap(
    const Surface& surface,
    const Curve& world,
    const Curve2d& pcurve,
    double share
) {
    const std::pair<double, double> range = world.domain();
    const double t = range.first + share * (range.second - range.first);
    const Point uv = pcurve.nurbs().point_at(t);

    return surface.nurbs().point_at(uv[0], uv[1]).distance(world.nurbs().point_at(t));
}

/// The largest distance of a pcurve on its surface from its edge at five shares.
static double pcurve_gap(const BRep& b, bool as_nurbs) {
    double worst = 0.0;

    for (int e = 0; e < b.edge_count(); ++e) {
        if (b.m_edges[e].degenerated)
            continue;

        const Curve world = b.edge_curve(e);

        for (const BRepCurveOnSurface& use : b.m_edges[e].pcurves)
            for (bool second : {false, true}) {
                if (second && use.curve_2d_index_2 < 0)
                    continue;

                const Curve2d pcurve = b.pcurve(use, second);
                const Surface& surface = b.m_surfaces[use.surface_index];

                for (double share : {0.0, 0.17, 0.5, 0.83, 1.0}) {
                    double gap;

                    if (as_nurbs)
                        gap = nurbs_share_gap(
                            surface,
                            world,
                            pcurve,
                            share
                        );
                    else
                        gap = share_gap(
                            surface,
                            world,
                            pcurve,
                            share
                        );

                    worst = std::max(worst, gap);
                }
            }
    }

    return worst;
}

/// Lay a pcurve on a longer line and keep its part as the range.
static void widen(BRep& b, int& index, std::array<double, 2>& range) {
    const Curve2d pcurve = b.m_curves_2d[index];
    Curve2d wide = pcurve;
    wide.set_domain(pcurve.domain().first - 0.5, pcurve.domain().second + 2.0);
    index = b.add_curve_2d(wide);
    range = {pcurve.domain().first, pcurve.domain().second};
}

/// At one share of the range the surface at the pcurve is the 3D curve, also as NURBS.
MINI_TEST("BRep", "Analytic Primitives") {
    const std::vector<std::pair<BRep, double>> solids = {
        {BRep::create_box(2, 3, 4), 24.0},
        {BRep::create_cylinder(1.5, 4), Tolerance::PI * 9.0},
        {BRep::create_cone(1.5, 4), Tolerance::PI * 3.0},
        {BRep::create_frustum(2, 1, 3), Tolerance::PI * 7.0},
        {BRep::create_sphere(1.5), Tolerance::PI * 4.5},
        {BRep::create_torus(3, 1), 6.0 * Tolerance::PI * Tolerance::PI},
        {BRep::create_pyramid(2, 3), 4.0},
        {
            BRep::create_block_with_hole(
                4,
                4,
                2,
                1
            ),
            32.0 - 2.0 * Tolerance::PI
        }
    };
    const Xform move = Xform::translation(3, -2, 5) * Xform::rotation_z(0.7) *
        Xform::rotation_x(0.4) * Xform::scale_xyz(2, 2, 2);

    for (const std::pair<BRep, double>& entry : solids) {
        const BRep& solid = entry.first;
        const double volume = entry.second;

        MINI_CHECK(!solid.is_nurbs());

        for (const Surface& s : solid.m_surfaces)
            MINI_CHECK(s.kind() != Surface::Kind::Nurbs);

        for (const Curve& c : solid.m_curves_3d)
            MINI_CHECK(c.kind() == Curve::Kind::Line || c.kind() == Curve::Kind::Circle);

        for (const Curve2d& c : solid.m_curves_2d)
            MINI_CHECK(c.kind() == Curve::Kind::Line || c.kind() == Curve::Kind::Circle);

        MINI_CHECK(pcurve_gap(solid, false) < 1e-12);
        MINI_CHECK(solid.is_valid());
        MINI_CHECK(solid.is_solid());
        MINI_CHECK(std::abs(solid.volume_exact() - volume) < 1e-8);

        const BRep plain = solid.as_nurbs();

        MINI_CHECK(plain.is_nurbs());
        MINI_CHECK(plain.is_valid());
        MINI_CHECK(plain.is_solid());
        MINI_CHECK(pcurve_gap(plain, true) < 1e-12);
        MINI_CHECK(plain.face_count() == solid.face_count());
        MINI_CHECK(plain.edge_count() == solid.edge_count());
        MINI_CHECK(std::abs(plain.volume_exact() - volume) < 1e-8);

        const BRep moved = solid.transformed(move);

        MINI_CHECK(!moved.is_nurbs());
        MINI_CHECK(moved.m_surfaces[0].kind() == solid.m_surfaces[0].kind());
        MINI_CHECK(pcurve_gap(moved, false) < 1e-11);
        MINI_CHECK(moved.is_solid());
        MINI_CHECK(std::abs(moved.volume_exact() - 8.0 * volume) < 1e-7);

        const BRep mirrored = solid.transformed(Xform::scale_xyz(1, -1, 1));

        MINI_CHECK(mirrored.m_surfaces[0].kind() == solid.m_surfaces[0].kind());
        MINI_CHECK(pcurve_gap(mirrored, false) < 1e-12);

        const BRep stretched = solid.transformed(Xform::scale_xyz(1, 2, 1));

        MINI_CHECK(stretched.is_nurbs());
        MINI_CHECK(stretched.is_valid());
        MINI_CHECK(std::abs(stretched.volume_exact() - 2.0 * volume) < 1e-7);

        const BRep loaded = BRep::jsonload(nlohmann::json::parse(solid.jsondump().dump()));

        MINI_CHECK(loaded.m_surfaces.back().kind() == solid.m_surfaces.back().kind());
        MINI_CHECK(loaded.m_curves_2d.back().kind() == solid.m_curves_2d.back().kind());
        MINI_CHECK(pcurve_gap(loaded, false) < 1e-12);
        MINI_CHECK(std::abs(loaded.volume_exact() - volume) < 1e-8);
        MINI_CHECK(std::abs(BRep::pb_loads(solid.pb_dumps()).volume_exact() - volume) < 1e-8);
    }

    BRep shared = BRep::create_cylinder(1.5, 4);

    for (BRepEdge& e : shared.m_edges) {
        const Curve c = shared.m_curves_3d[e.curve_3d_index];
        Curve longer = c;
        longer.set_domain(c.domain().first - 1.0, c.domain().second + 1.0);
        e.curve_3d_index = shared.add_curve_3d(longer);
        e.range = {c.domain().first, c.domain().second};

        for (BRepCurveOnSurface& use : e.pcurves) {
            widen(shared, use.curve_2d_index, use.range);

            if (use.curve_2d_index_2 >= 0)
                widen(shared, use.curve_2d_index_2, use.range_2);
        }
    }

    MINI_CHECK(shared.has_ranges());
    MINI_CHECK(pcurve_gap(shared, false) < 1e-12);

    const BRep plain = shared.as_nurbs();

    MINI_CHECK(plain.is_nurbs());
    MINI_CHECK(plain.is_valid());
    MINI_CHECK(plain.is_solid());
    MINI_CHECK(pcurve_gap(plain, true) < 1e-12);
    MINI_CHECK(std::abs(plain.volume_exact() - Tolerance::PI * 9.0) < 1e-8);
    MINI_CHECK(
        std::abs(shared.transformed(move).volume_exact() - 8.0 * Tolerance::PI * 9.0) < 1e-7
    );
    MINI_CHECK(shared.point_at(0, 0.5 * Tolerance::PI, 1.0).distance(Point(0, 1.5, 1)) < 1e-12);
    MINI_CHECK(shared.normal_at(0, 0.5 * Tolerance::PI, 1.0).dot(Vector(0, 1, 0)) > 1.0 - 1e-12);

    BRep arc;
    const Curve ellipse = Curve::ellipse(
        Point(0, 0, 0),
        Vector(1, 0, 1e4),
        Vector(0, 1, 0),
        std::hypot(1.0, 1e4),
        1.0,
        0.5 * Tolerance::PI - 5e-5,
        0.5 * Tolerance::PI + 5e-5
    );
    const int edge = arc.add_edge(
        arc.add_curve_3d(ellipse),
        arc.add_vertex(ellipse.point_at(ellipse.domain().first)),
        arc.add_vertex(ellipse.point_at(ellipse.domain().second))
    );
    arc.add_pcurve(
        edge,
        arc.add_surface(
            Surface::cylinder(
                Point(0, 0, 0),
                Vector(0, 0, 1),
                Vector(1, 0, 0),
                1.0,
                {1.0, 2.5, -0.5, 0.5}
            )
        ),
        arc.add_curve_2d(
            Curve2d::line(
                ellipse.domain().first,
                0.5 + 5e-9,
                ellipse.domain().second,
                -0.5
            )
        )
    );

    MINI_CHECK(pcurve_gap(arc.as_nurbs(), true) < 1e-7);

    const BRep beside = bop::apply(
        BRep::create_cone(1.5, 4),
        BRep::create_box(2, 4, 10).transformed(Xform::translation(1.5, 0, 0)),
        bop::Operation::Intersection
    );

    MINI_CHECK(beside.is_solid());

    bool hyperbola = false;

    for (const Curve& c : beside.m_curves_3d)
        hyperbola = hyperbola || c.kind() == Curve::Kind::Hyperbola;

    MINI_CHECK(hyperbola);
    MINI_CHECK(pcurve_gap(beside.as_nurbs(), true) < 1e-7);

    BRep tol_solid = BRep::create_cylinder(2.0, 5.0);

    for (BRepVertex& v : tol_solid.m_vertices)
        v.tolerance = 5e-4;

    for (BRepEdge& e : tol_solid.m_edges)
        e.tolerance = 5e-4;

    for (BRepFace& f : tol_solid.m_faces)
        f.tolerance = 5e-4;

    for (double s : {1e-3, 1e3}) {
        const BRep scaled = tol_solid.transformed(Xform::scale_xyz(s, s, s));

        MINI_CHECK(scaled.is_valid());
        MINI_CHECK(scaled.is_solid());
        MINI_CHECK(std::abs(scaled.m_edges[0].tolerance - 5e-4 * s) < 1e-15 * s);
        MINI_CHECK(std::abs(scaled.volume_exact() / (s * s * s) - Tolerance::PI * 20.0) < 1e-6);
    }
}

/// The pcurve follows the curve parameter by parameter, as a line's or an ellipse's does.
MINI_TEST("BRep", "Pcurve Of A Hyperbola On Its Plane") {
    const Surface plane = Surface::plane(Point(1, 2, 3), Vector(1, 0, 0), Vector(0, 1, 0));
    const Curve hyperbola = Curve::hyperbola(
        Point(1, 5, 7),
        Vector(0, 0.6, 0.8),
        Vector(0, -0.8, 0.6),
        2,
        1.5,
        -1,
        2
    );
    const Curve2d pcurve = plane_pcurve(plane, hyperbola);

    for (double t : {-1.0, -0.3, 0.4, 1.1, 2.0}) {
        const Point uv = pcurve.point_at(t);

        MINI_CHECK(plane.point_at(uv[0], uv[1]).distance(hyperbola.point_at(t)) < 1e-13);
    }
}

/// The arc starts a rounding before a quarter turn: the knot line there cuts off no piece.
MINI_TEST("BRep", "Short Arc From A Quarter Turn As Nurbs") {
    const double start = 0.5 * Tolerance::PI - 1e-15;
    const double end = start + 2e-7;
    const Curve arc = Curve::circle(
        Point(0, 0, 0.5),
        Vector(1, 0, 0),
        Vector(0, 1, 0),
        10,
        start,
        end
    );
    BRep b;
    const int surface = b.add_surface(
        Surface::cylinder(
            Point(0, 0, 0),
            Vector(0, 0, 1),
            Vector(1, 0, 0),
            10
        )
    );
    const int edge = b.add_edge(
        b.add_curve_3d(arc),
        b.add_vertex(arc.point_at(start)),
        b.add_vertex(arc.point_at(end))
    );
    b.add_pcurve(
        edge,
        surface,
        b.add_curve_2d(
            Curve2d::line(
                start,
                0.5,
                end,
                0.5
            )
        )
    );
    const BRep n = b.as_nurbs();
    const Curve& world = n.m_curves_3d[n.m_edges[0].curve_3d_index];
    const Curve2d& pcurve = n.m_curves_2d[n.m_edges[0].pcurves[0].curve_2d_index];
    double worst = 0.0;

    for (int i = 0; i <= 20; ++i) {
        const double t = world.domain().first +
            (world.domain().second - world.domain().first) * i / 20;
        const Point uv = pcurve.point_at(t);
        worst = std::max(worst, n.m_surfaces[0].point_at(uv[0], uv[1]).distance(world.point_at(t)));
    }

    MINI_CHECK(worst < 1e-12);
}

/// The guess of a pcurve: the closest parameters of the curve's point.
struct ClosestGuess {
    const Surface& surface;
    const Curve& curve;

    /// The parameters at `t`.
    Point operator()(double t) const {
        const std::pair<double, double> uv = surface.closest_parameters(curve.point_at(t));

        return Point(uv.first, uv.second, 0);
    }
};

/// The circle runs half a turn about the pole within 1e-6 of its range.
MINI_TEST("BRep", "Circle Beside A Pole As Nurbs") {
    const double right = 0.5 * Tolerance::PI;
    const Surface ball = Surface::sphere(
        Point(0, 0, 0),
        Vector(0, 0, 1),
        Vector(1, 0, 0),
        12.5
    );
    const Curve circle = Curve::circle(
        Point(-5e-6, 0, 0),
        Vector(0, 1, 0),
        Vector(0, 0, 1),
        std::sqrt(12.5 * 12.5 - 25e-12),
        0.5 * right,
        1.5 * right
    );
    BRep b;
    const int surface = b.add_surface(ball);
    const int edge = b.add_edge(
        b.add_curve_3d(circle),
        b.add_vertex(circle.point_at(0.5 * right)),
        b.add_vertex(circle.point_at(1.5 * right))
    );
    double deviation = 0.0;
    b.add_pcurve(
        edge,
        surface,
        b.add_curve_2d(true_pcurve(
            ball,
            circle,
            ClosestGuess{ball, circle},
            deviation
        ))
    );
    const BRep n = b.as_nurbs();
    double worst = 0.0;

    for (const BRep* body : std::array<const BRep*, 2>{&b, &n}) {
        const Curve& world = body->m_curves_3d[body->m_edges[0].curve_3d_index];
        const Curve2d& pcurve = body->m_curves_2d[body->m_edges[0].pcurves[0].curve_2d_index];
        const std::pair<double, double> domain_t = world.domain();
        const double t0 = domain_t.first;
        const double t1 = domain_t.second;

        for (double reach = 0.5 * (t1 - t0); reach > 1e-9; reach *= 0.7)
            for (double t : {0.5 * (t0 + t1) - reach, 0.5 * (t0 + t1) + reach}) {
                const Point uv = pcurve.point_at(t);
                worst = std::max(
                    worst,
                    body->m_surfaces[0].point_at(uv[0], uv[1]).distance(world.point_at(t))
                );
            }
    }

    MINI_CHECK(worst < 1e-7);
}

MINI_TEST("BRep", "Thin Torus Band Sharing Closed Edge With Reversed Cylinder Grid") {
    const double two_pi = 2.0 * Tolerance::PI;
    const double R = 32.55;
    const double r = 0.3;
    const double v0 = -Tolerance::PI + 0.024;
    const double v1 = -0.5 * Tolerance::PI - 0.024;
    const double r0 = R + r * std::cos(v0);
    const double x0 = -r * std::sin(v0);
    const double r1 = R + r * std::cos(v1);
    const double x1 = -r * std::sin(v1);
    BRep b;
    const Surface cyl = Surface::cylinder(
        Point(x0, 0, 0),
        Vector(1, 0, 0),
        Vector(0, 0, 1),
        r0,
        {0.0, two_pi, -3.0, 0.0}
    );
    const Surface tor = Surface::torus(
        Point(0, 0, 0),
        Vector(-1, 0, 0),
        Vector(0, 0, 1),
        R,
        r,
        {0.0, two_pi, -Tolerance::PI, -0.5 * Tolerance::PI}
    );
    const int s_cyl = b.add_surface(cyl);
    const int s_tor = b.add_surface(tor);
    const int vb = b.add_vertex(cyl.point_at(two_pi, -3.0));
    const int vm = b.add_vertex(tor.point_at(0.0, v0));
    const int vt = b.add_vertex(tor.point_at(0.0, v1));
    const int e_bot = b.add_edge(
        b.add_curve_3d(
            Curve::circle(
                Point(x0 - 3.0, 0, 0),
                Vector(0, 0, 1),
                Vector(0, 1, 0),
                r0,
                0.0,
                two_pi
            )
        ),
        vb,
        vb
    );
    const int e_cs = b.add_edge(
        b.add_curve_3d(Curve::line(cyl.point_at(two_pi, -3.0), cyl.point_at(two_pi, 0.0))),
        vb,
        vm
    );
    const int e_mid = b.add_edge(
        b.add_curve_3d(
            Curve::circle(
                Point(x0, 0, 0),
                Vector(0, 0, 1),
                Vector(0, 1, 0),
                r0,
                0.0,
                two_pi
            )
        ),
        vm,
        vm
    );
    const int e_ts = b.add_edge(
        b.add_curve_3d(
            Curve::circle(
                Point(0, 0, R),
                Vector(0, 0, 1),
                Vector(-1, 0, 0),
                r,
                v0,
                v1
            )
        ),
        vm,
        vt
    );
    const int e_top = b.add_edge(
        b.add_curve_3d(
            Curve::circle(
                Point(x1, 0, 0),
                Vector(0, 0, 1),
                Vector(0, 1, 0),
                r1,
                0.0,
                two_pi
            )
        ),
        vt,
        vt
    );
    b.add_pcurve(
        e_bot,
        s_cyl,
        b.add_curve_2d(
            Curve2d::line(
                two_pi,
                -3.0,
                0.0,
                -3.0
            )
        )
    );
    b.add_pcurve(
        e_cs,
        s_cyl,
        b.add_curve_2d(
            Curve2d::line(
                two_pi,
                -3.0,
                two_pi,
                0.0
            )
        ),
        b.add_curve_2d(
            Curve2d::line(
                0.0,
                -3.0,
                0.0,
                0.0
            )
        )
    );
    b.add_pcurve(
        e_mid,
        s_cyl,
        b.add_curve_2d(
            Curve2d::line(
                two_pi,
                0.0,
                0.0,
                0.0
            )
        )
    );
    b.add_pcurve(
        e_mid,
        s_tor,
        b.add_curve_2d(
            Curve2d::line(
                0.0,
                v0,
                two_pi,
                v0
            )
        )
    );
    b.add_pcurve(
        e_ts,
        s_tor,
        b.add_curve_2d(
            Curve2d::line(
                two_pi,
                v0,
                two_pi,
                v1
            )
        ),
        b.add_curve_2d(
            Curve2d::line(
                0.0,
                v0,
                0.0,
                v1
            )
        ),
        {0.0, v1 - v0},
        {0.0, v1 - v0}
    );
    b.add_pcurve(
        e_top,
        s_tor,
        b.add_curve_2d(
            Curve2d::line(
                0.0,
                v1,
                two_pi,
                v1
            )
        )
    );
    const int f_cyl = b.add_face(
        s_cyl,
        {{
            b.add_wire({
                {e_cs, BRepOrientation::Forward},
                {e_mid, BRepOrientation::Forward},
                {e_cs, BRepOrientation::Reversed},
                {e_bot, BRepOrientation::Reversed}
            }),
            BRepOrientation::Forward
        }}
    );
    const int f_tor = b.add_face(
        s_tor,
        {{
            b.add_wire({
                {e_mid, BRepOrientation::Forward},
                {e_ts, BRepOrientation::Forward},
                {e_top, BRepOrientation::Reversed},
                {e_ts, BRepOrientation::Reversed}
            }),
            BRepOrientation::Forward
        }}
    );
    b.add_shell({{f_cyl, BRepOrientation::Forward}, {f_tor, BRepOrientation::Forward}});
    b.update_tolerances();

    MINI_CHECK(b.is_valid());

    const double exact_area = two_pi * r * (R * (v1 - v0) + r * (std::sin(v1) - std::sin(v0)));
    const std::vector<Mesh> fm = b.face_meshes();

    MINI_CHECK(fm.size() == 2);
    MINI_CHECK(!fm[1].face.empty());
    MINI_CHECK(fm[1].face.size() < 8000);
    MINI_CHECK(std::abs(fm[1].area() - exact_area) < 0.2 * exact_area);
}

}
