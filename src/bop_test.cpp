#include "bop.h"
#include "bop_builder_face.h"
#include "bop_ds.h"
#include "mini_test.h"
#include "xform.h"
#include <algorithm>
#include <cmath>

using namespace laika_cpp;
using namespace laika_cpp::mini_test;

namespace {

BRep moved(BRep b, double x, double y, double z) {
    b.transform(Xform::translation(x, y, z));
    return b;
}

}

MINI_TEST("BRep BOP", "Offset Boxes") {
    const BRep a = BRep::create_box(2, 2, 2), b = moved(BRep::create_box(2, 2, 2), 1, 1, 1);
    const std::array<bop::Operation, 5> operations = {bop::Operation::Intersection, bop::Operation::Union,
        bop::Operation::Difference, bop::Operation::ReverseDifference, bop::Operation::Xor};
    const std::array<double, 5> volumes = {1, 15, 7, 7, 14};
    const std::array<int, 5> faces = {6, 12, 9, 9, 18};
    for (int i = 0; i < 5; ++i) {
        bop::Report report;
        const BRep result = bop::apply(a, b, operations[i], 0.0, &report);
        MINI_CHECK(report.solid);
        MINI_CHECK(result.face_count() == faces[i]);
        MINI_CHECK(std::abs(result.volume_exact() - volumes[i]) < 1e-9);
    }
}

MINI_TEST("BRep BOP", "Cylinder Through Box") {
    const BRep box = BRep::create_box(2, 2, 2), drill = moved(BRep::create_cylinder(0.5, 4), 0.2, 0, -2);
    const BRep result = bop::apply(box, drill, bop::Operation::Difference);
    MINI_CHECK(result.is_solid());
    MINI_CHECK(result.face_count() == 7);
    MINI_CHECK(std::abs(result.volume_exact() - (8 - 2 * Tolerance::PI * 0.25)) < 1e-7);
}

MINI_TEST("BRep BOP", "Same Domain Faces") {
    const BRep a = BRep::create_box(2, 2, 2), b = moved(BRep::create_box(2, 2, 2), 1, 0, 0);
    const BRep sum = bop::apply(a, b, bop::Operation::Union), common = bop::apply(a, b, bop::Operation::Intersection);
    MINI_CHECK(sum.is_solid() && common.is_solid());
    MINI_CHECK(std::abs(sum.volume_exact() - 12) < 1e-9);
    MINI_CHECK(std::abs(common.volume_exact() - 4) < 1e-9);
    MINI_CHECK(common.face_count() == 6);
}

MINI_TEST("BRep BOP", "Edge In A Loose Face") {
    // ComputeToleranceOfCB: an edge lying in a face of the other solid carries that face's tolerance and its distance from it.
    BRep a = BRep::create_box(2, 2, 2);
    for (BRepVertex& v : a.m_vertices)
        v.tolerance = 1e-5;
    for (BRepEdge& e : a.m_edges)
        e.tolerance = 1e-5;
    for (BRepFace& f : a.m_faces)
        f.tolerance = 1e-5;
    const BRep b = moved(BRep::create_box(2, 2, 2), 2 + 4e-6, 0.5, 0.5);
    bop::Report report;
    const BRep result = bop::apply(a, b, bop::Operation::Union, 0.0, &report);
    double widest = 0.0;
    for (const BRepEdge& e : result.m_edges)
        widest = std::max(widest, e.tolerance);
    MINI_CHECK(report.solid && std::abs(widest - 1.4e-5) < 1e-7);
}

MINI_TEST("BRep BOP", "Loose Contact") {
    BRep a = BRep::create_box(2, 2, 2), b = moved(BRep::create_box(2, 2, 2), 2 + 4e-6, 0.5, 0.5);
    for (BRepVertex& v : b.m_vertices)
        v.tolerance = 1e-5;
    for (BRepEdge& e : b.m_edges)
        e.tolerance = 1e-5;
    for (BRepFace& f : b.m_faces)
        f.tolerance = 1e-5;
    bop::Report report;
    const BRep sum = bop::apply(a, b, bop::Operation::Union, 0.0, &report);
    MINI_CHECK(report.solid);
    MINI_CHECK(sum.solid_count() == 1);
    MINI_CHECK(std::abs(sum.volume_exact() - 16) < 1e-4);
}

MINI_TEST("BRep BOP", "Rotated Copies") {
    for (const BRep& a : {BRep::create_cylinder(1, 2), BRep::create_block_with_hole(2, 2, 1, 0.4)}) {
        const BRep b = a.transformed(Xform::rotation(Vector(0, 0, 1), 5, true));
        bop::Report first, second;
        const BRep ab = bop::apply(a, b, bop::Operation::Difference, 0.0, &first), ba = bop::apply(a, b, bop::Operation::ReverseDifference, 0.0, &second);
        const BRep sum = bop::apply(a, b, bop::Operation::Union);
        MINI_CHECK(sum.is_solid());
        MINI_CHECK(ab.face_count() == 0 || (first.solid && second.solid));
        MINI_CHECK(ab.face_count() == 0 || std::abs(ab.volume_exact() - ba.volume_exact()) < 1e-6);
    }
}

MINI_TEST("BRep BOP", "Coaxial Caps") {
    const BRep a = BRep::create_box(40, 40, 20), b = moved(BRep::create_cylinder(5, 20), 0, 0, -10);
    bop::Report report;
    const BRep rest = bop::apply(a, b, bop::Operation::Xor, 1e-7, &report);
    MINI_CHECK(report.solid && report.failure.empty());
    MINI_CHECK(rest.face_count() == 7 && rest.edge_count() == 15 && rest.vertex_count() == 10);
    MINI_CHECK(std::abs(rest.volume_exact() - (32000 - 500 * 3.14159265358979323846)) < 1e-6);
}

MINI_TEST("BRep BOP", "Band Without Seam") {
    // A face around a periodic surface with no seam edge, cut by a closed section that has no seam start either.
    const auto line = [](double u0, double v0, double u1, double v1) { return bop::owned(NurbsCurve::create(false, 1, {Point(u0, v0, 0), Point(u1, v1, 0)})); };
    bop::Region region;
    region.period = {4.0, 0.0};
    region.add_loop({Point(0, 0, 0), Point(2, 0, 0), Point(4, 0, 0)}, 0);
    region.add_loop({Point(4, 1, 0), Point(2, 1, 0), Point(0, 1, 0)}, 0);
    MINI_CHECK(region.state(Point(1, 0.5, 0)) == 1 && region.state(Point(5, 0.5, 0)) == 1 && region.state(Point(1, 2, 0)) == -1 && region.state(Point(3, 0, 0)) == 0);
    Point inside;
    MINI_CHECK(region.interior(inside) && region.state(inside) == 1);
    std::vector<bop::EdgeUse> uses{{0, 0, 0, line(0, 0, 4, 0), false, false, 0.0}, {1, 1, 1, line(4, 1, 0, 1), false, false, 0.0},
        {2, 2, 2, line(1, 0.5, 5, 0.5), false, true, 0.0}, {2, 2, 2, line(5, 0.5, 1, 0.5), true, true, 0.0}};
    std::vector<std::string> log;
    const auto faces = bop::build_faces(uses, region, log);
    MINI_CHECK(log.empty() && faces.size() == 2 && faces[0].size() == 2 && faces[1].size() == 2);
    MINI_CHECK(uses[2].pcurve.shift[0] == 0.0 && uses[2].pcurve.at(1.0).distance(Point(5, 0.5, 0)) < 1e-12);
}

MINI_TEST("BRep BOP", "Face Over Two Turns") {
    // A face that runs twice around its surface, as a thread flank does: a cut given in the first turn belongs to the turn of the vertices it ends on.
    const auto line = [](double u0, double v0, double u1, double v1) { return bop::owned(NurbsCurve::create(false, 1, {Point(u0, v0, 0), Point(u1, v1, 0)})); };
    bop::Region region;
    region.period = {4.0, 0.0};
    region.whole = true;
    region.add_loop({Point(0, 0, 0), Point(1, 0, 0), Point(6, 0, 0), Point(8, 0, 0), Point(8, 1, 0), Point(6, 1, 0), Point(1, 1, 0), Point(0, 1, 0)});
    std::vector<bop::EdgeUse> uses{{0, 0, 1, line(0, 0, 1, 0), false, false, 0.0}, {1, 1, 2, line(1, 0, 6, 0), false, false, 0.0}, {2, 2, 3, line(6, 0, 8, 0), false, false, 0.0},
        {3, 3, 4, line(8, 0, 8, 1), false, false, 0.0}, {4, 4, 5, line(8, 1, 6, 1), false, false, 0.0}, {5, 5, 6, line(6, 1, 1, 1), false, false, 0.0},
        {6, 6, 7, line(1, 1, 0, 1), false, false, 0.0}, {7, 7, 0, line(0, 1, 0, 0), false, false, 0.0},
        {8, 1, 6, line(1, 0, 1, 1), false, true, 0.0}, {8, 6, 1, line(1, 1, 1, 0), true, true, 0.0},
        {9, 2, 5, line(2, 0, 2, 1), false, true, 0.0}, {9, 5, 2, line(2, 1, 2, 0), true, true, 0.0}};
    std::vector<std::string> log;
    const auto faces = bop::build_faces(uses, region, log);
    MINI_CHECK(log.empty() && faces.size() == 3);
    MINI_CHECK(uses[8].pcurve.shift[0] == 0.0 && uses[10].pcurve.shift[0] == 4.0 && uses[11].pcurve.shift[0] == 4.0);
}

MINI_TEST("BRep BOP", "Cut Leaving A Vertex Along The Boundary") {
    // A cut that leaves a boundary vertex back along the edge arriving there, as a section tangent to an edge does, turns into the face all the same: two faces, not one walked both ways along the cut.
    const auto line = [](double u0, double v0, double u1, double v1) { return bop::owned(NurbsCurve::create(false, 1, {Point(u0, v0, 0), Point(u1, v1, 0)})); };
    const bop::Span cut = bop::owned(NurbsCurve::create(false, 2, {Point(2, 0, 0), Point(1, 0, 0), Point(1, 4, 0)}));
    bop::Region region;
    region.add_loop({Point(0, 0, 0), Point(4, 0, 0), Point(4, 4, 0), Point(0, 4, 0)});
    std::vector<bop::EdgeUse> uses{{0, 0, 1, line(0, 0, 2, 0), false, false}, {1, 1, 2, line(2, 0, 4, 0), false, false}, {2, 2, 3, line(4, 0, 4, 4), false, false},
        {3, 3, 4, line(4, 4, 1, 4), false, false}, {4, 4, 5, line(1, 4, 0, 4), false, false}, {5, 5, 0, line(0, 4, 0, 0), false, false},
        {6, 1, 4, cut, false, true}, {6, 4, 1, cut.reversed(), true, true}};
    std::vector<std::string> log;
    const auto faces = bop::build_faces(uses, region, log);
    MINI_CHECK(log.empty() && faces.size() == 2 && faces[0].size() == 1 && faces[1].size() == 1 && faces[0][0].size() + faces[1][0].size() == 8);
}

MINI_TEST("BRep BOP", "Cut Ending Within A Vertex Along The Slow Parameter") {
    // On a long cone a length is a thousand times more of v than of u: a cut that ends 0.05 of v from its vertex, within that vertex's tolerance, ends there.
    const auto line = [](double u0, double v0, double u1, double v1) { return bop::owned(NurbsCurve::create(false, 1, {Point(u0, v0, 0), Point(u1, v1, 0)})); };
    const std::array<double, 2> gap{1e-4, 0.1};
    bop::Region region;
    region.add_loop({Point(0, 0, 0), Point(1, 0, 0), Point(1, 1000, 0), Point(0, 1000, 0)});
    std::vector<bop::EdgeUse> uses{{0, 0, 1, line(0, 0, 0.5, 0), false, false, gap}, {1, 1, 2, line(0.5, 0, 1, 0), false, false, gap}, {2, 2, 3, line(1, 0, 1, 1000), false, false, gap},
        {3, 3, 4, line(1, 1000, 0.5, 1000), false, false, gap}, {4, 4, 5, line(0.5, 1000, 0, 1000), false, false, gap}, {5, 5, 0, line(0, 1000, 0, 0), false, false, gap},
        {6, 1, 4, line(0.5, 0.05, 0.5, 999.95), false, true, gap}, {6, 4, 1, line(0.5, 999.95, 0.5, 0.05), true, true, gap}};
    std::vector<std::string> log;
    const auto faces = bop::build_faces(uses, region, log);
    MINI_CHECK(log.empty() && faces.size() == 2);
}

MINI_TEST("BRep BOP", "Loose Edges Crossing At An Angle") {
    // Edges 0.04 long and loose by 5e-4 that pass 2e-4 apart at 15 degrees stay within their tolerances of each other for 4e-3 to either side: a crossing with a vertex on both (PerformEE), not a common part.
    BRep a = BRep::create_box(0.04, 0.04, 0.04), b = BRep::create_box(0.04, 0.04, 0.04);
    b.transform(Xform::translation(0.006, 0.004, 2e-4) * Xform::rotation_z(15.0, true));
    for (BRep* o : {&a, &b}) {
        for (BRepVertex& v : o->m_vertices)
            v.tolerance = 5e-4;
        for (BRepEdge& e : o->m_edges)
            e.tolerance = 5e-4;
    }
    const bop::DS ds = bop::fill(a, b, 0.0);
    int crossings = 0;
    for (const bop::Edge& e : ds.edges)
        for (const bop::Edge& g : ds.edges)
            for (size_t i = 1; i < e.blocks.size() && e.operand == 0 && g.operand == 1; ++i)
                for (size_t j = 1; j < g.blocks.size(); ++j)
                    crossings += ds.blocks[e.blocks[i]].first.vertex == ds.blocks[g.blocks[j]].first.vertex;
    MINI_CHECK(crossings == 4);
}

MINI_TEST("BRep BOP", "Shared Curves") {
    // A split edge is its operand's curve with a range, and a result with ranges is an operand like any other.
    const BRep a = BRep::create_box(2, 2, 2), b = moved(BRep::create_box(2, 2, 2), 1, 1, 1);
    const BRep cut = bop::apply(a, b, bop::Operation::Difference);
    MINI_CHECK(cut.has_ranges() && cut.is_valid() && cut.is_solid());
    MINI_CHECK(std::abs(cut.volume_exact() - 7) < 1e-9);
    bop::Report report;
    const BRep back = bop::apply(cut, b, bop::Operation::Union, 0.0, &report);
    MINI_CHECK(report.solid && report.failure.empty());
    MINI_CHECK(std::abs(back.volume_exact() - 15) < 1e-9);
    const BRep twice = bop::apply(cut, moved(BRep::create_box(2, 2, 2), -1, -1, -1), bop::Operation::Difference, 0.0, &report);
    MINI_CHECK(report.solid && std::abs(twice.volume_exact() - 6) < 1e-9);
}

MINI_TEST("BRep BOP", "Analytic Result") {
    // Analytic operands are cut in their true parameters and the result stays analytic: its surfaces as they were, its sections the lines and circles they are, read as NURBS by the consumers still on them.
    const BRep box = BRep::create_box(2, 2, 2), drill = moved(BRep::create_cylinder(0.5, 4), 0.2, 0, -2);
    bop::Report report;
    const BRep sum = bop::apply(box, drill, bop::Operation::Union, 0.0, &report);
    bool analytic = report.solid && report.failure.empty();
    for (const Surface& s : sum.m_surfaces)
        analytic = analytic && s.kind() != Surface::Kind::Nurbs;
    for (const Curve& c : sum.m_curves_3d)
        analytic = analytic && c.kind() != Curve::Kind::Nurbs;
    for (const Curve2d& c : sum.m_curves_2d)
        analytic = analytic && c.kind() != Curve::Kind::Nurbs;
    MINI_CHECK(analytic && sum.is_valid() && sum.as_nurbs().is_solid());
    MINI_CHECK(sum.face_count() == 10 && sum.edge_count() == 18 && sum.vertex_count() == 12);
    MINI_CHECK(std::abs(sum.volume_exact() - (8 + 0.5 * Tolerance::PI)) < 1e-9);
}

MINI_TEST("BRep BOP", "Cylinder Without Seam") {
    // A cylinder whose side face is bounded by its two circles alone: a cut across the angle origin and one around the axis come out as with the seam edge.
    const BRep seamed = BRep::create_cylinder(0.5, 2);
    BRep bare = seamed;
    for (BRepFace& f : bare.m_faces)
        if (bare.m_surfaces[f.surface_index].kind() == Surface::Kind::Cylinder) {
            std::vector<BRepRef> wires;
            for (const BRepRef& use : std::vector<BRepRef>(bare.m_wires[f.wires[0].index].edges))
                if (bare.m_edges[use.index].start_vertex == bare.m_edges[use.index].end_vertex)
                    wires.push_back({bare.add_wire({use}), BRepOrientation::Forward});
            f.wires = wires;
        }
    for (const BRep& cutter : {moved(BRep::create_box(0.6, 0.6, 0.6), 0.5, 0.1, 1), moved(BRep::create_box(3, 3, 0.5), 0.1, 0.1, 1), moved(BRep::create_sphere(0.4), 0.45, 0.1, 1)})
        for (bop::Operation operation : {bop::Operation::Intersection, bop::Operation::Union, bop::Operation::Difference, bop::Operation::ReverseDifference}) {
            bop::Report report;
            const BRep result = bop::apply(bare, cutter, operation, 0.0, &report);
            MINI_CHECK(report.solid && report.log.empty() && result.is_valid());
            MINI_CHECK(std::abs(result.volume_exact() - bop::apply(seamed, cutter, operation).volume_exact()) < 1e-9);
        }
}

MINI_TEST("BRep BOP", "Torus Sphere") {
    // A walked section crosses the seams of both faces a short way apart: the piece between them is shorter than a step of the walk.
    const BRep torus = BRep::create_torus(1.1646083967015148, 0.27873076502000915);
    const BRep sphere = BRep::create_sphere(0.82153776235878473).transformed(Xform::translation(0.10451730906497687, 0.19312218977138401, 0.16540525769814848)
        * Xform::rotation(Vector(-0.66029139049351215, -0.23508306173607707, 0.71192960673943162), -0.3838125541806221));
    bop::Report report;
    const BRep common = bop::apply(torus, sphere, bop::Operation::Intersection, 0.0, &report);
    MINI_CHECK(report.solid && report.failure.empty() && common.is_valid());
    MINI_CHECK(common.face_count() == 4 && common.edge_count() == 6 && common.vertex_count() == 4);
    MINI_CHECK(std::abs(common.volume_exact() - 0.05150034080275) < 1e-7);
}

MINI_TEST("BRep BOP", "Boxes Sharing An Edge") {
    // BRep_Tool::IsClosed: the shell of two boxes that touch along an edge runs it four times.
    const BRep a = BRep::create_box(1, 1, 1), b = moved(BRep::create_box(1, 1, 1), 1, 1, 0);
    bop::Report report;
    const BRep both = bop::apply(a, b, bop::Operation::Union, 0.0, &report);
    MINI_CHECK(report.solid && report.failure.empty() && both.is_solid());
    MINI_CHECK(both.face_count() == 12 && both.edge_count() == 23 && both.vertex_count() == 14);
    MINI_CHECK(std::abs(both.volume_exact() - 2.0) < 1e-9);
}

MINI_TEST("BRep BOP", "Fused Vertices") {
    // BRepLib::BoundingVertex of two: the larger ball where it holds the other, else the smallest ball around both.
    bop::DS ds;
    const int inside = ds.merge({ds.add_vertex(Point(0, 0, 0), 1.0), ds.add_vertex(Point(0.5, 0, 0), 0.1)});
    MINI_CHECK(ds.vertices[inside].point.distance(Point(0, 0, 0)) < 1e-12 && std::abs(ds.vertices[inside].tolerance - 1.0) < 1e-12);
    const int across = ds.merge({ds.add_vertex(Point(0, 0, 0), 0.3), ds.add_vertex(Point(1, 0, 0), 0.1)});
    MINI_CHECK(ds.vertices[across].point.distance(Point(0.4, 0, 0)) < 1e-12 && std::abs(ds.vertices[across].tolerance - 0.7) < 1e-12);
}

MINI_TEST("BRep BOP", "Arc Through The End Of An Edge It Touches") {
    // A stadium prism against its copy turned 30 degrees about an axis 5e-8 off its own: the copy's arc passes the vertex where an arc of the first meets its straight edge and crosses that edge 3e-4 on, inside the common part that holds the vertex.
    const BRep a = bop::apply(moved(BRep::create_box(2, 2, 1), 1, 0, 0.5), BRep::create_cylinder(1, 1), bop::Operation::Union);
    const BRep b = a.transformed(Xform::translation(5e-8, 0, 0) * Xform::rotation_z(30, true) * Xform::translation(-5e-8, 0, 0));
    bop::Report joined, shared;
    const BRep both = bop::apply(a, b, bop::Operation::Union, 0.0, &joined), common = bop::apply(a, b, bop::Operation::Intersection, 0.0, &shared);
    MINI_CHECK(joined.solid && joined.failure.empty() && shared.solid && shared.failure.empty());
    MINI_CHECK(both.face_count() == 27 && common.face_count() == 17);
    MINI_CHECK(std::abs(both.volume_exact() + common.volume_exact() - 2.0 * a.volume_exact()) < 1e-6);
}

MINI_TEST("BRep BOP", "Loose Vertex At One End") {
    // BRepLib::UpdateTolerances: an edge that ends 1e-4 off a loose vertex widens that vertex, not the one at its other end.
    BRep a = BRep::create_box(2, 2, 2);
    const Point corner = a.m_vertices[0].point;
    a.m_vertices[0].point = Point(corner[0] + 1e-4, corner[1], corner[2]);
    a.m_vertices[0].tolerance = 2e-4;
    bop::Report report;
    const BRep sum = bop::apply(a, moved(BRep::create_box(2, 2, 2), -corner[0], -corner[1], -corner[2]), bop::Operation::Union, 0.0, &report);
    int loose = 0;
    for (const BRepVertex& v : sum.m_vertices)
        loose += v.tolerance > 1e-5;
    MINI_CHECK(report.solid && report.failure.empty() && loose == 1);
}

MINI_TEST("BRep BOP", "Conic Origin Of A Rounded Normal") {
    // DirToAx2 takes a direction as a file gives it: (1.2e-16, -1, 0) has its X along (1, 0, 0), where (0, -1, 0) has it along (0, 0, -1).
    Point origin;
    MINI_CHECK(bop::conic_origin(Point(0, 0, 0), Vector(1.224646852585e-16, -1, 0), 2, Point(0, 0, 0), Vector(0, 0, 1), 1.0, Point(0, 0, 0), origin));
    MINI_CHECK(origin.distance(Point(1, 0, 0)) < 1e-12);
}

MINI_TEST("BRep BOP", "Projected Pcurve Follows Its Curve") {
    // A curve winding over a torus: the pcurve through 33 of its preimages lifts 7e-3 off it between them, refined it stays on the curve's foot points.
    const Surface torus = Surface::torus(Point(0, 0, 0), Vector(0, 0, 1), Vector(1, 0, 0), 2.0, 0.5);
    std::vector<Point> points;
    for (int i = 0; i <= 40; ++i)
        points.push_back(torus.point_at(0.2 + 0.05 * i, 1.0 + 0.8 * std::sin(0.4 * i)));
    const Curve curve(NurbsCurve::create_interpolated(points));
    const auto [t0, t1] = curve.domain();
    const Curve pcurve = bop::project(curve, t0, t1, torus);
    double worst = 0.0;
    for (int i = 0; i <= 400; ++i) {
        const double t = t0 + (t1 - t0) * i / 400;
        const Point uv = pcurve.point_at(t);
        worst = std::max(worst, torus.point_at(uv[0], uv[1]).distance(torus.closest_point(curve.point_at(t))));
    }
    MINI_CHECK(worst < 1e-6);
}

MINI_TEST("BRep BOP", "Section Ending Along A Seam") {
    // A disc with a rounded rim, and a cylinder whose axis and seam lie in its flat top: the section with the rim comes to the seam along it and ends beside the vertex where the seam crosses the rim's circle. ProcessExistingPaveBlocks cuts the seam at that end.
    const BRep button = bop::apply(moved(BRep::create_cylinder(2, 1), 0, 0, -0.5), BRep::create_torus(2, 0.5), bop::Operation::Union);
    const BRep rod = BRep::create_cylinder(0.3, 2.5).transformed(Xform::frame_to_world(Point(1, 0, 0.5), Vector(0, 1, 0), Vector(0, 0, 1), Vector(1, 0, 0)));
    bop::Report joined, shared, cut;
    const BRep both = bop::apply(button, rod, bop::Operation::Union, 0.0, &joined), common = bop::apply(button, rod, bop::Operation::Intersection, 0.0, &shared);
    const BRep rest = bop::apply(button, rod, bop::Operation::Difference, 0.0, &cut);
    MINI_CHECK(joined.solid && joined.failure.empty() && shared.solid && shared.failure.empty() && cut.solid && cut.failure.empty());
    MINI_CHECK(std::abs(both.volume_exact() + common.volume_exact() - button.volume_exact() - rod.volume_exact()) < 1e-6);
    MINI_CHECK(std::abs(rest.volume_exact() + common.volume_exact() - button.volume_exact()) < 1e-6);
}

MINI_TEST("BRep BOP", "Section Starting In A Crease") {
    // Two quarter cylinders tangent to one plane along their first rulings, the edge of one drawn 1e-5 askew in that plane, as a loose file carries a fillet: the edges cross 1.2e-5 from where the rulings do and the section starts. PutStickPavesOnCurve gives that end the vertex.
    const double half = 0.5 * Tolerance::PI;
    const auto quarter = [&](double slack) {
        BRep a;
        const int surface = a.add_surface(Surface::cylinder(Point(0, 0, 0), Vector(0, 1, 0), Vector(1, 0, 0), 1.0, {0, half, -2, 3}));
        const Point low(1, -2, -slack), far(0, -2, -1), top(0, 3, -1), high(1, 3, 0);
        const int v0 = a.add_vertex(low), v1 = a.add_vertex(far), v2 = a.add_vertex(top), v3 = a.add_vertex(high);
        const auto edge = [&](const Curve& c, int from, int to, double u0, double w0, double u1, double w1) {
            const int e = a.add_edge(a.add_curve_3d(c), from, to);
            Curve2d on = Curve2d::line(u0, w0, u1, w1);
            on.set_domain(c.domain().first, c.domain().second);
            a.add_pcurve(e, surface, a.add_curve_2d(on));
            return BRepRef{e, BRepOrientation::Forward};
        };
        const std::vector<BRepRef> wire = {edge(Curve::circle(Point(0, -2, 0), Vector(1, 0, 0), Vector(0, 0, -1), 1.0, slack, half), v0, v1, 0, -2, half, -2),
            edge(Curve::line(far, top), v1, v2, half, -2, half, 3), edge(Curve::circle(Point(0, 3, 0), Vector(0, 0, -1), Vector(1, 0, 0), 1.0, 0, half), v2, v3, half, 3, 0, 3),
            edge(Curve::line(high, low), v3, v0, 0, 3, slack, -2)};
        a.add_solid({{a.add_shell({{a.add_face(surface, {{a.add_wire(wire), BRepOrientation::Forward}}), BRepOrientation::Forward}}), BRepOrientation::Forward}});
        return a;
    };
    const bop::DS ds = bop::fill(quarter(1e-5), quarter(0.0).transformed(Xform::rotation_x(30, true)), 0.0);
    MINI_CHECK(std::count_if(ds.blocks.begin(), ds.blocks.end(), [](const bop::PaveBlock& b) { return b.curve >= 0; }) == 1);
}

MINI_TEST("BRep BOP", "Edge Touching A Face") {
    // Two equal cylinders crossed at right angles: the seam of one touches the other in a point, the other's seam crosses it twice 7 away. The touch is a vertex whose common part runs 1.4e-3 along the seam (IntTools_CommonPrt::Range1), not the seam's length: the two ellipses end in four vertices.
    const BRep a = BRep::create_cylinder(5, 30).transformed(Xform::frame_to_world(Point(-15, 0, 0), Vector(0, 1, 0), Vector(0, 0, 1), Vector(1, 0, 0)));
    const BRep b = BRep::create_cylinder(5, 30).transformed(Xform::frame_to_world(Point(0, -15, 0), Vector(0, 0, 1), Vector(1, 0, 0), Vector(0, 1, 0)));
    const bop::DS ds = bop::fill(a, b, 0.0);
    for (const bop::Vertex& v : ds.vertices)
        MINI_CHECK(v.reach < 2e-3 && v.tolerance < 1e-6);
    bop::Report joined, shared;
    const BRep sum = bop::apply(a, b, bop::Operation::Union, 0.0, &joined), common = bop::apply(a, b, bop::Operation::Intersection, 0.0, &shared);
    MINI_CHECK(joined.solid && joined.failure.empty() && shared.solid && shared.failure.empty());
    MINI_CHECK(std::abs(common.volume_exact() - 2000.0 / 3.0) < 1e-5);
    MINI_CHECK(std::abs(sum.volume_exact() - (1500.0 * Tolerance::PI - 2000.0 / 3.0)) < 1e-5);
}

MINI_TEST("BRep BOP", "Section Through A Pole") {
    // Two balls, each with a pole on the other: their circle arrives at the poles, and each degenerated edge is cut at the angles it arrives and leaves at (ProcessDE).
    const BRep a = BRep::create_sphere(5), b = moved(BRep::create_sphere(5), 4.8, 0, 3.6);
    const bop::DS ds = bop::fill(a, b, 0.0);
    MINI_CHECK(std::count_if(ds.edges.begin(), ds.edges.end(), [](const bop::Edge& e) { return e.degenerated && e.blocks.size() == 3; }) == 2);
    bop::Report report;
    const BRep sum = bop::apply(a, b, bop::Operation::Union, 0.0, &report);
    MINI_CHECK(report.solid && report.failure.empty() && report.log.empty());
    MINI_CHECK(std::abs(sum.volume_exact() - Tolerance::PI * (1000.0 / 3.0 - 104.0 / 3.0)) < 1e-5);
}

MINI_TEST("BRep BOP", "Closed Section Through A Pole") {
    // A ball bored along z, its poles on the rims of the bore: the lower rim crosses the ball's seam and passes its pole. It stays cut at the pole, where the angle of its pcurve jumps, and the analytic operands give the result.
    const BRep ball = BRep::create_sphere(5).transformed(Xform::rotation_y(std::atan2(3.0, 4.0))), drill = moved(BRep::create_cylinder(3, 12), 0, 0, -6);
    bop::Report report;
    const BRep ring = bop::apply(ball, drill, bop::Operation::Difference, 0.0, &report);
    MINI_CHECK(report.solid && report.failure.empty() && report.log.empty() && !ring.is_freeform());
    MINI_CHECK(std::abs(ring.volume_exact() - 256.0 * Tolerance::PI / 3.0) < 1e-5);
}

MINI_TEST("BRep BOP", "Same Domain Faces With Poles") {
    // The halves z >= 0 and x >= 0 of one ball: their round faces share a quarter of the sphere, bounded by the same edges but for the degenerated ones at the pole, which each face has of its own (BOPTools_Set leaves them out).
    const BRep ball = BRep::create_sphere(5);
    const BRep top = bop::apply(ball, moved(BRep::create_box(12, 12, 6), 0, 0, 3), bop::Operation::Intersection);
    const BRep side = bop::apply(ball, moved(BRep::create_box(6, 12, 12), 3, 0, 0), bop::Operation::Intersection);
    bop::Report report;
    const BRep sum = bop::apply(top, side, bop::Operation::Union, 0.0, &report);
    MINI_CHECK(report.solid && report.failure.empty());
    MINI_CHECK(std::abs(sum.volume_exact() - 125.0 * Tolerance::PI) < 1e-5);
}

MINI_TEST("BRep BOP", "Circles Crossing At A Shallow Angle") {
    // A small cylinder and itself slid a fiftieth of its radius: the rims cross at 0.02 rad and lie within the tolerance of each other for 1e-5 either side. The vertex is where they cross (IntTools_EdgeEdge::FindBestSolution), in the plane halfway.
    const double r = 0.00075, h = 0.0015, d = 0.000015;
    const BRep a = BRep::create_cylinder(r, h), b = moved(a, d, 0, 0);
    const bop::DS ds = bop::fill(a, b, 0.0);
    int crossings = 0;
    for (const bop::Vertex& v : ds.vertices)
        if (v.operand < 0 && v.sd < 0) {
            MINI_CHECK(std::abs(v.point[0] - 0.5 * d) < 1e-9 && v.tolerance < 1e-6);
            ++crossings;
        }
    MINI_CHECK(crossings == 4);
    bop::Report report;
    const BRep common = bop::apply(a, b, bop::Operation::Intersection, 0.0, &report);
    const double lens = 2 * r * r * std::acos(d / (2 * r)) - 0.5 * d * std::sqrt(4 * r * r - d * d);
    MINI_CHECK(report.solid && report.failure.empty());
    MINI_CHECK(std::abs(common.volume_exact() - h * lens) < 1e-6 * h * lens);
}

MINI_TEST("BRep BOP", "Edge Crossing A Face At A Millionth") {
    // A box cut by a plane a millionth of a radian off its top through the top's middle line: two top edges stay within the tolerance of the plane for 0.2 either side of where they pass through it. That common part stops short of their ends, so it is a vertex (IntTools_EdgeFace::MakeType), at the passage; the section of the two planes is found with its tangential tolerance 0.3 and keeps 1e-7 (CorrectToleranceOfSE).
    const BRep box = moved(BRep::create_box(10, 10, 10), 0, 0, -5);
    const BRep above = moved(BRep::create_box(40, 40, 40), 0, 0, 20).transformed(Xform::rotation_x(1e-6));
    bop::Report report;
    const BRep wedge = bop::apply(box, above, bop::Operation::Intersection, 0.0, &report);
    MINI_CHECK(report.solid && report.failure.empty());
    MINI_CHECK(wedge.face_count() == 5 && wedge.edge_count() == 9 && wedge.vertex_count() == 6);
    for (const BRepEdge& e : wedge.m_edges)
        MINI_CHECK(e.tolerance < 1e-6);
    for (const BRepVertex& v : wedge.m_vertices)
        MINI_CHECK(v.tolerance < 1e-6 && (std::abs(v.point[1]) < 1e-7 || std::abs(v.point[1] + 5) < 1e-7) && std::abs(v.point[2]) < 6e-6);
}

MINI_TEST("BRep BOP", "Plate On A Box A Tenth Of A Microradian Off") {
    // The plate's bottom meets the box's top in a line whose tangential tolerance is wider than the box: the plate's corners, vertices of one of the two faces, are no paves of it (PutPavesOnCurve), a vertex beside a pave takes none (PutPaveOnCurve), and what no new edge ends at goes back to its tolerance (MakeBlocks).
    const BRep box = moved(BRep::create_box(2, 2, 2), 0, 0, -1);
    const BRep plate = moved(BRep::create_box(6, 6, 1), 0, 0, 0.5).transformed(Xform::rotation_y(1e-7));
    bop::Report report;
    const BRep both = bop::apply(box, plate, bop::Operation::Union, 0.0, &report);
    MINI_CHECK(report.solid && report.failure.empty());
    MINI_CHECK(std::abs(both.volume_exact() - 44.0) < 1e-5);
    for (const BRepVertex& v : both.m_vertices)
        MINI_CHECK(v.tolerance < 1e-5);
}

MINI_TEST("BRep BOP", "Solid In The Cavity Of A Solid") {
    // Two hollow balls, one in the cavity of the other: four shells nested, the second and the fourth cavities of the first and the third.
    const BRep ball = BRep::create_sphere(1);
    const auto hollow = [&](double outer, double inner) { return bop::apply(ball.transformed(Xform::scale_xyz(outer, outer, outer)), ball.transformed(Xform::scale_xyz(inner, inner, inner)), bop::Operation::Difference); };
    bop::Report report;
    const BRep both = bop::apply(hollow(10, 8), hollow(6, 4), bop::Operation::Union, 0.0, &report);
    MINI_CHECK(report.solid && report.failure.empty());
    MINI_CHECK(both.m_solids.size() == 2 && both.m_solids[0].shells.size() == 2 && both.m_solids[1].shells.size() == 2);
    MINI_CHECK(std::abs(both.volume_exact() - 4.0 / 3.0 * Tolerance::PI * (1000 - 512 + 216 - 64)) < 1e-4);
}

MINI_TEST("BRep BOP", "Piece Sampled Where It Touches") {
    // A ball inscribed in a cube: the ball's face is sampled at (-5, 0, 0), where it touches a face of the cube, which tells nothing; it is asked at other places. The cavity touches the shell around it in six points and is still its cavity.
    const BRep cube = BRep::create_box(10, 10, 10), ball = BRep::create_sphere(5);
    bop::Report cut, joined;
    const BRep rest = bop::apply(cube, ball, bop::Operation::Difference, 0.0, &cut);
    MINI_CHECK(cut.solid && cut.failure.empty());
    MINI_CHECK(rest.m_solids.size() == 1 && rest.m_solids[0].shells.size() == 2);
    MINI_CHECK(std::abs(rest.volume_exact() - (1000 - 500.0 * Tolerance::PI / 3.0)) < 1e-5);
    // The same point of a ball outside, on a face of the cube.
    const BRep sum = bop::apply(cube, moved(ball, 10, 0, 0), bop::Operation::Union, 0.0, &joined);
    MINI_CHECK(joined.solid && joined.failure.empty());
    MINI_CHECK(std::abs(sum.volume_exact() - (1000 + 500.0 * Tolerance::PI / 3.0)) < 1e-5);
}

MINI_TEST("BRep BOP", "Solids Touching Along A Tangent Edge") {
    // A cylinder less the ball of its radius: two solids that touch along the equator, where four faces leave the edge in two tangent pairs. The pairs are told apart a small way in from the edge (GetApproxNormalToFaceOnEdge).
    const BRep rod = moved(BRep::create_cylinder(5, 20), 0, 0, -10), ball = BRep::create_sphere(5);
    bop::Report report;
    const BRep rest = bop::apply(rod, ball, bop::Operation::Difference, 0.0, &report);
    MINI_CHECK(report.solid && report.failure.empty());
    MINI_CHECK(rest.m_solids.size() == 2 && rest.m_shells.size() == 2 && rest.m_shells[0].faces.size() == 3 && rest.m_shells[1].faces.size() == 3);
    MINI_CHECK(std::abs(rest.volume_exact() - Tolerance::PI * (500 - 500.0 / 3.0)) < 1e-5);
}

MINI_TEST("BRep BOP", "Section Crossing Itself Where The Surfaces Touch") {
    // A ball inside the outer equator of a torus, touching it in one point: the section is a figure of eight through that point, walked as two lobes that leave it and come back. Each lobe has the touch vertex at both its ends (PutClosingPaveOnCurve) and is an edge.
    const BRep ring = BRep::create_torus(4, 1), ball = moved(BRep::create_sphere(3), -2, 0, 0);
    const bop::DS ds = bop::fill(ring, ball, 0.0);
    MINI_CHECK(std::count_if(ds.blocks.begin(), ds.blocks.end(), [](const bop::PaveBlock& b) { return b.curve >= 0 && b.first.vertex == b.last.vertex; }) == 2);
    bop::Report shared, joined;
    const double common = bop::apply(ring, ball, bop::Operation::Intersection, 0.0, &shared).volume_exact(), sum = bop::apply(ring, ball, bop::Operation::Union, 0.0, &joined).volume_exact();
    MINI_CHECK(shared.solid && shared.failure.empty() && joined.solid && joined.failure.empty());
    MINI_CHECK(std::abs(common - 18.4521) < 1e-3);
    MINI_CHECK(std::abs(common + sum - ring.volume_exact() - ball.volume_exact()) < 1e-5);
}

MINI_TEST("BRep BOP", "Rim Touching A Face") {
    // Two equal cylinders, the axis of one a ruling of the other: each rim of the second touches the side of the first in a point, where the section of the two sides passes. The closed form leaves a touch alone and the numeric intersection does not see it: the nearest approach of the rim does (IntTools_EdgeFace). The contact is of fourth order, within the tolerance for 0.12 either way: the vertex is somewhere in that.
    const BRep a = moved(BRep::create_cylinder(5, 10), 0, 0, -5), b = a.transformed(Xform::translation(5, 0, 0) * Xform::rotation_x(90, true));
    const bop::DS ds = bop::fill(a, b, 0.0);
    int touches = 0;
    for (const bop::Vertex& v : ds.vertices)
        touches += v.operand < 0 && v.sd < 0 && std::abs(v.point[0]) < 1e-6 && std::abs(std::abs(v.point[1]) - 5) < 1e-6 && std::abs(v.point[2]) < 0.12;
    MINI_CHECK(touches == 2);
    bop::Report shared, joined;
    const double common = bop::apply(a, b, bop::Operation::Intersection, 0.0, &shared).volume_exact(), sum = bop::apply(a, b, bop::Operation::Union, 0.0, &joined).volume_exact();
    MINI_CHECK(shared.solid && shared.failure.empty() && joined.solid && joined.failure.empty());
    MINI_CHECK(std::abs(common - 290.3747) < 2e-3);
    MINI_CHECK(std::abs(common + sum - 2 * a.volume_exact()) < 1e-4);
}

MINI_TEST("BRep BOP", "Two Lobes Walked As One") {
    // A cylinder across a torus, its lowest ruling through the tube: at each end of that ruling the cylinder touches the outer equator and the section is a figure of eight, walked in one piece through the touch point. The vertex there holds both its ends and its middle.
    const BRep ring = BRep::create_torus(4, 1), rod = moved(BRep::create_cylinder(5, 10), 0, 0, -5).transformed(Xform::translation(0, 0, 5) * Xform::rotation_x(90, true));
    bop::Report report;
    const BRep common = bop::apply(ring, rod, bop::Operation::Intersection, 0.0, &report);
    MINI_CHECK(report.solid && report.failure.empty() && common.m_solids.size() == 2);
    MINI_CHECK(std::abs(common.volume_exact() - 12.57372) < 1e-4);
}

MINI_TEST("BRep BOP", "Coincident Balls With Different Poles") {
    // One ball twice, the poles of the second on the equator of the first: each seam lies half on the other's seam and half inside the other's face, a slit that cuts nothing off. The slit is an edge of the piece it lies in (PerformInternalShapes), so the two faces are bounded alike and are one.
    const BRep a = BRep::create_sphere(5), b = a.transformed(Xform::rotation_y(90, true));
    bop::Report shared, cut;
    const BRep common = bop::apply(a, b, bop::Operation::Intersection, 0.0, &shared), rest = bop::apply(a, b, bop::Operation::Difference, 0.0, &cut);
    MINI_CHECK(shared.solid && shared.failure.empty() && cut.failure.empty());
    MINI_CHECK(std::abs(common.volume_exact() - 500.0 * Tolerance::PI / 3.0) < 1e-6 && rest.face_count() == 0);
}

MINI_TEST("BRep BOP", "Vertex Covering Where Its Pcurves Cross") {
    // CorrectWires: a pcurve that leaves its vertex across its neighbour's meets it again two ninths along, and the vertex grows to hold that crossing. One that leaves along an ellipse inside the circle its neighbour runs on crosses nothing, though their chords do.
    BRep b = BRep::from_polylines({Polyline(std::vector<Point>{Point(0, 0, 0), Point(4, 0, 0), Point(4, 4, 0), Point(0, 4, 0), Point(0, 0, 0)})});
    const int v = b.m_edges[0].end_vertex;
    BRepCurveOnSurface &first = b.m_edges[0].pcurves[0], &second = b.m_edges[1].pcurves[0];
    const Surface& s = b.m_surfaces[first.surface_index];
    const Curve2d p0 = b.m_curves_2d[first.curve_2d_index], p1 = b.m_curves_2d[second.curve_2d_index];
    const Point at = p1.point_at(p1.domain().first), before = p0.point_at(p0.domain().first), after = p1.point_at(p1.domain().second);
    const Vector back = before - at, on = after - at;
    MINI_CHECK(b.m_edges[1].start_vertex == v && s.point_at(at[0], at[1]).distance(b.m_vertices[v].point) < 1e-12);
    BRep crossed = b;
    crossed.m_edges[1].pcurves[0].range = {0.0, 0.0};
    crossed.m_edges[1].pcurves[0].curve_2d_index = crossed.add_curve_2d(Curve2d(NurbsCurve::create(false, 2, {at, at + back * 0.5 - on * 0.25, after})));
    bop::cover_crossings(crossed);
    const Point met = at + back * (2.0 / 9.0);
    MINI_CHECK(std::abs(crossed.m_vertices[v].tolerance - 1.01 * s.point_at(met[0], met[1]).distance(b.m_vertices[v].point)) < 1e-9);
    BRep beside = b;
    const Vector x = back / back.magnitude(), y = on / on.magnitude();
    const double r = 0.5 * back.magnitude();
    const Point centre = at - x * r;
    beside.m_edges[0].pcurves[0].range = beside.m_edges[1].pcurves[0].range = {0.0, 0.0};
    beside.m_edges[0].pcurves[0].curve_2d_index = beside.add_curve_2d(Curve2d(Curve::circle(centre, x, y, r, -1.3, 0.0)));
    beside.m_edges[1].pcurves[0].curve_2d_index = beside.add_curve_2d(Curve2d(Curve::ellipse(centre, x, y * -1.0, r, 0.999 * r, 0.0, 1.0)));
    bop::cover_crossings(beside);
    MINI_CHECK(beside.m_vertices[v].tolerance == b.m_vertices[v].tolerance);
}

MINI_TEST("BRep BOP", "Same Domain Faces Within Their Edges' Tolerances") {
    // AreFacesSameDomain: faces between the same edges are one where a point of the first is on the second within the tolerances of the faces and of those edges. A cylinder and one five millionths wider with edges loose by a hundred thousandth.
    const BRep a = BRep::create_cylinder(1, 2);
    BRep b = BRep::create_cylinder(1 + 5e-6, 2);
    for (BRepVertex& v : b.m_vertices)
        v.tolerance = 1e-5;
    for (BRepEdge& e : b.m_edges)
        e.tolerance = 1e-5;
    for (bop::Operation operation : {bop::Operation::Union, bop::Operation::Intersection}) {
        bop::Report report;
        const BRep result = bop::apply(a, b, operation, 0.0, &report);
        MINI_CHECK(report.solid && report.failure.empty() && result.face_count() == 3);
        MINI_CHECK(std::abs(result.volume_exact() - 2 * Tolerance::PI) < 1e-4);
    }
}

MINI_TEST("BRep BOP", "Blocks Between The Same Vertices") {
    // PerformEE, PerformEF: a loose cylinder against itself turned 5 degrees about an axis a ten thousandth off its own. Each rim is cut by the other's vertex in two; the blocks of two rims between the same vertices lie on each other and are common (IntTools_EdgeEdge::IsCoincident), and where one passes through the side of the other solid, a hundred thousandth off its rim, no vertex is made.
    BRep a = BRep::create_cylinder(1, 2);
    for (BRepVertex& v : a.m_vertices)
        v.tolerance = 1e-5;
    for (BRepEdge& e : a.m_edges)
        e.tolerance = 1e-5;
    const BRep b = a.transformed(Xform::translation(1e-4, 0, 0) * Xform::rotation_z(5, true) * Xform::translation(-1e-4, 0, 0));
    const bop::DS ds = bop::fill(a, b, 0.0);
    int common = 0;
    for (const bop::PaveBlock& block : ds.blocks)
        common += block.edge >= 0 && block.common >= 0 && !ds.brep(ds.edges[block.edge].operand).m_edges[ds.edges[block.edge].local].pcurves.empty() && ds.edges[block.edge].blocks.size() == 2;
    MINI_CHECK(common == 8 && ds.ef_vertices.empty());
    bop::Report report;
    const BRep both = bop::apply(a, b, bop::Operation::Union, 0.0, &report);
    MINI_CHECK(report.solid && report.failure.empty() && std::abs(both.volume_exact() - 2 * Tolerance::PI) < 1e-3);
}

MINI_TEST("BRep BOP", "Edge Lying On A Face Over A Part") {
    // IntTools_EdgeFace: a freeform cylinder and itself lifted half its height and turned 30 degrees. The seam of each lies on the side of the other over half its length and leaves it at a rim: a vertex is made at the rims alone.
    const BRep a = BRep::create_cylinder(1, 2).as_nurbs(false), b = a.transformed(Xform::translation(0, 0, 1) * Xform::rotation_z(30, true));
    double lo = 1e300, hi = -1e300;
    for (const BRepVertex& v : a.m_vertices)
        lo = std::min(lo, v.point[2]), hi = std::max(hi, v.point[2]);
    const bop::DS ds = bop::fill(a, b, 0.0);
    for (const bop::Vertex& v : ds.vertices)
        MINI_CHECK(v.operand >= 0 || v.sd >= 0 || std::abs(v.point[2] - hi) < 1e-6 || std::abs(v.point[2] - lo - 1) < 1e-6);
    bop::Report joined, shared;
    const BRep both = bop::apply(a, b, bop::Operation::Union, 0.0, &joined), part = bop::apply(a, b, bop::Operation::Intersection, 0.0, &shared);
    MINI_CHECK(joined.solid && joined.failure.empty() && shared.solid && shared.failure.empty());
    MINI_CHECK(std::abs(both.volume_exact() - 3 * Tolerance::PI) < 1e-5 && std::abs(part.volume_exact() - Tolerance::PI) < 1e-5);
}

MINI_TEST("BRep BOP", "Touch Beside A Pave Outside The Face") {
    // PerformEF (CheckFacePaves, ForceInterfVF): a cylinder touching a box's upright face 0.0002 above its bottom edge stays within 2e-8 of that upright's corner, which lies outside the cylinder's quarter face. The touch is held by the EE pave on the face's rim, not absorbed by the corner below it.
    const BRep block = moved(BRep::create_box(20, 10, 1.0001), 10, 5, 1.49995);
    const BRep rod = moved(BRep::create_cylinder(0.9999, 22), -1, 9.0001, 1.0001).transformed(Xform::rotation_y(90, true));
    const BRep quarter = bop::apply(rod, moved(BRep::create_box(24, 2, 2), 10, 10.0001, 2.0001), bop::Operation::Intersection);
    const bop::DS ds = bop::fill(block, quarter, 0.0);
    for (const bop::Vertex& v : ds.vertices)
        MINI_CHECK(v.tolerance < 1e-6);
    bop::Report report;
    const BRep cut = bop::apply(block, quarter, bop::Operation::Difference, 0.0, &report);
    MINI_CHECK(report.solid && report.failure.empty());
}

MINI_TEST("BRep BOP", "Grazing Run Absorbed By Rim Pave") {
    // IntTools_EdgeFace::MakeType: a loose edge crossing a face's rim at a shallow angle stays within tolerance for two units into the face before rising past it; the run is one touch absorbed by the rim pave, not a second pave where it leaves the tolerance band.
    const BRep base = moved(BRep::create_box(10, 10, 2), 0, 0, 1);
    BRep wedge = moved(BRep::create_box(2, 10, 2), 0, -2, 3).transformed(Xform::translation(0, -5, 2) * Xform::rotation_x(0.00286, true) * Xform::translation(0, 5, -2));
    for (BRepVertex& v : wedge.m_vertices)
        v.tolerance = 1e-4;
    for (BRepEdge& e : wedge.m_edges)
        e.tolerance = 1e-4;
    const bop::DS ds = bop::fill(base, wedge, 0.0);
    for (const bop::Edge& e : ds.edges)
        MINI_CHECK(e.operand == 0 || e.blocks.size() <= 2);
    bop::Report report;
    const BRep united = bop::apply(base, wedge, bop::Operation::Union, 0.0, &report);
    MINI_CHECK(report.solid && report.failure.empty());
}

MINI_TEST("BRep BOP", "Loose Seam Pave Put On Analytic Section") {
    // IntTools_Context::IsVertexOnLine, ToleranceFF: a cylinder's seam bowed 4.5e-6 off its surface with edge tolerance 2.3e-6 crosses a cutting plane 4.5e-6 off the plane-cylinder section circle, within twice the vertex reach.
    BRep cyl = BRep::create_cylinder(5, 6);
    for (int i = 0; i < cyl.edge_count(); ++i)
        if (!cyl.m_edges[i].degenerated && cyl.m_edges[i].start_vertex != cyl.m_edges[i].end_vertex) {
            const Point a = cyl.m_vertices[cyl.m_edges[i].start_vertex].point, z = cyl.m_vertices[cyl.m_edges[i].end_vertex].point;
            const Point m(0.5 * (a[0] + z[0]) + 9e-6, 0.5 * (a[1] + z[1]), 0.5 * (a[2] + z[2]));
            cyl.m_edges[i].curve_3d_index = cyl.add_curve_3d(Curve(NurbsCurve::create(false, 2, {a, m, z})));
            cyl.m_edges[i].range = {0.0, 0.0};
            cyl.m_edges[i].tolerance = 2.3e-6;
            cyl.m_vertices[cyl.m_edges[i].start_vertex].tolerance = 2.3e-6;
            cyl.m_vertices[cyl.m_edges[i].end_vertex].tolerance = 2.3e-6;
        }
    cyl.transform(Xform::rotation_z(30, true));
    const BRep box = moved(BRep::create_box(20, 20, 6), 0, 0, 6);
    const bop::DS ds = bop::fill(cyl, box, 0.0);
    MINI_CHECK(!ds.ef_vertices.empty() && !ds.curves.empty() && !ds.curves[0].paves.empty());
    MINI_CHECK(ds.curves[0].paves[0].vertex == ds.real(std::get<2>(ds.ef_vertices[0])) && ds.log.empty());
    bop::Report report;
    const BRep cut = bop::apply(cyl, box, bop::Operation::Difference, 0.0, &report);
    MINI_CHECK(report.solid && report.failure.empty());
}

MINI_TEST("BRep BOP", "Grazing Section Subpiece Absorbed By Shared Edge") {
    const BRep a = moved(BRep::create_box(6, 6, 2), 0, 0, -1);
    const BRep cyl = BRep::create_cylinder(1, 3).transformed(Xform::translation(0, -1.5, 0.5) * Xform::rotation_x(80, true));
    BRep b = bop::apply(cyl, moved(BRep::create_box(6, 6, 4), 0, 0, 2), bop::Operation::Intersection, 0.0).as_nurbs(false);
    for (BRepFace& face : b.m_faces) {
        NurbsSurface s = b.m_surfaces[face.surface_index].nurbs();
        if (s.cv_count(0) < 4)
            continue;
        s.increase_degree(1, 4);
        for (int i = 0; i < s.cv_count(0); ++i) {
            const Point p = s.get_cv(i, 2);
            const double w = s.weight(i, 2);
            s.set_cv(i, 2, Point(p[0], p[1], p[2] - 1.2e-5 * w));
        }
        b.m_surfaces[face.surface_index] = Surface(s);
    }
    for (BRepEdge& e : b.m_edges)
        e.tolerance = std::max(e.tolerance, 4e-5);
    for (BRepVertex& v : b.m_vertices)
        v.tolerance = std::max(v.tolerance, 4e-5);
    const bop::DS ds = bop::fill(a, b, 0.0);
    for (const bop::Face& f : ds.faces)
        MINI_CHECK(f.sc_blocks.empty());
    bop::Report report;
    const BRep sum = bop::apply(a, b, bop::Operation::Union, 0.0, &report);
    MINI_CHECK(report.solid && report.failure.empty());
}

MINI_TEST("BRep BOP", "Shallow Rim Crossing Near Loose Face Boundary") {
    BRep a = moved(BRep::create_box(0.2, 0.2, 0.2), 0.1, 0, -0.1);
    for (int i = 0; i < a.edge_count(); ++i) {
        const Point p = a.m_vertices[a.m_edges[i].start_vertex].point, q = a.m_vertices[a.m_edges[i].end_vertex].point;
        if (std::abs(p[0]) < 1e-9 && std::abs(q[0]) < 1e-9 && std::abs(p[2]) < 1e-9 && std::abs(q[2]) < 1e-9) {
            a.m_edges[i].tolerance = 8e-4;
            a.m_vertices[a.m_edges[i].start_vertex].tolerance = 8e-4;
            a.m_vertices[a.m_edges[i].end_vertex].tolerance = 8e-4;
        }
    }
    BRep half = bop::apply(BRep::create_cylinder(0.09, 0.1), moved(BRep::create_box(0.2, 0.2, 0.2), 0, 0.1, 0.05), bop::Operation::Intersection, 0.0);
    half.transform(Xform::rotation_x(-4.5, true) * Xform::rotation_z(110, true) * Xform::translation(-0.09, 0, 0));
    half.transform(Xform::translation(0.011, 0.02, -0.00025));
    for (bop::Operation op : {bop::Operation::Difference, bop::Operation::Union, bop::Operation::Xor}) {
        bop::Report report;
        const BRep r = bop::apply(a, half, op, 0.0, &report);
        MINI_CHECK(report.solid && report.failure.empty() && r.volume_exact() > 0.0);
    }
}

MINI_TEST("BRep BOP", "ComputeLineLine Skew Loose Boxes And IsCoincident") {
    // IntTools_EdgeEdge::ComputeLineLine: two 0.16 boxes with tolerance 5e-4, one turned 1.5 degrees and lifted 2e-4, cross at vertices rather than coinciding along their straight edges.
    auto loose_box = [](const Xform& xf) {
        BRep b = BRep::create_box(0.16, 0.16, 0.16).transformed(xf);
        for (BRepVertex& v : b.m_vertices)
            v.tolerance = 5e-4;
        for (BRepEdge& e : b.m_edges)
            e.tolerance = 5e-4;
        return b;
    };
    const BRep a = loose_box(Xform::identity());
    const BRep b = loose_box(Xform::translation(0.0, 0.0, 2e-4) * Xform::rotation_z(1.5, true));
    double vols[5]{};
    const bop::Operation ops[5] = {bop::Operation::Intersection, bop::Operation::Union, bop::Operation::Difference, bop::Operation::ReverseDifference, bop::Operation::Xor};
    for (int i = 0; i < 5; ++i) {
        bop::Report report;
        const BRep r = bop::apply(a, b, ops[i], 0.0, &report);
        MINI_CHECK(report.solid && report.failure.empty());
        vols[i] = r.volume_exact();
    }
    const double va = 0.16 * 0.16 * 0.16;
    MINI_CHECK(std::abs((vols[0] + vols[2]) - va) < 1e-5 && std::abs(vols[1] - (2 * va - vols[0])) < 1e-5 && std::abs(vols[4] - (vols[2] + vols[3])) < 1e-5);

    // IntTools_EdgeEdge::IsCoincident and IntTools_EdgeFace::IsCoincident: aligned overlapping edges and an in-face edge with slight bow within tolerance form common / in blocks.
    const BRep c1 = moved(BRep::create_box(4, 4, 4), 0, 0, 0);
    const BRep c2 = moved(BRep::create_box(2, 4, 2), 0, 0, 1);
    const bop::DS ds = bop::fill(c1, c2, 0.0);
    MINI_CHECK(!ds.commons.empty());
    int in_total = 0;
    for (const bop::Face& f : ds.faces)
        in_total += static_cast<int>(f.in_blocks.size());
    MINI_CHECK(in_total > 0);
}

MINI_TEST("BRep BOP", "Tangent Slit Across Crown And Nurbs Void Shell") {
    // A rational NURBS barrel vault whose crown z = 16 touches a wider box z >= 16 along a dead-end slit on the box face: both vault halves stay outside the box.
    const BRep vault = BRep::create_cylinder(15, 24).transformed(Xform::translation(0, 0, -12) * Xform::rotation_y(90, true) * Xform::translation(0, 0, 1)).as_nurbs(false);
    const BRep base = bop::apply(vault, moved(BRep::create_box(24, 24, 20), 0, 0, 10), bop::Operation::Intersection);
    bop::Report rep_tan;
    const BRep untouched = bop::apply(base, moved(BRep::create_box(48, 48, 24), 0, 0, 28), bop::Operation::Difference, 0.0, &rep_tan);
    MINI_CHECK(rep_tan.solid && rep_tan.failure.empty() && std::abs(untouched.volume_exact() - base.volume_exact()) < 1e-4);

    // NURBS outer sphere with only seam/pole vertices enclosing an 8-vertex box cavity: boxes[h] must use the NURBS control hull so the cavity stays an inner void shell.
    const BRep outer_nurbs = BRep::create_sphere(10).as_nurbs(false);
    const BRep inner_box = BRep::create_box(8, 8, 8);
    bop::Report rep_void;
    const BRep hollow = bop::apply(outer_nurbs, inner_box, bop::Operation::Difference, 0.0, &rep_void);
    MINI_CHECK(rep_void.solid && rep_void.failure.empty() && hollow.solid_count() == 1 && hollow.shell_count() == 2);
}

MINI_TEST("BRep BOP", "PostTreatFF Crossing Sections And TreatVerticesEE") {
    const BRep bar_x = BRep::create_box(14, 3, 4).transformed(Xform::rotation_z(25, true) * Xform::translation(0, 0, 2));
    const BRep bar_y = BRep::create_box(3, 14, 4).transformed(Xform::rotation_z(-25, true) * Xform::translation(0, 0, 2));
    const BRep cross_bars = bop::apply(bar_x, bar_y, bop::Operation::Union);
    const BRep base = moved(BRep::create_box(20, 20, 6), 0, 0, -2);
    bop::Report rep;
    const BRep cut = bop::apply(base, cross_bars, bop::Operation::Difference, 0.0, &rep);
    MINI_CHECK(rep.solid && rep.failure.empty() && cut.is_solid());

    // Two orthogonal cylinders united and intersected with a tilted box passing through their saddle junction.
    const BRep cyl_a = BRep::create_cylinder(4, 16).transformed(Xform::translation(0, 0, -8));
    const BRep cyl_b = BRep::create_cylinder(3, 16).transformed(Xform::translation(0, 0, -8) * Xform::rotation_y(90, true));
    const BRep tee = bop::apply(cyl_a, cyl_b, bop::Operation::Union);
    bop::Report rep_tee;
    const BRep sliced = bop::apply(tee, BRep::create_box(10, 10, 10).transformed(Xform::rotation_z(30, true)), bop::Operation::Intersection, 0.0, &rep_tee);
    MINI_CHECK(rep_tee.solid && rep_tee.failure.empty() && sliced.is_solid());
}
