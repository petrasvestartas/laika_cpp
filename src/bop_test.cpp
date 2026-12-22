#include "bop.h"
#include "bop_builder_face.h"
#include "bop_ds.h"
#include "bop_ff.h"
#include "bop_filler_internal.h"
#include "brep_area.h"
#include "brep_check.h"
#include "brep_fillet.h"
#include "brep_measure.h"
#include "brep_sew.h"
#include "brep_sweep.h"
#include "mini_test.h"
#include "nurbssurface.h"
#include "xform.h"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>

using namespace laika_cpp;
using namespace laika_cpp::mini_test;

namespace {

BRep moved(BRep b, double x, double y, double z) {
    b.transform(Xform::translation(x, y, z));
    return b;
}

/// Whether the five results of a body and itself moved by a step far below its size hold what the step sweeps: half the integral of |n.e| over the skin, times the step.
bool crescents(const BRep& a, double x, double y, double z, double swept) {
    const BRep b = moved(a, x, y, z);
    const double whole = a.volume_exact(1e-5);
    const std::array<bop::Operation, 5> operations = {bop::Operation::Intersection, bop::Operation::Union,
        bop::Operation::Difference, bop::Operation::ReverseDifference, bop::Operation::Xor};
    const std::array<double, 5> volumes = {whole - swept, whole + swept, swept, swept, 2 * swept};
    bool right = true;
    for (int i = 0; i < 5; ++i) {
        bop::Report report;
        const BRep result = bop::apply(a, b, operations[i], 0.0, &report);
        right = right && report.solid && report.failure.empty() && std::abs(result.volume_exact(1e-5) - volumes[i]) < 1e-2 * swept;
    }
    return right;
}

/// Whether an operation gives no solid or one of the right volume
bool honest(const BRep& a, const BRep& b, bop::Operation operation, double volume, double slack) {
    bop::Report report;
    const BRep result = bop::apply(a, b, operation, 1e-7, &report);
    try {
        return !report.failure.empty() || std::abs(result.volume_exact(1e-3) - volume) < slack;
    } catch (const std::exception&) {
        return false;
    }
}

/// The same of a body and itself moved
bool honest(const BRep& a, double x, double y, double z, bop::Operation operation, double volume, double slack) {
    return honest(a, moved(a, x, y, z), operation, volume, slack);
}

/// The end arc of a fillet from the wall x = -hypot(1, 0.0099) down to the floor z = 0, which it dips 4.9e-5 under before it ends on it at x = 0.0099
Curve dipping(double y) {
    return Curve::circle(Point(0, y, 1), Vector(-1, 0, 0), Vector(0, 0, -1), std::hypot(1.0, 0.0099), 0.0, 0.5 * Tolerance::PI + std::atan(0.0099));
}

/// The area between the floor and the arc under it
double dip() {
    return (1 + 0.0099 * 0.0099) * std::atan(0.0099) - 0.0099;
}

/// Bernstein control value of x^n over [-12, 12] in degree 5.
double dome_power(int n, int i) {
    const std::array<double, 6> binom = {1.0, 5.0, 10.0, 10.0, 5.0, 1.0};
    std::array<double, 6> e{1.0};

    for (int k = 0; k < 5; ++k)
        for (int m = 5; m > 0; --m)
            e[m] += e[m - 1] * (k < i ? 12.0 : -12.0);

    return e[n] / binom[n];
}

/// A drum whose top is a dome rippled in eight sectors about its axis, with given edge and face tolerances.
BRep rippled_dome(double loose, double held, double s = 2.7e-7) {
    std::vector<Point> points;

    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) {
            const double x1 = dome_power(1, i);
            const double y1 = dome_power(1, j);
            const double x2 = dome_power(2, i);
            const double y2 = dome_power(2, j);
            const double x3 = dome_power(3, i);
            const double y3 = dome_power(3, j);
            const double x5 = dome_power(5, i);
            const double y5 = dome_power(5, j);
            const double z = 22.0 - 0.02 * (x2 + y2) + s * (100.0 * (x3 * y1 - x1 * y3) - x5 * y1 + x1 * y5);
            points.push_back(Point(x1, y1, z));
        }

    NurbsSurface top = NurbsSurface::create(
        false,
        false,
        5,
        5,
        6,
        6,
        points
    );
    top.set_domain(0, -2, 22);
    top.set_domain(1, -2, 22);
    BRep body = BRep::create_cylinder(10, 20);

    for (Surface& surface : body.m_surfaces)
        if (surface.kind() == Surface::Kind::Plane && surface.origin()[2] > 0)
            surface = Surface(top);

    for (BRepEdge& edge : body.m_edges)
        edge.tolerance = loose;

    for (BRepVertex& vertex : body.m_vertices)
        vertex.tolerance = loose;

    for (BRepFace& face : body.m_faces)
        face.tolerance = held;

    return body;
}

/// A body whose circular edges hold 6e-5
BRep loose_arcs(BRep body) {
    for (size_t e = 0; e < body.m_edges.size(); ++e)
        if (body.edge_curve(static_cast<int>(e)).kind() == Curve::Kind::Circle)
            body.m_edges[e].tolerance = 6e-5;
    body.update_tolerances();
    return body;
}

/// A body whose edges and vertices hold at least a tolerance
BRep loosened(BRep body, double tolerance) {
    for (BRepEdge& edge : body.m_edges)
        edge.tolerance = std::max(edge.tolerance, tolerance);
    for (BRepVertex& vertex : body.m_vertices)
        vertex.tolerance = std::max(vertex.tolerance, tolerance);
    return body;
}

/// A tube with a radial hole, and the same with the mouth of the hole in its bore fitted again and held no closer than stated
std::array<BRep, 2> bored(double radius, double held, double seam) {
    const BRep tube = bop::apply(BRep::create_cylinder(3, 1), moved(BRep::create_cylinder(2, 2), 0, 0, -0.5), bop::Operation::Difference);
    const BRep hole = BRep::create_cylinder(radius, 2).transformed(Xform::translation(0, 3.5, 0.5) * Xform::rotation_x(90, true) * Xform::rotation_z(seam, true));
    const BRep tight = bop::apply(tube, hole, bop::Operation::Difference);
    BRep loose = tight;
    for (int e = 0; e < loose.edge_count(); ++e) {
        BRepEdge& edge = loose.m_edges[e];
        const Curve mouth = loose.m_curves_3d[edge.curve_3d_index];
        const auto [t0, t1] = loose.edge_range(e);
        const Point middle = mouth.point_at(0.5 * (t0 + t1));
        if (mouth.kind() != Curve::Kind::Nurbs || std::abs(std::hypot(middle[0], middle[1]) - 2) > 1e-4)
            continue;
        std::vector<Point> through;
        for (int k = 0; k <= 64; ++k)
            through.push_back(mouth.point_at(t0 + (t1 - t0) * k / 64));
        const NurbsCurve fitted = NurbsCurve::create_interpolated(through, CurveNurbsKnotStyle::Uniform);
        edge.curve_3d_index = static_cast<int>(loose.m_curves_3d.size());
        loose.m_curves_3d.push_back(Curve(fitted));
        edge.range = {fitted.domain().first, fitted.domain().second};
        edge.tolerance = loose.m_vertices[edge.start_vertex].tolerance = loose.m_vertices[edge.end_vertex].tolerance = held;
    }
    return {tight, loose};
}

/// How many of the five results of such a tube and itself turned are no solid, or not the one the tight tube gives
int lost_mouths(double radius, double held, double seam, double turn, double slack) {
    const auto [tight, loose] = bored(radius, held, seam);
    const Xform turned = Xform::rotation_z(turn, true);
    int lost = 0;
    for (bop::Operation operation : {bop::Operation::Intersection, bop::Operation::Union, bop::Operation::Difference, bop::Operation::ReverseDifference, bop::Operation::Xor}) {
        bop::Report report;
        const BRep result = bop::apply(loose, loose.transformed(turned), operation, 1e-7, &report);
        const double volume = bop::apply(tight, tight.transformed(turned), operation, 1e-7).volume_exact(1e-7);
        lost += !report.solid || !report.failure.empty() || std::abs(result.volume_exact(1e-7) - volume) > slack * volume;
    }
    return lost;
}

/// A quarter of a ball about the origin, from -y round to x
BRep quarter_ball(double radius) {
    const Point low(0, 0, -radius), high(0, 0, radius);
    return brep_sweep::revolve(brep_sweep::face({brep_sweep::arc(low, Point(0, -radius, 0), high), Curve::line(high, low)}), Point(0, 0, 0), Vector(0, 0, 1), 0.5 * Tolerance::PI);
}

/// Whether the five results of a body and itself turned by 5 degrees about a line 5e-8 beside the z axis are solids, `common` the volume both have in common
bool turned_beside(const BRep& a, double common) {
    BRep b = a;
    b.transform(Xform::translation(5e-8, 0, 0) * Xform::rotation(Vector(0, 0, 1), 5, true) * Xform::translation(-5e-8, 0, 0));
    const double rest = a.volume_exact(1e-9) - common;
    const std::array<bop::Operation, 5> operations = {bop::Operation::Intersection, bop::Operation::Union,
        bop::Operation::Difference, bop::Operation::ReverseDifference, bop::Operation::Xor};
    const std::array<double, 5> volumes = {common, common + 2 * rest, rest, rest, 2 * rest};
    bool right = true;
    for (int i = 0; i < 5; ++i) {
        bop::Report report;
        const BRep result = bop::apply(a, b, operations[i], 1e-7, &report);
        right = right && report.solid && report.failure.empty() && std::abs(result.volume_exact(1e-9) - volumes[i]) < 1e-6;
    }
    return right;
}

NurbsCurve arch_top() {
    NurbsCurve top = NurbsCurve::create(false, 3, {Point(5, 0, 0), Point(5, 6, 0), Point(-5, 6, 0), Point(-5, 0, 0)});
    top.set_domain(0, 1);
    return top;
}

/// A freeform arch over a line of ten
BRep arch() {
    return brep_sweep::face({Curve(arch_top()), Curve::line(Point(-5, 0, 0), Point(5, 0, 0))});
}

/// A bar of one to two inside the arch extruded by three, between a floor and a top of its own
BRep bar(const NurbsCurve& top, double floor = 0.5) {
    const Point a = top.point_at_start(), b = top.point_at_end(), c(b[0], floor, 0), d(a[0], floor, 0);
    return moved(brep_sweep::extrude(brep_sweep::face({Curve(top), Curve::line(b, c), Curve::line(c, d), Curve::line(d, a)}), Vector(0, 0, 1)), 0, 0, 1);
}

/// Whether the union, the intersection and the two differences of a bar and the arch are solids of the right volumes, with nothing to note
bool noted_nothing(const BRep& bar, const BRep& arch, double outside, double away = 0.0) {
    const double whole = arch.volume_exact(1e-7), inside = bar.volume_exact(1e-7) - outside;
    const std::array<std::pair<bop::Operation, double>, 4> operations = {{{bop::Operation::Union, whole + outside}, {bop::Operation::Intersection, inside}, {bop::Operation::Difference, outside}, {bop::Operation::ReverseDifference, whole - inside}}};
    bool right = true;
    for (const auto& [operation, volume] : operations) {
        bop::Report report;
        const BRep result = bop::apply(moved(bar, away, 0, 0), moved(arch, away, 0, 0), operation, 0.0, &report);
        right = right && report.failure.empty() && report.log.empty() && (volume == 0.0 ? result.face_count() == 0 : report.solid && std::abs(moved(result, -away, 0, 0).volume_exact(1e-7) - volume) < 1e-5);
    }
    return right;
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

MINI_TEST("BRep BOP", "A Shape Given Twice Is Taken Once") {
    // A ring narrower than the tolerance of its circles: met with itself as another shape, the circles run together and the ring goes.
    BRep stepped = bop::apply(BRep::create_cylinder(1, 1), moved(BRep::create_cylinder(0.995, 1), 0, 0, 1), bop::Operation::Union);
    for (BRepEdge& edge : stepped.m_edges)
        edge.tolerance = 0.01;
    for (BRepVertex& vertex : stepped.m_vertices)
        vertex.tolerance = 0.01;
    MINI_CHECK(stepped.is_solid() && stepped.face_count() == 5);
    for (const auto& [operation, kept] : {std::pair{bop::Operation::Union, true}, std::pair{bop::Operation::Intersection, true}, std::pair{bop::Operation::Difference, false},
                                          std::pair{bop::Operation::ReverseDifference, false}, std::pair{bop::Operation::Xor, false}}) {
        bop::Report report;
        const BRep result = bop::apply(stepped, BRep(stepped), operation, 0.0, &report);
        MINI_CHECK(report.failure.empty() && report.solid == kept);
        MINI_CHECK(result.face_count() == (kept ? 5 : 0) && result.edge_count() == (kept ? stepped.edge_count() : 0) && result.vertex_count() == (kept ? stepped.vertex_count() : 0));
    }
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

MINI_TEST("BRep BOP", "State Among Many Segments") {
    // A disc with a round and a straight hole, its circles in chords that bulge: a point's state is told as by the shapes themselves, in any turn.
    const Curve outer = Curve::circle(Point(0, 0, 0), Vector(1, 0, 0), Vector(0, 1, 0), 1), hole = Curve::circle(Point(0.3, 0.2, 0), Vector(1, 0, 0), Vector(0, -1, 0), 0.3);
    for (int n : {8, 24, 500}) {
        bop::Region region;
        region.period = {2.5, 0.0};
        region.whole = true;
        for (const Curve* c : {&outer, &hole}) {
            std::vector<xyz> loop;
            std::vector<bop::Region::Arc> arcs;
            for (int k = 0; k < n; ++k) {
                const double t0 = 2 * Tolerance::PI * (k + 0.5) / n, t1 = 2 * Tolerance::PI * (k + 1.5) / n;
                loop.push_back(c->point_at(t0));
                arcs.push_back({c, t0, t1, c->radius() * (1 - std::cos(Tolerance::PI / n))});
            }
            region.add_loop(loop, -1, arcs);
        }
        region.add_loop({Point(-0.6, -0.5, 0), Point(-0.2, -0.5, 0), Point(-0.2, 0.1, 0)});
        bool same = true;
        for (int i = 0; i <= 90; ++i)
            for (int j = 0; j <= 90; ++j) {
                const Point p(-1.1 + 2.2 * i / 90, -1.1 + 2.2 * j / 90, 0);
                const double ring = 1 - std::hypot(p[0], p[1]), round = std::hypot(p[0] - 0.3, p[1] - 0.2) - 0.3, corner = std::max({p[0] + 0.2, -0.5 - p[1], p[1] + 0.5 - 1.5 * (p[0] + 0.6)});
                if (std::min({std::abs(ring), std::abs(round), std::abs(corner)}) < 2e-3)
                    continue;
                const int state = ring > 0 && round > 0 && corner > 0 ? 1 : -1;
                same = same && region.state(p) == state && region.state(Point(p[0] + 2.5, p[1], 0)) == state;
            }
        // Past the last chord up or down, halfway to its circle and as far beyond it.
        const double h = 0.5 * (1 - std::cos(Tolerance::PI / n));
        for (double side : {-1.0, 1.0})
            same = same && region.state(Point(0, side * (1 - h), 0)) == 1 && region.state(Point(0, side * (1 + h), 0)) == -1
                && region.state(Point(0.3, 0.2 + side * 0.3 * (1 - h), 0)) == -1 && region.state(Point(0.3, 0.2 + side * 0.3 * (1 + h), 0)) == 1;
        MINI_CHECK(same && region.state(Point(1, 0, 0)) == 0 && region.state(Point(-0.4, -0.5, 0)) == 0 && region.state(Point(-0.2, -0.1, 0)) == 0);
    }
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

MINI_TEST("BRep BOP", "Block Collapsed By The Merges Of A Later Edge") {
    const BRep drum = BRep::create_cylinder(1, 1);
    bop::DS ds;
    bop::detail::Filler filler{ds};
    filler.init(drum, moved(BRep::create_box(1, 1, 1), 5, 5, 5));
    int rim = -1;
    int seam = -1;

    for (size_t e = 0; e < ds.edges.size(); ++e) {
        const bop::Edge& edge = ds.edges[e];

        if (edge.operand != 0)
            continue;

        const Curve& c = ds.curve_of(edge);

        if (c.kind() == Curve::Kind::Circle && c.point_at(edge.t0)[2] < 0.5)
            rim = static_cast<int>(e);
        else if (c.kind() == Curve::Kind::Line)
            seam = static_cast<int>(e);
    }

    MINI_CHECK(rim >= 0);
    MINI_CHECK(seam >= 0);

    const bop::Edge& ring = ds.edges[rim];
    const bop::Edge& line = ds.edges[seam];
    const int end = ring.paves[1].vertex;
    const Point foot = ds.vertices[end].point;
    const Point near_point = ds.curve_of(ring).point_at(ring.t1 - 1e-6);

    MINI_CHECK(line.paves[0].vertex == end);
    MINI_CHECK(std::abs(near_point.distance(foot) - 1e-6) < 1e-9);

    const int near = ds.add_vertex(near_point, 1e-7);
    const int between = ds.add_vertex(foot + (near_point - foot) * 0.5, 6e-7);
    filler.add_pave(rim, near, ring.t1 - 1e-6);
    filler.add_pave(seam, between, line.t0 + 5e-7);
    filler.add_pave(seam, near, line.t0 + 1e-6);
    filler.make_blocks();
    const std::vector<int>& blocks = ds.edges[rim].blocks;

    MINI_CHECK(ds.real(near) == ds.real(end));
    MINI_CHECK(ds.real(between) == ds.real(end));
    MINI_CHECK(blocks.size() == 1);
    MINI_CHECK(ds.blocks[blocks[0]].first.vertex == ds.blocks[blocks[0]].last.vertex);
    MINI_CHECK(ds.blocks[blocks[0]].first.t == ring.t0);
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

MINI_TEST("BRep BOP", "Loose Corner Beside The End Of A Section") {
    // ExtendedTolerance: a vertex of an operand does not extend (IsNewShape). A box stands on a loose edge, its corner 1e-4 deep in the floor; the section of its bottom ends on the next edge, 7e-4 and 5e-4 from that corner, and the piece between them is an edge.
    const BRep floor = moved(BRep::create_box(2, 2, 1), 0, 0, -0.5);
    for (double tilt : {10.0, 14.0}) {
        BRep box = moved(BRep::create_box(0.4, 0.4, 0.4), 0.2, 0.2, 0.2);
        for (BRepEdge& e : box.m_edges) {
            BRepVertex &v = box.m_vertices[e.start_vertex], &w = box.m_vertices[e.end_vertex];
            if (std::max({v.point[1], v.point[2], w.point[1], w.point[2]}) < 1e-9)
                e.tolerance = v.tolerance = w.tolerance = 2e-4;
        }
        box.transform(Xform::translation(0, 0, -1e-4) * Xform::rotation_x(tilt, true) * Xform::rotation_z(-30, true));
        bop::Report report;
        const BRep wedge = bop::apply(floor, box, bop::Operation::Intersection, 0.0, &report);
        MINI_CHECK(report.solid && report.failure.empty() && wedge.face_count() == 4 && wedge.edge_count() == 7 && wedge.vertex_count() == 5);
    }
}

MINI_TEST("BRep BOP", "Vertex Of Crossing Edges Keeps Off What Is Held") {
    // Where the edge of one body runs along a face of the other, the vertex on it reaches for a section that stops beside it, not for one that another vertex ends.
    const auto counts = [](const BRep& a, bop::Operation operation, int faces, int edges, int vertices) {
        bop::Report report;
        const BRep r = bop::apply(a, a.transformed(Xform::rotation_x(30, true)), operation, 1e-7, &report);
        return report.solid && report.failure.empty() && r.face_count() == faces && r.edge_count() == edges && r.vertex_count() == vertices;
    };
    // Two ridges whose edges lie a hair under their widest place, where four branches of the section meet: one of them ends at the vertex.
    for (double below : {1.3e-3, 1.5e-3}) {
        const BRep rod = moved(BRep::create_cylinder(2.5, 40), 0, 0, -20).transformed(Xform::rotation_z(-90, true));
        MINI_CHECK(counts(bop::apply(rod, moved(BRep::create_box(20, 20, 100), 0, 10 - below, 0), bop::Operation::Intersection), bop::Operation::Intersection, 8, 15, 9));
    }
    // Two plates, a narrow side of each leaning out to a loose edge 3e-4 off it: the section of the sides has the crossings of like edges at its ends, 0.39 from where a loose edge crosses the other's tight one.
    BRep plate = BRep::create_box(6, 0.2, 12);
    const double off = 3.28e-4, lean = std::atan(off / 0.2);
    plate.m_surfaces[plate.m_faces[3].surface_index] = Surface::plane(Point(3, -0.1, -6), Vector(std::cos(lean), std::sin(lean), 0), Vector(-std::sin(lean), std::cos(lean), 0), {0, 0.2, 0, 12});
    for (int e : {2, 5, 10}) {
        BRepEdge& edge = plate.m_edges[e];
        edge.tolerance = plate.m_vertices[edge.start_vertex].tolerance = plate.m_vertices[edge.end_vertex].tolerance = off;
    }
    MINI_CHECK(brep_check::check(plate).valid());
    MINI_CHECK(counts(plate, bop::Operation::Union, 23, 45, 24));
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

MINI_TEST("BRep BOP", "Operand Edge Off Its Faces Between Its Control Points") {
    // An edge of a box with a bump a thousandth high between two of the 23 points its tolerance is measured at; the cut puts a point on it. The piece is as loose as the edge was, not looser.
    BRep box = BRep::create_box(10, 10, 10);
    for (BRepEdge& e : box.m_edges)
        if (const Point a = box.m_vertices[e.start_vertex].point, b = box.m_vertices[e.end_vertex].point; a[1] == b[1] && a[2] == b[2] && a[1] < 0 && a[2] > 0) {
            const double sign = b[0] > a[0] ? 1.0 : -1.0;
            const auto [t0, t1] = box.edge_range(static_cast<int>(&e - box.m_edges.data()));
            std::vector<Point> points{a, Point(0.2 - 0.1 * sign, a[1], a[2]), Point(0.2, a[1], a[2] + 1e-3), Point(0.2 + 0.1 * sign, a[1], a[2]), b};
            NurbsCurve bump = NurbsCurve::create(false, 1, points);
            for (int i = 0; i < 5; ++i)
                bump.set_nurbsknot(i, t0 + (t1 - t0) * std::abs(points[i][0] - a[0]) / 10.0);
            e.curve_3d_index = box.add_curve_3d(Curve(bump));
        }
    bop::Report report;
    const BRep rest = bop::apply(box, moved(BRep::create_box(10, 20, 20), 7.15, 0, 0), bop::Operation::Difference, 0.0, &report);
    MINI_CHECK(std::any_of(rest.m_edges.begin(), rest.m_edges.end(), [](const BRepEdge& e) { return e.tolerance > 9e-4; }));
    MINI_CHECK(report.solid && report.failure.empty() && std::abs(rest.volume_exact() - 715) < 1e-6);
}

MINI_TEST("BRep BOP", "Block Through A Wall Without Thickness") {
    // A pocket down to the plane of the bottom: its floor and the bottom are one over the other, facing apart, and the block's sides cross both. Which of the two a side meets first tells nothing.
    const auto square = [](double lo, double hi, double z) { return Polyline(std::vector<Point>{Point(lo, lo, z), Point(hi, lo, z), Point(hi, hi, z), Point(lo, hi, z), Point(lo, lo, z)}); };
    std::vector<Polyline> faces = {square(0, 30, 0), square(10, 20, 0), square(0, 30, 10)};
    for (const auto& [lo, hi] : {std::pair{0.0, 30.0}, std::pair{10.0, 20.0}})
        for (const auto& [x0, y0, x1, y1] : {std::array{lo, lo, hi, lo}, std::array{hi, lo, hi, hi}, std::array{hi, hi, lo, hi}, std::array{lo, hi, lo, lo}})
            faces.emplace_back(std::vector<Point>{Point(x0, y0, 0), Point(x1, y1, 0), Point(x1, y1, 10), Point(x0, y0, 10), Point(x0, y0, 0)});
    const BRep tub = BRep::from_polylines(faces, {{}, {}, {square(10, 20, 10)}}), block = moved(BRep::create_box(25, 6, 10), 27.5, 15, 0);
    MINI_CHECK(std::abs(tub.volume_exact() - 8000) < 1e-6);
    const std::array<bop::Operation, 4> operations = {bop::Operation::Intersection, bop::Operation::Union, bop::Operation::Difference, bop::Operation::ReverseDifference};
    const std::array<double, 4> volumes = {300, 8000 + 1500 - 300, 8000 - 300, 1500 - 300};
    for (int i = 0; i < 4; ++i) {
        bop::Report report;
        const BRep result = bop::apply(tub, block, operations[i], 0.0, &report);
        MINI_CHECK(report.solid && report.failure.empty());
        MINI_CHECK(std::abs(result.volume_exact() - volumes[i]) < 1e-6);
    }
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

MINI_TEST("BRep BOP", "Tops Crossing Where They Run Along Each Other") {
    // A box of 100 by 100 by 10 and the same box whose top is a bicubic patch with its four inner control points a thousandth up, up,
    // up and down: the tops share their rim and cross about one corner, their normals within 4.5e-5 of each other, so FF takes them
    // as running along each other and draws no section. B's top stands 1.29601168 over A's and A's 0.046003863 over B's; uncut, each
    // top lies on both sides of the other operand, and an operation gives no solid or the right one.
    BRep a = BRep::create_box(100, 100, 10).as_nurbs(false);
    int top = 0;
    const auto height = [&](int f) {
        const NurbsSurface& s = a.m_surfaces[a.m_faces[f].surface_index].nurbs();
        return s.point(0.5 * (s.domain(0).first + s.domain(0).second), 0.5 * (s.domain(1).first + s.domain(1).second))[2];
    };
    for (int f = 1; f < a.face_count(); ++f)
        if (height(f) > height(top))
            top = f;
    NurbsSurface flat = a.m_surfaces[a.m_faces[top].surface_index].nurbs();
    flat.increase_degree(0, 3);
    flat.increase_degree(1, 3);
    NurbsSurface bent = flat;
    const std::array<double, 4> lift = {1e-3, 1e-3, 1e-3, -1e-3};
    for (int k = 0; k < 4; ++k) {
        Point p = bent.get_cv(1 + k / 2, 1 + k % 2);
        p[2] += lift[k];
        bent.set_cv(1 + k / 2, 1 + k % 2, p);
    }
    BRep b = a;
    a.m_surfaces[a.m_faces[top].surface_index] = Surface(flat);
    b.m_surfaces[b.m_faces[top].surface_index] = Surface(bent);
    MINI_CHECK(honest(a, b, bop::Operation::Intersection, 1e5 - 0.046003863, 1e-3));
    MINI_CHECK(honest(a, b, bop::Operation::Union, 1e5 + 1.29601168, 1e-3));
    MINI_CHECK(honest(a, b, bop::Operation::Difference, 0.046003863, 1e-3));
    MINI_CHECK(honest(a, b, bop::Operation::ReverseDifference, 1.29601168, 1e-3));
}

/// A ring between radii 40 and 45 from 10 to 14 up, its outer corners rounded by 1.5, swept about z over an angle in degrees whose gap faces +x
static BRep rounded_ring(double angle) {
    const double h = 1.5 * std::sqrt(0.5);
    const Point p0(40, 0, 10), p1(43.5, 0, 10), p2(45, 0, 11.5), p3(45, 0, 12.5), p4(43.5, 0, 14), p5(40, 0, 14);
    const BRep ring = brep_sweep::revolve(brep_sweep::face({Curve::line(p0, p1), brep_sweep::arc(p1, Point(43.5 + h, 0, 11.5 - h), p2), Curve::line(p2, p3),
        brep_sweep::arc(p3, Point(43.5 + h, 0, 12.5 + h), p4), Curve::line(p4, p5), Curve::line(p5, p0)}), Point(0, 0, 0), Vector(0, 0, 1), angle * Tolerance::PI / 180);
    return ring.transformed(Xform::rotation_z(0.5 * (360 - angle), true));
}

/// What moving that ring by d along x sweeps, to first order: d times the area over which the lines along x pass in and out of it, twice where they cross
/// the hole but not the gap, once elsewhere within its outline (twice 45 by 1 and twice 43.5 by 1.5 and a quarter of the circle of 1.5)
static double rounded_ring_swept(double angle, double d) {
    const double outline = 45 + 2 * (43.5 * 1.5 + Tolerance::PI * 1.5 * 1.5 / 4);
    return d * (2 * 40 * 4 + 2 * outline - 2 * 40 * 4 * std::sin(0.5 * (360 - angle) * Tolerance::PI / 180));
}

MINI_TEST("BRep BOP", "Rounded Rings Whose Tori Cross Too Flat To Walk") {
    // The ring over 340 degrees and itself moved 1e-5 along x and tilted by 1e-10 about y: their tori cross where they pass the plane half way between the
    // axes, at the move over the radius (2.2e-7 radians), too flat to walk from the seeds there, and FF drew only the circle where the tubes touch. The
    // tori reached across the moved ring uncut, and every result lost the crescent along the outer half at -x (1e-5 by twice the outline, 0.00358). The
    // seeds lie on no section: FF says so, and the pieces of those faces that lie off the other face on both sides are asked again.
    const BRep a = rounded_ring(340);
    BRep b = moved(a, 1e-5, 0, 0);
    b.transform(Xform::rotation_y(1e-10));
    const double whole = a.volume_exact(1e-9), swept = rounded_ring_swept(340, 1e-5);
    for (const auto& [operation, volume] : {std::pair{bop::Operation::Intersection, whole - swept}, std::pair{bop::Operation::Union, whole + swept}}) {
        bop::Report report;
        const BRep result = bop::apply(a, b, operation, 1e-7, &report);
        MINI_CHECK(!report.failure.empty() || std::abs(result.volume_exact(1e-9) - volume) < 0.1 * swept);
    }
}

MINI_TEST("BRep BOP", "Rounded Rings Moved Ten Microns Across Their Axis") {
    // The ring above moved 1e-5 along x, untilted: the tori of its rounds part across their parallel axes and cross about their tubes in the plane
    // half way between, at 2.2e-7, where no walk goes; FF took only where their tops touch, and the pieces asked again lay on both sides. The closed
    // form draws those circles.
    const BRep a = rounded_ring(340), b = moved(a, 1e-5, 0, 0);
    const double whole = a.volume_exact(1e-9), swept = rounded_ring_swept(340, 1e-5);
    for (const auto& [operation, volume] : {std::pair{bop::Operation::Intersection, whole - swept}, std::pair{bop::Operation::Union, whole + swept}}) {
        bop::Report report;
        const BRep result = bop::apply(a, b, operation, 1e-7, &report);
        MINI_CHECK(report.failure.empty() && std::abs(result.volume_exact(1e-9) - volume) < 0.01 * swept);
    }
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

MINI_TEST("BRep BOP", "Section End Settled On Its Merged Vertex") {
    // PutPaveOnCurve: a straight section edge stopping short of the vertex its end was merged into ends at the vertex's foot on its line, on both faces; one within the operands' tolerance of its vertex stays.
    for (double tolerance : {1e-7, 0.06}) {
        BRep b = BRep::create_box(2, 2, 2);
        BRepEdge& e = b.m_edges[0];
        const auto [t0, t1] = b.edge_range(0);
        for (BRepCurveOnSurface& pc : e.pcurves) {
            const auto [p0, p1] = b.pcurve_range(pc, false);
            pc.range = {p0, p1 - 0.05 * (p1 - p0) / (t1 - t0)};
        }
        e.range = {t0, t1 - 0.05};
        b.m_vertices[e.end_vertex].tolerance = 0.1;
        bop::settle_ends(b, {0}, tolerance);
        const double end = tolerance < 0.05 ? t1 : t1 - 0.05;
        MINI_CHECK(std::abs(b.edge_range(0).second - end) < 1e-12 && b.edge_range(0).first == t0);
        MINI_CHECK(brep_check::deviation(b, 0) < 1e-12 && b.is_valid());
    }
    BRep closed = BRep::create_box(2, 2, 2);
    const auto [c0, c1] = closed.edge_range(0);
    BRepVertex& cv = closed.m_vertices[closed.m_edges[0].end_vertex];
    cv.point = cv.point - closed.m_curves_3d[closed.m_edges[0].curve_3d_index].x() * 0.05;
    cv.tolerance = 0.1;
    bop::settle_ends(closed, {0}, 1e-7);
    MINI_CHECK(closed.edge_range(0).first == c0 && closed.edge_range(0).second == c1);
}

MINI_TEST("BRep BOP", "Face Area Of An Open Loop") {
    // Pcurves that end a vertex tolerance apart: the area is the one of the loop closed between them, wherever the plane has its origin and axes.
    const std::array<std::array<Point, 2>, 4> lines = {{{Point(0, 0, 0), Point(0.97, 0, 0)}, {Point(1, 0.04, 0), Point(1, 1, 0)}, {Point(0.98, 1.01, 0), Point(0, 1, 0)}, {Point(-0.02, 0.96, 0), Point(0, 0.01, 0)}}};
    double exact = 0.0;
    for (int k = 0; k < 8; ++k) {
        const Point &p = lines[k / 2][k % 2], &q = lines[(k + 1) / 2 % 4][(k + 1) % 2];
        exact += 0.5 * (p[0] * q[1] - q[0] * p[1]);
    }
    for (double shift : {0.0, 7.0, -300.0})
        for (int turn = 0; turn < 4; ++turn) {
            const double c = std::cos(0.5 * turn * Tolerance::PI + 0.3), n = std::sin(0.5 * turn * Tolerance::PI + 0.3);
            const Point origin(shift, 0.5 * shift, 0.0);
            const Vector x(c, n, 0.0), y(-n, c, 0.0);
            BRep b;
            const int plane = b.add_surface(Surface::plane(origin, Vector(0, 0, 1), x));
            const auto uv = [&](const Point& p) { return Point((p - origin).dot(x), (p - origin).dot(y), 0.0); };
            std::vector<BRepRef> wire;
            for (const Point& corner : {Point(0, 0, 0), Point(1, 0, 0), Point(1, 1, 0), Point(0, 1, 0)})
                b.add_vertex(corner, 0.05);
            for (int k = 0; k < 4; ++k) {
                const Point p = uv(lines[k][0]), q = uv(lines[k][1]);
                wire.push_back({b.add_edge(b.add_curve_3d(Curve::line(lines[k][0], lines[k][1])), k, (k + 1) % 4, 1e-7), BRepOrientation::Forward});
                b.add_pcurve(wire.back().index, plane, b.add_curve_2d(Curve2d::line(p[0], p[1], q[0], q[1])));
            }
            b.add_face(plane, {{b.add_wire(wire), BRepOrientation::Forward}});
            MINI_CHECK(std::abs(brep_area::face(b, 0) - exact) < 1e-9);
        }
    // A loop round a cylinder ends a whole period from where it starts: nothing to close.
    MINI_CHECK(std::abs(brep_area::area(BRep::create_cylinder(1, 2)) - 6 * Tolerance::PI) < 1e-8);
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
    for (BRepFace& f : a.m_faces)
        f.tolerance = 1e-5;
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

MINI_TEST("BRep BOP", "Ellipse Ending On The Bound Of One Face") {
    // PutBoundPaveOnCurve: equal cylinders of two half faces each cross at 30 degrees through their middles. The halves part along loose lines beside the points where the cylinders touch; an ellipse of the section ends where it crosses such a line, inside the other face, and no edge meets the face there. That end is a vertex.
    const Curve half = Curve::circle(Point(0, 0, 0), Vector(1, 0, 0), Vector(0, 1, 0), 10, 0, Tolerance::PI), other_half = Curve::circle(Point(0, 0, 0), Vector(1, 0, 0), Vector(0, 1, 0), 10, Tolerance::PI, 2 * Tolerance::PI);
    BRep a = brep_sweep::extrude(brep_sweep::face({half, other_half}), Vector(0, 0, 50)).transformed(Xform::rotation_z(-1e-4));
    for (BRepEdge& e : a.m_edges)
        if (Curve& line = a.m_curves_3d[e.curve_3d_index]; line.kind() == Curve::Kind::Line) {
            const Point p = line.point_at(line.domain().first);
            line = line.transformed(Xform::translation(p[0] * 2.5e-5, p[1] * 2.5e-5, 0));
            e.tolerance = a.m_vertices[e.start_vertex].tolerance = a.m_vertices[e.end_vertex].tolerance = 3e-4;
        }
    const Xform tilt = Xform::translation(0, 0, 25) * Xform::rotation_x(30, true) * Xform::translation(0, 0, -25);
    const BRep b = a.transformed(tilt), plain = BRep::create_cylinder(10, 50), turned = plain.transformed(tilt);
    for (int k = 0; k < 5; ++k) {
        const bop::Operation operation = k == 0 ? bop::Operation::Intersection : k == 1 ? bop::Operation::Union : k == 4 ? bop::Operation::Xor : bop::Operation::Difference;
        bop::Report report;
        const BRep result = k == 3 ? bop::apply(b, a, operation, 1e-7, &report) : bop::apply(a, b, operation, 1e-7, &report);
        const BRep expected = k == 3 ? bop::apply(turned, plain, operation, 1e-7) : bop::apply(plain, turned, operation, 1e-7);
        MINI_CHECK(report.failure.empty() && std::abs(brep_measure::volume(result, 1e-7) - brep_measure::volume(expected, 1e-7)) < 1e-3);
    }
}

MINI_TEST("BRep BOP", "Top Of A Turned Slab Touching The Rounded Side Of The Other") {
    // PutBoundPaveOnCurve: the flat top of a slab runs into its rounded side at the rim, leaning off their tangent plane by 1.76e-8 (bmw Part51). Turned 5 degrees about an upright line, each top cuts the side of the other by less than 5e-8 in a band 2e-3 wide along the rim: an ellipse whose end on the bound of the top, where the faces touch, is no vertex. The results have the faces of slabs whose tops do not lean.
    const auto slabs = [](double lean) {
        const double r = 51.5, span = 1.4274;
        const Point rim(0, 0, r), far(0, 40, r - 40 * lean), down(0, -r * std::sin(span), r * std::cos(span));
        const BRep a = brep_sweep::extrude(brep_sweep::face({Curve::line(far, rim), Curve::circle(Point(0, 0, 0), Vector(0, 0, 1), Vector(0, -1, 0), r, 0.0, span), Curve::line(down, Point(0, down[1], 0)), Curve::line(Point(0, down[1], 0), Point(0, 40, 0)), Curve::line(Point(0, 40, 0), far)}), Vector(60, 0, 0));
        return std::pair{a, a.transformed(Xform::translation(30, 37, 0) * Xform::rotation_z(5, true) * Xform::translation(-30, -37, 0))};
    };
    const auto [a, b] = slabs(1.76e-8);
    const auto [plain, turned] = slabs(0.0);
    for (int k = 0; k < 5; ++k) {
        const bop::Operation operation = k == 0 ? bop::Operation::Intersection : k == 1 ? bop::Operation::Union : k == 4 ? bop::Operation::Xor : bop::Operation::Difference;
        bop::Report report;
        const BRep result = k == 3 ? bop::apply(b, a, operation, 1e-7, &report) : bop::apply(a, b, operation, 1e-7, &report);
        const BRep expected = k == 3 ? bop::apply(turned, plain, operation, 1e-7) : bop::apply(plain, turned, operation, 1e-7);
        MINI_CHECK(report.failure.empty() && result.face_count() == expected.face_count() && std::abs(brep_measure::volume(result, 1e-7) - brep_measure::volume(expected, 1e-7)) < 1e-2);
    }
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

MINI_TEST("BRep BOP", "Section Of A Swept Face Held To 5e-6") {
    // ToleranceFF: a section is held to at least 5e-6 where a face is no plane, cylinder, cone, sphere or torus, here a parabola swept along a line and about one
    const BRep profile = brep_sweep::face({Curve(NurbsCurve::create(false, 2, {Point(-1, 0, 0), Point(0, 2, 0), Point(1, 0, 0)})), Curve::line(Point(1, 0, 0), Point(-1, 0, 0))});
    for (const BRep& swept : {brep_sweep::extrude(profile, Vector(0, 0, 2)), brep_sweep::revolve(profile, Point(0, -1, 0), Vector(1, 0, 0), 0.5 * Tolerance::PI)}) {
        const BRep box = moved(BRep::create_box(4, 4, 1), 0, 0.5, 1);
        const bop::DS ds = bop::fill(swept, box, 0.0);
        int sections = 0;
        for (const bop::Section& c : ds.curves)
            if (const Surface::Kind k = ds.surface_of(ds.faces[c.face_a]).kind(); k == Surface::Kind::Extrusion || k == Surface::Kind::Revolution) {
                ++sections;
                MINI_CHECK(c.tolerance >= 5e-6);
            }
        MINI_CHECK(sections >= 2);
        bop::Report report;
        const BRep common = bop::apply(swept, box, bop::Operation::Intersection, 0.0, &report);
        MINI_CHECK(report.solid && report.failure.empty() && common.is_valid());
    }
}

MINI_TEST("BRep BOP", "A Ball That Touches An Edge Of A Box From Outside") {
    // The ball touches the box's top back edge and is tangent to its back face there: the faces only touch, and the edge meets the ball at that point without crossing it, so no section is missing and the common part is empty.
    const BRep box = BRep::create_box(4, 4, 4), ball = moved(BRep::create_sphere(1), 0, 3, 2);
    bop::Report report;
    const BRep common = bop::apply(box, ball, bop::Operation::Intersection, 0.0, &report);
    MINI_CHECK(report.failure.empty() && common.face_count() == 0);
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

MINI_TEST("BRep BOP", "Edge Crossing A Cylinder Twice At A Shallow Angle") {
    // IntTools_EdgeFace: a line that enters and leaves a cylinder 0.03 apart, at 0.014 to its surface, makes a vertex at each crossing.
    const double d = 0.9999, half = std::acos(d);
    const BRep a = BRep::create_cylinder(1, 4), b = moved(BRep::create_box(1, 6, 1), -d - 0.5, 0, 2);
    bop::Report report;
    const BRep common = bop::apply(a, b, bop::Operation::Intersection, 0.0, &report);
    MINI_CHECK(report.failure.empty() && report.solid);
    MINI_CHECK(common.face_count() == 4);
    MINI_CHECK(std::abs(common.volume_exact() - (half - d * std::sin(half))) < 1e-9);
}

MINI_TEST("BRep BOP", "Corner Edge Dipping Into A Cylinder") {
    // IntTools_EdgeFace: every root of a line with a cylinder is a vertex, whatever the angle: an edge 12 long that dips 0.0002 into the cylinder for 0.2 of its length.
    const BRep a = BRep::create_cylinder(1, 4);
    const BRep b = BRep::create_box(2, 2, 12).transformed(Xform::translation(-0.9998 - std::sqrt(2.0), 0, 2) * Xform::rotation_x(11.3, true) * Xform::rotation_z(45, true));
    bop::Report report;
    const BRep common = bop::apply(a, b, bop::Operation::Intersection, 0.0, &report);
    MINI_CHECK(report.failure.empty() && report.solid);
    MINI_CHECK(common.face_count() == 3 && common.vertex_count() == 2);
    bop::Report cut_report;
    const BRep cut = bop::apply(a, b, bop::Operation::Difference, 0.0, &cut_report);
    MINI_CHECK(cut_report.failure.empty() && cut_report.solid && cut.face_count() == 5);
}

MINI_TEST("BRep BOP", "Run On A Face Ending At A Pave") {
    // PerformEF: the common part of an edge with a face it lies in ends at the pave where the edge leaves the face, not at a vertex of its own beside it.
    const BRep a = BRep::create_box(4, 4, 2).as_nurbs(false);
    for (const auto& [x, y] : {std::pair{2.0, 0.3}, std::pair{1.7, 1.9}, std::pair{2.3, -0.7}}) {
        const BRep b = moved(BRep::create_cylinder(1.5, 2), x, y, -1).as_nurbs(false);
        const bop::DS ds = bop::fill(a, b, 0.0);
        int made = 0;
        for (const bop::Vertex& v : ds.vertices)
            made += v.operand < 0 && v.sd < 0;
        MINI_CHECK(made == 4);
        for (bop::Operation operation : {bop::Operation::Intersection, bop::Operation::Union, bop::Operation::Difference, bop::Operation::ReverseDifference}) {
            bop::Report report;
            const BRep result = bop::apply(a, b, operation, 0.0, &report);
            MINI_CHECK(report.failure.empty() && report.solid);
        }
    }
}

MINI_TEST("BRep BOP", "Same Domain Strip Between Two Seams In Another Turn") {
    // AreFacesSameDomain: a point of a piece is looked for on the other face in every turn of its surface: two equal cylinders and tori a few degrees apart, their loops laid out past the first turn.
    for (int k = 0; k < 4; ++k) {
        BRep a = k % 2 ? BRep::create_torus(3, 1) : BRep::create_cylinder(1, 2);
        const double turn = 100.0 * Tolerance::PI / 180.0;
        for (int si = 0; si < static_cast<int>(a.m_surfaces.size()); ++si) {
            if (a.m_surfaces[si].kind() == Surface::Kind::Plane)
                continue;
            a.m_surfaces[si].transform(Xform::rotation_z(-turn));
            for (BRepEdge& e : a.m_edges)
                for (BRepCurveOnSurface& pc : e.pcurves)
                    if (pc.surface_index == si)
                        for (int c : {pc.curve_2d_index, pc.curve_2d_index_2})
                            if (c >= 0)
                                a.m_curves_2d[c].transform(Xform::translation(turn, 0, 0));
        }
        const BRep b = a.transformed(Xform::rotation_z(k < 2 ? 5 : -5, true));
        for (bop::Operation operation : {bop::Operation::Intersection, bop::Operation::Union}) {
            bop::Report report;
            const BRep result = bop::apply(a, b, operation, 0.0, &report);
            MINI_CHECK(report.failure.empty() && report.solid);
            MINI_CHECK(result.face_count() == (k % 2 ? 2 : 4) && result.vertex_count() == (k % 2 ? 2 : 4));
        }
    }
}

MINI_TEST("BRep BOP", "Hole A Turn Away From Its Face") {
    // ShapeFix_Face::FixOrientation: a hole lies in the turn of its outer loop, wherever its pcurves were given. A tube bored through one wall, and itself turned about its axis by less than the bore is wide.
    const BRep tube = bop::apply(BRep::create_cylinder(2, 4), BRep::create_cylinder(1.5, 4), bop::Operation::Difference);
    BRep bore = BRep::create_cylinder(0.5, 4);
    bore.transform(Xform::rotation(Vector(1, 0, 0), -90, true));
    const BRep bored = bop::apply(tube, moved(bore, 0, 0, 2), bop::Operation::Difference);
    for (double turn : {0.0, -2.0 * Tolerance::PI, 2.0 * Tolerance::PI}) {
        BRep a = bored;
        for (const BRepFace& f : a.m_faces)
            for (size_t w = 1; w < f.wires.size(); ++w)
                for (const BRepRef& use : a.wire_edges(f.wires[w]))
                    for (const BRepCurveOnSurface& pc : a.m_edges[use.index].pcurves)
                        if (pc.surface_index == f.surface_index && a.m_surfaces[f.surface_index].kind() == Surface::Kind::Cylinder)
                            a.m_curves_2d[pc.curve_2d_index].transform(Xform::translation(turn, 0, 0));
        const BRep b = a.transformed(Xform::rotation_z(10, true));
        for (const auto& [op, faces, edges, vertices, volume] : {std::tuple{bop::Operation::Intersection, 9, 21, 14, 21.4439607}, std::tuple{bop::Operation::Union, 13, 27, 16, 21.7444815}, std::tuple{bop::Operation::Difference, 4, 6, 4, 0.150260378}}) {
            bop::Report report;
            const BRep result = bop::apply(a, b, op, 0.0, &report);
            MINI_CHECK(report.solid && report.failure.empty() && result.face_count() == faces && result.edge_count() == edges && result.vertex_count() == vertices);
            MINI_CHECK(report.solid && std::abs(result.volume_exact() - volume) < 1e-6);
        }
    }
}

MINI_TEST("BRep BOP", "Tangent Sphere Internal Vertices") {
    const BRep box = BRep::create_box(12, 12, 12);
    const BRep sph = moved(BRep::create_sphere(3), -3, -3, 3);
    const auto has_near = [](const BRep& b, const Point& p) {
        return std::any_of(b.m_vertices.begin(), b.m_vertices.end(), [&](const BRepVertex& v) { return v.point.distance(p) < 1e-5; });
    };
    bop::Report rep_u, rep_i, rep_d;
    const BRep u = bop::apply(box, sph, bop::Operation::Union, 0.0, &rep_u);
    const BRep inter = bop::apply(box, sph, bop::Operation::Intersection, 0.0, &rep_i);
    const BRep diff = bop::apply(box, sph, bop::Operation::Difference, 0.0, &rep_d);
    MINI_CHECK(rep_u.solid && rep_u.failure.empty() && u.face_count() == 6 && u.edge_count() == 12 && u.vertex_count() == 11);
    MINI_CHECK(rep_i.solid && rep_i.failure.empty() && inter.face_count() == 1 && inter.edge_count() == 3 && inter.vertex_count() == 4);
    MINI_CHECK(rep_d.solid && rep_d.failure.empty() && diff.face_count() == 7 && diff.edge_count() == 15 && diff.vertex_count() == 12);
    for (const BRep* r : {&u, &diff})
        MINI_CHECK(has_near(*r, Point(-6, -3, 3)) && has_near(*r, Point(-3, -6, 3)) && has_near(*r, Point(-3, -3, 6)));
    MINI_CHECK(has_near(inter, Point(-6, -3, 3)) && has_near(inter, Point(-3, -6, 3)));

    // IntAna_QuadQuadGeo::Perform(gp_Pln, gp_Sphere): a sphere separated from a plane by 1e-8 (< fuzzy) emits no tangent point.
    const BRep apart = moved(BRep::create_sphere(0.15), -0.3, -0.4 - 1e-8, -0.3);
    const BRep slab = moved(BRep::create_box(1.0, 0.5, 1.0), 0.0, 0.0, 0.0);
    bop::Report rep_apart;
    const BRep cut_apart = bop::apply(apart, slab, bop::Operation::Difference, 1e-7, &rep_apart);
    MINI_CHECK(rep_apart.solid && rep_apart.failure.empty() && cut_apart.face_count() == 1 && cut_apart.edge_count() == 3 && cut_apart.vertex_count() == 2);
}

MINI_TEST("BRep BOP", "Internal Wire Edge Skipped By Area Check And Mesher") {
    BRep box = BRep::create_box(10, 10, 10);
    const double area_before = brep_area::face(box, 0, 1e-7);
    const int surf = box.m_faces[0].surface_index;
    const Surface& s = box.m_surfaces[surf];
    const auto [u0, v0] = s.closest_parameters(s.point_at(0.25, 0.25));
    const auto [u1, v1] = s.closest_parameters(s.point_at(0.75, 0.75));
    const int va = box.add_vertex(s.point_at(u0, v0), 1e-7), vb = box.add_vertex(s.point_at(u1, v1), 1e-7);
    const int c3 = box.add_curve_3d(Curve(NurbsCurve::create(false, 1, {s.point_at(u0, v0), s.point_at(u1, v1)})));
    const int c2 = box.add_curve_2d(Curve2d(NurbsCurve::create(false, 1, {Point(u0, v0, 0), Point(u1, v1, 0)})));
    const int edge = box.add_edge(c3, va, vb, 1e-7);
    box.add_pcurve(edge, surf, c2, -1);
    box.m_faces[0].wires.push_back({box.add_wire({{edge, BRepOrientation::Internal}}), BRepOrientation::Forward});
    MINI_CHECK(brep_check::check(box).valid() && std::abs(brep_area::face(box, 0, 1e-7) - area_before) < 1e-9 && box.face_meshes().size() == 6);
}

MINI_TEST("BRep BOP", "MakeInternalWires Emits Slit Edge On Cut Face") {
    const BRep box = BRep::create_box(10, 10, 10);
    const BRep prism = BRep::create_box(4, 4, 4).transformed(Xform::translation(0, 0, 5.0 - 2.0 * std::sqrt(2.0)) * Xform::rotation_x(45, true));
    bop::Report rep_u, rep_d;
    const BRep u = bop::apply(box, prism, bop::Operation::Union, 0.0, &rep_u);
    const BRep d = bop::apply(box, prism, bop::Operation::Difference, 0.0, &rep_d);
    const auto internal_uses = [](const BRep& b) {
        int count = 0;
        for (const BRepFace& f : b.m_faces)
            for (const BRepRef& w : f.wires)
                for (const BRepRef& e : b.wire_edges(w))
                    count += e.orientation == BRepOrientation::Internal;
        return count;
    };
    MINI_CHECK(rep_u.solid && rep_u.failure.empty() && u.face_count() == 6 && u.edge_count() == 13 && u.vertex_count() == 10 && internal_uses(u) == 1);
    MINI_CHECK(rep_d.solid && rep_d.failure.empty() && d.face_count() == 12 && d.edge_count() == 24 && d.vertex_count() == 16 && internal_uses(d) == 1);
    double total_area = 0.0;
    for (int fi = 0; fi < u.face_count(); ++fi)
        total_area += brep_area::face(u, fi, 1e-7);
    MINI_CHECK(std::abs(total_area - 600.0) < 1e-5 && std::abs(u.volume_exact() - 1000.0) < 1e-5 && std::abs(d.volume_exact() - 936.0) < 1e-5 && u.face_meshes().size() == 6);
}

MINI_TEST("BRep BOP", "Notched Cylinder Cut Above Its Seam") {
    BRep notched = bop::apply(BRep::create_cylinder(3.0, 10.0), moved(BRep::create_box(6.0, 8.0, 6.0), 2.0, 0.0, 8.0), bop::Operation::Difference);
    for (BRepEdge& e : notched.m_edges)
        if (!e.degenerated && notched.m_curves_3d[e.curve_3d_index].kind() == Curve::Kind::Line) {
            e.curve_3d_index = notched.add_curve_3d(Curve::line(notched.m_vertices[e.start_vertex].point, notched.m_vertices[e.end_vertex].point));
            e.range = {0.0, 0.0};
        }
    const BRep cutter = BRep::create_box(8.0, 8.0, 2.0).transformed(Xform::translation(0.0, 0.0, 7.5) * Xform::rotation_y(5, true));
    bop::Report report;
    const BRep slice = bop::apply(notched, cutter, bop::Operation::Intersection, 0.0, &report);
    MINI_CHECK(report.solid && report.failure.empty() && slice.is_valid());
    MINI_CHECK(slice.face_count() == 4 && slice.edge_count() == 6 && slice.vertex_count() == 4);
}

MINI_TEST("BRep BOP", "Trimmed Quadric Quartic Without Singular Origin") {
    const BRep cyl = moved(BRep::create_cylinder(85.0, 45.0), 0.0, 70.5, 2.5);
    const BRep sph = moved(BRep::create_sphere(9.0), -21.0, -9.0, 11.0);
    bop::Report report;
    const BRep lens = bop::apply(cyl, sph, bop::Operation::Intersection, 0.0, &report);
    MINI_CHECK(report.solid && report.failure.empty() && lens.is_valid());
    MINI_CHECK(lens.face_count() == 3 && lens.edge_count() == 6 && lens.vertex_count() == 4);
}

MINI_TEST("BRep BOP", "Closed Section In Two Pieces Along A Closed Edge") {
    // IsExistingPaveBlock: half a torus, cut by a tilted plane and turned about the axis, lies in the torus with its two ovals on it. The section of a cap with the torus is the oval, returned in two pieces from the seam of the torus: they are the edge, which is not cut where they join.
    const BRep a = BRep::create_torus(3, 1);
    for (double tilt : {20.0, 25.0, 30.0}) {
        const BRep half = bop::apply(a, BRep::create_box(10, 10, 4).transformed(Xform::rotation_y(tilt, true) * Xform::translation(0, 0, 2)), bop::Operation::Intersection);
        const BRep b = half.transformed(Xform::rotation_z(5, true));
        const std::array<std::array<int, 3>, 3> counts = {{{5, 7, 4}, {4, 8, 4}, {3, 3, 2}}};
        int k = 0;
        for (bop::Operation operation : {bop::Operation::Intersection, bop::Operation::Union, bop::Operation::Difference}) {
            bop::Report report;
            const BRep result = bop::apply(a, b, operation, 0.0, &report);
            MINI_CHECK(report.failure.empty() && report.solid);
            MINI_CHECK(result.face_count() == counts[k][0] && result.edge_count() == counts[k][1] && result.vertex_count() == counts[k][2]);
            ++k;
        }
    }
}

MINI_TEST("BRep BOP", "Rim On A Sphere") {
    // ProcessExistingPaveBlocks: a section that runs along a whole rim is that rim. The vertex it starts at ends no new edge, so it does not cut the rim.
    const BRep ball = BRep::create_sphere(std::sqrt(2.0));
    const Xform place = Xform::translation(-1, 0, 0) * Xform::rotation_y(-90, true) * Xform::rotation_z(20, true);
    const std::array<BRep, 2> bodies = {BRep::create_cone(1, 2).transformed(place), BRep::create_cylinder(1, 2).transformed(place)};
    const std::array<std::array<std::array<int, 3>, 4>, 2> counts = {{{{{2, 1, 1}, {2, 6, 4}, {2, 3, 2}, {2, 4, 3}}}, {{{2, 1, 1}, {3, 6, 4}, {3, 3, 2}, {2, 4, 3}}}}};
    const std::array<bop::Operation, 4> operations = {bop::Operation::Intersection, bop::Operation::Union, bop::Operation::Difference, bop::Operation::ReverseDifference};
    for (int body = 0; body < 2; ++body)
        for (int i = 0; i < 4; ++i) {
            bop::Report report;
            const BRep result = bop::apply(bodies[body], ball, operations[i], 0.0, &report);
            MINI_CHECK(report.solid && report.failure.empty());
            MINI_CHECK(result.face_count() == counts[body][i][0] && result.edge_count() == counts[body][i][1] && result.vertex_count() == counts[body][i][2]);
        }
}

MINI_TEST("BRep BOP", "Periodic B-Spline Extrusion And Cylinder") {
    const BRep section = brep_sweep::face({Curve(NurbsCurve::create(true, 3, {
        Point(3.5, -8, 0), Point(4.5, -8, -1.5), Point(8, -8, -1.5), Point(12, -8, -1),
        Point(12, -8, 1), Point(8, -8, 1.5), Point(4.5, -8, 1.5)}))});
    const BRep prism = brep_sweep::extrude(section, Vector(0, 16, 0));
    const BRep cyl = BRep::create_cylinder(5.5, 18).transformed(Xform::translation(0, 0, -9));
    bop::Report r0, r1, rd, ru;
    const BRep i0 = bop::apply(prism, cyl, bop::Operation::Intersection, 0.0, &r0);
    const BRep i1 = bop::apply(cyl, prism, bop::Operation::Intersection, 0.0, &r1);
    const BRep d0 = bop::apply(prism, cyl, bop::Operation::Difference, 0.0, &rd);
    const BRep u0 = bop::apply(prism, cyl, bop::Operation::Union, 0.0, &ru);
    MINI_CHECK(r0.solid && r0.failure.empty() && r0.log.empty());
    MINI_CHECK(r1.solid && r1.failure.empty() && r1.log.empty());
    MINI_CHECK(rd.solid && rd.failure.empty() && rd.log.empty());
    MINI_CHECK(ru.solid && ru.failure.empty() && ru.log.empty());
    MINI_CHECK(i0.face_count() == 4 && i1.face_count() == 4);
    MINI_CHECK(std::abs(i0.volume_exact() - i1.volume_exact()) < 1e-9);
    MINI_CHECK(std::abs(i0.volume_exact() + d0.volume_exact() - prism.volume_exact()) < 1e-7);
}

MINI_TEST("BRep BOP", "Tilted Cones Planar Ellipse Without Duplicate Spline") {
    const BRep raw = BRep::create_cone(26, 105).transformed(Xform::translation(0, 0, 15));
    const BRep clip = moved(BRep::create_box(80, 80, 64), 0, 0, 48);
    const BRep frustum = bop::apply(raw, clip, bop::Operation::Intersection);
    const BRep tilted = frustum.transformed(Xform::translation(0, 0, 40) * Xform::rotation_x(30, true) * Xform::translation(0, 0, -40));
    int cone_a = -1, cone_b = -1;
    for (int i = 0; i < frustum.face_count(); ++i)
        if (frustum.m_surfaces[frustum.m_faces[i].surface_index].kind() == Surface::Kind::Cone)
            cone_a = i;
    for (int i = 0; i < tilted.face_count(); ++i)
        if (tilted.m_surfaces[tilted.m_faces[i].surface_index].kind() == Surface::Kind::Cone)
            cone_b = i;
    MINI_CHECK(cone_a >= 0 && cone_b >= 0);
    const bop_ff::Result ff = bop_ff::intersect(frustum, cone_a, tilted, cone_b, 1e-7);
    MINI_CHECK(!ff.curves.empty() && ff.curves.size() <= 10);
    bop::Report ri, rd, rr;
    const BRep common = bop::apply(frustum, tilted, bop::Operation::Intersection, 1e-7, &ri);
    const BRep diff_a = bop::apply(frustum, tilted, bop::Operation::Difference, 1e-7, &rd);
    const BRep diff_b = bop::apply(tilted, frustum, bop::Operation::ReverseDifference, 1e-7, &rr);
    MINI_CHECK(ri.solid && ri.failure.empty());
    MINI_CHECK(rd.solid && rd.failure.empty());
    MINI_CHECK(rr.solid && rr.failure.empty());
    MINI_CHECK(std::abs(common.volume_exact() + diff_a.volume_exact() - frustum.volume_exact()) < 1e-4);
    MINI_CHECK(std::abs(diff_a.volume_exact() - diff_b.volume_exact()) < 1e-4);
}

MINI_TEST("BRep BOP", "Tangential Nurbs Torus Boundary Corner") {
    // Two freeform NURBS quarter-tori sharing a boundary point p0 with identical surface normal (1 - |na . nb| = 0),
    // one turned 1.5 degrees about that normal so an indefinite saddle section branch leaves p0 along a curved tangent valley.
    const BRep tor = BRep::create_torus(1.0, 0.22);
    const BRep a = bop::apply(tor, moved(BRep::create_box(2, 2, 1), -1, 1, 0.2), bop::Operation::Intersection).as_nurbs(false);
    const BRep b0 = bop::apply(tor, moved(BRep::create_box(2, 2, 1), -1, -1, 0.2), bop::Operation::Intersection).as_nurbs(false);
    const double v0 = 1.1;
    const Point p0(-(1.0 + 0.22 * std::cos(v0)), 0.0, 0.22 * std::sin(v0));
    const Vector n0(-std::cos(v0), 0.0, std::sin(v0));
    const BRep b = b0.transformed(Xform::translation(p0[0], p0[1], p0[2]) * Xform::rotation(n0, 1.5, true) * Xform::translation(-p0[0], -p0[1], -p0[2]));
    bop::Report ru, ri, rd;
    const BRep u = bop::apply(a, b, bop::Operation::Union, 0.0, &ru);
    const BRep it = bop::apply(a, b, bop::Operation::Intersection, 0.0, &ri);
    const BRep d = bop::apply(a, b, bop::Operation::Difference, 0.0, &rd);
    MINI_CHECK(ru.solid && ru.failure.empty() && brep_check::check(u).valid());
    MINI_CHECK(ri.solid && ri.failure.empty() && brep_check::check(it).valid());
    MINI_CHECK(rd.solid && rd.failure.empty() && brep_check::check(d).valid());
    const double va = a.volume_exact(), vb = b.volume_exact(), vu = u.volume_exact(), vi = it.volume_exact(), vd = d.volume_exact();
    MINI_CHECK(vi > 1e-4 && std::abs(va + vb - (vu + vi)) < 1e-9 && std::abs(va - vd - vi) < 1e-9);
}

MINI_TEST("BRep BOP", "Inscribed Grazing Solid Subtracted Leaves Empty Solid") {
    const BRep a = BRep::create_box(10, 10, 10).as_nurbs(false);
    const Curve top(NurbsCurve::create(false, 3, {Point(-2, -2, 5.0 - 1e-13), Point(-0.7, -2, 5.0), Point(0.7, -2, 5.0), Point(2, -2, 5.0 - 1e-13)}));
    const BRep profile = brep_sweep::face({
        top,
        Curve::line(Point(2, -2, 5.0 - 1e-13), Point(2, -2, -2)),
        Curve::line(Point(2, -2, -2), Point(-2, -2, -2)),
        Curve::line(Point(-2, -2, -2), Point(-2, -2, 5.0 - 1e-13)),
    });
    const BRep b = brep_sweep::extrude(profile, Vector(0, 4, 0)).as_nurbs(false);
    bop::Report rep_empty, rep_cut;
    const BRep empty = bop::apply(b, a, bop::Operation::Difference, 0.0, &rep_empty);
    const BRep cut = bop::apply(a, b, bop::Operation::Difference, 0.0, &rep_cut);
    MINI_CHECK(rep_empty.failure.empty() && empty.face_count() == 0);
    MINI_CHECK(rep_cut.solid && rep_cut.failure.empty() && std::abs(cut.volume_exact() + b.volume_exact() - a.volume_exact()) < 1e-6);
}

MINI_TEST("BRep BOP", "Rim Touching A Tilted Face") {
    // PerformEF (IsPointInFace): the rim has a vertex where the face is within the tolerances of both, none where only the fuzzy value reaches it.
    BRep drum = BRep::create_cylinder(1, 1);
    drum.transform(Xform::rotation_z(1));
    for (double gap : {1e-7, 2.5e-7}) {
        const BRep box = BRep::create_box(1, 4, 4).transformed(Xform::translation(1, 0, 1) * Xform::rotation_y(-0.2) * Xform::translation(0.5 + gap, 0.1, 0.3));
        bop::Report ru, rd;
        const BRep sum = bop::apply(drum, box, bop::Operation::Union, 1e-7, &ru), rest = bop::apply(drum, box, bop::Operation::Difference, 1e-7, &rd);
        const int touch = gap < 2e-7;
        MINI_CHECK(ru.solid && sum.face_count() == 9 && sum.edge_count() == 15 + touch && sum.vertex_count() == 10 + touch);
        MINI_CHECK(rd.solid && rest.face_count() == 3 && rest.edge_count() == 3 + touch && rest.vertex_count() == 2 + touch);
    }
}

MINI_TEST("BRep BOP", "Turned Nurbs Rounds Without Extra Vertices") {
    // PerformEF: an edge running from a vertex of a face along it, or along a round it is all but tangent to, ends there however far it runs; analytic and NURBS operands split alike.
    const BRep block = brep_fillet::fillet(BRep::create_box(4, 4, 1), {{4, 0.5}, {5, 0.5}, {6, 0.5}, {7, 0.5}});
    const std::array<bop::Operation, 3> operations = {bop::Operation::Union, bop::Operation::Intersection, bop::Operation::Difference};
    const std::array<std::array<int, 3>, 3> counts = {{{50, 96, 48}, {18, 40, 24}, {32, 60, 36}}};
    for (const BRep& a : {block, block.as_nurbs(false)})
        for (int i = 0; i < 3; ++i) {
            bop::Report report;
            const BRep result = bop::apply(a, a.transformed(Xform::rotation_z(5, true)), operations[i], 1e-7, &report);
            MINI_CHECK(report.solid && report.failure.empty());
            MINI_CHECK(result.face_count() == counts[i][0] && result.edge_count() == counts[i][1] && result.vertex_count() == counts[i][2]);
        }
}

MINI_TEST("BRep BOP", "FindSolutions Box Reach And UpdatePaveBlocks") {
    BRep a = BRep::create_cylinder(0.10, 0.20).transformed(Xform::translation(0, 0, -0.20));
    for (int i = 0; i < a.edge_count(); ++i) {
        BRepEdge& e = a.m_edges[i];
        if (e.degenerated)
            continue;
        const Curve& c = a.m_curves_3d[e.curve_3d_index];
        const auto [t0, t1] = c.domain();
        if (std::abs(c.point_at(0.5 * (t0 + t1))[2]) < 1e-9 && c.kind() == Curve::Kind::Circle) {
            e.curve_3d_index = a.add_curve_3d(Curve(c.nurbs()));
            e.range = {0.0, 0.0};
            e.tolerance = 8e-4;
            a.m_vertices[e.start_vertex].tolerance = 8e-4;
            a.m_vertices[e.end_vertex].tolerance = 8e-4;
        }
    }
    const BRep b = BRep::create_cylinder(0.09, 0.10).transformed(
        Xform::translation(0.10, 0.0, -6e-5) * Xform::rotation_y(2.3, true) * Xform::rotation_x(-1.8, true) * Xform::translation(-0.09, 0, -0.10));
    const bop::DS ds = bop::fill(a, b, 1e-7);
    int top_in = -1, rim_splits = 0;
    for (const bop::Face& f : ds.faces)
        if (f.operand == 0 && ds.surface_of(f).kind() == Surface::Kind::Plane && std::abs(ds.surface_of(f).origin()[2]) < 1e-9)
            top_in = static_cast<int>(f.in_blocks.size());
    for (const bop::Edge& e : ds.edges)
        if (e.operand == 1 && !e.degenerated)
            rim_splits = std::max(rim_splits, static_cast<int>(e.blocks.size()));
    MINI_CHECK(top_in == 0 && rim_splits == 2);

    bop::Report ri, rd, ru;
    const BRep inter = bop::apply(a, b, bop::Operation::Intersection, 1e-7, &ri);
    const BRep diff = bop::apply(a, b, bop::Operation::Difference, 1e-7, &rd);
    const BRep uni = bop::apply(a, b, bop::Operation::Union, 1e-7, &ru);
    MINI_CHECK(ri.solid && ri.failure.empty() && brep_check::check(inter).valid());
    MINI_CHECK(rd.solid && rd.failure.empty() && brep_check::check(diff).valid());
    MINI_CHECK(ru.solid && ru.failure.empty() && brep_check::check(uni).valid());
    MINI_CHECK(inter.face_count() == 4 && inter.edge_count() == 5 && inter.vertex_count() == 3);
    MINI_CHECK(diff.face_count() == 6 && diff.edge_count() == 8 && diff.vertex_count() == 4);
    MINI_CHECK(uni.face_count() == 5 && uni.edge_count() == 6 && uni.vertex_count() == 3);
    double max_z = -1e9;
    for (int i = 0; i < inter.edge_count(); ++i) {
        if (inter.m_edges[i].degenerated)
            continue;
        const Curve& c = inter.m_curves_3d[inter.m_edges[i].curve_3d_index];
        const auto [d0, d1] = inter.edge_range(i);
        max_z = std::max({max_z, c.point_at(d0)[2], c.point_at(0.5 * (d0 + d1))[2], c.point_at(d1)[2]});
    }
    MINI_CHECK(max_z < 1e-6);
    MINI_CHECK(std::abs(inter.volume_exact() + diff.volume_exact() - a.volume_exact()) < 1e-6);
    MINI_CHECK(std::abs(uni.volume_exact() + inter.volume_exact() - (a.volume_exact() + b.volume_exact())) < 1e-6);
}

MINI_TEST("BRep BOP", "Walked Section Keeps Its Start Beside A Seam") {
    // IntPatch walks a freeform face against a quadric from a point inside: PutBoundPaveOnCurve keeps it besides the seam's, and where the quadric's face holds only a part of the loop, if that part has it (counts of OCCT 8.0.1).
    const BRep block = BRep::create_box(4, 4, 2).as_nurbs(false), round = moved(BRep::create_cylinder(1, 4), 0.2, 0.3, -2);
    const BRep with_seam = bop::apply(round, moved(BRep::create_box(4, 4, 8), 2.5, 0.3, 0), bop::Operation::Intersection);
    const BRep with_start = bop::apply(round, moved(BRep::create_box(4, 4, 8), -1.5, 0.3, 0), bop::Operation::Intersection);
    const std::array<BRep, 4> tools = {round, moved(BRep::create_sphere(1.2), 0.2, 0.3, 1), with_seam, with_start};
    const std::array<bop::Operation, 3> operations = {bop::Operation::Intersection, bop::Operation::Union, bop::Operation::Difference};
    const int counts[4][3][3] = {{{3, 5, 4}, {10, 20, 14}, {7, 17, 12}}, {{2, 4, 3}, {7, 16, 11}, {7, 16, 11}}, {{5, 9, 6}, {14, 30, 20}, {9, 21, 14}}, {{4, 8, 6}, {12, 26, 18}, {8, 20, 14}}};
    for (int i = 0; i < 4; ++i)
        for (int k = 0; k < 3; ++k) {
            bop::Report report;
            const BRep result = bop::apply(block, tools[i], operations[k], 1e-7, &report);
            MINI_CHECK(report.solid && report.failure.empty());
            MINI_CHECK(result.face_count() == counts[i][k][0] && result.edge_count() == counts[i][k][1] && result.vertex_count() == counts[i][k][2]);
        }
}

MINI_TEST("BRep BOP", "Lazy Analytic Patches And Cached FF") {
    const BRep torus = BRep::create_torus(3.0, 0.8).transformed(Xform::rotation_x(25.0, true));
    const BRep box = moved(BRep::create_box(4.0, 4.0, 3.0), 1.5, 0.5, -0.2);
    const bop::DS ds = bop::fill(torus, box, 1e-7);
    for (const bop::Face& f : ds.faces)
        MINI_CHECK(!f.patch.is_valid() && f.box.lo[0] < f.box.hi[0]);
    const auto cache = bop_ff::make_cache(torus, box);
    const bop_ff::Result cached = bop_ff::intersect(torus, 0, box, 0, 1e-7, {}, cache.get());
    const bop_ff::Result uncached = bop_ff::intersect(torus, 0, box, 0, 1e-7);
    MINI_CHECK(cached.curves.size() == uncached.curves.size() && cached.same_domain == uncached.same_domain);
    bop::Report ri, rd;
    const BRep inter = bop::apply(torus, box, bop::Operation::Intersection, 1e-7, &ri);
    const BRep diff = bop::apply(torus, box, bop::Operation::Difference, 1e-7, &rd);
    MINI_CHECK(ri.solid && ri.failure.empty() && brep_check::check(inter).valid());
    MINI_CHECK(rd.solid && rd.failure.empty() && brep_check::check(diff).valid());
    MINI_CHECK(std::abs(inter.volume_exact() + diff.volume_exact() - torus.volume_exact()) < 1e-5);
}

MINI_TEST("BRep BOP", "Translated Far And Scaled") {
    const BRep box = BRep::create_box(20, 20, 20);
    const BRep tilted = box.transformed(Xform::translation(2.0, 1.0, -1.0) * Xform::rotation(Vector(1, 1, 1), 2.0, true));
    bop::Report r0;
    const double v_ref = bop::apply(box, tilted, bop::Operation::Intersection, 1e-7, &r0).volume_exact();
    MINI_CHECK(r0.solid && r0.failure.empty() && v_ref > 100.0);

    const Xform far = Xform::translation(1e6, -1e6, 1e6);
    bop::Report r_far;
    const BRep i_far = bop::apply(box.transformed(far), tilted.transformed(far), bop::Operation::Intersection, 1e-7, &r_far);
    MINI_CHECK(r_far.solid && r_far.failure.empty() && brep_check::check(i_far).valid());
    MINI_CHECK(std::abs(i_far.volume_exact() - v_ref) < 1e-3 * v_ref);

    const BRep cyl = moved(BRep::create_cylinder(6.0, 40.0), 3.0, 2.0, -20.0);
    const BRep cyl_nurbs = cyl.as_nurbs(false);
    bop::Report r_nref, r_small, r_big;
    const double v_cyl = bop::apply(box, cyl_nurbs, bop::Operation::Intersection, 1e-7, &r_nref).volume_exact();
    MINI_CHECK(r_nref.solid && r_nref.failure.empty());
    const Xform small = Xform::scale_uniform(Point(0, 0, 0), 1e-3), big = Xform::scale_uniform(Point(0, 0, 0), 1e3);
    const BRep i_small = bop::apply(box.transformed(small), cyl_nurbs.transformed(small), bop::Operation::Intersection, 1e-10, &r_small);
    MINI_CHECK(r_small.solid && r_small.failure.empty() && std::abs(i_small.volume_exact() - 1e-9 * v_cyl) < 1e-4 * 1e-9 * v_cyl);
    const BRep i_big = bop::apply(box.transformed(big), cyl.transformed(big), bop::Operation::Intersection, 1e-4, &r_big);
    MINI_CHECK(r_big.solid && r_big.failure.empty() && std::abs(i_big.volume_exact() - 1e9 * v_cyl) < 1e-4 * 1e9 * v_cyl);
}

MINI_TEST("BRep BOP", "Near Coincident Oblique Shift") {
    const BRep a = BRep::create_torus(10.0, 2.5);
    const BRep b = moved(a, 1e-5, 0.5e-5, -0.25e-5);
    const bop::DS ds = bop::fill(a, b, 1e-7);
    double max_vtol = 0.0;
    for (const bop::Vertex& v : ds.vertices)
        max_vtol = std::max(max_vtol, v.tolerance);
    MINI_CHECK(max_vtol < 1e-2);
    bop::Report ri, ra;
    const BRep inter = bop::apply(a, b, bop::Operation::Intersection, 1e-7, &ri);
    const BRep diff = bop::apply(a, b, bop::Operation::Difference, 1e-7, &ra);
    if (ri.failure.empty()) {
        MINI_CHECK(ri.solid && brep_check::check(inter).valid());
        MINI_CHECK(std::abs(brep_measure::volume_closure(inter, 1e-3).value - brep_measure::volume_closure(a, 1e-4).value) < 1e-2);
    }
    if (ra.failure.empty()) {
        MINI_CHECK(ra.solid && brep_check::check(diff).valid());
        const double vd = brep_measure::volume_closure(diff, 1e-3).value;
        MINI_CHECK(vd >= 0.0 && vd < 1e-2);
    }
}

MINI_TEST("BRep BOP", "Volume Sign Guard On Analytic Primitives") {
    const BRep box = BRep::create_box(4, 4, 4);
    const BRep cyl = moved(BRep::create_cylinder(1.5, 6), 2, 2, -1);
    for (auto op : {bop::Operation::Intersection, bop::Operation::Difference, bop::Operation::ReverseDifference, bop::Operation::Union}) {
        bop::Report report;
        const BRep r = bop::apply(box, cyl, op, 0.0, &report);
        if (!report.failure.empty())
            continue;
        MINI_CHECK(report.solid);
        const double vol = r.volume_exact();
        MINI_CHECK(std::isfinite(vol) && vol > 0.0);
    }
}

MINI_TEST("BRep BOP", "Intersection Never Exceeds Operand Volume") {
    const BRep a = BRep::create_box(3, 3, 3);
    const BRep b = moved(BRep::create_box(5, 5, 5), 1, 1, 1);
    bop::Report ri;
    const BRep inter = bop::apply(a, b, bop::Operation::Intersection, 0.0, &ri);
    MINI_CHECK(ri.failure.empty() && ri.solid);
    const double vi = inter.volume_exact(), va = a.volume_exact();
    MINI_CHECK(vi > 0.0 && vi <= va + 1e-9);
}

MINI_TEST("BRep BOP", "Difference Never Exceeds Operand Volume") {
    const BRep a = BRep::create_box(3, 3, 3);
    const BRep b = moved(BRep::create_cylinder(0.8, 5), 1.5, 1.5, -1);
    bop::Report rd;
    const BRep diff = bop::apply(a, b, bop::Operation::Difference, 0.0, &rd);
    MINI_CHECK(rd.failure.empty() && rd.solid);
    const double vd = diff.volume_exact(), va = a.volume_exact();
    MINI_CHECK(vd > 0.0 && vd <= va + 1e-9);
}

MINI_TEST("BRep BOP", "Near Coincident Failure Is Not Silent") {
    const BRep a = BRep::create_box(2, 2, 2);
    const BRep b = moved(a, 1e-5, 0, 0);
    for (auto op : {bop::Operation::Intersection, bop::Operation::Union, bop::Operation::Difference, bop::Operation::ReverseDifference}) {
        bop::Report report;
        const BRep r = bop::apply(a, b, op, 0.0, &report);
        if (!report.failure.empty())
            continue;
        MINI_CHECK(report.solid);
        const double vol = r.volume_exact();
        MINI_CHECK(std::isfinite(vol) && vol >= 0.0);
        if (op == bop::Operation::Intersection)
            MINI_CHECK(vol <= a.volume_exact() + 1e-6);
        if (op == bop::Operation::Difference || op == bop::Operation::ReverseDifference)
            MINI_CHECK(vol <= a.volume_exact() + 1e-6);
    }
}

MINI_TEST("BRep BOP", "Near Coincident Sphere No Silent Wrong Solid") {
    const BRep a = BRep::create_sphere(10);
    const BRep b = moved(a, 1e-5, 0, 0);
    for (auto op : {bop::Operation::Intersection, bop::Operation::Union, bop::Operation::Difference, bop::Operation::ReverseDifference, bop::Operation::Xor}) {
        bop::Report report;
        const BRep r = bop::apply(a, b, op, 0.0, &report);
        if (!report.failure.empty())
            continue;
        if (!report.solid || r.face_count() == 0)
            continue;
        double gross = 0.0;
        const double vol = brep_check::solid_volume(r, &gross);
        MINI_CHECK(std::isfinite(vol) && vol >= -1e-3 * gross);
        if (op == bop::Operation::Intersection || op == bop::Operation::Difference || op == bop::Operation::ReverseDifference) {
            const double bound = brep_check::solid_volume(a);
            MINI_CHECK(!std::isfinite(bound) || bound <= 0.0 || vol <= bound * 1.01 + 1e-3 * gross);
        }
    }
}

MINI_TEST("BRep BOP", "Near Coincident Cylinder No Silent Wrong Solid") {
    const BRep a = BRep::create_cylinder(5, 10);
    const BRep b = moved(a, 1e-5, 0, 0);
    for (auto op : {bop::Operation::Intersection, bop::Operation::Union, bop::Operation::Difference}) {
        bop::Report report;
        const BRep r = bop::apply(a, b, op, 0.0, &report);
        if (!report.failure.empty())
            continue;
        if (!report.solid || r.face_count() == 0)
            continue;
        double gross = 0.0;
        const double vol = brep_check::solid_volume(r, &gross);
        MINI_CHECK(std::isfinite(vol) && vol >= -1e-3 * gross);
    }
}

MINI_TEST("BRep BOP", "Section Nearly Along Boundary Turns Into Face") {
    const auto line = [](double u0, double v0, double u1, double v1) { return bop::owned(NurbsCurve::create(false, 1, {Point(u0, v0, 0), Point(u1, v1, 0)})); };
    bop::Region region;
    region.add_loop({Point(0, 0, 0), Point(4, 0, 0), Point(4, 4, 0), Point(0, 4, 0)});
    bop::Span cut = bop::owned(NurbsCurve::create(false, 2, {Point(2, 0, 0), Point(2 + 1e-10, 0, 0), Point(2, 4, 0)}));
    std::vector<bop::EdgeUse> uses{
        {0, 0, 1, line(0, 0, 2, 0), false, false}, {1, 1, 2, line(2, 0, 4, 0), false, false},
        {2, 2, 3, line(4, 0, 4, 4), false, false}, {3, 3, 4, line(4, 4, 2, 4), false, false}, {4, 4, 5, line(2, 4, 0, 4), false, false}, {5, 5, 0, line(0, 4, 0, 0), false, false},
        {6, 1, 4, cut, false, true}, {6, 4, 1, cut.reversed(), true, true}};
    std::vector<std::string> log;
    const auto faces = bop::build_faces(uses, region, log);
    MINI_CHECK(faces.size() == 2);
    for (const auto& f : faces)
        MINI_CHECK(f.size() == 1);
}

MINI_TEST("BRep BOP", "Faint Votes Do Not Override Point Classifier") {
    const BRep box = BRep::create_box(10, 10, 10);
    const BRep cyl = moved(BRep::create_cylinder(3, 12), 5, 5, -1);
    const BRep a = bop::apply(box, cyl, bop::Operation::Difference);
    const double va = brep_check::solid_volume(a);
    MINI_CHECK(std::isfinite(va) && va > 0.0);
    for (double shift : {1e-5, 5e-6}) {
        const BRep b = moved(a, shift, 0, 0);
        for (auto op : {bop::Operation::Intersection, bop::Operation::Union, bop::Operation::Difference}) {
            bop::Report report;
            const BRep r = bop::apply(a, b, op, 0.0, &report);
            if (!report.failure.empty())
                continue;
            if (!report.solid || r.face_count() == 0)
                continue;
            double gross = 0.0;
            const double vol = brep_check::solid_volume(r, &gross);
            MINI_CHECK(std::isfinite(vol) && vol >= -1e-3 * gross);
            if (op == bop::Operation::Intersection || op == bop::Operation::Difference)
                MINI_CHECK(vol <= va * 1.01 + 1e-3 * gross);
        }
    }
}

MINI_TEST("BRep BOP", "EE Incomplete Sets Failure") {
    const BRep sph = BRep::create_sphere(10);
    const BRep cyl = moved(BRep::create_cylinder(5, 20), 0, 0, -10);
    const BRep a = bop::apply(sph, cyl, bop::Operation::Intersection);
    const BRep b = moved(a, 1e-5, 0, 0);
    for (auto op : {bop::Operation::Intersection, bop::Operation::Union, bop::Operation::Difference}) {
        bop::Report report;
        const BRep r = bop::apply(a, b, op, 0.0, &report);
        if (!report.failure.empty())
            continue;
        if (!report.solid || r.face_count() == 0)
            continue;
        double gross = 0.0;
        const double vol = brep_check::solid_volume(r, &gross);
        MINI_CHECK(std::isfinite(vol) && vol >= -1e-3 * gross);
    }
}

MINI_TEST("BRep BOP", "Rounded Ring Minus Its Turned Copy As NURBS") {
    // A torus recognised under a fillet stands up to 1e-11 past the plane it touches: the circles 2e-6 beside the rim are the rim.
    for (const double h : {4.0, 12.7, 35.56}) {
        const BRep ring = bop::apply(BRep::create_cylinder(10.5, h), moved(BRep::create_cylinder(7, 3 * h), 0, 0, -h), bop::Operation::Difference);
        std::vector<brep_fillet::Edge> rims;
        for (int e = 0; e < ring.edge_count(); ++e) {
            const Curve& c = ring.m_curves_3d[ring.m_edges[e].curve_3d_index];
            if (c.kind() == Curve::Kind::Circle && c.radius() < 8)
                rims.push_back({e, 1});
        }
        const BRep round = brep_fillet::fillet(ring, rims), a = round.as_nurbs(false), b = round.transformed(Xform::rotation_z(5, true)).as_nurbs(false);
        for (const auto operation : {bop::Operation::Difference, bop::Operation::ReverseDifference}) {
            bop::Report report;
            MINI_CHECK(bop::apply(a, b, operation, 0.0, &report).face_count() == 0 && report.failure.empty());
        }
    }
}

MINI_TEST("BRep BOP", "Closed Section Beside A Loose Corner") {
    // ForceInterfEE: the circle of the ball on the top passes 1.54 beside a corner that reaches 2, and is cut where it is nearest: its two arcs between the corner and the seam are not one edge.
    BRep box = BRep::create_box(10, 10, 10);
    for (BRepVertex& v : box.m_vertices)
        if (v.point.distance(Point(5, 5, 5)) < 1e-9)
            v.tolerance = 2.0;
    const double half = 16.0 / 3.0 * Tolerance::PI;
    for (const auto& [op, volume] : {std::pair{bop::Operation::Intersection, half}, std::pair{bop::Operation::Union, 1000.0 + half}, std::pair{bop::Operation::Difference, 1000.0 - half}}) {
        bop::Report report;
        const BRep result = bop::apply(box, moved(BRep::create_sphere(2), 2.5, 2.5, 5), op, 1e-7, &report);
        MINI_CHECK(report.solid && report.failure.empty());
        MINI_CHECK(std::abs(brep_check::solid_volume(result) - volume) < 1e-6);
    }
}

MINI_TEST("BRep BOP", "Region Beside A Curved Bound") {
    // PointInFace on the curves themselves: 1e-6 to either side of a cap's circle, where 64 chords of a quarter cut off 2e-5.
    const BRep b = BRep::create_cylinder(12.7, 20);
    int told = 0, caps = 0;
    for (int f = 0; f < b.face_count(); ++f) {
        const Surface& s = b.m_surfaces[b.m_faces[f].surface_index];
        if (s.kind() != Surface::Kind::Plane)
            continue;
        ++caps;
        const bop::Region region = bop::face_region(b, f, 1e-9);
        for (int i = 0; i < 97; ++i)
            for (double step : {-1e-6, 1e-6}) {
                const double angle = 2 * Tolerance::PI * i / 97;
                const auto [u, v] = s.closest_parameters(Point((12.7 + step) * std::cos(angle), (12.7 + step) * std::sin(angle), s.point_at(0, 0)[2]));
                told += region.state(Point(u, v, 0)) == (step < 0 ? 1 : -1);
            }
    }
    MINI_CHECK(caps == 2 && told == 4 * 97);
}

MINI_TEST("BRep BOP", "Sphere Moved By A Hair") {
    // The section of two spheres 1e-5 apart is a circle that passes 5e-6 beside the poles.
    const BRep ball = BRep::create_sphere(12.5);
    const double swept = Tolerance::PI * 12.5 * 12.5 * 1e-5;
    MINI_CHECK(crescents(ball, 1e-5, 0, 0, swept));
    MINI_CHECK(crescents(ball, 0, 1e-5, 0, swept));
    MINI_CHECK(crescents(ball, 0, 0, 1e-5, swept));
    MINI_CHECK(crescents(ball, 6e-6, 8e-6, 0, swept));
}

MINI_TEST("BRep BOP", "Half Sphere Moved By A Hair") {
    // Where the section leaves both faces a vertex beside it is an end of the half that runs inside them, never of the other.
    const BRep half = bop::apply(BRep::create_sphere(12.5), moved(BRep::create_box(30, 30, 30), 15, 0, 0), bop::Operation::Intersection);
    const double disc = 0.5 * Tolerance::PI * 12.5 * 12.5 * 1e-5;
    MINI_CHECK(crescents(half, 1e-5, 0, 0, 2 * disc));
    MINI_CHECK(crescents(half, 0, 1e-5, 0, disc));
    MINI_CHECK(crescents(half, 6e-6, 8e-6, 0, 1.6 * disc));
}

MINI_TEST("BRep BOP", "Cylinder Moved By A Hair") {
    // The caps are cut by the rims of the other body, 1e-5 beside their own: points between the two circles are told from the circles.
    const Xform turn = Xform::rotation(Vector(1, 2, 3), 40, true);
    const double along = std::abs(turn.transform_vector(Vector(0, 0, 1))[0]), across = std::sqrt(1 - along * along);
    MINI_CHECK(crescents(BRep::create_cylinder(38.1, 71).transformed(turn), 1e-5, 0, 0, (2 * 38.1 * 71 * across + Tolerance::PI * 38.1 * 38.1 * along) * 1e-5));
}

MINI_TEST("BRep BOP", "Cut Across A Loose Edge Is No Silent Solid") {
    // A box whose top stops `gap` short of the edge it shares with the side y = 5, as its tolerance allows.
    const auto loose = [](double gap) {
        BRep box = BRep::create_box(10, 10, 10);
        const std::array<std::array<double, 4>, 3> lines = {{{10, 0, 10, 10 - gap}, {10, 10 - gap, 0, 10 - gap}, {0, 0, 0, 10 - gap}}};
        for (int k = 0; k < 3; ++k) {
            BRepEdge& e = box.m_edges[5 + k];
            e.tolerance = gap;
            box.m_vertices[e.start_vertex].tolerance = box.m_vertices[e.end_vertex].tolerance = gap;
            for (BRepCurveOnSurface& c : e.pcurves)
                if (c.surface_index == box.m_faces[1].surface_index) {
                    box.m_curves_2d[c.curve_2d_index] = NurbsCurve::create(false, 1, {Point(lines[k][0], lines[k][1], 0), Point(lines[k][2], lines[k][3], 0)});
                    c.range = {0, 0};
                }
        }
        return box;
    };
    const auto failure = [&](double gap, double y, bop::Operation op, BRep* result = nullptr) {
        bop::Report report;
        const BRep r = bop::apply(loose(gap), moved(BRep::create_sphere(1), 0.2, y, 5), op, 1e-7, &report);
        if (result)
            *result = r;
        return report.failure;
    };
    MINI_CHECK(brep_check::check(loose(0.3)).valid());
    BRep cut;
    const double half = 2.0 / 3.0 * Tolerance::PI;
    for (const auto& [op, volume] : {std::pair{bop::Operation::Intersection, half}, std::pair{bop::Operation::Union, 1000 + half}, std::pair{bop::Operation::Difference, 1000 - half}, std::pair{bop::Operation::ReverseDifference, half}}) {
        // The circle of a ball that touches the side leaves the top where it touches the loose edge; all of a ball's cut lies within the tolerance of that edge.
        MINI_CHECK(failure(0.01, 4.0, op, &cut).empty() && std::abs(cut.volume_exact() - volume) < 1e-6);
        MINI_CHECK(!failure(0.6, 4.9, op).empty());
    }
    // Where an edge of a box passes the loose one a vertex holds both and reaches over the corner of that box: what lies between them, half as long as the box is large, is gone.
    const BRep corner = BRep::create_box(1.98, 2.64, 3.3).transformed(Xform::translation(0.79, 2.48, 4.67) * Xform::rotation_z(33.9, true));
    for (bop::Operation op : {bop::Operation::Union, bop::Operation::ReverseDifference}) {
        bop::Report report;
        bop::apply(loose(0.97), corner, op, 1e-7, &report);
        MINI_CHECK(!report.failure.empty());
    }
    // ForceInterfEE: the half circle on the side runs up to 0.995 off the loose edge between its ends, which the tolerance of their vertices does not cover.
    for (double gap : {0.01, 0.3}) {
        MINI_CHECK(failure(gap, 4.9, bop::Operation::Intersection, &cut).empty());
        MINI_CHECK(std::abs(cut.volume_exact(1e-5) - 1.203754) < 1e-5);
    }
}

MINI_TEST("BRep BOP", "Operand Open Along Its Own Edges") {
    // A plate whose top lies 5e-3 above its edges, as their tolerance allows: a cut that leaves them as they were, or crosses one, makes it no more open than it was.
    BRep plate = BRep::create_box(10, 10, 0.1);
    const int top = plate.m_faces[1].surface_index;
    plate.m_surfaces[top] = plate.m_surfaces[top].transformed(Xform::translation(0, 0, 5e-3));
    for (BRepEdge& e : plate.m_edges)
        if (std::any_of(e.pcurves.begin(), e.pcurves.end(), [&](const BRepCurveOnSurface& c) { return c.surface_index == top; }))
            e.tolerance = plate.m_vertices[e.start_vertex].tolerance = plate.m_vertices[e.end_vertex].tolerance = 5e-3;
    MINI_CHECK(brep_check::check(plate).valid());
    for (double z : {-0.05, 0.0}) {
        bop::Report report;
        const BRep result = bop::apply(plate, moved(BRep::create_box(1, 1, z < 0.0 ? 0.1 : 1.0), 4.8, 4.8, z), bop::Operation::Difference, 1e-7, &report);
        MINI_CHECK(report.solid && report.failure.empty() && brep_check::check(result).valid());
        MINI_CHECK(std::abs(result.volume_exact(1e-7) - plate.volume_exact(1e-7) + 0.7 * 0.7 * (z < 0.0 ? 0.05 : 0.1)) < (z < 0.0 ? 1e-9 : 3e-3));
    }
}

MINI_TEST("BRep BOP", "Loose Bars Crossed At Their Ends") {
    // The top of each bar lies 2e-3 above its edges. Their symmetric difference leaves open what both differences do, over a larger body: it is weighed as the two.
    BRep bar = BRep::create_box(100, 1, 1);
    for (Surface& s : bar.m_surfaces)
        if (s.point_at(0, 0)[2] > 0.4 && std::abs(s.normal_at(0, 0)[2]) > 0.5)
            s.transform(Xform::translation(0, 0, 2e-3));
    for (BRepEdge& e : bar.m_edges)
        e.tolerance = 3e-3;
    for (BRepVertex& v : bar.m_vertices)
        v.tolerance = 2e-2;
    const BRep post = bar.transformed(Xform::translation(49.6, 49.7, 0.3) * Xform::rotation_z(90, true));
    for (bop::Operation op : {bop::Operation::Difference, bop::Operation::ReverseDifference, bop::Operation::Xor}) {
        bop::Report report;
        const BRep result = bop::apply(bar, post, op, 1e-7, &report);
        MINI_CHECK(report.solid && report.failure.empty());
    }
}

MINI_TEST("BRep BOP", "Cone Moved Along Its Axis By A Hair") {
    // One base cuts a ring 5e-6 wide off the other: the hole of a face is told at the face's own tolerance.
    MINI_CHECK(crescents(BRep::create_cone(10, 20), 0, 0, 1e-5, Tolerance::PI * 10 * 10 * 1e-5));
}

MINI_TEST("BRep BOP", "Torus Moved By A Hair") {
    // The two meet at angles below 1e-6 but cross all the same: a section has one direction there, not the two of a saddle.
    const BRep ring = BRep::create_torus(30, 8);
    MINI_CHECK(crescents(ring, 1e-5, 0, 0, 8 * 30 * 8 * 1e-5));
    MINI_CHECK(crescents(ring, 0, 1e-5, 0, 8 * 30 * 8 * 1e-5));
    MINI_CHECK(crescents(ring, 6e-6, 8e-6, 0, 8 * 30 * 8 * 1e-5));
    MINI_CHECK(crescents(ring.transformed(Xform::rotation(Vector(1, 2, 3), 50, true)), 1e-5, 0, 0, 0.0230839355));
}

MINI_TEST("BRep BOP", "Torus Parted Into Two Crescents") {
    // The inner halves of the two tori have all their edges in common, sections 6e-6 off. That tolerance does not make one face of two that lie 1e-5 apart.
    const BRep ring = BRep::create_torus(30, 8);
    bop::Report report;
    const BRep result = bop::apply(ring, moved(ring, 0, -1e-5, 0), bop::Operation::Difference, 0.0, &report);
    MINI_CHECK(report.solid && report.failure.empty() && result.m_solids.size() == 2);
    MINI_CHECK(std::abs(result.volume_exact(1e-3) - 8 * 30 * 8 * 1e-5) < 1e-4);
}

MINI_TEST("BRep BOP", "Turned Arch Moved By A Hair") {
    // The outer faces meet where the body moves along them and lie the whole 1e-5 apart a quarter turn on: a point in common does not make them one.
    const BRep ring = brep_sweep::revolve(arch(), Point(0, -8, 0), Vector(1, 0, 0));
    MINI_CHECK(honest(ring, 0, 0, 1e-5, bop::Operation::Intersection, ring.volume_exact(1e-7) - (2 * 80 + 2 * (80 + 36)) * 1e-5, 1e-4));
}

MINI_TEST("BRep BOP", "Rippled Dome Turned On Its Axis") {
    // A dome of no revolution by a ripple that ends at the rim, turned an eighth about its axis: it crosses itself in eight sectors at a thousandth, where no section is drawn, up to 0.02 apart. Faces held that loosely make one dome of the two; faces held tighter do not, however loose their bounds.
    const auto turned = [](const BRep& body) { return body.transformed(Xform::rotation_z(45, true)); };
    const double volume = Tolerance::PI * 2000 + Tolerance::PI * 100;
    const BRep loose = rippled_dome(2e-2, 2e-2);
    const BRep bound = rippled_dome(4e-3, 1e-7);
    const BRep tight = rippled_dome(1e-7, 1e-7);
    MINI_CHECK(std::abs(tight.volume_exact() - volume) < 1e-6);
    bop::Report report;
    const BRep common = bop::apply(loose, turned(loose), bop::Operation::Intersection, 1e-7, &report);
    MINI_CHECK(report.solid && report.failure.empty() && common.face_count() == 4 && std::abs(common.volume_exact() - volume) < 1e-4);
    const BRep rest = bop::apply(loose, turned(loose), bop::Operation::Difference, 1e-7, &report);
    MINI_CHECK(report.failure.empty() && rest.face_count() == 0);
    MINI_CHECK(honest(bound, turned(bound), bop::Operation::Intersection, volume - 1.125, 0.01));
    MINI_CHECK(honest(tight, turned(tight), bop::Operation::Intersection, volume - 1.125, 0.01));
}

MINI_TEST("BRep BOP", "Rippled Dome Between Loose Bounds") {
    const BRep body = rippled_dome(6e-5, 1e-7, 5e-10);
    const BRep turned = body.transformed(Xform::rotation_z(45, true));
    const double volume = Tolerance::PI * 2000 + Tolerance::PI * 100;
    bop::Report report;
    const BRep common = bop::apply(
        body,
        turned,
        bop::Operation::Intersection,
        1e-7,
        &report
    );

    MINI_CHECK(report.solid);
    MINI_CHECK(report.failure.empty());
    MINI_CHECK(common.face_count() == 4);
    MINI_CHECK(std::abs(common.volume_exact() - volume) < 1e-4);

    const BRep rest = bop::apply(
        body,
        turned,
        bop::Operation::Difference,
        1e-7,
        &report
    );

    MINI_CHECK(report.failure.empty());
    MINI_CHECK(rest.face_count() == 0);
    MINI_CHECK(honest(
        body,
        moved(turned, 0, 0, 1e-5),
        bop::Operation::Intersection,
        volume - 4.1e-3,
        8e-4
    ));
    MINI_CHECK(honest(
        body,
        moved(turned, 0, 0, -1e-5),
        bop::Operation::Intersection,
        volume - 4.1e-3,
        8e-4
    ));
    MINI_CHECK(honest(
        body,
        moved(turned, 1e-5, 0, 0),
        bop::Operation::Intersection,
        volume - 6.1e-3,
        1e-3
    ));
}

MINI_TEST("BRep BOP", "Arch Raised By A Hair") {
    // About their tops the arches run within the tolerance of each other for longer than their intersection can follow. A slab stays: nothing at all is no result then either.
    MINI_CHECK(honest(brep_sweep::extrude(arch(), Vector(0, 0, 3)), 0, 1e-5, 0, bop::Operation::Difference, 10 * 3 * 1e-5, 1e-5));
}

MINI_TEST("BRep BOP", "Turned Ball Moved By Seven Microns") {
    // Nothing left of the second says it lies in the first: a cap of it lies outside, past the tolerances, and says otherwise.
    const BRep ball = BRep::create_sphere(10).transformed(Xform::rotation(Vector(1, 2, 3), 30, true));
    MINI_CHECK(honest(ball, 6e-6, 3e-6, -1.5e-6, bop::Operation::ReverseDifference, Tolerance::PI * 100 * std::sqrt(36 + 9 + 2.25) * 1e-6, 1e-4));
}

MINI_TEST("BRep BOP", "Turned Cylinder Moved By Seven Microns") {
    // Where the rims cross, their vertices grow over the move: the halves of the rims on one side of the crossings are one edge, those on the other side are not. The sides are no twins on the one side either, and the sliver there is kept as the other.
    const BRep cylinder = BRep::create_cylinder(5, 10).transformed(Xform::rotation(Vector(1, 2, 3), 30, true));
    MINI_CHECK(honest(cylinder, 6e-6, 3e-6, -1.5e-6, bop::Operation::Difference, 2 * 5 * 10 * std::sqrt(36 + 9 + 2.25) * 1e-6, 1e-5));
}

MINI_TEST("BRep BOP", "Turned Torus Moved By Seven Microns") {
    // As the cylinder: the tubes are one along part of the ring only.
    const BRep ring = BRep::create_torus(20, 6).transformed(Xform::rotation(Vector(1, 2, 3), 30, true));
    MINI_CHECK(honest(ring, 6e-6, 3e-6, -1.5e-6, bop::Operation::Difference, 8 * 20 * 6 * std::sqrt(36 + 9 + 2.25) * 1e-6, 1e-4));
}

MINI_TEST("BRep BOP", "Loose Frustum Moved By Ten Microns") {
    // Edges of 2e-6 moved by 1e-5: the slanted sides are one on one side of the crossings only.
    MINI_CHECK(honest(loosened(BRep::create_frustum(4, 8, 10), 2e-6), 1e-5, 0, 0, bop::Operation::Difference, (8 + 16) / 2.0 * 10 * 1e-5, 1e-5));
}

MINI_TEST("BRep BOP", "Loose Ball Moved By Ten Microns") {
    // As the frustum: the balls are one over part of them only.
    MINI_CHECK(honest(loosened(BRep::create_sphere(10), 2e-6), 1e-5, 0, 0, bop::Operation::ReverseDifference, Tolerance::PI * 100 * 1e-5, 1e-5));
}

MINI_TEST("BRep BOP", "Loose Box Moved By Ten Microns") {
    // Faces of 1e-7 between edges of 1e-4: the ends lie apart on one side by more than the faces allow, whatever the edges hold, and are no twins. Each end lies on the side of the other where it is; the slab between them stays.
    const BRep box = loosened(BRep::create_box(2, 2, 2), 1e-4);
    MINI_CHECK(honest(box, 1e-5, 0, 0, bop::Operation::Intersection, 8 - 4e-5, 4e-6));
    MINI_CHECK(honest(box, 1e-5, 0, 0, bop::Operation::ReverseDifference, 4e-5, 4e-6));
}

MINI_TEST("BRep BOP", "Corner Poking Through A Face Past Its Tolerance") {
    // PerformEF, IsInternalFace: a cube's corner pokes 8.8e-4 through the top of a box. Its steep edge, held at 5e-4, crosses the top 9e-4 below the corner, which grows onto the top; its two shallow edges then lie on the top within what they grew to, and the triangle of the top they bound with the section has the bounds of the corner's face over it, 12.5 degrees off. Each lies on one side of the other: that side tells it, not how the two leave edges they hold only within the edges' tolerances.
    const double high = 8.8e-4, turn = 25 * Tolerance::PI / 180;
    const BRep box = BRep::create_box(2, 2, 2);
    BRep cube = BRep::create_box(1, 1, 1).transformed(Xform::rotation(Vector(std::sin(turn), -std::cos(turn), 0), 12.5, true));
    int top = 0, steep = -1;
    for (int i = 0; i < cube.vertex_count(); ++i)
        if (cube.m_vertices[i].point[2] > cube.m_vertices[top].point[2])
            top = i;
    double wedge = high * high * high / 6, lowest = 1e300;
    for (int i = 0; i < cube.edge_count(); ++i)
        if (const BRepEdge& e = cube.m_edges[i]; e.start_vertex == top || e.end_vertex == top) {
            const double z = cube.m_vertices[e.start_vertex == top ? e.end_vertex : e.start_vertex].point[2];
            wedge /= cube.m_vertices[top].point[2] - z;
            if (z < lowest)
                lowest = z, steep = i;
        }
    cube.m_vertices[top].tolerance = cube.m_edges[steep].tolerance = 5e-4;
    const BRep corner = cube.transformed(Xform::translation(0, 0, 1 + high - cube.m_vertices[top].point[2]));
    for (const auto& [operation, volume] : {std::pair{bop::Operation::Intersection, 1 - wedge}, std::pair{bop::Operation::Union, 8 + wedge}, std::pair{bop::Operation::Difference, 7 + wedge}}) {
        bop::Report report;
        const BRep result = bop::apply(box, corner, operation, 1e-7, &report);
        MINI_CHECK(report.solid && report.failure.empty() && std::abs(result.volume_exact() - volume) < 1e-9);
    }
    MINI_CHECK(honest(box, corner, bop::Operation::ReverseDifference, wedge, 1e-9));
}

MINI_TEST("BRep BOP", "Turned Torus Moved By A Hair") {
    // Where the analytic faces give no solid their NURBS are tried: those of the two tori may show no section at all, and each face then lies on both sides of the other.
    const BRep ring = BRep::create_torus(30, 8).transformed(Xform::rotation_z(37, true));
    MINI_CHECK(honest(ring, 6e-6, 8e-6, 0, bop::Operation::Intersection, ring.volume_exact(1e-7) - 8 * 30 * 8 * 1e-5, 1e-3));
}

MINI_TEST("BRep BOP", "Cone Moved Across Its Axis By A Hair") {
    // Of the section's two halves one is lost beside the apex: where the rims cross at its far end is no vertex of the other half, 18 away.
    const BRep cone = BRep::create_cone(10, 20);
    const bop::DS ds = bop::fill(cone, moved(cone, 1e-6, 0, 0), 1e-7);
    MINI_CHECK(std::all_of(ds.vertices.begin(), ds.vertices.end(), [](const bop::Vertex& vertex) { return vertex.tolerance < 1; }));
    // The cones cross in one plane half way between the apexes, and each operation is right. It is weighed as it is: the NURBS of the crescents of the base, a micron wide, cross in uv.
    const BRep other = moved(cone, 1e-6, 0, 0);
    const double volume = Tolerance::PI * 100 * 20 / 3, sliver = 10 * 20 * 1e-6;
    for (const auto& [a, b, operation, expected] : std::vector<std::tuple<const BRep*, const BRep*, bop::Operation, double>>{{&cone, &other, bop::Operation::Intersection, volume - sliver}, {&cone, &other, bop::Operation::Union, volume + sliver}, {&cone, &other, bop::Operation::Difference, sliver}, {&other, &cone, bop::Operation::Difference, sliver}, {&cone, &other, bop::Operation::Xor, 2 * sliver}}) {
        bop::Report report;
        const BRep result = bop::apply(*a, *b, operation, 1e-7, &report);
        MINI_CHECK(report.failure.empty() && brep_check::check(result).valid() && std::abs(brep_measure::volume(result, std::min(1e-5, 1e-6 / expected)) - expected) < 1e-6);
    }
}

MINI_TEST("BRep BOP", "Sphere Moved By Less Than A Micron") {
    // The NURBS of the spheres close about a vertex of tolerance 8 that holds together what does not meet.
    const BRep ball = BRep::create_sphere(12.5);
    MINI_CHECK(honest(ball, 8.728715609439697e-07, 4.364357804719848e-07, -2.182178902359924e-07, bop::Operation::Intersection, ball.volume_exact(1e-7), 1e-2));
}

MINI_TEST("BRep BOP", "Turned Cone Moved By Less Than A Micron") {
    // Two layers of one face are a closed shell, but nothing is in it that could be weighed.
    const BRep cone = BRep::create_cone(10, 20).transformed(Xform::rotation(Vector(1, 2, 3), 50, true));
    MINI_CHECK(honest(cone, 0, -6e-7, 8e-7, bop::Operation::ReverseDifference, 2.7e-4, 1e-4));
}

MINI_TEST("BRep BOP", "Operand That Cannot Be Weighed") {
    // Beside a far box with an edge looser than it is long, no operand can be weighed: that excuses neither a result left open nor one that cannot be weighed itself.
    const auto beside = [](const BRep& body) {
        BRep both = bop::apply(body, moved(BRep::create_box(1, 1, 1), 100, 0, 0), bop::Operation::Union);
        both.m_edges.back().tolerance = 0.6;
        return both;
    };
    const BRep ball = BRep::create_sphere(12.5), cone = BRep::create_cone(10, 20).transformed(Xform::rotation(Vector(1, 2, 3), 50, true));
    MINI_CHECK(!beside(ball).is_solid() && !beside(cone).is_solid());
    MINI_CHECK(honest(beside(ball), moved(ball, 8.728715609439697e-07, 4.364357804719848e-07, -2.182178902359924e-07), bop::Operation::Intersection, ball.volume_exact(1e-7), 1e-2));
    MINI_CHECK(honest(beside(cone), moved(cone, 0, -6e-7, 8e-7), bop::Operation::ReverseDifference, 2.7e-4, 1e-4));
}

MINI_TEST("BRep BOP", "Freeform Sphere Moved By A Hair") {
    // PostTreatFF fuses the vertices of the sections' ends before it cuts the sections: two that end on one seam a tolerance apart share their vertex.
    MINI_CHECK(crescents(BRep::create_sphere(12.5).as_nurbs(false), 1e-5, 0, 0, Tolerance::PI * 12.5 * 12.5 * 1e-5));
}

MINI_TEST("BRep BOP", "Projected Pcurve Beside A Pole") {
    // A circle 1e-5 beside the pole of a sphere runs half a turn about it within 1e-5 of its range: the steps are halved there, not everywhere.
    const Surface ball = Surface::sphere(Point(0, 0, 0), Vector(0, 0, 1), Vector(1, 0, 0), 12.5);
    const double half = 0.5 * Tolerance::PI;
    const Curve circle = Curve::circle(Point(1e-5, 0, 0), Vector(0, 1, 0), Vector(0, 0, 1), std::sqrt(12.5 * 12.5 - 1e-10), 0.0, 2 * half);
    const Curve pcurve = bop::project(circle, 0.0, 2 * half, ball);
    double worst = 0.0;
    for (double reach = half; reach > 1e-9; reach *= 0.7)
        for (double t : {half - reach, half + reach}) {
            const Point uv = pcurve.point_at(t);
            worst = std::max(worst, ball.point_at(uv[0], uv[1]).distance(circle.point_at(t)));
        }
    MINI_CHECK(worst < 1e-6);
}

MINI_TEST("BRep BOP", "Quarter Ball Turned Beside Its Axis") {
    // The flat side of the copy passes 4e-9 beside the pole: its circle on the ball keeps its angle there (ProjLib_Sphere) and cuts the quarter in two.
    const BRep ball = quarter_ball(1.5);
    MINI_CHECK(turned_beside(ball, ball.volume_exact(1e-9) * 85 / 90));
}

MINI_TEST("BRep BOP", "Cusp Turned Beside Its Axis") {
    // cd_spindle_ against its turned copy: half a ring whose cone touches the ball that bores its first quarter along their common rim. Ball and turned cone cross within 1e-4 of that rim: the section runs along two edges that bound both faces and is no edge of its own (MakeBlocks, SharedEdges).
    const double s = 1.5 * std::sqrt(0.5);
    const BRep half = brep_sweep::revolve(brep_sweep::face(brep_sweep::polygon({Point(0, -s, -s), Point(0, -2 * s, 0), Point(0, -2 * s, 3), Point(0, -s, 3)})), Point(0, 0, 0), Vector(0, 0, 1), Tolerance::PI);
    const BRep ring = bop::apply(half, quarter_ball(1.5), bop::Operation::Difference);
    MINI_CHECK(turned_beside(ring, ring.volume_exact(1e-9) - half.volume_exact(1e-9) / 36));
}

MINI_TEST("BRep BOP", "Cone Turned Just Above Its Base") {
    // ptsex: a cone turned about a line 2e-5 above its base crosses itself in a hyperbola that runs 2e-5 from the base to the seam, a hundred millionth of its length.
    const BRep cone = BRep::create_cone(1000, 875);
    const BRep turned = cone.transformed(Xform::translation(0, 0, 2e-5) * Xform::rotation_x(30, true) * Xform::translation(0, 0, -2e-5));
    double volume = 0.0;
    for (bop::Operation operation : {bop::Operation::Intersection, bop::Operation::Difference}) {
        bop::Report report;
        const BRep part = bop::apply(cone, turned, operation, 1e-7, &report);
        MINI_CHECK(report.solid && report.failure.empty() && part.is_solid() && !part.is_freeform());
        volume += part.volume_exact(1e-9);
    }
    MINI_CHECK(std::abs(volume / cone.volume_exact(1e-9) - 1) < 1e-8);
}

MINI_TEST("BRep BOP", "Section Leaving An Edge Of Both Faces") {
    // A log sunk 5e-7 into a slab crosses its top 1e-4 beside an edge that bounds both faces, and runs on where the edge turns away: the piece is no edge of theirs, though its middle lies on one.
    const double edge = 9e-4, sunk = 1 - std::sqrt(1 - 1e-6);
    const auto prism = [](const std::vector<Point>& outline, double height) { return brep_sweep::extrude(brep_sweep::face(brep_sweep::polygon(outline)), Vector(0, 0, height)); };
    for (double turn : {0.6, 0.9}) {
        BRep slab = prism({Point(0, edge, 0), Point(turn, edge, 0), Point(turn, -1, 0), Point(1, -1, 0), Point(1, 1, 0), Point(0, 1, 0)}, -1);
        BRep log = bop::apply(BRep::create_cylinder(1, 1).transformed(Xform::translation(1, 0, 1 - sunk) * Xform::rotation_y(-90, true)),
            prism({Point(-1, edge, -1), Point(turn, edge, -1), Point(turn, -3, -1), Point(-1, -3, -1)}, 4), bop::Operation::Difference);
        for (BRep* body : {&slab, &log})
            for (BRepVertex& v : body->m_vertices)
                if (v.point.distance(Point(0, edge, 0)) < 1e-6)
                    v.tolerance = 2e-4;
        const bop::DS ds = bop::fill(slab, log, 1e-7);
        int held = 0;
        for (const bop::Face& f : ds.faces)
            for (int k : f.sc_blocks)
                held += ds.block_point(ds.blocks[k], 0.5).distance(Point(0.5, 1e-3, 0)) < 1e-6;
        MINI_CHECK(held == 2);
    }
}

MINI_TEST("BRep BOP", "Sections Meeting Beside A Pole") {
    // WireSplitter's aVertMap: two sections end at one vertex beside a pole half a turn apart in u. Only a vertex of a seam, a closed or a degenerated edge has places to tell apart.
    const auto line = [](double u0, double v0, double u1, double v1) { return bop::owned(NurbsCurve::create(false, 1, {Point(u0, v0, 0), Point(u1, v1, 0)})); };
    bop::Region region;
    region.add_loop({Point(0, 0, 0), Point(4, 0, 0), Point(4, 1, 0), Point(0, 1, 0)});
    std::vector<bop::EdgeUse> uses{{0, 0, 1, line(0, 0, 4, 0), false, false}, {1, 1, 2, line(4, 0, 4, 1), false, false}, {2, 2, 3, line(4, 1, 0, 1), false, false}, {3, 3, 0, line(0, 1, 0, 0), false, false},
        {4, 0, 4, line(0, 0, 1, 0.9), false, true}, {4, 4, 0, line(1, 0.9, 0, 0), true, true}, {5, 4, 1, line(3, 0.9, 4, 0), false, true}, {5, 1, 4, line(4, 0, 3, 0.9), true, true}};
    std::vector<std::string> log;
    const auto faces = bop::build_faces(uses, region, log);
    MINI_CHECK(log.empty() && faces.size() == 2 && faces[0][0].size() + faces[1][0].size() == 8);
}

MINI_TEST("BRep BOP", "Circle Touching Both Ends Of A Slot") {
    // Angle2D: of arcs tangent to each other at a vertex the one that bends more turns more, however long each is. A circle drawn around a slot touches its round ends: two crescents and the face outside.
    const double half = 0.5 * Tolerance::PI;
    const std::array<double, 2> gap{2e-7, 2e-7};
    const auto line = [](double u0, double v0, double u1, double v1) { return bop::owned(NurbsCurve::create(false, 1, {Point(u0, v0, 0), Point(u1, v1, 0)})); };
    const auto arc = [](double x, double r, double from, double to) { return bop::owned(Curve::circle(Point(x, 0, 0), Vector(1, 0, 0), Vector(0, 1, 0), r, from, to)); };
    bop::Region region;
    region.add_loop({Point(-9, -9, 0), Point(9, -9, 0), Point(9, 9, 0), Point(-9, 9, 0)});
    std::vector<bop::EdgeUse> uses{{0, 0, 1, line(-9, -9, 9, -9), false, false, gap}, {1, 1, 2, line(9, -9, 9, 9), false, false, gap}, {2, 2, 3, line(9, 9, -9, 9), false, false, gap}, {3, 3, 0, line(-9, 9, -9, -9), false, false, gap},
        {4, 4, 6, arc(1, 1, -half, 0).reversed(), false, false, gap}, {5, 6, 7, line(1, -1, -1, -1), false, false, gap}, {6, 7, 5, arc(-1, 1, 2 * half, 3 * half).reversed(), false, false, gap},
        {7, 5, 8, arc(-1, 1, half, 2 * half).reversed(), false, false, gap}, {8, 8, 9, line(-1, 1, 1, 1), false, false, gap}, {9, 9, 4, arc(1, 1, 0, half).reversed(), false, false, gap},
        {10, 4, 5, arc(0, 2, 0, 2 * half), false, true, gap}, {10, 5, 4, arc(0, 2, 0, 2 * half).reversed(), true, true, gap}, {11, 5, 4, arc(0, 2, 2 * half, 4 * half), false, true, gap}, {11, 4, 5, arc(0, 2, 2 * half, 4 * half).reversed(), true, true, gap}};
    std::vector<std::string> log;
    const auto faces = bop::build_faces(uses, region, log);
    MINI_CHECK(log.empty() && faces.size() == 3 && faces[0].size() == 2 && faces[1].size() == 1 && faces[2].size() == 1);
}

MINI_TEST("BRep BOP", "Corner Cut By A Hair") {
    // A plane that passes a millionth inside the edge of a box cuts triangles of 6e-12 off its ends: a loop is told from nothing by its own size, not by that of its face.
    const BRep box = BRep::create_box(10, 10, 10);
    const BRep slab = BRep::create_box(40, 40, 40).transformed(Xform::translation(5 - 20 * std::cos(Tolerance::TO_RADIANS * 5) - 1e-6, 5 - 20 * std::sin(Tolerance::TO_RADIANS * 5), 0) * Xform::rotation_z(5, true));
    const std::array<std::pair<bop::Operation, int>, 3> operations = {{{bop::Operation::Intersection, 7}, {bop::Operation::Difference, 5}, {bop::Operation::Union, 10}}};
    for (const auto& [operation, faces] : operations) {
        bop::Report report;
        const BRep result = bop::apply(box, slab, operation, 1e-7, &report);
        MINI_CHECK(report.solid && report.failure.empty() && result.face_count() == faces);
    }
}

MINI_TEST("BRep BOP", "Cavity Of A Body That Touches Itself") {
    // Two notches in the top of a hollow box meet at an edge, which four faces of the outer shell then share: it is closed all the same and holds the cavity.
    const BRep hollow = bop::apply(BRep::create_box(4, 4, 4), BRep::create_box(2, 2, 2), bop::Operation::Difference), notch = BRep::create_box(2, 2, 1);
    bop::Report report;
    const BRep result = bop::apply(bop::apply(hollow, moved(notch, 1, 1, 2), bop::Operation::Difference), moved(notch, -1, -1, 2), bop::Operation::Difference, 0.0, &report);
    MINI_CHECK(report.solid && report.failure.empty() && result.m_solids.size() == 1 && result.m_solids[0].shells.size() == 2);
    MINI_CHECK(std::abs(result.volume_exact() - (64 - 8 - 4)) < 1e-9);
}

MINI_TEST("BRep BOP", "An Operand Inside Out Is The Body It Bounds") {
    // 64 and 8 with 6 of them in common; a mirror leaves a solid inside out, and one of two solids may be so alone.
    const BRep box = BRep::create_box(2, 2, 2).transformed(Xform::translation(1.5, 0, 0));
    const BRep pair = bop::apply(BRep::create_box(4, 4, 4), BRep::create_box(1, 1, 1).transformed(Xform::translation(9, 0, 0)), bop::Operation::Union);
    std::vector<std::pair<BRep, double>> operands{{BRep::create_box(4, 4, 4).transformed(Xform::scale_xyz(1, -1, 1)), 0.0}, {pair, 1.0}, {pair, 1.0}};
    MINI_CHECK(operands[0].first.volume_exact() < 0.0 && pair.solid_count() == 2);
    for (int i : {0, 1})
        for (BRepRef& face : operands[i + 1].first.m_shells[pair.m_solids[i].shells[0].index].faces)
            face.orientation = brep_reverse(face.orientation);
    using enum bop::Operation;
    for (const auto& [a, more] : operands)
        for (const auto& [operation, swapped, volume] : {std::tuple{Union, Union, 66.0 + more}, std::tuple{Intersection, Intersection, 6.0}, std::tuple{Difference, ReverseDifference, 58.0 + more},
                                                         std::tuple{ReverseDifference, Difference, 2.0}, std::tuple{Xor, Xor, 60.0 + more}}) {
            bop::Report report;
            const BRep result = bop::apply(a, box, operation, 0.0, &report);
            MINI_CHECK(report.failure.empty() && result.is_solid() && std::abs(result.volume_exact() - volume) < 1e-9);
            const BRep other = bop::apply(box, a, swapped, 0.0, &report);
            MINI_CHECK(report.failure.empty() && other.is_solid() && std::abs(other.volume_exact() - volume) < 1e-9);
        }
}

MINI_TEST("BRep BOP", "Narrow Bar Touches A Pipe From Inside") {
    // IntTools_EdgeFace::MakeType: an edge that stays within the tolerance of a face for a part of its length touches it in a vertex, however short the edge. A bar with a round top, 1.2 wide at one end and 0.24 at the other, touches a wider cylinder along a line.
    BRep round = BRep::create_cylinder(2.29, 10), pipe = BRep::create_cylinder(2.4, 20);
    round.transform(Xform::rotation(Vector(0, 0, 1), 100, true));
    pipe.transform(Xform::rotation(Vector(0, 0, 1), 80, true));
    const BRep bar = bop::apply(moved(round, 0.11, 0, 5), moved(BRep::create_pyramid(1.2, 12.5), 2.4, 0, 5), bop::Operation::Intersection);
    const double small = bar.volume_exact(), whole = pipe.volume_exact();
    for (const auto& [op, faces, edges, vertices, volume] : {std::tuple{bop::Operation::Intersection, 7, 15, 10, small}, std::tuple{bop::Operation::Union, 3, 4, 4, whole}, std::tuple{bop::Operation::ReverseDifference, 10, 18, 12, whole - small}}) {
        bop::Report report;
        const BRep result = bop::apply(bar, pipe, op, 0.0, &report);
        MINI_CHECK(report.solid && report.failure.empty() && result.face_count() == faces && result.edge_count() == edges && result.vertex_count() == vertices);
        MINI_CHECK(std::abs(result.volume_exact() - volume) < 1e-6);
    }
}

/// A slab with one long edge rounded by a parabola that touches its top c off the edge's line at y = 0 and d more at y = 3; the surface goes on past that edge and lies h above the parabola for y in 0.7 to 2.3, h below it elsewhere
static BRep rounded_slab(double r, double c, double d, double h = 0.0, double tolerance = 0.0) {
    const auto z = [&](double s, double q) { return -s * q / (2 * r); };
    const auto profile = [&](double y) {
        const double s = c + d * y / 3;
        return std::vector<Curve>{Curve::line(Point(-2, y, -1), Point(-2, y, 0)), Curve::line(Point(-2, y, 0), Point(s, y, 0)), Curve(NurbsCurve::create(false, 2, {Point(s, y, z(s, s)), Point((s + r) / 2, y, z(s, r)), Point(r, y, z(r, r))})), Curve::line(Point(r, y, -r / 2), Point(r, y, -1)), Curve::line(Point(r, y, -1), Point(-2, y, -1))};
    };
    BRep body = brep_sweep::loft(profile(-3), profile(3));
    const double lo = -0.1;
    const int n = 33;
    std::vector<Point> points;
    for (double q : {0.0, 0.5, 1.0})
        for (int j = 0; j < n; ++j) {
            double y = 0.0;
            for (int k = 1; k <= 3; ++k)
                y += std::clamp((j + k - 3.0) / (n - 3), 0.0, 1.0) * 2 - 1;
            points.push_back(Point(lo + q * (r - lo), y, (q == 0.0 ? z(lo, lo) : q == 1.0 ? z(r, r) : z(lo, r)) + (y > 0.7 && y < 2.3 ? h : -h)));
        }
    NurbsSurface round = NurbsSurface::create(false, false, 2, 3, 3, n, points);
    round.set_domain(0, lo, r);
    round.set_domain(1, -3, 3);
    const auto it = std::find_if(body.m_surfaces.begin(), body.m_surfaces.end(), [](const Surface& s) { return s.kind() != Surface::Kind::Plane; });
    *it = Surface(round);
    for (BRepEdge& e : body.m_edges) {
        e.tolerance = std::max(e.tolerance, tolerance);
        for (BRepCurveOnSurface& p : e.pcurves)
            if (p.surface_index == it - body.m_surfaces.begin()) {
                const Point a = body.m_vertices[e.start_vertex].point, b = body.m_vertices[e.end_vertex].point;
                p.curve_2d_index = static_cast<int>(body.m_curves_2d.size());
                p.range = {0.0, 0.0};
                body.m_curves_2d.push_back(NurbsCurve::create(false, 1, {Point(a[0], a[1], 0), Point(b[0], b[1], 0)}));
            }
    }
    for (BRepVertex& v : body.m_vertices)
        v.tolerance = std::max(v.tolerance, tolerance);
    return body;
}

MINI_TEST("BRep BOP", "Roundings Touch Where Their Edges Cross") {
    // The roundings' section has two branches there, a lift moves them past each other: the one outside both faces does not hold the edges' vertex, and the other one ends in it as far as the roundings are one. Volumes of a numeric integration.
    const BRep a = rounded_slab(0.5, 8e-6, 2.6e-4);
    for (double lift : {0.0, 1e-9, 4e-8}) {
        const BRep b = rounded_slab(0.5, 4e-6, -1.4e-4).transformed(Xform::translation(0, 0, lift) * Xform::rotation_z(5.6, true));
        for (const auto& [op, faces, edges, vertices, volume] : {std::tuple{bop::Operation::Intersection, 12, 29, 19, 13.728851688}, std::tuple{bop::Operation::Union, 32, 67, 37, 15.771148312}, std::tuple{bop::Operation::Difference, 20, 41, 27, 1.021148312},
                                                                 std::tuple{bop::Operation::ReverseDifference, 20, 41, 27, 1.021148312}, std::tuple{bop::Operation::Xor, 40, 71, 37, 2.042296624}}) {
            bop::Report report;
            const BRep result = bop::apply(a, b, op, 1e-7, &report);
            MINI_CHECK(report.solid && report.failure.empty() && result.face_count() == faces && result.edge_count() == edges && result.vertex_count() == vertices);
            MINI_CHECK(std::abs(result.volume_exact() - volume) < 1e-6);
        }
    }
}

MINI_TEST("BRep BOP", "Piece Of A Section Beside The Edge It Touches") {
    // A rounding that rises above the top and sinks below it again by less than its tolerance draws a section with it from one end of the rise to the other: it is the rounding's own edge, not a piece that hangs on nothing.
    const BRep a = rounded_slab(0.5, 0, 0, 0, 5e-7), b = rounded_slab(0.5, 0, -2.8e-4, 3e-7, 5e-7).transformed(Xform::rotation_z(30, true));
    const bop::DS ds = bop::fill(a, b, 1e-7);
    std::vector<int> held(ds.vertices.size(), 0);
    for (const bop::Section& c : ds.curves)
        for (const bop::Pave& p : c.paves)
            ++held[ds.real(p.vertex)];
    for (const bop::Face& f : ds.faces)
        for (int k : f.sc_blocks)
            MINI_CHECK(ds.blocks[k].curve < 0 || !ds.vertices[ds.real(ds.blocks[k].first.vertex)].joint || held[ds.real(ds.blocks[k].first.vertex)] > 1 || held[ds.real(ds.blocks[k].last.vertex)] > 1);
    for (const auto& [op, faces, edges, vertices] : {std::tuple{bop::Operation::Intersection, 10, 23, 15}, std::tuple{bop::Operation::Union, 22, 47, 27}, std::tuple{bop::Operation::Difference, 14, 29, 19}, std::tuple{bop::Operation::ReverseDifference, 14, 29, 19}}) {
        bop::Report report;
        const BRep result = bop::apply(a, b, op, 1e-7, &report);
        MINI_CHECK(report.solid && report.failure.empty() && result.face_count() == faces && result.edge_count() == edges && result.vertex_count() == vertices);
    }
}

MINI_TEST("BRep BOP", "Pocket Between Loose Mouths") {
    // ForceInterfEE: two mouths cross at 39 degrees in two vertices and gape 0.029 between them. A vertex tolerance covers what its blocks lie apart at it, not a gape they have nowhere else.
    MINI_CHECK(lost_mouths(0.258363, 0.008775, 45, 14, 1e-9) == 0);
    MINI_CHECK(lost_mouths(0.195229, 0.01255, 45, 10, 1e-9) == 0);
}

MINI_TEST("BRep BOP", "Loose Mouths Crossing Twice") {
    // MergeSolutions, FindBestSolution: two edges that run within their tolerances of each other from one crossing past the next meet in two vertices. A section that runs on past its faces ends at both, and is not closed by the one that reaches to its two ends.
    MINI_CHECK(lost_mouths(0.195229, 0.041835, 90, 10, 1e-4) == 0);
}

MINI_TEST("BRep BOP", "Bore Ending On A Saddle That Stands Off It") {
    const double held = 1e-4;
    const double lift = 2.3e-4;
    const BRep block = brep_sweep::extrude(
        brep_sweep::face({
            Curve::line(Point(-1.5, -1.5, 0), Point(1.5, -1.5, 0)),
            Curve::line(Point(1.5, -1.5, 0), Point(1.5, 1.5, 0)),
            Curve::line(Point(1.5, 1.5, 0), Point(-1.5, 1.5, 0)),
            Curve::line(Point(-1.5, 1.5, 0), Point(-1.5, -1.5, 0))
        }),
        Vector(0, 0, 6)
    );
    const BRep bore = brep_sweep::extrude(
        brep_sweep::face({
            brep_sweep::arc(Point(0, 0.5, 2.5), Point(0.5, 0, 2.5), Point(0, -0.5, 2.5)),
            brep_sweep::arc(Point(0, -0.5, 2.5), Point(-0.5, 0, 2.5), Point(0, 0.5, 2.5))
        }),
        Vector(0, 0, 4.5)
    );
    const BRep cross = BRep::create_cylinder(0.75, 4).transformed(Xform::translation(-2, 0, 3) * Xform::rotation_y(90, true));
    const BRep bored = bop::apply(block, bore, bop::Operation::Difference);
    const BRep tight = bop::apply(bored, cross, bop::Operation::Difference);
    BRep loose = tight;
    int saddles = 0;

    for (int e = 0; e < loose.edge_count(); ++e) {
        BRepEdge& edge = loose.m_edges[e];
        const Curve saddle = loose.m_curves_3d[edge.curve_3d_index];
        const std::pair<double, double> range = loose.edge_range(e);
        const Point middle = saddle.point_at(0.5 * (range.first + range.second));

        if (saddle.kind() != Curve::Kind::Nurbs || std::abs(std::hypot(middle[0], middle[1]) - 0.5) > 1e-4)
            continue;

        std::vector<Point> through;

        for (int k = 0; k <= 64; ++k)
            through.push_back(saddle.point_at(range.first + (range.second - range.first) * k / 64));

        NurbsCurve fitted = NurbsCurve::create_interpolated(through, CurveNurbsKnotStyle::Uniform);

        for (int i = 1; i + 1 < fitted.cv_count(); ++i) {
            if (i > 4 && i + 5 < fitted.cv_count())
                continue;

            const Point cv = fitted.get_cv(i);
            const double scale = (std::hypot(cv[0], cv[1]) + lift) / std::hypot(cv[0], cv[1]);
            fitted.set_cv(i, Point(cv[0] * scale, cv[1] * scale, cv[2]));
        }

        double off = 0.0;
        double middle_off = 0.0;
        const std::pair<double, double> dom = fitted.domain();

        for (int k = 0; k <= 256; ++k) {
            const Point p = fitted.point_at(dom.first + (dom.second - dom.first) * k / 256);
            off = std::max(off, std::abs(std::hypot(p[0], p[1]) - 0.5));

            if (k >= 64 && k <= 192)
                middle_off = std::max(middle_off, std::abs(std::hypot(p[0], p[1]) - 0.5));
        }

        MINI_CHECK(off > 2 * held);
        MINI_CHECK(off < 4 * held);
        MINI_CHECK(middle_off < 0.1 * held);

        edge.curve_3d_index = static_cast<int>(loose.m_curves_3d.size());
        loose.m_curves_3d.push_back(Curve(fitted));
        edge.range = {dom.first, dom.second};
        edge.tolerance = held;
        loose.m_vertices[edge.start_vertex].tolerance = held;
        loose.m_vertices[edge.end_vertex].tolerance = held;
        ++saddles;
    }

    MINI_CHECK(saddles == 2);

    const Xform turned = Xform::rotation_z(5, true);
    const std::array<bop::Operation, 5> ops = {
        bop::Operation::Intersection,
        bop::Operation::Union,
        bop::Operation::Difference,
        bop::Operation::ReverseDifference,
        bop::Operation::Xor
    };

    for (bop::Operation operation : ops) {
        bop::Report report;
        const BRep result = bop::apply(
            loose,
            loose.transformed(turned),
            operation,
            1e-7,
            &report
        );
        const BRep expected_solid = bop::apply(
            tight,
            tight.transformed(turned),
            operation,
            1e-7
        );
        const double volume = expected_solid.volume_exact(1e-7);

        MINI_CHECK(report.solid);
        MINI_CHECK(report.failure.empty());
        MINI_CHECK(report.log.empty());
        MINI_CHECK(std::abs(result.volume_exact(1e-7) - volume) < 1e-3 * volume);
    }
}

MINI_TEST("BRep BOP", "Cuts Of A Symmetric Difference That Touch At A Flat Angle") {
    // A rod stands 1e-4 proud of a thicker one, 0.04 wide: seen from as far as that, its two cuts change places around the edges they touch along.
    const BRep rod = BRep::create_cylinder(1, 100), thick = BRep::create_cylinder(2, 100).transformed(Xform::translation(-1.0001, 0, 0));
    bop::Report report;
    const BRep both = bop::apply(rod, thick, bop::Operation::Xor, 1e-7, &report);
    MINI_CHECK(report.solid && report.failure.empty() && both.solid_count() == 2 && bop::apply(rod, thick, bop::Operation::Difference).solid_count() == 1);
}

MINI_TEST("BRep BOP", "A Body Held More Loosely Than It Runs") {
    // The edge the ball crosses is stated 0.22 loose and runs as any other: the cut beside it is no part of it.
    const BRep sound = BRep::create_box(10, 10, 10), ball = moved(BRep::create_sphere(1.89), 0.26, 3.39, 5.06);
    BRep box = sound;
    for (BRepVertex& v : box.m_vertices)
        if (v.point[1] > 0 && v.point[2] > 0)
            v.tolerance = 0.22;
    for (BRepEdge& e : box.m_edges)
        e.tolerance = std::min(box.m_vertices[e.start_vertex].tolerance, box.m_vertices[e.end_vertex].tolerance);
    for (bop::Operation operation : {bop::Operation::Intersection, bop::Operation::Union, bop::Operation::Difference, bop::Operation::ReverseDifference}) {
        bop::Report report;
        const BRep result = bop::apply(box, ball, operation, 1e-7, &report), right = bop::apply(sound, ball, operation, 1e-7);
        MINI_CHECK(report.solid && report.failure.empty() && result.face_count() == right.face_count() && std::abs(result.volume_exact() - right.volume_exact()) < 1e-9);
    }
}

MINI_TEST("BRep BOP", "Short Section Beside The End Of A Long One") {
    // A bar rounded by two cylinders that meet a thousandth of a radian out of tangent, crossed with itself at the joint: there the section of the small round of one with the large round of the other has a second piece, a hundredth long, that starts within a twentieth of a step of where the first one ends.
    const auto arc = [](double c, double r, double from, double to) { return Curve::circle(Point(c, -22, -c), Vector(1, 0, 0), Vector(0, 0, 1), r, from, to); };
    const double small = 0.0179, large = -0.00308, half = Tolerance::PI / 2;
    const double slack = std::atan2(small, 11.08 - small), slip = std::atan2(-large, 11.08 - large);
    const BRep a = brep_sweep::extrude(brep_sweep::face({arc(small, std::hypot(11.08 - small, small), -half - slack, slack), arc(large, std::hypot(11.08 - large, large), -slip, 3 * half + slip)}), Vector(0, 44, 0));
    const BRep b = a.transformed(Xform::translation(0, 0, -8.7474747) * Xform::rotation_x(30, true) * Xform::translation(0, 0, 8.7474747));
    // The small round is face 2, the large one face 3: the two pairs mirror each other.
    for (const auto& [f, g] : {std::pair{2, 3}, std::pair{3, 2}}) {
        double length = 0.0;
        for (const bop_ff::Curve& c : bop_ff::intersect(a, f, b, g, 1e-7).curves)
            length += c.curve.nurbs().length();
        MINI_CHECK(std::abs(length - 20.3539) < 1e-4);
    }
    const double whole = a.volume_exact();
    double common = 0.0;
    for (bop::Operation op : {bop::Operation::Intersection, bop::Operation::Union, bop::Operation::Difference, bop::Operation::ReverseDifference, bop::Operation::Xor}) {
        bop::Report report;
        const BRep result = bop::apply(a, b, op, 1e-7, &report);
        MINI_CHECK(report.solid && report.failure.empty());
        const double volume = result.volume_exact();
        common = op == bop::Operation::Intersection ? volume : common;
        MINI_CHECK(std::abs(volume - (op == bop::Operation::Intersection ? common : op == bop::Operation::Union ? 2 * whole - common : op == bop::Operation::Xor ? 2 * (whole - common) : whole - common)) < 1e-4);
    }
}

MINI_TEST("BRep BOP", "Edges Ending A Hair Short Of A Face") {
    // The edges of a STEP file end on a face to the precision of its text: 1e-9 short of it there is neither a root nor a touch.
    const NurbsCurve top = arch_top();
    const Vector hair(0, -1e-9, 0);
    MINI_CHECK(noted_nothing(bar(NurbsCurve::create(false, 1, {top.point_at(0.3) + hair, top.point_at(0.6) + hair})), brep_sweep::extrude(arch(), Vector(0, 0, 3)), 0.0));
}

MINI_TEST("BRep BOP", "Edge Along A Face For A Short Stretch") {
    // An edge on the face over a twentieth of its length touches it at no one place, however many points of it are within the tolerance, and crosses it beyond or not at all.
    NurbsCurve top = arch_top();
    top.trim(0.15, 0.9);
    top.insert_nurbsknot(0.6, 1);
    top.insert_nurbsknot(0.64, 1);
    top.set_cv(0, top.get_cv(0) - Vector(0, 0.3, 0));
    top.set_cv(top.cv_count() - 1, top.get_cv(top.cv_count() - 1) - Vector(0, 0.3, 0));
    MINI_CHECK(noted_nothing(bar(top), brep_sweep::extrude(arch(), Vector(0, 0, 3)), 0.0));
}

MINI_TEST("BRep BOP", "Edges Through A Face Far From The Origin") {
    // At 1e7 the coordinates are 2e-9 apart, more than the exact search can do with.
    const BRep whole = brep_sweep::extrude(arch(), Vector(0, 0, 3)), post = bar(NurbsCurve::create(false, 1, {Point(1, 6, 0), Point(-1, 6, 0)}));
    MINI_CHECK(noted_nothing(post, whole, bop::apply(post, whole, bop::Operation::Difference).volume_exact(1e-7), 1e7));
}

MINI_TEST("BRep BOP", "Edge Rising Through A Face On A Narrow Stretch") {
    // A bar 4e-7 under an arch rises through it on a thousandth of its edge: beside a stretch where it is within the tolerance to its end; where no other place of the bar is outside; and on an arch so large that the search for the crossings ends before it gets there.
    const std::array<std::array<double, 4>, 5> rises = {{{1, 0.9, 5e-4, 0.06}, {1, 0.9, 5e-4, 0.012}, {1, 0.9, 2e-4, 0.024}, {1, 0.62, 2e-4, 0.024}, {60, 0.3, 5e-4, 3.6}}};
    for (const auto& [size, at, width, height] : rises) {
        NurbsCurve top = arch_top();
        top.transform(Xform::scale_xyz(size, size, 1));
        const BRep whole = brep_sweep::extrude(brep_sweep::face({Curve(top), Curve::line(top.point_at_end(), top.point_at_start())}), Vector(0, 0, 3));
        top.transform(Xform::translation(0, -4e-7, 0));
        for (int k = -2; k <= 2; ++k)
            top.insert_nurbsknot(at + width * k, 1);
        NurbsCurve flat = top;
        flat.trim(0.05, 0.95);
        top.set_cv(4, top.get_cv(4) + Vector(0, height, 0));
        top.trim(0.05, 0.95);
        // The integral of a uniform cubic basis function is its knot spacing, and x runs at 60 t (1 - t) along the arch.
        const double above = height * width * 60 * at * (1 - at) * size;
        // Ten square units of the bar are within the tolerance of the arch: 4e-6 of volume.
        MINI_CHECK(honest(bar(top, size * 0.5), whole, bop::Operation::Union, whole.volume_exact(1e-7) + above, 0.1 * above + 5e-6));
        const std::array<std::pair<bop::Operation, double>, 2> operations = {{{bop::Operation::Union, whole.volume_exact(1e-7) + above}, {bop::Operation::Intersection, bar(flat, size * 0.5).volume_exact(1e-7)}}};
        for (const auto& [operation, volume] : operations) {
            bop::Report report;
            const BRep result = bop::apply(bar(top, size * 0.5), whole, operation, 0.0, &report);
            MINI_CHECK(!report.failure.empty() || std::abs(result.volume_exact(1e-7) - volume) < 0.1 * above + 5e-6);
        }
    }
}

MINI_TEST("BRep BOP", "Edges Weaving About Each Other") {
    // Two edges drawn after one curve cross again and again and are up to 1e-5 apart in between: the boxes of the exact search part only where they are as short as that.
    NurbsCurve top = arch_top();
    for (int i = 1; i < 6; ++i)
        top.insert_nurbsknot(i / 6.0, 1);
    for (int i = 0; i < top.cv_count(); ++i)
        top.set_cv(i, top.get_cv(i) + Vector(0, i % 2 ? 1e-5 : -1e-5, 0));
    top.trim(0.05, 0.95);
    const BRep whole = brep_sweep::extrude(arch(), Vector(0, 0, 3)), slab = moved(bar(top), 0, 0, -1);
    const double volume = slab.volume_exact(1e-7);
    const std::array<std::tuple<bop::Operation, double, int>, 2> operations = {{{bop::Operation::Intersection, volume, 12}, {bop::Operation::ReverseDifference, 108 - volume, 14}}};
    for (const auto& [operation, expected, faces] : operations) {
        bop::Report report;
        const BRep result = bop::apply(slab, whole, operation, 0.0, &report);
        MINI_CHECK(report.solid && report.failure.empty() && report.log.empty());
        MINI_CHECK(result.face_count() == faces && std::abs(result.volume_exact(1e-7) - expected) < 5e-5);
    }
}

MINI_TEST("BRep BOP", "One Vertex To A Stretch Of Edges Weaving About Each Other") {
    std::vector<Point> cvs = {
        {39, 0, 0},
        {39, 10.977249537993, 0},
        {35.601207018988, 22.104536788531, 0},
        {28.649573411757, 32.129257240693, 0},
        {18.564635206707, 39.705657740672, 0},
        {6.404379607061, 43.711154119598, 0},
        {-6.400528791983, 43.693542592882, 0},
        {-18.48661107616, 39.668713652627, 0},
        {-28.50168528756, 32.193308940259, 0},
        {-35.50087208206, 22.276806055895, 0},
        {-39, 11.138373953634, 0},
        {-39, 0, 0}
    };
    const Point corner(0, -20, 0);
    const Curve arc = NurbsCurve::create_from_parameters(
        cvs,
        std::vector<double>(cvs.size(), 1.0),
        {0, 1},
        {12, 12},
        11
    );
    const BRep sheet = brep_sweep::face({arc, Curve::line(cvs.back(), corner), Curve::line(corner, cvs.front())});
    const BRep part = brep_sweep::extrude(sheet, Vector(0, 0, 4));
    const BRep turned = brep_sweep::extrude(sheet, Vector(0, -3, -4)).transformed(Xform::rotation_z(8, true));
    const bop::DS ds = bop::fill(part, turned, 1e-7);
    std::array<const bop::Edge*, 2> rims{};

    for (const bop::Edge& edge : ds.edges)
        if (!rims[edge.operand] || edge.blocks.size() > rims[edge.operand]->blocks.size())
            rims[edge.operand] = &edge;

    for (const bop::Edge* rim : rims) {
        const bop::Edge& other = *rims[1 - rim->operand];
        const Curve& curve = ds.curve_of(other);

        MINI_CHECK(rim->blocks.size() >= 10);

        for (int b : rim->blocks) {
            const bop::PaveBlock& block = ds.blocks[b];
            double apart = 0.0;

            for (int i = 1; i < 64; ++i) {
                const Point p = ds.block_point(block, i / 64.0);
                const double t = bop::parameter(curve, p, other.t0, other.t1);
                apart = std::max(apart, p.distance(curve.point_at(t)));
            }

            const bool first_made = ds.vertices[ds.real(block.first.vertex)].operand < 0;
            const bool last_made = ds.vertices[ds.real(block.last.vertex)].operand < 0;

            MINI_CHECK(!first_made || !last_made || apart > rim->tolerance + other.tolerance + ds.fuzzy);
        }
    }
}

MINI_TEST("BRep BOP", "Edge Weaving About A Face It Lies On") {
    // The top of a bar lies on an arch, and its edges were fitted to it: they pass through it many times, and are farther off than the tolerances in three places. They are as far off their own face there, and lie on the arch all the same.
    NurbsCurve top = arch_top();
    top.trim(0.15, 0.9);
    for (int k = 1; k < 40; ++k)
        top.insert_nurbsknot(0.15 + 0.75 * k / 40, 1);
    const int count = top.cv_count(), first = static_cast<int>(0.17 * count), last = static_cast<int>(0.82 * count);
    BRep fitted = bar(top);
    for (Curve& edge : fitted.m_curves_3d) {
        if (edge.kind() != Curve::Kind::Nurbs || edge.nurbs().cv_count() != count)
            continue;
        NurbsCurve weaving = edge.nurbs();
        for (int k = 1; k + 1 < count; ++k)
            weaving.set_cv(k, weaving.get_cv(k) + Vector(0, (k % 2 ? 1 : -1) * (k == first || k == last || k == last + 2 ? 1.2e-6 : 3e-7), 0));
        edge = Curve(weaving);
    }
    bop::Report report;
    const BRep result = bop::apply(fitted, brep_sweep::extrude(arch(), Vector(0, 0, 3)), bop::Operation::Intersection, 0.0, &report);
    MINI_CHECK(report.failure.empty() && result.face_count() == 6 && result.edge_count() == 12 && result.vertex_count() == 8);
}

MINI_TEST("BRep BOP", "Section Walk Ending On An Edge That Weaves About The Other Face") {
    // The rim of a hawse bridge was fitted to the bore it sits in: it weaves about the bore's wall by up to fifty tolerances and crosses it more often than the edge search finds. Each wall of the bridge rises from the rim and its section with the bore ends where it leaves the wall across the rim, at a vertex on it: the piece of the section up to that vertex runs along a block of the rim without ending with it, and is that block, so the bore is cut all along the rim.
    // The rim, a cubic of twenty Bezier arcs, and the bore, as the hull of integration/benchy has them
    const std::array<double, 21> knots = {0.0028552414484220002, 0.003010337667828, 0.0031654338872329998, 0.003320530106638, 0.0034756263260439998, 0.0036307225454490001, 0.0037858187648539998, 0.003940914984259, 0.0040184630939620004, 0.0040960112036649999, 0.0041735593133670002, 0.0042511074230699997, 0.004328655532773, 0.0044062036424750003, 0.0045612998618810002, 0.0047163960812859999, 0.0047939441909890003, 0.0048714923006909997, 0.0050265885200970004, 0.0051816847395020002, 0.005336780958907};
    const std::array<std::array<double, 3>, 42> cvs = {{
        {23.457756526728001, -5.178609108821, 19.108817960938001},
        {23.480088949251002, -5.1503334433700001, 19.089802260510002},
        {23.503811502893999, -5.1205402903059998, 19.071090893861001},
        {23.554447543944999, -5.0575505229550002, 19.034760107657},
        {23.581362961698002, -5.0243512641940002, 19.017138718291001},
        {23.638804834148999, -4.9542119037830004, 18.983663613867002},
        {23.669332646476001, -4.9172698887769997, 18.967808706970001},
        {23.734399064487999, -4.8393828738210001, 18.938769396287999},
        {23.768938361402, -4.7984373996979999, 18.925587743996999},
        {23.842237790494998, -4.7125604203920002, 18.903076766001998},
        {23.881004758764, -4.6676218886190002, 18.893751297005},
        {23.962657262076, -4.5741804141419999, 18.880328162198001},
        {24.005550923693999, -4.5256704856600001, 18.876240709838999},
        {24.094802120571, -4.426142817223, 18.874666219333001},
        {24.141162933539, -4.3751252734800001, 18.877196102212999},
        {24.212245855559999, -4.2980871531830003, 18.886658313400002},
        {24.23619079569, -4.272328537071, 18.890751856944},
        {24.284339860266002, -4.2209368238270004, 18.900851752607998},
        {24.308543392341001, -4.1953044483999999, 18.906858313330002},
        {24.356940125329999, -4.1444646348059999, 18.920749307497001},
        {24.381132588128999, -4.119258009618, 18.928633605984},
        {24.429232703008999, -4.0695583364949997, 18.946174274701001},
        {24.453139661264998, -4.0450659803180002, 18.955830186124},
        {24.500412971962, -3.9970478961050002, 18.976747011034},
        {24.523778846540999, -3.9735225730080002, 18.988007274868998},
        {24.569752441218, -3.9276378383189998, 19.011922387548001},
        {24.592359973238, -3.9052785001229999, 19.024576570032},
        {24.658793535261001, -3.8401554761769998, 19.064282220816999},
        {24.701206609962998, -3.7993722922919999, 19.093068971293},
        {24.78154998106, -3.7234785529060002, 19.153447162005001},
        {24.819489200157001, -3.6883561014759998, 19.185031246933001},
        {24.872981676083, -3.6397246992949999, 19.233373754921001},
        {24.890247232061999, -3.6241856947610001, 19.249652278406},
        {24.923674789427999, -3.5943857273419999, 19.282390567774002},
        {24.939837681726001, -3.5801238486160001, 19.298850648479},
        {24.986788274312001, -3.5390943950959999, 19.348379033766001},
        {25.016021567357999, -3.5140958622539999, 19.381572072429002},
        {25.070804087831, -3.4681493462650002, 19.447666179178999},
        {25.096355382052, -3.4471996251419998, 19.480569844463002},
        {25.144248093279, -3.4087269889109999, 19.545708126049998},
        {25.166591010739999, -3.391203065395, 19.577945640374001},
        {25.187551847868001, -3.3751185898910001, 19.609752163806998}}};
    NurbsCurve rim(3, false, 4, 42);
    rim.m_nurbsknot.clear();
    for (size_t i = 0; i < knots.size(); ++i)
        rim.m_nurbsknot.insert(rim.m_nurbsknot.end(), i == 0 || i + 1 == knots.size() ? 3 : 2, knots[i]);
    for (int i = 0; i < 42; ++i)
        rim.set_cv(i, Point(cvs[i][0], cvs[i][1], cvs[i][2]));
    const auto ruled = [](const NurbsCurve& c0, const NurbsCurve& c1) {
        NurbsSurface s;
        s.create_raw(3, false, c0.order(), 2, c0.cv_count(), 2);
        s.m_nurbsknot[0] = c0.m_nurbsknot;
        s.m_nurbsknot[1] = {0.0, 1.0};
        for (int i = 0; i < c0.cv_count(); ++i) {
            s.set_cv(i, 0, c0.get_cv(i));
            s.set_cv(i, 1, c1.get_cv(i));
        }
        return s;
    };
    const auto shifted = [](NurbsCurve c, const Vector& d) {
        c.transform(Xform::translation(d[0], d[1], d[2]));
        return c;
    };
    const Vector up(-0.8616206572830516, 0, 2.8736057215531713), in(0, 1, 0);
    const NurbsSurface wall = ruled(rim, shifted(rim, up));
    std::vector<BRep> sheets = {brep_sew::face(wall, 1e-6), brep_sew::face(ruled(shifted(rim, in), shifted(rim, in + up)), 1e-6), brep_sew::face(ruled(rim, shifted(rim, in)), 1e-6), brep_sew::face(ruled(shifted(rim, up), shifted(rim, up + in)), 1e-6)};
    for (double u : {knots.front(), knots.back()}) {
        const NurbsCurve rail = wall.iso_curve(1, u);
        sheets.push_back(brep_sew::face(ruled(rail, shifted(rail, in)), 1e-6));
    }
    const BRep bridge = brep_sew::solid(sheets, 1e-5);
    const Vector axis(0.7071067811866493, -0.6984011233336535, -0.11061587104094556), origin = Vector(24.198656672801327, -4.574626653109219, 20.86803163687767) - axis * 3.0;
    BRep bore = BRep::create_cylinder(2.0, 6.0);
    bore.transform(Xform::rotation(Vector(0, 0, 1).cross(axis).normalized(), std::acos(axis[2])));
    bore.transform(Xform::translation(origin[0], origin[1], origin[2]));
    std::array<double, 3> volumes{};
    for (bop::Operation operation : {bop::Operation::Union, bop::Operation::Intersection, bop::Operation::Difference}) {
        bop::Report report;
        const BRep result = bop::apply(bridge, bore, operation, 0.0, &report);
        MINI_CHECK(report.failure.empty() && report.solid);
        volumes[static_cast<int>(operation)] = result.volume_exact(1e-7);
    }
    const double whole = bore.volume_exact(1e-7), part = bridge.volume_exact(1e-7), outside = volumes[static_cast<int>(bop::Operation::Difference)];
    MINI_CHECK(outside > 0.3 && outside < 0.4 && std::abs(volumes[static_cast<int>(bop::Operation::Union)] - whole - outside) < 1e-5 && std::abs(volumes[static_cast<int>(bop::Operation::Intersection)] - part + outside) < 1e-5);
}

MINI_TEST("BRep BOP", "Boss Standing Over The Rounded Edge Of Its Plate") {
    const double rounding = 334.6;
    const double radius = 111.02;
    const double centre = -50.9;
    const double depth = 130.0;
    const double lift = 3e-9;
    const double y = -depth;
    const double left = centre - radius - 20.0;
    const double right = 6.0 + rounding;
    const double floor = -rounding;
    const double top = 10.0 - rounding + lift;
    const BRep plate = brep_sweep::extrude(
        brep_sweep::face({
            Curve::line(Point(left, y, floor), Point(left, y, 10)),
            Curve::line(Point(left, y, 10), Point(6, y, 10)),
            Curve::circle(
                Point(6, y, top),
                Vector(0, 0, 1),
                Vector(1, 0, 0),
                rounding,
                0.0,
                0.5 * Tolerance::PI
            ),
            Curve::line(Point(right, y, top), Point(right, y, floor)),
            Curve::line(Point(right, y, floor), Point(left, y, floor))
        }),
        Vector(0, 2.0 * depth, 0)
    );
    const BRep boss = moved(
        BRep::create_cylinder(radius, 8.0),
        centre,
        0,
        10
    );
    const double plate_volume = plate.volume_exact(1e-7);
    const double boss_volume = boss.volume_exact(1e-7);
    const std::vector<std::pair<bop::Operation, double>> expected = {
        {bop::Operation::Union, plate_volume + boss_volume},
        {bop::Operation::Difference, plate_volume},
        {bop::Operation::ReverseDifference, boss_volume},
        {bop::Operation::Xor, plate_volume + boss_volume}
    };

    for (const std::pair<bop::Operation, double>& check : expected) {
        bop::Report report;
        const BRep result = bop::apply(
            plate,
            boss,
            check.first,
            0.0,
            &report
        );

        MINI_CHECK(report.failure.empty());
        MINI_CHECK(report.solid);
        MINI_CHECK(std::abs(result.volume_exact(1e-7) - check.second) < 1e-6 * check.second);
    }
}

MINI_TEST("BRep BOP", "Edge Rising A Few Tolerances Off A Face It Lies On") {
    // A bar on an arch, or 1e-7 under it, rises 2 to 200 tolerances to a peak at a knot of its edge, where the middles of the spans on both sides reach less than three quarters of it. What stands out of the arch is cut off, or the operation fails.
    const BRep whole = brep_sweep::extrude(arch(), Vector(0, 0, 3));
    const NurbsCurve flat = arch_top();
    for (double under : {0.0, 1e-7})
        for (double tolerances : {2, 5, 20, 50, 110, 200})
            for (double width : {0.0005, 0.005, 0.03}) {
                NurbsCurve top = arch_top();
                for (int k = -2; k <= 2; ++k)
                    top.insert_nurbsknot(0.6 + width * k, 1);
                top.set_cv(4, top.get_cv(4) + Vector(0, 1.5 * tolerances * 2e-7, 0));
                // What stands out of the arch, x moving at 60 t (1 - t) along it
                double sliver = 0.0;
                for (int i = 0; i < 1000; ++i) {
                    const double t = 0.6 + width * (0.004 * i - 1.998);
                    sliver += std::max(0.0, top.point_at(t)[1] - flat.point_at(t)[1] - under) * 60 * t * (1 - t) * 0.004 * width;
                }
                top.transform(Xform::translation(0, -under, 0));
                top.trim(0.15, 0.9);
                for (bop::Operation operation : {bop::Operation::Difference, bop::Operation::Intersection}) {
                    bop::Report report;
                    const BRep result = bop::apply(bar(top), whole, operation, 0.0, &report);
                    double cut = -1.0;
                    try {
                        cut = operation == bop::Operation::Intersection ? bar(top).volume_exact(1e-9) - result.volume_exact(1e-9) : result.face_count() > 0 ? result.volume_exact(1e-9) : 0.0;
                    } catch (const std::exception&) {
                    }
                    MINI_CHECK(!report.failure.empty() || std::abs(cut - sliver) < 0.5 * sliver);
                }
            }
}

MINI_TEST("BRep BOP", "Grooved Rings Touching Where Their Sections Cross") {
    // Two rings turned 4.4 degrees about a diameter touch at the bottom of their grooves. The section crosses itself there on a seam and reaches the crossing by two links along it, one a little under 1e-5 long and one a little over: the vertex that takes the first covers the second.
    const Point p(-5.41, 0, 54.38), q(5.41, 0, 54.38), r(5.41, 0, 20), s(-5.41, 0, 20);
    const BRep profile = brep_sweep::face({brep_sweep::arc(p, Point(0, 0, 48.97), q), Curve::line(q, r), Curve::line(r, s), Curve::line(s, p)});
    const BRep ring = brep_sweep::revolve(profile, Point(0, 0, 0), Vector(1, 0, 0));
    for (double turn : {4.419999999999997, 4.469999999999996, 4.479999999999996}) {
        const BRep other = ring.transformed(Xform::rotation_z(turn, true));
        double sum = 0.0;
        for (bop::Operation operation : {bop::Operation::Intersection, bop::Operation::Union}) {
            bop::Report report;
            sum += bop::apply(ring, other, operation, 1e-7, &report).volume_exact();
            MINI_CHECK(report.solid && report.failure.empty() && report.log.empty());
        }
        MINI_CHECK(std::abs(sum - 2 * ring.volume_exact()) < 1e-3);
    }
}

MINI_TEST("BRep BOP", "Bar Turned And Tilted By A Hair") {
    // Two bars tilted by 3e-9 are one within the tolerance where their faces are sampled, an eighteenth short of the ends, and part by a little more at the rims. The rims are one there as well, not cut where they leave the tolerance.
    const auto at = [](double degrees) { return Point(-115, 6.5 * std::cos(degrees * 3.14159265358979323846 / 180), 6.5 * std::sin(degrees * 3.14159265358979323846 / 180)); };
    const BRep bar = brep_sweep::extrude(brep_sweep::face({brep_sweep::arc(at(0), at(50), at(105)), brep_sweep::arc(at(105), at(200), at(288)), brep_sweep::arc(at(288), at(320), at(0))}), Vector(230, 0, 0));
    for (double gap : {3.1e-7, 3.2e-7, 3.3e-7}) {
        const BRep other = bar.transformed(Xform::rotation_x(30, true)).transformed(Xform::rotation_y(gap / 115));
        for (bop::Operation operation : {bop::Operation::Intersection, bop::Operation::Union, bop::Operation::Difference, bop::Operation::ReverseDifference}) {
            const bool whole = operation == bop::Operation::Intersection || operation == bop::Operation::Union;
            bop::Report report;
            const BRep result = bop::apply(bar, other, operation, 1e-7, &report);
            MINI_CHECK(report.failure.empty() && report.log.empty() && result.face_count() == (whole ? 8 : 0));
            MINI_CHECK(!whole || std::abs(result.volume_exact(1e-3) - bar.volume_exact(1e-3)) < 0.02);
        }
    }
}

MINI_TEST("BRep BOP", "A Loop That Starts Past A Loose Edge") {
    // PutBoundPaveOnCurve: an egg dips 2e-4 through the top of a prism beside its slanting edge, which runs 5e-4 below the top. The loop it cuts starts past that edge, outside the top, and takes no vertex there.
    BRep wedge = bop::apply(moved(BRep::create_box(4, 4, 1), 0, 0, -0.5), BRep::create_box(8, 8, 2).transformed(Xform::rotation_z(45, true) * Xform::translation(4, 0, 0)), bop::Operation::Difference);
    for (BRepEdge& e : wedge.m_edges) {
        BRepVertex &p = wedge.m_vertices[e.start_vertex], &q = wedge.m_vertices[e.end_vertex];
        if (std::min(p.point[2], q.point[2]) < -1e-9 || std::max(std::abs(p.point[0] + p.point[1]), std::abs(q.point[0] + q.point[1])) > 1e-9)
            continue;
        e.curve_3d_index = wedge.add_curve_3d(Curve(NurbsCurve::create(false, 2, {p.point, Point(0, 0, -1e-3), q.point})));
        e.range = {0.0, 0.0};
        e.tolerance = p.tolerance = q.tolerance = 5.1e-4;
    }
    const BRep egg = BRep::create_sphere(1).transformed(Xform::translation(0.005, 0, 1 - 2e-4) * Xform::rotation_z(30, true) * Xform::scale_xyz(1.3, 0.8, 1) * Xform::rotation_x(90, true) * Xform::rotation_z(40, true));
    for (bop::Operation operation : {bop::Operation::Intersection, bop::Operation::Union, bop::Operation::Difference, bop::Operation::ReverseDifference, bop::Operation::Xor}) {
        bop::Report report;
        bop::apply(wedge, egg, operation, 1e-7, &report);
        MINI_CHECK(report.failure.empty());
    }
}

MINI_TEST("BRep BOP", "Bodies Moved Within The Fuzzy Value") {
    // Moved by more than both tolerances and by less than these and the fuzzy value: the boxes part, the bodies are one.
    const auto bar = [](double radius, double from, double height) { return brep_sweep::extrude(brep_sweep::face({Curve::circle(Point(0, 0, from), Vector(1, 0, 0), Vector(0, 1, 0), radius)}), Vector(0, 0, height)); };
    const BRep rod = bar(6.5, 0, 23), tube = bop::apply(rod, bar(4, -1, 25), bop::Operation::Difference, 1e-7);
    for (double gap : {2.1e-7, 2.5e-7, 2.9e-7})
        for (bop::Operation operation : {bop::Operation::Intersection, bop::Operation::Union, bop::Operation::Difference, bop::Operation::ReverseDifference}) {
            const bool whole = operation == bop::Operation::Intersection || operation == bop::Operation::Union;
            for (const auto& [body, move] : {std::pair(&rod, Vector(-gap, 0, 0)), std::pair(&tube, Vector(0, 0, gap))}) {
                bop::Report report;
                const BRep result = bop::apply(*body, body->transformed(Xform::translation(move[0], move[1], move[2]) * Xform::rotation_z(30, true)), operation, 1e-7, &report);
                MINI_CHECK(report.failure.empty() && report.log.empty() && result.face_count() == (whole ? body->face_count() + 1 + (body == &tube) : 0));
            }
        }
}

MINI_TEST("BRep BOP", "Flared Bar Beside A Straight One") {
    // One bar flares by a hair within its last twentieth, past the samples that tell two faces for one. Up to a fifth more than the tolerance its rim is one with the other as the sides are. Farther off the rims part, and what lies between them is a refusal or the sliver that is there.
    const auto bar = [](double flare) {
        std::vector<Point> poles;
        for (double z : {0.0, 50.0, 340.0 / 3, 558.5 / 3, 638.5 / 3, 678.5 / 3, 230.0})
            poles.push_back(Point(z < 230 ? 6.5 : 6.5 + flare, 0, z));
        const Curve side = flare > 0 ? Curve(NurbsCurve::create_from_parameters(poles, std::vector<double>(7, 1.0), {0, 150, 190, 218.5, 230}, {4, 1, 1, 1, 4}, 3)) : Curve::line(poles.front(), poles.back());
        const Point o(0, 0, 0), top(0, 0, 230);
        return brep_sweep::revolve(brep_sweep::face({Curve::line(o, poles.front()), side, Curve::line(poles.back(), top), Curve::line(top, o)}), o, Vector(0, 0, 1));
    };
    const double whole = bar(0).volume_exact(1e-3);
    for (const auto& [shift, flare] : {std::pair(1e-7, 2.2e-7), std::pair(1.5e-7, 2e-7), std::pair(2e-7, 1.5e-7), std::pair(2.5e-7, 1e-7), std::pair(2e-7, 1.7e-7), std::pair(2.9e-7, 0.8e-7)}) {
        const bool one = shift + flare < 1.2 * 3e-7;
        const BRep wide = bar(flare), other = bar(0).transformed(Xform::translation(-shift, 0, 0) * Xform::rotation_z(30, true));
        for (bop::Operation operation : {bop::Operation::Intersection, bop::Operation::Union, bop::Operation::Difference, bop::Operation::ReverseDifference}) {
            const bool common = operation == bop::Operation::Intersection || operation == bop::Operation::Union;
            if (!one && operation != bop::Operation::Union && operation != bop::Operation::Difference)
                continue;
            bop::Report report;
            const BRep result = bop::apply(wide, other, operation, 1e-7, &report);
            const double sliver = one ? 0.0 : 2 * 3.14159265358979323846 * 6.5 * flare * 11.5 / 4;
            MINI_CHECK(!one || (report.failure.empty() && report.log.empty() && result.face_count() == (common ? 4 : 0)));
            MINI_CHECK(!report.failure.empty() || (common ? std::abs(result.volume_exact(1e-3) - whole) < 1e-3 : std::abs(result.volume_exact(1e-3) - sliver) <= 0.01 * sliver));
        }
    }
}

MINI_TEST("BRep BOP", "Boxes With A Cap Off Its Rim") {
    // A unit box whose cap lies 0.002 above the edges around it, against itself turned by a few degrees: where a rim crosses the other's walls at a shallow angle the sections end ten times as far from it as it is loose, and their vertex covers that strip. No face is lost in it.
    const double loose = 0.002;
    BRep box = BRep::create_box(1, 1, 1);
    for (const BRepFace& f : box.m_faces)
        if (Surface& s = box.m_surfaces[f.surface_index]; s.distance(Point(0, 0, 0.5)) < 1e-9)
            s = s.transformed(Xform::translation(0, 0, loose));
    box.update_tolerances();
    MINI_CHECK(box.is_valid());
    const double whole = box.volume_exact(1e-6);
    for (const auto& [z, x, y] : {std::array{1, 5, 0}, std::array{1, 6, 0}, std::array{2, 2, 1}}) {
        const BRep turned = box.transformed(Xform::rotation_z(z, true) * Xform::rotation_x(x, true) * Xform::rotation_y(y, true));
        std::array<double, 3> volume{};
        std::array<bop::Operation, 3> operations{bop::Operation::Intersection, bop::Operation::Difference, bop::Operation::Union};
        for (size_t k = 0; k < 3; ++k) {
            bop::Report report;
            const BRep result = bop::apply(box, turned, operations[k], 0.0, &report);
            MINI_CHECK(report.solid && report.failure.empty() && (k > 0 || result.face_count() == 12));
            volume[k] = result.volume_exact(1e-6);
        }
        MINI_CHECK(std::abs(volume[0] + volume[1] - whole) < 1e-5 && std::abs(volume[2] - volume[1] - whole) < 1e-5);
    }
}

MINI_TEST("BRep BOP", "Body Running Through Itself Turned In Itself") {
    const Polyline contour({
        {0, 0, 0},
        {5, 0, 0},
        {5, 0, 5},
        {2, 0, 5},
        {6, 0, 3},
        {6, 0, 8},
        {0, 0, 8},
        {0, 0, 0}
    });
    const BRep profile = BRep::from_polylines({contour});
    const BRep body = brep_sweep::revolve(profile, {0, 0, 0}, {0, 0, 1});
    const BRep turned = body.transformed(Xform::rotation_z(30, true));

    for (bop::Operation operation : {bop::Operation::Difference, bop::Operation::ReverseDifference, bop::Operation::Xor}) {
        bop::Report report;
        const BRep empty = bop::apply(
            body,
            turned,
            operation,
            1e-7,
            &report
        );

        MINI_CHECK(empty.face_count() == 0);
        MINI_CHECK(report.failure.empty());
    }
}

MINI_TEST("BRep BOP", "Round Body Turned In Itself") {
    // Round within a few 1e-6, so that the rims weave about each other: each stretch they share holds one vertex, however long, and a piece is one edge of both where more than half of it lies on the other.
    for (const auto& [out, turn] : {std::pair{1e-6, 20.0}, std::pair{4e-6, 5.0}}) {
        const BRep a = BRep::create_cylinder(1, 4).transformed(Xform::scale_xyz(1 + out, 1 - out, 1)), b = a.transformed(Xform::rotation_z(turn, true));
        for (bop::Operation operation : {bop::Operation::Intersection, bop::Operation::Union, bop::Operation::Difference, bop::Operation::ReverseDifference, bop::Operation::Xor}) {
            const bool body = operation == bop::Operation::Intersection || operation == bop::Operation::Union;
            bop::Report report;
            const BRep result = bop::apply(a, b, operation, 1e-7, &report);
            MINI_CHECK(report.failure.empty() && result.face_count() == (body ? 4 : 0));
            MINI_CHECK(!body || std::abs(result.volume_exact() - a.volume_exact()) < 1e-5);
        }
    }
}

MINI_TEST("BRep BOP", "A Pcurve Beside The Next Keeps Its End") {
    // BRepTopAdaptor_FClass2d samples every edge of a wire up to its last point: a face whose pcurve ends 1e-3 beside the next holds the strip up to it, where a polygon of all but the last points cuts the corner from the last sample but one.
    BRep box = BRep::create_box(1, 1, 1);
    const BRepRef use = box.wire_edges(box.m_faces[0].wires[0])[0];
    const bop::Span span = bop::pcurve_span(box, use.index, 0, use.orientation);
    const bool back = use.orientation == BRepOrientation::Reversed;
    const Point p0 = span.at(back ? 1.0 : 0.0), p1 = span.at(back ? 0.0 : 1.0);
    const Vector along = p1 - p0;
    Vector out = Vector(along[1], -along[0], 0) * (1.0 / along.magnitude());
    const auto at = [&](double s, double off) { return p0 + along * s + out * off; };
    if (bop::face_region(box, 0, 1e-7).state(at(0.5, 1e-2)) == 1)
        out = out * -1.0;
    const double d = 1e-3;
    for (BRepCurveOnSurface& pc : box.m_edges[use.index].pcurves)
        if (pc.surface_index == box.m_faces[0].surface_index) {
            pc.curve_2d_index = box.add_curve_2d(Curve2d(NurbsCurve::create(false, 1, back ? std::vector<Point>{at(1, d), at(0, d)} : std::vector<Point>{at(0, d), at(1, d)})));
            pc.range = {0.0, 0.0};
        }
    const bop::Region region = bop::face_region(box, 0, 1e-7);
    MINI_CHECK(region.state(at(0.5, -1e-2)) == 1 && region.state(at(15.0 / 16.0, 0.75 * d)) == 1 && region.state(at(15.0 / 16.0, 2 * d)) == -1);
}

MINI_TEST("BRep BOP", "A Face That Runs Through Its Own Vertex Twice") {
    // The top of a prism over a bow tie runs through its middle vertex twice. A box that cuts the prism below changes none of its edges, and BOPAlgo_Builder keeps such a face as it is: OCCT has one face there, not two.
    const Point o(0, 0, 0), p(2, -1, 0), q(2, 1, 0), r(-2, 1, 0), s(-2, -1, 0);
    const BRep bow = brep_sweep::extrude(brep_sweep::face({Curve::line(o, p), Curve::line(p, q), Curve::line(q, o), Curve::line(o, r), Curve::line(r, s), Curve::line(s, o)}), Vector(0, 0, 1));
    const BRep box = BRep::create_box(6, 4, 1).transformed(Xform::translation(0.3, 0.2, -0.3));
    const std::array<int, 4> faces{9, 13, 9, 13};
    for (bop::Operation operation : {bop::Operation::Intersection, bop::Operation::Union, bop::Operation::Difference, bop::Operation::ReverseDifference}) {
        bop::Report report;
        const BRep result = bop::apply(bow, box, operation, 0.0, &report);
        MINI_CHECK(report.solid && report.failure.empty() && result.face_count() == faces[static_cast<int>(operation)]);
    }
}

MINI_TEST("BRep BOP", "A Cap Bounded By A Circle Within Its Vertex's Tolerance") {
    // The circles of the rod lie within the tolerance of their vertices. OCCT drops a pave block that its merged vertices made a micro edge (RemovePaveBlocks), never one of an edge that closed on its vertex from the start: the bottom cap keeps its circle.
    BRep rod = BRep::create_cylinder(0.02, 10);
    for (BRepVertex& v : rod.m_vertices)
        v.tolerance = 0.05;
    bop::Report report;
    const BRep result = bop::apply(rod, moved(BRep::create_box(6, 6, 7), 0, 0, 8.5), bop::Operation::Difference, 0.0, &report);
    MINI_CHECK(report.solid && report.failure.empty() && result.face_count() == 3);
    MINI_CHECK(report.solid && std::abs(brep_measure::volume(result) - 5.0 * Tolerance::PI * 0.02 * 0.02) < 1e-12);
}

MINI_TEST("BRep BOP", "Edge Crossings Of Lines And Planes Fuse Across Their Reach") {
    // PerformEF gives each new line/plane crossing half its common range for TreatNewVertices: where a tight crease and a slightly dropped loose one cross the other operand's wall and chamfer 2e-4 apart, within that reach, OCCT fuses them into one vertex with no micro section edge between.
    const double drop = 1.74e-5;
    const std::array<Point, 10> p{
        Point(-20, -14, -1), Point(-20, -5, -1), Point(-20, -5, 0), Point(-20, -8.5, 0), Point(-20, -9, 0.5),
        Point(-20, -9, 2), Point(-20, -10, 2), Point(-20, -10, 0.5 - drop), Point(-20, -10.5, 0), Point(-20, -14, 0)};
    std::vector<Curve> ring;
    for (size_t i = 0; i < p.size(); ++i)
        ring.push_back(Curve::line(p[i], p[(i + 1) % p.size()]));
    BRep bar = brep_sweep::extrude(brep_sweep::face(ring), Vector(40, 0, 0));
    for (BRepEdge& e : bar.m_edges) {
        const Point &a = bar.m_vertices[e.start_vertex].point, &b = bar.m_vertices[e.end_vertex].point;
        if (std::abs(a[1] + 10) < 1e-6 && std::abs(b[1] + 10) < 1e-6 && std::abs(a[2] - 0.5) < 1e-4 && std::abs(b[2] - 0.5) < 1e-4)
            e.tolerance = 1.25e-5;
    }
    bar.update_tolerances();
    MINI_CHECK(bar.is_valid());
    const BRep turned = bar.transformed(Xform::rotation_z(5, true));
    const std::array<std::array<int, 3>, 5> expected{{{22, 52, 32}, {46, 106, 62}, {30, 68, 44}, {30, 68, 44}, {60, 120, 64}}};
    for (bop::Operation op : {bop::Operation::Intersection, bop::Operation::Union, bop::Operation::Difference, bop::Operation::ReverseDifference, bop::Operation::Xor}) {
        bop::Report report;
        const BRep r = bop::apply(bar, turned, op, 1e-7, &report);
        const auto& exp = expected[static_cast<int>(op)];
        MINI_CHECK(report.solid && report.failure.empty() && r.face_count() == exp[0] && r.edge_count() == exp[1] && r.vertex_count() == exp[2]);
    }
}

MINI_TEST("BRep BOP", "Fillet Bowing Within Its Edge Tolerance Past A Coplanar Wall") {
    // A cylindrical fillet of radius hypot(25, 0.008) centered 0.008 above its tangent corner (10, y, 45) bows 1.28e-6 past the x = 10 wall at z = 45.008,
    // covered by the 1.3e-6 tolerance FixIntersectingEdges gives its circular end arcs. A box sharing the x = 10 wall cuts the cylinder along z = 45.016
    // where PerformEF already merged each circular arc's crossing into its corner vertex, so PutBoundPaveOnCurve must not add bound vertices on those arcs.
    const double r = std::hypot(25.0, 0.008), zc = 45.008, zt = zc + r, t1 = 0.5 * std::acos(-1.0) + std::atan2(0.008, 25.0);
    const Point p0(10, 0, 0), p1(40, 0, 0), p2(40, 0, zt), p3(35, 0, zt), p4(10, 0, 45);
    const Curve arc = Curve::circle(Point(35, 0, zc), Vector(0, 0, 1), Vector(-1, 0, 0), r, 0.0, t1);
    BRep body = brep_sweep::extrude(brep_sweep::face({Curve::line(p0, p1), Curve::line(p1, p2), Curve::line(p2, p3), arc, Curve::line(p4, p0)}), Vector(0, 20, 0));
    for (size_t i = 0; i < body.m_edges.size(); ++i)
        if (body.edge_curve(static_cast<int>(i)).kind() == Curve::Kind::Circle)
            body.m_edges[i].tolerance = 1.3e-6;
    body.update_tolerances();
    MINI_CHECK(body.is_valid());
    const BRep box = moved(BRep::create_box(30, 40, 50), 25, 10, 25);
    for (bop::Operation op : {bop::Operation::Intersection, bop::Operation::Union, bop::Operation::Difference, bop::Operation::ReverseDifference, bop::Operation::Xor}) {
        bop::Report report;
        const BRep res = bop::apply(body, box, op, 1e-7, &report);
        MINI_CHECK(report.solid && report.failure.empty() && report.log.empty() && res.is_valid());
    }
}

MINI_TEST("BRep BOP", "Micro Section Within A Vertex's Reach Is Not Closed Into A Loop") {
    // Two unequal cylinders tangent to z = -19 along their u = 0 rulings emit a 4.6e-8 section fragment beside the crossing vertex of their rulings.
    // Its ends lie within the section's 1e-7 tolerance, so put_curve_paves must require the curve to leave the vertex's reach before closing both ends on it.
    const auto patch = [](const Surface& s, double u0, double u1, double v0, double v1) {
        BRep b;
        const int si = b.add_surface(s);
        const int i0 = b.add_vertex(s.point_at(u0, v0)), i1 = b.add_vertex(s.point_at(u1, v0));
        const int i2 = b.add_vertex(s.point_at(u1, v1)), i3 = b.add_vertex(s.point_at(u0, v1));
        const auto arc = [&](int from, int to, double ua, double va, double ub, double vb) {
            const Curve c = ua == ub ? Curve::line(s.point_at(ua, va), s.point_at(ub, vb))
                : Curve::circle(s.origin() + s.z() * va, s.x(), s.z().cross(s.x()), s.radius(), ua, ub);
            const int e = b.add_edge(b.add_curve_3d(c), from, to);
            Curve2d on = Curve2d::line(ua, va, ub, vb);
            on.set_domain(c.domain().first, c.domain().second);
            b.add_pcurve(e, si, b.add_curve_2d(on));
            return e;
        };
        const std::vector<BRepRef> loop = {{arc(i0, i1, u0, v0, u1, v0), BRepOrientation::Forward},
            {arc(i1, i2, u1, v0, u1, v1), BRepOrientation::Forward},
            {arc(i3, i2, u0, v1, u1, v1), BRepOrientation::Reversed},
            {arc(i0, i3, u0, v0, u0, v1), BRepOrientation::Reversed}};
        const int fi = b.add_face(si, {{b.add_wire(loop), BRepOrientation::Forward}});
        b.m_faces[fi].tolerance = 1e-7;
        b.add_solid({{b.add_shell({{fi, BRepOrientation::Forward}}), BRepOrientation::Forward}});
        return b;
    };
    const double pi = std::acos(-1.0), half = 0.5 * pi;
    const BRep f1 = patch(Surface::cylinder(Point(26.280714827488, -15.0, -18.6), Vector(0, 1, 0), Vector(0, 0, -1), 0.4, {-pi, 0.0, 0.0, 30.0}), -2.12655204790686, 0.0, 0.0, 30.0)
        .transformed(Xform::translation(13.3403573, 0, -8.50000005) * Xform::rotation(Vector(0, 0, 1), 5, true) * Xform::translation(-13.3403573, 0, 8.50000005));
    const BRep f2 = patch(Surface::cylinder(Point(20.284372293928, 14.5, -18.5), Vector(1, 0, 0), Vector(0, 0, -1), 0.5, {-half, 0.0, -0.4591388, 5.5384674}), -half, 0.0, -0.4591388, 5.5384674);
    const bop::DS ds = bop::fill(f1, f2, 1e-7);
    MINI_CHECK(std::none_of(ds.blocks.begin(), ds.blocks.end(), [&](const bop::PaveBlock& pb) { return pb.curve >= 0 && ds.real(pb.first.vertex) == ds.real(pb.last.vertex); }));
}

MINI_TEST("BRep BOP", "Loose Curved Edges Crossing At An Angle") {
    // IntTools_EdgeEdge::FindBestSolution: two loose multi-span B-spline edges crossing at 5 degrees (sine > 0.05) share one common part; hits near span boundaries slide to the nearest point instead of splitting the crossing into several paves.
    std::vector<Point> pts;
    for (int k = 0; k <= 15; ++k) {
        const double y = -0.25 + 0.50 * k / 15.0;
        pts.push_back(Point(-2.0 + 0.24 * y * y, y, 0.31 * y * y));
    }
    const NurbsCurve nc = NurbsCurve::create_from_parameters(pts, std::vector<double>(16, 1.0), {0, 1, 2, 3, 4, 5}, {4, 3, 3, 3, 3, 4}, 3);
    const double z_back = 0.5 * 0.31 / 0.24;
    BRep a = brep_sweep::extrude(brep_sweep::face({Curve(nc), Curve::line(pts.back(), Point(-1.5, 0.25, z_back)), Curve::line(Point(-1.5, 0.25, z_back), Point(-1.5, -0.25, z_back)), Curve::line(Point(-1.5, -0.25, z_back), pts.front())}), Vector(0.31, 0, -0.24));
    int loose_e = -1;
    for (size_t i = 0; i < a.m_edges.size(); ++i)
        if (a.m_curves_3d[a.m_edges[i].curve_3d_index].kind() == Curve::Kind::Nurbs && a.m_vertices[a.m_edges[i].start_vertex].point[0] < -1.8) {
            a.m_edges[i].tolerance = a.m_vertices[a.m_edges[i].start_vertex].tolerance = a.m_vertices[a.m_edges[i].end_vertex].tolerance = 0.006;
            loose_e = static_cast<int>(i);
            break;
        }
    const BRep b = a.transformed(Xform::rotation_z(5, true));
    const bop::DS ds = bop::fill(a, b, 1e-7);
    double max_vt = 0.0;
    for (const bop::Vertex& v : ds.vertices)
        if (v.sd < 0)
            max_vt = std::max(max_vt, v.tolerance);
    MINI_CHECK(loose_e >= 0 && ds.edges[ds.edge_offset[0] + loose_e].paves.size() == 3 && max_vt < 0.01);
}

MINI_TEST("BRep BOP", "Edge Face Growth Keeps Pre-EF Vertex Limit") {
    // PerformEF checks existing paves against their pre-EF tolerances so an operand-0 crossing that grows a tight (< 0.01) vertex past 0.01 does not unlock the >= 0.01 limit for operand 1 and break symmetry between fill(a, b) and fill(b, a).
    const auto make_box = [](double z_shift, double dz) {
        BRep s = BRep::create_box(1.0, 0.5, 0.5).transformed(Xform::translation(0.0, -0.25, z_shift));
        for (BRepEdge& e : s.m_edges) {
            const Point &p = s.m_vertices[e.start_vertex].point, &q = s.m_vertices[e.end_vertex].point;
            if (std::abs(p[1]) < 1e-9 && std::abs(q[1]) < 1e-9 && std::abs(p[2]) < 1e-9 && std::abs(q[2]) < 1e-9) {
                const Curve ln = Curve::line(Point(p[0], 0, dz), Point(q[0], 0, dz));
                e.curve_3d_index = s.add_curve_3d(ln);
                e.range = {ln.domain().first, ln.domain().second};
                e.tolerance = s.m_vertices[e.start_vertex].tolerance = s.m_vertices[e.end_vertex].tolerance = 0.004;
            }
        }
        return s;
    };
    const BRep a = make_box(-0.25, 0.0033);
    const BRep b = make_box(0.25, 0.0015).transformed(Xform::translation(0, 0, 0.0018) * Xform::rotation_y(-1.43, true) * Xform::rotation_z(2.0, true));
    const bop::DS ds_ab = bop::fill(a, b, 1e-7), ds_ba = bop::fill(b, a, 1e-7);
    double max_ab = 0.0, max_ba = 0.0;
    for (const bop::Vertex& v : ds_ab.vertices)
        if (v.sd < 0)
            max_ab = std::max(max_ab, v.tolerance);
    for (const bop::Vertex& v : ds_ba.vertices)
        if (v.sd < 0)
            max_ba = std::max(max_ba, v.tolerance);
    MINI_CHECK(max_ab < 0.1 && std::abs(max_ab - max_ba) < 1e-12);
}

MINI_TEST("BRep BOP", "Section Valid Range Between Asymmetric Vertex Spheres") {
    // BRepLib::FindValidRange: a section piece of length 0.1 between vertex spheres of 0.005 and 0.076 has an uncovered valid range on (0.005, 0.024) even though 0.25, 0.5 and 0.75 all fall inside the larger sphere.
    BRep a = BRep::create_box(1.0, 1.0, 0.1).transformed(Xform::translation(0.5, 0.0, 0.05));
    BRep b = BRep::create_box(1.0, 1.0, 0.1).transformed(Xform::translation(0.0, 0.5, 0.05));
    for (BRepEdge& e : b.m_edges) {
        const Point &p = b.m_vertices[e.start_vertex].point, &q = b.m_vertices[e.end_vertex].point;
        if (std::max(p[1], q[1]) < 1e-9 && std::abs(p[2] - q[2]) < 1e-9) {
            const double t = p[2] < 0.05 ? 0.005 : 0.076;
            e.tolerance = b.m_vertices[e.start_vertex].tolerance = b.m_vertices[e.end_vertex].tolerance = t;
        }
    }
    const bop::DS ds = bop::fill(a, b, 1e-7);
    int sec_blocks = 0;
    for (const bop::PaveBlock& blk : ds.blocks)
        if (blk.curve >= 0)
            ++sec_blocks;
    MINI_CHECK(sec_blocks == 2);
}

MINI_TEST("BRep BOP", "Bound Pave On Natural Freeform Rim And Quadric Quartic") {
    // PutBoundPaveOnCurve, CorrectSurfaceBoundaries, IntPatch_RstInt: a freeform bulged barrel sharing its top and bottom circles with a turned copy stops its walked sections on those natural domain bounds and cuts the shared circles there; unequal skew cylinders cut their degree-7 closed-form section at one face's loose bound inside the other.
    BRep barrel = BRep::create_cylinder(2, 2);
    for (BRepFace& face : barrel.m_faces)
        if (barrel.m_surfaces[face.surface_index].kind() == Surface::Kind::Cylinder) {
            NurbsSurface s = barrel.m_surfaces[face.surface_index].nurbs();
            s.increase_degree(1, 2);
            for (int i = 1; i + 1 < s.cv_count(0); ++i) {
                const Point p = s.get_cv(i, 1);
                const double w = s.weight(i, 1);
                s.set_cv(i, 1, Point(p[0] + 0.5 * w, p[1] + 0.3 * w, p[2]));
            }
            barrel.m_surfaces[face.surface_index] = Surface(s);
            for (BRepEdge& e : barrel.m_edges) {
                const Curve& c3 = barrel.m_curves_3d[e.curve_3d_index];
                if (c3.kind() == Curve::Kind::Circle)
                    for (BRepCurveOnSurface& pc : e.pcurves)
                        if (pc.surface_index == face.surface_index)
                            pc.curve_2d_index = barrel.add_curve_2d(Curve2d(bop::project(c3, c3.domain().first, c3.domain().second, barrel.m_surfaces[face.surface_index]).nurbs()));
            }
        }
    MINI_CHECK(barrel.is_valid());
    const BRep turned = barrel.transformed(Xform::rotation_z(30, true));
    double volumes[5]{};
    const bop::Operation ops[5] = {bop::Operation::Intersection, bop::Operation::Union, bop::Operation::Difference, bop::Operation::ReverseDifference, bop::Operation::Xor};
    for (int i = 0; i < 5; ++i) {
        bop::Report report;
        const BRep r = bop::apply(barrel, turned, ops[i], 0.0, &report);
        MINI_CHECK(report.solid && report.failure.empty() && r.is_valid());
        volumes[i] = brep_measure::volume(r, 1e-7);
    }
    MINI_CHECK(std::abs(volumes[1] - (volumes[0] + volumes[2] + volumes[3])) < 1e-4 && std::abs(volumes[4] - (volumes[2] + volumes[3])) < 1e-4);
    const Curve half = Curve::circle(Point(0, 0, 0), Vector(1, 0, 0), Vector(0, 1, 0), 10, 0, Tolerance::PI), other_half = Curve::circle(Point(0, 0, 0), Vector(1, 0, 0), Vector(0, 1, 0), 10, Tolerance::PI, 2 * Tolerance::PI);
    BRep split = brep_sweep::extrude(brep_sweep::face({half, other_half}), Vector(0, 0, 50)).transformed(Xform::rotation_z(-1e-4));
    for (BRepEdge& e : split.m_edges)
        if (Curve& line = split.m_curves_3d[e.curve_3d_index]; line.kind() == Curve::Kind::Line) {
            const Point p = line.point_at(line.domain().first);
            line = line.transformed(Xform::translation(p[0] * 2.5e-5, p[1] * 2.5e-5, 0));
            e.tolerance = split.m_vertices[e.start_vertex].tolerance = split.m_vertices[e.end_vertex].tolerance = 3e-4;
        }
    const Xform tilt = Xform::translation(0, 0, 25) * Xform::rotation_x(30, true) * Xform::translation(0, 0, -25);
    const BRep rod = BRep::create_cylinder(8, 50).transformed(tilt), whole = BRep::create_cylinder(10, 50);
    for (bop::Operation op : {bop::Operation::Intersection, bop::Operation::Union, bop::Operation::Difference, bop::Operation::ReverseDifference}) {
        bop::Report report;
        const BRep r = bop::apply(split, rod, op, 1e-7, &report), exp = bop::apply(whole, rod, op, 1e-7);
        MINI_CHECK(report.solid && report.failure.empty() && std::abs(brep_measure::volume(r, 1e-7) - brep_measure::volume(exp, 1e-7)) < 1e-2);
    }
}

MINI_TEST("BRep BOP", "ForceInterfEF Coincident BSpline Arc On Face") {
    // IntTools_EdgeFace::IsCoincident: a B-spline edge whose control polygon is circular uses the 1.5 * te + tf B-spline criterion (from its stored Curve::Kind::Nurbs representation, not a recognized circle) so a tilted B-spline arc rising above te + tf in its middle is put in the face.
    const Xform tilt = Xform::rotation_x(10, true);
    const BRep base = BRep::create_box(10, 10, 4).transformed(tilt * Xform::translation(0, 0, -2));
    const Point p0(2, 0, 0), p1(3, 0, 1), p2(1, 0, 1);
    BRep wedge = brep_sweep::revolve(brep_sweep::face({Curve::line(p0, p1), Curve::line(p1, p2), Curve::line(p2, p0)}), Point(0, 0, 0), Vector(0, 0, 1), Tolerance::PI / 3);
    for (BRepEdge& e : wedge.m_edges) {
        Curve& c = wedge.m_curves_3d[e.curve_3d_index];
        if (c.kind() == Curve::Kind::Circle && std::abs(c.point_at(c.domain().first)[2]) < 1e-9) {
            c = Curve(c.nurbs());
            e.range = {0.0, 0.0};
            wedge.m_vertices[e.start_vertex].tolerance = wedge.m_vertices[e.end_vertex].tolerance = 2e-5;
        }
    }
    const Point pivot(2 * std::cos(Tolerance::PI / 6), 2 * std::sin(Tolerance::PI / 6), 0);
    wedge.transform(tilt * Xform::translation(0, 0, 4.5e-6) * Xform::translation(pivot[0], pivot[1], 0)
        * Xform::rotation(Vector(-std::sin(Tolerance::PI / 6), std::cos(Tolerance::PI / 6), 0), -2.6e-6 * 180 / Tolerance::PI, true) * Xform::translation(-pivot[0], -pivot[1], 0));
    MINI_CHECK(wedge.is_valid());
    const bop::DS ds = bop::fill(base, wedge, 0.0);
    int top_in = 0;
    for (const bop::Face& f : ds.faces)
        if (f.operand == 0)
            top_in += static_cast<int>(f.in_blocks.size());
    MINI_CHECK(top_in == 1);
    bop::Report report;
    const BRep cut = bop::apply(base, wedge, bop::Operation::Difference, 0.0, &report);
    MINI_CHECK(report.solid && report.failure.empty() && cut.is_valid());
}

MINI_TEST("BRep BOP", "Bulb Moved Within Its Upper Rim Tolerance") {
    // A prism over a quartic bulb whose vertices and upper and vertical edges hold 0.015 while its lower curved rim is tight, moved 0.012 along x:
    // the two bulb walls cross along both silhouettes (sweeping 128/9 * 0.012 = 0.17067), where FF walks two sections that each get only the lower
    // rim crossing as a pave while the upper rim fuses into one edge. Uncut, each bulb wall lies on both sides of the other body, and every
    // operation gives no solid or one of the swept volume.
    const Point p0(0, -2, 0), p1(0, 2, 0);
    const Curve bulb(NurbsCurve::create(false, 4, {p0, Point(4, -7, 0), Point(8, 0, 0), Point(4, 7, 0), p1}));
    BRep a = brep_sweep::extrude(brep_sweep::face({bulb, Curve::line(p1, p0)}), Vector(0, 0, 2));
    for (BRepVertex& v : a.m_vertices)
        v.tolerance = 0.015;
    for (BRepEdge& e : a.m_edges)
        if (!(a.m_curves_3d[e.curve_3d_index].kind() == Curve::Kind::Nurbs && a.m_vertices[e.start_vertex].point[2] < 1.0))
            e.tolerance = 0.015;
    const double d = 0.012, whole = a.volume_exact(1e-5), swept = d * 128.0 / 9.0;
    MINI_CHECK(honest(a, d, 0, 0, bop::Operation::Intersection, whole - swept, 1e-2));
    MINI_CHECK(honest(a, d, 0, 0, bop::Operation::Union, whole + swept, 1e-2));
    MINI_CHECK(honest(a, d, 0, 0, bop::Operation::Difference, swept, 1e-2));
    MINI_CHECK(honest(a, d, 0, 0, bop::Operation::ReverseDifference, swept, 1e-2));
    MINI_CHECK(honest(a, d, 0, 0, bop::Operation::Xor, 2 * swept, 1e-2));
}

MINI_TEST("BRep BOP", "EE Vertex Reach Is The Same In Either Operand Order") {
    // The vertical edges of a box cross the top rim of a cylinder at an angle. A crossing vertex stands for its common part as far as it
    // runs along either edge (ExtendedTolerance), so its reach is the same whichever operand comes first.
    const BRep a = BRep::create_cylinder(1, 1), b = moved(BRep::create_box(3, 0.4, 0.6), -1.5, 0.6, 0.7);
    const bop::DS ab = bop::fill(a, b, 0.0), ba = bop::fill(b, a, 0.0);
    int crossings = 0;
    for (const bop::Vertex& v : ab.vertices) {
        if (v.operand >= 0 || v.sd >= 0)
            continue;
        for (const bop::Vertex& w : ba.vertices)
            if (w.operand < 0 && w.sd < 0 && v.point.distance(w.point) < 1e-9) {
                ++crossings;
                MINI_CHECK(std::abs(v.reach - w.reach) < 1e-9);
            }
    }
    MINI_CHECK(crossings == 4);
}

MINI_TEST("BRep BOP", "Fillet Dipping Under A Coplanar Floor Within Its Edge Tolerance") {
    // IntTools_BeanFaceIntersector::ComputeAroundExactIntersection: each end arc crosses the floor twice, 0.02 apart and nowhere farther off it than its tolerance. The first crossing is a vertex of its own, not one the arc's end grows to hold.
    const Point a = dipping(0).point_at(0), b(0.0099, 0, 0), c(6, 0, 0), d(6, 0, 4), e(a[0], 0, 4);
    const BRep bar = loose_arcs(brep_sweep::extrude(brep_sweep::face({dipping(0), Curve::line(b, c), Curve::line(c, d), Curve::line(d, e), Curve::line(e, a)}), Vector(0, 20, 0)));
    const BRep box = moved(BRep::create_box(30, 40, 3), 10, 10, 1.5);
    const bop::DS ds = bop::fill(bar, box, 1e-7);
    int made = 0;
    for (const bop::Edge& edge : ds.edges)
        if (edge.operand == 0 && ds.curve_of(edge).kind() == Curve::Kind::Circle)
            made += static_cast<int>(edge.paves.size()) - 2;
    MINI_CHECK(made == 2 && std::all_of(ds.vertices.begin(), ds.vertices.end(), [](const bop::Vertex& v) { return v.tolerance < 1e-4; }));
    bop::Report report;
    const BRep above = bop::apply(bar, box, bop::Operation::Difference, 1e-7, &report);
    MINI_CHECK(report.solid && report.failure.empty() && std::abs(above.volume_exact(1e-9) - 20 * (6 - a[0] + dip())) < 1e-7);
}

MINI_TEST("BRep BOP", "Wall Ending Under A Fillet Within Its Edge Tolerance") {
    // BOPTools_AlgoTools::GetFaceDir: the wall the fillet runs into is a strip no wider than the arc's tolerance where the arc dips under the floor, turned over there. It has no direction at that edge, and what it would say of the floor's pieces is not counted against their other edges.
    const auto at = [](const Point& p, double y) { return Point(p[0], y, p[2]); };
    const auto sheet = [](const std::vector<Point>& corners) {
        std::vector<Curve> sides;
        for (size_t i = 0; i < corners.size(); ++i)
            sides.push_back(Curve::line(corners[i], corners[(i + 1) % corners.size()]));
        return brep_sweep::face(sides);
    };
    const Point a = dipping(0).point_at(0), b(0.0099, 0, 0), c(6, 0, 0), d(6, 0, 4), e(a[0], 0, 4), f(-4, 0, 4), g(-4, 0, 0);
    const BRep front = brep_sweep::face({dipping(0), Curve::line(b, c), Curve::line(c, d), Curve::line(d, e), Curve::line(e, a)}), bar = brep_sweep::extrude(front, Vector(0, 10, 0));
    std::vector<BRep> sheets = {front, sheet({b, c, at(c, 20), at(g, 20), at(g, 10), at(b, 10)}), sheet({c, d, at(d, 20), at(c, 20)}), sheet({e, d, at(d, 20), at(f, 20), at(f, 10), at(e, 10)}),
        sheet({a, e, at(e, 10), at(a, 10)}), sheet({at(g, 10), at(f, 10), at(f, 20), at(g, 20)}), sheet({at(c, 20), at(d, 20), at(f, 20), at(g, 20)}),
        brep_sweep::face({dipping(10), Curve::line(at(b, 10), at(g, 10)), Curve::line(at(g, 10), at(f, 10)), Curve::line(at(f, 10), at(e, 10)), Curve::line(at(e, 10), at(a, 10))})};
    for (int k = 0; k < bar.face_count(); ++k)
        if (bar.m_surfaces[bar.m_faces[k].surface_index].kind() == Surface::Kind::Cylinder)
            sheets.push_back(brep_sew::faces(bar, {k}));
    const BRep body = loose_arcs(brep_sew::solid(sheets));
    const Xform turn = Xform::translation(1, 12, 0) * Xform::rotation_z(30, true) * Xform::translation(-1, -12, 0);
    const BRep box = moved(BRep::create_box(30, 40, 3), 0, 12, 1.5).transformed(turn);
    const double above = 10 * (6 - a[0] + dip()) + 100;
    for (const auto& [op, volume] : {std::pair(bop::Operation::Intersection, body.volume_exact(1e-9) - above), std::pair(bop::Operation::Difference, above)}) {
        bop::Report report;
        const BRep r = bop::apply(body, box, op, 1e-7, &report);
        MINI_CHECK(report.solid && report.failure.empty() && std::abs(r.volume_exact(1e-9) - volume) < 1e-7);
    }
    for (bop::Operation op : {bop::Operation::Intersection, bop::Operation::Union, bop::Operation::Difference, bop::Operation::ReverseDifference, bop::Operation::Xor}) {
        bop::Report report;
        bop::apply(body, body.transformed(turn), op, 1e-7, &report);
        MINI_CHECK(report.solid && report.failure.empty());
    }
}

MINI_TEST("BRep BOP", "Winding Classification Uses Unwelded Coarse Face Meshes") {
    const auto centered_box = [](double size) {
        BRep b = BRep::create_box(size, size, size);
        Point c(0, 0, 0);
        for (const BRepVertex& v : b.m_vertices)
            c = c + Vector(v.point[0], v.point[1], v.point[2]) * (1.0 / b.m_vertices.size());
        b.transform(Xform::translation(-c[0], -c[1], -c[2]));
        return b;
    };
    BRep outer = bop::apply(centered_box(10.0), centered_box(9.6), bop::Operation::Difference, 1e-7);
    outer = bop::apply(outer, centered_box(9.4), bop::Operation::Union, 1e-7);
    MINI_CHECK(outer.is_valid() && !outer.has_mesh());

    BRep inner = centered_box(2.0);
    for (BRepFace& f : inner.m_faces)
        f.tolerance = 0.25;

    bop::Report report;
    const BRep result = bop::apply(outer, inner, bop::Operation::Intersection, 1e-7, &report);
    const bool by_winding = std::any_of(report.log.begin(), report.log.end(), [](const std::string& l) { return l == "classified by winding number"; });
    MINI_CHECK(by_winding && report.solid && report.failure.empty());
    MINI_CHECK(!outer.has_mesh() && std::abs(brep_measure::volume(result, 1e-5) - 8.0) < 1e-3);
}

MINI_TEST("BRep BOP", "Many Span High Degree Edges Prune Off Block Queries") {
    std::vector<Point> pts;
    for (int i = 0; i < 200; ++i) {
        const double s = static_cast<double>(i) / 199.0;
        pts.push_back(Point(100.0 * s, std::sin(12.0 * s), std::cos(12.0 * s)));
    }
    BRep brep;
    const int ci = brep.add_curve_3d(Curve(NurbsCurve::create(false, 9, pts)));
    const auto [t0, t1] = brep.m_curves_3d[ci].domain();
    const int v0 = brep.add_vertex(brep.m_curves_3d[ci].point_at(t0), 1e-7);
    const int v1 = brep.add_vertex(brep.m_curves_3d[ci].point_at(t1), 1e-7);
    brep.add_edge(ci, v0, v1, 1e-7);

    bop::DS ds;
    bop::detail::Filler filler{ds};
    filler.init(brep, brep);
    std::vector<Point> mids;
    for (int i = 0; i < 200; ++i) {
        const double a = t0 + (t1 - t0) * i / 200.0;
        const double b = t0 + (t1 - t0) * (i + 1) / 200.0;
        const int va = ds.add_vertex(brep.m_curves_3d[ci].point_at(a), 1e-7);
        const int vb = ds.add_vertex(brep.m_curves_3d[ci].point_at(b), 1e-7);
        ds.blocks.push_back({0, -1, {va, a}, {vb, b}, -1, 1e-7});
        mids.push_back(brep.m_curves_3d[ci].point_at(0.5 * (a + b)));
    }

    const auto start = std::chrono::steady_clock::now();
    int hits = 0;
    for (int i = 0; i < 200; ++i) {
        for (int j = 0; j < 200; ++j) {
            hits += filler.on_block(ds.blocks[i], mids[j], 1e-4) ? 1 : 0;
        }
    }

    const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();

    MINI_CHECK(hits == 200);
    MINI_CHECK(ms < 500.0);
}

MINI_TEST("BRep BOP", "Loose Edge With Separate Shallow Crossings Keeps Common Part Reach") {
    const Curve arc = Curve::circle(Point(0, 0, 199.9), Vector(-1, 0, 0), Vector(0, 0, -1), 200.0, 0.5 * Tolerance::PI - 0.1, 0.5 * Tolerance::PI + 0.1);
    const Point a = arc.point_at(arc.domain().first), b = arc.point_at(arc.domain().second), c(b[0], 0, 4), d(a[0], 0, 4);
    BRep bar = brep_sweep::extrude(brep_sweep::face({arc, Curve::line(b, c), Curve::line(c, d), Curve::line(d, a)}), Vector(0, 20, 0)).as_nurbs(false);
    for (BRepEdge& edge : bar.m_edges) {
        Curve& curve = bar.m_curves_3d[edge.curve_3d_index];
        if (std::abs(curve.point_at(0.5 * (curve.domain().first + curve.domain().second))[2] + 0.1) < 1e-3) {
            curve.transform(Xform::translation(0, 0, 2e-4));
            edge.tolerance = 5e-4;
        }
    }
    bar.update_tolerances();
    const BRep floor = moved(BRep::create_box(60, 40, 4), 0, 10, -2);
    bop::Report report;
    const BRep cut = bop::apply(bar, floor, bop::Operation::Difference, 1e-7, &report);
    MINI_CHECK(report.solid && report.failure.empty() && cut.is_valid());
}

/// A copy of a body turned by five degrees about an upright line.
static BRep turned_at(const BRep& body, double x, double y) {

    const Xform there = Xform::translation(x, y, 0);
    const Xform back = Xform::translation(-x, -y, 0);

    return body.transformed(there * Xform::rotation_z(5, true) * back);
}

/// Whether the five results of two bodies of one volume are solids that hold what the common part and the rest of each make.
static bool results_hold(const BRep& a, const BRep& b, double common, double rest) {

    const std::array<bop::Operation, 5> operations = {
        bop::Operation::Intersection,
        bop::Operation::Union,
        bop::Operation::Difference,
        bop::Operation::ReverseDifference,
        bop::Operation::Xor
    };
    const std::array<double, 5> volumes = {
        common,
        common + 2 * rest,
        rest,
        rest,
        2 * rest
    };

    for (size_t i = 0; i < operations.size(); ++i) {
        bop::Report report;
        const BRep result = bop::apply(
            a,
            b,
            operations[i],
            1e-7,
            &report
        );

        if (!report.solid || !report.failure.empty() || std::abs(result.volume_exact(1e-9) - volumes[i]) > 1e-5)
            return false;
    }

    return true;
}

/// A plate whose flat top meets a round shoulder 0.005 before its tangent point, the shoulder's arc beginning at a parameter.
static BRep shouldered(double start) {

    const double radius = 50;
    const double off = 0.005;
    const double depth = std::sqrt(radius * radius - off * off);
    const double lean = std::atan2(off, depth);
    const Curve arc = Curve::circle(
        Point(off, 0, -depth),
        Vector(-std::sin(lean), 0, std::cos(lean)),
        Vector(std::cos(lean), 0, std::sin(lean)),
        radius,
        start,
        0.3
    );
    const Point a = arc.point_at(start);
    const Point b = arc.point_at(0.3);
    const Point c(b[0], 0, -8);
    const Point d(-10, 0, -8);
    const Point e(-10, 0, 0);
    const std::vector<Curve> outline = {
        Curve::line(e, a),
        arc,
        Curve::line(b, c),
        Curve::line(c, d),
        Curve::line(d, e)
    };

    return brep_sweep::extrude(brep_sweep::face(outline), Vector(0, 6, 0));
}

/// IntTools_CommonPrt: an arc that grazes a plane from its start on, where the start is no round number, does not cross it farther on.
MINI_TEST("BRep BOP", "Common Part Of A Grazing Arc Ends At The Arc's Own End") {

    const BRep plate = shouldered(1e-17);
    const BRep other = turned_at(plate, 6, 3);
    const bop::DS ds = bop::fill(plate, other, 1e-7);

    for (const bop::Edge& edge : ds.edges) {
        if (ds.curve_of(edge).kind() != Curve::Kind::Circle)
            continue;

        for (const bop::Pave& pave : edge.paves)
            MINI_CHECK(pave.t <= edge.t0 || pave.t >= 1e-3);
    }
}

/// UpdateExistingPaveBlocks: the piece a section cuts off the edge between top and shoulder lies on the other plate.
MINI_TEST("BRep BOP", "Edge Cut By A Section Lies In The Other Face") {

    const BRep plate = shouldered(0.0);
    const BRep other = turned_at(plate, 6, 3);

    MINI_CHECK(results_hold(plate, other, 1010.219874, 113.709518));
}

/// CorrectWires: a vertex covers the shallow crossing of its two pcurves wherever it falls along them.
MINI_TEST("BRep BOP", "Vertex Covering A Shallow Crossing Of Its Pcurves") {

    const std::vector<Point> corners = {
        Point(0, 0, 0),
        Point(4, 0, 0),
        Point(4, 4, 0),
        Point(0, 4, 0),
        Point(0, 0, 0)
    };
    const BRep square = BRep::from_polylines({Polyline(corners)});
    const int vertex = square.m_edges[0].end_vertex;
    const BRepCurveOnSurface& first = square.m_edges[0].pcurves[0];
    const BRepCurveOnSurface& second = square.m_edges[1].pcurves[0];
    const Curve2d along = square.m_curves_2d[first.curve_2d_index];
    const Curve2d beside = square.m_curves_2d[second.curve_2d_index];
    const Point at = beside.point_at(beside.domain().first);
    const Vector back = along.point_at(along.domain().first) - at;
    const Vector on = beside.point_at(beside.domain().second) - at;

    for (int i = 2; i <= 200; ++i) {
        const double bow = 2e-4 * i;
        const double t = 2 * bow / (1 + 2 * bow);
        const double crossing = t * (1 - t);
        const std::vector<Point> controls = {
            at,
            at + back * 0.5 - on * bow,
            at + on
        };
        BRep crossed = square;
        BRepCurveOnSurface& pcurve = crossed.m_edges[1].pcurves[0];
        pcurve.range = {0.0, 0.0};
        pcurve.curve_2d_index = crossed.add_curve_2d(Curve2d(NurbsCurve::create(false, 2, controls)));

        bop::cover_crossings(crossed);

        const double expected = 1.01 * 4 * crossing;

        MINI_CHECK(std::abs(crossed.m_vertices[vertex].tolerance - expected) < 1e-6);
    }
}

/// ProcessExistingPaveBlocks: turned, the crease of two equal arches and a section share both end vertices but fan apart between them.
MINI_TEST("BRep BOP", "Section Beside An Edge Of One Of Its Faces Is Not That Edge") {

    const double radius = 6;
    const double half = 0.005;
    const double crease = std::asin(half / radius);
    const double sweep = 0.9;
    const double x = half + radius * std::sin(sweep);
    const double z = -radius * std::cos(sweep);
    const Curve left = Curve::circle(
        Point(-half, 0, 0),
        Vector(0, 0, -1),
        Vector(1, 0, 0),
        radius,
        -sweep,
        crease
    );
    const Curve right = Curve::circle(
        Point(half, 0, 0),
        Vector(0, 0, -1),
        Vector(1, 0, 0),
        radius,
        -crease,
        sweep
    );
    const Point a(-x, 0, z);
    const Point b(x, 0, z);
    const Point c(x, 0, -8);
    const Point d(-x, 0, -8);
    const std::vector<Curve> outline = {
        left,
        right,
        Curve::line(b, c),
        Curve::line(c, d),
        Curve::line(d, a)
    };
    const BRep block = brep_sweep::extrude(brep_sweep::face(outline), Vector(0, 5, 0));
    const BRep other = turned_at(block, 15, 3);

    MINI_CHECK(results_hold(block, other, 91.441110, 35.009520));
}

/// PutPavesOnCurve: the rims of a round and a freeform wall pass 1.3e-6 apart at the end of the walls' section, which holds both.
MINI_TEST("BRep BOP", "Rims That Cross At The Corner Of A Section Miss None") {

    const double gap = 1.3e-6;
    const double slope = 0.08;
    const BRep round = BRep::create_cylinder(9, 4).transformed(Xform::translation(0, 0, -4) * Xform::rotation_z(90, true));
    const std::vector<Point> rim = {
        Point(9.6, -3, -3 * slope - gap),
        Point(9.3, -1, -slope - gap),
        Point(8.7, 1, slope - gap),
        Point(8.4, 3, 3 * slope - gap)
    };
    const Point far(20, 3, 3 * slope - gap);
    const Point near(20, -3, -3 * slope - gap);
    const std::vector<Curve> outline = {
        Curve(NurbsCurve::create(false, 3, rim)),
        Curve::line(rim.back(), far),
        Curve::line(far, near),
        Curve::line(near, rim.front())
    };
    const BRep block = brep_sweep::extrude(brep_sweep::face(outline), Vector(0, 0, -3));
    const bop::DS ds = bop::fill(round, block, 1e-7);

    MINI_CHECK(ds.log.empty());
}
