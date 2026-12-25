#include "bop.h"
#include "bop_builder_face.h"
#include "bop_ds.h"
#include "bop_ff.h"
#include "bop_filler_internal.h"
#include "bop_gaps.h"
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
#include <exception>
#include <numbers>
#include <optional>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

using namespace laika_cpp;
using namespace laika_cpp::mini_test;

namespace {

BRep moved(
    BRep b,
    double x,
    double y,
    double z
) {
    b.transform(Xform::translation(x, y, z));

    return b;
}

/// Whether the five results of a body and itself moved a hair hold what the move sweeps.
bool crescents(
    const BRep& a,
    double x,
    double y,
    double z,
    double swept
) {
    const BRep b = moved(
        a,
        x,
        y,
        z
    );
    const double whole = a.volume_exact(1e-5);
    const std::array<bop::Operation, 5> operations = {
        bop::Operation::Intersection,
        bop::Operation::Union,
        bop::Operation::Difference,
        bop::Operation::ReverseDifference,
        bop::Operation::Xor
    };
    const std::array<double, 5> volumes = {whole - swept, whole + swept, swept, swept, 2 * swept};
    bool right = true;

    for (int i = 0; i < 5; ++i) {
        bop::Report report;
        const BRep result = bop::apply(
            a,
            b,
            operations[i],
            0.0,
            &report
        );
        right = right && report.solid && report.failure.empty() &&
            std::abs(result.volume_exact(1e-5) - volumes[i]) < 1e-2 * swept;
    }

    return right;
}

/// The volume of a result, 0 where nothing is left.
double held_volume(const BRep& result, double tolerance) {

    if (result.face_count() == 0)
        return 0.0;

    return result.volume_exact(tolerance);
}

/// Whether the five results of a body and itself moved are valid, add up and sweep enough.
bool adds_up(
    const BRep& body,
    const Vector& by,
    const Xform& pose,
    double least
) {
    const std::array<bop::Operation, 5> operations = {
        bop::Operation::Intersection,
        bop::Operation::Union,
        bop::Operation::Difference,
        bop::Operation::ReverseDifference,
        bop::Operation::Xor
    };
    const BRep a = body.transformed(pose);
    const BRep b = body.transformed(Xform::translation(by[0], by[1], by[2])).transformed(pose);
    const double va = a.volume_exact(1e-9);
    const double vb = b.volume_exact(1e-9);
    std::array<double, 5> v{};

    for (int i = 0; i < 5; ++i) {
        bop::Report report;
        const BRep result = bop::apply(
            a,
            b,
            operations[i],
            1e-7,
            &report
        );

        if (!report.failure.empty() || !brep_check::check(result).valid())
            return false;

        if (i < 2)
            v[i] = held_volume(result, 1e-9);
        else
            v[i] = held_volume(result, 1e-5);
    }

    const double slack = 1e-7;

    return std::abs(va - v[0] - v[2]) < slack && std::abs(vb - v[0] - v[3]) < slack &&
        std::abs(v[1] - va - vb + v[0]) < slack && std::abs(v[4] - v[2] - v[3]) < slack &&
        v[2] >= least && v[3] >= least;
}

/// The poses a shifted pair is tried in.
std::array<Xform, 3> tumbled_poses() {
    return {
        Xform::identity(),
        Xform::rotation_x(25, true) * Xform::rotation_z(33, true),
        Xform::translation(40, -7, 3) * Xform::rotation_y(71, true) * Xform::rotation_x(-52, true)
    };
}

/// The moves of a length along an axis, along the other and aslant to both.
std::array<Vector, 3> hair_moves(double length) {

    const double k = length / std::sqrt(1.3125);

    return {Vector(length, 0, 0), Vector(0, 0, length), Vector(k, 0.5 * k, -0.25 * k)};
}

/// Whether an operation gives no solid or one of the right volume.
bool honest(
    const BRep& a,
    const BRep& b,
    bop::Operation operation,
    double volume,
    double slack
) {
    bop::Report report;
    const BRep result = bop::apply(
        a,
        b,
        operation,
        1e-7,
        &report
    );

    try {
        return !report.failure.empty() || std::abs(result.volume_exact(1e-3) - volume) < slack;
    } catch (const std::exception&) {
        return false;
    }
}

/// Whether an operation on a body and itself moved gives no solid or the right volume.
bool honest(
    const BRep& a,
    double x,
    double y,
    double z,
    bop::Operation operation,
    double volume,
    double slack
) {
    return honest(
        a,
        moved(
            a,
            x,
            y,
            z
        ),
        operation,
        volume,
        slack
    );
}

/// The end arc of a fillet that dips 4.9e-5 under the floor z = 0 before it ends on it.
Curve dipping(double y) {
    return Curve::circle(
        Point(0, y, 1),
        Vector(-1, 0, 0),
        Vector(0, 0, -1),
        std::hypot(1.0, 0.0099),
        0.0,
        Tolerance::HALF_PI + std::atan(0.0099)
    );
}

/// The area between the floor and the arc under it.
double dip() {
    return (1 + 0.0099 * 0.0099) * std::atan(0.0099) - 0.0099;
}

/// Bernstein control value of x^n over [-12, 12] in degree 5.
double dome_power(int n, int i) {
    const std::array<double, 6> binom = {1.0, 5.0, 10.0, 10.0, 5.0, 1.0};
    std::array<double, 6> e{1.0};

    for (int k = 0; k < 5; ++k) {
        double root = -12.0;

        if (k < i)
            root = 12.0;

        for (int m = 5; m > 0; --m)
            e[m] += e[m - 1] * root;
    }

    return e[n] / binom[n];
}

/// A drum under a dome rippled in eight sectors, with given edge and face tolerances.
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
            const double z = 22.0 - 0.02 * (x2 + y2) +
                s * (100.0 * (x3 * y1 - x1 * y3) - x5 * y1 + x1 * y5);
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

/// A body whose circular edges hold 6e-5.
BRep loose_arcs(BRep body) {
    for (size_t e = 0; e < body.m_edges.size(); ++e)
        if (body.edge_curve(static_cast<int>(e)).kind() == Curve::Kind::Circle)
            body.m_edges[e].tolerance = 6e-5;

    body.update_tolerances();

    return body;
}

/// A body whose edges and vertices hold at least a tolerance.
BRep loosened(BRep body, double tolerance) {
    for (BRepEdge& edge : body.m_edges)
        edge.tolerance = std::max(edge.tolerance, tolerance);

    for (BRepVertex& vertex : body.m_vertices)
        vertex.tolerance = std::max(vertex.tolerance, tolerance);

    return body;
}

/// Gives an edge and both its ends a tolerance.
void hold(BRep& body, BRepEdge& edge, double tolerance) {
    edge.tolerance = tolerance;
    body.m_vertices[edge.start_vertex].tolerance = tolerance;
    body.m_vertices[edge.end_vertex].tolerance = tolerance;
}

/// A tube with a radial hole, and the same with its inner mouth fitted again and held loosely.
std::array<BRep, 2> bored(double radius, double held, double seam) {
    const BRep tube = bop::apply(
        BRep::create_cylinder(3, 1),
        moved(
            BRep::create_cylinder(2, 2),
            0,
            0,
            -0.5
        ),
        bop::Operation::Difference
    );
    const BRep hole = BRep::create_cylinder(radius, 2).transformed(
        Xform::translation(0, 3.5, 0.5) * Xform::rotation_x(90, true) *
            Xform::rotation_z(seam, true)
    );
    const BRep tight = bop::apply(tube, hole, bop::Operation::Difference);
    BRep loose = tight;

    for (int e = 0; e < loose.edge_count(); ++e) {
        BRepEdge& edge = loose.m_edges[e];
        const Curve mouth = loose.m_curves_3d[edge.curve_3d_index];
        const std::pair<double, double> domain_t = loose.edge_range(e);
        const double t0 = domain_t.first;
        const double t1 = domain_t.second;
        const Point middle = mouth.point_at(0.5 * (t0 + t1));

        if (mouth.kind() != Curve::Kind::Nurbs ||
            std::abs(std::hypot(middle[0], middle[1]) - 2) > 1e-4)
            continue;

        std::vector<Point> through;

        for (int k = 0; k <= 64; ++k)
            through.push_back(mouth.point_at(t0 + (t1 - t0) * k / 64));

        const NurbsCurve fitted = NurbsCurve::create_interpolated(
            through,
            CurveNurbsKnotStyle::Uniform
        );
        edge.curve_3d_index = static_cast<int>(loose.m_curves_3d.size());
        loose.m_curves_3d.push_back(Curve(fitted));
        edge.range = {fitted.domain().first, fitted.domain().second};
        hold(loose, edge, held);
    }

    return {tight, loose};
}

/// How many of the five results of a loose tube and itself turned are not the tight tube's.
int lost_mouths(
    double radius,
    double held,
    double seam,
    double turn,
    double slack
) {
    const std::array<BRep, 2> bores = bored(radius, held, seam);
    const BRep& tight = bores[0];
    const BRep& loose = bores[1];
    const Xform turned = Xform::rotation_z(turn, true);
    int lost = 0;

    for (bop::Operation operation :
        {
            bop::Operation::Intersection,
            bop::Operation::Union,
            bop::Operation::Difference,
            bop::Operation::ReverseDifference,
            bop::Operation::Xor
        }) {
        bop::Report report;
        const BRep result = bop::apply(
            loose,
            loose.transformed(turned),
            operation,
            1e-7,
            &report
        );
        const double volume = bop::apply(
            tight,
            tight.transformed(turned),
            operation,
            1e-7
        )
            .volume_exact(1e-7);

        if (!report.solid || !report.failure.empty() ||
            std::abs(result.volume_exact(1e-7) - volume) > slack * volume)
            ++lost;
    }

    return lost;
}

/// A quarter of a ball about the origin, from -y round to x.
BRep quarter_ball(double radius) {
    const Point low(0, 0, -radius);
    const Point high(0, 0, radius);
    const Curve round = brep_sweep::arc(low, Point(0, -radius, 0), high);

    return brep_sweep::revolve(
        brep_sweep::face({round, Curve::line(high, low)}),
        Point(0, 0, 0),
        Vector(0, 0, 1),
        Tolerance::HALF_PI
    );
}

/// Whether the five results of a body and itself turned about a line 5e-8 beside z are right.
bool turned_beside(const BRep& a, double common) {
    BRep b = a;
    b.transform(
        Xform::translation(5e-8, 0, 0) * Xform::rotation(Vector(0, 0, 1), 5, true) *
            Xform::translation(-5e-8, 0, 0)
    );
    const double rest = a.volume_exact(1e-9) - common;
    const std::array<bop::Operation, 5> operations = {
        bop::Operation::Intersection,
        bop::Operation::Union,
        bop::Operation::Difference,
        bop::Operation::ReverseDifference,
        bop::Operation::Xor
    };
    const std::array<double, 5> volumes = {common, common + 2 * rest, rest, rest, 2 * rest};
    bool right = true;

    for (int i = 0; i < 5; ++i) {
        bop::Report report;
        const BRep result = bop::apply(
            a,
            b,
            operations[i],
            1e-7,
            &report
        );
        right = right && report.solid && report.failure.empty() &&
            std::abs(result.volume_exact(1e-9) - volumes[i]) < 1e-6;
    }

    return right;
}

/// The top of an arch over a line of ten, from x = 5 round to x = -5.
NurbsCurve arch_top() {
    NurbsCurve top = NurbsCurve::create(
        false,
        3,
        {Point(5, 0, 0), Point(5, 6, 0), Point(-5, 6, 0), Point(-5, 0, 0)}
    );
    top.set_domain(0, 1);

    return top;
}

/// A freeform arch over a line of ten.
BRep arch() {
    return brep_sweep::face({Curve(arch_top()), Curve::line(Point(-5, 0, 0), Point(5, 0, 0))});
}

/// A bar from z = 1 to 2 between a floor and a top of its own.
BRep bar(const NurbsCurve& top, double floor = 0.5) {
    const Point a = top.point_at_start();
    const Point b = top.point_at_end();
    const Point c(b[0], floor, 0);
    const Point d(a[0], floor, 0);

    return moved(
        brep_sweep::extrude(
            brep_sweep::face({Curve(top), Curve::line(b, c), Curve::line(c, d), Curve::line(d, a)}),
            Vector(0, 0, 1)
        ),
        0,
        0,
        1
    );
}

/// Whether four operations on a bar and the arch give the right volumes and note nothing.
bool noted_nothing(
    const BRep& bar,
    const BRep& arch,
    double outside,
    double away = 0.0
) {
    const double whole = arch.volume_exact(1e-7);
    const double inside = bar.volume_exact(1e-7) - outside;
    const std::array<std::pair<bop::Operation, double>, 4> operations = {
        {
            {bop::Operation::Union, whole + outside},
            {bop::Operation::Intersection, inside},
            {bop::Operation::Difference, outside},
            {bop::Operation::ReverseDifference, whole - inside}
        }
    };
    bool right = true;

    for (const std::pair<bop::Operation, double>& expected : operations) {
        const bop::Operation operation = expected.first;
        const double volume = expected.second;
        bop::Report report;
        const BRep result = bop::apply(
            moved(
                bar,
                away,
                0,
                0
            ),
            moved(
                arch,
                away,
                0,
                0
            ),
            operation,
            0.0,
            &report
        );
        bool met = report.failure.empty() && report.log.empty();

        if (met && volume == 0.0)
            met = result.face_count() == 0;
        else if (met) {
            const BRep back = moved(
                result,
                -away,
                0,
                0
            );
            met = report.solid && std::abs(back.volume_exact(1e-7) - volume) < 1e-5;
        }

        right = right && met;
    }

    return right;
}

/// The straight pcurve between two points.
bop::Span segment(const Point& from, const Point& to) {
    return bop::owned(NurbsCurve::create(false, 1, {from, to}));
}

/// The widest tolerance of all vertices.
double loosest(const bop::DS& ds) {
    double widest = 0.0;

    for (const bop::Vertex& v : ds.vertices)
        widest = std::max(widest, v.tolerance);

    return widest;
}

/// The widest tolerance of the vertices that no other one stands for.
double loosest_kept(const bop::DS& ds) {
    double widest = 0.0;

    for (const bop::Vertex& v : ds.vertices)
        if (v.sd < 0)
            widest = std::max(widest, v.tolerance);

    return widest;
}

/// Adds an edge whose pcurve is the line between two points of a surface's parameters.
int add_edge(
    BRep& body,
    int surface,
    const Curve& curve,
    const std::array<int, 2>& ends,
    const std::array<Point, 2>& uv
) {
    const int edge = body.add_edge(body.add_curve_3d(curve), ends[0], ends[1]);
    Curve2d on = Curve2d::line(
        uv[0][0],
        uv[0][1],
        uv[1][0],
        uv[1][1]
    );
    on.set_domain(curve.domain().first, curve.domain().second);
    body.add_pcurve(edge, surface, body.add_curve_2d(on));

    return edge;
}

/// Makes a solid of the one face a wire bounds on a surface.
void close_sheet(BRep& body, int surface, const std::vector<BRepRef>& wire) {
    const int face = body.add_face(surface, {{body.add_wire(wire), BRepOrientation::Forward}});
    const int shell = body.add_shell({{face, BRepOrientation::Forward}});
    body.add_solid({{shell, BRepOrientation::Forward}});
}

}

MINI_TEST("BRep BOP", "Offset Boxes") {
    const BRep a = BRep::create_box(2, 2, 2);
    const BRep b = moved(
        BRep::create_box(2, 2, 2),
        1,
        1,
        1
    );
    const std::array<bop::Operation, 5> operations = {
        bop::Operation::Intersection,
        bop::Operation::Union,
        bop::Operation::Difference,
        bop::Operation::ReverseDifference,
        bop::Operation::Xor
    };
    const std::array<double, 5> volumes = {1, 15, 7, 7, 14};
    const std::array<int, 5> faces = {6, 12, 9, 9, 18};

    for (int i = 0; i < 5; ++i) {
        bop::Report report;
        const BRep result = bop::apply(
            a,
            b,
            operations[i],
            0.0,
            &report
        );

        MINI_CHECK(report.solid);
        MINI_CHECK(result.face_count() == faces[i]);
        MINI_CHECK(std::abs(result.volume_exact() - volumes[i]) < 1e-9);
    }
}

MINI_TEST("BRep BOP", "Cylinder Through Box") {
    const BRep box = BRep::create_box(2, 2, 2);
    const BRep drill = moved(
        BRep::create_cylinder(0.5, 4),
        0.2,
        0,
        -2
    );
    const BRep result = bop::apply(box, drill, bop::Operation::Difference);

    MINI_CHECK(result.is_solid());
    MINI_CHECK(result.face_count() == 7);
    MINI_CHECK(std::abs(result.volume_exact() - (8 - Tolerance::TWO_PI * 0.25)) < 1e-7);
}

MINI_TEST("BRep BOP", "Same Domain Faces") {
    const BRep a = BRep::create_box(2, 2, 2);
    const BRep b = moved(
        BRep::create_box(2, 2, 2),
        1,
        0,
        0
    );
    const BRep sum = bop::apply(a, b, bop::Operation::Union);
    const BRep common = bop::apply(a, b, bop::Operation::Intersection);

    MINI_CHECK(sum.is_solid());
    MINI_CHECK(common.is_solid());
    MINI_CHECK(std::abs(sum.volume_exact() - 12) < 1e-9);
    MINI_CHECK(std::abs(common.volume_exact() - 4) < 1e-9);
    MINI_CHECK(common.face_count() == 6);
}

MINI_TEST("BRep BOP", "A Shape Given Twice Is Taken Once") {
    BRep stepped = bop::apply(
        BRep::create_cylinder(1, 1),
        moved(
            BRep::create_cylinder(0.995, 1),
            0,
            0,
            1
        ),
        bop::Operation::Union
    );

    for (BRepEdge& edge : stepped.m_edges)
        edge.tolerance = 0.01;

    for (BRepVertex& vertex : stepped.m_vertices)
        vertex.tolerance = 0.01;

    MINI_CHECK(stepped.is_solid());
    MINI_CHECK(stepped.face_count() == 5);

    for (const std::pair<bop::Operation, bool>& expected :
        {
            std::pair{bop::Operation::Union, true},
            std::pair{bop::Operation::Intersection, true},
            std::pair{bop::Operation::Difference, false},
            std::pair{bop::Operation::ReverseDifference, false},
            std::pair{bop::Operation::Xor, false}
        }) {
        const bop::Operation operation = expected.first;
        const bool kept = expected.second;
        int faces = 0;
        int edges = 0;
        int vertices = 0;

        if (kept) {
            faces = 5;
            edges = stepped.edge_count();
            vertices = stepped.vertex_count();
        }

        bop::Report report;
        const BRep result = bop::apply(
            stepped,
            BRep(stepped),
            operation,
            0.0,
            &report
        );

        MINI_CHECK(report.failure.empty());
        MINI_CHECK(report.solid == kept);
        MINI_CHECK(result.face_count() == faces);
        MINI_CHECK(result.edge_count() == edges);
        MINI_CHECK(result.vertex_count() == vertices);
    }
}

/// An edge in a face of the other solid carries that face's tolerance and its distance from it.
MINI_TEST("BRep BOP", "Edge In A Loose Face") {
    BRep a = BRep::create_box(2, 2, 2);

    for (BRepVertex& v : a.m_vertices)
        v.tolerance = 1e-5;

    for (BRepEdge& e : a.m_edges)
        e.tolerance = 1e-5;

    for (BRepFace& f : a.m_faces)
        f.tolerance = 1e-5;

    const BRep b = moved(
        BRep::create_box(2, 2, 2),
        2 + 4e-6,
        0.5,
        0.5
    );
    bop::Report report;
    const BRep result = bop::apply(
        a,
        b,
        bop::Operation::Union,
        0.0,
        &report
    );
    double widest = 0.0;

    for (const BRepEdge& e : result.m_edges)
        widest = std::max(widest, e.tolerance);

    MINI_CHECK(report.solid);
    MINI_CHECK(std::abs(widest - 1.4e-5) < 1e-7);
}

MINI_TEST("BRep BOP", "Loose Contact") {
    BRep a = BRep::create_box(2, 2, 2);
    BRep b = moved(
        BRep::create_box(2, 2, 2),
        2 + 4e-6,
        0.5,
        0.5
    );

    for (BRepVertex& v : b.m_vertices)
        v.tolerance = 1e-5;

    for (BRepEdge& e : b.m_edges)
        e.tolerance = 1e-5;

    for (BRepFace& f : b.m_faces)
        f.tolerance = 1e-5;

    bop::Report report;
    const BRep sum = bop::apply(
        a,
        b,
        bop::Operation::Union,
        0.0,
        &report
    );

    MINI_CHECK(report.solid);
    MINI_CHECK(sum.solid_count() == 1);
    MINI_CHECK(std::abs(sum.volume_exact() - 16) < 1e-4);
}

MINI_TEST("BRep BOP", "Rotated Copies") {
    for (const BRep& a :
        {
            BRep::create_cylinder(1, 2),
            BRep::create_block_with_hole(
                2,
                2,
                1,
                0.4
            )
        }) {
        const BRep b = a.transformed(Xform::rotation(Vector(0, 0, 1), 5, true));
        bop::Report first;
        bop::Report second;
        const BRep ab = bop::apply(
            a,
            b,
            bop::Operation::Difference,
            0.0,
            &first
        );
        const BRep ba = bop::apply(
            a,
            b,
            bop::Operation::ReverseDifference,
            0.0,
            &second
        );
        const BRep sum = bop::apply(a, b, bop::Operation::Union);

        MINI_CHECK(sum.is_solid());
        MINI_CHECK(ab.face_count() == 0 || (first.solid && second.solid));
        MINI_CHECK(ab.face_count() == 0 || std::abs(ab.volume_exact() - ba.volume_exact()) < 1e-6);
    }
}

MINI_TEST("BRep BOP", "Coaxial Caps") {
    const BRep a = BRep::create_box(40, 40, 20);
    const BRep b = moved(
        BRep::create_cylinder(5, 20),
        0,
        0,
        -10
    );
    bop::Report report;
    const BRep rest = bop::apply(
        a,
        b,
        bop::Operation::Xor,
        1e-7,
        &report
    );

    MINI_CHECK(report.solid);
    MINI_CHECK(report.failure.empty());
    MINI_CHECK(rest.face_count() == 7);
    MINI_CHECK(rest.edge_count() == 15);
    MINI_CHECK(rest.vertex_count() == 10);
    MINI_CHECK(std::abs(rest.volume_exact() - (32000 - 500 * Tolerance::PI)) < 1e-6);
}

/// A face round a periodic surface with no seam edge, cut by a closed section without one.
MINI_TEST("BRep BOP", "Band Without Seam") {
    bop::Region region;
    region.period = {4.0, 0.0};
    region.add_loop({Point(0, 0, 0), Point(2, 0, 0), Point(4, 0, 0)}, 0);
    region.add_loop({Point(4, 1, 0), Point(2, 1, 0), Point(0, 1, 0)}, 0);

    MINI_CHECK(region.state(Point(1, 0.5, 0)) == 1);
    MINI_CHECK(region.state(Point(5, 0.5, 0)) == 1);
    MINI_CHECK(region.state(Point(1, 2, 0)) == -1);
    MINI_CHECK(region.state(Point(3, 0, 0)) == 0);

    Point inside;

    MINI_CHECK(region.interior(inside));
    MINI_CHECK(region.state(inside) == 1);

    std::vector<bop::EdgeUse> uses{
        {0, 0, 0, segment(Point(0, 0, 0), Point(4, 0, 0)), false, false, 0.0},
        {1, 1, 1, segment(Point(4, 1, 0), Point(0, 1, 0)), false, false, 0.0},
        {2, 2, 2, segment(Point(1, 0.5, 0), Point(5, 0.5, 0)), false, true, 0.0},
        {2, 2, 2, segment(Point(5, 0.5, 0), Point(1, 0.5, 0)), true, true, 0.0}
    };
    std::vector<std::string> log;
    const std::vector<std::vector<std::vector<int>>> faces = bop::build_faces(uses, region, log);

    MINI_CHECK(log.empty());
    MINI_CHECK(faces.size() == 2);
    MINI_CHECK(faces[0].size() == 2);
    MINI_CHECK(faces[1].size() == 2);
    MINI_CHECK(uses[2].pcurve.shift[0] == 0.0);
    MINI_CHECK(uses[2].pcurve.at(1.0).distance(Point(5, 0.5, 0)) < 1e-12);
}

/// A point's state among chords that bulge is that of the shapes themselves, in any turn.
MINI_TEST("BRep BOP", "State Among Many Segments") {
    const Curve outer = Curve::circle(
        Point(0, 0, 0),
        Vector(1, 0, 0),
        Vector(0, 1, 0),
        1
    );
    const Curve hole = Curve::circle(
        Point(0.3, 0.2, 0),
        Vector(1, 0, 0),
        Vector(0, -1, 0),
        0.3
    );

    for (int n : {8, 24, 500}) {
        bop::Region region;
        region.period = {2.5, 0.0};
        region.whole = true;

        for (const Curve* c : {&outer, &hole}) {
            std::vector<xyz> loop;
            std::vector<bop::Region::Arc> arcs;

            for (int k = 0; k < n; ++k) {
                const double t0 = Tolerance::TWO_PI * (k + 0.5) / n;
                const double t1 = Tolerance::TWO_PI * (k + 1.5) / n;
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
                const double ring = 1 - std::hypot(p[0], p[1]);
                const double round = std::hypot(p[0] - 0.3, p[1] - 0.2) - 0.3;
                const double slope = p[1] + 0.5 - 1.5 * (p[0] + 0.6);
                const double corner = std::max({p[0] + 0.2, -0.5 - p[1], slope});

                if (std::min({std::abs(ring), std::abs(round), std::abs(corner)}) < 2e-3)
                    continue;

                int state;

                if (ring > 0 && round > 0 && corner > 0)
                    state = 1;
                else
                    state = -1;

                same = same && region.state(p) == state &&
                    region.state(Point(p[0] + 2.5, p[1], 0)) == state;
            }

        const double h = 0.5 * (1 - std::cos(Tolerance::PI / n));

        for (double side : {-1.0, 1.0})
            same = same && region.state(Point(0, side * (1 - h), 0)) == 1 &&
                region.state(Point(0, side * (1 + h), 0)) == -1 &&
                region.state(Point(0.3, 0.2 + side * 0.3 * (1 - h), 0)) == -1 &&
                region.state(Point(0.3, 0.2 + side * 0.3 * (1 + h), 0)) == 1;

        MINI_CHECK(same);
        MINI_CHECK(region.state(Point(1, 0, 0)) == 0);
        MINI_CHECK(region.state(Point(-0.4, -0.5, 0)) == 0);
        MINI_CHECK(region.state(Point(-0.2, -0.1, 0)) == 0);
    }
}

/// A cut given in the first turn of a thread flank belongs to the turn of its end vertices.
MINI_TEST("BRep BOP", "Face Over Two Turns") {
    bop::Region region;
    region.period = {4.0, 0.0};
    region.whole = true;
    region.add_loop({
        Point(0, 0, 0),
        Point(1, 0, 0),
        Point(6, 0, 0),
        Point(8, 0, 0),
        Point(8, 1, 0),
        Point(6, 1, 0),
        Point(1, 1, 0),
        Point(0, 1, 0)
    });
    std::vector<bop::EdgeUse> uses{
        {0, 0, 1, segment(Point(0, 0, 0), Point(1, 0, 0)), false, false, 0.0},
        {1, 1, 2, segment(Point(1, 0, 0), Point(6, 0, 0)), false, false, 0.0},
        {2, 2, 3, segment(Point(6, 0, 0), Point(8, 0, 0)), false, false, 0.0},
        {3, 3, 4, segment(Point(8, 0, 0), Point(8, 1, 0)), false, false, 0.0},
        {4, 4, 5, segment(Point(8, 1, 0), Point(6, 1, 0)), false, false, 0.0},
        {5, 5, 6, segment(Point(6, 1, 0), Point(1, 1, 0)), false, false, 0.0},
        {6, 6, 7, segment(Point(1, 1, 0), Point(0, 1, 0)), false, false, 0.0},
        {7, 7, 0, segment(Point(0, 1, 0), Point(0, 0, 0)), false, false, 0.0},
        {8, 1, 6, segment(Point(1, 0, 0), Point(1, 1, 0)), false, true, 0.0},
        {8, 6, 1, segment(Point(1, 1, 0), Point(1, 0, 0)), true, true, 0.0},
        {9, 2, 5, segment(Point(2, 0, 0), Point(2, 1, 0)), false, true, 0.0},
        {9, 5, 2, segment(Point(2, 1, 0), Point(2, 0, 0)), true, true, 0.0}
    };
    std::vector<std::string> log;
    const std::vector<std::vector<std::vector<int>>> faces = bop::build_faces(uses, region, log);

    MINI_CHECK(log.empty());
    MINI_CHECK(faces.size() == 3);
    MINI_CHECK(uses[8].pcurve.shift[0] == 0.0);
    MINI_CHECK(uses[10].pcurve.shift[0] == 4.0);
    MINI_CHECK(uses[11].pcurve.shift[0] == 4.0);
}

/// A cut that leaves a vertex back along the edge arriving there turns into the face all the same.
MINI_TEST("BRep BOP", "Cut Leaving A Vertex Along The Boundary") {
    const bop::Span cut = bop::owned(
        NurbsCurve::create(false, 2, {Point(2, 0, 0), Point(1, 0, 0), Point(1, 4, 0)})
    );
    bop::Region region;
    region.add_loop({Point(0, 0, 0), Point(4, 0, 0), Point(4, 4, 0), Point(0, 4, 0)});
    std::vector<bop::EdgeUse> uses{
        {0, 0, 1, segment(Point(0, 0, 0), Point(2, 0, 0)), false, false},
        {1, 1, 2, segment(Point(2, 0, 0), Point(4, 0, 0)), false, false},
        {2, 2, 3, segment(Point(4, 0, 0), Point(4, 4, 0)), false, false},
        {3, 3, 4, segment(Point(4, 4, 0), Point(1, 4, 0)), false, false},
        {4, 4, 5, segment(Point(1, 4, 0), Point(0, 4, 0)), false, false},
        {5, 5, 0, segment(Point(0, 4, 0), Point(0, 0, 0)), false, false},
        {6, 1, 4, cut, false, true},
        {6, 4, 1, cut.reversed(), true, true}
    };
    std::vector<std::string> log;
    const std::vector<std::vector<std::vector<int>>> faces = bop::build_faces(uses, region, log);

    MINI_CHECK(log.empty());
    MINI_CHECK(faces.size() == 2);
    MINI_CHECK(faces[0].size() == 1);
    MINI_CHECK(faces[1].size() == 1);
    MINI_CHECK(faces[0][0].size() + faces[1][0].size() == 8);
}

/// A cut that stops 0.05 of v short of a vertex, within the vertex's tolerance, ends there.
MINI_TEST("BRep BOP", "Cut Ending Within A Vertex Along The Slow Parameter") {
    const std::array<std::array<double, 2>, 2> gap{{{1e-4, 0.1}, {1e-4, 0.1}}};
    bop::Region region;
    region.add_loop({Point(0, 0, 0), Point(1, 0, 0), Point(1, 1000, 0), Point(0, 1000, 0)});
    std::vector<bop::EdgeUse> uses{
        {0, 0, 1, segment(Point(0, 0, 0), Point(0.5, 0, 0)), false, false, gap},
        {1, 1, 2, segment(Point(0.5, 0, 0), Point(1, 0, 0)), false, false, gap},
        {2, 2, 3, segment(Point(1, 0, 0), Point(1, 1000, 0)), false, false, gap},
        {3, 3, 4, segment(Point(1, 1000, 0), Point(0.5, 1000, 0)), false, false, gap},
        {4, 4, 5, segment(Point(0.5, 1000, 0), Point(0, 1000, 0)), false, false, gap},
        {5, 5, 0, segment(Point(0, 1000, 0), Point(0, 0, 0)), false, false, gap},
        {6, 1, 4, segment(Point(0.5, 0.05, 0), Point(0.5, 999.95, 0)), false, true, gap},
        {6, 4, 1, segment(Point(0.5, 999.95, 0), Point(0.5, 0.05, 0)), true, true, gap}
    };
    std::vector<std::string> log;
    const std::vector<std::vector<std::vector<int>>> faces = bop::build_faces(uses, region, log);

    MINI_CHECK(log.empty());
    MINI_CHECK(faces.size() == 2);
}

/// PerformEE: loose edges that cross at 15 degrees share a vertex, not a common part.
MINI_TEST("BRep BOP", "Loose Edges Crossing At An Angle") {
    BRep a = BRep::create_box(0.04, 0.04, 0.04);
    BRep b = BRep::create_box(0.04, 0.04, 0.04);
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
                    if (ds.blocks[e.blocks[i]].first.vertex == ds.blocks[g.blocks[j]].first.vertex)
                        ++crossings;

    MINI_CHECK(crossings == 4);
}

/// A split edge is its operand's curve with a range, and its body an operand like any other.
MINI_TEST("BRep BOP", "Shared Curves") {
    const BRep a = BRep::create_box(2, 2, 2);
    const BRep b = moved(
        BRep::create_box(2, 2, 2),
        1,
        1,
        1
    );
    const BRep cut = bop::apply(a, b, bop::Operation::Difference);

    MINI_CHECK(cut.has_ranges());
    MINI_CHECK(cut.is_valid());
    MINI_CHECK(cut.is_solid());
    MINI_CHECK(std::abs(cut.volume_exact() - 7) < 1e-9);

    bop::Report report;
    const BRep back = bop::apply(
        cut,
        b,
        bop::Operation::Union,
        0.0,
        &report
    );

    MINI_CHECK(report.solid);
    MINI_CHECK(report.failure.empty());
    MINI_CHECK(std::abs(back.volume_exact() - 15) < 1e-9);

    const BRep twice = bop::apply(
        cut,
        moved(
            BRep::create_box(2, 2, 2),
            -1,
            -1,
            -1
        ),
        bop::Operation::Difference,
        0.0,
        &report
    );

    MINI_CHECK(report.solid);
    MINI_CHECK(std::abs(twice.volume_exact() - 6) < 1e-9);
}

/// Analytic operands keep their surfaces and get sections that are lines and circles.
MINI_TEST("BRep BOP", "Analytic Result") {
    const BRep box = BRep::create_box(2, 2, 2);
    const BRep drill = moved(
        BRep::create_cylinder(0.5, 4),
        0.2,
        0,
        -2
    );
    bop::Report report;
    const BRep sum = bop::apply(
        box,
        drill,
        bop::Operation::Union,
        0.0,
        &report
    );
    bool analytic = report.solid && report.failure.empty();

    for (const Surface& s : sum.m_surfaces)
        analytic = analytic && s.kind() != Surface::Kind::Nurbs;

    for (const Curve& c : sum.m_curves_3d)
        analytic = analytic && c.kind() != Curve::Kind::Nurbs;

    for (const Curve2d& c : sum.m_curves_2d)
        analytic = analytic && c.kind() != Curve::Kind::Nurbs;

    MINI_CHECK(analytic);
    MINI_CHECK(sum.is_valid());
    MINI_CHECK(sum.as_nurbs().is_solid());
    MINI_CHECK(sum.face_count() == 10);
    MINI_CHECK(sum.edge_count() == 18);
    MINI_CHECK(sum.vertex_count() == 12);
    MINI_CHECK(std::abs(sum.volume_exact() - (8 + Tolerance::HALF_PI)) < 1e-9);
}

/// A cylinder bounded by its two circles alone is cut as the one with a seam edge.
MINI_TEST("BRep BOP", "Cylinder Without Seam") {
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

    for (const BRep& cutter :
        {
            moved(
                BRep::create_box(0.6, 0.6, 0.6),
                0.5,
                0.1,
                1
            ),
            moved(
                BRep::create_box(3, 3, 0.5),
                0.1,
                0.1,
                1
            ),
            moved(
                BRep::create_sphere(0.4),
                0.45,
                0.1,
                1
            )
        })
        for (bop::Operation operation :
            {
                bop::Operation::Intersection,
                bop::Operation::Union,
                bop::Operation::Difference,
                bop::Operation::ReverseDifference
            }) {
            bop::Report report;
            const BRep result = bop::apply(
                bare,
                cutter,
                operation,
                0.0,
                &report
            );

            MINI_CHECK(report.solid);
            MINI_CHECK(report.log.empty());
            MINI_CHECK(result.is_valid());
            MINI_CHECK(
                std::abs(
                    result.volume_exact() - bop::apply(seamed, cutter, operation).volume_exact()
                ) < 1e-9
            );
        }
}

/// A walked section crosses both faces' seams closer together than one step of the walk.
MINI_TEST("BRep BOP", "Torus Sphere") {
    const BRep torus = BRep::create_torus(1.1646083967015148, 0.27873076502000915);
    const BRep sphere =
        BRep::create_sphere(0.82153776235878473)
        .transformed(
            Xform::translation(0.10451730906497687, 0.19312218977138401, 0.16540525769814848) *
                Xform::rotation(
                    Vector(-0.66029139049351215, -0.23508306173607707, 0.71192960673943162),
                    -0.3838125541806221
                )
        );
    bop::Report report;
    const BRep common = bop::apply(
        torus,
        sphere,
        bop::Operation::Intersection,
        0.0,
        &report
    );

    MINI_CHECK(report.solid);
    MINI_CHECK(report.failure.empty());
    MINI_CHECK(common.is_valid());
    MINI_CHECK(common.face_count() == 4);
    MINI_CHECK(common.edge_count() == 6);
    MINI_CHECK(common.vertex_count() == 4);
    MINI_CHECK(std::abs(common.volume_exact() - 0.05150034080275) < 1e-7);
}

/// BRep_Tool::IsClosed: the shell of two boxes that touch along an edge runs it four times.
MINI_TEST("BRep BOP", "Boxes Sharing An Edge") {
    const BRep a = BRep::create_box(1, 1, 1);
    const BRep b = moved(
        BRep::create_box(1, 1, 1),
        1,
        1,
        0
    );
    bop::Report report;
    const BRep both = bop::apply(
        a,
        b,
        bop::Operation::Union,
        0.0,
        &report
    );

    MINI_CHECK(report.solid);
    MINI_CHECK(report.failure.empty());
    MINI_CHECK(both.is_solid());
    MINI_CHECK(both.face_count() == 12);
    MINI_CHECK(both.edge_count() == 23);
    MINI_CHECK(both.vertex_count() == 14);
    MINI_CHECK(std::abs(both.volume_exact() - 2.0) < 1e-9);
}

/// The larger ball where it holds the other, else one round both.
MINI_TEST("BRep BOP", "Fused Vertices") {
    bop::DS ds;
    const int wide = ds.add_vertex(Point(0, 0, 0), 1.0);
    const int within = ds.add_vertex(Point(0.5, 0, 0), 0.1);
    const int inside = ds.merge({wide, within});

    MINI_CHECK(ds.vertices[inside].point.distance(Point(0, 0, 0)) < 1e-12);
    MINI_CHECK(std::abs(ds.vertices[inside].tolerance - 1.0) < 1e-12);

    const int near = ds.add_vertex(Point(0, 0, 0), 0.3);
    const int far = ds.add_vertex(Point(1, 0, 0), 0.1);
    const int across = ds.merge({near, far});

    MINI_CHECK(ds.vertices[across].point.distance(Point(0.4, 0, 0)) < 1e-12);
    MINI_CHECK(std::abs(ds.vertices[across].tolerance - 0.7) < 1e-12);
}

MINI_TEST("BRep BOP", "Block Collapsed By The Merges Of A Later Edge") {
    const BRep drum = BRep::create_cylinder(1, 1);
    bop::DS ds;
    bop::detail::Filler filler{ds};
    filler.init(
        drum,
        moved(
            BRep::create_box(1, 1, 1),
            5,
            5,
            5
        )
    );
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

/// An arc passes a vertex and crosses its straight edge within the common part that holds it.
MINI_TEST("BRep BOP", "Arc Through The End Of An Edge It Touches") {
    const BRep a = bop::apply(
        moved(
            BRep::create_box(2, 2, 1),
            1,
            0,
            0.5
        ),
        BRep::create_cylinder(1, 1),
        bop::Operation::Union
    );
    const BRep b = a.transformed(
        Xform::translation(5e-8, 0, 0) * Xform::rotation_z(30, true) *
            Xform::translation(-5e-8, 0, 0)
    );
    bop::Report joined;
    bop::Report shared;
    const BRep both = bop::apply(
        a,
        b,
        bop::Operation::Union,
        0.0,
        &joined
    );
    const BRep common = bop::apply(
        a,
        b,
        bop::Operation::Intersection,
        0.0,
        &shared
    );

    MINI_CHECK(joined.solid);
    MINI_CHECK(joined.failure.empty());
    MINI_CHECK(shared.solid);
    MINI_CHECK(shared.failure.empty());
    MINI_CHECK(both.face_count() == 27);
    MINI_CHECK(common.face_count() == 17);
    MINI_CHECK(
        std::abs(both.volume_exact() + common.volume_exact() - 2.0 * a.volume_exact()) < 1e-6
    );
}

/// An edge that ends off a loose vertex widens that vertex alone.
MINI_TEST("BRep BOP", "Loose Vertex At One End") {
    BRep a = BRep::create_box(2, 2, 2);
    const Point corner = a.m_vertices[0].point;
    a.m_vertices[0].point = Point(corner[0] + 1e-4, corner[1], corner[2]);
    a.m_vertices[0].tolerance = 2e-4;
    bop::Report report;
    const BRep sum = bop::apply(
        a,
        moved(
            BRep::create_box(2, 2, 2),
            -corner[0],
            -corner[1],
            -corner[2]
        ),
        bop::Operation::Union,
        0.0,
        &report
    );
    int loose = 0;

    for (const BRepVertex& v : sum.m_vertices)
        if (v.tolerance > 1e-5)
            ++loose;

    MINI_CHECK(report.solid);
    MINI_CHECK(report.failure.empty());
    MINI_CHECK(loose == 1);
}

/// ExtendedTolerance: the corner of an operand does not extend to the end of a section beside it.
MINI_TEST("BRep BOP", "Loose Corner Beside The End Of A Section") {
    const BRep floor = moved(
        BRep::create_box(2, 2, 1),
        0,
        0,
        -0.5
    );

    for (double tilt : {10.0, 14.0}) {
        BRep box = moved(
            BRep::create_box(0.4, 0.4, 0.4),
            0.2,
            0.2,
            0.2
        );

        for (BRepEdge& e : box.m_edges) {
            const BRepVertex& v = box.m_vertices[e.start_vertex];
            const BRepVertex& w = box.m_vertices[e.end_vertex];

            if (std::max({v.point[1], v.point[2], w.point[1], w.point[2]}) < 1e-9)
                hold(box, e, 2e-4);
        }

        box.transform(
            Xform::translation(0, 0, -1e-4) * Xform::rotation_x(tilt, true) *
                Xform::rotation_z(-30, true)
        );
        bop::Report report;
        const BRep wedge = bop::apply(
            floor,
            box,
            bop::Operation::Intersection,
            0.0,
            &report
        );

        MINI_CHECK(report.solid);
        MINI_CHECK(report.failure.empty());
        MINI_CHECK(wedge.face_count() == 4);
        MINI_CHECK(wedge.edge_count() == 7);
        MINI_CHECK(wedge.vertex_count() == 5);
    }
}

/// Whether a body and itself turned 30 degrees about x give a solid of the given counts.
static bool tilted_counts(
    const BRep& a,
    bop::Operation operation,
    int faces,
    int edges,
    int vertices
) {
    bop::Report report;
    const BRep r = bop::apply(
        a,
        a.transformed(Xform::rotation_x(30, true)),
        operation,
        1e-7,
        &report
    );

    return report.solid && report.failure.empty() && r.face_count() == faces &&
        r.edge_count() == edges && r.vertex_count() == vertices;
}

/// A crossing vertex reaches for a section that stops beside it, not for one another vertex ends.
MINI_TEST("BRep BOP", "Vertex Of Crossing Edges Keeps Off What Is Held") {
    for (double below : {1.3e-3, 1.5e-3}) {
        const BRep rod = moved(
            BRep::create_cylinder(2.5, 40),
            0,
            0,
            -20
        )
            .transformed(Xform::rotation_z(-90, true));

        MINI_CHECK(tilted_counts(
            bop::apply(
                rod,
                moved(
                    BRep::create_box(20, 20, 100),
                    0,
                    10 - below,
                    0
                ),
                bop::Operation::Intersection
            ),
            bop::Operation::Intersection,
            8,
            15,
            9
        ));
    }

    BRep plate = BRep::create_box(6, 0.2, 12);
    const double off = 3.28e-4;
    const double lean = std::atan(off / 0.2);
    plate.m_surfaces[plate.m_faces[3].surface_index] = Surface::plane(
        Point(3, -0.1, -6),
        Vector(std::cos(lean), std::sin(lean), 0),
        Vector(-std::sin(lean), std::cos(lean), 0),
        {0, 0.2, 0, 12}
    );

    for (int e : {2, 5, 10}) {
        hold(plate, plate.m_edges[e], off);
    }

    MINI_CHECK(brep_check::check(plate).valid());
    MINI_CHECK(tilted_counts(
        plate,
        bop::Operation::Union,
        23,
        45,
        24
    ));
}

/// DirToAx2 takes a direction as a file gives it: (1.2e-16, -1, 0) has its X along (1, 0, 0).
MINI_TEST("BRep BOP", "Conic Origin Of A Rounded Normal") {
    Point origin;

    MINI_CHECK(
        bop::conic_origin(
            Point(0, 0, 0),
            Vector(1.224646852585e-16, -1, 0),
            2,
            Point(0, 0, 0),
            Vector(0, 0, 1),
            1.0,
            Point(0, 0, 0),
            origin
        )
    );
    MINI_CHECK(origin.distance(Point(1, 0, 0)) < 1e-12);
}

/// A refined pcurve stays on the foot points of a curve that winds over a torus.
MINI_TEST("BRep BOP", "Projected Pcurve Follows Its Curve") {
    const Surface torus = Surface::torus(
        Point(0, 0, 0),
        Vector(0, 0, 1),
        Vector(1, 0, 0),
        2.0,
        0.5
    );
    std::vector<Point> points;

    for (int i = 0; i <= 40; ++i)
        points.push_back(torus.point_at(0.2 + 0.05 * i, 1.0 + 0.8 * std::sin(0.4 * i)));

    const Curve curve(NurbsCurve::create_interpolated(points));
    const std::pair<double, double> domain_t = curve.domain();
    const double t0 = domain_t.first;
    const double t1 = domain_t.second;
    const Curve pcurve = bop::project(
        curve,
        t0,
        t1,
        torus
    );
    double worst = 0.0;

    for (int i = 0; i <= 400; ++i) {
        const double t = t0 + (t1 - t0) * i / 400;
        const Point uv = pcurve.point_at(t);
        worst = std::max(
            worst,
            torus.point_at(uv[0], uv[1]).distance(torus.closest_point(curve.point_at(t)))
        );
    }

    MINI_CHECK(worst < 1e-6);
}

/// ProcessExistingPaveBlocks: a section that comes to a seam along it cuts the seam at its end.
MINI_TEST("BRep BOP", "Section Ending Along A Seam") {
    const BRep button = bop::apply(
        moved(
            BRep::create_cylinder(2, 1),
            0,
            0,
            -0.5
        ),
        BRep::create_torus(2, 0.5),
        bop::Operation::Union
    );
    const BRep rod = BRep::create_cylinder(0.3, 2.5).transformed(
        Xform::frame_to_world(
            Point(1, 0, 0.5),
            Vector(0, 1, 0),
            Vector(0, 0, 1),
            Vector(1, 0, 0)
        )
    );
    bop::Report joined;
    bop::Report shared;
    bop::Report cut;
    const BRep both = bop::apply(
        button,
        rod,
        bop::Operation::Union,
        0.0,
        &joined
    );
    const BRep common = bop::apply(
        button,
        rod,
        bop::Operation::Intersection,
        0.0,
        &shared
    );
    const BRep rest = bop::apply(
        button,
        rod,
        bop::Operation::Difference,
        0.0,
        &cut
    );

    MINI_CHECK(joined.solid);
    MINI_CHECK(joined.failure.empty());
    MINI_CHECK(shared.solid);
    MINI_CHECK(shared.failure.empty());
    MINI_CHECK(cut.solid);
    MINI_CHECK(cut.failure.empty());
    MINI_CHECK(
        std::abs(
            both.volume_exact() + common.volume_exact() - button.volume_exact() - rod.volume_exact()
        ) < 1e-6
    );
    MINI_CHECK(
        std::abs(rest.volume_exact() + common.volume_exact() - button.volume_exact()) < 1e-6
    );
}

/// A quarter cylinder about y whose first ruling runs askew by a slack.
static BRep quarter_cylinder(double slack) {
    const Surface side = Surface::cylinder(
        Point(0, 0, 0),
        Vector(0, 1, 0),
        Vector(1, 0, 0),
        1.0,
        {0, Tolerance::HALF_PI, -2, 3}
    );
    const std::array<Point, 4> corners =
        {Point(1, -2, -slack), Point(0, -2, -1), Point(0, 3, -1), Point(1, 3, 0)};
    const std::array<Curve, 4> sides = {
        Curve::circle(
            Point(0, -2, 0),
            Vector(1, 0, 0),
            Vector(0, 0, -1),
            1.0,
            slack,
            Tolerance::HALF_PI
        ),
        Curve::line(corners[1], corners[2]),
        Curve::circle(
            Point(0, 3, 0),
            Vector(0, 0, -1),
            Vector(1, 0, 0),
            1.0,
            0,
            Tolerance::HALF_PI
        ),
        Curve::line(corners[3], corners[0])
    };
    const std::array<Point, 5> uv = {
        Point(0, -2, 0),
        Point(Tolerance::HALF_PI, -2, 0),
        Point(Tolerance::HALF_PI, 3, 0),
        Point(0, 3, 0),
        Point(slack, -2, 0)
    };
    BRep a;
    const int surface = a.add_surface(side);

    for (const Point& corner : corners)
        a.add_vertex(corner);

    std::vector<BRepRef> wire;

    for (int i = 0; i < 4; ++i) {
        const int edge = add_edge(
            a,
            surface,
            sides[i],
            {i, (i + 1) % 4},
            {uv[i], uv[i + 1]}
        );
        wire.push_back({edge, BRepOrientation::Forward});
    }

    close_sheet(a, surface, wire);

    return a;
}

/// PutStickPavesOnCurve: a section that starts 1.2e-5 beside a crossing gets its vertex.
MINI_TEST("BRep BOP", "Section Starting In A Crease") {
    const bop::DS ds = bop::fill(
        quarter_cylinder(1e-5),
        quarter_cylinder(0.0).transformed(Xform::rotation_x(30, true)),
        0.0
    );

    int sections = 0;

    for (const bop::PaveBlock& block : ds.blocks)
        if (block.curve >= 0)
            ++sections;

    MINI_CHECK(sections == 1);
}

/// A seam that touches a face makes a vertex of a short reach.
MINI_TEST("BRep BOP", "Edge Touching A Face") {
    const BRep a = BRep::create_cylinder(5, 30).transformed(
        Xform::frame_to_world(
            Point(-15, 0, 0),
            Vector(0, 1, 0),
            Vector(0, 0, 1),
            Vector(1, 0, 0)
        )
    );
    const BRep b = BRep::create_cylinder(5, 30).transformed(
        Xform::frame_to_world(
            Point(0, -15, 0),
            Vector(0, 0, 1),
            Vector(1, 0, 0),
            Vector(0, 1, 0)
        )
    );
    const bop::DS ds = bop::fill(a, b, 0.0);

    for (const bop::Vertex& v : ds.vertices) {
        MINI_CHECK(v.reach < 2e-3);
        MINI_CHECK(v.tolerance < 1e-6);
    }

    bop::Report joined;
    bop::Report shared;
    const BRep sum = bop::apply(
        a,
        b,
        bop::Operation::Union,
        0.0,
        &joined
    );
    const BRep common = bop::apply(
        a,
        b,
        bop::Operation::Intersection,
        0.0,
        &shared
    );

    MINI_CHECK(joined.solid);
    MINI_CHECK(joined.failure.empty());
    MINI_CHECK(shared.solid);
    MINI_CHECK(shared.failure.empty());
    MINI_CHECK(std::abs(common.volume_exact() - 2000.0 / 3.0) < 1e-5);
    MINI_CHECK(std::abs(sum.volume_exact() - (1500.0 * Tolerance::PI - 2000.0 / 3.0)) < 1e-5);
}

/// ProcessDE: a degenerated edge is cut at the angles a section arrives and leaves at.
MINI_TEST("BRep BOP", "Section Through A Pole") {
    const BRep a = BRep::create_sphere(5);
    const BRep b = moved(
        BRep::create_sphere(5),
        4.8,
        0,
        3.6
    );
    const bop::DS ds = bop::fill(a, b, 0.0);

    int poles = 0;

    for (const bop::Edge& edge : ds.edges)
        if (edge.degenerated && edge.blocks.size() == 3)
            ++poles;

    MINI_CHECK(poles == 2);

    bop::Report report;
    const BRep sum = bop::apply(
        a,
        b,
        bop::Operation::Union,
        0.0,
        &report
    );

    MINI_CHECK(report.solid);
    MINI_CHECK(report.failure.empty());
    MINI_CHECK(report.log.empty());
    MINI_CHECK(std::abs(sum.volume_exact() - Tolerance::PI * (1000.0 / 3.0 - 104.0 / 3.0)) < 1e-5);
}

/// A rim that passes a pole stays cut there, where the angle of its pcurve jumps.
MINI_TEST("BRep BOP", "Closed Section Through A Pole") {
    const BRep ball = BRep::create_sphere(5).transformed(Xform::rotation_y(std::atan2(3.0, 4.0)));
    const BRep drill = moved(
        BRep::create_cylinder(3, 12),
        0,
        0,
        -6
    );
    bop::Report report;
    const BRep ring = bop::apply(
        ball,
        drill,
        bop::Operation::Difference,
        0.0,
        &report
    );

    MINI_CHECK(report.solid);
    MINI_CHECK(report.failure.empty());
    MINI_CHECK(report.log.empty());
    MINI_CHECK(!ring.is_freeform());
    MINI_CHECK(std::abs(ring.volume_exact() - 256.0 * Tolerance::PI / 3.0) < 1e-5);
}

/// Two halves of a ball share a quarter whatever their degenerated edges.
MINI_TEST("BRep BOP", "Same Domain Faces With Poles") {
    const BRep ball = BRep::create_sphere(5);
    const BRep top = bop::apply(
        ball,
        moved(
            BRep::create_box(12, 12, 6),
            0,
            0,
            3
        ),
        bop::Operation::Intersection
    );
    const BRep side = bop::apply(
        ball,
        moved(
            BRep::create_box(6, 12, 12),
            3,
            0,
            0
        ),
        bop::Operation::Intersection
    );
    bop::Report report;
    const BRep sum = bop::apply(
        top,
        side,
        bop::Operation::Union,
        0.0,
        &report
    );

    MINI_CHECK(report.solid);
    MINI_CHECK(report.failure.empty());
    MINI_CHECK(std::abs(sum.volume_exact() - 125.0 * Tolerance::PI) < 1e-5);
}

/// Rims at 0.02 rad have a vertex where they cross.
MINI_TEST("BRep BOP", "Circles Crossing At A Shallow Angle") {
    const double r = 0.00075;
    const double h = 0.0015;
    const double d = 0.000015;
    const BRep a = BRep::create_cylinder(r, h);
    const BRep b = moved(
        a,
        d,
        0,
        0
    );
    const bop::DS ds = bop::fill(a, b, 0.0);
    int crossings = 0;

    for (const bop::Vertex& v : ds.vertices)
        if (v.operand < 0 && v.sd < 0) {
            MINI_CHECK(std::abs(v.point[0] - 0.5 * d) < 1e-9);
            MINI_CHECK(v.tolerance < 1e-6);

            ++crossings;
        }

    MINI_CHECK(crossings == 4);

    bop::Report report;
    const BRep common = bop::apply(
        a,
        b,
        bop::Operation::Intersection,
        0.0,
        &report
    );
    const double lens = 2 * r * r * std::acos(d / (2 * r)) - 0.5 * d * std::sqrt(4 * r * r - d * d);

    MINI_CHECK(report.solid);
    MINI_CHECK(report.failure.empty());
    MINI_CHECK(std::abs(common.volume_exact() - h * lens) < 1e-6 * h * lens);
}

/// A common part that stops short of the edge is a vertex.
MINI_TEST("BRep BOP", "Edge Crossing A Face At A Millionth") {
    const BRep box = moved(
        BRep::create_box(10, 10, 10),
        0,
        0,
        -5
    );
    const BRep above = moved(
        BRep::create_box(40, 40, 40),
        0,
        0,
        20
    )
        .transformed(Xform::rotation_x(1e-6));
    bop::Report report;
    const BRep wedge = bop::apply(
        box,
        above,
        bop::Operation::Intersection,
        0.0,
        &report
    );

    MINI_CHECK(report.solid);
    MINI_CHECK(report.failure.empty());
    MINI_CHECK(wedge.face_count() == 5);
    MINI_CHECK(wedge.edge_count() == 9);
    MINI_CHECK(wedge.vertex_count() == 6);

    for (const BRepEdge& e : wedge.m_edges)
        MINI_CHECK(e.tolerance < 1e-6);

    for (const BRepVertex& v : wedge.m_vertices) {
        MINI_CHECK(v.tolerance < 1e-6);
        MINI_CHECK((std::abs(v.point[1]) < 1e-7 || std::abs(v.point[1] + 5) < 1e-7));
        MINI_CHECK(std::abs(v.point[2]) < 6e-6);
    }
}

/// PutPavesOnCurve: the corners of a plate are no paves of a line with a wide tolerance.
MINI_TEST("BRep BOP", "Plate On A Box A Tenth Of A Microradian Off") {
    const BRep box = moved(
        BRep::create_box(2, 2, 2),
        0,
        0,
        -1
    );
    const BRep plate = moved(
        BRep::create_box(6, 6, 1),
        0,
        0,
        0.5
    )
        .transformed(Xform::rotation_y(1e-7));
    bop::Report report;
    const BRep both = bop::apply(
        box,
        plate,
        bop::Operation::Union,
        0.0,
        &report
    );

    MINI_CHECK(report.solid);
    MINI_CHECK(report.failure.empty());
    MINI_CHECK(std::abs(both.volume_exact() - 44.0) < 1e-5);

    for (const BRepVertex& v : both.m_vertices)
        MINI_CHECK(v.tolerance < 1e-5);
}

/// A ball with a round cavity about its centre.
static BRep hollow_ball(double outer, double inner) {
    const BRep ball = BRep::create_sphere(1);

    return bop::apply(
        ball.transformed(Xform::scale_xyz(outer, outer, outer)),
        ball.transformed(Xform::scale_xyz(inner, inner, inner)),
        bop::Operation::Difference
    );
}

/// Four nested shells: the second is the cavity of the first, the fourth that of the third.
MINI_TEST("BRep BOP", "Solid In The Cavity Of A Solid") {
    bop::Report report;
    const BRep both = bop::apply(
        hollow_ball(10, 8),
        hollow_ball(6, 4),
        bop::Operation::Union,
        0.0,
        &report
    );

    MINI_CHECK(report.solid);
    MINI_CHECK(report.failure.empty());
    MINI_CHECK(both.m_solids.size() == 2);
    MINI_CHECK(both.m_solids[0].shells.size() == 2);
    MINI_CHECK(both.m_solids[1].shells.size() == 2);
    MINI_CHECK(
        std::abs(both.volume_exact() - 4.0 / 3.0 * Tolerance::PI * (1000 - 512 + 216 - 64)) < 1e-4
    );
}

/// A piece of an edge with a bump is as loose as the edge was, not looser.
MINI_TEST("BRep BOP", "Operand Edge Off Its Faces Between Its Control Points") {
    BRep box = BRep::create_box(10, 10, 10);

    for (int k = 0; k < box.edge_count(); ++k) {
        BRepEdge& e = box.m_edges[k];
        const Point a = box.m_vertices[e.start_vertex].point;
        const Point b = box.m_vertices[e.end_vertex].point;

        if (a[1] != b[1] || a[2] != b[2] || a[1] >= 0 || a[2] <= 0)
            continue;

        double sign = -1.0;

        if (b[0] > a[0])
            sign = 1.0;

        const std::pair<double, double> range = box.edge_range(k);
        const std::vector<Point> points{
            a,
            Point(0.2 - 0.1 * sign, a[1], a[2]),
            Point(0.2, a[1], a[2] + 1e-3),
            Point(0.2 + 0.1 * sign, a[1], a[2]),
            b
        };
        NurbsCurve bump = NurbsCurve::create(false, 1, points);

        for (int i = 0; i < 5; ++i)
            bump.set_nurbsknot(
                i,
                range.first + (range.second - range.first) * std::abs(points[i][0] - a[0]) / 10.0
            );

        e.curve_3d_index = box.add_curve_3d(Curve(bump));
    }

    bop::Report report;
    const BRep rest = bop::apply(
        box,
        moved(
            BRep::create_box(10, 20, 20),
            7.15,
            0,
            0
        ),
        bop::Operation::Difference,
        0.0,
        &report
    );

    double widest = 0.0;

    for (const BRepEdge& e : rest.m_edges)
        widest = std::max(widest, e.tolerance);

    MINI_CHECK(widest > 9e-4);
    MINI_CHECK(report.solid);
    MINI_CHECK(report.failure.empty());
    MINI_CHECK(std::abs(rest.volume_exact() - 715) < 1e-6);
}

/// The outline of an upright square column at a height.
static Polyline level_square(double lo, double hi, double z) {
    const std::vector<Point> corners =
        {Point(lo, lo, z), Point(hi, lo, z), Point(hi, hi, z), Point(lo, hi, z), Point(lo, lo, z)};

    return Polyline(corners);
}

/// The floor of a pocket and the bottom lie one over the other, and a block crosses both.
MINI_TEST("BRep BOP", "Block Through A Wall Without Thickness") {
    std::vector<Polyline> faces =
        {level_square(0, 30, 0), level_square(10, 20, 0), level_square(0, 30, 10)};

    for (const std::pair<double, double>& wall : {std::pair{0.0, 30.0}, std::pair{10.0, 20.0}}) {
        const double lo = wall.first;
        const double hi = wall.second;

        for (const std::array<double, 4>& side :
            {
                std::array{lo, lo, hi, lo},
                std::array{hi, lo, hi, hi},
                std::array{hi, hi, lo, hi},
                std::array{lo, hi, lo, lo}
            }) {
            const double x0 = side[0];
            const double y0 = side[1];
            const double x1 = side[2];
            const double y1 = side[3];
            faces.emplace_back(
                std::vector<Point>{
                    Point(x0, y0, 0),
                    Point(x1, y1, 0),
                    Point(x1, y1, 10),
                    Point(x0, y0, 10),
                    Point(x0, y0, 0)
                }
            );
        }
    }

    const BRep tub = BRep::from_polylines(faces, {{}, {}, {level_square(10, 20, 10)}});
    const BRep block = moved(
        BRep::create_box(25, 6, 10),
        27.5,
        15,
        0
    );

    MINI_CHECK(std::abs(tub.volume_exact() - 8000) < 1e-6);

    const std::array<bop::Operation, 4> operations = {
        bop::Operation::Intersection,
        bop::Operation::Union,
        bop::Operation::Difference,
        bop::Operation::ReverseDifference
    };
    const std::array<double, 4> volumes = {300, 8000 + 1500 - 300, 8000 - 300, 1500 - 300};

    for (int i = 0; i < 4; ++i) {
        bop::Report report;
        const BRep result = bop::apply(
            tub,
            block,
            operations[i],
            0.0,
            &report
        );

        MINI_CHECK(report.solid);
        MINI_CHECK(report.failure.empty());
        MINI_CHECK(std::abs(result.volume_exact() - volumes[i]) < 1e-6);
    }
}

/// A face sampled where it touches the other body is asked again at other places.
MINI_TEST("BRep BOP", "Piece Sampled Where It Touches") {
    const BRep cube = BRep::create_box(10, 10, 10);
    const BRep ball = BRep::create_sphere(5);
    bop::Report cut;
    bop::Report joined;
    const BRep rest = bop::apply(
        cube,
        ball,
        bop::Operation::Difference,
        0.0,
        &cut
    );

    MINI_CHECK(cut.solid);
    MINI_CHECK(cut.failure.empty());
    MINI_CHECK(rest.m_solids.size() == 1);
    MINI_CHECK(rest.m_solids[0].shells.size() == 2);
    MINI_CHECK(std::abs(rest.volume_exact() - (1000 - 500.0 * Tolerance::PI / 3.0)) < 1e-5);

    const BRep sum = bop::apply(
        cube,
        moved(
            ball,
            10,
            0,
            0
        ),
        bop::Operation::Union,
        0.0,
        &joined
    );

    MINI_CHECK(joined.solid);
    MINI_CHECK(joined.failure.empty());
    MINI_CHECK(std::abs(sum.volume_exact() - (1000 + 500.0 * Tolerance::PI / 3.0)) < 1e-5);
}

/// GetApproxNormalToFaceOnEdge: two tangent pairs of faces are told apart a little off their edge.
MINI_TEST("BRep BOP", "Solids Touching Along A Tangent Edge") {
    const BRep rod = moved(
        BRep::create_cylinder(5, 20),
        0,
        0,
        -10
    );
    const BRep ball = BRep::create_sphere(5);
    bop::Report report;
    const BRep rest = bop::apply(
        rod,
        ball,
        bop::Operation::Difference,
        0.0,
        &report
    );

    MINI_CHECK(report.solid);
    MINI_CHECK(report.failure.empty());
    MINI_CHECK(rest.m_solids.size() == 2);
    MINI_CHECK(rest.m_shells.size() == 2);
    MINI_CHECK(rest.m_shells[0].faces.size() == 3);
    MINI_CHECK(rest.m_shells[1].faces.size() == 3);
    MINI_CHECK(std::abs(rest.volume_exact() - Tolerance::PI * (500 - 500.0 / 3.0)) < 1e-5);
}

/// PutClosingPaveOnCurve: each lobe of a figure of eight has the touch vertex at both its ends.
MINI_TEST("BRep BOP", "Section Crossing Itself Where The Surfaces Touch") {
    const BRep ring = BRep::create_torus(4, 1);
    const BRep ball = moved(
        BRep::create_sphere(3),
        -2,
        0,
        0
    );
    const bop::DS ds = bop::fill(ring, ball, 0.0);

    int lobes = 0;

    for (const bop::PaveBlock& block : ds.blocks)
        if (block.curve >= 0 && block.first.vertex == block.last.vertex)
            ++lobes;

    MINI_CHECK(lobes == 2);

    bop::Report shared;
    bop::Report joined;
    const double common = bop::apply(
        ring,
        ball,
        bop::Operation::Intersection,
        0.0,
        &shared
    )
        .volume_exact();
    const double sum = bop::apply(
        ring,
        ball,
        bop::Operation::Union,
        0.0,
        &joined
    )
        .volume_exact();

    MINI_CHECK(shared.solid);
    MINI_CHECK(shared.failure.empty());
    MINI_CHECK(joined.solid);
    MINI_CHECK(joined.failure.empty());
    MINI_CHECK(std::abs(common - 18.4521) < 1e-3);
    MINI_CHECK(std::abs(common + sum - ring.volume_exact() - ball.volume_exact()) < 1e-5);
}

/// The nearest approach of a rim finds a touch of fourth order.
MINI_TEST("BRep BOP", "Rim Touching A Face") {
    const BRep a = moved(
        BRep::create_cylinder(5, 10),
        0,
        0,
        -5
    );
    const BRep b = a.transformed(Xform::translation(5, 0, 0) * Xform::rotation_x(90, true));
    const bop::DS ds = bop::fill(a, b, 0.0);
    int touches = 0;

    for (const bop::Vertex& v : ds.vertices)
        if (v.operand < 0 && v.sd < 0 && std::abs(v.point[0]) < 1e-6 &&
            std::abs(std::abs(v.point[1]) - 5) < 1e-6 && std::abs(v.point[2]) < 0.12)
            ++touches;

    MINI_CHECK(touches == 2);

    bop::Report shared;
    bop::Report joined;
    const double common = bop::apply(
        a,
        b,
        bop::Operation::Intersection,
        0.0,
        &shared
    )
        .volume_exact();
    const double sum = bop::apply(
        a,
        b,
        bop::Operation::Union,
        0.0,
        &joined
    )
        .volume_exact();

    MINI_CHECK(shared.solid);
    MINI_CHECK(shared.failure.empty());
    MINI_CHECK(joined.solid);
    MINI_CHECK(joined.failure.empty());
    MINI_CHECK(std::abs(common - 290.3747) < 2e-3);
    MINI_CHECK(std::abs(common + sum - 2 * a.volume_exact()) < 1e-4);
}

/// A figure of eight walked in one piece has its touch vertex at both ends and in the middle.
MINI_TEST("BRep BOP", "Two Lobes Walked As One") {
    const BRep ring = BRep::create_torus(4, 1);
    const BRep rod = moved(
        BRep::create_cylinder(5, 10),
        0,
        0,
        -5
    )
        .transformed(Xform::translation(0, 0, 5) * Xform::rotation_x(90, true));
    bop::Report report;
    const BRep common = bop::apply(
        ring,
        rod,
        bop::Operation::Intersection,
        0.0,
        &report
    );

    MINI_CHECK(report.solid);
    MINI_CHECK(report.failure.empty());
    MINI_CHECK(common.m_solids.size() == 2);
    MINI_CHECK(std::abs(common.volume_exact() - 12.57372) < 1e-4);
}

/// PerformInternalShapes: half a seam inside the other ball's face is a slit of that face.
MINI_TEST("BRep BOP", "Coincident Balls With Different Poles") {
    const BRep a = BRep::create_sphere(5);
    const BRep b = a.transformed(Xform::rotation_y(90, true));
    bop::Report shared;
    bop::Report cut;
    const BRep common = bop::apply(
        a,
        b,
        bop::Operation::Intersection,
        0.0,
        &shared
    );
    const BRep rest = bop::apply(
        a,
        b,
        bop::Operation::Difference,
        0.0,
        &cut
    );

    MINI_CHECK(shared.solid);
    MINI_CHECK(shared.failure.empty());
    MINI_CHECK(cut.failure.empty());
    MINI_CHECK(std::abs(common.volume_exact() - 500.0 * Tolerance::PI / 3.0) < 1e-6);
    MINI_CHECK(rest.face_count() == 0);
}

/// The height of the middle of a freeform face.
static double middle_height(const BRep& body, int face) {
    const NurbsSurface& s = body.m_surfaces[body.m_faces[face].surface_index].nurbs();
    const double u = 0.5 * (s.domain(0).first + s.domain(0).second);
    const double v = 0.5 * (s.domain(1).first + s.domain(1).second);

    return s.point(u, v)[2];
}

/// Two tops that cross at 4.5e-5 give the right solid or none, never an uncut one.
MINI_TEST("BRep BOP", "Tops Crossing Where They Run Along Each Other") {
    BRep a = BRep::create_box(100, 100, 10).as_nurbs(false);
    int top = 0;

    for (int f = 1; f < a.face_count(); ++f)
        if (middle_height(a, f) > middle_height(a, top))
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

    MINI_CHECK(honest(
        a,
        b,
        bop::Operation::Intersection,
        1e5 - 0.046003863,
        1e-3
    ));
    MINI_CHECK(honest(
        a,
        b,
        bop::Operation::Union,
        1e5 + 1.29601168,
        1e-3
    ));
    MINI_CHECK(honest(
        a,
        b,
        bop::Operation::Difference,
        0.046003863,
        1e-3
    ));
    MINI_CHECK(honest(
        a,
        b,
        bop::Operation::ReverseDifference,
        1.29601168,
        1e-3
    ));
}

/// A ring with rounded outer corners, swept about z over an angle in degrees, its gap towards +x.
static BRep rounded_ring(double angle) {
    const double h = 1.5 * std::sqrt(0.5);
    const Point p0(40, 0, 10);
    const Point p1(43.5, 0, 10);
    const Point p2(45, 0, 11.5);
    const Point p3(45, 0, 12.5);
    const Point p4(43.5, 0, 14);
    const Point p5(40, 0, 14);
    const BRep ring = brep_sweep::revolve(
        brep_sweep::face({
            Curve::line(p0, p1),
            brep_sweep::arc(p1, Point(43.5 + h, 0, 11.5 - h), p2),
            Curve::line(p2, p3),
            brep_sweep::arc(p3, Point(43.5 + h, 0, 12.5 + h), p4),
            Curve::line(p4, p5),
            Curve::line(p5, p0)
        }),
        Point(0, 0, 0),
        Vector(0, 0, 1),
        angle * Tolerance::TO_RADIANS
    );

    return ring.transformed(Xform::rotation_z(0.5 * (360 - angle), true));
}

/// The volume that ring sweeps to first order, moved by d along x.
static double rounded_ring_swept(double angle, double d) {
    const double outline = 45 + 2 * (43.5 * 1.5 + Tolerance::PI * 1.5 * 1.5 / 4);

    return d *
        (2 * 40 * 4 + 2 * outline -
        2 * 40 * 4 * std::sin(0.5 * (360 - angle) * Tolerance::TO_RADIANS));
}

/// Tori that cross too flat to walk give the swept crescent or a failure.
MINI_TEST("BRep BOP", "Rounded Rings Whose Tori Cross Too Flat To Walk") {
    const BRep a = rounded_ring(340);
    BRep b = moved(
        a,
        1e-5,
        0,
        0
    );
    b.transform(Xform::rotation_y(1e-10));
    const double whole = a.volume_exact(1e-9);
    const double swept = rounded_ring_swept(340, 1e-5);

    for (const std::pair<bop::Operation, double>& expected :
        {
            std::pair{bop::Operation::Intersection, whole - swept},
            std::pair{bop::Operation::Union, whole + swept}
        }) {
        const bop::Operation operation = expected.first;
        const double volume = expected.second;
        bop::Report report;
        const BRep result = bop::apply(
            a,
            b,
            operation,
            1e-7,
            &report
        );

        MINI_CHECK(
            !report.failure.empty() || std::abs(result.volume_exact(1e-9) - volume) < 0.1 * swept
        );
    }
}

/// The closed form draws the circles in which two tori with parallel axes cross.
MINI_TEST("BRep BOP", "Rounded Rings Moved Ten Microns Across Their Axis") {
    const BRep a = rounded_ring(340);
    const BRep b = moved(
        a,
        1e-5,
        0,
        0
    );
    const double whole = a.volume_exact(1e-9);
    const double swept = rounded_ring_swept(340, 1e-5);

    for (const std::pair<bop::Operation, double>& expected :
        {
            std::pair{bop::Operation::Intersection, whole - swept},
            std::pair{bop::Operation::Union, whole + swept}
        }) {
        const bop::Operation operation = expected.first;
        const double volume = expected.second;
        bop::Report report;
        const BRep result = bop::apply(
            a,
            b,
            operation,
            1e-7,
            &report
        );

        MINI_CHECK(report.failure.empty());
        MINI_CHECK(std::abs(result.volume_exact(1e-9) - volume) < 0.01 * swept);
    }
}

/// CorrectWires: a vertex grows to hold where its pcurves cross again, not where their chords do.
MINI_TEST("BRep BOP", "Vertex Covering Where Its Pcurves Cross") {
    const std::vector<Point> corners =
        {Point(0, 0, 0), Point(4, 0, 0), Point(4, 4, 0), Point(0, 4, 0), Point(0, 0, 0)};
    BRep b = BRep::from_polylines({Polyline(corners)});
    const int v = b.m_edges[0].end_vertex;
    BRepCurveOnSurface& first = b.m_edges[0].pcurves[0];
    BRepCurveOnSurface& second = b.m_edges[1].pcurves[0];
    const Surface& s = b.m_surfaces[first.surface_index];
    const Curve2d p0 = b.m_curves_2d[first.curve_2d_index];
    const Curve2d p1 = b.m_curves_2d[second.curve_2d_index];
    const Point at = p1.point_at(p1.domain().first);
    const Point before = p0.point_at(p0.domain().first);
    const Point after = p1.point_at(p1.domain().second);
    const Vector back = before - at;
    const Vector on = after - at;

    MINI_CHECK(b.m_edges[1].start_vertex == v);
    MINI_CHECK(s.point_at(at[0], at[1]).distance(b.m_vertices[v].point) < 1e-12);

    BRep crossed = b;
    crossed.m_edges[1].pcurves[0].range = {0.0, 0.0};
    crossed.m_edges[1].pcurves[0].curve_2d_index = crossed.add_curve_2d(
        Curve2d(NurbsCurve::create(false, 2, {at, at + back * 0.5 - on * 0.25, after}))
    );
    bop::cover_crossings(crossed);
    const Point met = at + back * (2.0 / 9.0);

    MINI_CHECK(
        std::abs(
            crossed.m_vertices[v].tolerance -
                1.01 * s.point_at(met[0], met[1]).distance(b.m_vertices[v].point)
        ) < 1e-9
    );

    BRep beside = b;
    const Vector x = back / back.magnitude();
    const Vector y = on / on.magnitude();
    const double r = 0.5 * back.magnitude();
    const Point centre = at - x * r;
    beside.m_edges[0].pcurves[0].range = {0.0, 0.0};
    beside.m_edges[1].pcurves[0].range = {0.0, 0.0};
    beside.m_edges[0].pcurves[0].curve_2d_index = beside.add_curve_2d(Curve2d(
        Curve::circle(
            centre,
            x,
            y,
            r,
            -1.3,
            0.0
        )
    ));
    beside.m_edges[1].pcurves[0].curve_2d_index = beside.add_curve_2d(Curve2d(
        Curve::ellipse(
            centre,
            x,
            y * -1.0,
            r,
            0.999 * r,
            0.0,
            1.0
        )
    ));
    bop::cover_crossings(beside);

    MINI_CHECK(beside.m_vertices[v].tolerance == b.m_vertices[v].tolerance);
}

/// PutPaveOnCurve: a straight section that stops short of its vertex ends at the vertex's foot.
MINI_TEST("BRep BOP", "Section End Settled On Its Merged Vertex") {
    for (double tolerance : {1e-7, 0.06}) {
        BRep b = BRep::create_box(2, 2, 2);
        BRepEdge& e = b.m_edges[0];
        const std::pair<double, double> domain_t = b.edge_range(0);
        const double t0 = domain_t.first;
        const double t1 = domain_t.second;

        for (BRepCurveOnSurface& pc : e.pcurves) {
            const std::pair<double, double> range = b.pcurve_range(pc, false);
            const double p0 = range.first;
            const double p1 = range.second;
            pc.range = {p0, p1 - 0.05 * (p1 - p0) / (t1 - t0)};
        }

        e.range = {t0, t1 - 0.05};
        b.m_vertices[e.end_vertex].tolerance = 0.1;
        bop::settle_ends(b, {0}, tolerance);
        double end;

        if (tolerance < 0.05)
            end = t1;
        else
            end = t1 - 0.05;

        MINI_CHECK(std::abs(b.edge_range(0).second - end) < 1e-12);
        MINI_CHECK(b.edge_range(0).first == t0);
        MINI_CHECK(brep_check::deviation(b, 0) < 1e-12);
        MINI_CHECK(b.is_valid());
    }

    BRep closed = BRep::create_box(2, 2, 2);
    const std::pair<double, double> closed_range = closed.edge_range(0);
    const double c0 = closed_range.first;
    const double c1 = closed_range.second;
    BRepVertex& cv = closed.m_vertices[closed.m_edges[0].end_vertex];
    cv.point = cv.point - closed.m_curves_3d[closed.m_edges[0].curve_3d_index].x() * 0.05;
    cv.tolerance = 0.1;
    bop::settle_ends(closed, {0}, 1e-7);

    MINI_CHECK(closed.edge_range(0).first == c0);
    MINI_CHECK(closed.edge_range(0).second == c1);
}

/// Pcurves that end a tolerance apart bound the area of the loop closed between them.
MINI_TEST("BRep BOP", "Face Area Of An Open Loop") {
    const std::array<std::array<Point, 2>, 4> lines = {
        {
            {Point(0, 0, 0), Point(0.97, 0, 0)},
            {Point(1, 0.04, 0), Point(1, 1, 0)},
            {Point(0.98, 1.01, 0), Point(0, 1, 0)},
            {Point(-0.02, 0.96, 0), Point(0, 0.01, 0)}
        }
    };
    double exact = 0.0;

    for (int k = 0; k < 8; ++k) {
        const Point& p = lines[k / 2][k % 2];
        const Point& q = lines[(k + 1) / 2 % 4][(k + 1) % 2];
        exact += 0.5 * (p[0] * q[1] - q[0] * p[1]);
    }

    for (double shift : {0.0, 7.0, -300.0})
        for (int turn = 0; turn < 4; ++turn) {
            const double c = std::cos(0.5 * turn * Tolerance::PI + 0.3);
            const double n = std::sin(0.5 * turn * Tolerance::PI + 0.3);
            const Point origin(shift, 0.5 * shift, 0.0);
            const Vector x(c, n, 0.0);
            const Vector y(-n, c, 0.0);
            BRep b;
            const int plane = b.add_surface(Surface::plane(origin, Vector(0, 0, 1), x));
            std::vector<BRepRef> wire;

            for (const Point& corner :
                {Point(0, 0, 0), Point(1, 0, 0), Point(1, 1, 0), Point(0, 1, 0)})
                b.add_vertex(corner, 0.05);

            for (int k = 0; k < 4; ++k) {
                const Vector from = lines[k][0] - origin;
                const Vector to = lines[k][1] - origin;
                const int curve = b.add_curve_3d(Curve::line(lines[k][0], lines[k][1]));
                const int edge = b.add_edge(
                    curve,
                    k,
                    (k + 1) % 4,
                    1e-7
                );
                wire.push_back({edge, BRepOrientation::Forward});
                b.add_pcurve(
                    edge,
                    plane,
                    b.add_curve_2d(
                        Curve2d::line(
                            from.dot(x),
                            from.dot(y),
                            to.dot(x),
                            to.dot(y)
                        )
                    )
                );
            }

            b.add_face(plane, {{b.add_wire(wire), BRepOrientation::Forward}});

            MINI_CHECK(std::abs(brep_area::face(b, 0) - exact) < 1e-9);
        }

    MINI_CHECK(std::abs(brep_area::area(BRep::create_cylinder(1, 2)) - 6 * Tolerance::PI) < 1e-8);
}

/// AreFacesSameDomain: faces between the same edges are one within the tolerances of both.
MINI_TEST("BRep BOP", "Same Domain Faces Within Their Edges' Tolerances") {
    const BRep a = BRep::create_cylinder(1, 2);
    BRep b = BRep::create_cylinder(1 + 5e-6, 2);

    for (BRepVertex& v : b.m_vertices)
        v.tolerance = 1e-5;

    for (BRepEdge& e : b.m_edges)
        e.tolerance = 1e-5;

    for (bop::Operation operation : {bop::Operation::Union, bop::Operation::Intersection}) {
        bop::Report report;
        const BRep result = bop::apply(
            a,
            b,
            operation,
            0.0,
            &report
        );

        MINI_CHECK(report.solid);
        MINI_CHECK(report.failure.empty());
        MINI_CHECK(result.face_count() == 3);
        MINI_CHECK(std::abs(result.volume_exact() - Tolerance::TWO_PI) < 1e-4);
    }
}

/// Blocks of two rims between the same vertices are common.
MINI_TEST("BRep BOP", "Blocks Between The Same Vertices") {
    BRep a = BRep::create_cylinder(1, 2);

    for (BRepVertex& v : a.m_vertices)
        v.tolerance = 1e-5;

    for (BRepEdge& e : a.m_edges)
        e.tolerance = 1e-5;

    for (BRepFace& f : a.m_faces)
        f.tolerance = 1e-5;

    const BRep b = a.transformed(
        Xform::translation(1e-4, 0, 0) * Xform::rotation_z(5, true) *
            Xform::translation(-1e-4, 0, 0)
    );
    const bop::DS ds = bop::fill(a, b, 0.0);
    int common = 0;

    for (const bop::PaveBlock& block : ds.blocks)
        if (block.edge >= 0 && block.common >= 0 &&
            !ds.brep(ds.edges[block.edge].operand)
            .m_edges[ds.edges[block.edge].local]
            .pcurves.empty() &&
            ds.edges[block.edge].blocks.size() == 2)
            ++common;

    MINI_CHECK(common == 8);
    MINI_CHECK(ds.ef_vertices.empty());

    bop::Report report;
    const BRep both = bop::apply(
        a,
        b,
        bop::Operation::Union,
        0.0,
        &report
    );

    MINI_CHECK(report.solid);
    MINI_CHECK(report.failure.empty());
    MINI_CHECK(std::abs(both.volume_exact() - Tolerance::TWO_PI) < 1e-3);
}

/// A drum of two half faces that part along loose lines a little outside it.
static BRep halved_drum() {
    const Curve half = Curve::circle(
        Point(0, 0, 0),
        Vector(1, 0, 0),
        Vector(0, 1, 0),
        10,
        0,
        Tolerance::PI
    );
    const Curve other_half = Curve::circle(
        Point(0, 0, 0),
        Vector(1, 0, 0),
        Vector(0, 1, 0),
        10,
        Tolerance::PI,
        Tolerance::TWO_PI
    );
    const BRep upright = brep_sweep::extrude(
        brep_sweep::face({half, other_half}),
        Vector(0, 0, 50)
    );
    BRep drum = upright.transformed(Xform::rotation_z(-1e-4));

    for (BRepEdge& e : drum.m_edges) {
        Curve& line = drum.m_curves_3d[e.curve_3d_index];

        if (line.kind() != Curve::Kind::Line)
            continue;

        const Point p = line.point_at(line.domain().first);
        line = line.transformed(Xform::translation(p[0] * 2.5e-5, p[1] * 2.5e-5, 0));
        hold(drum, e, 3e-4);
    }

    return drum;
}

/// A section that ends on a loose bound of one face has a vertex there.
MINI_TEST("BRep BOP", "Ellipse Ending On The Bound Of One Face") {
    const BRep a = halved_drum();
    const Xform tilt = Xform::translation(0, 0, 25) * Xform::rotation_x(30, true) *
        Xform::translation(0, 0, -25);
    const BRep b = a.transformed(tilt);
    const BRep plain = BRep::create_cylinder(10, 50);
    const BRep turned = plain.transformed(tilt);

    const std::array<bop::Operation, 5> operations = {
        bop::Operation::Intersection,
        bop::Operation::Union,
        bop::Operation::Difference,
        bop::Operation::Difference,
        bop::Operation::Xor
    };

    for (int k = 0; k < 5; ++k) {
        BRep first = a;
        BRep second = b;
        BRep plain_first = plain;
        BRep plain_second = turned;

        if (k == 3) {
            std::swap(first, second);
            std::swap(plain_first, plain_second);
        }

        bop::Report report;
        const BRep result = bop::apply(
            first,
            second,
            operations[k],
            1e-7,
            &report
        );
        const BRep expected = bop::apply(
            plain_first,
            plain_second,
            operations[k],
            1e-7
        );

        MINI_CHECK(report.failure.empty());
        MINI_CHECK(
            std::abs(brep_measure::volume(result, 1e-7) - brep_measure::volume(expected, 1e-7)) <
                1e-3
        );
    }
}

/// A slab whose top runs into its rounded side, leaning a little off their tangent plane.
static BRep leaning_slab(double lean) {
    const double r = 51.5;
    const double span = 1.4274;
    const Point rim(0, 0, r);
    const Point far(0, 40, r - 40 * lean);
    const Point down(0, -r * std::sin(span), r * std::cos(span));
    const std::vector<Curve> outline = {
        Curve::line(far, rim),
        Curve::circle(
            Point(0, 0, 0),
            Vector(0, 0, 1),
            Vector(0, -1, 0),
            r,
            0.0,
            span
        ),
        Curve::line(down, Point(0, down[1], 0)),
        Curve::line(Point(0, down[1], 0), Point(0, 40, 0)),
        Curve::line(Point(0, 40, 0), far)
    };

    return brep_sweep::extrude(brep_sweep::face(outline), Vector(60, 0, 0));
}

/// The end of an ellipse where the two faces touch is no vertex.
MINI_TEST("BRep BOP", "Top Of A Turned Slab Touching The Rounded Side Of The Other") {
    const Xform turn = Xform::translation(30, 37, 0) * Xform::rotation_z(5, true) *
        Xform::translation(-30, -37, 0);
    const BRep a = leaning_slab(1.76e-8);
    const BRep b = a.transformed(turn);
    const BRep plain = leaning_slab(0.0);
    const BRep turned = plain.transformed(turn);
    const std::array<bop::Operation, 5> operations = {
        bop::Operation::Intersection,
        bop::Operation::Union,
        bop::Operation::Difference,
        bop::Operation::Difference,
        bop::Operation::Xor
    };

    for (int k = 0; k < 5; ++k) {
        BRep first = a;
        BRep second = b;
        BRep plain_first = plain;
        BRep plain_second = turned;

        if (k == 3) {
            std::swap(first, second);
            std::swap(plain_first, plain_second);
        }

        bop::Report report;
        const BRep result = bop::apply(
            first,
            second,
            operations[k],
            1e-7,
            &report
        );
        const BRep expected = bop::apply(
            plain_first,
            plain_second,
            operations[k],
            1e-7
        );

        MINI_CHECK(report.failure.empty());
        MINI_CHECK(result.face_count() == expected.face_count());
        MINI_CHECK(
            std::abs(brep_measure::volume(result, 1e-7) - brep_measure::volume(expected, 1e-7)) <
                1e-2
        );
    }
}

/// A seam half on a face has vertices at the rims alone.
MINI_TEST("BRep BOP", "Edge Lying On A Face Over A Part") {
    const BRep a = BRep::create_cylinder(1, 2).as_nurbs(false);
    const BRep b = a.transformed(Xform::translation(0, 0, 1) * Xform::rotation_z(30, true));
    double lo = 1e300;
    double hi = -1e300;

    for (const BRepVertex& v : a.m_vertices) {
        lo = std::min(lo, v.point[2]);
        hi = std::max(hi, v.point[2]);
    }

    const bop::DS ds = bop::fill(a, b, 0.0);

    for (const bop::Vertex& v : ds.vertices)
        MINI_CHECK(
            v.operand >= 0 || v.sd >= 0 || std::abs(v.point[2] - hi) < 1e-6 ||
                std::abs(v.point[2] - lo - 1) < 1e-6
        );

    bop::Report joined;
    bop::Report shared;
    const BRep both = bop::apply(
        a,
        b,
        bop::Operation::Union,
        0.0,
        &joined
    );
    const BRep part = bop::apply(
        a,
        b,
        bop::Operation::Intersection,
        0.0,
        &shared
    );

    MINI_CHECK(joined.solid);
    MINI_CHECK(joined.failure.empty());
    MINI_CHECK(shared.solid);
    MINI_CHECK(shared.failure.empty());
    MINI_CHECK(std::abs(both.volume_exact() - 3 * Tolerance::PI) < 1e-5);
    MINI_CHECK(std::abs(part.volume_exact() - Tolerance::PI) < 1e-5);
}

/// CheckFacePaves: a touch goes to the pave on the rim, not to a corner outside the face.
MINI_TEST("BRep BOP", "Touch Beside A Pave Outside The Face") {
    const BRep block = moved(
        BRep::create_box(20, 10, 1.0001),
        10,
        5,
        1.49995
    );
    const BRep rod = moved(
        BRep::create_cylinder(0.9999, 22),
        -1,
        9.0001,
        1.0001
    )
        .transformed(Xform::rotation_y(90, true));
    const BRep quarter = bop::apply(
        rod,
        moved(
            BRep::create_box(24, 2, 2),
            10,
            10.0001,
            2.0001
        ),
        bop::Operation::Intersection
    );
    const bop::DS ds = bop::fill(block, quarter, 0.0);

    for (const bop::Vertex& v : ds.vertices)
        MINI_CHECK(v.tolerance < 1e-6);

    bop::Report report;
    const BRep cut = bop::apply(
        block,
        quarter,
        bop::Operation::Difference,
        0.0,
        &report
    );

    MINI_CHECK(report.solid);
    MINI_CHECK(report.failure.empty());
}

/// A long run within tolerance from the rim is one touch.
MINI_TEST("BRep BOP", "Grazing Run Absorbed By Rim Pave") {
    const BRep base = moved(
        BRep::create_box(10, 10, 2),
        0,
        0,
        1
    );
    BRep wedge = moved(
        BRep::create_box(2, 10, 2),
        0,
        -2,
        3
    )
        .transformed(
            Xform::translation(0, -5, 2) * Xform::rotation_x(0.00286, true) *
                Xform::translation(0, 5, -2)
        );

    for (BRepVertex& v : wedge.m_vertices)
        v.tolerance = 1e-4;

    for (BRepEdge& e : wedge.m_edges)
        e.tolerance = 1e-4;

    const bop::DS ds = bop::fill(base, wedge, 0.0);

    for (const bop::Edge& e : ds.edges)
        MINI_CHECK(e.operand == 0 || e.blocks.size() <= 2);

    bop::Report report;
    const BRep united = bop::apply(
        base,
        wedge,
        bop::Operation::Union,
        0.0,
        &report
    );

    MINI_CHECK(report.solid);
    MINI_CHECK(report.failure.empty());
}

/// A loose seam's crossing is put on the section beside it.
MINI_TEST("BRep BOP", "Loose Seam Pave Put On Analytic Section") {
    BRep cyl = BRep::create_cylinder(5, 6);

    for (int i = 0; i < cyl.edge_count(); ++i)
        if (!cyl.m_edges[i].degenerated &&
            cyl.m_edges[i].start_vertex != cyl.m_edges[i].end_vertex) {
            const Point a = cyl.m_vertices[cyl.m_edges[i].start_vertex].point;
            const Point z = cyl.m_vertices[cyl.m_edges[i].end_vertex].point;
            const Point m(0.5 * (a[0] + z[0]) + 9e-6, 0.5 * (a[1] + z[1]), 0.5 * (a[2] + z[2]));
            cyl.m_edges[i].curve_3d_index = cyl.add_curve_3d(
                Curve(NurbsCurve::create(false, 2, {a, m, z}))
            );
            cyl.m_edges[i].range = {0.0, 0.0};
            cyl.m_edges[i].tolerance = 2.3e-6;
            cyl.m_vertices[cyl.m_edges[i].start_vertex].tolerance = 2.3e-6;
            cyl.m_vertices[cyl.m_edges[i].end_vertex].tolerance = 2.3e-6;
        }

    cyl.transform(Xform::rotation_z(30, true));
    const BRep box = moved(
        BRep::create_box(20, 20, 6),
        0,
        0,
        6
    );
    const bop::DS ds = bop::fill(cyl, box, 0.0);

    MINI_CHECK(!ds.ef_vertices.empty());
    MINI_CHECK(!ds.curves.empty());
    MINI_CHECK(!ds.curves[0].paves.empty());
    MINI_CHECK(ds.curves[0].paves[0].vertex == ds.real(std::get<2>(ds.ef_vertices[0])));
    MINI_CHECK(ds.log.empty());

    bop::Report report;
    const BRep cut = bop::apply(
        cyl,
        box,
        bop::Operation::Difference,
        0.0,
        &report
    );

    MINI_CHECK(report.solid);
    MINI_CHECK(report.failure.empty());
}

/// ToleranceFF: a section is held to at least 5e-6 where a face is swept.
MINI_TEST("BRep BOP", "Section Of A Swept Face Held To 5e-6") {
    const BRep profile = brep_sweep::face({
        Curve(NurbsCurve::create(false, 2, {Point(-1, 0, 0), Point(0, 2, 0), Point(1, 0, 0)})),
        Curve::line(Point(1, 0, 0), Point(-1, 0, 0))
    });

    for (const BRep& swept :
        {
            brep_sweep::extrude(profile, Vector(0, 0, 2)),
            brep_sweep::revolve(
                profile,
                Point(0, -1, 0),
                Vector(1, 0, 0),
                Tolerance::HALF_PI
            )
        }) {
        const BRep box = moved(
            BRep::create_box(4, 4, 1),
            0,
            0.5,
            1
        );
        const bop::DS ds = bop::fill(swept, box, 0.0);
        int sections = 0;

        for (const bop::Section& c : ds.curves) {
            const Surface::Kind k = ds.surface_of(ds.faces[c.face_a]).kind();

            if (k == Surface::Kind::Extrusion || k == Surface::Kind::Revolution) {
                ++sections;

                MINI_CHECK(c.tolerance >= 5e-6);
            }
        }

        MINI_CHECK(sections >= 2);

        bop::Report report;
        const BRep common = bop::apply(
            swept,
            box,
            bop::Operation::Intersection,
            0.0,
            &report
        );

        MINI_CHECK(report.solid);
        MINI_CHECK(report.failure.empty());
        MINI_CHECK(common.is_valid());
    }
}

/// A ball tangent to an edge from outside crosses nothing: the common part is empty.
MINI_TEST("BRep BOP", "A Ball That Touches An Edge Of A Box From Outside") {
    const BRep box = BRep::create_box(4, 4, 4);
    const BRep ball = moved(
        BRep::create_sphere(1),
        0,
        3,
        2
    );
    bop::Report report;
    const BRep common = bop::apply(
        box,
        ball,
        bop::Operation::Intersection,
        0.0,
        &report
    );

    MINI_CHECK(report.failure.empty());
    MINI_CHECK(common.face_count() == 0);
}

MINI_TEST("BRep BOP", "Grazing Section Subpiece Absorbed By Shared Edge") {
    const BRep a = moved(
        BRep::create_box(6, 6, 2),
        0,
        0,
        -1
    );
    const BRep cyl = BRep::create_cylinder(1, 3).transformed(
        Xform::translation(0, -1.5, 0.5) * Xform::rotation_x(80, true)
    );
    BRep b = bop::apply(
        cyl,
        moved(
            BRep::create_box(6, 6, 4),
            0,
            0,
            2
        ),
        bop::Operation::Intersection,
        0.0
    )
        .as_nurbs(false);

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
    const BRep sum = bop::apply(
        a,
        b,
        bop::Operation::Union,
        0.0,
        &report
    );

    MINI_CHECK(report.solid);
    MINI_CHECK(report.failure.empty());
}

MINI_TEST("BRep BOP", "Shallow Rim Crossing Near Loose Face Boundary") {
    BRep a = moved(
        BRep::create_box(0.2, 0.2, 0.2),
        0.1,
        0,
        -0.1
    );

    for (int i = 0; i < a.edge_count(); ++i) {
        const Point p = a.m_vertices[a.m_edges[i].start_vertex].point;
        const Point q = a.m_vertices[a.m_edges[i].end_vertex].point;

        if (std::abs(p[0]) < 1e-9 && std::abs(q[0]) < 1e-9 && std::abs(p[2]) < 1e-9 &&
            std::abs(q[2]) < 1e-9) {
            a.m_edges[i].tolerance = 8e-4;
            a.m_vertices[a.m_edges[i].start_vertex].tolerance = 8e-4;
            a.m_vertices[a.m_edges[i].end_vertex].tolerance = 8e-4;
        }
    }

    BRep half = bop::apply(
        BRep::create_cylinder(0.09, 0.1),
        moved(
            BRep::create_box(0.2, 0.2, 0.2),
            0,
            0.1,
            0.05
        ),
        bop::Operation::Intersection,
        0.0
    );
    half.transform(
        Xform::rotation_x(-4.5, true) * Xform::rotation_z(110, true) *
            Xform::translation(-0.09, 0, 0)
    );
    half.transform(Xform::translation(0.011, 0.02, -0.00025));

    for (bop::Operation op :
        {bop::Operation::Difference, bop::Operation::Union, bop::Operation::Xor}) {
        bop::Report report;
        const BRep r = bop::apply(
            a,
            half,
            op,
            0.0,
            &report
        );

        MINI_CHECK(report.solid);
        MINI_CHECK(report.failure.empty());
        MINI_CHECK(r.volume_exact() > 0.0);
    }
}

/// Skew loose edges cross at vertices, aligned ones form common blocks.
MINI_TEST("BRep BOP", "ComputeLineLine Skew Loose Boxes And IsCoincident") {
    const BRep a = loosened(BRep::create_box(0.16, 0.16, 0.16), 5e-4);
    const BRep b = a.transformed(Xform::translation(0.0, 0.0, 2e-4) * Xform::rotation_z(1.5, true));
    std::array<double, 5> vols{};
    const std::array<bop::Operation, 5> ops = {
        bop::Operation::Intersection,
        bop::Operation::Union,
        bop::Operation::Difference,
        bop::Operation::ReverseDifference,
        bop::Operation::Xor
    };

    for (int i = 0; i < 5; ++i) {
        bop::Report report;
        const BRep r = bop::apply(
            a,
            b,
            ops[i],
            0.0,
            &report
        );

        MINI_CHECK(report.solid);
        MINI_CHECK(report.failure.empty());

        vols[i] = r.volume_exact();
    }

    const double va = 0.16 * 0.16 * 0.16;

    MINI_CHECK(std::abs((vols[0] + vols[2]) - va) < 1e-5);
    MINI_CHECK(std::abs(vols[1] - (2 * va - vols[0])) < 1e-5);
    MINI_CHECK(std::abs(vols[4] - (vols[2] + vols[3])) < 1e-5);

    const BRep c1 = moved(
        BRep::create_box(4, 4, 4),
        0,
        0,
        0
    );
    const BRep c2 = moved(
        BRep::create_box(2, 4, 2),
        0,
        0,
        1
    );
    const bop::DS ds = bop::fill(c1, c2, 0.0);

    MINI_CHECK(!ds.commons.empty());

    int in_total = 0;

    for (const bop::Face& f : ds.faces)
        in_total += static_cast<int>(f.in_blocks.size());

    MINI_CHECK(in_total > 0);
}

/// A crown touching a box stays whole, and a cavity in a NURBS ball stays an inner shell.
MINI_TEST("BRep BOP", "Tangent Slit Across Crown And Nurbs Void Shell") {
    const BRep vault = BRep::create_cylinder(15, 24)
        .transformed(
            Xform::translation(0, 0, -12) * Xform::rotation_y(90, true) *
                Xform::translation(0, 0, 1)
        )
        .as_nurbs(false);
    const BRep base = bop::apply(
        vault,
        moved(
            BRep::create_box(24, 24, 20),
            0,
            0,
            10
        ),
        bop::Operation::Intersection
    );
    bop::Report rep_tan;
    const BRep untouched = bop::apply(
        base,
        moved(
            BRep::create_box(48, 48, 24),
            0,
            0,
            28
        ),
        bop::Operation::Difference,
        0.0,
        &rep_tan
    );

    MINI_CHECK(rep_tan.solid);
    MINI_CHECK(rep_tan.failure.empty());
    MINI_CHECK(std::abs(untouched.volume_exact() - base.volume_exact()) < 1e-4);

    const BRep outer_nurbs = BRep::create_sphere(10).as_nurbs(false);
    const BRep inner_box = BRep::create_box(8, 8, 8);
    bop::Report rep_void;
    const BRep hollow = bop::apply(
        outer_nurbs,
        inner_box,
        bop::Operation::Difference,
        0.0,
        &rep_void
    );

    MINI_CHECK(rep_void.solid);
    MINI_CHECK(rep_void.failure.empty());
    MINI_CHECK(hollow.solid_count() == 1);
    MINI_CHECK(hollow.shell_count() == 2);
}

/// A box cut by crossed bars, and crossed cylinders cut through their saddle.
MINI_TEST("BRep BOP", "PostTreatFF Crossing Sections And TreatVerticesEE") {
    const BRep bar_x = BRep::create_box(14, 3, 4).transformed(
        Xform::rotation_z(25, true) * Xform::translation(0, 0, 2)
    );
    const BRep bar_y = BRep::create_box(3, 14, 4).transformed(
        Xform::rotation_z(-25, true) * Xform::translation(0, 0, 2)
    );
    const BRep cross_bars = bop::apply(bar_x, bar_y, bop::Operation::Union);
    const BRep base = moved(
        BRep::create_box(20, 20, 6),
        0,
        0,
        -2
    );
    bop::Report rep;
    const BRep cut = bop::apply(
        base,
        cross_bars,
        bop::Operation::Difference,
        0.0,
        &rep
    );

    MINI_CHECK(rep.solid);
    MINI_CHECK(rep.failure.empty());
    MINI_CHECK(cut.is_solid());

    const BRep cyl_a = BRep::create_cylinder(4, 16).transformed(Xform::translation(0, 0, -8));
    const BRep cyl_b = BRep::create_cylinder(3, 16).transformed(
        Xform::translation(0, 0, -8) * Xform::rotation_y(90, true)
    );
    const BRep tee = bop::apply(cyl_a, cyl_b, bop::Operation::Union);
    bop::Report rep_tee;
    const BRep sliced = bop::apply(
        tee,
        BRep::create_box(10, 10, 10).transformed(Xform::rotation_z(30, true)),
        bop::Operation::Intersection,
        0.0,
        &rep_tee
    );

    MINI_CHECK(rep_tee.solid);
    MINI_CHECK(rep_tee.failure.empty());
    MINI_CHECK(sliced.is_solid());
}

/// A line in and out of a cylinder 0.03 apart makes a vertex at each crossing.
MINI_TEST("BRep BOP", "Edge Crossing A Cylinder Twice At A Shallow Angle") {
    const double d = 0.9999;
    const double half = std::acos(d);
    const BRep a = BRep::create_cylinder(1, 4);
    const BRep b = moved(
        BRep::create_box(1, 6, 1),
        -d - 0.5,
        0,
        2
    );
    bop::Report report;
    const BRep common = bop::apply(
        a,
        b,
        bop::Operation::Intersection,
        0.0,
        &report
    );

    MINI_CHECK(report.failure.empty());
    MINI_CHECK(report.solid);
    MINI_CHECK(common.face_count() == 4);
    MINI_CHECK(std::abs(common.volume_exact() - (half - d * std::sin(half))) < 1e-9);
}

/// Every root of a line with a cylinder is a vertex, whatever the angle.
MINI_TEST("BRep BOP", "Corner Edge Dipping Into A Cylinder") {
    const BRep a = BRep::create_cylinder(1, 4);
    const BRep b = BRep::create_box(2, 2, 12).transformed(
        Xform::translation(-0.9998 - std::sqrt(2.0), 0, 2) * Xform::rotation_x(11.3, true) *
            Xform::rotation_z(45, true)
    );
    bop::Report report;
    const BRep common = bop::apply(
        a,
        b,
        bop::Operation::Intersection,
        0.0,
        &report
    );

    MINI_CHECK(report.failure.empty());
    MINI_CHECK(report.solid);
    MINI_CHECK(common.face_count() == 3);
    MINI_CHECK(common.vertex_count() == 2);

    bop::Report cut_report;
    const BRep cut = bop::apply(
        a,
        b,
        bop::Operation::Difference,
        0.0,
        &cut_report
    );

    MINI_CHECK(cut_report.failure.empty());
    MINI_CHECK(cut_report.solid);
    MINI_CHECK(cut.face_count() == 5);
}

/// PerformEF: a common part ends at the pave where the edge leaves the face.
MINI_TEST("BRep BOP", "Run On A Face Ending At A Pave") {
    const BRep a = BRep::create_box(4, 4, 2).as_nurbs(false);

    for (const std::pair<double, double>& entry :
        {std::pair{2.0, 0.3}, std::pair{1.7, 1.9}, std::pair{2.3, -0.7}}) {
        const double x = entry.first;
        const double y = entry.second;
        const BRep b = moved(
            BRep::create_cylinder(1.5, 2),
            x,
            y,
            -1
        )
            .as_nurbs(false);
        const bop::DS ds = bop::fill(a, b, 0.0);
        int made = 0;

        for (const bop::Vertex& v : ds.vertices)
            if (v.operand < 0 && v.sd < 0)
                ++made;

        MINI_CHECK(made == 4);

        for (bop::Operation operation :
            {
                bop::Operation::Intersection,
                bop::Operation::Union,
                bop::Operation::Difference,
                bop::Operation::ReverseDifference
            }) {
            bop::Report report;
            const BRep result = bop::apply(
                a,
                b,
                operation,
                0.0,
                &report
            );

            MINI_CHECK(report.failure.empty());
            MINI_CHECK(report.solid);
        }
    }
}

/// AreFacesSameDomain: a point is looked for on the other face in every turn of its surface.
MINI_TEST("BRep BOP", "Same Domain Strip Between Two Seams In Another Turn") {
    for (int k = 0; k < 4; ++k) {
        BRep a = BRep::create_cylinder(1, 2);
        int counts = 4;
        double degrees = 5;

        if (k % 2) {
            a = BRep::create_torus(3, 1);
            counts = 2;
        }

        if (k >= 2)
            degrees = -5;

        const double turn = 100.0 * Tolerance::TO_RADIANS;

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

        const BRep b = a.transformed(Xform::rotation_z(degrees, true));

        for (bop::Operation operation : {bop::Operation::Intersection, bop::Operation::Union}) {
            bop::Report report;
            const BRep result = bop::apply(
                a,
                b,
                operation,
                0.0,
                &report
            );

            MINI_CHECK(report.failure.empty());
            MINI_CHECK(report.solid);
            MINI_CHECK(result.face_count() == counts);
            MINI_CHECK(result.vertex_count() == counts);
        }
    }
}

/// A hole lies in the turn of its outer loop.
MINI_TEST("BRep BOP", "Hole A Turn Away From Its Face") {
    const BRep tube = bop::apply(
        BRep::create_cylinder(2, 4),
        BRep::create_cylinder(1.5, 4),
        bop::Operation::Difference
    );
    BRep bore = BRep::create_cylinder(0.5, 4);
    bore.transform(Xform::rotation(Vector(1, 0, 0), -90, true));
    const BRep bored = bop::apply(
        tube,
        moved(
            bore,
            0,
            0,
            2
        ),
        bop::Operation::Difference
    );

    for (double turn : {0.0, -Tolerance::TWO_PI, Tolerance::TWO_PI}) {
        BRep a = bored;

        for (const BRepFace& f : a.m_faces)
            for (size_t w = 1; w < f.wires.size(); ++w)
                for (const BRepRef& use : a.wire_edges(f.wires[w]))
                    for (const BRepCurveOnSurface& pc : a.m_edges[use.index].pcurves)
                        if (pc.surface_index == f.surface_index &&
                            a.m_surfaces[f.surface_index].kind() == Surface::Kind::Cylinder)
                            a.m_curves_2d[pc.curve_2d_index].transform(
                                Xform::translation(turn, 0, 0)
                            );

        const BRep b = a.transformed(Xform::rotation_z(10, true));

        for (const std::tuple<bop::Operation, int, int, int, double>& expected :
            {
                std::tuple{bop::Operation::Intersection, 9, 21, 14, 21.4439607},
                std::tuple{bop::Operation::Union, 13, 27, 16, 21.7444815},
                std::tuple{bop::Operation::Difference, 4, 6, 4, 0.150260378}
            }) {
            const bop::Operation op = std::get<0>(expected);
            const int faces = std::get<1>(expected);
            const int edges = std::get<2>(expected);
            const int vertices = std::get<3>(expected);
            const double volume = std::get<4>(expected);
            bop::Report report;
            const BRep result = bop::apply(
                a,
                b,
                op,
                0.0,
                &report
            );

            MINI_CHECK(report.solid);
            MINI_CHECK(report.failure.empty());
            MINI_CHECK(result.face_count() == faces);
            MINI_CHECK(result.edge_count() == edges);
            MINI_CHECK(result.vertex_count() == vertices);
            MINI_CHECK(report.solid);
            MINI_CHECK(std::abs(result.volume_exact() - volume) < 1e-6);
        }
    }
}

/// Whether a body has a vertex at a point.
static bool has_near(const BRep& b, const Point& p) {
    for (const BRepVertex& v : b.m_vertices)
        if (v.point.distance(p) < 1e-5)
            return true;

    return false;
}

/// A sphere touches a plane in a vertex, one 1e-8 off it in none.
MINI_TEST("BRep BOP", "Tangent Sphere Internal Vertices") {
    const BRep box = BRep::create_box(12, 12, 12);
    const BRep sph = moved(
        BRep::create_sphere(3),
        -3,
        -3,
        3
    );
    bop::Report rep_u;
    bop::Report rep_i;
    bop::Report rep_d;
    const BRep u = bop::apply(
        box,
        sph,
        bop::Operation::Union,
        0.0,
        &rep_u
    );
    const BRep inter = bop::apply(
        box,
        sph,
        bop::Operation::Intersection,
        0.0,
        &rep_i
    );
    const BRep diff = bop::apply(
        box,
        sph,
        bop::Operation::Difference,
        0.0,
        &rep_d
    );

    MINI_CHECK(rep_u.solid);
    MINI_CHECK(rep_u.failure.empty());
    MINI_CHECK(u.face_count() == 6);
    MINI_CHECK(u.edge_count() == 12);
    MINI_CHECK(u.vertex_count() == 11);
    MINI_CHECK(rep_i.solid);
    MINI_CHECK(rep_i.failure.empty());
    MINI_CHECK(inter.face_count() == 1);
    MINI_CHECK(inter.edge_count() == 3);
    MINI_CHECK(inter.vertex_count() == 4);
    MINI_CHECK(rep_d.solid);
    MINI_CHECK(rep_d.failure.empty());
    MINI_CHECK(diff.face_count() == 7);
    MINI_CHECK(diff.edge_count() == 15);
    MINI_CHECK(diff.vertex_count() == 12);

    for (const BRep* r : {&u, &diff}) {
        MINI_CHECK(has_near(*r, Point(-6, -3, 3)));
        MINI_CHECK(has_near(*r, Point(-3, -6, 3)));
        MINI_CHECK(has_near(*r, Point(-3, -3, 6)));
    }

    MINI_CHECK(has_near(inter, Point(-6, -3, 3)));
    MINI_CHECK(has_near(inter, Point(-3, -6, 3)));

    const BRep apart = moved(
        BRep::create_sphere(0.15),
        -0.3,
        -0.4 - 1e-8,
        -0.3
    );
    const BRep slab = moved(
        BRep::create_box(1.0, 0.5, 1.0),
        0.0,
        0.0,
        0.0
    );
    bop::Report rep_apart;
    const BRep cut_apart = bop::apply(
        apart,
        slab,
        bop::Operation::Difference,
        1e-7,
        &rep_apart
    );

    MINI_CHECK(rep_apart.solid);
    MINI_CHECK(rep_apart.failure.empty());
    MINI_CHECK(cut_apart.face_count() == 1);
    MINI_CHECK(cut_apart.edge_count() == 3);
    MINI_CHECK(cut_apart.vertex_count() == 2);
}

MINI_TEST("BRep BOP", "Internal Wire Edge Skipped By Area Check And Mesher") {
    BRep box = BRep::create_box(10, 10, 10);
    const double area_before = brep_area::face(box, 0, 1e-7);
    const int surf = box.m_faces[0].surface_index;
    const Surface& s = box.m_surfaces[surf];
    const std::pair<double, double> domain_u = s.closest_parameters(s.point_at(0.25, 0.25));
    const double u0 = domain_u.first;
    const double v0 = domain_u.second;
    const std::pair<double, double> closest = s.closest_parameters(s.point_at(0.75, 0.75));
    const double u1 = closest.first;
    const double v1 = closest.second;
    const int va = box.add_vertex(s.point_at(u0, v0), 1e-7);
    const int vb = box.add_vertex(s.point_at(u1, v1), 1e-7);
    const int c3 = box.add_curve_3d(
        Curve(NurbsCurve::create(false, 1, {s.point_at(u0, v0), s.point_at(u1, v1)}))
    );
    const int c2 = box.add_curve_2d(
        Curve2d(NurbsCurve::create(false, 1, {Point(u0, v0, 0), Point(u1, v1, 0)}))
    );
    const int edge = box.add_edge(
        c3,
        va,
        vb,
        1e-7
    );
    box.add_pcurve(
        edge,
        surf,
        c2,
        -1
    );
    const int slit = box.add_wire({{edge, BRepOrientation::Internal}});
    box.m_faces[0].wires.push_back({slit, BRepOrientation::Forward});

    MINI_CHECK(brep_check::check(box).valid());
    MINI_CHECK(std::abs(brep_area::face(box, 0, 1e-7) - area_before) < 1e-9);
    MINI_CHECK(box.face_meshes().size() == 6);
}

/// How many edges run inside the faces of a body.
static int internal_uses(const BRep& b) {
    int count = 0;

    for (const BRepFace& f : b.m_faces)
        for (const BRepRef& w : f.wires)
            for (const BRepRef& e : b.wire_edges(w))
                if (e.orientation == BRepOrientation::Internal)
                    ++count;

    return count;
}

MINI_TEST("BRep BOP", "MakeInternalWires Emits Slit Edge On Cut Face") {
    const BRep box = BRep::create_box(10, 10, 10);
    const BRep prism = BRep::create_box(4, 4, 4).transformed(
        Xform::translation(0, 0, 5.0 - 2.0 * std::sqrt(2.0)) * Xform::rotation_x(45, true)
    );
    bop::Report rep_u;
    bop::Report rep_d;
    const BRep u = bop::apply(
        box,
        prism,
        bop::Operation::Union,
        0.0,
        &rep_u
    );
    const BRep d = bop::apply(
        box,
        prism,
        bop::Operation::Difference,
        0.0,
        &rep_d
    );

    MINI_CHECK(rep_u.solid);
    MINI_CHECK(rep_u.failure.empty());
    MINI_CHECK(u.face_count() == 6);
    MINI_CHECK(u.edge_count() == 13);
    MINI_CHECK(u.vertex_count() == 10);
    MINI_CHECK(internal_uses(u) == 1);
    MINI_CHECK(rep_d.solid);
    MINI_CHECK(rep_d.failure.empty());
    MINI_CHECK(d.face_count() == 12);
    MINI_CHECK(d.edge_count() == 24);
    MINI_CHECK(d.vertex_count() == 16);
    MINI_CHECK(internal_uses(d) == 1);

    double total_area = 0.0;

    for (int fi = 0; fi < u.face_count(); ++fi)
        total_area += brep_area::face(u, fi, 1e-7);

    MINI_CHECK(std::abs(total_area - 600.0) < 1e-5);
    MINI_CHECK(std::abs(u.volume_exact() - 1000.0) < 1e-5);
    MINI_CHECK(std::abs(d.volume_exact() - 936.0) < 1e-5);
    MINI_CHECK(u.face_meshes().size() == 6);
}

MINI_TEST("BRep BOP", "Notched Cylinder Cut Above Its Seam") {
    BRep notched = bop::apply(
        BRep::create_cylinder(3.0, 10.0),
        moved(
            BRep::create_box(6.0, 8.0, 6.0),
            2.0,
            0.0,
            8.0
        ),
        bop::Operation::Difference
    );

    for (BRepEdge& e : notched.m_edges)
        if (!e.degenerated && notched.m_curves_3d[e.curve_3d_index].kind() == Curve::Kind::Line) {
            e.curve_3d_index = notched.add_curve_3d(
                Curve::line(
                    notched.m_vertices[e.start_vertex].point,
                    notched.m_vertices[e.end_vertex].point
                )
            );
            e.range = {0.0, 0.0};
        }

    const BRep cutter = BRep::create_box(8.0, 8.0, 2.0)
        .transformed(
            Xform::translation(0.0, 0.0, 7.5) * Xform::rotation_y(5, true)
        );
    bop::Report report;
    const BRep slice = bop::apply(
        notched,
        cutter,
        bop::Operation::Intersection,
        0.0,
        &report
    );

    MINI_CHECK(report.solid);
    MINI_CHECK(report.failure.empty());
    MINI_CHECK(slice.is_valid());
    MINI_CHECK(slice.face_count() == 4);
    MINI_CHECK(slice.edge_count() == 6);
    MINI_CHECK(slice.vertex_count() == 4);
}

MINI_TEST("BRep BOP", "Trimmed Quadric Quartic Without Singular Origin") {
    const BRep cyl = moved(
        BRep::create_cylinder(85.0, 45.0),
        0.0,
        70.5,
        2.5
    );
    const BRep sph = moved(
        BRep::create_sphere(9.0),
        -21.0,
        -9.0,
        11.0
    );
    bop::Report report;
    const BRep lens = bop::apply(
        cyl,
        sph,
        bop::Operation::Intersection,
        0.0,
        &report
    );

    MINI_CHECK(report.solid);
    MINI_CHECK(report.failure.empty());
    MINI_CHECK(lens.is_valid());
    MINI_CHECK(lens.face_count() == 3);
    MINI_CHECK(lens.edge_count() == 6);
    MINI_CHECK(lens.vertex_count() == 4);
}

/// IsExistingPaveBlock: two pieces of a section along a closed edge are that edge, uncut.
MINI_TEST("BRep BOP", "Closed Section In Two Pieces Along A Closed Edge") {
    const BRep a = BRep::create_torus(3, 1);

    for (double tilt : {20.0, 25.0, 30.0}) {
        const BRep half = bop::apply(
            a,
            BRep::create_box(10, 10, 4).transformed(
                Xform::rotation_y(tilt, true) * Xform::translation(0, 0, 2)
            ),
            bop::Operation::Intersection
        );
        const BRep b = half.transformed(Xform::rotation_z(5, true));
        const std::array<std::array<int, 3>, 3> counts = {{{5, 7, 4}, {4, 8, 4}, {3, 3, 2}}};
        int k = 0;

        for (bop::Operation operation :
            {bop::Operation::Intersection, bop::Operation::Union, bop::Operation::Difference}) {
            bop::Report report;
            const BRep result = bop::apply(
                a,
                b,
                operation,
                0.0,
                &report
            );

            MINI_CHECK(report.failure.empty());
            MINI_CHECK(report.solid);
            MINI_CHECK(result.face_count() == counts[k][0]);
            MINI_CHECK(result.edge_count() == counts[k][1]);
            MINI_CHECK(result.vertex_count() == counts[k][2]);

            ++k;
        }
    }
}

/// ProcessExistingPaveBlocks: a section along a whole rim is that rim and does not cut it.
MINI_TEST("BRep BOP", "Rim On A Sphere") {
    const BRep ball = BRep::create_sphere(std::sqrt(2.0));
    const Xform place = Xform::translation(-1, 0, 0) * Xform::rotation_y(-90, true) *
        Xform::rotation_z(20, true);
    const std::array<BRep, 2> bodies = {
        BRep::create_cone(1, 2).transformed(place),
        BRep::create_cylinder(1, 2).transformed(place)
    };
    const std::array<std::array<std::array<int, 3>, 4>, 2> counts = {
        {
            {{{2, 1, 1}, {2, 6, 4}, {2, 3, 2}, {2, 4, 3}}},
            {{{2, 1, 1}, {3, 6, 4}, {3, 3, 2}, {2, 4, 3}}}
        }
    };
    const std::array<bop::Operation, 4> operations = {
        bop::Operation::Intersection,
        bop::Operation::Union,
        bop::Operation::Difference,
        bop::Operation::ReverseDifference
    };

    for (int body = 0; body < 2; ++body)
        for (int i = 0; i < 4; ++i) {
            bop::Report report;
            const BRep result = bop::apply(
                bodies[body],
                ball,
                operations[i],
                0.0,
                &report
            );

            MINI_CHECK(report.solid);
            MINI_CHECK(report.failure.empty());
            MINI_CHECK(result.face_count() == counts[body][i][0]);
            MINI_CHECK(result.edge_count() == counts[body][i][1]);
            MINI_CHECK(result.vertex_count() == counts[body][i][2]);
        }
}

MINI_TEST("BRep BOP", "Periodic B-Spline Extrusion And Cylinder") {
    const BRep section = brep_sweep::face({Curve(
        NurbsCurve::create(
            true,
            3,
            {
                Point(3.5, -8, 0),
                Point(4.5, -8, -1.5),
                Point(8, -8, -1.5),
                Point(12, -8, -1),
                Point(12, -8, 1),
                Point(8, -8, 1.5),
                Point(4.5, -8, 1.5)
            }
        )
    )});
    const BRep prism = brep_sweep::extrude(section, Vector(0, 16, 0));
    const BRep cyl = BRep::create_cylinder(5.5, 18).transformed(Xform::translation(0, 0, -9));
    bop::Report r0;
    bop::Report r1;
    bop::Report rd;
    bop::Report ru;
    const BRep i0 = bop::apply(
        prism,
        cyl,
        bop::Operation::Intersection,
        0.0,
        &r0
    );
    const BRep i1 = bop::apply(
        cyl,
        prism,
        bop::Operation::Intersection,
        0.0,
        &r1
    );
    const BRep d0 = bop::apply(
        prism,
        cyl,
        bop::Operation::Difference,
        0.0,
        &rd
    );
    const BRep u0 = bop::apply(
        prism,
        cyl,
        bop::Operation::Union,
        0.0,
        &ru
    );

    MINI_CHECK(r0.solid);
    MINI_CHECK(r0.failure.empty());
    MINI_CHECK(r0.log.empty());
    MINI_CHECK(r1.solid);
    MINI_CHECK(r1.failure.empty());
    MINI_CHECK(r1.log.empty());
    MINI_CHECK(rd.solid);
    MINI_CHECK(rd.failure.empty());
    MINI_CHECK(rd.log.empty());
    MINI_CHECK(ru.solid);
    MINI_CHECK(ru.failure.empty());
    MINI_CHECK(ru.log.empty());
    MINI_CHECK(i0.face_count() == 4);
    MINI_CHECK(i1.face_count() == 4);
    MINI_CHECK(std::abs(i0.volume_exact() - i1.volume_exact()) < 1e-9);
    MINI_CHECK(std::abs(i0.volume_exact() + d0.volume_exact() - prism.volume_exact()) < 1e-7);
}

MINI_TEST("BRep BOP", "Tilted Cones Planar Ellipse Without Duplicate Spline") {
    const BRep raw = BRep::create_cone(26, 105).transformed(Xform::translation(0, 0, 15));
    const BRep clip = moved(
        BRep::create_box(80, 80, 64),
        0,
        0,
        48
    );
    const BRep frustum = bop::apply(raw, clip, bop::Operation::Intersection);
    const BRep tilted = frustum.transformed(
        Xform::translation(0, 0, 40) * Xform::rotation_x(30, true) * Xform::translation(0, 0, -40)
    );
    int cone_a = -1;
    int cone_b = -1;

    for (int i = 0; i < frustum.face_count(); ++i)
        if (frustum.m_surfaces[frustum.m_faces[i].surface_index].kind() == Surface::Kind::Cone)
            cone_a = i;

    for (int i = 0; i < tilted.face_count(); ++i)
        if (tilted.m_surfaces[tilted.m_faces[i].surface_index].kind() == Surface::Kind::Cone)
            cone_b = i;

    MINI_CHECK(cone_a >= 0);
    MINI_CHECK(cone_b >= 0);

    const bop_ff::Result ff = bop_ff::intersect(
        frustum,
        cone_a,
        tilted,
        cone_b,
        1e-7
    );

    MINI_CHECK(!ff.curves.empty());
    MINI_CHECK(ff.curves.size() <= 10);

    bop::Report ri;
    bop::Report rd;
    bop::Report rr;
    const BRep common = bop::apply(
        frustum,
        tilted,
        bop::Operation::Intersection,
        1e-7,
        &ri
    );
    const BRep diff_a = bop::apply(
        frustum,
        tilted,
        bop::Operation::Difference,
        1e-7,
        &rd
    );
    const BRep diff_b = bop::apply(
        tilted,
        frustum,
        bop::Operation::ReverseDifference,
        1e-7,
        &rr
    );

    MINI_CHECK(ri.solid);
    MINI_CHECK(ri.failure.empty());
    MINI_CHECK(rd.solid);
    MINI_CHECK(rd.failure.empty());
    MINI_CHECK(rr.solid);
    MINI_CHECK(rr.failure.empty());
    MINI_CHECK(
        std::abs(common.volume_exact() + diff_a.volume_exact() - frustum.volume_exact()) < 1e-4
    );
    MINI_CHECK(std::abs(diff_a.volume_exact() - diff_b.volume_exact()) < 1e-4);
}

/// A section leaves the shared corner of two quarter tori along a tangent valley.
MINI_TEST("BRep BOP", "Tangential Nurbs Torus Boundary Corner") {
    const BRep tor = BRep::create_torus(1.0, 0.22);
    const BRep a = bop::apply(
        tor,
        moved(
            BRep::create_box(2, 2, 1),
            -1,
            1,
            0.2
        ),
        bop::Operation::Intersection
    )
        .as_nurbs(false);
    const BRep b0 = bop::apply(
        tor,
        moved(
            BRep::create_box(2, 2, 1),
            -1,
            -1,
            0.2
        ),
        bop::Operation::Intersection
    )
        .as_nurbs(false);
    const double v0 = 1.1;
    const Point p0(-(1.0 + 0.22 * std::cos(v0)), 0.0, 0.22 * std::sin(v0));
    const Vector n0(-std::cos(v0), 0.0, std::sin(v0));
    const BRep b = b0.transformed(
        Xform::translation(p0[0], p0[1], p0[2]) * Xform::rotation(n0, 1.5, true) *
            Xform::translation(-p0[0], -p0[1], -p0[2])
    );
    bop::Report ru;
    bop::Report ri;
    bop::Report rd;
    const BRep u = bop::apply(
        a,
        b,
        bop::Operation::Union,
        0.0,
        &ru
    );
    const BRep it = bop::apply(
        a,
        b,
        bop::Operation::Intersection,
        0.0,
        &ri
    );
    const BRep d = bop::apply(
        a,
        b,
        bop::Operation::Difference,
        0.0,
        &rd
    );

    MINI_CHECK(ru.solid);
    MINI_CHECK(ru.failure.empty());
    MINI_CHECK(brep_check::check(u).valid());
    MINI_CHECK(ri.solid);
    MINI_CHECK(ri.failure.empty());
    MINI_CHECK(brep_check::check(it).valid());
    MINI_CHECK(rd.solid);
    MINI_CHECK(rd.failure.empty());
    MINI_CHECK(brep_check::check(d).valid());

    const double va = a.volume_exact();
    const double vb = b.volume_exact();
    const double vu = u.volume_exact();
    const double vi = it.volume_exact();
    const double vd = d.volume_exact();

    MINI_CHECK(vi > 1e-4);
    MINI_CHECK(std::abs(va + vb - (vu + vi)) < 1e-9);
    MINI_CHECK(std::abs(va - vd - vi) < 1e-9);
}

MINI_TEST("BRep BOP", "Inscribed Grazing Solid Subtracted Leaves Empty Solid") {
    const BRep a = BRep::create_box(10, 10, 10).as_nurbs(false);
    const Curve top(
        NurbsCurve::create(
            false,
            3,
            {
                Point(-2, -2, 5.0 - 1e-13),
                Point(-0.7, -2, 5.0),
                Point(0.7, -2, 5.0),
                Point(2, -2, 5.0 - 1e-13)
            }
        )
    );
    const BRep profile = brep_sweep::face({
        top,
        Curve::line(Point(2, -2, 5.0 - 1e-13), Point(2, -2, -2)),
        Curve::line(Point(2, -2, -2), Point(-2, -2, -2)),
        Curve::line(Point(-2, -2, -2), Point(-2, -2, 5.0 - 1e-13)),
    });
    const BRep b = brep_sweep::extrude(profile, Vector(0, 4, 0)).as_nurbs(false);
    bop::Report rep_empty;
    bop::Report rep_cut;
    const BRep empty = bop::apply(
        b,
        a,
        bop::Operation::Difference,
        0.0,
        &rep_empty
    );
    const BRep cut = bop::apply(
        a,
        b,
        bop::Operation::Difference,
        0.0,
        &rep_cut
    );

    MINI_CHECK(rep_empty.failure.empty());
    MINI_CHECK(empty.face_count() == 0);
    MINI_CHECK(rep_cut.solid);
    MINI_CHECK(rep_cut.failure.empty());
    MINI_CHECK(std::abs(cut.volume_exact() + b.volume_exact() - a.volume_exact()) < 1e-6);
}

/// IsPointInFace: a rim has a vertex within both tolerances, none within the fuzzy value alone.
MINI_TEST("BRep BOP", "Rim Touching A Tilted Face") {
    BRep drum = BRep::create_cylinder(1, 1);
    drum.transform(Xform::rotation_z(1));

    for (double gap : {1e-7, 2.5e-7}) {
        const BRep box = BRep::create_box(1, 4, 4).transformed(
            Xform::translation(1, 0, 1) * Xform::rotation_y(-0.2) *
                Xform::translation(0.5 + gap, 0.1, 0.3)
        );
        bop::Report ru;
        bop::Report rd;
        const BRep sum = bop::apply(
            drum,
            box,
            bop::Operation::Union,
            1e-7,
            &ru
        );
        const BRep rest = bop::apply(
            drum,
            box,
            bop::Operation::Difference,
            1e-7,
            &rd
        );
        int touch = 0;

        if (gap < 2e-7)
            touch = 1;

        MINI_CHECK(ru.solid);
        MINI_CHECK(sum.face_count() == 9);
        MINI_CHECK(sum.edge_count() == 15 + touch);
        MINI_CHECK(sum.vertex_count() == 10 + touch);
        MINI_CHECK(rd.solid);
        MINI_CHECK(rest.face_count() == 3);
        MINI_CHECK(rest.edge_count() == 3 + touch);
        MINI_CHECK(rest.vertex_count() == 2 + touch);
    }
}

/// A plate with a concave quarter-round fillet piece on it, tangent to the plate along x = 0,
/// whose side faces end in a cusp where the fillet arc meets the plate.
BRep plate_with_ramp() {
    const BRep plate = BRep::create_box(6, 4, 1);
    const BRep drum = BRep::create_cylinder(1, 6).transformed(
        Xform::translation(0, 0, 1.5) * Xform::rotation_x(90, true) * Xform::translation(0, 0, -3)
    );
    const BRep corner = BRep::create_box(1, 2, 1).transformed(Xform::translation(0.5, 0, 1));
    bop::Report report;
    const BRep ramp = bop::apply(
        corner,
        drum,
        bop::Operation::Difference,
        1e-7,
        &report
    );

    return bop::apply(
        plate,
        ramp,
        bop::Operation::Union,
        1e-7,
        &report
    );
}

/// MakeCommonBlocks: the ramp shifted along the plate by 1e-5 leaves a strip thinner than tolerance
/// between the cylinder and the plate, whose ends are two blocks of one operand that became one.
MINI_TEST("BRep BOP", "Shifted Ramp Strip Is Same Domain") {
    const BRep block = plate_with_ramp();
    const double whole = block.volume_exact(1e-9);
    const std::array<Xform, 3> poses = {
        Xform::identity(),
        Xform::rotation_z(30, true),
        Xform::translation(1, 2, 3) * Xform::rotation_x(20, true)
    };

    MINI_CHECK(block.face_count() == 10);

    for (const Xform& pose : poses) {
        const BRep a = block.transformed(pose);
        const BRep b = block.transformed(pose * Xform::translation(1e-5, 0, 0));

        for (bop::Operation operation : {bop::Operation::Union, bop::Operation::Intersection}) {
            bop::Report report;
            const BRep result = bop::apply(
                a,
                b,
                operation,
                1e-7,
                &report
            );

            MINI_CHECK(report.solid);
            MINI_CHECK(report.failure.empty());
            MINI_CHECK(std::abs(result.volume_exact(1e-9) - whole) < 1e-4 * whole);
        }
    }
}

/// PerformEF: an edge that runs along a face from its vertex ends there, however far it runs.
MINI_TEST("BRep BOP", "Turned Nurbs Rounds Without Extra Vertices") {
    const BRep block = brep_fillet::fillet(
        BRep::create_box(4, 4, 1),
        {{4, 0.5}, {5, 0.5}, {6, 0.5}, {7, 0.5}}
    );
    const std::array<bop::Operation, 3> operations =
        {bop::Operation::Union, bop::Operation::Intersection, bop::Operation::Difference};
    const std::array<std::array<int, 3>, 3> counts = {{{50, 96, 48}, {18, 40, 24}, {32, 60, 36}}};

    for (const BRep& a : {block, block.as_nurbs(false)})
        for (int i = 0; i < 3; ++i) {
            bop::Report report;
            const BRep result = bop::apply(
                a,
                a.transformed(Xform::rotation_z(5, true)),
                operations[i],
                1e-7,
                &report
            );

            MINI_CHECK(report.solid);
            MINI_CHECK(report.failure.empty());
            MINI_CHECK(result.face_count() == counts[i][0]);
            MINI_CHECK(result.edge_count() == counts[i][1]);
            MINI_CHECK(result.vertex_count() == counts[i][2]);
        }
}

MINI_TEST("BRep BOP", "FindSolutions Box Reach And UpdatePaveBlocks") {
    BRep a = BRep::create_cylinder(0.10, 0.20).transformed(Xform::translation(0, 0, -0.20));

    for (int i = 0; i < a.edge_count(); ++i) {
        BRepEdge& e = a.m_edges[i];

        if (e.degenerated)
            continue;

        const Curve& c = a.m_curves_3d[e.curve_3d_index];
        const std::pair<double, double> domain_t = c.domain();
        const double t0 = domain_t.first;
        const double t1 = domain_t.second;

        if (std::abs(c.point_at(0.5 * (t0 + t1))[2]) < 1e-9 && c.kind() == Curve::Kind::Circle) {
            e.curve_3d_index = a.add_curve_3d(Curve(c.nurbs()));
            e.range = {0.0, 0.0};
            e.tolerance = 8e-4;
            a.m_vertices[e.start_vertex].tolerance = 8e-4;
            a.m_vertices[e.end_vertex].tolerance = 8e-4;
        }
    }

    const BRep b = BRep::create_cylinder(0.09, 0.10)
        .transformed(
            Xform::translation(0.10, 0.0, -6e-5) * Xform::rotation_y(2.3, true) *
                Xform::rotation_x(-1.8, true) * Xform::translation(-0.09, 0, -0.10)
        );
    const bop::DS ds = bop::fill(a, b, 1e-7);
    int top_in = -1;
    int rim_splits = 0;

    for (const bop::Face& f : ds.faces)
        if (f.operand == 0 && ds.surface_of(f).kind() == Surface::Kind::Plane &&
            std::abs(ds.surface_of(f).origin()[2]) < 1e-9)
            top_in = static_cast<int>(f.in_blocks.size());

    for (const bop::Edge& e : ds.edges)
        if (e.operand == 1 && !e.degenerated)
            rim_splits = std::max(rim_splits, static_cast<int>(e.blocks.size()));

    MINI_CHECK(top_in == 0);
    MINI_CHECK(rim_splits == 2);

    bop::Report ri;
    bop::Report rd;
    bop::Report ru;
    const BRep inter = bop::apply(
        a,
        b,
        bop::Operation::Intersection,
        1e-7,
        &ri
    );
    const BRep diff = bop::apply(
        a,
        b,
        bop::Operation::Difference,
        1e-7,
        &rd
    );
    const BRep uni = bop::apply(
        a,
        b,
        bop::Operation::Union,
        1e-7,
        &ru
    );

    MINI_CHECK(ri.solid);
    MINI_CHECK(ri.failure.empty());
    MINI_CHECK(brep_check::check(inter).valid());
    MINI_CHECK(rd.solid);
    MINI_CHECK(rd.failure.empty());
    MINI_CHECK(brep_check::check(diff).valid());
    MINI_CHECK(ru.solid);
    MINI_CHECK(ru.failure.empty());
    MINI_CHECK(brep_check::check(uni).valid());
    MINI_CHECK(inter.face_count() == 4);
    MINI_CHECK(inter.edge_count() == 5);
    MINI_CHECK(inter.vertex_count() == 3);
    MINI_CHECK(diff.face_count() == 6);
    MINI_CHECK(diff.edge_count() == 8);
    MINI_CHECK(diff.vertex_count() == 4);
    MINI_CHECK(uni.face_count() == 5);
    MINI_CHECK(uni.edge_count() == 6);
    MINI_CHECK(uni.vertex_count() == 3);

    double max_z = -1e9;

    for (int i = 0; i < inter.edge_count(); ++i) {
        if (inter.m_edges[i].degenerated)
            continue;

        const Curve& c = inter.m_curves_3d[inter.m_edges[i].curve_3d_index];
        const std::pair<double, double> gap0 = inter.edge_range(i);
        const double d0 = gap0.first;
        const double d1 = gap0.second;

        for (double t : {d0, 0.5 * (d0 + d1), d1})
            max_z = std::max(max_z, c.point_at(t)[2]);
    }

    MINI_CHECK(max_z < 1e-6);
    MINI_CHECK(std::abs(inter.volume_exact() + diff.volume_exact() - a.volume_exact()) < 1e-6);
    MINI_CHECK(
        std::abs(
            uni.volume_exact() + inter.volume_exact() - (a.volume_exact() + b.volume_exact())
        ) < 1e-6
    );
}

/// A walked loop keeps its start where the face has it.
MINI_TEST("BRep BOP", "Walked Section Keeps Its Start Beside A Seam") {
    const BRep block = BRep::create_box(4, 4, 2).as_nurbs(false);
    const BRep round = moved(
        BRep::create_cylinder(1, 4),
        0.2,
        0.3,
        -2
    );
    const BRep with_seam = bop::apply(
        round,
        moved(
            BRep::create_box(4, 4, 8),
            2.5,
            0.3,
            0
        ),
        bop::Operation::Intersection
    );
    const BRep with_start = bop::apply(
        round,
        moved(
            BRep::create_box(4, 4, 8),
            -1.5,
            0.3,
            0
        ),
        bop::Operation::Intersection
    );
    const std::array<BRep, 4> tools = {
        round,
        moved(
            BRep::create_sphere(1.2),
            0.2,
            0.3,
            1
        ),
        with_seam,
        with_start
    };
    const std::array<bop::Operation, 3> operations =
        {bop::Operation::Intersection, bop::Operation::Union, bop::Operation::Difference};
    const int counts[4][3][3] = {
        {{3, 5, 4}, {10, 20, 14}, {7, 17, 12}},
        {{2, 4, 3}, {7, 16, 11}, {7, 16, 11}},
        {{5, 9, 6}, {14, 30, 20}, {9, 21, 14}},
        {{4, 8, 6}, {12, 26, 18}, {8, 20, 14}}
    };

    for (int i = 0; i < 4; ++i)
        for (int k = 0; k < 3; ++k) {
            bop::Report report;
            const BRep result = bop::apply(
                block,
                tools[i],
                operations[k],
                1e-7,
                &report
            );

            MINI_CHECK(report.solid);
            MINI_CHECK(report.failure.empty());
            MINI_CHECK(result.face_count() == counts[i][k][0]);
            MINI_CHECK(result.edge_count() == counts[i][k][1]);
            MINI_CHECK(result.vertex_count() == counts[i][k][2]);
        }
}

MINI_TEST("BRep BOP", "Lazy Analytic Patches And Cached FF") {
    const BRep torus = BRep::create_torus(3.0, 0.8).transformed(Xform::rotation_x(25.0, true));
    const BRep box = moved(
        BRep::create_box(4.0, 4.0, 3.0),
        1.5,
        0.5,
        -0.2
    );
    const bop::DS ds = bop::fill(torus, box, 1e-7);

    for (const bop::Face& f : ds.faces) {
        MINI_CHECK(!f.patch.is_valid());
        MINI_CHECK(f.box.lo[0] < f.box.hi[0]);
    }

    const std::shared_ptr<bop_ff::FaceCache> cache = bop_ff::make_cache(torus, box);
    const bop_ff::Result cached = bop_ff::intersect(
        torus,
        0,
        box,
        0,
        1e-7,
        {},
        cache.get()
    );
    const bop_ff::Result uncached = bop_ff::intersect(
        torus,
        0,
        box,
        0,
        1e-7
    );

    MINI_CHECK(cached.curves.size() == uncached.curves.size());
    MINI_CHECK(cached.same_domain == uncached.same_domain);

    bop::Report ri;
    bop::Report rd;
    const BRep inter = bop::apply(
        torus,
        box,
        bop::Operation::Intersection,
        1e-7,
        &ri
    );
    const BRep diff = bop::apply(
        torus,
        box,
        bop::Operation::Difference,
        1e-7,
        &rd
    );

    MINI_CHECK(ri.solid);
    MINI_CHECK(ri.failure.empty());
    MINI_CHECK(brep_check::check(inter).valid());
    MINI_CHECK(rd.solid);
    MINI_CHECK(rd.failure.empty());
    MINI_CHECK(brep_check::check(diff).valid());
    MINI_CHECK(std::abs(inter.volume_exact() + diff.volume_exact() - torus.volume_exact()) < 1e-5);
}

MINI_TEST("BRep BOP", "Translated Far And Scaled") {
    const BRep box = BRep::create_box(20, 20, 20);
    const BRep tilted = box.transformed(
        Xform::translation(2.0, 1.0, -1.0) * Xform::rotation(Vector(1, 1, 1), 2.0, true)
    );
    bop::Report r0;
    const double v_ref = bop::apply(
        box,
        tilted,
        bop::Operation::Intersection,
        1e-7,
        &r0
    )
        .volume_exact();

    MINI_CHECK(r0.solid);
    MINI_CHECK(r0.failure.empty());
    MINI_CHECK(v_ref > 100.0);

    const Xform far = Xform::translation(1e6, -1e6, 1e6);
    bop::Report r_far;
    const BRep i_far = bop::apply(
        box.transformed(far),
        tilted.transformed(far),
        bop::Operation::Intersection,
        1e-7,
        &r_far
    );

    MINI_CHECK(r_far.solid);
    MINI_CHECK(r_far.failure.empty());
    MINI_CHECK(brep_check::check(i_far).valid());
    MINI_CHECK(std::abs(i_far.volume_exact() - v_ref) < 1e-3 * v_ref);

    const BRep cyl = moved(
        BRep::create_cylinder(6.0, 40.0),
        3.0,
        2.0,
        -20.0
    );
    const BRep cyl_nurbs = cyl.as_nurbs(false);
    bop::Report r_nref;
    bop::Report r_small;
    bop::Report r_big;
    const double v_cyl = bop::apply(
        box,
        cyl_nurbs,
        bop::Operation::Intersection,
        1e-7,
        &r_nref
    )
        .volume_exact();

    MINI_CHECK(r_nref.solid);
    MINI_CHECK(r_nref.failure.empty());

    const Xform small = Xform::scale_uniform(Point(0, 0, 0), 1e-3);
    const Xform big = Xform::scale_uniform(Point(0, 0, 0), 1e3);
    const BRep i_small = bop::apply(
        box.transformed(small),
        cyl_nurbs.transformed(small),
        bop::Operation::Intersection,
        1e-10,
        &r_small
    );

    MINI_CHECK(r_small.solid);
    MINI_CHECK(r_small.failure.empty());
    MINI_CHECK(std::abs(i_small.volume_exact() - 1e-9 * v_cyl) < 1e-4 * 1e-9 * v_cyl);

    const BRep i_big = bop::apply(
        box.transformed(big),
        cyl.transformed(big),
        bop::Operation::Intersection,
        1e-4,
        &r_big
    );

    MINI_CHECK(r_big.solid);
    MINI_CHECK(r_big.failure.empty());
    MINI_CHECK(std::abs(i_big.volume_exact() - 1e9 * v_cyl) < 1e-4 * 1e9 * v_cyl);
}

/// Return the volume a box shares with its copy pushed in by a depth, at full size, or -1.
double thin_overlap(
    double depth,
    double scale,
    double fuzzy,
    const Xform& pose
) {

    const Xform place = Xform::scale_uniform(Point(0, 0, 0), scale) * pose;
    const BRep box = BRep::create_box(4, 3, 2);
    const BRep a = box.transformed(place);
    const BRep b = moved(
        box,
        4 - depth,
        0,
        0
    )
        .transformed(place);
    bop::Report report;
    const BRep shared = bop::apply(
        a,
        b,
        bop::Operation::Intersection,
        fuzzy,
        &report
    );

    if (!report.solid || !report.failure.empty() || shared.face_count() != 6)
        return -1.0;

    return shared.volume_exact() / (scale * scale * scale);
}

MINI_TEST("BRep BOP", "Small Operands Follow The Fuzzy Value") {

    const double depth = 5e-5;

    for (const Xform& pose : tumbled_poses()) {
        for (double scale : {1.0, 1e-3, 1e-6}) {
            const double shared = thin_overlap(
                depth,
                scale,
                1e-7 * scale,
                pose
            );

            MINI_CHECK(std::abs(shared - 6 * depth) < 1e-3 * 6 * depth);
        }

        const BRep small = BRep::create_box(4, 3, 2).transformed(
            Xform::scale_uniform(Point(0, 0, 0), 1e-3) * pose
        );
        bop::Report told;
        bop::apply(
            small,
            small,
            bop::Operation::Union,
            1e-10,
            &told
        );

        MINI_CHECK(!told.log.empty() && told.log.front() == "combined 1024 times enlarged");

        const double strict = thin_overlap(
            depth,
            25.0,
            1e-13,
            pose
        );

        MINI_CHECK(std::abs(strict - 6 * depth) < 1e-3 * 6 * depth);
    }
}

/// Shorten a range by a share of it at its start or its end.
std::array<double, 2> shortened(const std::pair<double, double>& range, double share, bool start) {

    const double step = share * (range.second - range.first);

    if (start)
        return {range.first + step, range.second};

    return {range.first, range.second - step};
}

/// Return a box from the origin whose corner there is held at a point off the ends of its edges.
BRep box_with_loose_corner(double gap) {

    BRep box = moved(
        BRep::create_box(4, 3, 2),
        2,
        1.5,
        1
    );
    const Point origin(0, 0, 0);
    const Point along(0, 3, 0);

    for (int e = 0; e < box.edge_count(); ++e) {
        BRepEdge& edge = box.m_edges[e];
        BRepVertex& start = box.m_vertices[edge.start_vertex];
        BRepVertex& end = box.m_vertices[edge.end_vertex];
        const bool leaves = start.point.distance(origin) + end.point.distance(along) < 1e-9;
        const bool arrives = end.point.distance(origin) + start.point.distance(along) < 1e-9;

        if (!leaves && !arrives)
            continue;

        for (BRepCurveOnSurface& pc : edge.pcurves)
            pc.range = shortened(box.pcurve_range(pc, false), gap / 3.0, leaves);

        edge.range = shortened(box.edge_range(e), gap / 3.0, leaves);
    }

    for (BRepVertex& corner : box.m_vertices)
        if (corner.point.distance(origin) < 1e-9) {
            corner.point = Point(gap, 0.25 * gap, 0);
            corner.tolerance = 1.3 * gap;
        }

    return box;
}

MINI_TEST("BRep BOP", "Edge End An Operand Holds Off Its Vertex Stays") {

    const BRep loose = box_with_loose_corner(1e-2);
    const BRep box = moved(
        BRep::create_box(4, 3, 2),
        4,
        2.5,
        2
    );

    MINI_CHECK(brep_check::check(loose).valid());

    for (const Xform& pose : tumbled_poses())
        for (bool swapped : {false, true}) {
            std::array<BRep, 2> operands{loose.transformed(pose), box.transformed(pose)};

            if (swapped)
                std::swap(operands[0], operands[1]);

            bop::Report report;
            const BRep joined = bop::apply(
                operands[0],
                operands[1],
                bop::Operation::Union,
                1e-7,
                &report
            );

            MINI_CHECK(report.solid && report.failure.empty());
            MINI_CHECK(std::abs(brep_area::area(joined) - 88.0) < 1e-6);
        }
}

MINI_TEST("BRep BOP", "Near Coincident Oblique Shift") {
    const BRep a = BRep::create_torus(10.0, 2.5);
    const BRep b = moved(
        a,
        1e-5,
        0.5e-5,
        -0.25e-5
    );
    const bop::DS ds = bop::fill(a, b, 1e-7);

    MINI_CHECK(loosest(ds) < 1e-2);

    bop::Report ri;
    bop::Report ra;
    const BRep inter = bop::apply(
        a,
        b,
        bop::Operation::Intersection,
        1e-7,
        &ri
    );
    const BRep diff = bop::apply(
        a,
        b,
        bop::Operation::Difference,
        1e-7,
        &ra
    );

    if (ri.failure.empty()) {
        MINI_CHECK(ri.solid);
        MINI_CHECK(brep_check::check(inter).valid());
        MINI_CHECK(
            std::abs(
                brep_measure::volume_closure(inter, 1e-3).value -
                    brep_measure::volume_closure(a, 1e-4).value
            ) < 1e-2
        );
    }

    if (ra.failure.empty()) {
        MINI_CHECK(ra.solid);
        MINI_CHECK(brep_check::check(diff).valid());

        const double vd = brep_measure::volume_closure(diff, 1e-3).value;

        MINI_CHECK(vd >= 0.0);
        MINI_CHECK(vd < 1e-2);
    }
}

MINI_TEST("BRep BOP", "Volume Sign Guard On Analytic Primitives") {
    const BRep box = BRep::create_box(4, 4, 4);
    const BRep cyl = moved(
        BRep::create_cylinder(1.5, 6),
        2,
        2,
        -1
    );

    for (bop::Operation op :
        {
            bop::Operation::Intersection,
            bop::Operation::Difference,
            bop::Operation::ReverseDifference,
            bop::Operation::Union
        }) {
        bop::Report report;
        const BRep r = bop::apply(
            box,
            cyl,
            op,
            0.0,
            &report
        );

        if (!report.failure.empty())
            continue;

        MINI_CHECK(report.solid);

        const double vol = r.volume_exact();

        MINI_CHECK(std::isfinite(vol));
        MINI_CHECK(vol > 0.0);
    }
}

MINI_TEST("BRep BOP", "Intersection Never Exceeds Operand Volume") {
    const BRep a = BRep::create_box(3, 3, 3);
    const BRep b = moved(
        BRep::create_box(5, 5, 5),
        1,
        1,
        1
    );
    bop::Report ri;
    const BRep inter = bop::apply(
        a,
        b,
        bop::Operation::Intersection,
        0.0,
        &ri
    );

    MINI_CHECK(ri.failure.empty());
    MINI_CHECK(ri.solid);

    const double vi = inter.volume_exact();
    const double va = a.volume_exact();

    MINI_CHECK(vi > 0.0);
    MINI_CHECK(vi <= va + 1e-9);
}

MINI_TEST("BRep BOP", "Difference Never Exceeds Operand Volume") {
    const BRep a = BRep::create_box(3, 3, 3);
    const BRep b = moved(
        BRep::create_cylinder(0.8, 5),
        1.5,
        1.5,
        -1
    );
    bop::Report rd;
    const BRep diff = bop::apply(
        a,
        b,
        bop::Operation::Difference,
        0.0,
        &rd
    );

    MINI_CHECK(rd.failure.empty());
    MINI_CHECK(rd.solid);

    const double vd = diff.volume_exact();
    const double va = a.volume_exact();

    MINI_CHECK(vd > 0.0);
    MINI_CHECK(vd <= va + 1e-9);
}

MINI_TEST("BRep BOP", "Near Coincident Failure Is Not Silent") {
    const BRep a = BRep::create_box(2, 2, 2);
    const BRep b = moved(
        a,
        1e-5,
        0,
        0
    );

    for (bop::Operation op :
        {
            bop::Operation::Intersection,
            bop::Operation::Union,
            bop::Operation::Difference,
            bop::Operation::ReverseDifference
        }) {
        bop::Report report;
        const BRep r = bop::apply(
            a,
            b,
            op,
            0.0,
            &report
        );

        if (!report.failure.empty())
            continue;

        MINI_CHECK(report.solid);

        const double vol = r.volume_exact();

        MINI_CHECK(std::isfinite(vol));
        MINI_CHECK(vol >= 0.0);

        if (op == bop::Operation::Intersection)
            MINI_CHECK(vol <= a.volume_exact() + 1e-6);

        if (op == bop::Operation::Difference || op == bop::Operation::ReverseDifference)
            MINI_CHECK(vol <= a.volume_exact() + 1e-6);
    }
}

MINI_TEST("BRep BOP", "Near Coincident Sphere No Silent Wrong Solid") {
    const BRep a = BRep::create_sphere(10);
    const BRep b = moved(
        a,
        1e-5,
        0,
        0
    );

    for (bop::Operation op :
        {
            bop::Operation::Intersection,
            bop::Operation::Union,
            bop::Operation::Difference,
            bop::Operation::ReverseDifference,
            bop::Operation::Xor
        }) {
        bop::Report report;
        const BRep r = bop::apply(
            a,
            b,
            op,
            0.0,
            &report
        );

        if (!report.failure.empty())
            continue;

        if (!report.solid || r.face_count() == 0)
            continue;

        double gross = 0.0;
        const double vol = brep_check::solid_volume(r, &gross);

        MINI_CHECK(std::isfinite(vol));
        MINI_CHECK(vol >= -1e-3 * gross);

        if (op == bop::Operation::Intersection || op == bop::Operation::Difference ||
            op == bop::Operation::ReverseDifference) {
            const double bound = brep_check::solid_volume(a);

            MINI_CHECK(!std::isfinite(bound) || bound <= 0.0 || vol <= bound * 1.01 + 1e-3 * gross);
        }
    }
}

MINI_TEST("BRep BOP", "Near Coincident Cylinder No Silent Wrong Solid") {
    const BRep a = BRep::create_cylinder(5, 10);
    const BRep b = moved(
        a,
        1e-5,
        0,
        0
    );

    for (bop::Operation op :
        {bop::Operation::Intersection, bop::Operation::Union, bop::Operation::Difference}) {
        bop::Report report;
        const BRep r = bop::apply(
            a,
            b,
            op,
            0.0,
            &report
        );

        if (!report.failure.empty())
            continue;

        if (!report.solid || r.face_count() == 0)
            continue;

        double gross = 0.0;
        const double vol = brep_check::solid_volume(r, &gross);

        MINI_CHECK(std::isfinite(vol));
        MINI_CHECK(vol >= -1e-3 * gross);
    }
}

MINI_TEST("BRep BOP", "Section Nearly Along Boundary Turns Into Face") {
    bop::Region region;
    region.add_loop({Point(0, 0, 0), Point(4, 0, 0), Point(4, 4, 0), Point(0, 4, 0)});
    bop::Span cut = bop::owned(
        NurbsCurve::create(false, 2, {Point(2, 0, 0), Point(2 + 1e-10, 0, 0), Point(2, 4, 0)})
    );
    std::vector<bop::EdgeUse> uses{
        {0, 0, 1, segment(Point(0, 0, 0), Point(2, 0, 0)), false, false},
        {1, 1, 2, segment(Point(2, 0, 0), Point(4, 0, 0)), false, false},
        {2, 2, 3, segment(Point(4, 0, 0), Point(4, 4, 0)), false, false},
        {3, 3, 4, segment(Point(4, 4, 0), Point(2, 4, 0)), false, false},
        {4, 4, 5, segment(Point(2, 4, 0), Point(0, 4, 0)), false, false},
        {5, 5, 0, segment(Point(0, 4, 0), Point(0, 0, 0)), false, false},
        {6, 1, 4, cut, false, true},
        {6, 4, 1, cut.reversed(), true, true}
    };
    std::vector<std::string> log;
    const std::vector<std::vector<std::vector<int>>> faces = bop::build_faces(uses, region, log);

    MINI_CHECK(faces.size() == 2);

    for (const std::vector<std::vector<int>>& f : faces)
        MINI_CHECK(f.size() == 1);
}

MINI_TEST("BRep BOP", "Faint Votes Do Not Override Point Classifier") {
    const BRep box = BRep::create_box(10, 10, 10);
    const BRep cyl = moved(
        BRep::create_cylinder(3, 12),
        5,
        5,
        -1
    );
    const BRep a = bop::apply(box, cyl, bop::Operation::Difference);
    const double va = brep_check::solid_volume(a);

    MINI_CHECK(std::isfinite(va));
    MINI_CHECK(va > 0.0);

    for (double shift : {1e-5, 5e-6}) {
        const BRep b = moved(
            a,
            shift,
            0,
            0
        );

        for (bop::Operation op :
            {bop::Operation::Intersection, bop::Operation::Union, bop::Operation::Difference}) {
            bop::Report report;
            const BRep r = bop::apply(
                a,
                b,
                op,
                0.0,
                &report
            );

            if (!report.failure.empty())
                continue;

            if (!report.solid || r.face_count() == 0)
                continue;

            double gross = 0.0;
            const double vol = brep_check::solid_volume(r, &gross);

            MINI_CHECK(std::isfinite(vol));
            MINI_CHECK(vol >= -1e-3 * gross);

            if (op == bop::Operation::Intersection || op == bop::Operation::Difference)
                MINI_CHECK(vol <= va * 1.01 + 1e-3 * gross);
        }
    }
}

MINI_TEST("BRep BOP", "EE Incomplete Sets Failure") {
    const BRep sph = BRep::create_sphere(10);
    const BRep cyl = moved(
        BRep::create_cylinder(5, 20),
        0,
        0,
        -10
    );
    const BRep a = bop::apply(sph, cyl, bop::Operation::Intersection);
    const BRep b = moved(
        a,
        1e-5,
        0,
        0
    );

    for (bop::Operation op :
        {bop::Operation::Intersection, bop::Operation::Union, bop::Operation::Difference}) {
        bop::Report report;
        const BRep r = bop::apply(
            a,
            b,
            op,
            0.0,
            &report
        );

        if (!report.failure.empty())
            continue;

        if (!report.solid || r.face_count() == 0)
            continue;

        double gross = 0.0;
        const double vol = brep_check::solid_volume(r, &gross);

        MINI_CHECK(std::isfinite(vol));
        MINI_CHECK(vol >= -1e-3 * gross);
    }
}

/// Circles 2e-6 beside a rim that a recognised torus touches are the rim.
MINI_TEST("BRep BOP", "Rounded Ring Minus Its Turned Copy As NURBS") {
    for (const double h : {4.0, 12.7, 35.56}) {
        const BRep ring = bop::apply(
            BRep::create_cylinder(10.5, h),
            moved(
                BRep::create_cylinder(7, 3 * h),
                0,
                0,
                -h
            ),
            bop::Operation::Difference
        );
        std::vector<brep_fillet::Edge> rims;

        for (int e = 0; e < ring.edge_count(); ++e) {
            const Curve& c = ring.m_curves_3d[ring.m_edges[e].curve_3d_index];

            if (c.kind() == Curve::Kind::Circle && c.radius() < 8)
                rims.push_back({e, 1});
        }

        const BRep round = brep_fillet::fillet(ring, rims);
        const BRep a = round.as_nurbs(false);
        const BRep b = round.transformed(Xform::rotation_z(5, true)).as_nurbs(false);

        for (const bop::Operation operation :
            {bop::Operation::Difference, bop::Operation::ReverseDifference}) {
            bop::Report report;

            MINI_CHECK(
                bop::apply(
                    a,
                    b,
                    operation,
                    0.0,
                    &report
                )
                    .face_count() == 0
            );
            MINI_CHECK(report.failure.empty());
        }
    }
}

/// ForceInterfEE: a circle that passes a loose corner is cut where it is nearest.
MINI_TEST("BRep BOP", "Closed Section Beside A Loose Corner") {
    BRep box = BRep::create_box(10, 10, 10);

    for (BRepVertex& v : box.m_vertices)
        if (v.point.distance(Point(5, 5, 5)) < 1e-9)
            v.tolerance = 2.0;

    const double half = 16.0 / 3.0 * Tolerance::PI;

    for (const std::pair<bop::Operation, double>& expected :
        {
            std::pair{bop::Operation::Intersection, half},
            std::pair{bop::Operation::Union, 1000.0 + half},
            std::pair{bop::Operation::Difference, 1000.0 - half}
        }) {
        const bop::Operation op = expected.first;
        const double volume = expected.second;
        bop::Report report;
        const BRep result = bop::apply(
            box,
            moved(
                BRep::create_sphere(2),
                2.5,
                2.5,
                5
            ),
            op,
            1e-7,
            &report
        );

        MINI_CHECK(report.solid);
        MINI_CHECK(report.failure.empty());
        MINI_CHECK(std::abs(brep_check::solid_volume(result) - volume) < 1e-6);
    }
}

/// PointInFace: points 1e-6 to either side of a cap's circle are told on the curve itself.
MINI_TEST("BRep BOP", "Region Beside A Curved Bound") {
    const BRep b = BRep::create_cylinder(12.7, 20);
    int told = 0;
    int caps = 0;

    for (int f = 0; f < b.face_count(); ++f) {
        const Surface& s = b.m_surfaces[b.m_faces[f].surface_index];

        if (s.kind() != Surface::Kind::Plane)
            continue;

        ++caps;
        const bop::Region region = bop::face_region(b, f, 1e-9);

        for (int i = 0; i < 97; ++i)
            for (double step : {-1e-6, 1e-6}) {
                const double angle = Tolerance::TWO_PI * i / 97;
                const std::pair<double, double> closest = s.closest_parameters(Point(
                    (12.7 + step) * std::cos(angle),
                    (12.7 + step) * std::sin(angle),
                    s.point_at(0, 0)[2]
                ));
                const double u = closest.first;
                const double v = closest.second;
                int side = -1;

                if (step < 0)
                    side = 1;

                if (region.state(Point(u, v, 0)) == side)
                    ++told;
            }
    }

    MINI_CHECK(caps == 2);
    MINI_CHECK(told == 4 * 97);
}

/// The section of two spheres 1e-5 apart passes 5e-6 beside the poles.
MINI_TEST("BRep BOP", "Sphere Moved By A Hair") {
    const BRep ball = BRep::create_sphere(12.5);
    const double swept = Tolerance::PI * 12.5 * 12.5 * 1e-5;

    MINI_CHECK(crescents(
        ball,
        1e-5,
        0,
        0,
        swept
    ));
    MINI_CHECK(crescents(
        ball,
        0,
        1e-5,
        0,
        swept
    ));
    MINI_CHECK(crescents(
        ball,
        0,
        0,
        1e-5,
        swept
    ));
    MINI_CHECK(crescents(
        ball,
        6e-6,
        8e-6,
        0,
        swept
    ));
}

/// A vertex beside a section is an end of the half that runs inside both faces.
MINI_TEST("BRep BOP", "Half Sphere Moved By A Hair") {
    const BRep half = bop::apply(
        BRep::create_sphere(12.5),
        moved(
            BRep::create_box(30, 30, 30),
            15,
            0,
            0
        ),
        bop::Operation::Intersection
    );
    const double disc = Tolerance::HALF_PI * 12.5 * 12.5 * 1e-5;

    MINI_CHECK(crescents(
        half,
        1e-5,
        0,
        0,
        2 * disc
    ));
    MINI_CHECK(crescents(
        half,
        0,
        1e-5,
        0,
        disc
    ));
    MINI_CHECK(crescents(
        half,
        6e-6,
        8e-6,
        0,
        1.6 * disc
    ));
}

/// Points between two rims 1e-5 apart are told from the rims.
MINI_TEST("BRep BOP", "Cylinder Moved By A Hair") {
    const Xform turn = Xform::rotation(Vector(1, 2, 3), 40, true);
    const double along = std::abs(turn.transform_vector(Vector(0, 0, 1))[0]);
    const double across = std::sqrt(1 - along * along);

    MINI_CHECK(crescents(
        BRep::create_cylinder(38.1, 71).transformed(turn),
        1e-5,
        0,
        0,
        (2 * 38.1 * 71 * across + Tolerance::PI * 38.1 * 38.1 * along) * 1e-5
    ));
}

/// A box whose top stops a gap short of the edge it shares with the side y = 5.
static BRep loose_rim(double gap) {
    const std::array<std::array<Point, 2>, 3> lines = {
        {
            {Point(10, 0, 0), Point(10, 10 - gap, 0)},
            {Point(10, 10 - gap, 0), Point(0, 10 - gap, 0)},
            {Point(0, 0, 0), Point(0, 10 - gap, 0)}
        }
    };
    BRep box = BRep::create_box(10, 10, 10);

    for (int k = 0; k < 3; ++k) {
        BRepEdge& e = box.m_edges[5 + k];
        hold(box, e, gap);

        for (BRepCurveOnSurface& c : e.pcurves)
            if (c.surface_index == box.m_faces[1].surface_index) {
                box.m_curves_2d[c.curve_2d_index] = NurbsCurve::create(
                    false,
                    1,
                    {lines[k][0], lines[k][1]}
                );
                c.range = {0, 0};
            }
    }

    return box;
}

/// An operation on such a box and a ball about the height of its middle.
static BRep cut_by_ball(
    double gap,
    double y,
    bop::Operation operation,
    bop::Report& report
) {
    const BRep ball = moved(
        BRep::create_sphere(1),
        0.2,
        y,
        5
    );

    return bop::apply(
        loose_rim(gap),
        ball,
        operation,
        1e-7,
        &report
    );
}

/// ForceInterfEE: a cut across a loose edge gives the right solid or a failure.
MINI_TEST("BRep BOP", "Cut Across A Loose Edge Is No Silent Solid") {
    MINI_CHECK(brep_check::check(loose_rim(0.3)).valid());

    const double half = 2.0 / 3.0 * Tolerance::PI;

    for (const std::pair<bop::Operation, double>& expected :
        {
            std::pair{bop::Operation::Intersection, half},
            std::pair{bop::Operation::Union, 1000 + half},
            std::pair{bop::Operation::Difference, 1000 - half},
            std::pair{bop::Operation::ReverseDifference, half}
        }) {
        const bop::Operation op = expected.first;
        const double volume = expected.second;

        bop::Report report;
        bop::Report refused;
        const BRep cut = cut_by_ball(
            0.01,
            4.0,
            op,
            report
        );
        cut_by_ball(
            0.6,
            4.9,
            op,
            refused
        );

        MINI_CHECK(report.failure.empty());
        MINI_CHECK(std::abs(cut.volume_exact() - volume) < 1e-6);
        MINI_CHECK(!refused.failure.empty());
    }

    const BRep corner = BRep::create_box(1.98, 2.64, 3.3)
        .transformed(
            Xform::translation(0.79, 2.48, 4.67) * Xform::rotation_z(33.9, true)
        );

    for (bop::Operation op : {bop::Operation::Union, bop::Operation::ReverseDifference}) {
        bop::Report report;
        bop::apply(
            loose_rim(0.97),
            corner,
            op,
            1e-7,
            &report
        );

        MINI_CHECK(!report.failure.empty());
    }

    for (double gap : {0.01, 0.3}) {
        bop::Report report;
        const BRep cut = cut_by_ball(
            gap,
            4.9,
            bop::Operation::Intersection,
            report
        );

        MINI_CHECK(report.failure.empty());
        MINI_CHECK(std::abs(cut.volume_exact(1e-5) - 1.203754) < 1e-5);
    }
}

/// A cut makes a plate whose top lies off its edges no more open than it was.
MINI_TEST("BRep BOP", "Operand Open Along Its Own Edges") {
    BRep plate = BRep::create_box(10, 10, 0.1);
    const int top = plate.m_faces[1].surface_index;
    plate.m_surfaces[top] = plate.m_surfaces[top].transformed(Xform::translation(0, 0, 5e-3));

    for (BRepEdge& e : plate.m_edges)
        for (const BRepCurveOnSurface& c : e.pcurves)
            if (c.surface_index == top)
                hold(plate, e, 5e-3);

    MINI_CHECK(brep_check::check(plate).valid());

    for (double z : {-0.05, 0.0}) {
        double height = 1.0;
        double cut = 0.1;
        double slack = 3e-3;

        if (z < 0.0) {
            height = 0.1;
            cut = 0.05;
            slack = 1e-9;
        }

        bop::Report report;
        const BRep result = bop::apply(
            plate,
            moved(
                BRep::create_box(1, 1, height),
                4.8,
                4.8,
                z
            ),
            bop::Operation::Difference,
            1e-7,
            &report
        );

        MINI_CHECK(report.solid);
        MINI_CHECK(report.failure.empty());
        MINI_CHECK(brep_check::check(result).valid());
        MINI_CHECK(
            std::abs(result.volume_exact(1e-7) - plate.volume_exact(1e-7) + 0.7 * 0.7 * cut) < slack
        );
    }
}

/// A symmetric difference is left as open as its two differences, and weighed as the two.
MINI_TEST("BRep BOP", "Loose Bars Crossed At Their Ends") {
    BRep bar = BRep::create_box(100, 1, 1);

    for (Surface& s : bar.m_surfaces)
        if (s.point_at(0, 0)[2] > 0.4 && std::abs(s.normal_at(0, 0)[2]) > 0.5)
            s.transform(Xform::translation(0, 0, 2e-3));

    for (BRepEdge& e : bar.m_edges)
        e.tolerance = 3e-3;

    for (BRepVertex& v : bar.m_vertices)
        v.tolerance = 2e-2;

    const BRep post = bar.transformed(
        Xform::translation(49.6, 49.7, 0.3) * Xform::rotation_z(90, true)
    );

    for (bop::Operation op :
        {bop::Operation::Difference, bop::Operation::ReverseDifference, bop::Operation::Xor}) {
        bop::Report report;
        const BRep result = bop::apply(
            bar,
            post,
            op,
            1e-7,
            &report
        );

        MINI_CHECK(report.solid);
        MINI_CHECK(report.failure.empty());
    }
}

/// The hole of a face 5e-6 wide is told at the face's own tolerance.
MINI_TEST("BRep BOP", "Cone Moved Along Its Axis By A Hair") {
    MINI_CHECK(crescents(
        BRep::create_cone(10, 20),
        0,
        0,
        1e-5,
        Tolerance::PI * 10 * 10 * 1e-5
    ));
}

/// Tori that meet below 1e-6 cross all the same, the section with one direction there.
MINI_TEST("BRep BOP", "Torus Moved By A Hair") {
    const BRep ring = BRep::create_torus(30, 8);

    MINI_CHECK(crescents(
        ring,
        1e-5,
        0,
        0,
        8 * 30 * 8 * 1e-5
    ));
    MINI_CHECK(crescents(
        ring,
        0,
        1e-5,
        0,
        8 * 30 * 8 * 1e-5
    ));
    MINI_CHECK(crescents(
        ring,
        6e-6,
        8e-6,
        0,
        8 * 30 * 8 * 1e-5
    ));
    MINI_CHECK(crescents(
        ring.transformed(Xform::rotation(Vector(1, 2, 3), 50, true)),
        1e-5,
        0,
        0,
        0.0230839355
    ));
}

/// Loose sections as common edges do not make one face of two that lie 1e-5 apart.
MINI_TEST("BRep BOP", "Torus Parted Into Two Crescents") {
    const BRep ring = BRep::create_torus(30, 8);
    bop::Report report;
    const BRep result = bop::apply(
        ring,
        moved(
            ring,
            0,
            -1e-5,
            0
        ),
        bop::Operation::Difference,
        0.0,
        &report
    );

    MINI_CHECK(report.solid);
    MINI_CHECK(report.failure.empty());
    MINI_CHECK(result.m_solids.size() == 2);
    MINI_CHECK(std::abs(result.volume_exact(1e-3) - 8 * 30 * 8 * 1e-5) < 1e-4);
}

/// Outer faces with a point in common are not one where they lie 1e-5 apart farther on.
MINI_TEST("BRep BOP", "Turned Arch Moved By A Hair") {
    const BRep ring = brep_sweep::revolve(arch(), Point(0, -8, 0), Vector(1, 0, 0));

    MINI_CHECK(honest(
        ring,
        0,
        0,
        1e-5,
        bop::Operation::Intersection,
        ring.volume_exact(1e-7) - (2 * 80 + 2 * (80 + 36)) * 1e-5,
        1e-4
    ));
}

/// A body turned an eighth about the z axis.
static BRep eighth_turned(const BRep& body) {
    return body.transformed(Xform::rotation_z(45, true));
}

/// Two domes up to 0.02 apart are one where the faces, not only their bounds, are that loose.
MINI_TEST("BRep BOP", "Rippled Dome Turned On Its Axis") {
    const double volume = Tolerance::PI * 2000 + Tolerance::PI * 100;
    const BRep loose = rippled_dome(2e-2, 2e-2);
    const BRep bound = rippled_dome(4e-3, 1e-7);
    const BRep tight = rippled_dome(1e-7, 1e-7);

    MINI_CHECK(std::abs(tight.volume_exact() - volume) < 1e-6);

    bop::Report report;
    const BRep common = bop::apply(
        loose,
        eighth_turned(loose),
        bop::Operation::Intersection,
        1e-7,
        &report
    );

    MINI_CHECK(report.solid);
    MINI_CHECK(report.failure.empty());
    MINI_CHECK(common.face_count() == 4);
    MINI_CHECK(std::abs(common.volume_exact() - volume) < 1e-4);

    const BRep rest = bop::apply(
        loose,
        eighth_turned(loose),
        bop::Operation::Difference,
        1e-7,
        &report
    );

    MINI_CHECK(report.failure.empty());
    MINI_CHECK(rest.face_count() == 0);
    MINI_CHECK(honest(
        bound,
        eighth_turned(bound),
        bop::Operation::Intersection,
        volume - 1.125,
        0.01
    ));
    MINI_CHECK(honest(
        tight,
        eighth_turned(tight),
        bop::Operation::Intersection,
        volume - 1.125,
        0.01
    ));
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
        moved(
            turned,
            0,
            0,
            1e-5
        ),
        bop::Operation::Intersection,
        volume - 4.1e-3,
        8e-4
    ));
    MINI_CHECK(honest(
        body,
        moved(
            turned,
            0,
            0,
            -1e-5
        ),
        bop::Operation::Intersection,
        volume - 4.1e-3,
        8e-4
    ));
    MINI_CHECK(honest(
        body,
        moved(
            turned,
            1e-5,
            0,
            0
        ),
        bop::Operation::Intersection,
        volume - 6.1e-3,
        1e-3
    ));
}

MINI_TEST("BRep BOP", "Rippled Dome Held Looser By Its Own Conversion") {
    BRep body = rippled_dome(3e-5, 1e-7, 5e-10);

    for (Surface& surface : body.m_surfaces) {
        if (surface.kind() == Surface::Kind::Nurbs) {
            surface = surface.transformed(Xform::translation(0, 0, 5e-5));
        }
    }

    double converted = 0.0;

    for (const BRepEdge& edge : body.as_nurbs(false).m_edges) {
        converted = std::max(converted, edge.tolerance);
    }

    MINI_CHECK(converted > 4.5e-5);

    const BRep turned = body.transformed(Xform::rotation_z(45, true));
    const double lost = 1.125 * 5e-10 / 2.7e-7;
    const double volume = body.volume_exact();
    MINI_CHECK(honest(
        body,
        turned,
        bop::Operation::Intersection,
        volume - lost,
        0.5 * lost
    ));
    MINI_CHECK(honest(
        body,
        turned,
        bop::Operation::Union,
        volume + lost,
        0.5 * lost
    ));
    MINI_CHECK(honest(
        body,
        turned,
        bop::Operation::Difference,
        lost,
        0.5 * lost
    ));
}

/// A slab stays of arches that run too close to intersect: nothing at all is no result.
MINI_TEST("BRep BOP", "Arch Raised By A Hair") {
    MINI_CHECK(honest(
        brep_sweep::extrude(arch(), Vector(0, 0, 3)),
        0,
        1e-5,
        0,
        bop::Operation::Difference,
        10 * 3 * 1e-5,
        1e-5
    ));
}

/// A cap of the first ball outside the second tells that the second is not wholly inside.
MINI_TEST("BRep BOP", "Turned Ball Moved By Seven Microns") {
    const BRep ball = BRep::create_sphere(10).transformed(
        Xform::rotation(Vector(1, 2, 3), 30, true)
    );

    MINI_CHECK(honest(
        ball,
        6e-6,
        3e-6,
        -1.5e-6,
        bop::Operation::ReverseDifference,
        Tolerance::PI * 100 * std::sqrt(36 + 9 + 2.25) * 1e-6,
        1e-4
    ));
}

/// Halves of two rims are one edge on one side of the crossings only.
MINI_TEST("BRep BOP", "Turned Cylinder Moved By Seven Microns") {
    const BRep cylinder = BRep::create_cylinder(5, 10).transformed(
        Xform::rotation(Vector(1, 2, 3), 30, true)
    );

    MINI_CHECK(honest(
        cylinder,
        6e-6,
        3e-6,
        -1.5e-6,
        bop::Operation::Difference,
        2 * 5 * 10 * std::sqrt(36 + 9 + 2.25) * 1e-6,
        1e-5
    ));
}

/// The tubes are one along part of the ring only.
MINI_TEST("BRep BOP", "Turned Torus Moved By Seven Microns") {
    const BRep ring = BRep::create_torus(20, 6).transformed(
        Xform::rotation(Vector(1, 2, 3), 30, true)
    );

    MINI_CHECK(honest(
        ring,
        6e-6,
        3e-6,
        -1.5e-6,
        bop::Operation::Difference,
        8 * 20 * 6 * std::sqrt(36 + 9 + 2.25) * 1e-6,
        1e-4
    ));
}

/// The slanted sides are one on one side of the crossings only.
MINI_TEST("BRep BOP", "Loose Frustum Moved By Ten Microns") {
    MINI_CHECK(honest(
        loosened(BRep::create_frustum(4, 8, 10), 2e-6),
        1e-5,
        0,
        0,
        bop::Operation::Difference,
        (8 + 16) / 2.0 * 10 * 1e-5,
        1e-5
    ));
}

/// The balls are one over part of them only.
MINI_TEST("BRep BOP", "Loose Ball Moved By Ten Microns") {
    MINI_CHECK(honest(
        loosened(BRep::create_sphere(10), 2e-6),
        1e-5,
        0,
        0,
        bop::Operation::ReverseDifference,
        Tolerance::PI * 100 * 1e-5,
        1e-5
    ));
}

/// Tight faces between loose edges are no twins, and the slab between them stays.
MINI_TEST("BRep BOP", "Loose Box Moved By Ten Microns") {
    const BRep box = loosened(BRep::create_box(2, 2, 2), 1e-4);

    MINI_CHECK(honest(
        box,
        1e-5,
        0,
        0,
        bop::Operation::Intersection,
        8 - 4e-5,
        4e-6
    ));
    MINI_CHECK(honest(
        box,
        1e-5,
        0,
        0,
        bop::Operation::ReverseDifference,
        4e-5,
        4e-6
    ));
}

/// IsInternalFace: the side a loose triangle lies on tells it, not how it leaves its edges.
MINI_TEST("BRep BOP", "Corner Poking Through A Face Past Its Tolerance") {
    const double high = 8.8e-4;
    const double turn = 25 * Tolerance::TO_RADIANS;
    const BRep box = BRep::create_box(2, 2, 2);
    BRep cube = BRep::create_box(1, 1, 1).transformed(
        Xform::rotation(Vector(std::sin(turn), -std::cos(turn), 0), 12.5, true)
    );
    int top = 0;
    int steep = -1;

    for (int i = 0; i < cube.vertex_count(); ++i)
        if (cube.m_vertices[i].point[2] > cube.m_vertices[top].point[2])
            top = i;

    double wedge = high * high * high / 6;
    double lowest = 1e300;

    for (int i = 0; i < cube.edge_count(); ++i) {
        const BRepEdge& e = cube.m_edges[i];
        int end = e.start_vertex;

        if (e.start_vertex == top)
            end = e.end_vertex;
        else if (e.end_vertex != top)
            continue;

        const double z = cube.m_vertices[end].point[2];
        wedge /= cube.m_vertices[top].point[2] - z;

        if (z < lowest) {
            lowest = z;
            steep = i;
        }
    }

    cube.m_vertices[top].tolerance = 5e-4;
    cube.m_edges[steep].tolerance = 5e-4;
    const BRep corner = cube.transformed(
        Xform::translation(0, 0, 1 + high - cube.m_vertices[top].point[2])
    );

    for (const std::pair<bop::Operation, double>& expected :
        {
            std::pair{bop::Operation::Intersection, 1 - wedge},
            std::pair{bop::Operation::Union, 8 + wedge},
            std::pair{bop::Operation::Difference, 7 + wedge}
        }) {
        const bop::Operation operation = expected.first;
        const double volume = expected.second;
        bop::Report report;
        const BRep result = bop::apply(
            box,
            corner,
            operation,
            1e-7,
            &report
        );

        MINI_CHECK(report.solid);
        MINI_CHECK(report.failure.empty());
        MINI_CHECK(std::abs(result.volume_exact() - volume) < 1e-9);
    }

    MINI_CHECK(honest(
        box,
        corner,
        bop::Operation::ReverseDifference,
        wedge,
        1e-9
    ));
}

/// Where the analytic faces give no solid their NURBS are tried.
MINI_TEST("BRep BOP", "Turned Torus Moved By A Hair") {
    const BRep ring = BRep::create_torus(30, 8).transformed(Xform::rotation_z(37, true));

    MINI_CHECK(honest(
        ring,
        6e-6,
        8e-6,
        0,
        bop::Operation::Intersection,
        ring.volume_exact(1e-7) - 8 * 30 * 8 * 1e-5,
        1e-3
    ));
}

/// Half a section lost beside the apex leaves no loose vertex, and each operation is right.
MINI_TEST("BRep BOP", "Cone Moved Across Its Axis By A Hair") {
    const BRep cone = BRep::create_cone(10, 20);
    const bop::DS ds = bop::fill(
        cone,
        moved(
            cone,
            1e-6,
            0,
            0
        ),
        1e-7
    );

    MINI_CHECK(loosest(ds) < 1);

    const BRep other = moved(
        cone,
        1e-6,
        0,
        0
    );
    const double volume = Tolerance::PI * 100 * 20 / 3;
    const double sliver = 10 * 20 * 1e-6;

    for (const std::tuple<const BRep*, const BRep*, bop::Operation, double>& pair :
        std::vector<std::tuple<const BRep*, const BRep*, bop::Operation, double>>{
            {&cone, &other, bop::Operation::Intersection, volume - sliver},
            {&cone, &other, bop::Operation::Union, volume + sliver},
            {&cone, &other, bop::Operation::Difference, sliver},
            {&other, &cone, bop::Operation::Difference, sliver},
            {&cone, &other, bop::Operation::Xor, 2 * sliver}
        }) {
        const BRep* a = std::get<0>(pair);
        const BRep* b = std::get<1>(pair);
        const bop::Operation operation = std::get<2>(pair);
        const double expected = std::get<3>(pair);
        bop::Report report;
        const BRep result = bop::apply(
            *a,
            *b,
            operation,
            1e-7,
            &report
        );

        MINI_CHECK(report.failure.empty());
        MINI_CHECK(brep_check::check(result).valid());
        MINI_CHECK(
            std::abs(brep_measure::volume(result, std::min(1e-5, 1e-6 / expected)) - expected) <
                1e-6
        );
    }
}

/// The NURBS of the balls must not close about one vertex of a huge tolerance.
MINI_TEST("BRep BOP", "Sphere Moved By Less Than A Micron") {
    const BRep ball = BRep::create_sphere(12.5);

    MINI_CHECK(honest(
        ball,
        8.728715609439697e-07,
        4.364357804719848e-07,
        -2.182178902359924e-07,
        bop::Operation::Intersection,
        ball.volume_exact(1e-7),
        1e-2
    ));
}

/// Two layers of one face are a closed shell with nothing in it to weigh.
MINI_TEST("BRep BOP", "Turned Cone Moved By Less Than A Micron") {
    const BRep cone = BRep::create_cone(10, 20).transformed(
        Xform::rotation(Vector(1, 2, 3), 50, true)
    );

    MINI_CHECK(honest(
        cone,
        0,
        -6e-7,
        8e-7,
        bop::Operation::ReverseDifference,
        2.7e-4,
        1e-4
    ));
}

/// A body and a far box with an edge looser than it is long.
static BRep with_loose_box(const BRep& body) {
    BRep both = bop::apply(
        body,
        moved(
            BRep::create_box(1, 1, 1),
            100,
            0,
            0
        ),
        bop::Operation::Union
    );
    both.m_edges.back().tolerance = 0.6;

    return both;
}

/// An operand that cannot be weighed excuses no result that is open or cannot be weighed.
MINI_TEST("BRep BOP", "Operand That Cannot Be Weighed") {
    const BRep ball = BRep::create_sphere(12.5);
    const BRep cone = BRep::create_cone(10, 20).transformed(
        Xform::rotation(Vector(1, 2, 3), 50, true)
    );

    MINI_CHECK(!with_loose_box(ball).is_solid());
    MINI_CHECK(!with_loose_box(cone).is_solid());
    MINI_CHECK(honest(
        with_loose_box(ball),
        moved(
            ball,
            8.728715609439697e-07,
            4.364357804719848e-07,
            -2.182178902359924e-07
        ),
        bop::Operation::Intersection,
        ball.volume_exact(1e-7),
        1e-2
    ));
    MINI_CHECK(honest(
        with_loose_box(cone),
        moved(
            cone,
            0,
            -6e-7,
            8e-7
        ),
        bop::Operation::ReverseDifference,
        2.7e-4,
        1e-4
    ));
}

/// PostTreatFF: sections that end on one seam a tolerance apart share their vertex.
MINI_TEST("BRep BOP", "Freeform Sphere Moved By A Hair") {
    MINI_CHECK(crescents(
        BRep::create_sphere(12.5).as_nurbs(false),
        1e-5,
        0,
        0,
        Tolerance::PI * 12.5 * 12.5 * 1e-5
    ));
}

/// A circle 1e-5 beside a pole turns within 1e-5 of its range, and the steps are halved there.
MINI_TEST("BRep BOP", "Projected Pcurve Beside A Pole") {
    const Surface ball = Surface::sphere(
        Point(0, 0, 0),
        Vector(0, 0, 1),
        Vector(1, 0, 0),
        12.5
    );
    const double half = Tolerance::HALF_PI;
    const Curve circle = Curve::circle(
        Point(1e-5, 0, 0),
        Vector(0, 1, 0),
        Vector(0, 0, 1),
        std::sqrt(12.5 * 12.5 - 1e-10),
        0.0,
        2 * half
    );
    const Curve pcurve = bop::project(
        circle,
        0.0,
        2 * half,
        ball
    );
    double worst = 0.0;

    for (double reach = half; reach > 1e-9; reach *= 0.7)
        for (double t : {half - reach, half + reach}) {
            const Point uv = pcurve.point_at(t);
            worst = std::max(worst, ball.point_at(uv[0], uv[1]).distance(circle.point_at(t)));
        }

    MINI_CHECK(worst < 1e-6);
}

/// A body with the poles of its faces held as loosely as a file may hold them.
BRep loose_poles(BRep body) {
    for (const BRepEdge& edge : body.m_edges)
        if (edge.degenerated)
            body.m_vertices[edge.start_vertex].tolerance = 3e-5;

    return body;
}

/// A sixth of a ball below z = 0.9 with half a drum tangent to it along the meridian x = 0.
BRep wedge_on_a_drum() {
    const Point low(0, 0, -1.5);
    const Point high(0, 0, 1.5);
    const BRep half = brep_sweep::face(
        {brep_sweep::arc(low, Point(0, -1.5, 0), high), Curve::line(high, low)}
    );
    const BRep wedge = brep_sweep::revolve(
        half,
        Point(0, 0, 0),
        Vector(0, 0, 1),
        Tolerance::PI / 3
    );
    const BRep round = bop::apply(
        wedge,
        brep_sweep::extrude(half, Vector(-2, 0, 0)),
        bop::Operation::Union
    );

    return bop::apply(
        round,
        moved(
            BRep::create_box(10, 10, 10),
            0,
            0,
            -4.1
        ),
        bop::Operation::Intersection
    );
}

/// TrimC3d, FillPaves: a meridian that ends 1e-5 beside a pole, within the vertex of both, enters
/// the pole where it leaves the vertex and cuts the degenerated edge there, in every pose.
MINI_TEST("BRep BOP", "Edge Ending Beside A Loose Pole") {
    const BRep round = wedge_on_a_drum();
    const double whole = round.volume_exact(1e-9);
    const std::array<Xform, 3> poses = {
        Xform::identity(),
        Xform::rotation_z(30, true),
        Xform::translation(1, 2, 3) * Xform::rotation_x(20, true)
    };

    MINI_CHECK(round.face_count() == 6);

    for (const BRep& body : {loose_poles(round), loose_poles(round.as_nurbs(false))})
        for (const Xform& pose : poses) {
            const BRep a = body.transformed(pose);
            const BRep b = body.transformed(pose * Xform::translation(1e-5, 0, 0));
            const bop::DS ds = bop::fill(a, b, 1e-7);
            int cut = 0;

            for (const bop::Edge& edge : ds.edges)
                if (edge.degenerated && edge.blocks.size() == 2)
                    ++cut;

            MINI_CHECK(cut == 1);

            for (bop::Operation operation : {bop::Operation::Union, bop::Operation::Intersection}) {
                bop::Report report;
                const BRep result = bop::apply(
                    a,
                    b,
                    operation,
                    1e-7,
                    &report
                );

                MINI_CHECK(report.solid);
                MINI_CHECK(report.failure.empty());
                MINI_CHECK(std::abs(result.volume_exact(1e-9) - whole) < 1e-4 * whole);
            }
        }
}

/// TrimC3d: a line that ends 1e-5 beside an apex, within its vertex, keeps down to the apex the
/// angle it has where it leaves the vertex, and stays within the vertex of the line there.
MINI_TEST("BRep BOP", "Projected Pcurve Entering A Loose Apex") {
    const BRep body = BRep::create_cone(1, 1);
    const Point apex(0, 0, 1);
    const double reach = 3e-5;
    const double out = std::sqrt(reach * reach - 1e-10);
    const Curve line = Curve::line(Point(0, 1e-5, 1), Point(1, 1e-5, 0));
    int cones = 0;

    for (const Surface& surface : body.m_surfaces) {
        if (surface.kind() != Surface::Kind::Cone)
            continue;

        const Curve pcurve = bop::project(
            line,
            0.0,
            1.0,
            surface,
            {bop::Pole{apex, reach, 0}, bop::Pole{}}
        );
        const double held = surface.closest_parameters(line.point_at(out)).first;
        const double free = surface.closest_parameters(line.point_at(0.0)).first;
        const Point uv = pcurve.point_at(0.0);
        double worst = 0.0;

        for (double t = 1.0; t > 1e-9; t *= 0.7) {
            const Point at = pcurve.point_at(t);
            worst = std::max(worst, surface.point_at(at[0], at[1]).distance(line.point_at(t)));
        }

        MINI_CHECK(std::abs(std::remainder(uv[0] - held, Tolerance::TWO_PI)) < 1e-6);
        MINI_CHECK(std::abs(std::remainder(free - held, Tolerance::TWO_PI)) > 1.0);
        MINI_CHECK(surface.point_at(uv[0], uv[1]).distance(apex) < reach);
        MINI_CHECK(worst < reach);
        ++cones;
    }

    MINI_CHECK(cones == 1);
}

/// A circle 4e-9 beside the pole keeps its angle there and cuts the quarter.
MINI_TEST("BRep BOP", "Quarter Ball Turned Beside Its Axis") {
    const BRep ball = quarter_ball(1.5);

    MINI_CHECK(turned_beside(ball, ball.volume_exact(1e-9) * 85 / 90));
}

/// SharedEdges: a section along two edges that bound both faces is no edge of its own.
MINI_TEST("BRep BOP", "Cusp Turned Beside Its Axis") {
    const double s = 1.5 * std::sqrt(0.5);
    const std::vector<Point> outline =
        {Point(0, -s, -s), Point(0, -2 * s, 0), Point(0, -2 * s, 3), Point(0, -s, 3)};
    const BRep half = brep_sweep::revolve(
        brep_sweep::face(brep_sweep::polygon(outline)),
        Point(0, 0, 0),
        Vector(0, 0, 1),
        Tolerance::PI
    );
    const BRep ring = bop::apply(half, quarter_ball(1.5), bop::Operation::Difference);

    MINI_CHECK(turned_beside(ring, ring.volume_exact(1e-9) - half.volume_exact(1e-9) / 36));
}

/// A cone turned just above its base crosses itself in a hyperbola that nearly reaches the seam.
MINI_TEST("BRep BOP", "Cone Turned Just Above Its Base") {
    const BRep cone = BRep::create_cone(1000, 875);
    const BRep turned = cone.transformed(
        Xform::translation(0, 0, 2e-5) * Xform::rotation_x(30, true) *
            Xform::translation(0, 0, -2e-5)
    );
    double volume = 0.0;

    for (bop::Operation operation : {bop::Operation::Intersection, bop::Operation::Difference}) {
        bop::Report report;
        const BRep part = bop::apply(
            cone,
            turned,
            operation,
            1e-7,
            &report
        );

        MINI_CHECK(report.solid);
        MINI_CHECK(report.failure.empty());
        MINI_CHECK(part.is_solid());
        MINI_CHECK(!part.is_freeform());

        volume += part.volume_exact(1e-9);
    }

    MINI_CHECK(std::abs(volume / cone.volume_exact(1e-9) - 1) < 1e-8);
}

/// A prism over an outline.
static BRep upright_prism(const std::vector<Point>& outline, double height) {
    return brep_sweep::extrude(
        brep_sweep::face(brep_sweep::polygon(outline)),
        Vector(0, 0, height)
    );
}

/// A piece that runs on where a shared edge turns away is no part of that edge.
MINI_TEST("BRep BOP", "Section Leaving An Edge Of Both Faces") {
    const double edge = 9e-4;
    const double sunk = 1 - std::sqrt(1 - 1e-6);

    for (double turn : {0.6, 0.9}) {
        BRep slab = upright_prism(
            {
                Point(0, edge, 0),
                Point(turn, edge, 0),
                Point(turn, -1, 0),
                Point(1, -1, 0),
                Point(1, 1, 0),
                Point(0, 1, 0)
            },
            -1
        );
        BRep log = bop::apply(
            BRep::create_cylinder(1, 1).transformed(
                Xform::translation(1, 0, 1 - sunk) * Xform::rotation_y(-90, true)
            ),
            upright_prism(
                {
                    Point(-1, edge, -1),
                    Point(turn, edge, -1),
                    Point(turn, -3, -1),
                    Point(-1, -3, -1)
                },
                4
            ),
            bop::Operation::Difference
        );

        for (BRep* body : {&slab, &log})
            for (BRepVertex& v : body->m_vertices)
                if (v.point.distance(Point(0, edge, 0)) < 1e-6)
                    v.tolerance = 2e-4;

        const bop::DS ds = bop::fill(slab, log, 1e-7);
        int held = 0;

        for (const bop::Face& f : ds.faces)
            for (int k : f.sc_blocks)
                if (ds.block_point(ds.blocks[k], 0.5).distance(Point(0.5, 1e-3, 0)) < 1e-6)
                    ++held;

        MINI_CHECK(held == 2);
    }
}

/// WireSplitter: only a vertex of a seam, closed or degenerated edge has places to tell apart.
MINI_TEST("BRep BOP", "Sections Meeting Beside A Pole") {
    bop::Region region;
    region.add_loop({Point(0, 0, 0), Point(4, 0, 0), Point(4, 1, 0), Point(0, 1, 0)});
    std::vector<bop::EdgeUse> uses{
        {0, 0, 1, segment(Point(0, 0, 0), Point(4, 0, 0)), false, false},
        {1, 1, 2, segment(Point(4, 0, 0), Point(4, 1, 0)), false, false},
        {2, 2, 3, segment(Point(4, 1, 0), Point(0, 1, 0)), false, false},
        {3, 3, 0, segment(Point(0, 1, 0), Point(0, 0, 0)), false, false},
        {4, 0, 4, segment(Point(0, 0, 0), Point(1, 0.9, 0)), false, true},
        {4, 4, 0, segment(Point(1, 0.9, 0), Point(0, 0, 0)), true, true},
        {5, 4, 1, segment(Point(3, 0.9, 0), Point(4, 0, 0)), false, true},
        {5, 1, 4, segment(Point(4, 0, 0), Point(3, 0.9, 0)), true, true}
    };
    std::vector<std::string> log;
    const std::vector<std::vector<std::vector<int>>> faces = bop::build_faces(uses, region, log);

    MINI_CHECK(log.empty());
    MINI_CHECK(faces.size() == 2);
    MINI_CHECK(faces[0][0].size() + faces[1][0].size() == 8);
}

/// A stretch of a circle about a point of the line v = 0.
static bop::Span round_end(double x, double radius, const std::array<double, 2>& range) {
    return bop::owned(
        Curve::circle(
            Point(x, 0, 0),
            Vector(1, 0, 0),
            Vector(0, 1, 0),
            radius,
            range[0],
            range[1]
        )
    );
}

/// Angle2D: of two arcs tangent at a vertex the one that bends more turns more.
MINI_TEST("BRep BOP", "Circle Touching Both Ends Of A Slot") {
    const double half = Tolerance::HALF_PI;
    const std::array<std::array<double, 2>, 2> gap{{{2e-7, 2e-7}, {2e-7, 2e-7}}};
    bop::Region region;
    region.add_loop({Point(-9, -9, 0), Point(9, -9, 0), Point(9, 9, 0), Point(-9, 9, 0)});
    std::vector<bop::EdgeUse> uses{
        {0, 0, 1, segment(Point(-9, -9, 0), Point(9, -9, 0)), false, false, gap},
        {1, 1, 2, segment(Point(9, -9, 0), Point(9, 9, 0)), false, false, gap},
        {2, 2, 3, segment(Point(9, 9, 0), Point(-9, 9, 0)), false, false, gap},
        {3, 3, 0, segment(Point(-9, 9, 0), Point(-9, -9, 0)), false, false, gap},
        {4, 4, 6, round_end(1, 1, {-half, 0}).reversed(), false, false, gap},
        {5, 6, 7, segment(Point(1, -1, 0), Point(-1, -1, 0)), false, false, gap},
        {6, 7, 5, round_end(-1, 1, {2 * half, 3 * half}).reversed(), false, false, gap},
        {7, 5, 8, round_end(-1, 1, {half, 2 * half}).reversed(), false, false, gap},
        {8, 8, 9, segment(Point(-1, 1, 0), Point(1, 1, 0)), false, false, gap},
        {9, 9, 4, round_end(1, 1, {0, half}).reversed(), false, false, gap},
        {10, 4, 5, round_end(0, 2, {0, 2 * half}), false, true, gap},
        {10, 5, 4, round_end(0, 2, {0, 2 * half}).reversed(), true, true, gap},
        {11, 5, 4, round_end(0, 2, {2 * half, 4 * half}), false, true, gap},
        {11, 4, 5, round_end(0, 2, {2 * half, 4 * half}).reversed(), true, true, gap}
    };
    std::vector<std::string> log;
    const std::vector<std::vector<std::vector<int>>> faces = bop::build_faces(uses, region, log);

    MINI_CHECK(log.empty());
    MINI_CHECK(faces.size() == 3);
    MINI_CHECK(faces[0].size() == 2);
    MINI_CHECK(faces[1].size() == 1);
    MINI_CHECK(faces[2].size() == 1);
}

/// A loop of 6e-12 is told from nothing by its own size, not by that of its face.
MINI_TEST("BRep BOP", "Corner Cut By A Hair") {
    const BRep box = BRep::create_box(10, 10, 10);
    const BRep slab = BRep::create_box(40, 40, 40)
        .transformed(
            Xform::translation(
                5 - 20 * std::cos(Tolerance::TO_RADIANS * 5) - 1e-6,
                5 - 20 * std::sin(Tolerance::TO_RADIANS * 5),
                0
            ) *
                Xform::rotation_z(5, true)
        );
    const std::array<std::pair<bop::Operation, int>, 3> operations = {
        {
            {bop::Operation::Intersection, 7},
            {bop::Operation::Difference, 5},
            {bop::Operation::Union, 10}
        }
    };

    for (const std::pair<bop::Operation, int>& expected : operations) {
        const bop::Operation operation = expected.first;
        const int faces = expected.second;
        bop::Report report;
        const BRep result = bop::apply(
            box,
            slab,
            operation,
            1e-7,
            &report
        );

        MINI_CHECK(report.solid);
        MINI_CHECK(report.failure.empty());
        MINI_CHECK(result.face_count() == faces);
    }
}

/// An outer shell that runs one edge four times is closed and holds its cavity.
MINI_TEST("BRep BOP", "Cavity Of A Body That Touches Itself") {
    const BRep hollow = bop::apply(
        BRep::create_box(4, 4, 4),
        BRep::create_box(2, 2, 2),
        bop::Operation::Difference
    );
    const BRep notch = BRep::create_box(2, 2, 1);
    bop::Report report;
    const BRep result = bop::apply(
        bop::apply(
            hollow,
            moved(
                notch,
                1,
                1,
                2
            ),
            bop::Operation::Difference
        ),
        moved(
            notch,
            -1,
            -1,
            2
        ),
        bop::Operation::Difference,
        0.0,
        &report
    );

    MINI_CHECK(report.solid);
    MINI_CHECK(report.failure.empty());
    MINI_CHECK(result.m_solids.size() == 1);
    MINI_CHECK(result.m_solids[0].shells.size() == 2);
    MINI_CHECK(std::abs(result.volume_exact() - (64 - 8 - 4)) < 1e-9);
}

/// A mirrored solid, or one of two solids inside out, is the body its skin bounds.
MINI_TEST("BRep BOP", "An Operand Inside Out Is The Body It Bounds") {
    const BRep box = BRep::create_box(2, 2, 2).transformed(Xform::translation(1.5, 0, 0));
    const BRep pair = bop::apply(
        BRep::create_box(4, 4, 4),
        BRep::create_box(1, 1, 1).transformed(Xform::translation(9, 0, 0)),
        bop::Operation::Union
    );
    std::vector<std::pair<BRep, double>> operands{
        {BRep::create_box(4, 4, 4).transformed(Xform::scale_xyz(1, -1, 1)), 0.0},
        {pair, 1.0},
        {pair, 1.0}
    };

    MINI_CHECK(operands[0].first.volume_exact() < 0.0);
    MINI_CHECK(pair.solid_count() == 2);

    for (int i : {0, 1})
        for (BRepRef& face : operands[i + 1].first.m_shells[pair.m_solids[i].shells[0].index].faces)
            face.orientation = brep_reverse(face.orientation);

    for (const std::pair<BRep, double>& operand : operands) {
        const BRep& a = operand.first;
        const double more = operand.second;

        for (const std::tuple<bop::Operation, bop::Operation, double>& expected :
            {
                std::tuple{bop::Operation::Union, bop::Operation::Union, 66.0 + more},
                std::tuple{bop::Operation::Intersection, bop::Operation::Intersection, 6.0},
                std::tuple{
                    bop::Operation::Difference,
                    bop::Operation::ReverseDifference,
                    58.0 + more
                },
                std::tuple{bop::Operation::ReverseDifference, bop::Operation::Difference, 2.0},
                std::tuple{bop::Operation::Xor, bop::Operation::Xor, 60.0 + more}
            }) {
            const bop::Operation operation = std::get<0>(expected);
            const bop::Operation swapped = std::get<1>(expected);
            const double volume = std::get<2>(expected);
            bop::Report report;
            const BRep result = bop::apply(
                a,
                box,
                operation,
                0.0,
                &report
            );

            MINI_CHECK(report.failure.empty());
            MINI_CHECK(result.is_solid());
            MINI_CHECK(std::abs(result.volume_exact() - volume) < 1e-9);

            const BRep other = bop::apply(
                box,
                a,
                swapped,
                0.0,
                &report
            );

            MINI_CHECK(report.failure.empty());
            MINI_CHECK(other.is_solid());
            MINI_CHECK(std::abs(other.volume_exact() - volume) < 1e-9);
        }
    }
}

/// An edge within tolerance for a part of its length touches once.
MINI_TEST("BRep BOP", "Narrow Bar Touches A Pipe From Inside") {
    BRep round = BRep::create_cylinder(2.29, 10);
    BRep pipe = BRep::create_cylinder(2.4, 20);
    round.transform(Xform::rotation(Vector(0, 0, 1), 100, true));
    pipe.transform(Xform::rotation(Vector(0, 0, 1), 80, true));
    const BRep bar = bop::apply(
        moved(
            round,
            0.11,
            0,
            5
        ),
        moved(
            BRep::create_pyramid(1.2, 12.5),
            2.4,
            0,
            5
        ),
        bop::Operation::Intersection
    );
    const double small = bar.volume_exact();
    const double whole = pipe.volume_exact();

    for (const std::tuple<bop::Operation, int, int, int, double>& expected :
        {
            std::tuple{bop::Operation::Intersection, 7, 15, 10, small},
            std::tuple{bop::Operation::Union, 3, 4, 4, whole},
            std::tuple{bop::Operation::ReverseDifference, 10, 18, 12, whole - small}
        }) {
        const bop::Operation op = std::get<0>(expected);
        const int faces = std::get<1>(expected);
        const int edges = std::get<2>(expected);
        const int vertices = std::get<3>(expected);
        const double volume = std::get<4>(expected);
        bop::Report report;
        const BRep result = bop::apply(
            bar,
            pipe,
            op,
            0.0,
            &report
        );

        MINI_CHECK(report.solid);
        MINI_CHECK(report.failure.empty());
        MINI_CHECK(result.face_count() == faces);
        MINI_CHECK(result.edge_count() == edges);
        MINI_CHECK(result.vertex_count() == vertices);
        MINI_CHECK(std::abs(result.volume_exact() - volume) < 1e-6);
    }
}

/// The height at s and q of the bilinear form of the parabola z = -x^2 / 2r.
static double blossom(double r, double s, double q) {
    return -s * q / (2 * r);
}

/// The outline at y of a slab whose flat top ends at s, where a parabola takes over.
static std::vector<Curve> slab_outline(double r, double s, double y) {
    const std::vector<Point> parabola = {
        Point(s, y, blossom(r, s, s)),
        Point((s + r) / 2, y, blossom(r, s, r)),
        Point(r, y, blossom(r, r, r))
    };

    return {
        Curve::line(Point(-2, y, -1), Point(-2, y, 0)),
        Curve::line(Point(-2, y, 0), Point(s, y, 0)),
        Curve(NurbsCurve::create(false, 2, parabola)),
        Curve::line(Point(r, y, -r / 2), Point(r, y, -1)),
        Curve::line(Point(r, y, -1), Point(-2, y, -1))
    };
}

/// The parabola swept along y, raised by h for y in 0.7 to 2.3 and lowered elsewhere.
static NurbsSurface waved_rounding(double r, double h) {
    const double lo = -0.1;
    const int n = 33;
    const std::array<double, 3> heights = {blossom(r, lo, lo), blossom(r, lo, r), blossom(r, r, r)};
    std::vector<Point> points;

    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < n; ++j) {
            double y = 0.0;

            for (int k = 1; k <= 3; ++k)
                y += std::clamp((j + k - 3.0) / (n - 3), 0.0, 1.0) * 2 - 1;

            double wave = -h;

            if (y > 0.7 && y < 2.3)
                wave = h;

            points.push_back(Point(lo + 0.5 * i * (r - lo), y, heights[i] + wave));
        }

    NurbsSurface round = NurbsSurface::create(
        false,
        false,
        2,
        3,
        3,
        n,
        points
    );
    round.set_domain(0, lo, r);
    round.set_domain(1, -3, 3);

    return round;
}

/// A slab rounded by a parabola that meets its top c + d y / 3 beside the parabola's crest.
static BRep rounded_slab(
    double r,
    double c,
    double d,
    double h = 0.0,
    double tolerance = 0.0
) {
    const BRep swept = brep_sweep::loft(slab_outline(r, c - d, -3), slab_outline(r, c + d, 3));
    BRep body = loosened(swept, tolerance);
    int round = 0;

    while (body.m_surfaces[round].kind() == Surface::Kind::Plane)
        ++round;

    body.m_surfaces[round] = Surface(waved_rounding(r, h));

    for (BRepEdge& e : body.m_edges)
        for (BRepCurveOnSurface& p : e.pcurves)
            if (p.surface_index == round) {
                const Point a = body.m_vertices[e.start_vertex].point;
                const Point b = body.m_vertices[e.end_vertex].point;
                const std::vector<Point> ends = {Point(a[0], a[1], 0), Point(b[0], b[1], 0)};
                p.curve_2d_index = static_cast<int>(body.m_curves_2d.size());
                p.range = {0.0, 0.0};
                body.m_curves_2d.push_back(NurbsCurve::create(false, 1, ends));
            }

    return body;
}

/// Of two branches of a section the one outside both faces does not hold the vertex of the edges.
MINI_TEST("BRep BOP", "Roundings Touch Where Their Edges Cross") {
    const BRep a = rounded_slab(0.5, 8e-6, 2.6e-4);

    for (double lift : {0.0, 1e-9, 4e-8}) {
        const BRep b = rounded_slab(0.5, 4e-6, -1.4e-4)
            .transformed(
                Xform::translation(0, 0, lift) * Xform::rotation_z(5.6, true)
            );

        for (const std::tuple<bop::Operation, int, int, int, double>& expected :
            {
                std::tuple{bop::Operation::Intersection, 12, 29, 19, 13.728851688},
                std::tuple{bop::Operation::Union, 32, 67, 37, 15.771148312},
                std::tuple{bop::Operation::Difference, 20, 41, 27, 1.021148312},
                std::tuple{bop::Operation::ReverseDifference, 20, 41, 27, 1.021148312},
                std::tuple{bop::Operation::Xor, 40, 71, 37, 2.042296624}
            }) {
            const bop::Operation op = std::get<0>(expected);
            const int faces = std::get<1>(expected);
            const int edges = std::get<2>(expected);
            const int vertices = std::get<3>(expected);
            const double volume = std::get<4>(expected);
            bop::Report report;
            const BRep result = bop::apply(
                a,
                b,
                op,
                1e-7,
                &report
            );

            MINI_CHECK(report.solid);
            MINI_CHECK(report.failure.empty());
            MINI_CHECK(result.face_count() == faces);
            MINI_CHECK(result.edge_count() == edges);
            MINI_CHECK(result.vertex_count() == vertices);
            MINI_CHECK(std::abs(result.volume_exact() - volume) < 1e-6);
        }
    }
}

/// A section over a rise lower than the tolerance is the rounding's own edge.
MINI_TEST("BRep BOP", "Piece Of A Section Beside The Edge It Touches") {
    const BRep a = rounded_slab(
        0.5,
        0,
        0,
        0,
        5e-7
    );
    const BRep b = rounded_slab(
        0.5,
        0,
        -2.8e-4,
        3e-7,
        5e-7
    )
        .transformed(Xform::rotation_z(30, true));
    const bop::DS ds = bop::fill(a, b, 1e-7);
    std::vector<int> held(ds.vertices.size(), 0);

    for (const bop::Section& c : ds.curves)
        for (const bop::Pave& p : c.paves)
            ++held[ds.real(p.vertex)];

    for (const bop::Face& f : ds.faces)
        for (int k : f.sc_blocks)
            MINI_CHECK(
                ds.blocks[k].curve < 0 || !ds.vertices[ds.real(ds.blocks[k].first.vertex)].joint ||
                    held[ds.real(ds.blocks[k].first.vertex)] > 1 ||
                    held[ds.real(ds.blocks[k].last.vertex)] > 1
            );

    for (const std::tuple<bop::Operation, int, int, int>& expected :
        {
            std::tuple{bop::Operation::Intersection, 10, 23, 15},
            std::tuple{bop::Operation::Union, 22, 47, 27},
            std::tuple{bop::Operation::Difference, 14, 29, 19},
            std::tuple{bop::Operation::ReverseDifference, 14, 29, 19}
        }) {
        const bop::Operation op = std::get<0>(expected);
        const int faces = std::get<1>(expected);
        const int edges = std::get<2>(expected);
        const int vertices = std::get<3>(expected);
        bop::Report report;
        const BRep result = bop::apply(
            a,
            b,
            op,
            1e-7,
            &report
        );

        MINI_CHECK(report.solid);
        MINI_CHECK(report.failure.empty());
        MINI_CHECK(result.face_count() == faces);
        MINI_CHECK(result.edge_count() == edges);
        MINI_CHECK(result.vertex_count() == vertices);
    }
}

/// ForceInterfEE: a vertex covers what its blocks lie apart at it, not a gape farther on.
MINI_TEST("BRep BOP", "Pocket Between Loose Mouths") {
    MINI_CHECK(
        lost_mouths(
            0.258363,
            0.008775,
            45,
            14,
            1e-9
        ) == 0
    );
    MINI_CHECK(
        lost_mouths(
            0.195229,
            0.01255,
            45,
            10,
            1e-9
        ) == 0
    );
}

/// FindBestSolution: edges that stay close from one crossing past the next meet in two vertices.
MINI_TEST("BRep BOP", "Loose Mouths Crossing Twice") {
    MINI_CHECK(
        lost_mouths(
            0.195229,
            0.041835,
            90,
            10,
            1e-4
        ) == 0
    );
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
    const BRep cross = BRep::create_cylinder(0.75, 4).transformed(
        Xform::translation(-2, 0, 3) * Xform::rotation_y(90, true)
    );
    const BRep bored = bop::apply(block, bore, bop::Operation::Difference);
    const BRep tight = bop::apply(bored, cross, bop::Operation::Difference);
    BRep loose = tight;
    int saddles = 0;

    for (int e = 0; e < loose.edge_count(); ++e) {
        BRepEdge& edge = loose.m_edges[e];
        const Curve saddle = loose.m_curves_3d[edge.curve_3d_index];
        const std::pair<double, double> range = loose.edge_range(e);
        const Point middle = saddle.point_at(0.5 * (range.first + range.second));

        if (saddle.kind() != Curve::Kind::Nurbs ||
            std::abs(std::hypot(middle[0], middle[1]) - 0.5) > 1e-4)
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

/// Two cuts that touch along an edge at a flat angle stay two solids.
MINI_TEST("BRep BOP", "Cuts Of A Symmetric Difference That Touch At A Flat Angle") {
    const BRep rod = BRep::create_cylinder(1, 100);
    const BRep thick = BRep::create_cylinder(2, 100).transformed(Xform::translation(-1.0001, 0, 0));
    bop::Report report;
    const BRep both = bop::apply(
        rod,
        thick,
        bop::Operation::Xor,
        1e-7,
        &report
    );

    MINI_CHECK(report.solid);
    MINI_CHECK(report.failure.empty());
    MINI_CHECK(both.solid_count() == 2);
    MINI_CHECK(bop::apply(rod, thick, bop::Operation::Difference).solid_count() == 1);
}

/// A cut beside an edge stated 0.22 loose is no part of that edge.
MINI_TEST("BRep BOP", "A Body Held More Loosely Than It Runs") {
    const BRep sound = BRep::create_box(10, 10, 10);
    const BRep ball = moved(
        BRep::create_sphere(1.89),
        0.26,
        3.39,
        5.06
    );
    BRep box = sound;

    for (BRepVertex& v : box.m_vertices)
        if (v.point[1] > 0 && v.point[2] > 0)
            v.tolerance = 0.22;

    for (BRepEdge& e : box.m_edges)
        e.tolerance = std::min(
            box.m_vertices[e.start_vertex].tolerance,
            box.m_vertices[e.end_vertex].tolerance
        );

    for (bop::Operation operation :
        {
            bop::Operation::Intersection,
            bop::Operation::Union,
            bop::Operation::Difference,
            bop::Operation::ReverseDifference
        }) {
        bop::Report report;
        const BRep result = bop::apply(
            box,
            ball,
            operation,
            1e-7,
            &report
        );
        const BRep right = bop::apply(
            sound,
            ball,
            operation,
            1e-7
        );

        MINI_CHECK(report.solid);
        MINI_CHECK(report.failure.empty());
        MINI_CHECK(result.face_count() == right.face_count());
        MINI_CHECK(std::abs(result.volume_exact() - right.volume_exact()) < 1e-9);
    }
}

/// An arc in the plane y = -22 about a centre on the line x = -z.
static Curve bar_round(
    double c,
    double r,
    double from,
    double to
) {
    return Curve::circle(
        Point(c, -22, -c),
        Vector(1, 0, 0),
        Vector(0, 0, 1),
        r,
        from,
        to
    );
}

/// A second piece of a section starts within a twentieth of a step of where the first ends.
MINI_TEST("BRep BOP", "Short Section Beside The End Of A Long One") {
    const double small = 0.0179;
    const double large = -0.00308;
    const double half = Tolerance::HALF_PI;
    const double slack = std::atan2(small, 11.08 - small);
    const double slip = std::atan2(-large, 11.08 - large);
    const BRep a = brep_sweep::extrude(
        brep_sweep::face({
            bar_round(
                small,
                std::hypot(11.08 - small, small),
                -half - slack,
                slack
            ),
            bar_round(
                large,
                std::hypot(11.08 - large, large),
                -slip,
                3 * half + slip
            )
        }),
        Vector(0, 44, 0)
    );
    const BRep b = a.transformed(
        Xform::translation(0, 0, -8.7474747) * Xform::rotation_x(30, true) *
            Xform::translation(0, 0, 8.7474747)
    );

    for (const std::pair<int, int>& pair : {std::pair{2, 3}, std::pair{3, 2}}) {
        const int f = pair.first;
        const int g = pair.second;
        double length = 0.0;

        const bop_ff::Result sections = bop_ff::intersect(
            a,
            f,
            b,
            g,
            1e-7
        );

        for (const bop_ff::Curve& c : sections.curves)
            length += c.curve.nurbs().length();

        MINI_CHECK(std::abs(length - 20.3539) < 1e-4);
    }

    const double whole = a.volume_exact();
    double common = 0.0;

    for (bop::Operation op :
        {
            bop::Operation::Intersection,
            bop::Operation::Union,
            bop::Operation::Difference,
            bop::Operation::ReverseDifference,
            bop::Operation::Xor
        }) {
        bop::Report report;
        const BRep result = bop::apply(
            a,
            b,
            op,
            1e-7,
            &report
        );

        MINI_CHECK(report.solid);
        MINI_CHECK(report.failure.empty());

        const double volume = result.volume_exact();

        if (op == bop::Operation::Intersection)
            common = volume;

        double expected = whole - common;

        if (op == bop::Operation::Intersection)
            expected = common;
        else if (op == bop::Operation::Union)
            expected = 2 * whole - common;
        else if (op == bop::Operation::Xor)
            expected = 2 * (whole - common);

        MINI_CHECK(std::abs(volume - expected) < 1e-4);
    }
}

/// An edge that ends 1e-9 short of a face has neither a root nor a touch there.
MINI_TEST("BRep BOP", "Edges Ending A Hair Short Of A Face") {
    const NurbsCurve top = arch_top();
    const Vector hair(0, -1e-9, 0);

    MINI_CHECK(noted_nothing(
        bar(NurbsCurve::create(false, 1, {top.point_at(0.3) + hair, top.point_at(0.6) + hair})),
        brep_sweep::extrude(arch(), Vector(0, 0, 3)),
        0.0
    ));
}

/// An edge on a face over a twentieth of its length touches it at no one place.
MINI_TEST("BRep BOP", "Edge Along A Face For A Short Stretch") {
    NurbsCurve top = arch_top();
    top.trim(0.15, 0.9);
    top.insert_nurbsknot(0.6, 1);
    top.insert_nurbsknot(0.64, 1);
    top.set_cv(0, top.get_cv(0) - Vector(0, 0.3, 0));
    top.set_cv(top.cv_count() - 1, top.get_cv(top.cv_count() - 1) - Vector(0, 0.3, 0));

    MINI_CHECK(noted_nothing(bar(top), brep_sweep::extrude(arch(), Vector(0, 0, 3)), 0.0));
}

/// At 1e7 the coordinates are 2e-9 apart, more than the exact search can do with.
MINI_TEST("BRep BOP", "Edges Through A Face Far From The Origin") {
    const BRep whole = brep_sweep::extrude(arch(), Vector(0, 0, 3));
    const BRep post = bar(NurbsCurve::create(false, 1, {Point(1, 6, 0), Point(-1, 6, 0)}));

    MINI_CHECK(noted_nothing(
        post,
        whole,
        bop::apply(post, whole, bop::Operation::Difference).volume_exact(1e-7),
        1e7
    ));
}

/// A bar just under an arch rises through it on a thousandth of its edge.
MINI_TEST("BRep BOP", "Edge Rising Through A Face On A Narrow Stretch") {
    const std::array<std::array<double, 4>, 5> rises = {
        {
            {1, 0.9, 5e-4, 0.06},
            {1, 0.9, 5e-4, 0.012},
            {1, 0.9, 2e-4, 0.024},
            {1, 0.62, 2e-4, 0.024},
            {60, 0.3, 5e-4, 3.6}
        }
    };

    for (const std::array<double, 4>& rise : rises) {
        const double size = rise[0];
        const double at = rise[1];
        const double width = rise[2];
        const double height = rise[3];
        NurbsCurve top = arch_top();
        top.transform(Xform::scale_xyz(size, size, 1));
        const BRep whole = brep_sweep::extrude(
            brep_sweep::face({Curve(top), Curve::line(top.point_at_end(), top.point_at_start())}),
            Vector(0, 0, 3)
        );
        top.transform(Xform::translation(0, -4e-7, 0));

        for (int k = -2; k <= 2; ++k)
            top.insert_nurbsknot(at + width * k, 1);

        NurbsCurve flat = top;
        flat.trim(0.05, 0.95);
        top.set_cv(4, top.get_cv(4) + Vector(0, height, 0));
        top.trim(0.05, 0.95);
        const double above = height * width * 60 * at * (1 - at) * size;

        MINI_CHECK(honest(
            bar(top, size * 0.5),
            whole,
            bop::Operation::Union,
            whole.volume_exact(1e-7) + above,
            0.1 * above + 5e-6
        ));

        const std::array<std::pair<bop::Operation, double>, 2> operations = {
            {
                {bop::Operation::Union, whole.volume_exact(1e-7) + above},
                {bop::Operation::Intersection, bar(flat, size * 0.5).volume_exact(1e-7)}
            }
        };

        for (const std::pair<bop::Operation, double>& expected : operations) {
            const bop::Operation operation = expected.first;
            const double volume = expected.second;
            bop::Report report;
            const BRep result = bop::apply(
                bar(top, size * 0.5),
                whole,
                operation,
                0.0,
                &report
            );

            MINI_CHECK(
                !report.failure.empty() ||
                    std::abs(result.volume_exact(1e-7) - volume) < 0.1 * above + 5e-6
            );
        }
    }
}

/// Edges drawn after one curve cross again and again and are up to 1e-5 apart in between.
MINI_TEST("BRep BOP", "Edges Weaving About Each Other") {
    NurbsCurve top = arch_top();

    for (int i = 1; i < 6; ++i)
        top.insert_nurbsknot(i / 6.0, 1);

    for (int i = 0; i < top.cv_count(); ++i) {
        double weave = -1e-5;

        if (i % 2)
            weave = 1e-5;

        top.set_cv(i, top.get_cv(i) + Vector(0, weave, 0));
    }

    top.trim(0.05, 0.95);
    const BRep whole = brep_sweep::extrude(arch(), Vector(0, 0, 3));
    const BRep slab = moved(
        bar(top),
        0,
        0,
        -1
    );
    const double volume = slab.volume_exact(1e-7);
    const std::array<std::tuple<bop::Operation, double, int>, 2> operations = {
        {
            {bop::Operation::Intersection, volume, 12},
            {bop::Operation::ReverseDifference, 108 - volume, 14}
        }
    };

    for (const std::tuple<bop::Operation, double, int>& row : operations) {
        const bop::Operation operation = std::get<0>(row);
        const double expected = std::get<1>(row);
        const int faces = std::get<2>(row);
        bop::Report report;
        const BRep result = bop::apply(
            slab,
            whole,
            operation,
            0.0,
            &report
        );

        MINI_CHECK(report.solid);
        MINI_CHECK(report.failure.empty());
        MINI_CHECK(report.log.empty());
        MINI_CHECK(result.face_count() == faces);
        MINI_CHECK(std::abs(result.volume_exact(1e-7) - expected) < 5e-5);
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
    const std::vector<Curve> outline =
        {arc, Curve::line(cvs.back(), corner), Curve::line(corner, cvs.front())};
    const BRep sheet = brep_sweep::face(outline);
    const BRep part = brep_sweep::extrude(sheet, Vector(0, 0, 4));
    const BRep turned = brep_sweep::extrude(sheet, Vector(0, -3, -4))
        .transformed(Xform::rotation_z(8, true));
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
                const double t = bop::parameter(
                    curve,
                    p,
                    other.t0,
                    other.t1
                );
                apart = std::max(apart, p.distance(curve.point_at(t)));
            }

            const bool first_made = ds.vertices[ds.real(block.first.vertex)].operand < 0;
            const bool last_made = ds.vertices[ds.real(block.last.vertex)].operand < 0;

            MINI_CHECK(
                !first_made || !last_made || apart > rim->tolerance + other.tolerance + ds.fuzzy
            );
        }
    }
}

/// An edge fitted to a face passes through it many times and lies on it all the same.
MINI_TEST("BRep BOP", "Edge Weaving About A Face It Lies On") {
    NurbsCurve top = arch_top();
    top.trim(0.15, 0.9);

    for (int k = 1; k < 40; ++k)
        top.insert_nurbsknot(0.15 + 0.75 * k / 40, 1);

    const int count = top.cv_count();
    const int first = static_cast<int>(0.17 * count);
    const int last = static_cast<int>(0.82 * count);
    BRep fitted = bar(top);

    for (Curve& edge : fitted.m_curves_3d) {
        if (edge.kind() != Curve::Kind::Nurbs || edge.nurbs().cv_count() != count)
            continue;

        NurbsCurve weaving = edge.nurbs();

        for (int k = 1; k + 1 < count; ++k) {
            double weave = 3e-7;

            if (k == first || k == last || k == last + 2)
                weave = 1.2e-6;

            if (k % 2 == 0)
                weave = -weave;

            weaving.set_cv(k, weaving.get_cv(k) + Vector(0, weave, 0));
        }

        edge = Curve(weaving);
    }

    bop::Report report;
    const BRep result = bop::apply(
        fitted,
        brep_sweep::extrude(arch(), Vector(0, 0, 3)),
        bop::Operation::Intersection,
        0.0,
        &report
    );

    MINI_CHECK(report.failure.empty());
    MINI_CHECK(result.face_count() == 6);
    MINI_CHECK(result.edge_count() == 12);
    MINI_CHECK(result.vertex_count() == 8);
}

/// The ruled surface between two curves of one knot vector.
static NurbsSurface ruled(const NurbsCurve& c0, const NurbsCurve& c1) {
    NurbsSurface s;
    s.create_raw(
        3,
        false,
        c0.order(),
        2,
        c0.cv_count(),
        2
    );
    s.m_nurbsknot[0] = c0.m_nurbsknot;
    s.m_nurbsknot[1] = {0.0, 1.0};

    for (int i = 0; i < c0.cv_count(); ++i) {
        s.set_cv(i, 0, c0.get_cv(i));
        s.set_cv(i, 1, c1.get_cv(i));
    }

    return s;
}

/// A curve moved by a vector.
static NurbsCurve shifted(NurbsCurve c, const Vector& d) {
    c.transform(Xform::translation(d[0], d[1], d[2]));

    return c;
}

/// The rim of a hawse bridge weaves about the bore it was fitted to, which is cut all along it.
MINI_TEST("BRep BOP", "Section Walk Ending On An Edge That Weaves About The Other Face") {
    const std::array<double, 21> knots = {
        0.0028552414484220002, 0.003010337667828,     0.0031654338872329998, 0.003320530106638,
        0.0034756263260439998, 0.0036307225454490001, 0.0037858187648539998, 0.003940914984259,
        0.0040184630939620004, 0.0040960112036649999, 0.0041735593133670002, 0.0042511074230699997,
        0.004328655532773,     0.0044062036424750003, 0.0045612998618810002, 0.0047163960812859999,
        0.0047939441909890003, 0.0048714923006909997, 0.0050265885200970004, 0.0051816847395020002,
        0.005336780958907
    };
    const std::array<std::array<double, 3>, 42> cvs = {
        {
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
            {25.187551847868001, -3.3751185898910001, 19.609752163806998}
        }
    };
    NurbsCurve rim(
        3,
        false,
        4,
        42
    );
    rim.m_nurbsknot.clear();

    for (size_t i = 0; i < knots.size(); ++i) {
        int times = 2;

        if (i == 0 || i + 1 == knots.size())
            times = 3;

        rim.m_nurbsknot.insert(rim.m_nurbsknot.end(), times, knots[i]);
    }

    for (int i = 0; i < 42; ++i)
        rim.set_cv(i, Point(cvs[i][0], cvs[i][1], cvs[i][2]));

    const Vector up(-0.8616206572830516, 0, 2.8736057215531713);
    const Vector in(0, 1, 0);
    const NurbsSurface wall = ruled(rim, shifted(rim, up));
    std::vector<BRep> sheets = {
        brep_sew::face(wall, 1e-6),
        brep_sew::face(ruled(shifted(rim, in), shifted(rim, in + up)), 1e-6),
        brep_sew::face(ruled(rim, shifted(rim, in)), 1e-6),
        brep_sew::face(ruled(shifted(rim, up), shifted(rim, up + in)), 1e-6)
    };

    for (double u : {knots.front(), knots.back()}) {
        const NurbsCurve rail = wall.iso_curve(1, u);
        sheets.push_back(brep_sew::face(ruled(rail, shifted(rail, in)), 1e-6));
    }

    const BRep bridge = brep_sew::solid(sheets, 1e-5);
    const Vector axis(0.7071067811866493, -0.6984011233336535, -0.11061587104094556);
    const Vector origin = Vector(24.198656672801327, -4.574626653109219, 20.86803163687767) -
        axis * 3.0;
    BRep bore = BRep::create_cylinder(2.0, 6.0);
    bore.transform(Xform::rotation(Vector(0, 0, 1).cross(axis).normalized(), std::acos(axis[2])));
    bore.transform(Xform::translation(origin[0], origin[1], origin[2]));
    std::array<double, 3> volumes{};

    for (bop::Operation operation :
        {bop::Operation::Union, bop::Operation::Intersection, bop::Operation::Difference}) {
        bop::Report report;
        const BRep result = bop::apply(
            bridge,
            bore,
            operation,
            0.0,
            &report
        );

        MINI_CHECK(report.failure.empty());
        MINI_CHECK(report.solid);

        volumes[static_cast<int>(operation)] = result.volume_exact(1e-7);
    }

    const double whole = bore.volume_exact(1e-7);
    const double part = bridge.volume_exact(1e-7);
    const double outside = volumes[static_cast<int>(bop::Operation::Difference)];

    MINI_CHECK(outside > 0.3);
    MINI_CHECK(outside < 0.4);
    MINI_CHECK(std::abs(volumes[static_cast<int>(bop::Operation::Union)] - whole - outside) < 1e-5);
    MINI_CHECK(
        std::abs(volumes[static_cast<int>(bop::Operation::Intersection)] - part + outside) < 1e-5
    );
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
                Tolerance::HALF_PI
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

/// What rises off an arch by a few tolerances is cut off, or the operation fails.
MINI_TEST("BRep BOP", "Edge Rising A Few Tolerances Off A Face It Lies On") {
    const BRep whole = brep_sweep::extrude(arch(), Vector(0, 0, 3));
    const NurbsCurve flat = arch_top();

    for (double under : {0.0, 1e-7})
        for (double tolerances : {2, 5, 20, 50, 110, 200})
            for (double width : {0.0005, 0.005, 0.03}) {
                NurbsCurve top = arch_top();

                for (int k = -2; k <= 2; ++k)
                    top.insert_nurbsknot(0.6 + width * k, 1);

                top.set_cv(4, top.get_cv(4) + Vector(0, 1.5 * tolerances * 2e-7, 0));
                double sliver = 0.0;

                for (int i = 0; i < 1000; ++i) {
                    const double t = 0.6 + width * (0.004 * i - 1.998);
                    sliver += std::max(0.0, top.point_at(t)[1] - flat.point_at(t)[1] - under) * 60 *
                        t * (1 - t) * 0.004 * width;
                }

                top.transform(Xform::translation(0, -under, 0));
                top.trim(0.15, 0.9);

                for (bop::Operation operation :
                    {bop::Operation::Difference, bop::Operation::Intersection}) {
                    bop::Report report;
                    const BRep result = bop::apply(
                        bar(top),
                        whole,
                        operation,
                        0.0,
                        &report
                    );
                    double cut = -1.0;

                    try {
                        if (operation == bop::Operation::Intersection)
                            cut = bar(top).volume_exact(1e-9) - result.volume_exact(1e-9);
                        else if (result.face_count() > 0)
                            cut = result.volume_exact(1e-9);
                        else
                            cut = 0.0;
                    } catch (const std::exception&) {
                    }

                    MINI_CHECK(!report.failure.empty() || std::abs(cut - sliver) < 0.5 * sliver);
                }
            }
}

/// The vertex of a crossing covers two links along a seam, one shorter than 1e-5 and one longer.
MINI_TEST("BRep BOP", "Grooved Rings Touching Where Their Sections Cross") {
    const Point p(-5.41, 0, 54.38);
    const Point q(5.41, 0, 54.38);
    const Point r(5.41, 0, 20);
    const Point s(-5.41, 0, 20);
    const BRep profile = brep_sweep::face({
        brep_sweep::arc(p, Point(0, 0, 48.97), q),
        Curve::line(q, r),
        Curve::line(r, s),
        Curve::line(s, p)
    });
    const BRep ring = brep_sweep::revolve(profile, Point(0, 0, 0), Vector(1, 0, 0));

    for (double turn : {4.419999999999997, 4.469999999999996, 4.479999999999996}) {
        const BRep other = ring.transformed(Xform::rotation_z(turn, true));
        double sum = 0.0;

        for (bop::Operation operation : {bop::Operation::Intersection, bop::Operation::Union}) {
            bop::Report report;
            sum += bop::apply(
                ring,
                other,
                operation,
                1e-7,
                &report
            )
                .volume_exact();

            MINI_CHECK(report.solid);
            MINI_CHECK(report.failure.empty());
            MINI_CHECK(report.log.empty());
        }

        MINI_CHECK(std::abs(sum - 2 * ring.volume_exact()) < 1e-3);
    }
}

/// A point of the circle of radius 6.5 in the plane x = -115.
static Point round_point(double degrees) {
    const double angle = degrees * Tolerance::TO_RADIANS;

    return Point(-115, 6.5 * std::cos(angle), 6.5 * std::sin(angle));
}

/// Rims of bars that are one are one as well, not cut where they leave the tolerance.
MINI_TEST("BRep BOP", "Bar Turned And Tilted By A Hair") {
    const BRep bar = brep_sweep::extrude(
        brep_sweep::face({
            brep_sweep::arc(round_point(0), round_point(50), round_point(105)),
            brep_sweep::arc(round_point(105), round_point(200), round_point(288)),
            brep_sweep::arc(round_point(288), round_point(320), round_point(0))
        }),
        Vector(230, 0, 0)
    );

    for (double gap : {3.1e-7, 3.2e-7, 3.3e-7}) {
        const BRep other = bar.transformed(Xform::rotation_x(30, true))
            .transformed(Xform::rotation_y(gap / 115));

        for (bop::Operation operation :
            {
                bop::Operation::Intersection,
                bop::Operation::Union,
                bop::Operation::Difference,
                bop::Operation::ReverseDifference
            }) {
            const bool whole = operation == bop::Operation::Intersection ||
                operation == bop::Operation::Union;
            int faces = 0;

            if (whole)
                faces = 8;

            bop::Report report;
            const BRep result = bop::apply(
                bar,
                other,
                operation,
                1e-7,
                &report
            );

            MINI_CHECK(report.failure.empty());
            MINI_CHECK(report.log.empty());
            MINI_CHECK(result.face_count() == faces);
            MINI_CHECK(
                !whole || std::abs(result.volume_exact(1e-3) - bar.volume_exact(1e-3)) < 0.02
            );
        }
    }
}

/// A lens 2e-4 deep that starts past a loose edge is cut out or refused, never passed over.
MINI_TEST("BRep BOP", "A Loop That Starts Past A Loose Edge") {
    BRep wedge = bop::apply(
        BRep::create_box(4, 4, 1).transformed(Xform::translation(0, 0, -0.5)),
        BRep::create_box(8, 8, 2).transformed(
            Xform::rotation_z(45, true) * Xform::translation(4, 0, 0)
        ),
        bop::Operation::Difference
    );

    for (BRepEdge& e : wedge.m_edges) {
        const BRepVertex& p = wedge.m_vertices[e.start_vertex];
        const BRepVertex& q = wedge.m_vertices[e.end_vertex];

        if (std::min(p.point[2], q.point[2]) < -1e-9 ||
            std::max(std::abs(p.point[0] + p.point[1]), std::abs(q.point[0] + q.point[1])) > 1e-9)
            continue;

        e.curve_3d_index = wedge.add_curve_3d(
            Curve(NurbsCurve::create(false, 2, {p.point, Point(0, 0, -1e-3), q.point}))
        );
        e.range = {0.0, 0.0};
        hold(wedge, e, 5.1e-4);
    }

    const double whole = wedge.volume_exact(1e-9);

    for (double turn : {30.0, 75.0}) {
        const Xform place = Xform::translation(0.005, 0, 1 - 2e-4) * Xform::rotation_z(turn, true);
        const Xform squeeze = place * Xform::scale_xyz(1.3, 0.8, 1);
        const BRep egg = BRep::create_sphere(1).transformed(
            squeeze * Xform::rotation_x(90, true) * Xform::rotation_z(40, true)
        );
        const double other = egg.volume_exact(1e-9);
        const std::array<double, 5> apart = {0.0, whole + other, whole, other, whole + other};
        const std::array<bop::Operation, 5> operations = {
            bop::Operation::Intersection,
            bop::Operation::Union,
            bop::Operation::Difference,
            bop::Operation::ReverseDifference,
            bop::Operation::Xor
        };

        for (size_t k = 0; k < 5; ++k) {
            bop::Report report;
            const BRep result = bop::apply(
                wedge,
                egg,
                operations[k],
                1e-7,
                &report
            );

            if (!report.failure.empty())
                continue;

            MINI_CHECK(result.face_count() > 0);
            MINI_CHECK(std::abs(result.volume_exact(1e-9) - apart[k]) > 1e-9);
        }
    }
}

/// An upright cylinder over one closed circle.
static BRep upright_rod(double radius, double from, double height) {
    const Curve circle = Curve::circle(
        Point(0, 0, from),
        Vector(1, 0, 0),
        Vector(0, 1, 0),
        radius
    );

    return brep_sweep::extrude(brep_sweep::face({circle}), Vector(0, 0, height));
}

/// Bodies moved within their tolerances and the fuzzy value are one, though their boxes part.
MINI_TEST("BRep BOP", "Bodies Moved Within The Fuzzy Value") {
    const BRep rod = upright_rod(6.5, 0, 23);
    const BRep tube = bop::apply(
        rod,
        upright_rod(4, -1, 25),
        bop::Operation::Difference,
        1e-7
    );

    for (double gap : {2.1e-7, 2.5e-7, 2.9e-7})
        for (bop::Operation operation :
            {
                bop::Operation::Intersection,
                bop::Operation::Union,
                bop::Operation::Difference,
                bop::Operation::ReverseDifference
            }) {
            const bool whole = operation == bop::Operation::Intersection ||
                operation == bop::Operation::Union;

            for (const std::pair<const BRep*, Vector>& pair :
                {std::pair(&rod, Vector(-gap, 0, 0)), std::pair(&tube, Vector(0, 0, gap))}) {
                const BRep* body = pair.first;
                const Vector& move = pair.second;
                int faces = 0;

                if (whole)
                    faces = body->face_count() + 1;

                if (whole && body == &tube)
                    ++faces;

                bop::Report report;
                const BRep result = bop::apply(
                    *body,
                    body->transformed(
                        Xform::translation(move[0], move[1], move[2]) * Xform::rotation_z(30, true)
                    ),
                    operation,
                    1e-7,
                    &report
                );

                MINI_CHECK(report.failure.empty());
                MINI_CHECK(report.log.empty());
                MINI_CHECK(result.face_count() == faces);
            }
        }
}

/// An upright bar that flares by a hair within its last twentieth.
static BRep flared_bar(double flare) {
    std::vector<Point> poles;

    for (double z : {0.0, 50.0, 340.0 / 3, 558.5 / 3, 638.5 / 3, 678.5 / 3})
        poles.push_back(Point(6.5, 0, z));

    poles.push_back(Point(6.5 + flare, 0, 230));
    Curve side = Curve::line(poles.front(), poles.back());

    if (flare > 0)
        side = Curve(
            NurbsCurve::create_from_parameters(
                poles,
                std::vector<double>(7, 1.0),
                {0, 150, 190, 218.5, 230},
                {4, 1, 1, 1, 4},
                3
            )
        );

    const Point o(0, 0, 0);
    const Point top(0, 0, 230);
    const std::vector<Curve> outline =
        {Curve::line(o, poles.front()), side, Curve::line(poles.back(), top), Curve::line(top, o)};

    return brep_sweep::revolve(brep_sweep::face(outline), o, Vector(0, 0, 1));
}

/// Up to a fifth over the tolerance two rims are one; past it a sliver or a refusal is right.
MINI_TEST("BRep BOP", "Flared Bar Beside A Straight One") {
    const double whole = flared_bar(0).volume_exact(1e-3);

    for (const std::pair<double, double>& placement :
        {
            std::pair(1e-7, 2.2e-7),
            std::pair(1.5e-7, 2e-7),
            std::pair(2e-7, 1.5e-7),
            std::pair(2.5e-7, 1e-7),
            std::pair(2e-7, 1.7e-7),
            std::pair(2.9e-7, 0.8e-7)
        }) {
        const double shift = placement.first;
        const double flare = placement.second;
        const bool one = shift + flare < 1.2 * 3e-7;
        const BRep wide = flared_bar(flare);
        const BRep other = flared_bar(0).transformed(
            Xform::translation(-shift, 0, 0) * Xform::rotation_z(30, true)
        );

        for (bop::Operation operation :
            {
                bop::Operation::Intersection,
                bop::Operation::Union,
                bop::Operation::Difference,
                bop::Operation::ReverseDifference
            }) {
            const bool common = operation == bop::Operation::Intersection ||
                operation == bop::Operation::Union;

            if (!one && operation != bop::Operation::Union &&
                operation != bop::Operation::Difference)
                continue;

            bop::Report report;
            const BRep result = bop::apply(
                wide,
                other,
                operation,
                1e-7,
                &report
            );
            double sliver = 0.0;
            int faces = 0;

            if (!one)
                sliver = Tolerance::TWO_PI * 6.5 * flare * 11.5 / 4;

            if (common)
                faces = 4;

            MINI_CHECK(!one || report.failure.empty());
            MINI_CHECK(!one || report.log.empty());
            MINI_CHECK(!one || result.face_count() == faces);

            if (!report.failure.empty())
                continue;

            const double volume = result.volume_exact(1e-3);

            MINI_CHECK(!common || std::abs(volume - whole) < 1e-3);
            MINI_CHECK(common || std::abs(volume - sliver) <= 0.01 * sliver);
        }
    }
}

/// A rim ten times as loose loses no face, and the pose cut 0.057 short of a wall is refused.
MINI_TEST("BRep BOP", "Boxes With A Cap Off Its Rim") {
    const double loose = 0.002;
    BRep box = BRep::create_box(1, 1, 1);

    for (const BRepFace& f : box.m_faces) {
        Surface& s = box.m_surfaces[f.surface_index];

        if (s.distance(Point(0, 0, 0.5)) < 1e-9)
            s = s.transformed(Xform::translation(0, 0, loose));
    }

    box.update_tolerances();

    MINI_CHECK(box.is_valid());

    const double whole = box.volume_exact(1e-6);

    for (const std::array<int, 3>& entry :
        {std::array{1, 5, 0}, std::array{1, 6, 0}, std::array{2, 2, 1}}) {
        const int z = entry[0];
        const int x = entry[1];
        const int y = entry[2];
        const BRep turned = box.transformed(
            Xform::rotation_z(z, true) * Xform::rotation_x(x, true) * Xform::rotation_y(y, true)
        );
        std::array<double, 3> volume{};
        bool refused = false;
        std::array<bop::Operation, 3> operations{
            bop::Operation::Intersection,
            bop::Operation::Difference,
            bop::Operation::Union
        };

        for (size_t k = 0; k < 3; ++k) {
            bop::Report report;
            const BRep result = bop::apply(
                box,
                turned,
                operations[k],
                0.0,
                &report
            );

            refused = refused || !report.failure.empty();

            if (refused)
                continue;

            MINI_CHECK(report.solid);
            MINI_CHECK(k > 0 || result.face_count() == 12);

            volume[k] = result.volume_exact(1e-6);
        }

        MINI_CHECK(!refused || z == 2);
        MINI_CHECK(refused || std::abs(volume[0] + volume[1] - whole) < 1e-5);
        MINI_CHECK(refused || std::abs(volume[2] - volume[1] - whole) < 1e-5);
    }
}

MINI_TEST("BRep BOP", "Body Running Through Itself Turned In Itself") {
    const std::vector<Point> corners = {
        Point(0, 0, 0),
        Point(5, 0, 0),
        Point(5, 0, 5),
        Point(2, 0, 5),
        Point(6, 0, 3),
        Point(6, 0, 8),
        Point(0, 0, 8),
        Point(0, 0, 0)
    };
    const Polyline contour(corners);
    const BRep profile = BRep::from_polylines({contour});
    const BRep body = brep_sweep::revolve(profile, {0, 0, 0}, {0, 0, 1});
    const BRep turned = body.transformed(Xform::rotation_z(30, true));

    for (bop::Operation operation :
        {bop::Operation::Difference, bop::Operation::ReverseDifference, bop::Operation::Xor}) {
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

/// Rims that weave about each other hold one vertex for each stretch they share.
MINI_TEST("BRep BOP", "Round Body Turned In Itself") {
    for (const std::pair<double, double>& entry : {std::pair{1e-6, 20.0}, std::pair{4e-6, 5.0}}) {
        const double out = entry.first;
        const double turn = entry.second;
        const BRep a = BRep::create_cylinder(1, 4).transformed(
            Xform::scale_xyz(1 + out, 1 - out, 1)
        );
        const BRep b = a.transformed(Xform::rotation_z(turn, true));

        for (bop::Operation operation :
            {
                bop::Operation::Intersection,
                bop::Operation::Union,
                bop::Operation::Difference,
                bop::Operation::ReverseDifference,
                bop::Operation::Xor
            }) {
            const bool body = operation == bop::Operation::Intersection ||
                operation == bop::Operation::Union;
            int faces = 0;

            if (body)
                faces = 4;

            bop::Report report;
            const BRep result = bop::apply(
                a,
                b,
                operation,
                1e-7,
                &report
            );

            MINI_CHECK(report.failure.empty());
            MINI_CHECK(result.face_count() == faces);
            MINI_CHECK(!body || std::abs(result.volume_exact() - a.volume_exact()) < 1e-5);
        }
    }
}

/// Every edge of a wire is sampled up to its last point.
MINI_TEST("BRep BOP", "A Pcurve Beside The Next Keeps Its End") {
    BRep box = BRep::create_box(1, 1, 1);
    const BRepRef use = box.wire_edges(box.m_faces[0].wires[0])[0];
    const bop::Span span = bop::pcurve_span(
        box,
        use.index,
        0,
        use.orientation
    );
    const bool back = use.orientation == BRepOrientation::Reversed;
    Point p0 = span.at(0.0);
    Point p1 = span.at(1.0);

    if (back)
        std::swap(p0, p1);

    const Vector along = p1 - p0;
    const Point middle = p0 + along * 0.5;
    const Point late = p0 + along * (15.0 / 16.0);
    Vector out = Vector(along[1], -along[0], 0) * (1.0 / along.magnitude());

    if (bop::face_region(box, 0, 1e-7).state(middle + out * 1e-2) == 1)
        out = out * -1.0;

    const double d = 1e-3;
    std::vector<Point> ends = {p0 + out * d, p1 + out * d};

    if (back)
        std::swap(ends[0], ends[1]);

    for (BRepCurveOnSurface& pc : box.m_edges[use.index].pcurves)
        if (pc.surface_index == box.m_faces[0].surface_index) {
            pc.curve_2d_index = box.add_curve_2d(Curve2d(NurbsCurve::create(false, 1, ends)));
            pc.range = {0.0, 0.0};
        }

    const bop::Region region = bop::face_region(box, 0, 1e-7);

    MINI_CHECK(region.state(middle - out * 1e-2) == 1);
    MINI_CHECK(region.state(late + out * (0.75 * d)) == 1);
    MINI_CHECK(region.state(late + out * (2 * d)) == -1);
}

/// An uncut face over a bow tie stays one face.
MINI_TEST("BRep BOP", "A Face That Runs Through Its Own Vertex Twice") {
    const Point o(0, 0, 0);
    const Point p(2, -1, 0);
    const Point q(2, 1, 0);
    const Point r(-2, 1, 0);
    const Point s(-2, -1, 0);
    const BRep bow = brep_sweep::extrude(
        brep_sweep::face({
            Curve::line(o, p),
            Curve::line(p, q),
            Curve::line(q, o),
            Curve::line(o, r),
            Curve::line(r, s),
            Curve::line(s, o)
        }),
        Vector(0, 0, 1)
    );
    const BRep box = BRep::create_box(6, 4, 1).transformed(Xform::translation(0.3, 0.2, -0.3));
    const std::array<int, 4> faces{9, 13, 9, 13};

    for (bop::Operation operation :
        {
            bop::Operation::Intersection,
            bop::Operation::Union,
            bop::Operation::Difference,
            bop::Operation::ReverseDifference
        }) {
        bop::Report report;
        const BRep result = bop::apply(
            bow,
            box,
            operation,
            0.0,
            &report
        );

        MINI_CHECK(report.solid);
        MINI_CHECK(report.failure.empty());
        MINI_CHECK(result.face_count() == faces[static_cast<int>(operation)]);
    }
}

/// RemovePaveBlocks: a circle closed on its vertex from the start is no micro edge.
MINI_TEST("BRep BOP", "A Cap Bounded By A Circle Within Its Vertex's Tolerance") {
    BRep rod = BRep::create_cylinder(0.02, 10);

    for (BRepVertex& v : rod.m_vertices)
        v.tolerance = 0.05;

    bop::Report report;
    const BRep result = bop::apply(
        rod,
        moved(
            BRep::create_box(6, 6, 7),
            0,
            0,
            8.5
        ),
        bop::Operation::Difference,
        0.0,
        &report
    );

    MINI_CHECK(report.solid);
    MINI_CHECK(report.failure.empty());
    MINI_CHECK(result.face_count() == 3);
    MINI_CHECK(report.solid);
    MINI_CHECK(std::abs(brep_measure::volume(result) - 5.0 * Tolerance::PI * 0.02 * 0.02) < 1e-12);
}

/// TreatNewVertices: crossings 2e-4 apart, within half their common range, are one vertex.
MINI_TEST("BRep BOP", "Edge Crossings Of Lines And Planes Fuse Across Their Reach") {
    const double drop = 1.74e-5;
    const std::array<Point, 10> p{
        Point(-20, -14, -1),
        Point(-20, -5, -1),
        Point(-20, -5, 0),
        Point(-20, -8.5, 0),
        Point(-20, -9, 0.5),
        Point(-20, -9, 2),
        Point(-20, -10, 2),
        Point(-20, -10, 0.5 - drop),
        Point(-20, -10.5, 0),
        Point(-20, -14, 0)
    };
    std::vector<Curve> ring;

    for (size_t i = 0; i < p.size(); ++i)
        ring.push_back(Curve::line(p[i], p[(i + 1) % p.size()]));

    BRep bar = brep_sweep::extrude(brep_sweep::face(ring), Vector(40, 0, 0));

    for (BRepEdge& e : bar.m_edges) {
        const Point& a = bar.m_vertices[e.start_vertex].point;
        const Point& b = bar.m_vertices[e.end_vertex].point;

        if (std::abs(a[1] + 10) < 1e-6 && std::abs(b[1] + 10) < 1e-6 &&
            std::abs(a[2] - 0.5) < 1e-4 && std::abs(b[2] - 0.5) < 1e-4)
            e.tolerance = 1.25e-5;
    }

    bar.update_tolerances();

    MINI_CHECK(bar.is_valid());

    const BRep turned = bar.transformed(Xform::rotation_z(5, true));
    const std::array<std::array<int, 3>, 5> expected{
        {{22, 52, 32}, {46, 106, 62}, {30, 68, 44}, {30, 68, 44}, {60, 120, 64}}
    };

    for (bop::Operation op :
        {
            bop::Operation::Intersection,
            bop::Operation::Union,
            bop::Operation::Difference,
            bop::Operation::ReverseDifference,
            bop::Operation::Xor
        }) {
        bop::Report report;
        const BRep r = bop::apply(
            bar,
            turned,
            op,
            1e-7,
            &report
        );
        const std::array<int, 3>& exp = expected[static_cast<int>(op)];

        MINI_CHECK(report.solid);
        MINI_CHECK(report.failure.empty());
        MINI_CHECK(r.face_count() == exp[0]);
        MINI_CHECK(r.edge_count() == exp[1]);
        MINI_CHECK(r.vertex_count() == exp[2]);
    }
}

/// PutBoundPaveOnCurve adds no vertex on arcs whose crossing their corner already holds.
MINI_TEST("BRep BOP", "Fillet Bowing Within Its Edge Tolerance Past A Coplanar Wall") {
    const double r = std::hypot(25.0, 0.008);
    const double zc = 45.008;
    const double zt = zc + r;
    const double t1 = Tolerance::HALF_PI + std::atan2(0.008, 25.0);
    const Point p0(10, 0, 0);
    const Point p1(40, 0, 0);
    const Point p2(40, 0, zt);
    const Point p3(35, 0, zt);
    const Point p4(10, 0, 45);
    const Curve arc = Curve::circle(
        Point(35, 0, zc),
        Vector(0, 0, 1),
        Vector(-1, 0, 0),
        r,
        0.0,
        t1
    );
    BRep body = brep_sweep::extrude(
        brep_sweep::face({
            Curve::line(p0, p1),
            Curve::line(p1, p2),
            Curve::line(p2, p3),
            arc,
            Curve::line(p4, p0)
        }),
        Vector(0, 20, 0)
    );

    for (size_t i = 0; i < body.m_edges.size(); ++i)
        if (body.edge_curve(static_cast<int>(i)).kind() == Curve::Kind::Circle)
            body.m_edges[i].tolerance = 1.3e-6;

    body.update_tolerances();

    MINI_CHECK(body.is_valid());

    const BRep box = moved(
        BRep::create_box(30, 40, 50),
        25,
        10,
        25
    );

    for (bop::Operation op :
        {
            bop::Operation::Intersection,
            bop::Operation::Union,
            bop::Operation::Difference,
            bop::Operation::ReverseDifference,
            bop::Operation::Xor
        }) {
        bop::Report report;
        const BRep res = bop::apply(
            body,
            box,
            op,
            1e-7,
            &report
        );

        MINI_CHECK(report.solid);
        MINI_CHECK(report.failure.empty());
        MINI_CHECK(report.log.empty());
        MINI_CHECK(res.is_valid());
    }
}

/// The sheet of a cylinder between two angles and two heights.
static BRep cylinder_patch(
    const Surface& s,
    double u0,
    double u1,
    double v0,
    double v1
) {
    const std::array<Point, 4> uv =
        {Point(u0, v0, 0), Point(u1, v0, 0), Point(u1, v1, 0), Point(u0, v1, 0)};
    const std::array<std::array<int, 2>, 4> sides = {{{0, 1}, {1, 2}, {3, 2}, {0, 3}}};
    BRep b;
    const int surface = b.add_surface(s);

    for (const Point& corner : uv)
        b.add_vertex(s.point_at(corner[0], corner[1]));

    std::vector<BRepRef> wire;

    for (int k = 0; k < 4; ++k) {
        const Point from = uv[sides[k][0]];
        const Point to = uv[sides[k][1]];
        Curve curve;

        if (from[0] == to[0])
            curve = Curve::line(s.point_at(from[0], from[1]), s.point_at(to[0], to[1]));
        else
            curve = Curve::circle(
                s.origin() + s.z() * from[1],
                s.x(),
                s.z().cross(s.x()),
                s.radius(),
                from[0],
                to[0]
            );

        BRepOrientation turn = BRepOrientation::Forward;

        if (k >= 2)
            turn = BRepOrientation::Reversed;

        const int edge = add_edge(
            b,
            surface,
            curve,
            sides[k],
            {from, to}
        );
        wire.push_back({edge, turn});
    }

    close_sheet(b, surface, wire);
    b.m_faces[0].tolerance = 1e-7;

    return b;
}

/// A section closes on a vertex only where it leaves the vertex's reach in between.
MINI_TEST("BRep BOP", "Micro Section Within A Vertex's Reach Is Not Closed Into A Loop") {
    const double half = Tolerance::HALF_PI;
    const BRep f1 = cylinder_patch(
        Surface::cylinder(
            Point(26.280714827488, -15.0, -18.6),
            Vector(0, 1, 0),
            Vector(0, 0, -1),
            0.4,
            {-Tolerance::PI, 0.0, 0.0, 30.0}
        ),
        -2.12655204790686,
        0.0,
        0.0,
        30.0
    )
        .transformed(
            Xform::translation(13.3403573, 0, -8.50000005) *
                Xform::rotation(Vector(0, 0, 1), 5, true) *
                Xform::translation(-13.3403573, 0, 8.50000005)
        );
    const BRep f2 = cylinder_patch(
        Surface::cylinder(
            Point(20.284372293928, 14.5, -18.5),
            Vector(1, 0, 0),
            Vector(0, 0, -1),
            0.5,
            {-half, 0.0, -0.4591388, 5.5384674}
        ),
        -half,
        0.0,
        -0.4591388,
        5.5384674
    );
    const bop::DS ds = bop::fill(f1, f2, 1e-7);

    int loops = 0;

    for (const bop::PaveBlock& block : ds.blocks)
        if (block.curve >= 0 && ds.real(block.first.vertex) == ds.real(block.last.vertex))
            ++loops;

    MINI_CHECK(loops == 0);
}

/// FindBestSolution: loose B-spline edges that cross at 5 degrees share one common part.
MINI_TEST("BRep BOP", "Loose Curved Edges Crossing At An Angle") {
    std::vector<Point> pts;

    for (int k = 0; k <= 15; ++k) {
        const double y = -0.25 + 0.50 * k / 15.0;
        pts.push_back(Point(-2.0 + 0.24 * y * y, y, 0.31 * y * y));
    }

    const NurbsCurve nc = NurbsCurve::create_from_parameters(
        pts,
        std::vector<double>(16, 1.0),
        {0, 1, 2, 3, 4, 5},
        {4, 3, 3, 3, 3, 4},
        3
    );
    const double z_back = 0.5 * 0.31 / 0.24;
    BRep a = brep_sweep::extrude(
        brep_sweep::face({
            Curve(nc),
            Curve::line(pts.back(), Point(-1.5, 0.25, z_back)),
            Curve::line(Point(-1.5, 0.25, z_back), Point(-1.5, -0.25, z_back)),
            Curve::line(Point(-1.5, -0.25, z_back), pts.front())
        }),
        Vector(0.31, 0, -0.24)
    );
    int loose_e = -1;

    for (size_t i = 0; i < a.m_edges.size(); ++i)
        if (a.m_curves_3d[a.m_edges[i].curve_3d_index].kind() == Curve::Kind::Nurbs &&
            a.m_vertices[a.m_edges[i].start_vertex].point[0] < -1.8) {
            hold(a, a.m_edges[i], 0.006);
            loose_e = static_cast<int>(i);
            break;
        }

    const BRep b = a.transformed(Xform::rotation_z(5, true));
    const bop::DS ds = bop::fill(a, b, 1e-7);

    MINI_CHECK(loose_e >= 0);
    MINI_CHECK(ds.edges[ds.edge_offset[0] + loose_e].paves.size() == 3);
    MINI_CHECK(loosest_kept(ds) < 0.01);
}

/// A box whose edge along the x axis runs loose at a height off it.
static BRep creased_box(double z_shift, double dz) {
    BRep s = BRep::create_box(1.0, 0.5, 0.5).transformed(Xform::translation(0.0, -0.25, z_shift));

    for (BRepEdge& e : s.m_edges) {
        const Point p = s.m_vertices[e.start_vertex].point;
        const Point q = s.m_vertices[e.end_vertex].point;

        if (std::max({std::abs(p[1]), std::abs(q[1]), std::abs(p[2]), std::abs(q[2])}) >= 1e-9)
            continue;

        const Curve line = Curve::line(Point(p[0], 0, dz), Point(q[0], 0, dz));
        e.curve_3d_index = s.add_curve_3d(line);
        e.range = {line.domain().first, line.domain().second};
        hold(s, e, 0.004);
    }

    return s;
}

/// PerformEF checks paves against the tolerances before it, whichever operand comes first.
MINI_TEST("BRep BOP", "Edge Face Growth Keeps Pre-EF Vertex Limit") {
    const BRep a = creased_box(-0.25, 0.0033);
    const BRep b = creased_box(0.25, 0.0015)
        .transformed(
            Xform::translation(0, 0, 0.0018) * Xform::rotation_y(-1.43, true) *
                Xform::rotation_z(2.0, true)
        );
    const bop::DS ds_ab = bop::fill(a, b, 1e-7);
    const bop::DS ds_ba = bop::fill(b, a, 1e-7);
    const double max_ab = loosest_kept(ds_ab);
    const double max_ba = loosest_kept(ds_ba);

    MINI_CHECK(max_ab < 0.1);
    MINI_CHECK(std::abs(max_ab - max_ba) < 1e-12);
}

/// A piece uncovered only near its tight end is an edge.
MINI_TEST("BRep BOP", "Section Valid Range Between Asymmetric Vertex Spheres") {
    BRep a = BRep::create_box(1.0, 1.0, 0.1).transformed(Xform::translation(0.5, 0.0, 0.05));
    BRep b = BRep::create_box(1.0, 1.0, 0.1).transformed(Xform::translation(0.0, 0.5, 0.05));

    for (BRepEdge& e : b.m_edges) {
        const Point& p = b.m_vertices[e.start_vertex].point;
        const Point& q = b.m_vertices[e.end_vertex].point;

        if (std::max(p[1], q[1]) < 1e-9 && std::abs(p[2] - q[2]) < 1e-9) {
            double t = 0.076;

            if (p[2] < 0.05)
                t = 0.005;

            hold(b, e, t);
        }
    }

    const bop::DS ds = bop::fill(a, b, 1e-7);
    int sec_blocks = 0;

    for (const bop::PaveBlock& blk : ds.blocks)
        if (blk.curve >= 0)
            ++sec_blocks;

    MINI_CHECK(sec_blocks == 2);
}

/// A drum whose side is a freeform bulge between its two circles.
static BRep bulged_barrel() {
    BRep barrel = BRep::create_cylinder(2, 2);
    int side = 0;

    while (barrel.m_surfaces[side].kind() != Surface::Kind::Cylinder)
        ++side;

    NurbsSurface s = barrel.m_surfaces[side].nurbs();
    s.increase_degree(1, 2);

    for (int i = 1; i + 1 < s.cv_count(0); ++i) {
        const Point p = s.get_cv(i, 1);
        const double w = s.weight(i, 1);
        s.set_cv(i, 1, Point(p[0] + 0.5 * w, p[1] + 0.3 * w, p[2]));
    }

    barrel.m_surfaces[side] = Surface(s);

    for (BRepEdge& e : barrel.m_edges) {
        const Curve& rim = barrel.m_curves_3d[e.curve_3d_index];

        if (rim.kind() != Curve::Kind::Circle)
            continue;

        for (BRepCurveOnSurface& pc : e.pcurves)
            if (pc.surface_index == side) {
                const Curve on = bop::project(
                    rim,
                    rim.domain().first,
                    rim.domain().second,
                    barrel.m_surfaces[side]
                );
                pc.curve_2d_index = barrel.add_curve_2d(Curve2d(on.nurbs()));
            }
    }

    return barrel;
}

/// Sections stop at a freeform side's natural bounds and at a loose bound.
MINI_TEST("BRep BOP", "Bound Pave On Natural Freeform Rim And Quadric Quartic") {
    const BRep barrel = bulged_barrel();

    MINI_CHECK(barrel.is_valid());

    const BRep turned = barrel.transformed(Xform::rotation_z(30, true));
    std::array<double, 5> volumes{};
    const std::array<bop::Operation, 5> ops = {
        bop::Operation::Intersection,
        bop::Operation::Union,
        bop::Operation::Difference,
        bop::Operation::ReverseDifference,
        bop::Operation::Xor
    };

    for (int i = 0; i < 5; ++i) {
        bop::Report report;
        const BRep r = bop::apply(
            barrel,
            turned,
            ops[i],
            0.0,
            &report
        );

        MINI_CHECK(report.solid);
        MINI_CHECK(report.failure.empty());
        MINI_CHECK(r.is_valid());

        volumes[i] = brep_measure::volume(r, 1e-7);
    }

    MINI_CHECK(std::abs(volumes[1] - (volumes[0] + volumes[2] + volumes[3])) < 1e-4);
    MINI_CHECK(std::abs(volumes[4] - (volumes[2] + volumes[3])) < 1e-4);

    const BRep split = halved_drum();
    const Xform tilt = Xform::translation(0, 0, 25) * Xform::rotation_x(30, true) *
        Xform::translation(0, 0, -25);
    const BRep rod = BRep::create_cylinder(8, 50).transformed(tilt);
    const BRep whole = BRep::create_cylinder(10, 50);

    for (bop::Operation op :
        {
            bop::Operation::Intersection,
            bop::Operation::Union,
            bop::Operation::Difference,
            bop::Operation::ReverseDifference
        }) {
        bop::Report report;
        const BRep r = bop::apply(
            split,
            rod,
            op,
            1e-7,
            &report
        );
        const BRep exp = bop::apply(
            whole,
            rod,
            op,
            1e-7
        );

        MINI_CHECK(report.solid);
        MINI_CHECK(report.failure.empty());
        MINI_CHECK(
            std::abs(brep_measure::volume(r, 1e-7) - brep_measure::volume(exp, 1e-7)) < 1e-2
        );
    }
}

/// A circular B-spline edge keeps the wider B-spline limit.
MINI_TEST("BRep BOP", "ForceInterfEF Coincident BSpline Arc On Face") {
    const Xform tilt = Xform::rotation_x(10, true);
    const BRep base = BRep::create_box(10, 10, 4).transformed(tilt * Xform::translation(0, 0, -2));
    const Point p0(2, 0, 0);
    const Point p1(3, 0, 1);
    const Point p2(1, 0, 1);
    BRep wedge = brep_sweep::revolve(
        brep_sweep::face({Curve::line(p0, p1), Curve::line(p1, p2), Curve::line(p2, p0)}),
        Point(0, 0, 0),
        Vector(0, 0, 1),
        Tolerance::PI / 3
    );

    for (BRepEdge& e : wedge.m_edges) {
        Curve& c = wedge.m_curves_3d[e.curve_3d_index];

        if (c.kind() == Curve::Kind::Circle && std::abs(c.point_at(c.domain().first)[2]) < 1e-9) {
            c = Curve(c.nurbs());
            e.range = {0.0, 0.0};
            wedge.m_vertices[e.start_vertex].tolerance = 2e-5;
            wedge.m_vertices[e.end_vertex].tolerance = 2e-5;
        }
    }

    const Point pivot(2 * std::cos(Tolerance::PI / 6), 2 * std::sin(Tolerance::PI / 6), 0);
    wedge.transform(
        tilt * Xform::translation(0, 0, 4.5e-6) * Xform::translation(pivot[0], pivot[1], 0) *
            Xform::rotation(
                Vector(-std::sin(Tolerance::PI / 6), std::cos(Tolerance::PI / 6), 0),
                -2.6e-6 * Tolerance::TO_DEGREES,
                true
            ) *
            Xform::translation(-pivot[0], -pivot[1], 0)
    );

    MINI_CHECK(wedge.is_valid());

    const bop::DS ds = bop::fill(base, wedge, 0.0);
    int top_in = 0;

    for (const bop::Face& f : ds.faces)
        if (f.operand == 0)
            top_in += static_cast<int>(f.in_blocks.size());

    MINI_CHECK(top_in == 1);

    bop::Report report;
    const BRep cut = bop::apply(
        base,
        wedge,
        bop::Operation::Difference,
        0.0,
        &report
    );

    MINI_CHECK(report.solid);
    MINI_CHECK(report.failure.empty());
    MINI_CHECK(cut.is_valid());
}

/// Walls whose upper rim fuses while the lower one crosses give no solid or the swept volume.
MINI_TEST("BRep BOP", "Bulb Moved Within Its Upper Rim Tolerance") {
    const Point p0(0, -2, 0);
    const Point p1(0, 2, 0);
    const Curve bulb(
        NurbsCurve::create(false, 4, {p0, Point(4, -7, 0), Point(8, 0, 0), Point(4, 7, 0), p1})
    );
    BRep a = brep_sweep::extrude(brep_sweep::face({bulb, Curve::line(p1, p0)}), Vector(0, 0, 2));

    for (BRepVertex& v : a.m_vertices)
        v.tolerance = 0.015;

    for (BRepEdge& e : a.m_edges)
        if (!(a.m_curves_3d[e.curve_3d_index].kind() == Curve::Kind::Nurbs &&
            a.m_vertices[e.start_vertex].point[2] < 1.0))
            e.tolerance = 0.015;

    const double d = 0.012;
    const double whole = a.volume_exact(1e-5);
    const double swept = d * 128.0 / 9.0;

    MINI_CHECK(honest(
        a,
        d,
        0,
        0,
        bop::Operation::Intersection,
        whole - swept,
        1e-2
    ));
    MINI_CHECK(honest(
        a,
        d,
        0,
        0,
        bop::Operation::Union,
        whole + swept,
        1e-2
    ));
    MINI_CHECK(honest(
        a,
        d,
        0,
        0,
        bop::Operation::Difference,
        swept,
        1e-2
    ));
    MINI_CHECK(honest(
        a,
        d,
        0,
        0,
        bop::Operation::ReverseDifference,
        swept,
        1e-2
    ));
    MINI_CHECK(honest(
        a,
        d,
        0,
        0,
        bop::Operation::Xor,
        2 * swept,
        1e-2
    ));
}

/// ExtendedTolerance: a crossing reaches as far as its common part runs along either edge.
MINI_TEST("BRep BOP", "EE Vertex Reach Is The Same In Either Operand Order") {
    const BRep a = BRep::create_cylinder(1, 1);
    const BRep b = moved(
        BRep::create_box(3, 0.4, 0.6),
        -1.5,
        0.6,
        0.7
    );
    const bop::DS ab = bop::fill(a, b, 0.0);
    const bop::DS ba = bop::fill(b, a, 0.0);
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

/// ComputeAroundExactIntersection: two crossings 0.02 apart within the tolerance are two vertices.
MINI_TEST("BRep BOP", "Fillet Dipping Under A Coplanar Floor Within Its Edge Tolerance") {
    const Point a = dipping(0).point_at(0);
    const Point b(0.0099, 0, 0);
    const Point c(6, 0, 0);
    const Point d(6, 0, 4);
    const Point e(a[0], 0, 4);
    const BRep bar = loose_arcs(
        brep_sweep::extrude(
            brep_sweep::face({
                dipping(0),
                Curve::line(b, c),
                Curve::line(c, d),
                Curve::line(d, e),
                Curve::line(e, a)
            }),
            Vector(0, 20, 0)
        )
    );
    const BRep box = moved(
        BRep::create_box(30, 40, 3),
        10,
        10,
        1.5
    );
    const bop::DS ds = bop::fill(bar, box, 1e-7);
    int made = 0;

    for (const bop::Edge& edge : ds.edges)
        if (edge.operand == 0 && ds.curve_of(edge).kind() == Curve::Kind::Circle)
            made += static_cast<int>(edge.paves.size()) - 2;

    MINI_CHECK(made == 2);
    MINI_CHECK(loosest(ds) < 1e-4);

    bop::Report report;
    const BRep above = bop::apply(
        bar,
        box,
        bop::Operation::Difference,
        1e-7,
        &report
    );

    MINI_CHECK(report.solid);
    MINI_CHECK(report.failure.empty());
    MINI_CHECK(std::abs(above.volume_exact(1e-9) - 20 * (6 - a[0] + dip())) < 1e-7);
}

/// A point moved to another depth along y.
static Point at_depth(const Point& p, double y) {
    return Point(p[0], y, p[2]);
}

/// The plane face between corners.
static BRep flat_sheet(const std::vector<Point>& corners) {
    std::vector<Curve> sides;

    for (size_t i = 0; i < corners.size(); ++i)
        sides.push_back(Curve::line(corners[i], corners[(i + 1) % corners.size()]));

    return brep_sweep::face(sides);
}

/// GetFaceDir: a strip no wider than its edge is loose has no direction there.
MINI_TEST("BRep BOP", "Wall Ending Under A Fillet Within Its Edge Tolerance") {
    const Point a = dipping(0).point_at(0);
    const Point b(0.0099, 0, 0);
    const Point c(6, 0, 0);
    const Point d(6, 0, 4);
    const Point e(a[0], 0, 4);
    const Point f(-4, 0, 4);
    const Point g(-4, 0, 0);
    const std::vector<Curve> outline =
        {dipping(0), Curve::line(b, c), Curve::line(c, d), Curve::line(d, e), Curve::line(e, a)};
    const BRep front = brep_sweep::face(outline);
    const BRep bar = brep_sweep::extrude(front, Vector(0, 10, 0));
    std::vector<BRep> sheets = {
        front,
        flat_sheet({b, c, at_depth(c, 20), at_depth(g, 20), at_depth(g, 10), at_depth(b, 10)}),
        flat_sheet({c, d, at_depth(d, 20), at_depth(c, 20)}),
        flat_sheet({e, d, at_depth(d, 20), at_depth(f, 20), at_depth(f, 10), at_depth(e, 10)}),
        flat_sheet({a, e, at_depth(e, 10), at_depth(a, 10)}),
        flat_sheet({at_depth(g, 10), at_depth(f, 10), at_depth(f, 20), at_depth(g, 20)}),
        flat_sheet({at_depth(c, 20), at_depth(d, 20), at_depth(f, 20), at_depth(g, 20)}),
        brep_sweep::face({
            dipping(10),
            Curve::line(at_depth(b, 10), at_depth(g, 10)),
            Curve::line(at_depth(g, 10), at_depth(f, 10)),
            Curve::line(at_depth(f, 10), at_depth(e, 10)),
            Curve::line(at_depth(e, 10), at_depth(a, 10))
        })
    };

    for (int k = 0; k < bar.face_count(); ++k)
        if (bar.m_surfaces[bar.m_faces[k].surface_index].kind() == Surface::Kind::Cylinder)
            sheets.push_back(brep_sew::faces(bar, {k}));

    const BRep body = loose_arcs(brep_sew::solid(sheets));
    const Xform turn = Xform::translation(1, 12, 0) * Xform::rotation_z(30, true) *
        Xform::translation(-1, -12, 0);
    const BRep box = moved(
        BRep::create_box(30, 40, 3),
        0,
        12,
        1.5
    )
        .transformed(turn);
    const double above = 10 * (6 - a[0] + dip()) + 100;

    for (const std::pair<bop::Operation, double>& expected :
        {
            std::pair(bop::Operation::Intersection, body.volume_exact(1e-9) - above),
            std::pair(bop::Operation::Difference, above)
        }) {
        const bop::Operation op = expected.first;
        const double volume = expected.second;
        bop::Report report;
        const BRep r = bop::apply(
            body,
            box,
            op,
            1e-7,
            &report
        );

        MINI_CHECK(report.solid);
        MINI_CHECK(report.failure.empty());
        MINI_CHECK(std::abs(r.volume_exact(1e-9) - volume) < 1e-7);
    }

    for (bop::Operation op :
        {
            bop::Operation::Intersection,
            bop::Operation::Union,
            bop::Operation::Difference,
            bop::Operation::ReverseDifference,
            bop::Operation::Xor
        }) {
        bop::Report report;
        bop::apply(
            body,
            body.transformed(turn),
            op,
            1e-7,
            &report
        );

        MINI_CHECK(report.solid);
        MINI_CHECK(report.failure.empty());
    }
}

/// A cube whose vertices have the origin for their mean.
static BRep centered_box(double size) {
    BRep b = BRep::create_box(size, size, size);
    Point c(0, 0, 0);

    for (const BRepVertex& v : b.m_vertices)
        c = c + Vector(v.point[0], v.point[1], v.point[2]) * (1.0 / b.m_vertices.size());

    b.transform(Xform::translation(-c[0], -c[1], -c[2]));

    return b;
}

MINI_TEST("BRep BOP", "Winding Classification Uses Unwelded Coarse Face Meshes") {
    BRep outer = bop::apply(
        centered_box(10.0),
        centered_box(9.6),
        bop::Operation::Difference,
        1e-7
    );
    outer = bop::apply(
        outer,
        centered_box(9.4),
        bop::Operation::Union,
        1e-7
    );

    MINI_CHECK(outer.is_valid());
    MINI_CHECK(!outer.has_mesh());

    BRep inner = centered_box(2.0);

    for (BRepFace& f : inner.m_faces)
        f.tolerance = 0.25;

    bop::Report report;
    const BRep result = bop::apply(
        outer,
        inner,
        bop::Operation::Intersection,
        1e-7,
        &report
    );
    bool by_winding = false;

    for (const std::string& line : report.log)
        by_winding = by_winding || line == "classified by winding number";

    MINI_CHECK(by_winding);
    MINI_CHECK(report.solid);
    MINI_CHECK(report.failure.empty());
    MINI_CHECK(!outer.has_mesh());
    MINI_CHECK(std::abs(brep_measure::volume(result, 1e-5) - 8.0) < 1e-3);
}

MINI_TEST("BRep BOP", "Many Span High Degree Edges Prune Off Block Queries") {
    std::vector<Point> pts;

    for (int i = 0; i < 200; ++i) {
        const double s = static_cast<double>(i) / 199.0;
        pts.push_back(Point(100.0 * s, std::sin(12.0 * s), std::cos(12.0 * s)));
    }

    BRep brep;
    const int ci = brep.add_curve_3d(Curve(NurbsCurve::create(false, 9, pts)));
    const std::pair<double, double> domain_t = brep.m_curves_3d[ci].domain();
    const double t0 = domain_t.first;
    const double t1 = domain_t.second;
    const int v0 = brep.add_vertex(brep.m_curves_3d[ci].point_at(t0), 1e-7);
    const int v1 = brep.add_vertex(brep.m_curves_3d[ci].point_at(t1), 1e-7);
    brep.add_edge(
        ci,
        v0,
        v1,
        1e-7
    );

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

    const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
    int hits = 0;

    for (int i = 0; i < 200; ++i)
        for (int j = 0; j < 200; ++j)
            if (filler.on_block(ds.blocks[i], mids[j], 1e-4))
                ++hits;

    const double ms =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();

    MINI_CHECK(hits == 200);
    MINI_CHECK(ms < 500.0);
}

MINI_TEST("BRep BOP", "Loose Edge With Separate Shallow Crossings Keeps Common Part Reach") {
    const Curve arc = Curve::circle(
        Point(0, 0, 199.9),
        Vector(-1, 0, 0),
        Vector(0, 0, -1),
        200.0,
        Tolerance::HALF_PI - 0.1,
        Tolerance::HALF_PI + 0.1
    );
    const Point a = arc.point_at(arc.domain().first);
    const Point b = arc.point_at(arc.domain().second);
    const Point c(b[0], 0, 4);
    const Point d(a[0], 0, 4);
    BRep bar = brep_sweep::extrude(
        brep_sweep::face({arc, Curve::line(b, c), Curve::line(c, d), Curve::line(d, a)}),
        Vector(0, 20, 0)
    )
        .as_nurbs(false);

    for (BRepEdge& edge : bar.m_edges) {
        Curve& curve = bar.m_curves_3d[edge.curve_3d_index];

        if (std::abs(
            curve.point_at(0.5 * (curve.domain().first + curve.domain().second))[2] + 0.1
        ) < 1e-3) {
            curve.transform(Xform::translation(0, 0, 2e-4));
            edge.tolerance = 5e-4;
        }
    }

    bar.update_tolerances();
    const BRep floor = moved(
        BRep::create_box(60, 40, 4),
        0,
        10,
        -2
    );
    bop::Report report;
    const BRep cut = bop::apply(
        bar,
        floor,
        bop::Operation::Difference,
        1e-7,
        &report
    );

    MINI_CHECK(report.solid);
    MINI_CHECK(report.failure.empty());
    MINI_CHECK(cut.is_valid());
}

/// A copy of a body turned by five degrees about an upright line.
static BRep turned_at(const BRep& body, double x, double y) {
    const Xform there = Xform::translation(x, y, 0);
    const Xform back = Xform::translation(-x, -y, 0);

    return body.transformed(there * Xform::rotation_z(5, true) * back);
}

/// Whether the five results of two bodies of one volume hold what their common part and rests make.
static bool results_hold(
    const BRep& a,
    const BRep& b,
    double common,
    double rest,
    double measured = 1e-9
) {
    const std::array<bop::Operation, 5> operations = {
        bop::Operation::Intersection,
        bop::Operation::Union,
        bop::Operation::Difference,
        bop::Operation::ReverseDifference,
        bop::Operation::Xor
    };
    const std::array<double, 5> volumes = {common, common + 2 * rest, rest, rest, 2 * rest};

    for (size_t i = 0; i < operations.size(); ++i) {
        bop::Report report;
        const BRep result = bop::apply(
            a,
            b,
            operations[i],
            1e-7,
            &report
        );

        if (!report.solid || !report.failure.empty() ||
            std::abs(result.volume_exact(measured) - volumes[i]) > 1e-5)
            return false;
    }

    return true;
}

/// A plate whose flat top meets a round shoulder 0.005 before its tangent point.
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
    const std::vector<Curve> outline =
        {Curve::line(e, a), arc, Curve::line(b, c), Curve::line(c, d), Curve::line(d, e)};

    return brep_sweep::extrude(brep_sweep::face(outline), Vector(0, 6, 0));
}

/// An arc that grazes a plane from its start does not cross it farther on.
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

/// UpdateExistingPaveBlocks: a piece cut off an edge by a section lies on the other plate.
MINI_TEST("BRep BOP", "Edge Cut By A Section Lies In The Other Face") {
    const BRep plate = shouldered(0.0);
    const BRep other = turned_at(plate, 6, 3);

    MINI_CHECK(results_hold(
        plate,
        other,
        1010.219874,
        113.709518
    ));
}

/// CorrectWires: a vertex covers a shallow crossing of its two pcurves wherever it falls.
MINI_TEST("BRep BOP", "Vertex Covering A Shallow Crossing Of Its Pcurves") {
    const std::vector<Point> corners =
        {Point(0, 0, 0), Point(4, 0, 0), Point(4, 4, 0), Point(0, 4, 0), Point(0, 0, 0)};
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
        const std::vector<Point> controls = {at, at + back * 0.5 - on * bow, at + on};
        BRep crossed = square;
        BRepCurveOnSurface& pcurve = crossed.m_edges[1].pcurves[0];
        pcurve.range = {0.0, 0.0};
        pcurve.curve_2d_index = crossed.add_curve_2d(
            Curve2d(NurbsCurve::create(false, 2, controls))
        );

        bop::cover_crossings(crossed);

        const double expected = 1.01 * 4 * crossing;

        MINI_CHECK(std::abs(crossed.m_vertices[vertex].tolerance - expected) < 1e-6);
    }
}

/// ProcessExistingPaveBlocks: an edge and a section that share both ends may fan apart between.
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
    const std::vector<Curve> outline =
        {left, right, Curve::line(b, c), Curve::line(c, d), Curve::line(d, a)};
    const BRep block = brep_sweep::extrude(brep_sweep::face(outline), Vector(0, 5, 0));
    const BRep other = turned_at(block, 15, 3);

    MINI_CHECK(results_hold(
        block,
        other,
        91.441110,
        35.009520
    ));
}

/// PutPavesOnCurve: rims 1.3e-6 apart at a section's end are both held by it.
MINI_TEST("BRep BOP", "Rims That Cross At The Corner Of A Section Miss None") {
    const double gap = 1.3e-6;
    const double slope = 0.08;
    const BRep round = BRep::create_cylinder(9, 4).transformed(
        Xform::translation(0, 0, -4) * Xform::rotation_z(90, true)
    );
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

/// A bar along x over an outline in the plane of y and z.
static BRep bar_over(const std::vector<Point>& outline, double length) {

    std::vector<Curve> sides;

    for (size_t i = 0; i < outline.size(); ++i)
        sides.push_back(Curve::line(outline[i], outline[(i + 1) % outline.size()]));

    return brep_sweep::extrude(brep_sweep::face(sides), Vector(length, 0, 0));
}

/// FillSameDomainFaces: a tooth of each body touches its own plate, inside the other's face.
MINI_TEST("BRep BOP", "Coplanar Faces With Edges Inside One Of Them Are One") {
    const std::vector<Point> outline = {
        Point(0, 0, 0),
        Point(0, 9, 0),
        Point(0, 9, -4),
        Point(0, 6, -4),
        Point(0, 4.5, 0),
        Point(0, 3, -4),
        Point(0, 0, -4),
        Point(0, 0, -5),
        Point(0, 10, -5),
        Point(0, 10, 1),
        Point(0, 0, 1)
    };
    const BRep block = bar_over(outline, 10);
    const BRep other = turned_at(block, 5, 5);
    const bool held = results_hold(
        block,
        other,
        273.985790650,
        26.014209350
    );

    MINI_CHECK(held);
}

/// GetNormalToFaceOnEdge: a closed section on a bent top reads its normal from its pcurve.
MINI_TEST("BRep BOP", "Blade Through A Bent Top Is Told By The Pcurve Of Its Section") {
    const std::vector<Point> top = {
        Point(-15, -15, 2),
        Point(-5, -15, 2.5),
        Point(5, -15, 1.5),
        Point(15, -15, 2)
    };
    const Point right(15, -15, -2);
    const Point left(-15, -15, -2);
    const std::vector<Curve> outline = {
        Curve(NurbsCurve::create(false, 3, top)),
        Curve::line(top.back(), right),
        Curve::line(right, left),
        Curve::line(left, top.front())
    };
    const BRep block = brep_sweep::extrude(brep_sweep::face(outline), Vector(0, 30, 0));
    std::vector<Point> rim;

    for (int k = 0; k < 8; ++k) {
        const double turn = 0.25 * Tolerance::PI * k;
        const double angle = 0.32 + turn + 0.4 * std::sin(turn);
        rim.push_back(Point(10 * std::cos(angle), 0.1 * std::sin(angle), -3));
    }

    const BRep sheet = brep_sweep::face({Curve(NurbsCurve::create(true, 3, rim))});
    const BRep blade = brep_sweep::extrude(sheet, Vector(1, 0, 6));
    const BRep common = bop::apply(
        block,
        blade,
        bop::Operation::Intersection,
        1e-7
    );
    const BRep whole = bop::apply(
        block,
        blade,
        bop::Operation::Union,
        1e-7
    );

    MINI_CHECK(common.face_count() == 3);
    MINI_CHECK(std::abs(common.volume_exact() - 9.832250) <= 1e-4);
    MINI_CHECK(whole.face_count() == 10);
    MINI_CHECK(std::abs(whole.volume_exact() - 3604.929629) <= 1e-4);
}

/// A thick tube with three slots ending in chords tangent to the bore, which holds no edge there.
static BRep slotted_tube() {

    const BRep bore = moved(
        BRep::create_cylinder(2, 4),
        0,
        0,
        -1
    );
    BRep tube = bop::apply(BRep::create_cylinder(3, 2), bore, bop::Operation::Difference);

    for (int k = 0; k < 3; ++k) {
        const BRep box = moved(
            BRep::create_box(0.4, 1.6, 1.1),
            0.2,
            2.8,
            0.45
        );
        const BRep slot = box.transformed(Xform::rotation_z(120.0 * k, true));
        tube = bop::apply(tube, slot, bop::Operation::Difference);
    }

    for (BRepFace& face : tube.m_faces) {
        std::vector<BRepRef> kept;

        for (const BRepRef& wire : face.wires) {
            bool slit = true;

            for (const BRepRef& use : tube.m_wires[wire.index].edges) {
                slit = slit && use.orientation == BRepOrientation::Internal;
            }

            if (!slit) {
                kept.push_back(wire);
            }
        }

        face.wires = kept;
    }

    return tube;
}

/// FillSameDomainFaces: coincident bores each holding slits of the other body's slots are twinned.
MINI_TEST("BRep BOP", "Twins Each Holding A Slit Of The Other Body") {
    const BRep a = slotted_tube();
    const BRep b = a.transformed(Xform::rotation_z(5, true));

    MINI_CHECK(a.is_solid());
    MINI_CHECK(a.face_count() == 18);

    const double whole = a.volume_exact(1e-7);
    const std::array<bop::Operation, 5> operations = {
        bop::Operation::Intersection,
        bop::Operation::Union,
        bop::Operation::Difference,
        bop::Operation::ReverseDifference,
        bop::Operation::Xor
    };
    std::array<double, 5> volumes{};
    std::array<size_t, 5> solids{};

    for (int i = 0; i < 5; ++i) {
        bop::Report report;
        const BRep result = bop::apply(
            a,
            b,
            operations[i],
            1e-7,
            &report
        );

        MINI_CHECK(report.solid);
        MINI_CHECK(report.failure.empty());
        MINI_CHECK(report.log.empty());
        volumes[i] = result.volume_exact(1e-7);
        solids[i] = result.m_solids.size();
    }

    MINI_CHECK(solids[2] == 3);
    MINI_CHECK(solids[3] == 3);
    MINI_CHECK(solids[4] == 6);
    MINI_CHECK(volumes[2] > 0.6);
    MINI_CHECK(std::abs(volumes[2] - volumes[3]) < 1e-9);
    MINI_CHECK(std::abs(volumes[0] + volumes[2] - whole) < 1e-9);
    MINI_CHECK(std::abs(volumes[1] - volumes[2] - whole) < 1e-9);
    MINI_CHECK(std::abs(volumes[4] - volumes[2] - volumes[3]) < 1e-9);
}

/// A square ring along x turned about it, whose two ends lie on each other but for an opening.
static BRep closed_ring(double opening) {

    const std::vector<Point> outline = {
        Point(0, 0, 3),
        Point(0, -3, 3),
        Point(0, -3, -3),
        Point(0, 3, -3),
        Point(0, 3, 3),
        Point(0, opening, 3),
        Point(0, opening, 1),
        Point(0, 1, 1),
        Point(0, 1, -1),
        Point(0, -1, -1),
        Point(0, -1, 1),
        Point(0, 0, 1)
    };

    return bar_over(outline, 3).transformed(Xform::rotation_x(30, true));
}

/// Whether a body is a sound solid of a volume and none of its caps runs along a slit.
static bool sound_without_slit(const BRep& body, double volume) {

    for (const BRepWire& wire : body.m_wires) {
        std::vector<int> edges;

        for (const BRepRef& use : wire.edges) {
            edges.push_back(use.index);
        }

        std::sort(edges.begin(), edges.end());

        if (std::adjacent_find(edges.begin(), edges.end()) != edges.end()) {
            return false;
        }
    }

    if (!body.is_valid() || !body.is_solid() || !brep_check::check(body).valid()) {
        return false;
    }

    return std::abs(body.volume_exact(1e-9) - volume) < 1e-5;
}

/// The walls of a gap without width go, whether the file welds their edges or not.
MINI_TEST("BRep BOP", "Walls Back To Back Are Taken Out Of A Body") {
    for (const double opening : {0.0, 1.5e-7}) {
        const BRep ring = closed_ring(opening);
        const std::optional<BRep> closed = bop::without_gaps(ring);

        MINI_CHECK(ring.face_count() == 14);
        MINI_CHECK(closed.has_value());
        MINI_CHECK(closed && closed->face_count() == 12);
        MINI_CHECK(closed && closed->edge_count() == 30);
        MINI_CHECK(closed && closed->vertex_count() == 20);
        MINI_CHECK(closed && closed->wire_count() == 14);
        MINI_CHECK(closed && sound_without_slit(*closed, 96));
        MINI_CHECK(closed && !bop::without_gaps(*closed));
    }

    MINI_CHECK(!bop::without_gaps(closed_ring(1e-3)));
    MINI_CHECK(!bop::without_gaps(BRep::create_box(1, 2, 3)));
}

/// A gap without width in an operand leaves neither a slit nor a wall without thickness.
MINI_TEST("BRep BOP", "Ring Closed On Itself Leaves No Slit") {
    const Xform place = Xform::translation(1.5, 0, -3.1);
    const BRep block = BRep::create_box(3, 16, 9.8).transformed(place);
    const double common = 77.705544952458;
    const std::array<bop::Operation, 5> operations = {
        bop::Operation::Intersection,
        bop::Operation::Union,
        bop::Operation::Difference,
        bop::Operation::ReverseDifference,
        bop::Operation::Xor
    };
    const std::array<double, 5> volumes = {
        common,
        566.4 - common,
        470.4 - common,
        96 - common,
        566.4 - 2 * common
    };

    for (const double opening : {0.0, 1.5e-7}) {
        for (size_t i = 0; i < operations.size(); ++i) {
            bop::Report report;
            const BRep result = bop::apply(
                block,
                closed_ring(opening),
                operations[i],
                1e-7,
                &report
            );

            MINI_CHECK(report.solid);
            MINI_CHECK(report.failure.empty());
            MINI_CHECK(sound_without_slit(result, volumes[i]));
        }
    }
}

/// A clamped degree-5 closed curve of radius around (cx, 0, z) weaving in nine arches.
static NurbsCurve weaving_bell_ring(
    double radius,
    double cx,
    double z,
    double wave
) {
    constexpr int count = 36;
    constexpr int degree = 5;
    constexpr int waves = 9;
    const double u1 = Tolerance::PI / count;
    const double gain1 = std::pow(std::sin(u1) / u1, degree + 1);
    const double uw = waves * Tolerance::PI / count;
    const double gainw = std::pow(std::sin(uw) / uw, degree + 1);
    std::vector<Point> cvs;

    for (int k = 0; k < count; ++k) {
        const double a = 2.0 * Tolerance::PI * k / count;
        const double env = 0.25 + 0.75 * 0.5 * (1.0 - std::cos(a));
        const double r = radius / gain1 + (wave / gainw) * env * std::cos(waves * a);
        cvs.push_back(Point(cx + r * std::cos(a), r * std::sin(a), z));
    }

    NurbsCurve ring = NurbsCurve::create(true, degree, cvs);
    ring.clamp_end(2);

    return ring;
}

/// A three-row NURBS wall whose bottom row meets the plane z = 0 tangentially.
static NurbsSurface weaving_bell_wall(
    const NurbsCurve& bot,
    const NurbsCurve& mid,
    const NurbsCurve& top
) {
    NurbsSurface side;
    side.create_raw(
        3,
        false,
        bot.order(),
        3,
        bot.cv_count(),
        3
    );

    for (int k = 0; k < bot.nurbsknot_count(); ++k) {
        side.set_nurbsknot(0, k, bot.nurbsknot(k));
    }

    const std::array<double, 4> knots = {0.0, 0.0, 1.0, 1.0};

    for (int k = 0; k < 4; ++k) {
        side.set_nurbsknot(1, k, knots[k]);
    }

    for (int i = 0; i < bot.cv_count(); ++i) {
        side.set_cv(i, 0, bot.get_cv(i));
        side.set_cv(i, 1, mid.get_cv(i));
        side.set_cv(i, 2, top.get_cv(i));
    }

    return side;
}

/// A bell whose side leaves its flat base tangentially along a weaving closed spline.
static BRep tangent_weaving_bell(double radius) {
    const NurbsCurve bot = weaving_bell_ring(
        radius,
        0.0,
        0.0,
        1.4e-6
    );
    const NurbsCurve mid = weaving_bell_ring(
        1.16 * radius,
        0.02 * radius,
        0.0,
        1.4e-6
    );
    const NurbsCurve top = weaving_bell_ring(
        1.34 * radius,
        0.22 * radius,
        0.35 * radius,
        0.0
    );
    const BRep wall = brep_sew::face(weaving_bell_wall(bot, mid, top), 1e-7);
    const BRep floor = brep_sweep::face({Curve(bot)}, {}, 1e-7);
    const BRep roof = brep_sweep::face({Curve(top)}, {}, 1e-7);

    return brep_sew::solid({wall, floor, roof}, 1e-7);
}

/// Two tangent bells turned across their weaving base rim split and weld every arch cleanly.
MINI_TEST("BRep BOP", "Tangent Bell Turned Across Weaving Rim") {
    const std::array<bop::Operation, 4> operations = {
        bop::Operation::Intersection,
        bop::Operation::Union,
        bop::Operation::Difference,
        bop::Operation::ReverseDifference
    };

    for (const double radius : {25.0, 40.0}) {
        const BRep a = tangent_weaving_bell(radius);
        const double va = a.volume_exact(1e-4);

        for (const double angle : {5.0, 11.0}) {
            const BRep b = a.transformed(Xform::rotation_z(angle, true));
            std::array<double, 4> volumes = {0.0, 0.0, 0.0, 0.0};

            for (size_t i = 0; i < operations.size(); ++i) {
                bop::Report report;
                const BRep result = bop::apply(
                    a,
                    b,
                    operations[i],
                    0.0,
                    &report
                );

                MINI_CHECK(report.solid);
                MINI_CHECK(report.failure.empty());
                MINI_CHECK(result.is_valid());
                MINI_CHECK(brep_check::check(result).valid());
                volumes[i] = result.volume_exact(1e-4);
            }

            MINI_CHECK(std::abs(volumes[0] + volumes[2] - va) < 1e-5 * va);
            MINI_CHECK(std::abs(volumes[1] - va - volumes[3]) < 1e-5 * va);
            MINI_CHECK(std::abs(volumes[2] - volumes[3]) < 1e-5 * va);
        }
    }
}

/// High-CV degree-3 cap surface with exact linear (x, y) and a twelve-cycle interior wave.
static NurbsSurface fine_rippled_cap_surface(double radius, const Point& origin) {
    constexpr int nu = 36;
    constexpr int nv = 8;
    NurbsSurface cap = NurbsSurface::create(
        false,
        false,
        3,
        3,
        nu,
        nv,
        std::vector<Point>(nu * nv)
    );
    cap.set_domain(0, -1.25 * radius - origin[0], 1.25 * radius - origin[0]);
    cap.set_domain(1, -1.25 * radius - origin[1], 1.25 * radius - origin[1]);

    for (int i = 0; i < nu; ++i) {
        const double u = (cap.nurbsknot(0, i) + cap.nurbsknot(0, i + 1) + cap.nurbsknot(0, i + 2)) /
            3.0;
        const double x = origin[0] + u;

        for (int j = 0; j < nv; ++j) {
            const double v = (cap.nurbsknot(1, j) + cap.nurbsknot(1, j + 1) +
                cap.nurbsknot(1, j + 2)) /
                3.0;
            const double y = origin[1] + v;
            const double r2 = (x * x + y * y) / (radius * radius);
            const double taper = std::max(0.0, 1.0 - r2);
            const double fine = 3.0e-5 * taper * taper *
                std::cos(12.0 * Tolerance::PI * (x + radius) / radius);
            const double saddle = 4.0e-6 * (x * y) / (radius * radius);
            cap.set_cv(i, j, Point(x, y, origin[2] + saddle + fine));
        }
    }

    return cap;
}

/// A cylinder capped by a high-CV rippled surface whose edges hold a given tolerance.
static BRep fine_rippled_drum(double radius, double edge_tol) {
    BRep body = BRep::create_cylinder(radius, 20.0);

    for (Surface& surface : body.m_surfaces) {
        if (surface.kind() == Surface::Kind::Plane && surface.origin()[2] > 0.0) {
            surface = Surface(fine_rippled_cap_surface(radius, surface.origin()));
        }
    }

    for (BRepEdge& edge : body.m_edges) {
        edge.tolerance = edge_tol;
    }

    for (BRepVertex& vertex : body.m_vertices) {
        vertex.tolerance = edge_tol;
    }

    for (BRepFace& face : body.m_faces) {
        face.tolerance = 1e-7;
    }

    return body;
}

/// High-CV surface ripples wider than given edge bounds are not collapsed as one face.
MINI_TEST("BRep BOP", "Fine Rippled Cap Beyond Given Bounds") {
    for (const double radius : {10.0, 25.0}) {
        const BRep loose = fine_rippled_drum(radius, 5.5e-5);
        const BRep loose_turned = loose.transformed(Xform::rotation_z(90.0, true));
        bop::Report loose_rep;
        const BRep empty = bop::apply(
            loose,
            loose_turned,
            bop::Operation::Difference,
            1e-7,
            &loose_rep
        );

        MINI_CHECK(loose_rep.failure.empty());
        MINI_CHECK(empty.face_count() == 0);

        const BRep tight = fine_rippled_drum(radius, 8.0e-6);
        const BRep tight_turned = tight.transformed(Xform::rotation_z(90.0, true));

        for (const bop::Operation op : {
                 bop::Operation::Intersection,
                 bop::Operation::Union,
                 bop::Operation::Difference,
                 bop::Operation::ReverseDifference
             }) {
            bop::Report tight_rep;
            const BRep res = bop::apply(
                tight,
                tight_turned,
                op,
                1e-7,
                &tight_rep
            );
            (void)res;

            MINI_CHECK(!tight_rep.failure.empty());
        }
    }
}

/// Large enclosed cavity and nested core shells order accurately via certified volume intervals.
MINI_TEST("BRep BOP", "Large Cylindrical Cavity And Nested Core Shell Hierarchy") {
    const BRep outer = BRep::create_box(10.0, 10.0, 10.0);
    const BRep cavity = moved(
        BRep::create_cylinder(4.5, 9.0),
        0.0,
        0.0,
        -4.5
    );
    bop::Report rep_hollow;
    const BRep hollow = bop::apply(
        outer,
        cavity,
        bop::Operation::Difference,
        0.0,
        &rep_hollow
    );
    MINI_CHECK(rep_hollow.solid);
    MINI_CHECK(rep_hollow.failure.empty());
    MINI_CHECK(hollow.solid_count() == 1);
    MINI_CHECK(hollow.m_shells.size() == 2);

    const BRep boss = moved(
        BRep::create_cylinder(1.5, 3.4),
        0.0,
        0.0,
        4.6
    );
    bop::Report rep_boss;
    const BRep with_boss = bop::apply(
        hollow,
        boss,
        bop::Operation::Union,
        0.0,
        &rep_boss
    );
    const double cavity_vol = std::numbers::pi * 4.5 * 4.5 * 9.0;
    const double boss_vol = std::numbers::pi * 1.5 * 1.5 * 3.0;
    MINI_CHECK(rep_boss.solid);
    MINI_CHECK(rep_boss.failure.empty());
    MINI_CHECK(with_boss.solid_count() == 1);
    MINI_CHECK(with_boss.m_shells.size() == 2);
    MINI_CHECK(std::abs(with_boss.volume_exact() - (1000.0 - cavity_vol + boss_vol)) < 1e-4);

    const BRep core = BRep::create_box(5.0, 5.0, 5.0);
    bop::Report rep_nested;
    const BRep nested = bop::apply(
        with_boss,
        core,
        bop::Operation::Union,
        0.0,
        &rep_nested
    );
    const double expected_nested = 1000.0 - cavity_vol + boss_vol + 125.0;
    MINI_CHECK(rep_nested.solid);
    MINI_CHECK(rep_nested.failure.empty());
    MINI_CHECK(nested.solid_count() == 2);
    MINI_CHECK(nested.m_shells.size() == 3);
    MINI_CHECK(std::abs(nested.volume_exact() - expected_nested) < 1e-4);
}

/// A box moved by the tolerance or a hundred times that keeps the volume the move sweeps.
MINI_TEST("BRep BOP", "Box Against Itself Moved By A Hair") {
    const BRep box = BRep::create_box(4, 3, 2);

    for (const Xform& pose : tumbled_poses()) {
        for (const Vector& by : hair_moves(1e-7))
            MINI_CHECK(adds_up(
                box,
                by,
                pose,
                0.0
            ));

        for (const Vector& by : hair_moves(1e-5)) {
            const double swept =
                6 * std::abs(by[0]) + 8 * std::abs(by[1]) + 12 * std::abs(by[2]);

            MINI_CHECK(adds_up(
                box,
                by,
                pose,
                0.99 * swept
            ));
        }
    }
}

/// A cylinder moved by the tolerance or a hundred times that keeps the volume the move sweeps.
MINI_TEST("BRep BOP", "Cylinder Against Itself Moved By A Hair") {
    const BRep cylinder = BRep::create_cylinder(1.5, 4);

    for (const Xform& pose : tumbled_poses()) {
        for (const Vector& by : hair_moves(1e-7))
            MINI_CHECK(adds_up(
                cylinder,
                by,
                pose,
                0.0
            ));

        for (const Vector& by : hair_moves(1e-5)) {
            const double swept = 12 * std::hypot(by[0], by[1]) +
                2.25 * std::numbers::pi * std::abs(by[2]);

            MINI_CHECK(adds_up(
                cylinder,
                by,
                pose,
                0.99 * swept
            ));
        }
    }
}

/// A cone whose seam line lies a little beside the surface, as one read from a file may.
BRep cone_with_seam_aside(double aside) {

    BRep cone = BRep::create_cone(1.25, 1.5);

    for (const BRepEdge& e : cone.m_edges) {
        if (e.degenerated || e.curve_3d_index < 0)
            continue;

        Curve& seam = cone.m_curves_3d[e.curve_3d_index];

        if (seam.kind() == Curve::Kind::Line)
            seam = seam.transformed(Xform::translation(0, aside, 0));
    }

    return cone;
}

/// A cut that passes the apex of a cone within the move is joined to the seam it ends beside.
MINI_TEST("BRep BOP", "Cone With Its Seam Aside Moved By A Hair") {
    const BRep cone = cone_with_seam_aside(4e-9);

    for (const Xform& pose : tumbled_poses()) {
        for (const Vector& by : hair_moves(1e-5)) {
            const BRep a = cone.transformed(pose);
            const BRep b = cone.transformed(Xform::translation(by[0], by[1], by[2]))
                .transformed(pose);
            bop::Report report;
            bop::apply(
                a,
                b,
                bop::Operation::Union,
                1e-7,
                &report
            );

            MINI_CHECK(report.failure.empty() && report.log.empty());
            MINI_CHECK(adds_up(
                cone,
                by,
                pose,
                0.5 * 1.25 * 1.5 * std::hypot(by[0], by[1])
            ));
        }
    }
}

/// Rounds a hair apart cross at so small an angle that only their edges show where they do.
MINI_TEST("BRep BOP", "Filleted Block Against Itself Moved By A Hair") {
    const BRep box = BRep::create_box(4, 3, 2);
    std::vector<brep_fillet::Edge> edges;

    for (int i = 0; i < box.edge_count(); ++i)
        edges.push_back({i, 0.4});

    const BRep block = brep_fillet::fillet(box, edges);

    for (const Xform& pose : tumbled_poses()) {
        for (const Vector& by : hair_moves(1e-7))
            MINI_CHECK(adds_up(
                block,
                by,
                pose,
                0.0
            ));

        for (const Vector& by : hair_moves(1e-5))
            MINI_CHECK(adds_up(
                block,
                by,
                pose,
                4e-5
            ));
    }
}

/// Freeform walls a hair apart are cut along the curve on which they pass through each other.
MINI_TEST("BRep BOP", "Freeform Walls A Hair Apart Are Cut Where They Cross") {
    const BRep wall = BRep::create_cylinder(2, 3).as_nurbs(false).transformed(
        Xform::scale_xyz(1.0, 1.3, 0.8)
    );

    for (const Xform& pose : tumbled_poses())
        MINI_CHECK(adds_up(
            wall,
            hair_moves(1e-5)[2],
            pose,
            9e-5
        ));
}

/// A cubic that strays from the line between two points within its first or its last twelfth.
static Curve straying(
    const Point& p,
    const Point& q,
    const Vector& stray,
    bool last
) {

    std::vector<double> knots = {0.0, 0.04, 0.08, 1.0};
    int pulled = 1;

    if (last) {
        knots = {0.0, 0.92, 0.96, 1.0};
        pulled = 4;
    }

    const std::array<double, 10> full = {0, 0, 0, 0, knots[1], knots[2], 1, 1, 1, 1};
    std::vector<Point> poles;

    for (int i = 0; i < 6; ++i)
        poles.push_back(p + (q - p) * ((full[i + 1] + full[i + 2] + full[i + 3]) / 3.0));

    poles[pulled] = poles[pulled] + stray;

    return Curve(
        NurbsCurve::create_from_parameters(
            poles,
            std::vector<double>(6, 1.0),
            knots,
            {4, 1, 1, 4},
            3
        )
    );
}

/// A box whose first edge strays from its faces near one end, held to a tenth of the pull.
static BRep strayed_box(bool last, double pull) {

    BRep box = BRep::create_box(4, 3, 2);
    BRepEdge& edge = box.m_edges[0];
    const Point p = box.m_vertices[edge.start_vertex].point;
    const Point q = box.m_vertices[edge.end_vertex].point;
    const Vector out = p + (q - p) * 0.5 - Point(0, 0, 0);
    edge.curve_3d_index = box.add_curve_3d(
        straying(
            p,
            q,
            out.normalized() * pull,
            last
        )
    );
    edge.range = {0.0, 1.0};
    hold(box, edge, 0.1 * pull);

    for (BRepCurveOnSurface& pcurve : edge.pcurves) {
        const Surface& plane = box.m_surfaces[pcurve.surface_index];
        const std::pair<double, double> from = plane.closest_parameters(p);
        const std::pair<double, double> to = plane.closest_parameters(q);
        const std::vector<Point> ends =
            {Point(from.first, from.second, 0), Point(to.first, to.second, 0)};
        const Curve2d on(NurbsCurve::create(false, 1, ends));
        pcurve.curve_2d_index = box.add_curve_2d(on);
        pcurve.range = {on.domain().first, on.domain().second};
    }

    return box;
}

/// CheckEdge: an edge that strays from its faces near an end only is held as far as it strays.
MINI_TEST("BRep BOP", "Edge Straying From Its Faces Near One End") {
    const double common = 3.85 * 2.6 * 1.7;

    for (bool last : {false, true})
        for (double pull : {5e-4, 4e-3})
            for (const Xform& pose : tumbled_poses()) {
                const BRep box = strayed_box(last, pull).transformed(pose);
                const BRep other = BRep::create_box(4, 3, 2).transformed(
                    pose * Xform::translation(0.15, 0.4, 0.3)
                );
                const bop::DS ds = bop::fill(box, other, 1e-7);
                const double held = ds.edges[0].tolerance;

                MINI_CHECK(held > 0.4 * pull);
                MINI_CHECK(held < 0.7 * pull);
                MINI_CHECK(results_hold(
                    box,
                    other,
                    common,
                    24 - common
                ));
            }
}

/// ExtendedTolerance: a vertex for a common part reaches along the part and not aside from it.
MINI_TEST("BRep BOP", "Vertex Of A Common Part Claims Nothing Aside From It") {
    for (const Xform& pose : tumbled_poses())
        for (double size : {0.01, 1.0, 100.0}) {
            const BRep box = BRep::create_box(4 * size, 3 * size, 2 * size).transformed(pose);
            bop::DS ds;
            bop::detail::Filler filler{ds};
            filler.init(box, box);
            const int twin = static_cast<int>(ds.faces.size()) / 2;
            const int part = ds.faces[0].edges.front();
            const bop::Edge& edge = ds.edges[part];
            const Curve& c = ds.curve_of(edge);
            const Point middle = c.point_at(0.5 * (edge.t0 + edge.t1));
            const Vector along = (c.point_at(edge.t1) - middle) * 0.5;
            const double reach = along.magnitude();
            const Vector aside = along.cross(Vector(0.3, 0.5, 0.7)).normalized() * reach;
            const int v = ds.add_vertex(middle, 1e-7);
            filler.extents.push_back({
                part,
                twin,
                v,
                reach,
                2
            });

            for (const std::pair<Vector, bool>& entry :
                {
                    std::pair(along, true),
                    std::pair(along * -1.0, true),
                    std::pair(along + aside * 0.2, true),
                    std::pair(aside, false),
                    std::pair(aside * -1.5, false),
                    std::pair(along + aside * 0.4, false)
                })
                MINI_CHECK(
                    filler.extent_covers(
                        v,
                        0,
                        twin,
                        0,
                        middle + entry.first,
                        1e-7,
                        1e-7
                    ) == entry.second
                );
        }
}

/// A bar between a freeform bulb and a flat back.
static BRep bulb_bar() {

    const Point p0(0, -2, 0);
    const Point p1(0, 2, 0);
    const Curve bulb(
        NurbsCurve::create(false, 4, {p0, Point(4, -7, 0), Point(8, 0, 0), Point(4, 7, 0), p1})
    );
    const BRep profile = brep_sweep::face({bulb, Curve::line(p1, p0)});

    return brep_sweep::extrude(profile, Vector(0, 0, 2));
}

/// The bar with the patch of its bulb cut short of the edges at the end of a direction.
static BRep short_patch(BRep bar, int dir, double share) {

    int bulb = 0;

    for (int s = 0; s < static_cast<int>(bar.m_surfaces.size()); ++s)
        if (bar.m_surfaces[s].kind() != Surface::Kind::Plane)
            bulb = s;

    NurbsSurface patch = bar.m_surfaces[bulb].nurbs();
    const std::pair<double, double> domain = patch.domain(dir);
    const double end = domain.second - share * (domain.second - domain.first);

    if (!patch.trim(dir, {domain.first, end}))
        return bar;

    bar.m_surfaces[bulb] = Surface(patch);

    for (int e = 0; e < bar.edge_count(); ++e) {
        BRepEdge& edge = bar.m_edges[e];
        const std::pair<double, double> range = bar.edge_range(e);

        for (BRepCurveOnSurface& pcurve : edge.pcurves)
            if (pcurve.surface_index == bulb) {
                const Curve on = bop::project(
                    bar.m_curves_3d[edge.curve_3d_index],
                    range.first,
                    range.second,
                    bar.m_surfaces[bulb]
                );
                pcurve.curve_2d_index = bar.add_curve_2d(Curve2d(on));
                pcurve.range = {on.domain().first, on.domain().second};
            }
    }

    bar.update_tolerances();

    return bar;
}

/// A patch that stops short of the edges about it is carried on to them, and no other is.
MINI_TEST("BRep BOP", "Patch That Stops Short Of Its Edges") {
    const BRep bar = bulb_bar();
    const double whole = bar.volume_exact(1e-9);

    MINI_CHECK(!bop::with_patches_reaching(bar, 1e-2).has_value());

    for (int dir : {0, 1})
        for (double share : {0.03, 0.2})
            for (const Xform& pose : tumbled_poses()) {
                const BRep cut = short_patch(bar.transformed(pose), dir, share);
                const std::optional<BRep> carried = bop::with_patches_reaching(cut, 1e-2);

                MINI_CHECK(carried.has_value());
                MINI_CHECK(std::abs(carried->volume_exact(1e-9) - whole) < 1e-6);
                MINI_CHECK(adds_up(
                    *carried,
                    Vector(0.3, 0.2, 0.4),
                    Xform::identity(),
                    1.0
                ));

                bop::Report report;
                const BRep same = bop::apply(
                    cut,
                    BRep::create_box(30, 30, 30).transformed(pose),
                    bop::Operation::Intersection,
                    1e-7,
                    &report
                );

                MINI_CHECK(report.solid);
                MINI_CHECK(report.failure.empty());
                MINI_CHECK(std::abs(held_volume(same, 1e-9) - whole) < 1e-6);
            }
}

/// Freeform walls between loosely held rims are cut where they cross, rims included.
MINI_TEST("BRep BOP", "Freeform Walls Between Loose Rims A Hair Apart") {
    const BRep round = BRep::create_cylinder(2, 3).as_nurbs(false);
    const BRep tight = round.transformed(Xform::scale_xyz(1.0, 1.3, 0.8));

    for (double held : {5e-5, 3e-4}) {
        const BRep wall = loosened(tight, held);

        for (const Xform& pose : tumbled_poses())
            for (int k : {0, 2})
                MINI_CHECK(adds_up(
                    wall,
                    hair_moves(1e-5)[k],
                    pose,
                    5e-5
                ));
    }
}

/// Build a round arm along z with a countersunk bore along x that opens in its skin.
static BRep countersunk_arm() {

    const Point axis(0, 0, 0);
    const Point bore(0, 1.25, 0);
    const Point sink(13.75, 1.25, 0);
    const Point rim(15, 5, 0);
    const Point end(15, 0, 0);
    const BRep half = brep_sweep::face({
        Curve::line(axis, bore),
        Curve::line(bore, sink),
        Curve::line(sink, rim),
        Curve::line(rim, end),
        Curve::line(end, axis)
    });
    const BRep tool = brep_sweep::revolve(
        half,
        axis,
        Vector(1, 0, 0),
        2 * std::numbers::pi
    );
    const BRep bar = BRep::create_cylinder(14, 18).transformed(Xform::translation(0, 0, -9));

    return bop::apply(bar, tool, bop::Operation::Difference);
}

/// A vertex too well placed to grow still reaches the section that passes beside it.
MINI_TEST("BRep BOP", "Countersunk Arm Turned About Its Bore Against Itself") {
    const BRep arm = countersunk_arm();
    const BRep turned = arm.transformed(Xform::rotation_x(5, true));
    const double whole = arm.volume_exact(1e-9);

    for (const Xform& pose : tumbled_poses()) {
        const BRep a = arm.transformed(pose);
        const BRep b = turned.transformed(pose);
        std::array<double, 4> volumes{};
        const std::array<bop::Operation, 4> operations = {
            bop::Operation::Union,
            bop::Operation::Intersection,
            bop::Operation::Difference,
            bop::Operation::Xor
        };

        for (size_t k = 0; k < operations.size(); ++k) {
            bop::Report report;
            const BRep result = bop::apply(
                a,
                b,
                operations[k],
                1e-7,
                &report
            );

            MINI_CHECK(report.failure.empty());
            MINI_CHECK(report.solid);
            volumes[k] = held_volume(result, 1e-9);
        }

        MINI_CHECK(std::abs(volumes[0] + volumes[1] - 2 * whole) < 1e-6 * whole);
        MINI_CHECK(std::abs(volumes[1] + volumes[2] - whole) < 1e-6 * whole);
        MINI_CHECK(std::abs(volumes[0] - volumes[1] - volumes[3]) < 1e-6 * whole);
    }
}

/// A body with those edges rounded whose middle lies at a height within reach of the z axis.
static BRep rounded(
    const BRep& body,
    double height,
    double reach,
    double radius
) {
    std::vector<brep_fillet::Edge> edges;

    for (int e = 0; e < body.edge_count(); ++e) {
        const Curve curve = body.edge_curve(e);
        const std::pair<double, double> domain = curve.domain();
        const Point middle = curve.point_at(0.5 * (domain.first + domain.second));

        if (std::abs(middle[2] - height) < 1e-9 && std::hypot(middle[0], middle[1]) < reach)
            edges.push_back({e, radius});
    }

    return brep_fillet::fillet(body, edges);
}

/// Whether a body adds up with itself moved by each hair of a length in every pose.
static bool hairs_add_up(const BRep& body, double length, double least) {
    for (const Xform& pose : tumbled_poses())
        for (const Vector& by : hair_moves(length))
            if (!adds_up(
                    body,
                    by,
                    pose,
                    least
                ))
                return false;

    return true;
}

/// Two walls that swap sides along the rounded foot of a step cross where no section was drawn.
MINI_TEST("BRep BOP", "Stepped Block With A Rounded Foot Moved By A Hair") {
    const BRep plate = moved(
        BRep::create_box(6, 4, 1),
        0,
        0,
        0.5
    );
    const BRep riser = moved(
        BRep::create_box(3, 4, 1),
        -1.5,
        0,
        1.5
    );
    const BRep step = rounded(
        bop::apply(plate, riser, bop::Operation::Union),
        1,
        0.01,
        0.3
    );

    MINI_CHECK(hairs_add_up(step, 2e-6, 1.5e-5));
    MINI_CHECK(hairs_add_up(step, 1e-5, 7.5e-5));
}

/// The rounds of a bored boss cross their copies at the places where the move is tangent to them.
MINI_TEST("BRep BOP", "Bored Boss With A Rounded Foot Moved By A Hair") {
    const BRep plate = moved(
        BRep::create_box(6, 5, 1),
        0,
        0,
        0.5
    );
    const BRep solid = bop::apply(
        plate,
        moved(
            BRep::create_cylinder(1, 2),
            0,
            0,
            0.5
        ),
        bop::Operation::Union
    );
    const BRep bore = moved(
        BRep::create_cylinder(0.5, 4),
        0,
        0,
        -1
    );
    const BRep boss = rounded(
        bop::apply(solid, bore, bop::Operation::Difference),
        1,
        1.01,
        0.3
    );

    MINI_CHECK(hairs_add_up(boss, 2e-6, 2e-5));
    MINI_CHECK(hairs_add_up(loosened(boss, 2e-6), 1e-5, 1e-4));
}

/// Both rims of a tube are rounded, so three rounds meet their copies along one side.
MINI_TEST("BRep BOP", "Tube With Rounded Rims Moved By A Hair") {
    const BRep bore = moved(
        BRep::create_cylinder(1, 4),
        0,
        0,
        -0.5
    );
    const BRep tube = rounded(
        bop::apply(BRep::create_cylinder(2, 3), bore, bop::Operation::Difference),
        3,
        2.01,
        0.3
    );

    MINI_CHECK(hairs_add_up(tube, 2e-6, 1.8e-5));
    MINI_CHECK(hairs_add_up(loosened(tube, 2e-6), 1e-5, 9e-5));
}

/// Build a half-Viviani solid whose NURBS saddle edges poke past x = 2 in their end knot span.
static BRep end_bulged_viviani(const BRep& tight, double bulge, int& count) {

    BRep loose = tight;
    count = 0;

    for (int e = 0; e < loose.edge_count(); ++e) {
        BRepEdge& edge = loose.m_edges[e];
        const Curve curve = loose.m_curves_3d[edge.curve_3d_index];
        const std::pair<double, double> range = loose.edge_range(e);
        const Point p0 = curve.point_at(range.first);
        const Point p1 = curve.point_at(range.second);
        const Point mid = curve.point_at(0.5 * (range.first + range.second));
        const bool start_apex = p0.distance(Point(2.0, 0.0, 0.0)) < 1e-5;
        const bool end_apex = p1.distance(Point(2.0, 0.0, 0.0)) < 1e-5;

        if ((!start_apex && !end_apex) || !(mid[2] > 0.1))
            continue;

        std::vector<Point> through;

        for (int k = 0; k <= 128; ++k)
            through.push_back(curve.point_at(range.first + (range.second - range.first) * k / 128));

        NurbsCurve fitted = NurbsCurve::create_interpolated(through, CurveNurbsKnotStyle::Uniform);
        int at = fitted.cv_count() - 2;

        if (start_apex)
            at = 1;

        fitted.set_cv(at, fitted.get_cv(at) + Vector(bulge, 0.0, 0.0));
        const std::pair<double, double> dom = fitted.domain();
        edge.curve_3d_index = loose.add_curve_3d(Curve(fitted));
        edge.range = {dom.first, dom.second};
        edge.tolerance = 2e-7;
        ++count;
    }

    loose.update_tolerances();

    return loose;
}

/// An end-span B-spline bulge past a tangent plane is covered by per-span edge deviation.
MINI_TEST("BRep BOP", "Tangent Cylinders With End-Span Saddle Bulge Against Tangent Plane") {
    const BRep cyl_z = BRep::create_cylinder(2.0, 5.0);
    const BRep cyl_y = BRep::create_cylinder(1.0, 8.0).transformed(
        Xform::translation(1.0, 4.0, 0.0) * Xform::rotation_x(90.0, true)
    );
    const BRep tight_base = bop::apply(cyl_z, cyl_y, bop::Operation::Intersection);
    int bulged = 0;
    const BRep loose_base = end_bulged_viviani(tight_base, 1.5e-5, bulged);

    MINI_CHECK(bulged == 2);

    const BRep wall_base = BRep::create_box(1.5, 6.0, 6.0).transformed(
        Xform::translation(1.25, 0.0, 1.5)
    );
    const std::array<bop::Operation, 5> ops = {
        bop::Operation::Intersection,
        bop::Operation::Union,
        bop::Operation::Difference,
        bop::Operation::ReverseDifference,
        bop::Operation::Xor
    };

    for (double scale : {0.5, 1.0, 4.0})
        for (int angle : {0, 35}) {
            const Xform pose = Xform::translation(2.0 * scale, -1.5 * scale, 0.8 * scale) *
                Xform::rotation_z(angle, true) *
                Xform::scale_xyz(scale, scale, scale);
            const BRep tight = tight_base.transformed(pose);
            const BRep loose = loose_base.transformed(pose);
            const BRep wall = wall_base.transformed(pose);

            for (bop::Operation op : ops) {
                bop::Report report;
                const BRep res = bop::apply(
                    loose,
                    wall,
                    op,
                    1e-7 * scale,
                    &report
                );
                const double ref = bop::apply(tight, wall, op).volume_exact(1e-7 * scale);

                MINI_CHECK(report.solid);
                MINI_CHECK(report.failure.empty());
                MINI_CHECK(brep_check::check(res).valid());
                MINI_CHECK(std::abs(res.volume_exact(1e-7 * scale) - ref) < 1e-3 * ref);
            }
        }
}

/// A boss whose rounded foot meets its own copy without a section keeps the slab the move sweeps.
MINI_TEST("BRep BOP", "Turned Boss With A Rounded Foot Keeps The Slab It Sweeps") {
    const BRep block = moved(
        BRep::create_box(3, 3.6, 2),
        0,
        0,
        1
    );
    const BRep boss = rounded(
        block,
        1,
        9,
        0.7
    );
    const BRep plate = moved(
        BRep::create_box(12, 12, 1),
        0,
        0,
        -0.5
    );
    const double hair = 1.84e-6;

    for (double turn : {35.0, 56.0}) {
        const BRep joined = bop::apply(
            plate,
            boss.transformed(Xform::rotation_z(turn, true)),
            bop::Operation::Union
        );
        const BRep body = rounded(
            joined,
            0,
            4,
            0.3
        );
        const double angle = turn * Tolerance::TO_RADIANS;
        const double across = 1.4 + 2.2 * std::cos(angle) + 1.6 * std::sin(angle);

        for (const Xform& pose : tumbled_poses())
            MINI_CHECK(adds_up(
                body,
                Vector(hair, 0, 0),
                pose,
                0.97 * hair * (12 + 2 * across)
            ));
    }
}


/// A barrel wall whose radius waves along the angle, wider half way up than at its rims.
static NurbsSurface waving_wall(
    double radius,
    double height,
    double wave,
    int waves
) {
    const int spans = std::max(96, 8 * waves);
    const double step = 2.0 * Tolerance::PI / spans;
    std::vector<Point> points;

    for (int i = 0; i < spans + 3; ++i) {
        const double angle = (i - 1) * step;
        const double ripple = wave * std::cos(waves * angle) * 3.0 / (2.0 + std::cos(waves * step));

        for (int j = 0; j < 3; ++j) {
            const double inner = j % 2;
            const double r = (radius + 0.1 * height * inner) * 3.0 / (2.0 + std::cos(step)) +
                ripple * (1.0 + 2.0 * inner);
            points.push_back(Point(r * std::cos(angle), r * std::sin(angle), 0.5 * j * height));
        }
    }

    NurbsSurface wall = NurbsSurface::create(
        true,
        false,
        3,
        2,
        spans + 3,
        3,
        points
    );
    wall.set_domain(0, 0.0, 2.0 * Tolerance::PI);
    wall.set_domain(1, 0.0, height);

    return wall;
}

/// A drum inside a waving wall that holds its circular rims to little more than the wave.
static BRep waving_drum(
    double radius,
    double height,
    double wave,
    int waves
) {
    const NurbsSurface wall = waving_wall(
        radius,
        height,
        wave,
        waves
    );
    BRep body = BRep::create_cylinder(radius, height);

    for (Surface& surface : body.m_surfaces)
        if (surface.kind() == Surface::Kind::Cylinder)
            surface = Surface(wall);

    for (BRepEdge& edge : body.m_edges) {
        edge.tolerance = 1.1 * wave + 1e-7;

        if (edge.start_vertex != edge.end_vertex)
            edge.curve_3d_index = body.add_curve_3d(Curve(wall.iso_curve(1, 0.0)));
    }

    for (BRepVertex& vertex : body.m_vertices)
        vertex.tolerance = 1.1 * wave + 1e-7;

    return body;
}

/// The volume between a waving drum and itself turned, on one side.
static double waving_lens(
    double radius,
    double height,
    double wave,
    double sweep
) {
    return 4.0 * (radius * 5.0 / 3.0 + 0.06 * height) * height * wave *
        std::abs(std::sin(0.5 * sweep * Tolerance::PI / 180.0));
}

/// Whether the part common to two drums lacks one side's lenses, and what remains is as many.
static bool lenses_part(
    const BRep& a,
    const BRep& b,
    double lens,
    int lenses
) {
    bop::Report report;
    const BRep common = bop::apply(
        a,
        b,
        bop::Operation::Intersection,
        1e-7,
        &report
    );

    if (!report.failure.empty() ||
        std::abs(a.volume_exact(1e-9) - common.volume_exact(1e-9) - lens) > 0.01 * lens)
        return false;

    const BRep rest = bop::apply(
        a,
        b,
        bop::Operation::Difference,
        1e-7,
        &report
    );

    return report.failure.empty() && brep_check::check(rest).issues.empty() &&
        rest.face_count() >= 2 * lenses;
}

/// A wall that waves through its own turned copy between the same rims is cut at every crossing.
MINI_TEST("BRep BOP", "Waving Wall Turned Between Its Own Rims") {
    for (const Point& pose : {Point(1.0, 0.3, 2e-6), Point(10.0, 1.0, 2e-6)}) {
        const BRep body = waving_drum(
            pose[0],
            pose[1],
            pose[2],
            5
        );
        const BRep turned = body.transformed(Xform::rotation_z(11.0, true));
        const double lens = waving_lens(
            pose[0],
            pose[1],
            pose[2],
            5 * 11.0
        );

        MINI_CHECK(brep_check::check(body).issues.empty());
        MINI_CHECK(lenses_part(
            body,
            turned,
            lens,
            5
        ));
    }
}

/// Crossings closer together than a fixed number of samples along a rim are all seen.
MINI_TEST("BRep BOP", "Waving Wall With More Waves Than Samples") {
    const BRep body = waving_drum(
        1.0,
        0.3,
        2e-6,
        24
    );
    const BRep turned = body.transformed(Xform::rotation_z(4.0, true));
    const double lens = waving_lens(
        1.0,
        0.3,
        2e-6,
        24 * 4.0
    );

    MINI_CHECK(lenses_part(
        body,
        turned,
        lens,
        24
    ));
}


/// A boss held more loosely than it is moved is not refused for a dip its edges cannot tell.
MINI_TEST("BRep BOP", "Loosely Held Boss Moved Less Than Its Edges Allow") {
    const BRep block = moved(
        BRep::create_box(4, 3.9, 2),
        0,
        0,
        1
    );
    const BRep boss = rounded(
        block,
        1,
        9,
        0.28
    );
    const BRep plate = moved(
        BRep::create_box(12, 12, 1),
        0,
        0,
        -0.5
    );
    const BRep joined = bop::apply(
        plate,
        boss.transformed(Xform::rotation_z(21.25, true)),
        bop::Operation::Union
    );
    const BRep body = loosened(
        rounded(
            joined,
            0,
            4,
            0.45
        ),
        5e-6
    );
    const double whole = body.volume_exact(1e-7);
    const double swept = 1.84e-6 * 23;

    for (const Xform& pose : tumbled_poses()) {
        const BRep a = body.transformed(pose);
        const BRep b = body.transformed(Xform::translation(1.84e-6, 0, 0)).transformed(pose);
        bop::Report met;
        bop::Report joint;
        const BRep both = bop::apply(
            a,
            b,
            bop::Operation::Intersection,
            1e-7,
            &met
        );
        const BRep either = bop::apply(
            a,
            b,
            bop::Operation::Union,
            1e-7,
            &joint
        );

        MINI_CHECK(met.failure.empty() && joint.failure.empty());
        MINI_CHECK(std::abs(both.volume_exact(1e-7) - whole) < swept);
        MINI_CHECK(std::abs(either.volume_exact(1e-7) - whole) < swept);
    }
}

/// A rod along x of radius 1 whose rounded end starts an angle before the apex of the rounding.
static BRep rounded_rod(double before) {
    const double radius = 0.5;
    const double half = radius / std::sqrt(2.0);
    const Point centre(2 + radius * std::sin(before), 0, 1 - radius * std::cos(before));
    const Point start(2, 0, 1);
    const Point end(centre[0] + radius, 0, centre[2]);
    const Point foot(end[0], 0, 0);

    return brep_sweep::revolve(
        brep_sweep::face({
            Curve::line(Point(0, 0, 0), Point(0, 0, 1)),
            Curve::line(Point(0, 0, 1), start),
            brep_sweep::arc(start, Point(centre[0] + half, 0, centre[2] + half), end),
            Curve::line(end, foot),
            Curve::line(foot, Point(0, 0, 0))
        }),
        Point(0, 0, 0),
        Vector(1, 0, 0)
    );
}

/// The edge that a face on a torus uses twice, -1 for none.
static int torus_seam(const BRep& body) {
    for (const BRepFace& face : body.m_faces) {
        std::vector<int> used;

        if (body.m_surfaces[face.surface_index].kind() != Surface::Kind::Torus)
            continue;

        for (const BRepRef& wire : face.wires)
            for (const BRepRef& use : body.m_wires[wire.index].edges) {
                if (std::find(used.begin(), used.end(), use.index) != used.end())
                    return use.index;

                used.push_back(use.index);
            }
    }

    return -1;
}

/// The number of pieces of an edge of the first operand common with pieces of its copy.
static int pieces_united(const bop::DS& ds, int edge) {

    int count = 0;

    for (int own : ds.edges[ds.edge_offset[0] + edge].blocks)
        for (int other : ds.edges[ds.edge_offset[1] + edge].blocks)
            if (ds.blocks[own].common >= 0 && ds.blocks[own].common == ds.blocks[other].common)
                ++count;

    return count;
}

/// Rims that cross at the apex of a rounding are one before it where 8e-8 apart, two where 3e-7.
MINI_TEST("BRep BOP", "Rim Pieces Between The Same Vertices Are One Within Their Tolerances") {
    const std::array<double, 2> before = {0.008, 0.03};
    const std::array<int, 2> united = {1, 0};
    const double swept = Tolerance::PI * 1e-5;

    for (size_t k = 0; k < before.size(); ++k) {
        const BRep rod = rounded_rod(before[k]);
        const int seam = torus_seam(rod);
        const double whole = rod.volume_exact(1e-9);

        MINI_CHECK(seam >= 0);

        for (const Xform& pose : tumbled_poses()) {
            const BRep a = rod.transformed(pose);
            const BRep b = rod.transformed(Xform::translation(1e-5, 0, 0)).transformed(pose);

            MINI_CHECK(pieces_united(bop::fill(a, b, 1e-7), seam) == united[k]);
            MINI_CHECK(results_hold(
                a,
                b,
                whole - swept,
                swept,
                1e-6
            ));
        }
    }
}

/// A step held within 5e-3 meets itself moved as far: mended cuts hold the slab and say so.
MINI_TEST("BRep BOP", "Loosely Held Step Moved As Far As Its Edges Are Held") {
    const BRep plate = moved(
        BRep::create_box(6, 4, 1),
        0,
        0,
        0.5
    );
    const BRep riser = moved(
        BRep::create_box(3, 4, 1),
        -1.5,
        0,
        1.5
    );
    const BRep tight = rounded(
        bop::apply(plate, riser, bop::Operation::Union),
        1,
        0.01,
        0.3
    );
    const BRep step = loosened(tight, 5e-3);
    const double whole = tight.volume_exact(1e-9);
    const double swept = 5e-3 * 8;
    const std::array<bop::Operation, 5> operations = {
        bop::Operation::Intersection,
        bop::Operation::Union,
        bop::Operation::Difference,
        bop::Operation::ReverseDifference,
        bop::Operation::Xor
    };
    const std::array<double, 5> volumes = {whole - swept, whole + swept, swept, swept, 2 * swept};

    for (const Xform& pose : tumbled_poses()) {
        const BRep a = step.transformed(pose);
        const BRep b = step.transformed(Xform::translation(5e-3, 0, 0)).transformed(pose);
        bop::Report met;
        bop::Report joint;
        bop::apply(
            a,
            b,
            bop::Operation::Intersection,
            1e-7,
            &met
        );
        bop::apply(
            a,
            b,
            bop::Operation::Union,
            1e-7,
            &joint
        );
        bop::Report plain;
        bop::apply(
            plate.transformed(pose),
            riser.transformed(pose),
            bop::Operation::Union,
            0.0,
            &plain
        );
        MINI_CHECK(met.failure.empty() && joint.failure.empty());
        MINI_CHECK(met.attempts == std::vector<std::string>{"cuts mended"});
        MINI_CHECK(joint.attempts == std::vector<std::string>{"cuts mended"});
        MINI_CHECK(plain.failure.empty() && plain.attempts.empty());
        for (int i = 0; i < 5; ++i)
            MINI_CHECK(honest(
                a,
                b,
                operations[i],
                volumes[i],
                0.25 * swept
            ));
    }
}

namespace {

/// A straight cubic from p to q whose poles, and so its parameter, crowd toward q.
Curve uneven_line(const Point& p, const Point& q) {

    std::vector<Point> poles;

    for (double w : {0.0, 0.1, 0.8, 1.0})
        poles.emplace_back(
            p[0] + w * (q[0] - p[0]),
            p[1] + w * (q[1] - p[1]),
            p[2] + w * (q[2] - p[2])
        );

    return Curve(NurbsCurve::create(false, 3, poles));
}

/// A unit cube behind the plane y = 0 whose front bottom edge is parametrized unevenly.
BRep uneven_cube() {

    const std::vector<Curve> outline{
        Curve::line(Point(0, -1, 0), Point(1, -1, 0)),
        Curve::line(Point(1, -1, 0), Point(1, 0, 0)),
        uneven_line(Point(1, 0, 0), Point(0, 0, 0)),
        Curve::line(Point(0, 0, 0), Point(0, -1, 0))
    };

    return brep_sweep::extrude(brep_sweep::face(outline), Vector(0, 0, 1));
}

/// The tolerance of the loosest edge of a shape.
double loosest_edge(const BRep& b) {

    double loosest = 0.0;

    for (const BRepEdge& e : b.m_edges)
        loosest = std::max(loosest, e.tolerance);

    return loosest;
}

}

MINI_TEST("BRep BOP", "Shared Edge Keeps Its Own Parameters On The Other Face") {

    const std::vector<Curve> square = brep_sweep::polygon(
        {Point(0, 0, 0), Point(1, 0, 0), Point(1, 1, 0), Point(0, 1, 0)}
    );
    const BRep cube = brep_sweep::extrude(brep_sweep::face(square), Vector(0, 0, 1));
    const BRep uneven = uneven_cube();
    MINI_CHECK(cube.is_valid());
    MINI_CHECK(uneven.is_valid());

    for (const Xform& pose : tumbled_poses()) {
        const BRep a = cube.transformed(pose);
        const BRep b = uneven.transformed(pose);
        bop::Report report;
        const BRep joined = bop::apply(
            a,
            b,
            bop::Operation::Union,
            1e-7,
            &report
        );
        MINI_CHECK(report.failure.empty());
        MINI_CHECK(loosest_edge(joined) < 1e-6);
        MINI_CHECK(std::abs(joined.volume_exact() - 2.0) < 1e-9);
    }
}

/// Walls farther apart than their tolerances bound the result each where it is the right one.
MINI_TEST("BRep BOP", "Box Moved Beyond Its Tolerances Keeps The Right Walls") {
    const BRep box = BRep::create_box(4, 3, 2);

    for (const Xform& pose : tumbled_poses()) {
        for (const Vector& by : hair_moves(1e-6)) {
            const Xform move = Xform::translation(by[0], by[1], by[2]);
            const BRep a = box.transformed(pose);
            const BRep b = box.transformed(move).transformed(pose);
            const double shared =
                (4 - std::abs(by[0])) * (3 - std::abs(by[1])) * (2 - std::abs(by[2]));
            bop::Report met;
            bop::Report joint;
            const BRep both = bop::apply(
                a,
                b,
                bop::Operation::Intersection,
                1e-7,
                &met
            );
            const BRep either = bop::apply(
                a,
                b,
                bop::Operation::Union,
                1e-7,
                &joint
            );

            MINI_CHECK(met.failure.empty() && joint.failure.empty());
            MINI_CHECK(std::abs(both.volume_exact(1e-10) - shared) < 1e-9);
            MINI_CHECK(std::abs(either.volume_exact(1e-10) - 48 + shared) < 1e-9);
        }
    }
}

/// A freeform lid over a flat patch, lifted by base and by rise in a strip beside the edge at +x.
static NurbsSurface strip_lid(const NurbsSurface& flat, double base, double rise) {
    const std::pair<double, double> du = flat.domain(0);
    const std::pair<double, double> dv = flat.domain(1);
    int nu = 4;
    int nv = 200;

    const Point from = flat.point_at(du.first, dv.first);

    if (std::abs(flat.point_at(du.second, dv.first)[0] - from[0]) > 0.5)
        std::swap(nu, nv);

    NurbsSurface lid = NurbsSurface::create(
        false,
        false,
        3,
        3,
        nu,
        nv,
        std::vector<Point>(nu * nv)
    );
    lid.set_domain(0, du.first, du.second);
    lid.set_domain(1, dv.first, dv.second);

    for (int i = 0; i < nu; ++i) {
        const double u = (lid.nurbsknot(0, i) + lid.nurbsknot(0, i + 1) + lid.nurbsknot(0, i + 2)) /
            3.0;

        for (int j = 0; j < nv; ++j) {
            const double v = (lid.nurbsknot(1, j) + lid.nurbsknot(1, j + 1) +
                lid.nurbsknot(1, j + 2)) /
                3.0;
            const Point p = flat.point_at(u, v);
            const double t = std::clamp((p[0] - 0.48) / 0.02, 0.0, 1.0);
            lid.set_cv(i, j, Point(p[0], p[1], p[2] + base + rise * t * t));
        }
    }

    return lid;
}

/// A long box under such a lid, its edges and vertices held as loosely as the lid is lifted.
static BRep lidded_box(double base, double rise) {
    BRep body = BRep::create_box(1.0, 100.0, 100.0);

    for (Surface& surface : body.m_surfaces) {
        const std::pair<double, double> du = surface.domain(0);
        const std::pair<double, double> dv = surface.domain(1);
        const double u = 0.5 * (du.first + du.second);

        if (surface.point_at(u, 0.5 * (dv.first + dv.second))[2] > 49.0) {
            surface = Surface(strip_lid(surface.nurbs(), base, rise));
        }
    }

    for (BRepEdge& edge : body.m_edges) {
        edge.tolerance = 0.05;
    }

    for (BRepVertex& vertex : body.m_vertices) {
        vertex.tolerance = 0.05;
    }

    return body;
}

/// A lid above another but in a strip within its loose edge leaves the other lid unchecked.
MINI_TEST("BRep BOP", "Gap Beside Loose Edge Parts No Lids") {
    const BRep high = lidded_box(2e-3, 0.0);
    const BRep low = lidded_box(0.0, 2e-2);
    const std::vector<Xform> poses = {
        Xform::translation(0.0, 0.0, 0.0),
        Xform::rotation_z(90.0, true),
        Xform::translation(3.0, -2.0, 5.0) * Xform::rotation(Vector(1.0, 1.0, 1.0), 30.0, true)
    };

    for (const Xform& pose : poses) {
        const BRep a = high.transformed(pose);
        const BRep b = low.transformed(pose);

        for (const bop::Operation op : {
                 bop::Operation::Intersection,
                 bop::Operation::Union,
                 bop::Operation::Difference,
                 bop::Operation::ReverseDifference
             }) {
            bop::Report report;
            const BRep result = bop::apply(
                a,
                b,
                op,
                1e-7,
                &report
            );
            (void)result;

            MINI_CHECK(report.checked == 1);
        }
    }
}

/// A box with a cap off its rim meets a turned copy: the later readings ask no point again.
MINI_TEST("BRep BOP", "Mended Reading Recalls The Sides Told Before") {
    BRep box = BRep::create_box(1, 1, 1);

    for (const BRepFace& f : box.m_faces) {
        Surface& s = box.m_surfaces[f.surface_index];

        if (s.distance(Point(0, 0, 0.5)) < 1e-9)
            s = s.transformed(Xform::translation(0, 0, 0.002));
    }

    box.update_tolerances();

    const BRep turned = box.transformed(
        Xform::rotation_z(2, true) * Xform::rotation_x(2, true) * Xform::rotation_y(1, true)
    );

    for (const Xform& pose : tumbled_poses()) {
        const BRep a = box.transformed(pose);
        const BRep b = turned.transformed(pose);
        bop::Report report;
        bop::apply(
            a,
            b,
            bop::Operation::Union,
            0.0,
            &report
        );

        MINI_CHECK(report.recalled > 0);
    }
}

MINI_TEST("BRep BOP", "Report Names The Loosest Vertex And Edge With What Was Given") {
    const std::vector<Xform> poses = {
        Xform::translation(0.0, 0.0, 0.0),
        Xform::rotation_z(90.0, true),
        Xform::translation(3.0, -2.0, 5.0) * Xform::rotation(Vector(1.0, 1.0, 1.0), 30.0, true)
    };

    for (const Xform& pose : poses) {
        for (const double given : {0.0, 1e-4}) {
            BRep box = BRep::create_box(2.0, 2.0, 2.0);

            for (BRepVertex& vertex : box.m_vertices)
                vertex.tolerance = std::max(vertex.tolerance, given);

            const BRep a = box.transformed(pose);
            const BRep b = BRep::create_box(2.0, 2.0, 2.0)
                .transformed(pose * Xform::translation(1.0, 0.5, 0.25));
            bop::Report report;
            const BRep result = bop::apply(
                a,
                b,
                bop::Operation::Union,
                1e-7,
                &report
            );
            const bop::Loosest& vertex = report.loosest_vertex;
            const bop::Loosest& edge = report.loosest_edge;

            MINI_CHECK(report.failure.empty() && vertex.index >= 0 && edge.index >= 0);

            for (const BRepVertex& v : result.m_vertices)
                MINI_CHECK(v.tolerance <= vertex.tolerance);

            for (const BRepEdge& e : result.m_edges)
                MINI_CHECK(e.tolerance <= edge.tolerance);

            MINI_CHECK(vertex.tolerance == result.m_vertices[vertex.index].tolerance);
            MINI_CHECK(edge.tolerance == result.m_edges[edge.index].tolerance);
            MINI_CHECK(vertex.given >= std::max(given, 1e-7) && edge.given >= 1e-7);
            MINI_CHECK(vertex.ratio == vertex.tolerance / vertex.given);
            MINI_CHECK(edge.ratio == edge.tolerance / edge.given);
            MINI_CHECK(given == 0.0 || (vertex.tolerance >= given && vertex.ratio < 1.5));
        }
    }
}

/// The feet a cut drawing asks for are found again by the drawing of a copy.
MINI_TEST("BRep BOP", "Cut Drawing Of A Copy Asks No Foot Again") {
    BRep box = BRep::create_box(1, 1, 1);

    for (const BRepFace& f : box.m_faces) {
        Surface& s = box.m_surfaces[f.surface_index];

        if (s.distance(Point(0, 0, 0.5)) < 1e-9)
            s = s.transformed(Xform::translation(0, 0, 0.002));
    }

    box.update_tolerances();

    const BRep turned = box.transformed(
        Xform::rotation_z(2, true) * Xform::rotation_x(2, true) * Xform::rotation_y(1, true)
    );

    for (const Xform& pose : tumbled_poses()) {
        const BRep a = box.transformed(pose).as_nurbs(false);
        const BRep b = turned.transformed(pose).as_nurbs(false);
        const bop::DS ds = bop::fill(a, b, 0.0);
        bop::Feet feet;
        bop::DS first = ds;
        first.feet = &feet;
        bop::draw_missing_cuts(first, false);
        const std::size_t kept = feet.uv.size();
        bop::DS second = ds;
        second.feet = &feet;
        bop::draw_missing_cuts(second, false);

        MINI_CHECK(kept > 0);
        MINI_CHECK(feet.uv.size() == kept);
    }
}
