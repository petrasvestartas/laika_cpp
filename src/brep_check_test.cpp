#include "bop.h"
#include "brep_check.h"
#include "brep_measure.h"
#include "brep_sweep.h"
#include "mini_test.h"
#include "tolerance.h"
#include "xform.h"
#include <cmath>
#include <tuple>

using namespace laika_cpp;
using namespace laika_cpp::mini_test;

namespace {

/// The model moved along the axes.
BRep moved(
    BRep b,
    double x,
    double y,
    double z
) {
    b.transform(Xform::translation(x, y, z));

    return b;
}

/// Whether the check of a model reports a status.
bool flags(const BRep& b, brep_check::Status status) {
    return brep_check::check(b).has(status);
}

/// The first degenerated edge, or -1.
int degenerated(const BRep& b) {
    for (int i = 0; i < b.edge_count(); ++i)
        if (b.m_edges[i].degenerated)
            return i;

    return -1;
}

/// The first edge that is a seam on its first support, or -1.
int seam(const BRep& b) {
    for (int i = 0; i < b.edge_count(); ++i)
        if (!b.m_edges[i].pcurves.empty() && b.m_edges[i].pcurves[0].curve_2d_index_2 >= 0)
            return i;

    return -1;
}

/// A flat face from the corners of its rim and of a hole.
BRep square(const std::vector<Point>& outer, const std::vector<Point>& hole = {}) {
    std::vector<Point> loop = outer;
    loop.push_back(outer[0]);
    std::vector<std::vector<Polyline>> holes(1);

    if (!hole.empty()) {
        std::vector<Point> inner = hole;
        inner.push_back(hole[0]);
        holes[0].push_back(Polyline(inner));
    }

    return BRep::from_polylines({Polyline(loop)}, holes);
}

}

MINI_TEST("BRep Check", "Primitives Valid") {
    const std::vector<BRep> primitives = {
        BRep::create_box(2, 3, 4),
        BRep::create_cylinder(1, 2),
        BRep::create_sphere(1.5),
        BRep::create_cone(1, 2),
        BRep::create_frustum(2, 1, 3),
        BRep::create_pyramid(2, 1),
        BRep::create_torus(3, 1),
        BRep::create_block_with_hole(
            4,
            4,
            2,
            1
        )
    };

    for (const BRep& b : primitives) {
        const brep_check::Report report = brep_check::check(b);

        MINI_CHECK(report.valid());
        MINI_CHECK(report.summary() == "valid");
        MINI_CHECK(b.is_valid());
        MINI_CHECK(b.is_solid());
    }
}

MINI_TEST("BRep Check", "Booleans Valid") {
    const BRep box = BRep::create_box(2, 2, 2);
    const std::vector<BRep> results = {
        bop::apply(
            box,
            moved(
                box,
                1,
                1,
                1
            ),
            bop::Operation::Union
        ),
        bop::apply(
            box,
            moved(
                BRep::create_cylinder(0.5, 4),
                0.2,
                0,
                -2
            ),
            bop::Operation::Difference
        ),
        bop::apply(box, BRep::create_sphere(1.2), bop::Operation::Intersection)
    };

    for (const BRep& b : results)
        MINI_CHECK(brep_check::check(b).valid());
}

MINI_TEST("BRep Check", "Bad Reference") {
    BRep b = BRep::create_box(2, 2, 2);
    b.m_edges[0].start_vertex = 99;

    MINI_CHECK(flags(b, brep_check::Status::BadReference));
    MINI_CHECK(!b.is_valid());
}

MINI_TEST("BRep Check", "Vertex Off Edge") {
    BRep b = BRep::create_box(2, 2, 2);
    b.m_vertices[0].point = b.m_vertices[0].point + Vector(0.1, 0, 0);
    const brep_check::Report report = brep_check::check(b);

    MINI_CHECK(report.has(brep_check::Status::VertexOffEdge));
    MINI_CHECK(!report.has(brep_check::Status::EdgeOffPCurve));
    MINI_CHECK(b.is_valid());
}

MINI_TEST("BRep Check", "Edge Off PCurve") {
    BRep b = BRep::create_cylinder(1, 2);
    const int c = b.m_edges[seam(b)].curve_3d_index;
    b.m_curves_3d[c] = b.m_curves_3d[c].transformed(Xform::translation(0.01, 0, 0));

    MINI_CHECK(flags(b, brep_check::Status::EdgeOffPCurve));
}

MINI_TEST("BRep Check", "Same Parameter") {
    BRep b = BRep::create_box(2, 2, 2);
    const Point a = b.m_vertices[b.m_edges[0].start_vertex].point;
    const Point z = b.m_vertices[b.m_edges[0].end_vertex].point;
    b.m_edges[0].curve_3d_index = b.add_curve_3d(
        Curve(NurbsCurve::create(false, 2, {a, a + (z - a) * 0.9, z}))
    );
    b.m_edges[0].range = {0.0, 0.0};
    const brep_check::Report report = brep_check::check(b);

    MINI_CHECK(report.has(brep_check::Status::SameParameter));
    MINI_CHECK(!report.has(brep_check::Status::EdgeOffPCurve));
    MINI_CHECK(b.is_valid());
}

MINI_TEST("BRep Check", "Bad Range") {
    BRep b = BRep::create_box(2, 2, 2);
    b.m_edges[0].range = {1.0, 0.5};

    MINI_CHECK(flags(b, brep_check::Status::BadRange));
}

MINI_TEST("BRep Check", "PCurve Self Intersect") {
    BRep b = square({Point(0, 0, 0), Point(4, 0, 0), Point(4, 4, 0), Point(0, 4, 0)});
    BRepCurveOnSurface& use = b.m_edges[0].pcurves[0];
    const Point a = b.m_curves_2d[use.curve_2d_index].point_at(b.pcurve_range(use).first);
    const Point z = b.m_curves_2d[use.curve_2d_index].point_at(b.pcurve_range(use).second);
    const Vector d = z - a;
    const std::vector<Point> loop = {
        a,
        a + d * 0.7 + Vector(-d[1], d[0], 0) * 0.2,
        a + d * 0.7 + Vector(d[1], -d[0], 0) * 0.2,
        a + d * 0.3 + Vector(d[1], -d[0], 0) * 0.2,
        a + d * 0.3 + Vector(-d[1], d[0], 0) * 0.2,
        z
    };
    use.curve_2d_index = b.add_curve_2d(Curve2d(NurbsCurve::create(false, 1, loop)));
    use.range = {0.0, 0.0};

    MINI_CHECK(flags(b, brep_check::Status::PCurveSelfIntersect));
}

MINI_TEST("BRep Check", "Loop Self Intersect") {
    const BRep b = square({Point(0, 0, 0), Point(4, 4, 0), Point(4, 0, 0), Point(0, 2, 0)});

    MINI_CHECK(flags(b, brep_check::Status::LoopSelfIntersect));
}

/// Chords of two close circles cross though the circles do not.
MINI_TEST("BRep Check", "Curves Under Crossing Chords") {
    const Curve2d outer = Curve::circle(
        Point(0, 0, 0),
        Vector(1, 0, 0),
        Vector(0, 1, 0),
        1.0
    );
    const Curve2d inner = Curve::circle(
        Point(0, 0, 0),
        Vector(1, 0, 0),
        Vector(0, 1, 0),
        0.99999
    );
    Point at;

    MINI_CHECK(!brep_check::crossing(
        outer,
        0.0,
        0.4,
        inner,
        0.05,
        0.42,
        at
    ));

    const Curve2d line = Curve2d::line(
        0.5,
        0.0,
        1.5,
        1.0
    );

    MINI_CHECK(
        brep_check::crossing(
            outer,
            0.0,
            1.0,
            line,
            line.domain().first,
            line.domain().second,
            at
        )
    );
    MINI_CHECK(
        at.distance(Point(0.25 * (std::sqrt(7.0) + 1.0), 0.25 * (std::sqrt(7.0) - 1.0), 0)) < 1e-9
    );
}

/// A wire that touches itself at a vertex crosses nowhere; a flatter arc is crossed twice.
MINI_TEST("BRep Check", "Arc Through A Vertex Of Its Wire") {
    const Point tip(2 * std::cos(1.08), 2 * std::sin(1.08), 0);
    BRep b = square({Point(2, 0, 0), Point(-2, 0, 0), tip});
    BRepCurveOnSurface& use = b.m_edges[0].pcurves[0];
    const Curve2d chord = b.m_curves_2d[use.curve_2d_index];
    const Curve2d next = b.m_curves_2d[b.m_edges[1].pcurves[0].curve_2d_index];
    const Point a = chord.point_at(chord.domain().first);
    const Point z = chord.point_at(chord.domain().second);
    const Point n0 = next.point_at(next.domain().first);
    const Point n1 = next.point_at(next.domain().second);
    Point v;

    if (n0.distance(z) < n1.distance(z))
        v = n1;
    else
        v = n0;

    const Point c((a[0] + z[0]) / 2, (a[1] + z[1]) / 2, 0);
    const double r = a.distance(c);
    const Vector x = (a - c) / r;
    const Vector up(-x[1], x[0], 0);
    double side;

    if (up.dot(v - c) < 0)
        side = -1.0;
    else
        side = 1.0;

    const Vector y = up * side;
    use.range = {0.0, 0.0};
    use.curve_2d_index = b.add_curve_2d(Curve2d(
        Curve::circle(
            c,
            x,
            y,
            r,
            0.0,
            Tolerance::PI
        )
    ));

    MINI_CHECK(!flags(b, brep_check::Status::LoopSelfIntersect));

    b.m_curves_2d[use.curve_2d_index] = Curve2d(
        Curve::ellipse(
            c,
            x,
            y,
            r,
            0.95 * r,
            0.0,
            Tolerance::PI
        )
    );

    MINI_CHECK(flags(b, brep_check::Status::LoopSelfIntersect));
}

MINI_TEST("BRep Check", "Loops Intersect") {
    const BRep b = square(
        {Point(0, 0, 0), Point(4, 0, 0), Point(4, 4, 0), Point(0, 4, 0)},
        {Point(3, 1, 0), Point(5, 1, 0), Point(5, 3, 0), Point(3, 3, 0)}
    );

    MINI_CHECK(flags(b, brep_check::Status::LoopsIntersect));
}

MINI_TEST("BRep Check", "Wire Open") {
    BRep b = BRep::create_box(2, 2, 2);
    b.m_wires[0].edges.pop_back();

    MINI_CHECK(flags(b, brep_check::Status::WireOpen));
    MINI_CHECK(!b.is_valid());
}

MINI_TEST("BRep Check", "Wire Open UV") {
    BRep b = BRep::create_cylinder(1, 2);
    const int s = seam(b);
    const int side = b.m_edges[s].pcurves[0].surface_index;

    for (BRepEdge& e : b.m_edges)
        if (&e != &b.m_edges[s] && !e.degenerated)
            for (BRepCurveOnSurface& use : e.pcurves)
                if (use.surface_index == side) {
                    use.curve_2d_index = b.add_curve_2d(
                        b.m_curves_2d[use.curve_2d_index].shifted(Tolerance::TWO_PI, 0.0)
                    );
                    const brep_check::Report report = brep_check::check(b);

                    MINI_CHECK(report.has(brep_check::Status::WireOpenUV));
                    MINI_CHECK(!report.has(brep_check::Status::EdgeOffPCurve));
                    MINI_CHECK(report.summary().find("only modulo a period") != std::string::npos);

                    return;
                }
}

/// A gap in uv is open unless the vertices at its ends reach half of it.
MINI_TEST("BRep Check", "Wire Open UV Within Two Vertex Tolerances") {
    BRep b = BRep::create_box(2, 2, 2);
    BRepCurveOnSurface& use = b.m_edges[0].pcurves[0];
    const Surface& s = b.m_surfaces[use.surface_index];
    const Point at = b.m_curves_2d[use.curve_2d_index].point_at(b.pcurve_range(use).first);
    const double gap = s.point_at(at[0], at[1]).distance(s.point_at(at[0] + 0.1, at[1]));
    use.curve_2d_index = b.add_curve_2d(b.m_curves_2d[use.curve_2d_index].shifted(0.1, 0.0));

    for (double reach : {0.6, 0.4}) {
        for (BRepVertex& v : b.m_vertices)
            v.tolerance = reach * gap;

        MINI_CHECK(flags(b, brep_check::Status::WireOpenUV) == (reach < 0.5));
    }
}

MINI_TEST("BRep Check", "Loop Orientation") {
    BRep b = square({Point(0, 0, 0), Point(4, 0, 0), Point(4, 4, 0), Point(0, 4, 0)});
    b.m_faces[0].wires[0].orientation = brep_reverse(b.m_faces[0].wires[0].orientation);

    MINI_CHECK(flags(b, brep_check::Status::LoopOrientation));
    MINI_CHECK(b.is_valid());
}

/// Thin crescent loops whose chords cut off more than the crescent holds use pcurve area.
MINI_TEST("BRep Check", "Loop Orientation Of A Thin Crescent") {
    BRep turned = BRep::create_cylinder(1, 1);
    turned.transform(Xform::rotation_z(Tolerance::PI));
    const BRep shifted = moved(
        BRep::create_cylinder(1, 1),
        -1e-3,
        0,
        0
    );
    BRep b = bop::apply(turned, shifted, bop::Operation::Difference);

    MINI_CHECK(b.is_solid() && brep_check::check(b).valid());

    for (BRepFace& face : b.m_faces) {
        if (b.m_surfaces[face.surface_index].kind() == Surface::Kind::Plane) {
            face.wires[0].orientation = brep_reverse(face.wires[0].orientation);
        }
    }

    const brep_check::Report report = brep_check::check(b);
    int count = 0;
    for (const brep_check::Issue& issue : report.issues) {
        if (issue.status == brep_check::Status::LoopOrientation) {
            ++count;
        }
    }

    MINI_CHECK(count == 2);
}

/// A tiny face far from the origin: its area is taken about a point of its own.
MINI_TEST("BRep Check", "Loop Orientation Far Along The Parameters") {
    const BRep box = BRep::create_box(2e4, 2e4, 2e4);
    const double d = 2e4 - 1e-4;

    MINI_CHECK(
        brep_check::check(
            bop::apply(
                box,
                moved(
                    box,
                    d,
                    d,
                    d
                ),
                bop::Operation::Intersection
            )
        )
            .valid()
    );
}

MINI_TEST("BRep Check", "Seam Boundary") {
    BRep b = BRep::create_cylinder(1, 2);
    b.m_edges[seam(b)].pcurves[0].curve_2d_index_2 = -1;

    MINI_CHECK(flags(b, brep_check::Status::SeamBoundary));
}

/// A vertex whose ball covers its edges passes, as in OCCT's own results.
MINI_TEST("BRep Check", "Tolerance Out Of Proportion") {
    BRep b = BRep::create_sphere(10);
    b.m_edges[degenerated(b)].tolerance = 1.37;

    MINI_CHECK(flags(b, brep_check::Status::ToleranceOutOfProportion));

    BRep box = BRep::create_box(2, 2, 2);
    box.m_edges[0].tolerance = 1e-4;
    brep_check::Options options;
    options.reference_tolerance = 1e-7;

    MINI_CHECK(!flags(box, brep_check::Status::ToleranceOutOfProportion));
    MINI_CHECK(brep_check::check(box, options).has(brep_check::Status::ToleranceOutOfProportion));

    box.m_vertices[0].tolerance = 1.5;

    MINI_CHECK(!flags(box, brep_check::Status::ToleranceOutOfProportion));
}

MINI_TEST("BRep Check", "Edge Uses") {
    BRep b = BRep::create_box(2, 2, 2);
    b.m_shells[0].faces.push_back(b.m_shells[0].faces[0]);

    MINI_CHECK(flags(b, brep_check::Status::EdgeUses));
    MINI_CHECK(!b.is_solid());
}

MINI_TEST("BRep Check", "Shell Open") {
    BRep b = BRep::create_box(2, 2, 2);
    b.m_shells[0].faces.pop_back();

    MINI_CHECK(flags(b, brep_check::Status::ShellOpen));
    MINI_CHECK(flags(b, brep_check::Status::EdgeUses));
    MINI_CHECK(b.is_valid());
    MINI_CHECK(!b.is_solid());
}

MINI_TEST("BRep Check", "Shell Not Orientable") {
    BRep b = BRep::create_box(2, 2, 2);
    b.m_shells[0].faces[0].orientation = brep_reverse(b.m_shells[0].faces[0].orientation);

    MINI_CHECK(flags(b, brep_check::Status::ShellNotOrientable));
    MINI_CHECK(!b.is_solid());
}

MINI_TEST("BRep Check", "Solid Inside Out") {
    BRep b = BRep::create_cylinder(1, 2);
    b.m_solids[0].shells[0].orientation = brep_reverse(b.m_solids[0].shells[0].orientation);
    const brep_check::Report report = brep_check::check(b);

    MINI_CHECK(report.has(brep_check::Status::SolidInsideOut));
    MINI_CHECK(report.issues.size() == 1);
    MINI_CHECK(b.is_solid());
}

/// A volume below what the faces' tolerances allow has no sign.
MINI_TEST("BRep Check", "Sliver Thinner Than Its Tolerance Is Not Inside Out") {
    for (double thick : {1e-8, 1e-4}) {
        BRep b = BRep::create_box(1, 1, thick);
        b.m_solids[0].shells[0].orientation = brep_reverse(b.m_solids[0].shells[0].orientation);

        MINI_CHECK(brep_check::check(b).has(brep_check::Status::SolidInsideOut) == (thick > 1e-6));
    }
}

/// A thin plate with loose edges and a ring that closes both ways.
MINI_TEST("BRep Check", "Solid Inside Out However Loose Or Round") {
    BRep plate = BRep::create_box(2, 2, 1e-2);

    for (BRepEdge& edge : plate.m_edges)
        edge.tolerance = 0.1;

    for (BRep b : {plate, BRep::create_torus(3, 1)}) {
        MINI_CHECK(!brep_check::check(b).has(brep_check::Status::SolidInsideOut));

        b.m_solids[0].shells[0].orientation = brep_reverse(b.m_solids[0].shells[0].orientation);

        MINI_CHECK(brep_check::check(b).has(brep_check::Status::SolidInsideOut));
    }
}

MINI_TEST("BRep Check", "Degenerated Without PCurve") {
    BRep b = BRep::create_sphere(1);
    b.m_edges[degenerated(b)].pcurves.clear();

    MINI_CHECK(flags(b, brep_check::Status::DegeneratedWithoutPCurve));
}

MINI_TEST("BRep Check", "Edge Without PCurve") {
    BRep b = BRep::create_box(2, 2, 2);
    b.m_edges[0].pcurves.resize(1);

    MINI_CHECK(flags(b, brep_check::Status::EdgeWithoutPCurve));
}

MINI_TEST("BRep Check", "Twenty Three Control Points") {
    BRep b = square({Point(0, 0, 0), Point(1, 0, 0), Point(1, 1, 0), Point(0, 1, 0)});
    BRepCurveOnSurface& use = b.m_edges[0].pcurves[0];
    const Point a = b.m_curves_2d[use.curve_2d_index].point_at(b.pcurve_range(use).first);
    const Point z = b.m_curves_2d[use.curve_2d_index].point_at(b.pcurve_range(use).second);
    const Vector d = z - a;
    const Vector n(-d[1], d[0], 0);
    NurbsCurve pc(
        3,
        false,
        2,
        45
    );

    for (int j = 0; j <= 44; ++j) {
        pc.m_nurbsknot[j] = j / 44.0;
        pc.set_cv(j, a + d * (j / 44.0) + n * ((j % 2) * 0.01));
    }

    use.curve_2d_index = b.add_curve_2d(Curve2d(pc));
    use.range = {0.0, 0.0};

    MINI_CHECK(brep_check::deviation(b, 0) < 1e-13);
    MINI_CHECK(!flags(b, brep_check::Status::EdgeOffPCurve));
    MINI_CHECK(std::abs(brep_check::deviation(b, 0, 16) - 0.01) < 1e-12);
}

MINI_TEST("BRep Check", "Thin Curved Solid Far From Origin") {
    const BRep far = brep_sweep::revolve(
        brep_sweep::face({
            brep_sweep::arc(Point(20, 0, -0.5), Point(20, 0.5, 0), Point(20, 0, 0.5)),
            Curve::line(Point(20, 0, 0.5), Point(20, 0, -0.5))
        }),
        Point(0, 0, 0),
        Vector(0, 0, 1),
        7.0 * Tolerance::PI / 9.0
    );

    MINI_CHECK(brep_check::check(far).valid());

    const BRep pair = bop::apply(
        far,
        moved(
            BRep::create_box(2, 2, 2),
            -200,
            0,
            0
        ),
        bop::Operation::Union,
        0.0
    );

    MINI_CHECK(pair.solid_count() == 2);
    MINI_CHECK(brep_check::check(pair).valid());

    BRep flipped = far;
    flipped.m_solids[0].shells[0].orientation = brep_reverse(
        flipped.m_solids[0].shells[0].orientation
    );

    MINI_CHECK(flags(flipped, brep_check::Status::SolidInsideOut));
}

MINI_TEST("BRep Check", "Trimmed Cone And Torus Volume Parity") {
    const double sweep = 7.0 * Tolerance::PI / 9.0;
    const BRep cone_sector = brep_sweep::revolve(
        brep_sweep::face({
            Curve::line(Point(1.1, 0, 0), Point(2.3, 0, 0)),
            Curve::line(Point(2.3, 0, 0), Point(1.6, 0, 1.9)),
            Curve::line(Point(1.6, 0, 1.9), Point(1.1, 0, 1.9)),
            Curve::line(Point(1.1, 0, 1.9), Point(1.1, 0, 0))
        }),
        Point(0, 0, 0),
        Vector(0, 0, 1),
        sweep
    );
    const double cone_ref = 0.5 * sweep *
        (1.9 * (2.3 * 2.3 + 2.3 * 1.6 + 1.6 * 1.6) / 3.0 - 1.9 * 1.1 * 1.1);
    const BRep torus_sector = brep_sweep::revolve(
        brep_sweep::face({
            brep_sweep::arc(Point(2.2, 0, -0.65), Point(2.85, 0, 0), Point(2.2, 0, 0.65)),
            Curve::line(Point(2.2, 0, 0.65), Point(2.2, 0, -0.65))
        }),
        Point(0, 0, 0),
        Vector(0, 0, 1),
        sweep
    );
    const double torus_ref = sweep *
        (2.2 * 0.5 * Tolerance::PI * 0.65 * 0.65 + 2.0 * 0.65 * 0.65 * 0.65 / 3.0);
    const Xform pose = Xform::translation(17.3, -29.1, 41.7) *
        Xform::rotation(Vector(2, -1, 3), 0.83);
    const Xform mirror = pose * Xform::scale_xyz(-1.0, 1.0, 1.0);

    const std::vector<std::tuple<BRep, double, Surface::Kind>> sectors = {
        {cone_sector, cone_ref, Surface::Kind::Cone},
        {torus_sector, torus_ref, Surface::Kind::Torus}
    };

    for (const std::tuple<BRep, double, Surface::Kind>& sector : sectors) {
        const BRep& base = std::get<0>(sector);
        const double ref = std::get<1>(sector);
        const Surface::Kind expect_kind = std::get<2>(sector);

        MINI_CHECK(brep_check::check(base).valid());
        MINI_CHECK(std::abs(brep_check::solid_volume(base) - ref) < 1e-11);
        MINI_CHECK(
            std::abs(brep_check::solid_volume(base) - brep_measure::volume(base, 1e-10)) < 1e-10
        );

        const BRep posed = base.transformed(pose);

        MINI_CHECK(brep_check::check(posed).valid());
        MINI_CHECK(std::abs(brep_check::solid_volume(posed) - ref) < 1e-11);

        BRep left = base.transformed(mirror);

        for (BRepSolid& s : left.m_solids)
            for (BRepRef& sh : s.shells)
                sh.orientation = brep_reverse(sh.orientation);

        bool saw_left_analytic = false;

        for (const Surface& s : left.m_surfaces)
            if (s.kind() == expect_kind)
                saw_left_analytic = saw_left_analytic || !s.right_handed();

        MINI_CHECK(saw_left_analytic);
        MINI_CHECK(brep_check::check(left).valid());
        MINI_CHECK(std::abs(brep_check::solid_volume(left) - ref) < 1e-11);
    }
}
