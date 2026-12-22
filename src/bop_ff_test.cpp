#include "bop.h"
#include "bop_ds.h"
#include "bop_ff.h"
#include "brep_sweep.h"
#include "closest.h"
#include "intersection_analytic.h"
#include "mini_test.h"
#include "xform.h"
#include <cmath>
#include <numeric>
#include <random>

using namespace laika_cpp;
using namespace laika_cpp::mini_test;

namespace {

int face_near(const BRep& brep, const Point& p) {
    int best = -1;
    double nearest = 1e300;
    for (int f = 0; f < brep.face_count(); ++f) {
        const double d = std::get<2>(Closest::surface_point(brep.m_surfaces[brep.m_faces[f].surface_index].nurbs(), p));
        if (d < nearest)
            nearest = d, best = f;
    }
    return best;
}

// The largest distance from each curve to both faces' surfaces along its pcurves, over its own tolerance.
double worst_fit(const BRep& a, int fa, const BRep& b, int fb, const bop_ff::Result& r) {
    const Surface& sa = a.m_surfaces[a.m_faces[fa].surface_index];
    const Surface& sb = b.m_surfaces[b.m_faces[fb].surface_index];
    double worst = 0.0;
    for (const bop_ff::Curve& c : r.curves)
        for (int i = 0; i <= 50; ++i) {
            const double t = c.curve.domain().first + (c.curve.domain().second - c.curve.domain().first) * i / 50;
            const Point p = c.curve.point_at(t), ua = c.pcurve_a.point_at(t), ub = c.pcurve_b.point_at(t);
            worst = std::max({worst, p.distance(sa.point_at(ua[0], ua[1])) / c.tolerance, p.distance(sb.point_at(ub[0], ub[1])) / c.tolerance});
        }
    return worst;
}

double nearest_on_curves(const bop_ff::Result& r, const Point& p) {
    double best = 1e300;
    for (const bop_ff::Curve& c : r.curves)
        best = std::min(best, Closest::curve_point(c.curve.nurbs(), p).second);
    return best;
}

double length(const bop_ff::Result& r) {
    double total = 0.0;
    for (const bop_ff::Curve& c : r.curves)
        for (int i = 1; i <= 2000; ++i) {
            const double t0 = c.curve.domain().first, t1 = c.curve.domain().second;
            total += c.curve.point_at(t0 + (t1 - t0) * (i - 1) / 2000).distance(c.curve.point_at(t0 + (t1 - t0) * i / 2000));
        }
    return total;
}

BRep patch(const NurbsSurface& s, BRep brep = {}) {
    const int surface = brep.add_surface(s);
    const auto [u0, u1] = s.domain(0);
    const auto [v0, v1] = s.domain(1);
    const std::array<std::array<double, 2>, 4> corners = {{{u0, v0}, {u1, v0}, {u1, v1}, {u0, v1}}};
    std::vector<int> vertices;
    for (const auto& c : corners)
        vertices.push_back(brep.add_vertex(s.point_at(c[0], c[1])));
    std::vector<BRepRef> edges;
    for (int i = 0; i < 4; ++i) {
        const auto& p = corners[i];
        const auto& q = corners[(i + 1) % 4];
        const int dir = p[1] == q[1] ? 0 : 1;
        NurbsCurve world = s.iso_curve(dir, dir ? p[0] : p[1]);
        const bool backward = (dir ? q[1] < p[1] : q[0] < p[0]);
        if (backward)
            world.reverse();
        const int edge = brep.add_edge(brep.add_curve_3d(world), vertices[i], vertices[(i + 1) % 4]);
        NurbsCurve line = NurbsCurve::create(false, 1, {Point(p[0], p[1], 0), Point(q[0], q[1], 0)});
        line.set_domain(world.domain_start(), world.domain_end());
        brep.add_pcurve(edge, surface, brep.add_curve_2d(line));
        edges.push_back({edge, BRepOrientation::Forward});
    }
    brep.add_face(surface, {{brep.add_wire(edges), BRepOrientation::Forward}});
    return brep;
}

// A face over the whole of an analytic surface.
BRep patch(const Surface& s) {
    BRep brep = patch(s.nurbs());
    brep.m_surfaces[0] = s;
    return brep;
}

// A face over the whole of a surface given by its degrees, nurbsknots and control points x, y, z, w.
BRep face(int degree_u, int degree_v, const std::vector<double>& knots_u, const std::vector<double>& knots_v, const std::vector<std::array<double, 4>>& cvs) {
    NurbsSurface s;
    const int count_u = int(knots_u.size()) - degree_u + 1, count_v = int(knots_v.size()) - degree_v + 1;
    s.create_raw(3, true, degree_u + 1, degree_v + 1, count_u, count_v);
    for (size_t i = 0; i < knots_u.size(); ++i)
        s.set_nurbsknot(0, int(i), knots_u[i]);
    for (size_t i = 0; i < knots_v.size(); ++i)
        s.set_nurbsknot(1, int(i), knots_v[i]);
    for (int i = 0; i < count_u; ++i)
        for (int j = 0; j < count_v; ++j) {
            const std::array<double, 4>& q = cvs[i * count_v + j];
            s.set_cv_4d(i, j, q[0] * q[3], q[1] * q[3], q[2] * q[3], q[3]);
        }
    return patch(s);
}

// The pcurve of a straight edge on a surface: the line between two uv points over the edge's own parameters.
void on(BRep& b, int e, int surface, double u0, double v0, double u1, double v1) {
    NurbsCurve line = NurbsCurve::create(false, 1, {Point(u0, v0, 0), Point(u1, v1, 0)});
    const NurbsCurve& world = b.m_curves_3d[b.m_edges[e].curve_3d_index].nurbs();
    line.set_domain(world.domain_start(), world.domain_end());
    b.add_pcurve(e, surface, b.add_curve_2d(line));
}

// A wall over a floor that lies a gap below the wall's bottom edge, on either side of it: the edge they share is that loose.
BRep wall_on_floor(double gap, double side) {
    const double ux = 0.01583, uy = 0.02551, h = 0.045, nx = side * 0.03 * uy / std::hypot(ux, uy), ny = -side * 0.03 * ux / std::hypot(ux, uy);
    const std::vector<Point> at = {Point(0, 0, 0), Point(ux, uy, 0), Point(ux, uy, -h), Point(0, 0, -h), Point(ux + nx, uy + ny, -h), Point(nx, ny, -h)};
    const Vector down(0, 0, -gap);
    BRep b;
    const int wall = b.add_surface(NurbsSurface::create(false, false, 1, 1, 2, 2, {at[0], at[3], at[1], at[2]}));
    const int floor = b.add_surface(NurbsSurface::create(false, false, 1, 1, 2, 2, {at[3] + down, at[5] + down, at[2] + down, at[4] + down}));
    std::vector<int> v;
    for (size_t i = 0; i < at.size(); ++i)
        v.push_back(b.add_vertex(at[i], i < 2 ? 0.0 : gap));
    const auto edge = [&](int from, int to, double tolerance) { return b.add_edge(b.add_curve_3d(NurbsCurve::create(false, 1, {at[from], at[to]})), v[from], v[to], tolerance); };
    const int top = edge(0, 1, 0.0), right = edge(1, 2, 0.0), loose = edge(2, 3, gap), left = edge(3, 0, 0.0);
    const int back = edge(2, 4, gap), far = edge(4, 5, gap), front = edge(5, 3, gap);
    on(b, top, wall, 0, 0, 1, 0), on(b, right, wall, 1, 0, 1, 1), on(b, loose, wall, 1, 1, 0, 1), on(b, left, wall, 0, 1, 0, 0);
    on(b, loose, floor, 1, 0, 0, 0), on(b, back, floor, 1, 0, 1, 1), on(b, far, floor, 1, 1, 0, 1), on(b, front, floor, 0, 1, 0, 0);
    const BRepOrientation F = BRepOrientation::Forward;
    const int f0 = b.add_face(wall, {{b.add_wire({{top, F}, {right, F}, {loose, F}, {left, F}}), F}});
    const int f1 = b.add_face(floor, {{b.add_wire({{loose, BRepOrientation::Reversed}, {back, F}, {far, F}, {front, F}}), F}});
    b.add_solid({{b.add_shell({{f0, F}, {f1, F}}), F}});
    return b;
}

// Two walls that meet at an angle, each overshooting the other by a gap: the upright edge they share lies that far off both.
BRep corner(double gap, double tolerance, double angle) {
    const double phi = angle * Tolerance::PI / 180, l = 0.03, h = 0.045, sy = -gap / std::tan(phi / 2), ux = std::sin(phi), uy = std::cos(phi);
    const std::vector<Point> at = {Point(-gap, sy, 0), Point(-gap, sy, h), Point(0, l, 0), Point(0, l, h), Point(l * ux, l * uy, 0), Point(l * ux, l * uy, h)};
    BRep b;
    const int first = b.add_surface(NurbsSurface::create(false, false, 1, 1, 2, 2, {Point(0, sy, 0), Point(0, sy, h), at[2], at[3]}));
    const int second = b.add_surface(NurbsSurface::create(false, false, 1, 1, 2, 2, {Point(sy * ux, sy * uy, h), Point(sy * ux, sy * uy, 0), at[5], at[4]}));
    std::vector<int> v;
    for (size_t i = 0; i < at.size(); ++i)
        v.push_back(b.add_vertex(at[i], i < 2 ? tolerance : 0.0));
    const auto edge = [&](int from, int to, double loose) { return b.add_edge(b.add_curve_3d(NurbsCurve::create(false, 1, {at[from], at[to]})), v[from], v[to], loose); };
    const int shared = edge(0, 1, tolerance), low1 = edge(0, 2, tolerance), far1 = edge(2, 3, 0.0), top1 = edge(1, 3, tolerance);
    const int low2 = edge(0, 4, tolerance), far2 = edge(4, 5, 0.0), top2 = edge(1, 5, tolerance);
    on(b, shared, first, 0, 0, 0, 1), on(b, low1, first, 0, 0, 1, 0), on(b, far1, first, 1, 0, 1, 1), on(b, top1, first, 0, 1, 1, 1);
    on(b, shared, second, 0, 1, 0, 0), on(b, low2, second, 0, 1, 1, 1), on(b, far2, second, 1, 1, 1, 0), on(b, top2, second, 0, 0, 1, 0);
    const BRepOrientation F = BRepOrientation::Forward, R = BRepOrientation::Reversed;
    const int f0 = b.add_face(first, {{b.add_wire({{low1, F}, {far1, F}, {top1, R}, {shared, R}}), F}});
    const int f1 = b.add_face(second, {{b.add_wire({{top2, F}, {far2, R}, {low2, R}, {shared, F}}), F}});
    b.add_solid({{b.add_shell({{f0, F}, {f1, F}}), F}});
    return b;
}

// What cuts a corner's walls at height 0.02: a level face, or a cylinder lying along the walls' bisector with its top there.
BRep cutter(double angle, bool round) {
    const double half = angle * Tolerance::PI / 360;
    BRep b = round ? patch(Surface::cylinder(Point(0, 0, -0.03), Vector(std::sin(half), std::cos(half), 0), Vector(0, 0, 1), 0.05, {-1.0, 1.0, -0.02, 0.06}).nurbs())
                   : patch(NurbsSurface::create(false, false, 1, 1, 2, 2, {Point(-0.01, -0.01, 0.02), Point(-0.01, 0.04, 0.02), Point(0.04, -0.01, 0.02), Point(0.04, 0.04, 0.02)}));
    b.add_solid({{b.add_shell({{0, BRepOrientation::Forward}}), BRepOrientation::Forward}});
    return b;
}

// How long the section is of a quarter tube around a half ring and its copy turned about a point of the ring's axis: two branches that cross, or pass beside each other where the copy is moved by a hair as well.
double turned_tubes(double angle, double x, double y, double z) {
    const double pi = Tolerance::PI;
    const BRep a = patch(Surface::torus(Point(0, 0, 0), Vector(0, -1, 0), Vector(-1, 0, 0), 6.25, 0.5, {-pi, 0, 0, 0.5 * pi}));
    const BRep b = a.transformed(Xform::translation(x, y + 23.6, z) * Xform::rotation_z(angle, true) * Xform::translation(0, -23.6, 0));
    const bop_ff::Result r = bop_ff::intersect(a, 0, b, 0, 1e-7);
    return worst_fit(a, 0, b, 0, r) <= 1.0 ? length(r) : 0.0;
}

NurbsSurface bump() {
    std::vector<Point> points;
    for (int i = 0; i < 5; ++i)
        for (int j = 0; j < 5; ++j)
            points.push_back(Point(i, j, 0.3 * std::sin(i + 0.7 * j)));
    return NurbsSurface::create(false, false, 3, 3, 5, 5, points);
}

}

MINI_TEST("Bop FF", "Plane Plane Coincident Offset") {
    const BRep a = BRep::create_box(2, 2, 2);
    const BRep b = BRep::create_box(2, 2, 2).transformed(Xform::translation(1, 0.5, 2 + 1e-6));
    const int fa = face_near(a, Point(0, 0, 1)), fb = face_near(b, Point(1, 0.5, 1 + 1e-6));
    const bop_ff::Result loose = bop_ff::intersect(a, fa, b, fb, 2e-6);
    const bop_ff::Result tight = bop_ff::intersect(a, fa, b, fb, 0.0);
    MINI_CHECK(loose.same_domain && loose.curves.empty() && loose.points.empty());
    MINI_CHECK(!tight.same_domain && tight.curves.empty() && tight.points.empty());
}

MINI_TEST("Bop FF", "Cylinder Cylinder Equal Radius 5 Degrees") {
    const BRep a = BRep::create_cylinder(1, 4).transformed(Xform::translation(0, 0, -2));
    const BRep b = a.transformed(Xform::rotation_x(5, true));
    const int fa = face_near(a, Point(0, 1, 0.5)), fb = face_near(b, Point(0, 1, 0.5));
    const bop_ff::Result r = bop_ff::intersect(a, fa, b, fb, 0.0);
    MINI_CHECK(!r.same_domain && r.curves.size() >= 3);
    MINI_CHECK(worst_fit(a, fa, b, fb, r) <= 1.0);
    MINI_CHECK(nearest_on_curves(r, Point(1, 0, 0)) < 1e-6 && nearest_on_curves(r, Point(-1, 0, 0)) < 1e-6);
    MINI_CHECK(nearest_on_curves(r, Point(0, 1, std::tan(2.5 * Tolerance::PI / 180))) < 1e-6);
}

MINI_TEST("Bop FF", "Sphere Sphere Touching") {
    const BRep a = BRep::create_sphere(1);
    const BRep b = a.transformed(Xform::translation(2, 0, 0));
    const bop_ff::Result r = bop_ff::intersect(a, 0, b, 0, 0.0);
    MINI_CHECK(!r.same_domain && r.curves.empty() && r.points.size() == 1);
    MINI_CHECK(r.points.size() == 1 && r.points[0].point.distance(Point(1, 0, 0)) < 1e-6 && r.points[0].tolerance < 1e-6);
}

MINI_TEST("Bop FF", "Cone Plane Through Apex") {
    const BRep cone = BRep::create_cone(1, 2);
    const BRep box = BRep::create_box(4, 4, 4).transformed(Xform::translation(2, 0, 1));
    const int fa = face_near(cone, Point(0.5, 0, 1)), fb = face_near(box, Point(0, 0, 1));
    const bop_ff::Result r = bop_ff::intersect(cone, fa, box, fb, 0.0);
    MINI_CHECK(!r.same_domain && !r.curves.empty());
    MINI_CHECK(worst_fit(cone, fa, box, fb, r) <= 1.0);
    MINI_CHECK(std::abs(length(r) - 2 * std::sqrt(5.0)) < 1e-3);
    MINI_CHECK(nearest_on_curves(r, Point(0, 0, 2)) < 1e-6 && nearest_on_curves(r, Point(0, 1, 0)) < 1e-6);
}

MINI_TEST("Bop FF", "Freeform Patches Coincident") {
    const BRep a = patch(bump());
    NurbsSurface flipped = bump();
    flipped.reverse(0);
    NurbsSurface part = bump();
    part.trim(0, {0.3, 1.4});
    part.trim(1, {0.2, 1.1});
    NurbsSurface lifted = bump();
    lifted.transform(Xform::translation(0, 0, 1e-3));
    MINI_CHECK(bop_ff::intersect(a, 0, patch(flipped), 0, 0.0).same_domain);
    MINI_CHECK(bop_ff::intersect(a, 0, patch(part), 0, 0.0).same_domain);
    const bop_ff::Result apart = bop_ff::intersect(a, 0, patch(lifted), 0, 0.0);
    MINI_CHECK(!apart.same_domain && apart.curves.empty() && apart.points.empty());
    NurbsSurface left = bump();
    NurbsSurface right = bump();
    left.trim(0, {0.0, 1.05});
    right.trim(0, {1.0, 2.0});
    MINI_CHECK(bop_ff::intersect(patch(left), 0, patch(right), 0, 0.0).same_domain);
    right.transform(Xform::translation(0, 0, 1e-5));
    const bop_ff::Result strip = bop_ff::intersect(patch(left), 0, patch(right), 0, 0.0);
    MINI_CHECK(!strip.same_domain && strip.curves.empty() && strip.points.empty());
    MINI_CHECK(bop_ff::intersect(patch(left), 0, patch(right), 0, 4e-5).same_domain);
}

MINI_TEST("Bop FF", "Face Against Rotated Copy") {
    const BRep box = BRep::create_box(2, 2, 2).as_nurbs();
    const BRep turned = box.transformed(Xform::rotation_z(1e-3));
    MINI_CHECK(bop_ff::intersect(box, face_near(box, Point(0, 0, 1)), turned, face_near(turned, Point(0, 0, 1)), 0.0).same_domain);
    const int fa = face_near(box, Point(1, 0, 0)), fb = face_near(turned, Point(1, 0, 0));
    const bop_ff::Result side = bop_ff::intersect(box, fa, turned, fb, 0.0);
    MINI_CHECK(!side.same_domain && side.curves.size() == 1 && worst_fit(box, fa, turned, fb, side) <= 1.0);
    MINI_CHECK(std::abs(length(side) - 2.0) < 1e-6 && nearest_on_curves(side, Point(1, std::tan(5e-4), 0)) < 1e-9);
    const BRep cylinder = BRep::create_cylinder(1, 4).as_nurbs().transformed(Xform::translation(0, 0, -2));
    const int fc = face_near(cylinder, Point(0, 1, 0.5));
    MINI_CHECK(bop_ff::intersect(cylinder, fc, cylinder.transformed(Xform::rotation_z(1e-3)), fc, 0.0).same_domain);
    const BRep tilted = cylinder.transformed(Xform::rotation_x(1e-3));
    const bop_ff::Result near = bop_ff::intersect(cylinder, fc, tilted, fc, 0.0);
    MINI_CHECK(!near.same_domain && !near.curves.empty() && worst_fit(cylinder, fc, tilted, fc, near) <= 1.0);
    MINI_CHECK(nearest_on_curves(near, Point(0, 1, 5e-4)) < 1e-6);
}

// Real face pairs of the STEP corpus that the certified pipeline refused, each face as its surface over the box of its pcurves.

MINI_TEST("Bop FF", "Corpus Hull Pair Tangent Cylinders") {
    // zip_ea0000006997revit against its copy turned 5 degrees, faces 49 and 48: equal cylinders touching at two points, "could not resolve an overlapping rational hull pair".
    const BRep a = face(2, 1, {0, 0, 1, 1, 2, 2}, {-19.94870090963, 90.66829909034}, {{19.94870090963, 198.12, 85.9155, 1}, {-90.66829909034, 198.12, 85.9155, 1}, {19.94870090963, 284.0355, 85.9155, 0.707106781186548}, {-90.66829909034, 284.0355, 85.9155, 0.707106781186548}, {19.94870090963, 284.0355, 5.26080710360722e-15, 1}, {-90.66829909034, 284.0355, 5.26080710360722e-15, 1}, {19.94870090963, 284.0355, -85.9155, 0.707106781186548}, {-90.66829909034, 284.0355, -85.9155, 0.707106781186548}, {19.94870090963, 198.12, -85.9155, 1}, {-90.66829909034, 198.12, -85.9155, 1}});
    const BRep b = face(2, 1, {0, 0, 1, 1, 2, 2}, {-19.94870090963, 90.66829909034}, {{18.7777432450378, 198.269339816959, -85.9155, 1}, {-91.418325673747, 188.628433021444, -85.9155, 1}, {26.2657724610742, 112.680774233057, -85.9155, 0.707106781186548}, {-83.9302964577105, 103.039867437542, -85.9155, 0.707106781186548}, {26.2657724610742, 112.680774233057, 5.26080710360722e-15, 1}, {-83.9302964577105, 103.039867437542, 5.26080710360722e-15, 1}, {26.2657724610742, 112.680774233057, 85.9155, 0.707106781186548}, {-83.9302964577105, 103.039867437542, 85.9155, 0.707106781186548}, {18.7777432450378, 198.269339816959, 85.9155, 1}, {-91.418325673747, 188.628433021444, 85.9155, 1}});
    const bop_ff::Result r = bop_ff::intersect(a, 0, b, 0, 0.0);
    MINI_CHECK(!r.same_domain && r.curves.size() == 2 && r.points.empty());
    MINI_CHECK(worst_fit(a, 0, b, 0, r) <= 1.0 && std::abs(length(r) - 3.42) < 0.02);
    MINI_CHECK(nearest_on_curves(r, Point(17.0709946, 198.12, 85.9155)) < 1e-4 && nearest_on_curves(r, Point(17.0709946, 198.12, -85.9155)) < 1e-4);
}

MINI_TEST("Bop FF", "Corpus Fitted Section Apart") {
    // The same part, faces 11 and 20: cylinders that pass each other, "fitted section does not cover its certified starting seed".
    const BRep a = face(2, 1, {0, 0, 1, 1}, {485.9281818448, 514.7571818448}, {{-87.757, 349.885, 195.58, 1}, {-87.757, 349.885, 166.751, 1}, {-87.757, 368.935, 195.58, 0.707106781186548}, {-87.757, 368.935, 166.751, 0.707106781186548}, {-68.707, 368.935, 195.58, 1}, {-68.707, 368.935, 166.751, 1}});
    const BRep b = face(2, 1, {0, 0, 1, 1}, {19.92075494779, 91.04075494352}, {{-13.3020177426756, 363.743081967679, 198.755, 1}, {-84.1513846667068, 357.544565543838, 198.755, 1}, {-13.5787372258995, 366.906000134121, 198.755, 0.707106781186548}, {-84.4281041499306, 360.707483710279, 198.755, 0.707106781186548}, {-13.5787372258995, 366.906000134121, 195.58, 1}, {-84.4281041499306, 360.707483710279, 195.58, 1}});
    const bop_ff::Result r = bop_ff::intersect(a, 0, b, 0, 0.0);
    MINI_CHECK(!r.same_domain && r.curves.empty() && r.points.empty());
}

MINI_TEST("Bop FF", "Corpus Plane Section Refinement") {
    // 5c6512ae against its copy turned 5 degrees, faces 19 and 21: a cone and a plane, "plane section refinement did not converge".
    const BRep a = face(2, 1, {0.124902495638994, 0.124902495638994, 1, 1, 2, 2, 2.87509750436092, 2.87509750436092}, {-2.98945604133257e-13, 0.707106781187944}, {{-27.78750262642, -0.409090909090579, 0.500000000000211, 0.935972451502903}, {-27.2958365434012, -0.499999999999782, -1.21136434216851e-12, 0.935972451502903}, {-28.1278868377398, -2.24999999999979, 0.500000000000211, 0.743689875172086}, {-27.71186169057, -2.75000000000076, -1.21136434216851e-12, 0.743689875172086}, {-30, -2.24999999999979, 0.500000000000211, 1}, {-30, -2.75000000000076, -1.21136434216851e-12, 1}, {-32.2499999999998, -2.24999999999979, 0.500000000000211, 0.707106781186548}, {-32.7500000000008, -2.75000000000076, -1.21136434216851e-12, 0.707106781186548}, {-32.2499999999998, 1.37772764904064e-16, 0.500000000000211, 1}, {-32.7500000000008, 1.68388934882808e-16, -1.21136434216851e-12, 1}, {-32.2499999999998, 1.87211316225997, 0.500000000000211, 0.743689875172111}, {-32.7500000000008, 2.28813830942971, -1.21136434216851e-12, 0.743689875172111}, {-30.4090909090909, 2.21249737357997, 0.500000000000211, 0.935972451502864}, {-30.5000000000001, 2.70416345659874, -1.21136434216851e-12, 0.935972451502864}});
    const BRep b = face(1, 1, {-9.295836543402, -0.5}, {-0.353553390593274, 0.353553390593274}, {{-30.6196216663691, 0.0356231444328011, 1.43114686768087e-16, 1}, {-30.1215243173232, 0.0792010158066303, 0.5, 1}, {-31.3862293333963, 8.7979888742515, 1.43114686768087e-16, 1}, {-30.8881319843504, 8.84156674562533, 0.5, 1}});
    const bop_ff::Result r = bop_ff::intersect(a, 0, b, 0, 0.0);
    MINI_CHECK(!r.same_domain && r.curves.size() == 1 && r.points.empty());
    MINI_CHECK(worst_fit(a, 0, b, 0, r) <= 1.0 && r.curves[0].tolerance < 1e-6 && std::abs(length(r) - 0.641514) < 1e-5);
}

MINI_TEST("Bop FF", "Corpus Surface Interpolation") {
    // 00171214_fillet_11 against its copy turned 30 degrees, faces 1 and 9: a plane and a cone, "surface intersection could not interpolate".
    const BRep a = face(1, 1, {0, 56.5}, {-97.05, 16.82}, {{-28.25, 97.05, -28.91, 1}, {-28.25, -16.82, -28.91, 1}, {28.25, 97.05, -28.91, 1}, {28.25, -16.82, -28.91, 1}});
    const BRep b = face(2, 1, {0.34979452972231, 0.34979452972231, 1, 1, 2, 2, 2.195065535095, 2.195065535095}, {1.68170353804285, 11.9783888733001}, {{-28.2153995102973, 3.23782158665552, -31.2594095247211, 0.866769718681234}, {-35.4406745499118, 9.09426655026443, -26.8413577048071, 0.866769718681234}, {-26.2240030485669, -4.77422013975465, -17.3821461822168, 0.809559226920253}, {-32.9393300669362, -0.969463477814271, -9.4104659825182, 0.809559226920253}, {-11.4418423442201, -8.02324442719889, -11.7546710413381, 1}, {-14.3718188581705, -5.05048357232142, -2.34193183212227, 1}, {14.5867646039764, -13.744165599309, -1.84574490514698, 0.707106781186548}, {18.3220789369661, -12.2363930014067, 10.1044283976417, 0.707106781186548}, {26.0286069481966, -0.729862125210675, -24.3871797474054, 1}, {32.6938977951366, 4.11055589616162, -18.2093176416787, 1}, {27.7024365366376, 1.17400314163599, -27.6847711203495, 0.942866627546458}, {34.7963542807979, 6.50195458199518, -22.3513416666959, 0.942866627546458}, {28.2153995102974, 3.23782158665576, -31.2594095247215, 0.90802275883178}, {35.4406745499119, 9.09426655026473, -26.8413577048076, 0.90802275883178}});
    const bop_ff::Result r = bop_ff::intersect(a, 0, b, 0, 0.0);
    MINI_CHECK(!r.same_domain && r.curves.size() == 2 && r.points.empty());
    MINI_CHECK(worst_fit(a, 0, b, 0, r) <= 1.0 && std::abs(length(r) - 1.435) < 1e-3);
}

MINI_TEST("Bop FF", "Corpus Constant Input Sphere Plane") {
    // as1-ac-214 against a sphere, face 17: "curve intersection has a constant input", the pole pcurves of the sphere.
    const BRep a = face(1, 1, {-90, 90}, {-75, 75}, {{0, 0, 0, 1}, {0, 150, 0, 1}, {180, 0, 0, 1}, {180, 150, 0, 1}});
    const BRep b = BRep::create_sphere(6).transformed(Xform::translation(36, 30, 4));
    const bop_ff::Result r = bop_ff::intersect(a, 0, b, 0, 0.0);
    MINI_CHECK(!r.same_domain && !r.curves.empty() && r.points.empty());
    MINI_CHECK(worst_fit(a, 0, b, 0, r) <= 1.0 && std::abs(length(r) - 2 * Tolerance::PI * std::sqrt(20.0)) < 1e-4);
}

MINI_TEST("Bop FF", "Cylinder Plane Tangent") {
    const BRep cylinder = BRep::create_cylinder(1, 4);
    const int fc = face_near(cylinder, Point(1, 0, 2));
    const BRep plane = face(1, 1, {-3, 3}, {-1, 5}, {{1, -3, -1, 1}, {1, -3, 5, 1}, {1, 3, -1, 1}, {1, 3, 5, 1}});
    const bop_ff::Result touching = bop_ff::intersect(cylinder, fc, plane, 0, 0.0);
    MINI_CHECK(!touching.same_domain && touching.curves.size() == 1 && touching.points.empty());
    MINI_CHECK(worst_fit(cylinder, fc, plane, 0, touching) <= 1.0 && touching.curves[0].tolerance < 1e-6 && std::abs(length(touching) - 4.0) < 1e-3);
    const BRep lifted = plane.transformed(Xform::translation(1e-6, 0, 0));
    MINI_CHECK(bop_ff::intersect(cylinder, fc, lifted, 0, 0.0).curves.empty());
    const bop_ff::Result fuzzy = bop_ff::intersect(cylinder, fc, lifted, 0, 4e-6);
    MINI_CHECK(fuzzy.curves.size() == 1 && worst_fit(cylinder, fc, lifted, 0, fuzzy) <= 1.0 && fuzzy.curves[0].tolerance >= 0.5e-6 && fuzzy.curves[0].tolerance < 5e-6);
}

MINI_TEST("Bop FF", "Freeform Patches Tangent All Over") {
    // 00171214_fillet_17 against its copy turned 5 degrees, faces 4 and 4: a surface that ripples through its copy at a sine under 4.5e-5 has no section, as IntWalk_PWalking starts no line at a tangent point.
    const BRep a = patch(bump());
    std::vector<Point> points;
    for (int i = 0; i < 5; ++i)
        for (int j = 0; j < 5; ++j)
            points.push_back(Point(i, j, 0.3 * std::sin(i + 0.7 * j) + ((i + j) % 2 ? 1e-5 : -1e-5)));
    const BRep b = patch(NurbsSurface::create(false, false, 3, 3, 5, 5, points));
    const bop_ff::Result r = bop_ff::intersect(a, 0, b, 0, 0.0);
    MINI_CHECK(!r.same_domain && r.curves.empty());
}

MINI_TEST("Bop FF", "Planes At A Shallow Angle") {
    // IntTools_Tools::ComputeIntRange: the section of two planes a thousandth of a radian apart may lie 3e-4 along them.
    const BRep a = BRep::create_box(2, 2, 2);
    const BRep b = a.transformed(Xform::rotation_x(1e-3));
    const bop_ff::Result r = bop_ff::intersect(a, face_near(a, Point(0, 0, 1)), b, face_near(b, Point(0, 0, 1)), 0.0);
    MINI_CHECK(!r.same_domain && r.curves.size() == 1);
    MINI_CHECK(std::abs(r.curves[0].tangential - 3e-4) < 1e-6 && r.curves[0].tolerance < 1e-6);
}

MINI_TEST("Bop FF", "Saddle Against A Plane") {
    // z = x x - y y against z = 0 crosses itself at the origin; against z = 1e-8 its two branches pass each other 2e-4 apart.
    const std::vector<std::array<double, 4>> saddle = {{-1, -1, 0, 1}, {-1, 0, 2, 1}, {-1, 1, 0, 1}, {0, -1, -2, 1}, {0, 0, 0, 1}, {0, 1, -2, 1}, {1, -1, 0, 1}, {1, 0, 2, 1}, {1, 1, 0, 1}};
    const BRep a = face(2, 2, {-1, -1, 1, 1}, {-1, -1, 1, 1}, saddle);
    const auto plane = [](double z) { return face(1, 1, {-1, 1}, {-1, 1}, {{-1, -1, z, 1}, {-1, 1, z, 1}, {1, -1, z, 1}, {1, 1, z, 1}}); };
    const BRep touching = plane(0), apart = plane(1e-8);
    const bop_ff::Result crossed = bop_ff::intersect(a, 0, touching, 0, 0.0), passed = bop_ff::intersect(a, 0, apart, 0, 0.0);
    MINI_CHECK(crossed.curves.size() == 4 && nearest_on_curves(crossed, Point(0, 0, 0)) < 1e-7);
    MINI_CHECK(passed.curves.size() == 2 && std::abs(nearest_on_curves(passed, Point(0, 0, 1e-8)) - 1e-4) < 1e-6);
    MINI_CHECK(worst_fit(a, 0, apart, 0, passed) <= 1.0 && std::abs(length(passed) - length(crossed)) < 1e-3);
}

MINI_TEST("Bop FF", "Section Across A Corner") {
    // A plane cuts 1e-5 of a corner off a freeform face: the section is too short to tell from a touch unless the edge crossings that end it are given.
    const NurbsSurface s = bump();
    const BRep a = patch(s);
    const Point p = s.point_at(1e-5, 0), q = s.point_at(0, 1e-5);
    Vector along(q[0] - p[0], q[1] - p[1], q[2] - p[2]), up = s.normal_at(0, 0);
    along.normalize_self();
    up.normalize_self();
    const auto corner = [&](double i, double j) { return std::array<double, 4>{p[0] + i * along[0] + j * up[0], p[1] + i * along[1] + j * up[1], p[2] + i * along[2] + j * up[2], 1}; };
    const BRep b = face(1, 1, {-1, 1}, {-1, 1}, {corner(-1, -1), corner(-1, 1), corner(1, -1), corner(1, 1)});
    MINI_CHECK(bop_ff::intersect(a, 0, b, 0, 0.0).curves.empty());
    const bop_ff::Result r = bop_ff::intersect(a, 0, b, 0, 0.0, {p, q});
    MINI_CHECK(r.curves.size() == 1 && std::abs(length(r) - p.distance(q)) < 1e-7 && worst_fit(a, 0, b, 0, r) <= 1.0);
}

MINI_TEST("Bop FF", "Helicoid Against A Plane Through Its Axis") {
    // A ramp of five turns and a patch of a plane through its axis that one turn passes: the grid cells of other turns hold the patch's points too, and the start from the nearest of them stalls.
    const double pi = 3.14159265358979323846, angle = pi / 3;
    std::vector<Point> points;
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j <= 40; ++j)
            points.push_back(Point((4 + 2 * i) * std::cos(0.25 * pi * j), (4 + 2 * i) * std::sin(0.25 * pi * j), 0.25 * j));
    const BRep a = patch(NurbsSurface::create(false, false, 1, 3, 2, 41, points));
    const auto corner = [&](double r, double z) { return Point(r * std::cos(angle), r * std::sin(angle), 13.0 / 3 + z); };
    const BRep b = patch(NurbsSurface::create(false, false, 1, 1, 2, 2, {corner(3.5, -0.5), corner(3.5, 0.5), corner(6.5, -0.5), corner(6.5, 0.5)}));
    const bop_ff::Result r = bop_ff::intersect(a, 0, b, 0, 0.0);
    MINI_CHECK(r.curves.size() == 1 && std::abs(length(r) - 1.8) < 0.01 && nearest_on_curves(r, corner(4.5, 0)) < 1e-3);
}

MINI_TEST("Bop FF", "Thin Half Rings Crossing At Their Ends") {
    // The outer quarter of a thin tube around two half rings, one turned 5 degrees about the diameter both end on: they cross in two pieces 0.1 long beside its ends. On the small ring each piece, bent a quarter turn in four steps, was walked again from every seed off its chords; on the large one a seed cell is ten times longer than a piece and no start reached it.
    for (double radius : {2.7, 20.0}) {
        const double over = 0.4 / radius;
        const BRep a = patch(Surface::torus(Point(0, 0, 0), Vector(0, 0, 1), Vector(1, 0, 0), radius, 0.0625, {-over, Tolerance::PI + over, 0.0, 0.5 * Tolerance::PI}).nurbs());
        const BRep b = patch(Surface::torus(Point(0, 0, 0), Vector(0, 0, 1), Vector(1, 0, 0), radius, 0.0625, {Tolerance::PI - over, 2 * Tolerance::PI + over, 0.0, 0.5 * Tolerance::PI}).nurbs()).transformed(Xform::rotation_x(5, true));
        const bop_ff::Result r = bop_ff::intersect(a, 0, b, 0, 0.0);
        MINI_CHECK(!r.same_domain && r.curves.size() == 2 && worst_fit(a, 0, b, 0, r) <= 1.0);
        MINI_CHECK(nearest_on_curves(r, Point(radius + 0.0625, 0, 0)) < 1e-6 && nearest_on_curves(r, Point(-radius - 0.0625, 0, 0)) < 1e-6);
    }
}

MINI_TEST("Bop FF", "Rippled Domes Start No Line") {
    // IntPolyh_Intersection::AnalyzeIntersection: a shallow dome and itself rippled a thousandth in its net and turned 5 degrees about its axis cross along many lines, steeper than tangent; their triangles meet all over and nearly parallel, and no line is started. The dome moved four along x crosses itself at nine degrees in one line.
    const auto dome = [](double ripple) {
        std::vector<Point> points;
        for (int i = 0; i < 9; ++i)
            for (int j = 0; j < 9; ++j)
                points.push_back(Point(i - 4, j - 4, -0.02 * ((i - 4) * (i - 4) + (j - 4) * (j - 4)) + ((i + j) % 2 ? ripple : -ripple)));
        return NurbsSurface::create(false, false, 3, 3, 9, 9, points);
    };
    const BRep a = patch(dome(0.0)), b = patch(dome(1e-3)).transformed(Xform::rotation_z(5, true)), c = a.transformed(Xform::translation(4, 0, 0));
    const bop_ff::Result along = bop_ff::intersect(a, 0, b, 0, 0.0), across = bop_ff::intersect(a, 0, c, 0, 0.0);
    MINI_CHECK(!along.same_domain && along.curves.empty());
    MINI_CHECK(!across.same_domain && across.curves.size() == 1 && nearest_on_curves(across, Point(2, 0, -0.08)) < 0.05);
}

MINI_TEST("Bop FF", "Plane Across Grazing Envelope End") {
    // A half-cylinder turned about a parallel axis has S_u nearly collinear with S_v at u -> 0 (r = 11 - 5/11 u^2), so an axial plane cuts a curve with du/ds -> infinity at that bound and needs end-span refinement past eight rounds.
    std::vector<Point> pts;
    for (int i = 0; i <= 16; ++i) {
        const double u = 0.01 + 3.12 * i / 16.0;
        for (int j = 0; j <= 16; ++j) {
            const double v = 1.5 * j / 16.0, x = 10.0 + std::cos(u), y = std::sin(u);
            pts.push_back(Point(x * std::cos(v) - y * std::sin(v), x * std::sin(v) + y * std::cos(v), 0.3 * v));
        }
    }
    const BRep env = patch(NurbsSurface::create(false, false, 3, 3, 17, 17, pts));
    const double c60 = 0.5, s60 = 0.5 * std::sqrt(3.0);
    const BRep axial = patch(NurbsSurface::create(false, false, 1, 1, 2, 2,
        {Point(8 * c60, 8 * s60, -1), Point(8 * c60, 8 * s60, 1), Point(12 * c60, 12 * s60, -1), Point(12 * c60, 12 * s60, 1)}));
    const bop_ff::Result r = bop_ff::intersect(axial, 0, env, 0, 0.0);
    MINI_CHECK(r.curves.size() == 1 && r.curves[0].tolerance < 1e-6 && worst_fit(axial, 0, env, 0, r) <= 1.0);
}

MINI_TEST("Bop FF", "Line Along A Box Side") {
    // ClassifyLin2d: a line leaving the uv box at mid-side keeps the whole side while both its corners are within TolTang of it.
    const BRep a = face(1, 1, {0, 1}, {0, 1}, {{0, 0, 0, 1}, {0, 1, 0, 1}, {1, 0, 0, 1}, {1, 1, 0, 1}});
    const auto skewed = [](double d) { return face(1, 1, {0, 1}, {0, 1}, {{-d, 0, -1, 1}, {-d, 0, 1, 1}, {d, 1, -1, 1}, {d, 1, 1, 1}}); };
    const BRep within = skewed(1e-8), beyond = skewed(1e-6);
    const bop_ff::Result whole = bop_ff::intersect(a, 0, within, 0, 0.0), half = bop_ff::intersect(a, 0, beyond, 0, 0.0);
    MINI_CHECK(whole.curves.size() == 1 && std::abs(length(whole) - 1.0) < 1e-9);
    MINI_CHECK(half.curves.size() == 1 && std::abs(length(half) - 0.5) < 1e-9);
}

MINI_TEST("Bop FF", "Section Ending On A Loose Edge That Lies In The Other Face") {
    // PutBoundPaveOnCurve after PerformEF's myVertsToAvoidExtension, and the VE of PostTreatFF: the walls' section starts on the loose edge
    // 6.3e-3 from where the loose edges cross; the crossing vertex stays where it is, the start is a vertex of its own that cuts the edge.
    // The end of the floor's line, which no edge of a section ends at, cuts nothing (the floor's front edge on one side, the loose edge again on the other).
    for (double side : {-1.0, 1.0}) {
        const BRep a = wall_on_floor(5e-4, side);
        const BRep b = a.transformed(Xform::translation(-0.009159, -0.016017, -0.006071) * Xform::rotation(Vector(0.78168, -0.5549, 0.2847), 15, true));
        const bop::DS ds = bop::fill(a, b, 0.0);
        const std::vector<int>& loose = ds.edges[2].blocks;
        MINI_CHECK(loose.size() == 3 && ds.edges[6].blocks.size() == 1);
        const int cut = loose.size() == 3 ? ds.blocks[loose[1]].last.vertex : 0;
        int sections = 0, from_cut = 0;
        for (const bop::PaveBlock& k : ds.blocks)
            if (k.curve >= 0 && ds.curves[k.curve].face_a == 0 && ds.curves[k.curve].face_b == 2)
                ++sections, from_cut += k.first.vertex == cut || k.last.vertex == cut;
        MINI_CHECK(sections == 1 && from_cut == 1);
        MINI_CHECK(ds.vertices[cut].point.distance(Point(0.00218408398, 0.00351964513, -0.045)) < 1e-9 && ds.vertices[cut].tolerance < 5.1e-4);
    }
}

MINI_TEST("Bop FF", "Sections Crossing Beside A Vertex They Share") {
    // PostTreatFF: the sections of a corner's walls end at the vertex of the walls' loose edge and cross at the corner beside it, 1.2 tolerances off at a right angle and 16 at 6 degrees.
    // Two lines that share a vertex cross nowhere else (IntTools_EdgeEdge::ComputeLineLine); other curves make no vertex within ten times the tolerances of the shared one (PerformEE), and one past that.
    const auto crossings = [](double angle, bool round) {
        const bop::DS ds = bop::fill(corner(1e-4, 1.2e-4, angle), cutter(angle, round), 0.0);
        int at_corner = 0, sections = 0;
        for (int i = 0; i < static_cast<int>(ds.vertices.size()); ++i)
            at_corner += ds.real(i) == i && ds.vertices[i].point.distance(Point(0, 0, 0.02)) < 1e-9;
        for (const bop::PaveBlock& k : ds.blocks)
            sections += k.curve >= 0;
        return at_corner == 1 && sections == 4 ? 1 : at_corner == 0 && sections == 2 ? 0 : -1;
    };
    MINI_CHECK(crossings(90, false) == 0 && crossings(6, false) == 0);
    MINI_CHECK(crossings(90, true) == 0 && crossings(6, true) == 1);
}

MINI_TEST("Bop FF", "Vertex Of Two Crossings Reaches Its Section") {
    // PerformEF: a corner's loose edge crosses two faces at one point, the first at a sine of 0.25 and a level one. The vertex is of both crossings (TreatNewVertices),
    // no pave the second one found (myVertsToAvoidExtension), and extends (ExtendedTolerance) to the end of a wall's section with the first face, 4e-4 off.
    const double h = 0.02, nz = 0.25, nx = std::sqrt(1 - nz * nz);
    const auto at = [&](double u, double v) { return Point(v * nz - 1e-4, u - 1e-4, h - v * nx); };
    BRep b = patch(NurbsSurface::create(false, false, 1, 1, 2, 2, {Point(-0.01, -0.01, h), Point(-0.01, 0.04, h), Point(0.04, -0.01, h), Point(0.04, 0.04, h)}),
                   patch(NurbsSurface::create(false, false, 1, 1, 2, 2, {at(-0.02, -0.02), at(-0.02, 0.02), at(0.05, -0.02), at(0.05, 0.02)})));
    b.add_solid({{b.add_shell({{0, BRepOrientation::Forward}, {1, BRepOrientation::Forward}}), BRepOrientation::Forward}});
    const bop::DS ds = bop::fill(corner(1e-4, 1.2e-4, 90), b, 0.0);
    const int cut = ds.edges[0].blocks.size() == 2 ? ds.blocks[ds.edges[0].blocks[0]].last.vertex : 0;
    int sections = 0, from_cut = 0;
    for (const bop::PaveBlock& k : ds.blocks)
        if (k.curve >= 0)
            ++sections, from_cut += k.first.vertex == cut || k.last.vertex == cut;
    MINI_CHECK(sections == 4 && from_cut == 4);
    MINI_CHECK(ds.vertices[cut].point.distance(Point(-1e-4, -1e-4, h)) < 1e-9 && std::abs(ds.vertices[cut].tolerance - 4e-4) < 1e-8);
}

MINI_TEST("Bop FF", "Vertex Of Crossing Edges Reaches Their Faces' Sections") {
    // ExtendedTolerance: an edge of a box crosses a corner's loose edge, one of its faces at a shallow angle. The walls' sections with that face leave the walls where the loose edge
    // comes within its tolerance of it, up to 1e-3 off: they end at the vertex of the two edges all the same.
    for (double sine : {0.25, 0.1}) {
        const BRep box = BRep::create_box(0.1, 0.1, 0.1).transformed(Xform::translation(-1e-4, 0, 0.02) * Xform::rotation_y(-std::asin(sine)) * Xform::translation(0.05, 0, -0.05));
        const bop::DS ds = bop::fill(corner(1e-4, 1.2e-4, 90), box, 0.0);
        const int cut = ds.edges[0].blocks.size() == 2 ? ds.blocks[ds.edges[0].blocks[0]].last.vertex : 0;
        int sections = 0, from_cut = 0;
        for (const bop::PaveBlock& k : ds.blocks)
            if (k.curve >= 0)
                ++sections, from_cut += k.first.vertex == cut || k.last.vertex == cut;
        MINI_CHECK(sections == 4 && from_cut == 4);
    }
}

MINI_TEST("Bop FF", "Branches Beside Others Are Drawn") {
    // A branch that passes 1e-7 beside a drawn one, or runs between the bounds where others cross it, is no drawn one: two points a quarter of its length apart tell.
    const double pi = Tolerance::PI;
    const auto ring = [&](double u) { return patch(Surface::torus(Point(0.67, 0, 0), Vector(-1, 0, 0), Vector(0, 0, 1), 1.26, 0.24, {u, u + pi, -0.5 * pi, 0})); };
    const BRep a = ring(-2 * pi), b = ring(-pi).transformed(Xform::rotation_z(5, true));
    MINI_CHECK(std::abs(length(bop_ff::intersect(a, 0, b, 0, 1e-7)) - 0.8915929) < 1e-4);
    for (double y : {-3e-7, -1e-7, 3e-7})
        MINI_CHECK(std::abs(turned_tubes(2, 0, y, 0) - 4.600) < 0.01);
}

MINI_TEST("Bop FF", "Walk Cut Back Onto Its Own Branch") {
    // Between two branches 1e-8 apart the halving back from a step onto the other ends up to 1e-4 off its own: straight across it, the walk goes on along its own.
    for (const auto& [angle, x, z, whole] : {std::array{5.0, 1e-8, 0.0, 2.2999}, std::array{5.0, -3e-8, 0.0, 2.2999}, std::array{6.0, 0.0, 1e-8, 2.0515}, std::array{15.0, 0.0, -3e-8, 1.3708}})
        MINI_CHECK(std::abs(turned_tubes(angle, x, 0, z) - whole) < 0.01);
}

MINI_TEST("Bop FF", "Half Rings Turned By Little") {
    // A fillet around a ring in two halves against itself turned about a point of its axis: the halves end beside the section in the plane between the two rings, one to either side of it, and no middle of a cell of one lies near the other.
    const double pi = Tolerance::PI;
    for (const auto& [radius, tube] : {std::pair(83.5, 12.0), std::pair(1.995, 0.025), std::pair(1.26, 0.24)})
        for (double angle : {0.5, 2.0, 5.0, 20.0}) {
            const auto half = [&](double u) { return patch(Surface::torus(Point(0, 0, -0.25 * radius), Vector(0, 0, 1), Vector(1, 0, 0), radius, tube, {u, u + pi, pi, 1.5 * pi})); };
            size_t lines = 0;
            for (double u : {0.0, pi})
                for (double w : {0.0, pi}) {
                    const BRep a = half(u), b = half(w).transformed(Xform::rotation_x(angle, true));
                    const bop_ff::Result r = bop_ff::intersect(a, 0, b, 0, 1e-7);
                    lines += r.curves.size();
                    MINI_CHECK(worst_fit(a, 0, b, 0, r) <= 1.0);
                }
            MINI_CHECK(lines == 2);
        }
}

MINI_TEST("Bop FF", "Cylinders Parting At One End") {
    // bmw Part3: a wall 230 long against its copy, whose axis runs 3.5e-7 beside its own at one end and 2.8e-7 to the other side at the other. They are one; the walk cut them in 2902 pieces.
    const BRep wall = patch(Surface::cylinder(Point(0, 0, 0), Vector(0, 0, 1), Vector(1, 0, 0), 6.5, {0, 2 * Tolerance::PI, 0, 230}));
    const BRep turned = wall.transformed(Xform::translation(3.5e-7, 0, 0) * Xform::rotation_y(-6.3e-7 / 230) * Xform::rotation_z(30, true));
    const bop_ff::Result r = bop_ff::intersect(wall, 0, turned, 0, 1e-7);
    MINI_CHECK(r.same_domain && r.curves.empty() && r.points.empty());
}

MINI_TEST("Bop FF", "Walk Straight On Where The Surfaces Touch") {
    // Two branches cross where the tubes of two half rings touch. A step there lands on either: the walk goes straight on from the crossing, and a step past a bound onto the other one is no end.
    const double pi = Tolerance::PI;
    const auto ring = [&](double u) { return patch(Surface::torus(Point(0, 0, 0), Vector(0, 0, 1), Vector(1, 0, 0), 1.995, 0.025, {u, u + pi, 0.5 * pi, pi})); };
    const auto whole = [&](double angle, const Vector& axis, double z) {
        const BRep a = ring(0), b = ring(pi).transformed(Xform::translation(0, 0, z) * Xform::rotation(axis, angle, true) * Xform::translation(0, 0, -z));
        const bop_ff::Result r = bop_ff::intersect(a, 0, b, 0, 1e-7);
        return worst_fit(a, 0, b, 0, r) <= 1.0 ? length(r) : 0.0;
    };
    for (const auto& [angle, expected] : {std::pair(20, 0.1760), std::pair(30, 0.1452), std::pair(45, 0.1265), std::pair(75, 0.1193)})
        MINI_CHECK(std::abs(whole(angle, Vector(1, 0, 0), 0.345) - expected) < 1e-3);
    for (const auto& [angle, expected] : {std::pair(3, 0.0833), std::pair(4, 0.0723), std::pair(5, 0.0657), std::pair(7, 0.0582)})
        MINI_CHECK(std::abs(whole(angle, Vector(-1, 0, 1), 0.0325) - expected) < 1e-3);
}

MINI_TEST("Bop FF", "Section Ending On The First Bound It Meets") {
    // Two quarter tubes cross where both of them end, the bounds 1e-7 apart: a section ends on the bound it meets first. The other one lies outside, where the surfaces part, and a step to it bent the curve by 3e-5.
    const BRep tube = patch(Surface::torus(Point(0, 27, 0), Vector(0, 1, 0), Vector(1, 0, 0), 9.5, 0.5, {0, 2 * Tolerance::PI, 0, 0.5 * Tolerance::PI}));
    for (double off : {5e-8, 1e-7, 2e-7, 3e-7}) {
        const bop_ff::Result r = bop_ff::intersect(tube, 0, tube.transformed(Xform::translation(0, 0, off) * Xform::rotation_x(30, true) * Xform::translation(0, 0, -off)), 0, 1e-7);
        MINI_CHECK(r.curves.size() == 4 && std::abs(length(r) - 3.0855) < 2e-3);
        MINI_CHECK(std::all_of(r.curves.begin(), r.curves.end(), [](const bop_ff::Curve& c) { return c.tolerance < 3e-7; }));
    }
}

MINI_TEST("Bop FF", "Section Over Two Bounds A Hair Apart") {
    // It comes in over a bound of the tube and, a tenth of a micrometre on, over one of the shaft. Held at the corner of both it starts off the surfaces by less than the tolerance, and that must not turn the line beside it.
    const double pi = Tolerance::PI;
    const BRep tube = patch(Surface::torus(Point(0, 0, 0), Vector(0, -0.5, std::sqrt(0.75)), Vector(1, 0, 0), 4, 1.5, {0, pi, -0.5 * pi, 0}));
    const Vector out(std::cos(5.9), std::sin(5.9), 0);
    for (double hair : {5e-8, 1e-7, 2e-7}) {
        const BRep shaft = patch(Surface::cylinder(tube.m_surfaces[0].point_at(2.5, -0.5 * pi) - out * 6.5 - Vector(0, 0, hair), Vector(0, 0, 1), Vector(out[1], -out[0], 0), 6.5, {0, pi, 0, 4}));
        const bop_ff::Result r = bop_ff::intersect(shaft, 0, tube, 0, 1e-7);
        MINI_CHECK(r.curves.size() == 1 && r.curves[0].tolerance < 1e-6 && std::abs(length(r) - 3.1644267) < 1e-6);
    }
}

MINI_TEST("Bop FF", "Torus Moved By A Hair Meets Itself Along Four Circles") {
    // Two circles of the tube, the top and the bottom. They meet at sines below 1e-6 all along, and still the angle tells the one a walk is on where they cross; an end on a seam is where the circle crosses it, not a third of a unit along.
    const BRep ring = BRep::create_torus(30, 8);
    for (int degrees : {40, 90, 130, 230, 270, 310}) {
        const double angle = degrees * Tolerance::PI / 180;
        const bop_ff::Result r = bop_ff::intersect(ring, 0, ring.transformed(Xform::translation(1e-5 * std::cos(angle), 1e-5 * std::sin(angle), 0)), 0, 1e-7);
        MINI_CHECK(std::abs(length(r) - 4 * Tolerance::PI * (30 + 8)) < 0.01);
    }
}

MINI_TEST("Bop FF", "Quadrics Swept Through The Angle Origin") {
    // IntAna_IntQuadQuad: a section that is not there at every angle starts at a root of its discriminant and has no vertex at angle 0; nor has one at the origin of the surface it is not swept over.
    const auto face = [](const Surface& s) {
        BRep b = patch(s.nurbs());
        b.m_surfaces[0] = s;
        return b;
    };
    const double pi = Tolerance::PI;
    const BRep part = face(Surface::cylinder(Point(0, 0, 0), Vector(0, 0, 1), Vector(1, 0, 0), 1, {-1, 1, -1, 1}));
    const BRep ball = face(Surface::sphere(Point(1, 0.05, 0), Vector(0, 0, 1), Vector(1, 0, 0), 0.3));
    const BRep cone = face(Surface::cone(Point(0, 0, 0), Vector(0, 0, 1), Vector(1, 0, 0), 1, 0.25 * pi, {pi, 3 * pi, -0.8, 0.8}));
    const BRep drill = face(Surface::cylinder(Point(0.5, 0.05, 0), Vector(1, 0, 0), Vector(0, 1, 0), 0.2, {0, 2 * pi, 0, 1}));
    for (const auto& [a, b] : {std::pair(part, ball), std::pair(cone, drill), std::pair(drill, cone)}) {
        const bop_ff::Result r = bop_ff::intersect(a, 0, b, 0, 0.0);
        MINI_CHECK(r.curves.size() == 1 && r.curves[0].curve.nurbs().point_at_start().distance(r.curves[0].curve.nurbs().point_at_end()) < 1e-6);
        MINI_CHECK(worst_fit(a, 0, b, 0, r) <= 1.0);
    }
}

MINI_TEST("Bop FF", "Equal Cylinders Whose Axes Miss") {
    // IntAna_QuadQuadGeo: ellipses that cross where the axes are within 1e-7 and the radii equal, else two branches that pass each other.
    const auto crossing = [](double gap, double radius) {
        const BRep a = BRep::create_cylinder(10, 60).transformed(Xform::translation(0, 0, -30));
        const BRep b = BRep::create_cylinder(radius, 60).transformed(Xform::translation(gap, 0, 0) * Xform::rotation_x(90, true) * Xform::translation(0, 0, -30));
        const int fa = face_near(a, Point(0, 10, 20)), fb = face_near(b, Point(0, 20, 10));
        const bop_ff::Result r = bop_ff::intersect(a, fa, b, fb, 0.0);
        return worst_fit(a, fa, b, fb, r) <= 1.0 ? nearest_on_curves(r, Point(10, 0, 0)) : -1.0;
    };
    const double met = crossing(5e-8, 10), missed = crossing(2e-7, 10), wider = crossing(0, 10 + 1e-7);
    MINI_CHECK(met >= 0 && met < 1e-6);
    MINI_CHECK(missed > 1e-4 && wider > 1e-4);
}

MINI_TEST("Bop FF", "Torus Patch Grazed Past Its Crest") {
    // IntAna_QuadQuadGeo Perform(gp_Pln, gp_Torus): a plane 1.7e-12 inside a torus tube of minor radius 12.7 cuts two circles 6.6e-6 from the crest, so the one inside a patch ending on the crest is no boundary restriction.
    const auto analytic_face = [](const Surface& s) {
        BRep b = patch(s.nurbs());
        b.m_surfaces[0] = s;
        return b;
    };
    const double pi = Tolerance::PI;
    const BRep torus = analytic_face(Surface::torus(Point(1.73e-12, 0, 0), Vector(1, 0, -9e-15), Vector(0, 1, 0), 177.8, 12.7, {0, 0.5 * pi, 0, 0.5 * pi}));
    const BRep plane = analytic_face(Surface::plane(Point(12.7, 500, -250), Vector(1, 0, 0), Vector(0, 1, 0), {-700, -300, 50, 450}));
    const bop_ff::Result r = bop_ff::intersect(torus, 0, plane, 0, 1e-7);
    MINI_CHECK(!r.same_domain && r.curves.size() == 1 && r.curves[0].curve.kind() == Curve::Kind::Circle);
    MINI_CHECK(r.curves.size() == 1 && r.curves[0].curve.radius() > 177.8 + 6e-6 && worst_fit(torus, 0, plane, 0, r) <= 1.0);
    // Recognised from NURBS a tube is only as near the plane that caps it as it fits, up to 1e-9 past it here: they touch, along the bound of the patch.
    for (const auto& [major, minor] : std::vector<std::pair<double, double>>{{10, 2.5}, {25.4, 5.08}, {177.8, 12.7}}) {
        const BRep tube = patch(Surface::torus(Point(0, 0, 0), Vector(0, 0, 1), Vector(1, 0, 0), major, minor, {0, 2 * pi, 0, 0.5 * pi}).nurbs());
        const BRep cap = patch(Surface::plane(Point(0, 0, minor), Vector(0, 0, 1), Vector(1, 0, 0), {-2 * major, 2 * major, -2 * major, 2 * major}).nurbs());
        const bop_ff::Result fitted = bop_ff::intersect(tube, 0, cap, 0, 1e-7);
        MINI_CHECK(!fitted.same_domain && fitted.curves.empty());
    }
}

// A face over the whole domain of a surface.
BRep face(const Surface& s) {
    BRep b = patch(s.nurbs());
    b.m_surfaces[0] = s;
    return b;
}

// The length of the sections of two surfaces where dense samples lie in both their domains.
double length_inside(const Surface& a, const Surface& b) {
    double sum = 0.0;
    for (const intersection_analytic::Section& s : intersection_analytic::surface_surface(a, b, 1e-7).curves) {
        const int n = 60000;
        const auto [t0, t1] = s.curve.domain();
        for (int k = 0; k < n; ++k) {
            const Point p = s.curve.point_at(t0 + (t1 - t0) * (k + 0.5) / n);
            bool in = true;
            for (const Surface* f : {&a, &b}) {
                const std::pair<double, double> uv = f->closest_parameters(p);
                in = in && uv.first <= f->domain(0).second && uv.first >= f->domain(0).first && Curve::wrapped(uv.second, f->domain(1).first, f->period(1)) <= f->domain(1).second && uv.second >= (f->period(1) > 0 ? -1e300 : f->domain(1).first);
            }
            sum += in ? s.curve.point_at(t0 + (t1 - t0) * k / n).distance(s.curve.point_at(t0 + (t1 - t0) * (k + 1) / n)) : 0.0;
        }
    }
    return sum;
}

MINI_TEST("Bop FF", "Sections Lie Where Dense Samples Are In Both Boxes") {
    // A section is searched for the pieces inside the boxes of both faces, the ranges that cannot hold one left out: its length is that of its samples in both.
    const Point o(0.1, -0.2, 0.05);
    const Vector z(0.1, 0.2, 1), x(1, 0, 0);
    const std::vector<Surface> rounds = {Surface::cylinder(o, z, x, 1, {0.4, 2.9, -0.7, 0.9}), Surface::cone(o, z, x, 1, 0.4, {0.4, 5.1, -0.9, 0.8}),
        Surface::sphere(o, z, x, 1, {0.4, 4.2, -0.8, 1.1}), Surface::torus(o, z, x, 1, 0.3, {0.4, 5.5, -1, 2.5})};
    for (const Surface& round : rounds)
        for (int i = 0; i < 16; ++i) {
            const double tilt = 0.21 * i;
            const Surface plane = Surface::plane(Point(0.1, 0.2, 0.7 * std::sin(1.7 * i)), Vector(std::sin(tilt), 0.3, std::cos(tilt)), Vector(0, 1, 0.1), {-1.5, 0.8, -1.2, 1.4});
            const bop_ff::Result r = bop_ff::intersect(face(round), 0, face(plane), 0, 0.0);
            MINI_CHECK(std::abs(length(r) - length_inside(round, plane)) < 3e-3 && worst_fit(face(round), 0, face(plane), 0, r) <= 1.0);
        }
    // Pieces narrower than the samples of a section: an ellipse whose lowest point dips into a cylinder's patch.
    const BRep drum = face(Surface::cylinder(Point(0, 0, 0), Vector(0, 0, 1), Vector(0, 1, 0), 1, {0, 2 * Tolerance::PI, 0, 2}));
    for (double depth : {1e-3, 1e-5, 1e-6, -1e-6, -1e-3}) {
        const bop_ff::Result r = bop_ff::intersect(drum, 0, face(Surface::plane(Point(0, 0, 3 - depth), Vector(1, 0.2, std::hypot(1.0, 0.2)), Vector(0, 1, 0), {-3, 3, -3, 3})), 0, 0.0);
        MINI_CHECK(r.curves.size() == (depth > 0 ? 1 : 0));
        const double half = std::acos(1 - std::max(depth, 0.0));
        MINI_CHECK(std::abs(length(r) - 2 * half - half * half * half / 3) < 2e-5);
    }
}

MINI_TEST("Bop FF", "Parabolas And Hyperbolas Leave And Enter A Box Along Any Axis") {
    // No bound is known for how fast these run: none may be read off an axis of the plane that happens to be square to some vector.
    const Surface cone = Surface::cone(Point(0, 0, 0), Vector(0, 0, 1), Vector(1, 0, 0), 1, Tolerance::PI / 4, {0.1, 6.2, -1.3, 6});
    int parabolas = 0, hyperbolas = 0;
    for (const auto& [z, x] : {std::pair{Vector(-1, 0, -1), Vector(0, 1, 0)}, {Vector(1, 1, 0), Vector(1, -1, 0)}, {Vector(1, 1, 1), Vector(1, 0, -1)}, {Vector(0, 1, 0), Vector(1, 0, 1)}})
        for (const std::array<double, 4>& box : {std::array{-3.0, 3.0, -2.0, 3.0}, {-3.0, 3.0, 0.4, 1.1}, {0.3, 1.2, -3.0, 3.0}, {-1.2, -0.3, -3.0, -0.4}}) {
            const Surface plane = Surface::plane(Point(0.2, 0.3, 0.1), z, x, box);
            for (const intersection_analytic::Section& s : intersection_analytic::surface_surface(cone, plane, 1e-7).curves)
                (s.curve.kind() == Curve::Kind::Parabola ? parabolas : hyperbolas) += s.curve.kind() >= Curve::Kind::Parabola;
            const bop_ff::Result r = bop_ff::intersect(face(cone), 0, face(plane), 0, 0.0);
            MINI_CHECK(std::abs(length(r) - length_inside(cone, plane)) < 3e-3 && worst_fit(face(cone), 0, face(plane), 0, r) <= 1.0);
        }
    MINI_CHECK(parabolas > 0 && hyperbolas > 0);
}

MINI_TEST("Bop FF", "Short Pieces At Both Ends Of A Hyperbola") {
    // What cuts a cone a hair beside its axis runs far along either side of it within a small step of the hyperbola: both pieces on a narrow band lie whole within the first and the last of the steps it is sampled in.
    const double pi = Tolerance::PI;
    const Surface band = Surface::cone(Point(0, 0, 0), Vector(0, 0, 1), Vector(0, 1, 0), 43, 0.66, {0, 2 * pi, 0, 2.46});
    for (const Surface& other : {Surface::plane(Point(1e-3, 0, 0), Vector(1, 0, 0), Vector(0, 1, 0), {-60, 60, -60, 60}), band.transformed(Xform::translation(2e-3, 0, 0) * Xform::rotation_z(1))}) {
        const bop_ff::Result r = bop_ff::intersect(face(band), 0, face(other), 0, 0.0);
        MINI_CHECK(!r.same_domain && r.curves.size() == 2 && std::abs(length(r) - 2 * 2.46) < 1e-3 && worst_fit(face(band), 0, face(other), 0, r) <= 1.0);
    }
}

MINI_TEST("Bop FF", "Patches Clear Of Each Other And Patches That Cross") {
    std::mt19937 random(5);
    const auto number = [&](double lo, double hi) { return lo + (hi - lo) * random() / 4294967295.0; };
    // Two height fields over one square cross where their difference changes its sign; creased where an inner nurbsknot is as multiple as the degree.
    const auto field = [&] {
        const int degree = 1 + random() % 3, multiple = 1 + random() % degree;
        std::vector<double> knots(degree, 0.0);
        for (double inner : {0.3, 0.6})
            knots.insert(knots.end(), multiple, inner);
        knots.insert(knots.end(), degree, 1.0);
        std::vector<double> at;
        for (size_t i = 0; i + degree <= knots.size(); ++i)
            at.push_back(std::accumulate(knots.begin() + i, knots.begin() + i + degree, 0.0) / degree);
        std::vector<std::array<double, 4>> cvs;
        for (double x : at)
            for (double y : at)
                cvs.push_back({x, y, number(-0.2, 0.2), 1.0});
        return face(degree, degree, knots, knots, cvs).m_surfaces[0].nurbs();
    };
    for (int i = 0; i < 40; ++i) {
        const NurbsSurface low = field(), high = field();
        double most = -1e300;
        for (int j = 0; j <= 120; ++j)
            for (int k = 0; k <= 120; ++k)
                most = std::max(most, low.point_at(j / 120.0, k / 120.0)[2] - high.point_at(j / 120.0, k / 120.0)[2]);
        for (double gap : {0.002, -0.03}) {
            const BRep a = patch(low), b = patch(high.transformed(Xform::translation(0, 0, most + gap)));
            const bop_ff::Result r = bop_ff::intersect(a, 0, b, 0, 0.0);
            MINI_CHECK(r.points.empty() && !r.same_domain && r.curves.empty() == (gap > 0) && worst_fit(a, 0, b, 0, r) <= 1.0);
        }
    }
    // A small patch through a face of any kind, wherever on it, and the same patch beside it.
    const Point o(0.1, -0.2, 0.05);
    const Vector z(0.1, 0.2, 1), x(1, 0, 0);
    const Curve arc = Curve::ellipse(Point(1, 0, 0), Vector(1, 0, 0), Vector(0, 0, 1), 0.5, 0.3, 0.2, 2.6);
    for (const Surface& s : {Surface::plane(o, z, x, {-1, 1, -1, 1}), Surface::cylinder(o, z, x, 1, {0.4, 2.9, -0.7, 0.9}), Surface::cone(o, z, x, 1, 0.4, {0.4, 5.1, -0.9, 0.8}), Surface::sphere(o, z, x, 1, {0.4, 4.2, -0.8, 1.1}),
                            Surface::torus(o, z, x, 1, 0.3, {0.4, 5.5, -1, 2.5}), Surface::extrusion(arc, Vector(0, 1, 0), 0, 1), Surface::revolution(Point(0, 0, 0), Vector(0, 0, 1), arc, 0.3, 5.0)}) {
        BRep whole = patch(s.nurbs());
        whole.m_surfaces[0] = s;
        for (int i = 0; i < 8; ++i) {
            const double u = number(s.domain(0).first, s.domain(0).second), v = number(s.domain(1).first, s.domain(1).second), turn = number(0, 3);
            const Vector n = s.normal_at(u, v), e = Vector(std::abs(n[0]) < 0.9 ? 1 : 0, std::abs(n[0]) < 0.9 ? 0 : 1, 0).cross(n).normalized();
            const Vector t = e * std::cos(turn) + n.cross(e) * std::sin(turn);
            const Point p = s.point_at(u, v);
            for (double lift : {0.0, 0.06}) {
                const Point q = p + n * lift;
                const BRep small = patch(NurbsSurface::create(false, false, 1, 1, 2, 2, {q - t * 0.05 - n * 0.05, q - t * 0.05 + n * 0.05, q + t * 0.05 - n * 0.05, q + t * 0.05 + n * 0.05}));
                const bop_ff::Result r = bop_ff::intersect(whole, 0, small, 0, 0.0);
                MINI_CHECK(lift > 0 ? r.curves.empty() : nearest_on_curves(r, p) < 1e-7);
            }
        }
    }
}

MINI_TEST("Bop FF", "A Contact Inside A Common Block Makes No Vertex") {
    // PerformEF: the top of a wall weaves within the tolerance of the rim of a sheet and passes through the sheet there. The pave block is common with the rim and is not intersected with its face: a vertex on the wall alone would leave the two with different blocks.
    std::vector<Point> points;
    for (int i = 0; i < 10; ++i)
        points.push_back({2.5 * (i / 2), 0, (i / 2 % 2 ? -9.4e-4 : 9.4e-4) - 1.5e-4 - 5 * (i % 2)});
    BRep sheet = patch(NurbsSurface::create(false, false, 1, 1, 2, 2, {{0, 0, 0}, {0, 5, 0}, {10, 0, 0}, {10, 5, 0}})), wall = patch(NurbsSurface::create(false, false, 4, 1, 5, 2, points));
    for (BRep* b : {&sheet, &wall}) {
        b->m_edges[0].tolerance = 1e-4;
        b->add_solid({{b->add_shell({{0, BRepOrientation::Forward}}), BRepOrientation::Forward}});
    }
    for (const bop::DS& ds : {bop::fill(sheet, wall, 0.0), bop::fill(wall, sheet, 0.0)}) {
        const std::vector<int>&rim = ds.edges[0].blocks, &top = ds.edges[4].blocks;
        MINI_CHECK(ds.ef_vertices.empty() && rim.size() == 3 && top.size() == 3);
        MINI_CHECK(ds.commons.size() == 1 && ds.blocks[rim[1]].common == 0 && ds.blocks[top[1]].common == 0);
    }
}

MINI_TEST("Bop FF", "Spheres Cut Beside Their Poles") {
    // Two spheres 1e-5 apart meet in a circle 5e-6 beside the poles, where it turns half about each axis within a hair: it is cut where it passes the angle origin, and each piece has its own pcurve.
    const BRep a = BRep::create_sphere(12.5);
    for (const Vector& step : {Vector(1e-5, 0, 0), Vector(0, 1e-5, 0), Vector(6e-6, 8e-6, 0)}) {
        const BRep b = a.transformed(Xform::translation(step[0], step[1], step[2]));
        const bop_ff::Result r = bop_ff::intersect(a, 0, b, 0, 0.0);
        double worst = 0.0;
        for (const bop_ff::Curve& c : r.curves)
            for (double s = 0.5; s > 1e-9; s *= 0.7)
                for (double t : {c.curve.domain().first + s * (c.curve.domain().second - c.curve.domain().first), c.curve.domain().second - s * (c.curve.domain().second - c.curve.domain().first)}) {
                    const Point p = c.curve.point_at(t), ua = c.pcurve_a.point_at(t), ub = c.pcurve_b.point_at(t);
                    worst = std::max({worst, p.distance(a.m_surfaces[0].point_at(ua[0], ua[1])), p.distance(b.m_surfaces[0].point_at(ub[0], ub[1]))});
                }
        MINI_CHECK(std::abs(length(r) - 25 * Tolerance::PI) < 1e-4 && worst < 1e-7);
    }
}

MINI_TEST("Bop FF", "A Point Held At A Bound Beside The End Of The Section") {
    // A ball whose equator lies 6e-8 below the rim of a turned quarter circle: a seed held at the rim lies off the section a hair from where the section crosses it, and kept it turns the line there, so that the curve fitted through it leaves both surfaces.
    const std::vector<Point> cvs = {Point(-2.5, -7.599342076785, 9.4), Point(-2.5, -7.599342076785, 8.824041346842), Point(-2.471727806625, -7.5134020493, 8.248083655693), Point(-2.415182683336, -7.34151975544, 7.689884270794),
                                    Point(-2.331820320233, -7.088120110021, 7.167230692092), Point(-2.224541908298, -6.762021970119, 6.69599443211), Point(-1.970001739966, -5.988286845544, 5.881465893448), Point(-1.822740408721, -5.540651153221, 5.538174975253),
                                    Point(-1.659411165377, -5.044173236694, 5.271415413324), Point(-1.484973857596, -4.513929727582, 5.090471018798), Point(-1.304987079112, -3.966817287983, 5), Point(-1.125, -3.419703934553, 5)};
    NurbsCurve arc(3, false, 7, 12);
    for (int i = 0; i < 12; ++i)
        arc.set_cv(i, cvs[i]);
    for (int k = 0; k < 17; ++k)
        arc.set_nurbsknot(k, k < 6 ? 0.0 : k < 11 ? 0.785398163397 : 1.570796326795);
    const BRep ball = patch(Surface::sphere(Point(-4.8, -4.8, 4.99999994), Vector(0, 0, 1), Vector(1, 0, 0), 4.8));
    const BRep turned = patch(Surface::revolution(Point(0, 0, 9.4), Vector(0, 0, -1), Curve(arc), -7.3686565325154794, -5.8333614896995245));
    for (const bop_ff::Result& r : {bop_ff::intersect(ball, 0, turned, 0, 0.0), bop_ff::intersect(turned, 0, ball, 0, 0.0)}) {
        MINI_CHECK(r.curves.size() == 2);
        for (const bop_ff::Curve& c : r.curves)
            MINI_CHECK(c.tolerance < 1e-7);
    }
}

MINI_TEST("Bop FF", "Needles Turned About A Line Through Their Seams") {
    // 64fb7aac against its copy turned 30 degrees: a needle of revolution and its copy turned about a line through the point where their seams cross meet in a plane curve through that point and in a loop round the needle that crosses the plane curve where the two touch, 2e-4 beside the seams. IntWalk_PWalking::TestArret ends each arc of the loop where it crosses a seam, not 8e-4 away at the corner of the two seams.
    const double h = 6.0355339;
    const Curve arc = Curve::circle(Point(7, 0, 5), Vector(-7, 0, 1).normalized(), Vector(1, 0, 7).normalized(), std::sqrt(50.0), 0.0, std::atan2(0.8, -0.6));
    const BRep a = patch(Surface::revolution(Point(0, 0, 0), Vector(0, 0, 1), arc));
    const BRep b = a.transformed(Xform::translation(0, 0, h) * Xform::rotation_x(30, true) * Xform::translation(0, 0, -h));
    const Point corner(7 - std::sqrt(50 - (h - 5) * (h - 5)), 0, h);
    for (const bop_ff::Result& r : {bop_ff::intersect(a, 0, b, 0, 0.0), bop_ff::intersect(b, 0, a, 0, 0.0)}) {
        int ends = 0;
        double worst = 0.0;
        for (const bop_ff::Curve& c : r.curves) {
            worst = std::max(worst, c.tolerance);
            for (double t : {c.curve.domain().first, c.curve.domain().second})
                ends += c.curve.point_at(t).distance(corner) < 1e-4;
        }
        MINI_CHECK(r.curves.size() == 7 && ends == 2 && worst < 1e-7);
    }
}

MINI_TEST("Bop FF", "Interior Pave Is Not Kept At A Split Section End Past Its Reach") {
    const double pi = Tolerance::PI;
    BRep a = patch(Surface::cone(Point(-3.469, 0.515, 0.25), Vector(0, -1, 0), Vector(-1, 0, 0), 0.0547472, 0.0099484, {pi, 3 * pi, 0.69287, 1.03339}));
    a.add_solid({{a.add_shell({{0, BRepOrientation::Forward}}), BRepOrientation::Forward}});
    const Surface cyl = Surface::cylinder(Point(-3.781, 0, 0.25), Vector(1, 0, 0), Vector(0, 1, 0), 0.1875, {0, pi, 0, 0.625});
    BRep b;
    const int srf = b.add_surface(cyl);
    const std::array<std::pair<double, double>, 6> uv = {{{0, 0}, {pi, 0}, {pi, 0.26424}, {pi, 0.35976}, {pi, 0.625}, {0, 0.625}}};
    std::vector<int> v;
    for (const auto& [u, w] : uv)
        v.push_back(b.add_vertex(cyl.point_at(u, w)));
    std::vector<BRepRef> wire;
    for (size_t i = 0; i < uv.size(); ++i) {
        const size_t j = (i + 1) % uv.size();
        NurbsCurve c3 = (i == 2)
            ? Curve::circle(Point(-3.469, -0.1844, 0.25), Vector(-1, 0, 0), Vector(0, 0, 1), 0.04776, 0, pi).nurbs()
            : cyl.nurbs().iso_curve(uv[i].second == uv[j].second ? 0 : 1, uv[i].second == uv[j].second ? uv[i].second : uv[i].first);
        if (i != 2) {
            if (uv[i].second == uv[j].second) {
                if (uv[j].first < uv[i].first)
                    c3.reverse();
            } else {
                c3.trim(std::min(uv[i].second, uv[j].second), std::max(uv[i].second, uv[j].second));
                if (uv[j].second < uv[i].second)
                    c3.reverse();
            }
        }
        NurbsCurve c2 = (i == 2)
            ? NurbsCurve::create(false, 2, {Point(pi, 0.26424, 0), Point(pi - 0.52, 0.312, 0), Point(pi, 0.35976, 0)})
            : NurbsCurve::create(false, 1, {Point(uv[i].first, uv[i].second, 0), Point(uv[j].first, uv[j].second, 0)});
        c2.set_domain(c3.domain_start(), c3.domain_end());
        const int e = b.add_edge(b.add_curve_3d(c3), v[i], v[j], i == 2 ? 0.014 : 0.0);
        b.add_pcurve(e, srf, b.add_curve_2d(c2));
        wire.push_back({e, BRepOrientation::Forward});
    }
    b.add_face(srf, {{b.add_wire(wire), BRepOrientation::Forward}});
    b.add_solid({{b.add_shell({{0, BRepOrientation::Forward}}), BRepOrientation::Forward}});
    const bop::DS ds = bop::fill(a, b.transformed(Xform::rotation_z(5, true)), 1e-7);
    double max_vtol = 0.0;
    for (const bop::Vertex& vt : ds.vertices)
        max_vtol = std::max(max_vtol, vt.tolerance);
    MINI_CHECK(ds.curves.size() == 2 && ds.curves[0].paves.size() == 3 && ds.curves[1].paves.size() == 2);
    MINI_CHECK(max_vtol < 0.015);
}

MINI_TEST("Bop FF", "Symmetric Step Over Saddle Retries Off Perpendicular Branch") {
    const double pi = Tolerance::PI;
    const BRep t0 = patch(Surface::torus(Point(0, 0, 0), Vector(0, -1, 0), Vector(-1, 0, 0), 6.25, 0.5, {-pi, pi, 0, 0.5 * pi}));
    const BRep t1 = t0.transformed(Xform::translation(-3e-8, 23.6, 0) * Xform::rotation_z(5.0, true) * Xform::translation(0, -23.6, 0));
    const bop_ff::Result rt = bop_ff::intersect(t0, 0, t1, 0, 1e-7);
    int south_neg = 0, south_pos = 0;
    for (const bop_ff::Curve& c : rt.curves)
        for (double t : {c.curve.domain().first, c.curve.domain().second}) {
            south_neg += c.curve.point_at(t).distance(Point(1.05223, -0.5, -6.16079)) < 1e-4;
            south_pos += c.curve.point_at(t).distance(Point(1.05223, -0.5, 6.16079)) < 1e-4;
        }
    MINI_CHECK(rt.curves.size() == 4);
    MINI_CHECK(south_neg == 1 && south_pos == 1);

    const BRep a = patch(Surface::torus(Point(0, 205.2789, 0), Vector(0, -1, 0), Vector(0, 0, -1), 56.75, 0.5, {0, pi, 0, pi}));
    const BRep b = patch(Surface::torus(Point(0, 205.2789, 0), Vector(0, -1, 0), Vector(0, 0, -1), 56.75, 0.5, {pi, 2 * pi, 0, 0.5 * pi}))
        .transformed(Xform::translation(4.9999997e-8, 212.2789, 0) * Xform::rotation_z(5.0, true) * Xform::translation(-4.9999997e-8, -212.2789, 0));
    const bop_ff::Result r = bop_ff::intersect(a, 0, b, 0, 1e-7);
    int north = 0;
    for (const bop_ff::Curve& c : r.curves)
        for (double t : {c.curve.domain().first, c.curve.domain().second})
            north += c.curve.point_at(t).distance(Point(0.305627, 205.2789, 57.249184)) < 1e-4;
    MINI_CHECK(north == 1);
}

MINI_TEST("Bop FF", "A Section That Ends Inside A Rim Both Sheets Share Cuts It") {
    // 00281040_fillet_16 against its copy turned 5 degrees: two sheets z = y^2 g(x) on one rim y = 0, along which they touch, whose g cross at x = 5. Their section x = 5 runs from where their far edges cross down to the rim and ends there on the bounds of both, inside the common block of the rims. No pave holds that end: PutBoundPaveOnCurve puts a vertex there, and the rims are cut at it.
    const auto sheet = [](double g0, double g1) {
        BRep b = patch(NurbsSurface::create(false, false, 1, 2, 2, 3, {{0, 0, 0}, {0, 2.5, 0}, {0, 5, 25 * g0}, {10, 0, 0}, {10, 2.5, 0}, {10, 5, 25 * g1}}));
        b.add_solid({{b.add_shell({{0, BRepOrientation::Forward}}), BRepOrientation::Forward}});
        return b;
    };
    const BRep a = sheet(0.1, 0.3), b = sheet(0.3, 0.1);
    const bop::DS ds = bop::fill(a, b, 0.0);
    const std::vector<int>&rim_a = ds.edges[0].blocks, &rim_b = ds.edges[4].blocks, &piece = ds.faces[0].sc_blocks;
    MINI_CHECK(rim_a.size() == 2 && rim_b.size() == 2 && ds.blocks[rim_a[0]].common >= 0 && ds.blocks[rim_a[1]].common >= 0);
    MINI_CHECK(piece.size() == 1 && ds.faces[1].sc_blocks == piece);
    const auto at = [&](const bop::Pave& p) { return ds.vertices[ds.real(p.vertex)].point; };
    for (int k : piece) {
        const bop::PaveBlock& block = ds.blocks[k];
        MINI_CHECK(std::min(at(block.first).distance(Point(5, 0, 0)) + at(block.last).distance(Point(5, 5, 5)), at(block.last).distance(Point(5, 0, 0)) + at(block.first).distance(Point(5, 5, 5))) < 1e-6);
    }
}

MINI_TEST("Bop FF", "A Section Along A Crest Keeps Its Piece To The Corner Whichever Way It Is Turned") {
    // 00173815_fillet_11 against its copy turned 5 degrees: a cove meets a dome at a crest, and the dome turned either way crosses the crest at its corner. Their section runs along the crest from the corner and leaves it 2e-3 away, where the walk cuts it in two: only the end of the long piece is a vertex of its own, the short one only grazes the crest. PostTreatFF fuses the ends of the sections of a pair, so the short piece takes that vertex whichever of the two comes first, and the dome holds both pieces.
    const auto sheet = [](BRep b) {
        b.add_solid({{b.add_shell({{0, BRepOrientation::Forward}}), BRepOrientation::Forward}});
        return b;
    };
    const BRep cove = sheet(patch(Surface::cylinder(Point(-131.3299561565, 0, 137.45012512981), Vector(0, 1, 0), Vector(0.21859165775292608, 0, -0.97581642082967), 137.60797857412, {5.235988279406582, 6.283185307179586, -9.53, 9.53})));
    for (double turn : {5.0, -5.0}) {
        const BRep dome = sheet(patch(Surface::cylinder(Point(0.0001916174731917, 0, -5.238346375478), Vector(0, 1, 0), Vector(-1.8860294485824176e-06, 0, 0.9999999999982214), 101.59834637565, {0.0, 1.4879427829132097, -19.05, 19.05})).transformed(Xform::rotation_z(turn, true)));
        const bop::DS ds = bop::fill(cove, dome, 0.0);
        int corner = 0;
        for (const std::vector<int>* blocks : {&ds.faces[1].sc_blocks, &ds.faces[1].in_blocks})
            for (int k : *blocks)
                for (const bop::Pave& p : {ds.blocks[k].first, ds.blocks[k].last})
                    corner += ds.vertices[ds.real(p.vertex)].point.distance(Point(0, 0, 96.36)) < 1e-6;
        MINI_CHECK(ds.faces[1].sc_blocks.size() + ds.faces[1].in_blocks.size() == 2 && corner == 1);
    }
}

MINI_TEST("Bop FF", "A Section That Crosses A Bound Both Sheets Share Is Cut There") {
    // Two sheets z = +-(x - 5)(0.002 + y^2) / 2 over x in [4, 6], y in [-1, 1], each without its part right of x = 4.5 below y = 0, so that their edge along y = 0 lies inside their uv boxes; both lay it on the line z = 0, 0.001 loose. They cross along x = 5 only, and their section runs across the uv box through the middle of that edge, where no pave stands: OCCT walks on through, and the sheets keep no piece of it. The section leaves both sheets there, so it is cut at a vertex, and so is the common block of the edges.
    const auto sheet = [](double sign) {
        std::vector<Point> pts;
        for (int i = 0; i < 2; ++i)
            for (int j = 0; j < 3; ++j)
                pts.push_back(Point(4.0 + 2.0 * i, -1.0 + j, sign * (i ? 0.5 : -0.5) * (0.002 + (j == 1 ? -1.0 : 1.0))));
        const NurbsSurface s = NurbsSurface::create(false, false, 1, 2, 2, 3, pts);
        const std::array<std::array<double, 2>, 6> corners = {{{0, 0}, {0.25, 0}, {0.25, 0.5}, {1, 0.5}, {1, 1}, {0, 1}}};
        BRep b;
        const int surface = b.add_surface(s);
        std::vector<int> vertices;
        for (int i = 0; i < 6; ++i) {
            const Point p = s.point_at(corners[i][0], corners[i][1]);
            vertices.push_back(i == 2 || i == 3 ? b.add_vertex(Point(p[0], p[1], 0.0), 0.0011) : b.add_vertex(p));
        }
        std::vector<BRepRef> edges;
        for (int i = 0; i < 6; ++i) {
            const auto &p = corners[i], &q = corners[(i + 1) % 6];
            NurbsCurve world = NurbsCurve::create(false, 1, {b.m_vertices[vertices[i]].point, b.m_vertices[vertices[(i + 1) % 6]].point});
            if (i != 2) {
                const int dir = p[1] == q[1] ? 0 : 1;
                world = s.iso_curve(dir, dir ? p[0] : p[1]);
                world.trim(std::min(p[dir], q[dir]), std::max(p[dir], q[dir]));
                if (q[dir] < p[dir])
                    world.reverse();
            }
            const int edge = b.add_edge(b.add_curve_3d(world), vertices[i], vertices[(i + 1) % 6], i == 2 ? 0.0011 : 0.0);
            NurbsCurve line = NurbsCurve::create(false, 1, {Point(p[0], p[1], 0), Point(q[0], q[1], 0)});
            line.set_domain(world.domain_start(), world.domain_end());
            b.add_pcurve(edge, surface, b.add_curve_2d(line));
            edges.push_back({edge, BRepOrientation::Forward});
        }
        b.add_face(surface, {{b.add_wire(edges), BRepOrientation::Forward}});
        b.add_solid({{b.add_shell({{0, BRepOrientation::Forward}}), BRepOrientation::Forward}});
        return b;
    };
    const BRep a = sheet(1.0), b = sheet(-1.0);
    const bop::DS ds = bop::fill(a, b, 0.0);
    const std::vector<int>&shared_a = ds.edges[2].blocks, &shared_b = ds.edges[8].blocks, &piece = ds.faces[0].sc_blocks;
    MINI_CHECK(shared_a.size() == 2 && shared_b.size() == 2 && ds.blocks[shared_a[0]].common >= 0 && ds.blocks[shared_a[1]].common >= 0);
    MINI_CHECK(piece.size() == 1 && ds.faces[1].sc_blocks == piece);
    const auto at = [&](const bop::Pave& p) { return ds.vertices[ds.real(p.vertex)].point; };
    for (int k : piece) {
        const bop::PaveBlock& block = ds.blocks[k];
        MINI_CHECK(std::min(at(block.first).distance(Point(5, 0, 0)) + at(block.last).distance(Point(5, 1, 0)), at(block.last).distance(Point(5, 0, 0)) + at(block.first).distance(Point(5, 1, 0))) < 1e-6);
    }
}

MINI_TEST("Bop FF", "Helical Thread Flanks And Curved Fillets Crossing At Five Degrees") {
    // IntPolyh_Intersection::AnalyzeIntersection, TrianglesDeflectionsRefinementBSB: opposing helical thread flanks need per-span sampling past 24 so chords do not alias across the cylinder, and one-span curved fillets blending a circular rim to a straight one with opposed v directions need refined cells so opposite quad-diagonal sagittas do not pierce across the near-circular band.
    std::vector<Point> up, down;
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j <= 128; ++j) {
            const double ang = 0.25 * Tolerance::PI * j, r = 13.0 + 2.0 * i;
            up.push_back(Point(r * std::cos(ang), r * std::sin(ang), 0.08 * j + 0.04 * i));
            down.push_back(Point(r * std::cos(ang), r * std::sin(ang), 0.08 * j + 0.04 * (1 - i)));
        }
    const BRep flank_a = patch(NurbsSurface::create(false, false, 1, 3, 2, 129, up));
    const BRep flank_b = patch(NurbsSurface::create(false, false, 1, 3, 2, 129, down)).transformed(Xform::rotation_z(5, true));
    const bop_ff::Result helix = bop_ff::intersect(flank_a, 0, flank_b, 0, 0.0);
    MINI_CHECK(!helix.alike && helix.curves.size() == 1 && worst_fit(flank_a, 0, flank_b, 0, helix) <= 1.0);

    const std::vector<std::array<double, 4>> cvs_a = {
        {0.0, -14.01707838328, 12.7, 1.0}, {0.298874488404, -13.99342909782, 12.7, 1.0}, {0.597748976808, -13.97781047494, 12.7, 1.0}, {0.896623465211, -13.97, 12.7, 1.0}, {1.195497953615, -13.97, 12.7, 1.0},
        {0.0, -18.44814282226, 12.7, 0.753600282528}, {0.303409861111, -18.57975322187, 12.7, 0.742335460281}, {0.604073850805, -18.72376357476, 12.7, 0.730846069114}, {0.901613143339, -18.88037986934, 12.7, 0.719112285099}, {1.195497953615, -19.05, 12.7, 0.707106781187},
        {0.0, -19.05, 17.09, 1.0}, {0.298874488404, -19.05, 17.2625, 1.0}, {0.597748976808, -19.05, 17.435, 1.0}, {0.896623465211, -19.05, 17.6075, 1.0}, {1.195497953615, -19.05, 17.78, 1.0}};
    std::vector<std::array<double, 4>> cvs_b;
    for (int i = 0; i < 3; ++i)
        for (int j = 4; j >= 0; --j) {
            std::array<double, 4> q = cvs_a[i * 5 + j];
            q[0] = -q[0];
            cvs_b.push_back(q);
        }
    const BRep fillet_a = face(2, 4, {0, 0, 1, 1}, {0, 0, 0, 0, 1, 1, 1, 1}, cvs_a);
    const BRep fillet_b = face(2, 4, {0, 0, 1, 1}, {0, 0, 0, 0, 1, 1, 1, 1}, cvs_b).transformed(Xform::rotation_z(5, true));
    const bop_ff::Result cross = bop_ff::intersect(fillet_a, 0, fillet_b, 0, 0.0);
    MINI_CHECK(!cross.alike && !cross.curves.empty() && worst_fit(fillet_a, 0, fillet_b, 0, cross) <= 1.0);
}

MINI_TEST("Bop FF", "A Crease Section Ending On A Shared Rim Does Not Cut It") {
    // Two twisted sheets z = +-4e-5 (x - 50) (y / 5) over [0, 100] x [0, 5] share the tight rim y = 0 and meet within 4e-5 rad along x = 50:
    // PutBoundPaveOnCurve refuses the crease end (50, 0, 0) and cut_shared_bounds must not treat the section's own endpoint as an interior crossing.
    const auto sheet = [](double sign) {
        BRep b = patch(NurbsSurface::create(false, false, 1, 1, 2, 2, {{0, 0, 0}, {0, 5, -2e-3 * sign}, {100, 0, 0}, {100, 5, 2e-3 * sign}}));
        b.add_solid({{b.add_shell({{0, BRepOrientation::Forward}}), BRepOrientation::Forward}});
        return b;
    };
    const bop::DS ds = bop::fill(sheet(1.0), sheet(-1.0), 1e-7);
    MINI_CHECK(ds.edges[0].blocks.size() == 1 && ds.edges[4].blocks.size() == 1 && ds.faces[0].sc_blocks.empty());
}

MINI_TEST("Bop FF", "Multi Span Extruded Spline Seeds Narrow Lobe") {
    std::vector<Point> wall_pts, arch_pts;
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 99; ++j) {
            const double x = 0.2 * j, y = (j == 32 || j == 33) ? 0.3 : -0.2;
            wall_pts.push_back(Point(x, y, 4.0 * i));
        }
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            arch_pts.push_back(Point(10.0 * j, 0.05 * i * (2 - i), 2.0 * i));
    const BRep wall = patch(NurbsSurface::create(false, false, 1, 3, 2, 99, wall_pts));
    const BRep arch = patch(NurbsSurface::create(false, false, 2, 2, 3, 3, arch_pts));
    const bop_ff::Result r = bop_ff::intersect(wall, 0, arch, 0, 1e-7);
    MINI_CHECK(r.curves.size() == 2 && worst_fit(wall, 0, arch, 0, r) <= 1.0);
}

MINI_TEST("Bop FF", "Recognized Nurbs Cylinders Keep Unbroken Ellipse Arc") {
    const BRep a = patch(Surface::cylinder(Point(15, -10, 0), Vector(0, 1, 0), Vector(1, 0, -0.25).normalized(), 1.5, {-1.2, 0.0, 0.0, 20.0}).nurbs());
    const BRep b = a.transformed(Xform::rotation_z(5.0, true));
    const bop_ff::Result r = bop_ff::intersect(a, 0, b, 0, 1e-7);
    MINI_CHECK(r.curves.size() == 1);
}

MINI_TEST("Bop FF", "A Crease Section Along A Shared Circular Bound Does Not Cut It") {
    // A cone about the x-axis united with a z-pole sphere tangent to it along x = 12.93934, r = 1.06066 shares that circular bound with its copy turned 30 degrees about an x-axis shifted 5e-8 off-center: FF walks crease curves with local sawtooth jitter along the shared circle, which cut_shared_bounds leaves uncut without spurious crossing paves.
    const double cx = 11.8786796564404, s = 1.5 / std::sqrt(2.0), x0 = 14.0 - s;
    const Point p0(cx, 0, -1.5), p1(cx, 0, 1.5), q0(x0, 0, 0), q1(x0, s, 0), q2(cx, 2.0 * s, 0), q3(cx, 0, 0);
    const BRep ball = brep_sweep::revolve(brep_sweep::face({Curve::circle(Point(cx, 0, 0), Vector(0, 0, -1), Vector(1, 0, 0), 1.5, 0.0, Tolerance::PI), Curve::line(p1, p0)}), Point(cx, 0, 0), Vector(0, 0, 1), 2.0 * Tolerance::PI);
    const BRep cone = brep_sweep::revolve(brep_sweep::face({Curve::line(q0, q1), Curve::line(q1, q2), Curve::line(q2, q3), Curve::line(q3, q0)}), Point(13, 0, 0), Vector(-1, 0, 0), 2.0 * Tolerance::PI);
    const BRep nose = bop::apply(ball, cone, bop::Operation::Union, 1e-7);
    const Xform turn = Xform::translation(0, -5e-8, 5e-8) * Xform::rotation_x(30, true) * Xform::translation(0, 5e-8, -5e-8);
    const bop::DS ds = bop::fill(nose, nose.transformed(turn), 1e-7);
    int spurious = 0;
    for (const bop::Section& c : ds.curves)
        spurious += c.paves.size() > 3;
    MINI_CHECK(!ds.curves.empty() && spurious == 0);
}

MINI_TEST("Bop FF", "Flat Spline Turned Is Still A Plane") {
    std::vector<Point> pts;

    for (const Point& foot : {Point(-2.906, -6.366, 0), Point(-1.6, -5.783, 0)})
        for (double z : {83.672, 81.836, 40.0, -1.836, -3.672})
            pts.push_back(foot + Vector(0, 0, z));

    const NurbsSurface wall = NurbsSurface::create(
        false,
        false,
        1,
        2,
        2,
        5,
        pts
    );
    const BRep a = patch(wall);

    for (int angle = 5; angle < 90; angle += 5) {
        const Xform spin = Xform::translation(0, 0, 40) * Xform::rotation_x(angle, true) * Xform::translation(0, 0, -40);
        const BRep b = a.transformed(spin);
        const bop_ff::Result r = bop_ff::intersect(
            a,
            0,
            b,
            0,
            1e-7
        );
        const double fit = worst_fit(
            a,
            0,
            b,
            0,
            r
        );

        MINI_CHECK(b.m_surfaces[0].nurbs().is_planar(nullptr, 1e-7));
        MINI_CHECK(!r.same_domain);
        MINI_CHECK(r.curves.size() == 1);
        MINI_CHECK(fit <= 1.0);
    }
}

MINI_TEST("Bop FF", "A Section That Dips Out Of A Face Before Its Corner Ends Where It Leaves") {
    const std::array<std::array<double, 4>, 3> cases{{
        {2.4, 0.22, 0.2375, 1.8},
        {2.3, 0.39, 0.26, 1.7},
        {2.3, 0.28, 0.23, 1.7}
    }};

    for (const std::array<double, 4>& row : cases) {
        const double l = row[0];
        const double dip = row[1];
        const double k = row[2];
        const double c = row[3];
        const double r = l - dip;
        std::vector<Point> wall;

        for (int i = 0; i < 4; ++i)
            for (double z : {-15.0, 15.0}) {
                const double cubic = i == 3 ? l * l * l : 0.0;
                const double y = k * (cubic - (c + r + l) * i * (i - 1) / 6 * l * l + (c * r + c * l + r * l) * i * l / 3 - c * r * l);
                wall.push_back(Point(i * l / 3, y, z));
            }

        const NurbsSurface wall_srf = NurbsSurface::create(
            false,
            false,
            3,
            1,
            4,
            2,
            wall
        );
        const NurbsSurface floor_srf = NurbsSurface::create(
            false,
            false,
            1,
            1,
            2,
            2,
            {{0, 0, 0}, {0, 30, 1}, {l, 0, 0}, {l, 30, -1}}
        );
        const BRep a = patch(wall_srf);
        const BRep b = patch(floor_srf);
        const bop_ff::Result found = bop_ff::intersect(
            a,
            0,
            b,
            0,
            1e-7
        );

        MINI_CHECK(found.curves.size() == 1);
        MINI_CHECK(found.curves[0].tolerance < 1e-6);
        MINI_CHECK(nearest_on_curves(found, Point(r, 0, 0)) < 1e-6);
        MINI_CHECK(nearest_on_curves(found, Point(l, 0, 0)) > 0.9 * dip);
    }
}

MINI_TEST("Bop FF", "High Degree Multi Turn Thread Flank Runout") {
    std::vector<Point> pts;
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 173; ++j) {
            const double ang = (16.0 * Tolerance::PI * j) / 172.0, r = 36.5 + 5.0 * i;
            const double end = std::max(0, j - 150);
            pts.push_back(Point(r * std::cos(ang), r * std::sin(ang), 0.32 * j + 4.0 * i - 0.02 * end * end));
        }
    const BRep a = patch(NurbsSurface::create(false, false, 1, 3, 2, 173, pts));
    const BRep b = a.transformed(Xform::rotation_z(-5.0, true));
    const bop_ff::Result r = bop_ff::intersect(a, 0, b, 0, 1e-7);
    MINI_CHECK(!r.alike && !r.curves.empty() && worst_fit(a, 0, b, 0, r) <= 1.0);
}
