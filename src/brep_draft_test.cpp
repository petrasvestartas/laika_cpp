#include "bop.h"
#include "brep_area.h"
#include "brep_chamfer.h"
#include "brep_check.h"
#include "brep_draft.h"
#include "brep_fillet.h"
#include "brep_near.h"
#include "brep_sweep.h"
#include "brep_tweak.h"
#include "mini_test.h"
#include "xform.h"
#include <cmath>
#include <stdexcept>

using namespace laika_cpp;
using namespace laika_cpp::mini_test;
using brep_draft::draft;

namespace {

const double pi = 3.14159265358979323846;
const Vector Z(0, 0, 1);

/// A valid solid of this volume and area, each to a relative 1e-8.
bool measures(const BRep& b, double volume, double area) {
    return brep_check::check(b).valid() && b.is_solid() && std::abs(b.volume_exact(1e-9) - volume) <= 1e-8 * volume && std::abs(brep_area::area(b) - area) <= 1e-8 * area;
}

int count(const BRep& b, Surface::Kind kind) {
    int n = 0;
    for (const BRepFace& f : b.m_faces)
        n += b.m_surfaces[f.surface_index].kind() == kind;
    return n;
}

template <class F>
bool throws(F f) {
    try {
        f();
    } catch (const std::runtime_error&) {
        return true;
    }
    return false;
}

BRep box(double x, double y, double z) {
    return BRep::create_box(x, y, z).transformed(Xform::translation(x / 2, y / 2, z / 2));
}

/// The faces that are not level: cylinders, and planes whose normal has no part along z.
std::vector<int> upright(const BRep& b) {
    std::vector<int> found;
    for (int f = 0; f < b.face_count(); ++f) {
        const Surface& s = b.m_surfaces[b.m_faces[f].surface_index];
        if (s.kind() == Surface::Kind::Cylinder || (s.kind() == Surface::Kind::Plane && std::abs(s.z()[2]) < 0.5))
            found.push_back(f);
    }
    return found;
}

}

MINI_TEST("BRep Draft", "Sides Of A Box") {
    const BRep b = box(20, 12, 10);
    const double t = std::tan(5 * pi / 180), slant = 10 / std::cos(5 * pi / 180);
    // About the floor: the section at height z is inset z t on every side.
    const BRep inward = draft(b, upright(b), Z, Point(0, 0, 0), 5 * pi / 180);
    MINI_CHECK(measures(inward, 2400 - 3200 * t + 4000 * t * t / 3, 240 + (20 - 20 * t) * (12 - 20 * t) + (64 - 40 * t) * slant) && inward.face_count() == 6 && count(inward, Surface::Kind::Plane) == 6);
    MINI_CHECK(measures(draft(b, upright(b), Z, Point(0, 0, 0), -5 * pi / 180), 2400 + 3200 * t + 4000 * t * t / 3, 240 + (20 + 20 * t) * (12 + 20 * t) + (64 + 40 * t) * slant));
    // About the middle: out below it, in above.
    MINI_CHECK(measures(draft(b, upright(b), Z, Point(3, 3, 5), 5 * pi / 180), 2400 + 1000 * t * t / 3, (20 + 10 * t) * (12 + 10 * t) + (20 - 10 * t) * (12 - 10 * t) + 64 * slant));
    // One side alone: the three faces beside it are trimmed to it.
    int side = -1;
    for (int f : upright(b))
        if (std::abs(b.m_surfaces[b.m_faces[f].surface_index].z()[0]) > 0.5 && b.m_surfaces[b.m_faces[f].surface_index].origin()[0] > 19)
            side = f;
    const double u = std::tan(10 * pi / 180);
    MINI_CHECK(measures(draft(b, {side}, Z, Point(0, 0, 0), 10 * pi / 180), 12 * (200 - 50 * u), 240 + 12 * (20 - 10 * u) + 120 / std::cos(10 * pi / 180) + 120 + 2 * (200 - 50 * u)));
    // The long sides meet under the top in a 5-face hip roof; an impossible neutral plane above the box still throws.
    const BRep bar = box(30, 10, 10);
    const BRep hip = draft(bar, upright(bar), Z, Point(0, 0, 0), pi / 6);
    MINI_CHECK(measures(hip, 2000.0 / std::sqrt(3.0), 900.0) && hip.face_count() == 5);
    MINI_CHECK(throws([&] { draft(bar, upright(bar), Z, Point(0, 0, -20), pi / 3); }));
    MINI_CHECK(throws([&] { draft(b, {0, 1, 2, 3, 4, 5}, Z, Point(0, 0, 0), 0.1); }));
}

MINI_TEST("BRep Draft", "Closing L And T Blocks") {
    const auto xy_prism = [](const std::vector<std::pair<double, double>>& pts, double h) {
        std::vector<Point> q;
        for (const auto& [x, y] : pts)
            q.push_back(Point(x, y, 0.0));
        return brep_sweep::extrude(brep_sweep::face(brep_sweep::polygon(q)), Vector(0, 0, h));
    };
    const BRep l_blk = xy_prism({{0, 0}, {20, 0}, {20, 5}, {5, 5}, {5, 15}, {0, 15}}, 8.0);
    MINI_CHECK(measures(draft(l_blk, upright(l_blk), Z, Point(0, 0, 0), pi / 6), 2125.0 * std::sqrt(3.0) / 12.0, 450.0));

    const BRep t_blk = xy_prism({{0, 0}, {20, 0}, {20, 4}, {13, 4}, {13, 16}, {7, 16}, {7, 4}, {0, 4}}, 8.0);
    MINI_CHECK(measures(draft(t_blk, upright(t_blk), Z, Point(0, 0, 0), pi / 4), 182.0, 152.0 * (1.0 + std::sqrt(2.0))));
}

MINI_TEST("BRep Draft", "Cylinders And Rounds") {
    const double t = std::tan(4 * pi / 180);
    const BRep post = BRep::create_cylinder(5, 10);
    const double r = 5 - 10 * t;
    const BRep cone = draft(post, upright(post), Z, Point(0, 0, 0), 4 * pi / 180);
    MINI_CHECK(measures(cone, pi * 10 * (25 + 5 * r + r * r) / 3, pi * (25 + r * r) + pi * (5 + r) * std::hypot(10, 5 - r)) && count(cone, Surface::Kind::Cone) == 1 && cone.face_count() == 3);
    // A bore widens toward the pull: its wall leans away from the material.
    const BRep bored = BRep::create_block_with_hole(10, 10, 4, 2);
    const double w = 2 + 4 * t;
    int wall = -1;
    for (int f : upright(bored))
        if (bored.m_surfaces[bored.m_faces[f].surface_index].kind() == Surface::Kind::Cylinder)
            wall = f;
    const BRep tapered = draft(bored, {wall}, Z, Point(0, 0, -2), 4 * pi / 180);
    MINI_CHECK(measures(tapered, 400 - pi * 4 * (4 + 2 * w + w * w) / 3, 2 * 100 + 160 - pi * (4 + w * w) + pi * (2 + w) * std::hypot(4, w - 2)));
    // A box with rounded upright edges: planes and quarter cones that stay tangent, the section at height z the rectangle 22 by 12 grown by 4 - z t.
    const double k = 4 * (1 - std::sqrt(0.5));
    const auto arc = [](double ax, double ay, double mx, double my, double bx, double by) { return brep_sweep::arc(Point(ax, ay, 0), Point(mx, my, 0), Point(bx, by, 0)); };
    const auto line = [](double ax, double ay, double bx, double by) { return Curve::line(Point(ax, ay, 0), Point(bx, by, 0)); };
    const BRep rounded = brep_sweep::extrude(brep_sweep::face({line(4, 0, 26, 0), arc(26, 0, 30 - k, k, 30, 4), line(30, 4, 30, 16), arc(30, 16, 30 - k, 20 - k, 26, 20), line(26, 20, 4, 20), arc(4, 20, k, 20 - k, 0, 16), line(0, 16, 0, 4),
                                                              arc(0, 4, k, k, 4, 0)}),
                                           Vector(0, 0, 10));
    const double a = 5 * pi / 180, s = std::tan(a), top = 4 - 10 * s;
    const auto section = [](double rho) { return 264 + 68 * rho + pi * rho * rho; };
    const BRep leaning = draft(rounded, upright(rounded), Z, Point(0, 0, 0), a);
    MINI_CHECK(measures(leaning, 2640 + 68 * (40 - 50 * s) + pi * (64 - top * top * top) / (3 * s), section(4) + section(top) + (68 + pi * (4 + top)) * 10 / std::cos(a)) && count(leaning, Surface::Kind::Cone) == 4 && leaning.face_count() == 10);
    const BRep ball = BRep::create_sphere(3);
    MINI_CHECK(throws([&] { draft(ball, {0}, Z, Point(0, 0, 0), 0.1); }));
}

MINI_TEST("BRep Tweak", "Faces Moved") {
    const BRep b = box(10, 10, 10);
    int top = -1;
    for (int f = 0; f < b.face_count(); ++f)
        if (b.m_surfaces[b.m_faces[f].surface_index].origin()[2] > 9)
            top = f;
    MINI_CHECK(measures(brep_tweak::move(b, {{top, 2}}), 1200, 2 * 100 + 4 * 120));
    MINI_CHECK(measures(brep_tweak::move(b, {{top, -3}}), 700, 2 * 100 + 4 * 70));
    const BRep post = BRep::create_cylinder(5, 10);
    MINI_CHECK(measures(brep_tweak::move(post, {{upright(post)[0], 1}}), 360 * pi, 72 * pi + 120 * pi));
    // A bore's wall moved into the material: the hole widened.
    const BRep bored = BRep::create_block_with_hole(10, 10, 4, 2);
    int wall = -1;
    for (int f = 0; f < bored.face_count(); ++f)
        if (bored.m_surfaces[bored.m_faces[f].surface_index].kind() == Surface::Kind::Cylinder)
            wall = f;
    MINI_CHECK(measures(brep_tweak::move(bored, {{wall, -1}}), 400 - 36 * pi, 200 - 18 * pi + 160 + 24 * pi));
    MINI_CHECK(throws([&] { brep_tweak::move(b, {{top, -11}}); }));
}

MINI_TEST("BRep Tweak", "Faces Transformed And Merged") {
    // Two holes widened until their walls merge into one opening.
    BRep plate = box(40, 30, 8);
    const auto cyl_at = [](double r, double x, double y, double z0, double z1) {
        return BRep::create_cylinder(r, z1 - z0).transformed(Xform::translation(x, y, z0));
    };
    plate = bop::apply(plate, cyl_at(3, 15, 15, -1, 9), bop::Operation::Difference);
    plate = bop::apply(plate, cyl_at(3, 25, 15, -1, 9), bop::Operation::Difference);
    std::map<int, double> widen;
    for (int f = 0; f < plate.face_count(); ++f) {
        const Surface& s = plate.m_surfaces[plate.m_faces[f].surface_index];
        const Surface rec = s.kind() == Surface::Kind::Nurbs ? Surface::recognized(s.nurbs(), 1e-8) : s;
        if (rec.kind() == Surface::Kind::Cylinder)
            widen[f] = -3.0;
    }
    const BRep merged = brep_tweak::move(plate, widen);
    const BRep expected_merged = bop::apply(bop::apply(box(40, 30, 8), cyl_at(6, 15, 15, -1, 9), bop::Operation::Difference), cyl_at(6, 25, 15, -1, 9), bop::Operation::Difference);
    MINI_CHECK(measures(merged, expected_merged.volume_exact(1e-9), brep_area::area(expected_merged)));

    // Block top and its back round carried up rigidly by 6 without stretching the round.
    const BRep blk = box(40, 30, 10);
    int back_top_e = -1;
    for (int e = 0; e < blk.edge_count(); ++e) {
        const Curve c = blk.edge_curve(e);
        const Point m = c.point_at(0.5 * (c.domain().first + c.domain().second));
        if (std::abs(m[1] - 30.0) < 1e-6 && std::abs(m[2] - 10.0) < 1e-6)
            back_top_e = e;
    }
    const BRep rounded = brep_fillet::fillet(blk, {{back_top_e, 3.0}});
    std::vector<int> carried;
    for (int f = 0; f < rounded.face_count(); ++f) {
        Point p;
        Vector n;
        if (brep_near::face_interior_sample(rounded, f, p, n) && (std::abs(p[2] - 10.0) < 1e-5 || (p[1] > 27.0 && p[2] > 7.0)))
            carried.push_back(f);
    }
    const BRep raised = brep_tweak::transform(rounded, carried, Xform::translation(0, 0, 6));
    MINI_CHECK(measures(raised, 40 * 30 * 16 - (1 - pi / 4) * 9 * 40, 2 * (40 * 30 + 40 * 16 + 30 * 16) - 2 * 3 * 40 + (pi / 2) * 3 * 40 - 2 * (1 - pi / 4) * 9));
}

MINI_TEST("BRep Tweak", "Faces Deleted") {
    // Inner-loop hole deletion on a drilled block.
    const BRep drilled = bop::apply(box(20, 10, 10), BRep::create_cylinder(3, 12).transformed(Xform::translation(10, 5, -1)), bop::Operation::Difference);
    std::vector<int> hole_wall;
    for (int f = 0; f < drilled.face_count(); ++f) {
        const Surface& s = drilled.m_surfaces[drilled.m_faces[f].surface_index];
        const Surface rec = s.kind() == Surface::Kind::Nurbs ? Surface::recognized(s.nurbs(), 1e-8) : s;
        if (rec.kind() == Surface::Kind::Cylinder)
            hole_wall.push_back(f);
    }
    MINI_CHECK(measures(brep_tweak::delete_faces(drilled, hole_wall), 2000, 1000));

    // Edge round deleted from a box, restoring the sharp box.
    const BRep blk = box(20, 10, 10);
    int top_right_e = -1;
    for (int e = 0; e < blk.edge_count(); ++e) {
        const Curve c = blk.edge_curve(e);
        const Point m = c.point_at(0.5 * (c.domain().first + c.domain().second));
        if (std::abs(m[0] - 20.0) < 1e-6 && std::abs(m[2] - 10.0) < 1e-6)
            top_right_e = e;
    }
    const BRep rounded = brep_fillet::fillet(blk, {{top_right_e, 2.0}});
    std::vector<int> round_faces;
    for (int f = 0; f < rounded.face_count(); ++f) {
        Point p;
        Vector n;
        if (brep_near::face_interior_sample(rounded, f, p, n) && p[0] > 18.0 + 1e-4 && p[2] > 8.0 + 1e-4 && p[0] < 20.0 - 1e-4 && p[2] < 10.0 - 1e-4)
            round_faces.push_back(f);
    }
    MINI_CHECK(measures(brep_tweak::delete_faces(rounded, round_faces), 2000, 1000));

    // Flat deleted on a cut sphere, restoring the full sphere.
    const BRep sph = BRep::create_sphere(5);
    const BRep flat_sph = bop::apply(sph, BRep::create_box(12, 12, 3).transformed(Xform::translation(0, 0, 4.5)), bop::Operation::Difference);
    std::vector<int> flat_face;
    for (int f = 0; f < flat_sph.face_count(); ++f) {
        const Surface& s = flat_sph.m_surfaces[flat_sph.m_faces[f].surface_index];
        const Surface rec = s.kind() == Surface::Kind::Nurbs ? Surface::recognized(s.nurbs(), 1e-8) : s;
        if (rec.kind() == Surface::Kind::Plane)
            flat_face.push_back(f);
    }
    MINI_CHECK(measures(brep_tweak::delete_faces(flat_sph, flat_face), 500.0 * pi / 3.0, 100.0 * pi));

    // Deleting a single face of a sharp box leaves an unclosed gap and must throw.
    MINI_CHECK(throws([&] { brep_tweak::delete_faces(blk, {0}); }));
}
