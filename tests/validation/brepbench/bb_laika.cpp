// brep-bench runner for laika_cpp (SPEC.md 1.19, "A runner"): one program holding every case
// implementation, built against an existing laika_cpp build by build.sh (nothing rebuilt).
//
//   bb_laika --version
//   bb_laika CASE OUT.stl [OUT.step]
//
// With OUT.step the solid is written by file_step::write_file_step_brep and the reply is
// {"status": "ok", "seconds": t}; without it (the harness's untimed fallback) the runner gives
// volume_exact, the tessellated area and the triangles in OUT.stl. A case laika_cpp cannot build
// is refused with the reason; booleans go through bop::apply, and the kernel declining is refused too:
// an empty result, offset/hollow/thicken throwing, or bop::Report::failure set (bop does not trust its
// own result; BB_AS_IS=1 writes such a result anyway, the first runner's grading). Other exceptions crash.
#include "bop.h"
#include "brep.h"
#include "brep_chamfer.h"
#include "brep_draft.h"
#include "brep_edge_frame.h"
#include "brep_fillet.h"
#include "brep_classify.h"
#include "brep_near.h"
#include "brep_sew.h"
#include "brep_sweep.h"
#include "brep_sweep_char.h"
#include "brep_thicken.h"
#include "brep_tweak.h"
#include "file_step.h"
#include "nurbscurve.h"
#include "nurbssurface.h"
#include "polyline.h"
#include "xform.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

using namespace laika_cpp;

static const double PI = 3.14159265358979323846;
static std::string g_failure;  // the last bop::Report::failure seen: the result is not to be trusted
static std::string g_declined; // why offset, hollow or thicken declined

// ─────────────────────────────── placement ───────────────────────────────

struct V3 {
    double x, y, z;
};

static V3 unit(V3 d) {
    double l = std::sqrt(d.x * d.x + d.y * d.y + d.z * d.z);
    return {d.x / l, d.y / l, d.z / l};
}

// The rotation taking +z to the direction d.
static Xform z_to(V3 d) {
    d = unit(d);
    if (d.z > 1.0 - 1e-15) return Xform::identity();
    if (d.z < -1.0 + 1e-15) return Xform::rotation_x(PI);
    return Xform::rotation(Vector(-d.y, d.x, 0.0), std::atan2(std::hypot(d.x, d.y), d.z)); // not acos: a direction a millionth off z
}

static BRep moved(BRep b, const Xform& x) {
    b.transform(x);
    return b;
}

static BRep scaled(BRep b, double x, double y, double z) {
    b.transform(Xform::scale_xyz(x, y, z));
    return b;
}

static BRep at(BRep b, V3 p) {
    b.transform(Xform::translation(p.x, p.y, p.z));
    return b;
}

// ─────────────────────────────── primitives ───────────────────────────────

static BRep box(double x0, double y0, double z0, double x1, double y1, double z1) {
    return at(BRep::create_box(x1 - x0, y1 - y0, z1 - z0), {(x0 + x1) / 2, (y0 + y1) / 2, (z0 + z1) / 2});
}

// Cylinder of radius r from p along d (d's length is the height).
static BRep cyl(double r, V3 p, V3 d) {
    double h = std::sqrt(d.x * d.x + d.y * d.y + d.z * d.z);
    return at(moved(BRep::create_cylinder(r, h), z_to(d)), p);
}

static BRep cylz(double r, double x, double y, double z0, double z1) { return cyl(r, {x, y, z0}, {0, 0, z1 - z0}); }

// Frustum (a cone where r1 == 0) with its base of radius r0 at p, its top of radius r1 at p + d.
static BRep frustum(double r0, double r1, V3 p, V3 d) {
    double h = std::sqrt(d.x * d.x + d.y * d.y + d.z * d.z);
    BRep b = r1 == 0.0 ? BRep::create_cone(r0, h) : BRep::create_frustum(r0, r1, h);
    return at(moved(b, z_to(d)), p);
}

// Ball of radius r about c, its poles on the line through c along pole (z by default).
static BRep ball(double r, V3 c, V3 pole = {0, 0, 1}) { return at(moved(BRep::create_sphere(r), z_to(pole)), c); }

static BRep torus(double R, double r, V3 c = {0, 0, 0}, V3 axis = {0, 0, 1}) {
    return at(moved(BRep::create_torus(R, r), z_to(axis)), c);
}

// Prism over a polygon in the xy plane from z0 to z1 (BRep::from_polylines closes the faces into a solid).
static BRep prism(const std::vector<std::array<double, 2>>& pts, double z0, double z1) {
    size_t n = pts.size();
    std::vector<Polyline> faces;
    std::vector<Point> bottom, top;
    for (size_t i = 0; i < n; ++i) bottom.push_back(Point(pts[n - 1 - i][0], pts[n - 1 - i][1], z0));
    bottom.push_back(bottom.front());
    for (size_t i = 0; i < n; ++i) top.push_back(Point(pts[i][0], pts[i][1], z1));
    top.push_back(top.front());
    faces.push_back(Polyline(bottom));
    faces.push_back(Polyline(top));
    for (size_t i = 0; i < n; ++i) {
        const auto& a = pts[i];
        const auto& b = pts[(i + 1) % n];
        faces.push_back(Polyline(std::vector<Point>{Point(a[0], a[1], z0), Point(b[0], b[1], z0), Point(b[0], b[1], z1),
                                                    Point(a[0], a[1], z1), Point(a[0], a[1], z0)}));
    }
    return BRep::from_polylines(faces);
}

// A box of side L whose face through p is square to n, lying on the side n points to: a half-space.
static BRep halfspace(V3 p, V3 n, double L) {
    n = unit(n);
    return at(moved(BRep::create_box(L, L, L), z_to(n)), {p.x + n.x * L / 2, p.y + n.y * L / 2, p.z + n.z * L / 2});
}

// ─────────────────────────────── booleans ───────────────────────────────

static BRep op(const BRep& a, const BRep& b, bop::Operation o) {
    bop::Report report;
    BRep r = bop::apply(a, b, o, 0.0, &report);
    if (!report.failure.empty()) g_failure = report.failure;
    return r;
}
static BRep U(const BRep& a, const BRep& b) { return op(a, b, bop::Operation::Union); }
static BRep I(const BRep& a, const BRep& b) { return op(a, b, bop::Operation::Intersection); }
static BRep D(const BRep& a, const BRep& b) { return op(a, b, bop::Operation::Difference); }

#include "benchy_case.h"

// ─────────────────────────────── cases ───────────────────────────────

static std::map<std::string, std::function<BRep()>> CASES;
static std::map<std::string, std::string> WORKAROUND; // case -> what the kernel lacks (workarounds.toml)
static std::map<std::string, std::string> REFUSE;     // case -> why the kernel cannot build it

static void cases_boolean() {
    CASES["boolean/box-minus-through-cylinder"] = [] { return D(box(0, 0, 0, 10, 10, 10), cylz(3, 5, 5, -1, 11)); };
    CASES["boolean/boxes-common"] = [] { return I(box(0, 0, 0, 10, 10, 10), box(5, 5, 0, 15, 15, 10)); };
    CASES["boolean/boxes-cut"] = [] { return D(box(0, 0, 0, 10, 10, 10), box(5, 5, 0, 15, 15, 10)); };
    CASES["boolean/boxes-union"] = [] { return U(box(0, 0, 0, 10, 10, 10), box(5, 5, 0, 15, 15, 10)); };
    CASES["boolean/boxes-sharing-a-face"] = [] { return U(box(0, 0, 0, 10, 10, 10), box(10, 0, 0, 20, 10, 10)); };
    CASES["boolean/boxes-sharing-part-of-a-face"] = [] { return U(box(0, 0, 0, 10, 10, 10), box(5, 0, 10, 15, 10, 20)); };
    auto chain = [] { return U(U(ball(5, {0, 0, 0}), ball(4, {7, 0, 0})), ball(3, {10, 4, 0})); };
    CASES["boolean/chain-of-three-balls"] = chain;
    CASES["boolean/chain-of-three-balls-halved"] = [chain] { return I(chain(), halfspace({0, 0, 0}, {0, 0, 1}, 40)); };
    CASES["boolean/countersink-undercutting-a-counterbore"] = [] {
        BRep s = D(cylz(100, 0, 0, -20, 20), cylz(60, 0, 0, 0, 21));
        s = D(s, cylz(3.5, 59.9, 0, -15, 0));
        return D(s, frustum(4, 0, {59.9, 0, 0}, {0, 0, -4}));
    };
    CASES["boolean/cross-drilled-cube"] = [] {
        BRep s = box(0, 0, 0, 30, 30, 30);
        for (double c : {7.5, 15.0, 22.5}) s = D(s, cyl(2.5, {-1, c, 15}, {32, 0, 0}));
        for (double c : {7.5, 15.0, 22.5}) s = D(s, cyl(2.5, {c, -1, 15}, {0, 32, 0}));
        for (double x : {7.5, 15.0, 22.5})
            for (double y : {7.5, 15.0, 22.5}) s = D(s, cylz(2.5, x, y, -1, 31));
        return s;
    };
    CASES["boolean/drilled-plate"] = [] {
        BRep s = box(0, 0, 0, 100, 20, 10);
        for (int i = 1; i <= 9; ++i) s = D(s, cylz(2, 10.0 * i, 10, -1, 11));
        return s;
    };
    REFUSE["boolean/elbow-tighter-than-its-tube"] =
        "laika_cpp has no revolve or sweep of a disk; the turn crosses its axis, so no torus primitive bounds it";
    CASES["boolean/golf-ball"] = [] {
        double f = (1.0 + std::sqrt(5.0)) / 2.0;
        std::vector<V3> v;
        for (double s1 : {-1.0, 1.0})
            for (double s2 : {-1.0, 1.0}) {
                v.push_back({0, s1, s2 * f});
                v.push_back({s1, s2 * f, 0});
                v.push_back({s2 * f, 0, s1});
            }
        auto dist2 = [](V3 a, V3 b) { return (a.x - b.x) * (a.x - b.x) + (a.y - b.y) * (a.y - b.y) + (a.z - b.z) * (a.z - b.z); };
        std::vector<V3> dirs = v;
        for (size_t i = 0; i < 12; ++i)
            for (size_t j = i + 1; j < 12; ++j)
                if (std::abs(dist2(v[i], v[j]) - 4.0) < 1e-9) dirs.push_back({v[i].x + v[j].x, v[i].y + v[j].y, v[i].z + v[j].z});
        for (size_t i = 0; i < 12; ++i)
            for (size_t j = i + 1; j < 12; ++j)
                for (size_t k = j + 1; k < 12; ++k)
                    if (std::abs(dist2(v[i], v[j]) - 4.0) < 1e-9 && std::abs(dist2(v[i], v[k]) - 4.0) < 1e-9 &&
                        std::abs(dist2(v[j], v[k]) - 4.0) < 1e-9)
                        dirs.push_back({v[i].x + v[j].x + v[k].x, v[i].y + v[j].y + v[k].y, v[i].z + v[j].z + v[k].z});
        if (dirs.size() != 62) throw std::runtime_error("icosahedron directions: " + std::to_string(dirs.size()));
        BRep s = ball(10, {0, 0, 0});
        for (V3 d : dirs) {
            d = unit(d);
            s = D(s, ball(1.2, {10.6 * d.x, 10.6 * d.y, 10.6 * d.z}));
        }
        return s;
    };
    CASES["boolean/half-cylinder-boss-tangent"] = [] { return U(box(0, 0, 0, 10, 10, 10), cylz(5, 10, 5, 0, 10)); };
    CASES["boolean/half-torus"] = [] { return D(torus(10, 2), box(-20, -20, -5, 0, 20, 5)); };
    CASES["boolean/hemisphere"] = [] { return D(ball(5, {0, 0, 0}), box(-10, -10, -10, 10, 10, 0)); };
    CASES["boolean/indexed-pattern"] = [] {
        BRep s = cylz(20, 0, 0, -5, 0);
        for (int i = 0; i < 6; ++i) {
            double t = i * PI / 3.0;
            s = D(s, cylz(2, 12 * std::cos(t), 12 * std::sin(t), -6, 1));
        }
        return s;
    };
    CASES["boolean/linked-tori"] = [] { return U(torus(3, 0.5), torus(3, 0.5, {3, 0, 0}, {0, 1, 0})); };
    CASES["boolean/napkin-ring"] = [] { return D(ball(5, {0, 0, 0}), cylz(3, 0, 0, -6, 6)); };
    CASES["boolean/nested-shells"] = [] {
        BRep a = D(ball(10, {0, 0, 0}), ball(8, {1, 0, 0}));
        BRep b = D(ball(6, {1, 1, 0}), ball(4, {1, 1, 1}));
        return U(U(a, b), ball(2, {1, 1.5, 1.5}));
    };
    CASES["boolean/offset-hole-sphere"] = [] { return D(ball(20, {0, 0, 0}), cyl(6, {5, -21, 0}, {0, 42, 0})); };
    CASES["boolean/reuleaux-tetrahedron"] = [] {
        BRep s = I(ball(10, {0, 0, 0}), ball(10, {10, 0, 0}));
        s = I(s, ball(10, {5, 5 * std::sqrt(3.0), 0}));
        return I(s, ball(10, {5, 5 * std::sqrt(3.0) / 3, 10 * std::sqrt(2.0 / 3.0)}));
    };
    CASES["boolean/ring-of-balls"] = [] {
        BRep s = ball(3, {10, 0, 0});
        for (int i = 1; i < 12; ++i) {
            double t = i * PI / 6.0;
            s = U(s, ball(3, {10 * std::cos(t), 10 * std::sin(t), 0}));
        }
        return s;
    };
    CASES["boolean/sphere-lens"] = [] { return I(ball(5, {0, 0, 0}), ball(5, {6, 0, 0})); };
    CASES["boolean/sphere-pocket"] = [] { return D(box(-10, -10, -10, 10, 10, 0), ball(5, {0, 0, 0})); };
    CASES["boolean/spheres-union"] = [] { return U(ball(5, {0, 0, 0}), ball(5, {6, 0, 0})); };
    CASES["boolean/steinmetz-common"] = [] { return I(cyl(5, {-15, 0, 0}, {30, 0, 0}), cyl(5, {0, -15, 0}, {0, 30, 0})); };
    CASES["boolean/steinmetz-union"] = [] { return U(cyl(5, {-15, 0, 0}, {30, 0, 0}), cyl(5, {0, -15, 0}, {0, 30, 0})); };
    CASES["boolean/stepped-shaft"] = [] { return U(cylz(5, 0, 0, 0, 10), cylz(3, 0, 0, 10, 20)); };
    CASES["boolean/tori-common"] = [] { return I(torus(5, 2, {0, 0, -1}), torus(5, 2, {0, 0, 1})); };
    CASES["boolean/tube"] = [] { return D(cylz(5, 0, 0, 0, 10), cylz(3, 0, 0, -1, 11)); };
    CASES["boolean/tube-flush-ends"] = [] { return D(cylz(5, 0, 0, 0, 10), cylz(3, 0, 0, 0, 10)); };
    CASES["boolean/unequal-lens-aslant"] = [] { return I(ball(5.511, {0, 0, 0}), ball(3.317, {4.231, 3.467, 2.653})); };
}

static void cases_primitives() {
    CASES["primitives/box"] = [] { return box(0, 0, 0, 10, 20, 30); };
    CASES["primitives/cone-frustum"] = [] { return BRep::create_frustum(5, 2, 6); };
    CASES["primitives/cylinder"] = [] { return BRep::create_cylinder(5, 10); };
    CASES["primitives/extruded-l"] = [] { return prism({{0, 0}, {20, 0}, {20, 5}, {5, 5}, {5, 15}, {0, 15}}, 0, 8); };
    CASES["primitives/sphere"] = [] { return BRep::create_sphere(5); };
    CASES["primitives/torus"] = [] { return BRep::create_torus(10, 2); };
    CASES["geometry/horn-torus"] = [] { return BRep::create_torus(5, 5); };
    CASES["geometry/torus-nearly-horn"] = [] { return BRep::create_torus(5, 4.99); };
}

static void cases_tangent() {
    CASES["tangent/ball-in-band"] = [] { return U(ball(5, {0, 0, 0}), cylz(5, 0, 0, -3, 3)); };
    CASES["tangent/bore-a-micron-from-the-wall"] = [] { return D(cylz(5, 0, 0, 0, 10), cylz(4, 0.999999, 0, -1, 11)); };
    CASES["tangent/coaxial-overlap"] = [] {
        return U(cylz(5, 0, 0, 0, 10), moved(cylz(5, 0, 0, 6, 16), Xform::rotation_z(PI / 2)));
    };
    CASES["tangent/cone-hollowed-to-a-thousandth-wall"] = [] {
        return D(BRep::create_cone(5, 10), BRep::create_cone(4.999, 10));
    };
    CASES["tangent/cone-tip-on-face"] = [] { return U(box(-10, -10, 0, 10, 10, 10), frustum(5, 0, {0, 0, 15}, {0, 0, -15})); };
    CASES["tangent/cube-turned-a-hair"] = [] {
        return U(box(-5, -5, 0, 5, 5, 10), moved(box(-5, -5, 0, 5, 5, 10), Xform::rotation_z(0.001, true)));
    };
    CASES["tangent/cylinder-bored-to-a-thousandth-wall"] = [] { return D(cylz(5, 0, 0, 0, 10), cylz(4.999, 0, 0, 0, 10)); };
    CASES["tangent/cylinder-bored-to-a-ten-thousandth-wall"] = [] { return D(cylz(5, 0, 0, 0, 10), cylz(4.9999, 0, 0, 0, 10)); };
    CASES["tangent/cylinder-bored-to-a-thirty-thousandth-wall"] = [] {
        return D(cylz(5, 0, 0, 0, 10), cylz(4.99997, 0, 0, 0, 10));
    };
    CASES["tangent/cylinder-inscribed-through-a-cube"] = [] { return U(box(-5, -5, -5, 5, 5, 5), cyl(5, {-10, 0, 0}, {20, 0, 0})); };
    CASES["tangent/grazing-cylinders"] = [] { return I(cyl(5, {-15, 0, 0}, {30, 0, 0}), cyl(5, {0, -15, 9.99}, {0, 30, 0})); };
    CASES["tangent/hairline-slot"] = [] { return D(box(0, 0, 0, 10, 10, 10), box(5, -1, 5, 5.000001, 11, 11)); };
    CASES["tangent/half-balls-overlapping"] = [] {
        return U(I(ball(5, {0, 0, 0}), box(-6, -6, 0, 6, 6, 6)), I(ball(5, {0, 0, 0}, {1, 0, 0}), box(0, -6, -6, 6, 6, 6))); // poles as the case puts them
    };
    CASES["tangent/half-tori-overlapping"] = [] {
        return U(I(torus(10, 3), box(-14, -14, 0, 14, 14, 4)), I(torus(10, 3), box(0, -14, -4, 14, 14, 4)));
    };
    CASES["tangent/ice-cream-cone"] = [] { return U(ball(15, {0, 0, 0}), frustum(12, 0, {0, 0, -9}, {0, 0, -16})); };
    CASES["tangent/inscribed-ball-common"] = [] { return I(box(0, 0, 0, 10, 10, 10), ball(5, {5, 5, 5})); };
    CASES["tangent/inscribed-ball-union"] = [] { return U(box(0, 0, 0, 10, 10, 10), ball(5, {5, 5, 5})); };
    CASES["tangent/knife-edge-dish"] = [] { return D(cylz(5, 0, 0, 0, 10), ball(5, {0, 0, 10})); };
    CASES["tangent/midsphere-common"] = [] { return I(box(-5, -5, -5, 5, 5, 5), ball(5 * std::sqrt(2.0), {0, 0, 0})); };
    CASES["tangent/pole-cap-a-ten-thousandth-high"] = [] { return I(ball(5, {0, 0, 0}), box(-6, -6, 4.9999, 6, 6, 6)); };
    CASES["tangent/small-box-widened-a-hundredth-cut"] = [] {
        double a = 0.001515 / 2, b = 0.0015 / 2;
        return D(box(-a, -a, 0, a, a, 0.0015), box(-b, -b, 0, b, b, 0.0015));
    };
    CASES["tangent/small-cone-widened-a-hundredth-cut"] = [] {
        return D(BRep::create_cone(0.0007575, 0.0015), BRep::create_cone(0.00075, 0.0015));
    };
    double s = 0.0015, h = 0.000015;
    CASES["tangent/small-cube-raised-a-hundredth-common"] = [s, h] { return I(box(0, 0, 0, s, s, s), box(0, 0, h, s, s, s + h)); };
    CASES["tangent/small-cube-raised-a-hundredth-cut"] = [s, h] { return D(box(0, 0, 0, s, s, s), box(0, 0, h, s, s, s + h)); };
    CASES["tangent/small-cube-raised-a-hundredth-united"] = [s, h] { return U(box(0, 0, 0, s, s, s), box(0, 0, h, s, s, s + h)); };
    CASES["tangent/small-cube-turned-about-its-edge-common"] = [] {
        return I(box(0, 0, 0, 0.001, 0.001, 0.001), moved(box(0, 0, 0, 0.001, 0.001, 0.001), Xform::rotation_z(1.2, true)));
    };
    double r = 0.00075;
    CASES["tangent/small-cylinder-raised-a-hundredth-common"] = [r, s, h] { return I(cylz(r, 0, 0, 0, s), cylz(r, 0, 0, h, s + h)); };
    CASES["tangent/small-cylinder-raised-a-hundredth-cut"] = [r, s, h] { return D(cylz(r, 0, 0, 0, s), cylz(r, 0, 0, h, s + h)); };
    CASES["tangent/small-cylinder-raised-a-hundredth-united"] = [r, s, h] { return U(cylz(r, 0, 0, 0, s), cylz(r, 0, 0, h, s + h)); };
    CASES["tangent/small-cylinder-slid-a-fiftieth-common"] = [r, s, h] { return I(cylz(r, 0, 0, 0, s), cylz(r, h, 0, 0, s)); };
    CASES["tangent/small-cylinder-slid-a-fiftieth-cut"] = [r, s, h] { return D(cylz(r, 0, 0, 0, s), cylz(r, h, 0, 0, s)); };
    CASES["tangent/small-cylinder-slid-a-fiftieth-united"] = [r, s, h] { return U(cylz(r, 0, 0, 0, s), cylz(r, h, 0, 0, s)); };
    CASES["tangent/small-cylinder-widened-a-hundredth-cut"] = [r, s] { return D(cylz(0.0007575, 0, 0, 0, s), cylz(r, 0, 0, 0, s)); };
    CASES["tangent/tangent-tee-common"] = [] { return I(cyl(5, {-15, 0, 0}, {30, 0, 0}), cyl(3, {0, -15, 2}, {0, 30, 0})); };
    CASES["tangent/tangent-tee-union"] = [] { return U(cyl(5, {-15, 0, 0}, {30, 0, 0}), cyl(3, {0, -15, 2}, {0, 30, 0})); };
    CASES["tangent/thin-lens"] = [] { return I(ball(5, {0, 0, 0}), ball(5, {9.999999, 0, 0})); };
    CASES["tangent/torus-in-drum"] = [] { return U(torus(10, 3), cylz(13, 0, 0, -1, 1)); };
    CASES["tangent/torus-through-a-square-slab"] = [] { return U(torus(10, 3), box(-13, -13, -1, 13, 13, 1)); };
    auto villarceau = [](double k) { return I(torus(5 * k, 3 * k), halfspace({0, 0, 0}, {3, 0, -4}, 40 * k)); };
    CASES["tangent/villarceau-half-torus"] = [villarceau] { return villarceau(1); };
    CASES["scale/villarceau-half-torus-ten-thousand-times-larger"] = [villarceau] { return villarceau(10000); };
    auto viv = [](double k, bop::Operation o) {
        return op(ball(10 * k, {0, 0, 0}), cylz(5 * k, 5 * k, 0, -12 * k, 12 * k), o);
    };
    CASES["tangent/viviani-common"] = [viv] { return viv(1, bop::Operation::Intersection); };
    CASES["tangent/viviani-cut"] = [viv] { return viv(1, bop::Operation::Difference); };
    CASES["tangent/viviani-union"] = [viv] { return viv(1, bop::Operation::Union); };
    CASES["scale/viviani-common-a-thousand-times-larger"] = [viv] { return viv(1000, bop::Operation::Intersection); };
    CASES["scale/viviani-cut-a-thousand-times-larger"] = [viv] { return viv(1000, bop::Operation::Difference); };
    CASES["scale/viviani-union-a-thousand-times-larger"] = [viv] { return viv(1000, bop::Operation::Union); };
    CASES["tangent/wedge-a-millionth-steep"] = [] { return I(box(-5, -5, -10, 5, 5, 0), halfspace({0, 0, 0}, {0, -1e-6, 1}, 40)); };
}

static void cases_scale_singular_parts() {
    CASES["scale/balls-united-a-million-from-the-origin"] = [] {
        return U(ball(5, {600000, -800000, 0}), ball(4, {600002, -799997, 6}));
    };
    CASES["scale/balls-united-tens-of-metres-across"] = [] { return U(ball(50000, {0, 0, 0}), ball(40000, {20000, 30000, 60000})); };
    CASES["scale/micron-balls-united"] = [] { return U(ball(0.005, {0, 0, 0}), ball(0.004, {0.002, 0.003, 0.006})); };
    CASES["scale/cylinders-crossed-a-million-from-the-origin"] = [] {
        V3 c{600000, -800000, 0}, u{2.0 / 7, 3.0 / 7, 6.0 / 7}, v{3.0 / 7, -6.0 / 7, 2.0 / 7};
        return I(cyl(3, {c.x - 10 * u.x, c.y - 10 * u.y, c.z - 10 * u.z}, {20 * u.x, 20 * u.y, 20 * u.z}),
                 cyl(3, {c.x - 10 * v.x, c.y - 10 * v.y, c.z - 10 * v.z}, {20 * v.x, 20 * v.y, 20 * v.z}));
    };
    CASES["scale/micron-cylinders-crossed"] = [] {
        return I(cyl(0.003, {-0.01, 0, 0}, {0.02, 0, 0}), cyl(0.003, {0, -0.01, 0}, {0, 0.02, 0}));
    };

    CASES["singular/ball-cut-aslant-through-a-pole"] = [] { return D(ball(5, {0, 0, 0}), halfspace({2.5, 0, 2.5}, {1, 0, 1}, 20)); };
    CASES["singular/ball-dimpled-a-hair-from-its-cutters-pole"] = [] {
        double rho = std::sqrt(10.4 * 10.4 - 5.501 * 5.501), t = 120.0 * PI / 180.0;
        return D(ball(10, {0, 0, 0}), ball(0.8, {rho * std::cos(t), rho * std::sin(t), 5.501}));
    };
    CASES["singular/ball-halved-through-its-poles"] = [] { return D(ball(5, {0, 0, 0}), box(-6, -6, -6, 0, 6, 6)); };
    CASES["singular/balls-meeting-through-a-pole"] = [] { return U(ball(5, {0, 0, 0}), ball(5, {4.8, 0, 3.6})); };
    CASES["singular/cone-cut-aslant-through-its-apex"] = [] {
        return D(BRep::create_cone(5, 10), halfspace({0, 0, 10}, {4, 0, 1}, 40));
    };
    CASES["singular/cone-halved-through-its-apex"] = [] { return D(BRep::create_cone(5, 10), box(-6, -6, -1, 0, 6, 11)); };
    CASES["singular/cylinder-hoof"] = [] {
        BRep s = I(cylz(5, 0, 0, -1, 10), halfspace({0, 0, 0}, {0, 0, 1}, 40));
        return I(s, halfspace({0, 0, 0}, {std::tan(PI / 6), 0, -1}, 40));
    };
    CASES["singular/napkin-ring-poles-near-its-rims"] = [] { return D(ball(5, {0, 0, 0}, {3.1, 0, 4}), cylz(3, 0, 0, -6, 6)); };
    CASES["singular/napkin-ring-poles-on-its-rims"] = [] { return D(ball(5, {0, 0, 0}, {3, 0, 4}), cylz(3, 0, 0, -6, 6)); };
    auto sectors = [](double k) {
        // sector: the ball cut by the solid cone of half-angle 45 degrees, apex at the centre, opening along +z
        BRep cone = frustum(12 * k, 0, {0, 0, 12 * k}, {0, 0, -12 * k});
        BRep first = I(ball(10 * k, {0, 0, 0}), cone);
        BRep second = moved(first, Xform::rotation_y(PI / 3));
        return I(first, second);
    };
    CASES["singular/sectors-sharing-an-apex"] = [sectors] { return sectors(1); };
    CASES["singular/sectors-sharing-an-apex-ten-times-larger"] = [sectors] { return sectors(10); };

    CASES["parts/flange"] = [] {
        BRep s = U(cylz(32, 0, 0, 0, 6), cylz(15, 0, 0, 6, 16));
        s = D(s, cylz(8, 0, 0, 0, 16));
        for (int i = 0; i < 6; ++i) {
            double t = i * PI / 3.0;
            s = D(s, cylz(3, 24 * std::cos(t), 24 * std::sin(t), -1, 7));
        }
        return s;
    };
    CASES["parts/pin-lug"] = [] { return D(box(0, -5, 0, 80, 5, 40), cyl(8, {60, -6, 20}, {0, 12, 0})); };
    CASES["parts/pocketed-tray"] = [] {
        BRep s = D(box(-36, 0, -24, 36, 16, 24), box(-33, 0, -21, 33, 13, 21));
        for (auto xz : std::vector<std::array<double, 2>>{{26, 14}, {-26, 14}, {-26, -14}, {26, -14}}) {
            BRep tube = D(cyl(5, {xz[0], 5, xz[1]}, {0, 8, 0}), cyl(2, {xz[0], 5, xz[1]}, {0, 8, 0}));
            s = U(s, tube);
        }
        return s;
    };
    CASES["feature/hole-through-the-upper-arm"] = [] {
        // the C outline in the xz plane, extruded along +y: a prism over (x, z) turned so that its z runs along y
        BRep c = prism({{0, 0}, {40, 0}, {40, 6}, {6, 6}, {6, 24}, {40, 24}, {40, 30}, {0, 30}}, -10, 10);
        c = moved(c, Xform::rotation_x(PI / 2)); // (x, y, z) -> (x, -z, y): the outline's second coordinate becomes z
        return D(c, cylz(4, 28, 0, 20, 31));
    };
}

// ─────────────────────────────── offset, shell, thicken ───────────────────────────────

// BRep::offset, BRep::hollow and brep_thicken::face decline by throwing or by an empty result: refused, with that reason.
template <class F>
static BRep attempt(const std::string& what, const BRep& source, F f) {
    if (source.face_count() == 0) return source;
    try {
        BRep r = f();
        if (r.face_count() == 0) g_declined = what + " returned an empty result";
        return r;
    } catch (const std::exception& e) {
        g_declined = what + " declined: " + e.what();
        return BRep();
    }
}

static double distance_to_triangle(const Point& p, const Point& a, const Point& b, const Point& c) {
    auto sub = [](const Point& u, const Point& v) { return std::array<double, 3>{u[0] - v[0], u[1] - v[1], u[2] - v[2]}; };
    auto dot = [](const std::array<double, 3>& u, const std::array<double, 3>& v) { return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]; };
    auto ab = sub(b, a), ac = sub(c, a), ap = sub(p, a);
    double d00 = dot(ab, ab), d01 = dot(ab, ac), d11 = dot(ac, ac), d20 = dot(ap, ab), d21 = dot(ap, ac);
    double den = d00 * d11 - d01 * d01, v = 0, w = 0;
    if (den > 0) v = (d11 * d20 - d01 * d21) / den, w = (d00 * d21 - d01 * d20) / den;
    if (den <= 0 || v < 0 || w < 0 || v + w > 1) {
        double best = 1e300;
        const Point* e[3][2] = {{&a, &b}, {&b, &c}, {&c, &a}};
        for (auto& s : e) {
            auto d = sub(*s[1], *s[0]), q = sub(p, *s[0]);
            double t = std::min(1.0, std::max(0.0, dot(q, d) / std::max(dot(d, d), 1e-300)));
            std::array<double, 3> r{q[0] - t * d[0], q[1] - t * d[1], q[2] - t * d[2]};
            best = std::min(best, std::sqrt(dot(r, r)));
        }
        return best;
    }
    std::array<double, 3> r{ap[0] - v * ab[0] - w * ac[0], ap[1] - v * ab[1] - w * ac[1], ap[2] - v * ab[2] - w * ac[2]};
    return std::sqrt(dot(r, r));
}

// The face of b through p.
static int face_through(const BRep& b, V3 p) {
    const Point q(p.x, p.y, p.z);
    const brep_classify::Solid cls(b, false);
    int exact = -1;
    double best_d = 1e-4;
    for (int i = 0; i < b.face_count(); ++i) {
        const Surface& s = b.m_surfaces[b.m_faces[i].surface_index];
        const auto [u0, v0] = s.closest_parameters(q);
        const double d = s.point_at(u0, v0).distance(q);
        if (d >= best_d) continue;
        const double p0 = s.period(0), p1 = s.period(1);
        for (int k : (p0 > 0.0 ? std::vector<int>{0, -1, 1} : std::vector<int>{0}))
            for (int j : (p1 > 0.0 ? std::vector<int>{0, -1, 1} : std::vector<int>{0}))
                if (brep_classify::face_uv(cls, i, Point(u0 + k * p0, v0 + j * p1, 0.0), 1e-5) != brep_classify::State::Outside)
                    best_d = d, exact = i;
    }
    if (exact >= 0) return exact;
    int best = -1;
    double nearest = 1e300;
    auto meshes = b.face_meshes();
    for (size_t i = 0; i < meshes.size(); ++i) {
        auto [pts, tris] = meshes[i].to_vertices_and_faces();
        for (const auto& t : tris)
            for (size_t k = 2; k < t.size(); ++k) {
                double d = distance_to_triangle(q, pts[t[0]], pts[t[k - 1]], pts[t[k]]);
                if (d < nearest) nearest = d, best = int(i);
            }
    }
    return best;
}

static BRep grown(const BRep& s, double d, bool sharp = false) {
    return attempt("BRep::offset", s, [&] { return s.offset(d, 1e-7, sharp); });
}

// Shelled to a wall t thick (inward, or outward), open at the faces through the given points; none: a closed cavity,
// the solid less itself shrunk.
static BRep shelled(const BRep& s, const std::vector<V3>& open, double t, bool outward = false, bool sharp = true) {
    if (open.empty()) return D(s, grown(s, -t)); // hollow() without openings gives the inner body alone
    return attempt("BRep::hollow", s, [&] {
        std::vector<int> faces;
        for (V3 p : open) faces.push_back(face_through(s, p));
        return s.hollow(faces, outward ? t : -t, 1e-7, sharp);
    });
}

// The face of the solid s through p, alone, as a sheet (its normal the solid's outward one), thickened by t along it.
static BRep thickened(BRep s, V3 p, double t) {
    return attempt("brep_thicken::sheet", s, [&] {
        int f = face_through(s, p);
        return brep_thicken::sheet(brep_sew::faces(s, {f}), t > 0 ? t : 0.0, t < 0 ? -t : 0.0, true);
    });
}

static BRep thickened_sheet(const BRep& s, const std::vector<V3>& pts, double front, double back = 0.0, bool sharp = true) {
    return attempt("brep_thicken::sheet", s, [&] {
        std::vector<int> faces;
        for (V3 p : pts) faces.push_back(face_through(s, p));
        return brep_thicken::sheet(brep_sew::faces(s, faces), front, back, sharp);
    });
}

static void cases_offset_shell_thicken() {
    using Outline = std::vector<std::array<double, 2>>;
    const Outline L{{0, 0}, {20, 0}, {20, 5}, {5, 5}, {5, 15}, {0, 15}};
    const Outline dumbbell{{0, 0}, {10, 0}, {10, 4}, {14, 4}, {14, 0}, {24, 0}, {24, 10}, {14, 10}, {14, 6}, {10, 6}, {10, 10}, {0, 10}};
    const Outline plus{{3, 0}, {6, 0}, {6, 3}, {9, 3}, {9, 6}, {6, 6}, {6, 9}, {3, 9}, {3, 6}, {0, 6}, {0, 3}, {3, 3}};
    auto ball_tipped_cone = [] {
        double r5 = std::sqrt(5.0);
        return U(frustum(6, 2 / r5, {0, 0, 0}, {0, 0, 12 - 4 / r5}), ball(1, {0, 0, 12 - r5}));
    };
    auto drilled_plate = [] { return D(box(-10, -10, 0, 10, 10, 4), cylz(3, 0, 0, -1, 5)); };
    auto slant_cut = [](double degrees) {
        return I(cylz(3, 0, 0, -10, 20), halfspace({0, 0, 0}, {std::tan(degrees * PI / 180), 0, -1}, 60));
    };

    CASES["offset/ball-tipped-cone-shrunk-past-its-tip"] = [=] { return grown(ball_tipped_cone(), -1.5); };
    CASES["offset/ball-tipped-cone-shrunk-twice-its-tip"] = [=] { return grown(ball_tipped_cone(), -2); };
    CASES["offset/barrel-shrunk"] = [] { return grown(I(ball(5, {0, 0, 0}), box(-6, -6, -3, 6, 6, 3)), -1); };
    CASES["offset/blind-bored-block-grown-past-its-bore"] = [] { return grown(D(box(-10, -10, 0, 10, 10, 10), cylz(3, 0, 0, 2, 11)), 4); };
    CASES["offset/box-grown"] = [] { return grown(box(0, 0, 0, 10, 8, 6), 1); };
    CASES["offset/box-shrunk"] = [] { return grown(box(0, 0, 0, 10, 8, 6), -1); };
    CASES["offset/cone-grown"] = [] { return grown(BRep::create_cone(3, 4), 1); };
    CASES["offset/cylinder-grown"] = [] { return grown(cylz(5, 0, 0, 0, 10), 1); };
    CASES["offset/cylinder-cut-at-thirty-degrees-grown"] = [=] { return grown(slant_cut(30), 1); };
    CASES["offset/slant-cut-cylinder-grown"] = [=] { return grown(slant_cut(45), 1); };
    CASES["offset/slant-cut-cylinder-grown-by-a-half"] = [=] { return grown(slant_cut(45), 0.5); };
    CASES["offset/slant-cut-cylinder-grown-by-one-and-a-half"] = [=] { return grown(slant_cut(45), 1.5); };
    CASES["offset/slant-cut-cylinder-grown-by-two"] = [=] { return grown(slant_cut(45), 2); };
    CASES["offset/slant-cut-cylinder-grown-past-its-ellipse-curvature"] = [=] { return grown(slant_cut(45), 2.5); };
    CASES["offset/slant-cut-cylinder-grown-by-four"] = [=] { return grown(slant_cut(45), 4); };
    CASES["offset/drilled-plate-grown"] = [=] { return grown(drilled_plate(), 1); };
    CASES["offset/drilled-plate-grown-by-its-hole"] = [=] { return grown(drilled_plate(), 3); };
    CASES["offset/drilled-plate-grown-past-its-hole"] = [=] { return grown(drilled_plate(), 4); };
    CASES["offset/wide-hole-plate-grown-by-its-hole"] = [] { return grown(D(box(-30, -30, 0, 30, 30, 4), cylz(20, 0, 0, -1, 5)), 20); };
    CASES["offset/recessed-plate-grown-past-its-recess"] = [] { return grown(D(box(-10, -10, 0, 10, 10, 4), cylz(3, 0, 0, 3, 5)), 4); };
    CASES["offset/dumbbell-split"] = [=] { return grown(prism(dumbbell, 0, 6), -1.5); };
    CASES["offset/flanged-drum-shrunk"] = [] { return grown(U(cylz(8, 0, 0, 0, 6), cylz(11, 0, 0, 2.2, 3.8)), -1); };
    CASES["offset/grooved-drum-grown"] = [] {
        return grown(D(cylz(10, 0, 0, 0, 10), D(cylz(11, 0, 0, 4.2, 5.8), cylz(7, 0, 0, 4.2, 5.8))), 1);
    };
    CASES["offset/l-block-grown"] = [=] { return grown(prism(L, 0, 8), 1); };
    CASES["offset/l-block-shrunk"] = [=] { return grown(prism(L, 0, 8), -1); };
    CASES["offset/plus-shaped-plate-grown"] = [=] { return grown(prism(plus, 0, 2), 1); };
    CASES["offset/plus-shaped-plate-shrunk"] = [=] { return grown(prism(plus, 0, 4), -1); };
    CASES["offset/u-shaped-plate-grown"] = [] {
        return grown(prism({{0, 0}, {9, 0}, {9, 9}, {6, 9}, {6, 3}, {3, 3}, {3, 9}, {0, 9}}, 0, 2), 1);
    };
    CASES["offset/star-prism-grown"] = [] {
        Outline star;
        for (int i = 0; i < 10; ++i) {
            double t = (90 + 36 * i) * PI / 180, r = i % 2 ? 5 : 10;
            star.push_back({r * std::cos(t), r * std::sin(t)});
        }
        return grown(prism(star, 0, 2), 0.5);
    };
    CASES["offset/plate-with-a-square-hole-grown"] = [] { return grown(D(box(0, 0, 0, 10, 10, 2), box(3, 3, -1, 7, 7, 3)), 1); };
    CASES["offset/square-pocketed-block-grown"] = [] { return grown(D(box(0, 0, 0, 20, 20, 6), box(6, 6, 3, 14, 14, 7)), 1); };
    CASES["offset/napkin-ring-grown"] = [] { return grown(D(ball(5, {0, 0, 0}), cylz(3, 0, 0, -10, 10)), 1); };
    CASES["offset/tetrahedron-grown"] = [] {
        const std::array<std::array<double, 3>, 4> c{{{3, 3, 3}, {3, -3, -3}, {-3, 3, -3}, {-3, -3, 3}}};
        std::vector<Polyline> faces;
        for (int skip = 0; skip < 4; ++skip) {
            std::vector<Point> t;
            for (int i = 0; i < 4; ++i)
                if (i != skip) t.push_back(Point(c[i][0], c[i][1], c[i][2]));
            // outward: the fourth corner is the opposite of the three's sum, so the normal must point along that sum
            double n[3] = {(t[1][1] - t[0][1]) * (t[2][2] - t[0][2]) - (t[1][2] - t[0][2]) * (t[2][1] - t[0][1]),
                           (t[1][2] - t[0][2]) * (t[2][0] - t[0][0]) - (t[1][0] - t[0][0]) * (t[2][2] - t[0][2]),
                           (t[1][0] - t[0][0]) * (t[2][1] - t[0][1]) - (t[1][1] - t[0][1]) * (t[2][0] - t[0][0])};
            if (n[0] * c[skip][0] + n[1] * c[skip][1] + n[2] * c[skip][2] > 0) std::swap(t[1], t[2]);
            t.push_back(t.front());
            faces.push_back(Polyline(t));
        }
        return grown(BRep::from_polylines(faces), 1);
    };
    CASES["offset/torus-grown-to-its-hole"] = [] { return grown(torus(4, 2), 2); };
    CASES["offset/torus-grown-past-its-hole"] = [] { return grown(torus(4, 2), 3); };
    CASES["offset/torus-shrunk"] = [] { return grown(torus(10, 3), -1.5); };
    CASES["offset/l-block-grown-sharp"] = [=] { return grown(prism(L, 0, 8), 1, true); };
    CASES["scale/drilled-plate-grown-by-its-hole-ten-times-larger"] = [] {
        return grown(D(box(-100, -100, 0, 100, 100, 40), cylz(30, 0, 0, -10, 50)), 30);
    };

    auto bx = [] { return box(0, 0, 0, 10, 8, 6); };
    const V3 top{5, 4, 6};
    CASES["shell/box-hollowed"] = [=] { return shelled(bx(), {}, 1); };
    CASES["shell/box-open-top"] = [=] { return shelled(bx(), {top}, 1); };
    CASES["shell/box-open-top-and-bottom"] = [=] { return shelled(bx(), {top, {5, 4, 0}}, 1); };
    CASES["shell/box-open-top-and-front"] = [=] { return shelled(bx(), {top, {5, 0, 3}}, 1); };
    CASES["shell/box-five-faces-open"] = [=] { return shelled(bx(), {top, {0, 4, 3}, {10, 4, 3}, {5, 0, 3}, {5, 8, 3}}, 1); };
    CASES["shell/box-hairline-cavity"] = [=] { return shelled(bx(), {top}, 3.99); };
    CASES["shell/box-paper-thin"] = [=] { return shelled(bx(), {top}, 0.001); };
    CASES["shell/box-walls-meeting"] = [=] { return shelled(bx(), {top}, 4); };
    CASES["shell/box-open-top-outward"] = [=] { return shelled(bx(), {top}, 1, true, false); };
    CASES["shell/box-open-top-outward-sharp"] = [=] { return shelled(bx(), {top}, 1, true, true); };
    auto capsule = [] { return U(cylz(5, 0, 0, 0, 10), ball(5, {0, 0, 10})); };
    CASES["shell/capsule-open-at-its-dome"] = [=] { return shelled(capsule(), {{0, 0, 15}}, 1); };
    CASES["shell/capsule-open-base"] = [=] { return shelled(capsule(), {{0, 0, 0}}, 1); };
    CASES["shell/cone-open-base"] = [] { return shelled(BRep::create_cone(6, 8), {{1, 0, 0}}, 1); };
    CASES["shell/cylinder-open-top"] = [] { return shelled(cylz(5, 0, 0, 0, 10), {{0, 0, 10}}, 1); };
    CASES["shell/cylinder-side-open"] = [] { return shelled(cylz(5, 0, 0, 0, 10), {{0, 5, 5}}, 1); };
    auto drilled = [](double x, double y) { return D(box(0, 0, 0, 20, 20, 10), cylz(3, x, y, -1, 11)); };
    CASES["shell/drilled-block-open-at-its-bore"] = [=] { return shelled(drilled(10, 10), {{10, 7, 5}}, 1); };
    CASES["shell/drilled-block-open-top"] = [=] { return shelled(drilled(10, 10), {{1, 1, 10}}, 1); };
    CASES["shell/hole-skin-merging-wall"] = [=] { return shelled(drilled(15.5, 10), {{1, 1, 10}}, 1); };
    CASES["shell/dumbbell-neck-filled"] = [=] { return shelled(prism(dumbbell, 0, 6), {{5, 5, 6}}, 1.5); };
    auto cone_frustum = [] { return frustum(6, 3, {0, 0, 0}, {0, 0, 4}); };
    CASES["shell/frustum-open-at-both-ends-closing-below-its-top"] = [=] { return shelled(cone_frustum(), {{1, 1, 0}, {1, 1, 4}}, 2.7); };
    CASES["shell/frustum-sealed-below-its-opening"] = [=] { return shelled(cone_frustum(), {{1, 1, 4}}, 2.7); };
    CASES["shell/frustum-too-thick-to-hollow"] = [=] { return shelled(cone_frustum(), {{1, 1, 4}}, 3.5); };
    CASES["shell/tall-frustum-sealed-below-its-opening"] = [] { return shelled(frustum(7, 1, {0, 0, 0}, {0, 0, 8}), {{0.5, 0.5, 8}}, 2); };
    auto bored = [](double k) {
        return shelled(D(frustum(6 * k, 3 * k, {0, 0, 0}, {0, 0, 4 * k}), cylz(k, 0, 0, -k, 5 * k)), {{0, 2 * k, 4 * k}}, k);
    };
    CASES["shell/bored-frustum-sealed-below-its-opening"] = [=] { return bored(1); };
    CASES["shell/bored-frustum-sealed-below-its-opening-at-three-point-one-times-the-size"] = [=] { return bored(3.1); };
    CASES["shell/half-torus-open-ends"] = [] {
        return shelled(D(torus(6, 2), box(-10, -10, -3, 10, 0, 3)), {{6, 0, 0}, {-6, 0, 0}}, 0.5);
    };
    CASES["shell/hemisphere-open"] = [] { return shelled(D(ball(5, {0, 0, 0}), box(-6, -6, 0, 6, 6, 6)), {{0, 0, 0}}, 1); };
    auto dome = [](double t) { return shelled(D(ball(5, {0, 0, 0}), box(-6, -6, -6, 6, 6, 0)), {{3, 0, 4}}, t, true); };
    CASES["shell/hemisphere-shelled-outward-open-at-its-dome"] = [=] { return dome(1); };
    CASES["shell/hemisphere-shelled-outward-open-at-its-dome-by-a-half"] = [=] { return dome(0.5); };
    CASES["shell/hemisphere-shelled-outward-open-at-its-dome-by-two"] = [=] { return dome(2); };
    const Outline step{{0, 0}, {20, 0}, {20, 20}, {15, 20}, {15, 5}, {0, 5}};
    CASES["shell/l-block-open-at-its-step-sharp"] = [=] { return shelled(prism(step, 0, 20), {{7.5, 5, 10}}, 1); };
    CASES["shell/l-block-open-at-its-step-outward-sharp"] = [=] { return shelled(prism(step, 0, 20), {{7.5, 5, 10}}, 1, true); };
    CASES["shell/l-block-open-top"] = [=] { return shelled(prism(L, 0, 8), {{2, 2, 8}}, 1, false, false); };
    CASES["shell/l-block-open-top-sharp"] = [=] { return shelled(prism(L, 0, 8), {{2, 2, 8}}, 1, false, true); };
    CASES["shell/sphere-hollowed"] = [] { return shelled(ball(5, {0, 0, 0}), {}, 1); };
    auto ball_below = [](double h) { return shelled(D(ball(5, {0, 0, 0}), box(-6, -6, h, 6, 6, 6)), {{0, 0, h}}, 1); };
    CASES["shell/sphere-open-at-a-cap"] = [=] { return ball_below(3); };
    CASES["shell/sphere-opening-sealed"] = [=] { return ball_below(4.5); };
    CASES["shell/sphere-pinhole-opening"] = [=] { return ball_below(3.9999); };
    CASES["shell/torus-hollowed"] = [] { return shelled(torus(6, 2), {}, 0.5); };
    CASES["shell/ball-tipped-cone-hollowed-past-its-tip"] = [=] { return shelled(ball_tipped_cone(), {}, 1.5); };
    CASES["shell/ball-tipped-cone-shelled-open-past-its-tip"] = [=] { return shelled(ball_tipped_cone(), {{1, 0, 0}}, 1.5); };

    CASES["thicken/rectangle"] = [] { return thickened(box(0, 0, -1, 10, 8, 0), {5, 4, 0}, 2); };
    CASES["thicken/plate-with-holes"] = [] {
        BRep s = D(D(box(-10, -10, -3, 10, 10, -1), cylz(3, -5, 0, -4, 0)), cylz(3, 5, 0, -4, 0));
        return thickened(s, {0, 0, -1}, 2);
    };
    auto half_pipe = [] { return I(cylz(5, 0, 0, 0, 10), box(-6, 0, -1, 6, 6, 11)); };
    CASES["thicken/half-pipe-outward"] = [=] { return thickened(half_pipe(), {0, 5, 5}, 1); };
    CASES["thicken/half-pipe-inward"] = [=] { return thickened(half_pipe(), {0, 5, 5}, -2); };
    CASES["thicken/tube"] = [] { return thickened(cylz(5, 0, 0, 0, 10), {0, 5, 5}, 1); };
    CASES["thicken/cone-frustum"] = [] { return thickened(frustum(6, 3, {0, 0, 0}, {0, 0, 4}), {4.5, 0, 2}, 1); };
    CASES["thicken/hemisphere-both-sides"] = [] { return thickened(D(ball(4, {0, 0, 0}), box(-5, -5, -5, 5, 5, 0)), {0, 0, 4}, 2); };
    CASES["thicken/hemisphere-to-its-center"] = [] { return thickened(D(ball(5, {0, 0, 0}), box(-6, -6, -6, 6, 6, 0)), {0, 0, 5}, -5); };
    CASES["thicken/sphere-skin"] = [] { return thickened(ball(5, {0, 0, 0}), {3, 0, 4}, 1); };
    CASES["thicken/spherical-cap"] = [] { return thickened(D(ball(10, {0, 0, 0}), box(-11, -11, -11, 11, 11, 6)), {0, 0, 10}, 2); };
    CASES["thicken/torus-inner-half"] = [] { return thickened(I(torus(6, 2), cylz(6, 0, 0, -3, 3)), {4, 0, 0}, 1); };

    auto spheroid = [] { return scaled(ball(1, {0, 0, 0}), 6, 6, 3); };
    auto elliptic = [](double a, double b) { return scaled(cylz(1, 0, 0, 0, 10), a, b, 1); };
    CASES["geometry/ellipsoid"] = [] { return scaled(ball(1, {0, 0, 0}), 6, 4, 3); };
    CASES["geometry/ellipsoid-half"] = [] { return D(scaled(ball(1, {0, 0, 0}), 6, 4, 3), box(-7, -5, -4, 7, 5, 0)); };
    CASES["geometry/oblate-spheroid"] = spheroid;
    CASES["geometry/elliptic-cylinder"] = [=] { return elliptic(5, 3); };
    CASES["geometry/elliptic-hole"] = [] { return D(box(-12, -8, 0, 12, 8, 8), scaled(cylz(1, 0, 0, -1, 9), 6, 3, 1)); };
    CASES["offset/oblate-spheroid-grown"] = [=] { return grown(spheroid(), 1); };
    CASES["offset/box-with-a-spheroidal-cavity-grown"] = [=] { return grown(D(box(-10, -10, -10, 10, 10, 10), spheroid()), 1); };
    CASES["offset/box-with-a-spheroidal-cavity-shrunk"] = [=] { return grown(D(box(-10, -10, -10, 10, 10, 10), spheroid()), -1); };
    CASES["offset/elliptic-cylinder-grown"] = [=] { return grown(elliptic(5, 3), 1); };
    CASES["offset/elliptic-cylinder-shrunk"] = [=] { return grown(elliptic(5, 3), -1); };
    CASES["offset/elliptic-cylinder-shrunk-past-its-curvature"] = [=] { return grown(elliptic(5, 3), -2.5); };
    CASES["offset/flat-elliptic-cylinder-grown"] = [=] { return grown(elliptic(10, 2), 1); };
    CASES["shell/oblate-spheroid-hollowed"] = [=] { return shelled(spheroid(), {}, 1); };
    CASES["shell/prolate-spheroid-hollowed"] = [] { return shelled(scaled(ball(1, {0, 0, 0}), 3, 3, 6), {}, 1); };
}

// ─────────────────────────────── NURBS faces ───────────────────────────────

// The solid under a non-rational patch that is a graph over the rectangle of its corners, down to z = floor: the patch's
// own surface as the top face, an upright wall under each rim, a flat floor (the kernel has no extrude and no sewing).
static BRep under_patch(const NurbsSurface& srf, double floor) {
    const BRepOrientation F = BRepOrientation::Forward, R = BRepOrientation::Reversed;
    auto [u0, u1] = srf.domain(0);
    auto [v0, v1] = srf.domain(1);
    const std::array<Point, 4> uv{Point(u0, v0, 0), Point(u1, v0, 0), Point(u1, v1, 0), Point(u0, v1, 0)};
    const std::array<double, 4> fixed{v0, u1, v1, u0};
    auto line = [](const Point& a, const Point& c) { return NurbsCurve::create(false, 1, {a, c}); };
    auto plane = [](const Point& a, const Point& t, const Point& s, const Point& st) {
        NurbsSurface p = NurbsSurface::create(false, false, 1, 1, 2, 2, {a, t, s, st});
        p.set_domain(0, 0, 1), p.set_domain(1, 0, 1);
        return p;
    };
    BRep b;
    b.add_surface(srf);
    std::array<Point, 4> top, low;
    std::array<NurbsCurve, 4> rim;
    double high = floor;
    for (int i = 0; i < 4; ++i) {
        top[i] = srf.point_at(uv[i][0], uv[i][1]);
        low[i] = Point(top[i][0], top[i][1], floor);
        b.add_vertex(top[i]);
        rim[i] = srf.iso_curve(i % 2, fixed[i]);
        if (i >= 2) rim[i].reverse();
        for (int k = 0; k < rim[i].cv_count(); ++k) high = std::max(high, rim[i].get_cv(k)[2]);
    }
    high += 1;
    for (int i = 0; i < 4; ++i) b.add_vertex(low[i]);
    std::array<int, 4> rim_edge, post, base;
    std::vector<BRepRef> around;
    for (int i = 0; i < 4; ++i) {
        int j = (i + 1) % 4;
        rim_edge[i] = b.add_edge(b.add_curve_3d(rim[i]), i, j);
        b.add_pcurve(rim_edge[i], 0, b.add_curve_2d(line(uv[i], uv[j])));
        around.push_back({rim_edge[i], F});
        post[i] = b.add_edge(b.add_curve_3d(line(low[i], top[i])), 4 + i, i);
        base[i] = b.add_edge(b.add_curve_3d(line(low[i], low[j])), 4 + i, 4 + j);
    }
    std::vector<BRepRef> faces{{b.add_face(0, {{b.add_wire(around), F}}), F}};
    for (int i = 0; i < 4; ++i) {
        int j = (i + 1) % 4;
        // the wall: s along the floor edge, t up; its normal (edge x up) points out, the rims running anticlockwise from above
        int s = b.add_surface(plane(low[i], Point(low[i][0], low[i][1], high), low[j], Point(low[j][0], low[j][1], high)));
        double ex = low[j][0] - low[i][0], ey = low[j][1] - low[i][1], ee = ex * ex + ey * ey;
        auto st = [&](const Point& p) {
            return Point(((p[0] - low[i][0]) * ex + (p[1] - low[i][1]) * ey) / ee, (p[2] - floor) / (high - floor), 0);
        };
        NurbsCurve pc = rim[i];
        for (int k = 0; k < pc.cv_count(); ++k) pc.set_cv(k, st(rim[i].get_cv(k)));
        b.add_pcurve(rim_edge[i], s, b.add_curve_2d(pc));
        b.add_pcurve(base[i], s, b.add_curve_2d(line(Point(0, 0, 0), Point(1, 0, 0))));
        b.add_pcurve(post[j], s, b.add_curve_2d(line(Point(1, 0, 0), st(top[j]))));
        b.add_pcurve(post[i], s, b.add_curve_2d(line(Point(0, 0, 0), st(top[i]))));
        faces.push_back({b.add_face(s, {{b.add_wire({{base[i], F}, {post[j], F}, {rim_edge[i], R}, {post[i], R}}), F}}), F});
    }
    int s = b.add_surface(plane(low[0], low[1], low[3], low[2])); // s along y, t along x: the normal points down
    const std::array<Point, 4> on_floor{Point(0, 0, 0), Point(0, 1, 0), Point(1, 1, 0), Point(1, 0, 0)};
    for (int i = 0; i < 4; ++i) b.add_pcurve(base[i], s, b.add_curve_2d(line(on_floor[i], on_floor[(i + 1) % 4])));
    faces.push_back({b.add_face(s, {{b.add_wire({{base[3], R}, {base[2], R}, {base[1], R}, {base[0], R}}), F}}), F});
    b.add_solid({{b.add_shell(faces), F}});
    return b;
}

static void cases_nurbs() {
    auto bezier_dome = [] {
        const double z[4][4] = {{4, 6, 7, 5}, {6, 14, 12, 7}, {5, 13, 16, 8}, {3, 6, 8, 6}};
        std::vector<Point> p;
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) p.push_back(Point(20.0 * i / 3, 20.0 * j / 3, z[i][j]));
        return under_patch(NurbsSurface::create(false, false, 3, 3, 4, 4, p), 0);
    };
    CASES["nurbs/bezier-dome"] = bezier_dome;
    CASES["nurbs/drilled-dome"] = [=] { return D(bezier_dome(), cylz(3, 12, 8, -5, 35)); };
    CASES["nurbs/sliced-dome"] = [=] { return D(bezier_dome(), halfspace({0, 0, 4}, {-0.5, 0, 1}, 60)); };
    CASES["nurbs/bspline-dome"] = [] {
        const double xs[6] = {0, 3, 7, 11, 16, 20}, ys[5] = {0, 5, 10, 15, 20};
        const double z[6][5] = {{3, 5, 6, 5, 4}, {5, 9, 11, 8, 5}, {6, 12, 15, 10, 6}, {4, 10, 18, 9, 5}, {5, 8, 9, 7, 4}, {2, 4, 5, 4, 3}};
        std::vector<std::vector<Point>> p(5);
        for (int j = 0; j < 5; ++j)
            for (int i = 0; i < 6; ++i) p[j].push_back(Point(xs[i], ys[j], z[i][j]));
        std::vector<std::vector<double>> w(5, std::vector<double>(6, 1.0));
        return under_patch(NurbsSurface::create_from_parameters(p, w, {0, 0.4, 1}, {0, 1.0 / 3, 1}, {4, 2, 4}, {4, 1, 4}, 3, 3), 0);
    };
    auto saddle_drum = [] {
        std::vector<Point> p;
        for (double x : {-9.0, 9.0})
            for (double y : {-9.0, 9.0}) p.push_back(Point(x, y, 10 + x * y / 8));
        return I(under_patch(NurbsSurface::create(false, false, 1, 1, 2, 2, p), 0), cylz(8, 0, 0, -1, 30));
    };
    CASES["geometry/saddle-drum"] = saddle_drum;
    CASES["geometry/saddle-drum-bored"] = [=] { return D(saddle_drum(), cylz(3, 0, 0, -1, 30)); };
}

// ─────────────────────────────── extrude, revolve, sew ───────────────────────────────

static const Point O3(0, 0, 0);
static const Vector Z3(0, 0, 1);
static Point xz(double x, double z) { return Point(x, 0, z); }
static Curve seg(const Point& a, const Point& b) { return Curve::line(a, b); }
static Curve ring(double r, double z, Vector x = Vector(1, 0, 0)) { return Curve::circle(Point(0, 0, z), x, Z3.cross(x), r); }

static std::vector<Curve> xz_polygon(const std::vector<std::array<double, 2>>& pts) {
    std::vector<Point> q;
    for (const auto& p : pts) q.push_back(xz(p[0], p[1]));
    return brep_sweep::polygon(q);
}

// A section of the xz plane turned about the z axis.
static BRep turned(const std::vector<Curve>& section, double angle = 2 * PI) {
    return brep_sweep::revolve(brep_sweep::face(section), O3, Z3, angle);
}

// The solid paraboloid x² + y² = 4·focal·z up to z = top.
static BRep paraboloid(double focal, double top) {
    double rim = std::sqrt(4 * focal * top);
    return turned({Curve::parabola(O3, Z3, Vector(1, 0, 0), focal, 0, rim), seg(xz(rim, top), xz(0, top)), seg(xz(0, top), O3)});
}

static Curve bspline(const std::vector<Point>& p, const std::vector<double>& w, const std::vector<double>& knots, const std::vector<int>& mults, int degree) {
    return Curve(NurbsCurve::create_from_parameters(p, w, knots, mults, degree));
}

// The rational quadratic surface of circles about the z axis, one row each of {radius, z, weight}, row j begun start[j] eighths of a turn round.
static NurbsSurface rings(const std::vector<std::array<double, 3>>& rows, const std::vector<double>& knots, const std::vector<int>& mults, int degree,
                          const std::vector<int>& start = {}) {
    const double h = std::sqrt(0.5);
    const double c[8][2] = {{1, 0}, {1, 1}, {0, 1}, {-1, 1}, {-1, 0}, {-1, -1}, {0, -1}, {1, -1}};
    std::vector<std::vector<Point>> p(rows.size());
    std::vector<std::vector<double>> w(rows.size());
    for (size_t j = 0; j < rows.size(); ++j)
        for (int i = 0; i < 9; ++i) {
            int k = (i + (start.empty() ? 0 : start[j])) % 8;
            p[j].push_back(Point(rows[j][0] * c[k][0], rows[j][0] * c[k][1], rows[j][1]));
            w[j].push_back((i % 2 ? h : 1.0) * rows[j][2]);
        }
    return NurbsSurface::create_from_parameters(p, w, {0, 0.25, 0.5, 0.75, 1}, knots, {3, 2, 2, 2, 3}, mults, 2, degree);
}

static NurbsSurface nurbs_ball(double r) {
    const double h = std::sqrt(0.5);
    return rings({{0, -r, 1}, {r, -r, h}, {r, 0, 1}, {r, r, h}, {0, r, 1}}, {0, 0.5, 1}, {3, 2, 3}, 2);
}

// The Bézier patch over the grid xs × ys at the heights z(i, j).
template <class Z>
static NurbsSurface bezier_patch(const std::vector<double>& xs, const std::vector<double>& ys, Z z) {
    std::vector<Point> p;
    for (size_t i = 0; i < xs.size(); ++i)
        for (size_t j = 0; j < ys.size(); ++j) p.push_back(Point(xs[i], ys[j], z(int(i), int(j))));
    return NurbsSurface::create(false, false, int(xs.size()) - 1, int(ys.size()) - 1, int(xs.size()), int(ys.size()), p);
}

// The solid under a face down to the floor z = 0: the face moved straight down past the floor and cut off there.
static BRep column(const BRep& top, double depth, double reach) {
    return I(brep_sweep::extrude(top, Vector(0, 0, -depth)), box(-reach, -reach, 0, reach, reach, depth));
}

static void cases_constructed() {
    const std::vector<std::array<double, 2>> washer{{6, 0}, {10, 0}, {10, 4}, {6, 4}};
    CASES["primitives/revolved-washer"] = [=] { return turned(xz_polygon(washer)); };
    CASES["primitives/revolved-sector"] = [=] { return turned(xz_polygon(washer), PI / 2); };
    CASES["geometry/lemon"] = [] { return turned({brep_sweep::arc(xz(0, -4), xz(2, 0), xz(0, 4)), seg(xz(0, 4), xz(0, -4))}); };
    CASES["geometry/spindle-torus"] = [] { return turned({brep_sweep::arc(xz(0, -4), xz(8, 0), xz(0, 4)), seg(xz(0, 4), xz(0, -4))}); };
    CASES["geometry/paraboloid"] = [] { return paraboloid(2, 8); };
    CASES["geometry/hyperboloid"] = [] {
        double t = std::asinh(1.0), r = 4 * std::sqrt(2.0);
        return turned({Curve::hyperbola(O3, Vector(1, 0, 0), Z3, 4, 6, -t, t), seg(xz(r, 6), xz(0, 6)), seg(xz(0, 6), xz(0, -6)), seg(xz(0, -6), xz(r, -6))});
    };
    CASES["geometry/hyperboloid-of-two-sheets"] = [] {
        double r = 4 * std::sqrt(3.0);
        return turned({Curve::hyperbola(O3, Z3, Vector(1, 0, 0), 3, 4, 0, std::acosh(2.0)), seg(xz(r, 6), xz(0, 6)), seg(xz(0, 6), xz(0, 3))});
    };
    CASES["geometry/hyperboloid-ruled"] = [] {
        return brep_sew::solid({brep_sew::face(rings({{5, -5, 1}, {5, 5, 1}}, {0, 1}, {2, 2}, 1, {0, 2})), brep_sweep::face({ring(5, -5)}),
                                brep_sweep::face({ring(5, 5, Vector(0, 1, 0))})});
    };
    CASES["geometry/nurbs-cone"] = [] {
        return brep_sew::solid({brep_sew::face(rings({{5, 0, 1}, {0, 10, 1}}, {0, 1}, {2, 2}, 1)), brep_sweep::face({ring(5, 0)})});
    };
    CASES["geometry/nurbs-sphere"] = [] { return brep_sew::solid({brep_sew::face(nurbs_ball(5))}); };
    CASES["nurbs/lens-of-two-nurbs-balls"] = [] {
        BRep ball = brep_sew::solid({brep_sew::face(nurbs_ball(5))});
        return I(at(ball, {-3, 0, 0}), at(ball, {3, 0, 0}));
    };
    CASES["geometry/periodic-bspline-prism"] = [] {
        return brep_sweep::extrude(brep_sweep::face({Curve(NurbsCurve::create(true, 2, {Point(10, 10, 0), Point(-10, 10, 0), Point(-10, -10, 0), Point(10, -10, 0)}))}),
                                   Vector(0, 0, 10));
    };
    CASES["geometry/periodic-bspline-ring"] = [] { return turned({Curve(NurbsCurve::create(true, 2, {xz(13, 3), xz(7, 3), xz(7, -3), xz(13, -3)}))}); };
    CASES["spline/peanut-prism"] = [] {
        std::vector<Point> p;
        for (auto c : std::vector<std::array<double, 2>>{{14, 0}, {12, 8}, {4, 6}, {0, -21.0 / 8}, {-4, 6}, {-12, 8}, {-14, 0}, {-12, -8}, {-4, -6}, {0, 21.0 / 8}, {4, -6}, {12, -8}})
            p.push_back(Point(c[0], c[1], 0));
        return brep_sweep::extrude(brep_sweep::face({Curve(NurbsCurve::create(true, 3, p))}), Vector(0, 0, 10));
    };
    CASES["spline/rational-cap"] = [] {
        double s3 = std::sqrt(3.0);
        return turned({seg(xz(0, -5), xz(5 * s3, -5)), bspline({xz(5 * s3, -5), xz(10 * s3, 10), xz(0, 10)}, {1, 0.5, 1}, {0, 1}, {3, 3}, 2), seg(xz(0, 10), xz(0, -5))});
    };
    CASES["spline/rational-spheroid"] = [] {
        double h = std::sqrt(0.5);
        return turned({bspline({xz(0, -10), xz(6, -10), xz(6, 0), xz(6, 10), xz(0, 10)}, {1, h, 1, h, 1}, {0, 0.5, 1}, {3, 2, 3}, 2), seg(xz(0, 10), xz(0, -10))});
    };
    CASES["spline/revolved-cubic-dome"] = [] {
        return turned({seg(O3, xz(9, 0)), bspline({xz(9, 0), xz(12, 4), xz(9, 10), xz(0, 10)}, {1, 1, 1, 1}, {0, 1}, {4, 4}, 3), seg(xz(0, 10), O3)});
    };
    CASES["geometry/high-degree-bezier-dome"] = [] {
        std::vector<double> grid;
        for (int i = 0; i < 16; ++i) grid.push_back(20.0 * i / 15);
        return column(brep_sew::face(bezier_patch(grid, grid, [](int i, int j) { return 4.0 + (3 * i + 5 * j) % 7; })), 40, 21);
    };
    auto vault = [] {
        std::vector<std::vector<Point>> p{{Point(-12, -12, 10), Point(12, -12, 10)}, {Point(-12, 0, 26), Point(12, 0, 26)}, {Point(-12, 12, 10), Point(12, 12, 10)}};
        std::vector<std::vector<double>> w{{1, 1}, {0.6, 0.6}, {1, 1}};
        return column(brep_sew::face(NurbsSurface::create_from_parameters(p, w, {0, 1}, {0, 1}, {2, 2}, {3, 3}, 1, 2)), 100, 13);
    };
    CASES["nurbs/groin-vault"] = [=] {
        BRep first = vault();
        return I(first, moved(first, Xform::rotation_z(PI / 2)));
    };
    CASES["nurbs/vault-tangent-plane"] = [=] { return D(vault(), box(-24, -24, 16, 24, 24, 40)); };
    CASES["nurbs/flat-bspline-slabs-united"] = [] {
        // a box whose face at z = 4 is a flat Bézier patch, its five other faces planar polygons, sewn
        auto slab = [](std::array<double, 3> lo, std::array<double, 3> hi, const std::vector<double>& xs, const std::vector<double>& ys) {
            std::vector<BRep> sheets{brep_sew::face(bezier_patch(xs, ys, [](int, int) { return 4.0; }))};
            auto corner = [&](int i, int j, int k) { return Point(i ? hi[0] : lo[0], j ? hi[1] : lo[1], k ? hi[2] : lo[2]); };
            for (int i : {0, 1}) sheets.push_back(brep_sweep::face(brep_sweep::polygon({corner(i, 0, 0), corner(i, 1, 0), corner(i, 1, 1), corner(i, 0, 1)})));
            for (int j : {0, 1}) sheets.push_back(brep_sweep::face(brep_sweep::polygon({corner(0, j, 0), corner(1, j, 0), corner(1, j, 1), corner(0, j, 1)})));
            for (int k : {0, 1})
                if ((k ? hi[2] : lo[2]) != 4) sheets.push_back(brep_sweep::face(brep_sweep::polygon({corner(0, 0, k), corner(1, 0, k), corner(1, 1, k), corner(0, 1, k)})));
            return brep_sew::solid(sheets);
        };
        return U(slab({0, 0, 0}, {10, 10, 4}, {0, 2, 7, 10}, {0, 4, 5, 10}), slab({5, 3, 4}, {15, 13, 7}, {5, 12, 15}, {3, 4, 13}));
    };
    CASES["nurbs/drum-in-a-nurbs-sleeve"] = [] {
        // the sleeve: its bore a rational B-spline face begun at (0, 5), its outside a cylinder's side, its ends flat annuli
        BRep outer = cylz(7, 0, 0, 2, 8);
        std::vector<int> side;
        for (int f = 0; f < outer.face_count(); ++f)
            if (outer.m_surfaces[outer.m_faces[f].surface_index].kind() == Surface::Kind::Cylinder) side.push_back(f);
        std::vector<BRep> sheets{brep_sew::face(rings({{5, 2, 1}, {5, 8, 1}}, {0, 1}, {2, 2}, 1, {2, 2})), brep_sew::faces(outer, side)};
        for (double z : {2.0, 8.0}) sheets.push_back(brep_sweep::face({ring(7, z)}, {{ring(5, z, Vector(0, 1, 0))}}));
        return U(cylz(5, 0, 0, 0, 10), brep_sew::solid(sheets));
    };

    // the block under the part us × vs of the Bézier patch on a net of control points: the patch whole, the face trimmed
    // (cut_down: the patch itself cut down to that part first, which each of these cases allows)
    auto under = [](const std::vector<std::vector<Point>>& poles, std::pair<double, double> us, std::pair<double, double> vs, bool cut_down = false) {
        std::vector<Point> flat;
        for (const auto& row : poles) flat.insert(flat.end(), row.begin(), row.end());
        NurbsSurface patch = NurbsSurface::create(false, false, int(poles.size()) - 1, int(poles[0].size()) - 1, int(poles.size()), int(poles[0].size()), flat);
        patch.set_domain(0, 0, 1), patch.set_domain(1, 0, 1);
        if (cut_down) patch.trim(0, us), patch.trim(1, vs);
        return column(brep_sew::face(patch, us, vs), 10, 10);
    };
    // a box standing on the plane through p square to n, on the side n points to, 10 deep and 10 wide along `along` and across it
    auto beyond = [](V3 p, V3 n, V3 along) {
        n = unit(n), along = unit(along);
        Vector a(along.x, along.y, along.z), z(n.x, n.y, n.z), c = z.cross(a);
        Point o(p.x, p.y, p.z);
        return brep_sweep::extrude(brep_sweep::face(brep_sweep::polygon({o - a * 5 - c * 5, o + a * 5 - c * 5, o + a * 5 + c * 5, o - a * 5 + c * 5})), z * 10);
    };
    auto strip = [](const std::vector<double>& xs, const std::vector<double>& zs) {
        std::vector<std::vector<Point>> poles;
        for (size_t i = 0; i < xs.size(); ++i) poles.push_back({Point(xs[i], 0, zs[i]), Point(xs[i], 1, zs[i] + 0.1)});
        return poles;
    };
    CASES["nurbs/cuspidal-patch-sliced-through-its-cusp"] = [=] {
        return D(under(strip({1, -1.0 / 3, -1.0 / 3, 1}, {-0.5, 1.5, -0.5, 1.5}), {11.0 / 20, 1}, {0, 1}), beyond({0.5, 0.5, 0.55}, {0, -1.1, 1}, {1, 0, 0}));
    };
    CASES["nurbs/folded-patch-notched-at-its-rim"] = [=] {
        // cut down: the whole patch covers this face twice, and the bench's reader, which follows a STEP's edges on their surface
        // without its pcurves, takes them on the other layer and finds the face to bound nothing (the BRep itself passes brep_check)
        return D(under(strip({1, 0, -1.0 / 3, 0, 1}, {0.8, 0.2, 0.8, 0.2, 0.8}), {13.0 / 20, 1}, {0, 1}, true), box(1.0 / 20, -1, -1, 0.5, 0.5, 3));
    };
    CASES["nurbs/patch-over-a-near-layer-pierced"] = [=] {
        return D(under(strip({1, 0, -1.0 / 3, 0, 1}, {0.799, 401.0 / 2000, 0.8, 399.0 / 2000, 0.801}), {13.0 / 20, 1}, {0, 1}), box(0.4, 0.3, -1, 0.7, 0.6, 3));
    };
    CASES["nurbs/pinched-patch-sliced-beside-its-pinch"] = [=] {
        const double xs[4] = {-1, 1, -1, 1}, ss[4] = {-1, -1.0 / 3, 1.0 / 3, 1};
        std::vector<std::vector<Point>> poles(4);
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) poles[i].push_back(Point(xs[i], xs[j], 0.5 + ss[i] * ss[j]));
        return D(under(poles, {11.0 / 20, 1}, {11.0 / 20, 1}), beyond({0.5, 0.5 + 13.0 / 250, 0}, {-1, 1, 0.1}, {1, 1, 0}));
    };
    CASES["singular/saddle-drum-cut-level-through-its-saddle"] = [] {
        NurbsSurface saddle = NurbsSurface::create(false, false, 1, 1, 2, 2, {Point(-10, -10, 22.5), Point(-10, 10, -2.5), Point(10, -10, -2.5), Point(10, 10, 22.5)});
        BRep drum = I(brep_sweep::extrude(brep_sew::face(saddle), Vector(0, 0, -40)), cylz(8, 0, 0, 0, 30));
        return D(drum, halfspace({0, 0, 10}, {0, 0, 1}, 60));
    };
    CASES["thicken/parabolic-trough"] = [] {
        BRep sheet = brep_sew::face(NurbsSurface::create(false, false, 2, 1, 3, 2, {Point(-4, 0, 2), Point(-4, 10, 2), Point(0, 0, -2), Point(0, 10, -2), Point(4, 0, 2), Point(4, 10, 2)}));
        return attempt("brep_thicken::face", sheet, [&] { return brep_thicken::face(sheet, 1); });
    };
    CASES["offset/nurbs-ball-grown"] = [] { return grown(brep_sew::solid({brep_sew::face(nurbs_ball(5))}), 2); };

    CASES["boolean/boss-on-a-lobe-of-the-same-radius"] = [] {
        // the dog-bone outline: two lobes of radius 10 about (±30, 0), a waist 8 wide, four blends of radius 6
        double bx = 30 - std::sqrt(16.0 * 16 - 10 * 10), k = 10.0 / 16, tx = 30 + k * (bx - 30), ty = k * 10;
        auto p = [](double x, double y) { return Point(x, y, 0); };
        auto blend = [&](double sx, double sy, bool out) { // about (sx·bx, sy·10), between the waist and the lobe
            Point w = p(sx * bx, sy * 4), l = p(sx * tx, sy * ty), c = p(sx * bx, sy * 10);
            Vector m = ((w - c) + (l - c)).normalized() * 6;
            return out ? brep_sweep::arc(w, c + m, l) : brep_sweep::arc(l, c + m, w);
        };
        BRep outline = brep_sweep::face({seg(p(-bx, -4), p(bx, -4)), blend(1, -1, true), brep_sweep::arc(p(tx, -ty), p(40, 0), p(tx, ty)), blend(1, 1, false),
                                         seg(p(bx, 4), p(-bx, 4)), blend(-1, 1, true), brep_sweep::arc(p(-tx, ty), p(-40, 0), p(-tx, -ty)), blend(-1, -1, false)});
        return U(brep_sweep::extrude(outline, Vector(0, 0, 10)), cylz(10, 30, 0, 0, 30));
    };

    // sweep of a section along a path, loft
    const Vector X3(1, 0, 0), Y3(0, 1, 0);
    auto round_section = [=](double r) { return brep_sweep::face({Curve::circle(Point(10, 0, 0), X3, Z3, r)}); };
    auto bend = [=](double r, double angle) { return std::vector<Curve>{Curve::circle(O3, X3, Y3, r, 0, angle)}; };
    auto xz_square = [](double cx, double side) {
        double h = side / 2;
        return xz_polygon({{cx - h, -h}, {cx + h, -h}, {cx + h, h}, {cx - h, h}});
    };
    CASES["sweep/circle-along-arc"] = [=] { return brep_sweep::along(round_section(2), bend(10, PI / 2)); };
    CASES["sweep/circle-along-a-nearly-full-arc"] = [=] { return brep_sweep::along(round_section(2), bend(10, 35 * PI / 18)); };
    CASES["sweep/square-along-a-nearly-full-arc"] = [=] { return brep_sweep::along(brep_sweep::face(xz_square(10, 2)), bend(10, 35 * PI / 18)); };
    CASES["sweep/duct-elbow"] = [=] { return brep_sweep::along(brep_sweep::face(xz_square(30, 18), {xz_square(30, 14)}), bend(30, PI / 2)); };
    auto polyline = [](const std::vector<Point>& p) {
        std::vector<Curve> path;
        for (size_t i = 0; i + 1 < p.size(); ++i) path.push_back(Curve::line(p[i], p[i + 1]));
        return path;
    };
    CASES["sweep/mitered-elbow"] = [=] {
        double t = 2 * PI / 3;
        return brep_sweep::along(brep_sweep::face(brep_sweep::polygon({Point(0, -5, -5), Point(0, 5, -5), Point(0, 5, 5), Point(0, -5, 5)})),
                                 polyline({O3, Point(40, 0, 0), Point(40 + 40 * std::cos(t), 40 * std::sin(t), 0)}));
    };
    CASES["sweep/mitered-picture-frame"] = [=] {
        std::vector<Point> section;
        for (auto sz : std::vector<std::array<double, 2>>{{0, 2}, {3, 2}, {3, 0}, {8, 0}, {8, 6}, {0, 6}}) section.push_back(Point(0, -20 - sz[0], sz[1]));
        return brep_sweep::along(brep_sweep::face(brep_sweep::polygon(section)),
                                 polyline({Point(0, -20, 0), Point(30, -20, 0), Point(30, 20, 0), Point(-30, 20, 0), Point(-30, -20, 0), Point(0, -20, 0)}));
    };
    CASES["sweep/mitered-pipe-on-cube-edges"] = [=] {
        return brep_sweep::along(brep_sweep::face({Curve::circle(O3, Y3, Z3, 2)}), polyline({O3, Point(30, 0, 0), Point(30, 30, 0), Point(30, 30, 30)}));
    };
    CASES["sweep/hollow-reducer"] = [] {
        auto frustum_y = [](double a, double b) {
            auto square = [](double side, double y) {
                double h = side / 2;
                return brep_sweep::polygon({Point(-h, y, -h), Point(h, y, -h), Point(h, y, h), Point(-h, y, h)});
            };
            return brep_sweep::loft(square(a, 0), square(b, 40));
        };
        return D(frustum_y(24, 12), frustum_y(20, 8));
    };
    CASES["sweep/twisted-duct"] = [] {
        return brep_sweep::loft(brep_sweep::polygon({Point(10, 0, -10), Point(-10, 0, -10), Point(-10, 0, 10), Point(10, 0, 10)}),
                                brep_sweep::polygon({Point(0, 40, -12), Point(-12, 40, 0), Point(0, 40, 12), Point(12, 40, 0)}));
    };
    CASES["loft/square-to-octagon"] = [] {
        const double sq[4][2] = {{20, -20}, {20, 20}, {-20, 20}, {-20, -20}};
        const double oc[8][2] = {{6, -14}, {14, -6}, {14, 6}, {6, 14}, {-6, 14}, {-14, 6}, {-14, -6}, {-6, -14}};
        auto low = [&](int k) { return Point(sq[(k + 4) % 4][0], sq[(k + 4) % 4][1], 0); };
        auto high = [&](int k) { return Point(oc[(k + 8) % 8][0], oc[(k + 8) % 8][1], 30); };
        std::vector<Curve> lower, upper;
        for (int k = 0; k < 4; ++k) { // a side to the side parallel to it, a corner to the cut side facing it
            lower.push_back(seg(low(k - 1), low(k))), upper.push_back(seg(high(2 * k - 1), high(2 * k)));
            lower.push_back(brep_sweep::point(low(k))), upper.push_back(seg(high(2 * k), high(2 * k + 1)));
        }
        return brep_sweep::loft(lower, upper);
    };
    auto square_to_round = [](double k) {
        const double h = 20 * k, r = 15 * k, top = 30 * k;
        const double sq[4][2] = {{h, -h}, {h, h}, {-h, h}, {-h, -h}};
        auto on = [&](double a) { return Point(r * std::cos(a), r * std::sin(a), top); };
        std::vector<Curve> lower, upper;
        for (int i = 0; i < 4; ++i) { // a side to the point of the circle over its middle, a corner to the quarter of the circle facing it
            const double a = -PI / 2 + i * PI / 2;
            const Point corner(sq[i][0], sq[i][1], 0), before(sq[(i + 3) % 4][0], sq[(i + 3) % 4][1], 0);
            lower.push_back(seg(before, corner)), upper.push_back(brep_sweep::point(on(a)));
            lower.push_back(brep_sweep::point(corner)), upper.push_back(brep_sweep::arc(on(a), on(a + PI / 4), on(a + PI / 2)));
        }
        return brep_sweep::loft(lower, upper);
    };
    CASES["loft/square-to-round"] = [=] { return square_to_round(1); };
    CASES["loft/square-to-round-three-times-larger"] = [=] { return square_to_round(3); };
    auto on_guides = [](const std::vector<std::array<double, 3>>& guide) { // the guide (p, q, z) and its mirror images in the planes x = 0 and y = 0
        std::vector<Curve> rails;
        for (auto s : std::vector<std::array<double, 2>>{{1, 1}, {-1, 1}, {-1, -1}, {1, -1}}) {
            std::vector<Point> p;
            for (const auto& g : guide) p.push_back(Point(s[0] * g[0], s[1] * g[1], g[2]));
            rails.push_back(Curve(NurbsCurve::create(false, int(p.size()) - 1, p)));
        }
        return brep_sweep::skin(rails);
    };
    CASES["loft/slab-pinched-on-four-guides"] = [=] { return on_guides({{12, 3.2, 0}, {18, -2.8, 8}, {15, 0.2, 19}, {3, 12.2, 24}}); };
    CASES["loft/square-spire-on-four-guides"] = [=] { return on_guides({{9, 9, 0}, {15, 15, 8}, {12, 12, 19}, {0, 0, 24}}); };
    auto helical_pipe = [=](double turns, bool round) {
        const Vector t0 = Vector(0, 10, 5.0 / (2 * PI)).normalized();
        const BRep disk = brep_sweep::face({Curve::circle(Point(10, 0, 0), X3, t0.cross(X3), 1)});
        return brep_sweep::along(disk, {brep_sweep::spiral(O3, Z3, 5, 2 * PI * turns, Point(10, 0, 0))}, 1e-7, round);
    };
    CASES["sweep/helical-pipe"] = [=] { return helical_pipe(3, false); };
    CASES["sweep/helical-pipe-forty-turns"] = [=] { return helical_pipe(40, false); };
    CASES["sweep/helical-pipe-round-ends"] = [=] { return helical_pipe(3, true); };
    CASES["spline/pipe-on-planar-cubic"] = [=] {
        const Vector t0 = Vector(3, -4, 0).normalized();
        return brep_sweep::along(brep_sweep::face({Curve::circle(O3, Z3, t0.cross(Z3), 20)}),
                                 {Curve(NurbsCurve::create(false, 3, {O3, Point(12, -16, 0), Point(32, -16, 0), Point(44, 0, 0)}))});
    };
    CASES["spline/pipe-on-twisted-cubic"] = [=] {
        const Vector t0 = Vector(3, 4, 0).normalized();
        return brep_sweep::along(brep_sweep::face({Curve::circle(O3, Z3, t0.cross(Z3), 8)}),
                                 {Curve(NurbsCurve::create(false, 3, {O3, Point(12, 16, 0), Point(26, 8, 0), Point(24, 0, 16)}))});
    };
    CASES["spline/square-on-planar-cubic"] = [=] {
        const Vector u(-0.6, 0.8, 0);
        const BRep sq = brep_sweep::face(brep_sweep::polygon({O3 - u * 10 - Z3 * 10, O3 + u * 10 - Z3 * 10, O3 + u * 10 + Z3 * 10, O3 - u * 10 + Z3 * 10}));
        return brep_sweep::along(sq, {Curve(NurbsCurve::create(false, 3, {O3, Point(16, 12, 0), Point(18, 26, 0), Point(12, 34, 0)}))});
    };
    CASES["sweep/round-cornered-pipe"] = [=] {
        const BRep disk = brep_sweep::face({Curve::circle(Point(-30, 0, 0), Y3, Z3, 3)});
        return brep_sweep::along(disk, polyline({Point(-30, 0, 0), O3, Point(0, 30, 0)}), 1e-7, false, true);
    };
    CASES["sweep/narrowing-bend"] = [=] {
        auto ring_rails = [=](double h0) {
            std::vector<Curve> r;
            for (auto [sr, sz] : std::vector<std::pair<double, double>>{{-1, -1}, {1, -1}, {1, 1}, {-1, 1}})
                r.push_back(brep_sweep::spiral(O3, Z3, -12.0 * sz, PI / 2, Point(30 + sr * h0, 0, sz * h0), -12.0 * sr));
            return r;
        };
        return brep_sweep::skin(ring_rails(9), {ring_rails(7)});
    };
    CASES["loft/twisted-thin-blade"] = [=] {
        std::vector<Curve> rails;
        for (const Point& p : {Point(20, -0.2, 0), Point(20, 0.2, 0), Point(-20, 0.2, 0), Point(-20, -0.2, 0)})
            rails.push_back(brep_sweep::spiral(O3, Z3, 60, 2 * PI, p));
        return brep_sweep::skin(rails);
    };
    CASES["loft/twisted-tapering-square"] = [=] {
        std::vector<Curve> rails;
        for (const Point& p : {Point(15, -15, 0), Point(15, 15, 0), Point(-15, 15, 0), Point(-15, -15, 0)})
            rails.push_back(brep_sweep::spiral(O3, Z3, 80, PI, p, -20 * std::sqrt(2.0)));
        return brep_sweep::skin(rails);
    };
    auto coons_block = [](const std::array<Curve, 4>& sides) {
        std::array<Point, 4> top, low;
        for (int i = 0; i < 4; ++i) {
            top[i] = sides[i].point_at(sides[i].domain().first);
            low[i] = Point(top[i][0], top[i][1], 0);
        }
        std::vector<BRep> sheets{brep_sweep::fill({sides[0], sides[1], sides[2], sides[3]}),
                                 brep_sweep::face(brep_sweep::polygon({low[0], low[3], low[2], low[1]}))};
        for (int i = 0; i < 4; ++i) {
            int j = (i + 1) % 4;
            NurbsCurve rev = sides[i].nurbs();
            rev.reverse();
            sheets.push_back(brep_sweep::face({seg(low[i], low[j]), seg(low[j], top[j]), Curve(rev), seg(top[i], low[i])}));
        }
        return brep_sew::solid(sheets);
    };
    CASES["fill/coons-patch-of-four-lines"] = [=] {
        const std::vector<Curve> c = brep_sweep::polygon({Point(0, 0, 5), Point(10, 0, 5), Point(10, 10, 15), Point(0, 10, 5)});
        return coons_block({c[0], c[1], c[2], c[3]});
    };
    CASES["fill/coons-patch-of-four-parabolas"] = [=] {
        auto quad = [](Point a, Point b, Point c) { return Curve(NurbsCurve::create(false, 2, {a, b, c})); };
        return coons_block({quad(Point(0, 0, 10), Point(5, 0, 14), Point(10, 0, 10)),
                            quad(Point(10, 0, 10), Point(10, 5, 6), Point(10, 10, 10)),
                            quad(Point(10, 10, 10), Point(5, 10, 6), Point(0, 10, 10)),
                            quad(Point(0, 10, 10), Point(0, 5, 14), Point(0, 0, 10))});
    };
    CASES["integration/utah-teapot"] = [] {
        auto ring_patches = [](const std::array<std::array<double, 2>, 4>& rz, std::vector<BRep>& out, bool knob = false) {
            std::vector<Point> flat;
            for (int i = 0; i < 4; ++i) {
                const double r = rz[i][0], z = rz[i][1], c = (knob && i == 1) ? 0.45 : 0.56 * r;
                flat.push_back(Point(r, 0, z));
                flat.push_back(Point(r, -c, z));
                flat.push_back(Point(c, -r, z));
                flat.push_back(Point(0, -r, z));
            }
            NurbsSurface base = NurbsSurface::create(false, false, 3, 3, 4, 4, flat);
            base.set_domain(0, 0, 1), base.set_domain(1, 0, 1);
            for (int q = 0; q < 4; ++q) {
                NurbsSurface s = base;
                if (q > 0) s.transform(Xform::rotation_z(q * PI / 2));
                out.push_back(brep_sew::face(s));
            }
        };
        auto ring_cap = [](double r, double z) {
            NurbsCurve q0 = NurbsCurve::create(false, 3, {Point(r, 0, z), Point(r, -0.56 * r, z), Point(0.56 * r, -r, z), Point(0, -r, z)});
            std::vector<Curve> loop;
            for (int q : {0, 3, 2, 1}) {
                NurbsCurve cq = q0;
                if (q > 0) cq.transform(Xform::rotation_z(q * PI / 2));
                loop.push_back(Curve(cq));
            }
            return brep_sweep::face(loop);
        };
        auto sym_tube = [](const std::array<std::array<std::array<double, 3>, 4>, 4>& p0,
                           const std::array<std::array<std::array<double, 3>, 4>, 4>& p1) {
            std::vector<BRep> sheets;
            for (const auto* net : {&p0, &p1}) {
                for (double sy : {1.0, -1.0}) {
                    std::vector<Point> flat;
                    for (int i = 0; i < 4; ++i)
                        for (int j = 0; j < 4; ++j) {
                            const auto& c = (*net)[i][sy > 0 ? j : 3 - j];
                            flat.push_back(Point(c[0], sy * c[1], c[2]));
                        }
                    NurbsSurface s = NurbsSurface::create(false, false, 3, 3, 4, 4, flat);
                    s.set_domain(0, 0, 1), s.set_domain(1, 0, 1);
                    sheets.push_back(brep_sew::face(s));
                }
            }
            auto end_cap = [](const std::array<std::array<double, 3>, 4>& row) {
                auto pt = [](const std::array<double, 3>& c, double sy) { return Point(c[0], sy * c[1], c[2]); };
                NurbsCurve a = NurbsCurve::create(false, 3, {pt(row[0], 1), pt(row[1], 1), pt(row[2], 1), pt(row[3], 1)});
                NurbsCurve b = NurbsCurve::create(false, 3, {pt(row[3], -1), pt(row[2], -1), pt(row[1], -1), pt(row[0], -1)});
                return brep_sweep::face({Curve(a), Curve(b)});
            };
            sheets.push_back(end_cap(p0[0]));
            sheets.push_back(end_cap(p1[3]));
            return brep_sew::solid(sheets);
        };

        std::vector<BRep> body_s;
        ring_patches({{{1.4, 2.4}, {1.3375, 2.53125}, {1.4375, 2.53125}, {1.5, 2.4}}}, body_s);
        ring_patches({{{1.5, 2.4}, {1.75, 1.875}, {2.0, 1.35}, {2.0, 0.9}}}, body_s);
        ring_patches({{{2.0, 0.9}, {2.0, 0.45}, {1.5, 0.225}, {1.5, 0.15}}}, body_s);
        ring_patches({{{1.5, 0.15}, {1.5, 0.075}, {1.425, 0.0}, {0.0, 0.0}}}, body_s);
        body_s.push_back(ring_cap(1.4, 2.4));
        const BRep body = brep_sew::solid(body_s);

        std::vector<BRep> lid_s;
        ring_patches({{{0.0, 3.15}, {0.8, 3.15}, {0.0, 2.85}, {0.2, 2.7}}}, lid_s, true);
        ring_patches({{{0.2, 2.7}, {0.4, 2.55}, {1.3, 2.55}, {1.3, 2.4}}}, lid_s);
        lid_s.push_back(ring_cap(1.3, 2.4));
        const BRep lid = brep_sew::solid(lid_s);

        const BRep spout = sym_tube(
            {{{{{1.7, 0, 1.425}, {1.7, -0.66, 1.425}, {1.7, -0.66, 0.6}, {1.7, 0, 0.6}}},
              {{{2.6, 0, 1.425}, {2.6, -0.66, 1.425}, {3.1, -0.66, 0.825}, {3.1, 0, 0.825}}},
              {{{2.3, 0, 2.1}, {2.3, -0.25, 2.1}, {2.4, -0.25, 2.025}, {2.4, 0, 2.025}}},
              {{{2.7, 0, 2.4}, {2.7, -0.25, 2.4}, {3.3, -0.25, 2.4}, {3.3, 0, 2.4}}}}},
            {{{{{2.7, 0, 2.4}, {2.7, -0.25, 2.4}, {3.3, -0.25, 2.4}, {3.3, 0, 2.4}}},
              {{{2.8, 0, 2.475}, {2.8, -0.25, 2.475}, {3.525, -0.25, 2.49375}, {3.525, 0, 2.49375}}},
              {{{2.9, 0, 2.475}, {2.9, -0.15, 2.475}, {3.45, -0.15, 2.5125}, {3.45, 0, 2.5125}}},
              {{{2.8, 0, 2.4}, {2.8, -0.15, 2.4}, {3.2, -0.15, 2.4}, {3.2, 0, 2.4}}}}});

        const BRep handle = sym_tube(
            {{{{{-1.6, 0, 2.025}, {-1.6, -0.3, 2.025}, {-1.5, -0.3, 2.25}, {-1.5, 0, 2.25}}},
              {{{-2.3, 0, 2.025}, {-2.3, -0.3, 2.025}, {-2.5, -0.3, 2.25}, {-2.5, 0, 2.25}}},
              {{{-2.7, 0, 2.025}, {-2.7, -0.3, 2.025}, {-3.0, -0.3, 2.25}, {-3.0, 0, 2.25}}},
              {{{-2.7, 0, 1.8}, {-2.7, -0.3, 1.8}, {-3.0, -0.3, 1.8}, {-3.0, 0, 1.8}}}}},
            {{{{{-2.7, 0, 1.8}, {-2.7, -0.3, 1.8}, {-3.0, -0.3, 1.8}, {-3.0, 0, 1.8}}},
              {{{-2.7, 0, 1.575}, {-2.7, -0.3, 1.575}, {-3.0, -0.3, 1.35}, {-3.0, 0, 1.35}}},
              {{{-2.5, 0, 1.125}, {-2.5, -0.3, 1.125}, {-2.65, -0.3, 0.9375}, {-2.65, 0, 0.9375}}},
              {{{-2.0, 0, 0.9}, {-2.0, -0.3, 0.9}, {-1.9, -0.3, 0.6}, {-1.9, 0, 0.6}}}}});

        return U(U(U(body, lid), spout), handle);
    };
    CASES["integration/benchy"] = benchy_case::build;

    // a solid slid: the kernel's own sweep of a solid, cut from the stock where the case cuts
    CASES["swept/box-slid-aslant"] = [] { return brep_sweep::slide(box(0, 0, 0, 10, 6, 4), Vector(8, 5, 3)); };
    CASES["swept/box-slid-along-its-face"] = [] { return brep_sweep::slide(box(0, 0, 0, 10, 6, 4), Vector(8, 5, 0)); };
    CASES["swept/rounded-block-slid-aslant"] = [] { return grown(brep_sweep::slide(box(1, 1, 1, 9, 5, 3), Vector(8, 5, 3)), 1); };
    const Vector aslant(8 * 0.3, 0, 8 * std::sqrt(1 - 0.09));
    CASES["swept/bar-plunged-aslant-into-plate"] = [=] {
        BRep bar = brep_sweep::extrude(brep_sweep::face(brep_sweep::polygon({Point(6, 0, -7), Point(6, 1, -6), Point(6, 0, -5), Point(6, -1, -6)})), Vector(8, 0, 0));
        return D(box(0, -5, 0, 20, 5, 4), brep_sweep::slide(bar, aslant));
    };
    CASES["swept/drum-plunged-aslant-into-plate"] = [=] { return D(box(0, -5, 0, 20, 5, 4), brep_sweep::slide(cyl(2, {6, 0, -5}, {8, 0, 0}), aslant)); };
    CASES["swept/drum-pushed-through-plate"] = [] { return D(box(0, -5, 0, 20, 5, 4), brep_sweep::slide(cyl(2, {6, 0, -5}, {8, 0, 0}), Vector(0, 0, 16))); };
    CASES["swept/core-drill-pushed-aslant-through-plate"] = [] {
        V3 u{std::sin(PI / 6), 0, std::cos(PI / 6)}, foot{-18 * u.x, 0, 2 - 18 * u.z}, run{12 * u.x, 0, 12 * u.z};
        return D(box(-10, -10, 0, 10, 10, 4), brep_sweep::slide(D(cyl(2.5, foot, run), cyl(1.5, foot, run)), Vector(24 * u.x, 0, 24 * u.z)));
    };
    CASES["swept/drill-pushed-through-plate"] = [] {
        double shoulder = 6 + 2 / std::tan(59 * PI / 180);
        BRep drill = brep_sweep::revolve(brep_sweep::face(brep_sweep::polygon({Point(10, 0, 6), Point(12, 0, shoulder), Point(12, 0, 14), Point(10, 0, 14)})), Point(10, 0, 0), Z3);
        return D(box(0, -5, 0, 20, 5, 4), brep_sweep::slide(drill, Vector(0, 0, -20)));
    };
    CASES["swept/end-mill-slid-across-block"] = [] { return D(box(0, -5, 0, 20, 5, 10), brep_sweep::slide(cylz(2, -5, 0, 7, 15), Vector(30, 0, 0))); };
    CASES["swept/tilted-box-pushed-aslant-through-plate"] = [] {
        const Vector e1(2.0 / 3, 1.0 / 3, 2.0 / 3), e2(-2.0 / 3, 2.0 / 3, 1.0 / 3);
        BRep tilted = at(moved(BRep::create_box(4, 3, 2), Xform::from_axes(e1, e2, e1.cross(e2))), {-2, -1, -8});
        return D(box(-15, -15, 0, 15, 15, 4), brep_sweep::slide(tilted, Vector(4, 2, 18)));
    };
    CASES["swept/v-bit-engraving-stopped"] = [] { return D(box(0, -10, -10, 30, 10, 0), brep_sweep::slide(frustum(5, 0, {5, 0, 3}, {0, 0, -5}), Vector(15, 0, 0))); };
    CASES["swept/v-wheel-slid-across-block"] = [] {
        double h = 3 * std::tan(PI / 6);
        BRep wheel = brep_sweep::revolve(brep_sweep::face(brep_sweep::polygon({Point(-8, 0, 8), Point(-8, -h, 11), Point(-8, h, 11)})), Point(-8, 0, 14), Vector(0, 1, 0));
        return D(box(0, -5, 0, 20, 5, 10), brep_sweep::slide(wheel, Vector(36, 0, 0)));
    };
    CASES["swept/torus-slid-through-rod"] = [] {
        return D(cylz(5, 0, 0, 0, 20), brep_sweep::slide(torus(6, 2, {11.5, 0, -9}, {0, 1, 0}), Vector(0, 0, 38)));
    };
    CASES["swept/two-beads-slid-through-rod"] = [] {
        BRep wheel = U(torus(6, 2, {11.5, 0, -9}, {0, 1, 0}), torus(6, 1.5, {11.5, 1.5, -9}, {0, 1, 0}));
        return D(cylz(5, 0, 0, 0, 20), brep_sweep::slide(wheel, Vector(0, 0, 40)));
    };
    CASES["swept/ring-slid-flat-past-its-hole"] = [] { return brep_sweep::slide(torus(6, 2), Vector(15, 0, 0)); };
    CASES["swept/ring-slid-flat-short-of-its-hole"] = [] { return brep_sweep::slide(torus(6, 2), Vector(6, 0, 0)); };
    CASES["swept/ring-pushed-in-at-a-lean"] = [] {
        BRep ring = torus(3, 1, {0, 0, 4}, {std::sin(35 * PI / 180), 0, std::cos(35 * PI / 180)});
        return D(box(-8, -8, -8, 8, 8, 0), brep_sweep::slide(ring, Vector(0, 0, -8)));
    };
    CASES["swept/ring-pushed-in-past-its-fold"] = [] {
        BRep ring = torus(3, 1, {0, 0, 4}, {std::sin(65 * PI / 180), 0, std::cos(65 * PI / 180)});
        return D(box(-8, -8, -8, 8, 8, 0), brep_sweep::slide(ring, Vector(0, 0, -8)));
    };

    // a solid turned about the z axis
    auto ring_sector = [](double inner, double outer, double low, double high, double degrees) {
        return turned(xz_polygon({{inner, low}, {outer, low}, {outer, high}, {inner, high}}), degrees * PI / 180);
    };
    auto swung = [](const BRep& tool, double start, double stop) {
        return brep_sweep::turn(moved(tool, Xform::rotation_z(start * PI / 180)), O3, Z3, (stop - start) * PI / 180);
    };
    // a solid carried by the frame riding a spline: the kernel's own sweep, cut from the block
    const auto bezier = [](const std::vector<Point>& p) { return bspline(p, {1, 1, 1, 1}, {0, 1}, {4, 4}, 3); };
    CASES["swept/key-carried-along-a-spline"] = [=] {
        return D(box(-6, -6, -8, 36, 26, 0), brep_sweep::carry(box(-1.5, -0.8, -1.5, 1.5, 0.8, 2.5), bezier({O3, Point(10, 0, 0), Point(20, 20, 0), Point(30, 20, 0)}), Z3));
    };
    CASES["swept/bull-nose-along-a-looping-spline"] = [=] {
        const BRep mill = brep_sweep::revolve(brep_sweep::face({seg(xz(0, -1.5), xz(1.5, -1.5)), brep_sweep::arc(xz(1.5, -1.5), xz(1.5 + 0.5 * std::sqrt(0.5), -1 - 0.5 * std::sqrt(0.5)), xz(2, -1)),
                                                                seg(xz(2, -1), xz(2, 5)), seg(xz(2, 5), xz(0, 5)), seg(xz(0, 5), xz(0, -1.5))}), O3, Z3);
        return D(box(-10, -10, -8, 30, 25, 0), brep_sweep::carry(mill, bezier({O3, Point(30, 20, 0), Point(-10, 20, 0), Point(20, 0, 0)}), Z3));
    };
    CASES["swept/bull-nose-carried-along-a-spline"] = [=] {
        const BRep mill = brep_sweep::revolve(brep_sweep::face({seg(xz(0, 0), xz(1.5, 0)), brep_sweep::arc(xz(1.5, 0), xz(1.5 + 0.5 * std::sqrt(0.5), 0.5 - 0.5 * std::sqrt(0.5)), xz(2, 0.5)),
                                                                seg(xz(2, 0.5), xz(2, 3)), seg(xz(2, 3), xz(0, 3)), seg(xz(0, 3), xz(0, 0))}), O3, Z3);
        const BRep leaning = moved(moved(mill, Xform::rotation_y(PI / 6)), Xform::translation(0, 0, -1));
        return D(box(-6, -6, -8, 36, 26, 0), brep_sweep::carry(leaning, bezier({O3, Point(10, 0, 0), Point(20, 20, 0), Point(30, 20, 0)}), Z3));
    };
    CASES["swept/ring-carried-along-a-spline"] = [=] {
        return D(box(-6, -6, -8, 36, 26, 0), brep_sweep::carry(moved(moved(BRep::create_torus(1.5, 0.5), Xform::rotation_x(PI / 2)), Xform::translation(0, 0, 0.5)), bezier({O3, Point(10, 0, 0), Point(20, 20, 0), Point(30, 20, 0)}), Z3));
    };
    // a gear's tooth space cut by its mate's tooth: the tooth driven by the two turns at once, seen from the blank
    CASES["swept/hypoid-gear-cut-by-its-pinion"] = [] {
        const double r5 = std::sqrt(5.0), cone = 15 * r5, tan20 = std::tan(PI / 9);
        const Vector g(2 / r5, 0, 1 / r5), d(-1 / r5, 0, 2 / r5);
        const auto on = [&](double s, double u) { return Point(0, 0, 0) + g * s + d * u; };
        const BRep blank = brep_sweep::revolve(brep_sweep::face(brep_sweep::polygon({on(cone, -2), on(cone, 6), on(cone - 10, 6), on(cone - 10, -2 * (cone - 10) / cone)})), O3, Z3);
        const auto corner = [&](double u, double side, double far) {
            const Point p = Point(30, 0, 15) + d * u + Vector(0, 1, 0) * (side * (PI / 2 - u * tan20));
            return Point(p[0] * far / cone, p[1] * far / cone, p[2] * far / cone);
        };
        std::vector<Point> in, out;
        for (auto [u, side] : {std::pair{-2.5, -1.0}, std::pair{-2.5, 1.0}, std::pair{2.5, 1.0}, std::pair{2.5, -1.0}})
            in.push_back(corner(u, side, cone - 12)), out.push_back(corner(u, side, cone + 2));
        std::vector<BRep> sides{brep_sweep::face(brep_sweep::polygon(in)), brep_sweep::face(brep_sweep::polygon(out))};
        for (int i = 0; i < 4; ++i)
            sides.push_back(brep_sweep::face(brep_sweep::polygon({in[i], in[(i + 1) % 4], out[(i + 1) % 4], out[i]})));
        const BRep tooth = moved(brep_sew::solid(sides), Xform::rotation_z(std::asin(24 / (75 - 5 * r5))));
        const auto motion = [](double t) { return Xform::rotation_z(7 * t / 15) * Xform::translation(0, 12, 0) * Xform::rotation_x(t) * Xform::translation(0, -12, 0); };
        return D(blank, brep_sweep::drive(tooth, motion, -70 * PI / 180, 70 * PI / 180));
    };
    CASES["swept/tumbling-cube"] = [=] {
        const auto motion = [](double t) { return Xform::translation(0, 0.5, 0.5) * Xform::rotation_x(-t) * Xform::translation(0, -0.5, -0.5) * Xform::translation(2, 0, 0) * Xform::rotation_z(t / 4) * Xform::translation(-2, 0, 0); };
        return brep_sweep::drive(box(2.4, -0.6, 1.4, 3.6, 0.6, 2.6), motion, -75 * PI / 180, 75 * PI / 180);
    };
    CASES["swept/pin-swung-through-ring-sector"] = [=] { return D(ring_sector(8, 12, -1, 1, 60), swung(cyl(0.5, {6, 0, 0}, {5, 0, 0}), -140, 140)); };
    CASES["swept/bar-swung-partway-into-ring-sector"] = [=] {
        return D(ring_sector(8, 12, -1, 1, 60), swung(box(10, -0.5, -0.6, 11, 0.5, 0.6), -140, 30));
    };
    CASES["swept/bar-turned-facing-the-axis"] = [=] {
        const double lean = 20 * PI / 180;
        const Vector u(std::cos(lean), 0, -std::sin(lean)), along(std::sin(lean), 0, std::cos(lean));
        BRep bar = at(moved(BRep::create_box(3, 4, 6), Xform::from_axes(u, Vector(0, 1, 0), along)), {10 + 1.5 * u[0], 0, 1.5 * u[2]});
        return D(ring_sector(8, 12, -1, 1, 60), swung(bar, -140, 140));
    };
    CASES["swept/drum-swung-partway-into-ring-sector"] = [=] { return D(ring_sector(8, 12, -1, 1, 60), swung(cylz(1, 10, 0, -0.5, 0.5), -140, 30)); };
    CASES["swept/end-mill-turned-about-a-line-through-its-end"] = [=] { return D(box(-10, -10, -5, 10, 10, 0), swung(cylz(3, 1.5, 0, -2, 4), 0, 120)); };
    CASES["swept/coin-turned-about-a-line-through-its-rim"] = [=] { return swung(cyl(2, {2, 0, 0}, {0, 0.5, 0}), 0, 90); };
    CASES["swept/rod-spun-about-a-line-through-it"] = [=] { return swung(cyl(0.5, {-3, 0, 0}, {8, 0, 0}), 0, 120); };
    CASES["swept/ring-lying-flat-turned-whole"] = [] { return brep_sweep::turn(torus(3, 1, {8, 0, 0}), O3, Z3, 2 * PI); };
    CASES["swept/v-wheel-turned-once-round-rod"] = [] {
        const double a = 20 * PI / 180, d = 2.5 * std::tan(PI / 6);
        const Vector along(0, std::sin(a), std::cos(a));
        BRep wheel = brep_sweep::revolve(brep_sweep::face(brep_sweep::polygon({Point(4, 0, 10), Point(6.5, -d * along[1], 10 - d * along[2]), Point(6.5, d * along[1], 10 + d * along[2])})),
                                         Point(14, 0, 10), along);
        return D(cylz(5, 0, 0, 0, 20), brep_sweep::turn(wheel, O3, Z3, 2 * PI));
    };
    CASES["swept/ball-swung-across-its-own-center-line"] = [=] { return swung(ball(2, {1, 0, 0}), 0, 120); };
    CASES["swept/ball-swung-groove"] = [=] { return D(box(-6, -6, -8, 18, 18, 0), swung(ball(3, {12, 0, 0}, {0, 1, 0}), 0, 90)); };
    CASES["swept/square-bar-on-its-edge-swung"] = [=] { return swung(prism({{4, 0}, {6, 2}, {8, 0}, {6, -2}}, 0, 3), 0, 90); };

    // a solid screwed about an axis
    auto screwed = [](const BRep& tool, const Point& origin, const Vector& axis, double pitch, double start, double stop) {
        const Vector w = axis.normalized();
        const double a0 = start * PI / 180;
        const Xform place = Xform::translation(w[0] * pitch * start / 360, w[1] * pitch * start / 360, w[2] * pitch * start / 360)
            * (Xform::translation(origin[0], origin[1], origin[2]) * (Xform::rotation(w, a0) * Xform::translation(-origin[0], -origin[1], -origin[2])));
        return brep_sweep::screw(moved(tool, place), origin, w, pitch, (stop - start) * PI / 180);
    };
    CASES["swept/tetrahedron-screwed"] = [=] {
        const Point a(5, 1, 1), b(5, -1, -1), c(3, 1, -1), d(3, -1, 1);
        const BRep tet = brep_sew::solid({brep_sweep::face(brep_sweep::polygon({a, b, c})), brep_sweep::face(brep_sweep::polygon({a, d, b})),
                                          brep_sweep::face(brep_sweep::polygon({a, c, d})), brep_sweep::face(brep_sweep::polygon({b, d, c}))});
        return screwed(tet, O3, Z3, 5, 0, 540);
    };
    CASES["swept/box-screwed-inside-a-rod"] = [=] { return D(cylz(5, 0, 0, 0, 20), screwed(box(2.5, -0.5, 2, 3.5, 0.5, 3), O3, Z3, 4, 0, 720)); };
    CASES["swept/box-screwed-inside-a-tilted-rod"] = [=] {
        const Vector u(2.0 / 3, -2.0 / 3, 1.0 / 3), v(2.0 / 3, 1.0 / 3, -2.0 / 3), w(1.0 / 3, 2.0 / 3, 2.0 / 3);
        const Xform frame = Xform::from_axes(u, v, w);
        const BRep rod = cyl(5, {0, 0, 0}, {20 * w[0], 20 * w[1], 20 * w[2]});
        const BRep tool = moved(box(2.5, -0.5, 2, 3.5, 0.5, 3), frame);
        return D(rod, screwed(tool, O3, w, 4, 0, 720));
    };
    CASES["scale/box-screwed-inside-a-rod-a-hundred-times-larger"] = [=] {
        return D(cylz(500, 0, 0, 0, 2000), screwed(box(250, -50, 200, 350, 50, 300), O3, Z3, 400, 0, 720));
    };
    CASES["swept/ball-thread-groove"] = [] { return D(cylz(5, 0, 0, 0, 20), brep_sweep::screw(ball(1, {5, 0, -2}), O3, Z3, 4, 12 * PI)); };
    CASES["swept/square-bar-screwed-partway-up-rod"] = [=] { return D(cylz(5, 0, 0, 0, 20), screwed(box(4, -8, -1, 12, 8, 1), O3, Z3, 6, -120, 600)); };
    CASES["swept/square-bar-screwed-through-rod"] = [=] { return D(cylz(5, 0, 0, 0, 20), screwed(box(4, -8, -1, 12, 8, 1), O3, Z3, 6, -90, 1350)); };
    CASES["swept/square-thread-with-a-run-out"] = [=] {
        BRep cut = D(cylz(5, 0, 0, 0, 20), screwed(box(4, -8, -1, 12, 8, 1), O3, Z3, 6, -90, 900));
        return D(cut, brep_sweep::slide(box(-12, -8, 14, -4, 8, 16), Vector(-3, 0, 0)));
    };
    CASES["swept/spheroid-wheel-screwed-through-rod"] = [=] {
        const double h = std::atan(2 * PI * 4.75 / 30);
        const Point c(10.5, 0, 0);
        const Vector along(0, std::cos(h), -std::sin(h));
        BRep wheel = brep_sweep::revolve(brep_sweep::face({Curve::ellipse(c, Vector(1, 0, 0), along, 6.0, 1.5, -PI / 2, PI / 2), Curve::line(c + along * 1.5, c - along * 1.5)}), c, along);
        return D(cylz(5, 0, 0, 0, 20), screwed(wheel, O3, Z3, 30, -90, 330));
    };
    CASES["swept/short-bar-screwed-through-rod"] = [=] { return D(cylz(5, 0, 0, 0, 20), screwed(box(4, -1.5, -1, 12, 1.5, 1), O3, Z3, 6, -90, 1350)); };
    CASES["swept/fine-thread-with-sharp-crests"] = [=] { return D(cylz(5, 0, 0, 0, 20), screwed(box(4.5, -8, -0.45, 12, 8, 0.45), O3, Z3, 1, -180, 7380)); };
    CASES["swept/ball-end-mill-screwed-across-ring-sector"] = [=] {
        const double s = std::sqrt(0.5);
        const BRep mill = brep_sweep::revolve(brep_sweep::face({brep_sweep::arc(xz(10, -1), xz(10 + s, -s), xz(11, 0)), seg(xz(11, 0), xz(11, 3)),
                                                                seg(xz(11, 3), xz(10, 3)), seg(xz(10, 3), xz(10, -1))}),
                                              Point(10, 0, 0), Z3);
        return D(moved(ring_sector(8, 12, -2, 2, 60), Xform::rotation_z(-PI / 6)), screwed(mill, O3, Z3, 3, -60, 60));
    };
    CASES["swept/drum-screwed-across-ring-sector"] = [=] { return D(ring_sector(8, 12, -1, 1, 60), screwed(cylz(1, 10, 0, -0.5, 0.5), O3, Z3, 0.5, -140, 140)); };
    CASES["swept/frustum-screwed-across-ring-sector"] = [=] {
        return D(ring_sector(8, 12, -1, 1, 60), screwed(frustum(0.4, 1, {10, 0, -0.6}, {0, 0, 2}), O3, Z3, 2, -140, 140));
    };
    CASES["swept/ball-screwed-round-a-tight-helix"] = [] { return brep_sweep::screw(ball(2, {1.5, 0, 0}), O3, Z3, 3, 4 * PI); };
    CASES["swept/ball-screwed-round-a-tight-helix-on-a-tilted-axis"] = [] {
        const Vector w(1.0 / 3, 2.0 / 3, 2.0 / 3);
        return brep_sweep::screw(ball(2, {1, -1, 0.5}), O3, w, 3, 4 * PI);
    };
    CASES["scale/ball-screwed-round-a-tight-helix-ten-times-larger"] = [] { return brep_sweep::screw(ball(20, {15, 0, 0}), O3, Z3, 30, 4 * PI); };

    // swept1: solid turn, cone, ellipsoid, canal, turn_slide
    auto bull_nose = [](double x, double y, double z0, double z1, double r_cyl, double r_corner) {
        const double rf = r_cyl - r_corner, zc = z0 + r_corner, s = r_corner / std::sqrt(2.0);
        auto p = [y](double u, double z) { return Point(u, y, z); };
        return brep_sweep::revolve(brep_sweep::face({seg(p(x, z0), p(x + rf, z0)), brep_sweep::arc(p(x + rf, z0), p(x + rf + s, zc - s), p(x + r_cyl, zc)),
                                                     seg(p(x + r_cyl, zc), p(x + r_cyl, z1)), seg(p(x + r_cyl, z1), p(x, z1)), seg(p(x, z1), p(x, z0))}),
                                   Point(x, y, 0), Z3);
    };
    CASES["swept/half-drum-swung-partway-into-ring-sector"] = [=] {
        BRep half = brep_sweep::extrude(brep_sweep::face({brep_sweep::arc(Point(9, 0, -0.5), Point(10, -1, -0.5), Point(11, 0, -0.5)),
                                                          seg(Point(11, 0, -0.5), Point(9, 0, -0.5))}),
                                        Vector(0, 0, 1));
        return D(ring_sector(8, 12, -1, 1, 60), swung(half, -140, 30));
    };
    CASES["swept/domed-mill-swung-partway-into-ring-sector"] = [=] {
        const Point p0 = xz(10, -0.8), pm = xz(10 + 2 * std::sin(PI / 12), 1.2 - 2 * std::cos(PI / 12)), p1 = xz(11, 1.2 - std::sqrt(3.0));
        BRep mill = brep_sweep::revolve(brep_sweep::face({brep_sweep::arc(p0, pm, p1), seg(p1, xz(11, 3)), seg(xz(11, 3), xz(10, 3)), seg(xz(10, 3), p0)}),
                                        Point(10, 0, 0), Z3);
        return D(ring_sector(8, 12, -1, 1, 60), swung(mill, -140, 30));
    };
    CASES["swept/drill-swung-partway-into-ring-sector"] = [=] {
        const double sh = -0.8 + 1.0 / std::tan(59 * PI / 180);
        BRep drill = brep_sweep::revolve(brep_sweep::face(xz_polygon({{10, -0.8}, {11, sh}, {11, 3}, {10, 3}})), Point(10, 0, 0), Z3);
        return D(ring_sector(8, 12, -1, 1, 60), swung(drill, -140, 30));
    };
    CASES["swept/bull-nose-swung-partway-into-ring-sector"] = [=] {
        return D(ring_sector(8, 12, -1, 1, 60), swung(bull_nose(10, 0, -0.5, 0.5, 1.0, 0.3), -140, 30));
    };
    CASES["swept/flat-ring-swung-partway-into-ring-sector"] = [=] {
        return D(ring_sector(8, 12, -1, 1, 60), swung(torus(1.0, 0.4, {10, 0, 0}), -140, 30));
    };
    CASES["swept/bull-nose-along-line-arc-line"] = [=] {
        const double s = 10.0 / std::sqrt(2.0);
        const std::vector<Curve> path{seg(O3, Point(20, 0, 0)), brep_sweep::arc(Point(20, 0, 0), Point(20 + s, 10 - s, 0), Point(30, 10, 0)),
                                      seg(Point(30, 10, 0), Point(30, 30, 0))};
        return D(box(-10, -10, -10, 40, 40, 0), brep_sweep::along_solid(bull_nose(0, 0, -1.5, 5.0, 2.0, 0.5), path));
    };
    CASES["swept/bar-end-turned-into-a-floor"] = [=] {
        const double lean = 20 * PI / 180, twist = 5 * PI / 180;
        const Vector u(std::cos(lean), 0, -std::sin(lean)), v(0, 1, 0), n(std::sin(lean), 0, std::cos(lean));
        const Vector e1 = u * std::cos(twist) + v * std::sin(twist), e2 = v * std::cos(twist) - u * std::sin(twist);
        const Point p0(10, 0, 0);
        BRep bar = brep_sweep::extrude(brep_sweep::face(brep_sweep::polygon({p0 - e2 * 2, p0 + e1 * 3 - e2 * 2, p0 + e1 * 3 + e2 * 2, p0 + e2 * 2})), n * 3);
        return D(ring_sector(8, 12, -1, 1, 60), swung(bar, -140, 140));
    };
    CASES["swept/creased-bar-turned-through-ring-sector"] = [=] {
        const double lean = 20 * PI / 180, t2 = std::tan(2 * PI / 180);
        const Vector u(1, 0, 0), v(0, std::cos(lean), -std::sin(lean)), n(0, std::sin(lean), std::cos(lean));
        auto ring_pts = [&](double h) {
            const double d = std::abs(h) * t2, a0 = 10 + d, a1 = 13 - d, b1 = 2 - d;
            auto pt = [&](double a, double b) { return Point(0, 0, 0) + u * a + v * b + n * h; };
            return std::array<Point, 4>{pt(a0, -b1), pt(a1, -b1), pt(a1, b1), pt(a0, b1)};
        };
        const auto lo = ring_pts(-4), mid = ring_pts(0), hi = ring_pts(4);
        std::vector<BRep> faces{brep_sweep::face(brep_sweep::polygon({lo[0], lo[3], lo[2], lo[1]})),
                                brep_sweep::face(brep_sweep::polygon({hi[0], hi[1], hi[2], hi[3]}))};
        for (int i = 0; i < 4; ++i) {
            const int j = (i + 1) % 4;
            faces.push_back(brep_sweep::face(brep_sweep::polygon({lo[i], lo[j], mid[j], mid[i]})));
            faces.push_back(brep_sweep::face(brep_sweep::polygon({mid[i], mid[j], hi[j], hi[i]})));
        }
        return D(ring_sector(8, 12, -1, 1, 60), swung(brep_sew::solid(faces), -140, 140));
    };
    CASES["swept/cube-spun-on-its-diagonal-inside-a-block"] = [] {
        return D(box(-3, -3, -3, 3, 3, 3), brep_sweep::turn(box(-1, -1, -1, 1, 1, 1), Point(-1, -1, -1), Vector(1, 1, 1), 2 * PI));
    };
    auto cone_spun = [](double k) {
        const V3 w{std::cos(30 * PI / 180), 0, std::sin(30 * PI / 180)};
        BRep cone = frustum(7 * k * std::tan(25 * PI / 180), 0, {5 * k * w.x, 0, 5 * k * w.z}, {-7 * k * w.x, 0, -7 * k * w.z});
        return brep_sweep::turn(cone, O3, Z3, 150 * PI / 180);
    };
    CASES["swept/cone-spun-about-a-line-through-it"] = [=] { return cone_spun(1); };
    CASES["scale/cone-spun-about-a-line-through-it-ten-times-larger"] = [=] { return cone_spun(10); };
    CASES["swept/ball-along-spline-groove"] = [] {
        const Curve bez(NurbsCurve::create(false, 3, {Point(0, 0, 0), Point(10, 0, 0), Point(20, 20, 0), Point(30, 20, 0)}));
        return D(box(-6, -6, -8, 36, 26, 0), brep_sweep::along_solid(ball(3, {0, 0, 0}), {bez}));
    };
    CASES["swept/ball-turned-while-slid"] = [] {
        return brep_sweep::turn_slide(ball(1, {5, 0, 0}), O3, Z3, PI, Vector(25, 0, 0));
    };
    CASES["swept/ellipsoid-pushed-aslant-through-plate"] = [] {
        return D(box(-15, -15, 0, 15, 15, 4), brep_sweep::slide(at(scaled(BRep::create_sphere(1), 3, 2, 1.5), {-2, -1.5, -4}), Vector(4, 3, 12)));
    };

    // fx-gears: brep_sweep::generate
    CASES["swept/square-on-a-planet-carrier"] = [] {
        return brep_sweep::generate(box(4, -1, 0, 6, 1, 2), [](double t) { return Xform::rotation_z(t) * Xform::translation(5, 0, 0) * Xform::rotation_z(-3 * t) * Xform::translation(-5, 0, 0); }, 0, 2 * PI);
    };
    CASES["swept/plus-cut-wheel"] = [] {
        BRep plus = prism({{4, -4}, {30, -4}, {30, 4}, {4, 4}, {4, 30}, {-4, 30}, {-4, 4}, {-30, 4}, {-30, -4}, {-4, -4}, {-4, -30}, {4, -30}}, -10, 0);
        auto seen = [](double t) { return Xform::translation(-50, 0, 0) * Xform::rotation_z(2 * t / 3) * Xform::translation(50, 0, 0) * Xform::rotation_z(t); };
        return D(cylz(40, -50, 0, -8, -2), brep_sweep::generate(plus, seen, 0, 3 * PI));
    };
    CASES["swept/rack-cut-tooth-space"] = [] {
        BRep tooth = moved(prism({{18, -0.842856}, {24, -3.026666}, {24, 3.026666}, {18, 0.842856}}, -8, 2), Xform::rotation_x(PI / 2));
        auto rolled = [](double t) { return Xform::rotation_y(t) * Xform::translation(0, 0, 20 * t); };
        return D(cyl(22, {0, 0, 0}, {0, 6, 0}), brep_sweep::generate(tooth, rolled, -PI / 3, PI / 3));
    };
    CASES["swept/square-thread-at-a-growing-lead"] = [] {
        BRep bar = I(box(4, -8, -1, 12, 8, 1), cylz(6, 0, 0, -2, 2));
        auto risen = [](double t) { return Xform::translation(0, 0, 6 * t / (2 * PI) + 0.3 * t * t / (4 * PI * PI)) * Xform::rotation_z(t); };
        return D(cylz(5, 0, 0, 0, 20), brep_sweep::generate(bar, risen, -PI / 2, 7 * PI));
    };
    CASES["swept/straight-bevel-gear-cut-by-its-pinion"] = [] {
        const double q = std::sqrt(5.0), far = 15 * q, lean = std::tan(PI / 9);
        auto on = [&](double s, double u, double w = 0) { return Point((2 * s - u) / q, w, (s + 2 * u) / q); };
        auto rz = [&](double s, double u) { return std::array<double, 2>{(2 * s - u) / q, (s + 2 * u) / q}; };
        BRep blank = turned(xz_polygon({rz(far, -2), rz(far, 6), rz(far - 10, 6), rz(far - 10, -2 * (far - 10) / far)}));
        std::vector<Point> inner_sec, outer_sec;
        for (auto [u, side] : {std::pair{2.5, -1.0}, {2.5, 1.0}, {-2.5, 1.0}, {-2.5, -1.0}}) {
            Point p = on(far, u, side * (PI / 2 - u * lean));
            const double ri = (far - 12) / far, ro = (far + 2) / far;
            inner_sec.push_back(Point(ri * p[0], ri * p[1], ri * p[2]));
            outer_sec.push_back(Point(ro * p[0], ro * p[1], ro * p[2]));
        }
        BRep tooth = brep_sweep::loft(brep_sweep::polygon(inner_sec), brep_sweep::polygon(outer_sec));
        return D(blank, brep_sweep::generate_within(tooth, [](double t) { return Xform::rotation_z(t / 2) * Xform::rotation_x(t); }, -PI / 3, PI / 3, O3, far - 11, far + 1.5));
    };
    // fx-hobbing: brep_sweep::hob, a worm's thread of module 2 turning 30 times to the gear's once
    const auto hobbed = [](const BRep& blank, Point worm, double from, double to, double pitch, double taper) {
        return brep_sweep::hob(blank, O3, Z3, 30, worm, Vector(1, 0, 0), from, to, 2 * PI, pitch, PI, 2.5, 2.5, PI / 9, taper);
    };
    CASES["swept/worm-wheel-hobbed-by-its-worm"] = [=] { return hobbed(cylz(32, 0, 0, -6, 6), Point(0, 40, 0), -20, 20, 10, 0); };
    CASES["swept/helicon-face-gear-hobbed-by-its-worm"] = [=] { return hobbed(turned(xz_polygon({{40, -6}, {52, -6}, {52, 2}, {40, 2}})), Point(0, 30, 10), 0, 52, 10, 0); };
    CASES["swept/spiroid-face-gear-hobbed-by-its-worm"] = [=] { return hobbed(turned(xz_polygon({{40, -9}, {52, -9}, {52, -1.7}, {40, -0.3}})), Point(0, 30, 6), 0, 52, 6, PI / 36); };

    // fx-tumbling: brep_sweep::tumble
    auto tumbled = [](double cx, double cz, double tube, double rate, double seen, double l, double a, double h, double roll) {
        l *= PI / 180, a *= PI / 180;
        return brep_sweep::tumble(torus(1, tube, {cx, 0, cz}), Point(2, 0, 0), Z3, rate, Point(0, h * std::cos(l), h * std::sin(l)), Vector(std::cos(a), std::sin(a) * std::cos(l), std::sin(a) * std::sin(l)), seen, -roll * PI / 180, roll * PI / 180);
    };
    CASES["swept/tumbling-torus"] = [=] { return tumbled(3, 2, 0.5, 0.25, -1, 45, 0, std::sqrt(0.5), 75); };
    CASES["swept/tumbling-torus-thin"] = [=] { return tumbled(3, 2, 0.015, 0.25, -1, 45, 0, std::sqrt(0.5), 75); };
    CASES["swept/tumbling-torus-half-turn"] = [=] { return tumbled(3, 2, 0.16, 0.375, -1, 30, 20, 0.7071, 90); };
    CASES["swept/tumbling-torus-full-turn"] = [=] { return tumbled(3, 2, 0.16, 0.375, -1, 30, 20, 0.7071, 180); };
    CASES["swept/tumbling-torus-near-orthogonal"] = [=] { return tumbled(2.02, 1, 0.08, 1.01, -1, 1, 89, 0, 180); };
    CASES["swept/tumbling-torus-near-orthogonal-thick"] = [=] { return tumbled(2.02, 1, 0.16, 1.01, -1, 1, 89, 0, 180); };
    auto crossed = [=](double seen) { return tumbled(3, 2, 0.22, 0.7, seen, 45, 20, 0.7071, 100); };
    CASES["swept/tumbling-torus-crossed-forward"] = [=] { return crossed(-1); };
    CASES["swept/tumbling-torus-crossed-reverse"] = [=] { return crossed(1); };
    CASES["swept/tumbling-torus-crossed-union"] = [=] { return U(crossed(-1), crossed(1)); };
    CASES["swept/tumbling-torus-crossed-intersection"] = [=] { return I(crossed(-1), crossed(1)); };
    CASES["swept/tumbling-torus-crossed-difference"] = [=] { return D(crossed(-1), crossed(1)); };

    // fx-char_twist: brep_sweep_char & screw_within
    auto screwed_within = [](const BRep& tool, double pitch, double start, double stop, double reach) {
        const Xform place = Xform::translation(0, 0, pitch * start / 360) * Xform::rotation_z(start * PI / 180);
        return brep_sweep::screw_within(moved(tool, place), O3, Z3, pitch, (stop - start) * PI / 180, reach);
    };
    CASES["swept/bull-nose-pushed-in-at-a-lean"] = [] {
        const double h = 0.5 * std::sqrt(0.5);
        BRep mill = turned({seg(xz(0, 0), xz(1.5, 0)), brep_sweep::arc(xz(1.5, 0), xz(1.5 + h, 0.5 - h), xz(2, 0.5)), seg(xz(2, 0.5), xz(2, 3)), seg(xz(2, 3), xz(0, 3)), seg(xz(0, 3), xz(0, 0))});
        mill = at(moved(mill, z_to({std::sin(PI / 6), 0, std::cos(PI / 6)})), {0, 0, 4});
        return D(box(-8, -8, -8, 8, 8, 0), brep_sweep::slide(mill, Vector(0, 0, -8)));
    };
    CASES["swept/coil-spring-pushed-aslant-through-plate"] = [] {
        return D(box(-15, -15, 0, 15, 15, 4), brep_sweep::slide_within(brep_sweep::screw(ball(0.4, {2, 0, -12}), O3, Z3, 1.5, 6 * PI), Vector(3, 1, 18), O3, Z3, 0, 4));
    };
    CASES["swept/ball-on-a-leaning-stem-swung-partway"] = [=] {
        const double lean = 20 * PI / 180;
        const V3 up{0, std::sin(lean), std::cos(lean)};
        return D(ring_sector(8, 12, -1, 1, 60), U(swung(ball(0.8, {10, 0, 0}, up), -140, 30), swung(cyl(0.4, {10, 0, 0}, {3 * up.x, 3 * up.y, 3 * up.z}), -140, 30)));
    };
    CASES["swept/drum-leaning-across-a-turn"] = [=] {
        const double lean = 25 * PI / 180, sx = 1.5 * std::sin(lean), sz = 1.5 * std::cos(lean);
        return D(D(cylz(8, 0, 0, -2.5, 2.5), cylz(3, 0, 0, -3, 3)), swung(cyl(1, {5 - sx, 1.2, -sz}, {2 * sx, 0, 2 * sz}), 0, 100));
    };
    CASES["swept/drum-leaning-to-a-screw"] = [=] {
        const double lean = 25 * PI / 180, sy = 1.5 * std::sin(lean), sz = 1.5 * std::cos(lean);
        return D(ring_sector(8, 12, -1, 1, 60), screwed(cyl(0.8, {10, -sy, -sz}, {0, 2 * sy, 2 * sz}), O3, Z3, 1, -140, 140));
    };
    CASES["swept/drum-end-screwed-through-rod"] = [=] { return D(cylz(5, 0, 0, 0, 20), screwed_within(cyl(1.2, {4, 0, 0}, {8, 0, 0}), 6, -90, 1350, 6)); };
    CASES["swept/cone-point-screwed-through-rod"] = [=] {
        return D(cylz(5, 0, 0, 0, 20), screwed_within(frustum(8 * std::tan(PI / 6), 0, {12, 0, 0}, {-8, 0, 0}), 6, -90, 1350, 6));
    };
    CASES["swept/drafted-slot-screwed-through-rod"] = [=] {
        const auto slot = [](double x, double r) {
            return std::vector<Curve>{seg(Point(x, -1.5, r), Point(x, 1.5, r)), brep_sweep::arc(Point(x, 1.5, r), Point(x, 1.5 + r, 0), Point(x, 1.5, -r)),
                                      seg(Point(x, 1.5, -r), Point(x, -1.5, -r)), brep_sweep::arc(Point(x, -1.5, -r), Point(x, -1.5 - r, 0), Point(x, -1.5, r))};
        };
        return D(cylz(5, 0, 0, 0, 20), screwed_within(brep_sweep::loft(slot(4, 1 - 8 * std::tan(PI / 60)), slot(12, 1)), 6, -90, 1350, 6));
    };
    const auto spline_bar = [=](double k) {
        const BRep section = brep_sweep::face({Curve(NurbsCurve::create(true, 3, {Point(3.5 * k, -8 * k, 0), Point(4.5 * k, -8 * k, -1.5 * k), Point(8 * k, -8 * k, -1.5 * k), Point(12 * k, -8 * k, -k),
                                                                                  Point(12 * k, -8 * k, k), Point(8 * k, -8 * k, 1.5 * k), Point(4.5 * k, -8 * k, 1.5 * k)}))});
        return D(cylz(5 * k, 0, 0, 0, 20 * k), screwed_within(brep_sweep::extrude(section, Vector(0, 16 * k, 0)), 6 * k, -90, 1350, 5.5 * k));
    };
    CASES["swept/spline-bar-screwed-through-rod"] = [=] { return spline_bar(1); };
    CASES["scale/spline-bar-screwed-through-rod-ten-times-larger"] = [=] { return spline_bar(10); };
    const auto torus_screwed = [=](const Xform& frame, const Vector& w) {
        const double h = std::atan(2 * PI * 5.5 / 30);
        const BRep wheel = moved(torus(6, 2, {11.5, 0, 0}, {0, std::cos(h), -std::sin(h)}), frame * (Xform::translation(0, 0, -9) * Xform::rotation_z(-108 * PI / 180)));
        return D(cyl(5, {0, 0, 0}, {20 * w[0], 20 * w[1], 20 * w[2]}), brep_sweep::screw_within(wheel, O3, w, 30, 456 * PI / 180, 5.5));
    };
    CASES["swept/torus-screwed-through-rod"] = [=] { return torus_screwed(Xform::identity(), Z3); };
    CASES["swept/torus-screwed-through-a-tilted-rod"] = [=] {
        const Vector u(2.0 / 3, -2.0 / 3, 1.0 / 3), v(2.0 / 3, 1.0 / 3, -2.0 / 3), w(1.0 / 3, 2.0 / 3, 2.0 / 3);
        return torus_screwed(Xform::from_axes(u, v, w), w);
    };
    CASES["swept/v-wheel-screwed-through-rod"] = [=] {
        const double h = std::atan(2 * PI * 4.5 / 30), half = 2.5 * std::tan(PI / 6);
        const Vector along(0, std::cos(h), -std::sin(h));
        const BRep wheel = brep_sweep::revolve(brep_sweep::face(brep_sweep::polygon({Point(4, 0, 0), Point(6.5, 0, 0) + along * half, Point(6.5, 0, 0) - along * half})), Point(14, 0, 0), along);
        return D(cylz(5, 0, 0, 0, 20), screwed_within(wheel, 30, -144, 384, 5.5));
    };
    CASES["swept/torus-turned-across-block"] = [=] {
        const double lean = 25 * PI / 180;
        const BRep cutter = moved(torus(2.5, 2, {5, 0, 0}, {0, std::sin(lean), std::cos(lean)}), Xform::rotation_z(-140 * PI / 180));
        return D(ring_sector(8, 12, -1, 1, 60), brep_sweep::turn_within(cutter, O3, Z3, 280 * PI / 180, 7.5, 12.5));
    };

    CASES["parts/turned-shaft"] = [] {
        double h = 4 / std::sqrt(2.0);
        return turned({seg(xz(0, 0), xz(20, 0)), seg(xz(20, 0), xz(20, 60)), seg(xz(20, 60), xz(16, 60)), brep_sweep::arc(xz(16, 60), xz(16 - h, 64 - h), xz(12, 64)),
                       seg(xz(12, 64), xz(12, 160)), seg(xz(12, 160), xz(0, 160)), seg(xz(0, 160), xz(0, 0))});
    };
    CASES["parts/shelf-bracket"] = [] {
        double h = 8 / std::sqrt(2.0);
        auto p = [](double x, double z) { return Point(x, -5, z); };
        return brep_sweep::extrude(brep_sweep::face({seg(p(0, 0), p(20, 0)), seg(p(20, 0), p(20, 92)), brep_sweep::arc(p(20, 92), p(28 - h, 92 + h), p(28, 100)),
                                                     seg(p(28, 100), p(100, 100)), seg(p(100, 100), p(100, 120)), seg(p(100, 120), p(0, 120)), seg(p(0, 120), p(0, 0))}),
                                   Vector(0, 10, 0));
    };
    CASES["parts/v-belt-pulley"] = [] {
        BRep body = turned(xz_polygon({{6, -14}, {12, -14}, {12, -9}, {28, -9}, {28, 9}, {12, 9}, {12, 14}, {6, 14}}));
        return D(body, turned(xz_polygon({{22, 0}, {29, -5}, {29, 5}})));
    };
    CASES["tangent/ball-in-a-paraboloid-cup"] = [] { return U(paraboloid(2.5, 5), ball(5, {0, 0, 5})); };
    CASES["tangent/paraboloid-tip-a-ten-thousandth-high"] = [] { return I(paraboloid(2, 8), halfspace({0, 0, 1e-4}, {0, 0, -1}, 40)); };
    CASES["tangent/paraboloid-tip-on-face"] = [] { return U(box(-10, -10, 0, 10, 10, 10), paraboloid(2, 12.5)); };
    CASES["boolean/elbow-tighter-than-its-tube"] = [] {
        // the disk about (0, 0, 18) in the plane x = 0, cut at the axis of the turn, turned a quarter about +y
        double h = std::sqrt(20.0 * 20 - 18 * 18);
        BRep disk = brep_sweep::face({brep_sweep::arc(Point(0, h, 0), Point(0, 0, 38), Point(0, -h, 0)), seg(Point(0, -h, 0), Point(0, h, 0))});
        BRep turn = brep_sweep::revolve(disk, O3, Vector(0, 1, 0), PI / 2);
        return U(U(turn, cyl(20, {-40, 0, 18}, {40, 0, 0})), cyl(20, {18, 0, -40}, {0, 0, 40}));
    };

    // extrude and revolve up to a face
    CASES["feature/pad-down-to-cylinder"] = [] {
        BRep body = cyl(10, {-20, 0, 0}, {40, 0, 0});
        BRep sq = brep_sweep::face(brep_sweep::polygon({Point(-3, -3, 15), Point(3, -3, 15), Point(3, 3, 15), Point(-3, 3, 15)}));
        return U(body, brep_sweep::extrude_to(sq, Vector(0, 0, -1), body));
    };
    CASES["feature/post-up-to-dome"] = [] {
        BRep shell = D(I(ball(20, {0, 0, 0}), box(-21, -21, 0, 21, 21, 21)), ball(18, {0, 0, 0}));
        BRep dome = U(cylz(20, 0, 0, -2, 0), shell);
        return U(dome, brep_sweep::extrude_to(brep_sweep::face({ring(3, 0)}), Vector(0, 0, 1), dome));
    };
    CASES["feature/rib-revolved-to-a-stop"] = [] {
        BRep stop = moved(turned(xz_polygon({{0, 0}, {25, 0}, {25, 10}, {0, 10}}), PI / 12), Xform::rotation_z(2 * PI / 3));
        BRep base = U(cylz(10, 0, 0, 0, 10), stop);
        return U(base, brep_sweep::revolve_to(brep_sweep::face(xz_polygon({{5, 0}, {20, 0}, {20, 4}, {5, 4}})), O3, Z3, base));
    };
    CASES["feature/hole-through-the-upper-arm"] = [] {
        BRep bracket = moved(brep_sweep::extrude(brep_sweep::face(xz_polygon({{0, 0}, {40, 0}, {40, 6}, {6, 6}, {6, 24}, {40, 24}, {40, 30}, {0, 30}})), Vector(0, 20, 0)),
                             Xform::translation(0, -10, 0));
        BRep hole = brep_sweep::face({Curve::circle(Point(28, 0, 30), Vector(1, 0, 0), Vector(0, 1, 0), 4)});
        return D(bracket, brep_sweep::extrude_to(hole, Vector(0, 0, -1), bracket));
    };
}

// ─────────────────────────────── chamfer ───────────────────────────────

using brep_chamfer::Corner;
static const Surface::Kind PLANE = Surface::Kind::Plane, CYLINDER = Surface::Kind::Cylinder, CONE = Surface::Kind::Cone, SPHERE = Surface::Kind::Sphere;

static int edge_at(const BRep& b, V3 p) { return brep_edge_frame::edge_at(b, Point(p.x, p.y, p.z)); }

// The face of an edge on a surface of a kind (and, for one of two spheres, about a centre).
static int face_of(const BRep& b, int edge, Surface::Kind kind, const Point* centre = nullptr) {
    for (const BRepRef& f : b.edge_faces(edge)) {
        const Surface& s = b.m_surfaces[b.m_faces[f.index].surface_index];
        if (s.kind() == kind && (!centre || s.origin().distance(*centre) < 1e-7)) return f.index;
    }
    throw std::runtime_error("the edge has no face of the kind asked for");
}

// The edge through p chamfered: `first` on its face of a kind, `second` on the other, or at that angle from the first.
static BRep chamfered(const BRep& b, V3 p, Surface::Kind kind, double first, double second, bool angle = false, const Point* centre = nullptr) {
    int e = edge_at(b, p);
    return brep_chamfer::chamfer(b, {{e, first, angle ? second * PI / 180 : second, face_of(b, e, kind, centre), angle}});
}

static BRep chamfered_all(const BRep& b, double d, Corner corner) {
    std::vector<brep_chamfer::Edge> edges;
    for (int e = 0; e < b.edge_count(); ++e) edges.push_back({e, d, d});
    return brep_chamfer::chamfer(b, edges, corner);
}

// Whether an edge only parts two faces of one plane (a boolean leaves such faces apart; the kernel has no step that joins them).
static bool in_one_plane(const BRep& b, int e) {
    std::vector<BRepRef> f = b.edge_faces(e);
    if (f.size() != 2) return false;
    const Surface &s = b.m_surfaces[b.m_faces[f[0].index].surface_index], &t = b.m_surfaces[b.m_faces[f[1].index].surface_index];
    return s.kind() == PLANE && t.kind() == PLANE && s.z().cross(t.z()).magnitude() < 1e-9 && std::abs((t.origin() - s.origin()).dot(s.z())) < 1e-7;
}

// The edges lying in the plane z = h, curved ones only where asked.
static std::vector<int> edges_at_height(const BRep& b, double h, bool curved = false) {
    std::vector<int> found;
    for (int e = 0; e < b.edge_count(); ++e) {
        if (b.m_edges[e].curve_3d_index < 0) continue;
        Curve c = b.edge_curve(e);
        auto [t0, t1] = c.domain();
        bool on = true;
        for (int k = 0; k <= 8; ++k) on = on && std::abs(c.point_at(t0 + (t1 - t0) * k / 8)[2] - h) < 1e-7;
        if (on && !(curved && c.kind() == Curve::Kind::Line) && !in_one_plane(b, e)) found.push_back(e);
    }
    return found;
}

static BRep chamfered_rim(const BRep& b, double h, double d, bool curved = false) {
    std::vector<brep_chamfer::Edge> edges;
    for (int e : edges_at_height(b, h, curved)) edges.push_back({e, d, d});
    return brep_chamfer::chamfer(b, edges);
}

static BRep octahedron(double size) {
    std::vector<BRep> sheets;
    for (double sx : {1.0, -1.0})
        for (double sy : {1.0, -1.0})
            for (double sz : {1.0, -1.0})
                sheets.push_back(brep_sweep::face(brep_sweep::polygon({Point(sx * size, 0, 0), Point(0, sy * size, 0), Point(0, 0, sz * size)})));
    return brep_sew::solid(sheets);
}

static Curve bean() {
    return Curve(NurbsCurve::create(true, 3, {Point(-10, -5, 0), Point(0, -7, 0), Point(10, -5, 0), Point(12, 4, 0), Point(4, 7, 0), Point(0, 3, 0), Point(-4, 7, 0), Point(-12, 4, 0)}));
}

static Curve ellipse_z(double a, double b, double z) { return Curve::ellipse(Point(0, 0, z), Vector(1, 0, 0), Vector(0, 1, 0), a, b); }

static void cases_chamfer() {
    auto seat = [] { return U(D(cylz(8, 0, 0, -6, 5), frustum(10, 0, {0, 0, 6}, {0, 0, -5})), ball(5, {0, 0, 0})); };
    auto on_plate = [] { return U(cylz(8, 0, 0, -6, 0), ball(5, {0, 0, 0})); };
    auto segment = [] { return D(ball(5, {0, 0, 0}), box(-6, -6, 3, 6, 6, 9)); };
    auto bored = [] { return D(ball(5, {0, 0, 0}), cylz(2, 0, 0, -6, 6)); };
    auto capped = [] { return U(frustum(2, 4, {0, 0, 0}, {0, 0, 3}), D(ball(5, {0, 0, 0}), box(-6, -6, -6, 6, 6, 3))); };
    auto hemisphere = [] { return I(ball(5, {0, 0, 0}), box(-20, -20, 0, 20, 20, 20)); };
    // The part of the ball of radius 5 inside the cone from the origin through its circle of radius r at height z.
    auto sector = [](double r, double z) { return I(ball(5, {0, 0, 0}), frustum(8 * r / z, 0, {0, 0, 8}, {0, 0, -8})); };
    for (auto [d, a] : {std::pair{1, 45}, {2, 30}, {3, 15}})
        CASES["chamfer/ball-in-conical-seat-distance-" + std::to_string(d) + "-angle-" + std::to_string(a)] = [=] { return chamfered(seat(), {0, 4, 3}, CONE, d, a, true); };
    for (auto [d, a] : {std::pair{1, 50}, {2, 40}, {2, 45}})
        CASES["chamfer/ball-on-plate-rim-distance-" + std::to_string(d) + "-angle-" + std::to_string(a)] = [=] { return chamfered(on_plate(), {0, 5, 0}, PLANE, d, a, true); };
    CASES["chamfer/ball-on-post-two-distances"] = [] { return chamfered(U(cylz(3, 0, 0, 0, 10), ball(5, {0, 0, 10})), {0, 3, 6}, CYLINDER, 2, 1); };
    CASES["chamfer/ball-segment-rim-chamfered-to-its-center"] = [=] { return chamfered(segment(), {0, 4, 3}, PLANE, 4, 1); };
    CASES["chamfer/ball-segment-rim-two-distances"] = [=] { return chamfered(segment(), {0, 4, 3}, PLANE, 2, 1); };
    CASES["chamfer/block-ridge"] = [] {
        BRep b = box(0, 0, 0, 10, 4, 6);
        return brep_chamfer::chamfer(b, {{edge_at(b, {5, 0, 6}), 2, 2}, {edge_at(b, {5, 4, 6}), 2, 2}});
    };
    CASES["chamfer/bored-ball-rim-chamfered-through-its-bore"] = [=] { return chamfered(bored(), {0, 2, std::sqrt(21.0)}, CYLINDER, 2 * std::sqrt(21.0), 1); };
    CASES["chamfer/bored-ball-rim-two-distances"] = [=] { return chamfered(bored(), {0, 2, std::sqrt(21.0)}, CYLINDER, 2, 1); };
    CASES["chamfer/box-top-asymmetric"] = [] {
        BRep b = box(0, 0, 0, 20, 10, 6);
        std::vector<brep_chamfer::Edge> edges;
        for (V3 p : {V3{10, 0, 6}, V3{10, 10, 6}, V3{0, 5, 6}, V3{20, 5, 6}}) {
            int e = edge_at(b, p), top = -1;
            for (const BRepRef& f : b.edge_faces(e))
                if (std::abs(b.m_surfaces[b.m_faces[f.index].surface_index].z()[2]) > 0.5) top = f.index;
            edges.push_back({e, 1, 2, top});
        }
        return brep_chamfer::chamfer(b, edges);
    };
    for (auto [d, a] : {std::pair{1, 45}, {1, 60}, {2, 45}})
        CASES["chamfer/capped-frustum-rim-distance-" + std::to_string(d) + "-angle-" + std::to_string(a)] = [=] { return chamfered(capped(), {0, 4, 3}, CONE, d, a, true); };
    CASES["chamfer/cube-all-edges"] = [] { return chamfered_all(box(0, 0, 0, 10, 10, 10), 2, Corner::Cut); };
    CASES["chamfer/cube-all-edges-mitered"] = [] { return chamfered_all(box(0, 0, 0, 10, 10, 10), 2, Corner::Mitered); };
    CASES["chamfer/cylinder-rim-to-point"] = [] { return chamfered(BRep::create_cylinder(5, 10), {0, 5, 10}, PLANE, 5, 5); };
    CASES["chamfer/elliptic-cylinder-rim"] = [] { return chamfered_rim(brep_sweep::extrude(brep_sweep::face({ellipse_z(10, 6, 0)}), Vector(0, 0, 8)), 8, 2); };
    CASES["chamfer/elliptic-hole-rim"] = [] {
        return chamfered_rim(D(box(-15, -10, 0, 15, 10, 4), brep_sweep::extrude(brep_sweep::face({ellipse_z(6, 3, -1)}), Vector(0, 0, 6))), 4, 1, true);
    };
    CASES["chamfer/hemisphere-rim-chamfered-to-its-center"] = [=] { return chamfered(hemisphere(), {0, 5, 0}, PLANE, 5, 1); };
    CASES["chamfer/hemisphere-rim-distance-1-angle-45"] = [=] { return chamfered(hemisphere(), {0, 5, 0}, PLANE, 1, 45, true); };
    CASES["chamfer/hemisphere-rim-distance-2-angle-45"] = [=] { return chamfered(hemisphere(), {0, 5, 0}, PLANE, 2, 45, true); };
    CASES["chamfer/hemisphere-rim-two-distances"] = [=] { return chamfered(hemisphere(), {0, 5, 0}, PLANE, 2, 1); };
    CASES["chamfer/hole-through-post-at-plate-edge"] = [] {
        BRep s = D(U(box(-50, -50, 0, 50, 50, 20), cylz(15, 45, 0, 0, 40)), cylz(6, 45, 0, -1, 41));
        std::vector<brep_chamfer::Edge> rims;
        for (int e = 0; e < s.edge_count(); ++e) {
            if (s.m_edges[e].curve_3d_index < 0) continue;
            Curve c = s.edge_curve(e);
            if (c.kind() == Curve::Kind::Circle && std::abs(c.radius() - 6) < 1e-7 && c.origin().distance(Point(45, 0, c.origin()[2])) < 1e-7 && std::min(std::abs(c.origin()[2]), std::abs(c.origin()[2] - 40)) < 1e-7)
                rims.push_back({e, 1.5, 1.5});
        }
        return brep_chamfer::chamfer(s, rims);
    };
    CASES["chamfer/l-block-inside-consumed"] = [] {
        BRep b = brep_sweep::extrude(brep_sweep::face(xz_polygon({{0, 0}, {10, 0}, {10, 3}, {3, 3}, {3, 10}, {0, 10}})), Vector(0, 10, 0));
        return brep_chamfer::chamfer(b, {{edge_at(b, {3, 5, 3}), 7, 7}});
    };
    CASES["chamfer/lens-rim-two-distances"] = [] {
        Point upper(0, 0, -3);
        return chamfered(I(ball(5, {0, 0, 3}), ball(5, {0, 0, -3})), {0, 4, 0}, SPHERE, 2, 1, false, &upper);
    };
    CASES["chamfer/narrow-sector-rim-distance-2-angle-45"] = [=] { return chamfered(sector(3, 4), {0, 3, 4}, CONE, 2, 45, true); };
    CASES["chamfer/octahedron-all-edges"] = [] { return chamfered_all(octahedron(10), std::sqrt(6.0), Corner::Cut); };
    CASES["chamfer/octahedron-all-edges-mitered"] = [] { return chamfered_all(octahedron(10), std::sqrt(6.0), Corner::Mitered); };
    for (auto [d, a] : {std::pair{1, 45}, {2, 60}, {3, 30}})
        CASES["chamfer/spherical-sector-rim-distance-" + std::to_string(d) + "-angle-" + std::to_string(a)] = [=] { return chamfered(sector(4, 3), {0, 4, 3}, CONE, d, a, true); };
    CASES["chamfer/spherical-sector-rim-two-distances"] = [=] { return chamfered(sector(4, 3), {0, 4, 3}, CONE, 2, 1); };
    CASES["chamfer/spline-boss-rim"] = [] { return chamfered_rim(brep_sweep::extrude(brep_sweep::face({bean()}), Vector(0, 0, 6)), 6, 1); };
    CASES["chamfer/variable-distance-edge"] = [] {
        BRep b = box(0, 0, 0, 10, 10, 10);
        int e = edge_at(b, {10, 10, 5}), f = -1;
        for (const BRepRef& r : b.edge_faces(e))
            if (std::abs(b.m_surfaces[b.m_faces[r.index].surface_index].z()[0]) > 0.5) f = r.index;
        bool up = b.edge_curve(e).tangent_at(b.edge_curve(e).domain().first)[2] > 0;
        return brep_chamfer::chamfer(b, {{e, up ? 1.0 : 3.0, 2, f, false, up ? 3.0 : 1.0}});
    };
    CASES["chamfer/variable-distance-semicircular-rim"] = [] {
        BRep b = I(moved(BRep::create_cylinder(5, 6), Xform::rotation_z(-PI / 2)), box(0, -6, -1, 6, 6, 7)); // the seam at -y, the rim one edge
        int e = edge_at(b, {5 * std::cos(0.3), 5 * std::sin(0.3), 6});
        Curve c = b.edge_curve(e);
        bool from_minus_y = c.point_at(c.domain().first)[1] < 0;
        double a = from_minus_y ? 1 : 2, z = from_minus_y ? 2 : 1;
        return brep_chamfer::chamfer(b, {{e, a, a, -1, false, z, z}});
    };
    for (auto [d, a] : {std::pair{1, 45}, {2, 30}, {3, 20}})
        CASES["chamfer/wide-sector-rim-distance-" + std::to_string(d) + "-angle-" + std::to_string(a)] = [=] { return chamfered(sector(60.0 / 13, 25.0 / 13), {0, 60.0 / 13, 25.0 / 13}, CONE, d, a, true); };
}

// ─────────────────────────────── draft ───────────────────────────────

// The faces that are not level: planes whose normal has no part along z, and cylinders; of those, the ones `keep` holds for.
static std::vector<int> upright(const BRep& b, const std::function<bool(int, const Surface&)>& keep = nullptr) {
    std::vector<int> found;
    for (int f = 0; f < b.face_count(); ++f) {
        const Surface& s = b.m_surfaces[b.m_faces[f].surface_index];
        bool side = s.kind() == CYLINDER || (s.kind() == PLANE && std::abs(s.z()[2]) < 0.5);
        if (side && (!keep || keep(f, s))) found.push_back(f);
    }
    return found;
}

// Whether every vertex of a face lies in the box.
static bool within(const BRep& b, int f, double x0, double y0, double x1, double y1) {
    for (const BRepRef& w : b.m_faces[f].wires)
        for (const BRepRef& e : b.m_wires[w.index].edges)
            for (int v : {b.m_edges[e.index].start_vertex, b.m_edges[e.index].end_vertex}) {
                const Point& p = b.m_vertices[v].point;
                if (p[0] < x0 - 1e-7 || p[0] > x1 + 1e-7 || p[1] < y0 - 1e-7 || p[1] > y1 + 1e-7) return false;
            }
    return true;
}

static BRep drafted(const BRep& b, const std::vector<int>& faces, double z, double degrees, double pull = 1) {
    return brep_draft::draft(b, faces, Vector(0, 0, pull), Point(0, 0, z), degrees * PI / 180);
}

// The outline of the rectangle from (x0, y0) to (x1, y1) in z = 0 with its corners rounded to radius r.
static std::vector<Curve> rounded_rectangle(double x0, double y0, double x1, double y1, double r) {
    std::vector<Curve> c;
    const double k = r * (1 - std::sqrt(0.5));
    auto side = [&](double ax, double ay, double bx, double by) { c.push_back(seg(Point(ax, ay, 0), Point(bx, by, 0))); };
    auto corner = [&](double ax, double ay, double mx, double my, double bx, double by) { c.push_back(brep_sweep::arc(Point(ax, ay, 0), Point(mx, my, 0), Point(bx, by, 0))); };
    side(x0 + r, y0, x1 - r, y0), corner(x1 - r, y0, x1 - k, y0 + k, x1, y0 + r);
    side(x1, y0 + r, x1, y1 - r), corner(x1, y1 - r, x1 - k, y1 - k, x1 - r, y1);
    side(x1 - r, y1, x0 + r, y1), corner(x0 + r, y1, x0 + k, y1 - k, x0, y1 - r);
    side(x0, y1 - r, x0, y0 + r), corner(x0, y0 + r, x0 + k, y0 + k, x0 + r, y0);
    return c;
}

static BRep xy_prism(const std::vector<std::array<double, 2>>& pts, double height) {
    std::vector<Point> q;
    for (const auto& p : pts) q.push_back(Point(p[0], p[1], 0));
    return brep_sweep::extrude(brep_sweep::face(brep_sweep::polygon(q)), Vector(0, 0, height));
}

static void cases_draft() {
    CASES["draft/boss-on-plate"] = [] {
        BRep b = U(box(-20, -20, 0, 20, 20, 5), cylz(8, 0, 0, 5, 17));
        return drafted(b, upright(b, [](int, const Surface& s) { return s.kind() == CYLINDER; }), 5, 4);
    };
    auto sides = [](double x, double y, double z, double neutral, double degrees) {
        BRep b = box(0, 0, 0, x, y, z);
        return drafted(b, upright(b), neutral, degrees);
    };
    CASES["draft/box-about-its-middle"] = [=] { return sides(20, 12, 10, 5, 5); };
    CASES["draft/box-cross-drilled"] = [] {
        BRep b = D(box(0, 0, 0, 30, 20, 20), cyl(4, {-1, 10, 10}, {32, 0, 0}));
        return drafted(b, upright(b, [](int, const Surface& s) { return s.kind() == PLANE && std::abs(s.z()[0]) > 0.5; }), 0, 8);
    };
    CASES["draft/box-four-sides"] = [=] { return sides(20, 12, 10, 0, 5); };
    CASES["draft/box-one-side"] = [] {
        BRep b = box(0, 0, 0, 20, 12, 10);
        return drafted(b, upright(b, [](int, const Surface& s) { return std::abs(s.z()[0]) > 0.5 && s.origin()[0] > 10; }), 0, 10);
    };
    CASES["draft/box-outward"] = [=] { return sides(20, 12, 10, 0, -5); };
    CASES["draft/box-top-drafted-away"] = [=] { return sides(30, 10, 10, 0, 30); };
    CASES["draft/cylinder-parted-both-ways"] = [] {
        BRep b = U(cylz(10, 0, 0, 0, 10), cylz(10, 0, 0, 10, 20));
        auto half = [](bool upper) {
            return [upper](int, const Surface& s) { return s.kind() == CYLINDER && (0.5 * (s.domain(1).first + s.domain(1).second) * s.z()[2] + s.origin()[2] > 10) == upper; };
        };
        b = drafted(b, upright(b, half(true)), 10, 3);
        return drafted(b, upright(b, half(false)), 10, 3, -1);
    };
    CASES["draft/hole-tapered"] = [] {
        BRep b = D(box(-15, -15, 0, 15, 15, 20), cylz(6, 0, 0, -1, 21));
        return drafted(b, upright(b, [](int, const Surface& s) { return s.kind() == CYLINDER; }), 0, 3);
    };
    CASES["draft/l-block-sides"] = [] {
        BRep b = xy_prism({{0, 0}, {30, 0}, {30, 10}, {10, 10}, {10, 25}, {0, 25}}, 12);
        return drafted(b, upright(b), 0, 6);
    };
    CASES["draft/l-block-sides-drafted-until-its-arms-close"] = [] {
        BRep b = xy_prism({{0, 0}, {20, 0}, {20, 5}, {5, 5}, {5, 15}, {0, 15}}, 8);
        return drafted(b, upright(b), 0, 30);
    };
    CASES["draft/pocket-walls"] = [] {
        BRep b = D(box(0, 0, 0, 40, 30, 15), box(8, 8, 5, 32, 22, 16));
        return drafted(b, upright(b, [&](int f, const Surface&) { return within(b, f, 8, 8, 32, 22); }), 5, 5);
    };
    CASES["draft/rounded-box-sides"] = [] {
        BRep b = brep_sweep::extrude(brep_sweep::face(rounded_rectangle(0, 0, 30, 20, 4)), Vector(0, 0, 10));
        return drafted(b, upright(b), 0, 5);
    };
    CASES["draft/rounded-pocket-walls"] = [] {
        BRep pocket = at(brep_sweep::extrude(brep_sweep::face(rounded_rectangle(8, 8, 32, 22, 4)), Vector(0, 0, 11)), {0, 0, 5});
        BRep b = D(box(0, 0, 0, 40, 30, 15), pocket);
        return drafted(b, upright(b, [&](int f, const Surface&) { return within(b, f, 8, 8, 32, 22); }), 5, 5);
    };
    CASES["parts/star-handle"] = [] {
        // Four arms in the xz plane: a tip circle on each axis, a fillet circle on each diagonal, joined by the lines tangent to both that pass between them.
        const double tip = 33.1, tip_r = 4, fillet = 15.9, fillet_r = 3;
        auto polar = [](double r, double degrees) { return std::array<double, 2>{r * std::cos(degrees * PI / 180), r * std::sin(degrees * PI / 180)}; };
        auto c1 = polar(tip, 0), c2 = polar(fillet, 45);
        double dx = c1[0] - c2[0], dy = c1[1] - c2[1], d = std::hypot(dx, dy), along = (tip_r + fillet_r) / d, across = std::sqrt(1 - along * along);
        std::array<double, 2> on_tip{}, on_fillet{};
        for (double side : {1.0, -1.0}) {
            double nx = dx / d * along - side * dy / d * across, ny = dy / d * along + side * dx / d * across;
            std::array<double, 2> a{c1[0] - tip_r * nx, c1[1] - tip_r * ny}, b{c2[0] + fillet_r * nx, c2[1] + fillet_r * ny};
            auto in_wedge = [](const std::array<double, 2>& p) { double t = std::atan2(p[1], p[0]) * 180 / PI; return t > 0 && t < 45; };
            if (in_wedge(a) && in_wedge(b)) on_tip = a, on_fillet = b;
        }
        auto turned_by = [](std::array<double, 2> p, double degrees) {
            double c = std::cos(degrees * PI / 180), s = std::sin(degrees * PI / 180);
            return std::array<double, 2>{c * p[0] - s * p[1], s * p[0] + c * p[1]};
        };
        auto mirror = [](std::array<double, 2> p) { return std::array<double, 2>{p[0], -p[1]}; };
        auto at = [](std::array<double, 2> p) { return xz(p[0], p[1]); };
        std::vector<Curve> outline;
        for (int arm = 0; arm < 4; ++arm) {
            double a = 90 * arm;
            auto tip_before = turned_by(mirror(on_tip), a), fillet_before = turned_by(mirror(on_fillet), a), tip_after = turned_by(on_tip, a), fillet_after = turned_by(on_fillet, a);
            outline.push_back(seg(at(fillet_before), at(tip_before)));
            outline.push_back(brep_sweep::arc(at(tip_before), at(polar(tip + tip_r, a)), at(tip_after)));
            outline.push_back(seg(at(tip_after), at(fillet_after)));
            outline.push_back(brep_sweep::arc(at(fillet_after), at(polar(fillet - fillet_r, a + 45)), at(turned_by(mirror(on_fillet), a + 90))));
        }
        BRep b = brep_sweep::extrude(brep_sweep::face(outline), Vector(0, 12, 0));
        std::vector<int> sides;
        for (int f = 0; f < b.face_count(); ++f) {
            const Surface& s = b.m_surfaces[b.m_faces[f].surface_index];
            if (!(s.kind() == PLANE && std::abs(std::abs(s.z()[1]) - 1) < 1e-9)) sides.push_back(f);
        }
        return brep_draft::draft(b, sides, Vector(0, 1, 0), Point(0, 0, 0), 2 * PI / 180);
    };
    CASES["draft/t-block-sides-drafted-until-its-bar-and-stem-close"] = [] {
        BRep b = xy_prism({{0, 0}, {20, 0}, {20, 4}, {13, 4}, {13, 16}, {7, 16}, {7, 4}, {0, 4}}, 8);
        return drafted(b, upright(b), 0, 45);
    };
}

// ─────────────────────────────── fillet ───────────────────────────────

// The edges whose middle point passes a test.
static std::vector<int> edges_where(const BRep& b, const std::function<bool(const Point&)>& test) {
    std::vector<int> found;
    for (int e = 0; e < b.edge_count(); ++e) {
        if (b.m_edges[e].curve_3d_index < 0 || in_one_plane(b, e)) continue;
        Curve c = b.edge_curve(e);
        auto [t0, t1] = c.domain();
        if (test(c.point_at(0.5 * (t0 + t1)))) found.push_back(e);
    }
    return found;
}

static BRep rounded(const BRep& b, const std::vector<int>& edges, double r) {
    std::vector<brep_fillet::Edge> round;
    for (int e : edges) round.push_back({e, r});
    return brep_fillet::fillet(b, round);
}

static BRep rounded(const BRep& b, const std::vector<V3>& at, double r) {
    std::vector<int> edges;
    for (V3 p : at) edges.push_back(edge_at(b, p));
    return rounded(b, edges, r);
}

static BRep rounded_all(const BRep& b, double r) {
    std::vector<int> edges;
    for (int e = 0; e < b.edge_count(); ++e) edges.push_back(e);
    return rounded(b, edges, r);
}

// The circles of a radius, of those the ones `keep` holds for.
static std::vector<int> circles(const BRep& b, double radius, const std::function<bool(const Curve&)>& keep = nullptr) {
    std::vector<int> found;
    for (int e = 0; e < b.edge_count(); ++e) {
        if (b.m_edges[e].curve_3d_index < 0) continue;
        Curve c = b.edge_curve(e);
        if (c.kind() == Curve::Kind::Circle && std::abs(c.radius() - radius) < 1e-7 && (!keep || keep(c))) found.push_back(e);
    }
    return found;
}

// The edge through p rounded with a radius that runs from `low` where the coordinate `axis` is least to `high` where it is most.
static BRep rounded_variably(const BRep& b, V3 p, int axis, double low, double high) {
    int e = edge_at(b, p);
    Curve c = b.edge_curve(e);
    bool rising = c.point_at(c.domain().first)[axis] < c.point_at(c.domain().second)[axis];
    return brep_fillet::fillet(b, {{e, rising ? low : high, rising ? high : low}});
}

// The upright straight edges standing over the points (x, y).
static std::vector<int> uprights(const BRep& b, const std::vector<std::array<double, 2>>& over) {
    std::vector<int> found;
    for (int e = 0; e < b.edge_count(); ++e) {
        if (b.m_edges[e].curve_3d_index < 0) continue;
        Curve c = b.edge_curve(e);
        Point a = c.point_at(c.domain().first), z = c.point_at(c.domain().second);
        if (c.kind() != Curve::Kind::Line || std::hypot(a[0] - z[0], a[1] - z[1]) > 1e-7) continue;
        for (const auto& p : over)
            if (std::hypot(a[0] - p[0], a[1] - p[1]) < 1e-7) found.push_back(e);
    }
    return found;
}

// The arc about (cx, cy) in z = 0 from one angle to another, in degrees.
static Curve arc_xy(double cx, double cy, double r, double from, double to) {
    auto at = [&](double a) { return Point(cx + r * std::cos(a * PI / 180), cy + r * std::sin(a * PI / 180), 0); };
    return brep_sweep::arc(at(from), at(0.5 * (from + to)), at(to));
}

static void cases_fillet() {
    CASES["fillet/rounded-block-top-rim"] = [] {
        BRep b = box(-10, -6, 0, 10, 6, 5);
        b = rounded(b, uprights(b, {{-10, -6}, {10, -6}, {10, 6}, {-10, 6}}), 3);
        return rounded(b, edges_at_height(b, 5), 1);
    };
    CASES["fillet/frame-rim-lobe-into-reverse-arc"] = [] {
        auto line = [](double ax, double ay, double bx, double by) { return seg(Point(ax, ay, 0), Point(bx, by, 0)); };
        BRep b = brep_sweep::extrude(brep_sweep::face({line(5, 0, 30, 0), arc_xy(30, -5, 5, 90, 0), arc_xy(45, -5, 10, 180, 360), line(55, -5, 55, 0), arc_xy(60, 0, 5, 180, 90), line(60, 5, 75, 5),
                                                       arc_xy(75, 10, 5, -90, 0), line(80, 10, 80, 35), arc_xy(75, 35, 5, 0, 90), line(75, 40, 5, 40), arc_xy(5, 35, 5, 90, 180), line(0, 35, 0, 5), arc_xy(5, 5, 5, 180, 270)}),
                                    Vector(0, 0, 10));
        return rounded(b, edges_at_height(b, 10), 2);
    };
    CASES["fillet/lobed-plate-rims"] = [] {
        const double pitch = 40, reach = 20 * std::sqrt(3.0) + 6 * std::sqrt(29.0), turn = 60;
        const double half = std::atan2(reach * std::sin(PI / 6), reach * std::cos(PI / 6) - pitch) * 180 / PI;
        std::vector<Curve> outline;
        for (int k = 0; k < 6; ++k) {
            double t = k * turn, h = (t + turn / 2) * PI / 180;
            outline.push_back(arc_xy(pitch * std::cos(t * PI / 180), pitch * std::sin(t * PI / 180), 8, t - half, t + half));
            outline.push_back(arc_xy(reach * std::cos(h), reach * std::sin(h), 30, t + half + 180, t + turn - half + 180)); // the hollow, clockwise
        }
        BRep b = brep_sweep::extrude(brep_sweep::face(outline), Vector(0, 0, 12));
        std::vector<int> rims = edges_at_height(b, 12);
        for (int e : edges_at_height(b, 0)) rims.push_back(e);
        return rounded(b, rims, 1);
    };
    CASES["fillet/square-boss-root-mixed-corners"] = [] {
        BRep b = U(box(0, 0, 0, 40, 30, 5), box(12, 7, 5, 28, 23, 15));
        b = rounded(b, uprights(b, {{12, 7}, {28, 7}, {28, 23}, {12, 23}}), 3);
        return rounded(b, edges_where(b, [](const Point& p) { return std::abs(p[2] - 5) < 1e-7 && p[0] > 12 - 1e-7 && p[0] < 28 + 1e-7 && p[1] > 7 - 1e-7 && p[1] < 23 + 1e-7; }), 2);
    };
    CASES["fillet/pocket-floor-round-as-tight-as-its-corners"] = [] {
        BRep cutter = box(-25, -15, 6, 25, 15, 17);
        cutter = rounded(cutter, uprights(cutter, {{-25, -15}, {25, -15}, {25, 15}, {-25, 15}}), 4);
        BRep b = D(box(-40, -30, 0, 40, 30, 16), cutter);
        return rounded(b, edges_at_height(b, 6), 4);
    };
    CASES["fillet/l-pocket-floor-round-as-tight-as-its-corners"] = [] {
        BRep cutter = at(xy_prism({{-12, -12}, {12, -12}, {12, 0}, {0, 0}, {0, 12}, {-12, 12}}, 6), {0, 0, 3});
        cutter = rounded(cutter, uprights(cutter, {{-12, -12}, {12, -12}, {12, 0}, {0, 12}, {-12, 12}}), 1);
        cutter = rounded(cutter, uprights(cutter, {{0, 0}}), 3);
        BRep b = D(box(-20, -20, 0, 20, 20, 8), cutter);
        return rounded(b, edges_at_height(b, 3), 1);
    };
    CASES["fillet/l-block-end-mixed-corner"] = [] {
        BRep b = U(box(0, 0, 0, 20, 10, 6), box(0, 0, 0, 6, 10, 20));
        b = rounded(b, std::vector<V3>{{6, 5, 6}}, 2);
        return rounded(b, edges_where(b, [](const Point& p) {
            return std::abs(p[1]) < 1e-9 && ((std::abs(p[0] - 6) < 1e-9 && p[2] > 8 - 1e-9) || (std::abs(p[2] - 6) < 1e-9 && p[0] > 8 - 1e-9) ||
                                             (std::abs((p[0] - 8) * (p[0] - 8) + (p[2] - 8) * (p[2] - 8) - 4) < 1e-6 && p[0] < 8 && p[2] < 8));
        }), 2);
    };
    CASES["fillet/plate-rim-over-a-blended-lug"] = [] {
        BRep b = box(-40, -25, 0, 40, 25, 13);
        b = rounded(b, uprights(b, {{-40, -25}, {40, -25}, {40, 25}, {-40, 25}}), 10);
        b = U(b, cylz(9, 0, 25, 0, 13));
        b = rounded(b, uprights(b, {{-9, 25}, {9, 25}}), 8);
        return rounded(b, edges_at_height(b, 0), 2);
    };
    CASES["fillet/vane-on-a-spherical-crown"] = [] {
        const double sphere = 800, centre = 3 - std::sqrt(sphere * sphere - 100.0 * 100.0), peak = centre + sphere;
        BRep disc = turned({seg(xz(0, 0), xz(100, 0)), seg(xz(100, 0), xz(100, 3)), brep_sweep::arc(xz(100, 3), xz(50, centre + std::sqrt(sphere * sphere - 2500.0)), xz(0, peak)), seg(xz(0, peak), xz(0, 0))});
        BRep vane = brep_sweep::extrude(brep_sweep::face({seg(Point(22, -2, 1), Point(88, -2, 1)), brep_sweep::arc(Point(88, -2, 1), Point(90, 0, 1), Point(88, 2, 1)), seg(Point(88, 2, 1), Point(22, 2, 1)),
                                                          brep_sweep::arc(Point(22, 2, 1), Point(20, 0, 1), Point(22, -2, 1))}),
                                       Vector(0, 0, 30));
        BRep b = U(disc, vane);
        return rounded(b, edges_where(b, [=](const Point& p) {
            double along = std::min(std::max(p[0], 22.0), 88.0);
            return std::abs(p.distance(Point(0, 0, centre)) - sphere) < 1e-7 && std::abs(std::hypot(p[0] - along, p[1]) - 2) < 1e-7;
        }), 2);
    };
    CASES["fillet/nurbs-cylinder-rim"] = [] {
        BRep b = brep_sew::solid({brep_sew::face(rings({{5, 0, 1}, {5, 10, 1}}, {0, 1}, {2, 2}, 1)), brep_sweep::face({ring(5, 0)}), brep_sweep::face({ring(5, 10)})});
        return rounded(b, edges_at_height(b, 10), 1);
    };
    CASES["fillet/bezier-dome-one-edge"] = [] {
        BRep b = CASES.at("nurbs/bezier-dome")();
        return rounded(b, edges_where(b, [](const Point& p) { return p[0] > 1 && p[0] < 19 && std::abs(p[1]) < 1e-9 && p[2] > 1; }), 1);
    };
    CASES["fillet/half-cylinder-every-edge-rounded"] = [] {
        return rounded_all(I(moved(BRep::create_cylinder(5, 10), Xform::rotation_z(-PI / 2)), box(0, -6, -1, 6, 6, 11)), 1);
    };
    auto cube = [] { return box(0, 0, 0, 10, 10, 10); };
    auto can = [] { return BRep::create_cylinder(5, 10); };
    auto top_face = [](const BRep& b, int e) { return face_of(b, e, PLANE); };
    CASES["fillet/ball-and-post"] = [] {
        BRep b = U(ball(10, {0, 0, 0}), cylz(4, 0, 0, 0, 15));
        return rounded(b, circles(b, 4, [](const Curve& c) { return c.origin()[2] < 15 - 1e-7; }), 2);
    };
    CASES["fillet/boss-s-curve"] = [] {
        BRep b = U(box(-20, -20, 0, 20, 20, 4), cylz(5, 0, 0, 4, 8));
        return rounded(b, circles(b, 5), 2);
    };
    CASES["fillet/box-all-edges"] = [=] { return rounded_all(cube(), 1); };
    CASES["fillet/box-one-edge"] = [=] { return rounded(cube(), std::vector<V3>{{10, 10, 5}}, 2); };
    CASES["fillet/conic-edge"] = [] {
        BRep b = box(0, 0, 0, 20, 10, 10);
        return brep_fillet::conic(b, edge_at(b, {20, 5, 10}), 3, 3, 0.5);
    };
    CASES["fillet/cylinder-rim-to-dome"] = [=] { return rounded(can(), std::vector<V3>{{0, 5, 10}}, 5); };
    CASES["fillet/cylinder-rim"] = [=] { return rounded(can(), std::vector<V3>{{0, 5, 10}}, 1); };
    CASES["fillet/elliptic-boss-root"] = [] {
        BRep b = U(box(-20, -15, 0, 20, 15, 4), brep_sweep::extrude(brep_sweep::face({ellipse_z(10, 6, 1)}), Vector(0, 0, 9)));
        return rounded(b, edges_at_height(b, 4, true), 2);
    };
    CASES["fillet/elliptic-cylinder-rim"] = [] {
        BRep b = brep_sweep::extrude(brep_sweep::face({ellipse_z(10, 6, 0)}), Vector(0, 0, 8));
        return rounded(b, edges_at_height(b, 8), 2);
    };
    CASES["fillet/elliptic-hole-rim"] = [] {
        BRep b = D(box(-15, -10, 0, 15, 10, 4), brep_sweep::extrude(brep_sweep::face({ellipse_z(6, 3, -1)}), Vector(0, 0, 6)));
        return rounded(b, edges_at_height(b, 4, true), 1);
    };
    CASES["fillet/elliptic-section-cylinder-rim"] = [=] {
        BRep b = can();
        int e = edge_at(b, {0, 5, 10});
        return brep_fillet::conic(b, e, 1, 3, std::sqrt(2.0) - 1, top_face(b, e));
    };
    CASES["scale/micro-cylinder-rim-rounded-unequally"] = [=] {
        BRep b = BRep::create_cylinder(0.05, 0.1);
        int e = edge_at(b, {0, 0.05, 0.1});
        return brep_fillet::conic(b, e, 0.01, 0.03, std::sqrt(2.0) - 1, top_face(b, e));
    };
    CASES["fillet/eye-across-a-bar"] = [] {
        BRep b = U(box(-40, -8, -5, 40, 8, 5), cyl(14, {0, -8, 0}, {0, 16, 0}));
        return rounded(b, edges_where(b, [](const Point& p) { return std::abs(p[1]) < 1e-7 && std::abs(std::abs(p[2]) - 5) < 1e-7 && std::abs(std::abs(p[0]) - std::sqrt(171.0)) < 1e-7; }), 3);
    };
    CASES["fillet/hole-waist"] = [] {
        BRep b = D(box(-10, -10, 0, 10, 10, 2), cylz(3, 0, 0, -1, 3));
        return rounded(b, circles(b, 3), 1);
    };
    CASES["fillet/knife-edge"] = [] { return rounded(xy_prism({{0, 0}, {10, 0}, {10, 10 * std::tan(5 * PI / 180)}}, 6), std::vector<V3>{{0, 0, 3}}, 0.1); };
    CASES["fillet/l-block-inside-consumed"] = [] {
        BRep b = brep_sweep::extrude(brep_sweep::face(xz_polygon({{0, 0}, {10, 0}, {10, 3}, {3, 3}, {3, 10}, {0, 10}})), Vector(0, 10, 0));
        return rounded(b, std::vector<V3>{{3, 5, 3}}, 7);
    };
    CASES["fillet/nearly-flat-ridge"] = [] {
        double peak = 5 + 4 * std::tan(0.5 * PI / 180);
        return rounded(xy_prism({{0, 0}, {8, 0}, {8, 5}, {4, peak}, {0, 5}}, 6), std::vector<V3>{{4, peak, 3}}, 180);
    };
    CASES["fillet/notched-cube-inside-corner"] = [] {
        return rounded(D(box(0, 0, 0, 20, 20, 20), box(10, 10, 10, 21, 21, 21)), std::vector<V3>{{15, 10, 10}, {10, 15, 10}, {10, 10, 15}}, 3);
    };
    CASES["fillet/octahedron-all-edges"] = [] { return rounded_all(octahedron(10), 2); };
    CASES["fillet/parabolic-cylinder-rim"] = [=] {
        BRep b = can();
        return brep_fillet::conic(b, edge_at(b, {0, 5, 10}), 2, 2, 0.5);
    };
    CASES["fillet/plate-full-round"] = [] { return rounded_all(box(0, 0, 0, 40, 30, 6), 3); };
    CASES["fillet/rectangular-pyramid-all-edges"] = [] {
        const std::array<Point, 4> base{Point(10, -6, 0), Point(10, 6, 0), Point(-10, 6, 0), Point(-10, -6, 0)};
        std::vector<BRep> sheets{brep_sweep::face(brep_sweep::polygon({base[0], base[1], base[2], base[3]}))};
        for (int i = 0; i < 4; ++i) sheets.push_back(brep_sweep::face(brep_sweep::polygon({base[i], base[(i + 1) % 4], Point(0, 0, 12)})));
        return rounded_all(brep_sew::solid(sheets), 1.5);
    };
    CASES["fillet/round-swallowing-a-tiny-face"] = [] {
        const double flat = 0.0001;
        return rounded(xy_prism({{0, 0}, {10, 0}, {10, 10 - flat}, {10 - flat, 10}, {0, 10}}, 5), std::vector<V3>{{10, 10 - flat, 2.5}, {10 - flat, 10, 2.5}}, 1);
    };
    CASES["fillet/slab-half-round"] = [] { return rounded(box(0, 0, 0, 10, 4, 6), std::vector<V3>{{5, 0, 6}, {5, 4, 6}}, 2); };
    CASES["fillet/sliver-strip"] = [] { return rounded(box(0, 0, 0, 20, 10, 2), std::vector<V3>{{10, 10, 0}, {10, 10, 2}}, 0.9999); };
    CASES["fillet/spline-boss-rim"] = [] {
        BRep b = brep_sweep::extrude(brep_sweep::face({bean()}), Vector(0, 0, 6));
        return rounded(b, edges_at_height(b, 6), 1);
    };
    CASES["fillet/tee-of-two-cylinders"] = [] {
        BRep b = U(cyl(6, {-20, 0, 0}, {40, 0, 0}), cylz(3, 0, 0, 0, 15));
        return rounded(b, edges_where(b, [](const Point& p) { return std::abs(p[0] * p[0] + p[1] * p[1] - 9) < 1e-6 && std::abs(p[1] * p[1] + p[2] * p[2] - 36) < 1e-6; }), 1);
    };
    CASES["fillet/variable-radius-concave-edge"] = [] {
        BRep b = brep_sweep::extrude(brep_sweep::face(xz_polygon({{0, 0}, {20, 0}, {20, 4}, {6, 4}, {6, 12}, {0, 12}})), Vector(0, 10, 0));
        return rounded_variably(b, {6, 5, 4}, 1, 1, 3);
    };
    CASES["fillet/variable-radius-edge"] = [=] { return rounded_variably(cube(), {10, 10, 5}, 2, 1, 2); };
    CASES["fillet/variable-radius-obtuse-edge"] = [] {
        std::vector<std::array<double, 2>> hexagon;
        for (int k = 0; k < 6; ++k) hexagon.push_back({6 * std::cos(k * PI / 3), 6 * std::sin(k * PI / 3)});
        return rounded_variably(xy_prism(hexagon, 10), {6, 0, 5}, 2, 1, 4);
    };
    CASES["fillet/variable-radius-semicircular-rim"] = [] {
        BRep b = I(moved(BRep::create_cylinder(5, 6), Xform::rotation_z(-PI / 2)), box(0, -6, -1, 6, 6, 7)); // the seam at -y, the rim one edge
        return rounded_variably(b, {5 * std::cos(0.3), 5 * std::sin(0.3), 6}, 1, 1, 2);
    };
    CASES["fillet/variable-radius-to-a-point"] = [=] { return rounded_variably(cube(), {10, 10, 5}, 2, 2, 0); };

    // Multi-face thicken and filleted-source offset/shell cases
    auto angle_box = [] { return box(0, 0, 0, 10, 8, 10); };
    CASES["thicken/angle-bracket-inward"] = [=] { return thickened_sheet(angle_box(), {{5, 4, 0}, {0, 4, 5}}, 0, 1, true); };
    CASES["thicken/angle-bracket-rounded"] = [=] { return thickened_sheet(angle_box(), {{5, 4, 0}, {0, 4, 5}}, 1, 0, false); };
    CASES["thicken/angle-bracket-sharp"] = [=] { return thickened_sheet(angle_box(), {{5, 4, 0}, {0, 4, 5}}, 1, 0, true); };
    CASES["thicken/v-bracket-sharp"] = [] {
        double h = 5 * std::sqrt(3.0);
        BRep tri = brep_sweep::extrude(brep_sweep::face(xz_polygon({{0, 0}, {10, 0}, {5, h}})), Vector(0, 8, 0));
        return thickened_sheet(tri, {{5, 4, 0}, {2.5, 4, 0.5 * h}}, 1, 0, true);
    };
    auto tray_box = [] { return box(0, 0, 0, 10, 10, 10); };
    const std::vector<V3> tray_pts{{5, 5, 0}, {0, 5, 5}, {10, 5, 5}, {5, 0, 5}, {5, 10, 5}};
    CASES["thicken/open-box-inward"] = [=] { return thickened_sheet(tray_box(), tray_pts, 0, 1, true); };
    CASES["thicken/open-box-outward-rounded"] = [=] { return thickened_sheet(tray_box(), tray_pts, 1, 0, false); };
    CASES["thicken/open-box-outward-sharp"] = [=] { return thickened_sheet(tray_box(), tray_pts, 1, 0, true); };
    auto flange_solid = [] {
        double s = std::sqrt(2.0);
        return brep_sweep::extrude(
            brep_sweep::face({seg(xz(-10, 0), xz(0, 0)), brep_sweep::arc(xz(0, 0), xz(s, 2 - s), xz(2, 2)),
                              seg(xz(2, 2), xz(2, 12)), seg(xz(2, 12), xz(-10, 12)), seg(xz(-10, 12), xz(-10, 0))}),
            Vector(0, 8, 0));
    };
    const std::vector<V3> flange_pts{{-5, 4, 0}, {std::sqrt(2.0), 4, 2 - std::sqrt(2.0)}, {2, 4, 7}};
    CASES["thicken/bent-flange"] = [=] { return thickened_sheet(flange_solid(), flange_pts, 1, 0, true); };
    CASES["thicken/bent-flange-past-its-bend"] = [=] { return thickened_sheet(flange_solid(), flange_pts, 0, 3, true); };
    auto cup_solid = [](double c, double r, double H) {
        BRep s = cylz(c + r, 0, 0, 0, H);
        return rounded(s, circles(s, c + r, [](const Curve& cv) { return std::abs(cv.origin()[2]) < 1e-7; }), r);
    };
    auto cup_thickened = [=](double c, double r, double H, double t) {
        double s = r / std::sqrt(2.0);
        return thickened_sheet(cup_solid(c, r, H), {{0, 0, 0}, {c + s, 0, r - s}, {c + r, 0, 0.5 * (r + H)}}, 0, t, true);
    };
    CASES["thicken/cup-past-its-bend"] = [=] { return cup_thickened(4, 2, 10, 3); };
    CASES["thicken/narrow-cup-thickened-twice-its-bend"] = [=] { return cup_thickened(3, 2, 10, 4); };
    CASES["thicken/pan-thickened-three-times-its-bend"] = [=] { return cup_thickened(5, 1, 8, 3); };

    auto ball_on_plate = [](double rf) {
        BRep b = U(cylz(8, 0, 0, -2, 0), ball(3, {0, 0, 1}));
        return rounded(b, circles(b, std::sqrt(8.0)), rf);
    };
    CASES["offset/filleted-ball-on-plate-grown-past-its-fillet"] = [=] { return grown(ball_on_plate(1.0), 2.0); };
    CASES["offset/filleted-ball-on-plate-grown-twice-its-fillet"] = [=] { return grown(ball_on_plate(1.5), 3.0); };
    CASES["offset/filleted-blind-bore-grown-past-its-fillet"] = [] {
        BRep b = D(cylz(10, 0, 0, 0, 8), cylz(5, 0, 0, 2, 9));
        b = rounded(b, circles(b, 5.0, [](const Curve& c) { return std::abs(c.origin()[2] - 2.0) < 1e-7; }), 2.0);
        return grown(b, 3.0);
    };
    auto cone_boss = [](double rf) {
        BRep b = U(cylz(8, 0, 0, -2, 0), frustum(4, 1, {0, 0, 0}, {0, 0, 6}));
        return rounded(b, circles(b, 4.0, [](const Curve& c) { return std::abs(c.origin()[2]) < 1e-7; }), rf);
    };
    CASES["offset/filleted-cone-boss-grown-by-its-fillet"] = [=] { return grown(cone_boss(1.0), 1.0); };
    CASES["offset/filleted-cone-boss-grown-past-its-fillet"] = [=] { return grown(cone_boss(1.0), 2.0); };
    CASES["offset/filleted-cone-boss-grown-twice-its-fillet"] = [=] { return grown(cone_boss(1.5), 3.0); };
    CASES["offset/filleted-post-grown-past-its-fillet"] = [] {
        BRep b = U(cylz(8, 0, 0, -4, 0), cylz(3, 0, 0, 0, 8));
        b = rounded(b, circles(b, 3.0, [](const Curve& c) { return std::abs(c.origin()[2]) < 1e-7; }), 2.0);
        return grown(b, 3.0);
    };
    CASES["offset/frustum-top-rounded-shrunk-past-its-round"] = [] {
        BRep b = frustum(6, 3, {0, 0, 0}, {0, 0, 6});
        b = rounded(b, circles(b, 3.0), 1.5);
        return grown(b, -2.0);
    };
    auto rounded_frustum_solid = [] {
        BRep b = frustum(6, 3, {0, 0, 0}, {0, 0, 6});
        std::vector<int> rims = circles(b, 6.0);
        for (int e : circles(b, 3.0)) rims.push_back(e);
        return rounded(b, rims, 1.5);
    };
    CASES["offset/rounded-frustum-shrunk-past-its-rounds"] = [=] { return grown(rounded_frustum_solid(), -2.0); };
    CASES["offset/rounded-frustum-shrunk-to-a-stub"] = [=] { return grown(rounded_frustum_solid(), -2.5); };
    auto rounded_hemi_solid = [] {
        BRep b = D(ball(5, {0, 0, 0}), box(-6, -6, -6, 6, 6, 0));
        return rounded(b, circles(b, 5.0, [](const Curve& c) { return std::abs(c.z()[2]) > 0.9; }), 1.0);
    };
    CASES["offset/rounded-hemisphere-shrunk-past-its-round"] = [=] { return grown(rounded_hemi_solid(), -1.5); };
    auto rounded_puck_solid = [] {
        BRep b = cylz(6, 0, 0, 0, 10);
        return rounded(b, circles(b, 6.0), 2.0);
    };
    CASES["offset/rounded-puck-shrunk-by-its-rounds"] = [=] { return grown(rounded_puck_solid(), -2.0); };
    CASES["offset/rounded-puck-shrunk-past-its-rounds"] = [=] { return grown(rounded_puck_solid(), -3.0); };
    auto turned_post_solid = [] {
        BRep b = U(cylz(5, 0, 0, 0, 6), frustum(5, 2, {0, 0, 6}, {0, 0, 4}));
        return rounded(b, circles(b, 5.0, [](const Curve& c) { return std::abs(c.origin()[2] - 6.0) < 1e-7; }), 1.0);
    };
    CASES["offset/turned-post-shrunk-past-its-round"] = [=] { return grown(turned_post_solid(), -1.5); };
    CASES["offset/turned-post-shrunk-twice-past-its-round"] = [=] { return grown(turned_post_solid(), -2.0); };
    CASES["offset/l-block-rounded-inside-grown-past-its-round"] = [] {
        BRep b = xy_prism({{0, 0}, {20, 0}, {20, 5}, {5, 5}, {5, 15}, {0, 15}}, 8);
        b = rounded(b, uprights(b, {{5, 5}}), 4.0);
        return grown(b, 5.0);
    };
    CASES["offset/pocketed-block-grown-past-its-corners"] = [] {
        BRep pocket = at(brep_sweep::extrude(brep_sweep::face(rounded_rectangle(-10, -7, 10, 7, 2)), Vector(0, 0, 7)), {0, 0, 4});
        return grown(D(box(-20, -15, 0, 20, 15, 10), pocket), 3.0);
    };
    CASES["offset/windowed-plate-grown-past-its-corners"] = [] {
        BRep window = at(brep_sweep::extrude(brep_sweep::face(rounded_rectangle(-10, -7, 10, 7, 2)), Vector(0, 0, 6)), {0, 0, -1});
        return grown(D(box(-20, -15, 0, 20, 15, 4), window), 3.0);
    };

    CASES["shell/frustum-bottom-rounded-shelled-open-past-its-round"] = [] {
        BRep b = frustum(6, 3, {0, 0, 0}, {0, 0, 6});
        b = rounded(b, circles(b, 6.0), 1.5);
        return shelled(b, {{0, 0, 6}}, 2.0);
    };
    CASES["shell/puck-bottom-rounded-shelled-open-past-its-round"] = [] {
        BRep b = cylz(6, 0, 0, 0, 10);
        b = rounded(b, circles(b, 6.0, [](const Curve& c) { return std::abs(c.origin()[2]) < 1e-7; }), 2.0);
        return shelled(b, {{0, 0, 10}}, 3.0);
    };
    auto rounded_plate_box = [] {
        BRep b = box(0, 0, 0, 20, 14, 10);
        return rounded(b, uprights(b, {{0, 0}, {20, 0}, {20, 14}, {0, 14}}), 2.0);
    };
    CASES["shell/round-consumed"] = [=] { return shelled(rounded_plate_box(), {{10, 7, 10}}, 3.0); };
    CASES["shell/round-shrunk-to-an-edge"] = [=] { return shelled(rounded_plate_box(), {{10, 7, 10}}, 2.0); };
    CASES["shell/rounded-tray"] = [=] { return shelled(rounded_plate_box(), {{10, 7, 10}}, 1.0); };
    CASES["shell/rounded-frustum-hollowed-past-its-rounds"] = [=] { return shelled(rounded_frustum_solid(), {}, 2.0); };
    CASES["shell/rounded-hemisphere-hollowed-past-its-round"] = [=] { return shelled(rounded_hemi_solid(), {}, 2.0); };
    CASES["shell/rounded-puck-hollowed-past-its-rounds"] = [=] { return shelled(rounded_puck_solid(), {}, 3.0); };
}

// ─────────────────────────────── edit ───────────────────────────────

// Every face of `after` whose surface does not lie on any face of `before`: the faces a boolean, fillet or chamfer added.
static std::vector<int> new_faces(const BRep& before, const BRep& after) {
    std::vector<Surface> base;
    for (int f = 0; f < before.face_count(); ++f) {
        const Surface& raw = before.m_surfaces[before.m_faces[f].surface_index];
        Surface s = raw.kind() == Surface::Kind::Nurbs ? Surface::recognized(raw.nurbs(), 1e-8) : raw;
        if (s.kind() == Surface::Kind::Plane) s.set_domain(0, -1e5, 1e5), s.set_domain(1, -1e5, 1e5);
        else if (s.kind() == Surface::Kind::Cylinder) s.set_domain(0, 0, 2 * PI), s.set_domain(1, -1e5, 1e5);
        else if (s.kind() == Surface::Kind::Sphere) s.set_domain(0, 0, 2 * PI), s.set_domain(1, -0.5 * PI, 0.5 * PI);
        else if (s.kind() == Surface::Kind::Torus) s.set_domain(0, 0, 2 * PI), s.set_domain(1, 0, 2 * PI);
        else if (s.kind() == Surface::Kind::Cone && std::abs(std::sin(s.minor())) > 1e-9) {
            const double va = -s.radius() / std::sin(s.minor());
            s.set_domain(0, 0, 2 * PI);
            if (std::sin(s.minor()) > 0) s.set_domain(1, va, va + 1e5);
            else s.set_domain(1, va - 1e5, va);
        }
        base.push_back(std::move(s));
    }
    std::vector<int> added;
    for (int f = 0; f < after.face_count(); ++f) {
        Point p_in;
        Vector n_in;
        if (!brep_near::face_interior_sample(after, f, p_in, n_in)) continue;
        n_in = n_in.normalized();
        std::vector<Point> pts = {p_in};
        for (const BRepRef& wr : after.m_faces[f].wires)
            for (const BRepRef& r : after.m_wires[wr.index].edges) {
                if (after.m_edges[r.index].degenerated || after.m_edges[r.index].curve_3d_index < 0) continue;
                Curve ec = after.edge_curve(r.index);
                pts.push_back(ec.point_at(0.5 * (ec.domain().first + ec.domain().second)));
            }
        bool on_before = false;
        for (const Surface& sb : base) {
            const auto [u, v] = sb.closest_parameters(p_in);
            if (sb.point_at(u, v).distance(p_in) > 1e-4) continue;
            const Vector nb = sb.normal_at(u, v);
            if (nb.magnitude() > 0.5 && std::abs(nb.normalized().dot(n_in)) < 1.0 - 1e-3) continue;
            bool all_on = true;
            for (const Point& q : pts)
                if (sb.distance(q) > 2e-4) { all_on = false; break; }
            if (all_on) { on_before = true; break; }
        }
        if (!on_before) added.push_back(f);
    }
    return added;
}

static std::vector<int> circle_edges(const BRep& b, double radius, double z_at = 1e300, bool horizontal = false) {
    std::vector<int> found;
    for (int e = 0; e < b.edge_count(); ++e) {
        if (b.m_edges[e].curve_3d_index < 0 || b.m_edges[e].degenerated) continue;
        Curve raw = b.edge_curve(e);
        Curve c = raw.kind() == Curve::Kind::Nurbs ? Curve::recognized(raw.nurbs(), 1e-8) : raw;
        if (c.kind() == Curve::Kind::Circle && std::abs(c.radius() - radius) < 1e-5
            && (z_at > 1e200 || std::abs(c.origin()[2] - z_at) < 1e-5)
            && (!horizontal || std::abs(c.z()[2]) > 0.9))
            found.push_back(e);
    }
    return found;
}

static BRep deleted(const BRep& s, const std::vector<int>& faces) {
    return attempt("brep_tweak::delete_faces", s, [&] { return brep_tweak::delete_faces(s, faces); });
}

static BRep deleted_feature(const BRep& before, const BRep& after) {
    return deleted(after, new_faces(before, after));
}

static void cases_edit() {
    auto shaft = [] { return cylz(5, 0, 0, 0, 20); };

    CASES["edit/ball-flat-deleted"] = [] {
        BRep b = ball(5, {0, 0, 0});
        return deleted_feature(b, D(b, box(-6, -6, 3, 6, 6, 6)));
    };
    CASES["edit/ball-on-plate-root-bevel-deleted"] = [] {
        BRep base = U(cylz(8, 0, 0, -2, 0), ball(3, {0, 0, 1}));
        return deleted_feature(base, U(base, frustum(4, 3, {0, 0, 0}, {0, 0, 1})));
    };
    CASES["edit/ball-on-plate-root-round-deleted"] = [] {
        BRep base = U(cylz(8, 0, 0, -2, 0), ball(3, {0, 0, 1}));
        return deleted_feature(base, rounded(base, circle_edges(base, std::sqrt(8.0), 0.0), 1.0));
    };
    CASES["edit/blind-bore-floor-bevel-deleted"] = [] {
        BRep b = box(-10, -10, 0, 10, 10, 10);
        BRep sharp = D(b, cylz(4, 0, 0, 4, 11));
        BRep part = D(b, U(cylz(4, 0, 0, 5, 11), frustum(3, 4, {0, 0, 4}, {0, 0, 1})));
        return deleted_feature(sharp, part);
    };
    CASES["edit/blind-bore-floor-round-deleted"] = [] {
        BRep sharp = D(box(-10, -10, 0, 10, 10, 10), cylz(4, 0, 0, 4, 11));
        return deleted_feature(sharp, rounded(sharp, circle_edges(sharp, 4.0, 4.0), 1.0));
    };
    CASES["edit/block-bevel-deleted"] = [] {
        BRep b = box(0, 0, 0, 20, 10, 10);
        return deleted_feature(b, brep_chamfer::chamfer(b, {{edge_at(b, {20, 5, 10}), 3, 3}}));
    };
    CASES["edit/block-edge-round-deleted"] = [] {
        BRep b = box(0, 0, 0, 20, 10, 10);
        return deleted_feature(b, rounded(b, std::vector<V3>{{20, 5, 10}}, 2.0));
    };
    CASES["edit/block-top-moved-up"] = [] {
        BRep b = D(box(0, 0, 0, 40, 30, 10), cylz(5, 20, 15, -1, 11));
        return brep_tweak::move(b, {{face_through(b, {5, 5, 10}), 6}});
    };
    CASES["edit/block-two-rounds-deleted"] = [] {
        BRep b = box(0, 0, 0, 20, 10, 10);
        return deleted_feature(b, rounded(b, std::vector<V3>{{10, 0, 10}, {10, 10, 10}}, 2.0));
    };
    CASES["edit/boss-deleted"] = [] {
        BRep plate = cylz(8, 0, 0, -4, 0);
        return deleted_feature(plate, U(plate, cylz(3, 0, 0, 0, 8)));
    };
    CASES["edit/boss-root-round-deleted"] = [] {
        BRep base = U(cylz(8, 0, 0, -4, 0), cylz(3, 0, 0, 0, 8));
        return deleted_feature(base, rounded(base, circle_edges(base, 3.0, 0.0), 1.0));
    };
    CASES["edit/box-every-round-deleted"] = [] {
        BRep b = box(0, 0, 0, 20, 16, 12);
        return deleted_feature(b, rounded_all(b, 2.0));
    };
    CASES["edit/countersink-deleted"] = [] {
        BRep drilled = D(box(0, 0, 0, 20, 10, 10), cylz(2, 10, 5, -1, 11));
        return deleted_feature(drilled, D(drilled, frustum(2, 5, {10, 5, 8}, {0, 0, 3})));
    };
    CASES["edit/cube-corner-rounds-deleted"] = [] {
        BRep b = box(0, 0, 0, 10, 10, 10);
        return deleted_feature(b, rounded(b, std::vector<V3>{{10, 5, 10}, {5, 10, 10}, {10, 10, 5}}, 2.0));
    };
    CASES["edit/cylinder-both-rims-rounds-deleted"] = [] {
        BRep b = cylz(6, 0, 0, 0, 10);
        return deleted_feature(b, rounded(b, circle_edges(b, 6.0), 2.0));
    };
    CASES["edit/cylinder-rim-bevel-deleted"] = [] {
        BRep b = cylz(6, 0, 0, 0, 10);
        return deleted_feature(b, brep_chamfer::chamfer(b, {{edge_at(b, {0, 6, 10}), 2, 2}}));
    };
    CASES["edit/cylinder-rim-round-deleted"] = [] {
        BRep b = cylz(6, 0, 0, 0, 10);
        return deleted_feature(b, rounded(b, circle_edges(b, 6.0, 10.0), 2.0));
    };
    CASES["edit/domed-post-cap-turned-rounds-deleted"] = [] {
        BRep dome = moved(D(ball(5, {0, 0, 3}), box(-6, -6, -3, 6, 6, 6)), Xform::rotation_z(1.5));
        BRep base = U(cylz(4, 0, 0, 0, 6), dome);
        return deleted_feature(base, rounded(base, circle_edges(base, 4.0, 6.0), 1.0));
    };
    CASES["edit/domed-post-round-deleted"] = [] {
        BRep dome = D(ball(5, {0, 0, 3}), box(-6, -6, -3, 6, 6, 6));
        BRep base = U(cylz(4, 0, 0, 0, 6), dome);
        return deleted_feature(base, rounded(base, circle_edges(base, 4.0, 6.0), 1.0));
    };
    CASES["edit/double-frustum-ridge-round-deleted"] = [] {
        BRep base = U(frustum(3, 5, {0, 0, 0}, {0, 0, 4}), frustum(5, 2, {0, 0, 4}, {0, 0, 4}));
        return deleted_feature(base, rounded(base, circle_edges(base, 5.0, 4.0), 1.0));
    };
    CASES["edit/double-frustum-turned-rounds-deleted"] = [] {
        BRep base = U(frustum(3, 5, {0, 0, 0}, {0, 0, 4}), moved(frustum(5, 2, {0, 0, 4}, {0, 0, 4}), Xform::rotation_z(2.0)));
        return deleted_feature(base, rounded(base, circle_edges(base, 5.0, 4.0), 1.0));
    };
    CASES["edit/frustum-flat-deleted"] = [] {
        BRep fr = frustum(6, 3, {0, 0, 0}, {0, 0, 20});
        return deleted_feature(fr, D(fr, box(-7, -7, -1, 7, -4, 21)));
    };
    CASES["edit/frustum-rim-bevel-deleted"] = [] {
        BRep part = U(frustum(6, 3.5, {0, 0, 0}, {0, 0, 5}), frustum(3.5, 2, {0, 0, 5}, {0, 0, 1}));
        return deleted(part, {face_through(part, {2.75, 0, 5.5})});
    };
    CASES["edit/frustum-rim-round-deleted"] = [] {
        BRep fr = frustum(6, 3, {0, 0, 0}, {0, 0, 6});
        return deleted_feature(fr, rounded(fr, circle_edges(fr, 3.0, 6.0), 1.0));
    };
    CASES["edit/frustum-ring-groove-deleted"] = [] {
        BRep fr = frustum(6, 3, {0, 0, 0}, {0, 0, 20});
        BRep tool = D(cylz(10, 0, 0, 8, 12), cylz(4, 0, 0, 7, 13));
        return deleted_feature(fr, D(fr, tool));
    };
    CASES["edit/half-torus-both-rims-rounds-deleted"] = [] {
        BRep half = D(torus(6, 2), box(-10, -10, -3, 10, 10, 0));
        return deleted_feature(half, rounded(half, edges_at_height(half, 0.0), 0.5));
    };
    CASES["edit/half-torus-outer-rim-round-deleted"] = [] {
        BRep half = D(torus(6, 2), box(-10, -10, -3, 10, 10, 0));
        return deleted_feature(half, rounded(half, circle_edges(half, 8.0, 0.0, true), 0.5));
    };
    CASES["edit/hemisphere-rim-round-deleted"] = [] {
        BRep half = D(ball(5, {0, 0, 0}), box(-6, -6, -6, 6, 6, 0));
        return deleted_feature(half, rounded(half, circle_edges(half, 5.0, 0.0, true), 1.0));
    };
    CASES["edit/hole-both-rim-rounds-deleted"] = [] {
        BRep drilled = D(box(0, 0, 0, 20, 10, 10), cylz(2, 10, 5, -1, 11));
        return deleted_feature(drilled, rounded(drilled, circle_edges(drilled, 2.0), 1.0));
    };
    CASES["edit/hole-deleted"] = [] {
        BRep b = box(0, 0, 0, 20, 10, 10);
        return deleted_feature(b, D(b, cylz(3, 10, 5, -1, 11)));
    };
    CASES["edit/hole-rim-round-deleted"] = [] {
        BRep drilled = D(box(0, 0, 0, 20, 10, 10), cylz(2, 10, 5, -1, 11));
        return deleted_feature(drilled, rounded(drilled, circle_edges(drilled, 2.0, 10.0), 1.0));
    };
    CASES["edit/hole-widened"] = [] {
        BRep b = D(box(0, 0, 0, 40, 30, 8), cylz(5, 20, 15, -1, 9));
        return brep_tweak::move(b, {{face_through(b, {25, 15, 4}), -2}});
    };
    CASES["edit/holes-widened-until-merged"] = [] {
        BRep b = D(D(box(0, 0, 0, 40, 30, 8), cylz(3, 15, 15, -1, 9)), cylz(3, 25, 15, -1, 9));
        return attempt("brep_tweak::move", b, [&] {
            return brep_tweak::move(b, {{face_through(b, {18, 15, 4}), -3.0}, {face_through(b, {28, 15, 4}), -3.0}});
        });
    };
    CASES["edit/hub-keyway-deleted"] = [] {
        BRep hub = D(cylz(10, 0, 0, 0, 20), cylz(4, 0, 0, -1, 21));
        return deleted_feature(hub, D(hub, box(-1, -5, -1, 1, 0, 21)));
    };
    CASES["edit/l-block-inside-round-deleted"] = [] {
        BRep l = xy_prism({{0, 0}, {20, 0}, {20, 5}, {5, 5}, {5, 15}, {0, 15}}, 8);
        return deleted_feature(l, rounded(l, uprights(l, {{5, 5}}), 2.0));
    };
    CASES["edit/l-block-riser-moved"] = [] {
        BRep b = brep_sweep::extrude(brep_sweep::face(xz_polygon({{0, 0}, {40, 0}, {40, 10}, {15, 10}, {15, 30}, {0, 30}})), Vector(0, 20, 0));
        return brep_tweak::move(b, {{face_through(b, {15, 10, 20}), 10}});
    };
    CASES["edit/l-block-step-deleted"] = [] {
        BRep l = xy_prism({{0, 0}, {20, 0}, {20, 5}, {5, 5}, {5, 15}, {0, 15}}, 8);
        return deleted(l, {face_through(l, {12, 5, 4}), face_through(l, {5, 10, 4})});
    };
    CASES["edit/open-slot-deleted"] = [] {
        BRep b = box(0, 0, 0, 20, 10, 10);
        BRep cutter = at(brep_sweep::extrude(brep_sweep::face({seg(Point(8, -1, 0), Point(12, -1, 0)), seg(Point(12, -1, 0), Point(12, 5, 0)),
                                                               arc_xy(10, 5, 2, 0, 180), seg(Point(8, 5, 0), Point(8, -1, 0))}),
                                             Vector(0, 0, 12)),
                         {0, 0, -1});
        return deleted_feature(b, D(b, cutter));
    };
    CASES["edit/rounded-block-top-moved-up"] = [] {
        BRep b = box(0, 0, 0, 40, 30, 10);
        BRep r = rounded(b, std::vector<V3>{{20, 30, 10}}, 3.0);
        return attempt("brep_tweak::transform", r, [&] {
            std::vector<int> fs = new_faces(b, r);
            fs.push_back(face_through(r, {20, 15, 10}));
            return brep_tweak::transform(r, fs, Xform::translation(0, 0, 6));
        });
    };
    CASES["edit/rounded-box-top-rim-chain-deleted"] = [] {
        BRep b = box(0, 0, 0, 20, 12, 8);
        BRep c = rounded(b, uprights(b, {{0, 0}, {20, 0}, {20, 12}, {0, 12}}), 3.0);
        return deleted_feature(c, rounded(c, edges_at_height(c, 8.0), 1.0));
    };
    CASES["edit/rounded-frustum-rounds-deleted"] = [] {
        BRep fr = frustum(6, 3, {0, 0, 0}, {0, 0, 6});
        std::vector<int> rims = circle_edges(fr, 6.0);
        for (int e : circle_edges(fr, 3.0)) rims.push_back(e);
        return deleted_feature(fr, rounded(fr, rims, 1.5));
    };
    CASES["edit/rounded-frustum-top-round-deleted"] = [] {
        BRep fr = frustum(6, 3, {0, 0, 0}, {0, 0, 6});
        BRep bot = rounded(fr, circle_edges(fr, 6.0, 0.0), 1.5);
        return deleted_feature(bot, rounded(bot, circle_edges(bot, 3.0, 6.0), 1.5));
    };
    CASES["edit/shaft-flat-deleted"] = [=] {
        BRep s = shaft();
        return deleted_feature(s, D(s, box(-6, -6, -1, 6, -4, 21)));
    };
    CASES["edit/shaft-open-keyway-deleted"] = [=] {
        BRep s = shaft();
        return deleted_feature(s, D(s, box(-1, -6, 8, 1, -3, 21)));
    };
    CASES["edit/shaft-ring-groove-deleted"] = [=] {
        BRep s = shaft();
        return deleted_feature(s, D(s, D(cylz(6, 0, 0, 8, 12), cylz(4, 0, 0, 7, 13))));
    };
    CASES["edit/shaft-round-groove-deleted"] = [=] {
        BRep s = shaft();
        return deleted_feature(s, D(s, torus(5, 1.5, {0, 0, 10})));
    };
    CASES["edit/shaft-two-flats-deleted"] = [=] {
        BRep s = shaft();
        return deleted_feature(s, D(D(s, box(4, -6, -1, 7, 6, 21)), box(-7, -6, -1, -4, 6, 21)));
    };
    CASES["edit/shaft-v-groove-deleted"] = [=] {
        BRep s = shaft();
        BRep tool = brep_sweep::revolve(brep_sweep::face(xz_polygon({{3, 10}, {7, 6}, {7, 14}})), Point(0, 0, 0), Vector(0, 0, 1), 2 * PI);
        return deleted_feature(s, D(s, tool));
    };
    CASES["edit/side-notch-deleted"] = [] {
        BRep b = box(0, 0, 0, 20, 10, 10);
        return deleted_feature(b, D(b, cylz(3, 10, 0, -1, 11)));
    };
    CASES["edit/tube-bore-ring-groove-deleted"] = [] {
        BRep tubed = D(cylz(10, 0, 0, 0, 20), cylz(4, 0, 0, -1, 21));
        return deleted_feature(tubed, D(tubed, cylz(6, 0, 0, 8, 12)));
    };
    CASES["edit/turned-post-cone-turned-rounds-deleted"] = [] {
        BRep base = U(cylz(5, 0, 0, 0, 6), moved(frustum(5, 2, {0, 0, 6}, {0, 0, 4}), Xform::rotation_z(1.0)));
        return deleted_feature(base, rounded(base, circle_edges(base, 5.0, 6.0), 1.0));
    };
    CASES["edit/turned-post-round-deleted"] = [] {
        BRep base = U(cylz(5, 0, 0, 0, 6), frustum(5, 2, {0, 0, 6}, {0, 0, 4}));
        return deleted_feature(base, rounded(base, circle_edges(base, 5.0, 6.0), 1.0));
    };
}

// ─────────────────────────────── cnc ───────────────────────────────

static BRep union_tree(std::vector<BRep> solids) {
    if (solids.empty()) return BRep();
    while (solids.size() > 1) {
        std::vector<BRep> next;
        next.reserve((solids.size() + 1) / 2);
        for (size_t i = 0; i + 1 < solids.size(); i += 2) next.push_back(U(solids[i], solids[i + 1]));
        if (solids.size() % 2 == 1) next.push_back(std::move(solids.back()));
        solids = std::move(next);
    }
    return std::move(solids[0]);
}

static void cases_cnc() {
    auto slide_move = [](const BRep& tool, V3 a, V3 b) {
        return brep_sweep::slide(at(tool, a), Vector(b.x - a.x, b.y - a.y, b.z - a.z));
    };
    auto turn_move = [](const BRep& tool, V3 a, V3 center, double angle) {
        return brep_sweep::turn(at(tool, a), Point(center.x, center.y, 0.0), Z3, angle);
    };
    auto bull_mill = [](double radius, double corner, double length) {
        const double f = radius - corner, s = corner * std::sqrt(0.5);
        return turned({seg(O3, xz(f, 0)), brep_sweep::arc(xz(f, 0), xz(f + s, corner - s), xz(radius, corner)),
                       seg(xz(radius, corner), xz(radius, length)), seg(xz(radius, length), xz(0, length)), seg(xz(0, length), O3)});
    };
    auto ball_mill = [](double r, double length) {
        const double s = r * std::sqrt(0.5);
        return turned({brep_sweep::arc(O3, xz(s, r - s), xz(r, r)),
                       seg(xz(r, r), xz(r, length)), seg(xz(r, length), xz(0, length)), seg(xz(0, length), O3)});
    };

    CASES["cnc/bull-nose-profile"] = [=] {
        const BRep plate = box(0, 0, -16, 120, 120, 0);
        const BRep mill = bull_mill(4.0, 1.5, 25.0);
        const double valley_r = std::sqrt(2500.0 - 1200.0 * std::sqrt(3.0)) - 12.0;
        auto about = [](double r, double deg) -> V3 {
            double a = deg * PI / 180.0;
            return {60.0 + r * std::cos(a), 60.0 + r * std::sin(a), 0.0};
        };
        auto toward = [](V3 a, V3 b, double r, double z) -> V3 {
            double d = std::hypot(b.x - a.x, b.y - a.y);
            return {a.x + r * (b.x - a.x) / d, a.y + r * (b.y - a.y) / d, z};
        };
        auto arc_move = [&](V3 from, V3 center, V3 to, bool ccw) {
            double a0 = std::atan2(from.y - center.y, from.x - center.x);
            double a1 = std::atan2(to.y - center.y, to.x - center.x);
            double sw = std::fmod((ccw ? a1 - a0 : a0 - a1) + 4.0 * PI, 2.0 * PI);
            if (sw <= 1e-9) sw = 2.0 * PI;
            return turn_move(mill, from, center, ccw ? sw : -sw);
        };
        std::vector<BRep> lap_arcs;
        V3 cur{102.0, 60.0, 0.0};
        for (int k = 0; k < 6; ++k) {
            V3 lobe = about(30.0, 60.0 * k), dip = about(40.0, 60.0 * k + 30.0), after = about(30.0, 60.0 * k + 60.0);
            V3 p1 = toward(lobe, dip, 12.0, 0.0), p2 = toward(dip, after, valley_r, 0.0);
            lap_arcs.push_back(arc_move(cur, lobe, p1, true));
            lap_arcs.push_back(arc_move(p1, dip, p2, false));
            cur = p2;
        }
        lap_arcs.push_back(arc_move(cur, about(30.0, 0.0), {102.0, 60.0, 0.0}, true));
        const BRep lap0 = union_tree(std::move(lap_arcs));
        std::vector<BRep> cuts{slide_move(mill, {102.0, 60.0, 5.0}, {102.0, 60.0, -10.0})};
        for (double z : {-4.0, -8.0, -10.0})
            cuts.push_back(at(lap0, {0.0, 0.0, z}));
        return D(plate, union_tree(std::move(cuts)));
    };

    CASES["cnc/five-axis-dome"] = [=] {
        const BRep ball4 = ball_mill(4.0, 40.0);
        const BRep facer = cylz(5.0, 0.0, 0.0, 0.0, 40.0);
        const BRep drill25 = turned(xz_polygon({{0.0, 0.0}, {2.5, 2.5}, {2.5, 40.0}, {0.0, 40.0}}));
        auto dome_n = [](double lat, double lon) -> V3 {
            double l = lat * PI / 180.0, p = lon * PI / 180.0;
            return {std::cos(l) * std::cos(p), std::cos(l) * std::sin(p), std::sin(l)};
        };
        auto place_dome = [&](const BRep& tool, double lat, double lon, double dist) {
            V3 n = dome_n(lat, lon);
            return at(moved(tool, z_to(n)), {dist * n.x, dist * n.y, dist * n.z});
        };
        auto sew_pattern_z = [](const BRep& part, double lo_deg, double step_deg, int count, bool full_circle) {
            double alo = lo_deg * PI / 180.0, ahi = (lo_deg + step_deg) * PI / 180.0;
            Vector nlo(std::sin(alo), -std::cos(alo), 0.0), nhi(std::sin(ahi), -std::cos(ahi), 0.0);
            std::vector<int> lo_f, hi_f, ext_f;
            for (int f = 0; f < part.face_count(); ++f) {
                const Surface& s = part.m_surfaces[part.m_faces[f].surface_index];
                if (s.kind() == Surface::Kind::Plane && s.z().cross(nlo).magnitude() < 1e-6 && std::abs((s.origin() - O3).dot(nlo)) < 1e-4)
                    lo_f.push_back(f);
                else if (s.kind() == Surface::Kind::Plane && s.z().cross(nhi).magnitude() < 1e-6 && std::abs((s.origin() - O3).dot(nhi)) < 1e-4)
                    hi_f.push_back(f);
                else
                    ext_f.push_back(f);
            }
            BRep ext = brep_sew::faces(part, ext_f);
            std::vector<BRep> sheets;
            sheets.reserve(count + (full_circle ? 0 : 2));
            for (int i = 0; i < count; ++i)
                sheets.push_back(moved(ext, Xform::rotation_z(i * step_deg * PI / 180.0)));
            if (!full_circle) {
                sheets.push_back(brep_sew::faces(part, lo_f));
                sheets.push_back(moved(brep_sew::faces(part, hi_f), Xform::rotation_z((count - 1) * step_deg * PI / 180.0)));
            }
            try {
                return brep_sew::solid(sheets, 1e-6);
            } catch (const std::runtime_error&) {
                return brep_sew::solid(sheets, 1e-5);
            }
        };

        auto py = [](double x, double z) { return Point(x, -1.0, z); };
        const double s2 = 2.0 * std::sqrt(0.5);
        const BRep bull_y = brep_sweep::extrude(
            brep_sweep::face({
                seg(py(-6.0, 0.0), py(6.0, 0.0)),
                brep_sweep::arc(py(6.0, 0.0), py(6.0 + s2, 2.0 - s2), py(8.0, 2.0)),
                seg(py(8.0, 2.0), py(8.0, 40.0)),
                seg(py(8.0, 40.0), py(-8.0, 40.0)),
                seg(py(-8.0, 40.0), py(-8.0, 2.0)),
                brep_sweep::arc(py(-8.0, 2.0), py(-6.0 - s2, 2.0 - s2), py(-6.0, 0.0)),
            }),
            Vector(0.0, 4.0, 0.0));

        BRep slab = box(0.0, 0.0, 0.0, 50.0, 2.0, 45.0);
        for (double z : {41.0, 36.0, 31.0, 26.0, 21.0, 16.0, 11.0, 6.0}) {
            double rho = std::sqrt(std::max(0.0, 1600.0 - z * z));
            std::vector<double> radii;
            for (double r = rho + 9.0; r < 58.0; r += 12.0) radii.push_back(r);
            for (int i = int(radii.size()) - 1; i >= 0; --i)
                slab = D(slab, at(bull_y, {radii[i], 0.0, z}));
        }
        slab = D(slab, U(cyl(4.0, {0.0, -1.0, 44.0}, {0.0, 4.0, 0.0}), box(-4.0, -1.0, 44.0, 4.0, 3.0, 90.0)));
        for (int lat = 75; lat <= 89; ++lat) {
            double l = lat * PI / 180.0;
            slab = D(slab, cyl(4.0, {44.0 * std::cos(l), -1.0, 44.0 * std::sin(l)}, {0.0, 4.0, 0.0}));
        }
        int y0_face = -1;
        for (int f = 0; f < slab.face_count(); ++f) {
            const Surface& s = slab.m_surfaces[slab.m_faces[f].surface_index];
            if (s.kind() == Surface::Kind::Plane && std::abs(std::abs(s.z()[1]) - 1.0) < 1e-9 && std::abs(s.origin()[1]) < 1e-6) {
                y0_face = f;
                break;
            }
        }
        BRep slice = moved(brep_sweep::revolve(brep_sew::faces(slab, {y0_face}), O3, Z3, 2.0 * PI / 180.0),
                           Xform::rotation_z(-1.0 * PI / 180.0));

        V3 n3 = dome_n(3.0, 0.0), n75 = dome_n(75.0, 0.0);
        slice = D(slice, brep_sweep::slide(place_dome(ball4, 3.0, 0.0, 90.0), Vector(-50.0 * n3.x, -50.0 * n3.y, -50.0 * n3.z)));
        slice = D(slice, brep_sweep::turn(place_dome(ball4, 3.0, 0.0, 40.0), O3, Vector(0.0, -1.0, 0.0), 72.0 * PI / 180.0));
        slice = D(slice, brep_sweep::slide(place_dome(ball4, 75.0, 0.0, 40.0), Vector(50.0 * n75.x, 50.0 * n75.y, 50.0 * n75.z)));

        BRep sector = sew_pattern_z(slice, -1.0, 2.0, 15, false);
        V3 n40 = dome_n(40.0, 15.0);
        sector = D(sector, brep_sweep::slide(place_dome(facer, 40.0, 15.0, 70.0), Vector(-31.5 * n40.x, -31.5 * n40.y, -31.5 * n40.z)));
        sector = D(sector, brep_sweep::slide(place_dome(drill25, 40.0, 15.0, 70.0), Vector(-40.0 * n40.x, -40.0 * n40.y, -40.0 * n40.z)));
        return sew_pattern_z(sector, -1.0, 30.0, 12, true);
    };

    CASES["cnc/flat-end-mill-profile"] = [=] {
        const BRep plate = box(0, 0, -15, 120, 90, 0);
        const BRep mill = cylz(3, 0, 0, 0, 20);
        const std::vector<std::array<double, 2>> cross{
            {45, 10}, {75, 10}, {75, 30}, {100, 30}, {100, 60}, {75, 60},
            {75, 80}, {45, 80}, {45, 60}, {20, 60},  {20, 30},  {45, 30}};
        const size_t n = cross.size();
        const double R = 6.0;
        std::vector<V3> tin(n), tout(n), cen(n);
        std::vector<double> ang(n);
        for (size_t k = 0; k < n; ++k) {
            auto p0 = cross[(k + n - 1) % n], p1 = cross[k], p2 = cross[(k + 1) % n];
            double ulen = std::hypot(p1[0] - p0[0], p1[1] - p0[1]);
            double vlen = std::hypot(p2[0] - p1[0], p2[1] - p1[1]);
            double ux = (p1[0] - p0[0]) / ulen, uy = (p1[1] - p0[1]) / ulen;
            double vx = (p2[0] - p1[0]) / vlen, vy = (p2[1] - p1[1]) / vlen;
            tin[k] = {p1[0] - R * ux, p1[1] - R * uy, 0.0};
            tout[k] = {p1[0] + R * vx, p1[1] + R * vy, 0.0};
            cen[k] = {p1[0] + R * (vx - ux), p1[1] + R * (vy - uy), 0.0};
            ang[k] = (ux * vy - uy * vx) > 0.0 ? 0.5 * PI : -0.5 * PI;
        }
        std::vector<BRep> cuts;
        double prev_z = 5.0;
        for (double z : {-3.0, -6.0, -9.0}) {
            cuts.push_back(slide_move(mill, {60, 10, prev_z}, {60, 10, z}));
            cuts.push_back(slide_move(mill, {60, 10, z}, {tin[1].x, tin[1].y, z}));
            for (size_t k = 1; k < n; ++k) {
                cuts.push_back(turn_move(mill, {tin[k].x, tin[k].y, z}, cen[k], ang[k]));
                size_t nk = (k + 1) % n;
                cuts.push_back(slide_move(mill, {tout[k].x, tout[k].y, z}, {tin[nk].x, tin[nk].y, z}));
            }
            cuts.push_back(turn_move(mill, {tin[0].x, tin[0].y, z}, cen[0], ang[0]));
            cuts.push_back(slide_move(mill, {tout[0].x, tout[0].y, z}, {60, 10, z}));
            prev_z = z;
        }
        cuts.push_back(slide_move(mill, {60, 10, -9}, {60, 10, 5}));
        return D(plate, union_tree(std::move(cuts)));
    };

    CASES["cnc/pocket-with-an-island"] = [=] {
        const BRep plate = box(0, 0, -20, 160, 110, 0);
        const BRep mill5 = cylz(5, 0, 0, 0, 30);
        const BRep mill3 = cylz(3, 0, 0, 0, 30);
        const BRep drill4 = brep_sweep::revolve(
            brep_sweep::face(brep_sweep::polygon({Point(0, 0, 0), Point(4, 0, 4), Point(4, 0, 30), Point(0, 0, 30)})),
            O3, Z3);

        BRep res = plate;
        for (double z : {-4.0, -8.0, -12.0}) {
            std::vector<BRep> walls{
                slide_move(mill5, {80, 25, z}, {128, 25, z}),
                turn_move(mill5, {128, 25, z}, {128, 32, 0}, 0.5 * PI),
                slide_move(mill5, {135, 32, z}, {135, 78, z}),
                turn_move(mill5, {135, 78, z}, {128, 78, 0}, 0.5 * PI),
                slide_move(mill5, {128, 85, z}, {32, 85, z}),
                turn_move(mill5, {32, 85, z}, {32, 78, 0}, 0.5 * PI),
                slide_move(mill5, {25, 78, z}, {25, 32, z}),
                turn_move(mill5, {25, 32, z}, {32, 32, 0}, 0.5 * PI),
                slide_move(mill5, {32, 25, z}, {80, 25, z}),
            };
            res = D(D(res, union_tree(std::move(walls))), turn_move(mill5, {80, 55, z}, {60, 55, 0}, -2.0 * PI));
            for (int k = 0; k <= 14; ++k) {
                double y = 26.0 + 4.0 * k;
                double off = y < 32.0 ? 32.0 - y : (y > 78.0 ? y - 78.0 : 0.0);
                double xl = 32.0 - std::sqrt(49.0 - off * off), xr = 160.0 - xl;
                if (y > 35.0 && y < 75.0) {
                    double dxi = std::sqrt(400.0 - (y - 55.0) * (y - 55.0));
                    res = D(res, slide_move(mill5, {xl, y, z}, {60.0 - dxi, y, z}));
                    res = D(res, slide_move(mill5, {60.0 + dxi, y, z}, {xr, y, z}));
                } else {
                    res = D(res, slide_move(mill5, {xl, y, z}, {xr, y, z}));
                }
            }
        }
        for (double bz : {-3.0, -6.0}) {
            res = D(res, U(slide_move(mill3, {60, 55, bz}, {66, 55, bz}),
                           turn_move(mill3, {66, 55, bz}, {60, 55, 0}, 2.0 * PI)));
        }
        std::vector<BRep> holes;
        for (auto [hx, hy] : std::vector<std::array<double, 2>>{{8, 8}, {152, 8}, {152, 102}, {8, 102}})
            holes.push_back(slide_move(drill4, {hx, hy, 5}, {hx, hy, -14}));
        return D(res, union_tree(std::move(holes)));
    };

    CASES["cnc/ball-end-surface-raster"] = [=] {
        auto slide_ball = [](V3 a, V3 b) {
            V3 d{b.x - a.x, b.y - a.y, b.z - a.z};
            return brep_sweep::slide(ball(3.0, {a.x, a.y, a.z + 3.0}, d), Vector(d.x, d.y, d.z));
        };
        auto f = [](double x, double y) { return -5.0 + 4.0 * std::sin(PI * x / 50.0) * std::sin(PI * y / 40.0); };
        auto rot180 = [](const BRep& b, double cx, double cy) {
            return moved(b, Xform::translation(cx, cy, 0.0) * (Xform::rotation_z(PI) * Xform::translation(-cx, -cy, 0.0)));
        };

        std::vector<BRep> left_p(12), right_p(12);
        left_p[0] = slide_ball({-5.0, 0.0, -5.0}, {55.0, 0.0, -5.0});
        right_p[0] = slide_ball({45.0, 0.0, -5.0}, {105.0, 0.0, -5.0});
        for (int j = 1; j <= 10; ++j) {
            double y = 2.0 * j;
            std::vector<BRep> bl(6), br(6);
            for (int m = 0; m < 6; ++m) {
                double x0 = -5.0 + 5.0 * m, x1 = x0 + 5.0;
                bl[m] = slide_ball({x0, y, f(x0, y)}, {x1, y, f(x1, y)});
                double q0 = 75.0 + 5.0 * m, q1 = q0 + 5.0;
                br[m] = slide_ball({q0, y, f(q0, y)}, {q1, y, f(q1, y)});
            }
            BRep hal = union_tree(std::move(bl)), har = union_tree(std::move(br));
            left_p[j] = U(hal, rot180(hal, 25.0, y));
            right_p[j] = U(rot180(har, 75.0, y), har);
        }
        left_p[11] = at(left_p[9], {0.0, 4.0, 0.0});
        right_p[11] = at(right_p[9], {0.0, 4.0, 0.0});

        BRep q11 = box(0.0, 0.0, -20.0, 50.0, 20.0, 0.0);
        for (int j = 0; j <= 11; ++j)
            q11 = D(q11, left_p[j]);

        std::vector<BRep> hboxes{
            box(52.0, 2.0, -1.8, 98.0, 21.0, 1.0),
            box(59.0, 7.0, -2.8, 91.0, 21.0, 1.0),
            box(65.0, 12.0, -3.8, 85.0, 21.0, 1.0),
        };
        BRep q21 = D(box(50.0, 0.0, -20.0, 100.0, 20.0, 0.0), union_tree(std::move(hboxes)));
        for (int j = 0; j <= 11; ++j)
            q21 = D(q21, right_p[j]);

        BRep half_y = U(U(q11, rot180(q11, 25.0, 20.0)), U(q21, rot180(q21, 75.0, 20.0)));
        return U(half_y, rot180(half_y, 50.0, 40.0));
    };
}

// Categories and cases this runner does not build, and why.
static std::string refusal(const std::string& id) {
    auto r = REFUSE.find(id);
    if (r != REFUSE.end()) return r->second;
    std::string cat = id.substr(0, id.find('/'));
    if (cat == "swept" || cat == "cnc")
        return "not built: brep_sweep::slide, turn and screw sweep a solid where its faces meet the motion along planes; no spline path, no torus, no non-planar contact, no two motions at once";
    if (cat == "scale" && (id.find("screwed") != std::string::npos || id.find("spun") != std::string::npos))
        return "brep_sweep::slide, turn and screw do not build non-planar contacts";
    return "not written in this runner";
}

// ─────────────────────────────── runner ───────────────────────────────

static void pause_if_warm() {
    if (std::getenv("BREP_BENCH_WARM")) std::raise(SIGSTOP);
}

static std::string jstr(const std::string& s) {
    std::string o = "\"";
    for (char c : s) {
        if (c == '"' || c == '\\') o += '\\', o += c;
        else if (c == '\n' || c == '\r' || c == '\t') o += ' ';
        else o += c;
    }
    return o + "\"";
}

static void write_stl(const BRep& b, const std::string& path) {
    auto [pts, faces] = b.mesh().to_vertices_and_faces();
    std::ofstream f(path);
    f.precision(17);
    f << "solid s\n";
    for (const auto& t : faces) {
        if (t.size() != 3) continue;
        f << " facet normal 0 0 0\n  outer loop\n";
        for (size_t i : t) f << "   vertex " << pts[i][0] << " " << pts[i][1] << " " << pts[i][2] << "\n";
        f << "  endloop\n endfacet\n";
    }
    f << "endsolid s\n";
}

int main(int argc, char** argv) {
    if (argc >= 2 && std::string(argv[1]) == "--version") {
        std::cout << "laika_cpp (bop::apply), brep-bench runner 0.1" << std::endl;
        return 0;
    }
    if (argc >= 2 && std::string(argv[1]) == "--list") {
        cases_boolean(), cases_primitives(), cases_tangent(), cases_scale_singular_parts(), cases_offset_shell_thicken(), cases_nurbs(), cases_constructed(), cases_chamfer(), cases_draft(), cases_fillet(), cases_edit(), cases_cnc();
        for (auto& [k, v] : CASES) std::cout << k << "\tbuilt" << (WORKAROUND.count(k) ? "\tworkaround: " + WORKAROUND[k] : "") << "\n";
        for (auto& [k, v] : REFUSE) std::cout << k << "\trefused\t" << v << "\n";
        return 0;
    }
    if (argc < 3) {
        std::cerr << "usage: bb_laika CASE OUT.stl [OUT.step] | --version | --list" << std::endl;
        return 2;
    }
    std::string id = argv[1], out_stl = argv[2], out_step = argc >= 4 ? argv[3] : "";
    cases_boolean(), cases_primitives(), cases_tangent(), cases_scale_singular_parts(), cases_offset_shell_thicken(), cases_nurbs(), cases_constructed(), cases_chamfer(), cases_draft(), cases_fillet(), cases_edit(), cases_cnc();
    auto it = CASES.find(id);
    std::string why = it == CASES.end() ? refusal(id) : "";
    if (it == CASES.end() && why.empty()) {
        std::cerr << "no implementation of " << id << std::endl;
        return 3;
    }
    pause_if_warm();
    auto t0 = std::chrono::steady_clock::now();
    auto seconds = [&] { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
    std::ostringstream reply;
    reply.precision(17);
    if (!why.empty()) {
        double t = seconds();
        reply << "{\"status\": \"refused\", \"reason\": " << jstr(why) << ", \"seconds\": " << t << "}";
    } else {
        BRep b;
        try {
            b = it->second();
        } catch (const std::exception& e) {
            g_declined = std::string("the constructor declined: ") + e.what();
        }
        std::string declined = g_declined;
        if (declined.empty() && !g_failure.empty() && !std::getenv("BB_AS_IS")) declined = "bop::Report::failure: " + g_failure;
        if (declined.empty() && b.face_count() == 0) declined = "bop::apply returned an empty result" + (g_failure.empty() ? std::string() : ": " + g_failure);
        if (!declined.empty()) {
            double t = seconds();
            reply << "{\"status\": \"refused\", \"reason\": " << jstr(declined) << ", \"seconds\": " << t << "}";
        } else if (!out_step.empty() && file_step::write_file_step_brep(b, out_step)) {
            double t = seconds();
            reply << "{\"status\": \"ok\", \"seconds\": " << t << "}";
        } else {
            double t = seconds();
            double volume = b.volume_exact();
            double area = 0.0;
            for (const Mesh& fm : b.face_meshes()) {
                area += fm.area();
            }
            write_stl(b, out_stl);
            reply << "{\"status\": \"ok\", \"volume\": " << volume << ", \"area\": " << area << ", \"valid\": "
                  << (b.is_solid() ? "true" : "false");
            if (!out_step.empty()) reply << ", \"step_error\": \"write_file_step_brep returned false\"";
            reply << ", \"seconds\": " << t << "}";
        }
    }
    std::cout << reply.str() << std::endl;
    if (!g_failure.empty()) std::cerr << "bop report failure: " << g_failure << std::endl;
    pause_if_warm();
    return 0;
}
