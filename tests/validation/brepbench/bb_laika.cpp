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
#include "brep_measure.h"
#include "brep_thicken.h"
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

// ─────────────────────────────── cases ───────────────────────────────

static std::map<std::string, std::function<BRep()>> CASES;
static std::map<std::string, std::string> WORKAROUND; // case -> what the kernel lacks (workarounds.toml)
static std::map<std::string, std::string> REFUSE;     // case -> why the kernel cannot build it

static void cases_boolean() {
    CASES["boolean/boss-on-a-lobe-of-the-same-radius"] = [] {
        // No extrude of a curved outline: the outline is the polygon through the lobe and blend centres, less the four
        // blend disks, with the two lobe disks, each taken as a prism (the polygon) or a cylinder.
        double a = 30.0 - 2.0 * std::sqrt(39.0);
        BRep plate = prism({{30, 0}, {a, 10}, {a, 4}, {-a, 4}, {-a, 10}, {-30, 0}, {-a, -10}, {-a, -4}, {a, -4}, {a, -10}}, 0, 10);
        for (double sx : {-1.0, 1.0})
            for (double sy : {-1.0, 1.0}) plate = D(plate, cylz(6, sx * a, sy * 10, -1, 11));
        plate = U(plate, cylz(10, -30, 0, 0, 10));
        plate = U(plate, cylz(10, 30, 0, 0, 10));
        return U(plate, cylz(10, 30, 0, 0, 30));
    };
    WORKAROUND["boolean/boss-on-a-lobe-of-the-same-radius"] = "no extrude of a curved outline";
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
    CASES["primitives/revolved-washer"] = [] { return D(cylz(10, 0, 0, 0, 4), cylz(6, 0, 0, -1, 5)); };
    WORKAROUND["primitives/revolved-washer"] = "no revolve";
    CASES["primitives/revolved-sector"] = [] {
        return I(D(cylz(10, 0, 0, 0, 4), cylz(6, 0, 0, -1, 5)), box(0, 0, -1, 11, 11, 5));
    };
    WORKAROUND["primitives/revolved-sector"] = "no revolve";
    CASES["primitives/sphere"] = [] { return BRep::create_sphere(5); };
    CASES["primitives/torus"] = [] { return BRep::create_torus(10, 2); };
    CASES["geometry/horn-torus"] = [] { return BRep::create_torus(5, 5); };
    CASES["geometry/torus-nearly-horn"] = [] { return BRep::create_torus(5, 4.99); };
    REFUSE["geometry/spindle-torus"] = "create_torus makes the self-crossing spindle surface, not the solid within 5 of the circle; no revolve";
    REFUSE["geometry/lemon"] = "no revolve, and create_torus gives the whole spindle surface, not its inner part";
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
    for (const char* c : {"tangent/ball-in-a-paraboloid-cup", "tangent/paraboloid-tip-a-ten-thousandth-high", "tangent/paraboloid-tip-on-face"})
        REFUSE[c] = "laika_cpp has no paraboloid primitive and no revolve of a curve";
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
    REFUSE["singular/saddle-drum-cut-level-through-its-saddle"] = "not written: needs a face on a given B-spline surface, which only BRep's low-level builders could make";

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
    CASES["parts/v-belt-pulley"] = [] {
        BRep s = U(cylz(12, 0, 0, -14, 14), cylz(28, 0, 0, -9, 9));
        s = D(s, cylz(6, 0, 0, -14, 14));
        // the revolved triangle, as the ring rho <= 28.5, |z| <= 6 less the two cones its flanks lie on
        // (no revolve; past rho = 28 the cutter differs from the triangle, but not inside the pulley)
        BRep flanks = U(frustum(22, 22 + 7.0 * 6 / 5, {0, 0, 0}, {0, 0, 6}), frustum(22, 22 + 7.0 * 6 / 5, {0, 0, 0}, {0, 0, -6}));
        BRep groove = D(cylz(28.5, 0, 0, -6, 6), flanks);
        return D(s, groove);
    };
    WORKAROUND["parts/v-belt-pulley"] = "no revolve";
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

// The face of b through p (the nearest by its tessellation).
static int face_through(const BRep& b, V3 p) {
    int best = -1;
    double nearest = 1e300;
    auto meshes = b.face_meshes();
    for (size_t i = 0; i < meshes.size(); ++i) {
        auto [pts, tris] = meshes[i].to_vertices_and_faces();
        for (const auto& t : tris)
            for (size_t k = 2; k < t.size(); ++k) {
                double d = distance_to_triangle(Point(p.x, p.y, p.z), pts[t[0]], pts[t[k - 1]], pts[t[k]]);
                if (d < nearest) nearest = d, best = int(i);
            }
    }
    return best;
}

static BRep grown(const BRep& s, double d) {
    return attempt("BRep::offset", s, [&] { return s.offset(d); });
}

// Shelled to a wall t thick (inward, or outward), open at the faces through the given points; none: a closed cavity,
// the solid less itself shrunk.
static BRep shelled(const BRep& s, const std::vector<V3>& open, double t, bool outward = false) {
    if (open.empty()) return D(s, grown(s, -t)); // hollow() without openings gives the inner body alone
    return attempt("BRep::hollow", s, [&] {
        std::vector<int> faces;
        for (V3 p : open) faces.push_back(face_through(s, p));
        return s.hollow(faces, outward ? t : -t);
    });
}

// The face of the solid s through p, alone, as a sheet (its normal the solid's outward one), thickened by t along it.
static BRep thickened(BRep s, V3 p, double t) {
    return attempt("brep_thicken::face", s, [&] {
        int f = face_through(s, p);
        BRepOrientation o = s.face_orientation(f);
        s.m_faces = {s.m_faces[f]};
        s.m_shells.clear();
        s.m_solids.clear();
        s.add_shell({{0, o}});
        return brep_thicken::face(s, t);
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
    REFUSE["offset/l-block-grown-sharp"] = "BRep::offset has no choice of join: sharp edges only through offset_convex, and this solid is not convex";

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
    CASES["shell/box-open-top-outward"] = [=] { return shelled(bx(), {top}, 1, true); };
    CASES["shell/box-open-top-outward-sharp"] = [=] { return shelled(bx(), {top}, 1, true); };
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
    CASES["shell/l-block-open-top"] = [=] { return shelled(prism(L, 0, 8), {{2, 2, 8}}, 1); };
    CASES["shell/l-block-open-top-sharp"] = [=] { return shelled(prism(L, 0, 8), {{2, 2, 8}}, 1); };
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
    for (const char* c : {"thicken/angle-bracket-inward", "thicken/angle-bracket-rounded", "thicken/angle-bracket-sharp", "thicken/bent-flange",
                          "thicken/bent-flange-past-its-bend", "thicken/cup-past-its-bend", "thicken/narrow-cup-thickened-twice-its-bend",
                          "thicken/open-box-inward", "thicken/open-box-outward-rounded", "thicken/open-box-outward-sharp",
                          "thicken/pan-thickened-three-times-its-bend", "thicken/v-bracket-sharp"})
        REFUSE[c] = "brep_thicken::face thickens one face; this sheet has several";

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
    CASES["chamfer/hole-through-post-at-plate-edge"] = [] {
        BRep s = D(U(box(-50, -50, 0, 50, 50, 20), cylz(15, 45, 0, 0, 40)), cylz(6, 45, 0, -1, 41));
        s = D(s, frustum(8.5, 6, {45, 0, -1}, {0, 0, 2.5}));
        return D(s, frustum(6, 8.5, {45, 0, 38.5}, {0, 0, 2.5}));
    };
    WORKAROUND["chamfer/hole-through-post-at-plate-edge"] = "no chamfer: each chamfer cut as the cone it lies on";
    CASES["draft/boss-on-plate"] = [] {
        return U(box(-20, -20, 0, 20, 20, 5), frustum(8, 8 - 12 * std::tan(4 * PI / 180), {0, 0, 5}, {0, 0, 12}));
    };
    WORKAROUND["draft/boss-on-plate"] = "no draft: the drafted boss built as the frustum it becomes";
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
    for (const char* c : {"nurbs/cuspidal-patch-sliced-through-its-cusp", "nurbs/folded-patch-notched-at-its-rim",
                          "nurbs/patch-over-a-near-layer-pierced", "nurbs/pinched-patch-sliced-beside-its-pinch"})
        REFUSE[c] = "not written in this runner: the block under part of a patch that is not a graph over a rectangle (curved walls)";
}

// Categories and cases this runner does not build, and why.
static std::string refusal(const std::string& id) {
    auto r = REFUSE.find(id);
    if (r != REFUSE.end()) return r->second;
    std::string cat = id.substr(0, id.find('/'));
    if (cat == "swept" || cat == "cnc") return "laika_cpp has no sweep of a solid along a path (slide, turn or screw)";
    if (cat == "sweep") return "laika_cpp has no sweep of a section along a path";
    if (cat == "fillet") return "laika_cpp has no fillet (rolling-ball blend)";
    if (cat == "chamfer") return "laika_cpp has no chamfer";
    if (cat == "draft") return "laika_cpp has no draft";
    if (cat == "loft") return "laika_cpp has no loft of sections into a solid";
    if (cat == "edit") return "laika_cpp has no direct edit that moves a solid's faces";
    if (cat == "fill") return "laika_cpp has no surface fill of a boundary";
    if (cat == "offset" || cat == "shell" || cat == "thicken")
        return "not written in this runner: its source needs a fillet, an ellipse, a revolve or a NURBS face";
    if (cat == "nurbs" || cat == "spline" || cat == "integration")
        return "not written in this runner: needs rational or revolved NURBS faces, built by hand with BRep's low-level builders";
    if (cat == "geometry") return "laika_cpp has no primitive for this surface and no extrude or revolve of a curve";
    if (cat == "parts") return "laika_cpp has no revolve, extrude of a curved outline, fillet or draft";
    if (cat == "feature") return "laika_cpp has no extrude or revolve up to a face";
    if (cat == "scale") {
        if (id.find("screwed") != std::string::npos || id.find("spun") != std::string::npos) return "laika_cpp has no sweep of a solid";
        if (id.find("grown") != std::string::npos) return "not written in this runner: offset cases not implemented here";
        if (id.find("rounded") != std::string::npos) return "laika_cpp has no fillet";
    }
    return "";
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
        cases_boolean(), cases_primitives(), cases_tangent(), cases_scale_singular_parts(), cases_offset_shell_thicken(), cases_nurbs();
        for (auto& [k, v] : CASES) std::cout << k << "\tbuilt" << (WORKAROUND.count(k) ? "\tworkaround: " + WORKAROUND[k] : "") << "\n";
        for (auto& [k, v] : REFUSE) std::cout << k << "\trefused\t" << v << "\n";
        return 0;
    }
    if (argc < 3) {
        std::cerr << "usage: bb_laika CASE OUT.stl [OUT.step] | --version | --list" << std::endl;
        return 2;
    }
    std::string id = argv[1], out_stl = argv[2], out_step = argc >= 4 ? argv[3] : "";
    cases_boolean(), cases_primitives(), cases_tangent(), cases_scale_singular_parts(), cases_offset_shell_thicken(), cases_nurbs();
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
        BRep b = it->second();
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
            for (const auto& fa : brep_measure::faces(b)) area += fa[0];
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
