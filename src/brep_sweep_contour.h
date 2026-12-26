#pragma once

#include "bop.h"
#include "brep_make.h"
#include "brep_sew.h"
#include "brep_sweep.h"
#include "closest.h"
#include "nurbs_hermite.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace laika_cpp::brep_sweep::contour_detail {

// ═══════════════════════════════════════════════════════════════════════════
// Constants and 2D parameter-box helpers
// ═══════════════════════════════════════════════════════════════════════════

constexpr BRepOrientation CF = BRepOrientation::Forward;
constexpr BRepOrientation CR = BRepOrientation::Reversed;
constexpr double CTURN = 2.0 * std::numbers::pi;
constexpr double CHALF = std::numbers::pi;

/// Throws a runtime error with `why` when `ok` is false.
inline void check_ok(bool ok, std::string_view why) {
    if (!ok)
        throw std::runtime_error(std::string(why));
}

/// Returns the Euclidean distance between two normalized UV points.
inline double qgap(const std::array<double, 2>& a, const std::array<double, 2>& b) {
    return std::hypot(a[0] - b[0], a[1] - b[1]);
}

/// Returns the signed area of a closed 2D polygon in normalized UV space.
inline double qarea(const std::vector<std::array<double, 2>>& loop) {
    double sum = 0.0;
    for (size_t i = 0; i < loop.size(); ++i) {
        const std::array<double, 2>& p = loop[i];
        const std::array<double, 2>& q = loop[(i + 1) % loop.size()];
        sum += 0.5 * (p[0] * q[1] - q[0] * p[1]);
    }
    return sum;
}

/// Tests whether a 2D point lies inside a polygon by even-odd ray casting.
inline bool qwithin(
    const std::vector<std::array<double, 2>>& loop,
    const std::array<double, 2>& p
) {
    bool in = false;
    for (size_t i = 0, j = loop.size() - 1; i < loop.size(); j = i++) {
        if ((loop[i][1] > p[1]) != (loop[j][1] > p[1])) {
            const double x_hit = loop[i][0]
                + (loop[j][0] - loop[i][0]) * (p[1] - loop[i][1]) / (loop[j][1] - loop[i][1]);
            if (p[0] < x_hit)
                in = !in;
        }
    }
    return in;
}

/// Returns the distance from point `p` to segment `[a, b]` in normalized UV space.
inline double to_seg(
    const std::array<double, 2>& p,
    const std::array<double, 2>& a,
    const std::array<double, 2>& b
) {
    const double dx = b[0] - a[0];
    const double dy = b[1] - a[1];
    const double len = dx * dx + dy * dy;
    double t = 0.0;
    if (len > 0.0)
        t = std::clamp(((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / len, 0.0, 1.0);
    return qgap(p, {a[0] + dx * t, a[1] + dy * t});
}

/// Returns `v` wrapped into the surface `v`-period window or `[-pi/2, pi/2]`.
inline double wrap_window_v(double v, double lo_v, double v_per) {
    if (v_per > 0.0)
        return v - std::floor((v - lo_v) / v_per) * v_per;
    while (v > 0.5 * CHALF + 1e-12)
        v -= CHALF;
    while (v < -0.5 * CHALF - 1e-12)
        v += CHALF;
    return v;
}

/// Tests whether two 1D parameter samples are closer than `1e-15`.
inline bool near_sample_param(double a, double c) {
    return std::abs(a - c) <= 1e-15;
}

/// Orders `(parameter, root_index)` stop pairs by ascending parameter.
inline bool less_run_stop(const std::pair<double, int>& a, const std::pair<double, int>& c) {
    return a.first < c.first;
}

// ═══════════════════════════════════════════════════════════════════════════
// Contact contour data structures
// ═══════════════════════════════════════════════════════════════════════════

/// Oriented pcurve reference for one face-boundary edge use.
struct EdgeUse2d {
    int edge = -1;             // Parent BRep edge index
    bool forward = true;       // True when oriented forward along the edge
    const Curve2d* pc = nullptr; // Active pcurve on the face surface
    double p0 = 0.0;           // Start parameter on `pc`
    double p1 = 0.0;           // End parameter on `pc`
};

/// Contact root on a face boundary or at an interior 4-way saddle crossing.
struct BoundaryRoot {
    int use = -1;                     // Boundary edge-use index, or -1 for interior saddle
    double s = 0.0;                   // Normalized `[0, 1]` parameter along the edge use
    std::array<double, 2> q{};        // Normalized UV coordinates on the face
    int vertex = -1;                  // Assigned BRep vertex index
    bool taken = false;               // True once claimed by a traced contact branch
};

/// Closed-form branch descriptor in surface parameter space.
struct RawBranch {
    int kind = 0;       // 0 = Ratio, 1 = Angle, 2 = AtU, 3 = MonotoneV
    double param = 0.0; // Branch angle offset or fixed U coordinate
};

/// Active parameter interval along a closed-form raw branch.
struct BranchRun {
    RawBranch rb;   // Underlying closed-form branch kind and parameter
    double s0 = 0.0; // Interval start parameter
    double s1 = 0.0; // Interval end parameter
};

/// Traced contact curve branch across a single face.
struct ContactBranch {
    std::vector<std::array<double, 2>> q; // Sampled normalized UV polyline
    int from = -1;                        // Start root index, or -1 for closed loop
    int to = -1;                          // End root index, or -1 for closed loop
    int edge = -1;                        // Created 3D contact edge index
    bool has_exact_q = false;             // True when closed-form evaluator is active
    int rb_kind = 0;                      // Closed-form branch kind
    double rb_param = 0.0;                // Closed-form branch parameter
    double a0 = 0.0;                      // Closed-form domain start
    double a1 = 0.0;                      // Closed-form domain end
    double eps_s = 0.0;                   // Endpoint clamp margin
    double s0 = 0.0;                      // Parameter start on branch
    double s1 = 0.0;                      // Parameter end on branch
};

/// Second-order surface and parameter jet along a contact curve.
struct ContourJet {
    double s = 0.0; // Branch parameter
    Point p;        // 3D surface point
    Point w;        // 2D surface UV point (z = 0)
    Vector dp;      // Unit 3D tangent vector
    Vector dw;      // Arc-length UV rate vector
    Vector ddp;     // Arc-length 3D curvature vector
    Vector ddw;     // Arc-length UV second derivative
};

/// Oriented 2D half-edge used to planarize split face loops.
struct HalfEdge2d {
    int edge = -1;                        // Split BRep edge index
    BRepOrientation o = CF;               // Half-edge orientation
    std::vector<std::array<double, 2>> q; // Sampled normalized UV polyline
    int a = -1;                           // Start planar node index
    int c = -1;                           // End planar node index
    double leave = 0.0;                   // Departure angle at node `a`
    double back = 0.0;                    // Reverse arrival angle at node `c`
};

/// Parameter split point and vertex index along an existing BRep edge.
struct EdgeSplit {
    double s = 0.0;  // Normalized `[0, 1]` edge parameter
    int vertex = -1; // Split vertex index in output BRep
};

/// Orders edge splits by ascending normalized edge parameter.
inline bool less_edge_split(const EdgeSplit& x, const EdgeSplit& y) {
    return x.s < y.s;
}

/// Callable wrapper evaluating `NurbsCurve::point_at` for `true_pcurve`.
struct NurbsCurvePointAt {
    const NurbsCurve* curve = nullptr; // Target 2D NURBS curve

    /// Evaluates the curve at parameter `at`.
    Point operator()(double at) const {
        return curve->point_at(at);
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// FaceContour: zero-set tracing of n(u, v) . velocity(S(u, v)) = 0
// ═══════════════════════════════════════════════════════════════════════════

/// Traces and stores the motion-contact locus across one BRep face.
struct FaceContour {
    const BRep& b;                                     // Source solid BRep
    const Surface& s;                                  // Underlying face surface
    const std::function<Vector(const Point&)>& velocity; // Spatial velocity field
    double out = 1.0;                                  // Face orientation sign (+1 or -1)
    double vref = 1.0;                                 // Reference speed scale
    double size = 1.0;                                 // Bounding-box diagonal of solid
    std::array<double, 2> lo{1e300, 1e300};            // UV domain minimum corner
    std::array<double, 2> scale{1.0, 1.0};             // UV domain span per axis
    std::vector<std::vector<EdgeUse2d>> wires;         // Pcurve uses grouped by wire
    std::vector<EdgeUse2d> uses;                       // Flattened boundary pcurve uses
    std::vector<std::vector<std::array<double, 2>>> outline; // Sampled wire polygons
    std::vector<BoundaryRoot> roots;                   // Boundary and saddle contact roots
    std::vector<ContactBranch> branches;               // Traced contact branches

    /// Builds normalized UV boundary polygons and edge-use tables for face `f`.
    FaceContour(
        const BRep& brep,
        int f,
        const std::function<Vector(const Point&)>& v,
        double reference,
        double extent
    )
        : b(brep),
          s(brep.m_surfaces[brep.m_faces[f].surface_index]),
          velocity(v),
          out(1.0),
          vref(reference),
          size(extent) {
        if (brep.face_orientation(f) != CF)
            out = -1.0;
        init_wires(f);
        init_uv_box_and_outline();
    }

    /// Collects oriented 2D pcurve uses for every wire of face `f`.
    void init_wires(int f) {
        const BRepFace& fc = b.m_faces[f];
        for (const BRepRef& wr : fc.wires) {
            wires.emplace_back();
            for (const BRepRef& r : b.wire_edges(wr)) {
                const BRepEdge& e = b.m_edges[r.index];
                const BRepCurveOnSurface* cs = nullptr;
                for (const BRepCurveOnSurface& cand : e.pcurves) {
                    if (cand.surface_index == fc.surface_index) {
                        cs = &cand;
                        break;
                    }
                }
                check_ok(cs != nullptr, "An edge of the solid has no pcurve on its face");
                const bool second = (r.orientation == CR) && (cs->curve_2d_index_2 >= 0);
                const std::pair<double, double> rng = b.pcurve_range(*cs, second);
                int c2_idx = cs->curve_2d_index;
                if (second)
                    c2_idx = cs->curve_2d_index_2;
                wires.back().push_back({
                    r.index,
                    r.orientation == CF,
                    &b.m_curves_2d[c2_idx],
                    rng.first,
                    rng.second,
                });
            }
        }
    }

    /// Computes the UV normalization box and validates closed wire outlines.
    void init_uv_box_and_outline() {
        std::array<double, 2> hi{-1e300, -1e300};
        for (const std::vector<EdgeUse2d>& wire : wires) {
            for (const EdgeUse2d& use : wire) {
                for (int k = 0; k <= 32; ++k) {
                    const Point uv_pt = use.pc->point_at(use.p0 + (use.p1 - use.p0) * k / 32.0);
                    for (int d = 0; d < 2; ++d) {
                        lo[d] = std::min(lo[d], uv_pt[d]);
                        hi[d] = std::max(hi[d], uv_pt[d]);
                    }
                }
            }
        }
        for (int d = 0; d < 2; ++d) {
            if (hi[d] - lo[d] > 1e-12)
                scale[d] = hi[d] - lo[d];
            else
                scale[d] = 1.0;
        }
        for (const std::vector<EdgeUse2d>& wire : wires) {
            outline.emplace_back();
            for (const EdgeUse2d& use : wire) {
                uses.push_back(use);
                for (int k = 0; k < 64; ++k) {
                    double frac = 1.0 - k / 64.0;
                    if (use.forward)
                        frac = k / 64.0;
                    outline.back().push_back(at(use, frac));
                }
            }
            for (size_t i = 0; i < wire.size(); ++i) {
                const EdgeUse2d& cur = wire[i];
                const EdgeUse2d& nxt = wire[(i + 1) % wire.size()];
                double cur_end = 0.0;
                if (cur.forward)
                    cur_end = 1.0;
                double nxt_start = 1.0;
                if (nxt.forward)
                    nxt_start = 0.0;
                const bool closed = qgap(at(cur, cur_end), at(nxt, nxt_start)) < 1e-5;
                check_ok(
                    closed,
                    "A wire of a face that leads in part does not close in the surface's parameters"
                );
            }
        }
        check_ok(
            !outline.empty() && qarea(outline[0]) > 0.0,
            "The outline of a face that leads in part runs the wrong way round"
        );
    }

    /// Maps surface `(u, v)` coordinates into normalized `[0, 1]^2` coordinates.
    std::array<double, 2> to_q(double u, double v) const {
        return {(u - lo[0]) / scale[0], (v - lo[1]) / scale[1]};
    }

    /// Evaluates normalized UV coordinates at `part` along `use`.
    std::array<double, 2> at(const EdgeUse2d& use, double part) const {
        const Point uv_pt = use.pc->point_at(use.p0 + (use.p1 - use.p0) * part);
        return to_q(uv_pt[0], uv_pt[1]);
    }

    /// Evaluates the 3D surface point at normalized coordinates `q`.
    Point point(const std::array<double, 2>& q) const {
        return s.point_at(lo[0] + q[0] * scale[0], lo[1] + q[1] * scale[1]);
    }

    /// Converts normalized coordinates `q` to a 2D surface parameter point.
    Point uv(const std::array<double, 2>& q) const {
        return Point(lo[0] + q[0] * scale[0], lo[1] + q[1] * scale[1], 0.0);
    }

    /// Evaluates a closed-form contact branch at parameter `sv`.
    std::array<double, 2> eval_exact_q(const ContactBranch& br, double sv) const {
        const double clamped = std::clamp(sv, br.a0 + br.eps_s, br.a1 - br.eps_s);
        double eu = 0.0;
        double ev = 0.0;
        eval_branch_uv(
            br.rb_kind,
            br.rb_param,
            clamped,
            eu,
            ev
        );
        return to_q(eu, ev);
    }

    /// Tests whether normalized point `q` lies inside the trimmed face domain.
    bool inside(const std::array<double, 2>& q) const {
        bool in = false;
        for (const std::vector<std::array<double, 2>>& loop : outline)
            in = (in != qwithin(loop, q));
        return in;
    }

    /// Tests whether normalized point `q` lies within `1e-8` of the boundary polygon.
    bool on_boundary_poly(const std::array<double, 2>& q) const {
        for (const std::vector<std::array<double, 2>>& loop : outline) {
            for (size_t i = 0; i < loop.size(); ++i) {
                if (to_seg(q, loop[i], loop[(i + 1) % loop.size()]) <= 1e-8)
                    return true;
            }
        }
        return false;
    }

    /// Evaluates the signed normal-velocity contact function at `(u, v)`.
    double g_uv(double u, double v) const {
        Vector n = s.normal_at(u, v);
        if (!(n.magnitude() > 0.5)) {
            double shift = -1e-7;
            if (v < lo[1] + 0.5 * scale[1])
                shift = 1e-7;
            n = s.normal_at(u, v + shift * scale[1]);
        }
        return out * n.dot(velocity(s.point_at(u, v))) / vref;
    }

    /// Evaluates the signed contact function at normalized UV point `q`.
    double g(const std::array<double, 2>& q) const {
        return g_uv(lo[0] + q[0] * scale[0], lo[1] + q[1] * scale[1]);
    }

    /// Approximates the gradient of `g` in normalized UV space by finite differences.
    std::array<double, 2> gradient(const std::array<double, 2>& q) const {
        constexpr double d = 1e-6;
        std::array<double, 2> grad{};
        for (int i = 0; i < 2; ++i) {
            std::array<double, 2> a = q;
            std::array<double, 2> c = q;
            if (q[i] < d || q[i] > 1.0 - d) {
                double side = -d;
                if (q[i] < 0.5)
                    side = d;
                a[i] += side;
                c[i] += 2.0 * side;
                grad[i] = (-3.0 * g(q) + 4.0 * g(a) - g(c)) / (2.0 * side);
            } else {
                a[i] -= d;
                c[i] += d;
                grad[i] = (g(c) - g(a)) / (2.0 * d);
            }
        }
        return grad;
    }

    /// Projects `q` onto `g(q) = 0` by damped gradient Newton steps.
    bool settle(std::array<double, 2>& q) const {
        for (int i = 0; i < 30; ++i) {
            const double val = g(q);
            if (std::abs(val) < 1e-14)
                return true;
            const std::array<double, 2> grad = gradient(q);
            const double norm = grad[0] * grad[0] + grad[1] * grad[1];
            if (!(norm > 1e-20))
                return false;
            q[0] -= val * grad[0] / norm;
            q[1] -= val * grad[1] / norm;
        }
        return std::abs(g(q)) < 1e-11;
    }

    /// Computes a unit 2D tangent `tau` perpendicular to `gradient(q)`.
    bool along(const std::array<double, 2>& q, std::array<double, 2>& tau) const {
        const std::array<double, 2> grad = gradient(q);
        const double norm = std::hypot(grad[0], grad[1]);
        if (!(norm > 1e-9))
            return false;
        tau = {grad[1] / norm, -grad[0] / norm};
        return true;
    }

    /// Approximates the 3D directional derivative `dS/dq . tau` at `q`.
    Vector speed(const std::array<double, 2>& q, const std::array<double, 2>& tau) const {
        constexpr double d = 1e-6;
        const Point p_plus = point({q[0] + d * tau[0], q[1] + d * tau[1]});
        const Point p_minus = point({q[0] - d * tau[0], q[1] - d * tau[1]});
        return (p_plus - p_minus) * (0.5 / d);
    }

    /// Inserts or deduplicates a boundary or saddle contact root.
    int add_root(
        int use,
        double part,
        const std::array<double, 2>& q,
        int vertex
    ) {
        for (size_t i = 0; i < roots.size(); ++i) {
            if (qgap(roots[i].q, q) < 1e-7)
                return static_cast<int>(i);
        }
        roots.push_back({use, part, q, vertex, false});
        return static_cast<int>(roots.size()) - 1;
    }

    /// Refines and records a sign-change root along boundary edge use `i`.
    void add_edge_sign_change_root(
        int i,
        double a_init,
        double c_init,
        double fa_init,
        double snap
    ) {
        const EdgeUse2d& use = uses[i];
        const BRepEdge& e = b.m_edges[use.edge];
        double a = a_init;
        double c = c_init;
        double fa = fa_init;
        for (int it = 0; it < 80 && c - a > 1e-15; ++it) {
            const double m = 0.5 * (a + c);
            const double fm = g(at(use, m));
            if ((fm > 0.0) == (fa > 0.0) && fm != 0.0) {
                a = m;
                fa = fm;
            } else {
                c = m;
            }
        }
        const double part = 0.5 * (a + c);
        const Point p_part = point(at(use, part));
        if (p_part.distance(point(at(use, 0.0))) < snap)
            add_root(
                i,
                0.0,
                at(use, 0.0),
                e.start_vertex
            );
        else if (p_part.distance(point(at(use, 1.0))) < snap)
            add_root(
                i,
                1.0,
                at(use, 1.0),
                e.end_vertex
            );
        else
            add_root(
                i,
                part,
                at(use, part),
                -1
            );
    }

    /// Records endpoint roots on edge use `i` where `|g| < zero`.
    void add_use_endpoint_roots(int i, double zero) {
        const EdgeUse2d& use = uses[i];
        const BRepEdge& e = b.m_edges[use.edge];
        for (int end = 0; end < 2; ++end) {
            if (std::abs(g(at(use, end))) < zero) {
                int vtx = e.start_vertex;
                if (end != 0)
                    vtx = e.end_vertex;
                add_root(
                    i,
                    end,
                    at(use, end),
                    vtx
                );
            }
        }
    }

    /// Scans a single boundary edge use `i` for endpoint and interior roots of `g = 0`.
    void scan_use_roots(int i) {
        constexpr int K = 96;
        constexpr double zero = 1e-9;
        const EdgeUse2d& use = uses[i];
        const BRepEdge& e = b.m_edges[use.edge];
        if (e.degenerated)
            return;
        const double snap = std::max(10.0 * e.tolerance, 1e-7 * size);
        bool all_zero = true;
        for (int k = 0; k <= K && all_zero; ++k)
            all_zero = std::abs(g(at(use, static_cast<double>(k) / K))) <= zero;
        if (all_zero)
            return;
        add_use_endpoint_roots(i, zero);
        int last = -1;
        double last_val = 0.0;
        for (int k = 0; k <= K; ++k) {
            const double t_k = static_cast<double>(k) / K;
            const double fv = g(at(use, t_k));
            if (std::abs(fv) < zero && (k == 0 || k == K))
                continue;
            if (std::abs(fv) < zero) {
                if (k > 0 && k < K) {
                    const double before = g(at(use, static_cast<double>(k - 1) / K));
                    const double after = g(at(use, static_cast<double>(k + 1) / K));
                    if (std::abs(before) >= zero
                        && std::abs(after) >= zero
                        && (before > 0.0) != (after > 0.0))
                        add_root(
                            i,
                            t_k,
                            at(use, t_k),
                            -1
                        );
                }
                continue;
            }
            if (last >= 0 && (fv > 0.0) != (last_val > 0.0))
                add_edge_sign_change_root(
                    i,
                    static_cast<double>(last) / K,
                    t_k,
                    last_val,
                    snap
                );
            last = k;
            last_val = fv;
        }
    }

    /// Finds all roots of `g = 0` along the non-degenerate boundary edge uses.
    void find_roots() {
        for (int i = 0; i < static_cast<int>(uses.size()); ++i)
            scan_use_roots(i);
    }

    /// Projects `q` onto the nearest boundary edge use and refines its parameter.
    std::pair<int, double> project_to_boundary_use(const std::array<double, 2>& q) const {
        int best_use = -1;
        double best_part = 0.0;
        double best_ud = 1e300;
        for (int i = 0; i < static_cast<int>(uses.size()); ++i) {
            for (int k = 0; k <= 128; ++k) {
                const double part = k / 128.0;
                const double d = qgap(at(uses[i], part), q);
                if (d < best_ud) {
                    best_ud = d;
                    best_use = i;
                    best_part = part;
                }
            }
        }
        check_ok(best_use >= 0, "A characteristic curve ends away from the face boundary");
        double a = std::max(0.0, best_part - 1.0 / 64.0);
        double c = std::min(1.0, best_part + 1.0 / 64.0);
        for (int it = 0; it < 60; ++it) {
            const double x = a + 0.382 * (c - a);
            const double y = a + 0.618 * (c - a);
            if (qgap(at(uses[best_use], x), q) < qgap(at(uses[best_use], y), q))
                c = y;
            else
                a = x;
        }
        return {best_use, 0.5 * (a + c)};
    }

    /// Snaps a branch endpoint `q` to an existing or newly projected boundary root.
    int snap_boundary_root(const std::array<double, 2>& q) {
        int best = -1;
        double best_d = 1e300;
        const Point p = point(q);
        for (int r = 0; r < static_cast<int>(roots.size()); ++r) {
            if (roots[r].use < 0)
                continue;
            const double d = qgap(roots[r].q, q);
            if (d < 0.05 && point(roots[r].q).distance(p) <= 1e-4 * size && d < best_d) {
                best = r;
                best_d = d;
            }
        }
        if (best >= 0) {
            roots[best].taken = true;
            return best;
        }
        const std::pair<int, double> proj = project_to_boundary_use(q);
        const int best_use = proj.first;
        const double part = proj.second;
        const BRepEdge& e = b.m_edges[uses[best_use].edge];
        const double snap = std::max(10.0 * e.tolerance, 1e-7 * size);
        int vtx = -1;
        if (e.degenerated)
            vtx = e.start_vertex;
        double rpart = part;
        const Point p_on = point(at(uses[best_use], part));
        if (!e.degenerated && p_on.distance(point(at(uses[best_use], 0.0))) < snap) {
            rpart = 0.0;
            vtx = e.start_vertex;
        } else if (!e.degenerated && p_on.distance(point(at(uses[best_use], 1.0))) < snap) {
            rpart = 1.0;
            vtx = e.end_vertex;
        }
        const int idx = add_root(
            best_use,
            rpart,
            at(uses[best_use], rpart),
            vtx
        );
        roots[idx].taken = true;
        return idx;
    }

    /// Solves `g_uv(t, v) = 0` monotonically in `v` using Illinois regula falsi.
    bool solve_monotone_v(double t, double& v_out) const {
        double a = lo[1] + 1e-6 * scale[1];
        double c = lo[1] + (1.0 - 1e-6) * scale[1];
        double fa = g_uv(t, a);
        double fc = g_uv(t, c);
        if ((fa > 0.0) == (fc > 0.0))
            return false;
        for (int it = 0; it < 6; ++it) {
            const double m = 0.5 * (a + c);
            const double fm = g_uv(t, m);
            if (fm == 0.0) {
                v_out = m;
                return true;
            }
            if ((fm > 0.0) == (fa > 0.0)) {
                a = m;
                fa = fm;
            } else {
                c = m;
                fc = fm;
            }
        }
        int side = 0;
        for (int it = 0; it < 36 && std::abs(c - a) > 1e-15 * scale[1]; ++it) {
            double m = (fa * c - fc * a) / (fa - fc);
            const double pad = 0.05 * (c - a);
            if (!(m > a + pad && m < c - pad)) {
                m = 0.5 * (a + c);
                side = 0;
            }
            const double fm = g_uv(t, m);
            if (fm == 0.0) {
                a = m;
                c = m;
                break;
            }
            if ((fm > 0.0) == (fa > 0.0)) {
                a = m;
                fa = fm;
                if (side == -1)
                    fc *= 0.5;
                side = -1;
            } else {
                c = m;
                fc = fm;
                if (side == 1)
                    fa *= 0.5;
                side = 1;
            }
        }
        v_out = 0.5 * (a + c);
        return true;
    }

    /// Evaluates `(u, v)` along closed-form branch `(kind, param)` at `t`.
    bool eval_branch_uv(
        int kind,
        double param,
        double t,
        double& u_out,
        double& v_out
    ) const {
        if (kind == 2) {
            u_out = param;
            v_out = t;
            return true;
        }
        if (kind == 3) {
            u_out = t;
            return solve_monotone_v(t, v_out);
        }
        u_out = t;
        const bool linear = s.kind() == Surface::Kind::Cylinder
            || s.kind() == Surface::Kind::Cone
            || s.kind() == Surface::Kind::Extrusion;
        if (linear) {
            const double v0 = lo[1] + 0.25 * scale[1];
            const double v1 = lo[1] + 0.75 * scale[1];
            const double g0 = g_uv(t, v0);
            const double g1 = g_uv(t, v1);
            const double cb = (g1 - g0) / (v1 - v0);
            const double ca = g0 - v0 * cb;
            if (std::abs(cb) <= 1e-30)
                return false;
            v_out = -ca / cb;
            return std::isfinite(v_out);
        }
        const double ca = g_uv(t, 0.0);
        const double cb = g_uv(t, 0.5 * CHALF);
        if (ca == 0.0 && cb == 0.0)
            return false;
        v_out = wrap_window_v(std::atan2(cb, ca) + param, lo[1], s.period(1));
        return std::isfinite(v_out);
    }

    /// Returns the linear or harmonic `v`-coefficients `(ca, cb)` of `g_uv(u, v)` at `u`.
    std::pair<double, double> branch_coef(double u, bool linear) const {
        if (linear) {
            const double v0 = lo[1] + 0.25 * scale[1];
            const double v1 = lo[1] + 0.75 * scale[1];
            const double g0 = g_uv(u, v0);
            const double g1 = g_uv(u, v1);
            const double d = (g1 - g0) / (v1 - v0);
            return {g0 - v0 * d, d};
        }
        return {g_uv(u, 0.0), g_uv(u, 0.5 * CHALF)};
    }

    /// Finds 1D roots of `branch_coef(u, linear).first` or `.second` across `u`.
    std::vector<double> find_coef_roots(bool linear, bool second_component) const {
        constexpr int N = 720;
        std::vector<double> out_u;
        const std::pair<double, double> c0 = branch_coef(lo[0], linear);
        double prev = c0.first;
        if (second_component)
            prev = c0.second;
        if (prev == 0.0)
            out_u.push_back(lo[0]);
        for (int k = 1; k <= N; ++k) {
            const double u_k = lo[0] + scale[0] * k / N;
            const std::pair<double, double> ck = branch_coef(u_k, linear);
            double cur = ck.first;
            if (second_component)
                cur = ck.second;
            if (cur == 0.0) {
                out_u.push_back(u_k);
            } else if (prev != 0.0 && (cur > 0.0) != (prev > 0.0)) {
                double a = lo[0] + scale[0] * (k - 1) / N;
                double c = u_k;
                for (int it = 0; it < 80; ++it) {
                    const double m = 0.5 * (a + c);
                    const std::pair<double, double> cm = branch_coef(m, linear);
                    double val_m = cm.first;
                    if (second_component)
                        val_m = cm.second;
                    if ((val_m > 0.0) == (prev > 0.0))
                        a = m;
                    else
                        c = m;
                }
                out_u.push_back(0.5 * (a + c));
            }
            prev = cur;
        }
        return out_u;
    }

    /// Checks whether a revolution surface has a single monotone `v`-root per `u`.
    bool check_monotone_revolution(std::vector<RawBranch>& raw) const {
        constexpr int NU = 72;
        constexpr int NV = 16;
        const double v_a = lo[1] + 1e-6 * scale[1];
        const double v_c = lo[1] + (1.0 - 1e-6) * scale[1];
        const double sign0 = g_uv(lo[0], v_a);
        if (std::abs(sign0) <= 1e-7)
            return false;
        for (int ku = 0; ku <= NU; ++ku) {
            const double u = lo[0] + scale[0] * ku / NU;
            const double fa = g_uv(u, v_a);
            const double fc = g_uv(u, v_c);
            if (std::abs(fa) <= 1e-7
                || std::abs(fc) <= 1e-7
                || (fa > 0.0) != (sign0 > 0.0)
                || (fa > 0.0) == (fc > 0.0))
                return false;
            int changes = 0;
            double prev = fa;
            for (int kv = 1; kv <= NV; ++kv) {
                const double cur = g_uv(u, v_a + (v_c - v_a) * kv / NV);
                if ((cur > 0.0) != (prev > 0.0))
                    ++changes;
                prev = cur;
            }
            if (changes != 1)
                return false;
        }
        raw.push_back({3, 0.0});
        return true;
    }

    /// Collects closed-form raw branches and degenerate constant-`u` lines.
    void collect_analytic_raw_branches(
        bool linear,
        double v_per,
        std::vector<RawBranch>& raw,
        std::vector<double>& whole_u
    ) const {
        constexpr double eps = 1e-9;
        double b_max = 0.0;
        for (int k = 0; k <= 360; ++k) {
            const double u_k = lo[0] + scale[0] * k / 360.0;
            b_max = std::max(b_max, std::abs(branch_coef(u_k, linear).second));
        }
        std::vector<double> cand_u = find_coef_roots(linear, false);
        if (b_max > eps) {
            const std::vector<double> cand_b = find_coef_roots(linear, true);
            cand_u.insert(cand_u.end(), cand_b.begin(), cand_b.end());
        }
        std::sort(cand_u.begin(), cand_u.end());
        for (double u : cand_u) {
            const std::pair<double, double> cf = branch_coef(u, linear);
            if (std::abs(cf.first) <= 1e-7
                && (b_max <= eps || std::abs(cf.second) <= 1e-7)
                && u > lo[0] + 1e-6 * scale[0]
                && u < lo[0] + scale[0] * (1.0 - 1e-6)
                && (whole_u.empty() || std::abs(u - whole_u.back()) > 1e-6 * scale[0]))
                whole_u.push_back(u);
        }
        if (linear) {
            if (b_max * scale[1] > eps)
                raw.push_back({0, 0.0});
        } else if (v_per > 0.0) {
            raw.push_back({1, 0.5 * CHALF});
            raw.push_back({1, -0.5 * CHALF});
        } else if (b_max > eps) {
            raw.push_back({1, 0.5 * CHALF});
        }
        for (double u : whole_u)
            raw.push_back({2, u});
    }

    /// Tests whether parameter `t` along `rb` maps strictly inside the trimmed face.
    bool branch_sample_inside(const RawBranch& rb, double t) const {
        double eu = 0.0;
        double ev = 0.0;
        if (!eval_branch_uv(
            rb.kind,
            rb.param,
            t,
            eu,
            ev
        ))
            return false;
        const std::array<double, 2> q = to_q(eu, ev);
        return q[0] >= -1e-9
            && q[0] <= 1.0 + 1e-9
            && q[1] >= -1e-9
            && q[1] <= 1.0 + 1e-9
            && inside(q)
            && !on_boundary_poly(q);
    }

    /// Tests whether two parameter samples on `rb` stay on the same periodic sheet.
    bool branch_samples_joined(
        const RawBranch& rb,
        double a,
        double c,
        double v_per
    ) const {
        double ua = 0.0;
        double va = 0.0;
        double uc = 0.0;
        double vc = 0.0;
        if (!eval_branch_uv(
            rb.kind,
            rb.param,
            a,
            ua,
            va
        ))
            return false;
        if (!eval_branch_uv(
            rb.kind,
            rb.param,
            c,
            uc,
            vc
        ))
            return false;
        return v_per <= 0.0 || std::abs(va - vc) < 0.25 * v_per;
    }

    /// Bisects the trim-boundary crossing along `rb` between `a` and `c`.
    double bisect_branch_trim_edge(
        const RawBranch& rb,
        double a,
        double c,
        bool a_in,
        double v_per
    ) const {
        double x = a;
        double y = c;
        for (int it = 0; it < 70; ++it) {
            const double m = 0.5 * (x + y);
            if (branch_sample_inside(rb, m) == a_in && branch_samples_joined(
                rb,
                x,
                m,
                v_per
            ))
                x = m;
            else
                y = m;
        }
        if (a_in)
            return x;
        return y;
    }

    /// Appends dyadically refined samples near `marks` onto `samples`.
    static void refine_samples_near_marks(
        const std::vector<double>& stops,
        const std::vector<double>& marks,
        std::vector<double>& samples
    ) {
        for (size_t i = 0; i + 1 < stops.size(); ++i) {
            for (int end = 0; end < 2; ++end) {
                double mk = stops[i + 1];
                double other = stops[i];
                if (end == 0) {
                    mk = stops[i];
                    other = stops[i + 1];
                }
                bool near_mark = false;
                for (double m : marks) {
                    if (std::abs(m - mk) <= 1e-14) {
                        near_mark = true;
                        break;
                    }
                }
                if (near_mark) {
                    for (int k = 1; k <= 32; ++k)
                        samples.push_back(mk + (other - mk) * std::ldexp(1.0, -k));
                }
            }
        }
    }

    /// Builds adaptive sample points along `rb` refined around boundary root marks.
    std::vector<double> build_branch_samples(
        const RawBranch& rb,
        double r0,
        double r1,
        const std::vector<double>& whole_u
    ) const {
        std::vector<double> stops;
        int n_stops = 720;
        if (rb.kind == 3)
            n_stops = 180;
        for (int k = 0; k <= n_stops; ++k)
            stops.push_back(r0 + (r1 - r0) * k / n_stops);
        std::vector<double> marks;
        for (const BoundaryRoot& rt : roots) {
            const Point ruv = uv(rt.q);
            double t = ruv[0];
            if (rb.kind == 2)
                t = ruv[1];
            double eu = 0.0;
            double ev = 0.0;
            if (t > r0
                && t < r1
                && eval_branch_uv(
                    rb.kind,
                    rb.param,
                    t,
                    eu,
                    ev
                )
                && s.point_at(eu, ev).distance(point(rt.q)) <= 1e-5 * size)
                marks.push_back(t);
        }
        if (rb.kind != 2) {
            for (double wu : whole_u)
                marks.push_back(wu);
        }
        stops.insert(stops.end(), marks.begin(), marks.end());
        std::sort(stops.begin(), stops.end());
        std::vector<double> samples = stops;
        refine_samples_near_marks(stops, marks, samples);
        std::sort(samples.begin(), samples.end());
        samples.erase(
            std::unique(samples.begin(), samples.end(), near_sample_param),
            samples.end()
        );
        return samples;
    }

    /// Clips raw closed-form branches to active intervals inside the trimmed face.
    std::vector<BranchRun> collect_branch_runs(
        const std::vector<RawBranch>& raw,
        const std::vector<double>& whole_u,
        double v_per
    ) const {
        std::vector<BranchRun> runs;
        for (const RawBranch& rb : raw) {
            double r0 = lo[0];
            double r1 = lo[0] + scale[0];
            if (rb.kind == 2) {
                r0 = lo[1];
                r1 = lo[1] + scale[1];
            }
            const std::vector<double> samples = build_branch_samples(
                rb,
                r0,
                r1,
                whole_u
            );
            bool active = branch_sample_inside(rb, samples[0]);
            double cur_start = samples[0];
            for (size_t i = 0; i + 1 < samples.size(); ++i) {
                const double s_a = samples[i];
                const double s_b = samples[i + 1];
                const bool i_a = branch_sample_inside(rb, s_a);
                const bool i_b = branch_sample_inside(rb, s_b);
                const bool jn = branch_samples_joined(
                    rb,
                    s_a,
                    s_b,
                    v_per
                );
                if (i_a && (!i_b || !jn)) {
                    const double end = bisect_branch_trim_edge(
                        rb,
                        s_a,
                        s_b,
                        true,
                        v_per
                    );
                    if (active && end > cur_start + 1e-11 * (r1 - r0))
                        runs.push_back({rb, cur_start, end});
                    active = false;
                }
                if (i_b && (!i_a || !jn)) {
                    cur_start = bisect_branch_trim_edge(
                        rb,
                        s_b,
                        s_a,
                        true,
                        v_per
                    );
                    active = true;
                }
            }
            if (active && r1 > cur_start + 1e-11 * (r1 - r0))
                runs.push_back({rb, cur_start, r1});
        }
        return runs;
    }

    /// Splits crossing `AtU` and `u`-parameterized runs at interior 4-way saddle roots.
    void intersect_at_u_runs(
        const std::vector<BranchRun>& runs,
        bool linear,
        double v_per,
        std::vector<std::vector<std::pair<double, int>>>& run_stops
    ) {
        const double near_u = 1e-5 * scale[0];
        for (size_t i = 0; i < runs.size(); ++i) {
            if (runs[i].rb.kind != 2)
                continue;
            const double at_u = runs[i].rb.param;
            for (size_t j = 0; j < runs.size(); ++j) {
                if (runs[j].rb.kind == 2
                    || at_u < runs[j].s0 - near_u
                    || at_u > runs[j].s1 + near_u)
                    continue;
                double side = -1.0;
                if (0.5 * (runs[j].s0 + runs[j].s1) >= at_u)
                    side = 1.0;
                const double h = 1e-6 * std::max(scale[0], 1e-9);
                const std::pair<double, double> cp = branch_coef(at_u + h, linear);
                const std::pair<double, double> cm = branch_coef(at_u - h, linear);
                const double da = (cp.first - cm.first) / (2.0 * h);
                const double db = (cp.second - cm.second) / (2.0 * h);
                double v_lim = 0.0;
                if (runs[j].rb.kind == 0) {
                    if (std::abs(db) <= 1e-30)
                        continue;
                    v_lim = -da / db;
                } else {
                    v_lim = wrap_window_v(
                        std::atan2(side * db, side * da) + runs[j].rb.param,
                        lo[1],
                        v_per
                    );
                }
                if (!std::isfinite(v_lim))
                    continue;
                const double reach_v = 1e-5 * (runs[i].s1 - runs[i].s0);
                if (v_lim < runs[i].s0 - reach_v || v_lim > runs[i].s1 + reach_v)
                    continue;
                const double clamped_v = std::clamp(v_lim, runs[i].s0, runs[i].s1);
                const int r_idx = add_root(
                    -1,
                    0.0,
                    to_q(at_u, clamped_v),
                    -1
                );
                roots[r_idx].taken = true;
                record_run_stop(
                    run_stops[i],
                    clamped_v,
                    reach_v,
                    r_idx
                );
                record_run_stop(
                    run_stops[j],
                    std::clamp(at_u, runs[j].s0, runs[j].s1),
                    near_u,
                    r_idx
                );
            }
        }
    }

    /// Inserts or updates a saddle stop `(sv, r_idx)` within `tol_s` in `stops`.
    static void record_run_stop(
        std::vector<std::pair<double, int>>& stops,
        double sv,
        double tol_s,
        int r_idx
    ) {
        for (std::pair<double, int>& st : stops) {
            if (std::abs(st.first - sv) <= tol_s) {
                st.second = r_idx;
                return;
            }
        }
        stops.push_back({sv, r_idx});
    }

    /// Emits `ContactBranch` segments from all clipped and split closed-form runs.
    void emit_closed_form_branches(
        const std::vector<BranchRun>& runs,
        std::vector<std::vector<std::pair<double, int>>>& run_stops
    ) {
        for (size_t i = 0; i < runs.size(); ++i) {
            std::vector<std::pair<double, int>>& st = run_stops[i];
            std::sort(st.begin(), st.end(), less_run_stop);
            const RawBranch rb = runs[i].rb;
            double ref_scale = scale[0];
            if (rb.kind == 2)
                ref_scale = scale[1];
            for (size_t w = 0; w + 1 < st.size(); ++w) {
                const double a0 = st[w].first;
                const double a1 = st[w + 1].first;
                if (a1 - a0 <= 1e-9 * ref_scale)
                    continue;
                ContactBranch br;
                br.has_exact_q = true;
                br.rb_kind = rb.kind;
                br.rb_param = rb.param;
                br.a0 = a0;
                br.a1 = a1;
                br.eps_s = 1e-10 * (a1 - a0);
                br.s0 = a0;
                br.s1 = a1;
                int r_from = st[w].second;
                int r_to = st[w + 1].second;
                if (r_from < 0)
                    r_from = snap_boundary_root(eval_exact_q(br, a0));
                if (r_to < 0)
                    r_to = snap_boundary_root(eval_exact_q(br, a1));
                if (r_from == r_to && qgap(roots[r_from].q, roots[r_to].q) < 1e-7)
                    continue;
                br.from = r_from;
                br.to = r_to;
                constexpr int M = 128;
                br.q.resize(M + 1);
                br.q[0] = roots[r_from].q;
                for (int k = 1; k < M; ++k)
                    br.q[k] = eval_exact_q(br, a0 + (a1 - a0) * k / M);
                br.q[M] = roots[r_to].q;
                branches.push_back(std::move(br));
            }
        }
    }

    /// Traces analytic or revolution contact branches in closed form when supported.
    bool trace_closed_form() {
        const bool linear = s.kind() == Surface::Kind::Cylinder
            || s.kind() == Surface::Kind::Cone
            || s.kind() == Surface::Kind::Extrusion;
        const bool harmonic = s.kind() == Surface::Kind::Sphere || s.kind() == Surface::Kind::Torus;
        const bool rev = s.kind() == Surface::Kind::Revolution;
        if (!linear && !harmonic && !rev)
            return false;
        const double v_per = s.period(1);
        std::vector<RawBranch> raw;
        std::vector<double> whole_u;
        if (rev) {
            if (!check_monotone_revolution(raw))
                return false;
        } else {
            collect_analytic_raw_branches(
                linear,
                v_per,
                raw,
                whole_u
            );
        }
        const std::vector<BranchRun> runs = collect_branch_runs(raw, whole_u, v_per);
        std::vector<std::vector<std::pair<double, int>>> run_stops(runs.size());
        for (size_t i = 0; i < runs.size(); ++i)
            run_stops[i] = {{runs[i].s0, -1}, {runs[i].s1, -1}};
        intersect_at_u_runs(
            runs,
            linear,
            v_per,
            run_stops
        );
        emit_closed_form_branches(runs, run_stops);
        return !branches.empty();
    }

    /// Marches a predictor-corrector contact curve from `start` until hitting a root.
    bool march(
        const std::array<double, 2>& start,
        std::array<double, 2> tau,
        int from,
        ContactBranch& branch
    ) const {
        const double ds = size / 600.0;
        std::vector<std::array<double, 2>> pts{start};
        std::array<double, 2> q = start;
        for (int step = 0; step < 200000; ++step) {
            std::array<double, 2> now{};
            if (!along(q, now))
                return false;
            if (now[0] * tau[0] + now[1] * tau[1] < 0.0)
                now = {-now[0], -now[1]};
            tau = now;
            const double h = std::min(1.0 / 300.0, ds / std::max(speed(q, tau).magnitude(), 1e-12));
            const std::array<double, 2> mid{q[0] + 0.5 * h * tau[0], q[1] + 0.5 * h * tau[1]};
            std::array<double, 2> half{};
            if (!along(mid, half))
                return false;
            if (half[0] * tau[0] + half[1] * tau[1] < 0.0)
                half = {-half[0], -half[1]};
            std::array<double, 2> next{q[0] + h * half[0], q[1] + h * half[1]};
            if (!settle(next))
                return false;
            int hit = -1;
            double best = 0.25 * qgap(q, next) + 1e-9;
            for (int r = 0; r < static_cast<int>(roots.size()); ++r) {
                if (r != from && !roots[r].taken && to_seg(roots[r].q, q, next) < best) {
                    hit = r;
                    best = to_seg(roots[r].q, q, next);
                }
            }
            if (hit >= 0) {
                if (qgap(pts.back(), roots[hit].q) < 0.3 * h && pts.size() > 1)
                    pts.pop_back();
                pts.push_back(roots[hit].q);
                branch = ContactBranch{};
                branch.q = std::move(pts);
                branch.from = from;
                branch.to = hit;
                return true;
            }
            if (from < 0 && step > 2 && to_seg(start, q, next) < best) {
                if (qgap(pts.back(), start) < 0.3 * h)
                    pts.pop_back();
                pts.push_back(start);
                branch = ContactBranch{};
                branch.q = std::move(pts);
                return true;
            }
            if (!inside(next))
                return false;
            pts.push_back(next);
            q = next;
        }
        return false;
    }

    /// Tests whether `q` lies within `reach` of any already-traced contact branch.
    bool on_branch(const std::array<double, 2>& q, double reach) const {
        for (const ContactBranch& br : branches) {
            for (size_t i = 0; i + 1 < br.q.size(); ++i) {
                if (to_seg(q, br.q[i], br.q[i + 1]) < reach)
                    return true;
            }
        }
        return false;
    }

    /// Searches an interior UV grid for closed contact loops that miss all boundaries.
    void trace_interior_loops() {
        constexpr int N = 48;
        for (int d = 0; d < 2; ++d) {
            for (int i = 1; i < N; ++i) {
                for (int j = 0; j < N; ++j) {
                    std::array<double, 2> a{};
                    std::array<double, 2> c{};
                    a[d] = static_cast<double>(i) / N;
                    c[d] = static_cast<double>(i) / N;
                    a[1 - d] = static_cast<double>(j) / N;
                    c[1 - d] = static_cast<double>(j + 1) / N;
                    if (!inside(a) || !inside(c))
                        continue;
                    double fa = g(a);
                    if ((fa > 0.0) == (g(c) > 0.0)
                        || on_branch(a, 2.0 / N)
                        || on_branch(c, 2.0 / N))
                        continue;
                    for (int it = 0; it < 60; ++it) {
                        const std::array<double, 2> m{0.5 * (a[0] + c[0]), 0.5 * (a[1] + c[1])};
                        const double fm = g(m);
                        if ((fm > 0.0) == (fa > 0.0)) {
                            a = m;
                            fa = fm;
                        } else {
                            c = m;
                        }
                    }
                    std::array<double, 2> tau{};
                    ContactBranch branch;
                    const bool ok = settle(a) && along(a, tau) && march(
                        a,
                        tau,
                        -1,
                        branch
                    ) && branch.to < 0;
                    check_ok(ok, "A contact inside a face could not be followed back to its start");
                    branches.push_back(std::move(branch));
                }
            }
        }
    }

    /// Traces all boundary-to-boundary and closed interior contact branches on the face.
    void trace() {
        find_roots();
        if (trace_closed_form())
            return;
        for (int r = 0; r < static_cast<int>(roots.size()); ++r) {
            if (roots[r].taken)
                continue;
            std::array<double, 2> tau{};
            if (!along(roots[r].q, tau)) {
                check_ok(
                    roots[r].vertex >= 0,
                    "The contact of a face with its motion has no direction "
                    "where it meets the face's boundary"
                );
                continue;
            }
            bool entered = false;
            for (double way : {1.0, -1.0}) {
                const std::array<double, 2> dir{way * tau[0], way * tau[1]};
                bool in = false;
                for (double reach : {1e-3, 1e-4}) {
                    const std::array<double, 2> probe{
                        roots[r].q[0] + reach * dir[0],
                        roots[r].q[1] + reach * dir[1],
                    };
                    in = in || inside(probe);
                }
                if (!in)
                    continue;
                ContactBranch branch;
                if (!march(
                    roots[r].q,
                    dir,
                    r,
                    branch
                )) {
                    check_ok(
                        roots[r].vertex >= 0,
                        "The contact of a face with its motion could not "
                        "be followed across the face"
                    );
                    continue;
                }
                roots[r].taken = true;
                roots[branch.to].taken = true;
                branches.push_back(std::move(branch));
                entered = true;
                break;
            }
            check_ok(
                entered || roots[r].vertex >= 0,
                "The contact of a face with its motion does not enter the face from its boundary"
            );
        }
        trace_interior_loops();
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Contact curve fitting
// ═══════════════════════════════════════════════════════════════════════════

/// Fits an exact circular arc through `pts` when all samples lie within `exact`.
inline bool try_circle_fit(const std::vector<Point>& pts, double exact, Curve& out_circle) {
    if (pts.size() < 4)
        return false;
    const Point& a = pts.front();
    const bool closed = a.distance(pts.back()) <= exact;
    size_t mid_idx = pts.size() / 2;
    size_t end_idx = pts.size() - 1;
    if (closed) {
        mid_idx = pts.size() / 3;
        end_idx = 2 * pts.size() / 3;
    }
    const Point& m = pts[mid_idx];
    const Point& z = pts[end_idx];
    const Vector ab = m - a;
    const Vector ac = z - a;
    const Vector n = ab.cross(ac);
    const double nn = n.dot(n);
    if (nn <= 1e-24)
        return false;
    const Point centre = a + (n.cross(ab) * ac.dot(ac) + ac.cross(n) * ab.dot(ab)) * (0.5 / nn);
    const double radius = centre.distance(a);
    const Vector normal = n.normalized();
    for (const Point& p : pts) {
        const double r_err = std::abs(p.distance(centre) - radius);
        if (r_err > exact || std::abs((p - centre).dot(normal)) > exact)
            return false;
    }
    const Vector x = (pts[0] - centre).normalized();
    const Vector y = normal.cross(x);
    double angle = 0.0;
    Vector last = pts[0] - centre;
    for (size_t i = 1; i < pts.size(); ++i) {
        const Vector q = pts[i] - centre;
        angle += std::atan2(last.cross(q).dot(normal), last.dot(q));
        last = q;
    }
    if (angle <= 0.0)
        return false;
    out_circle = Curve::circle(
        centre,
        x,
        y,
        radius,
        0.0,
        angle
    );
    return true;
}

/// Measures the maximum 3D deviation between `c` and `cut.s(pc(t))` over `4 * pieces` samples.
inline double measure_branch_dev(
    const FaceContour& cut,
    const Curve& c,
    const Curve2d& pc,
    int pieces
) {
    const std::pair<double, double> dom = c.domain();
    const double c0 = dom.first;
    const double c1 = dom.second;
    double dev = 0.0;
    for (int k = 0; k < 4 * pieces; ++k) {
        const double at = c0 + (c1 - c0) * (k + 0.5) / (4 * pieces);
        const Point on = pc.point_at(at);
        dev = std::max(dev, cut.s.point_at(on[0], on[1]).distance(c.point_at(at)));
    }
    return dev;
}

/// Attempts an exact line or circle fit for sampled 3D points, UV points, and tangents.
inline bool try_analytic_branch_fit(
    const FaceContour& cut,
    const std::vector<Point>& pts,
    const std::vector<Point>& ws,
    const std::vector<Vector>& dps,
    double line_len,
    double target,
    Curve& world,
    Curve2d& pcurve,
    double& out_dev
) {
    bool straight = pts.front().distance(pts.back()) > 1e-9 * cut.size;
    const double w_span = ws.front().distance(ws.back());
    for (size_t i = 0; i < pts.size() && straight; ++i) {
        const double cross_z = std::abs((ws[i] - ws.front()).cross(ws.back() - ws.front())[2]);
        straight = (dps[i] - dps[0]).magnitude() < 1e-9 && cross_z < 1e-9 * w_span * w_span;
    }
    if (straight) {
        world = Curve::line(
            pts.front(),
            dps[0],
            0.0,
            line_len
        );
        const Vector rate = (ws.back() - ws.front()) * (1.0 / line_len);
        pcurve = Curve2d(Curve::line(
            ws.front(),
            rate,
            0.0,
            line_len
        ));
        if (std::abs(rate.magnitude() - 1.0) < 1e-12) {
            const double dev = measure_branch_dev(
                cut,
                world,
                pcurve,
                8
            );
            if (dev <= target) {
                out_dev = dev;
                return true;
            }
        }
    }
    Curve circ;
    if (w_span <= 1e-12 || !try_circle_fit(pts, 1e-11 * cut.size, circ))
        return false;
    const double ang = circ.domain().second;
    const Vector dir_w = (ws.back() - ws.front()) * (1.0 / ang);
    if (std::abs(dir_w.magnitude() - 1.0) >= 1e-9)
        return false;
    const Curve2d pc(Curve::line(
        ws.front(),
        dir_w,
        0.0,
        ang
    ));
    const double dev = measure_branch_dev(
        cut,
        circ,
        pc,
        16
    );
    if (dev > target)
        return false;
    world = circ;
    pcurve = pc;
    out_dev = dev;
    return true;
}

/// Computes central or one-sided finite-difference derivatives for `eval_exact_jet`.
inline void eval_exact_jet_derivs(
    const FaceContour& cut,
    const ContactBranch& branch,
    double sv,
    double h_loc,
    const Point& p_center,
    const Point& w_center,
    Vector& p_dot,
    Vector& p_ddot,
    Vector& w_dot,
    Vector& w_ddot
) {
    const double span = branch.s1 - branch.s0;
    if (sv >= branch.s0 + 2.5 * h_loc && sv <= branch.s1 - 2.5 * h_loc) {
        const std::array<double, 2> qm2 = cut.eval_exact_q(branch, sv - 2.0 * h_loc);
        const std::array<double, 2> qm = cut.eval_exact_q(branch, sv - h_loc);
        const std::array<double, 2> qp = cut.eval_exact_q(branch, sv + h_loc);
        const std::array<double, 2> qp2 = cut.eval_exact_q(branch, sv + 2.0 * h_loc);
        const Point pm2 = cut.point(qm2);
        const Point pm = cut.point(qm);
        const Point pp = cut.point(qp);
        const Point pp2 = cut.point(qp2);
        const Point wm2 = cut.uv(qm2);
        const Point wm = cut.uv(qm);
        const Point wp = cut.uv(qp);
        const Point wp2 = cut.uv(qp2);
        p_dot = ((pp - pm) * 8.0 - (pp2 - pm2)) * (1.0 / (12.0 * h_loc));
        p_ddot = ((pp - p_center + (pm - p_center)) * 16.0 - (pp2 - p_center + (pm2 - p_center)))
            * (1.0 / (12.0 * h_loc * h_loc));
        w_dot = ((wp - wm) * 8.0 - (wp2 - wm2)) * (1.0 / (12.0 * h_loc));
        w_ddot = ((wp - w_center + (wm - w_center)) * 16.0 - (wp2 - w_center + (wm2 - w_center)))
            * (1.0 / (12.0 * h_loc * h_loc));
        return;
    }
    double dir = -1.0;
    if (sv - branch.s0 < branch.s1 - sv)
        dir = 1.0;
    const double sh = dir * h_loc;
    double s_base = std::min(sv, branch.s1 - 1e-10 * span);
    if (dir > 0.0)
        s_base = std::max(sv, branch.s0 + 1e-10 * span);
    const Point p0 = cut.point(cut.eval_exact_q(branch, s_base));
    const Point p1 = cut.point(cut.eval_exact_q(branch, s_base + sh));
    const Point p2 = cut.point(cut.eval_exact_q(branch, s_base + 2.0 * sh));
    const Point p3 = cut.point(cut.eval_exact_q(branch, s_base + 3.0 * sh));
    const Point w0 = cut.uv(cut.eval_exact_q(branch, s_base));
    const Point w1 = cut.uv(cut.eval_exact_q(branch, s_base + sh));
    const Point w2 = cut.uv(cut.eval_exact_q(branch, s_base + 2.0 * sh));
    const Point w3 = cut.uv(cut.eval_exact_q(branch, s_base + 3.0 * sh));
    p_dot = ((p1 - p0) * 18.0 - (p2 - p0) * 9.0 + (p3 - p0) * 2.0) * (1.0 / (6.0 * sh));
    p_ddot = ((p1 - p0) * -5.0 + (p2 - p0) * 4.0 - (p3 - p0)) * (1.0 / (sh * sh));
    w_dot = ((w1 - w0) * 18.0 - (w2 - w0) * 9.0 + (w3 - w0) * 2.0) * (1.0 / (6.0 * sh));
    w_ddot = ((w1 - w0) * -5.0 + (w2 - w0) * 4.0 - (w3 - w0)) * (1.0 / (sh * sh));
}

/// Evaluates the arc-length-parameterized second-order jet of an exact branch at `sv`.
inline ContourJet eval_exact_jet(
    const FaceContour& cut,
    const ContactBranch& branch,
    const std::array<double, 2>& q_front,
    const std::array<double, 2>& q_back,
    double sv,
    double max_h
) {
    const double span = branch.s1 - branch.s0;
    std::array<double, 2> q_here;
    if (sv <= branch.s0 + 1e-13 * span)
        q_here = q_front;
    else if (sv >= branch.s1 - 1e-13 * span)
        q_here = q_back;
    else
        q_here = cut.eval_exact_q(branch, sv);
    double h_loc = std::min(1e-3 * span, max_h);
    double step_probe = -h_loc;
    if (sv - branch.s0 < branch.s1 - sv)
        step_probe = h_loc;
    const double dq = qgap(q_here, cut.eval_exact_q(branch, sv + step_probe));
    if (dq > 4e-3)
        h_loc = std::max(5e-5 * span, std::min(max_h, h_loc * (3e-3 / dq)));
    ContourJet j;
    j.s = sv;
    j.p = cut.point(q_here);
    j.w = cut.uv(q_here);
    Vector p_dot;
    Vector p_ddot;
    Vector w_dot;
    Vector w_ddot;
    eval_exact_jet_derivs(
        cut,
        branch,
        sv,
        h_loc,
        j.p,
        j.w,
        p_dot,
        p_ddot,
        w_dot,
        w_ddot
    );
    const double nu = p_dot.magnitude();
    check_ok(nu > 1e-12, "The contact of a face with its motion stands still on the surface");
    const double nu_dot = p_dot.dot(p_ddot) / nu;
    j.dp = p_dot * (1.0 / nu);
    j.dw = w_dot * (1.0 / nu);
    j.ddp = (p_ddot - j.dp * nu_dot) * (1.0 / (nu * nu));
    j.ddw = (w_ddot - j.dw * nu_dot) * (1.0 / (nu * nu));
    return j;
}

/// Verifies that a quintic Hermite 3D span stays within `fit_tol` of the exact contact locus.
inline bool check_quintic_3d_span(
    const FaceContour& cut,
    const ContactBranch& branch,
    const NurbsCurve& wc,
    double dt,
    double sa,
    double sb,
    double fit_tol
) {
    for (double f : {0.22, 0.5, 0.78}) {
        const Point cp = wc.point_at(f * dt);
        const Vector wt = wc.tangent_at(f * dt);
        double s0 = sa + f * (sb - sa);
        double ds_step = 0.02 * (sb - sa);
        double f0 = (cut.point(cut.eval_exact_q(branch, s0)) - cp).dot(wt);
        for (int it = 0; it < 3 && std::abs(f0) > 1e-13; ++it) {
            const double s1 = std::clamp(s0 + ds_step, sa, sb);
            if (std::abs(s1 - s0) <= 1e-15)
                break;
            const double f1 = (cut.point(cut.eval_exact_q(branch, s1)) - cp).dot(wt);
            if (std::abs(f1 - f0) <= 1e-20)
                break;
            const double next_s = std::clamp(s0 - f0 * (s1 - s0) / (f1 - f0), sa, sb);
            ds_step = (next_s - s0) * 0.25;
            if (std::abs(ds_step) < 1e-12 * (sb - sa))
                ds_step = 1e-6 * (sb - sa);
            s0 = next_s;
            f0 = (cut.point(cut.eval_exact_q(branch, s0)) - cp).dot(wt);
        }
        if (cut.point(cut.eval_exact_q(branch, s0)).distance(cp) > fit_tol) {
            double lo_s = sa;
            double hi_s = sb;
            for (int it = 0; it < 16; ++it) {
                const double mid_s = 0.5 * (lo_s + hi_s);
                if ((cut.point(cut.eval_exact_q(branch, mid_s)) - cp).dot(wt) < 0.0)
                    lo_s = mid_s;
                else
                    hi_s = mid_s;
            }
            if (cut.point(cut.eval_exact_q(branch, 0.5 * (lo_s + hi_s))).distance(cp) > fit_tol)
                return false;
        }
    }
    return true;
}

/// Recursively subdivides exact branch spans until each quintic Hermite piece meets `fit_tol`.
inline void subdivide_exact_jets(
    const FaceContour& cut,
    const ContactBranch& branch,
    const std::array<double, 2>& q_front,
    const std::array<double, 2>& q_back,
    double fit_tol,
    const ContourJet& ja,
    const ContourJet& jb,
    int depth,
    std::vector<ContourJet>& jets
) {
    const double dt = ja.p.distance(jb.p) * (1.0 + (ja.dp - jb.dp).dot(ja.dp - jb.dp) / 24.0);
    if (depth >= 9 || (depth >= 6 && dt <= 2e-4 * cut.size)) {
        jets.push_back(jb);
        return;
    }
    bool ok = dt > 1e-12;
    if (ok) {
        const NurbsCurve wc = nurbs_hermite::quintic({
            {0.0, dt, ja.p, jb.p, ja.dp, jb.dp, ja.ddp, jb.ddp},
        });
        ok = wc.is_valid() && check_quintic_3d_span(
            cut,
            branch,
            wc,
            dt,
            ja.s,
            jb.s,
            fit_tol
        );
    }
    if (ok) {
        jets.push_back(jb);
        return;
    }
    const double sm = 0.5 * (ja.s + jb.s);
    const ContourJet jm = eval_exact_jet(
        cut,
        branch,
        q_front,
        q_back,
        sm,
        0.1 * (jb.s - ja.s)
    );
    subdivide_exact_jets(
        cut,
        branch,
        q_front,
        q_back,
        fit_tol,
        ja,
        jm,
        depth + 1,
        jets
    );
    subdivide_exact_jets(
        cut,
        branch,
        q_front,
        q_back,
        fit_tol,
        jm,
        jb,
        depth + 1,
        jets
    );
}

/// Selects either `true_pcurve` on periodic surfaces or `hermite_pc` for `world`.
inline double pick_exact_branch_pcurve(
    const FaceContour& cut,
    const Curve& world,
    const NurbsCurve& pn,
    int m,
    double target,
    Curve2d& pcurve
) {
    const Curve2d hermite_pc(pn);
    const double hermite_dev = measure_branch_dev(
        cut,
        world,
        hermite_pc,
        m
    );
    if (cut.s.period(0) > 0.0) {
        double pdev = 1e300;
        const Curve2d tp = true_pcurve(
            cut.s,
            world,
            NurbsCurvePointAt{&pn},
            pdev
        );
        if (tp.is_valid() && tp.nurbs().cv_count() < pn.cv_count()) {
            const double tp_dev = measure_branch_dev(
                cut,
                world,
                tp,
                m
            );
            if (tp_dev <= 4.5 * target) {
                pcurve = tp;
                return tp_dev;
            }
        }
    }
    pcurve = hermite_pc;
    return hermite_dev;
}

/// Fits 3D and 2D quintic Hermite curves through finalized `jets` and picks the best pcurve.
inline double fit_quintic_curves_from_jets(
    const FaceContour& cut,
    double target,
    std::vector<ContourJet>& jets,
    Curve& world,
    Curve2d& pcurve
) {
    const int m = static_cast<int>(jets.size()) - 1;
    std::vector<double> t(m + 1, 0.0);
    for (int i = 1; i <= m; ++i) {
        const Vector d_dp = jets[i].dp - jets[i - 1].dp;
        t[i] = t[i - 1] + jets[i].p.distance(jets[i - 1].p) * (1.0 + d_dp.dot(d_dp) / 24.0);
    }
    const bool closed_ends = jets[0].p.distance(jets[m].p) <= 1e-9 * cut.size;
    if (closed_ends && (jets[0].dp + jets[m].dp).magnitude() > 1.0) {
        jets[m].p = jets[0].p;
        const Vector avg_dp = (jets[0].dp + jets[m].dp).normalized();
        jets[0].dp = avg_dp;
        jets[m].dp = avg_dp;
        const Vector avg_ddp = (jets[0].ddp + jets[m].ddp) * 0.5;
        jets[0].ddp = avg_ddp;
        jets[m].ddp = avg_ddp;
    }
    std::vector<nurbs_hermite::QuinticSpan> ws;
    std::vector<nurbs_hermite::QuinticSpan> ps;
    for (int i = 0; i < m; ++i) {
        ws.push_back({
            t[i],
            t[i + 1],
            jets[i].p,
            jets[i + 1].p,
            jets[i].dp,
            jets[i + 1].dp,
            jets[i].ddp,
            jets[i + 1].ddp,
        });
        ps.push_back({
            t[i],
            t[i + 1],
            jets[i].w,
            jets[i + 1].w,
            jets[i].dw,
            jets[i + 1].dw,
            jets[i].ddw,
            jets[i + 1].ddw,
        });
    }
    const NurbsCurve wn = nurbs_hermite::quintic(ws);
    const NurbsCurve pn = nurbs_hermite::quintic(ps);
    check_ok(
        wn.is_valid() && pn.is_valid(),
        "The contact of a face with its motion could not be fitted"
    );
    world = Curve(wn);
    return pick_exact_branch_pcurve(
        cut,
        world,
        pn,
        m,
        target,
        pcurve
    );
}

/// Refines exact-branch jets, updates `branch.q`, and builds 3D and 2D quintic Hermite curves.
inline double build_quintic_from_exact_jets(
    const FaceContour& cut,
    ContactBranch& branch,
    const std::array<double, 2>& q_front,
    const std::array<double, 2>& q_back,
    double target,
    std::vector<ContourJet>& jets,
    Curve& world,
    Curve2d& pcurve
) {
    const int m = static_cast<int>(jets.size()) - 1;
    for (int i = 0; i <= m; ++i) {
        double ds_l = jets[1].s - jets[0].s;
        if (i > 0)
            ds_l = jets[i].s - jets[i - 1].s;
        double ds_r = jets[m].s - jets[m - 1].s;
        if (i < m)
            ds_r = jets[i + 1].s - jets[i].s;
        jets[i] = eval_exact_jet(
            cut,
            branch,
            q_front,
            q_back,
            jets[i].s,
            0.05 * std::min(ds_l, ds_r)
        );
    }
    branch.q.clear();
    branch.q.push_back(q_front);
    for (int i = 0; i < m; ++i) {
        for (int sub = 1; sub <= 4; ++sub) {
            if (i + 1 == m && sub == 4)
                branch.q.push_back(q_back);
            else
                branch.q.push_back(
                    cut.eval_exact_q(branch, jets[i].s + (jets[i + 1].s - jets[i].s) * sub / 4)
                );
        }
    }
    return fit_quintic_curves_from_jets(
        cut,
        target,
        jets,
        world,
        pcurve
    );
}

/// Samples 33 uniform exact jets on `branch` and attempts an analytic line or circle fit.
inline bool try_exact_analytic_branch(
    const FaceContour& cut,
    const ContactBranch& branch,
    const std::array<double, 2>& q_front,
    const std::array<double, 2>& q_back,
    double target,
    Curve& world,
    Curve2d& pcurve,
    double& out_dev
) {
    const double span = branch.s1 - branch.s0;
    std::vector<Point> sample_pts;
    std::vector<Point> sample_ws;
    std::vector<Vector> sample_dps;
    for (int i = 0; i <= 32; ++i) {
        const ContourJet jt = eval_exact_jet(
            cut,
            branch,
            q_front,
            q_back,
            branch.s0 + span * i / 32,
            1e-3 * span
        );
        sample_pts.push_back(jt.p);
        sample_ws.push_back(jt.w);
        sample_dps.push_back(jt.dp);
    }
    const double chord_len = sample_pts.front().distance(sample_pts.back());
    return try_analytic_branch_fit(
        cut,
        sample_pts,
        sample_ws,
        sample_dps,
        chord_len,
        target,
        world,
        pcurve,
        out_dev
    );
}

/// Fits a 3D curve and 2D pcurve to a closed-form contact branch.
inline double fit_exact_branch(
    const FaceContour& cut,
    ContactBranch& branch,
    double target,
    Curve& world,
    Curve2d& pcurve
) {
    const double span = branch.s1 - branch.s0;
    const std::array<double, 2> q_front = branch.q.front();
    const std::array<double, 2> q_back = branch.q.back();
    double analytic_dev = 0.0;
    if (try_exact_analytic_branch(
            cut,
            branch,
            q_front,
            q_back,
            target,
            world,
            pcurve,
            analytic_dev))
        return analytic_dev;
    const ContourJet j_start = eval_exact_jet(
        cut,
        branch,
        q_front,
        q_back,
        branch.s0,
        1e-3 * span
    );
    std::vector<ContourJet> jets{j_start};
    std::array<ContourJet, 5> seed_jets;
    seed_jets[0] = j_start;
    for (int k = 1; k <= 4; ++k)
        seed_jets[k] = eval_exact_jet(
            cut,
            branch,
            q_front,
            q_back,
            branch.s0 + span * k / 4,
            1e-3 * span
        );
    for (int k = 0; k < 4; ++k)
        subdivide_exact_jets(
            cut,
            branch,
            q_front,
            q_back,
            3.0 * target,
            seed_jets[k],
            seed_jets[k + 1],
            1,
            jets
        );
    return build_quintic_from_exact_jets(
        cut,
        branch,
        q_front,
        q_back,
        target,
        jets,
        world,
        pcurve
    );
}

/// Evaluates first-order tangent and UV rate vectors at discrete branch sample `q`.
inline void eval_discrete_first_jet(
    const FaceContour& cut,
    const std::array<double, 2>& q,
    const std::array<double, 2>& toward,
    Vector& tangent,
    Vector& rate
) {
    std::array<double, 2> tau{};
    check_ok(cut.along(q, tau), "The contact of a face with its motion has no direction");
    if (tau[0] * toward[0] + tau[1] * toward[1] < 0.0)
        tau = {-tau[0], -tau[1]};
    const Vector v = cut.speed(q, tau);
    const double len = v.magnitude();
    check_ok(len > 1e-12, "The contact of a face with its motion stands still on the surface");
    tangent = v * (1.0 / len);
    rate = Vector(tau[0] * cut.scale[0] / len, tau[1] * cut.scale[1] / len, 0.0);
}

/// Settles a nearby point along `tau` and computes its tangent, UV rate, and chord distance.
inline double eval_beside_discrete_node(
    const FaceContour& cut,
    const std::array<double, 2>& q,
    const std::array<double, 2>& tau,
    const std::array<double, 2>& toward_i,
    const Point& p_base,
    double step_q,
    Vector& tangent,
    Vector& rate
) {
    std::array<double, 2> at{q[0] + step_q * tau[0], q[1] + step_q * tau[1]};
    check_ok(cut.settle(at), "The contact of a face with its motion could not be followed");
    eval_discrete_first_jet(
        cut,
        at,
        toward_i,
        tangent,
        rate
    );
    return cut.point(at).distance(p_base);
}

/// Bundled discrete-branch sample tables used during adaptive Hermite fitting.
struct DiscreteBranchData {
    std::vector<double> t;   // Chord-curvature parameter per sample
    std::vector<Point> p;    // 3D surface point per sample
    std::vector<Point> w;    // 2D surface UV point per sample
    std::vector<Vector> dp;  // Unit 3D tangent per sample
    std::vector<Vector> dw;  // Arc-length UV rate per sample
    std::vector<Vector> ddp; // Second-order 3D derivative per sample
    std::vector<Vector> ddw; // Second-order UV derivative per sample
    std::vector<bool> known; // True once second derivatives at sample `i` are computed
};

/// Computes one-sided second-order derivatives at an endpoint of a discrete branch.
inline void eval_endpoint_discrete_second_jet(
    const FaceContour& cut,
    const std::array<double, 2>& q,
    const std::array<double, 2>& tau,
    const std::array<double, 2>& toward_i,
    int i,
    double reach,
    DiscreteBranchData& d
) {
    double side = -1.0;
    if (i == 0)
        side = 1.0;
    Vector ta;
    Vector ra;
    Vector tc;
    Vector rc;
    const double a = eval_beside_discrete_node(
        cut,
        q,
        tau,
        toward_i,
        d.p[i],
        side * reach,
        ta,
        ra
    );
    eval_beside_discrete_node(
        cut,
        q,
        tau,
        toward_i,
        d.p[i],
        2.0 * side * reach,
        tc,
        rc
    );
    d.ddp[i] = (d.dp[i] * -3.0 + ta * 4.0 - tc) * (side / (2.0 * a));
    d.ddw[i] = (d.dw[i] * -3.0 + ra * 4.0 - rc) * (side / (2.0 * a));
}

/// Lazily computes second-order 3D and UV derivatives at discrete branch node `i`.
inline void ensure_discrete_second_jet(
    const FaceContour& cut,
    const ContactBranch& branch,
    int i,
    DiscreteBranchData& d
) {
    if (d.known[i])
        return;
    d.known[i] = true;
    const int n = static_cast<int>(branch.q.size()) - 1;
    int next_i = i - 1;
    double dir_s = -1.0;
    if (i < n) {
        next_i = i + 1;
        dir_s = 1.0;
    }
    const std::array<double, 2> toward_i{
        dir_s * (branch.q[next_i][0] - branch.q[i][0]),
        dir_s * (branch.q[next_i][1] - branch.q[i][1]),
    };
    const double reach = 0.2 * qgap(branch.q[i], branch.q[next_i]);
    const std::array<double, 2> q = branch.q[i];
    std::array<double, 2> tau{};
    check_ok(cut.along(q, tau), "The contact of a face with its motion has no direction");
    if (tau[0] * toward_i[0] + tau[1] * toward_i[1] < 0.0)
        tau = {-tau[0], -tau[1]};
    if (i > 0 && i < n) {
        Vector ta;
        Vector ra;
        Vector tc;
        Vector rc;
        const double a = eval_beside_discrete_node(
            cut,
            q,
            tau,
            toward_i,
            d.p[i],
            -reach,
            ta,
            ra
        );
        const double c = eval_beside_discrete_node(
            cut,
            q,
            tau,
            toward_i,
            d.p[i],
            reach,
            tc,
            rc
        );
        d.ddp[i] = (tc - ta) * (1.0 / (a + c));
        d.ddw[i] = (rc - ra) * (1.0 / (a + c));
        return;
    }
    eval_endpoint_discrete_second_jet(
        cut,
        q,
        tau,
        toward_i,
        i,
        reach,
        d
    );
}

/// Samples first-order 3D and UV jets along discrete polyline `branch.q`.
inline DiscreteBranchData sample_discrete_first_jets(
    const FaceContour& cut,
    const ContactBranch& branch
) {
    const int n = static_cast<int>(branch.q.size()) - 1;
    DiscreteBranchData d;
    d.t.assign(n + 1, 0.0);
    d.p.resize(n + 1);
    d.w.resize(n + 1);
    d.dp.resize(n + 1);
    d.dw.resize(n + 1);
    d.ddp.resize(n + 1);
    d.ddw.resize(n + 1);
    d.known.assign(n + 1, false);
    for (int i = 0; i <= n; ++i) {
        d.p[i] = cut.point(branch.q[i]);
        d.w[i] = cut.uv(branch.q[i]);
        std::array<double, 2> toward;
        if (i < n)
            toward = {branch.q[i + 1][0] - branch.q[i][0], branch.q[i + 1][1] - branch.q[i][1]};
        else
            toward = {branch.q[i][0] - branch.q[i - 1][0], branch.q[i][1] - branch.q[i - 1][1]};
        eval_discrete_first_jet(
            cut,
            branch.q[i],
            toward,
            d.dp[i],
            d.dw[i]
        );
        if (i > 0) {
            const Vector d_dp = d.dp[i] - d.dp[i - 1];
            d.t[i] = d.t[i - 1] + d.p[i].distance(d.p[i - 1]) * (1.0 + d_dp.dot(d_dp) / 24.0);
        }
    }
    return d;
}

/// Fits one candidate `spans`-piece quintic Hermite curve pair to discrete branch `d`.
inline double fit_discrete_quintic_spans(
    const FaceContour& cut,
    const ContactBranch& branch,
    int spans,
    DiscreteBranchData& d,
    Curve& world,
    Curve2d& pcurve
) {
    const int n = static_cast<int>(branch.q.size()) - 1;
    std::vector<nurbs_hermite::QuinticSpan> ws;
    std::vector<nurbs_hermite::QuinticSpan> ps;
    std::vector<int> node(spans + 1);
    for (int k = 0; k <= spans; ++k) {
        node[k] = static_cast<int>(std::llround(static_cast<double>(k) * n / spans));
        ensure_discrete_second_jet(
            cut,
            branch,
            node[k],
            d
        );
    }
    for (int k = 0; k < spans; ++k) {
        const int a = node[k];
        const int c = node[k + 1];
        ws.push_back({d.t[a], d.t[c], d.p[a], d.p[c], d.dp[a], d.dp[c], d.ddp[a], d.ddp[c]});
        ps.push_back({d.t[a], d.t[c], d.w[a], d.w[c], d.dw[a], d.dw[c], d.ddw[a], d.ddw[c]});
    }
    const NurbsCurve wn = nurbs_hermite::quintic(ws);
    const NurbsCurve pn = nurbs_hermite::quintic(ps);
    check_ok(
        wn.is_valid() && pn.is_valid(),
        "The contact of a face with its motion could not be fitted"
    );
    world = Curve(wn);
    pcurve = Curve2d(pn);
    return measure_branch_dev(
        cut,
        world,
        pcurve,
        spans
    );
}

/// Fits a 3D curve and 2D pcurve to a marched discrete contact branch.
inline double fit_branch(
    const FaceContour& cut,
    ContactBranch& branch,
    double target,
    Curve& world,
    Curve2d& pcurve
) {
    if (branch.has_exact_q)
        return fit_exact_branch(
            cut,
            branch,
            target,
            world,
            pcurve
        );
    const int n = static_cast<int>(branch.q.size()) - 1;
    DiscreteBranchData d = sample_discrete_first_jets(cut, branch);
    double analytic_dev = 0.0;
    if (try_analytic_branch_fit(
        cut,
        d.p,
        d.w,
        d.dp,
        d.t[n],
        target,
        world,
        pcurve,
        analytic_dev
    ))
        return analytic_dev;
    double dev = 1e300;
    const int max_spans = std::min(n, 24);
    int spans = std::min(max_spans, 4);
    while (spans <= max_spans) {
        dev = fit_discrete_quintic_spans(
            cut,
            branch,
            spans,
            d,
            world,
            pcurve
        );
        if (dev <= target)
            break;
        if (spans == max_spans)
            spans = max_spans + 1;
        else
            spans = std::min(max_spans, spans + (spans + 1) / 2);
    }
    return dev;
}

// ═══════════════════════════════════════════════════════════════════════════
// Face splitting along contact curves
// ═══════════════════════════════════════════════════════════════════════════

/// Samples the minimum and maximum outward normal-velocity cosine over a face mesh.
inline std::pair<double, double> face_lead(
    const BRep& b,
    int f,
    const Mesh& mesh,
    const std::function<Vector(const Point&)>& velocity
) {
    const Surface& s = b.m_surfaces[b.m_faces[f].surface_index];
    double out = -1.0;
    if (b.face_orientation(f) == CF)
        out = 1.0;
    const std::pair<std::vector<Point>, std::vector<std::vector<size_t>>> vf =
        mesh.to_vertices_and_faces();
    double least = 1.0;
    double most = -1.0;
    for (const std::vector<size_t>& tri : vf.second) {
        Point p(0, 0, 0);
        for (size_t i : tri)
            p = p + (vf.first[i] - Point(0, 0, 0)) * (1.0 / tri.size());
        const std::pair<double, double> uv = s.closest_parameters(p);
        const Vector v = velocity(s.point_at(uv.first, uv.second));
        if (v.magnitude() < 1e-12)
            continue;
        const double d = s.normal_at(uv.first, uv.second).dot(v) * out / v.magnitude();
        least = std::min(least, d);
        most = std::max(most, d);
    }
    return {least, most};
}

/// Duplicates any surface shared by more than one face along with its edge pcurves.
inline void unshare_face_surfaces(BRep& src) {
    std::vector<int> owners(src.m_surfaces.size(), 0);
    for (BRepFace& fc : src.m_faces) {
        if (++owners[fc.surface_index] > 1) {
            const int old_si = fc.surface_index;
            const int new_si = src.add_surface(src.m_surfaces[old_si]);
            fc.surface_index = new_si;
            for (const BRepRef& wr : fc.wires) {
                for (const BRepRef& er : src.m_wires[wr.index].edges) {
                    BRepEdge& ed = src.m_edges[er.index];
                    const size_t m = ed.pcurves.size();
                    for (size_t k = 0; k < m; ++k) {
                        if (ed.pcurves[k].surface_index == old_si) {
                            BRepCurveOnSurface copy = ed.pcurves[k];
                            copy.surface_index = new_si;
                            ed.pcurves.push_back(copy);
                        }
                    }
                }
            }
        }
    }
}

/// Assigns BRep vertices to all claimed boundary and saddle roots across cut faces.
inline void collect_edge_splits(
    const BRep& src,
    double size,
    double tolerance,
    std::vector<std::unique_ptr<FaceContour>>& cuts,
    BRep& b,
    std::vector<std::vector<EdgeSplit>>& splits
) {
    for (size_t f = 0; f < cuts.size(); ++f) {
        if (!cuts[f])
            continue;
        FaceContour& cut = *cuts[f];
        for (BoundaryRoot& root : cut.roots) {
            if (root.vertex >= 0 || !root.taken)
                continue;
            if (root.use < 0) {
                root.vertex = b.add_vertex(cut.point(root.q), tolerance);
                continue;
            }
            const int e = cut.uses[root.use].edge;
            const BRepEdge& ed = src.m_edges[e];
            if (ed.degenerated) {
                root.vertex = ed.start_vertex;
                bool dup = false;
                for (const EdgeSplit& sp : splits[e]) {
                    if (std::abs(sp.s - root.s) < 1e-9)
                        dup = true;
                }
                if (!dup)
                    splits[e].push_back({root.s, ed.start_vertex});
                continue;
            }
            const Curve& c = src.m_curves_3d[ed.curve_3d_index];
            const std::pair<double, double> erng = src.edge_range(e);
            const double t0 = erng.first;
            const double t1 = erng.second;
            const Point p = c.point_at(t0 + (t1 - t0) * root.s);
            const double merge_tol = std::max(10.0 * tolerance, 1e-8 * size);
            for (const EdgeSplit& sp : splits[e]) {
                if (c.point_at(t0 + (t1 - t0) * sp.s).distance(p) < merge_tol)
                    root.vertex = sp.vertex;
            }
            if (root.vertex < 0) {
                const double fit_err = 2.0 * p.distance(cut.point(root.q));
                const double vtol = std::max({ed.tolerance, tolerance, fit_err});
                root.vertex = b.add_vertex(p, vtol);
                splits[e].push_back({root.s, root.vertex});
            }
        }
    }
}

/// Splits all source BRep edges at recorded contact vertices and updates pcurve ranges.
inline void build_split_edges(
    const BRep& src,
    std::vector<std::vector<EdgeSplit>>& splits,
    BRep& b,
    std::vector<std::vector<int>>& pieces,
    std::vector<std::vector<double>>& bounds
) {
    const int ne = src.edge_count();
    for (int e = 0; e < ne; ++e) {
        const BRepEdge& ed = src.m_edges[e];
        std::sort(splits[e].begin(), splits[e].end(), less_edge_split);
        bounds[e].push_back(0.0);
        for (const EdgeSplit& sp : splits[e])
            bounds[e].push_back(sp.s);
        bounds[e].push_back(1.0);
        const std::pair<double, double> erng = src.edge_range(e);
        const double t0 = erng.first;
        const double t1 = erng.second;
        for (size_t k = 0; k + 1 < bounds[e].size(); ++k) {
            const double a = bounds[e][k];
            const double c = bounds[e][k + 1];
            int va = ed.start_vertex;
            if (k > 0)
                va = splits[e][k - 1].vertex;
            int vc = ed.end_vertex;
            if (k + 2 != bounds[e].size())
                vc = splits[e][k].vertex;
            const bool cut_here = bounds[e].size() > 2;
            std::array<double, 2> sub_range = ed.range;
            if (cut_here && !ed.degenerated)
                sub_range = {t0 + (t1 - t0) * a, t0 + (t1 - t0) * c};
            const int made = b.add_edge(
                ed.curve_3d_index,
                va,
                vc,
                ed.tolerance,
                sub_range
            );
            for (BRepCurveOnSurface cs : ed.pcurves) {
                if (cut_here) {
                    const std::pair<double, double> pr = src.pcurve_range(cs, false);
                    cs.range = {
                        pr.first + (pr.second - pr.first) * a,
                        pr.first + (pr.second - pr.first) * c,
                    };
                    if (cs.curve_2d_index_2 >= 0) {
                        const std::pair<double, double> pr2 = src.pcurve_range(cs, true);
                        cs.range_2 = {
                            pr2.first + (pr2.second - pr2.first) * a,
                            pr2.first + (pr2.second - pr2.first) * c,
                        };
                    }
                }
                b.m_edges[made].pcurves.push_back(cs);
            }
            pieces[e].push_back(made);
        }
    }
}

/// Rebuilds an unsplit face from its subdivided boundary edge pieces.
inline void rebuild_unsplit_face(
    const BRep& src,
    int f,
    bool is_whole_leading,
    const std::vector<std::vector<int>>& pieces,
    BRep& b,
    std::vector<std::vector<BRepRef>>& made_faces,
    std::vector<std::pair<int, int>>& used,
    std::vector<int>& leading
) {
    const BRepFace& fc = src.m_faces[f];
    std::vector<BRepRef> wires;
    for (const BRepRef& wr : fc.wires) {
        std::vector<BRepRef> refs;
        for (const BRepRef& r : src.m_wires[wr.index].edges) {
            std::vector<BRepRef> part;
            for (int pc : pieces[r.index])
                part.push_back({pc, r.orientation});
            if (r.orientation == CR)
                std::reverse(part.begin(), part.end());
            refs.insert(refs.end(), part.begin(), part.end());
            for (const BRepRef& x : part)
                used.push_back({x.index, fc.surface_index});
        }
        wires.push_back({b.add_wire(refs), wr.orientation});
    }
    const int made = b.add_face(fc.surface_index, wires, fc.tolerance);
    b.m_faces[made].facecolor = fc.facecolor;
    made_faces[f].push_back({made, CF});
    if (is_whole_leading)
        leading.push_back(made);
}

/// Finds or creates a 2D planar node index within `1e-6` of `q`.
inline int find_or_add_2d_node(
    std::vector<std::array<double, 2>>& nodes,
    const std::array<double, 2>& q
) {
    for (size_t i = 0; i < nodes.size(); ++i) {
        if (qgap(nodes[i], q) < 1e-6)
            return static_cast<int>(i);
    }
    nodes.push_back(q);
    return static_cast<int>(nodes.size()) - 1;
}

/// Assigns endpoint nodes and departure angles to `h` and appends it to `halves`.
inline void push_finished_half_edge(
    HalfEdge2d h,
    std::vector<std::array<double, 2>>& nodes,
    std::vector<HalfEdge2d>& halves
) {
    h.a = find_or_add_2d_node(nodes, h.q.front());
    h.c = find_or_add_2d_node(nodes, h.q.back());
    h.leave = std::atan2(h.q[1][1] - h.q[0][1], h.q[1][0] - h.q[0][0]);
    const size_t m = h.q.size() - 1;
    h.back = std::atan2(h.q[m - 1][1] - h.q[m][1], h.q[m - 1][0] - h.q[m][0]);
    halves.push_back(std::move(h));
}

/// Attempts to split a closed multi-span NURBS contact loop into four edges.
inline bool try_emit_quad_closed_branch(
    int f,
    ContactBranch& br,
    const Curve& world,
    const Curve2d& pcurve,
    int va,
    int vc,
    double dev,
    double tolerance,
    BRep& b,
    std::vector<int>& contact_edges,
    std::vector<std::array<double, 2>>& nodes,
    std::vector<HalfEdge2d>& halves
) {
    if (va != vc || world.kind() != Curve::Kind::Nurbs || pcurve.kind() != Curve2d::Kind::Nurbs)
        return false;
    if (world.nurbs().span_count() < 12
        || br.q.size() != static_cast<size_t>(4 * world.nurbs().span_count() + 1))
        return false;
    const NurbsCurve wn_full = world.nurbs();
    const NurbsCurve pn_full = pcurve.nurbs();
    const std::vector<double> sv_spans = wn_full.get_span_vector();
    const int n_sp = static_cast<int>(sv_spans.size()) - 1;
    constexpr int K = 4;
    std::array<int, K + 1> idx_sp{};
    std::array<int, K + 1> v_loop{};
    idx_sp[0] = 0;
    idx_sp[K] = n_sp;
    v_loop[0] = va;
    v_loop[K] = vc;
    for (int k = 1; k < K; ++k) {
        idx_sp[k] = (n_sp * k) / K;
        const Point pk = wn_full.point_at(sv_spans[idx_sp[k]]);
        v_loop[k] = b.add_vertex(pk, std::max(tolerance, 2.0 * dev));
    }
    std::array<NurbsCurve, K> w_parts;
    std::array<NurbsCurve, K> p_parts;
    for (int k = 0; k < K; ++k) {
        w_parts[k] = wn_full;
        p_parts[k] = pn_full;
        const bool ok = w_parts[k].trim(sv_spans[idx_sp[k]], sv_spans[idx_sp[k + 1]])
            && p_parts[k].trim(sv_spans[idx_sp[k]], sv_spans[idx_sp[k + 1]])
            && w_parts[k].is_valid()
            && p_parts[k].is_valid();
        if (!ok)
            return false;
    }
    for (int k = 0; k < K; ++k) {
        const int c2_sub = b.add_curve_2d(Curve2d(p_parts[k]));
        const int e_sub = b.add_edge(
            b.add_curve_3d(Curve(w_parts[k])),
            v_loop[k],
            v_loop[k + 1],
            std::max(tolerance, 2.0 * dev)
        );
        if (k == 0)
            br.edge = e_sub;
        contact_edges.push_back(e_sub);
        const std::vector<std::array<double, 2>> q_sub(
            br.q.begin() + 4 * idx_sp[k],
            br.q.begin() + 4 * idx_sp[k + 1] + 1
        );
        push_finished_half_edge({e_sub, CF, q_sub}, nodes, halves);
        push_finished_half_edge(
            {e_sub, CR, std::vector<std::array<double, 2>>(q_sub.rbegin(), q_sub.rend())},
            nodes,
            halves
        );
        halves.back().a = halves[halves.size() - 2].c;
        halves.back().c = halves[halves.size() - 2].a;
        b.add_pcurve(e_sub, -1 - f, c2_sub);
    }
    return true;
}

/// Emits twin half-edges and BRep edge geometry for one contact branch on face `f`.
inline void emit_contact_branch_half_edges(
    int f,
    FaceContour& cut,
    ContactBranch& br,
    double size,
    double tolerance,
    bool split_closed_loops,
    BRep& b,
    std::vector<int>& contact_edges,
    std::vector<std::array<double, 2>>& nodes,
    std::vector<HalfEdge2d>& halves
) {
    Curve world;
    Curve2d pcurve;
    const double dev = fit_branch(
        cut,
        br,
        std::max(0.2 * tolerance, 2e-9 * size),
        world,
        pcurve
    );
    int va = -1;
    int vc = -1;
    if (br.from < 0) {
        va = b.add_vertex(world.point_at(world.domain().first), tolerance);
        vc = va;
    } else {
        va = cut.roots[br.from].vertex;
        vc = cut.roots[br.to].vertex;
    }
    const std::pair<double, double> wdom = world.domain();
    const double da = 2.0 * world.point_at(wdom.first).distance(b.m_vertices[va].point);
    const double dc = 2.0 * world.point_at(wdom.second).distance(b.m_vertices[vc].point);
    b.m_vertices[va].tolerance = std::max(b.m_vertices[va].tolerance, da);
    b.m_vertices[vc].tolerance = std::max(b.m_vertices[vc].tolerance, dc);
    if (split_closed_loops
        && try_emit_quad_closed_branch(
            f,
            br,
            world,
            pcurve,
            va,
            vc,
            dev,
            tolerance,
            b,
            contact_edges,
            nodes,
            halves))
        return;
    const int c2 = b.add_curve_2d(pcurve);
    br.edge = b.add_edge(
        b.add_curve_3d(world),
        va,
        vc,
        std::max(tolerance, 2.0 * dev)
    );
    contact_edges.push_back(br.edge);
    push_finished_half_edge({br.edge, CF, br.q}, nodes, halves);
    push_finished_half_edge(
        {br.edge, CR, std::vector<std::array<double, 2>>(br.q.rbegin(), br.q.rend())},
        nodes,
        halves
    );
    halves.back().a = halves[halves.size() - 2].c;
    halves.back().c = halves[halves.size() - 2].a;
    b.add_pcurve(br.edge, -1 - f, c2);
}

/// Builds boundary and twin contact half-edges in normalized UV space for face `f`.
inline void build_face_half_edges(
    int f,
    FaceContour& cut,
    const std::vector<std::vector<int>>& pieces,
    const std::vector<std::vector<double>>& bounds,
    double size,
    double tolerance,
    bool split_closed_loops,
    BRep& b,
    std::vector<int>& contact_edges,
    std::vector<HalfEdge2d>& halves
) {
    std::vector<std::array<double, 2>> nodes;
    for (const EdgeUse2d& use : cut.uses) {
        const int e = use.edge;
        for (size_t i = 0; i < pieces[e].size(); ++i) {
            size_t k = pieces[e].size() - 1 - i;
            if (use.forward)
                k = i;
            double a = bounds[e][k + 1];
            double c = bounds[e][k];
            BRepOrientation ori = CR;
            if (use.forward) {
                a = bounds[e][k];
                c = bounds[e][k + 1];
                ori = CF;
            }
            HalfEdge2d h{pieces[e][k], ori, {}};
            const int m = std::max(4, static_cast<int>(std::ceil(96.0 * std::abs(c - a))));
            h.q.push_back(cut.at(use, a));
            h.q.push_back(cut.at(use, a + (c - a) * 1e-3));
            for (int j = 1; j < m; ++j)
                h.q.push_back(cut.at(use, a + (c - a) * j / m));
            h.q.push_back(cut.at(use, c - (c - a) * 1e-3));
            h.q.push_back(cut.at(use, c));
            push_finished_half_edge(std::move(h), nodes, halves);
        }
    }
    for (ContactBranch& br : cut.branches)
        emit_contact_branch_half_edges(
            f,
            cut,
            br,
            size,
            tolerance,
            split_closed_loops,
            b,
            contact_edges,
            nodes,
            halves
        );
}

/// Traces minimal left-turning face cycles from the planar half-edge arrangement.
inline std::vector<std::vector<int>> extract_half_edge_loops(
    const std::vector<HalfEdge2d>& halves
) {
    std::vector<bool> taken(halves.size(), false);
    std::vector<std::vector<int>> loops;
    for (size_t start = 0; start < halves.size(); ++start) {
        if (taken[start])
            continue;
        std::vector<int> loop;
        size_t cur = start;
        for (size_t guard = 0; guard <= halves.size(); ++guard) {
            check_ok(
                !taken[cur] && loop.size() <= halves.size(),
                "The pieces of a face split along its contact do not close into loops"
            );
            taken[cur] = true;
            loop.push_back(static_cast<int>(cur));
            int next = -1;
            double best = 1e300;
            for (size_t h = 0; h < halves.size(); ++h) {
                if (halves[h].a != halves[cur].c)
                    continue;
                double turn = std::fmod(halves[cur].back - halves[h].leave + 2.0 * CTURN, CTURN);
                if (turn < 1e-9)
                    turn += CTURN;
                if (turn < best) {
                    best = turn;
                    next = static_cast<int>(h);
                }
            }
            check_ok(next >= 0, "A piece of a face split along its contact leads nowhere");
            cur = static_cast<size_t>(next);
            if (cur == start)
                break;
        }
        loops.push_back(std::move(loop));
    }
    return loops;
}

/// Evaluates the minimum and maximum of `cut.g` inside outer polygon `o` minus its holes.
inline void sample_subface_lead_range(
    const FaceContour& cut,
    size_t o,
    const std::vector<std::vector<std::array<double, 2>>>& polygons,
    const std::vector<int>& outer,
    double& least,
    double& most
) {
    constexpr int N = 64;
    most = 0.0;
    least = 0.0;
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            const std::array<double, 2> q{(i + 0.5) / N, (j + 0.5) / N};
            bool in = qwithin(polygons[o], q);
            for (size_t l = 0; l < polygons.size() && in; ++l)
                in = !(outer[l] == static_cast<int>(o) && qwithin(polygons[l], q));
            if (!in)
                continue;
            const double val = cut.g(q);
            most = std::max(most, val);
            least = std::min(least, val);
        }
    }
    if (most == 0.0 && least == 0.0) {
        for (size_t k = 0; k < polygons[o].size(); ++k) {
            const std::array<double, 2>& qa = polygons[o][k];
            const std::array<double, 2>& qb = polygons[o][(k + 1) % polygons[o].size()];
            const double dx = qb[0] - qa[0];
            const double dy = qb[1] - qa[1];
            const double dl = std::hypot(dx, dy);
            if (dl <= 1e-12)
                continue;
            const std::array<double, 2> probe{
                0.5 * (qa[0] + qb[0]) - 1e-4 * dy / dl,
                0.5 * (qa[1] + qb[1]) + 1e-4 * dx / dl,
            };
            if (qwithin(polygons[o], probe)) {
                const double val = cut.g(probe);
                most = std::max(most, val);
                least = std::min(least, val);
            }
        }
    }
}

/// Ensures edge `edge_id` carries a pcurve bound to `si` copied from `-1 - f` or `orig_si`.
inline void ensure_subface_pcurve(
    BRep& b,
    int edge_id,
    int f,
    int orig_si,
    int si
) {
    BRepEdge& ed = b.m_edges[edge_id];
    int from_si = orig_si;
    for (const BRepCurveOnSurface& c : ed.pcurves) {
        if (c.surface_index == -1 - f) {
            from_si = -1 - f;
            break;
        }
    }
    for (const BRepCurveOnSurface& c : ed.pcurves) {
        if (c.surface_index == si)
            return;
    }
    for (const BRepCurveOnSurface& c : ed.pcurves) {
        if (c.surface_index == from_si) {
            BRepCurveOnSurface cs = c;
            cs.surface_index = si;
            ed.pcurves.push_back(cs);
            return;
        }
    }
}

/// Assigns each negative-area hole loop to its smallest enclosing positive-area loop.
inline std::vector<int> build_hole_enclosure(
    const std::vector<HalfEdge2d>& halves,
    const std::vector<std::vector<int>>& loops,
    std::vector<std::vector<std::array<double, 2>>>& polygons,
    std::vector<double>& areas
) {
    for (const std::vector<int>& loop : loops) {
        polygons.emplace_back();
        for (int h : loop) {
            const std::vector<std::array<double, 2>>& hq = halves[h].q;
            polygons.back().insert(polygons.back().end(), hq.begin(), hq.end() - 1);
        }
        areas.push_back(qarea(polygons.back()));
    }
    std::vector<int> outer(loops.size(), -1);
    for (size_t l = 0; l < loops.size(); ++l) {
        if (areas[l] > 0.0)
            continue;
        for (size_t o = 0; o < loops.size(); ++o) {
            if (areas[o] > 0.0
                && qwithin(polygons[o], polygons[l][0])
                && (outer[l] < 0 || areas[o] < areas[outer[l]]))
                outer[l] = static_cast<int>(o);
        }
        check_ok(outer[l] >= 0, "A hole of a face split along its contact lies in no piece of it");
    }
    return outer;
}

/// Builds the outer and inner wire references for split subface `o` on surface `si`.
inline std::vector<BRepRef> build_subface_wires(
    int f,
    int orig_si,
    int si,
    size_t o,
    const std::vector<HalfEdge2d>& halves,
    const std::vector<std::vector<int>>& loops,
    const std::vector<int>& outer,
    BRep& b,
    std::vector<std::pair<int, int>>& used
) {
    std::vector<BRepRef> wires;
    for (size_t l = 0; l < loops.size(); ++l) {
        if (l != o && outer[l] != static_cast<int>(o))
            continue;
        std::vector<BRepRef> refs;
        for (int h : loops[l]) {
            refs.push_back({halves[h].edge, halves[h].o});
            ensure_subface_pcurve(
                b,
                halves[h].edge,
                f,
                orig_si,
                si
            );
            used.push_back({halves[h].edge, si});
        }
        if (l == o)
            wires.insert(wires.begin(), {b.add_wire(refs), CF});
        else
            wires.push_back({b.add_wire(refs), CF});
    }
    return wires;
}

/// Assembles subfaces from extracted half-edge loops and classifies leading subfaces.
inline void emit_split_subfaces(
    const BRep& src,
    int f,
    const FaceContour& cut,
    const std::vector<HalfEdge2d>& halves,
    const std::vector<std::vector<int>>& loops,
    BRep& b,
    std::vector<std::vector<BRepRef>>& made_faces,
    std::vector<std::pair<int, int>>& used,
    std::vector<int>& leading
) {
    const BRepFace& fc = src.m_faces[f];
    std::vector<std::vector<std::array<double, 2>>> polygons;
    std::vector<double> areas;
    const std::vector<int> outer = build_hole_enclosure(
        halves,
        loops,
        polygons,
        areas
    );
    bool first = true;
    for (size_t o = 0; o < loops.size(); ++o) {
        if (areas[o] <= 0.0)
            continue;
        double least = 0.0;
        double most = 0.0;
        sample_subface_lead_range(
            cut,
            o,
            polygons,
            outer,
            least,
            most
        );
        check_ok(
            most > 0.0 || least < 0.0,
            "A piece of a face split along its contact is too thin to tell which way it looks"
        );
        check_ok(
            std::min(most, -least) < 1e-3 * std::max(most, -least) + 1e-5,
            "A face split along its contact still leads its motion in part"
        );
        int si = fc.surface_index;
        if (!first)
            si = b.add_surface(src.m_surfaces[fc.surface_index]);
        first = false;
        const std::vector<BRepRef> wires = build_subface_wires(
            f,
            fc.surface_index,
            si,
            o,
            halves,
            loops,
            outer,
            b,
            used
        );
        const int made = b.add_face(si, wires, fc.tolerance);
        made_faces[f].push_back({made, CF});
        if (most > -least)
            leading.push_back(made);
    }
}

/// Removes temporary or unreferenced pcurves and rebuilds shells and solids on `b`.
inline void finalize_split_brep(
    const BRep& src,
    const std::vector<std::vector<BRepRef>>& made_faces,
    std::vector<std::pair<int, int>>& used,
    BRep& b
) {
    std::sort(used.begin(), used.end());
    for (int e = 0; e < b.edge_count(); ++e) {
        std::vector<BRepCurveOnSurface> kept;
        for (const BRepCurveOnSurface& c : b.m_edges[e].pcurves) {
            const std::pair<int, int> key(e, c.surface_index);
            if (std::binary_search(used.begin(), used.end(), key))
                kept.push_back(c);
        }
        b.m_edges[e].pcurves = std::move(kept);
    }
    std::vector<int> shell_of(src.shell_count());
    for (int s_idx = 0; s_idx < src.shell_count(); ++s_idx) {
        std::vector<BRepRef> refs;
        for (const BRepRef& r : src.m_shells[s_idx].faces) {
            for (const BRepRef& made : made_faces[r.index])
                refs.push_back({made.index, r.orientation});
        }
        shell_of[s_idx] = b.add_shell(refs);
    }
    for (const BRepSolid& sd : src.m_solids) {
        std::vector<BRepRef> refs;
        for (const BRepRef& r : sd.shells)
            refs.push_back({shell_of[r.index], r.orientation});
        b.add_solid(refs);
    }
    brep_make::checked(b, "The solid split along its contact with the motion");
}

/// Computes solid extent and traces `FaceContour` branches on all mixed-lead faces.
inline double trace_mixed_lead_faces(
    const BRep& src,
    const std::function<Vector(const Point&)>& velocity,
    std::vector<std::unique_ptr<FaceContour>>& cuts,
    std::vector<bool>& whole
) {
    constexpr double edge_eps = 1e-6;
    const std::vector<Mesh> meshes = src.face_meshes();
    Point low(1e300, 1e300, 1e300);
    Point high(-1e300, -1e300, -1e300);
    double vref = 0.0;
    for (const Mesh& mesh : meshes) {
        for (const Point& p : mesh.to_vertices_and_faces().first) {
            for (int i = 0; i < 3; ++i) {
                low[i] = std::min(low[i], p[i]);
                high[i] = std::max(high[i], p[i]);
            }
            vref = std::max(vref, velocity(p).magnitude());
        }
    }
    const double size = low.distance(high);
    check_ok(vref > 0.0 && size > 0.0, "The solid does not move");
    for (int f = 0; f < src.face_count(); ++f) {
        const std::pair<double, double> lr = face_lead(
            src,
            f,
            meshes[f],
            velocity
        );
        if (lr.first < -edge_eps && lr.second > edge_eps) {
            cuts[f] = std::make_unique<FaceContour>(
                src,
                f,
                velocity,
                vref,
                size
            );
            cuts[f]->trace();
            check_ok(
                !cuts[f]->branches.empty(),
                "A face of the solid leads its motion in part, but no contact was found on it"
            );
        } else {
            whole[f] = lr.second > edge_eps && !(lr.first <= edge_eps && lr.second < 1e-3);
        }
    }
    return size;
}

/// Rebuilds all split and unsplit faces of `src` onto `b` and collects `leading`.
inline void rebuild_all_split_faces(
    const BRep& src,
    double size,
    double tolerance,
    bool split_closed_loops,
    const std::vector<bool>& whole,
    std::vector<std::unique_ptr<FaceContour>>& cuts,
    const std::vector<std::vector<int>>& pieces,
    const std::vector<std::vector<double>>& bounds,
    BRep& b,
    std::vector<std::vector<BRepRef>>& made_faces,
    std::vector<std::pair<int, int>>& used,
    std::vector<int>& leading,
    std::vector<int>& contact_edges
) {
    leading.clear();
    contact_edges.clear();
    for (int f = 0; f < src.face_count(); ++f) {
        if (!cuts[f]) {
            rebuild_unsplit_face(
                src,
                f,
                whole[f],
                pieces,
                b,
                made_faces,
                used,
                leading
            );
            continue;
        }
        std::vector<HalfEdge2d> halves;
        build_face_half_edges(
            f,
            *cuts[f],
            pieces,
            bounds,
            size,
            tolerance,
            split_closed_loops,
            b,
            contact_edges,
            halves
        );
        const std::vector<std::vector<int>> loops = extract_half_edge_loops(halves);
        emit_split_subfaces(
            src,
            f,
            *cuts[f],
            halves,
            loops,
            b,
            made_faces,
            used,
            leading
        );
    }
}

/// Initializes output BRep geometry tables copied from `src`.
inline BRep init_split_target_brep(const BRep& src) {
    BRep b;
    b.name = src.name;
    b.m_surfaces = src.m_surfaces;
    b.m_curves_3d = src.m_curves_3d;
    b.m_curves_2d = src.m_curves_2d;
    b.m_vertices = src.m_vertices;
    return b;
}

/// Splits all mixed-lead faces of `solid` along their motion-contact curves.
inline BRep split_along_contact(
    const BRep& solid,
    const std::function<Vector(const Point&)>& velocity,
    std::vector<int>& leading,
    std::vector<int>& contact_edges,
    double tolerance = 1e-7,
    bool split_closed_loops = false
) {
    check_ok(solid.is_solid(), "A sweep of a solid needs a solid");
    const int nf = solid.face_count();
    const int ne = solid.edge_count();
    BRep src = solid;
    unshare_face_surfaces(src);
    std::vector<std::unique_ptr<FaceContour>> cuts(nf);
    std::vector<bool> whole(nf, false);
    const double size = trace_mixed_lead_faces(
        src,
        velocity,
        cuts,
        whole
    );
    BRep b = init_split_target_brep(src);
    std::vector<std::vector<EdgeSplit>> splits(ne);
    collect_edge_splits(
        src,
        size,
        tolerance,
        cuts,
        b,
        splits
    );
    std::vector<std::vector<int>> pieces(ne);
    std::vector<std::vector<double>> bounds(ne);
    build_split_edges(
        src,
        splits,
        b,
        pieces,
        bounds
    );
    std::vector<std::vector<BRepRef>> made_faces(nf);
    std::vector<std::pair<int, int>> used;
    rebuild_all_split_faces(
        src,
        size,
        tolerance,
        split_closed_loops,
        whole,
        cuts,
        pieces,
        bounds,
        b,
        made_faces,
        used,
        leading,
        contact_edges
    );
    finalize_split_brep(
        src,
        made_faces,
        used,
        b
    );
    return b;
}

// ═══════════════════════════════════════════════════════════════════════════
// Envelope fold checking and outward sheet sewing
// ═══════════════════════════════════════════════════════════════════════════

/// Rejects contact edges along which the swept envelope folds back on itself.
inline void check_no_folds(
    const BRep& piece,
    const std::vector<int>& leading,
    const std::vector<int>& contact_edges,
    const std::function<Vector(const Point&)>& velocity
) {
    std::vector<int> lead_uses(piece.edge_count(), 0);
    std::vector<int> lead_face(piece.edge_count(), -1);
    for (int f : leading) {
        for (const BRepRef& wr : piece.m_faces[f].wires) {
            for (const BRepRef& er : piece.m_wires[wr.index].edges) {
                if (!piece.m_edges[er.index].degenerated) {
                    ++lead_uses[er.index];
                    lead_face[er.index] = f;
                }
            }
        }
    }
    for (int e : contact_edges) {
        if (lead_uses[e] != 1)
            continue;
        const int f = lead_face[e];
        const Surface& s = piece.m_surfaces[piece.m_faces[f].surface_index];
        const Curve c = piece.edge_curve(e);
        const std::pair<double, double> cdom = c.domain();
        double lo_sig = 0.0;
        double hi_sig = 0.0;
        for (int k = 1; k < 256; ++k) {
            const double t = cdom.first + (cdom.second - cdom.first) * k / 256.0;
            const Point p = c.point_at(t);
            const Vector tan = c.tangent_at(t);
            const Vector vel = velocity(p);
            const double scale = tan.magnitude() * vel.magnitude();
            if (scale <= 1e-12)
                continue;
            const std::pair<double, double> uv = s.closest_parameters(p);
            const Vector ns = s.normal_at(uv.first, uv.second);
            if (ns.magnitude() <= 0.5)
                continue;
            const double sig = vel.cross(tan).dot(ns.normalized()) / scale;
            lo_sig = std::min(lo_sig, sig);
            hi_sig = std::max(hi_sig, sig);
        }
        check_ok(!(lo_sig < -1e-4 && hi_sig > 1e-4), "A solid sweep whose envelope folds");
    }
}

/// Sews face subsets into a closed outward-oriented solid starting from a forward face.
inline BRep sew_sheets_outward(
    std::vector<std::pair<const BRep*, std::vector<int>>> items,
    double sew_tol
) {
    int best_part = -1;
    int best_pos = -1;
    for (size_t i = 0; i < items.size() && best_part < 0; ++i) {
        for (size_t j = 0; j < items[i].second.size(); ++j) {
            if (items[i].first->face_orientation(items[i].second[j]) == CF) {
                best_part = static_cast<int>(i);
                best_pos = static_cast<int>(j);
                break;
            }
        }
    }
    if (best_part >= 0) {
        if (best_pos > 0)
            std::swap(items[best_part].second[0], items[best_part].second[best_pos]);
        if (best_part > 0)
            std::swap(items[0], items[best_part]);
    }
    std::vector<BRep> sheets;
    sheets.reserve(items.size());
    for (const std::pair<const BRep*, std::vector<int>>& item : items) {
        if (!item.second.empty())
            sheets.push_back(brep_sew::faces(*item.first, item.second));
    }
    return brep_sew::solid(sheets, sew_tol);
}

// ═══════════════════════════════════════════════════════════════════════════
// Convex-horizon fast sewing and Boolean fallback assembly
// ═══════════════════════════════════════════════════════════════════════════

/// Tests whether single-use horizon edge `e` sweeps outward without entering `piece_mesh`.
inline bool is_horizon_edge_convex(
    const BRep& piece,
    const Mesh& piece_mesh,
    double pm_size,
    int e,
    int f,
    BRepOrientation lead_ori_e,
    bool is_contact_e,
    const std::function<Vector(const Point&)>& velocity
) {
    const Curve c = piece.edge_curve(e);
    const std::pair<double, double> cdom = c.domain();
    if (!is_contact_e) {
        for (double frac : {0.2, 0.5, 0.8}) {
            const Point p = c.point_at(cdom.first + (cdom.second - cdom.first) * frac);
            const Vector vel = velocity(p);
            if (vel.magnitude() > 1e-12
                && bop::winding(piece_mesh, p + vel.normalized() * (1e-3 * pm_size)) > 0.5)
                return false;
        }
        return true;
    }
    const Surface& s = piece.m_surfaces[piece.m_faces[f].surface_index];
    double f_sign = -1.0;
    if (piece.face_orientation(f) == CF)
        f_sign = 1.0;
    double e_sign = -1.0;
    if (lead_ori_e == CF)
        e_sign = 1.0;
    for (int k = 1; k < 64; ++k) {
        const double t = cdom.first + (cdom.second - cdom.first) * k / 64.0;
        const Point p = c.point_at(t);
        const Vector tan = c.tangent_at(t) * e_sign;
        const Vector vel = velocity(p);
        const double sc = tan.magnitude() * vel.magnitude();
        if (sc <= 1e-12)
            continue;
        const std::pair<double, double> uv = s.closest_parameters(p);
        const Vector ns = s.normal_at(uv.first, uv.second) * f_sign;
        if (ns.magnitude() <= 0.5 || ns.normalized().cross(tan).dot(vel) <= 1e-4 * sc)
            return false;
    }
    return true;
}

/// Checks whether the boundary of `leading` forms convex horizon edges on `piece`.
inline bool check_convex_horizon_edges(
    const BRep& piece,
    const Mesh& piece_mesh,
    double pm_size,
    const std::vector<int>& leading,
    const std::vector<bool>& is_contact,
    const std::function<Vector(const Point&)>& velocity,
    std::vector<int>& horizon
) {
    std::vector<int> lead_uses(piece.edge_count(), 0);
    std::vector<int> lead_face(piece.edge_count(), -1);
    std::vector<BRepOrientation> lead_ori(piece.edge_count(), CF);
    for (int f : leading) {
        for (const BRepRef& wr : piece.m_faces[f].wires) {
            for (const BRepRef& er : piece.m_wires[wr.index].edges) {
                if (!piece.m_edges[er.index].degenerated) {
                    ++lead_uses[er.index];
                    lead_face[er.index] = f;
                    lead_ori[er.index] = brep_compose(
                        piece.face_orientation(f),
                        brep_compose(wr.orientation, er.orientation)
                    );
                }
            }
        }
    }
    for (int e = 0; e < piece.edge_count(); ++e) {
        if (lead_uses[e] > 2)
            return false;
        if (lead_uses[e] == 1) {
            horizon.push_back(e);
            if (!is_horizon_edge_convex(
                    piece,
                    piece_mesh,
                    pm_size,
                    e,
                    lead_face[e],
                    lead_ori[e],
                    is_contact[e],
                    velocity))
                return false;
        }
    }
    return true;
}

/// Tests whether `horizon` forms a single connected 2-regular edge cycle on `piece`.
inline bool is_single_horizon_loop(const BRep& piece, const std::vector<int>& horizon) {
    if (horizon.empty())
        return false;
    std::vector<int> vdeg(piece.vertex_count(), 0);
    std::vector<std::vector<int>> v_adj(piece.vertex_count());
    for (int e : horizon) {
        if (piece.m_edges[e].start_vertex != piece.m_edges[e].end_vertex) {
            const int va = piece.m_edges[e].start_vertex;
            const int vc = piece.m_edges[e].end_vertex;
            ++vdeg[va];
            ++vdeg[vc];
            v_adj[va].push_back(e);
            v_adj[vc].push_back(e);
        }
    }
    for (int d : vdeg) {
        if (d != 0 && d != 2)
            return false;
    }
    if (horizon.size() <= 1)
        return true;
    std::vector<bool> seen(piece.edge_count(), false);
    std::vector<int> q{horizon[0]};
    seen[horizon[0]] = true;
    for (size_t i = 0; i < q.size(); ++i) {
        for (int v : {piece.m_edges[q[i]].start_vertex, piece.m_edges[q[i]].end_vertex}) {
            for (int nb : v_adj[v]) {
                if (!seen[nb]) {
                    seen[nb] = true;
                    q.push_back(nb);
                }
            }
        }
    }
    return q.size() == horizon.size();
}

/// Tests whether point `c` penetrates deeper than `skin` inside `piece_mesh`.
inline bool swept_point_enters_piece(
    const Mesh& piece_mesh,
    const Point& pm_lo,
    const Point& pm_hi,
    double skin,
    const Point& c
) {
    if (c[0] <= pm_lo[0] + skin
        || c[0] >= pm_hi[0] - skin
        || c[1] <= pm_lo[1] + skin
        || c[1] >= pm_hi[1] - skin
        || c[2] <= pm_lo[2] + skin
        || c[2] >= pm_hi[2] - skin)
        return false;
    const double dist = std::get<2>(Closest::mesh_point(piece_mesh, c));
    return dist > skin && bop::winding(piece_mesh, c) > 0.5;
}

/// Verifies that all kept swept faces in `sw_span` stay clear of `piece_mesh`'s interior.
inline bool swept_span_clears_piece(
    const BRep& sw_span,
    int n_lead,
    const std::vector<int>& kept_faces,
    const Mesh& piece_mesh,
    const Point& pm_lo,
    const Point& pm_hi,
    double skin
) {
    bool need_meshes = false;
    for (int f : kept_faces) {
        const Surface& sf = sw_span.m_surfaces[sw_span.m_faces[f].surface_index];
        const bool single_nurbs = f >= 2 * n_lead
            && sf.kind() == Surface::Kind::Nurbs
            && sw_span.m_faces[f].wires.size() == 1;
        if (single_nurbs) {
            const std::pair<double, double> udom = sf.domain(0);
            const std::pair<double, double> vdom = sf.domain(1);
            for (int iu = 0; iu < 8; ++iu) {
                for (int iv = 0; iv < 8; ++iv) {
                    const Point pt = sf.point_at(
                        udom.first + (udom.second - udom.first) * (iu + 0.5) / 8.0,
                        vdom.first + (vdom.second - vdom.first) * (iv + 0.5) / 8.0
                    );
                    if (swept_point_enters_piece(
                        piece_mesh,
                        pm_lo,
                        pm_hi,
                        skin,
                        pt
                    ))
                        return false;
                }
            }
        } else {
            need_meshes = true;
        }
    }
    if (!need_meshes)
        return true;
    const std::vector<Mesh> sw_meshes = sw_span.face_meshes();
    for (int f : kept_faces) {
        const Surface& sf = sw_span.m_surfaces[sw_span.m_faces[f].surface_index];
        if (f >= 2 * n_lead && sf.kind() == Surface::Kind::Nurbs
            && sw_span.m_faces[f].wires.size() == 1)
            continue;
        const std::pair<std::vector<Point>, std::vector<std::vector<size_t>>> vf =
            sw_meshes[f].to_vertices_and_faces();
        const size_t step = std::max<size_t>(1, vf.second.size() / 64);
        for (size_t ti = 0; ti < vf.second.size(); ti += step) {
            const std::vector<size_t>& tr = vf.second[ti];
            if (tr.size() >= 3) {
                const Point c = vf.first[tr[0]]
                    + ((vf.first[tr[1]] - vf.first[tr[0]]) + (vf.first[tr[2]] - vf.first[tr[0]]))
                        * (1.0 / 3.0);
                if (swept_point_enters_piece(
                    piece_mesh,
                    pm_lo,
                    pm_hi,
                    skin,
                    c
                ))
                    return false;
            }
        }
    }
    return true;
}

/// Sweeps the leading sheet across a single convex horizon loop and sews the outer shell.
inline bool sew_cleared_horizon_spans(
    const BRep& piece,
    const std::vector<int>& leading,
    const std::vector<bool>& is_lead,
    const std::vector<int>& horizon,
    const Mesh& piece_mesh,
    const Point& pm_lo,
    const Point& pm_hi,
    double skin,
    const std::function<std::vector<BRep>(const BRep&)>& sweep,
    double tolerance,
    BRep& sewn_out
) {
    const std::vector<BRep> sw = sweep(brep_sew::faces(piece, leading));
    const int n_lead = static_cast<int>(leading.size());
    bool valid_spans = !sw.empty();
    for (const BRep& body : sw)
        valid_spans = valid_spans && body.face_count() > 2 * n_lead;
    if (!valid_spans)
        return false;
    std::vector<int> trailing;
    for (int f = 0; f < piece.face_count(); ++f) {
        if (!is_lead[f])
            trailing.push_back(f);
    }
    std::vector<std::vector<int>> kept(sw.size());
    for (size_t k = 0; k < sw.size(); ++k) {
        const bool last_span = (k + 1 == sw.size());
        for (int f = 0; f < sw[k].face_count(); ++f) {
            if (f >= 2 * n_lead || (last_span && (f % 2 == 1)))
                kept[k].push_back(f);
        }
        if (!swept_span_clears_piece(
            sw[k],
            n_lead,
            kept[k],
            piece_mesh,
            pm_lo,
            pm_hi,
            skin
        ))
            return false;
    }
    double sew_tol = tolerance;
    for (int e : horizon)
        sew_tol = std::max(sew_tol, piece.m_edges[e].tolerance);
    std::vector<std::pair<const BRep*, std::vector<int>>> items{{&piece, std::move(trailing)}};
    for (size_t k = 0; k < sw.size(); ++k)
        items.push_back({&sw[k], std::move(kept[k])});
    sewn_out = sew_sheets_outward(std::move(items), sew_tol);
    return true;
}

/// Attempts direct outward shell sewing when the leading horizon is a single convex loop.
inline bool try_sew_convex_horizon(
    const BRep& piece,
    const std::vector<int>& leading,
    const std::vector<int>& contact_edges,
    const std::function<Vector(const Point&)>& velocity,
    const std::function<std::vector<BRep>(const BRep&)>& sweep,
    double tolerance,
    bool& convex_horizon,
    BRep& sewn_out
) {
    convex_horizon = true;
    if (leading.empty() || static_cast<int>(leading.size()) >= piece.face_count())
        return false;
    const Mesh piece_mesh = piece.mesh();
    const std::vector<Point> pm_pts = piece_mesh.to_vertices_and_faces().first;
    Point pm_lo(1e300, 1e300, 1e300);
    Point pm_hi(-1e300, -1e300, -1e300);
    for (const Point& qp : pm_pts) {
        for (int d = 0; d < 3; ++d) {
            pm_lo[d] = std::min(pm_lo[d], qp[d]);
            pm_hi[d] = std::max(pm_hi[d], qp[d]);
        }
    }
    const double pm_size = pm_lo.distance(pm_hi);
    const double skin = 5e-3 * pm_size;
    std::vector<bool> is_lead(piece.face_count(), false);
    std::vector<bool> is_contact(piece.edge_count(), false);
    for (int f : leading)
        is_lead[f] = true;
    for (int e : contact_edges)
        is_contact[e] = true;
    std::vector<int> horizon;
    convex_horizon = check_convex_horizon_edges(
        piece,
        piece_mesh,
        pm_size,
        leading,
        is_contact,
        velocity,
        horizon
    );
    if (!convex_horizon || !is_single_horizon_loop(piece, horizon))
        return false;
    try {
        return sew_cleared_horizon_spans(
            piece,
            leading,
            is_lead,
            horizon,
            piece_mesh,
            pm_lo,
            pm_hi,
            skin,
            sweep,
            tolerance,
            sewn_out
        );
    } catch (const std::exception&) {
        return false;
    }
}

/// Unites `swept` into `target` via Boolean union and rejects screw sink-in failures.
inline void unite_swept_body(BRep& target, const BRep& swept, double fuzzy) {
    check_ok(
        swept.name != "screw",
        "What a concave contact of the solid sweeps under a screw sinks into the solid"
    );
    bop::Report report;
    target = bop::apply(
        target,
        swept,
        bop::Operation::Union,
        fuzzy,
        &report
    );
    check_ok(
        report.failure.empty(),
        "What a face sweeps could not be united with the solid: " + report.failure
    );
}

/// Collects one edge-connected component of leading faces and tests 2-regular boundary degree.
inline bool collect_leading_component(
    const BRep& piece,
    int start,
    const std::vector<std::vector<int>>& by_edge,
    std::vector<bool>& taken,
    std::vector<int>& comp
) {
    comp = {start};
    taken[start] = true;
    for (size_t q = 0; q < comp.size(); ++q) {
        for (const BRepRef& wr : piece.m_faces[comp[q]].wires) {
            for (const BRepRef& er : piece.m_wires[wr.index].edges) {
                if (!piece.m_edges[er.index].degenerated) {
                    for (int nb : by_edge[er.index]) {
                        if (!taken[nb]) {
                            taken[nb] = true;
                            comp.push_back(nb);
                        }
                    }
                }
            }
        }
    }
    std::vector<int> uses(piece.edge_count(), 0);
    std::vector<int> degree(piece.vertex_count(), 0);
    for (int f : comp) {
        for (const BRepRef& wr : piece.m_faces[f].wires) {
            for (const BRepRef& er : piece.m_wires[wr.index].edges) {
                if (!piece.m_edges[er.index].degenerated)
                    ++uses[er.index];
            }
        }
    }
    for (int e = 0; e < piece.edge_count(); ++e) {
        if (uses[e] == 1 && piece.m_edges[e].start_vertex != piece.m_edges[e].end_vertex) {
            ++degree[piece.m_edges[e].start_vertex];
            ++degree[piece.m_edges[e].end_vertex];
        }
    }
    for (int d : degree) {
        if (d != 0 && d != 2)
            return false;
    }
    return true;
}

/// Sweeps leading sheets over a whole turn and unites them without including `piece` directly.
inline BRep run_whole_turn_assemble(
    const BRep& piece,
    const std::vector<int>& leading,
    const std::vector<std::vector<int>>& by_edge,
    const std::function<BRep(const BRep&)>& whole_turn_sweep,
    double fuzzy,
    bool per_face
) {
    BRep result;
    bool has = false;
    if (per_face) {
        for (int f : leading) {
            BRep sw = whole_turn_sweep(brep_sew::faces(piece, {f}));
            if (!has) {
                result = std::move(sw);
                has = true;
            } else {
                unite_swept_body(result, sw, fuzzy);
            }
        }
    } else {
        std::vector<bool> taken(piece.face_count(), false);
        for (int start : leading) {
            if (taken[start])
                continue;
            std::vector<int> comp;
            if (collect_leading_component(
                piece,
                start,
                by_edge,
                taken,
                comp
            )) {
                try {
                    BRep sw = whole_turn_sweep(brep_sew::faces(piece, comp));
                    if (!has) {
                        result = std::move(sw);
                        has = true;
                    } else {
                        unite_swept_body(result, sw, fuzzy);
                    }
                    continue;
                } catch (const std::exception&) {
                }
            }
            for (int f : comp) {
                BRep sw = whole_turn_sweep(brep_sew::faces(piece, {f}));
                if (!has) {
                    result = std::move(sw);
                    has = true;
                } else {
                    unite_swept_body(result, sw, fuzzy);
                }
            }
        }
    }
    check_ok(has, "No leading face was swept");
    brep_make::checked(result, "The swept solid");
    return result;
}

/// Sweeps leading sheets and unites each swept volume with the contact-split `piece`.
inline BRep run_contact_bop_assemble(
    const BRep& piece,
    const std::vector<int>& leading,
    const std::vector<std::vector<int>>& by_edge,
    const std::function<std::vector<BRep>(const BRep&)>& sweep,
    double fuzzy,
    bool per_face
) {
    BRep result = piece;
    if (per_face) {
        for (int f : leading) {
            for (const BRep& swept : sweep(brep_sew::faces(piece, {f})))
                unite_swept_body(result, swept, fuzzy);
        }
    } else {
        std::vector<bool> taken(piece.face_count(), false);
        for (int start : leading) {
            if (taken[start])
                continue;
            std::vector<int> comp;
            if (collect_leading_component(
                piece,
                start,
                by_edge,
                taken,
                comp
            )) {
                for (const BRep& swept : sweep(brep_sew::faces(piece, comp)))
                    unite_swept_body(result, swept, fuzzy);
            } else {
                for (int f : comp) {
                    for (const BRep& swept : sweep(brep_sew::faces(piece, {f})))
                        unite_swept_body(result, swept, fuzzy);
                }
            }
        }
    }
    brep_make::checked(result, "The swept solid");
    return result;
}

/// Runs the Boolean fallback assembly for `through_contact` after fast sewing declines.
inline BRep assemble_contact_fallback(
    const BRep& piece,
    const std::vector<int>& leading,
    const std::function<std::vector<BRep>(const BRep&)>& sweep,
    const std::function<BRep(const BRep&)>& whole_turn_sweep,
    double fuzzy,
    bool convex_horizon
) {
    std::vector<std::vector<int>> by_edge(piece.edge_count());
    for (int f : leading) {
        for (const BRepRef& wr : piece.m_faces[f].wires) {
            for (const BRepRef& er : piece.m_wires[wr.index].edges) {
                if (!piece.m_edges[er.index].degenerated)
                    by_edge[er.index].push_back(f);
            }
        }
    }
    if (whole_turn_sweep && !leading.empty()) {
        for (bool per_face : {false, true}) {
            try {
                return run_whole_turn_assemble(
                    piece,
                    leading,
                    by_edge,
                    whole_turn_sweep,
                    fuzzy,
                    per_face
                );
            } catch (const std::exception&) {
            }
        }
    }
    if (!convex_horizon)
        return run_contact_bop_assemble(
            piece,
            leading,
            by_edge,
            sweep,
            fuzzy,
            true
        );
    try {
        return run_contact_bop_assemble(
            piece,
            leading,
            by_edge,
            sweep,
            fuzzy,
            false
        );
    } catch (const std::runtime_error&) {
        return run_contact_bop_assemble(
            piece,
            leading,
            by_edge,
            sweep,
            fuzzy,
            true
        );
    }
}

/// Splits `solid` along its motion contact and sews or unites the swept leading sheets.
inline BRep through_contact(
    const BRep& solid,
    const std::function<Vector(const Point&)>& velocity,
    const std::function<std::vector<BRep>(const BRep&)>& sweep,
    double fuzzy = 0.0,
    double tolerance = 1e-7,
    bool sewn_only = false,
    bool for_screw = false,
    const std::function<BRep(const BRep&)>& whole_turn_sweep = nullptr,
    bool split_closed_loops = false
) {
    std::vector<int> leading;
    std::vector<int> contact_edges;
    const BRep piece = split_along_contact(
        solid,
        velocity,
        leading,
        contact_edges,
        tolerance,
        split_closed_loops
    );
    check_no_folds(
        piece,
        leading,
        contact_edges,
        velocity
    );

    bool convex_horizon = true;
    BRep sewn_fast;
    if (try_sew_convex_horizon(
            piece,
            leading,
            contact_edges,
            velocity,
            sweep,
            tolerance,
            convex_horizon,
            sewn_fast))
        return sewn_fast;
    if (for_screw)
        throw std::runtime_error(
            "What a concave contact of the solid sweeps under a screw sinks into the solid"
        );
    if (sewn_only)
        throw std::runtime_error("sewn shell declined");
    return assemble_contact_fallback(
        piece,
        leading,
        sweep,
        whole_turn_sweep,
        fuzzy,
        convex_horizon
    );
}

}
