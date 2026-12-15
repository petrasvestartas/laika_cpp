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
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace laika_cpp::brep_sweep::contour_detail {

constexpr BRepOrientation CF = BRepOrientation::Forward, CR = BRepOrientation::Reversed;
constexpr double CTURN = 6.28318530717958647692;
constexpr double CHALF = 3.14159265358979323846;
using Q = std::array<double, 2>;

inline void check_ok(bool ok, const char* why) {
    if (!ok)
        throw std::runtime_error(why);
}

inline double qgap(const Q& a, const Q& b) { return std::hypot(a[0] - b[0], a[1] - b[1]); }

inline double qarea(const std::vector<Q>& loop) {
    double sum = 0.0;
    for (size_t i = 0; i < loop.size(); ++i) {
        const Q &p = loop[i], &q = loop[(i + 1) % loop.size()];
        sum += 0.5 * (p[0] * q[1] - q[0] * p[1]);
    }
    return sum;
}

inline bool qwithin(const std::vector<Q>& loop, const Q& p) {
    bool in = false;
    for (size_t i = 0, j = loop.size() - 1; i < loop.size(); j = i++)
        if ((loop[i][1] > p[1]) != (loop[j][1] > p[1])
            && p[0] < loop[i][0] + (loop[j][0] - loop[i][0]) * (p[1] - loop[i][1]) / (loop[j][1] - loop[i][1]))
            in = !in;
    return in;
}

inline double to_seg(const Q& p, const Q& a, const Q& b) {
    const double dx = b[0] - a[0], dy = b[1] - a[1], len = dx * dx + dy * dy;
    const double t = len > 0.0 ? std::clamp(((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / len, 0.0, 1.0) : 0.0;
    return qgap(p, {a[0] + dx * t, a[1] + dy * t});
}

struct EdgeUse2d {
    int edge = -1;
    bool forward = true;
    const Curve2d* pc = nullptr;
    double p0 = 0.0, p1 = 0.0;
};

struct BoundaryRoot {
    int use = -1; // -1 for an interior 4-way saddle crossing
    double s = 0.0;
    Q q{};
    int vertex = -1;
    bool taken = false;
};

struct ContactBranch {
    std::vector<Q> q;
    int from = -1, to = -1, edge = -1;
    std::function<Q(double)> exact_q;
    double s0 = 0.0, s1 = 0.0;
};

struct FaceContour {
    const BRep& b;
    const Surface& s;
    const std::function<Vector(const Point&)>& velocity;
    double out = 1.0, vref = 1.0, size = 1.0;
    Q lo{1e300, 1e300}, scale{1.0, 1.0};
    std::vector<std::vector<EdgeUse2d>> wires;
    std::vector<EdgeUse2d> uses;
    std::vector<std::vector<Q>> outline;
    std::vector<BoundaryRoot> roots;
    std::vector<ContactBranch> branches;

    FaceContour(const BRep& brep, int f, const std::function<Vector(const Point&)>& v, double reference, double extent)
        : b(brep), s(brep.m_surfaces[brep.m_faces[f].surface_index]), velocity(v),
          out(brep.face_orientation(f) == CF ? 1.0 : -1.0), vref(reference), size(extent) {
        const BRepFace& fc = b.m_faces[f];
        for (const BRepRef& wr : fc.wires) {
            wires.emplace_back();
            for (const BRepRef& r : b.wire_edges(wr)) {
                const BRepEdge& e = b.m_edges[r.index];
                const auto cs = std::find_if(e.pcurves.begin(), e.pcurves.end(),
                                             [&](const BRepCurveOnSurface& c) { return c.surface_index == fc.surface_index; });
                check_ok(cs != e.pcurves.end(), "An edge of the solid has no pcurve on its face");
                const bool second = r.orientation == CR && cs->curve_2d_index_2 >= 0;
                const auto [p0, p1] = b.pcurve_range(*cs, second);
                wires.back().push_back({r.index, r.orientation == CF,
                                        &b.m_curves_2d[second ? cs->curve_2d_index_2 : cs->curve_2d_index], p0, p1});
            }
        }
        Q hi{-1e300, -1e300};
        for (const auto& wire : wires)
            for (const EdgeUse2d& use : wire)
                for (int k = 0; k <= 32; ++k) {
                    const Point uv_pt = use.pc->point_at(use.p0 + (use.p1 - use.p0) * k / 32.0);
                    for (int d = 0; d < 2; ++d)
                        lo[d] = std::min(lo[d], uv_pt[d]), hi[d] = std::max(hi[d], uv_pt[d]);
                }
        for (int d = 0; d < 2; ++d)
            scale[d] = hi[d] - lo[d] > 1e-12 ? hi[d] - lo[d] : 1.0;
        for (const auto& wire : wires) {
            outline.emplace_back();
            for (const EdgeUse2d& use : wire) {
                uses.push_back(use);
                for (int k = 0; k < 64; ++k)
                    outline.back().push_back(at(use, use.forward ? k / 64.0 : 1.0 - k / 64.0));
            }
            for (size_t i = 0; i < wire.size(); ++i)
                check_ok(qgap(at(wire[i], wire[i].forward ? 1.0 : 0.0),
                              at(wire[(i + 1) % wire.size()], wire[(i + 1) % wire.size()].forward ? 0.0 : 1.0)) < 1e-5,
                         "A wire of a face that leads in part does not close in the surface's parameters");
        }
        check_ok(!outline.empty() && qarea(outline[0]) > 0.0, "The outline of a face that leads in part runs the wrong way round");
    }

    Q to_q(double u, double v) const { return {(u - lo[0]) / scale[0], (v - lo[1]) / scale[1]}; }
    Q at(const EdgeUse2d& use, double part) const {
        const Point uv_pt = use.pc->point_at(use.p0 + (use.p1 - use.p0) * part);
        return to_q(uv_pt[0], uv_pt[1]);
    }
    Point point(const Q& q) const { return s.point_at(lo[0] + q[0] * scale[0], lo[1] + q[1] * scale[1]); }
    Point uv(const Q& q) const { return Point(lo[0] + q[0] * scale[0], lo[1] + q[1] * scale[1], 0.0); }
    bool inside(const Q& q) const {
        bool in = false;
        for (const auto& loop : outline)
            in = in != qwithin(loop, q);
        return in;
    }
    double g_uv(double u, double v) const {
        Vector n = s.normal_at(u, v);
        if (!(n.magnitude() > 0.5))
            n = s.normal_at(u, v + (v < lo[1] + 0.5 * scale[1] ? 1e-7 : -1e-7) * scale[1]);
        return out * n.dot(velocity(s.point_at(u, v))) / vref;
    }
    double g(const Q& q) const { return g_uv(lo[0] + q[0] * scale[0], lo[1] + q[1] * scale[1]); }

    Q gradient(const Q& q) const {
        constexpr double d = 1e-6;
        Q grad{};
        for (int i = 0; i < 2; ++i) {
            Q a = q, c = q;
            if (q[i] < d || q[i] > 1.0 - d) {
                const double side = q[i] < 0.5 ? d : -d;
                a[i] += side, c[i] += 2.0 * side;
                grad[i] = (-3.0 * g(q) + 4.0 * g(a) - g(c)) / (2.0 * side);
            } else {
                a[i] -= d, c[i] += d;
                grad[i] = (g(c) - g(a)) / (2.0 * d);
            }
        }
        return grad;
    }
    bool settle(Q& q) const {
        for (int i = 0; i < 30; ++i) {
            const double val = g(q);
            if (std::abs(val) < 1e-14)
                return true;
            const Q grad = gradient(q);
            const double norm = grad[0] * grad[0] + grad[1] * grad[1];
            if (!(norm > 1e-20))
                return false;
            q[0] -= val * grad[0] / norm, q[1] -= val * grad[1] / norm;
        }
        return std::abs(g(q)) < 1e-11;
    }
    bool along(const Q& q, Q& tau) const {
        const Q grad = gradient(q);
        const double norm = std::hypot(grad[0], grad[1]);
        if (!(norm > 1e-9))
            return false;
        tau = {grad[1] / norm, -grad[0] / norm};
        return true;
    }
    Vector speed(const Q& q, const Q& tau) const {
        constexpr double d = 1e-6;
        return (point({q[0] + d * tau[0], q[1] + d * tau[1]}) - point({q[0] - d * tau[0], q[1] - d * tau[1]})) * (0.5 / d);
    }

    int add_root(int use, double part, const Q& q, int vertex) {
        for (size_t i = 0; i < roots.size(); ++i)
            if (qgap(roots[i].q, q) < 1e-7)
                return static_cast<int>(i);
        roots.push_back({use, part, q, vertex, false});
        return static_cast<int>(roots.size()) - 1;
    }

    void find_roots() {
        constexpr int K = 96;
        constexpr double zero = 1e-9;
        for (int i = 0; i < static_cast<int>(uses.size()); ++i) {
            const EdgeUse2d& use = uses[i];
            const BRepEdge& e = b.m_edges[use.edge];
            if (e.degenerated)
                continue;
            const auto value = [&](double part) { return g(at(use, part)); };
            const auto point_on = [&](double part) { return point(at(use, part)); };
            const double snap = std::max(10.0 * e.tolerance, 1e-7 * size);
            bool all_zero = true;
            for (int k = 0; k <= K && all_zero; ++k)
                all_zero = std::abs(value(double(k) / K)) <= zero;
            if (all_zero)
                continue;
            for (int end = 0; end < 2; ++end)
                if (std::abs(value(end)) < zero)
                    add_root(i, end, at(use, end), end ? e.end_vertex : e.start_vertex);
            int last = -1;
            double last_val = 0.0;
            for (int k = 0; k <= K; ++k) {
                const double fv = value(double(k) / K);
                if (std::abs(fv) < zero && (k == 0 || k == K))
                    continue;
                if (std::abs(fv) < zero) {
                    if (k > 0 && k < K) {
                        const double before = value(double(k - 1) / K), after = value(double(k + 1) / K);
                        if (std::abs(before) >= zero && std::abs(after) >= zero && (before > 0.0) != (after > 0.0))
                            add_root(i, double(k) / K, at(use, double(k) / K), -1);
                    }
                    continue;
                }
                if (last >= 0 && (fv > 0.0) != (last_val > 0.0)) {
                    double a = double(last) / K, c = double(k) / K, fa = last_val;
                    for (int it = 0; it < 80 && c - a > 1e-15; ++it) {
                        const double m = 0.5 * (a + c), fm = value(m);
                        if ((fm > 0.0) == (fa > 0.0) && fm != 0.0)
                            a = m, fa = fm;
                        else
                            c = m;
                    }
                    const double part = 0.5 * (a + c);
                    if (point_on(part).distance(point_on(0.0)) < snap)
                        add_root(i, 0.0, at(use, 0.0), e.start_vertex);
                    else if (point_on(part).distance(point_on(1.0)) < snap)
                        add_root(i, 1.0, at(use, 1.0), e.end_vertex);
                    else
                        add_root(i, part, at(use, part), -1);
                }
                last = k, last_val = fv;
            }
        }
    }

    int snap_boundary_root(const Q& q) {
        int best = -1;
        double best_d = 1e300;
        const Point p = point(q);
        for (int r = 0; r < static_cast<int>(roots.size()); ++r) {
            if (roots[r].use < 0)
                continue;
            const double d = qgap(roots[r].q, q);
            if (d < 0.05 && point(roots[r].q).distance(p) <= 1e-4 * size && d < best_d)
                best = r, best_d = d;
        }
        if (best >= 0) {
            roots[best].taken = true;
            return best;
        }
        int best_use = -1;
        double best_part = 0.0, best_ud = 1e300;
        for (int i = 0; i < static_cast<int>(uses.size()); ++i) {
            for (int k = 0; k <= 128; ++k) {
                const double part = k / 128.0;
                const double d = qgap(at(uses[i], part), q);
                if (d < best_ud)
                    best_ud = d, best_use = i, best_part = part;
            }
        }
        check_ok(best_use >= 0, "A characteristic curve ends away from the face boundary");
        double a = std::max(0.0, best_part - 1.0 / 64.0), c = std::min(1.0, best_part + 1.0 / 64.0);
        for (int it = 0; it < 60; ++it) {
            const double x = a + 0.382 * (c - a), y = a + 0.618 * (c - a);
            if (qgap(at(uses[best_use], x), q) < qgap(at(uses[best_use], y), q))
                c = y;
            else
                a = x;
        }
        const double part = 0.5 * (a + c);
        const BRepEdge& e = b.m_edges[uses[best_use].edge];
        const double snap = std::max(10.0 * e.tolerance, 1e-7 * size);
        int vtx = e.degenerated ? e.start_vertex : -1;
        double rpart = part;
        if (!e.degenerated && point(at(uses[best_use], part)).distance(point(at(uses[best_use], 0.0))) < snap)
            rpart = 0.0, vtx = e.start_vertex;
        else if (!e.degenerated && point(at(uses[best_use], part)).distance(point(at(uses[best_use], 1.0))) < snap)
            rpart = 1.0, vtx = e.end_vertex;
        const int idx = add_root(best_use, rpart, at(uses[best_use], rpart), vtx);
        roots[idx].taken = true;
        return idx;
    }

    bool eval_branch_uv(int kind, double param, double t, double& u_out, double& v_out) const {
        if (kind == 2) {
            u_out = param, v_out = t;
            return true;
        }
        if (kind == 3) {
            u_out = t;
            double a = lo[1] + 1e-6 * scale[1], c = lo[1] + (1.0 - 1e-6) * scale[1];
            double fa = g_uv(t, a), fc = g_uv(t, c);
            if ((fa > 0.0) == (fc > 0.0))
                return false;
            for (int it = 0; it < 6; ++it) {
                const double m = 0.5 * (a + c), fm = g_uv(t, m);
                if (fm == 0.0) {
                    v_out = m;
                    return true;
                }
                if ((fm > 0.0) == (fa > 0.0))
                    a = m, fa = fm;
                else
                    c = m, fc = fm;
            }
            int side = 0;
            for (int it = 0; it < 36 && std::abs(c - a) > 1e-15 * scale[1]; ++it) {
                double m = (fa * c - fc * a) / (fa - fc);
                const double pad = 0.05 * (c - a);
                if (!(m > a + pad && m < c - pad))
                    m = 0.5 * (a + c), side = 0;
                const double fm = g_uv(t, m);
                if (fm == 0.0) {
                    a = c = m;
                    break;
                }
                if ((fm > 0.0) == (fa > 0.0)) {
                    a = m, fa = fm;
                    if (side == -1)
                        fc *= 0.5;
                    side = -1;
                } else {
                    c = m, fc = fm;
                    if (side == 1)
                        fa *= 0.5;
                    side = 1;
                }
            }
            v_out = 0.5 * (a + c);
            return true;
        }
        u_out = t;
        const bool linear = s.kind() == Surface::Kind::Cylinder || s.kind() == Surface::Kind::Cone || s.kind() == Surface::Kind::Extrusion;
        double ca = 0.0, cb = 0.0;
        if (linear) {
            const double v0 = lo[1] + 0.25 * scale[1], v1 = lo[1] + 0.75 * scale[1];
            const double g0 = g_uv(t, v0), g1 = g_uv(t, v1);
            cb = (g1 - g0) / (v1 - v0);
            ca = g0 - v0 * cb;
            if (std::abs(cb) <= 1e-30)
                return false;
            v_out = -ca / cb;
            return std::isfinite(v_out);
        }
        ca = g_uv(t, 0.0), cb = g_uv(t, 0.5 * CHALF);
        if (ca == 0.0 && cb == 0.0)
            return false;
        double v = std::atan2(cb, ca) + param;
        const double v_per = s.period(1);
        if (v_per > 0.0)
            v -= std::floor((v - lo[1]) / v_per) * v_per;
        else {
            while (v > 0.5 * CHALF + 1e-12)
                v -= CHALF;
            while (v < -0.5 * CHALF - 1e-12)
                v += CHALF;
        }
        v_out = v;
        return std::isfinite(v_out);
    }

    bool trace_closed_form() {
        const bool linear = s.kind() == Surface::Kind::Cylinder || s.kind() == Surface::Kind::Cone || s.kind() == Surface::Kind::Extrusion;
        const bool harmonic = s.kind() == Surface::Kind::Sphere || s.kind() == Surface::Kind::Torus;
        const bool rev = s.kind() == Surface::Kind::Revolution;
        if (!linear && !harmonic && !rev)
            return false;
        const double eps = 1e-9;
        const double v_per = s.period(1);
        const auto in_window_v = [&](double v) {
            if (v_per > 0.0)
                return v - std::floor((v - lo[1]) / v_per) * v_per;
            while (v > 0.5 * CHALF + 1e-12)
                v -= CHALF;
            while (v < -0.5 * CHALF - 1e-12)
                v += CHALF;
            return v;
        };
        struct RawBranch {
            int kind = 0; // 0 = Ratio, 1 = Angle, 2 = AtU, 3 = MonotoneV
            double param = 0.0;
        };
        std::vector<RawBranch> raw;
        std::vector<double> whole_u;
        const auto coef = [&](double u) -> std::pair<double, double> {
            if (linear) {
                const double v0 = lo[1] + 0.25 * scale[1], v1 = lo[1] + 0.75 * scale[1];
                const double g0 = g_uv(u, v0), g1 = g_uv(u, v1);
                const double d = (g1 - g0) / (v1 - v0);
                return {g0 - v0 * d, d};
            }
            return {g_uv(u, 0.0), g_uv(u, 0.5 * CHALF)};
        };
        if (rev) {
            constexpr int NU = 72, NV = 16;
            const double v_a = lo[1] + 1e-6 * scale[1], v_c = lo[1] + (1.0 - 1e-6) * scale[1];
            const double sign0 = g_uv(lo[0], v_a);
            if (std::abs(sign0) <= 1e-7)
                return false;
            for (int ku = 0; ku <= NU; ++ku) {
                const double u = lo[0] + scale[0] * ku / NU;
                const double fa = g_uv(u, v_a), fc = g_uv(u, v_c);
                if (std::abs(fa) <= 1e-7 || std::abs(fc) <= 1e-7 || (fa > 0.0) != (sign0 > 0.0) || (fa > 0.0) == (fc > 0.0))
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
        } else {
            double b_max = 0.0;
            for (int k = 0; k <= 360; ++k)
                b_max = std::max(b_max, std::abs(coef(lo[0] + scale[0] * k / 360.0).second));

            const auto find_1d_roots = [&](const std::function<double(double)>& fn) {
                constexpr int N = 720;
                std::vector<double> out_u;
                const auto u_at = [&](int k) { return lo[0] + scale[0] * k / N; };
                double prev = fn(u_at(0));
                if (prev == 0.0)
                    out_u.push_back(u_at(0));
                for (int k = 1; k <= N; ++k) {
                    const double cur = fn(u_at(k));
                    if (cur == 0.0) {
                        out_u.push_back(u_at(k));
                    } else if (prev != 0.0 && (cur > 0.0) != (prev > 0.0)) {
                        double a = u_at(k - 1), c = u_at(k);
                        for (int it = 0; it < 80; ++it) {
                            const double m = 0.5 * (a + c);
                            if ((fn(m) > 0.0) == (prev > 0.0))
                                a = m;
                            else
                                c = m;
                        }
                        out_u.push_back(0.5 * (a + c));
                    }
                    prev = cur;
                }
                return out_u;
            };
            std::vector<double> cand_u = find_1d_roots([&](double u) { return coef(u).first; });
            if (b_max > eps) {
                std::vector<double> cand_b = find_1d_roots([&](double u) { return coef(u).second; });
                cand_u.insert(cand_u.end(), cand_b.begin(), cand_b.end());
            }
            std::sort(cand_u.begin(), cand_u.end());
            for (double u : cand_u) {
                const auto [ca, cb] = coef(u);
                if (std::abs(ca) <= 1e-7 && (b_max <= eps || std::abs(cb) <= 1e-7)
                    && u > lo[0] + 1e-6 * scale[0] && u < lo[0] + scale[0] * (1.0 - 1e-6)
                    && (whole_u.empty() || std::abs(u - whole_u.back()) > 1e-6 * scale[0]))
                    whole_u.push_back(u);
            }
            if (linear) {
                if (b_max * scale[1] > eps)
                    raw.push_back({0, 0.0});
            } else {
                if (v_per > 0.0) {
                    raw.push_back({1, 0.5 * CHALF});
                    raw.push_back({1, -0.5 * CHALF});
                } else if (b_max > eps) {
                    raw.push_back({1, 0.5 * CHALF});
                }
            }
            for (double u : whole_u)
                raw.push_back({2, u});
        }

        const auto eval_uv = [&](const RawBranch& rb, double t, double& u_out, double& v_out) -> bool {
            return eval_branch_uv(rb.kind, rb.param, t, u_out, v_out);
        };

        const auto on_boundary_poly = [&](const Q& q) {
            for (const auto& loop : outline)
                for (size_t i = 0; i < loop.size(); ++i)
                    if (to_seg(q, loop[i], loop[(i + 1) % loop.size()]) <= 1e-8)
                        return true;
            return false;
        };

        struct Run {
            RawBranch rb;
            double s0, s1;
        };
        std::vector<Run> runs;
        for (const RawBranch& rb : raw) {
            const double r0 = rb.kind == 2 ? lo[1] : lo[0];
            const double r1 = rb.kind == 2 ? lo[1] + scale[1] : lo[0] + scale[0];
            std::vector<double> stops;
            const int n_stops = rb.kind == 3 ? 180 : 720;
            for (int k = 0; k <= n_stops; ++k)
                stops.push_back(r0 + (r1 - r0) * k / n_stops);
            std::vector<double> marks;
            for (const BoundaryRoot& rt : roots) {
                const Point ruv = uv(rt.q);
                const double t = rb.kind == 2 ? ruv[1] : ruv[0];
                double eu = 0.0, ev = 0.0;
                if (t > r0 && t < r1 && eval_uv(rb, t, eu, ev) && s.point_at(eu, ev).distance(point(rt.q)) <= 1e-5 * size)
                    marks.push_back(t);
            }
            if (rb.kind != 2)
                for (double wu : whole_u)
                    marks.push_back(wu);
            stops.insert(stops.end(), marks.begin(), marks.end());
            std::sort(stops.begin(), stops.end());
            std::vector<double> samples = stops;
            for (size_t i = 0; i + 1 < stops.size(); ++i)
                for (int end = 0; end < 2; ++end) {
                    const double mk = end == 0 ? stops[i] : stops[i + 1], other = end == 0 ? stops[i + 1] : stops[i];
                    if (std::any_of(marks.begin(), marks.end(), [&](double m) { return std::abs(m - mk) <= 1e-14; }))
                        for (int k = 1; k <= 32; ++k)
                            samples.push_back(mk + (other - mk) * std::ldexp(1.0, -k));
                }
            std::sort(samples.begin(), samples.end());
            samples.erase(std::unique(samples.begin(), samples.end(), [](double a, double c) { return std::abs(a - c) <= 1e-15; }), samples.end());

            const auto is_in = [&](double t) {
                double eu = 0.0, ev = 0.0;
                if (!eval_uv(rb, t, eu, ev))
                    return false;
                const Q q = to_q(eu, ev);
                return q[0] >= -1e-9 && q[0] <= 1.0 + 1e-9 && q[1] >= -1e-9 && q[1] <= 1.0 + 1e-9
                    && inside(q) && !on_boundary_poly(q);
            };
            const auto joined = [&](double a, double c) {
                double ua = 0.0, va = 0.0, uc = 0.0, vc = 0.0;
                if (!eval_uv(rb, a, ua, va) || !eval_uv(rb, c, uc, vc))
                    return false;
                return v_per <= 0.0 || std::abs(va - vc) < 0.25 * v_per;
            };
            const auto bisect_edge = [&](double a, double c, bool a_in) {
                double x = a, y = c;
                for (int it = 0; it < 70; ++it) {
                    const double m = 0.5 * (x + y);
                    if (is_in(m) == a_in && joined(x, m))
                        x = m;
                    else
                        y = m;
                }
                return a_in ? x : y;
            };

            bool active = is_in(samples[0]);
            double cur_start = samples[0];
            for (size_t i = 0; i + 1 < samples.size(); ++i) {
                const double s_a = samples[i], s_b = samples[i + 1];
                const bool i_a = is_in(s_a), i_b = is_in(s_b), jn = joined(s_a, s_b);
                if (i_a && (!i_b || !jn)) {
                    const double end = bisect_edge(s_a, s_b, true);
                    if (active && end > cur_start + 1e-11 * (r1 - r0))
                        runs.push_back({rb, cur_start, end});
                    active = false;
                }
                if (i_b && (!i_a || !jn)) {
                    cur_start = bisect_edge(s_b, s_a, true);
                    active = true;
                }
            }
            if (active && r1 > cur_start + 1e-11 * (r1 - r0))
                runs.push_back({rb, cur_start, r1});
        }

        std::vector<std::vector<std::pair<double, int>>> run_stops(runs.size());
        for (size_t i = 0; i < runs.size(); ++i)
            run_stops[i] = {{runs[i].s0, -1}, {runs[i].s1, -1}};

        const double near_u = 1e-5 * scale[0];
        for (size_t i = 0; i < runs.size(); ++i) {
            if (runs[i].rb.kind != 2)
                continue;
            const double at_u = runs[i].rb.param;
            for (size_t j = 0; j < runs.size(); ++j) {
                if (runs[j].rb.kind == 2 || at_u < runs[j].s0 - near_u || at_u > runs[j].s1 + near_u)
                    continue;
                const double side = 0.5 * (runs[j].s0 + runs[j].s1) >= at_u ? 1.0 : -1.0;
                const double h = 1e-6 * std::max(scale[0], 1e-9);
                const auto cp = coef(at_u + h), cm = coef(at_u - h);
                const double da = (cp.first - cm.first) / (2.0 * h), db = (cp.second - cm.second) / (2.0 * h);
                double v_lim = 0.0;
                if (runs[j].rb.kind == 0) {
                    if (std::abs(db) <= 1e-30)
                        continue;
                    v_lim = -da / db;
                } else {
                    v_lim = in_window_v(std::atan2(side * db, side * da) + runs[j].rb.param);
                }
                if (!std::isfinite(v_lim))
                    continue;
                const double reach_v = 1e-5 * (runs[i].s1 - runs[i].s0);
                if (v_lim < runs[i].s0 - reach_v || v_lim > runs[i].s1 + reach_v)
                    continue;
                const Q qc = to_q(at_u, std::clamp(v_lim, runs[i].s0, runs[i].s1));
                const int r_idx = add_root(-1, 0.0, qc, -1);
                roots[r_idx].taken = true;
                const auto put_stop = [&](size_t k, double sv, double tol_s) {
                    for (auto& st : run_stops[k])
                        if (std::abs(st.first - sv) <= tol_s) {
                            st.second = r_idx;
                            return;
                        }
                    run_stops[k].push_back({sv, r_idx});
                };
                put_stop(i, std::clamp(v_lim, runs[i].s0, runs[i].s1), reach_v);
                put_stop(j, std::clamp(at_u, runs[j].s0, runs[j].s1), near_u);
            }
        }

        for (size_t i = 0; i < runs.size(); ++i) {
            auto& st = run_stops[i];
            std::sort(st.begin(), st.end(), [](const auto& a, const auto& c) { return a.first < c.first; });
            const RawBranch rb = runs[i].rb;
            for (size_t w = 0; w + 1 < st.size(); ++w) {
                const double a0 = st[w].first, a1 = st[w + 1].first;
                if (a1 - a0 <= 1e-9 * (rb.kind == 2 ? scale[1] : scale[0]))
                    continue;
                const double eps_s = 1e-10 * (a1 - a0);
                const int rb_kind = rb.kind;
                const double rb_param = rb.param;
                const auto eval_q = [this, rb_kind, rb_param, a0, a1, eps_s](double sv) -> Q {
                    const double clamped = std::clamp(sv, a0 + eps_s, a1 - eps_s);
                    double eu = 0.0, ev = 0.0;
                    eval_branch_uv(rb_kind, rb_param, clamped, eu, ev);
                    return to_q(eu, ev);
                };
                int r_from = st[w].second, r_to = st[w + 1].second;
                if (r_from < 0)
                    r_from = snap_boundary_root(eval_q(a0));
                if (r_to < 0)
                    r_to = snap_boundary_root(eval_q(a1));
                if (r_from == r_to && qgap(roots[r_from].q, roots[r_to].q) < 1e-7)
                    continue;
                ContactBranch br;
                br.from = r_from, br.to = r_to;
                br.s0 = a0, br.s1 = a1;
                br.exact_q = eval_q;
                constexpr int M = 128;
                br.q.resize(M + 1);
                br.q[0] = roots[r_from].q;
                for (int k = 1; k < M; ++k)
                    br.q[k] = eval_q(a0 + (a1 - a0) * k / M);
                br.q[M] = roots[r_to].q;
                branches.push_back(std::move(br));
            }
        }
        return !branches.empty();
    }

    bool march(const Q& start, Q tau, int from, ContactBranch& branch) const {
        const double ds = size / 600.0;
        std::vector<Q> pts{start};
        Q q = start;
        for (int step = 0; step < 200000; ++step) {
            Q now;
            if (!along(q, now))
                return false;
            if (now[0] * tau[0] + now[1] * tau[1] < 0.0)
                now = {-now[0], -now[1]};
            tau = now;
            const double h = std::min(1.0 / 300.0, ds / std::max(speed(q, tau).magnitude(), 1e-12));
            Q mid{q[0] + 0.5 * h * tau[0], q[1] + 0.5 * h * tau[1]}, half;
            if (!along(mid, half))
                return false;
            if (half[0] * tau[0] + half[1] * tau[1] < 0.0)
                half = {-half[0], -half[1]};
            Q next{q[0] + h * half[0], q[1] + h * half[1]};
            if (!settle(next))
                return false;
            int hit = -1;
            double best = 0.25 * qgap(q, next) + 1e-9;
            for (int r = 0; r < static_cast<int>(roots.size()); ++r)
                if (r != from && !roots[r].taken && to_seg(roots[r].q, q, next) < best)
                    hit = r, best = to_seg(roots[r].q, q, next);
            if (hit >= 0) {
                if (qgap(pts.back(), roots[hit].q) < 0.3 * h && pts.size() > 1)
                    pts.pop_back();
                pts.push_back(roots[hit].q);
                branch = {pts, from, hit, -1, nullptr, 0.0, 0.0};
                return true;
            }
            if (from < 0 && step > 2 && to_seg(start, q, next) < best) {
                if (qgap(pts.back(), start) < 0.3 * h)
                    pts.pop_back();
                pts.push_back(start);
                branch = {pts, -1, -1, -1, nullptr, 0.0, 0.0};
                return true;
            }
            if (!inside(next))
                return false;
            pts.push_back(next);
            q = next;
        }
        return false;
    }

    bool on_branch(const Q& q, double reach) const {
        for (const ContactBranch& br : branches)
            for (size_t i = 0; i + 1 < br.q.size(); ++i)
                if (to_seg(q, br.q[i], br.q[i + 1]) < reach)
                    return true;
        return false;
    }

    void trace() {
        find_roots();
        if (trace_closed_form())
            return;
        for (int r = 0; r < static_cast<int>(roots.size()); ++r) {
            if (roots[r].taken)
                continue;
            Q tau;
            if (!along(roots[r].q, tau)) {
                check_ok(roots[r].vertex >= 0, "The contact of a face with its motion has no direction where it meets the face's boundary");
                continue;
            }
            bool entered = false;
            for (double way : {1.0, -1.0}) {
                const Q dir{way * tau[0], way * tau[1]};
                bool in = false;
                for (double reach : {1e-3, 1e-4})
                    in = in || inside({roots[r].q[0] + reach * dir[0], roots[r].q[1] + reach * dir[1]});
                if (!in)
                    continue;
                ContactBranch branch;
                if (!march(roots[r].q, dir, r, branch)) {
                    check_ok(roots[r].vertex >= 0, "The contact of a face with its motion could not be followed across the face");
                    continue;
                }
                roots[r].taken = roots[branch.to].taken = true;
                branches.push_back(std::move(branch));
                entered = true;
                break;
            }
            check_ok(entered || roots[r].vertex >= 0, "The contact of a face with its motion does not enter the face from its boundary");
        }
        constexpr int N = 48;
        for (int d = 0; d < 2; ++d)
            for (int i = 1; i < N; ++i)
                for (int j = 0; j < N; ++j) {
                    Q a{}, c{};
                    a[d] = c[d] = double(i) / N;
                    a[1 - d] = double(j) / N, c[1 - d] = double(j + 1) / N;
                    if (!inside(a) || !inside(c))
                        continue;
                    double fa = g(a);
                    if ((fa > 0.0) == (g(c) > 0.0) || on_branch(a, 2.0 / N) || on_branch(c, 2.0 / N))
                        continue;
                    for (int it = 0; it < 60; ++it) {
                        const Q m{0.5 * (a[0] + c[0]), 0.5 * (a[1] + c[1])};
                        const double fm = g(m);
                        if ((fm > 0.0) == (fa > 0.0))
                            a = m, fa = fm;
                        else
                            c = m;
                    }
                    Q tau;
                    ContactBranch branch;
                    check_ok(settle(a) && along(a, tau) && march(a, tau, -1, branch) && branch.to < 0,
                             "A contact inside a face could not be followed back to its start");
                    branches.push_back(std::move(branch));
                }
    }
};

inline bool try_circle_fit(const std::vector<Point>& pts, double exact, Curve& out_circle) {
    if (pts.size() < 4)
        return false;
    const Point& a = pts.front();
    const Point& m = a.distance(pts.back()) <= exact ? pts[pts.size() / 3] : pts[pts.size() / 2];
    const Point& z = a.distance(pts.back()) <= exact ? pts[2 * pts.size() / 3] : pts.back();
    const Vector ab = m - a, ac = z - a, n = ab.cross(ac);
    const double nn = n.dot(n);
    if (nn <= 1e-24)
        return false;
    const Point centre = a + (n.cross(ab) * ac.dot(ac) + ac.cross(n) * ab.dot(ab)) * (0.5 / nn);
    const double radius = centre.distance(a);
    const Vector normal = n.normalized();
    for (const Point& p : pts)
        if (std::abs(p.distance(centre) - radius) > exact || std::abs((p - centre).dot(normal)) > exact)
            return false;
    const Vector x = (pts[0] - centre).normalized(), y = normal.cross(x);
    double angle = 0.0;
    Vector last = pts[0] - centre;
    for (size_t i = 1; i < pts.size(); ++i) {
        const Vector q = pts[i] - centre;
        angle += std::atan2(last.cross(q).dot(normal), last.dot(q));
        last = q;
    }
    if (angle <= 0.0)
        return false;
    out_circle = Curve::circle(centre, x, y, radius, 0.0, angle);
    return true;
}

inline double fit_branch(const FaceContour& cut, ContactBranch& branch, double target, Curve& world, Curve2d& pcurve) {
    const auto measured = [&](const Curve& c, const Curve2d& pc, int pieces) {
        const auto [c0, c1] = c.domain();
        double dev = 0.0;
        for (int k = 0; k < 4 * pieces; ++k) {
            const double at = c0 + (c1 - c0) * (k + 0.5) / (4 * pieces);
            const Point on = pc.point_at(at);
            dev = std::max(dev, cut.s.point_at(on[0], on[1]).distance(c.point_at(at)));
        }
        return dev;
    };

    if (branch.exact_q) {
        const double span = branch.s1 - branch.s0;
        const Q q_front = branch.q.front(), q_back = branch.q.back();
        struct Jet {
            double s = 0.0;
            Point p, w;
            Vector dp, dw, ddp, ddw;
        };
        const auto eval_jet = [&](double sv, double max_h) -> Jet {
            const Q q_here = sv <= branch.s0 + 1e-13 * span ? q_front : sv >= branch.s1 - 1e-13 * span ? q_back : branch.exact_q(sv);
            double h_loc = std::min(1e-3 * span, max_h);
            const double probe_s = sv + (sv - branch.s0 < branch.s1 - sv ? h_loc : -h_loc);
            const double dq = qgap(q_here, branch.exact_q(probe_s));
            if (dq > 4e-3)
                h_loc = std::max(5e-5 * span, std::min(max_h, h_loc * (3e-3 / dq)));
            Jet j;
            j.s = sv;
            j.p = cut.point(q_here);
            j.w = cut.uv(q_here);
            Vector p_dot, p_ddot, w_dot, w_ddot;
            if (sv >= branch.s0 + 2.5 * h_loc && sv <= branch.s1 - 2.5 * h_loc) {
                const Q qm2 = branch.exact_q(sv - 2.0 * h_loc), qm = branch.exact_q(sv - h_loc);
                const Q qp = branch.exact_q(sv + h_loc), qp2 = branch.exact_q(sv + 2.0 * h_loc);
                const Point pm2 = cut.point(qm2), pm = cut.point(qm), p0 = j.p, pp = cut.point(qp), pp2 = cut.point(qp2);
                const Point wm2 = cut.uv(qm2), wm = cut.uv(qm), w0 = j.w, wp = cut.uv(qp), wp2 = cut.uv(qp2);
                p_dot = ((pp - pm) * 8.0 - (pp2 - pm2)) * (1.0 / (12.0 * h_loc));
                p_ddot = ((pp - p0 + (pm - p0)) * 16.0 - (pp2 - p0 + (pm2 - p0))) * (1.0 / (12.0 * h_loc * h_loc));
                w_dot = ((wp - wm) * 8.0 - (wp2 - wm2)) * (1.0 / (12.0 * h_loc));
                w_ddot = ((wp - w0 + (wm - w0)) * 16.0 - (wp2 - w0 + (wm2 - w0))) * (1.0 / (12.0 * h_loc * h_loc));
            } else {
                const double dir = sv - branch.s0 < branch.s1 - sv ? 1.0 : -1.0, sh = dir * h_loc;
                const double s_base = dir > 0.0 ? std::max(sv, branch.s0 + 1e-10 * span) : std::min(sv, branch.s1 - 1e-10 * span);
                const Q q0 = branch.exact_q(s_base), q1 = branch.exact_q(s_base + sh);
                const Q q2 = branch.exact_q(s_base + 2.0 * sh), q3 = branch.exact_q(s_base + 3.0 * sh);
                const Point p0 = cut.point(q0), p1 = cut.point(q1), p2 = cut.point(q2), p3 = cut.point(q3);
                const Point w0 = cut.uv(q0), w1 = cut.uv(q1), w2 = cut.uv(q2), w3 = cut.uv(q3);
                p_dot = ((p1 - p0) * 18.0 - (p2 - p0) * 9.0 + (p3 - p0) * 2.0) * (1.0 / (6.0 * sh));
                p_ddot = ((p1 - p0) * -5.0 + (p2 - p0) * 4.0 - (p3 - p0)) * (1.0 / (sh * sh));
                w_dot = ((w1 - w0) * 18.0 - (w2 - w0) * 9.0 + (w3 - w0) * 2.0) * (1.0 / (6.0 * sh));
                w_ddot = ((w1 - w0) * -5.0 + (w2 - w0) * 4.0 - (w3 - w0)) * (1.0 / (sh * sh));
            }
            const double nu = p_dot.magnitude();
            check_ok(nu > 1e-12, "The contact of a face with its motion stands still on the surface");
            const double nu_dot = p_dot.dot(p_ddot) / nu;
            j.dp = p_dot * (1.0 / nu);
            j.dw = w_dot * (1.0 / nu);
            j.ddp = (p_ddot - j.dp * nu_dot) * (1.0 / (nu * nu));
            j.ddw = (w_ddot - j.dw * nu_dot) * (1.0 / (nu * nu));
            return j;
        };

        std::vector<Point> sample_pts, sample_ws;
        std::vector<Vector> sample_dps;
        for (int i = 0; i <= 32; ++i) {
            const Jet jt = eval_jet(branch.s0 + span * i / 32, 1e-3 * span);
            sample_pts.push_back(jt.p);
            sample_ws.push_back(jt.w);
            sample_dps.push_back(jt.dp);
        }
        bool straight = sample_pts.front().distance(sample_pts.back()) > 1e-9 * cut.size;
        for (size_t i = 0; i < sample_pts.size() && straight; ++i)
            straight = (sample_dps[i] - sample_dps[0]).magnitude() < 1e-9
                && std::abs((sample_ws[i] - sample_ws.front()).cross(sample_ws.back() - sample_ws.front())[2])
                    < 1e-9 * sample_ws.front().distance(sample_ws.back()) * sample_ws.front().distance(sample_ws.back());
        if (straight) {
            const double len = sample_pts.front().distance(sample_pts.back());
            world = Curve::line(sample_pts.front(), sample_dps[0], 0.0, len);
            const Vector rate = (sample_ws.back() - sample_ws.front()) * (1.0 / len);
            pcurve = Curve2d(Curve::line(sample_ws.front(), rate, 0.0, len));
            if (std::abs(rate.magnitude() - 1.0) < 1e-12 && measured(world, pcurve, 8) <= target)
                return measured(world, pcurve, 8);
        }
        Curve circ;
        if (sample_ws.front().distance(sample_ws.back()) > 1e-12 && try_circle_fit(sample_pts, 1e-11 * cut.size, circ)) {
            const double ang = circ.domain().second;
            const Vector dir_w = (sample_ws.back() - sample_ws.front()) * (1.0 / ang);
            if (std::abs(dir_w.magnitude() - 1.0) < 1e-9) {
                Curve2d pc(Curve::line(sample_ws.front(), dir_w, 0.0, ang));
                if (measured(circ, pc, 16) <= target) {
                    world = circ, pcurve = pc;
                    return measured(world, pcurve, 16);
                }
            }
        }

        const Jet j_start = eval_jet(branch.s0, 1e-3 * span);
        std::vector<Jet> jets{j_start};
        const double fit_tol = 3.0 * target;
        const auto check_3d_span = [&](const NurbsCurve& wc, double dt, double sa, double sb) {
            for (double f : {0.22, 0.5, 0.78}) {
                const Point cp = wc.point_at(f * dt);
                const Vector wt = wc.tangent_at(f * dt);
                double s0 = sa + f * (sb - sa);
                double ds_step = 0.02 * (sb - sa);
                double f0 = (cut.point(branch.exact_q(s0)) - cp).dot(wt);
                for (int it = 0; it < 3 && std::abs(f0) > 1e-13; ++it) {
                    const double s1 = std::clamp(s0 + ds_step, sa, sb);
                    if (std::abs(s1 - s0) <= 1e-15)
                        break;
                    const double f1 = (cut.point(branch.exact_q(s1)) - cp).dot(wt);
                    if (std::abs(f1 - f0) <= 1e-20)
                        break;
                    const double next_s = std::clamp(s0 - f0 * (s1 - s0) / (f1 - f0), sa, sb);
                    ds_step = (next_s - s0) * 0.25;
                    if (std::abs(ds_step) < 1e-12 * (sb - sa))
                        ds_step = 1e-6 * (sb - sa);
                    s0 = next_s;
                    f0 = (cut.point(branch.exact_q(s0)) - cp).dot(wt);
                }
                if (cut.point(branch.exact_q(s0)).distance(cp) > fit_tol) {
                    double lo_s = sa, hi_s = sb;
                    for (int it = 0; it < 16; ++it) {
                        const double mid_s = 0.5 * (lo_s + hi_s);
                        if ((cut.point(branch.exact_q(mid_s)) - cp).dot(wt) < 0.0)
                            lo_s = mid_s;
                        else
                            hi_s = mid_s;
                    }
                    if (cut.point(branch.exact_q(0.5 * (lo_s + hi_s))).distance(cp) > fit_tol)
                        return false;
                }
            }
            return true;
        };
        const auto subdivide = [&](auto& self, const Jet& ja, const Jet& jb, int depth) -> void {
            const double dt = ja.p.distance(jb.p) * (1.0 + (ja.dp - jb.dp).dot(ja.dp - jb.dp) / 24.0);
            if (depth >= 9 || (depth >= 6 && dt <= 2e-4 * cut.size)) {
                jets.push_back(jb);
                return;
            }
            bool ok = dt > 1e-12;
            if (ok) {
                const NurbsCurve wc = nurbs_hermite::quintic({{0.0, dt, ja.p, jb.p, ja.dp, jb.dp, ja.ddp, jb.ddp}});
                ok = wc.is_valid() && check_3d_span(wc, dt, ja.s, jb.s);
            }
            if (ok)
                jets.push_back(jb);
            else {
                const double sm = 0.5 * (ja.s + jb.s);
                const Jet jm = eval_jet(sm, 0.1 * (jb.s - ja.s));
                self(self, ja, jm, depth + 1);
                self(self, jm, jb, depth + 1);
            }
        };
        std::array<Jet, 5> seed_jets;
        seed_jets[0] = j_start;
        for (int k = 1; k <= 4; ++k)
            seed_jets[k] = eval_jet(branch.s0 + span * k / 4, 1e-3 * span);
        for (int k = 0; k < 4; ++k)
            subdivide(subdivide, seed_jets[k], seed_jets[k + 1], 1);

        const int m = static_cast<int>(jets.size()) - 1;
        for (int i = 0; i <= m; ++i) {
            const double ds_l = i > 0 ? jets[i].s - jets[i - 1].s : jets[1].s - jets[0].s;
            const double ds_r = i < m ? jets[i + 1].s - jets[i].s : jets[m].s - jets[m - 1].s;
            jets[i] = eval_jet(jets[i].s, 0.05 * std::min(ds_l, ds_r));
        }
        branch.q.clear();
        branch.q.push_back(q_front);
        for (int i = 0; i < m; ++i)
            for (int sub = 1; sub <= 4; ++sub)
                branch.q.push_back(i + 1 == m && sub == 4 ? q_back : branch.exact_q(jets[i].s + (jets[i + 1].s - jets[i].s) * sub / 4));

        std::vector<double> t(m + 1, 0.0);
        for (int i = 1; i <= m; ++i)
            t[i] = t[i - 1] + jets[i].p.distance(jets[i - 1].p) * (1.0 + (jets[i].dp - jets[i - 1].dp).dot(jets[i].dp - jets[i - 1].dp) / 24.0);
        if (jets[0].p.distance(jets[m].p) <= 1e-9 * cut.size && (jets[0].dp + jets[m].dp).magnitude() > 1.0) {
            jets[m].p = jets[0].p;
            jets[0].dp = jets[m].dp = (jets[0].dp + jets[m].dp).normalized();
            jets[0].ddp = jets[m].ddp = (jets[0].ddp + jets[m].ddp) * 0.5;
        }
        std::vector<nurbs_hermite::QuinticSpan> ws, ps;
        for (int i = 0; i < m; ++i) {
            ws.push_back({t[i], t[i + 1], jets[i].p, jets[i + 1].p, jets[i].dp, jets[i + 1].dp, jets[i].ddp, jets[i + 1].ddp});
            ps.push_back({t[i], t[i + 1], jets[i].w, jets[i + 1].w, jets[i].dw, jets[i + 1].dw, jets[i].ddw, jets[i + 1].ddw});
        }
        const NurbsCurve wn = nurbs_hermite::quintic(ws), pn = nurbs_hermite::quintic(ps);
        check_ok(wn.is_valid() && pn.is_valid(), "The contact of a face with its motion could not be fitted");
        world = Curve(wn);
        const Curve2d hermite_pc(pn);
        const double hermite_dev = measured(world, hermite_pc, m);
        if (cut.s.period(0) > 0.0) {
            double pdev = 1e300;
            const Curve2d tp = true_pcurve(cut.s, world, [&](double at) { return pn.point_at(at); }, pdev);
            if (tp.is_valid() && tp.nurbs().cv_count() < pn.cv_count()) {
                const double tp_dev = measured(world, tp, m);
                if (tp_dev <= 4.5 * target) {
                    pcurve = tp;
                    return tp_dev;
                }
            }
        }
        pcurve = hermite_pc;
        return hermite_dev;
    }

    const int n = static_cast<int>(branch.q.size()) - 1;
    std::vector<double> t(n + 1, 0.0);
    std::vector<Point> p(n + 1), w(n + 1);
    std::vector<Vector> dp(n + 1), dw(n + 1), ddp(n + 1), ddw(n + 1);
    std::vector<bool> known(n + 1, false);
    {
        const auto jet = [&](const Q& q, const Q& toward, Vector& tangent, Vector& rate) {
            Q tau;
            check_ok(cut.along(q, tau), "The contact of a face with its motion has no direction");
            if (tau[0] * toward[0] + tau[1] * toward[1] < 0.0)
                tau = {-tau[0], -tau[1]};
            const Vector v = cut.speed(q, tau);
            const double len = v.magnitude();
            check_ok(len > 1e-12, "The contact of a face with its motion stands still on the surface");
            tangent = v * (1.0 / len);
            rate = Vector(tau[0] * cut.scale[0] / len, tau[1] * cut.scale[1] / len, 0.0);
            return tau;
        };
        const auto toward = [&](int i) {
            return i < n ? Q{branch.q[i + 1][0] - branch.q[i][0], branch.q[i + 1][1] - branch.q[i][1]}
                         : Q{branch.q[i][0] - branch.q[i - 1][0], branch.q[i][1] - branch.q[i - 1][1]};
        };
        for (int i = 0; i <= n; ++i) {
            p[i] = cut.point(branch.q[i]);
            w[i] = cut.uv(branch.q[i]);
            jet(branch.q[i], toward(i), dp[i], dw[i]);
            if (i > 0)
                t[i] = t[i - 1] + p[i].distance(p[i - 1]) * (1.0 + (dp[i] - dp[i - 1]).dot(dp[i] - dp[i - 1]) / 24.0);
        }
    }

    bool straight = p[0].distance(p[n]) > 1e-9 * cut.size;
    for (int i = 0; i <= n && straight; ++i)
        straight = (dp[i] - dp[0]).magnitude() < 1e-9
            && std::abs((w[i] - w[0]).cross(w[n] - w[0])[2]) < 1e-9 * w[0].distance(w[n]) * w[0].distance(w[n]);
    if (straight) {
        world = Curve::line(p[0], dp[0], 0.0, t[n]);
        const Vector rate = (w[n] - w[0]) * (1.0 / t[n]);
        pcurve = Curve2d(Curve::line(w[0], rate, 0.0, t[n]));
        if (std::abs(rate.magnitude() - 1.0) < 1e-12 && measured(world, pcurve, 8) <= target)
            return measured(world, pcurve, 8);
    }

    Curve circ;
    if (w[0].distance(w[n]) > 1e-12 && try_circle_fit(p, 1e-11 * cut.size, circ)) {
        const double ang = circ.domain().second;
        const Vector dir_w = (w[n] - w[0]) * (1.0 / ang);
        if (std::abs(dir_w.magnitude() - 1.0) < 1e-9) {
            Curve2d pc(Curve::line(w[0], dir_w, 0.0, ang));
            if (measured(circ, pc, 16) <= target) {
                world = circ, pcurve = pc;
                return measured(world, pcurve, 16);
            }
        }
    }

    const auto second = [&](int i) {
        if (known[i])
            return;
        known[i] = true;
        const auto toward_i = i < n ? Q{branch.q[i + 1][0] - branch.q[i][0], branch.q[i + 1][1] - branch.q[i][1]}
                                    : Q{branch.q[i][0] - branch.q[i - 1][0], branch.q[i][1] - branch.q[i - 1][1]};
        const double reach = 0.2 * (i < n ? qgap(branch.q[i], branch.q[i + 1]) : qgap(branch.q[i], branch.q[i - 1]));
        const Q q = branch.q[i];
        Q tau;
        check_ok(cut.along(q, tau), "The contact of a face with its motion has no direction");
        if (tau[0] * toward_i[0] + tau[1] * toward_i[1] < 0.0)
            tau = {-tau[0], -tau[1]};
        const auto beside = [&](double k, Vector& tangent, Vector& rate) {
            Q at{q[0] + k * reach * tau[0], q[1] + k * reach * tau[1]};
            check_ok(cut.settle(at), "The contact of a face with its motion could not be followed");
            Q t2{};
            check_ok(cut.along(at, t2), "The contact of a face with its motion has no direction");
            if (t2[0] * toward_i[0] + t2[1] * toward_i[1] < 0.0)
                t2 = {-t2[0], -t2[1]};
            const Vector v = cut.speed(at, t2);
            const double len = v.magnitude();
            check_ok(len > 1e-12, "The contact of a face with its motion stands still on the surface");
            tangent = v * (1.0 / len);
            rate = Vector(t2[0] * cut.scale[0] / len, t2[1] * cut.scale[1] / len, 0.0);
            return cut.point(at).distance(p[i]);
        };
        Vector ta, ra, tc, rc;
        if (i > 0 && i < n) {
            const double a = beside(-1.0, ta, ra), c = beside(1.0, tc, rc);
            ddp[i] = (tc - ta) * (1.0 / (a + c)), ddw[i] = (rc - ra) * (1.0 / (a + c));
        } else {
            const double side = i == 0 ? 1.0 : -1.0, a = beside(side, ta, ra);
            beside(2.0 * side, tc, rc);
            ddp[i] = (dp[i] * -3.0 + ta * 4.0 - tc) * (side / (2.0 * a));
            ddw[i] = (dw[i] * -3.0 + ra * 4.0 - rc) * (side / (2.0 * a));
        }
    };

    double dev = 1e300;
    const int max_spans = std::min(n, 24);
    for (int spans = std::min(max_spans, 4); spans <= max_spans; spans = spans == max_spans ? max_spans + 1 : std::min(max_spans, spans + (spans + 1) / 2)) {
        std::vector<nurbs_hermite::QuinticSpan> ws, ps;
        std::vector<int> node(spans + 1);
        for (int k = 0; k <= spans; ++k)
            second(node[k] = static_cast<int>(std::llround(double(k) * n / spans)));
        for (int k = 0; k < spans; ++k) {
            const int a = node[k], c = node[k + 1];
            ws.push_back({t[a], t[c], p[a], p[c], dp[a], dp[c], ddp[a], ddp[c]});
            ps.push_back({t[a], t[c], w[a], w[c], dw[a], dw[c], ddw[a], ddw[c]});
        }
        const NurbsCurve wn = nurbs_hermite::quintic(ws), pn = nurbs_hermite::quintic(ps);
        check_ok(wn.is_valid() && pn.is_valid(), "The contact of a face with its motion could not be fitted");
        world = Curve(wn), pcurve = Curve2d(pn);
        dev = measured(world, pcurve, spans);
        if (dev <= target)
            break;
    }
    return dev;
}

inline std::pair<double, double> face_lead(const BRep& b, int f, const Mesh& mesh, const std::function<Vector(const Point&)>& velocity) {
    const Surface& s = b.m_surfaces[b.m_faces[f].surface_index];
    const double out = b.face_orientation(f) == CF ? 1.0 : -1.0;
    const auto [points, triangles] = mesh.to_vertices_and_faces();
    double least = 1.0, most = -1.0;
    for (const auto& tri : triangles) {
        Point p(0, 0, 0);
        for (size_t i : tri)
            p = p + (points[i] - Point(0, 0, 0)) * (1.0 / tri.size());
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

struct HalfEdge2d {
    int edge = -1;
    BRepOrientation o = CF;
    std::vector<Q> q;
    int a = -1, c = -1;
    double leave = 0.0, back = 0.0;
};

inline BRep split_along_contact(const BRep& solid, const std::function<Vector(const Point&)>& velocity,
                                std::vector<int>& leading, std::vector<int>& contact_edges, double tolerance = 1e-7,
                                bool split_closed_loops = false) {
    check_ok(solid.is_solid(), "A sweep of a solid needs a solid");
    constexpr double edge_eps = 1e-6;
    const int nf = solid.face_count(), ne = solid.edge_count();
    BRep src = solid;
    std::vector<int> owners(src.m_surfaces.size(), 0);
    for (BRepFace& fc : src.m_faces) {
        if (++owners[fc.surface_index] > 1) {
            const int old_si = fc.surface_index;
            const int new_si = src.add_surface(src.m_surfaces[old_si]);
            fc.surface_index = new_si;
            for (const BRepRef& wr : fc.wires)
                for (const BRepRef& er : src.m_wires[wr.index].edges) {
                    BRepEdge& ed = src.m_edges[er.index];
                    for (size_t k = 0, m = ed.pcurves.size(); k < m; ++k)
                        if (ed.pcurves[k].surface_index == old_si) {
                            BRepCurveOnSurface copy = ed.pcurves[k];
                            copy.surface_index = new_si;
                            ed.pcurves.push_back(copy);
                        }
                }
        }
    }
    const std::vector<Mesh> meshes = src.face_meshes();
    Point low(1e300, 1e300, 1e300), high(-1e300, -1e300, -1e300);
    double vref = 0.0;
    for (const Mesh& mesh : meshes)
        for (const Point& p : mesh.to_vertices_and_faces().first) {
            for (int i = 0; i < 3; ++i)
                low[i] = std::min(low[i], p[i]), high[i] = std::max(high[i], p[i]);
            vref = std::max(vref, velocity(p).magnitude());
        }
    const double size = low.distance(high);
    check_ok(vref > 0.0 && size > 0.0, "The solid does not move");

    std::vector<std::unique_ptr<FaceContour>> cuts(nf);
    std::vector<bool> whole(nf, false);
    for (int f = 0; f < nf; ++f) {
        const auto [least, most] = face_lead(src, f, meshes[f], velocity);
        if (least < -edge_eps && most > edge_eps) {
            cuts[f] = std::make_unique<FaceContour>(src, f, velocity, vref, size);
            cuts[f]->trace();
            check_ok(!cuts[f]->branches.empty(), "A face of the solid leads its motion in part, but no contact was found on it");
        } else {
            whole[f] = most > edge_eps && !(least <= edge_eps && most < 1e-3);
        }
    }

    BRep b;
    b.name = src.name;
    b.m_surfaces = src.m_surfaces;
    b.m_curves_3d = src.m_curves_3d;
    b.m_curves_2d = src.m_curves_2d;
    b.m_vertices = src.m_vertices;

    struct Split {
        double s;
        int vertex;
    };
    std::vector<std::vector<Split>> splits(ne);
    for (int f = 0; f < nf; ++f) {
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
                if (std::none_of(splits[e].begin(), splits[e].end(), [&](const Split& sp) { return std::abs(sp.s - root.s) < 1e-9; }))
                    splits[e].push_back({root.s, ed.start_vertex});
                continue;
            }
            const Curve& c = src.m_curves_3d[ed.curve_3d_index];
            const auto [t0, t1] = src.edge_range(e);
            const Point p = c.point_at(t0 + (t1 - t0) * root.s);
            for (const Split& sp : splits[e])
                if (c.point_at(t0 + (t1 - t0) * sp.s).distance(p) < std::max(10.0 * tolerance, 1e-8 * size))
                    root.vertex = sp.vertex;
            if (root.vertex < 0) {
                root.vertex = b.add_vertex(p, std::max({ed.tolerance, tolerance, 2.0 * p.distance(cut.point(root.q))}));
                splits[e].push_back({root.s, root.vertex});
            }
        }
    }

    std::vector<std::vector<int>> pieces(ne);
    std::vector<std::vector<double>> bounds(ne);
    for (int e = 0; e < ne; ++e) {
        const BRepEdge& ed = src.m_edges[e];
        std::sort(splits[e].begin(), splits[e].end(), [](const Split& x, const Split& y) { return x.s < y.s; });
        bounds[e].push_back(0.0);
        for (const Split& sp : splits[e])
            bounds[e].push_back(sp.s);
        bounds[e].push_back(1.0);
        const auto [t0, t1] = src.edge_range(e);
        for (size_t k = 0; k + 1 < bounds[e].size(); ++k) {
            const double a = bounds[e][k], c = bounds[e][k + 1];
            const int va = k == 0 ? ed.start_vertex : splits[e][k - 1].vertex;
            const int vc = k + 2 == bounds[e].size() ? ed.end_vertex : splits[e][k].vertex;
            const bool cut_here = bounds[e].size() > 2;
            const int made = b.add_edge(ed.curve_3d_index, va, vc, ed.tolerance,
                                        cut_here && !ed.degenerated ? std::array<double, 2>{t0 + (t1 - t0) * a, t0 + (t1 - t0) * c} : ed.range);
            for (BRepCurveOnSurface cs : ed.pcurves) {
                if (cut_here) {
                    const auto [p0, p1] = src.pcurve_range(cs, false);
                    cs.range = {p0 + (p1 - p0) * a, p0 + (p1 - p0) * c};
                    if (cs.curve_2d_index_2 >= 0) {
                        const auto [r0, r1] = src.pcurve_range(cs, true);
                        cs.range_2 = {r0 + (r1 - r0) * a, r0 + (r1 - r0) * c};
                    }
                }
                b.m_edges[made].pcurves.push_back(cs);
            }
            pieces[e].push_back(made);
        }
    }

    std::vector<std::vector<BRepRef>> made_faces(nf);
    std::vector<std::pair<int, int>> used;
    const auto chain = [&](const BRepRef& r) {
        std::vector<BRepRef> refs;
        for (int pc : pieces[r.index])
            refs.push_back({pc, r.orientation});
        if (r.orientation == CR)
            std::reverse(refs.begin(), refs.end());
        return refs;
    };
    leading.clear();
    contact_edges.clear();
    for (int f = 0; f < nf; ++f) {
        const BRepFace& fc = src.m_faces[f];
        if (!cuts[f]) {
            std::vector<BRepRef> wires;
            for (const BRepRef& wr : fc.wires) {
                std::vector<BRepRef> refs;
                for (const BRepRef& r : src.m_wires[wr.index].edges) {
                    const std::vector<BRepRef> part = chain(r);
                    refs.insert(refs.end(), part.begin(), part.end());
                    for (const BRepRef& x : part)
                        used.push_back({x.index, fc.surface_index});
                }
                wires.push_back({b.add_wire(refs), wr.orientation});
            }
            const int made = b.add_face(fc.surface_index, wires, fc.tolerance);
            b.m_faces[made].facecolor = fc.facecolor;
            made_faces[f].push_back({made, CF});
            if (whole[f])
                leading.push_back(made);
            continue;
        }
        FaceContour& cut = *cuts[f];
        std::vector<HalfEdge2d> halves;
        std::vector<Q> nodes;
        const auto node = [&](const Q& q) {
            for (size_t i = 0; i < nodes.size(); ++i)
                if (qgap(nodes[i], q) < 1e-6)
                    return static_cast<int>(i);
            nodes.push_back(q);
            return static_cast<int>(nodes.size()) - 1;
        };
        const auto finish = [&](HalfEdge2d h) {
            h.a = node(h.q.front()), h.c = node(h.q.back());
            h.leave = std::atan2(h.q[1][1] - h.q[0][1], h.q[1][0] - h.q[0][0]);
            const size_t m = h.q.size() - 1;
            h.back = std::atan2(h.q[m - 1][1] - h.q[m][1], h.q[m - 1][0] - h.q[m][0]);
            halves.push_back(std::move(h));
        };
        for (const EdgeUse2d& use : cut.uses) {
            const int e = use.edge;
            for (size_t i = 0; i < pieces[e].size(); ++i) {
                const size_t k = use.forward ? i : pieces[e].size() - 1 - i;
                const double a = use.forward ? bounds[e][k] : bounds[e][k + 1], c = use.forward ? bounds[e][k + 1] : bounds[e][k];
                HalfEdge2d h{pieces[e][k], use.forward ? CF : CR, {}};
                const int m = std::max(4, static_cast<int>(std::ceil(96.0 * std::abs(c - a))));
                h.q.push_back(cut.at(use, a));
                h.q.push_back(cut.at(use, a + (c - a) * 1e-3));
                for (int j = 1; j < m; ++j)
                    h.q.push_back(cut.at(use, a + (c - a) * j / m));
                h.q.push_back(cut.at(use, c - (c - a) * 1e-3));
                h.q.push_back(cut.at(use, c));
                finish(std::move(h));
            }
        }
        for (ContactBranch& br : cut.branches) {
            Curve world;
            Curve2d pcurve;
            const double dev = fit_branch(cut, br, std::max(0.2 * tolerance, 2e-9 * size), world, pcurve);
            int va = -1, vc = -1;
            if (br.from < 0)
                va = vc = b.add_vertex(world.point_at(world.domain().first), tolerance);
            else
                va = cut.roots[br.from].vertex, vc = cut.roots[br.to].vertex;
            for (int v : {va, vc}) {
                const Point at = v == va ? world.point_at(world.domain().first) : world.point_at(world.domain().second);
                b.m_vertices[v].tolerance = std::max(b.m_vertices[v].tolerance, 2.0 * at.distance(b.m_vertices[v].point));
            }
            if (split_closed_loops && va == vc && world.kind() == Curve::Kind::Nurbs && pcurve.kind() == Curve2d::Kind::Nurbs
                && world.nurbs().span_count() >= 12 && br.q.size() == static_cast<size_t>(4 * world.nurbs().span_count() + 1)) {
                const NurbsCurve wn_full = world.nurbs(), pn_full = pcurve.nurbs();
                const std::vector<double> sv_spans = wn_full.get_span_vector();
                const int n_sp = static_cast<int>(sv_spans.size()) - 1;
                constexpr int K = 4;
                std::array<int, K + 1> idx_sp{};
                std::array<int, K + 1> v_loop{};
                idx_sp[0] = 0, idx_sp[K] = n_sp;
                v_loop[0] = va, v_loop[K] = vc;
                for (int k = 1; k < K; ++k) {
                    idx_sp[k] = (n_sp * k) / K;
                    v_loop[k] = b.add_vertex(wn_full.point_at(sv_spans[idx_sp[k]]), std::max(tolerance, 2.0 * dev));
                }
                bool trim_ok = true;
                std::array<NurbsCurve, K> w_parts, p_parts;
                for (int k = 0; k < K && trim_ok; ++k) {
                    w_parts[k] = wn_full;
                    p_parts[k] = pn_full;
                    trim_ok = w_parts[k].trim(sv_spans[idx_sp[k]], sv_spans[idx_sp[k + 1]])
                        && p_parts[k].trim(sv_spans[idx_sp[k]], sv_spans[idx_sp[k + 1]])
                        && w_parts[k].is_valid() && p_parts[k].is_valid();
                }
                if (trim_ok) {
                    for (int k = 0; k < K; ++k) {
                        const int c2_sub = b.add_curve_2d(Curve2d(p_parts[k]));
                        const int e_sub = b.add_edge(b.add_curve_3d(Curve(w_parts[k])), v_loop[k], v_loop[k + 1], std::max(tolerance, 2.0 * dev));
                        if (k == 0)
                            br.edge = e_sub;
                        contact_edges.push_back(e_sub);
                        std::vector<Q> q_sub(br.q.begin() + 4 * idx_sp[k], br.q.begin() + 4 * idx_sp[k + 1] + 1);
                        finish({e_sub, CF, q_sub});
                        finish({e_sub, CR, std::vector<Q>(q_sub.rbegin(), q_sub.rend())});
                        halves.back().a = halves[halves.size() - 2].c, halves.back().c = halves[halves.size() - 2].a;
                        b.add_pcurve(e_sub, -1 - f, c2_sub);
                    }
                    continue;
                }
            }
            const int c2 = b.add_curve_2d(pcurve);
            br.edge = b.add_edge(b.add_curve_3d(world), va, vc, std::max(tolerance, 2.0 * dev));
            contact_edges.push_back(br.edge);
            finish({br.edge, CF, br.q});
            finish({br.edge, CR, std::vector<Q>(br.q.rbegin(), br.q.rend())});
            halves.back().a = halves[halves.size() - 2].c, halves.back().c = halves[halves.size() - 2].a;
            b.add_pcurve(br.edge, -1 - f, c2);
        }

        std::vector<bool> taken(halves.size(), false);
        std::vector<std::vector<int>> loops;
        for (size_t start = 0; start < halves.size(); ++start) {
            if (taken[start])
                continue;
            std::vector<int> loop;
            size_t cur = start;
            do {
                check_ok(!taken[cur] && loop.size() <= halves.size(), "The pieces of a face split along its contact do not close into loops");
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
                    if (turn < best)
                        best = turn, next = static_cast<int>(h);
                }
                check_ok(next >= 0, "A piece of a face split along its contact leads nowhere");
                cur = static_cast<size_t>(next);
            } while (cur != start);
            loops.push_back(std::move(loop));
        }

        std::vector<std::vector<Q>> polygons;
        std::vector<double> areas;
        for (const auto& loop : loops) {
            polygons.emplace_back();
            for (int h : loop)
                polygons.back().insert(polygons.back().end(), halves[h].q.begin(), halves[h].q.end() - 1);
            areas.push_back(qarea(polygons.back()));
        }
        std::vector<int> outer(loops.size(), -1);
        for (size_t l = 0; l < loops.size(); ++l) {
            if (areas[l] > 0.0)
                continue;
            for (size_t o = 0; o < loops.size(); ++o)
                if (areas[o] > 0.0 && qwithin(polygons[o], polygons[l][0]) && (outer[l] < 0 || areas[o] < areas[outer[l]]))
                    outer[l] = static_cast<int>(o);
            check_ok(outer[l] >= 0, "A hole of a face split along its contact lies in no piece of it");
        }
        bool first = true;
        for (size_t o = 0; o < loops.size(); ++o) {
            if (areas[o] <= 0.0)
                continue;
            constexpr int N = 64;
            double most = 0.0, least = 0.0;
            for (int i = 0; i < N; ++i)
                for (int j = 0; j < N; ++j) {
                    const Q q{(i + 0.5) / N, (j + 0.5) / N};
                    bool in = qwithin(polygons[o], q);
                    for (size_t l = 0; l < loops.size() && in; ++l)
                        in = !(outer[l] == static_cast<int>(o) && qwithin(polygons[l], q));
                    if (!in)
                        continue;
                    const double val = cut.g(q);
                    most = std::max(most, val), least = std::min(least, val);
                }
            if (most == 0.0 && least == 0.0) {
                for (size_t k = 0; k < polygons[o].size(); ++k) {
                    const Q& qa = polygons[o][k];
                    const Q& qb = polygons[o][(k + 1) % polygons[o].size()];
                    const double dx = qb[0] - qa[0], dy = qb[1] - qa[1], dl = std::hypot(dx, dy);
                    if (dl <= 1e-12)
                        continue;
                    const Q probe{0.5 * (qa[0] + qb[0]) - 1e-4 * dy / dl, 0.5 * (qa[1] + qb[1]) + 1e-4 * dx / dl};
                    if (qwithin(polygons[o], probe)) {
                        const double val = cut.g(probe);
                        most = std::max(most, val), least = std::min(least, val);
                    }
                }
            }
            check_ok(most > 0.0 || least < 0.0, "A piece of a face split along its contact is too thin to tell which way it looks");
            check_ok(std::min(most, -least) < 1e-3 * std::max(most, -least) + 1e-5,
                     "A face split along its contact still leads its motion in part");
            const int si = first ? fc.surface_index : b.add_surface(src.m_surfaces[fc.surface_index]);
            first = false;
            std::vector<BRepRef> wires;
            for (size_t l = 0; l < loops.size(); ++l) {
                if (l != o && outer[l] != static_cast<int>(o))
                    continue;
                std::vector<BRepRef> refs;
                for (int h : loops[l]) {
                    refs.push_back({halves[h].edge, halves[h].o});
                    BRepEdge& ed = b.m_edges[halves[h].edge];
                    const int from_si = std::any_of(ed.pcurves.begin(), ed.pcurves.end(),
                                                    [&](const BRepCurveOnSurface& c) { return c.surface_index == -1 - f; })
                        ? -1 - f
                        : fc.surface_index;
                    if (std::none_of(ed.pcurves.begin(), ed.pcurves.end(),
                                     [&](const BRepCurveOnSurface& c) { return c.surface_index == si; })) {
                        BRepCurveOnSurface cs = *std::find_if(ed.pcurves.begin(), ed.pcurves.end(),
                                                              [&](const BRepCurveOnSurface& c) { return c.surface_index == from_si; });
                        cs.surface_index = si;
                        ed.pcurves.push_back(cs);
                    }
                    used.push_back({halves[h].edge, si});
                }
                const BRepRef wire{b.add_wire(refs), CF};
                if (l == o)
                    wires.insert(wires.begin(), wire);
                else
                    wires.push_back(wire);
            }
            const int made = b.add_face(si, wires, fc.tolerance);
            made_faces[f].push_back({made, CF});
            if (most > -least)
                leading.push_back(made);
        }
    }
    std::sort(used.begin(), used.end());
    for (int e = 0; e < b.edge_count(); ++e)
        std::erase_if(b.m_edges[e].pcurves,
                      [&](const BRepCurveOnSurface& c) { return !std::binary_search(used.begin(), used.end(), std::pair<int, int>(e, c.surface_index)); });

    std::vector<int> shell_of(src.shell_count());
    for (int s_idx = 0; s_idx < src.shell_count(); ++s_idx) {
        std::vector<BRepRef> refs;
        for (const BRepRef& r : src.m_shells[s_idx].faces)
            for (const BRepRef& made : made_faces[r.index])
                refs.push_back({made.index, r.orientation});
        shell_of[s_idx] = b.add_shell(refs);
    }
    for (const BRepSolid& sd : src.m_solids) {
        std::vector<BRepRef> refs;
        for (const BRepRef& r : sd.shells)
            refs.push_back({shell_of[r.index], r.orientation});
        b.add_solid(refs);
    }
    brep_make::checked(b, "The solid split along its contact with the motion");
    return b;
}

inline void check_no_folds(const BRep& piece, const std::vector<int>& leading, const std::vector<int>& contact_edges,
                           const std::function<Vector(const Point&)>& velocity) {
    std::vector<int> lead_uses(piece.edge_count(), 0), lead_face(piece.edge_count(), -1);
    for (int f : leading)
        for (const BRepRef& wr : piece.m_faces[f].wires)
            for (const BRepRef& er : piece.m_wires[wr.index].edges)
                if (!piece.m_edges[er.index].degenerated) {
                    ++lead_uses[er.index];
                    lead_face[er.index] = f;
                }
    for (int e : contact_edges) {
        if (lead_uses[e] != 1)
            continue;
        const int f = lead_face[e];
        const Surface& s = piece.m_surfaces[piece.m_faces[f].surface_index];
        const Curve c = piece.edge_curve(e);
        const auto [t0, t1] = c.domain();
        double lo_sig = 0.0, hi_sig = 0.0;
        for (int k = 1; k < 256; ++k) {
            const double t = t0 + (t1 - t0) * k / 256.0;
            const Point p = c.point_at(t);
            const Vector tan = c.tangent_at(t), vel = velocity(p);
            const double scale = tan.magnitude() * vel.magnitude();
            if (scale <= 1e-12)
                continue;
            const auto [u, v] = s.closest_parameters(p);
            const Vector ns = s.normal_at(u, v);
            if (ns.magnitude() <= 0.5)
                continue;
            const double sig = vel.cross(tan).dot(ns.normalized()) / scale;
            lo_sig = std::min(lo_sig, sig);
            hi_sig = std::max(hi_sig, sig);
        }
        check_ok(!(lo_sig < -1e-4 && hi_sig > 1e-4), "A solid sweep whose envelope folds");
    }
}

inline BRep sew_sheets_outward(std::vector<std::pair<const BRep*, std::vector<int>>> items, double sew_tol) {
    int best_part = -1, best_pos = -1;
    for (size_t i = 0; i < items.size() && best_part < 0; ++i)
        for (size_t j = 0; j < items[i].second.size(); ++j)
            if (items[i].first->face_orientation(items[i].second[j]) == CF) {
                best_part = static_cast<int>(i), best_pos = static_cast<int>(j);
                break;
            }
    if (best_part >= 0) {
        if (best_pos > 0)
            std::swap(items[best_part].second[0], items[best_part].second[best_pos]);
        if (best_part > 0)
            std::swap(items[0], items[best_part]);
    }
    std::vector<BRep> sheets;
    sheets.reserve(items.size());
    for (const auto& [src, ids] : items)
        if (!ids.empty())
            sheets.push_back(brep_sew::faces(*src, ids));
    return brep_sew::solid(sheets, sew_tol);
}

inline BRep through_contact(const BRep& solid, const std::function<Vector(const Point&)>& velocity,
                            const std::function<std::vector<BRep>(const BRep&)>& sweep, double fuzzy = 0.0, double tolerance = 1e-7,
                            bool sewn_only = false, bool for_screw = false,
                            const std::function<BRep(const BRep&)>& whole_turn_sweep = nullptr,
                            bool split_closed_loops = false) {
    std::vector<int> leading, contact_edges;
    const BRep piece = split_along_contact(solid, velocity, leading, contact_edges, tolerance, split_closed_loops);
    check_no_folds(piece, leading, contact_edges, velocity);

    bool convex_horizon = true;
    if (!leading.empty() && static_cast<int>(leading.size()) < piece.face_count()) {
        const Mesh piece_mesh = piece.mesh();
        const auto [pm_pts, pm_tris] = piece_mesh.to_vertices_and_faces();
        Point pm_lo(1e300, 1e300, 1e300), pm_hi(-1e300, -1e300, -1e300);
        for (const Point& qp : pm_pts)
            for (int d = 0; d < 3; ++d)
                pm_lo[d] = std::min(pm_lo[d], qp[d]), pm_hi[d] = std::max(pm_hi[d], qp[d]);
        const double pm_size = pm_lo.distance(pm_hi), skin = 5e-3 * pm_size;

        std::vector<bool> is_lead(piece.face_count(), false), is_contact(piece.edge_count(), false);
        for (int f : leading)
            is_lead[f] = true;
        for (int e : contact_edges)
            is_contact[e] = true;
        std::vector<int> lead_uses(piece.edge_count(), 0), lead_face(piece.edge_count(), -1);
        std::vector<BRepOrientation> lead_ori(piece.edge_count(), CF);
        for (int f : leading)
            for (const BRepRef& wr : piece.m_faces[f].wires)
                for (const BRepRef& er : piece.m_wires[wr.index].edges)
                    if (!piece.m_edges[er.index].degenerated) {
                        ++lead_uses[er.index];
                        lead_face[er.index] = f;
                        lead_ori[er.index] = brep_compose(piece.face_orientation(f), brep_compose(wr.orientation, er.orientation));
                    }
        std::vector<int> horizon;
        for (int e = 0; e < piece.edge_count() && convex_horizon; ++e) {
            if (lead_uses[e] > 2)
                convex_horizon = false;
            else if (lead_uses[e] == 1) {
                horizon.push_back(e);
                const Curve c = piece.edge_curve(e);
                const auto [t0, t1] = c.domain();
                if (!is_contact[e]) {
                    for (double frac : {0.2, 0.5, 0.8}) {
                        const Point p = c.point_at(t0 + (t1 - t0) * frac);
                        const Vector vel = velocity(p);
                        if (vel.magnitude() > 1e-12 && bop::winding(piece_mesh, p + vel.normalized() * (1e-3 * pm_size)) > 0.5)
                            convex_horizon = false;
                    }
                    continue;
                }
                const int f = lead_face[e];
                const Surface& s = piece.m_surfaces[piece.m_faces[f].surface_index];
                const double f_sign = piece.face_orientation(f) == CF ? 1.0 : -1.0;
                const double e_sign = lead_ori[e] == CF ? 1.0 : -1.0;
                for (int k = 1; k < 64 && convex_horizon; ++k) {
                    const double t = t0 + (t1 - t0) * k / 64.0;
                    const Point p = c.point_at(t);
                    const Vector tan = c.tangent_at(t) * e_sign, vel = velocity(p);
                    const double sc = tan.magnitude() * vel.magnitude();
                    if (sc <= 1e-12)
                        continue;
                    const auto [u, v] = s.closest_parameters(p);
                    const Vector ns = s.normal_at(u, v) * f_sign;
                    if (ns.magnitude() <= 0.5 || ns.normalized().cross(tan).dot(vel) <= 1e-4 * sc)
                        convex_horizon = false;
                }
            }
        }
        if (convex_horizon && !horizon.empty()) {
            std::vector<int> vdeg(piece.vertex_count(), 0);
            std::vector<std::vector<int>> v_adj(piece.vertex_count());
            for (int e : horizon)
                if (piece.m_edges[e].start_vertex != piece.m_edges[e].end_vertex) {
                    const int va = piece.m_edges[e].start_vertex, vc = piece.m_edges[e].end_vertex;
                    ++vdeg[va], ++vdeg[vc];
                    v_adj[va].push_back(e), v_adj[vc].push_back(e);
                }
            bool single_loop = std::all_of(vdeg.begin(), vdeg.end(), [](int d) { return d == 0 || d == 2; });
            if (single_loop && horizon.size() > 1) {
                std::vector<bool> seen(piece.edge_count(), false);
                std::vector<int> q{horizon[0]};
                seen[horizon[0]] = true;
                for (size_t i = 0; i < q.size(); ++i)
                    for (int v : {piece.m_edges[q[i]].start_vertex, piece.m_edges[q[i]].end_vertex})
                        for (int nb : v_adj[v])
                            if (!seen[nb])
                                seen[nb] = true, q.push_back(nb);
                single_loop = q.size() == horizon.size();
            }
            if (single_loop) {
                try {
                    const std::vector<BRep> sw = sweep(brep_sew::faces(piece, leading));
                    const int n_lead = static_cast<int>(leading.size());
                    bool valid_spans = !sw.empty();
                    for (const BRep& body : sw)
                        valid_spans = valid_spans && body.face_count() > 2 * n_lead;
                    if (valid_spans) {
                        std::vector<int> trailing;
                        for (int f = 0; f < piece.face_count(); ++f)
                            if (!is_lead[f])
                                trailing.push_back(f);
                        std::vector<std::vector<int>> kept(sw.size());
                        bool clear = true;
                        for (size_t k = 0; k < sw.size(); ++k) {
                            const bool last_span = k + 1 == sw.size();
                            for (int f = 0; f < sw[k].face_count(); ++f)
                                if (f >= 2 * n_lead || (last_span && (f % 2 == 1)))
                                    kept[k].push_back(f);
                            const auto test_pt = [&](const Point& c) {
                                if (!clear)
                                    return;
                                if (c[0] <= pm_lo[0] + skin || c[0] >= pm_hi[0] - skin || c[1] <= pm_lo[1] + skin || c[1] >= pm_hi[1] - skin
                                    || c[2] <= pm_lo[2] + skin || c[2] >= pm_hi[2] - skin)
                                    return;
                                if (std::get<2>(Closest::mesh_point(piece_mesh, c)) > skin && bop::winding(piece_mesh, c) > 0.5)
                                    clear = false;
                            };
                            bool need_meshes = false;
                            for (int f : kept[k]) {
                                const Surface& sf = sw[k].m_surfaces[sw[k].m_faces[f].surface_index];
                                if (f >= 2 * n_lead && sf.kind() == Surface::Kind::Nurbs && sw[k].m_faces[f].wires.size() == 1) {
                                    const auto [u0, u1] = sf.domain(0);
                                    const auto [v0, v1] = sf.domain(1);
                                    for (int iu = 0; iu < 8 && clear; ++iu)
                                        for (int iv = 0; iv < 8 && clear; ++iv)
                                            test_pt(sf.point_at(u0 + (u1 - u0) * (iu + 0.5) / 8.0, v0 + (v1 - v0) * (iv + 0.5) / 8.0));
                                } else {
                                    need_meshes = true;
                                }
                            }
                            if (need_meshes && clear) {
                                const std::vector<Mesh> sw_meshes = sw[k].face_meshes();
                                for (int f : kept[k]) {
                                    const Surface& sf = sw[k].m_surfaces[sw[k].m_faces[f].surface_index];
                                    if (f >= 2 * n_lead && sf.kind() == Surface::Kind::Nurbs && sw[k].m_faces[f].wires.size() == 1)
                                        continue;
                                    const auto [pts, tris] = sw_meshes[f].to_vertices_and_faces();
                                    for (size_t ti = 0; ti < tris.size() && clear; ti += std::max<size_t>(1, tris.size() / 64)) {
                                        const auto& tr = tris[ti];
                                        if (tr.size() >= 3)
                                            test_pt(pts[tr[0]] + ((pts[tr[1]] - pts[tr[0]]) + (pts[tr[2]] - pts[tr[0]])) * (1.0 / 3.0));
                                    }
                                }
                            }
                        }
                        double sew_tol = tolerance;
                        for (int e : horizon)
                            sew_tol = std::max(sew_tol, piece.m_edges[e].tolerance);
                        if (clear) {
                            std::vector<std::pair<const BRep*, std::vector<int>>> items{{&piece, std::move(trailing)}};
                            for (size_t k = 0; k < sw.size(); ++k)
                                items.push_back({&sw[k], std::move(kept[k])});
                            return sew_sheets_outward(std::move(items), sew_tol);
                        }
                    }
                } catch (const std::exception&) {
                }
            }
        }
    }
    if (for_screw)
        throw std::runtime_error("What a concave contact of the solid sweeps under a screw sinks into the solid");
    if (sewn_only)
        throw std::runtime_error("sewn shell declined");

    const auto unite = [&](BRep& target, const BRep& swept) {
        check_ok(swept.name != "screw", "What a concave contact of the solid sweeps under a screw sinks into the solid");
        bop::Report report;
        target = bop::apply(target, swept, bop::Operation::Union, fuzzy, &report);
        check_ok(report.failure.empty(), ("What a face sweeps could not be united with the solid: " + report.failure).c_str());
    };

    std::vector<std::vector<int>> by_edge(piece.edge_count());
    const auto each_edge = [&](int f, const std::function<void(int)>& visit) {
        for (const BRepRef& wr : piece.m_faces[f].wires)
            for (const BRepRef& er : piece.m_wires[wr.index].edges)
                if (!piece.m_edges[er.index].degenerated)
                    visit(er.index);
    };
    for (int f : leading)
        each_edge(f, [&](int e) { by_edge[e].push_back(f); });

    if (whole_turn_sweep && !leading.empty()) {
        const auto run_whole = [&](bool per_face) {
            BRep result;
            bool has = false;
            const auto add_sheet = [&](const BRep& sheet) {
                BRep sw = whole_turn_sweep(sheet);
                if (!has) {
                    result = std::move(sw);
                    has = true;
                } else {
                    unite(result, sw);
                }
            };
            if (per_face) {
                for (int f : leading)
                    add_sheet(brep_sew::faces(piece, {f}));
            } else {
                std::vector<bool> taken(piece.face_count(), false);
                for (int start : leading) {
                    if (taken[start])
                        continue;
                    std::vector<int> comp{start};
                    taken[start] = true;
                    for (size_t q = 0; q < comp.size(); ++q)
                        each_edge(comp[q], [&](int e) {
                            for (int nb : by_edge[e])
                                if (!taken[nb]) {
                                    taken[nb] = true;
                                    comp.push_back(nb);
                                }
                        });
                    std::vector<int> uses(piece.edge_count(), 0), degree(piece.vertex_count(), 0);
                    for (int f : comp)
                        each_edge(f, [&](int e) { ++uses[e]; });
                    for (int e = 0; e < piece.edge_count(); ++e)
                        if (uses[e] == 1 && piece.m_edges[e].start_vertex != piece.m_edges[e].end_vertex) {
                            ++degree[piece.m_edges[e].start_vertex];
                            ++degree[piece.m_edges[e].end_vertex];
                        }
                    if (std::all_of(degree.begin(), degree.end(), [](int d) { return d == 0 || d == 2; })) {
                        try {
                            add_sheet(brep_sew::faces(piece, comp));
                            continue;
                        } catch (const std::exception&) {
                        }
                    }
                    for (int f : comp)
                        add_sheet(brep_sew::faces(piece, {f}));
                }
            }
            check_ok(has, "No leading face was swept");
            brep_make::checked(result, "The swept solid");
            return result;
        };
        try {
            return run_whole(false);
        } catch (const std::exception&) {
            try {
                return run_whole(true);
            } catch (const std::exception&) {
            }
        }
    }

    const auto run_assemble = [&](bool per_face) {
        BRep result = piece;
        if (per_face) {
            for (int f : leading)
                for (const BRep& swept : sweep(brep_sew::faces(piece, {f})))
                    unite(result, swept);
        } else {
            std::vector<bool> taken(piece.face_count(), false);
            for (int start : leading) {
                if (taken[start])
                    continue;
                std::vector<int> comp{start};
                taken[start] = true;
                for (size_t q = 0; q < comp.size(); ++q)
                    each_edge(comp[q], [&](int e) {
                        for (int nb : by_edge[e])
                            if (!taken[nb]) {
                                taken[nb] = true;
                                comp.push_back(nb);
                            }
                    });
                std::vector<int> uses(piece.edge_count(), 0), degree(piece.vertex_count(), 0);
                for (int f : comp)
                    each_edge(f, [&](int e) { ++uses[e]; });
                for (int e = 0; e < piece.edge_count(); ++e)
                    if (uses[e] == 1 && piece.m_edges[e].start_vertex != piece.m_edges[e].end_vertex) {
                        ++degree[piece.m_edges[e].start_vertex];
                        ++degree[piece.m_edges[e].end_vertex];
                    }
                if (std::all_of(degree.begin(), degree.end(), [](int d) { return d == 0 || d == 2; })) {
                    for (const BRep& swept : sweep(brep_sew::faces(piece, comp)))
                        unite(result, swept);
                } else {
                    for (int f : comp)
                        for (const BRep& swept : sweep(brep_sew::faces(piece, {f})))
                            unite(result, swept);
                }
            }
        }
        brep_make::checked(result, "The swept solid");
        return result;
    };

    if (!convex_horizon)
        return run_assemble(true);
    try {
        return run_assemble(false);
    } catch (const std::runtime_error&) {
        return run_assemble(true);
    }
}

} // namespace laika_cpp::brep_sweep::contour_detail
