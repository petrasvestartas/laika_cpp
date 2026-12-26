#include "file_step_internal.h"
#include "brep_check.h"
#include "brep_measure.h"
#include "closest.h"
#include "curve_self_intersection.h"
#include "curve_surface_intersection.h"
#include "fmt/core.h"
#include "nurbs_coincidence.h"
#include "nurbs_hermite.h"
#include "nurbs_offset.h"
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <vector>

namespace laika_cpp::file_step {

// ═══════════════════════════════════════════════════════════════════════════
// UV loop bounds, periods, and seam chaining
// ═══════════════════════════════════════════════════════════════════════════

/// Return (umin, umax, vmin, vmax) bounding box over UV samples of loop lp.
static std::tuple<double, double, double, double> loop_bounds(const Loop& lp) {
    double umin = 1e300;
    double umax = -1e300;
    double vmin = 1e300;
    double vmax = -1e300;

    for (const LoopEdge& le : lp.edges) {
        for (const Point& p : le.uv) {
            umin = std::min(umin, p[0]);
            umax = std::max(umax, p[0]);
            vmin = std::min(vmin, p[1]);
            vmax = std::max(vmax, p[1]);
        }
    }

    return {umin, umax, vmin, vmax};
}

/// Return (umin, umax, vmin, vmax) bounding box across all sampled loops.
std::tuple<double, double, double, double> loops_bounds(const std::vector<Loop>& loops) {
    double umin = 1e300;
    double umax = -1e300;
    double vmin = 1e300;
    double vmax = -1e300;

    for (const Loop& lp : loops) {
        double u0 = 0.0;
        double u1 = 0.0;
        double v0 = 0.0;
        double v1 = 0.0;
        std::tie(u0, u1, v0, v1) = loop_bounds(lp);
        umin = std::min(umin, u0);
        umax = std::max(umax, u1);
        vmin = std::min(vmin, v0);
        vmax = std::max(vmax, v1);
    }

    return {umin, umax, vmin, vmax};
}

/// Mark largest-area loop as outer boundary when no outer bound was flagged.
void pick_outer_loop(std::vector<Loop>& loops) {
    for (const Loop& l : loops) {
        if (l.is_outer)
            return;
    }

    if (loops.empty())
        return;

    size_t best = 0;
    double best_a = -1.0;
    for (size_t i = 0; i < loops.size(); i++) {
        double u0 = 0.0;
        double u1 = 0.0;
        double v0 = 0.0;
        double v1 = 0.0;
        std::tie(u0, u1, v0, v1) = loop_bounds(loops[i]);

        double a = 0.0;
        if (u1 > u0 && v1 > v0)
            a = (u1 - u0) * (v1 - v0);
        if (a > best_a) {
            best_a = a;
            best = i;
        }
    }

    loops[best].is_outer = true;
}

/// Move outer boundary loop to index 0 of loops.
void outer_first(std::vector<Loop>& loops) {
    std::vector<Loop> ordered;
    for (const Loop& l : loops) {
        if (l.is_outer)
            ordered.push_back(l);
    }

    for (const Loop& l : loops) {
        if (!l.is_outer)
            ordered.push_back(l);
    }

    loops = ordered;
}

/// Return mean U coordinate across all UV samples of loop lp, if non-empty.
static std::optional<double> loop_ucenter(const Loop& lp) {
    double sum = 0.0;
    int cnt = 0;
    for (const LoopEdge& le : lp.edges) {
        for (const Point& p : le.uv) {
            sum += p[0];
            cnt++;
        }
    }

    if (cnt == 0)
        return std::nullopt;

    return sum / cnt;
}

/// Detect UV periods of a projection NURBS surface.
std::pair<double, double> surface_periods(const NurbsSurface& proj_srf) {
    if (!proj_srf.is_valid())
        return {0.0, 0.0};

    double du0 = 0.0;
    double du1 = 0.0;
    double dv0 = 0.0;
    double dv1 = 0.0;
    std::tie(du0, du1) = proj_srf.domain(0);
    std::tie(dv0, dv1) = proj_srf.domain(1);

    const double scale = proj_srf.point_at(du0, dv0).distance(proj_srf.point_at(du1, dv1)) + 1e-9;
    bool closed_u = true;
    bool closed_v = true;

    for (int k = 0; k <= 4; k++) {
        const double fu = du0 + (du1 - du0) * k / 4.0;
        const double fv = dv0 + (dv1 - dv0) * k / 4.0;
        if (proj_srf.point_at(du0, fv).distance(proj_srf.point_at(du1, fv)) > scale * 1e-6)
            closed_u = false;
        if (proj_srf.point_at(fu, dv0).distance(proj_srf.point_at(fu, dv1)) > scale * 1e-6)
            closed_v = false;
    }

    double tau_u = 0.0;
    if (closed_u)
        tau_u = du1 - du0;

    double tau_v = 0.0;
    if (closed_v)
        tau_v = dv1 - dv0;

    return {tau_u, tau_v};
}

/// Return true when parameter axis dir is collapsed at UV point uv on srf.
static bool collapsed_dir(
    const SupportView& srf,
    const Point& uv,
    int dir
) {
    if (!srf.is_valid())
        return false;

    const std::vector<Vector> d = srf.evaluate(uv[0], uv[1], 1);
    if (d.size() != 3)
        return false;

    const std::pair<double, double> dom = srf.domain(dir);
    const double lim = std::max(
        1e-9 * d[1 + dir].magnitude(),
        2e-7 * PI / (dom.second - dom.first)
    );
    return d[2 - dir].magnitude() <= lim;
}

/// Shift UV polyline and 2D pcurve control points of loop edge le by (su, sv).
static void shift_loop_edge(
    LoopEdge& le,
    double su,
    double sv
) {
    if (su == 0.0 && sv == 0.0)
        return;

    for (Point& p : le.uv) {
        p[0] += su;
        p[1] += sv;
    }

    if (!le.pc2d.is_valid())
        return;

    for (int i = 0; i < le.pc2d.cv_count(); ++i) {
        double x = 0.0;
        double y = 0.0;
        double z = 0.0;
        double w = 0.0;
        std::tie(x, y, z, w) = le.pc2d.get_cv_4d(i);
        const bool set_ok = le.pc2d.set_cv_4d(
            i,
            x + su * w,
            y + sv * w,
            z,
            w
        );
        if (!set_ok)
            return;
    }
}

/// Return loop-oriented start UV sample of LoopEdge le.
static Point loop_edge_first_uv(const LoopEdge& le) {
    if (le.reversed)
        return le.uv.back();
    return le.uv.front();
}

/// Return loop-oriented end UV sample of LoopEdge le.
static Point loop_edge_last_uv(const LoopEdge& le) {
    if (le.reversed)
        return le.uv.front();
    return le.uv.back();
}

/// Unwrap periodic UV jumps between consecutive edges around each loop.
void chain_loops(
    std::vector<Loop>& loops,
    const SupportView& srf,
    double tau_u,
    double tau_v
) {
    if (tau_u <= 0.0 && tau_v <= 0.0)
        return;

    for (Loop& lp : loops) {
        Point prev_end(0, 0, 0);
        bool have_prev = false;

        for (LoopEdge& le : lp.edges) {
            if (le.uv.empty())
                continue;

            if (!le.source_pcurve) {
                for (size_t k = 1; k < le.uv.size(); k++) {
                    for (int d = 0; d < 2; d++) {
                        double tau = tau_v;
                        if (d == 0)
                            tau = tau_u;

                        if (collapsed_dir(srf, le.uv[k], d))
                            le.uv[k][d] = le.uv[k - 1][d];
                        else if (tau > 0.0)
                            le.uv[k][d] += tau * std::round((le.uv[k - 1][d] - le.uv[k][d]) / tau);
                    }
                }

                if (le.uv.size() > 1) {
                    for (int d = 0; d < 2; d++) {
                        if (collapsed_dir(srf, le.uv[0], d))
                            le.uv[0][d] = le.uv[1][d];
                    }
                }
            }

            const Point st = loop_edge_first_uv(le);
            double shift[2] = {0.0, 0.0};

            for (int d = 0; d < 2; d++) {
                double tau = tau_v;
                if (d == 0)
                    tau = tau_u;

                if (!have_prev || !(tau > 0.0) ||
                    collapsed_dir(srf, prev_end, d) || collapsed_dir(srf, st, d))
                    continue;

                const double gap = prev_end[d] - st[d];
                const int n = static_cast<int>(std::round(gap / tau));
                if (n == 0)
                    continue;

                if (le.source_pcurve) {
                    if (std::abs(n) != 1 || std::abs(gap - n * tau) > 0.1 * tau)
                        continue;

                    if (srf.nurbs != nullptr) {
                        const double mid = le.pc2d.point_at(le.pc2d.domain_middle())[d] + n * tau;
                        const std::pair<double, double> dom = srf.domain(d);
                        if (mid < dom.first - 1e-6 * tau || mid > dom.second + 1e-6 * tau)
                            continue;
                    }
                }

                shift[d] = n * tau;
            }

            shift_loop_edge(le, shift[0], shift[1]);
            prev_end = loop_edge_last_uv(le);
            have_prev = true;
        }
    }
}

/// Separate paired seam uses lying on the same periodic branch by one period.
void split_seams(
    std::vector<Loop>& loops,
    double tau_u,
    double tau_v,
    const SupportView* support
) {
    for (Loop& lp : loops) {
        const size_t n = lp.edges.size();

        for (size_t i = 0; i < n; i++) {
            for (size_t j = i + 1; j < n; j++) {
                LoopEdge& a = lp.edges[i];
                LoopEdge& b = lp.edges[j];
                if (a.edge_idx != b.edge_idx || a.uv.size() < 2 || b.uv.size() < 2 ||
                    a.source_pcurve || b.source_pcurve)
                    continue;

                const Vector run = loop_edge_last_uv(a) - loop_edge_first_uv(a);
                int fixed = 1;
                if (std::abs(run[0]) <= std::abs(run[1]))
                    fixed = 0;

                double tau = tau_v;
                if (fixed == 0)
                    tau = tau_u;
                if (!(tau > 0.0))
                    continue;

                const double mid_diff = std::abs(
                    a.uv[a.uv.size() / 2][fixed] - b.uv[b.uv.size() / 2][fixed]
                );
                if (mid_diff > 0.5 * tau)
                    continue;

                int shift = 0;
                LoopEdge* moved = nullptr;
                const std::array<std::pair<size_t, size_t>, 2> pairs = {{
                    {i, j},
                    {j, i},
                }};

                for (const std::pair<size_t, size_t>& pr : pairs) {
                    const size_t k = pr.first;
                    const size_t other = pr.second;
                    const LoopEdge& next = lp.edges[(k + 1) % n];
                    const LoopEdge& prev = lp.edges[(k + n - 1) % n];
                    const Point last_k = loop_edge_last_uv(lp.edges[k]);
                    const Point first_k = loop_edge_first_uv(lp.edges[k]);
                    const Point first_next = loop_edge_first_uv(next);
                    const Point last_prev = loop_edge_last_uv(prev);

                    const bool pole_next =
                        support != nullptr &&
                        (collapsed_dir(*support, last_k, fixed) ||
                         collapsed_dir(*support, first_next, fixed));
                    int to_next = 0;
                    if ((k + 1) % n != other && !pole_next) {
                        const double dn = (first_next[fixed] - last_k[fixed]) / tau;
                        to_next = static_cast<int>(std::round(dn));
                    }

                    const bool pole_prev =
                        support != nullptr &&
                        (collapsed_dir(*support, first_k, fixed) ||
                         collapsed_dir(*support, last_prev, fixed));
                    int to_prev = 0;
                    if ((k + n - 1) % n != other && !pole_prev) {
                        const double dp = (last_prev[fixed] - first_k[fixed]) / tau;
                        to_prev = static_cast<int>(std::round(dp));
                    }

                    if (moved == nullptr && (to_next != 0 || to_prev != 0)) {
                        moved = &lp.edges[k];
                        if (to_next != 0)
                            shift = to_next;
                        else
                            shift = to_prev;
                    }
                }

                if (moved == nullptr) {
                    if ((fixed == 0) == (run[1 - fixed] > 0.0))
                        moved = &a;
                    else
                        moved = &b;
                    shift = 1;
                }

                double su = 0.0;
                double sv = 0.0;
                if (fixed == 0)
                    su = shift * tau;
                else
                    sv = shift * tau;
                shift_loop_edge(*moved, su, sv);
            }
        }
    }
}

/// Shift loops by whole periods into the parameter domain of NURBS surface srf.
void domain_loops(
    std::vector<Loop>& loops,
    const NurbsSurface& srf,
    double tau_u,
    double tau_v
) {
    if (!srf.is_valid())
        return;

    double box[4] = {0.0, 0.0, 0.0, 0.0};
    std::tie(box[0], box[1], box[2], box[3]) = loops_bounds(loops);

    for (int d = 0; d < 2; d++) {
        double tau = tau_v;
        if (d == 0)
            tau = tau_u;

        double n = 0.0;
        if (tau > 0.0) {
            const double center = 0.5 * (box[2 * d] + box[2 * d + 1]);
            n = std::floor((center - srf.domain(d).first) / tau);
        }

        double su = 0.0;
        double sv = 0.0;
        if (d == 0)
            su = -n * tau;
        else
            sv = -n * tau;

        for (Loop& lp : loops) {
            for (LoopEdge& le : lp.edges)
                shift_loop_edge(le, su, sv);
        }
    }
}

/// Split closed NURBS surface srf at m along axis d and re-join across period tau.
static NurbsSurface seam_moved(
    const NurbsSurface& srf,
    int d,
    double m,
    double tau
) {
    const std::pair<NurbsSurface, NurbsSurface> parts = srf.split(d, m);
    const NurbsSurface& left = parts.first;
    const NurbsSurface& right = parts.second;
    if (!left.is_valid() || !right.is_valid())
        return NurbsSurface();

    const int nr = right.cv_count(d);
    const int n = nr + left.cv_count(d) - 1;
    const int across = srf.cv_count(1 - d);
    int cv_u = across;
    int cv_v = n;
    if (d == 0) {
        cv_u = n;
        cv_v = across;
    }

    NurbsSurface out(
        3,
        srf.is_rational(),
        srf.order(0),
        srf.order(1),
        cv_u,
        cv_v
    );
    out.m_nurbsknot[1 - d] = srf.m_nurbsknot[1 - d];
    out.m_nurbsknot[d] = right.m_nurbsknot[d];

    for (size_t i = srf.order(d) - 1; i < left.m_nurbsknot[d].size(); i++)
        out.m_nurbsknot[d].push_back(left.m_nurbsknot[d][i] + tau);

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < across; j++) {
            const NurbsSurface* from_ptr = &left;
            int k = i - nr + 1;
            if (i < nr) {
                from_ptr = &right;
                k = i;
            }

            int fu = j;
            int fv = k;
            if (d == 0) {
                fu = k;
                fv = j;
            }

            double c[4] = {0.0, 0.0, 0.0, 0.0};
            const bool got_from = from_ptr->get_cv_4d(
                fu,
                fv,
                c[0],
                c[1],
                c[2],
                c[3]
            );
            if (!got_from)
                return NurbsSurface();

            if (i == nr - 1) {
                int lu = j;
                int lv = 0;
                if (d == 0) {
                    lu = 0;
                    lv = j;
                }

                double e[4] = {0.0, 0.0, 0.0, 0.0};
                const bool got_left = left.get_cv_4d(
                    lu,
                    lv,
                    e[0],
                    e[1],
                    e[2],
                    e[3]
                );
                if (!got_left || std::abs(c[3] - e[3]) > 1e-9 * std::abs(c[3]))
                    return NurbsSurface();

                for (int q = 0; q < 3; q++)
                    c[q] = 0.5 * (c[q] + e[q]);
            }

            int ou = j;
            int ov = i;
            if (d == 0) {
                ou = i;
                ov = j;
            }

            const bool set_ok = out.set_cv_4d(
                ou,
                ov,
                c[0],
                c[1],
                c[2],
                c[3]
            );
            if (!set_ok)
                return NurbsSurface();
        }
    }

    if (!out.is_valid())
        return NurbsSurface();

    return out;
}

/// Shift inner hole loops by whole U periods inside the outer loop span.
void center_inner_loops(std::vector<Loop>& loops, double tau_u) {
    if (tau_u <= 0.0)
        return;

    std::optional<double> outer;
    for (const Loop& lp : loops) {
        if (!lp.is_outer)
            continue;

        double lo = 1e300;
        double hi = -1e300;
        for (const LoopEdge& le : lp.edges) {
            for (const Point& p : le.uv) {
                lo = std::min(lo, p[0]);
                hi = std::max(hi, p[0]);
            }
        }

        if (lo <= hi)
            outer = 0.5 * (lo + hi);
        break;
    }

    if (!outer)
        return;

    for (Loop& lp : loops) {
        if (lp.is_outer)
            continue;

        const std::optional<double> center = loop_ucenter(lp);
        if (!center)
            continue;

        const int n = static_cast<int>(std::round((*outer - *center) / tau_u));
        for (LoopEdge& le : lp.edges)
            shift_loop_edge(le, n * tau_u, 0.0);
    }
}

/// Convert LoopEdge list of loop lp into PendingEdge records.
std::vector<PendingEdge> pending_of(const Loop& lp) {
    std::vector<PendingEdge> pl;
    for (const LoopEdge& le : lp.edges) {
        NurbsCurve crv2d = le.pc2d;
        if (le.reversed && !crv2d.reverse())
            throw std::runtime_error("STEP pcurve could not be reversed");

        pl.push_back({le.edge_idx, le.reversed, crv2d, le.pc2d});
    }

    return pl;
}

/// Project sampled 3D curve points onto UV coordinates of proj or proj_srf.
std::vector<Point> uv_of_samples(
    const Proj& proj,
    const NurbsSurface& proj_srf,
    const std::vector<Point>& samples
) {
    std::vector<Point> uv;
    if (proj.kind != 0) {
        for (const Point& s : samples) {
            double u = 0.0;
            double v = 0.0;
            std::tie(u, v) = project(proj, s);
            uv.emplace_back(u, v, 0.0);
        }

        return uv;
    }

    if (!proj_srf.is_valid() || samples.empty())
        return {Point(0, 0, 0), Point(1, 0, 0)};

    double du0 = 0.0;
    double du1 = 0.0;
    double dv0 = 0.0;
    double dv1 = 0.0;
    std::tie(du0, du1) = proj_srf.domain(0);
    std::tie(dv0, dv1) = proj_srf.domain(1);

    const double wu = (du1 - du0) * 0.1;
    const double wv = (dv1 - dv0) * 0.1;
    double d_ref = 0.0;
    double pu = 0.0;
    double pv = 0.0;
    const SupportView sv(proj_srf);

    for (size_t k = 0; k < samples.size(); k++) {
        double u = 0.0;
        double v = 0.0;
        double d = 0.0;

        if (k == 0) {
            std::tie(u, v, d) = Closest::surface_point(proj_srf, samples[k]);
            d_ref = d;
        } else {
            const bool pole_u = k == 1 && collapsed_dir(sv, uv[0], 0);
            const bool pole_v = k == 1 && collapsed_dir(sv, uv[0], 1);
            double u_lo = pu - wu;
            double u_hi = pu + wu;
            if (pole_u) {
                u_lo = du0;
                u_hi = du1;
            }

            double v_lo = pv - wv;
            double v_hi = pv + wv;
            if (pole_v) {
                v_lo = dv0;
                v_hi = dv1;
            }

            std::tie(u, v, d) = Closest::surface_point(
                proj_srf,
                samples[k],
                u_lo,
                u_hi,
                v_lo,
                v_hi
            );

            if (d > 10.0 * d_ref + 1e-9) {
                double ug = 0.0;
                double vg = 0.0;
                double dg = 0.0;
                std::tie(ug, vg, dg) = Closest::surface_point(proj_srf, samples[k]);
                if (dg < 0.5 * d) {
                    u = ug;
                    v = vg;
                    d = dg;
                }
            }
        }

        uv.emplace_back(u, v, 0.0);
        pu = u;
        pv = v;
    }

    if (uv.size() > 1) {
        for (int dir = 0; dir < 2; dir++) {
            if (collapsed_dir(sv, uv.front(), dir))
                uv.front()[dir] = uv[1][dir];
            if (collapsed_dir(sv, uv.back(), dir))
                uv.back()[dir] = uv[uv.size() - 2][dir];
        }
    }

    return uv;
}

// ═══════════════════════════════════════════════════════════════════════════
// Analytic chart poles, windows, and preimage unwrapping
// ═══════════════════════════════════════════════════════════════════════════

/// Map analytic surface parameters p into rational quarter-arc chart window w.
static Point chart_point(
    const AnFace& an,
    const Window& w,
    const Point& p
) {
    double v_chart = p[1];
    if (an.kind == 4 || an.kind == 5)
        v_chart = chart_u_of_angle(p[1], w.sv0);

    return Point(chart_u_of_angle(p[0], w.su0), v_chart, 0.0);
}

/// Evaluate analytic surface an at rational chart point q within window w.
Point chart_eval(
    const AnFace& an,
    const Window& w,
    const Point& q
) {
    double t = q[1];
    if (an.kind == 4 || an.kind == 5)
        t = angle_of_chart_u(q[1], w.sv0);

    return an_eval(an, angle_of_chart_u(q[0], w.su0), t);
}

/// Return twice the signed UV polygon area enclosed by sampled loop lp.
static double loop_area(const Loop& lp) {
    double a = 0.0;
    Point before = loop_edge_last_uv(lp.edges.back());

    for (const LoopEdge& le : lp.edges) {
        for (size_t m = 0; m < le.uv.size(); m++) {
            size_t idx = m;
            if (le.reversed)
                idx = le.uv.size() - 1 - m;

            const Point& p = le.uv[idx];
            a += before[0] * p[1] - p[0] * before[1];
            before = p;
        }
    }

    return a;
}

/// Return true when any edge index appears more than once in loop lp.
static bool seamed(const Loop& lp) {
    for (size_t i = 0; i < lp.edges.size(); ++i) {
        for (size_t j = i + 1; j < lp.edges.size(); ++j) {
            if (lp.edges[i].edge_idx == lp.edges[j].edge_idx)
                return true;
        }
    }

    return false;
}

/// Return true when loop edge le departs from a polar or axial singularity of an.
static bool edge_starts_at_pole(
    const AnFace& an,
    const LoopEdge& le,
    const std::function<bool(const LoopEdge&)>& leaves_pole
) {
    if (leaves_pole(le))
        return true;

    const Point st = loop_edge_first_uv(le);
    return !std::get<2>(an_st_of(an, an_eval(an, st[0], st[1])));
}

/// Align azimuth angles at polar vertices and insert polar lune connectors.
void align_at_poles(
    Loop& lp,
    const AnFace& an,
    bool outer,
    bool fallback_lune,
    const std::function<bool(const LoopEdge&)>& leaves_pole
) {
    const size_t count = lp.edges.size();
    size_t first = 0;
    while (first < count && !edge_starts_at_pole(an, lp.edges[first], leaves_pole))
        first++;

    for (size_t i = 1; first < count && i < count; i++) {
        const size_t k = (first + i) % count;
        const LoopEdge& prev = lp.edges[(k + count - 1) % count];
        double n = 0.0;
        if (!edge_starts_at_pole(an, lp.edges[k], leaves_pole)) {
            const Point prev_end = loop_edge_last_uv(prev);
            const Point cur_start = loop_edge_first_uv(lp.edges[k]);
            n = std::round((prev_end[0] - cur_start[0]) / (2.0 * PI));
        }

        for (Point& p : lp.edges[k].uv)
            p[0] += n * 2.0 * PI;
    }

    size_t last = first;
    for (size_t i = 1; first < count && i < count; i++) {
        const size_t idx = (first + i) % count;
        if (edge_starts_at_pole(an, lp.edges[idx], leaves_pole))
            last = idx;
    }

    bool lune = false;
    if (last != first) {
        const Point st_last = loop_edge_first_uv(lp.edges[last]);
        const Point st_first = loop_edge_first_uv(lp.edges[first]);
        lune = outer || (fallback_lune && std::abs(st_last[1] - st_first[1]) > 0.5 * PI);
    }

    const std::array<double, 2> turns = {2.0 * PI, -4.0 * PI};
    for (double turn : turns) {
        if (lune && loop_area(lp) < 0.0) {
            for (size_t k = last; k != first; k = (k + 1) % count) {
                for (Point& p : lp.edges[k].uv)
                    p[0] += turn;
            }
        }
    }
}

/// Convert analytic loop UV chains into rational quarter-arc chart coordinates.
std::vector<std::vector<Point>> analytic_chains(
    const Loop& lp,
    const AnFace& an,
    const Window& w,
    const std::function<bool(const LoopEdge&)>& leaves_pole
) {
    const double period = 4.0;
    std::vector<std::vector<Point>> chains;

    for (const LoopEdge& le : lp.edges) {
        std::vector<Point> uv;
        for (const Point& p : le.uv)
            uv.push_back(chart_point(an, w, p));

        if (le.reversed)
            std::reverse(uv.begin(), uv.end());

        chains.push_back(uv);
    }

    for (size_t k = 1; lp.projected && k < chains.size(); k++) {
        if (chains[k].empty() || chains[k - 1].empty() ||
            edge_starts_at_pole(an, lp.edges[k], leaves_pole))
            continue;

        const int n = static_cast<int>(
            std::round((chains[k - 1].back()[0] - chains[k].front()[0]) / period)
        );
        int m = 0;
        if (an.kind == 5) {
            m = static_cast<int>(
                std::round((chains[k - 1].back()[1] - chains[k].front()[1]) / period)
            );
        }

        for (Point& p : chains[k]) {
            p[0] += n * period;
            p[1] += m * period;
        }
    }

    return chains;
}

/// Compute rational quarter-arc chart window covering analytic surface loops.
std::optional<Window> analytic_window(const std::vector<Loop>& loops, const AnFace& an) {
    double smin = 0.0;
    double smax = 0.0;
    double tmin = 0.0;
    double tmax = 0.0;
    std::tie(smin, smax, tmin, tmax) = loops_bounds(loops);
    if (smin > smax)
        return std::nullopt;

    Window w;
    w.su0 = static_cast<int>(std::floor(smin / PI_2 + 1e-9));
    w.nsu = std::max(1, static_cast<int>(std::ceil(smax / PI_2 - 1e-9)) - w.su0);
    w.t0 = tmin;
    w.t1 = tmax;
    if (w.nsu > 16)
        return std::nullopt;

    if (an.kind == 4 || an.kind == 5) {
        w.sv0 = static_cast<int>(std::floor(tmin / PI_2 + 1e-9));
        int sv1 = static_cast<int>(std::ceil(tmax / PI_2 - 1e-9));
        if (an.kind == 4) {
            w.sv0 = std::max(w.sv0, -1);
            sv1 = std::min(sv1, 1);
        }

        w.nsv = std::max(1, sv1 - w.sv0);
        if (w.nsv > 16)
            return std::nullopt;

        return w;
    }

    if (tmax - tmin < 1e-12)
        return std::nullopt;

    bool interior = false;
    const double v_eps = 1e-12 * (tmax - tmin);
    for (const Loop& lp : loops) {
        for (const LoopEdge& le : lp.edges) {
            const double hi_end = std::max(le.uv.front()[1], le.uv.back()[1]);
            const double lo_end = std::min(le.uv.front()[1], le.uv.back()[1]);
            for (const Point& p : le.uv) {
                if (p[1] > hi_end + v_eps || p[1] < lo_end - v_eps)
                    interior = true;
            }
        }
    }

    double pad = 0.0;
    if (interior)
        pad = 0.01 * (tmax - tmin);

    double apex = NAN;
    if (an.kind == 3 && std::sin(an.r2) != 0.0)
        apex = -an.radius / std::sin(an.r2);

    w.t0 = tmin - pad;
    if (apex <= tmin && apex > tmin - pad)
        w.t0 = apex;

    w.t1 = tmax + pad;
    if (apex >= tmax && apex < tmax + pad)
        w.t1 = apex;

    return w;
}

/// Return starting unwrapped (s, t) seed for the next edge in analytic loop lp.
static std::tuple<double, double, bool> st_start(
    const AnFace& an,
    const Loop& lp,
    const std::vector<Point>& ordered
) {
    if (!lp.edges.empty() && !lp.edges.back().uv.empty()) {
        const Point q = loop_edge_last_uv(lp.edges.back());
        return {q[0], q[1], true};
    }

    for (size_t k = 0; k < ordered.size(); k++) {
        double s = 0.0;
        double t = 0.0;
        bool ok = false;
        std::tie(s, t, ok) = an_st_of(an, ordered[k]);
        if (ok)
            return {s, t, true};
    }

    return {0.0, 0.0, false};
}

/// Unwrap analytic (s, t) coordinates continuously along 3D curve samples ordered.
static std::vector<Point> st_unwrapped(
    const AnFace& an,
    const std::vector<Point>& ordered,
    double ps,
    double pt,
    bool have_prev
) {
    std::vector<Point> st;
    for (size_t k = 0; k < ordered.size(); k++) {
        double s = 0.0;
        double t = 0.0;
        bool ok = false;
        std::tie(s, t, ok) = an_st_of(an, ordered[k]);

        if (!ok && (k > 0 || have_prev)) {
            if (k > 0)
                s = st.back()[0];
            else
                s = ps;
        }

        double rs = s;
        if (k > 0)
            rs = st.back()[0];
        else if (have_prev)
            rs = ps;
        s -= 2.0 * PI * std::round((s - rs) / (2.0 * PI));

        if (an.kind == 5) {
            double rt = t;
            if (k > 0)
                rt = st.back()[1];
            else if (have_prev)
                rt = pt;
            t -= 2.0 * PI * std::round((t - rt) / (2.0 * PI));
        }

        st.emplace_back(s, t, 0.0);
    }

    return st;
}

// ═══════════════════════════════════════════════════════════════════════════
// Hermite pcurve fitting and Newton UV solvers
// ═══════════════════════════════════════════════════════════════════════════

/// Solve 2x2 normal equations of first partials s for 3D right-hand vector r.
static Vector solve_uv_normal_eq(
    const std::array<xyz, 6>& s,
    double a,
    double b,
    double d,
    double det,
    const xyz& r
) {
    const double u_comp = (d * s[3].dot(r) - b * s[1].dot(r)) / det;
    const double v_comp = (a * s[1].dot(r) - b * s[3].dot(r)) / det;
    return Vector(u_comp, v_comp, 0.0);
}

/// Compute first and second UV preimage derivatives (d1, d2) from curve and surface jets.
static bool uv_jets(
    const NurbsCurve& world,
    const SupportView& srf,
    double t,
    const Point& uv,
    Vector& d1,
    Vector& d2
) {
    std::array<xyz, 3> c;
    std::array<xyz, 6> s;
    const bool got_srf = srf.jet(
        uv[0],
        uv[1],
        2,
        s
    );
    if (!world.jet(t, 2, c) || !got_srf)
        return false;

    const double a = s[3].dot(s[3]);
    const double b = s[3].dot(s[1]);
    const double d = s[1].dot(s[1]);
    const double det = a * d - b * b;
    if (!(det > 1e-20 * a * d))
        return false;

    d1 = solve_uv_normal_eq(
        s,
        a,
        b,
        d,
        det,
        c[1]
    );
    const xyz accel =
        c[2] -
        s[5] * (d1[0] * d1[0]) -
        s[4] * (2.0 * d1[0] * d1[1]) -
        s[2] * (d1[1] * d1[1]);
    d2 = solve_uv_normal_eq(
        s,
        a,
        b,
        d,
        det,
        accel
    );

    return std::isfinite(d1[0] + d1[1] + d2[0] + d2[1]);
}

/// Evaluate quintic Bezier-Hermite span s at normalized fraction f in [0, 1].
static Point quintic_at(const nurbs_hermite::QuinticSpan& s, double f) {
    const double h = s.last - s.first;
    std::array<Point, 6> c = {
        s.start,
        s.start + s.start_derivative * (h / 5),
        s.start + s.start_derivative * (2 * h / 5) + s.start_second * (h * h / 20),
        s.end - s.end_derivative * (2 * h / 5) + s.end_second * (h * h / 20),
        s.end - s.end_derivative * (h / 5),
        s.end,
    };

    for (int level = 5; level > 0; level--) {
        for (int k = 0; k < level; k++)
            c[k] = c[k] + (c[k + 1] - c[k]) * f;
    }

    return c[0];
}

/// Concatenate two compatible NURBS curves end-to-end into one curve.
NurbsCurve joined(const NurbsCurve& a, const NurbsCurve& b) {
    const int p = a.degree();
    const int na = a.cv_count();
    const int nb = b.cv_count();
    NurbsCurve c(
        3,
        a.is_rational() || b.is_rational(),
        p + 1,
        na + nb - 1
    );
    if (b.degree() != p || !(b.weight(0) > 0.0))
        return NurbsCurve();

    c.m_nurbsknot = a.m_nurbsknot;
    for (size_t k = p; k < b.m_nurbsknot.size(); k++)
        c.m_nurbsknot.push_back(b.m_nurbsknot[k] - b.domain_start() + a.domain_end());

    const double scale = a.weight(na - 1) / b.weight(0);
    for (int i = 0; i < na + nb - 1; i++) {
        double x = 0.0;
        double y = 0.0;
        double z = 0.0;
        double w = 0.0;
        double f = 1.0;
        if (i < na) {
            std::tie(x, y, z, w) = a.get_cv_4d(i);
        } else {
            std::tie(x, y, z, w) = b.get_cv_4d(i - na + 1);
            f = scale;
        }

        const bool set_ok = c.set_cv_4d(
            i,
            x * f,
            y * f,
            z * f,
            w * f
        );
        if (!set_ok)
            return NurbsCurve();
    }

    if (!c.is_valid())
        return NurbsCurve();

    return c;
}

/// Trim self-overlapping loop artifact off projected curve c between vs and ve.
bool remove_loop(
    NurbsCurve& c,
    const Proj& proj,
    const Point& vs,
    const Point& ve,
    double tol
) {
    if (c.is_rational() || c.cv_count() < 4)
        return false;

    const int p = c.degree();
    double slope = 0.0;
    for (int i = 1; i < c.cv_count(); i++) {
        const Point a = c.get_cv(i - 1);
        const Point b = c.get_cv(i);
        const double l1 = std::abs(b[0] - a[0]) + std::abs(b[1] - a[1]) + std::abs(b[2] - a[2]);
        const double dk = c.m_nurbsknot[i + p - 1] - c.m_nurbsknot[i - 1];
        slope = std::max(slope, l1 / dk);
    }

    double reach = tol;
    double a = 0.0;
    double b = 0.0;
    const NurbsCurve projected = exact_pcurve(proj, c);
    for (const curve_intersection::Hit& hit :
         curve_self_intersection::intersect(projected, 1e-10).points) {
        const Point x = c.point_at(hit.a);
        const double d = std::min(x.distance(vs), x.distance(ve));
        if (d > reach) {
            reach = d;
            a = std::min(hit.a, hit.b);
            b = std::max(hit.a, hit.b);
        }
    }

    const double dt = 0.1 * std::min(1.0, 1.001 * reach) / (p * slope);
    const double t1 = a - dt;
    const double t2 = b + dt;
    if (!(a < b && t1 > c.domain_start() && t2 < c.domain_end()))
        return false;

    NurbsCurve first = c;
    NurbsCurve last = c;
    NurbsCurve bridge = NurbsCurve::create(false, 1, {c.point_at(t1), c.point_at(t2)});
    if (!first.trim(c.domain_start(), t1) || !last.trim(t2, c.domain_end()) ||
        !bridge.increase_degree(p) || !bridge.set_domain(t1, t2))
        return false;

    const NurbsCurve cut = joined(joined(first, bridge), last);
    if (cut.is_valid())
        c = cut;

    return cut.is_valid();
}

/// Adaptive iso-line and quintic Hermite 2D pcurve fitter over a SupportView.
struct PcurveFitter {
    const NurbsCurve& world; // 3D edge curve.
    const SupportView& srf; // Target surface support view.
    const std::function<Point(const Point&, const Point&)>& pre; // UV preimage solver.
    Point first; // Clamped start 3D point.
    Point last; // Clamped end 3D point.
    double tol = 0.0; // Fitting tolerance.
    double a = 0.0; // World curve start parameter.
    double b = 0.0; // World curve end parameter.
    std::vector<Point> track; // Continuation-swept UV seed track.
    std::vector<nurbs_hermite::QuinticSpan> spans; // Collected quintic Hermite spans.
    double far = 0.0; // Maximum 3D distance of curve from surface.
    double fit_err = 0.0; // Accumulated quintic fitting error.

    /// Interpolate guess along guesses at parameter t and refine UV preimage of p.
    Point near(
        const Point& p,
        const std::vector<Point>& guesses,
        double t
    ) const {
        const double f = std::clamp((t - a) / (b - a), 0.0, 1.0) * (guesses.size() - 1);
        const size_t i = std::min(static_cast<size_t>(f), guesses.size() - 2);
        return pre(p, guesses[i] + (guesses[i + 1] - guesses[i]) * (f - i));
    }

    /// Return 3D target point at track index k, clamping endpoints to first and last.
    Point target(size_t k) const {
        if (k == 0)
            return first;
        if (k + 1 == track.size())
            return last;
        return world.point_at(a + (b - a) * k / (track.size() - 1));
    }

    /// Sweep seed guesses forward and backward by continuation to build UV track.
    void build_seed_track(const std::vector<Point>& seeds) {
        track.resize(2 * seeds.size() - 1);
        std::vector<double> gaps(track.size());

        for (size_t k = 0; k < track.size(); k++) {
            const double t = a + (b - a) * k / (track.size() - 1);
            const Point p = target(k);
            if (k == 0)
                track[k] = near(p, seeds, t);
            else
                track[k] = pre(p, track[k - 1]);

            gaps[k] = Point(srf.point(track[k][0], track[k][1])).distance(p);
            if (k > 0 && gaps[k] > tol + 2.0 * gaps[k - 1]) {
                const Point other = near(p, seeds, t);
                const double h = Point(srf.point(other[0], other[1])).distance(p);
                if (h < gaps[k]) {
                    track[k] = other;
                    gaps[k] = h;
                }
            }
        }

        for (size_t k = track.size(); k-- > 0;) {
            if (k + 1 == track.size() || gaps[k] > tol + 2.0 * gaps[k + 1]) {
                const Point p = target(k);
                Point other;
                if (k + 1 == track.size())
                    other = near(p, seeds, b);
                else
                    other = pre(p, track[k + 1]);

                const double h = Point(srf.point(other[0], other[1])).distance(p);
                if (h < gaps[k]) {
                    track[k] = other;
                    gaps[k] = h;
                }
            }
        }
    }

    /// Evaluate UV preimage at world parameter t seeded from swept track.
    Point value(double t) const {
        Point p = world.point_at(t);
        if (t == a)
            p = first;
        else if (t == b)
            p = last;

        return near(p, track, t);
    }

    /// Solve Illinois regula-falsi root where preimage coordinate dir crosses surface knot.
    double solve_knot_crossing(
        double t0,
        double t1,
        double f0,
        double f1,
        int dir,
        double knot
    ) const {
        double lo = t0;
        double hi = t1;
        double flo = f0;
        double fhi = f1;
        double m = lo;
        int side = 0;

        for (int it = 0; it < 60 && hi - lo > (b - a) * 1e-14; it++) {
            m = lo + (hi - lo) * flo / (flo - fhi);
            const double fm = value(m)[dir] - knot;
            if (std::abs(fm) <= 1e-14 * (1.0 + std::abs(knot)))
                break;

            if (fm * flo > 0.0) {
                lo = m;
                flo = fm;
                if (side == -1)
                    fhi *= 0.5;
                side = -1;
            } else {
                hi = m;
                fhi = fm;
                if (side == 1)
                    flo *= 0.5;
                side = 1;
            }
        }

        return m;
    }

    /// Collect curve knot breaks and surface knot-line crossings sorted and deduplicated.
    std::vector<double> collect_breaks() const {
        std::vector<double> breaks = world.get_span_vector();
        const std::vector<double> lines[2] = {
            srf.get_span_vector(0),
            srf.get_span_vector(1),
        };
        const int samples = std::clamp(256 / static_cast<int>(breaks.size()), 2, 16);

        for (size_t i = 1, n = breaks.size(); i < n; i++) {
            double t0 = breaks[i - 1];
            Point p0 = value(t0);

            for (int k = 1; k <= samples; k++) {
                const double t1 = breaks[i - 1] + (breaks[i] - breaks[i - 1]) * k / samples;
                const Point p1 = value(t1);

                for (int dir = 0; dir < 2; dir++) {
                    for (double knot : lines[dir]) {
                        const double flo = p0[dir] - knot;
                        const double fhi = p1[dir] - knot;
                        if (!(flo * fhi < 0.0))
                            continue;

                        breaks.push_back(solve_knot_crossing(
                            t0,
                            t1,
                            flo,
                            fhi,
                            dir,
                            knot
                        ));
                    }
                }

                t0 = t1;
                p0 = p1;
            }
        }

        std::sort(breaks.begin(), breaks.end());
        std::vector<double> dedup;
        for (double br : breaks) {
            if (dedup.empty() || br - dedup.back() > (b - a) * 1e-5)
                dedup.push_back(br);
        }
        dedup.back() = b;
        return dedup;
    }

    /// Extrapolate collapsed polar coordinate at start and end break points of at.
    void extrapolate_pole_endpoints(
        const std::vector<double>& breaks,
        std::vector<Point>& at
    ) const {
        const std::array<Point*, 2> ends = {&at.front(), &at.back()};
        const double least = (b - a) * 1e-7;

        for (Point* end : ends) {
            const bool front = end == &at.front();
            Point ref_pt = last;
            double adj_span = b - breaks[breaks.size() - 2];
            if (front) {
                ref_pt = first;
                adj_span = breaks[1] - a;
            }

            const double beside = Point(srf.point((*end)[0], (*end)[1])).distance(ref_pt);
            const double step = std::min(beside * 1e7, 0.375) * adj_span;

            for (int dir = 0; dir < 2; dir++) {
                if (!collapsed_dir(srf, *end, dir))
                    continue;

                if (step <= least) {
                    double t_near = b - least;
                    if (front)
                        t_near = a + least;
                    (*end)[dir] = value(t_near)[dir];
                } else {
                    double t1 = b - step;
                    double t2 = b - 2.0 * step;
                    if (front) {
                        t1 = a + step;
                        t2 = a + 2.0 * step;
                    }
                    (*end)[dir] = 2.0 * value(t1)[dir] - value(t2)[dir];
                }
            }
        }
    }

    /// Measure max 3D deviation of candidate 2D curve pc on parameter span [t0, t1].
    double span_deviation(
        const NurbsCurve& pc,
        double t0,
        double t1
    ) const {
        double e = 0.0;
        for (int k = 1; k < 8; k++) {
            const double tk = t0 + (t1 - t0) * k / 8.0;
            const Point q = pc.point_at(tk);
            e = std::max(e, Point(srf.point(q[0], q[1])).distance(world.point_at(tk)));
        }

        return e;
    }

    /// Fit exact rational linear iso-curve when one UV coordinate stays constant.
    std::optional<NurbsCurve> try_iso_pcurve(
        const std::vector<double>& breaks,
        const std::vector<Point>& at,
        const std::vector<Point>& mid,
        double off,
        double& error_out
    ) const {
        for (int fixed = 0; fixed < 2; fixed++) {
            const int moving = 1 - fixed;
            const double c = at[0][fixed];
            bool iso = true;

            const std::array<const std::vector<Point>*, 2> point_sets = {&at, &mid};
            for (const std::vector<Point>* points : point_sets) {
                for (const Point& p : *points)
                    iso = iso && std::abs(p[fixed] - c) <= 1e-13 * (1.0 + std::abs(c));
            }

            NurbsCurve pc(
                3,
                true,
                2,
                static_cast<int>(breaks.size())
            );
            pc.m_nurbsknot = breaks;
            double w = 1.0;

            for (size_t i = 0; iso && i < breaks.size(); i++) {
                if (i > 0) {
                    const double num = mid[i - 1][moving] - at[i - 1][moving];
                    const double den = at[i][moving] - mid[i - 1][moving];
                    w *= num / den;
                }

                Point q = at[i];
                q[fixed] = c;
                iso = w > 0.0 && std::isfinite(w) &&
                      pc.set_cv_4d(
                          static_cast<int>(i),
                          q[0] * w,
                          q[1] * w,
                          0.0,
                          w
                      );
            }

            error_out = 0.0;
            for (size_t i = 1; iso && i < breaks.size(); i++)
                error_out = std::max(error_out, span_deviation(pc, breaks[i - 1], breaks[i]));

            if (iso && pc.is_valid() && error_out <= off + tol / 64.0)
                return pc;
        }

        return std::nullopt;
    }

    /// Evaluate one-sided first and second UV derivatives at t directed along step h.
    bool eval_jets(
        double t,
        double h,
        Vector& d1,
        Vector& d2
    ) const {
        const double inside = t + h * 1e-9;
        const Point p = value(inside);
        if (Point(srf.point(p[0], p[1])).distance(world.point_at(inside)) <= tol * 1e-3) {
            const bool exact_jets = uv_jets(
                world,
                srf,
                inside,
                p,
                d1,
                d2
            );
            if (exact_jets)
                return true;
        }

        std::array<Point, 5> f;
        for (int k = 0; k < 5; k++)
            f[k] = value(t + h * 0.01 * k);

        const double step = h * 0.01;
        const Vector num1 =
            (f[1] - f[0]) * 48.0 -
            (f[2] - f[0]) * 36.0 +
            (f[3] - f[0]) * 16.0 -
            (f[4] - f[0]) * 3.0;
        const Vector num2 =
            (f[1] - f[0]) * -104.0 +
            (f[2] - f[0]) * 114.0 -
            (f[3] - f[0]) * 56.0 +
            (f[4] - f[0]) * 11.0;
        d1 = num1 * (1.0 / (12.0 * step));
        d2 = num2 * (1.0 / (12.0 * step * step));
        return std::isfinite(d1[0] + d1[1] + d2[0] + d2[1]);
    }

    /// Recursively subdivide and append quintic Hermite spans over [t0, t1].
    bool fill_span(
        double t0,
        double t1,
        const Point& p0,
        const Point& p1,
        int depth,
        double above
    ) {
        nurbs_hermite::QuinticSpan s{
            t0,
            t1,
            p0,
            p1,
            Vector(),
            Vector(),
            Vector(),
            Vector(),
        };
        const bool j0 = eval_jets(
            t0,
            t1 - t0,
            s.start_derivative,
            s.start_second
        );
        const bool j1 = eval_jets(
            t1,
            t0 - t1,
            s.end_derivative,
            s.end_second
        );
        if (!j0 || !j1)
            return false;

        double e = 0.0;
        double gap = 0.0;
        for (int k = 1; k < 8; k++) {
            const double tk = t0 + (t1 - t0) * k / 8.0;
            const Point q = quintic_at(s, k / 8.0);
            const Point p = value(tk);
            const Point on(srf.point(p[0], p[1]));
            e = std::max(e, Point(srf.point(q[0], q[1])).distance(on));
            gap = std::max(gap, on.distance(world.point_at(tk)));
        }

        if (e > std::max(tol / 64.0, gap / 4.0) && depth < 30 && spans.size() < 4000 &&
            (depth < 4 || e < 0.5 * above)) {
            const double tm = 0.5 * (t0 + t1);
            const Point pm = value(tm);
            const bool left_ok = fill_span(
                t0,
                tm,
                p0,
                pm,
                depth + 1,
                e
            );
            if (!left_ok)
                return false;

            return fill_span(
                tm,
                t1,
                pm,
                p1,
                depth + 1,
                e
            );
        }

        fit_err = std::max(fit_err, e + gap);
        far = std::max(far, gap);
        spans.push_back(s);
        return true;
    }
};

/// Fit 2D pcurve on srf matching world curve parameterization within tolerance tol.
static NurbsCurve fit_pcurve(
    const NurbsCurve& world,
    const SupportView& srf,
    const std::function<Point(const Point&, const Point&)>& pre,
    const std::vector<Point>& seeds,
    const Point& first,
    const Point& last,
    double tol,
    double& error,
    double budget = INFINITY
) {
    PcurveFitter fitter{
        world,
        srf,
        pre,
        first,
        last,
        tol,
        world.domain_start(),
        world.domain_end(),
        {},
        {},
        0.0,
        0.0,
    };
    fitter.build_seed_track(seeds);

    const std::vector<double> breaks = fitter.collect_breaks();
    std::vector<Point> at;
    std::vector<Point> mid;
    error = 0.0;

    for (size_t i = 0; i < breaks.size(); i++) {
        at.push_back(fitter.value(breaks[i]));
        if (i > 0) {
            const double t = 0.5 * (breaks[i - 1] + breaks[i]);
            mid.push_back(fitter.value(t));
            const Point lifted(srf.point(mid.back()[0], mid.back()[1]));
            error = std::max(error, lifted.distance(world.point_at(t)));
        }
    }

    const double off = error;
    if (off >= budget)
        return NurbsCurve();

    fitter.extrapolate_pole_endpoints(breaks, at);

    const std::optional<NurbsCurve> iso_pc = fitter.try_iso_pcurve(
        breaks,
        at,
        mid,
        off,
        error
    );
    if (iso_pc)
        return *iso_pc;

    bool filled = true;
    for (size_t i = 1; filled && i < breaks.size(); i++) {
        filled = fitter.fill_span(
            breaks[i - 1],
            breaks[i],
            at[i - 1],
            at[i],
            0,
            INFINITY
        );
    }

    error = fitter.fit_err;
    NurbsCurve quintic;
    if (filled)
        quintic = nurbs_hermite::quintic(fitter.spans);

    if (quintic.is_valid() && error <= std::max(1e3 * tol, 2.0 * fitter.far))
        return quintic;

    fitter.track.front() = at.front();
    fitter.track.back() = at.back();
    NurbsCurve line = NurbsCurve::create(false, 1, fitter.track);
    double line_error = 0.0;
    for (size_t k = 0; k < fitter.track.size(); k++)
        line.m_nurbsknot[k] = fitter.a + (fitter.b - fitter.a) * k / (fitter.track.size() - 1);

    for (size_t k = 1; k < fitter.track.size() && line.is_valid(); k++) {
        line_error = std::max(
            line_error,
            fitter.span_deviation(line, line.m_nurbsknot[k - 1], line.m_nurbsknot[k])
        );
    }

    if (quintic.is_valid() && error <= line_error)
        return quintic;

    error = line_error;
    return line;
}

/// Read control point of NURBS surface s oriented along primary axis dir.
static Point surface_dir_pole(
    const NurbsSurface& s,
    int dir,
    int i,
    int j
) {
    if (dir == 0)
        return s.get_cv(i, j);
    return s.get_cv(j, i);
}

/// Read weight of NURBS surface s oriented along primary axis dir.
static double surface_dir_weight(
    const NurbsSurface& s,
    int dir,
    int i,
    int j
) {
    if (dir == 0)
        return s.weight(i, j);
    return s.weight(j, i);
}

/// Estimate upper bounds on first partial derivative magnitudes of NURBS surface s.
std::array<double, 2> partial_bounds(const NurbsSurface& s) {
    std::array<double, 2> bound = {0.0, 0.0};
    double low = INFINITY;
    for (int i = 0; i < s.cv_count(0); i++) {
        for (int j = 0; j < s.cv_count(1); j++)
            low = std::min(low, s.weight(i, j));
    }

    const double eps = std::numeric_limits<double>::epsilon();
    for (int dir = 0; dir < 2; dir++) {
        const int along = s.cv_count(dir);
        const int across = s.cv_count(1 - dir);
        const int degree = s.degree(dir);
        const int other = s.degree(1 - dir);
        bool rational = false;

        for (int i = 0; i < along && !rational; i++) {
            for (int j = 1; j < across && !rational; j++) {
                const double w_cur = surface_dir_weight(s, dir, i, j);
                const double w_prev = surface_dir_weight(s, dir, i, j - 1);
                rational = std::abs(w_cur - w_prev) > std::abs(w_prev) * eps;
            }
        }

        for (int i = 1; i < along; i++) {
            const double span = s.nurbsknot(dir, i - 1 + degree) - s.nurbsknot(dir, i - 1);
            if (!(span > 0.0))
                continue;

            for (int j = 0; j < across; j++) {
                const Point p = surface_dir_pole(s, dir, i, j);
                const Point q = surface_dir_pole(s, dir, i - 1, j);
                const double wp = surface_dir_weight(s, dir, i, j);
                const double wq = surface_dir_weight(s, dir, i - 1, j);

                if (!rational) {
                    const double l1 =
                        std::abs(p[0] - q[0]) +
                        std::abs(p[1] - q[1]) +
                        std::abs(p[2] - q[2]);
                    bound[dir] = std::max(bound[dir], degree * l1 / span);
                    continue;
                }

                const int k_lo = std::max(0, i - degree - 1);
                const int k_hi = std::min(along - 1, i + 2 * degree + 1);
                const int l_lo = std::max(0, j - other - 1);
                const int l_hi = std::min(across - 1, j + 2 * other + 1);
                for (int k = k_lo; k <= k_hi; k++) {
                    for (int l = l_lo; l <= l_hi; l++) {
                        const Point c = surface_dir_pole(s, dir, k, l);
                        double step = 0.0;
                        for (int d = 0; d < 3; d++)
                            step += std::abs((c[d] - p[d]) * wp - (c[d] - q[d]) * wq);

                        bound[dir] = std::max(bound[dir], degree * step / span / low);
                    }
                }
            }
        }

        bound[dir] *= std::sqrt(2.0);
    }

    return bound;
}

/// Refine surface UV preimage of 3D point p by damped Newton iteration from guess.
Point newton_uv(
    const NurbsSurface& srf,
    const Point& p,
    const Point& guess,
    double tau_u,
    double tau_v
) {
    const std::pair<double, double> du = {
        srf.m_nurbsknot[0][srf.degree(0) - 1],
        srf.m_nurbsknot[0][srf.cv_count(0) - 1],
    };
    const std::pair<double, double> dv = {
        srf.m_nurbsknot[1][srf.degree(1) - 1],
        srf.m_nurbsknot[1][srf.cv_count(1) - 1],
    };

    double su = 0.0;
    if (tau_u > 0.0)
        su = tau_u * std::floor((guess[0] - du.first) / tau_u);

    double sv = 0.0;
    if (tau_v > 0.0)
        sv = tau_v * std::floor((guess[1] - dv.first) / tau_v);

    double u = std::clamp(guess[0] - su, du.first, du.second);
    double v = std::clamp(guess[1] - sv, dv.first, dv.second);
    const double span_u = du.second - du.first;
    const double span_v = dv.second - dv.first;

    for (int it = 0; it < 50; it++) {
        std::array<xyz, 6> s;
        const bool got_jet = srf.jet(
            u,
            v,
            2,
            s
        );
        if (!got_jet)
            break;

        const xyz r = s[0] - xyz(p);
        const double rem = std::sqrt(r.dot(r));
        if (rem <= 1e-14)
            break;

        const xyz& pu = s[3];
        const xyz& pv = s[1];
        double a = pu.dot(pu);
        double b = pu.dot(pv);
        double d = pv.dot(pv);
        const double na = a + s[5].dot(r);
        const double nb = b + s[4].dot(r);
        const double nd = d + s[2].dot(r);
        if (it >= 4 && na > 0.0 && nd > 0.0 && na * nd - nb * nb > 1e-12 * na * nd) {
            a = na;
            b = nb;
            d = nd;
        }

        const double det = a * d - b * b;
        if (!(a > 0.0 || d > 0.0))
            break;

        const bool singular = !(det > 1e-24 * a * d) || !(std::min(a, d) > 0.0);
        double nu = u;
        double nv = v;
        if (singular) {
            if (a > 0.0)
                nu = u - pu.dot(r) / a;
            else
                nv = v - pv.dot(r) / d;
        } else {
            nu = u - (d * pu.dot(r) - b * pv.dot(r)) / det;
            nv = v - (a * pv.dot(r) - b * pu.dot(r)) / det;
        }

        const bool out_u = nu < du.first || nu > du.second;
        if (out_u && d > 0.0)
            nv = v - pv.dot(r) / d;
        if ((nv < dv.first || nv > dv.second) && !out_u && a > 0.0)
            nu = u - pu.dot(r) / a;

        nu = std::clamp(nu, du.first, du.second);
        nv = std::clamp(nv, dv.first, dv.second);
        double step_u = nu - u;
        double step_v = nv - v;

        double scale_u = 0.0;
        if (span_u > 0.0)
            scale_u = std::abs(step_u) / (0.5 * span_u);

        double scale_v = 0.0;
        if (span_v > 0.0)
            scale_v = std::abs(step_v) / (0.5 * span_v);

        const double scale = std::max(scale_u, scale_v);
        if (scale > 1.0) {
            step_u /= scale;
            step_v /= scale;
        }

        double alpha = 1.0;
        for (int ls = 0; ls < 6 && alpha > 1.0 / 32.0; ++ls) {
            const double cu = std::clamp(u + alpha * step_u, du.first, du.second);
            const double cv = std::clamp(v + alpha * step_v, dv.first, dv.second);
            if (Point(srf.point(cu, cv)).distance(p) < rem)
                break;
            alpha *= 0.5;
        }

        nu = std::clamp(u + alpha * step_u, du.first, du.second);
        nv = std::clamp(v + alpha * step_v, dv.first, dv.second);
        if (Point(srf.point(nu, nv)).distance(p) >= rem)
            break;

        const bool done = std::abs(nu - u) <= 1e-12 * span_u && std::abs(nv - v) <= 1e-12 * span_v;
        u = nu;
        v = nv;
        if (done)
            break;
    }

    double du_wrap = 0.0;
    if (tau_u > 0.0)
        du_wrap = tau_u * std::round((guess[0] - u - su) / tau_u);
    u += su + du_wrap;

    double dv_wrap = 0.0;
    if (tau_v > 0.0)
        dv_wrap = tau_v * std::round((guess[1] - v - sv) / tau_v);
    v += sv + dv_wrap;

    return Point(u, v, 0.0);
}

/// Compute rational chart UV preimage of 3D point p on analytic surface an.
Point analytic_uv(
    const AnFace& an,
    const Window& w,
    const Point& p,
    const Point& guess
) {
    double s = 0.0;
    double t = 0.0;
    bool radial = false;
    std::tie(s, t, radial) = an_st_of(an, p);
    Point q = chart_point(an, w, Point(s, t, 0.0));
    if (radial)
        q[0] = q[0] + 4.0 * std::round((guess[0] - q[0]) / 4.0);
    else
        q[0] = guess[0];

    if (an.kind == 5)
        q[1] += 4.0 * std::round((guess[1] - q[1]) / 4.0);

    return q;
}

/// Orient connected shell face references consistently across shared edges.
void orient_shell(const BRep& brep, std::vector<BRepRef>& faces) {
    std::vector<std::vector<std::pair<int, int>>> uses(brep.m_edges.size());

    for (int k = 0; k < static_cast<int>(faces.size()); k++) {
        for (const BRepRef& wr : brep.m_faces[faces[k].index].wires) {
            for (const BRepRef& er : brep.wire_edges(wr)) {
                if (brep.m_edges[er.index].degenerated)
                    continue;

                int dir = -1;
                if (brep_compose(faces[k].orientation, er.orientation) == BRepOrientation::Forward)
                    dir = 1;
                uses[er.index].push_back({k, dir});
            }
        }
    }

    std::vector<std::vector<std::pair<int, int>>> adjacent(faces.size());
    for (const std::vector<std::pair<int, int>>& u : uses) {
        if (u.size() == 2 && u[0].first != u[1].first) {
            const int conflict = static_cast<int>(u[0].second == u[1].second);
            adjacent[u[0].first].push_back({u[1].first, conflict});
            adjacent[u[1].first].push_back({u[0].first, conflict});
        }
    }

    std::vector<int> flip(faces.size(), -1);
    for (int seed = 0; seed < static_cast<int>(faces.size()); seed++) {
        if (flip[seed] >= 0)
            continue;

        std::vector<int> part = {seed};
        flip[seed] = 0;
        for (size_t i = 0; i < part.size(); i++) {
            for (const std::pair<int, int>& next : adjacent[part[i]]) {
                if (flip[next.first] < 0) {
                    flip[next.first] = flip[part[i]] ^ next.second;
                    part.push_back(next.first);
                }
            }
        }

        size_t flipped = 0;
        for (int k : part) {
            if (flip[k] == 1)
                ++flipped;
        }

        int target_flip = 1;
        if (2 * flipped > part.size())
            target_flip = 0;

        for (int k : part) {
            if (flip[k] == target_flip)
                faces[k].orientation = brep_reverse(faces[k].orientation);
        }
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// BRepBuilder wire UV gap repair, face assembly, and seam splitting
// ═══════════════════════════════════════════════════════════════════════════

/// Attach 2D pcurve c2 to edge on surface si for given traversal orientation.
void BRepBuilder::attach_pcurve(
    int edge,
    int si,
    int c2,
    bool reversed_use
) {
    BRepCurveOnSurface* pc = brep.find_pcurve(edge, si);
    if (pc != nullptr) {
        if (reversed_use) {
            pc->curve_2d_index_2 = c2;
        } else {
            pc->curve_2d_index_2 = pc->curve_2d_index;
            pc->curve_2d_index = c2;
        }
        return;
    }

    brep.add_pcurve(edge, si, c2);
}

/// Sample 33 uniformly spaced points along 2D NURBS curve c.
static std::vector<Point> sample_uv_polyline_32(const NurbsCurve& c) {
    constexpr int n = 32;
    std::vector<Point> pts(n + 1);
    const double t0 = c.domain_start();
    const double t1 = c.domain_end();
    for (int k = 0; k <= n; ++k)
        pts[k] = c.point_at(t0 + (t1 - t0) * k / n);

    return pts;
}

/// Return signed 2D cross product of (u - o) and (v - o) in the UV plane.
static double orient_uv_2d(
    const Point& o,
    const Point& u,
    const Point& v
) {
    return (u[0] - o[0]) * (v[1] - o[1]) - (u[1] - o[1]) * (v[0] - o[0]);
}

/// Return true when sampled 2D polylines of p and q cross nearer near_pt than far_pt.
static bool pcurves_cross_near_vertex(
    const Surface& srf,
    const NurbsCurve& p,
    const NurbsCurve& q,
    bool check_far,
    const Point& near_pt,
    const Point& far_pt
) {
    constexpr int n = 32;
    const std::vector<Point> sp = sample_uv_polyline_32(p);
    const std::vector<Point> sq = sample_uv_polyline_32(q);

    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            const double d1 = orient_uv_2d(sp[i], sp[i + 1], sq[j]);
            const double d2 = orient_uv_2d(sp[i], sp[i + 1], sq[j + 1]);
            const double d3 = orient_uv_2d(sq[j], sq[j + 1], sp[i]);
            const double d4 = orient_uv_2d(sq[j], sq[j + 1], sp[i + 1]);
            const bool opp_12 = (d1 > 0.0 && d2 < 0.0) || (d1 < 0.0 && d2 > 0.0);
            const bool opp_34 = (d3 > 0.0 && d4 < 0.0) || (d3 < 0.0 && d4 > 0.0);
            if (!opp_12 || !opp_34)
                continue;

            const double frac = d1 / (d1 - d2);
            const double cu = sq[j][0] + frac * (sq[j + 1][0] - sq[j][0]);
            const double cv = sq[j][1] + frac * (sq[j + 1][1] - sq[j][1]);
            if (!check_far)
                return true;

            const Point lifted = srf.point_at(cu, cv);
            if (lifted.distance(near_pt) < lifted.distance(far_pt))
                return true;
        }
    }

    return false;
}

/// Return three-point chord span estimate of 3D BRep edge e_idx.
static double edge_chord_span(const BRep& brep, int e_idx) {
    const BRepEdge& e = brep.m_edges[e_idx];
    if (e.curve_3d_index < 0)
        return 0.0;

    const Curve c3 = brep.edge_curve(e_idx);
    double t0 = 0.0;
    double t1 = 0.0;
    std::tie(t0, t1) = c3.domain();
    const Point p0 = c3.point_at(t0);
    const Point p1 = c3.point_at(0.5 * (t0 + t1));
    const Point p2 = c3.point_at(t1);
    return std::max({p0.distance(p2), p0.distance(p1), p1.distance(p2)});
}

/// Snap start or end control point of 2D pcurve c onto UV target, elevating degree-1 lines.
static void snap_pcurve_end(
    NurbsCurve& c,
    bool at_start,
    const Point& target
) {
    if (c.degree() == 1 && !c.increase_degree(2))
        return;

    int idx = c.cv_count() - 1;
    if (at_start)
        idx = 0;

    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
    double w = 0.0;
    std::tie(x, y, z, w) = c.get_cv_4d(idx);
    const bool set_ok = c.set_cv_4d(
        idx,
        target[0] * w,
        target[1] * w,
        z,
        w
    );
    if (!set_ok)
        return;
}

/// Evaluate 3D edge curve endpoint of e_idx at domain end when at_end is true, else start.
static Point edge_world_endpoint(
    const BRep& brep,
    int e_idx,
    bool at_end
) {
    const Curve c3 = brep.edge_curve(e_idx);
    const std::pair<double, double> dom = c3.domain();
    if (at_end)
        return c3.point_at(dom.second);
    return c3.point_at(dom.first);
}

/// Close small UV gap between adjacent pcurve endpoints on surface srf.
bool BRepBuilder::close_uv_gap_pair(
    const Surface& srf,
    int e1_idx,
    bool r1,
    NurbsCurve& c1,
    bool c1_at_start,
    int e2_idx,
    bool r2,
    NurbsCurve& c2,
    bool c2_at_start
) {
    if (e1_idx == e2_idx || !c1.is_valid() || !c2.is_valid())
        return false;

    BRepEdge& e1 = brep.m_edges[e1_idx];
    BRepEdge& e2 = brep.m_edges[e2_idx];
    if (e1.degenerated || e2.degenerated)
        return false;

    int v1 = e1.end_vertex;
    int far1 = e1.start_vertex;
    if (r1) {
        v1 = e1.start_vertex;
        far1 = e1.end_vertex;
    }

    int v2 = e2.start_vertex;
    int far2 = e2.end_vertex;
    if (r2) {
        v2 = e2.end_vertex;
        far2 = e2.start_vertex;
    }

    if (v1 != v2)
        return false;

    Point a = c1.point_at_end();
    if (c1_at_start)
        a = c1.point_at_start();

    Point b = c2.point_at_end();
    if (c2_at_start)
        b = c2.point_at_start();

    if (a.distance(b) <= 1e-9 * (1.0 + std::abs(a[0]) + std::abs(a[1])))
        return false;

    const bool crosses = pcurves_cross_near_vertex(
        srf,
        c1,
        c2,
        far1 == far2,
        brep.m_vertices[v1].point,
        brep.m_vertices[far1].point
    );
    if (!crosses)
        return false;

    const Point pa = srf.point_at(a[0], a[1]);
    const Point pb = srf.point_at(b[0], b[1]);
    const Point mpnt(0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.0);
    const Point pm = srf.point_at(mpnt[0], mpnt[1]);
    const double span3 = pa.distance(pb);
    const double half = std::max(pa.distance(pm), pb.distance(pm));
    const double lim = 2.0 * std::max({
        vertex_tolerance(v1),
        e1.tolerance,
        e2.tolerance,
        r.uncertainty(),
    });

    if (!(span3 > 1e-9) || span3 > lim || half > 0.75 * span3 + 1e-12)
        return false;
    if (half > 0.1 * edge_chord_span(brep, e1_idx) ||
        half > 0.1 * edge_chord_span(brep, e2_idx))
        return false;

    snap_pcurve_end(c1, c1_at_start, mpnt);
    snap_pcurve_end(c2, c2_at_start, mpnt);

    if (e1.curve_3d_index >= 0)
        e1.tolerance = std::max(e1.tolerance, pm.distance(edge_world_endpoint(brep, e1_idx, !r1)));
    if (e2.curve_3d_index >= 0)
        e2.tolerance = std::max(e2.tolerance, pm.distance(edge_world_endpoint(brep, e2_idx, r2)));

    reach[v1] = std::max(reach[v1], pm.distance(brep.m_vertices[v1].point));
    return true;
}

/// Lookup domain-trimmed 2D pcurve for oriented edge (edge_idx, o) on surface si.
static std::optional<Curve2d> oriented_face_pcurve(
    const BRep& brep,
    int si,
    int edge_idx,
    BRepOrientation o,
    std::pair<double, double>& range
) {
    const BRepCurveOnSurface* use = brep.find_pcurve(edge_idx, si);
    int index = -1;
    if (use != nullptr)
        index = use->index_for(o);
    if (index < 0)
        return std::nullopt;

    range = brep.pcurve_range(*use, use->use_second(o));
    Curve2d c = brep.m_curves_2d[index];
    if (!c.set_domain(range.first, range.second))
        return std::nullopt;

    return c;
}

/// Linearly map 2D pcurve parameter t from 2D range d_range onto 3D edge range e_range.
static double remap_edge_param(
    const std::pair<double, double>& e_range,
    const std::pair<double, double>& d_range,
    double t
) {
    const double frac = (t - d_range.first) / (d_range.second - d_range.first);
    return e_range.first + (e_range.second - e_range.first) * frac;
}

/// Return true when 2D intersection point p lies strictly away from endpoints of c on d.
static bool hit_interior_to_pcurve(
    const Curve2d& c,
    const std::pair<double, double>& d,
    const Point& p
) {
    return std::min(c.point_at(d.first).distance(p), c.point_at(d.second).distance(p)) > 1e-10;
}

/// Compute maximum orthogonal distance of curve c over [f, l] from chord pint->pnt.
static double local_chord_deviation(
    const Curve& c,
    const Point& pint,
    const Point& pnt,
    double f,
    double l
) {
    const Vector chord = pnt - pint;
    const double len = chord.magnitude();
    double dev = 0.0;
    for (int i = 1; i < 10; ++i) {
        const Point sample = c.point_at(f + i * (l - f) / 10);
        dev = std::max(dev, (sample - pint).cross(chord).magnitude() / len);
    }

    return dev;
}

/// Trim or snap slightly crossing adjacent pcurves around a wire corner.
void BRepBuilder::fix_intersecting_edges(
    int si,
    const BRepRef& er1,
    const BRepRef& er2,
    double corner,
    bool& current
) {
    const bool r1 = er1.orientation == BRepOrientation::Reversed;
    const bool r2 = er2.orientation == BRepOrientation::Reversed;
    BRepEdge& e1 = brep.m_edges[er1.index];
    BRepEdge& e2 = brep.m_edges[er2.index];

    std::pair<double, double> d1;
    std::pair<double, double> d2;
    const std::optional<Curve2d> c1 = oriented_face_pcurve(
        brep,
        si,
        er1.index,
        er1.orientation,
        d1
    );
    const std::optional<Curve2d> c2 = oriented_face_pcurve(
        brep,
        si,
        er2.index,
        er2.orientation,
        d2
    );

    int v = e1.end_vertex;
    int far1 = e1.start_vertex;
    if (r1) {
        v = e1.start_vertex;
        far1 = e1.end_vertex;
    }

    int v2 = e2.start_vertex;
    int far2 = e2.end_vertex;
    if (r2) {
        v2 = e2.end_vertex;
        far2 = e2.start_vertex;
    }

    if (!c1 || !c2 || v != v2 || e1.curve_3d_index < 0 || e2.curve_3d_index < 0 ||
        !(d1.second - d1.first > 1e-9) || !(d2.second - d2.first > 1e-9))
        return;

    double end1 = d1.second;
    if (r1)
        end1 = d1.first;

    double end2 = d2.first;
    if (r2)
        end2 = d2.second;

    const Point a = c1->point_at(end1);
    const Point b = c2->point_at(end2);
    if (c1->kind() == Curve::Kind::Line && c2->kind() == Curve::Kind::Line &&
        a.distance(b) <= 1e-9 * (1.0 + std::abs(a[0]) + std::abs(a[1])))
        return;

    if (!current) {
        brep.update_tolerances();
        current = true;
    }

    const Curve w1 = brep.edge_curve(er1.index);
    const Curve w2 = brep.edge_curve(er2.index);
    const std::pair<double, double> erange1 = brep.edge_range(er1.index);
    const std::pair<double, double> erange2 = brep.edge_range(er2.index);
    const Point pnt = brep.m_vertices[v].point;
    const Point before = brep.m_vertices[far1].point;
    const bool closed = far1 == far2;
    const double edge_lim = 0.3 * std::min(w1.nurbs().length(), w2.nurbs().length());
    const double max_tolerance = std::max(edge_lim, r.uncertainty());
    const double held = 1.0000001 * brep.m_vertices[v].tolerance;
    double tol = held;
    const double tolt = std::min(tol, std::max({e1.tolerance, e2.tolerance, r.uncertainty()}));

    for (const curve_intersection::Hit& hit :
         curve_intersection::intersect(c1->nurbs(), c2->nurbs(), 1e-10).points) {
        double t1 = hit.a;
        if (c1->kind() != Curve::Kind::Nurbs)
            t1 = c1->closest_parameter(hit.point);

        double t2 = hit.b;
        if (c2->kind() != Curve::Kind::Nurbs)
            t2 = c2->closest_parameter(hit.point);

        const bool in_mid =
            hit_interior_to_pcurve(*c1, d1, hit.point) ||
            hit_interior_to_pcurve(*c2, d2, hit.point);
        if (!in_mid || t1 < d1.first - 1e-9 || t1 > d1.second + 1e-9 ||
            t2 < d2.first - 1e-9 || t2 > d2.second + 1e-9)
            continue;

        const Point pi1 = w1.point_at(remap_edge_param(erange1, d1, t1));
        const Point pi2 = w2.point_at(remap_edge_param(erange2, d2, t2));
        const Point psrf = brep.m_surfaces[si].point_at(hit.point[0], hit.point[1]);
        const Point pint(
            0.5 * (pi1[0] + pi2[0]),
            0.5 * (pi1[1] + pi2[1]),
            0.5 * (pi1[2] + pi2[2])
        );
        double srf_need = 0.0;
        if (std::min(a.distance(hit.point), b.distance(hit.point)) >= corner)
            srf_need = 0.505 * psrf.distance(pnt);

        const double dist = std::max({pi1.distance(pnt), pi2.distance(pnt), psrf.distance(pnt)});
        if ((dist <= tolt && srf_need <= tol) || (closed && dist >= pint.distance(before)))
            continue;

        const double rad = 0.5 * pi1.distance(pi2);
        double newtol = 1.0001 * std::max(pnt.distance(pint) + rad, srf_need);
        const double te1 = rad + local_chord_deviation(
            w1,
            pint,
            pnt,
            remap_edge_param(erange1, d1, t1),
            remap_edge_param(erange1, d1, end1)
        );
        const double te2 = rad + local_chord_deviation(
            w2,
            pint,
            pnt,
            remap_edge_param(erange2, d2, end2),
            remap_edge_param(erange2, d2, t2)
        );

        if (newtol > tol && std::max(te1, te2) < std::min(max_tolerance, newtol)) {
            if (e1.tolerance < te1 || e2.tolerance < te2) {
                const std::array<std::pair<BRepEdge*, double>, 2> updates = {{
                    {&e1, te1},
                    {&e2, te2},
                }};
                for (const std::pair<BRepEdge*, double>& upd : updates) {
                    BRepEdge* edge_ptr = upd.first;
                    const double scaled = 1.000001 * upd.second;
                    edge_ptr->tolerance = std::max(edge_ptr->tolerance, scaled);
                    brep.m_vertices[edge_ptr->start_vertex].tolerance = std::max(
                        brep.m_vertices[edge_ptr->start_vertex].tolerance,
                        scaled
                    );
                    brep.m_vertices[edge_ptr->end_vertex].tolerance = std::max(
                        brep.m_vertices[edge_ptr->end_vertex].tolerance,
                        scaled
                    );
                }
            }
            newtol = std::max(1.000001 * std::max(te1, te2), srf_need);
        } else if (newtol > max_tolerance && srf_need <= max_tolerance) {
            newtol = srf_need;
        }

        if (newtol <= max_tolerance)
            tol = std::max(tol, newtol);
    }

    if (tol > held)
        brep.m_vertices[v].tolerance = std::max(brep.m_vertices[v].tolerance, tol);
}

/// Return the surface whose UV chart matches pending pcurves on surface si.
static const Surface& pending_surface(
    const BRep& brep,
    const std::map<int, Surface>& forms,
    int si
) {
    const std::map<int, Surface>::const_iterator form = forms.find(si);
    if (form != forms.end() && form->second.kind() >= Surface::Kind::Revolution) {
        return form->second;
    }
    return brep.m_surfaces[si];
}

/// Close UV endpoint gaps around all pending wire loops on surface si.
void BRepBuilder::close_uv_gaps(int si, std::vector<std::vector<PendingEdge>>& loops) {
    const Surface& srf = pending_surface(brep, forms, si);
    for (std::vector<PendingEdge>& lp : loops) {
        for (size_t i = 0; i < lp.size(); ++i) {
            PendingEdge& cur = lp[i];
            PendingEdge& nxt = lp[(i + 1) % lp.size()];
            const bool closed = close_uv_gap_pair(
                srf,
                cur.edge,
                cur.reversed,
                cur.c2d,
                false,
                nxt.edge,
                nxt.reversed,
                nxt.c2d,
                true
            );
            if (closed) {
                cur.along = NurbsCurve();
                nxt.along = NurbsCurve();
            }
        }
    }
}

/// Return true when pending loop lp closes in UV or across a non-polar surface seam.
static bool pending_loop_comes_back(
    const Surface& srf,
    const std::vector<PendingEdge>& lp,
    double extent
) {
    const Point p = lp.back().c2d.point_at_end();
    const Point q = lp.front().c2d.point_at_start();
    if (p.distance(q) <= 1e-6 * extent)
        return true;

    const Point l0 = srf.point_at(p[0], p[1]);
    const Point l1 = srf.point_at(q[0], q[1]);
    const Point lm = srf.point_at(0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1]));
    const double gap = l0.distance(l1);
    return gap > 1e-7 && lm.distance(l0) <= gap && lm.distance(l1) <= gap;
}

/// Reverse traversal order and 2D pcurve orientations of pending loop lp in place.
static void reverse_pending_loop(std::vector<PendingEdge>& lp) {
    std::reverse(lp.begin(), lp.end());
    for (PendingEdge& pe : lp) {
        pe.reversed = !pe.reversed;
        if (!pe.c2d.reverse())
            throw std::runtime_error("pcurve could not be reversed");
    }
}

/// Return loop-oriented start vertex index of PendingEdge pe in brep.
static int pending_start_vertex(const BRep& brep, const PendingEdge& pe) {
    if (pe.reversed)
        return brep.m_edges[pe.edge].end_vertex;
    return brep.m_edges[pe.edge].start_vertex;
}

/// Strip consecutive opposite uses of the same non-seam edge retracing a UV spur.
static bool strip_notched_pending_edges(
    const BRep& brep,
    std::vector<std::vector<PendingEdge>>& loops
) {
    bool changed = false;
    for (std::vector<PendingEdge>& lp : loops) {
        bool progress = true;
        while (progress && lp.size() > 2) {
            progress = false;
            for (size_t i = 0; i < lp.size(); ++i) {
                const size_t j = (i + 1) % lp.size();
                const PendingEdge& cur = lp[i];
                const PendingEdge& nxt = lp[j];
                if (cur.edge != nxt.edge || cur.reversed == nxt.reversed ||
                    brep.m_edges[cur.edge].degenerated)
                    continue;

                const Point c0 = cur.c2d.point_at_start();
                const Point cm = cur.c2d.point_at(cur.c2d.domain_middle());
                const Point c1 = cur.c2d.point_at_end();
                const Point n0 = nxt.c2d.point_at_start();
                const Point nm = nxt.c2d.point_at(nxt.c2d.domain_middle());
                const Point n1 = nxt.c2d.point_at_end();
                const double scale = 1.0 + std::abs(cm[0]) + std::abs(cm[1]) + c0.distance(c1);
                const double tol = 1e-3 * scale;
                if (c1.distance(n0) > tol || c0.distance(n1) > tol || cm.distance(nm) > tol)
                    continue;

                if (i + 1 < lp.size()) {
                    lp.erase(
                        lp.begin() + static_cast<ptrdiff_t>(i),
                        lp.begin() + static_cast<ptrdiff_t>(i + 2)
                    );
                } else {
                    lp.pop_back();
                    lp.erase(lp.begin());
                }
                changed = true;
                progress = true;
                break;
            }
        }
    }

    return changed;
}

/// Split figure-eight pending loops meeting at a shared non-degenerate UV vertex.
static bool split_figure_eight_pending_loops(
    const BRep& brep,
    std::vector<std::vector<PendingEdge>>& loops
) {
    bool split = false;
    for (size_t k = 0; k < loops.size(); k++) {
        for (size_t a = 0; a < loops[k].size(); a++) {
            for (size_t b = a + 2; b < loops[k].size() && b - a < loops[k].size() - 1; b++) {
                const Point p = loops[k][a].c2d.point_at_start();
                const Point q = loops[k][b].c2d.point_at_start();
                if (pending_start_vertex(brep, loops[k][a]) !=
                        pending_start_vertex(brep, loops[k][b]) ||
                    brep.m_edges[loops[k][a].edge].degenerated ||
                    brep.m_edges[loops[k][b].edge].degenerated ||
                    p.distance(q) > 1e-9 * (1.0 + std::abs(p[0]) + std::abs(p[1])))
                    continue;

                std::vector<PendingEdge> piece(loops[k].begin() + a, loops[k].begin() + b);
                loops[k].erase(loops[k].begin() + a, loops[k].begin() + b);
                loops.push_back(std::move(piece));
                split = true;
                b = a + 1;
            }
        }
    }

    return split;
}

/// Return a point on candidate maximizing minimum squared 2D distance from boundary.
static Point polygon_sample_apart(
    const std::vector<Point>& candidate,
    const std::vector<Point>& boundary
) {
    if (candidate.empty())
        return Point(0.0, 0.0, 0.0);
    if (boundary.empty())
        return candidate.front();

    const size_t step_c = std::max<size_t>(1, candidate.size() / 64);
    const size_t step_b = std::max<size_t>(1, boundary.size() / 128);
    Point best = candidate.front();
    double best_d2 = -1.0;

    for (size_t i = 0; i < candidate.size(); i += step_c) {
        const Point& p = candidate[i];
        double min_d2 = INFINITY;
        for (size_t j = 0; j < boundary.size(); j += step_b) {
            const Point& q = boundary[j];
            const double du = p[0] - q[0];
            const double dv = p[1] - q[1];
            min_d2 = std::min(min_d2, du * du + dv * dv);
        }
        if (min_d2 > best_d2) {
            best_d2 = min_d2;
            best = p;
        }
    }

    return best;
}

/// Return true when 2D point p lies inside polygon by Jordan even-odd ray casting.
static bool point_in_polygon_2d(const std::vector<Point>& polygon, const Point& p) {
    bool in = false;
    for (size_t k = 0, j = polygon.size() - 1; k < polygon.size(); j = k++) {
        const bool crosses_y = (polygon[k][1] > p[1]) != (polygon[j][1] > p[1]);
        if (!crosses_y)
            continue;

        const double x_hit =
            polygon[j][0] +
            (polygon[k][0] - polygon[j][0]) * (p[1] - polygon[j][1]) /
                (polygon[k][1] - polygon[j][1]);
        if (p[0] < x_hit)
            in = !in;
    }

    return in;
}

/// Return the sample count that resolves every span of 2D pcurve c in a loop polygon.
static int pcurve_polygon_samples(const NurbsCurve& c) {
    return std::max(16, 4 * c.span_count());
}

/// Return the farthest distance of a polygon point from the polygon's first point.
static double polygon_size(const std::vector<Point>& polygon) {
    double size = 0.0;
    for (const Point& p : polygon)
        size = std::max(size, p.distance(polygon.front()));

    return size;
}

/// Append sampled UV points of pending loop lp to polygon and return twice its signed area.
static double pending_loop_polygon(
    const std::vector<PendingEdge>& lp,
    std::vector<Point>& polygon
) {
    for (const PendingEdge& pe : lp) {
        const double t0 = pe.c2d.domain_start();
        const double span_t = pe.c2d.domain_end() - t0;
        const int n = pcurve_polygon_samples(pe.c2d);
        for (int k = 0; k < n; k++)
            polygon.push_back(pe.c2d.point_at(t0 + span_t * k / n));
    }

    if (polygon.empty())
        return 0.0;

    const Point& about = polygon.front();
    double area = 0.0;
    for (size_t k = 0; k < polygon.size(); k++) {
        const Point& pa = polygon[k];
        const Point& pb = polygon[(k + 1) % polygon.size()];
        area += (pa[0] - about[0]) * (pb[1] - about[1]) - (pb[0] - about[0]) * (pa[1] - about[1]);
    }

    const double reach = polygon_size(polygon);
    if (std::abs(area) <= 1e-12 * reach * reach)
        return 0.0;

    return area;
}

/// Return true when closed loop k lies outside every other loop modulo chart periods.
static bool pending_loop_apart(
    const BRep& brep,
    const std::map<int, Surface>& forms,
    int si,
    const std::vector<std::vector<PendingEdge>>& loops,
    const std::vector<std::vector<Point>>& polygons,
    const std::vector<uint8_t>& closed,
    size_t k
) {
    const std::map<int, Surface>::const_iterator form = forms.find(si);
    const std::pair<double, double> span = surface_periods(brep.m_surfaces[si].nurbs());
    double turn_u = span.first;
    double turn_v = span.second;
    if (form != forms.end()) {
        double scale = 1.0;
        if (form->second.kind() < Surface::Kind::Revolution)
            scale = PI_2;
        turn_u = form->second.period(0) / scale;
        turn_v = form->second.period(1) / scale;
    }

    for (size_t j = 0; j < loops.size(); j++) {
        if (j == k)
            continue;

        std::vector<Point> fine;
        for (const PendingEdge& pe : loops[j]) {
            const double t0 = pe.c2d.domain_start();
            const double span_t = pe.c2d.domain_end() - t0;
            const int n = std::max(256, pcurve_polygon_samples(pe.c2d));
            for (int i = 0; i < n; i++)
                fine.push_back(pe.c2d.point_at(t0 + span_t * i / n));
        }

        for (const Point& p : polygons[k]) {
            for (int t = 0; t < 9; t++) {
                const Point shifted(
                    p[0] + (t % 3 - 1) * turn_u,
                    p[1] + (t / 3 - 1) * turn_v,
                    0.0
                );
                if (point_in_polygon_2d(fine, shifted))
                    return false;
            }
        }
    }

    return std::find(closed.begin(), closed.end(), 0) == closed.end();
}

/// Create BRep wires and face on surface si from completed pending loops.
void BRepBuilder::finish_face(
    int si,
    bool reversed_face,
    std::vector<std::vector<PendingEdge>> loops
) {
    if (loops.empty() || loops.front().empty())
        throw std::runtime_error("face has no edge loop");

    close_uv_gaps(si, loops);
    const Surface& srf = pending_surface(brep, forms, si);

    std::vector<Point> first;
    const double area = pending_loop_polygon(loops.front(), first);
    const double size = polygon_size(first);
    if (area < 0.0 && pending_loop_comes_back(srf, loops.front(), size))
        reverse_pending_loop(loops.front());

    if (strip_notched_pending_edges(brep, loops))
        close_uv_gaps(si, loops);

    const bool split = split_figure_eight_pending_loops(brep, loops);
    if (strip_notched_pending_edges(brep, loops))
        close_uv_gaps(si, loops);

    std::vector<std::vector<Point>> polygons;
    std::vector<double> areas;
    std::vector<uint8_t> closed;

    for (const std::vector<PendingEdge>& lp : loops) {
        polygons.emplace_back();
        areas.push_back(pending_loop_polygon(lp, polygons.back()));
        const double poly_size = polygon_size(polygons.back());
        const bool cb = pending_loop_comes_back(srf, lp, poly_size);
        closed.push_back(static_cast<uint8_t>(cb));
    }

    const size_t largest = static_cast<size_t>(
        std::max_element(areas.begin(), areas.end()) - areas.begin()
    );
    if (split && areas[0] < 0.0 && areas[largest] > 0.0) {
        std::swap(loops[0], loops[largest]);
        std::swap(polygons[0], polygons[largest]);
        std::swap(areas[0], areas[largest]);
        std::swap(closed[0], closed[largest]);
    }

    for (size_t k = 1; k < loops.size(); k++) {
        if (closed[k] == 0 || areas[k] == 0.0)
            continue;

        int depth = 0;
        for (size_t j = 0; j < loops.size(); j++) {
            if (j == k || closed[j] == 0)
                continue;

            const Point sample = polygon_sample_apart(polygons[k], polygons[j]);
            if (point_in_polygon_2d(polygons[j], sample))
                depth++;
        }

        bool need_flip = false;
        if (areas[k] > 0.0) {
            need_flip = depth % 2 == 1;
        } else if (depth == 0) {
            need_flip = pending_loop_apart(
                brep,
                forms,
                si,
                loops,
                polygons,
                closed,
                k
            );
        }

        if (need_flip) {
            reverse_pending_loop(loops[k]);
            std::reverse(polygons[k].begin(), polygons[k].end());
            areas[k] = -areas[k];
        }
    }

    std::vector<size_t> outers = {0};
    for (size_t k = 1; k < loops.size(); k++) {
        if (areas[k] <= 0.0)
            continue;

        const Point sample = polygon_sample_apart(polygons[k], polygons[0]);
        if (!point_in_polygon_2d(polygons[0], sample))
            outers.push_back(k);
    }

    std::vector<size_t> owner(loops.size(), 0);
    for (size_t k = 0; k < loops.size(); k++) {
        for (size_t o : outers) {
            bool is_hole_inside =
                outers.size() > 1 &&
                std::find(outers.begin(), outers.end(), k) == outers.end();
            if (is_hole_inside) {
                const Point sample = polygon_sample_apart(polygons[k], polygons[o]);
                is_hole_inside = point_in_polygon_2d(polygons[o], sample);
            }
            if (o == k || is_hole_inside) {
                owner[k] = o;
                break;
            }
        }
    }

    BRepOrientation face_orient = BRepOrientation::Forward;
    if (reversed_face)
        face_orient = BRepOrientation::Reversed;

    for (size_t o : outers) {
        std::vector<BRepRef> wires;
        for (size_t k = 0; k < loops.size(); k++) {
            if (owner[k] != o)
                continue;

            std::vector<BRepRef> refs;
            for (const PendingEdge& pe : loops[k]) {
                NurbsCurve c = pe.c2d;
                if (pe.reversed && pe.along.is_valid())
                    c = pe.along;

                if (!pe.reversed || pe.along.is_valid() || c.reverse()) {
                    attach_pcurve(
                        pe.edge,
                        si,
                        brep.add_curve_2d(c),
                        pe.reversed
                    );
                }

                BRepOrientation edge_orient = BRepOrientation::Forward;
                if (pe.reversed)
                    edge_orient = BRepOrientation::Reversed;
                refs.push_back({pe.edge, edge_orient});
            }

            if (!refs.empty()) {
                const BRepRef wire_ref = {brep.add_wire(refs), BRepOrientation::Forward};
                if (k == o)
                    wires.insert(wires.begin(), wire_ref);
                else
                    wires.push_back(wire_ref);
            }
        }

        const int fi = brep.add_face(si, wires);
        face_refs.push_back({fi, face_orient});
    }
}

/// Certify source pcurve or fit replacement 2D pcurve for edge on srf.
NurbsCurve BRepBuilder::use_pcurve(
    int edge,
    bool reversed,
    const SupportView& srf,
    const std::function<Point(const Point&, const Point&)>& pre,
    const std::vector<Point>& seeds,
    const NurbsCurve& file,
    double file_error
) {
    const BRepEdge& be = brep.m_edges[edge];
    if (be.curve_3d_index < 0 ||
        brep.m_curves_3d[be.curve_3d_index].nurbs().get_span_vector().empty()) {
        throw std::runtime_error(
            "edge " + std::to_string(edge) +
            " has no curve to fit a pcurve along (degenerated " +
            std::to_string(be.degenerated) + ")"
        );
    }

    const NurbsCurve& world = brep.m_curves_3d[be.curve_3d_index].nurbs();
    const Point& vs = brep.m_vertices[be.start_vertex].point;
    const Point& ve = brep.m_vertices[be.end_vertex].point;
    Point first_pt = world.point_at_start();
    if (first_pt.distance(vs) <= tolerance)
        first_pt = vs;

    Point last_pt = world.point_at_end();
    if (last_pt.distance(ve) <= tolerance)
        last_pt = ve;

    double error = 0.0;
    NurbsCurve pc = fit_pcurve(
        world,
        srf,
        pre,
        seeds,
        first_pt,
        last_pt,
        tolerance,
        error,
        file_error
    );

    double fitted = INFINITY;
    if (pc.is_valid())
        fitted = control_deviation(world, pc, SupportLift(srf));

    if (file_error < fitted || error > std::max(2.0 * fitted, file_error)) {
        pc = file;
        error = file_error;
    } else {
        error = fitted;
    }

    if (!pc.is_valid() || (reversed && !pc.reverse()))
        throw std::runtime_error("edge pcurve could not be fitted");

    const std::pair<double, double> periods = srf.periods();
    for (int i = 0; i < pc.cv_count(); i++) {
        double x = 0.0;
        double y = 0.0;
        double z = 0.0;
        double w = 0.0;
        std::tie(x, y, z, w) = pc.get_cv_4d(i);

        if (periods.first == 0.0) {
            const std::pair<double, double> dom_u = srf.domain(0);
            x = w * std::clamp(x / w, dom_u.first, dom_u.second);
        }
        if (periods.second == 0.0) {
            const std::pair<double, double> dom_v = srf.domain(1);
            y = w * std::clamp(y / w, dom_v.first, dom_v.second);
        }

        const bool set_ok = pc.set_cv_4d(
            i,
            x,
            y,
            z,
            w
        );
        if (!set_ok)
            throw std::runtime_error("edge pcurve control point could not be clamped");
    }

    brep.m_edges[edge].tolerance = std::max(be.tolerance, error);
    if (std::isfinite(file_error)) {
        reach[be.start_vertex] = std::max(reach[be.start_vertex], error);
        reach[be.end_vertex] = std::max(reach[be.end_vertex], error);
    }

    return pc;
}

/// Sample unwrapped analytic (s, t) coordinates along edge in loop lp.
std::vector<Point> BRepBuilder::use_st(
    const AnFace& an,
    const Loop& lp,
    int edge,
    bool reversed
) {
    std::vector<Point> ordered = sample_nurbs(
        brep.m_curves_3d[brep.m_edges[edge].curve_3d_index].nurbs(),
        48
    );
    if (reversed)
        std::reverse(ordered.begin(), ordered.end());

    double ps = 0.0;
    double pt = 0.0;
    bool have_prev = false;
    std::tie(ps, pt, have_prev) = st_start(an, lp, ordered);
    std::vector<Point> st = st_unwrapped(
        an,
        ordered,
        ps,
        pt,
        have_prev
    );

    if (!std::get<2>(an_st_of(an, ordered[0])))
        st[0][0] = st[1][0];
    if (reversed)
        std::reverse(st.begin(), st.end());

    return st;
}

/// Build vertical iso-U seam 2D curve at angle s between points a and b.
NurbsCurve BRepBuilder::seam_curve(
    const AnFace& an,
    double s,
    const Point& a,
    const Point& b,
    bool up
) {
    const Point pa = an_eval(an, s, std::get<1>(an_st_of(an, a)));
    const Point pb = an_eval(an, s, std::get<1>(an_st_of(an, b)));
    if (an.kind == 2 || an.kind == 3)
        return NurbsCurve::create(false, 1, {pa, pb});

    Axis2 meridian;
    meridian.ax = an.a.ax * std::cos(s) + an.a.ay * std::sin(s);
    meridian.origin = an.a.origin + meridian.ax * an.radius;
    double rad = an.r2;
    bool go_up = up;
    if (an.kind == 4) {
        meridian.origin = an.a.origin;
        rad = an.radius;
        go_up = std::get<1>(an_st_of(an, pb)) >= std::get<1>(an_st_of(an, pa));
    }

    double sign = -1.0;
    if (go_up)
        sign = 1.0;
    meridian.ay = an.a.az * sign;
    meridian.az = meridian.ax.cross(meridian.ay);
    meridian.ok = true;

    return circle_nurbs(
        meridian,
        rad,
        pa,
        pb,
        0,
        a.distance(b) > 0.0
    );
}

/// Record normalized split parameter t on edge for seam insertion.
bool BRepBuilder::split_edge(int edge, double t) {
    const BRepEdge e = brep.m_edges[edge];
    const NurbsCurve world = brep.m_curves_3d[e.curve_3d_index].nurbs();
    if (!(t > world.domain_start()) || !(t < world.domain_end()))
        return false;

    const Point pt = world.point_at(t);
    const double start_tol = std::max({tolerance, vertex_tolerance(e.start_vertex), e.tolerance});
    const double end_tol = std::max({tolerance, vertex_tolerance(e.end_vertex), e.tolerance});
    if (pt.distance(brep.m_vertices[e.start_vertex].point) <= start_tol ||
        pt.distance(world.point_at_start()) <= start_tol ||
        pt.distance(brep.m_vertices[e.end_vertex].point) <= end_tol ||
        pt.distance(world.point_at_end()) <= end_tol)
        return false;

    NurbsCurve head = world;
    NurbsCurve tail = world;
    if (!head.trim(world.domain_start(), t) || !tail.trim(t, world.domain_end()))
        return false;

    const int p = brep.add_vertex(pt);
    const int e1 = brep.add_edge(brep.add_curve_3d(head), e.start_vertex, p);
    const int e2 = brep.add_edge(brep.add_curve_3d(tail), p, e.end_vertex);
    const double norm = (t - world.domain_start()) / (world.domain_end() - world.domain_start());
    splits[edge] = {e1, e2, norm};
    return true;
}

/// Split edge where it passes through an interior sphere pole or cone apex.
void BRepBuilder::split_at_poles(int edge, const AnFace& an) {
    const std::array<double, 2> poles = {-PI_2, PI_2};
    for (double t : poles) {
        for (int piece : pieces(edge, false)) {
            const NurbsCurve world = brep.m_curves_3d[brep.m_edges[piece].curve_3d_index].nurbs();
            const Point pole_pt = an_eval(an, 0.0, t);
            const double at = world.closest_parameter(pole_pt);
            const Point p = world.point_at(at);
            const double end_dist = std::min(
                p.distance(world.point_at_start()),
                p.distance(world.point_at_end())
            );
            if (p.distance(pole_pt) <= 1e-7 && end_dist > 1e-7 && split_edge(piece, at))
                break;
        }
    }
}

/// Return wrapped azimuth offset of 3D point pt from target angle s on analytic surface an.
static double analytic_angle_offset(
    const AnFace& an,
    const Point& pt,
    double s
) {
    return std::remainder(std::get<0>(an_st_of(an, pt)) - s, 2.0 * PI);
}

/// Split loop edge crossing periodic seam angle s on analytic surface an.
void BRepBuilder::split_at_angle(Loop& lp, const AnFace& an, double s) {
    for (size_t k = 0; k < lp.edges.size(); k++) {
        const LoopEdge le = lp.edges[k];
        const NurbsCurve world = brep.m_curves_3d[brep.m_edges[le.edge_idx].curve_3d_index].nurbs();
        const int n = static_cast<int>(le.uv.size()) - 1;
        const double t_start = world.domain_start();
        const double t_span = world.domain_end() - t_start;

        for (int i = 0; i < n; i++) {
            double lo = t_start + t_span * i / n;
            double hi = t_start + t_span * (i + 1) / n;
            const double off_lo = analytic_angle_offset(an, world.point_at(lo), s);
            const double off_hi = analytic_angle_offset(an, world.point_at(hi), s);

            if (!(off_lo * off_hi < 0.0) || std::abs(off_lo - off_hi) > PI ||
                std::min(std::abs(off_lo), std::abs(off_hi)) <= 1e-12)
                continue;

            for (int it = 0; it < 80 && std::nextafter(lo, hi) < hi; it++) {
                const double mid = 0.5 * (lo + hi);
                const double off_mid = analytic_angle_offset(an, world.point_at(mid), s);
                const double cur_lo = analytic_angle_offset(an, world.point_at(lo), s);
                if (off_mid * cur_lo > 0.0)
                    lo = mid;
                else
                    hi = mid;
            }

            if (!split_edge(le.edge_idx, 0.5 * (lo + hi)))
                return;

            const std::vector<int> two = pieces(le.edge_idx, le.reversed);
            LoopEdge a = le;
            LoopEdge b = le;
            a.edge_idx = two[0];
            b.edge_idx = two[1];
            lp.edges[k] = a;
            lp.edges.insert(lp.edges.begin() + static_cast<ptrdiff_t>(k + 1), b);
            return;
        }
    }
}

/// Return ordered BRep edge piece indices after seam splitting.
std::vector<int> BRepBuilder::pieces(int edge, bool reversed) const {
    const std::map<int, std::tuple<int, int, double>>::const_iterator it = splits.find(edge);
    if (it == splits.end())
        return {edge};

    int first_child = std::get<0>(it->second);
    int second_child = std::get<1>(it->second);
    if (reversed)
        std::swap(first_child, second_child);

    std::vector<int> all = pieces(first_child, reversed);
    const std::vector<int> rest = pieces(second_child, reversed);
    all.insert(all.end(), rest.begin(), rest.end());
    return all;
}

/// Materialize all recorded edge splits across wires and pcurves in brep.
void BRepBuilder::apply_splits() {
    for (BRepWire& w : brep.m_wires) {
        std::vector<BRepRef> uses;
        for (const BRepRef& use : w.edges) {
            const bool rev = use.orientation == BRepOrientation::Reversed;
            for (int piece : pieces(use.index, rev))
                uses.push_back({piece, use.orientation});
        }
        w.edges = std::move(uses);
    }

    for (const std::pair<const int, std::tuple<int, int, double>>& kv : splits) {
        const int edge = kv.first;
        const std::tuple<int, int, double>& cut = kv.second;
        const std::vector<BRepCurveOnSurface> orig_pcurves = brep.m_edges[edge].pcurves;

        for (const BRepCurveOnSurface& pc : orig_pcurves) {
            int images[2][2] = {{-1, -1}, {-1, -1}};
            for (int side = 0; side < 2; side++) {
                int c = pc.curve_2d_index_2;
                if (side == 0)
                    c = pc.curve_2d_index;
                if (c < 0)
                    continue;

                const NurbsCurve whole = brep.m_curves_2d[c].nurbs();
                const double t =
                    whole.domain_start() +
                    (whole.domain_end() - whole.domain_start()) * std::get<2>(cut);
                NurbsCurve head = whole;
                NurbsCurve tail = whole;
                if (head.trim(whole.domain_start(), t) && tail.trim(t, whole.domain_end())) {
                    images[0][side] = brep.add_curve_2d(head);
                    images[1][side] = brep.add_curve_2d(tail);
                }
            }

            for (int piece = 0; piece < 2; piece++) {
                if (images[piece][0] < 0)
                    continue;

                int child = std::get<1>(cut);
                if (piece == 0)
                    child = std::get<0>(cut);
                brep.add_pcurve(
                    child,
                    pc.surface_index,
                    images[piece][0],
                    images[piece][1]
                );
            }
        }
    }
}

/// Find existing vertex near point p among edges of bound_refs, or create one.
int BRepBuilder::bound_vertex(const std::vector<int>& bound_refs, const Point& p) {
    const double lim = std::max(tolerance, r.uncertainty());
    for (int bid : bound_refs) {
        const int vref = vertex_loop_ref(r, bid);
        std::optional<Point> vpt;
        if (vref > 0)
            vpt = r.get_vertex_point(vref);

        if (vpt && vpt->distance(p) <= lim) {
            const int vertex = get_vertex(vref);
            reach[vertex] = std::max(reach[vertex], brep.m_vertices[vertex].point.distance(p));
            return vertex;
        }
    }

    return brep.add_vertex(p);
}

/// Return true when wire-oriented pcurves of two-edge face f retrace the same UV curve.
static bool digon_pcurves_coincide(
    const BRep& brep,
    int si,
    const BRepRef& er1,
    const BRepRef& er2
) {
    const BRepCurveOnSurface* u1 = brep.find_pcurve(er1.index, si);
    const BRepCurveOnSurface* u2 = brep.find_pcurve(er2.index, si);
    if (u1 == nullptr || u2 == nullptr)
        return false;

    const int i1 = u1->index_for(er1.orientation);
    const int i2 = u2->index_for(er2.orientation);
    if (i1 < 0 || i2 < 0)
        return false;

    const NurbsCurve& pc1 = brep.m_curves_2d[i1].nurbs();
    const NurbsCurve& pc2 = brep.m_curves_2d[i2].nurbs();
    double span = 0.0;
    double gap = 0.0;
    for (int k = 0; k <= 16; ++k) {
        const double s = static_cast<double>(k) / 16.0;
        double s1 = s;
        if (er1.orientation == BRepOrientation::Reversed)
            s1 = 1.0 - s;
        double s2 = 1.0 - s;
        if (er2.orientation == BRepOrientation::Reversed)
            s2 = s;
        const Point q1 = pc1.point_at(
            pc1.domain_start() + (pc1.domain_end() - pc1.domain_start()) * s1
        );
        const Point q2 = pc2.point_at(
            pc2.domain_start() + (pc2.domain_end() - pc2.domain_start()) * s2
        );
        span = std::max(span, q1.distance(pc1.point_at_start()));
        gap = std::max(gap, q1.distance(q2));
    }

    return gap <= 1e-4 * (1.0 + span);
}

/// Return true when two-edge face f encloses zero UV area and coincident 3D curves.
static bool is_coincident_digon_face(
    const BRep& brep,
    const BRepFace& f,
    double base_tol,
    bool& same_dir
) {
    if (f.wires.size() != 1)
        return false;

    const BRepWire& w = brep.m_wires[f.wires[0].index];
    if (w.edges.size() != 2 || w.edges[0].index == w.edges[1].index)
        return false;

    const BRepRef er1 = w.edges[0];
    const BRepRef er2 = w.edges[1];
    const BRepEdge& be1 = brep.m_edges[er1.index];
    const BRepEdge& be2 = brep.m_edges[er2.index];
    if (be1.degenerated || be2.degenerated || be1.curve_3d_index < 0 || be2.curve_3d_index < 0 ||
        be1.start_vertex == be1.end_vertex)
        return false;

    same_dir = be1.start_vertex == be2.start_vertex && be1.end_vertex == be2.end_vertex;
    const bool opp_dir = be1.start_vertex == be2.end_vertex && be1.end_vertex == be2.start_vertex;
    if (!same_dir && !opp_dir)
        return false;

    const NurbsCurve& c1 = brep.m_curves_3d[be1.curve_3d_index].nurbs();
    const NurbsCurve& c2 = brep.m_curves_3d[be2.curve_3d_index].nurbs();
    const double tol3 = 2.0 * std::max({base_tol, be1.tolerance, be2.tolerance});
    for (int k = 0; k <= 16; ++k) {
        const double f1 = static_cast<double>(k) / 16.0;
        double f2 = 1.0 - f1;
        if (same_dir)
            f2 = f1;
        const double t1 = c1.domain_start() + (c1.domain_end() - c1.domain_start()) * f1;
        const double t2 = c2.domain_start() + (c2.domain_end() - c2.domain_start()) * f2;
        if (c1.point_at(t1).distance(c2.point_at(t2)) > tol3)
            return false;
    }

    return digon_pcurves_coincide(
        brep,
        f.surface_index,
        er1,
        er2
    );
}

/// Transfer pcurves and wire references from duplicate digon edge e2 onto surviving edge e1.
static void merge_digon_duplicate_edge(
    BRep& brep,
    int digon_wire,
    int digon_srf,
    int e1,
    int e2,
    bool same_dir
) {
    brep.m_edges[e1].tolerance = std::max(brep.m_edges[e1].tolerance, brep.m_edges[e2].tolerance);
    const std::vector<BRepCurveOnSurface> e2_pcs = brep.m_edges[e2].pcurves;
    for (const BRepCurveOnSurface& pc : e2_pcs) {
        if (pc.surface_index == digon_srf || pc.curve_2d_index < 0 ||
            brep.find_pcurve(e1, pc.surface_index) != nullptr)
            continue;

        NurbsCurve c2 = brep.m_curves_2d[pc.curve_2d_index].nurbs();
        if (!same_dir && !c2.reverse())
            continue;

        brep.add_pcurve(e1, pc.surface_index, brep.add_curve_2d(c2));
    }

    std::vector<BRepCurveOnSurface>& e1_pcs = brep.m_edges[e1].pcurves;
    for (size_t k = 0; k < e1_pcs.size(); ++k) {
        if (e1_pcs[k].surface_index == digon_srf) {
            e1_pcs.erase(e1_pcs.begin() + static_cast<ptrdiff_t>(k));
            break;
        }
    }

    for (size_t wi = 0; wi < brep.m_wires.size(); ++wi) {
        if (static_cast<int>(wi) == digon_wire)
            continue;

        for (BRepRef& er : brep.m_wires[wi].edges) {
            if (er.index == e2) {
                er.index = e1;
                if (!same_dir)
                    er.orientation = brep_reverse(er.orientation);
            }
        }
    }
}

/// Compact removed faces and wires after welding zero-area digon sliver faces.
static void compact_welded_faces_and_wires(
    BRep& brep,
    std::vector<BRepRef>& face_refs,
    StepIds& ids,
    const std::vector<bool>& dead_face,
    const std::vector<bool>& dead_wire
) {
    std::vector<int> wire_map(brep.m_wires.size(), -1);
    int w_count = 0;
    for (size_t wi = 0; wi < brep.m_wires.size(); ++wi) {
        if (!dead_wire[wi]) {
            wire_map[wi] = w_count;
            if (static_cast<int>(wi) != w_count)
                brep.m_wires[w_count] = std::move(brep.m_wires[wi]);
            ++w_count;
        }
    }
    brep.m_wires.resize(w_count);

    std::vector<int> face_map(brep.m_faces.size(), -1);
    int f_count = 0;
    for (size_t fi = 0; fi < brep.m_faces.size(); ++fi) {
        if (dead_face[fi])
            continue;

        for (BRepRef& wr : brep.m_faces[fi].wires)
            wr.index = wire_map[wr.index];

        face_map[fi] = f_count;
        if (static_cast<int>(fi) != f_count) {
            brep.m_faces[f_count] = std::move(brep.m_faces[fi]);
            ids.faces[f_count] = ids.faces[fi];
        }
        ++f_count;
    }
    brep.m_faces.resize(f_count);
    ids.faces.resize(f_count);

    std::vector<BRepRef> kept_refs;
    for (const BRepRef& fr : face_refs) {
        if (fr.index >= 0 && face_map[fr.index] >= 0)
            kept_refs.push_back({face_map[fr.index], fr.orientation});
    }
    face_refs = std::move(kept_refs);
}

/// Return true when any active wire other than dw references both e1 and e2.
static bool any_other_wire_has_both(
    const BRep& brep,
    const std::vector<bool>& dead_wire,
    int dw,
    int e1,
    int e2
) {
    for (size_t wi = 0; wi < brep.m_wires.size(); ++wi) {
        if (static_cast<int>(wi) == dw || dead_wire[wi])
            continue;

        bool has1 = false;
        bool has2 = false;
        for (const BRepRef& er : brep.m_wires[wi].edges) {
            has1 = has1 || er.index == e1;
            has2 = has2 || er.index == e2;
        }
        if (has1 && has2)
            return true;
    }

    return false;
}

/// Weld zero-area two-edge duplicate-curve digon faces onto a single shared edge.
void BRepBuilder::weld_digon_sliver_faces(StepIds& ids) {
    if (brep.m_faces.size() <= 2)
        return;

    const double base_tol = std::max(tolerance, r.uncertainty());
    std::vector<bool> dead_face(brep.m_faces.size(), false);
    std::vector<bool> dead_wire(brep.m_wires.size(), false);
    bool welded = false;

    for (size_t fi = 0; fi < brep.m_faces.size(); ++fi) {
        bool same_dir = false;
        const bool is_digon = is_coincident_digon_face(
            brep,
            brep.m_faces[fi],
            base_tol,
            same_dir
        );
        if (!is_digon)
            continue;

        const int dw = brep.m_faces[fi].wires[0].index;
        const int e1 = brep.m_wires[dw].edges[0].index;
        const int e2 = brep.m_wires[dw].edges[1].index;
        const bool shared = any_other_wire_has_both(
            brep,
            dead_wire,
            dw,
            e1,
            e2
        );
        if (shared)
            continue;

        merge_digon_duplicate_edge(
            brep,
            dw,
            brep.m_faces[fi].surface_index,
            e1,
            e2,
            same_dir
        );
        dead_face[fi] = true;
        dead_wire[dw] = true;
        welded = true;
    }

    if (welded) {
        compact_welded_faces_and_wires(
            brep,
            face_refs,
            ids,
            dead_face,
            dead_wire
        );
    }
}

/// Return true when edge ei has point-like UV span on wire edges of surface si.
static bool is_wire_uv_spot(
    const BRep& brep,
    int si,
    const std::vector<BRepRef>& edges,
    int ei
) {
    int count = 0;
    for (const BRepRef& er : edges) {
        if (er.index == ei)
            ++count;
    }
    if (count == 0)
        return true;
    if (count > 1 || edges.size() < 4)
        return false;

    double perim = 0.0;
    double self_uv = 0.0;
    for (const BRepRef& er : edges) {
        const BRepCurveOnSurface* pc = brep.find_pcurve(er.index, si);
        if (pc == nullptr || pc->index_for(er.orientation) < 0)
            return false;

        const NurbsCurve& c2 = brep.m_curves_2d[pc->index_for(er.orientation)].nurbs();
        const double seg = c2.length();
        perim += seg;
        if (er.index == ei)
            self_uv = seg;
    }

    return perim > 0.0 && self_uv <= 1e-3 * perim;
}

/// Return true when edge ei is a tolerance-subsumed UV spot on every incident face wire.
static bool is_spot_micro_edge(const BRep& brep, int ei) {
    const BRepEdge& e = brep.m_edges[ei];
    if (e.degenerated || e.curve_3d_index < 0 || e.start_vertex == e.end_vertex ||
        !(e.tolerance > 0.0))
        return false;

    if (!(brep.m_curves_3d[e.curve_3d_index].nurbs().length() < e.tolerance))
        return false;

    for (size_t oi = 0; oi < brep.m_edges.size(); ++oi) {
        if (static_cast<int>(oi) == ei || brep.m_edges[oi].degenerated)
            continue;

        const BRepEdge& oe = brep.m_edges[oi];
        const bool same_pair =
            (oe.start_vertex == e.start_vertex && oe.end_vertex == e.end_vertex) ||
            (oe.start_vertex == e.end_vertex && oe.end_vertex == e.start_vertex);
        if (same_pair)
            return false;
    }

    bool referenced = false;
    for (const BRepFace& f : brep.m_faces) {
        for (const BRepRef& wr : f.wires) {
            const std::vector<BRepRef>& edges = brep.m_wires[wr.index].edges;
            for (const BRepRef& er : edges) {
                if (er.index == ei)
                    referenced = true;
            }
            const bool ok = is_wire_uv_spot(
                brep,
                f.surface_index,
                edges,
                ei
            );
            if (!ok)
                return false;
        }
    }

    return referenced;
}

/// Collapse tolerance-subsumed spot micro-edges into their midpoint vertex ball.
void BRepBuilder::collapse_spot_micro_edges() {
    bool progress = true;
    while (progress) {
        progress = false;
        for (size_t ei = 0; ei < brep.m_edges.size(); ++ei) {
            if (!is_spot_micro_edge(brep, static_cast<int>(ei)))
                continue;

            const BRepEdge& e = brep.m_edges[ei];
            const int v_keep = e.start_vertex;
            const int v_drop = e.end_vertex;
            const Point p_keep = brep.m_vertices[v_keep].point;
            const Point p_drop = brep.m_vertices[v_drop].point;
            const Point p_mid(
                0.5 * (p_keep[0] + p_drop[0]),
                0.5 * (p_keep[1] + p_drop[1]),
                0.5 * (p_keep[2] + p_drop[2])
            );
            const double half = 0.5 * p_keep.distance(p_drop);
            const double tol_keep = std::max({
                vertex_tolerance(v_keep) + half,
                vertex_tolerance(v_drop) + half,
                e.tolerance + half,
            });
            brep.m_vertices[v_keep].point = p_mid;
            brep.m_vertices[v_keep].tolerance = std::max(
                brep.m_vertices[v_keep].tolerance,
                tol_keep
            );
            held_tolerance[v_keep] = std::max(held_tolerance[v_keep], tol_keep);
            reach[v_keep] = std::max(reach[v_keep], tol_keep);

            for (BRepWire& w : brep.m_wires) {
                for (size_t k = 0; k < w.edges.size();) {
                    if (w.edges[k].index == static_cast<int>(ei))
                        w.edges.erase(w.edges.begin() + static_cast<ptrdiff_t>(k));
                    else
                        ++k;
                }
            }

            for (size_t oi = 0; oi < brep.m_edges.size(); ++oi) {
                if (oi == ei)
                    continue;
                if (brep.m_edges[oi].start_vertex == v_drop)
                    brep.m_edges[oi].start_vertex = v_keep;
                if (brep.m_edges[oi].end_vertex == v_drop)
                    brep.m_edges[oi].end_vertex = v_keep;
            }

            progress = true;
            break;
        }
    }
}

/// Remove split parent and unreferenced edges from exported StepIds mapping.
void BRepBuilder::drop_split_edges(StepIds& ids) {
    int initial = 0;
    if (!brep.m_wires.empty())
        initial = -1;

    std::vector<int> index(brep.m_edges.size(), initial);
    for (const std::pair<const int, std::tuple<int, int, double>>& kv : splits)
        index[kv.first] = -1;

    for (const BRepWire& w : brep.m_wires) {
        for (const BRepRef& e : w.edges)
            index[e.index] = 0;
    }

    int count = 0;
    for (size_t e = 0; e < index.size(); e++) {
        if (index[e] == 0) {
            index[e] = count;
            std::swap(brep.m_edges[count], brep.m_edges[e]);
            std::swap(ids.edges[count++], ids.edges[e]);
        }
    }

    brep.m_edges.resize(count);
    ids.edges.resize(count);
    for (BRepWire& w : brep.m_wires) {
        for (BRepRef& e : w.edges)
            e.index = index[e.index];
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// BRepBuilder missing seams, natural bounds, and pcurve tolerances
// ═══════════════════════════════════════════════════════════════════════════

/// Return loop-oriented start vertex index of LoopEdge le in brep.
static int loop_edge_start_vertex(const BRep& brep, const LoopEdge& le) {
    if (le.reversed)
        return brep.m_edges[le.edge_idx].end_vertex;
    return brep.m_edges[le.edge_idx].start_vertex;
}

/// Return 3D start point of LoopEdge le along its loop traversal direction.
static Point loop_edge_start_foot(const BRep& brep, const LoopEdge& le) {
    const NurbsCurve& w = brep.m_curves_3d[brep.m_edges[le.edge_idx].curve_3d_index].nurbs();
    if (le.reversed)
        return w.point_at_end();
    return w.point_at_start();
}

/// Return net U parameter winding across sampled edges of loop lp.
static double loop_u_turn(const Loop& lp) {
    return loop_edge_last_uv(lp.edges.back())[0] - loop_edge_first_uv(lp.edges.front())[0];
}

/// Return wrapped azimuth angle in [-pi, pi] of BRep vertex v on analytic face an.
static double analytic_vertex_angle(
    const BRep& brep,
    const AnFace& an,
    int v
) {
    return std::remainder(std::get<0>(an_st_of(an, brep.m_vertices[v].point)), 2.0 * PI);
}

/// Return effective radial scale at BRep vertex v on analytic surface an.
static double analytic_vertex_rho(
    const BRep& brep,
    const AnFace& an,
    int v
) {
    const Vector d = brep.m_vertices[v].point - an.a.origin;
    return std::max(an.radius, std::hypot(d.dot(an.a.ax), d.dot(an.a.ay)));
}

/// Return true when start vertex of le lies on seam azimuth angle s within tolerance.
static bool analytic_edge_on_seam(
    const BRep& brep,
    const AnFace& an,
    const LoopEdge& le,
    double s,
    double tolerance
) {
    const int v = loop_edge_start_vertex(brep, le);
    const double ang_diff = std::abs(
        std::remainder(analytic_vertex_angle(brep, an, v) - s, 2.0 * PI)
    );
    return ang_diff * analytic_vertex_rho(brep, an, v) <= tolerance;
}

/// Return true when any edge start vertex in lp lies on seam angle s within tolerance.
static bool analytic_loop_has_seam(
    const BRep& brep,
    const AnFace& an,
    const Loop& lp,
    double s,
    double tolerance
) {
    for (const LoopEdge& le : lp.edges) {
        if (analytic_edge_on_seam(brep, an, le, s, tolerance))
            return true;
    }

    return false;
}

/// Return monotonic axial or toroidal meridian height of point p relative to pa.
static double analytic_seam_height(
    const AnFace& an,
    const Point& pa,
    bool up,
    const Point& p
) {
    const double t = std::get<1>(an_st_of(an, p));
    if (an.kind != 5)
        return t;

    const double t0 = std::get<1>(an_st_of(an, pa));
    double delta = t0 - t;
    if (up)
        delta = t - t0;
    return std::fmod(delta + 4.0 * PI, 2.0 * PI);
}

/// Remove emptied loops from vector loops while preserving relative order.
static void erase_empty_loops(std::vector<Loop>& loops) {
    std::vector<Loop> kept;
    kept.reserve(loops.size());
    for (Loop& lp : loops) {
        if (!lp.edges.empty())
            kept.push_back(std::move(lp));
    }

    loops = std::move(kept);
}

/// Split non-winding hole loops crossing seam angle best and extract any intersected hole halves.
static void split_holes_along_analytic_seam(
    BRepBuilder& builder,
    const BRep& brep,
    std::vector<Loop>& loops,
    const std::vector<size_t>& around,
    const AnFace& an,
    double best,
    bool up,
    bool has_second_loop,
    const Point& pa,
    const Point& pb,
    double tolerance,
    std::vector<LoopEdge> (&halves)[2],
    std::vector<Point>& cuts,
    std::vector<int>& ends
) {
    for (size_t k = 0; k < loops.size(); k++) {
        if (std::find(around.begin(), around.end(), k) != around.end())
            continue;

        Loop& lp = loops[k];
        for (size_t count = 0; count != lp.edges.size();) {
            count = lp.edges.size();
            builder.split_at_angle(lp, an, best);
        }

        std::vector<size_t> at_seam;
        for (size_t e = 0; e < lp.edges.size(); e++) {
            if (analytic_edge_on_seam(brep, an, lp.edges[e], best, tolerance))
                at_seam.push_back(e);
        }

        if (!has_second_loop || cuts.size() > 2 || at_seam.size() != 2)
            continue;

        const Point p0 = brep.m_vertices[loop_edge_start_vertex(brep, lp.edges[at_seam[0]])].point;
        const Point p1 = brep.m_vertices[loop_edge_start_vertex(brep, lp.edges[at_seam[1]])].point;
        const double ha = analytic_seam_height(an, pa, up, pa);
        const double hb = analytic_seam_height(an, pa, up, pb);
        const double h0 = analytic_seam_height(an, pa, up, p0);
        const double h1 = analytic_seam_height(an, pa, up, p1);
        if (!((h0 - ha) * (h0 - hb) < 0.0 && (h1 - ha) * (h1 - hb) < 0.0))
            continue;

        const bool flip = std::abs(h1 - ha) < std::abs(h0 - ha);
        size_t near_idx = at_seam[0];
        size_t far_idx = at_seam[1];
        Point c_near = p0;
        Point c_far = p1;
        if (flip) {
            near_idx = at_seam[1];
            far_idx = at_seam[0];
            c_near = p1;
            c_far = p0;
        }

        std::rotate(
            lp.edges.begin(),
            lp.edges.begin() + static_cast<ptrdiff_t>(near_idx),
            lp.edges.end()
        );
        const size_t split = (far_idx + lp.edges.size() - near_idx) % lp.edges.size();
        halves[0].assign(lp.edges.begin(), lp.edges.begin() + static_cast<ptrdiff_t>(split));
        halves[1].assign(lp.edges.begin() + static_cast<ptrdiff_t>(split), lp.edges.end());
        cuts.insert(cuts.begin() + 1, {c_near, c_far});
        ends.insert(
            ends.begin() + 1,
            {
                loop_edge_start_vertex(brep, lp.edges[0]),
                loop_edge_start_vertex(brep, lp.edges[split]),
            }
        );
        lp.edges.clear();
    }
}

/// Connect open winding loops across periodic seams on analytic surface an.
void BRepBuilder::join_seamless(
    std::vector<Loop>& loops,
    const AnFace& an,
    const std::vector<int>& bound_refs
) {
    std::vector<size_t> around;
    for (size_t k = 0; k < loops.size(); k++) {
        if (std::abs(std::abs(loop_u_turn(loops[k])) - 2.0 * PI) <= 1e-2 && !seamed(loops[k]))
            around.push_back(k);
    }

    const bool cone_cap = around.size() == 1 && an.kind == 3 && std::abs(std::sin(an.r2)) > 1e-12;
    if (around.size() != 2 && !(around.size() == 1 && an.kind == 4) && !cone_cap)
        return;

    Loop a = loops[around[0]];
    Loop b;
    if (around.size() == 2)
        b = loops[around[1]];

    const bool up = loop_u_turn(a) > 0.0;
    if (!b.edges.empty() && up == (loop_u_turn(b) > 0.0)) {
        std::reverse(b.edges.begin(), b.edges.end());
        for (LoopEdge& le : b.edges)
            le.reversed = !le.reversed;
    }

    double best = INFINITY;
    bool shared = false;
    const std::array<const Loop*, 2> candidates = {&a, &b};
    for (const Loop* lp : candidates) {
        const Loop* other_lp = &a;
        if (lp == &a)
            other_lp = &b;

        for (const LoopEdge& le : lp->edges) {
            const double s = analytic_vertex_angle(brep, an, loop_edge_start_vertex(brep, le));
            const bool both = analytic_loop_has_seam(
                brep,
                an,
                *other_lp,
                s,
                tolerance
            );
            if (both > shared || (both == shared && std::abs(s) < std::abs(best))) {
                best = s;
                shared = both;
            }
        }
    }

    for (size_t count = 0; count != a.edges.size();) {
        count = a.edges.size();
        split_at_angle(a, an, best);
    }
    if (!b.edges.empty()) {
        for (size_t count = 0; count != b.edges.size();) {
            count = b.edges.size();
            split_at_angle(b, an, best);
        }
    }

    size_t i = a.edges.size();
    for (size_t ia = 0; ia < a.edges.size(); ++ia) {
        if (analytic_edge_on_seam(brep, an, a.edges[ia], best, tolerance)) {
            i = ia;
            break;
        }
    }

    size_t j = b.edges.size();
    for (size_t jb = 0; jb < b.edges.size(); ++jb) {
        if (analytic_edge_on_seam(brep, an, b.edges[jb], best, tolerance)) {
            j = jb;
            break;
        }
    }

    if (i == a.edges.size() || (!b.edges.empty() && j == b.edges.size()))
        return;

    for (size_t ia = 0; ia < a.edges.size(); ia++) {
        for (size_t jb = 0; jb < b.edges.size(); jb++) {
            if (!analytic_edge_on_seam(brep, an, a.edges[ia], best, tolerance) ||
                !analytic_edge_on_seam(brep, an, b.edges[jb], best, tolerance))
                continue;

            const double cand_dist = loop_edge_start_foot(brep, a.edges[ia]).distance(
                loop_edge_start_foot(brep, b.edges[jb])
            );
            const double cur_dist = loop_edge_start_foot(brep, a.edges[i]).distance(
                loop_edge_start_foot(brep, b.edges[j])
            );
            if (cand_dist < cur_dist) {
                i = ia;
                j = jb;
            }
        }
    }

    double pole_t = -PI_2;
    if (cone_cap)
        pole_t = -an.radius / std::sin(an.r2);
    else if (up)
        pole_t = PI_2;

    const Point pole = an_eval(an, best, pole_t);
    const Point pa = loop_edge_start_foot(brep, a.edges[i]);
    Point pb = pole;
    int end_v = -1;
    if (b.edges.empty()) {
        end_v = bound_vertex(bound_refs, pole);
    } else {
        pb = loop_edge_start_foot(brep, b.edges[j]);
        end_v = loop_edge_start_vertex(brep, b.edges[j]);
    }

    std::vector<LoopEdge> halves[2];
    std::vector<Point> cuts = {pa, pb};
    std::vector<int> ends = {loop_edge_start_vertex(brep, a.edges[i]), end_v};
    split_holes_along_analytic_seam(
        *this,
        brep,
        loops,
        around,
        an,
        best,
        up,
        !b.edges.empty(),
        pa,
        pb,
        tolerance,
        halves,
        cuts,
        ends
    );

    std::vector<LoopEdge> seams;
    for (size_t k = 0; k < cuts.size(); k += 2) {
        LoopEdge seam;
        const NurbsCurve sc = seam_curve(
            an,
            best,
            cuts[k],
            cuts[k + 1],
            up
        );
        seam.edge_idx = brep.add_edge(brep.add_curve_3d(sc), ends[k], ends[k + 1]);
        seams.push_back(seam);
    }

    std::vector<LoopEdge> uses(a.edges.begin() + static_cast<ptrdiff_t>(i), a.edges.end());
    uses.insert(uses.end(), a.edges.begin(), a.edges.begin() + static_cast<ptrdiff_t>(i));
    for (size_t k = 0; k < seams.size(); k++) {
        uses.push_back(seams[k]);
        if (k == 0)
            uses.insert(uses.end(), halves[0].begin(), halves[0].end());
    }

    uses.insert(uses.end(), b.edges.begin() + static_cast<ptrdiff_t>(j), b.edges.end());
    uses.insert(uses.end(), b.edges.begin(), b.edges.begin() + static_cast<ptrdiff_t>(j));

    for (size_t k = seams.size(); k-- > 0;) {
        seams[k].reversed = true;
        if (b.edges.empty())
            uses.insert(uses.begin(), seams[k]);
        else
            uses.push_back(seams[k]);

        if (k == 1)
            uses.insert(uses.end(), halves[1].begin(), halves[1].end());
    }

    Loop joined_lp;
    joined_lp.is_outer = true;
    joined_lp.projected = true;
    for (LoopEdge le : uses) {
        le.uv = use_st(
            an,
            joined_lp,
            le.edge_idx,
            le.reversed
        );
        joined_lp.edges.push_back(le);
    }

    if (!b.edges.empty())
        loops[around[1]].edges.clear();
    loops[around[0]] = joined_lp;

    for (Loop& lp : loops)
        lp.is_outer = &lp == &loops[around[0]];

    erase_empty_loops(loops);
}

/// Find widest hole-free periodic angle along axis d for natural sphere or torus seam.
static double free_natural_seam_angle(const std::vector<Loop>& loops, int d) {
    const double turn = 2.0 * PI;
    std::vector<std::pair<double, double>> spans;

    for (const Loop& lp : loops) {
        double s0 = 0.0;
        double s1 = 0.0;
        double t0 = 0.0;
        double t1 = 0.0;
        std::tie(s0, s1, t0, t1) = loop_bounds(lp);

        double lo = t0;
        double hi = t1;
        if (d == 0) {
            lo = s0;
            hi = s1;
        }

        const double from = lo - turn * std::floor(lo / turn);
        spans.push_back({from, from + hi - lo});
    }

    std::sort(spans.begin(), spans.end());
    const size_t n = spans.size();
    double end = -INFINITY;
    double width = 0.0;
    double best = NAN;

    for (size_t k = 0; k <= 2 * n; k++) {
        const double next = spans[k % n].first + turn * (k / n);
        const double zero = turn * std::ceil(end / turn);
        if (k > n && end + 1e-6 < zero && zero < next - 1e-6)
            return 0.0;

        if (k > n && next - end > width) {
            width = next - end;
            best = end + 0.5 * width;
        }

        end = std::max(end, spans[k % n].second + turn * (k / n));
    }

    return best;
}

/// Synthesize missing natural polar or periodic boundary loops on analytic face.
void BRepBuilder::add_natural_bound(
    std::vector<Loop>& loops,
    const AnFace& an,
    const std::vector<int>& bound_refs
) {
    const double turn = 2.0 * PI;
    if (an.kind < 4 || loops.empty())
        return;

    for (const Loop& lp : loops) {
        const Vector open =
            loop_edge_last_uv(lp.edges.back()) -
            loop_edge_first_uv(lp.edges.front());
        double s0 = 0.0;
        double s1 = 0.0;
        double t0 = 0.0;
        double t1 = 0.0;
        std::tie(s0, s1, t0, t1) = loop_bounds(lp);

        if (std::max(std::abs(open[0]), std::abs(open[1])) > PI ||
            !(loop_area(lp) < 0.0) || seamed(lp) ||
            (an.kind == 4 && std::max(-t0, t1) > PI_2 - 1e-9))
            return;
    }

    const double s = free_natural_seam_angle(loops, 0);
    double t = 0.0;
    if (an.kind == 5)
        t = free_natural_seam_angle(loops, 1);

    if (std::isnan(s) || std::isnan(t))
        throw std::runtime_error(
            "the holes of a whole sphere or torus leave no angle free for its seam"
        );

    Loop whole;
    whole.is_outer = true;
    whole.projected = true;

    if (an.kind == 4) {
        const Point south = an_eval(an, s, -PI_2);
        const Point north = an_eval(an, s, PI_2);
        const int lower = bound_vertex(bound_refs, south);
        const int upper = bound_vertex(bound_refs, north);
        const NurbsCurve sc = seam_curve(
            an,
            s,
            south,
            north
        );
        const int seam = brep.add_edge(brep.add_curve_3d(sc), lower, upper);

        const std::array<std::pair<bool, double>, 2> runs = {{
            {true, 0.0},
            {false, turn},
        }};
        for (const std::pair<bool, double>& item : runs) {
            LoopEdge le;
            le.edge_idx = seam;
            le.reversed = item.first;
            le.uv = use_st(
                an,
                whole,
                seam,
                item.first
            );
            shift_loop_edge(le, item.second, 0.0);
            whole.edges.push_back(le);
        }
    } else {
        const Point corner = an_eval(an, s, t);
        const int vertex = bound_vertex(bound_refs, corner);
        Axis2 ring = an.a;
        ring.origin = ring.origin + ring.az * (an.r2 * std::sin(t));
        const NurbsCurve ring_crv = circle_nurbs(
            ring,
            an.radius + an.r2 * std::cos(t),
            corner,
            corner
        );
        const NurbsCurve tube_crv = seam_curve(
            an,
            s,
            corner,
            corner
        );
        const int around = brep.add_edge(brep.add_curve_3d(ring_crv), vertex, vertex);
        const int tube = brep.add_edge(brep.add_curve_3d(tube_crv), vertex, vertex);

        const std::array<bool, 2> dirs = {false, true};
        for (bool rev : dirs) {
            const std::array<int, 2> seam_edges = {around, tube};
            for (int eid : seam_edges) {
                LoopEdge le;
                le.edge_idx = eid;
                le.reversed = rev;
                le.uv = use_st(
                    an,
                    whole,
                    eid,
                    rev
                );
                whole.edges.push_back(le);
            }
        }
    }

    const std::tuple<double, double, double, double> from = loop_bounds(whole);
    for (Loop& lp : loops) {
        const std::tuple<double, double, double, double> at = loop_bounds(lp);
        lp.is_outer = false;
        const double su = -turn * std::floor((std::get<0>(at) - std::get<0>(from)) / turn);
        double sv = 0.0;
        if (an.kind == 5)
            sv = -turn * std::floor((std::get<2>(at) - std::get<2>(from)) / turn);

        for (LoopEdge& le : lp.edges)
            shift_loop_edge(le, su, sv);
    }

    loops.insert(loops.begin(), whole);
}

/// Return true when loop edge le departs from a pole or apex of an.
bool BRepBuilder::leaves_pole(
    const AnFace& an,
    const LoopEdge& le,
    double precision
) const {
    const int vertex = loop_edge_start_vertex(brep, le);
    return an_pole_near(
        an,
        brep.m_vertices[vertex].point,
        std::max(precision, vertex_tolerance(vertex))
    );
}

/// Select index of forward seam pcurve from a pair of candidate seam pcurves.
int BRepBuilder::forward_seam(const std::vector<NurbsCurve>& curves) {
    const Point a = curves[0].point_at_start();
    const Point b = curves[0].point_at_end();
    const Point m0 = curves[0].point_at(curves[0].domain_middle());
    const Point m1 = curves[1].point_at(curves[1].domain_middle());

    int varying = 0;
    if (std::abs(b[1] - a[1]) > std::abs(b[0] - a[0]))
        varying = 1;

    const bool maximum = (varying == 1) == (b[varying] > a[varying]);
    if ((m0[1 - varying] > m1[1 - varying]) == maximum)
        return 0;

    return 1;
}

/// Evaluate 3D distance from lifted 2D pcurve pc at parameter t to target point p.
static double lifted_pcurve_distance(
    const NurbsCurve& pc,
    const SupportView& support,
    double t,
    const Point& p
) {
    const Point q = pc.point_at(t);
    return Point(support.point(q[0], q[1])).distance(p);
}

/// Find parameter on 2D pcurve pc whose lifted 3D point lies nearest to p.
double BRepBuilder::nearest_parameter(
    const NurbsCurve& pc,
    const SupportView& support,
    const Point& p
) {
    double first = 0.0;
    double last = 0.0;
    std::tie(first, last) = pc.domain();

    const int span_count = static_cast<int>(
        support.get_span_vector(0).size() + support.get_span_vector(1).size()
    );
    const int count = std::max(32 * std::max(1, pc.cv_count()), 16 * span_count);
    int best = 0;
    double least = INFINITY;

    for (int i = 0; i <= count; ++i) {
        const double ti = std::lerp(first, last, static_cast<double>(i) / count);
        const double d = lifted_pcurve_distance(
            pc,
            support,
            ti,
            p
        );
        if (d < least) {
            least = d;
            best = i;
        }
    }

    const double golden = 0.5 * (std::sqrt(5.0) - 1.0);
    double a = std::lerp(first, last, std::max(0, best - 1) / static_cast<double>(count));
    double b = std::lerp(first, last, std::min(count, best + 1) / static_cast<double>(count));
    for (int i = 0; i < 48; ++i) {
        const double step = golden * (b - a);
        const double d_lo = lifted_pcurve_distance(
            pc,
            support,
            b - step,
            p
        );
        const double d_hi = lifted_pcurve_distance(
            pc,
            support,
            a + step,
            p
        );
        if (d_lo < d_hi)
            b = a + step;
        else
            a = b - step;
    }

    const double t = 0.5 * (a + b);
    const double d_mid = lifted_pcurve_distance(
        pc,
        support,
        t,
        p
    );
    if (d_mid < least)
        return t;

    return std::lerp(first, last, static_cast<double>(best) / count);
}

/// Refine UV preimage of point p on swept surface s near guess.
Point BRepBuilder::local_swept_uv(
    const Surface& s,
    const Point& p,
    const Point& guess,
    bool axial_p
) {
    double u = guess[0];
    double v = guess[1];
    for (int it = 0; it < 10; ++it) {
        const std::vector<Vector> d = s.evaluate(u, v, 1);
        const Vector err(p[0] - d[0][0], p[1] - d[0][1], p[2] - d[0][2]);
        const double rem = err.magnitude();
        if (rem <= 1e-14)
            break;

        Vector su = d[2];
        if (axial_p)
            su = Vector(0, 0, 0);
        const Vector sv = d[1];
        const double guu = su.dot(su);
        const double guv = su.dot(sv);
        const double gvv = sv.dot(sv);
        const double ru = su.dot(err);
        const double rv = sv.dot(err);
        const double det = guu * gvv - guv * guv;

        double du = 0.0;
        double dv = 0.0;
        if (std::abs(det) > 1e-24 * (guu * gvv + 1e-30)) {
            du = (gvv * ru - guv * rv) / det;
            dv = (guu * rv - guv * ru) / det;
        } else if (gvv > 1e-24) {
            dv = rv / gvv;
        } else if (guu > 1e-24) {
            du = ru / guu;
        } else {
            break;
        }

        const double step = std::hypot(du, dv);
        if (step > 0.5) {
            du *= 0.5 / step;
            dv *= 0.5 / step;
        }

        double alpha = 1.0;
        for (int ls = 0; ls < 6 && alpha > 1.0 / 32.0; ++ls) {
            if (s.point_at(u + alpha * du, v + alpha * dv).distance(p) < rem)
                break;
            alpha *= 0.5;
        }

        if (s.point_at(u + alpha * du, v + alpha * dv).distance(p) >= rem)
            break;

        u += alpha * du;
        v += alpha * dv;
        if (std::hypot(alpha * du, alpha * dv) <= 1e-14)
            break;
    }

    if (s.point_at(u, v).distance(p) > 1e-2 * (1.0 + p.distance(Point(0, 0, 0)))) {
        std::pair<double, double> uv = s.closest_parameters(p);
        double u_raw = uv.first;
        if (axial_p)
            u_raw = guess[0];

        uv = s.adjusted(u_raw, uv.second, {guess[0], guess[0], guess[1], guess[1]});
        return Point(uv.first, uv.second, 0.0);
    }

    return Point(u, v, 0.0);
}

/// Trim oversized source pcurve pc to match endpoints of 3D edge curve world.
NurbsCurve BRepBuilder::trim_loose_pcurve(
    const NurbsCurve& pc,
    const NurbsCurve& world,
    const SupportView& support,
    bool whole_loop,
    int edge
) const {
    const BRepEdge& be = brep.m_edges[edge];
    if (!whole_loop || be.start_vertex == be.end_vertex || !support.is_valid() || !pc.is_valid())
        return pc;

    const SupportLift lift(support);
    double a = 0.0;
    double b = 0.0;
    std::tie(a, b) = pc.domain();
    const Point first = pc.point_at(a);
    const Point last = pc.point_at(b);
    const double t0 = nearest_parameter(pc, support, world.point_at_start());
    const double t1 = nearest_parameter(pc, support, world.point_at_end());
    const double lo = std::min(t0, t1);
    const double hi = std::max(t0, t1);

    NurbsCurve cut = pc;
    if (!(hi - lo > 1e-9 && cut.trim(lo, hi) && (t0 < t1 || cut.reverse())))
        cut = pc;

    if (lift(first[0], first[1]).distance(lift(last[0], last[1])) > tolerance)
        return cut;

    NurbsCurve across = pc;
    NurbsCurve head = pc;
    const bool after = b - hi > 1e-9 && across.trim(hi, b);
    const bool before = lo - a > 1e-9 && head.trim(a, lo);
    for (int i = 0; after && before && i < head.cv_count(); ++i) {
        double x = 0.0;
        double y = 0.0;
        double z = 0.0;
        double w = 0.0;
        std::tie(x, y, z, w) = head.get_cv_4d(i);
        const bool set_ok = head.set_cv_4d(
            i,
            x + (last[0] - first[0]) * w,
            y + (last[1] - first[1]) * w,
            z,
            w
        );
        if (!set_ok)
            return cut;
    }

    if (after && before)
        across = joined(across, head);
    else if (!after && before)
        across = head;
    else if (!after)
        across = NurbsCurve();

    if (across.is_valid() && (t1 < t0 || across.reverse()) &&
        control_deviation(world, across, lift) < control_deviation(world, cut, lift))
        return across;

    return cut;
}

/// Shift closed NURBS surface seam away from interior pcurves when needed.
NurbsSurface BRepBuilder::seam_off_pcurves(
    const std::vector<int>& bound_refs,
    int surface_ref,
    bool same_sense,
    const NurbsSurface& srf
) {
    NurbsSurface out = srf;
    double tau_u = 0.0;
    double tau_v = 0.0;
    std::tie(tau_u, tau_v) = surface_periods(srf);

    for (int d = 0; d < 2; d++) {
        double tau = tau_v;
        if (d == 0)
            tau = tau_u;
        const double s0 = srf.domain(d).first;
        if (!(tau > 0.0) || !srf.is_clamped(d, 2))
            continue;

        std::vector<std::pair<double, double>> spans;
        bool past = false;
        for (int bid : bound_refs) {
            const std::optional<Bound> b = bound_loop(r, bid);
            if (!b)
                continue;

            bool at_lo = false;
            bool at_hi = false;
            for (const std::pair<int, bool>& use : bound_uses(r, *b, same_sense)) {
                const int ei = get_edge(use.first);
                const NurbsCurve& w = brep.m_curves_3d[brep.m_edges[ei].curve_3d_index].nurbs();
                const std::vector<NurbsCurve> orig = r.original_pcurves(
                    edge_geom_id(r, use.first),
                    surface_ref,
                    w
                );
                for (const NurbsCurve& pc : orig) {
                    double lo = 1e300;
                    double hi = -1e300;
                    for (const Point& p : sample_nurbs(pc, 48)) {
                        lo = std::min(lo, p[d]);
                        hi = std::max(hi, p[d]);
                    }

                    const double shift = tau * std::floor((0.5 * (lo + hi) - s0) / tau);
                    lo -= shift;
                    hi -= shift;
                    past = past || lo < s0 - 1e-9 * tau || hi > s0 + tau + 1e-9 * tau;
                    at_lo = at_lo || lo <= s0 + 1e-5 * tau;
                    at_hi = at_hi || hi >= s0 + tau - 1e-5 * tau;

                    const std::array<double, 3> shifts = {-tau, 0.0, tau};
                    for (double k : shifts)
                        spans.push_back({lo + k, hi + k});
                }
            }

            past = past || (at_lo && at_hi);
        }

        if (!past)
            continue;

        std::sort(spans.begin(), spans.end());
        double reach_hi = spans[0].second;
        double widest = 0.0;
        double mid = 0.0;
        for (const std::pair<double, double>& sp : spans) {
            if (sp.first - reach_hi > widest) {
                widest = sp.first - reach_hi;
                mid = 0.5 * (sp.first + reach_hi);
            }
            reach_hi = std::max(reach_hi, sp.second);
        }

        if (widest > 1e-5 * tau) {
            const double split_at = mid - tau * std::floor((mid - s0) / tau);
            const NurbsSurface moved = seam_moved(
                out,
                d,
                split_at,
                tau
            );
            if (moved.is_valid())
                out = moved;
        }
    }

    return out;
}

/// Return current effective tolerance of BRep vertex.
double BRepBuilder::vertex_tolerance(int vertex) const {
    double value = tolerance;
    const std::array<const std::map<int, double>*, 3> sources = {
        &held_tolerance,
        &reach,
        &vertex_reach,
    };
    for (const std::map<int, double>* from : sources) {
        const std::map<int, double>::const_iterator it = from->find(vertex);
        if (it != from->end())
            value = std::max(value, it->second);
    }

    return value;
}

/// Update edge and vertex tolerances from pcurve deviation on support.
void BRepBuilder::hold(const PendingEdge& use, const SupportView& support) {
    const BRepEdge& e = brep.m_edges[use.edge];
    const Point ends[2] = {use.c2d.point_at_start(), use.c2d.point_at_end()};
    for (int k = 0; k < 2; ++k) {
        int vertex = e.start_vertex;
        if ((k == 0) == use.reversed)
            vertex = e.end_vertex;

        const Point lifted(support.point(ends[k][0], ends[k][1]));
        held_tolerance[vertex] = std::max(
            held_tolerance[vertex],
            lifted.distance(brep.m_vertices[vertex].point)
        );
    }
}

/// Evaluate NURBS surface s on boundary side along axis d at transverse parameter t.
static Point eval_surface_side(
    const NurbsSurface& s,
    int d,
    double side,
    double t
) {
    if (d == 0)
        return Point(s.point(side, t));
    return Point(s.point(t, side));
}

/// Return true when 3D point p lies on a collapsed pole boundary of s.
bool BRepBuilder::at_pole(
    const NurbsSurface& s,
    const Point& p,
    double reach_lim
) {
    for (int d = 0; d < 2; ++d) {
        const std::pair<double, double> dom = s.domain(d);
        const std::array<double, 2> sides = {dom.first, dom.second};
        double lo = 0.0;
        double hi = 0.0;
        std::tie(lo, hi) = s.domain(1 - d);

        for (double side : sides) {
            const Point first = eval_surface_side(
                s,
                d,
                side,
                lo
            );
            const Point middle = eval_surface_side(
                s,
                d,
                side,
                0.5 * (lo + hi)
            );
            const Point last = eval_surface_side(
                s,
                d,
                side,
                hi
            );
            const double span = std::max({
                first.distance(last),
                middle.distance(first),
                middle.distance(last),
            });
            if (span <= reach_lim && middle.distance(p) <= reach_lim)
                return true;
        }
    }

    return false;
}

/// Compute working face tolerance across all edges of loops.
double BRepBuilder::face_precision(const std::vector<Loop>& loops) const {
    double size = INFINITY;
    for (const Loop& loop : loops) {
        for (const LoopEdge& use : loop.edges) {
            const int c3_idx = brep.m_edges[use.edge_idx].curve_3d_index;
            const NurbsCurve& c = brep.m_curves_3d[c3_idx].nurbs();
            const Point p[3] = {
                c.point_at_start(),
                c.point_at(c.domain_middle()),
                c.point_at_end(),
            };
            double square = 0.0;
            for (int d = 0; d < 3; ++d) {
                const std::pair<double, double> mm = std::minmax({p[0][d], p[1][d], p[2][d]});
                square += (mm.second - mm.first) * (mm.second - mm.first);
            }
            size = std::min(size, std::sqrt(square));
        }
    }

    const double least = 0.5 * 1.00001 * size;
    const double uncertainty = r.uncertainty();
    if (uncertainty > least && least > 1e-7)
        return least;

    return uncertainty;
}

/// Return wrapped periodic U angle of vertex v on swept surface s.
static double swept_vertex_angle(
    const BRep& brep,
    const Surface& s,
    int v
) {
    return std::remainder(s.closest_parameters(brep.m_vertices[v].point).first, 2.0 * PI);
}

/// Return true when start vertex of le lies on swept seam angle target within tol_lim.
static bool swept_edge_on_angle(
    const BRep& brep,
    const Surface& s,
    const LoopEdge& le,
    double target,
    double scale,
    double tol_lim
) {
    const int v = loop_edge_start_vertex(brep, le);
    const double diff = std::abs(std::remainder(swept_vertex_angle(brep, s, v) - target, 2.0 * PI));
    return diff * scale <= tol_lim;
}

/// Return true when any edge in lp starts on swept seam angle target within tol_lim.
static bool swept_loop_has_angle(
    const BRep& brep,
    const Surface& s,
    const Loop& lp,
    double target,
    double scale,
    double tol_lim
) {
    for (const LoopEdge& le : lp.edges) {
        if (swept_edge_on_angle(
                brep,
                s,
                le,
                target,
                scale,
                tol_lim
            ))
            return true;
    }

    return false;
}

/// Split first edge of swept loop lp crossing periodic U angle best.
static void split_swept_loop_at_angle(
    BRepBuilder& builder,
    const BRep& brep,
    const Surface& s,
    Loop& lp,
    double best
) {
    for (size_t k = 0; k < lp.edges.size(); ++k) {
        const LoopEdge le = lp.edges[k];
        const NurbsCurve world = brep.m_curves_3d[brep.m_edges[le.edge_idx].curve_3d_index].nurbs();
        const int n = std::max(1, static_cast<int>(le.uv.size()) - 1);
        const double t_start = world.domain_start();
        const double t_span = world.domain_end() - t_start;

        for (int m = 0; m < n; ++m) {
            double lo = t_start + t_span * m / n;
            double hi = t_start + t_span * (m + 1) / n;
            const double off_lo = std::remainder(
                s.closest_parameters(world.point_at(lo)).first - best,
                2.0 * PI
            );
            const double off_hi = std::remainder(
                s.closest_parameters(world.point_at(hi)).first - best,
                2.0 * PI
            );

            if (!(off_lo * off_hi < 0.0) || std::abs(off_lo - off_hi) > PI ||
                std::min(std::abs(off_lo), std::abs(off_hi)) <= 1e-12)
                continue;

            for (int it = 0; it < 80 && std::nextafter(lo, hi) < hi; ++it) {
                const double mid = 0.5 * (lo + hi);
                const double off_mid = std::remainder(
                    s.closest_parameters(world.point_at(mid)).first - best,
                    2.0 * PI
                );
                const double cur_lo = std::remainder(
                    s.closest_parameters(world.point_at(lo)).first - best,
                    2.0 * PI
                );
                if (off_mid * cur_lo > 0.0)
                    lo = mid;
                else
                    hi = mid;
            }

            if (!builder.split_edge(le.edge_idx, 0.5 * (lo + hi)))
                return;

            const std::vector<int> two = builder.pieces(le.edge_idx, le.reversed);
            LoopEdge ea = le;
            LoopEdge eb = le;
            ea.edge_idx = two[0];
            eb.edge_idx = two[1];
            lp.edges[k] = ea;
            lp.edges.insert(lp.edges.begin() + static_cast<ptrdiff_t>(k + 1), eb);
            return;
        }
    }
}

/// Build 3D meridian or generator seam curve on swept surface s at angle best from va to vb.
static NurbsCurve build_swept_seam_curve(
    const Surface& s,
    double best,
    double va,
    double vb
) {
    if (s.kind() == Surface::Kind::Extrusion || va == vb)
        return NurbsCurve::create(false, 1, {s.point_at(best, va), s.point_at(best, vb)});

    Curve mc = s.profile();
    if (!mc.set_domain(std::min(va, vb), std::max(va, vb)))
        return NurbsCurve();

    const Point orig = s.origin();
    const Xform to_orig = Xform::translation(-orig[0], -orig[1], -orig[2]);
    const Xform back = Xform::translation(orig[0], orig[1], orig[2]);
    mc.transform(back * Xform::rotation(s.z(), best, false) * to_orig);
    NurbsCurve sc = mc.nurbs();
    if (vb < va && !sc.reverse())
        return NurbsCurve();

    return sc;
}

/// Split and connect seamless periodic loops on swept surface s.
void BRepBuilder::join_seamless_swept(std::vector<Loop>& loops, const Surface& s) {
    if (!(s.period(0) > 0.0))
        return;

    for (const Loop& lp : loops) {
        for (const LoopEdge& e : lp.edges) {
            if (e.source_pcurve)
                return;
        }
    }

    std::vector<size_t> around;
    for (size_t k = 0; k < loops.size(); ++k) {
        const Loop& lp = loops[k];
        if (lp.edges.empty() || lp.edges.front().uv.empty() || lp.edges.back().uv.empty())
            continue;

        if (std::abs(std::abs(loop_u_turn(lp)) - 2.0 * PI) <= 1e-2 && !seamed(lp))
            around.push_back(k);
    }

    if (around.size() != 2)
        return;

    Loop a = loops[around[0]];
    Loop b = loops[around[1]];
    if (loop_u_turn(a) * loop_u_turn(b) > 0.0) {
        std::reverse(b.edges.begin(), b.edges.end());
        for (LoopEdge& le : b.edges)
            le.reversed = !le.reversed;
    }

    const double scale = std::max(1.0, s.profile().radius());
    const double tol_lim = std::max(tolerance, r.uncertainty());
    double best = INFINITY;
    bool shared = false;
    bool in_b = false;

    const std::array<const Loop*, 2> candidates = {&a, &b};
    for (const Loop* lp : candidates) {
        const Loop* other_lp = &a;
        if (lp == &a)
            other_lp = &b;

        for (const LoopEdge& le : lp->edges) {
            const double ang = swept_vertex_angle(brep, s, loop_edge_start_vertex(brep, le));
            const bool both = swept_loop_has_angle(
                brep,
                s,
                *other_lp,
                ang,
                scale,
                tol_lim
            );
            if (both > shared || (both == shared && std::abs(ang) < std::abs(best))) {
                best = ang;
                shared = both;
                in_b = lp == &b;
            }
        }
    }

    if (!shared) {
        Loop* target_lp = &b;
        if (in_b)
            target_lp = &a;
        split_swept_loop_at_angle(
            *this,
            brep,
            s,
            *target_lp,
            best
        );
    }

    size_t i = a.edges.size();
    for (size_t ia = 0; ia < a.edges.size(); ++ia) {
        if (swept_edge_on_angle(
                brep,
                s,
                a.edges[ia],
                best,
                scale,
                tol_lim
            )) {
            i = ia;
            break;
        }
    }

    size_t j = b.edges.size();
    for (size_t jb = 0; jb < b.edges.size(); ++jb) {
        if (swept_edge_on_angle(
                brep,
                s,
                b.edges[jb],
                best,
                scale,
                tol_lim
            )) {
            j = jb;
            break;
        }
    }

    if (i == a.edges.size() || j == b.edges.size())
        return;

    for (size_t ia = 0; ia < a.edges.size(); ++ia) {
        for (size_t jb = 0; jb < b.edges.size(); ++jb) {
            const bool ok_a = swept_edge_on_angle(
                brep,
                s,
                a.edges[ia],
                best,
                scale,
                tol_lim
            );
            const bool ok_b = swept_edge_on_angle(
                brep,
                s,
                b.edges[jb],
                best,
                scale,
                tol_lim
            );
            if (!ok_a || !ok_b)
                continue;

            const double cand_d = loop_edge_start_foot(brep, a.edges[ia]).distance(
                loop_edge_start_foot(brep, b.edges[jb])
            );
            const double cur_d = loop_edge_start_foot(brep, a.edges[i]).distance(
                loop_edge_start_foot(brep, b.edges[j])
            );
            if (cand_d < cur_d) {
                i = ia;
                j = jb;
            }
        }
    }

    const double va = s.closest_parameters(loop_edge_start_foot(brep, a.edges[i])).second;
    double sign_v = -1.0;
    if (loop_u_turn(a) > 0.0)
        sign_v = 1.0;
    const double turn_v = s.period(1) * sign_v;

    double vb = s.closest_parameters(loop_edge_start_foot(brep, b.edges[j])).second;
    if (vb != va && turn_v != 0.0)
        vb -= turn_v * std::floor((vb - va) / turn_v);

    const NurbsCurve sc = build_swept_seam_curve(
        s,
        best,
        va,
        vb
    );
    if (!sc.is_valid())
        return;

    LoopEdge seam;
    seam.edge_idx = brep.add_edge(
        brep.add_curve_3d(sc),
        loop_edge_start_vertex(brep, a.edges[i]),
        loop_edge_start_vertex(brep, b.edges[j])
    );

    std::vector<LoopEdge> uses(a.edges.begin() + static_cast<ptrdiff_t>(i), a.edges.end());
    uses.insert(uses.end(), a.edges.begin(), a.edges.begin() + static_cast<ptrdiff_t>(i));
    uses.push_back(seam);
    uses.insert(uses.end(), b.edges.begin() + static_cast<ptrdiff_t>(j), b.edges.end());
    uses.insert(uses.end(), b.edges.begin(), b.edges.begin() + static_cast<ptrdiff_t>(j));
    seam.reversed = true;
    uses.push_back(seam);

    Loop joined_lp;
    joined_lp.is_outer = true;
    joined_lp.projected = true;
    const double tu = s.period(0);
    const double tv = s.period(1);
    Point prev(0, 0, 0);
    bool have_prev = false;

    for (LoopEdge le : uses) {
        std::vector<Point> pts = sample_nurbs(
            brep.m_curves_3d[brep.m_edges[le.edge_idx].curve_3d_index].nurbs(),
            48
        );
        if (le.reversed)
            std::reverse(pts.begin(), pts.end());
        le.uv.clear();

        for (size_t k = 0; k < pts.size(); ++k) {
            double u = 0.0;
            double v = 0.0;
            std::tie(u, v) = s.closest_parameters(pts[k]);

            double ru = u;
            double rv = v;
            if (k > 0) {
                ru = le.uv.back()[0];
                rv = le.uv.back()[1];
            } else if (have_prev) {
                ru = prev[0];
                rv = prev[1];
            }

            if (tu > 0.0)
                u -= tu * std::round((u - ru) / tu);
            if (tv > 0.0)
                v -= tv * std::round((v - rv) / tv);
            le.uv.emplace_back(u, v, 0.0);
        }

        prev = le.uv.back();
        have_prev = true;
        if (le.reversed)
            std::reverse(le.uv.begin(), le.uv.end());
        joined_lp.edges.push_back(std::move(le));
    }

    loops[around[1]].edges.clear();
    loops[around[0]] = std::move(joined_lp);
    for (Loop& lp : loops)
        lp.is_outer = &lp == &loops[around[0]];
    erase_empty_loops(loops);
}

// ═══════════════════════════════════════════════════════════════════════════
// BRepBuilder analytic recognition, cone repair, and same-parameter pass
// ═══════════════════════════════════════════════════════════════════════════

/// Map quarter-arc rational chart UV point q onto true analytic parameters of surface s.
static Point chart_point_to_true_uv(
    const Surface& s,
    bool plane_or_swept,
    const Point& q
) {
    if (plane_or_swept)
        return q;

    const std::pair<double, double> du = s.domain(0);
    const double u = Curve::angle(du.first + q[0] * PI_2, du.first, du.second);
    double v = q[1];
    if (s.kind() == Surface::Kind::Sphere || s.kind() == Surface::Kind::Torus) {
        const std::pair<double, double> dv = s.domain(1);
        v = Curve::angle(dv.first + q[1] * PI_2, dv.first, dv.second);
    }

    return Point(u, v, 0.0);
}

/// Functor evaluating true analytic UV seed guess along chart pcurve for true_pcurve.
struct TruePcurveGuess {
    const Surface* s = nullptr; // Target analytic surface.
    bool plane_or_swept = false; // True when chart is already in true UV parameters.
    const NurbsCurve* chart = nullptr; // Temporary rational chart 2D pcurve.
    double t0 = 0.0; // 3D curve domain start.
    double t1 = 0.0; // 3D curve domain end.

    /// Return true analytic UV guess corresponding to 3D curve parameter at.
    Point operator()(double at) const {
        const double c0 = chart->domain_start();
        const double cs = chart->domain_end() - c0;
        const double tc = c0 + (at - t0) / (t1 - t0) * cs;
        return chart_point_to_true_uv(*s, plane_or_swept, chart->point_at(tc));
    }
};

/// Adaptive quintic Hermite 2D pcurve converter for analytic curves on swept surfaces.
struct SweptAnalyticPcurveFitter {
    const Surface& s; // Target swept surface.
    const Curve& world; // 3D analytic edge curve.
    const NurbsCurve& chart; // Guide 2D pcurve from initial pass.
    const NurbsCurve& n0; // Original 3D NURBS curve before recognition.
    std::pair<double, double> t; // 3D world curve parameter domain.
    Point a; // Start UV point.
    Point b; // End UV point.
    double tolerance = 0.0; // Builder tolerance.
    std::vector<nurbs_hermite::QuinticSpan> spans; // Collected quintic spans.

    /// Map parameter x from [x0, x1] onto chart curve parameter domain.
    double on_chart(
        double x,
        double x0,
        double x1
    ) const {
        const double c0 = chart.domain_start();
        return c0 + (x - x0) / (x1 - x0) * (chart.domain_end() - c0);
    }

    /// Evaluate refined swept UV preimage of world.point_at(at).
    Point value(double at) const {
        const Point p = world.point_at(at);
        Point guess;
        if (at <= t.first) {
            guess = a;
        } else if (at >= t.second) {
            guess = b;
        } else if (n0.is_valid()) {
            const double tc = on_chart(
                n0.closest_parameter(p),
                n0.domain_start(),
                n0.domain_end()
            );
            guess = chart.point_at(tc);
        } else {
            guess = chart.point_at(on_chart(at, t.first, t.second));
        }

        const Vector rel = p - s.origin();
        const bool axial =
            s.kind() == Surface::Kind::Revolution &&
            rel.cross(s.z()).magnitude() <= 1e-9 * (1.0 + rel.magnitude());
        return BRepBuilder::local_swept_uv(
            s,
            p,
            guess,
            axial
        );
    }

    /// Evaluate fourth-order one-sided finite-difference UV derivatives at base along dir.
    void eval_jets(
        double base,
        double dir,
        Vector& d1,
        Vector& d2
    ) const {
        std::array<Point, 5> f;
        for (int m = 0; m < 5; ++m)
            f[m] = value(base + dir * 0.01 * m);

        const double step = dir * 0.01;
        const Vector num1 =
            (f[1] - f[0]) * 48.0 -
            (f[2] - f[0]) * 36.0 +
            (f[3] - f[0]) * 16.0 -
            (f[4] - f[0]) * 3.0;
        const Vector num2 =
            (f[1] - f[0]) * -104.0 +
            (f[2] - f[0]) * 114.0 -
            (f[3] - f[0]) * 56.0 +
            (f[4] - f[0]) * 11.0;
        d1 = num1 * (1.0 / (12.0 * step));
        d2 = num2 * (1.0 / (12.0 * step * step));
    }

    /// Recursively subdivide and collect quintic Hermite spans over [s0, s1].
    void fill(
        double s0,
        double s1,
        const Point& p0,
        const Point& p1,
        int depth,
        double above
    ) {
        nurbs_hermite::QuinticSpan sp{
            s0,
            s1,
            p0,
            p1,
            Vector(),
            Vector(),
            Vector(),
            Vector(),
        };
        eval_jets(
            s0,
            s1 - s0,
            sp.start_derivative,
            sp.start_second
        );
        eval_jets(
            s1,
            s0 - s1,
            sp.end_derivative,
            sp.end_second
        );

        double off = 0.0;
        double gap = 0.0;
        for (int k = 1; k < 8; ++k) {
            const double at = s0 + (s1 - s0) * k / 8.0;
            const Point p = quintic_at(sp, k / 8.0);
            const Point q = value(at);
            const Point on = s.point_at(q[0], q[1]);
            off = std::max(off, s.point_at(p[0], p[1]).distance(on));
            gap = std::max(gap, on.distance(world.point_at(at)));
        }

        if (off > std::max(tolerance / 64.0, gap / 4.0) && depth < 40 &&
            (off < 0.5 * above || std::abs(p1[0] - p0[0]) > 0.01)) {
            const double mid = 0.5 * (s0 + s1);
            const Point pm = value(mid);
            fill(
                s0,
                mid,
                p0,
                pm,
                depth + 1,
                off
            );
            fill(
                mid,
                s1,
                pm,
                p1,
                depth + 1,
                off
            );
        } else {
            spans.push_back(sp);
        }
    }
};

/// Convert one 2D pcurve slot on swept analytic surface s to true swept parameters.
static void convert_swept_analytic_pcurve(
    BRep& brep,
    BRepEdge& e,
    int* index,
    const Surface& s,
    const Curve& world,
    const NurbsCurve& chart,
    const NurbsCurve& n0,
    double tolerance
) {
    const std::pair<double, double> t = world.domain();
    const Point a = chart.point_at_start();
    const Point b = chart.point_at_end();
    const std::array<double, 11> probe_fracs = {
        0.0, 0.071, 0.137, 0.29, 0.41, 0.5, 0.553, 0.683, 0.79, 0.93, 1.0,
    };

    double line_err = 0.0;
    for (double f : probe_fracs) {
        const Point q = a + (b - a) * f;
        const Point wp = world.point_at(t.first + (t.second - t.first) * f);
        line_err = std::max(line_err, s.point_at(q[0], q[1]).distance(wp));
    }

    if (a.distance(b) > 0.0 &&
        line_err <= std::max(tolerance, 1e-8 * (1.0 + world.radius()))) {
        *index = brep.add_curve_2d(Curve2d::line(a[0], a[1], b[0], b[1]));
        if (line_err > 1e-9)
            e.tolerance = std::max(e.tolerance, line_err);
        return;
    }

    SweptAnalyticPcurveFitter fitter{
        s,
        world,
        chart,
        n0,
        t,
        a,
        b,
        tolerance,
        {},
    };
    std::vector<Point> pts(33);
    pts.front() = a;
    pts.back() = b;
    for (int k = 1; k < 32; ++k)
        pts[k] = fitter.value(t.first + (t.second - t.first) * k / 32.0);

    for (int k = 0; k < 8; ++k) {
        const double s0 = t.first + (t.second - t.first) * k / 8.0;
        const double s1 = t.first + (t.second - t.first) * (k + 1) / 8.0;
        Point p0 = a;
        if (k != 0)
            p0 = fitter.value(s0);

        Point p1 = b;
        if (k != 7)
            p1 = fitter.value(s1);

        fitter.fill(
            s0,
            s1,
            p0,
            p1,
            0,
            INFINITY
        );
    }

    NurbsCurve qpc = nurbs_hermite::quintic(fitter.spans);
    if (!qpc.is_valid())
        qpc = NurbsCurve::create(false, 3, pts);

    *index = brep.add_curve_2d(Curve2d(qpc));
    int dev_samples = 22;
    if (fitter.spans.size() > 8)
        dev_samples = 4096;

    const double qdev = control_deviation(
        world,
        Curve2d(qpc),
        SupportLift(SupportView(s)),
        dev_samples
    );
    if (qdev > 1e-9)
        e.tolerance = std::max(e.tolerance, qdev);
}

/// Replace 3D edge NURBS curves on analytic faces with exact STEP analytic curves.
static void convert_edges_3d_to_analytic(
    BRepBuilder& builder,
    StepReader& r,
    BRep& brep,
    const std::map<int, Surface>& forms,
    const StepIds& ids,
    double tolerance
) {
    std::map<std::pair<int, bool>, int> pool;

    for (size_t i = 0; i < brep.m_edges.size(); i++) {
        BRepEdge& e = brep.m_edges[i];
        if (e.curve_3d_index < 0)
            continue;

        bool all_analytic = true;
        for (const BRepCurveOnSurface& use : e.pcurves) {
            if (forms.count(use.surface_index) == 0)
                all_analytic = false;
        }
        if (!all_analytic)
            continue;

        const NurbsCurve n = brep.m_curves_3d[e.curve_3d_index].nurbs();
        const int ec = std::abs(ids.edges[i]);
        std::vector<int> refs;
        if (ec > 0)
            refs = edge_refs(r, ec);

        std::optional<Curve> c;
        if (refs.size() > 2)
            c = builder.curve_of(r.basis_curve_of(refs[2]));

        if (!c) {
            Curve found(n);
            if (ec == 0)
                found = Curve::recognized(n);
            if (found.kind() != Curve::Kind::Nurbs)
                e.curve_3d_index = brep.add_curve_3d(found);
            continue;
        }

        const Point p0 = n.point_at_start();
        const Point p1 = n.point_at_end();
        const double t_mid_n = 0.5 * (n.domain_start() + n.domain_end());
        const Point pm = n.point_at(t_mid_n);
        const double turn = c->period();
        double t0 = 0.0;
        double t1 = 0.0;
        bool ok = false;
        bool reversed = false;

        for (int side = 0; side < 2 && !ok; side++) {
            if (side == 1)
                c->reverse();

            reversed = side == 1;
            t0 = c->closest_parameter(p0);
            t1 = c->closest_parameter(p1);
            const double tm = c->closest_parameter(pm);
            if (turn > 0.0) {
                if (p0.distance(p1) <= tolerance && n.is_closed())
                    t1 = t0 + turn;
                else
                    t1 = Curve::wrapped(t1, t0, turn);
            }

            const double at = Curve::wrapped(tm, t0, turn);
            ok = t0 < at && at < t1 && c->tangent_at(at).dot(n.tangent_at(t_mid_n)) > 0.0;
        }

        double off = 0.0;
        for (int k = 0; k <= 8 && ok; k++) {
            const double tk = n.domain_start() + (n.domain_end() - n.domain_start()) * k / 8.0;
            const Point q = n.point_at(tk);
            off = std::max(off, c->closest_point(q).distance(q));
        }

        if (!ok || off > std::max(tolerance, 1e-9 * (1.0 + c->radius())))
            continue;

        const std::pair<int, bool> key = {refs[2], reversed};
        const std::map<std::pair<int, bool>, int>::const_iterator found = pool.find(key);
        if (found != pool.end()) {
            e.curve_3d_index = found->second;
        } else {
            const int added = brep.add_curve_3d(*c);
            pool[key] = added;
            e.curve_3d_index = added;
        }
        e.range = {t0, t1};
    }
}

/// Return how near its end in UV a pcurve of a face may cross another and still end there.
static double corner_span(const BRep& brep, const BRepFace& f) {
    std::array<double, 2> lo = {INFINITY, INFINITY};
    std::array<double, 2> hi = {-INFINITY, -INFINITY};
    for (const BRepRef& wr : f.wires) {
        for (const BRepRef& er : brep.m_wires[wr.index].edges) {
            std::pair<double, double> range;
            const std::optional<Curve2d> c = oriented_face_pcurve(
                brep,
                f.surface_index,
                er.index,
                er.orientation,
                range
            );
            for (int k = 0; c && k <= 16; ++k) {
                const Point p = c->point_at(range.first + k * (range.second - range.first) / 16);
                for (int d = 0; d < 2; ++d) {
                    lo[d] = std::min(lo[d], p[d]);
                    hi[d] = std::max(hi[d], p[d]);
                }
            }
        }
    }

    return 1e-4 * std::hypot(hi[0] - lo[0], hi[1] - lo[1]);
}

/// Repair local corner pcurve crossings across all wires and surfaces of brep.
static void fix_all_intersecting_wire_edges(BRepBuilder& builder, const BRep& brep) {
    bool current = false;
    for (const BRepFace& f : brep.m_faces) {
        const double corner = corner_span(brep, f);
        for (const BRepRef& wr : f.wires) {
            const std::vector<BRepRef>& edges = brep.m_wires[wr.index].edges;
            if (edges.size() < 2)
                continue;

            for (size_t i = 0; i < edges.size(); ++i) {
                if (brep.m_edges[edges[i].index].degenerated)
                    continue;

                size_t j = (i + 1) % edges.size();
                size_t steps = 1;
                while (steps < edges.size() && brep.m_edges[edges[j].index].degenerated) {
                    j = (j + 1) % edges.size();
                    ++steps;
                }
                if (steps >= edges.size() || edges[i].index == edges[j].index)
                    continue;

                builder.fix_intersecting_edges(
                    f.surface_index,
                    edges[i],
                    edges[j],
                    corner,
                    current
                );
            }
        }
    }
}

/// Replace temporary rational NURBS charts with exact analytic surfaces and curves.
void BRepBuilder::to_analytic(const StepIds& ids) {
    std::vector<NurbsCurve> orig_3d(brep.m_edges.size());
    for (size_t i = 0; i < brep.m_edges.size(); i++) {
        if (brep.m_edges[i].curve_3d_index >= 0)
            orig_3d[i] = brep.m_curves_3d[brep.m_edges[i].curve_3d_index].nurbs();
    }

    convert_edges_3d_to_analytic(
        *this,
        r,
        brep,
        forms,
        ids,
        tolerance
    );

    for (const std::pair<const int, Surface>& kv : forms)
        brep.m_surfaces[kv.first] = kv.second;

    for (size_t i = 0; i < brep.m_edges.size(); i++) {
        BRepEdge& e = brep.m_edges[i];
        std::optional<Curve> world;
        if (e.curve_3d_index >= 0)
            world = brep.edge_curve(static_cast<int>(i));

        for (BRepCurveOnSurface& use : e.pcurves) {
            const std::map<int, Surface>::const_iterator form = forms.find(use.surface_index);
            if (form == forms.end())
                continue;

            const Surface& s = form->second;
            const bool plane = s.kind() == Surface::Kind::Plane;
            const bool swept =
                s.kind() == Surface::Kind::Revolution ||
                s.kind() == Surface::Kind::Extrusion;
            if ((plane || swept) && world && world->kind() == Curve::Kind::Nurbs)
                continue;

            const std::array<int*, 2> slots = {&use.curve_2d_index, &use.curve_2d_index_2};
            for (int* index : slots) {
                if (*index < 0)
                    continue;

                const NurbsCurve chart = brep.m_curves_2d[*index].nurbs();
                if (!world) {
                    const Point a = chart_point_to_true_uv(
                        s,
                        plane || swept,
                        chart.point_at_start()
                    );
                    const Point b = chart_point_to_true_uv(s, plane || swept, chart.point_at_end());
                    if (a.distance(b) > 0.0)
                        *index = brep.add_curve_2d(Curve2d::line(a[0], a[1], b[0], b[1]));
                    continue;
                }

                if (swept) {
                    convert_swept_analytic_pcurve(
                        brep,
                        e,
                        index,
                        s,
                        *world,
                        chart,
                        orig_3d[i],
                        tolerance
                    );
                    continue;
                }

                const std::pair<double, double> t = world->domain();
                double deviation = 0.0;
                const TruePcurveGuess guess_fn{&s, plane || swept, &chart, t.first, t.second};
                const Curve2d pc = true_pcurve(
                    s,
                    *world,
                    guess_fn,
                    deviation
                );
                *index = brep.add_curve_2d(pc);
                if (deviation > 1e-9) {
                    const double cdev = control_deviation(*world, pc, SupportLift(SupportView(s)));
                    e.tolerance = std::max(e.tolerance, cdev);
                }
            }
        }
    }

    for (const BRepFace& f : brep.m_faces) {
        if (forms.count(f.surface_index) == 0)
            continue;

        const Surface& srf = brep.m_surfaces[f.surface_index];
        for (const BRepRef& wr : f.wires) {
            const std::vector<BRepRef>& edges = brep.m_wires[wr.index].edges;
            for (size_t i = 0; i < edges.size(); ++i) {
                const BRepRef& er1 = edges[i];
                const BRepRef& er2 = edges[(i + 1) % edges.size()];
                const bool r1 = er1.orientation == BRepOrientation::Reversed;
                const bool r2 = er2.orientation == BRepOrientation::Reversed;

                BRepCurveOnSurface* use1 = brep.find_pcurve(er1.index, f.surface_index);
                BRepCurveOnSurface* use2 = brep.find_pcurve(er2.index, f.surface_index);
                if (use1 == nullptr || use2 == nullptr)
                    continue;

                int* idx1 = &use1->slot_for(er1.orientation);
                int* idx2 = &use2->slot_for(er2.orientation);
                if (*idx1 < 0 || *idx2 < 0)
                    continue;

                const Curve::Kind k1 = brep.m_curves_2d[*idx1].kind();
                const Curve::Kind k2 = brep.m_curves_2d[*idx2].kind();
                const bool conic1 = k1 != Curve::Kind::Nurbs && k1 != Curve::Kind::Line;
                const bool conic2 = k2 != Curve::Kind::Nurbs && k2 != Curve::Kind::Line;
                if ((k1 != Curve::Kind::Nurbs && k2 != Curve::Kind::Nurbs) || conic1 || conic2)
                    continue;

                NurbsCurve c1 = brep.m_curves_2d[*idx1].nurbs();
                NurbsCurve c2 = brep.m_curves_2d[*idx2].nurbs();
                const bool closed = close_uv_gap_pair(
                    srf,
                    er1.index,
                    r1,
                    c1,
                    r1,
                    er2.index,
                    r2,
                    c2,
                    !r2
                );
                if (closed) {
                    *idx1 = brep.add_curve_2d(Curve2d(c1));
                    *idx2 = brep.add_curve_2d(Curve2d(c2));
                }
            }
        }
    }

    for (size_t i = 0; i < brep.m_edges.size(); ++i) {
        BRepEdge& e = brep.m_edges[i];
        if (e.curve_3d_index < 0 ||
            brep.m_curves_3d[e.curve_3d_index].kind() == Curve::Kind::Nurbs ||
            e.degenerated)
            continue;

        const int ei = static_cast<int>(i);
        if (e.tolerance > 1.001 * brep_check::deviation(brep, ei) + 1e-7) {
            e.tolerance = std::max(
                line_gaps[std::abs(ids.edges[i])],
                brep_check::deviation(brep, ei, 4096)
            );
        }
    }

    fix_all_intersecting_wire_edges(*this, brep);
}

/// Refine cone apex or radius when STEP face bounds constrain cone geometry.
void BRepBuilder::cone_through_bounds(const std::vector<int>& bound_refs, AnFace& an) {
    std::vector<std::array<double, 2>> rings;
    const double limit = std::max(tolerance, r.uncertainty());
    double side = 0.0;

    for (int bid : bound_refs) {
        if (vertex_loop_ref(r, bid) >= 0)
            continue;

        const std::optional<Bound> b = bound_loop(r, bid);
        if (!b)
            return;

        for (int oe : b->oe_refs) {
            const int geometry = edge_geom_id(r, oriented_edge(r, oe).first);
            std::optional<Curve> c;
            if (geometry >= 0)
                c = curve_of(r.basis_curve_of(geometry));
            if (!c || c->kind() != Curve::Kind::Circle)
                return;

            const Vector d = c->origin() - an.a.origin;
            const double z = d.dot(an.a.az);
            if (c->z().cross(an.a.az).magnitude() > 1e-9)
                return;

            side = std::max(side, (d - an.a.az * z).magnitude());
            bool seen = false;
            for (const std::array<double, 2>& ring : rings) {
                if (std::abs(ring[0] - z) <= limit && std::abs(ring[1] - c->radius()) <= limit)
                    seen = true;
            }
            if (!seen)
                rings.push_back({z, c->radius()});
        }
    }

    if (rings.size() != 2)
        return;

    const double along = rings[1][0] - rings[0][0];
    const double out = rings[1][1] - rings[0][1];
    double off = INFINITY;
    if (std::abs(an.r2) < PI_2) {
        off = 0.0;
        for (const std::array<double, 2>& ring : rings) {
            const double radial_err = std::abs(ring[1] - an.radius - ring[0] * std::tan(an.r2));
            off = std::max(off, radial_err * std::cos(an.r2));
        }
    }

    const double span = std::hypot(along, out);
    if (std::abs(along) <= limit || off <= 0.5 * span ||
        side > std::max(limit, 1e-2 * std::min(off, span)))
        return;

    an.a.origin = an.a.origin + an.a.az * rings[0][0];
    an.radius = rings[0][1];
    an.r2 = std::atan(out / along);
    if (std::abs(out) <= limit)
        an.kind = 2;
    else
        an.kind = 3;
}

/// Evaluate 3D point on elementary analytic face an or planar projector plane at UV point uv.
static Point eval_same_param_surface(
    const AnFace& an,
    const Proj& plane,
    const Point& uv
) {
    if (an.kind >= 2)
        return an_eval(an, uv[0], uv[1]);
    return plane.a.origin + plane.a.ax * uv[0] + plane.a.ay * uv[1];
}

/// Project 3D point p onto UV coordinates of elementary analytic face an or planar projector.
static Point project_same_param_uv(
    const AnFace& an,
    const Proj& plane,
    const Point& p
) {
    if (an.kind < 2) {
        const Vector rel = p - plane.a.origin;
        return Point(rel.dot(plane.a.ax), rel.dot(plane.a.ay), 0.0);
    }

    double u = 0.0;
    double v = 0.0;
    bool ok = false;
    std::tie(u, v, ok) = an_st_of(an, p);
    return Point(u, v, 0.0);
}

/// Raise edge and vertex tolerances to cover curve and pcurve at the same parameter after face assembly.
void BRepBuilder::same_parameter(
    const std::vector<int>& bound_refs,
    int surface_ref,
    bool same_sense,
    const AnFace& an
) {
    const Proj plane = r.get_projector(surface_ref);
    if (an.kind == 3 || (an.kind < 2 && plane.kind != 1))
        return;

    const double limit = r.uncertainty();
    for (int bid : bound_refs) {
        const std::optional<Bound> b = bound_loop(r, bid);
        if (!b)
            continue;

        for (const std::pair<int, bool>& use : bound_uses(r, *b, same_sense)) {
            const int geometry = edge_geom_id(r, use.first);
            const int basis = r.basis_curve_of(geometry);
            const StepEntity* e = r.get(basis);
            NurbsCurve c;
            if (e != nullptr && curve_params(*e) && r.surface_curve(geometry) == nullptr)
                c = r.get_nurbs_curve(basis);

            BRepEdge& edge = brep.m_edges[get_edge(use.first)];
            if (!c.is_valid() || edge.start_vertex == edge.end_vertex)
                continue;

            const double ts = c.closest_parameter(brep.m_vertices[edge.start_vertex].point);
            const double te = c.closest_parameter(brep.m_vertices[edge.end_vertex].point);
            const double t0 = std::min(ts, te);
            const double t1 = std::max(ts, te);
            const std::vector<double> spans = c.get_span_vector();
            int knots = 0;
            for (int i = 0; i + 1 < static_cast<int>(spans.size()); ++i) {
                if (spans[i + 1] > t0 && spans[i] < t1)
                    ++knots;
            }

            int n = 23;
            while (n < knots * (c.degree() + 1))
                n += 22;

            std::vector<Point> uv(n);
            for (int i = 0; i < n; ++i) {
                const Point pt = c.point_at(t0 + (t1 - t0) * i / (n - 1));
                uv[i] = project_same_param_uv(an, plane, pt);
                if (i > 0 && an.kind >= 2)
                    uv[i][0] += 2.0 * PI * std::round((uv[i - 1][0] - uv[i][0]) / (2.0 * PI));
            }

            double gap = 0.0;
            bool straight = t1 > t0;
            for (int i = 0; i < n && straight; ++i) {
                const Point q = uv[0] + (uv[n - 1] - uv[0]) * (static_cast<double>(i) / (n - 1));
                const Point s = eval_same_param_surface(an, plane, q);
                const Point su = eval_same_param_surface(an, plane, Point(q[0] + 1e-6, q[1], 0.0));
                const Point sv = eval_same_param_surface(an, plane, Point(q[0], q[1] + 1e-6, 0.0));
                const Vector normal = (su - s).cross(sv - s);
                const Vector d = c.point_at(t0 + (t1 - t0) * i / (n - 1)) - s;
                straight =
                    normal.magnitude() > 0.0 &&
                    (d - normal * (d.dot(normal) / normal.dot(normal))).magnitude() <= limit;
                gap = std::max(gap, d.magnitude());
            }

            if (straight) {
                line_gaps[use.first] = std::max(line_gaps[use.first], gap);
                edge.tolerance = std::max(edge.tolerance, line_gaps[use.first]);
            }
        }
    }
}

}
