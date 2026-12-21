#include "file_step_internal.h"
#include "brep_check.h"
#include "brep_measure.h"
#include "closest.h"
#include "nurbs_coincidence.h"
#include "nurbs_offset.h"
#include "curve_self_intersection.h"
#include "curve_surface_intersection.h"
#include "nurbs_hermite.h"
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include "fmt/core.h"
#include <fstream>
#include <functional>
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

/// (umin, umax, vmin, vmax) over the samples of one loop; umin > umax when there are none.
static std::tuple<double, double, double, double> loop_bounds(const Loop& lp) {

    double umin = 1e300;
    double umax = -1e300;
    double vmin = 1e300;
    double vmax = -1e300;

    for (const LoopEdge& le : lp.edges)
        for (const Point& p : le.uv) {
            umin = std::min(umin, p[0]);
            umax = std::max(umax, p[0]);
            vmin = std::min(vmin, p[1]);
            vmax = std::max(vmax, p[1]);
        }

    return {umin, umax, vmin, vmax};
}

/// Return the uv bounds over every loop.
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

/// Mark the loop with the largest uv extent as outer when none is marked (OCCT and FreeCAD write FACE_BOUND for the outer boundary).
void pick_outer_loop(std::vector<Loop>& loops) {

    for (const Loop& l : loops)
        if (l.is_outer)
            return;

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

        const double a = u1 > u0 && v1 > v0 ? (u1 - u0) * (v1 - v0) : 0.0;

        if (a > best_a) {
            best_a = a;
            best = i;
        }
    }

    loops[best].is_outer = true;
}

/// Reorder so outer loops come before inner ones.
void outer_first(std::vector<Loop>& loops) {

    std::vector<Loop> ordered;

    for (const Loop& l : loops)
        if (l.is_outer)
            ordered.push_back(l);

    for (const Loop& l : loops)
        if (!l.is_outer)
            ordered.push_back(l);

    loops = ordered;
}

/// Mean u of the samples of a loop, none when it has no samples.
static std::optional<double> loop_ucenter(const Loop& lp) {

    double sum = 0.0;
    int cnt = 0;

    for (const LoopEdge& le : lp.edges)
        for (const Point& p : le.uv) {
            sum += p[0];
            cnt++;
        }

    if (cnt == 0)
        return std::nullopt;

    return sum / cnt;
}

/// Periods of a B-spline surface: the domain span of each closed direction, 0 when open.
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

    return {closed_u ? du1 - du0 : 0.0, closed_v ? dv1 - dv0 : 0.0};
}

/// Whether coordinate dir is collapsed at uv on srf: at a pole, or so near one that the circle around it there is no wider than 1e-7 (ShapeAnalysis_Surface::ProjectDegenerated).
static bool collapsed_dir(const SupportView& srf, const Point& uv, int dir) {

    if (!srf.is_valid())
        return false;

    const std::vector<Vector> d = srf.evaluate(uv[0], uv[1], 1);

    return d.size() == 3 && d[2 - dir].magnitude() <= std::max(1e-9 * d[1 + dir].magnitude(), 2e-7 * PI / (srf.domain(dir).second - srf.domain(dir).first));
}

/// Shift a loop edge's sampled polyline and exact pcurve control points in (u, v).
static void shift_loop_edge(LoopEdge& le, double su, double sv) {

    if (su == 0.0 && sv == 0.0)
        return;

    for (Point& p : le.uv) {
        p[0] += su;
        p[1] += sv;
    }

    if (le.pc2d.is_valid())
        for (int i = 0; i < le.pc2d.cv_count(); ++i) {
            const auto [x, y, z, w] = le.pc2d.get_cv_4d(i);
            le.pc2d.set_cv_4d(i, x + su * w, y + sv * w, z, w);
        }
}

/// Shift each edge by whole periods so its traversal start meets the previous edge's end, except across a pole where the collapsed coordinate is free.
void chain_loops(std::vector<Loop>& loops, const SupportView& srf, double tau_u, double tau_v) {

    if (tau_u <= 0.0 && tau_v <= 0.0)
        return;

    for (Loop& lp : loops) {
        Point prev_end(0, 0, 0);
        bool have_prev = false;

        for (LoopEdge& le : lp.edges) {
            if (le.uv.empty())
                continue;

            // Samples of one edge stay on one branch where the edge reaches the seam line.
            if (!le.source_pcurve) {
                for (size_t k = 1; k < le.uv.size(); k++)
                    for (int d = 0; d < 2; d++) {
                        const double tau = d == 0 ? tau_u : tau_v;

                        if (collapsed_dir(srf, le.uv[k], d))
                            le.uv[k][d] = le.uv[k - 1][d];
                        else if (tau > 0.0)
                            le.uv[k][d] += tau * std::round((le.uv[k - 1][d] - le.uv[k][d]) / tau);
                    }

                if (le.uv.size() > 1)
                    for (int d = 0; d < 2; d++)
                        if (collapsed_dir(srf, le.uv[0], d))
                            le.uv[0][d] = le.uv[1][d];
            }

            const Point st = le.reversed ? le.uv.back() : le.uv.front();
            double shift[2] = {0.0, 0.0};

            for (int d = 0; d < 2; d++) {
                const double tau = d == 0 ? tau_u : tau_v;

                if (!have_prev || !(tau > 0.0) || collapsed_dir(srf, prev_end, d) || collapsed_dir(srf, st, d))
                    continue;

                const double gap = prev_end[d] - st[d];
                const int n = (int)std::round(gap / tau);

                if (n == 0)
                    continue;

                if (le.source_pcurve) {
                    if (std::abs(n) != 1 || std::abs(gap - n * tau) > 0.1 * tau)
                        continue;

                    if (srf.nurbs) {
                        const double mid = le.pc2d.point_at(le.pc2d.domain_middle())[d] + n * tau;
                        const auto [d0, d1] = srf.domain(d);

                        if (mid < d0 - 1e-6 * tau || mid > d1 + 1e-6 * tau)
                            continue;
                    }
                }

                shift[d] = n * tau;
            }

            shift_loop_edge(le, shift[0], shift[1]);
            prev_end = le.reversed ? le.uv.front() : le.uv.back();
            have_prev = true;
        }
    }
}

/// Seam aliases on a closed chart: when both uses of an edge in one loop lie on one branch, one moves by a period, the use whose other neighbour then meets it, else the use running in +v (+u) to the larger u (smaller v).
void split_seams(std::vector<Loop>& loops, double tau_u, double tau_v, const SupportView* support) {

    const auto first = [](const LoopEdge& le) { return le.reversed ? le.uv.back() : le.uv.front(); };
    const auto last = [](const LoopEdge& le) { return le.reversed ? le.uv.front() : le.uv.back(); };
    const auto at_pole = [&](const Point& p, int dir) { return support && collapsed_dir(*support, p, dir); };

    for (Loop& lp : loops) {
        const size_t n = lp.edges.size();

        for (size_t i = 0; i < n; i++)
            for (size_t j = i + 1; j < n; j++) {
                LoopEdge& a = lp.edges[i];
                LoopEdge& b = lp.edges[j];

                if (a.edge_idx != b.edge_idx || a.uv.size() < 2 || b.uv.size() < 2 || a.source_pcurve || b.source_pcurve)
                    continue;

                const Vector run = last(a) - first(a);
                const int fixed = std::abs(run[0]) <= std::abs(run[1]) ? 0 : 1;
                const double tau = fixed == 0 ? tau_u : tau_v;

                if (!(tau > 0.0) || std::abs(a.uv[a.uv.size() / 2][fixed] - b.uv[b.uv.size() / 2][fixed]) > 0.5 * tau)
                    continue;

                int shift = 0;
                LoopEdge* moved = nullptr;

                for (const auto& [k, other] : {std::make_pair(i, j), std::make_pair(j, i)}) {
                    const LoopEdge& next = lp.edges[(k + 1) % n];
                    const LoopEdge& prev = lp.edges[(k + n - 1) % n];
                    const int to_next = (k + 1) % n == other || at_pole(last(lp.edges[k]), fixed) || at_pole(first(next), fixed)
                        ? 0 : (int)std::round((first(next)[fixed] - last(lp.edges[k])[fixed]) / tau);
                    const int to_prev = (k + n - 1) % n == other || at_pole(first(lp.edges[k]), fixed) || at_pole(last(prev), fixed)
                        ? 0 : (int)std::round((last(prev)[fixed] - first(lp.edges[k])[fixed]) / tau);

                    if (!moved && (to_next != 0 || to_prev != 0)) {
                        moved = &lp.edges[k];
                        shift = to_next != 0 ? to_next : to_prev;
                    }
                }

                if (!moved) {
                    moved = (fixed == 0) == (run[1 - fixed] > 0.0) ? &a : &b;
                    shift = 1;
                }

                shift_loop_edge(*moved, fixed == 0 ? shift * tau : 0.0, fixed == 1 ? shift * tau : 0.0);
            }
    }
}

/// Loops on a closed surface moved together by whole periods so their middle lies in its domain: chaining starts wherever the first edge does, a seam line included.
void domain_loops(std::vector<Loop>& loops, const NurbsSurface& srf, double tau_u, double tau_v) {

    if (!srf.is_valid())
        return;

    double box[4] = {0.0, 0.0, 0.0, 0.0};
    std::tie(box[0], box[1], box[2], box[3]) = loops_bounds(loops);

    for (int d = 0; d < 2; d++) {
        const double tau = d == 0 ? tau_u : tau_v;
        const double n = tau > 0.0 ? std::floor((0.5 * (box[2 * d] + box[2 * d + 1]) - srf.domain(d).first) / tau) : 0.0;

        for (Loop& lp : loops)
            for (LoopEdge& le : lp.edges)
                shift_loop_edge(le, d == 0 ? -n * tau : 0.0, d == 1 ? -n * tau : 0.0);
    }
}

/// A clamped surface closed in d over the period tau, split at m and joined the other way round: the same surface over [m, m + tau]; invalid where the rows that meet differ in weight.
static NurbsSurface seam_moved(const NurbsSurface& srf, int d, double m, double tau) {

    const auto [left, right] = srf.split(d, m);

    if (!left.is_valid() || !right.is_valid())
        return NurbsSurface();

    const int nr = right.cv_count(d);
    const int n = nr + left.cv_count(d) - 1;
    const int across = srf.cv_count(1 - d);
    NurbsSurface out(3, srf.is_rational(), srf.order(0), srf.order(1), d == 0 ? n : across, d == 0 ? across : n);
    out.m_nurbsknot[1 - d] = srf.m_nurbsknot[1 - d];
    out.m_nurbsknot[d] = right.m_nurbsknot[d];

    for (size_t i = srf.order(d) - 1; i < left.m_nurbsknot[d].size(); i++)
        out.m_nurbsknot[d].push_back(left.m_nurbsknot[d][i] + tau);

    for (int i = 0; i < n; i++)
        for (int j = 0; j < across; j++) {
            const NurbsSurface& from = i < nr ? right : left;
            const int k = i < nr ? i : i - nr + 1;
            double c[4] = {0.0, 0.0, 0.0, 0.0};
            double e[4] = {0.0, 0.0, 0.0, 0.0};
            from.get_cv_4d(d == 0 ? k : j, d == 0 ? j : k, c[0], c[1], c[2], c[3]);

            if (i == nr - 1) {
                left.get_cv_4d(d == 0 ? 0 : j, d == 0 ? j : 0, e[0], e[1], e[2], e[3]);

                if (std::abs(c[3] - e[3]) > 1e-9 * std::abs(c[3]))
                    return NurbsSurface();

                for (int q = 0; q < 3; q++)
                    c[q] = 0.5 * (c[q] + e[q]);
            }

            out.set_cv_4d(d == 0 ? i : j, d == 0 ? j : i, c[0], c[1], c[2], c[3]);
        }

    return out.is_valid() ? out : NurbsSurface();
}

/// Shift each inner loop by whole u periods onto the outer loop's u window.
void center_inner_loops(std::vector<Loop>& loops, double tau_u) {

    if (tau_u <= 0.0)
        return;

    // The middle of the outer loop's span: a hole anywhere in a full turn then stays within half a turn of it.
    std::optional<double> outer;

    for (const Loop& lp : loops)
        if (lp.is_outer) {
            double lo = 1e300, hi = -1e300;

            for (const LoopEdge& le : lp.edges)
                for (const Point& p : le.uv)
                    lo = std::min(lo, p[0]), hi = std::max(hi, p[0]);

            if (lo <= hi)
                outer = 0.5 * (lo + hi);

            break;
        }

    if (!outer)
        return;

    for (Loop& lp : loops) {
        const std::optional<double> center = lp.is_outer ? std::nullopt : loop_ucenter(lp);

        if (!center)
            continue;

        const int n = (int)std::round((*outer - *center) / tau_u);

        for (LoopEdge& le : lp.edges)
            shift_loop_edge(le, n * tau_u, 0.0);
    }
}

/// Pending edges of a loop in traversal order: the exact pcurve when there is one, else the sampled polyline.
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

/// Parameter-space images of 3D samples: the analytic projection, or a warm-started closest-point search on proj_srf.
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
            std::tie(u, v, d) = Closest::surface_point(proj_srf, samples[k],
                pole_u ? du0 : pu - wu, pole_u ? du1 : pu + wu,
                pole_v ? dv0 : pv - wv, pole_v ? dv1 : pv + wv);

            if (d > 10 * d_ref + 1e-9) {
                const auto [ug, vg, dg] = Closest::surface_point(proj_srf, samples[k]);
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

    if (uv.size() > 1)
        for (int dir = 0; dir < 2; dir++) {
            if (collapsed_dir(sv, uv.front(), dir))
                uv.front()[dir] = uv[1][dir];
            if (collapsed_dir(sv, uv.back(), dir))
                uv.back()[dir] = uv[uv.size() - 2][dir];
        }

    return uv;
}

/// Map a surface parameter point into the window chart.
static Point chart_point(const AnFace& an, const Window& w, const Point& p) {

    const bool angular = an.kind == 4 || an.kind == 5;

    return Point(chart_u_of_angle(p[0], w.su0), angular ? chart_u_of_angle(p[1], w.sv0) : p[1], 0.0);
}

/// Evaluate the analytic surface at a window chart point.
Point chart_eval(const AnFace& an, const Window& w, const Point& q) {

    const bool angular = an.kind == 4 || an.kind == 5;

    return an_eval(an, angle_of_chart_u(q[0], w.su0), angular ? angle_of_chart_u(q[1], w.sv0) : q[1]);
}

/// Twice the area the samples of a loop enclose, positive where it runs counterclockwise.
static double loop_area(const Loop& lp) {

    double a = 0.0;
    Point before = lp.edges.back().reversed ? lp.edges.back().uv.front() : lp.edges.back().uv.back();

    for (const LoopEdge& le : lp.edges)
        for (size_t m = 0; m < le.uv.size(); m++) {
            const Point& p = le.uv[le.reversed ? le.uv.size() - 1 - m : m];
            a += before[0] * p[1] - p[0] * before[1];
            before = p;
        }

    return a;
}

/// Whether a loop runs along one edge there and back: it has its seam already.
static bool seamed(const Loop& lp) {
    return std::any_of(lp.edges.begin(), lp.edges.end(), [&](const LoopEdge& le) {
        return std::count_if(lp.edges.begin(), lp.edges.end(), [&](const LoopEdge& other) { return other.edge_idx == le.edge_idx; }) > 1;
    });
}

/// Edges of a loop shifted by whole turns so each meets the one before, from an edge leaving a pole or apex on: the angle is free there, so the loop closes through it.
/// An outer loop runs counterclockwise; a use leaves a pole where its vertex lies at one (ShapeFix_Wire::FixShifted) or its samples start there.
void align_at_poles(Loop& lp, const AnFace& an, bool outer, bool fallback_lune, const std::function<bool(const LoopEdge&)>& leaves_pole) {

    const size_t count = lp.edges.size();
    const auto start = [&](size_t k) { return lp.edges[k].reversed ? lp.edges[k].uv.back() : lp.edges[k].uv.front(); };
    const auto at_pole = [&](size_t k) { return leaves_pole(lp.edges[k]) || !std::get<2>(an_st_of(an, an_eval(an, start(k)[0], start(k)[1]))); };
    size_t first = 0;

    while (first < count && !at_pole(first))
        first++;

    for (size_t i = 1; first < count && i < count; i++) {
        const size_t k = (first + i) % count;
        const LoopEdge& prev = lp.edges[(k + count - 1) % count];
        const double n = at_pole(k) ? 0.0 : std::round(((prev.reversed ? prev.uv.front() : prev.uv.back())[0] - start(k)[0]) / (2.0 * PI));

        for (Point& p : lp.edges[k].uv)
            p[0] += n * 2.0 * PI;
    }

    // An outer loop through two poles (a lune) bounds the side on its left: the stretch from its last pole moves by a turn while the loop runs clockwise.
    size_t last = first;

    for (size_t i = 1; first < count && i < count; i++)
        last = at_pole((first + i) % count) ? (first + i) % count : last;

    const bool lune = last != first && (outer || (fallback_lune && std::abs(start(last)[1] - start(first)[1]) > 0.5 * PI));

    for (double turn : {2.0 * PI, -4.0 * PI})
        if (lune && loop_area(lp) < 0.0)
            for (size_t k = last; k != first; k = (k + 1) % count)
                for (Point& p : lp.edges[k].uv)
                    p[0] += turn;
}

/// Chart polyline of every edge of a loop, shifted by whole periods so consecutive edges of a projected loop meet, except at a pole or apex where u is free.
std::vector<std::vector<Point>> analytic_chains(const Loop& lp, const AnFace& an, const Window& w, const std::function<bool(const LoopEdge&)>& leaves_pole) {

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
        const Point& st = lp.edges[k].reversed ? lp.edges[k].uv.back() : lp.edges[k].uv.front();

        if (chains[k].empty() || chains[k - 1].empty() || leaves_pole(lp.edges[k]) || !std::get<2>(an_st_of(an, an_eval(an, st[0], st[1]))))
            continue;

        const int n = (int)std::round((chains[k - 1].back()[0] - chains[k].front()[0]) / period);
        const int m = an.kind == 5 ? (int)std::round((chains[k - 1].back()[1] - chains[k].front()[1]) / period) : 0;

        for (Point& p : chains[k]) {
            p[0] += n * period;
            p[1] += m * period;
        }
    }

    return chains;
}

/// Chart window of the loops; none when they are empty or wider than 16 quarter arcs.
std::optional<Window> analytic_window(const std::vector<Loop>& loops, const AnFace& an) {

    double smin = 0.0;
    double smax = 0.0;
    double tmin = 0.0;
    double tmax = 0.0;
    std::tie(smin, smax, tmin, tmax) = loops_bounds(loops);

    if (smin > smax)
        return std::nullopt;

    Window w;
    w.su0 = (int)std::floor(smin / PI_2 + 1e-9);
    w.nsu = std::max(1, (int)std::ceil(smax / PI_2 - 1e-9) - w.su0);
    w.t0 = tmin;
    w.t1 = tmax;

    if (w.nsu > 16)
        return std::nullopt;

    if (an.kind == 4 || an.kind == 5) {
        w.sv0 = (int)std::floor(tmin / PI_2 + 1e-9);

        int sv1 = (int)std::ceil(tmax / PI_2 - 1e-9);

        if (an.kind == 4) {
            w.sv0 = std::max(w.sv0, -1);
            sv1 = std::min(sv1, 1);
        }

        w.nsv = std::max(1, sv1 - w.sv0);

        if (w.nsv > 16)
            return std::nullopt;
    } else if (tmax - tmin < 1e-12) {
        return std::nullopt;
    } else {
        bool interior = false;

        for (const Loop& lp : loops)
            for (const LoopEdge& le : lp.edges)
                for (const Point& p : le.uv)
                    interior = interior || p[1] > std::max(le.uv.front()[1], le.uv.back()[1]) + 1e-12 * (tmax - tmin) ||
                        p[1] < std::min(le.uv.front()[1], le.uv.back()[1]) - 1e-12 * (tmax - tmin);

        const double pad = interior ? 0.01 * (tmax - tmin) : 0.0;
        const double apex = an.kind == 3 && std::sin(an.r2) != 0.0 ? -an.radius / std::sin(an.r2) : NAN;
        w.t0 = apex <= tmin && apex > tmin - pad ? apex : tmin - pad;
        w.t1 = apex >= tmax && apex < tmax + pad ? apex : tmax + pad;
    }

    return w;
}

/// Canonical (s, t) where the loop left off: the end of its last edge, else the first sample that projects; false when neither exists.
static std::tuple<double, double, bool> st_start(const AnFace& an, const Loop& lp, const std::vector<Point>& ordered) {

    if (!lp.edges.empty() && !lp.edges.back().uv.empty()) {
        const LoopEdge& pe = lp.edges.back();
        const Point q = pe.reversed ? pe.uv.front() : pe.uv.back();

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

/// Canonical (s, t) of 3D samples, s (and t on a torus) shifted by whole turns next to the sample before, the first next to (ps, pt).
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

        if (!ok && (k > 0 || have_prev))
            s = k > 0 ? st.back()[0] : ps;

        const double rs = k > 0 ? st.back()[0] : (have_prev ? ps : s);
        s -= 2 * PI * std::round((s - rs) / (2 * PI));

        if (an.kind == 5) {
            const double rt = k > 0 ? st.back()[1] : (have_prev ? pt : t);
            t -= 2 * PI * std::round((t - rt) / (2 * PI));
        }

        st.emplace_back(s, t, 0.0);
    }

    return st;
}

/// First and second derivatives of the preimage of a world curve at t: the surface jets solved in least squares; false where the chart is singular.
static bool uv_jets(const NurbsCurve& world, const SupportView& srf, double t, const Point& uv, Vector& d1, Vector& d2) {

    std::array<xyz, 3> c;
    std::array<xyz, 6> s;

    if (!world.jet(t, 2, c) || !srf.jet(uv[0], uv[1], 2, s))
        return false;

    const double a = s[3].dot(s[3]);
    const double b = s[3].dot(s[1]);
    const double d = s[1].dot(s[1]);
    const double det = a * d - b * b;

    if (!(det > 1e-20 * a * d))
        return false;

    const auto solve = [&](const xyz& r) {
        return Vector((d * s[3].dot(r) - b * s[1].dot(r)) / det, (a * s[1].dot(r) - b * s[3].dot(r)) / det, 0.0);
    };
    d1 = solve(c[1]);
    d2 = solve(c[2] - s[5] * (d1[0] * d1[0]) - s[4] * (2.0 * d1[0] * d1[1]) - s[2] * (d1[1] * d1[1]));

    return std::isfinite(d1[0] + d1[1] + d2[0] + d2[1]);
}

/// Point of a quintic Hermite piece at fraction f.
static Point quintic_at(const nurbs_hermite::QuinticSpan& s, double f) {

    const double h = s.last - s.first;
    std::array<Point, 6> c = {s.start, s.start + s.start_derivative * (h / 5), s.start + s.start_derivative * (2 * h / 5) + s.start_second * (h * h / 20),
        s.end - s.end_derivative * (2 * h / 5) + s.end_second * (h * h / 20), s.end - s.end_derivative * (h / 5), s.end};

    for (int level = 5; level > 0; level--)
        for (int k = 0; k < level; k++)
            c[k] = c[k] + (c[k + 1] - c[k]) * f;

    return c[0];
}

/// Two clamped curves of one degree joined where the first ends and the second starts, the second's weights scaled to meet the first's; invalid otherwise.
NurbsCurve joined(const NurbsCurve& a, const NurbsCurve& b) {

    const int p = a.degree();
    const int na = a.cv_count();
    const int nb = b.cv_count();
    NurbsCurve c(3, a.is_rational() || b.is_rational(), p + 1, na + nb - 1);

    if (b.degree() != p || !(b.weight(0) > 0.0))
        return NurbsCurve();

    c.m_nurbsknot = a.m_nurbsknot;

    for (size_t k = p; k < b.m_nurbsknot.size(); k++)
        c.m_nurbsknot.push_back(b.m_nurbsknot[k] - b.domain_start() + a.domain_end());

    const double scale = a.weight(na - 1) / b.weight(0);

    for (int i = 0; i < na + nb - 1; i++) {
        const bool first = i < na;
        double x = 0.0;
        double y = 0.0;
        double z = 0.0;
        double w = 0.0;
        std::tie(x, y, z, w) = first ? a.get_cv_4d(i) : b.get_cv_4d(i - na + 1);
        const double f = first ? 1.0 : scale;

        if (!c.set_cv_4d(i, x * f, y * f, z * f, w * f))
            return NurbsCurve();
    }

    return c.is_valid() ? c : NurbsCurve();
}

/// A B-spline curve crossing itself on a plane, with the loop cut out and a segment across (ShapeFix_Wire::FixSelfIntersectingEdge, RemoveLoop): cut at the crossing's two parameters, each moved outwards by a tenth of the step BSplCLib::Resolution gives the crossing's distance from the nearer vertex.
bool remove_loop(NurbsCurve& c, const Proj& proj, const Point& vs, const Point& ve, double tol) {

    if (c.is_rational() || c.cv_count() < 4)
        return false;

    const int p = c.degree();
    double slope = 0.0;

    for (int i = 1; i < c.cv_count(); i++) {
        const Point a = c.get_cv(i - 1), b = c.get_cv(i);
        slope = std::max(slope, (std::abs(b[0] - a[0]) + std::abs(b[1] - a[1]) + std::abs(b[2] - a[2])) / (c.m_nurbsknot[i + p - 1] - c.m_nurbsknot[i - 1]));
    }

    // The crossing farthest from the vertices first: Geom2dInt_GInter, which OCCT asks, leaves out one beside a vertex where the curve folds back onto its start.
    double reach = tol, a = 0.0, b = 0.0;

    for (const curve_intersection::Hit& hit : curve_self_intersection::intersect(exact_pcurve(proj, c), 1e-10).points) {
        const Point x = c.point_at(hit.a);
        const double d = std::min(x.distance(vs), x.distance(ve));

        if (d > reach)
            reach = d, a = std::min(hit.a, hit.b), b = std::max(hit.a, hit.b);
    }

    const double dt = 0.1 * std::min(1.0, 1.001 * reach) / (p * slope);
    const double t1 = a - dt, t2 = b + dt;

    if (!(a < b && t1 > c.domain_start() && t2 < c.domain_end()))
        return false;

    NurbsCurve first = c, last = c, bridge = NurbsCurve::create(false, 1, {c.point_at(t1), c.point_at(t2)});

    if (!first.trim(c.domain_start(), t1) || !last.trim(t2, c.domain_end()) || !bridge.increase_degree(p) || !bridge.set_domain(t1, t2))
        return false;

    const NurbsCurve cut = joined(joined(first, bridge), last);

    if (cut.is_valid())
        c = cut;

    return cut.is_valid();
}

/// Pcurve of a world curve on a surface in the world's own parameter, its ends at the preimages of first and last: rational linear pieces where the preimage keeps one coordinate (an iso line or circle, exact), else quintic Hermite pieces of the preimage and its jets; both split at the world's knots and at the surface knot lines crossed, the quintic ones halved until within tolerance / 64 of the preimage, or a quarter of the curve's distance from the surface where that is larger (ShapeFix_Edge::FixSameParameter: the tolerance carries the rest). Seeds are uv guesses at equal world parameter steps; error is the deviation from the world curve reached, its distance from the surface included. Invalid, without fitting, when that distance at the breaks already reaches budget.
static NurbsCurve fit_pcurve(const NurbsCurve& world, const SupportView& srf, const Preimage& pre, const std::vector<Point>& seeds,
                             const Point& first, const Point& last, double tol, double& error, double budget = INFINITY) {

    const double a = world.domain_start();
    const double b = world.domain_end();
    const auto near = [&](const Point& p, const std::vector<Point>& guesses, double t) {
        const double f = std::clamp((t - a) / (b - a), 0.0, 1.0) * (guesses.size() - 1);
        const size_t i = std::min((size_t)f, guesses.size() - 2);

        return pre(p, guesses[i] + (guesses[i + 1] - guesses[i]) * (f - i));
    };
    // The seeds swept by continuation (ShapeAnalysis_Surface::NextValueOfUV): each preimage from the previous one, unless it lands farther than the tolerance plus twice the previous gap and the seed's lands closer.
    std::vector<Point> track(2 * seeds.size() - 1);
    std::vector<double> gaps(track.size());
    const auto target = [&](size_t k) { return k == 0 ? first : k + 1 == track.size() ? last : world.point_at(a + (b - a) * k / (track.size() - 1)); };

    for (size_t k = 0; k < track.size(); k++) {
        const double t = a + (b - a) * k / (track.size() - 1);
        const Point p = target(k);
        const auto gap = [&](const Point& uv) { return Point(srf.point(uv[0], uv[1])).distance(p); };
        track[k] = k == 0 ? near(p, seeds, t) : pre(p, track[k - 1]);
        gaps[k] = gap(track[k]);

        if (k > 0 && gaps[k] > tol + 2.0 * gaps[k - 1]) {
            const Point other = near(p, seeds, t);
            const double h = gap(other);

            if (h < gaps[k]) {
                track[k] = other;
                gaps[k] = h;
            }
        }
    }

    // Swept back the same way from the last seed: a preimage that stayed behind where the surface idles or folds under the curve is taken from the one after it.
    for (size_t k = track.size(); k-- > 0;)
        if (k + 1 == track.size() || gaps[k] > tol + 2.0 * gaps[k + 1]) {
            const Point p = target(k), other = k + 1 == track.size() ? near(p, seeds, b) : pre(p, track[k + 1]);
            const double h = Point(srf.point(other[0], other[1])).distance(p);

            if (h < gaps[k]) {
                track[k] = other;
                gaps[k] = h;
            }
        }

    const auto value = [&](double t) { return near(t == a ? first : t == b ? last : world.point_at(t), track, t); };
    std::vector<double> breaks = world.get_span_vector();
    const std::vector<double> lines[2] = {srf.get_span_vector(0), srf.get_span_vector(1)};

    const int samples = std::clamp(256 / (int)breaks.size(), 2, 16);

    for (size_t i = 1, n = breaks.size(); i < n; i++) {
        double t0 = breaks[i - 1];
        Point p0 = value(t0);

        for (int k = 1; k <= samples; k++) {
            const double t1 = breaks[i - 1] + (breaks[i] - breaks[i - 1]) * k / samples;
            const Point p1 = value(t1);

            for (int dir = 0; dir < 2; dir++)
                for (double knot : lines[dir]) {
                    double lo = t0;
                    double hi = t1;
                    double flo = p0[dir] - knot;
                    double fhi = p1[dir] - knot;
                    double m = lo;
                    int side = 0;

                    if (!(flo * fhi < 0))
                        continue;

                    // Regula falsi, Illinois variant: the end kept twice has its value halved.
                    for (int it = 0; it < 60 && hi - lo > (b - a) * 1e-14; it++) {
                        m = lo + (hi - lo) * flo / (flo - fhi);
                        const double fm = value(m)[dir] - knot;

                        if (std::abs(fm) <= 1e-14 * (1.0 + std::abs(knot)))
                            break;

                        if (fm * flo > 0) {
                            lo = m;
                            flo = fm;
                            fhi *= side == -1 ? 0.5 : 1.0;
                            side = -1;
                        } else {
                            hi = m;
                            fhi = fm;
                            flo *= side == 1 ? 0.5 : 1.0;
                            side = 1;
                        }
                    }

                    breaks.push_back(m);
                }

            t0 = t1;
            p0 = p1;
        }
    }

    std::sort(breaks.begin(), breaks.end());
    breaks.erase(std::unique(breaks.begin(), breaks.end(), [&](double x, double y) { return y - x <= (b - a) * 1e-5; }), breaks.end());
    breaks.back() = b;

    std::vector<Point> at;
    std::vector<Point> mid;
    error = 0.0;

    for (size_t i = 0; i < breaks.size(); i++) {
        at.push_back(value(breaks[i]));

        if (i > 0) {
            const double t = 0.5 * (breaks[i - 1] + breaks[i]);
            mid.push_back(value(t));
            error = std::max(error, Point(srf.point(mid.back()[0], mid.back()[1])).distance(world.point_at(t)));
        }
    }

    const double off = error;

    if (off >= budget)
        return NurbsCurve();

    // At a pole the collapsed coordinate of an end follows the curve leaving it: just after it where the end is on the pole, else from far enough for the angle an end beside it has to mean nothing.
    for (Point* end : {&at.front(), &at.back()}) {
        const bool front = end == &at.front();
        const double beside = Point(srf.point((*end)[0], (*end)[1])).distance(front ? first : last);
        const double step = std::min(beside * 1e7, 0.375) * (front ? breaks[1] - a : b - breaks[breaks.size() - 2]), least = (b - a) * 1e-7;
        const auto past = [&](double h) { return value(front ? a + h : b - h); };

        for (int dir = 0; dir < 2; dir++)
            if (collapsed_dir(srf, *end, dir))
                (*end)[dir] = step <= least ? past(least)[dir] : 2.0 * past(step)[dir] - past(2.0 * step)[dir];
    }

    const auto deviation = [&](const NurbsCurve& pc, double t0, double t1) {
        double e = 0.0;

        for (int k = 1; k < 8; k++) {
            const Point q = pc.point_at(t0 + (t1 - t0) * k / 8.0);
            e = std::max(e, Point(srf.point(q[0], q[1])).distance(world.point_at(t0 + (t1 - t0) * k / 8.0)));
        }

        return e;
    };

    for (int fixed = 0; fixed < 2; fixed++) {
        const int moving = 1 - fixed;
        const double c = at[0][fixed];
        bool iso = true;

        for (const std::vector<Point>* points : {&at, &mid})
            for (const Point& p : *points)
                iso = iso && std::abs(p[fixed] - c) <= 1e-13 * (1.0 + std::abs(c));

        NurbsCurve pc(3, true, 2, (int)breaks.size());
        pc.m_nurbsknot = breaks;
        double w = 1.0;

        for (size_t i = 0; iso && i < breaks.size(); i++) {
            if (i > 0)
                w *= (mid[i - 1][moving] - at[i - 1][moving]) / (at[i][moving] - mid[i - 1][moving]);

            Point q = at[i];
            q[fixed] = c;
            iso = w > 0.0 && std::isfinite(w) && pc.set_cv_4d((int)i, q[0] * w, q[1] * w, 0.0, w);
        }

        error = 0.0;

        for (size_t i = 1; iso && i < breaks.size(); i++)
            error = std::max(error, deviation(pc, breaks[i - 1], breaks[i]));

        if (iso && pc.is_valid() && error <= off + tol / 64)
            return pc;
    }

    // One-sided jets inside the span toward t + h: the surface jets solved where the world curve is on the surface, else fourth-order differences of the preimage.
    const auto jets = [&](double t, double h, Vector& d1, Vector& d2) {
        const double inside = t + h * 1e-9;
        const Point p = value(inside);

        if (Point(srf.point(p[0], p[1])).distance(world.point_at(inside)) <= tol * 1e-3 && uv_jets(world, srf, inside, p, d1, d2))
            return true;

        std::array<Point, 5> f;

        for (int k = 0; k < 5; k++)
            f[k] = value(t + h * 0.01 * k);

        const double step = h * 0.01;
        d1 = ((f[1] - f[0]) * 48.0 - (f[2] - f[0]) * 36.0 + (f[3] - f[0]) * 16.0 - (f[4] - f[0]) * 3.0) * (1.0 / (12.0 * step));
        d2 = ((f[1] - f[0]) * -104.0 + (f[2] - f[0]) * 114.0 - (f[3] - f[0]) * 56.0 + (f[4] - f[0]) * 11.0) * (1.0 / (12.0 * step * step));

        return std::isfinite(d1[0] + d1[1] + d2[0] + d2[1]);
    };
    std::vector<nurbs_hermite::QuinticSpan> spans;
    double far = 0.0;
    error = 0.0;
    std::function<bool(double, double, const Point&, const Point&, int, double)> fill = [&](double t0, double t1, const Point& p0, const Point& p1, int depth, double above) {
        nurbs_hermite::QuinticSpan s{t0, t1, p0, p1, Vector(), Vector(), Vector(), Vector()};

        if (!jets(t0, t1 - t0, s.start_derivative, s.start_second) || !jets(t1, t0 - t1, s.end_derivative, s.end_second))
            return false;

        double e = 0.0;
        double gap = 0.0;

        for (int k = 1; k < 8; k++) {
            const Point q = quintic_at(s, k / 8.0);
            const Point p = value(t0 + (t1 - t0) * k / 8.0);
            const Point on = Point(srf.point(p[0], p[1]));
            e = std::max(e, Point(srf.point(q[0], q[1])).distance(on));
            gap = std::max(gap, on.distance(world.point_at(t0 + (t1 - t0) * k / 8.0)));
        }

        // Halving stops where it no longer halves the deviation: the preimage is not smooth there (a loose curve near a fold or a stall).
        if (e > std::max(tol / 64, gap / 4) && depth < 30 && spans.size() < 4000 && (depth < 4 || e < 0.5 * above)) {
            const double tm = 0.5 * (t0 + t1);
            const Point pm = value(tm);

            return fill(t0, tm, p0, pm, depth + 1, e) && fill(tm, t1, pm, p1, depth + 1, e);
        }

        error = std::max(error, e + gap);
        far = std::max(far, gap);
        spans.push_back(s);

        return true;
    };

    bool filled = true;

    for (size_t i = 1; filled && i < breaks.size(); i++)
        filled = fill(breaks[i - 1], breaks[i], at[i - 1], at[i], 0, INFINITY);

    const NurbsCurve quintic = filled ? nurbs_hermite::quintic(spans) : NurbsCurve();

    if (quintic.is_valid() && error <= std::max(1e3 * tol, 2.0 * far))
        return quintic;

    // Where the preimage does not settle (a curve far off its surface, or stalling over a collapsed stretch of it) the polyline of the swept seeds in the world's parameter bounds the error instead.
    track.front() = at.front();
    track.back() = at.back();
    NurbsCurve line = NurbsCurve::create(false, 1, track);
    double line_error = 0.0;

    for (size_t k = 0; k < track.size(); k++)
        line.m_nurbsknot[k] = a + (b - a) * k / (track.size() - 1);

    for (size_t k = 1; k < track.size() && line.is_valid(); k++)
        line_error = std::max(line_error, deviation(line, line.m_nurbsknot[k - 1], line.m_nurbsknot[k]));

    if (quintic.is_valid() && error <= line_error)
        return quintic;

    error = line_error;

    return line;
}

/// Bounds of a surface's partial derivatives as BSplSLib::Resolution takes them: its degree times the largest step between control points, in the sum of its
/// coordinates, over the knot span it covers; where the weights vary across that direction, the step of the weighted differences to every control point near it
/// over the smallest weight; both by the square root of 2.
std::array<double, 2> partial_bounds(const NurbsSurface& s) {

    std::array<double, 2> bound = {0.0, 0.0};
    double low = INFINITY;

    for (int i = 0; i < s.cv_count(0); i++)
        for (int j = 0; j < s.cv_count(1); j++)
            low = std::min(low, s.weight(i, j));

    for (int dir = 0; dir < 2; dir++) {
        const int along = s.cv_count(dir), across = s.cv_count(1 - dir), degree = s.degree(dir), other = s.degree(1 - dir);
        const auto pole = [&](int i, int j) { return dir == 0 ? s.get_cv(i, j) : s.get_cv(j, i); };
        const auto weight = [&](int i, int j) { return dir == 0 ? s.weight(i, j) : s.weight(j, i); };
        bool rational = false;

        for (int i = 0; i < along && !rational; i++)
            for (int j = 1; j < across && !rational; j++)
                rational = std::abs(weight(i, j) - weight(i, j - 1)) > std::abs(weight(i, j - 1)) * std::numeric_limits<double>::epsilon();

        for (int i = 1; i < along; i++) {
            const double span = s.nurbsknot(dir, i - 1 + degree) - s.nurbsknot(dir, i - 1);

            if (!(span > 0.0))
                continue;

            for (int j = 0; j < across; j++) {
                const Point p = pole(i, j), q = pole(i - 1, j);
                const double wp = weight(i, j), wq = weight(i - 1, j);

                if (!rational) {
                    bound[dir] = std::max(bound[dir], degree * (std::abs(p[0] - q[0]) + std::abs(p[1] - q[1]) + std::abs(p[2] - q[2])) / span);
                    continue;
                }

                for (int k = std::max(0, i - degree - 1); k <= std::min(along - 1, i + 2 * degree + 1); k++)
                    for (int l = std::max(0, j - other - 1); l <= std::min(across - 1, j + 2 * other + 1); l++) {
                        const Point c = pole(k, l);
                        double step = 0.0;

                        for (int d = 0; d < 3; d++)
                            step += std::abs((c[d] - p[d]) * wp - (c[d] - q[d]) * wq);

                        bound[dir] = std::max(bound[dir], degree * step / span / low);
                    }
            }
        }

        bound[dir] *= std::sqrt(2.0);
    }

    return bound;
}

/// Closest uv of p on a surface by Newton from a guess, on the guess's branch of the periods tau_u, tau_v (0 when open).
Point newton_uv(const NurbsSurface& srf, const Point& p, const Point& guess, double tau_u, double tau_v) {

    const std::pair<double, double> du = {srf.m_nurbsknot[0][srf.degree(0) - 1], srf.m_nurbsknot[0][srf.cv_count(0) - 1]};
    const std::pair<double, double> dv = {srf.m_nurbsknot[1][srf.degree(1) - 1], srf.m_nurbsknot[1][srf.cv_count(1) - 1]};
    const double su = tau_u > 0.0 ? tau_u * std::floor((guess[0] - du.first) / tau_u) : 0.0;
    const double sv = tau_v > 0.0 ? tau_v * std::floor((guess[1] - dv.first) / tau_v) : 0.0;
    double u = std::clamp(guess[0] - su, du.first, du.second);
    double v = std::clamp(guess[1] - sv, dv.first, dv.second);

    const double span_u = du.second - du.first, span_v = dv.second - dv.first;

    for (int it = 0; it < 50; it++) {
        std::array<xyz, 6> s;

        if (!srf.jet(u, v, 2, s))
            break;

        // Gauss-Newton for four steps, then Newton on the squared distance (its Hessian takes the second partials, so a point off the
        // surface converges quadratically where Gauss-Newton crawls), Gauss-Newton again where that Hessian is not positive.
        const xyz r = s[0] - xyz(p);
        const double rem = std::sqrt(r.dot(r));
        if (rem <= 1e-14)
            break;
        const xyz& pu = s[3];
        const xyz& pv = s[1];
        double a = pu.dot(pu);
        double b = pu.dot(pv);
        double d = pv.dot(pv);
        const double na = a + s[5].dot(r), nb = b + s[4].dot(r), nd = d + s[2].dot(r);

        if (it >= 4 && na > 0.0 && nd > 0.0 && na * nd - nb * nb > 1e-12 * na * nd) {
            a = na;
            b = nb;
            d = nd;
        }

        const double det = a * d - b * b;

        if (!(a > 0.0 || d > 0.0))
            break;

        // Where one partial vanishes (a collapsed boundary) the step runs along the other.
        const bool singular = !(det > 1e-24 * a * d) || !(std::min(a, d) > 0.0);
        double nu = singular ? (a > 0.0 ? u - pu.dot(r) / a : u) : u - (d * pu.dot(r) - b * pv.dot(r)) / det;
        double nv = singular ? (a > 0.0 ? v : v - pv.dot(r) / d) : v - (a * pv.dot(r) - b * pu.dot(r)) / det;

        // A step leaving the domain stops on its boundary, the other coordinate then minimised along it.
        const bool out_u = nu < du.first || nu > du.second;

        if (out_u && d > 0.0)
            nv = v - pv.dot(r) / d;

        if ((nv < dv.first || nv > dv.second) && !out_u && a > 0.0)
            nu = u - pu.dot(r) / a;

        nu = std::clamp(nu, du.first, du.second);
        nv = std::clamp(nv, dv.first, dv.second);
        double step_u = nu - u, step_v = nv - v;
        if (const double scale = std::max(span_u > 0.0 ? std::abs(step_u) / (0.5 * span_u) : 0.0, span_v > 0.0 ? std::abs(step_v) / (0.5 * span_v) : 0.0); scale > 1.0) {
            step_u /= scale;
            step_v /= scale;
        }
        double alpha = 1.0;
        while (alpha > 1.0 / 32.0) {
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

    // On the seam of a closed direction both ends are the point: the one next to the guess.
    u += su + (tau_u > 0.0 ? tau_u * std::round((guess[0] - u - su) / tau_u) : 0.0);
    v += sv + (tau_v > 0.0 ? tau_v * std::round((guess[1] - v - sv) / tau_v) : 0.0);

    return Point(u, v, 0.0);
}

/// Chart uv of p on an analytic window, on the turn next to the guess; at a pole or apex the guess's u.
Point analytic_uv(const AnFace& an, const Window& w, const Point& p, const Point& guess) {

    double s = 0.0;
    double t = 0.0;
    bool radial = false;
    std::tie(s, t, radial) = an_st_of(an, p);
    Point q = chart_point(an, w, Point(s, t, 0.0));
    q[0] = radial ? q[0] + 4.0 * std::round((guess[0] - q[0]) / 4.0) : guess[0];

    if (an.kind == 5)
        q[1] += 4.0 * std::round((guess[1] - q[1]) / 4.0);

    return q;
}

/// Faces of a closed shell oriented consistently (ShapeFix_Shell): within each set of faces joined by edges used twice, the faces whose uses repeat a neighbour's direction are flipped, the larger part keeping the file's orientation.
void orient_shell(const BRep& brep, std::vector<BRepRef>& faces) {

    std::vector<std::vector<std::pair<int, int>>> uses(brep.m_edges.size());

    for (int k = 0; k < (int)faces.size(); k++)
        for (const BRepRef& wr : brep.m_faces[faces[k].index].wires)
            for (const BRepRef& er : brep.wire_edges(wr))
                if (!brep.m_edges[er.index].degenerated)
                    uses[er.index].push_back({k, brep_compose(faces[k].orientation, er.orientation) == BRepOrientation::Forward ? 1 : -1});

    std::vector<std::vector<std::pair<int, int>>> adjacent(faces.size());

    for (const std::vector<std::pair<int, int>>& u : uses)
        if (u.size() == 2 && u[0].first != u[1].first) {
            adjacent[u[0].first].push_back({u[1].first, u[0].second == u[1].second});
            adjacent[u[1].first].push_back({u[0].first, u[0].second == u[1].second});
        }

    std::vector<int> flip(faces.size(), -1);

    for (int seed = 0; seed < (int)faces.size(); seed++) {
        if (flip[seed] >= 0)
            continue;

        std::vector<int> part{seed};
        flip[seed] = 0;

        for (size_t i = 0; i < part.size(); i++)
            for (const std::pair<int, int>& next : adjacent[part[i]])
                if (flip[next.first] < 0) {
                    flip[next.first] = flip[part[i]] ^ next.second;
                    part.push_back(next.first);
                }

        const size_t flipped = std::count_if(part.begin(), part.end(), [&](int k) { return flip[k] == 1; });

        for (int k : part)
            if (flip[k] == (2 * flipped > part.size() ? 0 : 1))
                faces[k].orientation = brep_reverse(faces[k].orientation);
    }
}


/// The second use of an edge on the same surface is a seam: the forward use keeps curve_2d_index, the reversed one curve_2d_index_2.
void BRepBuilder::attach_pcurve(int edge, int si, int c2, bool reversed_use) {
    if (BRepCurveOnSurface* pc = brep.find_pcurve(edge, si)) {
        if (reversed_use)
            pc->curve_2d_index_2 = c2;
        else {
            pc->curve_2d_index_2 = pc->curve_2d_index;
            pc->curve_2d_index = c2;
        }
        return;
    }
    brep.add_pcurve(edge, si, c2);
}

/// ShapeFix_Wire::FixGaps2d: close a tiny non-collapsed UV gap where adjacent curves cross. One they do not cross at stays open, as OCCT's reader leaves it: the vertex covers it.
/// Of two edges that share both their vertices, a crossing nearer the other vertex is not at this one (ShapeAnalysis_Wire::CheckIntersectingEdges).
bool BRepBuilder::close_uv_gap_pair(const Surface& srf, int e1_idx, bool r1, NurbsCurve& c1, bool c1_at_start, int e2_idx, bool r2, NurbsCurve& c2, bool c2_at_start) {

    if (e1_idx == e2_idx || !c1.is_valid() || !c2.is_valid())
        return false;

    BRepEdge& e1 = brep.m_edges[e1_idx];
    BRepEdge& e2 = brep.m_edges[e2_idx];

    if (e1.degenerated || e2.degenerated)
        return false;

    const int v1 = r1 ? e1.start_vertex : e1.end_vertex;
    const int v2 = r2 ? e2.end_vertex : e2.start_vertex;

    if (v1 != v2)
        return false;

    const Point a = c1_at_start ? c1.point_at_start() : c1.point_at_end();
    const Point b = c2_at_start ? c2.point_at_start() : c2.point_at_end();

    if (a.distance(b) <= 1e-9 * (1.0 + std::abs(a[0]) + std::abs(a[1])))
        return false;

    const int far1 = r1 ? e1.end_vertex : e1.start_vertex, far2 = r2 ? e2.start_vertex : e2.end_vertex;
    const auto here = [&](double u, double v) {
        const Point p = srf.point_at(u, v);
        return far1 != far2 || p.distance(brep.m_vertices[v1].point) < p.distance(brep.m_vertices[far1].point);
    };
    const auto crosses_uv = [&](const NurbsCurve& p, const NurbsCurve& q) {
        constexpr int N = 32;
        const auto sample = [](const NurbsCurve& c) {
            std::vector<Point> pts(N + 1);
            const double t0 = c.domain_start(), t1 = c.domain_end();
            for (int k = 0; k <= N; ++k)
                pts[k] = c.point_at(t0 + (t1 - t0) * k / N);
            return pts;
        };
        const auto orient = [](const Point& o, const Point& u, const Point& v) {
            return (u[0] - o[0]) * (v[1] - o[1]) - (u[1] - o[1]) * (v[0] - o[0]);
        };
        const std::vector<Point> sp = sample(p), sq = sample(q);
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j) {
                const double d1 = orient(sp[i], sp[i + 1], sq[j]), d2 = orient(sp[i], sp[i + 1], sq[j + 1]);
                const double d3 = orient(sq[j], sq[j + 1], sp[i]), d4 = orient(sq[j], sq[j + 1], sp[i + 1]);
                if (((d1 > 0.0 && d2 < 0.0) || (d1 < 0.0 && d2 > 0.0)) && ((d3 > 0.0 && d4 < 0.0) || (d3 < 0.0 && d4 > 0.0))
                    && here(sq[j][0] + d1 / (d1 - d2) * (sq[j + 1][0] - sq[j][0]), sq[j][1] + d1 / (d1 - d2) * (sq[j + 1][1] - sq[j][1])))
                    return true;
            }
        return false;
    };

    if (!crosses_uv(c1, c2))
        return false;

    const Point pa = srf.point_at(a[0], a[1]), pb = srf.point_at(b[0], b[1]);
    const Point mpnt(0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.0), pm = srf.point_at(mpnt[0], mpnt[1]);
    const double span3 = pa.distance(pb), half = std::max(pa.distance(pm), pb.distance(pm));
    const double lim = 2.0 * std::max({vertex_tolerance(v1), e1.tolerance, e2.tolerance, r.uncertainty()});

    if (!(span3 > 1e-9) || span3 > lim || half > 0.75 * span3 + 1e-12)
        return false;

    const auto edge_chord = [&](int e_idx) {
        const BRepEdge& e = brep.m_edges[e_idx];
        if (e.curve_3d_index < 0)
            return 0.0;
        const Curve c3 = brep.edge_curve(e_idx);
        const auto [t0, t1] = c3.domain();
        const Point p0 = c3.point_at(t0), p1 = c3.point_at(0.5 * (t0 + t1)), p2 = c3.point_at(t1);
        return std::max({p0.distance(p2), p0.distance(p1), p1.distance(p2)});
    };

    if (half > 0.1 * edge_chord(e1_idx) || half > 0.1 * edge_chord(e2_idx))
        return false;

    const auto set_end = [](NurbsCurve& c, bool at_start, const Point& target) {
        if (c.degree() == 1)
            c.increase_degree(2);
        const int idx = at_start ? 0 : c.cv_count() - 1;
        const auto [x, y, z, w] = c.get_cv_4d(idx);
        c.set_cv_4d(idx, target[0] * w, target[1] * w, z, w);
    };

    set_end(c1, c1_at_start, mpnt);
    set_end(c2, c2_at_start, mpnt);
    const auto world_end = [&](int e_idx, bool at_end) {
        const Curve c3 = brep.edge_curve(e_idx);
        return c3.point_at(at_end ? c3.domain().second : c3.domain().first);
    };

    if (e1.curve_3d_index >= 0)
        e1.tolerance = std::max(e1.tolerance, pm.distance(world_end(e1_idx, !r1)));

    if (e2.curve_3d_index >= 0)
        e2.tolerance = std::max(e2.tolerance, pm.distance(world_end(e2_idx, r2)));

    reach[v1] = std::max(reach[v1], pm.distance(brep.m_vertices[v1].point));
    return true;
}

/// ShapeAnalysis_Wire::CheckIntersectingEdges and ShapeFix_Wire::FixIntersectingEdges out of TopoMode, for an edge and the next on a surface whose pcurves cross beside their vertex:
/// each edge takes half the gap of the crossing plus how far it runs off the chord from there to the vertex (ComputeLocalDeviation), and the vertex the crossing where that is no less.
void BRepBuilder::fix_intersecting_edges(int si, const BRepRef& er1, const BRepRef& er2, bool& current) {
    const bool r1 = er1.orientation == BRepOrientation::Reversed, r2 = er2.orientation == BRepOrientation::Reversed;
    BRepEdge& e1 = brep.m_edges[er1.index];
    BRepEdge& e2 = brep.m_edges[er2.index];
    const auto pcurve = [&](int edge_idx, BRepOrientation o, std::pair<double, double>& range) -> std::optional<Curve2d> {
        const BRepCurveOnSurface* use = brep.find_pcurve(edge_idx, si);
        const int index = use ? use->index_for(o) : -1;
        if (index < 0)
            return std::nullopt;
        range = brep.pcurve_range(*use, use->use_second(o));
        Curve2d c = brep.m_curves_2d[index];
        c.set_domain(range.first, range.second);
        return c;
    };
    std::pair<double, double> d1, d2;
    const std::optional<Curve2d> c1 = pcurve(er1.index, er1.orientation, d1), c2 = pcurve(er2.index, er2.orientation, d2);
    const int v = r1 ? e1.start_vertex : e1.end_vertex;
    if (!c1 || !c2 || v != (r2 ? e2.end_vertex : e2.start_vertex) || e1.curve_3d_index < 0 || e2.curve_3d_index < 0 || !(d1.second - d1.first > 1e-9) || !(d2.second - d2.first > 1e-9))
        return;
    const double end1 = r1 ? d1.first : d1.second, end2 = r2 ? d2.second : d2.first;
    if (const Point a = c1->point_at(end1), b = c2->point_at(end2); c1->kind() == Curve::Kind::Line && c2->kind() == Curve::Kind::Line && a.distance(b) <= 1e-9 * (1.0 + std::abs(a[0]) + std::abs(a[1])))
        return;
    if (!current) {
        brep.update_tolerances();
        current = true;
    }
    const Curve w1 = brep.edge_curve(er1.index), w2 = brep.edge_curve(er2.index);
    const auto on1 = [&, e = brep.edge_range(er1.index)](double t) { return e.first + (e.second - e.first) * (t - d1.first) / (d1.second - d1.first); };
    const auto on2 = [&, e = brep.edge_range(er2.index)](double t) { return e.first + (e.second - e.first) * (t - d2.first) / (d2.second - d2.first); };
    const Point pnt = brep.m_vertices[v].point, before = brep.m_vertices[r1 ? e1.end_vertex : e1.start_vertex].point;
    const bool closed = (r1 ? e1.end_vertex : e1.start_vertex) == (r2 ? e2.start_vertex : e2.end_vertex);
    const double max_tolerance = std::max(1.0, r.uncertainty());
    // The vertex as ShapeAnalysis_Edge::CheckVertexTolerance leaves it: 1.0000001 times the gap that sets it.
    const double held = 1.0000001 * brep.m_vertices[v].tolerance;
    double tol = held, range1 = INFINITY, range2 = INFINITY;
    const double tolt = std::min(tol, std::max({e1.tolerance, e2.tolerance, r.uncertainty()}));
    const auto middle = [](const Curve2d& c, const std::pair<double, double>& d, const Point& p) { return std::min(c.point_at(d.first).distance(p), c.point_at(d.second).distance(p)) > 1e-10; };
    const auto off = [&](const Curve& c, const Point& pint, double f, double l) {
        const Vector chord = pnt - pint;
        double dev = 0.0;
        for (int i = 1; i < 10; ++i)
            dev = std::max(dev, (c.point_at(f + i * (l - f) / 10) - pint).cross(chord).magnitude() / chord.magnitude());
        return dev;
    };
    for (const curve_intersection::Hit& hit : curve_intersection::intersect(c1->nurbs(), c2->nurbs(), 1e-10).points) {
        const double t1 = c1->kind() == Curve::Kind::Nurbs ? hit.a : c1->closest_parameter(hit.point), t2 = c2->kind() == Curve::Kind::Nurbs ? hit.b : c2->closest_parameter(hit.point);
        if ((!middle(*c1, d1, hit.point) && !middle(*c2, d2, hit.point)) || t1 < d1.first - 1e-9 || t1 > d1.second + 1e-9 || t2 < d2.first - 1e-9 || t2 > d2.second + 1e-9)
            continue;
        const Point pi1 = w1.point_at(on1(t1)), pi2 = w2.point_at(on2(t2)), pint((pi1[0] + pi2[0]) / 2, (pi1[1] + pi2[1]) / 2, (pi1[2] + pi2[2]) / 2);
        const double dist = std::max(pi1.distance(pnt), pi2.distance(pnt)), near1 = std::abs(end1 - t1), near2 = std::abs(end2 - t2);
        if (dist <= tolt || (closed && dist >= pint.distance(before)) || (near1 > range1 && near2 > range2))
            continue;
        const double rad = 0.5 * pi1.distance(pi2);
        double newtol = 1.0001 * (pnt.distance(pint) + rad);
        if (const double te1 = rad + off(w1, pint, on1(t1), on1(end1)), te2 = rad + off(w2, pint, on2(end2), on2(t2)); newtol > tol && std::max(te1, te2) < std::min(max_tolerance, newtol)) {
            if (e1.tolerance < te1 || e2.tolerance < te2)
                for (const auto& [e, te] : {std::pair{&e1, te1}, std::pair{&e2, te2}}) {
                    e->tolerance = std::max(e->tolerance, 1.000001 * te);
                    for (const int u : {e->start_vertex, e->end_vertex})
                        brep.m_vertices[u].tolerance = std::max(brep.m_vertices[u].tolerance, 1.000001 * te);
                }
            newtol = 1.000001 * std::max(te1, te2);
        }
        if (newtol <= max_tolerance) {
            range1 = near1;
            range2 = near2;
            tol = std::max(tol, newtol);
        }
    }
    if (tol > held)
        brep.m_vertices[v].tolerance = std::max(brep.m_vertices[v].tolerance, tol);
}

/// Close non-collapsed UV gaps in pending loops before face orientation and splitting.
void BRepBuilder::close_uv_gaps(int si, std::vector<std::vector<PendingEdge>>& loops) {

    const Surface& srf = brep.m_surfaces[si];

    for (std::vector<PendingEdge>& lp : loops)
        for (size_t i = 0; i < lp.size(); ++i) {
            PendingEdge& cur = lp[i];
            PendingEdge& nxt = lp[(i + 1) % lp.size()];

            if (close_uv_gap_pair(srf, cur.edge, cur.reversed, cur.c2d, false, nxt.edge, nxt.reversed, nxt.c2d, true))
                cur.along = nxt.along = NurbsCurve();
        }
}

/// Face from its surface and loops (outer first), oriented in the shell by reversed_face; when the closed outer loop runs clockwise on the surface (an inconsistent file) every loop is turned around (ShapeFix_Face::FixOrientation).
void BRepBuilder::finish_face(int si, bool reversed_face, std::vector<std::vector<PendingEdge>> loops) {

    if (loops.empty() || loops.front().empty())
        throw std::runtime_error("face has no edge loop");

    close_uv_gaps(si, loops);

    double area = 0.0;
    double size = 0.0;

    Point a = loops.front().back().c2d.point_at_end();
    for (const PendingEdge& pe : loops.front())
        for (int k = 0; k <= 16; k++) {
            const double t0 = pe.c2d.domain_start();
            const double t1 = pe.c2d.domain_end();
            const Point b = pe.c2d.point_at(t0 + (t1 - t0) * k / 16.0);
            area += a[0] * b[1] - b[0] * a[1];
            size = std::max(size, b.distance(loops.front().front().c2d.point_at_start()));
            a = b;
        }

    // Whether a loop comes back to where it began: what its vertex covers is no gap; ends at one point of the surface that lie apart here are a turn or a pole apart.
    const auto comes_back = [&](const std::vector<PendingEdge>& lp, double extent) {
        const Point p = lp.back().c2d.point_at_end(), q = lp.front().c2d.point_at_start();
        if (p.distance(q) <= 1e-6 * extent)
            return true;
        const auto lift = [&](double t) { return brep.m_surfaces[si].point_at(p[0] + (q[0] - p[0]) * t, p[1] + (q[1] - p[1]) * t); };
        const double gap = lift(0.0).distance(lift(1.0));
        return gap > 1e-7 && lift(0.5).distance(lift(0.0)) <= gap && lift(0.5).distance(lift(1.0)) <= gap;
    };

    const auto reverse_loop = [](std::vector<PendingEdge>& lp) {
        std::reverse(lp.begin(), lp.end());
        for (PendingEdge& pe : lp) {
            pe.reversed = !pe.reversed;
            if (!pe.c2d.reverse())
                throw std::runtime_error("pcurve could not be reversed");
        }
    };

    if (area < 0.0 && comes_back(loops.front(), size))
        reverse_loop(loops.front());

    // A loop that comes back to one of its vertices at the same point of the surface is two loops, split there
    // (ShapeFix_Face::FixLoopWire); at a seam or across a pole the points differ, and a degenerated edge makes no loop (ShapeAnalysis_Wire::CheckLoop).
    const auto start = [&](const PendingEdge& pe) { return pe.reversed ? brep.m_edges[pe.edge].end_vertex : brep.m_edges[pe.edge].start_vertex; };
    bool split = false;
    for (size_t k = 0; k < loops.size(); k++)
        for (size_t a = 0; a < loops[k].size(); a++)
            for (size_t b = a + 2; b < loops[k].size() && b - a < loops[k].size() - 1; b++) {
                const Point p = loops[k][a].c2d.point_at_start(), q = loops[k][b].c2d.point_at_start();
                if (start(loops[k][a]) != start(loops[k][b]) || brep.m_edges[loops[k][a].edge].degenerated || brep.m_edges[loops[k][b].edge].degenerated ||
                    p.distance(q) > 1e-9 * (1.0 + std::abs(p[0]) + std::abs(p[1])))
                    continue;
                std::vector<PendingEdge> piece(loops[k].begin() + a, loops[k].begin() + b);
                loops[k].erase(loops[k].begin() + a, loops[k].begin() + b);
                loops.push_back(std::move(piece));
                split = true;
                b = a + 1;
            }

    // Loops running counterclockwise each bound a face of their own with the clockwise loops inside them (ShapeFix_Face::FixSplitFace).
    std::vector<std::vector<Point>> polygons;
    std::vector<double> areas;
    std::vector<uint8_t> closed;

    for (const std::vector<PendingEdge>& lp : loops) {
        polygons.emplace_back();
        areas.push_back(0.0);
        double poly_size = 0.0;

        for (const PendingEdge& pe : lp)
            for (int k = 0; k < 16; k++) {
                polygons.back().push_back(pe.c2d.point_at(pe.c2d.domain_start() + (pe.c2d.domain_end() - pe.c2d.domain_start()) * k / 16.0));
                poly_size = std::max(poly_size, polygons.back().back().distance(lp.front().c2d.point_at_start()));
            }

        for (size_t k = 0; k < polygons.back().size(); k++) {
            const Point& a = polygons.back()[k];
            const Point& b = polygons.back()[(k + 1) % polygons.back().size()];
            areas.back() += a[0] * b[1] - b[0] * a[1];
        }

        closed.push_back(comes_back(lp, poly_size));
    }

    // The outer loop runs counterclockwise: a clockwise first loop a split left first gives way to the largest that does.
    const size_t largest = std::max_element(areas.begin(), areas.end()) - areas.begin();
    if (split && areas[0] < 0.0 && areas[largest] > 0.0) {
        std::swap(loops[0], loops[largest]);
        std::swap(polygons[0], polygons[largest]);
        std::swap(areas[0], areas[largest]);
        std::swap(closed[0], closed[largest]);
    }

    const auto inside = [](const std::vector<Point>& polygon, const Point& p) {
        bool in = false;

        for (size_t k = 0, j = polygon.size() - 1; k < polygon.size(); j = k++)
            if ((polygon[k][1] > p[1]) != (polygon[j][1] > p[1]) &&
                p[0] < polygon[j][0] + (polygon[k][0] - polygon[j][0]) * (p[1] - polygon[j][1]) / (polygon[k][1] - polygon[j][1]))
                in = !in;

        return in;
    };

    // Whether a loop lies in no other, nor would a turn away (ShapeFix_Face::FixOrientation); the others are drawn finely, as a hole may lie close to their edge.
    const auto apart = [&](size_t k) {
        const auto form = forms.find(si);
        const std::pair<double, double> span = surface_periods(brep.m_surfaces[si].nurbs());
        // The chart of a round surface runs in quarter arcs, that of a swept one in its own parameters.
        const auto turn = [&](int d) { return form == forms.end() ? (d == 0 ? span.first : span.second) : form->second.period(d) / (form->second.kind() < Surface::Kind::Revolution ? PI_2 : 1.0); };
        for (size_t j = 0; j < loops.size(); j++) {
            if (j == k)
                continue;
            std::vector<Point> fine;
            for (const PendingEdge& pe : loops[j])
                for (int i = 0; i < 256; i++)
                    fine.push_back(pe.c2d.point_at(pe.c2d.domain_start() + (pe.c2d.domain_end() - pe.c2d.domain_start()) * i / 256.0));
            for (const Point& p : polygons[k])
                for (int t = 0; t < 9; t++)
                    if (inside(fine, Point(p[0] + (t % 3 - 1) * turn(0), p[1] + (t / 3 - 1) * turn(1), 0.0)))
                        return false;
        }
        return std::find(closed.begin(), closed.end(), 0) == closed.end();
    };
    // A counterclockwise loop inside another is turned around into its hole, a clockwise one apart from all others into a boundary.
    for (size_t k = 1; k < loops.size(); k++) {
        if (!closed[k] || areas[k] == 0.0)
            continue;
        int depth = 0;
        for (size_t j = 0; j < loops.size(); j++)
            if (j != k && closed[j] && inside(polygons[j], polygons[k][0]))
                depth++;
        if (areas[k] > 0.0 ? depth % 2 == 1 : depth == 0 && apart(k)) {
            reverse_loop(loops[k]);
            std::reverse(polygons[k].begin(), polygons[k].end());
            areas[k] = -areas[k];
        }
    }
    std::vector<size_t> outers = {0};

    for (size_t k = 1; k < loops.size(); k++)
        if (areas[k] > 0.0 && !inside(polygons[0], polygons[k][0]))
            outers.push_back(k);

    // Each loop's face: its own when it bounds one, else the first that holds it, else the first.
    std::vector<size_t> owner(loops.size(), 0);

    for (size_t k = 0; k < loops.size(); k++)
        for (size_t o : outers)
            if (o == k || (outers.size() > 1 && std::find(outers.begin(), outers.end(), k) == outers.end() && inside(polygons[o], polygons[k][0]))) {
                owner[k] = o;
                break;
            }

    for (size_t o : outers) {
        std::vector<BRepRef> wires;

        for (size_t k = 0; k < loops.size(); k++) {
            if (owner[k] != o)
                continue;

            std::vector<BRepRef> refs;

            for (const PendingEdge& pe : loops[k]) {
                NurbsCurve c = pe.reversed && pe.along.is_valid() ? pe.along : pe.c2d;

                if (!pe.reversed || pe.along.is_valid() || c.reverse())
                    attach_pcurve(pe.edge, si, brep.add_curve_2d(c), pe.reversed);

                refs.push_back({pe.edge, pe.reversed ? BRepOrientation::Reversed : BRepOrientation::Forward});
            }

            if (!refs.empty())
                wires.insert(k == o ? wires.begin() : wires.end(), {brep.add_wire(refs), BRepOrientation::Forward});
        }

        const int fi = brep.add_face(si, wires);
        face_refs.push_back({fi, reversed_face ? BRepOrientation::Reversed : BRepOrientation::Forward});
    }
}

/// Pcurve of an edge use on srf, fitted from uv seeds in the edge direction (its ends at the vertices where the curve reaches them within tolerance), or the file's pcurve with deviation file_error where that is closer; returned in the traversal direction, the edge tolerance carrying the deviation at the control points.
NurbsCurve BRepBuilder::use_pcurve(int edge, bool reversed, const SupportView& srf, const Preimage& pre, const std::vector<Point>& seeds,
                      const NurbsCurve& file, double file_error) {

    const BRepEdge& be = brep.m_edges[edge];

    if (be.curve_3d_index < 0 || brep.m_curves_3d[be.curve_3d_index].nurbs().get_span_vector().empty())
        throw std::runtime_error("edge " + std::to_string(edge) + " has no curve to fit a pcurve along (degenerated " + std::to_string(be.degenerated) + ")");

    const NurbsCurve& world = brep.m_curves_3d[be.curve_3d_index].nurbs();
    const Point& vs = brep.m_vertices[be.start_vertex].point;
    const Point& ve = brep.m_vertices[be.end_vertex].point;
    double error = 0.0;
    NurbsCurve pc = fit_pcurve(world, srf, pre, seeds, world.point_at_start().distance(vs) <= tolerance ? vs : world.point_at_start(),
                               world.point_at_end().distance(ve) <= tolerance ? ve : world.point_at_end(), tolerance, error, file_error);
    const double fitted = pc.is_valid() ? control_deviation(world, pc, [&](double u, double v) { return srf.point(u, v); }) : INFINITY;

    // XSAlgo_ShapeProcessor::CheckPCurve: the file's pcurve stays unless the fit is closer; a fit farther off than the file's between the control points, and twice as far as at them, has left its branch.
    if (file_error < fitted || error > std::max(2.0 * fitted, file_error)) {
        pc = file;
        error = file_error;
    } else {
        error = fitted;
    }

    if (!pc.is_valid() || (reversed && !pc.reverse()))
        throw std::runtime_error("edge pcurve could not be fitted");

    // Control points kept in the domain of an open direction, so a pcurve along a boundary does not leave it by rounding.
    const std::pair<double, double> periods = srf.periods();

    for (int i = 0; i < pc.cv_count(); i++) {
        auto [x, y, z, w] = pc.get_cv_4d(i);

        for (int d = 0; d < 2; d++)
            if ((d == 0 ? periods.first : periods.second) == 0.0)
                (d == 0 ? x : y) = w * std::clamp((d == 0 ? x : y) / w, srf.domain(d).first, srf.domain(d).second);

        pc.set_cv_4d(i, x, y, z, w);
    }

    brep.m_edges[edge].tolerance = std::max(be.tolerance, error);

    if (std::isfinite(file_error))
        for (const int vertex : {be.start_vertex, be.end_vertex})
            reach[vertex] = std::max(reach[vertex], error);

    return pc;
}

/// Canonical (s, t) samples of an edge use in curve order, unwrapped along the traversal after the uses already in lp.
std::vector<Point> BRepBuilder::use_st(const AnFace& an, const Loop& lp, int edge, bool reversed) {

    std::vector<Point> ordered = sample_nurbs(brep.m_curves_3d[brep.m_edges[edge].curve_3d_index].nurbs(), 48);

    if (reversed)
        std::reverse(ordered.begin(), ordered.end());

    double ps = 0.0;
    double pt = 0.0;
    bool have_prev = false;
    std::tie(ps, pt, have_prev) = st_start(an, lp, ordered);
    std::vector<Point> st = st_unwrapped(an, ordered, ps, pt, have_prev);

    if (!std::get<2>(an_st_of(an, ordered[0])))
        st[0][0] = st[1][0];

    if (reversed)
        std::reverse(st.begin(), st.end());

    return st;
}

/// Seam at angle s of a turned surface from the feet of a to b on it (the iso line ShapeFix_Face::FixMissingSeam inserts): the generator of a cylinder or cone, the meridian arc of a sphere, or of a torus up or down from a, its whole circle where a is b.
NurbsCurve BRepBuilder::seam_curve(const AnFace& an, double s, const Point& a, const Point& b, bool up) {

    const Point pa = an_eval(an, s, std::get<1>(an_st_of(an, a)));
    const Point pb = an_eval(an, s, std::get<1>(an_st_of(an, b)));

    if (an.kind == 2 || an.kind == 3)
        return NurbsCurve::create(false, 1, {pa, pb});

    Axis2 meridian;
    meridian.ax = an.a.ax * std::cos(s) + an.a.ay * std::sin(s);
    meridian.origin = an.kind == 4 ? an.a.origin : an.a.origin + meridian.ax * an.radius;
    meridian.ay = an.a.az * ((an.kind == 4 ? std::get<1>(an_st_of(an, pb)) >= std::get<1>(an_st_of(an, pa)) : up) ? 1.0 : -1.0);
    meridian.az = meridian.ax.cross(meridian.ay);
    meridian.ok = true;

    return circle_nurbs(meridian, an.kind == 4 ? an.radius : an.r2, pa, pb, 0, a.distance(b) > 0.0);
}

/// Split an edge at t of its curve, through splits for every use.
bool BRepBuilder::split_edge(int edge, double t) {

    const NurbsCurve world = brep.m_curves_3d[brep.m_edges[edge].curve_3d_index].nurbs();
    NurbsCurve head = world;
    NurbsCurve tail = world;

    if (!(t > world.domain_start()) || !(t < world.domain_end()) || !head.trim(world.domain_start(), t) || !tail.trim(t, world.domain_end()))
        return false;

    const BRepEdge e = brep.m_edges[edge];
    const int p = brep.add_vertex(world.point_at(t));
    const int e1 = brep.add_edge(brep.add_curve_3d(head), e.start_vertex, p);
    const int e2 = brep.add_edge(brep.add_curve_3d(tail), p, e.end_vertex);
    splits[edge] = {e1, e2, (t - world.domain_start()) / (world.domain_end() - world.domain_start())};

    return true;
}

/// Split an edge that runs through a pole of a sphere with no vertex there, as ShapeFix_Wire::FixEdgeCurves does: its angle jumps there.
void BRepBuilder::split_at_poles(int edge, const AnFace& an) {

    for (const double t : {-PI_2, PI_2})
        for (const int piece : pieces(edge, false)) {
            const NurbsCurve world = brep.m_curves_3d[brep.m_edges[piece].curve_3d_index].nurbs();
            const double at = world.closest_parameter(an_eval(an, 0.0, t));
            const Point p = world.point_at(at);

            if (p.distance(an_eval(an, 0.0, t)) <= 1e-7 && std::min(p.distance(world.point_at_start()), p.distance(world.point_at_end())) > 1e-7 && split_edge(piece, at))
                break;
        }
}

/// Split the edge of a loop that crosses angle s (about the axis of an) there, for this loop and, through splits, for every other use.
void BRepBuilder::split_at_angle(Loop& lp, const AnFace& an, double s) {

    for (size_t k = 0; k < lp.edges.size(); k++) {
        const LoopEdge le = lp.edges[k];
        const NurbsCurve world = brep.m_curves_3d[brep.m_edges[le.edge_idx].curve_3d_index].nurbs();
        const auto off = [&](double t) { return std::remainder(std::get<0>(an_st_of(an, world.point_at(t))) - s, 2.0 * PI); };
        const int n = (int)le.uv.size() - 1;

        for (int i = 0; i < n; i++) {
            double lo = world.domain_start() + (world.domain_end() - world.domain_start()) * i / n;
            double hi = world.domain_start() + (world.domain_end() - world.domain_start()) * (i + 1) / n;

            // A vertex on the angle, off it by rounding, is no crossing.
            if (!(off(lo) * off(hi) < 0.0) || std::abs(off(lo) - off(hi)) > PI || std::min(std::abs(off(lo)), std::abs(off(hi))) <= 1e-12)
                continue;

            for (int it = 0; it < 80 && std::nextafter(lo, hi) < hi; it++)
                (off(0.5 * (lo + hi)) * off(lo) > 0.0 ? lo : hi) = 0.5 * (lo + hi);

            if (!split_edge(le.edge_idx, 0.5 * (lo + hi)))
                return;

            const std::vector<int> two = pieces(le.edge_idx, le.reversed);
            LoopEdge a = le;
            LoopEdge b = le;
            a.edge_idx = two[0];
            b.edge_idx = two[1];
            lp.edges[k] = a;
            lp.edges.insert(lp.edges.begin() + k + 1, b);

            return;
        }
    }
}

/// The edge, or its pieces in the traversal order of the use once it has been split.
std::vector<int> BRepBuilder::pieces(int edge, bool reversed) const {

    const auto it = splits.find(edge);

    if (it == splits.end())
        return {edge};

    std::vector<int> all = pieces(reversed ? std::get<1>(it->second) : std::get<0>(it->second), reversed);
    const std::vector<int> rest = pieces(reversed ? std::get<0>(it->second) : std::get<1>(it->second), reversed);
    all.insert(all.end(), rest.begin(), rest.end());

    return all;
}

/// Every other use of a split edge replaced by its pieces, its pcurves cut at the same normalized parameter.
void BRepBuilder::apply_splits() {

    for (BRepWire& w : brep.m_wires) {
        std::vector<BRepRef> uses;

        for (const BRepRef& use : w.edges)
            for (const int piece : pieces(use.index, use.orientation == BRepOrientation::Reversed))
                uses.push_back({piece, use.orientation});

        w.edges = std::move(uses);
    }

    for (const auto& [edge, pieces] : splits)
        for (const BRepCurveOnSurface& pc : std::vector<BRepCurveOnSurface>(brep.m_edges[edge].pcurves)) {
            int images[2][2] = {{-1, -1}, {-1, -1}};

            for (int side = 0; side < 2; side++) {
                const int c = side == 0 ? pc.curve_2d_index : pc.curve_2d_index_2;

                if (c < 0)
                    continue;

                const NurbsCurve whole = brep.m_curves_2d[c].nurbs();
                const double t = whole.domain_start() + (whole.domain_end() - whole.domain_start()) * std::get<2>(pieces);
                NurbsCurve head = whole;
                NurbsCurve tail = whole;

                if (head.trim(whole.domain_start(), t) && tail.trim(t, whole.domain_end())) {
                    images[0][side] = brep.add_curve_2d(head);
                    images[1][side] = brep.add_curve_2d(tail);
                }
            }

            for (int piece = 0; piece < 2; piece++)
                if (images[piece][0] >= 0)
                    brep.add_pcurve(piece == 0 ? std::get<0>(pieces) : std::get<1>(pieces), pc.surface_index, images[piece][0], images[piece][1]);
        }
}

/// Vertex at p: that of a VERTEX_LOOP bound within the file's uncertainty of it, else a new one.
int BRepBuilder::bound_vertex(const std::vector<int>& bound_refs, const Point& p) {

    for (int bid : bound_refs) {
        const int vref = vertex_loop_ref(r, bid);
        const auto vpt = vref > 0 ? r.get_vertex_point(vref) : std::nullopt;

        if (vpt && vpt->distance(p) <= std::max(tolerance, r.uncertainty())) {
            const int vertex = get_vertex(vref);
            reach[vertex] = std::max(reach[vertex], brep.m_vertices[vertex].point.distance(p));
            return vertex;
        }
    }

    return brep.add_vertex(p);
}

/// The split edges that no wire holds any more taken out, the others renumbered.
void BRepBuilder::drop_split_edges(StepIds& ids) {

    std::vector<int> index(brep.m_edges.size(), 0);

    for (const auto& [edge, pieces] : splits)
        index[edge] = -1;

    for (const BRepWire& w : brep.m_wires)
        for (const BRepRef& e : w.edges)
            index[e.index] = 0;

    int count = 0;

    for (size_t e = 0; e < index.size(); e++)
        if (index[e] == 0) {
            index[e] = count;
            std::swap(brep.m_edges[count], brep.m_edges[e]);
            std::swap(ids.edges[count++], ids.edges[e]);
        }

    brep.m_edges.resize(count);
    ids.edges.resize(count);

    for (BRepWire& w : brep.m_wires)
        for (BRepRef& e : w.edges)
            e.index = index[e.index];
}

/// Loops of a face on a turned surface that close around the axis with no seam (as some exporters write them; other loops stay holes) joined through a seam (generator or meridian) used both ways, as ShapeFix_Face::FixMissingSeam does:
/// two such loops at a vertex both have, else at the vertex whose angle lies nearest 0 (the other loop split there), the nearest 0 first; one such loop on a sphere to the pole it turns around, a degenerated edge there; unchanged otherwise.
void BRepBuilder::join_seamless(std::vector<Loop>& loops, const AnFace& an, const std::vector<int>& bound_refs) {

    const auto start = [&](const LoopEdge& le) { return le.reversed ? brep.m_edges[le.edge_idx].end_vertex : brep.m_edges[le.edge_idx].start_vertex; };
    const auto angle = [&](int v) { return std::remainder(std::get<0>(an_st_of(an, brep.m_vertices[v].point)), 2.0 * PI); };
    const auto rho_at = [&](int v) {
        const Vector d = brep.m_vertices[v].point - an.a.origin;
        return std::max(an.radius, std::hypot(d.dot(an.a.ax), d.dot(an.a.ay)));
    };
    const auto foot = [&](const LoopEdge& le) {
        const NurbsCurve& w = brep.m_curves_3d[brep.m_edges[le.edge_idx].curve_3d_index].nurbs();
        return le.reversed ? w.point_at_end() : w.point_at_start();
    };
    const auto loop_turn = [](const Loop& lp) {
        return (lp.edges.back().reversed ? lp.edges.back().uv.front() : lp.edges.back().uv.back())[0] -
            (lp.edges.front().reversed ? lp.edges.front().uv.back() : lp.edges.front().uv.front())[0];
    };
    std::vector<size_t> around;

    // A loop of loose edges turns by a whole turn up to its gaps, a closed one by none.

    for (size_t k = 0; k < loops.size(); k++)
        if (std::abs(std::abs(loop_turn(loops[k])) - 2.0 * PI) <= 1e-2 && !seamed(loops[k]))
            around.push_back(k);

    const bool cone_cap = around.size() == 1 && an.kind == 3 && std::abs(std::sin(an.r2)) > 1e-12;

    if (around.size() != 2 && !(around.size() == 1 && an.kind == 4) && !cone_cap)
        return;

    Loop a = loops[around[0]];
    Loop b = around.size() == 2 ? loops[around[1]] : Loop();
    // The material lies left of a loop on the surface: up from one that turns up in s.
    const bool up = loop_turn(a) > 0.0;

    if (!b.edges.empty() && up == (loop_turn(b) > 0.0)) {
        std::reverse(b.edges.begin(), b.edges.end());
        for (LoopEdge& le : b.edges)
            le.reversed = !le.reversed;
    }

    const auto at = [&](const Loop& lp, double s) {
        return std::any_of(lp.edges.begin(), lp.edges.end(), [&](const LoopEdge& le) { return std::abs(std::remainder(angle(start(le)) - s, 2.0 * PI)) * rho_at(start(le)) <= tolerance; });
    };
    double best = INFINITY;
    bool shared = false;
    bool in_b = false;

    // A vertex both loops have comes first, then the nearest to 0.
    for (const Loop* lp : {&a, &b})
        for (const LoopEdge& le : lp->edges) {
            const double s = angle(start(le));
            const bool both = at(lp == &a ? b : a, s);

            if (both > shared || (both == shared && std::abs(s) < std::abs(best))) {
                best = s;
                shared = both;
                in_b = lp == &b;
            }
        }

    if (!shared && !b.edges.empty())
        split_at_angle(in_b ? a : b, an, best);

    const auto on_seam = [&](const LoopEdge& le) { return std::abs(std::remainder(angle(start(le)) - best, 2.0 * PI)) * rho_at(start(le)) <= tolerance; };
    size_t i = std::find_if(a.edges.begin(), a.edges.end(), on_seam) - a.edges.begin();
    const Point pole = an_eval(an, best, cone_cap ? -an.radius / std::sin(an.r2) : (up ? PI_2 : -PI_2));
    size_t j = std::find_if(b.edges.begin(), b.edges.end(), on_seam) - b.edges.begin();

    if (i == a.edges.size() || (!b.edges.empty() && j == b.edges.size()))
        return;

    // Of several vertices on the seam line the two nearest: the seam never runs over an edge that lies on it.
    for (size_t ia = 0; ia < a.edges.size(); ia++)
        for (size_t jb = 0; jb < b.edges.size(); jb++)
            if (on_seam(a.edges[ia]) && on_seam(b.edges[jb]) && foot(a.edges[ia]).distance(foot(b.edges[jb])) < foot(a.edges[i]).distance(foot(b.edges[j]))) {
                i = ia;
                j = jb;
            }

    // The other loops are split where they cross the seam, as ShapeFix_ComposeShell cuts every wire at it; a hole met there twice
    // between the joined loops is cut in two halves the seam runs to and on from, its stretch inside the hole dropped.
    const Point pa = foot(a.edges[i]);
    const auto height = [&](const Point& p) {
        const double t = std::get<1>(an_st_of(an, p)), t0 = std::get<1>(an_st_of(an, pa));
        return an.kind == 5 ? std::fmod((up ? t - t0 : t0 - t) + 4.0 * PI, 2.0 * PI) : t;
    };
    const Point pb = b.edges.empty() ? pole : foot(b.edges[j]);
    const int pole_vertex = b.edges.empty() ? bound_vertex(bound_refs, pole) : -1;
    std::vector<LoopEdge> halves[2];
    std::vector<Point> cuts = {pa, pb};
    std::vector<int> ends = {start(a.edges[i]), b.edges.empty() ? pole_vertex : start(b.edges[j])};

    for (size_t k = 0; k < loops.size(); k++) {
        if (std::find(around.begin(), around.end(), k) != around.end())
            continue;

        Loop& lp = loops[k];

        for (size_t count = 0; count != lp.edges.size();) {
            count = lp.edges.size();
            split_at_angle(lp, an, best);
        }

        std::vector<size_t> at_seam;

        for (size_t e = 0; e < lp.edges.size(); e++)
            if (on_seam(lp.edges[e]))
                at_seam.push_back(e);

        if (b.edges.empty() || cuts.size() > 2 || at_seam.size() != 2)
            continue;

        const Point p0 = brep.m_vertices[start(lp.edges[at_seam[0]])].point;
        const Point p1 = brep.m_vertices[start(lp.edges[at_seam[1]])].point;

        if (!((height(p0) - height(pa)) * (height(p0) - height(pb)) < 0.0 && (height(p1) - height(pa)) * (height(p1) - height(pb)) < 0.0))
            continue;

        const bool flip = std::abs(height(p1) - height(pa)) < std::abs(height(p0) - height(pa));
        const size_t near = at_seam[flip], far = at_seam[!flip];
        std::rotate(lp.edges.begin(), lp.edges.begin() + near, lp.edges.end());
        const size_t split = (far + lp.edges.size() - near) % lp.edges.size();
        halves[0].assign(lp.edges.begin(), lp.edges.begin() + split);
        halves[1].assign(lp.edges.begin() + split, lp.edges.end());
        cuts.insert(cuts.begin() + 1, {flip ? p1 : p0, flip ? p0 : p1});
        ends.insert(ends.begin() + 1, {start(lp.edges[0]), start(lp.edges[split])});
        lp.edges.clear();
    }

    std::vector<LoopEdge> seams;

    for (size_t k = 0; k < cuts.size(); k += 2) {
        LoopEdge seam;
        seam.edge_idx = brep.add_edge(brep.add_curve_3d(seam_curve(an, best, cuts[k], cuts[k + 1], up)), ends[k], ends[k + 1]);
        seams.push_back(seam);
    }

    std::vector<LoopEdge> uses(a.edges.begin() + i, a.edges.end());
    uses.insert(uses.end(), a.edges.begin(), a.edges.begin() + i);

    for (size_t k = 0; k < seams.size(); k++) {
        uses.push_back(seams[k]);

        if (k == 0)
            uses.insert(uses.end(), halves[0].begin(), halves[0].end());
    }

    uses.insert(uses.end(), b.edges.begin() + j, b.edges.end());
    uses.insert(uses.end(), b.edges.begin(), b.edges.begin() + j);

    for (size_t k = seams.size(); k-- > 0;) {
        seams[k].reversed = true;

        // A cap starts down the seam from the pole, so its two uses lie a turn apart and the degenerated edge closes them.
        if (b.edges.empty())
            uses.insert(uses.begin(), seams[k]);
        else
            uses.push_back(seams[k]);

        if (k == 1)
            uses.insert(uses.end(), halves[1].begin(), halves[1].end());
    }

    Loop joined;
    joined.is_outer = joined.projected = true;

    for (LoopEdge le : uses) {
        le.uv = use_st(an, joined, le.edge_idx, le.reversed);
        joined.edges.push_back(le);
    }

    if (!b.edges.empty())
        loops[around[1]].edges.clear();

    loops[around[0]] = joined;

    for (Loop& lp : loops)
        lp.is_outer = &lp == &loops[around[0]];

    loops.erase(std::remove_if(loops.begin(), loops.end(), [](const Loop& lp) { return lp.edges.empty(); }), loops.end());
}

/// ShapeFix_Face::FixAddNaturalBound: loops on a sphere or torus that all run clockwise, none along a seam or through a pole, are holes of the whole surface. Its outer loop is the
/// natural bound, the seam from pole to pole and back, on a torus the two seams, at angle 0 where no hole is, else in the middle of the widest gap between them.
void BRepBuilder::add_natural_bound(std::vector<Loop>& loops, const AnFace& an, const std::vector<int>& bound_refs) {

    const double turn = 2.0 * PI;

    if (an.kind < 4 || loops.empty())
        return;

    for (const Loop& lp : loops) {
        const LoopEdge &first = lp.edges.front(), &last = lp.edges.back();
        const Vector open = (last.reversed ? last.uv.front() : last.uv.back()) - (first.reversed ? first.uv.back() : first.uv.front());
        const auto [s0, s1, t0, t1] = loop_bounds(lp);

        if (std::max(std::abs(open[0]), std::abs(open[1])) > PI || !(loop_area(lp) < 0.0) || seamed(lp) || (an.kind == 4 && std::max(-t0, t1) > PI_2 - 1e-9))
            return;
    }

    // The angle of the seam across direction d; NAN where the holes cover the whole turn.
    const auto free_angle = [&](int d) {
        std::vector<std::pair<double, double>> spans;

        for (const Loop& lp : loops) {
            const auto [s0, s1, t0, t1] = loop_bounds(lp);
            const double lo = d == 0 ? s0 : t0, from = lo - turn * std::floor(lo / turn);
            spans.push_back({from, from + (d == 0 ? s1 : t1) - lo});
        }

        std::sort(spans.begin(), spans.end());
        const size_t n = spans.size();
        double end = -INFINITY, width = 0.0, best = NAN;

        // Gaps of the second turn: the spans that reach over the first are known there.
        for (size_t k = 0; k <= 2 * n; k++) {
            const double next = spans[k % n].first + turn * (k / n), zero = turn * std::ceil(end / turn);

            if (k > n && end + 1e-6 < zero && zero < next - 1e-6)
                return 0.0;

            if (k > n && next - end > width) {
                width = next - end;
                best = end + 0.5 * width;
            }

            end = std::max(end, spans[k % n].second + turn * (k / n));
        }

        return best;
    };
    const double s = free_angle(0), t = an.kind == 5 ? free_angle(1) : 0.0;

    if (std::isnan(s) || std::isnan(t))
        throw std::runtime_error("the holes of a whole sphere or torus leave no angle free for its seam");

    Loop whole;
    whole.is_outer = whole.projected = true;
    const auto run = [&](int edge, bool reversed, double shift) {
        LoopEdge le;
        le.edge_idx = edge;
        le.reversed = reversed;
        le.uv = use_st(an, whole, edge, reversed);
        shift_loop_edge(le, shift, 0.0);
        whole.edges.push_back(le);
    };

    if (an.kind == 4) {
        const Point south = an_eval(an, s, -PI_2), north = an_eval(an, s, PI_2);
        const int lower = bound_vertex(bound_refs, south), upper = bound_vertex(bound_refs, north);
        const int seam = brep.add_edge(brep.add_curve_3d(seam_curve(an, s, south, north)), lower, upper);
        run(seam, true, 0.0);
        run(seam, false, turn);
    } else {
        const Point corner = an_eval(an, s, t);
        const int vertex = bound_vertex(bound_refs, corner);
        Axis2 ring = an.a;
        ring.origin = ring.origin + ring.az * (an.r2 * std::sin(t));
        const int around = brep.add_edge(brep.add_curve_3d(circle_nurbs(ring, an.radius + an.r2 * std::cos(t), corner, corner)), vertex, vertex);
        const int tube = brep.add_edge(brep.add_curve_3d(seam_curve(an, s, corner, corner)), vertex, vertex);

        for (const bool reversed : {false, true}) {
            run(around, reversed, 0.0);
            run(tube, reversed, 0.0);
        }
    }

    const auto from = loop_bounds(whole);

    for (Loop& lp : loops) {
        const auto at = loop_bounds(lp);
        lp.is_outer = false;

        for (LoopEdge& le : lp.edges)
            shift_loop_edge(le, -turn * std::floor((std::get<0>(at) - std::get<0>(from)) / turn),
                an.kind == 5 ? -turn * std::floor((std::get<2>(at) - std::get<2>(from)) / turn) : 0.0);
    }

    loops.insert(loops.begin(), whole);
}

/// ShapeFix_Wire::FixShifted: whether a use leaves a vertex that lies within the precision or its tolerance of a pole or apex (ShapeAnalysis_Surface::DegeneratedValues).
bool BRepBuilder::leaves_pole(const AnFace& an, const LoopEdge& le, double precision) const {
    const BRepEdge& e = brep.m_edges[le.edge_idx];
    const int vertex = le.reversed ? e.end_vertex : e.start_vertex;
    return an_pole_near(an, brep.m_vertices[vertex].point, std::max(precision, vertex_tolerance(vertex)));
}

/// The forward one of two seam aliases: for +v the boundary of larger u, for +u that of smaller v.
int BRepBuilder::forward_seam(const std::vector<NurbsCurve>& curves) {
    const Point a = curves[0].point_at_start(), b = curves[0].point_at_end();
    const Point m0 = curves[0].point_at(curves[0].domain_middle()), m1 = curves[1].point_at(curves[1].domain_middle());
    const int varying = std::abs(b[1] - a[1]) > std::abs(b[0] - a[0]) ? 1 : 0;
    const bool maximum = (varying == 1) == (b[varying] > a[varying]);
    return (m0[1 - varying] > m1[1 - varying]) == maximum ? 0 : 1;
}

/// ShapeFix_EdgeProjAux: the parameter at which a pcurve lifted to its surface is nearest to p.
double BRepBuilder::nearest_parameter(const NurbsCurve& pc, const SupportView& support, const Point& p) {
    const auto [first, last] = pc.domain();
    const auto gap = [&](double t) { const Point q = pc.point_at(t); return Point(support.point(q[0], q[1])).distance(p); };
    const int span_count = int(support.get_span_vector(0).size() + support.get_span_vector(1).size());
    const int count = std::max(32 * std::max<int>(1, pc.cv_count()), 16 * span_count);
    int best = 0;
    double least = INFINITY;
    for (int i = 0; i <= count; ++i)
        if (const double d = gap(std::lerp(first, last, double(i) / count)); d < least) {
            least = d;
            best = i;
        }
    const double golden = 0.5 * (std::sqrt(5.0) - 1.0);
    double a = std::lerp(first, last, std::max(0, best - 1) / double(count)), b = std::lerp(first, last, std::min(count, best + 1) / double(count));
    for (int i = 0; i < 48; ++i) {
        const double step = golden * (b - a);
        (gap(b - step) < gap(a + step) ? b : a) = gap(b - step) < gap(a + step) ? a + step : b - step;
    }
    const double t = 0.5 * (a + b);
    return gap(t) < least ? t : std::lerp(first, last, double(best) / count);
}

/// Local (u, v) preimage on a swept Surface starting from guess (staying on the guess's spindle branch; keeping u at guess[0] on a revolution axis).
Point BRepBuilder::local_swept_uv(const Surface& s, const Point& p, const Point& guess, bool axial_p) {
    double u = guess[0], v = guess[1];
    for (int it = 0; it < 10; ++it) {
        const std::vector<Vector> d = s.evaluate(u, v, 1);
        const Vector err(p[0] - d[0][0], p[1] - d[0][1], p[2] - d[0][2]);
        const double rem = err.magnitude();
        if (rem <= 1e-14)
            break;
        const Vector su = axial_p ? Vector(0, 0, 0) : d[2], sv = d[1];
        const double guu = su.dot(su), guv = su.dot(sv), gvv = sv.dot(sv);
        const double ru = su.dot(err), rv = sv.dot(err), det = guu * gvv - guv * guv;
        double du = 0.0, dv = 0.0;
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
        if (const double step = std::hypot(du, dv); step > 0.5) {
            du *= 0.5 / step;
            dv *= 0.5 / step;
        }
        double alpha = 1.0;
        while (alpha > 1.0 / 32.0 && s.point_at(u + alpha * du, v + alpha * dv).distance(p) >= rem)
            alpha *= 0.5;
        if (s.point_at(u + alpha * du, v + alpha * dv).distance(p) >= rem)
            break;
        u += alpha * du;
        v += alpha * dv;
        if (std::hypot(alpha * du, alpha * dv) <= 1e-14)
            break;
    }
    if (s.point_at(u, v).distance(p) > 1e-2 * (1.0 + p.distance(Point(0, 0, 0)))) {
        auto uv = s.closest_parameters(p);
        uv = s.adjusted(axial_p ? guess[0] : uv.first, uv.second, {guess[0], guess[0], guess[1], guess[1]});
        return Point(uv.first, uv.second, 0.0);
    }
    return Point(u, v, 0.0);
}

/// Cut an untrimmed file pcurve to the parameter span nearest the world edge's start and end when every loop edge carries one; of a pcurve that closes in space
/// to the span across its closing point where that keeps closer to the edge.
NurbsCurve BRepBuilder::trim_loose_pcurve(const NurbsCurve& pc, const NurbsCurve& world, const SupportView& support, bool whole_loop, int edge) const {
    const BRepEdge& be = brep.m_edges[edge];
    if (!whole_loop || be.start_vertex == be.end_vertex || !support.is_valid() || !pc.is_valid())
        return pc;
    const auto lift = [&](double u, double v) { return Point(support.point(u, v)); };
    const auto [a, b] = pc.domain();
    const Point first = pc.point_at(a), last = pc.point_at(b);
    const double t0 = nearest_parameter(pc, support, world.point_at_start()), t1 = nearest_parameter(pc, support, world.point_at_end());
    const double lo = std::min(t0, t1), hi = std::max(t0, t1);
    NurbsCurve cut = pc;
    if (!(hi - lo > 1e-9 && cut.trim(lo, hi) && (t0 < t1 || cut.reverse())))
        cut = pc;
    if (lift(first[0], first[1]).distance(lift(last[0], last[1])) > tolerance)
        return cut;
    NurbsCurve across = pc, head = pc;
    const bool after = b - hi > 1e-9 && across.trim(hi, b), before = lo - a > 1e-9 && head.trim(a, lo);
    for (int i = 0; after && before && i < head.cv_count(); ++i) {
        const auto [x, y, z, w] = head.get_cv_4d(i);
        head.set_cv_4d(i, x + (last[0] - first[0]) * w, y + (last[1] - first[1]) * w, z, w);
    }
    across = after && before ? joined(across, head) : after ? across : before ? head : NurbsCurve();
    if (across.is_valid() && (t1 < t0 || across.reverse()) && control_deviation(world, across, lift) < control_deviation(world, cut, lift))
        return across;
    return cut;
}

/// A clamped B-spline surface closed in a direction where a pcurve of the face runs on past where it closes, or a bound touches both ends while leaving an open strip:
/// OCCT reads it periodic (StepToTopoDS_TranslateFace, ShapeCustom_Surface::ConvertToPeriodic), so its seam moves to the middle of the widest strip the face's pcurves leave, where it crosses none.
NurbsSurface BRepBuilder::seam_off_pcurves(const std::vector<int>& bound_refs, int surface_ref, bool same_sense, const NurbsSurface& srf) {
    NurbsSurface out = srf;
    const auto [tau_u, tau_v] = surface_periods(srf);
    for (int d = 0; d < 2; d++) {
        const double tau = d == 0 ? tau_u : tau_v;
        const double s0 = srf.domain(d).first;
        if (!(tau > 0.0) || !srf.is_clamped(d, 2)) continue;
        std::vector<std::pair<double, double>> spans;
        bool past = false;
        for (int bid : bound_refs)
            if (const std::optional<Bound> b = bound_loop(r, bid)) {
                bool at_lo = false, at_hi = false;
                for (const std::pair<int, bool>& use : bound_uses(r, *b, same_sense))
                    for (const NurbsCurve& pc : r.original_pcurves(edge_geom_id(r, use.first), surface_ref, brep.m_curves_3d[brep.m_edges[get_edge(use.first)].curve_3d_index].nurbs())) {
                        double lo = 1e300;
                        double hi = -1e300;
                        for (const Point& p : sample_nurbs(pc, 48))
                            lo = std::min(lo, p[d]), hi = std::max(hi, p[d]);
                        const double shift = tau * std::floor((0.5 * (lo + hi) - s0) / tau);
                        lo -= shift;
                        hi -= shift;
                        past = past || lo < s0 - 1e-9 * tau || hi > s0 + tau + 1e-9 * tau;
                        at_lo = at_lo || lo <= s0 + 1e-5 * tau;
                        at_hi = at_hi || hi >= s0 + tau - 1e-5 * tau;
                        for (const double k : {-tau, 0.0, tau})
                            spans.push_back({lo + k, hi + k});
                    }
                past = past || (at_lo && at_hi);
            }
        if (!past) continue;
        std::sort(spans.begin(), spans.end());
        double reach = spans[0].second;
        double widest = 0.0;
        double mid = 0.0;
        for (const auto& [lo, hi] : spans) {
            if (lo - reach > widest) widest = lo - reach, mid = 0.5 * (lo + reach);
            reach = std::max(reach, hi);
        }
        if (widest > 1e-5 * tau)
            if (const NurbsSurface moved = seam_moved(out, d, mid - tau * std::floor((mid - s0) / tau), tau); moved.is_valid())
                out = moved;
    }
    return out;
}

/// Tolerance a vertex has reached: the largest distance of its edges' ends from it, over all faces for the curves and over those read so far for their pcurves.
double BRepBuilder::vertex_tolerance(int vertex) const {
    double value = tolerance;
    for (const std::map<int, double>* from : {&held_tolerance, &reach, &vertex_reach})
        if (const auto it = from->find(vertex); it != from->end())
            value = std::max(value, it->second);
    return value;
}

/// ShapeFix_Edge::FixVertexTolerance: the vertices of an edge take the distances of its pcurve's ends on a face; the reader leaves the edge's own tolerance to the end (FixEdgeSameParameterMode is off).
void BRepBuilder::hold(const PendingEdge& use, const SupportView& support) {
    const BRepEdge& e = brep.m_edges[use.edge];
    const Point ends[2] = {use.c2d.point_at_start(), use.c2d.point_at_end()};
    for (int k = 0; k < 2; ++k) {
        const int vertex = (k == 0) == use.reversed ? e.end_vertex : e.start_vertex;
        held_tolerance[vertex] = std::max(held_tolerance[vertex], Point(support.point(ends[k][0], ends[k][1])).distance(brep.m_vertices[vertex].point));
    }
}

/// ShapeAnalysis_Surface::ComputeSingularities: whether a side of the surface shrinks to a point within reach of p, its ends and middle within reach of each other.
bool BRepBuilder::at_pole(const NurbsSurface& s, const Point& p, double reach) {
    for (int d = 0; d < 2; ++d)
        for (const double side : {s.domain(d).first, s.domain(d).second}) {
            const auto [lo, hi] = s.domain(1 - d);
            const auto at = [&](double t) { return d == 0 ? Point(s.point(side, t)) : Point(s.point(t, side)); };
            const Point first = at(lo), middle = at(0.5 * (lo + hi)), last = at(hi);
            if (std::max({first.distance(last), middle.distance(first), middle.distance(last)}) <= reach && middle.distance(p) <= reach)
                return true;
        }
    return false;
}

/// ShapeFix_Face's precision on a face: the file's uncertainty, at most half of its smallest edge (ShapeFix::LeastEdgeSize).
double BRepBuilder::face_precision(const std::vector<Loop>& loops) const {
    double size = INFINITY;
    for (const Loop& loop : loops)
        for (const LoopEdge& use : loop.edges) {
            const NurbsCurve& c = brep.m_curves_3d[brep.m_edges[use.edge_idx].curve_3d_index].nurbs();
            const Point p[3] = {c.point_at_start(), c.point_at(c.domain_middle()), c.point_at_end()};
            double square = 0.0;
            for (int d = 0; d < 3; ++d) {
                const auto [lo, hi] = std::minmax({p[0][d], p[1][d], p[2][d]});
                square += (hi - lo) * (hi - lo);
            }
            size = std::min(size, std::sqrt(square));
        }
    const double least = 0.5 * 1.00001 * size, uncertainty = r.uncertainty();
    return uncertainty > least && least > 1e-7 ? least : uncertainty;
}

/// Join two seamless loops turning around the periodic u direction of a swept surface with a generator or meridian seam.
void BRepBuilder::join_seamless_swept(std::vector<Loop>& loops, const Surface& s) {

    if (!(s.period(0) > 0.0))
        return;

    for (const Loop& lp : loops)
        if (std::any_of(lp.edges.begin(), lp.edges.end(), [](const LoopEdge& e) { return e.source_pcurve; }))
            return;

    const auto start = [&](const LoopEdge& le) { return le.reversed ? brep.m_edges[le.edge_idx].end_vertex : brep.m_edges[le.edge_idx].start_vertex; };
    const auto angle = [&](int v) { return std::remainder(s.closest_parameters(brep.m_vertices[v].point).first, 2.0 * PI); };
    const auto foot = [&](const LoopEdge& le) {
        const NurbsCurve& w = brep.m_curves_3d[brep.m_edges[le.edge_idx].curve_3d_index].nurbs();
        return le.reversed ? w.point_at_end() : w.point_at_start();
    };
    std::vector<size_t> around;

    for (size_t k = 0; k < loops.size(); ++k) {
        const Loop& lp = loops[k];
        if (lp.edges.empty() || lp.edges.front().uv.empty() || lp.edges.back().uv.empty())
            continue;
        const double t = (lp.edges.back().reversed ? lp.edges.back().uv.front() : lp.edges.back().uv.back())[0] -
            (lp.edges.front().reversed ? lp.edges.front().uv.back() : lp.edges.front().uv.front())[0];
        const bool seamed = std::any_of(lp.edges.begin(), lp.edges.end(), [&](const LoopEdge& le) {
            return std::count_if(lp.edges.begin(), lp.edges.end(), [&](const LoopEdge& other) { return other.edge_idx == le.edge_idx; }) > 1;
        });

        if (std::abs(std::abs(t) - 2.0 * PI) <= 1e-2 && !seamed)
            around.push_back(k);
    }

    if (around.size() != 2)
        return;

    Loop a = loops[around[0]], b = loops[around[1]];
    const auto loop_turn = [](const Loop& lp) {
        return (lp.edges.back().reversed ? lp.edges.back().uv.front() : lp.edges.back().uv.back())[0] -
            (lp.edges.front().reversed ? lp.edges.front().uv.back() : lp.edges.front().uv.front())[0];
    };

    if (loop_turn(a) * loop_turn(b) > 0.0) {
        std::reverse(b.edges.begin(), b.edges.end());
        for (LoopEdge& le : b.edges)
            le.reversed = !le.reversed;
    }

    const double scale = std::max(1.0, s.profile().radius());
    const auto on_angle = [&](int v, double target) { return std::abs(std::remainder(angle(v) - target, 2.0 * PI)) * scale <= std::max(tolerance, r.uncertainty()); };
    const auto has_angle = [&](const Loop& lp, double target) {
        return std::any_of(lp.edges.begin(), lp.edges.end(), [&](const LoopEdge& le) { return on_angle(start(le), target); });
    };
    double best = INFINITY;
    bool shared = false, in_b = false;

    for (const Loop* lp : {&a, &b})
        for (const LoopEdge& le : lp->edges) {
            const double ang = angle(start(le));
            const bool both = has_angle(lp == &a ? b : a, ang);
            if (both > shared || (both == shared && std::abs(ang) < std::abs(best))) {
                best = ang;
                shared = both;
                in_b = lp == &b;
            }
        }

    const auto split_loop = [&](Loop& lp) {
        for (size_t k = 0; k < lp.edges.size(); ++k) {
            const LoopEdge le = lp.edges[k];
            const NurbsCurve world = brep.m_curves_3d[brep.m_edges[le.edge_idx].curve_3d_index].nurbs();
            const auto off = [&](double t) { return std::remainder(s.closest_parameters(world.point_at(t)).first - best, 2.0 * PI); };
            const int n = std::max(1, (int)le.uv.size() - 1);

            for (int m = 0; m < n; ++m) {
                double lo = world.domain_start() + (world.domain_end() - world.domain_start()) * m / n;
                double hi = world.domain_start() + (world.domain_end() - world.domain_start()) * (m + 1) / n;

                if (!(off(lo) * off(hi) < 0.0) || std::abs(off(lo) - off(hi)) > PI || std::min(std::abs(off(lo)), std::abs(off(hi))) <= 1e-12)
                    continue;

                for (int it = 0; it < 80 && std::nextafter(lo, hi) < hi; ++it)
                    (off(0.5 * (lo + hi)) * off(lo) > 0.0 ? lo : hi) = 0.5 * (lo + hi);

                if (!split_edge(le.edge_idx, 0.5 * (lo + hi)))
                    return;

                const std::vector<int> two = pieces(le.edge_idx, le.reversed);
                LoopEdge ea = le, eb = le;
                ea.edge_idx = two[0];
                eb.edge_idx = two[1];
                lp.edges[k] = ea;
                lp.edges.insert(lp.edges.begin() + k + 1, eb);
                return;
            }
        }
    };

    if (!shared)
        split_loop(in_b ? a : b);

    const auto on_seam = [&](const LoopEdge& le) { return on_angle(start(le), best); };
    size_t i = std::find_if(a.edges.begin(), a.edges.end(), on_seam) - a.edges.begin();
    size_t j = std::find_if(b.edges.begin(), b.edges.end(), on_seam) - b.edges.begin();

    if (i == a.edges.size() || j == b.edges.size())
        return;

    for (size_t ia = 0; ia < a.edges.size(); ++ia)
        for (size_t jb = 0; jb < b.edges.size(); ++jb)
            if (on_seam(a.edges[ia]) && on_seam(b.edges[jb]) && foot(a.edges[ia]).distance(foot(b.edges[jb])) < foot(a.edges[i]).distance(foot(b.edges[j]))) {
                i = ia;
                j = jb;
            }

    const double va = s.closest_parameters(foot(a.edges[i])).second, turn_v = s.period(1) * (loop_turn(a) > 0.0 ? 1.0 : -1.0);
    double vb = s.closest_parameters(foot(b.edges[j])).second;
    NurbsCurve sc;

    // The material lies left of a loop on the surface: up from one that turns up in u.
    if (vb != va && turn_v != 0.0)
        vb -= turn_v * std::floor((vb - va) / turn_v);

    if (s.kind() == Surface::Kind::Extrusion || va == vb) {
        sc = NurbsCurve::create(false, 1, {s.point_at(best, va), s.point_at(best, vb)});
    } else {
        Curve mc = s.profile();
        mc.set_domain(std::min(va, vb), std::max(va, vb));
        mc.transform(Xform::translation(s.origin()[0], s.origin()[1], s.origin()[2]) * Xform::rotation(s.z(), best, false) * Xform::translation(-s.origin()[0], -s.origin()[1], -s.origin()[2]));
        sc = mc.nurbs();
        if (vb < va)
            sc.reverse();
    }

    if (!sc.is_valid())
        return;

    LoopEdge seam;
    seam.edge_idx = brep.add_edge(brep.add_curve_3d(sc), start(a.edges[i]), start(b.edges[j]));

    std::vector<LoopEdge> uses(a.edges.begin() + i, a.edges.end());
    uses.insert(uses.end(), a.edges.begin(), a.edges.begin() + i);
    uses.push_back(seam);
    uses.insert(uses.end(), b.edges.begin() + j, b.edges.end());
    uses.insert(uses.end(), b.edges.begin(), b.edges.begin() + j);
    seam.reversed = true;
    uses.push_back(seam);

    Loop joined;
    joined.is_outer = joined.projected = true;
    const double tu = s.period(0), tv = s.period(1);
    Point prev(0, 0, 0);
    bool have_prev = false;

    for (LoopEdge le : uses) {
        std::vector<Point> pts = sample_nurbs(brep.m_curves_3d[brep.m_edges[le.edge_idx].curve_3d_index].nurbs(), 48);
        if (le.reversed)
            std::reverse(pts.begin(), pts.end());
        le.uv.clear();

        for (size_t k = 0; k < pts.size(); ++k) {
            auto [u, v] = s.closest_parameters(pts[k]);
            const double ru = k > 0 ? le.uv.back()[0] : (have_prev ? prev[0] : u);
            const double rv = k > 0 ? le.uv.back()[1] : (have_prev ? prev[1] : v);
            if (tu > 0.0) u -= tu * std::round((u - ru) / tu);
            if (tv > 0.0) v -= tv * std::round((v - rv) / tv);
            le.uv.emplace_back(u, v, 0.0);
        }

        prev = le.uv.back();
        have_prev = true;
        if (le.reversed)
            std::reverse(le.uv.begin(), le.uv.end());
        joined.edges.push_back(std::move(le));
    }

    loops[around[1]].edges.clear();
    loops[around[0]] = std::move(joined);
    for (Loop& lp : loops)
        lp.is_outer = &lp == &loops[around[0]];
    loops.erase(std::remove_if(loops.begin(), loops.end(), [](const Loop& lp) { return lp.edges.empty(); }), loops.end());
}

/// Geometry as the file has it, after the faces are built on NURBS: each edge on a line, circle or ellipse of the file runs over a range of that curve in its own parameter (the angle from the file's reference direction), any other line or circle is recognised; each face on a plane, cylinder, cone, sphere or torus of the file gets that surface and pcurves in its true parameters.
void BRepBuilder::to_analytic(const StepIds& ids) {

    std::map<std::pair<int, bool>, int> pool;
    std::vector<NurbsCurve> orig_3d(brep.m_edges.size());

    for (size_t i = 0; i < brep.m_edges.size(); i++)
        if (brep.m_edges[i].curve_3d_index >= 0)
            orig_3d[i] = brep.m_curves_3d[brep.m_edges[i].curve_3d_index].nurbs();

    for (size_t i = 0; i < brep.m_edges.size(); i++) {
        BRepEdge& e = brep.m_edges[i];

        // A pcurve on a freeform surface runs over the parameter of the edge's B-spline: such an edge keeps it.
        if (e.curve_3d_index < 0 || !std::all_of(e.pcurves.begin(), e.pcurves.end(), [&](const BRepCurveOnSurface& use) { return forms.count(use.surface_index) > 0; }))
            continue;

        const NurbsCurve n = brep.m_curves_3d[e.curve_3d_index].nurbs();
        const int ec = std::abs(ids.edges[i]);
        const std::vector<int> refs = ec > 0 ? edge_refs(r, ec) : std::vector<int>();
        std::optional<Curve> c = refs.size() > 2 ? curve_of(r.basis_curve_of(refs[2])) : std::nullopt;

        // An edge the reader made (a seam) is a line or circle of its surface; a B-spline of the file stays one.
        if (!c) {
            const Curve found = ec == 0 ? Curve::recognized(n) : Curve(n);

            if (found.kind() != Curve::Kind::Nurbs)
                e.curve_3d_index = brep.add_curve_3d(found);

            continue;
        }

        // The side of the curve the edge runs along: its middle lies between its ends.
        const Point p0 = n.point_at_start(), p1 = n.point_at_end(), pm = n.point_at(0.5 * (n.domain_start() + n.domain_end()));
        const double turn = c->period();
        double t0 = 0.0, t1 = 0.0;
        bool ok = false, reversed = false;

        for (int side = 0; side < 2 && !ok; side++) {
            if (side == 1)
                c->reverse();

            reversed = side == 1;
            t0 = c->closest_parameter(p0);
            t1 = c->closest_parameter(p1);
            const double tm = c->closest_parameter(pm);

            if (turn > 0.0)
                t1 = p0.distance(p1) <= tolerance && n.is_closed() ? t0 + turn : Curve::wrapped(t1, t0, turn);

            const double at = Curve::wrapped(tm, t0, turn);
            ok = t0 < at && at < t1 && c->tangent_at(at).dot(n.tangent_at(0.5 * (n.domain_start() + n.domain_end()))) > 0.0;
        }

        double off = 0.0;

        for (int k = 0; k <= 8 && ok; k++) {
            const Point q = n.point_at(n.domain_start() + (n.domain_end() - n.domain_start()) * k / 8.0);
            off = std::max(off, c->closest_point(q).distance(q));
        }

        if (!ok || off > std::max(tolerance, 1e-9 * (1.0 + c->radius())))
            continue;

        const auto found = pool.find({refs[2], reversed});
        e.curve_3d_index = found != pool.end() ? found->second : (pool[{refs[2], reversed}] = brep.add_curve_3d(*c));
        e.range = {t0, t1};
    }

    for (const auto& [si, form] : forms)
        brep.m_surfaces[si] = form;

    for (size_t i = 0; i < brep.m_edges.size(); i++) {
        BRepEdge& e = brep.m_edges[i];
        const std::optional<Curve> world = e.curve_3d_index >= 0 ? std::optional<Curve>(brep.edge_curve((int)i)) : std::nullopt;

        for (BRepCurveOnSurface& use : e.pcurves) {
            const auto form = forms.find(use.surface_index);

            if (form == forms.end())
                continue;

            const Surface& s = form->second;
            const bool plane = s.kind() == Surface::Kind::Plane;
            const bool swept = s.kind() == Surface::Kind::Revolution || s.kind() == Surface::Kind::Extrusion;

            // On a plane or swept surface the pcurve of a freeform edge is already in the surface's true parameters.
            if ((plane || swept) && world && world->kind() == Curve::Kind::Nurbs)
                continue;

            for (int* index : {&use.curve_2d_index, &use.curve_2d_index_2}) {
                if (*index < 0)
                    continue;

                // The pcurve the face was read with, in quarter turns from the window's start, as true parameters: exact at its ends, a guide between them.
                const NurbsCurve chart = brep.m_curves_2d[*index].nurbs();
                const auto truth = [&](const Point& q) {
                    if (plane || swept)
                        return q;

                    const double u = Curve::angle(s.domain(0).first + q[0] * PI_2, s.domain(0).first, s.domain(0).second);
                    const bool round = s.kind() == Surface::Kind::Sphere || s.kind() == Surface::Kind::Torus;

                    return Point(u, round ? Curve::angle(s.domain(1).first + q[1] * PI_2, s.domain(1).first, s.domain(1).second) : q[1], 0.0);
                };

                if (!world) {
                    const Point a = truth(chart.point_at_start()), b = truth(chart.point_at_end());

                    if (a.distance(b) > 0.0)
                        *index = brep.add_curve_2d(Curve2d::line(a[0], a[1], b[0], b[1]));

                    continue;
                }

                const std::pair<double, double> t = world->domain();
                if (swept) {
                    const Point a = chart.point_at_start(), b = chart.point_at_end();
                    double line_err = 0.0;
                    for (double f : {0.0, 0.071, 0.137, 0.29, 0.41, 0.5, 0.553, 0.683, 0.79, 0.93, 1.0}) {
                        const Point q = a + (b - a) * f;
                        line_err = std::max(line_err, s.point_at(q[0], q[1]).distance(world->point_at(t.first + (t.second - t.first) * f)));
                    }
                    if (a.distance(b) > 0.0 && line_err <= std::max(tolerance, 1e-8 * (1.0 + world->radius()))) {
                        *index = brep.add_curve_2d(Curve2d::line(a[0], a[1], b[0], b[1]));
                        e.tolerance = std::max(e.tolerance, line_err > 1e-9 ? line_err : e.tolerance);
                        continue;
                    }
                    const auto axial_p = [&](const Point& p) {
                        return s.kind() == Surface::Kind::Revolution && (p - s.origin()).cross(s.z()).magnitude() <= 1e-9 * (1.0 + (p - s.origin()).magnitude());
                    };
                    const NurbsCurve& n0 = orig_3d[i];
                    // The chart at a parameter of the original curve, carried by its share where the two run over different spans (a period apart).
                    const auto on_chart = [&](double x, double x0, double x1) { return chart.domain_start() + (x - x0) / (x1 - x0) * (chart.domain_end() - chart.domain_start()); };
                    const auto value = [&](double at) {
                        const Point p = world->point_at(at);
                        const Point guess = at <= t.first ? a : at >= t.second ? b
                            : chart.point_at(n0.is_valid() ? on_chart(n0.closest_parameter(p), n0.domain_start(), n0.domain_end()) : on_chart(at, t.first, t.second));
                        return local_swept_uv(s, p, guess, axial_p(p));
                    };
                    std::vector<Point> pts(33);
                    pts.front() = a;
                    pts.back() = b;
                    for (int k = 1; k < 32; ++k)
                        pts[k] = value(t.first + (t.second - t.first) * k / 32.0);
                    std::vector<nurbs_hermite::QuinticSpan> spans;
                    // Eight pieces, each halved as fit_pcurve's are, but on while the angle turns: beside a pole it does within a hair of the range.
                    const std::function<void(double, double, const Point&, const Point&, int, double)> fill = [&](double s0, double s1, const Point& p0, const Point& p1, int depth, double above) {
                        const auto jets = [&](double base, double dir, Vector& d1, Vector& d2) {
                            std::array<Point, 5> f;
                            for (int m = 0; m < 5; ++m)
                                f[m] = value(base + dir * 0.01 * m);
                            const double step = dir * 0.01;
                            d1 = ((f[1] - f[0]) * 48.0 - (f[2] - f[0]) * 36.0 + (f[3] - f[0]) * 16.0 - (f[4] - f[0]) * 3.0) * (1.0 / (12.0 * step));
                            d2 = ((f[1] - f[0]) * -104.0 + (f[2] - f[0]) * 114.0 - (f[3] - f[0]) * 56.0 + (f[4] - f[0]) * 11.0) * (1.0 / (12.0 * step * step));
                        };
                        nurbs_hermite::QuinticSpan sp{s0, s1, p0, p1, Vector(), Vector(), Vector(), Vector()};
                        jets(s0, s1 - s0, sp.start_derivative, sp.start_second);
                        jets(s1, s0 - s1, sp.end_derivative, sp.end_second);
                        double off = 0.0, gap = 0.0;
                        for (int k = 1; k < 8; ++k) {
                            const double at = s0 + (s1 - s0) * k / 8.0;
                            const Point p = quintic_at(sp, k / 8.0), q = value(at), on = s.point_at(q[0], q[1]);
                            off = std::max(off, s.point_at(p[0], p[1]).distance(on));
                            gap = std::max(gap, on.distance(world->point_at(at)));
                        }
                        if (off > std::max(tolerance / 64, gap / 4) && depth < 40 && (off < 0.5 * above || std::abs(p1[0] - p0[0]) > 0.01)) {
                            const double mid = 0.5 * (s0 + s1);
                            const Point pm = value(mid);
                            fill(s0, mid, p0, pm, depth + 1, off);
                            fill(mid, s1, pm, p1, depth + 1, off);
                        } else
                            spans.push_back(sp);
                    };
                    for (int k = 0; k < 8; ++k) {
                        const double s0 = t.first + (t.second - t.first) * k / 8.0, s1 = t.first + (t.second - t.first) * (k + 1) / 8.0;
                        fill(s0, s1, k == 0 ? a : value(s0), k == 7 ? b : value(s1), 0, INFINITY);
                    }
                    NurbsCurve qpc = nurbs_hermite::quintic(spans);
                    if (!qpc.is_valid())
                        qpc = NurbsCurve::create(false, 3, pts);
                    *index = brep.add_curve_2d(Curve2d(qpc));
                    const double qdev = control_deviation(*world, Curve2d(qpc), [&](double u, double v) { return s.point_at(u, v); }, spans.size() > 8 ? 4096 : 22);
                    e.tolerance = std::max(e.tolerance, qdev > 1e-9 ? qdev : e.tolerance);
                    continue;
                }
                double deviation = 0.0;
                const Curve2d pc = true_pcurve(s, *world, [&](double at) {
                    return truth(chart.point_at(chart.domain_start() + (at - t.first) / (t.second - t.first) * (chart.domain_end() - chart.domain_start())));
                }, deviation);
                *index = brep.add_curve_2d(pc);
                e.tolerance = std::max(e.tolerance, deviation > 1e-9 ? control_deviation(*world, pc, [&](double u, double v) { return s.point_at(u, v); }) : e.tolerance);
            }
        }
    }

    const auto pcurve_ref = [&](int edge_idx, int si, BRepOrientation o) -> int* {
        BRepCurveOnSurface* use = brep.find_pcurve(edge_idx, si);
        return use ? &use->slot_for(o) : nullptr;
    };

    std::vector<std::array<int, 3>> exact;
    for (const BRepFace& f : brep.m_faces) {
        if (!forms.count(f.surface_index))
            continue;
        const Surface& srf = brep.m_surfaces[f.surface_index];

        for (const BRepRef& wr : f.wires) {
            const std::vector<BRepRef>& edges = brep.m_wires[wr.index].edges;

            for (size_t i = 0; i < edges.size(); ++i) {
                const BRepRef& er1 = edges[i];
                const BRepRef& er2 = edges[(i + 1) % edges.size()];
                const bool r1 = er1.orientation == BRepOrientation::Reversed;
                const bool r2 = er2.orientation == BRepOrientation::Reversed;
                int* idx1 = pcurve_ref(er1.index, f.surface_index, er1.orientation);
                int* idx2 = pcurve_ref(er2.index, f.surface_index, er2.orientation);

                if (!idx1 || !idx2 || *idx1 < 0 || *idx2 < 0)
                    continue;

                // Exact pcurves keep their form and parameter (ShapeFix_Wire::FixIntersectingEdges, below) where neither is a fit, or where one is a conic,
                // whose NURBS form runs in another parameter than its own: bent, it would miss its edge by the parameter, not by the gap.
                const auto kind = [&](int c) { return brep.m_curves_2d[c].kind(); };
                const auto conic = [&](int c) { return kind(c) != Curve::Kind::Nurbs && kind(c) != Curve::Kind::Line; };
                if ((kind(*idx1) != Curve::Kind::Nurbs && kind(*idx2) != Curve::Kind::Nurbs) || conic(*idx1) || conic(*idx2)) {
                    if (edges.size() > 1)
                        exact.push_back({f.surface_index, wr.index, (int)i});
                    continue;
                }

                NurbsCurve c1 = brep.m_curves_2d[*idx1].nurbs();
                NurbsCurve c2 = brep.m_curves_2d[*idx2].nurbs();

                if (close_uv_gap_pair(srf, er1.index, r1, c1, r1, er2.index, r2, c2, !r2)) {
                    *idx1 = brep.add_curve_2d(Curve2d(c1));
                    *idx2 = brep.add_curve_2d(Curve2d(c2));
                }
            }
        }
    }

    // A tolerance from a fit the edge no longer has, once it has its analytic curve: what its pcurves miss it by now, between the samples too.
    for (size_t i = 0; i < brep.m_edges.size(); ++i)
        if (BRepEdge& e = brep.m_edges[i]; e.curve_3d_index >= 0 && brep.m_curves_3d[e.curve_3d_index].kind() != Curve::Kind::Nurbs && !e.degenerated && e.tolerance > 1.001 * brep_check::deviation(brep, (int)i) + 1e-7)
            e.tolerance = std::max(line_gaps[std::abs(ids.edges[i])], brep_check::deviation(brep, (int)i, 4096));

    bool current = false;
    for (const auto& [si, wire, i] : exact) {
        const std::vector<BRepRef>& edges = brep.m_wires[wire].edges;
        fix_intersecting_edges(si, edges[i], edges[(i + 1) % edges.size()], current);
    }
}

/// A cone its face's boundary misses out of all proportion (a semi-angle in another unit): every edge on a circle about the axis, at two stations along it,
/// one of them farther off the cone than half the way between the circles, as brep_check holds a tolerance against half the size of what carries it.
/// The face is read on the cone through the circles, which its neighbours share; on a cylinder where they are equal.
/// A circle may stand off the axis by a file's scatter, a hundredth of what the circles miss the cone by or of their span where less; one farther off is not about this axis.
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
            const std::optional<Curve> c = geometry < 0 ? std::nullopt : curve_of(r.basis_curve_of(geometry));

            if (!c || c->kind() != Curve::Kind::Circle)
                return;

            const Vector d = c->origin() - an.a.origin;
            const double z = d.dot(an.a.az);

            if (c->z().cross(an.a.az).magnitude() > 1e-9)
                return;

            side = std::max(side, (d - an.a.az * z).magnitude());

            if (std::none_of(rings.begin(), rings.end(), [&](const std::array<double, 2>& ring) { return std::abs(ring[0] - z) <= limit && std::abs(ring[1] - c->radius()) <= limit; }))
                rings.push_back({z, c->radius()});
        }
    }

    if (rings.size() != 2)
        return;

    const double along = rings[1][0] - rings[0][0], out = rings[1][1] - rings[0][1];
    double off = INFINITY;

    if (std::abs(an.r2) < PI_2) {
        off = 0.0;

        for (const std::array<double, 2>& ring : rings)
            off = std::max(off, std::abs(ring[1] - an.radius - ring[0] * std::tan(an.r2)) * std::cos(an.r2));
    }

    const double span = std::hypot(along, out);

    if (std::abs(along) <= limit || off <= 0.5 * span || side > std::max(limit, 1e-2 * std::min(off, span)))
        return;

    an.a.origin = an.a.origin + an.a.az * rings[0][0];
    an.radius = rings[0][1];
    an.r2 = std::atan(out / along);
    an.kind = std::abs(out) <= limit ? 2 : 3;
}

/// An edge on a B-spline curve without a pcurve in the file, on a plane, cylinder, sphere or torus: OCCT projects it as a straight pcurve when every sample
/// lies within the file's uncertainty of the surface normal at the uv taken linearly in the parameter (ShapeConstruct_ProjectCurveOnSurface::getLine),
/// and ShapeFix_Edge::FixSameParameter leaves the edge the distance of that pcurve from the curve at the same parameter.
void BRepBuilder::same_parameter(const std::vector<int>& bound_refs, int surface_ref, bool same_sense, const AnFace& an) {

    const Proj plane = r.get_projector(surface_ref);

    if (an.kind == 3 || (an.kind < 2 && plane.kind != 1))
        return;

    const double limit = r.uncertainty();
    const auto at = [&](const Point& uv) { return an.kind >= 2 ? an_eval(an, uv[0], uv[1]) : plane.a.origin + plane.a.ax * uv[0] + plane.a.ay * uv[1]; };
    const auto uv_of = [&](const Point& p) {
        if (an.kind < 2)
            return Point((p - plane.a.origin).dot(plane.a.ax), (p - plane.a.origin).dot(plane.a.ay), 0.0);
        const auto [u, v, ok] = an_st_of(an, p);
        return Point(u, v, 0.0);
    };

    for (int bid : bound_refs)
        if (const std::optional<Bound> b = bound_loop(r, bid))
            for (const std::pair<int, bool>& use : bound_uses(r, *b, same_sense)) {
                const int geometry = edge_geom_id(r, use.first);
                const int basis = r.basis_curve_of(geometry);
                const StepEntity* e = r.get(basis);
                const NurbsCurve c = e && curve_params(*e) && !r.surface_curve(geometry) ? r.get_nurbs_curve(basis) : NurbsCurve();
                BRepEdge& edge = brep.m_edges[get_edge(use.first)];

                if (!c.is_valid() || edge.start_vertex == edge.end_vertex)
                    continue;

                const double t0 = std::min(c.closest_parameter(brep.m_vertices[edge.start_vertex].point), c.closest_parameter(brep.m_vertices[edge.end_vertex].point));
                const double t1 = std::max(c.closest_parameter(brep.m_vertices[edge.start_vertex].point), c.closest_parameter(brep.m_vertices[edge.end_vertex].point));
                int knots = 0;
                int n = 23;

                for (int i = 0; i + 1 < (int)c.get_span_vector().size(); ++i)
                    knots += c.get_span_vector()[i + 1] > t0 && c.get_span_vector()[i] < t1;

                while (n < knots * (c.degree() + 1))
                    n += 22;

                std::vector<Point> uv(n);

                for (int i = 0; i < n; ++i) {
                    uv[i] = uv_of(c.point_at(t0 + (t1 - t0) * i / (n - 1)));
                    if (i > 0 && an.kind >= 2)
                        uv[i][0] += 2.0 * PI * std::round((uv[i - 1][0] - uv[i][0]) / (2.0 * PI));
                }

                double gap = 0.0;
                bool straight = t1 > t0;

                for (int i = 0; i < n && straight; ++i) {
                    const Point q = uv[0] + (uv[n - 1] - uv[0]) * (double(i) / (n - 1));
                    const Point s = at(q);
                    const Vector normal = (at(Point(q[0] + 1e-6, q[1], 0.0)) - s).cross(at(Point(q[0], q[1] + 1e-6, 0.0)) - s);
                    const Vector d = c.point_at(t0 + (t1 - t0) * i / (n - 1)) - s;
                    straight = normal.magnitude() > 0.0 && (d - normal * (d.dot(normal) / normal.dot(normal))).magnitude() <= limit;
                    gap = std::max(gap, d.magnitude());
                }

                if (straight)
                    edge.tolerance = std::max(edge.tolerance, line_gaps[use.first] = std::max(line_gaps[use.first], gap));
            }
}

}
