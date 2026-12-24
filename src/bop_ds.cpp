#include "bop_ds.h"
#include "curve_intersection.h"
#include "nurbsknot.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <numbers>

namespace laika_cpp::bop {

// ═══════════════════════════════════════════════════════════════════════════
// Bounding box and UV region helpers
// ═══════════════════════════════════════════════════════════════════════════

void Box::add(const Point& p, double grow) {
    for (int d = 0; d < 3; ++d) {
        lo[d] = std::min(lo[d], p[d] - grow);
        hi[d] = std::max(hi[d], p[d] + grow);
    }
}

bool Box::overlaps(const Box& other, double gap) const {
    for (int d = 0; d < 3; ++d) {
        if (lo[d] > other.hi[d] + gap || other.lo[d] > hi[d] + gap)
            return false;
    }

    return true;
}

int Region::winding(const xyz& from, const xyz& to) const {
    for (int d = 0; d < 2; ++d) {
        if (period[d] > 0.0 && std::abs(std::abs(to[d] - from[d]) - period[d]) < 0.25 * period[d])
            return d;
    }

    return -1;
}

int Region::band() const {
    int axis = -1;
    for (int w : winds)
        axis = std::max(axis, w);

    return axis;
}

void Region::add_loop(std::vector<xyz> loop, int winding, std::vector<Arc> pieces) {
    winds.push_back(winding);

    for (const xyz& p : loop) {
        for (int d = 0; d < 2; ++d) {
            lo[d] = std::min(lo[d], p[d]);
            hi[d] = std::max(hi[d], p[d]);
        }
    }

    for (const Arc& arc : pieces)
        bulge = std::max(bulge, arc.bulge);

    stretches.emplace_back((loop.size() + 15) / 16);
    for (size_t k = 0; k < loop.size(); ++k) {
        Stretch& s = stretches.back()[k / 16];
        double piece_bulge = 0.0;
        if (k < pieces.size())
            piece_bulge = pieces[k].bulge;

        s.bulge = std::max(s.bulge, piece_bulge);
        const xyz& next = loop[(k + 1) % loop.size()];
        for (int d = 0; d < 2; ++d) {
            s.lo[d] = std::min({s.lo[d], loop[k][d], next[d]});
            s.hi[d] = std::max({s.hi[d], loop[k][d], next[d]});
        }
    }

    loops.push_back(std::move(loop));
    arcs.push_back(std::move(pieces));
}

namespace {

/// Ray-casting and boundary-distance probe in surface UV space.
struct Probe {
    std::array<double, 2> q; // Query UV point.
    std::array<double, 2> speed; // Surface parametric speeds along U and V.
    double tolerance = 0.0; // Scaled 3D distance tolerance.
    int held = 1; // Axis held constant along the classification ray.
    bool inside = false; // Current ray parity state.
    bool on = false; // True when query lies within tolerance of boundary.

    /// Return speed-scaled distance from query q to UV segment [a, b].
    double off(const std::array<double, 2>& a, const std::array<double, 2>& b) const {
        const double px = (q[0] - a[0]) * speed[0];
        const double py = (q[1] - a[1]) * speed[1];
        const double dx = (b[0] - a[0]) * speed[0];
        const double dy = (b[1] - a[1]) * speed[1];
        const double length = dx * dx + dy * dy;
        double s = 0.0;
        if (length > 0.0)
            s = std::clamp((px * dx + py * dy) / length, 0.0, 1.0);

        return std::hypot(px - s * dx, py - s * dy);
    }

    /// Test UV chord [a, b] for boundary hit or ray crossing.
    void pass_chord(const std::array<double, 2>& a, const std::array<double, 2>& b) {
        const int run = 1 - held;
        if (off(a, b) <= tolerance) {
            on = true;
            return;
        }

        if ((a[held] > q[held]) != (b[held] > q[held])) {
            const double frac = (q[held] - a[held]) / (b[held] - a[held]);
            const double cross = a[run] + frac * (b[run] - a[run]);
            if (q[run] < cross)
                inside = !inside;
        }
    }

    /// Adaptively subdivide curved pcurve arc when query approaches within bulge.
    void pass_arc(
        const Curve& curve,
        const std::array<double, 2>& turn,
        double t0,
        double t1,
        const std::array<double, 2>& a,
        const std::array<double, 2>& b,
        double bulge,
        int depth
    ) {
        const double t = 0.5 * (t0 + t1);
        const bool flat_chord = bulge <= 0.01 * tolerance || off(a, b) > bulge + tolerance;
        if (depth >= 64 || flat_chord || t == t0 || t == t1) {
            pass_chord(a, b);
            return;
        }

        const xyz p = curve.point(t);
        const std::array<double, 2> m{p[0] + turn[0], p[1] + turn[1]};
        const double mx = (m[0] - 0.5 * (a[0] + b[0])) * speed[0];
        const double my = (m[1] - 0.5 * (a[1] + b[1])) * speed[1];
        const double next_bulge = std::max(0.3 * bulge, std::min(bulge, std::hypot(mx, my)));

        pass_arc(
            curve,
            turn,
            t0,
            t,
            a,
            m,
            next_bulge,
            depth + 1
        );
        pass_arc(
            curve,
            turn,
            t,
            t1,
            m,
            b,
            next_bulge,
            depth + 1
        );
    }
};

/// Return true when query coordinate clears region bounds along axis d.
bool region_axis_clear(
    const Region& region,
    const std::array<double, 2>& q,
    const std::array<double, 2>& pad,
    int d
) {
    const double lo_bound = region.lo[d] - region.bulge - pad[d];
    const double hi_bound = region.hi[d] + region.bulge + pad[d];
    return q[d] < lo_bound || q[d] > hi_bound;
}

/// Return true when shifted interval [low, high] misses query along held axis.
bool interval_apart(
    double low,
    double high,
    double move,
    double q_held,
    double margin
) {
    return low + move > q_held + margin || high + move < q_held - margin;
}

/// Run probe against one loop shifted by move along held axis.
void probe_shifted_loop(
    const Region& region,
    size_t l,
    double move,
    const std::array<double, 2>& pad,
    double max_speed,
    Probe& probe
) {
    const int held = probe.held;
    const std::vector<xyz>& loop = region.loops[l];
    size_t open_trim = 0;
    if (region.winds[l] >= 0)
        open_trim = 1;

    for (size_t k = 0; k + open_trim < loop.size() && !probe.on; ++k) {
        const Region::Stretch& s = region.stretches[l][k / 16];
        const double stretch_margin = s.bulge + pad[held];
        if (k % 16 == 0 && interval_apart(
                s.lo[held],
                s.hi[held],
                move,
                probe.q[held],
                stretch_margin
            )) {
            k += 15;
            continue;
        }

        const xyz& from = loop[k];
        const xyz& to = loop[(k + 1) % loop.size()];
        const Region::Arc* arc = nullptr;
        if (k < region.arcs[l].size() && region.arcs[l][k].curve != nullptr)
            arc = &region.arcs[l][k];

        double arc_bulge = 0.0;
        if (arc != nullptr)
            arc_bulge = arc->bulge;

        const double seg_lo = std::min(from[held], to[held]);
        const double seg_hi = std::max(from[held], to[held]);
        if (interval_apart(
                seg_lo,
                seg_hi,
                move,
                probe.q[held],
                arc_bulge + pad[held]
            )) {
            continue;
        }

        std::array<double, 2> a{from[0], from[1]};
        std::array<double, 2> b{to[0], to[1]};
        std::array<double, 2> turn{0.0, 0.0};
        if (arc != nullptr)
            turn = arc->turn;

        a[held] += move;
        b[held] += move;
        turn[held] += move;

        if (arc != nullptr) {
            probe.pass_arc(
                *arc->curve,
                turn,
                arc->t0,
                arc->t1,
                a,
                b,
                max_speed * arc->bulge,
                0
            );
        } else {
            probe.pass_chord(a, b);
        }
    }
}

/// Find coordinate along run axis where loop segment crosses constant held level.
double scanline_crossing(
    const Region& region,
    size_t l,
    size_t k,
    int held,
    int run,
    double level
) {
    const std::vector<xyz>& loop = region.loops[l];
    xyz a = loop[k];
    xyz b = loop[(k + 1) % loop.size()];
    Region::Arc arc{};
    if (k < region.arcs[l].size())
        arc = region.arcs[l][k];

    double t0 = arc.t0;
    double t1 = arc.t1;
    for (int it = 0; it < 20 && arc.bulge > 0.0 && a[held] != level && b[held] != level; ++it) {
        double frac = 0.5;
        if (it % 2 == 0)
            frac = (level - a[held]) / (b[held] - a[held]);

        const double t = t0 + frac * (t1 - t0);
        xyz p = arc.curve->point(t);
        p[0] += arc.turn[0];
        p[1] += arc.turn[1];
        const bool past = (p[held] > level) == (b[held] > level);
        if (past) {
            b = p;
            t1 = t;
        } else {
            a = p;
            t0 = t;
        }
    }

    return a[run] + (level - a[held]) / (b[held] - a[held]) * (b[run] - a[run]);
}

/// Collect sorted scanline intersections across all region loops at held coordinate v.
std::vector<double> collect_scanline_crossings(
    const Region& region,
    int axis,
    int held,
    int run,
    double v
) {
    std::vector<double> xs;
    int copy_bound = 0;
    if (axis >= 0)
        copy_bound = 1;

    for (size_t l = 0; l < region.loops.size(); ++l) {
        const std::vector<xyz>& loop = region.loops[l];
        size_t open_trim = 0;
        if (region.winds[l] >= 0)
            open_trim = 1;

        for (size_t k = 0; k + open_trim < loop.size(); ++k) {
            for (int copy = -copy_bound; copy <= copy_bound; ++copy) {
                double shift = 0.0;
                if (axis >= 0)
                    shift = copy * region.period[axis];

                const double level = v - shift;
                const xyz& next = loop[(k + 1) % loop.size()];
                if ((loop[k][held] > level) != (next[held] > level)) {
                    xs.push_back(scanline_crossing(
                        region,
                        l,
                        k,
                        held,
                        run,
                        level
                    ));
                }
            }
        }
    }

    std::sort(xs.begin(), xs.end());
    return xs;
}

/// Return scaled 2D distance from query q to segment [a, b] under axis weights scale.
double chord_scaled_distance(
    const std::array<double, 2>& q,
    const std::array<double, 2>& a,
    const std::array<double, 2>& b,
    const std::array<double, 2>& scale
) {
    const double px = (q[0] - a[0]) * scale[0];
    const double py = (q[1] - a[1]) * scale[1];
    const double dx = (b[0] - a[0]) * scale[0];
    const double dy = (b[1] - a[1]) * scale[1];
    const double len2 = dx * dx + dy * dy;
    double s = 0.0;
    if (len2 > 0.0)
        s = std::clamp((px * dx + py * dy) / len2, 0.0, 1.0);

    return std::hypot(px - s * dx, py - s * dy);
}

/// Recursive state for tightening scaled distance from query q to curved pcurve arcs.
struct ArcClearanceQuery {
    const Curve* curve = nullptr; // Underlying 2D pcurve.
    std::array<double, 2> turn{0.0, 0.0}; // Periodic UV shift applied to curve points.
    std::array<double, 2> q{0.0, 0.0}; // Candidate interior UV point.
    std::array<double, 2> scale{1.0, 1.0}; // Per-axis inverse scale weights.
};

/// Tighten best scaled distance from q to curved pcurve arc over [t0, t1].
void tighten_arc_scaled_distance(
    const ArcClearanceQuery& query,
    double t0,
    double t1,
    const std::array<double, 2>& a,
    const std::array<double, 2>& b,
    double bulge,
    int depth,
    double& best
) {
    const double chord_off = chord_scaled_distance(
        query.q,
        a,
        b,
        query.scale
    );
    if (chord_off - bulge >= best)
        return;

    const double t = 0.5 * (t0 + t1);
    const bool flat = bulge <= 1e-3 * std::max(best, 1e-15);
    if (depth >= 24 || flat || t == t0 || t == t1) {
        best = std::min(best, chord_off);
        return;
    }

    const xyz p = query.curve->point(t);
    const std::array<double, 2> m{p[0] + query.turn[0], p[1] + query.turn[1]};
    const double mx = (m[0] - 0.5 * (a[0] + b[0])) * query.scale[0];
    const double my = (m[1] - 0.5 * (a[1] + b[1])) * query.scale[1];
    const double next_bulge = std::max(0.3 * bulge, std::min(bulge, std::hypot(mx, my)));

    tighten_arc_scaled_distance(
        query,
        t0,
        t,
        a,
        m,
        next_bulge,
        depth + 1,
        best
    );
    tighten_arc_scaled_distance(
        query,
        t,
        t1,
        m,
        b,
        next_bulge,
        depth + 1,
        best
    );
}

/// Return lower bound on scaled distance from q to shifted 16-segment stretch s.
double stretch_scaled_lower_bound(
    const Region::Stretch& s,
    double move,
    int held,
    const std::array<double, 2>& q,
    const std::array<double, 2>& scale
) {
    double d2 = 0.0;
    for (int d = 0; d < 2; ++d) {
        double shift = 0.0;
        if (d == held)
            shift = move;

        const double lo_d = s.lo[d] + shift;
        const double hi_d = s.hi[d] + shift;
        double gap = 0.0;
        if (q[d] < lo_d)
            gap = (lo_d - q[d]) * scale[d];
        else if (q[d] > hi_d)
            gap = (q[d] - hi_d) * scale[d];

        d2 += gap * gap;
    }

    const double max_scale = std::max(scale[0], scale[1]);
    return std::max(0.0, std::sqrt(d2) - max_scale * s.bulge);
}

/// Tighten best scaled distance from q against one shifted loop segment k.
void tighten_segment_scaled_clearance(
    const Region& region,
    size_t l,
    size_t k,
    double move,
    int held,
    const std::array<double, 2>& q,
    const std::array<double, 2>& scale,
    double& best
) {
    const std::vector<xyz>& loop = region.loops[l];
    const xyz& from = loop[k];
    const xyz& to = loop[(k + 1) % loop.size()];
    std::array<double, 2> a{from[0], from[1]};
    std::array<double, 2> b{to[0], to[1]};
    a[held] += move;
    b[held] += move;

    const Region::Arc* arc = nullptr;
    if (k < region.arcs[l].size() && region.arcs[l][k].curve != nullptr)
        arc = &region.arcs[l][k];

    if (arc != nullptr && arc->bulge > 0.0) {
        std::array<double, 2> turn = arc->turn;
        turn[held] += move;
        const ArcClearanceQuery query{arc->curve, turn, q, scale};
        const double max_scale = std::max(scale[0], scale[1]);
        tighten_arc_scaled_distance(
            query,
            arc->t0,
            arc->t1,
            a,
            b,
            max_scale * arc->bulge,
            0,
            best
        );
        return;
    }

    best = std::min(best, chord_scaled_distance(
        q,
        a,
        b,
        scale
    ));
}

/// Tighten best scaled distance from q against one loop shifted by move along held axis.
void tighten_loop_scaled_clearance(
    const Region& region,
    size_t l,
    double move,
    int held,
    const std::array<double, 2>& q,
    const std::array<double, 2>& scale,
    double& best
) {
    const std::vector<xyz>& loop = region.loops[l];
    size_t open_trim = 0;
    if (region.winds[l] >= 0)
        open_trim = 1;

    for (size_t k = 0; k + open_trim < loop.size(); ++k) {
        if (k % 16 == 0) {
            const double low = stretch_scaled_lower_bound(
                region.stretches[l][k / 16],
                move,
                held,
                q,
                scale
            );
            if (low >= best) {
                k += 15;
                continue;
            }
        }
        tighten_segment_scaled_clearance(
            region,
            l,
            k,
            move,
            held,
            q,
            scale,
            best
        );
    }
}

/// Return exact 2D distance from candidate p to nearest boundary under axis weights scale.
double region_scaled_clearance(
    const Region& region,
    const Point& p,
    const std::array<double, 2>& scale
) {
    const int axis = region.band();
    int held = 1;
    int copies = 0;
    if (axis >= 0) {
        held = axis;
        copies = 1;
    }

    const std::array<double, 2> q{p[0], p[1]};
    double best = 1e300;
    for (size_t l = 0; l < region.loops.size(); ++l) {
        for (int copy = -copies; copy <= copies; ++copy) {
            tighten_loop_scaled_clearance(
                region,
                l,
                copy * region.period[held],
                held,
                q,
                scale,
                best
            );
        }
    }

    return best;
}

/// Compute UV domain spans of region along u and v, using period on a band axis.
std::array<double, 2> region_uv_spans(const Region& region, int axis) {
    double span_u = std::max(region.hi[0] - region.lo[0], 0.0);
    double span_v = std::max(region.hi[1] - region.lo[1], 0.0);
    if (axis == 0)
        span_u = region.period[0];
    else if (axis == 1)
        span_v = region.period[1];

    const double floor_span = std::max(region.eps, 1e-15);
    return {std::max(span_u, floor_span), std::max(span_v, floor_span)};
}

/// Score interior candidate p by product of raw UV clearance and unit-box clearance.
double evaluate_pole_candidate(
    const Region& region,
    int axis,
    const Point& p,
    double& out_norm_clear
) {
    const std::array<double, 2> spans = region_uv_spans(region, axis);
    const std::array<double, 2> unit_scale{1.0, 1.0};
    const std::array<double, 2> norm_scale{1.0 / spans[0], 1.0 / spans[1]};
    const double raw_clear = region_scaled_clearance(region, p, unit_scale);
    const double norm_clear = region_scaled_clearance(region, p, norm_scale);
    out_norm_clear = norm_clear;

    double box_margin = 0.5;
    for (int d = 0; d < 2; ++d) {
        if (d == axis)
            continue;

        const double span = region.hi[d] - region.lo[d];
        if (span > 0.0) {
            const double frac = (p[d] - region.lo[d]) / span;
            box_margin = std::min({box_margin, frac, 1.0 - frac});
        }
    }

    return raw_clear * norm_clear * (1.0 + 1e-3 * std::max(box_margin, 0.0));
}

/// Build scanline fractions along held axis including strided loop-vertex midpoints.
std::vector<double> collect_axis_fractions(const Region& region, int axis, int held) {
    std::vector<double> fracs{0.5, 0.37, 0.63, 0.23, 0.77, 0.11, 0.89, 0.03, 0.97};
    if (axis >= 0)
        return fracs;

    const double span = region.hi[held] - region.lo[held];
    if (!(span > 0.0))
        return fracs;

    std::vector<double> coords;
    for (const std::vector<xyz>& loop : region.loops) {
        const size_t step = std::max<size_t>(1, loop.size() / 24);
        for (size_t k = 0; k < loop.size(); k += step)
            coords.push_back(loop[k][held]);
    }

    std::sort(coords.begin(), coords.end());
    const size_t stride = std::max<size_t>(1, coords.size() / 16);
    for (size_t i = 0; i + stride < coords.size(); i += stride) {
        const double mid = 0.5 * (coords[i] + coords[i + stride]);
        const double f = (mid - region.lo[held]) / span;
        if (f > 1e-6 && f < 1.0 - 1e-6)
            fracs.push_back(f);
    }

    return fracs;
}

/// Evaluate interior intervals along one scanline v and return widest-scoring chord width.
double evaluate_scanline_intervals(
    const Region& region,
    int axis,
    int held,
    double v,
    Point& best_uv,
    double& best_norm,
    double& best_score,
    Point& row_mid
) {
    const int run = 1 - held;
    const std::vector<double> xs = collect_scanline_crossings(
        region,
        axis,
        held,
        run,
        v
    );

    double row_best = 0.0;
    double row_width = 0.0;
    for (size_t k = 0; k + 1 < xs.size(); k += 2) {
        const double width = xs[k + 1] - xs[k];
        if (!(width > 0.0))
            continue;

        Point mid(0, 0, 0);
        mid[run] = 0.5 * (xs[k] + xs[k + 1]);
        mid[held] = v;
        if (region.state(mid) != 1)
            continue;

        double norm_clear = 0.0;
        const double score = evaluate_pole_candidate(
            region,
            axis,
            mid,
            norm_clear
        );
        if (score > best_score) {
            best_score = score;
            best_norm = norm_clear;
            best_uv = mid;
        }
        if (score > row_best) {
            row_best = score;
            row_width = width;
            row_mid = mid;
        }
    }

    return row_width;
}

/// Scan interior intervals along held axis, updating pole uv and optional spread points.
void scan_pole_along_axis(
    const Region& region,
    int axis,
    int held,
    bool primary,
    Point& best_uv,
    double& best_norm,
    double& best_score,
    std::vector<Point>* spread
) {
    const int run = 1 - held;
    double span = region.hi[held] - region.lo[held];
    if (axis >= 0 && axis < 2)
        span = region.period[axis];
    if (!(span > 0.0))
        return;

    std::vector<double> fracs;
    if (spread != nullptr && !primary)
        fracs = {0.5, 0.29, 0.71, 0.13, 0.87};
    else if (spread != nullptr)
        fracs = {0.5, 0.37, 0.63, 0.23, 0.77, 0.11, 0.89, 0.03, 0.97};
    else
        fracs = collect_axis_fractions(region, axis, held);

    double along = 0.0;
    for (double f : fracs) {
        Point row_mid;
        const double row_width = evaluate_scanline_intervals(
            region,
            axis,
            held,
            region.lo[held] + f * span,
            best_uv,
            best_norm,
            best_score,
            row_mid
        );
        if (spread != nullptr && row_width > 0.0 && (primary || spread->size() < 9)) {
            Point other = row_mid;
            other[run] += along * row_width;
            if (region.state(other) == 1)
                spread->push_back(other);
            else
                spread->push_back(row_mid);

            along = std::remainder(along + 0.618, 1.0);
        }
    }
}

/// Locally climb in unit-box UV coordinates from seed best_uv toward the 2D pole.
void climb_pole_uv(
    const Region& region,
    int axis,
    Point& best_uv,
    double& best_norm,
    double& best_score
) {
    const std::array<double, 2> spans = region_uv_spans(region, axis);
    double step = 0.5 * std::max(best_norm, 0.05);
    const double min_step = 1e-3 * std::max(best_norm, 1e-7);
    const double diag = 0.7071067811865475;
    const std::array<std::array<double, 2>, 8> dirs{{
        {1.0, 0.0},
        {-1.0, 0.0},
        {0.0, 1.0},
        {0.0, -1.0},
        {diag, diag},
        {-diag, diag},
        {diag, -diag},
        {-diag, -diag}
    }};

    for (int iter = 0; iter < 24 && step > min_step; ++iter) {
        bool improved = false;
        const Point base = best_uv;
        for (const std::array<double, 2>& dir : dirs) {
            Point cand(
                base[0] + step * dir[0] * spans[0],
                base[1] + step * dir[1] * spans[1],
                0.0
            );
            if (axis >= 0 && axis < 2 && region.period[axis] > 0.0) {
                const double off = cand[axis] - region.lo[axis];
                cand[axis] -= std::floor(off / region.period[axis]) * region.period[axis];
            }
            if (region.state(cand) != 1)
                continue;

            double norm_clear = 0.0;
            const double score = evaluate_pole_candidate(
                region,
                axis,
                cand,
                norm_clear
            );
            if (score > best_score) {
                best_score = score;
                best_norm = norm_clear;
                best_uv = cand;
                improved = true;
            }
        }
        if (!improved)
            step *= 0.5;
    }
}

}

int Region::state(
    const xyz& uv,
    double su,
    double sv,
    double tolerance
) const {
    const int axis = band();
    int held = 1;
    int copies = 0;
    if (axis >= 0) {
        held = axis;
        copies = 1;
    }
    const int run = 1 - held;

    const std::array<double, 2> speed{su, sv};
    const std::array<double, 2> pad{
        tolerance / std::max(su, 1e-300),
        tolerance / std::max(sv, 1e-300)
    };

    std::array<double, 2> base{uv[0], uv[1]};
    for (int d = 0; d < 2; ++d) {
        if ((whole || d == axis) && period[d] > 0.0 && lo[d] <= hi[d])
            base[d] -= std::floor((base[d] - lo[d]) / period[d]) * period[d];
    }

    const double max_speed = std::max(su, sv);
    int best = -1;
    for (int i = -1; i <= 1; ++i) {
        for (int j = -1; j <= 1; ++j) {
            const bool skip_u = i != 0 && (axis == 0 || !(period[0] > 0.0));
            const bool skip_v = j != 0 && (axis == 1 || !(period[1] > 0.0));
            if (skip_u || skip_v)
                continue;

            Probe probe{
                {base[0] + i * period[0], base[1] + j * period[1]},
                speed,
                tolerance,
                held
            };

            if (region_axis_clear(*this, probe.q, pad, run))
                continue;
            if (axis < 0 && region_axis_clear(*this, probe.q, pad, held))
                continue;

            for (size_t l = 0; l < loops.size(); ++l) {
                for (int copy = -copies; copy <= copies; ++copy) {
                    probe_shifted_loop(
                        *this,
                        l,
                        copy * period[held],
                        pad,
                        max_speed,
                        probe
                    );
                }
            }

            int classification = -1;
            if (probe.on)
                classification = 0;
            else if (probe.inside)
                classification = 1;

            best = std::max(best, classification);
        }
    }

    return best;
}

double Region::area() const {
    double sum = 0.0;
    for (const std::vector<xyz>& loop : loops) {
        for (size_t k = 0; k < loop.size(); ++k) {
            const xyz& a = loop[k];
            const xyz& b = loop[(k + 1) % loop.size()];
            sum += a[0] * b[1] - b[0] * a[1];
        }
    }

    return 0.5 * sum;
}

bool Region::interior(Point& uv, std::vector<Point>* spread) const {
    const int axis = band();
    int held = 1;
    if (axis >= 0)
        held = axis;

    double best_clear = 0.0;
    double best_score = 0.0;
    scan_pole_along_axis(
        *this,
        axis,
        held,
        true,
        uv,
        best_clear,
        best_score,
        spread
    );

    if (axis < 0) {
        scan_pole_along_axis(
            *this,
            axis,
            1 - held,
            false,
            uv,
            best_clear,
            best_score,
            spread
        );
    }

    if (!(best_clear > 0.0))
        return false;

    climb_pole_uv(
        *this,
        axis,
        uv,
        best_clear,
        best_score
    );

    if (spread != nullptr) {
        if (spread->empty())
            spread->push_back(uv);
        else if (uv.distance((*spread)[0]) > 2.0 * eps)
            spread->insert(spread->begin(), uv);
    }

    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
// Curve and surface parameterization helpers
// ═══════════════════════════════════════════════════════════════════════════

int samples(const Curve& curve) {
    if (curve.kind() == Curve::Kind::Line)
        return 2;
    if (curve.kind() != Curve::Kind::Nurbs)
        return 36;

    return std::clamp(4 * curve.nurbs().cv_count(), 8, 256);
}

bool straight(const Curve& curve) {
    if (curve.kind() == Curve::Kind::Line)
        return true;
    return curve.kind() == Curve::Kind::Nurbs && curve.nurbs().degree() == 1;
}

double parameter(
    const Curve& curve,
    const Point& p,
    double lo,
    double hi
) {
    double t = curve.closest_parameter(p);
    double period = 0.0;
    if (curve.kind() != Curve::Kind::Nurbs)
        period = curve.period();

    if (period > 0.0) {
        t = Curve::wrapped(t, lo, period);
        if (t <= hi)
            return t;
        if (t - hi < lo + period - t)
            return hi;
        return lo;
    }

    return std::clamp(t, lo, hi);
}

double true_parameter(const Curve& curve, double t) {
    switch (curve.kind()) {
    case Curve::Kind::Circle:
    case Curve::Kind::Ellipse:
        return Curve::angle(t, curve.domain().first, curve.domain().second);
    case Curve::Kind::Hyperbola:
        return curve.closest_parameter(curve.nurbs().point_at(t));
    default:
        return t;
    }
}

Point true_parameters(const Surface& surface, double u, double v) {
    if (surface.kind() == Surface::Kind::Nurbs || surface.kind() == Surface::Kind::Plane)
        return Point(u, v, 0);

    const std::pair<double, double> u_dom = surface.domain(0);
    const std::pair<double, double> v_dom = surface.domain(1);
    if (surface.kind() == Surface::Kind::Extrusion)
        return Point(true_parameter(surface.profile(), u), v, 0);
    if (surface.kind() == Surface::Kind::Revolution) {
        const double u_ang = Curve::angle(u, u_dom.first, u_dom.second);
        return Point(u_ang, true_parameter(surface.profile(), v), 0);
    }

    const Surface::Kind kind = surface.kind();
    const bool round = kind == Surface::Kind::Sphere || kind == Surface::Kind::Torus;
    double v_true = v;
    if (round)
        v_true = Curve::angle(v, v_dom.first, v_dom.second);

    return Point(Curve::angle(u, u_dom.first, u_dom.second), v_true, 0);
}

namespace {

/// Evaluate surface s with primary axis d at parameter x and transverse axis at w.
Point surface_point_along(
    const NurbsSurface& s,
    int d,
    double x,
    double w
) {
    if (d == 0)
        return s.point_at(x, w);
    return s.point_at(w, x);
}

/// Return local second-difference bend magnitude at sample index k.
double sample_bend(const std::vector<xyz>& even, size_t k, int m) {
    if (k < 1 || k >= static_cast<size_t>(m))
        return 0.0;

    const double dx = even[k - 1][0] - 2.0 * even[k][0] + even[k + 1][0];
    const double dy = even[k - 1][1] - 2.0 * even[k][1] + even[k + 1][1];
    return 0.5 * std::hypot(dx, dy);
}

/// Directed parameter comparator preserving forward or reversed traversal order.
struct DirectedParameterOrder {
    bool forward = true; // True when t0 < t1.

    /// Return true when parameter a precedes b along directed interval.
    bool operator()(double a, double b) const {
        if (forward)
            return a < b;
        return a > b;
    }
};

/// Append midpoint parameters for NURBS knot spans deviating past local sample bend.
void refine_nurbs_span_midpoints(
    const Curve& curve,
    double t0,
    double t1,
    int m,
    const std::vector<xyz>& even,
    std::vector<double>& ts
) {
    const std::vector<double> knots = curve.nurbs().get_span_vector();
    for (size_t i = 0; i + 1 < knots.size(); ++i) {
        const double s0 = (knots[i] - t0) / (t1 - t0) * m;
        const double s1 = (knots[i + 1] - t0) / (t1 - t0) * m;
        const double low = std::floor(std::min(s0, s1));
        if (low < 0.0 || low >= m || std::max(s0, s1) > low + 1.0)
            continue;

        const size_t k = static_cast<size_t>(low);
        const double mid = 0.5 * (knots[i] + knots[i + 1]);
        const xyz p = curve.point(mid);
        const xyz& a = even[k];
        const xyz& b = even[k + 1];
        const double ux = b[0] - a[0];
        const double uy = b[1] - a[1];
        const double px = p[0] - a[0];
        const double py = p[1] - a[1];
        const double u_len2 = ux * ux + uy * uy;
        double w = 0.0;
        if (u_len2 > 0.0)
            w = std::clamp((px * ux + py * uy) / u_len2, 0.0, 1.0);

        const double off = std::hypot(px - w * ux, py - w * uy);
        const double max_bend = std::max(sample_bend(even, k, m), sample_bend(even, k + 1, m));
        if (off > max_bend + 1e-9 * std::hypot(ux, uy))
            ts.push_back(mid);
    }

    std::sort(ts.begin(), ts.end(), DirectedParameterOrder{t0 < t1});
}

/// Evaluate curve at parameter t and apply UV period turn.
xyz shifted_curve_point(const Curve& curve, double t, const std::array<double, 2>& turn) {
    const xyz p = curve.point(t);
    return xyz{p[0] + turn[0], p[1] + turn[1], p[2]};
}

/// Return midpoint of loop bounding interval along coordinate d.
double loop_axis_middle(const std::vector<xyz>& loop, int d) {
    double lo = loop[0][d];
    double hi = loop[0][d];
    for (size_t i = 1; i < loop.size(); ++i) {
        lo = std::min(lo, loop[i][d]);
        hi = std::max(hi, loop[i][d]);
    }

    return 0.5 * (lo + hi);
}

}

std::array<double, 2> surface_period(const NurbsSurface& s) {
    std::array<double, 2> period{0.0, 0.0};
    for (int d = 0; d < 2; ++d) {
        const std::pair<double, double> dom = s.domain(d);
        const std::pair<double, double> cross = s.domain(1 - d);
        const double lo = dom.first;
        const double hi = dom.second;
        const double a = cross.first;
        const double b = cross.second;
        if (s.is_closed(d)) {
            period[d] = hi - lo;
            continue;
        }

        const Point p_lo_a = surface_point_along(s, d, lo, a);
        const Point p_hi_b = surface_point_along(s, d, hi, b);
        const Point p_lo_b = surface_point_along(s, d, lo, b);
        const Point p_hi_a = surface_point_along(s, d, hi, a);
        const double size = p_lo_a.distance(p_hi_b) + p_lo_b.distance(p_hi_a);

        for (int k = 0; k < s.nurbsknot_count(d) && period[d] == 0.0; ++k) {
            const double step = s.nurbsknot(d, k) - lo;
            if (step <= 1e-9 * (hi - lo) || step >= (1.0 - 1e-9) * (hi - lo))
                continue;

            bool same = true;
            for (double x : {lo, lo + 0.37 * (hi - lo - step), hi - step}) {
                for (double f : {0.13, 0.5, 0.91}) {
                    const double w = a + f * (b - a);
                    const Point p0 = surface_point_along(s, d, x, w);
                    const Point p1 = surface_point_along(s, d, x + step, w);
                    same = same && p0.distance(p1) <= 1e-9 * size;
                }
            }

            if (same)
                period[d] = step;
        }
    }

    return period;
}

bool met(const xyz& p, const xyz& q) {
    const bool u_met = std::abs(p[0] - q[0]) <= 1e-12 * std::max(1.0, std::abs(p[0]));
    const bool v_met = std::abs(p[1] - q[1]) <= 1e-12 * std::max(1.0, std::abs(p[1]));
    return u_met && v_met;
}

void sample(
    const Curve& curve,
    double t0,
    double t1,
    const std::array<double, 2>& turn,
    std::vector<xyz>& loop,
    std::vector<Region::Arc>& pieces
) {
    const int m = samples(curve);
    std::vector<double> ts;
    std::vector<xyz> even;
    for (int k = 0; k <= m; ++k) {
        ts.push_back(t0 + (t1 - t0) * k / m);
        even.push_back(curve.point(ts.back()));
    }

    if (curve.kind() == Curve::Kind::Nurbs && t1 != t0) {
        refine_nurbs_span_midpoints(
            curve,
            t0,
            t1,
            m,
            even,
            ts
        );
    }

    const int n = static_cast<int>(ts.size()) - 1;
    const xyz start_pt = shifted_curve_point(curve, ts[0], turn);
    if (!loop.empty() && met(loop.back(), start_pt))
        loop.pop_back();
    else if (!loop.empty())
        pieces.push_back({});

    const size_t first = loop.size();
    const size_t piece = pieces.size();
    for (int k = 0; k <= n; ++k) {
        loop.push_back(shifted_curve_point(curve, ts[k], turn));
        if (k < n)
            pieces.push_back({&curve, ts[k], ts[k + 1], 0.0, turn});
    }

    for (int k = 1; k < n; ++k) {
        const xyz& a = loop[first + k - 1];
        const xyz& b = loop[first + k];
        const xyz& c = loop[first + k + 1];
        const double bend = 0.5 * std::hypot(a[0] - 2.0 * b[0] + c[0], a[1] - 2.0 * b[1] + c[1]);
        for (size_t s : {piece + k - 1, piece + k})
            pieces[s].bulge = std::max(pieces[s].bulge, bend);
    }
}

std::array<double, 2> join_turn(
    const std::vector<xyz>& outer,
    const std::array<double, 2>& period,
    std::vector<xyz>& hole,
    std::vector<Region::Arc>& pieces
) {
    std::array<double, 2> move{0.0, 0.0};
    for (int d = 0; d < 2; ++d) {
        if (period[d] > 0.0) {
            const double delta = loop_axis_middle(outer, d) - loop_axis_middle(hole, d);
            move[d] = std::round(delta / period[d]) * period[d];
        }

        for (xyz& p : hole)
            p[d] += move[d];
        for (Region::Arc& arc : pieces)
            arc.turn[d] += move[d];
    }

    return move;
}

namespace {

/// Sample all boundary edges of one face wire into loop and arcs.
void sample_face_wire(
    const BRep& brep,
    int face,
    const BRepRef& wire,
    const Region& region,
    std::vector<xyz>& loop,
    std::vector<Region::Arc>& arcs
) {
    for (const BRepRef& use : brep.wire_edges(wire)) {
        const bool non_boundary = use.orientation == BRepOrientation::Internal ||
            use.orientation == BRepOrientation::External;
        if (non_boundary)
            continue;

        const Span whole = pcurve_span(
            brep,
            use.index,
            face,
            use.orientation
        );
        if (!whole.curve)
            continue;

        double t0 = whole.t0;
        double t1 = whole.t1;
        if (use.orientation == BRepOrientation::Reversed) {
            t0 = whole.t1;
            t1 = whole.t0;
        }

        std::array<double, 2> turn{0.0, 0.0};
        for (int d = 0; d < 2 && region.whole && !loop.empty(); ++d) {
            if (region.period[d] > 0.0) {
                const double diff = loop.back()[d] - whole.curve->point(t0)[d];
                turn[d] = std::round(diff / region.period[d]) * region.period[d];
            }
        }

        sample(
            *whole.curve,
            t0,
            t1,
            turn,
            loop,
            arcs
        );
    }
}

}

Region face_region(const BRep& brep, int face, double tolerance) {
    Region region;
    const Surface& s = brep.m_surfaces[brep.m_faces[face].surface_index];
    region.period = surface_period(s);
    const Surface::Kind kind = s.kind();
    const bool swept = kind == Surface::Kind::Extrusion || kind == Surface::Kind::Revolution;
    const bool periodic = s.period(0) > 0.0 || s.period(1) > 0.0;
    region.whole = kind != Surface::Kind::Nurbs && (!swept || periodic);

    for (const BRepRef& wire : brep.m_faces[face].wires) {
        std::vector<xyz> loop;
        std::vector<Region::Arc> arcs;
        sample_face_wire(
            brep,
            face,
            wire,
            region,
            loop,
            arcs
        );
        if (loop.empty())
            continue;

        const int winding = region.winding(loop.front(), loop.back());
        if (met(loop.back(), loop.front()))
            loop.pop_back();
        if (winding < 0 && region.whole && !region.loops.empty() && region.band() < 0) {
            join_turn(
                region.loops[0],
                region.period,
                loop,
                arcs
            );
        }
        if (winding >= 0 || loop.size() > 2)
            region.add_loop(std::move(loop), winding, std::move(arcs));
    }

    const double u = 0.5 * (s.domain(0).first + s.domain(0).second);
    const double v = 0.5 * (s.domain(1).first + s.domain(1).second);
    const std::vector<Vector> d = s.evaluate(u, v, 1);
    const double speed = std::max({d[1].magnitude(), d[2].magnitude(), 1e-300});
    const double uv_span = std::max(region.hi[0] - region.lo[0], region.hi[1] - region.lo[1]);
    region.eps = std::max(tolerance / speed, 1e-12 * uv_span);
    return region;
}

// ═══════════════════════════════════════════════════════════════════════════
// Boolean data structure methods
// ═══════════════════════════════════════════════════════════════════════════

int DS::add_vertex(const Point& p, double tolerance) {
    vertices.push_back({p, tolerance, -1, -1, -1, 0.0, false});
    return static_cast<int>(vertices.size()) - 1;
}

int DS::merge(const std::vector<int>& group) {
    std::vector<int> real_ids;
    for (int v : group) {
        const int rv = real(v);
        if (std::find(real_ids.begin(), real_ids.end(), rv) == real_ids.end())
            real_ids.push_back(rv);
    }

    if (real_ids.size() == 1)
        return real_ids[0];

    Point c(0, 0, 0);
    for (int v : real_ids) {
        for (int d = 0; d < 3; ++d)
            c[d] += vertices[v].point[d] / real_ids.size();
    }

    double tolerance = 0.0;
    for (int v : real_ids)
        tolerance = std::max(tolerance, c.distance(vertices[v].point) + vertices[v].tolerance);

    if (real_ids.size() == 2) {
        int large_id = real_ids[0];
        int small_id = real_ids[1];
        if (vertices[real_ids[0]].tolerance < vertices[real_ids[1]].tolerance) {
            large_id = real_ids[1];
            small_id = real_ids[0];
        }

        const Vertex& large = vertices[large_id];
        const Vertex& small = vertices[small_id];
        const double apart = large.point.distance(small.point);
        double k = 0.0;
        if (apart > large.tolerance - small.tolerance)
            k = 0.5 * (1.0 - (large.tolerance - small.tolerance) / apart);

        for (int d = 0; d < 3; ++d)
            c[d] = large.point[d] + k * (small.point[d] - large.point[d]);

        if (k == 0.0)
            tolerance = large.tolerance;
        else
            tolerance = 0.5 * (large.tolerance + small.tolerance + apart);
    }

    const int merged = add_vertex(c, tolerance);
    vertices[merged].joint = true;
    for (int v : real_ids) {
        vertices[merged].operand = std::max(vertices[merged].operand, vertices[v].operand);
        vertices[merged].joint = vertices[merged].joint && vertices[v].joint;
        vertices[merged].reach = std::max(vertices[merged].reach, vertices[v].reach);
        vertices[v].sd = merged;
    }

    return merged;
}

Point DS::block_point(const PaveBlock& b, double s) const {
    if (degenerated(b))
        return vertices[real(b.first.vertex)].point;

    return block_curve(b).point_at(b.first.t + s * (b.last.t - b.first.t));
}

namespace {

/// Return true when active NURBS control-hull box over [lo, hi] clears point p beyond within.
bool active_nurbs_hull_clears(
    const NurbsCurve& nc,
    double lo,
    double hi,
    const Point& p,
    double within
) {
    if (!(lo < hi && within < 1e300 && nc.cv_count() >= nc.order()))
        return false;

    const int s0 = nurbsknot::find_span(
        nc.order(),
        nc.cv_count(),
        nc.m_nurbsknot,
        std::nextafter(lo, hi)
    );
    const int s1 = nurbsknot::find_span(
        nc.order(),
        nc.cv_count(),
        nc.m_nurbsknot,
        std::nextafter(hi, lo)
    );
    const int last = std::min(nc.cv_count() - 1, s1 + nc.order() - 1);

    xyz box_lo = nc.control(s0);
    xyz box_hi = box_lo;
    bool positive = true;
    for (int i = s0; i <= last && positive; ++i) {
        const double w = nc.weight(i);
        const xyz q = nc.control(i);
        positive = w > 0.0 && std::isfinite(w) && std::isfinite(q[0] + q[1] + q[2]);
        for (int d = 0; d < 3; ++d) {
            box_lo[d] = std::min(box_lo[d], q[d]);
            box_hi[d] = std::max(box_hi[d], q[d]);
        }
    }

    if (!positive)
        return false;

    const double max_coord = std::max({
        std::abs(box_lo[0]),
        std::abs(box_hi[0]),
        std::abs(box_lo[1]),
        std::abs(box_hi[1]),
        std::abs(box_lo[2]),
        std::abs(box_hi[2])
    });
    const double scale = 64.0 * std::numeric_limits<double>::epsilon() * max_coord;
    const double lim = within + scale;

    double d2 = 0.0;
    for (int d = 0; d < 3; ++d) {
        double gap = 0.0;
        if (p[d] < box_lo[d])
            gap = box_lo[d] - p[d];
        else if (p[d] > box_hi[d])
            gap = p[d] - box_hi[d];

        d2 += gap * gap;
    }

    return d2 > lim * lim;
}

}

double DS::off_block(const PaveBlock& b, const Point& p, double within) const {
    if (degenerated(b))
        return 1e300;

    const Curve& c = block_curve(b);
    const double lo = std::min(b.first.t, b.last.t);
    const double hi = std::max(b.first.t, b.last.t);
    if (c.kind() != Curve::Kind::Nurbs) {
        const double t_near = parameter(
            c,
            p,
            lo,
            hi
        );
        return c.point_at(t_near).distance(p);
    }

    const NurbsCurve& nc = c.nurbs();
    if (active_nurbs_hull_clears(
            nc,
            lo,
            hi,
            p,
            within
        )) {
        return 1e300;
    }

    double t = c.closest_parameter(p);
    if (t < lo || t > hi) {
        NurbsCurve piece;
        if (!curve_intersection::trimmed_piece(
                nc,
                lo,
                hi,
                piece
            )) {
            return 1e300;
        }
        t = piece.closest_parameter(p);
        return piece.point_at(t).distance(p);
    }

    return c.point_at(t).distance(p);
}

void DS::record_face_pair(
    int face_a,
    int face_b,
    bool same_domain,
    bool alike,
    bool unwalked
) {
    if (same_domain || alike || unwalked)
        face_pairs.push_back({face_a, face_b, same_domain, alike, unwalked});
}

std::vector<std::array<int, 2>> DS::same_domain_pairs() const {
    std::vector<std::array<int, 2>> out;
    for (const FacePair& fp : face_pairs) {
        if (fp.same_domain)
            out.push_back({fp.face_a, fp.face_b});
    }

    return out;
}

std::vector<std::vector<int>> DS::unsectioned_faces() const {
    std::vector<std::vector<int>> out(faces.size());
    for (const FacePair& fp : face_pairs) {
        if (fp.same_domain || fp.alike || fp.unwalked) {
            out[fp.face_a].push_back(fp.face_b);
            out[fp.face_b].push_back(fp.face_a);
        }
    }

    for (const Section& c : curves) {
        if (c.paves.size() >= 2)
            continue;

        const std::pair<double, double> dom = c.world->domain();
        for (int i = 1; i < 8; ++i) {
            const double t = dom.first + (dom.second - dom.first) * i / 8.0;
            const int state_a = faces[c.face_a].region.state(c.pcurve_a->point_at(t));
            const int state_b = faces[c.face_b].region.state(c.pcurve_b->point_at(t));
            if (state_a == 1 && state_b == 1) {
                out[c.face_a].push_back(c.face_b);
                out[c.face_b].push_back(c.face_a);
                break;
            }
        }
    }

    for (std::vector<int>& list : out) {
        std::sort(list.begin(), list.end());
        list.erase(std::unique(list.begin(), list.end()), list.end());
    }

    return out;
}

std::vector<int> DS::face_blocks(int f) const {
    const Face& face = faces[f];
    std::vector<int> result = face.in_blocks;
    result.insert(result.end(), face.sc_blocks.begin(), face.sc_blocks.end());
    for (int e : face.edges)
        result.insert(result.end(), edges[e].blocks.begin(), edges[e].blocks.end());

    return result;
}

std::vector<int> DS::face_vertices(int f) const {
    const Face& face = faces[f];
    std::vector<int> result;
    for (int v : face.in_vertices)
        result.push_back(real(v));
    for (int e : face.edges) {
        for (const Pave& p : edges[e].paves)
            result.push_back(real(p.vertex));
    }

    return result;
}

bool DS::face_bounded(int f, int b) const {
    const std::vector<int>& fe = faces[f].edges;
    if (blocks[b].common < 0)
        return blocks[b].edge >= 0 && std::find(fe.begin(), fe.end(), blocks[b].edge) != fe.end();

    for (int k : commons[blocks[b].common].blocks) {
        if (blocks[k].edge >= 0 && std::find(fe.begin(), fe.end(), blocks[k].edge) != fe.end())
            return true;
    }

    return false;
}

bool DS::face_has(int f, int b) const {
    if (face_bounded(f, b))
        return true;

    const int img = image(b);
    for (const std::vector<int>* list : {&faces[f].in_blocks, &faces[f].sc_blocks}) {
        for (int y : *list) {
            if (image(y) == img)
                return true;
        }
    }

    return false;
}

// ═══════════════════════════════════════════════════════════════════════════
// Pcurve projection and span utilities
// ═══════════════════════════════════════════════════════════════════════════

namespace {

/// Surface preimage evaluator supporting periodic and polar UV unwrapping.
struct PreimageSampler {
    const Curve* curve = nullptr; // 3D curve being projected.
    const Surface* surface = nullptr; // Target surface for UV preimages.
    const NurbsCurve* nurbs_curve = nullptr; // Optional direct NURBS curve pointer.
    const NurbsSurface* nurbs_surface = nullptr; // Optional direct NURBS surface pointer.
    std::array<double, 2> period{0.0, 0.0}; // Surface UV periods.
    bool turned = false; // True for surfaces with polar apex or pole singularities.

    /// Sample analytic or general surface UV preimage and flag polar singularity.
    Point analytic_raw(double t, bool& singular) const {
        const std::pair<double, double> uv = surface->closest_parameters(curve->point_at(t));
        const std::vector<Vector> d = surface->evaluate(uv.first, uv.second, 1);
        const double d1 = d[1].magnitude();
        const double d2 = d[2].magnitude();
        singular = std::min(d1, d2) <= 1e-9 * std::max(d1, d2) || (turned && d2 <= 1e-7);
        return Point(uv.first, uv.second, 0);
    }

    /// Shift UV preimage p onto the periodic sheet of neighbour, preserving pole angle.
    Point beside(Point p, bool singular, const Point& neighbour) const {
        for (int d = 0; d < 2; ++d) {
            if (singular && d == 0)
                p[d] = neighbour[d];
            else if (period[d] > 0.0)
                p[d] -= std::round((p[d] - neighbour[d]) / period[d]) * period[d];
        }

        return p;
    }

    /// Sample NURBS surface UV preimage shifted to optional neighbour sheet.
    Point nurbs_near(double t, const Point* neighbour) const {
        const Point pt = nurbs_curve->point_at(t);
        const std::pair<double, double> uv_pair = nurbs_surface->closest_parameters(pt);
        Point uv(uv_pair.first, uv_pair.second, 0);
        for (int d = 0; d < 2 && neighbour != nullptr; ++d) {
            if (period[d] > 0.0)
                uv[d] -= std::round((uv[d] - (*neighbour)[d]) / period[d]) * period[d];
        }

        return uv;
    }

    /// Evaluate unwrapped UV preimage at parameter t relative to neighbour.
    Point sample(double t, const Point& neighbour) const {
        if (nurbs_surface != nullptr)
            return nurbs_near(t, &neighbour);

        bool flat = false;
        const Point p = analytic_raw(t, flat);
        return beside(p, flat, neighbour);
    }
};

/// Adaptively interpolate 2D pcurve through surface UV preimages up to 1024 spans.
NurbsCurve fitted_pcurve(
    std::vector<Point> points,
    double t0,
    double t1,
    const Surface& surface,
    const PreimageSampler& sampler
) {
    std::vector<double> steps;
    for (size_t i = 0; i < points.size(); ++i)
        steps.push_back(static_cast<double>(i));

    bool final_pass = false;
    for (int round = 0; round <= 25; ++round) {
        NurbsCurve uv = NurbsCurve::create_interpolated(
            points,
            steps,
            false,
            CurveInterpStyle::Rhino
        );
        const size_t n = points.size() - 1;
        if (final_pass) {
            uv.set_domain(t0, t1);
            return uv;
        }

        std::vector<Point> middle;
        std::vector<bool> off;
        for (size_t i = 0; i < n; ++i) {
            const double s = 0.5 * (steps[i] + steps[i + 1]);
            middle.push_back(sampler.sample(t0 + (t1 - t0) * s / steps.back(), points[i]));
            const Point guess = uv.point_at(s);
            const Point mid_3d = surface.point_at(middle[i][0], middle[i][1]);
            const Point guess_3d = surface.point_at(guess[0], guess[1]);
            off.push_back(mid_3d.distance(guess_3d) > 1e-7);
        }

        const bool all_good = std::find(off.begin(), off.end(), true) == off.end();
        const bool last = n >= 512 || round == 24 || all_good;
        std::vector<Point> finer{points[0]};
        std::vector<double> finer_steps{steps[0]};
        for (size_t i = 0; i < n; ++i) {
            if (last || off[i]) {
                finer.push_back(middle[i]);
                finer_steps.push_back(0.5 * (steps[i] + steps[i + 1]));
            }
            finer.push_back(points[i + 1]);
            finer_steps.push_back(steps[i + 1]);
        }

        points = std::move(finer);
        steps = std::move(finer_steps);
        if (last)
            final_pass = true;
    }

    NurbsCurve fallback = NurbsCurve::create_interpolated(
        points,
        steps,
        false,
        CurveInterpStyle::Rhino
    );
    fallback.set_domain(t0, t1);
    return fallback;
}

/// Project planar circle or ellipse onto plane UV frame as exact 2D conic.
Curve project_planar_conic(
    const Curve& curve,
    double t0,
    double t1,
    const Surface& surface
) {
    const std::pair<double, double> uv = surface.closest_parameters(curve.origin());
    const Point center(uv.first, uv.second, 0);
    const Vector x(curve.x().dot(surface.x()), curve.x().dot(surface.y()), 0);
    const Vector y(curve.y().dot(surface.x()), curve.y().dot(surface.y()), 0);
    if (curve.kind() == Curve::Kind::Circle) {
        return Curve::circle(
            center,
            x,
            y,
            curve.radius(),
            t0,
            t1
        );
    }

    return Curve::ellipse(
        center,
        x,
        y,
        curve.radius(),
        curve.minor(),
        t0,
        t1
    );
}

/// Project curve interval [t0, t1] onto an analytic surface or from an analytic curve.
Curve project_true(
    const Curve& curve,
    double t0,
    double t1,
    const Surface& surface
) {
    const int n = 16;
    PreimageSampler sampler;
    sampler.curve = &curve;
    sampler.surface = &surface;
    sampler.period = surface_period(surface);
    const Surface::Kind s_kind = surface.kind();
    sampler.turned = s_kind >= Surface::Kind::Cone && s_kind <= Surface::Kind::Revolution;

    std::vector<Point> points;
    std::vector<bool> singular;
    for (int i = 0; i <= n; ++i) {
        bool flat = false;
        points.push_back(sampler.analytic_raw(t0 + (t1 - t0) * i / n, flat));
        singular.push_back(flat);
    }

    const auto first_reg = std::find(singular.begin(), singular.end(), false);
    const int regular = static_cast<int>(first_reg - singular.begin());
    for (int i = regular + 1; i <= n; ++i)
        points[i] = sampler.beside(points[i], singular[i], points[i - 1]);
    for (int i = std::min(regular, n) - 1; i >= 0; --i)
        points[i][0] = points[i + 1][0];

    double scale = 1.0;
    double bend = 0.0;
    for (const Point& p : points)
        scale = std::max({scale, std::abs(p[0]), std::abs(p[1])});
    for (int i = 0; i <= n; ++i) {
        for (int d = 0; d < 2; ++d) {
            const double linear = points[0][d] + (points[n][d] - points[0][d]) * i / n;
            bend = std::max(bend, std::abs(linear - points[i][d]));
        }
    }

    if (bend <= 1e-12 * scale && points[0].distance(points[n]) > 1e-12 * scale) {
        return Curve2d::line(
            points[0][0],
            points[0][1],
            points[n][0],
            points[n][1]
        );
    }

    const bool conic = curve.kind() == Curve::Kind::Circle || curve.kind() == Curve::Kind::Ellipse;
    const double normal_align = std::abs(curve.z().dot(surface.z()));
    const bool coplanar = s_kind == Surface::Kind::Plane && normal_align >= 1.0 - 1e-14;
    if (conic && coplanar && t0 < t1) {
        return project_planar_conic(
            curve,
            t0,
            t1,
            surface
        );
    }

    return fitted_pcurve(
        points,
        t0,
        t1,
        surface,
        sampler
    );
}

/// Exact affine projection of a NURBS curve onto a plane or flat bilinear patch.
NurbsCurve project_affine_nurbs(
    const NurbsCurve& curve,
    double t0,
    double t1,
    bool flat,
    const Surface& form,
    const Point& o,
    const Vector& a,
    const Vector& b
) {
    const double aa = a.dot(a);
    const double ab = a.dot(b);
    const double bb = b.dot(b);
    const double det = aa * bb - ab * ab;

    std::pair<double, double> u_dom{0.0, 1.0};
    std::pair<double, double> v_dom{0.0, 1.0};
    if (!flat) {
        u_dom = form.nurbs().domain(0);
        v_dom = form.nurbs().domain(1);
    }

    NurbsCurve uv = curve;
    const double d0 = curve.domain_start();
    const double d1 = curve.domain_end();
    const double snap = 1e-12 * (d1 - d0);
    if (std::min(t0, t1) > d0 + snap || std::max(t0, t1) < d1 - snap) {
        const double trim_lo = std::max(std::min(t0, t1), d0);
        const double trim_hi = std::min(std::max(t0, t1), d1);
        uv.trim(trim_lo, trim_hi);
    }
    if (t0 > t1)
        uv.reverse();

    for (int i = 0; i < uv.cv_count(); ++i) {
        const Point p = uv.get_cv(i);
        const Vector r(p[0] - o[0], p[1] - o[1], p[2] - o[2]);
        const double x = (bb * r.dot(a) - ab * r.dot(b)) / det;
        const double y = (aa * r.dot(b) - ab * r.dot(a)) / det;
        const double w = uv.weight(i);
        const double cu = (u_dom.first + x * (u_dom.second - u_dom.first)) * w;
        const double cv = (v_dom.first + y * (v_dom.second - v_dom.first)) * w;
        uv.set_cv_4d(
            i,
            cu,
            cv,
            0,
            w
        );
    }

    return uv;
}

/// Return canonical X axis orthogonal to direction d matching OCCT DirToAx2.
Vector canonical_axis(const Vector& d) {
    const double x = d[0];
    const double y = d[1];
    const double z = d[2];
    const double ax = std::abs(x);
    const double ay = std::abs(y);
    const double az = std::abs(z);

    Vector r(-y, x, 0);
    if (ax == 0.0 || (ax < ay && ax < az))
        r = Vector(0, -z, y);
    else if (ay == 0.0 || (ay < ax && ay < az))
        r = Vector(-z, 0, x);

    if (!r.normalize_self())
        return Vector(1, 0, 0);
    return r;
}

/// Affinely map parameter t from [a0, a1] onto [b0, b1].
double affine_map(
    double t,
    double a0,
    double a1,
    double b0,
    double b1
) {
    return b0 + (t - a0) / (a1 - a0) * (b1 - b0);
}

/// Build overall and per-Bezier-span grown control-hull boxes for NURBS curve nc.
void build_nurbs_span_boxes(
    const NurbsCurve& nc,
    double pad,
    Box& total,
    std::vector<Box>& spans
) {
    const int ord = nc.order();
    const int n = nc.cv_count();
    const int ns = n - ord + 1;
    spans.resize(ns);
    for (int i = 0; i < n; ++i) {
        const Point p = nc.get_cv(i);
        total.add(p, pad);
        const int s0 = std::max(0, i - ord + 1);
        const int s1 = std::min(ns - 1, i);
        for (int s = s0; s <= s1; ++s)
            spans[s].add(p, pad);
    }
}

/// Append angle wrapped modulo 2*pi into [a, b] when it lands inside the interval.
void push_wrapped_angle(
    std::vector<double>& list,
    double a,
    double b,
    double ang
) {
    const double two_pi = 2.0 * std::numbers::pi;
    const double shifted = a + std::fmod(std::fmod(ang - a, two_pi) + two_pi, two_pi);
    if (shifted <= b)
        list.push_back(shifted);
}

/// Expand out with exact bounding box of sphere or torus over candidate u samples and v range.
void expand_sphere_or_torus_box(
    const Surface& s,
    const std::vector<double>& us,
    double v_lo,
    double v_hi,
    double grow,
    Box& out
) {
    const Vector sx = s.x();
    const Vector sy = s.y();
    const Vector sz = s.z();
    std::array<double, 3> w_lo{1e300, 1e300, 1e300};
    std::array<double, 3> w_hi{-1e300, -1e300, -1e300};
    for (double u : us) {
        const Vector w = sx * std::cos(u) + sy * std::sin(u);
        for (int d = 0; d < 3; ++d) {
            w_lo[d] = std::min(w_lo[d], w[d]);
            w_hi[d] = std::max(w_hi[d], w[d]);
        }
    }

    const Point o = s.origin();
    double major = 0.0;
    double minor = s.radius();
    if (s.kind() == Surface::Kind::Torus) {
        major = s.radius();
        minor = s.minor();
    }

    Point p_lo(1e300, 1e300, 1e300);
    Point p_hi(-1e300, -1e300, -1e300);
    for (int d = 0; d < 3; ++d) {
        for (double c : {w_lo[d], w_hi[d]}) {
            std::vector<double> vs = {v_lo, v_hi};
            if (std::hypot(c, sz[d]) > 1e-15) {
                const double ang = std::atan2(sz[d], c);
                push_wrapped_angle(
                    vs,
                    v_lo,
                    v_hi,
                    ang
                );
                push_wrapped_angle(
                    vs,
                    v_lo,
                    v_hi,
                    ang + std::numbers::pi
                );
            }
            for (double v : vs) {
                const double ring = c * std::cos(v) + sz[d] * std::sin(v);
                const double val = o[d] + major * c + minor * ring;
                p_lo[d] = std::min(p_lo[d], val);
                p_hi[d] = std::max(p_hi[d], val);
            }
        }
    }

    out.add(p_lo, grow);
    out.add(p_hi, grow);
}

}

bool conic_origin(
    const Point& o,
    Vector n,
    int kind,
    const Point& c,
    const Vector& axis,
    double size,
    const Point& fallback,
    Point& origin
) {
    if (!n.normalize_self())
        return false;

    Vector x;
    Point center;
    double radius = 0.0;
    if (kind == 2) {
        const double d = Vector(c[0] - o[0], c[1] - o[1], c[2] - o[2]).dot(n);
        center = Point(c[0] - n[0] * d, c[1] - n[1] * d, c[2] - n[2] * d);
        radius = std::sqrt(std::max(size * size - d * d, 0.0));
        x = canonical_axis(n);
    } else if (kind == 3 || kind == 4) {
        const double cosine = axis.dot(n);
        if (std::abs(cosine) < 1e-9)
            return false;

        const double k = Vector(o[0] - c[0], o[1] - c[1], o[2] - c[2]).dot(n) / cosine;
        center = Point(c[0] + axis[0] * k, c[1] + axis[1] * k, c[2] + axis[2] * k);
        if (axis.cross(n).magnitude() < 1e-9) {
            radius = center.distance(fallback);
            x = canonical_axis(axis);
        } else if (kind == 3) {
            radius = size / std::abs(cosine);
            x = axis - n * cosine;
            if (!x.normalize_self())
                return false;
        } else {
            return false;
        }
    } else {
        return false;
    }

    origin = Point(center[0] + x[0] * radius, center[1] + x[1] * radius, center[2] + x[2] * radius);
    return true;
}

bool affine_patch(
    const NurbsSurface& surface,
    Point& origin,
    Vector& a,
    Vector& b
) {
    const bool bilinear = surface.degree(0) == 1 && surface.degree(1) == 1 &&
        surface.cv_count(0) == 2 && surface.cv_count(1) == 2;
    if (!bilinear || surface.is_rational())
        return false;

    origin = surface.get_cv(0, 0);
    const Point pu = surface.get_cv(1, 0);
    const Point pv = surface.get_cv(0, 1);
    const Point q = surface.get_cv(1, 1);
    a = Vector(pu[0] - origin[0], pu[1] - origin[1], pu[2] - origin[2]);
    b = Vector(pv[0] - origin[0], pv[1] - origin[1], pv[2] - origin[2]);
    const Point corner(origin[0] + a[0] + b[0], origin[1] + a[1] + b[1], origin[2] + a[2] + b[2]);
    const double gap = corner.distance(q);
    return gap <= 1e-12 * std::sqrt(a.dot(a) + b.dot(b)) && a.cross(b).magnitude() > 0;
}

Curve project(
    const Curve& whole,
    double t0,
    double t1,
    const Surface& form
) {
    const bool flat = form.kind() == Surface::Kind::Plane;
    if (whole.kind() != Curve::Kind::Nurbs || (form.kind() != Surface::Kind::Nurbs && !flat)) {
        return project_true(
            whole,
            t0,
            t1,
            form
        );
    }

    const NurbsCurve& curve = whole.nurbs();
    Point o = form.origin();
    Vector a = form.x();
    Vector b = form.y();
    if (flat || affine_patch(
            form.nurbs(),
            o,
            a,
            b
        )) {
        return project_affine_nurbs(
            curve,
            t0,
            t1,
            flat,
            form,
            o,
            a,
            b
        );
    }

    PreimageSampler sampler;
    sampler.surface = &form;
    sampler.nurbs_curve = &curve;
    sampler.nurbs_surface = &form.nurbs();
    sampler.period = surface_period(*sampler.nurbs_surface);

    std::vector<Point> points;
    const int n = 16;
    for (int i = 0; i <= n; ++i) {
        const Point* prev = nullptr;
        if (!points.empty())
            prev = &points.back();
        points.push_back(sampler.nurbs_near(t0 + (t1 - t0) * i / n, prev));
    }

    return fitted_pcurve(
        points,
        t0,
        t1,
        form,
        sampler
    );
}

Span ranged(
    const std::shared_ptr<const Curve>& pcurve,
    std::pair<double, double> domain,
    double t0,
    double t1
) {
    const std::pair<double, double> p_dom = pcurve->domain();
    const double u0 = affine_map(
        t0,
        domain.first,
        domain.second,
        p_dom.first,
        p_dom.second
    );
    const double u1 = affine_map(
        t1,
        domain.first,
        domain.second,
        p_dom.first,
        p_dom.second
    );
    return {pcurve, u0, u1, {}};
}

Span borrowed(const Curve& curve, double t0, double t1) {
    return {std::shared_ptr<const Curve>(std::shared_ptr<const Curve>(), &curve), t0, t1, {}};
}

Span pcurve_span(
    const BRep& brep,
    int edge,
    int face,
    BRepOrientation orientation
) {
    const BRepCurveOnSurface* use = brep.find_pcurve(edge, brep.m_faces[face].surface_index);
    if (!use)
        return {};

    const std::pair<double, double> range = brep.pcurve_range(*use, use->use_second(orientation));
    return borrowed(brep.m_curves_2d[use->index_for(orientation)], range.first, range.second);
}

Span edge_span(const BRep& brep, int edge) {
    const std::pair<double, double> range = brep.edge_range(edge);
    return borrowed(brep.m_curves_3d[brep.m_edges[edge].curve_3d_index], range.first, range.second);
}

Span owned(Curve curve) {
    const std::shared_ptr<const Curve> shared = std::make_shared<const Curve>(std::move(curve));
    return {shared, shared->domain().first, shared->domain().second, {}};
}

Point Span::at(double s) const {
    const std::pair<double, double> dom = curve->domain();
    const double t = t0 + s * (t1 - t0);
    double eval_t = t;
    if (curve->kind() == Curve::Kind::Nurbs)
        eval_t = std::clamp(t, dom.first, dom.second);

    Point p = curve->point_at(eval_t);
    p[0] += shift[0];
    p[1] += shift[1];
    return p;
}

Curve Span::copy() const {
    const std::pair<double, double> dom = curve->domain();
    const double lo = std::max(std::min(t0, t1), dom.first);
    const double hi = std::min(std::max(t0, t1), dom.second);
    if (curve->kind() != Curve::Kind::Nurbs) {
        Curve2d piece(*curve);
        piece.set_domain(std::min(t0, t1), std::max(t0, t1));
        if (t0 > t1)
            piece.reverse();
        if (shift[0] != 0.0 || shift[1] != 0.0)
            return piece.shifted(shift[0], shift[1]);
        return piece;
    }

    NurbsCurve piece = curve->nurbs();
    const double snap = 1e-12 * std::max(1.0, std::abs(dom.second - dom.first));
    if (lo > dom.first + snap || hi < dom.second - snap)
        piece.trim(lo, hi);
    if (t0 > t1)
        piece.reverse();

    if (shift[0] != 0.0 || shift[1] != 0.0) {
        for (int i = 0; i < piece.cv_count(); ++i) {
            double x = 0.0;
            double y = 0.0;
            double z = 0.0;
            double w = 0.0;
            piece.get_cv_4d(
                i,
                x,
                y,
                z,
                w
            );
            piece.set_cv_4d(
                i,
                x + shift[0] * w,
                y + shift[1] * w,
                z,
                w
            );
        }
    }

    return piece;
}

std::array<double, 2> surface_period(const Surface& s) {
    if (s.kind() == Surface::Kind::Nurbs)
        return surface_period(s.nurbs());

    std::array<double, 2> p{s.period(0), s.period(1)};
    const bool nurbs_profile = s.profile().kind() == Curve::Kind::Nurbs;
    if (s.kind() == Surface::Kind::Extrusion && p[0] == 0.0 && nurbs_profile)
        p[0] = surface_period(s.nurbs())[0];
    if (s.kind() == Surface::Kind::Revolution && p[1] == 0.0 && nurbs_profile)
        p[1] = surface_period(s.nurbs())[1];

    return p;
}

Span DS::edge_pcurve(
    const Edge& e,
    int local_face,
    BRepOrientation orientation,
    double t0,
    double t1
) const {
    const Span whole = pcurve_span(
        brep(e.operand),
        e.local,
        local_face,
        orientation
    );
    const double u0 = affine_map(
        t0,
        e.t0,
        e.t1,
        whole.t0,
        whole.t1
    );
    const double u1 = affine_map(
        t1,
        e.t0,
        e.t1,
        whole.t0,
        whole.t1
    );
    return {whole.curve, u0, u1, {}};
}

bool nurbs_spans_overlap(const NurbsCurve& na, const NurbsCurve& nb, double gap) {
    const int oa = na.order();
    const int ca = na.cv_count();
    const int ob = nb.order();
    const int cb = nb.cv_count();
    if (oa < 2 || ca < oa || ob < 2 || cb < ob)
        return true;

    for (int i = 0; i < ca; ++i) {
        if (!(na.weight(i) > 0.0))
            return true;
    }
    for (int i = 0; i < cb; ++i) {
        if (!(nb.weight(i) > 0.0))
            return true;
    }

    Box ta;
    Box tb;
    std::vector<Box> sa;
    std::vector<Box> sb;
    build_nurbs_span_boxes(
        na,
        gap,
        ta,
        sa
    );
    build_nurbs_span_boxes(
        nb,
        0.0,
        tb,
        sb
    );
    if (!ta.overlaps(tb))
        return false;

    for (const Box& xa : sa) {
        for (const Box& xb : sb) {
            if (xa.overlaps(xb))
                return true;
        }
    }

    return false;
}

bool analytic_surface_box(
    const Surface& s,
    const std::array<double, 4>& uv_box,
    double grow,
    Box& out
) {
    const Surface::Kind kind = s.kind();
    const bool quadric = kind == Surface::Kind::Plane || kind == Surface::Kind::Cylinder ||
        kind == Surface::Kind::Cone;
    const bool round = kind == Surface::Kind::Sphere || kind == Surface::Kind::Torus;
    if (!quadric && !round)
        return false;

    const std::array<double, 2> lo{uv_box[0], uv_box[2]};
    const std::array<double, 2> hi{uv_box[1], uv_box[3]};
    if (kind == Surface::Kind::Plane) {
        for (double u : {lo[0], hi[0]}) {
            for (double v : {lo[1], hi[1]})
                out.add(s.point_at(u, v), grow);
        }
        return true;
    }

    std::vector<double> us = {lo[0], hi[0]};
    const Vector sx = s.x();
    const Vector sy = s.y();
    for (int d = 0; d < 3; ++d) {
        if (std::hypot(sx[d], sy[d]) > 1e-15) {
            const double ang = std::atan2(sy[d], sx[d]);
            push_wrapped_angle(
                us,
                lo[0],
                hi[0],
                ang
            );
            push_wrapped_angle(
                us,
                lo[0],
                hi[0],
                ang + std::numbers::pi
            );
        }
    }

    if (kind == Surface::Kind::Cylinder || kind == Surface::Kind::Cone) {
        for (double u : us) {
            for (double v : {lo[1], hi[1]})
                out.add(s.point_at(u, v), grow);
        }
        return true;
    }

    expand_sphere_or_torus_box(
        s,
        us,
        lo[1],
        hi[1],
        grow,
        out
    );
    return true;
}

}
