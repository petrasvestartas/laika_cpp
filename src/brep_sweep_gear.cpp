#include "bop.h"
#include "brep_make.h"
#include "brep_sweep.h"
#include "nurbs_hermite.h"
#include "primitives.h"
#include "xform.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <map>
#include <numbers>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace laika_cpp::brep_sweep::gear_impl {
namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Planar 2D vector arithmetic and polygon signed depth
// ═══════════════════════════════════════════════════════════════════════════

/// Throws a runtime error with `why` when `ok` is false.
void need(bool ok, std::string_view why) {
    if (!ok)
        throw std::runtime_error(std::string(why));
}

/// Returns the component-wise sum of two 2D points.
std::array<double, 2> add2(const std::array<double, 2>& a, const std::array<double, 2>& b) {
    return {a[0] + b[0], a[1] + b[1]};
}

/// Returns the component-wise difference `a - b` of two 2D points.
std::array<double, 2> sub2(const std::array<double, 2>& a, const std::array<double, 2>& b) {
    return {a[0] - b[0], a[1] - b[1]};
}

/// Returns a 2D vector scaled by scalar `s`.
std::array<double, 2> mul2(const std::array<double, 2>& a, double s) {
    return {a[0] * s, a[1] * s};
}

/// Returns the 2D dot product of `a` and `b`.
double dot(const std::array<double, 2>& a, const std::array<double, 2>& b) {
    return a[0] * b[0] + a[1] * b[1];
}

/// Returns the 2D cross determinant `a[0]*b[1] - a[1]*b[0]`.
double det(const std::array<double, 2>& a, const std::array<double, 2>& b) {
    return a[0] * b[1] - a[1] * b[0];
}

/// Returns the Euclidean norm of a 2D vector.
double length(const std::array<double, 2>& a) {
    return std::sqrt(dot(a, a));
}

/// Returns the signed distance of `p` inside polygon `v[0..n-1]` (negative outside).
double depth(const std::array<double, 2>* v, int n, const std::array<double, 2>& p) {
    double d2 = 1e300;
    bool in = false;
    for (int i = 0, j = n - 1; i < n; j = i++) {
        const std::array<double, 2> e = sub2(v[i], v[j]);
        const std::array<double, 2> w = sub2(p, v[j]);
        const double ee = dot(e, e);
        double t = 0.0;
        if (ee > 0.0)
            t = std::clamp(dot(w, e) / ee, 0.0, 1.0);
        const std::array<double, 2> r = sub2(w, mul2(e, t));
        d2 = std::min(d2, dot(r, r));
        if ((v[i][1] > p[1]) != (v[j][1] > p[1])) {
            if (p[0] < v[j][0] + e[0] * (p[1] - v[j][1]) / e[1])
                in = !in;
        }
    }
    if (in)
        return std::sqrt(d2);
    return -std::sqrt(d2);
}

/// Hashes integer 2D grid coordinates `(i, j)` into a 64-bit bucket key.
long long grid_key(long long i, long long j) {
    return i * 2000003LL + j;
}

// ═══════════════════════════════════════════════════════════════════════════
// Swept 2D polygon region boundary arrangement
// ═══════════════════════════════════════════════════════════════════════════

/// Candidate boundary curve of a swept 2D polygon (corner path, end edge, or side envelope).
struct Arc {
    int kind = 0;                     // 0 = corner path, 1 = straight segment, 2 = side envelope
    int index = 0;                    // Corner or side index for kinds 0 and 2
    std::array<double, 2> seg_a{};    // Segment start for kind 1
    std::array<double, 2> seg_b{};    // Segment end for kind 1
    double a = 0.0;                   // Parameter domain start
    double b = 1.0;                   // Parameter domain end
    bool straight = false;            // True for straight end-position segments
    std::vector<double> cuts;         // Parameter split points along the arc
    std::vector<double> joins;        // Tangential envelope-to-corner join parameters
};

/// Oriented sub-interval `[a, b]` of an `Arc` keeping the swept region on its left.
struct Piece {
    int arc = -1;   // Parent `Arc` index
    double a = 0.0; // Start parameter on parent arc
    double b = 0.0; // End parameter on parent arc
};

/// Discretized chord segment used for spatial-hash arc intersection detection.
struct ArcSegment {
    int arc = -1;                // Parent `Arc` index
    int index = 0;               // Sub-segment index along parent arc
    std::array<double, 2> p{};   // Chord start point
    std::array<double, 2> q{};   // Chord end point
    double s0 = 0.0;             // Start parameter on parent arc
    double s1 = 0.0;             // End parameter on parent arc
};

/// Computes the planar or gnomonic-projected 2D region swept by a moving polygon.
struct Region {
    const std::function<Xform(double)>* motion = nullptr; // Rigid 3D motion callback
    bool projective = false;                              // True for spherical gnomonic projection
    Point origin;                                         // Planar section origin
    Vector ex;                                            // Planar X or gnomonic E1 axis
    Vector ey;                                            // Planar Y or gnomonic E2 axis
    Vector g_axis;                                        // Gnomonic central projection axis
    const std::vector<Point>* prism_pts = nullptr;        // Planar polygon corners
    const std::vector<Vector>* cone_rays = nullptr;       // Spherical section corner unit rays
    int n = 0;                                            // Number of polygon corners
    int samples = 4096;                                   // Uniform time sample count
    double t0 = 0.0;                                      // Motion start time
    double t1 = 1.0;                                      // Motion end time
    double scale = 1.0;                                   // Bounding-box diagonal of swept table
    double stride = 0.0;                                  // Twice maximum per-step corner travel
    double h = 0.0;                                       // Finite-difference time step
    std::vector<std::array<double, 2>> table;             // Pre-sampled polygon corner table
    std::vector<std::array<double, 4>> poly_boxes;        // AABB {x0, y0, x1, y1} per sample
    std::vector<std::array<double, 4>> block_boxes;       // AABB per 64-sample block
    std::vector<Arc> arcs;                                // Candidate boundary arcs
    std::vector<std::vector<Piece>> loops;                // Extracted outer and hole boundary loops
    mutable std::vector<double> g;                        // Scratch depth buffer per time sample
    mutable std::vector<int> sample_mark;                 // Generation stamp per time sample
    mutable int mark_id = 0;                              // Active query generation id
    mutable int last_hit = 0;                             // Last sample index achieving > stop
    mutable std::vector<std::array<double, 2>> scratch;   // Scratch polygon corner buffer

    /// Evaluates the moved 2D polygon corners at parameter `t`.
    void shape(double t, std::vector<std::array<double, 2>>& v) const {
        const Xform m = (*motion)(t);
        if (!projective) {
            v.resize(prism_pts->size());
            for (size_t i = 0; i < prism_pts->size(); ++i) {
                const Vector d = m.transform_point((*prism_pts)[i]) - origin;
                v[i] = {d.dot(ex), d.dot(ey)};
            }
            return;
        }
        v.resize(cone_rays->size());
        for (size_t i = 0; i < cone_rays->size(); ++i) {
            const Vector r = m.transform_vector((*cone_rays)[i]);
            const double rg = r.dot(g_axis);
            need(
                rg > 0.2,
                "A pointed solid turns too far about its point for one map of the sphere"
            );
            v[i] = {r.dot(ex) / rg, r.dot(ey) / rg};
        }
    }

    /// Evaluates candidate boundary arc `arc` at parameter `s`.
    std::array<double, 2> arc_at(const Arc& arc, double s) const {
        if (arc.kind == 1)
            return add2(arc.seg_a, mul2(sub2(arc.seg_b, arc.seg_a), s));
        if (arc.kind == 0) {
            std::vector<std::array<double, 2>> poly;
            shape(s, poly);
            return poly[arc.index];
        }
        double f = 0.0;
        std::array<double, 2> p{};
        need(touch(
            arc.index,
            s,
            f,
            p
        ), "A side of a moving polygon stops turning on its envelope");
        return p;
    }

    /// Returns the `k`-th uniform time sample in `[t0, t1]`.
    double time(int k) const {
        return t0 + (t1 - t0) * k / samples;
    }

    /// Evaluates signed polygon depth of `p` at time `t`.
    double depth_at(double t, const std::array<double, 2>& p) const {
        shape(t, scratch);
        return depth(scratch.data(), n, p);
    }

    /// Returns Euclidean distance of `p` outside `box` `{x0, y0, x1, y1}`, or `0` inside.
    static double box_gap(const std::array<double, 4>& box, const std::array<double, 2>& p) {
        double dx = 0.0;
        if (p[0] < box[0])
            dx = box[0] - p[0];
        else if (p[0] > box[2])
            dx = p[0] - box[2];
        double dy = 0.0;
        if (p[1] < box[1])
            dy = box[1] - p[1];
        else if (p[1] > box[3])
            dy = p[1] - box[3];
        return std::hypot(dx, dy);
    }

    /// Evaluates and memoizes polygon depth of `p` at sample `k` for the active query.
    double sample_depth(int k, const std::array<double, 2>& p) const {
        const size_t uk = static_cast<size_t>(k);
        if (sample_mark[uk] != mark_id) {
            g[uk] = depth(&table[uk * static_cast<size_t>(n)], n, p);
            sample_mark[uk] = mark_id;
        }
        return g[uk];
    }

    /// Refines golden-section maximum of `depth_at` over `[lo, hi]`, stopping past `stop`.
    double refine_depth_peak(
        const std::array<double, 2>& p,
        double lo,
        double hi,
        double stop
    ) const {
        constexpr double ratio = 0.6180339887498949;
        double x1 = hi - ratio * (hi - lo);
        double x2 = lo + ratio * (hi - lo);
        double f1 = depth_at(x1, p);
        double f2 = depth_at(x2, p);
        for (int i = 0; i < 60 && hi - lo > 1e-14 * (t1 - t0); ++i) {
            if (f1 > f2) {
                hi = x2;
                x2 = x1;
                f2 = f1;
                x1 = hi - ratio * (hi - lo);
                f1 = depth_at(x1, p);
            } else {
                lo = x1;
                x1 = x2;
                f1 = f2;
                x2 = lo + ratio * (hi - lo);
                f2 = depth_at(x2, p);
            }
            if (std::max(f1, f2) > stop)
                return std::max(f1, f2);
        }
        return std::max(f1, f2);
    }

    /// Returns the maximum signed polygon depth of `p` over `[t0, t1]`, stopping past `stop`.
    double deepest(const std::array<double, 2>& p, double stop) const {
        g.resize(static_cast<size_t>(samples + 1));
        sample_mark.resize(static_cast<size_t>(samples + 1), 0);
        ++mark_id;
        double best = sample_depth(last_hit, p);
        if (best > stop)
            return best;

        std::vector<int> peaks;
        const int n_blk = static_cast<int>(block_boxes.size());
        for (int b = 0; b < n_blk; ++b) {
            if (stop >= 0.0 && box_gap(block_boxes[static_cast<size_t>(b)], p) > stride)
                continue;
            const int k0 = b * 64;
            const int k1 = std::min(samples, k0 + 63);
            for (int k = k0; k <= k1; ++k) {
                if (stop >= 0.0 && box_gap(poly_boxes[static_cast<size_t>(k)], p) > stride)
                    continue;
                const double gk = sample_depth(k, p);
                if (gk > stop) {
                    last_hit = k;
                    return gk;
                }
                best = std::max(best, gk);
                if (gk >= -stride)
                    peaks.push_back(k);
            }
        }
        for (int k : peaks) {
            const double gk = g[static_cast<size_t>(k)];
            if ((k > 0 && sample_depth(k - 1, p) > gk) ||
                (k < samples && sample_depth(k + 1, p) > gk))
                continue;
            const double pk = refine_depth_peak(
                p,
                time(std::max(k - 1, 0)),
                time(std::min(k + 1, samples)),
                stop
            );
            if (pk > stop) {
                last_hit = k;
                return pk;
            }
            best = std::max(best, pk);
        }
        return best;
    }

    /// Computes polygon corner positions `v` and 6-point central velocities `dv` at `t`.
    void rate(
        double t,
        std::vector<std::array<double, 2>>& v,
        std::vector<std::array<double, 2>>& dv
    ) const {
        std::vector<std::array<double, 2>> s;
        dv.assign(n, std::array<double, 2>{});
        const std::array<double, 3> c{45.0 / 60.0, -9.0 / 60.0, 1.0 / 60.0};
        for (int k = 1; k <= 3; ++k) {
            for (double side : {1.0, -1.0}) {
                shape(t + side * k * h, s);
                for (int i = 0; i < n; ++i)
                    dv[i] = add2(dv[i], mul2(s[i], side * c[k - 1] / h));
            }
        }
        shape(t, v);
    }

    /// Computes the envelope contact fraction and point along side `i` at time `t`.
    bool touch(
        int i,
        double t,
        double& fraction,
        std::array<double, 2>& p
    ) const {
        std::vector<std::array<double, 2>> v;
        std::vector<std::array<double, 2>> dv;
        rate(t, v, dv);
        const int j = (i + 1) % n;
        const std::array<double, 2> e = sub2(v[j], v[i]);
        const std::array<double, 2> de = sub2(dv[j], dv[i]);
        const double turning = det(e, de);
        if (std::abs(turning) * (t1 - t0) < 1e-10 * dot(e, e))
            return false;
        fraction = -det(e, dv[i]) / turning;
        p = add2(v[i], mul2(e, fraction));
        return true;
    }

    /// Tests whether side `i` touches its envelope within `[0, 1]` at time `t`.
    bool touches(int i, double t) const {
        double f = 0.0;
        std::array<double, 2> p{};
        return touch(
            i,
            t,
            f,
            p
        ) && f >= 0.0 && f <= 1.0;
    }

    /// Bisects the time between `out` and `in` where side `i` enters or leaves `[0, 1]`.
    double bisect_touch_edge(int i, double out, double in) const {
        for (int it = 0; it < 60; ++it) {
            const double mid = 0.5 * (out + in);
            if (touches(i, mid))
                in = mid;
            else
                out = mid;
        }
        return in;
    }

    /// Return whether the first and last sampled polygon poses share the same edge set.
    bool end_polygons_match(
        const std::array<double, 2>* first,
        const std::array<double, 2>* last
    ) const {
        const double tol_s = 1e-9 * scale;
        for (int i = 0; i < n; ++i) {
            bool found = false;
            for (int k = 0; k < n && !found; ++k) {
                const std::array<double, 2>& a = first[k];
                const std::array<double, 2>& b = first[(k + 1) % n];
                const std::array<double, 2>& c = last[i];
                const std::array<double, 2>& d = last[(i + 1) % n];
                const bool same = length(sub2(a, c)) < tol_s && length(sub2(b, d)) < tol_s;
                const bool rev = length(sub2(a, d)) < tol_s && length(sub2(b, c)) < tol_s;
                found = same || rev;
            }
            if (!found)
                return false;
        }
        return true;
    }

    /// Pre-samples the moving polygon table and adds corner-path and end-polygon arcs.
    bool init_table_and_base_arcs() {
        std::vector<std::array<double, 2>> v;
        table.resize(static_cast<size_t>(samples + 1) * n);
        poly_boxes.resize(static_cast<size_t>(samples + 1));
        const int n_blk = samples / 64 + 1;
        block_boxes.assign(static_cast<size_t>(n_blk), {1e300, 1e300, -1e300, -1e300});
        std::array<double, 2> low{1e300, 1e300};
        std::array<double, 2> high{-1e300, -1e300};
        for (int k = 0; k <= samples; ++k) {
            shape(time(k), v);
            need(static_cast<int>(v.size()) == n, "A moving polygon changed its number of corners");
            std::array<double, 4> pbox{1e300, 1e300, -1e300, -1e300};
            for (int i = 0; i < n; ++i) {
                table[static_cast<size_t>(k) * n + i] = v[i];
                pbox[0] = std::min(pbox[0], v[i][0]);
                pbox[1] = std::min(pbox[1], v[i][1]);
                pbox[2] = std::max(pbox[2], v[i][0]);
                pbox[3] = std::max(pbox[3], v[i][1]);
                if (k > 0) {
                    const std::array<double, 2>& prev = table[static_cast<size_t>(k - 1) * n + i];
                    stride = std::max(stride, length(sub2(v[i], prev)));
                }
            }
            poly_boxes[static_cast<size_t>(k)] = pbox;
            std::array<double, 4>& bbox = block_boxes[static_cast<size_t>(k / 64)];
            bbox[0] = std::min(bbox[0], pbox[0]);
            bbox[1] = std::min(bbox[1], pbox[1]);
            bbox[2] = std::max(bbox[2], pbox[2]);
            bbox[3] = std::max(bbox[3], pbox[3]);
            low = {std::min(low[0], pbox[0]), std::min(low[1], pbox[1])};
            high = {std::max(high[0], pbox[2]), std::max(high[1], pbox[3])};
        }
        scale = length(sub2(high, low));
        stride *= 2.0;
        h = (t1 - t0) / 2000.0;
        need(scale > 0.0, "A moving polygon has no size");
        for (int i = 0; i < n; ++i)
            arcs.push_back({0, i, {}, {}, t0, t1, false, {}, {}});
        const std::array<double, 2>* first = &table[0];
        const std::array<double, 2>* last = &table[static_cast<size_t>(samples) * n];
        const bool closed = end_polygons_match(first, last);
        if (!closed) {
            for (const std::array<double, 2>* end : {first, last}) {
                for (int i = 0; i < n; ++i)
                    arcs.push_back({1, 0, end[i], end[(i + 1) % n], 0.0, 1.0, true, {}, {}});
            }
        }
        return closed;
    }

    /// Precomputes envelope contact fractions `all_at[i][k]` across all sides and samples.
    void sample_all_side_touches(std::vector<std::vector<double>>& all_at) const {
        all_at.assign(static_cast<size_t>(n), std::vector<double>(samples + 1, -1.0));
        std::vector<std::array<double, 2>> s;
        std::vector<std::array<double, 2>> dv;
        const std::array<double, 3> c{45.0 / 60.0, -9.0 / 60.0, 1.0 / 60.0};
        for (int k = 0; k <= samples; ++k) {
            const double tk = time(k);
            dv.assign(static_cast<size_t>(n), std::array<double, 2>{});
            for (int m = 1; m <= 3; ++m) {
                for (double side : {1.0, -1.0}) {
                    shape(tk + side * m * h, s);
                    for (int i = 0; i < n; ++i)
                        dv[i] = add2(dv[i], mul2(s[i], side * c[m - 1] / h));
                }
            }
            const std::array<double, 2>* vk = &table[static_cast<size_t>(k) * n];
            for (int i = 0; i < n; ++i) {
                const int j = (i + 1) % n;
                const std::array<double, 2> e = sub2(vk[j], vk[i]);
                const std::array<double, 2> de = sub2(dv[j], dv[i]);
                const double turning = det(e, de);
                if (std::abs(turning) * (t1 - t0) < 1e-10 * dot(e, e))
                    continue;
                const double frac = -det(e, dv[i]) / turning;
                if (frac >= 0.0 && frac <= 1.0)
                    all_at[static_cast<size_t>(i)][static_cast<size_t>(k)] = frac;
            }
        }
    }

    /// Detects active side-envelope intervals and appends side-envelope arcs.
    void add_side_envelope_arcs(bool closed) {
        std::vector<std::vector<double>> all_at;
        sample_all_side_touches(all_at);
        for (int i = 0; i < n; ++i) {
            const std::vector<double>& at = all_at[static_cast<size_t>(i)];
            for (int k = 0; k <= samples; ++k) {
                if (at[k] < 0.0 || (k > 0 && at[k - 1] >= 0.0))
                    continue;
                int e = k;
                double inside = std::min(at[k], 1.0 - at[k]);
                while (e < samples && at[e + 1] >= 0.0) {
                    ++e;
                    inside = std::max(inside, std::min(at[e], 1.0 - at[e]));
                }
                if (inside < 1e-7)
                    continue;
                double a = t0;
                if (k > 0)
                    a = bisect_touch_edge(i, time(k - 1), time(k));
                double b = t1;
                if (e < samples)
                    b = bisect_touch_edge(i, time(e + 1), time(e));
                for (double end : {a, b}) {
                    double f = 0.0;
                    std::array<double, 2> p{};
                    if (!touch(
                        i,
                        end,
                        f,
                        p
                    ))
                        continue;
                    if (f < 1e-6)
                        arcs[i].cuts.push_back(end);
                    if (f > 1.0 - 1e-6)
                        arcs[(i + 1) % n].cuts.push_back(end);
                    if (!closed && (end == t0 || end == t1)) {
                        int offset = n;
                        if (end == t0)
                            offset = 0;
                        arcs[n + offset + i].cuts.push_back(std::clamp(f, 0.0, 1.0));
                    }
                }
                arcs.push_back({2, i, {}, {}, a, b, false, {}, {}});
            }
        }
    }

    /// Builds all candidate boundary arcs, splits intersections, and extracts loops.
    void build() {
        const bool closed = init_table_and_base_arcs();
        add_side_envelope_arcs(closed);
        for (Arc& a : arcs) {
            a.joins = a.cuts;
            a.joins.push_back(a.a);
            a.joins.push_back(a.b);
        }
        cross();
        choose();
    }

    /// Returns the finite-difference derivative step along arc `a`.
    double step(const Arc& a) const {
        if (a.straight)
            return 1e-6;
        return 1e-6 * (t1 - t0);
    }

    /// Discretizes all candidate arcs into chords and bins them into a uniform spatial grid.
    void build_segment_grid(
        std::vector<ArcSegment>& segments,
        std::unordered_map<long long, std::vector<int>>& grid
    ) const {
        for (int r = 0; r < static_cast<int>(arcs.size()); ++r) {
            const Arc& a = arcs[r];
            int m = 1;
            if (!a.straight)
                m = std::max(8, static_cast<int>(std::ceil((a.b - a.a) / (t1 - t0) * samples)));
            std::array<double, 2> p = arc_at(a, a.a);
            for (int k = 0; k < m; ++k) {
                const double s0 = a.a + (a.b - a.a) * k / m;
                const double s1 = a.a + (a.b - a.a) * (k + 1) / m;
                const std::array<double, 2> q = arc_at(a, s1);
                if (length(sub2(q, p)) > 1e-13 * scale)
                    segments.push_back({r, k, p, q, s0, s1});
                p = q;
            }
        }
        const double cell = scale / 1024.0;
        for (int s = 0; s < static_cast<int>(segments.size()); ++s) {
            const ArcSegment& seg = segments[s];
            const double x_min = std::min(seg.p[0], seg.q[0]);
            const double x_max = std::max(seg.p[0], seg.q[0]);
            const double y_min = std::min(seg.p[1], seg.q[1]);
            const double y_max = std::max(seg.p[1], seg.q[1]);
            const long long i0 = static_cast<long long>(std::floor(x_min / cell));
            const long long i1 = static_cast<long long>(std::floor(x_max / cell));
            const long long j0 = static_cast<long long>(std::floor(y_min / cell));
            const long long j1 = static_cast<long long>(std::floor(y_max / cell));
            for (long long i = i0; i <= i1; ++i) {
                for (long long j = j0; j <= j1; ++j) {
                    if (i1 - i0 + j1 - j0 > 4) {
                        const std::array<double, 2> c{(i + 0.5) * cell, (j + 0.5) * cell};
                        const std::array<double, 2> e = sub2(seg.q, seg.p);
                        if (std::abs(det(e, sub2(c, seg.p))) > cell * length(e))
                            continue;
                    }
                    grid[grid_key(i, j)].push_back(s);
                }
            }
        }
    }

    /// Intersects all candidate boundary arcs against one another and deduplicates cuts.
    void cross() {
        std::vector<ArcSegment> segments;
        std::unordered_map<long long, std::vector<int>> grid;
        build_segment_grid(segments, grid);
        std::unordered_set<long long> seen;
        const long long n_seg = static_cast<long long>(segments.size());
        for (const std::pair<const long long, std::vector<int>>& bucket : grid) {
            const std::vector<int>& list = bucket.second;
            for (size_t x = 0; x < list.size(); ++x) {
                for (size_t y = x + 1; y < list.size(); ++y) {
                    const ArcSegment& sa = segments[list[x]];
                    const ArcSegment& sb = segments[list[y]];
                    if (sa.arc == sb.arc && std::abs(sa.index - sb.index) <= 1)
                        continue;
                    const std::array<double, 2> e = sub2(sa.q, sa.p);
                    const std::array<double, 2> f = sub2(sb.q, sb.p);
                    const std::array<double, 2> w = sub2(sb.p, sa.p);
                    const double d = det(e, f);
                    if (!(std::abs(d) > 1e-14 * length(e) * length(f)))
                        continue;
                    const double alpha = det(w, f) / d;
                    const double beta = det(w, e) / d;
                    const bool in_a = alpha >= -1e-3 && alpha <= 1.0 + 1e-3;
                    const bool in_b = beta >= -1e-3 && beta <= 1.0 + 1e-3;
                    if (!(in_a && in_b))
                        continue;
                    const long long pair_id = static_cast<long long>(list[x]) * n_seg + list[y];
                    if (!seen.insert(pair_id).second)
                        continue;
                    meet(
                        sa.arc,
                        sa.s0 + alpha * (sa.s1 - sa.s0),
                        sb.arc,
                        sb.s0 + beta * (sb.s1 - sb.s0)
                    );
                }
            }
        }
        for (Arc& a : arcs) {
            std::sort(a.cuts.begin(), a.cuts.end());
            std::vector<double> kept{a.a};
            for (double c : a.cuts) {
                if (c > a.a && c < a.b) {
                    if (length(sub2(arc_at(a, c), arc_at(a, kept.back()))) > 1e-9 * scale)
                        kept.push_back(c);
                }
            }
            const std::array<double, 2> p_end = arc_at(a, a.b);
            while (kept.size() > 1 && length(sub2(p_end, arc_at(a, kept.back()))) <= 1e-9 * scale)
                kept.pop_back();
            kept.push_back(a.b);
            a.cuts = std::move(kept);
        }
    }

    /// Refines a crossing between arcs `ra` and `rb` by 2D Newton iteration and records cuts.
    void meet(
        int ra,
        double s,
        int rb,
        double u
    ) {
        Arc& aa = arcs[ra];
        Arc& ab = arcs[rb];
        const double s_start = s;
        const double u_start = u;
        const double ha = step(aa);
        const double hb = step(ab);
        bool found = false;
        for (int it = 0; it < 40; ++it) {
            const std::array<double, 2> fn = sub2(arc_at(aa, s), arc_at(ab, u));
            if (length(fn) < 1e-13 * scale) {
                found = true;
                break;
            }
            const std::array<double, 2> span_a = sub2(arc_at(aa, s + ha), arc_at(aa, s - ha));
            const std::array<double, 2> span_b = sub2(arc_at(ab, u + hb), arc_at(ab, u - hb));
            const std::array<double, 2> da = mul2(span_a, 0.5 / ha);
            const std::array<double, 2> db = mul2(span_b, 0.5 / hb);
            const double denom = -det(da, db);
            if (std::abs(denom) < 1e-12 * length(da) * length(db))
                break;
            s += det(fn, db) / denom;
            u += det(fn, da) / denom;
            const double lim_a = 0.05 * (aa.b - aa.a) + 1e-3 * (t1 - t0);
            const double lim_b = 0.05 * (ab.b - ab.a) + 1e-3 * (t1 - t0);
            if (!(std::abs(s - s_start) < lim_a) || !(std::abs(u - u_start) < lim_b))
                break;
        }
        if (!found)
            found = length(sub2(arc_at(aa, s), arc_at(ab, u))) < 1e-10 * scale;
        if (!found) {
            s = s_start;
            u = u_start;
        }
        const double ea = 1e-9 * (aa.b - aa.a);
        const double eb = 1e-9 * (ab.b - ab.a);
        if (found && (s < aa.a - ea || s > aa.b + ea || u < ab.a - eb || u > ab.b + eb))
            return;
        if (ra == rb && std::abs(s - u) < 1e-6 * (aa.b - aa.a))
            return;
        const std::array<double, 2> p = arc_at(aa, std::clamp(s, aa.a, aa.b));
        for (double ja : aa.joins) {
            for (double jb : ab.joins) {
                if (length(sub2(arc_at(aa, ja), p)) < 1e-5 * scale
                    && length(sub2(arc_at(aa, ja), arc_at(ab, jb))) < 1e-8 * scale)
                    return;
            }
        }
        aa.cuts.push_back(std::clamp(s, aa.a, aa.b));
        ab.cuts.push_back(std::clamp(u, ab.a, ab.b));
    }

    /// Selects uncovered boundary arc sub-pieces oriented with the swept region on the left.
    std::vector<Piece> collect_boundary_pieces() const {
        const double tol = 1e-9 * scale;
        std::vector<Piece> pieces;
        for (int r = 0; r < static_cast<int>(arcs.size()); ++r) {
            const Arc& a = arcs[r];
            for (size_t c = 0; c + 1 < a.cuts.size(); ++c) {
                const double c0 = a.cuts[c];
                const double c1 = a.cuts[c + 1];
                const double mid = 0.5 * (c0 + c1);
                double run = 0.0;
                for (int k = 0; k < 8; ++k) {
                    const std::array<double, 2> p_next = arc_at(a, c0 + (c1 - c0) * (k + 1) / 8.0);
                    const std::array<double, 2> p_curr = arc_at(a, c0 + (c1 - c0) * k / 8.0);
                    run += length(sub2(p_next, p_curr));
                }
                if (run < 1e-8 * scale)
                    continue;
                const std::array<double, 2> q = arc_at(a, mid);
                if (deepest(q, tol) > tol)
                    continue;
                const double d = 1e-3 * (c1 - c0);
                const std::array<double, 2> along = sub2(arc_at(a, mid + d), arc_at(a, mid - d));
                need(length(along) > 0.0, "A part of a swept boundary stands still");
                const std::array<double, 2> left = mul2({-along[1], along[0]}, 1.0 / length(along));
                const double off = std::min(1e-6 * scale, 1e-2 * run);
                const bool in_left = deepest(add2(q, mul2(left, off)), 0.0) > 0.0;
                const bool in_right = deepest(sub2(q, mul2(left, off)), 0.0) > 0.0;
                if (in_left == in_right)
                    continue;
                for (double f : {1.0 / 6.0, 1.0 / 3.0, 2.0 / 3.0, 5.0 / 6.0})
                    need(
                        deepest(arc_at(a, c0 + (c1 - c0) * f), tol) <= tol,
                        "A swept boundary crosses itself too closely to tell its parts apart"
                    );
                if (in_left)
                    pieces.push_back({r, c0, c1});
                else
                    pieces.push_back({r, c1, c0});
            }
        }
        return pieces;
    }

    /// Chains exposed boundary pieces into closed loops and verifies enclosed area on a grid.
    void choose() {
        const std::vector<Piece> pieces = collect_boundary_pieces();
        need(!pieces.empty(), "A swept region has no boundary");
        const int m = static_cast<int>(pieces.size());
        std::vector<int> next(m, -1);
        std::vector<int> before(m, 0);
        for (int i = 0; i < m; ++i) {
            const std::array<double, 2> end = arc_at(arcs[pieces[i].arc], pieces[i].b);
            for (int j = 0; j < m; ++j) {
                if (length(sub2(arc_at(arcs[pieces[j].arc], pieces[j].a), end)) < 1e-7 * scale) {
                    need(next[i] < 0, "A swept boundary touches itself");
                    next[i] = j;
                    ++before[j];
                }
            }
            need(next[i] >= 0, "A swept boundary is left open");
        }
        for (int i = 0; i < m; ++i)
            need(before[i] == 1, "A swept boundary touches itself");
        std::vector<char> used(m, 0);
        for (int i = 0; i < m; ++i) {
            if (used[i] != 0)
                continue;
            std::vector<Piece> loop;
            for (int j = i; used[j] == 0; j = next[j]) {
                used[j] = 1;
                loop.push_back(pieces[j]);
            }
            loops.push_back(std::move(loop));
        }
        double enclosed = 0.0;
        std::array<double, 2> low{1e300, 1e300};
        std::array<double, 2> high{-1e300, -1e300};
        for (const std::vector<Piece>& loop : loops)
            enclosed += area(loop, &low, &high);
        constexpr int grid = 40;
        int hits = 0;
        for (int i = 0; i < grid; ++i) {
            for (int j = 0; j < grid; ++j) {
                const std::array<double, 2> pt{
                    low[0] + (high[0] - low[0]) * (i + 0.37) / grid,
                    low[1] + (high[1] - low[1]) * (j + 0.61) / grid,
                };
                if (deepest(pt, 0.0) > 0.0)
                    ++hits;
            }
        }
        const double box = (high[0] - low[0]) * (high[1] - low[1]);
        const double counted = box * hits / (grid * grid);
        need(
            std::abs(counted - enclosed) < 0.03 * box,
            "A swept boundary does not enclose the region swept"
        );
    }

    /// Computes the signed area of `loop` and optionally updates `low` and `high` bounds.
    double area(
        const std::vector<Piece>& loop,
        std::array<double, 2>* low = nullptr,
        std::array<double, 2>* high = nullptr
    ) const {
        double sum = 0.0;
        for (const Piece& p : loop) {
            const Arc& a = arcs[p.arc];
            int m = 64;
            if (a.straight)
                m = 1;
            std::array<double, 2> from = arc_at(a, p.a);
            for (int k = 1; k <= m; ++k) {
                const std::array<double, 2> to = arc_at(a, p.a + (p.b - p.a) * k / m);
                sum += 0.5 * det(from, to);
                if (low != nullptr) {
                    *low = {std::min((*low)[0], to[0]), std::min((*low)[1], to[1])};
                    *high = {std::max((*high)[0], to[0]), std::max((*high)[1], to[1])};
                }
                from = to;
            }
        }
        return sum;
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Quintic Hermite curve fitting and shell builder
// ═══════════════════════════════════════════════════════════════════════════

/// Evaluates `f(x)` with memoization across adaptive doubling rounds.
const Point& eval_cached_1d(
    const std::function<Point(double)>& f,
    double x,
    std::map<double, Point>& cache
) {
    const std::map<double, Point>::iterator lb = cache.lower_bound(x - 1e-15);
    if (lb != cache.end() && std::abs(lb->first - x) <= 1e-15)
        return lb->second;
    return cache.emplace_hint(lb, x, f(x))->second;
}

/// Evaluates and memoizes 5-point central derivatives of `f` at `a + way * u`.
const std::array<Vector, 2>& eval_cached_derivs_1d(
    const std::function<Point(double)>& f,
    double a,
    double way,
    double u,
    double h,
    const Point& p0,
    std::map<double, Point>& cache,
    std::map<double, std::array<Vector, 2>>& deriv_cache
) {
    std::map<double, std::array<Vector, 2>>::iterator dit = deriv_cache.find(u);
    if (dit != deriv_cache.end())
        return dit->second;
    const Point a1 = eval_cached_1d(f, a + way * (u - h), cache);
    const Point b1 = eval_cached_1d(f, a + way * (u + h), cache);
    const Point a2 = eval_cached_1d(f, a + way * (u - 2.0 * h), cache);
    const Point b2 = eval_cached_1d(f, a + way * (u + 2.0 * h), cache);
    const Vector nd1 = ((b1 - a1) * 8.0 - (b2 - a2)) * (1.0 / (12.0 * h));
    const Vector nd2 =
        (((b1 - p0) + (a1 - p0)) * 16.0 - ((b2 - p0) + (a2 - p0))) * (1.0 / (12.0 * h * h));
    return deriv_cache.emplace(u, std::array<Vector, 2>{nd1, nd2}).first->second;
}

/// Fits a quintic Hermite spline to `f` over `[a, b]` within `tolerance` with fixed endpoints.
NurbsCurve fitted(
    const std::function<Point(double)>& f,
    double a,
    double b,
    double h,
    const Point& start,
    const Point& end,
    double tolerance
) {
    const double run = std::abs(b - a);
    double way = -1.0;
    if (b > a)
        way = 1.0;
    std::map<double, Point> cache;
    std::map<double, std::array<Vector, 2>> deriv_cache;
    for (int m = 2; m <= 2048; m *= 2) {
        std::vector<nurbs_hermite::QuinticSpan> spans(m);
        Point kp;
        Vector d1;
        Vector d2;
        for (int k = 0; k <= m; ++k) {
            const double u = run * k / m;
            const Point p0 = eval_cached_1d(f, a + way * u, cache);
            Point np = p0;
            if (k == 0)
                np = start;
            else if (k == m)
                np = end;
            const std::array<Vector, 2>& dv = eval_cached_derivs_1d(
                f,
                a,
                way,
                u,
                h,
                p0,
                cache,
                deriv_cache
            );
            if (k > 0)
                spans[k - 1] = {run * (k - 1) / m, u, kp, np, d1, dv[0], d2, dv[1]};
            kp = np;
            d1 = dv[0];
            d2 = dv[1];
        }
        const NurbsCurve curve = nurbs_hermite::quintic(spans);
        need(curve.is_valid(), "A swept boundary could not be fitted");
        double worst = 0.0;
        for (int k = 0; k < m; ++k) {
            for (double s : {0.25, 0.5, 0.75}) {
                const double u = run * (k + s) / m;
                const Point exact = eval_cached_1d(f, a + way * u, cache);
                worst = std::max(worst, curve.point_at(u).distance(exact));
            }
        }
        if (worst <= tolerance)
            return curve;
    }
    throw std::runtime_error("A swept boundary could not be fitted to the tolerance");
}

/// Builds a closed BRep shell face-by-face on shared edges oriented toward outward normals.
struct Shell {
    BRep b;                                  // Target BRep under construction
    std::vector<BRepRef> faces;              // Oriented face references of the shell
    std::map<std::pair<int, int>, int> lines; // Cache of straight line edges by vertex pair
    double tolerance = 1e-7;                 // Construction vertex, edge, and face tolerance

    /// Returns the 3D point of vertex `v`.
    const Point& at(int v) const {
        return b.m_vertices[v].point;
    }

    /// Appends a vertex at `p` with `tolerance`.
    int vertex(const Point& p) {
        return b.add_vertex(p, tolerance);
    }

    /// Appends a 3D NURBS edge between `v0` and `v1`.
    int edge(const NurbsCurve& c, int v0, int v1) {
        return b.add_edge(
            b.add_curve_3d(Curve(c)),
            v0,
            v1,
            tolerance
        );
    }

    /// Returns or creates a shared straight-line `brep_make::Use` between `v0` and `v1`.
    brep_make::Use line(
        int v0,
        int v1,
        const Point& from,
        const Point& to
    ) {
        const std::pair<int, int> key = std::minmax(v0, v1);
        std::map<std::pair<int, int>, int>::iterator it = lines.find(key);
        if (it == lines.end()) {
            const int cid = b.add_curve_3d(Curve::line(at(key.first), at(key.second)));
            const int eid = b.add_edge(
                cid,
                key.first,
                key.second,
                tolerance
            );
            it = lines.emplace(key, eid).first;
        }
        BRepOrientation ori = BRepOrientation::Reversed;
        if (v0 == key.first)
            ori = BRepOrientation::Forward;
        return {it->second, ori, from, to, true};
    }

    /// Adds a face on surface `s` bounded by `loop`, orienting its loop to match `out`.
    void face(
        const Surface& s,
        std::vector<brep_make::Use> loop,
        const Vector& out,
        std::vector<Point> around = {}
    ) {
        double area = 0.0;
        double u = 0.0;
        double v = 0.0;
        if (around.empty()) {
            for (const brep_make::Use& use : loop)
                around.push_back(use.from);
        }
        for (size_t i = 0; i < around.size(); ++i) {
            const Point& p = around[i];
            const Point& q = around[(i + 1) % around.size()];
            area += 0.5 * (p[0] * q[1] - q[0] * p[1]);
            u += p[0] / around.size();
            v += p[1] / around.size();
        }
        if (area * s.normal_at(u, v).dot(out) < 0.0) {
            std::reverse(loop.begin(), loop.end());
            for (brep_make::Use& use : loop) {
                std::swap(use.from, use.to);
                use.orientation = brep_reverse(use.orientation);
            }
        }
        const int si = b.add_surface(s);
        faces.push_back(brep_make::face(
            b,
            si,
            {loop},
            tolerance
        ));
    }

    /// Adds a planar face through `corners` using straight lines or `curved` edge overrides.
    void flat(
        const std::vector<int>& corners,
        const Vector& out,
        const std::map<int, brep_make::Use>& curved = {}
    ) {
        const Vector z = out.normalized();
        const Vector x = (at(corners[1]) - at(corners[0])).normalized();
        const Vector y = z.cross(x);
        const Point o = at(corners[0]);
        const Surface plane = Surface::plane(o, z, x);
        std::vector<brep_make::Use> loop;
        std::vector<Point> around;
        for (size_t i = 0; i < corners.size(); ++i) {
            const int v0 = corners[i];
            const int v1 = corners[(i + 1) % corners.size()];
            const Point uv0((at(v0) - o).dot(x), (at(v0) - o).dot(y), 0.0);
            const Point uv1((at(v1) - o).dot(x), (at(v1) - o).dot(y), 0.0);
            const int idx_i = static_cast<int>(i);
            const std::map<int, brep_make::Use>::const_iterator it = curved.find(idx_i);
            around.push_back(uv0);
            if (it == curved.end()) {
                loop.push_back(line(
                    v0,
                    v1,
                    uv0,
                    uv1
                ));
            } else {
                loop.push_back({it->second.edge, it->second.orientation, uv0, uv1, false});
                const Point mid = b.edge_curve(it->second.edge).nurbs().point_at_middle();
                around.push_back(Point((mid - o).dot(x), (mid - o).dot(y), 0.0));
            }
        }
        face(
            plane,
            loop,
            out,
            around
        );
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Prism, threaded bar, and pointed spherical-sector sweeps (`generate`)
// ═══════════════════════════════════════════════════════════════════════════

/// Tests whether `motion` keeps axis `a` fixed and performs zero translation along `a`.
bool planar_motion(
    const std::function<Xform(double)>& motion,
    double from,
    double to,
    const Vector& a
) {
    for (int k = 0; k <= 32; ++k) {
        const Xform m = motion(from + (to - from) * k / 32.0);
        const double shift_a = (m.transform_point(Point(0, 0, 0)) - Point(0, 0, 0)).dot(a);
        if ((m.transform_vector(a) - a).magnitude() > 1e-9 || std::abs(shift_a) > 1e-9)
            return false;
    }
    return true;
}

/// Returns the outward unit normal of planar face `f` on `b`.
Vector outward(const BRep& b, int f) {
    double sign = -1.0;
    if (b.face_orientation(f) == BRepOrientation::Forward)
        sign = 1.0;
    return b.m_surfaces[b.m_faces[f].surface_index].z() * sign;
}

/// Collects the ordered boundary vertex positions of single-wire face `f`.
std::vector<Point> corners(const BRep& b, int f) {
    need(b.m_faces[f].wires.size() == 1, "An end of the solid has a hole");
    std::vector<Point> points;
    for (const BRepRef& r : b.wire_edges(b.m_faces[f].wires[0])) {
        const BRepEdge& e = b.m_edges[r.index];
        if (!e.degenerated) {
            int vid = e.end_vertex;
            if (r.orientation == BRepOrientation::Forward)
                vid = e.start_vertex;
            points.push_back(b.m_vertices[vid].point);
        }
    }
    return points;
}

/// Callable 3D lifter mapping a planar `Region` arc sample into 3D space.
struct PrismArcEval {
    const Region* region = nullptr; // Planar swept region
    const Arc* arc = nullptr;       // Target boundary arc
    Point o;                        // Base plane origin
    Vector ex;                      // Base plane X axis
    Vector ey;                      // Base plane Y axis

    /// Evaluates the 3D point on `arc` at parameter `s`.
    Point operator()(double s) const {
        const std::array<double, 2> p = region->arc_at(*arc, s);
        return o + ex * p[0] + ey * p[1];
    }
};

/// Builds extruded 3D boundary and hole loops from a built planar `Region`.
BRep extrude_prism_region(
    const Region& region,
    const Point& o,
    const Vector& ex,
    const Vector& ey,
    const Vector& extrude_vec,
    double tolerance
) {
    std::vector<Curve> outline;
    std::vector<std::vector<Curve>> holes;
    for (const std::vector<Piece>& loop : region.loops) {
        std::vector<Curve> curves;
        for (size_t k = 0; k < loop.size(); ++k) {
            const Arc& arc_k = region.arcs[loop[k].arc];
            const Piece& after = loop[(k + 1) % loop.size()];
            const std::array<double, 2> p_start = region.arc_at(arc_k, loop[k].a);
            const std::array<double, 2> p_end = region.arc_at(region.arcs[after.arc], after.a);
            const Point start = o + ex * p_start[0] + ey * p_start[1];
            const Point end = o + ex * p_end[0] + ey * p_end[1];
            if (arc_k.straight) {
                curves.push_back(Curve::line(start, end));
            } else {
                const PrismArcEval eval{&region, &arc_k, o, ex, ey};
                const NurbsCurve fit_c = fitted(
                    eval,
                    loop[k].a,
                    loop[k].b,
                    4.0 * region.h,
                    start,
                    end,
                    1e-10 * region.scale
                );
                curves.push_back(Curve(fit_c));
            }
        }
        if (region.area(loop) > 0.0) {
            need(outline.empty(), "A swept region is in more than one part");
            outline = std::move(curves);
        } else {
            holes.push_back(std::move(curves));
        }
    }
    need(!outline.empty(), "A swept region has no outer boundary");
    return extrude(face(outline, holes, tolerance), extrude_vec, tolerance);
}

/// Finds the opposite cap face index `top` if `base` is an extrusion base along `a`.
bool find_prism_top_cap(
    const BRep& solid,
    const Vector& a,
    int& top
) {
    top = -1;
    int caps = 0;
    bool sides = true;
    for (int f = 0; f < solid.face_count(); ++f) {
        const double d = outward(solid, f).dot(a);
        if (std::abs(std::abs(d) - 1.0) < 1e-12) {
            ++caps;
            if (d > 0.0)
                top = f;
        } else {
            sides = sides && std::abs(d) < 1e-12;
        }
    }
    return sides && caps == 2 && top >= 0;
}

/// Sweeps a polygonal prism moved rigidly within planes perpendicular to its extrusion axis.
bool prism(
    const BRep& solid,
    const std::function<Xform(double)>& motion,
    double from,
    double to,
    double tolerance,
    BRep& result
) {
    for (int f = 0; f < solid.face_count(); ++f) {
        if (solid.m_surfaces[solid.m_faces[f].surface_index].kind() != Surface::Kind::Plane)
            return false;
    }
    for (int base = 0; base < solid.face_count(); ++base) {
        const Vector a = outward(solid, base) * -1.0;
        int top = -1;
        if (!find_prism_top_cap(solid, a, top) || !planar_motion(
                motion,
                from,
                to,
                a))
            continue;
        std::vector<Point> points = corners(solid, base);
        for (const BRepRef& r : solid.wire_edges(solid.m_faces[base].wires[0]))
            need(
                solid.edge_curve(r.index).kind() == Curve::Kind::Line,
                "A prism's section is no polygon"
            );
        const Point o = points[0];
        const Vector ex = (points[1] - points[0]).normalized();
        const Vector ey = a.cross(ex);
        const Point top_origin = solid.m_surfaces[solid.m_faces[top].surface_index].origin();
        const double height = (top_origin - o).dot(a);
        double turn = 0.0;
        for (size_t i = 0; i < points.size(); ++i) {
            const Vector d0 = points[i] - o;
            const Vector d1 = points[(i + 1) % points.size()] - o;
            turn += det({d0.dot(ex), d0.dot(ey)}, {d1.dot(ex), d1.dot(ey)});
        }
        if (turn < 0.0)
            std::reverse(points.begin(), points.end());
        Region region;
        region.motion = &motion;
        region.projective = false;
        region.origin = o;
        region.ex = ex;
        region.ey = ey;
        region.prism_pts = &points;
        region.n = static_cast<int>(points.size());
        region.t0 = from;
        region.t1 = to;
        region.build();
        result = extrude_prism_region(
            region,
            o,
            ex,
            ey,
            a * height,
            tolerance
        );
        return true;
    }
    return false;
}

/// Swept corner rail along angle breaks for a threaded bar sweep.
struct Track {
    std::vector<int> v;        // Vertex indices at break angles
    std::vector<int> e;        // Edge indices per break interval
    std::vector<NurbsCurve> c; // Fitted 3D curves per break interval
};

/// Planar section edge or circular arc of a threaded bar base face.
struct ThreadedSide {
    std::array<double, 2> a{}; // Start 2D coordinates relative to axis center
    std::array<double, 2> b{}; // End 2D coordinates relative to axis center
    bool is_arc = false;       // True when the edge is a coaxial circular arc
};

/// State and helpers for sweeping a bar turned and risen monotonically along its axis.
struct ThreadedSweep {
    const BRep& solid;                              // Input bar solid
    const std::function<Xform(double)>& motion;     // Rigid motion callback
    double from = 0.0;                              // Motion start parameter
    double to = 1.0;                                // Motion end parameter
    double tolerance = 1e-7;                        // Construction tolerance
    int samples = 1024;                             // Motion table sample count
    Vector a{};                                     // Bar extrusion and screw axis
    Vector ex{};                                    // Transverse X basis vector
    Vector ey{};                                    // Transverse Y basis vector
    Point center{};                                 // Located rotation axis origin
    double size = 0.0;                              // Transverse section diameter scale
    double way = 1.0;                               // Rotation direction sign (+1 or -1)
    double up = 1.0;                                // Axial translation sign (+1 or -1)
    double total = 0.0;                             // Total absolute rotation angle
    double height = 0.0;                            // Bar axial height
    double rear = 0.0;                              // Rear axial coordinate
    double front = 0.0;                             // Front axial coordinate
    double width = 0.0;                             // Angular width of coaxial outer arc
    int round = -1;                                 // Index of coaxial outer arc, or -1
    std::vector<double> turned{};                   // Cumulative unwrapped angle table
    std::vector<double> risen{};                    // Cumulative axial rise table
    std::vector<double> breaks{};                   // Angle breakpoints `[0, ..., total]`
    std::vector<std::array<double, 2>> first{};     // Leading side chain from nearest point
    std::vector<std::array<double, 2>> last{};      // Trailing side chain from nearest point

    /// Finds the motion transform corresponding to cumulative turn angle `u`.
    Xform moved(double u) const {
        int lo_idx = 0;
        int hi_idx = samples + 1;
        while (lo_idx < hi_idx) {
            const int mid_idx = lo_idx + (hi_idx - lo_idx) / 2;
            if (u < (turned[mid_idx] - turned[0]) * way)
                hi_idx = mid_idx;
            else
                lo_idx = mid_idx + 1;
        }
        const int k = std::clamp(lo_idx - 1, 0, samples - 1);
        const double dt = (to - from) / samples;
        const double slope = (turned[k + 1] - turned[k]) * way / dt;
        double t = from + dt * k + (u - (turned[k] - turned[0]) * way) / slope;
        const double target = turned[0] + way * u;
        for (int it = 0; it < 8; ++it) {
            const Vector v = motion(t).transform_vector(ex);
            const double miss =
                std::remainder(std::atan2(v.dot(ey), v.dot(ex)) - target, 2.0 * std::numbers::pi);
            t -= miss * way / slope;
            if (std::abs(miss) < 1e-15)
                break;
        }
        return motion(t);
    }

    /// Evaluates the moved 3D position of section point `s` at height `z` and turn `u`.
    Point place(double u, const std::array<double, 2>& s, double z) const {
        return moved(u).transform_point(center + ex * s[0] + ey * s[1] + a * z);
    }

    /// Returns the outward radial normal direction for point `s` at turn `u`.
    Vector radial_dir(const std::array<double, 2>& s, double sign, double u) const {
        const Point at = place(u, s, 0.0);
        const Vector d = at - center;
        return (d - a * d.dot(a)).normalized() * sign;
    }

    /// Returns the outward wall normal for segment `k` of `chain` at turn `u`.
    Vector wall_normal(
        const std::vector<std::array<double, 2>>& chain,
        int k,
        double u,
        double side
    ) const {
        const std::array<double, 2> d = sub2(chain[k + 1], chain[k]);
        const std::array<double, 2> mid = mul2(add2(chain[k], chain[k + 1]), 0.5);
        std::array<double, 2> normal{d[1], -d[0]};
        if (det(mid, normal) * way * side < 0.0)
            normal = mul2(normal, -1.0);
        return moved(u).transform_vector(ex * normal[0] + ey * normal[1]);
    }
};

/// Callable curve evaluator along a helical track of `ThreadedSweep`.
struct ThreadedTrackEval {
    const ThreadedSweep* sw = nullptr; // Parent threaded sweep state
    std::array<double, 2> s{};         // 2D section coordinates
    double z = 0.0;                    // Axial coordinate

    /// Evaluates the 3D track position at turn angle `u`.
    Point operator()(double u) const {
        return sw->place(u, s, z);
    }
};

/// Callable curve evaluator for a coaxial circular cap arc on `ThreadedSweep`.
struct ThreadedBendEval {
    const ThreadedSweep* sw = nullptr; // Parent threaded sweep state
    Xform m;                           // Start or end rigid transform
    std::array<double, 2> q_pt{};      // Trailing outer corner 2D coordinates
    double z = 0.0;                    // Axial cap height

    /// Evaluates the 3D circular arc point at angle `psi`.
    Point operator()(double psi) const {
        const double cs = std::cos(sw->way * psi);
        const double sn = std::sin(sw->way * psi);
        const Point local = sw->center
            + sw->ex * (q_pt[0] * cs - q_pt[1] * sn)
            + sw->ey * (q_pt[0] * sn + q_pt[1] * cs)
            + sw->a * z;
        return m.transform_point(local);
    }
};

/// Verifies monotonic turn/rise tables and coaxial cylindrical sides on `sw`.
void verify_threaded_monotonic_and_cylinders(ThreadedSweep& sw) {
    sw.way = -1.0;
    if (sw.turned[sw.samples] > sw.turned[0])
        sw.way = 1.0;
    sw.up = -1.0;
    if (sw.risen[sw.samples] > sw.risen[0])
        sw.up = 1.0;
    sw.total = std::abs(sw.turned[sw.samples] - sw.turned[0]);
    for (int k = 0; k < sw.samples; ++k)
        need(
            (sw.turned[k + 1] - sw.turned[k]) * sw.way > 0.0
                && (sw.risen[k + 1] - sw.risen[k]) * sw.up >= 0.0,
            "A bar turned about its axis turns back or sinks back"
        );
    for (int f = 0; f < sw.solid.face_count(); ++f) {
        const Surface& s = sw.solid.m_surfaces[sw.solid.m_faces[f].surface_index];
        if (s.kind() == Surface::Kind::Cylinder) {
            const Vector d = s.origin() - sw.center;
            need(
                (d - sw.a * d.dot(sw.a)).magnitude() < 1e-9 * (1.0 + sw.size),
                "A round side of the bar is not about the axis it turns on"
            );
        }
    }
}

/// Samples `motion` to locate a coaxial rotation axis and monotonic turn/rise tables.
bool sample_threaded_motion(const Point& o, ThreadedSweep& sw) {
    std::vector<Xform> ms;
    double most = 0.0;
    double c = 1.0;
    double sn = 0.0;
    Vector shift;
    bool keeps = true;
    for (int k = 0; k <= sw.samples && keeps; ++k) {
        ms.push_back(sw.motion(sw.from + (sw.to - sw.from) * k / sw.samples));
        keeps = (ms[k].transform_vector(sw.a) - sw.a).magnitude() < 1e-9;
        const Vector v = ms[k].transform_vector(sw.ex);
        const double ck = v.dot(sw.ex);
        const double sk = v.dot(sw.ey);
        const double open = (1.0 - ck) * (1.0 - ck) + sk * sk;
        if (open > most) {
            most = open;
            c = ck;
            sn = sk;
            shift = ms[k].transform_point(o) - o;
        }
    }
    if (!keeps || most < 1e-6)
        return false;
    const double tx = shift.dot(sw.ex);
    const double ty = shift.dot(sw.ey);
    sw.center = o
        + sw.ex * (((1.0 - c) * tx - sn * ty) / most)
        + sw.ey * ((sn * tx + (1.0 - c) * ty) / most);
    sw.turned.assign(sw.samples + 1, 0.0);
    sw.risen.assign(sw.samples + 1, 0.0);
    bool coaxial = true;
    for (int k = 0; k <= sw.samples && coaxial; ++k) {
        const Vector d = ms[k].transform_point(sw.center) - sw.center;
        const Vector v = ms[k].transform_vector(sw.ex);
        sw.risen[k] = d.dot(sw.a);
        coaxial = (d - sw.a * sw.risen[k]).magnitude() < 1e-9 * (1.0 + sw.size);
        const double angle = std::atan2(v.dot(sw.ey), v.dot(sw.ex));
        if (k == 0)
            sw.turned[k] = angle;
        else
            sw.turned[k] =
                sw.turned[k - 1] + std::remainder(angle - sw.turned[k - 1], 2.0 * std::numbers::pi);
    }
    if (!coaxial || sw.risen[sw.samples] == sw.risen[0] || sw.turned[sw.samples] == sw.turned[0])
        return false;
    verify_threaded_monotonic_and_cylinders(sw);
    return true;
}

/// Extracts and orients the base cross-section sides of `sw.solid` counterclockwise.
bool extract_threaded_section(int base, ThreadedSweep& sw, std::vector<ThreadedSide>& section) {
    double turn = 0.0;
    for (const BRepRef& r : sw.solid.wire_edges(sw.solid.m_faces[base].wires[0])) {
        const BRepEdge& e = sw.solid.m_edges[r.index];
        const Curve curve = sw.solid.edge_curve(r.index);
        const bool forward = (r.orientation == BRepOrientation::Forward);
        int v_start = e.end_vertex;
        int v_end = e.start_vertex;
        if (forward) {
            v_start = e.start_vertex;
            v_end = e.end_vertex;
        }
        const Vector dp = sw.solid.m_vertices[v_start].point - sw.center;
        const Vector dq = sw.solid.m_vertices[v_end].point - sw.center;
        const std::array<double, 2> p{dp.dot(sw.ex), dp.dot(sw.ey)};
        const std::array<double, 2> q{dq.dot(sw.ex), dq.dot(sw.ey)};
        if (curve.kind() == Curve::Kind::Circle) {
            const Vector dc = curve.origin() - sw.center;
            if (length({dc.dot(sw.ex), dc.dot(sw.ey)}) > 1e-9 * (1.0 + sw.size))
                return false;
            const std::pair<double, double> dom = curve.domain();
            const Vector dm = curve.point_at(0.5 * (dom.first + dom.second)) - sw.center;
            const std::array<double, 2> m{dm.dot(sw.ex), dm.dot(sw.ey)};
            turn += det(p, m) + det(m, q);
        } else if (curve.kind() == Curve::Kind::Line) {
            turn += det(p, q);
        } else {
            return false;
        }
        section.push_back({p, q, curve.kind() == Curve::Kind::Circle});
    }
    if (turn < 0.0) {
        std::reverse(section.begin(), section.end());
        for (ThreadedSide& side : section)
            std::swap(side.a, side.b);
    }
    for (size_t i = 0; section.size() > 1 && i < section.size();) {
        const size_t j = (i + 1) % section.size();
        if (section[i].is_arc && section[j].is_arc) {
            section[i].b = section[j].b;
            section.erase(section.begin() + static_cast<std::ptrdiff_t>(j));
            if (j < i)
                --i;
        } else {
            ++i;
        }
    }
    return true;
}

/// Rotates `section` so its first vertex is the point nearest the rotation axis.
bool rotate_section_to_nearest(std::vector<ThreadedSide>& section, double size) {
    int nearest = -1;
    double least = 1e300;
    double where = 0.0;
    for (int i = 0; i < static_cast<int>(section.size()); ++i) {
        if (section[i].is_arc)
            continue;
        const std::array<double, 2> e = sub2(section[i].b, section[i].a);
        const double f = std::clamp(-dot(section[i].a, e) / dot(e, e), 0.0, 1.0);
        const double d = length(add2(section[i].a, mul2(e, f)));
        if (d < least - 1e-12 * size) {
            least = d;
            nearest = i;
            where = f;
        }
    }
    if (nearest < 0 || least < 1e-9 * size)
        return false;
    if (where > 1e-9 && where < 1.0 - 1e-9) {
        const std::array<double, 2> foot =
            add2(section[nearest].a, mul2(sub2(section[nearest].b, section[nearest].a), where));
        section.insert(section.begin() + nearest + 1, {foot, section[nearest].b, false});
        section[nearest].b = foot;
        ++nearest;
    } else if (where >= 1.0 - 1e-9) {
        nearest = (nearest + 1) % static_cast<int>(section.size());
    }
    std::rotate(section.begin(), section.begin() + nearest, section.end());
    return true;
}

/// Splits `section` from its axis-nearest point into radially monotone `first` and `last` chains.
bool split_threaded_chains(int top, std::vector<ThreadedSide>& section, ThreadedSweep& sw) {
    if (!rotate_section_to_nearest(section, sw.size))
        return false;
    const int m = static_cast<int>(section.size());
    std::vector<std::array<double, 2>> ahead{section[0].a};
    std::vector<std::array<double, 2>> behind{section[0].a};
    sw.round = -1;
    for (int i = 0; i < m; ++i) {
        if (section[i].is_arc) {
            if (sw.round >= 0)
                return false;
            sw.round = i;
        }
    }
    int far = sw.round;
    if (sw.round < 0) {
        far = 0;
        for (int i = 0; i < m; ++i) {
            if (length(section[i].b) > length(section[far].b))
                far = i;
        }
        ++far;
    }
    for (int i = 0; i < far; ++i)
        ahead.push_back(section[i].b);
    int stop_back = sw.round;
    if (sw.round < 0)
        stop_back = far - 1;
    for (int i = m - 1; i > stop_back; --i)
        behind.push_back(section[i].a);
    for (const std::vector<std::array<double, 2>>* chain : {&ahead, &behind}) {
        for (size_t i = 0; i + 1 < chain->size(); ++i) {
            const std::array<double, 2> seg = sub2((*chain)[i + 1], (*chain)[i]);
            if (dot(seg, (*chain)[i]) < -1e-9 * sw.size * sw.size
                || length((*chain)[i + 1]) <= length((*chain)[i]))
                return false;
        }
    }
    if (ahead.size() < 2 || behind.size() < 2)
        return false;
    const bool ccw_matches = (det(ahead[0], ahead[1]) > 0.0) == (sw.way > 0.0);
    if (ccw_matches) {
        sw.first = std::move(ahead);
        sw.last = std::move(behind);
    } else {
        sw.first = std::move(behind);
        sw.last = std::move(ahead);
    }
    const Point top_o = sw.solid.m_surfaces[sw.solid.m_faces[top].surface_index].origin();
    sw.height = (top_o - sw.center).dot(sw.a);
    sw.rear = 0.0;
    if (sw.up <= 0.0)
        sw.rear = sw.height;
    sw.front = sw.height - sw.rear;
    return true;
}

/// Validates turn width and pitch clearance and fits one `Track` per break interval.
Track build_threaded_track(
    const ThreadedSweep& sw,
    Shell& shell,
    const std::array<double, 2>& s,
    double z
) {
    const double h = sw.total / 5000.0;
    const double fit = 1e-10 * (1.0 + sw.size);
    Track t;
    for (double u : sw.breaks)
        t.v.push_back(shell.vertex(sw.place(u, s, z)));
    for (size_t i = 0; i + 1 < sw.breaks.size(); ++i) {
        const ThreadedTrackEval eval{&sw, s, z};
        t.c.push_back(fitted(
            eval,
            sw.breaks[i],
            sw.breaks[i + 1],
            h,
            shell.at(t.v[i]),
            shell.at(t.v[i + 1]),
            fit
        ));
        t.e.push_back(shell.edge(t.c.back(), t.v[i], t.v[i + 1]));
    }
    return t;
}

/// Adds ruled wall faces between `low` and `high` tracks across all break intervals.
void add_threaded_strip(
    const ThreadedSweep& sw,
    Shell& shell,
    const Track& low,
    const Track& high,
    bool use_radial,
    const std::array<double, 2>& radial_pt,
    double sign
) {
    for (size_t i = 0; i + 1 < sw.breaks.size(); ++i) {
        const NurbsSurface s = Primitives::create_ruled(low.c[i], high.c[i]);
        need(s.is_valid(), "A swept wall could not be ruled");
        const double v0 = s.domain(1).first;
        const double v1 = s.domain(1).second;
        const Point c00(0, v0, 0);
        const Point c10(1, v0, 0);
        const Point c11(1, v1, 0);
        const Point c01(0, v1, 0);
        Vector out_vec = sw.a * sign;
        if (use_radial)
            out_vec = sw.radial_dir(radial_pt, sign, 0.5 * (sw.breaks[i] + sw.breaks[i + 1]));
        shell.face(
            Surface(s),
            {
                {low.e[i], BRepOrientation::Forward, c00, c10, true},
                shell.line(
                    low.v[i + 1],
                    high.v[i + 1],
                    c10,
                    c11
                ),
                {high.e[i], BRepOrientation::Reversed, c11, c01, true},
                shell.line(
                    high.v[i],
                    low.v[i],
                    c01,
                    c00
                ),
            },
            out_vec
        );
    }
}

/// Adds one 4-sided ruled quad face between `c_lo` (`e_lo`) and `c_hi` (`e_hi`) on `shell`.
void add_ruled_quad_face(
    Shell& shell,
    const NurbsCurve& c_lo,
    const NurbsCurve& c_hi,
    int e_lo,
    int e_hi,
    const std::array<int, 4>& verts,
    const Vector& out_vec
) {
    const NurbsSurface s = Primitives::create_ruled(c_lo, c_hi);
    need(s.is_valid(), "A swept wall could not be ruled");
    const Point c00(0, s.domain(1).first, 0);
    const Point c10(1, s.domain(1).first, 0);
    const Point c11(1, s.domain(1).second, 0);
    const Point c01(0, s.domain(1).second, 0);
    shell.face(
        Surface(s),
        {
            {e_lo, BRepOrientation::Forward, c00, c10, true},
            shell.line(
                verts[1],
                verts[2],
                c10,
                c11
            ),
            {e_hi, BRepOrientation::Reversed, c11, c01, true},
            shell.line(
                verts[3],
                verts[0],
                c01,
                c00
            ),
        },
        out_vec
    );
}

/// Adds the central 6-edge cylindrical-envelope face for `sw.round >= 0`.
void add_round_threaded_middle_face(
    const ThreadedSweep& sw,
    Shell& shell,
    const Track& fr_p,
    const Track& lf_q
) {
    const int p = static_cast<int>(sw.first.size()) - 1;
    const int q = static_cast<int>(sw.last.size()) - 1;
    const double fit = 1e-10 * (1.0 + sw.size);
    const double h = sw.total / 5000.0;
    const ThreadedTrackEval ev_lo{&sw, sw.first[p], sw.rear};
    const ThreadedTrackEval ev_hi{&sw, sw.last[q], sw.front};
    const NurbsCurve c_lo = fitted(
        ev_lo,
        0.0,
        sw.total - sw.width,
        h,
        shell.at(fr_p.v[0]),
        shell.at(fr_p.v[2]),
        fit
    );
    const NurbsCurve c_hi = fitted(
        ev_hi,
        sw.width,
        sw.total,
        h,
        shell.at(lf_q.v[1]),
        shell.at(lf_q.v[3]),
        fit
    );
    const NurbsSurface s = Primitives::create_ruled(c_lo, c_hi);
    need(s.is_valid(), "A swept wall could not be ruled");
    const double v0 = s.domain(1).first;
    const double v1 = s.domain(1).second;
    const double x1 = sw.width / (sw.total - sw.width);
    const double x2 = (sw.total - 2.0 * sw.width) / (sw.total - sw.width);
    const BRepOrientation fwd = BRepOrientation::Forward;
    const BRepOrientation rev = BRepOrientation::Reversed;
    shell.face(
        Surface(s),
        {
            {fr_p.e[0], fwd, Point(0, v0, 0), Point(x1, v0, 0), true},
            {fr_p.e[1], fwd, Point(x1, v0, 0), Point(1, v0, 0), true},
            shell.line(
                fr_p.v[2],
                lf_q.v[3],
                Point(1, v0, 0),
                Point(1, v1, 0)
            ),
            {lf_q.e[2], rev, Point(1, v1, 0), Point(x2, v1, 0), true},
            {lf_q.e[1], rev, Point(x2, v1, 0), Point(0, v1, 0), true},
            shell.line(
                lf_q.v[1],
                fr_p.v[0],
                Point(0, v1, 0),
                Point(0, v0, 0)
            ),
        },
        sw.radial_dir(sw.first[p], 1.0, 0.5 * (sw.total - sw.width))
    );
}

/// Adds the three outer cylindrical-envelope faces and curved end caps for `sw.round >= 0`.
void add_round_threaded_outer(
    const ThreadedSweep& sw,
    Shell& shell,
    const std::vector<Track>& fr,
    const std::vector<Track>& lf,
    const std::vector<int>& sv,
    const std::vector<int>& ev,
    const std::vector<int>& start,
    const std::vector<int>& end
) {
    const int p = static_cast<int>(sw.first.size()) - 1;
    const int q = static_cast<int>(sw.last.size()) - 1;
    const double fit = 1e-10 * (1.0 + sw.size);
    const ThreadedBendEval bend0{&sw, sw.moved(0.0), sw.last[q], sw.rear};
    const NurbsCurve rear_arc = fitted(
        bend0,
        0.0,
        sw.width,
        sw.width / 400.0,
        shell.at(sv[q]),
        shell.at(fr[p].v[0]),
        fit
    );
    const int rear_edge = shell.edge(rear_arc, sv[q], fr[p].v[0]);
    const ThreadedBendEval bend1{&sw, sw.moved(sw.total), sw.last[q], sw.front};
    const NurbsCurve front_arc = fitted(
        bend1,
        0.0,
        sw.width,
        sw.width / 400.0,
        shell.at(lf[q].v[3]),
        shell.at(ev[p]),
        fit
    );
    const int front_edge = shell.edge(front_arc, lf[q].v[3], ev[p]);
    const BRepOrientation rev = BRepOrientation::Reversed;
    shell.flat(start, sw.a * -sw.up, {{p, {rear_edge, rev, Point(), Point(), false}}});
    shell.flat(end, sw.a * sw.up, {{p, {front_edge, rev, Point(), Point(), false}}});
    add_ruled_quad_face(
        shell,
        rear_arc,
        lf[q].c[0],
        rear_edge,
        lf[q].e[0],
        {sv[q], fr[p].v[0], lf[q].v[1], lf[q].v[0]},
        sw.radial_dir(sw.last[q], 1.0, 0.5 * sw.width)
    );
    add_round_threaded_middle_face(
        sw,
        shell,
        fr[p],
        lf[q]
    );
    add_ruled_quad_face(
        shell,
        fr[p].c[2],
        front_arc,
        fr[p].e[2],
        front_edge,
        {fr[p].v[2], fr[p].v[3], ev[p], lf[q].v[3]},
        sw.radial_dir(sw.first[p], 1.0, sw.total - 0.5 * sw.width)
    );
}

/// Validates angular width, single-turn axial pitch clearance, and break angles on `sw`.
void init_threaded_breaks_and_clearance(ThreadedSweep& sw) {
    const int p = static_cast<int>(sw.first.size()) - 1;
    const int q = static_cast<int>(sw.last.size()) - 1;
    sw.width = 0.0;
    if (sw.round >= 0) {
        sw.width = std::atan2(det(sw.last[q], sw.first[p]), dot(sw.last[q], sw.first[p])) * sw.way;
        if (sw.width <= 0.0)
            sw.width += 2.0 * std::numbers::pi;
        need(
            sw.total > 2.0 * sw.width,
            "A bar turned about its axis turns by less than twice its own width"
        );
    }
    if (sw.total > 2.0 * std::numbers::pi - sw.width) {
        for (int k = 0; k <= 256; ++k) {
            const double u = (sw.total - (2.0 * std::numbers::pi - sw.width)) * k / 256.0;
            const Point p1 = sw.place(u + 2.0 * std::numbers::pi - sw.width, {0.0, 0.0}, 0.0);
            const Point p0 = sw.place(u, {0.0, 0.0}, 0.0);
            need(
                (p1 - p0).dot(sw.a) * sw.up > sw.height,
                "A bar turned about its axis passes through what it swept a turn before"
            );
        }
    }
    sw.breaks = {0.0, sw.total};
    if (sw.round >= 0)
        sw.breaks = {0.0, sw.width, sw.total - sw.width, sw.total};
}

/// Collects start/end cap vertex chains `sv`, `ev`, `start`, and `end` for `sw`.
void build_threaded_cap_vertices(
    const ThreadedSweep& sw,
    Shell& shell,
    const std::vector<Track>& fr,
    const std::vector<Track>& lf,
    std::vector<int>& sv,
    std::vector<int>& ev,
    std::vector<int>& start,
    std::vector<int>& end
) {
    const int p = static_cast<int>(sw.first.size()) - 1;
    const int q = static_cast<int>(sw.last.size()) - 1;
    const int n = static_cast<int>(sw.breaks.size()) - 1;
    sv = {fr[0].v[0]};
    ev = {lf[0].v[n]};
    for (int k = 1; k <= q; ++k) {
        if (sw.round < 0 && k == q)
            sv.push_back(fr[p].v[0]);
        else
            sv.push_back(shell.vertex(sw.place(0.0, sw.last[k], sw.rear)));
    }
    for (int k = 1; k <= p; ++k) {
        if (sw.round < 0 && k == p)
            ev.push_back(lf[q].v[n]);
        else
            ev.push_back(shell.vertex(sw.place(sw.total, sw.first[k], sw.front)));
    }
    for (int k = 0; k <= p; ++k) {
        start.push_back(fr[k].v[0]);
        end.push_back(ev[k]);
    }
    for (int k = q; k >= 1; --k) {
        if (sw.round >= 0 || k < q) {
            start.push_back(sv[k]);
            end.push_back(lf[k].v[n]);
        }
    }
}

/// Emits the planar start and end side walls of a threaded bar sweep.
void emit_threaded_side_walls(
    const ThreadedSweep& sw,
    Shell& shell,
    const std::vector<Track>& fr,
    const std::vector<Track>& lf,
    const std::vector<int>& sv,
    const std::vector<int>& ev
) {
    const int p = static_cast<int>(sw.first.size()) - 1;
    const int q = static_cast<int>(sw.last.size()) - 1;
    const int n = static_cast<int>(sw.breaks.size()) - 1;
    for (int k = 0; k < q; ++k) {
        const Vector n_wall = sw.wall_normal(
            sw.last,
            k,
            0.0,
            -1.0
        );
        shell.flat({sv[k], sv[k + 1], lf[k + 1].v[0], lf[k].v[0]}, n_wall);
    }
    for (int k = 0; k < p; ++k) {
        const Vector n_wall = sw.wall_normal(
            sw.first,
            k,
            sw.total,
            1.0
        );
        shell.flat({fr[k].v[n], fr[k + 1].v[n], ev[k + 1], ev[k]}, n_wall);
    }
}

/// Emits start/end side walls and outer/cap faces for `build_threaded_solid`.
void finish_threaded_caps_and_outer(
    const ThreadedSweep& sw,
    Shell& shell,
    const std::vector<Track>& fr,
    const std::vector<Track>& lf
) {
    const int p = static_cast<int>(sw.first.size()) - 1;
    const int q = static_cast<int>(sw.last.size()) - 1;
    std::vector<int> sv;
    std::vector<int> ev;
    std::vector<int> start;
    std::vector<int> end;
    build_threaded_cap_vertices(
        sw,
        shell,
        fr,
        lf,
        sv,
        ev,
        start,
        end
    );
    emit_threaded_side_walls(
        sw,
        shell,
        fr,
        lf,
        sv,
        ev
    );
    if (sw.round < 0) {
        add_threaded_strip(
            sw,
            shell,
            fr[p],
            lf[q],
            true,
            sw.first[p],
            1.0
        );
        shell.flat(start, sw.a * -sw.up);
        shell.flat(end, sw.a * sw.up);
    } else {
        add_round_threaded_outer(
            sw,
            shell,
            fr,
            lf,
            sv,
            ev,
            start,
            end
        );
    }
}

/// Builds all leading and trailing corner tracks for `build_threaded_solid`.
void build_all_threaded_tracks(
    const ThreadedSweep& sw,
    Shell& shell,
    std::vector<Track>& fr,
    std::vector<Track>& lf
) {
    const int p = static_cast<int>(sw.first.size()) - 1;
    const int q = static_cast<int>(sw.last.size()) - 1;
    fr.push_back(build_threaded_track(
        sw,
        shell,
        sw.first[0],
        sw.rear
    ));
    lf.push_back(build_threaded_track(
        sw,
        shell,
        sw.first[0],
        sw.front
    ));
    for (int k = 1; k <= p; ++k)
        fr.push_back(build_threaded_track(
            sw,
            shell,
            sw.first[k],
            sw.rear
        ));
    for (int k = 1; k <= q; ++k)
        lf.push_back(build_threaded_track(
            sw,
            shell,
            sw.last[k],
            sw.front
        ));
}

/// Assembles the complete closed BRep shell for a validated `ThreadedSweep`.
BRep build_threaded_solid(ThreadedSweep& sw) {
    const int p = static_cast<int>(sw.first.size()) - 1;
    const int q = static_cast<int>(sw.last.size()) - 1;
    init_threaded_breaks_and_clearance(sw);
    Shell shell;
    shell.tolerance = sw.tolerance;
    std::vector<Track> fr;
    std::vector<Track> lf;
    build_all_threaded_tracks(
        sw,
        shell,
        fr,
        lf
    );
    add_threaded_strip(
        sw,
        shell,
        fr[0],
        lf[0],
        true,
        sw.first[0],
        -1.0
    );
    for (int k = 0; k < p; ++k)
        add_threaded_strip(
            sw,
            shell,
            fr[k],
            fr[k + 1],
            false,
            {},
            -sw.up
        );
    for (int k = 0; k < q; ++k)
        add_threaded_strip(
            sw,
            shell,
            lf[k],
            lf[k + 1],
            false,
            {},
            sw.up
        );
    finish_threaded_caps_and_outer(
        sw,
        shell,
        fr,
        lf
    );
    brep_make::solid(shell.b, shell.faces, "The swept solid");
    return shell.b;
}

/// Sweeps a bar turned monotonically about an axis parallel to its length while rising along it.
bool threaded(
    const BRep& solid,
    const std::function<Xform(double)>& motion,
    double from,
    double to,
    double tolerance,
    BRep& result
) {
    for (int f = 0; f < solid.face_count(); ++f) {
        const Surface::Kind kind = solid.m_surfaces[solid.m_faces[f].surface_index].kind();
        if (kind != Surface::Kind::Plane && kind != Surface::Kind::Cylinder)
            return false;
    }
    for (int base = 0; base < solid.face_count(); ++base) {
        if (solid.m_surfaces[solid.m_faces[base].surface_index].kind() != Surface::Kind::Plane)
            continue;
        const Vector a = outward(solid, base) * -1.0;
        int top = -1;
        int caps = 0;
        bool sides = true;
        for (int f = 0; f < solid.face_count(); ++f) {
            const Surface& s = solid.m_surfaces[solid.m_faces[f].surface_index];
            if (s.kind() == Surface::Kind::Cylinder) {
                sides = sides && s.z().cross(a).magnitude() < 1e-12;
                continue;
            }
            const double d = outward(solid, f).dot(a);
            if (std::abs(std::abs(d) - 1.0) < 1e-12) {
                ++caps;
                if (d > 0.0)
                    top = f;
            } else {
                sides = sides && std::abs(d) < 1e-12;
            }
        }
        if (!sides || caps != 2 || top < 0 || solid.m_faces[base].wires.size() != 1)
            continue;
        const std::vector<Point> points = corners(solid, base);
        ThreadedSweep sw{solid, motion, from, to, tolerance};
        sw.a = a;
        sw.ex = (points[1] - points[0]).normalized();
        sw.ey = a.cross(sw.ex);
        for (const Point& pt : points)
            sw.size = std::max(sw.size, pt.distance(points[0]));
        if (!sample_threaded_motion(points[0], sw))
            continue;
        std::vector<ThreadedSide> section;
        if (!extract_threaded_section(base, sw, section))
            return false;
        if (!split_threaded_chains(top, section, sw))
            return false;
        result = build_threaded_solid(sw);
        return true;
    }
    return false;
}

/// Polar angle comparator ordering 3D unit rays around `(ax, ay)`.
struct RayAngleLess {
    Vector ax; // Transverse X axis
    Vector ay; // Transverse Y axis

    /// Orders `l` before `r` by `atan2` angle in `(ax, ay)`.
    bool operator()(const Vector& l, const Vector& r) const {
        return std::atan2(l.dot(ay), l.dot(ax)) < std::atan2(r.dot(ay), r.dot(ax));
    }
};

/// Callable unit-sphere lifter mapping a gnomonic `Region` arc sample onto `S^2`.
struct PointedArcEval {
    const Region* region = nullptr; // Spherical gnomonic region
    const Arc* arc = nullptr;       // Target boundary arc
    Vector g;                       // Gnomonic central axis
    Vector e1;                      // Gnomonic E1 axis
    Vector e2;                      // Gnomonic E2 axis

    /// Evaluates the unit-sphere point corresponding to `arc(s)`.
    Point operator()(double s) const {
        const std::array<double, 2> p = region->arc_at(*arc, s);
        const Vector r = (g + e1 * p[0] + e2 * p[1]).normalized();
        return Point(r[0], r[1], r[2]);
    }
};

/// Extracts concentric spherical radii, apex, and radial side-plane normals of `solid`.
bool inspect_pointed_solid(
    const BRep& solid,
    const std::function<Xform(double)>& motion,
    double from,
    double to,
    Point& apex,
    std::array<double, 2>& radii,
    std::vector<Vector>& normals
) {
    int planes = 0;
    bool any = false;
    radii = {1e300, 0.0};
    for (int f = 0; f < solid.face_count(); ++f) {
        const Surface& s = solid.m_surfaces[solid.m_faces[f].surface_index];
        if (s.kind() == Surface::Kind::Sphere) {
            if (any && s.origin().distance(apex) > 1e-9 * (1.0 + s.radius()))
                return false;
            apex = s.origin();
            any = true;
            radii[0] = std::min(radii[0], s.radius());
            radii[1] = std::max(radii[1], s.radius());
        } else if (s.kind() == Surface::Kind::Plane) {
            ++planes;
        } else {
            return false;
        }
    }
    if (!any || planes < 3 || !(radii[0] > 0.0) || !(radii[1] > radii[0]))
        return false;
    const double near = 1e-9 * (1.0 + radii[1]);
    for (int f = 0; f < solid.face_count(); ++f) {
        const Surface& s = solid.m_surfaces[solid.m_faces[f].surface_index];
        if (s.kind() == Surface::Kind::Sphere
            && std::abs(s.radius() - radii[0]) > near
            && std::abs(s.radius() - radii[1]) > near)
            return false;
        if (s.kind() != Surface::Kind::Plane)
            continue;
        if (std::abs((s.origin() - apex).dot(s.z())) > near)
            return false;
        normals.push_back(s.z());
    }
    for (int k = 0; k <= 32; ++k) {
        if (motion(from + (to - from) * k / 32.0).transform_point(apex).distance(apex) > near)
            return false;
    }
    return static_cast<int>(normals.size()) == planes;
}

/// Collects and cyclically orders the outer-sphere corner rays of a pointed solid.
bool collect_pointed_rays(
    const BRep& solid,
    const Point& apex,
    double outer_r,
    const std::vector<Vector>& normals,
    std::vector<Vector>& rays
) {
    const double near = 1e-9 * (1.0 + outer_r);
    Vector axis(0, 0, 0);
    for (const BRepVertex& vertex : solid.m_vertices) {
        const Vector r = vertex.point - apex;
        int sides = 0;
        for (const Vector& normal : normals) {
            if (std::abs(r.dot(normal)) < near)
                ++sides;
        }
        if (std::abs(r.magnitude() - outer_r) >= near || sides < 2)
            continue;
        const Vector rn = r.normalized();
        bool dup = false;
        for (const Vector& o : rays) {
            if ((o - rn).magnitude() < 1e-9)
                dup = true;
        }
        if (!dup) {
            rays.push_back(rn);
            axis = axis + rn;
        }
    }
    if (rays.size() != normals.size() || axis.magnitude() < 1e-6)
        return false;
    axis = axis.normalized();
    Vector seed(0, 1, 0);
    if (std::abs(axis[0]) < 0.9)
        seed = Vector(1, 0, 0);
    const Vector ax = seed.cross(axis).normalized();
    const Vector ay = axis.cross(ax);
    std::sort(rays.begin(), rays.end(), RayAngleLess{ax, ay});
    for (size_t i = 0; i < rays.size(); ++i) {
        const Vector& r0 = rays[i];
        const Vector& r1 = rays[(i + 1) % rays.size()];
        bool shared = false;
        for (const Vector& normal : normals) {
            if (std::abs(r0.dot(normal)) < 1e-9 && std::abs(r1.dot(normal)) < 1e-9)
                shared = true;
        }
        if (!shared)
            return false;
    }
    return true;
}

/// Emits the inner and outer spherical cap faces of `build_pointed_shell`.
void add_pointed_spherical_caps(
    Shell& shell,
    const Point& apex,
    const std::array<double, 2>& radii,
    const Vector& g,
    const Vector& e2,
    const std::array<std::vector<int>, 2>& v,
    const std::array<std::vector<int>, 2>& e,
    const std::array<std::vector<NurbsCurve>, 2>& c
) {
    const int n = static_cast<int>(v[0].size());
    for (int side = 0; side < 2; ++side) {
        const Surface sphere = Surface::sphere(
            apex,
            e2,
            g * -1.0,
            radii[side]
        );
        std::vector<brep_make::Use> uses;
        std::vector<Point> around;
        for (int k = 0; k < n; ++k) {
            const std::pair<double, double> uv0 = sphere.closest_parameters(shell.at(v[side][k]));
            const std::pair<double, double> uv1 =
                sphere.closest_parameters(shell.at(v[side][(k + 1) % n]));
            const std::pair<double, double> uvm =
                sphere.closest_parameters(c[side][k].point_at_middle());
            uses.push_back({
                e[side][k],
                BRepOrientation::Forward,
                Point(uv0.first, uv0.second, 0.0),
                Point(uv1.first, uv1.second, 0.0),
                false,
            });
            around.push_back(uses.back().from);
            around.push_back(Point(uvm.first, uvm.second, 0.0));
        }
        double dir_s = 1.0;
        if (side == 0)
            dir_s = -1.0;
        shell.face(
            sphere,
            uses,
            g * dir_s,
            around
        );
    }
}

/// Fits scaled inner and outer spherical boundary arcs for `build_pointed_shell`.
void fit_pointed_shell_arcs(
    const Region& region,
    const Point& apex,
    const std::array<double, 2>& radii,
    const Vector& g,
    const Vector& e1,
    const Vector& e2,
    const std::vector<Point>& joints,
    const std::array<std::vector<int>, 2>& v,
    Shell& shell,
    std::array<std::vector<int>, 2>& e,
    std::array<std::vector<NurbsCurve>, 2>& c,
    std::vector<Vector>& outs
) {
    const std::vector<Piece>& loop = region.loops[0];
    const int n = static_cast<int>(loop.size());
    for (int k = 0; k < n; ++k) {
        const Arc& arc_k = region.arcs[loop[k].arc];
        const PointedArcEval eval{&region, &arc_k, g, e1, e2};
        double h_step = 4.0 * region.h;
        if (arc_k.straight)
            h_step = 1e-3;
        const NurbsCurve unit = fitted(
            eval,
            loop[k].a,
            loop[k].b,
            h_step,
            joints[k],
            joints[(k + 1) % n],
            1e-11
        );
        for (int side = 0; side < 2; ++side) {
            NurbsCurve curve = unit;
            for (int i = 0; i < curve.cv_count(); ++i)
                curve.set_cv(i, apex + (curve.get_cv(i) - Point(0, 0, 0)) * radii[side]);
            c[side].push_back(curve);
            e[side].push_back(shell.edge(curve, v[side][k], v[side][(k + 1) % n]));
        }
        const double mid = 0.5 * (loop[k].a + loop[k].b);
        const double d = 1e-3 * (loop[k].b - loop[k].a);
        outs.push_back((eval(mid + d) - eval(mid - d)).cross(eval(mid) - Point(0, 0, 0)));
    }
}

/// Builds the closed spherical-shell BRep between `radii[0]` and `radii[1]` from `region`.
BRep build_pointed_shell(
    const Region& region,
    const Point& apex,
    const std::array<double, 2>& radii,
    const Vector& g,
    const Vector& e1,
    const Vector& e2,
    double tolerance
) {
    const std::vector<Piece>& loop = region.loops[0];
    const int n = static_cast<int>(loop.size());
    Shell shell;
    shell.tolerance = tolerance;
    std::vector<Point> joints;
    for (const Piece& piece : loop) {
        const std::array<double, 2> p = region.arc_at(region.arcs[piece.arc], piece.a);
        const Vector r = (g + e1 * p[0] + e2 * p[1]).normalized();
        joints.push_back(Point(r[0], r[1], r[2]));
    }
    std::array<std::vector<int>, 2> v;
    for (int side = 0; side < 2; ++side) {
        for (const Point& j : joints)
            v[side].push_back(shell.vertex(apex + (j - Point(0, 0, 0)) * radii[side]));
    }
    std::array<std::vector<int>, 2> e;
    std::array<std::vector<NurbsCurve>, 2> c;
    std::vector<Vector> outs;
    fit_pointed_shell_arcs(
        region,
        apex,
        radii,
        g,
        e1,
        e2,
        joints,
        v,
        shell,
        e,
        c,
        outs
    );
    for (int k = 0; k < n; ++k)
        add_ruled_quad_face(
            shell,
            c[0][k],
            c[1][k],
            e[0][k],
            e[1][k],
            {v[0][k], v[0][(k + 1) % n], v[1][(k + 1) % n], v[1][k]},
            outs[k]
        );
    add_pointed_spherical_caps(
        shell,
        apex,
        radii,
        g,
        e2,
        v,
        e,
        c
    );
    brep_make::solid(shell.b, shell.faces, "The swept solid");
    return shell.b;
}

/// Computes the central gnomonic projection frame `(g, e1, e2)` and orients `rays` CCW.
void build_pointed_frame_and_orient_rays(
    const std::function<Xform(double)>& motion,
    double from,
    double to,
    std::vector<Vector>& rays,
    Vector& g,
    Vector& e1,
    Vector& e2
) {
    Vector middle(0, 0, 0);
    for (int k = 0; k <= 64; ++k) {
        const Xform mk = motion(from + (to - from) * k / 64.0);
        for (const Vector& r : rays)
            middle = middle + mk.transform_vector(r);
    }
    need(
        middle.magnitude() > 1e-6,
        "A pointed solid turns too far about its point for one map of the sphere"
    );
    g = middle.normalized();
    Vector seed(0, 1, 0);
    if (std::abs(g[0]) < 0.9)
        seed = Vector(1, 0, 0);
    e1 = seed.cross(g).normalized();
    e2 = g.cross(e1);
    const Xform m_from = motion(from);
    double turn = 0.0;
    for (size_t i = 0; i < rays.size(); ++i) {
        const Vector r0 = m_from.transform_vector(rays[i]);
        const Vector r1 = m_from.transform_vector(rays[(i + 1) % rays.size()]);
        need(
            r0.dot(g) > 0.2 && r1.dot(g) > 0.2,
            "A pointed solid turns too far about its point for one map of the sphere"
        );
        const std::array<double, 2> q0{r0.dot(e1) / r0.dot(g), r0.dot(e2) / r0.dot(g)};
        const std::array<double, 2> q1{r1.dot(e1) / r1.dot(g), r1.dot(e2) / r1.dot(g)};
        turn += det(q0, q1);
    }
    if (turn < 0.0)
        std::reverse(rays.begin(), rays.end());
}

/// Sweeps a radial cone frustum between concentric spheres under a fixed-apex motion.
bool pointed(
    const BRep& solid,
    const std::function<Xform(double)>& motion,
    double from,
    double to,
    double tolerance,
    BRep& result
) {
    Point apex;
    std::array<double, 2> radii{};
    std::vector<Vector> normals;
    if (!inspect_pointed_solid(
            solid,
            motion,
            from,
            to,
            apex,
            radii,
            normals))
        return false;
    std::vector<Vector> rays;
    if (!collect_pointed_rays(
            solid,
            apex,
            radii[1],
            normals,
            rays))
        return false;
    Vector g;
    Vector e1;
    Vector e2;
    build_pointed_frame_and_orient_rays(
        motion,
        from,
        to,
        rays,
        g,
        e1,
        e2
    );
    Region region;
    region.motion = &motion;
    region.projective = true;
    region.ex = e1;
    region.ey = e2;
    region.g_axis = g;
    region.cone_rays = &rays;
    region.n = static_cast<int>(rays.size());
    region.t0 = from;
    region.t1 = to;
    region.build();
    need(
        region.loops.size() == 1 && region.area(region.loops[0]) > 0.0,
        "A pointed solid sweeps a region with a hole or in parts"
    );
    result = build_pointed_shell(
        region,
        apex,
        radii,
        g,
        e1,
        e2,
        tolerance
    );
    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
// Greville quintic spline and surface interpolation
// ═══════════════════════════════════════════════════════════════════════════

/// Quintic B-spline Greville interpolation solver over `count` uniform spans on `[0, 1]`.
struct Greville {
    int size = 0;              // Control-point count (`count + 5`)
    std::vector<double> knots; // Clamped uniform knot vector
    std::vector<double> sites; // Greville abscissae
    std::vector<double> lu;    // In-place LU-factored collocation matrix
    std::vector<int> pivot;    // Row pivot permutation indices

    /// Constructs knots, Greville abscissae, and the LU-factored collocation matrix.
    explicit Greville(int count)
        : size(count + 5),
          knots(6, 0.0),
          lu(static_cast<size_t>(size) * size, 0.0),
          pivot(size) {
        init_collocation(count);
        factor_lu();
    }

    /// Evaluates the 6 non-zero quintic B-spline basis functions at `x`.
    int basis(double x, std::array<double, 6>& values) const {
        int span = 5;
        while (span < size - 1 && knots[span + 1] <= x)
            ++span;
        std::array<double, 6> left{};
        std::array<double, 6> right{};
        values[0] = 1.0;
        for (int j = 1; j <= 5; ++j) {
            left[j] = x - knots[span + 1 - j];
            right[j] = knots[span + j] - x;
            double saved = 0.0;
            for (int r = 0; r < j; ++r) {
                const double t = values[r] / (right[r + 1] + left[j - r]);
                values[r] = saved + right[r + 1] * t;
                saved = left[j - r] * t;
            }
            values[j] = saved;
        }
        return span - 5;
    }

    /// Populates the clamped knot vector, Greville sites, and basis collocation rows.
    void init_collocation(int count) {
        for (int j = 1; j < count; ++j)
            knots.push_back(static_cast<double>(j) / count);
        knots.insert(knots.end(), 6, 1.0);
        for (int i = 0; i < size; ++i) {
            double g = 0.0;
            for (int k = 1; k <= 5; ++k)
                g += knots[i + k] / 5.0;
            sites.push_back(g);
            std::array<double, 6> values{};
            const int first = basis(g, values);
            for (int j = 0; j <= 5; ++j)
                lu[static_cast<size_t>(i) * size + first + j] = values[j];
        }
    }

    /// Performs partial-pivoting LU factorization of `lu`.
    void factor_lu() {
        for (int k = 0; k < size; ++k) {
            pivot[k] = k;
            for (int i = k + 1; i < size; ++i) {
                if (std::abs(lu[static_cast<size_t>(i) * size + k])
                    > std::abs(lu[static_cast<size_t>(pivot[k]) * size + k]))
                    pivot[k] = i;
            }
            std::swap_ranges(
                lu.begin() + static_cast<size_t>(k) * size + k,
                lu.begin() + static_cast<size_t>(k + 1) * size,
                lu.begin() + static_cast<size_t>(pivot[k]) * size + k
            );
            for (int i = k + 1; i < size; ++i) {
                const size_t row_i = static_cast<size_t>(i) * size;
                const size_t row_k = static_cast<size_t>(k) * size;
                lu[row_i + k] /= lu[row_k + k];
                const double m = lu[row_i + k];
                for (int j = k + 1; j < size; ++j)
                    lu[row_i + j] -= m * lu[row_k + j];
            }
        }
    }

    /// Solves for 3D control points `v` in place from Greville site values.
    void solve(std::vector<Point>& v) const {
        for (int k = 0; k < size; ++k) {
            std::swap(v[k], v[pivot[k]]);
            for (int i = k + 1; i < size; ++i)
                v[i] = v[i] + (v[k] - Point(0, 0, 0)) * -lu[static_cast<size_t>(i) * size + k];
        }
        for (int k = size - 1; k >= 0; --k) {
            Vector s = v[k] - Point(0, 0, 0);
            for (int j = k + 1; j < size; ++j)
                s = s - (v[j] - Point(0, 0, 0)) * lu[static_cast<size_t>(k) * size + j];
            v[k] = Point(0, 0, 0) + s * (1.0 / lu[static_cast<size_t>(k) * size + k]);
        }
    }
};

/// Quantizes a `[0, 1]` parameter to a 1e-14 integer key for Greville reuse.
long long quantize_unit_site(double x) {
    return std::llround(x * 1e14);
}

/// Evaluates `f(u, v)` with memoization across adaptive Greville surface rounds.
const Point& eval_cached_2d(
    const std::function<Point(double, double)>& f,
    double u,
    double v,
    std::map<std::pair<long long, long long>, Point>& cache
) {
    const std::pair<long long, long long> key{quantize_unit_site(u), quantize_unit_site(v)};
    std::map<std::pair<long long, long long>, Point>::iterator it = cache.find(key);
    if (it == cache.end())
        it = cache.emplace(key, f(u, v)).first;
    return it->second;
}

/// Measures directional Greville midpoint errors `(off_u, off_v)` of `s` against `f`.
std::array<double, 2> measure_greville_off(
    const NurbsSurface& s,
    const Greville& gu,
    const Greville& gv,
    const std::function<Point(double, double)>& f,
    std::map<std::pair<long long, long long>, Point>& cache
) {
    std::array<double, 2> off{0.0, 0.0};
    for (int i = 0; i + 1 < gu.size; ++i) {
        const double u = 0.5 * (gu.sites[i] + gu.sites[i + 1]);
        for (int j = 0; j < gv.size; j += 2) {
            const Point exact = eval_cached_2d(
                f,
                u,
                gv.sites[j],
                cache
            );
            off[0] = std::max(off[0], s.point_at(u, gv.sites[j]).distance(exact));
        }
    }
    for (int i = 0; i < gu.size; i += 2) {
        for (int j = 0; j + 1 < gv.size; ++j) {
            const double v = 0.5 * (gv.sites[j] + gv.sites[j + 1]);
            const Point exact = eval_cached_2d(
                f,
                gu.sites[i],
                v,
                cache
            );
            off[1] = std::max(off[1], s.point_at(gu.sites[i], v).distance(exact));
        }
    }
    return off;
}

/// Interpolates a tensor-product quintic NURBS surface through `f` on `[0, 1]^2`.
NurbsSurface through(const std::function<Point(double, double)>& f, double tolerance) {
    std::array<int, 2> count{2, 2};
    std::map<std::pair<long long, long long>, Point> cache;
    for (int round = 0; round < 12; ++round) {
        const Greville gu(count[0]);
        const Greville gv(count[1]);
        std::vector<std::vector<Point>> cv(gu.size, std::vector<Point>(gv.size));
        for (int i = 0; i < gu.size; ++i) {
            for (int j = 0; j < gv.size; ++j)
                cv[i][j] = eval_cached_2d(
                    f,
                    gu.sites[i],
                    gv.sites[j],
                    cache
                );
            gv.solve(cv[i]);
        }
        std::vector<Point> column(gu.size);
        for (int j = 0; j < gv.size; ++j) {
            for (int i = 0; i < gu.size; ++i)
                column[i] = cv[i][j];
            gu.solve(column);
            for (int i = 0; i < gu.size; ++i)
                cv[i][j] = column[i];
        }
        NurbsSurface s(
            3,
            false,
            6,
            6,
            gu.size,
            gv.size
        );
        s.m_nurbsknot[0].assign(gu.knots.begin() + 1, gu.knots.end() - 1);
        s.m_nurbsknot[1].assign(gv.knots.begin() + 1, gv.knots.end() - 1);
        for (int i = 0; i < gu.size; ++i) {
            for (int j = 0; j < gv.size; ++j)
                s.set_cv(i, j, cv[i][j]);
        }
        const std::array<double, 2> off = measure_greville_off(
            s,
            gu,
            gv,
            f,
            cache
        );
        if (off[0] <= tolerance && off[1] <= tolerance) {
            need(s.is_valid(), "A hobbed surface could not be made");
            return s;
        }
        for (int k = 0; k < 2; ++k) {
            if (off[k] > tolerance)
                count[k] = std::min(512, 2 * count[k]);
        }
    }
    throw std::runtime_error("A hobbed surface could not be fitted to the tolerance");
}

/// Interpolates a quintic NURBS curve through `f` on `[0, 1]` within `tolerance`.
NurbsCurve curve_through(const std::function<Point(double)>& f, double tolerance) {
    std::map<double, Point> cache;
    for (int count = 2; count <= 512; count *= 2) {
        const Greville g(count);
        std::vector<Point> cv(g.size);
        for (int i = 0; i < g.size; ++i)
            cv[i] = eval_cached_1d(f, g.sites[i], cache);
        g.solve(cv);
        NurbsCurve c(
            3,
            false,
            6,
            g.size
        );
        c.m_nurbsknot.assign(g.knots.begin() + 1, g.knots.end() - 1);
        for (int i = 0; i < g.size; ++i)
            c.set_cv(i, cv[i]);
        double off = 0.0;
        for (int i = 0; i + 1 < g.size; ++i) {
            const double u = 0.5 * (g.sites[i] + g.sites[i + 1]);
            off = std::max(off, c.point_at(u).distance(eval_cached_1d(f, u, cache)));
        }
        if (off <= tolerance) {
            need(c.is_valid(), "A hobbed curve could not be made");
            return c;
        }
    }
    throw std::runtime_error("A hobbed curve could not be fitted to the tolerance");
}

// ═══════════════════════════════════════════════════════════════════════════
// Face-gear hobbing (`hob_face`)
// ═══════════════════════════════════════════════════════════════════════════

/// Per-tooth topology and transformed surfaces for a hobbed face gear.
struct FaceSpace {
    Xform turn;                             // Tooth rotation about the gear axis
    NurbsSurface fl_srf;                    // Transformed slot-floor surface
    NurbsSurface lo_srf;                    // Transformed right tip-corner fillet surface
    NurbsSurface rfl_srf;                   // Transformed right flank envelope surface
    NurbsSurface lhi_srf;                   // Transformed left tip-corner wall surface
    NurbsSurface lfl_srf;                   // Transformed left flank envelope surface
    std::array<std::array<int, 2>, 2> v_fl{}; // Floor corner vertices `[side][rim]`
    std::array<int, 2> v_jr{};              // Right fillet-to-flank join vertices `[rim]`
    std::array<std::array<int, 2>, 2> v_top{}; // Top rim vertices `[side][rim]`
    int v_crest_in = -1;                    // Pointed crest inner-rim vertex
    int v_crest_top = -1;                   // Pointed crest top-face vertex
    int v_cl_top = -1;                      // Left-flank crossing top vertex
    int v_cl_out = -1;                      // Left-flank crossing outer-rim vertex
    std::array<int, 2> e_fl{};              // Radial floor edges `[side]`
    std::array<int, 2> e_fl_arc{};          // Rim circular floor arcs `[rim]`
    int e_jr = -1;                          // Right fillet-to-flank join edge
    std::array<int, 2> e_lo_rim{};          // Right fillet rim edges `[rim]`
    std::array<int, 2> e_rfl_rim{};         // Right flank rim edges `[rim]`
    std::array<int, 2> e_lhi_rim{};         // Left tip-corner rim edges `[rim]`
    int e_lfl_rim1 = -1;                    // Left flank outer-rim edge
    int e_crest = -1;                       // Pointed tooth crest edge
    int e_cross_l = -1;                     // Left-flank crossing curve edge
    int e_top_r = -1;                       // Right tooth-top edge
    int e_top_l0 = -1;                      // Inner/main left tooth-top edge
    int e_top_l1 = -1;                      // Outer crossed left tooth-top edge
    std::array<int, 2> e_top_arc{-1, -1};   // Tooth-top rim circular arcs `[rim]`
};

/// Rim boundary step along the inner or outer cylinder of a hobbed face gear.
struct RimChainStep {
    int eid = -1;                           // Edge index in `shell.b`
    BRepOrientation ori = BRepOrientation::Forward; // Traversal orientation
    int va = -1;                            // Start vertex index
    int vb = -1;                            // End vertex index
    Point uva;                              // Cylinder UV at start vertex
    Point uvb;                              // Cylinder UV at end vertex
};

/// State, envelope kinematics, and BRep assembly for hobbing a face gear.
struct HobFaceBuilder {
    const BRep& blank;          // Target ring or general blank solid
    Point origin;               // Blank axis origin
    Vector ez;                  // Blank unit rotation axis
    Vector e;                   // Worm unit rotation axis
    Vector d;                   // Offset unit axis `ez x e`
    double a = 0.0;             // Worm-to-gear axis offset
    double h = 0.0;             // Worm axis height above `origin`
    double x0 = 0.0;            // Worm origin axial coordinate along `e`
    int teeth = 0;              // Gear tooth count
    double worm_from = 0.0;     // Worm active axial start
    double worm_to = 0.0;       // Worm active axial end
    double lead = 0.0;          // Worm axial lead per turn
    double pitch = 0.0;         // Worm reference pitch radius
    double width = 0.0;         // Worm thread axial width at pitch radius
    double addendum = 0.0;      // Worm thread addendum
    double dedendum = 0.0;      // Worm thread dedendum
    double pressure = 0.0;      // Thread axial pressure angle
    double taper = 0.0;         // Worm conical taper half-angle
    double rho_lo_mesh = 0.0;   // Blank mesh minimum radius
    double rho_hi_mesh = 0.0;   // Blank mesh maximum radius
    double z_lo_mesh = 0.0;     // Blank mesh minimum Z
    double z_hi_mesh = 0.0;     // Blank mesh maximum Z
    double tolerance = 1e-7;    // Modeling tolerance
    double lambda = 0.0;        // Reduced lead `lead / (2 pi)`
    double rp_gear = 0.0;       // Gear reference radius `teeth * lambda`
    double ta = 0.0;            // `tan(pressure)`
    double tt = 0.0;            // `tan(taper)`
    double r_in = 0.0;          // Ring construction inner radius
    double r_out = 0.0;         // Ring construction outer radius
    double z_bot = 0.0;         // Ring construction bottom Z
    double z_top_in = 0.0;      // Ring top Z at `r_in`
    double z_top_out = 0.0;     // Ring top Z at `r_out`
    bool ring = false;          // True when blank is an exact 4-face coaxial ring
    bool has_cross_L = false;   // True when left flank crosses the tip corner
    double rho_cross_L = 0.0;   // Radius where left-flank crossing begins
    double delta_fold_L = 0.0;  // Fold padding depth for left-flank domain
    double pitch_angle = 0.0;   // Angular tooth pitch `2 pi / teeth`
    bool is_pointed = false;    // True when inner tooth tips meet at a crest
    double rho_pt = 0.0;        // Radius where pointed tooth crest reaches top face
    double u_pt = 0.0;          // Normalized radial parameter of `rho_pt`
    double v_cr0_r = 1.0;       // Right-flank `v` parameter of crest at `r_in`
    double v_cr0_l = 1.0;       // Left-wall `v` parameter of crest at `r_in`
    double u_cl = 1.0;          // Normalized radial parameter of `rho_cross_L`
    double v_cl1 = 1.0;         // Left-wall `v` parameter of crossing at `r_out`
    NurbsSurface s_floor{};     // Fitted space-0 floor surface
    NurbsSurface s_lo{};        // Fitted space-0 right fillet surface
    NurbsSurface s_rfl{};       // Fitted space-0 right flank surface
    NurbsSurface s_lhi{};       // Fitted space-0 left tip-corner surface
    NurbsSurface s_lfl{};       // Fitted space-0 left flank surface
    NurbsCurve c_crest{};       // Fitted pointed tooth crest 3D curve
    NurbsCurve c_rfl_rim0{};    // Fitted inner-rim right-flank trimmed curve
    NurbsCurve c_lhi_rim0{};    // Fitted inner-rim left-wall trimmed curve
    NurbsCurve c_top_r{};       // Fitted top right-flank trimmed curve
    NurbsCurve c_top_l0{};      // Fitted top left-wall trimmed curve
    NurbsCurve c_top_l1{};      // Fitted top left-flank iso-curve
    NurbsCurve c_lhi_rim1{};    // Fitted outer-rim left-wall trimmed curve
    NurbsCurve c_cross_l{};     // Fitted left-flank crossing 3D curve
    Curve2d pc_crest_r{};       // Crest pcurve on `s_rfl`
    Curve2d pc_crest_l{};       // Crest pcurve on `s_lhi`
    Curve2d pc_cross_hi{};      // Left-crossing pcurve on `s_lhi`
    Curve2d pc_cross_fl{};      // Left-crossing pcurve on `s_lfl`
    mutable double cache_zf_r = -1.0;  // Cached radius for `z_floor_and_alpha`
    mutable double cache_zf_z = 0.0;   // Cached floor height
    mutable double cache_zf_a = 0.0;   // Cached floor angle
    mutable double cache_zr_r = -1.0;  // Cached radius for `z_join_R`
    mutable double cache_zr_z = 0.0;   // Cached right-flank join height
    mutable double cache_zcl_r = -1.0; // Cached radius for `z_cross_L`
    mutable double cache_zcl_z = 0.0;  // Cached left-flank crossing height
    mutable double cache_zcr_r = -1.0; // Cached radius for `z_crest`
    mutable double cache_zcr_z = 0.0;  // Cached pointed crest height

    /// Returns thread half-width at radial offset `delta` from the worm pitch cone.
    double hw_of(double delta) const {
        return 0.5 * width - delta * ta;
    }

    /// Returns the linear top-face height at radius `rho`.
    double z_top(double rho) const {
        return z_top_in + (z_top_out - z_top_in) * ((rho - r_in) / (r_out - r_in));
    }

    /// Maps normalized radial coordinate `u in [0, 1]` to radius `rho`.
    double r_at(double u) const {
        return r_in + (r_out - r_in) * u;
    }

    /// Evaluates cylindrical coordinates `(rho, phi, z)` in the blank's 3D frame.
    Point cyl_pt(double rho, double phi, double z) const {
        return origin + (e * std::cos(phi) + d * std::sin(phi)) * rho + ez * z;
    }

    /// Returns the single-crossing angular window `[lo, hi]` spanned by the worm at `rho`.
    std::pair<double, double> alpha_window(double rho) const {
        const double c0 = std::clamp((x0 + worm_from) / rho, -1.0, 1.0);
        const double c1 = std::clamp((x0 + worm_to) / rho, -1.0, 1.0);
        need(c1 > c0 + 1e-9, "The worm does not span the blank's radii");
        const double hi = std::acos(c0);
        double lo = -hi;
        if (c1 < 1.0 - 1e-14)
            lo = std::acos(c1);
        return {lo, hi};
    }

    /// Tests whether `blank` is an exact 4-face coaxial ring and populates its bounds.
    bool try_detect_exact_ring() {
        if (blank.face_count() != 4)
            return false;
        std::vector<double> cyl_r;
        bool has_bot = false;
        bool has_top = false;
        int top_f = -1;
        const double near = 1e-8 * (1.0 + rho_hi_mesh);
        for (int f = 0; f < 4; ++f) {
            const Surface& s = blank.m_surfaces[blank.m_faces[f].surface_index];
            const Vector q = s.origin() - origin;
            const double zs = q.dot(ez);
            if (std::abs(std::abs(s.z().dot(ez)) - 1.0) >= 1e-11)
                return false;
            if (s.kind() == Surface::Kind::Cylinder && (q - ez * zs).magnitude() < near) {
                cyl_r.push_back(s.radius());
            } else if (s.kind() == Surface::Kind::Plane) {
                if (std::abs(zs - z_lo_mesh) < 1e-3 * (1.0 + rho_hi_mesh) && !has_bot) {
                    z_bot = zs;
                    has_bot = true;
                } else {
                    top_f = f;
                    has_top = true;
                }
            } else if (s.kind() == Surface::Kind::Cone && (q - ez * zs).magnitude() < near) {
                top_f = f;
                has_top = true;
            } else {
                return false;
            }
        }
        if (cyl_r.size() != 2 || !has_bot || !has_top)
            return false;
        std::sort(cyl_r.begin(), cyl_r.end());
        r_in = cyl_r[0];
        r_out = cyl_r[1];
        const Surface& ts = blank.m_surfaces[blank.m_faces[top_f].surface_index];
        if (ts.kind() == Surface::Kind::Plane) {
            z_top_in = (ts.origin() - origin).dot(ez);
            z_top_out = z_top_in;
        } else {
            const double zc = (ts.origin() - origin).dot(ez);
            double sz = -1.0;
            if (ts.z().dot(ez) >= 0.0)
                sz = 1.0;
            const double tc = std::tan(ts.minor());
            need(std::abs(tc) > 1e-12, "Degenerate cone top face");
            z_top_in = zc + sz * (r_in - ts.radius()) / tc;
            z_top_out = zc + sz * (r_out - ts.radius()) / tc;
        }
        return r_in > tolerance
            && r_out > r_in + tolerance
            && z_top_in > z_bot + tolerance
            && z_top_out > z_bot + tolerance;
    }

    /// Recognizes an exact 4-face coaxial ring blank or pads the blank mesh bounds.
    void detect_ring_blank() {
        z_bot = z_lo_mesh;
        z_top_in = z_hi_mesh;
        z_top_out = z_hi_mesh;
        ring = try_detect_exact_ring();
        if (!ring) {
            double vmin_r = 1e300;
            for (const BRepVertex& v : blank.m_vertices) {
                const Vector q = v.point - origin;
                vmin_r = std::min(vmin_r, (q - ez * q.dot(ez)).magnitude());
            }
            const double r_hole = std::min(rho_lo_mesh, vmin_r);
            need(r_hole > 2.0 * tolerance, "A face gear's blank must be a ring about its axis");
            double ref_span = rho_hi_mesh;
            if (r_hole > 0.0)
                ref_span = std::min(r_hole, rho_hi_mesh - r_hole);
            const double margin = 0.01 * ref_span;
            r_in = std::max(tolerance, r_hole - margin);
            r_out = rho_hi_mesh + margin;
            z_bot = z_lo_mesh - margin;
            z_top_in = z_hi_mesh + margin;
            z_top_out = z_hi_mesh + margin;
        }
    }

    /// Validates that worm ends, core, and crossings clear the blank ring geometry.
    void validate_worm_clearance() const {
        need(
            h > z_top_in && h > z_top_out,
            "A worm over a face gear must lie above the blank's face"
        );
        for (double xw : {worm_from, worm_to}) {
            const double rp_w = pitch + xw * tt;
            const double rt_w = rp_w + addendum;
            const double rr_w = rp_w - dedendum;
            const double x_abs = x0 + xw;
            for (int i = 0; i <= 720; ++i) {
                for (int k = 0; k <= 4; ++k) {
                    const double r = rr_w + (rt_w - rr_w) * k / 4.0;
                    const double th = 2.0 * std::numbers::pi * i / 720.0;
                    const double z = h + r * std::sin(th);
                    const double rho = std::hypot(x_abs, a + r * std::cos(th));
                    need(
                        rho < r_in || rho > r_out || z < z_bot || z > z_top(rho),
                        "The worm's ends reach the blank"
                    );
                }
            }
        }
        for (int ir = 0; ir <= 32; ++ir) {
            const double rho = r_in + (r_out - r_in) * ir / 32.0;
            const double zt = z_top(rho);
            for (int ia = 0; ia < 720; ++ia) {
                const double al = -std::numbers::pi + 2.0 * std::numbers::pi * ia / 720.0;
                const double xw = rho * std::cos(al) - x0;
                if (xw < worm_from || xw > worm_to)
                    continue;
                const double y = rho * std::sin(al);
                const double rp_w = pitch + xw * tt;
                const double rt_w = rp_w + addendum;
                const double rr_w = rp_w - dedendum;
                need(std::hypot(y - a, zt - h) > rr_w, "The worm's core reaches the blank");
                if (rt_w > std::abs(y - a)) {
                    const std::pair<double, double> win = alpha_window(rho);
                    const double z_tip = h - std::sqrt(rt_w * rt_w - (y - a) * (y - a));
                    if (z_tip < zt)
                        need(
                            al >= win.first - 1e-6 && al <= win.second + 1e-6,
                            "The worm crosses the ring blank more than once"
                        );
                }
            }
        }
    }

    /// Evaluates the conical crest floor derivative with respect to `u` at radius `rho`.
    double crest_floor_deriv(double rho, double u) const {
        const double ca = std::cos(u);
        const double sa = std::sin(u);
        const double rt_u = pitch + addendum + (rho * ca - x0) * tt;
        return rt_u * (-rho * sa * tt) - (rho * sa - a) * (rho * ca);
    }

    /// Computes and caches the slot floor height and contact angle at radius `rho`.
    std::pair<double, double> z_floor_and_alpha(double rho) const {
        if (rho == cache_zf_r)
            return {cache_zf_z, cache_zf_a};
        double zf = 0.0;
        double af = 0.0;
        if (taper == 0.0) {
            need(a < rho, "The worm's crest does not reach the ring blank");
            af = std::asin(a / rho);
            zf = h - (pitch + addendum);
        } else {
            const std::pair<double, double> win = alpha_window(rho);
            double lo = win.first;
            double hi = win.second;
            need(
                crest_floor_deriv(rho, lo) > 0.0 && crest_floor_deriv(rho, hi) < 0.0,
                "The worm's conical crest has no floor across the blank"
            );
            for (int it = 0; it < 64; ++it) {
                const double m = 0.5 * (lo + hi);
                if (crest_floor_deriv(rho, m) > 0.0)
                    lo = m;
                else
                    hi = m;
            }
            af = 0.5 * (lo + hi);
            const double rt_u = pitch + addendum + (rho * std::cos(af) - x0) * tt;
            const double py = rho * std::sin(af) - a;
            need(rt_u > std::abs(py), "The worm does not reach the blank");
            zf = h - std::sqrt(rt_u * rt_u - py * py);
        }
        cache_zf_r = rho;
        cache_zf_z = zf;
        cache_zf_a = af;
        return {zf, af};
    }

    /// Returns the active tip-circle angular interval `[a0, a1]` at `(rho, z)`.
    std::pair<double, double> active_alpha(double rho, double z) const {
        const std::pair<double, double> fa = z_floor_and_alpha(rho);
        if (z <= fa.first + 1e-15)
            return {fa.second, fa.second};
        const double dz = z - h;
        if (taper == 0.0) {
            const double rt = pitch + addendum;
            const double ym = std::sqrt(std::max(0.0, rt * rt - dz * dz));
            return {
                std::asin(std::clamp((a - ym) / rho, -1.0, 1.0)),
                std::asin(std::clamp((a + ym) / rho, -1.0, 1.0)),
            };
        }
        const std::pair<double, double> win = alpha_window(rho);
        double lo = win.first;
        double hi = fa.second;
        for (int it = 0; it < 60; ++it) {
            const double m = 0.5 * (lo + hi);
            const double rt_m = pitch + addendum + (rho * std::cos(m) - x0) * tt;
            const double fn_m = std::hypot(rho * std::sin(m) - a, dz) - rt_m;
            if (fn_m > 0.0)
                lo = m;
            else
                hi = m;
        }
        const double a0 = 0.5 * (lo + hi);
        lo = fa.second;
        hi = win.second;
        for (int it = 0; it < 60; ++it) {
            const double m = 0.5 * (lo + hi);
            const double rt_m = pitch + addendum + (rho * std::cos(m) - x0) * tt;
            const double fn_m = std::hypot(rho * std::sin(m) - a, dz) - rt_m;
            if (fn_m <= 0.0)
                lo = m;
            else
                hi = m;
        }
        return {a0, 0.5 * (lo + hi)};
    }

    /// Evaluates gear azimuth `phi` on flank `sigma` (`+1` or `-1`) at `(rho, z, al)`.
    double phi_at(
        int sigma,
        double rho,
        double z,
        double al
    ) const {
        const double dz = z - h;
        const double ca = std::cos(al);
        const double sa = std::sin(al);
        const double xw = rho * ca - x0;
        const double py = rho * sa - a;
        const double r = std::hypot(py, dz);
        const double rp_w = pitch + xw * tt;
        return al + (xw - lambda * std::atan2(dz, py) + sigma * hw_of(r - rp_w)) / rp_gear;
    }

    /// Evaluates `d(phi)/d(al)` on flank `sigma` (`+1` or `-1`) at `(rho, z, al)`.
    double dphi_at(
        int sigma,
        double rho,
        double z,
        double al
    ) const {
        const double dz = z - h;
        const double ca = std::cos(al);
        const double sa = std::sin(al);
        const double dx = -rho * sa;
        const double dy = rho * ca;
        const double py = rho * sa - a;
        const double r = std::hypot(py, dz);
        const double dr = (py * dy) / r;
        const double dhw = -(dr - dx * tt) * ta;
        const double dth = (-dz * dy) / (r * r);
        return 1.0 + (dx - lambda * dth + sigma * dhw) / rp_gear;
    }

    /// Returns the height `z` at radius `rho` where the right flank joins the tip fillet.
    double z_join_R(double rho) const {
        if (rho == cache_zr_r)
            return cache_zr_z;
        const double zf = z_floor_and_alpha(rho).first;
        const double zt = z_top(rho);
        double lo = zf + 1e-12 * (zt - zf);
        double hi = zt;
        const double d_lo = dphi_at(
            1,
            rho,
            lo,
            active_alpha(rho, lo).first
        );
        const double d_hi = dphi_at(
            1,
            rho,
            hi,
            active_alpha(rho, hi).first
        );
        need(
            d_lo < 0.0 && d_hi > 0.0,
            "The thread's trailing flank does not join its tip corner across the blank"
        );
        for (int it = 0; it < 64; ++it) {
            const double m = 0.5 * (lo + hi);
            const double dm = dphi_at(
                1,
                rho,
                m,
                active_alpha(rho, m).first
            );
            if (dm < 0.0)
                lo = m;
            else
                hi = m;
        }
        cache_zr_r = rho;
        cache_zr_z = 0.5 * (lo + hi);
        return cache_zr_z;
    }

    /// Solves for the stationary-azimuth envelope angle on the right flank at `(rho, z)`.
    double alpha_flank_R(double rho, double z) const {
        const std::pair<double, double> aa = active_alpha(rho, z);
        if (z <= z_join_R(rho) + 1e-14)
            return aa.first;
        double lo = aa.first;
        double hi = aa.second;
        if (dphi_at(
            1,
            rho,
            z,
            hi
        ) >= 0.0) {
            constexpr int m = 32;
            for (int i = 0; i < m; ++i) {
                const double u0 = aa.first + (aa.second - aa.first) * i / m;
                const double u1 = aa.first + (aa.second - aa.first) * (i + 1) / m;
                if (dphi_at(
                    1,
                    rho,
                    z,
                    u0
                ) >= 0.0 && dphi_at(
                    1,
                    rho,
                    z,
                    u1
                ) <= 0.0) {
                    lo = u0;
                    hi = u1;
                    break;
                }
            }
        }
        for (int it = 0; it < 60; ++it) {
            const double mid = 0.5 * (lo + hi);
            if (dphi_at(
                1,
                rho,
                z,
                mid
            ) >= 0.0)
                lo = mid;
            else
                hi = mid;
        }
        return 0.5 * (lo + hi);
    }

    /// Searches for a stationary-azimuth envelope root on the left flank at `(rho, z)`.
    bool find_flank_L(double rho, double z, double& al_out) const {
        const std::pair<double, double> aa = active_alpha(rho, z);
        if (aa.second - aa.first < 1e-13)
            return false;
        constexpr int m = 64;
        double prev_u = aa.first;
        double prev_d = dphi_at(
            -1,
            rho,
            z,
            aa.first
        );
        for (int i = 1; i <= m; ++i) {
            const double u = aa.first + (aa.second - aa.first) * i / m;
            const double d_val = dphi_at(
                -1,
                rho,
                z,
                u
            );
            if (prev_d < 0.0 && d_val >= 0.0) {
                double lo = prev_u;
                double hi = u;
                for (int it = 0; it < 60; ++it) {
                    const double mid = 0.5 * (lo + hi);
                    if (dphi_at(
                        -1,
                        rho,
                        z,
                        mid
                    ) < 0.0)
                        lo = mid;
                    else
                        hi = mid;
                }
                al_out = 0.5 * (lo + hi);
                return true;
            }
            prev_u = u;
            prev_d = d_val;
        }
        return false;
    }

    /// Evaluates the active right-side boundary azimuth at `(rho, z)`.
    double phi_R(double rho, double z) const {
        if (z <= z_join_R(rho))
            return phi_at(
                1,
                rho,
                z,
                active_alpha(rho, z).first
            );
        return phi_at(
            1,
            rho,
            z,
            alpha_flank_R(rho, z)
        );
    }

    /// Evaluates the active left-side boundary azimuth at `(rho, z)`.
    double phi_L(double rho, double z) const {
        const double ah = active_alpha(rho, z).second;
        double p = phi_at(
            -1,
            rho,
            z,
            ah
        );
        double afr = 0.0;
        if (find_flank_L(rho, z, afr))
            p = std::min(p, phi_at(
                -1,
                rho,
                z,
                afr
            ));
        return p;
    }

    /// Returns the azimuth difference between the left-flank envelope and tip corner.
    double gap_cross_L(double rho, double z) const {
        double afr = 0.0;
        if (!find_flank_L(rho, z, afr))
            return 1.0;
        return phi_at(
            -1,
            rho,
            z,
            afr
        ) - phi_at(
            -1,
            rho,
            z,
            active_alpha(rho, z).second
        );
    }

    /// Returns the height `z` at radius `rho` where the left flank crosses the tip corner.
    double z_cross_L(double rho) const {
        if (rho <= rho_cross_L + 1e-14)
            return z_top(rho_cross_L);
        if (rho == cache_zcl_r)
            return cache_zcl_z;
        double lo = z_floor_and_alpha(rho).first;
        double hi = z_top(rho);
        for (int it = 0; it < 64; ++it) {
            const double m = 0.5 * (lo + hi);
            if (gap_cross_L(rho, m) > 0.0)
                lo = m;
            else
                hi = m;
        }
        cache_zcl_r = rho;
        cache_zcl_z = 0.5 * (lo + hi);
        return cache_zcl_z;
    }

    /// Returns the angular excess of a tooth space over `pitch_angle` at `z_top(rho)`.
    double top_span_gap(double rho) const {
        const double zt = z_top(rho);
        return (phi_R(rho, zt) - phi_L(rho, zt)) - pitch_angle;
    }

    /// Returns the pointed tooth-crest height at radius `rho < rho_pt`.
    double z_crest(double rho) const {
        if (rho >= rho_pt - 1e-14)
            return z_top(rho_pt);
        if (rho == cache_zcr_r)
            return cache_zcr_z;
        double lo = z_join_R(rho);
        double hi = z_top(rho);
        need(
            (phi_R(rho, lo) - phi_L(rho, lo)) < pitch_angle - 1e-6,
            "The pointed tooth crest cuts into the root fillet"
        );
        for (int it = 0; it < 64; ++it) {
            const double m = 0.5 * (lo + hi);
            if ((phi_R(rho, m) - phi_L(rho, m)) < pitch_angle)
                lo = m;
            else
                hi = m;
        }
        cache_zcr_r = rho;
        cache_zcr_z = 0.5 * (lo + hi);
        return cache_zcr_z;
    }

    /// Detects pointed inner tooth crests and solves for `rho_pt` when pointed.
    void detect_pointed_crest() {
        pitch_angle = 2.0 * std::numbers::pi / teeth;
        need(top_span_gap(r_out) < -1e-6, "The hobbed teeth are pointed all across the blank");
        is_pointed = top_span_gap(r_in) > 1e-6;
        if (!is_pointed)
            need(top_span_gap(r_in) < -1e-6, "The hobbed teeth graze a point at the inner rim");
        rho_pt = r_in;
        if (is_pointed) {
            double lo = r_in;
            double hi = r_out;
            for (int it = 0; it < 68; ++it) {
                const double m = 0.5 * (lo + hi);
                if (top_span_gap(m) > 0.0)
                    lo = m;
                else
                    hi = m;
            }
            rho_pt = 0.5 * (lo + hi);
            need(
                !has_cross_L || rho_pt < rho_cross_L - 1e-4,
                "Pointed tooth crest meets left-flank crossing"
            );
            z_crest(r_in);
        }
    }

    /// Detects floor range, left-flank crossing locus, and pointed inner tooth crests.
    void detect_crossings_and_crest() {
        for (int ir = 0; ir <= 32; ++ir) {
            const double rho = r_in + (r_out - r_in) * ir / 32.0;
            const double zf = z_floor_and_alpha(rho).first;
            need(
                zf > z_bot + 1e-4 && zf < z_top(rho) - 1e-4,
                "The hobbed slot floor does not lie between the blank's faces"
            );
        }
        const bool l_in = gap_cross_L(r_in, z_top(r_in)) < -1e-10;
        const bool l_out = gap_cross_L(r_out, z_top(r_out)) < -1e-10;
        need(!l_in, "Unsupported left-flank inner crossing topology");
        has_cross_L = l_out;
        rho_cross_L = r_out;
        delta_fold_L = 0.0;
        if (has_cross_L) {
            double lo = r_in;
            double hi = r_out;
            for (int it = 0; it < 68; ++it) {
                const double m = 0.5 * (lo + hi);
                if (gap_cross_L(m, z_top(m)) > 0.0)
                    lo = m;
                else
                    hi = m;
            }
            rho_cross_L = 0.5 * (lo + hi);
            const double zt_c = z_top(rho_cross_L);
            double flo = z_floor_and_alpha(rho_cross_L).first;
            double fhi = zt_c;
            double tmp = 0.0;
            for (int it = 0; it < 50; ++it) {
                const double m = 0.5 * (flo + fhi);
                if (find_flank_L(rho_cross_L, m, tmp))
                    fhi = m;
                else
                    flo = m;
            }
            delta_fold_L = 0.5 * (zt_c - fhi);
            need(delta_fold_L > 1e-4, "The left flank folds at its crossing");
        }
        detect_pointed_crest();
    }

    /// Evaluates the tip-circle wall point at `(rho, al)` on side `sigma`.
    Point tip_wall_pt(int sigma, double rho, double al) const {
        const double rt_u = pitch + addendum + (rho * std::cos(al) - x0) * tt;
        const double py = rho * std::sin(al) - a;
        const double z = h - std::sqrt(std::max(0.0, rt_u * rt_u - py * py));
        return cyl_pt(
            rho,
            phi_at(
                sigma,
                rho,
                z,
                al
            ),
            z
        );
    }

    /// Evaluates parametric tooth-space surface `which` (`0..4`) over `[0, 1]^2`.
    Point eval_patch(int which, double u, double v) const {
        if (which == 0) {
            const double rho = r_at(u);
            const std::pair<double, double> fa = z_floor_and_alpha(rho);
            const double p0 = phi_at(
                -1,
                rho,
                fa.first,
                fa.second
            );
            const double p1 = phi_at(
                1,
                rho,
                fa.first,
                fa.second
            );
            return cyl_pt(rho, p0 + (p1 - p0) * v, fa.first);
        }
        if (which == 1) {
            const double rho = r_at(u);
            const double zj = z_join_R(rho);
            const double af = z_floor_and_alpha(rho).second;
            return tip_wall_pt(1, rho, af + (active_alpha(rho, zj).first - af) * v);
        }
        if (which == 2) {
            const double rho = r_at(u);
            const double zj = z_join_R(rho);
            const double z = zj + (z_top(rho) - zj) * v;
            const double phi = phi_at(
                1,
                rho,
                z,
                alpha_flank_R(rho, z)
            );
            return cyl_pt(rho, phi, z);
        }
        if (which == 3) {
            const double rho = r_at(u);
            const double af = z_floor_and_alpha(rho).second;
            return tip_wall_pt(-1, rho, af + (active_alpha(rho, z_top(rho)).second - af) * v);
        }
        const double rho = rho_cross_L + (r_out - rho_cross_L) * u;
        const double zt = z_top(rho);
        const double dz_c = zt - z_cross_L(rho);
        const double height_l = dz_c + delta_fold_L * (1.0 - u);
        const double z = zt - height_l * (1.0 - v);
        double afr = 0.0;
        need(find_flank_L(rho, z, afr), "The left flank envelope leaves its domain");
        const double phi = phi_at(
            -1,
            rho,
            z,
            afr
        );
        return cyl_pt(rho, phi, z);
    }

    /// Tests whether `(u, v)` lies in the active unclipped region of surface `which`.
    bool patch_active(int which, double u, double v) const {
        if (which == 0 || which == 1)
            return true;
        if (which == 2) {
            const double rho = r_at(u);
            const double zj = z_join_R(rho);
            const double z = zj + (z_top(rho) - zj) * v;
            return !is_pointed || rho >= rho_pt || z < z_crest(rho) - 1e-4;
        }
        if (which == 3) {
            const Point p = eval_patch(3, u, v);
            const double rho = r_at(u);
            const double z = (p - origin).dot(ez);
            if (is_pointed && rho < rho_pt && z > z_crest(rho) - 1e-4)
                return false;
            if (has_cross_L && rho > rho_cross_L && z > z_cross_L(rho) - 1e-4)
                return false;
            return true;
        }
        const double rho = rho_cross_L + (r_out - rho_cross_L) * u;
        const double zt = z_top(rho);
        const double dz_c = zt - z_cross_L(rho);
        const double height_l = dz_c + delta_fold_L * (1.0 - u);
        const double z = zt - height_l * (1.0 - v);
        return z > z_cross_L(rho) + 1e-4;
    }

    /// Evaluates signed penetration depth of 3D point `p` into the finite worm at turn `t`.
    double worm_depth(const Point& p, double t) const {
        const Vector q = p - origin;
        const double phi = t / teeth;
        const double cs = std::cos(phi);
        const double sn = std::sin(phi);
        const double qe = q.dot(e);
        const double qd = q.dot(d);
        const double z = q.dot(ez);
        const double xr = qe * cs - qd * sn;
        const double y = qe * sn + qd * cs;
        const double xw = xr - x0;
        const double dz = z - h;
        const double r = std::hypot(y - a, dz);
        const double rp_w = pitch + xw * tt;
        double xi = xw + lambda * t - lambda * std::atan2(dz, y - a);
        xi -= lead * std::floor(xi / lead + 0.5);
        return std::min({
            r - (rp_w - dedendum),
            (rp_w + addendum) - r,
            hw_of(r - rp_w) - std::abs(xi),
            xw - worm_from,
            worm_to - xw,
        });
    }

    /// Maximizes `worm_depth(p, t)` over `t in [0, 2 pi teeth]` by grid + golden section.
    double deepest_worm(const Point& p) const {
        constexpr int n = 6000;
        const double span = 2.0 * std::numbers::pi * teeth;
        std::vector<double> g(n + 1);
        double best = -1e300;
        for (int k = 0; k <= n; ++k) {
            g[k] = worm_depth(p, span * k / n);
            best = std::max(best, g[k]);
        }
        constexpr double ratio = 0.6180339887498949;
        for (int k = 1; k < n; ++k) {
            if (g[k] < g[k - 1] || g[k] < g[k + 1] || g[k] < -0.1 * addendum)
                continue;
            double lo = span * (k - 1) / n;
            double hi = span * (k + 1) / n;
            double x1 = hi - ratio * (hi - lo);
            double x2 = lo + ratio * (hi - lo);
            double f1 = worm_depth(p, x1);
            double f2 = worm_depth(p, x2);
            for (int i = 0; i < 80 && hi - lo > 1e-13; ++i) {
                if (f1 > f2) {
                    hi = x2;
                    x2 = x1;
                    f2 = f1;
                    x1 = hi - ratio * (hi - lo);
                    f1 = worm_depth(p, x1);
                } else {
                    lo = x1;
                    x1 = x2;
                    f1 = f2;
                    x2 = lo + ratio * (hi - lo);
                    f2 = worm_depth(p, x2);
                }
            }
            best = std::max({best, f1, f2});
        }
        return best;
    }

    /// Returns the outward-pointing reference vector into the tooth space for flank `sigma`.
    Vector out_dir(int sigma, const Point& p) const {
        if (sigma == 0)
            return ez;
        const Vector q = p - origin;
        const Vector er = (q - ez * q.dot(ez)).normalized();
        return ez.cross(er) * static_cast<double>(-sigma);
    }

    /// Certifies all active tooth-space patches and tooth tops against `deepest_worm`.
    void certify_all_patches() const {
        const double eps = 1e-6 * r_out;
        const std::array<int, 5> sigmas{0, 1, 1, -1, -1};
        int max_patch = 3;
        if (has_cross_L)
            max_patch = 4;
        for (int which = 0; which <= max_patch; ++which) {
            for (int i = 0; i <= 3; ++i) {
                for (int j = 0; j <= 3; ++j) {
                    const double u = (0.5 + i) / 4.5;
                    const double v = (0.5 + j) / 4.5;
                    if (!patch_active(which, u, v))
                        continue;
                    const Point p = eval_patch(which, u, v);
                    const Vector q = p - origin;
                    const double z = q.dot(ez);
                    const double rho = (q - ez * z).magnitude();
                    if (rho < rho_lo_mesh || rho > rho_hi_mesh || z < z_lo_mesh || z > z_hi_mesh)
                        continue;
                    const Point pu1 = eval_patch(which, u + 1e-5, v);
                    const Point pu0 = eval_patch(which, u - 1e-5, v);
                    const Point pv1 = eval_patch(which, u, v + 1e-5);
                    const Point pv0 = eval_patch(which, u, v - 1e-5);
                    Vector n = (pu1 - pu0).cross(pv1 - pv0).normalized();
                    if (n.dot(out_dir(sigmas[which], p)) < 0.0)
                        n = n * -1.0;
                    need(
                        deepest_worm(p - n * eps) < 0.0 && deepest_worm(p + n * eps) > 0.0,
                        "The hobbed tooth space is not what the thread sweeps"
                    );
                }
            }
        }
        for (int k = 0; k < 4; ++k) {
            double r0 = r_in;
            if (is_pointed)
                r0 = rho_pt;
            const double rho = r0 + (r_out - r0) * (k + 0.5) / 4.0;
            const double zt = z_top(rho);
            const double phi_mid = 0.5 * (phi_R(rho, zt) + phi_L(rho, zt) + pitch_angle);
            if (rho <= rho_hi_mesh && zt - eps <= z_hi_mesh)
                need(
                    deepest_worm(cyl_pt(rho, phi_mid, zt - eps)) < 0.0,
                    "The thread reaches the hobbed teeth's tops"
                );
        }
    }

    /// Returns the `v` parameter on `s_rfl` corresponding to `(rho, z)`.
    double v_rfl_at(double rho, double z) const {
        const double zj = z_join_R(rho);
        return (z - zj) / (z_top(rho) - zj);
    }

    /// Returns the `v` parameter on `s_lhi` corresponding to `(rho, z)`.
    double v_lhi_at(double rho, double z) const {
        const double af = z_floor_and_alpha(rho).second;
        const double a_end = active_alpha(rho, z_top(rho)).second;
        return (active_alpha(rho, z).second - af) / (a_end - af);
    }

    /// Evaluates non-isoparametric space-0 trim curve `which` (`0..10`) at `t in [0, 1]`.
    Point eval_trim_curve(int which, double t) const {
        if (which == 0) {
            const double rho = r_in + (rho_pt - r_in) * t;
            const double zc = z_crest(rho);
            return cyl_pt(rho, phi_R(rho, zc), zc);
        }
        if (which == 1) {
            const double rho = r_in + (rho_pt - r_in) * t;
            return Point((rho - r_in) / (r_out - r_in), v_rfl_at(rho, z_crest(rho)), 0.0);
        }
        if (which == 2) {
            const double rho = r_in + (rho_pt - r_in) * t;
            return Point((rho - r_in) / (r_out - r_in), v_lhi_at(rho, z_crest(rho)), 0.0);
        }
        if (which == 3)
            return eval_patch(2, 0.0, v_cr0_r * t);
        if (which == 4)
            return eval_patch(3, 0.0, v_cr0_l * t);
        if (which == 5)
            return eval_patch(2, u_pt + (1.0 - u_pt) * t, 1.0);
        if (which == 6) {
            double u0 = 0.0;
            if (is_pointed)
                u0 = u_pt;
            double u1 = 1.0;
            if (has_cross_L)
                u1 = u_cl;
            return eval_patch(3, u0 + (u1 - u0) * t, 1.0);
        }
        if (which == 7)
            return eval_patch(3, 1.0, v_cl1 * t);
        if (which == 8) {
            const double rho = rho_cross_L + (r_out - rho_cross_L) * t;
            const double zc = z_cross_L(rho);
            return cyl_pt(rho, phi_at(
                -1,
                rho,
                zc,
                active_alpha(rho, zc).second
            ), zc);
        }
        if (which == 9) {
            const double rho = rho_cross_L + (r_out - rho_cross_L) * t;
            return Point((rho - r_in) / (r_out - r_in), v_lhi_at(rho, z_cross_L(rho)), 0.0);
        }
        const double rho = rho_cross_L + (r_out - rho_cross_L) * t;
        const double dz_c = z_top(rho) - z_cross_L(rho);
        const double height_l = dz_c + delta_fold_L * (1.0 - t);
        return Point(t, 1.0 - dz_c / height_l, 0.0);
    }
};

/// Callable 2D surface evaluator adapter for `HobFaceBuilder::eval_patch`.
struct HobFacePatchEval {
    const HobFaceBuilder* hb = nullptr; // Parent face-gear hob builder
    int which = 0;                      // Patch index `0..4`

    /// Evaluates patch `which` at `(u, v)`.
    Point operator()(double u, double v) const {
        return hb->eval_patch(which, u, v);
    }
};

/// Callable 1D curve evaluator adapter for `HobFaceBuilder::eval_trim_curve`.
struct HobFaceCurveEval {
    const HobFaceBuilder* hb = nullptr; // Parent face-gear hob builder
    int which = 0;                      // Trim curve index `0..10`

    /// Evaluates trim curve `which` at `t`.
    Point operator()(double t) const {
        return hb->eval_trim_curve(which, t);
    }
};

/// Fits all space-0 NURBS surfaces and non-isoparametric trim curves on `hb`.
void fit_hob_face_master_geometry(HobFaceBuilder& hb) {
    const double fit = 0.04 * hb.tolerance;
    if (hb.taper != 0.0)
        hb.s_floor = through(HobFacePatchEval{&hb, 0}, fit);
    hb.s_lo = through(HobFacePatchEval{&hb, 1}, fit);
    hb.s_rfl = through(HobFacePatchEval{&hb, 2}, fit);
    hb.s_lhi = through(HobFacePatchEval{&hb, 3}, fit);
    if (hb.has_cross_L)
        hb.s_lfl = through(HobFacePatchEval{&hb, 4}, fit);

    hb.u_pt = 0.0;
    hb.v_cr0_r = 1.0;
    hb.v_cr0_l = 1.0;
    if (hb.is_pointed) {
        hb.u_pt = (hb.rho_pt - hb.r_in) / (hb.r_out - hb.r_in);
        hb.v_cr0_r = hb.v_rfl_at(hb.r_in, hb.z_crest(hb.r_in));
        hb.v_cr0_l = hb.v_lhi_at(hb.r_in, hb.z_crest(hb.r_in));
    }
    const double dr_span = hb.r_out - hb.r_in;
    const double dz_span = hb.z_hi_mesh - hb.z_lo_mesh;
    const double span_ref = std::max(1.0, std::max(dr_span, dz_span));
    const double uv_fit = std::max(1e-9, 0.02 * hb.tolerance / span_ref);
    if (hb.is_pointed) {
        hb.c_crest = curve_through(HobFaceCurveEval{&hb, 0}, 0.5 * fit);
        hb.pc_crest_r = Curve2d(curve_through(HobFaceCurveEval{&hb, 1}, uv_fit));
        hb.pc_crest_l = Curve2d(curve_through(HobFaceCurveEval{&hb, 2}, uv_fit));
        hb.c_rfl_rim0 = curve_through(HobFaceCurveEval{&hb, 3}, 0.5 * fit);
        hb.c_lhi_rim0 = curve_through(HobFaceCurveEval{&hb, 4}, 0.5 * fit);
        hb.c_top_r = curve_through(HobFaceCurveEval{&hb, 5}, 0.5 * fit);
    }
    hb.u_cl = 1.0;
    hb.v_cl1 = 1.0;
    if (hb.has_cross_L) {
        hb.u_cl = (hb.rho_cross_L - hb.r_in) / (hb.r_out - hb.r_in);
        hb.v_cl1 = hb.v_lhi_at(hb.r_out, hb.z_cross_L(hb.r_out));
    }
    if (hb.is_pointed || hb.has_cross_L)
        hb.c_top_l0 = curve_through(HobFaceCurveEval{&hb, 6}, 0.5 * fit);
    if (hb.has_cross_L) {
        hb.c_lhi_rim1 = curve_through(HobFaceCurveEval{&hb, 7}, 0.5 * fit);
        hb.c_top_l1 = hb.s_lfl.iso_curve(0, 1.0);
        hb.c_cross_l = curve_through(HobFaceCurveEval{&hb, 8}, 0.5 * fit);
        hb.pc_cross_hi = Curve2d(curve_through(HobFaceCurveEval{&hb, 9}, uv_fit));
        hb.pc_cross_fl = Curve2d(curve_through(HobFaceCurveEval{&hb, 10}, uv_fit));
    }
}

/// Adds a coaxial circular rim arc edge of radius `r` between `v0` and `v1` on `shell`.
int add_hob_face_rim_arc(
    const HobFaceBuilder& hb,
    Shell& shell,
    int v0,
    int v1,
    double r
) {
    const Vector p = shell.at(v0) - hb.origin;
    const Vector q = shell.at(v1) - hb.origin;
    const double z = 0.5 * (p.dot(hb.ez) + q.dot(hb.ez));
    const Vector rad_sum = (p - hb.ez * p.dot(hb.ez)) + (q - hb.ez * q.dot(hb.ez));
    const Point mid = hb.origin + rad_sum.normalized() * r + hb.ez * z;
    return shell.b.add_edge(
        shell.b.add_curve_3d(arc(shell.at(v0), mid, shell.at(v1))),
        v0,
        v1,
        hb.tolerance
    );
}

/// Creates per-tooth rotated surfaces and vertices for all `hb.teeth` tooth spaces.
void init_hob_face_space_vertices(
    const HobFaceBuilder& hb,
    Shell& shell,
    std::vector<FaceSpace>& spaces
) {
    const bool flat_floor = (hb.taper == 0.0);
    const Vector o = hb.origin - Point(0, 0, 0);
    for (int j = 0; j < hb.teeth; ++j) {
        FaceSpace& s = spaces[j];
        s.turn = Xform::translation(o[0], o[1], o[2])
            * Xform::rotation(hb.ez, hb.pitch_angle * j)
            * Xform::translation(-o[0], -o[1], -o[2]);
        if (!flat_floor)
            s.fl_srf = hb.s_floor.transformed(s.turn);
        s.lo_srf = hb.s_lo.transformed(s.turn);
        s.rfl_srf = hb.s_rfl.transformed(s.turn);
        s.lhi_srf = hb.s_lhi.transformed(s.turn);
        if (hb.has_cross_L)
            s.lfl_srf = hb.s_lfl.transformed(s.turn);
        for (int c = 0; c < 2; ++c) {
            s.v_fl[0][c] = shell.vertex(s.turn.transform_point(hb.eval_patch(3, c, 0.0)));
            s.v_fl[1][c] = shell.vertex(s.turn.transform_point(hb.eval_patch(1, c, 0.0)));
            s.v_jr[c] = shell.vertex(s.turn.transform_point(hb.eval_patch(1, c, 1.0)));
        }
        int top_patch_l = 3;
        if (hb.has_cross_L)
            top_patch_l = 4;
        s.v_top[0][1] = shell.vertex(s.turn.transform_point(hb.eval_patch(top_patch_l, 1.0, 1.0)));
        s.v_top[1][1] = shell.vertex(s.turn.transform_point(hb.eval_patch(2, 1.0, 1.0)));
        if (!hb.is_pointed) {
            s.v_top[0][0] = shell.vertex(s.turn.transform_point(hb.eval_patch(3, 0.0, 1.0)));
            s.v_top[1][0] = shell.vertex(s.turn.transform_point(hb.eval_patch(2, 0.0, 1.0)));
        } else {
            s.v_crest_in = shell.vertex(s.turn.transform_point(hb.c_crest.point_at(0.0)));
            s.v_crest_top = shell.vertex(s.turn.transform_point(hb.c_crest.point_at(1.0)));
        }
        if (hb.has_cross_L) {
            s.v_cl_top = shell.vertex(s.turn.transform_point(hb.c_cross_l.point_at(0.0)));
            s.v_cl_out = shell.vertex(s.turn.transform_point(hb.c_cross_l.point_at(1.0)));
        }
    }
}

/// Populates left-side outer-rim and top edges on tooth space `s`.
void init_hob_face_left_edges(
    const HobFaceBuilder& hb,
    Shell& shell,
    FaceSpace& s,
    const FaceSpace& prev
) {
    int v_l0 = s.v_top[0][0];
    if (hb.is_pointed)
        v_l0 = prev.v_crest_top;
    if (!hb.has_cross_L) {
        s.e_lhi_rim[1] = shell.edge(s.lhi_srf.iso_curve(1, 1.0), s.v_fl[0][1], s.v_top[0][1]);
        NurbsCurve c_l0 = s.lhi_srf.iso_curve(0, 1.0);
        if (hb.is_pointed)
            c_l0 = hb.c_top_l0.transformed(s.turn);
        s.e_top_l0 = shell.edge(c_l0, v_l0, s.v_top[0][1]);
    } else {
        const NurbsCurve c_rim1 = hb.c_lhi_rim1.transformed(s.turn);
        s.e_lhi_rim[1] = shell.edge(c_rim1, s.v_fl[0][1], s.v_cl_out);
        s.e_top_l0 = shell.edge(hb.c_top_l0.transformed(s.turn), v_l0, s.v_cl_top);
        s.e_cross_l = shell.edge(hb.c_cross_l.transformed(s.turn), s.v_cl_top, s.v_cl_out);
        s.e_lfl_rim1 = shell.edge(s.lfl_srf.iso_curve(1, 1.0), s.v_cl_out, s.v_top[0][1]);
        s.e_top_l1 = shell.edge(hb.c_top_l1.transformed(s.turn), s.v_cl_top, s.v_top[0][1]);
    }
}

/// Populates right-side inner-rim, top, and left-side edges on tooth space `s`.
void init_hob_face_flank_edges(
    const HobFaceBuilder& hb,
    Shell& shell,
    FaceSpace& s,
    const FaceSpace& prev,
    const FaceSpace& nxt
) {
    if (!hb.is_pointed) {
        s.e_rfl_rim[0] = shell.edge(s.rfl_srf.iso_curve(1, 0.0), s.v_jr[0], s.v_top[1][0]);
        s.e_top_r = shell.edge(s.rfl_srf.iso_curve(0, 1.0), s.v_top[1][0], s.v_top[1][1]);
        s.e_lhi_rim[0] = shell.edge(s.lhi_srf.iso_curve(1, 0.0), s.v_fl[0][0], s.v_top[0][0]);
        s.e_top_arc[0] = add_hob_face_rim_arc(
            hb,
            shell,
            s.v_top[1][0],
            nxt.v_top[0][0],
            hb.r_in
        );
    } else {
        const NurbsCurve c_lhi0 = hb.c_lhi_rim0.transformed(s.turn);
        s.e_crest = shell.edge(hb.c_crest.transformed(s.turn), s.v_crest_in, s.v_crest_top);
        s.e_rfl_rim[0] = shell.edge(hb.c_rfl_rim0.transformed(s.turn), s.v_jr[0], s.v_crest_in);
        s.e_top_r = shell.edge(hb.c_top_r.transformed(s.turn), s.v_crest_top, s.v_top[1][1]);
        s.e_lhi_rim[0] = shell.edge(c_lhi0, s.v_fl[0][0], prev.v_crest_in);
    }
    s.e_top_arc[1] = add_hob_face_rim_arc(
        hb,
        shell,
        s.v_top[1][1],
        nxt.v_top[0][1],
        hb.r_out
    );
    init_hob_face_left_edges(
        hb,
        shell,
        s,
        prev
    );
}

/// Creates shared 3D curves and BRep edges for all `hb.teeth` tooth spaces.
void init_hob_face_space_edges(
    const HobFaceBuilder& hb,
    Shell& shell,
    std::vector<FaceSpace>& spaces
) {
    const NurbsCurve c_fl0 = hb.s_lhi.iso_curve(0, 0.0);
    const NurbsCurve c_fl1 = hb.s_lo.iso_curve(0, 0.0);
    const NurbsCurve c_jr = hb.s_lo.iso_curve(0, 1.0);
    for (int j = 0; j < hb.teeth; ++j) {
        FaceSpace& s = spaces[j];
        const FaceSpace& prev = spaces[(j + hb.teeth - 1) % hb.teeth];
        const FaceSpace& nxt = spaces[(j + 1) % hb.teeth];
        s.e_fl[0] = shell.edge(c_fl0.transformed(s.turn), s.v_fl[0][0], s.v_fl[0][1]);
        s.e_fl[1] = shell.edge(c_fl1.transformed(s.turn), s.v_fl[1][0], s.v_fl[1][1]);
        s.e_fl_arc[0] = add_hob_face_rim_arc(
            hb,
            shell,
            s.v_fl[0][0],
            s.v_fl[1][0],
            hb.r_in
        );
        s.e_fl_arc[1] = add_hob_face_rim_arc(
            hb,
            shell,
            s.v_fl[0][1],
            s.v_fl[1][1],
            hb.r_out
        );
        s.e_jr = shell.edge(c_jr.transformed(s.turn), s.v_jr[0], s.v_jr[1]);
        s.e_lo_rim[0] = shell.edge(s.lo_srf.iso_curve(1, 0.0), s.v_fl[1][0], s.v_jr[0]);
        s.e_lo_rim[1] = shell.edge(s.lo_srf.iso_curve(1, 1.0), s.v_fl[1][1], s.v_jr[1]);
        s.e_rfl_rim[1] = shell.edge(s.rfl_srf.iso_curve(1, 1.0), s.v_jr[1], s.v_top[1][1]);
        init_hob_face_flank_edges(
            hb,
            shell,
            s,
            prev,
            nxt
        );
    }
}

/// Emits the left tip-corner wall and optional outer left-flank face for tooth space `j`.
void add_hob_face_left_slot_faces(
    const HobFaceBuilder& hb,
    Shell& shell,
    const FaceSpace& s,
    const FaceSpace& prev
) {
    const BRepOrientation fwd = BRepOrientation::Forward;
    const BRepOrientation rev = BRepOrientation::Reversed;
    const Point c00(0, 0, 0);
    const Point c10(1, 0, 0);
    const Point c11(1, 1, 0);
    const Point c01(0, 1, 0);
    std::vector<brep_make::Use> loop;
    loop.push_back({s.e_fl[0], fwd, c00, c10, true});
    if (!hb.has_cross_L) {
        loop.push_back({s.e_lhi_rim[1], fwd, c10, c11, true});
    } else {
        const Point p_cl1(1.0, hb.v_cl1, 0.0);
        const Point p_clu(hb.u_cl, 1.0, 0.0);
        loop.push_back({s.e_lhi_rim[1], fwd, c10, p_cl1, true});
        loop.push_back({s.e_cross_l, rev, p_cl1, p_clu, false, &hb.pc_cross_hi});
    }
    double u_hi = 1.0;
    if (hb.has_cross_L)
        u_hi = hb.u_cl;
    double u_lo = 0.0;
    if (hb.is_pointed)
        u_lo = hb.u_pt;
    const Point p_top_hi(u_hi, 1.0, 0.0);
    const Point p_top_lo(u_lo, 1.0, 0.0);
    loop.push_back({s.e_top_l0, rev, p_top_hi, p_top_lo, true});
    if (hb.is_pointed) {
        const Point p_cr0(0.0, hb.v_cr0_l, 0.0);
        loop.push_back({prev.e_crest, rev, p_top_lo, p_cr0, false, &hb.pc_crest_l});
        loop.push_back({s.e_lhi_rim[0], rev, p_cr0, c00, true});
    } else {
        loop.push_back({s.e_lhi_rim[0], rev, c01, c00, true});
    }
    shell.face(
        Surface(s.lhi_srf),
        loop,
        hb.out_dir(-1, s.lhi_srf.point_at(0.5, 0.4))
    );
    if (hb.has_cross_L) {
        const double r_mid = 0.5 * (hb.rho_cross_L + hb.r_out);
        const double dz_mid = hb.z_top(r_mid) - hb.z_cross_L(r_mid);
        const Point p_mid(0.5, 1.0 - dz_mid / (dz_mid + 0.5 * hb.delta_fold_L), 0.0);
        shell.face(
            Surface(s.lfl_srf),
            {
                {s.e_cross_l, fwd, c01, c10, false, &hb.pc_cross_fl},
                {s.e_lfl_rim1, fwd, c10, c11, true},
                {s.e_top_l1, rev, c11, c01, true},
            },
            hb.out_dir(-1, s.lfl_srf.point_at(2.0 / 3.0, 2.0 / 3.0)),
            {c01, p_mid, c10, c11}
        );
    }
}

/// Emits the slot floor face (planar or fitted NURBS) for tooth space `s`.
void add_hob_face_floor_face(const HobFaceBuilder& hb, Shell& shell, const FaceSpace& s) {
    const BRepOrientation fwd = BRepOrientation::Forward;
    const BRepOrientation rev = BRepOrientation::Reversed;
    if (hb.taper == 0.0) {
        shell.flat(
            {s.v_fl[0][0], s.v_fl[0][1], s.v_fl[1][1], s.v_fl[1][0]},
            hb.ez,
            {
                {0, {s.e_fl[0], fwd, Point(), Point()}},
                {1, {s.e_fl_arc[1], fwd, Point(), Point()}},
                {2, {s.e_fl[1], rev, Point(), Point()}},
                {3, {s.e_fl_arc[0], rev, Point(), Point()}},
            }
        );
        return;
    }
    shell.face(
        Surface(s.fl_srf),
        {
            {s.e_fl[0], fwd, Point(0, 0, 0), Point(1, 0, 0), true},
            {s.e_fl_arc[1], fwd, Point(1, 0, 0), Point(1, 1, 0), false},
            {s.e_fl[1], rev, Point(1, 1, 0), Point(0, 1, 0), true},
            {s.e_fl_arc[0], rev, Point(0, 1, 0), Point(0, 0, 0), false},
        },
        hb.ez
    );
}

/// Emits the slot floor, fillet, and flank faces for tooth space `j`.
void add_hob_face_slot_faces(
    const HobFaceBuilder& hb,
    Shell& shell,
    const std::vector<FaceSpace>& spaces,
    int j
) {
    const BRepOrientation fwd = BRepOrientation::Forward;
    const BRepOrientation rev = BRepOrientation::Reversed;
    const Point c00(0, 0, 0);
    const Point c10(1, 0, 0);
    const Point c11(1, 1, 0);
    const Point c01(0, 1, 0);
    const FaceSpace& s = spaces[j];
    const FaceSpace& prev = spaces[(j + hb.teeth - 1) % hb.teeth];
    add_hob_face_floor_face(hb, shell, s);
    shell.face(
        Surface(s.lo_srf),
        {
            {s.e_fl[1], fwd, c00, c10, true},
            {s.e_lo_rim[1], fwd, c10, c11, true},
            {s.e_jr, rev, c11, c01, true},
            {s.e_lo_rim[0], rev, c01, c00, true},
        },
        hb.out_dir(1, s.lo_srf.point_at(0.5, 0.5))
    );
    if (!hb.is_pointed) {
        shell.face(
            Surface(s.rfl_srf),
            {
                {s.e_jr, fwd, c00, c10, true},
                {s.e_rfl_rim[1], fwd, c10, c11, true},
                {s.e_top_r, rev, c11, c01, true},
                {s.e_rfl_rim[0], rev, c01, c00, true},
            },
            hb.out_dir(1, s.rfl_srf.point_at(0.5, 0.5))
        );
    } else {
        const Point p_pt(hb.u_pt, 1.0, 0.0);
        const Point p_cr0(0.0, hb.v_cr0_r, 0.0);
        shell.face(
            Surface(s.rfl_srf),
            {
                {s.e_jr, fwd, c00, c10, true},
                {s.e_rfl_rim[1], fwd, c10, c11, true},
                {s.e_top_r, rev, c11, p_pt, true},
                {s.e_crest, rev, p_pt, p_cr0, false, &hb.pc_crest_r},
                {s.e_rfl_rim[0], rev, p_cr0, c00, true},
            },
            hb.out_dir(1, s.rfl_srf.point_at(0.6, 0.5))
        );
    }
    add_hob_face_left_slot_faces(
        hb,
        shell,
        s,
        prev
    );
}

/// Appends one conical tooth-top edge use and UV sample pair onto `uses` and `around`.
void push_cone_top_edge_use(
    const Shell& shell,
    const Surface& cone,
    int va,
    int vb,
    int eid,
    BRepOrientation way,
    std::vector<brep_make::Use>& uses,
    std::vector<Point>& around
) {
    const std::pair<double, double> uva = cone.closest_parameters(shell.at(va));
    const std::pair<double, double> uvb = cone.closest_parameters(shell.at(vb));
    const std::pair<double, double> uvm =
        cone.closest_parameters(shell.b.edge_curve(eid).nurbs().point_at_middle());
    const Point pa(uva.first, uva.second, 0.0);
    const Point pb(uvb.first, uvb.second, 0.0);
    uses.push_back({eid, way, pa, pb, false});
    around.push_back(pa);
    around.push_back(Point(uvm.first, uvm.second, 0.0));
}

/// Emits a planar tooth-top face between `s` and `nxt` when `hb.z_top_out == hb.z_top_in`.
void add_planar_hob_face_tooth_top(
    const HobFaceBuilder& hb,
    Shell& shell,
    const FaceSpace& s,
    const FaceSpace& nxt,
    int v_in_r
) {
    const BRepOrientation fwd = BRepOrientation::Forward;
    const BRepOrientation rev = BRepOrientation::Reversed;
    std::vector<int> corners_v;
    std::map<int, brep_make::Use> curved;
    curved[static_cast<int>(corners_v.size())] = {s.e_top_r, fwd, Point(), Point()};
    corners_v.push_back(v_in_r);
    curved[static_cast<int>(corners_v.size())] = {s.e_top_arc[1], fwd, Point(), Point()};
    corners_v.push_back(s.v_top[1][1]);
    if (hb.has_cross_L) {
        curved[static_cast<int>(corners_v.size())] = {nxt.e_top_l1, rev, Point(), Point()};
        corners_v.push_back(nxt.v_top[0][1]);
        curved[static_cast<int>(corners_v.size())] = {nxt.e_top_l0, rev, Point(), Point()};
        corners_v.push_back(nxt.v_cl_top);
    } else {
        curved[static_cast<int>(corners_v.size())] = {nxt.e_top_l0, rev, Point(), Point()};
        corners_v.push_back(nxt.v_top[0][1]);
    }
    if (!hb.is_pointed) {
        curved[static_cast<int>(corners_v.size())] = {s.e_top_arc[0], rev, Point(), Point()};
        corners_v.push_back(nxt.v_top[0][0]);
    }
    shell.flat(corners_v, hb.ez, curved);
}

/// Conical tooth-top UV builder context for `add_hob_face_tooth_top`.
struct ConeTopCollector {
    const Shell* shell = nullptr; // Target shell
    Surface cone;                 // Conical top surface
    std::vector<brep_make::Use> uses; // Collected boundary edge uses
    std::vector<Point> around;    // Collected UV loop sample points

    /// Appends one forward edge use from `va` to `vb` onto `uses` and `around`.
    void push_fwd(int va, int vb, int eid) {
        push_cone_top_edge_use(
            *shell,
            cone,
            va,
            vb,
            eid,
            BRepOrientation::Forward,
            uses,
            around
        );
    }

    /// Appends one reversed edge use from `va` to `vb` onto `uses` and `around`.
    void push_rev(int va, int vb, int eid) {
        push_cone_top_edge_use(
            *shell,
            cone,
            va,
            vb,
            eid,
            BRepOrientation::Reversed,
            uses,
            around
        );
    }
};

/// Emits the planar or conical tooth-top face between tooth space `j` and `j + 1`.
void add_hob_face_tooth_top(
    const HobFaceBuilder& hb,
    Shell& shell,
    const std::vector<FaceSpace>& spaces,
    int j
) {
    const FaceSpace& s = spaces[j];
    const FaceSpace& nxt = spaces[(j + 1) % hb.teeth];
    int v_in_r = s.v_top[1][0];
    int v_in_l = nxt.v_top[0][0];
    if (hb.is_pointed) {
        v_in_r = s.v_crest_top;
        v_in_l = s.v_crest_top;
    }
    if (!(std::abs(hb.z_top_out - hb.z_top_in) > 1e-12)) {
        add_planar_hob_face_tooth_top(
            hb,
            shell,
            s,
            nxt,
            v_in_r
        );
        return;
    }
    const Vector q_r = shell.at(s.v_top[1][1]) - hb.origin;
    const Vector q_l = shell.at(nxt.v_top[0][1]) - hb.origin;
    const Vector u_r = (q_r - hb.ez * q_r.dot(hb.ez)).normalized();
    const Vector u_l = (q_l - hb.ez * q_l.dot(hb.ez)).normalized();
    const Vector between = (u_r + u_l).normalized();
    double z_sign = -1.0;
    if (hb.z_top_out >= hb.z_top_in)
        z_sign = 1.0;
    ConeTopCollector col;
    col.shell = &shell;
    col.cone = Surface::cone(
        hb.origin + hb.ez * hb.z_top_in,
        hb.ez * z_sign,
        between * -1.0,
        hb.r_in,
        std::atan2(hb.r_out - hb.r_in, std::abs(hb.z_top_out - hb.z_top_in))
    );
    col.push_fwd(v_in_r, s.v_top[1][1], s.e_top_r);
    col.push_fwd(s.v_top[1][1], nxt.v_top[0][1], s.e_top_arc[1]);
    if (hb.has_cross_L) {
        col.push_rev(nxt.v_top[0][1], nxt.v_cl_top, nxt.e_top_l1);
        col.push_rev(nxt.v_cl_top, v_in_l, nxt.e_top_l0);
    } else {
        col.push_rev(nxt.v_top[0][1], v_in_l, nxt.e_top_l0);
    }
    if (!hb.is_pointed)
        col.push_rev(nxt.v_top[0][0], s.v_top[1][0], s.e_top_arc[0]);
    const Vector out_cone = hb.ez + between * ((hb.z_top_in - hb.z_top_out) / (hb.r_out - hb.r_in));
    shell.face(
        col.cone,
        col.uses,
        out_cone,
        col.around
    );
}

/// Builds the ordered rim edge chain around inner (`c = 0`) or outer (`c = 1`) cylinder.
std::vector<RimChainStep> build_hob_face_rim_chain(
    const HobFaceBuilder& hb,
    const Shell& shell,
    const std::vector<FaceSpace>& spaces,
    int c,
    const Vector& x_c,
    const Vector& y_c
) {
    const BRepOrientation fwd = BRepOrientation::Forward;
    const BRepOrientation rev = BRepOrientation::Reversed;
    std::vector<RimChainStep> chain;
    for (int j = 0; j < hb.teeth; ++j) {
        const FaceSpace& s = spaces[j];
        const FaceSpace& nxt = spaces[(j + 1) % hb.teeth];
        chain.push_back({s.e_lo_rim[c], fwd, s.v_fl[1][c], s.v_jr[c], Point(), Point()});
        int v_r_end = s.v_top[1][c];
        if (c == 0 && hb.is_pointed)
            v_r_end = s.v_crest_in;
        chain.push_back({s.e_rfl_rim[c], fwd, s.v_jr[c], v_r_end, Point(), Point()});
        if (!(c == 0 && hb.is_pointed))
            chain.push_back({s.e_top_arc[c], fwd, s.v_top[1][c], nxt.v_top[0][c], {}, {}});
        if (c == 1 && hb.has_cross_L) {
            chain.push_back({nxt.e_lfl_rim1, rev, nxt.v_top[0][1], nxt.v_cl_out, {}, {}});
            chain.push_back({nxt.e_lhi_rim[1], rev, nxt.v_cl_out, nxt.v_fl[0][1], {}, {}});
        } else {
            int v_l_start = nxt.v_top[0][c];
            if (c == 0 && hb.is_pointed)
                v_l_start = s.v_crest_in;
            chain.push_back({nxt.e_lhi_rim[c], rev, v_l_start, nxt.v_fl[0][c], {}, {}});
        }
        chain.push_back({nxt.e_fl_arc[c], fwd, nxt.v_fl[0][c], nxt.v_fl[1][c], {}, {}});
    }
    const double two_pi = 2.0 * std::numbers::pi;
    double u_cur = 0.0;
    for (size_t i = 0; i < chain.size(); ++i) {
        RimChainStep& st = chain[i];
        const Vector qa = shell.at(st.va) - hb.origin;
        const Vector qb = shell.at(st.vb) - hb.origin;
        const double ang_a = std::atan2(qa.dot(y_c), qa.dot(x_c));
        const double ang_b = std::atan2(qb.dot(y_c), qb.dot(x_c));
        const double raw_du = ang_b - ang_a;
        const double du = raw_du - two_pi * std::floor(raw_du / two_pi + 0.5);
        st.uva = Point(u_cur, qa.dot(hb.ez), 0.0);
        if (i + 1 == chain.size())
            u_cur = two_pi;
        else
            u_cur += du;
        st.uvb = Point(u_cur, qb.dot(hb.ez), 0.0);
    }
    return chain;
}

/// Builds the unwrapped cylinder boundary loop uses for rim `c` (`0` = inner, `1` = outer).
std::vector<brep_make::Use> build_hob_face_rim_uses(
    int c,
    int e_bot,
    int e_seam,
    double z_bot,
    double zf_c,
    const std::vector<RimChainStep>& chain
) {
    const BRepOrientation fwd = BRepOrientation::Forward;
    const BRepOrientation rev = BRepOrientation::Reversed;
    const double two_pi = 2.0 * std::numbers::pi;
    const Point uv00(0.0, z_bot, 0.0);
    const Point uv10(two_pi, z_bot, 0.0);
    const Point uv11(two_pi, zf_c, 0.0);
    const Point uv01(0.0, zf_c, 0.0);
    std::vector<brep_make::Use> uses;
    if (c == 1) {
        uses.push_back({e_bot, fwd, uv00, uv10, true});
        uses.push_back({e_seam, fwd, uv10, uv11, true});
        for (int i = static_cast<int>(chain.size()) - 1; i >= 0; --i)
            uses.push_back({
                chain[i].eid,
                brep_reverse(chain[i].ori),
                chain[i].uvb,
                chain[i].uva,
                false,
            });
        uses.push_back({e_seam, rev, uv01, uv00, true});
    } else {
        uses.push_back({e_seam, fwd, uv00, uv01, true});
        for (const RimChainStep& st : chain)
            uses.push_back({st.eid, st.ori, st.uva, st.uvb, false});
        uses.push_back({e_seam, rev, uv11, uv10, true});
        uses.push_back({e_bot, rev, uv10, uv00, true});
    }
    return uses;
}

/// Emits one inner (`c = 0`) or outer (`c = 1`) rim cylinder and returns its bottom circle edge.
int add_one_hob_face_rim_cylinder(
    const HobFaceBuilder& hb,
    Shell& shell,
    const std::vector<FaceSpace>& spaces,
    int c
) {
    double rho_c = hb.r_out;
    if (c == 0)
        rho_c = hb.r_in;
    const int v0 = spaces[0].v_fl[1][c];
    const Vector q0 = shell.at(v0) - hb.origin;
    const double zf_c = q0.dot(hb.ez);
    const Vector x_c = (q0 - hb.ez * zf_c).normalized();
    const Vector y_c = hb.ez.cross(x_c);
    const Surface cyl = Surface::cylinder(
        hb.origin,
        hb.ez,
        x_c,
        rho_c
    );
    const int v_bot = shell.vertex(hb.origin + x_c * rho_c + hb.ez * hb.z_bot);
    const Curve bot_crv = Curve::circle(
        hb.origin + hb.ez * hb.z_bot,
        x_c,
        y_c,
        rho_c
    );
    const int e_bot = shell.b.add_edge(
        shell.b.add_curve_3d(bot_crv),
        v_bot,
        v_bot,
        hb.tolerance
    );
    const int e_seam = shell.b.add_edge(
        shell.b.add_curve_3d(Curve::line(shell.at(v_bot), shell.at(v0))),
        v_bot,
        v0,
        hb.tolerance
    );
    const std::vector<RimChainStep> chain = build_hob_face_rim_chain(
        hb,
        shell,
        spaces,
        c,
        x_c,
        y_c
    );
    const std::vector<brep_make::Use> uses = build_hob_face_rim_uses(
        c,
        e_bot,
        e_seam,
        hb.z_bot,
        zf_c,
        chain
    );
    shell.faces.push_back(brep_make::face(
        shell.b,
        shell.b.add_surface(cyl),
        {uses},
        hb.tolerance
    ));
    return e_bot;
}

/// Emits the inner and outer cylindrical rim faces and bottom annular plane of `hb`.
void add_hob_face_rims_and_bottom(
    const HobFaceBuilder& hb,
    Shell& shell,
    const std::vector<FaceSpace>& spaces
) {
    std::array<int, 2> e_bot_circle{-1, -1};
    for (int c = 0; c < 2; ++c)
        e_bot_circle[c] = add_one_hob_face_rim_cylinder(
            hb,
            shell,
            spaces,
            c
        );
    const Surface bot_plane = Surface::plane(hb.origin + hb.ez * hb.z_bot, hb.ez * -1.0, hb.e);
    shell.faces.push_back(brep_make::face(
        shell.b,
        shell.b.add_surface(bot_plane),
        {
            {{e_bot_circle[1], BRepOrientation::Reversed, Point(), Point()}},
            {{e_bot_circle[0], BRepOrientation::Forward, Point(), Point()}},
        },
        hb.tolerance
    ));
}

/// Cuts a ring or general face-gear blank by a cylindrical or conical worm hob.
BRep run_hob_face(HobFaceBuilder& hb) {
    hb.lambda = hb.lead / (2.0 * std::numbers::pi);
    hb.rp_gear = hb.teeth * hb.lambda;
    hb.ta = std::tan(hb.pressure);
    hb.tt = std::tan(hb.taper);
    need(
        std::abs(hb.taper) < 0.45 * std::numbers::pi && std::abs(hb.ta * hb.tt) < 0.9,
        "The worm's taper is too steep"
    );
    const double rp_from = hb.pitch + hb.worm_from * hb.tt;
    const double rp_to = hb.pitch + hb.worm_to * hb.tt;
    need(rp_from > hb.dedendum && rp_to > hb.dedendum, "The worm's root reaches its axis");
    need(
        hb.hw_of(hb.addendum) > 0.0 && hb.hw_of(-hb.dedendum) < 0.5 * hb.lead,
        "The thread's section is no rack of trapezoids"
    );
    hb.detect_ring_blank();
    hb.validate_worm_clearance();
    hb.detect_crossings_and_crest();
    hb.certify_all_patches();
    fit_hob_face_master_geometry(hb);

    Shell shell;
    shell.tolerance = hb.tolerance;
    std::vector<FaceSpace> spaces(hb.teeth);
    init_hob_face_space_vertices(hb, shell, spaces);
    init_hob_face_space_edges(hb, shell, spaces);
    for (int j = 0; j < hb.teeth; ++j) {
        add_hob_face_slot_faces(
            hb,
            shell,
            spaces,
            j
        );
        add_hob_face_tooth_top(
            hb,
            shell,
            spaces,
            j
        );
    }
    add_hob_face_rims_and_bottom(hb, shell, spaces);
    brep_make::solid(shell.b, shell.faces, "The hobbed face gear");
    if (hb.ring)
        return shell.b;
    bop::Report report;
    const BRep result = bop::apply(
        hb.blank,
        shell.b,
        bop::Operation::Intersection,
        0.0,
        &report
    );
    need(
        report.failure.empty() && result.is_solid(),
        "The hobbed face gear could not be cut to the blank"
    );
    return result;
}

// ═══════════════════════════════════════════════════════════════════════════
// Cylindrical worm-wheel hobbing (`hob`)
// ═══════════════════════════════════════════════════════════════════════════

/// Per-tooth surfaces, vertices, and edges for a hobbed cylindrical worm wheel.
struct DiscSpace {
    std::array<NurbsSurface, 2> fl;              // Left/right transformed flank surfaces
    std::array<NurbsSurface, 2> cn;              // Left/right transformed trochoid surfaces
    Xform turn;                                  // Tooth rotation transform
    Vector toward;                               // Unit radial vector toward space center
    std::array<std::array<int, 2>, 2> out{};     // Outer-rim flank vertices `[side][end]`
    std::array<std::array<int, 2>, 2> joint{};   // Flank-to-trochoid join vertices `[side][end]`
    std::array<std::array<int, 2>, 2> foot{};    // Trochoid-to-root foot vertices `[side][end]`
    std::array<int, 2> e_out{};                  // Axial outer-rim flank edges `[side]`
    std::array<int, 2> e_joint{};                // Axial flank-to-trochoid join edges `[side]`
    std::array<int, 2> e_foot{};                 // Axial trochoid-to-root foot edges `[side]`
    std::array<std::array<int, 2>, 2> h_fl{};    // End-plane flank edges `[side][end]`
    std::array<std::array<int, 2>, 2> h_cn{};    // End-plane trochoid edges `[side][end]`
    std::array<int, 2> h_root{};                 // End-plane root torus arcs `[end]`
    std::array<int, 2> h_top{};                  // End-plane outer-cylinder top arcs `[end]`
};

/// State, rack-envelope kinematics, and BRep assembly for cylindrical worm-wheel hobbing.
struct HobDiscBuilder {
    const BRep& blank;        // Input disc or general blank solid
    Point origin;             // Blank axis origin
    Vector ez;                // Blank unit rotation axis
    Vector e;                 // Worm unit rotation axis
    Vector d;                 // Offset unit axis
    double a = 0.0;           // Center distance between worm and gear axes
    double h = 0.0;           // Worm height along `ez`
    double x0 = 0.0;          // Worm origin shift along `e`
    int teeth = 0;            // Gear tooth count
    double worm_from = 0.0;   // Worm active axial start
    double worm_to = 0.0;     // Worm active axial end
    double lead = 0.0;        // Worm axial lead
    double pitch = 0.0;       // Worm pitch radius
    double width = 0.0;       // Worm thread width at pitch radius
    double addendum = 0.0;    // Worm thread addendum
    double dedendum = 0.0;    // Worm thread dedendum
    double pressure = 0.0;    // Worm axial pressure angle
    double tolerance = 1e-7;  // Modeling tolerance
    double rho_lo = 0.0;      // Blank mesh minimum radius
    double rho_hi = 0.0;      // Blank mesh maximum radius
    double z_lo = 0.0;        // Blank mesh minimum Z
    double z_hi = 0.0;        // Blank mesh maximum Z
    double lambda = 0.0;      // Reduced lead `lead / (2 pi)`
    double rp = 0.0;          // Gear pitch radius `teeth * lambda`
    double ta = 0.0;          // `tan(pressure)`
    double rt = 0.0;          // Worm tip radius `pitch + addendum`
    double rr = 0.0;          // Worm root radius `pitch - dedendum`
    bool disc = true;         // True when blank is an exact coaxial cylinder disc
    double rho_out = 0.0;     // Construction outer cylinder radius
    double z0 = 0.0;          // Construction bottom Z
    double z1 = 0.0;          // Construction top Z
    double pitch_angle = 0.0; // Angular pitch `2 pi / teeth`
    int step = 0;             // Tooth-space ordering sign (`+1` or `-1`)
    double space_angle = 0.0; // Azimuth of space 0 center

    /// Returns thread half-width at worm radius `r`.
    double hw(double r) const {
        return 0.5 * width - (r - pitch) * ta;
    }

    /// Maps rack coordinates `(xr, y, z)` at worm angle `t` into the gear's 3D frame.
    Point place(
        double t,
        double xr,
        double y,
        double z
    ) const {
        const double phi = -t / teeth;
        const double cs = std::cos(phi);
        const double sn = std::sin(phi);
        return origin + e * (xr * cs - y * sn) + d * (xr * sn + y * cs) + ez * z;
    }

    /// Evaluates rack flank X coordinate and `dX/dY` slope at `(y, z)` for side `sigma`.
    double side_x(
        int sigma,
        double y,
        double z,
        double& slope
    ) const {
        const double p = y - a;
        const double q = z - h;
        const double r = std::hypot(p, q);
        slope = -lambda * q / (r * r) - sigma * ta * p / r;
        return x0 + lambda * (std::numbers::pi - std::atan2(q, a - y)) + sigma * hw(r);
    }

    /// Returns the worm tip `Y` coordinate in slice plane `z`.
    double tip(double z) const {
        return a - std::sqrt(rt * rt - (z - h) * (z - h));
    }

    /// Returns the worm root `Y` coordinate in slice plane `z`.
    double root(double z) const {
        return a - std::sqrt(rr * rr - (z - h) * (z - h));
    }

    /// Returns the gear radius of the flank-envelope contact point for `(sigma, y, z)`.
    double radius(int sigma, double y, double z) const {
        double s = 0.0;
        side_x(
            sigma,
            y,
            z,
            s
        );
        return std::hypot((y - rp) / s, y);
    }

    /// Evaluates the 3D flank-envelope contact point for `(sigma, y, z)`.
    Point contact(int sigma, double y, double z) const {
        double s = 0.0;
        const double x = side_x(
            sigma,
            y,
            z,
            s
        );
        return place(
            (x + (y - rp) / s) / lambda,
            -(y - rp) / s,
            y,
            z
        );
    }

    /// Solves for the `Y` coordinate where flank `sigma` reaches `rho_out` at height `z`.
    double rim(int sigma, double z) const {
        double lo = tip(z);
        double hi = root(z);
        need(radius(sigma, hi, z) > rho_out, "The blank reaches past what the thread's flanks cut");
        for (int i = 0; i < 200 && hi - lo > 1e-15 * a; ++i) {
            const double mid = 0.5 * (lo + hi);
            if (radius(sigma, mid, z) < rho_out)
                lo = mid;
            else
                hi = mid;
        }
        return 0.5 * (lo + hi);
    }

    /// Maps normalized axial coordinate `u in [0, 1]` to slice height `Z`.
    double zat(double u) const {
        return z0 + (z1 - z0) * u;
    }

    /// Evaluates flank surface `sigma` at `(u, v) in [0, 1]^2`.
    Point flank(int sigma, double u, double v) const {
        const double z = zat(u);
        const double y0 = tip(z);
        return contact(sigma, y0 + (rim(sigma, z) - y0) * v, z);
    }

    /// Evaluates tip-corner trochoid surface `sigma` at `(u, v) in [0, 1]^2`.
    Point corner(int sigma, double u, double v) const {
        const double z = zat(u);
        const double y = tip(z);
        double s = 0.0;
        const double x = side_x(
            sigma,
            y,
            z,
            s
        );
        const double t0 = x / lambda;
        const double t1 = (x + (y - rp) / s) / lambda;
        const double t = t0 + (t1 - t0) * v;
        return place(
            t,
            x - lambda * t,
            y,
            z
        );
    }

    /// Returns the azimuth angle of `p` about `(origin, ez)` in the `(e, d)` frame.
    double angle(const Point& p) const {
        return std::atan2((p - origin).dot(d), (p - origin).dot(e));
    }

    /// Evaluates signed penetration depth of `p` into the cylindrical worm at turn `t`.
    double worm_depth(const Point& p, double t) const {
        const Vector q = p - origin;
        const double phi = t / teeth;
        const double cs = std::cos(phi);
        const double sn = std::sin(phi);
        const double qe = q.dot(e);
        const double qd = q.dot(d);
        const double z = q.dot(ez);
        const double xr = qe * cs - qd * sn;
        const double y = qe * sn + qd * cs;
        const double dz = z - h;
        const double r = std::hypot(y - a, dz);
        double xi = xr + lambda * t - x0 - lambda * std::atan2(dz, y - a);
        xi -= lead * std::floor(xi / lead + 0.5);
        return std::min({
            r - rr,
            rt - r,
            hw(r) - std::abs(xi),
            xr - x0 - worm_from,
            worm_to - xr + x0,
        });
    }

    /// Maximizes `worm_depth(p, t)` over `t in [0, 2 pi teeth]`.
    double deepest_worm(const Point& p) const {
        constexpr int n = 6000;
        const double span = 2.0 * std::numbers::pi * teeth;
        std::vector<double> g(n + 1);
        double best = -1e300;
        for (int k = 0; k <= n; ++k) {
            g[k] = worm_depth(p, span * k / n);
            best = std::max(best, g[k]);
        }
        constexpr double ratio = 0.6180339887498949;
        for (int k = 1; k < n; ++k) {
            if (g[k] < g[k - 1] || g[k] < g[k + 1] || g[k] < -0.05 * rt)
                continue;
            double lo = span * (k - 1) / n;
            double hi = span * (k + 1) / n;
            double x1 = hi - ratio * (hi - lo);
            double x2 = lo + ratio * (hi - lo);
            double f1 = worm_depth(p, x1);
            double f2 = worm_depth(p, x2);
            for (int i = 0; i < 80 && hi - lo > 1e-13; ++i) {
                if (f1 > f2) {
                    hi = x2;
                    x2 = x1;
                    f2 = f1;
                    x1 = hi - ratio * (hi - lo);
                    f1 = worm_depth(p, x1);
                } else {
                    lo = x1;
                    x1 = x2;
                    f1 = f2;
                    x2 = lo + ratio * (hi - lo);
                    f2 = worm_depth(p, x2);
                }
            }
            best = std::max({best, f1, f2});
        }
        return best;
    }

    /// Returns the index of the next tooth space around the wheel in `step` order.
    int next_space(int j) const {
        return ((j + step) % teeth + teeth) % teeth;
    }
};

/// Callable 2D surface evaluator adapter for `HobDiscBuilder::flank` and `corner`.
struct HobDiscWallEval {
    const HobDiscBuilder* hd = nullptr; // Parent cylindrical hob builder
    int sigma = 1;                      // Flank sign (`-1` or `+1`)
    bool is_corner = false;             // True for tip-corner trochoid, false for flank

    /// Evaluates the flank or trochoid wall at `(u, v)`.
    Point operator()(double u, double v) const {
        if (is_corner)
            return hd->corner(sigma, u, v);
        return hd->flank(sigma, u, v);
    }
};

/// Validates single-envelope flank monotonicity and non-pointed tooth-space ordering on `hd`.
void verify_hob_disc_envelope_and_order(HobDiscBuilder& hd) {
    for (int k = 0; k <= 24; ++k) {
        const double z = hd.zat(k / 24.0);
        for (int sigma : {-1, 1}) {
            const double y0 = hd.tip(z);
            const double y1 = hd.rim(sigma, z);
            double last = 0.0;
            for (int i = 0; i <= 64; ++i) {
                double s = 0.0;
                const double y = y0 + (y1 - y0) * i / 64;
                const double rho = hd.radius(sigma, y, z);
                hd.side_x(
                    sigma,
                    y,
                    z,
                    s
                );
                need(
                    s * sigma > 0.0 && rho > last,
                    "The thread's flank does not cut a single envelope across the blank: "
                    "the blank's teeth would be undercut"
                );
                last = rho;
            }
        }
    }
    const double two_pi = 2.0 * std::numbers::pi;
    hd.pitch_angle = two_pi / hd.teeth;
    hd.step = 0;
    for (int k = 0; k <= 8; ++k) {
        const Point p_pos = hd.flank(1, k / 8.0, 1.0);
        const Point p_neg = hd.flank(-1, k / 8.0, 1.0);
        const double raw = hd.angle(p_pos) - hd.angle(p_neg);
        const double span = raw - two_pi * std::floor(raw / two_pi + 0.5);
        int way = 1;
        if (span > 0.0)
            way = -1;
        need(hd.step == 0 || way == hd.step, "The tooth spaces do not keep one order");
        hd.step = way;
        need(
            std::abs(span) < hd.pitch_angle - 1e-6,
            "The hobbed teeth come to points within the blank"
        );
    }
}

/// Detects disc blank bounds and validates worm ends, undercut absence, and ordering.
void validate_and_certify_hob_disc(HobDiscBuilder& hd) {
    hd.disc = true;
    for (int f = 0; f < hd.blank.face_count(); ++f) {
        const Surface& s = hd.blank.m_surfaces[hd.blank.m_faces[f].surface_index];
        const Vector q = s.origin() - hd.origin;
        const double z = q.dot(hd.ez);
        const double near = 1e-9 * hd.rho_hi;
        const bool coaxial = std::abs(std::abs(s.z().dot(hd.ez)) - 1.0) < 1e-12;
        bool match = false;
        if (s.kind() == Surface::Kind::Plane)
            match = std::min(std::abs(z - hd.z_lo), std::abs(z - hd.z_hi)) < near;
        else if (s.kind() == Surface::Kind::Cylinder)
            match = (q - hd.ez * z).magnitude() < near && std::abs(s.radius() - hd.rho_hi) < near;
        hd.disc = hd.disc && coaxial && match;
    }
    double margin = 0.01 * hd.rho_hi;
    if (hd.disc)
        margin = 0.0;
    hd.rho_out = hd.rho_hi + margin;
    hd.z0 = hd.z_lo - margin;
    hd.z1 = hd.z_hi + margin;
    need(
        std::abs(hd.z0 - hd.h) < hd.rr && std::abs(hd.z1 - hd.h) < hd.rr,
        "The thread's section by a plane square to the blank's axis must have a root side: "
        "the worm must cross the blank's rim"
    );
    for (double x : {std::max(0.0, -(hd.worm_from + hd.x0)), std::max(0.0, hd.worm_to + hd.x0)}) {
        for (int i = 0; i <= 720; ++i) {
            for (int k = 0; k <= 4; ++k) {
                const double r = hd.rr + (hd.rt - hd.rr) * k / 4;
                const double th = 2.0 * std::numbers::pi * i / 720;
                const double z = hd.h + r * std::sin(th);
                need(
                    z < hd.z0 || z > hd.z1 || std::hypot(x, hd.a + r * std::cos(th)) > hd.rho_out,
                    "The worm's ends reach the blank"
                );
            }
        }
    }
    verify_hob_disc_envelope_and_order(hd);
}

/// Certifies all four space-0 walls and tooth tops of `hd` against `deepest_worm`.
void certify_hob_disc_walls(HobDiscBuilder& hd) {
    hd.space_angle = 0.5 * (hd.angle(hd.flank(-1, 0.5, 0.0)) + hd.angle(hd.flank(1, 0.5, 0.0)));
    const double eps = 1e-6 * hd.rho_out;
    for (int sigma : {-1, 1}) {
        for (bool is_corner : {false, true}) {
            const HobDiscWallEval f{&hd, sigma, is_corner};
            for (int i = 0; i <= 4; ++i) {
                for (int j = 0; j <= 4; ++j) {
                    const double u = (0.5 + i) / 5.5;
                    const double v = (0.5 + j) / 5.5;
                    const Point p = f(u, v);
                    Vector n = (f(u + 1e-5, v) - f(u - 1e-5, v))
                        .cross(f(u, v + 1e-5) - f(u, v - 1e-5))
                        .normalized();
                    const Vector sp_dir =
                        hd.e * std::cos(hd.space_angle) + hd.d * std::sin(hd.space_angle);
                    const Point top =
                        hd.origin + sp_dir * hd.rho_out + hd.ez * (p - hd.origin).dot(hd.ez);
                    if (n.dot(top - p) < 0.0)
                        n = n * -1.0;
                    const Vector q = p - hd.origin;
                    const double z = q.dot(hd.ez);
                    const double rho = (q - hd.ez * z).magnitude();
                    if (z < hd.z_lo || z > hd.z_hi || rho > hd.rho_hi)
                        continue;
                    need(
                        hd.deepest_worm(p - n * eps) < 0.0 && hd.deepest_worm(p + n * eps) > 0.0,
                        "The hobbed tooth space is not what the thread sweeps"
                    );
                }
            }
        }
    }
    for (int k = 0; k < 5; ++k) {
        const double tooth = hd.space_angle - 0.5 * hd.step * hd.pitch_angle;
        const Point probe = hd.origin
            + (hd.e * std::cos(tooth) + hd.d * std::sin(tooth)) * (hd.rho_hi - eps)
            + hd.ez * (hd.z_lo + (hd.z_hi - hd.z_lo) * (k + 0.5) / 5);
        need(hd.deepest_worm(probe) < 0.0, "The thread reaches the hobbed teeth's tops");
    }
}

/// Adds a coaxial circular arc edge of radius `r` between `v0` and `v1` on `hd`.
int add_hob_disc_rim_arc(
    const HobDiscBuilder& hd,
    Shell& shell,
    int v0,
    int v1,
    double r
) {
    const Vector p = shell.at(v0) - hd.origin;
    const Vector q = shell.at(v1) - hd.origin;
    const double z = p.dot(hd.ez);
    const Vector bisector = ((p - hd.ez * z) + (q - hd.ez * q.dot(hd.ez))).normalized();
    const Point mid = hd.origin + bisector * r + hd.ez * z;
    const int cid = shell.b.add_curve_3d(arc(shell.at(v0), mid, shell.at(v1)));
    return shell.b.add_edge(
        cid,
        v0,
        v1,
        hd.tolerance
    );
}

/// Populates rotated flank/trochoid surfaces, vertices, and edges for all `hd.teeth` spaces.
void init_hob_disc_spaces(
    const HobDiscBuilder& hd,
    const std::array<NurbsSurface, 2>& flanks,
    const std::array<NurbsSurface, 2>& trochoids,
    Shell& shell,
    std::vector<DiscSpace>& spaces
) {
    const Vector o = hd.origin - Point(0, 0, 0);
    for (int j = 0; j < hd.teeth; ++j) {
        DiscSpace& s = spaces[j];
        s.turn = Xform::translation(o[0], o[1], o[2])
            * Xform::rotation(hd.ez, -hd.pitch_angle * j)
            * Xform::translation(-o[0], -o[1], -o[2]);
        s.toward = s.turn.transform_vector(
            hd.e * std::cos(hd.space_angle) + hd.d * std::sin(hd.space_angle)
        );
        for (int k = 0; k < 2; ++k) {
            const int sigma = 2 * k - 1;
            s.fl[k] = flanks[k].transformed(s.turn);
            s.cn[k] = trochoids[k].transformed(s.turn);
            for (int l = 0; l < 2; ++l) {
                s.out[k][l] = shell.vertex(s.turn.transform_point(hd.flank(sigma, l, 1.0)));
                s.joint[k][l] = shell.vertex(s.turn.transform_point(hd.flank(sigma, l, 0.0)));
                s.foot[k][l] = shell.vertex(s.turn.transform_point(hd.corner(sigma, l, 0.0)));
            }
            s.e_out[k] = shell.edge(s.fl[k].iso_curve(0, 1.0), s.out[k][0], s.out[k][1]);
            s.e_joint[k] = shell.edge(s.fl[k].iso_curve(0, 0.0), s.joint[k][0], s.joint[k][1]);
            s.e_foot[k] = shell.edge(s.cn[k].iso_curve(0, 0.0), s.foot[k][0], s.foot[k][1]);
            for (int l = 0; l < 2; ++l) {
                s.h_fl[k][l] = shell.edge(s.fl[k].iso_curve(1, l), s.joint[k][l], s.out[k][l]);
                s.h_cn[k][l] = shell.edge(s.cn[k].iso_curve(1, l), s.foot[k][l], s.joint[k][l]);
            }
        }
        for (int l = 0; l < 2; ++l)
            s.h_root[l] = add_hob_disc_rim_arc(
                hd,
                shell,
                s.foot[0][l],
                s.foot[1][l],
                hd.tip(hd.zat(l))
            );
    }
    for (int j = 0; j < hd.teeth; ++j) {
        const int nj = hd.next_space(j);
        for (int l = 0; l < 2; ++l)
            spaces[j].h_top[l] = add_hob_disc_rim_arc(
                hd,
                shell,
                spaces[j].out[1][l],
                spaces[nj].out[0][l],
                hd.rho_out
            );
    }
}

/// Projects vertex `v` of `shell` onto `srf` as a 2D UV `Point`.
Point uv_on_disc_surface(const Shell& shell, const Surface& srf, int v) {
    const std::pair<double, double> uv = srf.closest_parameters(shell.at(v));
    return Point(uv.first, uv.second, 0.0);
}

/// Emits a 4-edge analytic quad face on `srf` projecting vertex UV endpoints from `verts`.
void add_disc_analytic_quad(
    Shell& shell,
    const Surface& srf,
    const std::array<int, 4>& edges,
    const std::array<BRepOrientation, 4>& oris,
    const std::array<int, 4>& verts,
    const Vector& out_dir
) {
    const Point uv0 = uv_on_disc_surface(shell, srf, verts[0]);
    const Point uv1 = uv_on_disc_surface(shell, srf, verts[1]);
    const Point uv2 = uv_on_disc_surface(shell, srf, verts[2]);
    const Point uv3 = uv_on_disc_surface(shell, srf, verts[3]);
    shell.face(
        srf,
        {
            {edges[0], oris[0], uv0, uv1},
            {edges[1], oris[1], uv1, uv2},
            {edges[2], oris[2], uv2, uv3},
            {edges[3], oris[3], uv3, uv0},
        },
        out_dir
    );
}

/// Emits the two planar end-cap faces of `hd` across all `hd.teeth` tooth spaces.
void emit_hob_disc_end_caps(
    const HobDiscBuilder& hd,
    Shell& shell,
    const std::vector<DiscSpace>& spaces
) {
    const BRepOrientation fwd = BRepOrientation::Forward;
    const BRepOrientation rev = BRepOrientation::Reversed;
    for (int l = 0; l < 2; ++l) {
        std::vector<int> corners_v;
        std::map<int, brep_make::Use> curved;
        int j = 0;
        for (int k = 0; k < hd.teeth; ++k) {
            const DiscSpace& s = spaces[j];
            curved[static_cast<int>(corners_v.size())] = {s.h_fl[0][l], rev, Point(), Point()};
            corners_v.push_back(s.out[0][l]);
            curved[static_cast<int>(corners_v.size())] = {s.h_cn[0][l], rev, Point(), Point()};
            corners_v.push_back(s.joint[0][l]);
            curved[static_cast<int>(corners_v.size())] = {s.h_root[l], fwd, Point(), Point()};
            corners_v.push_back(s.foot[0][l]);
            curved[static_cast<int>(corners_v.size())] = {s.h_cn[1][l], fwd, Point(), Point()};
            corners_v.push_back(s.foot[1][l]);
            curved[static_cast<int>(corners_v.size())] = {s.h_fl[1][l], fwd, Point(), Point()};
            corners_v.push_back(s.joint[1][l]);
            curved[static_cast<int>(corners_v.size())] = {s.h_top[l], fwd, Point(), Point()};
            corners_v.push_back(s.out[1][l]);
            j = hd.next_space(j);
        }
        double dir_z = -1.0;
        if (l != 0)
            dir_z = 1.0;
        shell.flat(corners_v, hd.ez * dir_z, curved);
    }
}

/// Emits the left and right flank and trochoid NURBS faces for tooth space `s`.
void emit_hob_disc_space_walls(const HobDiscBuilder& hd, Shell& shell, const DiscSpace& s) {
    const BRepOrientation fwd = BRepOrientation::Forward;
    const BRepOrientation rev = BRepOrientation::Reversed;
    const Point c00(0, 0, 0);
    const Point c01(0, 1, 0);
    const Point c11(1, 1, 0);
    const Point c10(1, 0, 0);
    for (int k = 0; k < 2; ++k) {
        const Point pf = s.fl[k].point_at(0.5, 0.5);
        const Point pc = s.cn[k].point_at(0.5, 0.5);
        const Vector out_f =
            hd.origin + s.toward * hd.rho_out + hd.ez * (pf - hd.origin).dot(hd.ez) - pf;
        const Vector out_c =
            hd.origin + s.toward * hd.rho_out + hd.ez * (pc - hd.origin).dot(hd.ez) - pc;
        shell.face(
            Surface(s.fl[k]),
            {
                {s.h_fl[k][0], fwd, c00, c01, true},
                {s.e_out[k], fwd, c01, c11, true},
                {s.h_fl[k][1], rev, c11, c10, true},
                {s.e_joint[k], rev, c10, c00, true},
            },
            out_f
        );
        shell.face(
            Surface(s.cn[k]),
            {
                {s.h_cn[k][0], fwd, c00, c01, true},
                {s.e_joint[k], fwd, c01, c11, true},
                {s.h_cn[k][1], rev, c11, c10, true},
                {s.e_foot[k], rev, c10, c00, true},
            },
            out_c
        );
    }
}

/// Emits all flank, trochoid, root-torus, top-cylinder, and end-cap faces of `hd`.
void emit_hob_disc_faces(
    const HobDiscBuilder& hd,
    Shell& shell,
    const std::vector<DiscSpace>& spaces
) {
    const BRepOrientation fwd = BRepOrientation::Forward;
    const BRepOrientation rev = BRepOrientation::Reversed;
    for (int j = 0; j < hd.teeth; ++j) {
        const DiscSpace& s = spaces[j];
        emit_hob_disc_space_walls(hd, shell, s);
        const Surface torus = Surface::torus(
            hd.origin + hd.ez * hd.h,
            hd.ez,
            s.toward * -1.0,
            hd.a,
            hd.rt
        );
        add_disc_analytic_quad(
            shell,
            torus,
            {s.h_root[0], s.e_foot[1], s.h_root[1], s.e_foot[0]},
            {fwd, fwd, rev, rev},
            {s.foot[0][0], s.foot[1][0], s.foot[1][1], s.foot[0][1]},
            s.toward
        );
        const DiscSpace& n = spaces[hd.next_space(j)];
        const Vector between = (s.toward + n.toward).normalized();
        const Surface cylinder = Surface::cylinder(
            hd.origin,
            hd.ez,
            between * -1.0,
            hd.rho_out
        );
        add_disc_analytic_quad(
            shell,
            cylinder,
            {s.h_top[0], n.e_out[0], s.h_top[1], s.e_out[1]},
            {fwd, fwd, rev, rev},
            {s.out[1][0], n.out[0][0], n.out[0][1], s.out[1][1]},
            between
        );
    }
    emit_hob_disc_end_caps(hd, shell, spaces);
}

/// Runs cylindrical disc worm-wheel hobbing after validating rack-envelope conditions.
BRep run_hob_disc(HobDiscBuilder& hd) {
    hd.lambda = hd.lead / (2.0 * std::numbers::pi);
    hd.rp = hd.teeth * hd.lambda;
    hd.ta = std::tan(hd.pressure);
    hd.rt = hd.pitch + hd.addendum;
    hd.rr = hd.pitch - hd.dedendum;
    need(
        hd.hw(hd.rt) > 0.0 && hd.hw(hd.rr) < 0.5 * hd.lead,
        "The thread's section is no rack of trapezoids"
    );
    validate_and_certify_hob_disc(hd);
    certify_hob_disc_walls(hd);

    const double fit = 0.05 * hd.tolerance;
    std::array<NurbsSurface, 2> flanks;
    std::array<NurbsSurface, 2> trochoids;
    for (int k = 0; k < 2; ++k) {
        const int sigma = 2 * k - 1;
        flanks[k] = through(HobDiscWallEval{&hd, sigma, false}, fit);
        trochoids[k] = through(HobDiscWallEval{&hd, sigma, true}, fit);
    }
    Shell shell;
    shell.tolerance = hd.tolerance;
    std::vector<DiscSpace> spaces(hd.teeth);
    init_hob_disc_spaces(
        hd,
        flanks,
        trochoids,
        shell,
        spaces
    );
    emit_hob_disc_faces(hd, shell, spaces);
    brep_make::solid(shell.b, shell.faces, "The hobbed gear");
    if (hd.disc)
        return shell.b;
    bop::Report report;
    const BRep result = bop::apply(
        hd.blank,
        shell.b,
        bop::Operation::Intersection,
        0.0,
        &report
    );
    need(
        report.failure.empty() && result.is_solid(),
        "The hobbed gear could not be cut to the blank"
    );
    return result;
}

}

// ═══════════════════════════════════════════════════════════════════════════
// Internal `gear_impl` entry points
// ═══════════════════════════════════════════════════════════════════════════

/// Sweeps `solid` along `motion` over `[from, to]` via prism, threaded, or pointed sweep.
BRep generate(
    const BRep& solid,
    const std::function<Xform(double)>& motion,
    double from,
    double to,
    double tolerance
) {
    need(solid.is_solid(), "A sweep of a solid needs a solid");
    need(to > from, "A motion needs a parameter that grows");
    BRep result;
    const bool ok = prism(
            solid,
            motion,
            from,
            to,
            tolerance,
            result
        )
        || threaded(
            solid,
            motion,
            from,
            to,
            tolerance,
            result
        )
        || pointed(
            solid,
            motion,
            from,
            to,
            tolerance,
            result
        );
    need(
        ok,
        "No sweep is built for this solid under this motion: a prism moved in the planes "
        "square to its length is, a bar turned about an axis along its length while it moves "
        "along it, and a solid with flat sides through a point between two spheres about it, "
        "turned about the point"
    );
    return result;
}

/// Clips `solid` to `[inner_reach, outer_reach]` around `center` and sweeps it along `motion`.
BRep generate_within(
    const BRep& solid,
    const std::function<Xform(double)>& motion,
    double from,
    double to,
    const Point& center,
    double inner_reach,
    double outer_reach,
    double tolerance
) {
    need(solid.is_solid(), "A sweep of a solid needs a solid");
    need(
        outer_reach > inner_reach + tolerance && inner_reach >= 0.0,
        "A spherical reach needs an outer radius past the inner"
    );
    const double near = 1e-9 * (1.0 + outer_reach);
    for (int k = 0; k <= 32; ++k) {
        const Point moved_c = motion(from + (to - from) * k / 32.0).transform_point(center);
        need(moved_c.distance(center) <= near, "The motion does not keep the reach's center");
    }
    const Xform shift = Xform::translation(center[0], center[1], center[2]);
    BRep shell = BRep::create_sphere(outer_reach).transformed(shift);
    if (inner_reach > tolerance) {
        bop::Report r0;
        shell = bop::apply(
            shell,
            BRep::create_sphere(inner_reach).transformed(shift),
            bop::Operation::Difference,
            0.0,
            &r0
        );
        need(
            r0.failure.empty() && shell.is_solid(),
            "The spherical reach shell could not be built"
        );
    }
    bop::Report r1;
    const BRep clipped = bop::apply(
        solid,
        shell,
        bop::Operation::Intersection,
        0.0,
        &r1
    );
    need(
        r1.failure.empty() && clipped.is_solid(),
        "The solid could not be clipped to the spherical reach"
    );
    return generate(
        clipped,
        motion,
        from,
        to,
        tolerance
    );
}

/// Cuts a spur/worm wheel or face gear from `blank` by hobbing with a trapezoidal worm thread.
BRep hob(
    const BRep& blank,
    const Point& origin,
    const Vector& axis,
    int teeth,
    const Point& worm_origin,
    const Vector& worm_axis,
    double worm_from,
    double worm_to,
    double lead,
    double pitch,
    double width,
    double addendum,
    double dedendum,
    double pressure,
    double taper,
    double tolerance
) {
    need(blank.is_solid(), "A hob cuts a solid blank");
    need(
        teeth > 0
            && lead > 0.0
            && width > 0.0
            && width < lead
            && addendum > 0.0
            && dedendum > 0.0
            && worm_to > worm_from,
        "A worm needs a lead, a tooth narrower than it and a positive depth"
    );
    const Vector ez = axis.normalized();
    const Vector e = worm_axis.normalized();
    need(std::abs(e.dot(ez)) < 1e-12, "The worm's axis must be square to the blank's");
    const Vector c = worm_origin - origin;
    const double h = c.dot(ez);
    const double x0 = c.dot(e);
    const Vector cp = c - ez * h - e * x0;
    const double a = cp.magnitude();
    need(a > tolerance, "The worm's axis must be offset from the blank's");
    const Vector d = cp * (1.0 / a);
    need(e.cross(d).dot(ez) > 0.5, "The worm turns against its mesh with the blank");

    double rho_lo = 1e300;
    double rho_hi = 0.0;
    double z_lo = 1e300;
    double z_hi = -1e300;
    for (const Point& p : blank.mesh().to_vertices_and_faces().first) {
        const Vector q = p - origin;
        const double z = q.dot(ez);
        const double rho = (q - ez * z).magnitude();
        rho_lo = std::min(rho_lo, rho);
        rho_hi = std::max(rho_hi, rho);
        z_lo = std::min(z_lo, z);
        z_hi = std::max(z_hi, z);
    }
    const bool side_hob = taper == 0.0
        && dedendum < pitch
        && a > pitch + addendum
        && std::abs(z_lo - h) < pitch - dedendum
        && std::abs(z_hi - h) < pitch - dedendum;
    if (!side_hob) {
        HobFaceBuilder hb{
            blank,
            origin,
            ez,
            e,
            d,
            a,
            h,
            x0,
            teeth,
            worm_from,
            worm_to,
            lead,
            pitch,
            width,
            addendum,
            dedendum,
            pressure,
            taper,
            rho_lo,
            rho_hi,
            z_lo,
            z_hi,
            tolerance,
        };
        return run_hob_face(hb);
    }
    HobDiscBuilder hd{
        blank,
        origin,
        ez,
        e,
        d,
        a,
        h,
        x0,
        teeth,
        worm_from,
        worm_to,
        lead,
        pitch,
        width,
        addendum,
        dedendum,
        pressure,
        tolerance,
        rho_lo,
        rho_hi,
        z_lo,
        z_hi,
    };
    return run_hob_disc(hd);
}

}

namespace laika_cpp::brep_sweep {

// ═══════════════════════════════════════════════════════════════════════════
// Public `brep_sweep` gear generation API
// ═══════════════════════════════════════════════════════════════════════════

/// Sweeps `solid` along `motion` over `[from, to]` within `tolerance`.
BRep generate(
    const BRep& solid,
    const std::function<Xform(double)>& motion,
    double from,
    double to,
    double tolerance
) {
    return gear_impl::generate(
        solid,
        motion,
        from,
        to,
        tolerance
    );
}

/// Clips `solid` to a spherical shell about `center` and sweeps it along `motion`.
BRep generate_within(
    const BRep& solid,
    const std::function<Xform(double)>& motion,
    double from,
    double to,
    const Point& center,
    double inner_reach,
    double outer_reach,
    double tolerance
) {
    return gear_impl::generate_within(
        solid,
        motion,
        from,
        to,
        center,
        inner_reach,
        outer_reach,
        tolerance
    );
}

/// Hobs `teeth` tooth spaces into `blank` using the specified cylindrical or conical worm.
BRep hob(
    const BRep& blank,
    const Point& origin,
    const Vector& axis,
    int teeth,
    const Point& worm_origin,
    const Vector& worm_axis,
    double worm_from,
    double worm_to,
    double lead,
    double pitch,
    double width,
    double addendum,
    double dedendum,
    double pressure,
    double taper,
    double tolerance
) {
    return gear_impl::hob(
        blank,
        origin,
        axis,
        teeth,
        worm_origin,
        worm_axis,
        worm_from,
        worm_to,
        lead,
        pitch,
        width,
        addendum,
        dedendum,
        pressure,
        taper,
        tolerance
    );
}

}
