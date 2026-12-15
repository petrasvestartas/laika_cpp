#include "bop.h"
#include "brep_make.h"
#include "brep_sweep.h"
#include "nurbs_hermite.h"
#include "primitives.h"
#include "xform.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <map>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>

namespace laika_cpp::brep_sweep::gear_impl {
namespace {

void need(bool ok, const char* why) {
    if (!ok)
        throw std::runtime_error(why);
}

struct P2 {
    double x = 0.0, y = 0.0;
};
P2 operator+(P2 a, P2 b) { return {a.x + b.x, a.y + b.y}; }
P2 operator-(P2 a, P2 b) { return {a.x - b.x, a.y - b.y}; }
P2 operator*(P2 a, double s) { return {a.x * s, a.y * s}; }
double dot(P2 a, P2 b) { return a.x * b.x + a.y * b.y; }
double det(P2 a, P2 b) { return a.x * b.y - a.y * b.x; }
double length(P2 a) { return std::sqrt(dot(a, a)); }

/// How far a point lies inside a polygon: negative outside.
double depth(const P2* v, int n, P2 p) {
    double d2 = 1e300;
    bool in = false;
    for (int i = 0, j = n - 1; i < n; j = i++) {
        const P2 e = v[i] - v[j], w = p - v[j];
        const double ee = dot(e, e), t = ee > 0.0 ? std::clamp(dot(w, e) / ee, 0.0, 1.0) : 0.0;
        const P2 r = w - e * t;
        d2 = std::min(d2, dot(r, r));
        if ((v[i].y > p.y) != (v[j].y > p.y) && p.x < v[j].x + e.x * (p.y - v[j].y) / e.y)
            in = !in;
    }
    return in ? std::sqrt(d2) : -std::sqrt(d2);
}

/// A curve the boundary of the swept region may run along: the path of a corner, the envelope of a side, or a side where the motion starts or ends.
struct Arc {
    std::function<P2(double)> at;
    double a = 0.0, b = 1.0;
    bool straight = false;
    std::vector<double> cuts, joins;
};

/// A part of an arc on the boundary, run from `a` to `b` with the region on its left.
struct Piece {
    int arc = -1;
    double a = 0.0, b = 0.0;
};

/// The region of a plane a polygon covers as its corners move with one parameter (springrep sweep/solid/moving: the boundary is made of corner paths, side envelopes and the end positions, cut where they cross, a part kept where no position of the polygon covers it).
struct Region {
    std::function<void(double, std::vector<P2>&)> shape;
    int n = 0, samples = 4096;
    double t0 = 0.0, t1 = 1.0, scale = 1.0, stride = 0.0, h = 0.0;
    std::vector<P2> table;
    std::vector<Arc> arcs;
    std::vector<std::vector<Piece>> loops;
    mutable std::vector<double> g;
    mutable std::vector<P2> scratch;

    double time(int k) const { return t0 + (t1 - t0) * k / samples; }

    double depth_at(double t, P2 p) const {
        shape(t, scratch);
        return depth(scratch.data(), n, p);
    }

    /// The most a point lies inside the polygon over the motion; returns early once above `stop`.
    double deepest(P2 p, double stop) const {
        g.resize(samples + 1);
        double best = -1e300;
        for (int k = 0; k <= samples; ++k) {
            g[k] = depth(&table[size_t(k) * n], n, p);
            if (g[k] > stop)
                return g[k];
            best = std::max(best, g[k]);
        }
        const double ratio = 0.6180339887498949;
        for (int k = 0; k <= samples; ++k) {
            if (g[k] < -stride || (k > 0 && g[k - 1] > g[k]) || (k < samples && g[k + 1] > g[k]))
                continue;
            double lo = time(std::max(k - 1, 0)), hi = time(std::min(k + 1, samples));
            double x1 = hi - ratio * (hi - lo), x2 = lo + ratio * (hi - lo), f1 = depth_at(x1, p), f2 = depth_at(x2, p);
            for (int i = 0; i < 60 && hi - lo > 1e-14 * (t1 - t0); ++i) {
                if (f1 > f2)
                    hi = x2, x2 = x1, f2 = f1, x1 = hi - ratio * (hi - lo), f1 = depth_at(x1, p);
                else
                    lo = x1, x1 = x2, f1 = f2, x2 = lo + ratio * (hi - lo), f2 = depth_at(x2, p);
                if (std::max(f1, f2) > stop)
                    return std::max(f1, f2);
            }
            best = std::max({best, f1, f2});
        }
        return best;
    }

    void rate(double t, std::vector<P2>& v, std::vector<P2>& dv) const {
        std::vector<P2> s;
        dv.assign(n, P2{});
        const double c[3] = {45.0 / 60.0, -9.0 / 60.0, 1.0 / 60.0};
        for (int k = 1; k <= 3; ++k)
            for (double side : {1.0, -1.0}) {
                shape(t + side * k * h, s);
                for (int i = 0; i < n; ++i)
                    dv[i] = dv[i] + s[i] * (side * c[k - 1] / h);
            }
        shape(t, v);
    }

    /// Where side i touches its envelope at a time, as the fraction along the side; false where the side is not turning.
    bool touch(int i, double t, double& fraction, P2& p) const {
        std::vector<P2> v, dv;
        rate(t, v, dv);
        const int j = (i + 1) % n;
        const P2 e = v[j] - v[i], de = dv[j] - dv[i];
        const double turning = det(e, de);
        if (std::abs(turning) * (t1 - t0) < 1e-10 * dot(e, e))
            return false;
        fraction = -det(e, dv[i]) / turning;
        p = v[i] + e * fraction;
        return true;
    }

    bool touches(int i, double t) const {
        double f;
        P2 p;
        return touch(i, t, f, p) && f >= 0.0 && f <= 1.0;
    }

    void build() {
        std::vector<P2> v;
        table.resize(size_t(samples + 1) * n);
        P2 low{1e300, 1e300}, high{-1e300, -1e300};
        for (int k = 0; k <= samples; ++k) {
            shape(time(k), v);
            need(int(v.size()) == n, "A moving polygon changed its number of corners");
            for (int i = 0; i < n; ++i) {
                table[size_t(k) * n + i] = v[i];
                low = {std::min(low.x, v[i].x), std::min(low.y, v[i].y)}, high = {std::max(high.x, v[i].x), std::max(high.y, v[i].y)};
                if (k > 0)
                    stride = std::max(stride, length(v[i] - table[size_t(k - 1) * n + i]));
            }
        }
        scale = length(high - low);
        stride *= 2.0;
        h = (t1 - t0) / 2000.0;
        need(scale > 0.0, "A moving polygon has no size");

        // Corner paths, then the polygon where the motion starts and ends unless it ends as it began.
        for (int i = 0; i < n; ++i)
            arcs.push_back({[this, i](double t) {
                                std::vector<P2> s;
                                shape(t, s);
                                return s[i];
                            },
                            t0, t1, false, {}, {}});
        const P2* first = &table[0];
        const P2* last = &table[size_t(samples) * n];
        bool closed = true;
        for (int i = 0; i < n && closed; ++i) {
            bool found = false;
            for (int k = 0; k < n && !found; ++k) {
                const P2 a = first[k], b = first[(k + 1) % n], c = last[i], d = last[(i + 1) % n];
                found = (length(a - c) < 1e-9 * scale && length(b - d) < 1e-9 * scale) || (length(a - d) < 1e-9 * scale && length(b - c) < 1e-9 * scale);
            }
            closed = found;
        }
        if (!closed)
            for (const P2* end : {first, last})
                for (int i = 0; i < n; ++i) {
                    const P2 a = end[i], b = end[(i + 1) % n];
                    arcs.push_back({[a, b](double s) { return a + (b - a) * s; }, 0.0, 1.0, true, {}, {}});
                }

        // Side envelopes, over the times the touching point lies on the side.
        for (int i = 0; i < n; ++i) {
            std::vector<double> at(samples + 1, -1.0);
            for (int k = 0; k <= samples; ++k) {
                P2 p;
                if (!touch(i, time(k), at[k], p) || at[k] < 0.0 || at[k] > 1.0)
                    at[k] = -1.0;
            }
            for (int k = 0; k <= samples; ++k) {
                if (at[k] < 0.0 || (k > 0 && at[k - 1] >= 0.0))
                    continue;
                int e = k;
                // An envelope that stays at a corner is that corner's path.
                double inside = std::min(at[k], 1.0 - at[k]);
                while (e < samples && at[e + 1] >= 0.0)
                    ++e, inside = std::max(inside, std::min(at[e], 1.0 - at[e]));
                if (inside < 1e-7)
                    continue;
                const auto edge = [&](double out, double in) {
                    for (int it = 0; it < 60; ++it) {
                        const double mid = 0.5 * (out + in);
                        (touches(i, mid) ? in : out) = mid;
                    }
                    return in;
                };
                const double a = k > 0 ? edge(time(k - 1), time(k)) : t0, b = e < samples ? edge(time(e + 1), time(e)) : t1;
                for (double end : {a, b}) {
                    double f;
                    P2 p;
                    if (!touch(i, end, f, p))
                        continue;
                    if (f < 1e-6)
                        arcs[i].cuts.push_back(end);
                    if (f > 1.0 - 1e-6)
                        arcs[(i + 1) % n].cuts.push_back(end);
                    if (!closed && (end == t0 || end == t1))
                        arcs[n + (end == t0 ? 0 : n) + i].cuts.push_back(std::clamp(f, 0.0, 1.0));
                }
                arcs.push_back({[this, i](double t) {
                                    double f;
                                    P2 p;
                                    need(touch(i, t, f, p), "A side of a moving polygon stops turning on its envelope");
                                    return p;
                                },
                                a, b, false, {}, {}});
            }
        }
        for (Arc& a : arcs)
            a.joins = a.cuts, a.joins.push_back(a.a), a.joins.push_back(a.b);
        cross();
        choose();
    }

    double step(const Arc& a) const { return a.straight ? 1e-6 : 1e-6 * (t1 - t0); }

    /// Cuts every arc where it crosses another or itself.
    void cross() {
        struct Segment {
            int arc, index;
            P2 p, q;
            double s0, s1;
        };
        std::vector<Segment> segments;
        for (int r = 0; r < int(arcs.size()); ++r) {
            const Arc& a = arcs[r];
            const int m = a.straight ? 1 : std::max(8, int(std::ceil((a.b - a.a) / (t1 - t0) * samples)));
            P2 p = a.at(a.a);
            for (int k = 0; k < m; ++k) {
                const double s0 = a.a + (a.b - a.a) * k / m, s1 = a.a + (a.b - a.a) * (k + 1) / m;
                const P2 q = a.at(s1);
                if (length(q - p) > 1e-13 * scale)
                    segments.push_back({r, k, p, q, s0, s1});
                p = q;
            }
        }
        const double cell = scale / 1024.0;
        std::unordered_map<long long, std::vector<int>> grid;
        const auto key = [](long long i, long long j) { return i * 2000003LL + j; };
        for (int s = 0; s < int(segments.size()); ++s) {
            const Segment& g = segments[s];
            const long long i0 = std::floor(std::min(g.p.x, g.q.x) / cell), i1 = std::floor(std::max(g.p.x, g.q.x) / cell);
            const long long j0 = std::floor(std::min(g.p.y, g.q.y) / cell), j1 = std::floor(std::max(g.p.y, g.q.y) / cell);
            for (long long i = i0; i <= i1; ++i)
                for (long long j = j0; j <= j1; ++j) {
                    // A long straight side only enters the cells it passes through.
                    if (i1 - i0 + j1 - j0 > 4) {
                        const P2 c{(i + 0.5) * cell, (j + 0.5) * cell}, e = g.q - g.p;
                        if (std::abs(det(e, c - g.p)) > cell * length(e))
                            continue;
                    }
                    grid[key(i, j)].push_back(s);
                }
        }
        std::unordered_set<long long> seen;
        for (const auto& [k, list] : grid)
            for (size_t x = 0; x < list.size(); ++x)
                for (size_t y = x + 1; y < list.size(); ++y) {
                    const Segment& A = segments[list[x]];
                    const Segment& B = segments[list[y]];
                    if (A.arc == B.arc && std::abs(A.index - B.index) <= 1)
                        continue;
                    const P2 e = A.q - A.p, f = B.q - B.p, w = B.p - A.p;
                    const double d = det(e, f);
                    if (!(std::abs(d) > 1e-14 * length(e) * length(f)))
                        continue;
                    const double alpha = det(w, f) / d, beta = det(w, e) / d;
                    if (!(alpha >= -1e-3 && alpha <= 1.0 + 1e-3 && beta >= -1e-3 && beta <= 1.0 + 1e-3))
                        continue;
                    if (!seen.insert((long long)list[x] * (long long)segments.size() + list[y]).second)
                        continue;
                    meet(A.arc, A.s0 + alpha * (A.s1 - A.s0), B.arc, B.s0 + beta * (B.s1 - B.s0));
                }
        for (Arc& a : arcs) {
            std::sort(a.cuts.begin(), a.cuts.end());
            std::vector<double> kept{a.a};
            for (double c : a.cuts)
                if (c > a.a && c < a.b && length(a.at(c) - a.at(kept.back())) > 1e-9 * scale)
                    kept.push_back(c);
            while (kept.size() > 1 && length(a.at(a.b) - a.at(kept.back())) <= 1e-9 * scale)
                kept.pop_back();
            kept.push_back(a.b);
            a.cuts = kept;
        }
    }

    /// Newton on the crossing of two arcs from near it; both are cut there.
    void meet(int ra, double s, int rb, double u) {
        Arc& A = arcs[ra];
        Arc& B = arcs[rb];
        const double s_start = s, u_start = u, ha = step(A), hb = step(B);
        bool found = false;
        for (int it = 0; it < 40; ++it) {
            const P2 F = A.at(s) - B.at(u);
            if (length(F) < 1e-13 * scale) {
                found = true;
                break;
            }
            const P2 da = (A.at(s + ha) - A.at(s - ha)) * (0.5 / ha), db = (B.at(u + hb) - B.at(u - hb)) * (0.5 / hb);
            const double D = -det(da, db);
            if (std::abs(D) < 1e-12 * length(da) * length(db))
                break;
            s += det(F, db) / D;
            u += det(F, da) / D;
            if (!(std::abs(s - s_start) < 0.05 * (A.b - A.a) + 1e-3 * (t1 - t0)) || !(std::abs(u - u_start) < 0.05 * (B.b - B.a) + 1e-3 * (t1 - t0)))
                break;
        }
        if (!found)
            found = length(A.at(s) - B.at(u)) < 1e-10 * scale;
        if (!found)
            s = s_start, u = u_start;
        const double ea = 1e-9 * (A.b - A.a), eb = 1e-9 * (B.b - B.a);
        if (found && (s < A.a - ea || s > A.b + ea || u < B.a - eb || u > B.b + eb))
            return;
        if (ra == rb && std::abs(s - u) < 1e-6 * (A.b - A.a))
            return;
        // An envelope leaves a corner's path along it: a crossing found beside that join is the join.
        const P2 p = A.at(std::clamp(s, A.a, A.b));
        for (double ja : A.joins)
            for (double jb : B.joins)
                if (length(A.at(ja) - p) < 1e-5 * scale && length(A.at(ja) - B.at(jb)) < 1e-8 * scale)
                    return;
        A.cuts.push_back(std::clamp(s, A.a, A.b));
        B.cuts.push_back(std::clamp(u, B.a, B.b));
    }

    /// Keeps the parts no position of the polygon covers, and joins them into loops.
    void choose() {
        const double tol = 1e-9 * scale;
        std::vector<Piece> pieces;
        for (int r = 0; r < int(arcs.size()); ++r) {
            const Arc& a = arcs[r];
            for (size_t c = 0; c + 1 < a.cuts.size(); ++c) {
                const double c0 = a.cuts[c], c1 = a.cuts[c + 1], mid = 0.5 * (c0 + c1);
                double run = 0.0;
                for (int k = 0; k < 8; ++k)
                    run += length(a.at(c0 + (c1 - c0) * (k + 1) / 8.0) - a.at(c0 + (c1 - c0) * k / 8.0));
                if (run < 1e-8 * scale)
                    continue;
                const P2 q = a.at(mid);
                if (deepest(q, tol) > tol)
                    continue;
                const double d = 1e-3 * (c1 - c0);
                const P2 along = a.at(mid + d) - a.at(mid - d);
                need(length(along) > 0.0, "A part of a swept boundary stands still");
                const P2 left = P2{-along.y, along.x} * (1.0 / length(along));
                const double off = std::min(1e-6 * scale, 1e-2 * run);
                const bool in_left = deepest(q + left * off, 0.0) > 0.0, in_right = deepest(q - left * off, 0.0) > 0.0;
                if (in_left == in_right)
                    continue;
                for (double f : {1.0 / 6.0, 1.0 / 3.0, 2.0 / 3.0, 5.0 / 6.0})
                    need(deepest(a.at(c0 + (c1 - c0) * f), tol) <= tol, "A swept boundary crosses itself too closely to tell its parts apart");
                pieces.push_back(in_left ? Piece{r, c0, c1} : Piece{r, c1, c0});
            }
        }
        need(!pieces.empty(), "A swept region has no boundary");
        const int m = int(pieces.size());
        std::vector<int> next(m, -1), before(m, 0);
        for (int i = 0; i < m; ++i) {
            const P2 end = arcs[pieces[i].arc].at(pieces[i].b);
            for (int j = 0; j < m; ++j)
                if (length(arcs[pieces[j].arc].at(pieces[j].a) - end) < 1e-7 * scale) {
                    need(next[i] < 0, "A swept boundary touches itself");
                    next[i] = j;
                    ++before[j];
                }
            need(next[i] >= 0, "A swept boundary is left open");
        }
        for (int i = 0; i < m; ++i)
            need(before[i] == 1, "A swept boundary touches itself");
        std::vector<char> used(m, 0);
        for (int i = 0; i < m; ++i) {
            if (used[i])
                continue;
            std::vector<Piece> loop;
            for (int j = i; !used[j]; j = next[j])
                used[j] = 1, loop.push_back(pieces[j]);
            loops.push_back(loop);
        }
        // The loops must enclose the area a grid of points finds covered.
        double enclosed = 0.0;
        P2 low{1e300, 1e300}, high{-1e300, -1e300};
        for (const auto& loop : loops)
            enclosed += area(loop, &low, &high);
        const int grid = 40;
        int hits = 0;
        for (int i = 0; i < grid; ++i)
            for (int j = 0; j < grid; ++j)
                hits += deepest({low.x + (high.x - low.x) * (i + 0.37) / grid, low.y + (high.y - low.y) * (j + 0.61) / grid}, 0.0) > 0.0;
        const double box = (high.x - low.x) * (high.y - low.y), counted = box * hits / (grid * grid);
        need(std::abs(counted - enclosed) < 0.03 * box, "A swept boundary does not enclose the region swept");
    }

    double area(const std::vector<Piece>& loop, P2* low = nullptr, P2* high = nullptr) const {
        double sum = 0.0;
        for (const Piece& p : loop) {
            const Arc& a = arcs[p.arc];
            const int m = a.straight ? 1 : 64;
            P2 from = a.at(p.a);
            for (int k = 1; k <= m; ++k) {
                const P2 to = a.at(p.a + (p.b - p.a) * k / m);
                sum += 0.5 * det(from, to);
                if (low)
                    *low = {std::min(low->x, to.x), std::min(low->y, to.y)}, *high = {std::max(high->x, to.x), std::max(high->y, to.y)};
                from = to;
            }
        }
        return sum;
    }
};

/// A quintic through a function of one parameter from `a` to `b`, to within the tolerance, its ends at the given points.
NurbsCurve fitted(const std::function<Point(double)>& f, double a, double b, double h, const Point& start, const Point& end, double tolerance) {
    const double run = std::abs(b - a), way = b > a ? 1.0 : -1.0;
    const auto at = [&](double u) { return f(a + way * u); };
    for (int m = 2; m <= 2048; m *= 2) {
        std::vector<nurbs_hermite::QuinticSpan> spans(m);
        Point kp;
        Vector d1, d2;
        for (int k = 0; k <= m; ++k) {
            const double u = run * k / m;
            const Point p0 = at(u), a1 = at(u - h), b1 = at(u + h), a2 = at(u - 2.0 * h), b2 = at(u + 2.0 * h);
            const Point np = k == 0 ? start : k == m ? end : p0;
            const Vector nd1 = ((b1 - a1) * 8.0 - (b2 - a2)) * (1.0 / (12.0 * h));
            const Vector nd2 = (((b1 - p0) + (a1 - p0)) * 16.0 - ((b2 - p0) + (a2 - p0))) * (1.0 / (12.0 * h * h));
            if (k > 0)
                spans[k - 1] = {run * (k - 1) / m, u, kp, np, d1, nd1, d2, nd2};
            kp = np, d1 = nd1, d2 = nd2;
        }
        const NurbsCurve curve = nurbs_hermite::quintic(spans);
        need(curve.is_valid(), "A swept boundary could not be fitted");
        double worst = 0.0;
        for (int k = 0; k < m; ++k)
            for (double s : {0.25, 0.5, 0.75}) {
                const double u = run * (k + s) / m;
                worst = std::max(worst, curve.point_at(u).distance(at(u)));
            }
        if (worst <= tolerance)
            return curve;
    }
    throw std::runtime_error("A swept boundary could not be fitted to the tolerance");
}

bool planar_motion(const std::function<Xform(double)>& motion, double from, double to, const Vector& a) {
    for (int k = 0; k <= 32; ++k) {
        const Xform m = motion(from + (to - from) * k / 32.0);
        if ((m.transform_vector(a) - a).magnitude() > 1e-9 || std::abs((m.transform_point(Point(0, 0, 0)) - Point(0, 0, 0)).dot(a)) > 1e-9)
            return false;
    }
    return true;
}

Vector outward(const BRep& b, int f) {
    return b.m_surfaces[b.m_faces[f].surface_index].z() * (b.face_orientation(f) == BRepOrientation::Forward ? 1.0 : -1.0);
}

std::vector<Point> corners(const BRep& b, int f) {
    need(b.m_faces[f].wires.size() == 1, "An end of the solid has a hole");
    std::vector<Point> points;
    for (const BRepRef& r : b.wire_edges(b.m_faces[f].wires[0])) {
        const BRepEdge& e = b.m_edges[r.index];
        if (!e.degenerated)
            points.push_back(b.m_vertices[r.orientation == BRepOrientation::Forward ? e.start_vertex : e.end_vertex].point);
    }
    return points;
}

/// A prism under a motion in the planes square to its length: the swept region of its section, extruded.
bool prism(const BRep& solid, const std::function<Xform(double)>& motion, double from, double to, double tolerance, BRep& result) {
    for (int f = 0; f < solid.face_count(); ++f) {
        if (solid.m_surfaces[solid.m_faces[f].surface_index].kind() != Surface::Kind::Plane)
            return false;
    }
    for (int base = 0; base < solid.face_count(); ++base) {
        const Vector a = outward(solid, base) * -1.0;
        int top = -1, caps = 0;
        bool sides = true;
        for (int f = 0; f < solid.face_count(); ++f) {
            const double d = outward(solid, f).dot(a);
            if (std::abs(std::abs(d) - 1.0) < 1e-12)
                ++caps, top = d > 0.0 ? f : top;
            else
                sides = sides && std::abs(d) < 1e-12;
        }
        if (!sides || caps != 2 || top < 0 || !planar_motion(motion, from, to, a))
            continue;
        std::vector<Point> points = corners(solid, base);
        for (const BRepRef& r : solid.wire_edges(solid.m_faces[base].wires[0]))
            need(solid.edge_curve(r.index).kind() == Curve::Kind::Line, "A prism's section is no polygon");
        const Point o = points[0];
        const Vector ex = (points[1] - points[0]).normalized(), ey = a.cross(ex);
        const double height = (solid.m_surfaces[solid.m_faces[top].surface_index].origin() - o).dot(a);
        Region region;
        region.n = int(points.size());
        region.t0 = from, region.t1 = to;
        const auto flat = [&](const Point& p) { return P2{(p - o).dot(ex), (p - o).dot(ey)}; };
        double turn = 0.0;
        for (size_t i = 0; i < points.size(); ++i)
            turn += det(flat(points[i]), flat(points[(i + 1) % points.size()]));
        if (turn < 0.0)
            std::reverse(points.begin(), points.end());
        region.shape = [&](double t, std::vector<P2>& v) {
            const Xform m = motion(t);
            v.resize(points.size());
            for (size_t i = 0; i < points.size(); ++i)
                v[i] = flat(m.transform_point(points[i]));
        };
        region.build();
        std::vector<Curve> outline;
        std::vector<std::vector<Curve>> holes;
        for (const auto& loop : region.loops) {
            std::vector<Curve> curves;
            const auto lift = [&](P2 p) { return o + ex * p.x + ey * p.y; };
            for (size_t k = 0; k < loop.size(); ++k) {
                const Arc& arc = region.arcs[loop[k].arc];
                const Piece& after = loop[(k + 1) % loop.size()];
                const Point start = lift(arc.at(loop[k].a)), end = lift(region.arcs[after.arc].at(after.a));
                if (arc.straight)
                    curves.push_back(Curve::line(start, end));
                else
                    curves.push_back(Curve(fitted([&](double s) { return lift(arc.at(s)); }, loop[k].a, loop[k].b, 4.0 * region.h, start, end, 1e-10 * region.scale)));
            }
            if (region.area(loop) > 0.0) {
                need(outline.empty(), "A swept region is in more than one part");
                outline = curves;
            } else
                holes.push_back(curves);
        }
        need(!outline.empty(), "A swept region has no outer boundary");
        result = extrude(face(outline, holes, tolerance), a * height, tolerance);
        return true;
    }
    return false;
}

/// A shell built face by face on shared edges, each face turned to look out.
struct Shell {
    BRep b;
    std::vector<BRepRef> faces;
    std::map<std::pair<int, int>, int> lines;
    double tolerance = 1e-7;

    const Point& at(int v) const { return b.m_vertices[v].point; }
    int vertex(const Point& p) { return b.add_vertex(p, tolerance); }
    int edge(const NurbsCurve& c, int v0, int v1) { return b.add_edge(b.add_curve_3d(Curve(c)), v0, v1, tolerance); }
    brep_make::Use line(int v0, int v1, const Point& from, const Point& to) {
        const std::pair<int, int> key = std::minmax(v0, v1);
        auto it = lines.find(key);
        if (it == lines.end())
            it = lines.emplace(key, b.add_edge(b.add_curve_3d(Curve::line(at(key.first), at(key.second))), key.first, key.second, tolerance)).first;
        return {it->second, v0 == key.first ? BRepOrientation::Forward : BRepOrientation::Reversed, from, to, true};
    }
    void face(const Surface& s, std::vector<brep_make::Use> loop, const Vector& out, std::vector<Point> around = {}) {
        double area = 0.0, u = 0.0, v = 0.0;
        if (around.empty())
            for (const brep_make::Use& use : loop)
                around.push_back(use.from);
        for (size_t i = 0; i < around.size(); ++i) {
            const Point &p = around[i], &q = around[(i + 1) % around.size()];
            area += 0.5 * (p[0] * q[1] - q[0] * p[1]);
            u += p[0] / around.size(), v += p[1] / around.size();
        }
        if (area * s.normal_at(u, v).dot(out) < 0.0) {
            std::reverse(loop.begin(), loop.end());
            for (brep_make::Use& use : loop)
                std::swap(use.from, use.to), use.orientation = brep_reverse(use.orientation);
        }
        const int si = b.add_surface(s);
        faces.push_back(brep_make::face(b, si, {loop}, tolerance));
    }
    /// A planar face through corners joined by straight edges, or by the edge given between a corner and the next.
    void flat(const std::vector<int>& corners, const Vector& out, const std::map<int, brep_make::Use>& curved = {}) {
        const Vector z = out.normalized(), x = (at(corners[1]) - at(corners[0])).normalized(), y = z.cross(x);
        const Surface plane = Surface::plane(at(corners[0]), z, x);
        const auto flat_at = [&](const Point& p) { return Point((p - at(corners[0])).dot(x), (p - at(corners[0])).dot(y), 0.0); };
        const auto on = [&](int v) { return flat_at(at(v)); };
        std::vector<brep_make::Use> loop;
        std::vector<Point> around;
        for (size_t i = 0; i < corners.size(); ++i) {
            const int v0 = corners[i], v1 = corners[(i + 1) % corners.size()];
            const auto it = curved.find(int(i));
            around.push_back(on(v0));
            if (it == curved.end())
                loop.push_back(line(v0, v1, on(v0), on(v1)));
            else {
                loop.push_back({it->second.edge, it->second.orientation, on(v0), on(v1), false});
                around.push_back(flat_at(b.edge_curve(it->second.edge).nurbs().point_at_middle()));
            }
        }
        face(plane, loop, out, around);
    }
};

struct Track {
    std::vector<int> v, e;
    std::vector<NurbsCurve> c;
};

/// A bar of one section along an axis, turned about that axis while it moves along it at any lead: where each circle about the axis meets the section in one arc, what it passes through lies between the surface the section's leading side sweeps at its rear end and the one its trailing side sweeps at its front end, a ruled surface from each straight side, and between the cylinders its nearest and farthest points sweep.
bool threaded(const BRep& solid, const std::function<Xform(double)>& motion, double from, double to, double tolerance, BRep& result) {
    const double PI = 3.14159265358979323846;
    for (int f = 0; f < solid.face_count(); ++f) {
        const Surface::Kind kind = solid.m_surfaces[solid.m_faces[f].surface_index].kind();
        if (kind != Surface::Kind::Plane && kind != Surface::Kind::Cylinder)
            return false;
    }
    for (int base = 0; base < solid.face_count(); ++base) {
        if (solid.m_surfaces[solid.m_faces[base].surface_index].kind() != Surface::Kind::Plane)
            continue;
        const Vector a = outward(solid, base) * -1.0;
        int top = -1, caps = 0;
        bool sides = true;
        for (int f = 0; f < solid.face_count(); ++f) {
            const Surface& s = solid.m_surfaces[solid.m_faces[f].surface_index];
            if (s.kind() == Surface::Kind::Cylinder) {
                sides = sides && s.z().cross(a).magnitude() < 1e-12;
                continue;
            }
            const double d = outward(solid, f).dot(a);
            if (std::abs(std::abs(d) - 1.0) < 1e-12)
                ++caps, top = d > 0.0 ? f : top;
            else
                sides = sides && std::abs(d) < 1e-12;
        }
        if (!sides || caps != 2 || top < 0 || solid.m_faces[base].wires.size() != 1)
            continue;
        const std::vector<Point> points = corners(solid, base);
        const Point o = points[0];
        const Vector ex = (points[1] - points[0]).normalized(), ey = a.cross(ex);
        double size = 0.0;
        for (const Point& p : points)
            size = std::max(size, p.distance(o));

        // The motion: a turn about one line along `a` with a rise along it, both one way.
        const int samples = 1024;
        std::vector<Xform> ms;
        double most = 0.0, c = 1.0, sn = 0.0;
        Vector shift;
        bool keeps = true;
        for (int k = 0; k <= samples && keeps; ++k) {
            ms.push_back(motion(from + (to - from) * k / samples));
            keeps = (ms[k].transform_vector(a) - a).magnitude() < 1e-9;
            const Vector v = ms[k].transform_vector(ex);
            const double ck = v.dot(ex), sk = v.dot(ey), open = (1.0 - ck) * (1.0 - ck) + sk * sk;
            if (open > most)
                most = open, c = ck, sn = sk, shift = ms[k].transform_point(o) - o;
        }
        if (!keeps || most < 1e-6)
            continue;
        const double tx = shift.dot(ex), ty = shift.dot(ey);
        const Point center = o + ex * (((1.0 - c) * tx - sn * ty) / most) + ey * ((sn * tx + (1.0 - c) * ty) / most);
        std::vector<double> turned(samples + 1, 0.0), risen(samples + 1, 0.0);
        bool coaxial = true;
        for (int k = 0; k <= samples && coaxial; ++k) {
            const Vector d = ms[k].transform_point(center) - center, v = ms[k].transform_vector(ex);
            risen[k] = d.dot(a);
            coaxial = (d - a * risen[k]).magnitude() < 1e-9 * (1.0 + size);
            const double angle = std::atan2(v.dot(ey), v.dot(ex));
            turned[k] = k == 0 ? angle : turned[k - 1] + std::remainder(angle - turned[k - 1], 2.0 * PI);
        }
        if (!coaxial || risen[samples] == risen[0] || turned[samples] == turned[0])
            continue;
        const double way = turned[samples] > turned[0] ? 1.0 : -1.0, up = risen[samples] > risen[0] ? 1.0 : -1.0, total = std::abs(turned[samples] - turned[0]);
        for (int k = 0; k < samples; ++k)
            need((turned[k + 1] - turned[k]) * way > 0.0 && (risen[k + 1] - risen[k]) * up >= 0.0, "A bar turned about its axis turns back or sinks back");
        for (int f = 0; f < solid.face_count(); ++f) {
            const Surface& s = solid.m_surfaces[solid.m_faces[f].surface_index];
            if (s.kind() == Surface::Kind::Cylinder) {
                const Vector d = s.origin() - center;
                need((d - a * d.dot(a)).magnitude() < 1e-9 * (1.0 + size), "A round side of the bar is not about the axis it turns on");
            }
        }
        // The motion at an angle turned: the parameter found on the table, then by Newton.
        const auto moved = [&](double u) {
            int k = int(std::upper_bound(turned.begin(), turned.end(), u, [&](double x, double t) { return x < (t - turned[0]) * way; }) - turned.begin()) - 1;
            k = std::clamp(k, 0, samples - 1);
            const double dt = (to - from) / samples, slope = (turned[k + 1] - turned[k]) * way / dt;
            double t = from + dt * k + (u - (turned[k] - turned[0]) * way) / slope;
            const double target = turned[0] + way * u;
            for (int it = 0; it < 8; ++it) {
                const Vector v = motion(t).transform_vector(ex);
                const double miss = std::remainder(std::atan2(v.dot(ey), v.dot(ex)) - target, 2.0 * PI);
                t -= miss * way / slope;
                if (std::abs(miss) < 1e-15)
                    break;
            }
            return motion(t);
        };

        // The section, anticlockwise from its point nearest the axis.
        struct Side {
            P2 a, b;
            bool arc;
        };
        const auto flat = [&](const Point& p) { return P2{(p - center).dot(ex), (p - center).dot(ey)}; };
        std::vector<Side> section;
        double turn = 0.0;
        for (const BRepRef& r : solid.wire_edges(solid.m_faces[base].wires[0])) {
            const BRepEdge& e = solid.m_edges[r.index];
            const Curve curve = solid.edge_curve(r.index);
            const bool forward = r.orientation == BRepOrientation::Forward;
            const P2 p = flat(solid.m_vertices[forward ? e.start_vertex : e.end_vertex].point), q = flat(solid.m_vertices[forward ? e.end_vertex : e.start_vertex].point);
            if (curve.kind() == Curve::Kind::Circle) {
                if (length(flat(curve.origin())) > 1e-9 * (1.0 + size))
                    return false;
                const auto [d0, d1] = curve.domain();
                const P2 m = flat(curve.point_at(0.5 * (d0 + d1)));
                turn += det(p, m) + det(m, q);
            } else if (curve.kind() == Curve::Kind::Line)
                turn += det(p, q);
            else
                return false;
            section.push_back({p, q, curve.kind() == Curve::Kind::Circle});
        }
        if (turn < 0.0) {
            std::reverse(section.begin(), section.end());
            for (Side& side : section)
                std::swap(side.a, side.b);
        }
        // A round side a seam cuts in two is one side.
        for (size_t i = 0; section.size() > 1 && i < section.size();) {
            const size_t j = (i + 1) % section.size();
            if (section[i].arc && section[j].arc) {
                section[i].b = section[j].b;
                section.erase(section.begin() + j);
                i = j < i ? i - 1 : i;
            } else
                ++i;
        }
        int nearest = -1;
        double least = 1e300, where = 0.0;
        for (int i = 0; i < int(section.size()); ++i) {
            if (section[i].arc)
                continue;
            const P2 e = section[i].b - section[i].a;
            const double f = std::clamp(-dot(section[i].a, e) / dot(e, e), 0.0, 1.0), d = length(section[i].a + e * f);
            if (d < least - 1e-12 * size)
                least = d, nearest = i, where = f;
        }
        if (nearest < 0 || least < 1e-9 * size)
            return false;
        if (where > 1e-9 && where < 1.0 - 1e-9) {
            const P2 foot = section[nearest].a + (section[nearest].b - section[nearest].a) * where;
            section.insert(section.begin() + nearest + 1, {foot, section[nearest].b, false});
            section[nearest].b = foot;
            ++nearest;
        } else if (where >= 1.0 - 1e-9)
            nearest = (nearest + 1) % int(section.size());
        std::rotate(section.begin(), section.begin() + nearest, section.end());
        const int m = int(section.size());
        std::vector<P2> ahead{section[0].a}, behind{section[0].a};
        int round = -1;
        for (int i = 0; i < m; ++i)
            if (section[i].arc) {
                if (round >= 0)
                    return false;
                round = i;
            }
        int far = round;
        if (round < 0) {
            far = 0;
            for (int i = 0; i < m; ++i)
                if (length(section[i].b) > length(section[far].b))
                    far = i;
            ++far;
        }
        for (int i = 0; i < far; ++i)
            ahead.push_back(section[i].b);
        for (int i = m - 1; i > (round < 0 ? far - 1 : round); --i)
            behind.push_back(section[i].a);
        for (const std::vector<P2>* chain : {&ahead, &behind})
            for (size_t i = 0; i + 1 < chain->size(); ++i)
                if (dot((*chain)[i + 1] - (*chain)[i], (*chain)[i]) < -1e-9 * size * size || length((*chain)[i + 1]) <= length((*chain)[i]))
                    return false;
        if (ahead.size() < 2 || behind.size() < 2)
            return false;
        // The side the turn leads with meets a point first; the other leaves it last.
        const bool anticlockwise = det(ahead[0], ahead[1]) > 0.0;
        const std::vector<P2>& first = anticlockwise == (way > 0.0) ? ahead : behind;
        const std::vector<P2>& last = anticlockwise == (way > 0.0) ? behind : ahead;
        const int p = int(first.size()) - 1, q = int(last.size()) - 1;
        const double height = (solid.m_surfaces[solid.m_faces[top].surface_index].origin() - center).dot(a), rear = up > 0.0 ? 0.0 : height, front = height - rear;
        double width = 0.0;
        if (round >= 0) {
            width = std::atan2(det(last[q], first[p]), dot(last[q], first[p])) * way;
            if (width <= 0.0)
                width += 2.0 * PI;
            need(total > 2.0 * width, "A bar turned about its axis turns by less than twice its own width");
        }
        const auto place = [&](double u, P2 s, double z) { return moved(u).transform_point(center + ex * s.x + ey * s.y + a * z); };
        if (total > 2.0 * PI - width)
            for (int k = 0; k <= 256; ++k) {
                const double u = (total - (2.0 * PI - width)) * k / 256.0;
                need(((place(u + 2.0 * PI - width, {0, 0}, 0) - place(u, {0, 0}, 0)).dot(a)) * up > height, "A bar turned about its axis passes through what it swept a turn before");
            }

        Shell shell;
        shell.tolerance = tolerance;
        std::vector<double> breaks{0.0, total};
        if (round >= 0)
            breaks = {0.0, width, total - width, total};
        const double h = total / 5000.0, fit = 1e-10 * (1.0 + size);
        const auto path = [&](P2 s, double z, double u0, double u1, int v0, int v1) {
            return fitted([&](double u) { return place(u, s, z); }, u0, u1, h, shell.at(v0), shell.at(v1), fit);
        };
        const auto track = [&](P2 s, double z) {
            Track t;
            for (double u : breaks)
                t.v.push_back(shell.vertex(place(u, s, z)));
            for (size_t i = 0; i + 1 < breaks.size(); ++i) {
                t.c.push_back(path(s, z, breaks[i], breaks[i + 1], t.v[i], t.v[i + 1]));
                t.e.push_back(shell.edge(t.c.back(), t.v[i], t.v[i + 1]));
            }
            return t;
        };
        const auto ruled = [&](const NurbsCurve& low, const NurbsCurve& high) {
            const NurbsSurface s = Primitives::create_ruled(low, high);
            need(s.is_valid(), "A swept wall could not be ruled");
            return s;
        };
        const auto strip = [&](const Track& low, const Track& high, const std::function<Vector(double)>& out) {
            for (size_t i = 0; i + 1 < breaks.size(); ++i) {
                const NurbsSurface s = ruled(low.c[i], high.c[i]);
                const double v0 = s.domain(1).first, v1 = s.domain(1).second;
                const Point c00(0, v0, 0), c10(1, v0, 0), c11(1, v1, 0), c01(0, v1, 0);
                shell.face(Surface(s),
                           {{low.e[i], BRepOrientation::Forward, c00, c10, true}, shell.line(low.v[i + 1], high.v[i + 1], c10, c11), {high.e[i], BRepOrientation::Reversed, c11, c01, true}, shell.line(high.v[i], low.v[i], c01, c00)},
                           out(0.5 * (breaks[i] + breaks[i + 1])));
            }
        };
        const auto radial = [&](P2 s, double sign) {
            return [&, s, sign](double u) {
                const Point at = place(u, s, 0.0);
                const Vector d = at - center;
                return (d - a * d.dot(a)).normalized() * sign;
            };
        };
        const auto along = [&](double sign) {
            return [&, sign](double) { return a * sign; };
        };
        std::vector<Track> fr{track(first[0], rear)}, lf{track(first[0], front)};
        for (int k = 1; k <= p; ++k)
            fr.push_back(track(first[k], rear));
        for (int k = 1; k <= q; ++k)
            lf.push_back(track(last[k], front));
        strip(fr[0], lf[0], radial(first[0], -1.0));
        for (int k = 0; k < p; ++k)
            strip(fr[k], fr[k + 1], along(-up));
        for (int k = 0; k < q; ++k)
            strip(lf[k], lf[k + 1], along(up));
        // Where the motion starts the rear end and the trailing sides stay on the boundary; where it ends, the front end and the leading sides.
        const int n = int(breaks.size()) - 1;
        std::vector<int> sv{fr[0].v[0]}, ev{lf[0].v[n]};
        for (int k = 1; k <= q; ++k)
            sv.push_back(round < 0 && k == q ? fr[p].v[0] : shell.vertex(place(0.0, last[k], rear)));
        for (int k = 1; k <= p; ++k)
            ev.push_back(round < 0 && k == p ? lf[q].v[n] : shell.vertex(place(total, first[k], front)));
        const auto wall = [&](const std::vector<P2>& chain, int k, double u, double side) {
            const P2 d = chain[k + 1] - chain[k], mid = (chain[k] + chain[k + 1]) * 0.5;
            P2 normal{d.y, -d.x};
            if (det(mid, normal) * way * side < 0.0)
                normal = normal * -1.0;
            return moved(u).transform_vector(ex * normal.x + ey * normal.y);
        };
        for (int k = 0; k < q; ++k)
            shell.flat({sv[k], sv[k + 1], lf[k + 1].v[0], lf[k].v[0]}, wall(last, k, 0.0, -1.0));
        for (int k = 0; k < p; ++k)
            shell.flat({fr[k].v[n], fr[k + 1].v[n], ev[k + 1], ev[k]}, wall(first, k, total, 1.0));
        std::vector<int> start, end;
        for (int k = 0; k <= p; ++k)
            start.push_back(fr[k].v[0]), end.push_back(ev[k]);
        for (int k = q; k >= 1; --k) {
            if (round >= 0 || k < q)
                start.push_back(sv[k]), end.push_back(lf[k].v[n]);
        }
        if (round < 0) {
            strip(fr[p], lf[q], radial(first[p], 1.0));
            shell.flat(start, a * -up);
            shell.flat(end, a * up);
        } else {
            const Xform m0 = moved(0.0), m1 = moved(total);
            const auto bend = [&](const Xform& m, double z, int v0, int v1) {
                const NurbsCurve c = fitted(
                    [&](double psi) {
                        const double cs = std::cos(way * psi), sn = std::sin(way * psi);
                        return m.transform_point(center + ex * (last[q].x * cs - last[q].y * sn) + ey * (last[q].x * sn + last[q].y * cs) + a * z);
                    },
                    0.0, width, width / 400.0, shell.at(v0), shell.at(v1), fit);
                return std::pair<NurbsCurve, int>(c, shell.edge(c, v0, v1));
            };
            const auto [rear_arc, rear_edge] = bend(m0, rear, sv[q], fr[p].v[0]);
            const auto [front_arc, front_edge] = bend(m1, front, lf[q].v[n], ev[p]);
            shell.flat(start, a * -up, {{p, {rear_edge, BRepOrientation::Reversed, Point(), Point(), false}}});
            shell.flat(end, a * up, {{p, {front_edge, BRepOrientation::Reversed, Point(), Point(), false}}});
            const Vector out0 = radial(last[q], 1.0)(0.5 * width), out1 = radial(first[p], 1.0)(0.5 * (total - width)), out2 = radial(first[p], 1.0)(total - 0.5 * width);
            const BRepOrientation F = BRepOrientation::Forward, R = BRepOrientation::Reversed;
            {
                const NurbsSurface s = ruled(rear_arc, lf[q].c[0]);
                const double v0 = s.domain(1).first, v1 = s.domain(1).second;
                const Point c00(0, v0, 0), c10(1, v0, 0), c11(1, v1, 0), c01(0, v1, 0);
                shell.face(Surface(s), {{rear_edge, F, c00, c10, true}, shell.line(fr[p].v[0], lf[q].v[1], c10, c11), {lf[q].e[0], R, c11, c01, true}, shell.line(lf[q].v[0], sv[q], c01, c00)}, out0);
            }
            {
                const NurbsSurface s = ruled(path(first[p], rear, 0.0, total - width, fr[p].v[0], fr[p].v[2]), path(last[q], front, width, total, lf[q].v[1], lf[q].v[3]));
                const double v0 = s.domain(1).first, v1 = s.domain(1).second, x1 = width / (total - width), x2 = (total - 2.0 * width) / (total - width);
                const Point c00(0, v0, 0), cx0(x1, v0, 0), c10(1, v0, 0), c11(1, v1, 0), cx1(x2, v1, 0), c01(0, v1, 0);
                shell.face(Surface(s),
                           {{fr[p].e[0], F, c00, cx0, true}, {fr[p].e[1], F, cx0, c10, true}, shell.line(fr[p].v[2], lf[q].v[3], c10, c11), {lf[q].e[2], R, c11, cx1, true}, {lf[q].e[1], R, cx1, c01, true}, shell.line(lf[q].v[1], fr[p].v[0], c01, c00)},
                           out1);
            }
            {
                const NurbsSurface s = ruled(fr[p].c[2], front_arc);
                const double v0 = s.domain(1).first, v1 = s.domain(1).second;
                const Point c00(0, v0, 0), c10(1, v0, 0), c11(1, v1, 0), c01(0, v1, 0);
                shell.face(Surface(s), {{fr[p].e[2], F, c00, c10, true}, shell.line(fr[p].v[3], ev[p], c10, c11), {front_edge, R, c11, c01, true}, shell.line(lf[q].v[3], fr[p].v[2], c01, c00)}, out2);
            }
        }
        brep_make::solid(shell.b, shell.faces, "The swept solid");
        result = shell.b;
        return true;
    }
    return false;
}

/// A solid between two spheres about a point, its sides planes through the point, under a motion that keeps the point: between the spheres, the cone from the point over the region its section sweeps on a sphere, found on a plane square to the middle of the motion, where the great circles of its sides are straight.
bool pointed(const BRep& solid, const std::function<Xform(double)>& motion, double from, double to, double tolerance, BRep& result) {
    int planes = 0;
    bool any = false;
    double radii[2] = {1e300, 0.0};
    Point apex;
    for (int f = 0; f < solid.face_count(); ++f) {
        const Surface& s = solid.m_surfaces[solid.m_faces[f].surface_index];
        if (s.kind() == Surface::Kind::Sphere) {
            if (any && s.origin().distance(apex) > 1e-9 * (1.0 + s.radius()))
                return false;
            apex = s.origin(), any = true;
            radii[0] = std::min(radii[0], s.radius()), radii[1] = std::max(radii[1], s.radius());
        } else if (s.kind() == Surface::Kind::Plane)
            ++planes;
        else
            return false;
    }
    if (!any || planes < 3 || !(radii[0] > 0.0) || !(radii[1] > radii[0]))
        return false;
    const double near = 1e-9 * (1.0 + radii[1]);
    std::vector<Vector> normals;
    for (int f = 0; f < solid.face_count(); ++f) {
        const Surface& s = solid.m_surfaces[solid.m_faces[f].surface_index];
        if (s.kind() == Surface::Kind::Sphere && std::abs(s.radius() - radii[0]) > near && std::abs(s.radius() - radii[1]) > near)
            return false;
        if (s.kind() != Surface::Kind::Plane)
            continue;
        if (std::abs((s.origin() - apex).dot(s.z())) > near)
            return false;
        normals.push_back(s.z());
    }
    for (int k = 0; k <= 32; ++k)
        if (motion(from + (to - from) * k / 32.0).transform_point(apex).distance(apex) > near)
            return false;
    // The corners of the section: where two sides meet the outer sphere, in order round their middle; each must share a side with the next.
    std::vector<Vector> rays;
    Vector axis(0, 0, 0);
    for (const BRepVertex& vertex : solid.m_vertices) {
        const Vector r = vertex.point - apex;
        int sides = 0;
        for (const Vector& normal : normals)
            sides += std::abs(r.dot(normal)) < near;
        if (std::abs(r.magnitude() - radii[1]) < near && sides >= 2 && std::none_of(rays.begin(), rays.end(), [&](const Vector& o) { return (o - r.normalized()).magnitude() < 1e-9; }))
            rays.push_back(r.normalized()), axis = axis + r.normalized();
    }
    if (int(rays.size()) != planes || axis.magnitude() < 1e-6)
        return false;
    axis = axis.normalized();
    const Vector ax = (std::abs(axis[0]) < 0.9 ? Vector(1, 0, 0) : Vector(0, 1, 0)).cross(axis).normalized(), ay = axis.cross(ax);
    std::sort(rays.begin(), rays.end(), [&](const Vector& l, const Vector& r) { return std::atan2(l.dot(ay), l.dot(ax)) < std::atan2(r.dot(ay), r.dot(ax)); });
    for (size_t i = 0; i < rays.size(); ++i) {
        const Vector &r0 = rays[i], &r1 = rays[(i + 1) % rays.size()];
        if (std::none_of(normals.begin(), normals.end(), [&](const Vector& normal) { return std::abs(r0.dot(normal)) < 1e-9 && std::abs(r1.dot(normal)) < 1e-9; }))
            return false;
    }
    Vector middle(0, 0, 0);
    for (int k = 0; k <= 64; ++k)
        for (const Vector& r : rays)
            middle = middle + motion(from + (to - from) * k / 64.0).transform_vector(r);
    need(middle.magnitude() > 1e-6, "A pointed solid turns too far about its point for one map of the sphere");
    const Vector g = middle.normalized(), e1 = (std::abs(g[0]) < 0.9 ? Vector(1, 0, 0) : Vector(0, 1, 0)).cross(g).normalized(), e2 = g.cross(e1);
    const auto flat = [&](const Vector& r) {
        need(r.dot(g) > 0.2, "A pointed solid turns too far about its point for one map of the sphere");
        return P2{r.dot(e1) / r.dot(g), r.dot(e2) / r.dot(g)};
    };
    double turn = 0.0;
    for (size_t i = 0; i < rays.size(); ++i)
        turn += det(flat(motion(from).transform_vector(rays[i])), flat(motion(from).transform_vector(rays[(i + 1) % rays.size()])));
    if (turn < 0.0)
        std::reverse(rays.begin(), rays.end());
    Region region;
    region.n = int(rays.size());
    region.t0 = from, region.t1 = to;
    region.shape = [&](double t, std::vector<P2>& v) {
        const Xform m = motion(t);
        v.resize(rays.size());
        for (size_t i = 0; i < rays.size(); ++i)
            v[i] = flat(m.transform_vector(rays[i]));
    };
    region.build();
    need(region.loops.size() == 1 && region.area(region.loops[0]) > 0.0, "A pointed solid sweeps a region with a hole or in parts");
    const std::vector<Piece>& loop = region.loops[0];
    const int n = int(loop.size());
    const auto lift = [&](P2 p) {
        const Vector r = (g + e1 * p.x + e2 * p.y).normalized();
        return Point(r[0], r[1], r[2]);
    };
    Shell shell;
    shell.tolerance = tolerance;
    std::vector<Point> joints;
    for (const Piece& piece : loop)
        joints.push_back(lift(region.arcs[piece.arc].at(piece.a)));
    std::vector<int> v[2], e[2];
    std::vector<NurbsCurve> c[2];
    std::vector<Vector> outs;
    const auto scaled = [&](const Point& p, double r) { return apex + (p - Point(0, 0, 0)) * r; };
    for (int side = 0; side < 2; ++side)
        for (const Point& j : joints)
            v[side].push_back(shell.vertex(scaled(j, radii[side])));
    for (int k = 0; k < n; ++k) {
        const Arc& arc = region.arcs[loop[k].arc];
        const auto at = [&](double s) { return lift(arc.at(s)); };
        const NurbsCurve unit = fitted(at, loop[k].a, loop[k].b, arc.straight ? 1e-3 : 4.0 * region.h, joints[k], joints[(k + 1) % n], 1e-11);
        for (int side = 0; side < 2; ++side) {
            NurbsCurve curve = unit;
            for (int i = 0; i < curve.cv_count(); ++i)
                curve.set_cv(i, scaled(curve.get_cv(i), radii[side]));
            c[side].push_back(curve);
            e[side].push_back(shell.edge(curve, v[side][k], v[side][(k + 1) % n]));
        }
        const double mid = 0.5 * (loop[k].a + loop[k].b), d = 1e-3 * (loop[k].b - loop[k].a);
        const Point pm = at(mid);
        outs.push_back((at(mid + d) - at(mid - d)).cross(pm - Point(0, 0, 0)));
    }
    const BRepOrientation F = BRepOrientation::Forward, R = BRepOrientation::Reversed;
    for (int k = 0; k < n; ++k) {
        const int k1 = (k + 1) % n;
        const NurbsSurface s = Primitives::create_ruled(c[0][k], c[1][k]);
        need(s.is_valid(), "A swept wall could not be ruled");
        const double v0 = s.domain(1).first, v1 = s.domain(1).second;
        const Point c00(0, v0, 0), c10(1, v0, 0), c11(1, v1, 0), c01(0, v1, 0);
        shell.face(Surface(s), {{e[0][k], F, c00, c10, true}, shell.line(v[0][k1], v[1][k1], c10, c11), {e[1][k], R, c11, c01, true}, shell.line(v[1][k], v[0][k], c01, c00)}, outs[k]);
    }
    for (int side = 0; side < 2; ++side) {
        const Surface sphere = Surface::sphere(apex, e2, g * -1.0, radii[side]);
        std::vector<brep_make::Use> uses;
        std::vector<Point> around;
        const auto on = [&](const Point& p) {
            const std::pair<double, double> uv = sphere.closest_parameters(p);
            return Point(uv.first, uv.second, 0.0);
        };
        for (int k = 0; k < n; ++k) {
            uses.push_back({e[side][k], F, on(shell.at(v[side][k])), on(shell.at(v[side][(k + 1) % n])), false});
            around.push_back(uses.back().from);
            around.push_back(on(c[side][k].point_at_middle()));
        }
        shell.face(sphere, uses, g * (side == 0 ? -1.0 : 1.0), around);
    }
    brep_make::solid(shell.b, shell.faces, "The swept solid");
    result = shell.b;
    return true;
}

}

BRep generate(const BRep& solid, const std::function<Xform(double)>& motion, double from, double to, double tolerance) {
    need(solid.is_solid(), "A sweep of a solid needs a solid");
    need(to > from, "A motion needs a parameter that grows");
    BRep result;
    need(prism(solid, motion, from, to, tolerance, result) || threaded(solid, motion, from, to, tolerance, result) || pointed(solid, motion, from, to, tolerance, result),
         "No sweep is built for this solid under this motion: a prism moved in the planes square to its length is, a bar turned about an axis along its length while it moves along it, and a solid with flat sides through a point between two spheres about it, turned about the point");
    return result;
}

BRep generate_within(const BRep& solid, const std::function<Xform(double)>& motion, double from, double to, const Point& center, double inner_reach, double outer_reach, double tolerance) {
    need(solid.is_solid(), "A sweep of a solid needs a solid");
    need(outer_reach > inner_reach + tolerance && inner_reach >= 0.0, "A spherical reach needs an outer radius past the inner");
    const double near = 1e-9 * (1.0 + outer_reach);
    for (int k = 0; k <= 32; ++k)
        need(motion(from + (to - from) * k / 32.0).transform_point(center).distance(center) <= near, "The motion does not keep the reach's center");
    BRep shell = BRep::create_sphere(outer_reach).transformed(Xform::translation(center[0], center[1], center[2]));
    if (inner_reach > tolerance) {
        bop::Report r0;
        shell = bop::apply(shell, BRep::create_sphere(inner_reach).transformed(Xform::translation(center[0], center[1], center[2])), bop::Operation::Difference, 0.0, &r0);
        need(r0.failure.empty() && shell.is_solid(), "The spherical reach shell could not be built");
    }
    bop::Report r1;
    const BRep clipped = bop::apply(solid, shell, bop::Operation::Intersection, 0.0, &r1);
    need(r1.failure.empty() && clipped.is_solid(), "The solid could not be clipped to the spherical reach");
    return generate(clipped, motion, from, to, tolerance);
}


namespace {

/// The quintic spline with `count` even spans over [0, 1] through values at its Greville abscissae.
struct Greville {
    int size;
    std::vector<double> knots, sites, lu;
    std::vector<int> pivot;

    int basis(double x, double* values) const {
        int span = 5;
        while (span < size - 1 && knots[span + 1] <= x)
            ++span;
        double left[6], right[6];
        values[0] = 1;
        for (int j = 1; j <= 5; ++j) {
            left[j] = x - knots[span + 1 - j], right[j] = knots[span + j] - x;
            double saved = 0;
            for (int r = 0; r < j; ++r) {
                const double t = values[r] / (right[r + 1] + left[j - r]);
                values[r] = saved + right[r + 1] * t, saved = left[j - r] * t;
            }
            values[j] = saved;
        }
        return span - 5;
    }

    explicit Greville(int count) : size(count + 5), knots(6, 0.0), lu(size_t(size) * size, 0.0), pivot(size) {
        for (int j = 1; j < count; ++j)
            knots.push_back(double(j) / count);
        knots.insert(knots.end(), 6, 1.0);
        for (int i = 0; i < size; ++i) {
            double g = 0;
            for (int k = 1; k <= 5; ++k)
                g += knots[i + k] / 5;
            sites.push_back(g);
            double values[6];
            const int first = basis(g, values);
            for (int j = 0; j <= 5; ++j)
                lu[size_t(i) * size + first + j] = values[j];
        }
        for (int k = 0; k < size; ++k) {
            pivot[k] = k;
            for (int i = k + 1; i < size; ++i)
                if (std::abs(lu[size_t(i) * size + k]) > std::abs(lu[size_t(pivot[k]) * size + k]))
                    pivot[k] = i;
            std::swap_ranges(lu.begin() + size_t(k) * size + k, lu.begin() + size_t(k + 1) * size, lu.begin() + size_t(pivot[k]) * size + k);
            for (int i = k + 1; i < size; ++i) {
                const double m = lu[size_t(i) * size + k] /= lu[size_t(k) * size + k];
                for (int j = k + 1; j < size; ++j)
                    lu[size_t(i) * size + j] -= m * lu[size_t(k) * size + j];
            }
        }
    }

    void solve(std::vector<Point>& v) const {
        for (int k = 0; k < size; ++k) {
            std::swap(v[k], v[pivot[k]]);
            for (int i = k + 1; i < size; ++i)
                v[i] = v[i] + (v[k] - Point(0, 0, 0)) * -lu[size_t(i) * size + k];
        }
        for (int k = size - 1; k >= 0; --k) {
            Vector s = v[k] - Point(0, 0, 0);
            for (int j = k + 1; j < size; ++j)
                s = s - (v[j] - Point(0, 0, 0)) * lu[size_t(k) * size + j];
            v[k] = Point(0, 0, 0) + s * (1.0 / lu[size_t(k) * size + k]);
        }
    }
};

/// The quintic surface through f over the unit square at a grid of Greville abscissae, each way as fine as brings it within the tolerance of f midway between them.
NurbsSurface through(const std::function<Point(double, double)>& f, double tolerance) {
    int count[2] = {2, 2};
    for (int round = 0; round < 12; ++round) {
        const Greville gu(count[0]), gv(count[1]);
        std::vector<std::vector<Point>> cv(gu.size, std::vector<Point>(gv.size));
        for (int i = 0; i < gu.size; ++i)
            for (int j = 0; j < gv.size; ++j)
                cv[i][j] = f(gu.sites[i], gv.sites[j]);
        for (int i = 0; i < gu.size; ++i)
            gv.solve(cv[i]);
        std::vector<Point> column(gu.size);
        for (int j = 0; j < gv.size; ++j) {
            for (int i = 0; i < gu.size; ++i)
                column[i] = cv[i][j];
            gu.solve(column);
            for (int i = 0; i < gu.size; ++i)
                cv[i][j] = column[i];
        }
        NurbsSurface s(3, false, 6, 6, gu.size, gv.size);
        s.m_nurbsknot[0].assign(gu.knots.begin() + 1, gu.knots.end() - 1);
        s.m_nurbsknot[1].assign(gv.knots.begin() + 1, gv.knots.end() - 1);
        for (int i = 0; i < gu.size; ++i)
            for (int j = 0; j < gv.size; ++j)
                s.set_cv(i, j, cv[i][j]);
        double off[2] = {0, 0};
        for (int i = 0; i + 1 < gu.size; ++i)
            for (int j = 0; j < gv.size; j += 2) {
                const double u = 0.5 * (gu.sites[i] + gu.sites[i + 1]);
                off[0] = std::max(off[0], s.point_at(u, gv.sites[j]).distance(f(u, gv.sites[j])));
            }
        for (int i = 0; i < gu.size; i += 2)
            for (int j = 0; j + 1 < gv.size; ++j) {
                const double v = 0.5 * (gv.sites[j] + gv.sites[j + 1]);
                off[1] = std::max(off[1], s.point_at(gu.sites[i], v).distance(f(gu.sites[i], v)));
            }
        if (off[0] <= tolerance && off[1] <= tolerance) {
            need(s.is_valid(), "A hobbed surface could not be made");
            return s;
        }
        for (int k = 0; k < 2; ++k)
            if (off[k] > tolerance)
                count[k] = std::min(512, 2 * count[k]);
    }
    throw std::runtime_error("A hobbed surface could not be fitted to the tolerance");
}

NurbsCurve curve_through(const std::function<Point(double)>& f, double tolerance) {
    for (int count = 2; count <= 512; count *= 2) {
        const Greville g(count);
        std::vector<Point> cv(g.size);
        for (int i = 0; i < g.size; ++i)
            cv[i] = f(g.sites[i]);
        g.solve(cv);
        NurbsCurve c(3, false, 6, g.size);
        c.m_nurbsknot.assign(g.knots.begin() + 1, g.knots.end() - 1);
        for (int i = 0; i < g.size; ++i)
            c.set_cv(i, cv[i]);
        double off = 0.0;
        for (int i = 0; i + 1 < g.size; ++i) {
            const double u = 0.5 * (g.sites[i] + g.sites[i + 1]);
            off = std::max(off, c.point_at(u).distance(f(u)));
        }
        if (off <= tolerance) {
            need(c.is_valid(), "A hobbed curve could not be made");
            return c;
        }
    }
    throw std::runtime_error("A hobbed curve could not be fitted to the tolerance");
}

BRep hob_face(const BRep& blank, const Point& origin, const Vector& ez, const Vector& e, const Vector& d, double a, double h, double X0, int teeth, double worm_from, double worm_to,
              double lead, double pitch, double width, double addendum, double dedendum, double pressure, double taper, double rho_lo_mesh, double rho_hi_mesh, double z_lo_mesh, double z_hi_mesh, double tolerance) {
    constexpr double PI = 3.14159265358979323846;
    const double lambda = lead / (2.0 * PI), Rp_gear = teeth * lambda, ta = std::tan(pressure), tt = std::tan(taper);
    need(std::abs(taper) < 0.45 * PI && std::abs(ta * tt) < 0.9, "The worm's taper is too steep");
    need(pitch + worm_from * tt > dedendum && pitch + worm_to * tt > dedendum, "The worm's root reaches its axis");
    const auto hw_of = [&](double delta) { return 0.5 * width - delta * ta; };
    need(hw_of(addendum) > 0.0 && hw_of(-dedendum) < 0.5 * lead, "The thread's section is no rack of trapezoids");

    // Recognise an axisymmetric 4-face ring blank (flat bottom, inner and outer cylinders, flat or conical top); else build slightly past the blank and intersect.
    double r_in = 0.0, r_out = 0.0, z_bot = z_lo_mesh, z_top_in = z_hi_mesh, z_top_out = z_hi_mesh;
    bool ring = blank.face_count() == 4;
    if (ring) {
        std::vector<double> cyl_r;
        bool has_bot = false, has_top = false;
        int top_f = -1;
        const double near = 1e-8 * (1.0 + rho_hi_mesh);
        for (int f = 0; f < 4 && ring; ++f) {
            const Surface& s = blank.m_surfaces[blank.m_faces[f].surface_index];
            const Vector q = s.origin() - origin;
            const double zs = q.dot(ez);
            const bool coaxial = std::abs(std::abs(s.z().dot(ez)) - 1.0) < 1e-11;
            if (!coaxial) {
                ring = false;
                break;
            }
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
                ring = false;
            }
        }
        if (ring && cyl_r.size() == 2 && has_bot && has_top) {
            std::sort(cyl_r.begin(), cyl_r.end());
            r_in = cyl_r[0], r_out = cyl_r[1];
            const Surface& ts = blank.m_surfaces[blank.m_faces[top_f].surface_index];
            if (ts.kind() == Surface::Kind::Plane) {
                z_top_in = z_top_out = (ts.origin() - origin).dot(ez);
            } else {
                const double zc = (ts.origin() - origin).dot(ez), sz = ts.z().dot(ez) >= 0.0 ? 1.0 : -1.0, tc = std::tan(ts.minor());
                need(std::abs(tc) > 1e-12, "Degenerate cone top face");
                z_top_in = zc + sz * (r_in - ts.radius()) / tc;
                z_top_out = zc + sz * (r_out - ts.radius()) / tc;
            }
            ring = r_in > tolerance && r_out > r_in + tolerance && z_top_in > z_bot + tolerance && z_top_out > z_bot + tolerance;
        } else {
            ring = false;
        }
    }
    if (!ring) {
        double vmin_r = 1e300;
        for (const BRepVertex& v : blank.m_vertices) {
            const Vector q = v.point - origin;
            vmin_r = std::min(vmin_r, (q - ez * q.dot(ez)).magnitude());
        }
        const double r_hole = std::min(rho_lo_mesh, vmin_r);
        need(r_hole > 2.0 * tolerance, "A face gear's blank must be a ring about its axis");
        const double margin = 0.01 * (r_hole > 0.0 ? std::min(r_hole, rho_hi_mesh - r_hole) : rho_hi_mesh);
        r_in = std::max(tolerance, r_hole - margin);
        r_out = rho_hi_mesh + margin;
        z_bot = z_lo_mesh - margin;
        z_top_in = z_top_out = z_hi_mesh + margin;
    }

    const auto z_top = [&](double rho) { return z_top_in + (z_top_out - z_top_in) * ((rho - r_in) / (r_out - r_in)); };
    need(h > z_top_in && h > z_top_out, "A worm over a face gear must lie above the blank's face");

    // Check that neither end of the worm reaches the blank.
    for (const double xw : {worm_from, worm_to}) {
        const double Rp_w = pitch + xw * tt, rt_w = Rp_w + addendum, rr_w = Rp_w - dedendum, X = X0 + xw;
        for (int i = 0; i <= 720; ++i)
            for (int k = 0; k <= 4; ++k) {
                const double r = rr_w + (rt_w - rr_w) * k / 4.0, th = 2.0 * PI * i / 720.0;
                const double z = h + r * std::sin(th), rho = std::hypot(X, a + r * std::cos(th));
                need(rho < r_in || rho > r_out || z < z_bot || z > z_top(rho), "The worm's ends reach the blank");
            }
    }

    const auto alpha_window = [&](double rho) -> std::pair<double, double> {
        const double c0 = std::clamp((X0 + worm_from) / rho, -1.0, 1.0);
        const double c1 = std::clamp((X0 + worm_to) / rho, -1.0, 1.0);
        need(c1 > c0 + 1e-9, "The worm does not span the blank's radii");
        const double hi = std::acos(c0), lo = c1 < 1.0 - 1e-14 ? std::acos(c1) : -hi;
        return {lo, hi};
    };

    // Check core clearance and single crossing across the blank.
    for (int ir = 0; ir <= 32; ++ir) {
        const double rho = r_in + (r_out - r_in) * ir / 32.0, zt = z_top(rho);
        for (int ia = 0; ia < 720; ++ia) {
            const double al = -PI + 2.0 * PI * ia / 720.0, xw = rho * std::cos(al) - X0;
            if (xw < worm_from || xw > worm_to)
                continue;
            const double y = rho * std::sin(al), Rp_w = pitch + xw * tt, rt_w = Rp_w + addendum, rr_w = Rp_w - dedendum;
            need(std::hypot(y - a, zt - h) > rr_w, "The worm's core reaches the blank");
            if (rt_w > std::abs(y - a)) {
                const auto [w0, w1] = alpha_window(rho);
                const double z_tip = h - std::sqrt(rt_w * rt_w - (y - a) * (y - a));
                if (z_tip < zt)
                    need(al >= w0 - 1e-6 && al <= w1 + 1e-6, "The worm crosses the ring blank more than once");
            }
        }
    }

    double cache_zf_r = -1.0, cache_zf_z = 0.0, cache_zf_a = 0.0;
    const auto z_floor_and_alpha = [&](double rho) -> std::pair<double, double> {
        if (rho == cache_zf_r)
            return {cache_zf_z, cache_zf_a};
        double zf = 0.0, af = 0.0;
        if (taper == 0.0) {
            need(a < rho, "The worm's crest does not reach the ring blank");
            af = std::asin(a / rho);
            zf = h - (pitch + addendum);
        } else {
            const auto [w0, w1] = alpha_window(rho);
            const auto df = [&](double u) {
                const double ca = std::cos(u), sa = std::sin(u), rt_u = pitch + addendum + (rho * ca - X0) * tt;
                return rt_u * (-rho * sa * tt) - (rho * sa - a) * (rho * ca);
            };
            double lo = w0, hi = w1;
            need(df(lo) > 0.0 && df(hi) < 0.0, "The worm's conical crest has no floor across the blank");
            for (int it = 0; it < 64; ++it) {
                const double m = 0.5 * (lo + hi);
                (df(m) > 0.0 ? lo : hi) = m;
            }
            af = 0.5 * (lo + hi);
            const double rt_u = pitch + addendum + (rho * std::cos(af) - X0) * tt, py = rho * std::sin(af) - a;
            need(rt_u > std::abs(py), "The worm does not reach the blank");
            zf = h - std::sqrt(rt_u * rt_u - py * py);
        }
        cache_zf_r = rho, cache_zf_z = zf, cache_zf_a = af;
        return {zf, af};
    };

    for (int ir = 0; ir <= 32; ++ir) {
        const double rho = r_in + (r_out - r_in) * ir / 32.0;
        const auto [zf, af] = z_floor_and_alpha(rho);
        (void)af;
        need(zf > z_bot + 1e-4 && zf < z_top(rho) - 1e-4, "The hobbed slot floor does not lie between the blank's faces");
    }

    const auto active_alpha = [&](double rho, double z) -> std::pair<double, double> {
        const auto [zf, af] = z_floor_and_alpha(rho);
        if (z <= zf + 1e-15)
            return {af, af};
        const double dz = z - h;
        if (taper == 0.0) {
            const double rt = pitch + addendum, ym = std::sqrt(std::max(0.0, rt * rt - dz * dz));
            return {std::asin(std::clamp((a - ym) / rho, -1.0, 1.0)), std::asin(std::clamp((a + ym) / rho, -1.0, 1.0))};
        }
        const auto [w0, w1] = alpha_window(rho);
        const auto fn = [&](double u) { return std::hypot(rho * std::sin(u) - a, dz) - (pitch + addendum + (rho * std::cos(u) - X0) * tt); };
        double lo = w0, hi = af;
        for (int it = 0; it < 60; ++it) {
            const double m = 0.5 * (lo + hi);
            (fn(m) > 0.0 ? lo : hi) = m;
        }
        const double a0 = 0.5 * (lo + hi);
        lo = af, hi = w1;
        for (int it = 0; it < 60; ++it) {
            const double m = 0.5 * (lo + hi);
            (fn(m) <= 0.0 ? lo : hi) = m;
        }
        return {a0, 0.5 * (lo + hi)};
    };

    const auto phi_at = [&](int sigma, double rho, double z, double al) {
        const double dz = z - h, ca = std::cos(al), sa = std::sin(al), xw = rho * ca - X0, py = rho * sa - a;
        const double r = std::hypot(py, dz), Rp_w = pitch + xw * tt;
        return al + (xw - lambda * std::atan2(dz, py) + sigma * hw_of(r - Rp_w)) / Rp_gear;
    };
    const auto dphi_at = [&](int sigma, double rho, double z, double al) {
        const double dz = z - h, ca = std::cos(al), sa = std::sin(al), dx = -rho * sa, dy = rho * ca, py = rho * sa - a;
        const double r = std::hypot(py, dz), dr = (py * dy) / r, dhw = -(dr - dx * tt) * ta, dth = (-dz * dy) / (r * r);
        return 1.0 + (dx - lambda * dth + sigma * dhw) / Rp_gear;
    };

    double cache_zr_r = -1.0, cache_zr_z = 0.0;
    const auto z_join_R = [&](double rho) {
        if (rho == cache_zr_r)
            return cache_zr_z;
        const auto [zf, af] = z_floor_and_alpha(rho);
        (void)af;
        const double zt = z_top(rho);
        double lo = zf + 1e-12 * (zt - zf), hi = zt;
        need(dphi_at(1, rho, lo, active_alpha(rho, lo).first) < 0.0 && dphi_at(1, rho, hi, active_alpha(rho, hi).first) > 0.0,
             "The thread's trailing flank does not join its tip corner across the blank");
        for (int it = 0; it < 64; ++it) {
            const double m = 0.5 * (lo + hi);
            (dphi_at(1, rho, m, active_alpha(rho, m).first) < 0.0 ? lo : hi) = m;
        }
        cache_zr_r = rho;
        return cache_zr_z = 0.5 * (lo + hi);
    };

    const auto alpha_flank_R = [&](double rho, double z) {
        const auto [a0, a1] = active_alpha(rho, z);
        if (z <= z_join_R(rho) + 1e-14)
            return a0;
        double lo = a0, hi = a1;
        if (dphi_at(1, rho, z, hi) >= 0.0) {
            const int m = 32;
            for (int i = 0; i < m; ++i) {
                const double u0 = a0 + (a1 - a0) * i / m, u1 = a0 + (a1 - a0) * (i + 1) / m;
                if (dphi_at(1, rho, z, u0) >= 0.0 && dphi_at(1, rho, z, u1) <= 0.0) {
                    lo = u0, hi = u1;
                    break;
                }
            }
        }
        for (int it = 0; it < 60; ++it) {
            const double mid = 0.5 * (lo + hi);
            (dphi_at(1, rho, z, mid) >= 0.0 ? lo : hi) = mid;
        }
        return 0.5 * (lo + hi);
    };

    const auto find_flank_L = [&](double rho, double z, double& al_out) -> bool {
        const auto [a0, a1] = active_alpha(rho, z);
        if (a1 - a0 < 1e-13)
            return false;
        const int m = 64;
        double prev_u = a0, prev_d = dphi_at(-1, rho, z, a0);
        for (int i = 1; i <= m; ++i) {
            const double u = a0 + (a1 - a0) * i / m, d_val = dphi_at(-1, rho, z, u);
            if (prev_d < 0.0 && d_val >= 0.0) {
                double lo = prev_u, hi = u;
                for (int it = 0; it < 60; ++it) {
                    const double mid = 0.5 * (lo + hi);
                    (dphi_at(-1, rho, z, mid) < 0.0 ? lo : hi) = mid;
                }
                al_out = 0.5 * (lo + hi);
                return true;
            }
            prev_u = u, prev_d = d_val;
        }
        return false;
    };

    const auto phi_R = [&](double rho, double z) {
        if (z <= z_join_R(rho))
            return phi_at(1, rho, z, active_alpha(rho, z).first);
        return phi_at(1, rho, z, alpha_flank_R(rho, z));
    };
    const auto phi_L = [&](double rho, double z) {
        const double ah = active_alpha(rho, z).second;
        double p = phi_at(-1, rho, z, ah), afr = 0.0;
        if (find_flank_L(rho, z, afr))
            p = std::min(p, phi_at(-1, rho, z, afr));
        return p;
    };

    // Detect left-flank crossing (e.g. conical worm outer-top flank taking over from tip corner).
    const auto gap_cross_L = [&](double rho, double z) {
        double afr = 0.0;
        if (!find_flank_L(rho, z, afr))
            return 1.0;
        return phi_at(-1, rho, z, afr) - phi_at(-1, rho, z, active_alpha(rho, z).second);
    };
    const bool l_in = gap_cross_L(r_in, z_top(r_in)) < -1e-10, l_out = gap_cross_L(r_out, z_top(r_out)) < -1e-10;
    need(!l_in, "Unsupported left-flank inner crossing topology");
    bool has_cross_L = l_out;
    double rho_cross_L = r_out, delta_fold_L = 0.0;
    if (has_cross_L) {
        double lo = r_in, hi = r_out;
        for (int it = 0; it < 68; ++it) {
            const double m = 0.5 * (lo + hi);
            (gap_cross_L(m, z_top(m)) > 0.0 ? lo : hi) = m;
        }
        rho_cross_L = 0.5 * (lo + hi);
        const double zt_c = z_top(rho_cross_L);
        double flo = z_floor_and_alpha(rho_cross_L).first, fhi = zt_c, tmp = 0.0;
        for (int it = 0; it < 50; ++it) {
            const double m = 0.5 * (flo + fhi);
            (find_flank_L(rho_cross_L, m, tmp) ? fhi : flo) = m;
        }
        delta_fold_L = 0.5 * (zt_c - fhi);
        need(delta_fold_L > 1e-4, "The left flank folds at its crossing");
    }

    double cache_zcl_r = -1.0, cache_zcl_z = 0.0;
    const auto z_cross_L = [&](double rho) {
        if (rho <= rho_cross_L + 1e-14)
            return z_top(rho_cross_L);
        if (rho == cache_zcl_r)
            return cache_zcl_z;
        double lo = z_floor_and_alpha(rho).first, hi = z_top(rho);
        for (int it = 0; it < 64; ++it) {
            const double m = 0.5 * (lo + hi);
            (gap_cross_L(rho, m) > 0.0 ? lo : hi) = m;
        }
        cache_zcl_r = rho;
        return cache_zcl_z = 0.5 * (lo + hi);
    };

    // Detect pointed inner teeth where adjacent spaces meet before z_top(rho).
    const double pitch_angle = 2.0 * PI / teeth;
    const auto top_span_gap = [&](double rho) {
        const double zt = z_top(rho);
        return (phi_R(rho, zt) - phi_L(rho, zt)) - pitch_angle;
    };
    need(top_span_gap(r_out) < -1e-6, "The hobbed teeth are pointed all across the blank");
    const bool pointed = top_span_gap(r_in) > 1e-6;
    if (!pointed)
        need(top_span_gap(r_in) < -1e-6, "The hobbed teeth graze a point at the inner rim");
    double rho_pt = r_in;
    if (pointed) {
        double lo = r_in, hi = r_out;
        for (int it = 0; it < 68; ++it) {
            const double m = 0.5 * (lo + hi);
            (top_span_gap(m) > 0.0 ? lo : hi) = m;
        }
        rho_pt = 0.5 * (lo + hi);
        need(!has_cross_L || rho_pt < rho_cross_L - 1e-4, "Pointed tooth crest meets left-flank crossing");
    }

    double cache_zcr_r = -1.0, cache_zcr_z = 0.0;
    const auto z_crest = [&](double rho) {
        if (rho >= rho_pt - 1e-14)
            return z_top(rho_pt);
        if (rho == cache_zcr_r)
            return cache_zcr_z;
        double lo = z_join_R(rho), hi = z_top(rho);
        need((phi_R(rho, lo) - phi_L(rho, lo)) < pitch_angle - 1e-6, "The pointed tooth crest cuts into the root fillet");
        for (int it = 0; it < 64; ++it) {
            const double m = 0.5 * (lo + hi);
            ((phi_R(rho, m) - phi_L(rho, m)) < pitch_angle ? lo : hi) = m;
        }
        cache_zcr_r = rho;
        return cache_zcr_z = 0.5 * (lo + hi);
    };
    if (pointed)
        (void)z_crest(r_in);

    const auto cyl_pt = [&](double rho, double phi, double z) {
        return origin + (e * std::cos(phi) + d * std::sin(phi)) * rho + ez * z;
    };
    const auto r_at = [&](double u) { return r_in + (r_out - r_in) * u; };

    // Parametric surface evaluators over [0, 1]^2 for space 0.
    const auto eval_floor = [&](double u, double v) {
        const double rho = r_at(u);
        const auto [zf, af] = z_floor_and_alpha(rho);
        const double p0 = phi_at(-1, rho, zf, af), p1 = phi_at(1, rho, zf, af);
        return cyl_pt(rho, p0 + (p1 - p0) * v, zf);
    };
    const auto eval_lo = [&](double u, double v) {
        const double rho = r_at(u), zj = z_join_R(rho);
        const auto [zf, af] = z_floor_and_alpha(rho);
        (void)zf;
        const double a_end = active_alpha(rho, zj).first, al = af + (a_end - af) * v;
        const double rt_u = pitch + addendum + (rho * std::cos(al) - X0) * tt, py = rho * std::sin(al) - a;
        const double z = h - std::sqrt(std::max(0.0, rt_u * rt_u - py * py));
        return cyl_pt(rho, phi_at(1, rho, z, al), z);
    };
    const auto eval_rfl = [&](double u, double v) {
        const double rho = r_at(u), zj = z_join_R(rho), z = zj + (z_top(rho) - zj) * v;
        return cyl_pt(rho, phi_at(1, rho, z, alpha_flank_R(rho, z)), z);
    };
    const auto eval_lhi = [&](double u, double v) {
        const double rho = r_at(u);
        const auto [zf, af] = z_floor_and_alpha(rho);
        (void)zf;
        const double a_end = active_alpha(rho, z_top(rho)).second, al = af + (a_end - af) * v;
        const double rt_u = pitch + addendum + (rho * std::cos(al) - X0) * tt, py = rho * std::sin(al) - a;
        const double z = h - std::sqrt(std::max(0.0, rt_u * rt_u - py * py));
        return cyl_pt(rho, phi_at(-1, rho, z, al), z);
    };
    const auto eval_lfl = [&](double u, double v) {
        const double rho = rho_cross_L + (r_out - rho_cross_L) * u, zt = z_top(rho), dz_c = zt - z_cross_L(rho);
        const double H = dz_c + delta_fold_L * (1.0 - u), z = zt - H * (1.0 - v);
        double afr = 0.0;
        need(find_flank_L(rho, z, afr), "The left flank envelope leaves its domain");
        return cyl_pt(rho, phi_at(-1, rho, z, afr), z);
    };

    // Certify every active face against the true finite worm thread over the whole motion t in [0, 2 pi teeth].
    const auto depth = [&](const Point& p, double t) {
        const Vector q = p - origin;
        const double phi = t / teeth, cs = std::cos(phi), sn = std::sin(phi), qe = q.dot(e), qd = q.dot(d), Z = q.dot(ez);
        const double Xr = qe * cs - qd * sn, Y = qe * sn + qd * cs, xw = Xr - X0, dz = Z - h, r = std::hypot(Y - a, dz);
        const double Rp_w = pitch + xw * tt;
        double xi = xw + lambda * t - lambda * std::atan2(dz, Y - a);
        xi -= lead * std::floor(xi / lead + 0.5);
        return std::min({r - (Rp_w - dedendum), (Rp_w + addendum) - r, hw_of(r - Rp_w) - std::abs(xi), xw - worm_from, worm_to - xw});
    };
    const auto deepest = [&](const Point& p) {
        const int n = 6000;
        const double span = 2.0 * PI * teeth;
        std::vector<double> g(n + 1);
        double best = -1e300;
        for (int k = 0; k <= n; ++k)
            best = std::max(best, g[k] = depth(p, span * k / n));
        const double ratio = 0.6180339887498949;
        for (int k = 1; k < n; ++k) {
            if (g[k] < g[k - 1] || g[k] < g[k + 1] || g[k] < -0.1 * addendum)
                continue;
            double lo = span * (k - 1) / n, hi = span * (k + 1) / n, x1 = hi - ratio * (hi - lo), x2 = lo + ratio * (hi - lo), f1 = depth(p, x1), f2 = depth(p, x2);
            for (int i = 0; i < 80 && hi - lo > 1e-13; ++i)
                if (f1 > f2)
                    hi = x2, x2 = x1, f2 = f1, x1 = hi - ratio * (hi - lo), f1 = depth(p, x1);
                else
                    lo = x1, x1 = x2, f1 = f2, x2 = lo + ratio * (hi - lo), f2 = depth(p, x2);
            best = std::max({best, f1, f2});
        }
        return best;
    };
    const auto out_dir = [&](int sigma, const Point& p) {
        if (sigma == 0)
            return ez;
        const Vector q = p - origin;
        const Vector er = (q - ez * q.dot(ez)).normalized();
        return ez.cross(er) * double(-sigma);
    };
    const double eps = 1e-6 * r_out;
    const auto certify_patch = [&](const std::function<Point(double, double)>& f, int sigma, const std::function<bool(double, double)>& active) {
        for (int i = 0; i <= 3; ++i)
            for (int j = 0; j <= 3; ++j) {
                const double u = (0.5 + i) / 4.5, v = (0.5 + j) / 4.5, du = 1e-5, dv = 1e-5;
                if (!active(u, v))
                    continue;
                const Point p = f(u, v);
                const Vector q = p - origin;
                const double z = q.dot(ez), rho = (q - ez * z).magnitude();
                if (rho < rho_lo_mesh || rho > rho_hi_mesh || z < z_lo_mesh || z > z_hi_mesh)
                    continue;
                Vector n = (f(u + du, v) - f(u - du, v)).cross(f(u, v + dv) - f(u, v - dv)).normalized();
                if (n.dot(out_dir(sigma, p)) < 0.0)
                    n = n * -1.0;
                need(deepest(p - n * eps) < 0.0 && deepest(p + n * eps) > 0.0, "The hobbed tooth space is not what the thread sweeps");
            }
    };
    certify_patch(eval_floor, 0, [](double, double) { return true; });
    certify_patch(eval_lo, 1, [](double, double) { return true; });
    certify_patch(eval_rfl, 1, [&](double u, double v) {
        const double rho = r_at(u), zj = z_join_R(rho), z = zj + (z_top(rho) - zj) * v;
        return !pointed || rho >= rho_pt || z < z_crest(rho) - 1e-4;
    });
    certify_patch(eval_lhi, -1, [&](double u, double v) {
        const Point p = eval_lhi(u, v);
        const double rho = r_at(u), z = (p - origin).dot(ez);
        if (pointed && rho < rho_pt && z > z_crest(rho) - 1e-4)
            return false;
        if (has_cross_L && rho > rho_cross_L && z > z_cross_L(rho) - 1e-4)
            return false;
        return true;
    });
    if (has_cross_L)
        certify_patch(eval_lfl, -1, [&](double u, double v) {
            const double rho = rho_cross_L + (r_out - rho_cross_L) * u, zt = z_top(rho), dz_c = zt - z_cross_L(rho);
            const double H = dz_c + delta_fold_L * (1.0 - u), z = zt - H * (1.0 - v);
            return z > z_cross_L(rho) + 1e-4;
        });
    for (int k = 0; k < 4; ++k) {
        const double r0 = pointed ? rho_pt : r_in, rho = r0 + (r_out - r0) * (k + 0.5) / 4.0, zt = z_top(rho);
        const double phi_mid = 0.5 * (phi_R(rho, zt) + phi_L(rho, zt) + pitch_angle);
        if (rho <= rho_hi_mesh && zt - eps <= z_hi_mesh)
            need(deepest(cyl_pt(rho, phi_mid, zt - eps)) < 0.0, "The thread reaches the hobbed teeth's tops");
    }

    // Fit surfaces and shared non-iso curves once for space 0.
    const double fit = 0.04 * tolerance;
    const bool flat_floor = taper == 0.0;
    NurbsSurface s_floor = flat_floor ? NurbsSurface() : through(eval_floor, fit);
    const NurbsSurface s_lo = through(eval_lo, fit);
    const NurbsSurface s_rfl = through(eval_rfl, fit);
    const NurbsSurface s_lhi = through(eval_lhi, fit);
    const NurbsSurface s_lfl = has_cross_L ? through(eval_lfl, fit) : NurbsSurface();

    const double u_pt = pointed ? (rho_pt - r_in) / (r_out - r_in) : 0.0;
    const auto v_rfl_at = [&](double rho, double z) {
        const double zj = z_join_R(rho);
        return (z - zj) / (z_top(rho) - zj);
    };
    const auto v_lhi_at = [&](double rho, double z) {
        const double af = z_floor_and_alpha(rho).second, a_end = active_alpha(rho, z_top(rho)).second;
        return (active_alpha(rho, z).second - af) / (a_end - af);
    };
    const double v_cr0_r = pointed ? v_rfl_at(r_in, z_crest(r_in)) : 1.0;
    const double v_cr0_l = pointed ? v_lhi_at(r_in, z_crest(r_in)) : 1.0;

    const double uv_fit = std::max(1e-9, 0.02 * tolerance / std::max(1.0, std::max(r_out - r_in, z_hi_mesh - z_lo_mesh)));
    NurbsCurve c_crest, c_rfl_rim0, c_lhi_rim0, c_top_r, c_top_l0, c_top_l1, c_lhi_rim1, c_cross_l;
    Curve2d pc_crest_r, pc_crest_l, pc_cross_hi, pc_cross_fl;
    if (pointed) {
        c_crest = curve_through([&](double t) {
            const double rho = r_in + (rho_pt - r_in) * t, zc = z_crest(rho);
            return cyl_pt(rho, phi_R(rho, zc), zc);
        }, 0.5 * fit);
        pc_crest_r = Curve2d(curve_through([&](double t) {
            const double rho = r_in + (rho_pt - r_in) * t;
            return Point((rho - r_in) / (r_out - r_in), v_rfl_at(rho, z_crest(rho)), 0.0);
        }, uv_fit));
        pc_crest_l = Curve2d(curve_through([&](double t) {
            const double rho = r_in + (rho_pt - r_in) * t;
            return Point((rho - r_in) / (r_out - r_in), v_lhi_at(rho, z_crest(rho)), 0.0);
        }, uv_fit));
        c_rfl_rim0 = curve_through([&](double t) { return eval_rfl(0.0, v_cr0_r * t); }, 0.5 * fit);
        c_lhi_rim0 = curve_through([&](double t) { return eval_lhi(0.0, v_cr0_l * t); }, 0.5 * fit);
        c_top_r = curve_through([&](double t) { return eval_rfl(u_pt + (1.0 - u_pt) * t, 1.0); }, 0.5 * fit);
    }
    const double u_cl = has_cross_L ? (rho_cross_L - r_in) / (r_out - r_in) : 1.0;
    const double v_cl1 = has_cross_L ? v_lhi_at(r_out, z_cross_L(r_out)) : 1.0;
    if (pointed || has_cross_L) {
        const double u0 = pointed ? u_pt : 0.0, u1 = has_cross_L ? u_cl : 1.0;
        c_top_l0 = curve_through([&](double t) { return eval_lhi(u0 + (u1 - u0) * t, 1.0); }, 0.5 * fit);
    }
    if (has_cross_L) {
        c_lhi_rim1 = curve_through([&](double t) { return eval_lhi(1.0, v_cl1 * t); }, 0.5 * fit);
        c_top_l1 = s_lfl.iso_curve(0, 1.0);
        c_cross_l = curve_through([&](double t) {
            const double rho = rho_cross_L + (r_out - rho_cross_L) * t, zc = z_cross_L(rho);
            return cyl_pt(rho, phi_at(-1, rho, zc, active_alpha(rho, zc).second), zc);
        }, 0.5 * fit);
        pc_cross_hi = Curve2d(curve_through([&](double t) {
            const double rho = rho_cross_L + (r_out - rho_cross_L) * t;
            return Point((rho - r_in) / (r_out - r_in), v_lhi_at(rho, z_cross_L(rho)), 0.0);
        }, uv_fit));
        pc_cross_fl = Curve2d(curve_through([&](double t) {
            const double rho = rho_cross_L + (r_out - rho_cross_L) * t, dz_c = z_top(rho) - z_cross_L(rho);
            const double H = dz_c + delta_fold_L * (1.0 - t);
            return Point(t, 1.0 - dz_c / H, 0.0);
        }, uv_fit));
    }
    const NurbsCurve c_fl0 = s_lhi.iso_curve(0, 0.0), c_fl1 = s_lo.iso_curve(0, 0.0), c_jr = s_lo.iso_curve(0, 1.0);

    const BRepOrientation F = BRepOrientation::Forward, R = BRepOrientation::Reversed;
    Shell shell;
    shell.tolerance = tolerance;
    const auto arc_edge = [&](int v0, int v1, double r) {
        const Vector p = shell.at(v0) - origin, q = shell.at(v1) - origin;
        const double z = 0.5 * (p.dot(ez) + q.dot(ez));
        const Point mid = origin + ((p - ez * p.dot(ez)) + (q - ez * q.dot(ez))).normalized() * r + ez * z;
        return shell.b.add_edge(shell.b.add_curve_3d(arc(shell.at(v0), mid, shell.at(v1))), v0, v1, tolerance);
    };

    struct FaceSpace {
        Xform turn;
        NurbsSurface fl_srf, lo_srf, rfl_srf, lhi_srf, lfl_srf;
        int v_fl[2][2]{}, v_jr[2]{}, v_top[2][2]{}, v_crest_in = -1, v_crest_top = -1, v_cl_top = -1, v_cl_out = -1;
        int e_fl[2]{}, e_fl_arc[2]{}, e_jr = -1, e_lo_rim[2]{}, e_rfl_rim[2]{}, e_lhi_rim[2]{}, e_lfl_rim1 = -1;
        int e_crest = -1, e_cross_l = -1, e_top_r = -1, e_top_l0 = -1, e_top_l1 = -1, e_top_arc[2]{-1, -1};
    };
    std::vector<FaceSpace> spaces(teeth);
    const Vector o = origin - Point(0, 0, 0);
    for (int j = 0; j < teeth; ++j) {
        FaceSpace& s = spaces[j];
        s.turn = Xform::translation(o[0], o[1], o[2]) * Xform::rotation(ez, pitch_angle * j) * Xform::translation(-o[0], -o[1], -o[2]);
        if (!flat_floor)
            s.fl_srf = s_floor.transformed(s.turn);
        s.lo_srf = s_lo.transformed(s.turn);
        s.rfl_srf = s_rfl.transformed(s.turn);
        s.lhi_srf = s_lhi.transformed(s.turn);
        if (has_cross_L)
            s.lfl_srf = s_lfl.transformed(s.turn);

        for (int c = 0; c < 2; ++c) {
            s.v_fl[0][c] = shell.vertex(s.turn.transform_point(eval_lhi(c, 0.0)));
            s.v_fl[1][c] = shell.vertex(s.turn.transform_point(eval_lo(c, 0.0)));
            s.v_jr[c] = shell.vertex(s.turn.transform_point(eval_lo(c, 1.0)));
        }
        s.v_top[0][1] = shell.vertex(s.turn.transform_point(has_cross_L ? eval_lfl(1.0, 1.0) : eval_lhi(1.0, 1.0)));
        s.v_top[1][1] = shell.vertex(s.turn.transform_point(eval_rfl(1.0, 1.0)));
        if (!pointed) {
            s.v_top[0][0] = shell.vertex(s.turn.transform_point(eval_lhi(0.0, 1.0)));
            s.v_top[1][0] = shell.vertex(s.turn.transform_point(eval_rfl(0.0, 1.0)));
        } else {
            s.v_crest_in = shell.vertex(s.turn.transform_point(c_crest.point_at(0.0)));
            s.v_crest_top = shell.vertex(s.turn.transform_point(c_crest.point_at(1.0)));
        }
        if (has_cross_L) {
            s.v_cl_top = shell.vertex(s.turn.transform_point(c_cross_l.point_at(0.0)));
            s.v_cl_out = shell.vertex(s.turn.transform_point(c_cross_l.point_at(1.0)));
        }
    }

    for (int j = 0; j < teeth; ++j) {
        FaceSpace& s = spaces[j];
        const FaceSpace& prev = spaces[(j + teeth - 1) % teeth];
        const FaceSpace& nxt = spaces[(j + 1) % teeth];
        s.e_fl[0] = shell.edge(c_fl0.transformed(s.turn), s.v_fl[0][0], s.v_fl[0][1]);
        s.e_fl[1] = shell.edge(c_fl1.transformed(s.turn), s.v_fl[1][0], s.v_fl[1][1]);
        s.e_fl_arc[0] = arc_edge(s.v_fl[0][0], s.v_fl[1][0], r_in);
        s.e_fl_arc[1] = arc_edge(s.v_fl[0][1], s.v_fl[1][1], r_out);
        s.e_jr = shell.edge(c_jr.transformed(s.turn), s.v_jr[0], s.v_jr[1]);
        s.e_lo_rim[0] = shell.edge(s.lo_srf.iso_curve(1, 0.0), s.v_fl[1][0], s.v_jr[0]);
        s.e_lo_rim[1] = shell.edge(s.lo_srf.iso_curve(1, 1.0), s.v_fl[1][1], s.v_jr[1]);
        s.e_rfl_rim[1] = shell.edge(s.rfl_srf.iso_curve(1, 1.0), s.v_jr[1], s.v_top[1][1]);

        if (!pointed) {
            s.e_rfl_rim[0] = shell.edge(s.rfl_srf.iso_curve(1, 0.0), s.v_jr[0], s.v_top[1][0]);
            s.e_top_r = shell.edge(s.rfl_srf.iso_curve(0, 1.0), s.v_top[1][0], s.v_top[1][1]);
            s.e_lhi_rim[0] = shell.edge(s.lhi_srf.iso_curve(1, 0.0), s.v_fl[0][0], s.v_top[0][0]);
            s.e_top_arc[0] = arc_edge(s.v_top[1][0], nxt.v_top[0][0], r_in);
        } else {
            s.e_crest = shell.edge(c_crest.transformed(s.turn), s.v_crest_in, s.v_crest_top);
            s.e_rfl_rim[0] = shell.edge(c_rfl_rim0.transformed(s.turn), s.v_jr[0], s.v_crest_in);
            s.e_top_r = shell.edge(c_top_r.transformed(s.turn), s.v_crest_top, s.v_top[1][1]);
            s.e_lhi_rim[0] = shell.edge(c_lhi_rim0.transformed(s.turn), s.v_fl[0][0], prev.v_crest_in);
        }
        s.e_top_arc[1] = arc_edge(s.v_top[1][1], nxt.v_top[0][1], r_out);

        const int v_l0 = pointed ? prev.v_crest_top : s.v_top[0][0];
        if (!has_cross_L) {
            s.e_lhi_rim[1] = shell.edge(s.lhi_srf.iso_curve(1, 1.0), s.v_fl[0][1], s.v_top[0][1]);
            s.e_top_l0 = shell.edge(pointed ? c_top_l0.transformed(s.turn) : s.lhi_srf.iso_curve(0, 1.0), v_l0, s.v_top[0][1]);
        } else {
            s.e_lhi_rim[1] = shell.edge(c_lhi_rim1.transformed(s.turn), s.v_fl[0][1], s.v_cl_out);
            s.e_top_l0 = shell.edge(c_top_l0.transformed(s.turn), v_l0, s.v_cl_top);
            s.e_cross_l = shell.edge(c_cross_l.transformed(s.turn), s.v_cl_top, s.v_cl_out);
            s.e_lfl_rim1 = shell.edge(s.lfl_srf.iso_curve(1, 1.0), s.v_cl_out, s.v_top[0][1]);
            s.e_top_l1 = shell.edge(c_top_l1.transformed(s.turn), s.v_cl_top, s.v_top[0][1]);
        }
    }

    const Point c00(0, 0, 0), c10(1, 0, 0), c11(1, 1, 0), c01(0, 1, 0);
    const bool cone_top = std::abs(z_top_out - z_top_in) > 1e-12;
    for (int j = 0; j < teeth; ++j) {
        const FaceSpace& s = spaces[j];
        const FaceSpace& prev = spaces[(j + teeth - 1) % teeth];
        const FaceSpace& nxt = spaces[(j + 1) % teeth];

        // 1. Slot floor.
        if (flat_floor) {
            shell.flat({s.v_fl[0][0], s.v_fl[0][1], s.v_fl[1][1], s.v_fl[1][0]}, ez,
                       {{0, {s.e_fl[0], F, Point(), Point()}}, {1, {s.e_fl_arc[1], F, Point(), Point()}}, {2, {s.e_fl[1], R, Point(), Point()}}, {3, {s.e_fl_arc[0], R, Point(), Point()}}});
        } else {
            shell.face(Surface(s.fl_srf),
                       {{s.e_fl[0], F, c00, c10, true}, {s.e_fl_arc[1], F, c10, c11, false}, {s.e_fl[1], R, c11, c01, true}, {s.e_fl_arc[0], R, c01, c00, false}},
                       ez);
        }

        // 2. Right tip-corner fillet.
        shell.face(Surface(s.lo_srf),
                   {{s.e_fl[1], F, c00, c10, true}, {s.e_lo_rim[1], F, c10, c11, true}, {s.e_jr, R, c11, c01, true}, {s.e_lo_rim[0], R, c01, c00, true}},
                   out_dir(1, s.lo_srf.point_at(0.5, 0.5)));

        // 3. Right flank envelope.
        if (!pointed) {
            shell.face(Surface(s.rfl_srf),
                       {{s.e_jr, F, c00, c10, true}, {s.e_rfl_rim[1], F, c10, c11, true}, {s.e_top_r, R, c11, c01, true}, {s.e_rfl_rim[0], R, c01, c00, true}},
                       out_dir(1, s.rfl_srf.point_at(0.5, 0.5)));
        } else {
            const Point p_pt(u_pt, 1.0, 0.0), p_cr0(0.0, v_cr0_r, 0.0);
            shell.face(Surface(s.rfl_srf),
                       {{s.e_jr, F, c00, c10, true}, {s.e_rfl_rim[1], F, c10, c11, true}, {s.e_top_r, R, c11, p_pt, true},
                        {s.e_crest, R, p_pt, p_cr0, false, &pc_crest_r}, {s.e_rfl_rim[0], R, p_cr0, c00, true}},
                       out_dir(1, s.rfl_srf.point_at(0.6, 0.5)));
        }

        // 4. Left tip-corner wall.
        {
            std::vector<brep_make::Use> loop;
            loop.push_back({s.e_fl[0], F, c00, c10, true});
            if (!has_cross_L) {
                loop.push_back({s.e_lhi_rim[1], F, c10, c11, true});
            } else {
                const Point p_cl1(1.0, v_cl1, 0.0), p_clu(u_cl, 1.0, 0.0);
                loop.push_back({s.e_lhi_rim[1], F, c10, p_cl1, true});
                loop.push_back({s.e_cross_l, R, p_cl1, p_clu, false, &pc_cross_hi});
            }
            const Point p_top_hi(has_cross_L ? u_cl : 1.0, 1.0, 0.0), p_top_lo(pointed ? u_pt : 0.0, 1.0, 0.0);
            loop.push_back({s.e_top_l0, R, p_top_hi, p_top_lo, true});
            if (pointed) {
                const Point p_cr0(0.0, v_cr0_l, 0.0);
                loop.push_back({prev.e_crest, R, p_top_lo, p_cr0, false, &pc_crest_l});
                loop.push_back({s.e_lhi_rim[0], R, p_cr0, c00, true});
            } else {
                loop.push_back({s.e_lhi_rim[0], R, c01, c00, true});
            }
            shell.face(Surface(s.lhi_srf), loop, out_dir(-1, s.lhi_srf.point_at(0.5, 0.4)));
        }

        // 5. Left flank envelope triangle (where active).
        if (has_cross_L) {
            const double dz_mid = z_top(0.5 * (rho_cross_L + r_out)) - z_cross_L(0.5 * (rho_cross_L + r_out));
            const Point p_mid(0.5, 1.0 - dz_mid / (dz_mid + 0.5 * delta_fold_L), 0.0);
            shell.face(Surface(s.lfl_srf),
                       {{s.e_cross_l, F, c01, c10, false, &pc_cross_fl}, {s.e_lfl_rim1, F, c10, c11, true}, {s.e_top_l1, R, c11, c01, true}},
                       out_dir(-1, s.lfl_srf.point_at(2.0 / 3.0, 2.0 / 3.0)), {c01, p_mid, c10, c11});
        }

        // 6. Tooth top (between space j's right wall and space nxt's left wall).
        if (!cone_top) {
            std::vector<int> corners;
            std::map<int, brep_make::Use> curved;
            const auto add = [&](int v, int eid, BRepOrientation way) {
                curved[int(corners.size())] = {eid, way, Point(), Point()};
                corners.push_back(v);
            };
            add(pointed ? s.v_crest_top : s.v_top[1][0], s.e_top_r, F);
            add(s.v_top[1][1], s.e_top_arc[1], F);
            if (has_cross_L) {
                add(nxt.v_top[0][1], nxt.e_top_l1, R);
                add(nxt.v_cl_top, nxt.e_top_l0, R);
            } else {
                add(nxt.v_top[0][1], nxt.e_top_l0, R);
            }
            if (!pointed)
                add(nxt.v_top[0][0], s.e_top_arc[0], R);
            shell.flat(corners, ez, curved);
        } else {
            const Vector q_r = shell.at(s.v_top[1][1]) - origin, q_l = shell.at(nxt.v_top[0][1]) - origin;
            const Vector between = ((q_r - ez * q_r.dot(ez)).normalized() + (q_l - ez * q_l.dot(ez)).normalized()).normalized();
            const Vector z_cone = ez * (z_top_out >= z_top_in ? 1.0 : -1.0);
            const Surface cone = Surface::cone(origin + ez * z_top_in, z_cone, between * -1.0, r_in, std::atan2(r_out - r_in, std::abs(z_top_out - z_top_in)));
            const auto on_pt = [&](const Point& p) {
                const std::pair<double, double> uv = cone.closest_parameters(p);
                return Point(uv.first, uv.second, 0.0);
            };
            std::vector<brep_make::Use> uses;
            std::vector<Point> around;
            const auto add = [&](int va, int vb, int eid, BRepOrientation way) {
                const Point pa = on_pt(shell.at(va)), pb = on_pt(shell.at(vb));
                uses.push_back({eid, way, pa, pb, false});
                around.push_back(pa);
                around.push_back(on_pt(shell.b.edge_curve(eid).nurbs().point_at_middle()));
            };
            const int v_in_r = pointed ? s.v_crest_top : s.v_top[1][0];
            add(v_in_r, s.v_top[1][1], s.e_top_r, F);
            add(s.v_top[1][1], nxt.v_top[0][1], s.e_top_arc[1], F);
            if (has_cross_L) {
                add(nxt.v_top[0][1], nxt.v_cl_top, nxt.e_top_l1, R);
                add(nxt.v_cl_top, pointed ? s.v_crest_top : nxt.v_top[0][0], nxt.e_top_l0, R);
            } else {
                add(nxt.v_top[0][1], pointed ? s.v_crest_top : nxt.v_top[0][0], nxt.e_top_l0, R);
            }
            if (!pointed)
                add(nxt.v_top[0][0], s.v_top[1][0], s.e_top_arc[0], R);
            const Vector out_cone = ez + between * ((z_top_in - z_top_out) / (r_out - r_in));
            shell.face(cone, uses, out_cone, around);
        }
    }

    // 7. Inner and outer cylinders, and bottom annular plane.
    int e_bot_circle[2]{-1, -1};
    const auto wrap = [&](double x) { return x - 2.0 * PI * std::floor(x / (2.0 * PI) + 0.5); };
    for (int c = 0; c < 2; ++c) {
        const double rho_c = c == 0 ? r_in : r_out;
        const int v0 = spaces[0].v_fl[1][c];
        const Vector q0 = shell.at(v0) - origin;
        const double zf_c = q0.dot(ez);
        const Vector x_c = (q0 - ez * zf_c).normalized(), y_c = ez.cross(x_c);
        const Surface cyl = Surface::cylinder(origin, ez, x_c, rho_c);
        const int v_bot = shell.vertex(origin + x_c * rho_c + ez * z_bot);
        const int e_bot = shell.b.add_edge(shell.b.add_curve_3d(Curve::circle(origin + ez * z_bot, x_c, y_c, rho_c)), v_bot, v_bot, tolerance);
        e_bot_circle[c] = e_bot;
        const int e_seam = shell.b.add_edge(shell.b.add_curve_3d(Curve::line(shell.at(v_bot), shell.at(v0))), v_bot, v0, tolerance);

        struct Step {
            int eid;
            BRepOrientation ori;
            int va, vb;
            Point uva, uvb;
        };
        std::vector<Step> chain;
        const auto push = [&](int eid, BRepOrientation ori, int va, int vb) { chain.push_back({eid, ori, va, vb, Point(), Point()}); };
        for (int j = 0; j < teeth; ++j) {
            const FaceSpace& s = spaces[j];
            const FaceSpace& nxt = spaces[(j + 1) % teeth];
            push(s.e_lo_rim[c], F, s.v_fl[1][c], s.v_jr[c]);
            push(s.e_rfl_rim[c], F, s.v_jr[c], c == 0 && pointed ? s.v_crest_in : s.v_top[1][c]);
            if (!(c == 0 && pointed))
                push(s.e_top_arc[c], F, s.v_top[1][c], nxt.v_top[0][c]);
            if (c == 1 && has_cross_L) {
                push(nxt.e_lfl_rim1, R, nxt.v_top[0][1], nxt.v_cl_out);
                push(nxt.e_lhi_rim[1], R, nxt.v_cl_out, nxt.v_fl[0][1]);
            } else {
                push(nxt.e_lhi_rim[c], R, c == 0 && pointed ? s.v_crest_in : nxt.v_top[0][c], nxt.v_fl[0][c]);
            }
            push(nxt.e_fl_arc[c], F, nxt.v_fl[0][c], nxt.v_fl[1][c]);
        }
        double u_cur = 0.0;
        for (size_t i = 0; i < chain.size(); ++i) {
            Step& st = chain[i];
            const Vector qa = shell.at(st.va) - origin, qb = shell.at(st.vb) - origin;
            const double za = qa.dot(ez), zb = qb.dot(ez);
            const double du = wrap(std::atan2(qb.dot(y_c), qb.dot(x_c)) - std::atan2(qa.dot(y_c), qa.dot(x_c)));
            st.uva = Point(u_cur, za, 0.0);
            u_cur = i + 1 == chain.size() ? 2.0 * PI : u_cur + du;
            st.uvb = Point(u_cur, zb, 0.0);
        }

        std::vector<brep_make::Use> uses;
        if (c == 1) {
            uses.push_back({e_bot, F, Point(0.0, z_bot, 0.0), Point(2.0 * PI, z_bot, 0.0), true});
            uses.push_back({e_seam, F, Point(2.0 * PI, z_bot, 0.0), Point(2.0 * PI, zf_c, 0.0), true});
            for (int i = int(chain.size()) - 1; i >= 0; --i)
                uses.push_back({chain[i].eid, brep_reverse(chain[i].ori), chain[i].uvb, chain[i].uva, false});
            uses.push_back({e_seam, R, Point(0.0, zf_c, 0.0), Point(0.0, z_bot, 0.0), true});
        } else {
            uses.push_back({e_seam, F, Point(0.0, z_bot, 0.0), Point(0.0, zf_c, 0.0), true});
            for (const Step& st : chain)
                uses.push_back({st.eid, st.ori, st.uva, st.uvb, false});
            uses.push_back({e_seam, R, Point(2.0 * PI, zf_c, 0.0), Point(2.0 * PI, z_bot, 0.0), true});
            uses.push_back({e_bot, R, Point(2.0 * PI, z_bot, 0.0), Point(0.0, z_bot, 0.0), true});
        }
        shell.faces.push_back(brep_make::face(shell.b, shell.b.add_surface(cyl), {uses}, tolerance));
    }

    const Surface bot_plane = Surface::plane(origin + ez * z_bot, ez * -1.0, e);
    shell.faces.push_back(brep_make::face(shell.b, shell.b.add_surface(bot_plane), {{{e_bot_circle[1], R, Point(), Point()}}, {{e_bot_circle[0], F, Point(), Point()}}}, tolerance));

    brep_make::solid(shell.b, shell.faces, "The hobbed face gear");
    if (ring)
        return shell.b;
    bop::Report report;
    const BRep result = bop::apply(blank, shell.b, bop::Operation::Intersection, 0.0, &report);
    need(report.failure.empty() && result.is_solid(), "The hobbed face gear could not be cut to the blank");
    return result;
}

}

BRep hob(const BRep& blank, const Point& origin, const Vector& axis, int teeth, const Point& worm_origin, const Vector& worm_axis, double worm_from, double worm_to, double lead, double pitch, double width,
         double addendum, double dedendum, double pressure, double taper, double tolerance) {
    constexpr double PI = 3.14159265358979323846;
    need(blank.is_solid(), "A hob cuts a solid blank");
    need(teeth > 0 && lead > 0.0 && width > 0.0 && width < lead && addendum > 0.0 && dedendum > 0.0 && worm_to > worm_from, "A worm needs a lead, a tooth narrower than it and a positive depth");
    const Vector ez = axis.normalized(), e = worm_axis.normalized();
    need(std::abs(e.dot(ez)) < 1e-12, "The worm's axis must be square to the blank's");
    const Vector c = worm_origin - origin;
    const double h = c.dot(ez), X0 = c.dot(e);
    const Vector cp = c - ez * h - e * X0;
    const double a = cp.magnitude();
    need(a > tolerance, "The worm's axis must be offset from the blank's");
    const Vector d = cp * (1.0 / a);
    need(e.cross(d).dot(ez) > 0.5, "The worm turns against its mesh with the blank");

    double rho_lo = 1e300, rho_hi = 0.0, z_lo = 1e300, z_hi = -1e300;
    for (const Point& p : blank.mesh().to_vertices_and_faces().first) {
        const Vector q = p - origin;
        const double z = q.dot(ez), rho = (q - ez * z).magnitude();
        rho_lo = std::min(rho_lo, rho), rho_hi = std::max(rho_hi, rho), z_lo = std::min(z_lo, z), z_hi = std::max(z_hi, z);
    }
    if (taper != 0.0 || !(dedendum < pitch && a > pitch + addendum && std::abs(z_lo - h) < pitch - dedendum && std::abs(z_hi - h) < pitch - dedendum))
        return hob_face(blank, origin, ez, e, d, a, h, X0, teeth, worm_from, worm_to, lead, pitch, width, addendum, dedendum, pressure, taper, rho_lo, rho_hi, z_lo, z_hi, tolerance);

    const double lambda = lead / (2.0 * PI), Rp = teeth * lambda, ta = std::tan(pressure), rt = pitch + addendum, rr = pitch - dedendum;
    const auto hw = [&](double r) { return 0.5 * width - (r - pitch) * ta; };
    need(hw(rt) > 0.0 && hw(rr) < 0.5 * lead, "The thread's section is no rack of trapezoids");
    // A disc about the axis is cut directly, the gear built to its rim and its ends; any other blank is cut by a gear built a little past it.
    bool disc = true;
    for (int f = 0; f < blank.face_count(); ++f) {
        const Surface& s = blank.m_surfaces[blank.m_faces[f].surface_index];
        const Vector q = s.origin() - origin;
        const double z = q.dot(ez), near = 1e-9 * rho_hi;
        disc = disc && std::abs(std::abs(s.z().dot(ez)) - 1.0) < 1e-12 &&
            (s.kind() == Surface::Kind::Plane ? std::min(std::abs(z - z_lo), std::abs(z - z_hi)) < near
                                              : s.kind() == Surface::Kind::Cylinder && (q - ez * z).magnitude() < near && std::abs(s.radius() - rho_hi) < near);
    }
    const double margin = disc ? 0.0 : 0.01 * rho_hi, rho_out = rho_hi + margin, Z0 = z_lo - margin, Z1 = z_hi + margin;
    need(std::abs(Z0 - h) < rr && std::abs(Z1 - h) < rr, "The thread's section by a plane square to the blank's axis must have a root side: the worm must cross the blank's rim");
    for (const double x : {std::max(0.0, -(worm_from + X0)), std::max(0.0, worm_to + X0)})
        for (int i = 0; i <= 720; ++i)
            for (int k = 0; k <= 4; ++k) {
                const double r = rr + (rt - rr) * k / 4, th = 2.0 * PI * i / 720, z = h + r * std::sin(th);
                need(z < Z0 || z > Z1 || std::hypot(x, a + r * std::cos(th)) > rho_out, "The worm's ends reach the blank");
            }

    // The rack: in the plane at height Z the thread's section at time 0, X along the worm's axis and Y away from the blank's axis; at time t it is slid by lambda t and turned by -t / teeth.
    const auto place = [&](double t, double Xr, double Y, double Z) {
        const double phi = -t / teeth, cs = std::cos(phi), sn = std::sin(phi);
        return origin + e * (Xr * cs - Y * sn) + d * (Xr * sn + Y * cs) + ez * Z;
    };
    const auto side_x = [&](int sigma, double Y, double Z, double& slope) {
        const double p = Y - a, q = Z - h, r = std::hypot(p, q);
        slope = -lambda * q / (r * r) - sigma * ta * p / r;
        return X0 + lambda * (PI - std::atan2(q, a - Y)) + sigma * hw(r);
    };
    const auto tip = [&](double Z) { return a - std::sqrt(rt * rt - (Z - h) * (Z - h)); };
    const auto root = [&](double Z) { return a - std::sqrt(rr * rr - (Z - h) * (Z - h)); };
    const auto radius = [&](int sigma, double Y, double Z) {
        double s;
        side_x(sigma, Y, Z, s);
        return std::hypot((Y - Rp) / s, Y);
    };
    const auto contact = [&](int sigma, double Y, double Z) {
        double s;
        const double X = side_x(sigma, Y, Z, s);
        return place((X + (Y - Rp) / s) / lambda, -(Y - Rp) / s, Y, Z);
    };
    const auto rim = [&](int sigma, double Z) {
        double lo = tip(Z), hi = root(Z);
        need(radius(sigma, hi, Z) > rho_out, "The blank reaches past what the thread's flanks cut");
        for (int i = 0; i < 200 && hi - lo > 1e-15 * a; ++i)
            (radius(sigma, 0.5 * (lo + hi), Z) < rho_out ? lo : hi) = 0.5 * (lo + hi);
        return 0.5 * (lo + hi);
    };
    const auto zat = [&](double u) { return Z0 + (Z1 - Z0) * u; };
    const auto flank = [&](int sigma, double u, double v) {
        const double Z = zat(u), Y0 = tip(Z);
        return contact(sigma, Y0 + (rim(sigma, Z) - Y0) * v, Z);
    };
    const auto corner = [&](int sigma, double u, double v) {
        const double Z = zat(u), Y = tip(Z);
        double s;
        const double X = side_x(sigma, Y, Z, s), t0 = X / lambda, t1 = (X + (Y - Rp) / s) / lambda, t = t0 + (t1 - t0) * v;
        return place(t, X - lambda * t, Y, Z);
    };
    for (int k = 0; k <= 24; ++k) {
        const double Z = zat(k / 24.0);
        for (int sigma : {-1, 1}) {
            const double Y0 = tip(Z), Y1 = rim(sigma, Z);
            double last = 0.0;
            for (int i = 0; i <= 64; ++i) {
                double s;
                const double Y = Y0 + (Y1 - Y0) * i / 64, rho = radius(sigma, Y, Z);
                side_x(sigma, Y, Z, s);
                need(s * sigma > 0.0 && rho > last, "The thread's flank does not cut a single envelope across the blank: the blank's teeth would be undercut");
                last = rho;
            }
        }
    }

    // The angle about the blank's axis, and where each tooth space sits: the next space is a turn of the worm on, turned -2 pi / teeth.
    const auto angle = [&](const Point& p) { return std::atan2((p - origin).dot(d), (p - origin).dot(e)); };
    const auto wrap = [](double x) { return x - 2.0 * PI * std::floor(x / (2.0 * PI) + 0.5); };
    const double pitch_angle = 2.0 * PI / teeth;
    int step = 0;
    for (int k = 0; k <= 8; ++k) {
        const double span = wrap(angle(flank(1, k / 8.0, 1.0)) - angle(flank(-1, k / 8.0, 1.0)));
        const int way = span > 0.0 ? -1 : 1;
        need(step == 0 || way == step, "The tooth spaces do not keep one order");
        step = way;
        need(std::abs(span) < pitch_angle - 1e-6, "The hobbed teeth come to points within the blank");
    }

    // Certify: a little inside each face of a space no position of the thread reaches; a little outside some does.
    const auto depth = [&](const Point& p, double t) {
        const Vector q = p - origin;
        const double phi = t / teeth, cs = std::cos(phi), sn = std::sin(phi), qe = q.dot(e), qd = q.dot(d), Z = q.dot(ez);
        const double Xr = qe * cs - qd * sn, Y = qe * sn + qd * cs, dz = Z - h, r = std::hypot(Y - a, dz);
        double xi = Xr + lambda * t - X0 - lambda * std::atan2(dz, Y - a);
        xi -= lead * std::floor(xi / lead + 0.5);
        return std::min({r - rr, rt - r, hw(r) - std::abs(xi), Xr - X0 - worm_from, worm_to - Xr + X0});
    };
    const auto deepest = [&](const Point& p) {
        const int n = 6000;
        const double span = 2.0 * PI * teeth;
        std::vector<double> g(n + 1);
        double best = -1e300;
        for (int k = 0; k <= n; ++k)
            best = std::max(best, g[k] = depth(p, span * k / n));
        const double ratio = 0.6180339887498949;
        for (int k = 1; k < n; ++k) {
            if (g[k] < g[k - 1] || g[k] < g[k + 1] || g[k] < -0.05 * rt)
                continue;
            double lo = span * (k - 1) / n, hi = span * (k + 1) / n, x1 = hi - ratio * (hi - lo), x2 = lo + ratio * (hi - lo), f1 = depth(p, x1), f2 = depth(p, x2);
            for (int i = 0; i < 80 && hi - lo > 1e-13; ++i)
                if (f1 > f2)
                    hi = x2, x2 = x1, f2 = f1, x1 = hi - ratio * (hi - lo), f1 = depth(p, x1);
                else
                    lo = x1, x1 = x2, f1 = f2, x2 = lo + ratio * (hi - lo), f2 = depth(p, x2);
            best = std::max({best, f1, f2});
        }
        return best;
    };
    const double space_angle = 0.5 * (angle(flank(-1, 0.5, 0.0)) + angle(flank(1, 0.5, 0.0)));
    const auto inward = [&](const Point& p) {
        const Point top = origin + (e * std::cos(space_angle) + d * std::sin(space_angle)) * rho_out + ez * (p - origin).dot(ez);
        return top - p;
    };
    const double eps = 1e-6 * rho_out;
    std::vector<std::function<Point(double, double)>> walls;
    for (int sigma : {-1, 1}) {
        walls.push_back([&, sigma](double u, double v) { return flank(sigma, u, v); });
        walls.push_back([&, sigma](double u, double v) { return corner(sigma, u, v); });
    }
    for (const auto& f : walls)
        for (int i = 0; i <= 4; ++i)
            for (int j = 0; j <= 4; ++j) {
                const double u = (0.5 + i) / 5.5, v = (0.5 + j) / 5.5, du = 1e-5, dv = 1e-5;
                const Point p = f(u, v);
                Vector n = (f(u + du, v) - f(u - du, v)).cross(f(u, v + dv) - f(u, v - dv)).normalized();
                if (n.dot(inward(p)) < 0.0)
                    n = n * -1.0;
                const Vector q = p - origin;
                const double z = q.dot(ez), rho = (q - ez * z).magnitude();
                if (z < z_lo || z > z_hi || rho > rho_hi)
                    continue;
                need(deepest(p - n * eps) < 0.0 && deepest(p + n * eps) > 0.0, "The hobbed tooth space is not what the thread sweeps");
            }
    for (int k = 0; k < 5; ++k) {
        const double tooth = space_angle - 0.5 * step * pitch_angle;
        need(deepest(origin + (e * std::cos(tooth) + d * std::sin(tooth)) * (rho_hi - eps) + ez * (z_lo + (z_hi - z_lo) * (k + 0.5) / 5)) < 0.0, "The thread reaches the hobbed teeth's tops");
    }

    const double fit = 0.05 * tolerance;
    NurbsSurface flanks[2], trochoids[2];
    for (int k = 0; k < 2; ++k) {
        const int sigma = 2 * k - 1;
        flanks[k] = through([&](double u, double v) { return flank(sigma, u, v); }, fit);
        trochoids[k] = through([&](double u, double v) { return corner(sigma, u, v); }, fit);
    }
    const BRepOrientation F = BRepOrientation::Forward, R = BRepOrientation::Reversed;
    Shell shell;
    shell.tolerance = tolerance;
    const auto arc_edge = [&](int v0, const Point& through, int v1) { return shell.b.add_edge(shell.b.add_curve_3d(arc(shell.at(v0), through, shell.at(v1))), v0, v1, tolerance); };
    const auto middle = [&](int v0, int v1, double r) {
        const Vector p = shell.at(v0) - origin, q = shell.at(v1) - origin;
        const double z = p.dot(ez);
        return origin + ((p - ez * z) + (q - ez * q.dot(ez))).normalized() * r + ez * z;
    };
    struct Space {
        NurbsSurface fl[2], cn[2];
        Xform turn;
        Vector toward;
        int out[2][2], joint[2][2], foot[2][2], e_out[2], e_joint[2], e_foot[2], h_fl[2][2], h_cn[2][2], h_root[2], h_top[2];
    };
    std::vector<Space> spaces(teeth);
    const Vector o = origin - Point(0, 0, 0);
    for (int j = 0; j < teeth; ++j) {
        Space& s = spaces[j];
        s.turn = Xform::translation(o[0], o[1], o[2]) * Xform::rotation(ez, -pitch_angle * j) * Xform::translation(-o[0], -o[1], -o[2]);
        s.toward = s.turn.transform_vector(e * std::cos(space_angle) + d * std::sin(space_angle));
        for (int k = 0; k < 2; ++k) {
            const int sigma = 2 * k - 1;
            s.fl[k] = flanks[k].transformed(s.turn), s.cn[k] = trochoids[k].transformed(s.turn);
            for (int l = 0; l < 2; ++l) {
                s.out[k][l] = shell.vertex(s.turn.transform_point(flank(sigma, l, 1.0)));
                s.joint[k][l] = shell.vertex(s.turn.transform_point(flank(sigma, l, 0.0)));
                s.foot[k][l] = shell.vertex(s.turn.transform_point(corner(sigma, l, 0.0)));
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
            s.h_root[l] = arc_edge(s.foot[0][l], middle(s.foot[0][l], s.foot[1][l], tip(zat(l))), s.foot[1][l]);
    }
    const auto next = [&](int j) { return ((j + step) % teeth + teeth) % teeth; };
    for (int j = 0; j < teeth; ++j)
        for (int l = 0; l < 2; ++l)
            spaces[j].h_top[l] = arc_edge(spaces[j].out[1][l], middle(spaces[j].out[1][l], spaces[next(j)].out[0][l], rho_out), spaces[next(j)].out[0][l]);
    const Point c00(0, 0, 0), c01(0, 1, 0), c11(1, 1, 0), c10(1, 0, 0);
    const auto rect = [&](const NurbsSurface& f, int low, int right, int high, int left, const Vector& out) {
        shell.face(Surface(f), {{low, F, c00, c01, true}, {right, F, c01, c11, true}, {high, R, c11, c10, true}, {left, R, c10, c00, true}}, out);
    };
    for (int j = 0; j < teeth; ++j) {
        Space& s = spaces[j];
        for (int k = 0; k < 2; ++k) {
            const Point pf = s.fl[k].point_at(0.5, 0.5), pc = s.cn[k].point_at(0.5, 0.5);
            const auto in_space = [&](const Point& p) { return origin + s.toward * rho_out + ez * (p - origin).dot(ez) - p; };
            rect(s.fl[k], s.h_fl[k][0], s.e_out[k], s.h_fl[k][1], s.e_joint[k], in_space(pf));
            rect(s.cn[k], s.h_cn[k][0], s.e_joint[k], s.h_cn[k][1], s.e_foot[k], in_space(pc));
        }
        const Surface torus = Surface::torus(origin + ez * h, ez, s.toward * -1.0, a, rt);
        const auto on = [&](const Surface& srf, int v) {
            const std::pair<double, double> uv = srf.closest_parameters(shell.at(v));
            return Point(uv.first, uv.second, 0.0);
        };
        shell.face(torus, {{s.h_root[0], F, on(torus, s.foot[0][0]), on(torus, s.foot[1][0])}, {s.e_foot[1], F, on(torus, s.foot[1][0]), on(torus, s.foot[1][1])}, {s.h_root[1], R, on(torus, s.foot[1][1]), on(torus, s.foot[0][1])}, {s.e_foot[0], R, on(torus, s.foot[0][1]), on(torus, s.foot[0][0])}}, s.toward);
        const Space& n = spaces[next(j)];
        const Vector between = (s.toward + n.toward).normalized();
        const Surface cylinder = Surface::cylinder(origin, ez, between * -1.0, rho_out);
        shell.face(cylinder, {{s.h_top[0], F, on(cylinder, s.out[1][0]), on(cylinder, n.out[0][0])}, {n.e_out[0], F, on(cylinder, n.out[0][0]), on(cylinder, n.out[0][1])}, {s.h_top[1], R, on(cylinder, n.out[0][1]), on(cylinder, s.out[1][1])}, {s.e_out[1], R, on(cylinder, s.out[1][1]), on(cylinder, s.out[1][0])}}, between);
    }
    for (int l = 0; l < 2; ++l) {
        std::vector<int> corners;
        std::map<int, brep_make::Use> curved;
        const auto add = [&](int v, int edge, BRepOrientation way) {
            curved[int(corners.size())] = {edge, way, Point(), Point()};
            corners.push_back(v);
        };
        for (int j = 0, k = 0; k < teeth; ++k, j = next(j)) {
            const Space& s = spaces[j];
            add(s.out[0][l], s.h_fl[0][l], R);
            add(s.joint[0][l], s.h_cn[0][l], R);
            add(s.foot[0][l], s.h_root[l], F);
            add(s.foot[1][l], s.h_cn[1][l], F);
            add(s.joint[1][l], s.h_fl[1][l], F);
            add(s.out[1][l], s.h_top[l], F);
        }
        shell.flat(corners, ez * (l ? 1.0 : -1.0), curved);
    }
    brep_make::solid(shell.b, shell.faces, "The hobbed gear");
    if (disc)
        return shell.b;
    bop::Report report;
    const BRep result = bop::apply(blank, shell.b, bop::Operation::Intersection, 0.0, &report);
    need(report.failure.empty() && result.is_solid(), "The hobbed gear could not be cut to the blank");
    return result;
}

}

namespace laika_cpp::brep_sweep {

BRep generate(const BRep& solid, const std::function<Xform(double)>& motion, double from, double to, double tolerance) {
    return gear_impl::generate(solid, motion, from, to, tolerance);
}

BRep generate_within(const BRep& solid, const std::function<Xform(double)>& motion, double from, double to, const Point& center, double inner_reach, double outer_reach, double tolerance) {
    return gear_impl::generate_within(solid, motion, from, to, center, inner_reach, outer_reach, tolerance);
}

BRep hob(const BRep& blank, const Point& origin, const Vector& axis, int teeth, const Point& worm_origin, const Vector& worm_axis, double worm_from, double worm_to, double lead, double pitch, double width, double addendum, double dedendum, double pressure, double taper, double tolerance) {
    return gear_impl::hob(blank, origin, axis, teeth, worm_origin, worm_axis, worm_from, worm_to, lead, pitch, width, addendum, dedendum, pressure, taper, tolerance);
}

}
