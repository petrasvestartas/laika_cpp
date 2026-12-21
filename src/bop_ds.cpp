#include "bop_ds.h"
#include "curve_intersection.h"
#include "nurbsknot.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>

namespace laika_cpp::bop {

void Box::add(const Point& p, double grow) {
    for (int d = 0; d < 3; ++d) {
        lo[d] = std::min(lo[d], p[d] - grow);
        hi[d] = std::max(hi[d], p[d] + grow);
    }
}

bool Box::overlaps(const Box& other, double gap) const {
    for (int d = 0; d < 3; ++d)
        if (lo[d] > other.hi[d] + gap || other.lo[d] > hi[d] + gap)
            return false;
    return true;
}

int Region::winding(const xyz& from, const xyz& to) const {
    for (int d = 0; d < 2; ++d)
        if (period[d] > 0.0 && std::abs(std::abs(to[d] - from[d]) - period[d]) < 0.25 * period[d])
            return d;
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
    for (const xyz& p : loop)
        for (int d = 0; d < 2; ++d) {
            lo[d] = std::min(lo[d], p[d]);
            hi[d] = std::max(hi[d], p[d]);
        }
    for (const Arc& arc : pieces)
        bulge = std::max(bulge, arc.bulge);
    stretches.emplace_back((loop.size() + 15) / 16);
    for (size_t k = 0; k < loop.size(); ++k) {
        Stretch& s = stretches.back()[k / 16];
        s.bulge = std::max(s.bulge, k < pieces.size() ? pieces[k].bulge : 0.0);
        for (int d = 0; d < 2; ++d) {
            s.lo[d] = std::min({s.lo[d], loop[k][d], loop[(k + 1) % loop.size()][d]});
            s.hi[d] = std::max({s.hi[d], loop[k][d], loop[(k + 1) % loop.size()][d]});
        }
    }
    loops.push_back(std::move(loop));
    arcs.push_back(std::move(pieces));
}

namespace {

using Uv = std::array<double, 2>;

/// A point against the loops about it: on one within the tolerance, else inside while the ray from it along the parameter that is not held has crossed them an odd number of times
struct Probe {
    Uv q, speed;
    double tolerance;
    int held;
    bool inside = false, on = false;

    double off(const Uv& a, const Uv& b) const {
        const double px = (q[0] - a[0]) * speed[0], py = (q[1] - a[1]) * speed[1], dx = (b[0] - a[0]) * speed[0], dy = (b[1] - a[1]) * speed[1], length = dx * dx + dy * dy;
        const double s = length > 0.0 ? std::clamp((px * dx + py * dy) / length, 0.0, 1.0) : 0.0;
        return std::hypot(px - s * dx, py - s * dy);
    }

    void pass(const Uv& a, const Uv& b) {
        const int run = 1 - held;
        if (off(a, b) <= tolerance)
            on = true;
        else if ((a[held] > q[held]) != (b[held] > q[held]) && q[run] < a[run] + (q[held] - a[held]) / (b[held] - a[held]) * (b[run] - a[run]))
            inside = !inside;
    }

    /// A chord stands for a piece that bulges less than the point lies off; a nearer one is halved until its chord is the curve, which beside a pole may turn at its very end.
    void pass(const Curve& curve, const Uv& turn, double t0, double t1, const Uv& a, const Uv& b, double bulge) {
        const double t = 0.5 * (t0 + t1);
        if (bulge <= 0.01 * tolerance || off(a, b) > bulge + tolerance || t == t0 || t == t1)
            return pass(a, b);
        const xyz p = curve.point(t);
        const Uv m{p[0] + turn[0], p[1] + turn[1]};
        bulge = std::max(0.3 * bulge, std::min(bulge, std::hypot((m[0] - 0.5 * (a[0] + b[0])) * speed[0], (m[1] - 0.5 * (a[1] + b[1])) * speed[1])));
        pass(curve, turn, t0, t, a, m, bulge);
        pass(curve, turn, t, t1, m, b, bulge);
    }
};

}

int Region::state(const xyz& uv, double su, double sv, double tolerance) const {
    // A band around a periodic surface is looked at once, its loops with their copies one period either way; any other region from the point and its own copies.
    const int axis = band(), held = axis >= 0 ? axis : 1, run = 1 - held, copies = axis >= 0 ? 1 : 0;
    const Uv speed{su, sv}, pad{tolerance / std::max(su, 1e-300), tolerance / std::max(sv, 1e-300)};
    // On an analytic surface the point may come from any turn: first into the one the loops start in.
    Uv base{uv[0], uv[1]};
    for (int d = 0; d < 2; ++d)
        if ((whole || d == axis) && period[d] > 0.0 && lo[d] <= hi[d])
            base[d] -= std::floor((base[d] - lo[d]) / period[d]) * period[d];
    int best = -1;
    for (int i = -1; i <= 1; ++i)
        for (int j = -1; j <= 1; ++j) {
            if ((i && (axis == 0 || !(period[0] > 0.0))) || (j && (axis == 1 || !(period[1] > 0.0))))
                continue;
            Probe probe{{base[0] + i * period[0], base[1] + j * period[1]}, speed, tolerance, held};
            const Uv& q = probe.q;
            const auto clear = [&](int d) { return q[d] < lo[d] - bulge - pad[d] || q[d] > hi[d] + bulge + pad[d]; };
            if (clear(run) || (axis < 0 && clear(held)))
                continue;
            for (size_t l = 0; l < loops.size(); ++l)
                for (int copy = -copies; copy <= copies; ++copy) {
                    const double move = copy * period[held];
                    const auto apart = [&](double low, double high, double off) { return low + move > q[held] + (off + pad[held]) || high + move < q[held] - (off + pad[held]); };
                    for (size_t k = 0; k + (winds[l] >= 0 ? 1 : 0) < loops[l].size() && !probe.on; ++k) {
                        if (const Stretch& s = stretches[l][k / 16]; k % 16 == 0 && apart(s.lo[held], s.hi[held], s.bulge)) {
                            k += 15;
                            continue;
                        }
                        const xyz &from = loops[l][k], &to = loops[l][(k + 1) % loops[l].size()];
                        const Arc* arc = k < arcs[l].size() && arcs[l][k].curve ? &arcs[l][k] : nullptr;
                        if (apart(std::min(from[held], to[held]), std::max(from[held], to[held]), arc ? arc->bulge : 0.0))
                            continue;
                        Uv a{from[0], from[1]}, b{to[0], to[1]}, turn = arc ? arc->turn : Uv{};
                        a[held] += move, b[held] += move, turn[held] += move;
                        if (arc)
                            probe.pass(*arc->curve, turn, arc->t0, arc->t1, a, b, std::max(su, sv) * arc->bulge);
                        else
                            probe.pass(a, b);
                    }
                }
            best = std::max(best, probe.on ? 0 : probe.inside ? 1 : -1);
        }
    return best;
}

double Region::area() const {
    double sum = 0.0;
    for (const auto& loop : loops)
        for (size_t k = 0; k < loop.size(); ++k) {
            const xyz& a = loop[k];
            const xyz& b = loop[(k + 1) % loop.size()];
            sum += a[0] * b[1] - b[0] * a[1];
        }
    return 0.5 * sum;
}

bool Region::interior(Point& uv, std::vector<Point>* spread) const {
    // BOPTools_AlgoTools3D::PointInFace: scanlines of constant v, cut where the curves themselves cross them; across a band, of constant position around it.
    const int axis = band(), held = axis >= 0 ? axis : 1, run = 1 - held;
    const double span = axis >= 0 ? period[axis] : hi[held] - lo[held];
    const auto crossing = [&](size_t l, size_t k, double level) {
        xyz a = loops[l][k], b = loops[l][(k + 1) % loops[l].size()];
        const Arc arc = k < arcs[l].size() ? arcs[l][k] : Arc{};
        double t0 = arc.t0, t1 = arc.t1;
        for (int it = 0; it < 20 && arc.bulge > 0.0 && a[held] != level && b[held] != level; ++it) {
            const double t = t0 + (it % 2 ? 0.5 : (level - a[held]) / (b[held] - a[held])) * (t1 - t0);
            xyz p = arc.curve->point(t);
            p[0] += arc.turn[0], p[1] += arc.turn[1];
            const bool past = (p[held] > level) == (b[held] > level);
            (past ? b : a) = p;
            (past ? t1 : t0) = t;
        }
        return a[run] + (level - a[held]) / (b[held] - a[held]) * (b[run] - a[run]);
    };
    double widest = 0.0, along = 0.0;
    for (double f : {0.5, 0.37, 0.63, 0.23, 0.77, 0.11, 0.89, 0.03, 0.97}) {
        const double v = lo[held] + f * span;
        std::vector<double> xs;
        for (size_t l = 0; l < loops.size(); ++l)
            for (size_t k = 0; k + (winds[l] >= 0 ? 1 : 0) < loops[l].size(); ++k)
                for (int copy = axis >= 0 ? -1 : 0; copy <= (axis >= 0 ? 1 : 0); ++copy) {
                    const double level = v - (axis >= 0 ? copy * period[axis] : 0.0);
                    if ((loops[l][k][held] > level) != (loops[l][(k + 1) % loops[l].size()][held] > level))
                        xs.push_back(crossing(l, k, level));
                }
        std::sort(xs.begin(), xs.end());
        double longest = spread ? 0.0 : widest;
        Point middle;
        for (size_t k = 0; k + 1 < xs.size(); k += 2)
            if (xs[k + 1] - xs[k] > longest) {
                Point mid(0, 0, 0);
                mid[run] = 0.5 * (xs[k] + xs[k + 1]);
                mid[held] = v;
                if (state(mid) == 1) {
                    longest = xs[k + 1] - xs[k];
                    middle = mid;
                }
            }
        if (longest > widest)
            widest = longest, uv = middle;
        if (spread && longest > 0.0) {
            // The middles of all the lines may lie on one line as well.
            Point other = middle;
            other[run] += along * longest;
            spread->push_back(state(other) == 1 ? other : middle);
            along = std::remainder(along + 0.618, 1.0);
        } else if (!spread && widest > 0.2 * (hi[run] - lo[run]))
            break;
    }
    return widest > 0.0;
}

int samples(const Curve& curve) {
    if (curve.kind() == Curve::Kind::Line)
        return 2;
    if (curve.kind() != Curve::Kind::Nurbs)
        return 36;
    return std::clamp(4 * curve.nurbs().cv_count(), 8, 256);
}

bool straight(const Curve& curve) {
    return curve.kind() == Curve::Kind::Line || (curve.kind() == Curve::Kind::Nurbs && curve.nurbs().degree() == 1);
}

double parameter(const Curve& curve, const Point& p, double lo, double hi) {
    double t = curve.closest_parameter(p);
    if (const double period = curve.kind() == Curve::Kind::Nurbs ? 0.0 : curve.period(); period > 0.0) {
        t = Curve::wrapped(t, lo, period);
        // Past the piece: the end nearer around the turn.
        return t <= hi ? t : t - hi < lo + period - t ? hi : lo;
    }
    return std::clamp(t, lo, hi);
}

double true_parameter(const Curve& curve, double t) {
    switch (curve.kind()) {
    case Curve::Kind::Circle:
    case Curve::Kind::Ellipse: return Curve::angle(t, curve.domain().first, curve.domain().second);
    case Curve::Kind::Hyperbola: return curve.closest_parameter(curve.nurbs().point_at(t));
    default: return t;
    }
}

Point true_parameters(const Surface& surface, double u, double v) {
    if (surface.kind() == Surface::Kind::Nurbs || surface.kind() == Surface::Kind::Plane)
        return Point(u, v, 0);
    const auto [u0, u1] = surface.domain(0);
    const auto [v0, v1] = surface.domain(1);
    if (surface.kind() == Surface::Kind::Extrusion)
        return Point(true_parameter(surface.profile(), u), v, 0);
    if (surface.kind() == Surface::Kind::Revolution)
        return Point(Curve::angle(u, u0, u1), true_parameter(surface.profile(), v), 0);
    const bool round = surface.kind() == Surface::Kind::Sphere || surface.kind() == Surface::Kind::Torus;
    return Point(Curve::angle(u, u0, u1), round ? Curve::angle(v, v0, v1) : v, 0);
}

std::array<double, 2> surface_period(const NurbsSurface& s) {
    std::array<double, 2> period{0.0, 0.0};
    for (int d = 0; d < 2; ++d) {
        const auto [lo, hi] = s.domain(d);
        const auto [a, b] = s.domain(1 - d);
        if (s.is_closed(d)) {
            period[d] = hi - lo;
            continue;
        }
        const auto at = [&](double x, double w) { return d == 0 ? s.point_at(x, w) : s.point_at(w, x); };
        const double size = at(lo, a).distance(at(hi, b)) + at(lo, b).distance(at(hi, a));
        for (int k = 0; k < s.nurbsknot_count(d) && period[d] == 0.0; ++k) {
            const double step = s.nurbsknot(d, k) - lo;
            if (step <= 1e-9 * (hi - lo) || step >= (1 - 1e-9) * (hi - lo))
                continue;
            bool same = true;
            for (double x : {lo, lo + 0.37 * (hi - lo - step), hi - step})
                for (double f : {0.13, 0.5, 0.91})
                    same = same && at(x, a + f * (b - a)).distance(at(x + step, a + f * (b - a))) <= 1e-9 * size;
            if (same)
                period[d] = step;
        }
    }
    return period;
}

bool met(const xyz& p, const xyz& q) {
    return std::abs(p[0] - q[0]) <= 1e-12 * std::max(1.0, std::abs(p[0])) && std::abs(p[1] - q[1]) <= 1e-12 * std::max(1.0, std::abs(p[1]));
}

void sample(const Curve& curve, double t0, double t1, const std::array<double, 2>& turn, std::vector<xyz>& loop, std::vector<Region::Arc>& pieces) {
    const int m = samples(curve);
    std::vector<double> ts;
    std::vector<xyz> even;
    for (int k = 0; k <= m; ++k)
        ts.push_back(t0 + (t1 - t0) * k / m), even.push_back(curve.point(ts.back()));
    if (curve.kind() == Curve::Kind::Nurbs && t1 != t0) {
        // A knot span between two samples can hold a whole turn of the curve that no bend of the samples shows: its middle is sampled too where it lies off their chord by more than they bend.
        const auto bend = [&](size_t k) { return k < 1 || k >= (size_t)m ? 0.0 : 0.5 * std::hypot(even[k - 1][0] - 2.0 * even[k][0] + even[k + 1][0], even[k - 1][1] - 2.0 * even[k][1] + even[k + 1][1]); };
        const std::vector<double> knots = curve.nurbs().get_span_vector();
        for (size_t i = 0; i + 1 < knots.size(); ++i) {
            const double s0 = (knots[i] - t0) / (t1 - t0) * m, s1 = (knots[i + 1] - t0) / (t1 - t0) * m, low = std::floor(std::min(s0, s1));
            if (low < 0.0 || low >= m || std::max(s0, s1) > low + 1.0)
                continue;
            const size_t k = (size_t)low;
            const double mid = 0.5 * (knots[i] + knots[i + 1]);
            const xyz p = curve.point(mid), &a = even[k], &b = even[k + 1];
            const double ux = b[0] - a[0], uy = b[1] - a[1], px = p[0] - a[0], py = p[1] - a[1], w = ux * ux + uy * uy > 0.0 ? std::clamp((px * ux + py * uy) / (ux * ux + uy * uy), 0.0, 1.0) : 0.0;
            if (std::hypot(px - w * ux, py - w * uy) > std::max(bend(k), bend(k + 1)) + 1e-9 * std::hypot(ux, uy))
                ts.push_back(mid);
        }
        std::sort(ts.begin(), ts.end(), [&](double a, double b) { return t0 < t1 ? a < b : a > b; });
    }
    const int n = (int)ts.size() - 1;
    const auto at = [&](int k) {
        const xyz p = curve.point(ts[k]);
        return xyz{p[0] + turn[0], p[1] + turn[1], p[2]};
    };
    if (!loop.empty() && met(loop.back(), at(0)))
        loop.pop_back();
    else if (!loop.empty())
        pieces.push_back({});
    const size_t first = loop.size(), piece = pieces.size();
    for (int k = 0; k <= n; ++k) {
        loop.push_back(at(k));
        if (k < n)
            pieces.push_back({&curve, ts[k], ts[k + 1], 0.0, turn});
    }
    // Half the second difference of the samples: four times the sagitta of an even bend.
    for (int k = 1; k < n; ++k) {
        const xyz &a = loop[first + k - 1], &b = loop[first + k], &c = loop[first + k + 1];
        const double bend = 0.5 * std::hypot(a[0] - 2.0 * b[0] + c[0], a[1] - 2.0 * b[1] + c[1]);
        for (size_t s : {piece + k - 1, piece + k})
            pieces[s].bulge = std::max(pieces[s].bulge, bend);
    }
}

std::array<double, 2> join_turn(const std::vector<xyz>& outer, const std::array<double, 2>& period, std::vector<xyz>& hole, std::vector<Region::Arc>& pieces) {
    std::array<double, 2> move{0.0, 0.0};
    for (int d = 0; d < 2; ++d) {
        const auto middle = [d](const std::vector<xyz>& loop) {
            const auto [lo, hi] = std::minmax_element(loop.begin(), loop.end(), [d](const xyz& a, const xyz& b) { return a[d] < b[d]; });
            return 0.5 * ((*lo)[d] + (*hi)[d]);
        };
        if (period[d] > 0.0)
            move[d] = std::round((middle(outer) - middle(hole)) / period[d]) * period[d];
        for (xyz& p : hole)
            p[d] += move[d];
        for (Region::Arc& arc : pieces)
            arc.turn[d] += move[d];
    }
    return move;
}

Region face_region(const BRep& brep, int face, double tolerance) {
    Region region;
    const Surface& s = brep.m_surfaces[brep.m_faces[face].surface_index];
    region.period = surface_period(s);
    region.whole = s.kind() != Surface::Kind::Nurbs && ((s.kind() != Surface::Kind::Extrusion && s.kind() != Surface::Kind::Revolution) || s.period(0) > 0.0 || s.period(1) > 0.0);
    for (const BRepRef& wire : brep.m_faces[face].wires) {
        std::vector<xyz> loop;
        std::vector<Region::Arc> arcs;
        for (const BRepRef& use : brep.wire_edges(wire)) {
            if (use.orientation == BRepOrientation::Internal || use.orientation == BRepOrientation::External)
                continue;
            const Span whole = pcurve_span(brep, use.index, face, use.orientation);
            if (!whole.curve)
                continue;
            const bool back = use.orientation == BRepOrientation::Reversed;
            const double t0 = back ? whole.t1 : whole.t0, t1 = back ? whole.t0 : whole.t1;
            // On an analytic surface each edge starts in the turn the one before it ends in.
            std::array<double, 2> turn{0.0, 0.0};
            for (int d = 0; d < 2 && region.whole && !loop.empty(); ++d)
                if (region.period[d] > 0.0)
                    turn[d] = std::round((loop.back()[d] - whole.curve->point(t0)[d]) / region.period[d]) * region.period[d];
            sample(*whole.curve, t0, t1, turn, loop, arcs);
        }
        if (loop.empty())
            continue;
        // A wire without a seam edge around a periodic surface does not close in uv: it ends one period from where it began.
        const int winding = region.winding(loop.front(), loop.back());
        if (met(loop.back(), loop.front()))
            loop.pop_back();
        if (winding < 0 && region.whole && !region.loops.empty() && region.band() < 0)
            join_turn(region.loops[0], region.period, loop, arcs);
        if (winding >= 0 || loop.size() > 2)
            region.add_loop(std::move(loop), winding, std::move(arcs));
    }
    const double u = 0.5 * (s.domain(0).first + s.domain(0).second), v = 0.5 * (s.domain(1).first + s.domain(1).second);
    const std::vector<Vector> d = s.evaluate(u, v, 1);
    const double speed = std::max({d[1].magnitude(), d[2].magnitude(), 1e-300});
    region.eps = std::max(tolerance / speed, 1e-12 * std::max(region.hi[0] - region.lo[0], region.hi[1] - region.lo[1]));
    return region;
}

int DS::add_vertex(const Point& p, double tolerance) {
    vertices.push_back({p, tolerance, -1, -1, -1, 0.0, false});
    return static_cast<int>(vertices.size()) - 1;
}

int DS::merge(const std::vector<int>& group) {
    std::vector<int> real_ids;
    for (int v : group)
        if (std::find(real_ids.begin(), real_ids.end(), real(v)) == real_ids.end())
            real_ids.push_back(real(v));
    if (real_ids.size() == 1)
        return real_ids[0];
    Point c(0, 0, 0);
    for (int v : real_ids)
        for (int d = 0; d < 3; ++d)
            c[d] += vertices[v].point[d] / real_ids.size();
    double tolerance = 0.0;
    for (int v : real_ids)
        tolerance = std::max(tolerance, c.distance(vertices[v].point) + vertices[v].tolerance);
    // BRepLib::BoundingVertex of two: the smallest ball that holds both, the larger one itself where it holds the other.
    if (real_ids.size() == 2) {
        const Vertex &large = vertices[real_ids[vertices[real_ids[0]].tolerance < vertices[real_ids[1]].tolerance ? 1 : 0]], &small = vertices[real_ids[&large == &vertices[real_ids[0]] ? 1 : 0]];
        const double apart = large.point.distance(small.point), k = apart <= large.tolerance - small.tolerance ? 0.0 : 0.5 * (1.0 - (large.tolerance - small.tolerance) / apart);
        for (int d = 0; d < 3; ++d)
            c[d] = large.point[d] + k * (small.point[d] - large.point[d]);
        tolerance = k == 0.0 ? large.tolerance : 0.5 * (large.tolerance + small.tolerance + apart);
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

double DS::off_block(const PaveBlock& b, const Point& p, double within) const {
    if (degenerated(b))
        return 1e300;
    const Curve& c = block_curve(b);
    const double lo = std::min(b.first.t, b.last.t), hi = std::max(b.first.t, b.last.t);
    if (c.kind() != Curve::Kind::Nurbs)
        return c.point_at(parameter(c, p, lo, hi)).distance(p);
    const NurbsCurve& nc = c.nurbs();
    if (lo < hi && within < 1e300 && nc.cv_count() >= nc.order()) {
        const int s0 = nurbsknot::find_span(nc.order(), nc.cv_count(), nc.m_nurbsknot, std::nextafter(lo, hi));
        const int s1 = nurbsknot::find_span(nc.order(), nc.cv_count(), nc.m_nurbsknot, std::nextafter(hi, lo));
        const int last = std::min(nc.cv_count() - 1, s1 + nc.order() - 1);
        xyz box_lo = nc.control(s0), box_hi = box_lo;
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
        if (positive) {
            const double scale = 64.0 * std::numeric_limits<double>::epsilon() *
                std::max({std::abs(box_lo[0]), std::abs(box_hi[0]), std::abs(box_lo[1]), std::abs(box_hi[1]), std::abs(box_lo[2]), std::abs(box_hi[2])});
            const double lim = within + scale;
            double d2 = 0.0;
            for (int d = 0; d < 3; ++d) {
                const double gap = p[d] < box_lo[d] ? box_lo[d] - p[d] : p[d] > box_hi[d] ? p[d] - box_hi[d] : 0.0;
                d2 += gap * gap;
            }
            if (d2 > lim * lim)
                return 1e300;
        }
    }
    double t = c.closest_parameter(p);
    if (t < lo || t > hi) {
        // A closest point outside the range may still have a near twin inside it on a closed curve.
        NurbsCurve piece;
        if (!curve_intersection::trimmed_piece(nc, lo, hi, piece))
            return 1e300;
        t = piece.closest_parameter(p);
        return piece.point_at(t).distance(p);
    }
    return c.point_at(t).distance(p);
}

void DS::record_face_pair(int face_a, int face_b, bool same_domain, bool alike, bool unwalked) {
    if (same_domain || alike || unwalked)
        face_pairs.push_back({face_a, face_b, same_domain, alike, unwalked});
}

std::vector<std::array<int, 2>> DS::same_domain_pairs() const {
    std::vector<std::array<int, 2>> out;
    for (const FacePair& fp : face_pairs)
        if (fp.same_domain)
            out.push_back({fp.face_a, fp.face_b});
    return out;
}

std::vector<std::vector<int>> DS::unsectioned_faces() const {
    std::vector<std::vector<int>> out(faces.size());
    for (const FacePair& fp : face_pairs)
        if (fp.same_domain || fp.alike || fp.unwalked) {
            out[fp.face_a].push_back(fp.face_b);
            out[fp.face_b].push_back(fp.face_a);
        }
    for (const Section& c : curves) {
        if (c.paves.size() >= 2)
            continue;
        const auto [t0, t1] = c.world->domain();
        for (int i = 1; i < 8; ++i) {
            const double t = t0 + (t1 - t0) * i / 8.0;
            if (faces[c.face_a].region.state(c.pcurve_a->point_at(t)) == 1 && faces[c.face_b].region.state(c.pcurve_b->point_at(t)) == 1) {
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
    for (int e : face.edges)
        for (const Pave& p : edges[e].paves)
            result.push_back(real(p.vertex));
    return result;
}

bool DS::face_bounded(int f, int b) const {
    const std::vector<int>& fe = faces[f].edges;
    const auto on_edge = [&](int k) { return blocks[k].edge >= 0 && std::find(fe.begin(), fe.end(), blocks[k].edge) != fe.end(); };
    if (blocks[b].common < 0)
        return on_edge(b);
    const std::vector<int>& cb = commons[blocks[b].common].blocks;
    return std::any_of(cb.begin(), cb.end(), on_edge);
}

bool DS::face_has(int f, int b) const {
    if (face_bounded(f, b))
        return true;
    const int img = image(b);
    for (const std::vector<int>* list : {&faces[f].in_blocks, &faces[f].sc_blocks})
        for (int y : *list)
            if (image(y) == img)
                return true;
    return false;
}

namespace {

/// The pcurve through preimages, a step between them halved while what the points give in its middle lies farther than 1e-7 from the preimage there, as beside a pole, where the angle turns within a hair of the edge; 1024 steps at most: what is left of a deviation goes into the edge's tolerance. sample(t, neighbour) is the preimage at t on the turn of a neighbour's.
template <class Sample>
NurbsCurve fitted(std::vector<Point> points, double t0, double t1, const Surface& surface, const Sample& sample) {
    std::vector<double> steps;
    for (size_t i = 0; i < points.size(); ++i)
        steps.push_back(static_cast<double>(i));
    for (int round = 0;; ++round) {
        NurbsCurve uv = NurbsCurve::create_interpolated(points, steps, false, CurveInterpStyle::Rhino);
        const size_t n = points.size() - 1;
        if (round < 0) {
            uv.set_domain(t0, t1);
            return uv;
        }
        std::vector<Point> middle;
        std::vector<bool> off;
        for (size_t i = 0; i < n; ++i) {
            const double s = 0.5 * (steps[i] + steps[i + 1]);
            middle.push_back(sample(t0 + (t1 - t0) * s / steps.back(), points[i]));
            const Point guess = uv.point_at(s);
            off.push_back(surface.point_at(middle[i][0], middle[i][1]).distance(surface.point_at(guess[0], guess[1])) > 1e-7);
        }
        // The last time all are halved: the curve comes out finer than it was found good.
        const bool last = n >= 512 || round == 24 || std::find(off.begin(), off.end(), true) == off.end();
        std::vector<Point> finer{points[0]};
        std::vector<double> finer_steps{steps[0]};
        for (size_t i = 0; i < n; ++i) {
            if (last || off[i])
                finer.push_back(middle[i]), finer_steps.push_back(0.5 * (steps[i] + steps[i + 1]));
            finer.push_back(points[i + 1]), finer_steps.push_back(steps[i + 1]);
        }
        points = std::move(finer);
        steps = std::move(finer_steps);
        if (last)
            round = -2;
    }
}

/// The pcurve on an analytic surface, or of an analytic curve on a freeform one
Curve project_true(const Curve& curve, double t0, double t1, const Surface& surface) {
    const int n = 16;
    const std::array<double, 2> period = surface_period(surface);
    const bool turned = surface.kind() >= Surface::Kind::Cone && surface.kind() <= Surface::Kind::Revolution;
    const auto preimage = [&](double t, bool& singular) {
        const auto [u, v] = surface.closest_parameters(curve.point_at(t));
        const std::vector<Vector> d = surface.evaluate(u, v, 1);
        singular = std::min(d[1].magnitude(), d[2].magnitude()) <= 1e-9 * std::max(d[1].magnitude(), d[2].magnitude()) || (turned && d[2].magnitude() <= 1e-7);
        return Point(u, v, 0);
    };
    // At a pole or an apex, and within 1e-7 of one (ProjLib_Sphere), the angle is the one the curve arrives at; elsewhere each sample is on the turn of its neighbour.
    const auto beside = [&](Point p, bool singular, const Point& neighbour) {
        for (int d = 0; d < 2; ++d)
            if (singular && d == 0)
                p[d] = neighbour[d];
            else if (period[d] > 0.0)
                p[d] -= std::round((p[d] - neighbour[d]) / period[d]) * period[d];
        return p;
    };
    std::vector<Point> points;
    std::vector<bool> singular;
    for (int i = 0; i <= n; ++i) {
        bool flat = false;
        points.push_back(preimage(t0 + (t1 - t0) * i / n, flat));
        singular.push_back(flat);
    }
    const int regular = static_cast<int>(std::find(singular.begin(), singular.end(), false) - singular.begin());
    for (int i = regular + 1; i <= n; ++i)
        points[i] = beside(points[i], singular[i], points[i - 1]);
    for (int i = std::min(regular, n) - 1; i >= 0; --i)
        points[i][0] = points[i + 1][0];
    double scale = 1.0, bend = 0.0;
    for (const Point& p : points)
        scale = std::max({scale, std::abs(p[0]), std::abs(p[1])});
    for (int i = 0; i <= n; ++i)
        for (int d = 0; d < 2; ++d)
            bend = std::max(bend, std::abs(points[0][d] + (points[n][d] - points[0][d]) * i / n - points[i][d]));
    if (bend <= 1e-12 * scale && points[0].distance(points[n]) > 1e-12 * scale)
        return Curve2d::line(points[0][0], points[0][1], points[n][0], points[n][1]);
    const bool conic = curve.kind() == Curve::Kind::Circle || curve.kind() == Curve::Kind::Ellipse;
    if (surface.kind() == Surface::Kind::Plane && conic && t0 < t1 && std::abs(curve.z().dot(surface.z())) >= 1.0 - 1e-14) {
        const auto [u, v] = surface.closest_parameters(curve.origin());
        const Vector x(curve.x().dot(surface.x()), curve.x().dot(surface.y()), 0), y(curve.y().dot(surface.x()), curve.y().dot(surface.y()), 0);
        return curve.kind() == Curve::Kind::Circle ? Curve::circle(Point(u, v, 0), x, y, curve.radius(), t0, t1) : Curve::ellipse(Point(u, v, 0), x, y, curve.radius(), curve.minor(), t0, t1);
    }
    return fitted(points, t0, t1, surface, [&](double t, const Point& neighbour) {
        bool flat = false;
        const Point p = preimage(t, flat);
        return beside(p, flat, neighbour);
    });
}

}

/// The X direction gp_Ax2 gets from a main direction alone (DirToAx2)
static Vector canonical(const Vector& d) {
    const double x = d[0], y = d[1], z = d[2], ax = std::abs(x), ay = std::abs(y), az = std::abs(z);
    Vector r = ax == 0.0 || (ax < ay && ax < az) ? Vector(0, -z, y) : ay == 0.0 || (ay < ax && ay < az) ? Vector(-z, 0, x) : Vector(-y, x, 0);
    r.normalize_self();
    return r;
}

bool conic_origin(const Point& o, Vector n, int kind, const Point& c, const Vector& axis, double size, const Point& fallback, Point& origin) {
    n.normalize_self();
    Vector x;
    Point center;
    double radius = 0.0;
    if (kind == 2) {
        const double d = Vector(c[0] - o[0], c[1] - o[1], c[2] - o[2]).dot(n);
        center = Point(c[0] - n[0] * d, c[1] - n[1] * d, c[2] - n[2] * d);
        radius = std::sqrt(std::max(size * size - d * d, 0.0));
        x = canonical(n);
    } else if (kind == 3 || kind == 4) {
        const double cosine = axis.dot(n);
        if (std::abs(cosine) < 1e-9)
            return false;
        const double k = Vector(o[0] - c[0], o[1] - c[1], o[2] - c[2]).dot(n) / cosine;
        center = Point(c[0] + axis[0] * k, c[1] + axis[1] * k, c[2] + axis[2] * k);
        if (axis.cross(n).magnitude() < 1e-9) {
            radius = center.distance(fallback);
            x = canonical(axis);
        } else if (kind == 3) {
            radius = size / std::abs(cosine);
            x = axis - n * cosine;
            x.normalize_self();
        } else
            return false;
    } else
        return false;
    origin = Point(center[0] + x[0] * radius, center[1] + x[1] * radius, center[2] + x[2] * radius);
    return true;
}

bool affine_patch(const NurbsSurface& surface, Point& origin, Vector& a, Vector& b) {
    if (surface.degree(0) != 1 || surface.degree(1) != 1 || surface.cv_count(0) != 2 || surface.cv_count(1) != 2 || surface.is_rational())
        return false;
    origin = surface.get_cv(0, 0);
    const Point pu = surface.get_cv(1, 0), pv = surface.get_cv(0, 1), q = surface.get_cv(1, 1);
    a = Vector(pu[0] - origin[0], pu[1] - origin[1], pu[2] - origin[2]);
    b = Vector(pv[0] - origin[0], pv[1] - origin[1], pv[2] - origin[2]);
    const double gap = Point(origin[0] + a[0] + b[0], origin[1] + a[1] + b[1], origin[2] + a[2] + b[2]).distance(q);
    return gap <= 1e-12 * std::sqrt(a.dot(a) + b.dot(b)) && a.cross(b).magnitude() > 0;
}

Curve project(const Curve& whole, double t0, double t1, const Surface& form) {
    const bool flat = form.kind() == Surface::Kind::Plane;
    if (whole.kind() != Curve::Kind::Nurbs || (form.kind() != Surface::Kind::Nurbs && !flat))
        return project_true(whole, t0, t1, form);
    const NurbsCurve& curve = whole.nurbs();
    Point o = form.origin();
    Vector a = form.x(), b = form.y();
    if (flat || affine_patch(form.nurbs(), o, a, b)) {
        const double aa = a.dot(a), ab = a.dot(b), bb = b.dot(b), det = aa * bb - ab * ab;
        const auto [u0, u1] = flat ? std::pair{0.0, 1.0} : form.nurbs().domain(0);
        const auto [v0, v1] = flat ? std::pair{0.0, 1.0} : form.nurbs().domain(1);
        NurbsCurve uv = curve;
        if (std::min(t0, t1) > curve.domain_start() + 1e-12 * (curve.domain_end() - curve.domain_start()) || std::max(t0, t1) < curve.domain_end() - 1e-12 * (curve.domain_end() - curve.domain_start()))
            uv.trim(std::max(std::min(t0, t1), curve.domain_start()), std::min(std::max(t0, t1), curve.domain_end()));
        if (t0 > t1)
            uv.reverse();
        for (int i = 0; i < uv.cv_count(); ++i) {
            const Point p = uv.get_cv(i);
            const Vector r(p[0] - o[0], p[1] - o[1], p[2] - o[2]);
            const double x = (bb * r.dot(a) - ab * r.dot(b)) / det, y = (aa * r.dot(b) - ab * r.dot(a)) / det, w = uv.weight(i);
            uv.set_cv_4d(i, (u0 + x * (u1 - u0)) * w, (v0 + y * (v1 - v0)) * w, 0, w);
        }
        return uv;
    }
    const NurbsSurface& surface = form.nurbs();
    std::vector<Point> points;
    const std::array<double, 2> period = surface_period(surface);
    const auto preimage = [&](double t, const Point* neighbour) {
        const auto [u, v] = surface.closest_parameters(curve.point_at(t));
        Point uv(u, v, 0);
        for (int d = 0; d < 2 && neighbour; ++d)
            if (period[d] > 0.0)
                uv[d] -= std::round((uv[d] - (*neighbour)[d]) / period[d]) * period[d];
        return uv;
    };
    const int n = 16;
    for (int i = 0; i <= n; ++i)
        points.push_back(preimage(t0 + (t1 - t0) * i / n, points.empty() ? nullptr : &points.back()));
    return fitted(points, t0, t1, form, [&](double t, const Point& neighbour) { return preimage(t, &neighbour); });
}

Span ranged(const std::shared_ptr<const Curve>& pcurve, std::pair<double, double> domain, double t0, double t1) {
    const auto [p0, p1] = pcurve->domain();
    const auto map = [&](double t) { return p0 + (t - domain.first) / (domain.second - domain.first) * (p1 - p0); };
    return {pcurve, map(t0), map(t1), {}};
}

Span borrowed(const Curve& curve, double t0, double t1) {
    return {std::shared_ptr<const Curve>(std::shared_ptr<const Curve>(), &curve), t0, t1, {}};
}

Span pcurve_span(const BRep& brep, int edge, int face, BRepOrientation orientation) {
    const BRepCurveOnSurface* use = brep.find_pcurve(edge, brep.m_faces[face].surface_index);
    if (!use)
        return {};
    const auto [t0, t1] = brep.pcurve_range(*use, use->use_second(orientation));
    return borrowed(brep.m_curves_2d[use->index_for(orientation)], t0, t1);
}

Span edge_span(const BRep& brep, int edge) {
    const auto [t0, t1] = brep.edge_range(edge);
    return borrowed(brep.m_curves_3d[brep.m_edges[edge].curve_3d_index], t0, t1);
}

Span owned(Curve curve) {
    const auto shared = std::make_shared<const Curve>(std::move(curve));
    return {shared, shared->domain().first, shared->domain().second, {}};
}

Point Span::at(double s) const {
    const auto [lo, hi] = curve->domain();
    const double t = t0 + s * (t1 - t0);
    Point p = curve->point_at(curve->kind() == Curve::Kind::Nurbs ? std::clamp(t, lo, hi) : t);
    p[0] += shift[0];
    p[1] += shift[1];
    return p;
}

Curve Span::copy() const {
    const auto [d0, d1] = curve->domain();
    const double lo = std::max(std::min(t0, t1), d0), hi = std::min(std::max(t0, t1), d1);
    if (curve->kind() != Curve::Kind::Nurbs) {
        Curve2d piece(*curve);
        piece.set_domain(std::min(t0, t1), std::max(t0, t1));
        if (t0 > t1)
            piece.reverse();
        return shift[0] != 0.0 || shift[1] != 0.0 ? piece.shifted(shift[0], shift[1]) : piece;
    }
    NurbsCurve piece = curve->nurbs();
    const double snap = 1e-12 * std::max(1.0, std::abs(d1 - d0));
    if (lo > d0 + snap || hi < d1 - snap)
        piece.trim(lo, hi);
    if (t0 > t1)
        piece.reverse();
    if (shift[0] != 0.0 || shift[1] != 0.0)
        for (int i = 0; i < piece.cv_count(); ++i) {
            double x, y, z, w;
            piece.get_cv_4d(i, x, y, z, w);
            piece.set_cv_4d(i, x + shift[0] * w, y + shift[1] * w, z, w);
        }
    return piece;
}

std::array<double, 2> surface_period(const Surface& s) {
    if (s.kind() == Surface::Kind::Nurbs)
        return surface_period(s.nurbs());
    std::array<double, 2> p{s.period(0), s.period(1)};
    if (s.kind() == Surface::Kind::Extrusion && p[0] == 0.0 && s.profile().kind() == Curve::Kind::Nurbs)
        p[0] = surface_period(s.nurbs())[0];
    if (s.kind() == Surface::Kind::Revolution && p[1] == 0.0 && s.profile().kind() == Curve::Kind::Nurbs)
        p[1] = surface_period(s.nurbs())[1];
    return p;
}

Span DS::edge_pcurve(const Edge& e, int local_face, BRepOrientation orientation, double t0, double t1) const {
    const Span whole = pcurve_span(brep(e.operand), e.local, local_face, orientation);
    const auto map = [&](double t) { return whole.t0 + (t - e.t0) / (e.t1 - e.t0) * (whole.t1 - whole.t0); };
    return {whole.curve, map(t0), map(t1), {}};
}

bool nurbs_spans_overlap(const NurbsCurve& na, const NurbsCurve& nb, double gap) {
    const int oa = na.order(), ca = na.cv_count(), ob = nb.order(), cb = nb.cv_count();
    if (oa < 2 || ca < oa || ob < 2 || cb < ob)
        return true;
    for (int i = 0; i < ca; ++i)
        if (!(na.weight(i) > 0.0))
            return true;
    for (int i = 0; i < cb; ++i)
        if (!(nb.weight(i) > 0.0))
            return true;
    const auto make_boxes = [](const NurbsCurve& nc, double pad, Box& total, std::vector<Box>& spans) {
        const int ord = nc.order(), n = nc.cv_count(), ns = n - ord + 1;
        spans.resize(ns);
        for (int i = 0; i < n; ++i) {
            const Point p = nc.get_cv(i);
            total.add(p, pad);
            const int s0 = std::max(0, i - ord + 1), s1 = std::min(ns - 1, i);
            for (int s = s0; s <= s1; ++s)
                spans[s].add(p, pad);
        }
    };
    Box ta, tb;
    std::vector<Box> sa, sb;
    make_boxes(na, gap, ta, sa);
    make_boxes(nb, 0.0, tb, sb);
    if (!ta.overlaps(tb))
        return false;
    for (const Box& xa : sa)
        for (const Box& xb : sb)
            if (xa.overlaps(xb))
                return true;
    return false;
}

bool analytic_surface_box(const Surface& s, const std::array<double, 4>& uv_box, double grow, Box& out) {
    const auto kind = s.kind();
    if (kind != Surface::Kind::Plane && kind != Surface::Kind::Cylinder && kind != Surface::Kind::Cone && kind != Surface::Kind::Sphere && kind != Surface::Kind::Torus)
        return false;
    constexpr double two_pi = 6.28318530717958647692;
    const std::array<double, 2> lo{uv_box[0], uv_box[2]}, hi{uv_box[1], uv_box[3]};
    if (kind == Surface::Kind::Plane) {
        for (double u : {lo[0], hi[0]})
            for (double v : {lo[1], hi[1]})
                out.add(s.point_at(u, v), grow);
        return true;
    }
    std::vector<double> us = {lo[0], hi[0]};
    const Vector sx = s.x(), sy = s.y(), sz = s.z();
    const auto add_angle = [&](std::vector<double>& list, double a, double b, double ang) {
        const double shifted = a + std::fmod(std::fmod(ang - a, two_pi) + two_pi, two_pi);
        if (shifted <= b)
            list.push_back(shifted);
    };
    for (int d = 0; d < 3; ++d)
        if (std::hypot(sx[d], sy[d]) > 1e-15) {
            const double ang = std::atan2(sy[d], sx[d]);
            add_angle(us, lo[0], hi[0], ang);
            add_angle(us, lo[0], hi[0], ang + 0.5 * two_pi);
        }
    if (kind == Surface::Kind::Cylinder || kind == Surface::Kind::Cone) {
        for (double u : us)
            for (double v : {lo[1], hi[1]})
                out.add(s.point_at(u, v), grow);
        return true;
    }
    std::array<double, 3> w_lo{1e300, 1e300, 1e300}, w_hi{-1e300, -1e300, -1e300};
    for (double u : us) {
        const Vector w = sx * std::cos(u) + sy * std::sin(u);
        for (int d = 0; d < 3; ++d)
            w_lo[d] = std::min(w_lo[d], w[d]), w_hi[d] = std::max(w_hi[d], w[d]);
    }
    const Point o = s.origin();
    const double major = kind == Surface::Kind::Torus ? s.radius() : 0.0;
    const double minor = kind == Surface::Kind::Torus ? s.minor() : s.radius();
    Point p_lo(1e300, 1e300, 1e300), p_hi(-1e300, -1e300, -1e300);
    for (int d = 0; d < 3; ++d)
        for (double c : {w_lo[d], w_hi[d]}) {
            std::vector<double> vs = {lo[1], hi[1]};
            if (std::hypot(c, sz[d]) > 1e-15) {
                const double ang = std::atan2(sz[d], c);
                add_angle(vs, lo[1], hi[1], ang);
                add_angle(vs, lo[1], hi[1], ang + 0.5 * two_pi);
            }
            for (double v : vs) {
                const double val = o[d] + major * c + minor * (c * std::cos(v) + sz[d] * std::sin(v));
                p_lo[d] = std::min(p_lo[d], val), p_hi[d] = std::max(p_hi[d], val);
            }
        }
    out.add(p_lo, grow);
    out.add(p_hi, grow);
    return true;
}

}
