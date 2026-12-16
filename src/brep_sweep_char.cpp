#include "brep_sweep_char.h"
#include "bop.h"
#include "bop_builder_solid.h"
#include "brep_make.h"
#include "brep_sew.h"
#include "brep_sweep.h"
#include "closest.h"
#include "nurbs_hermite.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <stdexcept>

namespace laika_cpp::brep_sweep::char_impl {
namespace {

constexpr BRepOrientation F = BRepOrientation::Forward, R = BRepOrientation::Reversed;
constexpr double TURN = 6.28318530717958647692;
using Q = std::array<double, 2>;

void require(bool ok, const char* why) {
    if (!ok)
        throw std::runtime_error(why);
}

double gap(const Q& a, const Q& b) { return std::hypot(a[0] - b[0], a[1] - b[1]); }

double area(const std::vector<Q>& loop) {
    double sum = 0.0;
    for (size_t i = 0; i < loop.size(); ++i) {
        const Q &p = loop[i], &q = loop[(i + 1) % loop.size()];
        sum += 0.5 * (p[0] * q[1] - q[0] * p[1]);
    }
    return sum;
}

bool within(const std::vector<Q>& loop, const Q& p) {
    bool in = false;
    for (size_t i = 0, j = loop.size() - 1; i < loop.size(); j = i++)
        if ((loop[i][1] > p[1]) != (loop[j][1] > p[1]) && p[0] < loop[i][0] + (loop[j][0] - loop[i][0]) * (p[1] - loop[i][1]) / (loop[j][1] - loop[i][1]))
            in = !in;
    return in;
}

double to_segment(const Q& p, const Q& a, const Q& b) {
    const double dx = b[0] - a[0], dy = b[1] - a[1], len = dx * dx + dy * dy;
    const double t = len > 0.0 ? std::clamp(((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / len, 0.0, 1.0) : 0.0;
    return gap(p, {a[0] + dx * t, a[1] + dy * t});
}

/// One use of an edge by a wire of the face: its pcurve's parameter where the edge starts and where it ends.
struct Use {
    int edge = -1;
    bool forward = true;
    const Curve2d* pc = nullptr;
    double p0 = 0.0, p1 = 0.0;
};

/// Where the contact meets the boundary: on a use at a part of the edge's length, or at a vertex the solid has.
struct Root {
    int use = -1;
    double s = 0.0;
    Q q{};
    int vertex = -1;
    bool taken = false;
};

/// The contact across the face from one root to another (or closed, from a point back to it), marched densely.
struct Branch {
    std::vector<Q> q;
    int from = -1, to = -1, edge = -1;
    std::vector<int> breaks;
};

/// A face that leads in part, in its parameters scaled to the unit square of its outline.
struct Cut {
    const BRep& b;
    const Surface& s;
    const std::function<Vector(const Point&)>& velocity;
    const std::function<double(const Point&)>* level;
    double out, vref, size;
    Q lo{1e300, 1e300}, scale{1.0, 1.0};
    std::vector<std::vector<Use>> wires;
    std::vector<Use> uses;
    std::vector<std::vector<Q>> outline;
    std::vector<Root> roots;
    std::vector<Branch> branches;
    std::array<std::vector<double>, 2> knots;

    Cut(const BRep& brep, int f, const std::function<Vector(const Point&)>& v, double reference, double extent, const std::function<double(const Point&)>* given = nullptr)
        : b(brep), s(brep.m_surfaces[brep.m_faces[f].surface_index]), velocity(v), level(given), out(brep.face_orientation(f) == F ? 1.0 : -1.0), vref(reference), size(extent) {
        const BRepFace& face = b.m_faces[f];
        for (const BRepRef& wr : face.wires) {
            wires.emplace_back();
            for (const BRepRef& r : b.wire_edges(wr)) {
                const BRepEdge& e = b.m_edges[r.index];
                const auto cs = std::find_if(e.pcurves.begin(), e.pcurves.end(), [&](const BRepCurveOnSurface& c) { return c.surface_index == face.surface_index; });
                require(cs != e.pcurves.end(), "An edge of the solid has no pcurve on its face");
                const bool second = r.orientation == R && cs->curve_2d_index_2 >= 0;
                const auto [p0, p1] = b.pcurve_range(*cs, second);
                wires.back().push_back({r.index, r.orientation == F, &b.m_curves_2d[second ? cs->curve_2d_index_2 : cs->curve_2d_index], p0, p1});
            }
        }
        Q hi{-1e300, -1e300};
        for (const auto& wire : wires)
            for (const Use& use : wire)
                for (int k = 0; k <= 32; ++k) {
                    const Point uv = use.pc->point_at(use.p0 + (use.p1 - use.p0) * k / 32.0);
                    for (int d = 0; d < 2; ++d)
                        lo[d] = std::min(lo[d], uv[d]), hi[d] = std::max(hi[d], uv[d]);
                }
        for (int d = 0; d < 2; ++d)
            scale[d] = hi[d] - lo[d] > 1e-12 ? hi[d] - lo[d] : 1.0;
        for (const auto& wire : wires) {
            outline.emplace_back();
            for (const Use& use : wire) {
                uses.push_back(use);
                for (int k = 0; k < 64; ++k)
                    outline.back().push_back(at(use, use.forward ? k / 64.0 : 1.0 - k / 64.0));
            }
            // The uses of a wire join end to start in the surface's parameters: no use lies a period off.
            for (size_t i = 0; i < wire.size(); ++i)
                require(gap(at(wire[i], wire[i].forward ? 1.0 : 0.0), at(wire[(i + 1) % wire.size()], wire[(i + 1) % wire.size()].forward ? 0.0 : 1.0)) < 1e-6,
                        "A wire of a face that leads in part does not close in the surface's parameters");
        }
        require(!outline.empty() && area(outline[0]) > 0.0, "The outline of a face that leads in part runs the wrong way round");
        const auto knot = [&](int d, double k) {
            const double at = (k - lo[d]) / scale[d];
            if (at > 1e-9 && at < 1.0 - 1e-9 && (knots[d].empty() || at > knots[d].back() + 1e-12))
                knots[d].push_back(at);
        };
        if (s.kind() == Surface::Kind::Nurbs) {
            const NurbsSurface n = s.nurbs();
            for (int d = 0; d < 2; ++d)
                for (int k = 0; k < n.nurbsknot_count(d); ++k)
                    knot(d, n.nurbsknot(d, k));
        } else if ((s.kind() == Surface::Kind::Extrusion || s.kind() == Surface::Kind::Revolution) && s.profile().kind() == Curve::Kind::Nurbs) {
            const NurbsCurve n = s.profile().nurbs();
            for (int k = 0; k < n.nurbsknot_count(); ++k)
                knot(s.kind() == Surface::Kind::Extrusion ? 0 : 1, n.nurbsknot(k));
        }
    }

    /// Mark where a branch crosses a knot line of its surface, with a point of the contact on the line: across it the contact's curvature jumps.
    void mark_breaks(Branch& br) const {
        std::vector<Q> q{br.q.front()};
        std::vector<bool> marked{false};
        for (size_t i = 0; i + 1 < br.q.size(); ++i) {
            const Q a = q.back();
            Q c = br.q[i + 1];
            const double reach = 0.25 * gap(a, c);
            std::vector<std::pair<double, Q>> found;
            for (int d = 0; d < 2; ++d)
                for (double k : knots[d]) {
                    if ((a[d] - k) * (c[d] - k) >= 0.0)
                        continue;
                    const double part = (k - a[d]) / (c[d] - a[d]);
                    Q x{a[0] + (c[0] - a[0]) * part, a[1] + (c[1] - a[1]) * part};
                    x[d] = k;
                    for (int it = 0; it < 30 && std::abs(g(x)) >= 1e-14; ++it) {
                        const double slope = gradient(x)[1 - d];
                        if (!(std::abs(slope) > 1e-9))
                            break;
                        x[1 - d] -= g(x) / slope;
                    }
                    if (std::abs(g(x)) < 1e-11 && to_segment(x, a, c) < 2.0 * reach)
                        found.push_back({part, x});
                }
            std::sort(found.begin(), found.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
            bool at_end = false;
            for (const auto& [part, x] : found) {
                if (at_end)
                    break;
                if (gap(x, q.back()) < reach) {
                    if (q.size() > 1 && !marked.back())
                        q.back() = x, marked.back() = true;
                } else if (gap(x, c) < reach) {
                    at_end = i + 2 < br.q.size();
                    if (at_end)
                        c = x;
                } else {
                    q.push_back(x);
                    marked.push_back(true);
                }
            }
            q.push_back(c);
            marked.push_back(at_end);
        }
        br.q = std::move(q);
        for (size_t i = 1; i + 1 < br.q.size(); ++i)
            if (marked[i])
                br.breaks.push_back((int)i);
    }

    Q at(const Use& use, double part) const {
        const Point uv = use.pc->point_at(use.p0 + (use.p1 - use.p0) * part);
        return {(uv[0] - lo[0]) / scale[0], (uv[1] - lo[1]) / scale[1]};
    }
    Point point(const Q& q) const { return s.point_at(lo[0] + q[0] * scale[0], lo[1] + q[1] * scale[1]); }
    Point uv(const Q& q) const { return Point(lo[0] + q[0] * scale[0], lo[1] + q[1] * scale[1], 0.0); }
    bool inside(const Q& q) const {
        bool in = false;
        for (const auto& loop : outline)
            in = in != within(loop, q);
        return in;
    }
    /// The outward normal's part along the velocity, over the largest speed of the solid. At an apex the normal is the one just beside it. Where the face is split along a level instead, the level there.
    double g(const Q& q) const {
        const double u = lo[0] + q[0] * scale[0], v = lo[1] + q[1] * scale[1];
        if (level)
            return (*level)(s.point_at(u, v));
        Vector n = s.normal_at(u, v);
        if (!(n.magnitude() > 0.5))
            n = s.normal_at(u, lo[1] + (q[1] + (q[1] < 0.5 ? 1e-7 : -1e-7)) * scale[1]);
        return out * n.dot(velocity(s.point_at(u, v))) / vref;
    }
    Q gradient(const Q& q) const {
        constexpr double d = 1e-6;
        Q grad{};
        for (int i = 0; i < 2; ++i) {
            Q a = q, c = q;
            const auto knot = std::find_if(knots[i].begin(), knots[i].end(), [&](double k) { return std::abs(q[i] - k) < d; });
            if (q[i] < d || q[i] > 1.0 - d || knot != knots[i].end()) {
                // From inside the outline's box, and from one side of a knot line, to the second order.
                const double side = knot != knots[i].end() ? (q[i] < *knot ? -d : d) : q[i] < 0.5 ? d : -d;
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
            const double value = g(q);
            if (std::abs(value) < 1e-14)
                return true;
            const Q grad = gradient(q);
            const double norm = grad[0] * grad[0] + grad[1] * grad[1];
            if (!(norm > 1e-20))
                return false;
            q[0] -= value * grad[0] / norm, q[1] -= value * grad[1] / norm;
        }
        return std::abs(g(q)) < 1e-11;
    }
    /// The way along the contact at a point of it, a unit vector in the scaled parameters.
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

    /// Which way the velocity crosses the contact at a point of it, as a cosine in the scaled parameters: positive from the side that trails into the side that leads, where what the contact sweeps leaves the solid; negative where it sinks into the solid.
    double crossing(const Q& q) const {
        constexpr double d = 1e-6;
        const Vector su = (point({q[0] + d, q[1]}) - point({q[0] - d, q[1]})) * (0.5 / d), sv = (point({q[0], q[1] + d}) - point({q[0], q[1] - d})) * (0.5 / d);
        const Vector v = velocity(point(q));
        const double uu = su.dot(su), uv = su.dot(sv), vv = sv.dot(sv), det = uu * vv - uv * uv;
        if (!(det > 1e-9 * uu * vv))
            return 0.0;
        const double a = (su.dot(v) * vv - sv.dot(v) * uv) / det, c = (uu * sv.dot(v) - uv * su.dot(v)) / det;
        const Q grad = gradient(q);
        const double norm = std::hypot(grad[0], grad[1]) * std::hypot(a, c);
        return norm > 0.0 ? (grad[0] * a + grad[1] * c) / norm : 0.0;
    }

    void add_root(int use, double part, const Q& q, int vertex) {
        for (const Root& r : roots)
            if (gap(r.q, q) < 1e-8)
                return;
        roots.push_back({use, part, q, vertex, false});
    }

    void find_roots() {
        constexpr int K = 49;
        constexpr double zero = 1e-9;
        for (int i = 0; i < (int)uses.size(); ++i) {
            const Use& use = uses[i];
            const BRepEdge& e = b.m_edges[use.edge];
            const auto value = [&](double part) { return g(at(use, part)); };
            const auto point_on = [&](double part) { return point(at(use, part)); };
            const double snap = std::max(10.0 * e.tolerance, 1e-7 * size);
            for (int end = 0; end < 2; ++end)
                if (std::abs(value(end)) < zero)
                    add_root(i, end, at(use, end), end ? e.end_vertex : e.start_vertex);
            int last = -1;
            double last_value = 0.0;
            for (int k = 0; k <= K; ++k) {
                const double f = value(double(k) / K);
                if (std::abs(f) < zero && (k == 0 || k == K))
                    continue;
                if (last >= 0 && (f > 0.0) != (last_value > 0.0)) {
                    double a = double(last) / K, c = double(k) / K, fa = last_value;
                    for (int it = 0; it < 80 && c - a > 1e-15; ++it) {
                        const double m = 0.5 * (a + c), fm = value(m);
                        if ((fm > 0.0) == (fa > 0.0) && fm != 0.0)
                            a = m, fa = fm;
                        else
                            c = m;
                    }
                    const double part = 0.5 * (a + c);
                    if (!e.degenerated && point_on(part).distance(point_on(0.0)) < snap)
                        add_root(i, 0.0, at(use, 0.0), e.start_vertex);
                    else if (!e.degenerated && point_on(part).distance(point_on(1.0)) < snap)
                        add_root(i, 1.0, at(use, 1.0), e.end_vertex);
                    else
                        add_root(i, part, at(use, part), -1);
                }
                last = k, last_value = f;
            }
        }
    }

    /// March the contact from a point of it one way until it meets a root (or, closed, comes back).
    bool march(const Q& start, Q tau, int from, Branch& branch) const {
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
            // The midpoint rule, then back onto the contact.
            Q mid{q[0] + 0.5 * h * tau[0], q[1] + 0.5 * h * tau[1]}, half;
            if (!along(mid, half))
                return false;
            if (half[0] * tau[0] + half[1] * tau[1] < 0.0)
                half = {-half[0], -half[1]};
            Q next{q[0] + h * half[0], q[1] + h * half[1]};
            if (!settle(next))
                return false;
            int hit = -1;
            double best = 0.25 * gap(q, next) + 1e-9;
            for (int r = 0; r < (int)roots.size(); ++r)
                if (r != from && !roots[r].taken && to_segment(roots[r].q, q, next) < best)
                    hit = r, best = to_segment(roots[r].q, q, next);
            if (hit >= 0) {
                if (gap(pts.back(), roots[hit].q) < 0.3 * h && pts.size() > 1)
                    pts.pop_back();
                pts.push_back(roots[hit].q);
                branch = {pts, from, hit, -1, {}};
                return true;
            }
            if (from < 0 && step > 2 && to_segment(start, q, next) < best) {
                if (gap(pts.back(), start) < 0.3 * h)
                    pts.pop_back();
                pts.push_back(start);
                branch = {pts, -1, -1, -1, {}};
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
        for (const Branch& br : branches)
            for (size_t i = 0; i + 1 < br.q.size(); ++i)
                if (to_segment(q, br.q[i], br.q[i + 1]) < reach)
                    return true;
        return false;
    }

    void trace() {
        find_roots();
        for (int r = 0; r < (int)roots.size(); ++r) {
            if (roots[r].taken)
                continue;
            Q tau;
            if (!along(roots[r].q, tau)) {
                require(roots[r].vertex >= 0, "The contact of a face with its motion has no direction where it meets the face's boundary");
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
                Branch branch;
                if (!march(roots[r].q, dir, r, branch)) {
                    require(roots[r].vertex >= 0, "The contact of a face with its motion could not be followed across the face");
                    continue;
                }
                roots[r].taken = roots[branch.to].taken = true;
                branches.push_back(std::move(branch));
                entered = true;
                break;
            }
            require(entered || roots[r].vertex >= 0, "The contact of a face with its motion does not enter the face from its boundary");
        }
        // A contact that closes inside the face: where the sign changes along a grid line away from every branch.
        constexpr int N = 48;
        for (int d = 0; d < 2; ++d)
            for (int i = 1; i < N; ++i)
                for (int j = 0; j < N; ++j) {
                    Q a, c;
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
                    Branch branch;
                    require(settle(a) && along(a, tau) && march(a, tau, -1, branch) && branch.to < 0, "A contact inside a face could not be followed back to its start");
                    branches.push_back(std::move(branch));
                }
        for (Branch& br : branches)
            mark_breaks(br);
    }
};

/// The curve through a branch and its pcurve, both over the length marched: a line where the branch is straight and runs evenly in the parameters, else quintics through points of the branch with their tangents and curvatures, a span halved while it lies farther off the surface than the target. Returns the largest distance between the curve and the surface under its pcurve.
double fitted(const Cut& cut, const Branch& branch, double target, Curve& world, Curve2d& pcurve) {
    const int n = (int)branch.q.size() - 1;
    std::vector<double> t(n + 1, 0.0);
    std::vector<Point> p(n + 1), w(n + 1);
    std::vector<Vector> dp(n + 1), dw(n + 1);
    // The unit tangent of the contact at a point of it, toward the branch's end, and the pcurve's speed there.
    const auto jet = [&](const Q& q, const Q& toward, Vector& tangent, Vector& rate) {
        Q tau;
        require(cut.along(q, tau), "The contact of a face with its motion has no direction");
        if (tau[0] * toward[0] + tau[1] * toward[1] < 0.0)
            tau = {-tau[0], -tau[1]};
        const Vector v = cut.speed(q, tau);
        const double len = v.magnitude();
        require(len > 1e-12, "The contact of a face with its motion stands still on the surface");
        tangent = v * (1.0 / len);
        rate = Vector(tau[0] * cut.scale[0] / len, tau[1] * cut.scale[1] / len, 0.0);
        return tau;
    };
    const auto toward = [&](int i) { return i < n ? Q{branch.q[i + 1][0] - branch.q[i][0], branch.q[i + 1][1] - branch.q[i][1]} : Q{branch.q[i][0] - branch.q[i - 1][0], branch.q[i][1] - branch.q[i - 1][1]}; };
    for (int i = 0; i <= n; ++i) {
        p[i] = cut.point(branch.q[i]);
        w[i] = cut.uv(branch.q[i]);
        jet(branch.q[i], toward(i), dp[i], dw[i]);
        // The arc between two points from its chord and the turn of its tangent.
        if (i > 0)
            t[i] = t[i - 1] + p[i].distance(p[i - 1]) * (1.0 + (dp[i] - dp[i - 1]).dot(dp[i] - dp[i - 1]) / 24.0);
    }
    const auto measured = [&](const Curve& c, const Curve2d& pc, int pieces) {
        double deviation = 0.0;
        for (int k = 0; k < 4 * pieces; ++k) {
            const double at = t[n] * (k + 0.5) / (4 * pieces);
            const Point on = pc.point_at(at);
            deviation = std::max(deviation, cut.s.point_at(on[0], on[1]).distance(c.point_at(at)));
        }
        return deviation;
    };
    bool straight = p[0].distance(p[n]) > 1e-9 * cut.size;
    for (int i = 0; i <= n && straight; ++i)
        straight = (dp[i] - dp[0]).magnitude() < 1e-9 && std::abs((w[i] - w[0]).cross(w[n] - w[0])[2]) < 1e-9 * w[0].distance(w[n]) * w[0].distance(w[n]);
    if (straight) {
        world = Curve::line(p[0], dp[0], 0.0, t[n]);
        const Vector rate = (w[n] - w[0]) * (1.0 / t[n]);
        pcurve = Curve2d(Curve::line(w[0], rate, 0.0, t[n]));
        if (std::abs(rate.magnitude() - 1.0) < 1e-12 && measured(world, pcurve, 8) <= target)
            return measured(world, pcurve, 8);
    }
    // The second derivatives, from the tangents a short way either side along the contact: at an end from two steps one way, and at a break each way on its own.
    std::vector<bool> stop(n + 1, false), known(n + 1, false);
    stop[0] = stop[n] = true;
    for (int i : branch.breaks)
        stop[i] = true;
    std::vector<std::array<Vector, 2>> ddp(n + 1), ddw(n + 1);
    const auto second = [&](int i) {
        if (known[i])
            return;
        known[i] = true;
        const Q way = toward(i), q = branch.q[i];
        Q tau;
        require(cut.along(q, tau), "The contact of a face with its motion has no direction");
        if (tau[0] * way[0] + tau[1] * way[1] < 0.0)
            tau = {-tau[0], -tau[1]};
        const auto beside = [&](double reach, Vector& tangent, Vector& rate) {
            Q at{q[0] + reach * tau[0], q[1] + reach * tau[1]};
            require(cut.settle(at), "The contact of a face with its motion could not be followed");
            jet(at, way, tangent, rate);
            return cut.point(at).distance(p[i]);
        };
        const double on = i < n ? 0.2 * gap(q, branch.q[i + 1]) : 0.0, back = i > 0 ? 0.2 * gap(q, branch.q[i - 1]) : 0.0;
        Vector ta, ra, tc, rc;
        if (!stop[i]) {
            const double reach = std::min(on, back), a = beside(-reach, ta, ra), c = beside(reach, tc, rc);
            ddp[i][0] = ddp[i][1] = (tc - ta) * (1.0 / (a + c)), ddw[i][0] = ddw[i][1] = (rc - ra) * (1.0 / (a + c));
            return;
        }
        for (int side = 0; side < 2; ++side) {
            const double reach = side ? on : -back;
            if (reach == 0.0)
                continue;
            const double a = beside(reach, ta, ra);
            beside(2.0 * reach, tc, rc);
            ddp[i][side] = (dp[i] * -3.0 + ta * 4.0 - tc) * ((side ? 1.0 : -1.0) / (2.0 * a)), ddw[i][side] = (dw[i] * -3.0 + ra * 4.0 - rc) * ((side ? 1.0 : -1.0) / (2.0 * a));
        }
    };
    // Spans between the ends and the breaks, each halved where it lies too far off the surface.
    std::vector<int> node;
    for (int i = 0, last = 0; i <= n; ++i) {
        if (!stop[i])
            continue;
        const int pieces = std::clamp(int(std::ceil(4.0 * (i - last) / n)), 1, std::max(1, i - last));
        for (int j = 1; j <= pieces && i > 0; ++j)
            node.push_back(last + int(std::llround(double(j) * (i - last) / pieces)));
        if (i == 0)
            node.push_back(0);
        last = i;
    }
    double deviation = 1e300;
    for (int round = 0; round < 16; ++round) {
        std::vector<nurbs_hermite::QuinticSpan> ws, ps;
        for (size_t k = 0; k + 1 < node.size(); ++k) {
            const int a = node[k], c = node[k + 1];
            second(a), second(c);
            ws.push_back({t[a], t[c], p[a], p[c], dp[a], dp[c], ddp[a][1], ddp[c][0]});
            ps.push_back({t[a], t[c], w[a], w[c], dw[a], dw[c], ddw[a][1], ddw[c][0]});
        }
        const NurbsCurve wn = nurbs_hermite::quintic(ws), pn = nurbs_hermite::quintic(ps);
        require(wn.is_valid() && pn.is_valid(), "The contact of a face with its motion could not be fitted");
        world = Curve(wn), pcurve = Curve2d(pn);
        deviation = 0.0;
        std::vector<int> finer{node[0]};
        for (size_t k = 0; k + 1 < node.size(); ++k) {
            double off = 0.0;
            for (double part : {0.1, 0.3, 0.5, 0.7, 0.9}) {
                const double at = t[node[k]] + (t[node[k + 1]] - t[node[k]]) * part;
                const Point on = pcurve.point_at(at);
                off = std::max(off, cut.s.point_at(on[0], on[1]).distance(world.point_at(at)));
            }
            deviation = std::max(deviation, off);
            if (off > target && node[k + 1] - node[k] > 1)
                finer.push_back((node[k] + node[k + 1]) / 2);
            finer.push_back(node[k + 1]);
        }
        if (deviation <= target || finer.size() == node.size())
            break;
        node = std::move(finer);
    }
    return deviation;
}

std::pair<double, double> lead(const BRep& b, int f, const Mesh& mesh, const std::function<Vector(const Point&)>& velocity, const std::function<double(const Point&)>* level = nullptr) {
    const Surface& s = b.m_surfaces[b.m_faces[f].surface_index];
    const double out = b.face_orientation(f) == F ? 1.0 : -1.0;
    const auto [points, triangles] = mesh.to_vertices_and_faces();
    double least = 1.0, most = -1.0;
    for (const auto& t : triangles) {
        Point p(0, 0, 0);
        for (size_t i : t)
            p = p + (points[i] - Point(0, 0, 0)) * (1.0 / t.size());
        const std::pair<double, double> uv = s.closest_parameters(p);
        const Vector v = level ? Vector(1, 0, 0) : velocity(s.point_at(uv.first, uv.second));
        if (v.magnitude() < 1e-12)
            continue;
        const double d = level ? (*level)(s.point_at(uv.first, uv.second)) : s.normal_at(uv.first, uv.second).dot(v) * out / v.magnitude();
        least = std::min(least, d);
        most = std::max(most, d);
    }
    // A level is read at the mesh's own points too: a long triangle's middle tells little of its ends.
    for (const Point& p : points)
        if (level)
            least = std::min(least, (*level)(p)), most = std::max(most, (*level)(p));
    return {least, most};
}

struct Half {
    int edge;
    BRepOrientation o;
    std::vector<Q> q;
    int a = -1, c = -1;
    double leave = 0.0, back = 0.0;
};

/// The solid with every face that a level changes sign on split along the level's zero (the contact with a motion where no level is given): `leading` takes the faces on its positive side.
BRep split(const BRep& given, const std::function<Vector(const Point&)>& velocity, const std::function<double(const Point&)>* level, std::vector<int>& leading, double tolerance, bool* sinks) {
    require(given.is_solid(), "A sweep of a solid needs a solid");
    constexpr double edge = 1e-6;
    const int nf = given.face_count(), ne = given.edge_count();
    // Each face on a surface of its own: of two faces a boolean left on one surface the second takes a copy, with the pcurves its uses read.
    BRep solid = given;
    std::vector<int> owners(solid.m_surfaces.size(), 0);
    for (BRepFace& f : solid.m_faces) {
        if (++owners[f.surface_index] == 1)
            continue;
        const int from = f.surface_index;
        f.surface_index = solid.add_surface(given.m_surfaces[from]);
        std::vector<std::array<int, 2>> seen; // edge, uses
        for (const BRepRef& wr : f.wires)
            for (const BRepRef& r : solid.wire_edges(wr)) {
                const auto it = std::find_if(seen.begin(), seen.end(), [&](const std::array<int, 2>& x) { return x[0] == r.index; });
                if (it != seen.end()) {
                    ++(*it)[1];
                    continue;
                }
                seen.push_back({r.index, r.orientation == R ? -1 : 1});
            }
        for (const BRepRef& wr : f.wires)
            for (const BRepRef& r : solid.wire_edges(wr)) {
                BRepEdge& e = solid.m_edges[r.index];
                if (std::any_of(e.pcurves.begin(), e.pcurves.end(), [&](const BRepCurveOnSurface& c) { return c.surface_index == f.surface_index; }))
                    continue;
                const auto cs = std::find_if(e.pcurves.begin(), e.pcurves.end(), [&](const BRepCurveOnSurface& c) { return c.surface_index == from; });
                require(cs != e.pcurves.end(), "An edge of the solid has no pcurve on its face");
                BRepCurveOnSurface own = *cs;
                own.surface_index = f.surface_index;
                const int uses = (*std::find_if(seen.begin(), seen.end(), [&](const std::array<int, 2>& x) { return x[0] == r.index; }))[1];
                if (uses == -1 && own.curve_2d_index_2 >= 0)
                    own.curve_2d_index = own.curve_2d_index_2, own.range = own.range_2;
                if (std::abs(uses) == 1)
                    own.curve_2d_index_2 = -1, own.range_2 = {0.0, 0.0};
                e.pcurves.push_back(own);
            }
    }
    const std::vector<Mesh> meshes = solid.face_meshes();
    Point low(1e300, 1e300, 1e300), high(-1e300, -1e300, -1e300);
    double vref = 0.0;
    for (const Mesh& mesh : meshes)
        for (const Point& p : mesh.to_vertices_and_faces().first) {
            for (int i = 0; i < 3; ++i)
                low[i] = std::min(low[i], p[i]), high[i] = std::max(high[i], p[i]);
            vref = std::max(vref, level ? 1.0 : velocity(p).magnitude());
        }
    const double size = low.distance(high);
    require(vref > 0.0 && size > 0.0, "The solid does not move");

    std::vector<std::unique_ptr<Cut>> cuts(nf);
    std::vector<bool> whole(nf, false);
    for (int f = 0; f < nf; ++f) {
        const auto [least, most] = lead(solid, f, meshes[f], velocity, level);
        if (least < -edge && most > edge) {
            cuts[f] = std::make_unique<Cut>(solid, f, velocity, vref, size, level);
            cuts[f]->trace();
            require(!cuts[f]->branches.empty(), "A face of the solid leads its motion in part, but no contact was found on it");
            for (const Branch& br : cuts[f]->branches)
                for (size_t i = 1; i + 1 < br.q.size() && sinks; ++i)
                    *sinks = *sinks || cuts[f]->crossing(br.q[i]) < -1e-6;
        } else
            whole[f] = most > edge && !(least <= edge && most < 1e-3);
    }

    BRep b;
    b.name = solid.name;
    b.m_surfaces = solid.m_surfaces;
    b.m_curves_3d = solid.m_curves_3d;
    b.m_curves_2d = solid.m_curves_2d;
    b.m_vertices = solid.m_vertices;

    // Where the contacts end on an edge, as parts of its length, each with the vertex made there.
    struct Split {
        double s;
        int vertex;
    };
    std::vector<std::vector<Split>> splits(ne);
    for (int f = 0; f < nf; ++f) {
        if (!cuts[f])
            continue;
        Cut& cut = *cuts[f];
        for (Root& root : cut.roots) {
            if (root.vertex >= 0 || !root.taken)
                continue;
            const int e = cut.uses[root.use].edge;
            const BRepEdge& ed = solid.m_edges[e];
            if (ed.degenerated) {
                root.vertex = ed.start_vertex;
                if (std::none_of(splits[e].begin(), splits[e].end(), [&](const Split& sp) { return std::abs(sp.s - root.s) < 1e-9; }))
                    splits[e].push_back({root.s, ed.start_vertex});
                continue;
            }
            const Curve& c = solid.m_curves_3d[ed.curve_3d_index];
            const auto [t0, t1] = solid.edge_range(e);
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
    // The pieces of each edge, along it.
    std::vector<std::vector<int>> pieces(ne);
    std::vector<std::vector<double>> bounds(ne);
    for (int e = 0; e < ne; ++e) {
        const BRepEdge& ed = solid.m_edges[e];
        std::sort(splits[e].begin(), splits[e].end(), [](const Split& x, const Split& y) { return x.s < y.s; });
        bounds[e].push_back(0.0);
        for (const Split& sp : splits[e])
            bounds[e].push_back(sp.s);
        bounds[e].push_back(1.0);
        const auto [t0, t1] = solid.edge_range(e);
        for (size_t k = 0; k + 1 < bounds[e].size(); ++k) {
            const double a = bounds[e][k], c = bounds[e][k + 1];
            const int va = k == 0 ? ed.start_vertex : splits[e][k - 1].vertex, vc = k + 2 == bounds[e].size() ? ed.end_vertex : splits[e][k].vertex;
            const bool cut_here = bounds[e].size() > 2;
            const int made = b.add_edge(ed.curve_3d_index, va, vc, ed.tolerance, cut_here && !ed.degenerated ? std::array<double, 2>{t0 + (t1 - t0) * a, t0 + (t1 - t0) * c} : ed.range);
            for (BRepCurveOnSurface cs : ed.pcurves) {
                if (cut_here) {
                    const auto [p0, p1] = solid.pcurve_range(cs, false);
                    cs.range = {p0 + (p1 - p0) * a, p0 + (p1 - p0) * c};
                    if (cs.curve_2d_index_2 >= 0) {
                        const auto [r0, r1] = solid.pcurve_range(cs, true);
                        cs.range_2 = {r0 + (r1 - r0) * a, r0 + (r1 - r0) * c};
                    }
                }
                b.m_edges[made].pcurves.push_back(cs);
            }
            pieces[e].push_back(made);
        }
    }

    std::vector<std::vector<BRepRef>> made_faces(nf);
    std::vector<std::pair<int, int>> used; // edge, surface
    const auto chain = [&](const BRepRef& r) {
        std::vector<BRepRef> refs;
        for (int piece : pieces[r.index])
            refs.push_back({piece, r.orientation});
        if (r.orientation == R)
            std::reverse(refs.begin(), refs.end());
        return refs;
    };
    leading.clear();
    for (int f = 0; f < nf; ++f) {
        const BRepFace& face = solid.m_faces[f];
        const BRepOrientation fo = BRepOrientation::Forward;
        if (!cuts[f]) {
            std::vector<BRepRef> wires;
            for (const BRepRef& wr : face.wires) {
                std::vector<BRepRef> refs;
                for (const BRepRef& r : solid.m_wires[wr.index].edges) {
                    const std::vector<BRepRef> part = chain(r);
                    refs.insert(refs.end(), part.begin(), part.end());
                    for (const BRepRef& x : part)
                        used.push_back({x.index, face.surface_index});
                }
                wires.push_back({b.add_wire(refs), wr.orientation});
            }
            const int made = b.add_face(face.surface_index, wires, face.tolerance);
            b.m_faces[made].facecolor = face.facecolor;
            made_faces[f].push_back({made, fo});
            if (whole[f])
                leading.push_back(made);
            continue;
        }
        Cut& cut = *cuts[f];
        std::vector<Half> halves;
        std::vector<Q> nodes;
        const auto node = [&](const Q& q) {
            for (size_t i = 0; i < nodes.size(); ++i)
                if (gap(nodes[i], q) < 1e-7)
                    return (int)i;
            nodes.push_back(q);
            return (int)nodes.size() - 1;
        };
        const auto finish = [&](Half h) {
            h.a = node(h.q.front()), h.c = node(h.q.back());
            h.leave = std::atan2(h.q[1][1] - h.q[0][1], h.q[1][0] - h.q[0][0]);
            const size_t m = h.q.size() - 1;
            h.back = std::atan2(h.q[m - 1][1] - h.q[m][1], h.q[m - 1][0] - h.q[m][0]);
            halves.push_back(std::move(h));
        };
        for (const Use& use : cut.uses) {
            const int e = use.edge;
            for (size_t i = 0; i < pieces[e].size(); ++i) {
                const size_t k = use.forward ? i : pieces[e].size() - 1 - i;
                const double a = use.forward ? bounds[e][k] : bounds[e][k + 1], c = use.forward ? bounds[e][k + 1] : bounds[e][k];
                Half h{pieces[e][k], use.forward ? F : R, {}};
                const int m = std::max(4, int(std::ceil(96.0 * std::abs(c - a))));
                h.q.push_back(cut.at(use, a));
                h.q.push_back(cut.at(use, a + (c - a) * 1e-3));
                for (int j = 1; j < m; ++j)
                    h.q.push_back(cut.at(use, a + (c - a) * j / m));
                h.q.push_back(cut.at(use, c - (c - a) * 1e-3));
                h.q.push_back(cut.at(use, c));
                finish(std::move(h));
            }
        }
        for (Branch& br : cut.branches) {
            Curve world;
            Curve2d pcurve;
            const double deviation = fitted(cut, br, std::max(0.5 * tolerance, 5e-9 * size), world, pcurve);
            const int c2 = b.add_curve_2d(pcurve);
            int va, vc;
            if (br.from < 0)
                va = vc = b.add_vertex(world.point_at(world.domain().first), tolerance);
            else
                va = cut.roots[br.from].vertex, vc = cut.roots[br.to].vertex;
            for (int v : {va, vc}) {
                const Point at = v == va ? world.point_at(world.domain().first) : world.point_at(world.domain().second);
                b.m_vertices[v].tolerance = std::max(b.m_vertices[v].tolerance, 2.0 * at.distance(b.m_vertices[v].point));
            }
            br.edge = b.add_edge(b.add_curve_3d(world), va, vc, std::max(tolerance, 2.0 * deviation));
            finish({br.edge, F, br.q});
            finish({br.edge, R, std::vector<Q>(br.q.rbegin(), br.q.rend())});
            halves.back().a = halves[halves.size() - 2].c, halves.back().c = halves[halves.size() - 2].a;
            b.add_pcurve(br.edge, -1 - f, c2);
        }
        // Loops with the face on their left: at each node the next use is the first clockwise from the way back.
        std::vector<bool> taken(halves.size(), false);
        std::vector<std::vector<int>> loops;
        for (size_t start = 0; start < halves.size(); ++start) {
            if (taken[start])
                continue;
            std::vector<int> loop;
            size_t cur = start;
            do {
                require(!taken[cur] && loop.size() <= halves.size(), "The pieces of a face split along its contact do not close into loops");
                taken[cur] = true;
                loop.push_back((int)cur);
                int next = -1;
                double best = 1e300;
                for (size_t h = 0; h < halves.size(); ++h) {
                    if (halves[h].a != halves[cur].c)
                        continue;
                    double turn = std::fmod(halves[cur].back - halves[h].leave + 2.0 * TURN, TURN);
                    if (turn < 1e-9)
                        turn += TURN;
                    if (turn < best)
                        best = turn, next = (int)h;
                }
                require(next >= 0, "A piece of a face split along its contact leads nowhere");
                cur = next;
            } while (cur != start);
            loops.push_back(std::move(loop));
        }
        std::vector<std::vector<Q>> polygons;
        std::vector<double> areas;
        for (const auto& loop : loops) {
            polygons.emplace_back();
            for (int h : loop)
                polygons.back().insert(polygons.back().end(), halves[h].q.begin(), halves[h].q.end() - 1);
            areas.push_back(area(polygons.back()));
        }
        std::vector<int> outer(loops.size(), -1);
        for (size_t l = 0; l < loops.size(); ++l) {
            if (areas[l] > 0.0)
                continue;
            for (size_t o = 0; o < loops.size(); ++o)
                if (areas[o] > 0.0 && within(polygons[o], polygons[l][0]) && (outer[l] < 0 || areas[o] < areas[outer[l]]))
                    outer[l] = (int)o;
            require(outer[l] >= 0, "A hole of a face split along its contact lies in no piece of it");
        }
        bool first = true;
        for (size_t o = 0; o < loops.size(); ++o) {
            if (areas[o] <= 0.0)
                continue;
            // Which way the piece looks: the sign of the lead at the grid points inside it, which must agree.
            constexpr int N = 64;
            double most = 0.0, least = 0.0;
            for (int i = 0; i < N; ++i)
                for (int j = 0; j < N; ++j) {
                    const Q q{(i + 0.5) / N, (j + 0.5) / N};
                    bool in = within(polygons[o], q);
                    for (size_t l = 0; l < loops.size() && in; ++l)
                        in = !(outer[l] == (int)o && within(polygons[l], q));
                    if (!in)
                        continue;
                    const double value = cut.g(q);
                    most = std::max(most, value), least = std::min(least, value);
                }
            require(most > 0.0 || least < 0.0, "A piece of a face split along its contact is too thin to tell which way it looks");
            require(std::min(most, -least) < 1e-3 * std::max(most, -least) + 1e-5, "A face split along its contact still leads its motion in part");
            const int si = first ? face.surface_index : b.add_surface(solid.m_surfaces[face.surface_index]);
            first = false;
            std::vector<BRepRef> wires;
            for (size_t l = 0; l < loops.size(); ++l) {
                if (l != o && outer[l] != (int)o)
                    continue;
                std::vector<BRepRef> refs;
                for (int h : loops[l]) {
                    refs.push_back({halves[h].edge, halves[h].o});
                    BRepEdge& ed = b.m_edges[halves[h].edge];
                    const int from = std::any_of(ed.pcurves.begin(), ed.pcurves.end(), [&](const BRepCurveOnSurface& c) { return c.surface_index == -1 - f; }) ? -1 - f : face.surface_index;
                    if (std::none_of(ed.pcurves.begin(), ed.pcurves.end(), [&](const BRepCurveOnSurface& c) { return c.surface_index == si; })) {
                        BRepCurveOnSurface cs = *std::find_if(ed.pcurves.begin(), ed.pcurves.end(), [&](const BRepCurveOnSurface& c) { return c.surface_index == from; });
                        cs.surface_index = si;
                        ed.pcurves.push_back(cs);
                    }
                    used.push_back({halves[h].edge, si});
                }
                const BRepRef wire{b.add_wire(refs), F};
                if (l == o)
                    wires.insert(wires.begin(), wire);
                else
                    wires.push_back(wire);
            }
            const int made = b.add_face(si, wires, face.tolerance);
            made_faces[f].push_back({made, fo});
            if (most > -least)
                leading.push_back(made);
        }
    }
    std::sort(used.begin(), used.end());
    for (int e = 0; e < b.edge_count(); ++e)
        std::erase_if(b.m_edges[e].pcurves, [&](const BRepCurveOnSurface& c) { return !std::binary_search(used.begin(), used.end(), std::pair<int, int>(e, c.surface_index)); });

    std::vector<int> shell_of(solid.shell_count());
    for (int s = 0; s < solid.shell_count(); ++s) {
        std::vector<BRepRef> refs;
        for (const BRepRef& r : solid.m_shells[s].faces)
            for (const BRepRef& made : made_faces[r.index])
                refs.push_back({made.index, r.orientation});
        shell_of[s] = b.add_shell(refs);
    }
    for (const BRepSolid& sd : solid.m_solids) {
        std::vector<BRepRef> refs;
        for (const BRepRef& r : sd.shells)
            refs.push_back({shell_of[r.index], r.orientation});
        b.add_solid(refs);
    }
    brep_make::checked(b, "The solid split along its contact with the motion");
    return b;
}

}

BRep split_along_contact(const BRep& given, const std::function<Vector(const Point&)>& velocity, std::vector<int>& leading, double tolerance = 1e-7, bool* sinks = nullptr) {
    return split(given, velocity, nullptr, leading, tolerance, sinks);
}

bool curved_contact(const BRep& solid, const std::function<Vector(const Point&)>& velocity) {
    constexpr double edge = 1e-6;
    const std::vector<Mesh> meshes = solid.face_meshes();
    Point low(1e300, 1e300, 1e300), high(-1e300, -1e300, -1e300);
    double vref = 0.0;
    for (const Mesh& mesh : meshes)
        for (const Point& p : mesh.to_vertices_and_faces().first) {
            for (int i = 0; i < 3; ++i)
                low[i] = std::min(low[i], p[i]), high[i] = std::max(high[i], p[i]);
            vref = std::max(vref, velocity(p).magnitude());
        }
    const double size = low.distance(high);
    if (!(vref > 0.0 && size > 0.0))
        return false;
    for (int f = 0; f < solid.face_count(); ++f) {
        const auto [least, most] = lead(solid, f, meshes[f], velocity);
        if (least >= -edge || most <= edge)
            continue;
        try {
            Cut cut(solid, f, velocity, vref, size);
            cut.trace();
            for (const Branch& br : cut.branches) {
                // Off the plane through its start, its middle and the point farthest from their line.
                const Point a = cut.point(br.q.front()), m = cut.point(br.q[br.q.size() / 2]);
                Vector normal(0, 0, 0);
                for (const Q& q : br.q)
                    if ((m - a).cross(cut.point(q) - a).magnitude() > normal.magnitude())
                        normal = (m - a).cross(cut.point(q) - a);
                if (normal.magnitude() < 1e-9 * size * size)
                    continue;
                for (const Q& q : br.q)
                    if (std::abs((cut.point(q) - a).dot(normal.normalized())) > 1e-7 * size)
                        return true;
            }
        } catch (const std::runtime_error&) {
            // No contact followed is no curved contact known: the sweep goes the way it went before.
        }
    }
    return false;
}

namespace {

/// Where the motion of one velocity field has carried things after a time.
Xform motion(const std::function<Vector(const Point&)>& velocity, double t) {
    const Point zero(0, 0, 0);
    const Vector b = velocity(zero), dx = velocity(Point(1, 0, 0)) - b, dy = velocity(Point(0, 1, 0)) - b, w(dy[2], -dx[2], dx[1]);
    const double rate = w.magnitude();
    if (rate <= 1e-14)
        return Xform::translation(b[0] * t, b[1] * t, b[2] * t);
    const Vector k = w * (1.0 / rate), on = w.cross(b) * (1.0 / (rate * rate)), up = on + k * (b.dot(k) * t);
    return Xform::translation(up[0], up[1], up[2]) * (Xform::rotation(k, rate * t) * Xform::translation(-on[0], -on[1], -on[2]));
}

/// Whether a point of the sheets that lead, carried on by the motion, comes back into the solid: there the sheets sweep a place twice, and the shell of what they sweep passes through itself. Read off the solid's mesh, a point counted inside it when deeper than the mesh may lie off the faces.
bool sweeps_twice(const BRep& solid, const BRep& piece, const std::vector<int>& leading, const std::function<Vector(const Point&)>& velocity, double extent) {
    const Mesh& mesh = solid.mesh();
    Point low(1e300, 1e300, 1e300), high(-1e300, -1e300, -1e300);
    for (const Point& p : mesh.to_vertices_and_faces().first)
        for (int i = 0; i < 3; ++i)
            low[i] = std::min(low[i], p[i]), high[i] = std::max(high[i], p[i]);
    const double size = low.distance(high), depth = 6e-3 * size;
    std::vector<Point> points;
    const std::vector<Mesh> meshes = piece.face_meshes();
    for (int f : leading)
        for (const Point& p : meshes[f].to_vertices_and_faces().first)
            points.push_back(p);
    double fastest = 0.0;
    for (const Point& p : points)
        fastest = std::max(fastest, velocity(p).magnitude());
    if (!(fastest > 0.0))
        return false;
    const int steps = std::clamp(int(std::ceil(extent * fastest / (0.02 * size))), 1, 100000);
    const size_t stride = std::max<size_t>(1, points.size() * size_t(steps) / 4000000);
    std::vector<Xform> carried;
    for (int j = 1; j <= steps; ++j)
        carried.push_back(motion(velocity, extent * j / steps));
    for (size_t i = 0; i < points.size(); i += stride)
        for (const Xform& on : carried) {
            const Point x = on.transform_point(points[i]);
            bool boxed = true;
            for (int d = 0; d < 3; ++d)
                boxed = boxed && x[d] > low[d] + depth && x[d] < high[d] - depth;
            if (boxed && bop::winding(mesh, x) > 0.5 && std::get<2>(Closest::mesh_point(mesh, x)) > depth)
                return true;
        }
    return false;
}

}

BRep through_contact(const BRep& solid, const std::function<Vector(const Point&)>& velocity, const std::function<BRep(const BRep&, double)>& sweep, double extent, double tolerance, int spans) {
    require(extent > 0.0 && spans > 0, "A sweep along a contact needs how far the motion goes");
    std::vector<int> leading;
    bool sinks = false;
    const BRep piece = split_along_contact(solid, velocity, leading, tolerance, &sinks);
    require(!sinks, "What a contact of the solid with its motion sweeps sinks into the solid");
    std::vector<bool> leads(piece.face_count(), false);
    for (int f : leading)
        leads[f] = true;
    std::vector<std::vector<int>> by_edge(piece.edge_count());
    const auto each_edge = [&](int f, const std::function<void(int)>& visit) {
        for (const BRepRef& wr : piece.m_faces[f].wires)
            for (const BRepRef& er : piece.m_wires[wr.index].edges)
                if (!piece.m_edges[er.index].degenerated)
                    visit(er.index);
    };
    for (int f : leading)
        each_edge(f, [&](int e) { by_edge[e].push_back(f); });
    // A sharp edge between a face that leads and one that trails sweeps into the solid where the edge is concave.
    Point low(1e300, 1e300, 1e300), high(-1e300, -1e300, -1e300);
    for (const BRepVertex& v : piece.m_vertices)
        for (int i = 0; i < 3; ++i)
            low[i] = std::min(low[i], v.point[i]), high[i] = std::max(high[i], v.point[i]);
    for (int e = 0; e < piece.edge_count(); ++e) {
        if (by_edge[e].size() != 1 || piece.m_edges[e].degenerated)
            continue;
        for (const BRepRef& fr : piece.edge_faces(e)) {
            if (leads[fr.index])
                continue;
            const Surface& s = piece.m_surfaces[piece.m_faces[fr.index].surface_index];
            const Curve c = piece.edge_curve(e);
            const auto [t0, t1] = c.domain();
            for (double part : {0.2, 0.5, 0.8}) {
                const Point p = c.point_at(t0 + (t1 - t0) * part);
                const Vector v = velocity(p);
                const std::pair<double, double> uv = s.closest_parameters(p);
                if (v.magnitude() < 1e-12 || s.normal_at(uv.first, uv.second).dot(v) * (piece.face_orientation(fr.index) == F ? 1.0 : -1.0) > -1e-6 * v.magnitude())
                    continue;
                require(bop::winding(solid.mesh(), p + v.normalized() * (1e-3 * low.distance(high))) < 0.5, "What a concave edge of the solid sweeps sinks into the solid");
            }
        }
    }
    require(!sweeps_twice(solid, piece, leading, velocity, extent), "The faces of the solid that lead its motion sweep a place twice");

    // One closed shell: the faces that do not lead, where the solid starts, and of what each connected sheet of leading faces sweeps all but the sheet itself. No face is united with another along a contact, where the two are tangent.
    std::vector<int> rest;
    for (int f = 0; f < piece.face_count(); ++f)
        if (!leads[f])
            rest.push_back(f);
    std::vector<BRep> parts{brep_sew::faces(piece, rest)};
    // A wall is as heavy as the edge that sweeps it: the heavier the edges, the more spans the motion is swept in, up to `spans`.
    int heavy = 0;
    for (int e = 0; e < piece.edge_count(); ++e)
        if (by_edge[e].size() == 1 && piece.m_curves_3d[piece.m_edges[e].curve_3d_index].kind() == Curve::Kind::Nurbs)
            heavy = std::max(heavy, piece.m_curves_3d[piece.m_edges[e].curve_3d_index].nurbs().cv_count());
    spans = std::clamp((heavy + 47) / 48, 1, spans);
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
        const BRep sheet = brep_sew::faces(piece, comp);
        BRep from = sheet;
        for (int k = 0; k < spans; ++k) {
            BRep to = sheet;
            to.transform(motion(velocity, extent * (k + 1) / spans));
            const BRep body = sweep(from, extent / spans);
            const auto lies_on = [&](int f, const BRep& where) {
                for (const BRepRef& wr : body.m_faces[f].wires)
                    for (const BRepRef& er : body.m_wires[wr.index].edges)
                        for (int v : {body.m_edges[er.index].start_vertex, body.m_edges[er.index].end_vertex})
                            if (std::none_of(where.m_vertices.begin(), where.m_vertices.end(), [&](const BRepVertex& sv) { return sv.point.distance(body.m_vertices[v].point) <= tolerance; }))
                                return false;
                return true;
            };
            std::vector<int> keep;
            for (int f = 0; f < body.face_count(); ++f)
                if (!lies_on(f, from) && (k + 1 == spans || !lies_on(f, to)))
                    keep.push_back(f);
            require((int)keep.size() + sheet.face_count() * (k + 1 == spans ? 1 : 2) == body.face_count(), "The sheet is not found where its sweep starts");
            parts.push_back(brep_sew::faces(body, keep));
            from = std::move(to);
        }
    }
    BRep shell = brep_sew::solid(parts, tolerance);
    brep_make::checked(shell, "The swept solid");
    return shell;
}

namespace {

/// The solid's part within `reach` of an axis, or (`beyond`) farther from it: its faces split where they cross the cylinder of that radius, the parts on that side kept, and each loop they leave open closed by a face of the cylinder. Throws where a loop runs round the axis or lies inside another.
BRep within(const BRep& solid, const Point& origin, const Vector& w, double reach, bool beyond, double tolerance) {
    const std::function<Vector(const Point&)> still = [](const Point&) { return Vector(0, 0, 0); };
    const std::function<double(const Point&)> level = [&](const Point& p) { return (beyond ? -1.0 : 1.0) * (1.0 - ((p - origin) - w * (p - origin).dot(w)).magnitude() / reach); };
    std::vector<int> inside;
    const BRep piece = split(solid, still, &level, inside, tolerance, nullptr);
    require(!inside.empty(), "The solid lies wholly beyond the reach");
    const BRep sheet = brep_sew::faces(piece, inside);
    std::vector<BRepOrientation> turned(sheet.face_count(), F);
    for (const BRepShell& shell : sheet.m_shells)
        for (const BRepRef& r : shell.faces)
            turned[r.index] = r.orientation;
    // The edges the sheet uses once, each the way a face closing the sheet walks it.
    std::vector<int> count(sheet.edge_count(), 0);
    std::vector<BRepRef> open;
    for (int f = 0; f < sheet.face_count(); ++f)
        for (const BRepRef& wr : sheet.m_faces[f].wires)
            for (const BRepRef& r : sheet.wire_edges(wr))
                if (!sheet.m_edges[r.index].degenerated && ++count[r.index] == 1)
                    open.push_back({r.index, brep_reverse(brep_compose(turned[f], r.orientation))});
    std::erase_if(open, [&](const BRepRef& r) { return count[r.index] != 1; });
    require(!open.empty(), "The solid within the reach is not open where it was cut");
    Vector x0 = w.cross(Vector(1, 0, 0)).magnitude() > 0.5 ? w.cross(Vector(1, 0, 0)).normalized() : w.cross(Vector(0, 1, 0)).normalized();
    const Vector y0 = w.cross(x0);
    BRep made = sheet;
    std::vector<int> caps;
    std::vector<bool> taken(open.size(), false);
    for (size_t first = 0; first < open.size(); ++first) {
        if (taken[first])
            continue;
        // One loop, its angle about the axis followed along it.
        std::vector<size_t> loop;
        std::vector<std::array<Point, 2>> ends;
        double angle = 0.0, least = 0.0, most = 0.0, area = 0.0;
        bool started = false;
        size_t cur = first;
        do {
            require(!taken[cur], "The loops the reach cuts the solid along do not close");
            taken[cur] = true;
            loop.push_back(cur);
            const BRepEdge& e = sheet.m_edges[open[cur].index];
            const Curve c = sheet.edge_curve(open[cur].index);
            const auto [t0, t1] = c.domain();
            Point from, last;
            for (int k = 0; k <= 32; ++k) {
                const Vector d = c.point_at(open[cur].orientation == F ? t0 + (t1 - t0) * k / 32.0 : t1 - (t1 - t0) * k / 32.0) - origin;
                double at = std::atan2(d.dot(y0), d.dot(x0));
                if (!started)
                    angle = least = most = at, started = true;
                at += TURN * std::round((angle - at) / TURN);
                const Point uv(at, d.dot(w), 0.0);
                if (k == 0)
                    from = uv;
                else
                    area += 0.5 * (last[0] * uv[1] - uv[0] * last[1]);
                angle = at, last = uv, least = std::min(least, at), most = std::max(most, at);
            }
            ends.push_back({from, last});
            const int end = open[cur].orientation == F ? e.end_vertex : e.start_vertex;
            size_t next = open.size();
            for (size_t k = 0; k < open.size() && next == open.size(); ++k)
                if ((k == first || !taken[k]) && (open[k].orientation == F ? sheet.m_edges[open[k].index].start_vertex : sheet.m_edges[open[k].index].end_vertex) == end)
                    next = k;
            require(next < open.size(), "The loops the reach cuts the solid along do not close");
            cur = next;
        } while (cur != first);
        require(std::abs(ends.back()[1][0] - ends.front()[0][0]) < 1e-6 && most - least < 0.9 * TURN, "The reach cuts the solid along a loop that runs round the axis");
        require(beyond ? area < 0.0 : area > 0.0, "The reach cuts the solid along a loop inside another");
        // The cylinder turned so the loop lies about the middle of its turn.
        const double shift = 0.5 * (least + most) - 0.5 * TURN;
        const Vector x = x0 * std::cos(shift) + y0 * std::sin(shift);
        const int si = made.add_surface(Surface::cylinder(origin, w, x, reach));
        std::vector<brep_make::Use> uses;
        for (size_t k = 0; k < loop.size(); ++k)
            uses.push_back({open[loop[k]].index, open[loop[k]].orientation, Point(ends[k][0][0] - shift, ends[k][0][1], 0.0), Point(ends[k][1][0] - shift, ends[k][1][1], 0.0), false});
        double loose = tolerance;
        for (size_t k : loop)
            loose = std::max(loose, sheet.m_edges[open[k].index].tolerance);
        caps.push_back(brep_make::face(made, si, {uses}, loose).index);
    }
    BRep part = brep_sew::solid({sheet, brep_sew::faces(made, caps)}, tolerance);
    brep_make::checked(part, "The solid within the reach");
    return part;
}

}

namespace {

/// The solid's least and greatest distance from an axis and its extent along it, read off its vertices and its mesh.
std::array<double, 4> span_about(const BRep& solid, const Point& origin, const Vector& w) {
    std::array<double, 4> span{1e300, 0.0, 1e300, -1e300};
    const auto take = [&](const Point& p) {
        const double z = (p - origin).dot(w), r = ((p - origin) - w * z).magnitude();
        span = {std::min(span[0], r), std::max(span[1], r), std::min(span[2], z), std::max(span[3], z)};
    };
    for (const BRepVertex& v : solid.m_vertices)
        take(v.point);
    for (const Point& p : solid.mesh().to_vertices_and_faces().first)
        take(p);
    return span;
}

/// The solid's part within `reach` of an axis, or (`beyond`) farther from it. A solid of planes and quadrics is cut by the boolean, which has its sections in closed form; any other where its faces cross the cylinder. Each stands in where the other fails.
BRep clipped(const BRep& solid, const Point& origin, const Vector& w, double reach, bool beyond, double tolerance) {
    const std::array<double, 4> span = span_about(solid, origin, w);
    const double pad = 0.1 * (span[3] - span[2]) + 10.0 * tolerance;
    BRep cylinder = BRep::create_cylinder(reach, span[3] - span[2] + 2.0 * pad);
    const Point foot = origin + w * (span[2] - pad);
    const Vector z(0, 0, 1), tilt = z.cross(w);
    cylinder.transform(Xform::translation(foot[0], foot[1], foot[2])
                     * (tilt.magnitude() > 1e-12 ? Xform::rotation(tilt, std::atan2(tilt.magnitude(), z.dot(w))) : z.dot(w) > 0.0 ? Xform::identity() : Xform::rotation_x(TURN / 2.0)));
    const bool closed_form = std::all_of(solid.m_faces.begin(), solid.m_faces.end(), [&](const BRepFace& f) {
        const Surface::Kind kind = solid.m_surfaces[f.surface_index].kind();
        return kind != Surface::Kind::Nurbs && kind != Surface::Kind::Revolution && kind != Surface::Kind::Extrusion;
    });
    const auto cut = [&](bool by_boolean) {
        if (!by_boolean)
            return within(solid, origin, w, reach, beyond, tolerance);
        bop::Report report;
        BRep part = beyond ? bop::apply(solid, cylinder, bop::Operation::Difference, 0.0, &report) : bop::apply(cylinder, solid, bop::Operation::Intersection, 0.0, &report);
        require(report.failure.empty() && part.face_count() > 0 && part.is_solid(), "The solid could not be cut to the reach");
        brep_make::checked(part, "The solid within the reach");
        return part;
    };
    try {
        return cut(closed_form);
    } catch (const std::runtime_error&) {
        return cut(!closed_form);
    }
}

}

BRep screw_within(const BRep& solid, const Point& origin, const Vector& axis, double pitch, double angle, double reach, double tolerance) {
    require(solid.is_solid(), "A sweep of a solid needs a solid");
    require(reach > tolerance && axis.magnitude() > 1e-12, "A screw within a reach needs an axis and a reach");
    const Vector w = axis.normalized();
    return screw(span_about(solid, origin, w)[1] <= reach ? solid : clipped(solid, origin, w, reach, false, tolerance), origin, axis, pitch, angle, tolerance);
}

BRep turn_within(const BRep& solid, const Point& origin, const Vector& axis, double angle, double least, double most, double tolerance) {
    require(solid.is_solid(), "A sweep of a solid needs a solid");
    require(least >= 0.0 && most > least + tolerance && axis.magnitude() > 1e-12, "A turn within a reach needs an axis and a reach");
    const Vector w = axis.normalized();
    BRep part = solid;
    if (span_about(part, origin, w)[0] < least)
        part = clipped(part, origin, w, least, true, tolerance);
    if (span_about(part, origin, w)[1] > most)
        part = clipped(part, origin, w, most, false, tolerance);
    return turn(part, origin, axis, angle, tolerance);
}

namespace {

/// An edge between a face that leads a slide and one that does not, cast along the slide onto a plane: its curve there, whether the face that leads walks it the curve's way, points along it in the plane's own coordinates, and where other such edges cross it.
struct Cast {
    Curve curve;
    bool forward = true;
    std::vector<Q> q;
    std::vector<double> cuts;
};

}

BRep slide_within(const BRep& solid, const Vector& direction, const Point& origin, const Vector& normal, double from, double to, double tolerance) {
    require(solid.is_solid(), "A sweep of a solid needs a solid");
    require(normal.magnitude() > 1e-12 && to > from + tolerance, "A slide between two planes needs two planes apart");
    const Vector n = normal.normalized(), d = direction.normalized();
    const double rise = direction.dot(n);
    require(rise > tolerance, "A slide between two planes needs a direction that crosses them");
    Point low(1e300, 1e300, 1e300), high(-1e300, -1e300, -1e300);
    double least = 1e300, most = -1e300;
    const auto take = [&](const Point& p) {
        for (int i = 0; i < 3; ++i)
            low[i] = std::min(low[i], p[i]), high[i] = std::max(high[i], p[i]);
        least = std::min(least, (p - origin).dot(n)), most = std::max(most, (p - origin).dot(n));
    };
    for (const BRepVertex& v : solid.m_vertices)
        take(v.point);
    for (const Point& p : solid.mesh().to_vertices_and_faces().first)
        take(p);
    const double size = low.distance(high);
    const Vector aside = std::abs(n[0]) < 0.9 ? Vector(1, 0, 0) : Vector(0, 1, 0), x = (aside - n * aside.dot(n)).normalized(), y = n.cross(x);
    const Point base = origin + n * from;
    if (most > from + tolerance || least + rise < to - tolerance) {
        // The solid starts or ends between the planes: what it sweeps, cut to them.
        const Point middle = low + (high - low) * 0.5, o = middle - n * (middle - base).dot(n);
        const double r = 2.0 * (size + direction.magnitude());
        bop::Report report;
        BRep part = bop::apply(slide(solid, direction, tolerance), extrude(face(polygon({o - x * r - y * r, o + x * r - y * r, o + x * r + y * r, o - x * r + y * r})), n * (to - from)), bop::Operation::Intersection, 0.0, &report);
        require(report.failure.empty(), "What the solid sweeps could not be cut to the planes");
        return part;
    }

    // The edges between the faces that lead and the rest, each the way its leading face walks it seen from outside: cast along the slide they run anticlockwise about what the faces cast.
    std::vector<int> leading;
    const BRep piece = split_along_contact(solid, [&](const Point&) { return d; }, leading, tolerance);
    std::vector<int> count(piece.edge_count(), 0);
    std::vector<BRepRef> uses;
    for (int f : leading)
        for (const BRepRef& wr : piece.m_faces[f].wires)
            for (const BRepRef& r : piece.wire_edges(wr))
                if (!piece.m_edges[r.index].degenerated && ++count[r.index] == 1)
                    uses.push_back({r.index, brep_compose(piece.face_orientation(f), r.orientation)});
    std::erase_if(uses, [&](const BRepRef& r) { return count[r.index] != 1; });
    Xform flat = Xform::identity();
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j)
            flat(i, j) -= d[i] * n[j] / d.dot(n);
        flat(i, 3) = d[i] * (base - Point(0, 0, 0)).dot(n) / d.dot(n);
    }
    const auto at = [&](const Curve& c, double t, int derivative) -> Q {
        const Vector v = c.evaluate(t, derivative)[derivative] - (derivative == 0 ? base - Point(0, 0, 0) : Vector(0, 0, 0));
        return {v.dot(x), v.dot(y)};
    };
    std::vector<Cast> casts;
    for (const BRepRef& r : uses) {
        Curve c = piece.edge_curve(r.index);
        const auto [s0, s1] = c.domain();
        double length = 0.0;
        Point last = flat.transform_point(c.point_at(s0));
        for (int k = 1; k <= 16; ++k) {
            const Point p = flat.transform_point(c.point_at(s0 + (s1 - s0) * k / 16.0));
            length += p.distance(last), last = p;
        }
        // An edge along the slide casts one point.
        if (length <= tolerance)
            continue;
        c.transform(flat);
        const auto [t0, t1] = c.domain();
        const int steps = std::clamp(int(std::ceil(length / (2e-3 * size))), 8, 20000);
        Cast cast{c, r.orientation == F, {}, {}};
        for (int k = 0; k <= steps; ++k)
            cast.q.push_back(at(c, t0 + (t1 - t0) * k / steps, 0));
        casts.push_back(std::move(cast));
    }

    // Where two casts cross: the chords that cross, then the curves themselves by Newton's steps.
    struct Chord {
        int cast, k;
        double x0, x1;
    };
    std::vector<Chord> chords;
    for (int c = 0; c < (int)casts.size(); ++c)
        for (int k = 0; k + 1 < (int)casts[c].q.size(); ++k)
            chords.push_back({c, k, std::min(casts[c].q[k][0], casts[c].q[k + 1][0]), std::max(casts[c].q[k][0], casts[c].q[k + 1][0])});
    std::sort(chords.begin(), chords.end(), [](const Chord& a, const Chord& b) { return a.x0 < b.x0; });
    for (size_t i = 0; i < chords.size(); ++i)
        for (size_t j = i + 1; j < chords.size() && chords[j].x0 <= chords[i].x1; ++j) {
            const Chord &ca = chords[i], &cb = chords[j];
            if (ca.cast == cb.cast && std::abs(ca.k - cb.k) <= 1)
                continue;
            Cast &a = casts[ca.cast], &b = casts[cb.cast];
            const Q &a0 = a.q[ca.k], &a1 = a.q[ca.k + 1], &b0 = b.q[cb.k], &b1 = b.q[cb.k + 1];
            const double rx = a1[0] - a0[0], ry = a1[1] - a0[1], sx = b1[0] - b0[0], sy = b1[1] - b0[1], den = rx * sy - ry * sx;
            if (den == 0.0)
                continue;
            const double u = ((b0[0] - a0[0]) * sy - (b0[1] - a0[1]) * sx) / den, v = ((b0[0] - a0[0]) * ry - (b0[1] - a0[1]) * rx) / den;
            if (u < -1e-9 || u > 1.0 + 1e-9 || v < -1e-9 || v > 1.0 + 1e-9)
                continue;
            const auto [alo, ahi] = a.curve.domain();
            const auto [blo, bhi] = b.curve.domain();
            const double ws = (ahi - alo) / (a.q.size() - 1), wt = (bhi - blo) / (b.q.size() - 1);
            double s = alo + ws * (ca.k + u), t = blo + wt * (cb.k + v), apart = 1e300;
            const auto polish = [&] {
                for (int step = 0; step < 30; ++step) {
                    const Q p = at(a.curve, s, 0), q = at(b.curve, t, 0), dp = at(a.curve, s, 1), dq = at(b.curve, t, 1);
                    apart = gap(p, q);
                    const double det = dq[0] * dp[1] - dp[0] * dq[1];
                    if (det == 0.0)
                        break;
                    const double ds = (dq[0] * (q[1] - p[1]) - dq[1] * (q[0] - p[0])) / det, dt = (dp[0] * (q[1] - p[1]) - dp[1] * (q[0] - p[0])) / det;
                    s = std::clamp(s + ds, alo, ahi), t = std::clamp(t + dt, blo, bhi);
                    if (std::abs(ds) <= 1e-15 * (ahi - alo) && std::abs(dt) <= 1e-15 * (bhi - blo))
                        break;
                }
                // A cast that crosses itself close to where it turns back draws the steps to one point of it, which is no crossing.
                return apart <= 1e-9 * size && !(ca.cast == cb.cast && std::abs(s - t) <= 1e-3 * std::min(ws, wt));
            };
            if (!polish()) {
                // The crossing of the two chords' own parts of the curves, between ever shorter chords of them.
                double s0 = alo + ws * ca.k, s1 = s0 + ws, t0 = blo + wt * cb.k, t1 = t0 + wt;
                bool found = true;
                for (int level = 0; level < 14 && found; ++level) {
                    Q pa[5], pb[5];
                    for (int k = 0; k <= 4; ++k)
                        pa[k] = at(a.curve, s0 + (s1 - s0) * k / 4.0, 0), pb[k] = at(b.curve, t0 + (t1 - t0) * k / 4.0, 0);
                    found = false;
                    for (int ia = 0; ia < 4 && !found; ++ia)
                        for (int ib = 0; ib < 4 && !found; ++ib) {
                            const double ex = pa[ia + 1][0] - pa[ia][0], ey = pa[ia + 1][1] - pa[ia][1], fx = pb[ib + 1][0] - pb[ib][0], fy = pb[ib + 1][1] - pb[ib][1], cross = ex * fy - ey * fx;
                            if (cross == 0.0)
                                continue;
                            const double gx = pb[ib][0] - pa[ia][0], gy = pb[ib][1] - pa[ia][1], m = (gx * fy - gy * fx) / cross, w = (gx * ey - gy * ex) / cross;
                            if (m < -1e-9 || m > 1.0 + 1e-9 || w < -1e-9 || w > 1.0 + 1e-9)
                                continue;
                            const double hs = (s1 - s0) / 4.0, ht = (t1 - t0) / 4.0;
                            s0 += hs * ia, s1 = s0 + hs, t0 += ht * ib, t1 = t0 + ht, found = true;
                        }
                }
                if (!found)
                    continue;
                s = 0.5 * (s0 + s1), t = 0.5 * (t0 + t1);
                const double ks = s, kt = t;
                if (!polish())
                    s = ks, t = kt, apart = gap(at(a.curve, s, 0), at(b.curve, t, 0));
            }
            // Two casts that end at one point meet there and do not cross.
            const bool ends = std::min(s - alo, ahi - s) <= 1e-9 * (ahi - alo) && std::min(t - blo, bhi - t) <= 1e-9 * (bhi - blo);
            if (apart > 1e-9 * size || ends)
                continue;
            a.cuts.push_back(s);
            b.cuts.push_back(t);
        }

    // How many times the faces that lead cover a point of the plane: the turns of all the casts about it.
    const auto covered = [&](const Q& p) {
        int turns = 0;
        for (const Cast& cast : casts)
            for (size_t k = 0; k + 1 < cast.q.size(); ++k) {
                const Q &a = cast.q[cast.forward ? k : k + 1], &b = cast.q[cast.forward ? k + 1 : k];
                const double side = (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0]);
                if (a[1] <= p[1] && b[1] > p[1] && side > 0.0)
                    ++turns;
                else if (a[1] > p[1] && b[1] <= p[1] && side < 0.0)
                    --turns;
            }
        return turns;
    };
    // The outline of what the solid casts: the parts of the casts with nothing cast just outside them, joined end to start into loops.
    struct Arc {
        int cast;
        double t0, t1;
        Q start, end;
    };
    std::vector<Arc> arcs;
    for (int c = 0; c < (int)casts.size(); ++c) {
        Cast& cast = casts[c];
        const auto [lo, hi] = cast.curve.domain();
        cast.cuts.insert(cast.cuts.end(), {lo, hi});
        std::sort(cast.cuts.begin(), cast.cuts.end());
        const int steps = (int)cast.q.size() - 1;
        for (size_t k = 0; k + 1 < cast.cuts.size(); ++k) {
            const double t0 = cast.cuts[k], t1 = cast.cuts[k + 1], middle = 0.5 * (t0 + t1);
            if (t1 - t0 <= 1e-9 * (hi - lo))
                continue;
            const Q p = at(cast.curve, middle, 0), v = at(cast.curve, middle, 1);
            const double speed = std::hypot(v[0], v[1]) * (cast.forward ? 1.0 : -1.0);
            // A cast crossed a hair from its end: the sliver is left out, and the outline closes over where it lay.
            if ((t1 - t0) * std::abs(speed) <= tolerance)
                continue;
            const int chord = std::min(steps - 1, int((middle - lo) / (hi - lo) * steps));
            // Just outside: to the right of the way the cast runs, farther than its chords lie off it.
            const double off = std::max(1e-7 * size, 8.0 * to_segment(p, cast.q[chord], cast.q[chord + 1]));
            if (speed == 0.0 || covered({p[0] + v[1] / speed * off, p[1] - v[0] / speed * off}) != 0)
                continue;
            const Q q0 = at(cast.curve, t0, 0), q1 = at(cast.curve, t1, 0);
            arcs.push_back({c, t0, t1, cast.forward ? q0 : q1, cast.forward ? q1 : q0});
        }
    }
    struct Loop {
        std::vector<Curve> curves;
        std::vector<Q> points;
    };
    std::vector<Loop> outer, holes;
    std::vector<bool> used(arcs.size(), false);
    double loose = tolerance;
    for (size_t first = 0; first < arcs.size(); ++first) {
        if (used[first])
            continue;
        Loop loop;
        size_t cur = first;
        do {
            used[cur] = true;
            const Arc& arc = arcs[cur];
            const Cast& cast = casts[arc.cast];
            Curve c = cast.curve;
            c.set_domain(arc.t0, arc.t1);
            for (int k = 0; k < 64; ++k)
                loop.points.push_back(at(cast.curve, cast.forward ? arc.t0 + (arc.t1 - arc.t0) * k / 64.0 : arc.t1 - (arc.t1 - arc.t0) * k / 64.0, 0));
            if (!cast.forward)
                c.reverse();
            loop.curves.push_back(std::move(c));
            size_t next = arcs.size();
            double nearest = 1e-6 * size;
            for (size_t k = 0; k < arcs.size(); ++k)
                if ((k == first || !used[k]) && gap(arcs[k].start, arc.end) <= nearest)
                    nearest = gap(arcs[k].start, arc.end), next = k;
            require(next < arcs.size(), "The outline of what the solid casts along the slide does not close");
            loose = std::max(loose, 2.0 * nearest);
            cur = next;
        } while (cur != first);
        (area(loop.points) > 0.0 ? outer : holes).push_back(std::move(loop));
    }
    require(!outer.empty(), "The solid casts nothing along the slide");
    // What the solid sweeps between the planes: the room over what it casts, a hole of the outline in the least loop about it.
    BRep swept;
    for (size_t i = 0; i < outer.size(); ++i) {
        std::vector<std::vector<Curve>> inside;
        for (const Loop& hole : holes) {
            size_t about = outer.size();
            for (size_t k = 0; k < outer.size(); ++k)
                if (within(outer[k].points, hole.points[0]) && (about == outer.size() || area(outer[k].points) < area(outer[about].points)))
                    about = k;
            if (about == i)
                inside.push_back(hole.curves);
        }
        BRep room = extrude(face(outer[i].curves, inside, loose), direction * ((to - from) / rise), tolerance);
        if (i == 0) {
            swept = std::move(room);
            continue;
        }
        bop::Report report;
        swept = bop::apply(swept, room, bop::Operation::Union, 0.0, &report);
        require(report.failure.empty(), "The rooms the solid sweeps between the planes could not be united");
    }
    brep_make::checked(swept, "What the solid sweeps between the planes");
    return swept;
}

}

namespace laika_cpp::brep_sweep {

BRep split_along_contact(const BRep& solid, const std::function<Vector(const Point&)>& velocity, std::vector<int>& leading, double tolerance, bool* sinks) {
    return char_impl::split_along_contact(solid, velocity, leading, tolerance, sinks);
}

bool curved_contact(const BRep& solid, const std::function<Vector(const Point&)>& velocity) {
    return char_impl::curved_contact(solid, velocity);
}

BRep through_contact(const BRep& solid, const std::function<Vector(const Point&)>& velocity, const std::function<BRep(const BRep&, double)>& sweep, double extent, double tolerance, int spans) {
    return char_impl::through_contact(solid, velocity, sweep, extent, tolerance, spans);
}

BRep screw_within(const BRep& solid, const Point& origin, const Vector& axis, double pitch, double angle, double reach, double tolerance) {
    return char_impl::screw_within(solid, origin, axis, pitch, angle, reach, tolerance);
}

BRep turn_within(const BRep& solid, const Point& origin, const Vector& axis, double angle, double least, double most, double tolerance) {
    return char_impl::turn_within(solid, origin, axis, angle, least, most, tolerance);
}

BRep slide_within(const BRep& solid, const Vector& direction, const Point& origin, const Vector& normal, double from, double to, double tolerance) {
    return char_impl::slide_within(solid, direction, origin, normal, from, to, tolerance);
}

}
