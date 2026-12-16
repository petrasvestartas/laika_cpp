#include "brep_make.h"
#include "brep_sew.h"
#include "brep_sweep.h"
#include "nurbs_hermite.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <stdexcept>

namespace laika_cpp::brep_sweep::frame_impl {
namespace {

void require(bool ok, const std::string& why) {
    if (!ok)
        throw std::runtime_error(why);
}

struct P2 {
    double x = 0, y = 0;
    P2 operator+(const P2& o) const { return {x + o.x, y + o.y}; }
    P2 operator-(const P2& o) const { return {x - o.x, y - o.y}; }
    P2 operator*(double s) const { return {x * s, y * s}; }
    double dot(const P2& o) const { return x * o.x + y * o.y; }
    double cross(const P2& o) const { return x * o.y - y * o.x; }
    double norm() const { return std::hypot(x, y); }
};

/// The least value of f over [a, b]: sampled, then each dip narrowed by golden section.
double least(const std::function<double(double)>& f, double a, double b, int samples = 512, double* where = nullptr) {
    std::vector<double> v(samples + 1);
    for (int i = 0; i <= samples; ++i)
        v[i] = f(a + (b - a) * i / samples);
    double best = 1e300, at = a;
    for (int i = 0; i <= samples; ++i) {
        if ((i > 0 && v[i - 1] < v[i]) || (i < samples && v[i + 1] < v[i]) || (i > 0 && i < samples && v[i - 1] == v[i] && v[i + 1] == v[i]))
            continue;
        double lo = a + (b - a) * std::max(i - 1, 0) / samples, hi = a + (b - a) * std::min(i + 1, samples) / samples;
        const double g = 0.5 * (std::sqrt(5.0) - 1.0);
        double x1 = hi - g * (hi - lo), x2 = lo + g * (hi - lo), f1 = f(x1), f2 = f(x2);
        for (int k = 0; k < 80 && hi - lo > 1e-14 * (b - a); ++k) {
            if (f1 < f2)
                hi = x2, x2 = x1, f2 = f1, x1 = hi - g * (hi - lo), f1 = f(x1);
            else
                lo = x1, x1 = x2, f1 = f2, x2 = lo + g * (hi - lo), f2 = f(x2);
        }
        const double m = std::min({v[i], f1, f2});
        if (m < best)
            best = m, at = m == v[i] ? a + (b - a) * i / samples : f1 < f2 ? x1 : x2;
    }
    if (where)
        *where = at;
    return best;
}

/// A path in a plane, seen in the frame that rides it at its start: origin the path's point, x its tangent, z the plane's normal.
struct Ride {
    NurbsCurve curve;
    Point origin;
    Vector ex, ey, ez;
    double t0 = 0, t1 = 1;
    std::vector<Vector> jet0, jet1;
    bool polynomial = false; // one span: its jet where it starts is the path

    struct At {
        P2 c, T, N;
        double speed, turn;
    };

    Ride(const Curve& path, const Vector& up, double tolerance) : curve(path.nurbs()), ex(1, 0, 0), ey(0, 1, 0), ez(0, 0, 1) {
        require(path.is_valid() && up.magnitude() > 1e-12, "A path to carry a solid along needs a curve and the normal of its plane");
        std::tie(t0, t1) = path.domain();
        ez = up.normalized();
        jet0 = curve.evaluate(t0, curve.degree());
        jet1 = curve.evaluate(t1, curve.degree());
        polynomial = !curve.is_rational() && curve.cv_count() == curve.order();
        origin = Point(jet0[0][0], jet0[0][1], jet0[0][2]);
        require(jet0[1].magnitude() > 1e-12 && std::abs(jet0[1].normalized().dot(ez)) < 1e-9, "The path does not start in the plane it is carried in");
        ex = jet0[1].normalized();
        ey = ez.cross(ex);
        for (int i = 0; i <= 64; ++i) {
            const std::vector<Vector> e = curve.evaluate(t0 + (t1 - t0) * i / 64, 1);
            require(std::abs((Point(e[0][0], e[0][1], e[0][2]) - origin).dot(ez)) < tolerance, "The path leaves the plane it is carried in");
            require(e[1].magnitude() > 1e-12, "The path stops, so no frame rides it");
        }
    }

    /// The path's point and its first two derivatives; past an end, the end's polynomial run on.
    At at(double t) const {
        Vector d[3] = {Vector(0, 0, 0), Vector(0, 0, 0), Vector(0, 0, 0)};
        if (polynomial || t < t0 || t > t1) {
            const std::vector<Vector>& jet = t < t1 ? jet0 : jet1;
            const double h = t - (t < t1 ? t0 : t1);
            for (int k = 0; k < 3; ++k) {
                double term = 1.0;
                for (size_t m = k; m < jet.size(); ++m) {
                    d[k] += jet[m] * term;
                    term *= h / double(m - k + 1);
                }
            }
        } else {
            const std::vector<Vector> e = curve.evaluate(t, 2);
            for (int k = 0; k < 3; ++k)
                d[k] = e[k];
        }
        d[0] = d[0] - Vector(origin[0], origin[1], origin[2]);
        const P2 c{d[0].dot(ex), d[0].dot(ey)}, c1{d[1].dot(ex), d[1].dot(ey)}, c2{d[2].dot(ex), d[2].dot(ey)};
        const double speed = c1.norm();
        const P2 T = c1 * (1.0 / speed);
        return {c, T, {-T.y, T.x}, speed, c1.cross(c2) / (speed * speed)};
    }

    P2 place(const P2& q, double t) const {
        const At a = at(t);
        return a.c + a.T * q.x + a.N * q.y;
    }

    P2 local(const P2& p, double t) const {
        const At a = at(t);
        return {(p - a.c).dot(a.T), (p - a.c).dot(a.N)};
    }

    Point lift(const P2& p, double z) const { return origin + ex * p.x + ey * p.y + ez * z; }
};

/// A curve that may bound what is swept: free, a straight line, or a circle about a centre in its angle.
struct Candidate {
    std::function<P2(double)> at;
    double lo = 0, hi = 1;
    int kind = 0;
    P2 center{};
    double radius = 0;
};

struct Piece {
    int candidate;
    double from, to;
};

/// The loops that bound a swept region: the candidates cut where they cross and where one ends on another, the parts kept that lie on the region's edge (`depth` there is zero: negative inside, positive outside), joined end to end.
std::vector<std::vector<Piece>> outline(const std::vector<Candidate>& cs, const std::function<double(const P2&)>& depth, double tolerance) {
    const int n = static_cast<int>(cs.size());
    std::vector<std::vector<P2>> poly(n);
    std::vector<std::vector<double>> cuts(n);
    for (int i = 0; i < n; ++i) {
        const int m = cs[i].kind == 1 ? 4 : cs[i].kind == 2 ? 96 : 384;
        for (int k = 0; k <= m; ++k)
            poly[i].push_back(cs[i].at(cs[i].lo + (cs[i].hi - cs[i].lo) * k / m));
        cuts[i] = {cs[i].lo, cs[i].hi};
    }
    const auto param = [&](int i, double k) { return cs[i].lo + (cs[i].hi - cs[i].lo) * k / (poly[i].size() - 1); };
    for (int i = 0; i < n; ++i)
        for (int j = i; j < n; ++j)
            for (size_t a = 0; a + 1 < poly[i].size(); ++a)
                for (size_t b = i == j ? a + 2 : 0; b + 1 < poly[j].size(); ++b) {
                    const P2 p = poly[i][a], r = poly[i][a + 1] - p, q = poly[j][b], s = poly[j][b + 1] - q;
                    const double den = r.cross(s);
                    if (std::abs(den) < 1e-14 * r.norm() * s.norm())
                        continue;
                    const double u = (q - p).cross(s) / den, v = (q - p).cross(r) / den;
                    if (u < -0.02 || u > 1.02 || v < -0.02 || v > 1.02)
                        continue;
                    // Newton on the two true curves from the crossing of their chords.
                    double x = param(i, a + u), y = param(j, b + v);
                    const double hx = 1e-6 * (cs[i].hi - cs[i].lo), hy = 1e-6 * (cs[j].hi - cs[j].lo);
                    bool found = false;
                    for (int it = 0; it < 40; ++it) {
                        const P2 f = cs[i].at(x) - cs[j].at(y);
                        if (f.norm() < 1e-13 * (1.0 + cs[i].at(x).norm())) {
                            found = true;
                            break;
                        }
                        const P2 dx = (cs[i].at(x + hx) - cs[i].at(x - hx)) * (0.5 / hx), dy = (cs[j].at(y + hy) - cs[j].at(y - hy)) * (-0.5 / hy);
                        const double det = dx.cross(dy);
                        if (std::abs(det) < 1e-9 * dx.norm() * dy.norm())
                            break;
                        x -= f.cross(dy) / det;
                        y -= dx.cross(f) / det;
                    }
                    const double ex = 1e-9 * (cs[i].hi - cs[i].lo), ey = 1e-9 * (cs[j].hi - cs[j].lo);
                    // Curves that run together, or only touch, cross nowhere: where one ends on the other is found below.
                    const P2 tx = cs[i].at(x + hx) - cs[i].at(x - hx), ty = cs[j].at(y + hy) - cs[j].at(y - hy);
                    if (!found || std::abs(tx.cross(ty)) < 1e-6 * tx.norm() * ty.norm() || x < cs[i].lo - ex || x > cs[i].hi + ex || y < cs[j].lo - ey || y > cs[j].hi + ey || (i == j && std::abs(x - y) < 1e3 * hx))
                        continue;
                    cuts[i].push_back(std::clamp(x, cs[i].lo, cs[i].hi));
                    cuts[j].push_back(std::clamp(y, cs[j].lo, cs[j].hi));
                }
    // Where a candidate ends on another, the other is cut too.
    for (int i = 0; i < n; ++i)
        for (double end : {cs[i].lo, cs[i].hi}) {
            const P2 p = cs[i].at(end);
            for (int j = 0; j < n; ++j) {
                if (j == i)
                    continue;
                double best = 1e300;
                size_t at = 0;
                for (size_t b = 0; b + 1 < poly[j].size(); ++b) {
                    const P2 q = poly[j][b], s = poly[j][b + 1] - q;
                    const double u = std::clamp((p - q).dot(s) / std::max(s.dot(s), 1e-300), 0.0, 1.0), d = (p - (q + s * u)).norm();
                    if (d < best)
                        best = d, at = b;
                }
                if (best > 0.05 * (1.0 + p.norm()))
                    continue;
                double u = 0;
                const double lo = std::max(cs[j].lo, param(j, double(at) - 1.0)), hi = std::min(cs[j].hi, param(j, double(at) + 2.0));
                if (std::sqrt(least([&](double t) { return (cs[j].at(t) - p).dot(cs[j].at(t) - p); }, lo, hi, 16, &u)) < tolerance)
                    cuts[j].push_back(u);
            }
        }
    struct Kept {
        Piece piece;
        P2 a, b, mid;
        bool used = false;
    };
    std::vector<Kept> kept;
    for (int i = 0; i < n; ++i) {
        std::sort(cuts[i].begin(), cuts[i].end());
        std::vector<double> c{cuts[i][0]};
        for (double t : cuts[i])
            if (t - c.back() > 1e-6 * (cs[i].hi - cs[i].lo) || ((cs[i].at(t) - cs[i].at(c.back())).norm() > tolerance && t - c.back() > 1e-10 * (cs[i].hi - cs[i].lo)))
                c.push_back(t);
        if (c.size() > 1 && cs[i].hi - c.back() <= 1e-6 * (cs[i].hi - cs[i].lo) && c.back() != cs[i].hi)
            c.back() = cs[i].hi;
        for (size_t k = 0; k + 1 < c.size(); ++k) {
            const P2 mid = cs[i].at(0.5 * (c[k] + c[k + 1]));
            if (std::abs(depth(mid)) > tolerance)
                continue;
            const P2 a = cs[i].at(c[k]), b = cs[i].at(c[k + 1]);
            // The same part of the edge may come from two candidates that run together.
            if (std::any_of(kept.begin(), kept.end(), [&](const Kept& o) {
                    const Candidate& oc = cs[o.piece.candidate];
                    return std::sqrt(least([&](double t) { return (oc.at(t) - mid).dot(oc.at(t) - mid); }, o.piece.from, o.piece.to, 64)) < 10 * tolerance && (((o.a - a).norm() < 10 * tolerance && (o.b - b).norm() < 10 * tolerance) || ((o.a - b).norm() < 10 * tolerance && (o.b - a).norm() < 10 * tolerance));
                }))
                continue;
            kept.push_back({{i, c[k], c[k + 1]}, a, b, mid});
        }
    }
    std::vector<std::vector<Piece>> loops;
    for (Kept& first : kept) {
        if (first.used)
            continue;
        first.used = true;
        std::vector<Piece> loop{first.piece};
        P2 end = first.b;
        while ((end - first.a).norm() > 10 * tolerance) {
            Kept* next = nullptr;
            bool flip = false;
            for (Kept& k : kept)
                if (!k.used && ((k.a - end).norm() < 10 * tolerance || (k.b - end).norm() < 10 * tolerance)) {
                    require(!next, "The edge of what a carried solid sweeps branches");
                    next = &k;
                    flip = (k.a - end).norm() >= 10 * tolerance;
                }
            require(next, "The edge of what a carried solid sweeps does not close");
            next->used = true;
            loop.push_back(flip ? Piece{next->piece.candidate, next->piece.to, next->piece.from} : next->piece);
            end = flip ? next->a : next->b;
        }
        loops.push_back(loop);
    }
    require(!loops.empty(), "A carried solid sweeps nothing");
    // The loop that encloses the most comes first.
    const auto area = [&](const std::vector<Piece>& loop) {
        double sum = 0;
        for (const Piece& p : loop)
            for (int k = 0; k < 32; ++k) {
                const P2 a = cs[p.candidate].at(p.from + (p.to - p.from) * k / 32), b = cs[p.candidate].at(p.from + (p.to - p.from) * (k + 1) / 32);
                sum += 0.5 * a.cross(b);
            }
        return std::abs(sum);
    };
    std::stable_sort(loops.begin(), loops.end(), [&](const auto& a, const auto& b) { return area(a) > area(b); });
    return loops;
}

/// A piece of a candidate at height z as a quintic through its points, tangents and second derivatives at the ends of `spans` equal spans, and how far it lies from the piece.
NurbsCurve quintic_of(const Candidate& c, const Piece& piece, const Ride& ride, double z, int spans, double* worst = nullptr) {
    const double h = 1e-3 * (c.hi - c.lo), length = piece.to - piece.from;
    std::vector<nurbs_hermite::QuinticSpan> q(spans);
    Point p = ride.lift(c.at(piece.from), z);
    Vector d1(0, 0, 0), d2(0, 0, 0);
    for (int i = 0; i <= spans; ++i) {
        const double t = i == spans ? piece.to : piece.from + length * i / spans;
        const P2 o = c.at(t);
        P2 e1, e2;
        if (t - 2 * h >= c.lo && t + 2 * h <= c.hi) {
            const P2 m2 = c.at(t - 2 * h), m1 = c.at(t - h), p1 = c.at(t + h), p2 = c.at(t + 2 * h);
            e1 = (m2 - p2 + (p1 - m1) * 8.0) * (length / (12 * h));
            e2 = ((p1 + m1) * 16.0 - (p2 + m2) - o * 30.0) * (length * length / (12 * h * h));
        } else {
            // One-sided differences where the candidate ends.
            const double s = t - 2 * h < c.lo ? h : -h;
            P2 g[6];
            for (int k = 1; k < 6; ++k)
                g[k] = c.at(t + s * k) - o;
            e1 = (g[1] * 48.0 - g[2] * 36.0 + g[3] * 16.0 - g[4] * 3.0) * (length / (12 * s));
            e2 = (g[1] * -154.0 + g[2] * 214.0 - g[3] * 156.0 + g[4] * 61.0 - g[5] * 10.0) * (length * length / (12 * s * s));
        }
        const Point here = ride.lift(o, z);
        const Vector f1 = ride.ex * e1.x + ride.ey * e1.y, f2 = ride.ex * e2.x + ride.ey * e2.y;
        if (i > 0)
            q[i - 1] = {double(i - 1) / spans, double(i) / spans, p, here, d1, f1, d2, f2};
        p = here, d1 = f1, d2 = f2;
    }
    const NurbsCurve curve = nurbs_hermite::quintic(q);
    require(curve.is_valid(), "The edge of what a carried solid sweeps could not be made a curve");
    if (worst) {
        *worst = 0;
        for (int i = 0; i < spans; ++i)
            for (double f : {0.3, 0.7}) {
                const double tau = (i + f) / spans;
                *worst = std::max(*worst, curve.point_at(tau).distance(ride.lift(c.at(piece.from + length * tau), z)));
            }
    }
    return curve;
}

/// A piece of a candidate at height z as a curve: the line or the arc it is, or a quintic in spans halved until it lies within the tolerance.
Curve fitted(const Candidate& c, const Piece& piece, const Ride& ride, double z, double tolerance) {
    if (c.kind == 1)
        return Curve::line(ride.lift(c.at(piece.from), z), ride.lift(c.at(piece.to), z));
    if (c.kind == 2)
        return piece.to > piece.from ? Curve::circle(ride.lift(c.center, z), ride.ex, ride.ey, c.radius, piece.from, piece.to)
                                     : Curve::circle(ride.lift(c.center, z), ride.ex, ride.ey * -1.0, c.radius, -piece.from, -piece.to);
    for (int spans = 4; spans <= 2048; spans *= 2) {
        double worst = 0;
        const NurbsCurve curve = quintic_of(c, piece, ride, z, spans, &worst);
        if (worst < 0.01 * tolerance)
            return Curve(curve);
    }
    throw std::runtime_error("The edge of what a carried solid sweeps could not be made a curve within the tolerance");
}

std::vector<std::vector<Curve>> fitted(const std::vector<Candidate>& cs, const std::vector<std::vector<Piece>>& loops, const Ride& ride, double z, double tolerance) {
    std::vector<std::vector<Curve>> curves;
    for (const std::vector<Piece>& loop : loops) {
        curves.emplace_back();
        for (const Piece& p : loop)
            curves.back().push_back(fitted(cs[p.candidate], p, ride, z, tolerance));
    }
    return curves;
}

BRep prism_between(const std::vector<Candidate>& cs, const std::vector<std::vector<Piece>>& loops, const Ride& ride, double low, double high, double tolerance) {
    const std::vector<std::vector<Curve>> curves = fitted(cs, loops, ride, low, tolerance);
    return extrude(face(curves[0], {curves.begin() + 1, curves.end()}, tolerance), ride.ez * (high - low), tolerance);
}

/// Whether the solid is a convex prism standing on the path's plane: its outline there, anticlockwise, and the heights of its ends.
bool prism(const BRep& solid, const Ride& ride, std::vector<P2>& polygon, double& low, double& high) {
    for (const BRepFace& f : solid.m_faces) {
        const Surface& s = solid.m_surfaces[f.surface_index];
        if (s.kind() != Surface::Kind::Plane)
            return false;
        const double along = std::abs(s.z().dot(ride.ez));
        if (along > 1e-9 && along < 1.0 - 1e-9)
            return false;
    }
    std::vector<P2> points;
    low = 1e300, high = -1e300;
    for (const BRepVertex& v : solid.m_vertices) {
        const Vector d = v.point - ride.origin;
        low = std::min(low, d.dot(ride.ez)), high = std::max(high, d.dot(ride.ez));
        const P2 p{d.dot(ride.ex), d.dot(ride.ey)};
        if (std::none_of(points.begin(), points.end(), [&](const P2& q) { return (p - q).norm() < 1e-9; }))
            points.push_back(p);
    }
    for (const BRepVertex& v : solid.m_vertices) {
        const double z = (v.point - ride.origin).dot(ride.ez);
        if (std::abs(z - low) > 1e-9 && std::abs(z - high) > 1e-9)
            return false;
    }
    if (points.size() < 3 || solid.vertex_count() != 2 * static_cast<int>(points.size()) || solid.face_count() != static_cast<int>(points.size()) + 2)
        return false;
    // Andrew's hull: a convex outline keeps every corner.
    std::sort(points.begin(), points.end(), [](const P2& a, const P2& b) { return a.x < b.x || (a.x == b.x && a.y < b.y); });
    std::vector<P2> hull;
    for (int pass = 0; pass < 2; ++pass) {
        const size_t base = hull.size();
        for (const P2& p : points) {
            while (hull.size() >= base + 2 && (hull.back() - hull[hull.size() - 2]).cross(p - hull.back()) <= 1e-12)
                hull.pop_back();
            hull.push_back(p);
        }
        hull.pop_back();
        std::reverse(points.begin(), points.end());
    }
    if (hull.size() != points.size())
        return false;
    polygon = hull;
    return true;
}

/// What a convex prism standing on the path's plane sweeps: the prism on what its outline sweeps in the plane, whose edge is made of the paths of its corners, the envelopes of its sides, and the outline where the path starts and ends.
BRep carried_prism(const std::vector<P2>& polygon, double low, double high, const Ride& ride, double tolerance) {
    const size_t n = polygon.size();
    std::vector<Candidate> cs;
    for (double t : {ride.t0, ride.t1})
        for (size_t i = 0; i < n; ++i) {
            const P2 a = ride.place(polygon[i], t), b = ride.place(polygon[(i + 1) % n], t);
            cs.push_back({[a, b](double s) { return a + (b - a) * s; }, 0.0, 1.0, 1});
        }
    for (size_t i = 0; i < n; ++i) {
        const P2 q = polygon[i];
        cs.push_back({[q, &ride](double t) { return ride.place(q, t); }, ride.t0, ride.t1});
    }
    for (size_t i = 0; i < n; ++i) {
        // A side touches what it sweeps where its normal is square to the velocity (speed - turn y, turn x) of the frame's point (x, y).
        const P2 q = polygon[i], side = polygon[(i + 1) % n] - q, d = side * (1.0 / side.norm());
        P2 normal{d.y, -d.x};
        if (std::abs(normal.x) < 1e-12)
            normal.x = 0;
        const double k = normal.y * q.x - normal.x * q.y, length = side.norm();
        const auto reach = [=, &ride](double t) {
            const Ride::At a = ride.at(t);
            return normal.x == 0 ? k : normal.x * a.speed / a.turn + k;
        };
        const auto touches = [=, &ride](double t) {
            if (normal.x == 0)
                return k >= 0 && k <= length;
            const Ride::At a = ride.at(t);
            const double num = normal.x * a.speed + a.turn * k;
            return a.turn > 0 ? num >= 0 && num <= a.turn * length : a.turn < 0 && num <= 0 && num >= a.turn * length;
        };
        const int samples = 1024;
        double from = ride.t0;
        bool on = touches(ride.t0);
        for (int s = 1; s <= samples; ++s) {
            const double t = ride.t0 + (ride.t1 - ride.t0) * s / samples;
            const bool now = touches(t);
            double change = t;
            if (now != on) {
                double a = ride.t0 + (ride.t1 - ride.t0) * (s - 1) / samples, b = t;
                for (int it = 0; it < 60; ++it) {
                    const double m = 0.5 * (a + b);
                    (touches(m) == on ? a : b) = m;
                }
                change = on ? a : b;
            }
            if (on && (now != on || s == samples) && change - from > 1e-9 * (ride.t1 - ride.t0))
                cs.push_back({[=, &ride](double t) { return ride.place(q + d * reach(t), t); }, from, change});
            if (now != on)
                from = change, on = now;
        }
    }
    const auto depth = [&](const P2& p) {
        return least(
            [&](double t) {
                const P2 q = ride.local(p, t);
                double most = -1e300;
                for (size_t i = 0; i < n; ++i) {
                    const P2 side = polygon[(i + 1) % n] - polygon[i];
                    most = std::max(most, (q - polygon[i]).cross(side) / side.norm());
                }
                return most;
            },
            ride.t0, ride.t1);
    };
    return prism_between(cs, outline(cs, depth, tolerance), ride, low, high, tolerance);
}

NurbsSurface lofted(const std::function<Point(double, double)>& f, double tolerance, bool straight = false);

/// One run of the meridian of a solid of revolution about the frame's z, from its lower end to its upper: a flat end, a cylinder's side, or the outer arc of a torus.
struct Run {
    int kind = 0;
    double r0 = 0, z0 = 0, r1 = 0, z1 = 0, major = 0, minor = 0, v0 = 0, v1 = 0;
    double radius(double f) const { return kind == 2 ? major + minor * std::cos(v0 + (v1 - v0) * f) : r0 + (r1 - r0) * f; }
    double height(double f) const { return kind == 2 ? z0 + minor * (std::sin(v0 + (v1 - v0) * f) - std::sin(v0)) : z0 + (z1 - z0) * f; }
};

/// Whether the solid is one of revolution about an axis along the frame's z, with a meridian that only rises: where the axis stands, and the meridian's runs from the bottom up.
bool revolved(const BRep& solid, const Ride& ride, P2& axis, std::vector<Run>& runs) {
    bool placed = false;
    std::vector<Run> flats, sides;
    for (const BRepFace& f : solid.m_faces) {
        const Surface& s = solid.m_surfaces[f.surface_index];
        const Surface::Kind kind = s.kind();
        if ((kind != Surface::Kind::Plane && kind != Surface::Kind::Cylinder && kind != Surface::Kind::Torus) || s.z().cross(ride.ez).magnitude() > 1e-9)
            return false;
        if (kind != Surface::Kind::Plane) {
            const Vector d = s.origin() - ride.origin;
            const P2 here{d.dot(ride.ex), d.dot(ride.ey)};
            if (placed && (here - axis).norm() > 1e-9)
                return false;
            axis = here, placed = true;
        }
    }
    if (!placed)
        return false;
    double bottom = 1e300, top = -1e300;
    for (const BRepFace& f : solid.m_faces) {
        const Surface& s = solid.m_surfaces[f.surface_index];
        double rmin = 1e300, rmax = 0, zmin = 1e300, zmax = -1e300, vmin = 1e300, vmax = -1e300;
        const double centre = (s.origin() - ride.origin).dot(ride.ez);
        for (const BRepRef& wr : f.wires)
            for (const BRepRef& er : solid.m_wires[wr.index].edges) {
                const BRepEdge& e = solid.m_edges[er.index];
                if (e.degenerated || e.curve_3d_index < 0)
                    continue;
                const Curve& c = solid.m_curves_3d[e.curve_3d_index];
                const auto [a, b] = e.range[0] == e.range[1] ? c.domain() : std::pair<double, double>{e.range[0], e.range[1]};
                for (int k = 0; k <= 8; ++k) {
                    const Vector d = c.point_at(a + (b - a) * k / 8) - ride.origin;
                    const double r = (P2{d.dot(ride.ex), d.dot(ride.ey)} - axis).norm(), z = d.dot(ride.ez);
                    rmin = std::min(rmin, r), rmax = std::max(rmax, r), zmin = std::min(zmin, z), zmax = std::max(zmax, z);
                    if (s.kind() == Surface::Kind::Torus) {
                        const double v = std::atan2(z - centre, r - s.radius());
                        vmin = std::min(vmin, v), vmax = std::max(vmax, v);
                    }
                }
            }
        bottom = std::min(bottom, zmin), top = std::max(top, zmax);
        if (s.kind() == Surface::Kind::Plane) {
            if (f.wires.size() != 1 || zmax - zmin > 1e-9)
                return false;
            flats.push_back({0, 0, zmin, rmax, zmin});
        } else if (s.kind() == Surface::Kind::Cylinder) {
            if (std::abs(rmax - s.radius()) > 1e-9 || zmax - zmin < 1e-9)
                return false;
            sides.push_back({1, s.radius(), zmin, s.radius(), zmax});
        } else {
            const double half = 0.5 * 3.14159265358979323846;
            if (vmin < -half - 1e-9 || vmax > half + 1e-9 || vmax - vmin < 1e-9)
                return false;
            sides.push_back({2, s.radius() + s.minor() * std::cos(vmin), centre + s.minor() * std::sin(vmin), s.radius() + s.minor() * std::cos(vmax), centre + s.minor() * std::sin(vmax), s.radius(), s.minor(), vmin, vmax});
        }
    }
    std::sort(sides.begin(), sides.end(), [](const Run& a, const Run& b) { return a.z0 + a.z1 < b.z0 + b.z1; });
    runs.clear();
    for (const Run& f : flats)
        if (std::abs(f.z0 - bottom) < 1e-9)
            runs.push_back(f);
    runs.insert(runs.end(), sides.begin(), sides.end());
    for (const Run& f : flats)
        if (std::abs(f.z0 - top) < 1e-9)
            runs.push_back({0, f.r1, f.z0, 0, f.z0});
    if (runs.size() != flats.size() + sides.size() || runs.size() < 3 || runs.front().kind != 0 || runs.back().kind != 0)
        return false;
    double volume = 0;
    for (size_t i = 0; i < runs.size(); ++i) {
        if (i > 0 && (std::abs(runs[i].r0 - runs[i - 1].r1) > 1e-9 || std::abs(runs[i].z0 - runs[i - 1].z1) > 1e-9))
            return false;
        for (int k = 0; k < 64; ++k) {
            // Simpson's rule on pi r^2 dz.
            const double a = k / 64.0, b = (k + 1) / 64.0, m = 0.5 * (a + b);
            const auto square = [&](double f) { return runs[i].radius(f) * runs[i].radius(f); };
            volume += 3.14159265358979323846 * (runs[i].height(b) - runs[i].height(a)) / 6.0 * (square(a) + square(b) + 4.0 * square(m)) * (runs[i].kind == 2 ? 0.0 : 1.0);
        }
        if (runs[i].kind == 2)
            for (int k = 0; k < 256; ++k) {
                const double a = runs[i].v0 + (runs[i].v1 - runs[i].v0) * k / 256.0, b = runs[i].v0 + (runs[i].v1 - runs[i].v0) * (k + 1) / 256.0, m = 0.5 * (a + b);
                const auto g = [&](double v) { return std::pow(runs[i].major + runs[i].minor * std::cos(v), 2) * runs[i].minor * std::cos(v); };
                volume += 3.14159265358979323846 * (b - a) / 6.0 * (g(a) + g(b) + 4.0 * g(m));
            }
    }
    return std::abs(volume - solid.volume_exact(1e-9)) < 1e-6 * volume;
}

/// What a solid of revolution about an upright axis sweeps: at each height a disc carried along the path of the axis, so the region within the disc's radius of that path. Its edge is made of the two curves at that distance to either side of the path and the disc's circle at either end; a cylinder's side sweeps the prism on it, a torus's arc the surfaces through the edges of the regions of its heights, a flat end the region of its radius.
BRep carried_revolved(const P2& axis, const std::vector<Run>& runs, const Ride& ride, double tolerance) {
    const auto centre = [&](double t) { return ride.place(axis, t); };
    const auto heading = [&](double t) {
        const Ride::At a = ride.at(t);
        const P2 v = a.T * (a.speed - a.turn * axis.y) + a.N * (a.turn * axis.x);
        return v * (1.0 / v.norm());
    };
    for (int i = 0; i <= 256; ++i) {
        const Ride::At a = ride.at(ride.t0 + (ride.t1 - ride.t0) * i / 256);
        require(std::hypot(a.speed - a.turn * axis.y, a.turn * axis.x) > 1e-9 * a.speed, "The axis of a carried solid of revolution stops on its way");
    }
    const double turn = 2.0 * 3.14159265358979323846;
    const auto candidates = [&](double radius) {
        std::vector<Candidate> cs;
        for (int end = 0; end < 2; ++end) {
            const double t = end ? ride.t1 : ride.t0;
            const P2 c = centre(t), ahead = heading(t) * (end ? -1.0 : 1.0);
            const double from = std::atan2(ahead.y, ahead.x);
            cs.push_back({[c, radius](double a) { return c + P2{std::cos(a), std::sin(a)} * radius; }, from, from + turn, 2, c, radius});
        }
        for (double side : {1.0, -1.0})
            cs.push_back({[=](double t) {
                              const P2 h = heading(t);
                              return centre(t) + P2{-h.y, h.x} * (side * radius);
                          },
                          ride.t0, ride.t1});
        return cs;
    };
    const auto depth = [&](double radius) {
        return [&, radius](const P2& p) { return std::sqrt(least([&](double t) { return (centre(t) - p).dot(centre(t) - p); }, ride.t0, ride.t1)) - radius; };
    };
    // Each loop anticlockwise for the outer edge and clockwise for a hole, begun at its first candidate's lowest parameter, so that the loops of two heights match piece by piece.
    const auto loops_at = [&](const std::vector<Candidate>& cs, double radius) {
        std::vector<std::vector<Piece>> loops = outline(cs, depth(radius), tolerance);
        for (std::vector<Piece>& loop : loops) {
            double area = 0;
            for (const Piece& p : loop)
                for (int k = 0; k < 32; ++k)
                    area += 0.5 * cs[p.candidate].at(p.from + (p.to - p.from) * k / 32).cross(cs[p.candidate].at(p.from + (p.to - p.from) * (k + 1) / 32));
            if (area < 0) {
                std::reverse(loop.begin(), loop.end());
                for (Piece& p : loop)
                    std::swap(p.from, p.to);
            }
            const auto first = std::min_element(loop.begin(), loop.end(), [](const Piece& a, const Piece& b) {
                return a.candidate != b.candidate ? a.candidate < b.candidate : std::min(a.from, a.to) < std::min(b.from, b.to);
            });
            std::rotate(loop.begin(), first, loop.end());
        }
        return loops;
    };
    std::vector<BRep> sheets;
    for (size_t i = 0; i < runs.size(); ++i) {
        const Run& run = runs[i];
        if (run.kind == 0)
            continue;
        const bool below = i > 0 && runs[i - 1].kind == 0, above = i + 1 < runs.size() && runs[i + 1].kind == 0;
        if (run.kind == 1) {
            const std::vector<Candidate> cs = candidates(run.r0);
            const BRep wall = prism_between(cs, loops_at(cs, run.r0), ride, run.z0, run.z1, tolerance);
            std::vector<int> chosen;
            for (int f = 0; f < wall.face_count(); ++f) {
                const Surface& s = wall.m_surfaces[wall.m_faces[f].surface_index];
                const bool flat = s.kind() == Surface::Kind::Plane && s.z().cross(ride.ez).magnitude() < 1e-9;
                const double z = (s.origin() - ride.origin).dot(ride.ez);
                if (!flat || (std::abs(z - run.z0) < 1e-9 ? below : above))
                    chosen.push_back(f);
            }
            // First, as its faces look outward already: the sewing turns the others to agree with the first.
            sheets.insert(sheets.begin(), brep_sew::faces(wall, chosen));
            continue;
        }
        // The arc's heights, and at each the edge of its region.
        const int levels = 32;
        std::vector<std::vector<Candidate>> cs(levels + 1);
        std::vector<std::vector<std::vector<Piece>>> loops(levels + 1);
        for (int j = 0; j <= levels; ++j) {
            cs[j] = candidates(run.radius(double(j) / levels));
            loops[j] = loops_at(cs[j], run.radius(double(j) / levels));
        }
        // The loops that last from one end of the arc to the other keep their make-up; any others stand at the end of the lesser radius and close before the other: peaks left inside a loop of the path.
        const int small = run.r0 < run.r1 ? 0 : levels, large = levels - small;
        const size_t lasting = loops[large].size();
        for (int j = 0; j <= levels; ++j) {
            require(loops[j].size() >= lasting && loops[j].size() <= loops[small].size(), "What a carried solid of revolution sweeps changes its shape along a torus");
            for (size_t l = 0; l < lasting; ++l) {
                require(loops[j][l].size() == loops[large][l].size(), "What a carried solid of revolution sweeps changes its shape along a torus");
                for (size_t k = 0; k < loops[large][l].size(); ++k)
                    require(loops[j][l][k].candidate == loops[large][l][k].candidate, "What a carried solid of revolution sweeps changes its shape along a torus");
            }
        }
        std::vector<std::vector<Piece>> peaks(loops[small].begin() + lasting, loops[small].end());
        if (!peaks.empty()) {
            // A point at a distance r along the path's normal at t stays the nearest to the path's point at t until r reaches the radius of the least circle that touches the path there and passes through another of its points: |d|^2 / (2 d . n), d the way to the other point, which is the radius of curvature as the other point comes to t. With the path one polynomial, d is its Taylor sum at t, and d . n loses its first term exactly.
            require((small == 0 ? below : above) && axis.norm() < 1e-12 && !ride.curve.is_rational() && ride.curve.cv_count() == ride.curve.order(), "A peak inside a loop of the path is swept for a path of one polynomial span, under a flat end on the path");
            const int degree = ride.curve.degree();
            struct Reach {
                double radius, partner;
            };
            const auto reach = [&](double t, double side) {
                const std::vector<Vector> jet = ride.curve.evaluate(t, degree);
                std::vector<P2> d(degree + 1);
                for (int k = 1; k <= degree; ++k)
                    d[k] = {jet[k].dot(ride.ex), jet[k].dot(ride.ey)};
                const P2 normal = P2{-d[1].y, d[1].x} * (side / d[1].norm());
                double where = 0;
                const double radius = least(
                    [&](double step) {
                        P2 sum;
                        double den = 0, power = 1, lower = 0, factorial = 1;
                        for (int k = 1; k <= degree; ++k) {
                            factorial *= k;
                            sum = sum + d[k] * (power / factorial);
                            den += 2.0 * d[k].dot(normal) * (lower / factorial);
                            lower = k == 1 ? 1.0 : lower * step;
                            power *= step;
                        }
                        return den > 1e-12 * sum.dot(sum) ? sum.dot(sum) / den : 1e30;
                    },
                    ride.t0 - t, ride.t1 - t, 384, &where);
                return Reach{radius, t + where};
            };
            const auto angle = [&](double radius) { return (run.v0 + run.v1 < 0 ? -1.0 : 1.0) * std::acos(std::clamp((radius - run.major) / run.minor, -1.0, 1.0)); };
            const double base = run.radius(small ? 1.0 : 0.0);
            for (std::vector<Piece>& loop : peaks) {
                std::vector<Piece> split;
                for (const Piece& piece : loop) {
                    require(piece.candidate >= 2, "A peak inside a loop of the path is swept where the path's own sides bound it");
                    const double side = piece.candidate == 2 ? 1.0 : -1.0, from = std::min(piece.from, piece.to), to = std::max(piece.from, piece.to);
                    // Cut where the other point jumps (three points of the path at one distance) and where it comes to t itself (the path's curvature at its greatest).
                    std::vector<double> cuts{from};
                    const int samples = 400;
                    double before = from + (to - from) * 0.5 / samples;
                    Reach was = reach(before, side);
                    for (int i = 1; i < samples; ++i) {
                        const double t = from + (to - from) * (i + 0.5) / samples;
                        const Reach now = reach(t, side);
                        const bool jump = std::abs(now.partner - was.partner) > 20 * (to - from) / samples, fold = !jump && (was.partner - before > 0) != (now.partner - t > 0);
                        if (jump || fold) {
                            double a = before, b = t;
                            for (int it = 0; it < 60; ++it) {
                                const double mid = 0.5 * (a + b);
                                const Reach r = reach(mid, side);
                                const bool left = jump ? std::abs(r.partner - was.partner) < std::abs(r.partner - now.partner) : (r.partner - mid > 0) == (was.partner - before > 0);
                                (left ? a : b) = mid;
                            }
                            cuts.push_back(0.5 * (a + b));
                        }
                        before = t, was = now;
                    }
                    cuts.push_back(to);
                    std::vector<Piece> parts;
                    for (size_t k = 0; k + 1 < cuts.size(); ++k) {
                        const double a = cuts[k], b = cuts[k + 1];
                        require(reach(0.5 * (a + b), side).radius < run.radius(small ? 0.0 : 1.0) - 1e-6, "A peak inside a loop of the path reaches the other end of the torus");
                        parts.push_back(piece.from < piece.to ? Piece{piece.candidate, a, b} : Piece{piece.candidate, b, a});
                        sheets.push_back(brep_sew::face(lofted(
                                                            [&, a, b, side](double u, double v) {
                                                                const double t = a + (b - a) * u, top = std::max(base, reach(t, side).radius);
                                                                const double w = angle(base) + (angle(top) - angle(base)) * v, radius = run.major + run.minor * std::cos(w);
                                                                const P2 h = heading(t);
                                                                return ride.lift(centre(t) + P2{-h.y, h.x} * (side * radius), run.height((w - run.v0) / (run.v1 - run.v0)));
                                                            },
                                                            tolerance),
                                                        tolerance));
                    }
                    if (piece.from > piece.to)
                        std::reverse(parts.begin(), parts.end());
                    split.insert(split.end(), parts.begin(), parts.end());
                }
                loop = split;
            }
            for (size_t l = 0; l < peaks.size(); ++l)
                loops[small][lasting + l] = peaks[l];
        }
        for (int j = 0; j <= levels; ++j)
            loops[j].resize(j == small ? loops[j].size() : lasting);
        for (int end = 0; end < 2; ++end)
            if (end ? above : below) {
                const std::vector<std::vector<Curve>> curves = fitted(cs[end * levels], loops[end * levels], ride, run.height(end), tolerance);
                sheets.push_back(face(curves[0], {curves.begin() + 1, curves.end()}, tolerance));
            }
        std::vector<double> at(levels + 1);
        for (int j = 0; j <= levels; ++j)
            at[j] = double(j) / levels;
        for (size_t l = 0; l < lasting; ++l)
            for (size_t k = 0; k < loops[large][l].size(); ++k) {
                int spans = 4;
                for (int j = 0; j <= levels; ++j)
                    for (double worst = 1e300; spans <= 1024; spans *= 2) {
                        quintic_of(cs[j][loops[j][l][k].candidate], loops[j][l][k], ride, run.height(at[j]), spans, &worst);
                        if (worst < 0.01 * tolerance)
                            break;
                    }
                require(spans <= 1024, "The surface a carried solid of revolution sweeps could not be made within the tolerance");
                std::vector<NurbsCurve> sections;
                for (int j = 0; j <= levels; ++j)
                    sections.push_back(quintic_of(cs[j][loops[j][l][k].candidate], loops[j][l][k], ride, run.height(at[j]), spans));
                std::vector<NurbsCurve> columns;
                for (int c = 0; c < sections[0].cv_count(); ++c) {
                    std::vector<Point> points;
                    for (int j = 0; j <= levels; ++j)
                        points.push_back(sections[j].get_cv(c));
                    columns.push_back(NurbsCurve::create_interpolated(points, at));
                    require(columns.back().is_valid(), "The surface a carried solid of revolution sweeps could not be made");
                }
                NurbsSurface surface(3, false, 6, columns[0].order(), sections[0].cv_count(), columns[0].cv_count());
                surface.m_nurbsknot[0] = sections[0].m_nurbsknot;
                surface.m_nurbsknot[1] = columns[0].m_nurbsknot;
                for (int c = 0; c < sections[0].cv_count(); ++c)
                    for (int d = 0; d < columns[0].cv_count(); ++d)
                        surface.set_cv(c, d, columns[c].get_cv(d));
                require(surface.is_valid(), "The surface a carried solid of revolution sweeps could not be made");
                sheets.push_back(brep_sew::face(surface, tolerance));
            }
    }
    return brep_sew::solid(sheets, tolerance);
}

/// The spline of an odd degree with `count` even spans over [0, 1] through as many points as it has control points: at its breaks, and at even steps within its first and its last span, where a spline through its breaks alone strays most.
struct Through {
    int degree, size;
    std::vector<double> knots, sites, lu;
    std::vector<int> pivot;

    /// The degree + 1 basis functions that are not zero at x, and the first one's index.
    int basis(double x, double* values) const {
        int span = degree;
        while (span < size - 1 && knots[span + 1] <= x)
            ++span;
        double left[32], right[32];
        values[0] = 1;
        for (int j = 1; j <= degree; ++j) {
            left[j] = x - knots[span + 1 - j], right[j] = knots[span + j] - x;
            double saved = 0;
            for (int r = 0; r < j; ++r) {
                const double t = values[r] / (right[r + 1] + left[j - r]);
                values[r] = saved + right[r + 1] * t, saved = left[j - r] * t;
            }
            values[j] = saved;
        }
        return span - degree;
    }

    Through(int count, int degree) : degree(degree), size(count + degree), knots(degree + 1, 0.0), lu(size * size, 0.0), pivot(size) {
        const int inner = (degree + 1) / 2;
        for (int j = 1; j < count; ++j)
            knots.push_back(double(j) / count);
        knots.insert(knots.end(), degree + 1, 1.0);
        for (int j = 0; j < inner && count > 1; ++j)
            sites.push_back(double(j) / (inner * count));
        for (int j = count > 1 ? 1 : 0; j < (count > 1 ? count : degree); ++j)
            sites.push_back(double(j) / (count > 1 ? count : degree));
        for (int j = count > 1 ? inner - 1 : 0; j >= 0; --j)
            sites.push_back(1.0 - double(j) / (inner * count));
        for (int i = 0; i < size; ++i) {
            double values[32];
            const int first = basis(sites[i], values);
            for (int j = 0; j <= degree; ++j)
                lu[i * size + first + j] = values[j];
        }
        for (int k = 0; k < size; ++k) {
            const int below = std::min(size, k + degree + 2), beside = std::min(size, k + 2 * degree + 3);
            pivot[k] = k;
            for (int i = k + 1; i < below; ++i)
                if (std::abs(lu[i * size + k]) > std::abs(lu[pivot[k] * size + k]))
                    pivot[k] = i;
            if (pivot[k] != k)
                std::swap_ranges(lu.begin() + k * size + k, lu.begin() + k * size + beside, lu.begin() + pivot[k] * size + k);
            for (int i = k + 1; i < below; ++i) {
                const double m = lu[i * size + k] /= lu[k * size + k];
                for (int j = k + 1; j < beside; ++j)
                    lu[i * size + j] -= m * lu[k * size + j];
            }
        }
    }

    /// The control points of the spline through the `size` values that stand `stride` apart from `values`, in their place.
    void solve(double* values, int stride) const {
        for (int k = 0; k < size; ++k) {
            std::swap(values[k * stride], values[pivot[k] * stride]);
            for (int i = k + 1; i < std::min(size, k + degree + 2); ++i)
                values[i * stride] -= lu[i * size + k] * values[k * stride];
        }
        for (int k = size - 1; k >= 0; --k) {
            for (int j = k + 1; j < std::min(size, k + 2 * degree + 3); ++j)
                values[k * stride] -= lu[k * size + j] * values[j * stride];
            values[k * stride] /= lu[k * size + k];
        }
    }

    Point at(const double* cv, double x) const {
        double values[32], p[3] = {0, 0, 0};
        const int first = basis(x, values);
        for (int j = 0; j <= degree; ++j)
            for (int d = 0; d < 3; ++d)
                p[d] += values[j] * cv[(first + j) * 3 + d];
        return Point(p[0], p[1], p[2]);
    }
};

/// The spline through each of f's lines over [0, 1], as fine as brings it within a seventh of the tolerance of every line midway between its points.
Through fine(const std::function<Point(double, int)>& f, int lines, double tolerance) {
    const int degree = 5;
    for (int count = 1; count <= 4096;) {
        const Through spline(count, degree);
        std::vector<double> cv(3 * spline.size);
        double off = 0;
        for (int line = 0; line < lines; ++line) {
            for (int i = 0; i < spline.size; ++i) {
                const Point p = f(spline.sites[i], line);
                for (int d = 0; d < 3; ++d)
                    cv[i * 3 + d] = p[d];
            }
            for (int d = 0; d < 3; ++d)
                spline.solve(&cv[d], 3);
            for (int i = 0; i + 1 < spline.size; ++i) {
                const double x = 0.5 * (spline.sites[i] + spline.sites[i + 1]);
                off = std::max(off, spline.at(cv.data(), x).distance(f(x, line)));
            }
        }
        if (off <= 0.15 * tolerance)
            return spline;
        count = std::max(count + 1, static_cast<int>(std::ceil(count * std::min(2.0, 1.1 * std::pow(off / (0.15 * tolerance), 1.0 / (degree + 1))))));
    }
    throw std::runtime_error("A surface of what a carried solid sweeps could not be made within the tolerance");
}

/// The curve through f over [0, 1].
NurbsCurve threaded(const std::function<Point(double)>& f, double tolerance) {
    const Through spline = fine([&](double x, int) { return f(x); }, 1, tolerance);
    std::vector<double> cv(3 * spline.size);
    for (int i = 0; i < spline.size; ++i)
        for (int d = 0; d < 3; ++d)
            cv[i * 3 + d] = f(spline.sites[i])[d];
    for (int d = 0; d < 3; ++d)
        spline.solve(&cv[d], 3);
    NurbsCurve curve(3, false, spline.degree + 1, spline.size);
    curve.m_nurbsknot.assign(spline.knots.begin() + 1, spline.knots.end() - 1);
    for (int i = 0; i < spline.size; ++i)
        curve.set_cv(i, Point(cv[i * 3], cv[i * 3 + 1], cv[i * 3 + 2]));
    require(curve.is_valid(), "A curve of what a carried solid sweeps could not be made");
    return curve;
}

/// One piece of a face's loop: the straight line between two of its surface's parameters, or a curve given from the one to the other.
struct Side {
    P2 from, to;
    NurbsCurve curve;
    NurbsCurve pcurve{};
};

/// A face on part of a surface, within loops of sides (outer loop and optional holes) that each start where the last ends.
BRep trimmed_loops(const NurbsSurface& surface, const std::vector<std::vector<Side>>& loops, double tolerance, double micro_tol = 0.0) {
    if (micro_tol <= 0.0)
        micro_tol = 2.0 * tolerance;
    BRep b;
    b.name = "face";
    const int si = b.add_surface(Surface(surface));
    auto add_v = [&](const Point& p) {
        for (int i = 0; i < b.vertex_count(); ++i)
            if (b.m_vertices[i].point.distance(p) <= 0.5 * tolerance)
                return i;
        return b.add_vertex(p);
    };
    std::vector<std::vector<brep_make::Use>> all_uses;
    std::vector<std::unique_ptr<Curve2d>> kept_pcs;
    for (const std::vector<Side>& raw_loop : loops) {
        std::vector<Side> loop;
        for (const Side& side : raw_loop) {
            const Point anchor = loop.empty() ? surface.point_at(side.from.x, side.from.y) : surface.point_at(loop.back().to.x, loop.back().to.y);
            bool micro = (side.from - side.to).norm() <= 1e-3 && surface.point_at(side.to.x, side.to.y).distance(anchor) <= micro_tol;
            if (micro && side.curve.is_valid()) {
                const auto [t0, t1] = side.curve.domain();
                for (int s = 0; micro && s <= 8; ++s)
                    micro = side.curve.point_at(t0 + (t1 - t0) * s / 8.0).distance(anchor) <= micro_tol;
            }
            if (!micro)
                loop.push_back(side);
        }
        while (loop.size() > 2 && (loop.back().from - loop.back().to).norm() <= 1e-3 &&
               surface.point_at(loop.back().from.x, loop.back().from.y).distance(surface.point_at(loop[0].from.x, loop[0].from.y)) <= micro_tol) {
            bool micro = true;
            if (loop.back().curve.is_valid()) {
                const Point anchor = surface.point_at(loop[0].from.x, loop[0].from.y);
                const auto [t0, t1] = loop.back().curve.domain();
                for (int s = 0; micro && s <= 8; ++s)
                    micro = loop.back().curve.point_at(t0 + (t1 - t0) * s / 8.0).distance(anchor) <= micro_tol;
            }
            if (!micro)
                break;
            loop.pop_back();
        }
        if (loop.empty())
            continue;
        for (size_t k = 0; k < loop.size(); ++k) {
            Side &prev = loop[k], &next = loop[(k + 1) % loop.size()];
            if ((prev.to - next.from).norm() <= 1e-2) {
                P2 jn = (prev.to + next.from) * 0.5;
                if (!prev.curve.is_valid()) {
                    const int wp = std::abs(prev.from.y - prev.to.y) < std::abs(prev.from.x - prev.to.x) ? 0 : 1;
                    if (wp == 0) jn.y = prev.from.y; else jn.x = prev.from.x;
                }
                if (!next.curve.is_valid()) {
                    const int wn = std::abs(next.from.y - next.to.y) < std::abs(next.from.x - next.to.x) ? 0 : 1;
                    if (wn == 0) jn.y = next.from.y; else jn.x = next.from.x;
                }
                prev.to = next.from = jn;
            }
        }
        std::vector<int> corners;
        for (const Side& side : loop)
            corners.push_back(add_v(surface.point_at(side.from.x, side.from.y)));
        std::vector<brep_make::Use> uses;
        for (size_t k = 0; k < loop.size(); ++k) {
            const Side& side = loop[k];
            const int from = corners[k], to = corners[(k + 1) % loop.size()];
            const Point a(side.from.x, side.from.y, 0), c(side.to.x, side.to.y, 0);
            if (side.curve.is_valid()) {
                bool pole = from == to;
                const auto [t0, t1] = side.curve.domain();
                for (int s = 0; pole && s <= 8; ++s)
                    pole = side.curve.point_at(t0 + (t1 - t0) * s / 8.0).distance(b.m_vertices[from].point) <= 2.0 * tolerance;
                if (pole) {
                    if ((side.from - side.to).norm() > 1e-12)
                        uses.push_back({b.add_edge(-1, from, to), BRepOrientation::Forward, a, c, true});
                    continue;
                }
                NurbsCurve c3 = side.curve;
                c3.set_cv(0, b.m_vertices[from].point);
                c3.set_cv(c3.cv_count() - 1, b.m_vertices[to].point);
                const Curve2d* given = nullptr;
                if (side.pcurve.is_valid()) {
                    NurbsCurve pc = side.pcurve;
                    pc.set_cv(0, a);
                    pc.set_cv(pc.cv_count() - 1, c);
                    kept_pcs.push_back(std::make_unique<Curve2d>(pc));
                    given = kept_pcs.back().get();
                }
                uses.push_back({b.add_edge(b.add_curve_3d(c3), from, to), BRepOrientation::Forward, a, c, false, given});
                continue;
            }
            const int way = std::abs(side.from.y - side.to.y) < std::abs(side.from.x - side.to.x) ? 0 : 1;
            const double start = way ? side.from.y : side.from.x, end = way ? side.to.y : side.to.x;
            if (std::abs(end - start) <= 1e-12)
                continue;
            NurbsCurve line = surface.iso_curve(way, way ? side.from.x : side.from.y);
            line.trim(std::min(start, end), std::max(start, end));
            bool pole = from == to;
            for (int s = 1; pole && s <= 8; ++s) {
                const auto [t0, t1] = line.domain();
                pole = line.point_at(t0 + (t1 - t0) * s / 8.0).distance(b.m_vertices[from].point) <= 2.0 * tolerance;
            }
            if (pole)
                uses.push_back({b.add_edge(-1, from, to), BRepOrientation::Forward, a, c, true});
            else {
                const int vs = start < end ? from : to, ve = start < end ? to : from;
                line.set_cv(0, b.m_vertices[vs].point);
                line.set_cv(line.cv_count() - 1, b.m_vertices[ve].point);
                uses.push_back({b.add_edge(b.add_curve_3d(line), vs, ve), start < end ? BRepOrientation::Forward : BRepOrientation::Reversed, a, c, true});
            }
        }
        if (!uses.empty())
            all_uses.push_back(std::move(uses));
    }
    b.add_shell({brep_make::face(b, si, all_uses, tolerance)});
    brep_make::checked(b, "The face");
    return b;
}

BRep trimmed(const NurbsSurface& surface, const std::vector<Side>& loop, double tolerance) {
    return trimmed_loops(surface, {loop}, tolerance);
}

/// The surface through f over the unit square: a spline each way through f on a grid, as fine each way as brings the spline through f along nine lines of that way within a seventh of the tolerance of f midway between its points. Where f is `straight` in its second parameter the surface is ruled there.
NurbsSurface lofted(const std::function<Point(double, double)>& f, double tolerance, bool straight) {
    const auto through = [&](int way) {
        return fine([&](double x, int line) { return way == 0 ? f(x, line / 8.0) : f(line / 8.0, x); }, 9, tolerance);
    };
    const Through along = through(0);
    const Through across = straight ? Through(1, 1) : through(1);
    const int rows = along.size, n = across.size;
    std::vector<double> cv(rows * n * 3);
    for (int i = 0; i < rows; ++i)
        for (int j = 0; j < n; ++j) {
            const Point p = f(along.sites[i], across.sites[j]);
            for (int d = 0; d < 3; ++d)
                cv[(i * n + j) * 3 + d] = p[d];
        }
    // A side that is one point keeps one control point.
    const auto side_index = [&](int side, int k) { return side == 0 ? k : side == 1 ? (rows - 1) * n + k : side == 2 ? k * n : k * n + n - 1; };
    bool one[4];
    for (int side = 0; side < 4; ++side) {
        one[side] = true;
        for (int k = 1; k < (side < 2 ? n : rows); ++k)
            for (int d = 0; d < 3; ++d)
                one[side] = one[side] && std::abs(cv[side_index(side, k) * 3 + d] - cv[side_index(side, 0) * 3 + d]) < 1e-13;
    }
    for (int j = 0; j < n; ++j)
        for (int d = 0; d < 3; ++d)
            along.solve(&cv[j * 3 + d], n * 3);
    for (int i = 0; i < rows; ++i)
        for (int d = 0; d < 3; ++d)
            across.solve(&cv[i * n * 3 + d], 3);
    for (int side = 0; side < 4; ++side)
        for (int k = 1; one[side] && k < (side < 2 ? n : rows); ++k)
            for (int d = 0; d < 3; ++d)
                cv[side_index(side, k) * 3 + d] = cv[side_index(side, 0) * 3 + d];
    NurbsSurface surface(3, false, along.degree + 1, across.degree + 1, rows, n);
    surface.m_nurbsknot[0].assign(along.knots.begin() + 1, along.knots.end() - 1);
    surface.m_nurbsknot[1].assign(across.knots.begin() + 1, across.knots.end() - 1);
    for (int i = 0; i < rows; ++i)
        for (int j = 0; j < n; ++j)
            surface.set_cv(i, j, Point(cv[(i * n + j) * 3], cv[(i * n + j) * 3 + 1], cv[(i * n + j) * 3 + 2]));
    require(surface.is_valid(), "A surface of what a carried solid sweeps could not be made");
    for (int i = 0; i < 8; ++i)
        for (int j = 0; j < 8; ++j)
            require(surface.point_at((i + 0.37) / 8, (j + 0.61) / 8).distance(f((i + 0.37) / 8, (j + 0.61) / 8)) <= 0.4 * tolerance, "A surface of what a carried solid sweeps could not be made within the tolerance");
    return surface;
}

/// A bull-nose mill in the frame: a cylinder about the axis `a` through `foot`, the middle of its flat end, the end's corner rounded by a quarter torus; e1 and e2 square to the axis, e1 toward the frame's x.
struct Mill {
    Vector foot, a, e1, e2;
    double major = 0, minor = 0, top = 0;
    Vector spoke(double angle) const { return e1 * std::cos(angle) + e2 * std::sin(angle); }
    Vector torus(double angle, double v) const { return foot + a * (minor - minor * std::sin(v)) + spoke(angle) * (major + minor * std::cos(v)); }
    Vector side(double angle, double height) const { return foot + a * height + spoke(angle) * (major + minor); }
};

bool mill(const BRep& solid, const Ride& ride, Mill& m) {
    if (solid.face_count() != 4)
        return false;
    const Surface* cylinder = nullptr;
    const Surface* torus = nullptr;
    std::vector<const Surface*> planes;
    for (const BRepFace& f : solid.m_faces) {
        const Surface& s = solid.m_surfaces[f.surface_index];
        if (s.kind() == Surface::Kind::Cylinder)
            cylinder = &s;
        else if (s.kind() == Surface::Kind::Torus)
            torus = &s;
        else if (s.kind() == Surface::Kind::Plane)
            planes.push_back(&s);
    }
    if (!cylinder || !torus || planes.size() != 2)
        return false;
    const Vector z = cylinder->z();
    const double d0 = (planes[0]->origin() - torus->origin()).dot(z), d1 = (planes[1]->origin() - torus->origin()).dot(z);
    const bool first = std::abs(std::abs(d0) - torus->minor()) < 1e-9 && d0 * d1 < 0;
    const double low = first ? d0 : d1, high = first ? d1 : d0;
    if (std::abs(std::abs(low) - torus->minor()) > 1e-9 || low * high >= 0 || torus->z().cross(z).magnitude() > 1e-9 || planes[0]->z().cross(z).magnitude() > 1e-9 || planes[1]->z().cross(z).magnitude() > 1e-9 ||
        (cylinder->origin() - torus->origin()).cross(z).magnitude() > 1e-9 || std::abs(cylinder->radius() - torus->radius() - torus->minor()) > 1e-9)
        return false;
    const auto local = [&](const Vector& v) { return Vector(v.dot(ride.ex), v.dot(ride.ey), v.dot(ride.ez)); };
    m.a = local(z * (low < 0 ? 1.0 : -1.0));
    m.major = torus->radius(), m.minor = torus->minor(), m.top = m.minor + std::abs(high);
    m.foot = local(torus->origin() - ride.origin) - m.a * m.minor;
    const Vector x(1, 0, 0), across = x - m.a * x.dot(m.a);
    if (across.magnitude() < 1e-6)
        return false;
    m.e1 = across.normalized(), m.e2 = m.a.cross(m.e1);
    double volume = 3.14159265358979323846 * std::pow(m.major + m.minor, 2) * (m.top - m.minor);
    for (int k = 0; k < 256; ++k) {
        const auto g = [&](double v) { return std::pow(m.major + m.minor * std::cos(v), 2) * m.minor * std::cos(v); };
        const double a = 1.5707963267948966 * k / 256, b = 1.5707963267948966 * (k + 1) / 256;
        volume += 3.14159265358979323846 * (b - a) / 6.0 * (g(a) + g(b) + 4.0 * g(0.5 * (a + b)));
    }
    return std::abs(volume - solid.volume_exact(1e-9)) < 1e-6 * volume;
}

/// What a bull-nose mill that leans the way it goes sweeps. In the frame a point q moves as u(q) = (1 - k q.y, k q.x, 0), k the path's curvature there. The mill touches what it sweeps where its normal is square to u: on its side along spoke = +-(a x u) / |a x u| at each height, on its torus at tan v = spoke . u(C) / (a . u(C) + k R spoke . (a x z)) about the torus's centre C, of major radius R; its flat end trails all over and its top leads all over. The surfaces through those curves, what the trailing arc of the top's rim sweeps, the mill's trailing part where the path starts and its leading part where the path ends bound the solid.
BRep carried_mill(const Mill& m, const Ride& ride, double tolerance) {
    const double pi = 3.14159265358979323846, radius = m.major + m.minor;
    const Vector up(0, 0, 1), centre = m.foot + m.a * m.minor;
    const auto flow = [](const Vector& q, double k) { return Vector(1.0 - k * q[1], k * q[0], 0.0); };
    const auto bend = [&](double t) {
        const Ride::At a = ride.at(t);
        return a.turn / a.speed;
    };
    const auto time = [&](double f) { return ride.t0 + (ride.t1 - ride.t0) * f; };
    const auto world = [&](const Vector& q, double t) {
        const P2 p = ride.place({q[0], q[1]}, t);
        return ride.lift(p, q[2]);
    };
    // The angle about the axis where the side touches at a height: to the left (+1) or the right (-1) of the way.
    const auto touch = [&](double height, double k, double sign) {
        const Vector s = m.a.cross(flow(m.foot + m.a * height, k)).normalized() * sign;
        return std::atan2(s.dot(m.e2), s.dot(m.e1));
    };
    const auto dip = [&](double angle, double k) {
        const Vector s = m.spoke(angle);
        return std::atan2(s.dot(flow(centre, k)), m.a.dot(flow(centre, k)) + k * m.major * s.dot(m.a.cross(up)));
    };
    double reach = 0;
    for (int i = 0; i <= 64; ++i) {
        const double k = bend(time(i / 64.0));
        for (int j = 0; j < 32; ++j) {
            const double angle = 2 * pi * j / 32;
            for (const Vector& q : {m.foot + m.spoke(angle) * m.major, m.foot + m.a * m.top + m.spoke(angle) * radius}) {
                require(m.a.dot(flow(q, k)) > 1e-6, "A carried mill is swept where it leans the way it goes, its flat end trailing and its top leading");
                reach = std::max(reach, std::hypot(q[0], q[1]));
            }
            require(m.a.dot(flow(centre, k)) + k * m.major * m.spoke(angle).dot(m.a.cross(up)) > 1e-6, "A carried mill is swept where it leans the way it goes, its flat end trailing and its top leading");
        }
        require(std::abs(k) * reach < 1.0, "A carried mill is swept where the path bends wider than the mill reaches");
    }
    const double k0 = bend(ride.t0), k1 = bend(ride.t1), low = m.minor, high = m.top;
    const auto lerp = [](double a, double b, double f) { return a + (b - a) * f; };
    std::vector<std::function<Point(double, double)>> patches;
    for (double sign : {1.0, -1.0})
        patches.push_back([=](double u, double v) {
            const double t = time(u), h = lerp(low, high, v);
            return world(m.side(touch(h, bend(t), sign), h), t);
        });
    patches.push_back([=](double u, double v) {
        const double t = time(u), k = bend(t), angle = lerp(touch(low, k, -1), touch(low, k, 1), v);
        return world(m.torus(angle, dip(angle, k)), t);
    });
    patches.push_back([=](double u, double v) {
        const double t = time(u), k = bend(t);
        return world(m.side(lerp(touch(high, k, 1), touch(high, k, -1) + 2 * pi, v), high), t);
    });
    // Where the path starts, the mill's trailing part: the back of its side, the back of its torus and the torus under the curve it touches along.
    patches.push_back([=](double u, double v) {
        const double h = lerp(low, high, v);
        return world(m.side(lerp(touch(h, k0, 1), touch(h, k0, -1) + 2 * pi, u), h), ride.t0);
    });
    patches.push_back([=](double u, double v) { return world(m.torus(lerp(touch(low, k0, 1), touch(low, k0, -1) + 2 * pi, u), lerp(0, 0.5 * pi, v)), ride.t0); });
    patches.push_back([=](double u, double v) {
        const double angle = lerp(touch(low, k0, -1), touch(low, k0, 1), u);
        return world(m.torus(angle, lerp(dip(angle, k0), 0.5 * pi, v)), ride.t0);
    });
    // Where it ends, the leading part: the front of the side, and the torus above the curve.
    patches.push_back([=](double u, double v) {
        const double h = lerp(low, high, v);
        return world(m.side(lerp(touch(h, k1, -1), touch(h, k1, 1), u), h), ride.t1);
    });
    patches.push_back([=](double u, double v) {
        const double angle = lerp(touch(low, k1, -1), touch(low, k1, 1), u);
        return world(m.torus(angle, lerp(0, dip(angle, k1), v)), ride.t1);
    });
    const auto disc = [&](const Vector& middle, double r, double from, double to, double t) {
        const Ride::At a = ride.at(t);
        const auto turned = [&](const Vector& v) { return ride.ex * (a.T.x * v[0] + a.N.x * v[1]) + ride.ey * (a.T.y * v[0] + a.N.y * v[1]) + ride.ez * v[2]; };
        const Point c = world(middle, t);
        return face({Curve::circle(c, turned(m.e1), turned(m.e2), r, from, to), Curve::circle(c, turned(m.e1), turned(m.e2), r, to, from + 2 * pi)}, {}, tolerance);
    };
    // The top first, as it looks outward already: the sewing turns the others to agree with the first.
    std::vector<BRep> sheets{disc(m.foot + m.a * high, radius, touch(high, k1, -1), touch(high, k1, 1), ride.t1), disc(m.foot, m.major, touch(low, k0, -1), touch(low, k0, 1), ride.t0)};
    for (const auto& patch : patches)
        sheets.push_back(brep_sew::face(lofted(patch, tolerance), tolerance));
    return brep_sew::solid(sheets, tolerance);
}

/// A ring standing across the path like a wheel: a torus about the frame's y through (0, 0, height).
struct Ring {
    double major = 0, minor = 0, height = 0;
    Vector at(double around, double about) const { return Vector((major + minor * std::cos(about)) * std::cos(around), minor * std::sin(about), height + (major + minor * std::cos(about)) * std::sin(around)); }
    /// Negative inside the ring, zero on it.
    double depth(const Vector& q) const { return std::pow(std::hypot(q[0], q[2] - height) - major, 2) + q[1] * q[1] - minor * minor; }
};

bool ring(const BRep& solid, const Ride& ride, Ring& r) {
    if (solid.face_count() != 1 || solid.m_surfaces[solid.m_faces[0].surface_index].kind() != Surface::Kind::Torus)
        return false;
    const Surface& s = solid.m_surfaces[solid.m_faces[0].surface_index];
    const Vector d = s.origin() - ride.origin;
    r.major = s.radius(), r.minor = s.minor(), r.height = d.dot(ride.ez);
    return s.z().cross(ride.ey).magnitude() < 1e-9 && std::abs(d.dot(ride.ex)) < 1e-9 && std::abs(d.dot(ride.ey)) < 1e-9 && r.major > r.minor;
}

/// What a ring standing across the path like a wheel sweeps. In the frame a point q moves as u(q) = (1 - k q.y, k q.x, 0), so the ring's normal is square to u on its highest and lowest circles about the tube, and on the two circles round the ring at tan(about) = -1 / (k R), one to either side. Each of those two is a front and a back half, which sweep the same wall where the path's bend k is even; where k grows the front half's wall lies further left by about 2/3 k' x^3 at the half-width x, the back half's further right, and the wall that lies outermost bounds the solid. The other is left only at one end of the path: under the ring where it starts or stops, up to where it crosses the ring's own flank, which bounds the solid from there to the outer wall.
BRep carried_ring(const Ring& ring, const Ride& ride, double tolerance) {
    const double pi = 3.14159265358979323846, half = 0.5 * pi;
    const auto bend = [&](double t) {
        const Ride::At a = ride.at(t);
        return a.turn / a.speed;
    };
    // A point of the frame at t, and a point seen from the frame at t: both along the path's plane's own axes.
    const auto placed = [&](const Vector& q, double t) {
        const P2 p = ride.place({q[0], q[1]}, t);
        return Vector(p.x, p.y, q[2]);
    };
    const auto seen = [&](const Vector& w, double t) {
        const P2 p = ride.local({w[0], w[1]}, t);
        return Vector(p.x, p.y, w[2]);
    };
    const auto lifted = [&](const Vector& w) { return ride.lift({w[0], w[1]}, w[2]); };
    const auto lerp = [](double a, double b, double f) { return a + (b - a) * f; };
    // Where the ring touches what it sweeps to the left (+1) or the right (-1), about the tube.
    const auto touch = [&](double t, double side) { return std::atan2(1.0, -bend(t) * ring.major) - (side < 0 ? pi : 0.0); };
    const auto wall = [&](double t, double around, double side) { return placed(ring.at(around, touch(t, side)), t); };
    const int samples = 128;
    double grows = -1e300, lessens = 1e300;
    for (int i = 0; i <= samples; ++i) {
        const double t = lerp(ride.t0, ride.t1, double(i) / samples), k = bend(t);
        require(std::abs(k) * std::hypot(ring.major + ring.minor, ring.minor) < 1.0, "A carried ring is swept where the path bends wider than the ring reaches");
        if (i < samples) {
            const double next = lerp(ride.t0, ride.t1, double(i + 1) / samples);
            const double gap = (bend(next) - k) / (ride.at(next).c - ride.at(t).c).norm() * std::pow(ring.major + ring.minor, 3);
            grows = std::max(grows, gap), lessens = std::min(lessens, gap);
        }
    }
    const bool even = std::max(grows, -lessens) < 0.01 * tolerance;
    require(even || grows < 0 || lessens > 0, "A carried ring is swept where the path's bend only grows or only lessens along it");
    const double growth = even ? 0.0 : lessens > 0 ? 1.0 : -1.0;
    // The ring's skin at t over a half of the way round it and between two angles about the tube; the angle about the tube first, so that the surface looks outward.
    const auto skin = [=](double t, double from, double to, double low, double high) {
        return [=](double u, double v) { return lifted(placed(ring.at(lerp(from, to, v), lerp(low, high, u)), t)); };
    };
    std::vector<std::function<Point(double, double)>> patches;
    for (double around : {-half, half})
        patches.push_back([=](double u, double v) {
            const double t = lerp(ride.t0, ride.t1, u);
            return lifted(placed(ring.at(around, lerp(touch(t, -1), touch(t, 1), v)), t));
        });
    for (double side : {1.0, -1.0}) {
        const double from = side * growth > 0 ? -half : half;
        patches.push_back([=](double u, double v) { return lifted(wall(lerp(ride.t0, ride.t1, u), lerp(from, from + pi, v), side)); });
    }
    std::vector<BRep> sheets;
    // Where the path ends, the front of the ring, and where it starts, the back: each put first, as it looks outward, and the sewing turns the others to agree with the first.
    for (int end = 1; end >= 0; --end) {
        const double stop = end ? ride.t1 : ride.t0, way = end ? -1.0 : 1.0, side = end ? -growth : growth, about = touch(stop, side);
        const auto cap = skin(stop, end ? -half : half, end ? half : half + pi, touch(stop, -1), touch(stop, 1));
        patches.push_back(cap);
        // The half that sweeps the inner wall on this side runs on under the ring where it stops (the front half where the path ends, the back half where it starts), touching it along its circle there and, between two heights, standing off it as far as where it crosses the ring's flank: between those the wall bounds the solid, and the flank from the crossing round to the outer wall's circle. The heights are taken where the wall stands a twentieth of the tolerance off the ring at most.
        const double window = std::min(ride.t1 - ride.t0, 3.0 * (ring.major + ring.minor) / ride.at(stop).speed);
        const auto moving = [=](double around) { return end ? around : pi - around; };
        const auto under = [=](double t, double around) { return ring.depth(seen(wall(t, moving(around), side), stop)); };
        // How far back along the path the moving half at a height comes beside the still half's circle.
        const auto beside_at = [=](double around, double which) {
            const auto ahead = [=](double step) { return seen(wall(stop + way * step, moving(around), which), stop)[0]; };
            const double start = ahead(0);
            if (std::abs(start) < 1e-9 * ring.major)
                return 0.0;
            require((ahead(window) + start) * start < 0, "A carried ring is swept along a path longer than the ring is wide");
            double near = 0, beside = window;
            for (int it = 0; it < 50; ++it) {
                const double mid = 0.5 * (near + beside);
                ((ahead(mid) + start) * start > 0 ? near : beside) = mid;
            }
            return beside;
        };
        if (even) {
            // One wall for both halves: where the path ends the front half's wall runs on from the back half's circle to its own.
            for (double each : {1.0, -1.0}) {
                const auto known = std::make_shared<std::map<double, double>>();
                sheets.push_back(brep_sew::face(lofted(
                                                    [=](double u, double v) {
                                                        const auto [it, fresh] = known->try_emplace(v);
                                                        if (fresh)
                                                            it->second = beside_at(lerp(-half, half, v), each);
                                                        return lifted(wall(stop + way * it->second * (1 - u), moving(lerp(-half, half, v)), each));
                                                    },
                                                    tolerance),
                                                tolerance));
                if (!end)
                    sheets.pop_back();
            }
            sheets.insert(sheets.begin(), brep_sew::face(lofted(cap, tolerance), tolerance));
            continue;
        }
        // How far back along the path the wall at a height crosses the ring's flank, and how far off the ring it stands before: it stands off most somewhere short of where it comes beside the still half's own circle, under which it lies.
        const auto crossing = [=](double around, double& stands) {
            const double beside = beside_at(around, side), golden = 0.5 * (std::sqrt(5.0) - 1.0);
            stands = 0;
            if (beside == 0)
                return 0.0;
            require(under(stop + way * beside, around) < 0, "A carried ring is swept where the path's bend only grows or only lessens along it");
            double low = 0, high = beside, x1 = high - golden * (high - low), x2 = low + golden * (high - low), f1 = under(stop + way * x1, around), f2 = under(stop + way * x2, around);
            for (int it = 0; it < 40; ++it) {
                if (f1 > f2)
                    high = x2, x2 = x1, f2 = f1, x1 = high - golden * (high - low), f1 = under(stop + way * x1, around);
                else
                    low = x1, x1 = x2, f1 = f2, x2 = low + golden * (high - low), f2 = under(stop + way * x2, around);
            }
            stands = std::max(0.0, std::max(f1, f2));
            double before = 0.5 * (low + high), after = beside;
            for (int it = 0; it < 60; ++it) {
                const double mid = 0.5 * (before + after);
                (under(stop + way * mid, around) < 0 ? after : before) = mid;
            }
            return 0.5 * (before + after);
        };
        const double least_stand = 0.1 * ring.minor * tolerance;
        double stands = 0, tip = 0, top = half;
        crossing(0.0, stands);
        if (stands < least_stand) {
            sheets.insert(sheets.begin(), brep_sew::face(lofted(cap, tolerance), tolerance));
            continue;
        }
        for (int it = 0; it < 60; ++it) {
            const double mid = 0.5 * (tip + top);
            crossing(mid, stands);
            (stands < least_stand ? top : tip) = mid;
        }
        const auto known = std::make_shared<std::map<double, double>>();
        const auto back = [=](double v) {
            const auto [it, fresh] = known->try_emplace(v);
            if (fresh) {
                double stands = 0;
                it->second = crossing(lerp(-tip, tip, v), stands);
            }
            return it->second;
        };
        double span = 0;
        for (int i = 0; i <= 32; ++i)
            span = std::max(span, 1.1 * back(i / 32.0));
        // The wall under the ring: from its circle on the ring back to the crossing.
        const auto inner = [=](double u, double v) { return lifted(wall(stop + way * span * (1 - u), moving(lerp(-tip, tip, v)), side)); };
        const NurbsCurve crossed = threaded([=](double v) { return inner(1 - back(v) / span, v); }, tolerance);
        NurbsCurve crossed_back = crossed;
        crossed_back.reverse();
        const double u0 = 1 - back(0) / span, u1 = 1 - back(1) / span;
        sheets.push_back(trimmed(lofted(inner, tolerance), {{{1, 0}, {1, 1}, {}}, {{1, 1}, {u1, 1}, {}}, {{u1, 1}, {u0, 0}, crossed_back}, {{u0, 0}, {1, 0}, {}}}, tolerance));
        // The flank: round the ring by the half that is still from the one height to the other, and about the tube from the circle to the crossing. Its edge runs along the circle, then along the wall's edge at one height to the crossing, along the crossing, and back along the wall's edge at the other height.
        const double middle = end ? pi : 0.0, reach = pi - tip;
        const auto angles = [=](double v) {
            const Vector w = inner(1 - back(v) / span, v) - ride.origin, q = seen(Vector(w.dot(ride.ex), w.dot(ride.ey), w.dot(ride.ez)), stop);
            return P2{middle + std::remainder(std::atan2(q[2] - ring.height, q[0]) - middle, 2 * pi), about + std::remainder(std::atan2(q[1], std::hypot(q[0], q[2] - ring.height) - ring.major) - about, 2 * pi)};
        };
        double a0 = middle - reach, a1 = middle + reach, b0 = about, b1 = about;
        for (int i = 0; i <= 32; ++i) {
            const P2 at = angles(i / 32.0);
            a0 = std::min(a0, at.x), a1 = std::max(a1, at.x), b0 = std::min(b0, at.y), b1 = std::max(b1, at.y);
        }
        a0 -= 0.02, a1 += 0.02, b0 -= 0.02, b1 += 0.02;
        const auto uv = [=](const P2& at) { return P2{(at.y - b0) / (b1 - b0), (at.x - a0) / (a1 - a0)}; };
        // Along the wall's edges at its two heights: from the ring to the crossing at the height the circle's run ends on, from the crossing to the ring at the other.
        const double out = end ? 0.0 : 1.0;
        const NurbsCurve leave = threaded([=](double x) { return inner(1 - back(out) / span * x, out); }, tolerance), arrive = threaded([=](double x) { return inner(1 - back(1 - out) / span * (1 - x), 1 - out); }, tolerance);
        const P2 p0 = uv({middle - reach, about}), p1 = uv({middle - half, about}), p2 = uv({middle + half, about}), p3 = uv({middle + reach, about}), left = uv(angles(out)), came = uv(angles(1 - out));
        sheets.push_back(trimmed(lofted(skin(stop, a0, a1, b0, b1), tolerance), {{p0, p1, {}}, {p1, p2, {}}, {p2, p3, {}}, {p3, left, leave}, {left, came, end ? crossed : crossed_back}, {came, p0, arrive}}, tolerance));
        // The cap, its side here in three: below the wall, along it and above it.
        const double low = (half - tip) / pi, high = (half + tip) / pi;
        std::vector<Side> rim{{{0, 0}, {1, 0}, {}}};
        if (side > 0)
            rim.insert(rim.end(), {{{1, 0}, {1, low}, {}}, {{1, low}, {1, high}, {}}, {{1, high}, {1, 1}, {}}, {{1, 1}, {0, 1}, {}}, {{0, 1}, {0, 0}, {}}});
        else
            rim.insert(rim.end(), {{{1, 0}, {1, 1}, {}}, {{1, 1}, {0, 1}, {}}, {{0, 1}, {0, high}, {}}, {{0, high}, {0, low}, {}}, {{0, low}, {0, 0}, {}}});
        sheets.insert(sheets.begin(), trimmed(lofted(cap, tolerance), rim, tolerance));
    }
    // Nothing of what bounds the solid may lie inside the ring at any of its places.
    for (const auto& patch : patches)
        for (int i = 0; i < 5; ++i)
            for (int j = 0; j < 5; ++j) {
                const Vector w = patch((i + 0.5) / 5, (j + 0.5) / 5) - ride.origin, here(w.dot(ride.ex), w.dot(ride.ey), w.dot(ride.ez));
                for (int k = 0; k <= 512; ++k)
                    require(ring.depth(seen(here, lerp(ride.t0, ride.t1, k / 512.0))) > -1e-6 * ring.minor * ring.minor, "A carried ring passes back over what it swept");
            }
    for (size_t i = 0; i + 2 < patches.size(); ++i)
        sheets.push_back(brep_sew::face(lofted(patches[i], tolerance), tolerance));
    return brep_sew::solid(sheets, tolerance);
}

/// A convex solid with flat faces: its corners, each face's corners in order round its outward normal, and for each edge the two faces it joins.
struct Polytope {
    std::vector<Point> corners;
    std::vector<std::vector<int>> faces;
    std::vector<Vector> normals;
    std::vector<std::array<int, 4>> edges; // corner, corner, face, face
    int edge(int a, int b) const {
        for (size_t e = 0; e < edges.size(); ++e)
            if ((edges[e][0] == a && edges[e][1] == b) || (edges[e][0] == b && edges[e][1] == a))
                return static_cast<int>(e);
        return -1;
    }
};

bool polytope(const BRep& solid, Polytope& p) {
    for (const BRepVertex& v : solid.m_vertices)
        p.corners.push_back(v.point);
    for (int f = 0; f < solid.face_count(); ++f) {
        const BRepFace& face = solid.m_faces[f];
        const Surface& s = solid.m_surfaces[face.surface_index];
        if (s.kind() != Surface::Kind::Plane || face.wires.size() != 1)
            return false;
        const Vector n = s.z() * (solid.face_orientation(f) == BRepOrientation::Forward ? 1.0 : -1.0);
        std::vector<int> loop;
        for (const BRepRef& er : solid.m_wires[face.wires[0].index].edges) {
            const BRepEdge& e = solid.m_edges[er.index];
            if (e.degenerated || solid.m_curves_3d[e.curve_3d_index].kind() != Curve::Kind::Line)
                return false;
            loop.push_back(er.orientation == BRepOrientation::Forward ? e.start_vertex : e.end_vertex);
        }
        if (loop.size() < 3)
            return false;
        Vector turn(0, 0, 0);
        for (size_t k = 0; k < loop.size(); ++k)
            turn += (p.corners[loop[k]] - p.corners[loop[0]]).cross(p.corners[loop[(k + 1) % loop.size()]] - p.corners[loop[0]]);
        if (turn.dot(n) < 0)
            std::reverse(loop.begin(), loop.end());
        for (const Point& c : p.corners)
            if ((c - p.corners[loop[0]]).dot(n) > 1e-9)
                return false;
        p.faces.push_back(loop);
        p.normals.push_back(n);
    }
    for (size_t f = 0; f < p.faces.size(); ++f)
        for (size_t k = 0; k < p.faces[f].size(); ++k) {
            const int a = p.faces[f][k], b = p.faces[f][(k + 1) % p.faces[f].size()], e = p.edge(a, b);
            if (e < 0)
                p.edges.push_back({a, b, static_cast<int>(f), -1});
            else if (p.edges[e][3] < 0)
                p.edges[e][3] = static_cast<int>(f);
            else
                return false;
        }
    return std::all_of(p.edges.begin(), p.edges.end(), [](const std::array<int, 4>& e) { return e[3] >= 0; });
}

BRep driven_general(const Polytope& p, const std::function<Xform(double)>& motion, double from, double to, double tolerance) {
    struct Mat34 {
        double m[12]{};
        Point pt(const Point& q) const {
            return Point(m[0] * q[0] + m[3] * q[1] + m[6] * q[2] + m[9],
                         m[1] * q[0] + m[4] * q[1] + m[7] * q[2] + m[10],
                         m[2] * q[0] + m[5] * q[1] + m[8] * q[2] + m[11]);
        }
        Vector vel(const Point& q) const {
            return Vector(m[0] * q[0] + m[3] * q[1] + m[6] * q[2] + m[9],
                          m[1] * q[0] + m[4] * q[1] + m[7] * q[2] + m[10],
                          m[2] * q[0] + m[5] * q[1] + m[8] * q[2] + m[11]);
        }
        Vector vec(const Vector& v) const {
            return Vector(m[0] * v[0] + m[3] * v[1] + m[6] * v[2],
                          m[1] * v[0] + m[4] * v[1] + m[7] * v[2],
                          m[2] * v[0] + m[5] * v[1] + m[8] * v[2]);
        }
        Point inv_pt(const Point& w) const {
            const double dx = w[0] - m[9], dy = w[1] - m[10], dz = w[2] - m[11];
            return Point(m[0] * dx + m[1] * dy + m[2] * dz,
                         m[3] * dx + m[4] * dy + m[5] * dz,
                         m[6] * dx + m[7] * dy + m[8] * dz);
        }
    };
    const auto mat_at = [&](double t) {
        const Xform xf = motion(t);
        Mat34 r;
        for (int c = 0; c < 4; ++c)
            for (int row = 0; row < 3; ++row)
                r.m[c * 3 + row] = xf(row, c);
        return r;
    };
    struct MJet {
        Mat34 m0, d1, d2;
    };
    const double hj1 = 2e-4 * (to - from), hj2 = 1e-3 * (to - from);
    const auto jet_at = [&](double t, bool with_d2 = false) {
        const Mat34 m0 = mat_at(t);
        const Mat34 a_m2 = mat_at(t - 2 * hj1), a_m1 = mat_at(t - hj1), a_p1 = mat_at(t + hj1), a_p2 = mat_at(t + 2 * hj1);
        MJet j{m0, {}, {}};
        for (int k = 0; k < 12; ++k)
            j.d1.m[k] = ((a_m2.m[k] - a_p2.m[k]) + 8.0 * (a_p1.m[k] - a_m1.m[k])) / (12.0 * hj1);
        if (with_d2) {
            const Mat34 b_m2 = mat_at(t - 2 * hj2), b_m1 = mat_at(t - hj2), b_p1 = mat_at(t + hj2), b_p2 = mat_at(t + 2 * hj2);
            for (int k = 0; k < 12; ++k)
                j.d2.m[k] = (-30.0 * m0.m[k] + 16.0 * (b_p1.m[k] + b_m1.m[k]) - (b_p2.m[k] + b_m2.m[k])) / (12.0 * hj2 * hj2);
        }
        return j;
    };
    const auto lead_q = [&](const MJet& j, int f, const Point& q) {
        return j.m0.vec(p.normals[f]).dot(j.d1.vel(q));
    };
    const auto accel_q = [&](const MJet& j, int f, const Point& q) {
        const Vector n = j.m0.vec(p.normals[f]), dn = j.d1.vec(p.normals[f]);
        return -2.0 * dn.dot(j.d1.vel(q)) - n.dot(j.d2.vel(q));
    };

    for (size_t f = 0; f < p.faces.size(); ++f) {
        bool all_slide = true;
        for (int i = 0; i <= 32 && all_slide; ++i) {
            const MJet j = jet_at(from + (to - from) * (i + 0.37) / 33.0);
            double most = 0, fastest = 0;
            for (int c : p.faces[f]) {
                most = std::max(most, std::abs(lead_q(j, static_cast<int>(f), p.corners[c])));
                fastest = std::max(fastest, j.d1.vel(p.corners[c]).magnitude());
            }
            all_slide = most <= 1e-9 * fastest;
        }
        require(!all_slide, "A face of a driven solid slides in its own plane");
    }

    const int nf = static_cast<int>(p.faces.size()), ne = static_cast<int>(p.edges.size());
    std::vector<double> body_off(nf);
    Point body_c(0, 0, 0);
    for (const Point& c : p.corners)
        body_c = body_c + Vector(c[0], c[1], c[2]) * (1.0 / p.corners.size());
    double body_rad = 0;
    for (const Point& c : p.corners)
        body_rad = std::max(body_rad, c.distance(body_c));
    for (int f = 0; f < nf; ++f)
        body_off[f] = (p.corners[p.faces[f][0]] - Point(0, 0, 0)).dot(p.normals[f]);

    const int K = 256;
    struct Pose {
        double t;
        Point center;
        std::vector<Vector> nw;
        std::vector<double> off;
    };
    std::vector<Pose> poses(K + 1);
    double max_step = 0;
    std::vector<Point> prev_pts;
    for (int k = 0; k <= K; ++k) {
        const double tk = from + (to - from) * k / K;
        const Mat34 mk = mat_at(tk);
        poses[k].t = tk;
        poses[k].center = mk.pt(body_c);
        poses[k].nw.resize(nf);
        poses[k].off.resize(nf);
        for (int f = 0; f < nf; ++f) {
            poses[k].nw[f] = mk.vec(p.normals[f]);
            poses[k].off[f] = body_off[f] + poses[k].nw[f].dot(Vector(mk.m[9], mk.m[10], mk.m[11]));
        }
        std::vector<Point> cur_pts;
        for (const Point& c : p.corners)
            cur_pts.push_back(mk.pt(c));
        if (k > 0)
            for (size_t c = 0; c < cur_pts.size(); ++c)
                max_step = std::max(max_step, cur_pts[c].distance(prev_pts[c]));
        prev_pts = std::move(cur_pts);
    }
    max_step = 1.5 * max_step + 10.0 * tolerance;
    double world_scale = body_rad;
    for (const Pose& ps : poses)
        world_scale = std::max(world_scale, ps.center.distance(Point(0, 0, 0)) + body_rad);
    const double sew_tol = std::max(2.0 * tolerance, 3.5e-8 * world_scale);

    const auto depth_at = [&](double t, const Point& w) {
        const Point q = mat_at(t).inv_pt(w);
        const Vector qv(q[0], q[1], q[2]);
        double most = -1e300;
        for (int f = 0; f < nf; ++f)
            most = std::max(most, qv.dot(p.normals[f]) - body_off[f]);
        return most;
    };
    const auto min_depth = [&](const Point& w) {
        double vals[K + 1], best = 1e300;
        const Vector wv(w[0], w[1], w[2]);
        const double r_lim = body_rad + max_step;
        for (int k = 0; k <= K; ++k) {
            const Vector dc = w - poses[k].center;
            if (dc.dot(dc) > r_lim * r_lim) {
                vals[k] = max_step + 1.0;
                continue;
            }
            double most = -1e300;
            for (int f = 0; f < nf; ++f)
                most = std::max(most, wv.dot(poses[k].nw[f]) - poses[k].off[f]);
            if (most < -4.0 * tolerance)
                return most;
            vals[k] = most;
            best = std::min(best, most);
        }
        const double g = 0.5 * (std::sqrt(5.0) - 1.0);
        for (int k = 0; k <= K; ++k) {
            if (vals[k] > max_step || (k > 0 && vals[k - 1] < vals[k] - 1e-12) || (k < K && vals[k + 1] < vals[k] - 1e-12))
                continue;
            double lo = poses[std::max(0, k - 1)].t, hi = poses[std::min(K, k + 1)].t;
            double x1 = hi - g * (hi - lo), x2 = lo + g * (hi - lo), f1 = depth_at(x1, w), f2 = depth_at(x2, w);
            for (int it = 0; it < 40 && hi - lo > 1e-13 * (to - from); ++it) {
                if (std::min(f1, f2) < -4.0 * tolerance)
                    return std::min(f1, f2);
                if (f1 < f2)
                    hi = x2, x2 = x1, f2 = f1, x1 = hi - g * (hi - lo), f1 = depth_at(x1, w);
                else
                    lo = x1, x1 = x2, f1 = f2, x2 = lo + g * (hi - lo), f2 = depth_at(x2, w);
            }
            best = std::min({best, f1, f2});
        }
        return best;
    };

    enum class SheetKind { Cap, Edge, Face };
    struct Sheet {
        SheetKind kind = SheetKind::Cap;
        int id = -1, end = -1, ge0 = -1, ge1 = -1;
        double ta = 0, tb = 1;
        Point origin;
        Vector ex, ey, ez;
        std::vector<P2> poly2d;
        std::function<std::pair<Point, Vector>(double)> raw_ruling;
        std::function<std::pair<double, double>(double)> v_bounds;
        std::function<Point(double, double)> eval;
        std::function<bool(const P2&)> local_ok;
        std::vector<Candidate> cands;
    };
    std::vector<Sheet> sheets;

    // 1. Start and end planar caps.
    for (int end = 0; end < 2; ++end) {
        const double te = end ? to : from, sgn = end ? 1.0 : -1.0;
        const MJet j = jet_at(te);
        for (int f = 0; f < nf; ++f) {
            const std::vector<int>& lp = p.faces[f];
            std::vector<double> L(lp.size());
            double hi_l = -1e300;
            for (size_t k = 0; k < lp.size(); ++k) {
                L[k] = lead_q(j, f, p.corners[lp[k]]) * sgn;
                hi_l = std::max(hi_l, L[k]);
            }
            if (hi_l <= 1e-11)
                continue;
            std::vector<Point> raw3, pts3;
            for (size_t k = 0; k < lp.size(); ++k) {
                const size_t k1 = (k + 1) % lp.size();
                const Point pa = j.m0.pt(p.corners[lp[k]]), pb = j.m0.pt(p.corners[lp[k1]]);
                if (L[k] >= -1e-12)
                    raw3.push_back(pa);
                if ((L[k] > 1e-12 && L[k1] < -1e-12) || (L[k] < -1e-12 && L[k1] > 1e-12))
                    raw3.push_back(pa + (pb - pa) * (L[k] / (L[k] - L[k1])));
            }
            for (const Point& pt : raw3)
                if (pts3.empty() || pt.distance(pts3.back()) > tolerance)
                    pts3.push_back(pt);
            if (pts3.size() > 1 && pts3.front().distance(pts3.back()) <= tolerance)
                pts3.pop_back();
            if (pts3.size() < 3)
                continue;
            Sheet sh;
            sh.kind = SheetKind::Cap;
            sh.id = f;
            sh.end = end;
            sh.ta = sh.tb = te;
            sh.origin = pts3[0];
            sh.ez = j.m0.vec(p.normals[f]).normalized();
            sh.ex = (pts3[1] - pts3[0]).normalized();
            sh.ey = sh.ez.cross(sh.ex);
            double area2 = 0;
            for (const Point& pt : pts3) {
                const Vector d = pt - sh.origin;
                sh.poly2d.push_back({d.dot(sh.ex), d.dot(sh.ey)});
            }
            for (size_t k = 0; k < sh.poly2d.size(); ++k)
                area2 += 0.5 * sh.poly2d[k].cross(sh.poly2d[(k + 1) % sh.poly2d.size()]);
            if (area2 <= tolerance * tolerance)
                continue;
            const Point O = sh.origin;
            const Vector ex = sh.ex, ey = sh.ey;
            const std::vector<P2> poly2 = sh.poly2d;
            sh.eval = [O, ex, ey](double u, double v) { return O + ex * u + ey * v; };
            sh.local_ok = [poly2, tolerance](const P2& uv) {
                for (size_t k = 0; k < poly2.size(); ++k) {
                    const P2 a = poly2[k], side = poly2[(k + 1) % poly2.size()] - a;
                    if (side.cross(uv - a) < -2.0 * tolerance * side.norm())
                        return false;
                }
                return true;
            };
            for (size_t k = 0; k < poly2.size(); ++k) {
                const P2 a = poly2[k], b = poly2[(k + 1) % poly2.size()];
                sh.cands.push_back({[a, b](double s) { return a + (b - a) * s; }, 0.0, 1.0, 1});
            }
            sheets.push_back(std::move(sh));
        }
    }

    // 2. Edge-swept ruled surfaces, parted where both adjacent faces graze at once.
    for (int e = 0; e < ne; ++e) {
        const int ca = p.edges[e][0], cb = p.edges[e][1], f0 = p.edges[e][2], f1 = p.edges[e][3];
        const auto edge_leads = [&, ca, cb, f0, f1](double t) {
            const MJet j = jet_at(t);
            return std::array<double, 4>{lead_q(j, f0, p.corners[ca]), lead_q(j, f0, p.corners[cb]), lead_q(j, f1, p.corners[ca]), lead_q(j, f1, p.corners[cb])};
        };
        std::vector<double> splits{from};
        const int M = 512;
        double prev_t = from;
        auto lp = edge_leads(from);
        double det_p = lp[0] * lp[3] - lp[1] * lp[2];
        for (int k = 1; k <= M; ++k) {
            const double tk = from + (to - from) * k / M;
            const auto lk = edge_leads(tk);
            const double det = lk[0] * lk[3] - lk[1] * lk[2];
            if ((det > 0) != (det_p > 0)) {
                double a = prev_t, b = tk;
                for (int it = 0; it < 58; ++it) {
                    const double mid = 0.5 * (a + b);
                    const auto lm = edge_leads(mid);
                    (((lm[0] * lm[3] - lm[1] * lm[2]) > 0) == (det_p > 0) ? a : b) = mid;
                }
                const double tm = 0.5 * (a + b);
                const auto lm = edge_leads(tm);
                const double vm = std::abs(lm[0] - lm[1]) > 1e-13 ? lm[0] / (lm[0] - lm[1]) : -1.0;
                if (vm >= -1e-4 && vm <= 1.0 + 1e-4 && tm - splits.back() > 1e-6 * (to - from) && to - tm > 1e-6 * (to - from))
                    splits.push_back(tm);
            }
            prev_t = tk, det_p = det;
        }
        splits.push_back(to);

        for (size_t s = 0; s + 1 < splits.size(); ++s) {
            const double ta = splits[s], tb = splits[s + 1];
            bool active = false;
            for (int k = 0; k <= 32 && !active; ++k) {
                const auto lk = edge_leads(ta + (tb - ta) * k / 32.0);
                for (double v : {0.0, 0.25, 0.5, 0.75, 1.0})
                    active = active || ((lk[0] + (lk[1] - lk[0]) * v > 0) != (lk[2] + (lk[3] - lk[2]) * v > 0));
            }
            if (!active)
                continue;
            Sheet sh;
            sh.kind = SheetKind::Edge;
            sh.id = e;
            sh.ta = ta;
            sh.tb = tb;
            sh.raw_ruling = [&, ca, cb](double t) {
                const Mat34 m = mat_at(t);
                const Point a = m.pt(p.corners[ca]), b = m.pt(p.corners[cb]);
                return std::pair<Point, Vector>{a, b - a};
            };
            sh.v_bounds = [](double) { return std::pair<double, double>{0.0, 1.0}; };
            const auto rr = sh.raw_ruling;
            sh.eval = [rr, ta, tb](double u, double v) {
                const auto [a, d] = rr(ta + (tb - ta) * u);
                return a + d * v;
            };
            sh.local_ok = [edge_leads, ta, tb, tolerance](const P2& uv) {
                const auto lk = edge_leads(ta + (tb - ta) * uv.x);
                const double s0 = lk[0] + (lk[1] - lk[0]) * uv.y, s1 = lk[2] + (lk[3] - lk[2]) * uv.y;
                const double sc = std::max({std::abs(lk[0]), std::abs(lk[1]), std::abs(lk[2]), std::abs(lk[3]), 1e-12});
                const double eps = 4.0 * tolerance * sc;
                return (s0 >= -eps && s1 <= eps) || (s0 <= eps && s1 >= -eps);
            };
            sh.cands.push_back({[](double x) { return P2{x, 0.0}; }, 0.0, 1.0, 1});
            sh.cands.push_back({[](double x) { return P2{1.0, x}; }, 0.0, 1.0, 1});
            sh.cands.push_back({[](double x) { return P2{1.0 - x, 1.0}; }, 0.0, 1.0, 1});
            sh.cands.push_back({[](double x) { return P2{0.0, 1.0 - x}; }, 0.0, 1.0, 1});
            for (int side = 0; side < 2; ++side) {
                const auto vg = [edge_leads, ta, tb, side](double u) {
                    const auto lk = edge_leads(ta + (tb - ta) * u);
                    const double la = lk[2 * side], lb = lk[2 * side + 1];
                    return std::abs(la - lb) > 1e-14 ? la / (la - lb) : -1.0;
                };
                const auto inside = [vg](double u) {
                    const double v = vg(u);
                    return v >= 0.0 && v <= 1.0;
                };
                const int N = 256;
                bool on = inside(0.0);
                double u_from = 0.0;
                for (int k = 1; k <= N; ++k) {
                    const double uk = double(k) / N;
                    const bool now = inside(uk);
                    double chg = uk;
                    if (now != on) {
                        double a = double(k - 1) / N, b = uk;
                        for (int it = 0; it < 58; ++it) {
                            const double m = 0.5 * (a + b);
                            (inside(m) == on ? a : b) = m;
                        }
                        chg = on ? a : b;
                    }
                    if (on && (now != on || k == N) && chg - u_from > 1e-8)
                        sh.cands.push_back({[vg](double u) { return P2{u, vg(u)}; }, u_from, chg, 0});
                    if (now != on)
                        u_from = chg, on = now;
                }
            }
            sheets.push_back(std::move(sh));
        }
    }

    // 3. Developable face-envelope spans, clamped to their non-folding region J >= 0.
    for (int f = 0; f < nf; ++f) {
        const std::vector<int>& lp = p.faces[f];
        const auto face_pair = [&, f](double t) -> std::pair<int, int> {
            const MJet j = jet_at(t);
            std::vector<int> es;
            for (size_t k = 0; k < lp.size(); ++k) {
                const double la = lead_q(j, f, p.corners[lp[k]]), lb = lead_q(j, f, p.corners[lp[(k + 1) % lp.size()]]);
                if ((la > 0) != (lb > 0))
                    es.push_back(p.edge(lp[k], lp[(k + 1) % lp.size()]));
            }
            return es.size() == 2 ? std::pair<int, int>{es[0], es[1]} : std::pair<int, int>{-1, -1};
        };
        struct FSpan {
            double ta, tb;
            int ge0, ge1;
        };
        std::vector<FSpan> raw_spans;
        const int M = 1024;
        double beg = from;
        auto cur = face_pair(from);
        for (int k = 1; k <= M; ++k) {
            const double tk = from + (to - from) * k / M;
            double rch = from + (to - from) * (k - 1) / M;
            for (int guard = 0; guard < 16 && face_pair(tk) != cur; ++guard) {
                double a = std::max(rch, beg), b = tk;
                for (int it = 0; it < 58; ++it) {
                    const double mid = 0.5 * (a + b);
                    (face_pair(mid) == cur ? a : b) = mid;
                }
                if (cur.first >= 0 && a - beg > 1e-8 * (to - from))
                    raw_spans.push_back({beg, a, cur.first, cur.second});
                beg = rch = b;
                cur = face_pair(b);
            }
        }
        if (cur.first >= 0 && to - beg > 1e-8 * (to - from))
            raw_spans.push_back({beg, to, cur.first, cur.second});

        for (const FSpan& fs : raw_spans) {
            const int ge0 = fs.ge0, ge1 = fs.ge1;
            const auto graz_body = [&, f](const MJet& j, int ge) {
                const int ca = p.edges[ge][0], cb = p.edges[ge][1];
                const double la = lead_q(j, f, p.corners[ca]), lb = lead_q(j, f, p.corners[cb]);
                const double u = std::abs(la - lb) > 1e-15 ? la / (la - lb) : 0.5;
                return p.corners[ca] + (p.corners[cb] - p.corners[ca]) * u;
            };
            const auto end_J = [&, f, ge0, ge1, graz_body](double t) {
                const MJet j = jet_at(t, true);
                return std::pair<double, double>{accel_q(j, f, graz_body(j, ge0)), accel_q(j, f, graz_body(j, ge1))};
            };
            std::vector<double> t_cuts{fs.ta, fs.tb};
            const int NJ = 128;
            auto jp = end_J(fs.ta);
            for (int k = 1; k <= NJ; ++k) {
                const double tk = fs.ta + (fs.tb - fs.ta) * k / NJ, tp = fs.ta + (fs.tb - fs.ta) * (k - 1) / NJ;
                const auto jk = end_J(tk);
                for (int which = 0; which < 2; ++which) {
                    const double vp = which ? jp.second : jp.first, vk = which ? jk.second : jk.first;
                    if ((vp > 0) != (vk > 0)) {
                        double a = tp, b = tk;
                        for (int it = 0; it < 56; ++it) {
                            const double m = 0.5 * (a + b);
                            const auto jm = end_J(m);
                            (((which ? jm.second : jm.first) > 0) == (vp > 0) ? a : b) = m;
                        }
                        t_cuts.push_back(0.5 * (a + b));
                    }
                }
                jp = jk;
            }
            std::sort(t_cuts.begin(), t_cuts.end());
            for (size_t s = 0; s + 1 < t_cuts.size(); ++s) {
                const double ta = t_cuts[s], tb = t_cuts[s + 1];
                if (tb - ta <= 1e-7 * (to - from))
                    continue;
                const auto jm = end_J(0.5 * (ta + tb));
                if (std::max(jm.first, jm.second) <= 0.0)
                    continue;
                const int clamp_mode = (jm.first >= 0.0 && jm.second >= 0.0) ? 0 : (jm.first > 0.0 ? 1 : 2);
                Sheet sh;
                sh.kind = SheetKind::Face;
                sh.id = f;
                sh.ge0 = ge0;
                sh.ge1 = ge1;
                sh.ta = ta;
                sh.tb = tb;
                sh.raw_ruling = [&, ge0, ge1, graz_body](double t) {
                    const MJet j = jet_at(t);
                    const Point q0 = j.m0.pt(graz_body(j, ge0)), q1 = j.m0.pt(graz_body(j, ge1));
                    return std::pair<Point, Vector>{q0, q1 - q0};
                };
                Through alpha_sp(32, 5);
                std::vector<double> alpha_cv(alpha_sp.size * 3, 0.0);
                if (clamp_mode != 0) {
                    for (int k = 0; k < alpha_sp.size; ++k) {
                        const auto [j0, j1] = end_J(ta + (tb - ta) * alpha_sp.sites[k]);
                        alpha_cv[k * 3] = std::abs(j0 - j1) > 1e-15 ? std::clamp(j0 / (j0 - j1), 0.0, 1.0) : (clamp_mode == 1 ? 0.0 : 1.0);
                    }
                    alpha_sp.solve(&alpha_cv[0], 3);
                }
                sh.v_bounds = [alpha_sp, alpha_cv, clamp_mode, ta, tb](double t) {
                    if (clamp_mode == 0)
                        return std::pair<double, double>{0.0, 1.0};
                    const double u = std::clamp((t - ta) / (tb - ta), 0.0, 1.0);
                    const double alpha = alpha_sp.at(alpha_cv.data(), u)[0];
                    return clamp_mode == 1 ? std::pair<double, double>{0.0, alpha} : std::pair<double, double>{alpha, 1.0};
                };
                const auto rr = sh.raw_ruling;
                const auto vb = sh.v_bounds;
                sh.eval = [rr, vb, ta, tb](double u, double w) {
                    const double t = ta + (tb - ta) * u;
                    const auto [a, d] = rr(t);
                    const auto [v0, v1] = vb(t);
                    return a + d * (v0 + (v1 - v0) * w);
                };
                sh.local_ok = [](const P2& uw) { return uw.x >= -1e-7 && uw.x <= 1.0 + 1e-7 && uw.y >= -1e-7 && uw.y <= 1.0 + 1e-7; };
                sh.cands.push_back({[](double x) { return P2{x, 0.0}; }, 0.0, 1.0, 1});
                sh.cands.push_back({[](double x) { return P2{1.0, x}; }, 0.0, 1.0, 1});
                sh.cands.push_back({[](double x) { return P2{1.0 - x, 1.0}; }, 0.0, 1.0, 1});
                sh.cands.push_back({[](double x) { return P2{0.0, 1.0 - x}; }, 0.0, 1.0, 1});
                sheets.push_back(std::move(sh));
            }
        }
    }

    // 4a. Cap x Cap intersections.
    const int ns = static_cast<int>(sheets.size());
    for (int i = 0; i < ns; ++i) {
        if (sheets[i].kind != SheetKind::Cap)
            continue;
        for (int j = i + 1; j < ns; ++j) {
            if (sheets[j].kind != SheetKind::Cap || sheets[i].end == sheets[j].end)
                continue;
            const Vector dir = sheets[i].ez.cross(sheets[j].ez);
            const double dn = dir.magnitude();
            if (dn < 1e-10)
                continue;
            const Vector d = dir * (1.0 / dn), n_perp = d.cross(sheets[i].ez);
            const double t_line = (sheets[j].origin - sheets[i].origin).dot(sheets[j].ez) / n_perp.dot(sheets[j].ez);
            const Point p0 = sheets[i].origin + n_perp * t_line;
            auto clip_cap = [&](const Sheet& cap, double& lo, double& hi) {
                for (size_t k = 0; k < cap.poly2d.size(); ++k) {
                    const P2 a = cap.poly2d[k], side = cap.poly2d[(k + 1) % cap.poly2d.size()] - a;
                    const P2 q0{(p0 - cap.origin).dot(cap.ex), (p0 - cap.origin).dot(cap.ey)};
                    const P2 dq{d.dot(cap.ex), d.dot(cap.ey)};
                    const double num = side.cross(a - q0), den = side.cross(dq);
                    if (std::abs(den) < 1e-14) {
                        if (num > 1e-11)
                            return false;
                    } else {
                        const double r = num / den;
                        if (den > 0)
                            lo = std::max(lo, r);
                        else
                            hi = std::min(hi, r);
                    }
                }
                return hi - lo > tolerance;
            };
            double lo = -1e30, hi = 1e30;
            if (!clip_cap(sheets[i], lo, hi) || !clip_cap(sheets[j], lo, hi))
                continue;
            const Point a3 = p0 + d * lo, b3 = p0 + d * hi;
            for (int idx : {i, j}) {
                const P2 a2{(a3 - sheets[idx].origin).dot(sheets[idx].ex), (a3 - sheets[idx].origin).dot(sheets[idx].ey)};
                const P2 b2{(b3 - sheets[idx].origin).dot(sheets[idx].ex), (b3 - sheets[idx].origin).dot(sheets[idx].ey)};
                sheets[idx].cands.push_back({[a2, b2](double s) { return a2 + (b2 - a2) * s; }, 0.0, 1.0, 1});
            }
        }
    }

    // 4b. Cap x Ruled intersections (with L'Hopital Taylor quotient where the ruling lies in the cap plane at t = te).
    for (int i = 0; i < ns; ++i) {
        if (sheets[i].kind != SheetKind::Cap)
            continue;
        const Point O = sheets[i].origin;
        const Vector ex = sheets[i].ex, ey = sheets[i].ey, ez = sheets[i].ez;
        const std::vector<P2> poly2 = sheets[i].poly2d;
        const double te = sheets[i].ta;
        for (int j = 0; j < ns; ++j) {
            if (sheets[j].kind == SheetKind::Cap)
                continue;
            const double ta = sheets[j].ta, tb = sheets[j].tb;
            const auto rr = sheets[j].raw_ruling;
            const auto vb = sheets[j].v_bounds;
            const auto [a_te, d_te] = rr(te);
            const bool coplanar_te = std::abs((O - a_te).dot(ez)) < 1e-8 * (1.0 + d_te.magnitude()) && std::abs(d_te.dot(ez)) < 1e-8 * (1.0 + d_te.magnitude());
            const double H = 1e-3 * (to - from);
            std::array<double, 4> cn{}, cd{};
            if (coplanar_te) {
                const auto fn = [&](double tau) { return (O - rr(te + tau).first).dot(ez); };
                const auto fd = [&](double tau) { return rr(te + tau).second.dot(ez); };
                const auto coeffs = [&](const auto& g) {
                    const double gp1 = g(H), gm1 = g(-H), gp2 = g(2.0 * H), gm2 = g(-2.0 * H);
                    const double odd1 = 0.5 * (gp1 - gm1), odd2 = 0.5 * (gp2 - gm2);
                    const double ev1 = 0.5 * (gp1 + gm1), ev2 = 0.5 * (gp2 + gm2);
                    return std::array<double, 4>{(8.0 * odd1 - odd2) / (6.0 * H), (16.0 * ev1 - ev2) / (12.0 * H * H),
                                                 (odd2 - 2.0 * odd1) / (6.0 * H * H * H), (ev2 - 4.0 * ev1) / (12.0 * H * H * H * H)};
                };
                cn = coeffs(fn);
                cd = coeffs(fd);
            }
            const auto v_raw_at = [=](double t, Point& a_out, Vector& d_out, double& v_out) {
                std::tie(a_out, d_out) = rr(t);
                if (coplanar_te && std::abs(t - te) < H) {
                    const double tau = t - te;
                    const double num = cn[0] + tau * (cn[1] + tau * (cn[2] + tau * cn[3]));
                    const double den = cd[0] + tau * (cd[1] + tau * (cd[2] + tau * cd[3]));
                    if (std::abs(den) <= 1e-12 * std::max(1.0, d_out.magnitude()))
                        return false;
                    v_out = num / den;
                    return true;
                }
                const double den = d_out.dot(ez), num = (O - a_out).dot(ez);
                if (std::abs(den) <= 1e-11 * std::max(1.0, d_out.magnitude()))
                    return false;
                v_out = num / den;
                return true;
            };
            const auto hit = [=](double u, double& w_out, P2& p2_out) {
                const double t = ta + (tb - ta) * u;
                Point a;
                Vector d;
                double v_raw = 0;
                if (!v_raw_at(t, a, d, v_raw))
                    return false;
                const auto [v0, v1] = vb(t);
                if (v1 - v0 <= 1e-13)
                    return false;
                w_out = (v_raw - v0) / (v1 - v0);
                if (w_out < 0.0 || w_out > 1.0)
                    return false;
                const Vector dv = (a + d * v_raw) - O;
                p2_out = {dv.dot(ex), dv.dot(ey)};
                for (size_t k = 0; k < poly2.size(); ++k) {
                    const P2 pa = poly2[k], side = poly2[(k + 1) % poly2.size()] - pa;
                    if (side.cross(p2_out - pa) < -1e-12)
                        return false;
                }
                return true;
            };
            const int M = 512;
            double dummy_w = 0;
            P2 dummy_p;
            bool on = hit(0.0, dummy_w, dummy_p);
            double u_from = 0.0;
            for (int k = 1; k <= M; ++k) {
                const double uk = double(k) / M;
                const bool now = hit(uk, dummy_w, dummy_p);
                double chg = uk;
                if (now != on) {
                    double a = double(k - 1) / M, b = uk;
                    for (int it = 0; it < 58; ++it) {
                        const double m = 0.5 * (a + b);
                        (hit(m, dummy_w, dummy_p) == on ? a : b) = m;
                    }
                    chg = on ? a : b;
                }
                if (on && (now != on || k == M) && chg - u_from > 1e-8) {
                    const auto eval_both = [=](double u) {
                        const double t = ta + (tb - ta) * u;
                        Point a;
                        Vector d;
                        double v_raw = 0.5;
                        v_raw_at(t, a, d, v_raw);
                        const auto [v0, v1] = vb(t);
                        const double w = v1 - v0 > 1e-13 ? (v_raw - v0) / (v1 - v0) : 0.5;
                        const Vector dv = (a + d * (v0 + (v1 - v0) * w)) - O;
                        return std::pair<P2, P2>{{u, w}, {dv.dot(ex), dv.dot(ey)}};
                    };
                    sheets[j].cands.push_back({[eval_both](double u) { return eval_both(u).first; }, u_from, chg, 0, {}, 0.0});
                    sheets[i].cands.push_back({[eval_both](double u) { return eval_both(u).second; }, u_from, chg, 0, {}, 0.0});
                }
                if (now != on)
                    u_from = chg, on = now;
            }
        }
    }

    // 4c. Ruled x Ruled intersections via desingularized coplanarity contour Psi(u1, u2) = 0.
    std::vector<int> ruled;
    for (int i = 0; i < ns; ++i)
        if (sheets[i].kind != SheetKind::Cap)
            ruled.push_back(i);

    const int NG = 80, NGF = 160;
    struct SlabGrid {
        std::vector<std::array<double, 6>> slabs;
        std::array<double, 6> whole;
    };
    const auto make_grids = [&](int n_slabs) {
        std::vector<SlabGrid> gs(ns);
        for (int idx : ruled) {
            const Sheet& sh = sheets[idx];
            std::vector<Point> a(n_slabs + 1), b(n_slabs + 1);
            for (int k = 0; k <= n_slabs; ++k) {
                const double t = sh.ta + (sh.tb - sh.ta) * k / n_slabs;
                const auto [p0, d] = sh.raw_ruling(t);
                const auto [v0, v1] = sh.v_bounds(t);
                a[k] = p0 + d * v0;
                b[k] = p0 + d * v1;
            }
            gs[idx].whole = {1e300, 1e300, 1e300, -1e300, -1e300, -1e300};
            gs[idx].slabs.resize(n_slabs);
            for (int k = 0; k < n_slabs; ++k) {
                std::array<double, 6> bx{1e300, 1e300, 1e300, -1e300, -1e300, -1e300};
                const double pad = 0.05 * (a[k].distance(a[k + 1]) + b[k].distance(b[k + 1])) + 100.0 * tolerance;
                for (const Point& pt : {a[k], b[k], a[k + 1], b[k + 1]})
                    for (int d = 0; d < 3; ++d) {
                        bx[d] = std::min(bx[d], pt[d] - pad);
                        bx[d + 3] = std::max(bx[d + 3], pt[d] + pad);
                    }
                gs[idx].slabs[k] = bx;
                for (int d = 0; d < 3; ++d) {
                    gs[idx].whole[d] = std::min(gs[idx].whole[d], bx[d]);
                    gs[idx].whole[d + 3] = std::max(gs[idx].whole[d + 3], bx[d + 3]);
                }
            }
        }
        return gs;
    };
    const std::vector<SlabGrid> grids = make_grids(NG), grids_fine = make_grids(NGF);
    const auto box_hit = [](const std::array<double, 6>& a, const std::array<double, 6>& b) {
        return a[0] <= b[3] && b[0] <= a[3] && a[1] <= b[4] && b[1] <= a[4] && a[2] <= b[5] && b[2] <= a[5];
    };
    const auto diag_pw = [&](int i, int j) {
        if (i == j)
            return 2;
        const Sheet &s1 = sheets[i], &s2 = sheets[j];
        if (s1.kind == SheetKind::Edge && s2.kind == SheetKind::Edge) {
            if (s1.id == s2.id)
                return 2;
            const auto &e1 = p.edges[s1.id], &e2 = p.edges[s2.id];
            return (e1[0] == e2[0] || e1[0] == e2[1] || e1[1] == e2[0] || e1[1] == e2[1]) ? 1 : 0;
        }
        if (s1.kind == SheetKind::Edge && s2.kind == SheetKind::Face) {
            if (s1.id == s2.ge0 || s1.id == s2.ge1)
                return 2;
            return (p.edges[s1.id][2] == s2.id || p.edges[s1.id][3] == s2.id) ? 1 : 0;
        }
        if (s1.kind == SheetKind::Face && s2.kind == SheetKind::Edge) {
            if (s2.id == s1.ge0 || s2.id == s1.ge1)
                return 2;
            return (p.edges[s2.id][2] == s1.id || p.edges[s2.id][3] == s1.id) ? 1 : 0;
        }
        return s1.id == s2.id ? 1 : 0;
    };

    for (size_t ii = 0; ii < ruled.size(); ++ii) {
        const int i = ruled[ii];
        for (size_t jj = ii; jj < ruled.size(); ++jj) {
            const int j = ruled[jj];
            if (!box_hit(grids[i].whole, grids[j].whole))
                continue;
            const int pw = diag_pw(i, j);
            const bool same_edge = (sheets[i].kind == SheetKind::Edge && sheets[j].kind == SheetKind::Edge && sheets[i].id == sheets[j].id);
            const double ta1 = sheets[i].ta, tb1 = sheets[i].tb, ta2 = sheets[j].ta, tb2 = sheets[j].tb;
            const auto r1 = sheets[i].raw_ruling, r2 = sheets[j].raw_ruling;
            const auto vb1 = sheets[i].v_bounds, vb2 = sheets[j].v_bounds;

            const auto psi_at = [=](double u1, double u2) {
                const double t1 = ta1 + (tb1 - ta1) * u1, t2 = ta2 + (tb2 - ta2) * u2, dt = t2 - t1;
                const double dlt = 1e-5 * (to - from);
                if (pw == 0 || std::abs(dt) >= 2.0 * dlt) {
                    const auto [a1, d1] = r1(t1);
                    const auto [a2, d2] = r2(t2);
                    const double val = (a2 - a1).dot(d1.cross(d2));
                    return pw == 0 ? val : (pw == 1 ? val / dt : val / (dt * dt));
                }
                const double tm = 0.5 * (t1 + t2);
                const auto [a1p, d1p] = r1(tm - dlt);
                const auto [a2p, d2p] = r2(tm + dlt);
                const double vp = (a2p - a1p).dot(d1p.cross(d2p));
                const auto [a1m, d1m] = r1(tm + dlt);
                const auto [a2m, d2m] = r2(tm - dlt);
                const double vm = (a2m - a1m).dot(d1m.cross(d2m));
                return pw == 2 ? (vp + vm) / (8.0 * dlt * dlt) : (vp - vm) / (4.0 * dlt);
            };

            const auto w12_at = [=, &p](double u1, double u2, double& w1, double& w2, Point& w3d) {
                const double t1 = ta1 + (tb1 - ta1) * u1, t2 = ta2 + (tb2 - ta2) * u2;
                if (same_edge && std::abs(t2 - t1) < 1e-5 * (to - from)) {
                    const double tm = 0.5 * (t1 + t2), dlt = 1e-5 * (to - from);
                    const auto [a1, d1] = r1(tm - dlt);
                    const auto [a2, d2] = r2(tm + dlt);
                    const Vector c = d1.cross(d2);
                    const double c2 = c.dot(c);
                    if (c2 < 1e-24)
                        return false;
                    const Vector delta = a2 - a1;
                    w1 = w2 = 0.5 * (delta.cross(d2).dot(c) + delta.cross(d1).dot(c)) / c2;
                    const auto [am, dm] = r1(tm);
                    w3d = am + dm * w1;
                    return true;
                }
                const auto [a1, d1] = r1(t1);
                const auto [a2, d2] = r2(t2);
                const auto [v10, v11] = vb1(t1);
                const auto [v20, v21] = vb2(t2);
                if ((v11 - v10) * (v11 - v10) * d1.dot(d1) <= 4.0 * tolerance * tolerance || (v21 - v20) * (v21 - v20) * d2.dot(d2) <= 4.0 * tolerance * tolerance)
                    return false;
                const Vector c = d1.cross(d2);
                const double c2 = c.dot(c);
                if (c2 < 1e-16 * d1.dot(d1) * d2.dot(d2))
                    return false;
                const Vector delta = a2 - a1;
                const double vr1 = delta.cross(d2).dot(c) / c2, vr2 = delta.cross(d1).dot(c) / c2;
                w1 = (vr1 - v10) / (v11 - v10);
                w2 = (vr2 - v20) / (v21 - v20);
                w3d = a1 + d1 * vr1;
                return true;
            };

            const auto vbi = sheets[i].v_bounds(0.5 * (ta1 + tb1)), vbj = sheets[j].v_bounds(0.5 * (ta2 + tb2));
            const bool clamped_face = (sheets[i].kind == SheetKind::Face && (vbi.first > 1e-9 || vbi.second < 1.0 - 1e-9)) || (sheets[j].kind == SheetKind::Face && (vbj.first > 1e-9 || vbj.second < 1.0 - 1e-9));
            const int ng = (i != j && (pw == 1 || clamped_face) && (sheets[i].kind == SheetKind::Face || sheets[j].kind == SheetKind::Face)) ? NGF : NG;
            const std::vector<SlabGrid>& gcur = ng == NGF ? grids_fine : grids;
            std::vector<double> pval((ng + 1) * (ng + 1), 0.0);
            std::vector<char> has((ng + 1) * (ng + 1), 0);
            auto get_p = [&](int a, int b) {
                const int idx = a * (ng + 1) + b;
                if (!has[idx]) {
                    pval[idx] = psi_at(double(a) / ng, double(b) / ng);
                    has[idx] = 1;
                }
                return pval[idx];
            };

            using GridEdge = std::pair<int, int>;
            std::map<GridEdge, P2> eroot;
            auto edge_hit = [&](int a0, int b0, int a1, int b1, GridEdge& key_out) {
                const int id0 = a0 * (ng + 1) + b0, id1 = a1 * (ng + 1) + b1;
                key_out = id0 < id1 ? GridEdge{id0, id1} : GridEdge{id1, id0};
                if (eroot.count(key_out))
                    return true;
                const double f0 = get_p(a0, b0), f1 = get_p(a1, b1);
                if ((f0 > 0) == (f1 > 0))
                    return false;
                const P2 p0{double(a0) / ng, double(b0) / ng}, p1{double(a1) / ng, double(b1) / ng};
                double lo = 0.0, hi = 1.0;
                for (int it = 0; it < 36; ++it) {
                    const double m = 0.5 * (lo + hi);
                    const P2 pm = p0 + (p1 - p0) * m;
                    ((psi_at(pm.x, pm.y) > 0) == (f0 > 0) ? lo : hi) = m;
                }
                eroot[key_out] = p0 + (p1 - p0) * (0.5 * (lo + hi));
                return true;
            };

            std::map<GridEdge, std::vector<GridEdge>> adj;
            for (int a = 0; a < ng; ++a)
                for (int b = (i == j ? a : 0); b < ng; ++b) {
                    if (!box_hit(gcur[i].slabs[a], gcur[j].slabs[b]))
                        continue;
                    const int tris[2][3][2] = {{{a, b}, {a + 1, b}, {a + 1, b + 1}}, {{a, b}, {a + 1, b + 1}, {a, b + 1}}};
                    for (int tr = (i == j && a == b ? 1 : 0); tr < 2; ++tr) {
                        std::vector<GridEdge> hits;
                        for (int k = 0; k < 3; ++k) {
                            GridEdge key;
                            if (edge_hit(tris[tr][k][0], tris[tr][k][1], tris[tr][(k + 1) % 3][0], tris[tr][(k + 1) % 3][1], key))
                                hits.push_back(key);
                        }
                        if (hits.size() == 2 && hits[0] != hits[1]) {
                            adj[hits[0]].push_back(hits[1]);
                            adj[hits[1]].push_back(hits[0]);
                        }
                    }
                }
            if (adj.empty())
                continue;

            const double def_cap = 0.35 / NG;
            const auto proj_psi = [=](P2 u, double cap = -1.0) {
                if (cap < 0.0)
                    cap = def_cap;
                const P2 u0 = u;
                const double eps = 1e-7;
                for (int it = 0; it < 16; ++it) {
                    const double f = psi_at(u.x, u.y);
                    if (std::abs(f) < 1e-14)
                        break;
                    const double gx = (psi_at(u.x + eps, u.y) - psi_at(u.x - eps, u.y)) / (2.0 * eps);
                    const double gy = (psi_at(u.x, u.y + eps) - psi_at(u.x, u.y - eps)) / (2.0 * eps);
                    const double g2 = gx * gx + gy * gy;
                    if (g2 < 1e-22)
                        break;
                    P2 step{f * gx / g2, f * gy / g2};
                    const double sn = step.norm();
                    if (sn > 0.5 * cap)
                        step = step * (0.5 * cap / sn);
                    const P2 cand = u - step;
                    if ((cand - u0).norm() > cap || std::abs(psi_at(cand.x, cand.y)) >= std::abs(f))
                        break;
                    u = cand;
                }
                return u;
            };
            const auto project_clamped = [=](P2 u) {
                const double cap = def_cap, eps = 1e-7;
                if (u.x <= 0.0 || u.x >= 1.0) {
                    u.x = std::clamp(u.x, 0.0, 1.0);
                    const double y0 = u.y;
                    for (int it = 0; it < 12; ++it) {
                        const double f = psi_at(u.x, u.y), gy = (psi_at(u.x, u.y + eps) - psi_at(u.x, u.y - eps)) / (2.0 * eps);
                        if (std::abs(f) < 1e-14 || std::abs(gy) < 1e-12)
                            break;
                        const double ny = u.y - std::clamp(f / gy, -0.5 * cap, 0.5 * cap);
                        if (std::abs(ny - y0) > cap || std::abs(psi_at(u.x, ny)) >= std::abs(f))
                            break;
                        u.y = ny;
                    }
                    return u;
                }
                if (u.y <= 0.0 || u.y >= 1.0) {
                    u.y = std::clamp(u.y, 0.0, 1.0);
                    const double x0 = u.x;
                    for (int it = 0; it < 12; ++it) {
                        const double f = psi_at(u.x, u.y), gx = (psi_at(u.x + eps, u.y) - psi_at(u.x - eps, u.y)) / (2.0 * eps);
                        if (std::abs(f) < 1e-14 || std::abs(gx) < 1e-12)
                            break;
                        const double nx = u.x - std::clamp(f / gx, -0.5 * cap, 0.5 * cap);
                        if (std::abs(nx - x0) > cap || std::abs(psi_at(nx, u.y)) >= std::abs(f))
                            break;
                        u.x = nx;
                    }
                    return u;
                }
                return proj_psi(u, cap);
            };

            std::vector<GridEdge> keys;
            for (const auto& kv : adj)
                keys.push_back(kv.first);
            std::sort(keys.begin(), keys.end(), [&](const GridEdge& a, const GridEdge& b) { return adj[a].size() < adj[b].size(); });
            std::set<std::pair<GridEdge, GridEdge>> used_links;
            auto link_key = [](const GridEdge& a, const GridEdge& b) { return a < b ? std::pair{a, b} : std::pair{b, a}; };

            for (const GridEdge& sk : keys)
                for (const GridEdge& nk : adj[sk]) {
                    if (used_links.count(link_key(sk, nk)))
                        continue;
                    used_links.insert(link_key(sk, nk));
                    std::vector<GridEdge> chain{sk, nk};
                    GridEdge cur = nk;
                    while (adj[cur].size() == 2) {
                        const GridEdge nxt = adj[cur][0] == chain[chain.size() - 2] ? adj[cur][1] : adj[cur][0];
                        if (used_links.count(link_key(cur, nxt)))
                            break;
                        used_links.insert(link_key(cur, nxt));
                        chain.push_back(nxt);
                        cur = nxt;
                    }
                    std::vector<P2> coarse{project_clamped(eroot[chain[0]])};
                    for (size_t k = 0; k + 1 < chain.size(); ++k) {
                        coarse.push_back(proj_psi((eroot[chain[k]] + eroot[chain[k + 1]]) * 0.5));
                        coarse.push_back(project_clamped(eroot[chain[k + 1]]));
                    }
                    std::vector<P2> dense{coarse[0]};
                    for (size_t k = 0; k + 1 < coarse.size(); ++k) {
                        double w1a = 0, w2a = 0, w1b = 0, w2b = 0;
                        Point p3a, p3b;
                        const bool oka = w12_at(std::clamp(coarse[k].x, 0.0, 1.0), std::clamp(coarse[k].y, 0.0, 1.0), w1a, w2a, p3a);
                        const bool okb = w12_at(std::clamp(coarse[k + 1].x, 0.0, 1.0), std::clamp(coarse[k + 1].y, 0.0, 1.0), w1b, w2b, p3b);
                        const bool near_w = (oka && okb) ? (std::max(w1a, w1b) >= -0.3 && std::min(w1a, w1b) <= 1.3 && std::max(w2a, w2b) >= -0.3 && std::min(w2a, w2b) <= 1.3 && (std::abs(w1b - w1a) + std::abs(w2b - w2a) > 0.12)) : (oka || okb);
                        if (near_w)
                            for (int s = 1; s < 16; ++s)
                                dense.push_back(proj_psi(coarse[k] + (coarse[k + 1] - coarse[k]) * (s / 16.0), 0.35 * (coarse[k + 1] - coarse[k]).norm()));
                        dense.push_back(coarse[k + 1]);
                    }
                    const auto valid_u = [&](const P2& u) {
                        if (u.x < -1e-9 || u.x > 1.0 + 1e-9 || u.y < -1e-9 || u.y > 1.0 + 1e-9)
                            return false;
                        if (i == j && u.y - u.x < 1e-4)
                            return false;
                        double w1 = 0, w2 = 0;
                        Point w3;
                        if (!w12_at(std::clamp(u.x, 0.0, 1.0), std::clamp(u.y, 0.0, 1.0), w1, w2, w3))
                            return false;
                        const double t1 = ta1 + (tb1 - ta1) * u.x, t2 = ta2 + (tb2 - ta2) * u.y;
                        if (i != j && !same_edge && std::abs(t2 - t1) < 1e-6 * (to - from)) {
                            const auto [a1, d1] = r1(t1);
                            const auto [a2, d2] = r2(t2);
                            const auto [v10, v11] = vb1(t1);
                            const auto [v20, v21] = vb2(t2);
                            const Point p1 = a1 + d1 * (v10 + (v11 - v10) * std::clamp(w1, 0.0, 1.0));
                            const Point p2 = a2 + d2 * (v20 + (v21 - v20) * std::clamp(w2, 0.0, 1.0));
                            if (p1.distance(p2) > 10.0 * tolerance)
                                return false;
                        }
                        return w1 >= -1e-9 && w1 <= 1.0 + 1e-9 && w2 >= -1e-9 && w2 <= 1.0 + 1e-9;
                    };
                    std::vector<char> val(dense.size());
                    for (size_t k = 0; k < dense.size(); ++k)
                        val[k] = valid_u(dense[k]) ? 1 : 0;
                    for (size_t m = 0; m < dense.size();) {
                        if (!val[m]) {
                            ++m;
                            continue;
                        }
                        size_t e = m;
                        while (e + 1 < dense.size() && val[e + 1])
                            ++e;
                        std::vector<P2> sub(dense.begin() + m, dense.begin() + e + 1);
                        if (m > 0) {
                            P2 out_p = dense[m - 1], in_p = dense[m];
                            for (int it = 0; it < 50; ++it) {
                                const P2 mid = proj_psi((out_p + in_p) * 0.5, 0.25 * (in_p - out_p).norm());
                                (valid_u(mid) ? in_p : out_p) = mid;
                            }
                            sub.insert(sub.begin(), in_p);
                        }
                        if (e + 1 < dense.size()) {
                            P2 out_p = dense[e + 1], in_p = dense[e];
                            for (int it = 0; it < 50; ++it) {
                                const P2 mid = proj_psi((out_p + in_p) * 0.5, 0.25 * (in_p - out_p).norm());
                                (valid_u(mid) ? in_p : out_p) = mid;
                            }
                            sub.push_back(in_p);
                        }
                        m = e + 1;
                        if (sub.size() < 2)
                            continue;
                        std::vector<double> ch{0.0};
                        for (size_t k = 0; k + 1 < sub.size(); ++k)
                            ch.push_back(ch.back() + (sub[k + 1] - sub[k]).norm());
                        if (ch.back() < 1e-7)
                            continue;
                        for (double& x : ch)
                            x /= ch.back();
                        double w1a = 0, w2a = 0, w1b = 0, w2b = 0, w1m = 0, w2m = 0;
                        Point p3a, p3b, p3m;
                        if (!w12_at(sub.front().x, sub.front().y, w1a, w2a, p3a) || !w12_at(sub.back().x, sub.back().y, w1b, w2b, p3b) || !w12_at(sub[sub.size() / 2].x, sub[sub.size() / 2].y, w1m, w2m, p3m))
                            continue;
                        if (p3a.distance(p3b) + p3a.distance(p3m) <= 4.0 * tolerance)
                            continue;
                        bool near_bdy = false;
                        for (size_t k = 0; k < sub.size() && !near_bdy; ++k) {
                            double w1k = 0, w2k = 0;
                            Point p3k;
                            if (w12_at(sub[k].x, sub[k].y, w1k, w2k, p3k))
                                near_bdy = min_depth(p3k) > -200.0 * tolerance;
                        }
                        if (!near_bdy)
                            continue;

                        // Adaptive degree-5 splines for (u1, w1) and (u2, w2) along Psi = 0 to within 0.05 * tolerance in 3D.
                        const auto raw_u = [&](double s) {
                            auto it = std::lower_bound(ch.begin(), ch.end(), s);
                            const size_t idx = it == ch.begin() ? 0 : std::min(sub.size() - 2, static_cast<size_t>(it - ch.begin() - 1));
                            const double f = ch[idx + 1] > ch[idx] ? (s - ch[idx]) / (ch[idx + 1] - ch[idx]) : 0.0;
                            P2 u = sub[idx] + (sub[idx + 1] - sub[idx]) * f;
                            u = (s <= 0.0 || s >= 1.0) ? project_clamped(u) : proj_psi(u);
                            if (u.x < 0.0 || u.x > 1.0 || u.y < 0.0 || u.y > 1.0)
                                u = project_clamped(u);
                            return P2{std::clamp(u.x, 0.0, 1.0), std::clamp(u.y, 0.0, 1.0)};
                        };
                        const auto raw_w = [&](const P2& u, double& w1, double& w2, double& l1, double& l2, Point& w3) {
                            const double t1 = ta1 + (tb1 - ta1) * u.x, t2 = ta2 + (tb2 - ta2) * u.y;
                            const auto [v10, v11] = vb1(t1);
                            const auto [v20, v21] = vb2(t2);
                            const auto [a1, d1] = r1(t1);
                            const auto [a2, d2] = r2(t2);
                            l1 = std::abs(v11 - v10) * d1.magnitude();
                            l2 = std::abs(v21 - v20) * d2.magnitude();
                            if (same_edge && std::abs(t2 - t1) < 1e-5 * (to - from))
                                return w12_at(u.x, u.y, w1, w2, w3);
                            const Vector c = d1.cross(d2);
                            const double c2 = c.dot(c);
                            if (c2 < 1e-20 * d1.dot(d1) * d2.dot(d2))
                                return false;
                            const Vector delta = a2 - a1;
                            const double vr1 = delta.cross(d2).dot(c) / c2, vr2 = delta.cross(d1).dot(c) / c2;
                            w1 = std::abs(v11 - v10) > 1e-14 ? (vr1 - v10) / (v11 - v10) : 0.5;
                            w2 = std::abs(v21 - v20) > 1e-14 ? (vr2 - v20) / (v21 - v20) : 0.5;
                            w3 = a1 + d1 * vr1;
                            return true;
                        };
                        const auto sample_rr = [&](double s) {
                            const P2 u = raw_u(s);
                            double w1 = 0.5, w2 = 0.5, l1 = 0, l2 = 0;
                            Point w3;
                            const bool ok = raw_w(u, w1, w2, l1, l2, w3);
                            if (!ok || l1 < 1e-4 || l2 < 1e-4) {
                                const double ds = 0.01;
                                const double sa = s < 0.5 ? std::min(0.4, s + ds) : std::max(0.6, s - 2 * ds);
                                const double sb = s < 0.5 ? std::min(0.5, s + 2 * ds) : std::max(0.5, s - ds);
                                if (sb > sa + 1e-6) {
                                    double w1a = w1, w2a = w2, l1a = 0, l2a = 0, w1b = w1, w2b = w2, l1b = 0, l2b = 0;
                                    Point p3a, p3b;
                                    if (raw_w(raw_u(sa), w1a, w2a, l1a, l2a, p3a) && raw_w(raw_u(sb), w1b, w2b, l1b, l2b, p3b)) {
                                        const double t_ext = (s - sa) / (sb - sa);
                                        if (!ok || l1 < 1e-4)
                                            w1 = w1a + (w1b - w1a) * t_ext;
                                        if (!ok || l2 < 1e-4)
                                            w2 = w2a + (w2b - w2a) * t_ext;
                                    }
                                }
                                w3 = sheets[i].eval(u.x, std::clamp(w1, 0.0, 1.0));
                            }
                            return std::tuple<P2, P2, Point>{{u.x, std::clamp(w1, 0.0, 1.0)}, {u.y, std::clamp(w2, 0.0, 1.0)}, w3};
                        };
                        int fit_spans = std::clamp(static_cast<int>(sub.size()), 8, 256);
                        Through sp(fit_spans, 5);
                        std::vector<double> cv1, cv2;
                        for (int pass = 0; pass < 7; ++pass) {
                            sp = Through(fit_spans, 5);
                            cv1.assign(sp.size * 3, 0.0);
                            cv2.assign(sp.size * 3, 0.0);
                            for (int k = 0; k < sp.size; ++k) {
                                const auto [q1, q2, _] = sample_rr(sp.sites[k]);
                                cv1[k * 3] = q1.x, cv1[k * 3 + 1] = q1.y;
                                cv2[k * 3] = q2.x, cv2[k * 3 + 1] = q2.y;
                            }
                            for (int d = 0; d < 2; ++d) {
                                sp.solve(&cv1[d], 3);
                                sp.solve(&cv2[d], 3);
                            }
                            double worst = 0.0;
                            for (int k = 0; k + 1 < sp.size; ++k) {
                                const double xm = 0.5 * (sp.sites[k] + sp.sites[k + 1]);
                                const auto [_, __, w_true] = sample_rr(xm);
                                const Point p1 = sp.at(cv1.data(), xm), p2 = sp.at(cv2.data(), xm);
                                worst = std::max({worst, sheets[i].eval(p1[0], p1[1]).distance(w_true), sheets[j].eval(p2[0], p2[1]).distance(w_true)});
                            }
                            if (worst <= 0.04 * tolerance || fit_spans >= 256)
                                break;
                            fit_spans = std::min(256, fit_spans * 2);
                        }
                        sheets[i].cands.push_back({[sp, cv1](double s) {
                            const Point pt = sp.at(cv1.data(), std::clamp(s, 0.0, 1.0));
                            return P2{pt[0], pt[1]};
                        }, 0.0, 1.0, 0, {}, 0.0});
                        sheets[j].cands.push_back({[sp, cv2](double s) {
                            const Point pt = sp.at(cv2.data(), std::clamp(s, 0.0, 1.0));
                            return P2{pt[0], pt[1]};
                        }, 0.0, 1.0, 0, {}, 0.0});
                    }
                }
        }
    }

    // 5. 2D planar subdivision per sheet, keeping cells that lie on the global boundary.
    struct LoopGroup {
        std::vector<Piece> outer;
        std::vector<std::vector<Piece>> holes;
    };
    const auto extract_sheet_faces = [&](const Sheet& sh) {
        const std::vector<Candidate>& cs = sh.cands;
        const int n = static_cast<int>(cs.size());
        const double uv_tol = sh.kind == SheetKind::Cap ? 4.0 * tolerance : 5e-7;
        std::vector<std::vector<P2>> poly(n);
        std::vector<std::vector<double>> cuts(n);
        std::vector<std::array<double, 4>> pbox(n, {1e300, 1e300, -1e300, -1e300});
        for (int i = 0; i < n; ++i) {
            const int m = cs[i].kind == 1 ? 4 : 192;
            for (int k = 0; k <= m; ++k) {
                const P2 pt = cs[i].at(cs[i].lo + (cs[i].hi - cs[i].lo) * k / m);
                poly[i].push_back(pt);
                pbox[i][0] = std::min(pbox[i][0], pt.x - 1e-3);
                pbox[i][1] = std::min(pbox[i][1], pt.y - 1e-3);
                pbox[i][2] = std::max(pbox[i][2], pt.x + 1e-3);
                pbox[i][3] = std::max(pbox[i][3], pt.y + 1e-3);
            }
            cuts[i] = {cs[i].lo, cs[i].hi};
        }
        const auto param = [&](int i, double k) { return cs[i].lo + (cs[i].hi - cs[i].lo) * k / (poly[i].size() - 1); };
        for (int i = 0; i < n; ++i)
            for (int j = i; j < n; ++j) {
                if (pbox[i][0] > pbox[j][2] || pbox[j][0] > pbox[i][2] || pbox[i][1] > pbox[j][3] || pbox[j][1] > pbox[i][3])
                    continue;
                for (size_t a = 0; a + 1 < poly[i].size(); ++a) {
                    const P2 p0 = poly[i][a], p1 = poly[i][a + 1], r = p1 - p0;
                    const double ax0 = std::min(p0.x, p1.x) - 1e-4, ay0 = std::min(p0.y, p1.y) - 1e-4, ax1 = std::max(p0.x, p1.x) + 1e-4, ay1 = std::max(p0.y, p1.y) + 1e-4;
                    if (ax0 > pbox[j][2] || pbox[j][0] > ax1 || ay0 > pbox[j][3] || pbox[j][1] > ay1)
                        continue;
                    for (size_t b = i == j ? a + 2 : 0; b + 1 < poly[j].size(); ++b) {
                        const P2 q0 = poly[j][b], q1 = poly[j][b + 1];
                        if (std::max(q0.x, q1.x) + 1e-4 < ax0 || std::min(q0.x, q1.x) - 1e-4 > ax1 || std::max(q0.y, q1.y) + 1e-4 < ay0 || std::min(q0.y, q1.y) - 1e-4 > ay1)
                            continue;
                        const P2 s = q1 - q0;
                        const double den = r.cross(s);
                        if (std::abs(den) < 1e-14 * r.norm() * s.norm())
                            continue;
                        const double u = (q0 - p0).cross(s) / den, v = (q0 - p0).cross(r) / den;
                        if (u < -0.04 || u > 1.04 || v < -0.04 || v > 1.04)
                            continue;
                        double x = param(i, double(a) + u), y = param(j, double(b) + v);
                        const double hx = 1e-6 * (cs[i].hi - cs[i].lo), hy = 1e-6 * (cs[j].hi - cs[j].lo);
                        bool found = false;
                        for (int it = 0; it < 35; ++it) {
                            const P2 f = cs[i].at(std::clamp(x, cs[i].lo, cs[i].hi)) - cs[j].at(std::clamp(y, cs[j].lo, cs[j].hi));
                            if (f.norm() < 1e-12 * (1.0 + cs[i].at(std::clamp(x, cs[i].lo, cs[i].hi)).norm())) {
                                found = true;
                                break;
                            }
                            const double x0 = std::max(cs[i].lo, x - hx), x1 = std::min(cs[i].hi, x + hx);
                            const double y0 = std::max(cs[j].lo, y - hy), y1 = std::min(cs[j].hi, y + hy);
                            const P2 dx = (cs[i].at(x1) - cs[i].at(x0)) * (1.0 / std::max(x1 - x0, 1e-15));
                            const P2 dy = (cs[j].at(y1) - cs[j].at(y0)) * (-1.0 / std::max(y1 - y0, 1e-15));
                            const double det = dx.cross(dy);
                            if (std::abs(det) < 1e-10 * dx.norm() * dy.norm())
                                break;
                            x -= f.cross(dy) / det;
                            y -= dx.cross(f) / det;
                        }
                        const double ex = 1e-7 * (cs[i].hi - cs[i].lo), ey = 1e-7 * (cs[j].hi - cs[j].lo);
                        if (!found || x < cs[i].lo - ex || x > cs[i].hi + ex || y < cs[j].lo - ey || y > cs[j].hi + ey || (i == j && std::abs(x - y) < 1e3 * hx))
                            continue;
                        cuts[i].push_back(std::clamp(x, cs[i].lo, cs[i].hi));
                        cuts[j].push_back(std::clamp(y, cs[j].lo, cs[j].hi));
                    }
                }
            }

        auto cut_near_pt = [&](const P2& pt, int skip_i) {
            for (int j = 0; j < n; ++j) {
                if (j == skip_i)
                    continue;
                double best = 1e300;
                size_t at = 0;
                for (size_t b = 0; b + 1 < poly[j].size(); ++b) {
                    const P2 q = poly[j][b], s = poly[j][b + 1] - q;
                    const double u = std::clamp((pt - q).dot(s) / std::max(s.dot(s), 1e-300), 0.0, 1.0);
                    const double d = (pt - (q + s * u)).norm();
                    if (d < best)
                        best = d, at = b;
                }
                if (best > 0.05 * (1.0 + pt.norm()))
                    continue;
                double u = 0;
                const double lo = std::max(cs[j].lo, param(j, double(at) - 1.0)), hi = std::min(cs[j].hi, param(j, double(at) + 2.0));
                if (std::sqrt(least([&](double t) { return (cs[j].at(t) - pt).dot(cs[j].at(t) - pt); }, lo, hi, 16, &u)) < uv_tol)
                    cuts[j].push_back(u);
            }
        };
        for (int i = 0; i < n; ++i)
            for (double end : {cs[i].lo, cs[i].hi})
                cut_near_pt(cs[i].at(end), i);

        // Snap unique 2D vertices and do one T-junction sweep so no vertex sits mid-segment.
        std::vector<P2> verts;
        auto find_or_add_v = [&](const P2& pt) {
            for (size_t k = 0; k < verts.size(); ++k)
                if ((verts[k] - pt).norm() <= uv_tol)
                    return static_cast<int>(k);
            verts.push_back(pt);
            return static_cast<int>(verts.size()) - 1;
        };
        for (int i = 0; i < n; ++i)
            for (double t : cuts[i])
                find_or_add_v(cs[i].at(t));
        for (const P2& vpt : verts)
            cut_near_pt(vpt, -1);

        struct USeg {
            int cand, va, vb;
            double s0, s1;
            P2 mid;
        };
        std::vector<USeg> segs;
        for (int i = 0; i < n; ++i) {
            std::sort(cuts[i].begin(), cuts[i].end());
            std::vector<double> c{cuts[i][0]};
            for (double t : cuts[i])
                if ((cs[i].at(t) - cs[i].at(c.back())).norm() > uv_tol || (t - c.back() > 1e-4 * (cs[i].hi - cs[i].lo) && (cs[i].at(0.5 * (t + c.back())) - cs[i].at(c.back())).norm() > uv_tol))
                    c.push_back(t);
            if (c.size() > 1 && (cs[i].at(cs[i].hi) - cs[i].at(c.back())).norm() <= uv_tol)
                c.back() = cs[i].hi;
            for (size_t k = 0; k + 1 < c.size(); ++k) {
                const int va = find_or_add_v(cs[i].at(c[k])), vb = find_or_add_v(cs[i].at(c[k + 1]));
                const P2 mid = cs[i].at(0.5 * (c[k] + c[k + 1]));
                if (va == vb && (mid - verts[va]).norm() <= 2.0 * uv_tol)
                    continue;
                bool dup = false;
                for (const USeg& o : segs)
                    if (((o.va == va && o.vb == vb) || (o.va == vb && o.vb == va)) &&
                        std::sqrt(least([&](double t) { return (cs[o.cand].at(t) - mid).dot(cs[o.cand].at(t) - mid); }, std::min(o.s0, o.s1), std::max(o.s0, o.s1), 24)) <= 2.5 * uv_tol) {
                        dup = true;
                        break;
                    }
                if (!dup)
                    segs.push_back({i, va, vb, c[k], c[k + 1], mid});
            }
        }

        const int ne2 = static_cast<int>(segs.size()), nv2 = static_cast<int>(verts.size());
        std::vector<LoopGroup> groups;
        if (ne2 == 0)
            return groups;

        struct HEdge {
            int from, to, cand;
            double s0, s1;
        };
        std::vector<HEdge> hedges(2 * ne2);
        std::vector<std::vector<int>> outgoing(nv2);
        for (int e = 0; e < ne2; ++e) {
            hedges[2 * e] = {segs[e].va, segs[e].vb, segs[e].cand, segs[e].s0, segs[e].s1};
            hedges[2 * e + 1] = {segs[e].vb, segs[e].va, segs[e].cand, segs[e].s1, segs[e].s0};
            outgoing[segs[e].va].push_back(2 * e);
            outgoing[segs[e].vb].push_back(2 * e + 1);
        }
        auto dir_angle = [&](int h, double frac) {
            const HEdge& he = hedges[h];
            const P2 d = cs[he.cand].at(he.s0 + (he.s1 - he.s0) * frac) - cs[he.cand].at(he.s0);
            return std::atan2(d.y, d.x);
        };
        for (int v = 0; v < nv2; ++v)
            std::sort(outgoing[v].begin(), outgoing[v].end(), [&](int a, int b) {
                for (double frac : {0.02, 0.08, 0.25, 0.5}) {
                    const double aa = dir_angle(a, frac), ab = dir_angle(b, frac);
                    if (std::abs(aa - ab) > 1e-7)
                        return aa < ab;
                }
                return a < b;
            });

        std::vector<int> next_h(2 * ne2, -1), face_of(2 * ne2, -1);
        for (int h = 0; h < 2 * ne2; ++h) {
            const int w = hedges[h].to, twin = h ^ 1;
            const auto& out = outgoing[w];
            const auto it = std::find(out.begin(), out.end(), twin);
            const size_t idx = static_cast<size_t>(it - out.begin());
            next_h[h] = out[(idx + out.size() - 1) % out.size()];
        }

        std::vector<bool> cell_kept;
        for (int h = 0; h < 2 * ne2; ++h) {
            if (face_of[h] >= 0)
                continue;
            const int cid = static_cast<int>(cell_kept.size());
            std::vector<int> cyc;
            int cur = h;
            while (face_of[cur] < 0) {
                face_of[cur] = cid;
                cyc.push_back(cur);
                cur = next_h[cur];
            }
            std::vector<P2> poly_cell;
            double y_lo = 1e300, y_hi = -1e300, area = 0.0;
            for (int he_idx : cyc) {
                const HEdge& he = hedges[he_idx];
                const int samples = cs[he.cand].kind == 1 ? 2 : 24;
                for (int k = 0; k < samples; ++k) {
                    const P2 pt = cs[he.cand].at(he.s0 + (he.s1 - he.s0) * k / samples);
                    poly_cell.push_back(pt);
                    y_lo = std::min(y_lo, pt.y);
                    y_hi = std::max(y_hi, pt.y);
                }
            }
            for (size_t k = 0; k < poly_cell.size(); ++k)
                area += 0.5 * poly_cell[k].cross(poly_cell[(k + 1) % poly_cell.size()]);
            if (area <= uv_tol * uv_tol || y_hi - y_lo <= uv_tol) {
                cell_kept.push_back(false);
                continue;
            }
            Vector area3(0, 0, 0);
            const Point w0 = sh.eval(poly_cell[0].x, poly_cell[0].y);
            for (size_t k = 1; k + 1 < poly_cell.size(); ++k)
                area3 += (sh.eval(poly_cell[k].x, poly_cell[k].y) - w0).cross(sh.eval(poly_cell[k + 1].x, poly_cell[k + 1].y) - w0) * 0.5;
            if (area3.magnitude() <= 25.0 * tolerance * tolerance) {
                cell_kept.push_back(false);
                continue;
            }
            P2 p_in{};
            bool got_in = false;
            for (double yf : {0.5, 0.37, 0.63, 0.23, 0.77}) {
                const double ym = y_lo + (y_hi - y_lo) * yf;
                std::vector<double> xs;
                for (size_t k = 0; k < poly_cell.size(); ++k) {
                    const P2 a = poly_cell[k], b = poly_cell[(k + 1) % poly_cell.size()];
                    if ((a.y > ym) != (b.y > ym))
                        xs.push_back(a.x + (b.x - a.x) * (ym - a.y) / (b.y - a.y));
                }
                std::sort(xs.begin(), xs.end());
                double best_w = 0.0;
                P2 best_a{}, best_b{};
                for (size_t k = 0; k + 1 < xs.size(); k += 2)
                    if (xs[k + 1] - xs[k] > best_w) {
                        best_w = xs[k + 1] - xs[k];
                        best_a = {xs[k], ym}, best_b = {xs[k + 1], ym};
                        p_in = {0.5 * (xs[k] + xs[k + 1]), ym};
                    }
                if (best_w > 2.0 * uv_tol && sh.eval(best_a.x, best_a.y).distance(sh.eval(best_b.x, best_b.y)) > 6.0 * tolerance) {
                    got_in = true;
                    break;
                }
            }
            if (!got_in || !sh.local_ok(p_in)) {
                cell_kept.push_back(false);
                continue;
            }
            cell_kept.push_back(std::abs(min_depth(sh.eval(p_in.x, p_in.y))) <= 3.0 * tolerance);
        }

        std::vector<int> bdy;
        std::vector<std::vector<int>> bdy_out(nv2);
        std::vector<int> bdy_in_deg(nv2, 0);
        for (int h = 0; h < 2 * ne2; ++h)
            if (cell_kept[face_of[h]] && !cell_kept[face_of[h ^ 1]]) {
                bdy.push_back(h);
                bdy_out[hedges[h].from].push_back(h);
                bdy_in_deg[hedges[h].to]++;
            }
        if (bdy.empty())
            return groups;

        // Trace boundary cycles; at a pinch vertex (degree > 1 on boundary), turn clockwise around the kept region.
        std::set<int> used_b;
        std::vector<std::vector<Piece>> raw_loops;
        for (int start_h : bdy) {
            if (used_b.count(start_h))
                continue;
            std::vector<int> hloop;
            int cur = start_h;
            while (!used_b.count(cur)) {
                used_b.insert(cur);
                hloop.push_back(cur);
                const int w = hedges[cur].to;
                if (bdy_out[w].size() == 1) {
                    cur = bdy_out[w][0];
                } else {
                    int step = next_h[cur];
                    for (int guard = 0; guard <= 2 * ne2 && !(cell_kept[face_of[step]] && !cell_kept[face_of[step ^ 1]]); ++guard)
                        step = next_h[step ^ 1];
                    require(!used_b.count(step) || step == start_h, "A face boundary of a driven solid does not close cleanly");
                    cur = step;
                }
            }
            require(cur == start_h, "A face boundary of a driven solid does not close");

            // Heal degree-2 vertices that split one smooth candidate curve.
            std::vector<Piece> pcs;
            for (int h : hloop)
                pcs.push_back({hedges[h].cand, hedges[h].s0, hedges[h].s1});
            bool merged = true;
            while (merged && pcs.size() > 1) {
                merged = false;
                for (size_t k = 0; k < pcs.size(); ++k) {
                    const size_t k1 = (k + 1) % pcs.size();
                    const int v_join = hedges[hloop[(k + 1) % hloop.size()]].from;
                    if (bdy_in_deg[v_join] == 1 && bdy_out[v_join].size() == 1 && pcs[k].candidate == pcs[k1].candidate &&
                        std::abs(pcs[k].to - pcs[k1].from) <= 1e-6 * (cs[pcs[k].candidate].hi - cs[pcs[k].candidate].lo) &&
                        (pcs[k].to - pcs[k].from) * (pcs[k1].to - pcs[k1].from) > 0.0) {
                        pcs[k].to = pcs[k1].to;
                        pcs.erase(pcs.begin() + k1);
                        hloop.erase(hloop.begin() + k1);
                        merged = true;
                        break;
                    }
                }
            }
            raw_loops.push_back(std::move(pcs));
        }

        // Classify outer loops (area > 0) and hole loops (area < 0) and assign holes to their enclosing outer loop.
        std::vector<std::vector<P2>> lpolys(raw_loops.size());
        std::vector<double> lareas(raw_loops.size(), 0.0);
        for (size_t l = 0; l < raw_loops.size(); ++l) {
            for (const Piece& pc : raw_loops[l])
                for (int k = 0; k < 24; ++k)
                    lpolys[l].push_back(cs[pc.candidate].at(pc.from + (pc.to - pc.from) * k / 24));
            for (size_t k = 0; k < lpolys[l].size(); ++k)
                lareas[l] += 0.5 * lpolys[l][k].cross(lpolys[l][(k + 1) % lpolys[l].size()]);
        }
        auto pt_in_poly = [](const std::vector<P2>& poly, const P2& pt) {
            bool inside = false;
            for (size_t i = 0, j = poly.size() - 1; i < poly.size(); j = i++)
                if ((poly[i].y > pt.y) != (poly[j].y > pt.y) && pt.x < poly[j].x + (poly[i].x - poly[j].x) * (pt.y - poly[j].y) / (poly[i].y - poly[j].y))
                    inside = !inside;
            return inside;
        };
        std::vector<size_t> outers, holes;
        for (size_t l = 0; l < raw_loops.size(); ++l) {
            Vector a3(0, 0, 0);
            const Point w0 = sh.eval(lpolys[l][0].x, lpolys[l][0].y);
            for (size_t k = 1; k + 1 < lpolys[l].size(); ++k)
                a3 += (sh.eval(lpolys[l][k].x, lpolys[l][k].y) - w0).cross(sh.eval(lpolys[l][k + 1].x, lpolys[l][k + 1].y) - w0) * 0.5;
            double perim3 = 0.0;
            for (size_t k = 0; k < lpolys[l].size(); ++k)
                perim3 += sh.eval(lpolys[l][k].x, lpolys[l][k].y).distance(sh.eval(lpolys[l][(k + 1) % lpolys[l].size()].x, lpolys[l][(k + 1) % lpolys[l].size()].y));
            const bool same_cand_digon = raw_loops[l].size() == 2 && raw_loops[l][0].candidate == raw_loops[l][1].candidate;
            if (same_cand_digon || std::abs(lareas[l]) <= 16.0 * uv_tol * uv_tol || a3.magnitude() <= 25.0 * tolerance * tolerance || a3.magnitude() <= tolerance * perim3)
                continue;
            (lareas[l] > 0.0 ? outers : holes).push_back(l);
        }
        for (size_t o : outers)
            groups.push_back({raw_loops[o], {}});
        for (size_t h : holes) {
            int best_g = -1;
            double best_a = 1e300;
            for (size_t gi = 0; gi < outers.size(); ++gi) {
                int in_cnt = 0;
                for (size_t k = 0; k < lpolys[h].size(); k += std::max<size_t>(1, lpolys[h].size() / 9))
                    if (pt_in_poly(lpolys[outers[gi]], lpolys[h][k]))
                        ++in_cnt;
                if (in_cnt >= 3 && lareas[outers[gi]] < best_a) {
                    best_a = lareas[outers[gi]];
                    best_g = static_cast<int>(gi);
                }
            }
            require(best_g >= 0, "A hole in a driven solid's face lies outside every outer loop");
            groups[best_g].holes.push_back(raw_loops[h]);
        }
        return groups;
    };

    // Extract all sheets' 2D loops first, then synchronize shared 3D vertices across every piece so no edge has a T-junction.
    std::vector<std::vector<LoopGroup>> all_groups(sheets.size());
    std::vector<Point> global_v3;
    auto add_global_v3 = [&](const Point& pt) {
        for (const Point& q : global_v3)
            if (q.distance(pt) <= 0.8 * tolerance)
                return;
        global_v3.push_back(pt);
    };
    for (size_t si = 0; si < sheets.size(); ++si) {
        all_groups[si] = extract_sheet_faces(sheets[si]);
        const Sheet& sh = sheets[si];
        for (const LoopGroup& g : all_groups[si]) {
            for (const Piece& pc : g.outer) {
                const P2 q = sh.cands[pc.candidate].at(pc.from);
                add_global_v3(sh.eval(q.x, q.y));
            }
            for (const std::vector<Piece>& hl : g.holes)
                for (const Piece& pc : hl) {
                    const P2 q = sh.cands[pc.candidate].at(pc.from);
                    add_global_v3(sh.eval(q.x, q.y));
                }
        }
    }
    const auto split_loop_at_v3 = [&](const Sheet& sh, std::vector<Piece>& lp) {
        std::vector<Piece> out;
        for (const Piece& pc : lp) {
            const Candidate& c = sh.cands[pc.candidate];
            const auto pt_at = [&](double s) {
                const P2 q = c.at(s);
                return sh.eval(q.x, q.y);
            };
            const Point pa = pt_at(pc.from), pb = pt_at(pc.to);
            const int M = c.kind == 1 ? 8 : 64;
            std::vector<Point> poly3(M + 1);
            for (int k = 0; k <= M; ++k)
                poly3[k] = pt_at(pc.from + (pc.to - pc.from) * k / M);
            if (pa.distance(pb) <= tolerance && poly3[M / 2].distance(pa) <= tolerance) {
                out.push_back(pc);
                continue;
            }
            std::vector<double> splits{0.0, 1.0};
            for (const Point& v : global_v3) {
                if (v.distance(pa) <= 3.0 * sew_tol || v.distance(pb) <= 3.0 * sew_tol)
                    continue;
                double best = 1e300;
                int at_k = 0;
                for (int k = 0; k < M; ++k) {
                    const Vector seg = poly3[k + 1] - poly3[k];
                    const double u = std::clamp((v - poly3[k]).dot(seg) / std::max(seg.dot(seg), 1e-300), 0.0, 1.0);
                    const double d = v.distance(poly3[k] + seg * u);
                    if (d < best)
                        best = d, at_k = k;
                }
                if (best > 0.1 * (1.0 + pa.distance(pb)))
                    continue;
                double f_hit = 0.0;
                const double lo = std::max(0.0, double(at_k - 1) / M), hi = std::min(1.0, double(at_k + 2) / M);
                const double d2 = least([&](double f) {
                    const Point p3 = pt_at(pc.from + (pc.to - pc.from) * f);
                    return (p3 - v).dot(p3 - v);
                }, lo, hi, 16, &f_hit);
                if (std::sqrt(d2) <= 2.0 * tolerance)
                    splits.push_back(f_hit);
            }
            std::sort(splits.begin(), splits.end());
            std::vector<double> clean{0.0};
            for (double f : splits)
                if (pt_at(pc.from + (pc.to - pc.from) * f).distance(pt_at(pc.from + (pc.to - pc.from) * clean.back())) > 3.0 * sew_tol)
                    clean.push_back(f);
            if (clean.size() > 1 && pt_at(pc.to).distance(pt_at(pc.from + (pc.to - pc.from) * clean.back())) <= 3.0 * sew_tol)
                clean.back() = 1.0;
            else if (clean.back() < 1.0)
                clean.push_back(1.0);
            for (size_t k = 0; k + 1 < clean.size(); ++k)
                out.push_back({pc.candidate, pc.from + (pc.to - pc.from) * clean[k], pc.from + (pc.to - pc.from) * clean[k + 1]});
        }
        lp = std::move(out);
    };
    for (size_t si = 0; si < sheets.size(); ++si)
        for (LoopGroup& g : all_groups[si]) {
            split_loop_at_v3(sheets[si], g.outer);
            for (std::vector<Piece>& hl : g.holes)
                split_loop_at_v3(sheets[si], hl);
        }

    std::vector<BRep> out_sheets;
    for (size_t si = 0; si < sheets.size(); ++si) {
        const Sheet& sh = sheets[si];
        const std::vector<LoopGroup>& groups = all_groups[si];
        if (groups.empty())
            continue;
        if (sh.kind == SheetKind::Cap) {
            const auto lift_cap = [&](const Piece& pc) {
                const Candidate& c = sh.cands[pc.candidate];
                if (c.kind == 1)
                    return Curve::line(sh.eval(c.at(pc.from).x, c.at(pc.from).y), sh.eval(c.at(pc.to).x, c.at(pc.to).y));
                return Curve(threaded([&](double x) {
                    const P2 q = c.at(pc.from + (pc.to - pc.from) * x);
                    return sh.eval(q.x, q.y);
                }, 0.2 * tolerance));
            };
            for (const LoopGroup& g : groups) {
                std::vector<Curve> outer_c;
                for (const Piece& pc : g.outer)
                    outer_c.push_back(lift_cap(pc));
                std::vector<std::vector<Curve>> holes_c;
                for (const std::vector<Piece>& hl : g.holes) {
                    holes_c.emplace_back();
                    for (const Piece& pc : hl)
                        holes_c.back().push_back(lift_cap(pc));
                }
                out_sheets.insert(out_sheets.begin(), face(outer_c, holes_c, tolerance));
            }
            continue;
        }
        for (const LoopGroup& g : groups) {
            double u0 = 1.0, u1 = 0.0, v0 = 1.0, v1 = 0.0;
            const auto acc_box = [&](const std::vector<Piece>& lp) {
                for (const Piece& pc : lp) {
                    const Candidate& c = sh.cands[pc.candidate];
                    for (int k = 0; k <= 256; ++k) {
                        const P2 q = c.at(pc.from + (pc.to - pc.from) * k / 256.0);
                        u0 = std::min(u0, q.x), u1 = std::max(u1, q.x);
                        v0 = std::min(v0, q.y), v1 = std::max(v1, q.y);
                    }
                }
            };
            acc_box(g.outer);
            for (const std::vector<Piece>& hl : g.holes)
                acc_box(hl);
            const double su = std::max(0.0, u1 - u0), sv = std::max(0.0, v1 - v0);
            u0 = u0 <= 1e-8 ? 0.0 : std::max(0.5 * u0, u0 - 2e-3 * su);
            u1 = u1 >= 1.0 - 1e-8 ? 1.0 : std::min(1.0 - 0.5 * (1.0 - u1), u1 + 2e-3 * su);
            v0 = v0 <= 1e-8 ? 0.0 : std::max(0.5 * v0, v0 - 2e-3 * sv);
            v1 = v1 >= 1.0 - 1e-8 ? 1.0 : std::min(1.0 - 0.5 * (1.0 - v1), v1 + 2e-3 * sv);
            if (u1 - u0 <= 1e-9 || v1 - v0 <= 1e-9)
                continue;
            const double du = u1 - u0, dv = v1 - v0;
            const NurbsSurface surf = lofted([&](double ub, double vb) { return sh.eval(u0 + du * ub, v0 + dv * vb); }, 0.25 * tolerance, true);
            const auto map_uv = [&](const P2& q) {
                return P2{(q.x - u0) / du, (q.y - v0) / dv};
            };
            const auto snap_end = [](const P2& q) {
                const auto s = [](double x) { return std::abs(x) < 1e-11 ? 0.0 : (std::abs(1.0 - x) < 1e-11 ? 1.0 : std::clamp(x, 0.0, 1.0)); };
                return P2{s(q.x), s(q.y)};
            };
            const auto make_sides = [&](const std::vector<Piece>& lp) {
                std::vector<Side> sides;
                for (const Piece& pc : lp) {
                    const Candidate& c = sh.cands[pc.candidate];
                    const P2 qa = snap_end(map_uv(c.at(pc.from))), qb = snap_end(map_uv(c.at(pc.to)));
                    if (c.kind == 1 && (std::abs(qa.x - qb.x) < 1e-7 || std::abs(qa.y - qb.y) < 1e-7)) {
                        sides.push_back({qa, qb, {}, {}});
                        continue;
                    }
                    const NurbsCurve c3 = threaded([&](double x) {
                        const P2 q = c.at(pc.from + (pc.to - pc.from) * x);
                        return sh.eval(q.x, q.y);
                    }, 0.25 * tolerance);
                    const auto uv_at = [&](double x) {
                        const P2 q = map_uv(c.at(pc.from + (pc.to - pc.from) * x));
                        return P2{std::clamp(q.x, 0.0, 1.0), std::clamp(q.y, 0.0, 1.0)};
                    };
                    NurbsCurve pc_nurbs;
                    for (int count = 1; count <= 1024;) {
                        const Through sp2(count, 5);
                        std::vector<double> cv2(3 * sp2.size, 0.0);
                        for (int i = 0; i < sp2.size; ++i) {
                            const P2 q = uv_at(sp2.sites[i]);
                            cv2[i * 3] = q.x, cv2[i * 3 + 1] = q.y;
                        }
                        sp2.solve(&cv2[0], 3);
                        sp2.solve(&cv2[1], 3);
                        double off = 0.0;
                        for (int i = 0; i + 1 < sp2.size; ++i) {
                            const double xm = 0.5 * (sp2.sites[i] + sp2.sites[i + 1]);
                            const Point pf = sp2.at(cv2.data(), xm);
                            const P2 pt = uv_at(xm);
                            off = std::max(off, surf.point_at(std::clamp(pf[0], 0.0, 1.0), std::clamp(pf[1], 0.0, 1.0)).distance(surf.point_at(pt.x, pt.y)));
                        }
                        if (off <= 0.15 * tolerance || count == 1024) {
                            pc_nurbs = NurbsCurve(3, false, sp2.degree + 1, sp2.size);
                            pc_nurbs.m_nurbsknot.assign(sp2.knots.begin() + 1, sp2.knots.end() - 1);
                            for (int i = 0; i < sp2.size; ++i)
                                pc_nurbs.set_cv(i, Point(cv2[i * 3], cv2[i * 3 + 1], 0.0));
                            break;
                        }
                        count = std::min(1024, count * 2);
                    }
                    double dev = 0.0;
                    for (int k = 0; k <= 16; ++k) {
                        const double x = k / 16.0;
                        const Point uv = pc_nurbs.point_at(x);
                        dev = std::max(dev, surf.point_at(std::clamp(uv[0], 0.0, 1.0), std::clamp(uv[1], 0.0, 1.0)).distance(c3.point_at(x)));
                    }
                    require(dev <= tolerance, "An edge of a driven solid lies off its face");
                    sides.push_back({qa, qb, c3, pc_nurbs});
                }
                return sides;
            };
            std::vector<std::vector<Side>> all_sides{make_sides(g.outer)};
            for (const std::vector<Piece>& hl : g.holes)
                all_sides.push_back(make_sides(hl));
            out_sheets.push_back(trimmed_loops(surf, all_sides, tolerance, 1.5 * sew_tol));
        }
    }
    require(!out_sheets.empty(), "A driven solid sweeps nothing");
    return brep_sew::solid(out_sheets, sew_tol);
}

BRep driven(const Polytope& p, const std::function<Xform(double)>& motion, double from, double to, double tolerance) {
    const double h = 1e-4 * (to - from);
    // The corners in the world, their velocities, and each face's lead at each of its corners.
    struct State {
        std::vector<Point> at;
        std::vector<std::vector<double>> lead;
    };
    const auto state = [&](double t) {
        State s;
        const Xform m = motion(t), m2 = motion(t - 2 * h), m1 = motion(t - h), p1 = motion(t + h), p2 = motion(t + 2 * h);
        std::vector<Vector> velocity;
        for (const Point& c : p.corners) {
            s.at.push_back(m.transform_point(c));
            velocity.push_back(((m2.transform_point(c) - p2.transform_point(c)) + (p1.transform_point(c) - m1.transform_point(c)) * 8.0) * (1.0 / (12 * h)));
        }
        for (size_t f = 0; f < p.faces.size(); ++f) {
            const Vector n = m.transform_vector(p.normals[f]);
            s.lead.emplace_back();
            double most = 0, fastest = 0;
            for (int c : p.faces[f]) {
                s.lead.back().push_back(n.dot(velocity[c]));
                most = std::max(most, std::abs(s.lead.back().back())), fastest = std::max(fastest, velocity[c].magnitude());
            }
            require(most > 1e-9 * fastest, "A face of a driven solid slides in its own plane");
        }
        return s;
    };
    const auto lead_at = [&](const State& s, int f, int corner) {
        for (size_t k = 0; k < p.faces[f].size(); ++k)
            if (p.faces[f][k] == corner)
                return s.lead[f][k];
        return 0.0;
    };
    // A point of the line: a corner (face < 0), or where a face's lead turns on an edge.
    struct Node {
        int face, at;
        bool operator==(const Node& o) const { return face == o.face && at == o.at; }
        bool operator<(const Node& o) const { return face != o.face ? face < o.face : at < o.at; }
    };
    const auto where = [&](const State& s, const Node& n) {
        if (n.face < 0)
            return s.at[n.at];
        const int a = p.edges[n.at][0], b = p.edges[n.at][1];
        const double la = lead_at(s, n.face, a), lb = lead_at(s, n.face, b);
        return s.at[a] + (s.at[b] - s.at[a]) * (la / (la - lb));
    };
    // The nodes along an edge from its first corner to its second, with each face's sign between them.
    struct Stretch {
        Node a, b;
        double sign[2];
    };
    const auto stretches = [&](const State& s, int e) {
        const int a = p.edges[e][0], b = p.edges[e][1];
        std::vector<std::pair<double, Node>> nodes{{0.0, {-1, a}}, {1.0, {-1, b}}};
        double la[2], lb[2];
        for (int k = 0; k < 2; ++k) {
            la[k] = lead_at(s, p.edges[e][2 + k], a), lb[k] = lead_at(s, p.edges[e][2 + k], b);
            if ((la[k] > 0) != (lb[k] > 0))
                nodes.push_back({la[k] / (la[k] - lb[k]), {p.edges[e][2 + k], e}});
        }
        std::sort(nodes.begin(), nodes.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
        std::vector<Stretch> out;
        for (size_t i = 0; i + 1 < nodes.size(); ++i) {
            const double mid = 0.5 * (nodes[i].first + nodes[i + 1].first);
            out.push_back({nodes[i].second, nodes[i + 1].second, {la[0] + (lb[0] - la[0]) * mid, la[1] + (lb[1] - la[1]) * mid}});
        }
        return out;
    };
    const auto line = [&](const State& s) {
        std::vector<std::pair<Node, Node>> segments;
        for (size_t f = 0; f < p.faces.size(); ++f) {
            std::vector<Node> turns;
            for (size_t k = 0; k < p.faces[f].size(); ++k)
                if ((s.lead[f][k] > 0) != (s.lead[f][(k + 1) % p.faces[f].size()] > 0))
                    turns.push_back({static_cast<int>(f), p.edge(p.faces[f][k], p.faces[f][(k + 1) % p.faces[f].size()])});
            if (turns.size() == 2)
                segments.push_back({turns[0], turns[1]});
        }
        for (size_t e = 0; e < p.edges.size(); ++e)
            for (const Stretch& st : stretches(s, static_cast<int>(e)))
                if ((st.sign[0] > 0) != (st.sign[1] > 0))
                    segments.push_back({st.a, st.b});
        // Chained into one loop, begun at its least node and run toward the lesser neighbour.
        std::vector<Node> loop;
        if (segments.empty())
            return loop;
        const auto least = std::min_element(segments.begin(), segments.end(), [](const auto& x, const auto& y) { return std::min(x.first, x.second) < std::min(y.first, y.second); });
        Node start = std::min(least->first, least->second), here = start;
        std::vector<bool> used(segments.size(), false);
        for (size_t step = 0; step <= segments.size(); ++step) {
            int next = -1;
            for (size_t i = 0; i < segments.size(); ++i)
                if (!used[i] && (segments[i].first == here || segments[i].second == here)) {
                    const Node other = segments[i].first == here ? segments[i].second : segments[i].first;
                    if (next < 0 || other < (segments[next].first == here ? segments[next].second : segments[next].first))
                        next = static_cast<int>(i);
                }
            if (next < 0)
                break;
            used[next] = true;
            loop.push_back(here);
            here = segments[next].first == here ? segments[next].second : segments[next].first;
        }
        if (!(here == start) || loop.size() != segments.size())
            loop.clear();
        return loop;
    };
    const auto same = [](const std::vector<Node>& a, const std::vector<Node>& b) { return a.size() == b.size() && std::equal(a.begin(), a.end(), b.begin()); };
    // The instants between which the line keeps its make-up.
    std::vector<std::pair<double, double>> spans;
    const int samples = 2048;
    double begun = from;
    std::vector<Node> now = line(state(from));
    if (now.empty())
        return driven_general(p, motion, from, to, tolerance);
    for (int i = 1; i <= samples; ++i) {
        const double t = from + (to - from) * i / samples;
        double reached = from + (to - from) * (i - 1) / samples;
        for (int guard = 0; guard < 64 && !same(line(state(t)), now); ++guard) {
            double a = std::max(reached, begun), b = t;
            for (int it = 0; it < 60; ++it) {
                const double mid = 0.5 * (a + b);
                (same(line(state(mid)), now) ? a : b) = mid;
            }
            spans.push_back({begun, a});
            begun = reached = b;
            now = line(state(b));
            if (now.empty())
                return driven_general(p, motion, from, to, tolerance);
        }
    }
    spans.push_back({begun, to});
    std::vector<BRep> sheets;
    for (const auto& [a, b] : spans) {
        if (b - a < 1e-9 * (to - from))
            continue;
        const std::vector<Node> loop = line(state(0.5 * (a + b)));
        for (size_t k = 0; k < loop.size(); ++k) {
            const Node n0 = loop[k], n1 = loop[(k + 1) % loop.size()];
            // A line across a face bounds what is swept only where the face's plane, seen from a point of the line, comes no nearer before or after: elsewhere the solid passes back over it.
            if (n0.face >= 0 && n0.face == n1.face)
                for (double u : {0.1, 0.3, 0.5, 0.7, 0.9}) {
                    const double t = a + (b - a) * u, step = 10 * h;
                    const State s = state(t);
                    const Point q0 = where(s, n0), q1 = where(s, n1), x = q0 + (q1 - q0) * 0.5;
                    double sum = 0;
                    for (double dt : {-step, step}) {
                        const Xform m = motion(t + dt);
                        sum += m.transform_vector(p.normals[n0.face]).dot(x - m.transform_point(p.corners[p.faces[n0.face][0]]));
                    }
                    const double moved = (motion(t + step).transform_point(p.corners[0]) - s.at[0]).magnitude();
                    if (sum <= -1e-6 * moved * moved / (1e-12 + (p.corners[p.faces[n0.face][0]] - p.corners[p.faces[n0.face][2]]).magnitude()))
                        return driven_general(p, motion, from, to, tolerance);
                }
            sheets.push_back(brep_sew::face(lofted(
                                                [&, n0, n1, a, b](double u, double v) {
                                                    const State s = state(a + (b - a) * u);
                                                    const Point q0 = where(s, n0), q1 = where(s, n1);
                                                    return q0 + (q1 - q0) * v;
                                                },
                                                tolerance, true),
                                            tolerance));
        }
    }
    // The trailing parts of the faces where the motion starts, the leading parts where it ends.
    for (int end = 0; end < 2; ++end) {
        const State s = state(end ? to : from);
        const double sign = end ? 1.0 : -1.0;
        for (size_t f = 0; f < p.faces.size(); ++f) {
            std::vector<Point> corners;
            for (size_t k = 0; k < p.faces[f].size(); ++k) {
                const int a = p.faces[f][k], b = p.faces[f][(k + 1) % p.faces[f].size()], e = p.edge(a, b);
                std::vector<Stretch> along = stretches(s, e);
                const bool forward = p.edges[e][0] == a;
                if (!forward)
                    std::reverse(along.begin(), along.end());
                const int side = p.edges[e][2] == static_cast<int>(f) ? 0 : 1;
                for (const Stretch& st : along)
                    if (st.sign[side] * sign > 0)
                        for (const Node& n : {forward ? st.a : st.b, forward ? st.b : st.a}) {
                            const Point q = where(s, n);
                            if (corners.empty() || (q.distance(corners.back()) > tolerance && q.distance(corners.front()) > tolerance))
                                corners.push_back(q);
                        }
            }
            if (corners.size() >= 3)
                sheets.push_back(face(polygon(corners), {}, tolerance));
        }
    }
    std::vector<Xform> inv_poses;
    inv_poses.reserve(129);
    for (int k = 0; k <= 128; ++k) {
        const std::optional<Xform> inv = motion(from + (to - from) * k / 128.0).inverse();
        require(inv.has_value(), "A driven motion must be invertible");
        inv_poses.push_back(*inv);
    }
    const auto covered = [&](const Point& w) {
        for (const Xform& inv : inv_poses) {
            const Point q = inv.transform_point(w);
            double most = -1e300;
            for (size_t f = 0; f < p.faces.size(); ++f)
                most = std::max(most, (q - p.corners[p.faces[f][0]]).dot(p.normals[f]));
            if (most < -20.0 * tolerance)
                return true;
        }
        return false;
    };
    for (const BRep& sh : sheets) {
        if (!sh.m_surfaces.empty() && sh.m_surfaces[0].kind() == Surface::Kind::Nurbs) {
            for (double u : {0.2, 0.5, 0.8})
                for (double v : {0.2, 0.5, 0.8})
                    if (covered(sh.m_surfaces[0].point_at(u, v)))
                        return driven_general(p, motion, from, to, tolerance);
        } else {
            Point c(0, 0, 0);
            for (const BRepVertex& vx : sh.m_vertices)
                c = c + Vector(vx.point[0], vx.point[1], vx.point[2]) * (1.0 / std::max<size_t>(1, sh.m_vertices.size()));
            if (!sh.m_vertices.empty() && covered(c))
                return driven_general(p, motion, from, to, tolerance);
        }
    }
    return brep_sew::solid(sheets, tolerance);
}

}

BRep carry(const BRep& solid, const Curve& path, const Vector& up, double tolerance) {
    require(solid.is_solid(), "A sweep of a solid needs a solid");
    const Ride ride(path, up, tolerance);
    std::vector<P2> polygon;
    double low = 0, high = 0;
    if (prism(solid, ride, polygon, low, high))
        return carried_prism(polygon, low, high, ride, tolerance);
    P2 axis;
    std::vector<Run> runs;
    if (revolved(solid, ride, axis, runs))
        return carried_revolved(axis, runs, ride, tolerance);
    Mill tool;
    if (mill(solid, ride, tool))
        return carried_mill(tool, ride, tolerance);
    Ring wheel;
    if (ring(solid, ride, wheel))
        return carried_ring(wheel, ride, tolerance);
    throw std::runtime_error("A solid carried along a path is swept where it is a convex prism standing on the path's plane, a solid of revolution about an upright axis, a bull-nose mill leaning the way it goes, or a ring standing across the path");
}

BRep drive(const BRep& solid, const std::function<Xform(double)>& motion, double from, double to, double tolerance) {
    require(solid.is_solid() && to > from, "A sweep of a solid needs a solid and a span of its motion");
    Polytope p;
    require(polytope(solid, p), "A solid driven by a motion is swept where it is convex and its faces are flat");
    return driven(p, motion, from, to, tolerance);
}

}

namespace laika_cpp::brep_sweep {

BRep carry(const BRep& solid, const Curve& path, const Vector& up, double tolerance) {
    return frame_impl::carry(solid, path, up, tolerance);
}

BRep drive(const BRep& solid, const std::function<Xform(double)>& motion, double from, double to, double tolerance) {
    return frame_impl::drive(solid, motion, from, to, tolerance);
}

}
