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
#include <numbers>
#include <numeric>
#include <optional>
#include <set>
#include <stdexcept>
#include <string_view>

namespace laika_cpp::brep_sweep::frame_impl {

namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Basics
// ═══════════════════════════════════════════════════════════════════════════
/// Throw a message where a condition fails.
void require(bool condition, std::string_view message) {
    if (!condition)
        throw std::runtime_error(std::string(message));
}

/// The value a fraction of the way from one to another.
double lerp(double a, double b, double f) {
    return a + (b - a) * f;
}

/// A point or a vector in a plane.
struct P2 {
    double x = 0; // First coordinate.
    double y = 0; // Second coordinate.

    P2 operator+(const P2& o) const {
        return {x + o.x, y + o.y};
    }

    P2 operator-(const P2& o) const {
        return {x - o.x, y - o.y};
    }

    P2 operator*(double s) const {
        return {x * s, y * s};
    }

    /// Scalar product.
    double dot(const P2& o) const {
        return x * o.x + y * o.y;
    }

    /// Signed area of the two vectors' parallelogram.
    double cross(const P2& o) const {
        return x * o.y - y * o.x;
    }

    /// Length.
    double norm() const {
        return std::hypot(x, y);
    }
};

/// A value that depends on one parameter.
struct Measure {
    virtual ~Measure() = default;

    /// Value at a parameter.
    virtual double at(double t) const = 0;
};

/// A least value and where it is taken.
struct Dip {
    double value = 1e300; // Least value.
    double where = 0; // Its parameter.
};

/// Whether a sampled value is no greater than its neighbours and not level with both.
bool may_dip(const std::vector<double>& v, int i) {

    const int last = static_cast<int>(v.size()) - 1;

    if (i > 0 && v[i - 1] < v[i])
        return false;

    if (i < last && v[i + 1] < v[i])
        return false;

    return !(i > 0 && i < last && v[i - 1] == v[i] && v[i + 1] == v[i]);
}

/// The dip of a measure between two parameters, narrowed by golden section.
Dip narrowed(
    const Measure& f,
    double lo,
    double hi,
    double slack
) {

    const double g = 0.5 * (std::sqrt(5.0) - 1.0);
    double x1 = hi - g * (hi - lo);
    double x2 = lo + g * (hi - lo);
    double f1 = f.at(x1);
    double f2 = f.at(x2);

    for (int k = 0; k < 80 && hi - lo > slack; ++k) {
        if (f1 < f2) {
            hi = x2;
            x2 = x1;
            f2 = f1;
            x1 = hi - g * (hi - lo);
            f1 = f.at(x1);
        } else {
            lo = x1;
            x1 = x2;
            f1 = f2;
            x2 = lo + g * (hi - lo);
            f2 = f.at(x2);
        }
    }

    if (f1 < f2)
        return {f1, x1};

    return {f2, x2};
}

/// The least value of a measure between two parameters: sampled, then each dip narrowed.
Dip least(
    const Measure& f,
    double a,
    double b,
    int samples = 512
) {

    std::vector<double> v(samples + 1);

    for (int i = 0; i <= samples; ++i)
        v[i] = f.at(a + (b - a) * i / samples);

    Dip best;
    best.where = a;

    for (int i = 0; i <= samples; ++i) {
        if (!may_dip(v, i))
            continue;

        const double lo = a + (b - a) * std::max(i - 1, 0) / samples;
        const double hi = a + (b - a) * std::min(i + 1, samples) / samples;
        Dip dip = narrowed(
            f,
            lo,
            hi,
            1e-14 * (b - a)
        );

        if (!(dip.value < v[i]))
            dip = {v[i], a + (b - a) * i / samples};

        if (dip.value < best.value)
            best = dip;
    }

    return best;
}

/// A condition that holds at some parameters.
struct Condition {
    virtual ~Condition() = default;

    /// Whether it holds at a parameter.
    virtual bool holds(double t) const = 0;
};

/// A stretch of a parameter.
struct Stretch {
    double from; // Start.
    double to; // End.
};

/// The parameters between which a condition changes from what it was before, halved so many times.
Stretch halved(
    const Condition& condition,
    bool before,
    double a,
    double b,
    int halvings
) {

    for (int it = 0; it < halvings; ++it) {
        const double middle = 0.5 * (a + b);

        if (condition.holds(middle) == before)
            a = middle;
        else
            b = middle;
    }

    return {a, b};
}

/// How finely the stretches where a condition holds are sought.
struct Search {
    int samples; // Even samples.
    int halvings; // Halvings of each change.
    double least; // Shortest stretch kept.
};

/// The stretches between two parameters where a condition holds.
std::vector<Stretch> stretches(
    const Condition& condition,
    double begin,
    double end,
    const Search& search
) {

    std::vector<Stretch> found;
    double from = begin;
    bool on = condition.holds(begin);

    for (int s = 1; s <= search.samples; ++s) {
        const double t = begin + (end - begin) * s / search.samples;
        const bool now = condition.holds(t);
        double change = t;

        if (now != on) {
            const Stretch around = halved(
                condition,
                on,
                begin + (end - begin) * (s - 1) / search.samples,
                t,
                search.halvings
            );

            if (on)
                change = around.from;
            else
                change = around.to;
        }

        if (on && (now != on || s == search.samples) && change - from > search.least)
            found.push_back({from, change});

        if (now != on) {
            from = change;
            on = now;
        }
    }

    return found;
}

// ═══════════════════════════════════════════════════════════════════════════
// Ride
// ═══════════════════════════════════════════════════════════════════════════
/// The frame that rides a path, seen in the path's plane.
struct Frame {
    P2 c; // Origin, the path's point.
    P2 T; // Tangent.
    P2 N; // Normal to the left.
    double speed; // Speed along the path.
    double turn; // Rate the frame turns at.
};

/// A path in a plane, seen in the frame that rides it at its start.
struct Ride {
    NurbsCurve curve; // The path.
    Point origin; // Its first point.
    Vector ex; // Tangent at its start.
    Vector ey; // Normal to the left at its start.
    Vector ez; // Normal of the plane.
    double t0 = 0; // First parameter.
    double t1 = 1; // Last parameter.
    std::vector<Vector> jet0; // Derivatives at the start.
    std::vector<Vector> jet1; // Derivatives at the end.
    bool polynomial = false; // Whether the path is the polynomial of its first jet.

    /// Ride a path in the plane square to `up`.
    Ride(const Curve& path, const Vector& up, double tolerance)
        : curve(path.nurbs()),
        ex(1, 0, 0),
        ey(0, 1, 0),
        ez(0, 0, 1) {

        require(
            path.is_valid() && up.magnitude() > 1e-12,
            "A path to carry a solid along needs a curve and the normal of its plane"
        );
        const std::pair<double, double> domain = path.domain();
        t0 = domain.first;
        t1 = domain.second;
        ez = up.normalized();
        jet0 = curve.evaluate(t0, curve.degree());
        jet1 = curve.evaluate(t1, curve.degree());
        polynomial = !curve.is_rational() && curve.cv_count() == curve.order();
        origin = Point(jet0[0][0], jet0[0][1], jet0[0][2]);
        require(
            jet0[1].magnitude() > 1e-12 && std::abs(jet0[1].normalized().dot(ez)) < 1e-9,
            "The path does not start in the plane it is carried in"
        );
        ex = jet0[1].normalized();
        ey = ez.cross(ex);

        for (int i = 0; i <= 64; ++i) {
            const std::vector<Vector> e = curve.evaluate(t0 + (t1 - t0) * i / 64, 1);
            const Point p(e[0][0], e[0][1], e[0][2]);
            require(
                std::abs((p - origin).dot(ez)) < tolerance,
                "The path leaves the plane it is carried in"
            );
            require(e[1].magnitude() > 1e-12, "The path stops, so no frame rides it");
        }
    }

    /// The path's point and two derivatives; past an end, the end's polynomial run on.
    std::array<Vector, 3> jet(double t) const {

        std::array<Vector, 3> d{Vector(0, 0, 0), Vector(0, 0, 0), Vector(0, 0, 0)};

        if (!polynomial && t >= t0 && t <= t1) {
            const std::vector<Vector> e = curve.evaluate(t, 2);

            for (int k = 0; k < 3; ++k)
                d[k] = e[k];

            return d;
        }

        const std::vector<Vector>* terms = &jet1;
        double h = t - t1;

        if (t < t1) {
            terms = &jet0;
            h = t - t0;
        }

        for (int k = 0; k < 3; ++k) {
            double term = 1.0;

            for (size_t m = k; m < terms->size(); ++m) {
                d[k] += (*terms)[m] * term;
                term *= h / double(m - k + 1);
            }
        }

        return d;
    }

    /// The frame at a parameter.
    Frame at(double t) const {

        std::array<Vector, 3> d = jet(t);
        d[0] = d[0] - Vector(origin[0], origin[1], origin[2]);
        const P2 c = across(d[0]);
        const P2 c1 = across(d[1]);
        const P2 c2 = across(d[2]);
        const double speed = c1.norm();
        const P2 T = c1 * (1.0 / speed);

        return {c, T, {-T.y, T.x}, speed, c1.cross(c2) / (speed * speed)};
    }

    /// A vector's part in the path's plane.
    P2 across(const Vector& v) const {
        return {v.dot(ex), v.dot(ey)};
    }

    /// The plane's point where a point of the frame stands at a parameter.
    P2 place(const P2& q, double t) const {

        const Frame a = at(t);

        return a.c + a.T * q.x + a.N * q.y;
    }

    /// A point of the plane as the frame sees it at a parameter.
    P2 local(const P2& p, double t) const {

        const Frame a = at(t);

        return {(p - a.c).dot(a.T), (p - a.c).dot(a.N)};
    }

    /// The point in space at a height above a point of the plane.
    Point lift(const P2& p, double z) const {
        return origin + ex * p.x + ey * p.y + ez * z;
    }

    /// Coordinates of a vector along the first frame's axes.
    Vector axes(const Vector& v) const {
        return Vector(v.dot(ex), v.dot(ey), v.dot(ez));
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Candidates
// ═══════════════════════════════════════════════════════════════════════════
/// A curve in a plane.
struct Trace {
    virtual ~Trace() = default;

    /// Point at a parameter.
    virtual P2 at(double t) const = 0;
};

/// A straight line from one point to another over the unit range.
struct Chord : Trace {
    P2 a; // Start.
    P2 b; // End.

    Chord(const P2& a, const P2& b) : a(a), b(b) {
    }

    P2 at(double s) const override {
        return a + (b - a) * s;
    }
};

/// What a candidate is known to be.
enum class Shape {
    Free, // Any curve.
    Line, // A straight line.
    Circle, // A circle in its angle.
};

/// A curve that may bound what is swept.
struct Candidate {
    std::shared_ptr<const Trace> trace; // Its points.
    double lo = 0; // First parameter.
    double hi = 1; // Last parameter.
    Shape shape = Shape::Free; // What it is known to be.
    P2 center{}; // Centre of a circle.
    double radius = 0; // Radius of a circle.

    /// Point at a parameter.
    P2 at(double t) const {
        return trace->at(t);
    }

    /// Point at a fraction of the range.
    P2 along(double k, double n) const {
        return trace->at(lo + (hi - lo) * k / n);
    }
};

/// The straight line between two points as a candidate.
Candidate straight(const P2& a, const P2& b) {
    return {std::make_shared<Chord>(a, b), 0.0, 1.0, Shape::Line};
}

/// A part of a candidate, run from one parameter to another.
struct Piece {
    int candidate; // Index of the candidate.
    double from; // First parameter.
    double to; // Last parameter.

    /// Parameter k of n steps along the piece.
    double step(double k, double n) const {
        return from + (to - from) * k / n;
    }
};

/// The squared distance of a candidate from a point.
struct SquaredGap : Measure {
    const Candidate& candidate; // The candidate.
    P2 p; // The point.

    SquaredGap(const Candidate& candidate, const P2& p) : candidate(candidate), p(p) {
    }

    double at(double t) const override {

        const P2 d = candidate.at(t) - p;

        return d.dot(d);
    }
};

/// The candidates with a polyline through each and the parameters they are cut at.
struct Cutting {
    const std::vector<Candidate>& cs; // Candidates.
    std::vector<std::vector<P2>> poly; // Points along each.
    std::vector<std::vector<double>> cuts; // Cut parameters of each.

    explicit Cutting(const std::vector<Candidate>& cs) : cs(cs), poly(cs.size()), cuts(cs.size()) {
    }

    /// Number of candidates.
    int count() const {
        return static_cast<int>(cs.size());
    }

    /// Width of a candidate's range.
    double width(int i) const {
        return cs[i].hi - cs[i].lo;
    }

    /// Parameter of a candidate at a place along its polyline.
    double param(int i, double k) const {
        return cs[i].lo + (cs[i].hi - cs[i].lo) * k / (poly[i].size() - 1);
    }

    /// Lay a polyline of so many segments through a candidate.
    void sample(int i, int segments) {

        for (int k = 0; k <= segments; ++k)
            poly[i].push_back(cs[i].along(k, segments));

        cuts[i] = {cs[i].lo, cs[i].hi};
    }

    /// Cut two candidates at a parameter of each, held within their ranges.
    void cut(
        int i,
        double x,
        int j,
        double y
    ) {

        cuts[i].push_back(std::clamp(x, cs[i].lo, cs[i].hi));
        cuts[j].push_back(std::clamp(y, cs[j].lo, cs[j].hi));
    }

    /// Cut a candidate where a point lies on it.
    void cut_beside(int j, const P2& p, double tolerance) {

        double best = 1e300;
        size_t at = 0;

        for (size_t b = 0; b + 1 < poly[j].size(); ++b) {
            const P2 q = poly[j][b];
            const P2 s = poly[j][b + 1] - q;
            const double u = std::clamp((p - q).dot(s) / std::max(s.dot(s), 1e-300), 0.0, 1.0);
            const double d = (p - (q + s * u)).norm();

            if (d < best) {
                best = d;
                at = b;
            }
        }

        if (best > 0.05 * (1.0 + p.norm()))
            return;

        const double lo = std::max(cs[j].lo, param(j, double(at) - 1.0));
        const double hi = std::min(cs[j].hi, param(j, double(at) + 2.0));
        const Dip dip = least(
            SquaredGap(cs[j], p),
            lo,
            hi,
            16
        );

        if (std::sqrt(dip.value) < tolerance)
            cuts[j].push_back(dip.where);
    }

    /// Cut every candidate but one where a point lies on it.
    void cut_beside_all(const P2& p, int skipped, double tolerance) {
        for (int j = 0; j < count(); ++j)
            if (j != skipped)
                cut_beside(j, p, tolerance);
    }

    /// Cut the candidates where another ends on them.
    void cut_at_ends(double tolerance) {
        for (int i = 0; i < count(); ++i)
            for (double end : {cs[i].lo, cs[i].hi})
                cut_beside_all(cs[i].at(end), i, tolerance);
    }
};

/// Twice the change of a candidate over a small step about a parameter.
P2 spread(const Candidate& c, double t, double h) {
    return c.at(t + h) - c.at(t - h);
}

/// Move two parameters by Newton's method to where two candidates meet.
bool meet(
    const Candidate& a,
    const Candidate& b,
    double& x,
    double& y
) {

    const double hx = 1e-6 * (a.hi - a.lo);
    const double hy = 1e-6 * (b.hi - b.lo);

    for (int it = 0; it < 40; ++it) {
        const P2 f = a.at(x) - b.at(y);

        if (f.norm() < 1e-13 * (1.0 + a.at(x).norm()))
            return true;

        const P2 dx = spread(a, x, hx) * (0.5 / hx);
        const P2 dy = spread(b, y, hy) * (-0.5 / hy);
        const double det = dx.cross(dy);

        if (std::abs(det) < 1e-9 * dx.norm() * dy.norm())
            return false;

        x -= f.cross(dy) / det;
        y -= dx.cross(f) / det;
    }

    return false;
}

/// The fractions at which two segments cross, or none where they are parallel or miss by a margin.
std::optional<P2> crossed(
    const std::vector<P2>& first,
    size_t a,
    const std::vector<P2>& second,
    size_t b,
    double margin
) {

    const P2 p = first[a];
    const P2 r = first[a + 1] - p;
    const P2 q = second[b];
    const P2 s = second[b + 1] - q;
    const double den = r.cross(s);

    if (std::abs(den) < 1e-14 * r.norm() * s.norm())
        return std::nullopt;

    const double u = (q - p).cross(s) / den;
    const double v = (q - p).cross(r) / den;

    if (u < -margin || u > 1.0 + margin || v < -margin || v > 1.0 + margin)
        return std::nullopt;

    return P2{u, v};
}

/// Cut two candidates where a pair of their polylines' segments leads to a true crossing.
void cut_segments(
    Cutting& c,
    int i,
    size_t a,
    int j,
    size_t b
) {

    const std::optional<P2> at = crossed(
        c.poly[i],
        a,
        c.poly[j],
        b,
        0.02
    );

    if (!at)
        return;

    const Candidate& first = c.cs[i];
    const Candidate& second = c.cs[j];
    double x = c.param(i, a + at->x);
    double y = c.param(j, b + at->y);

    if (!meet(
        first,
        second,
        x,
        y
    ))
        return;

    const double hx = 1e-6 * c.width(i);
    const double hy = 1e-6 * c.width(j);
    const double ex = 1e-9 * c.width(i);
    const double ey = 1e-9 * c.width(j);
    const P2 tx = spread(first, x, hx);
    const P2 ty = spread(second, y, hy);

    if (std::abs(tx.cross(ty)) < 1e-6 * tx.norm() * ty.norm())
        return;

    if (x < first.lo - ex || x > first.hi + ex || y < second.lo - ey || y > second.hi + ey)
        return;

    if (i == j && std::abs(x - y) < 1e3 * hx)
        return;

    c.cut(
        i,
        x,
        j,
        y
    );
}

/// Cut the candidates where they cross.
void cut_crossings(Cutting& c) {
    for (int i = 0; i < c.count(); ++i)
        for (int j = i; j < c.count(); ++j)
            for (size_t a = 0; a + 1 < c.poly[i].size(); ++a) {
                size_t first;

                if (i == j)
                    first = a + 2;
                else
                    first = 0;

                for (size_t b = first; b + 1 < c.poly[j].size(); ++b)
                    cut_segments(
                        c,
                        i,
                        a,
                        j,
                        b
                    );
            }
}

// ═══════════════════════════════════════════════════════════════════════════
// Outline
// ═══════════════════════════════════════════════════════════════════════════
/// A region in the plane.
struct Region {
    virtual ~Region() = default;

    /// Zero on the region's edge, negative inside, positive outside.
    virtual double depth(const P2& p) const = 0;
};

/// A piece of the region's edge.
struct Kept {
    Piece piece; // Part of a candidate.
    P2 a; // First point.
    P2 b; // Last point.
    bool used = false; // Whether a loop holds it.
};

/// The parameters of a candidate's cuts, those that fall together taken once.
std::vector<double> distinct_cuts(Cutting& cutting, int i, double tolerance) {

    const Candidate& candidate = cutting.cs[i];
    const double width = cutting.width(i);
    std::vector<double>& cuts = cutting.cuts[i];
    std::sort(cuts.begin(), cuts.end());
    std::vector<double> c{cuts[0]};

    for (double t : cuts)
        if (t - c.back() > 1e-6 * width ||
            ((candidate.at(t) - candidate.at(c.back())).norm() > tolerance &&
            t - c.back() > 1e-10 * width))
            c.push_back(t);

    if (c.size() > 1 && candidate.hi - c.back() <= 1e-6 * width && c.back() != candidate.hi)
        c.back() = candidate.hi;

    return c;
}

/// Whether a piece covers the same part of the edge as another candidate's.
bool repeats(
    const std::vector<Candidate>& cs,
    const Kept& o,
    const Kept& part,
    const P2& middle,
    double reach
) {

    const Piece& piece = o.piece;

    if (!(std::sqrt(least(
        SquaredGap(cs[piece.candidate], middle),
        piece.from,
        piece.to,
        64
    )
        .value) < reach))
        return false;

    const bool along = (o.a - part.a).norm() < reach && (o.b - part.b).norm() < reach;

    return along || ((o.a - part.b).norm() < reach && (o.b - part.a).norm() < reach);
}

/// The pieces of a cut candidate that lie on the region's edge and are not kept already.
void keep_pieces(
    Cutting& cutting,
    int i,
    const Region& region,
    double tolerance,
    std::vector<Kept>& kept
) {

    const Candidate& candidate = cutting.cs[i];
    const std::vector<double> c = distinct_cuts(cutting, i, tolerance);

    for (size_t k = 0; k + 1 < c.size(); ++k) {
        const P2 middle = candidate.at(0.5 * (c[k] + c[k + 1]));

        if (std::abs(region.depth(middle)) > tolerance)
            continue;

        const Kept part{{i, c[k], c[k + 1]}, candidate.at(c[k]), candidate.at(c[k + 1])};
        bool known = false;

        for (size_t o = 0; o < kept.size() && !known; ++o)
            known = repeats(
                cutting.cs,
                kept[o],
                part,
                middle,
                10 * tolerance
            );

        if (!known)
            kept.push_back(part);
    }
}

/// The unused piece that carries on from a point.
Kept& following(std::vector<Kept>& kept, const P2& end, double reach) {

    Kept* next = nullptr;

    for (Kept& k : kept)
        if (!k.used && ((k.a - end).norm() < reach || (k.b - end).norm() < reach)) {
            require(!next, "The edge of what a carried solid sweeps branches");
            next = &k;
        }

    require(next, "The edge of what a carried solid sweeps does not close");

    return *next;
}

/// The pieces joined end to end.
std::vector<std::vector<Piece>> joined(std::vector<Kept>& kept, double reach) {

    std::vector<std::vector<Piece>> loops;

    for (Kept& first : kept) {
        if (first.used)
            continue;

        first.used = true;
        std::vector<Piece> loop{first.piece};
        P2 end = first.b;

        while ((end - first.a).norm() > reach) {
            Kept& next = following(kept, end, reach);
            next.used = true;

            if ((next.a - end).norm() >= reach) {
                loop.push_back({next.piece.candidate, next.piece.to, next.piece.from});
                end = next.a;
            } else {
                loop.push_back(next.piece);
                end = next.b;
            }
        }

        loops.push_back(loop);
    }

    return loops;
}

/// Signed area within a loop.
double enclosed(const std::vector<Candidate>& cs, const std::vector<Piece>& loop) {

    double sum = 0;

    for (const Piece& p : loop)
        for (int k = 0; k < 32; ++k) {
            const Candidate& c = cs[p.candidate];
            const P2 a = c.at(p.step(k, 32));
            const P2 b = c.at(p.step(k + 1, 32));
            sum += 0.5 * a.cross(b);
        }

    return sum;
}

/// The loops of candidates that bound a region, the one that encloses the most first.
std::vector<std::vector<Piece>> outline(
    const std::vector<Candidate>& cs,
    const Region& region,
    double tolerance
) {

    Cutting cutting(cs);

    for (int i = 0; i < cutting.count(); ++i) {
        int segments = 384;

        if (cs[i].shape == Shape::Line)
            segments = 4;
        else if (cs[i].shape == Shape::Circle)
            segments = 96;

        cutting.sample(i, segments);
    }

    cut_crossings(cutting);
    cutting.cut_at_ends(tolerance);
    std::vector<Kept> kept;

    for (int i = 0; i < cutting.count(); ++i)
        keep_pieces(
            cutting,
            i,
            region,
            tolerance,
            kept
        );

    const std::vector<std::vector<Piece>> loops = joined(kept, 10 * tolerance);
    require(!loops.empty(), "A carried solid sweeps nothing");
    std::vector<std::pair<double, size_t>> order;

    for (size_t l = 0; l < loops.size(); ++l)
        order.push_back({-std::abs(enclosed(cs, loops[l])), l});

    std::sort(order.begin(), order.end());
    std::vector<std::vector<Piece>> sorted;

    for (const std::pair<double, size_t>& entry : order)
        sorted.push_back(loops[entry.second]);

    return sorted;
}

// ═══════════════════════════════════════════════════════════════════════════
// Curves
// ═══════════════════════════════════════════════════════════════════════════
/// First and second derivative of a piece by its fraction.
struct Slopes {
    P2 first; // First derivative.
    P2 second; // Second derivative.
};

/// Derivatives of a candidate inside its range, by central differences.
Slopes central(
    const Candidate& c,
    double t,
    double h,
    double length
) {

    const P2 o = c.at(t);
    const P2 m2 = c.at(t - 2 * h);
    const P2 m1 = c.at(t - h);
    const P2 p1 = c.at(t + h);
    const P2 p2 = c.at(t + 2 * h);
    const P2 first = (m2 - p2 + (p1 - m1) * 8.0) * (length / (12 * h));
    const P2 second = ((p1 + m1) * 16.0 - (p2 + m2) - o * 30.0) * (length * length / (12 * h * h));

    return {first, second};
}

/// Derivatives of a candidate near an end of its range, by steps to one side.
Slopes one_sided(
    const Candidate& c,
    double t,
    double s,
    double length
) {

    const P2 o = c.at(t);
    std::array<P2, 6> g;

    for (int k = 1; k < 6; ++k)
        g[k] = c.at(t + s * k) - o;

    const P2 first = (g[1] * 48.0 - g[2] * 36.0 + g[3] * 16.0 - g[4] * 3.0) * (length / (12 * s));
    const P2 second = (g[1] * -154.0 + g[2] * 214.0 - g[3] * 156.0 + g[4] * 61.0 - g[5] * 10.0) *
        (length * length / (12 * s * s));

    return {first, second};
}

/// Derivatives of a piece of a candidate by the piece's fraction.
Slopes slopes(const Candidate& c, double t, double length) {

    const double h = 1e-3 * (c.hi - c.lo);

    if (t - 2 * h >= c.lo && t + 2 * h <= c.hi)
        return central(
            c,
            t,
            h,
            length
        );

    double s;

    if (t - 2 * h < c.lo)
        s = h;
    else
        s = -h;

    return one_sided(
        c,
        t,
        s,
        length
    );
}

/// A piece of a candidate at a height as a quintic in so many even spans.
NurbsCurve quintic_of(
    const Candidate& c,
    const Piece& piece,
    const Ride& ride,
    double z,
    int spans
) {

    const double length = piece.to - piece.from;
    std::vector<nurbs_hermite::QuinticSpan> q(spans);
    Point p = ride.lift(c.at(piece.from), z);
    Vector d1(0, 0, 0);
    Vector d2(0, 0, 0);

    for (int i = 0; i <= spans; ++i) {
        double t;

        if (i == spans)
            t = piece.to;
        else
            t = piece.from + length * i / spans;

        const Slopes e = slopes(c, t, length);
        const Point here = ride.lift(c.at(t), z);
        const Vector f1 = ride.ex * e.first.x + ride.ey * e.first.y;
        const Vector f2 = ride.ex * e.second.x + ride.ey * e.second.y;

        if (i > 0)
            q[i - 1] = {double(i - 1) / spans, double(i) / spans, p, here, d1, f1, d2, f2};

        p = here;
        d1 = f1;
        d2 = f2;
    }

    const NurbsCurve curve = nurbs_hermite::quintic(q);
    require(curve.is_valid(), "The edge of what a carried solid sweeps could not be made a curve");

    return curve;
}

/// How far a quintic in so many spans lies from its piece.
double strayed(
    const NurbsCurve& curve,
    const Candidate& c,
    const Piece& piece,
    const Ride& ride,
    double z,
    int spans
) {

    const double length = piece.to - piece.from;
    double worst = 0;

    for (int i = 0; i < spans; ++i)
        for (double f : {0.3, 0.7}) {
            const double tau = (i + f) / spans;
            worst = std::max(
                worst,
                curve.point_at(tau).distance(ride.lift(c.at(piece.from + length * tau), z))
            );
        }

    return worst;
}

/// A piece of a circle at a height.
Curve arc_of(
    const Candidate& c,
    const Piece& piece,
    const Ride& ride,
    double z
) {

    const Point center = ride.lift(c.center, z);

    if (piece.to > piece.from)
        return Curve::circle(
            center,
            ride.ex,
            ride.ey,
            c.radius,
            piece.from,
            piece.to
        );

    return Curve::circle(
        center,
        ride.ex,
        ride.ey * -1.0,
        c.radius,
        -piece.from,
        -piece.to
    );
}

/// A piece of a candidate at a height: the line or arc it is, or a quintic within the tolerance.
Curve fitted(
    const Candidate& c,
    const Piece& piece,
    const Ride& ride,
    double z,
    double tolerance
) {

    if (c.shape == Shape::Line)
        return Curve::line(ride.lift(c.at(piece.from), z), ride.lift(c.at(piece.to), z));

    if (c.shape == Shape::Circle)
        return arc_of(
            c,
            piece,
            ride,
            z
        );

    for (int spans = 4; spans <= 2048; spans *= 2) {
        const NurbsCurve curve = quintic_of(
            c,
            piece,
            ride,
            z,
            spans
        );

        if (strayed(
            curve,
            c,
            piece,
            ride,
            z,
            spans
        ) < 0.01 * tolerance)
            return Curve(curve);
    }

    throw std::runtime_error(
        "The edge of what a carried solid sweeps could not be made a curve within the tolerance"
    );
}

/// Loops of pieces at a height as loops of curves.
std::vector<std::vector<Curve>> fitted_loops(
    const std::vector<Candidate>& cs,
    const std::vector<std::vector<Piece>>& loops,
    const Ride& ride,
    double z,
    double tolerance
) {

    std::vector<std::vector<Curve>> curves;

    for (const std::vector<Piece>& loop : loops) {
        curves.emplace_back();

        for (const Piece& p : loop)
            curves.back().push_back(fitted(
                cs[p.candidate],
                p,
                ride,
                z,
                tolerance
            ));
    }

    return curves;
}

/// The planar face within an outer loop of curves and its holes.
BRep planar(const std::vector<std::vector<Curve>>& curves, double tolerance) {
    return face(curves[0], {curves.begin() + 1, curves.end()}, tolerance);
}

/// The prism between two heights on the region within loops of pieces.
BRep prism_between(
    const std::vector<Candidate>& cs,
    const std::vector<std::vector<Piece>>& loops,
    const Ride& ride,
    const Stretch& heights,
    double tolerance
) {

    const BRep base = planar(
        fitted_loops(
            cs,
            loops,
            ride,
            heights.from,
            tolerance
        ),
        tolerance
    );

    return extrude(base, ride.ez * (heights.to - heights.from), tolerance);
}

// ═══════════════════════════════════════════════════════════════════════════
// Prism
// ═══════════════════════════════════════════════════════════════════════════
/// Whether every face of a solid is a plane along or square to the frame's upright.
bool upright(const BRep& solid, const Ride& ride) {

    for (const BRepFace& f : solid.m_faces) {
        const Surface& s = solid.m_surfaces[f.surface_index];

        if (s.kind() != Surface::Kind::Plane)
            return false;

        const double along = std::abs(s.z().dot(ride.ez));

        if (along > 1e-9 && along < 1.0 - 1e-9)
            return false;
    }

    return true;
}

/// Whether a point is among others.
bool contains(const std::vector<P2>& points, const P2& p) {

    for (const P2& q : points)
        if ((p - q).norm() < 1e-9)
            return true;

    return false;
}

/// Whether one point comes before another by first, then second coordinate.
bool before(const P2& a, const P2& b) {
    return a.x < b.x || (a.x == b.x && a.y < b.y);
}

/// The convex hull of points, anticlockwise.
std::vector<P2> hull_of(std::vector<P2> points) {

    std::sort(points.begin(), points.end(), before);
    std::vector<P2> hull;

    for (int pass = 0; pass < 2; ++pass) {
        const size_t base = hull.size();

        for (const P2& p : points) {
            while (hull.size() >= base + 2 &&
                (hull.back() - hull[hull.size() - 2]).cross(p - hull.back()) <= 1e-12)
                hull.pop_back();

            hull.push_back(p);
        }

        hull.pop_back();
        std::reverse(points.begin(), points.end());
    }

    return hull;
}

/// A convex prism standing on the path's plane.
struct Prism {
    std::vector<P2> polygon; // Outline, anticlockwise.
    Stretch heights{1e300, -1e300}; // Heights of its ends.
};

/// Whether every vertex of a solid stands at one of two heights.
bool level(const BRep& solid, const Ride& ride, const Stretch& heights) {

    for (const BRepVertex& v : solid.m_vertices) {
        const double z = (v.point - ride.origin).dot(ride.ez);

        if (std::abs(z - heights.from) > 1e-9 && std::abs(z - heights.to) > 1e-9)
            return false;
    }

    return true;
}

/// The convex prism a solid is, standing on the path's plane, if it is one.
std::optional<Prism> prism(const BRep& solid, const Ride& ride) {

    if (!upright(solid, ride))
        return std::nullopt;

    Prism result;
    std::vector<P2> points;

    for (const BRepVertex& v : solid.m_vertices) {
        const Vector d = v.point - ride.origin;
        result.heights.from = std::min(result.heights.from, d.dot(ride.ez));
        result.heights.to = std::max(result.heights.to, d.dot(ride.ez));
        const P2 p = ride.across(d);

        if (!contains(points, p))
            points.push_back(p);
    }

    const int corners = static_cast<int>(points.size());

    if (!level(solid, ride, result.heights) || corners < 3)
        return std::nullopt;

    if (solid.vertex_count() != 2 * corners || solid.face_count() != corners + 2)
        return std::nullopt;

    result.polygon = hull_of(points);

    if (result.polygon.size() != points.size())
        return std::nullopt;

    return result;
}

/// The path of a point of the frame.
struct Track : Trace {
    const Ride& ride; // The frame.
    P2 q; // The point.

    Track(const Ride& ride, const P2& q) : ride(ride), q(q) {
    }

    P2 at(double t) const override {
        return ride.place(q, t);
    }
};

/// The path of the point where a prism's side touches what it sweeps.
struct Contact : Trace, Condition {
    const Ride& ride; // The frame.
    P2 q; // First corner of the side.
    P2 d; // Direction of the side.
    P2 normal; // Outward normal of the side.
    double k; // Offset of the side along the turn.
    double length; // Length of the side.

    /// The contact on the side from one corner to another.
    Contact(const Ride& ride, const P2& a, const P2& b) : ride(ride), q(a) {

        const P2 side = b - a;
        d = side * (1.0 / side.norm());
        normal = {d.y, -d.x};

        if (std::abs(normal.x) < 1e-12)
            normal.x = 0;

        k = normal.y * q.x - normal.x * q.y;
        length = side.norm();
    }

    /// Distance of the contact from the first corner.
    double reach(double t) const {

        if (normal.x == 0)
            return k;

        const Frame a = ride.at(t);

        return normal.x * a.speed / a.turn + k;
    }

    bool holds(double t) const override {

        if (normal.x == 0)
            return k >= 0 && k <= length;

        const Frame a = ride.at(t);
        const double num = normal.x * a.speed + a.turn * k;

        if (a.turn > 0)
            return num >= 0 && num <= a.turn * length;

        return a.turn < 0 && num <= 0 && num >= a.turn * length;
    }

    P2 at(double t) const override {
        return ride.place(q + d * reach(t), t);
    }
};

/// How far a point lies outside a polygon carried along a path.
struct Outside : Measure {
    const std::vector<P2>& polygon; // The polygon.
    const Ride& ride; // The path.
    P2 p; // The point.

    Outside(const std::vector<P2>& polygon, const Ride& ride, const P2& p)
        : polygon(polygon),
        ride(ride),
        p(p) {
    }

    double at(double t) const override {

        const P2 q = ride.local(p, t);
        double most = -1e300;

        for (size_t i = 0; i < polygon.size(); ++i) {
            const P2 side = polygon[(i + 1) % polygon.size()] - polygon[i];
            most = std::max(most, (q - polygon[i]).cross(side) / side.norm());
        }

        return most;
    }
};

/// The region a convex polygon sweeps along a path.
struct SweptPolygon : Region {
    const std::vector<P2>& polygon; // The polygon.
    const Ride& ride; // The path.

    SweptPolygon(const std::vector<P2>& polygon, const Ride& ride) : polygon(polygon), ride(ride) {
    }

    double depth(const P2& p) const override {
        return least(Outside(polygon, ride, p), ride.t0, ride.t1).value;
    }
};

/// What a convex prism standing on the path's plane sweeps: the prism on what its outline sweeps.
BRep carried_prism(const Prism& body, const Ride& ride, double tolerance) {

    const std::vector<P2>& polygon = body.polygon;
    const size_t n = polygon.size();
    std::vector<Candidate> cs;

    for (double t : {ride.t0, ride.t1})
        for (size_t i = 0; i < n; ++i)
            cs.push_back(straight(ride.place(polygon[i], t), ride.place(polygon[(i + 1) % n], t)));

    for (size_t i = 0; i < n; ++i)
        cs.push_back({std::make_shared<Track>(ride, polygon[i]), ride.t0, ride.t1});

    const Search search{1024, 60, 1e-9 * (ride.t1 - ride.t0)};

    for (size_t i = 0; i < n; ++i) {
        const std::shared_ptr<const Contact> contact = std::make_shared<Contact>(
            ride,
            polygon[i],
            polygon[(i + 1) % n]
        );

        for (const Stretch& s : stretches(
            *contact,
            ride.t0,
            ride.t1,
            search
        ))
            cs.push_back({contact, s.from, s.to});
    }

    const std::vector<std::vector<Piece>> loops = outline(
        cs,
        SweptPolygon(polygon, ride),
        tolerance
    );

    return prism_between(
        cs,
        loops,
        ride,
        body.heights,
        tolerance
    );
}

// ═══════════════════════════════════════════════════════════════════════════
// Splines
// ═══════════════════════════════════════════════════════════════════════════
/// The most basis functions a spline may have at a parameter.
constexpr size_t basis_limit = 32;

/// The spline of an odd degree with even spans through as many points as it has control points.
struct Through {
    int degree; // Degree.
    int size; // Number of control points.
    std::vector<double> knots; // Knots, the outer ones repeated degree + 1 times.
    std::vector<double> sites; // Parameters of the points it runs through.
    std::vector<double> lu; // Factors of the basis at the sites.
    std::vector<int> pivot; // Row exchanged at each step of the factoring.

    /// The spline with `count` even spans over [0, 1].
    Through(int count, int degree)
        : degree(degree),
        size(count + degree),
        knots(degree + 1, 0.0),
        lu(size * size, 0.0),
        pivot(size) {

        for (int j = 1; j < count; ++j)
            knots.push_back(double(j) / count);

        knots.insert(knots.end(), degree + 1, 1.0);
        place_sites(count);

        for (int i = 0; i < size; ++i) {
            std::array<double, basis_limit> values;
            const int first = basis(sites[i], values);

            for (int j = 0; j <= degree; ++j)
                lu[i * size + first + j] = values[j];
        }

        for (int k = 0; k < size; ++k)
            eliminate(k);
    }

    /// Set the sites at the breaks and at even steps within the first and the last span.
    void place_sites(int count) {

        if (count <= 1) {
            for (int j = 0; j < degree; ++j)
                sites.push_back(double(j) / degree);

            sites.push_back(1.0);

            return;
        }

        const int inner = (degree + 1) / 2;

        for (int j = 0; j < inner; ++j)
            sites.push_back(double(j) / (inner * count));

        for (int j = 1; j < count; ++j)
            sites.push_back(double(j) / count);

        for (int j = inner - 1; j >= 0; --j)
            sites.push_back(1.0 - double(j) / (inner * count));
    }

    /// Clear a column of the factors below its pivot.
    void eliminate(int k) {

        const int below = std::min(size, k + degree + 2);
        const int beside = std::min(size, k + 2 * degree + 3);
        pivot[k] = k;

        for (int i = k + 1; i < below; ++i)
            if (std::abs(lu[i * size + k]) > std::abs(lu[pivot[k] * size + k]))
                pivot[k] = i;

        if (pivot[k] != k)
            std::swap_ranges(
                lu.begin() + k * size + k,
                lu.begin() + k * size + beside,
                lu.begin() + pivot[k] * size + k
            );

        for (int i = k + 1; i < below; ++i) {
            lu[i * size + k] /= lu[k * size + k];
            const double m = lu[i * size + k];

            for (int j = k + 1; j < beside; ++j)
                lu[i * size + j] -= m * lu[k * size + j];
        }
    }

    /// The basis functions that are not zero at a parameter; returns the first one's index.
    int basis(double x, std::array<double, basis_limit>& values) const {

        int span = degree;

        while (span < size - 1 && knots[span + 1] <= x)
            ++span;

        std::array<double, basis_limit> left;
        std::array<double, basis_limit> right;
        values[0] = 1;

        for (int j = 1; j <= degree; ++j) {
            left[j] = x - knots[span + 1 - j];
            right[j] = knots[span + j] - x;
            double saved = 0;

            for (int r = 0; r < j; ++r) {
                const double t = values[r] / (right[r + 1] + left[j - r]);
                values[r] = saved + right[r + 1] * t;
                saved = left[j - r] * t;
            }

            values[j] = saved;
        }

        return span - degree;
    }

    /// Turn values at the sites, `stride` apart, into control points in their place.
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

    /// Point of the spline with these control points at a parameter.
    Point at(const double* cv, double x) const {

        std::array<double, basis_limit> values;
        std::array<double, 3> p{0, 0, 0};
        const int first = basis(x, values);

        for (int j = 0; j <= degree; ++j)
            for (int d = 0; d < 3; ++d)
                p[d] += values[j] * cv[(first + j) * 3 + d];

        return Point(p[0], p[1], p[2]);
    }

    /// The knots without the outermost at either end.
    std::vector<double> inner_knots() const {
        return {knots.begin() + 1, knots.end() - 1};
    }
};

/// Curves in space over the unit range, told apart by a number.
struct Lines {
    virtual ~Lines() = default;

    /// Point of a line at a parameter.
    virtual Point at(double x, int line) const = 0;
};

/// Coordinates of a line's points at the sites of a spline.
void sample_line(
    const Lines& f,
    int line,
    const Through& spline,
    std::vector<double>& cv
) {
    for (int i = 0; i < spline.size; ++i) {
        const Point p = f.at(spline.sites[i], line);

        for (int d = 0; d < 3; ++d)
            cv[i * 3 + d] = p[d];
    }
}

/// How far the splines through the lines lie from them midway between the sites.
double missed(const Lines& f, int lines, const Through& spline) {

    std::vector<double> cv(3 * spline.size);
    double off = 0;

    for (int line = 0; line < lines; ++line) {
        sample_line(
            f,
            line,
            spline,
            cv
        );

        for (int d = 0; d < 3; ++d)
            spline.solve(&cv[d], 3);

        for (int i = 0; i + 1 < spline.size; ++i) {
            const double x = 0.5 * (spline.sites[i] + spline.sites[i + 1]);
            off = std::max(off, spline.at(cv.data(), x).distance(f.at(x, line)));
        }
    }

    return off;
}

/// The coarsest spline that lies within a seventh of the tolerance of every line.
Through fine(const Lines& f, int lines, double tolerance) {

    const int degree = 5;

    for (int count = 1; count <= 4096;) {
        const Through spline(count, degree);
        const double off = missed(f, lines, spline);

        if (off <= 0.15 * tolerance)
            return spline;

        const double finer = std::min(
            2.0,
            1.1 * std::pow(off / (0.15 * tolerance), 1.0 / (degree + 1))
        );
        count = std::max(count + 1, static_cast<int>(std::ceil(count * finer)));
    }

    throw std::runtime_error(
        "A surface of what a carried solid sweeps could not be made within the tolerance"
    );
}

/// A curve in space over the unit range.
struct SpaceCurve : Lines {

    /// Point at a parameter.
    virtual Point on(double x) const = 0;

    Point at(double x, int) const override {
        return on(x);
    }
};

/// The spline through a curve.
NurbsCurve threaded(const SpaceCurve& f, double tolerance) {

    const Through spline = fine(f, 1, tolerance);
    std::vector<double> cv(3 * spline.size);
    sample_line(
        f,
        0,
        spline,
        cv
    );

    for (int d = 0; d < 3; ++d)
        spline.solve(&cv[d], 3);

    NurbsCurve curve(
        3,
        false,
        spline.degree + 1,
        spline.size
    );
    curve.m_nurbsknot = spline.inner_knots();

    for (int i = 0; i < spline.size; ++i)
        curve.set_cv(i, Point(cv[i * 3], cv[i * 3 + 1], cv[i * 3 + 2]));

    require(curve.is_valid(), "A curve of what a carried solid sweeps could not be made");

    return curve;
}

/// A surface in space over the unit square.
struct Patch {
    virtual ~Patch() = default;

    /// Point at a pair of parameters.
    virtual Point at(double u, double v) const = 0;
};

/// Nine lines of a patch that run along one of its parameters.
struct PatchLines : Lines {
    const Patch& patch; // The patch.
    int way; // The parameter the lines run along.

    PatchLines(const Patch& patch, int way) : patch(patch), way(way) {
    }

    Point at(double x, int line) const override {

        if (way == 0)
            return patch.at(x, line / 8.0);

        return patch.at(line / 8.0, x);
    }
};

/// A grid of points or control points of a surface.
struct Grid {
    int rows; // Number along the first parameter.
    int columns; // Number along the second parameter.
    std::vector<double> cv; // Coordinates, row by row.

    /// Index of point k of a side: the first row, the last row, the first column, the last column.
    int side_index(int side, int k) const {

        if (side == 0)
            return k;

        if (side == 1)
            return (rows - 1) * columns + k;

        if (side == 2)
            return k * columns;

        return k * columns + columns - 1;
    }

    /// Number of points of a side.
    int side_count(int side) const {

        if (side < 2)
            return columns;

        return rows;
    }

    /// Whether a side is one point.
    bool pinched(int side) const {

        for (int k = 1; k < side_count(side); ++k)
            for (int d = 0; d < 3; ++d)
                if (!(std::abs(cv[side_index(side, k) * 3 + d] - cv[side_index(side, 0) * 3 + d]) <
                    1e-13))
                    return false;

        return true;
    }

    /// Give a side its first point throughout.
    void pinch(int side) {
        for (int k = 1; k < side_count(side); ++k)
            for (int d = 0; d < 3; ++d)
                cv[side_index(side, k) * 3 + d] = cv[side_index(side, 0) * 3 + d];
    }

    /// Point of the grid.
    Point at(int i, int j) const {

        const int k = (i * columns + j) * 3;

        return Point(cv[k], cv[k + 1], cv[k + 2]);
    }
};

/// A patch's points at the sites of a spline each way.
Grid sampled(const Patch& f, const Through& along, const Through& across) {

    Grid grid{along.size, across.size, std::vector<double>(along.size * across.size * 3)};

    for (int i = 0; i < grid.rows; ++i)
        for (int j = 0; j < grid.columns; ++j) {
            const Point p = f.at(along.sites[i], across.sites[j]);

            for (int d = 0; d < 3; ++d)
                grid.cv[(i * grid.columns + j) * 3 + d] = p[d];
        }

    return grid;
}

/// Turn the points of a grid into control points; a side that is one point keeps one.
void solve(Grid& grid, const Through& along, const Through& across) {

    std::array<bool, 4> one;

    for (int side = 0; side < 4; ++side)
        one[side] = grid.pinched(side);

    for (int j = 0; j < grid.columns; ++j)
        for (int d = 0; d < 3; ++d)
            along.solve(&grid.cv[j * 3 + d], grid.columns * 3);

    for (int i = 0; i < grid.rows; ++i)
        for (int d = 0; d < 3; ++d)
            across.solve(&grid.cv[i * grid.columns * 3 + d], 3);

    for (int side = 0; side < 4; ++side)
        if (one[side])
            grid.pinch(side);
}

/// The spline along the second parameter of a patch, a straight line where the patch is straight.
Through across_of(const Patch& f, double tolerance, bool straight) {

    if (straight)
        return Through(1, 1);

    return fine(PatchLines(f, 1), 9, tolerance);
}

/// The surface through a patch, ruled in the second parameter where the patch is straight in it.
NurbsSurface lofted(const Patch& f, double tolerance, bool straight = false) {

    const Through along = fine(PatchLines(f, 0), 9, tolerance);
    const Through across = across_of(f, tolerance, straight);
    Grid grid = sampled(f, along, across);
    solve(grid, along, across);
    NurbsSurface surface(
        3,
        false,
        along.degree + 1,
        across.degree + 1,
        grid.rows,
        grid.columns
    );
    surface.m_nurbsknot[0] = along.inner_knots();
    surface.m_nurbsknot[1] = across.inner_knots();

    for (int i = 0; i < grid.rows; ++i)
        for (int j = 0; j < grid.columns; ++j)
            surface.set_cv(i, j, grid.at(i, j));

    require(surface.is_valid(), "A surface of what a carried solid sweeps could not be made");

    for (int i = 0; i < 8; ++i)
        for (int j = 0; j < 8; ++j) {
            const double u = (i + 0.37) / 8;
            const double v = (j + 0.61) / 8;
            require(
                surface.point_at(u, v).distance(f.at(u, v)) <= 0.4 * tolerance,
                "A surface of what a carried solid sweeps could not be made within the tolerance"
            );
        }

    return surface;
}

/// The face on the surface through a patch.
BRep patch_face(const Patch& f, double tolerance, bool straight = false) {
    return brep_sew::face(lofted(f, tolerance, straight), tolerance);
}

// ═══════════════════════════════════════════════════════════════════════════
// Trimmed faces
// ═══════════════════════════════════════════════════════════════════════════
/// One side of a face's loop: a line of constant parameter, or a curve in space.
struct Side {
    P2 from; // First parameters.
    P2 to; // Last parameters.
    NurbsCurve curve; // Curve in space, or none for a line.
    NurbsCurve pcurve{}; // Curve in the parameters, where it is known.

    /// Way of a line: 0 along the first parameter, 1 along the second.
    int way() const {

        if (std::abs(from.y - to.y) < std::abs(from.x - to.x))
            return 0;

        return 1;
    }
};

/// Whether a curve stays within a distance of a point at nine even parameters.
bool stays(
    const NurbsCurve& curve,
    const Point& anchor,
    double reach,
    int first = 0
) {

    const std::pair<double, double> domain = curve.domain();

    for (int s = first; s <= 8; ++s) {
        const double t = domain.first + (domain.second - domain.first) * s / 8.0;

        if (!(curve.point_at(t).distance(anchor) <= reach))
            return false;
    }

    return true;
}

/// A face on part of a surface under construction.
struct Trimming {
    const NurbsSurface& surface; // The surface.
    double tolerance; // Modelling tolerance.
    double micro; // Longest side left out.
    BRep b; // The shape.
    std::vector<std::unique_ptr<Curve2d>> pcurves; // Parameter curves in use.

    /// The surface's point at a pair of parameters.
    Point on(const P2& q) const {
        return surface.point_at(q.x, q.y);
    }

    /// The vertex at a point.
    int vertex(const Point& p) {

        for (int i = 0; i < b.vertex_count(); ++i)
            if (b.m_vertices[i].point.distance(p) <= 0.5 * tolerance)
                return i;

        return b.add_vertex(p);
    }

    /// Whether a side is too short to keep, all of it beside a point.
    bool negligible(const Side& side, const P2& end, const Point& anchor) const {

        if (!((side.from - side.to).norm() <= 1e-3) || !(on(end).distance(anchor) <= micro))
            return false;

        return !side.curve.is_valid() || stays(side.curve, anchor, micro);
    }

    /// The sides of a loop without those too short to keep.
    std::vector<Side> pruned(const std::vector<Side>& raw) const {

        std::vector<Side> loop;

        for (const Side& side : raw) {
            P2 start;

            if (loop.empty())
                start = side.from;
            else
                start = loop.back().to;

            if (!negligible(side, side.to, on(start)))
                loop.push_back(side);
        }

        while (loop.size() > 2 && negligible(loop.back(), loop.back().from, on(loop[0].from)))
            loop.pop_back();

        return loop;
    }
};

/// Hold a joint on the line of constant parameter a side runs along.
void hold_on(const Side& side, const P2& end, P2& joint) {

    if (side.curve.is_valid())
        return;

    if (side.way() == 0)
        joint.y = end.y;
    else
        joint.x = end.x;
}

/// Bring the ends of neighbouring sides that nearly meet together.
void close_gaps(std::vector<Side>& loop) {
    for (size_t k = 0; k < loop.size(); ++k) {
        Side& previous = loop[k];
        Side& next = loop[(k + 1) % loop.size()];

        if (!((previous.to - next.from).norm() <= 1e-2))
            continue;

        P2 joint = (previous.to + next.from) * 0.5;
        hold_on(previous, previous.from, joint);
        hold_on(next, next.from, joint);
        previous.to = joint;
        next.from = joint;
    }
}

/// Use a side given by a curve between two vertices.
void use_curve(
    Trimming& t,
    const Side& side,
    int from,
    int to,
    std::vector<brep_make::Use>& uses
) {

    const Point a(side.from.x, side.from.y, 0);
    const Point c(side.to.x, side.to.y, 0);
    BRep& b = t.b;

    if (from == to && stays(side.curve, b.m_vertices[from].point, 2.0 * t.tolerance)) {
        if ((side.from - side.to).norm() > 1e-12)
            uses.push_back({b.add_edge(-1, from, to), BRepOrientation::Forward, a, c, true});

        return;
    }

    NurbsCurve curve = side.curve;
    curve.set_cv(0, b.m_vertices[from].point);
    curve.set_cv(curve.cv_count() - 1, b.m_vertices[to].point);
    const Curve2d* given = nullptr;

    if (side.pcurve.is_valid()) {
        NurbsCurve pcurve = side.pcurve;
        pcurve.set_cv(0, a);
        pcurve.set_cv(pcurve.cv_count() - 1, c);
        t.pcurves.push_back(std::make_unique<Curve2d>(pcurve));
        given = t.pcurves.back().get();
    }

    const int edge = b.add_edge(b.add_curve_3d(curve), from, to);
    uses.push_back({edge, BRepOrientation::Forward, a, c, false, given});
}

/// Use a side along a line of constant parameter between two vertices.
void use_line(
    Trimming& t,
    const Side& side,
    int from,
    int to,
    std::vector<brep_make::Use>& uses
) {

    const Point a(side.from.x, side.from.y, 0);
    const Point c(side.to.x, side.to.y, 0);
    const int way = side.way();
    double fixed = side.from.y;
    double start = side.from.x;
    double end = side.to.x;

    if (way == 1) {
        fixed = side.from.x;
        start = side.from.y;
        end = side.to.y;
    }

    if (std::abs(end - start) <= 1e-12)
        return;

    BRep& b = t.b;
    NurbsCurve line = t.surface.iso_curve(way, fixed);
    line.trim(std::min(start, end), std::max(start, end));

    if (from == to &&
        stays(
            line,
            b.m_vertices[from].point,
            2.0 * t.tolerance,
            1
        )) {
        uses.push_back({b.add_edge(-1, from, to), BRepOrientation::Forward, a, c, true});

        return;
    }

    int first = to;
    int last = from;
    BRepOrientation orientation = BRepOrientation::Reversed;

    if (start < end) {
        first = from;
        last = to;
        orientation = BRepOrientation::Forward;
    }

    line.set_cv(0, b.m_vertices[first].point);
    line.set_cv(line.cv_count() - 1, b.m_vertices[last].point);
    uses.push_back({b.add_edge(b.add_curve_3d(line), first, last), orientation, a, c, true});
}

/// The edges of a loop and their uses.
std::vector<brep_make::Use> loop_uses(Trimming& t, const std::vector<Side>& raw) {

    std::vector<Side> loop = t.pruned(raw);
    close_gaps(loop);
    std::vector<int> corners;

    for (const Side& side : loop)
        corners.push_back(t.vertex(t.on(side.from)));

    std::vector<brep_make::Use> uses;

    for (size_t k = 0; k < loop.size(); ++k) {
        const int from = corners[k];
        const int to = corners[(k + 1) % loop.size()];

        if (loop[k].curve.is_valid())
            use_curve(
                t,
                loop[k],
                from,
                to,
                uses
            );
        else
            use_line(
                t,
                loop[k],
                from,
                to,
                uses
            );
    }

    return uses;
}

/// A face on part of a surface, within an outer loop of sides and its holes.
BRep trimmed(
    const NurbsSurface& surface,
    const std::vector<std::vector<Side>>& loops,
    double tolerance,
    double micro
) {

    Trimming t{surface, tolerance, micro, BRep(), {}};
    t.b.name = "face";
    const int index = t.b.add_surface(Surface(surface));
    std::vector<std::vector<brep_make::Use>> all;

    for (const std::vector<Side>& loop : loops) {
        std::vector<brep_make::Use> uses = loop_uses(t, loop);

        if (!uses.empty())
            all.push_back(std::move(uses));
    }

    t.b.add_shell({brep_make::face(
        t.b,
        index,
        all,
        tolerance
    )});
    brep_make::checked(t.b, "The face");

    return t.b;
}

// ═══════════════════════════════════════════════════════════════════════════
// Solid of revolution
// ═══════════════════════════════════════════════════════════════════════════
/// What a run of a meridian is.
enum class Turned {
    Flat, // A flat end.
    Cylinder, // The side of a cylinder.
    Torus, // The outer arc of a torus.
};

/// One run of the meridian of a solid of revolution, from its lower end to its upper.
struct Run {
    Turned kind = Turned::Flat; // What it is.
    double r0 = 0; // Radius at the lower end.
    double z0 = 0; // Height of the lower end.
    double r1 = 0; // Radius at the upper end.
    double z1 = 0; // Height of the upper end.
    double major = 0; // Major radius of a torus.
    double minor = 0; // Minor radius of a torus.
    double v0 = 0; // Angle of a torus at the lower end.
    double v1 = 0; // Angle of a torus at the upper end.

    /// Angle of a torus at a fraction of the run.
    double angle(double f) const {
        return v0 + (v1 - v0) * f;
    }

    /// Radius at a fraction of the run.
    double radius(double f) const {

        if (kind == Turned::Torus)
            return major + minor * std::cos(angle(f));

        return r0 + (r1 - r0) * f;
    }

    /// Height at a fraction of the run.
    double height(double f) const {

        if (kind == Turned::Torus)
            return z0 + minor * (std::sin(angle(f)) - std::sin(v0));

        return z0 + (z1 - z0) * f;
    }
};

/// A solid of revolution about an upright axis with a meridian that only rises.
struct Revolved {
    P2 axis; // Where the axis stands.
    std::vector<Run> runs; // The meridian from the bottom up.
};

/// The place of the one upright axis all round faces share, if they do.
std::optional<P2> shared_axis(const BRep& solid, const Ride& ride) {

    std::optional<P2> axis;

    for (const BRepFace& f : solid.m_faces) {
        const Surface& s = solid.m_surfaces[f.surface_index];
        const Surface::Kind kind = s.kind();

        if (kind != Surface::Kind::Plane && kind != Surface::Kind::Cylinder &&
            kind != Surface::Kind::Torus)
            return std::nullopt;

        if (s.z().cross(ride.ez).magnitude() > 1e-9)
            return std::nullopt;

        if (kind == Surface::Kind::Plane)
            continue;

        const P2 here = ride.across(s.origin() - ride.origin);

        if (axis && (here - *axis).norm() > 1e-9)
            return std::nullopt;

        axis = here;
    }

    return axis;
}

/// The ranges a face's edges reach over.
struct Extent {
    double rmax = 0; // Greatest radius.
    double zmin = 1e300; // Least height.
    double zmax = -1e300; // Greatest height.
    double vmin = 1e300; // Least angle on a torus.
    double vmax = -1e300; // Greatest angle on a torus.
};

/// Reach the ranges of a face over a point of one of its edges.
void reach_over(
    Extent& e,
    const Vector& d,
    const P2& axis,
    const Ride& ride,
    const Surface& s
) {

    const double r = (ride.across(d) - axis).norm();
    const double z = d.dot(ride.ez);
    e.rmax = std::max(e.rmax, r);
    e.zmin = std::min(e.zmin, z);
    e.zmax = std::max(e.zmax, z);

    if (s.kind() != Surface::Kind::Torus)
        return;

    const double centre = (s.origin() - ride.origin).dot(ride.ez);
    const double v = std::atan2(z - centre, r - s.radius());
    e.vmin = std::min(e.vmin, v);
    e.vmax = std::max(e.vmax, v);
}

/// The ranges a face reaches over.
Extent extent_of(
    const BRep& solid,
    const BRepFace& f,
    const P2& axis,
    const Ride& ride
) {

    const Surface& s = solid.m_surfaces[f.surface_index];
    Extent extent;

    for (const BRepRef& wr : f.wires)
        for (const BRepRef& er : solid.m_wires[wr.index].edges) {
            const BRepEdge& e = solid.m_edges[er.index];

            if (e.degenerated || e.curve_3d_index < 0)
                continue;

            const Curve& c = solid.m_curves_3d[e.curve_3d_index];
            std::pair<double, double> range{e.range[0], e.range[1]};

            if (e.range[0] == e.range[1])
                range = c.domain();

            for (int k = 0; k <= 8; ++k)
                reach_over(
                    extent,
                    c.point_at(range.first + (range.second - range.first) * k / 8) -
                        ride.origin,
                    axis,
                    ride,
                    s
                );
        }

    return extent;
}

/// The run a round face makes, if it is a cylinder's side or the outer arc of a torus.
std::optional<Run> round_run(const Surface& s, const Extent& e, const Ride& ride) {

    if (s.kind() == Surface::Kind::Cylinder) {
        if (std::abs(e.rmax - s.radius()) > 1e-9 || e.zmax - e.zmin < 1e-9)
            return std::nullopt;

        return Run{Turned::Cylinder, s.radius(), e.zmin, s.radius(), e.zmax};
    }

    const double half = 0.5 * std::numbers::pi;
    const double centre = (s.origin() - ride.origin).dot(ride.ez);

    if (e.vmin < -half - 1e-9 || e.vmax > half + 1e-9 || e.vmax - e.vmin < 1e-9)
        return std::nullopt;

    const double r0 = s.radius() + s.minor() * std::cos(e.vmin);
    const double z0 = centre + s.minor() * std::sin(e.vmin);
    const double r1 = s.radius() + s.minor() * std::cos(e.vmax);
    const double z1 = centre + s.minor() * std::sin(e.vmax);

    return Run{Turned::Torus, r0, z0, r1, z1, s.radius(), s.minor(), e.vmin, e.vmax};
}

/// Whether one run stands lower than another.
bool lower(const Run& a, const Run& b) {
    return a.z0 + a.z1 < b.z0 + b.z1;
}

/// The runs of a solid's meridian from the bottom up, or none where they do not make one.
std::vector<Run> meridian(const BRep& solid, const P2& axis, const Ride& ride) {

    std::vector<Run> flats;
    std::vector<Run> sides;
    double bottom = 1e300;
    double top = -1e300;

    for (const BRepFace& f : solid.m_faces) {
        const Surface& s = solid.m_surfaces[f.surface_index];
        const Extent e = extent_of(
            solid,
            f,
            axis,
            ride
        );
        bottom = std::min(bottom, e.zmin);
        top = std::max(top, e.zmax);

        if (s.kind() == Surface::Kind::Plane) {
            if (f.wires.size() != 1 || e.zmax - e.zmin > 1e-9)
                return {};

            flats.push_back({Turned::Flat, 0, e.zmin, e.rmax, e.zmin});
            continue;
        }

        const std::optional<Run> side = round_run(s, e, ride);

        if (!side)
            return {};

        sides.push_back(*side);
    }

    std::sort(sides.begin(), sides.end(), lower);
    std::vector<Run> runs;

    for (const Run& f : flats)
        if (std::abs(f.z0 - bottom) < 1e-9)
            runs.push_back(f);

    runs.insert(runs.end(), sides.begin(), sides.end());

    for (const Run& f : flats)
        if (std::abs(f.z0 - top) < 1e-9)
            runs.push_back({Turned::Flat, f.r1, f.z0, 0, f.z0});

    if (runs.size() != flats.size() + sides.size() || runs.size() < 3)
        return {};

    if (runs.front().kind != Turned::Flat || runs.back().kind != Turned::Flat)
        return {};

    return runs;
}

/// Square of a run's radius at a fraction of it.
double squared_radius(const Run& run, double f) {
    return run.radius(f) * run.radius(f);
}

/// Volume per angle of a torus's slice, by the angle about its tube.
double torus_slice(double major, double minor, double v) {
    return std::pow(major + minor * std::cos(v), 2) * minor * std::cos(v);
}

/// Volume of a torus's arc between two angles by one step of Simpson's rule.
double torus_step(
    double major,
    double minor,
    double a,
    double b
) {

    const double m = 0.5 * (a + b);
    const double ends = torus_slice(major, minor, a) + torus_slice(major, minor, b);

    return std::numbers::pi * (b - a) / 6.0 * (ends + 4.0 * torus_slice(major, minor, m));
}

/// Add the volume within a run to a sum.
void add_volume(const Run& run, double& volume) {

    if (run.kind == Turned::Torus) {
        for (int k = 0; k < 256; ++k)
            volume += torus_step(
                run.major,
                run.minor,
                run.v0 + (run.v1 - run.v0) * k / 256.0,
                run.v0 + (run.v1 - run.v0) * (k + 1) / 256.0
            );

        return;
    }

    for (int k = 0; k < 64; ++k) {
        const double a = k / 64.0;
        const double b = (k + 1) / 64.0;
        const double m = 0.5 * (a + b);
        const double sum = squared_radius(run, a) + squared_radius(run, b) +
            4.0 * squared_radius(run, m);
        volume += std::numbers::pi * (run.height(b) - run.height(a)) / 6.0 * sum;
    }
}

/// The solid of revolution about an upright axis a solid is, if its meridian only rises.
std::optional<Revolved> revolved(const BRep& solid, const Ride& ride) {

    const std::optional<P2> axis = shared_axis(solid, ride);

    if (!axis)
        return std::nullopt;

    const std::vector<Run> runs = meridian(solid, *axis, ride);

    if (runs.empty())
        return std::nullopt;

    double volume = 0;

    for (size_t i = 0; i < runs.size(); ++i) {
        if (i > 0 &&
            (std::abs(runs[i].r0 - runs[i - 1].r1) > 1e-9 ||
            std::abs(runs[i].z0 - runs[i - 1].z1) > 1e-9))
            return std::nullopt;

        add_volume(runs[i], volume);
    }

    if (!(std::abs(volume - solid.volume_exact(1e-9)) < 1e-6 * volume))
        return std::nullopt;

    return Revolved{*axis, runs};
}

/// An upright axis carried along a path.
struct Axle {
    P2 axis; // Where the axis stands in the frame.
    const Ride& ride; // The path.

    /// The axis's point at a parameter.
    P2 centre(double t) const {
        return ride.place(axis, t);
    }

    /// The axis's velocity over the frame's axes.
    P2 velocity(const Frame& a) const {
        return {a.speed - a.turn * axis.y, a.turn * axis.x};
    }

    /// The direction the axis moves in.
    P2 heading(double t) const {

        const Frame a = ride.at(t);
        const P2 f = velocity(a);
        const P2 v = a.T * f.x + a.N * f.y;

        return v * (1.0 / v.norm());
    }

    /// The point at a distance to the left of the axis's path.
    P2 beside(double t, double distance) const {

        const P2 h = heading(t);

        return centre(t) + P2{-h.y, h.x} * distance;
    }

    /// Require the axis never to stop.
    void check() const {
        for (int i = 0; i <= 256; ++i) {
            const Frame a = ride.at(ride.t0 + (ride.t1 - ride.t0) * i / 256);
            require(
                velocity(a).norm() > 1e-9 * a.speed,
                "The axis of a carried solid of revolution stops on its way"
            );
        }
    }
};

/// A circle in its angle.
struct Rim : Trace {
    P2 c; // Centre.
    double radius; // Radius.

    Rim(const P2& c, double radius) : c(c), radius(radius) {
    }

    P2 at(double a) const override {
        return c + P2{std::cos(a), std::sin(a)} * radius;
    }
};

/// The curve at a distance to the left of an axis's path.
struct Beside : Trace {
    const Axle& axle; // The axis.
    double distance; // The distance.

    Beside(const Axle& axle, double distance) : axle(axle), distance(distance) {
    }

    P2 at(double t) const override {
        return axle.beside(t, distance);
    }
};

/// The squared distance of a point from an axis's path.
struct AxleGap : Measure {
    const Axle& axle; // The axis.
    P2 p; // The point.

    AxleGap(const Axle& axle, const P2& p) : axle(axle), p(p) {
    }

    double at(double t) const override {

        const P2 d = axle.centre(t) - p;

        return d.dot(d);
    }
};

/// The region within a distance of an axis's path.
struct Tube : Region {
    const Axle& axle; // The axis.
    double radius; // The distance.

    Tube(const Axle& axle, double radius) : axle(axle), radius(radius) {
    }

    double depth(const P2& p) const override {
        return std::sqrt(least(AxleGap(axle, p), axle.ride.t0, axle.ride.t1).value) - radius;
    }
};

/// The curves that may bound what a disc about an axis sweeps.
std::vector<Candidate> disc_candidates(const Axle& axle, double radius) {

    const Ride& ride = axle.ride;
    const double turn = 2.0 * std::numbers::pi;
    std::vector<Candidate> cs;

    for (int end = 0; end < 2; ++end) {
        double t;

        if (end)
            t = ride.t1;
        else
            t = ride.t0;

        double sign;

        if (end)
            sign = -1.0;
        else
            sign = 1.0;

        const P2 c = axle.centre(t);
        const P2 ahead = axle.heading(t) * sign;
        const double from = std::atan2(ahead.y, ahead.x);
        const std::shared_ptr<const Trace> rim = std::make_shared<Rim>(c, radius);
        cs.push_back({rim, from, from + turn, Shape::Circle, c, radius});
    }

    for (double side : {1.0, -1.0})
        cs.push_back({std::make_shared<Beside>(axle, side * radius), ride.t0, ride.t1});

    return cs;
}

/// Whether a piece comes before another by candidate, then by lowest parameter.
bool starts_before(const Piece& a, const Piece& b) {

    if (a.candidate != b.candidate)
        return a.candidate < b.candidate;

    return std::min(a.from, a.to) < std::min(b.from, b.to);
}

/// Run a loop backwards.
void reverse(std::vector<Piece>& loop) {

    std::reverse(loop.begin(), loop.end());

    for (Piece& p : loop)
        std::swap(p.from, p.to);
}

/// The loops that bound what a disc sweeps, all anticlockwise and begun at their first candidate.
std::vector<std::vector<Piece>> disc_outline(
    const std::vector<Candidate>& cs,
    const Axle& axle,
    double radius,
    double tolerance
) {

    std::vector<std::vector<Piece>> loops = outline(cs, Tube(axle, radius), tolerance);

    for (std::vector<Piece>& loop : loops) {
        if (enclosed(cs, loop) < 0)
            reverse(loop);

        const std::vector<Piece>::iterator first = std::min_element(
            loop.begin(),
            loop.end(),
            starts_before
        );
        std::rotate(loop.begin(), first, loop.end());
    }

    return loops;
}

/// What the side of a cylinder sweeps, with the flat ends that stand on it.
BRep cylinder_wall(
    const Run& run,
    const Axle& axle,
    bool below,
    bool above,
    double tolerance
) {

    const Ride& ride = axle.ride;
    const std::vector<Candidate> cs = disc_candidates(axle, run.r0);
    const BRep wall = prism_between(
        cs,
        disc_outline(
            cs,
            axle,
            run.r0,
            tolerance
        ),
        ride,
        {run.z0, run.z1},
        tolerance
    );
    std::vector<int> chosen;

    for (int f = 0; f < wall.face_count(); ++f) {
        const Surface& s = wall.m_surfaces[wall.m_faces[f].surface_index];
        const bool flat = s.kind() == Surface::Kind::Plane &&
            s.z().cross(ride.ez).magnitude() < 1e-9;
        const double z = (s.origin() - ride.origin).dot(ride.ez);
        bool ends;

        if (std::abs(z - run.z0) < 1e-9)
            ends = below;
        else
            ends = above;

        if (!flat || ends)
            chosen.push_back(f);
    }

    return brep_sew::faces(wall, chosen);
}

/// Number of steps between the heights at which a torus's arc is taken.
constexpr int arc_levels = 32;

/// The regions a torus's arc sweeps at even heights along it.
struct Levels {
    int small; // Level of the lesser radius.
    int large; // Level of the greater radius.
    size_t lasting; // Number of loops that last over the whole arc.
    std::vector<std::vector<Candidate>> cs; // Candidates at each level.
    std::vector<std::vector<std::vector<Piece>>> loops; // Loops at each level.

    /// Require the lasting loops to keep their make-up at a level.
    void check(int j) const {

        const std::string_view why =
            "What a carried solid of revolution sweeps changes its shape along a torus";
        require(loops[j].size() >= lasting && loops[j].size() <= loops[small].size(), why);

        for (size_t l = 0; l < lasting; ++l) {
            const std::vector<Piece>& loop = loops[j][l];
            const std::vector<Piece>& kept = loops[large][l];
            require(loop.size() == kept.size(), why);

            for (size_t k = 0; k < kept.size(); ++k)
                require(loop[k].candidate == kept[k].candidate, why);
        }
    }
};

/// The regions a torus's arc sweeps, level by level.
Levels levels_of(const Run& run, const Axle& axle, double tolerance) {

    Levels levels;

    if (run.r0 < run.r1)
        levels.small = 0;
    else
        levels.small = arc_levels;

    levels.large = arc_levels - levels.small;

    for (int j = 0; j <= arc_levels; ++j) {
        const double radius = run.radius(double(j) / arc_levels);
        levels.cs.push_back(disc_candidates(axle, radius));
        levels.loops.push_back(disc_outline(
            levels.cs[j],
            axle,
            radius,
            tolerance
        ));
    }

    levels.lasting = levels.loops[levels.large].size();

    for (int j = 0; j <= arc_levels; ++j)
        levels.check(j);

    return levels;
}

// ═══════════════════════════════════════════════════════════════════════════
// Peaks inside a loop of the path
// ═══════════════════════════════════════════════════════════════════════════
/// The radius of the circle that touches a path at a point and passes through another one.
struct TouchingCircle : Measure {
    std::vector<P2> d; // Derivatives of the path at the point.
    P2 normal; // Its normal there.

    double at(double step) const override {

        P2 sum;
        double den = 0;
        double power = 1;
        double lower = 0;
        double factorial = 1;

        for (size_t k = 1; k < d.size(); ++k) {
            factorial *= static_cast<int>(k);
            sum = sum + d[k] * (power / factorial);
            den += 2.0 * d[k].dot(normal) * (lower / factorial);

            if (k == 1)
                lower = 1.0;
            else
                lower = lower * step;

            power *= step;
        }

        if (den > 1e-12 * sum.dot(sum))
            return sum.dot(sum) / den;

        return 1e30;
    }
};

/// How far to the side the path's point stays the nearest, and the point that comes as near there.
struct Reach {
    double radius; // The distance.
    double partner; // Parameter of the other point.
};

/// One side of a polynomial path.
struct Flank {
    const Ride& ride; // The path.
    double side; // 1 to the left, -1 to the right.

    /// How far to the side a point of the path stays the nearest.
    Reach reach(double t) const {

        const int degree = ride.curve.degree();
        const std::vector<Vector> jet = ride.curve.evaluate(t, degree);
        TouchingCircle circle;
        circle.d.resize(degree + 1);

        for (int k = 1; k <= degree; ++k)
            circle.d[k] = ride.across(jet[k]);

        const P2& d1 = circle.d[1];
        circle.normal = P2{-d1.y, d1.x} * (side / d1.norm());
        const Dip dip = least(
            circle,
            ride.t0 - t,
            ride.t1 - t,
            384
        );

        return {dip.value, t + dip.where};
    }
};

/// The parameter between two at which the nearest other point jumps or comes to the point itself.
double turnover(
    const Flank& flank,
    double before,
    double t,
    const Reach& was,
    const Reach& now,
    bool jump
) {

    double a = before;
    double b = t;

    for (int it = 0; it < 60; ++it) {
        const double middle = 0.5 * (a + b);
        const Reach r = flank.reach(middle);
        bool left = (r.partner - middle > 0) == (was.partner - before > 0);

        if (jump)
            left = std::abs(r.partner - was.partner) < std::abs(r.partner - now.partner);

        if (left)
            a = middle;
        else
            b = middle;
    }

    return 0.5 * (a + b);
}

/// The parameters that part a stretch of a flank where its reach is smooth.
std::vector<double> smooth_cuts(const Flank& flank, double from, double to) {

    std::vector<double> cuts{from};
    const int samples = 400;
    double before = from + (to - from) * 0.5 / samples;
    Reach was = flank.reach(before);

    for (int i = 1; i < samples; ++i) {
        const double t = from + (to - from) * (i + 0.5) / samples;
        const Reach now = flank.reach(t);
        const bool jump = std::abs(now.partner - was.partner) > 20 * (to - from) / samples;

        if (jump || (was.partner - before > 0) != (now.partner - t > 0))
            cuts.push_back(turnover(
                flank,
                before,
                t,
                was,
                now,
                jump
            ));

        before = t;
        was = now;
    }

    cuts.push_back(to);

    return cuts;
}

/// One side of a peak that stands on a torus's arc inside a loop of the path.
struct PeakPatch : Patch {
    const Run& run; // The arc.
    const Axle& axle; // The axis.
    Flank flank; // Side of the path.
    Stretch stretch; // Stretch of the path.
    double base; // Radius at the foot.

    PeakPatch(
        const Run& run,
        const Axle& axle,
        const Flank& flank,
        const Stretch& stretch,
        double base
    )
        : run(run),
        axle(axle),
        flank(flank),
        stretch(stretch),
        base(base) {
    }

    /// Angle of the arc at a radius.
    double angle(double radius) const {

        double sign;

        if (run.v0 + run.v1 < 0)
            sign = -1.0;
        else
            sign = 1.0;

        return sign * std::acos(std::clamp((radius - run.major) / run.minor, -1.0, 1.0));
    }

    Point at(double u, double v) const override {

        const double t = stretch.from + (stretch.to - stretch.from) * u;
        const double top = std::max(base, flank.reach(t).radius);
        const double w = angle(base) + (angle(top) - angle(base)) * v;
        const double radius = run.major + run.minor * std::cos(w);

        return axle.ride.lift(
            axle.beside(t, flank.side * radius),
            run.height((w - run.v0) / (run.v1 - run.v0))
        );
    }
};

/// Sheet the sides of a peak over one of its pieces, and add the piece's parts to a loop.
void sheet_peak(
    const Run& run,
    const Axle& axle,
    const Piece& piece,
    const Stretch& radii,
    double tolerance,
    std::vector<BRep>& sheets,
    std::vector<Piece>& loop
) {

    require(
        piece.candidate >= 2,
        "A peak inside a loop of the path is swept where the path's own sides bound it"
    );
    double side;

    if (piece.candidate == 2)
        side = 1.0;
    else
        side = -1.0;

    const Flank flank{axle.ride, side};
    const std::vector<double> cuts = smooth_cuts(
        flank,
        std::min(piece.from, piece.to),
        std::max(piece.from, piece.to)
    );
    std::vector<Piece> parts;

    for (size_t k = 0; k + 1 < cuts.size(); ++k) {
        const double a = cuts[k];
        const double b = cuts[k + 1];
        require(
            flank.reach(0.5 * (a + b)).radius < radii.to - 1e-6,
            "A peak inside a loop of the path reaches the other end of the torus"
        );

        if (piece.from < piece.to)
            parts.push_back({piece.candidate, a, b});
        else
            parts.push_back({piece.candidate, b, a});

        sheets.push_back(patch_face(
            PeakPatch(
                run,
                axle,
                flank,
                {a, b},
                radii.from
            ),
            tolerance
        ));
    }

    if (piece.from > piece.to)
        std::reverse(parts.begin(), parts.end());

    loop.insert(loop.end(), parts.begin(), parts.end());
}

/// Sheet the peaks that stand at the lesser radius of a torus's arc and part their loops alike.
void sheet_peaks(
    const Run& run,
    const Axle& axle,
    bool flat,
    double tolerance,
    Levels& levels,
    std::vector<BRep>& sheets
) {

    std::vector<std::vector<Piece>>& loops = levels.loops[levels.small];

    if (loops.size() == levels.lasting)
        return;

    require(
        flat && axle.axis.norm() < 1e-12 && axle.ride.polynomial,
        "A peak inside a loop of the path is swept for a path of one polynomial span, under a flat "
            "end on the path"
    );
    double foot;

    if (levels.small)
        foot = 1.0;
    else
        foot = 0.0;

    const Stretch radii{run.radius(foot), run.radius(1.0 - foot)};

    for (size_t l = levels.lasting; l < loops.size(); ++l) {
        std::vector<Piece> split;

        for (const Piece& piece : loops[l])
            sheet_peak(
                run,
                axle,
                piece,
                radii,
                tolerance,
                sheets,
                split
            );

        loops[l] = split;
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// What a torus sweeps
// ═══════════════════════════════════════════════════════════════════════════
/// The spans that bring a lasting piece within the tolerance at every level.
int level_spans(
    const Run& run,
    const Ride& ride,
    const Levels& levels,
    size_t l,
    size_t k,
    double tolerance
) {

    int spans = 4;

    for (int j = 0; j <= arc_levels; ++j) {
        const Piece& piece = levels.loops[j][l][k];
        const Candidate& c = levels.cs[j][piece.candidate];
        const double z = run.height(double(j) / arc_levels);

        for (; spans <= 1024; spans *= 2) {
            const NurbsCurve curve = quintic_of(
                c,
                piece,
                ride,
                z,
                spans
            );

            if (strayed(
                curve,
                c,
                piece,
                ride,
                z,
                spans
            ) < 0.01 * tolerance)
                break;
        }
    }

    require(
        spans <= 1024,
        "The surface a carried solid of revolution sweeps could not be made within the tolerance"
    );

    return spans;
}

/// The curves through each control point of a piece's sections at every level.
std::vector<NurbsCurve> level_columns(
    const std::vector<NurbsCurve>& sections,
    const std::vector<double>& at
) {

    std::vector<NurbsCurve> columns;

    for (int c = 0; c < sections[0].cv_count(); ++c) {
        std::vector<Point> points;

        for (const NurbsCurve& section : sections)
            points.push_back(section.get_cv(c));

        columns.push_back(NurbsCurve::create_interpolated(points, at));
        require(
            columns.back().is_valid(),
            "The surface a carried solid of revolution sweeps could not be made"
        );
    }

    return columns;
}

/// The surface through a lasting piece at every level.
NurbsSurface level_surface(
    const Run& run,
    const Ride& ride,
    const Levels& levels,
    size_t l,
    size_t k,
    double tolerance
) {

    const int spans = level_spans(
        run,
        ride,
        levels,
        l,
        k,
        tolerance
    );
    std::vector<double> at;
    std::vector<NurbsCurve> sections;

    for (int j = 0; j <= arc_levels; ++j) {
        const Piece& piece = levels.loops[j][l][k];
        at.push_back(double(j) / arc_levels);
        sections.push_back(quintic_of(
            levels.cs[j][piece.candidate],
            piece,
            ride,
            run.height(at[j]),
            spans
        ));
    }

    const std::vector<NurbsCurve> columns = level_columns(sections, at);
    NurbsSurface surface(
        3,
        false,
        6,
        columns[0].order(),
        sections[0].cv_count(),
        columns[0].cv_count()
    );
    surface.m_nurbsknot[0] = sections[0].m_nurbsknot;
    surface.m_nurbsknot[1] = columns[0].m_nurbsknot;

    for (int c = 0; c < sections[0].cv_count(); ++c)
        for (int d = 0; d < columns[0].cv_count(); ++d)
            surface.set_cv(c, d, columns[c].get_cv(d));

    require(
        surface.is_valid(),
        "The surface a carried solid of revolution sweeps could not be made"
    );

    return surface;
}

/// Sheet a flat end of a torus's arc.
void sheet_arc_end(
    const Run& run,
    const Ride& ride,
    const Levels& levels,
    int end,
    double tolerance,
    std::vector<BRep>& sheets
) {

    const int j = end * arc_levels;
    const std::vector<std::vector<Curve>> loops = fitted_loops(
        levels.cs[j],
        levels.loops[j],
        ride,
        run.height(end),
        tolerance
    );
    sheets.push_back(planar(loops, tolerance));
}

/// Sheet the lasting pieces of a torus's arc through every level.
void sheet_levels(
    const Run& run,
    const Ride& ride,
    const Levels& levels,
    double tolerance,
    std::vector<BRep>& sheets
) {
    for (size_t l = 0; l < levels.lasting; ++l)
        for (size_t k = 0; k < levels.loops[levels.large][l].size(); ++k) {
            const NurbsSurface surface = level_surface(
                run,
                ride,
                levels,
                l,
                k,
                tolerance
            );
            sheets.push_back(brep_sew::face(surface, tolerance));
        }
}

/// Sheet what the arc of a torus sweeps, with the flat ends that stand on it.
void sheet_torus(
    const Run& run,
    const Axle& axle,
    bool below,
    bool above,
    double tolerance,
    std::vector<BRep>& sheets
) {

    const Ride& ride = axle.ride;
    Levels levels = levels_of(run, axle, tolerance);
    bool flat;

    if (levels.small == 0)
        flat = below;
    else
        flat = above;

    sheet_peaks(
        run,
        axle,
        flat,
        tolerance,
        levels,
        sheets
    );

    for (int j = 0; j <= arc_levels; ++j)
        if (j != levels.small)
            levels.loops[j].resize(levels.lasting);

    if (below)
        sheet_arc_end(
            run,
            ride,
            levels,
            0,
            tolerance,
            sheets
        );

    if (above)
        sheet_arc_end(
            run,
            ride,
            levels,
            1,
            tolerance,
            sheets
        );

    sheet_levels(
        run,
        ride,
        levels,
        tolerance,
        sheets
    );
}

/// What a solid of revolution about an upright axis sweeps: at each height a disc's region.
BRep carried_revolved(const Revolved& body, const Ride& ride, double tolerance) {

    const Axle axle{body.axis, ride};
    axle.check();
    const std::vector<Run>& runs = body.runs;
    std::vector<BRep> sheets;

    for (size_t i = 0; i < runs.size(); ++i) {
        const bool below = i > 0 && runs[i - 1].kind == Turned::Flat;
        const bool above = i + 1 < runs.size() && runs[i + 1].kind == Turned::Flat;

        if (runs[i].kind == Turned::Cylinder)
            sheets.insert(
                sheets.begin(),
                cylinder_wall(
                    runs[i],
                    axle,
                    below,
                    above,
                    tolerance
                )
            );

        if (runs[i].kind == Turned::Torus)
            sheet_torus(
                runs[i],
                axle,
                below,
                above,
                tolerance,
                sheets
            );
    }

    return brep_sew::solid(sheets, tolerance);
}

// ═══════════════════════════════════════════════════════════════════════════
// Mill
// ═══════════════════════════════════════════════════════════════════════════
/// A bull-nose mill in the frame: a cylinder whose end's corner is rounded by a quarter torus.
struct Mill {
    Vector foot; // Middle of the flat end.
    Vector a; // Axis, away from the flat end.
    Vector e1; // Direction square to the axis, toward the frame's x.
    Vector e2; // Direction square to both.
    double major = 0; // Major radius of the torus.
    double minor = 0; // Minor radius of the torus.
    double top = 0; // Height of the top above the foot.

    /// Direction from the axis at an angle about it.
    Vector spoke(double angle) const {
        return e1 * std::cos(angle) + e2 * std::sin(angle);
    }

    /// Point of the torus at an angle about the axis and one about its tube.
    Vector torus(double angle, double v) const {
        return foot + a * (minor - minor * std::sin(v)) +
            spoke(angle) * (major + minor * std::cos(v));
    }

    /// Point of the side at an angle about the axis and a height.
    Vector side(double angle, double height) const {
        return foot + a * height + spoke(angle) * (major + minor);
    }

    /// Point of the axis at a height.
    Vector core(double height) const {
        return foot + a * height;
    }
};

/// The surfaces of a solid that may be a mill.
struct MillFaces {
    const Surface* cylinder = nullptr; // The side.
    const Surface* torus = nullptr; // The rounded corner.
    std::vector<const Surface*> planes; // The ends.
};

/// Sort the surfaces of a solid's faces by kind.
MillFaces mill_faces(const BRep& solid) {

    MillFaces faces;

    for (const BRepFace& f : solid.m_faces) {
        const Surface& s = solid.m_surfaces[f.surface_index];

        if (s.kind() == Surface::Kind::Cylinder)
            faces.cylinder = &s;
        else if (s.kind() == Surface::Kind::Torus)
            faces.torus = &s;
        else if (s.kind() == Surface::Kind::Plane)
            faces.planes.push_back(&s);
    }

    return faces;
}

/// Whether the round faces of a mill share an axis square to its ends and meet smoothly.
bool coaxial(const MillFaces& faces) {

    const Surface& cylinder = *faces.cylinder;
    const Surface& torus = *faces.torus;
    const Vector z = cylinder.z();

    if (torus.z().cross(z).magnitude() > 1e-9 || faces.planes[0]->z().cross(z).magnitude() > 1e-9 ||
        faces.planes[1]->z().cross(z).magnitude() > 1e-9)
        return false;

    if ((cylinder.origin() - torus.origin()).cross(z).magnitude() > 1e-9)
        return false;

    return !(std::abs(cylinder.radius() - torus.radius() - torus.minor()) > 1e-9);
}

/// Volume of a mill.
double volume_of(const Mill& m) {

    double volume = std::numbers::pi * std::pow(m.major + m.minor, 2) * (m.top - m.minor);
    const double half = 0.5 * std::numbers::pi;

    for (int k = 0; k < 256; ++k)
        volume += torus_step(
            m.major,
            m.minor,
            half * k / 256,
            half * (k + 1) / 256
        );

    return volume;
}

/// The bull-nose mill a solid is, if it is one.
std::optional<Mill> mill(const BRep& solid, const Ride& ride) {

    const MillFaces faces = mill_faces(solid);

    if (solid.face_count() != 4 || !faces.cylinder || !faces.torus || faces.planes.size() != 2)
        return std::nullopt;

    const Surface& torus = *faces.torus;
    const Vector z = faces.cylinder->z();
    double low = (faces.planes[0]->origin() - torus.origin()).dot(z);
    double high = (faces.planes[1]->origin() - torus.origin()).dot(z);

    if (!(std::abs(std::abs(low) - torus.minor()) < 1e-9 && low * high < 0))
        std::swap(low, high);

    if (std::abs(std::abs(low) - torus.minor()) > 1e-9 || low * high >= 0 || !coaxial(faces))
        return std::nullopt;

    Mill m;
    double sign;

    if (low < 0)
        sign = 1.0;
    else
        sign = -1.0;

    m.a = ride.axes(z * sign);
    m.major = torus.radius();
    m.minor = torus.minor();
    m.top = m.minor + std::abs(high);
    m.foot = ride.axes(torus.origin() - ride.origin) - m.a * m.minor;
    const Vector x(1, 0, 0);
    const Vector across = x - m.a * x.dot(m.a);

    if (across.magnitude() < 1e-6)
        return std::nullopt;

    m.e1 = across.normalized();
    m.e2 = m.a.cross(m.e1);
    const double volume = volume_of(m);

    if (!(std::abs(volume - solid.volume_exact(1e-9)) < 1e-6 * volume))
        return std::nullopt;

    return m;
}

/// The velocity of a point of the frame where the path bends by k.
Vector flow(const Vector& q, double k) {
    return Vector(1.0 - k * q[1], k * q[0], 0.0);
}

/// Curvature of the path at a parameter.
double bend(const Ride& ride, double t) {

    const Frame a = ride.at(t);

    return a.turn / a.speed;
}

/// A mill that leans the way it goes along a path, and the patches of what it sweeps.
struct MillSweep {
    const Mill& m; // The mill.
    const Ride& ride; // The path.
    double k0; // Bend where the path starts.
    double k1; // Bend where the path ends.

    /// Parameter at a fraction of the path.
    double time(double f) const {
        return ride.t0 + (ride.t1 - ride.t0) * f;
    }

    /// Where a point of the frame stands at a parameter.
    Point world(const Vector& q, double t) const {
        return ride.lift(ride.place({q[0], q[1]}, t), q[2]);
    }

    /// How a torus's point moves into what is swept, at an angle about the axis.
    double advance(const Vector& s, double k) const {
        return m.a.dot(flow(m.core(m.minor), k)) + k * m.major * s.dot(m.a.cross(Vector(0, 0, 1)));
    }

    /// Angle where the side touches what is swept at a height: to the left (1) or the right (-1).
    double touch(double height, double k, double sign) const {

        const Vector s = m.a.cross(flow(m.core(height), k)).normalized() * sign;

        return std::atan2(s.dot(m.e2), s.dot(m.e1));
    }

    /// Angle about the tube where the torus touches what is swept.
    double dip(double angle, double k) const {

        const Vector s = m.spoke(angle);

        return std::atan2(s.dot(flow(m.core(m.minor), k)), advance(s, k));
    }

    /// What the side sweeps to the left or the right.
    Point side_wall(double u, double v, double sign) const {

        const double t = time(u);
        const double h = lerp(m.minor, m.top, v);

        return world(m.side(touch(h, bend(ride, t), sign), h), t);
    }

    /// What the side sweeps to the left.
    Point left_wall(double u, double v) const {
        return side_wall(u, v, 1.0);
    }

    /// What the side sweeps to the right.
    Point right_wall(double u, double v) const {
        return side_wall(u, v, -1.0);
    }

    /// What the torus sweeps.
    Point nose_wall(double u, double v) const {

        const double t = time(u);
        const double k = bend(ride, t);
        const double angle = lerp(touch(m.minor, k, -1), touch(m.minor, k, 1), v);

        return world(m.torus(angle, dip(angle, k)), t);
    }

    /// What the trailing arc of the top's rim sweeps.
    Point top_wall(double u, double v) const {

        const double t = time(u);
        const double k = bend(ride, t);
        const double angle = lerp(
            touch(m.top, k, 1),
            touch(m.top, k, -1) + 2 * std::numbers::pi,
            v
        );

        return world(m.side(angle, m.top), t);
    }

    /// The back of the side where the path starts.
    Point side_back(double u, double v) const {

        const double h = lerp(m.minor, m.top, v);
        const double angle = lerp(touch(h, k0, 1), touch(h, k0, -1) + 2 * std::numbers::pi, u);

        return world(m.side(angle, h), ride.t0);
    }

    /// The back of the torus where the path starts.
    Point nose_back(double u, double v) const {

        const double angle = lerp(
            touch(m.minor, k0, 1),
            touch(m.minor, k0, -1) + 2 * std::numbers::pi,
            u
        );

        return world(m.torus(angle, lerp(0, 0.5 * std::numbers::pi, v)), ride.t0);
    }

    /// The torus under the curve it touches along where the path starts.
    Point nose_under(double u, double v) const {

        const double angle = lerp(touch(m.minor, k0, -1), touch(m.minor, k0, 1), u);

        return world(m.torus(angle, lerp(dip(angle, k0), 0.5 * std::numbers::pi, v)), ride.t0);
    }

    /// The front of the side where the path ends.
    Point side_front(double u, double v) const {

        const double h = lerp(m.minor, m.top, v);

        return world(m.side(lerp(touch(h, k1, -1), touch(h, k1, 1), u), h), ride.t1);
    }

    /// The torus above the curve it touches along where the path ends.
    Point nose_front(double u, double v) const {

        const double angle = lerp(touch(m.minor, k1, -1), touch(m.minor, k1, 1), u);

        return world(m.torus(angle, lerp(0, dip(angle, k1), v)), ride.t1);
    }
};

/// One patch of what a mill sweeps.
struct MillPatch : Patch {
    const MillSweep& sweep; // The sweep.
    Point (MillSweep::*part)(double, double) const; // The patch's points.

    MillPatch(const MillSweep& sweep, Point (MillSweep::*part)(double, double) const)
        : sweep(sweep),
        part(part) {
    }

    Point at(double u, double v) const override {
        return (sweep.*part)(u, v);
    }
};

/// Require a mill to lean the way it goes and the path to bend wider than the mill reaches.
void check_mill(const MillSweep& sweep) {

    const Mill& m = sweep.m;
    const std::string_view leans = "A carried mill is swept where it leans the way it goes, its "
        "flat end trailing and its top leading";
    double reach = 0;

    for (int i = 0; i <= 64; ++i) {
        const double k = bend(sweep.ride, sweep.time(i / 64.0));

        for (int j = 0; j < 32; ++j) {
            const Vector spoke = m.spoke(2 * std::numbers::pi * j / 32);

            for (const Vector& q :
                {m.foot + spoke * m.major, m.foot + m.a * m.top + spoke * (m.major + m.minor)}) {
                require(m.a.dot(flow(q, k)) > 1e-6, leans);
                reach = std::max(reach, std::hypot(q[0], q[1]));
            }

            require(sweep.advance(spoke, k) > 1e-6, leans);
        }

        require(
            std::abs(k) * reach < 1.0,
            "A carried mill is swept where the path bends wider than the mill reaches"
        );
    }
}

/// A direction of the frame in space.
Vector turned(const Ride& ride, const Frame& a, const Vector& v) {
    return ride.ex * (a.T.x * v[0] + a.N.x * v[1]) + ride.ey * (a.T.y * v[0] + a.N.y * v[1]) +
        ride.ez * v[2];
}

/// A disc of a mill about a point of its axis, its rim parted where the mill's side touches.
BRep mill_disc(
    const MillSweep& sweep,
    const Vector& middle,
    double radius,
    const Stretch& angles,
    double t,
    double tolerance
) {

    const Ride& ride = sweep.ride;
    const Mill& m = sweep.m;
    const Frame a = ride.at(t);
    const Point c = sweep.world(middle, t);
    const Vector x = turned(ride, a, m.e1);
    const Vector y = turned(ride, a, m.e2);
    const Curve ahead = Curve::circle(
        c,
        x,
        y,
        radius,
        angles.from,
        angles.to
    );
    const Curve behind = Curve::circle(
        c,
        x,
        y,
        radius,
        angles.to,
        angles.from + 2 * std::numbers::pi
    );

    return face({ahead, behind}, {}, tolerance);
}

/// What a bull-nose mill that leans the way it goes sweeps.
BRep carried_mill(const Mill& m, const Ride& ride, double tolerance) {

    const MillSweep sweep{m, ride, bend(ride, ride.t0), bend(ride, ride.t1)};
    check_mill(sweep);
    const Stretch top{sweep.touch(m.top, sweep.k1, -1), sweep.touch(m.top, sweep.k1, 1)};
    const Stretch foot{sweep.touch(m.minor, sweep.k0, -1), sweep.touch(m.minor, sweep.k0, 1)};
    std::vector<BRep> sheets{
        mill_disc(
            sweep,
            m.core(m.top),
            m.major + m.minor,
            top,
            ride.t1,
            tolerance
        ),
        mill_disc(
            sweep,
            m.foot,
            m.major,
            foot,
            ride.t0,
            tolerance
        )
    };
    const std::vector<MillPatch> patches{
        {sweep, &MillSweep::left_wall},
        {sweep, &MillSweep::right_wall},
        {sweep, &MillSweep::nose_wall},
        {sweep, &MillSweep::top_wall},
        {sweep, &MillSweep::side_back},
        {sweep, &MillSweep::nose_back},
        {sweep, &MillSweep::nose_under},
        {sweep, &MillSweep::side_front},
        {sweep, &MillSweep::nose_front}
    };

    for (const MillPatch& patch : patches)
        sheets.push_back(patch_face(patch, tolerance));

    return brep_sew::solid(sheets, tolerance);
}

// ═══════════════════════════════════════════════════════════════════════════
// Ring
// ═══════════════════════════════════════════════════════════════════════════
/// A quarter turn.
constexpr double quarter = 0.5 * std::numbers::pi;

/// A ring standing across the path like a wheel: a torus about the frame's y at a height.
struct Ring {
    double major = 0; // Major radius.
    double minor = 0; // Minor radius.
    double height = 0; // Height of its centre.

    /// Point at an angle around the ring and one about its tube.
    Vector at(double around, double about) const {

        const double radius = major + minor * std::cos(about);

        return Vector(
            radius * std::cos(around),
            minor * std::sin(about),
            height + radius * std::sin(around)
        );
    }

    /// Negative inside the ring, zero on it.
    double depth(const Vector& q) const {
        return std::pow(std::hypot(q[0], q[2] - height) - major, 2) + q[1] * q[1] - minor * minor;
    }
};

/// The ring a solid is, standing across the path, if it is one.
std::optional<Ring> ring(const BRep& solid, const Ride& ride) {

    if (solid.face_count() != 1)
        return std::nullopt;

    const Surface& s = solid.m_surfaces[solid.m_faces[0].surface_index];

    if (s.kind() != Surface::Kind::Torus)
        return std::nullopt;

    const Vector d = s.origin() - ride.origin;
    const bool across = s.z().cross(ride.ey).magnitude() < 1e-9 &&
        std::abs(d.dot(ride.ex)) < 1e-9 && std::abs(d.dot(ride.ey)) < 1e-9;

    if (!across || !(s.radius() > s.minor()))
        return std::nullopt;

    return Ring{s.radius(), s.minor(), d.dot(ride.ez)};
}

/// A ring carried across a path.
struct RingSweep {
    const Ring& ring; // The ring.
    const Ride& ride; // The path.

    /// Where a point of the frame stands at a parameter, along the first frame's axes.
    Vector placed(const Vector& q, double t) const {

        const P2 p = ride.place({q[0], q[1]}, t);

        return Vector(p.x, p.y, q[2]);
    }

    /// A point along the first frame's axes as the frame sees it at a parameter.
    Vector seen(const Vector& w, double t) const {

        const P2 p = ride.local({w[0], w[1]}, t);

        return Vector(p.x, p.y, w[2]);
    }

    /// The point in space at coordinates along the first frame's axes.
    Point lifted(const Vector& w) const {
        return ride.lift({w[0], w[1]}, w[2]);
    }

    /// Angle about the tube where the ring touches what it sweeps, left (1) or right (-1).
    double touch(double t, double side) const {

        double opposite;

        if (side < 0)
            opposite = std::numbers::pi;
        else
            opposite = 0.0;

        return std::atan2(1.0, -bend(ride, t) * ring.major) - opposite;
    }

    /// Point of what a half of the ring sweeps to one side.
    Vector wall(double t, double around, double side) const {
        return placed(ring.at(around, touch(t, side)), t);
    }
};

/// Whether the path's bend grows (1) or lessens (-1) along it, or is even (0).
double growth_of(const RingSweep& sweep, double tolerance) {

    const Ring& ring = sweep.ring;
    const Ride& ride = sweep.ride;
    const int samples = 128;
    double grows = -1e300;
    double lessens = 1e300;

    for (int i = 0; i <= samples; ++i) {
        const double t = lerp(ride.t0, ride.t1, double(i) / samples);
        const double k = bend(ride, t);
        require(
            std::abs(k) * std::hypot(ring.major + ring.minor, ring.minor) < 1.0,
            "A carried ring is swept where the path bends wider than the ring reaches"
        );

        if (i == samples)
            break;

        const double next = lerp(ride.t0, ride.t1, double(i + 1) / samples);
        const double way = (ride.at(next).c - ride.at(t).c).norm();
        const double gap = (bend(ride, next) - k) / way * std::pow(ring.major + ring.minor, 3);
        grows = std::max(grows, gap);
        lessens = std::min(lessens, gap);
    }

    if (std::max(grows, -lessens) < 0.01 * tolerance)
        return 0.0;

    require(
        grows < 0 || lessens > 0,
        "A carried ring is swept where the path's bend only grows or only lessens along it"
    );

    if (lessens > 0)
        return 1.0;

    return -1.0;
}

/// What the ring's highest or lowest circle about the tube sweeps.
struct RingCrest : Patch {
    const RingSweep& sweep; // The sweep.
    double around; // Angle of the circle around the ring.

    RingCrest(const RingSweep& sweep, double around) : sweep(sweep), around(around) {
    }

    Point at(double u, double v) const override {

        const double t = lerp(sweep.ride.t0, sweep.ride.t1, u);
        const double about = lerp(sweep.touch(t, -1), sweep.touch(t, 1), v);

        return sweep.lifted(sweep.placed(sweep.ring.at(around, about), t));
    }
};

/// What a half of the ring sweeps to one side.
struct RingWall : Patch {
    const RingSweep& sweep; // The sweep.
    double side; // 1 to the left, -1 to the right.
    double from; // Angle around the ring the half starts at.

    RingWall(const RingSweep& sweep, double side, double from)
        : sweep(sweep),
        side(side),
        from(from) {
    }

    Point at(double u, double v) const override {

        const double t = lerp(sweep.ride.t0, sweep.ride.t1, u);

        return sweep.lifted(sweep.wall(t, lerp(from, from + std::numbers::pi, v), side));
    }
};

/// A part of the ring's skin where it stands at a parameter.
struct RingSkin : Patch {
    const RingSweep& sweep; // The sweep.
    double t; // The parameter.
    Stretch around; // Angles around the ring.
    Stretch about; // Angles about the tube.

    RingSkin(
        const RingSweep& sweep,
        double t,
        const Stretch& around,
        const Stretch& about
    )
        : sweep(sweep),
        t(t),
        around(around),
        about(about) {
    }

    Point at(double u, double v) const override {

        const Vector q = sweep.ring.at(
            lerp(around.from, around.to, v),
            lerp(about.from, about.to, u)
        );

        return sweep.lifted(sweep.placed(q, t));
    }
};

/// Where the inner wall crosses the ring's flank.
struct FlankCrossing {
    double back = 0; // How far back along the path.
    double stands = 0; // How far the wall stands off the ring before.
};

/// The ring where the path starts or ends.
struct RingEnd {
    const RingSweep& sweep; // The sweep.
    bool last; // Whether the path ends here.
    double stop; // Parameter of the end.
    double way; // Direction of the path from the end.
    double side; // Side the inner wall lies on.
    double about; // Angle about the tube where the ring touches the wall.
    double window; // How far along the path the wall is sought.

    RingEnd(const RingSweep& sweep, bool last, double growth)
        : sweep(sweep),
        last(last),
        stop(sweep.ride.t0),
        way(1.0),
        side(growth) {

        const Ride& ride = sweep.ride;

        if (last) {
            stop = ride.t1;
            way = -1.0;
            side = -growth;
        }

        about = sweep.touch(stop, side);
        window = std::min(
            ride.t1 - ride.t0,
            3.0 * (sweep.ring.major + sweep.ring.minor) / ride.at(stop).speed
        );
    }

    /// The half of the ring that bounds the solid here.
    RingSkin cap() const {

        double from;

        if (last)
            from = -quarter;
        else
            from = quarter;

        double to;

        if (last)
            to = quarter;
        else
            to = quarter + std::numbers::pi;

        return RingSkin(
            sweep,
            stop,
            {from, to},
            {sweep.touch(stop, -1), sweep.touch(stop, 1)}
        );
    }

    /// The angle around the ring of the moving half at an angle of the front half.
    double moving(double around) const {

        if (last)
            return around;

        return std::numbers::pi - around;
    }

    /// Point of the wall at a step back along the path.
    Vector wall(double step, double around, double which) const {
        return sweep.wall(stop + way * step, moving(around), which);
    }

    /// Depth in the ring of the inner wall at a step back along the path.
    double under(double step, double around) const {
        return sweep.ring.depth(sweep.seen(wall(step, around, side), stop));
    }

    /// How far ahead of the ring's centre the wall is at a step back along the path.
    double ahead(double step, double around, double which) const {
        return sweep.seen(wall(step, around, which), stop)[0];
    }

    /// How far back the moving half at a height comes beside the still half's circle.
    double beside(double around, double which) const {

        const double start = ahead(0, around, which);

        if (std::abs(start) < 1e-9 * sweep.ring.major)
            return 0.0;

        require(
            (ahead(window, around, which) + start) * start < 0,
            "A carried ring is swept along a path longer than the ring is wide"
        );
        double near = 0;
        double far = window;

        for (int it = 0; it < 50; ++it) {
            const double middle = 0.5 * (near + far);

            if ((ahead(middle, around, which) + start) * start > 0)
                near = middle;
            else
                far = middle;
        }

        return far;
    }

    /// The step back at which the inner wall stands farthest off the ring, and how far.
    Dip farthest(double around, double limit) const {

        const double golden = 0.5 * (std::sqrt(5.0) - 1.0);
        double low = 0;
        double high = limit;
        double x1 = high - golden * (high - low);
        double x2 = low + golden * (high - low);
        double f1 = under(x1, around);
        double f2 = under(x2, around);

        for (int it = 0; it < 40; ++it) {
            if (f1 > f2) {
                high = x2;
                x2 = x1;
                f2 = f1;
                x1 = high - golden * (high - low);
                f1 = under(x1, around);
            } else {
                low = x1;
                x1 = x2;
                f1 = f2;
                x2 = low + golden * (high - low);
                f2 = under(x2, around);
            }
        }

        return {std::max(0.0, std::max(f1, f2)), 0.5 * (low + high)};
    }

    /// How far back the inner wall at a height crosses the ring's flank.
    FlankCrossing crossing(double around) const {

        const double limit = beside(around, side);

        if (limit == 0)
            return {};

        require(
            under(limit, around) < 0,
            "A carried ring is swept where the path's bend only grows or only lessens along it"
        );
        const Dip top = farthest(around, limit);
        double before = top.where;
        double after = limit;

        for (int it = 0; it < 60; ++it) {
            const double middle = 0.5 * (before + after);

            if (under(middle, around) < 0)
                after = middle;
            else
                before = middle;
        }

        return {0.5 * (before + after), top.value};
    }

    /// The angle around the ring up to which the inner wall stands off it, if it does.
    std::optional<double> tip(double tolerance) const {

        const double least_stand = 0.1 * sweep.ring.minor * tolerance;

        if (crossing(0.0).stands < least_stand)
            return std::nullopt;

        double tip = 0;
        double top = quarter;

        for (int it = 0; it < 60; ++it) {
            const double middle = 0.5 * (tip + top);

            if (crossing(middle).stands < least_stand)
                top = middle;
            else
                tip = middle;
        }

        return tip;
    }
};

/// The wall of an even path from the still half's circle to the moving half's.
struct RunOn : Patch {
    const RingEnd& end; // The end of the path.
    double side; // Side of the wall.
    mutable std::map<double, double> known; // Steps back found so far.

    RunOn(const RingEnd& end, double side) : end(end), side(side) {
    }

    Point at(double u, double v) const override {

        const double around = lerp(-quarter, quarter, v);
        const std::pair<std::map<double, double>::iterator, bool> entry = known.try_emplace(v);
        double& back = entry.first->second;

        if (entry.second)
            back = end.beside(around, side);

        return end.sweep.lifted(end.wall(back * (1 - u), around, side));
    }
};

/// The inner wall under the ring, from its circle on the ring back past the crossing.
struct InnerWall : Patch {
    const RingEnd& end; // The end of the path.
    double tip; // Greatest angle around the ring.
    double span = 0; // Its reach back along the path.
    mutable std::map<double, double> known; // Crossings found so far.

    InnerWall(const RingEnd& end, double tip) : end(end), tip(tip) {
        for (int i = 0; i <= 32; ++i)
            span = std::max(span, 1.1 * back(i / 32.0));
    }

    /// How far back the wall crosses the ring's flank at a height.
    double back(double v) const {

        const std::pair<std::map<double, double>::iterator, bool> entry = known.try_emplace(v);
        double& found = entry.first->second;

        if (entry.second)
            found = end.crossing(lerp(-tip, tip, v)).back;

        return found;
    }

    /// First parameter of the crossing at a height.
    double cut(double v) const {
        return 1 - back(v) / span;
    }

    Point at(double u, double v) const override {
        return end.sweep.lifted(end.wall(span * (1 - u), lerp(-tip, tip, v), end.side));
    }
};

/// The curve along which the inner wall crosses the ring's flank.
struct CrossingCurve : SpaceCurve {
    const InnerWall& inner; // The wall.

    explicit CrossingCurve(const InnerWall& inner) : inner(inner) {
    }

    Point on(double v) const override {
        return inner.at(inner.cut(v), v);
    }
};

/// An edge of the inner wall at a height, between the ring and the crossing.
struct WallEdge : SpaceCurve {
    const InnerWall& inner; // The wall.
    double v; // The height.
    bool leaving; // Whether it runs from the ring.

    WallEdge(const InnerWall& inner, double v, bool leaving)
        : inner(inner),
        v(v),
        leaving(leaving) {
    }

    Point on(double x) const override {

        double f;

        if (leaving)
            f = x;
        else
            f = 1 - x;

        return inner.at(1 - inner.back(v) / inner.span * f, v);
    }
};

/// The part of the ring's skin its flank is cut from.
struct FlankWindow {
    const InnerWall& inner; // The inner wall.
    double middle; // Angle around the ring of the still half's middle.
    double reach; // Angle the still half runs to either side.
    Stretch around; // Angles around the ring.
    Stretch about; // Angles about the tube.

    explicit FlankWindow(const InnerWall& inner)
        : inner(inner),
        middle(0.0),
        reach(std::numbers::pi - inner.tip),
        about{inner.end.about, inner.end.about} {

        if (inner.end.last)
            middle = std::numbers::pi;

        around = {middle - reach, middle + reach};

        for (int i = 0; i <= 32; ++i) {
            const P2 at = angles(i / 32.0);
            around = {std::min(around.from, at.x), std::max(around.to, at.x)};
            about = {std::min(about.from, at.y), std::max(about.to, at.y)};
        }

        around = {around.from - 0.02, around.to + 0.02};
        about = {about.from - 0.02, about.to + 0.02};
    }

    /// Angles of the crossing at a height.
    P2 angles(double v) const {

        const RingSweep& sweep = inner.end.sweep;
        const Ring& ring = sweep.ring;
        const Vector q = sweep.seen(
            sweep.ride.axes(inner.at(inner.cut(v), v) - sweep.ride.origin),
            inner.end.stop
        );
        const double first = std::atan2(q[2] - ring.height, q[0]);
        const double second = std::atan2(q[1], std::hypot(q[0], q[2] - ring.height) - ring.major);
        const double turn = 2 * std::numbers::pi;
        const double touching = inner.end.about;

        return {
            middle + std::remainder(first - middle, turn),
            touching + std::remainder(second - touching, turn)
        };
    }

    /// Parameters of the skin at a pair of angles.
    P2 uv(const P2& at) const {
        return {
            (at.y - about.from) / (about.to - about.from),
            (at.x - around.from) / (around.to - around.from)
        };
    }

    /// Parameters of the skin on the touching circle, at an angle from the still half's middle.
    P2 circle(double angle) const {
        return uv({angle, inner.end.about});
    }
};

/// The ring's flank from the crossing round to the outer wall's circle.
BRep ring_flank(const InnerWall& inner, const NurbsCurve& crossed, double tolerance) {

    const RingEnd& end = inner.end;
    const FlankWindow window(inner);
    double out;

    if (end.last)
        out = 0.0;
    else
        out = 1.0;

    const double middle = window.middle;
    const double reach = window.reach;
    const NurbsCurve leave = threaded(WallEdge(inner, out, true), tolerance);
    const NurbsCurve arrive = threaded(WallEdge(inner, 1 - out, false), tolerance);
    const P2 p0 = window.circle(middle - reach);
    const P2 p1 = window.circle(middle - quarter);
    const P2 p2 = window.circle(middle + quarter);
    const P2 p3 = window.circle(middle + reach);
    const P2 left = window.uv(window.angles(out));
    const P2 came = window.uv(window.angles(1 - out));
    const std::vector<Side> loop{
        {p0, p1, {}},
        {p1, p2, {}},
        {p2, p3, {}},
        {p3, left, leave},
        {left, came, crossed},
        {came, p0, arrive}
    };
    const RingSkin skin(
        end.sweep,
        end.stop,
        window.around,
        window.about
    );

    return trimmed(
        lofted(skin, tolerance),
        {loop},
        tolerance,
        2.0 * tolerance
    );
}

/// The ring's half at an end, its side parted below, along and above the inner wall.
BRep ring_cap(const RingEnd& end, double tip, double tolerance) {

    const double low = (quarter - tip) / std::numbers::pi;
    const double high = (quarter + tip) / std::numbers::pi;
    std::vector<P2> corners{{0, 0}, {1, 0}, {1, 1}, {0, 1}, {0, high}, {0, low}};

    if (end.side > 0)
        corners = {{0, 0}, {1, 0}, {1, low}, {1, high}, {1, 1}, {0, 1}};

    std::vector<Side> rim;

    for (size_t k = 0; k < corners.size(); ++k)
        rim.push_back({corners[k], corners[(k + 1) % corners.size()], {}});

    return trimmed(
        lofted(end.cap(), tolerance),
        {rim},
        tolerance,
        2.0 * tolerance
    );
}

/// Sheet the ring where a path of even bend starts or ends.
void sheet_even_end(const RingEnd& end, double tolerance, std::vector<BRep>& sheets) {

    for (double side : {1.0, -1.0}) {
        const BRep sheet = patch_face(RunOn(end, side), tolerance);

        if (end.last)
            sheets.push_back(sheet);
    }

    sheets.insert(sheets.begin(), patch_face(end.cap(), tolerance));
}

/// Sheet the ring where a path starts or ends, and the inner wall that runs on under it.
void sheet_end(const RingEnd& end, double tolerance, std::vector<BRep>& sheets) {

    const std::optional<double> tip = end.tip(tolerance);

    if (!tip) {
        sheets.insert(sheets.begin(), patch_face(end.cap(), tolerance));

        return;
    }

    const InnerWall inner(end, *tip);
    const NurbsCurve crossed = threaded(CrossingCurve(inner), tolerance);
    NurbsCurve crossed_back = crossed;
    crossed_back.reverse();
    const double u0 = inner.cut(0);
    const double u1 = inner.cut(1);
    const std::vector<Side> loop{
        {{1, 0}, {1, 1}, {}},
        {{1, 1}, {u1, 1}, {}},
        {{u1, 1}, {u0, 0}, crossed_back},
        {{u0, 0}, {1, 0}, {}}
    };
    sheets.push_back(trimmed(
        lofted(inner, tolerance),
        {loop},
        tolerance,
        2.0 * tolerance
    ));

    if (end.last)
        sheets.push_back(ring_flank(inner, crossed, tolerance));
    else
        sheets.push_back(ring_flank(inner, crossed_back, tolerance));

    sheets.insert(sheets.begin(), ring_cap(end, *tip, tolerance));
}

/// Require no point of a patch to lie inside the ring at any of its places.
void check_clear(const RingSweep& sweep, const Patch& patch) {

    const Ring& ring = sweep.ring;
    const Ride& ride = sweep.ride;

    for (int i = 0; i < 5; ++i)
        for (int j = 0; j < 5; ++j) {
            const Vector here = ride.axes(patch.at((i + 0.5) / 5, (j + 0.5) / 5) - ride.origin);

            for (int k = 0; k <= 512; ++k) {
                const double depth = ring.depth(
                    sweep.seen(here, lerp(ride.t0, ride.t1, k / 512.0))
                );
                require(
                    depth > -1e-6 * ring.minor * ring.minor,
                    "A carried ring passes back over what it swept"
                );
            }
        }
}

/// What a ring standing across the path like a wheel sweeps.
BRep carried_ring(const Ring& ring, const Ride& ride, double tolerance) {

    const RingSweep sweep{ring, ride};
    const double growth = growth_of(sweep, tolerance);
    std::vector<std::unique_ptr<const Patch>> patches;

    for (double around : {-quarter, quarter})
        patches.push_back(std::make_unique<RingCrest>(sweep, around));

    for (double side : {1.0, -1.0}) {
        double from;

        if (side * growth > 0)
            from = -quarter;
        else
            from = quarter;

        patches.push_back(std::make_unique<RingWall>(sweep, side, from));
    }

    const RingEnd last(sweep, true, growth);
    const RingEnd first(sweep, false, growth);
    std::vector<BRep> sheets;

    for (const RingEnd* end : {&last, &first}) {
        if (growth == 0)
            sheet_even_end(*end, tolerance, sheets);
        else
            sheet_end(*end, tolerance, sheets);
    }

    for (const std::unique_ptr<const Patch>& patch : patches)
        check_clear(sweep, *patch);

    check_clear(sweep, last.cap());
    check_clear(sweep, first.cap());

    for (const std::unique_ptr<const Patch>& patch : patches)
        sheets.push_back(patch_face(*patch, tolerance));

    return brep_sew::solid(sheets, tolerance);
}

// ═══════════════════════════════════════════════════════════════════════════
// Polytope
// ═══════════════════════════════════════════════════════════════════════════
/// An edge of a polytope between the two faces it joins.
struct Ridge {
    std::array<int, 2> corners; // First and second corner.
    std::array<int, 2> faces; // The faces, the second -1 until found.

    /// Whether the edge runs between two corners, either way.
    bool joins(int a, int b) const {
        return (corners[0] == a && corners[1] == b) || (corners[0] == b && corners[1] == a);
    }
};

/// A convex solid with flat faces.
struct Polytope {
    std::vector<Point> corners; // Its corners.
    std::vector<std::vector<int>> faces; // Each face's corners in order round its outward normal.
    std::vector<Vector> normals; // Outward normal of each face.
    std::vector<Ridge> edges; // Its edges.

    /// Index of the edge between two corners, or -1.
    int edge(int a, int b) const {

        for (size_t e = 0; e < edges.size(); ++e)
            if (edges[e].joins(a, b))
                return static_cast<int>(e);

        return -1;
    }

    /// Corner k of a face, counted round.
    int corner(size_t face, size_t k) const {
        return faces[face][k % faces[face].size()];
    }
};

/// The corners of a flat face in order, or none where an edge is not straight.
std::vector<int> face_corners(const BRep& solid, const BRepFace& face) {

    std::vector<int> loop;

    for (const BRepRef& er : solid.m_wires[face.wires[0].index].edges) {
        const BRepEdge& e = solid.m_edges[er.index];

        if (e.degenerated || solid.m_curves_3d[e.curve_3d_index].kind() != Curve::Kind::Line)
            return {};

        if (er.orientation == BRepOrientation::Forward)
            loop.push_back(e.start_vertex);
        else
            loop.push_back(e.end_vertex);
    }

    return loop;
}

/// Add a face to a polytope; false where it is not flat or a corner lies outside it.
bool add_face(const BRep& solid, int f, Polytope& p) {

    const BRepFace& face = solid.m_faces[f];
    const Surface& s = solid.m_surfaces[face.surface_index];

    if (s.kind() != Surface::Kind::Plane || face.wires.size() != 1)
        return false;

    double sign;

    if (solid.face_orientation(f) == BRepOrientation::Forward)
        sign = 1.0;
    else
        sign = -1.0;

    const Vector n = s.z() * sign;
    std::vector<int> loop = face_corners(solid, face);

    if (loop.size() < 3)
        return false;

    const Point first = p.corners[loop[0]];
    Vector turn(0, 0, 0);

    for (size_t k = 0; k < loop.size(); ++k)
        turn += (p.corners[loop[k]] - first).cross(p.corners[loop[(k + 1) % loop.size()]] - first);

    if (turn.dot(n) < 0)
        std::reverse(loop.begin(), loop.end());

    for (const Point& c : p.corners)
        if ((c - p.corners[loop[0]]).dot(n) > 1e-9)
            return false;

    p.faces.push_back(loop);
    p.normals.push_back(n);

    return true;
}

/// The convex solid with flat faces a solid is, if it is one.
std::optional<Polytope> polytope(const BRep& solid) {

    Polytope p;

    for (const BRepVertex& v : solid.m_vertices)
        p.corners.push_back(v.point);

    for (int f = 0; f < solid.face_count(); ++f)
        if (!add_face(solid, f, p))
            return std::nullopt;

    for (size_t f = 0; f < p.faces.size(); ++f)
        for (size_t k = 0; k < p.faces[f].size(); ++k) {
            const int a = p.corner(f, k);
            const int b = p.corner(f, k + 1);
            const int e = p.edge(a, b);
            const int face = static_cast<int>(f);

            if (e < 0)
                p.edges.push_back({{a, b}, {face, -1}});
            else if (p.edges[e].faces[1] < 0)
                p.edges[e].faces[1] = face;
            else
                return std::nullopt;
        }

    for (const Ridge& e : p.edges)
        if (e.faces[1] < 0)
            return std::nullopt;

    return p;
}

// ═══════════════════════════════════════════════════════════════════════════
// Motion
// ═══════════════════════════════════════════════════════════════════════════
/// The first three rows of a transform or of its rate, column by column.
struct Mat34 {
    std::array<double, 12> m{}; // Entries.

    /// A row's product with a point's coordinates, its translation added.
    double full(int row, const Point& q) const {
        return m[row] * q[0] + m[row + 3] * q[1] + m[row + 6] * q[2] + m[row + 9];
    }

    /// A row's product with a vector.
    double part(int row, const Vector& v) const {
        return m[row] * v[0] + m[row + 3] * v[1] + m[row + 6] * v[2];
    }

    /// Image of a point.
    Point pt(const Point& q) const {
        return Point(full(0, q), full(1, q), full(2, q));
    }

    /// Rate of a point.
    Vector vel(const Point& q) const {
        return Vector(full(0, q), full(1, q), full(2, q));
    }

    /// Image of a vector.
    Vector vec(const Vector& v) const {
        return Vector(part(0, v), part(1, v), part(2, v));
    }

    /// The point a rigid motion takes to this one.
    Point inv_pt(const Point& w) const {

        const double dx = w[0] - m[9];
        const double dy = w[1] - m[10];
        const double dz = w[2] - m[11];

        return Point(
            m[0] * dx + m[1] * dy + m[2] * dz,
            m[3] * dx + m[4] * dy + m[5] * dz,
            m[6] * dx + m[7] * dy + m[8] * dz
        );
    }
};

/// A motion's transform with its first and second derivative.
struct MotionJet {
    Mat34 m0; // The transform.
    Mat34 d1; // First derivative.
    Mat34 d2; // Second derivative, where asked for.
};

/// A pose of the body with its faces' planes in the world.
struct Pose {
    double t; // Parameter of the motion.
    Point center; // Middle of the corners.
    std::vector<Vector> normals; // Outward normals.
    std::vector<double> offsets; // Offsets of the planes along them.
};

/// Number of steps between the poses kept.
constexpr int pose_steps = 256;

/// A polytope carried by a motion from one parameter to another.
struct Drive {
    const Polytope& p; // The body.
    const std::function<Xform(double)>& motion; // The motion.
    double from; // First parameter.
    double to; // Last parameter.
    double tolerance; // Modelling tolerance.
    double sewing = 0; // Tolerance of sewing.
    std::vector<double> offsets = {}; // Offset of each face's plane in the body.
    double radius = 0; // Distance of the farthest corner from the middle.
    double step = 0; // Longest way of a corner between two poses.
    std::vector<Pose> poses = {}; // Poses at even parameters.

    /// Parameter at a fraction of the motion.
    double time(double k, double n) const {
        return from + (to - from) * k / n;
    }

    /// The transform at a parameter.
    Mat34 matrix(double t) const {

        const Xform xf = motion(t);
        Mat34 r;

        for (int c = 0; c < 4; ++c)
            for (int row = 0; row < 3; ++row)
                r.m[c * 3 + row] = xf(row, c);

        return r;
    }

    /// The transform and its first derivative at a parameter.
    MotionJet jet(double t) const {

        const double h = 2e-4 * (to - from);
        const Mat34 m2 = matrix(t - 2 * h);
        const Mat34 m1 = matrix(t - h);
        const Mat34 p1 = matrix(t + h);
        const Mat34 p2 = matrix(t + 2 * h);
        MotionJet j{matrix(t), {}, {}};

        for (int k = 0; k < 12; ++k)
            j.d1.m[k] = ((m2.m[k] - p2.m[k]) + 8.0 * (p1.m[k] - m1.m[k])) / (12.0 * h);

        return j;
    }

    /// The transform and its first two derivatives at a parameter.
    MotionJet second_jet(double t) const {

        const double h = 1e-3 * (to - from);
        const Mat34 m2 = matrix(t - 2 * h);
        const Mat34 m1 = matrix(t - h);
        const Mat34 p1 = matrix(t + h);
        const Mat34 p2 = matrix(t + 2 * h);
        MotionJet j = jet(t);

        for (int k = 0; k < 12; ++k)
            j.d2.m[k] = (-30.0 * j.m0.m[k] + 16.0 * (p1.m[k] + m1.m[k]) - (p2.m[k] + m2.m[k])) /
                (12.0 * h * h);

        return j;
    }

    /// Speed of a point of a face along the face's normal.
    double lead(const MotionJet& j, int f, const Point& q) const {
        return j.m0.vec(p.normals[f]).dot(j.d1.vel(q));
    }

    /// Speed of a corner along a face's normal.
    double corner_lead(const MotionJet& j, int f, int corner) const {
        return lead(j, f, p.corners[corner]);
    }

    /// Rate at which a point of a face falls behind the face's plane.
    double fold(const MotionJet& j, int f, const Point& q) const {

        const Vector n = j.m0.vec(p.normals[f]);
        const Vector dn = j.d1.vec(p.normals[f]);

        return -2.0 * dn.dot(j.d1.vel(q)) - n.dot(j.d2.vel(q));
    }

    /// Require every face to leave its own plane somewhere on the way.
    void check_slides() const {
        for (size_t f = 0; f < p.faces.size(); ++f) {
            bool slides = true;

            for (int i = 0; i <= 32 && slides; ++i) {
                const MotionJet j = jet(from + (to - from) * (i + 0.37) / 33.0);
                double most = 0;
                double fastest = 0;

                for (int c : p.faces[f]) {
                    most = std::max(most, std::abs(corner_lead(j, static_cast<int>(f), c)));
                    fastest = std::max(fastest, j.d1.vel(p.corners[c]).magnitude());
                }

                slides = most <= 1e-9 * fastest;
            }

            require(!slides, "A face of a driven solid slides in its own plane");
        }
    }

    /// The pose at a parameter.
    Pose pose(double t, const Point& center) const {

        const Mat34 m = matrix(t);
        Pose pose{t, m.pt(center), {}, {}};

        for (size_t f = 0; f < p.faces.size(); ++f) {
            const Vector n = m.vec(p.normals[f]);
            pose.normals.push_back(n);
            pose.offsets.push_back(offsets[f] + n.dot(Vector(m.m[9], m.m[10], m.m[11])));
        }

        return pose;
    }

    /// Measure the body and pose it along the motion.
    void prepare() {

        const Point origin(0, 0, 0);
        Point center(0, 0, 0);

        for (const Point& c : p.corners)
            center = center + Vector(c[0], c[1], c[2]) * (1.0 / p.corners.size());

        for (const Point& c : p.corners)
            radius = std::max(radius, c.distance(center));

        for (size_t f = 0; f < p.faces.size(); ++f)
            offsets.push_back((p.corners[p.faces[f][0]] - origin).dot(p.normals[f]));

        double farthest = radius;

        for (int k = 0; k <= pose_steps; ++k) {
            poses.push_back(pose(time(k, pose_steps), center));
            farthest = std::max(farthest, poses[k].center.distance(origin) + radius);
        }

        for (int k = 1; k <= pose_steps; ++k) {
            const Mat34 before = matrix(poses[k - 1].t);
            const Mat34 after = matrix(poses[k].t);

            for (const Point& c : p.corners)
                step = std::max(step, after.pt(c).distance(before.pt(c)));
        }

        step = 1.5 * step + 10.0 * tolerance;
        sewing = std::max(2.0 * tolerance, 3.5e-8 * farthest);
    }

    /// Distance of a point outside the body at a parameter; negative inside.
    double depth_at(double t, const Point& w) const {

        const Point q = matrix(t).inv_pt(w);
        const Vector v(q[0], q[1], q[2]);
        double most = -1e300;

        for (size_t f = 0; f < p.faces.size(); ++f)
            most = std::max(most, v.dot(p.normals[f]) - offsets[f]);

        return most;
    }

    /// Distance of a point outside a pose, unless it is far off.
    std::optional<double> pose_depth(const Pose& pose, const Point& w) const {

        const Vector away = w - pose.center;
        const Vector v(w[0], w[1], w[2]);
        const double limit = radius + step;

        if (away.dot(away) > limit * limit)
            return std::nullopt;

        double most = -1e300;

        for (size_t f = 0; f < p.faces.size(); ++f)
            most = std::max(most, v.dot(pose.normals[f]) - pose.offsets[f]);

        return most;
    }

    /// The least depth of a point between two parameters; `inside` tells the search was left early.
    double narrowed_depth(
        const Point& w,
        double lo,
        double hi,
        bool& inside
    ) const {

        const double g = 0.5 * (std::sqrt(5.0) - 1.0);
        double x1 = hi - g * (hi - lo);
        double x2 = lo + g * (hi - lo);
        double f1 = depth_at(x1, w);
        double f2 = depth_at(x2, w);

        for (int it = 0; it < 40 && hi - lo > 1e-13 * (to - from); ++it) {
            inside = std::min(f1, f2) < -4.0 * tolerance;

            if (inside)
                break;

            if (f1 < f2) {
                hi = x2;
                x2 = x1;
                f2 = f1;
                x1 = hi - g * (hi - lo);
                f1 = depth_at(x1, w);
            } else {
                lo = x1;
                x1 = x2;
                f1 = f2;
                x2 = lo + g * (hi - lo);
                f2 = depth_at(x2, w);
            }
        }

        return std::min(f1, f2);
    }

    /// The least depth of a point over the motion, or any depth well inside the body.
    double least_depth(const Point& w) const {

        std::array<double, pose_steps + 1> depths;
        double best = 1e300;

        for (int k = 0; k <= pose_steps; ++k) {
            const std::optional<double> depth = pose_depth(poses[k], w);
            depths[k] = depth.value_or(step + 1.0);

            if (depth && *depth < -4.0 * tolerance)
                return *depth;

            if (depth)
                best = std::min(best, *depth);
        }

        for (int k = 0; k <= pose_steps; ++k) {
            const bool falls = k > 0 && depths[k - 1] < depths[k] - 1e-12;
            const bool rises = k < pose_steps && depths[k + 1] < depths[k] - 1e-12;

            if (depths[k] > step || falls || rises)
                continue;

            bool inside = false;
            const double least = narrowed_depth(
                w,
                poses[std::max(0, k - 1)].t,
                poses[std::min(pose_steps, k + 1)].t,
                inside
            );

            if (inside)
                return least;

            best = std::min(best, least);
        }

        return best;
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Sheets
// ═══════════════════════════════════════════════════════════════════════════
/// A straight line swept by the motion, at one parameter.
struct Ruling {
    Point a; // Its start.
    Vector d; // From its start to its end.
};

/// Mixed product of the way between two rulings and their directions, zero in a common plane.
double mixed(const Ruling& a, const Ruling& b) {
    return (b.a - a.a).dot(a.d.cross(b.d));
}

/// What a sheet is.
enum class SheetKind {
    Cap, // A part of a face where the motion starts or ends.
    Edge, // What an edge sweeps.
    Face, // The envelope of a face.
};

/// How a face's envelope is held where it does not fold.
enum class Clamp {
    None, // The whole line.
    Start, // From the line's start.
    End, // To the line's end.
};

/// A surface that may bound what is swept.
struct Sheet {
    const Drive* drive = nullptr; // The motion.
    SheetKind kind = SheetKind::Cap; // What it is.
    int id = -1; // Its face or edge.
    int end = -1; // 0 where the motion starts, 1 where it ends, for a cap.
    std::array<int, 2> grazed{-1, -1}; // Edges an envelope's line runs between.
    double ta = 0; // First parameter of the motion.
    double tb = 1; // Last parameter of the motion.
    Point origin; // Origin of a cap.
    Vector ex; // First axis of a cap.
    Vector ey; // Second axis of a cap.
    Vector ez; // Outward normal of a cap.
    std::vector<P2> polygon; // Outline of a cap.
    Clamp clamp = Clamp::None; // How an envelope is held.
    std::shared_ptr<const Through> limit; // Spline of an envelope's limit.
    std::vector<double> limit_cv; // Its control points.
    std::vector<Candidate> cands; // Curves that may bound its part of the solid.

    /// Parameter of the motion at a fraction of the sheet.
    double time(double u) const {
        return ta + (tb - ta) * u;
    }

    /// The whole line at a parameter of the motion.
    Ruling ruling(double t) const;

    /// The part of the line in use at a parameter of the motion.
    Stretch bounds(double t) const {

        if (clamp == Clamp::None)
            return {0.0, 1.0};

        const double alpha = limit->at(
            limit_cv.data(),
            std::clamp((t - ta) / (tb - ta), 0.0, 1.0)
        )[0];

        if (clamp == Clamp::Start)
            return {0.0, alpha};

        return {alpha, 1.0};
    }

    /// Coordinates of a point on a cap.
    P2 flat(const Point& p) const {

        const Vector d = p - origin;

        return {d.dot(ex), d.dot(ey)};
    }

    /// Point at a pair of parameters.
    Point eval(double u, double v) const {

        if (kind == SheetKind::Cap)
            return origin + ex * u + ey * v;

        const double t = time(u);
        const Ruling r = ruling(t);

        if (kind == SheetKind::Edge)
            return r.a + r.d * v;

        const Stretch b = bounds(t);

        return r.a + r.d * (b.from + (b.to - b.from) * v);
    }

    /// Point at a pair of parameters.
    Point on(const P2& q) const {
        return eval(q.x, q.y);
    }

    /// Whether the motion may leave a boundary at a pair of parameters.
    bool may_bound(const P2& q) const;
};

/// Speeds of an edge's corners along the normals of its two faces.
std::array<double, 4> edge_leads(const Drive& drive, int e, double t) {

    const MotionJet j = drive.jet(t);
    const Ridge& edge = drive.p.edges[e];
    const int a = edge.corners[0];
    const int b = edge.corners[1];
    const int f = edge.faces[0];
    const int g = edge.faces[1];

    return {
        drive.corner_lead(j, f, a),
        drive.corner_lead(j, f, b),
        drive.corner_lead(j, g, a),
        drive.corner_lead(j, g, b)
    };
}

/// The point of an edge, in the body, that moves along a face's plane.
Point graze(
    const Drive& drive,
    const MotionJet& j,
    int f,
    int edge
) {

    const std::array<int, 2>& corners = drive.p.edges[edge].corners;
    const Point a = drive.p.corners[corners[0]];
    const Point b = drive.p.corners[corners[1]];
    const double la = drive.lead(j, f, a);
    const double lb = drive.lead(j, f, b);
    double u;

    if (std::abs(la - lb) > 1e-15)
        u = la / (la - lb);
    else
        u = 0.5;

    return a + (b - a) * u;
}

Ruling Sheet::ruling(double t) const {

    if (kind == SheetKind::Edge) {
        const Mat34 m = drive->matrix(t);
        const std::array<int, 2>& corners = drive->p.edges[id].corners;
        const Point a = m.pt(drive->p.corners[corners[0]]);
        const Point b = m.pt(drive->p.corners[corners[1]]);

        return {a, b - a};
    }

    const MotionJet j = drive->jet(t);
    const Point a = j.m0.pt(graze(
        *drive,
        j,
        id,
        grazed[0]
    ));
    const Point b = j.m0.pt(graze(
        *drive,
        j,
        id,
        grazed[1]
    ));

    return {a, b - a};
}

/// Whether a point lies within a convex polygon, but for a slack times each side's length.
bool within(const std::vector<P2>& polygon, const P2& p, double slack) {

    for (size_t k = 0; k < polygon.size(); ++k) {
        const P2 side = polygon[(k + 1) % polygon.size()] - polygon[k];

        if (side.cross(p - polygon[k]) < -slack * side.norm())
            return false;
    }

    return true;
}

bool Sheet::may_bound(const P2& q) const {

    if (kind == SheetKind::Cap)
        return within(polygon, q, 2.0 * drive->tolerance);

    if (kind == SheetKind::Face)
        return q.x >= -1e-7 && q.x <= 1.0 + 1e-7 && q.y >= -1e-7 && q.y <= 1.0 + 1e-7;

    const std::array<double, 4> l = edge_leads(*drive, id, time(q.x));
    const double first = l[0] + (l[1] - l[0]) * q.y;
    const double second = l[2] + (l[3] - l[2]) * q.y;
    double scale = 1e-12;

    for (double lead : l)
        scale = std::max(scale, std::abs(lead));

    const double slack = 4.0 * drive->tolerance * scale;

    return (first >= -slack && second <= slack) || (first <= slack && second >= -slack);
}

/// Give a sheet the four sides of its parameters' square as candidates.
void add_sides(Sheet& sheet) {

    const std::array<P2, 4> corners{P2{0, 0}, P2{1, 0}, P2{1, 1}, P2{0, 1}};

    for (int k = 0; k < 4; ++k)
        sheet.cands.push_back(straight(corners[k], corners[(k + 1) % 4]));
}

// ═══════════════════════════════════════════════════════════════════════════
// Caps
// ═══════════════════════════════════════════════════════════════════════════
/// The corners of a face's part that leads at the end, or trails at the start.
std::vector<Point> cap_corners(
    const Drive& drive,
    const MotionJet& j,
    int f,
    double sign
) {

    const Polytope& p = drive.p;
    const size_t n = p.faces[f].size();
    std::vector<double> leads;
    double most = -1e300;

    for (int c : p.faces[f]) {
        leads.push_back(drive.corner_lead(j, f, c) * sign);
        most = std::max(most, leads.back());
    }

    if (most <= 1e-11)
        return {};

    std::vector<Point> raw;
    std::vector<Point> corners;

    for (size_t k = 0; k < n; ++k) {
        const double la = leads[k];
        const double lb = leads[(k + 1) % n];
        const Point a = j.m0.pt(p.corners[p.corner(f, k)]);
        const Point b = j.m0.pt(p.corners[p.corner(f, k + 1)]);

        if (la >= -1e-12)
            raw.push_back(a);

        if ((la > 1e-12 && lb < -1e-12) || (la < -1e-12 && lb > 1e-12))
            raw.push_back(a + (b - a) * (la / (la - lb)));
    }

    for (const Point& q : raw)
        if (corners.empty() || q.distance(corners.back()) > drive.tolerance)
            corners.push_back(q);

    if (corners.size() > 1 && corners.front().distance(corners.back()) <= drive.tolerance)
        corners.pop_back();

    return corners;
}

/// Area within a polygon.
double area_of(const std::vector<P2>& polygon) {

    double area = 0;

    for (size_t k = 0; k < polygon.size(); ++k)
        area += 0.5 * polygon[k].cross(polygon[(k + 1) % polygon.size()]);

    return area;
}

/// Add the parts of the faces that lead where the motion ends, or trail where it starts.
void add_caps(const Drive& drive, int end, std::vector<Sheet>& sheets) {

    double t;

    if (end)
        t = drive.to;
    else
        t = drive.from;

    double sign;

    if (end)
        sign = 1.0;
    else
        sign = -1.0;

    const MotionJet j = drive.jet(t);

    for (int f = 0; f < static_cast<int>(drive.p.faces.size()); ++f) {
        const std::vector<Point> corners = cap_corners(
            drive,
            j,
            f,
            sign
        );

        if (corners.size() < 3)
            continue;

        Sheet sheet;
        sheet.drive = &drive;
        sheet.id = f;
        sheet.end = end;
        sheet.ta = t;
        sheet.tb = t;
        sheet.origin = corners[0];
        sheet.ez = j.m0.vec(drive.p.normals[f]).normalized();
        sheet.ex = (corners[1] - corners[0]).normalized();
        sheet.ey = sheet.ez.cross(sheet.ex);

        for (const Point& q : corners)
            sheet.polygon.push_back(sheet.flat(q));

        if (area_of(sheet.polygon) <= drive.tolerance * drive.tolerance)
            continue;

        for (size_t k = 0; k < sheet.polygon.size(); ++k)
            sheet.cands.push_back(
                straight(sheet.polygon[k], sheet.polygon[(k + 1) % sheet.polygon.size()])
            );

        sheets.push_back(std::move(sheet));
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// Swept edges
// ═══════════════════════════════════════════════════════════════════════════
/// Whether both faces of an edge graze it at crossed ends.
struct EdgeTurn : Condition {
    const Drive& drive; // The motion.
    int edge; // The edge.

    EdgeTurn(const Drive& drive, int edge) : drive(drive), edge(edge) {
    }

    bool holds(double t) const override {

        const std::array<double, 4> l = edge_leads(drive, edge, t);

        return l[0] * l[3] - l[1] * l[2] > 0;
    }
};

/// The parameters that part an edge's sheet where both faces graze it at one point.
std::vector<double> edge_splits(const Drive& drive, int e) {

    const double from = drive.from;
    const double to = drive.to;
    const double least = 1e-6 * (to - from);
    const EdgeTurn turn(drive, e);
    std::vector<double> splits{from};
    const int samples = 512;
    double before = from;
    bool was = turn.holds(from);

    for (int k = 1; k <= samples; ++k) {
        const double t = drive.time(k, samples);
        const bool now = turn.holds(t);

        if (now != was) {
            const Stretch around = halved(
                turn,
                was,
                before,
                t,
                58
            );
            const double middle = 0.5 * (around.from + around.to);
            const std::array<double, 4> l = edge_leads(drive, e, middle);
            double v;

            if (std::abs(l[0] - l[1]) > 1e-13)
                v = l[0] / (l[0] - l[1]);
            else
                v = -1.0;

            if (v >= -1e-4 && v <= 1.0 + 1e-4 && middle - splits.back() > least &&
                to - middle > least)
                splits.push_back(middle);
        }

        before = t;
        was = now;
    }

    splits.push_back(to);

    return splits;
}

/// Whether one face of an edge leads and the other trails anywhere between two parameters.
bool edge_bounds(
    const Drive& drive,
    int e,
    double ta,
    double tb
) {

    for (int k = 0; k <= 32; ++k) {
        const std::array<double, 4> l = edge_leads(drive, e, ta + (tb - ta) * k / 32.0);

        for (double v : {0.0, 0.25, 0.5, 0.75, 1.0})
            if ((l[0] + (l[1] - l[0]) * v > 0) != (l[2] + (l[3] - l[2]) * v > 0))
                return true;
    }

    return false;
}

/// The curve on an edge's sheet along which one of its faces grazes.
struct EdgeGraze : Trace, Condition {
    const Drive& drive; // The motion.
    int edge; // The edge.
    int side; // Which of its faces.
    Stretch time; // Parameters of the sheet.

    EdgeGraze(
        const Drive& drive,
        int edge,
        int side,
        const Stretch& time
    )
        : drive(drive),
        edge(edge),
        side(side),
        time(time) {
    }

    /// Place along the edge, or -1 where there is none.
    double place(double u) const {

        const std::array<double, 4> l = edge_leads(
            drive,
            edge,
            time.from + (time.to - time.from) * u
        );
        const double la = l[2 * side];
        const double lb = l[2 * side + 1];

        if (std::abs(la - lb) > 1e-14)
            return la / (la - lb);

        return -1.0;
    }

    bool holds(double u) const override {

        const double v = place(u);

        return v >= 0.0 && v <= 1.0;
    }

    P2 at(double u) const override {
        return {u, place(u)};
    }
};

/// Add the ruled surfaces an edge sweeps.
void add_edge_sheets(const Drive& drive, int e, std::vector<Sheet>& sheets) {

    const std::vector<double> splits = edge_splits(drive, e);

    for (size_t s = 0; s + 1 < splits.size(); ++s) {
        const Stretch time{splits[s], splits[s + 1]};

        if (!edge_bounds(
            drive,
            e,
            time.from,
            time.to
        ))
            continue;

        Sheet sheet;
        sheet.drive = &drive;
        sheet.kind = SheetKind::Edge;
        sheet.id = e;
        sheet.ta = time.from;
        sheet.tb = time.to;
        add_sides(sheet);

        for (int side = 0; side < 2; ++side) {
            const std::shared_ptr<const EdgeGraze> graze = std::make_shared<EdgeGraze>(
                drive,
                e,
                side,
                time
            );

            for (const Stretch& on : stretches(
                *graze,
                0.0,
                1.0,
                {256, 58, 1e-8}
            ))
                sheet.cands.push_back({graze, on.from, on.to});
        }

        sheets.push_back(std::move(sheet));
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// Envelopes of faces
// ═══════════════════════════════════════════════════════════════════════════
/// The two edges a face grazes at a parameter, or -1 where they are not two.
std::array<int, 2> grazed_edges(const Drive& drive, int f, double t) {

    const MotionJet j = drive.jet(t);
    const Polytope& p = drive.p;
    std::vector<int> edges;

    for (size_t k = 0; k < p.faces[f].size(); ++k) {
        const int a = p.corner(f, k);
        const int b = p.corner(f, k + 1);

        if ((drive.corner_lead(j, f, a) > 0) != (drive.corner_lead(j, f, b) > 0))
            edges.push_back(p.edge(a, b));
    }

    if (edges.size() == 2)
        return {edges[0], edges[1]};

    return {-1, -1};
}

/// Whether a face grazes the same two edges.
struct SameEdges : Condition {
    const Drive& drive; // The motion.
    int face; // The face.
    std::array<int, 2> edges; // The edges.

    SameEdges(const Drive& drive, int face, const std::array<int, 2>& edges)
        : drive(drive),
        face(face),
        edges(edges) {
    }

    bool holds(double t) const override {
        return grazed_edges(drive, face, t) == edges;
    }
};

/// A stretch of the motion over which a face grazes the same two edges.
struct Grazing {
    Stretch time; // The stretch.
    std::array<int, 2> edges; // The edges.
};

/// Close a grazing at a parameter and keep it where it is long enough.
void close_grazing(
    const Drive& drive,
    const Stretch& time,
    const std::array<int, 2>& edges,
    std::vector<Grazing>& found
) {
    if (edges[0] >= 0 && time.to - time.from > 1e-8 * (drive.to - drive.from))
        found.push_back({time, edges});
}

/// The stretches over which a face grazes two edges.
std::vector<Grazing> grazings(const Drive& drive, int f) {

    std::vector<Grazing> found;
    const int samples = 1024;
    double begun = drive.from;
    std::array<int, 2> edges = grazed_edges(drive, f, drive.from);

    for (int k = 1; k <= samples; ++k) {
        const double t = drive.time(k, samples);
        double reached = drive.time(k - 1, samples);

        for (int guard = 0; guard < 16 && grazed_edges(drive, f, t) != edges; ++guard) {
            const Stretch around = halved(
                SameEdges(drive, f, edges),
                true,
                std::max(reached, begun),
                t,
                58
            );
            close_grazing(
                drive,
                {begun, around.from},
                edges,
                found
            );
            begun = around.to;
            reached = around.to;
            edges = grazed_edges(drive, f, around.to);
        }
    }

    close_grazing(
        drive,
        {begun, drive.to},
        edges,
        found
    );

    return found;
}

/// How far an envelope is from folding at either end of its line.
std::array<double, 2> folds(
    const Drive& drive,
    int f,
    const std::array<int, 2>& edges,
    double t
) {

    const MotionJet j = drive.second_jet(t);

    return {
        drive.fold(
            j,
            f,
            graze(
                drive,
                j,
                f,
                edges[0]
            )
        ),
        drive.fold(
            j,
            f,
            graze(
                drive,
                j,
                f,
                edges[1]
            )
        )
    };
}

/// Whether an envelope does not fold at an end of its line.
struct Unfolded : Condition {
    const Drive& drive; // The motion.
    int face; // The face.
    std::array<int, 2> edges; // Edges the line runs between.
    int which; // Which end.

    Unfolded(
        const Drive& drive,
        int face,
        const std::array<int, 2>& edges,
        int which
    )
        : drive(drive),
        face(face),
        edges(edges),
        which(which) {
    }

    bool holds(double t) const override {
        return folds(
            drive,
            face,
            edges,
            t
        )[which] > 0;
    }
};

/// The parameters that part a grazing where an end of the envelope's line starts or stops folding.
std::vector<double> fold_cuts(const Drive& drive, int f, const Grazing& grazing) {

    const double ta = grazing.time.from;
    const double tb = grazing.time.to;
    std::vector<double> cuts{ta, tb};
    const int samples = 128;
    std::array<double, 2> was = folds(
        drive,
        f,
        grazing.edges,
        ta
    );

    for (int k = 1; k <= samples; ++k) {
        const double t = ta + (tb - ta) * k / samples;
        const double before = ta + (tb - ta) * (k - 1) / samples;
        const std::array<double, 2> now = folds(
            drive,
            f,
            grazing.edges,
            t
        );

        for (int which = 0; which < 2; ++which) {
            if ((was[which] > 0) == (now[which] > 0))
                continue;

            const Stretch around = halved(
                Unfolded(
                    drive,
                    f,
                    grazing.edges,
                    which
                ),
                was[which] > 0,
                before,
                t,
                56
            );
            cuts.push_back(0.5 * (around.from + around.to));
        }

        was = now;
    }

    std::sort(cuts.begin(), cuts.end());

    return cuts;
}

/// Hold an envelope to the part of its line that does not fold.
void hold_unfolded(Sheet& sheet) {

    const std::shared_ptr<const Through> spline = std::make_shared<Through>(32, 5);
    double other;

    if (sheet.clamp == Clamp::Start)
        other = 0.0;
    else
        other = 1.0;

    sheet.limit_cv.assign(spline->size * 3, 0.0);

    for (int k = 0; k < spline->size; ++k) {
        const std::array<double, 2> j = folds(
            *sheet.drive,
            sheet.id,
            sheet.grazed,
            sheet.time(spline->sites[k])
        );
        sheet.limit_cv[k * 3] = other;

        if (std::abs(j[0] - j[1]) > 1e-15)
            sheet.limit_cv[k * 3] = std::clamp(j[0] / (j[0] - j[1]), 0.0, 1.0);
    }

    spline->solve(&sheet.limit_cv[0], 3);
    sheet.limit = spline;
}

/// Add the envelopes of a face.
void add_face_sheets(const Drive& drive, int f, std::vector<Sheet>& sheets) {
    for (const Grazing& grazing : grazings(drive, f)) {
        const std::vector<double> cuts = fold_cuts(drive, f, grazing);

        for (size_t s = 0; s + 1 < cuts.size(); ++s) {
            const double ta = cuts[s];
            const double tb = cuts[s + 1];

            if (tb - ta <= 1e-7 * (drive.to - drive.from))
                continue;

            const std::array<double, 2> j = folds(
                drive,
                f,
                grazing.edges,
                0.5 * (ta + tb)
            );

            if (std::max(j[0], j[1]) <= 0.0)
                continue;

            Sheet sheet;
            sheet.drive = &drive;
            sheet.kind = SheetKind::Face;
            sheet.id = f;
            sheet.grazed = grazing.edges;
            sheet.ta = ta;
            sheet.tb = tb;

            if (j[0] < 0.0 || j[1] < 0.0) {
                if (j[0] > 0.0)
                    sheet.clamp = Clamp::Start;
                else
                    sheet.clamp = Clamp::End;

                hold_unfolded(sheet);
            }

            add_sides(sheet);
            sheets.push_back(std::move(sheet));
        }
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// Crossings with caps
// ═══════════════════════════════════════════════════════════════════════════
/// Clip a line in a cap's plane to the cap; false where nothing worth keeping is left.
bool clip(
    const Sheet& cap,
    const Point& p,
    const Vector& d,
    double& lo,
    double& hi
) {

    const P2 start = cap.flat(p);
    const P2 way{d.dot(cap.ex), d.dot(cap.ey)};

    for (size_t k = 0; k < cap.polygon.size(); ++k) {
        const P2 a = cap.polygon[k];
        const P2 side = cap.polygon[(k + 1) % cap.polygon.size()] - a;
        const double num = side.cross(a - start);
        const double den = side.cross(way);

        if (std::abs(den) < 1e-14) {
            if (num > 1e-11)
                return false;

            continue;
        }

        if (den > 0)
            lo = std::max(lo, num / den);
        else
            hi = std::min(hi, num / den);
    }

    return hi - lo > cap.drive->tolerance;
}

/// Give two caps the line they cross along.
void cross_caps(Sheet& a, Sheet& b) {

    const Vector dir = a.ez.cross(b.ez);
    const double length = dir.magnitude();

    if (length < 1e-10)
        return;

    const Vector d = dir * (1.0 / length);
    const Vector across = d.cross(a.ez);
    const Point p = a.origin + across * ((b.origin - a.origin).dot(b.ez) / across.dot(b.ez));
    double lo = -1e30;
    double hi = 1e30;

    if (!clip(
        a,
        p,
        d,
        lo,
        hi
    ) ||
        !clip(
            b,
            p,
            d,
            lo,
            hi
        ))
        return;

    for (Sheet* sheet : {&a, &b})
        sheet->cands.push_back(straight(sheet->flat(p + d * lo), sheet->flat(p + d * hi)));
}

/// A polynomial of degree four without its constant term, over the parameter.
struct Quotient {
    std::array<double, 4> c{}; // Coefficients.

    /// Fit it to values a step and two steps to either side of zero.
    Quotient(
        double p1,
        double m1,
        double p2,
        double m2,
        double h
    ) {

        const double odd1 = 0.5 * (p1 - m1);
        const double odd2 = 0.5 * (p2 - m2);
        const double even1 = 0.5 * (p1 + m1);
        const double even2 = 0.5 * (p2 + m2);
        c = {
            (8.0 * odd1 - odd2) / (6.0 * h),
            (16.0 * even1 - even2) / (12.0 * h * h),
            (odd2 - 2.0 * odd1) / (6.0 * h * h * h),
            (even2 - 4.0 * even1) / (12.0 * h * h * h * h)
        };
    }

    Quotient() = default;

    /// Its value divided by the parameter.
    double at(double t) const {
        return c[0] + t * (c[1] + t * (c[2] + t * c[3]));
    }
};

/// Where the lines of a sheet cross a cap.
struct CapCut : Condition {
    const Sheet& cap; // The cap.
    const Sheet& ruled; // The sheet.
    double near; // Steps from the cap's end within which the quotient is taken.
    bool coplanar = false; // Whether the line lies in the cap's plane at the cap's end.
    Quotient height; // Height of the plane over the line's start.
    Quotient slope; // Rise of the line toward the plane.

    CapCut(const Sheet& cap, const Sheet& ruled)
        : cap(cap),
        ruled(ruled),
        near(1e-3 * (cap.drive->to - cap.drive->from)) {

        const Ruling r = ruled.ruling(cap.ta);
        const double slack = 1e-8 * (1.0 + r.d.magnitude());
        coplanar = std::abs((cap.origin - r.a).dot(cap.ez)) < slack &&
            std::abs(r.d.dot(cap.ez)) < slack;

        if (!coplanar)
            return;

        std::array<double, 4> heights;
        std::array<double, 4> slopes;
        const std::array<double, 4> steps{near, -near, 2.0 * near, -2.0 * near};

        for (int k = 0; k < 4; ++k) {
            const Ruling beside = ruled.ruling(cap.ta + steps[k]);
            heights[k] = (cap.origin - beside.a).dot(cap.ez);
            slopes[k] = beside.d.dot(cap.ez);
        }

        height = Quotient(
            heights[0],
            heights[1],
            heights[2],
            heights[3],
            near
        );
        slope = Quotient(
            slopes[0],
            slopes[1],
            slopes[2],
            slopes[3],
            near
        );
    }

    /// Place on the whole line where it crosses the cap's plane, if it does.
    std::optional<double> place(const Ruling& r, double t) const {

        double num = 0;
        double den = 0;
        double least = 1e-11;

        if (coplanar && std::abs(t - cap.ta) < near) {
            num = height.at(t - cap.ta);
            den = slope.at(t - cap.ta);
            least = 1e-12;
        } else {
            num = (cap.origin - r.a).dot(cap.ez);
            den = r.d.dot(cap.ez);
        }

        if (std::abs(den) <= least * std::max(1.0, r.d.magnitude()))
            return std::nullopt;

        return num / den;
    }

    bool holds(double u) const override {

        const double t = ruled.time(u);
        const Ruling r = ruled.ruling(t);
        const std::optional<double> v = place(r, t);

        if (!v)
            return false;

        const Stretch b = ruled.bounds(t);

        if (b.to - b.from <= 1e-13)
            return false;

        const double w = (*v - b.from) / (b.to - b.from);

        if (w < 0.0 || w > 1.0)
            return false;

        const P2 p = cap.flat(r.a + r.d * *v);

        for (size_t k = 0; k < cap.polygon.size(); ++k) {
            const P2 side = cap.polygon[(k + 1) % cap.polygon.size()] - cap.polygon[k];

            if (side.cross(p - cap.polygon[k]) < -1e-12)
                return false;
        }

        return true;
    }

    /// Place on the part of the line in use.
    double fraction(const Ruling& r, const Stretch& b, double t) const {

        const double v = place(r, t).value_or(0.5);

        if (b.to - b.from > 1e-13)
            return (v - b.from) / (b.to - b.from);

        return 0.5;
    }
};

/// The crossing of a cap and a sheet, in the sheet's parameters or the cap's.
struct CapTrace : Trace {
    std::shared_ptr<const CapCut> cut; // The crossing.
    bool on_cap; // Whether it is seen on the cap.

    CapTrace(const std::shared_ptr<const CapCut>& cut, bool on_cap) : cut(cut), on_cap(on_cap) {
    }

    P2 at(double u) const override {

        const double t = cut->ruled.time(u);
        const Ruling r = cut->ruled.ruling(t);
        const Stretch b = cut->ruled.bounds(t);
        const double w = cut->fraction(r, b, t);

        if (!on_cap)
            return {u, w};

        return cut->cap.flat(r.a + r.d * (b.from + (b.to - b.from) * w));
    }
};

/// Give a cap and a sheet the curves they cross along.
void cross_cap(Sheet& cap, Sheet& ruled) {

    const std::shared_ptr<const CapCut> cut = std::make_shared<CapCut>(cap, ruled);

    for (const Stretch& on : stretches(
        *cut,
        0.0,
        1.0,
        {512, 58, 1e-8}
    )) {
        ruled.cands.push_back({std::make_shared<CapTrace>(cut, false), on.from, on.to});
        cap.cands.push_back({std::make_shared<CapTrace>(cut, true), on.from, on.to});
    }
}

/// Cross every cap with the caps of the other end, then with every other sheet.
void cross_all_caps(std::vector<Sheet>& sheets) {

    const size_t n = sheets.size();

    for (size_t i = 0; i < n; ++i)
        for (size_t j = i + 1; j < n; ++j)
            if (sheets[i].kind == SheetKind::Cap && sheets[j].kind == SheetKind::Cap &&
                sheets[i].end != sheets[j].end)
                cross_caps(sheets[i], sheets[j]);

    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j)
            if (sheets[i].kind == SheetKind::Cap && sheets[j].kind != SheetKind::Cap)
                cross_cap(sheets[i], sheets[j]);
}

// ═══════════════════════════════════════════════════════════════════════════
// Boxes along sheets
// ═══════════════════════════════════════════════════════════════════════════
/// A box in space.
struct Box {
    std::array<double, 6>
        r{1e300, 1e300, 1e300, -1e300, -1e300, -1e300}; // Least, then greatest coordinates.

    /// Reach over the points within a distance of a point.
    void add(const Point& p, double pad) {
        for (int d = 0; d < 3; ++d) {
            r[d] = std::min(r[d], p[d] - pad);
            r[d + 3] = std::max(r[d + 3], p[d] + pad);
        }
    }

    /// Reach over another box.
    void add(const Box& o) {
        for (int d = 0; d < 3; ++d) {
            r[d] = std::min(r[d], o.r[d]);
            r[d + 3] = std::max(r[d + 3], o.r[d + 3]);
        }
    }

    /// Whether two boxes meet.
    bool meets(const Box& o) const {

        for (int d = 0; d < 3; ++d)
            if (!(r[d] <= o.r[d + 3] && o.r[d] <= r[d + 3]))
                return false;

        return true;
    }
};

/// Boxes round even steps of a sheet.
struct Slabs {
    std::vector<Box> slabs; // One box a step.
    Box whole; // Round the whole sheet.
};

/// The boxes round so many steps of a sheet.
Slabs slabs_of(const Sheet& sheet, int steps, double tolerance) {

    std::vector<Point> a;
    std::vector<Point> b;

    for (int k = 0; k <= steps; ++k) {
        const double t = sheet.ta + (sheet.tb - sheet.ta) * k / steps;
        const Ruling r = sheet.ruling(t);
        const Stretch bounds = sheet.bounds(t);
        a.push_back(r.a + r.d * bounds.from);
        b.push_back(r.a + r.d * bounds.to);
    }

    Slabs result;

    for (int k = 0; k < steps; ++k) {
        Box box;
        const double pad = 0.05 * (a[k].distance(a[k + 1]) + b[k].distance(b[k + 1])) +
            100.0 * tolerance;

        for (const Point& p : {a[k], b[k], a[k + 1], b[k + 1]})
            box.add(p, pad);

        result.slabs.push_back(box);
        result.whole.add(box);
    }

    return result;
}

// ═══════════════════════════════════════════════════════════════════════════
// Crossings of ruled sheets
// ═══════════════════════════════════════════════════════════════════════════
/// How often the lines of an edge's sheet and a face's envelope meet at one parameter.
int edge_face_order(const Ridge& edge, const Sheet& swept, const Sheet& envelope) {

    if (swept.id == envelope.grazed[0] || swept.id == envelope.grazed[1])
        return 2;

    if (edge.faces[0] == envelope.id || edge.faces[1] == envelope.id)
        return 1;

    return 0;
}

/// How often two sheets' lines meet at one parameter of the motion.
int order_of(const Polytope& p, const Sheet& a, const Sheet& b) {

    if (&a == &b)
        return 2;

    if (a.kind == SheetKind::Edge && b.kind == SheetKind::Face)
        return edge_face_order(p.edges[a.id], a, b);

    if (a.kind == SheetKind::Face && b.kind == SheetKind::Edge)
        return edge_face_order(p.edges[b.id], b, a);

    if (a.kind == SheetKind::Face) {
        if (a.id == b.id)
            return 1;

        return 0;
    }

    if (a.id == b.id)
        return 2;

    const std::array<int, 2>& first = p.edges[a.id].corners;
    const std::array<int, 2>& other = p.edges[b.id].corners;

    if (first[0] == other[0] || first[0] == other[1] || first[1] == other[0] ||
        first[1] == other[1])
        return 1;

    return 0;
}

/// Where two lines come nearest.
struct Meet {
    double w1; // Place on the first line's part in use.
    double w2; // Place on the second line's part in use.
    Point p; // The first line's point.
};

/// The lines through a pair of parameters.
struct LinePair {
    Ruling r1; // The first sheet's line.
    Ruling r2; // The second sheet's line.
    Stretch b1; // The first line's part in use.
    Stretch b2; // The second line's part in use.
};

/// Steps a coarse contour is sought in.
constexpr int coarse_steps = 80;

/// Steps a fine contour is sought in.
constexpr int fine_steps = 160;

/// Farthest a point moves onto a contour.
constexpr double contour_reach = 0.35 / coarse_steps;

/// Two ruled sheets whose lines cross where a function of both parameters is zero.
struct Crossing {
    const Sheet& s1; // First sheet.
    const Sheet& s2; // Second sheet.
    double tolerance; // Modelling tolerance.
    double span; // Width of the motion's parameter.
    int order; // How often the lines meet at one parameter of the motion.
    bool self; // Whether the sheets are one.
    bool same_edge; // Whether one edge sweeps both.

    Crossing(const Sheet& s1, const Sheet& s2)
        : s1(s1),
        s2(s2),
        tolerance(s1.drive->tolerance),
        span(s1.drive->to - s1.drive->from),
        order(order_of(s1.drive->p, s1, s2)),
        self(&s1 == &s2) {
        same_edge = s1.kind == SheetKind::Edge && s2.kind == SheetKind::Edge && s1.id == s2.id;
    }

    /// The lines through a pair of parameters.
    LinePair lines(const P2& u) const {

        const double t1 = s1.time(u.x);
        const double t2 = s2.time(u.y);

        return {s1.ruling(t1), s2.ruling(t2), s1.bounds(t1), s2.bounds(t2)};
    }

    /// Way between the two parameters of the motion.
    double apart(const P2& u) const {
        return s2.time(u.y) - s1.time(u.x);
    }

    /// Zero where the lines lie in a plane, but for the pairs at one parameter that always do.
    double psi(const P2& u) const {

        const double t1 = s1.time(u.x);
        const double t2 = s2.time(u.y);
        const double dt = t2 - t1;
        const double step = 1e-5 * span;

        if (order == 0 || std::abs(dt) >= 2.0 * step) {
            const double value = mixed(s1.ruling(t1), s2.ruling(t2));

            if (order == 0)
                return value;

            if (order == 1)
                return value / dt;

            return value / (dt * dt);
        }

        const double middle = 0.5 * (t1 + t2);
        const double after = mixed(s1.ruling(middle - step), s2.ruling(middle + step));
        const double before = mixed(s1.ruling(middle + step), s2.ruling(middle - step));

        if (order == 2)
            return (after + before) / (8.0 * step * step);

        return (after - before) / (4.0 * step);
    }

    /// Where an edge's line meets itself a moment later.
    std::optional<Meet> meet_self(const P2& u) const {

        const double middle = 0.5 * (s1.time(u.x) + s2.time(u.y));
        const double step = 1e-5 * span;
        const Ruling r1 = s1.ruling(middle - step);
        const Ruling r2 = s2.ruling(middle + step);
        const Vector c = r1.d.cross(r2.d);
        const Vector delta = r2.a - r1.a;
        const double c2 = c.dot(c);

        if (c2 < 1e-24)
            return std::nullopt;

        const double w = 0.5 * (delta.cross(r2.d).dot(c) + delta.cross(r1.d).dot(c)) / c2;
        const Ruling r = s1.ruling(middle);

        return Meet{w, w, r.a + r.d * w};
    }

    /// Whether one edge sweeps both lines at nearly one parameter.
    bool nearly_self(const P2& u) const {
        return same_edge && std::abs(apart(u)) < 1e-5 * span;
    }

    /// Where the lines through two parameters come nearest, unless they are short or parallel.
    std::optional<Meet> meet(const P2& u) const {

        if (nearly_self(u))
            return meet_self(u);

        const LinePair l = lines(u);
        const double l1 = l.b1.to - l.b1.from;
        const double l2 = l.b2.to - l.b2.from;
        const double d1 = l.r1.d.dot(l.r1.d);
        const double d2 = l.r2.d.dot(l.r2.d);
        const double least = 4.0 * tolerance * tolerance;

        if (l1 * l1 * d1 <= least || l2 * l2 * d2 <= least)
            return std::nullopt;

        const Vector c = l.r1.d.cross(l.r2.d);
        const Vector delta = l.r2.a - l.r1.a;
        const double c2 = c.dot(c);

        if (c2 < 1e-16 * d1 * d2)
            return std::nullopt;

        const double v1 = delta.cross(l.r2.d).dot(c) / c2;
        const double v2 = delta.cross(l.r1.d).dot(c) / c2;

        return Meet{(v1 - l.b1.from) / l1, (v2 - l.b2.from) / l2, l.r1.a + l.r1.d * v1};
    }

    /// The same at the nearest parameters within the sheets.
    std::optional<Meet> meet_held(const P2& u) const {
        return meet({std::clamp(u.x, 0.0, 1.0), std::clamp(u.y, 0.0, 1.0)});
    }

    /// Move a pair of parameters onto the contour, no farther than a limit.
    P2 settled(P2 u, double reach) const {

        const P2 start = u;
        const double eps = 1e-7;

        for (int it = 0; it < 16; ++it) {
            const double f = psi(u);

            if (std::abs(f) < 1e-14)
                break;

            const double gx = (psi({u.x + eps, u.y}) - psi({u.x - eps, u.y})) / (2.0 * eps);
            const double gy = (psi({u.x, u.y + eps}) - psi({u.x, u.y - eps})) / (2.0 * eps);
            const double g2 = gx * gx + gy * gy;

            if (g2 < 1e-22)
                break;

            P2 step{f * gx / g2, f * gy / g2};
            const double length = step.norm();

            if (length > 0.5 * reach)
                step = step * (0.5 * reach / length);

            const P2 next = u - step;

            if ((next - start).norm() > reach || std::abs(psi(next)) >= std::abs(f))
                break;

            u = next;
        }

        return u;
    }

    /// Move a pair of parameters onto the contour along one of them.
    P2 slid(P2 u, const P2& way) const {

        const P2 start = u;
        const double eps = 1e-7;

        for (int it = 0; it < 12; ++it) {
            const double f = psi(u);
            const double g = (psi(u + way * eps) - psi(u - way * eps)) / (2.0 * eps);

            if (std::abs(f) < 1e-14 || std::abs(g) < 1e-12)
                break;

            const P2 next = u - way * std::clamp(f / g, -0.5 * contour_reach, 0.5 * contour_reach);

            if ((next - start).norm() > contour_reach || std::abs(psi(next)) >= std::abs(f))
                break;

            u = next;
        }

        return u;
    }

    /// Move a pair of parameters onto the contour, along a side of the square where it lies on one.
    P2 settled_within(P2 u) const {

        if (u.x <= 0.0 || u.x >= 1.0) {
            u.x = std::clamp(u.x, 0.0, 1.0);

            return slid(u, {0, 1});
        }

        if (u.y <= 0.0 || u.y >= 1.0) {
            u.y = std::clamp(u.y, 0.0, 1.0);

            return slid(u, {1, 0});
        }

        return settled(u, contour_reach);
    }

    /// Whether the lines' parts in use cross at a pair of parameters.
    bool valid(const P2& u) const {

        if (u.x < -1e-9 || u.x > 1.0 + 1e-9 || u.y < -1e-9 || u.y > 1.0 + 1e-9)
            return false;

        if (self && u.y - u.x < 1e-4)
            return false;

        const std::optional<Meet> m = meet_held(u);

        if (!m)
            return false;

        if (!self && !same_edge && std::abs(apart(u)) < 1e-6 * span) {
            const LinePair l = lines(u);
            const Point p1 = l.r1.a +
                l.r1.d * (l.b1.from + (l.b1.to - l.b1.from) * std::clamp(m->w1, 0.0, 1.0));
            const Point p2 = l.r2.a +
                l.r2.d * (l.b2.from + (l.b2.to - l.b2.from) * std::clamp(m->w2, 0.0, 1.0));

            if (p1.distance(p2) > 10.0 * tolerance)
                return false;
        }

        return m->w1 >= -1e-9 && m->w1 <= 1.0 + 1e-9 && m->w2 >= -1e-9 && m->w2 <= 1.0 + 1e-9;
    }

    /// The last valid point between an invalid and a valid one.
    P2 last_valid(P2 out, P2 in) const {

        for (int it = 0; it < 50; ++it) {
            const P2 middle = settled((out + in) * 0.5, 0.25 * (in - out).norm());

            if (valid(middle))
                in = middle;
            else
                out = middle;
        }

        return in;
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Contours
// ═══════════════════════════════════════════════════════════════════════════
/// The contour of a crossing on a grid of triangles.
struct Contour {
    const Crossing& crossing; // The crossing.
    int n; // Steps of the grid.
    std::vector<std::optional<double>> values; // Values at the grid's points, found as needed.
    std::map<std::pair<int, int>, P2> roots; // Point of the contour on each grid edge it crosses.
    std::map<std::pair<int, int>, std::vector<std::pair<int, int>>>
        links; // Edges next to each along the contour.

    Contour(const Crossing& crossing, int n) : crossing(crossing), n(n), values((n + 1) * (n + 1)) {
    }

    /// Parameters of a grid point.
    P2 place(int point) const {
        return {double(point / (n + 1)) / n, double(point % (n + 1)) / n};
    }

    /// Value at a grid point.
    double value(int point) {

        std::optional<double>& known = values[point];

        if (!known)
            known = crossing.psi(place(point));

        return *known;
    }

    /// Whether the contour crosses the grid edge between two points.
    bool crosses(int first, int last) {

        const std::pair<int, int> key = std::minmax({first, last});

        if (roots.count(key))
            return true;

        const bool above = value(first) > 0;

        if (above == (value(last) > 0))
            return false;

        const P2 a = place(first);
        const P2 way = place(last) - a;
        double lo = 0.0;
        double hi = 1.0;

        for (int it = 0; it < 36; ++it) {
            const double middle = 0.5 * (lo + hi);

            if ((crossing.psi(a + way * middle) > 0) == above)
                lo = middle;
            else
                hi = middle;
        }

        roots[key] = a + way * (0.5 * (lo + hi));

        return true;
    }

    /// Link the two edges of a triangle the contour crosses.
    void link(const std::array<int, 3>& corners) {

        std::vector<std::pair<int, int>> hits;

        for (int k = 0; k < 3; ++k) {
            const int a = corners[k];
            const int b = corners[(k + 1) % 3];

            if (crosses(a, b))
                hits.push_back(std::minmax({a, b}));
        }

        if (hits.size() != 2 || hits[0] == hits[1])
            return;

        links[hits[0]].push_back(hits[1]);
        links[hits[1]].push_back(hits[0]);
    }

    /// Link the contour over the cells where the sheets' boxes meet.
    void trace(const Slabs& first, const Slabs& second) {
        for (int a = 0; a < n; ++a) {
            int start;

            if (crossing.self)
                start = a;
            else
                start = 0;

            for (int b = start; b < n; ++b) {
                if (!first.slabs[a].meets(second.slabs[b]))
                    continue;

                const int p = a * (n + 1) + b;
                const int q = p + n + 1;

                if (!crossing.self || a != b)
                    link({p, q, q + 1});

                link({p, q + 1, p + 1});
            }
        }
    }

    /// The contour's chains of grid edges, those begun at its ends first.
    std::vector<std::vector<std::pair<int, int>>> chains() const;
};

/// A grid edge with the number of its neighbours along a contour.
struct Linked {
    size_t count; // Number of neighbours.
    std::pair<int, int> key; // The edge.
};

/// Whether one grid edge has fewer neighbours than another.
bool fewer(const Linked& a, const Linked& b) {
    return a.count < b.count;
}

std::vector<std::vector<std::pair<int, int>>> Contour::chains() const {

    std::vector<Linked> keys;

    for (const std::pair<const std::pair<int, int>, std::vector<std::pair<int, int>>>& entry :
        links)
        keys.push_back({entry.second.size(), entry.first});

    std::sort(keys.begin(), keys.end(), fewer);
    std::set<std::pair<std::pair<int, int>, std::pair<int, int>>> used;
    std::vector<std::vector<std::pair<int, int>>> found;

    for (const Linked& start : keys)
        for (const std::pair<int, int>& second : links.at(start.key)) {
            if (!used.insert(std::minmax({start.key, second})).second)
                continue;

            std::vector<std::pair<int, int>> chain{start.key, second};

            while (links.at(chain.back()).size() == 2) {
                const std::vector<std::pair<int, int>>& beside = links.at(chain.back());
                std::pair<int, int> next;

                if (beside[0] == chain[chain.size() - 2])
                    next = beside[1];
                else
                    next = beside[0];

                if (!used.insert(std::minmax({chain.back(), next})).second)
                    break;

                chain.push_back(next);
            }

            found.push_back(chain);
        }

    return found;
}

/// Whether a contour between two points comes near both lines' parts in use.
bool needs_steps(const Crossing& crossing, const P2& a, const P2& b) {

    const std::optional<Meet> ma = crossing.meet_held(a);
    const std::optional<Meet> mb = crossing.meet_held(b);

    if (!ma || !mb)
        return ma || mb;

    if (std::max(ma->w1, mb->w1) < -0.3 || std::min(ma->w1, mb->w1) > 1.3 ||
        std::max(ma->w2, mb->w2) < -0.3 || std::min(ma->w2, mb->w2) > 1.3)
        return false;

    return std::abs(mb->w1 - ma->w1) + std::abs(mb->w2 - ma->w2) > 0.12;
}

/// Points along a chain of a contour.
std::vector<P2> chain_points(
    const Contour& contour,
    const std::vector<std::pair<int, int>>& chain
) {

    const Crossing& crossing = contour.crossing;
    std::vector<P2> coarse{crossing.settled_within(contour.roots.at(chain[0]))};

    for (size_t k = 0; k + 1 < chain.size(); ++k) {
        const P2 a = contour.roots.at(chain[k]);
        const P2 b = contour.roots.at(chain[k + 1]);
        coarse.push_back(crossing.settled((a + b) * 0.5, contour_reach));
        coarse.push_back(crossing.settled_within(b));
    }

    std::vector<P2> dense{coarse[0]};

    for (size_t k = 0; k + 1 < coarse.size(); ++k) {
        const P2 a = coarse[k];
        const P2 way = coarse[k + 1] - a;

        if (needs_steps(crossing, a, coarse[k + 1]))
            for (int s = 1; s < 16; ++s)
                dense.push_back(crossing.settled(a + way * (s / 16.0), 0.35 * way.norm()));

        dense.push_back(coarse[k + 1]);
    }

    return dense;
}

/// The runs of points along which both lines' parts in use cross, each brought to its ends.
std::vector<std::vector<P2>> valid_runs(const Crossing& crossing, const std::vector<P2>& points) {

    std::vector<bool> valid;

    for (const P2& u : points)
        valid.push_back(crossing.valid(u));

    std::vector<std::vector<P2>> runs;

    for (size_t first = 0; first < points.size(); ++first) {
        if (!valid[first])
            continue;

        size_t last = first;

        while (last + 1 < points.size() && valid[last + 1])
            ++last;

        std::vector<P2> run(points.begin() + first, points.begin() + last + 1);

        if (first > 0)
            run.insert(run.begin(), crossing.last_valid(points[first - 1], points[first]));

        if (last + 1 < points.size())
            run.push_back(crossing.last_valid(points[last + 1], points[last]));

        runs.push_back(run);
        first = last;
    }

    return runs;
}

// ═══════════════════════════════════════════════════════════════════════════
// Splines along contours
// ═══════════════════════════════════════════════════════════════════════════
/// Where two sheets' lines cross, with the lengths of the lines' parts in use.
struct Approach {
    bool found = false; // Whether the lines cross.
    double w1 = 0.5; // Place on the first line's part in use.
    double w2 = 0.5; // Place on the second line's part in use.
    double l1 = 0; // Length of the first line's part in use.
    double l2 = 0; // Length of the second line's part in use.
    Point p; // The first line's point.
};

/// Where the lines through a pair of parameters cross, however short their parts in use.
Approach approach(const Crossing& crossing, const P2& u) {

    const LinePair l = crossing.lines(u);
    const double s1 = l.b1.to - l.b1.from;
    const double s2 = l.b2.to - l.b2.from;
    Approach a;
    a.l1 = std::abs(s1) * l.r1.d.magnitude();
    a.l2 = std::abs(s2) * l.r2.d.magnitude();

    if (crossing.nearly_self(u)) {
        const std::optional<Meet> m = crossing.meet(u);

        if (m)
            a = {true, m->w1, m->w2, a.l1, a.l2, m->p};

        return a;
    }

    const Vector c = l.r1.d.cross(l.r2.d);
    const Vector delta = l.r2.a - l.r1.a;
    const double c2 = c.dot(c);

    if (c2 < 1e-20 * l.r1.d.dot(l.r1.d) * l.r2.d.dot(l.r2.d))
        return a;

    const double v1 = delta.cross(l.r2.d).dot(c) / c2;
    const double v2 = delta.cross(l.r1.d).dot(c) / c2;
    a.found = true;

    if (std::abs(s1) > 1e-14)
        a.w1 = (v1 - l.b1.from) / s1;

    if (std::abs(s2) > 1e-14)
        a.w2 = (v2 - l.b2.from) / s2;

    a.p = l.r1.a + l.r1.d * v1;

    return a;
}

/// A point of a crossing.
struct CrossingPoint {
    P2 q1; // Its parameters on the first sheet.
    P2 q2; // Its parameters on the second sheet.
    Point p; // The point.
};

/// A run of a contour by its fraction.
struct RunCurve {
    const Crossing& crossing; // The crossing.
    const std::vector<P2>& points; // Points of the run.
    std::vector<double> at; // Fraction of each.

    /// Parameters at a fraction.
    P2 parameters(double s) const {

        const auto it = std::lower_bound(at.begin(), at.end(), s);
        size_t k = 0;

        if (it != at.begin())
            k = std::min(points.size() - 2, static_cast<size_t>(it - at.begin() - 1));

        double f;

        if (at[k + 1] > at[k])
            f = (s - at[k]) / (at[k + 1] - at[k]);
        else
            f = 0.0;

        P2 u = points[k] + (points[k + 1] - points[k]) * f;

        if (s <= 0.0 || s >= 1.0)
            u = crossing.settled_within(u);
        else
            u = crossing.settled(u, contour_reach);

        if (u.x < 0.0 || u.x > 1.0 || u.y < 0.0 || u.y > 1.0)
            u = crossing.settled_within(u);

        return {std::clamp(u.x, 0.0, 1.0), std::clamp(u.y, 0.0, 1.0)};
    }

    /// Carry a crossing on to a fraction near an end, where a line's used part shrinks away.
    void carry_on(double s, Approach& a) const {

        const double ds = 0.01;
        double sa = std::max(0.6, s - 2 * ds);
        double sb = std::max(0.5, s - ds);

        if (s < 0.5) {
            sa = std::min(0.4, s + ds);
            sb = std::min(0.5, s + 2 * ds);
        }

        if (!(sb > sa + 1e-6))
            return;

        const Approach first = approach(crossing, parameters(sa));

        if (!first.found)
            return;

        const Approach second = approach(crossing, parameters(sb));

        if (!second.found)
            return;

        const double f = (s - sa) / (sb - sa);

        if (!a.found || a.l1 < 1e-4)
            a.w1 = first.w1 + (second.w1 - first.w1) * f;

        if (!a.found || a.l2 < 1e-4)
            a.w2 = first.w2 + (second.w2 - first.w2) * f;
    }

    /// Point at a fraction.
    CrossingPoint on(double s) const {

        const P2 u = parameters(s);
        Approach a = approach(crossing, u);
        const bool shrunk = !a.found || a.l1 < 1e-4 || a.l2 < 1e-4;

        if (shrunk)
            carry_on(s, a);

        const double w1 = std::clamp(a.w1, 0.0, 1.0);
        const double w2 = std::clamp(a.w2, 0.0, 1.0);

        if (shrunk)
            a.p = crossing.s1.eval(u.x, w1);

        return {{u.x, w1}, {u.y, w2}, a.p};
    }
};

/// A spline in a plane.
struct SplineTrace : Trace {
    std::shared_ptr<const Through> spline; // The spline.
    std::vector<double> cv; // Its control points.

    explicit SplineTrace(const std::shared_ptr<const Through>& spline)
        : spline(spline),
        cv(spline->size * 3, 0.0) {
    }

    /// Set the point at a site.
    void set(int site, const P2& q) {

        cv[site * 3] = q.x;
        cv[site * 3 + 1] = q.y;
    }

    /// Turn the points at the sites into control points.
    void solve() {
        for (int d = 0; d < 2; ++d)
            spline->solve(&cv[d], 3);
    }

    P2 at(double s) const override {

        const Point p = spline->at(cv.data(), std::clamp(s, 0.0, 1.0));

        return {p[0], p[1]};
    }
};

/// A run's splines on either sheet.
struct RunSplines {
    std::shared_ptr<SplineTrace> first; // On the first sheet.
    std::shared_ptr<SplineTrace> second; // On the second sheet.

    /// How far they lie from the run midway between the sites.
    double missed(const RunCurve& run) const {

        const Through& spline = *first->spline;
        const Crossing& crossing = run.crossing;
        double worst = 0.0;

        for (int k = 0; k + 1 < spline.size; ++k) {
            const double x = 0.5 * (spline.sites[k] + spline.sites[k + 1]);
            const Point p = run.on(x).p;
            const Point p1 = crossing.s1.on(first->at(x));
            const Point p2 = crossing.s2.on(second->at(x));
            worst = std::max({worst, p1.distance(p), p2.distance(p)});
        }

        return worst;
    }
};

/// The splines through a run, as fine as the tolerance asks.
RunSplines fitted_run(const RunCurve& run) {

    int spans = std::clamp(static_cast<int>(run.points.size()), 8, 256);
    RunSplines splines;

    for (int pass = 0; pass < 7; ++pass) {
        const std::shared_ptr<const Through> spline = std::make_shared<Through>(spans, 5);
        splines = {std::make_shared<SplineTrace>(spline), std::make_shared<SplineTrace>(spline)};

        for (int k = 0; k < spline->size; ++k) {
            const CrossingPoint p = run.on(spline->sites[k]);
            splines.first->set(k, p.q1);
            splines.second->set(k, p.q2);
        }

        splines.first->solve();
        splines.second->solve();

        if (splines.missed(run) <= 0.04 * run.crossing.tolerance || spans >= 256)
            break;

        spans = std::min(256, spans * 2);
    }

    return splines;
}

/// Fraction of the way along a run at each of its points, or none for a run of no length.
std::vector<double> fractions(const std::vector<P2>& points) {

    std::vector<double> at{0.0};

    for (size_t k = 0; k + 1 < points.size(); ++k)
        at.push_back(at.back() + (points[k + 1] - points[k]).norm());

    if (at.back() < 1e-7)
        return {};

    const double length = at.back();

    for (double& s : at)
        s /= length;

    return at;
}

/// Whether a run is longer than the tolerance and comes near the edge of what is swept.
bool matters(const Crossing& crossing, const std::vector<P2>& points) {

    const std::optional<Meet> a = crossing.meet(points.front());
    const std::optional<Meet> b = crossing.meet(points.back());
    const std::optional<Meet> m = crossing.meet(points[points.size() / 2]);

    if (!a || !b || !m)
        return false;

    if (a->p.distance(b->p) + a->p.distance(m->p) <= 4.0 * crossing.tolerance)
        return false;

    for (const P2& u : points) {
        const std::optional<Meet> k = crossing.meet(u);

        if (k && crossing.s1.drive->least_depth(k->p) > -200.0 * crossing.tolerance)
            return true;
    }

    return false;
}

/// Whether an envelope is held to a part of its line halfway along.
bool held(const Sheet& sheet) {

    const Stretch b = sheet.bounds(0.5 * (sheet.ta + sheet.tb));

    return sheet.kind == SheetKind::Face && (b.from > 1e-9 || b.to < 1.0 - 1e-9);
}

/// The boxes of a sheet at either fineness.
struct SheetSlabs {
    Slabs coarse; // At the coarse steps.
    Slabs fine; // At the fine steps.
};

/// Give two ruled sheets the curves they cross along.
void cross_ruled(
    Sheet& a,
    Sheet& b,
    const SheetSlabs& sa,
    const SheetSlabs& sb
) {

    const Crossing crossing(a, b);
    const bool envelope = a.kind == SheetKind::Face || b.kind == SheetKind::Face;
    const bool fine = !crossing.self && envelope && (crossing.order == 1 || held(a) || held(b));
    int steps;

    if (fine)
        steps = fine_steps;
    else
        steps = coarse_steps;

    Contour contour(crossing, steps);

    if (fine)
        contour.trace(sa.fine, sb.fine);
    else
        contour.trace(sa.coarse, sb.coarse);

    for (const std::vector<std::pair<int, int>>& chain : contour.chains())
        for (const std::vector<P2>& run : valid_runs(crossing, chain_points(contour, chain))) {
            if (run.size() < 2)
                continue;

            const std::vector<double> at = fractions(run);

            if (at.empty() || !matters(crossing, run))
                continue;

            const RunSplines splines = fitted_run({crossing, run, at});
            a.cands.push_back({splines.first, 0.0, 1.0});
            b.cands.push_back({splines.second, 0.0, 1.0});
        }
}

/// Cross every ruled sheet with itself and those after it.
void cross_all_ruled(std::vector<Sheet>& sheets, double tolerance) {

    std::vector<Sheet*> ruled;
    std::vector<SheetSlabs> slabs;

    for (Sheet& sheet : sheets)
        if (sheet.kind != SheetKind::Cap) {
            ruled.push_back(&sheet);
            SheetSlabs parted;
            parted.coarse = slabs_of(sheet, coarse_steps, tolerance);
            parted.fine = slabs_of(sheet, fine_steps, tolerance);
            slabs.push_back(parted);
        }

    for (size_t i = 0; i < ruled.size(); ++i)
        for (size_t j = i; j < ruled.size(); ++j)
            if (slabs[i].coarse.whole.meets(slabs[j].coarse.whole))
                cross_ruled(
                    *ruled[i],
                    *ruled[j],
                    slabs[i],
                    slabs[j]
                );
}

// ═══════════════════════════════════════════════════════════════════════════
// Cells of a sheet
// ═══════════════════════════════════════════════════════════════════════════
/// The most by which two points of a sheet's parameters count as one.
double joint_reach(const Sheet& sheet) {

    if (sheet.kind == SheetKind::Cap)
        return 4.0 * sheet.drive->tolerance;

    return 5e-7;
}

/// The extent of a curve or a segment in a plane.
struct Rect {
    double x0 = 1e300; // Least first coordinate.
    double y0 = 1e300; // Least second coordinate.
    double x1 = -1e300; // Greatest first coordinate.
    double y1 = -1e300; // Greatest second coordinate.

    /// Reach over the points within a distance of a point.
    void add(const P2& p, double pad) {

        x0 = std::min(x0, p.x - pad);
        y0 = std::min(y0, p.y - pad);
        x1 = std::max(x1, p.x + pad);
        y1 = std::max(y1, p.y + pad);
    }

    /// Whether two extents meet.
    bool meets(const Rect& o) const {
        return !(x0 > o.x1 || o.x0 > x1 || y0 > o.y1 || o.y0 > y1);
    }
};

/// The extent of a segment.
Rect segment_extent(const P2& a, const P2& b, double pad) {

    Rect extent;
    extent.add(a, pad);
    extent.add(b, pad);

    return extent;
}

/// Slope of a candidate at a parameter, by steps held within its range.
P2 held_slope(const Candidate& c, double t, double h) {

    const double t0 = std::max(c.lo, t - h);
    const double t1 = std::min(c.hi, t + h);

    return (c.at(t1) - c.at(t0)) * (1.0 / std::max(t1 - t0, 1e-15));
}

/// Move two parameters by Newton's method to where two candidates meet within their ranges.
bool meet_within(
    const Candidate& a,
    const Candidate& b,
    double& x,
    double& y
) {

    const double hx = 1e-6 * (a.hi - a.lo);
    const double hy = 1e-6 * (b.hi - b.lo);

    for (int it = 0; it < 35; ++it) {
        const P2 p = a.at(std::clamp(x, a.lo, a.hi));
        const P2 f = p - b.at(std::clamp(y, b.lo, b.hi));

        if (f.norm() < 1e-12 * (1.0 + p.norm()))
            return true;

        const P2 dx = held_slope(a, x, hx);
        const P2 dy = held_slope(b, y, hy) * -1.0;
        const double det = dx.cross(dy);

        if (std::abs(det) < 1e-10 * dx.norm() * dy.norm())
            return false;

        x -= f.cross(dy) / det;
        y -= dx.cross(f) / det;
    }

    return false;
}

/// Cut two of a sheet's candidates where a pair of segments leads to a crossing.
void cut_sheet_segments(
    Cutting& c,
    int i,
    size_t a,
    int j,
    size_t b
) {

    const std::optional<P2> at = crossed(
        c.poly[i],
        a,
        c.poly[j],
        b,
        0.04
    );

    if (!at)
        return;

    const Candidate& first = c.cs[i];
    const Candidate& second = c.cs[j];
    double x = c.param(i, double(a) + at->x);
    double y = c.param(j, double(b) + at->y);

    if (!meet_within(
        first,
        second,
        x,
        y
    ))
        return;

    const double ex = 1e-7 * c.width(i);
    const double ey = 1e-7 * c.width(j);

    if (x < first.lo - ex || x > first.hi + ex || y < second.lo - ey || y > second.hi + ey)
        return;

    if (i == j && std::abs(x - y) < 1e3 * (1e-6 * c.width(i)))
        return;

    c.cut(
        i,
        x,
        j,
        y
    );
}

/// Cut two of a sheet's candidates where they cross.
void cut_pair(
    Cutting& c,
    int i,
    int j,
    const Rect& reach
) {

    const std::vector<P2>& first = c.poly[i];
    const std::vector<P2>& second = c.poly[j];

    for (size_t a = 0; a + 1 < first.size(); ++a) {
        const Rect box = segment_extent(first[a], first[a + 1], 1e-4);

        if (!box.meets(reach))
            continue;

        size_t start;

        if (i == j)
            start = a + 2;
        else
            start = 0;

        for (size_t b = start; b + 1 < second.size(); ++b)
            if (box.meets(segment_extent(second[b], second[b + 1], 1e-4)))
                cut_sheet_segments(
                    c,
                    i,
                    a,
                    j,
                    b
                );
    }
}

/// A sheet's candidates with a polyline through each, cut where they cross.
Cutting cut_sheet(const Sheet& sheet) {

    Cutting cutting(sheet.cands);
    std::vector<Rect> boxes(sheet.cands.size());

    for (int i = 0; i < cutting.count(); ++i) {
        int segments;

        if (sheet.cands[i].shape == Shape::Line)
            segments = 4;
        else
            segments = 192;

        cutting.sample(i, segments);

        for (const P2& p : cutting.poly[i])
            boxes[i].add(p, 1e-3);
    }

    for (int i = 0; i < cutting.count(); ++i)
        for (int j = i; j < cutting.count(); ++j)
            if (boxes[i].meets(boxes[j]))
                cut_pair(
                    cutting,
                    i,
                    j,
                    boxes[j]
                );

    return cutting;
}

/// A part of a candidate between two vertices.
struct Segment {
    int candidate; // Index of the candidate.
    int va; // First vertex.
    int vb; // Last vertex.
    double s0; // First parameter.
    double s1; // Last parameter.

    /// The same run backwards.
    Segment reversed() const {
        return {candidate, vb, va, s1, s0};
    }

    /// The segment as a piece.
    Piece piece() const {
        return {candidate, s0, s1};
    }
};

/// The vertices and segments a sheet's candidates part its parameters by.
struct Net {
    const Sheet& sheet; // The sheet.
    double reach; // The most by which points count as one.
    std::vector<P2> vertices; // Vertices.
    std::vector<Segment> segments; // Segments, each kept once.

    /// The candidate of a segment.
    const Candidate& candidate(const Segment& s) const {
        return sheet.cands[s.candidate];
    }

    /// The vertex at a point.
    int vertex(const P2& p) {

        for (size_t k = 0; k < vertices.size(); ++k)
            if ((vertices[k] - p).norm() <= reach)
                return static_cast<int>(k);

        vertices.push_back(p);

        return static_cast<int>(vertices.size()) - 1;
    }

    /// Whether a segment covers the same part as one kept already.
    bool repeats(const Segment& s, const P2& middle) const {

        for (const Segment& o : segments) {
            const bool same = (o.va == s.va && o.vb == s.vb) || (o.va == s.vb && o.vb == s.va);

            if (same &&
                std::sqrt(least(
                    SquaredGap(candidate(o), middle),
                    std::min(o.s0, o.s1),
                    std::max(o.s0, o.s1),
                    24
                )
                .value) <= 2.5 * reach)
                return true;
        }

        return false;
    }
};

/// The parameters of a sheet's candidate at its cuts, those at one point taken once.
std::vector<double> parted_cuts(Cutting& cutting, int i, double reach) {

    const Candidate& c = cutting.cs[i];
    std::vector<double>& cuts = cutting.cuts[i];
    std::sort(cuts.begin(), cuts.end());
    std::vector<double> kept{cuts[0]};

    for (double t : cuts) {
        const P2 last = c.at(kept.back());
        const bool away = (c.at(t) - last).norm() > reach;

        if (away ||
            (t - kept.back() > 1e-4 * cutting.width(i) &&
            (c.at(0.5 * (t + kept.back())) - last).norm() > reach))
            kept.push_back(t);
    }

    if (kept.size() > 1 && (c.at(c.hi) - c.at(kept.back())).norm() <= reach)
        kept.back() = c.hi;

    return kept;
}

/// The net of a sheet's candidates.
Net net_of(const Sheet& sheet) {

    Net net{sheet, joint_reach(sheet), {}, {}};
    Cutting cutting = cut_sheet(sheet);
    cutting.cut_at_ends(net.reach);

    for (int i = 0; i < cutting.count(); ++i)
        for (double t : cutting.cuts[i])
            net.vertex(sheet.cands[i].at(t));

    for (const P2& vertex : net.vertices)
        cutting.cut_beside_all(vertex, -1, net.reach);

    for (int i = 0; i < cutting.count(); ++i) {
        const Candidate& c = sheet.cands[i];
        const std::vector<double> cuts = parted_cuts(cutting, i, net.reach);

        for (size_t k = 0; k + 1 < cuts.size(); ++k) {
            const int va = net.vertex(c.at(cuts[k]));
            const int vb = net.vertex(c.at(cuts[k + 1]));
            const P2 middle = c.at(0.5 * (cuts[k] + cuts[k + 1]));

            if (va == vb && (middle - net.vertices[va]).norm() <= 2.0 * net.reach)
                continue;

            const Segment segment{i, va, vb, cuts[k], cuts[k + 1]};

            if (!net.repeats(segment, middle))
                net.segments.push_back(segment);
        }
    }

    return net;
}

/// The cells of a net: each segment run both ways, with the cell to its left.
struct Cells {
    const Net& net; // The net.
    std::vector<Segment> halves; // Segment e forwards at 2 e and backwards at 2 e + 1.
    std::vector<int> next; // The half that follows each round its cell.
    std::vector<int> cell; // The cell of each half.
    std::vector<bool> kept; // Whether each cell bounds what is swept.

    /// The candidate of a half.
    const Candidate& candidate(int h) const {
        return net.candidate(halves[h]);
    }

    /// Number of halves.
    int count() const {
        return static_cast<int>(halves.size());
    }

    /// Whether a half runs between a kept cell and another.
    bool bounds(int h) const {
        return kept[cell[h]] && !kept[cell[h ^ 1]];
    }

    /// Direction of a half from its start to a fraction of it.
    double angle(int h, double f) const {

        const Segment& s = halves[h];
        const Candidate& c = candidate(h);
        const P2 d = c.at(s.s0 + (s.s1 - s.s0) * f) - c.at(s.s0);

        return std::atan2(d.y, d.x);
    }
};

/// The order of halves round the vertex they leave.
struct RoundVertex {
    const Cells& cells; // The cells.

    /// Whether one half comes before another, anticlockwise.
    bool operator()(int a, int b) const {

        for (double f : {0.02, 0.08, 0.25, 0.5}) {
            const double first = cells.angle(a, f);
            const double second = cells.angle(b, f);

            if (std::abs(first - second) > 1e-7)
                return first < second;
        }

        return a < b;
    }
};

/// Set the half that follows each round its cell.
void link_halves(Cells& cells) {

    std::vector<std::vector<int>> leaving(cells.net.vertices.size());

    for (int h = 0; h < cells.count(); ++h)
        leaving[cells.halves[h].va].push_back(h);

    for (std::vector<int>& halves : leaving)
        std::sort(halves.begin(), halves.end(), RoundVertex{cells});

    for (int h = 0; h < cells.count(); ++h) {
        const std::vector<int>& out = leaving[cells.halves[h].vb];
        const size_t k = static_cast<size_t>(
            std::find(out.begin(), out.end(), h ^ 1) - out.begin()
        );
        cells.next[h] = out[(k + out.size() - 1) % out.size()];
    }
}

/// The vector area of a polygon laid on a sheet.
Vector area_on(const Sheet& sheet, const std::vector<P2>& polygon) {

    Vector area(0, 0, 0);
    const Point first = sheet.on(polygon[0]);

    for (size_t k = 1; k + 1 < polygon.size(); ++k)
        area += (sheet.on(polygon[k]) - first).cross(sheet.on(polygon[k + 1]) - first) * 0.5;

    return area;
}

/// The widest stretch of a polygon along a line of constant second parameter.
std::array<P2, 2> widest(const std::vector<P2>& polygon, double y) {

    std::vector<double> xs;

    for (size_t k = 0; k < polygon.size(); ++k) {
        const P2 a = polygon[k];
        const P2 b = polygon[(k + 1) % polygon.size()];

        if ((a.y > y) != (b.y > y))
            xs.push_back(a.x + (b.x - a.x) * (y - a.y) / (b.y - a.y));
    }

    std::sort(xs.begin(), xs.end());
    std::array<P2, 2> best;
    double width = 0.0;

    for (size_t k = 0; k + 1 < xs.size(); k += 2)
        if (xs[k + 1] - xs[k] > width) {
            width = xs[k + 1] - xs[k];
            best = {P2{xs[k], y}, P2{xs[k + 1], y}};
        }

    return best;
}

/// A point well inside a polygon laid on a sheet.
std::optional<P2> point_inside(
    const Sheet& sheet,
    const std::vector<P2>& polygon,
    double lo,
    double hi
) {

    for (double f : {0.5, 0.37, 0.63, 0.23, 0.77}) {
        const std::array<P2, 2> across = widest(polygon, lo + (hi - lo) * f);

        if (!(across[1].x - across[0].x > 2.0 * joint_reach(sheet)))
            continue;

        if (sheet.on(across[0]).distance(sheet.on(across[1])) > 6.0 * sheet.drive->tolerance)
            return P2{0.5 * (across[0].x + across[1].x), across[0].y};
    }

    return std::nullopt;
}

/// Points along the halves round a cell.
std::vector<P2> cell_polygon(const Cells& cells, const std::vector<int>& round) {

    std::vector<P2> polygon;

    for (int h : round) {
        int samples;

        if (cells.candidate(h).shape == Shape::Line)
            samples = 2;
        else
            samples = 24;

        for (int k = 0; k < samples; ++k)
            polygon.push_back(cells.candidate(h).at(cells.halves[h].piece().step(k, samples)));
    }

    return polygon;
}

/// Whether a cell lies on the edge of what is swept.
bool bounds_solid(const Cells& cells, const std::vector<int>& round) {

    const Sheet& sheet = cells.net.sheet;
    const double reach = cells.net.reach;
    const double tolerance = sheet.drive->tolerance;
    const std::vector<P2> polygon = cell_polygon(cells, round);
    double lo = 1e300;
    double hi = -1e300;

    for (const P2& p : polygon) {
        lo = std::min(lo, p.y);
        hi = std::max(hi, p.y);
    }

    if (area_of(polygon) <= reach * reach || hi - lo <= reach)
        return false;

    if (area_on(sheet, polygon).magnitude() <= 25.0 * tolerance * tolerance)
        return false;

    const std::optional<P2> inside = point_inside(
        sheet,
        polygon,
        lo,
        hi
    );

    if (!inside || !sheet.may_bound(*inside))
        return false;

    return std::abs(sheet.drive->least_depth(sheet.on(*inside))) <= 3.0 * tolerance;
}

/// The cells of a net, each judged.
Cells cells_of(const Net& net) {

    Cells cells{net, {}, {}, {}, {}};

    for (const Segment& s : net.segments) {
        cells.halves.push_back(s);
        cells.halves.push_back(s.reversed());
    }

    cells.next.assign(cells.halves.size(), -1);
    cells.cell.assign(cells.halves.size(), -1);
    link_halves(cells);

    for (int h = 0; h < cells.count(); ++h) {
        if (cells.cell[h] >= 0)
            continue;

        std::vector<int> round;

        for (int at = h; cells.cell[at] < 0; at = cells.next[at]) {
            cells.cell[at] = static_cast<int>(cells.kept.size());
            round.push_back(at);
        }

        cells.kept.push_back(bounds_solid(cells, round));
    }

    return cells;
}

// ═══════════════════════════════════════════════════════════════════════════
// Loops of a sheet
// ═══════════════════════════════════════════════════════════════════════════
/// The halves that run along the edge of a sheet's kept cells.
struct Rims {
    const Cells& cells; // The cells.
    std::vector<int> halves; // The halves.
    std::vector<std::vector<int>> leaving; // Those that leave each vertex.
    std::vector<int> arriving; // Number that arrive at each vertex.

    explicit Rims(const Cells& cells)
        : cells(cells),
        leaving(cells.net.vertices.size()),
        arriving(cells.net.vertices.size(), 0) {
        for (int h = 0; h < cells.count(); ++h)
            if (cells.bounds(h)) {
                halves.push_back(h);
                leaving[cells.halves[h].va].push_back(h);
                ++arriving[cells.halves[h].vb];
            }
    }

    /// Whether one half arrives at a vertex and one leaves it.
    bool passes(int vertex) const {
        return arriving[vertex] == 1 && leaving[vertex].size() == 1;
    }

    /// The half that follows one along the edge, turning clockwise round the kept cells at a pinch.
    int following(int h) const {

        const std::vector<int>& out = leaving[cells.halves[h].vb];

        if (out.size() == 1)
            return out[0];

        int step = cells.next[h];

        for (int guard = 0; guard <= cells.count() && !cells.bounds(step); ++guard)
            step = cells.next[step ^ 1];

        return step;
    }

    /// The loop of halves that starts with one.
    std::vector<int> loop_from(int start, std::set<int>& used) const {

        std::vector<int> loop;
        int at = start;

        while (used.insert(at).second) {
            loop.push_back(at);
            const bool pinched = leaving[cells.halves[at].vb].size() != 1;
            at = following(at);
            require(
                !pinched || !used.count(at) || at == start,
                "A face boundary of a driven solid does not close cleanly"
            );
        }

        require(at == start, "A face boundary of a driven solid does not close");

        return loop;
    }
};

/// Join the first pair of neighbouring pieces that part one smooth curve.
bool join_pair(const Rims& rims, std::vector<int>& loop, std::vector<Piece>& pieces) {

    const std::vector<Candidate>& cs = rims.cells.net.sheet.cands;

    for (size_t k = 0; k < pieces.size(); ++k) {
        const size_t after = (k + 1) % pieces.size();
        Piece& a = pieces[k];
        const Piece b = pieces[after];
        const int joint = rims.cells.halves[loop[after]].va;

        if (!rims.passes(joint) || a.candidate != b.candidate)
            continue;

        const double width = cs[a.candidate].hi - cs[a.candidate].lo;

        if (!(std::abs(a.to - b.from) <= 1e-6 * width) ||
            !((a.to - a.from) * (b.to - b.from) > 0.0))
            continue;

        a.to = b.to;
        pieces.erase(pieces.begin() + after);
        loop.erase(loop.begin() + after);

        return true;
    }

    return false;
}

/// The loops of pieces along the edge of a sheet's kept cells.
std::vector<std::vector<Piece>> rim_loops(const Rims& rims) {

    std::set<int> used;
    std::vector<std::vector<Piece>> loops;

    for (int start : rims.halves) {
        if (used.count(start))
            continue;

        std::vector<int> loop = rims.loop_from(start, used);
        std::vector<Piece> pieces;

        for (int h : loop)
            pieces.push_back(rims.cells.halves[h].piece());

        bool joined = true;

        while (joined && pieces.size() > 1)
            joined = join_pair(rims, loop, pieces);

        loops.push_back(pieces);
    }

    return loops;
}

/// Whether a point lies within a polygon.
bool encloses(const std::vector<P2>& polygon, const P2& p) {

    bool inside = false;

    for (size_t i = 0; i < polygon.size(); ++i) {
        const P2 a = polygon[i];
        const P2 b = polygon[(i + polygon.size() - 1) % polygon.size()];

        if ((a.y > p.y) != (b.y > p.y) && p.x < b.x + (a.x - b.x) * (p.y - b.y) / (a.y - b.y))
            inside = !inside;
    }

    return inside;
}

/// A loop of a sheet with a polygon through it.
struct Loop {
    std::vector<Piece> pieces; // The loop.
    std::vector<P2> polygon; // Points along it.
    double area = 0.0; // Signed area within it.

    Loop(const Sheet& sheet, const std::vector<Piece>& pieces) : pieces(pieces) {

        for (const Piece& piece : pieces)
            for (int k = 0; k < 24; ++k)
                polygon.push_back(sheet.cands[piece.candidate].at(piece.step(k, 24)));

        area = area_of(polygon);
    }

    /// Whether the loop is too thin to bound a face.
    bool thin(const Sheet& sheet) const {

        const double reach = joint_reach(sheet);
        const double tolerance = sheet.drive->tolerance;
        const double area3 = area_on(sheet, polygon).magnitude();
        double around = 0.0;

        for (size_t k = 0; k < polygon.size(); ++k)
            around += sheet.on(polygon[k]).distance(sheet.on(polygon[(k + 1) % polygon.size()]));

        if (pieces.size() == 2 && pieces[0].candidate == pieces[1].candidate)
            return true;

        return std::abs(area) <= 16.0 * reach * reach || area3 <= 25.0 * tolerance * tolerance ||
            area3 <= tolerance * around;
    }

    /// Whether another loop lies within this one, by some nine of its points.
    bool holds(const Loop& o) const {

        const size_t step = std::max<size_t>(1, o.polygon.size() / 9);
        int count = 0;

        for (size_t k = 0; k < o.polygon.size(); k += step)
            if (encloses(polygon, o.polygon[k]))
                ++count;

        return count >= 3;
    }
};

/// The faces a sheet gives: each an outer loop, then its holes.
std::vector<std::vector<std::vector<Piece>>> sheet_faces(const Sheet& sheet) {

    const Net net = net_of(sheet);

    if (net.segments.empty())
        return {};

    const Cells cells = cells_of(net);
    const Rims rims(cells);
    std::vector<Loop> outers;
    std::vector<Loop> holes;

    for (const std::vector<Piece>& pieces : rim_loops(rims)) {
        const Loop loop(sheet, pieces);

        if (loop.thin(sheet))
            continue;

        if (loop.area > 0.0)
            outers.push_back(loop);
        else
            holes.push_back(loop);
    }

    std::vector<std::vector<std::vector<Piece>>> faces;

    for (const Loop& outer : outers)
        faces.push_back({outer.pieces});

    for (const Loop& hole : holes) {
        int best = -1;

        for (size_t g = 0; g < outers.size(); ++g)
            if (outers[g].holds(hole) && (best < 0 || outers[g].area < outers[best].area))
                best = static_cast<int>(g);

        require(best >= 0, "A hole in a driven solid's face lies outside every outer loop");
        faces[best].push_back(hole.pieces);
    }

    return faces;
}

// ═══════════════════════════════════════════════════════════════════════════
// Faces of a sheet
// ═══════════════════════════════════════════════════════════════════════════
/// A piece of a sheet's candidate as a curve in space over the unit range.
struct PieceCurve : SpaceCurve {
    const Sheet& sheet; // The sheet.
    Piece piece; // The piece.

    PieceCurve(const Sheet& sheet, const Piece& piece) : sheet(sheet), piece(piece) {
    }

    /// The candidate.
    const Candidate& candidate() const {
        return sheet.cands[piece.candidate];
    }

    /// Parameters of the sheet at a fraction.
    P2 parameters(double x) const {
        return candidate().at(piece.from + (piece.to - piece.from) * x);
    }

    Point on(double x) const override {
        return sheet.on(parameters(x));
    }

    /// First point.
    Point start() const {
        return sheet.on(candidate().at(piece.from));
    }

    /// Last point.
    Point end() const {
        return sheet.on(candidate().at(piece.to));
    }
};

/// The squared distance of a point from a piece's curve.
struct CurveGap : Measure {
    const PieceCurve& curve; // The curve.
    Point p; // The point.

    CurveGap(const PieceCurve& curve, const Point& p) : curve(curve), p(p) {
    }

    double at(double t) const override {

        const Vector d = curve.on(t) - p;

        return d.dot(d);
    }
};

/// The fraction of a piece at which a point lies on it, if it lies near.
std::optional<double> fraction_at(
    const PieceCurve& curve,
    const std::vector<Point>& points,
    const Point& p,
    double tolerance
) {

    const int n = static_cast<int>(points.size()) - 1;
    double best = 1e300;
    int at = 0;

    for (int k = 0; k < n; ++k) {
        const Vector way = points[k + 1] - points[k];
        const double u = std::clamp(
            (p - points[k]).dot(way) / std::max(way.dot(way), 1e-300),
            0.0,
            1.0
        );
        const double d = p.distance(points[k] + way * u);

        if (d < best) {
            best = d;
            at = k;
        }
    }

    if (best > 0.1 * (1.0 + curve.start().distance(curve.end())))
        return std::nullopt;

    const Dip dip = least(
        CurveGap(curve, p),
        std::max(0.0, double(at - 1) / n),
        std::min(1.0, double(at + 2) / n),
        16
    );

    if (std::sqrt(dip.value) <= 2.0 * tolerance)
        return dip.where;

    return std::nullopt;
}

/// Fractions in order without those that fall together, from 0 to 1.
std::vector<double> spaced(const PieceCurve& curve, std::vector<double> fractions, double reach) {

    std::sort(fractions.begin(), fractions.end());
    std::vector<double> kept{0.0};

    for (double f : fractions)
        if (curve.on(f).distance(curve.on(kept.back())) > reach)
            kept.push_back(f);

    if (kept.size() > 1 && curve.end().distance(curve.on(kept.back())) <= reach)
        kept.back() = 1.0;
    else if (kept.back() < 1.0)
        kept.push_back(1.0);

    return kept;
}

/// Points in space every face must have as vertices where it touches them.
struct Joints {
    const Drive& drive; // The motion.
    std::vector<Point> points; // The points.

    /// Add a point that is not there yet.
    void add(const Point& p) {

        for (const Point& q : points)
            if (q.distance(p) <= 0.8 * drive.tolerance)
                return;

        points.push_back(p);
    }

    /// Add a piece's parts between the joints that lie on it to a loop.
    void part(const Sheet& sheet, const Piece& piece, std::vector<Piece>& loop) const {

        const PieceCurve curve(sheet, piece);
        const Point a = curve.start();
        const Point b = curve.end();
        int samples;

        if (curve.candidate().shape == Shape::Line)
            samples = 8;
        else
            samples = 64;

        std::vector<Point> along;

        for (int k = 0; k <= samples; ++k)
            along.push_back(sheet.on(curve.candidate().at(piece.step(k, samples))));

        if (a.distance(b) <= drive.tolerance && along[samples / 2].distance(a) <= drive.tolerance) {
            loop.push_back(piece);

            return;
        }

        std::vector<double> splits{0.0, 1.0};

        for (const Point& p : points) {
            if (p.distance(a) <= 3.0 * drive.sewing || p.distance(b) <= 3.0 * drive.sewing)
                continue;

            const std::optional<double> f = fraction_at(
                curve,
                along,
                p,
                drive.tolerance
            );

            if (f)
                splits.push_back(*f);
        }

        const std::vector<double> kept = spaced(curve, splits, 3.0 * drive.sewing);

        for (size_t k = 0; k + 1 < kept.size(); ++k) {
            const double from = piece.from + (piece.to - piece.from) * kept[k];
            const double to = piece.from + (piece.to - piece.from) * kept[k + 1];
            loop.push_back({piece.candidate, from, to});
        }
    }
};

/// A piece of a cap's loop as a curve.
Curve cap_curve(const Sheet& sheet, const Piece& piece) {

    const Candidate& c = sheet.cands[piece.candidate];

    if (c.shape == Shape::Line)
        return Curve::line(sheet.on(c.at(piece.from)), sheet.on(c.at(piece.to)));

    return Curve(threaded(PieceCurve(sheet, piece), 0.2 * sheet.drive->tolerance));
}

/// A face on a cap.
BRep cap_face(const Sheet& sheet, const std::vector<std::vector<Piece>>& loops) {

    std::vector<std::vector<Curve>> curves;

    for (const std::vector<Piece>& loop : loops) {
        curves.emplace_back();

        for (const Piece& piece : loop)
            curves.back().push_back(cap_curve(sheet, piece));
    }

    return planar(curves, sheet.drive->tolerance);
}

/// A least parameter moved out by a little, short of 0.
double eased_down(double lo, double width) {

    if (lo <= 1e-8)
        return 0.0;

    return std::max(0.5 * lo, lo - 2e-3 * width);
}

/// A greatest parameter moved out by a little, short of 1.
double eased_up(double hi, double width) {

    if (hi >= 1.0 - 1e-8)
        return 1.0;

    return std::min(1.0 - 0.5 * (1.0 - hi), hi + 2e-3 * width);
}

/// A fraction held between 0 and 1, exactly either where it nearly is.
double snapped(double x) {

    if (std::abs(x) < 1e-11)
        return 0.0;

    if (std::abs(1.0 - x) < 1e-11)
        return 1.0;

    return std::clamp(x, 0.0, 1.0);
}

/// A part of a sheet over the unit square.
struct SheetWindow : Patch {
    const Sheet& sheet; // The sheet.
    Stretch us{1.0, 0.0}; // First parameters.
    Stretch vs{1.0, 0.0}; // Second parameters.

    /// The part a little larger than what loops reach over.
    SheetWindow(const Sheet& sheet, const std::vector<std::vector<Piece>>& loops) : sheet(sheet) {

        for (const std::vector<Piece>& loop : loops)
            for (const Piece& piece : loop)
                for (int k = 0; k <= 256; ++k) {
                    const P2 q = sheet.cands[piece.candidate].at(piece.step(k, 256.0));
                    us = {std::min(us.from, q.x), std::max(us.to, q.x)};
                    vs = {std::min(vs.from, q.y), std::max(vs.to, q.y)};
                }

        const double wide = std::max(0.0, us.to - us.from);
        const double high = std::max(0.0, vs.to - vs.from);
        us = {eased_down(us.from, wide), eased_up(us.to, wide)};
        vs = {eased_down(vs.from, high), eased_up(vs.to, high)};
    }

    /// Whether nothing is left of it.
    bool empty() const {
        return us.to - us.from <= 1e-9 || vs.to - vs.from <= 1e-9;
    }

    /// Place of the sheet's parameters in the unit square.
    P2 local(const P2& q) const {
        return {(q.x - us.from) / (us.to - us.from), (q.y - vs.from) / (vs.to - vs.from)};
    }

    /// The same, held within the square.
    P2 held(const P2& q) const {

        const P2 p = local(q);

        return {std::clamp(p.x, 0.0, 1.0), std::clamp(p.y, 0.0, 1.0)};
    }

    /// The same, on the square's sides where it nearly is.
    P2 snapped_to(const P2& q) const {

        const P2 p = local(q);

        return {snapped(p.x), snapped(p.y)};
    }

    Point at(double u, double v) const override {
        return sheet.eval(us.from + (us.to - us.from) * u, vs.from + (vs.to - vs.from) * v);
    }
};

/// Point of a surface at the nearest parameters within the unit square.
Point held_point(const NurbsSurface& surface, const Point& q) {
    return surface.point_at(std::clamp(q[0], 0.0, 1.0), std::clamp(q[1], 0.0, 1.0));
}

/// A piece's curve in a window's parameters, as fine as the tolerance asks.
NurbsCurve window_pcurve(
    const SheetWindow& window,
    const NurbsSurface& surface,
    const PieceCurve& piece
) {

    const double tolerance = window.sheet.drive->tolerance;

    for (int count = 1; count <= 1024; count *= 2) {
        const Through spline(count, 5);
        std::vector<double> cv(3 * spline.size, 0.0);

        for (int i = 0; i < spline.size; ++i) {
            const P2 q = window.held(piece.parameters(spline.sites[i]));
            cv[i * 3] = q.x;
            cv[i * 3 + 1] = q.y;
        }

        spline.solve(&cv[0], 3);
        spline.solve(&cv[1], 3);
        double off = 0.0;

        for (int i = 0; i + 1 < spline.size; ++i) {
            const double x = 0.5 * (spline.sites[i] + spline.sites[i + 1]);
            const P2 q = window.held(piece.parameters(x));
            off = std::max(
                off,
                held_point(surface, spline.at(cv.data(), x)).distance(surface.point_at(q.x, q.y))
            );
        }

        if (off > 0.15 * tolerance && count < 1024)
            continue;

        NurbsCurve curve(
            3,
            false,
            spline.degree + 1,
            spline.size
        );
        curve.m_nurbsknot = spline.inner_knots();

        for (int i = 0; i < spline.size; ++i)
            curve.set_cv(i, Point(cv[i * 3], cv[i * 3 + 1], 0.0));

        return curve;
    }

    return {};
}

/// The sides of a loop on a window of a sheet.
std::vector<Side> window_sides(
    const SheetWindow& window,
    const NurbsSurface& surface,
    const std::vector<Piece>& loop
) {

    const double tolerance = window.sheet.drive->tolerance;
    std::vector<Side> sides;

    for (const Piece& piece : loop) {
        const PieceCurve curve(window.sheet, piece);
        const Candidate& c = curve.candidate();
        const P2 a = window.snapped_to(c.at(piece.from));
        const P2 b = window.snapped_to(c.at(piece.to));

        if (c.shape == Shape::Line && (std::abs(a.x - b.x) < 1e-7 || std::abs(a.y - b.y) < 1e-7)) {
            sides.push_back({a, b, {}, {}});
            continue;
        }

        const NurbsCurve world = threaded(curve, 0.25 * tolerance);
        const NurbsCurve pcurve = window_pcurve(window, surface, curve);
        double off = 0.0;

        for (int k = 0; k <= 16; ++k) {
            const double x = k / 16.0;
            off = std::max(
                off,
                held_point(surface, pcurve.point_at(x)).distance(world.point_at(x))
            );
        }

        require(off <= tolerance, "An edge of a driven solid lies off its face");
        sides.push_back({a, b, world, pcurve});
    }

    return sides;
}

/// Add a face on a swept edge or an envelope.
void add_ruled_face(
    const Sheet& sheet,
    const std::vector<std::vector<Piece>>& loops,
    std::vector<BRep>& faces
) {

    const SheetWindow window(sheet, loops);

    if (window.empty())
        return;

    const double tolerance = sheet.drive->tolerance;
    const NurbsSurface surface = lofted(window, 0.25 * tolerance, true);
    std::vector<std::vector<Side>> sides;

    for (const std::vector<Piece>& loop : loops)
        sides.push_back(window_sides(window, surface, loop));

    faces.push_back(trimmed(
        surface,
        sides,
        tolerance,
        1.5 * sheet.drive->sewing
    ));
}

/// Part the loops of every sheet's faces where another face has a vertex on them.
void part_loops(
    const Drive& drive,
    const std::vector<Sheet>& sheets,
    std::vector<std::vector<std::vector<std::vector<Piece>>>>& faces
) {

    Joints joints{drive, {}};

    for (size_t s = 0; s < sheets.size(); ++s)
        for (const std::vector<std::vector<Piece>>& loops : faces[s])
            for (const std::vector<Piece>& loop : loops)
                for (const Piece& piece : loop)
                    joints.add(sheets[s].on(sheets[s].cands[piece.candidate].at(piece.from)));

    for (size_t s = 0; s < sheets.size(); ++s)
        for (std::vector<std::vector<Piece>>& loops : faces[s])
            for (std::vector<Piece>& loop : loops) {
                std::vector<Piece> parted;

                for (const Piece& piece : loop)
                    joints.part(sheets[s], piece, parted);

                loop = parted;
            }
}

/// What a polytope sweeps under any motion: caps, swept edges and envelopes cut where they cross.
BRep driven_general(
    const Polytope& p,
    const std::function<Xform(double)>& motion,
    double from,
    double to,
    double tolerance
) {

    Drive drive{p, motion, from, to, tolerance};
    drive.check_slides();
    drive.prepare();
    std::vector<Sheet> sheets;

    for (int end = 0; end < 2; ++end)
        add_caps(drive, end, sheets);

    for (int e = 0; e < static_cast<int>(p.edges.size()); ++e)
        add_edge_sheets(drive, e, sheets);

    for (int f = 0; f < static_cast<int>(p.faces.size()); ++f)
        add_face_sheets(drive, f, sheets);

    cross_all_caps(sheets);
    cross_all_ruled(sheets, tolerance);
    std::vector<std::vector<std::vector<std::vector<Piece>>>> faces;

    for (const Sheet& sheet : sheets)
        faces.push_back(sheet_faces(sheet));

    part_loops(drive, sheets, faces);
    std::vector<BRep> shapes;

    for (size_t s = 0; s < sheets.size(); ++s)
        for (const std::vector<std::vector<Piece>>& loops : faces[s]) {
            if (sheets[s].kind == SheetKind::Cap)
                shapes.insert(shapes.begin(), cap_face(sheets[s], loops));
            else
                add_ruled_face(sheets[s], loops, shapes);
        }

    require(!shapes.empty(), "A driven solid sweeps nothing");

    return brep_sew::solid(shapes, drive.sewing);
}

// ═══════════════════════════════════════════════════════════════════════════
// Line of contact
// ═══════════════════════════════════════════════════════════════════════════
/// The corners of a driven solid in the world and each face's lead at each of its corners.
struct State {
    std::vector<Point> at; // Corners.
    std::vector<std::vector<double>> leads; // Leads, in the order of each face's corners.
};

/// A point of the line along which leading and trailing parts meet.
struct Node {
    int face; // The face whose lead turns, or -1 at a corner.
    int at; // The edge it turns on, or the corner.

    bool operator==(const Node& o) const {
        return face == o.face && at == o.at;
    }

    bool operator<(const Node& o) const {

        if (face != o.face)
            return face < o.face;

        return at < o.at;
    }
};

/// A part of an edge between two nodes.
struct EdgePart {
    Node a; // First node.
    Node b; // Last node.
    std::array<double, 2> lead; // Lead of each of the edge's faces halfway.
};

/// A node at a fraction of an edge.
struct PlacedNode {
    double at; // The fraction.
    Node node; // The node.
};

/// Whether one node lies before another along an edge.
bool nearer(const PlacedNode& a, const PlacedNode& b) {
    return a.at < b.at;
}

/// A part of the line between two nodes.
struct LinePart {
    Node a; // First node.
    Node b; // Last node.

    /// Whether a node is an end.
    bool ends(const Node& n) const {
        return a == n || b == n;
    }

    /// The end that is not this node.
    Node other(const Node& n) const {

        if (a == n)
            return b;

        return a;
    }

    /// The lesser end.
    Node least() const {
        return std::min(a, b);
    }
};

/// A polytope driven so that one line sweeps all of its walls.
struct Driven {
    const Polytope& p; // The body.
    const std::function<Xform(double)>& motion; // The motion.
    double from; // First parameter.
    double to; // Last parameter.
    double tolerance; // Modelling tolerance.

    /// Step of the differences.
    double step() const {
        return 1e-4 * (to - from);
    }

    /// Velocity of each corner at a parameter.
    std::vector<Vector> velocities(double t) const {

        const double h = step();
        const Xform m2 = motion(t - 2 * h);
        const Xform m1 = motion(t - h);
        const Xform p1 = motion(t + h);
        const Xform p2 = motion(t + 2 * h);
        std::vector<Vector> result;

        for (const Point& c : p.corners) {
            const Vector wide = m2.transform_point(c) - p2.transform_point(c);
            const Vector close = p1.transform_point(c) - m1.transform_point(c);
            result.push_back((wide + close * 8.0) * (1.0 / (12 * h)));
        }

        return result;
    }

    /// The state at a parameter.
    State state(double t) const {

        State s;
        const Xform m = motion(t);
        const std::vector<Vector> velocity = velocities(t);

        for (const Point& c : p.corners)
            s.at.push_back(m.transform_point(c));

        for (size_t f = 0; f < p.faces.size(); ++f) {
            const Vector n = m.transform_vector(p.normals[f]);
            std::vector<double> leads;
            double most = 0;
            double fastest = 0;

            for (int c : p.faces[f]) {
                leads.push_back(n.dot(velocity[c]));
                most = std::max(most, std::abs(leads.back()));
                fastest = std::max(fastest, velocity[c].magnitude());
            }

            require(most > 1e-9 * fastest, "A face of a driven solid slides in its own plane");
            s.leads.push_back(leads);
        }

        return s;
    }

    /// Lead of a face at one of its corners.
    double lead_at(const State& s, int f, int corner) const {

        for (size_t k = 0; k < p.faces[f].size(); ++k)
            if (p.faces[f][k] == corner)
                return s.leads[f][k];

        return 0.0;
    }

    /// Where a node stands.
    Point where(const State& s, const Node& n) const {

        if (n.face < 0)
            return s.at[n.at];

        const int a = p.edges[n.at].corners[0];
        const int b = p.edges[n.at].corners[1];
        const double la = lead_at(s, n.face, a);
        const double lb = lead_at(s, n.face, b);

        return s.at[a] + (s.at[b] - s.at[a]) * (la / (la - lb));
    }

    /// The parts of an edge between its nodes, from its first corner to its second.
    std::vector<EdgePart> parts(const State& s, int e) const {

        const Ridge& edge = p.edges[e];
        const int a = edge.corners[0];
        const int b = edge.corners[1];
        std::vector<PlacedNode> nodes{{0.0, {-1, a}}, {1.0, {-1, b}}};
        std::array<double, 2> la;
        std::array<double, 2> lb;

        for (int k = 0; k < 2; ++k) {
            la[k] = lead_at(s, edge.faces[k], a);
            lb[k] = lead_at(s, edge.faces[k], b);

            if ((la[k] > 0) != (lb[k] > 0))
                nodes.push_back({la[k] / (la[k] - lb[k]), {edge.faces[k], e}});
        }

        std::sort(nodes.begin(), nodes.end(), nearer);
        std::vector<EdgePart> result;

        for (size_t i = 0; i + 1 < nodes.size(); ++i) {
            const double middle = 0.5 * (nodes[i].at + nodes[i + 1].at);
            result.push_back({
                nodes[i].node,
                nodes[i + 1].node,
                {la[0] + (lb[0] - la[0]) * middle, la[1] + (lb[1] - la[1]) * middle}
            });
        }

        return result;
    }

    /// The parts of the line across faces and along edges.
    std::vector<LinePart> line_parts(const State& s) const {

        std::vector<LinePart> found;

        for (size_t f = 0; f < p.faces.size(); ++f) {
            const size_t n = p.faces[f].size();
            std::vector<Node> turns;

            for (size_t k = 0; k < n; ++k)
                if ((s.leads[f][k] > 0) != (s.leads[f][(k + 1) % n] > 0))
                    turns.push_back({int(f), p.edge(p.corner(f, k), p.corner(f, k + 1))});

            if (turns.size() == 2)
                found.push_back({turns[0], turns[1]});
        }

        for (size_t e = 0; e < p.edges.size(); ++e)
            for (const EdgePart& part : parts(s, static_cast<int>(e)))
                if ((part.lead[0] > 0) != (part.lead[1] > 0))
                    found.push_back({part.a, part.b});

        return found;
    }

    /// The nodes of the line at a parameter as a loop from the least, none where it is not one.
    std::vector<Node> line(double t) const {

        const std::vector<LinePart> found = line_parts(state(t));

        if (found.empty())
            return {};

        Node start = found[0].least();

        for (const LinePart& part : found)
            start = std::min(start, part.least());

        std::vector<Node> loop;
        std::vector<bool> used(found.size(), false);
        Node here = start;

        for (size_t count = 0; count <= found.size(); ++count) {
            int next = -1;

            for (size_t i = 0; i < found.size(); ++i)
                if (!used[i] && found[i].ends(here) &&
                    (next < 0 || found[i].other(here) < found[next].other(here)))
                    next = static_cast<int>(i);

            if (next < 0)
                break;

            used[next] = true;
            loop.push_back(here);
            here = found[next].other(here);
        }

        if (!(here == start) || loop.size() != found.size())
            return {};

        return loop;
    }
};

/// Whether the line keeps its make-up.
struct SameLine : Condition {
    const Driven& driven; // The motion.
    const std::vector<Node>& nodes; // The make-up.

    SameLine(const Driven& driven, const std::vector<Node>& nodes) : driven(driven), nodes(nodes) {
    }

    bool holds(double t) const override {
        return driven.line(t) == nodes;
    }
};

/// The spans over which the line keeps its make-up, or none where it is not one loop throughout.
std::vector<Stretch> line_spans(const Driven& d) {

    const int samples = 2048;
    std::vector<Stretch> spans;
    double begun = d.from;
    std::vector<Node> now = d.line(d.from);

    if (now.empty())
        return {};

    for (int i = 1; i <= samples; ++i) {
        const double t = d.from + (d.to - d.from) * i / samples;
        double reached = d.from + (d.to - d.from) * (i - 1) / samples;

        for (int guard = 0; guard < 64 && d.line(t) != now; ++guard) {
            const Stretch around = halved(
                SameLine(d, now),
                true,
                std::max(reached, begun),
                t,
                60
            );
            spans.push_back({begun, around.from});
            begun = around.to;
            reached = around.to;
            now = d.line(around.to);

            if (now.empty())
                return {};
        }
    }

    spans.push_back({begun, d.to});

    return spans;
}

/// What a part of the line between two nodes sweeps.
struct LineWall : Patch {
    const Driven& driven; // The motion.
    LinePart part; // The part.
    Stretch time; // Span of the motion.

    LineWall(const Driven& driven, const LinePart& part, const Stretch& time)
        : driven(driven),
        part(part),
        time(time) {
    }

    Point at(double u, double v) const override {

        const State s = driven.state(time.from + (time.to - time.from) * u);
        const Point a = driven.where(s, part.a);
        const Point b = driven.where(s, part.b);

        return a + (b - a) * v;
    }

    /// Whether the solid passes back over a line across a face at a parameter.
    bool passed_back(double t) const {

        const Polytope& p = driven.p;
        const int f = part.a.face;
        const double step = 10 * driven.step();
        const State s = driven.state(t);
        const Point a = driven.where(s, part.a);
        const Point b = driven.where(s, part.b);
        const Point x = a + (b - a) * 0.5;
        double sum = 0;

        for (double dt : {-step, step}) {
            const Xform m = driven.motion(t + dt);
            sum += m.transform_vector(p.normals[f])
                .dot(x - m.transform_point(p.corners[p.faces[f][0]]));
        }

        const double moved = (driven.motion(t + step).transform_point(p.corners[0]) - s.at[0])
            .magnitude();
        const double wide = (p.corners[p.faces[f][0]] - p.corners[p.faces[f][2]]).magnitude();

        return sum <= -1e-6 * moved * moved / (1e-12 + wide);
    }

    /// Whether the solid passes back over a line across a face anywhere in the span.
    bool passed_back() const {

        if (part.a.face < 0 || part.a.face != part.b.face)
            return false;

        for (double u : {0.1, 0.3, 0.5, 0.7, 0.9})
            if (passed_back(time.from + (time.to - time.from) * u))
                return true;

        return false;
    }
};

/// Sheet what the line sweeps; false where the solid passes back over it.
bool sheet_walls(const Driven& d, const std::vector<Stretch>& spans, std::vector<BRep>& sheets) {

    for (const Stretch& span : spans) {
        if (span.to - span.from < 1e-9 * (d.to - d.from))
            continue;

        const std::vector<Node> loop = d.line(0.5 * (span.from + span.to));

        for (size_t k = 0; k < loop.size(); ++k) {
            const LineWall wall(d, {loop[k], loop[(k + 1) % loop.size()]}, span);

            if (wall.passed_back())
                return false;

            sheets.push_back(patch_face(wall, d.tolerance, true));
        }
    }

    return true;
}

/// The corners of a face's part that leads, or trails where the sign is negative.
std::vector<Point> leading_part(
    const Driven& d,
    const State& s,
    int f,
    double sign
) {

    const Polytope& p = d.p;
    std::vector<Point> corners;

    for (size_t k = 0; k < p.faces[f].size(); ++k) {
        const int a = p.corner(f, k);
        const int e = p.edge(a, p.corner(f, k + 1));
        std::vector<EdgePart> along = d.parts(s, e);
        const bool forward = p.edges[e].corners[0] == a;

        if (!forward) {
            std::reverse(along.begin(), along.end());

            for (EdgePart& part : along)
                std::swap(part.a, part.b);
        }

        int side;

        if (p.edges[e].faces[0] == f)
            side = 0;
        else
            side = 1;

        for (const EdgePart& part : along) {
            if (!(part.lead[side] * sign > 0))
                continue;

            for (const Node& n : {part.a, part.b}) {
                const Point q = d.where(s, n);

                if (corners.empty() ||
                    (q.distance(corners.back()) > d.tolerance &&
                    q.distance(corners.front()) > d.tolerance))
                    corners.push_back(q);
            }
        }
    }

    return corners;
}

/// Sheet the faces' trailing parts where the motion starts and leading parts where it ends.
void sheet_ends(const Driven& d, std::vector<BRep>& sheets) {
    for (int end = 0; end < 2; ++end) {
        double t;

        if (end)
            t = d.to;
        else
            t = d.from;

        const State s = d.state(t);
        double sign;

        if (end)
            sign = 1.0;
        else
            sign = -1.0;

        for (int f = 0; f < static_cast<int>(d.p.faces.size()); ++f) {
            const std::vector<Point> corners = leading_part(
                d,
                s,
                f,
                sign
            );

            if (corners.size() >= 3)
                sheets.push_back(face(polygon(corners), {}, d.tolerance));
        }
    }
}

/// Transforms from the world into the body at even parameters.
std::vector<Xform> inverse_poses(const Driven& d) {

    std::vector<Xform> poses;

    for (int k = 0; k <= 128; ++k) {
        const std::optional<Xform> inverse = d.motion(d.from + (d.to - d.from) * k / 128.0)
            .inverse();
        require(inverse.has_value(), "A driven motion must be invertible");
        poses.push_back(*inverse);
    }

    return poses;
}

/// Whether a point lies well inside the body at any of its poses.
bool covered(const Driven& d, const std::vector<Xform>& poses, const Point& w) {

    const Polytope& p = d.p;

    for (const Xform& pose : poses) {
        const Point q = pose.transform_point(w);
        double most = -1e300;

        for (size_t f = 0; f < p.faces.size(); ++f)
            most = std::max(most, (q - p.corners[p.faces[f][0]]).dot(p.normals[f]));

        if (most < -20.0 * d.tolerance)
            return true;
    }

    return false;
}

/// Whether the body covers a sheet at any of some points of it.
bool covers(const Driven& d, const std::vector<Xform>& poses, const BRep& sheet) {

    if (!sheet.m_surfaces.empty() && sheet.m_surfaces[0].kind() == Surface::Kind::Nurbs) {
        for (double u : {0.2, 0.5, 0.8})
            for (double v : {0.2, 0.5, 0.8})
                if (covered(d, poses, sheet.m_surfaces[0].point_at(u, v)))
                    return true;

        return false;
    }

    if (sheet.m_vertices.empty())
        return false;

    Point middle(0, 0, 0);

    for (const BRepVertex& v : sheet.m_vertices)
        middle = middle +
            Vector(v.point[0], v.point[1], v.point[2]) * (1.0 / sheet.m_vertices.size());

    return covered(d, poses, middle);
}

/// What a polytope sweeps where one line sweeps all of its walls, if it does.
std::optional<BRep> driven_simply(const Driven& d) {

    const std::vector<Stretch> spans = line_spans(d);
    std::vector<BRep> sheets;

    if (spans.empty() || !sheet_walls(d, spans, sheets))
        return std::nullopt;

    sheet_ends(d, sheets);
    const std::vector<Xform> poses = inverse_poses(d);

    for (const BRep& sheet : sheets)
        if (covers(d, poses, sheet))
            return std::nullopt;

    return brep_sew::solid(sheets, d.tolerance);
}

}

/// What a solid sweeps carried by the frame that rides a path.
BRep carry(
    const BRep& solid,
    const Curve& path,
    const Vector& up,
    double tolerance
) {

    require(solid.is_solid(), "A sweep of a solid needs a solid");
    const Ride ride(path, up, tolerance);
    const std::optional<Prism> column = prism(solid, ride);

    if (column)
        return carried_prism(*column, ride, tolerance);

    const std::optional<Revolved> body = revolved(solid, ride);

    if (body)
        return carried_revolved(*body, ride, tolerance);

    const std::optional<Mill> tool = mill(solid, ride);

    if (tool)
        return carried_mill(*tool, ride, tolerance);

    const std::optional<Ring> wheel = ring(solid, ride);

    if (wheel)
        return carried_ring(*wheel, ride, tolerance);

    throw std::runtime_error(
        "A solid carried along a path is swept where it is a convex prism standing "
            "on the path's plane, a solid of revolution about an upright axis, a bull-nose mill "
            "leaning the way it goes, or a ring standing across the path"
    );
}

/// What a convex solid with flat faces sweeps under a motion.
BRep drive(
    const BRep& solid,
    const std::function<Xform(double)>& motion,
    double from,
    double to,
    double tolerance
) {

    require(
        solid.is_solid() && to > from,
        "A sweep of a solid needs a solid and a span of its motion"
    );
    const std::optional<Polytope> p = polytope(solid);
    require(
        p.has_value(),
        "A solid driven by a motion is swept where it is convex and its faces are flat"
    );
    const std::optional<BRep> simple = driven_simply({*p, motion, from, to, tolerance});

    if (simple)
        return *simple;

    return driven_general(
        *p,
        motion,
        from,
        to,
        tolerance
    );
}

}

namespace laika_cpp::brep_sweep {

BRep carry(
    const BRep& solid,
    const Curve& path,
    const Vector& up,
    double tolerance
) {
    return frame_impl::carry(
        solid,
        path,
        up,
        tolerance
    );
}

BRep drive(
    const BRep& solid,
    const std::function<Xform(double)>& motion,
    double from,
    double to,
    double tolerance
) {
    return frame_impl::drive(
        solid,
        motion,
        from,
        to,
        tolerance
    );
}

}
