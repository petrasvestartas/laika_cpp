#include "intersection_sweep.h"
#include "curve_intersection.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <numbers>

namespace laika_cpp::intersection_sweep {
namespace {

constexpr double TURN = 2.0 * std::numbers::pi;
constexpr double ANGULAR = 1e-12;
constexpr double INFINITE = std::numeric_limits<double>::infinity();

// ═══════════════════════════════════════════════════════════════════════════
// Polynomials
// ═══════════════════════════════════════════════════════════════════════════
/// Return the product of two polynomials, coefficients from the constant up.
std::vector<double> times(const std::vector<double>& a, const std::vector<double>& b) {

    std::vector<double> c(a.size() + b.size() - 1, 0.0);

    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < b.size(); ++j)
            c[i + j] += a[i] * b[j];

    return c;
}

/// Return the polynomial a + k b.
std::vector<double> plus(std::vector<double> a, const std::vector<double>& b, double k) {

    a.resize(std::max(a.size(), b.size()), 0.0);

    for (size_t i = 0; i < b.size(); ++i)
        a[i] += k * b[i];

    return a;
}

/// Return the value of a polynomial at x.
double horner(const std::vector<double>& c, double x) {

    double v = 0.0;

    for (size_t i = c.size(); i-- > 0;)
        v = v * x + c[i];

    return v;
}

/// Return the root of a polynomial between two parameters where it changes sign, by bisection.
double bisected_root(const std::vector<double>& c, double from, double to) {

    double f = horner(c, from);

    for (int i = 0; i < 200 && f != 0.0; ++i) {
        if (to - from <= 1e-16 * (1.0 + std::abs(from)))
            break;

        const double mid = 0.5 * (from + to);
        const double fm = horner(c, mid);

        if (fm * f > 0.0) {
            from = mid;
            f = fm;
        } else {
            to = mid;
        }
    }

    if (f == 0.0)
        return from;

    return 0.5 * (from + to);
}

/// Drop the leading coefficients that vanish beside the largest.
void drop_vanishing(std::vector<double>& c) {

    double top = 0.0;

    for (double value : c)
        top = std::max(top, std::abs(value));

    while (c.size() > 1 && std::abs(c.back()) <= 1e-13 * top)
        c.pop_back();
}

/// Return the real roots in [lo, hi], each between two roots of the derivative, given in turns.
std::vector<double> real_roots(
    std::vector<double> c,
    double lo,
    double hi,
    std::vector<double>* turns
) {

    drop_vanishing(c);

    if (c.size() < 2)
        return {};

    double reach = 0.0;

    for (size_t i = 0; i + 1 < c.size(); ++i)
        reach = std::max(reach, std::abs(c[i] / c.back()));

    lo = std::max(lo, -1.0 - reach);
    hi = std::min(hi, 1.0 + reach);
    std::vector<double> derivative;

    for (size_t i = 1; i < c.size(); ++i)
        derivative.push_back(i * c[i]);

    std::vector<double> stops = real_roots(
        derivative,
        lo,
        hi,
        nullptr
    );

    if (turns)
        *turns = stops;

    stops.insert(stops.begin(), lo);
    stops.push_back(hi);
    std::vector<double> found;

    for (size_t i = 0; i + 1 < stops.size(); ++i) {
        const double from = stops[i];
        const double to = stops[i + 1];

        if (horner(c, from) * horner(c, to) > 0.0 || !(to > from))
            continue;

        const double root = bisected_root(c, from, to);

        if (found.empty() || root - found.back() > 1e-14 * (1.0 + std::abs(root)))
            found.push_back(root);
    }

    return found;
}

// ═══════════════════════════════════════════════════════════════════════════
// Plane curves
// ═══════════════════════════════════════════════════════════════════════════
/// Return the unit vector along v, or v where it has no length.
xyz unit(const xyz& v) {

    const double l = v.length();

    if (l > 0.0)
        return v / l;

    return v;
}

/// Return the cross product of two vectors of the plane.
double cross(const Vector& a, const Vector& b) {
    return a[0] * b[1] - a[1] * b[0];
}

/// Bring a meeting point onto both curves by Newton and judge whether they touch there.
Hit2d settled(
    const Curve2d& a,
    const Curve2d& b,
    double ta,
    double tb,
    bool tangent
) {

    for (int i = 0; i < 4 && !tangent; ++i) {
        const std::vector<Vector> pa = a.evaluate(ta, 1);
        const std::vector<Vector> pb = b.evaluate(tb, 1);
        const Vector gap = pb[0] - pa[0];
        const double det = cross(pa[1], pb[1]);

        if (!(std::abs(det) > 1e-9 * pa[1].magnitude() * pb[1].magnitude()))
            break;

        ta += cross(gap, pb[1]) / det;
        tb += cross(gap, pa[1]) / det;
    }

    const Vector da = a.evaluate(ta, 1)[1];
    const Vector db = b.evaluate(tb, 1)[1];
    const Point pa = a.point_at(ta);
    const Point pb = b.point_at(tb);
    const bool along = std::abs(cross(da, db)) <= 1e-6 * da.magnitude() * db.magnitude();

    return {
        Point(0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1]), 0),
        Curve::wrapped(ta, a.domain().first, a.period()),
        Curve::wrapped(tb, b.domain().first, b.period()),
        tangent || along
    };
}

/// Return the parameter of an open analytic curve beside a point given from its origin.
double parameter_beside(const Curve2d& c, const Vector& d) {

    if (c.kind() == Curve::Kind::Line)
        return d.dot(c.x());

    if (c.kind() == Curve::Kind::Parabola)
        return d.dot(c.y());

    return std::asinh(d.dot(c.y()) / c.minor());
}

/// Return the stretch of a curve that can meet another: a whole turn, or that beside its CVs.
NurbsCurve beside(const Curve2d& c, const NurbsCurve& other) {

    if (c.kind() == Curve::Kind::Nurbs)
        return c.nurbs();

    Curve piece = c;

    if (c.period() > 0.0) {
        piece.set_domain(c.domain().first, c.domain().first + TURN);
        return piece.nurbs();
    }

    double lo = INFINITE;
    double hi = -INFINITE;

    for (int i = 0; i < other.cv_count(); ++i) {
        const double t = parameter_beside(c, other.get_cv(i) - c.origin());
        lo = std::min(lo, t);
        hi = std::max(hi, t);
    }

    piece.set_domain(lo - 1e-3 * (hi - lo) - 1e-9, hi + 1e-3 * (hi - lo) + 1e-9);

    return piece.nurbs();
}

/// Return the parameter of a numeric hit on a curve, by projection on an analytic one.
double hit_parameter(const Curve2d& c, const Point& point, double t) {

    if (c.kind() == Curve::Kind::Nurbs)
        return t;

    return c.closest_parameter(point);
}

/// Intersect two curves of one plane as NURBS curves.
Result2d numeric(const Curve2d& a, const Curve2d& b, double tol) {

    Result2d r;

    if (!a.nurbs().is_valid() || !b.nurbs().is_valid())
        return r;

    const NurbsCurve na = beside(a, b.nurbs());
    const NurbsCurve nb = beside(b, a.nurbs());
    const curve_intersection::Result met = curve_intersection::intersect(na, nb, tol);
    r.done = met.complete;
    r.coincident = !met.overlaps.empty();

    for (const curve_intersection::Hit& hit : met.points)
        r.points.push_back(settled(
            a,
            b,
            hit_parameter(a, hit.point, hit.a),
            hit_parameter(b, hit.point, hit.b),
            hit.tangent
        ));

    return r;
}

// ═══════════════════════════════════════════════════════════════════════════
// Analytic plane curves
// ═══════════════════════════════════════════════════════════════════════════
/// Meeting of an analytic curve with another.
struct Meeting {
    double t = 0.0; // Parameter on the curve.
    bool tangent = false; // Whether they only touch.

    /// Return whether this meeting comes before another, crossings before touches.
    bool operator<(const Meeting& other) const {

        if (t < other.t)
            return true;

        if (other.t < t)
            return false;

        return !tangent && other.tangent;
    }
};

/// Rational form (x p1 + y p2) / q of an analytic curve in w over one chart.
struct RationalForm {
    Vector x; // First vector of the curve.
    Vector y; // Second vector of the curve.
    std::vector<double> p1{0, 1}; // Numerator along x.
    std::vector<double> p2{0}; // Numerator along y.
    std::vector<double> q{1}; // Denominator.
    double lo = -INFINITE; // Smallest w.
    double hi = INFINITE; // Largest w.
    double chart = 0.0; // Parameter of a closed curve at w = 0.
    Curve::Kind kind = Curve::Kind::Line; // Kind of the curve.

    /// Construct the form of a curve about the parameter chart.
    RationalForm(const Curve2d& b, double at) : x(b.x()), y(b.y()), chart(at), kind(b.kind()) {

        double flip = 1.0;

        if (chart > 0.0)
            flip = -1.0;

        if (kind == Curve::Kind::Parabola) {
            x *= 1.0 / (4.0 * b.radius());
            p1 = {0, 0, 1};
            p2 = {0, 1};
        } else if (kind == Curve::Kind::Hyperbola) {
            x *= b.radius();
            y *= b.minor();
            p1 = {0.5, 0, 0.5};
            p2 = {-0.5, 0, 0.5};
            q = {0, 1};
            lo = 0.0;
        } else if (b.period() > 0.0) {
            x *= flip * b.radius();
            y *= flip * b.minor();
            p1 = {1, 0, -1};
            p2 = {0, 2};
            q = {1, 0, 1};
            lo = -1.0 - 1e-9;
            hi = 1.0 + 1e-9;
        }
    }

    /// Return the numerator of the coordinate along an axis, d the curve's origin.
    std::vector<double> coordinate(const Vector& d, const Vector& axis) const {

        const std::vector<double> shifted = times(q, {d.dot(axis)});

        return plus(plus(shifted, p1, x.dot(axis)), p2, y.dot(axis));
    }

    /// Return whether the curve has a point at w.
    bool holds(double w) const {
        return w > 0.0 || kind != Curve::Kind::Hyperbola;
    }

    /// Return the parameter of the curve at w.
    double parameter(double w) const {

        if (kind == Curve::Kind::Circle || kind == Curve::Kind::Ellipse)
            return 2.0 * std::atan(w) + chart;

        if (kind == Curve::Kind::Hyperbola)
            return std::log(w);

        return w;
    }
};

/// Return the equation of analytic curve a along the rational form of a curve with origin o.
std::vector<double> equation_along(const Curve2d& a, const RationalForm& form, const Point& o) {

    const Vector d = o - a.origin();
    const Vector ax = a.x();
    Vector ay = a.y();

    if (a.kind() == Curve::Kind::Line)
        ay = Vector(-ax[1], ax[0], 0);

    const std::vector<double> xi = form.coordinate(d, ax);
    const std::vector<double> eta = form.coordinate(d, ay);

    if (a.kind() == Curve::Kind::Line)
        return eta;

    if (a.kind() == Curve::Kind::Parabola)
        return plus(times(eta, eta), times(xi, form.q), -4.0 * a.radius());

    const double ra = a.radius() * a.radius();
    const double rb = a.minor() * a.minor();
    double ratio = ra / rb;

    if (a.kind() == Curve::Kind::Hyperbola)
        ratio = -ra / rb;

    const std::vector<double> squares = plus(times(xi, xi), times(eta, eta), ratio);

    return plus(squares, times(form.q, form.q), -ra);
}

/// Intersection of two analytic curves by the equation of one along the other.
struct AnalyticPair {
    const Curve2d& a; // Curve whose equation is solved.
    const Curve2d& b; // Curve whose rational form is put into it.
    double tol; // Tolerance of a meeting.
    std::vector<Meeting> found{}; // Meetings on b.

    /// Return the distance of b's point at t from a.
    double gap(double t) const {

        const Point p = b.point_at(t);

        return a.closest_point(p).distance(p);
    }

    /// Return the distance between b's points at two parameters.
    double apart(double s, double t) const {
        return b.point_at(s).distance(b.point_at(t));
    }

    /// Return whether b runs along a.
    bool is_coincident() const {

        const std::pair<double, double> domain = b.domain();

        for (int i = 0; i <= 8; ++i) {
            const double t = domain.first + (domain.second - domain.first) * i / 8;

            if (!(gap(t) <= tol))
                return false;
        }

        return true;
    }

    /// Add the meetings at values of w that lie within tolerance of a.
    void add_meetings(const RationalForm& form, const std::vector<double>& values, bool tangent) {

        for (double w : values) {
            if (!form.holds(w))
                continue;

            const double t = form.parameter(w);

            if (gap(t) <= tol)
                found.push_back({t, tangent});
        }
    }

    /// Find the crossings and touches on every chart of b, in order.
    void find_meetings() {

        for (double chart : {0.0, std::numbers::pi}) {
            if (chart > 0.0 && !(b.period() > 0.0))
                break;

            const RationalForm form(b, chart);
            const std::vector<double> f = equation_along(a, form, b.origin());
            std::vector<double> turns;
            const std::vector<double> roots = real_roots(
                f,
                form.lo,
                form.hi,
                &turns
            );
            add_meetings(form, roots, false);
            add_meetings(form, turns, true);
        }

        std::sort(found.begin(), found.end());
    }

    /// Merge two crossings into a touch where b stays within tolerance of a between them.
    void merge_crossings() {

        size_t i = 0;

        while (i + 1 < found.size()) {
            const Meeting& first = found[i];
            const Meeting& second = found[i + 1];
            const double middle = 0.5 * (first.t + second.t);
            const bool crossings = !first.tangent && !second.tangent;

            if (!crossings || gap(middle) > tol || apart(first.t, second.t) > std::sqrt(tol)) {
                ++i;
                continue;
            }

            found[i] = {middle, true};
            found.erase(found.begin() + static_cast<std::ptrdiff_t>(i) + 1);
        }
    }

    /// Return whether a meeting is one of those kept.
    bool is_kept(const std::vector<Meeting>& kept, const Meeting& meeting) const {

        for (const Meeting& other : kept) {
            double slack = tol;

            if (meeting.tangent || other.tangent)
                slack = std::sqrt(tol);

            if (apart(other.t, meeting.t) <= slack)
                return true;
        }

        return false;
    }

    /// Return the meetings in order, a touch beside a crossing left out.
    std::vector<Meeting> distinct_meetings() const {

        std::vector<Meeting> kept;

        for (bool tangent : {false, true})
            for (const Meeting& meeting : found)
                if (meeting.tangent == tangent && !is_kept(kept, meeting))
                    kept.push_back(meeting);

        std::sort(kept.begin(), kept.end());

        return kept;
    }
};

/// Intersect two analytic curves of one plane in closed form.
Result2d analytic(const Curve2d& a, const Curve2d& b, double tol) {

    AnalyticPair pair{a, b, tol};
    Result2d r;
    r.done = true;
    r.coincident = pair.is_coincident();

    if (r.coincident)
        return r;

    pair.find_meetings();
    pair.merge_crossings();

    for (const Meeting& meeting : pair.distinct_meetings())
        r.points.push_back(settled(
            a,
            b,
            a.closest_parameter(b.point_at(meeting.t)),
            meeting.t,
            meeting.tangent
        ));

    return r;
}

// ═══════════════════════════════════════════════════════════════════════════
// Affine images
// ═══════════════════════════════════════════════════════════════════════════
/// Affine map of space onto the coordinates of a plane, along a direction.
struct Map {
    xyz o; // Origin of the plane.
    xyz e1; // First unit axis of the plane.
    xyz e2; // Second unit axis of the plane.
    xyz along; // Direction points slide along.

    /// Return the image of a vector.
    xyz vector(const xyz& v) const {

        const xyz n = e1.cross(e2);
        const xyz w = v - along * (v.dot(n) / along.dot(n));

        return {w.dot(e1), w.dot(e2), 0.0};
    }
};

/// Image of a curve under an affine map, a curve of its own kind.
struct Image {
    Curve2d curve; // Image in the plane's coordinates.
    double scale = 1.0; // Image parameter per parameter of the given curve.
    double shift = 0.0; // Parameter of the given curve at image parameter zero.

    /// Return the parameter of the given curve at an image parameter.
    double source(double t) const {
        return shift + t / scale;
    }
};

/// Map the image of a NURBS curve, false where the curve is not valid.
bool nurbs_image(const Curve& c, const Map& map, Image& out) {

    NurbsCurve n = c.nurbs();

    if (!n.is_valid())
        return false;

    for (int i = 0; i < n.cv_count(); ++i) {
        const xyz p = map.vector(xyz(c.nurbs().get_cv(i)) - map.o);
        double w = 1.0;

        if (n.is_rational())
            w = n.weight(i);

        n.set_cv_4d(
            i,
            p.x * w,
            p.y * w,
            0.0,
            w
        );
    }

    out = {Curve2d(n), 1.0, 0.0};

    return true;
}

/// Map a parabola about the parameter where its speed is square to its axis.
bool parabola_image(
    const Curve& c,
    const Point& o,
    const xyz& x,
    const xyz& b,
    Image& out
) {

    const std::pair<double, double> domain = c.domain();
    const xyz a = x / (4.0 * c.radius());
    const double shift = -a.dot(b) / (2.0 * a.dot(a));
    const xyz along = b + a * (2.0 * shift);
    const double s = along.length();

    if (!(a.length() > ANGULAR) || !(s > ANGULAR))
        return false;

    const Curve image = Curve::parabola(
        o + Vector(a * (shift * shift) + b * shift),
        Vector(a),
        Vector(along),
        s * s / (4.0 * a.length()),
        s * (domain.first - shift),
        s * (domain.second - shift)
    );
    out = {Curve2d(image), s, shift};

    return true;
}

/// Map a hyperbola with vectors a and b, turned until they are square.
Image hyperbola_image(
    const Curve& c,
    const Point& o,
    const xyz& a,
    const xyz& b
) {

    const std::pair<double, double> domain = c.domain();
    const double shift = 0.5 * std::atanh(-2.0 * a.dot(b) / (a.dot(a) + b.dot(b)));
    const xyz x = a * std::cosh(shift) + b * std::sinh(shift);
    const xyz y = a * std::sinh(shift) + b * std::cosh(shift);
    const Curve image = Curve::hyperbola(
        o,
        Vector(x),
        Vector(y),
        x.length(),
        y.length(),
        domain.first - shift,
        domain.second - shift
    );

    return {Curve2d(image), 1.0, shift};
}

/// Map a circle or ellipse with vectors a and b, turned to its axes, the longer first.
Image ellipse_image(
    const Curve& c,
    const Point& o,
    const xyz& a,
    const xyz& b
) {

    const std::pair<double, double> domain = c.domain();
    const double aa = a.dot(a);
    const double bb = b.dot(b);

    if (std::abs(a.dot(b)) <= 1e-14 * aa && std::abs(aa - bb) <= 1e-14 * aa) {
        const Curve circle = Curve::circle(
            o,
            Vector(a),
            Vector(b),
            a.length(),
            domain.first,
            domain.second
        );
        return {Curve2d(circle), 1.0, 0.0};
    }

    const double shift = 0.5 * std::atan2(2.0 * a.dot(b), aa - bb);
    const xyz x = a * std::cos(shift) + b * std::sin(shift);
    const xyz y = b * std::cos(shift) - a * std::sin(shift);
    const Curve ellipse = Curve::ellipse(
        o,
        Vector(x),
        Vector(y),
        x.length(),
        y.length(),
        domain.first - shift,
        domain.second - shift
    );

    return {Curve2d(ellipse), 1.0, shift};
}

/// Map the image of a curve, false where it collapses.
bool image(const Curve& c, const Map& map, Image& out) {

    if (c.kind() == Curve::Kind::Nurbs)
        return nurbs_image(c, map, out);

    const Point o(map.vector(xyz(c.origin()) - map.o));
    const xyz x = map.vector(xyz(c.x()));
    const xyz y = map.vector(xyz(c.y()));

    if (c.kind() == Curve::Kind::Line) {
        const std::pair<double, double> domain = c.domain();
        const double s = x.length();
        const Curve line = Curve::line(
            o,
            Vector(x),
            s * domain.first,
            s * domain.second
        );
        out = {Curve2d(line), s, 0.0};
        return s > ANGULAR;
    }

    if (c.kind() == Curve::Kind::Parabola)
        return parabola_image(
            c,
            o,
            x,
            y,
            out
        );

    const xyz a = x * c.radius();
    const xyz b = y * c.minor();

    if (!(std::abs(a.cross(b).z) > ANGULAR * (a.dot(a) + b.dot(b))))
        return false;

    if (c.kind() == Curve::Kind::Hyperbola)
        out = hyperbola_image(
            c,
            o,
            a,
            b
        );
    else
        out = ellipse_image(
            c,
            o,
            a,
            b
        );

    return true;
}

/// Return the map onto a plane surface along its normal.
Map onto(const Surface& plane) {

    const xyz x(plane.x());
    const xyz y(plane.y());

    return {xyz(plane.origin()), x, y, x.cross(y)};
}

/// Return a NURBS curve of a plane's coordinates in space.
Curve lifted_nurbs(const Curve2d& c, const Map& map) {

    NurbsCurve n = c.nurbs();

    for (int i = 0; i < n.cv_count(); ++i) {
        const xyz v(c.nurbs().get_cv(i));
        const xyz p = map.o + (map.e1 * v.x + map.e2 * v.y);
        double w = 1.0;

        if (n.is_rational())
            w = n.weight(i);

        n.set_cv_4d(
            i,
            p.x * w,
            p.y * w,
            p.z * w,
            w
        );
    }

    return Curve(n);
}

/// Return a curve of a plane's coordinates in space, of the same kind and parameter.
Curve lifted(const Curve2d& c, const Map& map) {

    if (c.kind() == Curve::Kind::Nurbs)
        return lifted_nurbs(c, map);

    const std::pair<double, double> domain = c.domain();
    const xyz co(c.origin());
    const xyz cx(c.x());
    const xyz cy(c.y());
    const Point origin(map.o + (map.e1 * co.x + map.e2 * co.y));
    const Vector x(map.e1 * cx.x + map.e2 * cx.y);
    const Vector y(map.e1 * cy.x + map.e2 * cy.y);

    if (c.kind() == Curve::Kind::Line)
        return Curve::line(
            origin,
            x,
            domain.first,
            domain.second
        );

    if (c.kind() == Curve::Kind::Circle)
        return Curve::circle(
            origin,
            x,
            y,
            c.radius(),
            domain.first,
            domain.second
        );

    if (c.kind() == Curve::Kind::Parabola)
        return Curve::parabola(
            origin,
            x,
            y,
            c.radius(),
            domain.first,
            domain.second
        );

    if (c.kind() == Curve::Kind::Hyperbola)
        return Curve::hyperbola(
            origin,
            x,
            y,
            c.radius(),
            c.minor(),
            domain.first,
            domain.second
        );

    return Curve::ellipse(
        origin,
        x,
        y,
        c.radius(),
        c.minor(),
        domain.first,
        domain.second
    );
}

// ═══════════════════════════════════════════════════════════════════════════
// Pcurves
// ═══════════════════════════════════════════════════════════════════════════
/// Return the number of control points of a NURBS curve, zero of any other.
int freeform_count(const Curve& c) {

    if (c.kind() == Curve::Kind::Nurbs)
        return c.nurbs().cv_count();

    return 0;
}

/// Return the largest sampled distance of the surface point under a pcurve from the section.
double deviation(const Curve& curve, const Curve2d& on, const Surface& surface) {

    const std::pair<double, double> domain = curve.domain();
    const int n = 16 * std::max({8, freeform_count(curve), freeform_count(on)});
    double worst = 0.0;

    for (int i = 0; i <= n; ++i) {
        const double t = domain.first + (domain.second - domain.first) * i / n;
        const Point uv = on.point_at(t);
        const Point p = surface.point_at(uv[0], uv[1]);
        worst = std::max(worst, p.distance(curve.point_at(t)));
    }

    return worst;
}

/// Return the straight pcurve from p0 at t0 to p1 at t1, a line where it runs at unit speed.
Curve2d straight(
    const std::array<double, 2>& p0,
    const std::array<double, 2>& p1,
    double t0,
    double t1
) {

    const double dx = (p1[0] - p0[0]) / (t1 - t0);
    const double dy = (p1[1] - p0[1]) / (t1 - t0);

    if (std::abs(std::hypot(dx, dy) - 1.0) <= 1e-12)
        return Curve2d(Curve::line(
            Point(p0[0] - t0 * dx, p0[1] - t0 * dy, 0),
            Vector(dx, dy, 0),
            t0,
            t1
        ));

    const std::vector<Point> ends{Point(p0[0], p0[1], 0), Point(p1[0], p1[1], 0)};
    NurbsCurve n = NurbsCurve::create(false, 1, ends);
    n.set_domain(t0, t1);

    return Curve2d(n);
}

/// Return the pcurve interpolated through uv, refined until its surface points lie on the section.
Curve2d fitted(
    const Curve& curve,
    const Surface& surface,
    const std::function<std::array<double, 2>(double)>& uv,
    double tol
) {

    const std::pair<double, double> domain = curve.domain();
    const int first = std::max(32, 2 * freeform_count(curve));
    std::vector<double> t;

    for (int i = 0; i <= first; ++i)
        t.push_back(domain.first + (domain.second - domain.first) * i / first);

    NurbsCurve fit;

    for (int round = 0; round < 30; ++round) {
        std::vector<Point> points;

        for (double v : t) {
            const std::array<double, 2> p = uv(v);
            points.push_back(Point(p[0], p[1], 0));
        }

        fit = NurbsCurve::create_interpolated(points, t);
        std::vector<double> more{t.front()};

        for (size_t i = 1; i < t.size(); ++i) {
            const double middle = 0.5 * (t[i - 1] + t[i]);
            const Point p = fit.point_at(middle);
            const Point on = surface.point_at(p[0], p[1]);

            if (on.distance(curve.point_at(middle)) > 0.01 * tol)
                more.push_back(middle);

            more.push_back(t[i]);
        }

        if (more.size() == t.size() || more.size() > 8000)
            break;

        t = std::move(more);
    }

    return Curve2d(fit);
}

/// Append a section with the measured deviations of its pcurves.
void add_section(
    intersection_analytic::Result& r,
    const Surface& a,
    const Surface& b,
    intersection_analytic::Section section
) {
    section.deviation_a = deviation(section.curve, section.on_a, a);
    section.deviation_b = deviation(section.curve, section.on_b, b);
    r.curves.push_back(std::move(section));
}

// ═══════════════════════════════════════════════════════════════════════════
// Surfaces about an axis
// ═══════════════════════════════════════════════════════════════════════════
/// Axis through a point.
struct Axis {
    xyz o; // Point of the axis.
    xyz z; // Unit direction of the axis.
};

/// Meridian of a surface about an axis, in distance across and height along it.
struct Meridian {
    Image image; // Meridian curve with the surface's parameter along it.
    bool aligned = false; // Whether the surface's own axis is parallel.
    xyz toward{0, 0, 0}; // Direction of a revolution's profile from the axis.
};

/// Circle about a common axis where two surfaces meet.
struct Ring {
    double height = 0.0; // Height along the axis.
    double radius = 0.0; // Radius of the circle.
    double va = 0.0; // Parameter along the first surface's meridian.
    double vb = 0.0; // Parameter along the second surface's meridian.
    bool tangent = false; // Whether the surfaces touch.

    /// Return whether this ring lies below another.
    bool operator<(const Ring& other) const {
        return height < other.height;
    }
};

/// Return the meridian of a plane, cylinder, cone, sphere or torus at a height on the axis.
Curve elementary_meridian(const Surface& s, double height, double sense) {

    const std::pair<double, double> v = s.domain(1);
    const Vector x(1, 0, 0);
    const Vector y(0, sense, 0);
    const Point on(0, height, 0);
    const Point beside(s.radius(), height, 0);

    if (s.kind() == Surface::Kind::Plane)
        return Curve::line(
            on,
            x,
            -1.0,
            1.0
        );

    if (s.kind() == Surface::Kind::Cylinder)
        return Curve::line(
            beside,
            y,
            v.first,
            v.second
        );

    if (s.kind() == Surface::Kind::Cone)
        return Curve::line(
            beside,
            x * std::sin(s.minor()) + y * std::cos(s.minor()),
            v.first,
            v.second
        );

    if (s.kind() == Surface::Kind::Sphere)
        return Curve::circle(
            on,
            x,
            y,
            s.radius(),
            v.first,
            v.second
        );

    return Curve::circle(
        beside,
        x,
        y,
        s.minor(),
        v.first,
        v.second
    );
}

/// Find the profile of a revolution in its plane, false where it lies in no plane of the axis.
bool profile_meridian(
    const Surface& s,
    const Axis& axis,
    double tol,
    Meridian& out
) {

    const Curve profile = s.profile();
    const NurbsCurve& n = profile.nurbs();
    xyz far{0, 0, 0};

    for (int i = 0; i < n.cv_count(); ++i) {
        const xyz q = xyz(n.get_cv(i)) - axis.o;
        const xyz across = q - axis.z * q.dot(axis.z);

        if (across.length() > far.length())
            far = across;
    }

    if (!(far.length() > tol))
        return false;

    const xyz e = unit(far);
    const xyz normal = axis.z.cross(e);

    for (int i = 0; i < n.cv_count(); ++i)
        if (std::abs((xyz(n.get_cv(i)) - axis.o).dot(normal)) > tol)
            return false;

    out.toward = e;

    return image(profile, {axis.o, e, axis.z, normal}, out.image);
}

/// Find the meridian of a surface about an axis, false where it does not turn about it.
bool find_meridian(
    const Surface& s,
    const Axis& axis,
    double tol,
    Meridian& out
) {

    const xyz sz(s.z());
    const xyz d = xyz(s.origin()) - axis.o;
    const double height = d.dot(axis.z);
    const bool parallel = sz.cross(axis.z).length() <= ANGULAR;
    const bool centered = (d - axis.z * height).length() <= tol;
    const bool plane = s.kind() == Surface::Kind::Plane;
    out.aligned = parallel && !plane;

    if ((!parallel && s.kind() != Surface::Kind::Sphere) || (!centered && !plane))
        return false;

    if (s.kind() == Surface::Kind::Revolution)
        return profile_meridian(
            s,
            axis,
            tol,
            out
        );

    if (s.kind() == Surface::Kind::Nurbs || s.kind() == Surface::Kind::Extrusion)
        return false;

    double sense = 1.0;

    if (sz.dot(axis.z) < 0.0)
        sense = -1.0;

    out.image = {Curve2d(elementary_meridian(s, height, sense)), 1.0, 0.0};

    return true;
}

/// Return the angle of a point about a surface's axis.
double angle_about(const Surface& s, const Point& p) {

    const xyz d = xyz(p) - xyz(s.origin());

    return std::atan2(d.dot(xyz(s.y())), d.dot(xyz(s.x())));
}

/// Return an angle moved by whole turns to nearest another.
double angle_near(double angle, double other) {
    return angle + TURN * std::round((other - angle) / TURN);
}

/// Parameters of a circle on a sphere of another axis, its angle followed from node to node.
struct SphereParameters {
    const Surface& sphere; // Sphere the circle lies on.
    const Curve& circle; // Circle over a whole turn.
    std::vector<double> nodes{}; // Angle at equal steps round the circle.

    /// Follow the angle round, false where the circle runs over a pole.
    bool find_nodes(double tol) {

        const int n = 256;

        for (int i = 0; i <= n; ++i) {
            const Point p = circle.point_at(TURN * i / n);
            const double height = (xyz(p) - xyz(sphere.origin())).dot(xyz(sphere.z()));

            if (std::abs(std::abs(height) - sphere.radius()) <= tol)
                return false;

            const double angle = angle_about(sphere, p);

            if (i == 0)
                nodes.push_back(Curve::wrapped(angle, sphere.domain(0).first, TURN));
            else
                nodes.push_back(angle_near(angle, nodes.back()));
        }

        return true;
    }

    /// Return the sphere's parameters under the circle at t.
    std::array<double, 2> operator()(double t) const {

        const int n = static_cast<int>(nodes.size()) - 1;
        const Point p = circle.point_at(t);
        const int node = std::clamp(static_cast<int>(std::round(t / TURN * n)), 0, n);
        const double u = angle_near(angle_about(sphere, p), nodes[node]);

        return {u, sphere.closest_parameters(p).second};
    }
};

/// Find the pcurve of a circle about a surface's meridian at v, false where it has none.
bool ring_pcurve(
    const Surface& s,
    const Curve& circle,
    double v,
    bool aligned,
    double tol,
    Curve2d& out
) {

    if (s.kind() == Surface::Kind::Plane) {
        Image flat;

        if (!image(circle, onto(s), flat))
            return false;

        out = flat.curve;
        return true;
    }

    if (aligned) {
        const double start = angle_about(s, circle.point_at(0.0));
        const double zero = angle_about(s, s.point_at(0.0, v));
        const double u = Curve::wrapped(start - zero, s.domain(0).first, TURN);
        const Vector along = circle.evaluate(0.0, 1)[1];
        double sense = 1.0;

        if (along.dot(s.evaluate(u, v, 1)[2]) < 0.0)
            sense = -1.0;

        out = Curve2d(Curve::line(
            Point(u, v, 0),
            Vector(sense, 0, 0),
            0.0,
            TURN
        ));
        return true;
    }

    SphereParameters uv{s, circle};

    if (!uv.find_nodes(tol))
        return false;

    out = fitted(
        circle,
        s,
        uv,
        tol
    );

    return true;
}

/// Two surfaces about one axis and the result their rings are added to.
struct RingPair {
    const Surface& a; // First surface.
    const Surface& b; // Second surface.
    const Axis& axis; // Common axis.
    bool aligned_a = false; // Whether the first surface's axis is parallel.
    bool aligned_b = false; // Whether the second surface's axis is parallel.
    double tol = 0.0; // Tolerance of the sections.
    intersection_analytic::Result& r; // Result of the pair.

    /// Add a ring as a circle or, without a radius, a point, false where it has no pcurve.
    bool add(const Ring& ring) {

        const xyz& z = axis.z;
        const Point center(axis.o + z * ring.height);

        if (ring.radius <= tol) {
            r.points.push_back({
                center,
                0.0,
                a.closest_parameters(center),
                b.closest_parameters(center),
                ring.tangent
            });
            return true;
        }

        const xyz ax(a.x());
        const xyz across = unit(ax - z * ax.dot(z));
        const Curve circle = Curve::circle(
            center,
            Vector(across),
            Vector(z.cross(across)),
            ring.radius
        );
        Curve2d on_a;
        Curve2d on_b;
        const bool first = ring_pcurve(
            a,
            circle,
            ring.va,
            aligned_a,
            tol,
            on_a
        );
        const bool both = first && ring_pcurve(
            b,
            circle,
            ring.vb,
            aligned_b,
            tol,
            on_b
        );

        if (!both)
            return false;

        add_section(
            r,
            a,
            b,
            {.curve = circle, .on_a = on_a, .on_b = on_b, .tangent = ring.tangent}
        );

        return true;
    }
};

/// Return v, on a sphere brought back from past a pole to the near side.
double latitude(const Surface& s, double v) {

    if (s.kind() == Surface::Kind::Sphere)
        return std::atan2(std::sin(v), std::abs(std::cos(v)));

    return v;
}

/// Return how many of a ring's meridian parameters lie inside their domains.
int inside_count(const Surface& a, const Surface& b, const Ring& ring) {

    const std::pair<double, double> va = a.domain(1);
    const std::pair<double, double> vb = b.domain(1);
    int count = 0;

    if (ring.va >= va.first && ring.va <= va.second)
        ++count;

    if (ring.vb >= vb.first && ring.vb <= vb.second)
        ++count;

    return count;
}

/// Add a ring to those found, one met from both sides of the axis kept once.
void merge_ring(
    const Surface& a,
    const Surface& b,
    const Ring& ring,
    double tol,
    std::vector<Ring>& rings
) {

    for (Ring& other : rings) {
        double slack = tol;

        if (other.tangent || ring.tangent)
            slack = std::sqrt(tol);

        if (std::hypot(other.radius - ring.radius, other.height - ring.height) > slack)
            continue;

        if (inside_count(a, b, ring) > inside_count(a, b, other))
            other = ring;

        return;
    }

    rings.push_back(ring);
}

/// Find the rings where one meridian meets the other or its mirror image.
bool find_rings(
    const RingPair& pair,
    const Image& ia,
    const Image& ib,
    std::vector<Ring>& rings
) {

    const Curve mirrored = ib.curve.transformed(Xform::scale_xyz(-1.0, 1.0, 1.0));

    for (const Curve2d& other : {ib.curve, Curve2d(mirrored)}) {
        const Result2d met = curve_curve(ia.curve, other, pair.tol);

        if (!met.done || met.coincident)
            return false;

        for (const Hit2d& hit : met.points) {
            const Ring ring{
                hit.point[1],
                std::abs(hit.point[0]),
                latitude(pair.a, ia.source(hit.a)),
                latitude(pair.b, ib.source(hit.b)),
                hit.tangent
            };
            merge_ring(
                pair.a,
                pair.b,
                ring,
                pair.tol,
                rings
            );
        }
    }

    std::sort(rings.begin(), rings.end());

    return true;
}

/// Intersect two surfaces about one axis in circles, where their meridians meet.
bool coaxial(
    const Surface& a,
    const Surface& b,
    const Axis& axis,
    double tol,
    intersection_analytic::Result& r
) {

    Meridian ma;
    Meridian mb;
    const bool first = find_meridian(
        a,
        axis,
        tol,
        ma
    );
    const bool both = first && find_meridian(
        b,
        axis,
        tol,
        mb
    );

    if (!both)
        return false;

    RingPair pair{
        a,
        b,
        axis,
        ma.aligned,
        mb.aligned,
        tol,
        r
    };
    std::vector<Ring> rings;
    const bool found = find_rings(
        pair,
        ma.image,
        mb.image,
        rings
    );

    if (!found)
        return false;

    for (const Ring& ring : rings)
        if (!pair.add(ring))
            return false;

    return true;
}

/// Cut a revolution of any profile by a plane across its axis, in circles.
bool across_axis(
    const Surface& a,
    const Surface& plane,
    const Axis& axis,
    double tol,
    intersection_analytic::Result& r
) {

    const Curve profile = a.profile();
    const double height = (xyz(plane.origin()) - axis.o).dot(axis.z);
    const Map along_y{axis.o, xyz(a.x()), axis.z, xyz(a.y())};
    const Map along_x{axis.o, xyz(a.y()), axis.z, xyz(a.x())};
    Image side;

    if (!image(profile, along_y, side) && !image(profile, along_x, side))
        return false;

    const Curve level = Curve::line(
        Point(0, height, 0),
        Vector(1, 0, 0),
        -1.0,
        1.0
    );
    const Result2d met = curve_curve(side.curve, Curve2d(level), tol);

    if (!met.done || met.coincident)
        return false;

    RingPair pair{
        a,
        plane,
        axis,
        true,
        false,
        tol,
        r
    };

    for (const Hit2d& hit : met.points) {
        const double v = side.source(hit.a);
        const xyz q = xyz(profile.point_at(v)) - axis.o;
        const double radius = (q - axis.z * q.dot(axis.z)).length();

        if (!pair.add({height, radius, v, 0.0, hit.tangent}))
            return false;
    }

    return true;
}

/// Return whether a meridian is its own mirror image in the axis.
bool is_mirrored(const Curve2d& meridian, double tol) {

    const std::pair<double, double> domain = meridian.domain();

    for (int i = 0; i <= 8; ++i) {
        const double at = domain.first + (domain.second - domain.first) * i / 8;
        const Point p = meridian.point_at(at);
        const Point q(-p[0], p[1], 0);
        const double t = meridian.closest_parameter(q);

        if (!(meridian.point_at(t).distance(q) <= tol))
            return false;

        if (t < domain.first - 1e-9 || t > domain.second + 1e-9)
            return false;
    }

    return true;
}

/// Cut a revolution by a plane through its axis, in the profile and its mirror image.
bool through_axis(
    const Surface& a,
    const Surface& plane,
    const Axis& axis,
    double tol,
    intersection_analytic::Result& r
) {

    Meridian m;
    const bool found = find_meridian(
        a,
        axis,
        tol,
        m
    );

    if (!found)
        return false;

    const xyz e = unit(axis.z.cross(xyz(plane.z())));
    const xyz ax(a.x());
    const xyz ay(a.y());
    const std::pair<double, double> domain = m.image.curve.domain();
    const double zero = std::atan2(m.toward.dot(ay), m.toward.dot(ax));
    const bool own = is_mirrored(m.image.curve, tol);

    for (double side : {1.0, -1.0}) {
        const Curve section = lifted(m.image.curve, {axis.o, e * side, axis.z, {0, 0, 0}});
        const double angle = std::atan2(e.dot(ay) * side, e.dot(ax) * side);
        const double u = Curve::wrapped(angle - zero, a.domain(0).first, TURN);
        Image flat;

        if (!image(section, onto(plane), flat))
            return false;

        const Curve2d on_a = straight(
            {u, m.image.source(domain.first)},
            {u, m.image.source(domain.second)},
            domain.first,
            domain.second
        );
        add_section(
            r,
            a,
            plane,
            {.curve = section, .on_a = on_a, .on_b = flat.curve}
        );

        if (own)
            break;
    }

    return true;
}

/// Intersect a revolution with a plane through or across its axis or a surface about it.
bool revolution(
    const Surface& a,
    const Surface& b,
    double tol,
    intersection_analytic::Result& r
) {

    const Axis axis{xyz(a.origin()), xyz(a.z())};

    if (b.kind() == Surface::Kind::Plane) {
        const xyz n(b.z());
        const double offset = (axis.o - xyz(b.origin())).dot(n);

        if (std::abs(n.dot(axis.z)) <= ANGULAR && std::abs(offset) <= tol)
            return through_axis(
                a,
                b,
                axis,
                tol,
                r
            );

        Meridian m;
        const bool across = n.cross(axis.z).length() <= ANGULAR;
        const bool planar = across && find_meridian(
            a,
            axis,
            tol,
            m
        );

        if (across && !planar)
            return across_axis(
                a,
                b,
                axis,
                tol,
                r
            );
    }

    return coaxial(
        a,
        b,
        axis,
        tol,
        r
    );
}

// ═══════════════════════════════════════════════════════════════════════════
// Extrusions
// ═══════════════════════════════════════════════════════════════════════════
/// Return a box corner's distance along d, its signs taken from the bits of index.
double corner_along(const AABB& box, int index, const xyz& d) {

    xyz half{-box.hx, -box.hy, -box.hz};

    if ((index & 1) != 0)
        half.x = box.hx;

    if ((index & 2) != 0)
        half.y = box.hy;

    if ((index & 4) != 0)
        half.z = box.hz;

    return xyz{box.cx + half.x, box.cy + half.y, box.cz + half.z}.dot(d);
}

/// Return the parameters where a line along d passes the boxes of both surfaces.
std::pair<double, double> reach(const Surface& a, const Surface& b, const xyz& d) {

    std::pair<double, double> range{-INFINITE, INFINITE};

    for (const Surface* s : {&a, &b}) {
        const AABB box = s->aabb();
        double lo = INFINITE;
        double hi = -INFINITE;

        for (int i = 0; i < 8; ++i) {
            const double t = corner_along(box, i, d);
            lo = std::min(lo, t);
            hi = std::max(hi, t);
        }

        range.first = std::max(range.first, lo);
        range.second = std::min(range.second, hi);
    }

    return range;
}

/// Parameters of an extrusion under its section by a plane.
struct ExtrusionParameters {
    const Curve& profile; // Profile of the extrusion.
    const Curve& section; // Section curve in space.
    const Image& image; // Image of the profile the section was lifted from.
    xyz d; // Unit direction of the extrusion.

    /// Return the extrusion's parameters under the section at t.
    std::array<double, 2> operator()(double t) const {

        const double u = image.source(t);
        const xyz step = xyz(section.point_at(t)) - xyz(profile.point_at(u));

        return {u, step.dot(d)};
    }
};

/// Return whether the parameters run straight from p0 to p1 along the section.
bool is_level(
    const ExtrusionParameters& uv,
    const std::array<double, 2>& p0,
    const std::array<double, 2>& p1
) {

    const std::pair<double, double> domain = uv.section.domain();
    const double slack = 1e-12 * (1.0 + std::abs(p0[1]) + std::abs(p1[1]));

    for (double f : {0.21, 0.5, 0.83}) {
        const double t = domain.first + f * (domain.second - domain.first);

        if (!(std::abs(uv(t)[1] - (p0[1] + f * (p1[1] - p0[1]))) <= slack))
            return false;
    }

    return true;
}

/// Return the pcurve of a plane section on an extrusion, exact on a line or parabola.
Curve2d oblique_pcurve(const Surface& a, const ExtrusionParameters& uv, double tol) {

    const std::pair<double, double> domain = uv.section.domain();
    const std::array<double, 2> p0 = uv(domain.first);
    const std::array<double, 2> p1 = uv(domain.second);

    if (is_level(uv, p0, p1))
        return straight(
            p0,
            p1,
            domain.first,
            domain.second
        );

    if (uv.profile.kind() != Curve::Kind::Parabola)
        return fitted(
            uv.section,
            a,
            uv,
            tol
        );

    const std::array<double, 2> middle = uv(0.5 * (domain.first + domain.second));
    const double u = 2.0 * middle[0] - 0.5 * (p0[0] + p1[0]);
    const double v = 2.0 * middle[1] - 0.5 * (p0[1] + p1[1]);

    return Curve2d(NurbsCurve::create_from_parameters(
        {Point(p0[0], p0[1], 0), Point(u, v, 0), Point(p1[0], p1[1], 0)},
        {1.0, 1.0, 1.0},
        {domain.first, domain.second},
        {3, 3},
        2
    ));
}

/// Cut an extrusion by a plane across its direction, in the image of its profile.
bool oblique(
    const Surface& a,
    const Surface& plane,
    double tol,
    intersection_analytic::Result& r
) {

    const Curve profile = a.profile();
    const xyz d(a.z());
    const Map map{xyz(plane.origin()), xyz(plane.x()), xyz(plane.y()), d};
    Image img;

    if (!image(profile, map, img))
        return false;

    const Curve section = lifted(img.curve, map);
    const ExtrusionParameters uv{profile, section, img, d};
    const Curve2d on_a = oblique_pcurve(a, uv, tol);
    add_section(
        r,
        a,
        plane,
        {.curve = section, .on_a = on_a, .on_b = img.curve}
    );

    return true;
}

/// Find the curve a plane, cylinder or extrusion along the map's direction is seen as.
bool image_along(const Surface& b, const Map& map, Image& out) {

    if (b.kind() == Surface::Kind::Extrusion)
        return image(b.profile(), map, out);

    if (b.kind() == Surface::Kind::Plane) {
        const Curve line = Curve::line(
            b.origin(),
            Vector(map.along.cross(xyz(b.z()))),
            -1.0,
            1.0
        );
        return image(line, map, out);
    }

    if (b.kind() != Surface::Kind::Cylinder)
        return false;

    const Curve circle = Curve::circle(
        b.origin(),
        b.x(),
        b.y(),
        b.radius(),
        b.domain(0).first,
        b.domain(0).second
    );

    return image(circle, map, out);
}

/// Find the pcurve of a line along a plane, cylinder or extrusion, at its parameter ub.
bool line_pcurve(
    const Surface& b,
    const Curve& line,
    double ub,
    Curve2d& out
) {

    if (b.kind() == Surface::Kind::Plane) {
        Image flat;

        if (!image(line, onto(b), flat))
            return false;

        out = flat.curve;
        return true;
    }

    const xyz bz(b.z());
    const xyz q(line.origin());
    double u = ub;
    double v = 0.0;
    double sense = 1.0;

    if (b.kind() == Surface::Kind::Cylinder) {
        u = Curve::wrapped(ub, b.domain(0).first, TURN);
        v = (q - xyz(b.origin())).dot(bz);
    } else {
        v = (q - xyz(b.profile().point_at(ub))).dot(bz);
    }

    if (bz.dot(xyz(line.x())) < 0.0)
        sense = -1.0;

    out = Curve::line(
        Point(u, v, 0),
        Vector(0, sense, 0),
        line.domain().first,
        line.domain().second
    );

    return true;
}

/// Return the pcurve on an extrusion of a line along it, at its parameter u.
Curve2d ruling_pcurve(const Surface& a, const Curve& line, double u) {

    const double v = -xyz(a.profile().point_at(u)).dot(xyz(a.z()));
    const std::pair<double, double> range = line.domain();

    return Curve::line(
        Point(u, v, 0),
        Vector(0, 1, 0),
        range.first,
        range.second
    );
}

/// Intersect an extrusion with a surface along its direction, in lines where their images meet.
bool parallel_lines(
    const Surface& a,
    const Surface& b,
    double tol,
    intersection_analytic::Result& r
) {

    const xyz d(a.z());
    const Map map{{0, 0, 0}, xyz(a.x()), xyz(a.y()), d};
    Image ia;
    Image ib;

    if (!image(a.profile(), map, ia) || !image_along(b, map, ib))
        return false;

    const Result2d met = curve_curve(ia.curve, ib.curve, tol);

    if (!met.done || met.coincident)
        return false;

    const std::pair<double, double> range = reach(a, b, d);

    if (!(range.second > range.first))
        return true;

    for (const Hit2d& hit : met.points) {
        const xyz q = map.e1 * hit.point[0] + map.e2 * hit.point[1];
        const Curve line = Curve::line(
            Point(q),
            Vector(d),
            range.first,
            range.second
        );
        const Curve2d on_a = ruling_pcurve(a, line, ia.source(hit.a));
        Curve2d on_b;
        const bool found = line_pcurve(
            b,
            line,
            ib.source(hit.b),
            on_b
        );

        if (!found)
            return false;

        add_section(
            r,
            a,
            b,
            {.curve = line, .on_a = on_a, .on_b = on_b, .tangent = hit.tangent}
        );
    }

    return true;
}

/// Intersect an extrusion with a plane, or a cylinder or extrusion along its direction.
bool extrusion(
    const Surface& a,
    const Surface& b,
    double tol,
    intersection_analytic::Result& r
) {

    const xyz d(a.z());
    const xyz bz(b.z());
    const bool plane = b.kind() == Surface::Kind::Plane;

    if (plane && std::abs(bz.dot(d)) > ANGULAR)
        return oblique(
            a,
            b,
            tol,
            r
        );

    if (!plane && bz.cross(d).length() > ANGULAR)
        return false;

    return parallel_lines(
        a,
        b,
        tol,
        r
    );
}

/// Intersect a sweep with a surface that comes no earlier in kind, a revolution first.
intersection_analytic::Result surface_surface_ordered(
    const Surface& a,
    const Surface& b,
    double tol
) {

    intersection_analytic::Result r;

    if (a.kind() == Surface::Kind::Revolution)
        r.done = revolution(
            a,
            b,
            tol,
            r
        );
    else if (a.kind() == Surface::Kind::Extrusion)
        r.done = extrusion(
            a,
            b,
            tol,
            r
        );

    if (!r.done) {
        r.curves.clear();
        r.points.clear();
    }

    return r;
}

}

// ═══════════════════════════════════════════════════════════════════════════
// Intersection
// ═══════════════════════════════════════════════════════════════════════════
Result2d curve_curve(const Curve2d& a, const Curve2d& b, double tolerance) {

    if (!a.is_valid() || !b.is_valid())
        return {};

    if (a.kind() == Curve::Kind::Nurbs || b.kind() == Curve::Kind::Nurbs)
        return numeric(a, b, tolerance);

    return analytic(a, b, tolerance);
}

intersection_analytic::Result surface_surface(
    const Surface& first,
    const Surface& second,
    double tolerance
) {

    intersection_analytic::Result r;

    if (first.kind() == Surface::Kind::Nurbs || second.kind() == Surface::Kind::Nurbs)
        return r;

    if (!first.is_valid() || !second.is_valid())
        return r;

    r.coincident = first.coincident(second, tolerance);
    r.done = r.coincident != 0;

    if (r.done)
        return r;

    if (second.kind() > first.kind() && first.kind() != Surface::Kind::Revolution) {
        r = surface_surface_ordered(second, first, tolerance);

        for (intersection_analytic::Section& s : r.curves) {
            std::swap(s.on_a, s.on_b);
            std::swap(s.deviation_a, s.deviation_b);
        }

        for (intersection_analytic::Hit& h : r.points)
            std::swap(h.uv_a, h.uv_b);

        return r;
    }

    return surface_surface_ordered(first, second, tolerance);
}

}
