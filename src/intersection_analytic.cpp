#include "intersection_analytic.h"
#include "intersection_sweep.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <span>

namespace laika_cpp::intersection_analytic {
namespace {

constexpr double angular = 1e-12;
constexpr double infinity = std::numeric_limits<double>::infinity();
const double golden = 0.5 * (std::sqrt(5.0) - 1.0);
constexpr int contact = 4; // Derivatives matched at each knot of a guide, the position included.
constexpr int degree = 7; // Degree of guides and fitted curves.
constexpr int basis_count = degree + 1; // B-splines not zero on a span.
constexpr int band_width = 2 * degree + 1; // Width of the fitting system.

/// A handful of values without the heap.
template <class T>
struct Few {
    std::array<T, 12> held{}; // The values.
    size_t count = 0; // Number of values.

    Few() = default;
    Few(size_t n, const T& value) : count(n) {
        std::fill_n(held.begin(), n, value);
    }
    Few(std::initializer_list<T> values) : count(values.size()) {
        std::copy(values.begin(), values.end(), held.begin());
    }

    size_t size() const {
        return count;
    }
    bool empty() const {
        return count == 0;
    }
    T& operator[](size_t i) {
        return held[i];
    }
    const T& operator[](size_t i) const {
        return held[i];
    }
    T* begin() {
        return held.data();
    }
    T* end() {
        return held.data() + count;
    }
    const T* begin() const {
        return held.data();
    }
    const T* end() const {
        return held.data() + count;
    }
};

xyz unit(const xyz& v) {

    const double length = v.length();

    return length > 0 ? v / length : v;
}

/// The angle in the first turn.
double turn(double angle) {

    const double a = std::fmod(angle, Tolerance::TWO_PI);

    return a < 0 ? a + Tolerance::TWO_PI : a;
}

/// A right-handed frame.
struct Axes {
    xyz o{0, 0, 0}; // Origin.
    xyz x{1, 0, 0}; // First unit axis.
    xyz y{0, 1, 0}; // Second unit axis.
    xyz z{0, 0, 1}; // Third unit axis.

    /// Any frame with this third axis.
    static Axes about(const xyz& origin, const xyz& axis) {

        const xyz z = unit(axis);
        const xyz side = std::abs(z.x) < 0.9 ? xyz{1, 0, 0} : xyz{0, 1, 0};
        const xyz x = unit(side.cross(z));

        return {origin, x, z.cross(x), z};
    }
};

enum class FormKind {
    Plane, // Plane.
    Cylinder, // Circular cylinder.
    Cone, // Double circular cone.
    Sphere, // Sphere.
    Torus // Torus.
};

/// The numbers of an analytic surface.
struct Form {
    FormKind kind = FormKind::Plane; // Kind of the surface.
    Axes frame; // Its frame, the axis third.
    double radius = 0.0; // Radius, of a cone at its origin.
    double minor = 0.0; // Tube radius of a torus.
    double angle = 0.0; // Semi-angle of a cone.

    /// The apex of a cone, the origin of any other surface.
    xyz centre() const {

        if (kind != FormKind::Cone)
            return frame.o;

        return frame.o - frame.z * (radius / std::tan(angle));
    }

    /// Signed distance of a point from the surface, of a cone from its nearer nappe.
    double distance(const xyz& p) const {

        const xyz d = p - frame.o;
        const double h = d.dot(frame.z);
        const double rho = (d - frame.z * h).length();

        switch (kind) {
        case FormKind::Plane:
            return h;
        case FormKind::Cylinder:
            return rho - radius;
        case FormKind::Cone: {
            const double c = std::cos(angle);
            const double s = std::sin(angle);
            const double near = (rho - radius) * c - h * s;
            const double far = (-rho - radius) * c - h * s;

            return std::abs(far) < std::abs(near) ? -far : near;
        }
        case FormKind::Sphere:
            return d.length() - radius;
        default:
            return std::hypot(rho - radius, h) - minor;
        }
    }
};

Form form(const Surface& s) {

    const bool cone = s.kind() == Surface::Kind::Cone;
    const Axes frame{xyz(s.origin()), xyz(s.x()), xyz(s.y()), xyz(s.z())};
    const double minor = cone ? 0.0 : s.minor();
    const double angle = cone ? s.minor() : 0.0;

    return {FormKind(static_cast<int>(s.kind()) - 1), frame, s.radius(), minor, angle};
}

enum class ConicKind {
    Line, // o + t x.
    Circle, // o + radius (cos t x + sin t y).
    Ellipse, // o + radius cos t x + minor sin t y.
    Parabola, // o + t t / (4 radius) x + t y.
    Hyperbola // o + radius cosh t x + minor sinh t y.
};

/// A section before it becomes a curve.
struct Conic {
    ConicKind kind = ConicKind::Line; // Kind, which gives the parameters.
    Axes frame; // Its frame, the normal third.
    double radius = 0.0; // Radius, first semi-axis or focal length.
    double minor = 0.0; // Second semi-axis.

    xyz point(double t) const {
        switch (kind) {
        case ConicKind::Line:
            return frame.o + frame.x * t;
        case ConicKind::Circle:
            return frame.o + (frame.x * std::cos(t) + frame.y * std::sin(t)) * radius;
        case ConicKind::Ellipse:
            return frame.o + frame.x * (radius * std::cos(t)) + frame.y * (minor * std::sin(t));
        case ConicKind::Parabola:
            return frame.o + frame.x * (t * t / (4 * radius)) + frame.y * t;
        default:
            return frame.o + frame.x * (radius * std::cosh(t)) + frame.y * (minor * std::sinh(t));
        }
    }

    xyz tangent(double t) const {
        switch (kind) {
        case ConicKind::Line:
            return frame.x;
        case ConicKind::Circle:
            return (frame.y * std::cos(t) - frame.x * std::sin(t)) * radius;
        case ConicKind::Ellipse:
            return frame.y * (minor * std::cos(t)) - frame.x * (radius * std::sin(t));
        case ConicKind::Parabola:
            return frame.x * (t / (2 * radius)) + frame.y;
        default:
            return frame.x * (radius * std::sinh(t)) + frame.y * (minor * std::cosh(t));
        }
    }

    double parameter(const xyz& p) const {

        const xyz d = p - frame.o;

        switch (kind) {
        case ConicKind::Line:
            return d.dot(frame.x);
        case ConicKind::Parabola:
            return d.dot(frame.y);
        case ConicKind::Hyperbola:
            return std::asinh(d.dot(frame.y) / minor);
        default: {
            const double second = kind == ConicKind::Circle ? radius : minor;

            return turn(std::atan2(d.dot(frame.y) / second, d.dot(frame.x) / radius));
        }
        }
    }

    bool closed() const {
        return kind == ConicKind::Circle || kind == ConicKind::Ellipse;
    }
};

Conic make(
    ConicKind kind,
    const xyz& o,
    const xyz& x,
    const xyz& z,
    double radius = 0.0,
    double minor = 0.0
) {
    return {kind, {o, x, z.cross(x), z}, radius, minor};
}

/// A sphere, cylinder or cone as (p - c)^T (I - k z z^T) (p - c) = r2.
struct Quadric {
    xyz c; // Centre, of a cone its apex.
    xyz z; // Axis.
    double k; // Share of the axis taken off.
    double r2; // Squared radius.

    xyz apply(const xyz& v) const {
        return v - z * (k * v.dot(z));
    }
    double value(const xyz& p) const {

        const xyz v = p - c;

        if (r2 > 0.0) {
            const double h = k * v.dot(z);
            const double d = (v - z * h).length();
            const double r = std::sqrt(r2);

            return (d - r) * (d + r);
        }

        if (k > 1.0) {
            const double h = v.dot(z);
            const double d = (v - z * h).length();
            const double s = std::sqrt(k - 1.0) * std::abs(h);

            return (d - s) * (d + s);
        }

        return v.dot(apply(v));
    }
};

Quadric quadric(const Form& s) {

    if (s.kind == FormKind::Sphere)
        return {s.frame.o, s.frame.z, 0.0, s.radius * s.radius};

    if (s.kind == FormKind::Cylinder)
        return {s.frame.o, s.frame.z, 1.0, s.radius * s.radius};

    return {s.centre(), s.frame.z, 1.0 / (std::cos(s.angle) * std::cos(s.angle)), 0.0};
}

/// The quadric about a point, a cylinder's centre moved along its axis next to it.
Quadric quadric_near(const Form& s, Quadric q, const xyz& p) {

    if (s.kind == FormKind::Cylinder)
        q.c = q.c + q.z * (p - q.c).dot(q.z);

    return q;
}

/// A cylinder or cone about a point of its axis: |p|^2 = radius^2 + (slope z.p - height)^2.
struct Envelope {
    double radius; // Radius of the sphere about the point that it touches all round.
    double slope; // Slope of the linear part.
    double height; // Constant of the linear part.
};

Envelope envelope(const Form& s, const xyz& p0) {

    const Quadric q = quadric(s);
    const double slope = std::sqrt(q.k);
    const double h = (q.c - p0).dot(q.z);
    const double radius = std::sqrt(q.r2 + h * h * (q.k - 1) / q.k);

    return {radius, slope, h * (q.k - 1) / slope};
}

/// Parameters of a point, on a cone those of the nearer nappe.
std::pair<double, double> parameters(const Surface& surface, const xyz& p) {

    if (surface.kind() != Surface::Kind::Cone)
        return surface.closest_parameters(Point(p));

    const xyz d = p - xyz(surface.origin());
    const double x = d.dot(xyz(surface.x()));
    const double y = d.dot(xyz(surface.y()));
    const double h = d.dot(xyz(surface.z()));
    const double rho = std::hypot(x, y);
    const double c = std::cos(surface.minor());
    const double s = std::sin(surface.minor());
    const double u = rho > 0 ? turn(std::atan2(y, x)) : 0.0;
    const double near_gap = std::abs((rho - surface.radius()) * c - h * s);
    const double far_gap = std::abs((-rho - surface.radius()) * c - h * s);
    const bool far = far_gap < near_gap;
    const double angle = Curve::wrapped(
        far ? u + Tolerance::PI : u,
        surface.domain(0).first,
        Tolerance::TWO_PI
    );

    return {angle, ((far ? -rho : rho) - surface.radius()) * s + h * c};
}

/// The poles of a sphere or the apex of a cone, points without an angle of their own.
Few<xyz> singular(const Surface& s) {

    const xyz o(s.origin());
    const xyz z(s.z());

    if (s.kind() == Surface::Kind::Sphere)
        return {o + z * s.radius(), o - z * s.radius()};

    if (s.kind() == Surface::Kind::Cone)
        return {o - z * (s.radius() / std::tan(s.minor()))};

    return {};
}

/// Taylor coefficients of a function up to a fixed order.
struct Series {
    Few<double> c; // Coefficients, the constant first.

    explicit Series(size_t n = 0, double value = 0.0) : c(n, 0.0) {
        if (n)
            c[0] = value;
    }

    Series operator+(const Series& o) const {

        Series r = *this;

        for (size_t i = 0; i < c.size(); ++i)
            r.c[i] += o.c[i];

        return r;
    }

    Series operator*(double f) const {

        Series r = *this;

        for (double& v : r.c)
            v *= f;

        return r;
    }

    Series operator-(const Series& o) const {
        return *this + o * -1.0;
    }

    Series operator*(const Series& o) const {

        Series r(c.size());

        for (size_t i = 0; i < c.size(); ++i)
            for (size_t j = 0; i + j < c.size(); ++j)
                r.c[i + j] += c[i] * o.c[j];

        return r;
    }

    Series operator/(const Series& o) const {

        Series r(c.size());

        for (size_t i = 0; i < c.size(); ++i) {
            r.c[i] = c[i];

            for (size_t j = 1; j <= i; ++j)
                r.c[i] -= o.c[j] * r.c[i - j];

            r.c[i] /= o.c[0];
        }

        return r;
    }

    Series root() const {

        Series r(c.size(), std::sqrt(c[0]));

        for (size_t i = 1; i < c.size(); ++i) {
            r.c[i] = c[i];

            for (size_t j = 1; j < i; ++j)
                r.c[i] -= r.c[j] * r.c[i - j];

            r.c[i] /= 2 * r.c[0];
        }

        return r;
    }

    Series rate() const {

        Series r(c.size());

        for (size_t i = 1; i < c.size(); ++i)
            r.c[i - 1] = i * c[i];

        return r;
    }

    /// Times the parameter (by 1), or over it without the constant (by -1).
    Series moved(int by) const {

        Series r(c.size());

        for (size_t i = by < 0 ? 1 : 0; i < c.size() - (by > 0 ? 1 : 0); ++i)
            r.c[i + by] = c[i];

        return r;
    }
};

/// Component of a curve's Taylor coefficients along a vector.
Series along(const Few<xyz>& p, const xyz& v) {

    Series r(p.size());

    for (size_t i = 0; i < p.size(); ++i)
        r.c[i] = p[i].dot(v);

    return r;
}

Series dot(const Few<xyz>& p, const Few<xyz>& q) {

    Series r(p.size());

    for (size_t i = 0; i < p.size(); ++i)
        for (size_t j = 0; i + j < p.size(); ++j)
            r.c[i + j] += p[i].dot(q[j]);

    return r;
}

/// The angle of (x, y), from its rate (x y' - y x') / (x x + y y).
Series angle(const Series& y, const Series& x) {

    const Series rate = (x * y.rate() - y * x.rate()) / (x * x + y * y);
    Series a(x.c.size(), std::atan2(y.c[0], x.c[0]));

    for (size_t k = 1; k < a.c.size(); ++k)
        a.c[k] = rate.c[k - 1] / k;

    return a;
}

/// The same curve about a parameter further on.
Few<xyz> shifted(Few<xyz> p, double by) {

    for (size_t i = 0; i + 1 < p.size(); ++i)
        for (size_t k = p.size() - 1; k > i; --k)
            p[k - 1] += p[k] * by;

    return p;
}

/// The equation of a surface, zero on it, along a curve.
Series implicit(const Form& s, Few<xyz> p) {

    p[0] -= s.centre();
    const Series h = along(p, s.frame.z);
    const Series dd = dot(p, p);
    const Series one(p.size(), 1.0);

    switch (s.kind) {
    case FormKind::Plane:
        return h;
    case FormKind::Cylinder:
        return dd - h * h - one * (s.radius * s.radius);
    case FormKind::Cone:
        return dd - h * h * (1.0 / (std::cos(s.angle) * std::cos(s.angle)));
    case FormKind::Sphere:
        return dd - one * (s.radius * s.radius);
    default: {
        const Series w = dd + one * (s.radius * s.radius - s.minor * s.minor);

        return w * w - (dd - h * h) * (4 * s.radius * s.radius);
    }
    }
}

xyz gradient(const Form& s, const xyz& p) {

    xyz g{0, 0, 0};

    for (int i = 0; i < 3; ++i) {
        Few<xyz> line = {p, xyz{0, 0, 0}};
        line[1][i] = 1.0;
        g[i] = implicit(s, line).c[1];
    }

    return g;
}

/// Taylor coefficients of the section by its length, with the sine between the normals.
double section(
    const Form& a,
    const Form& b,
    const xyz& p,
    const xyz& toward,
    int order,
    Few<xyz>& jet
) {

    jet = Few<xyz>(order + 1, xyz{0, 0, 0});
    jet[0] = p;
    const xyz ga = gradient(a, p);
    const xyz gb = gradient(b, p);
    const xyz n = ga.cross(gb);
    const double sine = n.length() / (ga.length() * gb.length());

    if (!(sine > 0)) {
        jet[1] = unit(toward);

        return 0.0;
    }

    jet[1] = unit(n * (n.dot(toward) < 0 ? -1.0 : 1.0));
    const double det = ga.dot(gb.cross(jet[1]));

    for (int k = 2; k <= order; ++k) {
        Few<xyz> rate(jet.size(), xyz{0, 0, 0});

        for (int i = 1; i < k; ++i)
            rate[i - 1] = jet[i] * i;

        const xyz by_a = gb.cross(jet[1]) * -implicit(a, jet).c[k];
        const xyz by_b = jet[1].cross(ga) * -implicit(b, jet).c[k];
        const xyz by_speed = n * (-dot(rate, rate).c[k - 1] / (2 * k));
        jet[k] = (by_a + by_b + by_speed) / det;
    }

    return sine;
}

/// Curvature of a surface along a direction, from its equation at unit gradient.
double bend(
    const Form& s,
    const xyz& p,
    const xyz& direction,
    double slope
) {
    return implicit(s, {p, direction, xyz{0, 0, 0}}).c[2] / slope;
}

/// Directions the section leaves a touching point by, those in which both surfaces curve alike.
std::vector<xyz> branches(const Form& a, const Form& b, const xyz& p) {

    const xyz ga = gradient(a, p);
    const xyz gb = gradient(b, p);
    const xyz n = unit(ga);
    const xyz e1 = unit(n.cross(std::abs(n.x) < 0.9 ? xyz{1, 0, 0} : xyz{0, 1, 0}));
    const xyz e2 = n.cross(e1);
    const xyz both = e1 + e2;
    const double side = ga.dot(gb) < 0 ? -1.0 : 1.0;
    const double la = ga.length();
    const double lb = gb.length();
    const double A = bend(
        a,
        p,
        e1,
        la
    ) -
        side *
        bend(
            b,
            p,
            e1,
            lb
        );
    const double C = bend(
        a,
        p,
        e2,
        la
    ) -
        side *
        bend(
            b,
            p,
            e2,
            lb
        );
    const double B = bend(
        a,
        p,
        both,
        la
    ) -
        side *
        bend(
            b,
            p,
            both,
            lb
        ) -
        A - C;
    const double root = std::sqrt(B * B - 4 * A * C);
    std::vector<xyz> out;

    if (!(root > 0))
        return out;

    for (const double sign : {-1.0, 1.0})
        if (std::abs(A) > std::abs(C))
            out.push_back(unit(e1 * ((-B + sign * root) / (2 * A)) + e2));
        else
            out.push_back(unit(e1 + e2 * ((-B + sign * root) / (2 * C))));

    return out;
}

/// Taylor coefficients of an exact curve about a parameter.
Few<xyz> taylor(const Curve& curve, double t, size_t n) {

    Few<xyz> p(n, xyz{0, 0, 0});
    const xyz x(curve.x());
    const xyz y(curve.y());
    const xyz o(curve.origin());
    const double radius = curve.radius();
    double f = 1.0;

    switch (curve.kind()) {
    case Curve::Kind::Line:
        p[0] = o + x * t;
        p[1] = x;
        break;
    case Curve::Kind::Nurbs: {
        const std::vector<Vector> d = curve.nurbs().evaluate(t, static_cast<int>(n) - 1);

        for (size_t k = 0; k < n; f /= ++k)
            p[k] = xyz(d[k]) * f;

        break;
    }
    case Curve::Kind::Parabola:
        p[0] = o + x * (t * t / (4 * radius)) + y * t;
        p[1] = x * (t / (2 * radius)) + y;
        p[2] = x * (1 / (4 * radius));
        break;
    case Curve::Kind::Hyperbola:
        for (size_t k = 0; k < n; f /= ++k) {
            const double first = k % 2 ? std::sinh(t) : std::cosh(t);
            const double second = k % 2 ? std::cosh(t) : std::sinh(t);
            p[k] = (x * (radius * first) + y * (curve.minor() * second)) * f;
        }
        p[0] += o;
        break;
    default: {
        const double minor = curve.kind() == Curve::Kind::Circle ? radius : curve.minor();

        for (size_t k = 0; k < n; f /= ++k) {
            const double angle = t + 0.5 * Tolerance::PI * k;
            p[k] = (x * (radius * std::cos(angle)) + y * (minor * std::sin(angle))) * f;
        }

        p[0] += o;
    }
    }

    return p;
}

/// Parameters along a curve on a surface, regular through a pole or apex on the given side.
Few<xyz> mapped(
    const Surface& surface,
    const Form& s,
    Few<xyz> p,
    int side,
    double tol
) {

    const bool cone = s.kind == FormKind::Cone;
    const bool sphere = s.kind == FormKind::Sphere;
    p[0] -= s.centre();
    Series x = along(p, s.frame.x);
    Series y = along(p, s.frame.y);
    Series h = along(p, s.frame.z);
    Series u = x;
    Series v = y;

    if (s.kind != FormKind::Plane) {
        const bool pole = (cone || sphere) && std::hypot(x.c[0], y.c[0]) <= tol;

        if (pole) {
            x = x.moved(-1);
            y = y.moved(-1);
        }

        double flip = 1.0;

        if (cone)
            flip = h.c[pole ? 1 : 0] * std::tan(s.angle) < 0 ? -1.0 : 1.0;
        else if (pole)
            flip = side;

        u = angle(y * flip, x * flip);
        v = h;

        if (cone) {
            v = h * (1.0 / std::cos(s.angle));
            v.c[0] -= s.radius / std::sin(s.angle);
        }

        if (sphere || s.kind == FormKind::Torus) {
            Series rho = (x * x + y * y).root() * flip;

            if (pole)
                rho = rho.moved(1);

            if (!sphere)
                rho.c[0] -= s.radius;

            v = angle(h, rho);
        }
    }

    Few<xyz> uv(p.size(), xyz{0, 0, 0});

    for (size_t k = 0; k < p.size(); ++k)
        uv[k] = {u.c[k], v.c[k], 0.0};

    for (int d = 0; d < 2; ++d)
        uv[0][d] = Curve::wrapped(uv[0][d], surface.domain(d).first, surface.period(d));

    return uv;
}

/// Move the later parameters by whole periods next to where the earlier ones lead.
void follow(
    const Surface& surface,
    const Few<xyz>& from,
    Few<xyz>& to,
    double h
) {
    for (int d = 0; d < 2; ++d) {
        const double period = surface.period(d);

        if (!(period > 0))
            continue;

        const double slope = 0.5 * h * (from[1][d] + to[1][d]);
        const double curvature = h * h / 6 * (from[2][d] - to[2][d]);
        to[0][d] += period * std::round((from[0][d] + slope + curvature - to[0][d]) / period);
    }
}

/// Control points of a curve with the given Taylor coefficients at each parameter.
std::vector<xyz> controls(std::span<const double> t, std::span<const Few<xyz>> jets) {

    const int n = static_cast<int>(t.size());
    std::vector<xyz> points;

    for (int i = 0; i < n; ++i) {
        const double before = t[std::max(i - 1, 0)] - t[i];
        const double after = t[std::min(i + 1, n - 1)] - t[i];

        for (int j = 0; j < contact; ++j) {
            std::array<double, contact> e{
                1.0
            }; // Elementary symmetric functions of the blossom arguments.

            for (int q = 0; q < contact - 1; ++q)
                for (int k = contact - 1; k > 0; --k)
                    e[k] += (q < j ? after : before) * e[k - 1];

            xyz p{0, 0, 0};
            double f = 1.0;

            for (int k = 0; k < contact; f *= (k + 1.0) / (degree - k), ++k)
                p += jets[i][k] * (e[k] * f);

            points.push_back(p);
        }
    }

    return points;
}

/// The curve through the Taylor coefficients at each parameter.
NurbsCurve spline(const std::vector<double>& t, const std::vector<Few<xyz>>& jets) {

    std::vector<Point> points;

    for (const xyz& p : controls(t, jets))
        points.push_back(Point(p));

    std::vector<int> mults(t.size(), contact);
    mults.front() = 2 * contact;
    mults.back() = 2 * contact;
    const std::vector<double> weights(points.size(), 1.0);

    return NurbsCurve::create_from_parameters(
        points,
        weights,
        t,
        mults,
        degree
    );
}

/// Point of a Bezier curve at a fraction.
xyz bezier(std::span<const xyz> given, double f) {

    std::array<xyz, 16> held;
    std::vector<xyz> more(given.size() > held.size() ? given.size() : 0);
    xyz* c = more.empty() ? held.data() : more.data();
    std::copy(given.begin(), given.end(), c);

    for (size_t n = given.size(); n > 1; --n)
        for (size_t i = 0; i + 1 < n; ++i)
            c[i] = c[i] * (1 - f) + c[i + 1] * f;

    return c[0];
}

/// A knot of a guide.
struct Node {
    Few<xyz> jet; // Taylor coefficients of the curve about it.
    double span = 0.0; // Parameter length of the piece it starts.
};

/// Keys where the running sum of the wanted pieces is even.
std::vector<double> respaced(
    const std::vector<double>& keys,
    const std::vector<double>& want,
    size_t count
) {

    std::vector<double> next = {keys.front()};

    for (size_t j = 1; j < count; ++j) {
        const double w = want.back() * j / count;
        const size_t above = std::upper_bound(want.begin(), want.end(), w) - want.begin();
        const size_t i = std::min<size_t>(above, want.size() - 1) - 1;
        next.push_back(keys[i] + (keys[i + 1] - keys[i]) * (w - want[i]) / (want[i + 1] - want[i]));
    }

    next.push_back(keys.back());

    return next;
}

/// Keys with every piece over the target halved, unless it is as short as rounding.
std::vector<double> halved(
    const std::vector<double>& keys,
    const std::vector<double>& errors,
    double target
) {

    std::vector<double> next = {keys.front()};

    for (size_t i = 0; i + 1 < keys.size(); ++i) {
        if (errors[i] > target && keys[i + 1] - keys[i] > 1e-9 * (keys.back() - keys.front()))
            next.push_back(0.5 * (keys[i] + keys[i + 1]));

        next.push_back(keys[i + 1]);
    }

    return next;
}

/// The lightest spacing of keys whose pieces all measure within the target, measured last.
std::vector<double> refine(
    std::vector<double> keys,
    const std::function<std::vector<double>(const std::vector<double>&)>& errors,
    double target,
    int order
) {

    std::vector<double> best;
    std::vector<double> measured;

    for (int round = 0; round < 10; ++round) {
        measured = keys;
        const std::vector<double> e = errors(measured);
        std::vector<double> want = {0.0};

        for (const double v : e) {
            const double pieces = std::pow(v / (0.5 * target), 1.0 / order);
            want.push_back(want.back() + (pieces < 4.0 ? std::max(pieces, 0.2) : 4.0));
        }

        const bool within = *std::max_element(e.begin(), e.end()) <= target;
        const size_t count = std::max<size_t>(2, static_cast<size_t>(std::ceil(want.back())));

        if (within && (best.empty() || keys.size() < best.size()))
            best = keys;

        if ((within && count + 1 >= 0.85 * keys.size()) || count > 4000)
            break;

        keys = respaced(keys, want, count);
    }

    if (!best.empty())
        keys = best;

    for (int round = 0; best.empty() && round < 30 && keys.size() < 8000; ++round) {
        measured = keys;
        const std::vector<double> next = halved(keys, errors(measured), target);

        if (next.size() == keys.size())
            break;

        keys = next;
    }

    if (keys != measured)
        errors(keys);

    return keys;
}

/// The pcurve piece between two nodes as Bezier control points.
std::vector<xyz> between(
    const Surface& surface,
    const Form& s,
    const Node& from,
    const Node& to,
    double tol
) {

    const Few<xyz> a = mapped(
        surface,
        s,
        from.jet,
        1,
        tol
    );
    Few<xyz> b = mapped(
        surface,
        s,
        to.jet,
        -1,
        tol
    );
    follow(
        surface,
        a,
        b,
        from.span
    );

    return controls(std::array<double, 2>{0.0, from.span}, std::array<Few<xyz>, 2>{a, b});
}

/// The pcurve through the nodes at the parameters.
NurbsCurve laid(
    const std::vector<Node>& nodes,
    const std::vector<double>& t,
    const Surface& surface,
    const Form& s,
    double tol
) {

    std::vector<Few<xyz>> jets;

    for (size_t i = 0; i < nodes.size(); ++i) {
        jets.push_back(mapped(
            surface,
            s,
            nodes[i].jet,
            i ? -1 : 1,
            tol
        ));

        if (i)
            follow(
                surface,
                jets[i - 1],
                jets[i],
                t[i] - t[i - 1]
            );
    }

    return spline(t, jets);
}

/// Parameters of a point next to the guide's by whole periods, the guide's own at a pole or apex.
xyz beside(
    const Surface& surface,
    const Form& s,
    const xyz& p,
    const xyz& guide,
    double tol
) {

    for (const xyz& q : singular(surface))
        if ((p - q).length() <= tol)
            return guide;

    xyz uv = mapped(
        surface,
        s,
        {p},
        1,
        -1.0
    )[0];

    for (int d = 0; d < 2; ++d) {
        const double period = surface.period(d);

        if (period > 0)
            uv[d] += period * std::round((guide[d] - uv[d]) / period);
    }

    return uv;
}

/// The nearest point of both surfaces, or the point itself where they are nearly tangent.
xyz polished(const Form& a, const Form& b, xyz p) {

    for (int it = 0; it < 3; ++it) {
        const xyz ga = gradient(a, p);
        const xyz gb = gradient(b, p);
        const double fa = implicit(a, {p}).c[0];
        const double fb = implicit(b, {p}).c[0];
        const double aa = ga.dot(ga);
        const double ab = ga.dot(gb);
        const double bb = gb.dot(gb);
        const double det = aa * bb - ab * ab;

        if (!(det > 1e-10 * aa * bb))
            break;

        p -= ga * ((fa * bb - fb * ab) / det) + gb * ((fb * aa - fa * ab) / det);
    }

    return p;
}

/// The B-splines that are not zero at a parameter of a span.
std::array<double, basis_count> basis(const std::vector<double>& u, int span, double t) {

    std::array<double, basis_count> b{1.0};
    std::array<double, basis_count> left{};
    std::array<double, basis_count> right{};

    for (int j = 1; j <= degree; ++j) {
        left[j] = t - u[span + 1 - j];
        right[j] = u[span + j] - t;
        double saved = 0.0;

        for (int r = 0; r < j; ++r) {
            const double part = b[r] / (right[r + 1] + left[j - r]);
            b[r] = saved + right[r + 1] * part;
            saved = left[j - r] * part;
        }

        b[j] = saved;
    }

    return b;
}

/// Solve a banded, totally positive system in place, without pivoting.
void solve_banded(
    std::vector<std::array<double, band_width>>& band,
    std::vector<std::array<double, 7>>& rows
) {

    const int n = static_cast<int>(rows.size());

    for (int i = 0; i < n; ++i)
        for (int r = i + 1; r < std::min(n, i + degree + 1); ++r) {
            const double f = band[r][degree + i - r] / band[i][degree];

            for (int c = i; c < std::min(n, i + degree + 1); ++c)
                band[r][degree + c - r] -= f * band[i][degree + c - i];

            for (int k = 0; k < 7; ++k)
                rows[r][k] -= f * rows[i][k];
        }

    for (int i = n - 1; i >= 0; --i)
        for (int k = 0; k < 7; ++k) {
            for (int c = i + 1; c < std::min(n, i + degree + 1); ++c)
                rows[i][k] -= band[i][degree + c - i] * rows[c][k];

            rows[i][k] /= band[i][degree];
        }
}

/// Control rows of the spline with knots at the breaks that takes the rows at its Greville sites.
std::vector<std::array<double, 7>> interpolated(
    const std::vector<double>& breaks,
    const std::function<std::array<double, 7>(double)>& at
) {

    std::vector<double> u(degree, breaks.front());
    u.insert(u.end(), breaks.begin(), breaks.end());
    u.insert(u.end(), degree, breaks.back());
    const int n = static_cast<int>(breaks.size()) + degree - 1;
    std::vector<std::array<double, band_width>> band(n, std::array<double, band_width>{});
    std::vector<std::array<double, 7>> rows(n);

    for (int i = 0; i < n; ++i) {
        double t = 0.0;

        for (int k = 1; k <= degree; ++k)
            t += u[i + k] / degree;

        rows[i] = at(t);
        const int above = static_cast<int>(std::upper_bound(u.begin(), u.end(), t) - u.begin());
        const int span = std::clamp(above - 1, degree, n - 1);
        const std::array<double, basis_count> b = basis(u, span, t);

        for (int j = 0; j <= degree; ++j)
            band[i][span + j - i] = b[j];
    }

    solve_banded(band, rows);

    return rows;
}

/// A fitted section and its pcurves on one knot vector.
struct Fit {
    NurbsCurve curve; // The section.
    std::array<NurbsCurve, 2> on; // Its pcurves on both surfaces.
};

/// One curve of a fit from its control rows: the section (0) or a pcurve (1, 2).
NurbsCurve fitted_curve(
    const std::vector<std::array<double, 7>>& rows,
    const std::vector<double>& keys,
    int k,
    bool made
) {

    std::vector<Point> points;

    for (const std::array<double, 7>& row : rows)
        if (made && k)
            points.push_back(Point(row[1 + 2 * k], row[2 + 2 * k], 0));
        else if (made)
            points.push_back(Point(row[0], row[1], row[2]));

    std::vector<int> mults(keys.size(), 1);
    mults.front() = degree + 1;
    mults.back() = degree + 1;
    const std::vector<double> weights(points.size(), 1.0);

    return NurbsCurve::create_from_parameters(
        points,
        weights,
        keys,
        mults,
        degree
    );
}

/// Fit the curves asked for, respacing the breaks until the error is within the target.
Fit lightened(
    const std::vector<double>& breaks,
    const std::array<bool, 3>& made,
    const std::function<std::array<double, 7>(double)>& at,
    const std::function<double(const Fit&, double)>& error,
    double target
) {

    Fit fit;
    const std::function<std::vector<double>(const std::vector<double>&)> errors =
        [&](const std::vector<double>& keys) {
            const std::vector<std::array<double, 7>> rows = interpolated(keys, at);
            fit.curve = fitted_curve(
                rows,
                keys,
                0,
                made[0]
            );
            fit.on[0] = fitted_curve(
                rows,
                keys,
                1,
                made[1]
            );
            fit.on[1] = fitted_curve(
                rows,
                keys,
                2,
                made[2]
            );
            std::vector<double> e(keys.size() - 1, 0.0);

            for (size_t i = 0; i + 1 < keys.size(); ++i)
                for (int j = 0; j <= 8; ++j)
                    e[i] = std::max(e[i], error(fit, keys[i] + (keys[i + 1] - keys[i]) * j / 8));

            return e;
        };
    refine(
        breaks,
        errors,
        target,
        degree + 1
    );

    return fit;
}

/// Coordinates of a vector in a plane.
Vector flat(const Form& plane, const xyz& v) {
    return Vector(v.dot(plane.frame.x), v.dot(plane.frame.y), 0);
}

/// The exact image of a NURBS curve in a plane.
NurbsCurve flat_image(const NurbsCurve& curve, const Form& plane) {

    NurbsCurve image = curve;

    for (int i = 0; i < image.cv_count(); ++i) {
        const Vector uv = flat(plane, xyz(curve.get_cv(i)) - plane.frame.o);
        const double w = image.is_rational() ? image.weight(i) : 1.0;
        image.set_cv_4d(
            i,
            uv[0] * w,
            uv[1] * w,
            0.0,
            w
        );
    }

    return image;
}

/// The image of a conic in a plane, on the conic's parameter.
Curve flat_conic(
    const Conic& conic,
    const Form& plane,
    double t0,
    double t1
) {

    const Vector centre = flat(plane, conic.frame.o - plane.frame.o);
    const Point o(centre[0], centre[1], 0);
    const Vector x = flat(plane, conic.frame.x);
    const Vector y = flat(plane, conic.frame.y);

    switch (conic.kind) {
    case ConicKind::Circle:
        return Curve::circle(
            o,
            x,
            y,
            conic.radius,
            t0,
            t1
        );
    case ConicKind::Ellipse:
        return Curve::ellipse(
            o,
            x,
            y,
            conic.radius,
            conic.minor,
            t0,
            t1
        );
    case ConicKind::Parabola:
        return Curve::parabola(
            o,
            x,
            y,
            conic.radius,
            t0,
            t1
        );
    default:
        return Curve::hyperbola(
            o,
            x,
            y,
            conic.radius,
            conic.minor,
            t0,
            t1
        );
    }
}

/// Whether the parameters along a curve are a line run at unit speed, with its start.
bool straight_pcurve(
    const Curve& curve,
    const Surface& surface,
    const Form& s,
    double tol,
    Few<xyz>& start
) {

    const std::pair<double, double> range = curve.domain();
    const double t0 = range.first;
    const double t1 = range.second;
    start = mapped(
        surface,
        s,
        taylor(curve, t0, contact + 1),
        1,
        tol
    );
    bool straight = std::abs(start[1].length() - 1.0) <= 1e-10;

    for (const double f : {0.08, 0.41, 0.5, 0.93, 1.0}) {
        const double t = t0 + f * (t1 - t0);
        const Few<xyz> uv = mapped(
            surface,
            s,
            taylor(curve, t, contact + 1),
            f < 1 ? 1 : -1,
            tol
        );
        straight = straight && (uv[1] - start[1]).length() <= 1e-10 && uv[2].length() <= 1e-10;

        for (int d = 0; d < 2; ++d) {
            const double period = surface.period(d);
            const double gap = uv[0][d] - start[0][d] - (t - t0) * start[1][d];
            const double off = std::abs(period > 0 ? std::remainder(gap, period) : gap);
            straight = straight && off <= 1e-10 * (1.0 + std::abs(start[0][d]) + std::abs(t - t0));
        }
    }

    return straight;
}

/// Distance of the surface point at these parameters from a point.
double lifted_gap(const Surface& surface, const xyz& uv, const xyz& p) {
    return surface.point(uv.x, uv.y).distance(p);
}

/// Distance a fitted pcurve is held to, that of the section and a share of the tolerance.
double pcurve_target(
    const Curve& curve,
    const Surface& surface,
    const Form& s,
    double tol
) {

    const std::pair<double, double> range = curve.domain();
    double target = 0.0;

    for (int i = 0; i <= 32; ++i) {
        const xyz p = curve.point(range.first + (range.second - range.first) * i / 32);
        target = std::max(
            target,
            lifted_gap(
                surface,
                mapped(
                    surface,
                    s,
                    {p},
                    1,
                    -1.0
                )[0],
                p
            )
        );
    }

    return target + 0.07 * tol;
}

/// A pcurve fitted through the true parameters of the section, next to a guide.
NurbsCurve guided_pcurve(
    const Curve& curve,
    const Surface& surface,
    const Form& s,
    double tol
) {

    const double t0 = curve.domain().first;
    const double t1 = curve.domain().second;
    const double target = pcurve_target(
        curve,
        surface,
        s,
        tol
    );
    std::vector<Node> nodes;
    std::vector<double> t;

    for (int i = 0; i <= 8; ++i)
        t.push_back(i < 8 ? t0 + (t1 - t0) * i / 8 : t1);

    const std::function<std::vector<double>(const std::vector<double>&)> pieces =
        [&](const std::vector<double>& keys) {
            nodes.clear();

            for (const double key : keys)
                nodes.push_back(Node{taylor(curve, key, contact + 1)});

            std::vector<double> e(keys.size() - 1, 0.0);

            for (size_t i = 0; i + 1 < keys.size(); ++i) {
                nodes[i].span = keys[i + 1] - keys[i];
                const std::vector<xyz> c = between(
                    surface,
                    s,
                    nodes[i],
                    nodes[i + 1],
                    tol
                );

                for (int j = 1; j < 16; ++j) {
                    const xyz p = curve.point(keys[i] + nodes[i].span * j / 16);
                    e[i] = std::max(e[i], lifted_gap(surface, bezier(c, j / 16.0), p));
                }
            }

            return e;
        };
    t = refine(
        t,
        pieces,
        target,
        2 * contact
    );
    const NurbsCurve guide = laid(
        nodes,
        t,
        surface,
        s,
        tol
    );
    const std::function<std::array<double, 7>(double)> row = [&](double v) {
        const xyz uv = beside(
            surface,
            s,
            curve.point(v),
            guide.point(v),
            tol
        );

        return std::array<double, 7>{0, 0, 0, uv.x, uv.y, 0, 0};
    };
    const std::function<double(const Fit&, double)> error = [&](const Fit& fit, double v) {
        return lifted_gap(surface, fit.on[0].point(v), curve.point(v));
    };

    return lightened(
        t,
        {false, true, false},
        row,
        error,
        target
    )
        .on[0];
}

/// The pcurve of an exact section on a surface, on the section's parameter.
Curve2d pcurve(
    const Curve& curve,
    const Conic* conic,
    const Surface& surface,
    double tol
) {

    const Form s = form(surface);
    const bool plane = surface.kind() == Surface::Kind::Plane;

    if (plane && curve.kind() == Curve::Kind::Nurbs)
        return Curve2d(flat_image(curve.nurbs(), s));

    const double t0 = curve.domain().first;
    const double t1 = curve.domain().second;
    Few<xyz> start;

    if (straight_pcurve(
        curve,
        surface,
        s,
        tol,
        start
    ))
        return Curve2d(
            Curve::line(
                Point(start[0] - start[1] * t0),
                Vector(start[1]),
                t0,
                t1
            )
        );

    if (plane)
        return Curve2d(flat_conic(
            *conic,
            s,
            t0,
            t1
        ));

    return Curve2d(guided_pcurve(
        curve,
        surface,
        s,
        tol
    ));
}

/// A section swept by an angle over the rulings or tube circles of a surface, in two branches.
struct Pencil {
    std::function<double(double)>
        discriminant; // Positive at an angle where both branches are real.
    std::function<xyz(double, int)>
        point; // Point at an angle on branch -1 or 1, or between them on 0.
    std::function<Conic(double)> ruling =
        nullptr; // The swept line at an angle, where lines are swept.
};

/// The rulings of a cylinder or cone cut by another quadric.
struct Rulings {
    Form swept; // The cylinder or cone.
    Quadric other; // The quadric that cuts it.

    /// The ruling at an angle as a line.
    Conic ruling(double angle) const {

        const bool cone = swept.kind == FormKind::Cone;
        const xyz across = swept.frame.x * std::cos(angle) + swept.frame.y * std::sin(angle);
        xyz from = swept.centre();
        xyz along = swept.frame.z;

        if (cone)
            along = across * std::sin(swept.angle) + swept.frame.z * std::cos(swept.angle);
        else
            from = from + across * swept.radius;

        return {ConicKind::Line, {from, along, {}, {}}};
    }

    /// Coefficients of the quadric along a ruling, the square first.
    std::array<double, 3> terms(const Axes& line) const {

        const double square = line.x.dot(other.apply(line.x));
        const double linear = 2 * line.x.dot(other.apply(line.o - other.c));

        return {square, linear, other.value(line.o)};
    }

    double discriminant(double angle) const {

        const std::array<double, 3> k = terms(ruling(angle).frame);

        return k[1] * k[1] - 4 * k[0] * k[2];
    }

    /// Point on a branch, on a ruling both surfaces share the limit of the points next to it.
    xyz point(double angle, int branch) const {

        const Axes line = ruling(angle).frame;
        const xyz from = line.o - other.c;
        std::array<double, 3> k = terms(line);
        const double largest = std::max({std::abs(k[0]), std::abs(k[1]), std::abs(k[2])});

        if (largest <= 1e-8 * (1.0 + from.dot(from) + std::abs(other.r2))) {
            const std::array<double, 3> before = terms(ruling(angle - 1e-4).frame);
            const std::array<double, 3> after = terms(ruling(angle + 1e-4).frame);
            k = {after[0] - before[0], after[1] - before[1], after[2] - before[2]};
        }

        const double root = std::sqrt(std::max(k[1] * k[1] - 4 * k[0] * k[2], 0.0));
        double along = infinity;

        if (std::abs(k[0]) > 1e-14)
            along = (-k[1] + branch * root) / (2 * k[0]);
        else if (branch > 0)
            along = -k[2] / k[1];

        return line.o + line.x * along;
    }
};

/// The pencil of a cylinder's or cone's rulings on another quadric.
Pencil ruled(const Form& swept, const Form& other) {

    const Rulings rulings{swept, quadric(other)};
    Pencil pencil;
    pencil.discriminant = [rulings](double angle) {
        return rulings.discriminant(angle);
    };
    pencil.point = [rulings](double angle, int branch) {
        return rulings.point(angle, branch);
    };
    pencil.ruling = [rulings](double angle) {
        const Axes line = rulings.ruling(angle).frame;
        const Axes about = Axes::about(line.o, line.x);

        return Conic{ConicKind::Line, {line.o, line.x, about.x, about.y}};
    };

    return pencil;
}

/// The tube circles of a torus cut by a plane.
struct Tubes {
    Form torus; // The torus.
    Form plane; // The plane.

    /// Height of a tube circle over the plane as terms of cos v, sin v and 1.
    std::array<double, 3> terms(double u) const {

        const xyz n = plane.frame.z;
        const double across = n.dot(torus.frame.x * std::cos(u) + torus.frame.y * std::sin(u));
        const double height = torus.radius * across + (torus.frame.o - plane.frame.o).dot(n);

        return {torus.minor * across, torus.minor * n.dot(torus.frame.z), height};
    }

    double discriminant(double u) const {

        const std::array<double, 3> k = terms(u);

        return k[0] * k[0] + k[1] * k[1] - k[2] * k[2];
    }

    xyz point(double u, int branch) const {

        const std::array<double, 3> k = terms(u);
        const double half = std::acos(std::clamp(-k[2] / std::hypot(k[0], k[1]), -1.0, 1.0));
        double turned = branch * half;

        if (!branch)
            turned = half < 0.5 * Tolerance::PI ? 0.0 : Tolerance::PI;

        const double v = std::atan2(k[1], k[0]) + turned;
        const xyz across = torus.frame.x * std::cos(u) + torus.frame.y * std::sin(u);
        const xyz ring = torus.frame.o + across * (torus.radius + torus.minor * std::cos(v));

        return ring + torus.frame.z * (torus.minor * std::sin(v));
    }
};

/// The pencil of a torus's tube circles on a plane.
Pencil tubes(const Form& torus, const Form& plane) {

    const Tubes circles{torus, plane};
    Pencil pencil;
    pencil.discriminant = [circles](double u) {
        return circles.discriminant(u);
    };
    pencil.point = [circles](double u, int branch) {
        return circles.point(u, branch);
    };

    return pencil;
}

int control_count(const Curve& curve) {
    return curve.kind() == Curve::Kind::Nurbs ? curve.nurbs().cv_count() : 0;
}

/// Largest sampled distance of the surface points under a pcurve from the section.
double deviation(const Curve& curve, const Curve2d& on, const Surface& surface) {

    const std::pair<double, double> range = curve.domain();
    const int n = 16 * std::max({8, control_count(curve), control_count(on)});
    double worst = 0.0;

    for (int i = 0; i <= n; ++i) {
        const double t = range.first + (range.second - range.first) * i / n;
        worst = std::max(worst, lifted_gap(surface, on.point(t), curve.point(t)));
    }

    return worst;
}

/// Whether a point lies in a box a hundredth larger, within the tolerance.
bool in_box(const AABB& box, const xyz& p, double tol) {
    return std::abs(p.x - box.cx) <= 1.01 * box.hx + tol &&
        std::abs(p.y - box.cy) <= 1.01 * box.hy + tol &&
        std::abs(p.z - box.cz) <= 1.01 * box.hz + tol;
}

/// Whether the chord of two points may pass such a box.
bool passes_box(
    const AABB& box,
    const xyz& p,
    const xyz& q,
    double tol
) {

    if (std::min(p.x, q.x) > box.cx + 1.01 * box.hx + tol ||
        std::max(p.x, q.x) < box.cx - 1.01 * box.hx - tol)
        return false;

    if (std::min(p.y, q.y) > box.cy + 1.01 * box.hy + tol ||
        std::max(p.y, q.y) < box.cy - 1.01 * box.hy - tol)
        return false;

    return !(
        std::min(p.z, q.z) > box.cz + 1.01 * box.hz + tol ||
            std::max(p.z, q.z) < box.cz - 1.01 * box.hz - tol
    );
}

/// Corner of a box by the bits of its index.
xyz box_corner(const xyz& lo, const xyz& hi, int i) {
    return {i & 1 ? hi.x : lo.x, i & 2 ? hi.y : lo.y, i & 4 ? hi.z : lo.z};
}

/// Whether a circle or ellipse stays outside the common box of two surfaces or runs around it.
bool misses_boxes(
    const Conic& c,
    const AABB& a,
    const AABB& b,
    double tol
) {

    xyz lo;
    xyz hi;
    lo.x = std::max(a.cx - 1.01 * a.hx, b.cx - 1.01 * b.hx) - tol;
    lo.y = std::max(a.cy - 1.01 * a.hy, b.cy - 1.01 * b.hy) - tol;
    lo.z = std::max(a.cz - 1.01 * a.hz, b.cz - 1.01 * b.hz) - tol;
    hi.x = std::min(a.cx + 1.01 * a.hx, b.cx + 1.01 * b.hx) + tol;
    hi.y = std::min(a.cy + 1.01 * a.hy, b.cy + 1.01 * b.hy) + tol;
    hi.z = std::min(a.cz + 1.01 * a.hz, b.cz + 1.01 * b.hz) + tol;

    if (lo.x > hi.x || lo.y > hi.y || lo.z > hi.z)
        return true;

    const xyz& o = c.frame.o;
    const xyz& x = c.frame.x;
    const xyz& y = c.frame.y;
    const xyz& z = c.frame.z;
    const double r1 = c.radius;
    const double r2 = c.kind == ConicKind::Circle ? c.radius : c.minor;
    const xyz mid = (lo + hi) * 0.5;
    const xyz half = (hi - lo) * 0.5;

    if (std::abs((mid - o).dot(z)) >
        std::abs(z.x) * half.x + std::abs(z.y) * half.y + std::abs(z.z) * half.z)
        return true;

    const xyz span{
        std::hypot(r1 * x.x, r2 * y.x),
        std::hypot(r1 * x.y, r2 * y.y),
        std::hypot(r1 * x.z, r2 * y.z)
    };

    for (int d = 0; d < 3; ++d)
        if (o[d] + span[d] < lo[d] || o[d] - span[d] > hi[d])
            return true;

    if (!(r1 > tol && r2 > tol))
        return false;

    double far = 0.0;

    for (int i = 0; i < 8; ++i) {
        const xyz d = box_corner(lo, hi, i) - o;
        far = std::max(far, std::hypot(d.dot(x) / r1, d.dot(y) / r2));
    }

    return far < 1.0 - tol / std::min(r1, r2);
}

/// Whether a point lies on a conic within the tolerance.
bool on_conic(const Conic& c, const xyz& p, double tol) {
    return (c.point(c.parameter(p)) - p).length() <= tol;
}

/// Whether every eighth sample lies on a conic.
bool holds_samples(const Conic& c, const std::vector<xyz>& samples, double tol) {

    for (size_t i = 0; i < samples.size(); i += 8)
        if (!on_conic(c, samples[i], tol))
            return false;

    return true;
}

/// Whether two conics are one within the tolerance.
bool same_conic(const Conic& k, const Conic& c, double tol) {

    if (k.kind != c.kind || !(std::abs(k.radius - c.radius) <= tol) ||
        !(std::abs(k.minor - c.minor) <= tol))
        return false;

    const xyz d = c.frame.o - k.frame.o;

    if (c.kind == ConicKind::Line) {
        const xyz turned = k.frame.x.cross(c.frame.x);

        return d.cross(k.frame.x).length() <= tol && turned.length() <= 1e-9;
    }

    if (!(d.length() <= tol) || !(k.frame.z.cross(c.frame.z).length() <= 1e-9))
        return false;

    if (c.kind == ConicKind::Circle)
        return true;

    if (!(k.frame.x.cross(c.frame.x).length() <= 1e-9))
        return false;

    return c.closed() || k.frame.x.dot(c.frame.x) > 0;
}

/// Whether nine points of a fitted section lie on a conic.
bool lies_on_conic(const Section& s, const Conic& c, double tol) {

    if (s.curve.kind() != Curve::Kind::Nurbs)
        return false;

    const std::pair<double, double> range = s.curve.domain();

    for (int i = 0; i <= 8; ++i)
        if (!on_conic(c, s.curve.point(range.first + (range.second - range.first) * i / 8), tol))
            return false;

    return true;
}

bool earlier(const std::pair<double, xyz>& l, const std::pair<double, xyz>& r) {
    return l.first < r.first;
}

/// Key between lo and hi where a function is least, by golden section.
double least_key(const std::function<double(double)>& f, double lo, double hi) {

    for (int it = 0; it < 80; ++it) {
        const double m1 = hi - golden * (hi - lo);
        const double m2 = lo + golden * (hi - lo);

        if (f(m1) < f(m2))
            hi = m2;
        else
            lo = m1;
    }

    return 0.5 * (lo + hi);
}

/// Return one of a point's two parameters on a surface.
double surface_parameter(const Surface& s, int d, const xyz& p) {

    const std::pair<double, double> uv = parameters(s, p);

    if (d != 0)
        return uv.second;

    return uv.first;
}

/// Return whether a point lies within the tolerance of a pole or apex of a surface.
bool near_singular(const Surface& s, const xyz& p, double tol) {

    for (const xyz& q : singular(s))
        if ((p - q).length() <= tol)
            return true;

    return false;
}

/// One domain-boundary or periodic-seam iso-curve of a surface.
struct IsoTarget {
    const Surface* s; // The surface.
    int d; // Parameter direction (0 or 1).
    double target; // Target parameter value.
    double sign; // +1 for a local minimum of the offset, -1 for a local maximum.
};

/// Signed parameter offset of a point from an iso-curve target, wrapped when periodic.
double iso_offset(const IsoTarget& iso, const xyz& p) {

    const double w = surface_parameter(*iso.s, iso.d, p);
    const double period = iso.s->period(iso.d);

    if (period > 0.0)
        return std::remainder(w - iso.target, period);

    return w - iso.target;
}

/// Distance in space from a point to the nearest point on a surface's target iso-curve.
double iso_gap(const IsoTarget& iso, const xyz& p) {

    std::pair<double, double> uv = parameters(*iso.s, p);

    if (iso.d == 0)
        uv.first = iso.target;
    else
        uv.second = iso.target;

    return (xyz(iso.s->point(uv.first, uv.second)) - p).length();
}

/// Key between lo and hi where the signed offset reaches its extremum, by slope bisection.
double extremum_key(
    const std::function<xyz(double)>& at,
    const IsoTarget& iso,
    double lo,
    double hi
) {

    const double h = 1e-5 * std::max(1.0, hi - lo);

    for (int it = 0; it < 60; ++it) {
        const double mid = 0.5 * (lo + hi);
        const double slope = iso.sign *
            (iso_offset(iso, at(mid + h)) - iso_offset(iso, at(mid - h)));

        if (slope < 0.0)
            lo = mid;
        else
            hi = mid;
    }

    return 0.5 * (lo + hi);
}

/// Collect the periodic-seam iso-curves of two curved surfaces.
std::vector<IsoTarget> collect_iso_targets(const Surface& sa, const Surface& sb) {

    std::vector<IsoTarget> targets;
    const std::array<const Surface*, 2> surfaces = {&sa, &sb};

    for (const Surface* s : surfaces) {
        if (s->kind() == Surface::Kind::Plane)
            continue;

        for (int d = 0; d < 2; ++d) {
            const std::pair<double, double> dom = s->domain(d);
            const double period = s->period(d);

            if (!(period > 0.0) || !(dom.second - dom.first > 0.9 * period))
                continue;

            targets.push_back({s, d, dom.first, 1.0});

            if (dom.first < -1e-6 && dom.second > 1e-6)
                targets.push_back({s, d, 0.0, 1.0});
        }
    }

    return targets;
}

struct Builder;
void plane_quadric(
    const Form& plane,
    const Form& other,
    double tol,
    Builder& out
);

/// The sections of two surfaces as they are found.
struct Builder {
    const Surface& sa; // First surface.
    const Surface& sb; // Second surface.
    Form a; // Numbers of the first surface.
    Form b; // Numbers of the second surface.
    double tol; // Tolerance.
    Result result; // Sections and points so far.
    std::vector<Conic> conics; // Conics found in fitted sections.
    std::vector<Conic>* collect =
        nullptr; // Where curve() leaves its conics instead of making sections.
    std::vector<xyz> specks; // Points a sweep met that may stand alone.
    std::function<bool(const Curve&)> wanted; // Refuses conics nobody needs.

    /// Largest distance of a point from the two surfaces.
    double off(const xyz& p) const {
        return std::max(std::abs(a.distance(p)), std::abs(b.distance(p)));
    }

    /// The parameters where an open section passes the boxes of both surfaces' domains.
    std::pair<double, double> reach(const Conic& c) const {

        std::pair<double, double> range = {-infinity, infinity};

        for (const Surface* s : {&sa, &sb}) {
            const AABB box = s->aabb();
            std::pair<double, double> own = {infinity, -infinity};

            for (int i = 0; i < 8; ++i) {
                const double x = box.cx + (i & 1 ? box.hx : -box.hx);
                const double y = box.cy + (i & 2 ? box.hy : -box.hy);
                const double z = box.cz + (i & 4 ? box.hz : -box.hz);
                const double t = c.parameter(xyz{x, y, z});
                own = {std::min(own.first, t), std::max(own.second, t)};
            }

            range = {std::max(range.first, own.first), std::min(range.second, own.second)};
        }

        return range;
    }

    /// Narrow the range of a parabola or hyperbola to both boxes, false when it misses them.
    bool narrow(const Conic& c, std::pair<double, double>& range) const {

        const std::array<AABB, 2> boxes = {sa.aabb(), sb.aabb()};
        const double start = range.first;
        const double length = range.second - range.first;
        const int n = 4000;
        int first = n + 1;
        int last = -1;

        for (int i = 0; i <= n; ++i) {
            const xyz p = c.point(start + length * i / n);

            if (!in_box(boxes[0], p, tol) || !in_box(boxes[1], p, tol))
                continue;

            first = std::min(first, i);
            last = i;
        }

        if (last <= first)
            return false;

        range.first = start + length * std::max(first - 1, 0) / n;
        range.second = start + length * std::min(last + 1, n) / n;

        return true;
    }

    /// Add a conic section over the part that may lie in both domains.
    void curve(const Conic& c, bool tangent = false) {

        if (collect) {
            collect->push_back(c);

            return;
        }

        if (c.closed() &&
            misses_boxes(
                c,
                sa.aabb(),
                sb.aabb(),
                tol
            ))
            return;

        std::pair<double, double> range = {0.0, Tolerance::TWO_PI};

        if (!c.closed())
            range = reach(c);

        if (!(range.second > range.first))
            return;

        if (!c.closed() && c.kind != ConicKind::Line && !narrow(c, range))
            return;

        const Point o(c.frame.o);
        const Vector x(c.frame.x);
        const Vector y(c.frame.y);
        Curve section;

        switch (c.kind) {
        case ConicKind::Line:
            section = Curve::line(
                o,
                x,
                range.first,
                range.second
            );
            break;
        case ConicKind::Circle:
            section = Curve::circle(
                o,
                x,
                y,
                c.radius
            );
            break;
        case ConicKind::Ellipse:
            section = Curve::ellipse(
                o,
                x,
                y,
                c.radius,
                c.minor
            );
            break;
        case ConicKind::Parabola:
            section = Curve::parabola(
                o,
                x,
                y,
                c.radius,
                range.first,
                range.second
            );
            break;
        default:
            section = Curve::hyperbola(
                o,
                x,
                y,
                c.radius,
                c.minor,
                range.first,
                range.second
            );
        }

        add(section, &c, tangent);
    }

    /// Parameters where a section passes a pole or an apex, in order.
    std::vector<double> singular_cuts(const Curve& whole) const {

        const double slack = 1e-9 * (whole.domain().second - whole.domain().first);
        std::vector<double> cuts;

        for (const Surface* s : {&sa, &sb})
            for (const xyz& q : singular(*s)) {
                const double t = whole.closest_parameter(Point(q));

                if ((whole.point(t) - q).length() <= tol)
                    cuts.push_back(t);
            }

        std::sort(cuts.begin(), cuts.end());
        std::vector<double> kept;

        for (const double t : cuts)
            if (kept.empty() || !(t - kept.back() < slack))
                kept.push_back(t);

        return kept;
    }

    /// Add a section, cut where it passes a pole or an apex.
    void add(const Curve& whole, const Conic* c, bool tangent) {

        const double t0 = whole.domain().first;
        const double t1 = whole.domain().second;
        const double period = whole.period();
        const double slack = 1e-9 * (t1 - t0);
        std::vector<double> cuts = singular_cuts(whole);
        std::vector<std::pair<double, double>> pieces;

        if (cuts.empty())
            pieces.push_back({t0, t1});
        else if (period > 0 && whole.is_closed()) {
            cuts.push_back(cuts[0] + period);

            for (size_t i = 0; i + 1 < cuts.size(); ++i)
                pieces.push_back({cuts[i], cuts[i + 1]});
        } else {
            cuts.insert(cuts.begin(), t0);
            cuts.push_back(t1);

            for (size_t i = 0; i + 1 < cuts.size(); ++i)
                if (cuts[i + 1] - cuts[i] > slack)
                    pieces.push_back({cuts[i], cuts[i + 1]});
        }

        for (const std::pair<double, double>& part : pieces) {
            Curve section = whole;

            if (pieces.size() > 1 || part.first != t0 || part.second != t1)
                section.set_domain(part.first, part.second);

            piece(section, c, tangent);
        }
    }

    /// Add one piece of an exact section with its pcurves.
    void piece(const Curve& section, const Conic* c, bool tangent) {

        if (wanted && !wanted(section))
            return;

        const Curve2d on_a = pcurve(
            section,
            c,
            sa,
            tol
        );
        const Curve2d on_b = pcurve(
            section,
            c,
            sb,
            tol
        );
        const double deviation_a = deviation(section, on_a, sa);
        const double deviation_b = deviation(section, on_b, sb);
        result.curves.push_back({section, on_a, on_b, tangent, 0.0, deviation_a, deviation_b});
    }

    /// The conic a planar run of samples lies on, cut from the first quadric by their plane.
    bool planar_conic(const std::vector<xyz>& samples, Conic& conic) {

        for (const FormKind kind : {a.kind, b.kind})
            if (kind == FormKind::Plane || kind == FormKind::Torus)
                return false;

        const int m = static_cast<int>(samples.size()) - 1;
        const xyz p0 = samples[m / 6];
        const xyz chord = samples[5 * m / 6] - p0;
        const xyz lift = (samples[m / 2] - p0).cross(chord);
        const xyz normal = unit(lift);

        if (!(lift.length() > 1e-2 * chord.dot(chord)))
            return false;

        for (int i = 0; i <= m; i += 8)
            if (!(std::abs((samples[i] - p0).dot(normal)) <= tol))
                return false;

        std::vector<Conic> found;
        Builder probe{sa, sb, a, b, tol, {}, {}, &found, {}, {}};
        plane_quadric(
            {FormKind::Plane, Axes::about(p0, normal)},
            a,
            tol,
            probe
        );

        for (const Conic& c : found) {
            bool on = true;

            for (int i = 0; i <= m && on; i += 8) {
                const double t = c.closed() ? Tolerance::TWO_PI * i / m : c.parameter(samples[i]);
                on = std::abs(b.distance(c.point(t))) <= 0.1 * tol && on_conic(c, samples[i], tol);
            }

            if (on) {
                conic = c;

                return true;
            }
        }

        return false;
    }

    /// Add a conic a fitted section turned out to be, in place of fitted sections on it.
    void add_conic(const Conic& c) {

        for (const Conic& known : conics)
            if (same_conic(known, c, tol))
                return;

        std::erase_if(result.curves, [&](const Section& s) {
            return lies_on_conic(s, c, tol);
        });
        conics.push_back(c);
        curve(c);
    }

    /// Ends of a sampled section and its keys at a pole or an apex, with the points there.
    std::vector<std::pair<double, xyz>> singular_stops(
        const std::function<xyz(double)>& at,
        double k0,
        double k1,
        const std::vector<xyz>& samples
    ) const {

        const int m = static_cast<int>(samples.size()) - 1;
        std::vector<std::pair<double, xyz>> stops = {{k0, samples[0]}, {k1, samples[m]}};

        for (const Surface* s : {&sa, &sb})
            for (const xyz& q : singular(*s)) {
                const std::function<double(double)> gap = [&](double key) {
                    return (at(key) - q).length();
                };

                if ((samples[0] - q).length() <= tol)
                    stops[0].second = q;

                for (int i = 1; i < m; ++i) {
                    const double here = (samples[i] - q).length();

                    if (here > (samples[i - 1] - q).length() ||
                        here >= (samples[i + 1] - q).length())
                        continue;

                    if (here > 4 * (samples[i + 1] - samples[i - 1]).length())
                        continue;

                    const double lo = k0 + (k1 - k0) * (i - 1) / m;
                    const double hi = k0 + (k1 - k0) * (i + 1) / m;
                    const double key = least_key(gap, lo, hi);

                    if (gap(key) <= tol && key > k0 && key < k1)
                        stops.push_back({key, q});
                }

                if ((samples[m] - q).length() <= tol)
                    stops[1].second = q;
            }

        std::sort(stops.begin(), stops.end(), earlier);

        return stops;
    }

    /// Append a stop if it does not duplicate any key or point already held.
    void append_distinct_stop(
        double key,
        const xyz& p,
        double span,
        std::vector<std::pair<double, xyz>>& stops
    ) const {

        for (const std::pair<double, xyz>& held : stops)
            if (std::abs(key - held.first) <= 1e-6 * span ||
                (p - held.second).length() <= 10.0 * tol)
                return;

        stops.push_back({key, p});
    }

    /// Scan one target iso-curve for interior keys where a sampled section tangentially grazes it.
    void scan_grazing_target(
        const std::function<xyz(double)>& at,
        double k0,
        double k1,
        const std::vector<xyz>& samples,
        IsoTarget iso,
        std::vector<std::pair<double, xyz>>& stops
    ) const {

        const int m = static_cast<int>(samples.size()) - 1;
        const Surface& s = *iso.s;
        const double period = s.period(iso.d);

        for (int i = 1; i < m; ++i) {
            if (near_singular(s, samples[i - 1], 10.0 * tol) ||
                near_singular(s, samples[i], 10.0 * tol) ||
                near_singular(s, samples[i + 1], 10.0 * tol))
                continue;

            const double d0 = iso_offset(iso, samples[i - 1]);
            const double d1 = iso_offset(iso, samples[i]);
            const double d2 = iso_offset(iso, samples[i + 1]);

            if (period > 0.0 && !(std::abs(d0) < 0.25 * period &&
                std::abs(d1) < 0.25 * period && std::abs(d2) < 0.25 * period))
                continue;

            const bool is_min = d1 <= d0 && d1 <= d2 && (d1 < d0 || d1 < d2);
            const bool is_max = d1 >= d0 && d1 >= d2 && (d1 > d0 || d1 > d2);

            if (!is_min && !is_max)
                continue;

            if (iso_gap(iso, samples[i]) > tol + 2.0 * (samples[i + 1] - samples[i - 1]).length())
                continue;

            iso.sign = 1.0;

            if (is_max)
                iso.sign = -1.0;

            const double key = extremum_key(
                at,
                iso,
                k0 + (k1 - k0) * (i - 1) / m,
                k0 + (k1 - k0) * (i + 1) / m
            );
            const xyz p = polished(a, b, at(key));

            if (key > k0 && key < k1 && iso_gap(iso, p) <= tol &&
                iso_gap(iso, samples[std::max(0, i - 3)]) > 2.0 * tol &&
                iso_gap(iso, samples[std::min(m, i + 3)]) > 2.0 * tol)
                append_distinct_stop(
                    key,
                    p,
                    k1 - k0,
                    stops
                );
        }
    }

    /// Add a section given by its points, as a conic where it is planar, otherwise fitted.
    void fitted(const std::function<xyz(double)>& at, double k0, double k1) {

        const int m = 512;
        std::vector<xyz> samples(m + 1);

        for (int i = 0; i <= m; ++i)
            samples[i] = at(k0 + (k1 - k0) * i / m);

        bool still = true;
        bool finite = true;

        for (const xyz& p : samples) {
            still = still && !((p - samples[0]).length() > tol);
            finite = finite && std::isfinite(p.x + p.y + p.z);
        }

        if (still)
            specks.push_back(samples[0]);

        if (still || !finite)
            return;

        for (const Conic& c : conics)
            if (holds_samples(c, samples, tol))
                return;

        Conic conic;

        if (planar_conic(samples, conic)) {
            add_conic(conic);

            return;
        }

        std::vector<std::pair<double, xyz>> stops = singular_stops(
            at,
            k0,
            k1,
            samples
        );
        const std::vector<IsoTarget> targets = collect_iso_targets(sa, sb);

        for (const IsoTarget& iso : targets)
            scan_grazing_target(
                at,
                k0,
                k1,
                samples,
                iso,
                stops
            );

        std::sort(stops.begin(), stops.end(), earlier);

        for (size_t i = 0; i + 1 < stops.size(); ++i)
            stretch(at, stops[i], stops[i + 1]);
    }

    /// Fit the section from one point to another and add it with its pcurves.
    void stretch(
        const std::function<xyz(double)>& at,
        const std::pair<double, xyz>& from,
        const std::pair<double, xyz>& to
    );

    /// Add the sections of a pencil and the points it met alone.
    void sweep(const Pencil& pencil);

    /// Whether a point is the apex of either surface.
    bool apex(const xyz& p) const {

        for (const Surface* s : {&sa, &sb})
            if (s->kind() == Surface::Kind::Cone && (singular(*s)[0] - p).length() <= tol)
                return true;

        return false;
    }

    void point(const xyz& p, bool tangent) {
        result.points.push_back({Point(p), 0.0, parameters(sa, p), parameters(sb, p), tangent});
    }
};

/// A section from one point to another, run by its length.
struct SectionRun {
    const Builder& out; // The two surfaces.
    const std::function<xyz(double)>& at; // Point of the section at a key.
    double k0; // Key of the start.
    double k1; // Key of the end.
    xyz p0; // Start point.
    xyz p1; // End point.
    std::vector<double> run; // Length up to each of the even keys.
    double length = 0.0; // Whole length.
    std::vector<Node> nodes; // Nodes of the guide measured last.

    void measure() {

        const int m = 256;
        run.assign(m + 1, 0.0);
        xyz before = p0;

        for (int i = 1; i <= m; ++i) {
            const xyz p = i < m ? at(k0 + (k1 - k0) * i / m) : p1;
            run[i] = run[i - 1] + (p - before).length();
            before = p;
        }

        length = run[m];
    }

    /// Key at a length.
    double key(double l) const {

        const int m = static_cast<int>(run.size()) - 1;
        const int above = static_cast<int>(
            std::upper_bound(run.begin(), run.end(), l) - run.begin()
        );
        const int i = std::clamp(above - 1, 0, m - 1);
        double part = 0.0;

        if (run[i + 1] > run[i])
            part = (l - run[i]) / (run[i + 1] - run[i]);

        return k0 + (k1 - k0) * (i + part) / m;
    }

    /// Taylor coefficients at a length, with the sine between the normals.
    double jet(double l, int order, Few<xyz>& made) const {

        const double k = key(l);
        xyz toward;

        for (double wide = 1e-6 * (k1 - k0); wide <= 1e-2 * (k1 - k0); wide *= 10) {
            toward = at(std::min(k + wide, k1)) - at(std::max(k - wide, k0));

            if (toward.length() * (k1 - k0) >= 0.5 * wide * length)
                break;
        }

        xyz p = p0;

        if (l >= length)
            p = p1;
        else if (l > 0)
            p = at(k);

        return section(
            out.a,
            out.b,
            p,
            toward,
            order,
            made
        );
    }

    /// Direction at an end where the surfaces touch, nearest the way into the section.
    xyz touching_direction(
        const xyz& p,
        const xyz& given,
        double sine,
        bool start
    ) const {

        if (!(sine < 1e-8) || out.apex(p))
            return given;

        const xyz way = (at(key(start ? 0.1 * length : 0.9 * length)) - p) * (start ? 1.0 : -1.0);
        xyz tangent = given;
        double best = 0.0;

        for (const xyz& d : branches(out.a, out.b, p))
            for (const double sign : {-1.0, 1.0})
                if (sign * d.dot(way) > best) {
                    best = sign * d.dot(way);
                    tangent = d * sign;
                }

        return tangent;
    }

    /// Node at a length, at an end without normals carried there from a point further in.
    Node node(double l) const {

        Node made;
        const double sine = jet(l, contact, made.jet);

        if ((sine >= 0.03 && !out.apex(made.jet[0])) || (l > 0 && l < length))
            return made;

        const bool start = l <= 0;
        const xyz tangent = touching_direction(
            made.jet[0],
            made.jet[1],
            sine,
            start
        );
        const xyz p = start ? p0 : p1;
        made.jet = Few<xyz>(contact + 1, xyz{0, 0, 0});
        made.jet[0] = p;
        made.jet[1] = tangent;

        for (double f = 1e-3; f < 0.2; f *= 2) {
            Few<xyz> inner;

            if (jet(start ? f * length : length - f * length, contact + 6, inner) < 0.03)
                continue;

            double by = (p - inner[0]).length() * (start ? -1.0 : 1.0);

            for (int it = 0; it < 6; ++it) {
                const Few<xyz> moved = shifted(inner, by);
                by += (p - moved[0]).dot(moved[1]);
            }

            made.jet = shifted(inner, by);
            made.jet.count = contact + 1;
            made.jet[0] = p;
            break;
        }

        return made;
    }

    /// Controls of the piece between two nodes, its span set to its own length.
    std::vector<xyz> piece(Node& from, const Node& to) const {

        const double chord = (to.jet[0] - from.jet[0]).length();
        const std::array<Few<xyz>, 2> jets = {from.jet, to.jet};
        from.span = chord;

        for (int it = 0; it < 4; ++it) {
            const std::vector<xyz> c = controls(std::array<double, 2>{0.0, from.span}, jets);
            const std::span<const xyz> all(c);
            double measured = 0.0;

            for (int i = 0; i < 8; ++i)
                for (const double g : {-1.0, 1.0}) {
                    const double f = (i + 0.5 + g * 0.5 / std::sqrt(3.0)) / 8;
                    const xyz rate = bezier(all.subspan(1), f) - bezier(all.first(c.size() - 1), f);
                    measured += rate.length() * (c.size() - 1.0) / 16;
                }

            from.span = std::clamp(measured, chord, 2 * chord);
        }

        return controls(std::array<double, 2>{0.0, from.span}, jets);
    }

    /// Largest distance of each guide piece from the surfaces and of its pcurves from it.
    std::vector<double> errors(const std::vector<double>& keys) {

        nodes.clear();

        for (const double l : keys)
            nodes.push_back(node(l));

        std::vector<double> e(keys.size() - 1, 0.0);

        for (size_t n = 0; n + 1 < keys.size(); ++n) {
            const std::vector<xyz> c = piece(nodes[n], nodes[n + 1]);
            std::vector<xyz> on_a;
            std::vector<xyz> on_b;

            if (out.a.kind != FormKind::Plane)
                on_a = between(
                    out.sa,
                    out.a,
                    nodes[n],
                    nodes[n + 1],
                    out.tol
                );

            if (out.b.kind != FormKind::Plane)
                on_b = between(
                    out.sb,
                    out.b,
                    nodes[n],
                    nodes[n + 1],
                    out.tol
                );

            for (int i = 1; i < 16; ++i) {
                const xyz p = bezier(c, i / 16.0);
                e[n] = std::max(e[n], out.off(p));

                if (!on_a.empty())
                    e[n] = std::max(e[n], point_gap(out.sa, bezier(on_a, i / 16.0), p));

                if (!on_b.empty())
                    e[n] = std::max(e[n], point_gap(out.sb, bezier(on_b, i / 16.0), p));
            }
        }

        return e;
    }

    double point_gap(const Surface& surface, const xyz& uv, const xyz& p) const {
        return (surface.point(uv.x, uv.y) - p).length();
    }

    /// Knots of the guide through the nodes measured last: the running sum of their spans.
    std::vector<double> knots() const {

        std::vector<double> t = {0.0};

        for (size_t i = 1; i < nodes.size(); ++i)
            t.push_back(t.back() + nodes[i - 1].span);

        return t;
    }

    /// The guide through the nodes measured last with its pcurves on the curved surfaces.
    Fit guide(double& end) const {

        const std::array<const Surface*, 2> surfaces = {&out.sa, &out.sb};
        const std::array<const Form*, 2> forms = {&out.a, &out.b};
        const std::vector<double> t = knots();
        std::vector<Few<xyz>> jets;

        for (const Node& n : nodes)
            jets.push_back(n.jet);

        end = t.back();
        Fit made;
        made.curve = spline(t, jets);

        for (int k = 0; k < 2; ++k)
            if (forms[k]->kind != FormKind::Plane)
                made.on[k] = laid(
                    nodes,
                    t,
                    *surfaces[k],
                    *forms[k],
                    out.tol
                );

        return made;
    }

    /// The light curves through true points of the section, next to the guide measured last.
    Fit fit(double& end) const {

        const std::array<const Surface*, 2> surfaces = {&out.sa, &out.sb};
        const std::array<const Form*, 2> forms = {&out.a, &out.b};
        const std::vector<double> t = knots();
        const Fit guides = guide(end);
        std::array<bool, 2> curved;

        for (int k = 0; k < 2; ++k)
            curved[k] = forms[k]->kind != FormKind::Plane;

        const std::function<std::array<double, 7>(double)> row = [&](double v) {
            const xyz near = guides.curve.point(v);
            const xyz p = v <= 0 || v >= t.back() ? near : polished(out.a, out.b, near);
            std::array<double, 7> made{p.x, p.y, p.z};

            for (int k = 0; k < 2; ++k)
                if (curved[k]) {
                    const xyz uv = beside(
                        *surfaces[k],
                        *forms[k],
                        p,
                        guides.on[k].point(v),
                        out.tol
                    );
                    made[3 + 2 * k] = uv.x;
                    made[4 + 2 * k] = uv.y;
                }

            return made;
        };
        const std::function<double(const Fit&, double)> error = [&](const Fit& made, double v) {
            const xyz p = made.curve.point(v);
            double worst = out.off(p);

            for (int k = 0; k < 2; ++k)
                if (curved[k])
                    worst = std::max(worst, lifted_gap(*surfaces[k], made.on[k].point(v), p));

            return worst;
        };

        return lightened(
            t,
            {true, curved[0], curved[1]},
            row,
            error,
            0.07 * out.tol
        );
    }
};

void Builder::stretch(
    const std::function<xyz(double)>& at,
    const std::pair<double, xyz>& from,
    const std::pair<double, xyz>& to
) {

    SectionRun run{*this, at, from.first, to.first, from.second, to.second, {}, 0.0, {}};
    run.measure();

    if (!(run.length > tol)) {
        specks.push_back(from.second);

        return;
    }

    std::vector<double> keys;

    for (int i = 0; i <= 8; ++i)
        keys.push_back(run.length * i / 8);

    const std::function<std::vector<double>(const std::vector<double>&)> errors =
        [&run](const std::vector<double>& chosen) {
            return run.errors(chosen);
        };

    const bool hopeless = off(from.second) > 2 * tol;

    if (hopeless)
        run.errors(keys);
    else
        refine(
            keys,
            errors,
            0.07 * tol,
            2 * contact
        );

    double end = 0.0;
    Fit fit;

    if (hopeless)
        fit = run.guide(end);
    else
        fit = run.fit(end);

    Section made{Curve(fit.curve), {}, {}, false, 0.0, 0.0, 0.0};
    const int count = 16 * fit.curve.cv_count();

    for (int i = 0; i <= count; ++i)
        made.fit = std::max(made.fit, off(fit.curve.point(end * i / count)));

    if (!std::isfinite(end + made.fit))
        made.fit = infinity;

    made.on_a = a.kind == FormKind::Plane ? pcurve(
        made.curve,
        nullptr,
        sa,
        tol
    )
        : Curve2d(fit.on[0]);
    made.on_b = b.kind == FormKind::Plane ? pcurve(
        made.curve,
        nullptr,
        sb,
        tol
    )
        : Curve2d(fit.on[1]);
    made.deviation_a = deviation(made.curve, made.on_a, sa);
    made.deviation_b = deviation(made.curve, made.on_b, sb);
    result.curves.push_back(std::move(made));
}

/// A closed run of section points, cut to the keys inside the domains.
struct Chain {
    const std::function<xyz(double)>& at; // Point at a key.
    double k0; // Key of the start.
    double k1; // Key of the end.
    std::vector<double> key; // Keys sampled.
    std::vector<char> in; // Whether the point at each lies inside both boxes.
};

/// The sections of a pencil, found from its discriminant around one turn.
struct Sweep {
    static constexpr int n = 1440; // Samples of the discriminant.

    Builder& out; // Receives the sections.
    const Pencil& pencil; // The pencil.
    std::array<AABB, 2> boxes; // Boxes of both domains.
    std::vector<double> d; // Discriminant at each sample, the first again at the end.
    double top = 0.0; // Largest discriminant.
    double size = 0.0; // Largest size of the discriminant.
    std::vector<double> shared; // Angles of swept lines both surfaces share.
    std::vector<double> crossings; // Angles where two branches cross.
    std::vector<double> rise; // Angles where the discriminant turns positive.
    std::vector<double> fall; // Angles where it turns negative.

    Sweep(Builder& builder, const Pencil& swept)
        : out(builder),
        pencil(swept),
        boxes{builder.sa.aabb(), builder.sb.aabb()},
        d(n + 1) {

        for (int i = 0; i <= n; ++i)
            d[i] = pencil.discriminant(Tolerance::TWO_PI * (i % n) / n);

        top = *std::max_element(d.begin(), d.end());
        size = std::max(top, -*std::min_element(d.begin(), d.end()));
    }

    bool inside(const xyz& p) const {
        return in_box(boxes[0], p, out.tol) && in_box(boxes[1], p, out.tol);
    }

    /// Halve between two keys wherever the chord may pass the boxes, at most depth times.
    void split_chain(
        Chain& chain,
        double ka,
        const xyz& pa,
        double kb,
        const xyz& pb,
        int depth
    ) const {

        if (depth == 0 || (inside(pa) && inside(pb)))
            return;

        if (!passes_box(
            boxes[0],
            pa,
            pb,
            out.tol
        ) ||
            !passes_box(
                boxes[1],
                pa,
                pb,
                out.tol
            ))
            return;

        const double km = 0.5 * (ka + kb);
        const xyz pm = chain.at(km);
        split_chain(
            chain,
            ka,
            pa,
            km,
            pm,
            depth - 1
        );
        chain.key.push_back(km);
        chain.in.push_back(inside(pm));
        split_chain(
            chain,
            km,
            pm,
            kb,
            pb,
            depth - 1
        );
    }

    /// Sample a chain and return its last point.
    xyz sample(Chain& chain) const {

        const int m = 720;
        xyz last = chain.at(chain.k0);

        for (int i = 0; i <= m; ++i) {
            const double k = chain.k0 + (chain.k1 - chain.k0) * i / m;
            const xyz p = i ? chain.at(k) : last;

            if (i)
                split_chain(
                    chain,
                    chain.key.back(),
                    last,
                    k,
                    p,
                    12
                );

            chain.key.push_back(k);
            chain.in.push_back(inside(p));
            last = p;
        }

        return last;
    }

    /// Key where a run passes out of the boxes, between a key inside and one outside.
    double edge(const std::function<xyz(double)>& at, double within, double beyond) const {

        for (int it = 0; it < 50; ++it) {
            const double middle = 0.5 * (within + beyond);

            if (inside(at(middle)))
                within = middle;
            else
                beyond = middle;
        }

        return within;
    }

    /// Fit the parts of a run inside the boxes, joined over the start on an uncut torus.
    void add_chain(
        const std::function<xyz(double)>& at,
        double k0,
        double k1,
        bool cut
    ) {

        Chain chain{at, k0, k1, {}, {}};
        const xyz last = sample(chain);
        const std::vector<double>& key = chain.key;
        const std::vector<char>& in = chain.in;

        if (std::find(in.begin(), in.end(), 0) == in.end()) {
            out.fitted(at, k0, k1);

            return;
        }

        size_t head = 0;
        size_t tail = key.size();
        const bool torus = out.a.kind == FormKind::Torus || out.b.kind == FormKind::Torus;

        if (!cut && torus && in.front() && in.back() && (at(k0) - last).length() <= out.tol) {
            while (in[head])
                ++head;

            while (in[tail - 1])
                --tail;

            const double start = edge(at, key[tail], key[tail - 1]) - (k1 - k0);
            out.fitted(at, start, edge(at, key[head - 1], key[head]));
        }

        for (size_t i = head; i < tail; ++i) {
            if (!in[i] || (i > 0 && in[i - 1]))
                continue;

            size_t j = i;

            while (j + 1 < key.size() && in[j + 1])
                ++j;

            if (j > i) {
                const double start = i > 0 ? edge(at, key[i], key[i - 1]) : k0;
                const double end = j + 1 < key.size() ? edge(at, key[j], key[j + 1]) : k1;
                out.fitted(at, start, end);
            }

            i = j;
        }
    }

    /// Fit a closed run over a turn of its key, cut at the given keys.
    void add_arcs(const std::function<xyz(double)>& at, std::vector<double> cuts) {

        std::sort(cuts.begin(), cuts.end());

        if (cuts.empty()) {
            add_chain(
                at,
                0.0,
                Tolerance::TWO_PI,
                false
            );

            return;
        }

        cuts.push_back(cuts[0] + Tolerance::TWO_PI);

        for (size_t i = 0; i + 1 < cuts.size(); ++i)
            add_chain(
                at,
                cuts[i],
                cuts[i + 1],
                true
            );
    }

    /// Angle where the discriminant changes sign.
    double zero(double lo, double hi) const {

        for (int it = 0; it < 100; ++it) {
            const double mid = 0.5 * (lo + hi);

            if ((pencil.discriminant(mid) < 0) == (pencil.discriminant(lo) < 0))
                lo = mid;
            else
                hi = mid;
        }

        return 0.5 * (lo + hi);
    }

    /// Angle where the discriminant is least (sign 1) or largest (sign -1).
    double turning(double lo, double hi, double sign) const {

        for (int it = 0; it < 60; ++it) {
            const double mid = 0.5 * (lo + hi);
            const double slope = sign *
                (pencil.discriminant(mid + 1e-5) - pencil.discriminant(mid - 1e-5));

            if (slope < 0)
                lo = mid;
            else
                hi = mid;
        }

        return 0.5 * (lo + hi);
    }

    /// Whether the discriminant is zero up to its rounding, shown by its scatter about the angle.
    bool touching(double angle) const {

        const double least = pencil.discriminant(angle);
        double noise = 0.0;

        for (int k = -4; k <= 4; ++k)
            noise = std::max(noise, std::abs(pencil.discriminant(angle + k * 1e-11) - least));

        return std::abs(least) <= 8 * noise + 64 * std::numeric_limits<double>::epsilon() * size;
    }

    /// Whether one of the angles lies nearer than gap, whole turns apart included.
    static bool holds_angle(const std::vector<double>& angles, double angle, double gap) {

        for (const double other : angles)
            if (std::abs(std::remainder(angle - other, Tolerance::TWO_PI)) < gap)
                return true;

        return false;
    }

    /// Whether a swept line both surfaces share lies at the angle.
    bool along(double angle) const {
        return holds_angle(shared, angle, 1e-6);
    }

    /// Point on a branch, at a crossing the one point between both.
    xyz branch_point(double angle, int branch) const {
        return pencil.point(angle, holds_angle(crossings, angle, 1e-12) ? 0 : branch);
    }

    /// Add the swept lines on the other surface, tangent where the surfaces touch along them.
    void add_lines() {

        if (!pencil.ruling || out.a.kind == FormKind::Sphere || out.b.kind == FormKind::Sphere)
            return;

        for (int i = 0; i < n; ++i) {
            const double here = std::abs(d[i]);

            if (here > std::abs(d[i > 0 ? i - 1 : n - 1]) || here >= std::abs(d[i + 1]) ||
                here > 1e-6 * size)
                continue;

            const double angle = turning(
                Tolerance::TWO_PI * (i - 1) / n,
                Tolerance::TWO_PI * (i + 1) / n,
                d[i + 1] < 0 ? -1.0 : 1.0
            );
            const Conic line = pencil.ruling(angle);
            const std::pair<double, double> range = out.reach(line);
            const double length = range.second - range.first;
            bool on = length > std::sqrt(out.tol);

            for (int k = 0; k <= 8 && on; ++k)
                on = out.off(line.point(range.first + length * k / 8)) <= 0.1 * out.tol;

            if (!on)
                continue;

            shared.push_back(angle);
            Few<xyz> jet;
            const double near = section(
                out.a,
                out.b,
                line.point(range.first + 0.3 * length),
                line.frame.x,
                1,
                jet
            );
            const double far = section(
                out.a,
                out.b,
                line.point(range.first + 0.6 * length),
                line.frame.x,
                1,
                jet
            );
            out.curve(line, std::max(near, far) <= 1e-6);
        }
    }

    /// Note the crossing or narrow gap where the discriminant falls to zero and rises again.
    void add_dip(double lo, double hi) {

        const double angle = turning(lo, hi, 1.0);

        if (along(angle))
            return;

        const double least = pencil.discriminant(angle);
        const double gap = (pencil.point(angle, 1) - pencil.point(angle, -1)).length();
        const bool met = (touching(angle) && gap <= std::sqrt(out.tol)) ||
            (least >= 0 && gap <= out.tol);

        if (met && out.off(pencil.point(angle, 0)) <= out.tol)
            crossings.push_back(turn(angle));
        else if (least < 0) {
            fall.push_back(zero(lo, angle));
            rise.push_back(zero(angle, hi));
        }
    }

    /// Note the small loop or lone point where the discriminant rises to zero and falls again.
    void add_bump(double lo, double hi) {

        const double angle = turning(lo, hi, -1.0);
        const xyz p = pencil.point(angle, 0);

        if (pencil.discriminant(angle) > 0) {
            rise.push_back(zero(lo, angle));
            fall.push_back(zero(angle, hi));
        } else if (std::isfinite(p.x) && inside(p))
            out.specks.push_back(p);
    }

    /// Find the crossings and the zeros of the discriminant.
    void find_zeros() {

        for (int i = 0; i < n; ++i) {
            const double before = d[i > 0 ? i - 1 : n - 1];
            const double after = d[i + 1];
            const double lo = Tolerance::TWO_PI * (i - 1) / n;
            const double hi = Tolerance::TWO_PI * (i + 1) / n;
            const bool least = d[i] >= 0 && before >= d[i] && after > d[i];

            if (least && before >= 0 && after >= 0 && d[i] <= 1e-4 * top)
                add_dip(lo, hi);
            else if (d[i] < 0 && before <= d[i] && after < d[i])
                add_bump(lo, hi);
        }

        for (int i = 0; i < n; ++i) {
            if (d[i] < 0 && d[i + 1] >= 0)
                rise.push_back(zero(Tolerance::TWO_PI * i / n, Tolerance::TWO_PI * (i + 1) / n));

            if (d[i] >= 0 && d[i + 1] < 0)
                fall.push_back(zero(Tolerance::TWO_PI * i / n, Tolerance::TWO_PI * (i + 1) / n));
        }
    }

    /// The angle, or the one a turn earlier when it does not lie before the other.
    static double angle_before(double angle, double other) {
        return angle < other ? angle : angle - Tolerance::TWO_PI;
    }

    /// Turn a gap no deeper than rounding, or closed within the tolerance, into a crossing.
    void close_gaps() {

        for (size_t i = 0; i < rise.size() && rise.size() == fall.size();) {
            size_t last = 0;

            for (size_t k = 1; k < fall.size(); ++k)
                if (angle_before(fall[k], rise[i]) > angle_before(fall[last], rise[i]))
                    last = k;

            const double from = angle_before(fall[last], rise[i]);

            if (!(rise[i] - from < 0.1)) {
                ++i;
                continue;
            }

            const double angle = turning(from, rise[i], 1.0);
            const double gap = (pencil.point(from, 0) - pencil.point(rise[i], 0)).length();
            const bool line = along(angle);

            if (!line && !(gap <= out.tol) && !(touching(angle) && gap <= std::sqrt(out.tol))) {
                ++i;
                continue;
            }

            if (!line)
                crossings.push_back(turn(angle));

            rise.erase(rise.begin() + i);
            fall.erase(fall.begin() + last);
        }

        std::sort(crossings.begin(), crossings.end());
    }

    /// Add the closed curve that runs out on one branch from a zero and back on the other.
    void add_loop(double from) {

        double to = infinity;

        for (const double f : fall)
            to = std::min(to, f > from ? f : f + Tolerance::TWO_PI);

        const std::function<xyz(double)> loop = [this, from, to](double key) {
            const double angle = 0.5 * (from + to) - 0.5 * (to - from) * std::cos(key);

            if (std::abs(std::sin(key)) < 1e-12)
                return pencil.point(angle, 0);

            return branch_point(angle, std::sin(key) > 0 ? 1 : -1);
        };
        std::vector<double> cuts;

        for (const double crossing : crossings) {
            const double angle = crossing < from ? crossing + Tolerance::TWO_PI : crossing;
            const double cosine = (0.5 * (from + to) - angle) / (0.5 * (to - from));

            if (std::abs(cosine) < 1.0)
                cuts.insert(cuts.end(), {std::acos(cosine), Tolerance::TWO_PI - std::acos(cosine)});
        }

        const double across = (loop(0.0) - loop(Tolerance::PI)).length();
        const double between = (loop(0.5 * Tolerance::PI) - loop(1.5 * Tolerance::PI)).length();
        const double wide = std::max(across, between);
        const double most = turning(from, to, -1.0);

        if (!(wide <= out.tol) && !(wide <= std::sqrt(out.tol) && touching(most))) {
            add_arcs(loop, cuts);

            return;
        }

        const xyz p = pencil.point(most, 0);

        if (inside(p))
            out.point(p, true);
    }

    void run() {

        add_lines();
        find_zeros();
        close_gaps();

        for (const double from : rise)
            add_loop(from);

        if (!rise.empty() || !(top >= 0))
            return;

        for (const int branch : {-1, 1}) {
            const std::function<xyz(double)> at = [this, branch](double angle) {
                return branch_point(angle, branch);
            };
            add_arcs(at, crossings);
        }
    }
};

void Builder::sweep(const Pencil& pencil) {

    Sweep(*this, pencil).run();

    for (const xyz& p : specks) {
        bool alone = std::isfinite(p.x) && off(p) <= tol;

        for (const Section& s : result.curves) {
            const std::pair<double, double> range = s.curve.domain();
            alone = alone && (s.curve.point(range.first) - p).length() > tol;
            alone = alone && (s.curve.point(range.second) - p).length() > tol;
        }

        for (const Hit& h : result.points)
            alone = alone && (xyz(h.point) - p).length() > tol;

        if (alone)
            point(p, !apex(p));
    }
}

/// The conic A s s + B s t + C t t + D s + E t + F = 0 of a plane in its own axes.
struct PlaneConic {
    const Form& plane; // The plane.
    const Form& other; // The quadric.
    Quadric q; // Its equation.
    xyz origin; // Point of the plane nearest the quadric's centre.
    double tol; // Tolerance.
    double F; // Constant term.
    double l1; // Square of the first axis, the larger in size.
    double l2; // Square of the second axis.
    double d1; // Linear term along the first axis.
    double d2; // Linear term along the second axis.
    xyz v1; // First axis.
    xyz v2; // Second axis.

    PlaneConic(const Form& p, const Form& s, double tolerance)
        : plane(p),
        other(s),
        q(quadric(s)),
        tol(tolerance) {

        const xyz& e1 = plane.frame.x;
        const xyz& e2 = plane.frame.y;
        const xyz& n = plane.frame.z;
        origin = q.c - n * (q.c - plane.frame.o).dot(n);
        origin -= n * (origin - plane.frame.o).dot(n);
        q = quadric_near(s, q, origin);
        const xyz w = origin - q.c;
        const double A = e1.dot(q.apply(e1));
        const double B = 2 * e1.dot(q.apply(e2));
        const double C = e2.dot(q.apply(e2));
        const double D = 2 * e1.dot(q.apply(w));
        const double E = 2 * e2.dot(q.apply(w));
        const double angle = 0.5 * std::atan2(B, A - C);
        const double cs = std::cos(angle);
        const double sn = std::sin(angle);
        F = q.value(origin);
        l1 = A * cs * cs + B * cs * sn + C * sn * sn;
        l2 = A * sn * sn - B * cs * sn + C * cs * cs;
        d1 = D * cs + E * sn;
        d2 = E * cs - D * sn;
        v1 = e1 * cs + e2 * sn;
        v2 = e2 * cs - e1 * sn;

        if (std::abs(l1) < std::abs(l2)) {
            std::swap(l1, l2);
            std::swap(d1, d2);
            std::swap(v1, v2);
        }
    }

    /// Whether a point lies on the quadric within the tolerance.
    bool near(const xyz& p) const {
        return std::abs(other.distance(p)) <= tol;
    }

    /// Forward-error rounding bound on the signed distance between the plane and the quadric.
    double touch_roundoff() const {

        const xyz& n = plane.frame.z;
        const xyz& po = plane.frame.o;
        const double cond = std::abs(q.c.x * n.x) + std::abs(po.x * n.x) +
            std::abs(q.c.y * n.y) + std::abs(po.y * n.y) +
            std::abs(q.c.z * n.z) + std::abs(po.z * n.z) + other.radius;

        return 32.0 * std::numeric_limits<double>::epsilon() * (1.0 + cond);
    }

    /// Add a parabola, one line or two, where the second square is nothing.
    void add_open(Builder& out) const {

        const xyz& n = plane.frame.z;
        const double x0 = -d1 / (2 * l1);
        const xyz middle = origin + v1 * x0;
        const double fm = quadric_near(other, q, middle).value(middle);

        if (std::abs(d2) <= 1e-10 * (1.0 + (origin - q.c).length())) {
            const double h2 = -fm / l1;

            if (near(middle))
                out.curve(
                    make(
                        ConicKind::Line,
                        middle,
                        v2,
                        n
                    ),
                    true
                );
            else if (h2 > 0)
                for (const double side : {-1.0, 1.0})
                    out.curve(make(
                        ConicKind::Line,
                        middle + v1 * (side * std::sqrt(h2)),
                        v2,
                        n
                    ));

            return;
        }

        const double y0 = -fm / d2;
        const xyz open = v2 * (d2 / l1 < 0 ? 1.0 : -1.0);
        const xyz normal = open.cross(v1).dot(n) > 0 ? n : -n;
        out.curve(make(
            ConicKind::Parabola,
            middle + v2 * y0,
            open,
            normal,
            std::abs(d2 / l1) / 4
        ));
    }

    /// Add a circle, an ellipse or the point it shrinks to.
    void add_closed(const xyz& centre, double f0, Builder& out) const {

        const xyz& n = plane.frame.z;
        const double r1 = -f0 / l1;
        const double r2 = -f0 / l2;
        const double top = std::sqrt(std::max({r1, r2, 0.0}));
        const bool rounding_touch = std::abs(other.distance(centre)) <= touch_roundoff() &&
            top <= std::sqrt(tol);
        const bool small = rounding_touch || !(
            std::sqrt(std::max(r1, 0.0)) > tol && std::sqrt(std::max(r2, 0.0)) > tol
        );

        if (small && near(centre)) {
            out.point(centre, q.apply(centre - q.c).length() > tol);

            return;
        }

        if (!(r1 > 0 && r2 > 0))
            return;

        const bool first = r1 >= r2;
        const double major = std::sqrt(first ? r1 : r2);
        const double minor = std::sqrt(first ? r2 : r1);

        if (major - minor <= 1e-12 * major)
            out.curve(make(
                ConicKind::Circle,
                centre,
                plane.frame.x,
                n,
                major
            ));
        else
            out.curve(make(
                ConicKind::Ellipse,
                centre,
                first ? v1 : v2,
                n,
                major,
                minor
            ));
    }

    /// Add both branches of a hyperbola or the two lines it shrinks to.
    void add_crossed(const xyz& centre, double f0, Builder& out) const {

        const xyz& n = plane.frame.z;

        if (near(centre)) {
            for (const double side : {-1.0, 1.0}) {
                const xyz along = v1 * std::sqrt(std::abs(l2)) +
                    v2 * (side * std::sqrt(std::abs(l1)));
                out.curve(make(
                    ConicKind::Line,
                    centre,
                    unit(along),
                    n
                ));
            }

            return;
        }

        const bool first = -f0 / l1 > 0;
        const xyz across = first ? v1 : v2;
        const double major = std::sqrt(first ? -f0 / l1 : -f0 / l2);
        const double minor = std::sqrt(first ? f0 / l2 : f0 / l1);

        for (const double side : {-1.0, 1.0})
            out.curve(make(
                ConicKind::Hyperbola,
                centre,
                across * side,
                n,
                major,
                minor
            ));
    }
};

/// Add the conic a plane cuts from a sphere, cylinder or cone.
void plane_quadric(
    const Form& plane,
    const Form& other,
    double tol,
    Builder& out
) {

    const PlaneConic conic(plane, other, tol);

    if (std::abs(conic.l2) <= 1e-10 * std::abs(conic.l1)) {
        conic.add_open(out);

        return;
    }

    const double x0 = -conic.d1 / (2 * conic.l1);
    const double y0 = -conic.d2 / (2 * conic.l2);
    const xyz centre = conic.origin + conic.v1 * x0 + conic.v2 * y0;
    const double f0 = quadric_near(other, conic.q, centre).value(centre);

    if (conic.l1 * conic.l2 > 0)
        conic.add_closed(centre, f0, out);
    else
        conic.add_crossed(centre, f0, out);
}

/// Half a meridian of a surface of revolution in (radius, height), a line or a circle.
struct Meridian {
    bool circle; // A circle, not a line.
    std::array<double, 2> p; // Centre, or a point of the line.
    std::array<double, 2> d; // Direction of the line.
    double r; // Radius of the circle.
};

/// The meridian on one side of an axis, whose origin lies the offset below the surface's.
Meridian meridian(
    const Form& s,
    const xyz& offset,
    const xyz& z,
    double side
) {

    const double h = offset.dot(z);

    switch (s.kind) {
    case FormKind::Plane:
        return {false, {0, offset.dot(s.frame.z) / s.frame.z.dot(z)}, {1, 0}, 0};
    case FormKind::Cylinder:
        return {false, {side * s.radius, h}, {0, 1}, 0};
    case FormKind::Cone: {
        const double sense = s.frame.z.dot(z) < 0 ? -1.0 : 1.0;

        return {
            false,
            {side * s.radius, h},
            {side * std::sin(s.angle), sense * std::cos(s.angle)},
            0
        };
    }
    case FormKind::Sphere:
        return {true, {0, h}, {}, s.radius};
    default:
        return {true, {side * s.radius, h}, {}, s.minor};
    }
}

/// Both meridians of a surface about an axis, false when it does not turn about it.
bool meridians(
    const Form& s,
    const xyz& origin,
    const xyz& z,
    double tol,
    std::vector<Meridian>& out
) {

    const xyz d = s.frame.o - origin;
    const double off = (d - z * d.dot(z)).length();

    if (off > tol && s.kind != FormKind::Plane)
        return false;

    if (s.kind != FormKind::Sphere && s.frame.z.cross(z).length() > angular)
        return false;

    for (const double side : {-1.0, 1.0})
        out.push_back(meridian(
            s,
            d,
            z,
            side
        ));

    return true;
}

/// Add the points a line and a circle share.
void meet_round(
    const Meridian& line,
    const Meridian& round,
    double tol,
    double slack,
    std::vector<std::pair<std::array<double, 2>, bool>>& out
) {

    const double f = (round.p[0] - line.p[0]) * line.d[0] + (round.p[1] - line.p[1]) * line.d[1];
    const std::array<double, 2> foot = {line.p[0] + f * line.d[0], line.p[1] + f * line.d[1]};
    const double gap = std::hypot(foot[0] - round.p[0], foot[1] - round.p[1]);

    if (gap > round.r + tol)
        return;

    const double half = round.r - gap > slack ? std::sqrt(round.r * round.r - gap * gap) : 0.0;

    if (half <= tol) {
        out.push_back({foot, true});

        return;
    }

    for (const double side : {-1.0, 1.0}) {
        const double x = foot[0] + side * half * line.d[0];
        const double y = foot[1] + side * half * line.d[1];
        out.push_back({{x, y}, false});
    }
}

/// Add the points two circles share.
void meet_circles(
    const Meridian& m,
    const Meridian& k,
    double tol,
    double slack,
    std::vector<std::pair<std::array<double, 2>, bool>>& out
) {

    const double dx = k.p[0] - m.p[0];
    const double dy = k.p[1] - m.p[1];
    const double apart = std::hypot(dx, dy);

    if (apart <= tol || apart > m.r + k.r + tol || apart < std::abs(m.r - k.r) - tol)
        return;

    double f = m.r;
    double half = 0.0;

    if (!(apart >= m.r + k.r - slack) && !(apart <= std::abs(m.r - k.r) + slack)) {
        f = (apart * apart + m.r * m.r - k.r * k.r) / (2 * apart);
        half = std::sqrt(std::max(m.r * m.r - f * f, 0.0));
    } else if (!(apart > std::max(m.r, k.r)) && !(m.r > k.r))
        f = -m.r;

    if (half <= tol) {
        const double x = m.p[0] + (f * dx - 0.0 * dy) / apart;
        const double y = m.p[1] + (f * dy + 0.0 * dx) / apart;
        out.push_back({{x, y}, true});

        return;
    }

    for (const double side : {-1.0, 1.0}) {
        const double x = m.p[0] + (f * dx - side * half * dy) / apart;
        const double y = m.p[1] + (f * dy + side * half * dx) / apart;
        out.push_back({{x, y}, false});
    }
}

/// Add the points two meridians share, marked where they touch.
void meet(
    const Meridian& m,
    const Meridian& k,
    double tol,
    double slack,
    std::vector<std::pair<std::array<double, 2>, bool>>& out
) {

    if (m.circle && k.circle) {
        meet_circles(
            m,
            k,
            tol,
            slack,
            out
        );

        return;
    }

    if (m.circle || k.circle) {
        meet_round(
            m.circle ? k : m,
            m.circle ? m : k,
            tol,
            slack,
            out
        );

        return;
    }

    const double det = m.d[0] * k.d[1] - m.d[1] * k.d[0];

    if (std::abs(det) <= angular)
        return;

    const double f = ((k.p[0] - m.p[0]) * k.d[1] - (k.p[1] - m.p[1]) * k.d[0]) / det;
    out.push_back({{m.p[0] + f * m.d[0], m.p[1] + f * m.d[1]}, false});
}

bool lower(
    const std::pair<std::array<double, 2>, bool>& l,
    const std::pair<std::array<double, 2>, bool>& r
) {
    return l.first[1] < r.first[1];
}

/// The points on the positive side of the axis, each once, from the lowest up.
std::vector<std::pair<std::array<double, 2>, bool>> distinct(
    const std::vector<std::pair<std::array<double, 2>, bool>>& found,
    double tol
) {

    std::vector<std::pair<std::array<double, 2>, bool>> kept;

    for (const std::pair<std::array<double, 2>, bool>& f : found) {
        bool fresh = f.first[0] >= -tol;

        for (const std::pair<std::array<double, 2>, bool>& g : kept)
            fresh = fresh && !(std::hypot(g.first[0] - f.first[0], g.first[1] - f.first[1]) <= tol);

        if (fresh)
            kept.push_back(f);
    }

    std::sort(kept.begin(), kept.end(), lower);

    return kept;
}

/// Add the circles of two surfaces of revolution about one axis, false when they do not share it.
bool coaxial(
    const xyz& origin,
    const xyz& z,
    double tol,
    double slack,
    Builder& out
) {

    std::vector<Meridian> ma;
    std::vector<Meridian> mb;

    if (!meridians(
        out.a,
        origin,
        z,
        tol,
        ma
    ) ||
        !meridians(
            out.b,
            origin,
            z,
            tol,
            mb
        ))
        return false;

    std::vector<std::pair<std::array<double, 2>, bool>> found;

    for (const Meridian& m : ma)
        for (const Meridian& k : mb)
            meet(
                m,
                k,
                tol,
                slack,
                found
            );

    const xyz& x = out.a.frame.x;
    const xyz across = std::abs(x.dot(z)) < 0.9 ? unit(x - z * x.dot(z)) : Axes::about(origin, z).x;

    for (const std::pair<std::array<double, 2>, bool>& hit : distinct(found, tol)) {
        const xyz centre = origin + z * hit.first[1];

        if (hit.first[0] <= tol)
            out.point(centre, hit.second);
        else
            out.curve(
                make(
                    ConicKind::Circle,
                    centre,
                    across,
                    z,
                    hit.first[0]
                ),
                hit.second
            );
    }

    return true;
}

/// Value of a polynomial, its constant first.
double horner(const std::vector<double>& c, double x) {

    double v = 0.0;

    for (size_t i = c.size(); i-- > 0;)
        v = v * x + c[i];

    return v;
}

bool smaller(double l, double r) {
    return std::abs(l) < std::abs(r);
}

/// Real roots of a polynomial of low degree, each by bisection between two roots of its derivative.
std::vector<double> real_roots(std::vector<double> c, std::vector<double>* turns = nullptr) {

    const double top = std::abs(*std::max_element(c.begin(), c.end(), smaller));

    while (c.size() > 1 && std::abs(c.back()) <= 1e-13 * top)
        c.pop_back();

    if (c.size() < 2)
        return {};

    if (c.size() == 2)
        return {-c[0] / c[1]};

    std::vector<double> d;

    for (size_t i = 1; i < c.size(); ++i)
        d.push_back(i * c[i]);

    std::vector<double> stops = real_roots(d);
    std::vector<double> found;
    std::sort(stops.begin(), stops.end());

    if (turns)
        *turns = stops;

    double reach = 0.0;

    for (size_t i = 0; i + 1 < c.size(); ++i)
        reach = std::max(reach, std::abs(c[i] / c.back()));

    stops.insert(stops.begin(), -1.0 - reach);
    stops.push_back(1.0 + reach);

    for (size_t i = 0; i + 1 < stops.size(); ++i) {
        double lo = stops[i];
        double hi = stops[i + 1];
        double flo = horner(c, lo);

        if (flo * horner(c, hi) > 0)
            continue;

        for (int it = 0; it < 200 && hi - lo > 1e-16 * (1.0 + std::abs(lo)); ++it) {
            const double mid = 0.5 * (lo + hi);
            const double fm = horner(c, mid);

            if (fm * flo > 0) {
                lo = mid;
                flo = fm;
            } else
                hi = mid;
        }

        if (found.empty() || 0.5 * (lo + hi) - found.back() > 1e-14 * (1.0 + std::abs(lo)))
            found.push_back(0.5 * (lo + hi));
    }

    return found;
}

/// Roots of a distance along a curve that changes no faster than a rate.
struct DistanceRoots {
    const std::function<double(double)>& f; // Signed distance at a parameter.
    double rate; // Largest slope of the distance.
    double t0; // Start.
    double t1; // End.
    int n; // Number of steps.
    bool periodic; // The end is the start.
    double tol; // Tolerance.
    std::vector<double> v; // Distance at each sample, infinite until asked for.
    std::vector<int> near; // Samples that can lie next to a root.
    bool all = true; // Every sample asked for lies within the tolerance.

    double at(int i) const {
        return t0 + (t1 - t0) * i / n;
    }

    double value(int i) {

        if (!(v[i] < infinity))
            v[i] = f(at(i));

        return v[i];
    }

    /// Whether a distance is too large for a root within so many steps.
    bool clear(double distance, int steps) const {
        return distance > 1.001 * (rate * (t1 - t0) / n * (steps + 1) + tol);
    }

    /// Collect the samples from a to b that can lie next to a root, halving the range.
    void search(int a, int b) {

        const int m = (a + b) / 2;
        const double distance = std::abs(value(m));
        all = all && distance <= tol;

        if (clear(distance, b - m))
            return;

        if (a < m)
            search(a, m - 1);

        if (!clear(distance, 0))
            near.push_back(m);

        if (m < b)
            search(m + 1, b);
    }

    /// Root between lo, where the distance is flo, and hi, where it has the other sign.
    double crossing(double lo, double hi, double flo) const {

        for (int it = 0; it < 80 && flo != 0.0; ++it) {
            const double mid = 0.5 * (lo + hi);
            const double fm = f(mid);

            if (fm * flo > 0) {
                lo = mid;
                flo = fm;
            } else
                hi = mid;
        }

        return flo == 0.0 ? lo : 0.5 * (lo + hi);
    }

    /// Add the crossings or the touching point where the distance turns toward zero at a sample.
    void add_turn(int i, std::vector<std::pair<double, bool>>& found) {

        double before = v[i];

        if (i > 0)
            before = value(i - 1);
        else if (periodic)
            before = value(n - 1);

        const double sign = v[i] < 0 ? -1.0 : 1.0;

        if (std::abs(v[i]) > std::abs(before) || std::abs(v[i]) > std::abs(v[i + 1]) ||
            v[i] * before < 0)
            return;

        const std::function<double(double)> height = [&](double t) {
            return sign * f(t);
        };
        const double t = least_key(height, at(i - 1), at(i + 1));
        const double least = f(t);

        if (sign * least < -tol) {
            found.push_back({crossing(at(i - 1), t, before), false});
            found.push_back({crossing(t, at(i + 1), least), false});
        } else if (
            sign * least <= tol &&
                (found.empty() || std::abs(found.back().first - t) > 4 * ((t1 - t0) / n))
        )
            found.push_back({t, true});
    }

    /// The roots, marked where the curve only touches.
    std::vector<std::pair<double, bool>> find() {

        search(0, n);
        std::vector<std::pair<double, bool>> found;

        for (const int i : near) {
            if (all || i == n)
                break;

            if (v[i] == 0.0 || v[i] * value(i + 1) < 0)
                found.push_back({crossing(at(i), at(i + 1), v[i]), false});
            else
                add_turn(i, found);
        }

        return found;
    }
};

/// Add the line two planes share.
void plane_plane(Builder& out) {

    const xyz& za = out.a.frame.z;
    const xyz& zb = out.b.frame.z;
    const xyz direction = za.cross(zb);

    if (!(direction.length() > angular))
        return;

    const double k = za.dot(zb);
    const double h = (out.b.frame.o - out.a.frame.o).dot(zb);
    const xyz nearest = out.a.frame.o + (zb - za * k) * (h / (1 - k * k));
    out.curve(make(
        ConicKind::Line,
        nearest,
        unit(direction),
        za
    ));
}

/// Add the section of a torus with a plane, as circles where it is, otherwise swept.
void plane_torus(
    const Form& plane,
    const Form& torus,
    double slack,
    Builder& out
) {

    if (coaxial(
        torus.frame.o,
        torus.frame.z,
        out.tol,
        slack,
        out
    ))
        return;

    const xyz across = torus.frame.z.cross(plane.frame.z);
    const bool centred = std::abs((torus.frame.o - plane.frame.o).dot(plane.frame.z)) <= out.tol;
    const bool villarceau = centred &&
        std::abs(across.length() * torus.radius - torus.minor) <= out.tol;

    if (!villarceau && (std::abs(torus.frame.z.dot(plane.frame.z)) > angular || !centred)) {
        out.sweep(tubes(torus, plane));

        return;
    }

    const double offset = villarceau ? torus.minor : torus.radius;
    const double radius = villarceau ? torus.radius : torus.minor;

    for (const double side : {-1.0, 1.0}) {
        const xyz centre = torus.frame.o + unit(across) * (side * offset);
        out.curve(make(
            ConicKind::Circle,
            centre,
            unit(across),
            plane.frame.z,
            radius
        ));
    }
}

/// Add the four circles of two mirrored tori, about the tubes and along their tops and bottoms.
void add_mirrored(Builder& out) {

    const Form& a = out.a;
    const Form& b = out.b;
    const xyz d = b.frame.o - a.frame.o;
    const xyz across = d - a.frame.z * d.dot(a.frame.z);
    const xyz n = unit(across);
    const xyz along = a.frame.z.cross(n);
    const xyz mid = a.frame.o + d * 0.5;
    const double c = 0.5 * across.length();
    const double major = 0.5 * (a.radius + b.radius);
    const double minor = 0.5 * (a.minor + b.minor);
    const double reach = std::sqrt(std::max(major * major - c * c, 0.0));

    for (const double side : {-1.0, 1.0})
        out.curve(make(
            ConicKind::Circle,
            mid + along * (side * reach),
            along,
            n,
            minor
        ));

    for (const double side : {-1.0, 1.0})
        out.curve(make(
            ConicKind::Circle,
            mid + a.frame.z * (side * minor),
            n,
            a.frame.z,
            major
        ));

    for (Section& s : out.result.curves) {
        const std::pair<double, double> range = s.curve.domain();

        for (int i = 0; i <= 64; ++i) {
            const xyz p = s.curve.point(range.first + (range.second - range.first) * i / 64);
            s.fit = std::max(s.fit, out.off(p));
        }
    }
}

/// Point of the first axis nearest the second.
xyz axes_centre(const Form& a, const Form& b) {

    const xyz d = b.frame.o - a.frame.o;
    const double k = a.frame.z.dot(b.frame.z);

    return a.frame.o + a.frame.z * ((d.dot(a.frame.z) - d.dot(b.frame.z) * k) / (1 - k * k));
}

/// Whether two cylinders or cones touch one sphere about the point their axes cross in.
bool about_one_sphere(
    const Form& a,
    const Form& b,
    double tolerance,
    double slack
) {

    const bool ruled_a = a.kind == FormKind::Cylinder || a.kind == FormKind::Cone;
    const bool ruled_b = b.kind == FormKind::Cylinder || b.kind == FormKind::Cone;
    const xyz cross = a.frame.z.cross(b.frame.z);

    if (!ruled_a || !ruled_b || !(cross.length() > angular))
        return false;

    const xyz centre = axes_centre(a, b);
    const double miss = std::abs((b.frame.o - a.frame.o).dot(unit(cross)));
    const double apart = std::abs(envelope(a, centre).radius - envelope(b, centre).radius);

    if (a.kind != FormKind::Cylinder || b.kind != FormKind::Cylinder)
        return miss + apart <= 0.5 * tolerance;

    if (!(apart <= std::max(slack, 1e-13 * std::max(a.radius, b.radius))))
        return false;

    return miss <= std::max(slack, std::min(tolerance, 1e-7));
}

/// Add the conics of two quadrics about one sphere, one in each of two planes.
void add_about_sphere(Builder& out) {

    const Form& a = out.a;
    const Form& b = out.b;
    const xyz centre = axes_centre(a, b);
    const Envelope ra = envelope(a, centre);
    const Envelope rb = envelope(b, centre);

    for (const double side : {1.0, -1.0}) {
        const xyz n = a.frame.z * ra.slope + b.frame.z * (side * rb.slope);
        const xyz origin = centre + n * ((ra.height + side * rb.height) / n.dot(n));
        plane_quadric(
            {FormKind::Plane, Axes::about(origin, n)},
            a,
            out.tol,
            out
        );
    }
}

/// Add the rulings two cones from one apex share.
void add_shared_rulings(const xyz& apex, Builder& out) {

    const Form& a = out.a;
    const Form& b = out.b;
    const xyz cross = a.frame.z.cross(b.frame.z);
    const double c = a.frame.z.dot(b.frame.z);
    const double s2 = cross.dot(cross);

    for (const double side : {1.0, -1.0}) {
        const double ca = std::cos(a.angle);
        const double cb = side * std::cos(b.angle);
        const double alpha = (ca - cb * c) / s2;
        const double beta = (cb - ca * c) / s2;
        const double out2 = 1.0 - (alpha * alpha + beta * beta + 2 * alpha * beta * c);
        const xyz lift = unit(cross);

        for (const double up : {1.0, -1.0}) {
            if (!(out2 > -1e-14 && (up > 0 || out2 > 1e-14)))
                continue;

            const xyz within = a.frame.z * alpha + b.frame.z * beta;
            const xyz along = unit(within + lift * (up * std::sqrt(std::max(out2, 0.0))));
            const Axes about = Axes::about(apex, along);
            out.curve(Conic{ConicKind::Line, {apex, along, about.x, about.y}}, out2 <= 1e-14);
        }
    }
}

/// Add the lines two parallel cylinders share, from the circles across their axes.
void parallel_cylinders(double slack, Builder& out) {

    const xyz& z = out.a.frame.z;
    const xyz d = out.b.frame.o - out.a.frame.o;
    const xyz offset = d - z * d.dot(z);
    const xyz across = unit(offset);
    std::vector<std::pair<std::array<double, 2>, bool>> found;
    const Meridian first{true, {0, 0}, {}, out.a.radius};
    const Meridian second{true, {offset.length(), 0}, {}, out.b.radius};
    meet(
        first,
        second,
        out.tol,
        slack,
        found
    );

    for (const std::pair<std::array<double, 2>, bool>& hit : found) {
        const xyz origin = out.a.frame.o + across * hit.first[0] + z.cross(across) * hit.first[1];
        out.curve(
            make(
                ConicKind::Line,
                origin,
                z,
                across
            ),
            hit.second
        );
    }
}

/// Add the sections of two of sphere, cylinder and cone that share no axis.
void quadric_quadric(double slack, Builder& out) {

    const Form& a = out.a;
    const Form& b = out.b;
    const bool cones = a.kind == FormKind::Cone && b.kind == FormKind::Cone;
    const bool cylinders = a.kind == FormKind::Cylinder && b.kind == FormKind::Cylinder;

    if (cones && (b.centre() - a.centre()).length() <= out.tol) {
        add_shared_rulings(a.centre(), out);

        return;
    }

    if (about_one_sphere(
        a,
        b,
        out.tol,
        slack
    )) {
        add_about_sphere(out);

        return;
    }

    const bool parallel = !(a.frame.z.cross(b.frame.z).length() > angular);
    const Quadric qa = quadric(a);
    const Quadric qb = quadric(b);

    if (cones && parallel && std::abs(qa.k - qb.k) <= angular * qa.k) {
        const xyz apart = qb.c - qa.c;
        const Axes half_way = Axes::about(
            (qa.c + qb.c) * 0.5,
            apart - qa.z * (qa.k * apart.dot(qa.z))
        );
        plane_quadric(
            {FormKind::Plane, half_way},
            a,
            out.tol,
            out
        );

        return;
    }

    if (cylinders && parallel) {
        parallel_cylinders(slack, out);

        return;
    }

    const bool first = a.kind == FormKind::Cylinder ||
        (a.kind == FormKind::Cone && b.kind != FormKind::Cylinder);
    out.sweep(first ? ruled(a, b) : ruled(b, a));
}

/// Add the sections of two surfaces that are no planes.
void curved_pair(
    const Surface& first,
    const Surface& second,
    double slack,
    Builder& out
) {

    const Form& a = out.a;
    const Form& b = out.b;
    const xyz d = b.frame.o - a.frame.o;
    const bool sphere_a = a.kind == FormKind::Sphere;
    const bool sphere_b = b.kind == FormKind::Sphere;

    if (sphere_a && sphere_b && d.length() <= out.tol)
        return;

    xyz axis = a.frame.z;

    if (sphere_a)
        axis = sphere_b ? unit(d) : b.frame.z;

    if (coaxial(
        a.frame.o,
        axis,
        out.tol,
        slack,
        out
    ))
        return;

    if (mirrored_tori(first, second, out.tol)) {
        add_mirrored(out);

        return;
    }

    out.result.done = a.kind != FormKind::Torus && b.kind != FormKind::Torus;

    if (out.result.done)
        quadric_quadric(slack, out);
}

/// All sections of two analytic surfaces, before they are held to the tolerance.
Result sections(
    const Surface& first,
    const Surface& second,
    double tolerance,
    double slack,
    const std::function<bool(const Curve&)>& wanted
) {

    Result none;

    if (first.kind() == Surface::Kind::Nurbs || second.kind() == Surface::Kind::Nurbs)
        return none;

    Builder out{first, second, form(first), form(second), tolerance, {}, {}, nullptr, {}, wanted};
    out.result.done = true;
    out.result.coincident = first.coincident(second, tolerance);

    if (out.result.coincident)
        return out.result;

    const bool plane_a = out.a.kind == FormKind::Plane;
    const bool plane_b = out.b.kind == FormKind::Plane;
    const Form& plane = plane_a ? out.a : out.b;
    const Form& other = plane_a ? out.b : out.a;

    if (plane_a && plane_b)
        plane_plane(out);
    else if (!plane_a && !plane_b)
        curved_pair(
            first,
            second,
            slack,
            out
        );
    else if (other.kind == FormKind::Torus)
        plane_torus(
            plane,
            other,
            slack,
            out
        );
    else
        plane_quadric(
            plane,
            other,
            tolerance,
            out
        );

    return out.result;
}

/// Hits of a line or conic on a surface, as parameters marked where it only touches.
struct ConicHits {
    const Conic& curve; // The curve.
    const Form& surface; // The surface.
    double tolerance; // Tolerance.
    std::vector<std::pair<double, bool>> found; // Hits so far.
    bool inside = false; // The curve lies on the surface.

    double distance(double t) const {
        return surface.distance(curve.point(t));
    }

    bool on_surface(double t) const {
        return std::abs(distance(t)) <= tolerance;
    }

    void line_plane() {

        const double rate = curve.frame.x.dot(surface.frame.z);
        const double h = (curve.frame.o - surface.frame.o).dot(surface.frame.z);

        if (std::abs(rate) > angular)
            found.push_back({-h / rate, false});
        else
            inside = std::abs(h) <= tolerance;
    }

    /// Solve about the point of the line nearest the quadric, which avoids cancellation.
    void line_quadric() {

        const xyz& x = curve.frame.x;
        Quadric q = quadric_near(surface, quadric(surface), curve.frame.o);
        const xyz w0 = curve.frame.o - q.c;
        const double A = x.dot(q.apply(x));
        const bool linear = std::abs(A) <= 1e-14;
        const double shift = linear ? -w0.dot(x) : -x.dot(q.apply(w0)) / A;
        const xyz origin = curve.frame.o + x * shift;
        q = quadric_near(surface, q, origin);
        const xyz w = origin - q.c;
        const double B = 2 * x.dot(q.apply(w));
        const double C = q.value(origin);

        if (linear) {
            const double span = std::max(1.0, w0.length());

            if (on_surface(shift) && on_surface(shift - span) && on_surface(shift + span))
                inside = true;
            else if (std::abs(B) > 1e-14 * (1.0 + w.length()))
                found.push_back({shift - C / B, false});

            return;
        }

        const double middle = shift - B / (2 * A);
        const double disc = B * B - 4 * A * C;

        if (on_surface(middle))
            found.push_back({middle, q.apply(curve.point(middle) - q.c).length() > tolerance});
        else if (disc > 0) {
            const double half = std::sqrt(disc) / (2 * std::abs(A));
            found.push_back({middle - half, false});
            found.push_back({middle + half, false});
        }
    }

    /// Solve the height alpha cos t + beta sin t + gamma over the plane.
    void conic_plane() {

        const xyz& n = surface.frame.z;
        const double minor = curve.kind == ConicKind::Circle ? curve.radius : curve.minor;
        const double alpha = curve.radius * curve.frame.x.dot(n);
        const double beta = minor * curve.frame.y.dot(n);
        const double gamma = (curve.frame.o - surface.frame.o).dot(n);
        const double reach = std::hypot(alpha, beta);
        const double phase = std::atan2(beta, alpha);

        if (reach <= tolerance)
            inside = std::abs(gamma) <= tolerance;
        else if (std::abs(std::abs(gamma) - reach) <= tolerance)
            found.push_back({turn(gamma < 0 ? phase : phase + Tolerance::PI), true});
        else if (std::abs(gamma) < reach) {
            const double half = std::acos(-gamma / reach);
            found.push_back({turn(phase - half), false});
            found.push_back({turn(phase + half), false});
        }
    }

    /// Whether a hit found so far lies at the same point.
    bool known(double t) const {

        for (const std::pair<double, bool>& f : found)
            if ((curve.point(f.first) - curve.point(t)).length() <= tolerance)
                return true;

        return false;
    }

    /// Solve the quartic of the quadric along the conic in tan(t / 2).
    void conic_quadric() {

        const double minor = curve.kind == ConicKind::Circle ? curve.radius : curve.minor;
        const Quadric q = quadric_near(surface, quadric(surface), curve.frame.o);
        const xyz w0 = curve.frame.o - q.c;
        const xyz ax = curve.frame.x * curve.radius;
        const xyz by = curve.frame.y * minor;
        const double A = ax.dot(q.apply(ax));
        const double B = 2 * ax.dot(q.apply(by));
        const double C = by.dot(q.apply(by));
        const double D = 2 * ax.dot(q.apply(w0));
        const double E = 2 * by.dot(q.apply(w0));
        const double F = q.value(curve.frame.o);
        const std::vector<double> quartic =
            {A + D + F, 2 * B + 2 * E, -2 * A + 4 * C + 2 * F, 2 * E - 2 * B, A - D + F};
        std::vector<double> turns;

        for (const double w : real_roots(quartic, &turns))
            found.push_back({turn(2 * std::atan(w)), false});

        turns.push_back(infinity);

        for (const double w : turns) {
            const double t = std::isfinite(w) ? turn(2 * std::atan(w)) : Tolerance::PI;

            if (on_surface(t) && !known(t))
                found.push_back({t, true});
        }

        inside = true;

        for (int i = 0; i < 7; ++i)
            inside = inside && on_surface(0.9 * i);

        if (inside)
            found.clear();
    }

    /// Search the distance from a torus along the curve.
    void torus() {

        const bool line = curve.kind == ConicKind::Line;
        const double reach = surface.radius + surface.minor + tolerance;
        const double at = (surface.frame.o - curve.frame.o).dot(curve.frame.x);
        const double rate = line ? 1.0 : std::max(curve.radius, curve.minor);
        const double t0 = line ? at - reach : 0.0;
        const double t1 = line ? at + reach : Tolerance::TWO_PI;
        const int n = 2880;
        const std::function<double(double)> along = [this](double t) {
            return distance(t);
        };
        DistanceRoots roots{
            along,
            rate,
            t0,
            t1,
            n,
            !line,
            tolerance,
            std::vector<double>(n + 1, infinity),
            {}
        };
        found = roots.find();
        inside = roots.all;
    }

    void find() {

        const bool line = curve.kind == ConicKind::Line;

        if (surface.kind == FormKind::Torus)
            torus();
        else if (surface.kind == FormKind::Plane && line)
            line_plane();
        else if (surface.kind == FormKind::Plane)
            conic_plane();
        else if (line)
            line_quadric();
        else
            conic_quadric();

        std::sort(found.begin(), found.end());
    }

    /// Make one touching hit of two neighbours the curve stays within the tolerance between.
    void merge() {

        const bool line = curve.kind == ConicKind::Line;

        for (size_t i = 0; i < found.size() && found.size() > 1;) {
            const size_t j = (i + 1) % found.size();
            const double next = found[j].first + (j ? 0.0 : Tolerance::TWO_PI);
            const double middle = 0.5 * (found[i].first + next);
            const double apart = (curve.point(found[i].first) - curve.point(next)).length();

            if ((!j && line) || !on_surface(middle) || !(apart <= std::sqrt(tolerance))) {
                ++i;
                continue;
            }

            found[i] = {line ? middle : turn(middle), true};
            found.erase(found.begin() + j);
        }
    }
};

}

bool mirrored_tori(const Surface& a, const Surface& b, double tolerance) {

    if (a.kind() != Surface::Kind::Torus || b.kind() != Surface::Kind::Torus)
        return false;

    const Vector z = a.z().normalized();
    const Vector d = b.origin() - a.origin();
    const Vector across = d - z * d.dot(z);

    if (!(z.cross(b.z().normalized()).magnitude() <= angular) || !(std::abs(d.dot(z)) <= tolerance))
        return false;

    if (!(std::abs(a.radius() - b.radius()) <= tolerance) ||
        !(std::abs(a.minor() - b.minor()) <= tolerance))
        return false;

    return across.magnitude() > 0.5 * tolerance && across.dot(across) <= 8 * a.minor() * tolerance;
}

Result surface_surface(
    const Surface& a,
    const Surface& b,
    double tolerance,
    double slack,
    const std::function<bool(const Curve&)>& wanted
) {

    if (a.kind() > Surface::Kind::Torus || b.kind() > Surface::Kind::Torus)
        return intersection_sweep::surface_surface(a, b, tolerance);

    Result r = sections(
        a,
        b,
        tolerance,
        slack,
        wanted
    );

    for (const Section& s : r.curves)
        r.done = r.done && std::max({s.fit, s.deviation_a, s.deviation_b}) <= tolerance;

    return r;
}

Result curve_surface(const Curve& given, const Surface& on, double tolerance) {

    Result r;

    if (given.kind() == Curve::Kind::Nurbs || on.kind() == Surface::Kind::Nurbs)
        return r;

    if (given.kind() > Curve::Kind::Ellipse || on.kind() > Surface::Kind::Torus)
        return r;

    const Form surface = form(on);
    const xyz x(given.x());
    const xyz y(given.y());
    const Axes frame{xyz(given.origin()), x, y, x.cross(y)};
    const Conic
        curve{ConicKind(static_cast<int>(given.kind()) - 1), frame, given.radius(), given.minor()};
    const bool line = curve.kind == ConicKind::Line;
    ConicHits hits{curve, surface, tolerance, {}};
    hits.find();
    hits.merge();
    r.done = true;
    r.coincident = hits.inside ? 1 : 0;

    for (const std::pair<double, bool>& hit : hits.found) {
        const double t = hit.first;
        const xyz p = curve.point(t);
        const double change = std::abs(hits.distance(t + 1e-6) - hits.distance(t - 1e-6));
        const double slope = change / (2e-6 * curve.tangent(t).length());
        const double own = line ? t : Curve::wrapped(t, given.domain().first, Tolerance::TWO_PI);
        r.points.push_back({Point(p), own, parameters(on, p), {}, hit.second || slope <= 1e-5});
    }

    return r;
}

}
