#include "curve.h"
#include "brep.pb.h"
#include <algorithm>
#include <cmath>
#include <string>
#include <string_view>

namespace laika_cpp {

namespace {

constexpr std::array<std::string_view, 6> NAMES =
    {"nurbs", "line", "circle", "ellipse", "parabola", "hyperbola"};

Vector unit(const Vector& v) {

    const double length = v.magnitude();

    if (length > 0.0)
        return v * (1.0 / length);

    return v;
}

nlohmann::ordered_json triple(const Point& p) {
    return {p[0], p[1], p[2]};
}

Vector vector_from_json(const nlohmann::json& data, const std::string& key) {

    const nlohmann::json& v = data.at(key);

    return Vector(v.at(0), v.at(1), v.at(2));
}

void point_to_proto(const Point& p, laika_proto::Point* out) {

    out->set_x(p[0]);
    out->set_y(p[1]);
    out->set_z(p[2]);
}

void vector_to_proto(const Vector& v, laika_proto::Vector* out) {

    out->set_x(v[0]);
    out->set_y(v[1]);
    out->set_z(v[2]);
}

Vector vector_from_proto(const laika_proto::Vector& v) {
    return Vector(v.x(), v.y(), v.z());
}

/// A parabola or hyperbola branch and a point (u, v) in its frame.
struct OpenConic {
    double radius; // Focal length, or semi-axis along x.
    double minor; // 0, or semi-axis along y.
    double u; // Point along x.
    double v; // Point along y.

    double gap(double t) const {

        if (minor > 0.0)
            return std::hypot(radius * std::cosh(t) - u, minor * std::sinh(t) - v);

        return std::hypot(t * t / (4.0 * radius) - u, t - v);
    }
};

/// Coordinates of an open conic in its frame with their first two derivatives.
struct OpenJet {
    double x; // Along x.
    double dx; // First derivative along x.
    double ddx; // Second derivative along x.
    double y; // Along y.
    double dy; // First derivative along y.
    double ddy; // Second derivative along y.
};

OpenJet open_jet(const OpenConic& conic, double t) {

    if (!(conic.minor > 0.0))
        return {
            t * t / (4.0 * conic.radius),
            t / (2.0 * conic.radius),
            1.0 / (2.0 * conic.radius),
            t,
            1.0,
            0.0
        };

    const double c = std::cosh(t);
    const double s = std::sinh(t);
    const double x = conic.radius * c;
    const double y = conic.minor * s;

    return {x, conic.radius * s, x, y, conic.minor * c, y};
}

/// Feet of the normals of a parabola through the point: the real roots of t^3 + p t + q = 0.
std::vector<double> parabola_feet(const OpenConic& conic) {

    const double radius = conic.radius;
    const double p = 8.0 * radius * radius - 4.0 * radius * conic.u;
    const double q = -8.0 * radius * radius * conic.v;
    const double disc = 0.25 * q * q + p * p * p / 27.0;

    if (disc >= 0.0)
        return {std::cbrt(-0.5 * q + std::sqrt(disc)) + std::cbrt(-0.5 * q - std::sqrt(disc))};

    std::vector<double> feet;

    for (int k = 0; k < 3; ++k) {
        const double cosine = std::clamp(1.5 * q / p * std::sqrt(-3.0 / p), -1.0, 1.0);
        const double angle = (std::acos(cosine) - Tolerance::TWO_PI * k) / 3.0;
        feet.push_back(2.0 * std::sqrt(-p / 3.0) * std::cos(angle));
    }

    return feet;
}

std::vector<double> open_starts(const OpenConic& conic) {

    if (!(conic.minor > 0.0))
        return parabola_feet(conic);

    const double side = std::acosh(std::max(1.0, conic.u / conic.radius));

    return {std::asinh(conic.v / conic.minor), side, -side};
}

/// Newton step toward a foot of a normal, half a unit downhill where the slope is not positive.
double open_step(const OpenConic& conic, double t) {

    const OpenJet at = open_jet(conic, t);
    const double x = at.x - conic.u;
    const double y = at.y - conic.v;
    const double f = x * at.dx + y * at.dy;
    const double slope = at.dx * at.dx + at.dy * at.dy + x * at.ddx + y * at.ddy;

    if (slope > 0.0)
        return std::clamp(-f / slope, -1.0, 1.0);

    if (f > 0.0)
        return -0.5;

    return 0.5;
}

/// Parameter of the point of an open conic nearest to its point (u, v).
double open_parameter(const OpenConic& conic) {

    const std::vector<double> starts = open_starts(conic);
    double best = starts[0];

    for (double t : starts) {
        for (int i = 0; i < 60; ++i) {
            const double step = open_step(conic, t);
            t += step;

            if (std::abs(step) <= 1e-16 * (1.0 + std::abs(t)))
                break;
        }

        if (conic.gap(t) < conic.gap(best))
            best = t;
    }

    return best;
}

/// Newton on (C(t) - point) . C'(t) of an ellipse from an angle.
double ellipse_foot(
    double radius,
    double minor,
    const std::array<double, 2>& point,
    double a
) {

    for (int i = 0; i < 50; ++i) {
        const double c = std::cos(a);
        const double s = std::sin(a);
        const double dx = radius * c - point[0];
        const double dy = minor * s - point[1];
        const double f = -dx * radius * s + dy * minor * c;
        const double slope = radius * radius * s * s + minor * minor * c * c - dx * radius * c -
            dy * minor * s;

        if (!(slope > 0.0) || std::abs(f / slope) <= 1e-16)
            break;

        a -= std::clamp(f / slope, -0.5, 0.5);
    }

    return a;
}

/// Nearest of the up to four feet of the normals of an ellipse, sought from each quarter turn.
double ellipse_parameter(
    double radius,
    double minor,
    const std::array<double, 2>& point,
    double start
) {

    double best = 1e300;
    double t = start;

    for (int q = 0; q < 4; ++q) {
        const double a = ellipse_foot(
            radius,
            minor,
            point,
            start + q * 0.25 * Tolerance::TWO_PI
        );
        const double distance = std::hypot(
            radius * std::cos(a) - point[0],
            minor * std::sin(a) - point[1]
        );

        if (distance < best - 1e-14 * (radius + minor)) {
            best = distance;
            t = a;
        }
    }

    return t;
}

// ═══════════════════════════════════════════════════════════════════════════
// Recognition
// ═══════════════════════════════════════════════════════════════════════════

/// Seventeen points at even parameters.
std::vector<Point> samples(const NurbsCurve& nurbs) {

    const std::pair<double, double> domain = nurbs.domain();
    std::vector<Point> points;

    for (int i = 0; i <= 16; ++i)
        points.push_back(nurbs.point_at(domain.first + (domain.second - domain.first) * i / 16));

    return points;
}

bool passes(const Curve& curve, const std::vector<Point>& points, double slack) {

    for (const Point& point : points)
        if (!(curve.closest_point(point).distance(point) <= slack))
            return false;

    return true;
}

/// Gauss-Jordan elimination with row pivots, false for a singular system.
bool eliminate(std::array<std::array<double, 6>, 5>& m) {

    for (int k = 0; k < 5; ++k) {
        int pivot = k;

        for (int i = k + 1; i < 5; ++i)
            if (std::abs(m[i][k]) > std::abs(m[pivot][k]))
                pivot = i;

        std::swap(m[k], m[pivot]);

        if (!(std::abs(m[k][k]) > 1e-14))
            return false;

        for (int i = 0; i < 5; ++i)
            if (i != k)
                for (int j = 5; j >= k; --j)
                    m[i][j] -= m[k][j] * m[i][k] / m[k][k];
    }

    return true;
}

/// An ellipse about the origin of a plane.
struct PlaneEllipse {
    double cx; // Centre along the first axis.
    double cy; // Centre along the second axis.
    double major; // Larger semi-axis.
    double minor; // Smaller semi-axis.
    double turn; // Angle of the larger semi-axis.
};

/// The ellipse of coefficients of x x, x y, y y, x and y, false for any other conic.
bool plane_ellipse(const std::array<double, 5>& conic, PlaneEllipse& out) {

    const double A = conic[0];
    const double B = conic[1];
    const double C = conic[2];
    const double D = conic[3];
    const double E = conic[4];
    const double det = 4.0 * A * C - B * B;

    if (!(det > 0.0))
        return false;

    out.cx = (B * E - 2.0 * C * D) / det;
    out.cy = (B * D - 2.0 * A * E) / det;
    const double level = 1.0 -
        (A * out.cx * out.cx + B * out.cx * out.cy + C * out.cy * out.cy + D * out.cx + E * out.cy);
    const double mid = 0.5 * (A + C);
    const double half = std::hypot(0.5 * (A - C), 0.5 * B);

    if (!(level / (mid - half) > 0.0) || !(level / (mid + half) > 0.0))
        return false;

    out.major = std::sqrt(level / (mid - half));
    out.minor = std::sqrt(level / (mid + half));
    out.turn = 0.5 * std::atan2(B, A - C) + Tolerance::PI / 2;

    return true;
}

/// A plane with an origin and two unit axes in it.
struct Frame {
    Point origin; // Origin.
    Vector e1; // First axis.
    Vector e2; // Second axis.
    Vector normal; // e1 cross e2, turning from the first sample to the later ones.
};

/// The ellipse in the plane of the samples through five of them, for a unit length of size.
bool fitted_ellipse(
    const std::vector<Point>& p,
    double size,
    Frame& frame,
    PlaneEllipse& shape
) {

    constexpr std::array<int, 5> spread = {0, 4, 8, 12, 15};
    frame.origin = Point(0, 0, 0);

    for (int i : spread)
        frame.origin += (p[i] - Point(0, 0, 0)) * 0.2;

    frame.e1 = unit(p[5] - p[0]);
    frame.normal = unit(frame.e1.cross(p[10] - p[0]));

    if (!(frame.normal.magnitude() > 0.5))
        return false;

    frame.e2 = frame.normal.cross(frame.e1);
    std::array<std::array<double, 6>, 5> m;

    for (int row = 0; row < 5; ++row) {
        const Vector offset = p[spread[row]] - frame.origin;
        const double x = offset.dot(frame.e1) / size;
        const double y = offset.dot(frame.e2) / size;
        m[row] = {x * x, x * y, y * y, x, y, 1.0};
    }

    if (!eliminate(m))
        return false;

    std::array<double, 5> conic;

    for (int k = 0; k < 5; ++k)
        conic[k] = m[k][5] / m[k][k];

    return plane_ellipse(conic, shape);
}

/// The full circle or ellipse through five of the samples, turning the way they run.
bool sampled_conic(
    const std::vector<Point>& p,
    double size,
    double slack,
    Curve& out
) {

    Frame frame;
    PlaneEllipse shape;

    if (!fitted_ellipse(
        p,
        size,
        frame,
        shape
    ))
        return false;

    const double major = shape.major * size;
    const double minor = shape.minor * size;
    const Point center = frame.origin + frame.e1 * (shape.cx * size) + frame.e2 * (shape.cy * size);
    Vector z = frame.normal;

    if ((p[0] - center).cross(p[1] - center).dot(frame.normal) < 0.0)
        z = frame.normal * -1.0;

    if (major - minor <= slack) {
        const Vector x = unit(p[0] - center);
        out = Curve::circle(
            center,
            x,
            z.cross(x),
            major
        );
    } else {
        const Vector x = frame.e1 * std::cos(shape.turn) + frame.e2 * std::sin(shape.turn);
        out = Curve::ellipse(
            center,
            x,
            z.cross(x),
            major,
            minor
        );
    }

    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
// Arcs
// ═══════════════════════════════════════════════════════════════════════════

/// Number of equal arcs of at most a quarter turn from a0 to a1.
int quarter_spans(double a0, double a1) {
    return std::max(1, static_cast<int>(std::ceil((a1 - a0) / (Tolerance::PI / 2) - 1e-9)));
}

/// A coordinate within rounding of 0 or 1 as that number.
double snapped(double v) {

    if (std::abs(v) < 1e-15)
        return 0.0;

    if (std::abs(std::abs(v) - 1.0) < 1e-15)
        return std::copysign(1.0, v);

    return v;
}

NurbsCurve line_nurbs(const Curve& curve) {

    const std::pair<double, double> domain = curve.domain();
    NurbsCurve c = NurbsCurve::create(
        false,
        1,
        {curve.point_at(domain.first), curve.point_at(domain.second)}
    );
    c.set_domain(domain.first, domain.second);

    return c;
}

/// Control point where the end tangents of an arc of an open conic from t - step to t meet.
Point tangents_meet(
    const Curve& curve,
    double t,
    double step,
    double weight
) {

    const double mid = t - 0.5 * step;
    const double radius = curve.radius();

    if (curve.kind() == Curve::Kind::Parabola)
        return curve.origin() + curve.x() * ((t - step) * t / (4.0 * radius)) + curve.y() * mid;

    return curve.origin() + curve.x() * (radius * std::cosh(mid) / weight) +
        curve.y() * (curve.minor() * std::sinh(mid) / weight);
}

/// A parabola as one polynomial arc, a hyperbola as rational arcs of at most a unit.
NurbsCurve open_nurbs(const Curve& curve) {

    const std::pair<double, double> domain = curve.domain();
    const bool parabola = curve.kind() == Curve::Kind::Parabola;
    int spans = 1;

    if (!parabola)
        spans = std::max(1, static_cast<int>(std::ceil(domain.second - domain.first - 1e-9)));

    const double step = (domain.second - domain.first) / spans;
    double w = 1.0;

    if (!parabola)
        w = std::cosh(0.5 * step);

    NurbsCurve c(
        3,
        !parabola,
        3,
        2 * spans + 1
    );

    for (int k = 0; k <= spans; ++k) {
        double t = domain.first + k * step;

        if (k == spans)
            t = domain.second;

        if (k > 0) {
            const Point q = tangents_meet(
                curve,
                t,
                step,
                w
            );
            c.set_cv_4d(
                2 * k - 1,
                q[0] * w,
                q[1] * w,
                q[2] * w,
                w
            );
        }

        const Point p = curve.point_at(t);
        c.set_cv_4d(
            2 * k,
            p[0],
            p[1],
            p[2],
            1.0
        );
        c.set_nurbsknot(2 * k, t);
        c.set_nurbsknot(2 * k + 1, t);
    }

    return c;
}

/// A circle or ellipse as rational quadratic arcs of at most a quarter turn.
NurbsCurve round_nurbs(const Curve& curve) {

    const std::pair<double, double> domain = curve.domain();
    std::vector<std::array<double, 3>> controls;
    std::vector<double> knots;
    Curve::arc(
        domain.first,
        domain.second,
        controls,
        knots
    );
    NurbsCurve c(
        3,
        true,
        3,
        static_cast<int>(controls.size())
    );

    for (size_t i = 0; i < knots.size(); ++i)
        c.set_nurbsknot(static_cast<int>(i), knots[i]);

    for (size_t i = 0; i < controls.size(); ++i) {
        const Vector along_x = curve.x() * (curve.radius() * controls[i][0]);
        const Vector along_y = curve.y() * (curve.minor() * controls[i][1]);
        const Point p = curve.origin() + along_x + along_y;
        const double w = controls[i][2];
        c.set_cv_4d(
            static_cast<int>(i),
            p[0] * w,
            p[1] * w,
            p[2] * w,
            w
        );
    }

    return c;
}

}

// ═══════════════════════════════════════════════════════════════════════════
// Constructors
// ═══════════════════════════════════════════════════════════════════════════

Curve::Curve(const NurbsCurve& nurbs)
    : m_domain{nurbs.domain().first, nurbs.domain().second},
    m_nurbs(std::make_shared<const NurbsCurve>(nurbs)) {}

Curve Curve::line(
    const Point& origin,
    const Vector& direction,
    double t0,
    double t1
) {

    Curve c;
    c.m_kind = Kind::Line;
    c.m_origin = origin;
    c.m_x = unit(direction);
    c.m_domain = {t0, t1};

    return c;
}

Curve Curve::line(const Point& a, const Point& b) {
    return line(
        a,
        b - a,
        0.0,
        a.distance(b)
    );
}

Curve Curve::circle(
    const Point& center,
    const Vector& x,
    const Vector& y,
    double radius,
    double t0,
    double t1
) {

    Curve c = ellipse(
        center,
        x,
        y,
        radius,
        radius,
        t0,
        t1
    );
    c.m_kind = Kind::Circle;

    return c;
}

Curve Curve::ellipse(
    const Point& center,
    const Vector& x,
    const Vector& y,
    double radius,
    double minor,
    double t0,
    double t1
) {

    Curve c;
    c.m_kind = Kind::Ellipse;
    c.m_origin = center;
    c.m_x = unit(x);
    c.m_y = unit(y - c.m_x * y.dot(c.m_x));
    c.m_radius = radius;
    c.m_minor = minor;
    c.m_domain = {t0, t1};

    return c;
}

Curve Curve::parabola(
    const Point& vertex,
    const Vector& x,
    const Vector& y,
    double focal,
    double t0,
    double t1
) {

    Curve c = ellipse(
        vertex,
        x,
        y,
        focal,
        0.0,
        t0,
        t1
    );
    c.m_kind = Kind::Parabola;

    return c;
}

Curve Curve::hyperbola(
    const Point& center,
    const Vector& x,
    const Vector& y,
    double radius,
    double minor,
    double t0,
    double t1
) {

    Curve c = ellipse(
        center,
        x,
        y,
        radius,
        minor,
        t0,
        t1
    );
    c.m_kind = Kind::Hyperbola;

    return c;
}

Curve Curve::recognized(const NurbsCurve& nurbs, double tolerance) {

    if (!nurbs.is_valid())
        return Curve(nurbs);

    const std::vector<Point> p = samples(nurbs);
    double size = 0.0;

    for (const Point& q : p)
        size = std::max(size, q.distance(p[0]));

    if (!(size > 0.0))
        return Curve(nurbs);

    const double slack = tolerance * size;
    const double chord = p.back().distance(p[0]);
    const Curve segment = line(p[0], p.back());

    if (chord > 0.5 * size && passes(segment, p, slack))
        return segment;

    Curve c;

    if (!sampled_conic(
        p,
        size,
        slack,
        c
    ) ||
        !passes(c, p, slack))
        return Curve(nurbs);

    const double t0 = c.closest_parameter(p[0]);
    double t = t0;

    for (size_t i = 1; i < p.size(); ++i)
        t = wrapped(c.closest_parameter(p[i]), t - 1e-9, Tolerance::TWO_PI);

    if (chord <= slack)
        t = t0 + Tolerance::TWO_PI;

    c.m_domain = {t0, t};

    return c;
}

// ═══════════════════════════════════════════════════════════════════════════
// Accessors
// ═══════════════════════════════════════════════════════════════════════════

bool Curve::is_valid() const {

    if (m_kind == Kind::Nurbs)
        return m_nurbs && m_nurbs->is_valid();

    if (m_kind == Kind::Line)
        return true;

    return m_radius > 0.0 && (m_minor > 0.0 || m_kind == Kind::Parabola);
}

std::pair<double, double> Curve::domain() const {
    return {m_domain[0], m_domain[1]};
}

bool Curve::set_domain(double t0, double t1) {

    if (!(t0 < t1))
        return false;

    if (m_kind == Kind::Nurbs) {
        NurbsCurve trimmed = *m_nurbs;

        if (!trimmed.trim(t0, t1))
            return false;

        m_domain = {trimmed.domain().first, trimmed.domain().second};
        m_nurbs = std::make_shared<const NurbsCurve>(std::move(trimmed));

        return true;
    }

    m_nurbs.reset();
    m_domain = {t0, t1};

    return true;
}

double Curve::period() const {

    if (m_kind == Kind::Circle || m_kind == Kind::Ellipse)
        return Tolerance::TWO_PI;

    return 0.0;
}

bool Curve::is_closed() const {

    if (m_kind == Kind::Nurbs)
        return m_nurbs && m_nurbs->is_closed();

    return period() > 0.0 && m_domain[1] - m_domain[0] >= Tolerance::TWO_PI * (1.0 - 1e-15);
}

// ═══════════════════════════════════════════════════════════════════════════
// Evaluation
// ═══════════════════════════════════════════════════════════════════════════

xyz Curve::point(double t) const {

    if (m_kind == Kind::Nurbs)
        return m_nurbs->point(t);

    const xyz o = m_origin;
    const xyz x = m_x;
    const xyz y = m_y;

    switch (m_kind) {
    case Kind::Line:
        return o + x * t;
    case Kind::Parabola:
        return o + x * (t * t / (4.0 * m_radius)) + y * t;
    case Kind::Hyperbola:
        return o + x * (m_radius * std::cosh(t)) + y * (m_minor * std::sinh(t));
    default:
        return o + x * (m_radius * std::cos(t)) + y * (m_minor * std::sin(t));
    }
}

void Curve::jet(double t, int derivative_count, std::array<xyz, 3>& out) const {

    const xyz o = m_origin;
    const xyz x = m_x;
    const xyz y = m_y;

    switch (m_kind) {
    case Kind::Nurbs:
        m_nurbs->jet(t, derivative_count, out);
        return;
    case Kind::Line:
        out = {o + x * t, x, {0.0, 0.0, 0.0}};
        return;
    case Kind::Parabola:
        out[0] = o + x * (t * t / (4.0 * m_radius)) + y * t;
        out[1] = x * (t / (2.0 * m_radius)) + y;
        out[2] = x * (1.0 / (2.0 * m_radius));
        return;
    case Kind::Hyperbola: {
        const double c = std::cosh(t);
        const double s = std::sinh(t);
        out[0] = o + x * (m_radius * c) + y * (m_minor * s);
        out[1] = x * (m_radius * s) + y * (m_minor * c);
        out[2] = x * (m_radius * c) + y * (m_minor * s);

        return;
    }
    default: {
        const double c = std::cos(t);
        const double s = std::sin(t);
        out[0] = o + x * (m_radius * c) + y * (m_minor * s);
        out[1] = x * (-m_radius * s) + y * (m_minor * c);
        out[2] = x * -(m_radius * c) + y * -(m_minor * s);
    }
    }
}

std::vector<Vector> Curve::evaluate(double t, int derivative_count) const {

    if (m_kind == Kind::Nurbs)
        return m_nurbs->evaluate(t, derivative_count);

    std::array<xyz, 3> d;
    jet(t, derivative_count, d);
    std::vector<Vector> result = {Vector(d[0])};

    if (derivative_count > 0) {
        if (m_kind == Kind::Line)
            result.push_back(m_x);
        else
            result.emplace_back(d[1]);
    }

    if (derivative_count > 1)
        result.emplace_back(d[2]);

    return result;
}

Vector Curve::tangent_at(double t) const {

    if (m_kind == Kind::Line)
        return unit(m_x);

    if (m_kind == Kind::Nurbs)
        return m_nurbs->tangent_at(t);

    std::array<xyz, 3> d;
    jet(t, 1, d);

    return unit(Vector(d[1]));
}

double Curve::closest_parameter(const xyz& point) const {

    if (m_kind == Kind::Nurbs)
        return m_nurbs->closest_parameter(Point(point));

    const xyz d = point - xyz(m_origin);
    const xyz x = m_x;
    const xyz y = m_y;
    const double u = d.dot(x);

    if (m_kind == Kind::Line)
        return u;

    const double v = d.dot(y);

    if (m_kind == Kind::Parabola || m_kind == Kind::Hyperbola)
        return open_parameter({m_radius, m_minor, u, v});

    double t = std::atan2(v / m_minor, u / m_radius);

    if (m_kind == Kind::Ellipse)
        t = ellipse_parameter(
            m_radius,
            m_minor,
            {u, v},
            t
        );

    return wrapped(t, m_domain[0], Tolerance::TWO_PI);
}

Point Curve::closest_point(const xyz& point) const {
    return point_at(closest_parameter(point));
}

AABB Curve::aabb() const {
    return AABB::from_nurbscurve(nurbs(), 0.0, true);
}

// ═══════════════════════════════════════════════════════════════════════════
// Mutators
// ═══════════════════════════════════════════════════════════════════════════

double Curve::similarity(const Xform& xform) {

    const Vector a = xform.transform_vector(Vector(1, 0, 0));
    const Vector b = xform.transform_vector(Vector(0, 1, 0));
    const Vector c = xform.transform_vector(Vector(0, 0, 1));
    const double s = a.magnitude();
    const double slack = 1e-12 * s * s;
    const bool square = std::abs(a.dot(b)) <= slack && std::abs(a.dot(c)) <= slack &&
        std::abs(b.dot(c)) <= slack;
    const bool even = std::abs(b.dot(b) - s * s) <= slack && std::abs(c.dot(c) - s * s) <= slack;

    if (s > 0.0 && square && even)
        return s;

    return 0.0;
}

void Curve::transform(const Xform& xform) {

    double s;

    if (m_kind == Kind::Line)
        s = xform.transform_vector(m_x).magnitude();
    else
        s = similarity(xform);

    if (m_kind == Kind::Nurbs || !(s > 0.0)) {
        NurbsCurve moved = nurbs();
        moved.transform(xform);
        *this = Curve(moved);

        return;
    }

    m_origin = xform.transform_point(m_origin);
    m_x = unit(xform.transform_vector(m_x));
    m_y = unit(xform.transform_vector(m_y));
    m_radius *= s;
    m_minor *= s;

    if (m_kind == Kind::Line || m_kind == Kind::Parabola)
        m_domain = {m_domain[0] * s, m_domain[1] * s};

    m_nurbs.reset();
}

Curve Curve::transformed(const Xform& xform) const {

    Curve c = *this;
    c.transform(xform);

    return c;
}

void Curve::reverse() {

    if (m_kind == Kind::Nurbs) {
        NurbsCurve reversed = *m_nurbs;
        reversed.reverse();
        m_nurbs = std::make_shared<const NurbsCurve>(std::move(reversed));

        return;
    }

    if (m_kind == Kind::Line)
        m_x *= -1.0;
    else
        m_y *= -1.0;

    m_domain = {-m_domain[1], -m_domain[0]};
    m_nurbs.reset();
}

// ═══════════════════════════════════════════════════════════════════════════
// NURBS
// ═══════════════════════════════════════════════════════════════════════════

void Curve::arc(
    double a0,
    double a1,
    std::vector<std::array<double, 3>>& controls,
    std::vector<double>& knots
) {

    const int spans = quarter_spans(a0, a1);
    const double step = (a1 - a0) / spans;
    const double weight = std::cos(0.5 * step);
    controls.clear();
    knots.clear();

    for (int k = 0; k <= spans; ++k) {
        double a = a0 + k * step;

        if (k == spans)
            a = a1;

        if (k > 0) {
            const double x = snapped(std::cos(a - 0.5 * step) / weight);
            const double y = snapped(std::sin(a - 0.5 * step) / weight);
            controls.push_back({x, y, weight});
        }

        controls.push_back({snapped(std::cos(a)), snapped(std::sin(a)), 1.0});
        knots.insert(knots.end(), 2, a);
    }
}

double Curve::rational(double angle, double a0, double a1) {

    const int spans = quarter_spans(a0, a1);
    const double step = (a1 - a0) / spans;
    const int k = std::clamp(static_cast<int>(std::floor((angle - a0) / step)), 0, spans - 1);
    const double tangent = std::tan(0.5 * (angle - a0 - (k + 0.5) * step));

    return a0 + step * (k + 0.5 * (1.0 + tangent / std::tan(0.25 * step)));
}

double Curve::angle(double parameter, double a0, double a1) {

    const int spans = quarter_spans(a0, a1);
    const double step = (a1 - a0) / spans;
    const int k = std::clamp(static_cast<int>(std::floor((parameter - a0) / step)), 0, spans - 1);
    const double along = 2.0 * (parameter - a0 - k * step) / step - 1.0;

    return a0 + (k + 0.5) * step + 2.0 * std::atan(along * std::tan(0.25 * step));
}

const NurbsCurve& Curve::nurbs() const {

    static const NurbsCurve invalid;

    if (m_nurbs)
        return *m_nurbs;

    if (!is_valid() || !(m_domain[0] < m_domain[1]))
        return invalid;

    NurbsCurve c;

    if (m_kind == Kind::Line)
        c = line_nurbs(*this);
    else if (m_kind == Kind::Parabola || m_kind == Kind::Hyperbola)
        c = open_nurbs(*this);
    else
        c = round_nurbs(*this);

    m_nurbs = std::make_shared<const NurbsCurve>(std::move(c));

    return *m_nurbs;
}

// ═══════════════════════════════════════════════════════════════════════════
// JSON
// ═══════════════════════════════════════════════════════════════════════════

nlohmann::ordered_json Curve::jsondump() const {

    nlohmann::ordered_json j;
    j["domain"] = {m_domain[0], m_domain[1]};
    j["kind"] = std::string(NAMES[static_cast<int>(m_kind)]);

    if (m_kind == Kind::Nurbs) {
        j["nurbs"] = nlohmann::ordered_json();

        if (m_nurbs)
            j["nurbs"] = m_nurbs->jsondump();

        j["type"] = "Curve";

        return j;
    }

    j["minor"] = m_minor;
    j["origin"] = triple(m_origin);
    j["radius"] = m_radius;
    j["type"] = "Curve";
    j["x"] = triple(Point(m_x[0], m_x[1], m_x[2]));
    j["y"] = triple(Point(m_y[0], m_y[1], m_y[2]));

    return j;
}

Curve Curve::jsonload(const nlohmann::json& data) {

    const std::string kind = data.value("kind", "nurbs");

    if (kind == "nurbs") {
        if (data.contains("nurbs") && data["nurbs"].is_object())
            return Curve(NurbsCurve::jsonload(data["nurbs"]));

        return Curve();
    }

    const Vector o = vector_from_json(data, "origin");
    Curve c;
    c.m_kind = static_cast<Kind>(std::find(NAMES.begin(), NAMES.end(), kind) - NAMES.begin());
    c.m_origin = Point(o[0], o[1], o[2]);
    c.m_x = vector_from_json(data, "x");
    c.m_y = vector_from_json(data, "y");
    c.m_radius = data.at("radius");
    c.m_minor = data.at("minor");
    c.m_domain = {data.at("domain").at(0), data.at("domain").at(1)};

    if (c.m_kind > Kind::Hyperbola)
        return Curve();

    return c;
}

// ═══════════════════════════════════════════════════════════════════════════
// Protobuf
// ═══════════════════════════════════════════════════════════════════════════

laika_proto::BRepCurve Curve::to_proto() const {

    laika_proto::BRepCurve proto;
    proto.set_kind(static_cast<laika_proto::BRepCurveKind>(m_kind));

    if (m_kind == Kind::Nurbs) {
        if (m_nurbs)
            *proto.mutable_nurbs() = m_nurbs->to_proto();

        return proto;
    }

    point_to_proto(m_origin, proto.mutable_origin());
    vector_to_proto(m_x, proto.mutable_x());
    vector_to_proto(m_y, proto.mutable_y());
    proto.set_radius(m_radius);
    proto.set_minor(m_minor);
    proto.set_t0(m_domain[0]);
    proto.set_t1(m_domain[1]);

    return proto;
}

Curve Curve::from_proto(const laika_proto::BRepCurve& proto) {

    if (proto.kind() == laika_proto::CURVE_NURBS) {
        if (proto.has_nurbs())
            return Curve(NurbsCurve::from_proto(proto.nurbs()));

        return Curve();
    }

    if (proto.kind() > laika_proto::CURVE_HYPERBOLA)
        return Curve();

    Curve c;
    c.m_kind = static_cast<Kind>(proto.kind());
    c.m_origin = Point(proto.origin().x(), proto.origin().y(), proto.origin().z());
    c.m_x = vector_from_proto(proto.x());
    c.m_y = vector_from_proto(proto.y());
    c.m_radius = proto.radius();
    c.m_minor = proto.minor();
    c.m_domain = {proto.t0(), proto.t1()};

    return c;
}

// ═══════════════════════════════════════════════════════════════════════════
// Curve2d
// ═══════════════════════════════════════════════════════════════════════════

Curve2d Curve2d::line(
    double u0,
    double v0,
    double u1,
    double v1
) {
    return Curve::line(Point(u0, v0, 0), Point(u1, v1, 0));
}

Curve2d Curve2d::shifted(double du, double dv) const {
    return transformed(Xform::translation(du, dv, 0));
}

}
