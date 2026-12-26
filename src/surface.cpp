#include "surface.h"
#include "brep.pb.h"
#include "nurbs_implicit.h"
#include <algorithm>
#include <cmath>
#include <string>
#include <string_view>

namespace laika_cpp {

namespace {

constexpr std::array<std::string_view, 8> NAMES =
    {"nurbs", "plane", "cylinder", "cone", "sphere", "torus", "revolution", "extrusion"};

Vector unit(const Vector& v) {

    const double length = v.magnitude();

    if (length > 0.0)
        return v * (1.0 / length);

    return v;
}

nlohmann::ordered_json triple(const Point& p) {
    return {p[0], p[1], p[2]};
}

nlohmann::ordered_json triple(const Vector& v) {
    return {v[0], v[1], v[2]};
}

Vector vector_from_json(const nlohmann::json& data, const std::string& key) {

    const nlohmann::json& v = data.at(key);

    return Vector(v.at(0), v.at(1), v.at(2));
}

void vector_to_proto(const Vector& v, laika_proto::Vector* out) {

    out->set_x(v[0]);
    out->set_y(v[1]);
    out->set_z(v[2]);
}

Vector vector_from_proto(const laika_proto::Vector& v) {
    return Vector(v.x(), v.y(), v.z());
}

/// t moved by whole periods to lie in, or else nearest to, [lo, hi].
double turned_into(
    double t,
    double lo,
    double hi,
    double period
) {

    if (!(period > 0.0))
        return t;

    const double turned = Curve::wrapped(t, lo, period);

    if (turned > hi && turned - hi > lo - (turned - period))
        return turned - period;

    return turned;
}

/// Whether a point (rho, h) is nearer to a cone beyond its apex, at the opposite angle.
bool beyond_apex(
    double radius,
    double semi_angle,
    double rho,
    double h
) {

    const double c = std::cos(semi_angle);
    const double s = std::sin(semi_angle);

    return std::abs((-rho - radius) * c - h * s) < std::abs((rho - radius) * c - h * s);
}

/// Whether a point (rho, h) is nearer to a spindle torus from the opposite side of the axis.
bool beyond_axis(
    double radius,
    double minor,
    double rho,
    double h
) {

    const double far = std::abs(std::hypot(rho + radius, h) - minor);

    return far < std::abs(std::hypot(rho - radius, h) - minor);
}

// ═══════════════════════════════════════════════════════════════════════════
// Recognition
// ═══════════════════════════════════════════════════════════════════════════

/// A NURBS surface with its domain.
struct Patch {
    const NurbsSurface& nurbs; // The surface.
    double s0; // Start of u.
    double s1; // End of u.
    double t0; // Start of v.
    double t1; // End of v.

    Point at(double s, double t) const {
        return nurbs.point_at(s0 + s * (s1 - s0), t0 + t * (t1 - t0));
    }

    Point middle() const {
        return nurbs.point_at(0.5 * (s0 + s1), 0.5 * (t0 + t1));
    }
};

/// Normal of the plane of three points of the patch where the other parameter is at a fraction.
Vector circle_axis(const Patch& patch, int direction, double at) {

    std::array<Point, 3> p;
    const std::array<double, 3> fractions = {0.1, 0.4, 0.8};

    for (int k = 0; k < 3; ++k) {
        if (direction == 0)
            p[k] = patch.at(fractions[k], at);
        else
            p[k] = patch.at(at, fractions[k]);
    }

    return unit((p[1] - p[0]).cross(p[2] - p[0]));
}

/// Axis of a sphere: the normal of the patch's parallel circles, else through its pole, else z.
Vector sphere_axis(const Patch& patch, double radius, double tolerance) {

    for (int d = 0; d < 2; ++d) {
        const Vector a = circle_axis(patch, d, 0.3);
        const Vector b = circle_axis(patch, d, 0.7);
        const Vector c = circle_axis(patch, d, 0.5);

        if (a.magnitude() > 0.5 && std::abs(a.dot(b)) > 1.0 - 1e-9 &&
            std::abs(a.dot(c)) > 1.0 - 1e-9)
            return a;
    }

    const Point corner = patch.nurbs.point_at(patch.s0, patch.t0);
    const Point across = patch.nurbs.point_at(0.5 * (patch.s0 + patch.s1), patch.t0);
    const Vector pole = patch.nurbs.point_at(patch.s0, patch.t1) - corner;

    if (corner.distance(across) <= tolerance && pole.magnitude() > radius)
        return pole;

    return Vector(0, 0, 1);
}

Surface recognized_plane(const Patch& patch, Vector axis) {

    const double s = 0.5 * (patch.s0 + patch.s1);
    const double t = 0.5 * (patch.t0 + patch.t1);

    if (axis.dot(patch.nurbs.normal_at(s, t)) < 0.0)
        axis *= -1.0;

    const Point corner = patch.nurbs.point_at(patch.s0, patch.t0);

    return Surface::plane(corner, axis, patch.nurbs.point_at(patch.s1, patch.t0) - corner);
}

Surface recognized_sphere(
    const Patch& patch,
    const Point& center,
    double radius,
    double tolerance
) {

    const Vector axis = sphere_axis(patch, radius, tolerance);
    const Vector out = patch.nurbs.point_at(patch.s0, 0.5 * (patch.t0 + patch.t1)) - center;

    if (out.cross(axis).magnitude() > 0.5 * radius)
        return Surface::sphere(
            center,
            axis,
            out,
            radius
        );

    return Surface::sphere(
        center,
        axis,
        Vector(axis[1], axis[2], axis[0]),
        radius
    );
}

/// The cylinder (kind 3), cone (4) or torus (5) of an implicit form, angle 0 at the first corner.
Surface recognized_round(
    const Patch& patch,
    const nurbs_implicit::Implicit& form,
    double tolerance
) {

    const Point point(form.point[0], form.point[1], form.point[2]);
    const Point mid = patch.middle();
    Vector axis(form.axis[0], form.axis[1], form.axis[2]);

    if (form.kind == 4 && (mid - point).dot(axis) < 0.0)
        axis *= -1.0;

    Vector out = patch.nurbs.point_at(patch.s0, patch.t0) - point;

    if (!((out - axis * out.dot(axis)).magnitude() > tolerance))
        out = mid - point;

    if (form.kind == 3)
        return Surface::cylinder(
            point,
            axis,
            out,
            form.radius
        );

    if (form.kind == 4)
        return Surface::cone(
            point,
            axis,
            out,
            0.0,
            form.radius
        );

    return Surface::torus(
        point,
        axis,
        out,
        form.radius,
        form.minor
    );
}

/// Whether a point lies at a pole of a sphere or the apex of a cone, where the angle is free.
bool at_pole(
    const nurbs_implicit::Implicit& form,
    const Point& p,
    double v,
    double tolerance
) {

    if (form.kind == 2)
        return std::abs(std::abs(v) - 0.5 * Tolerance::PI) < 1e-9;

    if (form.kind != 4)
        return false;

    return (p - Point(form.point[0], form.point[1], form.point[2])).magnitude() <= tolerance;
}

/// Parameters along one row of the grid of a patch, each following its neighbour.
struct Row {
    std::array<std::pair<double, double>, 9> uv; // Parameters.
    std::array<bool, 9> known{}; // Whether set.

    /// The entry before j where it is set, else that of the row before.
    int near(int j) const {

        if (j > 0 && known[j - 1])
            return j - 1;

        return j;
    }
};

/// Take the parameters of a grid point into the row and the box, following its neighbour.
void extend(
    const Surface& s,
    bool pole,
    int j,
    std::pair<double, double> uv,
    Row& row,
    std::array<double, 4>& box
) {

    const int near = row.near(j);
    const bool follows = row.known[near];

    if (follows) {
        const std::pair<double, double> last = row.uv[near];

        if (pole)
            uv.first = last.first;

        uv = s.adjusted(uv.first, uv.second, {last.first, last.first, last.second, last.second});
    }

    if (!pole || follows) {
        row.uv[j] = uv;
        row.known[j] = true;
        box[0] = std::min(box[0], uv.first);
        box[1] = std::max(box[1], uv.first);
    }

    box[2] = std::min(box[2], uv.second);
    box[3] = std::max(box[3], uv.second);
}

/// Parameter box of a patch on a surface, false where a grid point is off the surface.
bool extent(
    const Surface& s,
    const Patch& patch,
    const nurbs_implicit::Implicit& form,
    double tolerance,
    std::array<double, 4>& box
) {

    box = {1e300, -1e300, 1e300, -1e300};
    Row row;

    for (int i = 0; i <= 8; ++i)
        for (int j = 0; j <= 8; ++j) {
            const Point p = patch.nurbs.point_at(
                patch.s0 + (patch.s1 - patch.s0) * i / 8,
                patch.t0 + (patch.t1 - patch.t0) * j / 8
            );

            if (s.distance(p) > 10.0 * tolerance)
                return false;

            const std::pair<double, double> uv = s.closest_parameters(p);
            const bool pole = at_pole(
                form,
                p,
                uv.second,
                tolerance
            );
            extend(
                s,
                pole,
                j,
                uv,
                row,
                box
            );
        }

    for (int d = 0; d < 2; ++d)
        if (s.period(d) > 0.0 && box[2 * d + 1] - box[2 * d] > Tolerance::TWO_PI - 1e-9)
            box[2 * d + 1] = box[2 * d] + Tolerance::TWO_PI;

    return box[0] < box[1] && box[2] < box[3];
}

// ═══════════════════════════════════════════════════════════════════════════
// NURBS of an elementary surface
// ═══════════════════════════════════════════════════════════════════════════

/// Controls and knots along one parameter.
struct Strip {
    std::vector<std::array<double, 3>> controls; // Unit arc or (distance, height), and weight.
    std::vector<double> knots; // Knots.
};

/// Arc of a radius about a point at an offset from the axis.
Strip tube(
    double offset,
    double radius,
    double v0,
    double v1
) {

    Strip strip;
    Curve::arc(
        v0,
        v1,
        strip.controls,
        strip.knots
    );

    for (std::array<double, 3>& c : strip.controls)
        c = {offset + radius * c[0], radius * c[1], c[2]};

    return strip;
}

void set_knots(NurbsSurface& surface, int direction, const std::vector<double>& knots) {
    for (size_t i = 0; i < knots.size(); ++i)
        surface.set_nurbsknot(direction, static_cast<int>(i), knots[i]);
}

NurbsSurface flat_nurbs(const Surface& plane, const std::array<double, 4>& domain) {

    NurbsSurface s(
        3,
        false,
        2,
        2,
        2,
        2
    );
    set_knots(s, 0, {domain[0], domain[1]});
    set_knots(s, 1, {domain[2], domain[3]});

    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j)
            s.set_cv(i, j, plane.origin() + plane.x() * domain[i] + plane.y() * domain[2 + j]);

    return s;
}

/// Surface about the axis of a frame from the arc across it and the section along it.
NurbsSurface round_nurbs(
    const Surface& frame,
    const Strip& across,
    const Strip& along,
    int order
) {

    const int rows = static_cast<int>(across.controls.size());
    const int columns = static_cast<int>(along.controls.size());
    NurbsSurface s(
        3,
        true,
        3,
        order,
        rows,
        columns
    );
    set_knots(s, 0, across.knots);
    set_knots(s, 1, along.knots);

    for (int i = 0; i < rows; ++i)
        for (int j = 0; j < columns; ++j) {
            const std::array<double, 3>& a = across.controls[i];
            const std::array<double, 3>& b = along.controls[j];
            const Point p = frame.origin() + frame.x() * (b[0] * a[0]) + frame.y() * (b[0] * a[1]) +
                frame.z() * b[1];
            const double w = a[2] * b[2];
            s.set_cv_4d(
                i,
                j,
                p[0] * w,
                p[1] * w,
                p[2] * w,
                w
            );
        }

    return s;
}

}

// ═══════════════════════════════════════════════════════════════════════════
// Constructors
// ═══════════════════════════════════════════════════════════════════════════

Surface::Surface(const NurbsSurface& nurbs)
    : m_domain{
        nurbs.domain(0).first,
        nurbs.domain(0).second,
        nurbs.domain(1).first,
        nurbs.domain(1).second
    },
    m_nurbs(std::make_shared<const NurbsSurface>(nurbs)) {}

Surface Surface::analytic(
    Kind kind,
    const Point& origin,
    const Vector& z,
    const Vector& x,
    double radius,
    double minor,
    const std::array<double, 4>& domain
) {

    Surface s;
    s.m_kind = kind;
    s.m_origin = origin;
    s.m_z = unit(z);
    s.m_x = unit(x - s.m_z * x.dot(s.m_z));
    s.m_y = s.m_z.cross(s.m_x);
    s.m_radius = radius;
    s.m_minor = minor;
    s.m_domain = domain;

    return s;
}

Surface Surface::plane(
    const Point& origin,
    const Vector& z,
    const Vector& x,
    const std::array<double, 4>& domain
) {
    return analytic(
        Kind::Plane,
        origin,
        z,
        x,
        0.0,
        0.0,
        domain
    );
}

Surface Surface::cylinder(
    const Point& origin,
    const Vector& z,
    const Vector& x,
    double radius,
    const std::array<double, 4>& domain
) {
    return analytic(
        Kind::Cylinder,
        origin,
        z,
        x,
        radius,
        0.0,
        domain
    );
}

Surface Surface::cone(
    const Point& origin,
    const Vector& z,
    const Vector& x,
    double radius,
    double semi_angle,
    const std::array<double, 4>& domain
) {
    return analytic(
        Kind::Cone,
        origin,
        z,
        x,
        radius,
        semi_angle,
        domain
    );
}

Surface Surface::sphere(
    const Point& origin,
    const Vector& z,
    const Vector& x,
    double radius,
    const std::array<double, 4>& domain
) {
    return analytic(
        Kind::Sphere,
        origin,
        z,
        x,
        radius,
        0.0,
        domain
    );
}

Surface Surface::torus(
    const Point& origin,
    const Vector& z,
    const Vector& x,
    double radius,
    double minor,
    const std::array<double, 4>& domain
) {
    return analytic(
        Kind::Torus,
        origin,
        z,
        x,
        radius,
        minor,
        domain
    );
}

Surface Surface::recognized(const NurbsSurface& nurbs, double tolerance) {

    if (!nurbs.is_valid())
        return Surface(nurbs);

    const nurbs_implicit::Implicit form = nurbs_implicit::recognize(nurbs, tolerance);
    const std::pair<double, double> u = nurbs.domain(0);
    const std::pair<double, double> v = nurbs.domain(1);
    const Patch patch{nurbs, u.first, u.second, v.first, v.second};
    Surface s;

    if (form.kind == 1)
        s = recognized_plane(patch, Vector(form.axis[0], form.axis[1], form.axis[2]));
    else if (form.kind == 2)
        s = recognized_sphere(
            patch,
            Point(form.point[0], form.point[1], form.point[2]),
            form.radius,
            tolerance
        );
    else if (form.kind >= 3 && form.kind <= 5)
        s = recognized_round(patch, form, tolerance);
    else
        return Surface(nurbs);

    std::array<double, 4> box;

    if (!extent(
        s,
        patch,
        form,
        tolerance,
        box
    ))
        return Surface(nurbs);

    s.m_domain = box;

    return s;
}

// ═══════════════════════════════════════════════════════════════════════════
// Accessors
// ═══════════════════════════════════════════════════════════════════════════

bool Surface::right_handed() const {
    return m_x.cross(m_y).dot(m_z) > 0.0;
}

bool Surface::is_valid() const {

    if (m_kind == Kind::Nurbs)
        return m_nurbs && m_nurbs->is_valid();

    if (m_profile)
        return m_profile->is_valid();

    if (m_kind == Kind::Plane)
        return true;

    if (m_kind == Kind::Cone)
        return m_radius >= 0.0 && std::abs(m_minor) < 0.5 * Tolerance::PI;

    if (m_kind == Kind::Torus)
        return m_radius > 0.0 && m_minor > 0.0;

    return m_radius > 0.0;
}

std::pair<double, double> Surface::domain(int dir) const {
    return {m_domain[2 * dir], m_domain[2 * dir + 1]};
}

bool Surface::set_domain(int dir, double t0, double t1) {

    if (!(t0 < t1) || dir < 0 || dir > 1)
        return false;

    if (m_kind == Kind::Nurbs) {
        NurbsSurface trimmed;

        if (!m_nurbs->trimmed_bare(dir, {t0, t1}, trimmed))
            return false;

        m_nurbs = std::make_shared<const NurbsSurface>(std::move(trimmed));
    } else
        m_nurbs.reset();

    m_domain[2 * dir] = t0;
    m_domain[2 * dir + 1] = t1;

    return true;
}

double Surface::period(int dir) const {

    int along = 1;

    if (m_kind == Kind::Extrusion)
        along = 0;

    if (m_profile && dir == along)
        return m_profile->period();

    if (m_kind == Kind::Extrusion)
        return 0.0;

    if (dir == 0 && m_kind != Kind::Nurbs && m_kind != Kind::Plane)
        return Tolerance::TWO_PI;

    if (dir == 1 && m_kind == Kind::Torus)
        return Tolerance::TWO_PI;

    return 0.0;
}

std::pair<double, double> Surface::adjusted(
    double u,
    double v,
    const std::array<double, 4>& box
) const {
    return {
        turned_into(
            u,
            box[0],
            box[1],
            period(0)
        ),
        turned_into(
            v,
            box[2],
            box[3],
            period(1)
        )
    };
}

int Surface::coincident(const Surface& other, double tolerance) const {

    if (m_kind == Kind::Nurbs || other.m_kind == Kind::Nurbs)
        return m_kind == other.m_kind && m_nurbs == other.m_nurbs && m_nurbs;

    if (m_profile || other.m_profile)
        return sweep_coincident(other, tolerance);

    double radius_slack = tolerance;
    double minor_slack = tolerance;

    if (m_kind == Kind::Cone) {
        radius_slack = tolerance * 1e300;
        minor_slack = tolerance / (1.0 + m_radius + other.m_radius);
    }

    if (m_kind != other.m_kind || std::abs(m_radius - other.m_radius) > radius_slack ||
        std::abs(std::abs(m_minor) - std::abs(other.m_minor)) > minor_slack)
        return 0;

    const double reach = 1.0 + m_radius;
    const std::array<std::array<double, 2>, 4> samples = {
        {{0.3, 0.2 * reach}, {1.7, -0.4 * reach}, {3.1, 0.9 * reach}, {4.9, -1.1 * reach}}
    };
    double alike = 0.0;

    for (const std::array<double, 2>& uv : samples) {
        double v = uv[1];

        if (m_kind == Kind::Sphere)
            v = 0.5 * std::sin(uv[1]);
        else if (m_kind == Kind::Cone)
            v = std::copysign(uv[1], std::sin(other.m_minor));

        const Point p = other.point_at(uv[0], v);

        if (distance(p) > tolerance)
            return 0;

        const std::pair<double, double> own = closest_parameters(p);
        alike += normal_at(own.first, own.second).dot(other.normal_at(uv[0], v));
    }

    if (alike > 0.0)
        return 1;

    return -1;
}

// ═══════════════════════════════════════════════════════════════════════════
// Evaluation
// ═══════════════════════════════════════════════════════════════════════════

std::array<double, 6> Surface::profile(double v) const {

    if (m_kind == Kind::Cylinder)
        return {m_radius, 0, 0, v, 1, 0};

    double angle = v;

    if (m_kind == Kind::Cone)
        angle = m_minor;

    const double c = std::cos(angle);
    const double s = std::sin(angle);

    if (m_kind == Kind::Cone)
        return {m_radius + v * s, s, 0, v * c, c, 0};

    if (m_kind == Kind::Sphere)
        return {
            m_radius * c,
            -m_radius * s,
            -m_radius * c,
            m_radius * s,
            m_radius * c,
            -m_radius * s
        };

    return {
        m_radius + m_minor * c,
        -m_minor * s,
        -m_minor * c,
        m_minor * s,
        m_minor * c,
        -m_minor * s
    };
}

xyz Surface::point(double u, double v) const {

    if (m_kind == Kind::Nurbs)
        return m_nurbs->point_at(u, v);

    if (m_profile)
        return sweep_evaluate(u, v, 0)[0];

    const xyz o = m_origin;
    const xyz x = m_x;
    const xyz y = m_y;

    if (m_kind == Kind::Plane)
        return o + x * u + y * v;

    const std::array<double, 6> f = profile(v);

    return o + x * (f[0] * std::cos(u)) + y * (f[0] * std::sin(u)) + xyz(m_z) * f[3];
}

void Surface::jet(
    double u,
    double v,
    int derivative_count,
    std::array<xyz, 6>& out
) const {

    if (m_kind == Kind::Nurbs) {
        m_nurbs->jet(
            u,
            v,
            derivative_count,
            out
        );

        return;
    }

    if (m_profile) {
        const std::vector<Vector> d = sweep_evaluate(u, v, derivative_count);
        std::copy(d.begin(), d.end(), out.begin());

        return;
    }

    const xyz o = m_origin;
    const xyz x = m_x;
    const xyz y = m_y;
    const xyz z = m_z;
    const xyz zero{0.0, 0.0, 0.0};

    if (m_kind == Kind::Plane) {
        if (derivative_count > 1)
            out = {o + x * u + y * v, y, zero, x, zero, zero};
        else
            out = {o + x * u + y * v, y, x, zero, zero, zero};

        return;
    }

    const std::array<double, 6> f = profile(v);
    const double c = std::cos(u);
    const double s = std::sin(u);
    const xyz p = o + x * (f[0] * c) + y * (f[0] * s) + z * f[3];
    const xyz e = x * c + y * s;
    const xyz t = x * -s + y * c;

    if (derivative_count > 1)
        out = {p, e * f[1] + z * f[4], e * f[2] + z * f[5], t * f[0], t * f[1], e * -f[0]};
    else
        out = {p, e * f[1] + z * f[4], t * f[0], zero, zero, zero};
}

std::vector<Vector> Surface::evaluate(double u, double v, int derivative_count) const {

    if (m_kind == Kind::Nurbs)
        return m_nurbs->evaluate(u, v, derivative_count);

    if (m_profile)
        return sweep_evaluate(u, v, derivative_count);

    if (m_kind == Kind::Plane && derivative_count > 1)
        return {Vector(point(u, v)), m_y, Vector(), m_x, Vector(), Vector()};

    if (m_kind == Kind::Plane && derivative_count > 0)
        return {Vector(point(u, v)), m_y, m_x};

    std::array<xyz, 6> d;
    jet(
        u,
        v,
        derivative_count,
        d
    );
    int count = 1;

    if (derivative_count > 1)
        count = 6;
    else if (derivative_count > 0)
        count = 3;

    std::vector<Vector> result;
    result.reserve(count);

    for (int k = 0; k < count; ++k)
        result.emplace_back(d[k]);

    return result;
}

Vector Surface::normal_at(double u, double v) const {

    if (m_kind == Kind::Nurbs)
        return m_nurbs->normal_at(u, v);

    if (m_kind == Kind::Plane)
        return m_x.cross(m_y);

    if (m_kind == Kind::Sphere) {
        double side = -1.0;

        if (right_handed())
            side = 1.0;

        return unit(Vector(point(u, v) - xyz(m_origin))) * side;
    }

    std::array<xyz, 6> d;
    jet(
        u,
        v,
        1,
        d
    );

    return unit(Vector(d[2].cross(d[1])));
}

std::pair<double, double> Surface::closest_parameters(const xyz& point) const {

    if (m_kind == Kind::Nurbs)
        return m_nurbs->closest_parameters(Point(point));

    if (m_profile)
        return sweep_parameters(Point(point));

    const xyz d = point - xyz(m_origin);
    const double a = d.dot(m_x);
    const double b = d.dot(m_y);

    if (m_kind == Kind::Plane)
        return {a, b};

    const double h = d.dot(m_z);
    double u = Curve::wrapped(std::atan2(b, a), m_domain[0], Tolerance::TWO_PI);

    if (m_kind == Kind::Cylinder)
        return {u, h};

    double rho = std::hypot(a, b);

    if (m_kind == Kind::Sphere)
        return {u, std::atan2(h, rho)};

    const bool cone = m_kind == Kind::Cone;
    bool across;

    if (cone)
        across = beyond_apex(
            m_radius,
            m_minor,
            rho,
            h
        );
    else
        across = beyond_axis(
            m_radius,
            m_minor,
            rho,
            h
        );

    if (across) {
        u = Curve::wrapped(u + 0.5 * Tolerance::TWO_PI, m_domain[0], Tolerance::TWO_PI);
        rho = -rho;
    }

    if (cone)
        return {u, (rho - m_radius) * std::sin(m_minor) + h * std::cos(m_minor)};

    return {u, Curve::wrapped(std::atan2(h, rho - m_radius), m_domain[2], Tolerance::TWO_PI)};
}

Point Surface::closest_point(const xyz& point) const {

    const std::pair<double, double> uv = closest_parameters(point);

    return point_at(uv.first, uv.second);
}

double Surface::distance(const xyz& point) const {

    const std::pair<double, double> uv = closest_parameters(point);

    return this->point(uv.first, uv.second).distance(point);
}

AABB Surface::aabb() const {
    return AABB::from_nurbssurface(nurbs());
}

// ═══════════════════════════════════════════════════════════════════════════
// Mutators
// ═══════════════════════════════════════════════════════════════════════════

void Surface::transform(const Xform& xform) {

    if (m_profile && sweep_transform(xform))
        return;

    const Vector x = xform.transform_vector(m_x);
    const Vector y = xform.transform_vector(m_y);
    const Vector z = xform.transform_vector(m_z);
    const double s = Curve::similarity(xform);
    const bool square = std::abs(x.dot(y)) <= 1e-12 * x.magnitude() * y.magnitude();
    const bool flat = m_kind == Kind::Plane && square && x.magnitude() > 0.0 && y.magnitude() > 0.0;

    if (m_kind == Kind::Nurbs || (!(s > 0.0) && !flat)) {
        NurbsSurface moved = nurbs().bare();
        moved.transform(xform);
        *this = Surface(moved);

        return;
    }

    m_origin = xform.transform_point(m_origin);

    if (flat) {
        m_domain = {
            m_domain[0] * x.magnitude(),
            m_domain[1] * x.magnitude(),
            m_domain[2] * y.magnitude(),
            m_domain[3] * y.magnitude()
        };
        double side = 1.0;

        if (z.dot(x.cross(y)) < 0.0)
            side = -1.0;

        m_z = unit(x.cross(y)) * side;
    } else {
        m_z = unit(z);
        m_radius *= s;

        if (m_kind == Kind::Torus)
            m_minor *= s;

        if (m_kind == Kind::Cylinder || m_kind == Kind::Cone)
            m_domain = {m_domain[0], m_domain[1], m_domain[2] * s, m_domain[3] * s};
    }

    m_x = unit(x);
    m_y = unit(y);
    m_nurbs.reset();
}

Surface Surface::transformed(const Xform& xform) const {

    Surface s = *this;
    s.transform(xform);

    return s;
}

void Surface::reverse(int dir) {

    if (m_kind == Kind::Nurbs) {
        NurbsSurface reversed = m_nurbs->bare();
        reversed.reverse(dir);
        m_nurbs = std::make_shared<const NurbsSurface>(std::move(reversed));

        return;
    }

    if (m_profile) {
        sweep_reverse(dir);

        return;
    }

    if (m_kind == Kind::Plane && dir == 0)
        m_x *= -1.0;
    else if (m_kind == Kind::Plane || dir == 0)
        m_y *= -1.0;
    else {
        m_z *= -1.0;

        if (m_kind == Kind::Cone)
            m_minor = -m_minor;
    }

    const std::pair<double, double> range = domain(dir);
    m_domain[2 * dir] = -range.second;
    m_domain[2 * dir + 1] = -range.first;
    m_nurbs.reset();
}

// ═══════════════════════════════════════════════════════════════════════════
// NURBS
// ═══════════════════════════════════════════════════════════════════════════

const NurbsSurface& Surface::nurbs() const {

    static const NurbsSurface invalid;

    if (m_nurbs)
        return *m_nurbs;

    if (!is_valid() || !(m_domain[0] < m_domain[1]) || !(m_domain[2] < m_domain[3]))
        return invalid;

    if (m_profile)
        return sweep_nurbs();

    m_nurbs = std::make_shared<const NurbsSurface>(elementary_nurbs());

    return *m_nurbs;
}

NurbsSurface Surface::elementary_nurbs() const {

    if (m_kind == Kind::Plane)
        return flat_nurbs(*this, m_domain);

    Strip across;
    Curve::arc(
        m_domain[0],
        m_domain[1],
        across.controls,
        across.knots
    );

    if (m_kind == Kind::Sphere)
        return round_nurbs(
            *this,
            across,
            tube(
                0.0,
                m_radius,
                m_domain[2],
                m_domain[3]
            ),
            3
        );

    if (m_kind == Kind::Torus)
        return round_nurbs(
            *this,
            across,
            tube(
                m_radius,
                m_minor,
                m_domain[2],
                m_domain[3]
            ),
            3
        );

    Strip along;
    along.knots = {m_domain[2], m_domain[3]};

    for (double v : along.knots) {
        const std::array<double, 6> f = profile(v);
        along.controls.push_back({f[0], f[3], 1});
    }

    return round_nurbs(
        *this,
        across,
        along,
        2
    );
}

// ═══════════════════════════════════════════════════════════════════════════
// JSON
// ═══════════════════════════════════════════════════════════════════════════

nlohmann::ordered_json Surface::jsondump() const {

    nlohmann::ordered_json j;
    j["domain"] = m_domain;
    j["kind"] = NAMES[static_cast<int>(m_kind)];

    if (m_kind == Kind::Nurbs) {
        j["nurbs"] = nlohmann::ordered_json();

        if (m_nurbs)
            j["nurbs"] = m_nurbs->jsondump();

        j["type"] = "Surface";

        return j;
    }

    j["minor"] = m_minor;
    j["origin"] = triple(m_origin);

    if (m_profile)
        j["profile"] = m_profile->jsondump();

    j["radius"] = m_radius;
    j["type"] = "Surface";
    j["x"] = triple(m_x);
    j["y"] = triple(m_y);
    j["z"] = triple(m_z);

    return j;
}

Surface Surface::jsonload(const nlohmann::json& data) {

    const std::string kind = data.value("kind", "nurbs");

    if (kind == "nurbs") {
        if (data.contains("nurbs") && data["nurbs"].is_object())
            return Surface(NurbsSurface::jsonload(data["nurbs"]));

        return Surface();
    }

    const Vector o = vector_from_json(data, "origin");
    Surface s;
    s.m_kind = static_cast<Kind>(std::find(NAMES.begin(), NAMES.end(), kind) - NAMES.begin());
    s.m_origin = Point(o[0], o[1], o[2]);
    s.m_x = vector_from_json(data, "x");
    s.m_y = vector_from_json(data, "y");
    s.m_z = vector_from_json(data, "z");
    s.m_radius = data.at("radius");
    s.m_minor = data.at("minor");
    s.m_domain = data.at("domain").get<std::array<double, 4>>();

    if (data.contains("profile"))
        s.m_profile = std::make_shared<const Curve>(Curve::jsonload(data["profile"]));

    const bool swept = static_cast<bool>(s.m_profile);

    if (s.m_kind > Kind::Extrusion || (s.m_kind > Kind::Torus) != swept)
        return Surface();

    return s;
}

// ═══════════════════════════════════════════════════════════════════════════
// Protobuf
// ═══════════════════════════════════════════════════════════════════════════

laika_proto::BRepSurface Surface::to_proto() const {

    laika_proto::BRepSurface proto;
    proto.set_kind(static_cast<laika_proto::BRepSurfaceKind>(m_kind));

    if (m_kind == Kind::Nurbs) {
        if (m_nurbs)
            *proto.mutable_nurbs() = m_nurbs->to_proto();

        return proto;
    }

    proto.mutable_origin()->set_x(m_origin[0]);
    proto.mutable_origin()->set_y(m_origin[1]);
    proto.mutable_origin()->set_z(m_origin[2]);
    vector_to_proto(m_x, proto.mutable_x());
    vector_to_proto(m_y, proto.mutable_y());
    vector_to_proto(m_z, proto.mutable_z());
    proto.set_radius(m_radius);
    proto.set_minor(m_minor);
    proto.set_u0(m_domain[0]);
    proto.set_u1(m_domain[1]);
    proto.set_v0(m_domain[2]);
    proto.set_v1(m_domain[3]);

    if (m_profile)
        *proto.mutable_profile() = m_profile->to_proto();

    return proto;
}

Surface Surface::from_proto(const laika_proto::BRepSurface& proto) {

    if (proto.kind() == laika_proto::SURFACE_NURBS && proto.has_nurbs())
        return Surface(NurbsSurface::from_proto(proto.nurbs()));

    if (proto.kind() == laika_proto::SURFACE_NURBS)
        return Surface();

    if (proto.kind() > laika_proto::SURFACE_EXTRUSION ||
        (proto.kind() > laika_proto::SURFACE_TORUS) != proto.has_profile())
        return Surface();

    Surface s;
    s.m_kind = static_cast<Kind>(proto.kind());
    s.m_origin = Point(proto.origin().x(), proto.origin().y(), proto.origin().z());
    s.m_x = vector_from_proto(proto.x());
    s.m_y = vector_from_proto(proto.y());
    s.m_z = vector_from_proto(proto.z());
    s.m_radius = proto.radius();
    s.m_minor = proto.minor();
    s.m_domain = {proto.u0(), proto.u1(), proto.v0(), proto.v1()};

    if (proto.has_profile())
        s.m_profile = std::make_shared<const Curve>(Curve::from_proto(proto.profile()));

    return s;
}

}
