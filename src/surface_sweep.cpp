#include "surface.h"
#include <algorithm>
#include <cmath>
#include <limits>

namespace laika_cpp {

namespace {

/// The angle about the axis of a revolution that a profile is turned by.
struct Turn {
    const Surface& surface; // Revolution whose axis it is.
    double cosine; // Cosine of the angle.
    double sine; // Sine of the angle.

    /// A vector turned about the axis, or its first or second derivative by the angle.
    Vector of(const Vector& w, int order) const {

        const double a = w.dot(surface.x());
        const double b = w.dot(surface.y());
        double ca = cosine;
        double sa = sine;
        double along = 0.0;

        if (order == 0)
            along = w.dot(surface.z());
        else if (order == 1) {
            ca = -sine;
            sa = cosine;
        } else {
            ca = -cosine;
            sa = -sine;
        }

        return surface.x() * (a * ca - b * sa) + surface.y() * (a * sa + b * ca) +
            surface.z() * along;
    }
};

/// How far the sweep of a profile's point runs from a point.
struct Gap {
    double distance = 0.0; // Distance of the sweep from the point.
    double slope = 0.0; // Half the derivative of its square.
    double bend = 0.0; // Derivative of the slope.
};

/// The sweep of a profile looked at from one point.
struct SweepView {
    const Surface& surface; // Revolution or extrusion.
    const Curve& profile; // Its profile.
    Vector origin; // Origin of the axis as a vector.
    Vector point; // The point from the origin.
    double radius; // Distance of the point from the axis.
    double height; // Height of the point along the axis.

    /// The gap of an extruded point of the profile.
    Gap extruded(double t, int derivatives) const {

        const std::vector<Vector> c = profile.evaluate(t, derivatives);
        const Vector& z = surface.z();
        const Vector q = c[0] - origin;
        const Vector across = q - point - z * (q - point).dot(z);

        if (derivatives < 2)
            return {across.magnitude(), 0.0, 0.0};

        const double bend = c[1].dot(c[1]) - c[1].dot(z) * c[1].dot(z) + across.dot(c[2]);

        return {across.magnitude(), across.dot(c[1]), bend};
    }

    /// The gap of a turned point of the profile; one on the axis leaves it at its speed across.
    Gap turned(double t, int derivatives) const {

        const std::vector<Vector> c = profile.evaluate(t, derivatives);
        const Vector& x = surface.x();
        const Vector& y = surface.y();
        const Vector& z = surface.z();
        const Vector q = c[0] - origin;
        const double a = q.dot(x);
        const double b = q.dot(y);
        const double r = std::hypot(a, b);
        const double k = q.dot(z) - height;

        if (derivatives < 2)
            return {std::hypot(r - radius, k), 0.0, 0.0};

        const double a1 = c[1].dot(x);
        const double b1 = c[1].dot(y);
        const double a2 = c[2].dot(x);
        const double b2 = c[2].dot(y);
        const double k1 = c[1].dot(z);
        const double k2 = c[2].dot(z);
        double r1 = std::hypot(a1, b1);
        double r2 = 0.0;

        if (r > 0.0) {
            r1 = (a * a1 + b * b1) / r;
            r2 = (a1 * a1 + b1 * b1 + a * a2 + b * b2 - r1 * r1) / r;
        }

        const double slope = (r - radius) * r1 + k * k1;
        const double bend = r1 * r1 + (r - radius) * r2 + k1 * k1 + k * k2;

        return {std::hypot(r - radius, k), slope, bend};
    }

    /// The gap at a parameter of the profile, with its derivatives where two are asked for.
    Gap at(double t, int derivatives) const {

        if (surface.kind() == Surface::Kind::Revolution)
            return turned(t, derivatives);

        return extruded(t, derivatives);
    }

    /// The parameter of the closest of the evenly spaced samples of the profile.
    double closest_sample(double t0, double t1, int count) const {

        double t = t0;
        double least = std::numeric_limits<double>::infinity();

        for (int i = 0; i <= count; ++i) {
            const double at_t = t0 + (t1 - t0) * i / count;
            const double distance = at(at_t, 0).distance;

            if (distance < least) {
                least = distance;
                t = at_t;
            }
        }

        return t;
    }

    /// The closest parameter by Newton steps no longer than the reach, on the domain where bounded.
    double refined(
        double t,
        double t0,
        double t1,
        double reach,
        bool bounded
    ) const {

        constexpr int max_steps = 60;

        for (int i = 0; i < max_steps; ++i) {
            const Gap g = at(t, 2);
            const double step = std::clamp(newton_step(g, reach), -reach, reach);
            double next = t + step;

            if (bounded)
                next = std::clamp(t + step, t0, t1);

            const bool still = std::abs(next - t) <= 4e-16 * (1.0 + std::abs(t));
            t = next;

            if (still)
                break;
        }

        return t;
    }

    /// The step to where the slope vanishes, or the reach downhill where it bends the other way.
    static double newton_step(const Gap& g, double reach) {

        if (g.bend > 0.0)
            return -g.slope / g.bend;

        if (g.slope > 0.0)
            return -reach;

        return reach;
    }
};

/// The axis least along a direction, to square another axis to it.
Vector side_axis(const Vector& z, double length) {

    if (std::abs(z[0]) < 0.9 * length)
        return Vector(1, 0, 0);

    return Vector(0, 1, 0);
}

/// The control points of a sweep across its profile and their knots.
struct Across {
    std::vector<std::array<double, 3>> points; // Cosine, sine and weight, or the length first.
    std::vector<double> knots; // Knots across the profile.
};

/// The point a control point of the profile is swept to.
Point swept_point(const Surface& surface, const Point& c, const std::array<double, 3>& across) {

    if (surface.kind() != Surface::Kind::Revolution)
        return c + surface.z() * across[0];

    const Vector q = c - surface.origin();
    const double a = q.dot(surface.x());
    const double b = q.dot(surface.y());

    return surface.origin() + surface.x() * (a * across[0] - b * across[1]) +
        surface.y() * (a * across[1] + b * across[0]) + surface.z() * q.dot(surface.z());
}

/// The NURBS surface of a sweep of a profile, its control points and knots not set.
NurbsSurface empty_sweep(bool turned, const NurbsCurve& c, int count) {

    if (turned)
        return NurbsSurface(
            3,
            true,
            3,
            c.order(),
            count,
            c.cv_count()
        );

    return NurbsSurface(
        3,
        c.is_rational(),
        c.order(),
        2,
        c.cv_count(),
        count
    );
}

/// The NURBS surface of a revolution, or of an extrusion, over the points across its profile.
NurbsSurface swept_surface(const Surface& surface, const NurbsCurve& c, const Across& across) {

    const bool turned = surface.kind() == Surface::Kind::Revolution;
    const int count = static_cast<int>(across.points.size());
    NurbsSurface s = empty_sweep(turned, c, count);
    int dir = 0;

    if (turned)
        dir = 1;

    for (size_t i = 0; i < across.knots.size(); ++i)
        s.set_nurbsknot(1 - dir, static_cast<int>(i), across.knots[i]);

    for (int j = 0; j < c.nurbsknot_count(); ++j)
        s.set_nurbsknot(dir, j, c.nurbsknot(j));

    for (int i = 0; i < count; ++i)
        for (int j = 0; j < c.cv_count(); ++j) {
            const Point p = swept_point(surface, c.get_cv(j), across.points[i]);
            double weight = 1.0;

            if (c.is_rational())
                weight = c.weight(j);

            const double w = across.points[i][2] * weight;
            int row = j;
            int column = i;

            if (turned) {
                row = i;
                column = j;
            }

            s.set_cv_4d(
                row,
                column,
                p[0] * w,
                p[1] * w,
                p[2] * w,
                w
            );
        }

    return s;
}

}

Surface Surface::revolution(
    const Point& origin,
    const Vector& z,
    const Curve& profile,
    double u0,
    double u1
) {

    const std::pair<double, double> range = profile.domain();
    Surface s = analytic(
        Kind::Revolution,
        origin,
        z,
        side_axis(z, z.magnitude()),
        0.0,
        0.0,
        {u0, u1, range.first, range.second}
    );
    s.m_profile = std::make_shared<const Curve>(profile);

    return s;
}

Surface Surface::extrusion(
    const Curve& profile,
    const Vector& direction,
    double v0,
    double v1
) {

    const std::pair<double, double> range = profile.domain();
    Surface s = revolution(
        Point(0, 0, 0),
        direction,
        profile,
        range.first,
        range.second
    );
    s.m_kind = Kind::Extrusion;
    s.m_domain[2] = v0;
    s.m_domain[3] = v1;

    return s;
}

Curve Surface::swept() const {

    Curve c = *m_profile;
    int dir = 1;

    if (m_kind == Kind::Extrusion)
        dir = 0;

    if (c.domain() != domain(dir))
        c.set_domain(m_domain[2 * dir], m_domain[2 * dir + 1]);

    return c;
}

std::vector<Vector> Surface::sweep_evaluate(double u, double v, int derivative_count) const {

    const int count = std::clamp(derivative_count, 0, 2);

    if (m_kind != Kind::Revolution) {
        const std::vector<Vector> c = m_profile->evaluate(u, count);
        std::vector<Vector> result = {c[0] + m_z * v};

        if (derivative_count > 0)
            result.push_back(m_z);

        if (derivative_count > 1)
            result.push_back(Vector(0, 0, 0));

        if (derivative_count > 0)
            result.push_back(c[1]);

        if (derivative_count > 1) {
            result.push_back(Vector(0, 0, 0));
            result.push_back(c[2]);
        }

        return result;
    }

    const std::vector<Vector> c = m_profile->evaluate(v, count);
    const Vector origin(m_origin[0], m_origin[1], m_origin[2]);
    const Turn turn{*this, std::cos(u), std::sin(u)};
    const Vector q = c[0] - origin;
    std::vector<Vector> result = {origin + turn.of(q, 0)};

    if (derivative_count > 0)
        result.push_back(turn.of(c[1], 0));

    if (derivative_count > 1)
        result.push_back(turn.of(c[2], 0));

    if (derivative_count > 0)
        result.push_back(turn.of(q, 1));

    if (derivative_count > 1) {
        result.push_back(turn.of(c[1], 1));
        result.push_back(turn.of(q, 2));
    }

    return result;
}

std::pair<double, double> Surface::sweep_parameters(const Point& point) const {

    const bool turned = m_kind == Kind::Revolution;
    const bool bounded = m_profile->kind() == Curve::Kind::Nurbs;
    int dir = 0;
    int count = 32;

    if (turned)
        dir = 1;

    if (bounded)
        count = std::max(32, 4 * m_profile->nurbs().cv_count());

    const double t0 = m_domain[2 * dir];
    const double t1 = m_domain[2 * dir + 1];
    const Vector d = point - m_origin;
    const Vector origin(m_origin[0], m_origin[1], m_origin[2]);
    const double radius = std::hypot(d.dot(m_x), d.dot(m_y));
    const SweepView view{*this, *m_profile, origin, d, radius, d.dot(m_z)};
    const double sample = view.closest_sample(t0, t1, count);
    const double reach = 2.0 * (t1 - t0) / count;
    const double t = Curve::wrapped(
        view.refined(
            sample,
            t0,
            t1,
            reach,
            bounded
        ),
        t0,
        m_profile->period()
    );
    const Vector q = m_profile->evaluate(t, 0)[0] - origin;

    if (!turned)
        return {t, (d - q).dot(m_z)};

    const bool axial = !(radius > 0.0) || !(std::hypot(q.dot(m_x), q.dot(m_y)) > 0.0);

    if (axial)
        return {m_domain[0], t};

    const double angle = std::atan2(d.dot(m_y), d.dot(m_x)) - std::atan2(q.dot(m_y), q.dot(m_x));

    return {Curve::wrapped(angle, m_domain[0], Tolerance::TWO_PI), t};
}

int Surface::sweep_coincident(const Surface& other, double tolerance) const {

    double alike = 0.0;

    for (const Surface* s : {this, &other}) {
        const Surface* on = this;

        if (s == this)
            on = &other;

        const std::array<double, 4>& domain = s->m_domain;

        for (double fu : {0.13, 0.37, 0.61, 0.89})
            for (double fv : {0.11, 0.43, 0.67, 0.93}) {
                const double u = domain[0] + fu * (domain[1] - domain[0]);
                const double v = domain[2] + fv * (domain[3] - domain[2]);
                const Point p = s->point_at(u, v);
                const std::pair<double, double> uv = on->closest_parameters(p);

                if (on->point_at(uv.first, uv.second).distance(p) > tolerance)
                    return 0;

                alike += s->normal_at(u, v).dot(on->normal_at(uv.first, uv.second));
            }
    }

    if (alike > 0.0)
        return 1;

    return -1;
}

bool Surface::sweep_transform(const Xform& xform) {

    const bool turned = m_kind == Kind::Revolution;
    const Vector z = xform.transform_vector(m_z);
    int dir = 0;
    double scale = z.magnitude();

    if (turned) {
        dir = 1;
        scale = Curve::similarity(xform);
    }

    if (!(scale > 0.0))
        return false;

    Curve moved = swept();
    moved.transform(xform);
    const std::pair<double, double> range = moved.domain();
    m_domain[2 * dir] = range.first;
    m_domain[2 * dir + 1] = range.second;
    m_profile = std::make_shared<const Curve>(std::move(moved));

    if (turned) {
        m_origin = xform.transform_point(m_origin);
        m_x = xform.transform_vector(m_x) * (1.0 / scale);
        m_y = xform.transform_vector(m_y) * (1.0 / scale);
    } else {
        m_x = side_axis(z, scale).cross(z).normalized();
        m_y = z.cross(m_x) * (1.0 / scale);
        m_domain[2] *= scale;
        m_domain[3] *= scale;
    }

    m_z = z * (1.0 / scale);
    m_nurbs.reset();

    return true;
}

void Surface::sweep_reverse(int dir) {

    const bool along = (m_kind == Kind::Extrusion) == (dir == 0);

    if (along) {
        Curve reversed = swept();
        reversed.reverse();
        const std::pair<double, double> range = reversed.domain();
        m_domain[2 * dir] = range.first;
        m_domain[2 * dir + 1] = range.second;
        m_profile = std::make_shared<const Curve>(std::move(reversed));
    } else {
        if (dir == 0)
            m_y *= -1.0;
        else
            m_z *= -1.0;

        const double start = m_domain[2 * dir];
        const double end = m_domain[2 * dir + 1];
        m_domain[2 * dir] = -end;
        m_domain[2 * dir + 1] = -start;
    }

    m_nurbs.reset();
}

const NurbsSurface& Surface::sweep_nurbs() const {

    static const NurbsSurface invalid;
    const Curve profile = swept();
    const NurbsCurve& c = profile.nurbs();

    if (!c.is_valid())
        return invalid;

    Across across{{{m_domain[2], 0, 1}, {m_domain[3], 0, 1}}, {m_domain[2], m_domain[3]}};

    if (m_kind == Kind::Revolution)
        Curve::arc(
            m_domain[0],
            m_domain[1],
            across.points,
            across.knots
        );

    m_nurbs = std::make_shared<const NurbsSurface>(swept_surface(*this, c, across));

    return *m_nurbs;
}

}
