#pragma once

#include "aabb.h"
#include "json.h"
#include "nurbscurve.h"
#include "point.h"
#include "vector.h"
#include "xform.h"
#include <array>
#include <cmath>
#include <memory>
#include <utility>
#include <vector>

namespace laika_proto {
class BRepCurve;
}

namespace laika_cpp {

/// Geom_Curve: a line or conic kept as such in its true parameter, or a NURBS curve for freeform.
class Curve {
public:

    /// What a curve is.
    enum class Kind {
        Nurbs, // Freeform.
        Line, // Parameter is length.
        Circle, // Parameter is the angle from x toward y.
        Ellipse, // Parameter is the angle from x toward y.
        Parabola, // Parameter is the length along y, as in ElCLib.
        Hyperbola, // Parameter is that of cosh and sinh, as in ElCLib.
    };

private:
    Kind m_kind = Kind::Nurbs; // What the curve is.
    Point m_origin = Point(0, 0, 0); // A point of the line, the centre of a conic.
    Vector m_x = Vector(1, 0, 0); // Unit direction of the line; direction of angle 0 of a conic.
    Vector m_y = Vector(0, 1, 0); // Direction of angle pi / 2 of a conic, unit and normal to x.
    double m_radius = 0.0; // Radius of a circle, semi-axis of an ellipse along x.
    double m_minor = 0.0; // Semi-axis of an ellipse along y.
    std::array<double, 2> m_domain = {0.0, 0.0}; // Parameter range in use.
    mutable std::shared_ptr<const NurbsCurve> m_nurbs; // Freeform curve, or cached NURBS.

public:
    // ═══════════════════════════════════════════════════════════════════════════
    // Constructors
    // ═══════════════════════════════════════════════════════════════════════════

    /// Construct an invalid curve.
    Curve() = default;

    /// Construct a freeform curve.
    Curve(const NurbsCurve& nurbs);

    /// Line origin + t direction over [t0, t1]; the direction is made unit, t is length.
    static Curve line(
        const Point& origin,
        const Vector& direction,
        double t0,
        double t1
    );

    /// Segment from a to b, t from 0 to its length.
    static Curve line(const Point& a, const Point& b);

    /// Circle over [t0, t1]; y is made unit and normal to x.
    static Curve circle(
        const Point& center,
        const Vector& x,
        const Vector& y,
        double radius,
        double t0 = 0.0,
        double t1 = Tolerance::TWO_PI
    );

    /// Ellipse center + radius cos t x + minor sin t y over [t0, t1].
    static Curve ellipse(
        const Point& center,
        const Vector& x,
        const Vector& y,
        double radius,
        double minor,
        double t0 = 0.0,
        double t1 = Tolerance::TWO_PI
    );

    /// Parabola vertex + t t / (4 focal) x + t y over [t0, t1], x the axis toward the focus.
    static Curve parabola(
        const Point& vertex,
        const Vector& x,
        const Vector& y,
        double focal,
        double t0,
        double t1
    );

    /// Hyperbola branch center + radius cosh t x + minor sinh t y over [t0, t1].
    static Curve hyperbola(
        const Point& center,
        const Vector& x,
        const Vector& y,
        double radius,
        double minor,
        double t0,
        double t1
    );

    /// The line, circle or ellipse a NURBS curve lies on within tolerance times its size.
    static Curve recognized(const NurbsCurve& nurbs, double tolerance = 1e-10);

    // ═══════════════════════════════════════════════════════════════════════════
    // Accessors
    // ═══════════════════════════════════════════════════════════════════════════

    /// What the curve is.
    Kind kind() const {
        return m_kind;
    }

    /// A point of the line, the centre of a conic.
    const Point& origin() const {
        return m_origin;
    }

    /// Unit direction of the line, direction of angle 0 of a conic.
    const Vector& x() const {
        return m_x;
    }

    /// Direction of angle pi / 2 of a conic.
    const Vector& y() const {
        return m_y;
    }

    /// Radius of a circle, semi-axis of an ellipse along x.
    double radius() const {
        return m_radius;
    }

    /// Semi-axis of an ellipse along y.
    double minor() const {
        return m_minor;
    }

    /// Normal x cross y of a conic's plane.
    Vector z() const {
        return m_x.cross(m_y);
    }

    /// Whether the curve is analytic or holds a valid NURBS curve.
    bool is_valid() const;

    /// Parameter range in use.
    std::pair<double, double> domain() const;

    /// Set the parameter range in use; a freeform curve is trimmed to it.
    bool set_domain(double t0, double t1);

    /// 2 pi for a circle or ellipse, 0 otherwise.
    double period() const;

    /// Whether the ends of the domain meet.
    bool is_closed() const;

    /// t moved by whole periods into [start, start + period); t itself without a period.
    static double wrapped(double t, double start, double period) {

        if (!(period > 0.0))
            return t;

        const double turns = (t - start) / period;

        if (!(turns >= 0.0 && turns < 1.0))
            t -= period * std::floor(turns);

        if (t < start)
            return start;

        if (t >= start + period)
            return t - period;

        return t;
    }

    // ═══════════════════════════════════════════════════════════════════════════
    // Evaluation
    // ═══════════════════════════════════════════════════════════════════════════

    /// Point at t, inside the domain or not.
    Point point_at(double t) const {
        return Point(point(t));
    }

    /// point_at as bare coordinates, for the loops of the kernel.
    xyz point(double t) const;

    /// Point and derivatives up to derivative_count (at most 2) as bare coordinates: C, C', C''.
    void jet(double t, int derivative_count, std::array<xyz, 3>& out) const;

    /// Point and derivatives up to derivative_count (at most 2): [C, C', C''].
    std::vector<Vector> evaluate(double t, int derivative_count = 0) const;

    /// Unit tangent at t.
    Vector tangent_at(double t) const;

    /// Parameter of the closest point of the whole analytic curve, or of a freeform one's domain.
    double closest_parameter(const xyz& point) const;

    /// Closest point, as closest_parameter.
    Point closest_point(const xyz& point) const;

    /// Box of the curve over its domain.
    AABB aabb() const;

    // ═══════════════════════════════════════════════════════════════════════════
    // Mutators
    // ═══════════════════════════════════════════════════════════════════════════

    /// Transform in place: a conic stays one under a similarity and becomes freeform otherwise.
    void transform(const Xform& xform);

    /// Return a transformed copy.
    Curve transformed(const Xform& xform) const;

    /// Reverse the direction: C(t) becomes C(-t); a freeform curve keeps its domain.
    void reverse();

    /// The uniform scale of a similarity, 0 for any other map.
    static double similarity(const Xform& xform);

    // ═══════════════════════════════════════════════════════════════════════════
    // NURBS
    // ═══════════════════════════════════════════════════════════════════════════

    /// The curve over its domain as a NURBS curve, made once.
    const NurbsCurve& nurbs() const;

    /// Controls (cos, sin, weight) and knots of the unit arc from a0 to a1 in quarter turns.
    static void arc(
        double a0,
        double a1,
        std::vector<std::array<double, 3>>& controls,
        std::vector<double>& knots
    );

    /// The parameter of that arc's NURBS at an angle.
    static double rational(double angle, double a0, double a1);

    /// The angle at a parameter of that arc's NURBS: the inverse of rational.
    static double angle(double parameter, double a0, double a1);

    // ═══════════════════════════════════════════════════════════════════════════
    // JSON
    // ═══════════════════════════════════════════════════════════════════════════

    /// Serialize to a JSON object.
    nlohmann::ordered_json jsondump() const;

    /// Deserialize from a JSON object.
    static Curve jsonload(const nlohmann::json& data);

    // ═══════════════════════════════════════════════════════════════════════════
    // Protobuf
    // ═══════════════════════════════════════════════════════════════════════════

    /// Convert to the protobuf message, kept as its kind.
    laika_proto::BRepCurve to_proto() const;

    /// Construct from the protobuf message; invalid for an unknown kind.
    static Curve from_proto(const laika_proto::BRepCurve& proto);
};

/// Geom2d_Curve, a pcurve: a Curve in the plane (u, v, 0) of a surface's true parameters.
class Curve2d : public Curve {
public:

    /// Construct an invalid pcurve.
    Curve2d() = default;

    /// Construct from a curve in the plane (u, v, 0).
    Curve2d(const Curve& curve) : Curve(curve) {}

    /// Construct a freeform pcurve.
    Curve2d(const NurbsCurve& nurbs) : Curve(nurbs) {}

    /// Straight pcurve from (u0, v0) to (u1, v1), t from 0 to its length.
    static Curve2d line(
        double u0,
        double v0,
        double u1,
        double v1
    );

    /// Moved by (du, dv), as by whole periods of its surface.
    Curve2d shifted(double du, double dv) const;
};

}
