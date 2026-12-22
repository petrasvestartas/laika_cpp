#pragma once

#include "aabb.h"
#include "curve.h"
#include "json.h"
#include "nurbssurface.h"
#include "point.h"
#include "vector.h"
#include "xform.h"
#include <array>
#include <memory>
#include <utility>
#include <vector>

namespace laika_proto {
class BRepSurface;
}

namespace laika_cpp {

/// Geom_Surface: an elementary or swept surface in its true parameters, or a NURBS for freeform.
class Surface {
public:

    /// What a surface is, with e(u) = cos u x + sin u y.
    enum class Kind {
        Nurbs, // Freeform.
        Plane, // O + u x + v y.
        Cylinder, // O + R e(u) + v z.
        Cone, // O + (R + v sin a) e(u) + v cos a z.
        Sphere, // O + R cos v e(u) + R sin v z.
        Torus, // O + (R + r cos v) e(u) + r sin v z.
        Revolution, // O + rot(u) (C(v) - O), as Geom_SurfaceOfRevolution.
        Extrusion, // C(u) + v z, as Geom_SurfaceOfLinearExtrusion.
    };

private:
    Kind m_kind = Kind::Nurbs; // What the surface is.
    Point m_origin = Point(0, 0, 0); // Point of the plane or axis, centre of a sphere or torus.
    Vector m_x = Vector(1, 0, 0); // Direction of u on a plane, of angle 0 about the axis.
    Vector m_y = Vector(0, 1, 0); // Direction of v on a plane, of angle pi / 2 about the axis.
    Vector m_z = Vector(0, 0, 1); // Normal of the plane, the axis; x, y, z are of either hand.
    double m_radius = 0.0; // Radius; of a cone at the origin; major radius of a torus.
    double m_minor = 0.0; // Semi-angle of a cone, minor radius of a torus.
    std::array<double, 4> m_domain = {0.0, 0.0, 0.0, 0.0}; // u0, u1, v0, v1.
    mutable std::shared_ptr<const NurbsSurface> m_nurbs; // Freeform surface, or cached NURBS.
    std::shared_ptr<const Curve> m_profile; // Curve swept, in space.

    /// Surface of a kind with its frame made unit and right-handed.
    static Surface analytic(
        Kind kind,
        const Point& origin,
        const Vector& z,
        const Vector& x,
        double radius,
        double minor,
        const std::array<double, 4>& domain
    );

    /// Distance from the axis and height at v with derivatives: rho, rho', rho'', h, h', h''.
    std::array<double, 6> profile(double v) const;

    /// The profile over the surface's domain along it.
    Curve swept() const;

    /// evaluate of a revolution or extrusion.
    std::vector<Vector> sweep_evaluate(double u, double v, int derivative_count) const;

    /// closest_parameters of a revolution or extrusion.
    std::pair<double, double> sweep_parameters(const Point& point) const;

    /// coincident where one of the two is a revolution or extrusion.
    int sweep_coincident(const Surface& other, double tolerance) const;

    /// transform of a revolution or extrusion, false where it does not stay one.
    bool sweep_transform(const Xform& xform);

    /// reverse of a revolution or extrusion.
    void sweep_reverse(int dir);

    /// nurbs of a revolution or extrusion.
    const NurbsSurface& sweep_nurbs() const;

    /// NURBS of a plane, cylinder, cone, sphere or torus over its domain.
    NurbsSurface elementary_nurbs() const;

public:
    // ═══════════════════════════════════════════════════════════════════════════
    // Constructors
    // ═══════════════════════════════════════════════════════════════════════════

    /// Construct an invalid surface.
    Surface() = default;

    /// Construct a freeform surface.
    Surface(const NurbsSurface& nurbs);

    /// Plane through origin with normal z and u along x (gp_Ax3) over {u0, u1, v0, v1}.
    static Surface plane(
        const Point& origin,
        const Vector& z,
        const Vector& x,
        const std::array<double, 4>& domain = {-1.0, 1.0, -1.0, 1.0}
    );

    /// Cylinder about the axis z through origin, angle 0 at x.
    static Surface cylinder(
        const Point& origin,
        const Vector& z,
        const Vector& x,
        double radius,
        const std::array<double, 4>& domain = {0.0, Tolerance::TWO_PI, 0.0, 1.0}
    );

    /// Cone of a radius at the origin widening along z by the semi-angle; v is along a generator.
    static Surface cone(
        const Point& origin,
        const Vector& z,
        const Vector& x,
        double radius,
        double semi_angle,
        const std::array<double, 4>& domain = {0.0, Tolerance::TWO_PI, 0.0, 1.0}
    );

    /// Sphere about origin, v the latitude from -pi / 2 to pi / 2.
    static Surface sphere(
        const Point& origin,
        const Vector& z,
        const Vector& x,
        double radius,
        const std::array<double, 4>& domain =
            {0.0, Tolerance::TWO_PI, -Tolerance::HALF_PI, Tolerance::HALF_PI}
    );

    /// Torus about the axis z through origin, v the angle about the tube from its outer equator.
    static Surface torus(
        const Point& origin,
        const Vector& z,
        const Vector& x,
        double radius,
        double minor,
        const std::array<double, 4>& domain = {0.0, Tolerance::TWO_PI, 0.0, Tolerance::TWO_PI}
    );

    /// Profile turned about the axis z through origin over [u0, u1], v the profile's parameter.
    static Surface revolution(
        const Point& origin,
        const Vector& z,
        const Curve& profile,
        double u0 = 0.0,
        double u1 = Tolerance::TWO_PI
    );

    /// Profile moved along the unit direction over [v0, v1], u the profile's parameter.
    static Surface extrusion(
        const Curve& profile,
        const Vector& direction,
        double v0 = 0.0,
        double v1 = 1.0
    );

    /// The elementary surface a NURBS surface lies on within tolerance, else the freeform surface.
    static Surface recognized(const NurbsSurface& nurbs, double tolerance = 1e-7);

    // ═══════════════════════════════════════════════════════════════════════════
    // Accessors
    // ═══════════════════════════════════════════════════════════════════════════

    /// What the surface is.
    Kind kind() const {
        return m_kind;
    }

    /// A point of the plane or of the axis, the centre of a sphere or torus.
    const Point& origin() const {
        return m_origin;
    }

    /// Direction of u on a plane, of angle 0 about the axis.
    const Vector& x() const {
        return m_x;
    }

    /// Direction of v on a plane, of angle pi / 2 about the axis.
    const Vector& y() const {
        return m_y;
    }

    /// Normal of the plane, the axis.
    const Vector& z() const {
        return m_z;
    }

    /// Radius; of a cone at the origin; major radius of a torus.
    double radius() const {
        return m_radius;
    }

    /// Semi-angle of a cone, minor radius of a torus.
    double minor() const {
        return m_minor;
    }

    /// The profile of a revolution or extrusion over the surface's domain, invalid for other kinds.
    Curve profile() const {

        if (m_profile)
            return swept();

        return Curve();
    }

    /// Whether x, y, z are right-handed: then Su cross Sv is z of a plane, else points outward.
    bool right_handed() const;

    /// Whether the surface is analytic or holds a valid NURBS surface.
    bool is_valid() const;

    /// Parameter range in use along u (dir 0) or v (dir 1).
    std::pair<double, double> domain(int dir) const;

    /// Set the parameter range in use along a direction; a freeform surface is trimmed to it.
    bool set_domain(int dir, double t0, double t1);

    /// 2 pi along an angle, the period of the profile along it, 0 otherwise.
    double period(int dir) const;

    /// (u, v) moved by whole periods into, or else nearest to, the rectangle {u0, u1, v0, v1}.
    std::pair<double, double> adjusted(double u, double v, const std::array<double, 4>& box) const;

    /// 1 where two surfaces are one with normals alike, -1 opposed, 0 where they differ.
    int coincident(const Surface& other, double tolerance) const;

    // ═══════════════════════════════════════════════════════════════════════════
    // Evaluation
    // ═══════════════════════════════════════════════════════════════════════════

    /// Point at (u, v), inside the domain or not.
    Point point_at(double u, double v) const {
        return Point(point(u, v));
    }

    /// point_at as bare coordinates, for the loops of the kernel.
    xyz point(double u, double v) const;

    /// evaluate as bare coordinates.
    void jet(
        double u,
        double v,
        int derivative_count,
        std::array<xyz, 6>& out
    ) const;

    /// Point and partials up to derivative_count (at most 2): [S, Sv, Svv, Su, Suv, Suu].
    std::vector<Vector> evaluate(double u, double v, int derivative_count = 0) const;

    /// Unit normal Su cross Sv, defined at the poles of a sphere, zero at the apex of a cone.
    Vector normal_at(double u, double v) const;

    /// Parameters of the closest point of the whole surface (ElSLib), or of a freeform domain.
    std::pair<double, double> closest_parameters(const xyz& point) const;

    /// Closest point, as closest_parameters.
    Point closest_point(const xyz& point) const;

    /// Distance of a point from the whole surface, closed form for an analytic one.
    double distance(const xyz& point) const;

    /// Box of the surface over its domain.
    AABB aabb() const;

    // ═══════════════════════════════════════════════════════════════════════════
    // Mutators
    // ═══════════════════════════════════════════════════════════════════════════

    /// Transform in place: analytic under a similarity, freeform under any other map.
    void transform(const Xform& xform);

    /// Return a transformed copy.
    Surface transformed(const Xform& xform) const;

    /// Reverse u (dir 0) or v (dir 1), which turns the normal over; a freeform domain stays.
    void reverse(int dir);

    // ═══════════════════════════════════════════════════════════════════════════
    // NURBS
    // ═══════════════════════════════════════════════════════════════════════════

    /// The surface over its domain as a NURBS surface, made once.
    const NurbsSurface& nurbs() const;

    // ═══════════════════════════════════════════════════════════════════════════
    // JSON
    // ═══════════════════════════════════════════════════════════════════════════

    /// Serialize to a JSON object.
    nlohmann::ordered_json jsondump() const;

    /// Deserialize from a JSON object.
    static Surface jsonload(const nlohmann::json& data);

    // ═══════════════════════════════════════════════════════════════════════════
    // Protobuf
    // ═══════════════════════════════════════════════════════════════════════════

    /// Convert to the protobuf message, kept as its kind.
    laika_proto::BRepSurface to_proto() const;

    /// Construct from the protobuf message; invalid for an unknown kind.
    static Surface from_proto(const laika_proto::BRepSurface& proto);
};

}
