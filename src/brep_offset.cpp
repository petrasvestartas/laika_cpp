#include "brep_offset.h"
#include "brep_offset_join.h"
#include "nurbs_implicit.h"
#include "nurbs_offset.h"
#include "nurbs_normal_sweep_brep.h"
#include "primitives.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>

namespace laika_cpp::brep_offset {

namespace {

constexpr BRepOrientation Forward = BRepOrientation::Forward;
constexpr BRepOrientation Reversed = BRepOrientation::Reversed;
constexpr double Epsilon = std::numeric_limits<double>::epsilon();

// ═══════════════════════════════════════════════════════════════════════════
// Source faces
// ═══════════════════════════════════════════════════════════════════════════

/// Faces of the one shell of a solid, of all shells without a solid, or all faces without a shell.
std::vector<int> listed_faces(const BRep& source) {

    std::vector<int> faces;

    if (!source.m_solids.empty()) {
        if (source.solid_count() != 1 || source.m_solids[0].shells.size() != 1)
            throw std::runtime_error(
                "Native BRep offset requires shell selection for multiple solids or cavities"
            );

        const BRepRef& shell = source.m_solids[0].shells[0];

        for (const BRepRef& face : source.m_shells[shell.index].faces)
            faces.push_back(face.index);
    } else if (!source.m_shells.empty()) {
        for (const BRepShell& shell : source.m_shells)
            for (const BRepRef& face : shell.faces)
                faces.push_back(face.index);
    } else {
        for (int i = 0; i < source.face_count(); ++i)
            faces.push_back(i);
    }

    return faces;
}

/// The listed faces, required distinct and oriented.
std::vector<int> active_faces(const BRep& source) {

    const std::vector<int> faces = listed_faces(source);
    std::vector<int> sorted = faces;
    std::sort(sorted.begin(), sorted.end());

    if (faces.empty() || std::adjacent_find(sorted.begin(), sorted.end()) != sorted.end())
        throw std::runtime_error("Native BRep offset requires distinct active boundary faces");

    for (int face : faces) {
        const BRepOrientation orientation = source.face_orientation(face);

        if (orientation != Forward && orientation != Reversed)
            throw std::runtime_error("Native BRep offset requires an oriented boundary face");
    }

    return faces;
}

/// The surface of a face.
const NurbsSurface& support(const BRep& source, int face) {
    return source.m_surfaces[source.m_faces[face].surface_index].nurbs();
}

/// The distance along the surface normal that moves an oriented face outward by a distance.
double oriented_distance(const BRep& source, int face, double distance) {

    if (source.face_orientation(face) == Reversed)
        return -distance;

    return distance;
}

// ═══════════════════════════════════════════════════════════════════════════
// Focal checks
// ═══════════════════════════════════════════════════════════════════════════

/// Refuse a point where the offset surface folds or loses its normal.
void check_focal_point(
    const NurbsSurface& source,
    double u,
    double v,
    double distance
) {

    const std::vector<Vector> d = source.evaluate(u, v, 2);
    const Vector& su = d[3];
    const Vector& sv = d[1];
    const Vector area = su.cross(sv);
    const double length = area.magnitude();

    if (!(length > 0.0) || !std::isfinite(length))
        throw std::runtime_error("BRep offset has a singular interior surface point");

    const Vector n = area / length;
    const Vector au = d[5].cross(sv) + su.cross(d[4]);
    const Vector av = d[4].cross(sv) + su.cross(d[2]);
    const Vector nu = (au - n * n.dot(au)) / length;
    const Vector nv = (av - n * n.dot(av)) / length;
    const double e = su.dot(su);
    const double f = su.dot(sv);
    const double g = sv.dot(sv);
    const double a = su.dot(nu);
    const double b = (su.dot(nv) + sv.dot(nu)) * 0.5;
    const double c = sv.dot(nv);
    const double determinant = e * g - f * f;

    if (!(determinant > 0.0) || !std::isfinite(determinant))
        throw std::runtime_error("BRep offset has a singular or unresolved surface metric");

    const double trace = (g * a - 2.0 * f * b + e * c) / determinant;
    const double product = (a * c - b * b) / determinant;
    const double root = std::sqrt(std::max(0.0, trace * trace - 4.0 * product));
    const double first = 1.0 + distance * (trace - root) * 0.5;
    const double second = 1.0 + distance * (trace + root) * 0.5;

    if (!std::isfinite(first) || !std::isfinite(second) || first <= 1e-10 || second <= 1e-10)
        throw std::runtime_error(
            "BRep offset reaches or crosses a focal collapse; topology reconstruction is required"
        );
}

/// A face whose interior points are checked for folds.
struct FocalFace {
    const NurbsSurface& surface; // Its surface.
    const brep_face_boundary::Result& boundary; // Its trims.
    double trim_tolerance; // Trim tolerance in parameters.
    double distance; // Offset distance along the normal.

    /// Check nine points inside one knot span, those outside the trims excepted.
    void check_span(const std::array<double, 2>& u, const std::array<double, 2>& v) const {

        for (int a = 1; a < 4; ++a)
            for (int b = 1; b < 4; ++b) {
                const Point uv(u[0] + (u[1] - u[0]) * a / 4.0, v[0] + (v[1] - v[0]) * b / 4.0, 0);
                const brep_classify::State state = brep_classify::face_uv(
                    boundary,
                    uv,
                    trim_tolerance
                );

                if (state == brep_classify::State::Unknown)
                    throw std::runtime_error(
                        "BRep focal check has an unresolved original trim witness"
                    );

                if (state != brep_classify::State::Outside)
                    check_focal_point(
                        surface,
                        uv[0],
                        uv[1],
                        distance
                    );
            }
    }
};

/// Check the points inside every knot span of a trimmed face.
void check_focal_crossings(
    const BRep& source,
    int face,
    const NurbsSurface& surface,
    double distance,
    double tolerance
) {

    const std::vector<double> u = surface.get_span_vector(0);
    const std::vector<double> v = surface.get_span_vector(1);
    const double metric = nurbs_bounds::surface_metric(surface);

    if (!(metric > 0) || !std::isfinite(metric))
        throw std::runtime_error("BRep focal check has an unresolved original surface metric");

    const double trim_tolerance = tolerance / metric;

    if (!(trim_tolerance > 0) || !std::isfinite(trim_tolerance))
        throw std::runtime_error("BRep focal check has an unresolved original trim tolerance");

    const brep_face_boundary::Result boundary = brep_face_boundary::extract(source, face);

    if (!boundary.complete)
        throw std::runtime_error("BRep focal check has an unresolved original trim witness");

    const FocalFace focal{surface, boundary, trim_tolerance, distance};

    for (size_t i = 0; i + 1 < u.size(); ++i)
        for (size_t j = 0; j + 1 < v.size(); ++j)
            focal.check_span({u[i], u[i + 1]}, {v[j], v[j + 1]});
}

/// Refuse a face whose offset provably folds, or whose sampled interior points do.
void check_folds(
    const BRep& source,
    int face,
    const NurbsSurface& surface,
    double distance,
    double tolerance
) {

    const normal_sweep::FaceResult sweep = normal_sweep::original_face(
        source,
        face,
        distance,
        tolerance,
        4096
    );

    if (sweep.proof.state == normal_sweep::State::Fold)
        throw std::runtime_error(
            "BRep offset proves a focal collapse in the original trimmed face"
        );

    if (!source.m_solids.empty())
        check_focal_crossings(
            source,
            face,
            surface,
            distance,
            tolerance
        );
}

// ═══════════════════════════════════════════════════════════════════════════
// Analytic offset
// ═══════════════════════════════════════════════════════════════════════════

/// One where a condition holds, else minus one.
double signed_unit(bool positive) {

    if (positive)
        return 1.0;

    return -1.0;
}

/// Parameter domain of a surface.
struct Domain {
    double u0; // Start of the first parameter.
    double u1; // End of the first parameter.
    double v0; // Start of the second parameter.
    double v1; // End of the second parameter.

    /// Middle of the first parameter.
    double um() const {
        return 0.5 * (u0 + u1);
    }

    /// Middle of the second parameter.
    double vm() const {
        return 0.5 * (v0 + v1);
    }
};

/// The parameter domain of a surface.
Domain domain_of(const NurbsSurface& surface) {

    const std::pair<double, double> u = surface.domain(0);
    const std::pair<double, double> v = surface.domain(1);

    return {u.first, u.second, v.first, v.second};
}

/// The part of a point's offset from an origin that is perpendicular to an axis.
Vector radial(const Point& point, const Point& origin, const Vector& axis) {
    return (point - origin) - axis * (point - origin).dot(axis);
}

/// Set a control point, keeping its weight.
void set_pole(
    NurbsSurface& surface,
    int i,
    int j,
    const Point& point
) {

    if (!surface.is_rational()) {
        surface.set_cv(i, j, point);

        return;
    }

    const double weight = surface.weight(i, j);
    double* coordinates = surface.cv(i, j);

    for (int d = 0; d < 3; ++d)
        coordinates[d] = point[d] * weight;
}

/// A copy of a surface without its cached mesh.
NurbsSurface unmeshed(const NurbsSurface& surface) {

    NurbsSurface result = surface;
    result.m_mesh.clear();

    return result;
}

/// Refuse a radius that shrinks to nothing.
void require_radius(double radius, double limit) {
    if (radius <= limit)
        throw std::runtime_error(
            "BRep offset proves a focal collapse in the original trimmed face"
        );
}

/// Controls of a surface of revolution, addressed by ring and by place along the profile.
struct RevolvedGrid {
    const NurbsSurface& surface; // Surface.
    int ring; // Parameter direction that turns about the axis.

    /// Number of controls around the axis.
    int around() const {
        return surface.cv_count(ring);
    }

    /// Number of controls along the profile.
    int along() const {
        return surface.cv_count(1 - ring);
    }

    /// Indices in the surface of a control.
    std::array<int, 2> index(int turn, int place) const {

        std::array<int, 2> result{};
        result[ring] = turn;
        result[1 - ring] = place;

        return result;
    }

    /// Position of a control.
    Point pole(int turn, int place) const {

        const std::array<int, 2> ij = index(turn, place);

        return surface.get_cv(ij[0], ij[1]);
    }
};

/// Centre, axes and radii of a torus.
struct TorusFrame {
    Point center; // Centre.
    Vector x; // Direction of the parametric origin.
    Vector y; // Direction a quarter turn on.
    Vector z; // Axis.
    double major; // Radius of the ring.
    double minor; // Radius of the tube.
};

/// Whether the axes of a frame are orthonormal.
bool is_orthonormal(const TorusFrame& frame) {
    return std::abs(frame.x.dot(frame.y)) < 1e-12 && std::abs(frame.x.dot(frame.z)) < 1e-12 &&
        std::abs(frame.y.dot(frame.z)) < 1e-12 && std::abs(frame.y.magnitude() - 1.0) < 1e-12 &&
        std::abs(frame.z.magnitude() - 1.0) < 1e-12;
}

/// Read the frame of a full torus off a nine by nine rational biquadratic surface.
bool torus_frame(const NurbsSurface& source, TorusFrame& frame) {

    if (!source.is_rational() || source.degree(0) != 2 || source.degree(1) != 2 ||
        source.cv_count(0) != 9 || source.cv_count(1) != 9)
        return false;

    const std::pair<double, double> u = source.domain(0);
    const std::pair<double, double> v = source.domain(1);
    const double du = u.second - u.first;
    const double dv = v.second - v.first;
    const Point outer = source.point_at(u.first, v.first);
    frame.center = outer + (source.point_at(u.first + du * 0.5, v.first) - outer) * 0.5;
    const double radius = outer.distance(frame.center);

    if (!(radius > 0.0))
        return false;

    frame.x = (outer - frame.center) / radius;
    frame.y = (source.point_at(u.first + du * 0.25, v.first) - frame.center) / radius;
    const Point inner = source.point_at(u.first, v.first + dv * 0.5);
    const double inside = (inner - frame.center).dot(frame.x);
    frame.major = (radius + inside) * 0.5;
    frame.minor = (radius - inside) * 0.5;

    if (!(frame.major > frame.minor && frame.minor > 0.0))
        return false;

    const Point top = source.point_at(u.first, v.first + dv * 0.25);
    frame.z = (top - frame.center - frame.x * frame.major) / frame.minor;

    return is_orthonormal(frame);
}

/// The full torus of a frame with another tube radius.
NurbsSurface framed_torus(const TorusFrame& frame, double minor) {

    NurbsSurface result = Primitives::torus_surface(
        0,
        0,
        0,
        frame.major,
        minor
    );

    for (int i = 0; i < 9; ++i)
        for (int j = 0; j < 9; ++j) {
            const Point pole = result.get_cv(i, j);
            const Point point = frame.center + frame.x * pole[0] + frame.y * pole[1] +
                frame.z * pole[2];
            const double weight = result.weight(i, j);
            double* coordinates = result.cv(i, j);

            for (int d = 0; d < 3; ++d)
                coordinates[d] = point[d] * weight;
        }

    return result;
}

/// How far apart two points lie along an axis.
double rise(const Point& a, const Point& b, const Vector& axis) {
    return std::abs((a - b).dot(axis));
}

/// Parameter direction of a torus patch that turns about its axis, -1 where neither does.
int torus_ring(const NurbsSurface& source, const Vector& axis, double scale) {

    const Domain d = domain_of(source);
    const double limit = 1e-11 * scale;
    const Point corner = source.point_at(d.u0, d.v0);
    const Point last = source.point_at(d.u1, d.v1);

    if (rise(corner, source.point_at(d.um(), d.v0), axis) <= limit &&
        rise(source.point_at(d.u0, d.v1), last, axis) <= limit)
        return 0;

    if (rise(corner, source.point_at(d.u0, d.vm()), axis) <= limit &&
        rise(source.point_at(d.u1, d.v0), last, axis) <= limit)
        return 1;

    return -1;
}

/// Whether a surface lies a distance along the normal from another at a grid of points.
bool torus_patch_matches(
    const NurbsSurface& source,
    const NurbsSurface& shifted,
    double distance,
    double limit
) {

    const Domain d = domain_of(source);

    for (int a = 0; a < 4; ++a)
        for (int b = 0; b < 4; ++b) {
            const double u = d.u0 + (d.u1 - d.u0) * a / 3.0;
            const double v = d.v0 + (d.v1 - d.v0) * b / 3.0;
            const Point expected = source.point_at(u, v) + source.normal_at(u, v) * distance;

            if (shifted.point_at(u, v).distance(expected) > limit)
                return false;
        }

    return true;
}

/// A patch of a torus with the frame its controls are measured in.
struct TorusPatch {
    RevolvedGrid grid; // Controls.
    Point center; // Centre of the torus.
    Vector axis; // Axis of the torus.
    double radius; // Radius of the ring.
    int reference = 0; // Place along the profile that gives each ring direction.
    double rho = 0.0; // Distance of that place from the axis.

    /// Take the start of the profile as reference, or its end where the start is too near the axis.
    void choose_reference(double nearest) {

        rho = radial(grid.pole(0, 0), center, axis).magnitude();

        if (rho < nearest && grid.along() > 1) {
            reference = grid.along() - 1;
            rho = radial(grid.pole(0, reference), center, axis).magnitude();
        }
    }

    /// The patch with its controls scaled about the centres of the tube.
    NurbsSurface scaled(double ratio) const {

        NurbsSurface result = unmeshed(grid.surface);

        for (int i = 0; i < grid.around(); ++i) {
            const Vector e = radial(grid.pole(i, reference), center, axis) * (1.0 / rho);
            const Point middle = center + e * radius;

            for (int j = 0; j < grid.along(); ++j) {
                const std::array<int, 2> ij = grid.index(i, j);
                const Point next = middle + (grid.pole(i, j) - middle) * ratio;
                set_pole(
                    result,
                    ij[0],
                    ij[1],
                    next
                );
            }
        }

        return result;
    }
};

/// Offset a patch of a torus, false where the surface is none.
bool partial_torus_offset(
    const NurbsSurface& source,
    double distance,
    NurbsSurface& result,
    bool& fold_free
) {

    fold_free = false;

    if (!source.is_rational() || source.degree(0) != 2 || source.degree(1) != 2)
        return false;

    const nurbs_implicit::Implicit f = nurbs_implicit::recognize(source, 1e-10);

    if (f.kind != 5 || !(f.radius > f.minor && f.minor > 0.0))
        return false;

    const Point center(f.point[0], f.point[1], f.point[2]);
    const Vector axis = Vector(f.axis[0], f.axis[1], f.axis[2]).normalized();
    const double scale = f.radius + f.minor;
    const int ring = torus_ring(source, axis, scale);

    if (ring < 0)
        return false;

    const Domain d = domain_of(source);
    const Point pm = source.point_at(d.um(), d.vm());
    const Vector rm = radial(pm, center, axis);

    if (!(rm.magnitude() > 1e-9 * scale))
        return false;

    const Point tube = center + rm.normalized() * f.radius;
    const double sign = signed_unit(source.normal_at(d.um(), d.vm()).dot(pm - tube) > 0.0);
    const double minor = f.minor + sign * distance;
    const double limit = 1024.0 * Epsilon * scale;
    require_radius(minor, limit);
    TorusPatch patch{{source, ring}, center, axis, f.radius};
    patch.choose_reference(0.5 * (f.radius - f.minor));

    if (!(patch.rho > 1e-6 * scale))
        return false;

    NurbsSurface shifted = patch.scaled(minor / f.minor);

    if (!torus_patch_matches(
        source,
        shifted,
        distance,
        1e-11 * scale
    ))
        return false;

    fold_free = minor < f.radius - limit;
    result = std::move(shifted);

    return true;
}

/// Whether a surface has the controls and, to one scale, the weights of a full torus.
bool is_full_torus(const NurbsSurface& source, const NurbsSurface& reference, double limit) {

    const double scale = source.weight(0, 0);

    for (int i = 0; i < 9; ++i)
        for (int j = 0; j < 9; ++j)
            if (source.get_cv(i, j).distance(reference.get_cv(i, j)) > limit ||
                std::abs(source.weight(i, j) / scale - reference.weight(i, j)) > 1e-13)
                return false;

    return true;
}

/// Offset a torus or a patch of one, false where the surface is neither.
bool torus_offset(
    const NurbsSurface& source,
    double distance,
    NurbsSurface& result,
    bool& fold_free
) {

    fold_free = false;
    TorusFrame frame;

    if (!torus_frame(source, frame))
        return partial_torus_offset(
            source,
            distance,
            result,
            fold_free
        );

    NurbsSurface reference = framed_torus(frame, frame.minor);

    for (int d = 0; d < 2; ++d) {
        const std::pair<double, double> domain = source.domain(d);

        if (!reference.set_domain(d, domain.first, domain.second))
            return false;

        if (reference.m_nurbsknot[d] != source.m_nurbsknot[d])
            return false;
    }

    const double limit = 1024.0 * Epsilon * (frame.major + frame.minor);

    if (!is_full_torus(source, reference, limit))
        return false;

    const double orientation = signed_unit(frame.x.cross(frame.y).dot(frame.z) > 0.0);
    const double minor = frame.minor + orientation * distance;

    if (minor <= limit || minor >= frame.major - limit)
        throw std::runtime_error("BRep torus offset collapses or self-intersects");

    result = framed_torus(frame, minor);
    result.m_nurbsknot[0] = source.m_nurbsknot[0];
    result.m_nurbsknot[1] = source.m_nurbsknot[1];
    fold_free = true;

    return true;
}

/// Distances from the axis of the controls along a cone's first generator.
struct ConeReach {
    int reference = 0; // Place of the farthest control.
    double largest = 0.0; // Its distance.
    double smallest = std::numeric_limits<double>::infinity(); // Distance of the nearest one.
};

/// Controls of a cone with its apex and axis.
struct ConeGrid {
    RevolvedGrid grid; // Controls.
    Point apex; // Apex.
    Vector axis; // Unit axis.

    /// How far the first generator reaches from the axis.
    ConeReach reach() const {

        ConeReach result;

        for (int j = 0; j < grid.along(); ++j) {
            const double rho = radial(grid.pole(0, j), apex, axis).magnitude();
            result.smallest = std::min(result.smallest, rho);

            if (rho > result.largest) {
                result.largest = rho;
                result.reference = j;
            }
        }

        return result;
    }

    /// The cone with each generator moved outward and back along the axis.
    NurbsSurface shifted(const ConeReach& reach, double outward, double back) const {

        NurbsSurface result = unmeshed(grid.surface);

        for (int i = 0; i < grid.around(); ++i) {
            const Point pole = grid.pole(i, reach.reference);
            const Vector e = radial(pole, apex, axis) * (1.0 / reach.largest);
            const Vector shift = e * outward - axis * back;

            for (int j = 0; j < grid.along(); ++j) {
                const std::array<int, 2> ij = grid.index(i, j);
                set_pole(
                    result,
                    ij[0],
                    ij[1],
                    grid.pole(i, j) + shift
                );
            }
        }

        return result;
    }
};

/// A surface recognized as a plane, sphere, cylinder or cone, to be moved along its normal.
struct RecognizedOffset {
    const NurbsSurface& surface; // Surface.
    const nurbs_implicit::Implicit& form; // Its recognized form.
    double distance; // Offset distance along the normal.
    Point middle; // Point at the middle of the domain.
    Vector normal; // Normal there.
    Point origin; // Centre, point on the axis, or apex.

    /// Parameters at the middle of one of four by four cells of the domain.
    std::array<double, 2> cell(int a, int b) const {

        const Domain d = domain_of(surface);

        return {d.u0 + (d.u1 - d.u0) * (a + 0.5) / 4.0, d.v0 + (d.v1 - d.v0) * (b + 0.5) / 4.0};
    }

    /// Whether a surface lies the distance along the normal at every cell.
    bool matches(const NurbsSurface& shifted, double scale) const {

        for (int a = 0; a < 4; ++a)
            for (int b = 0; b < 4; ++b) {
                const std::array<double, 2> uv = cell(a, b);
                const Vector n = surface.normal_at(uv[0], uv[1]);

                if (!(n.magnitude() > 0.5))
                    return false;

                const Point expected = surface.point_at(uv[0], uv[1]) + n * distance;

                if (shifted.point_at(uv[0], uv[1]).distance(expected) > 1e-11 * scale)
                    return false;
            }

        return true;
    }

    /// Unit axis of a cylinder or cone.
    Vector axis() const {
        return Vector(form.axis[0], form.axis[1], form.axis[2]).normalized();
    }

    /// Whether the normals at every cell agree with the middle one.
    bool is_flat() const {

        for (int a = 0; a < 4; ++a)
            for (int b = 0; b < 4; ++b) {
                const std::array<double, 2> uv = cell(a, b);
                const Vector n = surface.normal_at(uv[0], uv[1]);

                if (!(n.magnitude() > 0.5) || n.dot(normal) < 1.0 - 1e-12)
                    return false;
            }

        return true;
    }

    /// Move a plane.
    bool plane(NurbsSurface& result) const {

        double span = std::abs(distance) + 1.0;

        for (int i = 0; i < surface.cv_count(0); ++i)
            for (int j = 0; j < surface.cv_count(1); ++j)
                span = std::max(span, surface.get_cv(i, j).distance(middle) + std::abs(distance));

        if (!is_flat())
            return false;

        NurbsSurface shifted = unmeshed(surface);
        const Vector shift = normal * distance;

        for (int i = 0; i < surface.cv_count(0); ++i)
            for (int j = 0; j < surface.cv_count(1); ++j)
                set_pole(
                    shifted,
                    i,
                    j,
                    surface.get_cv(i, j) + shift
                );

        if (!matches(shifted, span))
            return false;

        result = std::move(shifted);

        return true;
    }

    /// Ratio of the offset radius of a sphere or cylinder to its radius.
    double radius_ratio(const Vector& outward) const {

        const double sign = signed_unit(normal.dot(outward) > 0.0);
        const double radius = form.radius + sign * distance;
        require_radius(radius, 1024.0 * Epsilon * (form.radius + std::abs(distance)));

        return radius / form.radius;
    }

    /// Scale a sphere about its centre.
    bool sphere(NurbsSurface& result) const {

        const double ratio = radius_ratio(middle - origin);
        NurbsSurface shifted = unmeshed(surface);

        for (int i = 0; i < surface.cv_count(0); ++i)
            for (int j = 0; j < surface.cv_count(1); ++j)
                set_pole(
                    shifted,
                    i,
                    j,
                    origin + (surface.get_cv(i, j) - origin) * ratio
                );

        if (!matches(shifted, form.radius + std::abs(distance)))
            return false;

        result = std::move(shifted);

        return true;
    }

    /// Scale a cylinder about its axis.
    bool cylinder(NurbsSurface& result) const {

        const Vector direction = axis();
        const Vector outward = radial(middle, origin, direction);

        if (!(outward.magnitude() > 1e-9 * form.radius))
            return false;

        const double ratio = radius_ratio(outward);
        NurbsSurface shifted = unmeshed(surface);

        for (int i = 0; i < surface.cv_count(0); ++i)
            for (int j = 0; j < surface.cv_count(1); ++j) {
                const Point pole = surface.get_cv(i, j);
                const double z = (pole - origin).dot(direction);
                const Vector across = (pole - origin) - direction * z;
                set_pole(
                    shifted,
                    i,
                    j,
                    origin + direction * z + across * ratio
                );
            }

        if (!matches(shifted, form.radius + std::abs(distance)))
            return false;

        result = std::move(shifted);

        return true;
    }

    /// Parameter direction of a cone that turns about its axis, -1 where neither does.
    int cone_ring(const Vector& direction, double limit) const {

        const Domain d = domain_of(surface);

        if (rise(surface.point_at(d.u0, d.vm()), middle, direction) <= limit &&
            rise(surface.point_at(d.u1, d.vm()), middle, direction) <= limit)
            return 0;

        if (rise(surface.point_at(d.um(), d.v0), middle, direction) <= limit &&
            rise(surface.point_at(d.um(), d.v1), middle, direction) <= limit)
            return 1;

        return -1;
    }

    /// Move each generator of a cone along its own normal.
    bool cone(NurbsSurface& result) const {

        const Vector direction = axis();
        const double dz = (middle - origin).dot(direction);
        const Vector rm = (middle - origin) - direction * dz;

        if (!(rm.magnitude() > 1e-12) || !(std::abs(dz) > 1e-12))
            return false;

        const double sz = signed_unit(dz >= 0.0);
        const double cosine = std::cos(form.minor);
        const double sine = std::sin(form.minor);
        const Vector outward = rm.normalized() * cosine - direction * (sz * sine);
        const double delta = signed_unit(normal.dot(outward) > 0.0) * distance;
        const double scale = rm.magnitude() + std::abs(dz) + std::abs(distance);
        const int ring = cone_ring(direction, 1e-10 * scale);

        if (ring < 0)
            return false;

        const ConeGrid grid{{surface, ring}, origin, direction};
        const ConeReach reach = grid.reach();
        const double limit = 1024.0 * Epsilon * scale;

        if (!(reach.largest > 1e-6 * scale))
            return false;

        require_radius(reach.smallest, limit);
        require_radius(reach.smallest + delta * cosine, limit);
        NurbsSurface shifted = grid.shifted(reach, delta * cosine, delta * sz * sine);

        if (!matches(shifted, scale))
            return false;

        result = std::move(shifted);

        return true;
    }
};

/// Whether a face has an edge collapsed to a point.
bool has_degenerate_edge(const BRep& source, int face) {

    for (const BRepRef& wire : source.m_faces[face].wires)
        for (const BRepRef& use : source.m_wires[wire.index].edges)
            if (source.m_edges[use.index].degenerated)
                return true;

    return false;
}

/// Offset a plane, sphere, cylinder or cone in its own parameters, false where the surface is none.
bool recognized_offset(
    const BRep& source,
    int face,
    const NurbsSurface& surface,
    double distance,
    NurbsSurface& result
) {

    const nurbs_implicit::Implicit form = nurbs_implicit::recognize(surface, 1e-10);

    if (form.kind < 1 || form.kind > 4)
        return false;

    const Domain d = domain_of(surface);
    const Vector normal = surface.normal_at(d.um(), d.vm());

    if (!(normal.magnitude() > 0.5))
        return false;

    const Point origin(form.point[0], form.point[1], form.point[2]);
    const RecognizedOffset
        offset{surface, form, distance, surface.point_at(d.um(), d.vm()), normal, origin};

    if (form.kind == 1)
        return offset.plane(result);

    if (form.kind == 2 && form.radius > 0.0)
        return offset.sphere(result);

    if (form.kind == 3 && form.radius > 0.0)
        return offset.cylinder(result);

    if (form.kind == 4 && form.minor > 0.0 && form.minor < Tolerance::HALF_PI) {
        if (has_degenerate_edge(source, face))
            throw std::runtime_error("BRep cone apex offset requires topology reconstruction");

        return offset.cone(result);
    }

    return false;
}

/// Offset the surface of a face exactly where its form allows, and tell whether it cannot fold.
bool analytic_surface_offset(
    const BRep& source,
    int face,
    const NurbsSurface& surface,
    double distance,
    NurbsSurface& result,
    bool& fold_free
) {

    if (torus_offset(
        surface,
        distance,
        result,
        fold_free
    ))
        return true;

    fold_free = recognized_offset(
        source,
        face,
        surface,
        distance,
        result
    );

    return fold_free;
}

// ═══════════════════════════════════════════════════════════════════════════
// Edge lift
// ═══════════════════════════════════════════════════════════════════════════

/// The point of a surface under a parameter curve.
Point lifted_point(const NurbsSurface& surface, const NurbsCurve& pcurve, double t) {

    const Point uv = pcurve.point_at(t);

    return surface.point_at(uv[0], uv[1]);
}

/// Refuse a parameter curve without two coordinates or with unusable weights.
void validate_pcurve(const NurbsCurve& pcurve) {

    if (pcurve.dimension() < 2)
        throw std::invalid_argument("BRep offset requires two-dimensional trim coordinates");

    for (int i = 0; i < pcurve.cv_count(); ++i)
        if (!(pcurve.weight(i) > 0.0) || !std::isfinite(pcurve.weight(i)))
            throw std::invalid_argument("BRep offset requires positive finite trim weights");
}

/// Parameter direction a segment runs along, -1 where it is oblique.
int varying_direction(const Point& a, const Point& b) {

    if (a[0] == b[0])
        return 1;

    if (a[1] == b[1])
        return 0;

    return -1;
}

/// Lift a segment along one parameter as a piece of an iso curve.
bool iso_lift(const NurbsSurface& surface, const NurbsCurve& pcurve, NurbsCurve& result) {

    if (pcurve.degree() != 1 || pcurve.cv_count() != 2 || pcurve.weight(0) != pcurve.weight(1))
        return false;

    const Point a = pcurve.point_at_start();
    const Point b = pcurve.point_at_end();
    const int direction = varying_direction(a, b);

    if (direction < 0 || a[direction] == b[direction])
        return false;

    result = surface.iso_curve(direction, a[1 - direction]);

    if (!result.trim(std::min(a[direction], b[direction]), std::max(a[direction], b[direction])))
        return false;

    if (a[direction] > b[direction] && !result.reverse())
        throw std::runtime_error("BRep offset could not reverse its boundary curve");

    return result.set_domain(pcurve.domain_start(), pcurve.domain_end());
}

/// Lift a parameter curve on a parallelogram by mapping its controls.
bool affine_lift(const NurbsSurface& surface, const NurbsCurve& pcurve, NurbsCurve& result) {

    if (surface.is_rational() || surface.cv_count(0) != 2 || surface.cv_count(1) != 2)
        return false;

    const Point origin = surface.get_cv(0, 0);
    const Vector x = surface.get_cv(1, 0) - origin;
    const Vector y = surface.get_cv(0, 1) - origin;
    const double roundoff = 128.0 * Epsilon * (x.magnitude() + y.magnitude());

    if (surface.get_cv(1, 1).distance(origin + x + y) > roundoff)
        return false;

    const std::pair<double, double> u = surface.domain(0);
    const std::pair<double, double> v = surface.domain(1);
    result = pcurve;

    if (result.dimension() != 3)
        return false;

    for (int i = 0; i < result.cv_count(); ++i) {
        const Point uv = pcurve.get_cv(i);
        const Point point = origin + x * ((uv[0] - u.first) / (u.second - u.first)) +
            y * ((uv[1] - v.first) / (v.second - v.first));
        double* coordinates = result.cv(i);

        for (int d = 0; d < 3; ++d)
            coordinates[d] = point[d] * result.weight(i);
    }

    return true;
}

/// Tangent in space of a parameter curve lifted to a surface.
Vector lifted_tangent(const NurbsSurface& surface, const NurbsCurve& pcurve, double t) {

    const std::vector<Vector> uv = pcurve.evaluate(t, 1);
    const std::vector<Vector> derivatives = surface.evaluate(uv[0][0], uv[0][1], 1);

    return derivatives[2] * uv[1][0] + derivatives[1] * uv[1][1];
}

/// Point of a cubic Bezier curve.
Point bezier_point(const std::array<Point, 4>& controls, double t) {

    const double s = 1.0 - t;
    const std::array<double, 4> weights = {s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t};
    Point result;

    for (int d = 0; d < 3; ++d)
        for (int i = 0; i < 4; ++i)
            result[d] += weights[i] * controls[i][d];

    return result;
}

/// A range of a parameter curve waiting to be lifted.
struct LiftRange {
    double first; // Start.
    double last; // End.
    int depth; // Times halved.
};

/// Cubic pieces that follow a parameter curve lifted to a surface.
struct LiftBuilder {
    const NurbsSurface& surface; // Surface.
    const NurbsCurve& pcurve; // Parameter curve.
    double tolerance; // Distance in space allowed.
    std::vector<Point> controls{}; // Controls so far.
    std::vector<double> knots{}; // Knots so far.

    /// Cubic with the ends and end tangents of the lifted curve over a range.
    std::array<Point, 4> cubic(double a, double b) const {

        const Vector first = lifted_tangent(surface, pcurve, std::nextafter(a, b));
        const Vector last = lifted_tangent(surface, pcurve, std::nextafter(b, a));
        const Point pa = lifted_point(surface, pcurve, a);
        const Point pb = lifted_point(surface, pcurve, b);

        return {pa, pa + first * ((b - a) / 3.0), pb - last * ((b - a) / 3.0), pb};
    }

    /// Largest distance of a cubic from the lifted curve at seven parameters.
    double error(const std::array<Point, 4>& poles, double a, double b) const {

        double result = 0.0;

        for (int i = 1; i < 8; ++i) {
            const double fraction = i / 8.0;
            const Point point = lifted_point(surface, pcurve, a + (b - a) * fraction);
            const double residual = point.distance(bezier_point(poles, fraction));

            if (!std::isfinite(residual))
                throw std::runtime_error("BRep offset edge lift has nonfinite geometry");

            result = std::max(result, residual);
        }

        return result;
    }

    /// Append a cubic that ends at a parameter.
    void append(const std::array<Point, 4>& poles, double a, double b) {

        if (controls.empty()) {
            controls.push_back(poles[0]);
            knots.insert(knots.end(), 3, a);
        }

        for (int i = 1; i < 4; ++i)
            controls.push_back(poles[i]);

        knots.insert(knots.end(), 3, b);
    }

    /// Append the cubics of a range, halved until each keeps within tolerance.
    void lift(double first, double last) {

        std::vector<LiftRange> pending = {{first, last, 0}};

        while (!pending.empty()) {
            const LiftRange range = pending.back();
            const double a = range.first;
            const double b = range.last;
            pending.pop_back();

            if (controls.size() > 32768)
                throw std::runtime_error("BRep offset edge lift exceeds its control point limit");

            const std::array<Point, 4> poles = cubic(a, b);

            if (!(error(poles, a, b) > tolerance * 0.25)) {
                append(poles, a, b);
                continue;
            }

            const double middle = (a + b) * 0.5;

            if (range.depth > 22 || middle <= a || middle >= b)
                throw std::runtime_error("BRep offset edge lift cannot meet sampled tolerance");

            pending.push_back({middle, b, range.depth + 1});
            pending.push_back({a, middle, range.depth + 1});
        }
    }
};

/// The curve in space of a parameter curve, exact where possible, else in cubics.
NurbsCurve lifted_curve(const NurbsSurface& surface, const NurbsCurve& pcurve, double tolerance) {

    NurbsCurve result;

    if (iso_lift(surface, pcurve, result) || affine_lift(surface, pcurve, result))
        return result;

    LiftBuilder builder{surface, pcurve, tolerance};
    const std::vector<double> spans = pcurve.get_span_vector();

    for (size_t i = 0; i + 1 < spans.size(); ++i)
        for (int j = 0; j < 4; ++j) {
            const double first = spans[i] + (spans[i + 1] - spans[i]) * j / 4.0;
            const double last = spans[i] + (spans[i + 1] - spans[i]) * (j + 1) / 4.0;
            builder.lift(first, last);
        }

    result = NurbsCurve(
        3,
        false,
        4,
        static_cast<int>(builder.controls.size())
    );
    result.m_nurbsknot = builder.knots;

    for (int i = 0; i < result.cv_count(); ++i)
        result.set_cv(i, builder.controls[i]);

    if (!result.is_valid())
        throw std::runtime_error("BRep offset edge lift is invalid");

    return result;
}

// ═══════════════════════════════════════════════════════════════════════════
// Displaced face
// ═══════════════════════════════════════════════════════════════════════════

/// Rebuilds the trims of a face on its displaced surface.
struct FaceBuilder {
    const BRep& source; // Original solid.
    int face; // Original face.
    double tolerance; // Distance allowed.
    BRep result{}; // Displaced face.
    std::map<int, int> vertices{}; // Displaced vertex of each original one.
    std::map<int, int> edges{}; // Displaced edge of each original one.

    /// The displaced vertex of an original one, added at a point the first time.
    int vertex(int source_vertex, const Point& point) {

        const std::map<int, int>::const_iterator found = vertices.find(source_vertex);

        if (found != vertices.end()) {
            if (result.m_vertices[found->second].point.distance(point) > tolerance)
                throw std::runtime_error("BRep offset trims disagree at a shared vertex");

            return found->second;
        }

        const int index = result.add_vertex(point, tolerance);
        vertices[source_vertex] = index;

        return index;
    }

    /// Add the second parameter curve of a seam, -1 where the edge is none.
    int seam(int index, int first, int second) {

        if (second == first)
            return -1;

        const NurbsCurve& pcurve = source.m_curves_2d[second].nurbs();
        validate_pcurve(pcurve);

        if (pcurve.domain() != source.m_curves_2d[first].nurbs().domain())
            throw std::runtime_error("BRep offset seam pcurves need the same edge parameter range");

        verify_edge(index, pcurve);

        return result.add_curve_2d(pcurve);
    }

    /// The displaced edge of an original one, lifted the first time.
    int edge(int source_edge) {

        const std::map<int, int>::const_iterator found = edges.find(source_edge);

        if (found != edges.end())
            return found->second;

        const BRepEdge& original = source.m_edges[source_edge];
        const int first = source.pcurve_index(source_edge, face, Forward);
        const int second = source.pcurve_index(source_edge, face, Reversed);

        if (first < 0 || second < 0)
            throw std::runtime_error("BRep offset edge is missing its face pcurve");

        const NurbsCurve& pcurve = source.m_curves_2d[first].nurbs();
        validate_pcurve(pcurve);
        const NurbsSurface& surface = result.m_surfaces[0].nurbs();
        const Point a = lifted_point(surface, pcurve, pcurve.domain_start());
        const Point b = lifted_point(surface, pcurve, pcurve.domain_end());
        const int va = vertex(original.start_vertex, a);
        const int vb = vertex(original.end_vertex, b);
        int world = -1;

        if (!original.degenerated)
            world = result.add_curve_3d(lifted_curve(surface, pcurve, tolerance));

        const int index = result.add_edge(
            world,
            va,
            vb,
            tolerance
        );
        verify_edge(index, pcurve);
        const int forward = result.add_curve_2d(pcurve);
        const int reversed = seam(index, first, second);
        result.add_pcurve(
            index,
            0,
            forward,
            reversed
        );
        edges[source_edge] = index;

        return index;
    }

    /// Point of a displaced edge, its vertex where it is collapsed.
    Point edge_point(const BRepEdge& displaced, double t) const {

        if (displaced.degenerated)
            return result.m_vertices[displaced.start_vertex].point;

        return result.m_curves_3d[displaced.curve_3d_index].nurbs().point_at(t);
    }

    /// Require an edge to follow its lifted parameter curve.
    void verify_edge(int index, const NurbsCurve& pcurve) const {

        const BRepEdge& displaced = result.m_edges[index];
        const NurbsSurface& surface = result.m_surfaces[0].nurbs();

        for (int i = 0; i <= 97; ++i) {
            const double span = pcurve.domain_end() - pcurve.domain_start();
            const double t = pcurve.domain_start() + span * i / 97.0;
            const Point lifted = lifted_point(surface, pcurve, t);
            const double residual = lifted.distance(edge_point(displaced, t));

            if (!std::isfinite(residual) || residual > tolerance)
                throw std::runtime_error(
                    "BRep offset seam or edge cannot meet paired-curve tolerance"
                );
        }
    }

    /// Carry the wires, shell and solid of the original face over to a displaced surface.
    void build(const NurbsSurface& surface) {

        result.add_surface(surface);
        std::vector<BRepRef> wires;

        for (const BRepRef& wire : source.m_faces[face].wires) {
            std::vector<BRepRef> uses;

            for (const BRepRef& use : source.m_wires[wire.index].edges)
                uses.push_back({edge(use.index), use.orientation});

            wires.push_back({result.add_wire(uses), wire.orientation});
        }

        result.add_face(0, wires, tolerance);
        result.m_faces[0].facecolor = source.m_faces[face].facecolor;

        if (source.m_shells.empty() && source.m_solids.empty())
            return;

        const int shell = result.add_shell({{0, source.face_orientation(face)}});

        if (!source.m_solids.empty())
            result.add_solid({{shell, Forward}});
    }
};

/// Displace one face of a solid along its outward normal.
OffsetFace offset_face(
    const BRep& source,
    int face,
    double distance,
    double tolerance
) {

    const NurbsSurface surface = nurbs_offset::surface(support(source, face), 0.0, tolerance * 0.5);
    const double signed_distance = oriented_distance(source, face, distance);
    NurbsSurface shifted;
    bool fold_free = false;
    const bool is_analytic = analytic_surface_offset(
        source,
        face,
        surface,
        signed_distance,
        shifted,
        fold_free
    );

    if (!fold_free)
        check_folds(
            source,
            face,
            surface,
            signed_distance,
            tolerance
        );

    if (!is_analytic)
        shifted = nurbs_offset::surface_sweep(surface, signed_distance, tolerance * 0.5);

    FaceBuilder builder{source, face, tolerance};
    builder.build(shifted);

    return {std::move(builder.result), face, std::move(builder.edges)};
}

// ═══════════════════════════════════════════════════════════════════════════
// Shape
// ═══════════════════════════════════════════════════════════════════════════

/// Whether every control of a surface lies in a plane.
bool lies_in_plane(const NurbsSurface& surface, const Plane& plane, double tolerance) {

    for (int i = 0; i < surface.cv_count(0); ++i)
        for (int j = 0; j < surface.cv_count(1); ++j)
            if (std::abs(plane.z_axis().dot(surface.get_cv(i, j) - plane.origin())) > tolerance)
                return false;

    return true;
}

/// Whether a solid is the convex hull of flat faces with straight edges.
bool convex_planes(const BRep& source, double tolerance) {

    const std::vector<Plane> planes = source.face_planes();

    if (planes.size() != source.m_faces.size())
        return false;

    for (size_t face = 0; face < planes.size(); ++face) {
        const Plane& plane = planes[face];

        if (!lies_in_plane(support(source, static_cast<int>(face)), plane, tolerance * 0.125))
            return false;

        for (const BRepVertex& vertex : source.m_vertices)
            if (plane.z_axis().dot(vertex.point - plane.origin()) > tolerance * 0.125)
                return false;
    }

    for (const BRepEdge& edge : source.m_edges)
        if (edge.degenerated ||
            !source.m_curves_3d[edge.curve_3d_index].nurbs().is_linear(tolerance * 0.125))
            return false;

    return true;
}

/// Bring displaced faces together into one shape.
BRep combine(
    const BRep& source,
    std::vector<OffsetFace> faces,
    double distance,
    double tolerance
) {

    if (faces.size() == 1)
        return std::move(faces[0].brep);

    if (distance < 0.0 && source.solid_count() == 1 && convex_planes(source, tolerance)) {
        BRep result = source.offset_convex(distance, tolerance);

        if (result.face_count() == 0)
            throw std::runtime_error(
                "BRep offset erodes the convex solid to an empty or lower-dimensional result"
            );

        return result;
    }

    return join(
        source,
        std::move(faces),
        distance,
        tolerance
    );
}

}

// ═══════════════════════════════════════════════════════════════════════════
// Entry points
// ═══════════════════════════════════════════════════════════════════════════

OffsetFace displaced_face(
    const BRep& source,
    int face,
    double distance,
    double tolerance
) {

    if (!source.is_valid() || !std::isfinite(distance) || !std::isfinite(tolerance) ||
        tolerance <= 0)
        throw std::invalid_argument(
            "Displaced face requires valid geometry and finite offset parameters"
        );

    if (face < 0 || face >= source.face_count())
        throw std::out_of_range("Displaced source face index is out of range");

    return offset_face(
        source,
        face,
        distance,
        tolerance
    );
}

OffsetFace displaced_working_face(
    const BRep& original,
    int face,
    const OffsetFace& working,
    double distance,
    double tolerance
) {

    if (!original.is_valid() || !working.brep.is_valid() || working.source != face || face < 0 ||
        face >= original.face_count() || working.brep.face_count() != 1 ||
        !std::isfinite(distance) || !std::isfinite(tolerance) || tolerance <= 0)
        throw std::invalid_argument(
            "Displaced working face requires valid original ancestry and parameters"
        );

    const double signed_distance = oriented_distance(original, face, distance);
    check_folds(
        original,
        face,
        support(original, face),
        signed_distance,
        tolerance
    );

    if (working.brep.face_orientation(0) != original.face_orientation(face))
        throw std::runtime_error("Displaced working face changed original support orientation");

    const NurbsSurface& surface = support(working.brep, 0);
    NurbsSurface shifted;
    bool fold_free = false;
    const bool is_analytic = analytic_surface_offset(
        working.brep,
        0,
        surface,
        signed_distance,
        shifted,
        fold_free
    );

    if (!is_analytic)
        shifted = nurbs_offset::surface_sweep(surface, signed_distance, tolerance * 0.5);

    FaceBuilder builder{working.brep, 0, tolerance};
    builder.build(shifted);
    std::map<int, int> ancestry;

    for (const std::pair<const int, int>& edge : working.edges) {
        const std::map<int, int>::const_iterator image = builder.edges.find(edge.second);

        if (image == builder.edges.end() || !ancestry.emplace(edge.first, image->second).second)
            throw std::runtime_error("Displaced working face lost original edge ancestry");
    }

    return {std::move(builder.result), face, std::move(ancestry)};
}

BRep shape(const BRep& source, double distance, double tolerance) {

    if (!std::isfinite(distance) || !std::isfinite(tolerance) || tolerance <= 0.0 ||
        !source.is_valid())
        throw std::invalid_argument(
            "BRep offset requires valid geometry, finite distance and positive finite tolerance"
        );

    if (distance == 0.0)
        return source;

    if (!source.m_solids.empty() && !source.is_solid())
        throw std::invalid_argument("BRep offset requires closed oriented input solid shells");

    const std::vector<int> active = active_faces(source);

    if (tolerance < 128.0 * Epsilon * std::abs(distance))
        throw std::runtime_error("BRep offset tolerance is below displacement resolution");

    double face_tolerance = tolerance * 0.125;

    if (active.size() == 1)
        face_tolerance = tolerance;

    std::vector<OffsetFace> faces;

    for (int face : active)
        faces.push_back(offset_face(
            source,
            face,
            distance,
            face_tolerance
        ));

    BRep result = combine(
        source,
        std::move(faces),
        distance,
        tolerance
    );

    if (!result.is_valid() || (!source.m_solids.empty() && !result.is_solid()))
        throw std::runtime_error("BRep offset could not reconstruct valid closed trim topology");

    result.name = source.name;
    result.is_visible = source.is_visible;
    result.is_locked = source.is_locked;
    result.width = source.width;
    result.surfacecolor = source.surfacecolor;

    return result;
}

}
