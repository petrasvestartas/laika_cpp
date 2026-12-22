#include "curve_surface_intersection.h"
#include "closest.h"
#include "curve_intersection.h"
#include "flat_bvh.h"
#include "intersection.h"
#include "nurbs_interval.h"
#include "nurbs_coincidence.h"
#include "nurbs_memo.h"
#include "nurbs_implicit.h"
#include "surface_ray.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <numeric>
#include <optional>
#include <sstream>
#include <stdexcept>

namespace laika_cpp::curve_surface_intersection {
namespace {

/// Box of a control net.
struct Bounds {
    Point lo; // Smallest coordinates.
    Point hi; // Largest coordinates.
    std::array<double, 2> width = {}; // Longest control polygon in each direction.
    double roundoff = 0.0; // Rounding of a coordinate.
};

/// A piece of the curve and one of the surface to intersect.
struct Part {
    NurbsCurve curve; // Piece of the curve.
    NurbsSurface surface; // Piece of the surface.
    int depth = 0; // Subdivisions so far.
};

/// A curve and its pcurve over one common interval.
struct ParameterPart {
    NurbsCurve curve; // Piece of the curve.
    NurbsCurve pcurve; // Piece of the pcurve.
    int depth = 0; // Halvings so far.
    int pair = -1; // Index of the span pair it lies in.
};

/// One span of a curve and one of its pcurve that overlap, the subject of a certificate.
struct SpanPair {
    size_t span; // Span of the curve, from one.
    size_t pcurve_span; // Span of the pcurve, from one.
    std::string key; // Memo key of both polynomials.
    double reached = 0.0; // Bound certified so far.
    bool known = false; // The memo holds a certificate.
    bool certified = false; // This run certifies it.
};

/// An unweighted parallelogram.
struct AffinePatch {
    Point origin; // Corner at the start of both domains.
    Vector x; // Side along u.
    Vector y; // Side along v.
    Vector normal; // Unit normal.
    double xx; // Square of x.
    double xy; // Product of x and y.
    double yy; // Square of y.
    double determinant; // Determinant of these products.
};

/// A linear map from points to normalized parameters.
struct GraphProjection {
    Point origin; // Point mapped to zero.
    Vector u; // Gradient of the first parameter.
    Vector v; // Gradient of the second parameter.
};

/// A patch of the surface cut at one knot rectangle.
struct RectanglePatch {
    std::array<double, 4> rectangle; // Parameter range as u0, u1, v0, v1.
    std::optional<NurbsSurface> patch; // The patch, or nothing where the cut fails.
};

/// Everything one certificate reads and reports to.
struct ParameterCheck {
    const NurbsCurve& curve; // Curve in space.
    const NurbsCurve& pcurve; // Curve in surface parameters.
    const NurbsSurface& surface; // Surface.
    double tolerance; // Largest distance allowed.
    std::string* diagnostic; // Text of the failure when asked for.
    ParameterFailure* failure; // Place of the failure when asked for.
};

bool finite(const Point& point) {
    return std::isfinite(point[0]) && std::isfinite(point[1]) && std::isfinite(point[2]);
}

void fail(Result& result, const std::string& message) {

    result.complete = false;

    if (result.failure.empty())
        result.failure = message;
}

bool grow(Bounds& box, const xyz& point, double weight) {

    if (!(weight > 0.0) || !std::isfinite(weight))
        return false;

    for (int d = 0; d < 3; ++d) {
        if (!std::isfinite(point[d]))
            return false;

        box.lo[d] = std::min(box.lo[d], point[d]);
        box.hi[d] = std::max(box.hi[d], point[d]);
        const double roundoff = std::abs(point[d]) * 32.0 * std::numeric_limits<double>::epsilon();
        box.roundoff = std::max(box.roundoff, roundoff);
    }

    return true;
}

bool bounds(const NurbsCurve& curve, Bounds& box) {

    box.lo = curve.get_cv(0);
    box.hi = box.lo;
    box.width = {};

    for (int i = 0; i < curve.cv_count(); ++i) {
        const xyz point = curve.control(i);

        if (!grow(box, point, curve.weight(i)))
            return false;

        if (i > 0)
            box.width[0] += point.distance(curve.control(i - 1));
    }

    return true;
}

bool bounds(const NurbsSurface& surface, Bounds& box) {

    box.lo = surface.get_cv(0, 0);
    box.hi = box.lo;
    box.width = {};
    const int nu = surface.cv_count(0);
    const int nv = surface.cv_count(1);
    nurbsknot::Scratch<double, 64> col_len(nv);

    for (int j = 0; j < nv; ++j)
        col_len.data[j] = 0.0;

    for (int i = 0; i < nu; ++i) {
        double row_len = 0.0;

        for (int j = 0; j < nv; ++j) {
            const xyz point = surface.control(i, j);

            if (!grow(box, point, surface.weight(i, j)))
                return false;

            if (i > 0)
                col_len.data[j] += point.distance(surface.control(i - 1, j));

            if (j > 0)
                row_len += point.distance(surface.control(i, j - 1));
        }

        box.width[1] = std::max(box.width[1], row_len);
    }

    for (int j = 0; j < nv; ++j)
        box.width[0] = std::max(box.width[0], col_len.data[j]);

    return true;
}

bool separated(const Bounds& a, const Bounds& b) {

    const double error = a.roundoff + b.roundoff;

    for (int d = 0; d < 3; ++d)
        if (a.lo[d] > b.hi[d] + error || b.lo[d] > a.hi[d] + error)
            return true;

    return false;
}

bool separated_axis(const Part& part, Vector axis, double error) {

    if (!axis.normalize_self())
        return false;

    const Point origin = part.surface.get_cv(0, 0);
    double lo = std::numeric_limits<double>::infinity();
    double hi = -lo;

    for (int i = 0; i < part.curve.cv_count(); ++i) {
        const double value = (part.curve.get_cv(i) - origin).dot(axis);

        if (!std::isfinite(value))
            return false;

        lo = std::min(lo, value);
        hi = std::max(hi, value);
    }

    double low = std::numeric_limits<double>::infinity();
    double high = -low;

    for (int i = 0; i < part.surface.cv_count(0); ++i)
        for (int j = 0; j < part.surface.cv_count(1); ++j) {
            const double value = (part.surface.get_cv(i, j) - origin).dot(axis);

            if (!std::isfinite(value))
                return false;

            low = std::min(low, value);
            high = std::max(high, value);
        }

    return lo > high + error || low > hi + error;
}

bool separated_hulls(const Part& part, double error) {

    const std::pair<double, double> u = part.surface.domain(0);
    const std::pair<double, double> v = part.surface.domain(1);
    const std::vector<Vector> surface = part.surface.evaluate(
        std::midpoint(u.first, u.second),
        std::midpoint(v.first, v.second),
        1
    );
    const Vector normal = surface[2].cross(surface[1]);

    if (separated_axis(part, normal, error))
        return true;

    const Vector tangent = part.curve.evaluate(part.curve.domain_middle(), 1)[1];

    return separated_axis(part, tangent.cross(surface[1]), error) ||
        separated_axis(part, tangent.cross(surface[2]), error);
}

bool affine_patch(const NurbsSurface& surface, double error, AffinePatch& patch) {

    if (surface.cv_count(0) != 2 || surface.cv_count(1) != 2)
        return false;

    const double weight = surface.weight(0, 0);

    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j)
            if (surface.weight(i, j) != weight)
                return false;

    patch.origin = surface.get_cv(0, 0);
    patch.x = surface.get_cv(1, 0) - patch.origin;
    patch.y = surface.get_cv(0, 1) - patch.origin;

    if (surface.get_cv(1, 1).distance(patch.origin + patch.x + patch.y) > error)
        return false;

    patch.normal = patch.x.cross(patch.y);

    if (!patch.normal.normalize_self())
        return false;

    patch.xx = patch.x.dot(patch.x);
    patch.xy = patch.x.dot(patch.y);
    patch.yy = patch.y.dot(patch.y);
    patch.determinant = patch.xx * patch.yy - patch.xy * patch.xy;

    return patch.determinant > 1e-24 * patch.xx * patch.yy;
}

Point patch_uv(const AffinePatch& patch, const Point& point) {

    const Vector delta = point - patch.origin;
    const double x = delta.dot(patch.x);
    const double y = delta.dot(patch.y);
    const double u = (patch.yy * x - patch.xy * y) / patch.determinant;
    const double v = (patch.xx * y - patch.xy * x) / patch.determinant;

    return {u, v, 0.0};
}

Point actual_uv(const NurbsSurface& surface, const Point& normalized) {

    const std::pair<double, double> u = surface.domain(0);
    const std::pair<double, double> v = surface.domain(1);
    const double at_u = u.first + (u.second - u.first) * normalized[0];
    const double at_v = v.first + (v.second - v.first) * normalized[1];

    return {at_u, at_v, 0.0};
}

bool within_patch(const Point& uv) {

    const double error = 64.0 * std::numeric_limits<double>::epsilon();

    return uv[0] >= -error && uv[0] <= 1.0 + error && uv[1] >= -error && uv[1] <= 1.0 + error;
}

NurbsCurve projected_curve(const NurbsCurve& curve, const AffinePatch& patch) {

    NurbsCurve projected = curve;

    for (int i = 0; i < projected.cv_count(); ++i) {
        const Point uv = patch_uv(patch, curve.get_cv(i));
        const double weight = curve.weight(i);

        if (!projected.set_cv_4d(
            i,
            uv[0] * weight,
            uv[1] * weight,
            0.0,
            weight
        ))
            throw std::runtime_error("Curve/surface pcurve construction failed");
    }

    return projected;
}

NurbsCurve actual_pcurve(const NurbsCurve& normalized, const NurbsSurface& surface) {

    NurbsCurve pcurve = normalized;

    for (int i = 0; i < pcurve.cv_count(); ++i) {
        const Point uv = actual_uv(surface, normalized.get_cv(i));
        const double weight = normalized.weight(i);

        if (!pcurve.set_cv_4d(
            i,
            uv[0] * weight,
            uv[1] * weight,
            0.0,
            weight
        ))
            throw std::runtime_error("Curve/surface pcurve domain mapping failed");
    }

    return pcurve;
}

void append_overlap(Result& result, const NurbsCurve& pcurve) {

    const double a = pcurve.domain_start();
    const double b = pcurve.domain_end();
    result.overlaps.push_back({a, b, pcurve});
}

bool in_overlap(const Result& result, double parameter) {

    for (const Overlap& interval : result.overlaps)
        if (parameter >= interval.t0 && parameter <= interval.t1)
            return true;

    return false;
}

void clip_planar_overlap(
    Result& result,
    const NurbsCurve& curve,
    const NurbsSurface& surface,
    const AffinePatch& patch
) {

    const NurbsCurve normalized = projected_curve(curve, patch);
    std::vector<double> cuts = {curve.domain_start(), curve.domain_end()};

    for (int axis = 0; axis < 2; ++axis)
        for (double side : {0.0, 1.0}) {
            Point origin;
            Vector normal;
            origin[axis] = side;
            normal[axis] = 1.0;
            const Plane plane = Plane::from_point_normal(origin, normal);
            const std::vector<double> roots = Intersection::curve_plane(normalized, plane, 1e-12);
            cuts.insert(cuts.end(), roots.begin(), roots.end());
        }

    std::sort(cuts.begin(), cuts.end());
    cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());

    for (size_t i = 1; i < cuts.size(); ++i) {
        if (!within_patch(normalized.point_at(std::midpoint(cuts[i - 1], cuts[i]))))
            continue;

        NurbsCurve pcurve = normalized;

        if (!pcurve.trim(cuts[i - 1], cuts[i])) {
            fail(result, "Planar overlap trim failed");
            continue;
        }

        append_overlap(result, actual_pcurve(pcurve, surface));
    }

    for (double t : cuts) {
        const Point normalized_uv = normalized.point_at(t);

        if (in_overlap(result, t) || !within_patch(normalized_uv))
            continue;

        const Point uv = actual_uv(surface, normalized_uv);
        result.points.push_back({curve.point_at(t), t, uv[0], uv[1], true});
    }
}

bool regular_hull(const NurbsSurface& surface, double error) {

    const Point origin = surface.get_cv(0, 0);
    Vector direction;

    for (int i = 0; i < surface.cv_count(0); ++i)
        for (int j = 0; j < surface.cv_count(1); ++j) {
            const Vector candidate = surface.get_cv(i, j) - origin;

            if (candidate.magnitude() > direction.magnitude())
                direction = candidate;
        }

    if (!(direction.magnitude() > error))
        return false;

    for (int i = 0; i < surface.cv_count(0); ++i)
        for (int j = 0; j < surface.cv_count(1); ++j) {
            const Vector candidate = surface.get_cv(i, j) - origin;

            if (direction.cross(candidate).magnitude() > error * direction.magnitude())
                return true;
        }

    return false;
}

Point project(const NurbsSurface& surface, const Point& point) {

    const std::tuple<double, double, double> nearest = Closest::surface_point(surface, point);
    Point uv(std::get<0>(nearest), std::get<1>(nearest), 0.0);
    const std::pair<double, double> du = surface.domain(0);
    const std::pair<double, double> dv = surface.domain(1);

    for (int iteration = 0; iteration < 32; ++iteration) {
        const std::vector<Vector> values = surface.evaluate(uv[0], uv[1], 1);
        const Vector residual = Point(values[0][0], values[0][1], values[0][2]) - point;
        const Vector u = values[2] * (du.second - du.first);
        const Vector v = values[1] * (dv.second - dv.first);
        const double a = u.dot(u);
        const double b = u.dot(v);
        const double c = v.dot(v);
        const double determinant = a * c - b * b;

        if (!(determinant > 1e-24 * a * c))
            break;

        const double x = u.dot(residual);
        const double y = v.dot(residual);
        const double step_u = (c * x - b * y) / determinant * (du.second - du.first);
        const double step_v = (a * y - b * x) / determinant * (dv.second - dv.first);
        const double next_u = std::clamp(uv[0] - step_u, du.first, du.second);
        const double next_v = std::clamp(uv[1] - step_v, dv.first, dv.second);

        if (next_u == uv[0] && next_v == uv[1])
            break;

        uv = {next_u, next_v, 0.0};
    }

    return uv;
}

void intersect_planar(
    Result& result,
    const NurbsCurve& curve,
    const NurbsSurface& surface,
    const AffinePatch& patch,
    double error,
    double tolerance
) {

    const std::vector<double> spans = curve.get_span_vector();

    for (size_t i = 1; i < spans.size(); ++i) {
        NurbsCurve part = curve;

        if (!part.trim(spans[i - 1], spans[i])) {
            fail(result, "Planar curve span extraction failed");

            return;
        }

        bool coplanar = true;

        for (int j = 0; j < part.cv_count(); ++j) {
            const double height = (part.get_cv(j) - patch.origin).dot(patch.normal);
            coplanar = coplanar && std::abs(height) <= error;
        }

        if (coplanar)
            clip_planar_overlap(
                result,
                part,
                surface,
                patch
            );
    }

    const Plane plane = Plane::from_point_normal(patch.origin, patch.normal);

    for (double t : Intersection::curve_plane(curve, plane, tolerance)) {
        const Point point = curve.point_at(t);
        const Point normalized = patch_uv(patch, point);

        if (in_overlap(result, t) || !within_patch(normalized))
            continue;

        const Point uv = actual_uv(surface, normalized);
        const Vector tangent = curve.evaluate(t, 1)[1];
        const bool contact = std::abs(tangent.dot(patch.normal)) <= tangent.magnitude() * 1e-7;
        result.points.push_back({point, t, uv[0], uv[1], contact});
    }

    std::erase_if(result.points, [&result](const Hit& hit) {
        return in_overlap(result, hit.t);
    });
}

bool identical_parameterization(const NurbsCurve& curve, const NurbsCurve& other, double error) {

    if (curve.order() != other.order() || curve.cv_count() != other.cv_count())
        return false;

    const double factor = curve.weight(0) / other.weight(0);

    for (int i = 0; i < curve.cv_count(); ++i) {
        const double distance = curve.get_cv(i).distance(other.get_cv(i));

        if (!std::isfinite(distance) || distance > error)
            return false;

        const double a = curve.weight(i);
        const double b = other.weight(i) * factor;

        if (std::abs(a - b) > 32.0 * std::numeric_limits<double>::epsilon() * std::max(a, b))
            return false;
    }

    const double a0 = curve.domain_start();
    const double da = curve.domain_end() - a0;
    const double b0 = other.domain_start();
    const double db = other.domain_end() - b0;

    for (int i = 0; i < curve.nurbsknot_count(); ++i) {
        const double a = (curve.nurbsknot(i) - a0) / da;
        const double b = (other.nurbsknot(i) - b0) / db;

        if (std::abs(a - b) > 32.0 * std::numeric_limits<double>::epsilon())
            return false;
    }

    return true;
}

bool append_iso_overlap(
    Result& result,
    const NurbsCurve& curve,
    const NurbsSurface& surface,
    const Point& first,
    const Point& last,
    int direction,
    double error
) {

    if (!(std::abs(first[direction] - last[direction]) > 0.0))
        return false;

    NurbsCurve iso = surface.iso_curve(direction, first[1 - direction]);
    const double lo = std::min(first[direction], last[direction]);
    const double hi = std::max(first[direction], last[direction]);

    if (!iso.trim(lo, hi))
        return false;

    if (first[direction] > last[direction] && !iso.reverse())
        return false;

    if (!identical_parameterization(curve, iso, error))
        return false;

    Point end = last;
    end[1 - direction] = first[1 - direction];
    NurbsCurve pcurve = NurbsCurve::create(false, 1, {first, end});

    if (!pcurve.set_domain(curve.domain_start(), curve.domain_end())) {
        fail(result, "Isoparametric overlap domain mapping failed");

        return true;
    }

    append_overlap(result, pcurve);

    return true;
}

/// Overlap of a line with a straight iso curve it runs along and past.
bool partial_ruling_overlap(
    Result& result,
    const NurbsCurve& curve,
    const NurbsSurface& surface,
    const std::array<double, 2>& parameters,
    double tolerance
) {

    if (curve.degree() != 1 || curve.cv_count() != 2)
        return false;

    for (int direction = 0; direction < 2; ++direction) {
        if (surface.degree(direction) != 1 || surface.cv_count(direction) != 2)
            continue;

        const NurbsCurve iso = surface.iso_curve(direction, parameters[1 - direction]);
        const curve_intersection::Result events = curve_intersection::intersect(
            curve,
            iso,
            tolerance
        );

        if (!events.complete || events.overlaps.empty())
            continue;

        for (const curve_intersection::Overlap& shared : events.overlaps) {
            Point first(0.0, 0.0, 0.0);
            first[1 - direction] = parameters[1 - direction];
            Point last = first;
            first[direction] = shared.b0;
            last[direction] = shared.b1;
            NurbsCurve pcurve = NurbsCurve::create(false, 1, {first, last});

            if (!pcurve.set_domain(shared.a0, shared.a1)) {
                fail(result, "Isoparametric overlap domain mapping failed");

                return true;
            }

            append_overlap(result, pcurve);
        }

        return true;
    }

    return false;
}

bool iso_overlap(
    Result& result,
    const NurbsCurve& curve,
    const NurbsSurface& surface,
    double error,
    double tolerance
) {

    const Point middle = curve.point_at(std::midpoint(curve.domain_start(), curve.domain_end()));
    const Point nearest = project(surface, middle);
    const std::array<double, 2> parameters = {nearest[0], nearest[1]};

    if (!finite(nearest) || middle.distance(surface.point_at(parameters[0], parameters[1])) > error)
        return false;

    for (int direction = 0; direction < 2; ++direction) {
        NurbsCurve iso = surface.iso_curve(direction, parameters[1 - direction]);

        for (int reversed = 0; reversed < 2; ++reversed) {
            if (reversed && !iso.reverse())
                continue;

            if (!identical_parameterization(curve, iso, error))
                continue;

            const std::pair<double, double> domain = surface.domain(direction);
            Point first(parameters[0], parameters[1], 0.0);
            Point last = first;
            first[direction] = reversed ? domain.second : domain.first;
            last[direction] = reversed ? domain.first : domain.second;
            NurbsCurve pcurve = NurbsCurve::create(false, 1, {first, last});

            if (!pcurve.set_domain(curve.domain_start(), curve.domain_end())) {
                fail(result, "Isoparametric overlap domain mapping failed");

                return true;
            }

            append_overlap(result, pcurve);

            return true;
        }
    }

    const Point first = project(surface, curve.point_at_start());
    const Point last = project(surface, curve.point_at_end());

    if (!finite(first) || !finite(last))
        return false;

    for (int direction = 0; direction < 2; ++direction)
        if (append_iso_overlap(
            result,
            curve,
            surface,
            first,
            last,
            direction,
            error
        ))
            return true;

    return partial_ruling_overlap(
        result,
        curve,
        surface,
        parameters,
        tolerance
    );
}

bool unresolved_overlap(const NurbsCurve& curve, const NurbsSurface& surface, double error) {

    for (int i = 0; i < 7; ++i) {
        const double t = curve.domain_start() +
            (curve.domain_end() - curve.domain_start()) * i / 6.0;
        const Point point = curve.point_at(t);
        const Point uv = project(surface, point);
        const double distance = point.distance(surface.point_at(uv[0], uv[1]));

        if (!finite(uv) || !std::isfinite(distance) || distance > error)
            return false;
    }

    return true;
}

double greville(const NurbsSurface& surface, int direction, int index) {

    double value = 0.0;

    for (int i = 0; i < surface.degree(direction); ++i)
        value += surface.nurbsknot(direction, index + i);

    const std::pair<double, double> domain = surface.domain(direction);

    return (value / surface.degree(direction) - domain.first) / (domain.second - domain.first);
}

bool graph_projection(const NurbsSurface& surface, double error, GraphProjection& projection) {

    const int last_u = surface.cv_count(0) - 1;
    const int last_v = surface.cv_count(1) - 1;
    const double u0 = greville(surface, 0, 0);
    const double v0 = greville(surface, 1, 0);
    const Vector side_u = surface.get_cv(last_u, 0) - surface.get_cv(0, 0);
    const Vector side_v = surface.get_cv(0, last_v) - surface.get_cv(0, 0);
    const Vector x = side_u / (greville(surface, 0, last_u) - u0);
    const Vector y = side_v / (greville(surface, 1, last_v) - v0);
    projection.origin = surface.get_cv(0, 0) - x * u0 - y * v0;
    double determinant = 0.0;
    int first = 0;
    int second = 1;

    for (int i = 0; i < 3; ++i)
        for (int j = i + 1; j < 3; ++j)
            if (std::abs(x[i] * y[j] - x[j] * y[i]) > std::abs(determinant)) {
                determinant = x[i] * y[j] - x[j] * y[i];
                first = i;
                second = j;
            }

    if (!(std::abs(determinant) > 1e-14 * x.magnitude() * y.magnitude()))
        return false;

    projection.u[first] = y[second] / determinant;
    projection.u[second] = -y[first] / determinant;
    projection.v[first] = -x[second] / determinant;
    projection.v[second] = x[first] / determinant;

    for (int i = 0; i <= last_u; ++i)
        for (int j = 0; j <= last_v; ++j) {
            if (surface.weight(i, j) != surface.weight(0, 0))
                return false;

            const Vector delta = surface.get_cv(i, j) - projection.origin;
            const double gap_u = std::abs(delta.dot(projection.u) - greville(surface, 0, i));
            const double gap_v = std::abs(delta.dot(projection.v) - greville(surface, 1, j));

            if (gap_u > error * projection.u.magnitude() ||
                gap_v > error * projection.v.magnitude())
                return false;
        }

    return true;
}

NurbsCurve graph_pcurve(
    const NurbsCurve& curve,
    const NurbsSurface& surface,
    const GraphProjection& projection
) {

    NurbsCurve result = curve;

    for (int i = 0; i < result.cv_count(); ++i) {
        const Vector delta = curve.get_cv(i) - projection.origin;
        const Point normalized(delta.dot(projection.u), delta.dot(projection.v), 0.0);
        const Point uv = actual_uv(surface, normalized);
        const double weight = curve.weight(i);

        if (!result.set_cv_4d(
            i,
            uv[0] * weight,
            uv[1] * weight,
            0.0,
            weight
        ))
            throw std::runtime_error("Graph overlap pcurve construction failed");
    }

    return result;
}

double binomial(int n, int k) {

    double value = 1.0;

    for (int i = 1; i <= std::min(k, n - k); ++i)
        value *= static_cast<double>(n - i + 1) / i;

    return value;
}

/// Binomial coefficients up to degree 96.
std::vector<std::array<double, 97>> binomial_table() {

    std::vector<std::array<double, 97>> rows(97);

    for (int n = 0; n <= 96; ++n)
        for (int k = 0; k <= n; ++k)
            rows[n][k] = binomial(n, k);

    return rows;
}

/// Bernstein coefficients of the product of two polynomials, empty when it fails.
std::vector<double> product(const std::vector<double>& a, const std::vector<double>& b) {

    const int n = static_cast<int>(a.size()) - 1;
    const int m = static_cast<int>(b.size()) - 1;

    if (n < 0 || m < 0 || n + m > 96)
        return {};

    static const std::vector<std::array<double, 97>> table = binomial_table();
    const std::array<double, 97>& of_n = table[n];
    const std::array<double, 97>& of_m = table[m];
    const std::array<double, 97>& of_sum = table[n + m];
    std::vector<double> result(n + m + 1, 0.0);

    for (int i = 0; i <= n; ++i)
        for (int j = 0; j <= m; ++j)
            result[i + j] += a[i] * b[j] * of_n[i] * of_m[j] / of_sum[i + j];

    for (double coefficient : result)
        if (!std::isfinite(coefficient))
            return {};

    return result;
}

std::vector<std::vector<double>> composed_basis(
    const NurbsCurve& pcurve,
    const NurbsSurface& patch,
    int direction
) {

    const std::pair<double, double> domain = patch.domain(direction);
    std::vector<double> value;
    std::vector<double> complement;
    double maximum = 0.0;

    for (int i = 0; i < pcurve.cv_count(); ++i)
        maximum = std::max(maximum, pcurve.weight(i));

    for (int i = 0; i < pcurve.cv_count(); ++i) {
        const double offset = pcurve.control(i)[direction] - domain.first;
        const double parameter = offset / (domain.second - domain.first);
        const double weight = pcurve.weight(i) / maximum;
        value.push_back(parameter * weight);
        complement.push_back((1.0 - parameter) * weight);
    }

    const int degree = patch.degree(direction);
    std::vector<std::vector<double>> rising = {{1.0}};
    std::vector<std::vector<double>> falling = {{1.0}};

    for (int i = 0; i < degree; ++i) {
        rising.push_back(product(rising.back(), value));
        falling.push_back(product(falling.back(), complement));
    }

    std::vector<std::vector<double>> result;

    for (int i = 0; i <= degree; ++i) {
        std::vector<double> coefficients = product(rising[i], falling[degree - i]);

        if (coefficients.empty())
            return {};

        for (double& coefficient : coefficients)
            coefficient *= binomial(degree, i);

        result.push_back(std::move(coefficients));
    }

    return result;
}

std::array<std::vector<double>, 4> composed_surface(
    const NurbsCurve& pcurve,
    const NurbsSurface& patch
) {

    const std::vector<std::vector<double>> u = composed_basis(pcurve, patch, 0);
    const std::vector<std::vector<double>> v = composed_basis(pcurve, patch, 1);

    if (u.empty() || v.empty())
        return {};

    const int degree = pcurve.degree() * (patch.degree(0) + patch.degree(1));
    std::array<std::vector<double>, 4> result;

    for (std::vector<double>& coordinates : result)
        coordinates.resize(degree + 1, 0.0);

    double maximum = 0.0;

    for (int i = 0; i < patch.cv_count(0); ++i)
        for (int j = 0; j < patch.cv_count(1); ++j)
            maximum = std::max(maximum, patch.weight(i, j));

    for (int i = 0; i < patch.cv_count(0); ++i)
        for (int j = 0; j < patch.cv_count(1); ++j) {
            const std::vector<double> basis = product(u[i], v[j]);

            if (basis.empty())
                return {};

            const xyz point = patch.control(i, j);
            const double weight = patch.weight(i, j) / maximum;

            for (int d = 0; d < 4; ++d)
                for (size_t k = 0; k < basis.size(); ++k)
                    result[d][k] += basis[k] * weight * (d == 3 ? 1.0 : point[d]);
        }

    return result;
}

bool certified_composition(
    const NurbsCurve& curve,
    const NurbsCurve& pcurve,
    const NurbsSurface& patch,
    double tolerance,
    double& reached
) {

    if (curve.cv_count() != curve.order() || pcurve.cv_count() != pcurve.order() ||
        patch.cv_count(0) != patch.order(0) || patch.cv_count(1) != patch.order(1))
        return false;

    const std::array<std::vector<double>, 4> composed = composed_surface(pcurve, patch);

    if (composed[0].empty())
        return false;

    double maximum = 0.0;
    double minimum = std::numeric_limits<double>::infinity();

    for (int i = 0; i < curve.cv_count(); ++i) {
        maximum = std::max(maximum, curve.weight(i));
        minimum = std::min(minimum, curve.weight(i));
    }

    const double least = *std::min_element(composed[3].begin(), composed[3].end());
    const double denominator = minimum / maximum * least;

    if (!(denominator > 0.0))
        return false;

    std::vector<double> weights;

    for (int i = 0; i < curve.cv_count(); ++i)
        weights.push_back(curve.weight(i) / maximum);

    std::vector<xyz> controls;

    for (int i = 0; i < curve.cv_count(); ++i)
        controls.push_back(curve.control(i));

    double squared = 0.0;

    for (int d = 0; d < 3; ++d) {
        std::vector<double> coordinates;

        for (int i = 0; i < curve.cv_count(); ++i)
            coordinates.push_back(controls[i][d] * weights[i]);

        const std::vector<double> a = product(coordinates, composed[3]);
        const std::vector<double> b = product(weights, composed[d]);

        if (a.empty() || b.empty())
            return false;

        double error = 0.0;

        for (size_t i = 0; i < a.size(); ++i)
            error = std::max(error, std::abs(a[i] - b[i]));

        squared += error * error;
    }

    const double padding = 1.0 + 4.0 * std::numeric_limits<double>::epsilon();
    reached = std::max(reached, std::sqrt(squared) / denominator * padding);

    return std::isfinite(squared) && std::sqrt(squared) <= tolerance * denominator;
}

/// Whether all controls lie clearly on one side of a knot line, with the size of their coordinates.
bool beside_knot(
    const NurbsCurve& curve,
    int d,
    double parameter,
    double& size
) {

    size = 0.0;
    double nearest = std::numeric_limits<double>::infinity();
    bool above = false;
    bool below = false;

    for (int i = 0; i < curve.cv_count(); ++i) {
        const double* cv = curve.cv(i);
        const double weight = curve.is_rational() ? cv[curve.dimension()] : 1.0;
        const double value = cv[d] - parameter * weight;

        for (int k = 0; k < curve.dimension(); ++k)
            size = std::max(size, std::abs(cv[k]));

        size = std::max(size, std::abs(parameter * weight));
        nearest = std::min(nearest, std::abs(value));
        above = above || value > 0.0;
        below = below || !(value > 0.0);
    }

    return above != below && nearest > 1e-9 * size;
}

/// Parameters where a pcurve changes span or crosses a knot line of the surface.
std::vector<double> graph_cuts(
    const NurbsCurve& curve,
    const NurbsSurface& surface,
    bool internal_only = false
) {

    std::vector<double> cuts = curve.get_span_vector();
    const size_t margin = internal_only ? 1 : 0;

    for (int d = 0; d < 2; ++d) {
        const std::vector<double> spans = nurbsknot::span_vector(
            surface.order(d),
            surface.cv_count(d),
            surface.m_nurbsknot[d]
        );

        for (size_t i = margin; i + margin < spans.size(); ++i) {
            const double parameter = spans[i];
            double size = 0.0;

            if (beside_knot(
                curve,
                d,
                parameter,
                size
            ))
                continue;

            Point origin;
            Vector normal;
            origin[d] = parameter;
            normal[d] = 1.0;
            const Plane plane = Plane::from_point_normal(origin, normal);
            const double error = 64.0 * std::numeric_limits<double>::epsilon() *
                std::max(1.0, size);
            const std::vector<double> roots = Intersection::curve_plane(curve, plane, error);
            cuts.insert(cuts.end(), roots.begin(), roots.end());
        }
    }

    std::sort(cuts.begin(), cuts.end());
    cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());

    return cuts;
}

/// Whether a knot inside the domain repeats more than the degree, where the surface may jump.
bool torn(const NurbsSurface& surface, int d) {

    const std::pair<double, double> domain = surface.domain(d);
    const std::vector<double>& knots = surface.m_nurbsknot[d];

    for (size_t i = 0; i < knots.size();) {
        size_t end = i + 1;

        while (end < knots.size() && knots[end] == knots[i])
            ++end;

        const bool inside = knots[i] > domain.first && knots[i] < domain.second;

        if (inside && end - i > static_cast<size_t>(surface.degree(d)))
            return true;

        i = end;
    }

    return false;
}

/// Certify an interval from boxes of the curve, the pcurve and the surface over the pcurve's box.
bool parameter_image_bound(
    const NurbsCurve& curve,
    const NurbsCurve& pcurve,
    const NurbsSurface& surface,
    const std::array<double, 2>& interval,
    double tolerance
) {

    if (torn(surface, 0) || torn(surface, 1))
        return false;

    const Point point = curve.get_cv(0);
    const std::array<double, 3> origin = {point[0], point[1], point[2]};
    nurbs_interval::CurveBounds world;
    nurbs_interval::CurveBounds uv;
    nurbs_interval::SurfaceBounds lifted;

    if (!nurbs_interval::curve_bounds(
        curve,
        interval,
        origin,
        world
    ) ||
        !nurbs_interval::curve_bounds(
            pcurve,
            interval,
            {0, 0, 0},
            uv
        ))
        return false;

    const std::array<double, 4> region =
        {uv.point[0].lo, uv.point[0].hi, uv.point[1].lo, uv.point[1].hi};

    if (!nurbs_interval::surface_bounds(
        surface,
        region,
        origin,
        lifted,
        false,
        true
    ))
        return false;

    nurbs_interval::Interval squared;

    for (int d = 0; d < 3; ++d) {
        const double distance = nurbs_interval::magnitude(world.point[d] - lifted.point[d]);
        squared = squared + nurbs_interval::Interval(distance) * nurbs_interval::Interval(distance);
    }

    const nurbs_interval::Interval limit = nurbs_interval::Interval(tolerance) *
        nurbs_interval::Interval(tolerance);

    return nurbs_interval::finite(squared) && squared.hi <= limit.lo;
}

/// First and last span a parameter box reaches into, the end spans going on past the domain.
bool box_spans(
    const std::vector<double>& knots,
    int degree,
    int count,
    nurbs_interval::Interval t,
    std::array<int, 2>& spans
) {

    if (count <= degree || knots.size() != static_cast<size_t>(degree + count - 1))
        return false;

    if (!nurbs_interval::finite(t))
        return false;

    const int above = nurbs_interval::padded_upper_bound(knots, t.lo);
    spans[0] = std::clamp(above - 1, degree, count - 1);
    spans[1] = spans[0];

    while (spans[1] < count - 1 && knots[spans[1]] < t.hi)
        ++spans[1];

    return true;
}

/// De Boor's steps at an outward parameter on one span, leaving the point in the last control.
bool de_boor(
    nurbs_interval::Homogeneous* work,
    const std::vector<double>& knots,
    int span,
    int degree,
    nurbs_interval::Interval t
) {

    const nurbs_interval::PaddedKnots padded{knots.data()};

    for (int level = 1; level <= degree; ++level)
        for (int j = degree; j >= level; --j) {
            const double left = padded[span - degree + j];
            const double right = padded[span + j - level + 1];
            const nurbs_interval::Interval width = nurbs_interval::Interval(right) -
                nurbs_interval::Interval(left);

            if (!(width.lo > 0.0))
                return false;

            const bool at_end = t.lo == t.hi && t.lo == right;
            const nurbs_interval::Interval alpha = at_end
                ? nurbs_interval::Interval(1.0)
                : (t - nurbs_interval::Interval(left)) / width;
            const nurbs_interval::Factor near(nurbs_interval::Interval(1.0) - alpha);
            const nurbs_interval::Factor far(alpha);

            for (int d = 0; d < 4; ++d)
                work[j][d] = near * work[j - 1][d] + far * work[j][d];
        }

    return true;
}

/// Outward homogeneous control relative to origin, false for a weight out of range.
bool homogeneous(
    const double* cv,
    int dimension,
    bool rational,
    const std::array<double, 3>& origin,
    nurbs_interval::Homogeneous& control
) {

    const double weight = rational ? cv[dimension] : 1.0;
    control[3] = weight;

    for (int d = 0; d < 3; ++d)
        control[d] = nurbs_interval::Interval(d < dimension ? cv[d] : 0.0) -
            nurbs_interval::Interval(origin[d]) * nurbs_interval::Interval(weight);

    return weight > 0.0 && std::isfinite(weight);
}

bool euclidean(
    const nurbs_interval::Homogeneous& control,
    std::array<nurbs_interval::Interval, 3>& point
) {

    if (!(control[3].lo > 0.0))
        return false;

    const nurbs_interval::Divisor weight(control[3]);

    for (int d = 0; d < 3; ++d) {
        point[d] = control[d] / weight;

        if (!nurbs_interval::finite(point[d]))
            return false;
    }

    return true;
}

/// Outward point of a curve at one parameter, relative to origin.
bool curve_point(
    const NurbsCurve& curve,
    double t,
    const std::array<double, 3>& origin,
    std::array<nurbs_interval::Interval, 3>& point
) {

    const int degree = curve.order() - 1;
    const int count = curve.cv_count();
    const std::vector<double>& knots = curve.m_nurbsknot;
    std::array<int, 2> spans;

    if (degree < 1 || curve.dimension() < 1 || curve.dimension() > 3)
        return false;

    if (!box_spans(
        knots,
        degree,
        count,
        t,
        spans
    ) ||
        t < knots[degree - 1] || t > knots[count - 1])
        return false;

    nurbsknot::Scratch<nurbs_interval::Homogeneous, 16> work(degree + 1);
    const int dimension = curve.dimension();
    const bool rational = curve.is_rational();

    if (t == knots.front() || t == knots.back()) {
        const double* end = curve.cv(t == knots.front() ? 0 : count - 1);

        if (!homogeneous(
            end,
            dimension,
            rational,
            origin,
            work.data[0]
        ))
            return false;

        return euclidean(work.data[0], point);
    }

    for (int i = 0; i <= degree; ++i) {
        const double* cv = curve.cv(spans[0] - degree + i);

        if (!homogeneous(
            cv,
            dimension,
            rational,
            origin,
            work.data[i]
        ))
            return false;
    }

    if (!de_boor(
        work.data,
        knots,
        spans[0],
        degree,
        t
    ))
        return false;

    return euclidean(work.data[degree], point);
}

/// Outward box of the polynomial of one knot cell over a parameter box, relative to origin.
bool cell_point(
    const NurbsSurface& surface,
    const std::array<int, 2>& cell,
    const std::array<nurbs_interval::Interval, 2>& uv,
    const std::array<double, 3>& origin,
    std::array<nurbs_interval::Interval, 3>& point
) {

    const int p = surface.order(0) - 1;
    const int q = surface.order(1) - 1;
    const bool rational = surface.is_rational();
    nurbsknot::Scratch<nurbs_interval::Homogeneous, 32> work(p + q + 2);
    nurbs_interval::Homogeneous* row = work.data;
    nurbs_interval::Homogeneous* column = row + p + 1;

    for (int j = 0; j <= q; ++j) {
        for (int i = 0; i <= p; ++i) {
            const double* cv = surface.cv(cell[0] - p + i, cell[1] - q + j);

            if (!homogeneous(
                cv,
                3,
                rational,
                origin,
                row[i]
            ))
                return false;
        }

        if (!de_boor(
            row,
            surface.m_nurbsknot[0],
            cell[0],
            p,
            uv[0]
        ))
            return false;

        column[j] = row[p];
    }

    if (!de_boor(
        column,
        surface.m_nurbsknot[1],
        cell[1],
        q,
        uv[1]
    ))
        return false;

    return euclidean(column[q], point);
}

/// Outward box of the surface over a parameter box, relative to origin.
bool surface_point(
    const NurbsSurface& surface,
    const std::array<nurbs_interval::Interval, 2>& uv,
    const std::array<double, 3>& origin,
    std::array<nurbs_interval::Interval, 3>& point
) {

    const int p = surface.order(0) - 1;
    const int q = surface.order(1) - 1;
    const std::vector<double>& knots_u = surface.m_nurbsknot[0];
    const std::vector<double>& knots_v = surface.m_nurbsknot[1];
    std::array<int, 2> su;
    std::array<int, 2> sv;

    if (surface.dimension() != 3 || p < 1 || q < 1)
        return false;

    if (!box_spans(
        knots_u,
        p,
        surface.cv_count(0),
        uv[0],
        su
    ) ||
        !box_spans(
            knots_v,
            q,
            surface.cv_count(1),
            uv[1],
            sv
        ))
        return false;

    bool first = true;

    for (int a = su[0]; a <= su[1]; ++a)
        for (int b = sv[0]; b <= sv[1]; ++b) {
            if (knots_u[a - 1] == knots_u[a] || knots_v[b - 1] == knots_v[b])
                continue;

            std::array<nurbs_interval::Interval, 3> cell;

            if (!cell_point(
                surface,
                {a, b},
                uv,
                origin,
                cell
            ))
                return false;

            for (int d = 0; d < 3; ++d)
                point[d] = first ? cell[d] : nurbs_interval::interval_hull(point[d], cell[d]);

            first = false;
        }

    return !first;
}

/// Whether outward points of the curve and the lifted pcurve are certified within the tolerance.
bool parameter_point_match(
    const NurbsCurve& curve,
    double t,
    const NurbsCurve& pcurve,
    double uv_t,
    const NurbsSurface& surface,
    double tolerance
) {

    const Point anchor = curve.get_cv(0);
    const std::array<double, 3> origin = {anchor[0], anchor[1], anchor[2]};
    std::array<nurbs_interval::Interval, 3> on_curve;
    std::array<nurbs_interval::Interval, 3> on_pcurve;
    std::array<nurbs_interval::Interval, 3> on_surface;

    if (!curve_point(
        curve,
        t,
        origin,
        on_curve
    ) ||
        !curve_point(
            pcurve,
            uv_t,
            {0, 0, 0},
            on_pcurve
        ))
        return false;

    if (!surface_point(
        surface,
        {on_pcurve[0], on_pcurve[1]},
        origin,
        on_surface
    ))
        return false;

    nurbs_interval::Interval squared;

    for (int d = 0; d < 3; ++d) {
        const nurbs_interval::Interval distance(
            nurbs_interval::magnitude(on_curve[d] - on_surface[d])
        );
        squared = squared + distance * distance;
    }

    const nurbs_interval::Interval allowed = nurbs_interval::Interval(tolerance) *
        nurbs_interval::Interval(tolerance);

    return nurbs_interval::finite(squared) && nurbs_interval::finite(allowed) &&
        squared.hi <= allowed.lo;
}

/// Whether the curve and the lifted pcurve are certified beyond the tolerance at one parameter.
bool parameter_point_mismatch(
    const NurbsCurve& curve,
    double t,
    const NurbsCurve& pcurve,
    double uv_t,
    const NurbsSurface& surface,
    double tolerance
) {

    const Point anchor = curve.get_cv(0);
    const std::array<double, 3> origin = {anchor[0], anchor[1], anchor[2]};

    if (parameter_point_match(
        curve,
        t,
        pcurve,
        uv_t,
        surface,
        tolerance
    ))
        return false;

    nurbs_interval::CurveBounds world;
    nurbs_interval::CurveBounds uv;
    nurbs_interval::SurfaceBounds lifted;

    if (!nurbs_interval::curve_bounds(
        curve,
        {t, t},
        origin,
        world
    ) ||
        !nurbs_interval::curve_bounds(
            pcurve,
            {uv_t, uv_t},
            {0, 0, 0},
            uv
        ))
        return false;

    const std::array<double, 4> region =
        {uv.point[0].lo, uv.point[0].hi, uv.point[1].lo, uv.point[1].hi};

    if (!nurbs_interval::surface_bounds(
        surface,
        region,
        origin,
        lifted,
        false,
        true
    ))
        return false;

    const nurbs_interval::Interval allowed = nurbs_interval::Interval(tolerance) *
        nurbs_interval::Interval(tolerance);
    nurbs_interval::Interval squared;

    for (int d = 0; d < 3; ++d) {
        const nurbs_interval::Interval residual = world.point[d] - lifted.point[d];

        if (!nurbs_interval::finite(residual))
            return false;

        double lower = 0;

        if (residual.lo > 0)
            lower = residual.lo;
        else if (residual.hi < 0)
            lower = -residual.hi;

        squared = squared + nurbs_interval::Interval(lower) * nurbs_interval::Interval(lower);
    }

    return nurbs_interval::finite(squared) && nurbs_interval::finite(allowed) &&
        squared.lo > allowed.hi;
}

/// Every pair of spans of a curve and its pcurve that share an interval, in order.
std::vector<SpanPair> span_pairs(const NurbsCurve& curve, const NurbsCurve& pcurve) {

    const std::vector<double> a = curve.get_span_vector();
    const std::vector<double> b = pcurve.get_span_vector();
    std::vector<SpanPair> pairs;

    for (size_t i = 1, j = 1; i < a.size() && j < b.size();) {
        if (std::max(a[i - 1], b[j - 1]) < std::min(a[i], b[j])) {
            SpanPair pair{i, j, {}};
            nurbs_memo::add_span(pair.key, curve, std::midpoint(a[i - 1], a[i]));
            nurbs_memo::add_span(pair.key, pcurve, std::midpoint(b[j - 1], b[j]));
            pairs.push_back(std::move(pair));
        }

        const bool first = a[i] <= b[j];
        const bool second = b[j] <= a[i];
        i += first;
        j += second;
    }

    return pairs;
}

/// Index of the span pair of each interval, dropping all pairs when one interval lies in none.
std::vector<int> interval_owners(
    const std::vector<double>& cuts,
    const std::vector<double>& spans,
    const std::vector<double>& pcurve_spans,
    std::vector<SpanPair>& pairs
) {

    std::vector<int> owner(cuts.size(), -1);

    if (pairs.empty())
        return owner;

    if (pairs.back().span + 1 != spans.size() ||
        pairs.back().pcurve_span + 1 != pcurve_spans.size())
        pairs.clear();

    size_t at = 0;

    for (size_t i = 1; i < cuts.size() && !pairs.empty(); ++i) {
        const double start = cuts[i - 1];
        const size_t k = std::upper_bound(spans.begin(), spans.end(), start) - spans.begin();
        const size_t l = std::upper_bound(pcurve_spans.begin(), pcurve_spans.end(), start) -
            pcurve_spans.begin();

        while (at < pairs.size() && (pairs[at].span != k || pairs[at].pcurve_span != l))
            ++at;

        if (at == pairs.size() || k >= spans.size() || l >= pcurve_spans.size() ||
            cuts[i] > spans[k] || cuts[i] > pcurve_spans[l])
            pairs.clear();
        else
            owner[i] = static_cast<int>(at);
    }

    return owner;
}

/// Cut a piece from its spans alone, or from the whole curve where that declines.
bool cut_piece(
    const NurbsCurve& whole,
    double lo,
    double hi,
    NurbsCurve& cut
) {

    if (curve_intersection::trim_piece(
        whole,
        lo,
        hi,
        cut
    ))
        return true;

    cut = whole;

    return cut.trim(lo, hi);
}

/// Every cut a certificate needs, at the knots of the curve, the pcurve and the surface.
std::vector<double> parameter_cuts(
    const NurbsCurve& pcurve,
    const NurbsSurface& surface,
    const std::vector<double>& spans
) {

    std::vector<double> cuts = graph_cuts(pcurve, surface, true);
    cuts.insert(cuts.end(), spans.begin(), spans.end());
    std::sort(cuts.begin(), cuts.end());
    cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());

    return cuts;
}

/// Cut both curves of a check at every knot into the parts to certify, false when that fails.
bool parameter_parts(
    const ParameterCheck& check,
    std::vector<ParameterPart>& work,
    std::vector<SpanPair>& pairs
) {

    NurbsCurve curve = check.curve;
    NurbsCurve pcurve = check.pcurve;
    parameter_diagnostics::Partition* observation = parameter_diagnostics::active;

    if (observation)
        ++observation->calls;

    if (!curve.set_domain(0.0, 1.0) || !pcurve.set_domain(0.0, 1.0))
        return false;

    if (observation)
        observation->normalized = true;

    const std::vector<double> spans = curve.get_span_vector();
    const std::vector<double> cuts = parameter_cuts(pcurve, check.surface, spans);

    if (observation) {
        observation->cuts = cuts.size();
        observation->world_spans = spans.size() > 0 ? spans.size() - 1 : 0;
        observation->pcurve_spans = pcurve.cv_count() - pcurve.degree();
    }

    if (cuts.size() < 2 || cuts.size() > 4096)
        return false;

    const std::vector<int> owner = interval_owners(
        cuts,
        spans,
        pcurve.get_span_vector(),
        pairs
    );

    for (size_t i = 1; i < cuts.size(); ++i) {
        SpanPair* pair = pairs.empty() ? nullptr : &pairs[owner[i]];

        if (pair && pair->known)
            continue;

        if (pair)
            pair->certified = true;

        NurbsCurve part;
        NurbsCurve uv;

        if (cut_piece(
            curve,
            cuts[i - 1],
            cuts[i],
            part
        ) &&
            cut_piece(
                pcurve,
                cuts[i - 1],
                cuts[i],
                uv
            )) {
            work.push_back({std::move(part), std::move(uv), 0, pairs.empty() ? -1 : owner[i]});
            continue;
        }

        if (parameter_image_bound(
            curve,
            pcurve,
            check.surface,
            {cuts[i - 1], cuts[i]},
            check.tolerance
        )) {
            if (pair)
                pair->reached = std::max(pair->reached, check.tolerance);

            continue;
        }

        if (check.diagnostic) {
            std::ostringstream text;
            text.precision(17);
            text << "Common interval trim failed [" << cuts[i - 1] << ',' << cuts[i] << ']';
            *check.diagnostic = text.str();
        }

        return false;
    }

    return true;
}

/// Index of the span that holds a value, from one, the ends included.
size_t span_above(const std::vector<double>& spans, double value) {

    const size_t above = std::upper_bound(spans.begin(), spans.end(), value) - spans.begin();

    return std::clamp(above, size_t{1}, spans.size() - 1);
}

/// Knot rectangles the control box of a pcurve reaches into, none when they are too many.
std::vector<std::array<double, 4>> parameter_rectangles(
    const NurbsCurve& pcurve,
    const NurbsSurface& surface
) {

    Bounds uv;

    if (!bounds(pcurve, uv))
        return {};

    std::array<std::vector<double>, 2> spans;
    std::array<size_t, 2> first;
    std::array<size_t, 2> last;

    for (int d = 0; d < 2; ++d) {
        const std::vector<double>& knots = surface.m_nurbsknot[d];
        spans[d] = nurbsknot::span_vector(surface.order(d), surface.cv_count(d), knots);
        first[d] = span_above(spans[d], uv.lo[d]);
        last[d] = span_above(spans[d], uv.hi[d]);
        const double knot = spans[d][last[d] - 1];
        const bool ends_at_knot = !pcurve.is_rational() && first[d] < last[d] && uv.hi[d] == knot;

        if (ends_at_knot && std::count(knots.begin(), knots.end(), knot) <= surface.degree(d))
            --last[d];
    }

    if ((last[0] - first[0] + 1) * (last[1] - first[1] + 1) > 64)
        return {};

    std::vector<std::array<double, 4>> rectangles;

    for (size_t i = first[0]; i <= last[0]; ++i)
        for (size_t j = first[1]; j <= last[1]; ++j)
            rectangles.push_back({spans[0][i - 1], spans[0][i], spans[1][j - 1], spans[1][j]});

    return rectangles;
}

/// Describe the part a certificate stopped at.
void parameter_diagnostic(
    const std::string& stage,
    const ParameterPart& part,
    const NurbsSurface& patch,
    std::string* diagnostic
) {

    if (!diagnostic)
        return;

    Bounds uv;
    bounds(part.pcurve, uv);
    const std::pair<double, double> u = patch.domain(0);
    const std::pair<double, double> v = patch.domain(1);
    std::ostringstream text;
    text.precision(17);
    text << stage << "; interval=[" << part.curve.domain_start() << ',' << part.curve.domain_end();
    text << "]; depth=" << part.depth;
    text << "; CVs=" << part.curve.cv_count() << '/' << part.pcurve.cv_count();
    text << '/' << patch.cv_count(0) << 'x' << patch.cv_count(1);
    text << "; patchU=[" << u.first << ',' << u.second;
    text << "]; patchV=[" << v.first << ',' << v.second;
    text << "]; pcurveU=[" << uv.lo[0] << ',' << uv.hi[0];
    text << "]; pcurveV=[" << uv.lo[1] << ',' << uv.hi[1] << ']';
    *diagnostic = text.str();
}

/// Patch of a knot rectangle, cut once for every part of a certificate, null where the cut fails.
const NurbsSurface* rectangle_patch(
    const NurbsSurface& surface,
    const std::array<double, 4>& rectangle,
    std::vector<RectanglePatch>& patches
) {

    for (const RectanglePatch& known : patches)
        if (known.rectangle == rectangle)
            return known.patch ? &*known.patch : nullptr;

    NurbsSurface su;
    NurbsSurface patch;

    if (surface.trimmed_bare(0, {rectangle[0], rectangle[1]}, su) &&
        su.trimmed_bare(1, {rectangle[2], rectangle[3]}, patch)) {
        patches.push_back({rectangle, std::move(patch)});

        return &*patches.back().patch;
    }

    patches.push_back({rectangle, std::nullopt});

    return nullptr;
}

/// Whether an end or the middle of a part is certified apart, reporting the first such point.
bool part_mismatch(const ParameterCheck& check, const ParameterPart& part) {

    for (const double t :
        {part.curve.domain_start(), part.curve.domain_middle(), part.curve.domain_end()}) {
        if (!parameter_point_mismatch(
            part.curve,
            t,
            part.pcurve,
            t,
            check.surface,
            check.tolerance
        ))
            continue;

        if (check.failure) {
            check.failure->kind = ParameterFailure::Kind::PointResidual;
            check.failure->has_point = true;
            check.failure->normalized_point = t;
        }

        parameter_diagnostic(
            "Certified common-interval point residual exceeds tolerance",
            part,
            check.surface,
            check.diagnostic
        );

        return true;
    }

    return false;
}

/// Describe a part whose patch gave no bound or could not be cut.
void patch_diagnostic(
    const ParameterCheck& check,
    const ParameterPart& part,
    const std::array<double, 4>& rectangle,
    const NurbsSurface* patch
) {

    if (patch) {
        parameter_diagnostic(
            "Composition bound unresolved",
            part,
            *patch,
            check.diagnostic
        );

        return;
    }

    NurbsSurface failed = check.surface.bare();

    if (failed.trim(0, {rectangle[0], rectangle[1]}))
        failed.trim(1, {rectangle[2], rectangle[3]});

    parameter_diagnostic(
        "Patch extraction failed",
        part,
        failed,
        check.diagnostic
    );
}

/// Certify one part on every patch it may lie on.
ParameterMatch parameter_match(
    const ParameterCheck& check,
    const ParameterPart& part,
    double& reached,
    std::vector<RectanglePatch>& patches
) {

    if (check.failure) {
        check.failure->kind = ParameterFailure::Kind::Bound;
        check.failure->has_interval = true;
        check.failure->has_point = false;
        check.failure->normalized_lo = part.curve.domain_start();
        check.failure->normalized_hi = part.curve.domain_end();
    }

    const std::vector<std::array<double, 4>> rectangles = parameter_rectangles(
        part.pcurve,
        check.surface
    );

    if (rectangles.empty()) {
        if (part_mismatch(check, part))
            return ParameterMatch::Mismatched;

        parameter_diagnostic(
            "Patch enclosure exceeds support budget",
            part,
            check.surface,
            check.diagnostic
        );

        return ParameterMatch::Unresolved;
    }

    for (const std::array<double, 4>& rectangle : rectangles) {
        const NurbsSurface* patch = rectangle_patch(check.surface, rectangle, patches);

        if (patch &&
            certified_composition(
                part.curve,
                part.pcurve,
                *patch,
                check.tolerance,
                reached
            ))
            continue;

        if (part_mismatch(check, part))
            return ParameterMatch::Mismatched;

        patch_diagnostic(
            check,
            part,
            rectangle,
            patch
        );

        return ParameterMatch::Unresolved;
    }

    return ParameterMatch::Matched;
}

bool split_parameters(const ParameterPart& part, std::vector<ParameterPart>& work) {

    ParameterPart a;
    ParameterPart b;
    const double middle = part.curve.domain_middle();

    if (!part.curve.split(middle, a.curve, b.curve) ||
        !part.pcurve.split(middle, a.pcurve, b.pcurve))
        return false;

    a.depth = part.depth + 1;
    b.depth = part.depth + 1;
    a.pair = part.pair;
    b.pair = part.pair;
    work.push_back(std::move(a));
    work.push_back(std::move(b));

    return true;
}

bool graph_piece(
    Result& result,
    const NurbsCurve& curve,
    const NurbsCurve& pcurve,
    const NurbsSurface& surface,
    double tolerance
) {

    const Point uv = pcurve.point_at(std::midpoint(pcurve.domain_start(), pcurve.domain_end()));
    const NurbsSurface* current = &surface;
    NurbsSurface pieces[2];

    for (int d = 0; d < 2; ++d) {
        const std::vector<double> spans = surface.get_span_vector(d);

        if (uv[d] < spans.front() || uv[d] > spans.back())
            return true;

        for (size_t i = 1; i < spans.size(); ++i)
            if (uv[d] >= spans[i - 1] && uv[d] <= spans[i]) {
                if (!current->trimmed_bare(d, {spans[i - 1], spans[i]}, pieces[d]))
                    return false;

                current = &pieces[d];
                break;
            }
    }

    double reached = 0.0;

    if (!certified_composition(
        curve,
        pcurve,
        *current,
        tolerance * 0.125,
        reached
    ))
        return false;

    append_overlap(result, pcurve);

    return true;
}

bool graph_overlap(
    Result& result,
    const NurbsCurve& curve,
    const NurbsSurface& surface,
    double error,
    double tolerance
) {

    GraphProjection projection;

    if (!graph_projection(surface, error, projection))
        return false;

    const NurbsCurve pcurve = graph_pcurve(curve, surface, projection);
    const std::vector<double> cuts = graph_cuts(pcurve, surface);
    Result candidate;

    for (size_t i = 1; i < cuts.size(); ++i) {
        NurbsCurve part = curve;
        NurbsCurve uv = pcurve;

        if (!part.trim(cuts[i - 1], cuts[i]) || !uv.trim(cuts[i - 1], cuts[i]))
            return false;

        if (!graph_piece(
            candidate,
            part,
            uv,
            surface,
            tolerance
        ))
            return false;
    }

    for (double t : cuts) {
        const Point uv = pcurve.point_at(t);

        if (in_overlap(candidate, t) ||
            curve.point_at(t).distance(surface.point_at(uv[0], uv[1])) > tolerance)
            continue;

        if (uv[0] < surface.domain(0).first || uv[0] > surface.domain(0).second ||
            uv[1] < surface.domain(1).first || uv[1] > surface.domain(1).second)
            continue;

        candidate.points.push_back({curve.point_at(t), t, uv[0], uv[1], true});
    }

    if (candidate.overlaps.empty())
        return false;

    result = std::move(candidate);

    return true;
}

bool solve(const std::array<Vector, 3>& columns, const Vector& rhs, Vector& solution) {

    const Vector cross = columns[1].cross(columns[2]);
    const double determinant = columns[0].dot(cross);
    const double scale = columns[0].magnitude() * columns[1].magnitude() * columns[2].magnitude();

    if (!std::isfinite(determinant) || !std::isfinite(scale) ||
        std::abs(determinant) <= 1e-14 * scale || !(scale > 0.0))
        return false;

    solution[0] = rhs.dot(cross) / determinant;
    solution[1] = columns[0].dot(rhs.cross(columns[2])) / determinant;
    solution[2] = columns[0].dot(columns[1].cross(rhs)) / determinant;

    return true;
}

bool least_squares(const std::array<Vector, 3>& columns, const Vector& rhs, Vector& solution) {

    std::array<Vector, 3> normal;
    Vector projected;
    double scale = 0.0;

    for (int i = 0; i < 3; ++i) {
        projected[i] = columns[i].dot(rhs);

        for (int j = 0; j < 3; ++j)
            normal[i][j] = columns[i].dot(columns[j]);

        scale = std::max(scale, normal[i][i]);
    }

    for (int i = 0; i < 3; ++i)
        normal[i][i] += scale * 1e-8;

    return solve(normal, projected, solution);
}

Vector bounded_step(
    const NurbsCurve& curve,
    const NurbsSurface& surface,
    const Vector& parameters,
    Vector step
) {

    const std::array<std::pair<double, double>, 3> domains =
        {curve.domain(), surface.domain(0), surface.domain(1)};
    const double largest = std::max({std::abs(step[0]), std::abs(step[1]), std::abs(step[2])});
    const double scale = std::max(1.0, 4.0 * largest);
    step = step / scale;
    const double gap = curve.point_at(parameters[0])
        .distance(surface.point_at(parameters[1], parameters[2]));

    for (int iteration = 0; iteration < 20; ++iteration) {
        Vector next;

        for (int d = 0; d < 3; ++d) {
            const double range = domains[d].second - domains[d].first;
            next[d] = std::clamp(
                parameters[d] - step[d] * range,
                domains[d].first,
                domains[d].second
            );
        }

        const double distance = curve.point_at(next[0]).distance(
            surface.point_at(next[1], next[2])
        );

        if (std::isfinite(distance) && distance < gap)
            return next;

        step = step * 0.5;
    }

    return parameters;
}

bool refine(
    const NurbsCurve& curve,
    const NurbsSurface& surface,
    double tolerance,
    Hit& hit,
    bool seeded
) {

    const std::array<std::pair<double, double>, 3> domains =
        {curve.domain(), surface.domain(0), surface.domain(1)};
    Vector parameters(hit.t, hit.u, hit.v);
    Vector widths;

    for (int d = 0; d < 3; ++d) {
        if (!seeded)
            parameters[d] = std::midpoint(domains[d].first, domains[d].second);

        widths[d] = domains[d].second - domains[d].first;
    }

    for (int iteration = 0; iteration < 40; ++iteration) {
        const std::vector<Vector> c = curve.evaluate(parameters[0], 1);
        const std::vector<Vector> s = surface.evaluate(parameters[1], parameters[2], 1);
        const Vector residual = c[0] - s[0];
        const std::array<Vector, 3> columns =
            {c[1] * widths[0], s[2] * -widths[1], s[1] * -widths[2]};
        Vector step;

        if (!solve(columns, residual, step) && !least_squares(columns, residual, step))
            break;

        if (!std::isfinite(step[0]) || !std::isfinite(step[1]) || !std::isfinite(step[2]))
            return false;

        const Vector next = bounded_step(
            curve,
            surface,
            parameters,
            step
        );

        if (next[0] == parameters[0] && next[1] == parameters[1] && next[2] == parameters[2])
            break;

        parameters = next;
    }

    hit.t = parameters[0];
    hit.u = parameters[1];
    hit.v = parameters[2];
    hit.point = curve.point_at(parameters[0]);
    const double distance = hit.point.distance(surface.point_at(parameters[1], parameters[2]));

    if (!finite(hit.point) || !std::isfinite(distance) || distance > tolerance * 0.25)
        return false;

    const std::vector<Vector> c = curve.evaluate(parameters[0], 1);
    const std::vector<Vector> s = surface.evaluate(parameters[1], parameters[2], 1);
    const Vector normal = s[2].cross(s[1]);
    hit.tangent = std::abs(normal.dot(c[1])) <= 1e-7 * normal.magnitude() * c[1].magnitude();

    return true;
}

bool contact_gradient(
    const NurbsCurve& curve,
    const NurbsSurface& surface,
    const Vector& parameters,
    Vector& gradient,
    double& value
) {

    const std::vector<Vector> c = curve.evaluate(parameters[0], 2);
    const std::vector<Vector> s = surface.evaluate(parameters[1], parameters[2], 2);
    const Vector normal = s[3].cross(s[1]);
    const double nn = normal.dot(normal);
    const double tt = c[1].dot(c[1]);

    if (!(nn > 0.0) || !(tt > 0.0))
        return false;

    const double divisor = std::sqrt(nn * tt);
    const Vector u = s[5].cross(s[1]) + s[3].cross(s[4]);
    const Vector v = s[4].cross(s[1]) + s[3].cross(s[2]);
    value = normal.dot(c[1]) / divisor;
    gradient[0] = normal.dot(c[2]) / divisor - value * c[1].dot(c[2]) / tt;
    gradient[1] = u.dot(c[1]) / divisor - value * normal.dot(u) / nn;
    gradient[2] = v.dot(c[1]) / divisor - value * normal.dot(v) / nn;

    return std::isfinite(value) && std::isfinite(gradient[0]) && std::isfinite(gradient[1]) &&
        std::isfinite(gradient[2]);
}

bool contact_step(
    const NurbsCurve& curve,
    const NurbsSurface& surface,
    const Vector& parameters,
    double scale,
    Vector& step
) {

    Vector gradient;
    double value = 0.0;

    if (!contact_gradient(
        curve,
        surface,
        parameters,
        gradient,
        value
    ) ||
        std::abs(value) > 1e-4)
        return false;

    const std::vector<Vector> c = curve.evaluate(parameters[0], 1);
    const std::vector<Vector> s = surface.evaluate(parameters[1], parameters[2], 1);
    const Vector residual = c[0] - s[0];
    const std::pair<double, double> u = surface.domain(0);
    const std::pair<double, double> v = surface.domain(1);
    const Vector widths(
        curve.domain_end() - curve.domain_start(),
        u.second - u.first,
        v.second - v.first
    );
    const std::array<Vector, 3> columns = {c[1] * widths[0], s[2] * -widths[1], s[1] * -widths[2]};

    for (int i = 0; i < 3; ++i)
        gradient[i] *= widths[i];

    std::array<Vector, 3> matrix;
    Vector rhs;

    for (int i = 0; i < 3; ++i) {
        rhs[i] = columns[i].dot(residual) + scale * gradient[i] * value;

        for (int j = 0; j < 3; ++j)
            matrix[i][j] = columns[i].dot(columns[j]) + scale * gradient[i] * gradient[j];
    }

    if (!solve(matrix, rhs, step))
        return false;

    for (int i = 0; i < 3; ++i)
        step[i] *= widths[i];

    return std::isfinite(step[0]) && std::isfinite(step[1]) && std::isfinite(step[2]);
}

bool polish_contact(
    const NurbsCurve& curve,
    const NurbsSurface& surface,
    double tolerance,
    Hit& hit
) {

    Bounds a;
    Bounds b;

    if (!bounds(curve, a) || !bounds(surface, b))
        return false;

    const double length = std::max(a.lo.distance(a.hi), b.lo.distance(b.hi));
    const std::array<std::pair<double, double>, 3> domains =
        {curve.domain(), surface.domain(0), surface.domain(1)};
    Vector parameters(hit.t, hit.u, hit.v);

    for (int iteration = 0; iteration < 24; ++iteration) {
        Vector step;

        if (!contact_step(
            curve,
            surface,
            parameters,
            length * length,
            step
        ))
            break;

        Vector next;

        for (int d = 0; d < 3; ++d)
            next[d] = std::clamp(parameters[d] - step[d], domains[d].first, domains[d].second);

        if (next[0] == parameters[0] && next[1] == parameters[1] && next[2] == parameters[2])
            break;

        parameters = next;
    }

    Vector gradient;
    double value = 0.0;

    if (!contact_gradient(
        curve,
        surface,
        parameters,
        gradient,
        value
    ) ||
        std::abs(value) > 1e-9)
        return false;

    const Point point = curve.point_at(parameters[0]);
    const double gap = point.distance(surface.point_at(parameters[1], parameters[2]));
    const double error = std::min(tolerance * 0.25, (a.roundoff + b.roundoff) * 4.0);

    if (!finite(point) || !std::isfinite(gap) || gap > error)
        return false;

    hit = {point, parameters[0], parameters[1], parameters[2], true};

    return true;
}

bool same_surface_parameters(
    const NurbsSurface& surface,
    const Hit& a,
    const Hit& b,
    double tolerance
) {

    const std::vector<Vector> derivatives = surface.evaluate(a.u, a.v, 1);
    const std::array<double, 2> differences = {std::abs(a.u - b.u), std::abs(a.v - b.v)};

    for (int d = 0; d < 2; ++d) {
        const std::pair<double, double> domain = surface.domain(d);
        const double speed = derivatives[2 - d].magnitude();
        const double range = domain.second - domain.first;
        const double size = std::max(std::abs(domain.first), std::abs(domain.second));
        const double error = 64.0 * std::numeric_limits<double>::epsilon() * size;

        if (differences[d] > error + (speed > 0.0 ? tolerance / speed : range * 1e-12))
            return false;
    }

    return true;
}

void append_hit(
    Result& result,
    const NurbsCurve& curve,
    const NurbsSurface& surface,
    const Hit& hit,
    double tolerance
) {

    const double speed = curve.evaluate(hit.t, 1)[1].magnitude();
    const double range = curve.domain_end() - curve.domain_start();
    const double error = 64.0 * std::numeric_limits<double>::epsilon() *
        std::max(std::abs(hit.t), range);
    const double parameter_tolerance = error + (speed > 0.0 ? tolerance / speed : 0.0);

    for (Hit& previous : result.points)
        if (std::abs(previous.t - hit.t) <= parameter_tolerance &&
            previous.point.distance(hit.point) <= tolerance &&
            same_surface_parameters(
                surface,
                previous,
                hit,
                tolerance
            )) {
            previous.tangent = previous.tangent || hit.tangent;

            return;
        }

    result.points.push_back(hit);
}

bool subdivide(const Part& part, int direction, std::vector<Part>& work) {

    if (direction == 0) {
        NurbsCurve left;
        NurbsCurve right;
        const double middle = std::midpoint(part.curve.domain_start(), part.curve.domain_end());

        if (!part.curve.split(middle, left, right))
            return false;

        work.push_back({std::move(right), part.surface, part.depth + 1});
        work.push_back({std::move(left), part.surface, part.depth + 1});
    } else {
        const std::pair<double, double> domain = part.surface.domain(direction - 1);
        const double middle = std::midpoint(domain.first, domain.second);
        std::pair<NurbsSurface, NurbsSurface> halves = part.surface.split(direction - 1, middle);

        if (!halves.first.is_valid() || !halves.second.is_valid())
            return false;

        work.push_back({part.curve, std::move(halves.second), part.depth + 1});
        work.push_back({part.curve, std::move(halves.first), part.depth + 1});
    }

    return true;
}

/// Whether curve and surface controls lie within tolerance of a chord and a planar bilinear patch.
bool flat_part(const Part& part, double tolerance) {

    const Point a = part.curve.point_at_start();
    const Vector chord = part.curve.point_at_end() - a;
    const double length2 = chord.dot(chord);

    for (int i = 0; i < part.curve.cv_count(); ++i) {
        const Point p = part.curve.get_cv(i);
        const double t = length2 > 0.0 ? std::clamp((p - a).dot(chord) / length2, 0.0, 1.0) : 0.0;

        if (p.distance(a + chord * t) > tolerance)
            return false;
    }

    const int nu = part.surface.cv_count(0);
    const int nv = part.surface.cv_count(1);
    const Point p00 = part.surface.get_cv(0, 0);
    const Point p10 = part.surface.get_cv(nu - 1, 0);
    const Point p01 = part.surface.get_cv(0, nv - 1);
    const Point p11 = part.surface.get_cv(nu - 1, nv - 1);
    const Vector across = (p11 - p00).cross(p01 - p10);

    if (std::abs((p10 - p00).dot(across)) > tolerance * across.magnitude())
        return false;

    for (int i = 0; i < nu; ++i)
        for (int j = 0; j < nv; ++j) {
            const double s = nu > 1 ? static_cast<double>(i) / (nu - 1) : 0.0;
            const double t = nv > 1 ? static_cast<double>(j) / (nv - 1) : 0.0;
            const Point low = p00 + (p10 - p00) * s;
            const Point high = p01 + (p11 - p01) * s;

            if (part.surface.get_cv(i, j).distance(low + (high - low) * t) > tolerance)
                return false;
        }

    return true;
}

/// One cell of a surface between its knots.
struct Cell {
    std::array<size_t, 2> span; // Its spans in u and v, from one.
    Bounds box; // Box of its controls.
};

/// The cells of a surface between its knots, in u and then in v.
struct Cells : nurbs_memo::Kept {
    std::vector<Cell> cells; // The cells.
    std::vector<NurbsSurface> surfaces; // Their surfaces, empty where a memo had no room.
    bool cut = true; // Every cell could be cut.
};

/// The pieces of both inputs whose boxes meet the other input.
struct RootPieces {
    std::vector<NurbsCurve> curves; // Spans of the curve.
    std::vector<Bounds> boxes; // Their boxes.
    std::shared_ptr<const Cells> cells; // Cells of the surface, holding the ones below.
    std::vector<const Cell*> reached; // Cells the box of the curve reaches.
    std::vector<const NurbsSurface*> surfaces; // Their surfaces.
    std::vector<NurbsSurface> made; // Surfaces cut again, holding the ones above.
};

/// Cut a surface into its cells, false when one cannot be cut.
bool cut_cells(
    const NurbsSurface& surface,
    const std::vector<double>& us,
    const std::vector<double>& vs,
    Cells& made
) {

    for (size_t iu = 1; iu < us.size(); ++iu) {
        if (!(us[iu] > us[iu - 1]))
            continue;

        NurbsSurface su;

        if (us.size() > 2 && !surface.trimmed_bare(0, {us[iu - 1], us[iu]}, su))
            return false;

        const NurbsSurface& row = us.size() > 2 ? su : surface;

        for (size_t iv = 1; iv < vs.size(); ++iv) {
            if (!(vs[iv] > vs[iv - 1]))
                continue;

            NurbsSurface sv;

            if (vs.size() <= 2)
                sv = row.bare();
            else if (!row.trimmed_bare(1, {vs[iv - 1], vs[iv]}, sv))
                return false;

            Bounds box;

            if (!bounds(sv, box))
                return false;

            made.cells.push_back({{iu, iv}, box});
            made.surfaces.push_back(std::move(sv));
        }
    }

    return true;
}

/// The cells of a surface, made once while a memo lives as long as it has room.
std::shared_ptr<const Cells> cells_of(
    const NurbsSurface& surface,
    const std::vector<double>& us,
    const std::vector<double>& vs
) {

    nurbs_memo::Scope* const scope = nurbs_memo::Scope::active;
    std::string key;

    if (scope) {
        nurbs_memo::add(key, surface);
        const auto found = scope->cells.find(key);

        if (found != scope->cells.end())
            return std::static_pointer_cast<const Cells>(found->second);
    }

    const std::shared_ptr<Cells> made = std::make_shared<Cells>();
    made->cut = cut_cells(
        surface,
        us,
        vs,
        *made
    );

    if (!scope) {
        return made;
    }

    if (scope->cell_count + made->cells.size() <= size_t(1) << 15) {
        scope->cell_count += made->cells.size();
        scope->cells.emplace(std::move(key), made);
    } else if (scope->box_count + made->cells.size() <= size_t(1) << 18) {
        const std::shared_ptr<Cells> boxes = std::make_shared<Cells>();
        boxes->cells = made->cells;
        boxes->cut = made->cut;
        scope->box_count += boxes->cells.size();
        scope->cells.emplace(std::move(key), boxes);
    }

    return made;
}

/// Cut the reached cells of a surface out of it again, false when one cannot be cut.
bool cut_reached(
    const NurbsSurface& surface,
    const std::vector<double>& us,
    const std::vector<double>& vs,
    RootPieces& pieces
) {

    NurbsSurface row;
    size_t row_span = 0;

    for (const Cell* const cell : pieces.reached) {
        const size_t iu = cell->span[0];
        const size_t iv = cell->span[1];

        if (us.size() <= 2) {
            row = surface.bare();
        } else if (iu != row_span && !surface.trimmed_bare(0, {us[iu - 1], us[iu]}, row)) {
            return false;
        }

        row_span = iu;
        NurbsSurface piece;

        if (vs.size() <= 2) {
            piece = row.bare();
        } else if (!row.trimmed_bare(1, {vs[iv - 1], vs[iv]}, piece)) {
            return false;
        }

        pieces.made.push_back(std::move(piece));
    }

    return true;
}

/// Find the cells the box of the curve reaches, false when one cannot be cut again.
bool reach_cells(
    const NurbsSurface& surface,
    const std::vector<double>& us,
    const std::vector<double>& vs,
    const Bounds& curve,
    RootPieces& pieces
) {

    const Cells& all = *pieces.cells;
    const bool kept = !all.surfaces.empty();

    for (size_t i = 0; i < all.cells.size(); ++i) {
        if (separated(curve, all.cells[i].box)) {
            continue;
        }

        pieces.reached.push_back(&all.cells[i]);

        if (kept) {
            pieces.surfaces.push_back(&all.surfaces[i]);
        }
    }

    if (kept) {
        return true;
    }

    if (!cut_reached(
        surface,
        us,
        vs,
        pieces
    )) {
        return false;
    }

    for (const NurbsSurface& piece : pieces.made) {
        pieces.surfaces.push_back(&piece);
    }

    return true;
}

/// Cut out the spans whose boxes meet the box of the surface, false when one cannot be cut.
bool reaching_spans(
    const NurbsCurve& curve,
    const std::vector<double>& spans,
    const Bounds& surface,
    RootPieces& pieces
) {

    for (size_t i = 1; i < spans.size(); ++i) {
        if (!(spans[i] > spans[i - 1]))
            continue;

        NurbsCurve piece;
        Bounds box;

        if (!cut_piece(
            curve,
            spans[i - 1],
            spans[i],
            piece
        ) ||
            !bounds(piece, box))
            return false;

        if (separated(box, surface))
            continue;

        pieces.curves.push_back(std::move(piece));
        pieces.boxes.push_back(box);
    }

    return true;
}

/// Pair the spans of the curve with the cells of the surface whose boxes meet, last pair first.
void reaching_pairs(const RootPieces& pieces, std::vector<Part>& work) {

    std::vector<FlatBvh::Item> items;
    double roundoff = 0.0;

    for (size_t i = 0; i < pieces.reached.size(); ++i) {
        const Bounds& box = pieces.reached[i]->box;
        roundoff = std::max(roundoff, box.roundoff);
        items.push_back({
            {box.lo[0], box.lo[1], box.lo[2]},
            {box.hi[0], box.hi[1], box.hi[2]},
            static_cast<int>(i)
        });
    }

    FlatBvh bvh;
    bvh.build(std::move(items));
    std::vector<int> hits;

    for (size_t i = pieces.curves.size(); i-- > 0;) {
        const Bounds& box = pieces.boxes[i];
        hits.clear();
        bvh.query_box(
            {box.lo[0], box.lo[1], box.lo[2]},
            {box.hi[0], box.hi[1], box.hi[2]},
            box.roundoff + roundoff,
            [&hits](int index) {
                hits.push_back(index);
            }
        );
        std::sort(hits.rbegin(), hits.rend());

        for (const int index : hits)
            if (!separated(box, pieces.reached[index]->box))
                work.push_back({pieces.curves[i], *pieces.surfaces[index], 0});
    }
}

/// Pair the spans and cells of the inputs, false to start from the whole inputs.
bool root_parts(
    const NurbsCurve& curve,
    const NurbsSurface& surface,
    const Bounds& curve_box,
    const Bounds& surface_box,
    std::vector<Part>& work
) {

    const std::vector<double> cs = curve.get_span_vector();
    const std::vector<double> us = surface.get_span_vector(0);
    const std::vector<double> vs = surface.get_span_vector(1);

    if (cs.size() < 2 || us.size() < 2 || vs.size() < 2)
        return false;

    if ((cs.size() - 1) * (us.size() - 1) * (vs.size() - 1) <= 4)
        return false;

    RootPieces pieces;

    if (!reaching_spans(
        curve,
        cs,
        surface_box,
        pieces
    ))
        return false;

    if (pieces.curves.empty())
        return true;

    pieces.cells = cells_of(surface, us, vs);

    if (!pieces.cells->cut)
        return false;

    if (!reach_cells(
        surface,
        us,
        vs,
        curve_box,
        pieces
    )) {
        return false;
    }

    reaching_pairs(pieces, work);

    return true;
}

/// Refine a hit on the whole inputs and add it, false when neither a root nor a contact is found.
bool add_refined(
    Result& result,
    const NurbsCurve& curve,
    const NurbsSurface& surface,
    double precision,
    double tolerance,
    bool local,
    Hit& hit
) {

    const bool refined = local &&
        refine(
            curve,
            surface,
            precision,
            hit,
            true
        );
    const bool contact = polish_contact(
        curve,
        surface,
        precision,
        hit
    );

    if (!refined && !contact)
        return false;

    append_hit(
        result,
        curve,
        surface,
        hit,
        tolerance
    );

    return true;
}

/// Direction to halve a part in: the curve, u or v, whichever is longest.
int longest_direction(
    double curve_size,
    double surface_size,
    const Bounds& curve,
    const Bounds& surface
) {

    const double widest = std::max({surface_size, surface.width[0], surface.width[1]});

    if (std::max(curve_size, curve.width[0]) > widest)
        return 0;

    return surface.width[0] >= surface.width[1] ? 1 : 2;
}

/// Intersect by halving both inputs until their pieces are small or flat.
void intersect_general(
    Result& result,
    const NurbsCurve& curve,
    const NurbsSurface& surface,
    double tolerance
) {

    Bounds curve_box;
    Bounds surface_box;

    if (!bounds(curve, curve_box) || !bounds(surface, surface_box)) {
        fail(result, "Invalid curve/surface root bounds");

        return;
    }

    const double precision = std::min(
        tolerance,
        (curve_box.roundoff + surface_box.roundoff) * 32.0
    );
    std::vector<Part> work;

    if (!root_parts(
        curve,
        surface,
        curve_box,
        surface_box,
        work
    ))
        work.push_back({curve, surface.bare(), 0});

    const size_t work_limit = std::min<size_t>(
        1500000,
        std::max<size_t>(200000, 32000 * work.size())
    );

    for (size_t iteration = 0; !work.empty() && iteration < work_limit; ++iteration) {
        const Part part = std::move(work.back());
        work.pop_back();
        Bounds a;
        Bounds b;

        if (!bounds(part.curve, a) || !bounds(part.surface, b)) {
            fail(result, "Invalid rational control hull during curve/surface subdivision");

            return;
        }

        if (separated(a, b) || separated_hulls(part, (a.roundoff + b.roundoff) * 4.0))
            continue;

        const double curve_size = a.lo.distance(a.hi);
        const double surface_size = b.lo.distance(b.hi);
        const bool small = std::max(curve_size, surface_size) <= tolerance * 0.125;

        if (small || flat_part(part, tolerance * 0.125)) {
            Hit hit{};
            const bool local = refine(
                part.curve,
                part.surface,
                tolerance,
                hit,
                false
            );

            if (small && !local) {
                fail(result, "Unresolved local curve/surface root enclosure");
                continue;
            }

            if (!local) {
                const std::pair<double, double> u = part.surface.domain(0);
                const std::pair<double, double> v = part.surface.domain(1);
                hit.t = std::midpoint(part.curve.domain_start(), part.curve.domain_end());
                hit.u = std::midpoint(u.first, u.second);
                hit.v = std::midpoint(v.first, v.second);
            }

            if (!add_refined(
                result,
                curve,
                surface,
                precision,
                tolerance,
                local,
                hit
            ) &&
                local)
                fail(result, "Unresolved curve/surface root enclosure");

            continue;
        }

        if (part.depth >= 160) {
            fail(result, "Curve/surface subdivision depth exceeded");

            return;
        }

        if (!subdivide(
            part,
            longest_direction(
                curve_size,
                surface_size,
                a,
                b
            ),
            work
        )) {
            fail(result, "Curve/surface subdivision failed");

            return;
        }

        if (result.points.size() > 1024) {
            fail(result, "Unresolved curve/surface coincidence or excessive root count");

            return;
        }
    }

    if (!work.empty())
        fail(result, "Curve/surface subdivision work limit exceeded");
}

/// A recognised surface laid out once per thread.
struct Recognised {
    std::string key; // Memo key of the surface and tolerance.
    NurbsSurface surface; // Copy the form is laid out on.
    std::optional<surface_ray::Form> form; // Its form, or nothing when none fits.
};

/// The form of a sphere, cylinder, cone or torus, null for any other surface.
const surface_ray::Form* surface_form(const NurbsSurface& surface, double tolerance) {

    thread_local std::vector<std::unique_ptr<Recognised>> known;
    std::string key;
    nurbs_memo::add(key, surface);
    nurbs_memo::add(key, &tolerance, 1);

    for (const std::unique_ptr<Recognised>& entry : known)
        if (entry->key == key)
            return entry->form ? &*entry->form : nullptr;

    if (known.size() == 16)
        known.erase(known.begin());

    known.push_back(
        std::make_unique<Recognised>(Recognised{std::move(key), surface.bare(), std::nullopt})
    );
    Recognised& entry = *known.back();
    const nurbs_implicit::Implicit f = nurbs_implicit::recognize(entry.surface, tolerance);

    if (f.kind >= 2 && f.kind <= 5)
        entry.form.emplace(entry.surface, f);

    if (entry.form && !(entry.form->band <= entry.form->gauge * tolerance))
        entry.form.reset();

    return entry.form ? &*entry.form : nullptr;
}

/// A curve searched for hits on a recognised surface.
struct FormSearch {
    const NurbsCurve& curve; // Curve.
    const NurbsSurface& surface; // Surface.
    const surface_ray::Form& form; // Form of the surface.
    double tolerance; // Largest distance of a hit.
    double precision; // Distance a hit is refined to.
    double band; // Largest size of the form near the surface.
    Result found; // Hits so far.
};

/// The form along a stretch of one curve span.
struct FormPiece {
    nurbs_implicit::Bernstein g; // Polynomial of the form.
    double lo; // Start in the span as a fraction.
    double hi; // End in the span as a fraction.
    int depth; // Halvings so far.
};

/// The stretch of a curve about one zero of the form.
struct FormStretch {
    std::array<double, 6> box; // Box widened by twice the tolerance.
    std::array<double, 3> middle; // Middle of the box.
    double size; // Longest side of the box.
    double t; // Parameter on the curve.
};

/// A piece of a surface patch to be proved off a stretch.
struct FormCell {
    std::array<nurbs_implicit::Bernstein, 4> h; // Homogeneous polynomials.
    std::array<double, 4> box; // Range in the patch as fractions u0, u1, v0, v1.
    int i; // Index of the patch in u.
    int j; // Index of the patch in v.
    int depth; // Halvings so far.
};

/// Bound of the form within twice the tolerance of the surface, from its slope near the curve.
double form_band(const NurbsCurve& curve, const surface_ray::Form& form, double tolerance) {

    const nurbs_implicit::Implicit& f = form.implicit;
    double reach = 0.0;

    for (int i = 0; i < curve.cv_count(); ++i) {
        const Point p = curve.get_cv(i);
        reach = std::max(
            reach,
            std::hypot(p[0] - f.point[0], p[1] - f.point[1], p[2] - f.point[2])
        );
    }

    reach += 2.0 * tolerance;
    double slope = 2.0 * reach;

    if (f.kind == 4)
        slope = 4.0 * reach;

    if (f.kind == 5) {
        const double square = reach * reach + f.radius * f.radius + f.minor * f.minor;
        slope = 4.0 * square * reach + 8.0 * f.radius * f.radius * reach;
    }

    return (form.band + slope * 2.0 * tolerance) * (1.0 + 1e-6);
}

/// Homogeneous polynomials of a curve span with the error of their coefficients.
std::array<nurbs_implicit::Bernstein, 4> span_polynomials(
    const std::vector<nurbs_interval::Homogeneous>& controls,
    int degree
) {

    const double infinity = std::numeric_limits<double>::infinity();
    std::array<nurbs_implicit::Bernstein, 4> h;

    for (int d = 0; d < 4; ++d) {
        h[d] = nurbs_implicit::Bernstein(degree, 0);

        for (size_t i = 0; i < controls.size(); ++i) {
            const nurbs_interval::Interval& control = controls[i][d];
            const double middle = std::midpoint(control.lo, control.hi);
            const double error = std::max(control.hi - middle, middle - control.lo);
            h[d].c[i] = middle;
            h[d].error = std::max(h[d].error, std::nextafter(error, infinity));
        }
    }

    return h;
}

bool boxes_meet(const std::array<double, 6>& a, const std::array<double, 6>& b) {

    for (int d = 0; d < 3; ++d)
        if (b[d] > a[d + 3] || a[d] > b[d + 3])
            return false;

    return true;
}

/// Whether one of the charts holds the whole parameter rectangle.
bool charted(const std::vector<std::array<double, 4>>& charts, const std::array<double, 4>& r) {

    for (const std::array<double, 4>& c : charts)
        if (c[0] <= r[0] && r[1] <= c[1] && c[2] <= r[2] && r[3] <= c[3])
            return true;

    return false;
}

/// Parameter rectangle about a hit, a sixteenth of its cell to either side.
std::array<double, 4> chart_about(const nurbs_implicit::Patches& patches, const Hit& hit) {

    std::array<double, 4> chart;

    for (int d = 0; d < 2; ++d) {
        const std::vector<double>& knots = patches.spans[d];
        const double at = d ? hit.v : hit.u;
        const int above = static_cast<int>(
            std::upper_bound(knots.begin(), knots.end(), at) - knots.begin()
        );
        const int cell = std::clamp(above - 1, 0, patches.count(d) - 1);
        const double width = (knots[cell + 1] - knots[cell]) * 0.0625;
        chart[2 * d] = std::max(knots.front(), at - width);
        chart[2 * d + 1] = std::min(knots.back(), at + width);
    }

    return chart;
}

/// Outward parameter rectangle of a cell.
std::array<double, 4> cell_rectangle(const nurbs_implicit::Patches& patches, const FormCell& cell) {

    std::array<double, 4> rectangle;

    for (int d = 0; d < 2; ++d) {
        const int index = d ? cell.j : cell.i;
        const nurbs_interval::Interval start(patches.spans[d][index]);
        const nurbs_interval::Interval width = nurbs_interval::Interval(
            patches.spans[d][index + 1]
        ) -
            start;
        rectangle[2 * d] = (start + width * nurbs_interval::Interval(cell.box[2 * d])).lo;
        rectangle[2 * d + 1] = (start + width * nurbs_interval::Interval(cell.box[2 * d + 1])).hi;
    }

    return rectangle;
}

/// Find the hits of a stretch from the nearest points of its patches, with a chart about each.
bool stretch_hits(
    FormSearch& search,
    const FormStretch& stretch,
    std::vector<std::array<double, 4>>& charts
) {

    const nurbs_implicit::Patches& patches = search.form.patches;

    for (int i = 0; i < patches.count(0); ++i)
        for (int j = 0; j < patches.count(1); ++j) {
            std::array<double, 2> uv = patches.parameters(
                i,
                j,
                0.5,
                0.5
            );

            if (!boxes_meet(stretch.box, search.form.boxes[i * patches.count(1) + j]))
                continue;

            if (!nurbs_implicit::nearest(
                patches,
                stretch.middle,
                stretch.size,
                uv
            ))
                continue;

            if (charted(charts, {uv[0], uv[0], uv[1], uv[1]}))
                continue;

            Hit hit{{}, stretch.t, uv[0], uv[1], false};

            if (!add_refined(
                search.found,
                search.curve,
                search.surface,
                search.precision,
                search.tolerance,
                true,
                hit
            ))
                return false;

            charts.push_back(chart_about(patches, hit));
        }

    return true;
}

/// Prove every cell of the surface outside the charts off a stretch.
bool cells_cleared(
    const FormSearch& search,
    const FormStretch& stretch,
    const std::vector<std::array<double, 4>>& charts
) {

    const nurbs_implicit::Patches& patches = search.form.patches;
    std::vector<FormCell> cells;

    for (int i = 0; i < patches.count(0); ++i)
        for (int j = 0; j < patches.count(1); ++j)
            if (boxes_meet(stretch.box, search.form.boxes[i * patches.count(1) + j]))
                cells.push_back({*patches.at(i, j), {0.0, 1.0, 0.0, 1.0}, i, j, 0});

    for (size_t count = 0; !cells.empty(); ++count) {
        const FormCell cell = std::move(cells.back());
        cells.pop_back();

        if (charted(charts, cell_rectangle(patches, cell)))
            continue;

        if (cell.depth > 0 && !boxes_meet(stretch.box, nurbs_implicit::hull(cell.h)))
            continue;

        if (cell.depth >= 24 || count >= 512)
            return false;

        const int d = cell.depth % 2;
        const double middle = std::midpoint(cell.box[2 * d], cell.box[2 * d + 1]);
        FormCell low{{}, cell.box, cell.i, cell.j, cell.depth + 1};
        FormCell high = low;
        low.box[2 * d + 1] = middle;
        high.box[2 * d] = middle;

        for (int c = 0; c < 4; ++c)
            nurbs_implicit::halve(
                cell.h[c],
                d,
                low.h[c],
                high.h[c]
            );

        cells.push_back(std::move(high));
        cells.push_back(std::move(low));
    }

    return true;
}

/// The stretch of a monotone piece where its form is within the limit, false when not short.
bool zero_stretch(
    const FormSearch& search,
    const std::array<nurbs_implicit::Bernstein, 4>& h,
    const FormPiece& piece,
    double limit,
    const std::vector<double>& zeros,
    const std::array<double, 2>& span,
    FormStretch& stretch
) {

    double rise = std::numeric_limits<double>::infinity();

    for (int i = 0; i < piece.g.m; ++i)
        rise = std::min(rise, std::abs(piece.g.c[i + 1] - piece.g.c[i]) - 2.0 * piece.g.error);

    const double half = 4.0 * limit / (rise * piece.g.m * (1.0 - 1e-9));
    const double first = *std::min_element(zeros.begin(), zeros.end());
    const double last = *std::max_element(zeros.begin(), zeros.end());
    const double lo = std::lerp(piece.lo, piece.hi, std::max(0.0, first - half));
    const double hi = std::lerp(piece.lo, piece.hi, std::min(1.0, last + half));

    if (!(half > 0.0) || !std::isfinite(half) || !(lo < 1.0))
        return false;

    std::array<nurbs_implicit::Bernstein, 4> part;

    for (int d = 0; d < 4; ++d)
        part[d] = nurbs_implicit::part(
            h[d],
            0,
            lo,
            (hi - lo) / (1.0 - lo)
        );

    stretch.box = nurbs_implicit::hull(part);
    stretch.size = 16.0 * search.tolerance;

    for (int d = 0; d < 3; ++d) {
        stretch.box[d] -= 2.0 * search.tolerance;
        stretch.box[d + 3] += 2.0 * search.tolerance;
        const double middle = std::midpoint(stretch.box[d], stretch.box[d + 3]);
        stretch.middle[d] = search.form.patches.origin[d] + middle;
        stretch.size = std::max(stretch.size, stretch.box[d + 3] - stretch.box[d]);
    }

    const double at = std::lerp(piece.lo, piece.hi, std::midpoint(first, last));
    stretch.t = std::lerp(span[0], span[1], at);

    return true;
}

/// Find the hits of one curve span, false when a stretch, a hit or a cell stays undecided.
bool span_hits(FormSearch& search, const std::array<double, 2>& span, size_t& budget) {

    const std::array<double, 3>& origin = search.form.patches.origin;
    const nurbs_implicit::Implicit& f = search.form.implicit;
    const std::vector<nurbs_interval::Homogeneous> controls = nurbs_interval::curve_controls(
        search.curve,
        span,
        origin
    );

    if (controls.empty())
        return false;

    const std::array<nurbs_implicit::Bernstein, 4> h = span_polynomials(
        controls,
        search.curve.degree()
    );
    const double bound = search.band * std::pow(h[3].peak() + h[3].error, f.degree());
    std::vector<FormPiece> work = {{nurbs_implicit::compose(h, f, origin), 0.0, 1.0, 0}};

    while (!work.empty()) {
        if (budget-- == 0)
            return false;

        const FormPiece piece = std::move(work.back());
        work.pop_back();
        const double limit = piece.g.error + bound;
        const double low = *std::min_element(piece.g.c.begin(), piece.g.c.end());
        const double high = *std::max_element(piece.g.c.begin(), piece.g.c.end());

        if (low > limit || high < -limit)
            continue;

        if (!nurbs_implicit::monotone(piece.g, 0)) {
            if (piece.depth >= 48)
                return false;

            const double middle = std::midpoint(piece.lo, piece.hi);
            FormPiece first{{}, piece.lo, middle, piece.depth + 1};
            FormPiece second{{}, middle, piece.hi, piece.depth + 1};
            nurbs_implicit::halve(
                piece.g,
                0,
                first.g,
                second.g
            );
            work.push_back(std::move(second));
            work.push_back(std::move(first));
            continue;
        }

        std::vector<double> zeros;

        if (!nurbs_implicit::crossing(piece.g, limit, zeros))
            return false;

        if (zeros.empty())
            continue;

        FormStretch stretch;

        if (!zero_stretch(
            search,
            h,
            piece,
            limit,
            zeros,
            span,
            stretch
        ))
            return false;

        std::vector<std::array<double, 4>> charts;

        if (!stretch_hits(search, stretch, charts) || !cells_cleared(search, stretch, charts))
            return false;
    }

    return true;
}

/// Find the hits on a recognised surface, false to leave them to the general search.
bool implicit_hits(
    Result& result,
    const NurbsCurve& curve,
    const NurbsSurface& surface,
    double tolerance
) {

    const surface_ray::Form* form = surface_form(surface, tolerance);

    if (!form || form->implicit.degree() * curve.degree() > nurbs_implicit::degree_limit)
        return false;

    Bounds a;
    Bounds b;

    if (!bounds(curve, a) || !bounds(surface, b))
        return false;

    const double precision = std::min(tolerance, (a.roundoff + b.roundoff) * 32.0);
    const double band = form_band(curve, *form, tolerance);
    FormSearch search{curve, surface, *form, tolerance, precision, band, {}};
    const std::vector<double> spans = nurbsknot::span_vector(
        curve.order(),
        curve.cv_count(),
        curve.m_nurbsknot
    );
    size_t budget = 4096;

    for (size_t k = 1; k < spans.size(); ++k)
        if (!span_hits(search, {spans[k - 1], spans[k]}, budget))
            return false;

    result.points = std::move(search.found.points);

    return true;
}

/// Whether a domain is finite with a certainly positive width.
bool finite_parameter_span(const std::pair<double, double>& domain) {

    if (!std::isfinite(domain.first) || !std::isfinite(domain.second) ||
        !(domain.first < domain.second))
        return false;

    const nurbs_interval::Interval width = nurbs_interval::Interval(domain.second) -
        nurbs_interval::Interval(domain.first);

    return nurbs_interval::finite(width) && width.lo > 0;
}

/// Outward coordinate of a weighted control relative to origin, exact where the arithmetic is.
nurbs_interval::Interval centered_homogeneous_coordinate(
    double homogeneous,
    double weight,
    double origin
) {

    const double infinity = std::numeric_limits<double>::infinity();

    if (!std::isfinite(homogeneous) || !std::isfinite(weight) || !(weight > 0) ||
        !std::isfinite(origin))
        return {-infinity, infinity};

    const double cartesian = homogeneous / weight;
    double difference = 0.0;

    if (nurbs_coincidence::exact_products_equal(
        cartesian,
        weight,
        homogeneous,
        1
    )) {
        if (nurbs_coincidence::exact_difference(cartesian, origin, difference))
            return {difference};

        return nurbs_interval::Interval(cartesian) - nurbs_interval::Interval(origin);
    }

    const nurbs_interval::Interval product = nurbs_interval::Interval(weight) *
        nurbs_interval::Interval(origin);

    if (!nurbs_interval::finite(product))
        return {-infinity, infinity};

    const nurbs_interval::Interval numerator = nurbs_interval::Interval(homogeneous) - product;

    if (!nurbs_interval::finite(numerator))
        return {-infinity, infinity};

    return numerator / nurbs_interval::Interval(weight);
}

bool constant_linear_weight(const NurbsCurve& curve, double& weight) {

    if (curve.degree() != 1 || curve.cv_count() != 2 || !finite_parameter_span(curve.domain()))
        return false;

    weight = curve.weight(0);

    return std::isfinite(weight) && weight > 0 && curve.weight(1) == weight;
}

bool constant_bilinear_weight(const NurbsSurface& surface, double& weight) {

    if (surface.dimension() != 3 || surface.degree(0) != 1 || surface.degree(1) != 1 ||
        surface.cv_count(0) != 2 || surface.cv_count(1) != 2 ||
        !finite_parameter_span(surface.domain(0)) || !finite_parameter_span(surface.domain(1)))
        return false;

    weight = surface.weight(0, 0);

    if (!std::isfinite(weight) || !(weight > 0))
        return false;

    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j)
            if (surface.weight(i, j) != weight)
                return false;

    return true;
}

/// Outward fraction of a weighted parameter in a domain, false when it may lie outside.
bool polynomial_endpoint_fraction(
    double homogeneous,
    double weight,
    const std::pair<double, double>& domain,
    nurbs_interval::Interval& fraction
) {

    if (!std::isfinite(homogeneous) || !std::isfinite(weight) || !(weight > 0) ||
        !std::isfinite(domain.first) || !std::isfinite(domain.second))
        return false;

    if (nurbs_coincidence::exact_products_equal(
        domain.first,
        weight,
        homogeneous,
        1
    ))
        fraction = {0};
    else if (
        nurbs_coincidence::exact_products_equal(
            domain.second,
            weight,
            homogeneous,
            1
        )
    )
        fraction = {1};
    else {
        double exact_width = 0.0;
        nurbs_interval::Interval width;

        if (nurbs_coincidence::exact_difference(domain.second, domain.first, exact_width))
            width = nurbs_interval::Interval(exact_width);
        else
            width = nurbs_interval::Interval(domain.second) -
                nurbs_interval::Interval(domain.first);

        const nurbs_interval::Interval numerator = centered_homogeneous_coordinate(
            homogeneous,
            weight,
            domain.first
        );

        if (!nurbs_interval::finite(width) || !(width.lo > 0) || !nurbs_interval::finite(numerator))
            return false;

        fraction = numerator / width;
    }

    return nurbs_interval::finite(fraction) && fraction.lo >= 0 && fraction.hi <= 1;
}

/// Outward point of a bilinear patch, false when a step is not finite.
bool polynomial_bilinear_value(
    const std::array<std::array<nurbs_interval::Interval, 3>, 4>& controls,
    nurbs_interval::Interval u,
    nurbs_interval::Interval v,
    std::array<nurbs_interval::Interval, 3>& value
) {

    if (!nurbs_interval::finite(u) || !nurbs_interval::finite(v))
        return false;

    const nurbs_interval::Interval complement_u = nurbs_interval::Interval(1) - u;
    const nurbs_interval::Interval complement_v = nurbs_interval::Interval(1) - v;

    if (!nurbs_interval::finite(complement_u) || !nurbs_interval::finite(complement_v))
        return false;

    const std::array<nurbs_interval::Interval, 4>
        weights{complement_u * complement_v, u * complement_v, complement_u * v, u * v};

    for (int i = 0; i < 4; ++i) {
        if (!nurbs_interval::finite(weights[i]))
            return false;

        for (int d = 0; d < 3; ++d) {
            if (!nurbs_interval::finite(controls[i][d]))
                return false;

            const nurbs_interval::Interval term = weights[i] * controls[i][d];

            if (!nurbs_interval::finite(term))
                return false;

            value[d] = value[d] + term;

            if (!nurbs_interval::finite(value[d]))
                return false;
        }
    }

    return true;
}

/// Coordinate at the start, the middle or the end of the quadratic with these three controls.
nurbs_interval::Interval residual_control(
    int k,
    const nurbs_interval::Interval& start,
    const nurbs_interval::Interval& end,
    const std::array<nurbs_interval::Interval, 2>& inner
) {

    if (k == 0)
        return start;

    if (k == 2)
        return end;

    return inner[0] * nurbs_interval::Interval(0.5) + inner[1] * nurbs_interval::Interval(0.5);
}

/// Whether the quadratic between a line and a lifted line stays certainly within the tolerance.
bool polynomial_residual_ball(
    const std::array<std::array<nurbs_interval::Interval, 3>, 2>& world_controls,
    const std::array<std::array<nurbs_interval::Interval, 3>, 4>& lifted,
    double tolerance
) {

    const nurbs_interval::Interval allowed = nurbs_interval::Interval(tolerance) *
        nurbs_interval::Interval(tolerance);

    if (!nurbs_interval::finite(allowed) || allowed.lo < 0)
        return false;

    for (int k = 0; k < 3; ++k) {
        nurbs_interval::Interval squared;

        for (int d = 0; d < 3; ++d) {
            const nurbs_interval::Interval image = residual_control(
                k,
                lifted[0][d],
                lifted[3][d],
                {lifted[1][d], lifted[2][d]}
            );
            const nurbs_interval::Interval curve = residual_control(
                k,
                world_controls[0][d],
                world_controls[1][d],
                {world_controls[0][d], world_controls[1][d]}
            );

            if (!nurbs_interval::finite(image) || !nurbs_interval::finite(curve))
                return false;

            const nurbs_interval::Interval residual = image - curve;

            if (!nurbs_interval::finite(residual))
                return false;

            const double bound = nurbs_interval::magnitude(residual);
            const nurbs_interval::Interval term = nurbs_interval::Interval(bound) *
                nurbs_interval::Interval(bound);

            if (!nurbs_interval::finite(term))
                return false;

            squared = squared + term;

            if (!nurbs_interval::finite(squared))
                return false;
        }

        if (squared.hi > allowed.lo)
            return false;
    }

    return true;
}

/// Certify a line and its straight pcurve on an unweighted patch of four corners.
bool certified_linear_bilinear(
    const NurbsCurve& world,
    const NurbsCurve& pcurve,
    const NurbsSurface& surface,
    double tolerance
) {

    double world_weight = 0.0;
    double pcurve_weight = 0.0;
    double surface_weight = 0.0;

    if (world.dimension() != 3 || (pcurve.dimension() != 2 && pcurve.dimension() != 3) ||
        !constant_linear_weight(world, world_weight) ||
        !constant_linear_weight(pcurve, pcurve_weight) ||
        !constant_bilinear_weight(surface, surface_weight))
        return false;

    const Point origin = world.get_cv(0);

    if (!std::isfinite(origin[0]) || !std::isfinite(origin[1]) || !std::isfinite(origin[2]))
        return false;

    std::array<std::array<nurbs_interval::Interval, 3>, 2> world_controls;
    std::array<std::array<nurbs_interval::Interval, 2>, 2> endpoints;

    for (int i = 0; i < 2; ++i) {
        for (int d = 0; d < 3; ++d) {
            world_controls[i][d] = centered_homogeneous_coordinate(
                world.cv(i)[d],
                world_weight,
                origin[d]
            );

            if (!nurbs_interval::finite(world_controls[i][d]))
                return false;
        }

        for (int d = 0; d < 2; ++d)
            if (!polynomial_endpoint_fraction(
                pcurve.cv(i)[d],
                pcurve_weight,
                surface.domain(d),
                endpoints[i][d]
            ))
                return false;
    }

    std::array<std::array<nurbs_interval::Interval, 3>, 4> controls;

    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j)
            for (int d = 0; d < 3; ++d) {
                nurbs_interval::Interval& control = controls[i + 2 * j][d];
                control = centered_homogeneous_coordinate(
                    surface.cv(i, j)[d],
                    surface_weight,
                    origin[d]
                );

                if (!nurbs_interval::finite(control))
                    return false;
            }

    std::array<std::array<nurbs_interval::Interval, 3>, 4> lifted;

    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j)
            if (!polynomial_bilinear_value(
                controls,
                endpoints[i][0],
                endpoints[j][1],
                lifted[i + 2 * j]
            ))
                return false;

    return polynomial_residual_ball(world_controls, lifted, tolerance);
}

/// Clear the report of a certificate that matched.
void clear_report(std::string* diagnostic, ParameterFailure* failure) {

    if (diagnostic)
        diagnostic->clear();

    if (failure)
        *failure = {};
}

/// The answer, or a mismatch when an end of an unmatched pair is certified apart.
ParameterMatch endpoint_decision(const ParameterCheck& check, ParameterMatch match) {

    if (match == ParameterMatch::Matched)
        return match;

    const std::pair<double, double> at = check.curve.domain();
    const std::pair<double, double> uv_at = check.pcurve.domain();

    for (int end = 0; end < 2; ++end) {
        const double t = end ? at.second : at.first;
        const double uv_t = end ? uv_at.second : uv_at.first;

        if (!parameter_point_mismatch(
            check.curve,
            t,
            check.pcurve,
            uv_t,
            check.surface,
            check.tolerance
        ))
            continue;

        if (check.failure) {
            *check.failure = {};
            check.failure->kind = ParameterFailure::Kind::EndpointResidual;
            check.failure->has_interval = true;
            check.failure->has_point = true;
            check.failure->normalized_lo = end;
            check.failure->normalized_hi = end;
            check.failure->normalized_point = end;
        }

        if (check.diagnostic)
            *check.diagnostic = "Certified endpoint residual exceeds tolerance";

        return ParameterMatch::Mismatched;
    }

    return match;
}

/// Mark the span pairs the memo holds within the tolerance, true when it holds them all.
bool all_known(
    const std::unordered_map<std::string, double>& known,
    double tolerance,
    std::vector<SpanPair>& pairs
) {

    bool all = !pairs.empty();

    for (SpanPair& pair : pairs) {
        const auto found = known.find(pair.key);
        pair.known = found != known.end() && found->second <= tolerance;
        all = all && pair.known;
    }

    return all;
}

/// Certify the parts one after another, halving those the bound leaves open, until none is left.
ParameterMatch certify_parts(
    const ParameterCheck& check,
    std::vector<ParameterPart>& work,
    std::vector<SpanPair>& pairs
) {

    std::vector<RectanglePatch> patches;

    for (size_t iteration = 0; !work.empty() && iteration < 4096; ++iteration) {
        const ParameterPart part = std::move(work.back());
        work.pop_back();
        double reached = 0.0;
        const ParameterMatch match = parameter_match(
            check,
            part,
            reached,
            patches
        );

        if (match == ParameterMatch::Matched) {
            if (part.pair >= 0)
                pairs[part.pair].reached = std::max(pairs[part.pair].reached, reached);

            continue;
        }

        if (match == ParameterMatch::Mismatched)
            return match;

        if (part.depth >= 20 || !split_parameters(part, work)) {
            if (check.failure)
                check.failure->kind = ParameterFailure::Kind::RefinementLimit;

            return ParameterMatch::Unresolved;
        }
    }

    if (work.empty())
        return ParameterMatch::Matched;

    if (check.failure) {
        check.failure->kind = ParameterFailure::Kind::WorkLimit;
        check.failure->has_interval = true;
        check.failure->has_point = false;
        check.failure->normalized_lo = work.back().curve.domain_start();
        check.failure->normalized_hi = work.back().curve.domain_end();
    }

    return ParameterMatch::Unresolved;
}

/// Certify a pair over its common partition, reusing the spans the active memo already holds.
ParameterMatch partition_match(const ParameterCheck& check) {

    std::vector<SpanPair> pairs;
    std::unordered_map<std::string, double>* known = nullptr;
    const bool same_domain = check.curve.domain() == check.pcurve.domain();

    if (nurbs_memo::Scope::active && !parameter_diagnostics::active && same_domain) {
        std::string key;
        nurbs_memo::add(key, check.surface);
        known = &nurbs_memo::Scope::active->spans[key];
        pairs = span_pairs(check.curve, check.pcurve);

        if (all_known(*known, check.tolerance, pairs)) {
            if (check.diagnostic)
                check.diagnostic->clear();

            return ParameterMatch::Matched;
        }
    }

    std::vector<ParameterPart> work;

    if (check.diagnostic)
        *check.diagnostic = "Common parameter partition failed";

    if (!parameter_parts(check, work, pairs)) {
        if (check.failure)
            check.failure->kind = ParameterFailure::Kind::Partition;

        return ParameterMatch::Unresolved;
    }

    const ParameterMatch match = certify_parts(check, work, pairs);

    if (match != ParameterMatch::Matched)
        return match;

    clear_report(check.diagnostic, check.failure);

    for (const SpanPair& pair : pairs)
        if (pair.certified) {
            double& kept = known->emplace(pair.key, pair.reached).first->second;
            kept = std::min(kept, pair.reached);
        }

    return match;
}

/// Decide one pair in its own coordinates, setting coarse when only their rounding prevents it.
ParameterMatch same_parameter_impl(const ParameterCheck& check, bool& coarse) {

    coarse = false;

    if (check.failure)
        *check.failure = {};

    if (check.diagnostic)
        *check.diagnostic = "Input or coordinate-resolution validation failed";

    if (!std::isfinite(check.tolerance) || check.tolerance <= 0.0)
        return ParameterMatch::Unresolved;

    if (!check.curve.is_valid() || !check.pcurve.is_valid() || !check.surface.is_valid())
        return ParameterMatch::Unresolved;

    if (certified_linear_bilinear(
        check.curve,
        check.pcurve,
        check.surface,
        check.tolerance
    )) {
        clear_report(check.diagnostic, check.failure);

        return ParameterMatch::Matched;
    }

    Bounds a;
    Bounds b;
    Bounds uv;

    if (!bounds(check.curve, a) || !bounds(check.surface, b) || !bounds(check.pcurve, uv))
        return ParameterMatch::Unresolved;

    if (a.roundoff + b.roundoff > check.tolerance * 0.125) {
        coarse = true;

        return ParameterMatch::Unresolved;
    }

    return endpoint_decision(check, partition_match(check));
}

/// Move a control to a local origin, false unless every operation is exact.
bool exact_shift(double* cv, bool rational, const Point& origin) {

    const double weight = rational ? cv[3] : 1.0;

    if (!(weight > 0) || !std::isfinite(weight))
        return false;

    for (int d = 0; d < 3; ++d) {
        const double product = origin[d] * weight;
        double local = 0.0;

        if (!nurbs_coincidence::exact_products_equal(
            origin[d],
            weight,
            product,
            1.0
        ))
            return false;

        if (!nurbs_coincidence::exact_difference(cv[d], product, local))
            return false;

        cv[d] = local;
    }

    return true;
}

/// Move the curve and the surface to a common local origin, false unless every operation is exact.
bool exact_world_chart(NurbsCurve& world, NurbsSurface& surface) {

    if (world.dimension() != 3 || surface.dimension() != 3)
        return false;

    const Point origin = world.get_cv(0);

    if (!finite(origin))
        return false;

    for (int i = 0; i < world.cv_count(); ++i)
        if (!exact_shift(world.cv(i), world.is_rational(), origin))
            return false;

    for (int i = 0; i < surface.cv_count(0); ++i)
        for (int j = 0; j < surface.cv_count(1); ++j)
            if (!exact_shift(surface.cv(i, j), surface.is_rational(), origin))
                return false;

    return true;
}

/// Map the normalized place of a failure into the domains of both curves.
void map_failure(const NurbsCurve& curve, const NurbsCurve& pcurve, ParameterFailure& failure) {

    if (!failure.has_interval)
        return;

    const std::pair<double, double> at = curve.domain();
    const std::pair<double, double> uv_at = pcurve.domain();
    failure.curve_interval.first = std::lerp(at.first, at.second, failure.normalized_lo);
    failure.curve_interval.second = std::lerp(at.first, at.second, failure.normalized_hi);
    failure.pcurve_interval.first = std::lerp(uv_at.first, uv_at.second, failure.normalized_lo);
    failure.pcurve_interval.second = std::lerp(uv_at.first, uv_at.second, failure.normalized_hi);

    if (failure.has_point) {
        failure.curve_point = std::lerp(at.first, at.second, failure.normalized_point);
        failure.pcurve_point = std::lerp(uv_at.first, uv_at.second, failure.normalized_point);
    }
}

/// Decide one pair, once more about a local origin where its coordinates are too coarse.
ParameterMatch same_parameter_once(const ParameterCheck& check) {

    bool coarse = false;
    ParameterMatch match = same_parameter_impl(check, coarse);

    if (coarse) {
        NurbsCurve world = check.curve;
        NurbsSurface surface = check.surface.bare();

        if (exact_world_chart(world, surface)) {
            const ParameterCheck local{
                world,
                check.pcurve,
                surface,
                check.tolerance,
                check.diagnostic,
                check.failure
            };
            match = same_parameter_impl(local, coarse);
        }
    }

    if (check.failure)
        map_failure(check.curve, check.pcurve, *check.failure);

    return match;
}

bool unweighted_line(const NurbsCurve& curve) {
    return !curve.m_is_rat && curve.m_order == 2 && curve.m_cv_count == 2;
}

bool unweighted_corners(const NurbsSurface& surface) {
    return !surface.m_is_rat && surface.m_dim == 3 && surface.m_order[0] == 2 &&
        surface.m_order[1] == 2 && surface.m_cv_count[0] == 2 && surface.m_cv_count[1] == 2;
}

/// Coordinate of a bilinear patch from its corners c00, c01, c10 and c11.
double bilinear(const std::array<double, 4>& c, double s, double t) {
    return (1.0 - s) * ((1.0 - t) * c[0] + t * c[1]) + s * ((1.0 - t) * c[2] + t * c[3]);
}

/// Whether a line and its straight pcurve agree on a patch of four corners, with rounding added.
bool straight_on_patch(
    const NurbsCurve& world,
    const NurbsCurve& pcurve,
    const NurbsSurface& surface,
    double tolerance
) {

    if (!std::isfinite(tolerance) || tolerance <= 0.0)
        return false;

    if (!unweighted_line(world) || !unweighted_line(pcurve) || !unweighted_corners(surface))
        return false;

    if (world.m_dim != 3 || (pcurve.m_dim != 2 && pcurve.m_dim != 3))
        return false;

    if (!world.is_valid() || !pcurve.is_valid() || !surface.is_valid())
        return false;

    std::array<std::array<double, 2>, 2> fraction;

    for (int i = 0; i < 2; ++i)
        for (int d = 0; d < 2; ++d) {
            const double lo = surface.m_nurbsknot[d][0];
            fraction[i][d] = (pcurve.cv(i)[d] - lo) / (surface.m_nurbsknot[d][1] - lo);

            if (!(fraction[i][d] >= -1e-9 && fraction[i][d] <= 1.0 + 1e-9))
                return false;
        }

    std::array<double, 3> squared = {0.0, 0.0, 0.0};
    double magnitude = 0.0;

    for (int d = 0; d < 3; ++d) {
        const std::array<double, 4> corners =
            {surface.cv(0, 0)[d], surface.cv(0, 1)[d], surface.cv(1, 0)[d], surface.cv(1, 1)[d]};
        const double a = world.cv(0)[d];
        const double b = world.cv(1)[d];
        const double start = bilinear(corners, fraction[0][0], fraction[0][1]);
        const double end = bilinear(corners, fraction[1][0], fraction[1][1]);
        const double inner_first = bilinear(corners, fraction[1][0], fraction[0][1]);
        const double inner_second = bilinear(corners, fraction[0][0], fraction[1][1]);
        const double middle = 0.5 * (inner_first + inner_second) - 0.5 * (a + b);
        const std::array<double, 3> residual = {start - a, middle, end - b};

        for (int k = 0; k < 3; ++k)
            squared[k] += residual[k] * residual[k];

        for (const double corner : corners)
            magnitude = std::max(magnitude, std::abs(corner));

        magnitude = std::max({magnitude, std::abs(a), std::abs(b)});
    }

    const double distance = std::sqrt(std::max({squared[0], squared[1], squared[2]}));

    return distance + 128.0 * std::numeric_limits<double>::epsilon() * magnitude <= tolerance;
}

/// Bound how far a cut piece lies from its curve over a range, with the box of both.
bool deviation(
    const NurbsCurve& piece,
    const NurbsCurve& curve,
    const std::array<double, 2>& range,
    const std::array<double, 3>& origin,
    nurbs_interval::Interval& bound,
    std::array<nurbs_interval::Interval, 2>& box
) {

    const std::vector<nurbs_interval::Homogeneous> p = nurbs_interval::curve_controls(
        piece,
        range,
        origin
    );
    const std::vector<nurbs_interval::Homogeneous> c = nurbs_interval::curve_controls(
        curve,
        range,
        origin
    );

    if (p.empty() || p.size() != c.size())
        return false;

    double numerator = 0.0;
    double weight = 0.0;
    double size = 0.0;
    double least = std::numeric_limits<double>::infinity();

    for (size_t i = 0; i < p.size(); ++i) {
        if (!(p[i][3].lo > 0.0) || !(c[i][3].lo > 0.0))
            return false;

        nurbs_interval::Interval apart;
        nurbs_interval::Interval far;

        for (int d = 0; d < 3; ++d) {
            apart = apart + nurbs_interval::Interval(nurbs_interval::magnitude(p[i][d] - c[i][d]));
            far = far + nurbs_interval::Interval(nurbs_interval::magnitude(c[i][d]));
        }

        for (int d = 0; d < 2; ++d) {
            const nurbs_interval::Interval both = nurbs_interval::interval_hull(
                p[i][d] / p[i][3],
                c[i][d] / c[i][3]
            );
            const nurbs_interval::Interval at = both + nurbs_interval::Interval(origin[d]);
            box[d] = i == 0 ? at : nurbs_interval::interval_hull(box[d], at);
        }

        numerator = std::max(numerator, apart.hi);
        weight = std::max(weight, nurbs_interval::magnitude(p[i][3] - c[i][3]));
        size = std::max(size, (far / nurbs_interval::Interval(c[i][3].lo)).hi);
        least = std::min(least, p[i][3].lo);
    }

    const nurbs_interval::Interval moved = nurbs_interval::Interval(weight) *
        nurbs_interval::Interval(size);
    bound = (nurbs_interval::Interval(numerator) + moved) / nurbs_interval::Interval(least);

    return nurbs_interval::finite(bound) && nurbs_interval::finite(box[0]) &&
        nurbs_interval::finite(box[1]);
}

/// Bound how far the cut of a pcurve moves its lifted points over a range.
bool lifted_deviation(
    const NurbsCurve& piece_pcurve,
    const NurbsCurve& pcurve,
    const NurbsSurface& surface,
    const std::array<double, 2>& range,
    nurbs_interval::Interval& moved
) {

    nurbs_interval::Interval uv;
    std::array<nurbs_interval::Interval, 2> region;

    if (!deviation(
        piece_pcurve,
        pcurve,
        range,
        {0.0, 0.0, 0.0},
        uv,
        region
    ))
        return false;

    const std::array<double, 4> rectangle =
        {region[0].lo, region[0].hi, region[1].lo, region[1].hi};
    nurbs_interval::SurfaceBounds slope;

    if (!nurbs_interval::surface_bounds(
        surface,
        rectangle,
        {0.0, 0.0, 0.0},
        slope,
        true,
        true
    ))
        return false;

    nurbs_interval::Interval speed;

    for (int k = 0; k < 2; ++k)
        for (int d = 0; d < 3; ++d)
            speed = speed +
                nurbs_interval::Interval(nurbs_interval::magnitude(slope.derivative[k][d]));

    moved = speed * uv;

    return true;
}

}

ParameterMatch same_parameter(
    const NurbsCurve& curve,
    const NurbsCurve& pcurve,
    const NurbsSurface& surface,
    double tolerance,
    std::string* diagnostic,
    ParameterFailure* failure
) {

    if (straight_on_patch(
        curve,
        pcurve,
        surface,
        tolerance
    ) ||
        surface_section::on_flat_patch(
            curve,
            pcurve,
            surface,
            tolerance
        )) {
        clear_report(diagnostic, failure);

        return ParameterMatch::Matched;
    }

    const ParameterCheck check{curve, pcurve, surface, tolerance, diagnostic, failure};
    nurbs_memo::Scope* memo = nurbs_memo::Scope::active;

    if (!memo || parameter_diagnostics::active)
        return same_parameter_once(check);

    std::string key;
    nurbs_memo::add(key, curve);
    nurbs_memo::add(key, pcurve);
    nurbs_memo::add(key, surface);
    nurbs_memo::add(key, &tolerance, 1);

    if (memo->matched.contains(key)) {
        clear_report(diagnostic, failure);

        return ParameterMatch::Matched;
    }

    const ParameterMatch match = same_parameter_once(check);

    if (match == ParameterMatch::Matched)
        memo->matched.insert(std::move(key));

    return match;
}

void inherit(
    const NurbsCurve& piece,
    const NurbsCurve& piece_pcurve,
    const NurbsCurve& curve,
    const NurbsCurve& pcurve,
    const NurbsSurface& surface,
    double tolerance
) {

    nurbs_memo::Scope* memo = nurbs_memo::Scope::active;

    if (!memo || parameter_diagnostics::active)
        return;

    if (piece.domain() != piece_pcurve.domain() || curve.domain() != pcurve.domain())
        return;

    std::string surface_key;
    nurbs_memo::add(surface_key, surface);
    const auto spans = memo->spans.find(surface_key);

    if (spans == memo->spans.end())
        return;

    std::unordered_map<std::string, double>& known = spans->second;
    const std::vector<double> a = piece.get_span_vector();
    const std::vector<double> b = piece_pcurve.get_span_vector();

    for (const SpanPair& pair : span_pairs(piece, piece_pcurve)) {
        const double lo = std::max(a[pair.span - 1], b[pair.pcurve_span - 1]);
        const double hi = std::min(a[pair.span], b[pair.pcurve_span]);
        const double middle = std::midpoint(lo, hi);

        if (known.contains(pair.key) ||
            !(middle > curve.domain_start() && middle < curve.domain_end()))
            continue;

        std::string world_key;
        std::string uv_key;
        nurbs_memo::add_span(world_key, curve, middle);
        nurbs_memo::add_span(uv_key, pcurve, middle);
        const auto whole = known.find(world_key + uv_key);

        if (whole == known.end())
            continue;

        std::string piece_world_key;
        std::string piece_uv_key;
        nurbs_memo::add_span(piece_world_key, piece, middle);
        nurbs_memo::add_span(piece_uv_key, piece_pcurve, middle);
        const Point start = piece.get_cv(0);
        const std::array<double, 3> origin = {start[0], start[1], start[2]};
        nurbs_interval::Interval world;
        nurbs_interval::Interval lifted;
        std::array<nurbs_interval::Interval, 2> box;

        if (piece_world_key != world_key &&
            !deviation(
                piece,
                curve,
                {lo, hi},
                origin,
                world,
                box
            ))
            continue;

        if (piece_uv_key != uv_key &&
            !lifted_deviation(
                piece_pcurve,
                pcurve,
                surface,
                {lo, hi},
                lifted
            ))
            continue;

        const nurbs_interval::Interval reached = nurbs_interval::Interval(whole->second) + world +
            lifted;

        if (nurbs_interval::finite(reached) && reached.hi <= tolerance)
            known.emplace(pair.key, reached.hi);
    }
}

namespace {

bool hit_before(const Hit& a, const Hit& b) {
    return a.t < b.t;
}

bool same_hit(const Hit& a, const Hit& b) {
    return a.t == b.t && a.u == b.u && a.v == b.v;
}

/// Intersect with a surface that is no affine patch: overlaps first, then isolated hits.
void intersect_curved(
    Result& result,
    const NurbsCurve& curve,
    const NurbsSurface& surface,
    double error,
    double tolerance
) {

    if (iso_overlap(
        result,
        curve,
        surface,
        error,
        tolerance
    ) ||
        graph_overlap(
            result,
            curve,
            surface,
            error,
            tolerance
        ))
        return;

    if (unresolved_overlap(curve, surface, error)) {
        fail(result, "On-surface overlap needs a certified parameter mapping");

        return;
    }

    if (!implicit_hits(
        result,
        curve,
        surface,
        tolerance
    ))
        intersect_general(
            result,
            curve,
            surface,
            tolerance
        );
}

}

Result intersect(const NurbsCurve& curve, const NurbsSurface& surface, double tolerance) {

    if (!std::isfinite(tolerance) || tolerance <= 0.0 || !curve.is_valid() || !surface.is_valid())
        throw std::invalid_argument(
            "Curve/surface intersection requires valid geometry and a finite positive tolerance"
        );

    Result result;
    Bounds a;
    Bounds b;

    if (!bounds(curve, a) || !bounds(surface, b)) {
        fail(
            result,
            "Curve/surface intersection requires finite control points and positive finite weights"
        );

        return result;
    }

    const double error = std::max(a.roundoff + b.roundoff, std::numeric_limits<double>::min());

    if (error > tolerance * 0.25) {
        fail(result, "Curve/surface tolerance is below floating-point resolution");

        return result;
    }

    if (separated(a, b))
        return result;

    if (a.lo.distance(a.hi) <= error || !regular_hull(surface, error)) {
        fail(result, "Degenerate curve or surface requires a lower-dimensional intersection");

        return result;
    }

    AffinePatch patch;

    if (affine_patch(surface, error, patch))
        intersect_planar(
            result,
            curve,
            surface,
            patch,
            error,
            tolerance
        );
    else
        intersect_curved(
            result,
            curve,
            surface,
            error,
            tolerance
        );

    std::sort(result.points.begin(), result.points.end(), hit_before);
    result.points.erase(
        std::unique(result.points.begin(), result.points.end(), same_hit),
        result.points.end()
    );

    return result;
}

}
