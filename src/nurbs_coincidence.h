#pragma once

#include "nurbssurface.h"
#include "nurbscurve.h"
#include "nurbs_interval.h"
#include <algorithm>
#include <array>
#include <limits>
#include <vector>
#include <cmath>

namespace laika_cpp::nurbs_coincidence {

// ═══════════════════════════════════════════════════════════════════════════
// Exact arithmetic
// ═══════════════════════════════════════════════════════════════════════════

/// Return whether a b equals c d exactly.
inline bool exact_products_equal(
    double a,
    double b,
    double c,
    double d
) {

    if (!std::isfinite(a) || !std::isfinite(b) || !std::isfinite(c) || !std::isfinite(d))
        return false;

    if (a == 0 || b == 0 || c == 0 || d == 0)
        return (a == 0 || b == 0) && (c == 0 || d == 0);

    int ea;
    int eb;
    int ec;
    int ed;
    const double ma = std::frexp(a, &ea);
    const double mb = std::frexp(b, &eb);
    const double mc = std::frexp(c, &ec);
    const double md = std::frexp(d, &ed);
    const int left = ea + eb;
    const int right = ec + ed;
    const int exponent = std::max(left, right);

    if (std::abs(left - right) > 2)
        return false;

    const double first = ma * mb;
    const double second = mc * md;
    const double first_error = std::fma(ma, mb, -first);
    const double second_error = std::fma(mc, md, -second);

    return std::ldexp(first, left - exponent) == std::ldexp(second, right - exponent) &&
        std::ldexp(first_error, left - exponent) == std::ldexp(second_error, right - exponent);
}

/// Subtract b from a; false when the difference is rounded.
inline bool exact_difference(double a, double b, double& difference) {

    difference = a - b;
    const double part = a - difference;
    const double error = (a - (difference + part)) + (part - b);

    return std::isfinite(difference) && error == 0;
}

/// Return whether a weight is finite and positive.
inline bool positive_weight(double weight) {
    return weight > 0 && std::isfinite(weight);
}

// ═══════════════════════════════════════════════════════════════════════════
// Shared bases
// ═══════════════════════════════════════════════════════════════════════════

/// Return whether controls lie within tolerance and weights are proportional in one shared basis.
inline bool same_controls(const NurbsSurface& a, const NurbsSurface& b, double tolerance) {

    const double wa = a.weight(0, 0);
    const double wb = b.weight(0, 0);

    if (!(wa > 0.0) || !(wb > 0.0))
        return false;

    for (int i = 0; i < a.cv_count(0); ++i)
        for (int j = 0; j < a.cv_count(1); ++j) {
            const double x = a.weight(i, j);
            const double y = b.weight(i, j);
            const double gap = a.get_cv(i, j).distance(b.get_cv(i, j));

            if (!(x > 0) || !(y > 0) ||
                !exact_products_equal(
                    x,
                    wb,
                    y,
                    wa
                ))
                return false;

            if (!std::isfinite(gap) || gap > tolerance * 0.25)
                return false;
        }

    return true;
}

/// Return whether two surfaces have the same degrees and control counts.
inline bool same_shape(const NurbsSurface& a, const NurbsSurface& b) {

    for (int d = 0; d < 2; ++d)
        if (a.degree(d) != b.degree(d) || a.cv_count(d) != b.cv_count(d))
            return false;

    return true;
}

/// Bound same-parameter surface separation using one positive rational basis and control points.
inline bool same_parameters(const NurbsSurface& a, const NurbsSurface& b, double tolerance) {

    if (!same_shape(a, b) || a.m_nurbsknot[0] != b.m_nurbsknot[0] ||
        a.m_nurbsknot[1] != b.m_nurbsknot[1])
        return false;

    return same_controls(a, b, tolerance);
}

/// Prove a constant image on the WHOLE valid curve, without a length tolerance.
inline bool curve_constant_image(const NurbsCurve& curve) {

    if (!curve.is_valid() || curve.dimension() < 1 || curve.dimension() > 3)
        return false;

    if (!(curve.domain_start() < curve.domain_end()) || !positive_weight(curve.weight(0)))
        return false;

    const double first_weight = curve.weight(0);
    const double* first = curve.cv(0);

    for (int i = 0; i < curve.cv_count(); ++i) {
        const double weight = curve.weight(i);

        if (!positive_weight(weight))
            return false;

        for (int d = 0; d < curve.dimension(); ++d)
            if (!exact_products_equal(
                curve.cv(i)[d],
                first_weight,
                first[d],
                weight
            ))
                return false;
    }

    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
// Parameter maps
// ═══════════════════════════════════════════════════════════════════════════

/// Affine map between the parameters of two surfaces, axis by axis.
struct ParameterMap {
    int axis[2] = {0, 1}; // Source parameter of each target parameter.
    double scale[2] = {1, 1}; // Factor of each target parameter.
    double offset[2] = {0, 0}; // Offset of each target parameter.

    /// Return the mapped parameters.
    Point apply(const Point& uv) const {
        return {scale[0] * uv[axis[0]] + offset[0], scale[1] * uv[axis[1]] + offset[1], 0};
    }
};

/// Return whether x lies between a0 and a1 exactly where y lies between b0 and b1.
inline bool affine_knot(
    double x,
    double a0,
    double a1,
    double y,
    double b0,
    double b1
) {

    double dx;
    double da;
    double dy;
    double db;

    if (!exact_difference(x, a0, dx) || !exact_difference(a1, a0, da) ||
        !exact_difference(y, b0, dy) || !exact_difference(b1, b0, db))
        return false;

    if (dx == 0 || dy == 0)
        return dx == 0 && dy == 0;

    return exact_products_equal(
        dx,
        db,
        dy,
        da
    );
}

/// Return the direction of b that a direction of a runs along in a variant.
inline int target_direction(int variant, int direction) {

    if (variant & 4)
        return 1 - direction;

    return direction;
}

/// Return the domain of b along a direction of a, from its end where the variant reverses it.
inline std::pair<double, double> target_domain(const NurbsSurface& b, int variant, int direction) {

    const std::pair<double, double> domain = b.domain(target_direction(variant, direction));

    if (variant & (1 << direction))
        return {domain.second, domain.first};

    return domain;
}

/// Return whether the knots of a are those of b, transposed and reversed as the variant says.
inline bool mapped_knots(const NurbsSurface& a, const NurbsSurface& b, int variant) {

    for (int d = 0; d < 2; ++d) {
        const int target = target_direction(variant, d);
        const std::vector<double>& source_knots = a.m_nurbsknot[d];
        const std::vector<double>& target_knots = b.m_nurbsknot[target];
        const size_t count = source_knots.size();

        if (a.degree(d) != b.degree(target) || a.cv_count(d) != b.cv_count(target) ||
            count != target_knots.size())
            return false;

        const std::pair<double, double> from = a.domain(d);
        const std::pair<double, double> to = target_domain(b, variant, d);

        for (size_t i = 0; i < count; ++i) {
            size_t j = i;

            if (variant & (1 << d))
                j = count - 1 - i;

            if (!affine_knot(
                source_knots[i],
                from.first,
                from.second,
                target_knots[j],
                to.first,
                to.second
            ))
                return false;
        }
    }

    return true;
}

/// Return whether the controls of a candidate of the same shape bound its separation from a.
inline bool mapped_basis(const NurbsSurface& a, const NurbsSurface& candidate, double tolerance) {

    if (!same_shape(a, candidate))
        return false;

    if (!std::isfinite(a.weight(0, 0)) || !std::isfinite(candidate.weight(0, 0)))
        return false;

    return same_controls(a, candidate, tolerance);
}

/// Return whether some point lies within reach of another.
inline bool near_any(const std::array<Point, 4>& points, const Point& other, double reach) {

    for (const Point& point : points) {
        const double gap = other.distance(point);

        if (std::isfinite(gap) && gap <= reach)
            return true;
    }

    return false;
}

/// Return whether every corner control of a lies near a corner control of b.
inline bool corners_near(const NurbsSurface& a, const NurbsSurface& b, double reach) {

    const int row = b.cv_count(0) - 1;
    const int column = b.cv_count(1) - 1;
    const std::array<Point, 4> corners =
        {b.get_cv(0, 0), b.get_cv(0, column), b.get_cv(row, 0), b.get_cv(row, column)};

    for (int i : {0, a.cv_count(0) - 1})
        for (int j : {0, a.cv_count(1) - 1})
            if (!near_any(corners, a.get_cv(i, j), reach))
                return false;

    return true;
}

/// Write the affine map of a variant; false when its scale or offset is not exact.
inline bool variant_map(
    const NurbsSurface& a,
    const NurbsSurface& b,
    int variant,
    ParameterMap& map
) {

    for (int d = 0; d < 2; ++d) {
        const int target = target_direction(variant, d);
        const std::pair<double, double> from = a.domain(d);
        const std::pair<double, double> to = target_domain(b, variant, d);
        double from_span = 0;
        double to_span = 0;

        if (!exact_difference(from.second, from.first, from_span) ||
            !exact_difference(to.second, to.first, to_span))
            return false;

        const double scale = to_span / from_span;
        const double origin = scale * from.first;

        if (!std::isfinite(scale) || scale == 0 ||
            !exact_products_equal(
                scale,
                from_span,
                to_span,
                1
            ))
            return false;

        if (!std::isfinite(origin) ||
            !exact_products_equal(
                scale,
                from.first,
                origin,
                1
            ))
            return false;

        if (!exact_difference(to.first, origin, map.offset[target]))
            return false;

        map.axis[target] = d;
        map.scale[target] = scale;
    }

    return true;
}

/// Transpose and reverse a surface as the variant says.
inline bool apply_variant(int variant, NurbsSurface& surface) {

    if ((variant & 4) && !surface.transpose())
        return false;

    if ((variant & 1) && !surface.reverse(0))
        return false;

    return !(variant & 2) || surface.reverse(1);
}

/// Find the affine map from parameters of a to b that bounds their separation by tolerance.
inline bool parameter_mapping(
    const NurbsSurface& a,
    const NurbsSurface& b,
    double tolerance,
    ParameterMap& map
) {

    if (!a.is_valid() || !b.is_valid() || !(tolerance > 0) || !std::isfinite(tolerance))
        return false;

    if (!corners_near(a, b, tolerance * 0.25))
        return false;

    for (int variant = 0; variant < 8; ++variant) {
        if (!mapped_knots(a, b, variant))
            continue;

        NurbsSurface candidate = b;
        ParameterMap proposed;

        if (!apply_variant(variant, candidate) ||
            !variant_map(
                a,
                b,
                variant,
                proposed
            ))
            continue;

        if (mapped_basis(a, candidate, tolerance)) {
            map = proposed;

            return true;
        }
    }

    return false;
}

/// Map the controls of a parameter curve; false when a control or weight is not usable.
inline bool map_pcurve(const ParameterMap& map, NurbsCurve& curve) {

    for (int i = 0; i < curve.cv_count(); ++i) {
        std::array<double, 4> cv;

        if (!curve.get_cv_4d(
            i,
            cv[0],
            cv[1],
            cv[2],
            cv[3]
        ) ||
            !positive_weight(cv[3]))
            return false;

        const double u = map.scale[0] * cv[map.axis[0]] + map.offset[0] * cv[3];
        const double v = map.scale[1] * cv[map.axis[1]] + map.offset[1] * cv[3];

        if (!std::isfinite(u) || !std::isfinite(v) ||
            !curve.set_cv_4d(
                i,
                u,
                v,
                cv[2],
                cv[3]
            ))
            return false;
    }

    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
// Different bases
// ═══════════════════════════════════════════════════════════════════════════

/// Return the enclosed binomial coefficients of a degree, none when it is not supported.
inline std::vector<nurbs_interval::Interval> binomial_intervals(int degree) {

    if (degree < 0 || degree > 42)
        return {};

    std::vector<nurbs_interval::Interval> result(degree + 1, nurbs_interval::Interval(1));

    for (int i = 1; i < degree; ++i) {
        const nurbs_interval::Interval factor(degree - i + 1);
        result[i] = result[i - 1] * factor / nurbs_interval::Interval(i);

        if (!nurbs_interval::finite(result[i]) || result[i].lo <= 0)
            return {};
    }

    return result;
}

/// Return the enclosed factors of a product of Bernstein polynomials of two degrees, or none.
inline std::vector<nurbs_interval::Interval> bernstein_product_factors(int first, int second) {

    if (first < 0 || second < 0 || first > 21 || second > 21)
        return {};

    const std::vector<nurbs_interval::Interval> a = binomial_intervals(first);
    const std::vector<nurbs_interval::Interval> b = binomial_intervals(second);
    const std::vector<nurbs_interval::Interval> total = binomial_intervals(first + second);

    if (a.empty() || b.empty() || total.empty())
        return {};

    std::vector<nurbs_interval::Interval> factors((first + 1) * (second + 1));

    for (int i = 0; i <= first; ++i)
        for (int j = 0; j <= second; ++j) {
            const nurbs_interval::Interval value = a[i] * b[j] / total[i + j];

            if (!nurbs_interval::finite(value) || value.lo <= 0)
                return {};

            factors[i * (second + 1) + j] = value;
        }

    return factors;
}

/// Return the smallest lower bound of a weight.
inline double least_weight(const std::vector<nurbs_interval::Homogeneous>& controls) {

    double least = std::numeric_limits<double>::infinity();

    for (const nurbs_interval::Homogeneous& point : controls)
        least = std::min(least, point[3].lo);

    return least;
}

/// Return the coefficients of the difference of two patches times both weights, or none.
inline std::vector<std::array<nurbs_interval::Interval, 3>> difference_coefficients(
    const std::vector<nurbs_interval::Homogeneous>& a,
    const std::vector<nurbs_interval::Homogeneous>& b,
    const std::array<int, 2>& p,
    const std::array<int, 2>& q
) {

    const std::vector<nurbs_interval::Interval> u = bernstein_product_factors(p[0], q[0]);
    const std::vector<nurbs_interval::Interval> v = bernstein_product_factors(p[1], q[1]);

    if (u.empty() || v.empty())
        return {};

    const int stride = p[1] + q[1] + 1;
    std::vector<std::array<nurbs_interval::Interval, 3>> difference((p[0] + q[0] + 1) * stride);

    for (int i = 0; i <= p[0]; ++i)
        for (int j = 0; j <= p[1]; ++j)
            for (int k = 0; k <= q[0]; ++k)
                for (int l = 0; l <= q[1]; ++l) {
                    const nurbs_interval::Homogeneous& x = a[i * (p[1] + 1) + j];
                    const nurbs_interval::Homogeneous& y = b[k * (q[1] + 1) + l];
                    const nurbs_interval::Interval factor = u[i * (q[0] + 1) + k] *
                        v[j * (q[1] + 1) + l];
                    std::array<nurbs_interval::Interval, 3>& coefficient =
                        difference[(i + k) * stride + j + l];

                    for (int c = 0; c < 3; ++c)
                        coefficient[c] = coefficient[c] + factor * (x[c] * y[3] - y[c] * x[3]);
                }

    return difference;
}

/// Bound the separation of two homogeneous patches of degrees p and q on one cell by tolerance.
inline bool homogeneous_cell_agreement(
    const std::vector<nurbs_interval::Homogeneous>& a,
    const std::vector<nurbs_interval::Homogeneous>& b,
    const std::array<int, 2>& p,
    const std::array<int, 2>& q,
    double tolerance
) {

    if (a.size() != static_cast<size_t>((p[0] + 1) * (p[1] + 1)))
        return false;

    if (b.size() != static_cast<size_t>((q[0] + 1) * (q[1] + 1)))
        return false;

    const nurbs_interval::Interval denominator = nurbs_interval::Interval(least_weight(a)) *
        nurbs_interval::Interval(least_weight(b));

    if (!nurbs_interval::finite(denominator) || denominator.lo <= 0)
        return false;

    const std::vector<std::array<nurbs_interval::Interval, 3>> difference = difference_coefficients(
        a,
        b,
        p,
        q
    );

    if (difference.empty())
        return false;

    nurbs_interval::Interval squared;

    for (int c = 0; c < 3; ++c) {
        double numerator = 0;

        for (const std::array<nurbs_interval::Interval, 3>& coefficient : difference) {
            if (!nurbs_interval::finite(coefficient[c]))
                return false;

            numerator = std::max(numerator, nurbs_interval::magnitude(coefficient[c]));
        }

        const nurbs_interval::Interval bound = nurbs_interval::Interval(numerator) / denominator;
        squared = squared + bound * bound;
    }

    const nurbs_interval::Interval allowance = nurbs_interval::Interval(tolerance) *
        nurbs_interval::Interval(.25);

    return nurbs_interval::finite(squared) && squared.hi <= (allowance * allowance).lo;
}

/// Return whether every weight of a surface is finite and positive.
inline bool positive_weights(const NurbsSurface& surface) {

    for (int i = 0; i < surface.cv_count(0); ++i)
        for (int j = 0; j < surface.cv_count(1); ++j)
            if (!positive_weight(surface.weight(i, j)))
                return false;

    return true;
}

/// Return the sorted distinct knots of both surfaces along a direction.
inline std::vector<double> merged_spans(
    const NurbsSurface& a,
    const NurbsSurface& b,
    int direction
) {

    std::vector<double> knots = a.get_span_vector(direction);
    const std::vector<double> other = b.get_span_vector(direction);
    knots.insert(knots.end(), other.begin(), other.end());
    std::sort(knots.begin(), knots.end());
    knots.erase(std::unique(knots.begin(), knots.end()), knots.end());

    return knots;
}

/// Bound same-parameter separation of two surfaces on one domain whose bases differ.
inline bool common_basis_agreement(const NurbsSurface& a, const NurbsSurface& b, double tolerance) {

    if (!a.is_valid() || !b.is_valid() || a.dimension() != 3 || b.dimension() != 3)
        return false;

    if (!(tolerance > 0) || !std::isfinite(tolerance) || !positive_weights(a) ||
        !positive_weights(b))
        return false;

    if (a.domain(0) != b.domain(0) || a.domain(1) != b.domain(1))
        return false;

    if (same_shape(a, b) && a.m_nurbsknot[0] == b.m_nurbsknot[0] &&
        a.m_nurbsknot[1] == b.m_nurbsknot[1])
        return false;

    const std::array<int, 2> p = {a.degree(0), a.degree(1)};
    const std::array<int, 2> q = {b.degree(0), b.degree(1)};
    std::array<std::vector<double>, 2> knots;

    for (int dir = 0; dir < 2; ++dir) {
        knots[dir] = merged_spans(a, b, dir);

        if (p[dir] < 0 || q[dir] < 0 || p[dir] > 21 || q[dir] > 21 || knots[dir].size() < 2)
            return false;
    }

    const Point first = a.get_cv(0, 0);
    const std::array<double, 3> origin = {first[0], first[1], first[2]};

    for (size_t i = 1; i < knots[0].size(); ++i)
        for (size_t j = 1; j < knots[1].size(); ++j) {
            const std::array<double, 4> cell =
                {knots[0][i - 1], knots[0][i], knots[1][j - 1], knots[1][j]};
            const std::vector<nurbs_interval::Homogeneous> ca = nurbs_interval::surface_controls(
                a,
                cell,
                origin
            );
            const std::vector<nurbs_interval::Homogeneous> cb = nurbs_interval::surface_controls(
                b,
                cell,
                origin
            );

            if (!homogeneous_cell_agreement(
                ca,
                cb,
                p,
                q,
                tolerance
            ))
                return false;
        }

    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
// Planes
// ═══════════════════════════════════════════════════════════════════════════

/// Return the longest vector from origin to a control point.
inline Vector longest_offset(const NurbsSurface& surface, const Point& origin) {

    Vector longest;

    for (int i = 0; i < surface.cv_count(0); ++i)
        for (int j = 0; j < surface.cv_count(1); ++j) {
            const Vector candidate = surface.get_cv(i, j) - origin;

            if (candidate.magnitude() > longest.magnitude())
                longest = candidate;
        }

    return longest;
}

/// Return the longest cross product of the axis and a vector from origin to a control point.
inline Vector longest_normal(const NurbsSurface& surface, const Point& origin, const Vector& axis) {

    Vector longest;

    for (int i = 0; i < surface.cv_count(0); ++i)
        for (int j = 0; j < surface.cv_count(1); ++j) {
            const Vector candidate = axis.cross(surface.get_cv(i, j) - origin);

            if (candidate.magnitude() > longest.magnitude())
                longest = candidate;
        }

    return longest;
}

/// Return whether every control lies within reach of a plane and has a positive weight.
inline bool controls_near_plane(
    const NurbsSurface& surface,
    const Point& origin,
    const Vector& normal,
    double reach
) {

    for (int i = 0; i < surface.cv_count(0); ++i)
        for (int j = 0; j < surface.cv_count(1); ++j) {
            const Vector offset = surface.get_cv(i, j) - origin;
            const double distance = std::abs(offset.dot(normal));

            if (!(surface.weight(i, j) > 0.0) || !std::isfinite(distance) || distance > reach)
                return false;
        }

    return true;
}

/// Bound both positive-weight control hulls against one nondegenerate plane.
inline bool coplanar(const NurbsSurface& a, const NurbsSurface& b, double tolerance) {

    const Point origin = a.get_cv(0, 0);
    const Vector axis = longest_offset(a, origin);
    Vector normal = longest_normal(a, origin, axis);

    if (!normal.normalize_self())
        return false;

    const double reach = tolerance * 0.125;

    return controls_near_plane(
        a,
        origin,
        normal,
        reach
    ) &&
        controls_near_plane(
            b,
            origin,
            normal,
            reach
        );
}

}
