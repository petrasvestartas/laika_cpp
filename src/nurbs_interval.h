#pragma once

#include "nurbssurface.h"
#include "nurbscurve.h"
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <span>
#include <vector>

namespace laika_cpp::nurbs_interval {

// ═══════════════════════════════════════════════════════════════════════════
// Intervals
// ═══════════════════════════════════════════════════════════════════════════

/// Closed range of doubles that holds an exact value.
struct Interval {
    double lo = 0.0; // Lower bound.
    double hi = 0.0; // Upper bound.

    Interval() = default;

    /// Interval of one value.
    Interval(double value) : lo(value), hi(value) {}

    /// Interval between two bounds.
    Interval(double first, double last) : lo(first), hi(last) {}
};

/// Return whether two doubles have the same bits.
inline bool same_bits(double a, double b) {
    return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b);
}

/// Return the interval of all values.
inline Interval unbounded() {
    return {-std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity()};
}

/// The next double above value, as std::nextafter(value, +infinity) without the library call.
inline double next_up(double value) {

    if (!(value < std::numeric_limits<double>::infinity()))
        return value;

    if (value == 0.0)
        return std::numeric_limits<double>::denorm_min();

    const std::uint64_t bits = std::bit_cast<std::uint64_t>(value);

    if (value > 0.0)
        return std::bit_cast<double>(bits + 1);

    return std::bit_cast<double>(bits - 1);
}

/// The next double below value, as std::nextafter(value, -infinity) without the library call.
inline double next_down(double value) {
    return -next_up(-value);
}

/// Return the interval widened by one double at each end.
inline Interval outward(double lo, double hi) {

    if (!std::isfinite(lo) || !std::isfinite(hi) || lo > hi)
        return unbounded();

    return {next_down(lo), next_up(hi)};
}

/// Return whether both bounds are finite and in order.
inline bool finite(Interval value) {
    return std::isfinite(value.lo) && std::isfinite(value.hi) && value.lo <= value.hi;
}

/// Return the outward-rounded sum.
inline Interval operator+(Interval a, Interval b) {

    if (a.lo == 0.0 && a.hi == 0.0)
        return b;

    if (b.lo == 0.0 && b.hi == 0.0)
        return a;

    if (finite(a) && finite(b) && a.lo == a.hi && b.lo == b.hi && a.lo == -b.lo)
        return {};

    return outward(a.lo + b.lo, a.hi + b.hi);
}

/// Return the outward-rounded difference.
inline Interval operator-(Interval a, Interval b) {

    if (b.lo == 0.0 && b.hi == 0.0)
        return a;

    if (a.lo == a.hi && b.lo == b.hi && a.lo == b.lo)
        return {};

    return outward(a.lo - b.hi, a.hi - b.lo);
}

/// A factor classified once for many products.
struct Factor {
    enum class Kind : unsigned char {
        general, // Any other interval.
        zero, // Exactly zero.
        one, // Exactly one.
        minus_one, // Exactly minus one.
        unbounded, // Not finite.
        positive, // Nowhere negative.
    };

    Interval value; // Interval of the factor.
    Kind kind = Kind::zero; // Class of the interval.

    Factor() = default;

    /// Classify an interval.
    explicit Factor(Interval a) : value(a), kind(classify(a)) {}

    /// Return the class of an interval.
    static Kind classify(Interval a) {

        if (a.lo == 0.0 && a.hi == 0.0)
            return Kind::zero;

        if (a.lo == 1.0 && a.hi == 1.0)
            return Kind::one;

        if (!finite(a))
            return Kind::unbounded;

        if (a.lo == -1.0 && a.hi == -1.0)
            return Kind::minus_one;

        if (a.lo >= 0.0)
            return Kind::positive;

        return Kind::general;
    }
};

/// Return the outward-rounded product of a nowhere negative interval and a finite one.
inline Interval positive_product(Interval a, Interval b) {

    double low = a.hi;
    double high = a.lo;

    if (b.lo >= 0.0)
        low = a.lo;

    if (b.hi >= 0.0)
        high = a.hi;

    return outward(low * b.lo, high * b.hi);
}

/// Return the outward-rounded product of two finite intervals.
inline Interval general_product(Interval a, Interval b) {

    const double first = a.lo * b.lo;
    const double second = a.lo * b.hi;
    const double third = a.hi * b.lo;
    const double fourth = a.hi * b.hi;
    const double lo = std::min(std::min(first, second), std::min(third, fourth));
    const double hi = std::max(std::max(first, second), std::max(third, fourth));

    return outward(lo, hi);
}

/// Return the outward-rounded product with a classified factor.
inline Interval operator*(const Factor& a, Interval b) {

    if (a.kind == Factor::Kind::zero || (b.lo == 0.0 && b.hi == 0.0))
        return {};

    if (a.kind == Factor::Kind::one)
        return b;

    if (b.lo == 1.0 && b.hi == 1.0)
        return a.value;

    if (a.kind == Factor::Kind::unbounded || !finite(b))
        return unbounded();

    if (a.kind == Factor::Kind::minus_one)
        return {-b.hi, -b.lo};

    if (b.lo == -1.0 && b.hi == -1.0)
        return {-a.value.hi, -a.value.lo};

    if (a.kind == Factor::Kind::positive)
        return positive_product(a.value, b);

    return general_product(a.value, b);
}

/// Return the outward-rounded product.
inline Interval operator*(Interval a, Interval b) {
    return Factor(a) * b;
}

/// A divisor whose reciprocal is rounded once for many dividends.
struct Divisor {
    bool zero = false; // Whether the divisor holds zero.
    bool one = false; // Whether the divisor is exactly one.
    Interval reciprocal; // Outward-rounded reciprocal.

    Divisor() = default;

    /// Prepare an interval as a divisor.
    explicit Divisor(Interval b)
        : zero(b.lo <= 0.0 && b.hi >= 0.0),
        one(b.lo == 1.0 && b.hi == 1.0) {
        if (!zero && !one)
            reciprocal = outward(1.0 / b.hi, 1.0 / b.lo);
    }
};

/// Return the outward-rounded quotient by a prepared divisor.
inline Interval operator/(Interval a, const Divisor& b) {

    if (b.zero)
        return unbounded();

    if (b.one)
        return a;

    return a * b.reciprocal;
}

/// Return the outward-rounded quotient.
inline Interval operator/(Interval a, Interval b) {
    return a / Divisor(b);
}

/// Return the smallest interval that holds both.
inline Interval interval_hull(Interval a, Interval b) {

    if (!finite(a) || !finite(b))
        return unbounded();

    return {std::min(a.lo, b.lo), std::max(a.hi, b.hi)};
}

/// Return the largest absolute value in the interval.
inline double magnitude(Interval a) {
    return std::max(std::abs(a.lo), std::abs(a.hi));
}

/// Homogeneous coordinates (x w, y w, z w, w) of a control point.
struct Homogeneous : std::array<Interval, 4> {};

// ═══════════════════════════════════════════════════════════════════════════
// Knots
// ═══════════════════════════════════════════════════════════════════════════

/// Knot vector read as if one repeated knot were added at each end.
struct PaddedKnots {
    const double* knots; // First knot of the original vector.

    /// Return the knot at an index of the padded vector.
    double operator[](int index) const {
        return knots[index - 1];
    }
};

/// Index of the first knot above value in the padded knot vector, as std::upper_bound finds it.
inline int padded_upper_bound(const std::vector<double>& knots, double value) {

    const int count = static_cast<int>(knots.size());
    int first = 0;

    for (int length = count + 2; length > 0;) {
        const int half = length >> 1;
        const int middle = first + half;

        if (value < knots[std::clamp(middle - 1, 0, count - 1)]) {
            length = half;
        } else {
            first = middle + 1;
            length -= half + 1;
        }
    }

    return first;
}

/// The run of knots [first, last) strictly between lo and hi among those at begin up to end.
inline std::array<int, 2> knots_inside(
    const std::vector<double>& knots,
    int begin,
    int end,
    double lo,
    double hi
) {

    int first = begin;

    for (int length = end - begin; length > 0;) {
        const int half = length >> 1;

        if (knots[first + half] > lo) {
            length = half;
        } else {
            first += half + 1;
            length -= half + 1;
        }
    }

    int last = first;

    while (last < end && knots[last] < hi)
        ++last;

    return {first, last};
}

/// Write lo, the distinct knots of the run and hi to cuts, and return the end of the list.
inline double* write_cuts(
    const std::vector<double>& knots,
    const std::array<int, 2>& run,
    int start,
    double lo,
    double hi,
    double* cuts
) {

    *cuts++ = lo;

    for (int i = run[0]; i < run[1]; ++i)
        if (i == start || knots[i] > knots[i - 1])
            *cuts++ = knots[i];

    *cuts++ = hi;

    return cuts;
}

// ═══════════════════════════════════════════════════════════════════════════
// Blossoms
// ═══════════════════════════════════════════════════════════════════════════

/// Affine weights of every blossom step on one knot span between two arguments.
struct BlossomSteps {
    int degree; // Degree of the curve or surface direction.
    bool valid = true; // Whether every knot difference is positive.
    bool point; // Whether both arguments are one double, sharing the table of the first.
    nurbsknot::Scratch<std::array<Factor, 2>, 112> weights; // Weights by end, level and pole.

    /// Tabulate the weights on a span at the arguments lo and hi.
    template <typename Knots>
    BlossomSteps(
        const Knots& knots,
        int span,
        int p,
        double lo,
        double hi
    )
        : degree(p),
        point(same_bits(lo, hi)),
        weights(2 * p * (p + 1)) {
        for (int level = 1; level <= degree && valid; ++level)
            for (int j = degree; j >= level && valid; --j) {
                const int index = span - degree + j;
                fill(
                    level,
                    j,
                    knots[index],
                    knots[index + degree - level + 1],
                    lo,
                    hi
                );
            }
    }

    /// Return the share of the way from left to right at which t lies.
    static Interval share(
        double t,
        double left,
        double right,
        const Divisor& width
    ) {

        if (t == left)
            return Interval(0.0);

        if (t == right)
            return Interval(1.0);

        return (Interval(t) - Interval(left)) / width;
    }

    /// Return the weights of the two poles joined at a parameter.
    static std::array<Factor, 2> blend(
        double t,
        double left,
        double right,
        const Divisor& width
    ) {

        const Interval alpha = share(
            t,
            left,
            right,
            width
        );

        return {Factor(Interval(1.0) - alpha), Factor(alpha)};
    }

    /// Tabulate one step between two knots for both arguments.
    void fill(
        int level,
        int j,
        double left,
        double right,
        double lo,
        double hi
    ) {

        const Interval width = Interval(right) - Interval(left);
        valid = !(width.lo <= 0.0);

        if (!valid)
            return;

        const Divisor divisor(width);
        at(0, level, j) = blend(
            lo,
            left,
            right,
            divisor
        );

        if (point)
            at(1, level, j) = at(0, level, j);
        else
            at(1, level, j) = blend(
                hi,
                left,
                right,
                divisor
            );
    }

    /// Return the weights of one step.
    std::array<Factor, 2>& at(int end, int level, int j) {
        return weights.data[((end * degree) + level - 1) * (degree + 1) + j];
    }

    /// Take one level of blossom steps on the poles in work.
    void step(Homogeneous* work, int end, int level) const {

        const std::array<Factor, 2>* row = weights.data +
            ((end * degree) + level - 1) * (degree + 1);

        for (int j = degree; j >= level; --j)
            for (int d = 0; d < 4; ++d) {
                const Interval& before = work[j - 1][d];
                Interval& after = work[j][d];

                if (!(before.lo == before.hi && after.lo == after.hi && before.lo == after.lo))
                    after = row[j][0] * before + row[j][1] * after;
            }
    }
};

/// Write the outward-rounded Bezier controls on a span to result; scratch holds twice their count.
inline void blossom(
    const Homogeneous* controls,
    const BlossomSteps& steps,
    Homogeneous* result,
    Homogeneous* scratch
) {

    const int degree = steps.degree;
    Homogeneous* low = scratch;
    Homogeneous* work = scratch + degree + 1;
    std::copy_n(controls, degree + 1, low);

    if (steps.point) {
        for (int level = 1; level <= degree; ++level)
            steps.step(low, 0, level);

        std::fill_n(result, degree + 1, low[degree]);

        return;
    }

    for (int pole = degree; pole >= 0; --pole) {
        std::copy_n(low, degree + 1, work);

        for (int level = degree - pole + 1; level <= degree; ++level)
            steps.step(work, 1, level);

        result[pole] = work[degree];

        if (pole > 0)
            steps.step(low, 0, degree - pole + 1);
    }
}

/// Return the outward-rounded Bezier controls of the prepared steps, or none when they are invalid.
inline std::vector<Homogeneous> blossom(
    const std::vector<Homogeneous>& controls,
    const BlossomSteps& steps
) {

    if (!steps.valid)
        return {};

    std::vector<Homogeneous> result(steps.degree + 1);
    nurbsknot::Scratch<Homogeneous, 16> scratch(2 * (steps.degree + 1));
    blossom(
        controls.data(),
        steps,
        result.data(),
        scratch.data
    );

    return result;
}

/// Return the outward-rounded Bezier controls between lo and hi on a knot span.
inline std::vector<Homogeneous> blossom(
    const std::vector<Homogeneous>& controls,
    const std::vector<double>& knots,
    int span,
    int degree,
    double lo,
    double hi
) {
    return blossom(
        controls,
        BlossomSteps(
            knots,
            span,
            degree,
            lo,
            hi
        )
    );
}

/// Return a control point relative to origin, with outward-rounded homogeneous coordinates.
inline Homogeneous homogeneous_control(
    const double* cv,
    int dimension,
    double weight,
    const std::array<double, 3>& origin
) {

    Homogeneous control;
    control[3] = weight;

    for (int d = 0; d < 3; ++d) {
        double coordinate = 0.0;

        if (d < dimension)
            coordinate = cv[d];

        control[d] = Interval(coordinate) - Interval(origin[d]) * Interval(weight);
    }

    return control;
}

// ═══════════════════════════════════════════════════════════════════════════
// Curves
// ═══════════════════════════════════════════════════════════════════════════

/// Enclosure of a curve over an interval.
struct CurveBounds {
    std::array<Interval, 3> point; // Range of each coordinate.
};

/// Return whether the curve has all its knots and the interval lies in its domain.
inline bool curve_interval(const NurbsCurve& curve, const std::array<double, 2>& interval) {

    if (curve.order() < 2 || curve.cv_count() < curve.order())
        return false;

    if (curve.m_nurbsknot.size() != static_cast<std::size_t>(curve.order() + curve.cv_count() - 2))
        return false;

    if (!std::isfinite(interval[0]) || !std::isfinite(interval[1]) || interval[0] > interval[1])
        return false;

    return !(interval[0] < curve.domain_start()) && !(interval[1] > curve.domain_end());
}

/// Write the outward-rounded Bezier controls of a curve within one knot span; false when it is not.
inline bool curve_controls(
    const NurbsCurve& curve,
    const std::array<double, 2>& interval,
    const std::array<double, 3>& origin,
    Homogeneous* controls
) {

    if (curve.dimension() < 1 || curve.dimension() > 3 || !curve_interval(curve, interval))
        return false;

    if (!std::isfinite(origin[0]) || !std::isfinite(origin[1]) || !std::isfinite(origin[2]))
        return false;

    const std::vector<double>& knots = curve.m_nurbsknot;
    const int degree = curve.degree();
    const int above = padded_upper_bound(knots, interval[0]);
    const int index = std::clamp(above - 1, degree, curve.cv_count() - 1);

    if (interval[0] < knots[index - 1] || interval[1] > knots[index])
        return false;

    for (int i = 0; i <= degree; ++i) {
        const double* cv = curve.cv(index - degree + i);
        double weight = 1.0;

        if (curve.is_rational())
            weight = cv[curve.dimension()];

        if (!(weight > 0.0) || !std::isfinite(weight))
            return false;

        controls[i] = homogeneous_control(
            cv,
            curve.dimension(),
            weight,
            origin
        );
    }

    const BlossomSteps steps(
        PaddedKnots{knots.data()},
        index,
        degree,
        interval[0],
        interval[1]
    );

    if (!steps.valid)
        return false;

    nurbsknot::Scratch<Homogeneous, 16> scratch(2 * (degree + 1));
    blossom(
        controls,
        steps,
        controls,
        scratch.data
    );

    return true;
}

/// Return the outward-rounded Bezier controls of a curve within one knot span, or none.
inline std::vector<Homogeneous> curve_controls(
    const NurbsCurve& curve,
    const std::array<double, 2>& interval,
    const std::array<double, 3>& origin
) {

    std::vector<Homogeneous> controls(std::max(curve.order(), 0));

    if (!curve_controls(
        curve,
        interval,
        origin,
        controls.data()
    ))
        controls.clear();

    return controls;
}

/// Extend the bounds by the curve over an interval within one knot span.
inline bool extend_curve_bounds(
    const NurbsCurve& curve,
    const std::array<double, 2>& interval,
    const std::array<double, 3>& origin,
    Homogeneous* controls,
    bool& first,
    CurveBounds& result
) {

    if (!curve_controls(
        curve,
        interval,
        origin,
        controls
    ))
        return false;

    int count = curve.order();

    if (same_bits(interval[0], interval[1]))
        count = 1;

    for (int k = 0; k < count; ++k) {
        const Homogeneous& cv = controls[k];

        if (!(cv[3].lo > 0.0))
            return false;

        const Divisor weight(cv[3]);

        for (int d = 0; d < 3; ++d) {
            const Interval value = cv[d] / weight;

            if (!finite(value))
                return false;

            if (first)
                result.point[d] = value;
            else
                result.point[d] = interval_hull(result.point[d], value);
        }

        first = false;
    }

    return true;
}

/// Return the run of knots strictly inside an interval, empty when the curve is invalid.
inline std::array<int, 2> curve_knots_inside(
    const NurbsCurve& curve,
    const std::array<double, 2>& interval
) {

    const std::array<int, 2> inside = knots_inside(
        curve.m_nurbsknot,
        curve.order() - 2,
        curve.cv_count(),
        interval[0],
        interval[1]
    );

    if (inside[0] < inside[1] && curve.is_valid())
        return inside;

    return {0, 0};
}

/// Enclose a curve over an interval of its domain, relative to origin.
inline bool curve_bounds(
    const NurbsCurve& curve,
    const std::array<double, 2>& interval,
    const std::array<double, 3>& origin,
    CurveBounds& result
) {

    if (!curve_interval(curve, interval))
        return false;

    const std::array<int, 2> inside = curve_knots_inside(curve, interval);
    nurbsknot::Scratch<double, 32> cuts(inside[1] - inside[0] + 2);
    const double* end = write_cuts(
        curve.m_nurbsknot,
        inside,
        curve.order() - 2,
        interval[0],
        interval[1],
        cuts.data
    );
    std::size_t count = end - cuts.data;

    if (same_bits(interval[0], interval[1]))
        count = 1;

    nurbsknot::Scratch<Homogeneous, 16> data(curve.order());
    bool first = true;

    for (std::size_t i = 0; i < count; ++i) {
        const double cut = cuts.data[i];

        if (!extend_curve_bounds(
            curve,
            {cut, cut},
            origin,
            data.data,
            first,
            result
        ))
            return false;

        if (i > 0 &&
            !extend_curve_bounds(
                curve,
                {cuts.data[i - 1], cut},
                origin,
                data.data,
                first,
                result
            ))
            return false;
    }

    return !first;
}

/// Prove that every point of an original-curve interval lies inside one world-space ball.
inline bool curve_within_ball(
    const NurbsCurve& curve,
    const std::array<double, 2>& interval,
    const std::array<double, 3>& center,
    double radius
) {

    CurveBounds bounds;

    if (!(radius >= 0.0) || !std::isfinite(radius) ||
        !curve_bounds(
            curve,
            interval,
            center,
            bounds
        ))
        return false;

    Interval squared;

    for (const Interval& coordinate : bounds.point) {
        const Interval distance(magnitude(coordinate));
        squared = squared + distance * distance;
    }

    const Interval allowed = Interval(radius) * Interval(radius);

    return finite(squared) && finite(allowed) && squared.hi <= allowed.lo;
}

// ═══════════════════════════════════════════════════════════════════════════
// Surfaces
// ═══════════════════════════════════════════════════════════════════════════

/// Enclosure of a surface and its first derivatives over a rectangle.
struct SurfaceBounds {
    std::array<Interval, 3> point; // Range of each coordinate.
    std::array<std::array<Interval, 3>, 2> derivative; // Range of the derivative by direction.
};

/// Return the padded index of the knot span that holds a side, or -1 when the side leaves it.
inline int surface_span(
    const NurbsSurface& surface,
    int direction,
    double lo,
    double hi,
    bool extend
) {

    const std::vector<double>& knots = surface.m_nurbsknot[direction];
    const int first = surface.degree(direction);
    const int last = surface.cv_count(direction) - 1;
    const int span = std::clamp(padded_upper_bound(knots, lo) - 1, first, last);

    if (lo < knots[span - 1] && !(extend && span == first))
        return -1;

    if (hi > knots[span] && !(extend && span == last))
        return -1;

    return span;
}

/// Find the knot spans that hold a rectangle; false when it leaves one knot cell.
inline bool cell_spans(
    const NurbsSurface& surface,
    const std::array<double, 4>& rectangle,
    bool extend,
    std::array<int, 2>& span
) {

    for (int d = 0; d < 2; ++d) {
        span[d] = surface_span(
            surface,
            d,
            rectangle[d * 2],
            rectangle[d * 2 + 1],
            extend
        );

        if (span[d] < 0)
            return false;
    }

    return true;
}

/// Write the Bezier controls along the first direction for every column of the span.
inline void extract_columns(
    const NurbsSurface& surface,
    const std::array<int, 2>& span,
    const std::array<double, 3>& origin,
    const BlossomSteps& steps,
    Homogeneous* controls,
    Homogeneous* scratch
) {

    const int p = surface.degree(0);
    const int q = surface.degree(1);
    Homogeneous* column = scratch;
    Homogeneous* extracted = column + std::max(p, q) + 1;
    Homogeneous* work = extracted + std::max(p, q) + 1;

    for (int j = 0; j <= q; ++j) {
        for (int i = 0; i <= p; ++i) {
            const double* cv = surface.cv(span[0] - p + i, span[1] - q + j);
            double weight = 1.0;

            if (surface.is_rational())
                weight = cv[surface.dimension()];

            column[i] = homogeneous_control(
                cv,
                3,
                weight,
                origin
            );
        }

        blossom(
            column,
            steps,
            extracted,
            work
        );

        for (int i = 0; i <= p; ++i)
            controls[i * (q + 1) + j] = extracted[i];
    }
}

/// Take the Bezier controls along the second direction for every row.
inline void extract_rows(
    int rows,
    bool repeated,
    const BlossomSteps& steps,
    Homogeneous* controls,
    Homogeneous* scratch
) {

    const int width = steps.degree + 1;

    if (repeated) {
        blossom(
            controls,
            steps,
            controls,
            scratch
        );

        for (int i = 1; i < rows; ++i)
            std::copy_n(controls, width, controls + i * width);

        return;
    }

    for (int i = 0; i < rows; ++i)
        blossom(
            controls + i * width,
            steps,
            controls + i * width,
            scratch
        );
}

/// Return whether every control is finite with a positive weight.
inline bool usable_controls(const Homogeneous* controls, int count) {

    for (int k = 0; k < count; ++k) {
        for (const Interval& value : controls[k])
            if (!finite(value))
                return false;

        if (!(controls[k][3].lo > 0.0))
            return false;
    }

    return true;
}

/// Write the outward-rounded Bezier controls of a surface within one knot cell, if it is one.
inline bool surface_controls(
    const NurbsSurface& surface,
    const std::array<double, 4>& rectangle,
    const std::array<double, 3>& origin,
    bool extend,
    Homogeneous* controls
) {

    std::array<int, 2> span;

    if (surface.dimension() != 3 ||
        !cell_spans(
            surface,
            rectangle,
            extend,
            span
        ))
        return false;

    const int p = surface.degree(0);
    const int q = surface.degree(1);
    const PaddedKnots knots_u{surface.m_nurbsknot[0].data()};
    const PaddedKnots knots_v{surface.m_nurbsknot[1].data()};
    const BlossomSteps along_u(
        knots_u,
        span[0],
        p,
        rectangle[0],
        rectangle[1]
    );
    const BlossomSteps along_v(
        knots_v,
        span[1],
        q,
        rectangle[2],
        rectangle[3]
    );

    if (!along_u.valid || !along_v.valid)
        return false;

    nurbsknot::Scratch<Homogeneous, 32> scratch(4 * (std::max(p, q) + 1));
    extract_columns(
        surface,
        span,
        origin,
        along_u,
        controls,
        scratch.data
    );
    extract_rows(
        p + 1,
        along_u.point,
        along_v,
        controls,
        scratch.data
    );

    return usable_controls(controls, (p + 1) * (q + 1));
}

/// Return the outward-rounded Bezier controls of a surface within one knot cell, or none.
inline std::vector<Homogeneous> surface_controls(
    const NurbsSurface& surface,
    const std::array<double, 4>& rectangle,
    const std::array<double, 3>& origin,
    bool extend = false
) {

    if (surface.dimension() != 3)
        return {};

    std::vector<Homogeneous> controls((surface.degree(0) + 1) * (surface.degree(1) + 1));

    if (!surface_controls(
        surface,
        rectangle,
        origin,
        extend,
        controls.data()
    ))
        controls.clear();

    return controls;
}

/// Enclose the points of a cell and gather the range of its homogeneous controls.
inline bool cell_point_bounds(
    const NurbsSurface& surface,
    const std::array<double, 4>& rectangle,
    std::span<const Homogeneous> controls,
    std::array<Interval, 3>& point,
    Homogeneous& hull
) {

    const int stride = surface.degree(1) + 1;
    int rows = surface.degree(0) + 1;
    int columns = stride;

    if (same_bits(rectangle[0], rectangle[1]))
        rows = 1;

    if (same_bits(rectangle[2], rectangle[3]))
        columns = 1;

    hull = controls.front();
    nurbsknot::Scratch<Divisor, 36> weights(controls.size());

    for (int i = 0; i < rows; ++i)
        for (int j = 0; j < columns; ++j) {
            const Homogeneous& cv = controls[i * stride + j];

            for (int d = 0; d < 4; ++d)
                hull[d] = interval_hull(hull[d], cv[d]);

            weights.data[i * stride + j] = Divisor(cv[3]);
        }

    for (int d = 0; d < 3; ++d) {
        point[d] = controls.front()[d] / weights.data[0];

        for (int i = 0; i < rows; ++i)
            for (int j = 0; j < columns; ++j) {
                const int k = i * stride + j;
                point[d] = interval_hull(point[d], controls[k][d] / weights.data[k]);
            }

        if (!finite(point[d]))
            return false;
    }

    return true;
}

/// Enclose the derivative of the homogeneous coordinates of a cell along one direction.
inline bool cell_derivative(
    const NurbsSurface& surface,
    int direction,
    Interval width,
    std::span<const Homogeneous> controls,
    Homogeneous& derivative
) {

    const Divisor divisor(width);
    const Interval degree(surface.degree(direction));
    const int stride = surface.degree(1) + 1;
    int step = 1;

    if (direction == 0)
        step = stride;

    bool first = true;

    for (int i = 0; i <= surface.degree(0) - (direction == 0); ++i)
        for (int j = 0; j <= surface.degree(1) - (direction == 1); ++j) {
            const Homogeneous& a = controls[i * stride + j];
            const Homogeneous& b = controls[i * stride + j + step];

            for (int d = 0; d < 4; ++d) {
                const Interval value = degree * (b[d] - a[d]) / divisor;

                if (!finite(value))
                    return false;

                if (first)
                    derivative[d] = value;
                else
                    derivative[d] = interval_hull(derivative[d], value);
            }

            first = false;
        }

    return true;
}

/// Enclose a derivative by the quotient rule, taken in two ways and intersected.
inline bool rational_derivative(
    const Homogeneous& derivative,
    const Homogeneous& hull,
    const std::array<Interval, 3>& point,
    std::array<Interval, 3>& ranges
) {

    const Divisor weight(hull[3]);
    const Divisor squared(hull[3] * hull[3]);

    for (int d = 0; d < 3; ++d) {
        const Interval quotient = (derivative[d] * hull[3] - hull[d] * derivative[3]) / squared;
        const Interval recurrence = (derivative[d] - point[d] * derivative[3]) / weight;
        ranges[d] = {std::max(quotient.lo, recurrence.lo), std::min(quotient.hi, recurrence.hi)};

        if (!finite(ranges[d]))
            return false;
    }

    return true;
}

/// Enclose both first derivatives of a cell whose points are enclosed.
inline bool cell_slopes(
    const NurbsSurface& surface,
    const std::array<double, 4>& rectangle,
    std::span<const Homogeneous> controls,
    const Homogeneous& hull,
    SurfaceBounds& bounds
) {

    for (int direction = 0; direction < 2; ++direction) {
        const Interval width = Interval(rectangle[direction * 2 + 1]) -
            Interval(rectangle[direction * 2]);
        Homogeneous derivative;

        if (!(width.lo > 0.0) ||
            !cell_derivative(
                surface,
                direction,
                width,
                controls,
                derivative
            ))
            return false;

        if (!rational_derivative(
            derivative,
            hull,
            bounds.point,
            bounds.derivative[direction]
        ))
            return false;
    }

    return true;
}

/// Enclose a surface over a rectangle within one knot cell, relative to origin.
inline bool bezier_bounds(
    const NurbsSurface& surface,
    const std::array<double, 4>& rectangle,
    const std::array<double, 3>& origin,
    SurfaceBounds& bounds,
    bool derivatives,
    bool extend = false
) {

    if (surface.dimension() != 3)
        return false;

    const int count = (surface.degree(0) + 1) * (surface.degree(1) + 1);
    nurbsknot::Scratch<Homogeneous, 36> storage(count);

    if (!surface_controls(
        surface,
        rectangle,
        origin,
        extend,
        storage.data
    ))
        return false;

    const std::span<const Homogeneous> controls(storage.data, count);
    Homogeneous hull;

    if (!cell_point_bounds(
        surface,
        rectangle,
        controls,
        bounds.point,
        hull
    ))
        return false;

    return !derivatives ||
        cell_slopes(
            surface,
            rectangle,
            controls,
            hull,
            bounds
        );
}

/// Extend the bounds of a surface by those of one more cell.
inline void extend_surface_bounds(
    const SurfaceBounds& part,
    bool derivatives,
    SurfaceBounds& result
) {
    for (int d = 0; d < 3; ++d) {
        result.point[d] = interval_hull(result.point[d], part.point[d]);

        for (int k = 0; derivatives && k < 2; ++k)
            result.derivative[k][d] = interval_hull(result.derivative[k][d], part.derivative[k][d]);
    }
}

/// Return the runs of knots inside the rectangle by direction, empty where a knot vector is unset.
inline std::array<std::array<int, 2>, 2> surface_knots_inside(
    const NurbsSurface& surface,
    const std::array<double, 4>& rectangle
) {

    std::array<std::array<int, 2>, 2> inside{};

    for (int d = 0; d < 2; ++d) {
        const int order = surface.order(d);
        const int count = surface.cv_count(d);
        const std::vector<double>& knots = surface.m_nurbsknot[d];

        if (order >= 2 && count >= order &&
            knots.size() == static_cast<std::size_t>(order + count - 2))
            inside[d] = knots_inside(
                knots,
                order - 2,
                count,
                rectangle[d * 2],
                rectangle[d * 2 + 1]
            );
    }

    if ((inside[0][0] < inside[0][1] || inside[1][0] < inside[1][1]) && surface.is_valid())
        return inside;

    return {};
}

/// Enclose a surface over a rectangle of its domain, relative to origin.
inline bool surface_bounds(
    const NurbsSurface& surface,
    const std::array<double, 4>& rectangle,
    const std::array<double, 3>& origin,
    SurfaceBounds& result,
    bool derivatives = true,
    bool extend = false
) {

    const std::array<std::array<int, 2>, 2> inside = surface_knots_inside(surface, rectangle);
    const int count = inside[0][1] - inside[0][0] + inside[1][1] - inside[1][0];
    nurbsknot::Scratch<double, 64> storage(count + 4);
    std::array<std::span<const double>, 2> cuts;
    double* next = storage.data;

    for (int d = 0; d < 2; ++d) {
        double* start = next;
        next = write_cuts(
            surface.m_nurbsknot[d],
            inside[d],
            surface.order(d) - 2,
            rectangle[d * 2],
            rectangle[d * 2 + 1],
            start
        );
        cuts[d] = {start, next};
    }

    bool first = true;

    for (size_t i = 1; i < cuts[0].size(); ++i)
        for (size_t j = 1; j < cuts[1].size(); ++j) {
            const std::array<double, 4> cell =
                {cuts[0][i - 1], cuts[0][i], cuts[1][j - 1], cuts[1][j]};
            SurfaceBounds part;

            if (!bezier_bounds(
                surface,
                cell,
                origin,
                part,
                derivatives,
                extend
            ))
                return false;

            if (first)
                result = part;
            else
                extend_surface_bounds(part, derivatives, result);

            first = false;
        }

    return !first;
}

/// Enclose the surface at one parameter pair, taken on the end span when it lies past the domain.
inline bool surface_point_bounds(
    const NurbsSurface& surface,
    double u,
    double v,
    const std::array<double, 3>& origin,
    SurfaceBounds& bounds
) {
    return surface_bounds(
        surface,
        {u, u, v, v},
        origin,
        bounds,
        false,
        true
    );
}

}
