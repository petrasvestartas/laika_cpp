#include "curve_self_intersection.h"
#include "nurbs_interval.h"
#include "spatial_rtree.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace laika_cpp::curve_self_intersection {
namespace {

/// A range of the curve's parameter.
struct Span {
    double lo; // Start.
    double hi; // End.
};

/// Two ranges to compare, the first before the second or equal to it.
struct Pair {
    Span a; // First range.
    Span b; // Second range.
    int depth = 0; // Subdivisions so far.
};

/// Axis-aligned box.
struct Bounds {
    std::array<double, 3> lo; // Smallest coordinates.
    std::array<double, 3> hi; // Largest coordinates.
};

/// Bounds of two coordinates of a(s) - b(t) times both weights over a pair.
struct EquationBounds {
    std::array<nurbs_interval::Interval, 2> value; // Of each coordinate.
    std::array<std::array<nurbs_interval::Interval, 2>, 2> derivative; // Of each, along s and t.
};

/// Outcome of an interval Newton step on a pair.
struct RootProof {
    bool valid = false; // The enclosure holds every root of the pair.
    bool unique = false; // The pair holds exactly one root.
    Pair enclosure{}; // Smaller pair that holds the roots.
};

/// What came of intersecting the two pieces of a pair.
enum class AppendState {
    Complete, // Every contact is recorded.
    Subdivide, // A contact is a turn of the curve back to itself.
    Failed, // The contacts are unresolved.
};

// ═══════════════════════════════════════════════════════════════════════════
// Bounds
// ═══════════════════════════════════════════════════════════════════════════

double stored_weight(const NurbsCurve& curve, const double* cv) {

    if (curve.is_rational())
        return cv[curve.dimension()];

    return 1.0;
}

double stored_coordinate(const NurbsCurve& curve, const double* cv, int d) {

    if (d < curve.dimension())
        return cv[d];

    return 0.0;
}

/// Index of the knot span that holds a value, kept in [lowest, highest].
int span_index(
    const std::vector<double>& knots,
    double value,
    int lowest,
    int highest
) {

    const auto above = std::upper_bound(knots.begin(), knots.end(), value);

    return std::clamp(static_cast<int>(above - knots.begin()) - 1, lowest, highest);
}

/// Bezier controls over a span inside one knot span, relative to the first control.
std::vector<nurbs_interval::Homogeneous> controls(const NurbsCurve& curve, Span span) {

    std::vector<double> knots = curve.m_nurbsknot;
    knots.insert(knots.begin(), knots.front());
    knots.push_back(knots.back());
    const int p = curve.degree();
    const int index = span_index(
        knots,
        std::midpoint(span.lo, span.hi),
        p,
        curve.cv_count() - 1
    );

    if (span.lo < knots[index] || span.hi > knots[index + 1])
        return {};

    const Point origin = curve.get_cv(0);
    std::vector<nurbs_interval::Homogeneous> data(p + 1);

    for (int i = 0; i <= p; ++i) {
        const double* cv = curve.cv(index - p + i);
        const double weight = stored_weight(curve, cv);
        data[i][3] = weight;

        for (int d = 0; d < 3; ++d)
            data[i][d] = nurbs_interval::Interval(stored_coordinate(curve, cv, d)) -
                nurbs_interval::Interval(origin[d]) * nurbs_interval::Interval(weight);
    }

    return nurbs_interval::blossom(
        data,
        knots,
        index,
        p,
        span.lo,
        span.hi
    );
}

bool span_bounds(const NurbsCurve& curve, Span span, Bounds& box) {

    const std::vector<nurbs_interval::Homogeneous> data = controls(curve, span);

    if (data.empty())
        return false;

    box.lo.fill(std::numeric_limits<double>::infinity());
    box.hi.fill(-std::numeric_limits<double>::infinity());

    for (const nurbs_interval::Homogeneous& cv : data) {
        if (!(cv[3].lo > 0.0))
            return false;

        for (int d = 0; d < 3; ++d) {
            const nurbs_interval::Interval value = cv[d] / cv[3];

            if (!nurbs_interval::finite(value))
                return false;

            box.lo[d] = std::min(box.lo[d], value.lo);
            box.hi[d] = std::max(box.hi[d], value.hi);
        }
    }

    return true;
}

void enclose(Bounds& box, const Bounds& range) {
    for (int d = 0; d < 3; ++d) {
        box.lo[d] = std::min(box.lo[d], range.lo[d]);
        box.hi[d] = std::max(box.hi[d], range.hi[d]);
    }
}

/// Box of the curve over a span of any number of knot spans.
bool bounds(const NurbsCurve& curve, Span span, Bounds& box) {

    if (span.lo == span.hi)
        return span_bounds(curve, span, box);

    const std::vector<double> knots = curve.get_span_vector();
    bool first = true;

    for (std::size_t i = 1; i < knots.size(); ++i) {
        const Span part{std::max(span.lo, knots[i - 1]), std::min(span.hi, knots[i])};

        if (!(part.hi > part.lo))
            continue;

        Bounds range;

        if (!span_bounds(curve, part, range))
            return false;

        if (first)
            box = range;
        else
            enclose(box, range);

        first = false;
    }

    return !first;
}

/// Sum of the squares of the largest coordinate differences of two boxes.
nurbs_interval::Interval squared_reach(const Bounds& a, const Bounds& b) {

    nurbs_interval::Interval squared;

    for (int d = 0; d < 3; ++d) {
        const nurbs_interval::Interval residual = nurbs_interval::Interval(a.lo[d], a.hi[d]) -
            nurbs_interval::Interval(b.lo[d], b.hi[d]);
        const double distance = nurbs_interval::magnitude(residual);
        squared = squared + nurbs_interval::Interval(distance) * nurbs_interval::Interval(distance);
    }

    return squared;
}

/// Whether the curve over a span stays inside a box of the tolerance: one point at this resolution.
bool point_sized(const NurbsCurve& curve, Span span, double tolerance) {

    Bounds box;

    if (!bounds(curve, span, box))
        return false;

    double extent = 0.0;

    for (int d = 0; d < 3; ++d)
        extent = std::max(extent, box.hi[d] - box.lo[d]);

    return extent <= tolerance;
}

bool beyond(double hi, double lo, double tolerance) {
    return (nurbs_interval::Interval(hi) + nurbs_interval::Interval(tolerance)).hi < lo;
}

/// Whether the boxes of the two pieces are farther apart than the tolerance.
bool separated(const NurbsCurve& curve, const Pair& pair, double tolerance) {

    Bounds a;
    Bounds b;

    if (!bounds(curve, pair.a, a) || !bounds(curve, pair.b, b))
        return false;

    for (int d = 0; d < 3; ++d)
        if (beyond(a.hi[d], b.lo[d], tolerance) || beyond(b.hi[d], a.lo[d], tolerance))
            return true;

    return false;
}

// ═══════════════════════════════════════════════════════════════════════════
// Direction
// ═══════════════════════════════════════════════════════════════════════════

nurbs_interval::Interval binomial(int n, int k) {

    nurbs_interval::Interval value(1.0);

    for (int i = 1; i <= std::min(k, n - k); ++i)
        value = value * nurbs_interval::Interval(n + 1 - i) / nurbs_interval::Interval(i);

    return value;
}

bool constant_weight(const NurbsCurve& curve) {

    if (!curve.is_rational())
        return true;

    const double weight = curve.cv(0)[curve.dimension()];

    for (int i = 1; i < curve.cv_count(); ++i)
        if (curve.cv(i)[curve.dimension()] != weight)
            return false;

    return true;
}

/// Bezier controls of the derivative of a curve of constant weight, up to a positive factor.
std::vector<std::array<nurbs_interval::Interval, 3>> polynomial_derivatives(
    const NurbsCurve& curve,
    Span span
) {

    const int degree = curve.degree() - 1;
    const std::vector<double>& knots = curve.m_nurbsknot;
    const int index = span_index(
        knots,
        span.lo,
        degree,
        curve.cv_count() - 2
    );

    if (span.lo < knots[index] || span.hi > knots[index + 1])
        return {};

    std::vector<nurbs_interval::Homogeneous> data(degree + 1);

    for (int j = 0; j <= degree; ++j) {
        const int i = index - degree + j;
        const nurbs_interval::Interval width = nurbs_interval::Interval(knots[i + degree + 1]) -
            nurbs_interval::Interval(knots[i]);

        if (!(width.lo > 0.0))
            return {};

        const nurbs_interval::Interval factor = nurbs_interval::Interval(degree + 1) / width;
        const double* a = curve.cv(i);
        const double* b = curve.cv(i + 1);
        data[j][3] = 1.0;

        for (int d = 0; d < curve.dimension(); ++d)
            data[j][d] = factor * (nurbs_interval::Interval(b[d]) - nurbs_interval::Interval(a[d]));
    }

    data = nurbs_interval::blossom(
        data,
        knots,
        index,
        degree,
        span.lo,
        span.hi
    );
    std::vector<std::array<nurbs_interval::Interval, 3>> result;
    result.reserve(data.size());

    for (const nurbs_interval::Homogeneous& cv : data)
        result.push_back({cv[0], cv[1], cv[2]});

    return result;
}

/// Bezier controls of the direction of the derivative over a span inside one knot span.
std::vector<std::array<nurbs_interval::Interval, 3>> derivatives(
    const NurbsCurve& curve,
    Span span
) {

    if (constant_weight(curve))
        return polynomial_derivatives(curve, span);

    const std::vector<nurbs_interval::Homogeneous> data = controls(curve, span);
    const int p = curve.degree();

    if (data.empty())
        return {};

    std::vector<std::array<nurbs_interval::Interval, 3>> result(p * 2);

    for (int k = 0; k < p * 2; ++k)
        for (int i = std::max(0, k - p); i <= std::min(p - 1, k); ++i) {
            const int j = k - i;
            const nurbs_interval::Interval factor = binomial(p - 1, i) * binomial(p, j) /
                binomial(p * 2 - 1, k);
            const nurbs_interval::Interval weight = data[i + 1][3] - data[i][3];

            for (int d = 0; d < 3; ++d) {
                const nurbs_interval::Interval turn = (data[i + 1][d] - data[i][d]) * data[j][3] -
                    weight * data[j][d];
                result[k][d] = result[k][d] + factor * turn;
            }
        }

    return result;
}

/// World axes, the tangent at the middle and the bisector of the end tangents.
std::vector<Vector> candidate_axes(const NurbsCurve& curve, Span span) {

    std::vector<Vector> axes = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    const std::vector<Vector> tangent = curve.evaluate(std::midpoint(span.lo, span.hi), 1);

    if (tangent.size() > 1 && std::isfinite(tangent[1].magnitude()))
        axes.push_back(tangent[1]);

    const std::vector<Vector> left = curve.evaluate(std::nextafter(span.lo, span.hi), 1);
    const std::vector<Vector> right = curve.evaluate(std::nextafter(span.hi, span.lo), 1);

    if (left.size() > 1 && right.size() > 1) {
        const double a = left[1].magnitude();
        const double b = right[1].magnitude();

        if (a > 0.0 && b > 0.0 && std::isfinite(a) && std::isfinite(b))
            axes.push_back(left[1] / a + right[1] / b);
    }

    return axes;
}

/// Keep the signs that agree with the single step of a part that holds no parameter inside.
void step_signs(
    const Vector& step,
    const std::vector<Vector>& axes,
    std::vector<std::array<bool, 2>>& signs
) {
    for (std::size_t a = 0; a < axes.size(); ++a) {
        const double along = step.dot(axes[a]);
        signs[a][0] = signs[a][0] && along >= 0.0;
        signs[a][1] = signs[a][1] && along <= 0.0;
    }
}

/// Keep the signs along which the derivative never turns back and somewhere moves on.
void derivative_signs(
    const std::vector<std::array<nurbs_interval::Interval, 3>>& data,
    const std::vector<Vector>& axes,
    std::vector<std::array<bool, 2>>& signs
) {

    std::vector<std::array<bool, 2>> strict(axes.size(), {false, false});

    for (const std::array<nurbs_interval::Interval, 3>& derivative : data)
        for (std::size_t a = 0; a < axes.size(); ++a) {
            nurbs_interval::Interval value;

            for (int d = 0; d < 3; ++d)
                value = value + derivative[d] * nurbs_interval::Interval(axes[a][d]);

            signs[a][0] = signs[a][0] && nurbs_interval::finite(value) && value.lo >= 0.0;
            signs[a][1] = signs[a][1] && nurbs_interval::finite(value) && value.hi <= 0.0;
            strict[a][0] = strict[a][0] || value.lo > 0.0;
            strict[a][1] = strict[a][1] || value.hi < 0.0;
        }

    for (std::size_t a = 0; a < axes.size(); ++a)
        for (int sign = 0; sign < 2; ++sign)
            signs[a][sign] = signs[a][sign] && strict[a][sign];
}

/// Whether a parameter lies strictly between two others that are apart by more than one rounding.
bool divisible(double lo, double hi) {

    const double inside = std::midpoint(lo, hi);

    return inside > lo && inside < hi;
}

/// Whether the curve moves on along one direction over a span, and so cannot meet itself there.
bool injective(const NurbsCurve& curve, Span span, const std::vector<double>& knots) {

    const std::vector<Vector> axes = candidate_axes(curve, span);
    std::vector<std::array<bool, 2>> signs(axes.size(), {true, true});
    bool covered = false;

    for (std::size_t i = 1; i < knots.size(); ++i) {
        const Span part{std::max(span.lo, knots[i - 1]), std::min(span.hi, knots[i])};

        if (!(part.hi > part.lo))
            continue;

        if (!divisible(part.lo, part.hi)) {
            step_signs(curve.point_at(part.hi) - curve.point_at(part.lo), axes, signs);
            continue;
        }

        const std::vector<std::array<nurbs_interval::Interval, 3>> data = derivatives(curve, part);

        if (data.empty())
            return false;

        derivative_signs(data, axes, signs);
        covered = true;
    }

    if (!covered)
        return false;

    for (const std::array<bool, 2>& sign : signs)
        if (sign[0] || sign[1])
            return true;

    return false;
}

/// Whether the curve is one straight piece of finite speed, which cannot meet itself.
bool straight(const NurbsCurve& curve) {

    if (curve.order() != 2 || curve.cv_count() != 2 || curve.is_rational())
        return false;

    const double lo = curve.m_nurbsknot[0];
    const double hi = curve.m_nurbsknot[1];
    double squared = 0.0;

    for (int d = 0; d < curve.dimension(); ++d) {
        const double step = curve.cv(1)[d] - curve.cv(0)[d];
        squared += step * step;
    }

    return divisible(lo, hi) && std::isnormal(squared) &&
        std::isnormal(squared / ((hi - lo) * (hi - lo)));
}

// ═══════════════════════════════════════════════════════════════════════════
// Root proof
// ═══════════════════════════════════════════════════════════════════════════

void accumulate(
    nurbs_interval::Interval& total,
    const nurbs_interval::Interval& value,
    bool first
) {
    if (first)
        total = value;
    else
        total = nurbs_interval::interval_hull(total, value);
}

/// Bound of the derivative of coordinate d along s, the parameter of the first piece.
nurbs_interval::Interval first_derivative(
    const std::vector<nurbs_interval::Homogeneous>& a,
    const std::vector<nurbs_interval::Homogeneous>& b,
    const nurbs_interval::Interval& factor,
    int d
) {

    nurbs_interval::Interval total;

    for (std::size_t i = 0; i + 1 < a.size(); ++i)
        for (std::size_t j = 0; j < b.size(); ++j) {
            const nurbs_interval::Interval value = factor *
                ((a[i + 1][d] - a[i][d]) * b[j][3] - (a[i + 1][3] - a[i][3]) * b[j][d]);
            accumulate(total, value, i == 0 && j == 0);
        }

    return total;
}

/// Bound of the derivative of coordinate d along t, the parameter of the second piece.
nurbs_interval::Interval second_derivative(
    const std::vector<nurbs_interval::Homogeneous>& a,
    const std::vector<nurbs_interval::Homogeneous>& b,
    const nurbs_interval::Interval& factor,
    int d
) {

    nurbs_interval::Interval total;

    for (std::size_t i = 0; i < a.size(); ++i)
        for (std::size_t j = 0; j + 1 < b.size(); ++j) {
            const nurbs_interval::Interval value = factor *
                (a[i][d] * (b[j + 1][3] - b[j][3]) - a[i][3] * (b[j + 1][d] - b[j][d]));
            accumulate(total, value, i == 0 && j == 0);
        }

    return total;
}

bool derivative_factor(const NurbsCurve& curve, Span span, nurbs_interval::Interval& factor) {

    const nurbs_interval::Interval width = nurbs_interval::Interval(span.hi) -
        nurbs_interval::Interval(span.lo);

    if (!(width.lo > 0.0))
        return false;

    factor = nurbs_interval::Interval(curve.degree()) / width;

    return true;
}

/// Bounds of the equations over a pair inside one knot span each.
bool equation_part(
    const NurbsCurve& curve,
    const Pair& pair,
    const std::array<int, 2>& axes,
    EquationBounds& result,
    bool derivative
) {

    const std::vector<nurbs_interval::Homogeneous> a = controls(curve, pair.a);
    const std::vector<nurbs_interval::Homogeneous> b = controls(curve, pair.b);

    if (a.empty() || b.empty())
        return false;

    for (int axis = 0; axis < 2; ++axis) {
        const int d = axes[axis];

        for (std::size_t i = 0; i < a.size(); ++i)
            for (std::size_t j = 0; j < b.size(); ++j)
                accumulate(
                    result.value[axis],
                    a[i][d] * b[j][3] - a[i][3] * b[j][d],
                    i == 0 && j == 0
                );

        if (!derivative)
            continue;

        nurbs_interval::Interval along_a;
        nurbs_interval::Interval along_b;

        if (!derivative_factor(curve, pair.a, along_a) ||
            !derivative_factor(curve, pair.b, along_b))
            return false;

        result.derivative[axis][0] = first_derivative(
            a,
            b,
            along_a,
            d
        );
        result.derivative[axis][1] = second_derivative(
            a,
            b,
            along_b,
            d
        );
    }

    return true;
}

/// The ends of a span and the knots inside it.
std::vector<double> knot_cuts(const std::vector<double>& knots, Span span) {

    std::vector<double> cuts = {span.lo};

    for (double knot : knots)
        if (knot > span.lo && knot < span.hi)
            cuts.push_back(knot);

    cuts.push_back(span.hi);

    return cuts;
}

/// Bounds of the equations over a pair of any number of knot spans.
bool equations(
    const NurbsCurve& curve,
    const Pair& pair,
    const std::array<int, 2>& axes,
    EquationBounds& result,
    bool derivative = true
) {

    const std::vector<double> knots = curve.get_span_vector();
    const std::vector<double> first_cuts = knot_cuts(knots, pair.a);
    const std::vector<double> second_cuts = knot_cuts(knots, pair.b);
    bool first = true;

    for (std::size_t i = 1; i < first_cuts.size(); ++i)
        for (std::size_t j = 1; j < second_cuts.size(); ++j) {
            const Pair piece{
                {first_cuts[i - 1], first_cuts[i]},
                {second_cuts[j - 1], second_cuts[j]}
            };
            EquationBounds part;

            if (!equation_part(
                curve,
                piece,
                axes,
                part,
                derivative
            ))
                return false;

            for (int axis = 0; axis < 2; ++axis) {
                accumulate(result.value[axis], part.value[axis], first);

                for (int direction = 0; direction < 2; ++direction)
                    accumulate(
                        result.derivative[axis][direction],
                        part.derivative[axis][direction],
                        first
                    );
            }

            first = false;
        }

    return !first;
}

/// A pair measured from its middle in units of its size.
struct Chart {
    std::array<double, 2> center; // Middle parameters.
    std::array<double, 2> scale; // Sizes.
    std::array<nurbs_interval::Interval, 2> lower; // Starts in the chart, about -1/2.
    std::array<nurbs_interval::Interval, 2> upper; // Ends in the chart, about 1/2.
};

bool centered(const std::array<Span, 2>& spans, Chart& chart) {

    for (int d = 0; d < 2; ++d) {
        chart.center[d] = std::midpoint(spans[d].lo, spans[d].hi);
        chart.scale[d] = spans[d].hi - spans[d].lo;

        if (!(chart.scale[d] > 0.0) || !std::isfinite(chart.scale[d]))
            return false;

        const nurbs_interval::Interval center(chart.center[d]);
        const nurbs_interval::Interval scale(chart.scale[d]);
        chart.lower[d] = (nurbs_interval::Interval(spans[d].lo) - center) / scale;
        chart.upper[d] = (nurbs_interval::Interval(spans[d].hi) - center) / scale;
    }

    return true;
}

/// What an interval Newton step on a pair needs.
struct Newton {
    Chart chart; // The pair about its middle.
    EquationBounds range; // The equations over the pair, their derivatives in the chart.
    EquationBounds point; // The equations at the middle.
    std::array<std::array<double, 2>, 2> inverse; // Approximate inverse of the derivatives.
};

/// Scale the derivatives to the chart and invert the matrix of their middles.
bool precondition(Newton& newton) {

    std::array<std::array<double, 2>, 2> middle;

    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) {
            nurbs_interval::Interval& derivative = newton.range.derivative[i][j];
            derivative = derivative * nurbs_interval::Interval(newton.chart.scale[j]);
            middle[i][j] = std::midpoint(derivative.lo, derivative.hi);
        }

    const double determinant = middle[0][0] * middle[1][1] - middle[0][1] * middle[1][0];

    if (!std::isfinite(determinant) || determinant == 0.0)
        return false;

    newton.inverse[0] = {middle[1][1] / determinant, -middle[0][1] / determinant};
    newton.inverse[1] = {-middle[1][0] / determinant, middle[0][0] / determinant};

    return true;
}

bool prepare(
    const NurbsCurve& curve,
    const Pair& pair,
    const std::array<int, 2>& axes,
    Newton& newton
) {

    if (!equations(
        curve,
        pair,
        axes,
        newton.range
    ) ||
        !centered({pair.a, pair.b}, newton.chart))
        return false;

    const std::array<double, 2>& center = newton.chart.center;
    const Pair middle{{center[0], center[0]}, {center[1], center[1]}};

    if (!equations(
        curve,
        middle,
        axes,
        newton.point,
        false
    ))
        return false;

    return precondition(newton);
}

/// Image of the chart under one row of the Krawczyk operator, and the norm of its derivative.
bool krawczyk_row(
    const Newton& newton,
    int row,
    nurbs_interval::Interval& image,
    nurbs_interval::Interval& norm
) {

    const std::array<double, 2>& inverse = newton.inverse[row];

    for (int j = 0; j < 2; ++j) {
        if (!std::isfinite(inverse[j]))
            return false;

        image = image - nurbs_interval::Interval(inverse[j]) * newton.point.value[j];
        nurbs_interval::Interval coefficient(0.0);

        if (row == j)
            coefficient = nurbs_interval::Interval(1.0);

        for (int k = 0; k < 2; ++k)
            coefficient = coefficient -
                nurbs_interval::Interval(inverse[k]) * newton.range.derivative[k][j];

        norm = norm + nurbs_interval::Interval(nurbs_interval::magnitude(coefficient));
        image = image +
            coefficient *
            nurbs_interval::Interval(newton.chart.lower[j].lo, newton.chart.upper[j].hi);
    }

    return nurbs_interval::finite(image) && nurbs_interval::finite(norm);
}

/// Interval Newton step on two coordinates of a(s) = b(t) over a pair.
RootProof root_proof(const NurbsCurve& curve, const Pair& pair, const std::array<int, 2>& axes) {

    Newton newton;

    if (!prepare(
        curve,
        pair,
        axes,
        newton
    ))
        return {};

    const Chart& chart = newton.chart;
    const std::array<Span, 2> spans = {pair.a, pair.b};
    std::array<Span, 2> enclosure;
    RootProof result;
    result.unique = true;

    for (int i = 0; i < 2; ++i) {
        nurbs_interval::Interval image;
        nurbs_interval::Interval norm;

        if (!krawczyk_row(
            newton,
            i,
            image,
            norm
        ))
            return {};

        const bool inside = image.lo > chart.lower[i].hi && image.hi < chart.upper[i].lo;
        result.unique = result.unique && norm.hi < 1.0 && inside;
        const nurbs_interval::Interval absolute = nurbs_interval::Interval(chart.center[i]) +
            nurbs_interval::Interval(chart.scale[i]) * image;
        enclosure[i] = {std::max(spans[i].lo, absolute.lo), std::min(spans[i].hi, absolute.hi)};

        if (enclosure[i].lo > enclosure[i].hi)
            return {};
    }

    result.valid = true;
    result.enclosure = {enclosure[0], enclosure[1]};

    return result;
}

// ═══════════════════════════════════════════════════════════════════════════
// Contacts
// ═══════════════════════════════════════════════════════════════════════════

bool within(const nurbs_interval::Interval& squared, const nurbs_interval::Interval& limit) {
    return nurbs_interval::finite(squared) && squared.hi <= limit.lo;
}

/// Whether both contacts lie within the tolerance of the enclosure of one root.
bool associated(
    const NurbsCurve& curve,
    const Pair& enclosure,
    const curve_intersection::Hit& a,
    const curve_intersection::Hit& b,
    double tolerance
) {

    const std::array<Span, 2> spans = {enclosure.a, enclosure.b};
    std::array<Bounds, 2> ranges;

    if (!bounds(curve, spans[0], ranges[0]) || !bounds(curve, spans[1], ranges[1]))
        return false;

    const nurbs_interval::Interval limit = nurbs_interval::Interval(tolerance) *
        nurbs_interval::Interval(tolerance);

    if (!within(squared_reach(ranges[0], ranges[1]), limit))
        return false;

    const std::array<std::array<double, 2>, 2> parameters = {{{a.a, b.a}, {a.b, b.b}}};

    for (int side = 0; side < 2; ++side)
        for (double parameter : parameters[side]) {
            Bounds point;

            if (!bounds(curve, {parameter, parameter}, point))
                return false;

            if (!within(squared_reach(ranges[side], point), limit))
                return false;
        }

    return true;
}

/// Whether two contacts are proved to be one root of the curve.
bool same_root(
    const NurbsCurve& curve,
    const curve_intersection::Hit& a,
    const curve_intersection::Hit& b,
    double tolerance
) {

    if (a.a == b.a && a.b == b.b)
        return true;

    const double left = std::min(a.a, b.a);
    const double right = std::max(a.b, b.b);
    const double radius = (right - left) / 1024.0;
    const Span before{std::max(curve.domain_start(), left - radius), std::max(a.a, b.a) + radius};
    const Span after{std::min(a.b, b.b) - radius, std::min(curve.domain_end(), right + radius)};

    if (!(before.hi < after.lo))
        return false;

    for (int omitted = 0; omitted < 3; ++omitted) {
        const std::array<int, 2> axes = {(omitted + 1) % 3, (omitted + 2) % 3};
        RootProof proof = root_proof(curve, {before, after}, axes);

        if (!proof.unique)
            continue;

        for (int iteration = 0; iteration < 8; ++iteration) {
            if (associated(
                curve,
                proof.enclosure,
                a,
                b,
                tolerance
            ))
                return true;

            const RootProof next = root_proof(curve, proof.enclosure, axes);

            if (!next.valid)
                break;

            proof = next;
        }
    }

    return false;
}

/// Turn every overlap no longer than the tolerance into a point.
void collapse_overlaps(
    const NurbsCurve& curve,
    double tolerance,
    curve_intersection::Result& events
) {
    for (std::size_t i = events.overlaps.size(); i-- > 0;) {
        const curve_intersection::Overlap& shared = events.overlaps[i];

        if (curve.point_at(shared.a0).distance(curve.point_at(shared.a1)) > tolerance ||
            curve.point_at(shared.b0).distance(curve.point_at(shared.b1)) > tolerance)
            continue;

        curve_intersection::Hit contact{};
        contact.a = std::min(shared.a0, shared.a1);
        contact.b = std::max(shared.b0, shared.b1);
        contact.point = curve.point_at(contact.a);
        events.points.push_back(contact);
        events.overlaps.erase(events.overlaps.begin() + static_cast<std::ptrdiff_t>(i));
    }
}

/// Add a contact unless it is a root already recorded.
void record(
    const NurbsCurve& curve,
    const curve_intersection::Hit& hit,
    double tolerance,
    std::vector<curve_intersection::Hit>& hits
) {

    for (const curve_intersection::Hit& previous : hits)
        if (same_root(
            curve,
            previous,
            hit,
            tolerance
        ))
            return;

    hits.push_back(hit);
}

/// Record the contacts of two pieces, false with the failure for one that is not of this curve.
bool record_points(
    const NurbsCurve& curve,
    const std::vector<curve_intersection::Hit>& points,
    double tolerance,
    Result& result
) {

    for (const curve_intersection::Hit& hit : points) {
        if (!(hit.a < hit.b)) {
            result.failure = "Self intersection could not separate the parameter diagonal";

            return false;
        }

        const double distance = curve.point_at(hit.a).distance(curve.point_at(hit.b));

        if (!std::isfinite(distance) || distance > tolerance) {
            result.failure = "Self intersection failed original-curve correspondence";

            return false;
        }

        if (hit.a == curve.domain_start() && hit.b == curve.domain_end())
            record(
                curve,
                hit,
                tolerance,
                result.endpoints
            );
        else
            record(
                curve,
                hit,
                tolerance,
                result.points
            );
    }

    return true;
}

/// Intersect the two pieces of a pair and record what they share.
AppendState append(
    const NurbsCurve& curve,
    const Pair& pair,
    const std::vector<double>& knots,
    double tolerance,
    Result& result
) {

    NurbsCurve a = curve;
    NurbsCurve b = curve;

    if (!a.trim(pair.a.lo, pair.a.hi) || !b.trim(pair.b.lo, pair.b.hi)) {
        result.failure = "Self intersection could not restrict original curve intervals";

        return AppendState::Failed;
    }

    curve_intersection::Result events = curve_intersection::intersect(a, b, tolerance);
    collapse_overlaps(curve, tolerance, events);

    if (events.complete && events.overlaps.empty())
        for (const curve_intersection::Hit& hit : events.points)
            if (hit.a < hit.b && injective(curve, {hit.a, hit.b}, knots))
                return AppendState::Subdivide;

    if (!record_points(
        curve,
        events.points,
        tolerance,
        result
    ))
        return AppendState::Failed;

    result.overlaps.insert(result.overlaps.end(), events.overlaps.begin(), events.overlaps.end());

    if (!events.complete) {
        result.failure = events.failure;

        return AppendState::Failed;
    }

    if (!events.overlaps.empty()) {
        result.failure = "Self intersection found a nonisolated overlap";

        return AppendState::Failed;
    }

    return AppendState::Complete;
}

// ═══════════════════════════════════════════════════════════════════════════
// Search
// ═══════════════════════════════════════════════════════════════════════════

/// Pairs of knot spans whose boxes meet, false when a box is unresolved or there are too many.
bool initial(
    const NurbsCurve& curve,
    const std::vector<double>& knots,
    double tolerance,
    std::size_t limit,
    std::vector<Pair>& work
) {

    if (knots.size() - 1 > limit)
        return false;

    SpatialRTree<std::size_t, double, 3> tree;
    const double infinity = std::numeric_limits<double>::infinity();

    for (std::size_t i = 1; i < knots.size(); ++i) {
        const Span span{knots[i - 1], knots[i]};

        if (!divisible(span.lo, span.hi))
            continue;

        Bounds box;

        if (!bounds(curve, span, box))
            return false;

        std::array<double, 3> lo;
        std::array<double, 3> hi;

        for (int d = 0; d < 3; ++d) {
            lo[d] = std::nextafter(box.lo[d] - tolerance, -infinity);
            hi[d] = std::nextafter(box.hi[d] + tolerance, infinity);
        }

        bool within_limit = true;
        tree.search(lo.data(), hi.data(), [&](std::size_t j) {
            within_limit = work.size() < limit;

            if (within_limit)
                work.push_back({{knots[j - 1], knots[j]}, span});

            return within_limit;
        });

        if (!within_limit || work.size() >= limit)
            return false;

        work.push_back({span, span});
        tree.insert(box.lo.data(), box.hi.data(), i);
    }

    return true;
}

bool first_is_wider(const Pair& pair) {
    return pair.a.hi - pair.a.lo >= pair.b.hi - pair.b.lo;
}

Span wider(const Pair& pair) {

    if (first_is_wider(pair))
        return pair.a;

    return pair.b;
}

/// Halve the wider range of a pair, or both of a pair of equal ranges.
bool split(const Pair& pair, std::vector<Pair>& work) {

    const Span part = wider(pair);

    if (!divisible(part.lo, part.hi))
        return false;

    const double middle = std::midpoint(part.lo, part.hi);
    const Span left{part.lo, middle};
    const Span right{middle, part.hi};
    const int depth = pair.depth + 1;

    if (pair.a.lo == pair.b.lo && pair.a.hi == pair.b.hi) {
        work.push_back({left, left, depth});
        work.push_back({left, right, depth});
        work.push_back({right, right, depth});
    } else if (first_is_wider(pair)) {
        work.push_back({left, pair.b, depth});
        work.push_back({right, pair.b, depth});
    } else {
        work.push_back({pair.a, left, depth});
        work.push_back({pair.a, right, depth});
    }

    return true;
}

/// Drop a pair, record its contacts or subdivide it; result.complete turns false when it cannot.
void examine(
    const NurbsCurve& curve,
    const Pair& pair,
    const std::vector<double>& knots,
    double tolerance,
    const Options& options,
    std::vector<Pair>& work,
    Result& result
) {

    const Span stretch{pair.a.lo, pair.b.hi};

    if (injective(curve, stretch, knots))
        return;

    const bool apart = divisible(pair.a.hi, pair.b.lo);

    if (apart && separated(curve, pair, tolerance))
        return;

    if (point_sized(curve, stretch, tolerance))
        return;

    if (apart) {
        const AppendState state = append(
            curve,
            pair,
            knots,
            tolerance,
            result
        );

        if (state == AppendState::Complete)
            return;

        if (state == AppendState::Failed) {
            result.has_failure_pair = true;
            result.failure_pair = {pair.a.lo, pair.a.hi, pair.b.lo, pair.b.hi};
            result.failure_depth = pair.depth;
            result.complete = false;

            return;
        }
    }

    const Span part = wider(pair);

    if (!divisible(part.lo, part.hi))
        return;

    result.complete = pair.depth < options.max_depth && work.size() + 3 <= options.max_cells &&
        split(pair, work);
}

/// Why a curve is outside the scope of the search, empty when it is not.
std::string unsupported(const NurbsCurve& curve) {

    if (curve.dimension() < 2 || curve.dimension() > 3)
        return "Self intersection supports two or three geometric coordinates";

    for (int i = 0; i < curve.cv_count(); ++i)
        if (!(curve.weight(i) > 0.0) || !std::isfinite(curve.weight(i)))
            return "Self intersection requires finite positive rational weights";

    const std::vector<double>& knots = curve.m_nurbsknot;
    std::size_t start = 0;

    while (start < knots.size()) {
        std::size_t end = start + 1;

        while (end < knots.size() && knots[end] == knots[start])
            ++end;

        const bool internal = knots[start] > curve.domain_start() &&
            knots[start] < curve.domain_end();

        if (internal && end - start > static_cast<std::size_t>(curve.degree()))
            return "Self intersection requires continuity at internal knots";

        start = end;
    }

    return {};
}

bool earlier(const curve_intersection::Hit& a, const curve_intersection::Hit& b) {
    return a.a < b.a || (a.a == b.a && a.b < b.b);
}

/// Name an unexplained failure and put the contacts in order of the curve.
void finish(Result& result) {

    if (!result.complete && result.failure.empty())
        result.failure =
            "Self intersection has unresolved singular geometry, bounds or subdivision limits";

    std::sort(result.points.begin(), result.points.end(), earlier);
    std::sort(result.endpoints.begin(), result.endpoints.end(), earlier);
}

}

Result intersect(const NurbsCurve& curve, double tolerance, const Options& options) {

    const bool valid = curve.is_valid() && tolerance > 0.0 && std::isfinite(tolerance);

    if (!valid || options.max_cells == 0 || options.max_depth < 0)
        throw std::invalid_argument(
            "Self intersection requires valid geometry, tolerance and limits"
        );

    Result result;
    result.failure = unsupported(curve);

    if (!result.failure.empty()) {
        result.complete = false;

        return result;
    }

    if (straight(curve)) {
        result.cells = 1;

        return result;
    }

    const std::vector<double> knots = curve.get_span_vector();
    std::vector<Pair> work;
    result.complete = initial(
        curve,
        knots,
        tolerance,
        options.max_cells,
        work
    );

    while (result.complete && !work.empty()) {
        if (result.cells++ >= options.max_cells) {
            result.complete = false;
            break;
        }

        const Pair pair = work.back();
        work.pop_back();
        examine(
            curve,
            pair,
            knots,
            tolerance,
            options,
            work,
            result
        );
    }

    finish(result);

    return result;
}

}
