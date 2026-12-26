#pragma once

#include "nurbscurve.h"
#include <array>
#include <cmath>
#include <vector>

namespace laika_cpp::nurbs_hermite {

/// Point, first and second derivative at both ends of one quintic span.
struct QuinticSpan {
    double first; // Parameter at the start.
    double last; // Parameter at the end.
    Point start; // Point at the start.
    Point end; // Point at the end.
    Vector start_derivative; // First derivative at the start.
    Vector end_derivative; // First derivative at the end.
    Vector start_second; // Second derivative at the start.
    Vector end_second; // Second derivative at the end.
};

/// Return whether two vectors have the same coordinates exactly.
inline bool same_vector(const Vector& a, const Vector& b) {
    return a[0] == b[0] && a[1] == b[1] && a[2] == b[2];
}

/// Return whether a span is finite, rises and starts where the previous one ends.
inline bool span_follows(const std::vector<QuinticSpan>& spans, size_t i) {

    const QuinticSpan& span = spans[i];

    if (!(span.last - span.first > 0) || !std::isfinite(span.first) || !std::isfinite(span.last))
        return false;

    if (i == 0)
        return true;

    if (span.first != spans[i - 1].last)
        return false;

    for (int d = 0; d < 3; ++d)
        if (span.start[d] != spans[i - 1].end[d])
            return false;

    return true;
}

/// Return the knots of the spans, three at a twice continuous joint and five elsewhere, or none.
inline std::vector<double> quintic_knots(const std::vector<QuinticSpan>& spans) {

    std::vector<double> knots(5, spans.front().first);

    for (size_t i = 0; i < spans.size(); ++i) {
        if (!span_follows(spans, i))
            return {};

        int count = 5;

        if (i + 1 < spans.size() &&
            same_vector(spans[i].end_derivative, spans[i + 1].start_derivative) &&
            same_vector(spans[i].end_second, spans[i + 1].start_second))
            count = 3;

        knots.insert(knots.end(), count, spans[i].last);
    }

    return knots;
}

/// Return the control point of five knots from the derivatives at the middle one.
inline Point quintic_control(
    const std::vector<QuinticSpan>& spans,
    const double* knots,
    size_t right
) {

    const double t = knots[2];
    double sum = 0;
    double squares = 0;

    for (int k = 0; k < 5; ++k) {
        sum += knots[k] - t;
        squares += (knots[k] - t) * (knots[k] - t);
    }

    const double second = (sum * sum - squares) / 40;

    if (right < spans.size() && (sum > 0 || right == 0)) {
        const QuinticSpan& after = spans[right];

        return after.start + after.start_derivative * (sum / 5) + after.start_second * second;
    }

    const QuinticSpan& before = spans[right - 1];

    return before.end + before.end_derivative * (sum / 5) + before.end_second * second;
}

/// Return the quintic curve through the spans, invalid when they do not join.
inline NurbsCurve quintic(const std::vector<QuinticSpan>& spans) {

    if (spans.empty() || spans.size() > 4096)
        return {};

    const std::vector<double> knots = quintic_knots(spans);

    if (knots.empty())
        return {};

    NurbsCurve result(
        3,
        false,
        6,
        static_cast<int>(knots.size()) - 4
    );
    result.m_nurbsknot = knots;
    size_t right = 0;

    for (int i = 0; i < result.cv_count(); ++i) {
        while (right < spans.size() && spans[right].first < knots[i + 2])
            ++right;

        const Point control = quintic_control(spans, knots.data() + i, right);

        for (int d = 0; d < 3; ++d)
            if (!std::isfinite(control[d]))
                return {};

        result.set_cv(i, control);
    }

    if (!result.is_valid())
        return {};

    return result;
}

}
