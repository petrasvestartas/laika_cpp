#pragma once

#include "nurbs_interval.h"
#include <functional>
#include <limits>
#include <vector>

namespace laika_cpp::normal_sweep {

/// Regularity of a surface offset along its normal.
enum class State {
    Regular, // Proved to have no fold.
    Fold, // Proved to fold at a point.
    Unknown, // Not decided.
};

/// Outcome of a regularity check.
struct Result {
    State state = State::Unknown; // Decision.
    size_t cells = 0; // Number of cells examined.
    std::array<double, 2> witness{0, 0}; // Parameters of a point that folds.
};

// ═══════════════════════════════════════════════════════════════════════════
// Interval vectors
// ═══════════════════════════════════════════════════════════════════════════

/// Return the outward-rounded square.
inline nurbs_interval::Interval square(nurbs_interval::Interval x) {

    const double largest = nurbs_interval::magnitude(x);
    double smallest = 0;

    if (!(x.lo <= 0 && x.hi >= 0))
        smallest = std::min(std::abs(x.lo), std::abs(x.hi));

    const nurbs_interval::Interval low = nurbs_interval::Interval(smallest) *
        nurbs_interval::Interval(smallest);
    const nurbs_interval::Interval high = nurbs_interval::Interval(largest) *
        nurbs_interval::Interval(largest);

    return {std::max(0.0, low.lo), high.hi};
}

/// Return the dot product.
inline nurbs_interval::Interval dot(
    const std::array<nurbs_interval::Interval, 3>& a,
    const std::array<nurbs_interval::Interval, 3>& b
) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

/// Return the squared length.
inline nurbs_interval::Interval norm_squared(const std::array<nurbs_interval::Interval, 3>& a) {
    return square(a[0]) + square(a[1]) + square(a[2]);
}

/// Return the cross product.
inline std::array<nurbs_interval::Interval, 3> cross(
    const std::array<nurbs_interval::Interval, 3>& a,
    const std::array<nurbs_interval::Interval, 3>& b
) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

// ═══════════════════════════════════════════════════════════════════════════
// Derivatives
// ═══════════════════════════════════════════════════════════════════════════

/// Homogeneous control net of a Bezier patch.
struct Net {
    int u; // Degree along the first parameter.
    int v; // Degree along the second parameter.
    std::vector<nurbs_interval::Homogeneous> controls; // Controls, u + 1 rows of v + 1.
};

/// Return the control net of the derivative along an axis of the given width.
inline Net derivative(const Net& source, int axis, nurbs_interval::Interval width) {

    int degree = source.v;
    int step = 1;

    if (axis == 0) {
        degree = source.u;
        step = source.v + 1;
    }

    if (degree == 0)
        return {0, 0, std::vector<nurbs_interval::Homogeneous>(1)};

    Net result{source.u - (axis == 0), source.v - (axis == 1), {}};
    result.controls.resize((result.u + 1) * (result.v + 1));
    const nurbs_interval::Interval factor = nurbs_interval::Interval(degree) / width;

    for (int i = 0; i <= result.u; ++i)
        for (int j = 0; j <= result.v; ++j) {
            const int k = i * (source.v + 1) + j;
            nurbs_interval::Homogeneous& control = result.controls[i * (result.v + 1) + j];

            for (int d = 0; d < 4; ++d)
                control[d] = factor * (source.controls[k + step][d] - source.controls[k][d]);
        }

    return result;
}

/// Return the range of each homogeneous coordinate over the controls.
inline nurbs_interval::Homogeneous hull(const Net& net) {

    nurbs_interval::Homogeneous result = net.controls.front();

    for (const nurbs_interval::Homogeneous& point : net.controls)
        for (int d = 0; d < 4; ++d)
            result[d] = nurbs_interval::interval_hull(result[d], point[d]);

    return result;
}

/// Ranges of the first and second derivatives of a surface over a cell.
struct Jet {
    std::array<nurbs_interval::Interval, 3> u; // First derivative along u.
    std::array<nurbs_interval::Interval, 3> v; // First derivative along v.
    std::array<nurbs_interval::Interval, 3> uu; // Second derivative along u.
    std::array<nurbs_interval::Interval, 3> uv; // Mixed second derivative.
    std::array<nurbs_interval::Interval, 3> vv; // Second derivative along v.
};

/// Enclose the derivatives of a surface over a cell; false when some range is not finite.
inline bool jet(const NurbsSurface& surface, const std::array<double, 4>& cell, Jet& result) {

    const Point first = surface.get_cv(0, 0);
    const std::array<double, 3> origin = {first[0], first[1], first[2]};
    const Net net{
        surface.degree(0),
        surface.degree(1),
        nurbs_interval::surface_controls(surface, cell, origin)
    };

    if (net.controls.empty())
        return false;

    const nurbs_interval::Interval wu = nurbs_interval::Interval(cell[1]) -
        nurbs_interval::Interval(cell[0]);
    const nurbs_interval::Interval wv = nurbs_interval::Interval(cell[3]) -
        nurbs_interval::Interval(cell[2]);

    if (!(nurbs_interval::finite(wu) && nurbs_interval::finite(wv) && wu.lo > 0 && wv.lo > 0))
        return false;

    const Net u = derivative(net, 0, wu);
    const Net v = derivative(net, 1, wv);
    const nurbs_interval::Homogeneous h = hull(net);
    const nurbs_interval::Homogeneous hu = hull(u);
    const nurbs_interval::Homogeneous hv = hull(v);
    const nurbs_interval::Homogeneous huu = hull(derivative(u, 0, wu));
    const nurbs_interval::Homogeneous huv = hull(derivative(u, 1, wv));
    const nurbs_interval::Homogeneous hvv = hull(derivative(v, 1, wv));

    if (!nurbs_interval::finite(h[3]) || !(h[3].lo > 0))
        return false;

    const nurbs_interval::Interval two(2);

    for (int d = 0; d < 3; ++d) {
        const nurbs_interval::Interval point = h[d] / h[3];
        result.u[d] = (hu[d] - point * hu[3]) / h[3];
        result.v[d] = (hv[d] - point * hv[3]) / h[3];
        result.uu[d] = (huu[d] - two * result.u[d] * hu[3] - point * huu[3]) / h[3];
        result.uv[d] = (huv[d] - result.u[d] * hv[3] - result.v[d] * hu[3] - point * huv[3]) / h[3];
        result.vv[d] = (hvv[d] - two * result.v[d] * hv[3] - point * hvv[3]) / h[3];

        for (const nurbs_interval::Interval& value :
            {result.u[d], result.v[d], result.uu[d], result.uv[d], result.vv[d]})
            if (!nurbs_interval::finite(value))
                return false;
    }

    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
// Regularity
// ═══════════════════════════════════════════════════════════════════════════

/// Decide a cell by the signs of the metric of the surface offset by a distance.
inline State cell_state(const Jet& bounds, double distance) {

    const std::array<nurbs_interval::Interval, 3> normal = cross(bounds.u, bounds.v);
    const nurbs_interval::Interval squared = norm_squared(normal);

    if (!nurbs_interval::finite(squared) || !(squared.lo > 0))
        return State::Unknown;

    const double infinity = std::numeric_limits<double>::infinity();
    const double shortest = std::nextafter(std::sqrt(squared.lo), -infinity);
    const double longest = std::nextafter(std::sqrt(squared.hi), infinity);
    const nurbs_interval::Interval length(shortest, longest);
    const nurbs_interval::Interval offset(distance);
    const nurbs_interval::Interval a = length * norm_squared(bounds.u) -
        offset * dot(normal, bounds.uu);
    const nurbs_interval::Interval b = length * dot(bounds.u, bounds.v) -
        offset * dot(normal, bounds.uv);
    const nurbs_interval::Interval c = length * norm_squared(bounds.v) -
        offset * dot(normal, bounds.vv);
    const nurbs_interval::Interval determinant = a * c - square(b);

    for (const nurbs_interval::Interval& value : {a, b, c, determinant})
        if (!nurbs_interval::finite(value))
            return State::Unknown;

    if (a.lo > 0 && determinant.lo > 0)
        return State::Regular;

    if (a.hi < 0 || c.hi < 0 || determinant.hi < 0)
        return State::Fold;

    return State::Unknown;
}

/// Return whether the degree is supported and the side of the rectangle lies in the domain.
inline bool side_in_domain(
    const NurbsSurface& surface,
    int axis,
    double lo,
    double hi
) {

    const std::pair<double, double> domain = surface.domain(axis);

    if (surface.degree(axis) < 1 || surface.degree(axis) > 21)
        return false;

    if (!std::isfinite(lo) || !std::isfinite(hi) || lo < domain.first || hi > domain.second)
        return false;

    return lo < hi;
}

/// Return whether no knot between lo and hi repeats as often as the degree.
inline bool smooth_between(
    const NurbsSurface& surface,
    int axis,
    double lo,
    double hi
) {

    const std::vector<double>& stored = surface.m_nurbsknot[axis];
    const size_t degree = static_cast<size_t>(surface.degree(axis));

    for (size_t first = 0; first < stored.size();) {
        size_t last = first + 1;

        while (last < stored.size() && stored[last] == stored[first])
            ++last;

        if (stored[first] > lo && stored[first] < hi && last - first >= degree)
            return false;

        first = last;
    }

    return true;
}

/// Return lo, the distinct knots between lo and hi, and hi.
inline std::vector<double> breaks_between(
    const NurbsSurface& surface,
    int axis,
    double lo,
    double hi
) {

    std::vector<double> breaks = {lo};

    for (double knot : surface.get_span_vector(axis))
        if (knot > lo && knot < hi)
            breaks.push_back(knot);

    breaks.push_back(hi);

    return breaks;
}

/// Return the axis along which a cell takes the larger share of the rectangle.
inline int widest_axis(const std::array<double, 4>& cell, const std::array<double, 4>& rectangle) {

    const double share_u = (cell[1] - cell[0]) / (rectangle[1] - rectangle[0]);
    const double share_v = (cell[3] - cell[2]) / (rectangle[3] - rectangle[2]);

    if (share_u >= share_v)
        return 0;

    return 1;
}

/// Return whether the middle of a cell lies strictly inside it and inside the trim.
inline bool middle_inside(
    const std::array<double, 4>& cell,
    const std::array<double, 2>& middle,
    const std::function<bool(double, double)>& trim_inside
) {

    if (!(middle[0] > cell[0] && middle[0] < cell[1] && middle[1] > cell[2] && middle[1] < cell[3]))
        return false;

    return trim_inside && trim_inside(middle[0], middle[1]);
}

/// Subdivide the pending cells until every one is regular, one folds, or the budget ends.
inline Result examine(
    const NurbsSurface& surface,
    const std::array<double, 4>& rectangle,
    double distance,
    size_t max_cells,
    const std::function<bool(double, double)>& trim_inside,
    std::vector<std::array<double, 4>>& pending
) {

    Result result;

    while (!pending.empty()) {
        if (result.cells == max_cells)
            return result;

        const std::array<double, 4> cell = pending.back();
        pending.pop_back();
        ++result.cells;
        Jet bounds;
        State state = State::Unknown;

        if (jet(surface, cell, bounds))
            state = cell_state(bounds, distance);

        if (state == State::Regular)
            continue;

        const std::array<double, 2> middle = {
            cell[0] * .5 + cell[1] * .5,
            cell[2] * .5 + cell[3] * .5
        };

        if (state == State::Fold && middle_inside(cell, middle, trim_inside)) {
            result.state = State::Fold;
            result.witness = middle;

            return result;
        }

        const int axis = widest_axis(cell, rectangle);

        if (!(middle[axis] > cell[2 * axis] && middle[axis] < cell[2 * axis + 1]))
            return result;

        std::array<double, 4> first = cell;
        std::array<double, 4> second = cell;
        first[2 * axis + 1] = middle[axis];
        second[2 * axis] = middle[axis];
        pending.push_back(second);
        pending.push_back(first);
    }

    result.state = State::Regular;

    return result;
}

/// Return the cells between the breaks of both axes.
inline std::vector<std::array<double, 4>> grid_cells(
    const std::array<std::vector<double>, 2>& knots
) {

    std::vector<std::array<double, 4>> cells;

    for (size_t i = 1; i < knots[0].size(); ++i)
        for (size_t j = 1; j < knots[1].size(); ++j)
            cells.push_back({knots[0][i - 1], knots[0][i], knots[1][j - 1], knots[1][j]});

    return cells;
}

/// Decide whether a surface offset by a distance along its normal folds inside a trim.
inline Result check(
    const NurbsSurface& surface,
    const std::array<double, 4>& rectangle,
    double distance,
    size_t max_cells,
    const std::function<bool(double, double)>& original_trim_inside
) {

    if (!surface.is_valid() || surface.dimension() != 3 || !std::isfinite(distance) || !max_cells)
        return {};

    std::array<std::vector<double>, 2> knots;
    bool continuous = true;

    for (int axis = 0; axis < 2; ++axis) {
        const double lo = rectangle[2 * axis];
        const double hi = rectangle[2 * axis + 1];

        if (!side_in_domain(
            surface,
            axis,
            lo,
            hi
        ))
            return {};

        continuous = smooth_between(
            surface,
            axis,
            lo,
            hi
        ) &&
            continuous;
        knots[axis] = breaks_between(
            surface,
            axis,
            lo,
            hi
        );
    }

    if (knots[0].size() - 1 > max_cells / (knots[1].size() - 1))
        return {};

    std::vector<std::array<double, 4>> pending = grid_cells(knots);
    Result result = examine(
        surface,
        rectangle,
        distance,
        max_cells,
        original_trim_inside,
        pending
    );

    if (result.state == State::Regular && !continuous)
        result.state = State::Unknown;

    return result;
}

}
